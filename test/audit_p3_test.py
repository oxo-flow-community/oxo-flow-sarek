#!/usr/bin/env python3
"""Executed branch tests for the P3 audit fixes (varlociraptor templates,
Mutect2 comment attribution, somatic-pair documentation contract).

Runs oxo-flow dry-run to render the real rule shells for the germline and
tumor-only varlociraptor legs, then executes those shells against deterministic
varlociraptor/bcftools stubs.  Covers XX/female, XY/male, contamination
0.0/0.25, invalid sex and contamination fail-closed paths, stale-output
clearing on failure and rerun success, unresolved-placeholder guards for both
legs, and mutation self-tests that revert each fix and require the test to
catch it.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKFLOW = os.path.join(ROOT, "main.oxoflow")
ASSETS = os.path.join(ROOT, "assets")
OXO = os.environ.get("OXO", "oxo-flow")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import varlociraptor_gate_test as vg  # noqa: E402

STALE_CONTENT = "STALE\n"
GERMLINE_OUT_NAMES = (
    "test.alignment-properties.json",
    "test.haplotypecaller.germline.varlociraptor.vcf.gz",
    "test.haplotypecaller.germline.varlociraptor.vcf.gz.tbi",
    "test.scenario.varlociraptor.yaml",
)
TUMOR_ONLY_OUT_NAMES = (
    "test.mutect2.alignment-properties.json",
    "test.mutect2.tumor_only.varlociraptor.vcf.gz",
    "test.mutect2.tumor_only.varlociraptor.vcf.gz.tbi",
    "test.mutect2.scenario.varlociraptor.yaml",
)
GUARD_LINE = (
    'if grep -Eq \'[?][a-z_]+\' "$SCENARIO"; then die '
    '"Varlociraptor scenario has unresolved yte placeholder(s): {input[3]}"; fi'
)
SEX_VALIDATION_LINE = (
    '  *) die "config.sex must be XX or XY for varlociraptor scenario '
    'rendering, got \'$SEX\'" ;;'
)
GERMLINE_RM_LINE = (
    'rm -f "$OUT_DIR/{sample}.alignment-properties.json" '
    '"$OUT_DIR/{sample}.haplotypecaller.germline.varlociraptor.vcf.gz" '
    '"$OUT_DIR/{sample}.haplotypecaller.germline.varlociraptor.vcf.gz.tbi" '
    '"$OUT_DIR/{sample}.scenario.varlociraptor.yaml"'
)
TUMOR_ONLY_RM_LINE = (
    'rm -f "$OUT_DIR/{experiment}.mutect2.alignment-properties.json" '
    '"$OUT_DIR/{experiment}.mutect2.tumor_only.varlociraptor.vcf.gz" '
    '"$OUT_DIR/{experiment}.mutect2.tumor_only.varlociraptor.vcf.gz.tbi" '
    '"$OUT_DIR/{experiment}.mutect2.scenario.varlociraptor.yaml"'
)
CONTAM_VALIDATION_BLOCK = (
    "awk -v c=\"$CONTAM\" 'BEGIN { if (c !~ /^[0-9]+([.][0-9]+)?$/ || c + 0 < 0 || c + 0 > 1) exit 1 }' \\\n"
    "  || die \"config.varlociraptor_contamination must be a number in [0,1], got '$CONTAM'\""
)


def fail(msg):
    print("FAIL(audit p3): " + msg)
    sys.exit(1)


def write_text(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)


def read_text(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def prepare_case(tmp, name, wf_text, rows, assets_override=None, extra_args=()):
    case = tempfile.mkdtemp(prefix="p3-case-" + name + "-", dir=tmp)
    for entry in ("envs", "raw", "test"):
        os.symlink(os.path.join(ROOT, entry), os.path.join(case, entry))
    if assets_override is None:
        os.symlink(ASSETS, os.path.join(case, "assets"))
    else:
        shutil.copytree(ASSETS, os.path.join(case, "assets"))
        for rel, text in assets_override.items():
            write_text(os.path.join(case, "assets", rel), text)
    write_text(
        os.path.join(case, "config", "somatic_pairs.tsv"),
        "pair_id\texperiment\tcontrol\n" + "".join(
            "%s\t%s\t%s\n" % row for row in rows))
    write_text(os.path.join(case, "fixtures", "ref.dict"), "dict\n")
    write_text(os.path.join(case, "main.oxoflow"), wf_text)
    args = [
        "--arg", "fasta=test/fixtures/reference.fa",
        "--arg", "fasta_fai=test/fixtures/reference.fa.fai",
        "--arg", "dict=fixtures/ref.dict",
    ] + list(extra_args)
    proc = subprocess.run(
        [OXO, "dry-run", "main.oxoflow"] + args + ["--json"],
        cwd=case, env=os.environ.copy(),
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    if proc.returncode != 0:
        return case, proc, None
    try:
        data = json.loads(proc.stdout)
    except ValueError:
        return case, proc, None
    return case, proc, data


def plan_command(data, rule_name):
    for item in data.get("plan") or []:
        if item.get("name") == rule_name and item.get("status") == "run":
            return item.get("command") or ""
    return None


def prepare_exec(tmp, name, assets_override=None):
    d = tempfile.mkdtemp(prefix="p3-exec-" + name + "-", dir=tmp)
    os.symlink(os.path.join(ROOT, "test"), os.path.join(d, "test"))
    if assets_override is None:
        os.symlink(ASSETS, os.path.join(d, "assets"))
    else:
        shutil.copytree(ASSETS, os.path.join(d, "assets"))
        for rel, text in assets_override.items():
            write_text(os.path.join(d, "assets", rel), text)
    write_text(os.path.join(d, "fixtures", "ref.dict"), "dict\n")
    recal = os.path.join(d, "results", "recalibrated", "test")
    mut = os.path.join(d, "results", "variant_calling", "mutect2", "test")
    hap = os.path.join(d, "results", "variant_calling", "haplotypecaller", "test")
    for path in (recal, mut, hap):
        os.makedirs(path)
    for path, body in (
        (os.path.join(recal, "test.recal.cram"), "cram\n"),
        (os.path.join(recal, "test.recal.cram.crai"), "crai\n"),
        (os.path.join(mut, "test.mutect2.vcf.gz"), "vcf\n"),
        (os.path.join(hap, "test.haplotypecaller.vcf.gz"), "vcf\n"),
    ):
        write_text(path, body)
    bin_dir = os.path.join(d, "stub_bin")
    os.makedirs(bin_dir)
    vg.write_stub(os.path.join(bin_dir, "varlociraptor"), vg.VARLOC_STUB)
    vg.write_stub(os.path.join(bin_dir, "bcftools"), vg.BCFTOOLS_STUB)
    os.makedirs(os.path.join(d, "home"))
    os.makedirs(os.path.join(d, "scratch"))
    return d, bin_dir, os.path.join(d, "home"), os.path.join(d, "scratch")


def output_paths(d, kind):
    base = os.path.join(d, "results", "variant_calling", "varlociraptor", "test")
    names = GERMLINE_OUT_NAMES if kind == "germline" else TUMOR_ONLY_OUT_NAMES
    return [os.path.join(base, name) for name in names]


def seed_stale_outputs(d, kind):
    for path in output_paths(d, kind):
        write_text(path, STALE_CONTENT)
    return output_paths(d, kind)


LAST_RULE = None


def run_shell(cmd, tmp, name, assets_override=None, seed=None):
    d, bin_dir, home, scratch = prepare_exec(tmp, name, assets_override)
    if seed:
        seed_stale_outputs(d, seed)
    log_path = os.path.join(d, "stub.log")
    env = os.environ.copy()
    env["PATH"] = bin_dir + os.pathsep + env.get("PATH", "")
    env["HOME"] = home
    env["TMPDIR"] = scratch
    env["STUB_LOG"] = log_path
    proc = subprocess.run(
        ["bash", "-c", cmd], cwd=d, env=env,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    manifest = os.environ.get("SAREK_EXECUTED_MANIFEST")
    if manifest and LAST_RULE:
        if LAST_RULE.startswith("varlociraptor_call_germline"):
            rec = "varlociraptor_call_germline"
        elif LAST_RULE.startswith("varlociraptor_call_tumor_only"):
            rec = "varlociraptor_call_tumor_only"
        else:
            rec = LAST_RULE
        with open(manifest, "a", encoding="utf-8") as fh:
            fh.write("%s\t%s\n" % (rec, "audit_p3_test.py"))
    log = read_text(log_path) if os.path.exists(log_path) else ""
    return proc, d, log, scratch


def assert_outputs_cleared(d, kind, label):
    left = [os.path.basename(p) for p in output_paths(d, kind) if os.path.exists(p)]
    if left:
        fail("%s: stale declared outputs not cleared on failure: %s"
             % (label, ", ".join(sorted(left))))


def assert_outputs_fresh(d, kind, label):
    for path in output_paths(d, kind):
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            fail("%s: output missing/empty after success: %s"
                 % (label, os.path.basename(path)))
        with open(path, "rb") as fh:
            body = fh.read()
        if body == STALE_CONTENT.encode():
            fail("%s: stale output survived success: %s"
                 % (label, os.path.basename(path)))


def assert_clean_scratch(scratch, label):
    if os.listdir(scratch):
        fail("%s left scratch entries: %s" % (label, sorted(os.listdir(scratch))))


def get_cmd(base, tmp, label, rule_name, rows, extra_args=(), assets_override=None, wf_text=None):
    global LAST_RULE
    LAST_RULE = rule_name
    wf = wf_text if wf_text is not None else vg.workflow_for(base, True, True)
    case, proc, data = prepare_case(
        tmp, label, wf, rows, assets_override=assets_override,
        extra_args=extra_args)
    if proc.returncode != 0 or data is None:
        fail("%s: dry-run failed: %s" % (label, (proc.stderr or proc.stdout)[-800:]))
    cmd = plan_command(data, rule_name)
    if not cmd:
        names = [(it.get("name"), it.get("status")) for it in (data.get("plan") or [])]
        varloc = [n for n in names if n[0] and "varlociraptor" in n[0]]
        fail("%s: rule %s not planned; varloc entries: %r; errors=%r"
             % (label, rule_name, varloc, data.get("errors")))
    return cmd, case


def scenario_assertions(text, label, expect_sex, expect_contam=None):
    if not text:
        fail("%s: rendered scenario empty" % label)
    if "?" in text:
        bad = [ln for ln in text.splitlines() if "?" in ln]
        fail("%s: unresolved ? placeholder(s) in rendered scenario: %r" % (label, bad))
    n_sex = text.count("sex: " + expect_sex)
    if n_sex < 1:
        fail("%s: expected sex: %s in scenario\n%s" % (label, expect_sex, text))
    if "events:" not in text:
        fail("%s: scenario lacks events section" % label)
    if "heterozygosity: 0.001" not in text or "genome-size: 3.5e9" not in text:
        fail("%s: scenario lacks upstream species values" % label)
    if expect_contam is not None:
        if "fraction: " + expect_contam not in text:
            fail("%s: expected fraction: %s in scenario\n%s" %
                 (label, expect_contam, text))
    else:
        if "fraction:" in text:
            fail("%s: germline scenario unexpectedly has contamination fraction" % label)


def check_static_contracts():
    germ = read_text(os.path.join(ASSETS, "varlociraptor_germline.yaml"))
    som = read_text(os.path.join(ASSETS, "varlociraptor_somatic.yaml"))
    tum = read_text(os.path.join(ASSETS, "varlociraptor_tumor_only.yaml"))
    for label, text in (("germline", germ), ("somatic", som), ("tumor_only", tum)):
        for needle in (
            "heterozygosity: 0.001",
            "germline-mutation-rate: 1e-3",
            "genome-size: 3.5e9",
            "male:\n      all: 2\n      X: 1\n      Y: 1",
            "female:\n      all: 2\n      X: 2\n      Y: 0",
            "?sex_string",
        ):
            if needle not in text:
                fail("template %s missing upstream %r" % (label, needle))
    if 'germline: "normal:0.5 | normal:1.0"' not in germ:
        fail("germline template missing upstream germline event")
    if 'germline: "normal:0.5 | normal:1.0"' not in tum:
        fail("tumor_only template missing upstream germline event")
    if "fraction: ?contamination" not in tum:
        fail("tumor_only template missing contamination placeholder")
    if "somatic_tumor_high" not in tum or "universe: \"0.0 | 0.5 | 1.0\"" not in tum:
        fail("tumor_only template missing upstream events/universe")
    if "fraction: ?contamination" not in som:
        fail("somatic template missing contamination placeholder")
    wf = read_text(WORKFLOW)
    if '"assets/varlociraptor_somatic.yaml"' in wf:
        fail("somatic varlociraptor template must not be wired to a rule")
    if wf.count('name = "varlociraptor_call_') != 2:
        fail("expected exactly two varlociraptor call rules (germline + tumor_only)")
    # Mutect2 comment attribution contract.
    for needle in (
        "params.ignore_soft_clipped_bases",
        "nextflow.config:91",
        "conf/modules/mutect2.config:19-23",
        "--normal-sample ${meta.patient}_${meta.normal_id}",
        "modules/nf-core/gatk4/mutect2/main.nf:36,57",
        "does not pass --intervals",
        "has no default and the samplesheet errors when it is omitted",
        "warns only when both GC and RT",
    ):
        if needle not in wf:
            fail("main.oxoflow missing accurate upstream attribution %r" % needle)
    for false_claim in (
        "--intervals-with-mate-pagination",
        "--add-output-vcf-command-line",
        "--create-output-bam-index",
        "interval padding skipped upstream",
        "modules/nf-core/gatk4/mutect2/main.nf:48,59",
    ):
        if false_claim in wf:
            fail("main.oxoflow retains false upstream claim %r" % false_claim)
    # Documentation contracts for all five P3 findings plus review corrections.
    readme = read_text(os.path.join(ROOT, "README.md"))
    for needle in (
        "`seq_center`",
        "`ascat_min_base_qual`",
        "`ascat_min_map_qual`",
        "`ascat_min_counts`",
        "`ascat_loci_gc`",
        "`ascat_loci_rt`",
        "`varlociraptor_contamination`",
        "All 111 `[config]` keys",
        "no flowcell config key",
        "not ported: only the germline and tumor-only legs exist",
        "unused by any rule",
        "ignore_soft_clipped_bases",
        "consumed only by `ascat.correctLogR`",
        "silently ignores RT alone with no warning",
        "conf/modules/aligner.config:68",
        "-B 3` for tumor `meta.status == 1`",
        "has no default and errors when a tumor sample omits",
        "port's global 0.0 default is a documented deviation",
    ):
        if needle not in readme:
            fail("README missing P3 documentation %r" % needle)
    for stale_claim in (
        "warns/ignores RT alone",
        "warns and ignores RT alone",
        "upstream sample-sheet `tumor.contamination`, default 0.0",
    ):
        if stale_claim in readme:
            fail("README retains incorrect upstream claim %r" % stale_claim)
    meta_text = read_text(os.path.join(ROOT, "metadata.json"))
    meta = json.loads(meta_text)
    actual_rules = re.findall(r'(?ms)^\[\[rules\]\]\nname = "([^"]+)"', wf)
    if len(actual_rules) != 172:
        fail("expected 172 workflow rules, found %d" % len(actual_rules))
    if meta.get("rule_count") != len(actual_rules):
        fail("metadata rule_count %r does not match %d workflow rules"
             % (meta.get("rule_count"), len(actual_rules)))
    if sorted(meta.get("scope", [])) != sorted(actual_rules):
        missing = sorted(set(actual_rules) - set(meta.get("scope", [])))
        extra = sorted(set(meta.get("scope", [])) - set(actual_rules))
        fail("metadata scope out of sync: missing=%r extra=%r" % (missing, extra))
    for needle in (
        "Varlociraptor somatic tumor/normal pair leg",
        "unused",
        "varlociraptor_contamination",
        "ascat_loci_gc",
        "prepare_intervals",
    ):
        if needle not in meta_text:
            fail("metadata.json missing P3 documentation %r" % needle)
    porting = read_text(os.path.join(ROOT, "PORTING.md"))
    for needle in (
        "Upstream 3.12.0 semantic notes",
        "somatic tumor/normal pair leg is not ported",
        "conf/modules/mutect2.config:19-23",
        "silently ignores RT alone with no",
        "fires only when both `ascat_loci_gc` and",
        "conf/modules/aligner.config:68",
        "assets/schema_input.json:106-110",
    ):
        if needle not in porting:
            fail("PORTING.md missing P3 documentation %r" % needle)
    if "warns and ignores RT alone" in porting:
        fail("PORTING.md retains incorrect upstream RT warning claim")
    print("  static templates/rules/Mutect2 attribution/docs/metadata contracts PASS")


def run_guard_case(base, tmp, label, rule_name, rows, assets_override, wf_text=None):
    cmd, _ = get_cmd(base, tmp, label, rule_name, rows,
                     wf_text=wf_text, assets_override=assets_override)
    kind = "germline" if "germline" in rule_name else "tumor_only"
    proc, d, log, scratch = run_shell(
        cmd, tmp, label, assets_override=assets_override, seed=kind)
    rejected = (
        proc.returncode != 0
        and "unresolved yte placeholder" in proc.stderr
        and not log
        and not any(os.path.exists(p) for p in output_paths(d, kind))
        and not os.listdir(scratch)
    )
    return rejected, proc, d, log, scratch


def check_germline(base, tmp):
    rows = vg.SHEETS["paired"]
    rule = "varlociraptor_call_germline_cohort_test"
    germ = read_text(os.path.join(ASSETS, "varlociraptor_germline.yaml"))

    # Success with seeded stale outputs: all declared outputs replaced fresh.
    cmd_xx, _ = get_cmd(base, tmp, "germ-xx", rule, rows)
    proc, d, log, scratch = run_shell(cmd_xx, tmp, "germ-xx", seed="germline")
    if proc.returncode != 0:
        fail("germline XX shell failed: %s" % proc.stderr[-800:])
    scen = output_paths(d, "germline")[3]
    scenario_assertions(read_text(scen), "germline XX", "female")
    if "ARG:normal=" not in log:
        fail("germline XX did not pass --obs normal=")
    assert_outputs_fresh(d, "germline", "germline XX")
    assert_clean_scratch(scratch, "germline XX")
    print("  germline XX: scenario sex=female, stale outputs replaced fresh, --obs normal wired")

    cmd_xy, _ = get_cmd(base, tmp, "germ-xy", rule, rows,
                        extra_args=["--arg", "sex=XY"])
    proc, d, log, scratch = run_shell(cmd_xy, tmp, "germ-xy")
    if proc.returncode != 0:
        fail("germline XY shell failed: %s" % proc.stderr[-800:])
    scenario_assertions(read_text(output_paths(d, "germline")[3]), "germline XY", "male")
    assert_clean_scratch(scratch, "germline XY")
    print("  germline XY: scenario sex=male from config.sex, no placeholders")

    # invalid sex fails closed before any tool call; seeded stale outputs clear
    cmd_bad, _ = get_cmd(base, tmp, "germ-badsex", rule, rows,
                         extra_args=["--arg", "sex=NA"])
    proc, d, log, scratch = run_shell(cmd_bad, tmp, "germ-badsex", seed="germline")
    if proc.returncode == 0:
        fail("germline invalid sex NA did not fail closed")
    if "config.sex must be XX or XY" not in proc.stderr:
        fail("germline invalid sex diagnostic missing: %s" % proc.stderr[-500:])
    if log:
        fail("germline invalid sex invoked a tool before failing closed")
    assert_outputs_cleared(d, "germline", "germline invalid sex")
    assert_clean_scratch(scratch, "germline invalid sex")
    print("  germline invalid sex: fails closed, seeded stale outputs cleared, scratch clean")

    # Positive executed guard test on the unmutated workflow: an unresolved
    # placeholder in the template must be rejected and seeded stale cleared.
    bogus = {"varlociraptor_germline.yaml": germ.replace(
        "sex: ?sex_string", "sex: ?sex_string\n    bogus: ?unknown_field", 1)}
    if bogus["varlociraptor_germline.yaml"] == germ:
        fail("could not construct bogus germline template")
    rejected, proc, d, log, scratch = run_guard_case(
        base, tmp, "germ-guard-positive", rule, rows, bogus)
    if not rejected:
        fail("unmutated germline placeholder guard did not reject unresolved "
             "placeholder: rc=%d stderr=%s log=%r"
             % (proc.returncode, proc.stderr[-500:], log[:200]))
    print("  germline unresolved-placeholder guard: unmutated shell rejects, stale cleared")


def check_tumor_only(base, tmp):
    rows = vg.SHEETS["tumor_only"]
    rule = "varlociraptor_call_tumor_only_tumoronly"
    tum = read_text(os.path.join(ASSETS, "varlociraptor_tumor_only.yaml"))

    cmd_def, _ = get_cmd(base, tmp, "tum-def", rule, rows)
    proc, d, log, scratch = run_shell(cmd_def, tmp, "tum-def", seed="tumor_only")
    if proc.returncode != 0:
        fail("tumor-only default shell failed: %s" % proc.stderr[-800:])
    scenario_assertions(read_text(output_paths(d, "tumor_only")[3]),
                        "tumor-only default", "female", "0.0")
    if "ARG:--events" in log and "ARG:somatic_tumor_high" not in log:
        fail("tumor-only shell did not pass somatic events to filter-calls")
    assert_outputs_fresh(d, "tumor_only", "tumor-only default")
    assert_clean_scratch(scratch, "tumor-only default")
    print("  tumor-only default: sex=female, fraction=0.0, stale outputs replaced fresh")

    cmd_xy, _ = get_cmd(base, tmp, "tum-xy", rule, rows,
                        extra_args=["--arg", "sex=XY",
                                    "--arg", "varlociraptor_contamination=0.25"])
    proc, d, log, scratch = run_shell(cmd_xy, tmp, "tum-xy")
    if proc.returncode != 0:
        fail("tumor-only XY/0.25 shell failed: %s" % proc.stderr[-800:])
    text = read_text(output_paths(d, "tumor_only")[3])
    scenario_assertions(text, "tumor-only XY/0.25", "male", "0.25")
    male_fields = sum(1 for ln in text.splitlines() if ln.strip() == "sex: male")
    if male_fields != 2:
        fail("tumor-only XY expected 2 sex: male fields (tumor+normal), got %d"
             % male_fields)
    assert_clean_scratch(scratch, "tumor-only XY/0.25")
    print("  tumor-only XY/0.25: both sample sexes=male, fraction=0.25")

    for label, value, diag in (
        ("bad-contam-high", "1.5", "must be a number in [0,1]"),
        ("bad-contam-text", "abc", "must be a number in [0,1]"),
        ("bad-contam-neg", "-0.1", "must be a number in [0,1]"),
    ):
        cmd, _ = get_cmd(base, tmp, "tum-" + label, rule, rows,
                         extra_args=["--arg", "varlociraptor_contamination=" + value])
        proc, d, log, scratch = run_shell(cmd, tmp, "tum-" + label, seed="tumor_only")
        if proc.returncode == 0:
            fail("tumor-only invalid contamination %r did not fail closed" % value)
        if diag not in proc.stderr:
            fail("tumor-only invalid contamination %r diagnostic missing: %s"
                 % (value, proc.stderr[-500:]))
        if log:
            fail("tumor-only invalid contamination %r invoked a tool" % value)
        assert_outputs_cleared(d, "tumor_only",
                               "tumor-only invalid contamination %r" % value)
        assert_clean_scratch(scratch, "tumor-only invalid contamination %r" % value)
    print("  tumor-only invalid contamination (1.5/abc/-0.1): fail closed, stale cleared")

    # Executed tumor-only invalid-sex fail-closed branch with stale clearing.
    cmd_badsex, _ = get_cmd(base, tmp, "tum-badsex", rule, rows,
                            extra_args=["--arg", "sex=NA"])
    proc, d, log, scratch = run_shell(cmd_badsex, tmp, "tum-badsex", seed="tumor_only")
    if proc.returncode == 0:
        fail("tumor-only invalid sex NA did not fail closed")
    if "config.sex must be XX or XY" not in proc.stderr:
        fail("tumor-only invalid sex diagnostic missing: %s" % proc.stderr[-500:])
    if log:
        fail("tumor-only invalid sex invoked a tool before failing closed")
    assert_outputs_cleared(d, "tumor_only", "tumor-only invalid sex")
    assert_clean_scratch(scratch, "tumor-only invalid sex")
    print("  tumor-only invalid sex: fails closed before tools, seeded stale cleared")

    # Positive executed guard test on the unmutated tumor-only workflow.
    bogus = {"varlociraptor_tumor_only.yaml": tum.replace(
        "fraction: ?contamination",
        "fraction: ?contamination\n    bogus: ?unknown_field", 1)}
    if bogus["varlociraptor_tumor_only.yaml"] == tum:
        fail("could not construct bogus tumor-only template")
    rejected, proc, d, log, scratch = run_guard_case(
        base, tmp, "tum-guard-positive", rule, rows, bogus)
    if not rejected:
        fail("unmutated tumor-only placeholder guard did not reject unresolved "
             "placeholder: rc=%d stderr=%s log=%r"
             % (proc.returncode, proc.stderr[-500:], log[:200]))
    print("  tumor-only unresolved-placeholder guard: unmutated shell rejects, stale cleared")


def check_mutations(base, tmp):
    rows_g = vg.SHEETS["paired"]
    rule_g = "varlociraptor_call_germline_cohort_test"
    rows_t = vg.SHEETS["tumor_only"]
    rule_t = "varlociraptor_call_tumor_only_tumoronly"
    wf = vg.workflow_for(base, True, True)
    germ = read_text(os.path.join(ASSETS, "varlociraptor_germline.yaml"))
    tum = read_text(os.path.join(ASSETS, "varlociraptor_tumor_only.yaml"))
    germ_start = wf.index('name = "varlociraptor_call_germline"')
    tum_start = wf.index('name = "varlociraptor_call_tumor_only"')
    if not germ_start < tum_start:
        fail("varlociraptor rule ordering unexpectedly changed")

    # 1. Fixed-female template regression: mutate template sex to literal
    # female and run XY; assertion must catch it.
    mut_assets = {"varlociraptor_germline.yaml": germ.replace("sex: ?sex_string", "sex: female", 1)}
    cmd, _ = get_cmd(base, tmp, "mut-fixed-female", rule_g, rows_g, extra_args=["--arg", "sex=XY"])
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-fixed-female", assets_override=mut_assets)
    scen = output_paths(d, "germline")[3]
    if proc.returncode == 0 and os.path.exists(scen):
        text = read_text(scen)
        if "sex: female" in text and "sex: male" not in text:
            print("  mutation fixed-female template caught: XY rendered female")
        else:
            fail("mutation fixed-female template not caught")
    else:
        fail("mutation fixed-female setup unexpectedly failed: %s" % proc.stderr[-400:])

    # 2. Fixed contamination regression: mutate template fraction to 0.42 and
    # run 0.25; numeric assertion must catch it.
    mut_assets = {"varlociraptor_tumor_only.yaml": tum.replace(
        "fraction: ?contamination", "fraction: 0.42", 1)}
    cmd, _ = get_cmd(base, tmp, "mut-fixed-contam", rule_t, rows_t,
                     extra_args=["--arg", "varlociraptor_contamination=0.25"])
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-fixed-contam", assets_override=mut_assets)
    scen = output_paths(d, "tumor_only")[3]
    if proc.returncode == 0 and os.path.exists(scen):
        text = read_text(scen)
        if "fraction: 0.42" in text and "fraction: 0.25" not in text:
            print("  mutation fixed-contamination template caught: 0.25 rendered 0.42")
        else:
            fail("mutation fixed-contamination template not caught")
    else:
        fail("mutation fixed-contamination setup unexpectedly failed: %s" % proc.stderr[-400:])

    # 3. Remove germline sex validation branch -> invalid NA no longer fails.
    if wf.count(SEX_VALIDATION_LINE) != 2:
        fail("expected 2 sex validation branches, found %d" % wf.count(SEX_VALIDATION_LINE))
    g_idx = wf.index(SEX_VALIDATION_LINE, germ_start)
    if not g_idx < tum_start:
        fail("could not locate germline sex validation branch")
    mut_wf = wf[:g_idx] + '  *) SEX_STRING="female" ;;' + wf[g_idx + len(SEX_VALIDATION_LINE):]
    cmd, _ = get_cmd(base, tmp, "mut-germ-sex-validation", rule_g, rows_g,
                     extra_args=["--arg", "sex=NA"], wf_text=mut_wf)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-germ-sex-validation")
    if proc.returncode == 0 and "TOOL:varlociraptor" in log:
        print("  mutation removing germline sex validation caught: NA reached tools")
    else:
        fail("mutation removing germline sex validation not caught: rc=%d stderr=%s"
             % (proc.returncode, proc.stderr[-400:]))

    # 3b. Remove tumor-only sex validation branch -> invalid NA no longer fails.
    t_idx = wf.index(SEX_VALIDATION_LINE, tum_start)
    mut_wf = wf[:t_idx] + '  *) SEX_STRING="female" ;;' + wf[t_idx + len(SEX_VALIDATION_LINE):]
    cmd, _ = get_cmd(base, tmp, "mut-tum-sex-validation", rule_t, rows_t,
                     extra_args=["--arg", "sex=NA"], wf_text=mut_wf)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-tum-sex-validation")
    if proc.returncode == 0 and "TOOL:varlociraptor" in log:
        print("  mutation removing tumor-only sex validation caught: NA reached tools")
    else:
        fail("mutation removing tumor-only sex validation not caught: rc=%d stderr=%s"
             % (proc.returncode, proc.stderr[-400:]))

    # 4. Remove contamination validation -> invalid 1.5 reaches tools.
    if wf.count(CONTAM_VALIDATION_BLOCK) != 1:
        fail("expected one contamination validation block, found %d"
             % wf.count(CONTAM_VALIDATION_BLOCK))
    mut_wf = wf.replace(CONTAM_VALIDATION_BLOCK,
                        ": # contamination validation removed", 1)
    cmd, _ = get_cmd(base, tmp, "mut-contam-validation", rule_t, rows_t,
                     extra_args=["--arg", "varlociraptor_contamination=1.5"],
                     wf_text=mut_wf)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-contam-validation")
    if proc.returncode == 0 and "TOOL:varlociraptor" in log:
        print("  mutation removing contamination validation caught: 1.5 reached tools")
    else:
        fail("mutation removing contamination validation not caught: rc=%d stderr=%s"
             % (proc.returncode, proc.stderr[-400:]))

    # 5. Positive guard test on unmutated workflow; deleting specifically the
    # germline guard must make that test fail (mutant accepts unresolved ?).
    if wf.count(GUARD_LINE) != 2:
        fail("expected 2 placeholder guards, found %d" % wf.count(GUARD_LINE))
    g_guard_idx = wf.index(GUARD_LINE, germ_start)
    if not g_guard_idx < tum_start:
        fail("could not locate germline placeholder guard")
    bogus_g = {"varlociraptor_germline.yaml": germ.replace(
        "sex: ?sex_string", "sex: ?sex_string\n    bogus: ?unknown_field", 1)}
    rejected, proc, d, log, scratch = run_guard_case(
        base, tmp, "mut-germ-guard", rule_g, rows_g, bogus_g,
        wf_text=wf[:g_guard_idx] + ": # germline placeholder guard removed" +
                wf[g_guard_idx + len(GUARD_LINE):])
    scen = output_paths(d, "germline")[3]
    if (not rejected and proc.returncode == 0 and os.path.exists(scen)
            and "?" in read_text(scen)):
        print("  mutation deleting germline placeholder guard caught: unresolved ? published")
    else:
        fail("mutation deleting germline guard not caught (rejected=%s rc=%d stderr=%s)"
             % (rejected, proc.returncode, proc.stderr[-400:]))

    # 5b. Same for the tumor-only guard.
    t_guard_idx = wf.index(GUARD_LINE, tum_start)
    bogus_t = {"varlociraptor_tumor_only.yaml": tum.replace(
        "fraction: ?contamination",
        "fraction: ?contamination\n    bogus: ?unknown_field", 1)}
    rejected, proc, d, log, scratch = run_guard_case(
        base, tmp, "mut-tum-guard", rule_t, rows_t, bogus_t,
        wf_text=wf[:t_guard_idx] + ": # tumor-only placeholder guard removed" +
                wf[t_guard_idx + len(GUARD_LINE):])
    scen = output_paths(d, "tumor_only")[3]
    if (not rejected and proc.returncode == 0 and os.path.exists(scen)
            and "?" in read_text(scen)):
        print("  mutation deleting tumor-only placeholder guard caught: unresolved ? published")
    else:
        fail("mutation deleting tumor-only guard not caught (rejected=%s rc=%d stderr=%s)"
             % (rejected, proc.returncode, proc.stderr[-400:]))

    # 6. Remove germline stale-output clear -> seeded stale outputs survive
    # the invalid-sex fail-closed path.
    if wf.count(GERMLINE_RM_LINE) != 1:
        fail("expected one germline stale-clear line, found %d"
             % wf.count(GERMLINE_RM_LINE))
    mut_wf = wf.replace(GERMLINE_RM_LINE, ": # germline stale clear removed", 1)
    cmd, _ = get_cmd(base, tmp, "mut-germ-stale", rule_g, rows_g,
                     extra_args=["--arg", "sex=NA"], wf_text=mut_wf)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-germ-stale", seed="germline")
    left = [os.path.basename(p) for p in output_paths(d, "germline")
            if os.path.exists(p)]
    if proc.returncode != 0 and left:
        print("  mutation deleting germline stale clear caught: %s survived failure"
              % ", ".join(sorted(left)))
    else:
        fail("mutation deleting germline stale clear not caught: rc=%d left=%r"
             % (proc.returncode, left))

    # 6b. Remove tumor-only stale-output clear -> seeded stale outputs survive
    # the invalid-contamination fail-closed path.
    if wf.count(TUMOR_ONLY_RM_LINE) != 1:
        fail("expected one tumor-only stale-clear line, found %d"
             % wf.count(TUMOR_ONLY_RM_LINE))
    mut_wf = wf.replace(TUMOR_ONLY_RM_LINE, ": # tumor-only stale clear removed", 1)
    cmd, _ = get_cmd(base, tmp, "mut-tum-stale", rule_t, rows_t,
                     extra_args=["--arg", "varlociraptor_contamination=1.5"],
                     wf_text=mut_wf)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-tum-stale", seed="tumor_only")
    left = [os.path.basename(p) for p in output_paths(d, "tumor_only")
            if os.path.exists(p)]
    if proc.returncode != 0 and left:
        print("  mutation deleting tumor-only stale clear caught: %s survived failure"
              % ", ".join(sorted(left)))
    else:
        fail("mutation deleting tumor-only stale clear not caught: rc=%d left=%r"
             % (proc.returncode, left))

    # 7. Remove sex gsub substitution while keeping guard -> valid XY must fail.
    no_sub = wf.replace("  gsub(\"[?]sex_string\", sex_string)\n", "", 1)
    if no_sub == wf:
        fail("expected tumor-only sex gsub not found")
    cmd, _ = get_cmd(base, tmp, "mut-sub", rule_t, rows_t,
                     extra_args=["--arg", "varlociraptor_contamination=0.25"],
                     wf_text=no_sub)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-sub", seed="tumor_only")
    if (proc.returncode != 0 and "unresolved yte placeholder" in proc.stderr
            and not log and not any(os.path.exists(p) for p in output_paths(d, "tumor_only"))):
        print("  mutation removing sex substitution caught by guard; stale cleared")
    else:
        fail("mutation removing sex substitution not caught: rc=%d stderr=%s"
             % (proc.returncode, proc.stderr[-400:]))

    # 8. Remove contamination gsub substitution while keeping guard -> valid
    # 0.25 must fail closed with stale cleared.
    no_contam_sub = wf.replace(
        "  gsub(\"[?]contamination\", contamination)\n", "", 1)
    if no_contam_sub == wf:
        fail("expected tumor-only contamination gsub not found")
    cmd, _ = get_cmd(base, tmp, "mut-contam-sub", rule_t, rows_t,
                     extra_args=["--arg", "varlociraptor_contamination=0.25"],
                     wf_text=no_contam_sub)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-contam-sub", seed="tumor_only")
    if (proc.returncode != 0 and "unresolved yte placeholder" in proc.stderr
            and not log and not any(os.path.exists(p) for p in output_paths(d, "tumor_only"))):
        print("  mutation removing contamination substitution caught by guard; stale cleared")
    else:
        fail("mutation removing contamination substitution not caught: rc=%d stderr=%s"
             % (proc.returncode, proc.stderr[-400:]))


def main():
    if os.sep not in OXO and shutil.which(OXO) is None:
        fail("oxo-flow binary not found: %s (set OXO=...)" % OXO)
    base = read_text(WORKFLOW)
    check_static_contracts()
    with tempfile.TemporaryDirectory(prefix="sarek-audit-p3-") as tmp:
        check_germline(base, tmp)
        check_tumor_only(base, tmp)
        check_mutations(base, tmp)
    print("audit p3 varlociraptor rendering + guard + stale + mutation + docs checks PASS")


if __name__ == "__main__":
    main()

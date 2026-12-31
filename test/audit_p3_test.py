#!/usr/bin/env python3
"""Executed branch tests for the P3 audit fixes (varlociraptor templates,
Mutect2 comment attribution, somatic-pair documentation contract).

Runs oxo-flow dry-run to render the real rule shells for the germline and
tumor-only varlociraptor legs, then executes those shells against deterministic
varlociraptor/bcftools stubs.  Covers XX/female, XY/male, contamination
0.0/0.25, invalid sex and contamination fail-closed paths, and mutation
self-tests that revert each fix and require the test to catch it.
"""
import os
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
    import json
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


def run_shell(cmd, tmp, name, assets_override=None):
    d, bin_dir, home, scratch = prepare_exec(tmp, name, assets_override)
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
    log = read_text(log_path) if os.path.exists(log_path) else ""
    return proc, d, log, scratch


def get_cmd(base, tmp, label, rule_name, rows, extra_args=(), assets_override=None, wf_text=None):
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
        "conf/modules/mutect2.config:18-24",
        "--normal-sample ${meta.patient}_${meta.normal_id}",
        "does not pass --intervals",
    ):
        if needle not in wf:
            fail("mutect2 comment missing accurate upstream attribution %r" % needle)
    for false_claim in (
        "--intervals-with-mate-pagination",
        "--add-output-vcf-command-line",
        "--create-output-bam-index",
        "interval padding skipped upstream",
    ):
        if false_claim in wf:
            fail("mutect2 comment retains false upstream claim %r" % false_claim)
    # Documentation contracts for all five P3 findings.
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
    ):
        if needle not in readme:
            fail("README missing P3 documentation %r" % needle)
    meta = read_text(os.path.join(ROOT, "metadata.json"))
    for needle in (
        "Varlociraptor somatic tumor/normal pair leg",
        "unused",
        "varlociraptor_contamination",
        "ascat_loci_gc",
    ):
        if needle not in meta:
            fail("metadata.json missing P3 documentation %r" % needle)
    porting = read_text(os.path.join(ROOT, "PORTING.md"))
    for needle in (
        "Upstream 3.12.0 semantic notes",
        "somatic tumor/normal pair leg is not ported",
        "conf/modules/mutect2.config:18-24",
    ):
        if needle not in porting:
            fail("PORTING.md missing P3 documentation %r" % needle)
    print("  static templates/rules/Mutect2 attribution/docs contracts PASS")


def check_germline(base, tmp):
    rows = vg.SHEETS["paired"]
    cmd_xx, _ = get_cmd(base, tmp, "germ-xx", "varlociraptor_call_germline_cohort_test", rows)
    proc, d, log, scratch = run_shell(cmd_xx, tmp, "germ-xx")
    if proc.returncode != 0:
        fail("germline XX shell failed: %s" % proc.stderr[-800:])
    scen = os.path.join(d, "results", "variant_calling", "varlociraptor",
                        "test", "test.scenario.varlociraptor.yaml")
    scenario_assertions(read_text(scen), "germline XX", "female")
    if "ARG:normal=" not in log:
        fail("germline XX did not pass --obs normal=")
    if os.listdir(scratch):
        fail("germline XX left scratch entries: %s" % sorted(os.listdir(scratch)))
    print("  germline XX: scenario sex=female, no placeholders, --obs normal wired")

    cmd_xy, _ = get_cmd(base, tmp, "germ-xy", "varlociraptor_call_germline_cohort_test",
                        rows, extra_args=["--arg", "sex=XY"])
    proc, d, log, scratch = run_shell(cmd_xy, tmp, "germ-xy")
    if proc.returncode != 0:
        fail("germline XY shell failed: %s" % proc.stderr[-800:])
    scen = os.path.join(d, "results", "variant_calling", "varlociraptor",
                        "test", "test.scenario.varlociraptor.yaml")
    scenario_assertions(read_text(scen), "germline XY", "male")
    if os.listdir(scratch):
        fail("germline XY left scratch entries: %s" % sorted(os.listdir(scratch)))
    print("  germline XY: scenario sex=male from config.sex, no placeholders")

    # invalid sex must fail closed before any tool call / output
    cmd_bad, _ = get_cmd(base, tmp, "germ-badsex", "varlociraptor_call_germline_cohort_test",
                         rows, extra_args=["--arg", "sex=NA"])
    proc, d, log, scratch = run_shell(cmd_bad, tmp, "germ-badsex")
    if proc.returncode == 0:
        fail("germline invalid sex NA did not fail closed")
    if "config.sex must be XX or XY" not in proc.stderr:
        fail("germline invalid sex diagnostic missing: %s" % proc.stderr[-500:])
    if log:
        fail("germline invalid sex invoked a tool before failing closed")
    out = os.path.join(d, "results", "variant_calling", "varlociraptor",
                       "test", "test.scenario.varlociraptor.yaml")
    if os.path.exists(out):
        fail("germline invalid sex published scenario")
    if os.listdir(scratch):
        fail("germline invalid sex left scratch entries: %s" % sorted(os.listdir(scratch)))
    print("  germline invalid sex: fails closed before tools, scratch clean")


def check_tumor_only(base, tmp):
    rows = vg.SHEETS["tumor_only"]
    rule = "varlociraptor_call_tumor_only_tumoronly"
    cmd_def, _ = get_cmd(base, tmp, "tum-def", rule, rows)
    proc, d, log, scratch = run_shell(cmd_def, tmp, "tum-def")
    if proc.returncode != 0:
        fail("tumor-only default shell failed: %s" % proc.stderr[-800:])
    scen = os.path.join(d, "results", "variant_calling", "varlociraptor",
                        "test", "test.mutect2.scenario.varlociraptor.yaml")
    scenario_assertions(read_text(scen), "tumor-only default", "female", "0.0")
    if "ARG:--events" in log and "ARG:somatic_tumor_high" not in log:
        fail("tumor-only shell did not pass somatic events to filter-calls")
    if os.listdir(scratch):
        fail("tumor-only default left scratch entries: %s" % sorted(os.listdir(scratch)))
    print("  tumor-only default: sex=female, fraction=0.0, no placeholders")

    cmd_xy, _ = get_cmd(base, tmp, "tum-xy", rule, rows,
                        extra_args=["--arg", "sex=XY",
                                    "--arg", "varlociraptor_contamination=0.25"])
    proc, d, log, scratch = run_shell(cmd_xy, tmp, "tum-xy")
    if proc.returncode != 0:
        fail("tumor-only XY/0.25 shell failed: %s" % proc.stderr[-800:])
    scen = os.path.join(d, "results", "variant_calling", "varlociraptor",
                        "test", "test.mutect2.scenario.varlociraptor.yaml")
    text = read_text(scen)
    scenario_assertions(text, "tumor-only XY/0.25", "male", "0.25")
    male_fields = sum(1 for ln in text.splitlines() if ln.strip() == "sex: male")
    if male_fields != 2:
        fail("tumor-only XY expected 2 sex: male fields (tumor+normal), got %d"
             % male_fields)
    if os.listdir(scratch):
        fail("tumor-only XY/0.25 left scratch entries: %s" % sorted(os.listdir(scratch)))
    print("  tumor-only XY/0.25: both sample sexes=male, fraction=0.25")

    for label, value, diag in (
        ("bad-contam-high", "1.5", "must be a number in [0,1]"),
        ("bad-contam-text", "abc", "must be a number in [0,1]"),
        ("bad-contam-neg", "-0.1", "must be a number in [0,1]"),
    ):
        cmd, _ = get_cmd(base, tmp, "tum-" + label, rule, rows,
                         extra_args=["--arg", "varlociraptor_contamination=" + value])
        proc, d, log, scratch = run_shell(cmd, tmp, "tum-" + label)
        if proc.returncode == 0:
            fail("tumor-only invalid contamination %r did not fail closed" % value)
        if diag not in proc.stderr:
            fail("tumor-only invalid contamination %r diagnostic missing: %s"
                 % (value, proc.stderr[-500:]))
        if log:
            fail("tumor-only invalid contamination %r invoked a tool" % value)
        out = os.path.join(d, "results", "variant_calling", "varlociraptor",
                           "test", "test.mutect2.scenario.varlociraptor.yaml")
        if os.path.exists(out):
            fail("tumor-only invalid contamination %r published scenario" % value)
        if os.listdir(scratch):
            fail("tumor-only invalid contamination %r left scratch" % value)
    print("  tumor-only invalid contamination (1.5/abc/-0.1): fail closed before tools")


def check_mutations(base, tmp):
    rows_g = vg.SHEETS["paired"]
    rule_g = "varlociraptor_call_germline_cohort_test"
    rows_t = vg.SHEETS["tumor_only"]
    rule_t = "varlociraptor_call_tumor_only_tumoronly"

    # 1. Fixed-female template regression: mutate template sex to literal
    # female and run XY; assertion must catch it.
    germ = read_text(os.path.join(ASSETS, "varlociraptor_germline.yaml"))
    mut_assets = {"varlociraptor_germline.yaml": germ.replace("sex: ?sex_string", "sex: female", 1)}
    cmd, _ = get_cmd(base, tmp, "mut-fixed-female", rule_g, rows_g, extra_args=["--arg", "sex=XY"])
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-fixed-female", assets_override=mut_assets)
    scen = os.path.join(d, "results", "variant_calling", "varlociraptor",
                        "test", "test.scenario.varlociraptor.yaml")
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
    tum = read_text(os.path.join(ASSETS, "varlociraptor_tumor_only.yaml"))
    mut_assets = {"varlociraptor_tumor_only.yaml": tum.replace(
        "fraction: ?contamination", "fraction: 0.42", 1)}
    cmd, _ = get_cmd(base, tmp, "mut-fixed-contam", rule_t, rows_t,
                     extra_args=["--arg", "varlociraptor_contamination=0.25"])
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-fixed-contam", assets_override=mut_assets)
    scen = os.path.join(d, "results", "variant_calling", "varlociraptor",
                        "test", "test.mutect2.scenario.varlociraptor.yaml")
    if proc.returncode == 0 and os.path.exists(scen):
        text = read_text(scen)
        if "fraction: 0.42" in text and "fraction: 0.25" not in text:
            print("  mutation fixed-contamination template caught: 0.25 rendered 0.42")
        else:
            fail("mutation fixed-contamination template not caught")
    else:
        fail("mutation fixed-contamination setup unexpectedly failed: %s" % proc.stderr[-400:])

    # 3. Remove sex validation branch -> invalid NA no longer fails closed.
    wf = vg.workflow_for(base, True, True)
    old = '  *) die "config.sex must be XX or XY for varlociraptor scenario rendering, got \'$SEX\'" ;;'
    if wf.count(old) != 2:
        fail("expected 2 sex validation branches, found %d" % wf.count(old))
    mut_wf = wf.replace(old, '  *) SEX_STRING="female" ;;', 1)
    cmd, _ = get_cmd(base, tmp, "mut-sex-validation", rule_g, rows_g,
                     extra_args=["--arg", "sex=NA"], wf_text=mut_wf)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-sex-validation")
    if proc.returncode == 0 and "TOOL:varlociraptor" in log:
        print("  mutation removing sex validation caught: NA reached tools")
    else:
        fail("mutation removing sex validation was not caught: rc=%d stderr=%s"
             % (proc.returncode, proc.stderr[-400:]))

    # 4. Remove contamination validation -> invalid 1.5 reaches tools.
    old_contam = (
        "awk -v c=\"$CONTAM\" 'BEGIN { if (c !~ /^[0-9]+([.][0-9]+)?$/ || c + 0 < 0 || c + 0 > 1) exit 1 }' \\\n"
        "  || die \"config.varlociraptor_contamination must be a number in [0,1], got '$CONTAM'\""
    )
    if old_contam not in wf:
        fail("expected contamination validation block not found")
    mut_wf = wf.replace(old_contam, ": # contamination validation removed", 1)
    cmd, _ = get_cmd(base, tmp, "mut-contam-validation", rule_t, rows_t,
                     extra_args=["--arg", "varlociraptor_contamination=1.5"],
                     wf_text=mut_wf)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-contam-validation")
    if proc.returncode == 0 and "TOOL:varlociraptor" in log:
        print("  mutation removing contamination validation caught: 1.5 reached tools")
    else:
        fail("mutation removing contamination validation was not caught: rc=%d stderr=%s"
             % (proc.returncode, proc.stderr[-400:]))

    # 5. Remove unresolved-placeholder guard -> template with unknown
    # placeholder must be accepted and published (caught by output assertion).
    mut_assets = {"varlociraptor_germline.yaml": germ.replace(
        "sex: ?sex_string", "sex: ?sex_string\n    bogus: ?unknown_field", 1)}
    no_guard_wf = wf.replace(
        'if grep -Eq \'[?][a-z_]+\' "$SCENARIO"; then die "Varlociraptor scenario has unresolved yte placeholder(s): {input[3]}"; fi',
        ": # placeholder guard removed", 1)
    if no_guard_wf == wf:
        fail("expected germline placeholder guard not found")
    cmd, _ = get_cmd(base, tmp, "mut-guard", rule_g, rows_g,
                     wf_text=no_guard_wf, assets_override=mut_assets)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-guard", assets_override=mut_assets)
    if proc.returncode == 0:
        scen = os.path.join(d, "results", "variant_calling", "varlociraptor",
                            "test", "test.scenario.varlociraptor.yaml")
        text = read_text(scen)
        if "?" in text:
            print("  mutation removing placeholder guard caught: unresolved ? published")
        else:
            fail("mutation removing placeholder guard not caught (no ? in output)")
    else:
        fail("mutation removing placeholder guard unexpectedly failed: %s" % proc.stderr[-400:])

    # 6. Remove gsub substitution while keeping guard -> valid XY must fail.
    no_sub = wf.replace(
        "  gsub(\"[?]sex_string\", sex_string)\n", "", 1)
    if no_sub == wf:
        fail("expected tumor-only sex gsub not found")
    cmd, _ = get_cmd(base, tmp, "mut-sub", rule_t, rows_t,
                     extra_args=["--arg", "varlociraptor_contamination=0.25"],
                     wf_text=no_sub)
    proc, d, log, scratch = run_shell(cmd, tmp, "mut-sub")
    if proc.returncode != 0 and "unresolved yte placeholder" in proc.stderr:
        print("  mutation removing sex substitution caught by placeholder guard")
    else:
        fail("mutation removing sex substitution not caught: rc=%d stderr=%s"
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
    print("audit p3 varlociraptor rendering + mutation + docs checks PASS")


if __name__ == "__main__":
    main()

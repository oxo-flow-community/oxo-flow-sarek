#!/usr/bin/env python3
"""Gate matrix, mutation guards, and executed fail-closed shell tests for the
varlociraptor tumor-only leg.

The tumor-only leg consumes the mutect2 tumor-only candidate VCF, which is
only produced when call_mutect2 is true. Its when-gate must therefore require
both call_varlociraptor, call_mutect2, and an empty control (tumor-only pair
row); otherwise dry-run is green with a missing input and runtime consumes an
absent VCF.

This test runs the full matrix call_mutect2 (false/true) x
call_varlociraptor (false/true) x pair sheet (paired-only / empty-control
tumor-only-only / mixed), asserting positive and negative scheduling, empty
missing_inputs, and that every planned varlociraptor input has a scheduled
producer or an on-disk source. Mutation self-tests prove that removing
wildcard.control == '' or removing call_mutect2 from the gate is caught.
Executed shell tests render the real dry-run plan command and run it against
deterministic varlociraptor/bcftools stubs: valid inputs emit the declared
outputs; missing or empty candidate VCFs fail closed before any tool call.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKFLOW = os.path.join(ROOT, "main.oxoflow")
OXO = os.environ.get("OXO", "oxo-flow")
FIXTURE_ARGS = [
    "--arg", "fasta=test/fixtures/reference.fa",
    "--arg", "fasta_fai=test/fixtures/reference.fa.fai",
]
SHEETS = {
    "paired": [("pair1", "test", "test2")],
    "tumor_only": [("tumoronly", "test", "")],
    "mixed": [("pair1", "test", "test2"), ("tumoronly", "test", "")],
}
GATE_LINE = (
    'when = "config.call_varlociraptor && config.call_mutect2 '
    "&& wildcard.control == ''\""
)


def fail(msg):
    print("FAIL(varlociraptor gate): " + msg)
    sys.exit(1)


def set_flag(text, name, value):
    pat = r"(?m)^%s = (?:true|false)$" % re.escape(name)
    replacement = "%s = %s" % (name, "true" if value else "false")
    new_text, count = re.subn(pat, replacement, text, count=1)
    if count != 1:
        raise RuntimeError("expected one %r flag assignment, found %d" % (name, count))
    return new_text


def workflow_for(base, cm, cv):
    text = set_flag(base, "call_mutect2", cm)
    return set_flag(text, "call_varlociraptor", cv)


def prepare_case_tree(tmp, name, wf_text, rows):
    case_dir = tempfile.mkdtemp(prefix="case-" + name + "-", dir=tmp)
    for entry in ("assets", "envs", "raw", "test"):
        os.symlink(os.path.join(ROOT, entry), os.path.join(case_dir, entry))
    os.mkdir(os.path.join(case_dir, "config"))
    with open(os.path.join(case_dir, "config", "somatic_pairs.tsv"), "w",
              encoding="utf-8") as fh:
        fh.write("pair_id\texperiment\tcontrol\n")
        for pair_id, experiment, control in rows:
            fh.write("%s\t%s\t%s\n" % (pair_id, experiment, control))
    os.makedirs(os.path.join(case_dir, "fixtures"))
    with open(os.path.join(case_dir, "fixtures", "ref.dict"), "w",
              encoding="utf-8") as fh:
        fh.write("dict\n")
    with open(os.path.join(case_dir, "main.oxoflow"), "w",
              encoding="utf-8") as fh:
        fh.write(wf_text)
    return case_dir


def dry_run(wf_text, rows, tmp, name, extra_args=()):
    case_dir = prepare_case_tree(tmp, name, wf_text, rows)
    cmd = ([OXO, "dry-run", "main.oxoflow"] + FIXTURE_ARGS +
           list(extra_args) + ["--json"])
    proc = subprocess.run(
        cmd, cwd=case_dir, env=os.environ.copy(),
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    data = None
    if proc.stdout.strip():
        try:
            data = json.loads(proc.stdout)
        except ValueError:
            data = None
    return proc, data, case_dir


def check_combo(base, cm, cv, sheet_name, tmp):
    wf = workflow_for(base, cm, cv)
    rows = SHEETS[sheet_name]
    proc, data, case_dir = dry_run(
        wf, rows, tmp, "m-%s-%s-%s" % (
            "cm1" if cm else "cm0", "cv1" if cv else "cv0", sheet_name))
    label = "call_mutect2=%s call_varlociraptor=%s sheet=%s" % (
        "true" if cm else "false", "true" if cv else "false", sheet_name)
    errors = []
    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "")[-800:].strip()
        return label, ["dry-run exited %d: %s" % (proc.returncode, detail)]
    if data is None:
        detail = (proc.stderr or "")[-800:].strip()
        return label, ["dry-run produced no JSON: %s" % detail]
    if data.get("runnable") is not True:
        errors.append("runnable is not true: %r" % (data.get("runnable"),))
    if data.get("missing_inputs") != []:
        errors.append("missing_inputs non-empty: %r" % (data.get("missing_inputs"),))

    plan = data.get("plan") or []
    run_entries = [e for e in plan if e.get("status") == "run"]
    run_names = {e.get("name") for e in run_entries}

    expected_germline = set()
    if cv:
        expected_germline = {
            "varlociraptor_call_germline_cohort_test",
            "varlociraptor_call_germline_cohort_test2",
        }
    expected_tumor = set()
    if cv and cm:
        for pair_id, _experiment, control in rows:
            if control == "":
                expected_tumor.add("varlociraptor_call_tumor_only_%s" % pair_id)

    actual_germline = {
        n for n in run_names if n.startswith("varlociraptor_call_germline")}
    if actual_germline != expected_germline:
        errors.append("germline varlociraptor scheduled %s, expected %s" % (
            sorted(actual_germline), sorted(expected_germline)))
    actual_tumor = {
        n for n in run_names if n.startswith("varlociraptor_call_tumor_only")}
    if actual_tumor != expected_tumor:
        extra = sorted(actual_tumor - expected_tumor)
        missing = sorted(expected_tumor - actual_tumor)
        if extra:
            errors.append(
                "unexpected scheduled tumor-only varlociraptor: %s" % extra)
        if missing:
            errors.append(
                "missing expected tumor-only varlociraptor: %s" % missing)

    # Producer assertions: the candidate producer must be scheduled and every
    # planned varlociraptor input must be produced or present on disk.
    if cv:
        for sample in ("test", "test2"):
            producer = "gatk_haplotypecaller_cohort_%s" % sample
            if producer not in run_names:
                errors.append(
                    "haplotypecaller producer not scheduled: %s" % producer)
    if cv and cm:
        for pair_id, _experiment, control in rows:
            if control == "":
                base_prod = "gatk_mutect2_tumor_only_%s" % pair_id
                if not ({base_prod, base_prod + "_alleles"} & run_names):
                    errors.append(
                        "mutect2 tumor-only producer not scheduled: %s"
                        % base_prod)
    scheduled_outputs = set()
    for entry in run_entries:
        scheduled_outputs.update(entry.get("outputs_expanded") or [])
    for entry in run_entries:
        name = entry.get("name") or ""
        if not name.startswith("varlociraptor_"):
            continue
        for inp in entry.get("inputs_expanded") or []:
            if inp in scheduled_outputs:
                continue
            if os.path.exists(os.path.join(case_dir, inp)):
                continue
            errors.append(
                "%s: input %s is neither produced by a scheduled rule nor "
                "present on disk" % (name, inp))
    return label, errors


def check_mutation(base, label, replacement, cm, cv, sheet_name, tmp):
    if GATE_LINE not in base:
        fail("mutation %s: expected gate line not found in main.oxoflow" % label)
    mutant = base.replace(GATE_LINE, replacement, 1)
    case_label, errors = check_combo(mutant, cm, cv, sheet_name, tmp)
    if not errors:
        fail("mutation %s was not caught by matrix case %s"
             % (label, case_label))
    if not any("unexpected scheduled tumor-only varlociraptor" in e or
               "missing_inputs non-empty" in e
               for e in errors):
        fail("mutation %s failed for an unexpected reason: %s"
             % (label, " | ".join(errors)))
    print("  mutation %s caught (%s): %s" % (label, case_label, errors[0]))


VARLOC_STUB = r'''#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:varlociraptor"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
sub=${1:-}
shift || true
out=""; cand=""; bam=""; ap=""; scenario=""; obs=""; mode=""; fdr=""; events=0; atomic=0
pos=()
args=("$@")
i=0
while [ "$i" -lt "${#args[@]}" ]; do
    a=${args[$i]}
    case "$a" in
        --output) i=$((i + 1)); out=${args[$i]:-} ;;
        --candidates) i=$((i + 1)); cand=${args[$i]:-} ;;
        --bam|--bams) i=$((i + 1)); bam=${args[$i]:-} ;;
        --alignment-properties) i=$((i + 1)); ap=${args[$i]:-} ;;
        --scenario) i=$((i + 1)); scenario=${args[$i]:-} ;;
        --obs) i=$((i + 1)); obs=${args[$i]:-} ;;
        --mode) i=$((i + 1)); mode=${args[$i]:-} ;;
        --fdr) i=$((i + 1)); fdr=${args[$i]:-} ;;
        --events)
            i=$((i + 1))
            while [ "$i" -lt "${#args[@]}" ]; do
                case "${args[$i]}" in
                    -*) break ;;
                    *) events=$((events + 1)); i=$((i + 1)) ;;
                esac
            done
            i=$((i - 1))
            ;;
        --atomic-candidate-variants) atomic=1 ;;
        -*) ;;
        *) pos+=("$a") ;;
    esac
    i=$((i + 1))
done
case "$sub" in
    estimate)
        [ -n "$bam" ] && [ -s "$bam" ] || { echo "varlociraptor stub: missing/empty --bams" >&2; exit 2; }
        [ -n "$ap" ] || true
        printf '{"stub":"alignment-properties"}\n'
        ;;
    preprocess)
        [ -n "$cand" ] && [ -s "$cand" ] || { echo "varlociraptor stub: candidate VCF missing/empty: $cand" >&2; exit 2; }
        [ -n "$out" ] && [ -n "$ap" ] && [ -s "$ap" ] || exit 2
        [ "$atomic" = 1 ] || { echo "varlociraptor stub: --atomic-candidate-variants missing" >&2; exit 2; }
        printf 'bcf\n' > "$out"
        ;;
    call)
        [ -n "$out" ] && [ -n "$scenario" ] && [ -s "$scenario" ] || exit 2
        alias=""; f=""
        case "$obs" in
            normal=*) alias=normal; f=${obs#normal=} ;;
            tumor=*) alias=tumor; f=${obs#tumor=} ;;
            *)
                echo "varlociraptor call stub: --obs must bind normal= or tumor=, got '$obs'" >&2
                exit 2 ;;
        esac
        case "$f" in
            *.preprocess.bcf) ;;
            *)
                echo "varlociraptor call stub: --obs $alias=<path> must reference the preprocess BCF, got '$f'" >&2
                exit 2 ;;
        esac
        [ -n "$f" ] && [ -s "$f" ] || { echo "varlociraptor call stub: missing/empty preprocess BCF for $alias: $f" >&2; exit 2; }
        printf 'bcf\n' > "$out"
        ;;
    filter-calls)
        [ "$mode" = local-smart ] || exit 2
        [ "$events" -ge 1 ] || exit 2
        [ -n "$fdr" ] || exit 2
        found=0
        for p in "${pos[@]}"; do
            if [ -s "$p" ]; then found=1; fi
        done
        [ "$found" = 1 ] || exit 2
        printf 'bcf\n'
        ;;
    *)
        echo "varlociraptor stub: unexpected subcommand $sub" >&2
        exit 2
        ;;
esac
'''

BCFTOOLS_STUB = r'''#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:bcftools"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
sub=${1:-}
shift || true
[ "$sub" = sort ] || { echo "bcftools stub: unexpected subcommand $sub" >&2; exit 2; }
out=""; write_index=""; pos=()
args=("$@")
i=0
while [ "$i" -lt "${#args[@]}" ]; do
    a=${args[$i]}
    case "$a" in
        --output|-o) i=$((i + 1)); out=${args[$i]:-} ;;
        --write-index=tbi) write_index=tbi ;;
        --write-index) write_index=1 ;;
        --temp-dir|--output-type|-O) i=$((i + 1)) ;;
        -*) ;;
        *) pos+=("$a") ;;
    esac
    i=$((i + 1))
done
[ -n "$out" ] || exit 2
[ "${#pos[@]}" -ge 1 ] || exit 2
[ -s "${pos[0]}" ] || { echo "bcftools stub: missing input ${pos[0]}" >&2; exit 2; }
printf 'sorted\n' > "$out"
if [ -n "$write_index" ]; then printf 'tbi\n' > "$out.tbi"; fi
'''


def write_stub(path, text):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    os.chmod(path, 0o755)


def prepare_exec_dir(tmp, name):
    exec_dir = tempfile.mkdtemp(prefix="exec-" + name + "-", dir=tmp)
    os.symlink(os.path.join(ROOT, "test"), os.path.join(exec_dir, "test"))
    os.symlink(os.path.join(ROOT, "assets"), os.path.join(exec_dir, "assets"))
    os.makedirs(os.path.join(exec_dir, "fixtures"))
    with open(os.path.join(exec_dir, "fixtures", "ref.dict"), "w",
              encoding="utf-8") as fh:
        fh.write("dict\n")
    recal = os.path.join(exec_dir, "results", "recalibrated", "test")
    mut = os.path.join(exec_dir, "results", "variant_calling", "mutect2", "test")
    hap = os.path.join(
        exec_dir, "results", "variant_calling", "haplotypecaller", "test")
    os.makedirs(recal)
    os.makedirs(mut)
    os.makedirs(hap)
    for rel, body in (
        (os.path.join(recal, "test.recal.cram"), "cram\n"),
        (os.path.join(recal, "test.recal.cram.crai"), "crai\n"),
        (os.path.join(mut, "test.mutect2.vcf.gz"), "vcf\n"),
        (os.path.join(hap, "test.haplotypecaller.vcf.gz"), "vcf\n"),
    ):
        with open(rel, "w", encoding="utf-8") as fh:
            fh.write(body)
    bin_dir = os.path.join(exec_dir, "stub_bin")
    os.makedirs(bin_dir)
    write_stub(os.path.join(bin_dir, "varlociraptor"), VARLOC_STUB)
    write_stub(os.path.join(bin_dir, "bcftools"), BCFTOOLS_STUB)
    home = os.path.join(exec_dir, "home")
    scratch = os.path.join(exec_dir, "scratch")
    os.makedirs(home)
    os.makedirs(scratch)
    return exec_dir, bin_dir, home, scratch


MODULE = "varlociraptor_gate_test.py"


def record_execution(rule):
    """Append to the suite execution manifest only after a rendered rule
    shell actually ran and passed its output assertions."""
    manifest = os.environ.get("SAREK_EXECUTED_MANIFEST")
    if not manifest:
        return
    with open(manifest, "a", encoding="utf-8") as fh:
        fh.write("%s\t%s\n" % (rule, MODULE))


def run_rendered(exec_dir, bin_dir, home, scratch, log_path, cmd):
    env = os.environ.copy()
    env["PATH"] = bin_dir + os.pathsep + env.get("PATH", "")
    env["HOME"] = home
    env["TMPDIR"] = scratch
    env["STUB_LOG"] = log_path
    return subprocess.run(
        ["bash", "-c", cmd], cwd=exec_dir, env=env,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )


def parse_tool_calls(log_text):
    calls = []
    cur = None
    for line in log_text.splitlines():
        if line.startswith("TOOL:"):
            if cur is not None:
                calls.append(cur)
            cur = [line]
        elif cur is not None:
            cur.append(line)
    if cur is not None:
        calls.append(cur)
    return calls


def arg_after(call, flag):
    for i, tok in enumerate(call):
        if tok == "ARG:" + flag and i + 1 < len(call):
            nxt = call[i + 1]
            return nxt[len("ARG:"):] if nxt.startswith("ARG:") else nxt
    return None


def check_executed_shell(base, tmp):
    wf = workflow_for(base, True, True)
    proc, data, _case_dir = dry_run(
        wf, SHEETS["tumor_only"], tmp, "exec-plan",
        extra_args=["--arg", "dict=fixtures/ref.dict"])
    if proc.returncode != 0 or data is None:
        fail("executed shell test: plan dry-run failed: %s"
             % (proc.stderr or proc.stdout)[-500:])
    entry = None
    for item in data.get("plan") or []:
        if (item.get("name") == "varlociraptor_call_tumor_only_tumoronly" and
                item.get("status") == "run"):
            entry = item
            break
    if entry is None:
        fail("executed shell test: tumor-only varlociraptor rule not planned")
    cmd = entry.get("command") or ""
    if "Mutect2 tumor-only candidate VCF not found or empty" not in cmd:
        fail("executed shell test: rendered command omits candidate fail-closed guard")

    exec_dir, bin_dir, home, scratch = prepare_exec_dir(tmp, "valid")
    log_path = os.path.join(exec_dir, "stub.log")
    proc = run_rendered(exec_dir, bin_dir, home, scratch, log_path, cmd)
    if proc.returncode != 0:
        fail("executed valid tumor-only shell exited %d: %s"
             % (proc.returncode, (proc.stderr or proc.stdout)[-800:]))
    target = os.path.join(
        exec_dir, "results", "variant_calling", "varlociraptor", "test")
    for name in (
        "test.mutect2.alignment-properties.json",
        "test.mutect2.tumor_only.varlociraptor.vcf.gz",
        "test.mutect2.tumor_only.varlociraptor.vcf.gz.tbi",
        "test.mutect2.scenario.varlociraptor.yaml",
    ):
        path = os.path.join(target, name)
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            fail("executed valid tumor-only shell missing/empty output: %s" % name)
    with open(log_path, encoding="utf-8") as fh:
        log_text = fh.read()
    for needle in (
        "TOOL:varlociraptor",
        "ARG:--atomic-candidate-variants",
        "ARG:--candidates",
        "ARG:results/variant_calling/mutect2/test/test.mutect2.vcf.gz",
        "ARG:--obs",
        "ARG:local-smart",
        "ARG:somatic_tumor_high",
        "ARG:somatic_tumor_low",
        "TOOL:bcftools",
        "ARG:--write-index=tbi",
    ):
        if needle not in log_text:
            fail("executed valid shell stub log missing %r" % needle)
    calls = parse_tool_calls(log_text)
    pre_outs = [arg_after(c, "--output") for c in calls
                if c[:2] == ["TOOL:varlociraptor", "ARG:preprocess"]]
    obs_vals = [arg_after(c, "--obs") for c in calls
                if c[:2] == ["TOOL:varlociraptor", "ARG:call"]]
    if len(pre_outs) != 1 or len(obs_vals) != 1:
        fail("executed tumor-only shell: expected one preprocess and one call, got %r / %r"
             % (pre_outs, obs_vals))
    if not pre_outs[0] or not pre_outs[0].endswith("test.mutect2.preprocess.bcf"):
        fail("executed tumor-only shell: preprocess output wrong: %r" % pre_outs[0])
    if obs_vals[0] != "tumor=" + pre_outs[0]:
        fail("executed tumor-only shell: call --obs %r does not bind the preprocess BCF %r"
             % (obs_vals[0], pre_outs[0]))
    if any(v.endswith("test.mutect2.vcf.gz") for v in obs_vals):
        fail("executed tumor-only shell: raw candidate VCF passed to call --obs")
    if os.listdir(scratch):
        fail("executed valid shell left scratch entries: %s"
             % sorted(os.listdir(scratch)))
    print("  executed valid tumor-only shell: declared outputs emitted, "
          "preprocess BCF feeds call --obs tumor, scratch clean")
    record_execution("varlociraptor_call_tumor_only")

    for variant in ("missing", "empty"):
        exec_dir, bin_dir, home, scratch = prepare_exec_dir(tmp, variant)
        log_path = os.path.join(exec_dir, "stub.log")
        cand = os.path.join(
            exec_dir, "results", "variant_calling", "mutect2", "test",
            "test.mutect2.vcf.gz")
        if variant == "missing":
            os.unlink(cand)
        else:
            open(cand, "w", encoding="utf-8").close()
        proc = run_rendered(exec_dir, bin_dir, home, scratch, log_path, cmd)
        if proc.returncode == 0:
            fail("executed tumor-only shell did not fail closed on %s candidate"
                 % variant)
        if "Mutect2 tumor-only candidate VCF not found or empty" not in proc.stderr:
            fail("executed %s-candidate failure missing diagnostic: %s"
                 % (variant, proc.stderr[-500:]))
        if os.path.exists(log_path) and os.path.getsize(log_path) > 0:
            fail("executed %s-candidate shell invoked a tool before failing closed"
                 % variant)
        target = os.path.join(
            exec_dir, "results", "variant_calling", "varlociraptor", "test",
            "test.mutect2.tumor_only.varlociraptor.vcf.gz")
        if os.path.exists(target):
            fail("executed %s-candidate shell published output" % variant)
        if os.listdir(scratch):
            fail("executed %s-candidate shell left scratch entries: %s"
                 % (variant, sorted(os.listdir(scratch))))
    print("  executed missing/empty candidate shells fail closed before any tool call")


def check_executed_germline_shell(base, tmp):
    wf = workflow_for(base, True, True)
    proc, data, _case_dir = dry_run(
        wf, SHEETS["paired"], tmp, "exec-plan-germline",
        extra_args=["--arg", "dict=fixtures/ref.dict"])
    if proc.returncode != 0 or data is None:
        fail("germline executed shell test: plan dry-run failed: %s"
             % (proc.stderr or proc.stdout)[-500:])
    entry = None
    for item in data.get("plan") or []:
        if (item.get("name") == "varlociraptor_call_germline_cohort_test" and
                item.get("status") == "run"):
            entry = item
            break
    if entry is None:
        fail("germline executed shell test: germline varlociraptor rule not planned")
    cmd = entry.get("command") or ""
    exec_dir, bin_dir, home, scratch = prepare_exec_dir(tmp, "germline-valid")
    log_path = os.path.join(exec_dir, "stub.log")
    proc = run_rendered(exec_dir, bin_dir, home, scratch, log_path, cmd)
    if proc.returncode != 0:
        fail("executed valid germline shell exited %d: %s"
             % (proc.returncode, (proc.stderr or proc.stdout)[-800:]))
    target = os.path.join(
        exec_dir, "results", "variant_calling", "varlociraptor", "test")
    for name in (
        "test.alignment-properties.json",
        "test.haplotypecaller.germline.varlociraptor.vcf.gz",
        "test.haplotypecaller.germline.varlociraptor.vcf.gz.tbi",
        "test.scenario.varlociraptor.yaml",
    ):
        path = os.path.join(target, name)
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            fail("executed valid germline shell missing/empty output: %s" % name)
    with open(log_path, encoding="utf-8") as fh:
        log_text = fh.read()
    if "ARG:normal=" not in log_text:
        fail("executed valid germline shell did not pass --obs normal=<preprocess BCF>")
    if "ARG:germline" not in log_text:
        fail("executed valid germline shell did not pass --events germline")
    calls = parse_tool_calls(log_text)
    pre_outs = [arg_after(c, "--output") for c in calls
                if c[:2] == ["TOOL:varlociraptor", "ARG:preprocess"]]
    obs_vals = [arg_after(c, "--obs") for c in calls
                if c[:2] == ["TOOL:varlociraptor", "ARG:call"]]
    if len(pre_outs) != 1 or len(obs_vals) != 1:
        fail("executed germline shell: expected one preprocess and one call, got %r / %r"
             % (pre_outs, obs_vals))
    if not pre_outs[0] or not pre_outs[0].endswith("test.haplotypecaller.preprocess.bcf"):
        fail("executed germline shell: preprocess output wrong: %r" % pre_outs[0])
    if obs_vals[0] != "normal=" + pre_outs[0]:
        fail("executed germline shell: call --obs %r does not bind the preprocess BCF %r"
             % (obs_vals[0], pre_outs[0]))
    if any(v.endswith("test.haplotypecaller.vcf.gz") for v in obs_vals):
        fail("executed germline shell: raw candidate VCF passed to call --obs")
    if os.listdir(scratch):
        fail("executed valid germline shell left scratch entries: %s"
             % sorted(os.listdir(scratch)))
    print("  executed valid germline shell: declared outputs emitted, "
          "preprocess BCF feeds call --obs normal, scratch clean")
    record_execution("varlociraptor_call_germline")


def main():
    if os.sep not in OXO and shutil.which(OXO) is None:
        fail("oxo-flow binary not found: %s (set OXO=...)" % OXO)
    with open(WORKFLOW, encoding="utf-8") as fh:
        base = fh.read()
    if base.count(GATE_LINE) != 1:
        fail("main.oxoflow must contain exactly one tumor-only varlociraptor "
             "gate: %s" % GATE_LINE)

    failures = []
    with tempfile.TemporaryDirectory(prefix="sarek-varloc-gate-") as tmp:
        combos = 0
        for cm in (False, True):
            for cv in (False, True):
                for sheet_name in ("paired", "tumor_only", "mixed"):
                    label, errors = check_combo(base, cm, cv, sheet_name, tmp)
                    combos += 1
                    for error in errors:
                        failures.append("%s: %s" % (label, error))
        if failures:
            for error in failures:
                print("FAIL: " + error)
            sys.exit(1)
        print("  matrix: %d/%d combinations schedule exactly the expected "
              "varlociraptor instances with empty missing_inputs"
              % (combos, combos))

        check_mutation(
            base,
            "removing wildcard.control == ''",
            'when = "config.call_varlociraptor && config.call_mutect2"',
            True, True, "paired", tmp)
        check_mutation(
            base,
            "removing call_mutect2",
            'when = "config.call_varlociraptor && wildcard.control == \'\'"',
            False, True, "tumor_only", tmp)

        check_executed_shell(base, tmp)
        check_executed_germline_shell(base, tmp)

    print("varlociraptor gate matrix + mutation + executed shell checks PASS")


if __name__ == "__main__":
    main()

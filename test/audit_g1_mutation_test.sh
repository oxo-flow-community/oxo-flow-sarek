#!/usr/bin/env bash
# Executed old-logic mutation tests for the G1 scientific-audit fixes.
#
# Unlike the static contract assertions, each mutation below runs the
# pre-fix behavior (old shell/config/workflow) with the deterministic stubs or
# the real env-pin checker and asserts that the old logic fails while the new
# logic is covered by audit_g1_branch_test.sh / g1_dryrun_checks.sh.
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
. test/branch_stubs.sh
. test/audit_g1_stubs.sh
init_test_env
make_audit_stubs
mut_cleanup() {
    rm -f .g1-mutation-*.oxoflow
    rm -rf "$TMP"
}
trap mut_cleanup EXIT

mutate_replace() {
    python3 - "$1" "$2" "$3" <<'PY'
import sys
path, old, new = sys.argv[1], sys.argv[2], sys.argv[3]
text = open(path, encoding="utf-8").read()
if old not in text:
    raise SystemExit("mutation pattern not found in %s: %r" % (path, old[:100]))
open(path, "w", encoding="utf-8").write(text.replace(old, new, 1))
PY
}

echo "==> mutation 1: old non-strict shell publishes fake green after tool exits 1"
new_work mut_strict_old
render_rule gatk_mutect2_tumor_only "input[0]=fixtures/tumor.cram" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import re, sys
path = sys.argv[1]
text = open(path, encoding="utf-8").read()
text2, n = re.subn(r"(?m)^set -euo pipefail\s*\n", "", text, count=1)
if n != 1:
    raise SystemExit("could not strip strict mode")
open(path, "w", encoding="utf-8").write(text2)
PY
run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXIT_AFTER_WRITE=1 \
    || fail "mutation 1: old non-strict shell did not reproduce the fake green"
assert_nonempty "$W/results/variant_calling/mutect2/test/test.mutect2.vcf.gz"
assert_nonempty "$W/results/variant_calling/mutect2/test/test.mutect2.f1r2.tar.gz"
assert_contains "TOOL:gatk" "$W/stub.log"
assert_scratch_clean
echo "  old non-strict shell returns 0 and publishes outputs although gatk exited 1 (strict rule aborts)"

echo "==> mutation 2: invalid samtools merge -C fails against strict option parser"
new_work mut_merge_c
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
mkdir -p "$W/results/recalibrated/test/scatter"
printf 'cram\n' > "$W/results/recalibrated/test/scatter/chr1.recal.cram"
printf 'cram\n' > "$W/results/recalibrated/test/scatter/chr2.recal.cram"
render_rule merge_index_samtools \
    "input[0]=results/recalibrated/test/scatter/chr1.recal.cram" \
    "input[1]=results/recalibrated/test/scatter/chr2.recal.cram" > "$W/rule.sh"
mutate_replace "$W/rule.sh" \
    'MERGE_OUT=(-O cram,version=3.0 --reference "$REF")' \
    'MERGE_OUT=(-C --reference "$REF" -O cram,version=3.0)'
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "mutation 2: invalid samtools merge -C was accepted"
fi
assert_contains "invalid option -- 'C'" "$W/run.stderr"
assert_not_exists "$W/results/recalibrated/test/test.recal.cram"
assert_scratch_clean
echo "  old CRAM merge -C rejected by strict samtools stub"

echo "==> mutation 3: old CNVkit WGS check rejects real 0-byte antitarget BED"
new_work mut_cnvkit_wgs
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
mkdir -p "$W/results/recalibrated/test" "$W/results/recalibrated/test2"
printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
printf 'cram\n' > "$W/results/recalibrated/test2/test2.recal.cram"
render_rule cnvkit_batch \
    "input[0]=results/recalibrated/test/test.recal.cram" \
    "input[1]=results/recalibrated/test2/test2.recal.cram" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import re, sys
path = sys.argv[1]
text = open(path, encoding="utf-8").read()
pat = re.compile(
    r'  if \[ "\$kind" = "target" \]; then\n.*?\n  fi\n', re.S)
new = '  [ -s "$bed_src" ] || die "cnvkit.py batch produced an empty BED: $bed_src"\n'
text2, n = pat.subn(new, text, count=1)
if n != 1:
    raise SystemExit("could not mutate CNVkit BED loop")
text2 = text2.replace(
    'if [ "$name" = "antitarget.bed" ] && [ "false" != "true" ]; then',
    'if false; then', 1)
open(path, "w", encoding="utf-8").write(text2)
PY
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "mutation 3: old WGS empty-antitarget rejection did not fail"
fi
assert_contains "cnvkit.py batch produced an empty BED" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.cnr"
assert_scratch_clean
echo "  old WGS empty-antitarget check fails on real cnvkit contract (0-byte antitarget BED)"

echo "==> mutation 4: old CNVkit WES hybrid without --targets fails real contract"
new_work mut_cnvkit_wes
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
mkdir -p "$W/results/recalibrated/test" "$W/results/recalibrated/test2"
printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
printf 'cram\n' > "$W/results/recalibrated/test2/test2.recal.cram"
render_rule cnvkit_batch \
    "input[0]=results/recalibrated/test/test.recal.cram" \
    "input[1]=results/recalibrated/test2/test2.recal.cram" \
    "config.wes=true" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import re, sys
path = sys.argv[1]
text = open(path, encoding="utf-8").read()
pat = re.compile(
    r'if \[ "true" = "true" \] && \[ -z "\$TARGETS" \]; then\n.*?\nfi\n', re.S)
text2, n = pat.subn("", text, count=1)
if n != 1:
    raise SystemExit("could not remove CNVkit WES targets gate")
open(path, "w", encoding="utf-8").write(text2)
PY
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "mutation 4: old WES hybrid without targets was accepted"
fi
assert_contains "For the 'hybrid' sequencing method, option -t/--targets" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.cnr"
assert_scratch_clean
echo "  old WES hybrid call without --targets rejected by real-contract stub"

echo "==> mutation 5: old tumor-only Mutect2 without --f1r2-tar-gz fails"
new_work mut_tumor_only_f1r2
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
render_rule gatk_mutect2_tumor_only "input[0]=fixtures/tumor.cram" > "$W/rule.sh"
mutate_replace "$W/rule.sh" \
    ' --f1r2-tar-gz "$SCRATCH/res/test.mutect2.f1r2.tar.gz"' ''
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "mutation 5: tumor-only Mutect2 without f1r2 was accepted"
fi
assert_contains "Mutect2 stub: --f1r2-tar-gz missing" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/mutect2/test/test.mutect2.vcf.gz"
assert_scratch_clean
echo "  old tumor-only Mutect2 omission rejected (strict contract requires f1r2)"

echo "==> mutation 6: old tumor-only FilterMutectCalls without orientation priors fails"
new_work mut_tumor_only_priors
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
T="$W/results/variant_calling/mutect2/test"
mkdir -p "$T"
printf 'vcf\n' | gzip -c > "$T/test.mutect2.vcf.gz"
printf 'tbi\n' > "$T/test.mutect2.vcf.gz.tbi"
printf 'stats\n' > "$T/test.mutect2.stats"
printf 'priors\n' | gzip -c > "$T/test.mutect2.artifactprior.tar.gz"
render_rule gatk_filtermutectcalls_tumor_only \
    "input[0]=results/variant_calling/mutect2/test/test.mutect2.vcf.gz" \
    "input[1]=results/variant_calling/mutect2/test/test.mutect2.vcf.gz.tbi" \
    "input[2]=results/variant_calling/mutect2/test/test.mutect2.stats" \
    "input[3]=results/variant_calling/mutect2/test/test.mutect2.artifactprior.tar.gz" > "$W/rule.sh"
mutate_replace "$W/rule.sh" \
    ' --orientation-bias-artifact-priors results/variant_calling/mutect2/test/test.mutect2.artifactprior.tar.gz' ''
if run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_PRIORS=1; then
    fail "mutation 6: tumor-only FilterMutectCalls without orientation priors was accepted"
fi
assert_contains "FilterMutectCalls stub: --orientation-bias-artifact-priors missing" "$W/run.stderr"
assert_not_exists "$T/test.mutect2.filtered.vcf.gz"
assert_scratch_clean
echo "  old tumor-only FilterMutectCalls omission rejected (priors contract enforced)"

echo "==> mutation 7: old FilterMutectCalls .filtered.stats suffix fails"
new_work mut_filter_stats
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
T="$W/results/variant_calling/mutect2/test"
mkdir -p "$T"
printf 'vcf\n' | gzip -c > "$T/test.mutect2.vcf.gz"
printf 'tbi\n' > "$T/test.mutect2.vcf.gz.tbi"
printf 'stats\n' > "$T/test.mutect2.stats"
printf 'priors\n' | gzip -c > "$T/test.mutect2.artifactprior.tar.gz"
render_rule gatk_filtermutectcalls_tumor_only \
    "input[0]=results/variant_calling/mutect2/test/test.mutect2.vcf.gz" \
    "input[1]=results/variant_calling/mutect2/test/test.mutect2.vcf.gz.tbi" \
    "input[2]=results/variant_calling/mutect2/test/test.mutect2.stats" \
    "input[3]=results/variant_calling/mutect2/test/test.mutect2.artifactprior.tar.gz" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import sys
path = sys.argv[1]
text = open(path, encoding="utf-8").read()
old = ".filtered.vcf.gz.filteringStats.tsv"
if text.count(old) < 2:
    raise SystemExit("expected multiple filteringStats.tsv references")
open(path, "w", encoding="utf-8").write(text.replace(old, ".filtered.stats"))
PY
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "mutation 7: old .filtered.stats suffix did not fail"
fi
assert_contains "FilterMutectCalls did not produce required output" "$W/run.stderr"
assert_contains ".filtered.stats" "$W/run.stderr"
assert_not_exists "$T/test.mutect2.filtered.vcf.gz"
assert_scratch_clean
echo "  old .filtered.stats suffix fails against the real .filteringStats.tsv contract"

echo "==> mutation 8: old GetPileupSummaries without --intervals fails"
new_work mut_getpileup_intervals
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
printf 'vcf\n' | gzip -c > "$W/fixtures/contamination.vcf.gz"
printf 'tbi\n' > "$W/fixtures/contamination.vcf.gz.tbi"
render_rule gatk_getpileupsummaries_tumor_only \
    "input[0]=fixtures/tumor.cram" "input[1]=fixtures/contamination.vcf.gz" \
    "input[2]=fixtures/contamination.vcf.gz.tbi" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --intervals "$VARIANT"' ''
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "mutation 8: GetPileupSummaries without --intervals was accepted"
fi
assert_contains "GetPileupSummaries stub: --variant and --intervals are required" "$W/run.stderr"
assert_not_exists "$W/results/intermediates/variant_calling/mutect2/test/test.pileups.table"
assert_scratch_clean
echo "  old GetPileupSummaries missing --intervals rejected"

echo "==> mutation 9: deleting restored scatter rules makes downstream unreachable"
python3 - <<'PY'
import re
text = open("main.oxoflow", encoding="utf-8").read()
text = text.replace("scatter_gatk = false", "scatter_gatk = true", 1)
starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n", text)]
parts = []
prev = 0
removed = []
for i, st in enumerate(starts):
    end = starts[i + 1] if i + 1 < len(starts) else len(text)
    chunk = text[st:end]
    m = re.search(r'^name = "([^"]+)"', chunk, re.M)
    name = m.group(1) if m else ""
    if name in ("gatk_haplotypecaller_scatter", "gatk_mergevcfs_scatter"):
        removed.append(name)
        parts.append(text[prev:st])
        prev = end
parts.append(text[prev:])
if len(removed) != 2:
    raise SystemExit("expected to delete 2 scatter rules, deleted %r" % (removed,))
open(".g1-mutation-scatter.oxoflow", "w", encoding="utf-8").write("".join(parts))
PY
"$OXO" dry-run .g1-mutation-scatter.oxoflow \
    --arg fasta=test/fixtures/reference.fa \
    --arg fasta_fai=test/fixtures/reference.fa.fai > "$TMP/mut-scatter.out" 2>&1
grep -q "rule 'gatk_cnnscorevariants_cohort_test' is unreachable" "$TMP/mut-scatter.out" \
    || fail "mutation 9: deleted scatter rules did not reproduce unreachable downstream"
grep -q "rule 'gatk_filtervarianttranches_cohort_test' is unreachable" "$TMP/mut-scatter.out" \
    || fail "mutation 9: deleted scatter rules did not reproduce filtertranches unreachable"
rm -f .g1-mutation-scatter.oxoflow
echo "  old plan (missing scatter rules) reports downstream unreachable (current plan has none)"

echo "==> mutation 10: old exact env pins fail metadata dependency compatibility"
mutate_env_root() {
    local label=$1 spec=$2 old=$3 new=$4
    local root="$TMP/envroot-$label"
    mkdir -p "$root/envs"
    cp envs/*.yaml "$root/envs/"
    cp main.oxoflow "$root/main.oxoflow"
    python3 - "$root/envs/$spec" "$old" "$new" <<'PY'
import sys
path, old, new = sys.argv[1], sys.argv[2], sys.argv[3]
text = open(path, encoding="utf-8").read()
if old not in text:
    raise SystemExit("env mutation pattern not found: " + old)
open(path, "w", encoding="utf-8").write(text.replace(old, new, 1))
PY
    if SAREK_ROOT="$root" python3 test/env_pin_check.py > "$root/check.out" 2>&1; then
        fail "mutation 10 ($label): old env spec unexpectedly passed env-pin audit"
    fi
    cat "$root/check.out"
}
mutate_env_root deepvariant deepvariant.yaml \
    'pip=24.3.1=pyh8b19718_2' 'pip=24.3.1=pyh145f28c_2'
mutate_env_root freebayes_htslib freebayes.yaml \
    'htslib=1.21=h566b1c6_1' 'htslib=1.24=ha79157c_0'
mutate_env_root freebayes_samtools freebayes.yaml \
    'samtools=1.21=h96c455f_1' 'samtools=1.24=h9dcdb79_1'
mutate_env_root vcflib vcflib.yaml \
    'htslib=1.21=h566b1c6_1' 'htslib=1.22.1=h566b1c6_0'
mutate_env_root vep_htslib vep.yaml \
    'htslib=1.21=h5efdd21_0' 'htslib=1.21=h566b1c6_1'
# Closure validation must also catch transitive metadata contradictions even
# when every direct pin matches the witness (corrupt a closure package's
# dependency constraint and assert the audit fails).
root="$TMP/envroot-vep_closure"
mkdir -p "$root/envs" "$root/test"
cp envs/*.yaml "$root/envs/"
cp main.oxoflow "$root/main.oxoflow"
cp test/env_pin_check.py test/env_metadata.json "$root/test/"
python3 - "$root/test/env_metadata.json" <<'PY'
import json, sys
path = sys.argv[1]
data = json.load(open(path, encoding="utf-8"))
entry = data["solver_packages"]["perl-bio-samtools=1.43=pl5321he4a0461_4"]
entry["depends"] = [
    "libzlib >=1.3.1,<2.0a0" if d.startswith("libzlib ") else d
    for d in entry["depends"]]
open(path, "w", encoding="utf-8").write(json.dumps(data))
PY
if SAREK_ROOT="$root" python3 "$root/test/env_pin_check.py" > "$root/check.out" 2>&1; then
    fail "mutation 10 (vep_closure): corrupted closure metadata unexpectedly passed env-pin audit"
fi
cat "$root/check.out"
assert_contains "pip=24.3.1=pyh145f28c_2 requires python >=3.13.0a0, but pin is 3.10.14" \
    "$TMP/envroot-deepvariant/check.out"
assert_contains "freebayes=1.3.10=hbefcdb2_0 requires htslib >=1.21,<1.22.0a0, but pin is 1.24" \
    "$TMP/envroot-freebayes_htslib/check.out"
assert_contains "vcflib=1.0.14=h34261f4_0 requires htslib >=1.21,<1.22.0a0, but pin is 1.22.1" \
    "$TMP/envroot-vcflib/check.out"
assert_contains "pinned htslib=1.21=h566b1c6_1 does not match solved closure htslib=1.21=h5efdd21_0" \
    "$TMP/envroot-vep_htslib/check.out"
assert_contains "conflicting constraints on libzlib: perl-bio-samtools=1.43=pl5321he4a0461_4 wants >=1.2.13,<1.3.0a0, htslib=1.21=h566b1c6_1 wants >=1.3.1,<2.0a0" \
    "$TMP/envroot-vep_htslib/check.out"
assert_contains "perl-bio-samtools=1.43=pl5321he4a0461_4 requires libzlib >=1.3.1,<2.0a0, but solved closure resolves libzlib=1.2.13=h4ab18f5_6" \
    "$TMP/envroot-vep_closure/check.out"
echo "  old deepvariant/freebayes/vcflib/VEP pins and corrupted VEP closure metadata fail the audit"

echo "audit G1 executed mutation tests PASS"

#!/usr/bin/env bash
# Executed branch, failure-injection and old-logic mutation tests for the
# 2026-12-31 scientific-audit P2 fixes (nf-core/sarek 3.12.0 alignment):
#   S-P2-1 Strelka/Manta WES flags (--exome, --callRegions) and Strelka
#          somatic --indelCandidates from Manta candidate_small_indels
#   S-P2-2 VEP --fasta gated on config.vep_include_fasta (default false;
#          executed coverage also in audit_science_branch_test.sh)
#   S-P2-3 joint GenomicsDBImport --bypass-feature-reader / WES
#          --merge-input-intervals, MergeVcfs --SEQUENCE_DICTIONARY,
#          prepare_intervals target BED from .fai or config.intervals
#   S-P2-4 DeepVariant --regions, LoFreq -l, Control-FREEC mpileup -l
# Shells are extracted from main.oxoflow, rendered with real config tokens,
# and run with deterministic stub tools (no upstream data/network/conda).
set -euo pipefail
cd "$(dirname "$0")/.."
. test/branch_stubs.sh
. test/audit_g1_stubs.sh
init_test_env
make_audit_stubs

mutate_replace() {
    python3 - "$1" "$2" "$3" <<'PY'
import sys
path, old, new = sys.argv[1], sys.argv[2], sys.argv[3]
text = open(path, encoding="utf-8").read()
if old not in text:
    raise SystemExit("mutation pattern not found in %s: %r" % (path, old[:120]))
open(path, "w", encoding="utf-8").write(text.replace(old, new, 1))
PY
}

echo "==> S-P2-3 prepare_intervals target BED (default .fai, config.intervals, validation)"
new_work p2_prep_default
printf 'chr1\t1000\t0\t80\t81\nchr2\t2500\t1000\t80\t81\n' > "$W/fixtures/ref.fa.fai"
render_rule prepare_intervals > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" prepare_intervals=1 \
    || { cat "$W/run.stderr" >&2; fail "prepare_intervals default failed"; }
T="$W/results/intervals"
printf 'chr1\t0\t1000\nchr2\t0\t2500\n' > "$W/expected.bed"
cmp -s "$W/expected.bed" "$T/target.bed" || fail "prepare_intervals default target.bed rows mismatch"
assert_nonempty "$T/target.bed.gz"
gzip -t "$T/target.bed.gz" || fail "prepare_intervals target.bed.gz is not valid gzip"
assert_nonempty "$T/target.bed.gz.tbi"
assert_contains "TOOL:bgzip" "$W/stub.log"
assert_contains "ARG:-c" "$W/stub.log"
assert_contains "TOOL:tabix" "$W/stub.log"
assert_contains "ARG:bed" "$W/stub.log"
assert_scratch_clean

new_work p2_prep_user_bed
printf 'chr1\t1000\t0\t80\t81\n' > "$W/fixtures/ref.fa.fai"
printf 'chr1\t10\t20\nchr2\t0\t5\n' > "$W/fixtures/custom.bed"
render_rule prepare_intervals "config.intervals=fixtures/custom.bed" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "prepare_intervals custom BED failed"; }
cmp -s "$W/fixtures/custom.bed" "$W/results/intervals/target.bed" \
    || fail "prepare_intervals did not preserve config.intervals rows"
assert_scratch_clean

new_work p2_prep_stale
printf 'chr1\t1000\t0\t80\t81\n' > "$W/fixtures/ref.fa.fai"
mkdir -p "$W/results/intervals"
printf 'stale\n' > "$W/results/intervals/target.bed"
printf 'stale\n' > "$W/results/intervals/target.bed.gz"
printf 'stale\n' > "$W/results/intervals/target.bed.gz.tbi"
printf 'keep\n' > "$W/results/intervals/keep.txt"
render_rule prepare_intervals > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "prepare_intervals stale-cleanup run failed"; }
printf 'chr1\t0\t1000\n' > "$W/expected.bed"
cmp -s "$W/expected.bed" "$W/results/intervals/target.bed" \
    || fail "prepare_intervals stale output was not replaced"
assert_eq "$(cat "$W/results/intervals/keep.txt")" "keep" "prepare_intervals must not delete unrelated files"
assert_scratch_clean

new_work p2_prep_bad_bed
printf 'chr1\t50\t60\nchr1\t20\t30\n' > "$W/fixtures/unsorted.bed"
render_rule prepare_intervals "config.intervals=fixtures/unsorted.bed" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "prepare_intervals accepted an unsorted BED"
fi
assert_contains "target intervals must be a non-empty tab-separated coordinate-sorted BED" "$W/run.stderr"
assert_not_exists "$W/results/intervals/target.bed"
assert_scratch_clean

new_work p2_prep_bad_coords
printf 'chr1\t20\t10\n' > "$W/fixtures/badcoord.bed"
render_rule prepare_intervals "config.intervals=fixtures/badcoord.bed" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "prepare_intervals accepted a BED interval with end <= start"
fi
assert_contains "target intervals must be a non-empty tab-separated coordinate-sorted BED" "$W/run.stderr"
assert_not_exists "$W/results/intervals/target.bed"
assert_scratch_clean

new_work p2_prep_empty_bed
: > "$W/fixtures/empty.bed"
render_rule prepare_intervals "config.intervals=fixtures/empty.bed" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "prepare_intervals accepted an empty user BED"
fi
assert_contains "target intervals BED is empty: fixtures/empty.bed" "$W/run.stderr"
assert_scratch_clean

new_work p2_prep_missing_bed
render_rule prepare_intervals "config.intervals=fixtures/missing.bed" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "prepare_intervals accepted a missing user BED"
fi
assert_contains "target intervals BED not found: fixtures/missing.bed" "$W/run.stderr"
assert_scratch_clean

new_work p2_prep_missing_fai
render_rule prepare_intervals "config.fasta_fai=fixtures/missing.fai" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "prepare_intervals accepted a missing fasta .fai"
fi
assert_contains "reference FASTA index not found: fixtures/missing.fai" "$W/run.stderr"
assert_not_exists "$W/results/intervals/target.bed"
assert_scratch_clean

new_work p2_prep_mut_custom
printf 'chr1\t1000\t0\t80\t81\n' > "$W/fixtures/ref.fa.fai"
printf 'chr1\t10\t20\n' > "$W/fixtures/custom.bed"
render_rule prepare_intervals "config.intervals=fixtures/custom.bed" > "$W/rule.sh"
mutate_replace "$W/rule.sh" 'if [ -n "$INTERVALS" ]; then' 'if [ -n "" ]; then'
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "prepare_intervals custom-ignored mutation run failed"; }
printf 'chr1\t0\t1000\n' > "$W/expected_wrong.bed"
cmp -s "$W/expected_wrong.bed" "$W/results/intervals/target.bed" \
    || fail "prepare_intervals custom-intervals mutation was not observable"
echo "  prepare_intervals default .fai/custom/validation/failures/stale/mutation PASS"

echo "==> S-P2-1 Strelka germline: --callRegions, --exome WES/WGS, fail-closed, stale, mutations"
new_work p2_strelka_g_wgs
printf 'stale\n' > "$W/results/stale_marker"
mkdir -p "$W/results/variant_calling/strelka/test"
printf 'stale\n' > "$W/results/variant_calling/strelka/test/test.strelka.genome.vcf.gz"
render_rule strelka_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    STRELKA_REQUIRE_CALLREGIONS=1 STRELKA_FORBID_EXOME=1 \
    || { cat "$W/run.stderr" >&2; fail "strelka_germline WGS failed"; }
T="$W/results/variant_calling/strelka/test"
for f in test.strelka.genome.vcf.gz test.strelka.genome.vcf.gz.tbi \
         test.strelka.variants.vcf.gz test.strelka.variants.vcf.gz.tbi; do
    assert_nonempty "$T/$f"
done
assert_eq "$(gzip -dc "$T/test.strelka.genome.vcf.gz")" "genome" "strelka germline stale output not cleared/replaced"
assert_contains "ARG:--callRegions" "$W/stub.log"
case "$(next_arg "$W/stub.log" --callRegions)" in
    */ref/target.bed.gz) ;;
    *) fail "strelka_germline --callRegions does not point at staged target BED" ;;
esac
assert_not_contains "ARG:--exome" "$W/stub.log"
assert_scratch_clean

new_work p2_strelka_g_wes
render_rule strelka_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" \
    "config.wes=true" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    STRELKA_REQUIRE_CALLREGIONS=1 STRELKA_REQUIRE_EXOME=1 \
    || { cat "$W/run.stderr" >&2; fail "strelka_germline WES failed"; }
assert_contains "ARG:--exome" "$W/stub.log"
assert_contains "ARG:--callRegions" "$W/stub.log"
assert_scratch_clean

new_work p2_strelka_g_missing_bed
: > "$W/stub.log"
render_rule strelka_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/missing.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then fail "strelka_germline accepted missing target BED"; fi
assert_contains "target interval BED not found or empty: fixtures/missing.bed.gz" "$W/run.stderr"
assert_not_contains "TOOL:configureStrelkaGermlineWorkflow.py" "$W/stub.log"
assert_scratch_clean

new_work p2_strelka_g_missing_idx
: > "$W/stub.log"
render_rule strelka_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/missing.tbi" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then fail "strelka_germline accepted missing target BED index"; fi
assert_contains "target interval BED index not found or empty: fixtures/missing.tbi" "$W/run.stderr"
assert_not_contains "TOOL:configureStrelkaGermlineWorkflow.py" "$W/stub.log"
assert_scratch_clean

new_work p2_strelka_g_mut_callregions
render_rule strelka_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --callRegions "$TARGET_BED"' ''
if run_shell "$W" STUB_LOG="$W/stub.log" STRELKA_REQUIRE_CALLREGIONS=1; then
    fail "strelka_germline mutation: omitted --callRegions was accepted"
fi
assert_contains "--callRegions missing/empty" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/strelka/test/test.strelka.genome.vcf.gz"
assert_scratch_clean

new_work p2_strelka_g_mut_exome
render_rule strelka_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" \
    "config.wes=true" > "$W/rule.sh"
mutate_replace "$W/rule.sh" 'if [ "true" = "true" ]; then STRELKA_ARGS+=(--exome); fi' \
    'if [ "true" = "true" ]; then :; fi'
if run_shell "$W" STUB_LOG="$W/stub.log" STRELKA_REQUIRE_EXOME=1; then
    fail "strelka_germline mutation: WES --exome removal was accepted"
fi
assert_contains "--exome required for WES" "$W/run.stderr"
assert_scratch_clean
echo "  Strelka germline --callRegions/--exome/missing/stale/mutations PASS"

echo "==> S-P2-1 Strelka somatic: --callRegions, --exome, --indelCandidates gate, fail-closed, mutations"
new_work p2_strelka_s_no_manta
render_rule strelka_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" \
    "config.call_manta_somatic=false" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    STRELKA_REQUIRE_CALLREGIONS=1 STRELKA_FORBID_EXOME=1 STRELKA_FORBID_INDELCAND=1 \
    || { cat "$W/run.stderr" >&2; fail "strelka_somatic no-manta failed"; }
T="$W/results/variant_calling/strelkasomatic/test_vs_test2"
for f in test_vs_test2.strelka.somatic_snvs.vcf.gz test_vs_test2.strelka.somatic_indels.vcf.gz; do
    assert_nonempty "$T/$f"
done
assert_contains "ARG:--callRegions" "$W/stub.log"
case "$(next_arg "$W/stub.log" --callRegions)" in
    */ref/target.bed.gz) ;;
    *) fail "strelka_somatic --callRegions does not point at staged target BED" ;;
esac
assert_not_contains "ARG:--indelCandidates" "$W/stub.log"
assert_scratch_clean

new_work p2_strelka_s_with_manta_wes
C="$W/results/intermediates/variant_calling/mantasomatic/test_vs_test2"
mkdir -p "$C"
printf 'candidate-small-indels\n' > "$C/test_vs_test2.manta.candidate_small_indels.vcf.gz"
printf 'tbi\n' > "$C/test_vs_test2.manta.candidate_small_indels.vcf.gz.tbi"
render_rule strelka_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" \
    "config.call_manta_somatic=true" "config.wes=true" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    STRELKA_REQUIRE_CALLREGIONS=1 STRELKA_REQUIRE_EXOME=1 STRELKA_REQUIRE_INDELCAND=1 \
    || { cat "$W/run.stderr" >&2; fail "strelka_somatic manta+WES failed"; }
assert_contains "ARG:--exome" "$W/stub.log"
assert_contains "ARG:--indelCandidates" "$W/stub.log"
case "$(next_arg "$W/stub.log" --indelCandidates)" in
    */ref/manta.candidate_small_indels.vcf.gz) ;;
    *) fail "strelka_somatic --indelCandidates does not point at staged Manta candidate" ;;
esac
assert_scratch_clean

new_work p2_strelka_s_missing_cand
: > "$W/stub.log"
render_rule strelka_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" \
    "config.call_manta_somatic=true" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "strelka_somatic call_manta_somatic=true accepted missing candidate VCF"
fi
assert_contains "call_manta_somatic=true but Manta candidate small indels VCF is missing" "$W/run.stderr"
assert_not_contains "TOOL:configureStrelkaSomaticWorkflow.py" "$W/stub.log"
assert_scratch_clean

new_work p2_strelka_s_missing_cand_idx
C="$W/results/intermediates/variant_calling/mantasomatic/test_vs_test2"
mkdir -p "$C"
printf 'candidate-small-indels\n' > "$C/test_vs_test2.manta.candidate_small_indels.vcf.gz"
: > "$W/stub.log"
render_rule strelka_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" \
    "config.call_manta_somatic=true" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "strelka_somatic call_manta_somatic=true accepted missing candidate index"
fi
assert_contains "call_manta_somatic=true but Manta candidate small indels VCF index is missing" "$W/run.stderr"
assert_not_contains "TOOL:configureStrelkaSomaticWorkflow.py" "$W/stub.log"
assert_scratch_clean

new_work p2_strelka_s_mut_indelcand
C="$W/results/intermediates/variant_calling/mantasomatic/test_vs_test2"
mkdir -p "$C"
printf 'candidate-small-indels\n' > "$C/test_vs_test2.manta.candidate_small_indels.vcf.gz"
printf 'tbi\n' > "$C/test_vs_test2.manta.candidate_small_indels.vcf.gz.tbi"
render_rule strelka_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" \
    "config.call_manta_somatic=true" > "$W/rule.sh"
mutate_replace "$W/rule.sh" '  STRELKA_ARGS+=(--indelCandidates "$SCRATCH/ref/manta.candidate_small_indels.vcf.gz")' \
    '  :'
if run_shell "$W" STUB_LOG="$W/stub.log" STRELKA_REQUIRE_INDELCAND=1; then
    fail "strelka_somatic mutation: omitted --indelCandidates was accepted"
fi
assert_contains "--indelCandidates missing/empty" "$W/run.stderr"
assert_scratch_clean

new_work p2_strelka_s_mut_exome
render_rule strelka_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" \
    "config.wes=true" > "$W/rule.sh"
mutate_replace "$W/rule.sh" 'if [ "true" = "true" ]; then STRELKA_ARGS+=(--exome); fi' \
    'if [ "true" = "true" ]; then :; fi'
if run_shell "$W" STUB_LOG="$W/stub.log" STRELKA_REQUIRE_EXOME=1; then
    fail "strelka_somatic mutation: WES --exome removal was accepted"
fi
assert_contains "--exome required for WES" "$W/run.stderr"
assert_scratch_clean
echo "  Strelka somatic --callRegions/--exome/--indelCandidates/failures/mutations PASS"

echo "==> S-P2-1 Manta germline/somatic: --reference/--callRegions/--exome, outputs, stale, mutations"
new_work p2_manta_g_wgs
T="$W/results/variant_calling/manta/test"
mkdir -p "$T"
printf 'stale\n' > "$T/test.manta.diploid_sv.vcf.gz"
render_rule manta_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    MANTA_REQUIRE_CALLREGIONS=1 MANTA_FORBID_EXOME=1 \
    || { cat "$W/run.stderr" >&2; fail "manta_germline WGS failed"; }
assert_nonempty "$T/test.manta.diploid_sv.vcf.gz"
assert_nonempty "$T/test.manta.diploid_sv.vcf.gz.tbi"
assert_eq "$(gzip -dc "$T/test.manta.diploid_sv.vcf.gz")" "diploidSV" "manta germline stale output not cleared/replaced"
assert_contains "ARG:--reference" "$W/stub.log"
assert_not_contains "ARG:--referenceFasta" "$W/stub.log"
case "$(next_arg "$W/stub.log" --callRegions)" in
    */ref/target.bed.gz) ;;
    *) fail "manta_germline --callRegions does not point at staged target BED" ;;
esac
assert_not_contains "ARG:--exome" "$W/stub.log"
assert_scratch_clean

new_work p2_manta_g_wes
render_rule manta_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" \
    "config.wes=true" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    MANTA_REQUIRE_CALLREGIONS=1 MANTA_REQUIRE_EXOME=1 \
    || { cat "$W/run.stderr" >&2; fail "manta_germline WES failed"; }
assert_contains "ARG:--exome" "$W/stub.log"
assert_scratch_clean

new_work p2_manta_g_missing_output
render_rule manta_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log" MANTA_OMIT=diploidSV; then
    fail "manta_germline: missing diploidSV output was masked"
fi
assert_contains "Manta germline output missing or empty" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/manta/test/test.manta.diploid_sv.vcf.gz"
assert_scratch_clean

new_work p2_manta_g_missing_idx
render_rule manta_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/missing.tbi" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then fail "manta_germline accepted missing target BED index"; fi
assert_contains "target interval BED index not found or empty: fixtures/missing.tbi" "$W/run.stderr"
assert_scratch_clean

new_work p2_manta_g_mut_callregions
render_rule manta_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --callRegions "$TARGET_BED"' ''
if run_shell "$W" STUB_LOG="$W/stub.log" MANTA_REQUIRE_CALLREGIONS=1; then
    fail "manta_germline mutation: omitted --callRegions was accepted"
fi
assert_contains "--callRegions required" "$W/run.stderr"
assert_scratch_clean

new_work p2_manta_g_mut_exome
render_rule manta_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" \
    "config.wes=true" > "$W/rule.sh"
mutate_replace "$W/rule.sh" 'if [ "true" = "true" ]; then MANTA_ARGS+=(--exome); fi' \
    'if [ "true" = "true" ]; then :; fi'
if run_shell "$W" STUB_LOG="$W/stub.log" MANTA_REQUIRE_EXOME=1; then
    fail "manta_germline mutation: WES --exome removal was accepted"
fi
assert_contains "--exome required for WES" "$W/run.stderr"
assert_scratch_clean

new_work p2_manta_s_wes
SV="$W/results/variant_calling/mantasomatic/test_vs_test2"
CAND="$W/results/intermediates/variant_calling/mantasomatic/test_vs_test2"
mkdir -p "$SV" "$CAND"
printf 'stale\n' > "$SV/test_vs_test2.manta.somatic_sv.vcf.gz"
printf 'stale\n' > "$CAND/test_vs_test2.manta.candidate_small_indels.vcf.gz"
render_rule manta_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" \
    "config.wes=true" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    MANTA_REQUIRE_CALLREGIONS=1 MANTA_REQUIRE_EXOME=1 \
    || { cat "$W/run.stderr" >&2; fail "manta_somatic WES failed"; }
for f in "$SV/test_vs_test2.manta.somatic_sv.vcf.gz" "$SV/test_vs_test2.manta.somatic_sv.vcf.gz.tbi" \
         "$CAND/test_vs_test2.manta.candidate_small_indels.vcf.gz" "$CAND/test_vs_test2.manta.candidate_small_indels.vcf.gz.tbi"; do
    assert_nonempty "$f"
done
assert_eq "$(gzip -dc "$SV/test_vs_test2.manta.somatic_sv.vcf.gz")" "somaticSV" "manta somatic stale SV output not cleared"
assert_eq "$(gzip -dc "$CAND/test_vs_test2.manta.candidate_small_indels.vcf.gz")" "candidateSmallIndels" "manta somatic stale candidate output not cleared"
assert_contains "ARG:--reference" "$W/stub.log"
assert_not_contains "ARG:--referenceFasta" "$W/stub.log"
assert_contains "ARG:--exome" "$W/stub.log"
assert_contains "ARG:--normalBam" "$W/stub.log"
assert_contains "ARG:--tumorBam" "$W/stub.log"
case "$(next_arg "$W/stub.log" --callRegions)" in
    */ref/target.bed.gz) ;;
    *) fail "manta_somatic --callRegions does not point at staged target BED" ;;
esac
assert_scratch_clean

new_work p2_manta_s_missing_candidate
render_rule manta_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log" MANTA_OMIT=candidateSmallIndels; then
    fail "manta_somatic: missing candidateSmallIndels output was masked"
fi
assert_contains "Manta somatic output missing or empty" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/mantasomatic/test_vs_test2/test_vs_test2.manta.somatic_sv.vcf.gz"
assert_scratch_clean

new_work p2_manta_s_mut_exome
render_rule manta_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" \
    "config.wes=true" > "$W/rule.sh"
mutate_replace "$W/rule.sh" 'if [ "true" = "true" ]; then MANTA_ARGS+=(--exome); fi' \
    'if [ "true" = "true" ]; then :; fi'
if run_shell "$W" STUB_LOG="$W/stub.log" MANTA_REQUIRE_EXOME=1; then
    fail "manta_somatic mutation: WES --exome removal was accepted"
fi
assert_contains "--exome required for WES" "$W/run.stderr"
assert_scratch_clean
echo "  Manta germline/somatic --reference/--callRegions/--exome/outputs/stale/mutations PASS"

echo "==> S-P2-4 LoFreq -l target intervals + --call-indels, stale, failures, mutations"
new_work p2_lofreq_ok
printf '>chr1\nACGT\n' > "$W/fixtures/ref.fa"
T="$W/results/variant_calling/lofreq/test"
mkdir -p "$T"
printf 'stale\n' | gzip -c > "$T/test.lofreq.vcf.gz"
render_rule lofreq_call "input[0]=fixtures/tumor.cram" \
    "input[3]=fixtures/target.bed" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "lofreq_call failed"; }
assert_nonempty "$T/test.lofreq.vcf.gz"
assert_nonempty "$T/test.lofreq.vcf.gz.tbi"
assert_eq "$(gzip -dc "$T/test.lofreq.vcf.gz")" "lofreq-vcf" "lofreq stale output not cleared/replaced"
assert_contains "ARG:--call-indels" "$W/stub.log"
assert_contains "ARG:-l" "$W/stub.log"
case "$(next_arg "$W/stub.log" -l)" in
    */ref/target.bed) ;;
    *) fail "lofreq_call -l does not point at staged target BED" ;;
esac
assert_scratch_clean

new_work p2_lofreq_missing_bed
printf '>chr1\nACGT\n' > "$W/fixtures/ref.fa"
: > "$W/stub.log"
render_rule lofreq_call "input[0]=fixtures/tumor.cram" \
    "input[3]=fixtures/missing.bed" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then fail "lofreq_call accepted missing target BED"; fi
assert_contains "target interval BED not found or empty: fixtures/missing.bed" "$W/run.stderr"
assert_not_contains "TOOL:lofreq" "$W/stub.log"
assert_scratch_clean

new_work p2_lofreq_omit
printf '>chr1\nACGT\n' > "$W/fixtures/ref.fa"
render_rule lofreq_call "input[0]=fixtures/tumor.cram" \
    "input[3]=fixtures/target.bed" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log" LOFREQ_OMIT=1; then
    fail "lofreq_call: missing output was masked"
fi
assert_not_exists "$W/results/variant_calling/lofreq/test/test.lofreq.vcf.gz"
assert_scratch_clean

new_work p2_lofreq_tool_fail
printf '>chr1\nACGT\n' > "$W/fixtures/ref.fa"
render_rule lofreq_call "input[0]=fixtures/tumor.cram" \
    "input[3]=fixtures/target.bed" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log" LOFREQ_EXIT=7; then
    fail "lofreq_call: tool failure was masked"
fi
assert_not_exists "$W/results/variant_calling/lofreq/test/test.lofreq.vcf.gz"
assert_scratch_clean

new_work p2_lofreq_mut_l
printf '>chr1\nACGT\n' > "$W/fixtures/ref.fa"
render_rule lofreq_call "input[0]=fixtures/tumor.cram" \
    "input[3]=fixtures/target.bed" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' -l "$TARGET_BED"' ''
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "lofreq_call mutation: omitted -l was accepted"
fi
assert_contains "lofreq stub: -l target intervals missing or empty" "$W/run.stderr"
assert_scratch_clean

new_work p2_lofreq_mut_indels
printf '>chr1\nACGT\n' > "$W/fixtures/ref.fa"
render_rule lofreq_call "input[0]=fixtures/tumor.cram" \
    "input[3]=fixtures/target.bed" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --call-indels' ''
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "lofreq_call mutation: omitted --call-indels was accepted"
fi
assert_contains "lofreq stub: --call-indels missing" "$W/run.stderr"
assert_scratch_clean
echo "  LoFreq -l/--call-indels/stale/missing-output/tool-failure/mutations PASS"

echo "==> S-P2-4 Control-FREEC mpileup -l on both legs, failure, mutation"
new_work p2_freec_mpileup
render_rule controlfreec_mpileup "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/normal.cram" "input[2]=fixtures/target.bed" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" SAMTOOLS_REQUIRE_MPILEUP_L=1 \
    || { cat "$W/run.stderr" >&2; fail "controlfreec_mpileup failed"; }
T="$W/results/work/controlfreec/test_vs_test2"
assert_nonempty "$T/normal.mpileup.gz"
assert_nonempty "$T/tumor.mpileup.gz"
assert_eq "$(grep -c '^ARG:-l$' "$W/stub.log")" "2" "controlfreec_mpileup: -l on both legs"
case "$(next_arg "$W/stub.log" -l)" in
    */ref/target.bed) ;;
    *) fail "controlfreec_mpileup -l does not point at staged target BED" ;;
esac
assert_scratch_clean

new_work p2_freec_mpileup_missing_bed
: > "$W/stub.log"
render_rule controlfreec_mpileup "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/normal.cram" "input[2]=fixtures/missing.bed" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "controlfreec_mpileup accepted missing target BED"
fi
assert_contains "target interval BED not found or empty: fixtures/missing.bed" "$W/run.stderr"
assert_not_contains "TOOL:samtools" "$W/stub.log"
assert_scratch_clean

new_work p2_freec_mpileup_mut_l
render_rule controlfreec_mpileup "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/normal.cram" "input[2]=fixtures/target.bed" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import sys
p = sys.argv[1]
s = open(p, encoding="utf-8").read()
old = ' -l "$TARGET_BED"'
if s.count(old) != 2:
    raise SystemExit("expected two -l flags, found %d" % s.count(old))
open(p, "w", encoding="utf-8").write(s.replace(old, ""))
PY
if run_shell "$W" STUB_LOG="$W/stub.log" SAMTOOLS_REQUIRE_MPILEUP_L=1; then
    fail "controlfreec_mpileup mutation: omitted -l was accepted"
fi
assert_contains "samtools mpileup stub: -l target intervals missing or empty" "$W/run.stderr"
assert_not_exists "$W/results/work/controlfreec/test_vs_test2/normal.mpileup.gz"
assert_scratch_clean
echo "  Control-FREEC mpileup -l both legs/missing-bed/mutation PASS"

echo "==> S-P2-4 DeepVariant --regions target BED, config.intervals propagation, no par_regions_bed"
new_work p2_dv_wgs
render_rule deepvariant "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    DEEPVARIANT_REQUIRE_REGIONS=1 DEEPVARIANT_FORBID_PAR=1 \
    || { cat "$W/run.stderr" >&2; fail "deepvariant WGS failed"; }
T="$W/results/variant_calling/deepvariant/test"
for f in test.deepvariant.vcf.gz test.deepvariant.vcf.gz.tbi \
         test.deepvariant.g.vcf.gz test.deepvariant.g.vcf.gz.tbi; do
    assert_nonempty "$T/$f"
done
reg_arg=$(grep '^ARG:--regions=' "$W/stub.log" | head -1 | sed 's/^ARG:--regions=//')
case "$reg_arg" in
    */ref/target.bed) ;;
    *) fail "deepvariant --regions does not point at staged target BED: $reg_arg" ;;
esac
assert_not_contains "ARG:--par_regions_bed" "$W/stub.log"
assert_contains "ARG:--model_type=WGS" "$W/stub.log"
assert_scratch_clean

new_work p2_dv_custom_bed
printf 'chr1\t1000\t0\t80\t81\n' > "$W/fixtures/ref.fa.fai"
printf 'chr3\t5\t15\n' > "$W/fixtures/custom.bed"
render_rule prepare_intervals "config.intervals=fixtures/custom.bed" > "$W/prep.sh"
mv "$W/prep.sh" "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/prep.log" \
    || { cat "$W/run.stderr" >&2; fail "prepare_intervals before deepvariant failed"; }
cmp -s "$W/fixtures/custom.bed" "$W/results/intervals/target.bed" \
    || fail "prepare_intervals did not publish custom intervals for deepvariant"
render_rule deepvariant "input[0]=fixtures/tumor.cram" \
    "input[1]=results/intervals/target.bed" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    DEEPVARIANT_REQUIRE_REGIONS=1 DEEPVARIANT_FORBID_PAR=1 \
    DEEPVARIANT_DUMP_REGIONS="$W/dv_regions.dump" \
    || { cat "$W/run.stderr" >&2; fail "deepvariant with custom intervals failed"; }
reg_arg=$(grep '^ARG:--regions=' "$W/stub.log" | head -1 | sed 's/^ARG:--regions=//')
case "$reg_arg" in
    */ref/target.bed) ;;
    *) fail "deepvariant --regions does not point at staged target BED: $reg_arg" ;;
esac
cmp -s "$W/fixtures/custom.bed" "$W/dv_regions.dump" \
    || fail "deepvariant --regions content did not propagate config.intervals via prepare_intervals"
assert_not_contains "ARG:--par_regions_bed" "$W/stub.log"
assert_scratch_clean

new_work p2_dv_missing_bed
: > "$W/stub.log"
render_rule deepvariant "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/missing.bed" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "deepvariant accepted missing target BED"
fi
assert_contains "target interval BED not found or empty: fixtures/missing.bed" "$W/run.stderr"
assert_not_contains "TOOL:run_deepvariant" "$W/stub.log"
assert_scratch_clean

new_work p2_dv_mut_regions
render_rule deepvariant "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --regions="$TARGET_BED"' ''
if run_shell "$W" STUB_LOG="$W/stub.log" DEEPVARIANT_REQUIRE_REGIONS=1; then
    fail "deepvariant mutation: omitted --regions was accepted"
fi
assert_contains "run_deepvariant stub: --regions missing or empty" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/deepvariant/test/test.deepvariant.vcf.gz"
assert_scratch_clean
echo "  DeepVariant --regions/custom-intervals/missing-bed/mutation PASS"

echo "==> S-P2-3 GenomicsDBImport --bypass-feature-reader + WES --merge-input-intervals"
new_work p2_gdb_joint_wgs
mkdir -p "$W/results/intervals" \
         "$W/results/variant_calling/haplotypecaller/test" \
         "$W/results/variant_calling/haplotypecaller/test2" \
         "$W/results/variant_calling/haplotypecaller/joint_variant_calling/whole_genome.joint"
printf 'chr1\t0\t1000\n' > "$W/results/intervals/target.bed"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test2/test2.haplotypecaller.g.vcf.gz"
printf 'stale\n' > "$W/results/variant_calling/haplotypecaller/joint_variant_calling/whole_genome.joint/stale.txt"
render_rule gatk_genomicsdbimport \
    "input[0]=results/intervals/target.bed" \
    "input[1]=results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz" \
    "input[2]=results/variant_calling/haplotypecaller/test2/test2.haplotypecaller.g.vcf.gz" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    GATK_REQUIRE_GENDB_BYPASS=1 GATK_FORBID_GENDB_MERGE=1 \
    || { cat "$W/run.stderr" >&2; fail "GenomicsDB joint WGS failed"; }
J="$W/results/variant_calling/haplotypecaller/joint_variant_calling/whole_genome.joint"
assert_nonempty "$J/callset.json"
assert_not_exists "$J/stale.txt"
assert_contains "ARG:--bypass-feature-reader" "$W/stub.log"
assert_contains "ARG:--intervals" "$W/stub.log"
assert_eq "$(next_arg "$W/stub.log" --intervals)" "results/intervals/target.bed" "joint GenomicsDB intervals"
assert_not_contains "ARG:--merge-input-intervals" "$W/stub.log"
assert_scratch_clean

new_work p2_gdb_joint_wes
mkdir -p "$W/results/intervals" \
         "$W/results/variant_calling/haplotypecaller/test" \
         "$W/results/variant_calling/haplotypecaller/test2"
printf 'chr1\t0\t1000\n' > "$W/results/intervals/target.bed"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test2/test2.haplotypecaller.g.vcf.gz"
render_rule gatk_genomicsdbimport \
    "input[0]=results/intervals/target.bed" \
    "input[1]=results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz" \
    "input[2]=results/variant_calling/haplotypecaller/test2/test2.haplotypecaller.g.vcf.gz" \
    "config.wes=true" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    GATK_REQUIRE_GENDB_BYPASS=1 GATK_REQUIRE_GENDB_MERGE=1 \
    || { cat "$W/run.stderr" >&2; fail "GenomicsDB joint WES failed"; }
assert_contains "ARG:--bypass-feature-reader" "$W/stub.log"
assert_contains "ARG:--merge-input-intervals" "$W/stub.log"
assert_scratch_clean

new_work p2_gdb_scatter_wes
mkdir -p "$W/results/intervals" \
         "$W/results/variant_calling/haplotypecaller/test/scatter" \
         "$W/results/variant_calling/haplotypecaller/test2/scatter"
printf 'interval\n' | gzip -c > "$W/results/intervals/chr1.bed.gz"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test/scatter/chr1.haplotypecaller.g.vcf.gz"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test2/scatter/chr1.haplotypecaller.g.vcf.gz"
render_rule gatk_genomicsdbimport_scatter "chr=chr1" \
    "input[0]=results/intervals/chr1.bed.gz" \
    "input[1]=results/variant_calling/haplotypecaller/test/scatter/chr1.haplotypecaller.g.vcf.gz" \
    "input[2]=results/variant_calling/haplotypecaller/test2/scatter/chr1.haplotypecaller.g.vcf.gz" \
    "config.wes=true" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    GATK_REQUIRE_GENDB_BYPASS=1 GATK_REQUIRE_GENDB_MERGE=1 \
    || { cat "$W/run.stderr" >&2; fail "GenomicsDB scatter WES failed"; }
J="$W/results/variant_calling/haplotypecaller/joint_variant_calling/scatter/chr1.joint"
assert_nonempty "$J/callset.json"
assert_contains "ARG:--bypass-feature-reader" "$W/stub.log"
assert_contains "ARG:--merge-input-intervals" "$W/stub.log"
assert_scratch_clean

new_work p2_gdb_mut_bypass
mkdir -p "$W/results/intervals" "$W/results/variant_calling/haplotypecaller/test"
printf 'chr1\t0\t1000\n' > "$W/results/intervals/target.bed"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz"
render_rule gatk_genomicsdbimport \
    "input[0]=results/intervals/target.bed" \
    "input[1]=results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --bypass-feature-reader' ''
if run_shell "$W" STUB_LOG="$W/stub.log" GATK_REQUIRE_GENDB_BYPASS=1; then
    fail "GenomicsDB mutation: omitted --bypass-feature-reader was accepted"
fi
assert_contains "GenomicsDBImport stub: --bypass-feature-reader missing" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/haplotypecaller/joint_variant_calling/whole_genome.joint/callset.json"
assert_scratch_clean

new_work p2_gdb_mut_merge
mkdir -p "$W/results/intervals" "$W/results/variant_calling/haplotypecaller/test"
printf 'chr1\t0\t1000\n' > "$W/results/intervals/target.bed"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz"
render_rule gatk_genomicsdbimport \
    "input[0]=results/intervals/target.bed" \
    "input[1]=results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz" \
    "config.wes=true" > "$W/rule.sh"
mutate_replace "$W/rule.sh" 'if [ "true" = "true" ]; then GENDB_ARGS+=(--merge-input-intervals); fi' \
    'if [ "true" = "true" ]; then :; fi'
if run_shell "$W" STUB_LOG="$W/stub.log" GATK_REQUIRE_GENDB_MERGE=1; then
    fail "GenomicsDB mutation: omitted WES --merge-input-intervals was accepted"
fi
assert_contains "GenomicsDBImport stub: --merge-input-intervals missing for WES" "$W/run.stderr"
assert_scratch_clean

new_work p2_gdb_scatter_mut_bypass
mkdir -p "$W/results/intervals" "$W/results/variant_calling/haplotypecaller/test/scatter"
printf 'interval\n' | gzip -c > "$W/results/intervals/chr1.bed.gz"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test/scatter/chr1.haplotypecaller.g.vcf.gz"
render_rule gatk_genomicsdbimport_scatter "chr=chr1" \
    "input[0]=results/intervals/chr1.bed.gz" \
    "input[1]=results/variant_calling/haplotypecaller/test/scatter/chr1.haplotypecaller.g.vcf.gz" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --bypass-feature-reader' ''
if run_shell "$W" STUB_LOG="$W/stub.log" GATK_REQUIRE_GENDB_BYPASS=1; then
    fail "GenomicsDB scatter mutation: omitted --bypass-feature-reader was accepted"
fi
assert_contains "GenomicsDBImport stub: --bypass-feature-reader missing" "$W/run.stderr"
assert_scratch_clean
echo "  GenomicsDBImport joint/scatter bypass+WES merge/mutations PASS"

echo "==> S-P2-3 MergeVcfs --SEQUENCE_DICTIONARY on all 3 rules, missing dict, mutations"
new_work p2_mv_joint
printf 'dict\n' > "$W/fixtures/ref.dict"
J="$W/results/variant_calling/haplotypecaller/joint_variant_calling"
mkdir -p "$J"
printf 'sort1\n' | gzip -c > "$J/whole_genome.sort.vcf.gz"
printf 'sort2\n' | gzip -c > "$J/other.sort.vcf.gz"
render_rule gatk_mergevcfs_joint > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" GATK_REQUIRE_DICT=1 \
    || { cat "$W/run.stderr" >&2; fail "MergeVcfs joint failed"; }
assert_nonempty "$J/joint_germline.vcf.gz"
assert_nonempty "$J/joint_germline.vcf.gz.tbi"
assert_eq "$(grep -c '^ARG:--INPUT$' "$W/stub.log")" "2" "MergeVcfs joint --INPUT count"
assert_contains "ARG:--SEQUENCE_DICTIONARY" "$W/stub.log"
case "$(next_arg "$W/stub.log" --SEQUENCE_DICTIONARY)" in
    */ref/reference.dict) ;;
    *) fail "MergeVcfs joint --SEQUENCE_DICTIONARY does not point at staged dict" ;;
esac
assert_scratch_clean

new_work p2_mv_scatter
printf 'dict\n' > "$W/fixtures/ref.dict"
S="$W/results/variant_calling/haplotypecaller/test/scatter"
mkdir -p "$S"
printf 'chr1\n' | gzip -c > "$S/chr1.haplotypecaller.vcf.gz"
printf 'chr2\n' | gzip -c > "$S/chr2.haplotypecaller.vcf.gz"
render_rule gatk_mergevcfs_scatter \
    "input[0]=results/variant_calling/haplotypecaller/test/scatter/chr1.haplotypecaller.vcf.gz" \
    "input[1]=results/variant_calling/haplotypecaller/test/scatter/chr2.haplotypecaller.vcf.gz" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" GATK_REQUIRE_DICT=1 \
    || { cat "$W/run.stderr" >&2; fail "MergeVcfs scatter failed"; }
assert_nonempty "$W/results/variant_calling/haplotypecaller/test/test.haplotypecaller.vcf.gz"
assert_nonempty "$W/results/variant_calling/haplotypecaller/test/test.haplotypecaller.vcf.gz.tbi"
assert_eq "$(grep -c '^ARG:--INPUT$' "$W/stub.log")" "2" "MergeVcfs scatter --INPUT count"
assert_contains "ARG:--SEQUENCE_DICTIONARY" "$W/stub.log"
case "$(next_arg "$W/stub.log" --SEQUENCE_DICTIONARY)" in
    */ref/reference.dict) ;;
    *) fail "MergeVcfs scatter --SEQUENCE_DICTIONARY does not point at staged dict" ;;
esac
assert_scratch_clean

new_work p2_mv_joint_scatter
printf 'dict\n' > "$W/fixtures/ref.dict"
S="$W/results/variant_calling/haplotypecaller/joint_variant_calling/scatter"
mkdir -p "$S"
printf 'chr1\n' | gzip -c > "$S/chr1.sort.vcf.gz"
printf 'chr2\n' | gzip -c > "$S/chr2.sort.vcf.gz"
render_rule gatk_mergevcfs_joint_scatter \
    "input[0]=results/variant_calling/haplotypecaller/joint_variant_calling/scatter/chr1.sort.vcf.gz" \
    "input[1]=results/variant_calling/haplotypecaller/joint_variant_calling/scatter/chr2.sort.vcf.gz" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" GATK_REQUIRE_DICT=1 \
    || { cat "$W/run.stderr" >&2; fail "MergeVcfs joint_scatter failed"; }
assert_nonempty "$W/results/variant_calling/haplotypecaller/joint_variant_calling/joint_germline.vcf.gz"
assert_nonempty "$W/results/variant_calling/haplotypecaller/joint_variant_calling/joint_germline.vcf.gz.tbi"
assert_eq "$(grep -c '^ARG:--INPUT$' "$W/stub.log")" "2" "MergeVcfs joint_scatter --INPUT count"
assert_contains "ARG:--SEQUENCE_DICTIONARY" "$W/stub.log"
case "$(next_arg "$W/stub.log" --SEQUENCE_DICTIONARY)" in
    */ref/reference.dict) ;;
    *) fail "MergeVcfs joint_scatter --SEQUENCE_DICTIONARY does not point at staged dict" ;;
esac
assert_scratch_clean

new_work p2_mv_missing_dict
J="$W/results/variant_calling/haplotypecaller/joint_variant_calling"
mkdir -p "$J"
printf 'sort1\n' | gzip -c > "$J/whole_genome.sort.vcf.gz"
: > "$W/stub.log"
render_rule gatk_mergevcfs_joint "config.dict=fixtures/missing.dict" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "MergeVcfs joint accepted missing sequence dictionary"
fi
assert_contains "reference sequence dictionary not found: fixtures/missing.dict" "$W/run.stderr"
assert_not_contains "TOOL:gatk" "$W/stub.log"
assert_scratch_clean

new_work p2_mv_mut_joint
printf 'dict\n' > "$W/fixtures/ref.dict"
J="$W/results/variant_calling/haplotypecaller/joint_variant_calling"
mkdir -p "$J"
printf 'sort1\n' | gzip -c > "$J/whole_genome.sort.vcf.gz"
render_rule gatk_mergevcfs_joint > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --SEQUENCE_DICTIONARY "$REF_DICT"' ''
if run_shell "$W" STUB_LOG="$W/stub.log" GATK_REQUIRE_DICT=1; then
    fail "MergeVcfs joint mutation: omitted --SEQUENCE_DICTIONARY was accepted"
fi
assert_contains "MergeVcfs stub: --SEQUENCE_DICTIONARY missing" "$W/run.stderr"
assert_not_exists "$J/joint_germline.vcf.gz"
assert_scratch_clean

new_work p2_mv_mut_scatter
printf 'dict\n' > "$W/fixtures/ref.dict"
S="$W/results/variant_calling/haplotypecaller/test/scatter"
mkdir -p "$S"
printf 'chr1\n' | gzip -c > "$S/chr1.haplotypecaller.vcf.gz"
render_rule gatk_mergevcfs_scatter \
    "input[0]=results/variant_calling/haplotypecaller/test/scatter/chr1.haplotypecaller.vcf.gz" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --SEQUENCE_DICTIONARY "$REF_DICT"' ''
if run_shell "$W" STUB_LOG="$W/stub.log" GATK_REQUIRE_DICT=1; then
    fail "MergeVcfs scatter mutation: omitted --SEQUENCE_DICTIONARY was accepted"
fi
assert_contains "MergeVcfs stub: --SEQUENCE_DICTIONARY missing" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/haplotypecaller/test/test.haplotypecaller.vcf.gz"
assert_scratch_clean

new_work p2_mv_mut_joint_scatter
printf 'dict\n' > "$W/fixtures/ref.dict"
S="$W/results/variant_calling/haplotypecaller/joint_variant_calling/scatter"
mkdir -p "$S"
printf 'chr1\n' | gzip -c > "$S/chr1.sort.vcf.gz"
render_rule gatk_mergevcfs_joint_scatter \
    "input[0]=results/variant_calling/haplotypecaller/joint_variant_calling/scatter/chr1.sort.vcf.gz" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --SEQUENCE_DICTIONARY "$REF_DICT"' ''
if run_shell "$W" STUB_LOG="$W/stub.log" GATK_REQUIRE_DICT=1; then
    fail "MergeVcfs joint_scatter mutation: omitted --SEQUENCE_DICTIONARY was accepted"
fi
assert_contains "MergeVcfs stub: --SEQUENCE_DICTIONARY missing" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/haplotypecaller/joint_variant_calling/joint_germline.vcf.gz"
assert_scratch_clean
echo "  MergeVcfs joint/scatter/joint_scatter --SEQUENCE_DICTIONARY/missing/mutations PASS"

echo "==> P2 documentation/fidelity static contracts"
python3 - <<'PY'
import re, sys
readme = open("README.md", encoding="utf-8").read()
wf = open("main.oxoflow", encoding="utf-8").read()
cfg = wf.split("[config]", 1)[1].split("\n[", 1)[0]
keys = re.findall(r"(?m)^([a-zA-Z0-9_]+)\s*=", cfg)
rows = re.findall(r"(?m)^\| `([a-z0-9_]+)` \|", readme)
if len(keys) != 111:
    sys.exit("FAIL: expected 111 [config] keys, found %d" % len(keys))
if "All 111" not in readme:
    sys.exit("FAIL: README must state all 111 [config] keys")
missing = [k for k in keys if k not in rows]
if missing:
    sys.exit("FAIL: README config table missing rows for %s" % ", ".join(missing))
for key in ("intervals", "vep_include_fasta"):
    if key not in keys:
        sys.exit("FAIL: workflow missing new config key " + key)
if "intervals/target.bed" not in readme:
    sys.exit("FAIL: README outputs map must document intervals/target.bed")
for needle in (
    "vep_include_fasta` gate defaults to false",
    "perl-math-cdf",
    "Manta somatic",
    "candidate_small_indels",
    "bypass-feature-reader",
    "merge-input-intervals",
    "SEQUENCE_DICTIONARY",
    "--par_regions_bed",
    "LoFreq",
    "-l target.bed",
    "target intervals",
    "CNVkit",
    "snpEff",
    "_snpEff.ann.vcf.gz",
    "reports/snpeff/",
):
    if needle not in readme:
        sys.exit("FAIL: README fidelity/deviations missing %r" % needle)

def snpeff_errors(text):
    errs = []
    starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n", text)]
    seen = 0
    for idx, st in enumerate(starts):
        end = starts[idx + 1] if idx + 1 < len(starts) else len(text)
        chunk = text[st:end]
        m = re.search(r'(?m)^name = "([^"]+)"', chunk)
        if not m or not m.group(1).startswith("snpeff_"):
            continue
        name = m.group(1)
        seen += 1
        om = re.search(r"(?ms)^output = \[(.*?)^\]", chunk)
        sm = re.search(r'(?ms)^shell = """\n(.*?)\n"""', chunk)
        if not om or not sm:
            errs.append("%s: missing output/shell block" % name)
            continue
        outs = [x.strip().strip(',').strip('"') for x in om.group(1).strip().splitlines() if x.strip()]
        shell = sm.group(1)
        if len(outs) != 3:
            errs.append("%s: expected 3 declared outputs, got %r" % (name, outs))
            continue
        if not outs[0].endswith("_snpEff.ann.vcf.gz"):
            errs.append("%s: output VCF naming is not upstream <stem>_snpEff.ann.vcf.gz: %s" % (name, outs[0]))
        if not outs[1].endswith("_snpEff.ann.vcf.gz.tbi"):
            errs.append("%s: output TBI naming is not upstream <stem>_snpEff.ann.vcf.gz.tbi: %s" % (name, outs[1]))
        if not outs[2].endswith("_snpEff.csv") or "/reports/snpeff/" not in outs[2]:
            errs.append("%s: CSV output is not <stem>_snpEff.csv under reports/snpeff/: %s" % (name, outs[2]))
        csv_base = outs[2].rsplit("/", 1)[-1]
        if ('-csvStats "$SCRATCH/res/%s"' % csv_base) not in shell:
            errs.append("%s: -csvStats does not use declared CSV basename %s" % (name, csv_base))
        if "-Xmx$(( {effective_memory_mb} * 80 / 100 ))m -XX:-UsePerfData" not in shell:
            errs.append("%s: -Xmx is not 80%% of effective memory" % name)
        if "_snpeff.ann" in shell or any("_snpeff.ann" in x for x in outs):
            errs.append("%s: legacy lowercase _snpeff.ann naming remains" % name)
    if seen != 10:
        errs.append("expected 10 snpEff rules, found %d" % seen)
    return errs

errors = snpeff_errors(wf)
if errors:
    sys.exit("FAIL: snpEff upstream naming/Xmx contract: " + "; ".join(errors))
bad_name = wf.replace('filtered_snpEff.ann.vcf.gz"', 'filtered_snpeff.ann.vcf.gz"', 1)
if not snpeff_errors(bad_name):
    sys.exit("FAIL: snpEff naming mutation was not caught")
bad_xmx = wf.replace("-Xmx$(( {effective_memory_mb} * 80 / 100 ))m", "-Xmx{effective_memory_mb}m", 1)
if not snpeff_errors(bad_xmx):
    sys.exit("FAIL: snpEff -Xmx 80% mutation was not caught")
print("  README 111-key config table/outputs/fidelity contracts PASS")
print("  snpEff upstream naming (10 rules) + 80% Xmx static contract + 2 mutations PASS")
PY

echo "audit P2 branch and mutation tests PASS"

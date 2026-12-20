#!/usr/bin/env bash
# Plan-time dry-run assertions for the G1 scientific-audit branches:
# WES mosdepth twins, joint GenomicsDB declared GVCF inputs, DeepVariant
# WES/WGS model selection, Mutect2 orientation/contamination wiring, and
# scatter BAM merge mode.
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PAIRS_FILE=config/somatic_pairs.tsv
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/sarek-g1-dryrun.XXXXXX")
PAIRS_BACKUP="$TMPD/pairs.tsv"
cp -p "$PAIRS_FILE" "$PAIRS_BACKUP"
cleanup() {
    cp -p "$PAIRS_BACKUP" "$PAIRS_FILE"
    rm -f .g1-*-test-tmp.oxoflow
    rm -rf "$TMPD"
}
trap cleanup EXIT
fail() { echo "FAIL(g1 dry-run): $*" >&2; exit 1; }

echo "==> G1 dry-run: WES mosdepth branch"
sed 's/^wes = false$/wes = true/' main.oxoflow > .g1-wes-test-tmp.oxoflow
"$OXO" dry-run .g1-wes-test-tmp.oxoflow > "$TMPD/wes.txt" 2>&1
for r in mosdepth_md_wes_cohort_test mosdepth_md_wes_cohort_test2 \
         mosdepth_recal_wes_cohort_test mosdepth_recal_wes_cohort_test2; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" "$TMPD/wes.txt" \
        || fail "WES: ${r} not scheduled"
done
if grep -qE "^  [0-9]+\. mosdepth_(md|recal)_cohort_test[^_][^ ]*  \[run" "$TMPD/wes.txt"; then
    fail "WES: WGS mosdepth rule scheduled alongside WES twin"
fi
grep -q 'per-base\.bed\.gz' "$TMPD/wes.txt" || fail "WES: per-base output missing from plan"
echo "  WES mosdepth twins scheduled, WGS twins skipped, per-base output in plan"

echo "==> G1 dry-run: joint GenomicsDB declared GVCF inputs"
sed 's/^joint_germline = false$/joint_germline = true/' main.oxoflow > .g1-joint-test-tmp.oxoflow
"$OXO" dry-run .g1-joint-test-tmp.oxoflow > "$TMPD/joint.txt" 2>&1
grep -qE "^  [0-9]+\. gatk_genomicsdbimport  \[run" "$TMPD/joint.txt" \
    || fail "joint: gatk_genomicsdbimport not scheduled"
grep -q 'results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz' "$TMPD/joint.txt" \
    || fail "joint: test GVCF not expanded into GenomicsDBImport"
grep -q 'results/variant_calling/haplotypecaller/test2/test2.haplotypecaller.g.vcf.gz' "$TMPD/joint.txt" \
    || fail "joint: test2 GVCF not expanded into GenomicsDBImport"
if grep -q 'expand_inputs pattern contributed zero inputs' "$TMPD/joint.txt"; then
    fail "joint: GenomicsDB expand_inputs contributed zero inputs"
fi
grep -q 'whole_genome.joint/callset.json' "$TMPD/joint.txt" \
    || fail "joint: GenomicsDB workspace output missing from plan"
echo "  GenomicsDBImport expands both sample GVCFs and plans workspace output"

echo "==> G1 dry-run: DeepVariant WES/WGS model selection"
sed 's/^wes = false$/wes = true/; s/^call_deepvariant = false$/call_deepvariant = true/' \
    main.oxoflow > .g1-deep-wes-test-tmp.oxoflow
"$OXO" dry-run .g1-deep-wes-test-tmp.oxoflow > "$TMPD/deep-wes.txt" 2>&1
grep -qE "^  [0-9]+\. deepvariant_cohort_test  \[run" "$TMPD/deep-wes.txt" \
    || fail "DeepVariant WES not scheduled"
grep -q 'if \[ "true" = "true" \]; then MODEL_TYPE=WES; else MODEL_TYPE=WGS; fi' "$TMPD/deep-wes.txt" \
    || fail "DeepVariant WES plan does not select the WES model"
sed 's/^call_deepvariant = false$/call_deepvariant = true/' main.oxoflow > .g1-deep-wgs-test-tmp.oxoflow
"$OXO" dry-run .g1-deep-wgs-test-tmp.oxoflow > "$TMPD/deep-wgs.txt" 2>&1
grep -qE "^  [0-9]+\. deepvariant_cohort_test  \[run" "$TMPD/deep-wgs.txt" \
    || fail "DeepVariant WGS not scheduled"
grep -q 'if \[ "false" = "true" \]; then MODEL_TYPE=WES; else MODEL_TYPE=WGS; fi' "$TMPD/deep-wgs.txt" \
    || fail "DeepVariant WGS plan does not select the WGS model"
echo "  DeepVariant WES/WGS plan resolves the model from config.wes"

echo "==> G1 dry-run: Mutect2 orientation + contamination wiring"
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\n' > "$PAIRS_FILE"
sed 's/^call_mutect2 = false$/call_mutect2 = true/; s/^contamination_estimation = false$/contamination_estimation = true/' \
    main.oxoflow > .g1-mutect2-test-tmp.oxoflow
"$OXO" dry-run .g1-mutect2-test-tmp.oxoflow > "$TMPD/mutect2.txt" 2>&1
for r in gatk_learnreadorientationmodel_paired_pair1 \
         gatk_getpileupsummaries_paired_pair1 \
         gatk_calculatecontamination_paired_pair1 \
         gatk_filtermutectcalls_paired_pair1; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" "$TMPD/mutect2.txt" \
        || fail "mutect2: ${r} not scheduled"
done
grep -q -- '--orientation-bias-artifact-priors' "$TMPD/mutect2.txt" \
    || fail "mutect2: orientation priors missing from FilterMutectCalls plan"
grep -q -- '--variant "$VARIANT" --intervals "$VARIANT"' "$TMPD/mutect2.txt" \
    || fail "mutect2: GetPileupSummaries --variant/--intervals missing from plan"
grep -q 'filteringStats\.tsv' "$TMPD/mutect2.txt" \
    || fail "mutect2: filteringStats.tsv missing from plan"
if grep -q '\.mutect2\.filtered\.stats' "$TMPD/mutect2.txt"; then
    fail "mutect2: old .mutect2.filtered.stats still in plan"
fi
echo "  orientation model + GetPileupSummaries/CalculateContamination + filteringStats planned"

echo "==> G1 dry-run: scatter BAM merge mode"
sed 's/^scatter_gatk = false$/scatter_gatk = true/; s/^save_output_as_bam = false$/save_output_as_bam = true/; s/^alignment_ext = "cram"$/alignment_ext = "bam"/; s/^recal_index_ext = "cram.crai"$/recal_index_ext = "bam.bai"/' \
    main.oxoflow > .g1-scatter-bam-test-tmp.oxoflow
"$OXO" dry-run .g1-scatter-bam-test-tmp.oxoflow > "$TMPD/scatter-bam.txt" 2>&1
grep -qE "^  [0-9]+\. merge_index_samtools_cohort_test[^ ]*  \[run" "$TMPD/scatter-bam.txt" \
    || fail "scatter BAM: merge_index_samtools not scheduled"
grep -q 'if \[ "bam" = "cram" \]; then' "$TMPD/scatter-bam.txt" \
    || fail "scatter BAM: merge plan does not resolve BAM alignment_ext"
grep -q 'MERGE_OUT=(-O bam)' "$TMPD/scatter-bam.txt" \
    || fail "scatter BAM: BAM merge branch missing from plan"
grep -q 'test\.recal\.bam\.bai' "$TMPD/scatter-bam.txt" \
    || fail "scatter BAM: .bam.bai index output missing from plan"
echo "  scatter merge resolves BAM output + .bam.bai index"

echo "G1 dry-run checks PASS"

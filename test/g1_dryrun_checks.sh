#!/usr/bin/env bash
# Plan-time dry-run assertions for the G1 scientific-audit branches:
# WES mosdepth twins, joint GenomicsDB declared GVCF inputs + reference
# ordering, removed-rule regression (non-joint scatter), DeepVariant WES/WGS
# model selection, Mutect2 paired + tumor-only orientation/contamination
# wiring, scatter CRAM/BAM merge mode, and CNVkit WGS/WES method selection.
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PAIRS_FILE=config/somatic_pairs.tsv
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/sarek-g1-dryrun.XXXXXX")
PAIRS_BACKUP="$TMPD/pairs.tsv"
cp -p "$PAIRS_FILE" "$PAIRS_BACKUP"
cleanup() {
    cp -p "$PAIRS_BACKUP" "$PAIRS_FILE"
    rm -f .g1-*-test-tmp.oxoflow .g1-*.oxoflow
    rm -rf "$TMPD"
}
trap cleanup EXIT
fail() { echo "FAIL(g1 dry-run): $*" >&2; exit 1; }
# oxo-flow >= 0.38 fails dry-run closed on missing required source inputs.
# Rules that declare {config.fasta}/{config.fasta_fai} use these tiny tracked
# fixtures so branch plans can be asserted without /data reference bundles.
REF_ARGS=(--arg fasta=test/fixtures/reference.fa --arg fasta_fai=test/fixtures/reference.fa.fai)
rule_block() {
    awk -v name="$1" '
        $0 ~ "^  [0-9]+\\. " name "  \\[run" { f = 1; print; next }
        f && /^  [0-9]+\. / { exit }
        f { print }
    ' "$2"
}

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
"$OXO" dry-run .g1-joint-test-tmp.oxoflow "${REF_ARGS[@]}" > "$TMPD/joint.txt" 2>&1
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

echo "==> G1 dry-run: joint GenomicsDB target-interval ordering edge"
sed 's/^joint_germline = false$/joint_germline = true/; s/^prepare_reference = false$/prepare_reference = true/; s|^fasta_fai = .*|fasta_fai = "results/reference/fai/reference.fasta.fai"|' \
    main.oxoflow > .g1-joint-ref-test-tmp.oxoflow
"$OXO" dry-run .g1-joint-ref-test-tmp.oxoflow --arg fasta=test/fixtures/reference.fa > "$TMPD/joint-ref.txt" 2>&1
grep -qE "^  [0-9]+\. samtools_faidx  \[run" "$TMPD/joint-ref.txt" \
    || fail "joint-ref: samtools_faidx not scheduled"
grep -qE "^  [0-9]+\. prepare_intervals  \[run" "$TMPD/joint-ref.txt" \
    || fail "joint-ref: prepare_intervals not scheduled"
grep -qE "^  [0-9]+\. gatk_genomicsdbimport  \[run" "$TMPD/joint-ref.txt" \
    || fail "joint-ref: gatk_genomicsdbimport not scheduled"
faidx_line=$(grep -nE "^  [0-9]+\. samtools_faidx  \[run" "$TMPD/joint-ref.txt" | head -1 | cut -d: -f1)
prep_line=$(grep -nE "^  [0-9]+\. prepare_intervals  \[run" "$TMPD/joint-ref.txt" | head -1 | cut -d: -f1)
[ "$faidx_line" -lt "$prep_line" ] \
    || fail "joint-ref: prepare_intervals is not ordered after samtools_faidx"
grep -q 'for v in results/intervals/target.bed results/variant_calling/haplotypecaller/test/test.haplotypecaller.g.vcf.gz results/variant_calling/haplotypecaller/test2/test2.haplotypecaller.g.vcf.gz; do' \
    "$TMPD/joint-ref.txt" \
    || fail "joint-ref: GenomicsDB target BED input is not ordered before the expanded GVCFs"
grep -q 'if \[ "$v" = "$FIXED_INPUT" \]; then continue; fi' \
    "$TMPD/joint-ref.txt" \
    || fail "joint-ref: GenomicsDB shell does not skip the fixed target BED input when building --variant args"
grep -q -- '--intervals "$FIXED_INPUT" --genomicsdb-shared-posixfs-optimizations true --bypass-feature-reader' \
    "$TMPD/joint-ref.txt" \
    || fail "joint-ref: GenomicsDB --intervals/--bypass-feature-reader wiring missing"
if grep -q 'SCI-AGG-RACE' "$TMPD/joint-ref.txt"; then
    fail "joint-ref: SCI-AGG-RACE ordering warning still present"
fi
if grep -qi 'unreachable' "$TMPD/joint-ref.txt"; then
    fail "joint-ref: plan contains unreachable rules"
fi
echo "  prepare_reference faidx orders prepare_intervals; GenomicsDB uses target BED (no race warning)"

echo "==> G1 dry-run: joint scatter GenomicsDB interval edge + full joint scatter chain"
sed 's/^scatter_gatk = false$/scatter_gatk = true/; s/^joint_germline = false$/joint_germline = true/' \
    main.oxoflow > .g1-joint-scatter-test-tmp.oxoflow
"$OXO" dry-run .g1-joint-scatter-test-tmp.oxoflow "${REF_ARGS[@]}" > "$TMPD/joint-scatter.txt" 2>&1
for r in gatk_haplotypecaller_gvcf_scatter_cohort_test_chr1 \
         gatk_genomicsdbimport_scatter_chr1 \
         gatk_genotypegvcfs_scatter_chr1 \
         gatk_mergevcfs_joint_scatter; do
    grep -qE "^  [0-9]+\. ${r}  \[run" "$TMPD/joint-scatter.txt" \
        || fail "joint-scatter: ${r} not scheduled"
done
grep -q 'for v in results/intervals/chr1.bed.gz results/variant_calling/haplotypecaller/test/scatter/chr1.haplotypecaller.g.vcf.gz results/variant_calling/haplotypecaller/test2/scatter/chr1.haplotypecaller.g.vcf.gz; do' \
    "$TMPD/joint-scatter.txt" \
    || fail "joint-scatter: genomicsdbimport_scatter fixed interval input is not ordered before expanded scatter GVCFs"
if grep -q 'SCI-AGG-RACE' "$TMPD/joint-scatter.txt"; then
    fail "joint-scatter: SCI-AGG-RACE ordering warning present"
fi
if grep -qi 'unreachable' "$TMPD/joint-scatter.txt"; then
    fail "joint-scatter: plan contains unreachable rules"
fi
echo "  joint scatter interval edge declared before GVCFs; HaplotypeCaller/GenomicsDB/GenotypeGVCFs/MergeVcfs chain scheduled"

echo "==> G1 dry-run: non-joint scatter restores full variant chain"
sed 's/^scatter_gatk = false$/scatter_gatk = true/' main.oxoflow > .g1-scatter-test-tmp.oxoflow
"$OXO" dry-run .g1-scatter-test-tmp.oxoflow "${REF_ARGS[@]}" > "$TMPD/scatter.txt" 2>&1
if grep -qi 'unreachable' "$TMPD/scatter.txt"; then
    grep -in 'unreachable' "$TMPD/scatter.txt" >&2 || true
    fail "scatter: dry-run reports unreachable rules"
fi
CHRS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y M)
for sample in test test2; do
    for c in "${CHRS[@]}"; do
        r="gatk_haplotypecaller_scatter_cohort_${sample}_chr${c}"
        grep -qE "^  [0-9]+\. ${r}  \[run" "$TMPD/scatter.txt" \
            || fail "scatter: ${r} not scheduled"
    done
    for r in "gatk_mergevcfs_scatter_cohort_${sample}" \
             "gatk_cnnscorevariants_cohort_${sample}" \
             "gatk_filtervarianttranches_cohort_${sample}" \
             "bcftools_stats_cohort_${sample}"; do
        grep -qE "^  [0-9]+\. ${r}  \[run" "$TMPD/scatter.txt" \
            || fail "scatter: ${r} not scheduled"
    done
    for r in "gatk_haplotypecaller_cohort_${sample}" \
             "gatk_haplotypecaller_gvcf_cohort_${sample}"; do
        if grep -qE "^  [0-9]+\. ${r}  \[run" "$TMPD/scatter.txt"; then
            fail "scatter: joint/non-scatter rule ${r} scheduled"
        fi
    done
done
for r in gatk_haplotypecaller_gvcf_scatter_cohort_test_chr1 \
         gatk_genomicsdbimport gatk_genotypegvcfs \
         gatk_mergevcfs_joint; do
    if grep -qE "^  [0-9]+\. ${r}  \[run" "$TMPD/scatter.txt"; then
        fail "scatter: joint-only rule ${r} scheduled"
    fi
done
scatter_count=$(grep -cE '^  [0-9]+\. gatk_haplotypecaller_scatter_cohort_(test|test2)_chr[^ ]*  \[run' "$TMPD/scatter.txt" || true)
[ "$scatter_count" -eq 50 ] || fail "scatter: expected 50 HaplotypeCaller scatter rules, got ${scatter_count}"
grep -qE "^  [0-9]+\. merge_index_samtools_cohort_test[^ ]*  \[run" "$TMPD/scatter.txt" \
    || fail "scatter: merge_index_samtools not scheduled"
grep -q 'MERGE_OUT=(-O cram,version=3.0 --reference "$REF")' "$TMPD/scatter.txt" \
    || fail "scatter: default CRAM merge invocation missing"
if grep -q 'MERGE_OUT=(-C' "$TMPD/scatter.txt"; then
    fail "scatter: invalid samtools merge -C present in CRAM branch"
fi
echo "  all 50 scatter producers + merge/cnnscore/filtertranches + QC scheduled; no unreachable rules"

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

echo "==> G1 dry-run: Mutect2 paired + tumor-only orientation/contamination wiring"
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\ntumoronly\ttest\t\n' > "$PAIRS_FILE"
sed 's/^call_mutect2 = false$/call_mutect2 = true/; s/^contamination_estimation = false$/contamination_estimation = true/' \
    main.oxoflow > .g1-mutect2-test-tmp.oxoflow
"$OXO" dry-run .g1-mutect2-test-tmp.oxoflow \
    --arg contamination_resource=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz \
    --arg contamination_resource_tbi=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz.tbi \
    > "$TMPD/mutect2.txt" 2>&1
for r in gatk_mutect2_paired_pair1 gatk_learnreadorientationmodel_paired_pair1 \
         gatk_getpileupsummaries_paired_pair1 \
         gatk_calculatecontamination_paired_pair1 \
         gatk_filtermutectcalls_paired_pair1 \
         gatk_mutect2_tumor_only_tumoronly \
         gatk_learnreadorientationmodel_tumor_only_tumoronly \
         gatk_getpileupsummaries_tumor_only_tumoronly \
         gatk_calculatecontamination_tumor_only_tumoronly \
         gatk_filtermutectcalls_tumor_only_tumoronly; do
    grep -qE "^  [0-9]+\. ${r}  \[run" "$TMPD/mutect2.txt" \
        || fail "mutect2: ${r} not scheduled"
done
grep -q -- '--orientation-bias-artifact-priors results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.artifactprior.tar.gz' \
    "$TMPD/mutect2.txt" \
    || fail "mutect2: paired orientation priors missing from FilterMutectCalls plan"
grep -q -- '--orientation-bias-artifact-priors results/variant_calling/mutect2/test/test.mutect2.artifactprior.tar.gz' \
    "$TMPD/mutect2.txt" \
    || fail "mutect2: tumor-only orientation priors missing from FilterMutectCalls plan"
grep -q -- '--variant "$VARIANT" --intervals "$VARIANT"' "$TMPD/mutect2.txt" \
    || fail "mutect2: GetPileupSummaries --variant/--intervals missing from plan"
grep -q 'filteringStats\.tsv' "$TMPD/mutect2.txt" \
    || fail "mutect2: filteringStats.tsv missing from plan"
if grep -q '\.mutect2\.filtered\.stats' "$TMPD/mutect2.txt"; then
    fail "mutect2: old .mutect2.filtered.stats still in plan"
fi
mto=$(rule_block gatk_mutect2_tumor_only_tumoronly "$TMPD/mutect2.txt")
grep -q -- '--f1r2-tar-gz "$SCRATCH/res/test.mutect2.f1r2.tar.gz"' <<< "$mto" \
    || fail "mutect2: tumor-only Mutect2 does not pass --f1r2-tar-gz"
grep -q 'Mutect2 -R "$REF" -I results/recalibrated/test/test.recal.cram' <<< "$mto" \
    || fail "mutect2: tumor-only Mutect2 alignment input missing"
if grep -q -- '--normal' <<< "$mto"; then
    fail "mutect2: tumor-only Mutect2 passes --normal"
fi
lto=$(rule_block gatk_learnreadorientationmodel_tumor_only_tumoronly "$TMPD/mutect2.txt")
grep -q -- 'LearnReadOrientationModel --input results/variant_calling/mutect2/test/test.mutect2.f1r2.tar.gz' <<< "$lto" \
    || fail "mutect2: tumor-only LearnReadOrientationModel input missing"
gto=$(rule_block gatk_getpileupsummaries_tumor_only_tumoronly "$TMPD/mutect2.txt")
grep -q -- '-I results/recalibrated/test/test.recal.cram' <<< "$gto" \
    || fail "mutect2: tumor-only GetPileupSummaries alignment missing"
grep -q -- '--variant "$VARIANT" --intervals "$VARIANT"' <<< "$gto" \
    || fail "mutect2: tumor-only GetPileupSummaries variant/intervals missing"
cto=$(rule_block gatk_calculatecontamination_tumor_only_tumoronly "$TMPD/mutect2.txt")
grep -q -- 'CalculateContamination -I results/intermediates/variant_calling/mutect2/test/test.pileups.table' <<< "$cto" \
    || fail "mutect2: tumor-only CalculateContamination pileup missing"
if grep -q -- '--matched-normal' <<< "$cto"; then
    fail "mutect2: tumor-only CalculateContamination passes --matched-normal"
fi
fto=$(rule_block gatk_filtermutectcalls_tumor_only_tumoronly "$TMPD/mutect2.txt")
grep -q -- '--contamination-table "$CONTAM" --tumor-segmentation "$SEG"' <<< "$fto" \
    || fail "mutect2: tumor-only FilterMutectCalls contamination args missing"
grep -q 'CONTAM="results/intermediates/variant_calling/mutect2/test/test.contamination.table"' <<< "$fto" \
    || fail "mutect2: tumor-only FilterMutectCalls contamination path missing"
echo "  paired + tumor-only orientation, GetPileupSummaries, CalculateContamination, FilterMutectCalls wired"

sed 's/^call_mutect2 = false$/call_mutect2 = true/' main.oxoflow > .g1-mutect2-nocontam-test-tmp.oxoflow
"$OXO" dry-run .g1-mutect2-nocontam-test-tmp.oxoflow > "$TMPD/mutect2-nocontam.txt" 2>&1
for r in gatk_mutect2_tumor_only_tumoronly \
         gatk_learnreadorientationmodel_tumor_only_tumoronly \
         gatk_filtermutectcalls_tumor_only_tumoronly; do
    grep -qE "^  [0-9]+\. ${r}  \[run" "$TMPD/mutect2-nocontam.txt" \
        || fail "mutect2 (no contamination): ${r} not scheduled"
done
for r in gatk_getpileupsummaries_tumor_only_tumoronly \
         gatk_calculatecontamination_tumor_only_tumoronly; do
    if grep -qE "^  [0-9]+\. ${r}  \[run" "$TMPD/mutect2-nocontam.txt"; then
        fail "mutect2 (no contamination): ${r} scheduled with contamination_estimation=false"
    fi
done
echo "  tumor-only orientation runs even when contamination_estimation is off; contamination rules stay gated"

echo "==> G1 dry-run: scatter BAM merge mode"
sed 's/^scatter_gatk = false$/scatter_gatk = true/; s/^save_output_as_bam = false$/save_output_as_bam = true/; s/^alignment_ext = "cram"$/alignment_ext = "bam"/; s/^recal_index_ext = "cram.crai"$/recal_index_ext = "bam.bai"/' \
    main.oxoflow > .g1-scatter-bam-test-tmp.oxoflow
"$OXO" dry-run .g1-scatter-bam-test-tmp.oxoflow "${REF_ARGS[@]}" > "$TMPD/scatter-bam.txt" 2>&1
grep -qE "^  [0-9]+\. merge_index_samtools_cohort_test[^ ]*  \[run" "$TMPD/scatter-bam.txt" \
    || fail "scatter BAM: merge_index_samtools not scheduled"
grep -q 'if \[ "bam" = "cram" \]; then' "$TMPD/scatter-bam.txt" \
    || fail "scatter BAM: merge plan does not resolve BAM alignment_ext"
grep -q 'MERGE_OUT=(-O bam)' "$TMPD/scatter-bam.txt" \
    || fail "scatter BAM: BAM merge branch missing from plan"
grep -q 'test\.recal\.bam\.bai' "$TMPD/scatter-bam.txt" \
    || fail "scatter BAM: .bam.bai index output missing from plan"
echo "  scatter merge resolves BAM output + .bam.bai index"

echo "==> G1 dry-run: CNVkit WGS/WES method selection"
sed 's/^call_cnvkit = false$/call_cnvkit = true/' main.oxoflow > .g1-cnvkit-wgs-test-tmp.oxoflow
"$OXO" dry-run .g1-cnvkit-wgs-test-tmp.oxoflow "${REF_ARGS[@]}" > "$TMPD/cnvkit-wgs.txt" 2>&1
grep -qE "^  [0-9]+\. cnvkit_batch_pair1  \[run" "$TMPD/cnvkit-wgs.txt" \
    || fail "CNVkit WGS: cnvkit_batch not scheduled"
cwg=$(rule_block cnvkit_batch_pair1 "$TMPD/cnvkit-wgs.txt")
grep -q -- '--method wgs --diagram --scatter' <<< "$cwg" \
    || fail "CNVkit WGS: --method wgs not planned"
if grep -q 'TARGETS="/data/' <<< "$cwg"; then
    fail "CNVkit WGS: unexpected configured --targets path in plan"
fi
sed 's/^call_cnvkit = false$/call_cnvkit = true/; s/^wes = false$/wes = true/; s|^cnvkit_targets = ""|cnvkit_targets = "/data/references/GRCh38/Annotation/intervals.bed"|' \
    main.oxoflow > .g1-cnvkit-wes-test-tmp.oxoflow
"$OXO" dry-run .g1-cnvkit-wes-test-tmp.oxoflow "${REF_ARGS[@]}" > "$TMPD/cnvkit-wes.txt" 2>&1
grep -qE "^  [0-9]+\. cnvkit_batch_pair1  \[run" "$TMPD/cnvkit-wes.txt" \
    || fail "CNVkit WES: cnvkit_batch not scheduled"
cew=$(rule_block cnvkit_batch_pair1 "$TMPD/cnvkit-wes.txt")
grep -q -- '--method hybrid --diagram --scatter' <<< "$cew" \
    || fail "CNVkit WES: --method hybrid not planned"
grep -q 'TARGETS="/data/references/GRCh38/Annotation/intervals.bed"' <<< "$cew" \
    || fail "CNVkit WES: configured targets not planned"
grep -q -- '--targets "$TARGETS"' <<< "$cew" \
    || fail "CNVkit WES: --targets argument not planned"
echo "  CNVkit plans WGS without targets and WES hybrid with configured targets"

echo "G1 dry-run checks PASS"

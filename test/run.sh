#!/usr/bin/env bash
# Acceptance test for oxo-flow-sarek port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}

# The tracked-workflow container guard below uses `git ls-files`; fail with a
# clear precondition message instead of a raw git error outside a worktree.
if ! command -v git >/dev/null 2>&1; then
    echo "test/run.sh requires git (the tracked-file guard uses git ls-files)" >&2
    exit 1
fi
if ! git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    echo "test/run.sh must run from a git worktree (the tracked-file guard uses git ls-files)" >&2
    exit 1
fi

# Preserve the tracked somatic pairs sheet across the branch dry-runs below.
# The old flow overwrote it and restored with `git checkout`, which destroyed
# uncommitted user edits and failed outside a git worktree.
PAIRS_FILE=config/somatic_pairs.tsv
PAIRS_BACKUP=$(mktemp "${TMPDIR:-/tmp}/sarek-pairs.XXXXXX")
PAIRS_BACKED_UP=0
# Actual-execution manifest: test harnesses append `rule<TAB>module` lines
# only when they really execute a rendered rule shell (not from name
# matching). The inventory test cross-checks its evidence against this file.
CREATED_MANIFEST=0
if [ -z "${SAREK_EXECUTED_MANIFEST:-}" ]; then
    SAREK_EXECUTED_MANIFEST=$(mktemp "${TMPDIR:-/tmp}/sarek-executed.XXXXXX")
    export SAREK_EXECUTED_MANIFEST
    CREATED_MANIFEST=1
fi
restore_pairs() {
    if [ "$PAIRS_BACKED_UP" = 1 ]; then
        cp -p "$PAIRS_BACKUP" "$PAIRS_FILE"
    fi
}
cleanup() {
    restore_pairs
    rm -f "$PAIRS_BACKUP" .*-test-tmp*.oxoflow
    rm -f /tmp/oxo-dryrun-$$.txt /tmp/oxo-dryrun-*-$$.txt
    if [ "$CREATED_MANIFEST" = 1 ]; then
        rm -f "$SAREK_EXECUTED_MANIFEST"
    fi
}
trap cleanup EXIT
cp -p "$PAIRS_FILE" "$PAIRS_BACKUP"
PAIRS_BACKED_UP=1

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> guard: no container directives in tracked *.oxoflow (all rules run on conda/pixi)"
# Scope to tracked workflow files: CI clones the engine under oxo-flow-src/
# inside the repo root and its templates legitimately contain container
# directives; untracked files must not trip this guard.
workflow_files=$(git ls-files '*.oxoflow')
if [ -z "$workflow_files" ]; then
    echo "guard: no tracked *.oxoflow files found (run from the repository checkout)"
    exit 1
fi
container_hits=$(git ls-files -z '*.oxoflow' | xargs -0 grep -nHE '\b(docker|singularity)[[:space:]]*=' || true)
if [ -n "$container_hits" ]; then
    echo "container directives remain in workflow files:"
    echo "$container_hits"
    exit 1
fi

echo "==> helper bundle hash matches envs/deepvariant.yaml"
python3 - <<'PYHASH'
import hashlib, os, re, sys
root = "envs/_tools/deepvariant_1_10_0"
digest = hashlib.sha256()
files = []
for dirpath, dirnames, filenames in os.walk(root):
    dirnames[:] = sorted(d for d in dirnames if d != "__pycache__")
    for name in sorted(filenames):
        if name.endswith(".pyc"):
            continue
        files.append(os.path.join(dirpath, name))
for path in sorted(files):
    rel = os.path.relpath(path, root).replace(os.sep, "/")
    data = open(path, "rb").read()
    digest.update(rel.encode("utf-8") + b"\0")
    digest.update(len(data).to_bytes(8, "big"))
    digest.update(data)
actual = digest.hexdigest()
text = open("envs/deepvariant.yaml", encoding="utf-8").read()
m = re.search(r"(?m)^# helper-bundle-sha256:\s*([0-9a-f]{64})\s*$", text)
if not m:
    sys.exit("envs/deepvariant.yaml must embed '# helper-bundle-sha256: <sha256>'")
if m.group(1) != actual:
    sys.exit("envs/deepvariant.yaml helper-bundle-sha256 is stale (%s != %s)" % (m.group(1), actual))
PYHASH

echo "==> dry-run with default config"
"$OXO" dry-run main.oxoflow --samples first:1 > /tmp/oxo-dryrun-$$.txt 2>&1
grep -Eq "would execute|To execute:" /tmp/oxo-dryrun-$$.txt

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow 2>&1 | grep -q '{sample}' && { echo "unexpanded wildcards in debug output"; exit 1; } || true

echo "==> somatic pairs branch: dry-run with a filled pair sheet + call_tiddit"
# Upstream nf-core/sarek 3.12.0 BAM_VARIANT_CALLING_SOMATIC_TIDDIT: TIDDIT
# per pair member ({id}.tiddit.normal / {id}.tiddit.tumor, --skip_assembly on
# both legs because upstream passes the empty bwa index channel
# [[id:'bwa'],[]] for somatic pairs as well) + SVDB_MERGE (args2 --output-type z).
# The port drives it through the [[pairs]] fan-out from
# config/somatic_pairs.tsv; the shipped sheet is header-only (no row = no
# somatic instance). This block adds one pair row to the sheet copy, flips
# call_tiddit, and asserts the somatic rules schedule while germline tiddit
# also schedules (its flag is the same upstream tools flag).
sed 's/^call_tiddit = false$/call_tiddit = true/' main.oxoflow > .somatic-test-tmp.oxoflow
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\n' > config/somatic_pairs.tsv
# NOTE: no --samples here — the pair instances come from the filled
# config/somatic_pairs.tsv sheet, and --samples first:1 would prune the
# pair fan-out before the when-gate evaluates.
"$OXO" dry-run .somatic-test-tmp.oxoflow > /tmp/oxo-dryrun-somatic-$$.txt 2>&1
grep -qE "^  [0-9]+\. tiddit_sv_somatic_pair1[^ ]*  \[run" /tmp/oxo-dryrun-somatic-$$.txt \
    || { echo "somatic branch: tiddit_sv_somatic not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. svdb_merge_tiddit_pair1[^ ]*  \[run" /tmp/oxo-dryrun-somatic-$$.txt \
    || { echo "somatic branch: svdb_merge_tiddit not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. tiddit_sv_cohort_test[^ ]*  \[run" /tmp/oxo-dryrun-somatic-$$.txt \
    || { echo "somatic branch: germline tiddit_sv not scheduled"; exit 1; }
# Default config must have no somatic tiddit instance (header-only sheet).
if grep -qE "^  [0-9]+\. (tiddit_sv_somatic|svdb_merge_tiddit)[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "somatic branch: rule scheduled with default config"; exit 1
fi
rm -f .somatic-test-tmp.oxoflow
restore_pairs
echo "  tiddit_sv_somatic + svdb_merge_tiddit on with a filled pair sheet; off by default"

echo "==> somatic freebayes/mpileup branch: dry-run with call_freebayes + call_mpileup"
# Upstream nf-core/sarek 3.12.0: paired somatic FreeBayes is a joint two-BAM
# call (normal first, tumor second) followed by BCFTOOLS_SORT / TABIX /
# VCFLIB_VCFFILTER / TABIX and the per-caller VCF_QC_BCFTOOLS_VCFTOOLS fan-out;
# the paired mpileup leg feeds Control-FREEC only (no published VCF), while the
# tumor-only path publishes both freebayes and mpileup VCFs into vcf_all.
# This block flips both flags and adds a pair row plus a tumor-only row
# (empty control) to the sheet copy, then asserts the paired chain and QC
# rules schedule alongside their tumor-only instances and germline
# counterparts. VEP legs stay skipped (vep_cache_ready = false by default).
sed 's/^call_freebayes = false$/call_freebayes = true/; s/^call_mpileup = false$/call_mpileup = true/' \
    main.oxoflow > .somatic-test-tmp.oxoflow
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\ntumoronly\ttest\t\n' > config/somatic_pairs.tsv
# NOTE: no --samples here — same reason as the tiddit block above.
"$OXO" dry-run .somatic-test-tmp.oxoflow > /tmp/oxo-dryrun-fb-somatic-$$.txt 2>&1
for r in freebayes_somatic_pair1 \
         bcftools_mpileup_call_somatic_pair1 \
         freebayes_somatic_tumor_only_tumoronly \
         bcftools_mpileup_call_somatic_tumor_only_tumoronly \
         bcftools_sort_freebayes_somatic_pair1 \
         tabix_freebayes_somatic_pair1 \
         vcffilter_freebayes_somatic_pair1 \
         tabix_freebayes_somatic_filt_pair1 \
         bcftools_stats_freebayes_somatic_pair1 \
         vcftools_filter_summary_freebayes_somatic_pair1 \
         vcftools_tstv_count_freebayes_somatic_pair1 \
         vcftools_tstv_qual_freebayes_somatic_pair1; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" /tmp/oxo-dryrun-fb-somatic-$$.txt \
        || { echo "somatic freebayes/mpileup branch: ${r} not scheduled"; exit 1; }
done
grep -qE "^  [0-9]+\. freebayes_cohort_test[^ ]*  \[run" /tmp/oxo-dryrun-fb-somatic-$$.txt \
    || { echo "somatic freebayes/mpileup branch: germline freebayes not scheduled"; exit 1; }
grep -qE "^  [0-9]+\. bcftools_mpileup_call_cohort_test[^ ]*  \[run" /tmp/oxo-dryrun-fb-somatic-$$.txt \
    || { echo "somatic freebayes/mpileup branch: germline mpileup not scheduled"; exit 1; }
# Default config must have no somatic freebayes/mpileup instance.
if grep -qE "^  [0-9]+\. [a-z_]*(freebayes|mpileup)_somatic[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "somatic freebayes/mpileup branch: rule scheduled with default config"; exit 1
fi
rm -f .somatic-test-tmp.oxoflow
restore_pairs
echo "  freebayes/mpileup somatic chain + tumor-only on with filled sheet; off by default"

echo "==> somatic muse branch: dry-run with call_muse + filled pair sheet"
# Upstream nf-core/sarek 3.12.0 BAM_VARIANT_CALLING_SOMATIC_MUSE: MUSE_CALL
# (`MuSE call` on the pair, tumor BAM then normal BAM, *.MuSE.txt) +
# MUSE_SUMP (`MuSE sump` against dbsnp; source-order check before copy (a stale
# .tbi older than its VCF fails closed), upstream -ot guard preserved by copy mtimes,
# then bgzip + tabix). Both take params.wes ? '-E' : '-G' as ext.args. The
# port drives it through the [[pairs]] fan-out from config/somatic_pairs.tsv;
# the shipped sheet is header-only. This block flips call_muse and asserts
# both muse rules schedule with a pair row (and stay off by default).
sed 's/^call_muse = false$/call_muse = true/' main.oxoflow > .muse-test-tmp.oxoflow
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\n' > config/somatic_pairs.tsv
# NOTE: no --samples here — same reason as the tiddit block above.
# muse_sump declares config.dbsnp/dbsnp_tbi as inputs; oxo-flow >= 0.38 fails
# a dry-run closed on missing source inputs, so point them at the tiny tracked
# VCF/TBI fixture instead of the /data placeholder paths.
"$OXO" dry-run .muse-test-tmp.oxoflow \
    --arg dbsnp=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz \
    --arg dbsnp_tbi=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz.tbi \
    > /tmp/oxo-dryrun-muse-$$.txt 2>&1
for r in muse_call_pair1 muse_sump_pair1; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" /tmp/oxo-dryrun-muse-$$.txt \
        || { echo "somatic muse branch: ${r} not scheduled"; exit 1; }
done
# Default config must have no muse instance (header-only sheet).
if grep -qE "^  [0-9]+\. muse_[a-z_]*[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "somatic muse branch: rule scheduled with default config"; exit 1
fi
rm -f .muse-test-tmp.oxoflow
restore_pairs
echo "  muse_call + muse_sump on with a filled pair sheet; off by default"

echo "==> somatic msisensorpro branch: dry-run with call_msisensorpro + filled pair sheet"
# Upstream nf-core/sarek 3.12.0: prepare_genome MSISENSORPRO_SCAN (`msisensor-pro
# scan` on the fasta, saved only with save_reference/build_only_index) +
# bam_variant_calling_somatic_all MSISENSORPRO_MSISOMATIC (`msisensor-pro msi`
# per pair: -d the scan list, -n normal, -t tumor, -g fasta, -b threads). The
# port flips call_msisensorpro and asserts the scan rule runs once, the msi
# rule schedules with a pair row, and both stay off by default; with
# msisensorpro_scan_ready=true the scan rule must not schedule.
sed 's/^call_msisensorpro = false$/call_msisensorpro = true/' main.oxoflow > .msi-test-tmp.oxoflow
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\n' > config/somatic_pairs.tsv
# NOTE: no --samples here — same reason as the tiddit block above.
"$OXO" dry-run .msi-test-tmp.oxoflow \
    --arg fasta=test/fixtures/reference.fa > /tmp/oxo-dryrun-msi-$$.txt 2>&1
for r in msisensorpro_scan msisensorpro_msi_pair1; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" /tmp/oxo-dryrun-msi-$$.txt \
        || { echo "somatic msisensorpro branch: ${r} not scheduled"; exit 1; }
done
# With a user-supplied scan list the scan rule must stay off.
sed 's/^call_msisensorpro = false$/call_msisensorpro = true/; s/^msisensorpro_scan_ready = false$/msisensorpro_scan_ready = true/' \
    main.oxoflow > .msi-test-tmp2.oxoflow
"$OXO" dry-run .msi-test-tmp2.oxoflow \
    --arg fasta=test/fixtures/reference.fa \
    --arg msisensorpro_scan=test/fixtures/msisensor_scan.list \
    > /tmp/oxo-dryrun-msi2-$$.txt 2>&1
if grep -qE "^  [0-9]+\. msisensorpro_scan[^ ]*  \[run" /tmp/oxo-dryrun-msi2-$$.txt; then
    echo "somatic msisensorpro branch: scan rule scheduled despite msisensorpro_scan_ready"; exit 1
fi
grep -qE "^  [0-9]+\. msisensorpro_msi_pair1[^ ]*  \[run" /tmp/oxo-dryrun-msi2-$$.txt \
    || { echo "somatic msisensorpro branch: msi rule missing with scan_ready"; exit 1; }
# Default config must have no msisensorpro instance (header-only sheet).
if grep -qE "^  [0-9]+\. msisensorpro_[a-z_]*[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "somatic msisensorpro branch: rule scheduled with default config"; exit 1
fi
rm -f .msi-test-tmp.oxoflow .msi-test-tmp2.oxoflow
restore_pairs
echo "  msisensorpro_scan + msisensorpro_msi on with a filled pair sheet; scan off with scan_ready; off by default"

echo "==> somatic cnvkit branch: dry-run with call_cnvkit + filled pair sheet"
# Upstream nf-core/sarek 3.12.0 BAM_VARIANT_CALLING_CNVKIT: CNVKIT_BATCH (per
# pair, tumor then normal; samtools CRAM->BAM conversion; wes-flag hybrid/wgs
# method switch) -> CNVKIT_CALL -> CNVKIT_EXPORT ("vcf", prefix {pair}.cnvcall)
# + CNVKIT_GENEMETRICS. The port flips call_cnvkit and asserts all three port
# rules schedule with a pair row (and stay off by default).
sed 's/^call_cnvkit = false$/call_cnvkit = true/' main.oxoflow > .cnv-test-tmp.oxoflow
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\n' > config/somatic_pairs.tsv
# NOTE: no --samples here — same reason as the tiddit block above.
"$OXO" dry-run .cnv-test-tmp.oxoflow \
    --arg fasta=test/fixtures/reference.fa \
    --arg fasta_fai=test/fixtures/reference.fa.fai \
    > /tmp/oxo-dryrun-cnv-$$.txt 2>&1
for r in cnvkit_batch_pair1 cnvkit_genemetrics_pair1 cnvkit_export_pair1; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" /tmp/oxo-dryrun-cnv-$$.txt \
        || { echo "somatic cnvkit branch: ${r} not scheduled"; exit 1; }
done
# Default config must have no cnvkit instance (header-only sheet).
if grep -qE "^  [0-9]+\. cnvkit_[a-z_]*[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "somatic cnvkit branch: rule scheduled with default config"; exit 1
fi
rm -f .cnv-test-tmp.oxoflow
restore_pairs
echo "  cnvkit_batch + cnvkit_genemetrics + cnvkit_export on with a filled pair sheet; off by default"

echo "==> lofreq branch: dry-run with call_lofreq (cohort fan-out)"
# Upstream nf-core/sarek 3.12.0 wires lofreq only on the tumor-only path
# (BAM_VARIANT_CALLING_TUMOR_ONLY_LOFREQ: LOFREQ_CALLPARALLEL per sample,
# ext.args "--call-indels", prefix ${meta.id}.lofreq); there is no paired
# lofreq leg. The port fans lofreq_call over every cohort sample with a
# samtools CRAM->BAM pre-conversion. This block flips call_lofreq and asserts
# the cohort instances schedule (and stay off by default).
sed 's/^call_lofreq = false$/call_lofreq = true/' main.oxoflow > .lof-test-tmp.oxoflow
"$OXO" dry-run .lof-test-tmp.oxoflow \
    --arg fasta=test/fixtures/reference.fa \
    --arg fasta_fai=test/fixtures/reference.fa.fai \
    > /tmp/oxo-dryrun-lof-$$.txt 2>&1
for r in lofreq_call_cohort_test lofreq_call_cohort_test2 \
         bcftools_stats_lofreq_cohort_test \
         vcftools_tstv_count_lofreq_cohort_test; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" /tmp/oxo-dryrun-lof-$$.txt \
        || { echo "lofreq branch: ${r} not scheduled"; exit 1; }
done
# Default config must have no lofreq instance.
if grep -qE "^  [0-9]+\. lofreq_[a-z_]*[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "lofreq branch: rule scheduled with default config"; exit 1
fi
rm -f .lof-test-tmp.oxoflow
echo "  lofreq_call on (cohort fan-out + QC family); off by default"

echo "==> varlociraptor branch: gate matrix (call_mutect2 x pairs x call_varlociraptor) + mutations + executed shell"
# Upstream nf-core/sarek 3.12.0 wires varlociraptor via POST_VARIANTCALLING
# (VCF_VARLOCIRAPTOR_GERMLINE on the published caller VCFs; per sample:
# estimate alignment-properties, preprocess variants, call variants --output
# P.bcf generic --scenario S --obs alias=<preprocess output BCF>, filter-calls
# control-fdr local-smart, final bcftools sort). The port fans the germline
# leg over every cohort sample with the haplotypecaller VCF as the candidate,
# and the tumor-only leg over empty-control rows in config/somatic_pairs.tsv,
# gated on call_varlociraptor && call_mutect2 because its mutect2 tumor-only
# candidate VCF is produced only when call_mutect2 is true. The Python test
# runs the full call_mutect2 x call_varlociraptor x pair-sheet matrix
# (positive/negative scheduling, empty missing_inputs, producer coverage),
# mutation self-tests for the gate, and executed stub-shell checks for the
# valid and fail-closed candidate paths.
OXO="$OXO" python3 test/varlociraptor_gate_test.py
echo "  call_varlociraptor tumor-only leg gated on call_mutect2 + empty control; off by default; matrix/mutations/shell PASS"

echo "==> somatic ascat/controlfreec/msisensor2 branch: dry-run with the three flags + filled pair sheet"
# Upstream nf-core/sarek 3.12.0: BAM_VARIANT_CALLING_SOMATIC_ASCAT (ASCAT per
# pair, R pipeline via alleleCounter), BAM_VARIANT_CALLING_SOMATIC_CONTROLFREEC
# (MPILEUP_NORMAL + MPILEUP_TUMOR -> FREEC_SOMATIC -> ASSESS_SIGNIFICANCE +
# FREEC2BED), and MSISENSOR2_MSI wired ONLY on the tumor-only path
# (bam_variant_calling_tumor_only_all, -c 20 WES / -c 15 WGS). The port flips
# call_ascat + call_controlfreec + call_msisensor2 and asserts the paired
# chains schedule with a pair row while msisensor2 schedules for the
# empty-control (tumor-only) row only.
sed 's/^call_ascat = false$/call_ascat = true/; s/^call_controlfreec = false$/call_controlfreec = true/; s/^call_msisensor2 = false$/call_msisensor2 = true/' \
    main.oxoflow > .acf-test-tmp.oxoflow
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\ntumoronly\ttest\t\n' > config/somatic_pairs.tsv
# NOTE: no --samples here — same reason as the tiddit block above.
"$OXO" dry-run .acf-test-tmp.oxoflow > /tmp/oxo-dryrun-acf-$$.txt 2>&1
for r in ascat_somatic_pair1 \
         controlfreec_mpileup_pair1 \
         controlfreec_freec_pair1 \
         controlfreec_assesssignificance_pair1 \
         controlfreec2bed_pair1 \
         msisensor2_msi_tumoronly; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" /tmp/oxo-dryrun-acf-$$.txt \
        || { echo "ascat/controlfreec/msisensor2 branch: ${r} not scheduled"; exit 1; }
done
# msisensor2 is tumor-only upstream — it must NOT schedule for the pair.
if grep -qE "^  [0-9]+\. msisensor2_msi_pair1[^ ]*  \[run" /tmp/oxo-dryrun-acf-$$.txt; then
    echo "ascat/controlfreec/msisensor2 branch: msisensor2 scheduled for a paired row"; exit 1
fi
# Default config must have no ascat/controlfreec/msisensor2 instance.
if grep -qE "^  [0-9]+\. [a-z_]*(ascat|controlfreec|msisensor2)[a-z_0-9]*[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "ascat/controlfreec/msisensor2 branch: rule scheduled with default config"; exit 1
fi
rm -f .acf-test-tmp.oxoflow
restore_pairs
echo "  ascat_somatic + controlfreec chain paired; msisensor2 tumor-only; off by default"


echo "==> force_call_alleles branch: dry-run with call_mutect2 + force_call_alleles (co-writer gating)"
# Upstream nf-core/sarek 3.12.0 #2365 --force_call_alleles -> Mutect2
# --alleles (modules/nf-core/gatk4/mutect2/main.nf `alleles ?
# "--alleles ${alleles}"`). The port expresses it as complementary
# when-gated co-writers of the two Mutect2 rules. This block asserts the
# *_alleles instances schedule with the flag set (paired + tumor-only rows)
# and never at default, with the base twins mutually excluded.
sed 's@^call_mutect2 = false$@call_mutect2 = true@; s@^force_call_alleles = ""$@force_call_alleles = "test/fixtures/filtervarianttranches_fixture_resources.vcf.gz"@' main.oxoflow > .fca-test-tmp.oxoflow
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\ntumoronly\ttest\t\n' > config/somatic_pairs.tsv
"$OXO" dry-run .fca-test-tmp.oxoflow > /tmp/oxo-dryrun-fca-$$.txt 2>&1
for r in gatk_mutect2_paired_alleles_pair1 gatk_mutect2_tumor_only_alleles_tumoronly; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" /tmp/oxo-dryrun-fca-$$.txt \
        || { echo "force_call_alleles branch: ${r} not scheduled"; exit 1; }
done
# The base (no-alleles) twins must stay off while the flag is set.
if grep -qE "^  [0-9]+\. gatk_mutect2_paired_pair1[^ ]*  \[run" /tmp/oxo-dryrun-fca-$$.txt; then
    echo "force_call_alleles branch: base paired twin scheduled alongside the co-writer"; exit 1
fi
# Default config must have no alleles instance.
if grep -qE "^  [0-9]+\. gatk_mutect2_[a-z_]*alleles[a-z_0-9]*[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "force_call_alleles branch: alleles rule scheduled with default config"; exit 1
fi
rm -f .fca-test-tmp.oxoflow
restore_pairs
echo "  force_call_alleles on (both Mutect2 co-writers schedule); off by default"

echo "==> somatic mutect2 paired branch: dry-run with call_mutect2 + filled pair sheet"
# Mutect2 paired (no force-call alleles) must schedule both the paired and
# tumor-only instances plus FilterMutectCalls, and the paired command/declared
# outputs must carry the upstream .mutect2.f1r2.tar.gz artifact (no phantom
# .baf.tsv). Default config must remain free of mutect2 instances.
sed 's/^call_mutect2 = false$/call_mutect2 = true/' main.oxoflow > .mutect2-test-tmp.oxoflow
printf 'pair_id\texperiment\tcontrol\npair1\ttest\ttest2\ntumoronly\ttest\t\n' > config/somatic_pairs.tsv
"$OXO" dry-run .mutect2-test-tmp.oxoflow > /tmp/oxo-dryrun-mutect2-$$.txt 2>&1
for r in gatk_mutect2_paired_pair1 gatk_filtermutectcalls_paired_pair1 \
         gatk_mutect2_tumor_only_tumoronly gatk_filtermutectcalls_tumor_only_tumoronly; do
    grep -qE "^  [0-9]+\. ${r}[^ ]*  \[run" /tmp/oxo-dryrun-mutect2-$$.txt \
        || { echo "mutect2 paired branch: ${r} not scheduled"; exit 1; }
done
grep -q 'mutect2\.f1r2\.tar\.gz' /tmp/oxo-dryrun-mutect2-$$.txt \
    || { echo "mutect2 paired branch: f1r2 output missing from plan"; exit 1; }
if grep -q 'mutect2\.baf\.tsv' /tmp/oxo-dryrun-mutect2-$$.txt; then
    echo "mutect2 paired branch: phantom .baf.tsv still in plan"; exit 1
fi
if grep -qE "^  [0-9]+\. gatk_mutect2_[a-z_]*[^ ]*  \[run" /tmp/oxo-dryrun-$$.txt; then
    echo "mutect2 paired branch: rule scheduled with default config"; exit 1
fi
rm -f .mutect2-test-tmp.oxoflow
restore_pairs
echo "  mutect2 paired + tumor-only + FilterMutectCalls schedule; f1r2 in plan; off by default"

echo "==> G1 audit branch dry-run checks (WES mosdepth, GenomicsDB ref ordering, restored scatter rules, DeepVariant, Mutect2 paired/tumor-only, CNVkit, scatter BAM/CRAM)"
OXO="$OXO" bash test/g1_dryrun_checks.sh

echo "==> env pin audit (exact pins/immutable git + metadata dependency compatibility)"
python3 test/env_pin_check.py

echo "==> G1 audit contract static checks"
python3 test/audit_g1_contract_check.py

echo "==> VQSR fixture resource checks (config override wiring, fixture VCF/index, strict mv)"
python3 test/vqsr_check.py

echo "==> scientific-alignment executed shell tests (FilterVariantTranches known_snps resources, all VEP rules default vep_custom_args + override + mutation)"
bash test/audit_science_branch_test.sh

echo "==> staging regression checks (fastqc --outdir, scratch mv sources, mock smoke)"
bash test/staging_test.sh

echo "==> somatic contract static + mutation checks"
python3 test/somatic_contract_check.py

echo "==> somatic branch shell tests (stubbed tools: Mutect2, MuSE, MSIsensor-pro)"
bash test/somatic_branch_test.sh

echo "==> Control-FREEC + ASCAT branch shell tests (stubbed tools + ASCAT R mock)"
bash test/controlfreec_ascat_branch_test.sh

echo "==> G1 audit executed branch shell tests (WES mosdepth, FASTP, split merge, TIDDIT, Strelka, CNVkit, Mutect2, GenomicsDB, BAM merge, DeepVariant, MultiQC)"
bash test/audit_g1_branch_test.sh

echo "==> G1 audit executed old-logic mutation tests (strict fake-green, samtools -C, CNVkit WGS/WES, tumor-only orientation/priors, scatter deletion, old env pins)"
OXO="$OXO" bash test/audit_g1_mutation_test.sh

echo "==> P1 audit executed branch + old-logic mutation tests (Mutect2 RG SM normal, CNVkit --segment, Control-FREEC ref keys, Varlociraptor preprocess BCF, FreeBayes somatic args, TIDDIT --skip_assembly, snpEff htslib/xz env)"
bash test/audit_p1_test.sh

echo "==> P2 scientific-audit executed branch + mutation tests (prepare_intervals, Strelka/Manta target/WES/indelCandidates, LoFreq/Control-FREEC -l, DeepVariant --regions, GenomicsDB flags, MergeVcfs dictionary, docs contracts)"
bash test/audit_p2_test.sh

echo "==> P3 scientific-audit executed branch + mutation tests (varlociraptor XX/XY/contamination rendering, invalid sex/contamination fail-closed, upstream template parity, Mutect2 attribution/docs contracts)"
OXO="$OXO" python3 test/audit_p3_test.py

echo "==> usability contracts, coupled-flag and optional-branch dry-run matrices, bash -n on rendered/source shells"
OXO="$OXO" python3 test/usability_claims_test.py

echo "==> reference preparation executed shell tests (stubbed bwa/bwa-mem2/GATK/samtools)"
bash test/usability_refprep_test.sh

echo "==> phase-1 branch coverage executed shell tests (33 rules: UMI, aligners, markdup, core stats/variant calls, snpEff; failure/guard/stale/cleanup/validation/old-guard mutations)"
python3 test/branch_coverage_phase1_test.py

echo "==> gated-branch coverage executed shell tests (73 rules: FreeBayes/mpileup/TIDDIT/indexcov/cnvkit/MSIsensor2/NGSCheckMate/joint GVCF/VQSR/scatter/report tails; failure/guard/stale/cleanup/validation/mutations)"
python3 test/branch_coverage_gated_test.py

echo "==> branch truth table (172 rules, when atoms, pair gating, 16 engine dry-run spot-checks, gate-removal mutations)"
OXO="$OXO" python3 test/test_branch_truth_table.py

echo "==> branch coverage inventory drift + actual execution manifest cross-check"
python3 test/branch_coverage_inventory_test.py

echo "PASS"

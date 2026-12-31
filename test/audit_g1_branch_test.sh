#!/usr/bin/env bash
# Executed shell-branch tests for the G1 scientific-audit fixes.
#
# Every rule shell is extracted from main.oxoflow, rendered with real config
# tokens, and run with deterministic stub tools (clearly stubbed; no upstream
# data, network, or heavy conda environments required). Success paths,
# fail-closed missing-output paths, stale-output cleanup, custom out_dir and
# both mode branches are exercised.
set -euo pipefail
cd "$(dirname "$0")/.."
. test/branch_stubs.sh
. test/audit_g1_stubs.sh
init_test_env
make_audit_stubs

echo "==> mosdepth WES/WGS branches"
for rule in mosdepth_md_wes mosdepth_recal_wes; do
    new_work "mos_${rule}"
    printf 'fa\n' > "$W/fixtures/ref.fa"
    printf 'fa\n' > "$W/fixtures/ref.fa.fai"
    printf 'dict\n' > "$W/fixtures/ref.dict"
    printf 'cram\n' > "$W/fixtures/md.cram"
    render_rule "$rule" "input[0]=fixtures/md.cram" > "$W/rule.sh"
    run_shell "$W" STUB_LOG="$W/stub.log" \
        || { cat "$W/run.stderr" >&2; fail "$rule WES run failed"; }
    if [ "$rule" = mosdepth_md_wes ]; then p=md; else p=recal; fi
    T="$W/results/reports/mosdepth/test"
    assert_nonempty "$T/test.${p}.per-base.bed.gz"
    assert_nonempty "$T/test.${p}.per-base.bed.gz.csi"
    assert_nonempty "$T/test.${p}.mosdepth.summary.txt"
    assert_nonempty "$T/test.${p}.mosdepth.global.dist.txt"
    assert_not_exists "$T/test.${p}.regions.bed.gz"
    assert_not_contains "ARG:-n" "$W/stub.log"
    assert_not_contains "ARG:--by" "$W/stub.log"
    assert_not_contains "ARG:--fast-mode" "$W/stub.log"
    assert_scratch_clean
done
new_work mos_wgs
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
printf 'cram\n' > "$W/fixtures/md.cram"
render_rule mosdepth_md "input[0]=fixtures/md.cram" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" || { cat "$W/run.stderr" >&2; fail "mosdepth_md WGS failed"; }
T="$W/results/reports/mosdepth/test"
assert_nonempty "$T/test.md.regions.bed.gz"
assert_nonempty "$T/test.md.regions.bed.gz.csi"
assert_not_exists "$T/test.md.per-base.bed.gz"
assert_contains "ARG:-n" "$W/stub.log"
assert_contains "ARG:--by" "$W/stub.log"
assert_contains "ARG:--fast-mode" "$W/stub.log"
assert_scratch_clean
new_work mos_missing
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
printf 'cram\n' > "$W/fixtures/md.cram"
render_rule mosdepth_md_wes "input[0]=fixtures/md.cram" > "$W/rule.sh"
if run_shell "$W" MOSDEPTH_OMIT=per-base; then
    fail "mosdepth_md_wes: missing per-base output was masked"
fi
assert_contains "mosdepth_md_wes did not produce required output" "$W/run.stderr"
assert_not_exists "$W/results/reports/mosdepth/test/test.md.per-base.bed.gz"
assert_scratch_clean
echo "  mosdepth WES per-base + WGS regions + fail-closed missing output PASS"

echo "==> FASTP trim/split flags, zero-split normalization and stale cleanup"
new_work fastp_default
mkdir -p "$W/raw"
printf '@r\nACGT\n+\nIIII\n' | gzip -c > "$W/raw/test_R1.fastq.gz"
printf '@r\nTGCA\n+\nIIII\n' | gzip -c > "$W/raw/test_R2.fastq.gz"
render_rule fastp "config.trim_fastq=false" "config.split_fastq=50000000" "config.split_parts=false" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" FASTP_NUM_PARTS=1 \
    || { cat "$W/run.stderr" >&2; fail "fastp default flags failed"; }
for f in 0001.test-L1_R1.fastp.fastq.gz 0001.test-L1_R2.fastp.fastq.gz; do
    assert_nonempty "$W/results/preprocessing/fastp/test/$f"
done
assert_contains "ARG:--disable_adapter_trimming" "$W/stub.log"
assert_contains "ARG:--split_by_lines" "$W/stub.log"
assert_contains "ARG:200000000" "$W/stub.log"
assert_contains "ARG:--length_required" "$W/stub.log"
assert_contains "ARG:15" "$W/stub.log"
assert_scratch_clean

new_work fastp_trim_zero
mkdir -p "$W/raw"
printf '@r\nACGT\n+\nIIII\n' | gzip -c > "$W/raw/test_R1.fastq.gz"
printf '@r\nTGCA\n+\nIIII\n' | gzip -c > "$W/raw/test_R2.fastq.gz"
render_rule fastp "config.trim_fastq=true" "config.split_fastq=0" "config.split_parts=false" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "fastp trim_fastq=true split_fastq=0 failed"; }
for f in 0001.test-L1_R1.fastp.fastq.gz 0001.test-L1_R2.fastp.fastq.gz; do
    assert_nonempty "$W/results/preprocessing/fastp/test/$f"
done
assert_not_contains "ARG:--disable_adapter_trimming" "$W/stub.log"
assert_not_contains "ARG:--split_by_lines" "$W/stub.log"
assert_scratch_clean

new_work fastp_split_stale
mkdir -p "$W/raw" "$W/results/preprocessing/fastp/test" "$W/results/preprocessing/mapped/test"
printf '@r\nACGT\n+\nIIII\n' | gzip -c > "$W/raw/test_R1.fastq.gz"
printf '@r\nTGCA\n+\nIIII\n' | gzip -c > "$W/raw/test_R2.fastq.gz"
printf 'stale\n' > "$W/results/preprocessing/fastp/test/0009.test-L1_R1.fastp.fastq.gz"
printf 'stale\n' > "$W/results/preprocessing/fastp/test/0009.test-L1_R2.fastp.fastq.gz"
printf 'stale\n' > "$W/results/preprocessing/mapped/test/test.0009.bam"
render_rule fastp_split "config.trim_fastq=true" "config.split_fastq=1000" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" FASTP_NUM_PARTS=2 \
    || { cat "$W/run.stderr" >&2; fail "fastp_split stale-cleanup run failed"; }
assert_nonempty "$W/results/preprocessing/fastp/test/0001.test-L1_R1.fastp.fastq.gz"
assert_nonempty "$W/results/preprocessing/fastp/test/0002.test-L1_R2.fastp.fastq.gz"
assert_not_exists "$W/results/preprocessing/fastp/test/0009.test-L1_R1.fastp.fastq.gz"
assert_not_exists "$W/results/preprocessing/mapped/test/test.0009.bam"
assert_contains "ARG:4000" "$W/stub.log"
assert_scratch_clean

new_work fastp_umi_zero
mkdir -p "$W/results/preprocessing/umi/test"
printf 'r1\n' | gzip -c > "$W/results/preprocessing/umi/test/test-L1_1.fq.gz"
printf 'r2\n' | gzip -c > "$W/results/preprocessing/umi/test/test-L1_2.fq.gz"
render_rule fastp_umi "config.trim_fastq=true" "config.split_fastq=0" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "fastp_umi trim_fastq=true split_fastq=0 failed"; }
assert_nonempty "$W/results/preprocessing/fastp/test/0001.test-L1_R1.fastp.fastq.gz"
assert_not_contains "ARG:--disable_adapter_trimming" "$W/stub.log"
assert_not_contains "ARG:--split_by_lines" "$W/stub.log"
assert_scratch_clean

new_work fastp_split_missing
mkdir -p "$W/raw"
printf '@r\nACGT\n+\nIIII\n' | gzip -c > "$W/raw/test_R1.fastq.gz"
printf '@r\nTGCA\n+\nIIII\n' | gzip -c > "$W/raw/test_R2.fastq.gz"
render_rule fastp_split "config.trim_fastq=true" "config.split_fastq=1000" > "$W/rule.sh"
if run_shell "$W" FASTP_OMIT=r1part FASTP_NUM_PARTS=2; then
    fail "fastp_split: missing R1 parts were masked"
fi
assert_contains "fastp did not write matched split fastq parts" "$W/run.stderr"
assert_scratch_clean
echo "  FASTP adapter/split/zero-split/stale/missing-part branches PASS"

echo "==> BAM merge bounded wait + exact fresh part selection"
new_work bam_merge_ok
mkdir -p "$W/results/preprocessing/fastp/test" "$W/results/preprocessing/mapped/test"
printf 'r1\n' | gzip -c > "$W/results/preprocessing/fastp/test/0001.test-L1_R1.fastp.fastq.gz"
printf 'r1\n' | gzip -c > "$W/results/preprocessing/fastp/test/0002.test-L1_R1.fastp.fastq.gz"
printf 'bam\n' > "$W/results/preprocessing/mapped/test/test.0001.bam"
printf 'bam\n' > "$W/results/preprocessing/mapped/test/test.0002.bam"
printf 'stale\n' > "$W/results/preprocessing/mapped/test/test.0009.bam"
render_rule bam_merge_index_samtools "config.merge_wait_timeout=5" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "bam_merge success failed"; }
assert_nonempty "$W/results/preprocessing/mapped/test/test.sorted.bam"
assert_nonempty "$W/results/preprocessing/mapped/test/test.sorted.bam.bai"
assert_contains "ARG:test.0001.bam" "$W/stub.log"
assert_contains "ARG:test.0002.bam" "$W/stub.log"
assert_not_contains "ARG:test.0009.bam" "$W/stub.log"
assert_scratch_clean

new_work bam_merge_timeout
render_rule bam_merge_index_samtools "config.merge_wait_timeout=0" > "$W/rule.sh"
if run_shell "$W"; then fail "bam_merge: missing fastp parts did not time out"; fi
assert_contains "timed out after 0s waiting for fastp split parts" "$W/run.stderr"
assert_not_exists "$W/results/preprocessing/mapped/test/test.sorted.bam"
assert_scratch_clean

new_work bam_merge_missing_part
mkdir -p "$W/results/preprocessing/fastp/test" "$W/results/preprocessing/mapped/test"
printf 'r1\n' | gzip -c > "$W/results/preprocessing/fastp/test/0001.test-L1_R1.fastp.fastq.gz"
printf 'r1\n' | gzip -c > "$W/results/preprocessing/fastp/test/0002.test-L1_R1.fastp.fastq.gz"
printf 'bam\n' > "$W/results/preprocessing/mapped/test/test.0001.bam"
render_rule bam_merge_index_samtools "config.merge_wait_timeout=0" > "$W/rule.sh"
if run_shell "$W"; then fail "bam_merge: missing part BAM did not time out"; fi
assert_contains "waiting for 1 of 2 part BAMs" "$W/run.stderr"
assert_not_exists "$W/results/preprocessing/mapped/test/test.sorted.bam"
assert_scratch_clean

new_work bam_merge_fail
mkdir -p "$W/results/preprocessing/fastp/test" "$W/results/preprocessing/mapped/test"
printf 'r1\n' | gzip -c > "$W/results/preprocessing/fastp/test/0001.test-L1_R1.fastp.fastq.gz"
printf 'bam\n' > "$W/results/preprocessing/mapped/test/test.0001.bam"
render_rule bam_merge_index_samtools "config.merge_wait_timeout=5" > "$W/rule.sh"
if run_shell "$W" SAMTOOLS_EXIT=3; then fail "bam_merge: merge failure was masked"; fi
assert_not_exists "$W/results/preprocessing/mapped/test/test.sorted.bam"
assert_scratch_clean
echo "  bam_merge exact parts/stale exclusion/timeout/missing/failure PASS"

echo "==> TIDDIT producer/consumer naming contract (stubbed tools)"
new_work tiddit_contract
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
render_rule tiddit_sv_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" > "$W/tiddit.sh"
(cd "$W" && env TMPDIR="$SCRATCHROOT" PATH="$BIN:$PATH" STUB_LOG="$W/tiddit.log" TIDDIT_REQUIRE_SKIP=1 bash tiddit.sh) > "$W/tiddit.out" 2> "$W/tiddit.err" \
    || { cat "$W/tiddit.err" >&2; fail "tiddit_sv_somatic failed"; }
T="$W/results/variant_calling/tiddit/test_vs_test2"
for f in test_vs_test2.tiddit.normal.vcf test_vs_test2.tiddit.normal.ploidies.tab \
         test_vs_test2.tiddit.tumor.vcf test_vs_test2.tiddit.tumor.ploidies.tab; do
    assert_nonempty "$T/$f"
done
assert_not_exists "$T/test.tiddit.normal.vcf"
assert_eq "$(grep -c '^ARG:--skip_assembly$' "$W/tiddit.log")" "2" "tiddit_sv_somatic: --skip_assembly on both legs"
assert_eq "$(grep -c '^TOOL:tiddit$' "$W/tiddit.log")" "2" "tiddit_sv_somatic: two TIDDIT calls"
assert_contains "ARG:fixtures/normal.cram" "$W/tiddit.log"
assert_contains "ARG:fixtures/tumor.cram" "$W/tiddit.log"
record_execution tiddit_sv_somatic
render_rule svdb_merge_tiddit \
    "input[0]=results/variant_calling/tiddit/test_vs_test2/test_vs_test2.tiddit.normal.vcf" \
    "input[1]=results/variant_calling/tiddit/test_vs_test2/test_vs_test2.tiddit.tumor.vcf" > "$W/svdb.sh"
# Render_rule extracts raw shell text; TOML line-continuation backslashes are
# doubled in the source and must be single in the shell (the engine's parser
# does this unescaping).
python3 - "$W/svdb.sh" <<'PYUNESC'
import sys
p = sys.argv[1]
s = open(p, encoding="utf-8").read()
s = s.replace("\\\\\n", "\\\n")
open(p, "w", encoding="utf-8").write(s)
PYUNESC
(cd "$W" && env TMPDIR="$SCRATCHROOT" PATH="$BIN:$PATH" STUB_LOG="$W/svdb.log" bash svdb.sh) > "$W/svdb.out" 2> "$W/svdb.err" \
    || { cat "$W/svdb.err" >&2; fail "svdb_merge_tiddit failed"; }
assert_nonempty "$T/test_vs_test2.tiddit_sv_merge.vcf.gz"
assert_nonempty "$T/test_vs_test2.tiddit_sv_merge.vcf.gz.tbi"
assert_contains "ARG:results/variant_calling/tiddit/test_vs_test2/test_vs_test2.tiddit.normal.vcf" "$W/svdb.log"
assert_scratch_clean
record_execution svdb_merge_tiddit
echo "  TIDDIT producer + SVDB consumer pair-prefixed contract PASS"

echo "==> Strelka 2.9.10 germline/somatic output normalization"
new_work strelka_germline
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
render_rule strelka_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "strelka_germline failed"; }
T="$W/results/variant_calling/strelka/test"
for f in test.strelka.genome.vcf.gz test.strelka.genome.vcf.gz.tbi \
         test.strelka.variants.vcf.gz test.strelka.variants.vcf.gz.tbi; do
    assert_nonempty "$T/$f"
done
assert_not_exists "$T/test.strelka.genome.SNP.vcf.gz"
assert_contains "TOOL:configureStrelkaGermlineWorkflow.py" "$W/stub.log"
assert_contains "TOOL:python" "$W/stub.log"
assert_contains "ARG:--callRegions" "$W/stub.log"
assert_not_contains "ARG:--exome" "$W/stub.log"
assert_scratch_clean

new_work strelka_germline_missing
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
render_rule strelka_germline "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/target.bed.gz" "input[2]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
if run_shell "$W" STRELKA_OMIT=genome; then fail "strelka_germline: missing genome VCF was masked"; fi
assert_contains "expected exactly one Strelka germline genome.*.vcf.gz" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/strelka/test/test.strelka.genome.vcf.gz"
assert_scratch_clean

new_work strelka_somatic
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
render_rule strelka_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "strelka_somatic failed"; }
T="$W/results/variant_calling/strelkasomatic/test_vs_test2"
for f in test_vs_test2.strelka.somatic_snvs.vcf.gz test_vs_test2.strelka.somatic_snvs.vcf.gz.tbi \
         test_vs_test2.strelka.somatic_indels.vcf.gz test_vs_test2.strelka.somatic_indels.vcf.gz.tbi; do
    assert_nonempty "$T/$f"
done
assert_not_exists "$T/test_vs_test2.strelka.somatic.SNV.vcf.gz"
assert_scratch_clean

new_work strelka_somatic_missing
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
render_rule strelka_somatic "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed.gz" "input[3]=fixtures/target.bed.gz.tbi" > "$W/rule.sh"
if run_shell "$W" STRELKA_OMIT=snvs; then fail "strelka_somatic: missing snvs output was masked"; fi
assert_contains "Strelka somatic output missing or empty" "$W/run.stderr"
assert_scratch_clean
echo "  Strelka germline/somatic normalization + fail-closed missing output PASS"

echo "==> CNVkit pair rename + WGS/WES method contract"
new_work cnvkit_wgs
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
mkdir -p "$W/results/recalibrated/test" "$W/results/recalibrated/test2"
printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
printf 'cram\n' > "$W/results/recalibrated/test2/test2.recal.cram"
render_rule cnvkit_batch \
    "input[0]=results/recalibrated/test/test.recal.cram" \
    "input[1]=results/recalibrated/test2/test2.recal.cram" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "cnvkit_batch WGS failed"; }
T="$W/results/variant_calling/cnvkit/test_vs_test2"
for f in test_vs_test2.target.bed test_vs_test2.targetcoverage.cnn \
         test_vs_test2.antitargetcoverage.cnn test_vs_test2.cnr \
         test_vs_test2.cns test_vs_test2.call.cns; do
    assert_nonempty "$T/$f"
done
# Real cnvkit.py batch --method wgs writes a 0-byte antitarget BED; the rule
# must accept it (file exists and is published) while target BED is non-empty.
[ -f "$T/test_vs_test2.antitarget.bed" ] || fail "cnvkit_batch WGS: missing empty antitarget BED"
[ ! -s "$T/test_vs_test2.antitarget.bed" ] || fail "cnvkit_batch WGS stub should produce a 0-byte antitarget BED"
assert_not_exists "$T/tumor.cnr"
assert_not_exists "$T/tumor.targetcoverage.cnn"
assert_contains "TOOL:cnvkit.py" "$W/stub.log"
assert_contains "ARG:--normal" "$W/stub.log"
assert_contains "ARG:--method" "$W/stub.log"
assert_contains "ARG:wgs" "$W/stub.log"
assert_not_contains "ARG:--targets" "$W/stub.log"
case "$(next_arg "$W/stub.log" --method)" in
    wgs) ;;
    *) fail "cnvkit_batch WGS: --method was not wgs" ;;
esac
assert_scratch_clean
render_rule cnvkit_genemetrics \
    "input[0]=results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.cnr" \
    "input[1]=results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.call.cns" > "$W/gm.sh"
(cd "$W" && env TMPDIR="$SCRATCHROOT" PATH="$BIN:$PATH" STUB_LOG="$W/gm.log" bash gm.sh) > "$W/gm.out" 2> "$W/gm.err" \
    || { cat "$W/gm.err" >&2; fail "cnvkit_genemetrics failed"; }
assert_nonempty "$T/test_vs_test2.targetcoverage.genemetrics.tsv"
assert_contains "ARG:genemetrics" "$W/gm.log"
assert_contains "ARG:--segment" "$W/gm.log"
assert_not_contains "ARG:--segments" "$W/gm.log"
assert_eq "$(next_arg "$W/gm.log" --segment)" "results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.call.cns" "cnvkit genemetrics --segment target"
assert_contains "ARG:results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.cnr" "$W/gm.log"
if (cd "$W" && env TMPDIR="$SCRATCHROOT" PATH="$BIN:$PATH" STUB_LOG="$W/gm.log" CNVKIT_OMIT=genemetrics bash gm.sh) > "$W/gm2.out" 2> "$W/gm2.err"; then
    fail "cnvkit_genemetrics: missing output was masked"
fi
assert_contains "did not produce required output" "$W/gm2.err"
assert_not_exists "$T/test_vs_test2.targetcoverage.genemetrics.tsv"
assert_scratch_clean
record_execution cnvkit_genemetrics

new_work cnvkit_wes
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
printf 'chr1\t10\t20\n' > "$W/fixtures/targets.bed"
mkdir -p "$W/results/recalibrated/test" "$W/results/recalibrated/test2"
printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
printf 'cram\n' > "$W/results/recalibrated/test2/test2.recal.cram"
render_rule cnvkit_batch \
    "input[0]=results/recalibrated/test/test.recal.cram" \
    "input[1]=results/recalibrated/test2/test2.recal.cram" \
    "config.wes=true" "config.cnvkit_targets=fixtures/targets.bed" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "cnvkit_batch WES hybrid failed"; }
T="$W/results/variant_calling/cnvkit/test_vs_test2"
for f in test_vs_test2.antitarget.bed test_vs_test2.target.bed \
         test_vs_test2.targetcoverage.cnn test_vs_test2.antitargetcoverage.cnn \
         test_vs_test2.cnr test_vs_test2.cns test_vs_test2.call.cns; do
    assert_nonempty "$T/$f"
done
assert_contains "ARG:--method" "$W/stub.log"
assert_contains "ARG:hybrid" "$W/stub.log"
assert_contains "ARG:--targets" "$W/stub.log"
case "$(next_arg "$W/stub.log" --targets)" in
    */fixtures/targets.bed) ;;
    *) fail "cnvkit_batch WES: --targets did not point at config.cnvkit_targets" ;;
esac
assert_scratch_clean

new_work cnvkit_wes_no_targets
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
if run_shell "$W"; then fail "cnvkit_batch WES: missing targets was masked"; fi
assert_contains "CNVkit WES hybrid requires a target BED" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.cnr"
assert_scratch_clean

new_work cnvkit_wes_empty_targets
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
: > "$W/fixtures/targets.bed"
mkdir -p "$W/results/recalibrated/test" "$W/results/recalibrated/test2"
printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
printf 'cram\n' > "$W/results/recalibrated/test2/test2.recal.cram"
render_rule cnvkit_batch \
    "input[0]=results/recalibrated/test/test.recal.cram" \
    "input[1]=results/recalibrated/test2/test2.recal.cram" \
    "config.wes=true" "config.cnvkit_targets=fixtures/targets.bed" > "$W/rule.sh"
if run_shell "$W"; then fail "cnvkit_batch WES: empty targets BED was accepted"; fi
assert_contains "CNVkit targets BED not found or empty" "$W/run.stderr"
assert_scratch_clean

for mode in targetbed cnr; do
    new_work "cnvkit_missing_${mode}"
    printf 'fa\n' > "$W/fixtures/ref.fa"
    printf 'fa\n' > "$W/fixtures/ref.fa.fai"
    printf 'dict\n' > "$W/fixtures/ref.dict"
    mkdir -p "$W/results/recalibrated/test" "$W/results/recalibrated/test2"
    printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
    printf 'cram\n' > "$W/results/recalibrated/test2/test2.recal.cram"
    render_rule cnvkit_batch \
        "input[0]=results/recalibrated/test/test.recal.cram" \
        "input[1]=results/recalibrated/test2/test2.recal.cram" > "$W/rule.sh"
    if run_shell "$W" CNVKIT_OMIT="$mode"; then
        fail "cnvkit_batch: missing $mode was masked"
    fi
    assert_scratch_clean
done
echo "  CNVkit WGS (empty antitarget accepted) + WES hybrid targets + missing/empty targets PASS"

echo "==> Mutect2 orientation model + FilterMutectCalls / GetPileupSummaries / CalculateContamination"
new_work orientation_model
mkdir -p "$W/results/variant_calling/mutect2/test_vs_test2"
printf 'f1r2\n' | gzip -c > "$W/results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.f1r2.tar.gz"
render_rule gatk_learnreadorientationmodel_paired \
    "input[0]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.f1r2.tar.gz" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "LearnReadOrientationModel rule failed"; }
T="$W/results/variant_calling/mutect2/test_vs_test2"
assert_nonempty "$T/test_vs_test2.mutect2.artifactprior.tar.gz"
assert_contains "TOOL:gatk" "$W/stub.log"
assert_contains "ARG:LearnReadOrientationModel" "$W/stub.log"
assert_eq "$(next_arg "$W/stub.log" --input)" \
    "results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.f1r2.tar.gz" \
    "LearnReadOrientationModel --input"
assert_scratch_clean

new_work orientation_missing
mkdir -p "$W/results/variant_calling/mutect2/test_vs_test2"
render_rule gatk_learnreadorientationmodel_paired \
    "input[0]=results/variant_calling/mutect2/test_vs_test2/missing.f1r2.tar.gz" > "$W/rule.sh"
if run_shell "$W"; then fail "LearnReadOrientationModel: missing f1r2 was masked"; fi
assert_contains "Mutect2 f1r2 artifact not found" "$W/run.stderr"
assert_scratch_clean

new_work orientation_tumor_only
mkdir -p "$W/results/variant_calling/mutect2/test"
printf 'f1r2\n' | gzip -c > "$W/results/variant_calling/mutect2/test/test.mutect2.f1r2.tar.gz"
render_rule gatk_learnreadorientationmodel_tumor_only \
    "input[0]=results/variant_calling/mutect2/test/test.mutect2.f1r2.tar.gz" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "tumor-only LearnReadOrientationModel rule failed"; }
T="$W/results/variant_calling/mutect2/test"
assert_nonempty "$T/test.mutect2.artifactprior.tar.gz"
assert_contains "ARG:LearnReadOrientationModel" "$W/stub.log"
assert_eq "$(next_arg "$W/stub.log" --input)" \
    "results/variant_calling/mutect2/test/test.mutect2.f1r2.tar.gz" \
    "tumor-only LearnReadOrientationModel --input"
assert_scratch_clean

new_work orientation_tumor_only_missing
mkdir -p "$W/results/variant_calling/mutect2/test"
render_rule gatk_learnreadorientationmodel_tumor_only \
    "input[0]=results/variant_calling/mutect2/test/missing.f1r2.tar.gz" > "$W/rule.sh"
if run_shell "$W"; then fail "tumor-only LearnReadOrientationModel: missing f1r2 was masked"; fi
assert_contains "Mutect2 f1r2 artifact not found" "$W/run.stderr"
assert_scratch_clean

new_work filter_paired
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
T="$W/results/variant_calling/mutect2/test_vs_test2"
I="$W/results/intermediates/variant_calling/mutect2/test_vs_test2"
mkdir -p "$T" "$I"
printf 'vcf\n' | gzip -c > "$T/test_vs_test2.mutect2.vcf.gz"
printf 'tbi\n' > "$T/test_vs_test2.mutect2.vcf.gz.tbi"
printf 'stats\n' > "$T/test_vs_test2.mutect2.stats"
printf 'priors\n' | gzip -c > "$T/test_vs_test2.mutect2.artifactprior.tar.gz"
printf 'contam\n' > "$I/test_vs_test2.contamination.table"
printf 'seg\n' > "$I/test_vs_test2.segmentation.table"
render_rule gatk_filtermutectcalls_paired \
    "input[0]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz" \
    "input[1]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz.tbi" \
    "input[2]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.stats" \
    "input[3]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.artifactprior.tar.gz" \
    "config.contamination_estimation=true" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_PRIORS=1 \
    || { cat "$W/run.stderr" >&2; fail "FilterMutectCalls paired (contamination) failed"; }
for f in test_vs_test2.mutect2.filtered.vcf.gz \
         test_vs_test2.mutect2.filtered.vcf.gz.tbi \
         test_vs_test2.mutect2.filtered.vcf.gz.filteringStats.tsv; do
    assert_nonempty "$T/$f"
done
assert_not_exists "$T/test_vs_test2.mutect2.filtered.stats"
assert_contains "ARG:--orientation-bias-artifact-priors" "$W/stub.log"
assert_contains "ARG:--contamination-table" "$W/stub.log"
assert_contains "ARG:--tumor-segmentation" "$W/stub.log"
assert_eq "$(next_arg "$W/stub.log" --orientation-bias-artifact-priors)" \
    "results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.artifactprior.tar.gz" \
    "FilterMutectCalls orientation priors path"
assert_scratch_clean

new_work filter_paired_no_contam
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
T="$W/results/variant_calling/mutect2/test_vs_test2"
mkdir -p "$T"
printf 'vcf\n' | gzip -c > "$T/test_vs_test2.mutect2.vcf.gz"
printf 'tbi\n' > "$T/test_vs_test2.mutect2.vcf.gz.tbi"
printf 'stats\n' > "$T/test_vs_test2.mutect2.stats"
printf 'priors\n' | gzip -c > "$T/test_vs_test2.mutect2.artifactprior.tar.gz"
render_rule gatk_filtermutectcalls_paired \
    "input[0]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz" \
    "input[1]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz.tbi" \
    "input[2]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.stats" \
    "input[3]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.artifactprior.tar.gz" \
    "config.contamination_estimation=false" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_PRIORS=1 \
    || { cat "$W/run.stderr" >&2; fail "FilterMutectCalls paired (no contamination) failed"; }
assert_nonempty "$T/test_vs_test2.mutect2.filtered.vcf.gz.filteringStats.tsv"
assert_not_contains "ARG:--contamination-table" "$W/stub.log"
assert_scratch_clean

new_work filter_paired_missing_priors
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
T="$W/results/variant_calling/mutect2/test_vs_test2"
mkdir -p "$T"
printf 'vcf\n' | gzip -c > "$T/test_vs_test2.mutect2.vcf.gz"
printf 'tbi\n' > "$T/test_vs_test2.mutect2.vcf.gz.tbi"
printf 'stats\n' > "$T/test_vs_test2.mutect2.stats"
render_rule gatk_filtermutectcalls_paired \
    "input[0]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz" \
    "input[1]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz.tbi" \
    "input[2]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.stats" \
    "input[3]=results/variant_calling/mutect2/test_vs_test2/missing.artifactprior.tar.gz" \
    "config.contamination_estimation=false" > "$W/rule.sh"
if run_shell "$W"; then fail "FilterMutectCalls: missing orientation priors were masked"; fi
assert_contains "read-orientation artifact priors not found" "$W/run.stderr"
assert_not_exists "$T/test_vs_test2.mutect2.filtered.vcf.gz"
assert_scratch_clean

new_work filter_paired_missing_stats
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
T="$W/results/variant_calling/mutect2/test_vs_test2"
mkdir -p "$T"
printf 'vcf\n' | gzip -c > "$T/test_vs_test2.mutect2.vcf.gz"
printf 'tbi\n' > "$T/test_vs_test2.mutect2.vcf.gz.tbi"
printf 'stats\n' > "$T/test_vs_test2.mutect2.stats"
printf 'priors\n' | gzip -c > "$T/test_vs_test2.mutect2.artifactprior.tar.gz"
render_rule gatk_filtermutectcalls_paired \
    "input[0]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz" \
    "input[1]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz.tbi" \
    "input[2]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.stats" \
    "input[3]=results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.artifactprior.tar.gz" \
    "config.contamination_estimation=false" > "$W/rule.sh"
if run_shell "$W" GATK_OMIT=stats; then fail "FilterMutectCalls: missing filteringStats was masked"; fi
assert_contains "FilterMutectCalls did not produce required output" "$W/run.stderr"
assert_not_exists "$T/test_vs_test2.mutect2.filtered.vcf.gz"
assert_scratch_clean

new_work filter_tumor_only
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
run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_PRIORS=1 \
    || { cat "$W/run.stderr" >&2; fail "FilterMutectCalls tumor-only failed"; }
assert_nonempty "$T/test.mutect2.filtered.vcf.gz.filteringStats.tsv"
assert_not_exists "$T/test.mutect2.filtered.stats"
assert_contains "ARG:--orientation-bias-artifact-priors" "$W/stub.log"
assert_contains "ARG:--stats" "$W/stub.log"
assert_eq "$(next_arg "$W/stub.log" --orientation-bias-artifact-priors)" \
    "results/variant_calling/mutect2/test/test.mutect2.artifactprior.tar.gz" \
    "tumor-only FilterMutectCalls orientation priors path"
assert_not_contains "ARG:--contamination-table" "$W/stub.log"
assert_scratch_clean

new_work filter_tumor_only_missing_priors
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
T="$W/results/variant_calling/mutect2/test"
mkdir -p "$T"
printf 'vcf\n' | gzip -c > "$T/test.mutect2.vcf.gz"
printf 'tbi\n' > "$T/test.mutect2.vcf.gz.tbi"
printf 'stats\n' > "$T/test.mutect2.stats"
render_rule gatk_filtermutectcalls_tumor_only \
    "input[0]=results/variant_calling/mutect2/test/test.mutect2.vcf.gz" \
    "input[1]=results/variant_calling/mutect2/test/test.mutect2.vcf.gz.tbi" \
    "input[2]=results/variant_calling/mutect2/test/test.mutect2.stats" \
    "input[3]=results/variant_calling/mutect2/test/missing.artifactprior.tar.gz" > "$W/rule.sh"
if run_shell "$W"; then fail "FilterMutectCalls tumor-only: missing priors were masked"; fi
assert_contains "read-orientation artifact priors not found" "$W/run.stderr"
assert_not_exists "$T/test.mutect2.filtered.vcf.gz"
assert_scratch_clean

new_work filter_tumor_only_missing_stats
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
if run_shell "$W" GATK_OMIT=stats; then fail "FilterMutectCalls tumor-only: missing filteringStats was masked"; fi
assert_contains "FilterMutectCalls did not produce required output" "$W/run.stderr"
assert_not_exists "$T/test.mutect2.filtered.vcf.gz"
assert_scratch_clean

new_work filter_tumor_only_contam
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
T="$W/results/variant_calling/mutect2/test"
I="$W/results/intermediates/variant_calling/mutect2/test"
mkdir -p "$T" "$I"
printf 'vcf\n' | gzip -c > "$T/test.mutect2.vcf.gz"
printf 'tbi\n' > "$T/test.mutect2.vcf.gz.tbi"
printf 'stats\n' > "$T/test.mutect2.stats"
printf 'priors\n' | gzip -c > "$T/test.mutect2.artifactprior.tar.gz"
printf 'contam\n' > "$I/test.contamination.table"
printf 'seg\n' > "$I/test.segmentation.table"
render_rule gatk_filtermutectcalls_tumor_only \
    "input[0]=results/variant_calling/mutect2/test/test.mutect2.vcf.gz" \
    "input[1]=results/variant_calling/mutect2/test/test.mutect2.vcf.gz.tbi" \
    "input[2]=results/variant_calling/mutect2/test/test.mutect2.stats" \
    "input[3]=results/variant_calling/mutect2/test/test.mutect2.artifactprior.tar.gz" \
    "config.contamination_estimation=true" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_PRIORS=1 \
    || { cat "$W/run.stderr" >&2; fail "FilterMutectCalls tumor-only with contamination failed"; }
assert_contains "ARG:--contamination-table" "$W/stub.log"
assert_contains "ARG:--tumor-segmentation" "$W/stub.log"
assert_scratch_clean

new_work getpileup_custom_out
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
printf 'vcf\n' | gzip -c > "$W/fixtures/contamination.vcf.gz"
printf 'tbi\n' > "$W/fixtures/contamination.vcf.gz.tbi"
render_rule gatk_getpileupsummaries_paired \
    "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/contamination.vcf.gz" "input[3]=fixtures/contamination.vcf.gz.tbi" \
    "config.out_dir=custom_results" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "GetPileupSummaries custom out_dir failed"; }
T="$W/custom_results/intermediates/variant_calling/mutect2/test_vs_test2"
assert_nonempty "$T/test.pileups.table"
assert_nonempty "$T/test2.pileups.table"
assert_not_exists "$W/intermediates"
assert_eq "$(grep -c '^ARG:--variant$' "$W/stub.log")" "2" "GetPileupSummaries --variant count"
assert_eq "$(grep -c '^ARG:--intervals$' "$W/stub.log")" "2" "GetPileupSummaries --intervals count"
case "$(next_arg "$W/stub.log" --variant)" in
    */ref/contamination.vcf.gz) ;;
    *) fail "GetPileupSummaries --variant did not point at the staged contamination resource" ;;
esac
assert_scratch_clean

new_work getpileup_missing_resource
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
printf 'tbi\n' > "$W/fixtures/contamination.vcf.gz.tbi"
render_rule gatk_getpileupsummaries_paired \
    "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/missing.vcf.gz" "input[3]=fixtures/contamination.vcf.gz.tbi" \
    "config.out_dir=custom_results" > "$W/rule.sh"
if run_shell "$W"; then fail "GetPileupSummaries: missing contamination resource was masked"; fi
assert_contains "contamination_resource not found" "$W/run.stderr"
assert_not_exists "$W/custom_results/intermediates/variant_calling/mutect2/test_vs_test2/test.pileups.table"
assert_scratch_clean

new_work getpileup_missing_output
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
printf 'vcf\n' | gzip -c > "$W/fixtures/contamination.vcf.gz"
printf 'tbi\n' > "$W/fixtures/contamination.vcf.gz.tbi"
render_rule gatk_getpileupsummaries_paired \
    "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/contamination.vcf.gz" "input[3]=fixtures/contamination.vcf.gz.tbi" \
    "config.out_dir=custom_results" > "$W/rule.sh"
if run_shell "$W" GATK_OMIT=pileup; then fail "GetPileupSummaries: missing output was masked"; fi
assert_contains "GetPileupSummaries did not produce required output" "$W/run.stderr"
assert_not_exists "$W/custom_results/intermediates/variant_calling/mutect2/test_vs_test2/test.pileups.table"
assert_scratch_clean

new_work calc_contam
T="$W/custom_results/intermediates/variant_calling/mutect2/test_vs_test2"
mkdir -p "$T"
printf 'pileup\n' > "$T/test.pileups.table"
printf 'pileup\n' > "$T/test2.pileups.table"
render_rule gatk_calculatecontamination_paired \
    "input[0]=custom_results/intermediates/variant_calling/mutect2/test_vs_test2/test.pileups.table" \
    "input[1]=custom_results/intermediates/variant_calling/mutect2/test_vs_test2/test2.pileups.table" \
    "config.out_dir=custom_results" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_MATCHED=1 \
    || { cat "$W/run.stderr" >&2; fail "CalculateContamination custom out_dir failed"; }
assert_nonempty "$T/test_vs_test2.contamination.table"
assert_nonempty "$T/test_vs_test2.segmentation.table"
assert_not_exists "$W/intermediates"
assert_contains "ARG:--matched-normal" "$W/stub.log"
assert_contains "ARG:--tumor-segmentation" "$W/stub.log"
assert_scratch_clean
if run_shell "$W" GATK_OMIT=segmentation; then fail "CalculateContamination: missing segmentation was masked"; fi
assert_contains "CalculateContamination did not produce required output" "$W/run.stderr"
assert_not_exists "$T/test_vs_test2.contamination.table"
assert_scratch_clean

new_work getpileup_tumor_only
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
printf 'vcf\n' | gzip -c > "$W/fixtures/contamination.vcf.gz"
printf 'tbi\n' > "$W/fixtures/contamination.vcf.gz.tbi"
render_rule gatk_getpileupsummaries_tumor_only \
    "input[0]=fixtures/tumor.cram" "input[1]=fixtures/contamination.vcf.gz" \
    "input[2]=fixtures/contamination.vcf.gz.tbi" "config.out_dir=custom_results" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "tumor-only GetPileupSummaries failed"; }
T="$W/custom_results/intermediates/variant_calling/mutect2/test"
assert_nonempty "$T/test.pileups.table"
assert_not_exists "$W/intermediates"
assert_eq "$(grep -c '^ARG:--variant$' "$W/stub.log")" "1" "tumor-only GetPileupSummaries --variant count"
assert_eq "$(grep -c '^ARG:--intervals$' "$W/stub.log")" "1" "tumor-only GetPileupSummaries --intervals count"
assert_eq "$(next_arg "$W/stub.log" -I)" "fixtures/tumor.cram" "tumor-only GetPileupSummaries input"
assert_scratch_clean

new_work calc_contam_tumor_only
T="$W/custom_results/intermediates/variant_calling/mutect2/test"
mkdir -p "$T"
printf 'pileup\n' > "$T/test.pileups.table"
render_rule gatk_calculatecontamination_tumor_only \
    "input[0]=custom_results/intermediates/variant_calling/mutect2/test/test.pileups.table" \
    "config.out_dir=custom_results" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "tumor-only CalculateContamination failed"; }
assert_nonempty "$T/test.contamination.table"
assert_nonempty "$T/test.segmentation.table"
assert_not_exists "$W/intermediates"
assert_not_contains "ARG:--matched-normal" "$W/stub.log"
assert_contains "ARG:--tumor-segmentation" "$W/stub.log"
assert_scratch_clean
echo "  orientation model / FilterMutectCalls stats+priors / GetPileupSummaries args+out_dir / CalculateContamination (paired + tumor-only) PASS"

echo "==> GenomicsDB joint + scatter declared GVCF inputs and workspace cleanup"
new_work genomicsdb_joint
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
    || { cat "$W/run.stderr" >&2; fail "GenomicsDBImport joint failed"; }
J="$W/results/variant_calling/haplotypecaller/joint_variant_calling/whole_genome.joint"
assert_nonempty "$J/callset.json"
assert_not_exists "$J/stale.txt"
assert_eq "$(grep -c '^ARG:--variant$' "$W/stub.log")" "2" "joint GenomicsDB variant count"
assert_contains "ARG:GenomicsDBImport" "$W/stub.log"
assert_contains "ARG:--intervals" "$W/stub.log"
assert_eq "$(next_arg "$W/stub.log" --intervals)" "results/intervals/target.bed" "joint GenomicsDB target intervals"
assert_contains "ARG:--bypass-feature-reader" "$W/stub.log"
assert_not_contains "ARG:--merge-input-intervals" "$W/stub.log"
assert_scratch_clean

new_work genomicsdb_zero
mkdir -p "$W/results/intervals"
printf 'chr1\t0\t1000\n' > "$W/results/intervals/target.bed"
render_rule gatk_genomicsdbimport "input[0]=results/intervals/target.bed" > "$W/rule.sh"
if run_shell "$W"; then fail "GenomicsDBImport: zero GVCF inputs were accepted"; fi
assert_contains "no HaplotypeCaller GVCF inputs were expanded" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/haplotypecaller/joint_variant_calling/whole_genome.joint/callset.json"
assert_scratch_clean

new_work genomicsdb_missing
mkdir -p "$W/results/intervals"
printf 'chr1\t0\t1000\n' > "$W/results/intervals/target.bed"
render_rule gatk_genomicsdbimport \
    "input[0]=results/intervals/target.bed" \
    "input[1]=results/variant_calling/haplotypecaller/test/missing.g.vcf.gz" > "$W/rule.sh"
if run_shell "$W"; then fail "GenomicsDBImport: missing GVCF input was masked"; fi
assert_contains "GVCF input missing or empty" "$W/run.stderr"
assert_scratch_clean

new_work genomicsdb_scatter
mkdir -p "$W/results/intervals" \
         "$W/results/variant_calling/haplotypecaller/test/scatter" \
         "$W/results/variant_calling/haplotypecaller/test2/scatter" \
         "$W/results/variant_calling/haplotypecaller/joint_variant_calling/scatter/chr1.joint"
printf 'interval\n' | gzip -c > "$W/results/intervals/chr1.bed.gz"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test/scatter/chr1.haplotypecaller.g.vcf.gz"
printf 'gvcf\n' > "$W/results/variant_calling/haplotypecaller/test2/scatter/chr1.haplotypecaller.g.vcf.gz"
printf 'stale\n' > "$W/results/variant_calling/haplotypecaller/joint_variant_calling/scatter/chr1.joint/stale.txt"
render_rule gatk_genomicsdbimport_scatter "chr=chr1" \
    "input[0]=results/intervals/chr1.bed.gz" \
    "input[1]=results/variant_calling/haplotypecaller/test/scatter/chr1.haplotypecaller.g.vcf.gz" \
    "input[2]=results/variant_calling/haplotypecaller/test2/scatter/chr1.haplotypecaller.g.vcf.gz" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "GenomicsDBImport scatter failed"; }
J="$W/results/variant_calling/haplotypecaller/joint_variant_calling/scatter/chr1.joint"
assert_nonempty "$J/callset.json"
assert_not_exists "$J/stale.txt"
assert_eq "$(grep -c '^ARG:--variant$' "$W/stub.log")" "2" "scatter GenomicsDB variant count"
assert_contains "ARG:results/intervals/chr1.bed.gz" "$W/stub.log"
assert_scratch_clean
echo "  GenomicsDB joint/scatter declared GVCF expansion + stale workspace cleanup PASS"

echo "==> Scatter merge_index_samtools CRAM/BAM output mode"
new_work merge_cram
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
mkdir -p "$W/results/recalibrated/test/scatter"
printf 'cram\n' > "$W/results/recalibrated/test/scatter/chr1.recal.cram"
printf 'cram\n' > "$W/results/recalibrated/test/scatter/chr2.recal.cram"
render_rule merge_index_samtools \
    "input[0]=results/recalibrated/test/scatter/chr1.recal.cram" \
    "input[1]=results/recalibrated/test/scatter/chr2.recal.cram" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "scatter merge CRAM failed"; }
T="$W/results/recalibrated/test"
assert_nonempty "$T/test.recal.cram"
assert_nonempty "$T/test.recal.cram.crai"
assert_contains "ARG:-O" "$W/stub.log"
assert_contains "ARG:cram,version=3.0" "$W/stub.log"
assert_contains "ARG:--reference" "$W/stub.log"
assert_not_contains "ARG:bam" "$W/stub.log"
assert_not_contains "ARG:-C" "$W/stub.log"
assert_eq "$(head -n 1 "$T/test.recal.cram")" "CRAM" "CRAM merge content"
assert_scratch_clean

new_work merge_bam
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
mkdir -p "$W/results/recalibrated/test/scatter"
printf 'bam\n' > "$W/results/recalibrated/test/scatter/chr1.recal.bam"
printf 'bam\n' > "$W/results/recalibrated/test/scatter/chr2.recal.bam"
render_rule merge_index_samtools \
    "input[0]=results/recalibrated/test/scatter/chr1.recal.bam" \
    "input[1]=results/recalibrated/test/scatter/chr2.recal.bam" \
    "config.alignment_ext=bam" "config.recal_index_ext=bam.bai" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "scatter merge BAM failed"; }
T="$W/results/recalibrated/test"
assert_nonempty "$T/test.recal.bam"
assert_nonempty "$T/test.recal.bam.bai"
assert_contains "ARG:-O" "$W/stub.log"
assert_contains "ARG:bam" "$W/stub.log"
assert_not_contains "ARG:cram,version=3.0" "$W/stub.log"
assert_not_contains "ARG:-C" "$W/stub.log"
assert_eq "$(head -n 1 "$T/test.recal.bam")" "BAM" "BAM merge content"
assert_scratch_clean

new_work merge_missing_index
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
mkdir -p "$W/results/recalibrated/test/scatter"
printf 'cram\n' > "$W/results/recalibrated/test/scatter/chr1.recal.cram"
render_rule merge_index_samtools \
    "input[0]=results/recalibrated/test/scatter/chr1.recal.cram" > "$W/rule.sh"
if run_shell "$W" SAMTOOLS_OMIT=index; then fail "merge_index_samtools: missing index was masked"; fi
assert_contains "samtools index did not produce expected index" "$W/run.stderr"
assert_not_exists "$W/results/recalibrated/test/test.recal.cram"
assert_scratch_clean

new_work merge_mismatch_index
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
mkdir -p "$W/results/recalibrated/test/scatter"
printf 'cram\n' > "$W/results/recalibrated/test/scatter/chr1.recal.cram"
render_rule merge_index_samtools \
    "input[0]=results/recalibrated/test/scatter/chr1.recal.cram" \
    "config.recal_index_ext=bam.bai" > "$W/rule.sh"
if run_shell "$W"; then fail "merge_index_samtools: mismatched index extension was accepted"; fi
assert_contains "samtools index did not produce expected index" "$W/run.stderr"
assert_scratch_clean
echo "  scatter merge CRAM/BAM output + index validation PASS"

echo "==> DeepVariant WES/WGS model selection"
for wes in true false; do
    new_work "deepvariant_${wes}"
    printf 'fa\n' > "$W/fixtures/ref.fa"
    printf 'fa\n' > "$W/fixtures/ref.fa.fai"
    printf 'dict\n' > "$W/fixtures/ref.dict"
    render_rule deepvariant "input[0]=fixtures/tumor.cram" "input[1]=fixtures/target.bed" "config.wes=$wes" > "$W/rule.sh"
    run_shell "$W" STUB_LOG="$W/stub.log" \
        || { cat "$W/run.stderr" >&2; fail "deepvariant wes=$wes failed"; }
    T="$W/results/variant_calling/deepvariant/test"
    for f in test.deepvariant.vcf.gz test.deepvariant.vcf.gz.tbi \
             test.deepvariant.g.vcf.gz test.deepvariant.g.vcf.gz.tbi; do
        assert_nonempty "$T/$f"
    done
    assert_contains "ARG:--regions=" "$W/stub.log"
    case "$(grep '^ARG:--regions=' "$W/stub.log")" in
        *target.bed) ;;
        *) fail "deepvariant wes=$wes: --regions does not point at the target BED" ;;
    esac
    if [ "$wes" = true ]; then
        assert_contains "ARG:--model_type=WES" "$W/stub.log"
        assert_not_contains "ARG:--model_type=WGS" "$W/stub.log"
    else
        assert_contains "ARG:--model_type=WGS" "$W/stub.log"
        assert_not_contains "ARG:--model_type=WES" "$W/stub.log"
    fi
    assert_not_contains "ARG:--par_regions_bed" "$W/stub.log"
    assert_scratch_clean
done
new_work deepvariant_missing
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
render_rule deepvariant "input[0]=fixtures/tumor.cram" "input[1]=fixtures/target.bed" > "$W/rule.sh"
if run_shell "$W" DEEPVARIANT_OMIT=vcf; then fail "deepvariant: missing VCF output was masked"; fi
assert_contains "run_deepvariant did not produce required output" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/deepvariant/test/test.deepvariant.vcf.gz"
assert_scratch_clean
echo "  DeepVariant WES/WGS model selection + missing-output fail-closed PASS"

echo "==> MultiQC absolute config path with custom out_dir"
new_work multiqc_custom
mkdir -p "$W/assets"
cp assets/multiqc_config.yml "$W/assets/multiqc_config.yml"
cp assets/nf-core-sarek_logo_light.png "$W/assets/nf-core-sarek_logo_light.png"
render_rule multiqc "config.out_dir=custom_results" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "multiqc custom out_dir failed"; }
assert_nonempty "$W/custom_results/multiqc_report.html"
assert_contains "TOOL:multiqc" "$W/stub.log"
cfg_arg=$(next_arg "$W/stub.log" --config)
case "$cfg_arg" in
    /*/assets/multiqc_config.yml) ;;
    *) fail "multiqc config path is not an absolute assets path: $cfg_arg" ;;
esac
[ -f "$cfg_arg" ] || fail "multiqc config path does not exist: $cfg_arg"
assert_not_contains "../assets/multiqc_config.yml" "$W/stub.log"
assert_scratch_clean
if run_shell "$W" MULTIQC_OMIT=report; then fail "multiqc: missing report was masked"; fi
assert_contains "MultiQC did not produce" "$W/run.stderr"
assert_scratch_clean
echo "  MultiQC absolute config path + custom out_dir + report validation PASS"

echo "==> strict shell failure propagation (late tool failure after outputs written)"
new_work strict_failure
printf 'fa\n' > "$W/fixtures/ref.fa"
printf 'fa\n' > "$W/fixtures/ref.fa.fai"
printf 'dict\n' > "$W/fixtures/ref.dict"
render_rule gatk_mutect2_tumor_only "input[0]=fixtures/tumor.cram" > "$W/rule.sh"
if run_shell "$W" GATK_EXIT_AFTER_WRITE=1; then
    fail "strict shell: late gatk failure was masked"
fi
assert_not_exists "$W/results/variant_calling/mutect2/test/test.mutect2.vcf.gz"
assert_not_exists "$W/results/variant_calling/mutect2/test/test.mutect2.f1r2.tar.gz"
assert_scratch_clean
echo "  strict shell abort before publish (tool wrote outputs, exited 1) PASS"

echo "audit G1 branch tests PASS"

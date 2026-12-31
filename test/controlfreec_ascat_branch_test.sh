#!/usr/bin/env bash
# Executed shell-branch tests: Control-FREEC (mpileup, freec WES/WGS/custom,
# assess-significance, freec2bed) and ASCAT (XX/XY/unset sex, genomeVersion,
# purity/ploidy/penalty arg rendering, failure/validation/stale cleanup).
# Rule shells are extracted from main.oxoflow and run with stub tools; the
# ASCAT R pipeline itself is executed by test/ascat_mock_test.R when Rscript is
# available.
set -euo pipefail
cd "$(dirname "$0")/.."
. test/branch_stubs.sh
init_test_env

echo "==> Control-FREEC mpileup branches"
for mode in success samtools_fail samtools_omit bgzip_fail bgzip_omit; do
    new_work "cf_mpileup_${mode}"
    render_rule controlfreec_mpileup \
        "input[0]=fixtures/tumor.cram" \
        "input[1]=fixtures/normal.cram" \
        "input[2]=fixtures/target.bed" > "$W/rule.sh"
    T="$W/results/work/controlfreec/test_vs_test2"
    mkdir -p "$T"
    if [ "$mode" != success ]; then
        printf 'stale\n' > "$T/normal.mpileup.gz"
        printf 'stale\n' > "$T/tumor.mpileup.gz"
    fi
    case "$mode" in
        success)
            run_shell "$W" STUB_LOG="$W/stub.log" \
                || { cat "$W/run.stderr" >&2; fail "controlfreec_mpileup failed"; }
            assert_nonempty "$T/normal.mpileup.gz"
            assert_nonempty "$T/tumor.mpileup.gz"
            case "$(next_arg "$W/stub.log" --fasta-ref)" in
                */reference.fasta) ;;
                *) fail "controlfreec_mpileup --fasta-ref wrong" ;;
            esac
            assert_eq "$(grep -c '^ARG:-l$' "$W/stub.log")" "2" "controlfreec_mpileup: -l on both mpileup legs"
            case "$(next_arg "$W/stub.log" -l)" in
                */target.bed) ;;
                *) fail "controlfreec_mpileup: -l does not point at staged target BED" ;;
            esac
            assert_contains "TOOL:bgzip" "$W/stub.log"
            assert_scratch_clean
            ;;
        samtools_fail)
            if run_shell "$W" STUB_LOG="$W/stub.log" SAMTOOLS_EXIT=1; then
                fail "controlfreec_mpileup: samtools failure was masked"
            fi
            ;;
        samtools_omit)
            if run_shell "$W" STUB_LOG="$W/stub.log" SAMTOOLS_OMIT=1; then
                fail "controlfreec_mpileup: missing samtools output was masked"
            fi
            assert_contains "samtools mpileup did not produce" "$W/run.stderr"
            ;;
        bgzip_fail)
            if run_shell "$W" STUB_LOG="$W/stub.log" BGZIP_EXIT=3; then
                fail "controlfreec_mpileup: bgzip failure was masked"
            fi
            ;;
        bgzip_omit)
            if run_shell "$W" STUB_LOG="$W/stub.log" BGZIP_OMIT=1; then
                fail "controlfreec_mpileup: missing bgzip output was masked"
            fi
            assert_contains "bgzip did not produce" "$W/run.stderr"
            ;;
    esac
    if [ "$mode" != success ]; then
        assert_not_exists "$T/normal.mpileup.gz"
        assert_not_exists "$T/tumor.mpileup.gz"
        assert_scratch_clean
    fi
done
echo "  Control-FREEC mpileup: 5 branch cases PASS"

check_freec_targets() {
    local name=$1
    T="$W/results/variant_calling/controlfreec/test_vs_test2"
    assert_nonempty "$T/test_vs_test2.info.txt"
    assert_nonempty "$T/test_vs_test2.ratio.txt"
    assert_nonempty "$T/test_vs_test2.BAF.txt"
    assert_nonempty "$T/test_vs_test2.CNVs"
    assert_eq "$(cat "$T/test_vs_test2.info.txt")" "info" "$name info"
    assert_eq "$(cat "$T/test_vs_test2.ratio.txt")" "ratio" "$name ratio"
    assert_eq "$(cat "$T/test_vs_test2.BAF.txt")" "baf" "$name BAF"
    assert_eq "$(cat "$T/test_vs_test2.CNVs")" "cnvs" "$name CNVs"
    assert_scratch_clean
}

run_freec_success() {
    local name=$1 wes=$2
    new_work "cf_freec_${name}"
    if [ "$wes" = true ]; then
        render_rule controlfreec_freec "config.wes=true" \
            "config.cnvkit_targets=fixtures/targets.bed" \
            "input[0]=fixtures/normal.mpileup.gz" \
            "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
    else
        render_rule controlfreec_freec "config.wes=false" \
            "input[0]=fixtures/normal.mpileup.gz" \
            "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
    fi
    run_shell "$W" STUB_LOG="$W/stub.log" \
        FREEC_CONFIG_COPY="$W/config.captured.txt" \
        FREEC_EXPECT_CAPTURE="$([ "$wes" = true ] && echo 1 || echo 0)" \
        || { cat "$W/run.stderr" >&2; fail "controlfreec_freec $name failed"; }
    check_freec_targets "$name"
    local cfg="$W/config.captured.txt"
    if [ "$wes" = true ]; then
        bp=1.2; bpt=4; fgc=1; msp=30; nd=TRUE; pna=FALSE; rct=50
    else
        bp=0.8; bpt=2; fgc=0; msp=20; nd=FALSE; pna=TRUE; rct=10
    fi
    assert_line "bedgraphoutput = TRUE" "$cfg"
    assert_line "breakPointThreshold = $bp" "$cfg"
    assert_line "breakPointType = $bpt" "$cfg"
    assert_re '^chrLenFile = .*/ref/reference\.fasta\.fai$' "$cfg"
    assert_line "coefficientOfVariation = 0.05" "$cfg"
    assert_line "forceGCcontentNormalization = $fgc" "$cfg"
    assert_line "minimalSubclonePresence = $msp" "$cfg"
    assert_line "maxThreads = 2" "$cfg"
    assert_line "noisyData = $nd" "$cfg"
    assert_line "ploidy = 2" "$cfg"
    assert_line "printNA = $pna" "$cfg"
    assert_line "readCountThreshold = $rct" "$cfg"
    assert_line "sex = XX" "$cfg"
    assert_line "[control]" "$cfg"
    assert_line "[sample]" "$cfg"
    assert_line "[BAF]" "$cfg"
    assert_line "[target]" "$cfg"
    assert_line "inputFormat = pileup" "$cfg"
    assert_line "mateOrientation = FR" "$cfg"
    assert_re '^mateFile = .*normal\.mpileup\.gz$' "$cfg"
    assert_re '^mateFile = .*tumor\.mpileup\.gz$' "$cfg"
    assert_re '^fastaFile = .*/ref/reference\.fasta$' "$cfg"
    assert_re '^SNPfile = .*/ref/dbsnp\.vcf\.gz$' "$cfg"
    if [ "$wes" = true ]; then
        assert_re '^captureRegions = .*/fixtures/targets\.bed$' "$cfg"
    else
        assert_not_contains "captureRegions =" "$cfg"
    fi
    assert_re '^contamination = *$' "$cfg"
    assert_re '^contaminationAdjustment = *$' "$cfg"
    assert_re '^window = *$' "$cfg"
    assert_re '^minimalCoveragePerPosition = *$' "$cfg"
    assert_re '^minimalQualityPerPosition = *$' "$cfg"
    assert_contains "TOOL:freec" "$W/stub.log"
}

echo "==> Control-FREEC freec branches (WES, WGS, custom options)"
run_freec_success wes_true true
run_freec_success wes_false false

new_work cf_freec_custom
render_rule controlfreec_freec "config.wes=false" \
    "input[0]=fixtures/normal.mpileup.gz" \
    "input[1]=fixtures/tumor.mpileup.gz" \
    "config.cf_coeff=0.2" \
    "config.cf_contamination=0.1" \
    "config.cf_contamination_adjustment=true" \
    "config.cf_window=50000" \
    "config.cf_mincov=5" \
    "config.cf_minqual=20" \
    "config.cf_ploidy=4" \
    "config.sex=XY" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    FREEC_CONFIG_COPY="$W/config.captured.txt" \
    FREEC_EXPECT_CAPTURE=0 \
    || { cat "$W/run.stderr" >&2; fail "controlfreec_freec custom failed"; }
check_freec_targets custom
cfg="$W/config.captured.txt"
assert_line "coefficientOfVariation = 0.2" "$cfg"
assert_line "contamination = 0.1" "$cfg"
assert_line "contaminationAdjustment = TRUE" "$cfg"
assert_line "window = 50000" "$cfg"
assert_line "minimalCoveragePerPosition = 5" "$cfg"
assert_line "minimalQualityPerPosition = 20" "$cfg"
assert_line "ploidy = 4" "$cfg"
assert_line "sex = XY" "$cfg"
assert_re '^chrLenFile = .*/ref/reference\.fasta\.fai$' "$cfg"
assert_re '^fastaFile = .*/ref/reference\.fasta$' "$cfg"
assert_re '^SNPfile = .*/ref/dbsnp\.vcf\.gz$' "$cfg"
assert_not_contains "captureRegions =" "$cfg"

echo "==> Control-FREEC required reference inputs fail closed"
check_freec_missing_ref() {
    local name=$1
    shift
    local needle=$1
    shift
    new_work "cf_freec_missing_${name}"
    render_rule controlfreec_freec "config.wes=false" \
        "input[0]=fixtures/normal.mpileup.gz" \
        "input[1]=fixtures/tumor.mpileup.gz" "$@" > "$W/rule.sh"
    T="$W/results/variant_calling/controlfreec/test_vs_test2"
    : > "$W/stub.log"
    if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_CONFIG_COPY="$W/config.captured.txt"; then
        fail "controlfreec_freec $name: missing reference input was masked"
    fi
    assert_contains "$needle" "$W/run.stderr"
    assert_not_contains "TOOL:freec" "$W/stub.log"
    assert_not_exists "$T/test_vs_test2.info.txt"
    assert_not_exists "$T/test_vs_test2.ratio.txt"
    assert_not_exists "$T/test_vs_test2.BAF.txt"
    assert_not_exists "$T/test_vs_test2.CNVs"
    assert_scratch_clean
}
check_freec_missing_ref fasta "reference FASTA not found" "config.fasta=fixtures/missing.fa"
check_freec_missing_ref fasta_fai "reference FASTA index not found" "config.fasta_fai=fixtures/missing.fa.fai"
check_freec_missing_ref dbsnp "dbSNP VCF not found" "config.dbsnp=fixtures/missing.vcf.gz"
check_freec_missing_ref dbsnp_tbi "dbSNP VCF index not found" "config.dbsnp_tbi=fixtures/missing.vcf.gz.tbi"

new_work cf_freec_wes_no_targets
render_rule controlfreec_freec "config.wes=true" \
    "config.cnvkit_targets=" \
    "input[0]=fixtures/normal.mpileup.gz" \
    "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
: > "$W/stub.log"
if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_CONFIG_COPY="$W/config.captured.txt"; then
    fail "controlfreec_freec WES without target BED was masked"
fi
assert_contains "Control-FREEC WES requires a target BED" "$W/run.stderr"
assert_not_contains "TOOL:freec" "$W/stub.log"
assert_not_exists "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.info.txt"
assert_scratch_clean

new_work cf_freec_wes_empty_targets
: > "$W/fixtures/empty_targets.bed"
render_rule controlfreec_freec "config.wes=true" \
    "config.cnvkit_targets=fixtures/empty_targets.bed" \
    "input[0]=fixtures/normal.mpileup.gz" \
    "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
: > "$W/stub.log"
if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_CONFIG_COPY="$W/config.captured.txt"; then
    fail "controlfreec_freec WES with empty target BED was masked"
fi
assert_contains "Control-FREEC WES target BED not found or empty" "$W/run.stderr"
assert_not_contains "TOOL:freec" "$W/stub.log"
assert_not_exists "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.info.txt"
assert_scratch_clean
echo "  Control-FREEC reference fail-closed: 6 branch cases PASS"

for mode in tool_fail omit_info omit_ratio omit_baf omit_cnvs; do
    new_work "cf_freec_${mode}"
    render_rule controlfreec_freec "config.wes=false" \
        "input[0]=fixtures/normal.mpileup.gz" \
        "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
    T="$W/results/variant_calling/controlfreec/test_vs_test2"
    mkdir -p "$T"
    for f in test_vs_test2.info.txt test_vs_test2.ratio.txt \
             test_vs_test2.BAF.txt test_vs_test2.CNVs; do
        printf 'stale\n' > "$T/$f"
    done
    case "$mode" in
        tool_fail)
            if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_EXIT=1; then
                fail "controlfreec_freec: tool failure was masked"
            fi
            ;;
        omit_info)
            if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_OMIT=info; then
                fail "controlfreec_freec: missing info was masked"
            fi
            ;;
        omit_ratio)
            if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_OMIT=ratio; then
                fail "controlfreec_freec: missing ratio was masked"
            fi
            ;;
        omit_baf)
            if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_OMIT=baf; then
                fail "controlfreec_freec: missing BAF was masked"
            fi
            ;;
        omit_cnvs)
            if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_OMIT=cnvs; then
                fail "controlfreec_freec: missing CNVs was masked"
            fi
            ;;
    esac
    for f in test_vs_test2.info.txt test_vs_test2.ratio.txt \
             test_vs_test2.BAF.txt test_vs_test2.CNVs; do
        assert_not_exists "$T/$f"
    done
    assert_scratch_clean
    case "$mode" in
        omit_*)
            assert_contains "Control-FREEC did not produce required output" "$W/run.stderr"
            ;;
    esac
done
echo "  Control-FREEC freec: 8 branch cases PASS"

echo "==> Control-FREEC assess-significance + freec2bed branches"
new_work cf_assess_success
render_rule controlfreec_assesssignificance \
    "input[0]=fixtures/CNVs" "input[1]=fixtures/ratio.txt" > "$W/rule.sh"
T="$W/results/variant_calling/controlfreec/test_vs_test2"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "controlfreec_assesssignificance failed"; }
assert_nonempty "$T/test_vs_test2.p.value.txt"
assert_not_exists "$W/fixtures/CNVs.p.value.txt"
assert_contains "TOOL:R" "$W/stub.log"
assert_contains "ARG:--slave" "$W/stub.log"
assert_scratch_clean

for mode in r_exit r_omit r_empty; do
    new_work "cf_assess_${mode}"
    render_rule controlfreec_assesssignificance \
        "input[0]=fixtures/CNVs" "input[1]=fixtures/ratio.txt" > "$W/rule.sh"
    T="$W/results/variant_calling/controlfreec/test_vs_test2"
    mkdir -p "$T"
    printf 'stale\n' > "$T/test_vs_test2.p.value.txt"
    case "$mode" in
        r_exit)
            if run_shell "$W" STUB_LOG="$W/stub.log" R_EXIT=5; then
                fail "controlfreec_assesssignificance: R failure was masked"
            fi
            ;;
        r_omit)
            if run_shell "$W" STUB_LOG="$W/stub.log" R_OMIT=1; then
                fail "controlfreec_assesssignificance: missing output was masked"
            fi
            assert_contains "did not write" "$W/run.stderr"
            ;;
        r_empty)
            if run_shell "$W" STUB_LOG="$W/stub.log" R_EMPTY=1; then
                fail "controlfreec_assesssignificance: empty output was masked"
            fi
            assert_contains "did not write" "$W/run.stderr"
            ;;
    esac
    assert_not_exists "$T/test_vs_test2.p.value.txt"
    assert_scratch_clean
done

new_work cf_2bed_success
render_rule controlfreec2bed "input[0]=fixtures/ratio.txt" > "$W/rule.sh"
T="$W/results/variant_calling/controlfreec/test_vs_test2"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "controlfreec2bed failed"; }
assert_nonempty "$T/test_vs_test2.bed"
assert_contains "chr1" "$T/test_vs_test2.bed"
assert_eq "$(next_arg "$W/stub.log" -f)" "fixtures/ratio.txt" "freec2bed -f"
assert_contains "ARG:2" "$W/stub.log"
assert_scratch_clean

for mode in exit empty; do
    new_work "cf_2bed_${mode}"
    render_rule controlfreec2bed "input[0]=fixtures/ratio.txt" > "$W/rule.sh"
    T="$W/results/variant_calling/controlfreec/test_vs_test2"
    mkdir -p "$T"
    printf 'stale\n' > "$T/test_vs_test2.bed"
    if [ "$mode" = exit ]; then
        if run_shell "$W" STUB_LOG="$W/stub.log" FREEC2BED_EXIT=2; then
            fail "controlfreec2bed: tool failure was masked"
        fi
    else
        if run_shell "$W" STUB_LOG="$W/stub.log" FREEC2BED_EMPTY=1; then
            fail "controlfreec2bed: empty output was masked"
        fi
        assert_contains "did not produce" "$W/run.stderr"
    fi
    assert_not_exists "$T/test_vs_test2.bed"
    assert_scratch_clean
done
echo "  Control-FREEC assess/freec2bed: 7 branch cases PASS"

run_ascat_success() {
    local name=$1 sex=$2 chrom=$3 purity=$4 ploidy=$5 penalty=$6 genome=$7
    local exp_sex=$8 exp_purity=$9 exp_ploidy=${10}
    new_work "ascat_shell_${name}"
    render_rule ascat_somatic \
        "input[0]=fixtures/tumor.cram" \
        "input[1]=fixtures/normal.cram" \
        "input[2]=fixtures/target.bed" \
        "config.fasta=fixtures/ref.fa" \
        "config.ascat_alleles=fixtures/alleles_dir" \
        "config.ascat_loci=fixtures/loci_dir" \
        "config.sex=$sex" \
        "config.ascat_purity=$purity" \
        "config.ascat_ploidy=$ploidy" \
        "config.ascat_penalty=$penalty" \
        "config.ascat_genome=$genome" \
        "effective_threads=4" > "$W/rule.sh"
    T="$W/results/variant_calling/ascat/test_vs_test2"
    run_shell "$W" STUB_LOG="$W/stub.log" \
        || { cat "$W/run.stderr" >&2; fail "ascat_somatic $name failed"; }
    for suffix in segments.txt cnvs.txt purityploidy.txt metrics.txt; do
        assert_nonempty "$T/test_vs_test2.$suffix"
    done
    assert_eq "$(grep -c '^RARG' "$W/stub.log")" "20" "ascat $name argument count"
    assert_eq "$(sed -n 's/^RARG8://p' "$W/stub.log")" "$exp_sex" "ascat $name sex"
    assert_eq "$(sed -n 's/^RARG9://p' "$W/stub.log")" "$chrom" "ascat $name chrom_names"
    assert_eq "$(sed -n 's/^RARG10://p' "$W/stub.log")" "$exp_purity" "ascat $name purity"
    assert_eq "$(sed -n 's/^RARG11://p' "$W/stub.log")" "$exp_ploidy" "ascat $name ploidy"
    assert_eq "$(sed -n 's/^RARG12://p' "$W/stub.log")" "4" "ascat $name threads"
    assert_eq "$(sed -n 's/^RARG13://p' "$W/stub.log")" "$penalty" "ascat $name penalty"
    assert_eq "$(sed -n 's/^RARG14://p' "$W/stub.log")" "$genome" "ascat $name genome"
    assert_eq "$(sed -n 's/^RARG15://p' "$W/stub.log")" "NULL" "ascat $name WGS BED NULL"
    assert_eq "$(sed -n 's/^RARG16://p' "$W/stub.log")" "20" "ascat $name min_base_qual"
    assert_eq "$(sed -n 's/^RARG17://p' "$W/stub.log")" "35" "ascat $name min_map_qual"
    assert_eq "$(sed -n 's/^RARG18://p' "$W/stub.log")" "10" "ascat $name minCounts"
    assert_eq "$(sed -n 's/^RARG19://p' "$W/stub.log")" "NULL" "ascat $name GC NULL"
    assert_eq "$(sed -n 's/^RARG20://p' "$W/stub.log")" "NULL" "ascat $name RT NULL"
    if grep -q '^RARG[0-9]*:$' "$W/stub.log"; then
        fail "ascat $name passed an empty argument"
    fi
    case "$(sed -n 's/^RARG7://p' "$W/stub.log")" in
        */fixtures/ref.fa) ;;
        *) fail "ascat $name fasta arg wrong" ;;
    esac
    assert_scratch_clean
}

echo "==> ASCAT shell branches (XX/XY/unset sex, genomeVersion, overrides)"
run_ascat_success xx_hg38 "XX" "c(1:22, 'X')" \
    "" "" "70" "hg38" "XX" "NULL" "NULL"
run_ascat_success xy_hg38 "XY" "c(1:22, 'X', 'Y')" \
    "" "" "70" "hg38" "XY" "NULL" "NULL"
run_ascat_success xy_hg19_custom "XY" "c(1:22, 'X', 'Y')" \
    "0.4" "2.1" "65" "hg19" "XY" "0.4" "2.1"
run_ascat_success unset_sex "" "c(1:22, 'X', 'Y')" \
    "" "" "70" "hg38" "NULL" "NULL" "NULL"

for mode in rscript_fail missing_metrics missing_fasta; do
    new_work "ascat_shell_${mode}"
    if [ "$mode" = missing_fasta ]; then fasta=fixtures/missing.fa; else fasta=fixtures/ref.fa; fi
    render_rule ascat_somatic \
        "input[0]=fixtures/tumor.cram" \
        "input[1]=fixtures/normal.cram" \
        "input[2]=fixtures/target.bed" \
        "config.fasta=$fasta" \
        "config.ascat_alleles=fixtures/alleles_dir" \
        "config.ascat_loci=fixtures/loci_dir" \
        "config.sex=XX" \
        "config.ascat_genome=hg38" \
        "effective_threads=4" > "$W/rule.sh"
    T="$W/results/variant_calling/ascat/test_vs_test2"
    mkdir -p "$T"
    for suffix in segments.txt cnvs.txt purityploidy.txt metrics.txt; do
        printf 'stale\n' > "$T/test_vs_test2.$suffix"
    done
    case "$mode" in
        rscript_fail)
            if run_shell "$W" STUB_LOG="$W/stub.log" RSCRIPT_EXIT=1; then
                fail "ascat_somatic: Rscript failure was masked"
            fi
            ;;
        missing_metrics)
            if run_shell "$W" STUB_LOG="$W/stub.log" RSCRIPT_OMIT=metrics.txt; then
                fail "ascat_somatic: missing metrics was masked"
            fi
            assert_contains "ASCAT did not produce" "$W/run.stderr"
            ;;
        missing_fasta)
            if run_shell "$W" STUB_LOG="$W/stub.log"; then
                fail "ascat_somatic: missing fasta was masked"
            fi
            assert_contains "reference FASTA not found" "$W/run.stderr"
            ;;
    esac
    for suffix in segments.txt cnvs.txt purityploidy.txt metrics.txt; do
        assert_not_exists "$T/test_vs_test2.$suffix"
    done
    assert_scratch_clean
done
echo "  ASCAT shell: 7 branch cases PASS"

echo "==> ASCAT WES BED, LogR GC/RT, threshold and fail-closed branches"
new_work ascat_shell_wes_bed
render_rule ascat_somatic \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed" \
    "config.fasta=fixtures/ref.fa" \
    "config.ascat_alleles=fixtures/alleles_dir" \
    "config.ascat_loci=fixtures/loci_dir" \
    "config.sex=XX" \
    "config.wes=true" \
    "config.ascat_genome=hg38" \
    "effective_threads=4" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "ascat_somatic WES BED run failed"; }
assert_eq "$(sed -n 's/^RARG15://p' "$W/stub.log")" "$(cd "$W" && pwd)/fixtures/target.bed" "ascat WES BED_file"
assert_eq "$(sed -n 's/^RARG19://p' "$W/stub.log")" "NULL" "ascat WES GC default NULL"
assert_eq "$(sed -n 's/^RARG20://p' "$W/stub.log")" "NULL" "ascat WES RT default NULL"
assert_scratch_clean

for mode in wes_missing_bed wes_empty_bed; do
    new_work "ascat_shell_${mode}"
    render_rule ascat_somatic \
        "input[0]=fixtures/tumor.cram" \
        "input[1]=fixtures/normal.cram" \
        "input[2]=fixtures/target.bed" \
        "config.fasta=fixtures/ref.fa" \
        "config.ascat_alleles=fixtures/alleles_dir" \
        "config.ascat_loci=fixtures/loci_dir" \
        "config.sex=XX" \
        "config.wes=true" \
        "config.ascat_genome=hg38" \
        "effective_threads=4" > "$W/rule.sh"
    if [ "$mode" = wes_missing_bed ]; then
        rm -f "$(cd "$W" && pwd)/fixtures/target.bed"
    else
        : > "$(cd "$W" && pwd)/fixtures/target.bed"
    fi
    T="$W/results/variant_calling/ascat/test_vs_test2"
    mkdir -p "$T"
    printf 'stale\n' > "$T/test_vs_test2.segments.txt"
    if run_shell "$W" STUB_LOG="$W/stub.log"; then
        fail "ascat_somatic: $mode was accepted"
    fi
    assert_contains "WES target interval BED not found or empty" "$W/run.stderr"
    if [ -s "$W/stub.log" ]; then fail "ascat_somatic: $mode invoked Rscript before failing closed"; fi
    assert_not_exists "$T/test_vs_test2.segments.txt"
    assert_scratch_clean
done

new_work ascat_shell_gc_rt
printf 'gc\n' > "$(cd "$W" && pwd)/fixtures/gc.txt"
printf 'rt\n' > "$(cd "$W" && pwd)/fixtures/rt.txt"
mkdir -p "$(cd "$W" && pwd)/fixtures/gc_dir" "$(cd "$W" && pwd)/fixtures/rt_dir"
printf 'gc\n' > "$W/fixtures/gc_dir/GC_G1000.txt"
printf 'rt\n' > "$W/fixtures/rt_dir/RT_G1000.txt"
render_rule ascat_somatic \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed" \
    "config.fasta=fixtures/ref.fa" \
    "config.ascat_alleles=fixtures/alleles_dir" \
    "config.ascat_loci=fixtures/loci_dir" \
    "config.sex=XY" \
    "config.ascat_loci_gc=fixtures/gc.txt" \
    "config.ascat_loci_rt=fixtures/rt.txt" \
    "effective_threads=4" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "ascat_somatic GC+RT run failed"; }
assert_eq "$(sed -n 's/^RARG19://p' "$W/stub.log")" "$(cd "$W" && pwd)/fixtures/gc.txt" "ascat GC file arg"
assert_eq "$(sed -n 's/^RARG20://p' "$W/stub.log")" "$(cd "$W" && pwd)/fixtures/rt.txt" "ascat RT file arg"
assert_scratch_clean

new_work ascat_shell_gc_only
printf 'gc\n' > "$(cd "$W" && pwd)/fixtures/gc.txt"
render_rule ascat_somatic \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed" \
    "config.fasta=fixtures/ref.fa" \
    "config.ascat_alleles=fixtures/alleles_dir" \
    "config.ascat_loci=fixtures/loci_dir" \
    "config.sex=XX" \
    "config.ascat_loci_gc=fixtures/gc.txt" \
    "effective_threads=4" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "ascat_somatic GC-only run failed"; }
assert_eq "$(sed -n 's/^RARG19://p' "$W/stub.log")" "$(cd "$W" && pwd)/fixtures/gc.txt" "ascat GC-only arg"
assert_eq "$(sed -n 's/^RARG20://p' "$W/stub.log")" "NULL" "ascat GC-only RT NULL"
assert_scratch_clean

new_work ascat_shell_gc_dir
mkdir -p "$(cd "$W" && pwd)/fixtures/gc_dir"
printf 'gc\n' > "$W/fixtures/gc_dir/GC_G1000.txt"
render_rule ascat_somatic \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed" \
    "config.fasta=fixtures/ref.fa" \
    "config.ascat_alleles=fixtures/alleles_dir" \
    "config.ascat_loci=fixtures/loci_dir" \
    "config.sex=XX" \
    "config.ascat_loci_gc=fixtures/gc_dir" \
    "effective_threads=4" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "ascat_somatic GC-dir run failed"; }
assert_eq "$(sed -n 's/^RARG19://p' "$W/stub.log")" "$(cd "$W" && pwd)/fixtures/gc_dir" "ascat GC dir arg"
assert_scratch_clean

for mode in rt_without_gc missing_gc missing_rt; do
    new_work "ascat_shell_${mode}"
    printf 'gc\n' > "$(cd "$W" && pwd)/fixtures/gc.txt"
    printf 'rt\n' > "$(cd "$W" && pwd)/fixtures/rt.txt"
    gc=""; rt=""
    case "$mode" in
        rt_without_gc) rt=fixtures/rt.txt ;;
        missing_gc) gc=fixtures/does_not_exist_gc.txt ;;
        missing_rt) gc=fixtures/gc.txt; rt=fixtures/does_not_exist_rt.txt ;;
    esac
    render_rule ascat_somatic \
        "input[0]=fixtures/tumor.cram" \
        "input[1]=fixtures/normal.cram" \
        "input[2]=fixtures/target.bed" \
        "config.fasta=fixtures/ref.fa" \
        "config.ascat_alleles=fixtures/alleles_dir" \
        "config.ascat_loci=fixtures/loci_dir" \
        "config.sex=XX" \
        "config.ascat_loci_gc=$gc" \
        "config.ascat_loci_rt=$rt" \
        "effective_threads=4" > "$W/rule.sh"
    if run_shell "$W" STUB_LOG="$W/stub.log"; then
        fail "ascat_somatic: $mode was accepted"
    fi
    case "$mode" in
        rt_without_gc) assert_contains "config.ascat_loci_rt is set but config.ascat_loci_gc is empty" "$W/run.stderr" ;;
        missing_gc) assert_contains "ASCAT loci GC input not found" "$W/run.stderr" ;;
        missing_rt) assert_contains "ASCAT loci RT input not found" "$W/run.stderr" ;;
    esac
    if [ -s "$W/stub.log" ]; then fail "ascat_somatic: $mode invoked Rscript before failing closed"; fi
    assert_scratch_clean
done

new_work ascat_shell_thresholds
render_rule ascat_somatic \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed" \
    "config.fasta=fixtures/ref.fa" \
    "config.ascat_alleles=fixtures/alleles_dir" \
    "config.ascat_loci=fixtures/loci_dir" \
    "config.sex=XX" \
    "config.ascat_min_base_qual=30" \
    "config.ascat_min_map_qual=40" \
    "config.ascat_min_counts=5" \
    "effective_threads=4" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "ascat_somatic threshold override run failed"; }
assert_eq "$(sed -n 's/^RARG16://p' "$W/stub.log")" "30" "ascat min_base_qual override"
assert_eq "$(sed -n 's/^RARG17://p' "$W/stub.log")" "40" "ascat min_map_qual override"
assert_eq "$(sed -n 's/^RARG18://p' "$W/stub.log")" "5" "ascat minCounts override"
assert_scratch_clean

new_work ascat_shell_thresholds_empty
render_rule ascat_somatic \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/normal.cram" \
    "input[2]=fixtures/target.bed" \
    "config.fasta=fixtures/ref.fa" \
    "config.ascat_alleles=fixtures/alleles_dir" \
    "config.ascat_loci=fixtures/loci_dir" \
    "config.sex=XX" \
    "config.ascat_min_base_qual=" \
    "config.ascat_min_map_qual=" \
    "config.ascat_min_counts=" \
    "effective_threads=4" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "ascat_somatic empty thresholds run failed"; }
assert_eq "$(sed -n 's/^RARG16://p' "$W/stub.log")" "NULL" "ascat empty min_base_qual -> NULL"
assert_eq "$(sed -n 's/^RARG17://p' "$W/stub.log")" "NULL" "ascat empty min_map_qual -> NULL"
assert_eq "$(sed -n 's/^RARG18://p' "$W/stub.log")" "NULL" "ascat empty minCounts -> NULL"
assert_scratch_clean

for mode in bad_digits bad_decimal; do
    new_work "ascat_shell_thresh_${mode}"
    val=abc
    [ "$mode" = bad_decimal ] && val=35.0
    render_rule ascat_somatic \
        "input[0]=fixtures/tumor.cram" \
        "input[1]=fixtures/normal.cram" \
        "input[2]=fixtures/target.bed" \
        "config.fasta=fixtures/ref.fa" \
        "config.ascat_alleles=fixtures/alleles_dir" \
        "config.ascat_loci=fixtures/loci_dir" \
        "config.sex=XX" \
        "config.ascat_min_map_qual=$val" \
        "effective_threads=4" > "$W/rule.sh"
    if run_shell "$W" STUB_LOG="$W/stub.log"; then
        fail "ascat_somatic: invalid threshold $val was accepted"
    fi
    assert_contains "must be a non-negative integer" "$W/run.stderr"
    if [ -s "$W/stub.log" ]; then fail "ascat_somatic: invalid threshold invoked Rscript"; fi
    assert_scratch_clean
done
echo "  ASCAT WES/GC-RT/threshold fail-closed branches PASS"

if command -v Rscript >/dev/null 2>&1 \
        && Rscript -e 'invisible(1)' >/dev/null 2>&1; then
    echo "==> ASCAT R pipeline branch tests (mock ASCAT package)"
    Rscript test/ascat_mock_test.R .
else
    echo "SKIP: ascat_run.R executed branch tests (working Rscript not on PATH)"
fi

echo "  controlfreec/ascat branch tests PASS"

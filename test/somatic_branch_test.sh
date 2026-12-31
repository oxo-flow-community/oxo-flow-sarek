#!/usr/bin/env bash
# Executed shell-branch tests: Mutect2 paired/paired_alleles, MuSE call/sump
# (WES + WGS), MSIsensor-pro scan/stage/msi. Every rule shell is extracted from
# main.oxoflow, rendered with real config tokens, and run with stub tools so
# success, missing-output, tool-failure, validation, stale-cleanup and scratch
# cleanup paths are exercised without heavy conda environments.
set -euo pipefail
cd "$(dirname "$0")/.."
. test/branch_stubs.sh
init_test_env

echo "==> Mutect2 paired + paired_alleles branches"
# Upstream MUTECT2 passes --normal-sample ${meta.patient}_${meta.normal_id},
# which must match the BAM read-group SM:${meta.patient}_${meta.sample} set
# by BWA_MEM. Derive the expected SM from the rendered bwa_mem rule for the
# normal sample (control=test2, patient=test) instead of hardcoding it alone.
RG_SM=$(render_rule bwa_mem "sample=test2" "config.patient=test" \
    "config.bwa_index_dir=fixtures/bwa" "config.seq_platform=ILLUMINA" \
    "input[0]=fixtures/normal_R1.fastq.gz" "input[1]=fixtures/normal_R2.fastq.gz" \
    | grep -oE 'SM:[A-Za-z0-9_.-]+' | head -n 1 | cut -d: -f2)
assert_eq "$RG_SM" "test_test2" "bwa_mem RG SM for normal sample"
for rule in gatk_mutect2_paired gatk_mutect2_paired_alleles; do
    for mode in success missing_f1r2 tool_fail; do
        new_work "mutect2_${rule}_${mode}"
        render_rule "$rule" \
            "input[0]=fixtures/tumor.cram" \
            "input[1]=fixtures/normal.cram" \
            "input[2]=fixtures/alleles.vcf.gz" \
            "config.force_call_alleles=fixtures/alleles.vcf.gz" > "$W/rule.sh"
        T="$W/results/variant_calling/mutect2/test_vs_test2"
        mkdir -p "$T"
        if [ "$mode" != success ]; then
            for f in test_vs_test2.mutect2.vcf.gz \
                     test_vs_test2.mutect2.vcf.gz.tbi \
                     test_vs_test2.mutect2.f1r2.tar.gz \
                     test_vs_test2.mutect2.stats; do
                printf 'stale\n' > "$T/$f"
            done
        fi
        case "$mode" in
            success)
                run_shell "$W" STUB_LOG="$W/stub.log" \
                    GATK_EXPECT_NORMAL="$RG_SM" \
                    || { cat "$W/run.stderr" >&2; fail "$rule success run failed"; }
                for f in test_vs_test2.mutect2.vcf.gz \
                         test_vs_test2.mutect2.vcf.gz.tbi \
                         test_vs_test2.mutect2.f1r2.tar.gz \
                         test_vs_test2.mutect2.stats; do
                    assert_nonempty "$T/$f"
                done
                assert_not_exists "$T/test_vs_test2.mutect2.baf.tsv"
                assert_eq "$(next_arg "$W/stub.log" -normal)" "$RG_SM" "$rule: -normal must match BAM RG SM"
                case "$(next_arg "$W/stub.log" --f1r2-tar-gz)" in
                    *.mutect2.f1r2.tar.gz) ;;
                    *) fail "$rule: --f1r2-tar-gz target wrong" ;;
                esac
                if [ "$rule" = gatk_mutect2_paired_alleles ]; then
                    case "$(next_arg "$W/stub.log" --alleles)" in
                        */alleles.vcf.gz) ;;
                        *) fail "$rule: --alleles target wrong" ;;
                    esac
                fi
                assert_scratch_clean
                ;;
            missing_f1r2)
                if run_shell "$W" STUB_LOG="$W/stub.log" GATK_OMIT=f1r2; then
                    fail "$rule: missing f1r2 was masked"
                fi
                for f in test_vs_test2.mutect2.vcf.gz \
                         test_vs_test2.mutect2.vcf.gz.tbi \
                         test_vs_test2.mutect2.f1r2.tar.gz \
                         test_vs_test2.mutect2.stats; do
                    assert_not_exists "$T/$f"
                done
                assert_contains "mutect2.f1r2.tar.gz" "$W/run.stderr"
                assert_scratch_clean
                ;;
            tool_fail)
                if run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXIT=1; then
                    fail "$rule: tool failure was masked"
                fi
                for f in test_vs_test2.mutect2.vcf.gz \
                         test_vs_test2.mutect2.vcf.gz.tbi \
                         test_vs_test2.mutect2.f1r2.tar.gz \
                         test_vs_test2.mutect2.stats; do
                    assert_not_exists "$T/$f"
                done
                assert_scratch_clean
                ;;
        esac
    done
done
echo "  Mutect2 paired/paired_alleles: 6 branch cases PASS"

echo "==> MuSE call + sump branches (WES and WGS)"
for wes in true false; do
    if [ "$wes" = true ]; then
        expected_mode="-E"
        other_mode="-G"
    else
        expected_mode="-G"
        other_mode="-E"
    fi

    for mode in success tool_fail missing_output; do
        new_work "muse_call_${wes}_${mode}"
        render_rule muse_call "config.wes=$wes" \
            "input[0]=fixtures/tumor.cram" \
            "input[1]=fixtures/normal.cram" > "$W/rule.sh"
        T="$W/results/variant_calling/muse/test_vs_test2"
        mkdir -p "$T"
        if [ "$mode" != success ]; then
            printf 'stale\n' > "$T/test_vs_test2.MuSE.txt"
            printf 'stale\n' > "$T/test_vs_test2.MuSE.txt.done"
        fi
        case "$mode" in
            success)
                run_shell "$W" STUB_LOG="$W/stub.log" \
                    || { cat "$W/run.stderr" >&2; fail "muse_call wes=$wes failed"; }
                assert_nonempty "$T/test_vs_test2.MuSE.txt"
                assert_exists "$T/test_vs_test2.MuSE.txt.done"
                assert_eq "$(awk '/^ARG:call$/{getline; print; exit}' "$W/stub.log")" \
                    "ARG:$expected_mode" "muse_call wes=$wes mode"
                assert_contains "ARG:$expected_mode" "$W/stub.log"
                assert_not_contains "ARG:$other_mode" "$W/stub.log"
                if grep -q '^ARG:$' "$W/stub.log"; then
                    fail "muse_call wes=$wes passed an empty argument"
                fi
                tail_args=$(grep '^ARG:' "$W/stub.log" | tail -n 2)
                assert_eq "$tail_args" \
                    $'ARG:fixtures/tumor.cram\nARG:fixtures/normal.cram' \
                    "muse_call wes=$wes tumor/normal order"
                assert_scratch_clean
                ;;
            tool_fail)
                if run_shell "$W" STUB_LOG="$W/stub.log" MUSE_EXIT=1; then
                    fail "muse_call wes=$wes: tool failure was masked"
                fi
                assert_not_exists "$T/test_vs_test2.MuSE.txt"
                assert_not_exists "$T/test_vs_test2.MuSE.txt.done"
                assert_scratch_clean
                ;;
            missing_output)
                if run_shell "$W" STUB_LOG="$W/stub.log" MUSE_OMIT=1; then
                    fail "muse_call wes=$wes: missing output was masked"
                fi
                assert_not_exists "$T/test_vs_test2.MuSE.txt"
                assert_not_exists "$T/test_vs_test2.MuSE.txt.done"
                assert_contains "MuSE call did not produce" "$W/run.stderr"
                assert_scratch_clean
                ;;
        esac
    done

    for mode in success tool_fail missing_output bgzip_fail bgzip_omit \
                tabix_fail tabix_omit stale_index; do
        new_work "muse_sump_${wes}_${mode}"
        render_rule muse_sump "config.wes=$wes" \
            "input[0]=fixtures/muse.txt" > "$W/rule.sh"
        T="$W/results/variant_calling/muse/test_vs_test2"
        mkdir -p "$T"
        if [ "$mode" != success ]; then
            printf 'stale\n' > "$T/test_vs_test2.muse.vcf.gz"
            printf 'stale\n' > "$T/test_vs_test2.muse.vcf.gz.tbi"
        fi
        case "$mode" in
            success)
                run_shell "$W" STUB_LOG="$W/stub.log" \
                    || { cat "$W/run.stderr" >&2; fail "muse_sump wes=$wes failed"; }
                assert_nonempty "$T/test_vs_test2.muse.vcf.gz"
                assert_nonempty "$T/test_vs_test2.muse.vcf.gz.tbi"
                assert_eq "$(awk '/^ARG:sump$/{getline; print; exit}' "$W/stub.log")" \
                    "ARG:$expected_mode" "muse_sump wes=$wes mode"
                assert_contains "ARG:$expected_mode" "$W/stub.log"
                assert_not_contains "ARG:$other_mode" "$W/stub.log"
                if grep -q '^ARG:$' "$W/stub.log"; then
                    fail "muse_sump wes=$wes passed an empty argument"
                fi
                assert_eq "$(next_arg "$W/stub.log" -I)" "fixtures/muse.txt" \
                    "muse_sump -I"
                assert_eq "$(next_arg "$W/stub.log" -n)" "2" "muse_sump -n"
                case "$(next_arg "$W/stub.log" -D)" in
                    */dbsnp.vcf.gz) ;;
                    *) fail "muse_sump -D dbsnp path wrong" ;;
                esac
                assert_contains "TOOL:bgzip" "$W/stub.log"
                assert_contains "TOOL:tabix" "$W/stub.log"
                assert_scratch_clean
                ;;
            tool_fail)
                if run_shell "$W" STUB_LOG="$W/stub.log" MUSE_EXIT=1; then
                    fail "muse_sump wes=$wes: tool failure was masked"
                fi
                ;;
            missing_output)
                if run_shell "$W" STUB_LOG="$W/stub.log" MUSE_OMIT=1; then
                    fail "muse_sump wes=$wes: missing output was masked"
                fi
                assert_contains "MuSE sump did not produce" "$W/run.stderr"
                ;;
            bgzip_fail)
                if run_shell "$W" STUB_LOG="$W/stub.log" BGZIP_EXIT=3; then
                    fail "muse_sump wes=$wes: bgzip failure was masked"
                fi
                ;;
            bgzip_omit)
                if run_shell "$W" STUB_LOG="$W/stub.log" BGZIP_OMIT=1; then
                    fail "muse_sump wes=$wes: bgzip missing output was masked"
                fi
                assert_contains "bgzip did not produce" "$W/run.stderr"
                ;;
            tabix_fail)
                if run_shell "$W" STUB_LOG="$W/stub.log" TABIX_EXIT=4; then
                    fail "muse_sump wes=$wes: tabix failure was masked"
                fi
                ;;
            tabix_omit)
                if run_shell "$W" STUB_LOG="$W/stub.log" TABIX_OMIT=1; then
                    fail "muse_sump wes=$wes: tabix missing output was masked"
                fi
                assert_contains "tabix did not produce" "$W/run.stderr"
                ;;
            stale_index)
                touch -t 202001010000 "$W/fixtures/dbsnp.vcf.gz"
                touch -t 201901010000 "$W/fixtures/dbsnp.vcf.gz.tbi"
                if run_shell "$W" STUB_LOG="$W/stub.log"; then
                    fail "muse_sump wes=$wes: stale dbsnp .tbi older than VCF was touched/accepted"
                fi
                assert_contains "dbsnp index is older than its VCF" "$W/run.stderr"
                if [ -f "$W/stub.log" ] && grep -q '^TOOL:MuSE' "$W/stub.log"; then
                    fail "muse_sump wes=$wes: MuSE sump was invoked with a stale dbsnp index"
                fi
                ;;
        esac
        if [ "$mode" != success ]; then
            assert_not_exists "$T/test_vs_test2.muse.vcf.gz"
            assert_not_exists "$T/test_vs_test2.muse.vcf.gz.tbi"
            assert_scratch_clean
        fi
    done
done
echo "  MuSE call/sump (WES+WGS): 22 branch cases PASS (incl. stale dbsnp index fail-closed)"

echo "==> MSIsensor-pro scan, stage and msi branches"
for mode in success empty_input; do
    new_work "msi_stage_${mode}"
    if [ "$mode" = success ]; then input=fixtures/scan.list; else input=fixtures/empty_scan.list; fi
    render_rule msis_scan_stage "input[0]=$input" > "$W/rule.sh"
    T="$W/results/reference/msisensorpro"
    mkdir -p "$T"
    if [ "$mode" != success ]; then
        printf 'stale\n' > "$T/GRCh38.msisensor_scan.list"
        printf 'stale\n' > "$T/GRCh38.msisensor_scan.list.done"
    fi
    if [ "$mode" = success ]; then
        run_shell "$W" || { cat "$W/run.stderr" >&2; fail "msis_scan_stage failed"; }
        assert_nonempty "$T/GRCh38.msisensor_scan.list"
        assert_eq "$(cat "$T/GRCh38.msisensor_scan.list")" "scan" "staged scan content"
        assert_exists "$T/GRCh38.msisensor_scan.list.done"
    else
        if run_shell "$W"; then fail "msis_scan_stage: empty input was masked"; fi
        assert_contains "missing or empty" "$W/run.stderr"
        assert_not_exists "$T/GRCh38.msisensor_scan.list"
        assert_not_exists "$T/GRCh38.msisensor_scan.list.done"
    fi
    assert_scratch_clean
done

for mode in success tool_fail missing; do
    new_work "msi_scan_${mode}"
    render_rule msisensorpro_scan > "$W/rule.sh"
    T="$W/results/reference/msisensorpro"
    mkdir -p "$T"
    if [ "$mode" != success ]; then
        printf 'stale\n' > "$T/GRCh38.msisensor_scan.list"
        printf 'stale\n' > "$T/GRCh38.msisensor_scan.list.done"
    fi
    case "$mode" in
        success)
            run_shell "$W" STUB_LOG="$W/stub.log" \
                || { cat "$W/run.stderr" >&2; fail "msisensorpro_scan failed"; }
            assert_nonempty "$T/GRCh38.msisensor_scan.list"
            assert_exists "$T/GRCh38.msisensor_scan.list.done"
            case "$(next_arg "$W/stub.log" -o)" in
                *.msisensor_scan.list) ;;
                *) fail "msisensorpro_scan -o wrong" ;;
            esac
            case "$(next_arg "$W/stub.log" -d)" in
                */reference.fasta) ;;
                *) fail "msisensorpro_scan -d wrong" ;;
            esac
            assert_scratch_clean
            ;;
        tool_fail)
            if run_shell "$W" STUB_LOG="$W/stub.log" MSI_EXIT=1; then
                fail "msisensorpro_scan: tool failure was masked"
            fi
            ;;
        missing)
            if run_shell "$W" STUB_LOG="$W/stub.log" MSI_OMIT=scan; then
                fail "msisensorpro_scan: missing output was masked"
            fi
            assert_contains "msisensor-pro scan did not produce" "$W/run.stderr"
            ;;
    esac
    if [ "$mode" != success ]; then
        assert_not_exists "$T/GRCh38.msisensor_scan.list"
        assert_not_exists "$T/GRCh38.msisensor_scan.list.done"
        assert_scratch_clean
    fi
done

for mode in success tool_fail missing_unstable empty_scan; do
    new_work "msi_msi_${mode}"
    if [ "$mode" = empty_scan ]; then input2=fixtures/empty_scan.list; else input2=fixtures/scan.list; fi
    render_rule msisensorpro_msi "input[0]=fixtures/tumor.cram" \
        "input[1]=fixtures/normal.cram" "input[2]=$input2" > "$W/rule.sh"
    T="$W/results/variant_calling/msisensorpro/test_vs_test2"
    mkdir -p "$T"
    if [ "$mode" != success ]; then
        for f in test_vs_test2 test_vs_test2_dis test_vs_test2_all \
                 test_vs_test2_unstable; do
            printf 'stale\n' > "$T/$f"
        done
    fi
    case "$mode" in
        success)
            run_shell "$W" STUB_LOG="$W/stub.log" \
                || { cat "$W/run.stderr" >&2; fail "msisensorpro_msi failed"; }
            for f in test_vs_test2 test_vs_test2_dis test_vs_test2_all \
                     test_vs_test2_unstable; do
                assert_nonempty "$T/$f"
            done
            assert_not_exists "$T/test_vs_test2_unstable.done"
            assert_eq "$(next_arg "$W/stub.log" -n)" "fixtures/normal.cram" \
                "msisensorpro_msi -n normal"
            assert_eq "$(next_arg "$W/stub.log" -t)" "fixtures/tumor.cram" \
                "msisensorpro_msi -t tumor"
            case "$(next_arg "$W/stub.log" -d)" in
                */msi_scan.list) ;;
                *) fail "msisensorpro_msi -d scan list wrong" ;;
            esac
            case "$(next_arg "$W/stub.log" -g)" in
                */reference.fasta) ;;
                *) fail "msisensorpro_msi -g fasta wrong" ;;
            esac
            assert_eq "$(next_arg "$W/stub.log" -b)" "2" "msisensorpro_msi -b"
            assert_scratch_clean
            ;;
        tool_fail)
            if run_shell "$W" STUB_LOG="$W/stub.log" MSI_EXIT=1; then
                fail "msisensorpro_msi: tool failure was masked"
            fi
            ;;
        missing_unstable)
            if run_shell "$W" STUB_LOG="$W/stub.log" MSI_OMIT=unstable; then
                fail "msisensorpro_msi: missing _unstable was masked"
            fi
            assert_contains "msisensor-pro msi did not produce" "$W/run.stderr"
            ;;
        empty_scan)
            if run_shell "$W" STUB_LOG="$W/stub.log"; then
                fail "msisensorpro_msi: empty scan list was masked"
            fi
            assert_contains "msi-scan list is empty" "$W/run.stderr"
            ;;
    esac
    if [ "$mode" != success ]; then
        for f in test_vs_test2 test_vs_test2_dis test_vs_test2_all \
                 test_vs_test2_unstable test_vs_test2_unstable.done; do
            assert_not_exists "$T/$f"
        done
        assert_scratch_clean
    fi
done
echo "  MSIsensor-pro scan/stage/msi: 9 branch cases PASS"

echo "  somatic branch tests PASS"

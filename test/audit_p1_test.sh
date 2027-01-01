#!/usr/bin/env bash
# Executed branch + old-logic mutation tests for the 2026-12-31 P1 audit fixes
# in oxo-flow-sarek (upstream nf-core/sarek 3.12.0):
#   S-P1-1 Mutect2 paired -normal sample name == BAM RG SM (patient_control)
#   S-P1-2 CNVkit genemetrics --segment (not newer-invalid --segments)
#   S-P1-3 Control-FREEC config required reference/SNP/target keys + fail-closed
#   S-P1-4 Varlociraptor call variants --obs <preprocess BCF> (not raw VCF)
#   S-P1-5 FreeBayes paired somatic args vs single-sample (tumor-only/germline)
#   S-P1-6 TIDDIT somatic both legs --skip_assembly (upstream empty bwa index)
#   S-P1-7 snpEff env pins htslib+xz so bgzip/tabix are provided (not host stubs)
# Every assertion runs the real rendered rule shell against strict stubs that
# reject the old/wrong option or config contract; each mutation reverts the
# fix and must fail. SnpEff env static check + mutation lives in
# audit_p1_env_check.py; a real-bgzip/tabix execution branch runs when the host
# has those binaries (CI remains covered by the spec pin assertion).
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

make_varloc_stub() {
    cat > "$BIN/varlociraptor" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:varlociraptor"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${VARLOC_EXIT:-0}" = 0 ] || exit "${VARLOC_EXIT}"
sub=${1:-}; shift || true
out=""; cand=""; bams=""; ap=""; scenario=""; obs=""; mode=""; fdr=""; events=0; atomic=0
pos=(); args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    a=${args[$i]}
    case "$a" in
        --output) i=$((i + 1)); out=${args[$i]:-} ;;
        --candidates) i=$((i + 1)); cand=${args[$i]:-} ;;
        --bam|--bams) i=$((i + 1)); bams=${args[$i]:-} ;;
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
        [ -n "$bams" ] && [ -s "$bams" ] || { echo "varlociraptor P1 stub: missing/empty --bams: $bams" >&2; exit 2; }
        printf '{"stub":"alignment-properties"}\n'
        ;;
    preprocess)
        [ -n "$cand" ] && [ -s "$cand" ] || { echo "varlociraptor P1 stub: candidate VCF missing/empty: $cand" >&2; exit 2; }
        [ -n "$out" ] && [ -n "$ap" ] && [ -s "$ap" ] || { echo "varlociraptor P1 stub: preprocess missing --output/--alignment-properties" >&2; exit 2; }
        [ "$atomic" = 1 ] || { echo "varlociraptor P1 stub: --atomic-candidate-variants missing" >&2; exit 2; }
        printf 'bcf\n' > "$out"
        ;;
    call)
        [ -n "$out" ] && [ -n "$scenario" ] && [ -s "$scenario" ] || { echo "varlociraptor P1 stub: call missing --output/--scenario" >&2; exit 2; }
        alias=""; f=""
        case "$obs" in
            normal=*) alias=normal; f=${obs#normal=} ;;
            tumor=*) alias=tumor; f=${obs#tumor=} ;;
            *)
                echo "varlociraptor P1 stub: --obs must bind normal= or tumor=, got '$obs'" >&2
                exit 2 ;;
        esac
        case "$f" in
            *.preprocess.bcf) ;;
            *)
                echo "varlociraptor P1 stub: --obs $alias=<path> must reference the preprocess BCF, got '$f'" >&2
                exit 3 ;;
        esac
        [ -n "$f" ] && [ -s "$f" ] || { echo "varlociraptor P1 stub: missing/empty preprocess BCF for $alias: $f" >&2; exit 2; }
        printf 'bcf\n' > "$out"
        ;;
    filter-calls)
        [ "$mode" = local-smart ] || { echo "varlociraptor P1 stub: --mode must be local-smart, got '$mode'" >&2; exit 2; }
        [ "$events" -ge 1 ] || { echo "varlociraptor P1 stub: --events missing" >&2; exit 2; }
        [ -n "$fdr" ] || { echo "varlociraptor P1 stub: --fdr missing" >&2; exit 2; }
        found=0
        for p in "${pos[@]}"; do
            if [ -s "$p" ]; then found=1; fi
        done
        [ "$found" = 1 ] || { echo "varlociraptor P1 stub: missing input VCF for filter-calls" >&2; exit 2; }
        printf 'bcf\n'
        ;;
    *)
        echo "varlociraptor P1 stub: unexpected subcommand $sub" >&2; exit 2 ;;
esac
MOCK
    chmod +x "$BIN/varlociraptor"
}
make_varloc_stub

# ---------------------------------------------------------------------------
echo "==> P1-1 Mutect2 paired normal sample name matches BAM RG SM"
RG_SM=$(render_rule bwa_mem "sample=test2" "config.patient=test" \
    "config.bwa_index_dir=fixtures/bwa" "config.seq_platform=ILLUMINA" \
    "input[0]=fixtures/normal_R1.fastq.gz" "input[1]=fixtures/normal_R2.fastq.gz" \
    | grep -oE 'SM:[A-Za-z0-9_.-]+' | head -n 1 | cut -d: -f2)
assert_eq "$RG_SM" "test_test2" "bwa_mem normal RG SM"
for rule in gatk_mutect2_paired gatk_mutect2_paired_alleles; do
    new_work "p1_mutect2_${rule}"
    render_rule "$rule" \
        "input[0]=fixtures/tumor.cram" \
        "input[1]=fixtures/normal.cram" \
        "input[2]=fixtures/alleles.vcf.gz" \
        "config.force_call_alleles=fixtures/alleles.vcf.gz" > "$W/rule.sh"
    run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_NORMAL="$RG_SM" \
        || { cat "$W/run.stderr" >&2; fail "$rule P1-1 run failed"; }
    assert_eq "$(next_arg "$W/stub.log" -normal)" "$RG_SM" "$rule -normal == RG SM"
    assert_contains "TOOL:gatk" "$W/stub.log"
    assert_nonempty "$W/results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz"
    assert_scratch_clean
done

new_work p1_mutect2_patient_token
render_rule gatk_mutect2_paired \
    "experiment=tum1" "control=norm1" "config.patient=cohortA" \
    "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_NORMAL="cohortA_norm1" \
    || { cat "$W/run.stderr" >&2; fail "P1-1 patient token run failed"; }
assert_eq "$(next_arg "$W/stub.log" -normal)" "cohortA_norm1" "P1-1 patient_control derived from config.patient + control"
assert_scratch_clean

new_work p1_mutect2_tumor_only
render_rule gatk_mutect2_tumor_only "input[0]=fixtures/tumor.cram" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_NO_NORMAL=1 \
    || { cat "$W/run.stderr" >&2; fail "P1-1 tumor-only run failed"; }
assert_not_contains "ARG:-normal" "$W/stub.log"
assert_not_contains "ARG:--normal-sample" "$W/stub.log"
assert_scratch_clean

new_work p1_mutect2_old_normal
render_rule gatk_mutect2_paired \
    "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' -normal test_test2 ' ' -normal test2 '
if run_shell "$W" STUB_LOG="$W/stub.log" GATK_EXPECT_NORMAL="$RG_SM"; then
    fail "P1-1 mutation: old -normal test2 was accepted"
fi
assert_contains "paired normal sample mismatch" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/mutect2/test_vs_test2/test_vs_test2.mutect2.vcf.gz"
assert_scratch_clean
echo "  Mutect2 paired/alleles normal=RG SM (test_test2, cohortA_norm1), tumor-only no -normal, old -normal mutation caught"

# ---------------------------------------------------------------------------
echo "==> P1-2 CNVkit genemetrics --segment"
new_work p1_cnvkit_genemetrics
T="$W/results/variant_calling/cnvkit/test_vs_test2"
mkdir -p "$T"
printf 'cnr\n' > "$T/test_vs_test2.cnr"
printf 'cns\n' > "$T/test_vs_test2.call.cns"
render_rule cnvkit_genemetrics \
    "input[0]=results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.cnr" \
    "input[1]=results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.call.cns" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/gm.log" \
    || { cat "$W/run.stderr" >&2; fail "P1-2 cnvkit genemetrics failed"; }
assert_nonempty "$T/test_vs_test2.targetcoverage.genemetrics.tsv"
assert_contains "ARG:genemetrics" "$W/gm.log"
assert_contains "ARG:--segment" "$W/gm.log"
assert_not_contains "ARG:--segments" "$W/gm.log"
assert_eq "$(next_arg "$W/gm.log" --segment)" \
    "results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.call.cns" \
    "P1-2 --segment target"
opts=$(awk '/^ARG:-/{print}' "$W/gm.log" | tr '\n' ' ')
assert_eq "$opts" "ARG:--segment ARG:--output " "P1-2 genemetrics option set"
assert_scratch_clean

new_work p1_cnvkit_old_segments
T="$W/results/variant_calling/cnvkit/test_vs_test2"
mkdir -p "$T"
printf 'cnr\n' > "$T/test_vs_test2.cnr"
printf 'cns\n' > "$T/test_vs_test2.call.cns"
render_rule cnvkit_genemetrics \
    "input[0]=results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.cnr" \
    "input[1]=results/variant_calling/cnvkit/test_vs_test2/test_vs_test2.call.cns" > "$W/rule.sh"
mutate_replace "$W/rule.sh" ' --segment ' ' --segments '
if run_shell "$W" STUB_LOG="$W/gm.log"; then
    fail "P1-2 mutation: old --segments was accepted"
fi
assert_contains "unsupported option --segments" "$W/run.stderr"
assert_not_exists "$T/test_vs_test2.targetcoverage.genemetrics.tsv"
assert_scratch_clean
echo "  CNVkit genemetrics option set {--segment, --output}; old --segments mutation caught"

# ---------------------------------------------------------------------------
echo "==> P1-3 Control-FREEC required reference/SNP/target config keys"
for wes in true false; do
    new_work "p1_freec_${wes}"
    if [ "$wes" = true ]; then
        render_rule controlfreec_freec "config.wes=true" \
            "config.cnvkit_targets=fixtures/targets.bed" \
            "input[0]=fixtures/normal.mpileup.gz" \
            "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
        expect_cap=1
    else
        render_rule controlfreec_freec "config.wes=false" \
            "input[0]=fixtures/normal.mpileup.gz" \
            "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
        expect_cap=0
    fi
    run_shell "$W" STUB_LOG="$W/stub.log" FREEC_CONFIG_COPY="$W/config.txt" \
        FREEC_EXPECT_CAPTURE="$expect_cap" \
        || { cat "$W/run.stderr" >&2; fail "P1-3 freec wes=$wes failed"; }
    cfg="$W/config.txt"
    assert_line "[general]" "$cfg"
    assert_line "[control]" "$cfg"
    assert_line "[sample]" "$cfg"
    assert_line "[BAF]" "$cfg"
    assert_line "[target]" "$cfg"
    assert_re '^chrLenFile = .*/ref/reference\.fasta\.fai$' "$cfg"
    assert_re '^fastaFile = .*/ref/reference\.fasta$' "$cfg"
    assert_re '^SNPfile = .*/ref/dbsnp\.vcf\.gz$' "$cfg"
    if [ "$wes" = true ]; then
        assert_re '^captureRegions = .*/fixtures/targets\.bed$' "$cfg"
    else
        assert_not_contains "captureRegions =" "$cfg"
    fi
    assert_nonempty "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.info.txt"
    assert_scratch_clean
done

# mutation: drop chrLenFile (old [general] config)
new_work p1_freec_mut_chrlen
render_rule controlfreec_freec "config.wes=false" \
    "input[0]=fixtures/normal.mpileup.gz" \
    "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
mutate_replace "$W/rule.sh" 'echo "chrLenFile = $FASTA_FAI" >> config.txt' ''
if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_EXPECT_CAPTURE=0; then
    fail "P1-3 mutation: config without chrLenFile was accepted"
fi
assert_contains "config missing general:chrLenFile" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.info.txt"
assert_scratch_clean

# mutation: drop fastaFile (old [BAF] config)
new_work p1_freec_mut_fasta
render_rule controlfreec_freec "config.wes=false" \
    "input[0]=fixtures/normal.mpileup.gz" \
    "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
mutate_replace "$W/rule.sh" 'echo "fastaFile = $FASTA" >> config.txt' ''
if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_EXPECT_CAPTURE=0; then
    fail "P1-3 mutation: config without fastaFile was accepted"
fi
assert_contains "config missing BAF:fastaFile" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.info.txt"
assert_scratch_clean

# mutation: drop SNPfile (old [BAF] config)
new_work p1_freec_mut_snp
render_rule controlfreec_freec "config.wes=false" \
    "input[0]=fixtures/normal.mpileup.gz" \
    "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
mutate_replace "$W/rule.sh" 'echo "SNPfile = $DBSNP" >> config.txt' ''
if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_EXPECT_CAPTURE=0; then
    fail "P1-3 mutation: config without SNPfile was accepted"
fi
assert_contains "config missing BAF:SNPfile" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.info.txt"
assert_scratch_clean

# mutation: WES config without captureRegions (old [target]-less config)
new_work p1_freec_mut_capture
render_rule controlfreec_freec "config.wes=true" \
    "config.cnvkit_targets=fixtures/targets.bed" \
    "input[0]=fixtures/normal.mpileup.gz" \
    "input[1]=fixtures/tumor.mpileup.gz" > "$W/rule.sh"
mutate_replace "$W/rule.sh" '  echo "captureRegions = $TARGETS_SRC" >> config.txt' '  echo "" >> config.txt'
if run_shell "$W" STUB_LOG="$W/stub.log" FREEC_EXPECT_CAPTURE=1; then
    fail "P1-3 mutation: WES config without captureRegions was accepted"
fi
assert_contains "config missing target:captureRegions" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.info.txt"
assert_scratch_clean
echo "  Control-FREEC WES/WGS keys staged + validated; old config mutations (chrLenFile/fastaFile/SNPfile/captureRegions) caught"

# ---------------------------------------------------------------------------
echo "==> P1-4 Varlociraptor call variants binds preprocess BCF (germline + tumor-only)"
new_work p1_varloc_germline
printf 'vcf\n' > "$W/fixtures/hc.vcf.gz"
printf 'scenario\n' > "$W/fixtures/germline.yaml"
render_rule varlociraptor_call_germline \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/tumor.cram.crai" \
    "input[2]=fixtures/hc.vcf.gz" \
    "input[3]=fixtures/germline.yaml" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/varloc.log" \
    || { cat "$W/run.stderr" >&2; fail "P1-4 germline run failed"; }
assert_nonempty "$W/results/variant_calling/varlociraptor/test/test.haplotypecaller.germline.varlociraptor.vcf.gz"
assert_contains "ARG:normal=" "$W/varloc.log"
assert_not_contains "ARG:normal=fixtures/hc.vcf.gz" "$W/varloc.log"
python3 - "$W/varloc.log" <<'PY'
import sys
lines = open(sys.argv[1]).read().splitlines()
pre = []
obs = []
for i, line in enumerate(lines):
    if line == "TOOL:varlociraptor" and i + 1 < len(lines) and lines[i + 1] == "ARG:preprocess":
        j = i + 2
        while j < len(lines) and lines[j] != "ARG:--output":
            j += 1
        pre.append(lines[j + 1][4:])
    if line == "ARG:--obs":
        obs.append(lines[i + 1][4:])
if len(pre) != 1 or obs != ["normal=" + pre[0]]:
    raise SystemExit("germline preprocess/call mismatch: pre=%r obs=%r" % (pre, obs))
if not pre[0].endswith("test.haplotypecaller.preprocess.bcf"):
    raise SystemExit("unexpected germline preprocess path: %r" % pre[0])
print("  germline call --obs normal binds preprocess BCF:", pre[0])
PY
assert_scratch_clean

new_work p1_varloc_tumor_only
printf 'vcf\n' > "$W/fixtures/mutect2.vcf.gz"
printf 'scenario\n' > "$W/fixtures/tumor_only.yaml"
render_rule varlociraptor_call_tumor_only \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/tumor.cram.crai" \
    "input[2]=fixtures/mutect2.vcf.gz" \
    "input[3]=fixtures/tumor_only.yaml" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/varloc.log" \
    || { cat "$W/run.stderr" >&2; fail "P1-4 tumor-only run failed"; }
assert_nonempty "$W/results/variant_calling/varlociraptor/test/test.mutect2.tumor_only.varlociraptor.vcf.gz"
assert_contains "ARG:tumor=" "$W/varloc.log"
assert_not_contains "ARG:tumor=fixtures/mutect2.vcf.gz" "$W/varloc.log"
python3 - "$W/varloc.log" <<'PY'
import sys
lines = open(sys.argv[1]).read().splitlines()
pre = []
obs = []
for i, line in enumerate(lines):
    if line == "TOOL:varlociraptor" and i + 1 < len(lines) and lines[i + 1] == "ARG:preprocess":
        j = i + 2
        while j < len(lines) and lines[j] != "ARG:--output":
            j += 1
        pre.append(lines[j + 1][4:])
    if line == "ARG:--obs":
        obs.append(lines[i + 1][4:])
if len(pre) != 1 or obs != ["tumor=" + pre[0]]:
    raise SystemExit("tumor-only preprocess/call mismatch: pre=%r obs=%r" % (pre, obs))
if not pre[0].endswith("test.mutect2.preprocess.bcf"):
    raise SystemExit("unexpected tumor-only preprocess path: %r" % pre[0])
print("  tumor-only call --obs tumor binds preprocess BCF:", pre[0])
PY
assert_scratch_clean

new_work p1_varloc_mut_tumor_only
printf 'vcf\n' > "$W/fixtures/mutect2.vcf.gz"
printf 'scenario\n' > "$W/fixtures/tumor_only.yaml"
render_rule varlociraptor_call_tumor_only \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/tumor.cram.crai" \
    "input[2]=fixtures/mutect2.vcf.gz" \
    "input[3]=fixtures/tumor_only.yaml" > "$W/rule.sh"
mutate_replace "$W/rule.sh" '--obs tumor="$SCRATCH/res/test.mutect2.preprocess.bcf"' '--obs tumor=fixtures/mutect2.vcf.gz'
if run_shell "$W" STUB_LOG="$W/varloc.log"; then
    fail "P1-4 mutation: raw candidate VCF as tumor obs was accepted"
fi
assert_contains "must reference the preprocess BCF" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/varlociraptor/test/test.mutect2.tumor_only.varlociraptor.vcf.gz"
assert_scratch_clean

new_work p1_varloc_mut_germline
printf 'vcf\n' > "$W/fixtures/hc.vcf.gz"
printf 'scenario\n' > "$W/fixtures/germline.yaml"
render_rule varlociraptor_call_germline \
    "input[0]=fixtures/tumor.cram" \
    "input[1]=fixtures/tumor.cram.crai" \
    "input[2]=fixtures/hc.vcf.gz" \
    "input[3]=fixtures/germline.yaml" > "$W/rule.sh"
mutate_replace "$W/rule.sh" '--obs normal="$SCRATCH/res/test.haplotypecaller.preprocess.bcf"' '--obs normal=fixtures/hc.vcf.gz'
if run_shell "$W" STUB_LOG="$W/varloc.log"; then
    fail "P1-4 mutation: raw candidate VCF as normal obs was accepted"
fi
assert_contains "must reference the preprocess BCF" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/varlociraptor/test/test.haplotypecaller.germline.varlociraptor.vcf.gz"
assert_scratch_clean
echo "  Varlociraptor germline (normal=) + tumor-only (tumor=) bind preprocess BCF; raw-candidate mutations caught"

# ---------------------------------------------------------------------------
echo "==> P1-5 FreeBayes paired somatic args vs tumor-only (germline) args"
new_work p1_freebayes_paired
mkdir -p "$W/results/recalibrated/test" "$W/results/recalibrated/test2"
printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
printf 'cram\n' > "$W/results/recalibrated/test2/test2.recal.cram"
render_rule freebayes_somatic \
    "input[0]=results/recalibrated/test/test.recal.cram" \
    "input[1]=results/recalibrated/test2/test2.recal.cram" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/fb.log" \
    || { cat "$W/run.stderr" >&2; fail "P1-5 paired freebayes failed"; }
T="$W/results/variant_calling/freebayessomatic/test_vs_test2"
assert_nonempty "$T/test_vs_test2.vcf.gz"
assert_contains "TOOL:freebayes" "$W/fb.log"
for flag in --pooled-continuous --genotype-qualities --report-genotype-likelihood-max --allele-balance-priors-off; do
    assert_eq "$(grep -c "^ARG:${flag}$" "$W/fb.log")" "1" "P1-5 paired $flag"
done
assert_eq "$(next_arg "$W/fb.log" --min-alternate-fraction)" "0.01" "P1-5 paired --min-alternate-fraction"
assert_eq "$(next_arg "$W/fb.log" --min-repeat-entropy)" "1" "P1-5 paired --min-repeat-entropy"
assert_eq "$(next_arg "$W/fb.log" --min-alternate-count)" "2" "P1-5 paired --min-alternate-count"
assert_not_contains "ARG:--min-mapping-quality" "$W/fb.log"
nline=$(grep -n '^ARG:results/recalibrated/test2/test2.recal.cram$' "$W/fb.log" | cut -d: -f1)
tline=$(grep -n '^ARG:results/recalibrated/test/test.recal.cram$' "$W/fb.log" | cut -d: -f1)
[ -n "$nline" ] && [ -n "$tline" ] && [ "$nline" -lt "$tline" ] \
    || fail "P1-5 paired freebayes input order is not normal then tumor"
assert_scratch_clean

new_work p1_freebayes_tumor_only
mkdir -p "$W/results/recalibrated/test"
printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
render_rule freebayes_somatic_tumor_only \
    "input[0]=results/recalibrated/test/test.recal.cram" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/fb.log" \
    || { cat "$W/run.stderr" >&2; fail "P1-5 tumor-only freebayes failed"; }
assert_nonempty "$W/results/variant_calling/freebayessomatic/test/test.vcf.gz"
assert_eq "$(next_arg "$W/fb.log" --min-alternate-fraction)" "0.1" "P1-5 tumor-only --min-alternate-fraction"
assert_eq "$(next_arg "$W/fb.log" --min-mapping-quality)" "1" "P1-5 tumor-only --min-mapping-quality"
assert_not_contains "ARG:--pooled-continuous" "$W/fb.log"
assert_not_contains "ARG:--genotype-qualities" "$W/fb.log"
assert_not_contains "ARG:--report-genotype-likelihood-max" "$W/fb.log"
assert_not_contains "ARG:--allele-balance-priors-off" "$W/fb.log"
assert_not_contains "ARG:--min-repeat-entropy" "$W/fb.log"
assert_not_contains "ARG:--min-alternate-count" "$W/fb.log"
assert_scratch_clean

new_work p1_freebayes_mut_paired
mkdir -p "$W/results/recalibrated/test" "$W/results/recalibrated/test2"
printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
printf 'cram\n' > "$W/results/recalibrated/test2/test2.recal.cram"
render_rule freebayes_somatic \
    "input[0]=results/recalibrated/test/test.recal.cram" \
    "input[1]=results/recalibrated/test2/test2.recal.cram" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
old = "--pooled-continuous --genotype-qualities --report-genotype-likelihood-max --allele-balance-priors-off --min-alternate-fraction 0.01 --min-repeat-entropy 1 --min-alternate-count 2"
if old not in s:
    raise SystemExit("paired somatic args block not found")
open(p, "w").write(s.replace(old, "--min-alternate-fraction 0.1 --min-mapping-quality 1", 1))
PY
if run_shell "$W" STUB_LOG="$W/fb.log"; then
    fail "P1-5 mutation: germline args on paired freebayes were accepted"
fi
assert_contains "paired somatic args mismatch" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/freebayessomatic/test_vs_test2/test_vs_test2.vcf.gz"
assert_scratch_clean

new_work p1_freebayes_mut_tumor_only
mkdir -p "$W/results/recalibrated/test"
printf 'cram\n' > "$W/results/recalibrated/test/test.recal.cram"
render_rule freebayes_somatic_tumor_only \
    "input[0]=results/recalibrated/test/test.recal.cram" > "$W/rule.sh"
mutate_replace "$W/rule.sh" \
    '--min-alternate-fraction 0.1 --min-mapping-quality 1' \
    '--pooled-continuous --genotype-qualities --report-genotype-likelihood-max --allele-balance-priors-off --min-alternate-fraction 0.01 --min-repeat-entropy 1 --min-alternate-count 2'
if run_shell "$W" STUB_LOG="$W/fb.log"; then
    fail "P1-5 mutation: somatic args on tumor-only freebayes were accepted"
fi
assert_contains "single-sample (germline/tumor-only) args mismatch" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/freebayessomatic/test/test.vcf.gz"
assert_scratch_clean
echo "  FreeBayes paired somatic override args (normal first) vs tumor-only germline args; both mutations caught"

# ---------------------------------------------------------------------------
echo "==> P1-6 TIDDIT somatic --skip_assembly on both legs"
new_work p1_tiddit_somatic
printf 'fa\n' > "$W/fixtures/ref.fa"
render_rule tiddit_sv_somatic \
    "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/tiddit.log" TIDDIT_REQUIRE_SKIP=1 \
    || { cat "$W/run.stderr" >&2; fail "P1-6 tiddit somatic failed"; }
T="$W/results/variant_calling/tiddit/test_vs_test2"
for f in test_vs_test2.tiddit.normal.vcf test_vs_test2.tiddit.normal.ploidies.tab \
         test_vs_test2.tiddit.tumor.vcf test_vs_test2.tiddit.tumor.ploidies.tab; do
    assert_nonempty "$T/$f"
done
assert_eq "$(grep -c '^ARG:--skip_assembly$' "$W/tiddit.log")" "2" "P1-6 --skip_assembly on both legs"
assert_eq "$(grep -c '^TOOL:tiddit$' "$W/tiddit.log")" "2" "P1-6 two tiddit calls"
nline=$(grep -n '^ARG:fixtures/normal.cram$' "$W/tiddit.log" | cut -d: -f1)
tline=$(grep -n '^ARG:fixtures/tumor.cram$' "$W/tiddit.log" | cut -d: -f1)
[ -n "$nline" ] && [ -n "$tline" ] && [ "$nline" -lt "$tline" ] \
    || fail "P1-6 TIDDIT normal leg should run before tumor leg"
assert_scratch_clean

new_work p1_tiddit_mut_skip
printf 'fa\n' > "$W/fixtures/ref.fa"
render_rule tiddit_sv_somatic \
    "input[0]=fixtures/tumor.cram" "input[1]=fixtures/normal.cram" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
if s.count(" --skip_assembly") != 2:
    raise SystemExit("expected two --skip_assembly occurrences")
open(p, "w").write(s.replace(" --skip_assembly", ""))
PY
if run_shell "$W" STUB_LOG="$W/tiddit.log" TIDDIT_REQUIRE_SKIP=1; then
    fail "P1-6 mutation: somatic TIDDIT without --skip_assembly was accepted"
fi
assert_contains "--skip_assembly required" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/tiddit/test_vs_test2/test_vs_test2.tiddit.normal.vcf"
assert_scratch_clean
echo "  TIDDIT somatic both legs --skip_assembly (normal then tumor); old omission mutation caught"

# ---------------------------------------------------------------------------
echo "==> P1-7 snpEff env provides htslib (bgzip/tabix) + xz"
python3 test/audit_p1_env_check.py

mutate_snpeff_env() {
    local label=$1 old=$2
    local root="$TMP/envroot-$label"
    mkdir -p "$root/envs" "$root/test"
    cp envs/snpeff.yaml "$root/envs/snpeff.yaml"
    cp main.oxoflow "$root/main.oxoflow"
    cp test/env_metadata.json "$root/test/env_metadata.json"
    python3 - "$root/envs/snpeff.yaml" "$old" <<'PY'
import sys
p, old = sys.argv[1], sys.argv[2]
s = open(p, encoding="utf-8").read()
if old not in s:
    raise SystemExit("snpEff env mutation pattern not found: %r" % old)
open(p, "w", encoding="utf-8").write(s.replace(old + "\n", "", 1))
PY
    if SAREK_ROOT="$root" python3 test/audit_p1_env_check.py > "$root/check.out" 2>&1; then
        fail "P1-7 mutation ($label): env spec without $old passed the static check"
    fi
    assert_contains "envs/snpeff.yaml must pin" "$root/check.out"
    echo "  mutation $label caught: $(grep -m1 'FAIL(audit_p1_env_check):' "$root/check.out")"
}
mutate_snpeff_env snpeff_no_htslib "  - bioconda::htslib=1.24=ha79157c_0"
mutate_snpeff_env snpeff_no_xz "  - conda-forge::xz=5.8.5=h82af818_0"

# Mutation: drop upstream's -nodownload/-canon/-v args from the snpEff rules.
root="$TMP/envroot-snpeff_args"
mkdir -p "$root/envs" "$root/test"
cp envs/snpeff.yaml "$root/envs/snpeff.yaml"
cp test/env_metadata.json "$root/test/env_metadata.json"
python3 - "$root/main.oxoflow" <<'PY'
import sys
p = sys.argv[1]
s = open("main.oxoflow", encoding="utf-8").read()
old = "{config.snpeff_db} -nodownload -canon -v -csvStats"
if s.count(old) != 10:
    raise SystemExit("expected 10 snpEff arg sites, found %d" % s.count(old))
open(p, "w", encoding="utf-8").write(
    s.replace(old, "{config.snpeff_db} -csvStats"))
PY
if SAREK_ROOT="$root" python3 test/audit_p1_env_check.py > "$root/check.out" 2>&1; then
    fail "P1-7 mutation (snpeff_args): rules without -nodownload -canon -v passed"
fi
assert_contains "must pass upstream snpEff args" "$root/check.out"
echo "  mutation snpeff_args caught: $(grep -m1 'FAIL(audit_p1_env_check):' "$root/check.out")"

# Real-tool branch: run one snpEff rule with real bgzip/tabix (no stub bgzip/
# tabix on PATH), using only a snpEff stub for annotation output. This proves
# the rule's compression/indexing commands work with actual htslib binaries.
# This branch is host-dependent (it runs only where bgzip and tabix are on
# PATH), so it deliberately does not append to SAREK_EXECUTED_MANIFEST: the
# committed manifest evidence must be reproducible on CI and developer hosts
# without htslib. snpeff_snpeff's deterministic manifest runs come from
# branch_coverage_phase1_test.py.
if command -v bgzip >/dev/null 2>&1 && command -v tabix >/dev/null 2>&1; then
    new_work p1_snpeff_real_htslib
    cat > "$W/fixtures/snpeff_input.vcf" <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=8>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	SAMPLE
chr1	2	.	C	T	50	PASS	DP=10	GT	0/1
VCF
    render_rule snpeff_snpeff "config.snpeff_db=GRCh38.99" \
        "input[0]=fixtures/snpeff_input.vcf" > "$W/rule.sh"
    realbin="$TMP/realbin-snpeff"
    mkdir -p "$realbin"
    pybin=$(command -v python3)
    stubabs="$PWD/test/branch_coverage_phase1_stub.py"
    cat > "$realbin/snpEff" <<REALWRAP
#!/bin/sh
exec "$pybin" "$stubabs" snpEff "\$@"
REALWRAP
    chmod +x "$realbin/snpEff"
    bgbin=$(dirname "$(command -v bgzip)")
    tabbin=$(dirname "$(command -v tabix)")
    ( cd "$W" && env PATH="$realbin:$bgbin:$tabbin:/usr/bin:/bin:/usr/sbin:/sbin" \
        TMPDIR="$SCRATCHROOT" STUB_LOG="$W/snpeff.log" bash rule.sh ) \
        > "$W/run.stdout" 2> "$W/run.stderr" \
        || { cat "$W/run.stderr" >&2; fail "P1-7 real bgzip/tabix snpEff shell failed"; }
    T="$W/results/annotation/haplotypecaller/test"
    assert_nonempty "$T/test.haplotypecaller.filtered_snpEff.ann.vcf.gz"
    assert_nonempty "$T/test.haplotypecaller.filtered_snpEff.ann.vcf.gz.tbi"
    assert_nonempty "$W/results/reports/snpeff/haplotypecaller/test/test.haplotypecaller.filtered_snpEff.csv"
    gzip -t "$T/test.haplotypecaller.filtered_snpEff.ann.vcf.gz" \
        || fail "P1-7 real bgzip output is not valid gzip"
    assert_contains "CALL	snpEff" "$W/snpeff.log"
    assert_contains '"argv": ["-Xmx819m"' "$W/snpeff.log"
    assert_contains '"-nodownload", "-canon", "-v"' "$W/snpeff.log"
    assert_scratch_clean
    echo "  real htslib bgzip/tabix execution PASS (gzip -t + .tbi emitted; optional host branch not counted in canonical manifest)"
else
    echo "  (real bgzip/tabix not on PATH; static env spec pin check stands)"
fi

echo "audit P1 executed branch + mutation tests PASS"

#!/usr/bin/env bash
# Offline staging regression tests for main.oxoflow:
#   - static checks (fastqc --outdir, no repo-root mv source)
#   - mock-tool smoke runs of rendered fastqc and fastp rule shells
set -euo pipefail
cd "$(dirname "$0")/.."

echo "==> staging static checks"
python3 test/staging_check.py

extract_rule_shell() {
    local rule=$1
    awk -v rule="$rule" '
        $0 == "name = \"" rule "\"" { found=1 }
        found && $0 == "shell = \"\"\"" { inshell=1; next }
        inshell && $0 == "\"\"\"" { exit }
        inshell { print }
    ' main.oxoflow
}

record_executed() {
    [ -n "${SAREK_EXECUTED_MANIFEST:-}" ] || return 0
    printf '%s\t%s\n' "$1" "${SAREK_EXECUTED_MODULE:-staging_test.sh}" >> "$SAREK_EXECUTED_MANIFEST"
}

TMP=$(mktemp -d "${TMPDIR:-/tmp}/sarek-staging-test.XXXXXX")
cleanup() { rm -rf "$TMP"; }
trap cleanup EXIT
mkdir -p "$TMP/bin" "$TMP/scratchroot"

# Mock FastQC 0.13 semantics: default output goes next to the input file;
# --outdir must be honored (and the directory must already exist).
cat > "$TMP/bin/fastqc" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
outdir=""
files=""
while [ "$#" -gt 0 ]; do
    case "$1" in
        --outdir) outdir="$2"; shift 2 ;;
        --threads|--memory) shift 2 ;;
        --quiet) shift ;;
        -*) shift ;;
        *) files="$files $1"; shift ;;
    esac
done
for f in $files; do
    base=$(basename "$f" .fastq.gz)
    if [ -n "$outdir" ]; then dest="$outdir"; else dest=$(dirname "$f"); fi
    printf 'mock html\n' > "$dest/${base}_fastqc.html"
    printf 'mock zip\n' > "$dest/${base}_fastqc.zip"
done
MOCK
chmod +x "$TMP/bin/fastqc"

W="$TMP/fastqc"
mkdir -p "$W/raw"
printf '@r1\nACGT\n+\nIIII\n' | gzip -c > "$W/raw/test_R1.fastq.gz"
printf '@r1\nTGCA\n+\nIIII\n' | gzip -c > "$W/raw/test_R2.fastq.gz"
extract_rule_shell fastqc | sed \
    -e 's/{sample}/test/g' \
    -e 's/{config.lane}/L1/g' \
    -e 's/{config.out_dir}/results/g' > "$W/rule.sh"
( cd "$W" && TMPDIR="$TMP/scratchroot" PATH="$TMP/bin:$PATH" bash rule.sh )
record_executed fastqc
for f in test-L1_1_fastqc.html test-L1_1_fastqc.zip \
         test-L1_2_fastqc.html test-L1_2_fastqc.zip; do
    [ -s "$W/results/reports/fastqc/test-L1/$f" ] \
        || { echo "FAIL: fastqc mock did not produce declared $f"; exit 1; }
done
if ls "$W"/test-L1_*_fastqc.* >/dev/null 2>&1; then
    echo "FAIL: fastqc mock left outputs in repo root"; exit 1
fi
if [ -n "$(ls -A "$TMP/scratchroot")" ]; then
    echo "FAIL: fastqc scratch was not cleaned up"; exit 1
fi
echo "  fastqc mock smoke PASS (declared outputs in results, scratch cleaned)"

cat > "$TMP/bin/fastp" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
out1=""; out2=""; json=""; html=""
while [ "$#" -gt 0 ]; do
    case "$1" in
        --out1) out1="$2"; shift 2 ;;
        --out2) out2="$2"; shift 2 ;;
        --json) json="$2"; shift 2 ;;
        --html) html="$2"; shift 2 ;;
        --in1|--in2|--thread|--split_by_lines|--length_required) shift 2 ;;
        --detect_adapter_for_pe|--disable_adapter_trimming) shift ;;
        *) shift ;;
    esac
done
for o in "$out1" "$out2"; do
    d=$(dirname "$o")
    printf 'mock fastq\n' | gzip -c > "$d/0001.$(basename "$o")"
done
printf '{"mock": true}\n' > "$json"
printf '<html>mock</html>\n' > "$html"
printf 'fastp mock log\n' >&2
MOCK
chmod +x "$TMP/bin/fastp"

W="$TMP/fastp"
mkdir -p "$W/raw"
cp "$TMP/fastqc/raw/test_R1.fastq.gz" "$W/raw/test_R1.fastq.gz"
cp "$TMP/fastqc/raw/test_R2.fastq.gz" "$W/raw/test_R2.fastq.gz"
extract_rule_shell fastp | sed \
    -e 's/{sample}/test/g' \
    -e 's/{config.lane}/L1/g' \
    -e 's/{config.out_dir}/results/g' \
    -e 's/{config.trim_fastq}/false/g' \
    -e 's/{config.split_fastq}/50000000/g' \
    -e 's/{config.length_required}/15/g' > "$W/rule.sh"
( cd "$W" && TMPDIR="$TMP/scratchroot" PATH="$TMP/bin:$PATH" bash rule.sh )
record_executed fastp
for f in 0001.test-L1_R1.fastp.fastq.gz 0001.test-L1_R2.fastp.fastq.gz; do
    [ -s "$W/results/preprocessing/fastp/test/$f" ] \
        || { echo "FAIL: fastp mock did not produce declared $f"; exit 1; }
done
for f in test-L1.fastp.json test-L1.fastp.html test-L1.fastp.log; do
    [ -s "$W/results/reports/fastp/test/$f" ] \
        || { echo "FAIL: fastp mock did not produce declared $f"; exit 1; }
done
if ls "$W"/*.fastp.* >/dev/null 2>&1; then
    echo "FAIL: fastp mock left outputs in repo root"; exit 1
fi
if [ -n "$(ls -A "$TMP/scratchroot")" ]; then
    echo "FAIL: fastp scratch was not cleaned up"; exit 1
fi
echo "  fastp mock smoke PASS (declared outputs in results, scratch cleaned)"

# Mock ASCAT 3.2.0 path semantics: img.prefix/sample names must be relative
# (absolute prefix -> file.path('.', ...) builds './/tmp/...' and fails) and
# plot side files are written in the process cwd (the rule must cd into scratch).
cat > "$TMP/bin/Rscript" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
script=$1
prefix=$2
[ -e "$script" ] || { echo "missing ASCAT script: $script" >&2; exit 1; }
case "$prefix" in
    /*|*/*) echo "FAIL: ASCAT prefix must be a relative basename, got $prefix" >&2; exit 1 ;;
esac
printf 'png\n' > "./${prefix}.before_correction.${prefix}.tumour.tumour.png"
printf 'png\n' > "./${prefix}.tumour.ASPCF.png"
for suffix in segments.txt cnvs.txt purityploidy.txt metrics.txt; do
    printf 'ascat mock\n' > "${prefix}.${suffix}"
done
MOCK
chmod +x "$TMP/bin/Rscript"

W="$TMP/ascat"
mkdir -p "$W/raw" "$W/assets" "$W/results/recalibrated/test" "$W/results/recalibrated/test2"
cp assets/ascat_run.R "$W/assets/ascat_run.R"
touch "$W/fasta.fa" "$W/alleles" "$W/loci" "$W/target.bed"
touch "$W/results/recalibrated/test/test.recal.cram" \
      "$W/results/recalibrated/test2/test2.recal.cram"
extract_rule_shell ascat_somatic | sed \
    -e 's|{input\[0\]}|results/recalibrated/test/test.recal.cram|g' \
    -e 's|{input\[1\]}|results/recalibrated/test2/test2.recal.cram|g' \
    -e 's|{input\[2\]}|target.bed|g' \
    -e 's|{config.fasta}|fasta.fa|g' \
    -e 's|{config.ascat_alleles}|alleles|g' \
    -e 's|{config.ascat_loci}|loci|g' \
    -e 's|{config.sex}|XX|g' \
    -e 's|{config.wes}|false|g' \
    -e 's|{config.ascat_purity}||g' \
    -e 's|{config.ascat_ploidy}||g' \
    -e 's|{config.ascat_penalty}|70|g' \
    -e 's|{config.ascat_genome}|hg38|g' \
    -e 's|{config.ascat_min_base_qual}|20|g' \
    -e 's|{config.ascat_min_map_qual}|35|g' \
    -e 's|{config.ascat_min_counts}|10|g' \
    -e 's|{config.ascat_loci_gc}||g' \
    -e 's|{config.ascat_loci_rt}||g' \
    -e 's|{config.out_dir}|results|g' \
    -e 's|{effective_threads}|2|g' \
    -e 's|{experiment}|test|g' \
    -e 's|{control}|test2|g' > "$W/rule.sh"
( cd "$W" && TMPDIR="$TMP/scratchroot" PATH="$TMP/bin:$PATH" bash rule.sh )
record_executed ascat_somatic
for f in segments.txt cnvs.txt purityploidy.txt metrics.txt; do
    [ -s "$W/results/variant_calling/ascat/test_vs_test2/test_vs_test2.$f" ] \
        || { echo "FAIL: ascat mock did not produce declared test_vs_test2.$f"; exit 1; }
done
if ls "$W"/*.png "$W"/test_vs_test2.* >/dev/null 2>&1; then
    echo "FAIL: ascat mock left undeclared files in repo root"; exit 1
fi
if [ -n "$(ls -A "$TMP/scratchroot")" ]; then
    echo "FAIL: ascat scratch was not cleaned up (plots must stay in scratch)"; exit 1
fi
echo "  ascat mock smoke PASS (relative prefix + cd scratch, declared outputs, scratch cleaned)"

# Mock assess_significance.R semantics: output is ${args[4]}.p.value.txt (next
# to the absolute CNVs input path), not in the shell cwd.
cat > "$TMP/bin/assess_significance.R" <<'MOCK'
# mock assess_significance.R
MOCK
chmod +x "$TMP/bin/assess_significance.R"
cat > "$TMP/bin/R" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
cat >/dev/null || true
in0=""
seen_args=0
for a in "$@"; do
    if [ "$seen_args" -eq 1 ]; then
        if [ -z "$in0" ]; then in0=$a; break; fi
    fi
    [ "$a" = "--args" ] && seen_args=1
done
[ -n "$in0" ] || { echo "mock R: missing --args IN0" >&2; exit 1; }
printf 'pvalue\n' > "${in0}.p.value.txt"
MOCK
chmod +x "$TMP/bin/R"

W="$TMP/assess"
mkdir -p "$W/results/variant_calling/controlfreec/test_vs_test2"
printf 'chr1\t1\t100\t2\t+\n' > "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.CNVs"
printf 'Chromosome\tStart\tRatio\nchr1\t1\t1.0\n' > "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.ratio.txt"
extract_rule_shell controlfreec_assesssignificance | sed \
    -e 's|{input\[0\]}|results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.CNVs|g' \
    -e 's|{input\[1\]}|results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.ratio.txt|g' \
    -e 's|{config.out_dir}|results|g' \
    -e 's|{experiment}|test|g' \
    -e 's|{control}|test2|g' > "$W/rule.sh"
( cd "$W" && TMPDIR="$TMP/scratchroot" PATH="$TMP/bin:$PATH" bash rule.sh )
record_executed controlfreec_assesssignificance
[ -s "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.p.value.txt" ] \
    || { echo "FAIL: assess_significance mock did not produce declared p.value.txt"; exit 1; }
if [ -e "$W/results/variant_calling/controlfreec/test_vs_test2/test_vs_test2.CNVs.p.value.txt" ]; then
    echo "FAIL: assess_significance left undeclared input-side p.value file"; exit 1
fi
if [ -n "$(ls -A "$TMP/scratchroot")" ]; then
    echo "FAIL: assess_significance scratch was not cleaned up"; exit 1
fi
echo "  assess_significance mock smoke PASS (real script output path moved to declared result)"

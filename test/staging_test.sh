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
    -e 's/{config.split_fastq}/50000000/g' \
    -e 's/{config.length_required}/15/g' > "$W/rule.sh"
( cd "$W" && TMPDIR="$TMP/scratchroot" PATH="$TMP/bin:$PATH" bash rule.sh )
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

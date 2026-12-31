#!/usr/bin/env bash
# Deterministic stub tools for the G1 audit branch tests. Sourced after
# test/branch_stubs.sh and init_test_env, so $BIN already holds the shared
# stubs; this file adds/replaces the tools needed by the audit branch tests.
make_audit_stubs() {
    cat > "$BIN/mosdepth" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:mosdepth"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${MOSDEPTH_EXIT:-0}" = 0 ] || exit "${MOSDEPTH_EXIT}"
split=0; pos=()
args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    a=${args[$i]}
    case "$a" in
        --threads|--fasta|--by) i=$((i + 2)); continue ;;
        -n|--fast-mode) split=1; i=$((i + 1)); continue ;;
        -*) i=$((i + 1)); continue ;;
        *) pos+=("$a"); i=$((i + 1)) ;;
    esac
done
[ "${#pos[@]}" -ge 2 ] || exit 2
prefix=${pos[0]}; bam=${pos[1]}
[ -s "$bam" ] || { echo "mosdepth stub: missing BAM $bam" >&2; exit 2; }
omit=${MOSDEPTH_OMIT:-}
[ "$omit" = summary ] || printf 'summary\n' > "${prefix}.mosdepth.summary.txt"
[ "$omit" = global ] || printf 'global\n' > "${prefix}.mosdepth.global.dist.txt"
if [ "$split" = 1 ]; then
    [ "$omit" = regions ] || { printf 'regions\n' | gzip -c > "${prefix}.regions.bed.gz"; printf 'regions-csi\n' > "${prefix}.regions.bed.gz.csi"; }
else
    [ "$omit" = per-base ] || { printf 'per-base\n' | gzip -c > "${prefix}.per-base.bed.gz"; printf 'per-base-csi\n' > "${prefix}.per-base.bed.gz.csi"; }
fi
MOCK
    chmod +x "$BIN/mosdepth"

    cat > "$BIN/samtools" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:samtools"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${SAMTOOLS_EXIT:-0}" = 0 ] || exit "${SAMTOOLS_EXIT}"
sub=${1:-}; shift || true
omit=${SAMTOOLS_OMIT:-}
out=""; fmt=""; is_cram=0; prev=""; pos=()
args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    a=${args[$i]}
    case "$a" in
        -o|--output|-O|--output-fmt) i=$((i + 1)); [ "$i" -lt "${#args[@]}" ] || exit 2; v=${args[$i]}; [ "$a" = "-o" ] || [ "$a" = "--output" ] && out=$v; [ "$a" = "-O" ] || [ "$a" = "--output-fmt" ] && fmt=$v; i=$((i + 1)); ;;
        -C)
            if [ "$sub" = merge ]; then
                echo "samtools merge stub: invalid option -- 'C'" >&2
                exit 2
            fi
            is_cram=1; i=$((i + 1)) ;;
        --write-index|-T|--reference|--fai-reference|-@|--threads|-m|-t|-b|-n) i=$((i + 1)); [ "$i" -lt "${#args[@]}" ] || true; i=$((i + 1)) ;;
        --reference=*|--fai-reference=*|--output=*|--output-fmt=*) i=$((i + 1)) ;;
        -*)
            if [ "$sub" = merge ]; then
                echo "samtools merge stub: invalid option $a" >&2
                exit 2
            fi
            i=$((i + 1)) ;;
        *) pos+=("$a"); i=$((i + 1)) ;;
    esac
done
case "$sub" in
    merge)
        if [ -z "$out" ] && [ "${#pos[@]}" -gt 0 ]; then
            out=${pos[0]}
            pos=("${pos[@]:1}")
        fi
        [ -n "$out" ] || exit 2
        for f in "${pos[@]}"; do [ -s "$f" ] || { echo "samtools merge stub: missing input $f" >&2; exit 2; }; done
        if [ "$omit" != merge ] && [ "$omit" != output ]; then
            if [ "$is_cram" = 1 ] || [[ "$fmt" == cram* ]]; then printf 'CRAM\n' > "$out"; else printf 'BAM\n' > "$out"; fi
        fi
        ;;
    index)
        [ "${#pos[@]}" -ge 1 ] || exit 2
        target=${pos[0]}
        [ -s "$target" ] || { echo "samtools index stub: missing input $target" >&2; exit 2; }
        if [ "$omit" != index ] && [ "$omit" != output ]; then
            case "$target" in
                *.cram) printf 'crai\n' > "${target}.crai" ;;
                *.bam) printf 'bai\n' > "${target}.bai" ;;
                *) exit 2 ;;
            esac
        fi
        ;;
    view)
        [ -n "$out" ] || exit 2
        [ "$omit" = view ] || [ "$omit" = output ] || printf 'BAM\n' > "$out"
        ;;
    mpileup)
        [ -n "$out" ] || exit 2
        [ "$omit" = mpileup ] || [ "$omit" = output ] || printf 'mpileup\n' > "$out"
        ;;
    sort)
        [ -n "$out" ] || exit 2
        [ "$omit" = output ] || printf 'BAM\n' > "$out"
        ;;
    *)
        echo "samtools stub: unsupported subcommand $sub" >&2; exit 2 ;;
esac
MOCK
    chmod +x "$BIN/samtools"

    cat > "$BIN/cnvkit.py" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:cnvkit.py"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${CNVKIT_EXIT:-0}" = 0 ] || exit "${CNVKIT_EXIT}"
sub=${1:-}; shift || true
omit=${CNVKIT_OMIT:-}
if [ "$sub" = batch ]; then
    tumor=""; outref=""; method=""; targets=""; fasta=""; args=("$@"); i=0
    while [ "$i" -lt "${#args[@]}" ]; do
        a=${args[$i]}
        case "$a" in
            --normal|--processes)
                i=$((i + 2)) ;;
            --fasta)
                i=$((i + 1)); fasta=${args[$i]}; i=$((i + 1)) ;;
            --method)
                i=$((i + 1)); method=${args[$i]}; i=$((i + 1)) ;;
            --targets|-t)
                i=$((i + 1)); targets=${args[$i]}; i=$((i + 1)) ;;
            --output-reference)
                i=$((i + 1)); outref=${args[$i]}; i=$((i + 1)) ;;
            --diagram|--scatter) i=$((i + 1)) ;;
            -*) echo "cnvkit stub: unsupported batch option $a" >&2; exit 2 ;;
            *) [ -z "$tumor" ] && tumor=$a; i=$((i + 1)) ;;
        esac
    done
    [ -n "$tumor" ] || exit 2
    case "$method" in
        wgs|hybrid) ;;
        *) echo "cnvkit stub: missing/invalid --method: $method" >&2; exit 2 ;;
    esac
    if [ "$method" = hybrid ] && [ -z "$targets" ]; then
        echo "For the 'hybrid' sequencing method, option -t/--targets (at least) must be given to build a new reference if -r/--reference is not used." >&2
        exit 2
    fi
    if [ -n "$targets" ] && [ ! -s "$targets" ]; then
        echo "cnvkit stub: targets file missing or empty: $targets" >&2
        exit 2
    fi
    stem=$(basename "$tumor" .bam)
    ref=$(basename "${outref:-reference.cnn}" .cnn)
    if [ -n "$targets" ]; then
        bedstem=$(basename "$targets"); bedstem=${bedstem%.bed}
    else
        bedstem=$(basename "${fasta:-reference.fasta}"); bedstem=${bedstem%.*}; bedstem=${bedstem%.*}
    fi
    write() { [ "$omit" = "$1" ] || printf '%s\n' "$2" > "$3"; }
    [ "$omit" = reference ] || printf 'reference\n' > "${outref:-reference.cnn}"
    write cnr 'cnr' "${stem}.cnr"
    write cns 'cns' "${stem}.cns"
    write callcns 'call.cns' "${stem}.call.cns"
    write targetcov 'coverage' "${stem}.targetcoverage.cnn"
    write antitargetcov 'coverage' "${stem}.antitargetcoverage.cnn"
    write targetbed 'target-bed' "${bedstem}.target.bed"
    if [ "$method" = hybrid ]; then
        write antitargetbed 'antitarget-bed' "${bedstem}.antitarget.bed"
    else
        # Real cnvkit.py batch --method wgs writes a 0-byte antitarget BED from
        # GA([]): WGS has no antitarget regions.
        [ "$omit" = antitargetbed ] || : > "${bedstem}.antitarget.bed"
    fi
    [ "$omit" = diagrams ] || { printf 'pdf\n' > "${stem}-diagram.pdf"; printf 'png\n' > "${stem}-scatter.png"; }
elif [ "$sub" = genemetrics ]; then
    out=""; seg=""; cnr=""; args=("$@"); i=0
    while [ "$i" -lt "${#args[@]}" ]; do
        a=${args[$i]}
        case "$a" in
            --segment)
                i=$((i + 1)); [ "$i" -lt "${#args[@]}" ] || { echo "cnvkit genemetrics stub: dangling --segment" >&2; exit 2; }
                seg=${args[$i]} ;;
            --segment=*) seg=${a#*=} ;;
            --output)
                i=$((i + 1)); [ "$i" -lt "${#args[@]}" ] || { echo "cnvkit genemetrics stub: dangling --output" >&2; exit 2; }
                out=${args[$i]} ;;
            --output=*) out=${a#*=} ;;
            -*)
                echo "cnvkit genemetrics stub: unsupported option $a (cnvkit uses --segment, not --segments)" >&2
                exit 2 ;;
            *)
                if [ -z "$cnr" ]; then
                    cnr=$a
                else
                    echo "cnvkit genemetrics stub: unexpected positional argument $a" >&2; exit 2
                fi ;;
        esac
        i=$((i + 1))
    done
    [ -n "$cnr" ] && [ -s "$cnr" ] || { echo "cnvkit genemetrics stub: missing/empty input cnr: $cnr" >&2; exit 2; }
    [ -n "$seg" ] && [ -s "$seg" ] || { echo "cnvkit genemetrics stub: missing/empty --segment file: $seg" >&2; exit 2; }
    [ -n "$out" ] || { echo "cnvkit genemetrics stub: --output missing" >&2; exit 2; }
    [ "$omit" = genemetrics ] || printf 'gene\tlog2\tcoverage\n' > "$out"
else
    echo "cnvkit stub: unsupported subcommand $sub" >&2; exit 2
fi
MOCK
    chmod +x "$BIN/cnvkit.py"

    cat > "$BIN/tiddit" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:tiddit"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${TIDDIT_EXIT:-0}" = 0 ] || exit "${TIDDIT_EXIT}"
out=""; bam=""; ref=""; skip_assembly=0; have_sv=0; threads=""
args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    a=${args[$i]}
    case "$a" in
        --sv) have_sv=1; i=$((i + 1)) ;;
        --skip_assembly) skip_assembly=1; i=$((i + 1)) ;;
        --threads)
            i=$((i + 1)); [ "$i" -lt "${#args[@]}" ] || { echo "tiddit stub: dangling --threads" >&2; exit 2; }
            threads=${args[$i]}; i=$((i + 1)) ;;
        --bam)
            i=$((i + 1)); [ "$i" -lt "${#args[@]}" ] || { echo "tiddit stub: dangling --bam" >&2; exit 2; }
            bam=${args[$i]}; i=$((i + 1)) ;;
        --ref)
            i=$((i + 1)); [ "$i" -lt "${#args[@]}" ] || { echo "tiddit stub: dangling --ref" >&2; exit 2; }
            ref=${args[$i]}; i=$((i + 1)) ;;
        -o|--output)
            i=$((i + 1)); [ "$i" -lt "${#args[@]}" ] || { echo "tiddit stub: dangling -o" >&2; exit 2; }
            out=${args[$i]}; i=$((i + 1)) ;;
        -*)
            echo "tiddit stub: unsupported option $a" >&2; exit 2 ;;
        *)
            echo "tiddit stub: unexpected positional argument $a" >&2; exit 2 ;;
    esac
done
[ "$have_sv" = 1 ] || { echo "tiddit stub: --sv missing" >&2; exit 2; }
[ -n "$threads" ] || { echo "tiddit stub: --threads missing" >&2; exit 2; }
[ -n "$bam" ] && [ -f "$bam" ] || { echo "tiddit stub: missing --bam input: $bam" >&2; exit 2; }
[ -n "$ref" ] && [ -f "$ref" ] || { echo "tiddit stub: missing --ref reference: $ref" >&2; exit 2; }
[ -n "$out" ] || { echo "tiddit stub: -o prefix missing" >&2; exit 2; }
if [ "${TIDDIT_REQUIRE_SKIP:-0}" = 1 ] && [ "$skip_assembly" != 1 ]; then
    echo "tiddit stub: --skip_assembly required (upstream passes an empty bwa index for this path)" >&2
    exit 3
fi
[ "${TIDDIT_OMIT:-}" = vcf ] || printf 'vcf\n' > "${out}.vcf"
[ "${TIDDIT_OMIT:-}" = ploidies ] || printf 'ploidy\n' > "${out}.ploidies.tab"
MOCK
    chmod +x "$BIN/tiddit"

    cat > "$BIN/svdb" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:svdb"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${SVDB_EXIT:-0}" = 0 ] || exit "${SVDB_EXIT}"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
MOCK
    chmod +x "$BIN/svdb"

    cat > "$BIN/bcftools" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:bcftools"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${BCFTOOLS_EXIT:-0}" = 0 ] || exit "${BCFTOOLS_EXIT}"
out=""; want_tbi=0; args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    case "${args[$i]}" in
        -o|--output) i=$((i + 1)); out=${args[$i]} ;;
        --write-index=tbi) want_tbi=1 ;;
    esac
    i=$((i + 1))
done
[ -n "$out" ] || exit 2
cat >/dev/null
[ "${BCFTOOLS_OMIT:-}" = output ] || { printf 'merged-vcf\n' | gzip -c > "$out"; [ "$want_tbi" = 1 ] && printf 'tbi\n' > "${out}.tbi"; }
exit 0
MOCK
    chmod +x "$BIN/bcftools"

    cat > "$BIN/configureStrelkaGermlineWorkflow.py" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:configureStrelkaGermlineWorkflow.py"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${STRELKA_EXIT:-0}" = 0 ] || exit "${STRELKA_EXIT}"
run=""; args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    if [ "${args[$i]}" = "--runDir" ]; then i=$((i + 1)); run=${args[$i]}; fi
    i=$((i + 1))
done
[ -n "$run" ] || exit 2
mkdir -p "$run/results/variants"
printf 'isEmail = isLocalSmtp()\n' > "$run/runWorkflow.py"
[ "${STRELKA_OMIT:-}" = genome ] || {
    printf 'genome\n' | gzip -c > "$run/results/variants/genome.S1.vcf.gz"
    printf 'tbi\n' > "$run/results/variants/genome.S1.vcf.gz.tbi"
}
[ "${STRELKA_OMIT:-}" = variants ] || {
    printf 'variants\n' | gzip -c > "$run/results/variants/variants.vcf.gz"
    printf 'tbi\n' > "$run/results/variants/variants.vcf.gz.tbi"
}
MOCK
    chmod +x "$BIN/configureStrelkaGermlineWorkflow.py"

    cat > "$BIN/configureStrelkaSomaticWorkflow.py" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:configureStrelkaSomaticWorkflow.py"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${STRELKA_EXIT:-0}" = 0 ] || exit "${STRELKA_EXIT}"
run=""; args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    if [ "${args[$i]}" = "--runDir" ]; then i=$((i + 1)); run=${args[$i]}; fi
    i=$((i + 1))
done
[ -n "$run" ] || exit 2
mkdir -p "$run/results/variants"
printf 'isEmail = isLocalSmtp()\n' > "$run/runWorkflow.py"
[ "${STRELKA_OMIT:-}" = snvs ] || {
    printf 'snvs\n' | gzip -c > "$run/results/variants/somatic.snvs.vcf.gz"
    printf 'tbi\n' > "$run/results/variants/somatic.snvs.vcf.gz.tbi"
}
[ "${STRELKA_OMIT:-}" = indels ] || {
    printf 'indels\n' | gzip -c > "$run/results/variants/somatic.indels.vcf.gz"
    printf 'tbi\n' > "$run/results/variants/somatic.indels.vcf.gz.tbi"
}
MOCK
    chmod +x "$BIN/configureStrelkaSomaticWorkflow.py"

    cat > "$BIN/python" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:python"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${PYTHON_EXIT:-0}" = 0 ] || exit "${PYTHON_EXIT}"
if [ "${1:-}" = *runWorkflow.py ] && [ -f "$1" ]; then
    grep -q 'isEmail = False' "$1" || { echo "strelka runWorkflow.py was not email-patched" >&2; exit 3; }
fi
exit 0
MOCK
    chmod +x "$BIN/python"

    cat > "$BIN/run_deepvariant" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:run_deepvariant"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${DEEPVARIANT_EXIT:-0}" = 0 ] || exit "${DEEPVARIANT_EXIT}"
vcf=""; gvcf=""; args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    case "${args[$i]}" in
        --output_vcf) i=$((i + 1)); vcf=${args[$i]} ;;
        --output_vcf=*) vcf=${args[$i]#--output_vcf=} ;;
        --output_gvcf) i=$((i + 1)); gvcf=${args[$i]} ;;
        --output_gvcf=*) gvcf=${args[$i]#--output_gvcf=} ;;
    esac
    i=$((i + 1))
done
[ -n "$vcf" ] && [ -n "$gvcf" ] || exit 2
omit=${DEEPVARIANT_OMIT:-}
[ "$omit" = vcf ] || { printf 'dv-vcf\n' | gzip -c > "$vcf"; printf 'tbi\n' > "${vcf}.tbi"; }
[ "$omit" = gvcf ] || { printf 'dv-gvcf\n' | gzip -c > "$gvcf"; printf 'tbi\n' > "${gvcf}.tbi"; }
MOCK
    chmod +x "$BIN/run_deepvariant"

    cat > "$BIN/multiqc" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:multiqc"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${MULTIQC_EXIT:-0}" = 0 ] || exit "${MULTIQC_EXIT}"
cfg=""; args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    if [ "${args[$i]}" = "--config" ]; then i=$((i + 1)); cfg=${args[$i]}; fi
    i=$((i + 1))
done
[ -n "$cfg" ] && [ -s "$cfg" ] || { echo "multiqc stub: config missing: $cfg" >&2; exit 2; }
[ "${MULTIQC_OMIT:-}" = report ] || { printf '<html>report</html>\n' > multiqc_report.html; mkdir -p multiqc_data; }
MOCK
    chmod +x "$BIN/multiqc"

    cat > "$BIN/fastp" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:fastp"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${FASTP_EXIT:-0}" = 0 ] || exit "${FASTP_EXIT}"
out1=""; out2=""; json=""; html=""; split=0; args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    case "${args[$i]}" in
        --out1) i=$((i + 1)); out1=${args[$i]} ;;
        --out2) i=$((i + 1)); out2=${args[$i]} ;;
        --json) i=$((i + 1)); json=${args[$i]} ;;
        --html) i=$((i + 1)); html=${args[$i]} ;;
        --split_by_lines) split=1; i=$((i + 1)) ;;
        --length_required) i=$((i + 1)) ;;
        --in1|--in2|--thread) i=$((i + 1)) ;;
    esac
    i=$((i + 1))
done
[ -n "$out1" ] && [ -n "$out2" ] && [ -n "$json" ] && [ -n "$html" ] || exit 2
if [ "$split" = 1 ]; then
    n=${FASTP_NUM_PARTS:-2}
    p=1
    while [ "$p" -le "$n" ]; do
        part=$(printf '%04d' "$p")
        [ "${FASTP_OMIT:-}" = r1part ] || printf 'fastq\n' | gzip -c > "$(dirname "$out1")/${part}.$(basename "$out1")"
        [ "${FASTP_OMIT:-}" = r2part ] || printf 'fastq\n' | gzip -c > "$(dirname "$out2")/${part}.$(basename "$out2")"
        p=$((p + 1))
    done
else
    [ "${FASTP_OMIT:-}" = r1 ] || printf 'fastq\n' | gzip -c > "$out1"
    [ "${FASTP_OMIT:-}" = r2 ] || printf 'fastq\n' | gzip -c > "$out2"
fi
[ "${FASTP_OMIT:-}" = json ] || printf '{"mock":true}\n' > "$json"
[ "${FASTP_OMIT:-}" = html ] || printf '<html>mock</html>\n' > "$html"
printf 'fastp stub log\n' >&2
MOCK
    chmod +x "$BIN/fastp"
}

#!/usr/bin/env bash
# Shared helpers + stub tools for the executed somatic branch tests.
# Sourced by test/somatic_branch_test.sh and test/controlfreec_ascat_branch_test.sh.
# Requires the caller to have cd'ed to the repository root and set TMP.

fail() { echo "FAIL: $*" >&2; exit 1; }
assert_nonempty() { [ -s "$1" ] || fail "missing or empty: $1"; }
assert_exists() { [ -e "$1" ] || fail "missing: $1"; }
assert_not_exists() { [ ! -e "$1" ] || fail "unexpected file: $1"; }
assert_eq() { [ "$1" = "$2" ] || fail "${3:-assert_eq}: expected [$2] got [$1]"; }
assert_contains() { grep -qF -- "$1" "$2" || fail "${3:-assert_contains}: missing [$1] in $2"; }
assert_not_contains() { if grep -qF -- "$1" "$2"; then fail "${3:-assert_not_contains}: unexpected [$1] in $2"; fi; }
assert_re() { grep -Eq -- "$1" "$2" || fail "${3:-assert_re}: no match [$1] in $2"; }
assert_line() { grep -qxF -- "$1" "$2" || fail "${3:-assert_line}: missing line [$1] in $2"; }
assert_scratch_clean() {
    [ -z "$(ls -A "$TMP/scratch")" ] || fail "scratch not cleaned: $(ls -A "$TMP/scratch")"
}
next_arg() {
    awk -v f="$2" '$0 == "ARG:" f { getline; sub(/^ARG:/, ""); print; exit }' "$1"
}

render_rule() {
    local rule=$1
    shift
    python3 - "$rule" "$@" <<'PY'
import re, sys
rule = sys.argv[1]
over = {}
for item in sys.argv[2:]:
    if "=" not in item:
        raise SystemExit("bad override: " + item)
    k, v = item.split("=", 1)
    over[k] = v
text = open("main.oxoflow", encoding="utf-8").read()
starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n", text)]
shell = None
for idx, st in enumerate(starts):
    end = starts[idx + 1] if idx + 1 < len(starts) else len(text)
    chunk = text[st:end]
    m = re.search(r'^name = "([^"]+)"', chunk, re.M)
    if m and m.group(1) == rule:
        ms = re.search(r'shell = """\n(.*?)\n"""', chunk, re.S)
        if ms:
            shell = ms.group(1)
        break
if shell is None:
    raise SystemExit("rule not found: " + rule)
defaults = {
    "effective_threads": "2",
    "effective_memory_mb": "1024",
    "experiment": "test",
    "control": "test2",
    "sample": "test",
    "config.out_dir": "results",
    "config.alignment_ext": "cram",
    "config.genome": "GRCh38",
    "config.fasta": "fixtures/ref.fa",
    "config.fasta_fai": "fixtures/ref.fa.fai",
    "config.dict": "fixtures/ref.dict",
    "config.force_call_alleles": "fixtures/alleles.vcf.gz",
    "config.wes": "false",
    "config.trim_fastq": "false",
    "config.split_fastq": "50000000",
    "config.length_required": "15",
    "config.lane": "L1",
    "config.merge_wait_timeout": "1800",
    "config.contamination_estimation": "false",
    "config.contamination_resource": "fixtures/contamination.vcf.gz",
    "config.contamination_resource_tbi": "fixtures/contamination.vcf.gz.tbi",
    "config.cnvkit_targets": "",
    "config.recal_index_ext": "cram.crai",
    "config.save_output_as_bam": "false",
    "config.joint_interval_name": "whole_genome",
    "config.mosdepth_fast_mode": "true",
    "config.dbsnp": "fixtures/dbsnp.vcf.gz",
    "config.dbsnp_tbi": "fixtures/dbsnp.vcf.gz.tbi",
    "config.known_indels": "[fixtures/mills.vcf.gz,fixtures/known_indels.vcf.gz]",
    "config.known_indels_tbi": "[fixtures/mills.vcf.gz.tbi,fixtures/known_indels.vcf.gz.tbi]",
    "config.known_snps": "fixtures/known_snps.vcf.gz",
    "config.known_snps_tbi": "fixtures/known_snps.vcf.gz.tbi",
    "config.vqsr_snp_resources": "[]",
    "config.vqsr_snp_resources_tbi": "[]",
    "config.vqsr_indel_resources": "[]",
    "config.vqsr_indel_resources_tbi": "[]",
    "config.vep_genome": "GRCh38",
    "config.vep_species": "homo_sapiens",
    "config.vep_cache_version": "112",
    "config.vep_dir_cache": "fixtures/vep_cache",
    "config.vep_custom_args": "--everything --filter_common --per_gene --total_length --offline --format vcf",
    "config.msisensorpro_scan": "fixtures/scan.list",
    "config.ascat_alleles": "fixtures/alleles_dir",
    "config.ascat_loci": "fixtures/loci_dir",
    "config.sex": "XX",
    "config.ascat_purity": "",
    "config.ascat_ploidy": "",
    "config.ascat_penalty": "70",
    "config.ascat_genome": "hg38",
    "config.cf_coeff": "0.05",
    "config.cf_contamination": "0",
    "config.cf_contamination_adjustment": "false",
    "config.cf_ploidy": "2",
    "config.cf_window": "",
    "config.cf_mincov": "0",
    "config.cf_minqual": "0",
}
defaults.update(over)
for k, v in defaults.items():
    shell = shell.replace("{" + k + "}", v)
# Expand a bare {input} aggregation placeholder from input[N] overrides in
# index order (used by expand_inputs aggregation rules such as GenomicsDB).
if "{input}" in shell:
    indexed = []
    for k, v in over.items():
        m = re.fullmatch(r"input\[(\d+)\]", k)
        if m:
            indexed.append((int(m.group(1)), v))
    indexed.sort()
    shell = shell.replace("{input}", " ".join(v for _i, v in indexed))
remaining = sorted(set(re.findall(
    r"\{(?:config\.[A-Za-z0-9_]+|input\[[0-9]+\]|experiment|control|sample|pair_id|effective_[a-z_]+)\}",
    shell)))
if remaining:
    raise SystemExit("unrendered tokens for %s: %s" % (rule, ",".join(remaining)))
sys.stdout.write(shell)
PY
}

init_test_env() {
    TMP=$(mktemp -d "${TMPDIR:-/tmp}/sarek-branch-test.XXXXXX")
    WORKROOT="$TMP/work"
    SCRATCHROOT="$TMP/scratch"
    BIN="$TMP/bin"
    mkdir -p "$WORKROOT" "$SCRATCHROOT" "$BIN"
    make_stubs
    trap 'rm -rf "$TMP"' EXIT
}

new_work() {
    W="$WORKROOT/$1"
    rm -rf "$W"
    mkdir -p "$W/fixtures/alleles_dir" "$W/fixtures/loci_dir" "$W/results" "$W/assets"
    : > "$W/fixtures/ref.fa"
    : > "$W/fixtures/ref.fa.fai"
    : > "$W/fixtures/ref.dict"
    printf 'cram\n' > "$W/fixtures/tumor.cram"
    printf 'cram\n' > "$W/fixtures/normal.cram"
    printf 'vcf\n' | gzip -c > "$W/fixtures/dbsnp.vcf.gz"
    printf 'tbi\n' > "$W/fixtures/dbsnp.vcf.gz.tbi"
    # Deterministic fresh-source ordering: dbsnp index newer than its VCF.
    touch -t 202001010000 "$W/fixtures/dbsnp.vcf.gz"
    touch -t 202001010001 "$W/fixtures/dbsnp.vcf.gz.tbi"
    printf 'scan\n' > "$W/fixtures/scan.list"
    : > "$W/fixtures/empty_scan.list"
    printf 'alleles\n' > "$W/fixtures/alleles.vcf.gz"
    printf 'a\n' > "$W/fixtures/alleles_dir/alleles_dir_chr1.txt"
    printf 'l\n' > "$W/fixtures/loci_dir/loci_dir_chr1.txt"
    printf 'muse\n' > "$W/fixtures/muse.txt"
    printf 'cnvs\n' > "$W/fixtures/CNVs"
    printf 'ratio\n' > "$W/fixtures/ratio.txt"
    printf 'mpileup\n' > "$W/fixtures/normal.mpileup"
    printf 'mpileup\n' > "$W/fixtures/tumor.mpileup"
    cp assets/ascat_run.R "$W/assets/ascat_run.R"
}

run_shell() {
    local w=$1
    shift
    ( cd "$w" && env TMPDIR="$SCRATCHROOT" PATH="$BIN:$PATH" "$@" bash rule.sh ) \
        > "$w/run.stdout" 2> "$w/run.stderr"
}

make_stubs() {
    cat > "$BIN/gatk" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:gatk"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${GATK_EXIT:-0}" = 0 ] || exit "${GATK_EXIT}"
sub=""; skip=0
for a in "$@"; do
    if [ "$skip" = 1 ]; then skip=0; continue; fi
    case "$a" in
        --java-options) skip=1; continue ;;
        Mutect2|FilterMutectCalls|LearnReadOrientationModel|GetPileupSummaries|CalculateContamination|GenomicsDBImport|HaplotypeCaller|FilterVariantTranches)
            sub=$a; break ;;
    esac
done

out=""; f1r2=""; stats=""; orient=""; workspace=""; intervals=""; variant=""; matched=""; seg=""; inputs=0; prev=""
for a in "$@"; do
    case "$prev" in
        -O|--output) out=$a ;;
        --f1r2-tar-gz) f1r2=$a ;;
        --stats) stats=$a ;;
        --orientation-bias-artifact-priors) orient=$a ;;
        --genomicsdb-workspace-path) workspace=$a ;;
        --intervals) intervals=$a ;;
        --variant) variant=$a ;;
        --matched-normal) matched=$a ;;
        --tumor-segmentation) seg=$a ;;
    esac
    if [ "$prev" = "-I" ] || [ "$prev" = "--input" ] || [ "$prev" = "--variant" ]; then inputs=$((inputs + 1)); fi
    prev=$a
done
omit=${GATK_OMIT:-}
case "$sub" in
    Mutect2)
        if [ -z "$f1r2" ]; then
            echo "Mutect2 stub: --f1r2-tar-gz missing" >&2; exit 2
        fi
        [ -n "$out" ] && [ -n "$stats" ] || exit 2
        [ "$omit" = "vcf" ] || printf 'vcf\n' | gzip -c > "$out"
        [ "$omit" = "tbi" ] || printf 'tbi\n' > "$out.tbi"
        [ "$omit" = "stats" ] || printf 'stats\n' > "$stats"
        [ "$omit" = "f1r2" ] || printf 'f1r2\n' | gzip -c > "$f1r2"
        ;;
    FilterMutectCalls)
        [ -n "$out" ] || exit 2
        if [ "${GATK_EXPECT_PRIORS:-0}" = 1 ] && [ -z "$orient" ]; then
            echo "FilterMutectCalls stub: --orientation-bias-artifact-priors missing" >&2; exit 2
        fi
        [ "$omit" = "vcf" ] || [ "$omit" = "output" ] || printf 'filtered\n' | gzip -c > "$out"
        [ "$omit" = "tbi" ] || [ "$omit" = "output" ] || printf 'tbi\n' > "$out.tbi"
        [ "$omit" = "stats" ] || [ "$omit" = "output" ] || printf 'stats\n' > "${out}.filteringStats.tsv"
        ;;
    LearnReadOrientationModel)
        [ -n "$out" ] && [ "$inputs" -gt 0 ] || exit 2
        [ "$omit" = "artifactprior" ] || [ "$omit" = "output" ] || printf 'artifactprior\n' | gzip -c > "$out"
        ;;
    GetPileupSummaries)
        if [ -z "$variant" ] || [ -z "$intervals" ]; then
            echo "GetPileupSummaries stub: --variant and --intervals are required" >&2; exit 2
        fi
        [ -n "$out" ] && [ "$inputs" -gt 0 ] || exit 2
        [ "$omit" = "pileup" ] || [ "$omit" = "output" ] || printf 'pileup\n' > "$out"
        ;;
    CalculateContamination)
        [ -n "$out" ] && [ -n "$seg" ] && [ "$inputs" -gt 0 ] || exit 2
        if [ "${GATK_EXPECT_MATCHED:-0}" = 1 ] && [ -z "$matched" ]; then exit 2; fi
        [ "$omit" = "contamination" ] || [ "$omit" = "output" ] || printf 'contamination\n' > "$out"
        [ "$omit" = "segmentation" ] || [ "$omit" = "output" ] || printf 'segmentation\n' > "$seg"
        ;;
    GenomicsDBImport)
        [ -n "$workspace" ] && [ -n "$intervals" ] && [ "$inputs" -gt 0 ] || exit 2
        if [ "$omit" != "workspace" ] && [ "$omit" != "output" ]; then
            mkdir -p "$workspace"
            printf 'callset\n' > "$workspace/callset.json"
        fi
        ;;
    FilterVariantTranches)
        [ -n "$out" ] || exit 2
        rescount=0; expect_res=0
        for a in "$@"; do
            if [ "$expect_res" = 1 ]; then
                [ -f "$a" ] || { echo "FilterVariantTranches stub: missing resource $a" >&2; exit 2; }
                rescount=$((rescount + 1)); expect_res=0; continue
            fi
            [ "$a" = "--resource" ] && expect_res=1
        done
        [ "$expect_res" = 0 ] || { echo "FilterVariantTranches stub: dangling --resource" >&2; exit 2; }
        [ "$rescount" -ge 1 ] || { echo "FilterVariantTranches stub: no --resource given" >&2; exit 2; }
        [ "$omit" = "output" ] || [ "$omit" = "vcf" ] || printf 'filtered\n' | gzip -c > "$out"
        [ "$omit" = "output" ] || [ "$omit" = "tbi" ] || printf 'tbi\n' > "$out.tbi"
        ;;
    *)
        echo "gatk stub: unsupported subcommand '$sub'" >&2; exit 2 ;;
esac
# Failure-injection after outputs are written: a non-strict shell would keep
# going and publish them as a fake green; a strict shell must abort here.
[ "${GATK_EXIT_AFTER_WRITE:-0}" = 0 ] || exit "${GATK_EXIT_AFTER_WRITE}"
MOCK
    chmod +x "$BIN/gatk"

    cat > "$BIN/tabix" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:tabix"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${TABIX_EXIT:-0}" = 0 ] || exit "${TABIX_EXIT}"
last=""
for a in "$@"; do last=$a; done
case "$last" in
    *.vcf.gz)
        if [ "${TABIX_OMIT:-0}" != 1 ]; then printf 'tbi\n' > "$last.tbi"; fi
        ;;
esac
MOCK
    chmod +x "$BIN/tabix"

    cat > "$BIN/MuSE" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:MuSE"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
sub=${1:-}
shift || true
[ "${MUSE_EXIT:-0}" = 0 ] || exit "${MUSE_EXIT}"
out=""; dbsnp=""; prev=""
for a in "$@"; do
    [ "$prev" = "-O" ] && out=$a
    [ "$prev" = "-D" ] && dbsnp=$a
    prev=$a
done
[ -n "$out" ] || exit 2
if [ "$sub" = "call" ]; then
    [ "${MUSE_OMIT:-0}" = 1 ] || printf 'muse-call\n' > "${out}.MuSE.txt"
elif [ "$sub" = "sump" ]; then
    if [ -n "$dbsnp" ]; then
        [ -f "${dbsnp}.tbi" ] || { echo "MuSE stub: missing dbsnp index ${dbsnp}.tbi" >&2; exit 3; }
        if [ "${dbsnp}.tbi" -ot "$dbsnp" ]; then
            echo "MuSE stub: dbsnp index is older than its VCF: ${dbsnp}.tbi" >&2
            exit 3
        fi
    fi
    [ "${MUSE_OMIT:-0}" = 1 ] || printf 'muse-sump\n' > "$out"
else
    exit 2
fi
MOCK
    chmod +x "$BIN/MuSE"

    cat > "$BIN/bgzip" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:bgzip"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${BGZIP_EXIT:-0}" = 0 ] || exit "${BGZIP_EXIT}"
[ "${BGZIP_OMIT:-0}" = 1 ] && exit 0
last=""
for a in "$@"; do last=$a; done
[ -f "$last" ] || exit 2
gzip -c "$last" > "${last}.gz"
rm -f "$last"
MOCK
    chmod +x "$BIN/bgzip"

    cat > "$BIN/Rscript" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:Rscript"; i=0; for a in "$@"; do i=$((i + 1)); printf 'RARG%s:%s\n' "$i" "$a"; done; } >> "$log"
[ "${RSCRIPT_EXIT:-0}" = 0 ] || exit "${RSCRIPT_EXIT}"
[ -e "$1" ] || exit 2
prefix=$2
case "$prefix" in
    /*|*/*) echo "Rscript mock: prefix must be relative: $prefix" >&2; exit 2 ;;
esac
omit=${RSCRIPT_OMIT:-}
for suffix in segments.txt cnvs.txt purityploidy.txt metrics.txt; do
    case ":$omit:" in
        *":$suffix:"*) ;;
        *) printf 'ascat-mock\n' > "${prefix}.${suffix}" ;;
    esac
done
MOCK
    chmod +x "$BIN/Rscript"

    cat > "$BIN/msisensor-pro" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:msisensor-pro"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
sub=${1:-}
shift || true
[ "${MSI_EXIT:-0}" = 0 ] || exit "${MSI_EXIT}"
out=""; prev=""
for a in "$@"; do
    [ "$prev" = "-o" ] && out=$a
    prev=$a
done
[ -n "$out" ] || exit 2
omit=${MSI_OMIT:-}
if [ "$sub" = "scan" ]; then
    [ "$omit" = "scan" ] || printf 'scan\n' > "$out"
elif [ "$sub" = "msi" ]; then
    case ":$omit:" in *":report:"*) ;; *) printf 'report\n' > "$out" ;; esac
    case ":$omit:" in *":dis:"*) ;; *) printf 'dis\n' > "${out}_dis" ;; esac
    case ":$omit:" in *":all:"*) ;; *) printf 'all\n' > "${out}_all" ;; esac
    case ":$omit:" in *":unstable:"*) ;; *) printf 'unstable\n' > "${out}_unstable" ;; esac
else
    exit 2
fi
MOCK
    chmod +x "$BIN/msisensor-pro"

    cat > "$BIN/samtools" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:samtools"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${SAMTOOLS_EXIT:-0}" = 0 ] || exit "${SAMTOOLS_EXIT}"
[ "${1:-}" = "mpileup" ] || exit 2
out=""; prev=""
for a in "$@"; do
    [ "$prev" = "--output" ] && out=$a
    prev=$a
done
[ -n "$out" ] || exit 2
[ "${SAMTOOLS_OMIT:-0}" = 1 ] || printf 'mpileup\n' > "$out"
MOCK
    chmod +x "$BIN/samtools"

    cat > "$BIN/freec" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:freec"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
conf=""; prev=""
for a in "$@"; do
    [ "$prev" = "-conf" ] && conf=$a
    prev=$a
done
[ -n "$conf" ] && [ -f "$conf" ] || exit 2
if [ -n "${FREEC_CONFIG_COPY:-}" ]; then cp "$conf" "$FREEC_CONFIG_COPY"; fi
[ "${FREEC_EXIT:-0}" = 0 ] || exit "${FREEC_EXIT}"
mkdir -p output
omit=${FREEC_OMIT:-}
write_out() {
    local key=$1 name=$2 body=$3
    case ":$omit:" in
        *":$key:"*) ;;
        *) printf '%s\n' "$body" > "output/$name" ;;
    esac
}
write_out info tumor_info.txt info
write_out ratio tumor.ratio.txt ratio
write_out baf tumor_BAF.txt baf
write_out cnvs tumor_CNVs cnvs
MOCK
    chmod +x "$BIN/freec"

    cat > "$BIN/assess_significance.R" <<'MOCK'
# mock assess_significance.R
MOCK
    chmod +x "$BIN/assess_significance.R"

    cat > "$BIN/R" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:R"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
cat >/dev/null || true
[ "${R_EXIT:-0}" = 0 ] || exit "${R_EXIT}"
in0=""; seen=0
for a in "$@"; do
    if [ "$seen" = 1 ] && [ -z "$in0" ]; then in0=$a; break; fi
    [ "$a" = "--args" ] && seen=1
done
[ -n "$in0" ] || exit 2
if [ "${R_OMIT:-0}" = 1 ]; then exit 0; fi
if [ "${R_EMPTY:-0}" = 1 ]; then : > "${in0}.p.value.txt"; exit 0; fi
printf 'pvalue\n' > "${in0}.p.value.txt"
MOCK
    chmod +x "$BIN/R"

    cat > "$BIN/freec2bed.pl" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:freec2bed.pl"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${FREEC2BED_EXIT:-0}" = 0 ] || exit "${FREEC2BED_EXIT}"
[ "${FREEC2BED_EMPTY:-0}" = 1 ] && exit 0
printf 'chr1\t1\t10\t2\n'
MOCK
    chmod +x "$BIN/freec2bed.pl"
}

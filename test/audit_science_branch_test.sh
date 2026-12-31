#!/usr/bin/env bash
# Executed shell-branch tests for the 2026-12-30 scientific-alignment audit
# fixes (P1):
#   1. GATK FilterVariantTranches default resource set must match upstream
#      nf-core/sarek 3.12.0: dbSNP + known_indels + known_snps
#      (known_sites_indels.concat(known_sites_snps).unique()).
#   2. Every ENSEMBLVEP_VEP rule must append the upstream default
#      params.vep_custom_args ("--everything --filter_common --per_gene
#      --total_length --offline --format vcf") and honor a config override.
# Shells are extracted from main.oxoflow, rendered with real config tokens,
# and run with deterministic stub tools (no upstream data/network/conda).
set -euo pipefail
cd "$(dirname "$0")/.."
. test/branch_stubs.sh
init_test_env

make_vep_stub() {
    cat > "$BIN/vep" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:vep"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; printf 'CMD:vep '; printf '%s ' "$@"; echo; } >> "$log"
[ "${VEP_EXIT:-0}" = 0 ] || exit "${VEP_EXIT}"
inp=""; out=""; stats=""; fasta=""; call_fasta=0; prev=""
for a in "$@"; do
    case "$prev" in
        -i) inp=$a ;;
        -o) out=$a ;;
        --stats_file) stats=$a ;;
        --fasta) fasta=$a; call_fasta=1 ;;
    esac
    prev=$a
done
[ -n "$inp" ] && [ -s "$inp" ] || { echo "vep stub: missing input $inp" >&2; exit 2; }
[ -n "$out" ] || { echo "vep stub: missing -o" >&2; exit 2; }
if [ "${VEP_REQUIRE_FASTA:-0}" = 1 ] && [ "$call_fasta" != 1 ]; then
    echo "vep stub: --fasta required when vep_include_fasta=true" >&2; exit 3
fi
if [ "${VEP_FORBID_FASTA:-0}" = 1 ] && [ "$call_fasta" = 1 ]; then
    echo "vep stub: unexpected --fasta when vep_include_fasta=false" >&2; exit 3
fi
if [ "$call_fasta" = 1 ]; then
    [ -n "$fasta" ] && [ -f "$fasta" ] || { echo "vep stub: --fasta file missing: $fasta" >&2; exit 3; }
    [ -f "${fasta}.fai" ] || { echo "vep stub: --fasta index missing: ${fasta}.fai" >&2; exit 3; }
fi
[ "${VEP_OMIT:-}" = vcf ] || printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' | gzip -c > "$out"
if [ -n "$stats" ]; then
    [ "${VEP_OMIT:-}" = stats ] || printf '<html>vep summary</html>\n' > "$stats"
fi
MOCK
    chmod +x "$BIN/vep"
}
make_vep_stub

echo "==> static checks: default vep_custom_args + all VEP shells + tranche resources"
python3 - <<'PY'
import re, sys
text = open('main.oxoflow', encoding='utf-8').read()
upstream_args = '--everything --filter_common --per_gene --total_length --offline --format vcf'
m = re.search(r'(?m)^vep_custom_args = "(.*)"\s*$', text)
if not m:
    sys.exit('FAIL: config vep_custom_args missing')
if m.group(1) != upstream_args:
    sys.exit('FAIL: vep_custom_args default differs from upstream: %r' % m.group(1))
starts = [x.start() for x in re.finditer(r'(?m)^\[\[rules\]\]\n', text)]
vep_rules = []
for i, st in enumerate(starts):
    end = starts[i + 1] if i + 1 < len(starts) else len(text)
    chunk = text[st:end]
    nm = re.search(r'^name = "([^"]+)"', chunk, re.M)
    if not nm:
        continue
    name = nm.group(1)
    if name.startswith('ensemblvep_vep'):
        vep_rules.append(name)
        ms = re.search(r'(?m)^shell = """\n(.*?)\n"""', chunk, re.S)
        shell = ms.group(1) if ms else ''
        lines = [l for l in shell.splitlines() if l.startswith('vep ')]
        if len(lines) != 1:
            sys.exit('FAIL: %s expected one vep command, got %d' % (name, len(lines)))
        if 'VEP_ARGS=(-i {input[0]}' not in shell:
            sys.exit('FAIL: %s vep command missing VEP_ARGS array' % name)
        if '{config.vep_custom_args}' not in shell:
            sys.exit('FAIL: %s vep command missing {config.vep_custom_args}' % name)
        if 'if [ "{config.vep_include_fasta}" = "true" ]; then' not in shell:
            sys.exit('FAIL: %s vep_include_fasta gate missing' % name)
        if 'VEP_ARGS+=(--fasta "$REF")' not in shell:
            sys.exit('FAIL: %s vep_include_fasta --fasta wiring missing' % name)
if len(vep_rules) != 10:
    sys.exit('FAIL: expected 10 ensemblvep_vep* rules, found %d: %r' % (len(vep_rules), vep_rules))
m = re.search(r'(?m)^name = "gatk_filtervarianttranches"\n(.*?)^shell = """\n(.*?)\n"""', text, re.S)
if not m:
    sys.exit('FAIL: gatk_filtervarianttranches not found')
shell = m.group(2)
for needle in ('[ -f "{config.known_snps}" ]',
               '[ -f "{config.known_snps_tbi}" ]',
               'KNOWN_SNPS="$SCRATCH/res/$(basename "{config.known_snps}")"',
               'SITES="$SITES --resource $KNOWN_SNPS"',
               'SITES="--resource $DBSNP"',
               'for v in $(echo {config.known_indels}'):
    if needle not in shell:
        sys.exit('FAIL: FilterVariantTranches shell missing %r' % needle)
print('  static: vep_custom_args default, 10 VEP shells, known_snps tranche wiring PASS')
PY

tranche_resources() {
    awk '/^ARG:--resource$/{getline; sub(".*/", "", $0); print}' "$1" | tr '\n' ' ' | sed 's/ $//'
}

echo "==> GATK FilterVariantTranches default path: dbSNP + 2 known_indels + known_snps"
new_work fvt_default
printf 'vcf\n' | gzip -c > "$W/fixtures/mills.vcf.gz"
printf 'tbi\n' > "$W/fixtures/mills.vcf.gz.tbi"
printf 'vcf\n' | gzip -c > "$W/fixtures/known_indels.vcf.gz"
printf 'tbi\n' > "$W/fixtures/known_indels.vcf.gz.tbi"
printf 'vcf\n' | gzip -c > "$W/fixtures/known_snps.vcf.gz"
printf 'tbi\n' > "$W/fixtures/known_snps.vcf.gz.tbi"
printf 'vcf\n' | gzip -c > "$W/fixtures/cnn.vcf.gz"
printf 'tbi\n' > "$W/fixtures/cnn.vcf.gz.tbi"
render_rule gatk_filtervarianttranches "input[0]=fixtures/cnn.vcf.gz" > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "FilterVariantTranches default run failed"; }
OUT="$W/results/variant_calling/haplotypecaller/test/test.haplotypecaller.filtered.vcf.gz"
assert_nonempty "$OUT"
assert_nonempty "$OUT.tbi"
got=$(tranche_resources "$W/stub.log")
assert_eq "$got" "dbsnp.vcf.gz mills.vcf.gz known_indels.vcf.gz known_snps.vcf.gz" \
    "FilterVariantTranches default --resource order/set"
assert_contains "ARG:--info-key" "$W/stub.log"
assert_contains "ARG:CNN_1D" "$W/stub.log"
assert_scratch_clean

echo "==> GATK FilterVariantTranches: missing known_snps fails closed"
new_work fvt_missing_known_snps
printf 'vcf\n' | gzip -c > "$W/fixtures/mills.vcf.gz"
printf 'tbi\n' > "$W/fixtures/mills.vcf.gz.tbi"
printf 'vcf\n' | gzip -c > "$W/fixtures/known_indels.vcf.gz"
printf 'tbi\n' > "$W/fixtures/known_indels.vcf.gz.tbi"
printf 'vcf\n' | gzip -c > "$W/fixtures/cnn.vcf.gz"
printf 'tbi\n' > "$W/fixtures/cnn.vcf.gz.tbi"
render_rule gatk_filtervarianttranches "input[0]=fixtures/cnn.vcf.gz" \
    "config.known_snps=fixtures/missing_known_snps.vcf.gz" \
    "config.known_snps_tbi=fixtures/missing_known_snps.vcf.gz.tbi" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "FilterVariantTranches: missing known_snps was masked"
fi
assert_contains "known-snps VCF not found" "$W/run.stderr"
assert_not_exists "$W/results/variant_calling/haplotypecaller/test/test.haplotypecaller.filtered.vcf.gz"
assert_scratch_clean

echo "==> GATK FilterVariantTranches: mutation without known_snps resource is detected"
new_work fvt_mutation_old_behavior
printf 'vcf\n' | gzip -c > "$W/fixtures/mills.vcf.gz"
printf 'tbi\n' > "$W/fixtures/mills.vcf.gz.tbi"
printf 'vcf\n' | gzip -c > "$W/fixtures/known_indels.vcf.gz"
printf 'tbi\n' > "$W/fixtures/known_indels.vcf.gz.tbi"
printf 'vcf\n' | gzip -c > "$W/fixtures/known_snps.vcf.gz"
printf 'tbi\n' > "$W/fixtures/known_snps.vcf.gz.tbi"
printf 'vcf\n' | gzip -c > "$W/fixtures/cnn.vcf.gz"
printf 'tbi\n' > "$W/fixtures/cnn.vcf.gz.tbi"
render_rule gatk_filtervarianttranches "input[0]=fixtures/cnn.vcf.gz" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import sys
path = sys.argv[1]
text = open(path, encoding='utf-8').read()
old = '    SITES="$SITES --resource $KNOWN_SNPS"\n'
if old not in text:
    raise SystemExit('mutation pattern not found')
open(path, 'w', encoding='utf-8').write(text.replace(old, '', 1))
PY
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "FilterVariantTranches old-logic mutation run failed"; }
got=$(tranche_resources "$W/stub.log")
if [ "$got" = "dbsnp.vcf.gz mills.vcf.gz known_indels.vcf.gz known_snps.vcf.gz" ]; then
    fail "FilterVariantTranches mutation check did not detect omitted known_snps"
fi
assert_eq "$got" "dbsnp.vcf.gz mills.vcf.gz known_indels.vcf.gz" \
    "old-logic mutation resources"
assert_scratch_clean
echo "  FilterVariantTranches resources order/missing-resource/mutation checks PASS"

vep_rules="ensemblvep_vep ensemblvep_vep_freebayes ensemblvep_vep_freebayes_somatic ensemblvep_vep_strelka ensemblvep_vep_mpileup ensemblvep_vep_deepvariant ensemblvep_vep_lofreq ensemblvep_vep_manta ensemblvep_vep_tiddit ensemblvep_vep_joint"
echo "==> VEP all 10 rules: upstream default vep_custom_args passed to vep"
for rule in $vep_rules; do
    new_work "vep_${rule}"
    mkdir -p "$W/fixtures/vep_cache"
    printf 'vcf\n' | gzip -c > "$W/fixtures/vep_input.vcf.gz"
    render_rule "$rule" "input[0]=fixtures/vep_input.vcf.gz" > "$W/rule.sh"
    run_shell "$W" STUB_LOG="$W/stub.log" VEP_FORBID_FASTA=1 \
        || { cat "$W/run.stderr" >&2; fail "$rule default vep run failed"; }
    assert_contains "TOOL:vep" "$W/stub.log"
    assert_contains "CMD:vep" "$W/stub.log"
    assert_contains "--everything --filter_common --per_gene --total_length --offline --format vcf" "$W/stub.log"
    assert_not_contains "ARG:--fasta" "$W/stub.log"
    if ! find "$W/results/annotation" -name '*_VEP.ann.vcf.gz' -size +0 2>/dev/null | grep -q .; then
        fail "$rule did not publish a non-empty annotated VCF"
    fi
    if ! find "$W/results/reports/EnsemblVEP" -name '*_VEP.ann.summary.html' -size +0 2>/dev/null | grep -q .; then
        fail "$rule did not publish a non-empty VEP summary HTML"
    fi
    assert_scratch_clean

    new_work "vep_override_${rule}"
    mkdir -p "$W/fixtures/vep_cache"
    printf 'vcf\n' | gzip -c > "$W/fixtures/vep_input.vcf.gz"
    render_rule "$rule" "input[0]=fixtures/vep_input.vcf.gz" \
        "config.vep_custom_args=--custom-flag --offline" > "$W/rule.sh"
    run_shell "$W" STUB_LOG="$W/stub.log" \
        || { cat "$W/run.stderr" >&2; fail "$rule override vep run failed"; }
    assert_contains "--custom-flag --offline" "$W/stub.log"
    assert_not_contains "ARG:--everything" "$W/stub.log"
    assert_scratch_clean
done
echo "  all 10 VEP rules append default custom args and honor config override PASS"

echo "==> VEP mutation: old command without vep_custom_args is detected"
new_work vep_mutation_old_behavior
mkdir -p "$W/fixtures/vep_cache"
printf 'vcf\n' | gzip -c > "$W/fixtures/vep_input.vcf.gz"
render_rule ensemblvep_vep "input[0]=fixtures/vep_input.vcf.gz" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import re, sys
path = sys.argv[1]
text = open(path, encoding='utf-8').read()
text2, n = re.subn(r' --everything --filter_common --per_gene --total_length --offline --format vcf', '', text, count=1)
if n != 1:
    raise SystemExit('mutation pattern not found')
open(path, 'w', encoding='utf-8').write(text2)
PY
run_shell "$W" STUB_LOG="$W/stub.log" \
    || { cat "$W/run.stderr" >&2; fail "VEP old-logic mutation run failed"; }
if grep -qF -- "--everything --filter_common --per_gene --total_length --offline --format vcf" "$W/stub.log"; then
    fail "VEP mutation check did not detect omitted vep_custom_args"
fi
assert_scratch_clean

echo "==> VEP vep_include_fasta=true gated --fasta branch (all 10 rules)"
for rule in $vep_rules; do
    new_work "vep_fasta_${rule}"
    mkdir -p "$W/fixtures/vep_cache"
    printf 'vcf\n' | gzip -c > "$W/fixtures/vep_input.vcf.gz"
    render_rule "$rule" "input[0]=fixtures/vep_input.vcf.gz" \
        "config.vep_include_fasta=true" > "$W/rule.sh"
    run_shell "$W" STUB_LOG="$W/stub.log" VEP_REQUIRE_FASTA=1 \
        || { cat "$W/run.stderr" >&2; fail "$rule vep_include_fasta=true run failed"; }
    assert_contains "ARG:--fasta" "$W/stub.log"
    case "$(next_arg "$W/stub.log" --fasta)" in
        */reference.fasta) ;;
        *) fail "$rule: --fasta does not point at staged reference FASTA" ;;
    esac
    assert_scratch_clean
done

echo "==> VEP vep_include_fasta=true missing FASTA fails closed"
new_work vep_fasta_missing_ref
mkdir -p "$W/fixtures/vep_cache"
printf 'vcf\n' | gzip -c > "$W/fixtures/vep_input.vcf.gz"
render_rule ensemblvep_vep "input[0]=fixtures/vep_input.vcf.gz" \
    "config.vep_include_fasta=true" \
    "config.fasta=fixtures/missing.fa" \
    "config.fasta_fai=fixtures/missing.fa.fai" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "VEP vep_include_fasta=true: missing FASTA was masked"
fi
assert_contains "vep_include_fasta=true but reference FASTA not found" "$W/run.stderr"
assert_not_exists "$W/stub.log"
assert_scratch_clean

echo "==> VEP vep_include_fasta=true missing FASTA index fails closed"
new_work vep_fasta_missing_fai
mkdir -p "$W/fixtures/vep_cache"
printf 'vcf\n' | gzip -c > "$W/fixtures/vep_input.vcf.gz"
render_rule ensemblvep_vep "input[0]=fixtures/vep_input.vcf.gz" \
    "config.vep_include_fasta=true" \
    "config.fasta_fai=fixtures/missing.fa.fai" > "$W/rule.sh"
if run_shell "$W" STUB_LOG="$W/stub.log"; then
    fail "VEP vep_include_fasta=true: missing FASTA index was masked"
fi
assert_contains "vep_include_fasta=true but reference FASTA index not found" "$W/run.stderr"
assert_not_exists "$W/stub.log"
assert_scratch_clean

echo "==> VEP vep_include_fasta mutation: omitted --fasta is observable"
new_work vep_fasta_mutation
mkdir -p "$W/fixtures/vep_cache"
printf 'vcf\n' | gzip -c > "$W/fixtures/vep_input.vcf.gz"
render_rule ensemblvep_vep "input[0]=fixtures/vep_input.vcf.gz" \
    "config.vep_include_fasta=true" > "$W/rule.sh"
python3 - "$W/rule.sh" <<'PY'
import sys
p = sys.argv[1]
s = open(p, encoding='utf-8').read()
old = '  VEP_ARGS+=(--fasta "$REF")\n'
if old not in s:
    raise SystemExit('VEP_FASTA mutation pattern not found')
open(p, 'w', encoding='utf-8').write(s.replace(old, '', 1))
PY
if run_shell "$W" STUB_LOG="$W/stub.log" VEP_REQUIRE_FASTA=1; then
    fail "VEP vep_include_fasta mutation: omitted --fasta was accepted"
fi
assert_contains "vep stub: --fasta required when vep_include_fasta=true" "$W/run.stderr"
assert_not_contains "ARG:--fasta" "$W/stub.log"
if find "$W/results/annotation" -name '*_VEP.ann.vcf.gz' 2>/dev/null | grep -q .; then
    fail "VEP vep_include_fasta mutation: published output despite missing --fasta"
fi
assert_scratch_clean

echo "audit science branch tests PASS"

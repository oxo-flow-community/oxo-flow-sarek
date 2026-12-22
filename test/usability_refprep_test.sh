#!/usr/bin/env bash
# Executed stub-shell tests for the reference preparation rules:
#   bwa_index, bwamem2_index, gatk_createsequencedictionary, samtools_faidx.
# Every rule shell is extracted from main.oxoflow, rendered with real config
# tokens, and run with deterministic stubs; success, missing-output and
# tool-failure paths are exercised without upstream data or heavy envs.
set -euo pipefail
cd "$(dirname "$0")/.."
. test/branch_stubs.sh
init_test_env

# Extend the shared stubs with the reference-prep tools.
cat > "$BIN/bwa" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:bwa"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${BWA_EXIT:-0}" = 0 ] || exit "${BWA_EXIT}"
[ "${1:-}" = index ] || { echo "bwa stub: expected index" >&2; exit 2; }
prefix=""; args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    if [ "${args[$i]}" = "-p" ]; then
        i=$((i + 1)); prefix=${args[$i]}
    fi
    i=$((i + 1))
done
[ -n "$prefix" ] || exit 2
for suffix in amb ann bwt pac sa; do
    if [ "${BWA_OMIT:-}" != "$suffix" ] && [ "${BWA_OMIT:-}" != all ]; then
        printf '%s\n' "$suffix" > "$prefix.$suffix"
    fi
done
MOCK
chmod +x "$BIN/bwa"

cat > "$BIN/bwa-mem2" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:bwa-mem2"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${BWAMEM2_EXIT:-0}" = 0 ] || exit "${BWAMEM2_EXIT}"
[ "${1:-}" = index ] || { echo "bwa-mem2 stub: expected index" >&2; exit 2; }
prefix=""; args=("$@"); i=0
while [ "$i" -lt "${#args[@]}" ]; do
    if [ "${args[$i]}" = "-p" ]; then
        i=$((i + 1)); prefix=${args[$i]}
    fi
    i=$((i + 1))
done
[ -n "$prefix" ] || exit 2
for suffix in 0123 amb ann bwt.2bit.64 pac; do
    if [ "${BWAMEM2_OMIT:-}" != "$suffix" ] && [ "${BWAMEM2_OMIT:-}" != all ]; then
        printf '%s\n' "$suffix" > "$prefix.$suffix"
    fi
done
MOCK
chmod +x "$BIN/bwa-mem2"

cat > "$BIN/gatk" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:gatk"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${GATK_EXIT:-0}" = 0 ] || exit "${GATK_EXIT}"
sub=""
for a in "$@"; do
    case "$a" in
        CreateSequenceDictionary) sub=$a ;;
    esac
done
[ "$sub" = CreateSequenceDictionary ] || { echo "gatk stub: expected CreateSequenceDictionary" >&2; exit 2; }
out=""; prev=""
for a in "$@"; do
    if [ "$prev" = "--OUTPUT" ]; then out=$a; fi
    prev=$a
done
[ -n "$out" ] || exit 2
[ "${GATK_OMIT:-}" = dict ] || printf 'dict\n' > "$out"
MOCK
chmod +x "$BIN/gatk"

cat > "$BIN/samtools" <<'MOCK'
#!/usr/bin/env bash
set -euo pipefail
log=${STUB_LOG:-/dev/null}
{ echo "TOOL:samtools"; for a in "$@"; do printf 'ARG:%s\n' "$a"; done; } >> "$log"
[ "${SAMTOOLS_EXIT:-0}" = 0 ] || exit "${SAMTOOLS_EXIT}"
[ "${1:-}" = faidx ] || { echo "samtools stub: expected faidx" >&2; exit 2; }
target=${2:-}
[ -n "$target" ] || exit 2
[ "${SAMTOOLS_OMIT:-}" = fai ] || printf 'fai\n' > "$target.fai"
MOCK
chmod +x "$BIN/samtools"

echo "==> bwa_index shell"
new_work ref_bwa
render_rule bwa_index > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" || { cat "$W/run.stderr" >&2; fail "bwa_index failed"; }
for f in index.amb index.ann index.bwt index.pac index.sa; do
    assert_nonempty "$W/results/reference/bwa/$f"
done
assert_contains "TOOL:bwa" "$W/stub.log"
assert_scratch_clean
new_work ref_bwa_missing
render_rule bwa_index > "$W/rule.sh"
if run_shell "$W" BWA_OMIT=amb; then
    fail "bwa_index: missing output was masked"
fi
assert_not_exists "$W/results/reference/bwa/index.amb"
assert_scratch_clean
new_work ref_bwa_fail
render_rule bwa_index > "$W/rule.sh"
if run_shell "$W" BWA_EXIT=7; then
    fail "bwa_index: tool failure was masked"
fi
assert_not_exists "$W/results/reference/bwa/index.amb"
assert_scratch_clean
echo "  bwa_index success/missing-output/tool-failure PASS"

echo "==> bwamem2_index shell"
new_work ref_bwamem2
render_rule bwamem2_index > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" || { cat "$W/run.stderr" >&2; fail "bwamem2_index failed"; }
for f in index.0123 index.amb index.ann index.bwt.2bit.64 index.pac; do
    assert_nonempty "$W/results/reference/bwamem2/$f"
done
assert_contains "TOOL:bwa-mem2" "$W/stub.log"
assert_scratch_clean
new_work ref_bwamem2_fail
render_rule bwamem2_index > "$W/rule.sh"
if run_shell "$W" BWAMEM2_EXIT=5; then
    fail "bwamem2_index: tool failure was masked"
fi
assert_not_exists "$W/results/reference/bwamem2/index.amb"
assert_scratch_clean
echo "  bwamem2_index success/tool-failure PASS"

echo "==> gatk_createsequencedictionary shell"
new_work ref_dict
render_rule gatk_createsequencedictionary > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" || { cat "$W/run.stderr" >&2; fail "gatk_createsequencedictionary failed"; }
assert_nonempty "$W/results/reference/dict/reference.dict"
assert_contains "ARG:CreateSequenceDictionary" "$W/stub.log"
assert_contains "ARG:--OUTPUT" "$W/stub.log"
assert_scratch_clean
new_work ref_dict_missing
render_rule gatk_createsequencedictionary > "$W/rule.sh"
if run_shell "$W" GATK_OMIT=dict; then
    fail "gatk_createsequencedictionary: missing output was masked"
fi
assert_contains "GATK did not write reference.dict" "$W/run.stderr"
assert_not_exists "$W/results/reference/dict/reference.dict"
assert_scratch_clean
echo "  gatk_createsequencedictionary success/missing-output PASS"

echo "==> samtools_faidx shell"
new_work ref_faidx
render_rule samtools_faidx > "$W/rule.sh"
run_shell "$W" STUB_LOG="$W/stub.log" || { cat "$W/run.stderr" >&2; fail "samtools_faidx failed"; }
assert_nonempty "$W/results/reference/fai/reference.fasta.fai"
assert_contains "ARG:faidx" "$W/stub.log"
assert_scratch_clean
new_work ref_faidx_missing
render_rule samtools_faidx > "$W/rule.sh"
if run_shell "$W" SAMTOOLS_OMIT=fai; then
    fail "samtools_faidx: missing output was masked"
fi
assert_contains "samtools faidx did not write reference.fasta.fai" "$W/run.stderr"
assert_not_exists "$W/results/reference/fai/reference.fasta.fai"
assert_scratch_clean
echo "  samtools_faidx success/missing-output PASS"

echo "usability reference-preparation shell tests PASS"

#!/usr/bin/env python3
"""Static + mutation regression guards for the somatic live-audit fixes.

Covers the contracts fixed for:
  - Mutect2 paired / paired_alleles: upstream .mutect2.f1r2.tar.gz output
    (no undeclared/missing .baf.tsv, no `|| true`), strict shell, validation,
    stale-output cleanup.
  - MuSE call/sump: explicit -E/-G assignment (no `echo -E` command-substitution
    bug), strict shell, non-empty output validation, no touch-after-move masking.
  - ASCAT: sex-derived chrom_names passed to prepareHTS, parameterized
    genomeVersion, strict shell, validation and stale-output cleanup.
  - MSIsensor-pro scan/msi/stage and all Control-FREEC rules: strict shells,
    output validation, no masking commands, no undeclared .done artifact.

Run standalone or from test/run.sh. A mutation self-test proves the guards fail
when the fixes are reverted.
"""
import os
import re
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WF_PATH = os.path.join(ROOT, "main.oxoflow")
R_PATH = os.path.join(ROOT, "assets", "ascat_run.R")

AFFECTED = [
    "gatk_mutect2_paired",
    "gatk_mutect2_paired_alleles",
    "muse_call",
    "muse_sump",
    "msis_scan_stage",
    "msisensorpro_scan",
    "msisensorpro_msi",
    "ascat_somatic",
    "controlfreec_mpileup",
    "controlfreec_freec",
    "controlfreec_assesssignificance",
    "controlfreec2bed",
]


def parse_rules(text):
    starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n", text)]
    rules = {}
    for idx, start in enumerate(starts):
        end = starts[idx + 1] if idx + 1 < len(starts) else len(text)
        chunk = text[start:end]
        mname = re.search(r'^name = "([^"]+)"', chunk, re.M)
        mshell = re.search(r'shell = """\n(.*?)\n"""', chunk, re.S)
        if mname:
            rules[mname.group(1)] = {
                "chunk": chunk,
                "shell": mshell.group(1) if mshell else "",
            }
    return rules


def check_workflow(wf_text, r_text):
    errors = []
    rules = parse_rules(wf_text)

    def bad(msg):
        errors.append(msg)

    def chunk(name):
        return rules.get(name, {}).get("chunk", "")

    def shell(name):
        return rules.get(name, {}).get("shell", "")

    for name in AFFECTED:
        if name not in rules:
            bad("missing rule: " + name)
    if errors:
        return errors

    # --- ASCAT genomeVersion config key ---
    if not re.search(r'(?m)^ascat_genome\s*=\s*"hg38"\s*(?:#|$)', wf_text):
        bad('config: ascat_genome = "hg38" is not declared')

    # --- Mutect2 paired + paired_alleles ---
    for name in ("gatk_mutect2_paired", "gatk_mutect2_paired_alleles"):
        c = chunk(name)
        s = shell(name)
        if ".mutect2.f1r2.tar.gz" not in c:
            bad(name + ": declared output is not .mutect2.f1r2.tar.gz")
        if ".mutect2.baf.tsv" in c:
            bad(name + ": still declares the phantom .mutect2.baf.tsv output")
        if '--f1r2-tar-gz "$SCRATCH/res/{experiment}_vs_{control}.mutect2.f1r2.tar.gz"' not in s:
            bad(name + ": --f1r2-tar-gz does not target .mutect2.f1r2.tar.gz")
        if "|| true" in s:
            bad(name + ": still masks failures with || true")
        if "set -euo pipefail" not in s:
            bad(name + ": missing set -euo pipefail")
        if ('rm -f "$TARGET/' not in s
                or '$TARGET/{experiment}_vs_{control}.mutect2.f1r2.tar.gz' not in s):
            bad(name + ": does not clear stale f1r2 output before the tool")
        if '[ -s "$f" ]' not in s or "mutect2.f1r2.tar.gz" not in s:
            bad(name + ": missing non-empty validation of Mutect2 outputs")
    if '--alleles "$SCRATCH/alleles.vcf.gz"' not in shell("gatk_mutect2_paired_alleles"):
        bad("gatk_mutect2_paired_alleles: --alleles wiring missing")

    # --- MuSE call + sump ---
    for name in ("muse_call", "muse_sump"):
        s = shell(name)
        if "set -euo pipefail" not in s:
            bad(name + ": missing set -euo pipefail")
        if "echo -E" in s:
            bad(name + ": still uses echo -E mode selection")
        if ('if [ "{config.wes}" = "true" ]; then MUSE_MODE="-E"; '
                'else MUSE_MODE="-G"; fi') not in s:
            bad(name + ": missing explicit MUSE_MODE -E/-G assignment")
        if "touch {config.out_dir}" in s:
            bad(name + ": still touches a declared output directly (masks mv failures)")
    if 'MuSE call "$MUSE_MODE"' not in shell("muse_call"):
        bad("muse_call: does not pass quoted $MUSE_MODE")
    if 'MuSE sump "$MUSE_MODE"' not in shell("muse_sump"):
        bad("muse_sump: does not pass quoted $MUSE_MODE")
    if '[ -s "$SCRATCH/res/{experiment}_vs_{control}.MuSE.txt" ]' not in shell("muse_call"):
        bad("muse_call: missing non-empty .MuSE.txt validation")
    for needle in (
        '[ -s "$SCRATCH/res/{experiment}_vs_{control}.muse.vcf" ]',
        '[ -s "$SCRATCH/res/{experiment}_vs_{control}.muse.vcf.gz" ]',
        '[ -s "$SCRATCH/res/{experiment}_vs_{control}.muse.vcf.gz.tbi" ]',
        'if [ "$DBSNP_TBI_SRC" -ot "$DBSNP_SRC" ]; then',
        'die "dbsnp index is older than its VCF (stale or mismatched index)',
        'cp -L "$DBSNP_SRC" "$DBSNP_TBI_SRC" "$SCRATCH/res/"',
        'touch -r "$DBSNP_SRC" "$DBSNP"',
        'touch -r "$DBSNP_TBI_SRC" "$DBSNP_TBI"',
    ):
        if needle not in shell("muse_sump"):
            bad("muse_sump: missing guard: " + needle)
    if 'touch "$DBSNP_TBI"' in shell("muse_sump"):
        bad("muse_sump: still touches a copied index (masks stale source mtimes)")
    s_ms = shell("muse_sump")
    src_guard = 'if [ "$DBSNP_TBI_SRC" -ot "$DBSNP_SRC" ]'
    if src_guard in s_ms and "cp -L" in s_ms and s_ms.index(src_guard) > s_ms.index("cp -L"):
        bad("muse_sump: source index mtime check must run before copying")

    # --- ASCAT rule + R runner ---
    s = shell("ascat_somatic")
    if "set -euo pipefail" not in s:
        bad("ascat_somatic: missing set -euo pipefail")
    if 'SEX="{config.sex}"' not in s:
        bad('ascat_somatic: sex is not read from config.sex')
    wanted_chroms = (
        'if [ "$SEX" = "XX" ]; then CHROM_NAMES="c(1:22, \'X\')"; '
        'else CHROM_NAMES="c(1:22, \'X\', \'Y\')"; fi'
    )
    if wanted_chroms not in s:
        bad("ascat_somatic: chrom_names not derived from config.sex (XX vs XY)")
    if 'GENOME="{config.ascat_genome}"' not in s:
        bad("ascat_somatic: genomeVersion not wired from config.ascat_genome")
    runner_call = (
        'Rscript "$RUNNER" "{experiment}_vs_{control}" "$IN0" "$IN1" '
        '"$ALLELES" "$LOCI" "$FASTA" "$SEX" "$CHROM_NAMES" "$PURITY" '
        '"$PLOIDY" {effective_threads} "$PENALTY" "$GENOME" "$BED_ARG" '
        '"$MIN_BASE_QUAL" "$MIN_MAP_QUAL" "$MIN_COUNTS" "$GC" "$RT"'
    )
    if runner_call not in s:
        bad("ascat_somatic: Rscript call does not pass SEX/CHROM_NAMES/GENOME/BED/thresholds/GC/RT")
    if '[ -s "$f" ]' not in s or "ASCAT did not produce" not in s:
        bad("ascat_somatic: missing non-empty output validation")
    if 'rm -f "$TARGET/{experiment}_vs_{control}.segments.txt"' not in s:
        bad("ascat_somatic: does not clear stale outputs before the tool")
    for needle in (
        'if [ "{config.wes}" = "true" ]; then',
        '[ -s "{input[2]}" ] || die "WES target interval BED not found or empty',
        'GC="{config.ascat_loci_gc}"',
        'RT="{config.ascat_loci_rt}"',
        '[ "$GC" != "NULL" ] || die "config.ascat_loci_rt is set but config.ascat_loci_gc is empty',
        'MIN_BASE_QUAL="{config.ascat_min_base_qual}"',
        'MIN_MAP_QUAL="{config.ascat_min_map_qual}"',
        'MIN_COUNTS="{config.ascat_min_counts}"',
        'case "$val" in \'\'|*[!0-9]*) die "$name must be a non-negative integer',
    ):
        if needle not in s:
            bad("ascat_somatic: missing BED/GC/RT/threshold wiring: " + needle)

    for needle in (
        "parse_chrom_names <- function(spec)",
        "chrom_names_vec <- parse_chrom_names(chrom_names)",
        "if (!is.null(chrom_names_vec)) prepare_args$chrom_names <- chrom_names_vec",
        "do.call(ascat.prepareHTS, prepare_args)",
        "genomeVersion  = genome_version",
        "genomeVersion      = genome_version",
        "prepare_args$BED_file <- normalizePath(bed_arg)",
        "if (!is.null(min_base_qual)) prepare_args$min_base_qual <- min_base_qual",
        "if (!is.null(min_map_qual)) prepare_args$min_map_qual <- min_map_qual",
        "if (!is.null(min_counts)) prepare_args$minCounts <- min_counts",
        "resolve_correction_input <- function(x, what)",
        "ascat.correctLogR(ascat.bc, GCcontentfile = gc_file",
        'img.prefix = paste0(prefix, ".after_correction_gc_rt.")',
        'img.prefix = paste0(prefix, ".after_correction_gc.")',
    ):
        if needle not in r_text:
            bad("assets/ascat_run.R: missing " + needle)
    if 'genomeVersion  = "hg38"' in r_text or 'genomeVersion      = "hg38"' in r_text:
        bad("assets/ascat_run.R: genomeVersion is still hard-coded to hg38")
    if 'min_base_qual  = 20' in r_text or 'min_map_qual   = 35' in r_text or 'minCounts      = 10' in r_text:
        bad("assets/ascat_run.R: ASCAT thresholds are still hard-coded")
    if r_text.count("seed = 42") < 2:
        bad("assets/ascat_run.R: upstream seed 42 is not set on prepareHTS and aspcf")
    if r_text.count("gamma = 1") < 4:
        bad("assets/ascat_run.R: upstream gamma = 1 is not set on all runAscat branches")
    if 'if (chrom_names != "NULL") extra$chrom_names <- chrom_names' in r_text:
        bad("assets/ascat_run.R: chrom_names is still assigned but dropped")
    if "gender_arg <- gender" not in r_text:
        bad("assets/ascat_run.R: gender is not passed as the literal value")
    if 'paste0(\'"\', gender, \'"\')' in r_text:
        bad("assets/ascat_run.R: gender still embeds quote characters")
    if 'paste0(\'-r "\', fasta, \'"\')' not in r_text:
        bad("assets/ascat_run.R: additional_allelecounter_flags is not -r fasta")
    if "paste0('\\'-r \"', fasta, '\"\\'')" in r_text:
        bad("assets/ascat_run.R: additional_allelecounter_flags still embeds single quotes")

    # --- MSIsensor-pro ---
    for name in ("msis_scan_stage", "msisensorpro_scan", "msisensorpro_msi"):
        s = shell(name)
        if "set -euo pipefail" not in s:
            bad(name + ": missing set -euo pipefail")
        if "|| true" in s:
            bad(name + ": still masks failures with || true")
        if "touch {config.out_dir}" in s:
            bad(name + ": still touches a declared output directly")
        if 'rm -f "$TARGET/' not in s:
            bad(name + ": does not clear stale declared outputs before the tool")
        if "[ -s " not in s and "[ ! -s " not in s:
            bad(name + ": missing non-empty output validation")
    if "_unstable.done" in wf_text:
        bad("msisensorpro_msi: undeclared _unstable.done artifact still present")
    if '[ -s "$SCRATCH/res/{config.genome}.msisensor_scan.list" ]' not in shell("msisensorpro_scan"):
        bad("msisensorpro_scan: missing scan-list validation")
    if 'for f in "$SCRATCH/res/{experiment}_vs_{control}"' not in shell("msisensorpro_msi"):
        bad("msisensorpro_msi: missing declared-output validation loop")

    # --- Control-FREEC ---
    for name in (
        "controlfreec_mpileup",
        "controlfreec_freec",
        "controlfreec_assesssignificance",
        "controlfreec2bed",
    ):
        s = shell(name)
        if "set -euo pipefail" not in s:
            bad(name + ": missing set -euo pipefail")
        if "|| true" in s:
            bad(name + ": still masks failures with || true")
        if "touch {config.out_dir}" in s:
            bad(name + ": still touches a declared output directly")
        if 'rm -f "$TARGET/' not in s:
            bad(name + ": does not clear stale declared outputs before the tool")
        if "[ -s " not in s and "[ ! -s " not in s:
            bad(name + ": missing non-empty output validation")
    if "samtools mpileup did not produce" not in shell("controlfreec_mpileup"):
        bad("controlfreec_mpileup: missing mpileup validation")
    if "bgzip did not produce" not in shell("controlfreec_mpileup"):
        bad("controlfreec_mpileup: missing bgzip validation")
    if "Control-FREEC did not produce required output" not in shell("controlfreec_freec"):
        bad("controlfreec_freec: missing renamed-output validation")
    if ('PV_SRC="$IN0.p.value.txt"' not in shell("controlfreec_assesssignificance")
            or 'mv "$PV_SRC"' not in shell("controlfreec_assesssignificance")):
        bad("controlfreec_assesssignificance: p.value output move changed unexpectedly")
    if ('freec2bed.pl -f {input[0]} {config.cf_ploidy} > '
            '"$SCRATCH/res/{experiment}_vs_{control}.bed"') not in shell("controlfreec2bed"):
        bad("controlfreec2bed: output is not staged/validated in scratch")
    if "> {config.out_dir}" in shell("controlfreec2bed"):
        bad("controlfreec2bed: still redirects directly into the declared path")

    # --- generic: no affected shell ends with a masking command ---
    for name in AFFECTED:
        lines = [ln.strip() for ln in shell(name).splitlines()
                 if ln.strip() and not ln.strip().startswith("#")]
        if not lines:
            bad(name + ": empty shell")
            continue
        if re.match(r"(touch|mkdir|rm)\b", lines[-1]):
            bad(name + ": shell ends with a masking command: " + lines[-1])

    return errors


def read_pairs():
    with open(WF_PATH, encoding="utf-8") as fh:
        wf = fh.read()
    with open(R_PATH, encoding="utf-8") as fh:
        r = fh.read()
    return wf, r


def run_mutations(wf, r):
    failures = []

    def mutate(label, new_wf, new_r):
        errs = check_workflow(new_wf, new_r)
        if not errs:
            failures.append("mutation self-test did not trip: " + label)

    mutate(
        "mutect2 declared output reverted to .baf.tsv",
        wf.replace(".mutect2.f1r2.tar.gz", ".mutect2.baf.tsv", 1),
        r,
    )
    mutate(
        "muse echo -E mode substitution restored",
        wf.replace(
            'if [ "{config.wes}" = "true" ]; then MUSE_MODE="-E"; '
            'else MUSE_MODE="-G"; fi',
            'MUSE_MODE="$( [ "{config.wes}" = "true" ] && echo -E || echo -G )"',
            1,
        ),
        r,
    )
    mutate(
        "ascat hard-coded chrom_names restored",
        wf.replace('"$CHROM_NAMES"', '"c(1:22, \'X\')"', 1),
        r,
    )
    mutate(
        "ascat R chrom_names pass-through removed",
        wf,
        r.replace(
            "if (!is.null(chrom_names_vec)) prepare_args$chrom_names <- chrom_names_vec\n",
            "",
            1,
        ),
    )
    mutate(
        "msisensorpro_scan strict mode removed",
        wf.replace(
            'set -euo pipefail\nSCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/sarek.msisensorpro_scan',
            'SCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/sarek.msisensorpro_scan',
            1,
        ),
        r,
    )
    mutate(
        "controlfreec_mpileup stale cleanup removed",
        wf.replace(
            'rm -f "$TARGET/normal.mpileup.gz" "$TARGET/tumor.mpileup.gz"\n',
            "",
            1,
        ),
        r,
    )
    mutate(
        "mutect2 failure masking restored",
        wf.replace(
            'for f in "$SCRATCH/res/{experiment}_vs_{control}.mutect2.vcf.gz"',
            'true || true\nfor f in "$SCRATCH/res/{experiment}_vs_{control}.mutect2.vcf.gz"',
            1,
        ),
        r,
    )
    mutate(
        "muse stale source index check reverted to copied-index touch",
        wf.replace(
            'if [ "$DBSNP_TBI_SRC" -ot "$DBSNP_SRC" ]; then',
            'if [ "$DBSNP_TBI" -ot "$DBSNP" ]; then touch "$DBSNP_TBI"; fi\nif false; then',
            1,
        ),
        r,
    )
    mutate(
        "ascat shell BED arg dropped from Rscript call",
        wf.replace(
            '"$BED_ARG" "$MIN_BASE_QUAL" "$MIN_MAP_QUAL" "$MIN_COUNTS" "$GC" "$RT"',
            '"NULL" "$MIN_BASE_QUAL" "$MIN_MAP_QUAL" "$MIN_COUNTS" "$GC" "$RT"',
            1,
        ),
        r,
    )
    mutate(
        "ascat shell threshold validation removed",
        wf.replace(
            'case "$val" in \'\'|*[!0-9]*) die "$name must be a non-negative integer or empty, got \'$val\'" ;; esac',
            ':',
            1,
        ),
        r,
    )
    mutate(
        "ascat R BED_file pass-through removed",
        wf,
        r.replace("prepare_args$BED_file <- normalizePath(bed_arg)\n", "", 1),
    )
    mutate(
        "ascat R threshold argument pass-through removed",
        wf,
        r.replace(
            "if (!is.null(min_base_qual)) prepare_args$min_base_qual <- min_base_qual\n",
            "prepare_args$min_base_qual <- 20\n",
            1,
        ),
    )
    mutate(
        "ascat R GC/RT correction plot prefix removed",
        wf,
        r.replace(
            'img.prefix = paste0(prefix, ".after_correction_gc_rt.")',
            'img.prefix = paste0(prefix, ".after_correction.")',
            1,
        ),
    )
    mutate(
        "ascat R seed 42 changed",
        wf,
        r.replace("seed = 42", "seed = 1"),
    )
    return failures


def main():
    wf, r = read_pairs()
    errors = check_workflow(wf, r)
    mutation_failures = run_mutations(wf, r)
    if errors:
        for e in errors:
            print("FAIL: " + e)
    for e in mutation_failures:
        print("FAIL: " + e)
    if errors or mutation_failures:
        sys.exit(1)
    print("  somatic contract static checks + %d mutation self-tests PASS" % 14)


if __name__ == "__main__":
    main()

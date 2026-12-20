#!/usr/bin/env python3
"""Static contract + mutation guards for the G1 scientific-audit fixes.

Covers every BLOCKING and IMPORTANT finding in the sarek audit:

  WES mosdepth branches; FASTP trim/split flags and zero-split normalization;
  split stale cleanup/bounded wait; TIDDIT producer/consumer names; Strelka
  2.9.10 germline/somatic output normalization; CNVkit tumor->pair rename;
  FilterMutectCalls filteringStats.tsv suffix; GetPileupSummaries required
  --variant/--intervals and config.out_dir paths; Mutect2 read-orientation
  model; joint/scatter GenomicsDB GVCF DAG inputs and workspace cleanup;
  scatter CRAM/BAM merge mode; DeepVariant WES model; MultiQC absolute config
  path; strict shell mode for every rule.

Each contract is paired with a mutation self-test that reverts the fix in the
workflow text and asserts the contract check trips.
"""
import re
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "main.oxoflow"


def parse(wf_text):
    wf = tomllib.loads(wf_text)
    rules = {r["name"]: r for r in wf.get("rules", [])}
    return wf, rules


def check_workflow(wf_text):
    errors = []

    def bad(msg):
        errors.append(msg)

    wf, rules = parse(wf_text)

    def need_rule(name):
        if name not in rules:
            bad(f"missing rule: {name}")
            return None
        return rules[name]

    def shell(name):
        r = rules.get(name)
        return r.get("shell", "") if r else ""

    def outputs(name):
        r = rules.get(name) or {}
        return list(r.get("output", []))

    def inputs(name):
        r = rules.get(name) or {}
        return list(r.get("input", []))

    def when(name):
        return (rules.get(name) or {}).get("when", "")

    # ---- 1. WES mosdepth branches ------------------------------------------
    for name, prefix in (("mosdepth_md_wes", "md"), ("mosdepth_recal_wes", "recal")):
        if not need_rule(name):
            continue
        if "config.wes" not in when(name) or "skip_mosdepth" not in when(name):
            bad(f"{name}: when must gate on config.wes and skip_mosdepth")
        outs = outputs(name)
        if not any(f".{prefix}.per-base.bed.gz" in o for o in outs) or not any(
                f".{prefix}.per-base.bed.gz.csi" in o for o in outs):
            bad(f"{name}: WES outputs must declare per-base BED + CSI")
        if any("regions.bed.gz" in o for o in outs):
            bad(f"{name}: WES outputs still declare regions.bed.gz")
        sh = shell(name)
        sh_code = "\n".join(ln for ln in sh.splitlines() if not ln.lstrip().startswith("#"))
        if ".per-base.bed.gz" not in sh or "did not produce required output" not in sh:
            bad(f"{name}: shell does not validate per-base outputs")
        if "--by 500" in sh_code or "--fast-mode" in sh_code or "MQA" in sh_code:
            bad(f"{name}: WES shell still passes WGS region/fast-mode args")
    for name in ("mosdepth_md", "mosdepth_recal"):
        if not need_rule(name):
            continue
        if "!config.wes" not in when(name).replace(" ", ""):
            bad(f"{name}: WGS branch must be gated on !config.wes")
        if not any("regions.bed.gz" in o for o in outputs(name)):
            bad(f"{name}: WGS output must keep regions.bed.gz")
        if "per-base.bed.gz" in " ".join(outputs(name)):
            bad(f"{name}: WGS output must not declare per-base")
    mq = rules.get("multiqc") or {}
    deps = set(mq.get("depends_on", []))
    for n in ("mosdepth_md_wes", "mosdepth_recal_wes"):
        if n not in deps:
            bad(f"multiqc: missing dependency on {n}")

    # ---- 2. FASTP trim/split + stale cleanup + bounded merge ---------------
    trim_cond = ('if [ "{config.trim_fastq}" != "true" ]; then '
                 'FASTP_OPTS="$FASTP_OPTS --disable_adapter_trimming"; fi')
    split_cond = ('if [ "{config.split_fastq}" -gt 0 ] 2>/dev/null; then '
                  'FASTP_OPTS="$FASTP_OPTS --split_by_lines $(({config.split_fastq} * 4))"; fi')
    zero_norm = 'if [ ! -s "$SCRATCH/res/0001.{sample}-{config.lane}_R1.fastp.fastq.gz" ]'
    for name in ("fastp", "fastp_split", "fastp_umi"):
        if not need_rule(name):
            continue
        sh = shell(name)
        if trim_cond not in sh:
            bad(f"{name}: --disable_adapter_trimming is not gated on trim_fastq")
        if split_cond not in sh:
            bad(f"{name}: --split_by_lines is not gated on split_fastq > 0")
        if zero_norm not in sh:
            bad(f"{name}: missing zero-split 0001 output normalization")
        if "fastp did not write matched split fastq parts" not in sh:
            bad(f"{name}: missing split-part count validation")
    fsplit = shell("fastp_split")
    if "rm -f {config.out_dir}/preprocessing/fastp/{sample}/[0-9]*" not in fsplit:
        bad("fastp_split: does not clear stale fastp parts before running")
    if "rm -f {config.out_dir}/preprocessing/mapped/{sample}/{sample}.*.bam" not in fsplit:
        bad("fastp_split: does not clear stale mapped part BAMs before running")
    merge = need_rule("bam_merge_index_samtools")
    if merge:
        msh = shell("bam_merge_index_samtools")
        deps = set(merge.get("depends_on", []))
        for d in ("fastp_split", "bwa_mem_split", "bwa_mem2_split"):
            if d not in deps:
                bad(f"bam_merge_index_samtools: missing depends_on {d}")
        for needle in (
                "WAIT_TIMEOUT={config.merge_wait_timeout}",
                "timed out after ${WAIT_TIMEOUT}s waiting for fastp split parts",
                '[ -d "{config.out_dir}/preprocessing/fastp/{sample}" ]',
                "part=$(printf",
                "cut -d. -f1",
                "samtools merge --threads {effective_threads} -o {sample}.sorted.bam $bams",
                "[ -s {sample}.sorted.bam.bai ]"):
            if needle not in msh:
                bad("bam_merge_index_samtools: missing bounded/exact merge guard: " + needle)
        if "sleep 15" in msh:
            bad("bam_merge_index_samtools: unbounded legacy polling remains")

    # ---- 3. TIDDIT producer/consumer names ---------------------------------
    tiddit_out = outputs("tiddit_sv_somatic")
    expected_tiddit = [
        "{config.out_dir}/variant_calling/tiddit/{experiment}_vs_{control}/"
        "{experiment}_vs_{control}.tiddit.normal.vcf",
        "{config.out_dir}/variant_calling/tiddit/{experiment}_vs_{control}/"
        "{experiment}_vs_{control}.tiddit.tumor.vcf",
    ]
    for p in expected_tiddit:
        if p not in tiddit_out:
            bad("tiddit_sv_somatic: missing pair-prefixed output " + p)
        if p not in inputs("svdb_merge_tiddit"):
            bad("svdb_merge_tiddit: input does not match TIDDIT producer " + p)
    if any("/{experiment}.tiddit." in i for i in inputs("svdb_merge_tiddit")):
        bad("svdb_merge_tiddit: still uses old {experiment}.tiddit.* input name")

    # ---- 4. Strelka output normalization -----------------------------------
    g_outs = outputs("strelka_germline")
    for suffix in ("strelka.genome.vcf.gz", "strelka.genome.vcf.gz.tbi",
                   "strelka.variants.vcf.gz", "strelka.variants.vcf.gz.tbi"):
        if not any(o.endswith("." + suffix) for o in g_outs):
            bad("strelka_germline: missing normalized output ." + suffix)
    if any("genome.SNP" in o or "genome.INDEL" in o for o in g_outs):
        bad("strelka_germline: still declares legacy SNP/INDEL outputs")
    gsh = shell("strelka_germline")
    for needle in ("-name 'genome.*.vcf.gz'", "genome_count", "-eq 1",
                   "results/variants/variants.vcf.gz", ".strelka.genome.vcf.gz"):
        if needle not in gsh:
            bad("strelka_germline: missing versioned-output discovery: " + needle)
    gsh_code = "\n".join(ln for ln in gsh.splitlines() if not ln.lstrip().startswith("#"))
    if "genome.SNP" in gsh_code or "genome.INDEL" in gsh_code:
        bad("strelka_germline: shell still references legacy genome.SNP/INDEL names")
    s_outs = outputs("strelka_somatic")
    for suffix in ("strelka.somatic_snvs.vcf.gz", "strelka.somatic_snvs.vcf.gz.tbi",
                   "strelka.somatic_indels.vcf.gz", "strelka.somatic_indels.vcf.gz.tbi"):
        if not any(o.endswith("." + suffix) for o in s_outs):
            bad("strelka_somatic: missing normalized output ." + suffix)
    if any("somatic.SNV" in o or "somatic.INDEL" in o for o in s_outs):
        bad("strelka_somatic: still declares legacy SNV/INDEL outputs")
    ssh = shell("strelka_somatic")
    for needle in ("for suffix in snvs indels; do",
                   "somatic.${suffix}.vcf.gz",
                   "strelka.somatic_${suffix}.vcf.gz"):
        if needle not in ssh:
            bad("strelka_somatic: missing lowercase Strelka output normalization: " + needle)
    if "somatic.SNV" in ssh or "somatic.INDEL" in ssh:
        bad("strelka_somatic: shell still references legacy somatic.SNV/INDEL")

    # ---- 5. CNVkit tumor -> pair rename ------------------------------------
    csh = shell("cnvkit_batch")
    for needle in (
            'src="$SCRATCH/tumor.${name}"',
            'mv "$src" "$SCRATCH/{experiment}_vs_{control}.${name}"',
            'for kind in antitarget target; do',
            '*.${kind}.bed',
            'expected exactly one *.${kind}.bed'):
        if needle not in csh:
            bad("cnvkit_batch: missing pair-prefix rename/discovery: " + needle)
    if 'mv "$SCRATCH"/*.bed' in csh:
        bad("cnvkit_batch: still uses blind wildcard bed move")
    if not any(o.endswith("{experiment}_vs_{control}.cnr") for o in outputs("cnvkit_batch")):
        bad("cnvkit_batch: pair .cnr output missing")
    if "did not produce required output" not in shell("cnvkit_genemetrics"):
        bad("cnvkit_genemetrics: missing output validation")

    # ---- 6. FilterMutectCalls filteringStats suffix ------------------------
    for name, prefix in (("gatk_filtermutectcalls_paired", "mutect2.filtered"),
                         ("gatk_filtermutectcalls_tumor_only", "mutect2.filtered")):
        if not need_rule(name):
            continue
        outs = outputs(name)
        if not any(o.endswith(f".{prefix}.vcf.gz.filteringStats.tsv") for o in outs):
            bad(f"{name}: missing .filteringStats.tsv declared output")
        if any(o.endswith(".mutect2.filtered.stats") for o in outs):
            bad(f"{name}: still declares old .mutect2.filtered.stats")
        sh = shell(name)
        if f".{prefix}.vcf.gz.filteringStats.tsv" not in sh:
            bad(f"{name}: shell does not move/validate filteringStats.tsv")
        if "did not produce required output" not in sh:
            bad(f"{name}: missing non-empty FilterMutectCalls validation")

    # ---- 7. GetPileupSummaries args/out_dir + orientation model ------------
    gp_in = inputs("gatk_getpileupsummaries_paired")
    if "{config.contamination_resource}" not in gp_in or "{config.contamination_resource_tbi}" not in gp_in:
        bad("gatk_getpileupsummaries_paired: contamination resource inputs not declared")
    gp_outs = outputs("gatk_getpileupsummaries_paired")
    if not gp_outs or any(not o.startswith("{config.out_dir}/intermediates/") for o in gp_outs):
        bad("gatk_getpileupsummaries_paired: outputs must live under {config.out_dir}")
    gpsh = shell("gatk_getpileupsummaries_paired")
    if gpsh.count('--variant "$VARIANT" --intervals "$VARIANT"') < 2:
        bad("gatk_getpileupsummaries_paired: both GetPileupSummaries calls need --variant and --intervals")
    for needle in (
            '[ -s "$RESOURCE" ]',
            '[ -s "$RESOURCE_TBI" ]',
            'TARGET="{config.out_dir}/intermediates/variant_calling/mutect2/{experiment}_vs_{control}"',
            "GetPileupSummaries did not produce required output"):
        if needle not in gpsh:
            bad("gatk_getpileupsummaries_paired: missing guard/arg: " + needle)
    if "mkdir -p intermediates/" in gpsh or "mv " in gpsh and " intermediates/" in gpsh:
        bad("gatk_getpileupsummaries_paired: still writes to relative intermediates/")
    for name in ("gatk_calculatecontamination_paired",):
        ins = inputs(name)
        outs = outputs(name)
        if any(not o.startswith("{config.out_dir}/intermediates/") for o in ins + outs):
            bad(f"{name}: pileup/contamination paths must be under {{config.out_dir}}")
        sh = shell(name)
        if "die()" not in sh or "did not produce required output" not in sh:
            bad(f"{name}: missing output validation")
    fsh = shell("gatk_filtermutectcalls_paired")
    if 'CONTAM="{config.out_dir}/intermediates/' not in fsh or 'SEG="{config.out_dir}/intermediates/' not in fsh:
        bad("gatk_filtermutectcalls_paired: contamination/segmentation paths not under config.out_dir")
    if 'if [ "{config.contamination_estimation}" = "true" ]; then' not in fsh:
        bad("gatk_filtermutectcalls_paired: contamination args not gated on config")
    lr = need_rule("gatk_learnreadorientationmodel_paired")
    if lr:
        if not any(".mutect2.f1r2.tar.gz" in i for i in inputs("gatk_learnreadorientationmodel_paired")):
            bad("gatk_learnreadorientationmodel_paired: missing f1r2 input")
        if not any(".mutect2.artifactprior.tar.gz" in o for o in outputs("gatk_learnreadorientationmodel_paired")):
            bad("gatk_learnreadorientationmodel_paired: missing artifactprior output")
        lsh = shell("gatk_learnreadorientationmodel_paired")
        for needle in ("LearnReadOrientationModel --input", "--output \"$SCRATCH/res/",
                       "LearnReadOrientationModel did not produce artifact priors"):
            if needle not in lsh:
                bad("gatk_learnreadorientationmodel_paired: missing guard: " + needle)
        if not any(".mutect2.artifactprior.tar.gz" in i for i in inputs("gatk_filtermutectcalls_paired")):
            bad("gatk_filtermutectcalls_paired: artifactprior input missing")
        if "--orientation-bias-artifact-priors {input[3]}" not in fsh:
            bad("gatk_filtermutectcalls_paired: --orientation-bias-artifact-priors not wired")
        if "gatk_learnreadorientationmodel_paired" not in (rules["gatk_filtermutectcalls_paired"].get("depends_on") or []):
            bad("gatk_filtermutectcalls_paired: missing orientation-model dependency")

    # ---- 8. GenomicsDB joint/scatter DAG inputs + cleanup ------------------
    for name, pattern_frag in (
            ("gatk_genomicsdbimport", ".haplotypecaller.g.vcf.gz"),
            ("gatk_genomicsdbimport_scatter", ".haplotypecaller.g.vcf.gz")):
        if not need_rule(name):
            continue
        ex = rules[name].get("expand_inputs") or []
        if not ex:
            bad(f"{name}: missing expand_inputs GVCF DAG declaration")
        else:
            matches = [e for e in ex if isinstance(e, dict)
                       and pattern_frag in str(e.get("pattern", ""))
                       and (e.get("variables") or {}).get("sid") == "config.samples_list"]
            if not matches:
                bad(f"{name}: expand_inputs must bind a GVCF pattern's sid to config.samples_list")
        sh = shell(name)
        for needle in (
                "for v in {input}; do",
                'GVCF_ARGS+=(--variant "$v")',
                "GVCF_COUNT",
                'rm -rf "$JOINT_DIR"',
                '[ -s "$JOINT_DIR/callset.json" ]',
                "GenomicsDBImport"):
            if needle not in sh:
                bad(f"{name}: missing DAG input/cleanup guard: " + needle)
        if "for v in {config.out_dir}" in sh or "haplotypecaller/*/*.g.vcf.gz" in sh:
            bad(f"{name}: still globs GVCFs in shell instead of declared inputs")
        if not any("callset.json" in o for o in outputs(name)):
            bad(f"{name}: output must be the workspace callset.json")

    # ---- 9. Scatter merge CRAM/BAM mode ------------------------------------
    msh = shell("merge_index_samtools")
    for needle in (
            'if [ "{config.alignment_ext}" = "cram" ]; then',
            'MERGE_OUT=(-C --reference "$REF" -O cram,version=3.0)',
            'MERGE_OUT=(-O bam)',
            'samtools index "$OUT"',
            '[ -s "$IDX" ] || die "samtools index did not produce expected index $IDX'):
        if needle not in msh:
            bad("merge_index_samtools: missing BAM/CRAM selection or index check: " + needle)
    if msh.count("-O cram,version=3.0") != 1:
        bad("merge_index_samtools: CRAM option must appear only in the CRAM branch")

    # ---- 10. DeepVariant WES/WGS model -------------------------------------
    dsh = shell("deepvariant")
    for needle in (
            'if [ "{config.wes}" = "true" ]; then MODEL_TYPE=WES; else MODEL_TYPE=WGS; fi',
            '--model_type="$MODEL_TYPE"',
            "run_deepvariant did not produce required output"):
        if needle not in dsh:
            bad("deepvariant: missing dynamic model selection/validation: " + needle)
    if "--model_type=WGS" in dsh and 'MODEL_TYPE=WGS' not in dsh:
        bad("deepvariant: hard-coded --model_type=WGS remains")
    if "--model_type=WES" in dsh and 'MODEL_TYPE=WES' not in dsh:
        bad("deepvariant: hard-coded --model_type=WES remains")

    # ---- 11. MultiQC absolute config path ----------------------------------
    qsh = shell("multiqc")
    for needle in (
            'CONFIG=$(abspath "assets/multiqc_config.yml")',
            '[ -f "$CONFIG" ]',
            '--config "$CONFIG"',
            '[ -s "$OUT/multiqc_report.html" ]'):
        if needle not in qsh:
            bad("multiqc: missing absolute config/report guard: " + needle)
    if "--config ../assets/" in qsh:
        bad("multiqc: relative config path still used after cd")

    # ---- 12. Strict shell mode for every rule ------------------------------
    for r in wf.get("rules", []):
        sh = r.get("shell")
        if not sh:
            continue
        name = r["name"]
        if "set -euo pipefail" not in sh:
            bad(f"{name}: missing set -euo pipefail")
        if "set +e" in sh:
            bad(f"{name}: contains set +e")
        if "|| true" in sh or "|| :" in sh:
            bad(f"{name}: contains failure-masking || true/|| :")
        lines = [ln.strip() for ln in sh.splitlines()
                 if ln.strip() and not ln.strip().startswith("#")]
        if lines and re.match(r"^(rm|mkdir|touch)\b", lines[-1]):
            bad(f"{name}: shell ends with a masking command: {lines[-1]}")

    return errors


def mutation_self_tests(wf_text):
    failures = []

    def test_mutation(label, old, new):
        if old not in wf_text:
            failures.append(f"mutation setup failed (text not found): {label}")
            return
        mutated = wf_text.replace(old, new)
        if not check_workflow(mutated):
            failures.append("mutation self-test did not trip: " + label)

    test_mutation(
        "WES mosdepth declares regions again",
        "{sample}.md.per-base.bed.gz",
        "{sample}.md.regions.bed.gz")
    test_mutation(
        "FASTP unconditional adapter disabling",
        'if [ "{config.trim_fastq}" != "true" ]; then FASTP_OPTS="$FASTP_OPTS --disable_adapter_trimming"; fi',
        'FASTP_OPTS="$FASTP_OPTS --disable_adapter_trimming"')
    test_mutation(
        "FASTP unconditional split_by_lines",
        'if [ "{config.split_fastq}" -gt 0 ] 2>/dev/null; then FASTP_OPTS="$FASTP_OPTS --split_by_lines $(({config.split_fastq} * 4))"; fi',
        'FASTP_OPTS="$FASTP_OPTS --split_by_lines $(({config.split_fastq} * 4))"')
    test_mutation(
        "bam merge unbounded/unconfigured timeout",
        "WAIT_TIMEOUT={config.merge_wait_timeout}",
        "WAIT_TIMEOUT=999999999")
    test_mutation(
        "TIDDIT consumer old name",
        '/{experiment}_vs_{control}/{experiment}_vs_{control}.tiddit.normal.vcf',
        '/{experiment}_vs_{control}/{experiment}.tiddit.normal.vcf')
    test_mutation(
        "Strelka germline legacy output",
        "{sample}.strelka.genome.vcf.gz",
        "{sample}.strelka.genome.SNP.vcf.gz")
    test_mutation(
        "CNVkit leaves tumor-prefixed name",
        'mv "$src" "$SCRATCH/{experiment}_vs_{control}.${name}"',
        'mv "$src" "$SCRATCH/${name}"')
    test_mutation(
        "FilterMutectCalls wrong stats suffix",
        ".mutect2.filtered.vcf.gz.filteringStats.tsv",
        ".mutect2.filtered.stats")
    test_mutation(
        "FASTP zero-split normalization removed",
        'if [ ! -s "$SCRATCH/res/0001.{sample}-{config.lane}_R1.fastp.fastq.gz" ]',
        'if false; then')
    test_mutation(
        "GetPileupSummaries relative intermediates path",
        "{config.out_dir}/intermediates/variant_calling/mutect2",
        "intermediates/variant_calling/mutect2")
    test_mutation(
        "FilterMutectCalls relative contamination path",
        'CONTAM="{config.out_dir}/intermediates/variant_calling/mutect2/',
        'CONTAM="intermediates/variant_calling/mutect2/')
    test_mutation(
        "GetPileupSummaries missing --intervals",
        '--variant "$VARIANT" --intervals "$VARIANT"',
        '--variant "$VARIANT"')
    test_mutation(
        "FilterMutectCalls missing orientation priors",
        "--orientation-bias-artifact-priors {input[3]}",
        "--orientation-bias-artifact-priors")
    test_mutation(
        "GenomicsDB loses sample-list expansion",
        'variables = { sid = "config.samples_list" }',
        "variables = {}")
    test_mutation(
        "scatter merge always CRAM",
        'if [ "{config.alignment_ext}" = "cram" ]; then\n  MERGE_OUT=(-C --reference "$REF" -O cram,version=3.0)\nelse\n  MERGE_OUT=(-O bam)\nfi',
        'MERGE_OUT=(-C --reference "$REF" -O cram,version=3.0)')
    test_mutation(
        "DeepVariant hard-coded WGS model",
        '--model_type="$MODEL_TYPE"',
        "--model_type=WGS")
    test_mutation(
        "MultiQC relative config path",
        '--config "$CONFIG"',
        "--config ../assets/multiqc_config.yml")
    test_mutation(
        "strict shell removed from a rule",
        'shell = """\nset -euo pipefail\n',
        'shell = """\n')
    return failures


def main():
    wf_text = MAIN.read_text(encoding="utf-8")
    errors = check_workflow(wf_text)
    errors.extend(mutation_self_tests(wf_text))
    if errors:
        for e in errors:
            print("AUDIT-G1 CONTRACT FAIL:", e)
        return 1
    print("  audit G1 contract checks + 18 mutation self-tests PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())

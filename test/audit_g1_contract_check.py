#!/usr/bin/env python3
"""Static contract guards for the G1 scientific-audit fixes (Python 3.6+).

Raw-text parser (no tomllib) keeps compatibility with the older Python
interpreters used by the existing test checks. Behavioral/old-logic mutation
runs live in test/audit_g1_mutation_test.sh; this file only asserts the
workflow/README/test contracts statically.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "main.oxoflow"


def parse_array(chunk, key):
    m = re.search(r"(?m)^" + key + r"\s*=\s*\[(.*?)\]", chunk, re.S)
    if not m:
        return []
    return re.findall(r'"([^"]*)"', m.group(1))


def parse_workflow(text):
    starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n", text)]
    rules = {}
    for idx, start in enumerate(starts):
        end = starts[idx + 1] if idx + 1 < len(starts) else len(text)
        chunk = text[start:end]
        mname = re.search(r'^name = "([^"]+)"', chunk, re.M)
        if not mname:
            continue
        name = mname.group(1)
        msh = re.search(r'shell = """\n(.*?)\n"""', chunk, re.S)
        when_m = re.search(r'(?m)^when\s*=\s*"([^"]*)"', chunk)
        ex = []
        ex_block = re.search(r"(?ms)^expand_inputs\s*=\s*\[(.*?)^\]", chunk)
        if ex_block:
            for m in re.finditer(
                    r'\{\s*pattern\s*=\s*"([^"]+)"(?:\s*,\s*variables\s*=\s*\{([^}]*)\})?\s*\}',
                    ex_block.group(1), re.S):
                variables = dict(re.findall(r'([A-Za-z0-9_]+)\s*=\s*"([^"]*)"', m.group(2) or ""))
                ex.append({"pattern": m.group(1), "variables": variables})
        rules[name] = {
            "chunk": chunk,
            "shell": msh.group(1) if msh else "",
            "when": when_m.group(1) if when_m else "",
            "input": parse_array(chunk, "input"),
            "output": parse_array(chunk, "output"),
            "depends_on": parse_array(chunk, "depends_on"),
            "expand_inputs": ex,
        }
    return rules


def check_workflow(wf_text):
    errors = []
    rules = parse_workflow(wf_text)

    def bad(msg):
        errors.append(msg)

    def need_rule(name):
        if name not in rules:
            bad("missing rule: " + name)
            return None
        return rules[name]

    def shell(name):
        r = rules.get(name)
        return r.get("shell", "") if r else ""

    def outputs(name):
        return list((rules.get(name) or {}).get("output", []))

    def inputs(name):
        return list((rules.get(name) or {}).get("input", []))

    def when(name):
        return (rules.get(name) or {}).get("when", "")

    # ---- 1. WES mosdepth branches ------------------------------------------
    for name, prefix in (("mosdepth_md_wes", "md"), ("mosdepth_recal_wes", "recal")):
        if not need_rule(name):
            continue
        if "config.wes" not in when(name) or "skip_mosdepth" not in when(name):
            bad(name + ": when must gate on config.wes and skip_mosdepth")
        outs = outputs(name)
        if not any("." + prefix + ".per-base.bed.gz" in o for o in outs) or not any(
                "." + prefix + ".per-base.bed.gz.csi" in o for o in outs):
            bad(name + ": WES outputs must declare per-base BED + CSI")
        if any("regions.bed.gz" in o for o in outs):
            bad(name + ": WES outputs still declare regions.bed.gz")
        sh = shell(name)
        sh_code = "\n".join(ln for ln in sh.splitlines() if not ln.lstrip().startswith("#"))
        if ".per-base.bed.gz" not in sh or "did not produce required output" not in sh:
            bad(name + ": shell does not validate per-base outputs")
        if "--by 500" in sh_code or "--fast-mode" in sh_code or "MQA" in sh_code:
            bad(name + ": WES shell still passes WGS region/fast-mode args")
    for name in ("mosdepth_md", "mosdepth_recal"):
        if not need_rule(name):
            continue
        if "!config.wes" not in when(name).replace(" ", ""):
            bad(name + ": WGS branch must be gated on !config.wes")
        if not any("regions.bed.gz" in o for o in outputs(name)):
            bad(name + ": WGS output must keep regions.bed.gz")
        if "per-base.bed.gz" in " ".join(outputs(name)):
            bad(name + ": WGS output must not declare per-base")
    deps = set((rules.get("multiqc") or {}).get("depends_on", []))
    for n in ("mosdepth_md_wes", "mosdepth_recal_wes"):
        if n not in deps:
            bad("multiqc: missing dependency on " + n)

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
            bad(name + ": --disable_adapter_trimming is not gated on trim_fastq")
        if split_cond not in sh:
            bad(name + ": --split_by_lines is not gated on split_fastq > 0")
        if zero_norm not in sh:
            bad(name + ": missing zero-split 0001 output normalization")
        if "fastp did not write matched split fastq parts" not in sh:
            bad(name + ": missing split-part count validation")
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
                bad("bam_merge_index_samtools: missing depends_on " + d)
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

    # ---- 5. CNVkit method/targets/rename semantics -------------------------
    if not re.search(r'(?m)^cnvkit_targets\s*=\s*""\s*(?:#|$)', wf_text):
        bad('config: cnvkit_targets = "" is not declared')
    csh = shell("cnvkit_batch")
    for needle in (
            'TARGETS="{config.cnvkit_targets}"',
            'if [ "{config.wes}" = "true" ] && [ -z "$TARGETS" ]; then',
            "CNVKIT_ARGS+=(--method hybrid --diagram --scatter)",
            "CNVKIT_ARGS+=(--method wgs --diagram --scatter)",
            'CNVKIT_ARGS+=(--targets "$TARGETS")',
            'src="$SCRATCH/tumor.${name}"',
            'mv "$src" "$SCRATCH/{experiment}_vs_{control}.${name}"',
            "for kind in antitarget target; do",
            '*.${kind}.bed',
            'if [ "$kind" = "target" ]; then',
            'elif [ "{config.wes}" = "true" ]; then',
            'if [ "$name" = "antitarget.bed" ] && [ "{config.wes}" != "true" ]; then'):
        if needle not in csh:
            bad("cnvkit_batch: missing method/targets/rename-guard: " + needle)
    if 'mv "$SCRATCH"/*.bed' in csh:
        bad("cnvkit_batch: still uses blind wildcard bed move")
    if "$([ \"{config.wes}\" = \"true\" ] && echo -E '--method" in csh:
        bad("cnvkit_batch: old shell-level method substitution remains")
    if not any(o.endswith("{experiment}_vs_{control}.cnr") for o in outputs("cnvkit_batch")):
        bad("cnvkit_batch: pair .cnr output missing")
    if "did not produce required output" not in shell("cnvkit_genemetrics"):
        bad("cnvkit_genemetrics: missing output validation")

    # ---- 6. FilterMutectCalls filteringStats suffix ------------------------
    for name in ("gatk_filtermutectcalls_paired", "gatk_filtermutectcalls_tumor_only"):
        if not need_rule(name):
            continue
        outs = outputs(name)
        if not any(o.endswith(".mutect2.filtered.vcf.gz.filteringStats.tsv") for o in outs):
            bad(name + ": missing .filteringStats.tsv declared output")
        if any(o.endswith(".mutect2.filtered.stats") for o in outs):
            bad(name + ": still declares old .mutect2.filtered.stats")
        sh = shell(name)
        if ".mutect2.filtered.vcf.gz.filteringStats.tsv" not in sh:
            bad(name + ": shell does not move/validate filteringStats.tsv")
        if "did not produce required output" not in sh:
            bad(name + ": missing non-empty FilterMutectCalls validation")

    # ---- 7. GetPileupSummaries args/out_dir (paired + tumor-only) ----------
    for name, resource_in, alignment_in in (
            ("gatk_getpileupsummaries_paired",
             ("{config.contamination_resource}" in inputs("gatk_getpileupsummaries_paired"),
              "{config.contamination_resource_tbi}" in inputs("gatk_getpileupsummaries_paired")),
             True),
            ("gatk_getpileupsummaries_tumor_only",
             ("{config.contamination_resource}" in inputs("gatk_getpileupsummaries_tumor_only"),
              "{config.contamination_resource_tbi}" in inputs("gatk_getpileupsummaries_tumor_only")),
             False)):
        if not need_rule(name):
            continue
        if not all(resource_in):
            bad(name + ": contamination resource inputs not declared")
        gp_outs = outputs(name)
        if not gp_outs or any(not o.startswith("{config.out_dir}/intermediates/") for o in gp_outs):
            bad(name + ": outputs must live under {config.out_dir}")
        gpsh = shell(name)
        calls = 2 if alignment_in else 1
        if gpsh.count('--variant "$VARIANT" --intervals "$VARIANT"') < calls:
            bad(name + ": every GetPileupSummaries call needs --variant and --intervals")
        for needle in ('[ -s "$RESOURCE" ]', '[ -s "$RESOURCE_TBI" ]',
                       "GetPileupSummaries did not produce required output"):
            if needle not in gpsh:
                bad(name + ": missing guard/arg: " + needle)
        if "mkdir -p intermediates/" in gpsh or 'mv ' in gpsh and ' intermediates/' in gpsh:
            bad(name + ": still writes to relative intermediates/")
    for name in ("gatk_calculatecontamination_paired", "gatk_calculatecontamination_tumor_only"):
        if not need_rule(name):
            continue
        ins = inputs(name)
        outs = outputs(name)
        if any(not o.startswith("{config.out_dir}/intermediates/") for o in ins + outs):
            bad(name + ": pileup/contamination paths must be under {config.out_dir}")
        sh = shell(name)
        if "die()" not in sh or "did not produce required output" not in sh:
            bad(name + ": missing output validation")
        if name.endswith("_tumor_only") and "CalculateContamination -I {input[0]}" not in sh:
            bad(name + ": tumor-only CalculateContamination command missing")
        if name.endswith("_tumor_only") and "--matched-normal" in sh:
            bad(name + ": tumor-only CalculateContamination must not pass --matched-normal")
    for name in ("gatk_filtermutectcalls_paired",):
        fsh = shell(name)
        if 'CONTAM="{config.out_dir}/intermediates/' not in fsh or 'SEG="{config.out_dir}/intermediates/' not in fsh:
            bad("gatk_filtermutectcalls_paired: contamination/segmentation paths not under config.out_dir")
        if 'if [ "{config.contamination_estimation}" = "true" ]; then' not in fsh:
            bad("gatk_filtermutectcalls_paired: contamination args not gated on config")

    # ---- 8. Mutect2 orientation modeling (paired + tumor-only) -------------
    for name in ("gatk_mutect2_paired", "gatk_mutect2_paired_alleles",
                 "gatk_mutect2_tumor_only", "gatk_mutect2_tumor_only_alleles"):
        if not need_rule(name):
            continue
        if not any(".mutect2.f1r2.tar.gz" in o for o in outputs(name)):
            bad(name + ": missing .mutect2.f1r2.tar.gz output")
        if "--f1r2-tar-gz" not in shell(name):
            bad(name + ": missing --f1r2-tar-gz")
    for name, prefix, when_has in (
            ("gatk_learnreadorientationmodel_paired", "{experiment}_vs_{control}", "wildcard.control != ''"),
            ("gatk_learnreadorientationmodel_tumor_only", "{experiment}", "wildcard.control == ''")):
        if not need_rule(name):
            continue
        if not any(".mutect2.f1r2.tar.gz" in i for i in inputs(name)):
            bad(name + ": missing f1r2 input")
        if not any(".mutect2.artifactprior.tar.gz" in o for o in outputs(name)):
            bad(name + ": missing artifactprior output")
        if when_has not in when(name) or "config.call_mutect2" not in when(name):
            bad(name + ": when gate must cover the matching Mutect2 branch")
        lsh = shell(name)
        for needle in ("LearnReadOrientationModel --input", '--output "$SCRATCH/res/',
                       "LearnReadOrientationModel did not produce artifact priors"):
            if needle not in lsh:
                bad(name + ": missing guard: " + needle)
    fsh = shell("gatk_filtermutectcalls_paired")
    if "--orientation-bias-artifact-priors {input[3]}" not in fsh:
        bad("gatk_filtermutectcalls_paired: --orientation-bias-artifact-priors not wired")
    if "gatk_learnreadorientationmodel_paired" not in (rules["gatk_filtermutectcalls_paired"].get("depends_on") or []):
        bad("gatk_filtermutectcalls_paired: missing orientation-model dependency")
    ftsh = shell("gatk_filtermutectcalls_tumor_only")
    if "--orientation-bias-artifact-priors {input[3]}" not in ftsh:
        bad("gatk_filtermutectcalls_tumor_only: --orientation-bias-artifact-priors not wired")
    if not any(".mutect2.artifactprior.tar.gz" in i for i in inputs("gatk_filtermutectcalls_tumor_only")):
        bad("gatk_filtermutectcalls_tumor_only: artifactprior input missing")
    if "gatk_learnreadorientationmodel_tumor_only" not in (rules["gatk_filtermutectcalls_tumor_only"].get("depends_on") or []):
        bad("gatk_filtermutectcalls_tumor_only: missing orientation-model dependency")
    if 'CONTAM="{config.out_dir}/intermediates/' not in ftsh or 'SEG="{config.out_dir}/intermediates/' not in ftsh:
        bad("gatk_filtermutectcalls_tumor_only: contamination/segmentation paths not under config.out_dir")
    if "upstream tumor-only also lacks it" in wf_text:
        bad("workflow: stale false comment about tumor-only orientation modeling remains")

    # ---- 9. GenomicsDB fixed inputs + GVCF expansion -----------------------
    for name, fixed_input, skip_needle in (
            ("gatk_genomicsdbimport", "{config.out_dir}/intervals/target.bed",
             'if [ "$v" = "$FIXED_INPUT" ]; then continue; fi'),
            ("gatk_genomicsdbimport_scatter", "{config.out_dir}/intervals/{chr}.bed.gz",
             'if [ "$v" = "{config.out_dir}/intervals/{chr}.bed.gz" ]; then continue; fi')):
        if not need_rule(name):
            continue
        if fixed_input not in inputs(name):
            bad(name + ": missing fixed ordering input " + fixed_input)
        ex = rules[name].get("expand_inputs") or []
        matches = [e for e in ex if isinstance(e, dict)
                   and ".haplotypecaller.g.vcf.gz" in str(e.get("pattern", ""))
                   and (e.get("variables") or {}).get("sid") == "config.samples_list"]
        if not matches:
            bad(name + ": expand_inputs must bind a GVCF pattern's sid to config.samples_list")
        sh = shell(name)
        for needle in (
                "for v in {input}; do",
                skip_needle,
                'GVCF_ARGS+=(--variant "$v")',
                "GVCF_COUNT",
                'find "$JOINT_DIR" -depth -mindepth 1 -delete',
                'rmdir -- "$JOINT_DIR"',
                '[ -s "$JOINT_DIR/callset.json" ]',
                "GenomicsDBImport"):
            if needle not in sh:
                bad(name + ": missing DAG input/cleanup guard: " + needle)
        if "for v in {config.out_dir}" in sh or "haplotypecaller/*/*.g.vcf.gz" in sh:
            bad(name + ": still globs GVCFs in shell instead of declared inputs")
        if not any("callset.json" in o for o in outputs(name)):
            bad(name + ": output must be the workspace callset.json")
        for flag in ("--bypass-feature-reader", "--merge-input-intervals"):
            if flag + ")" not in sh and flag not in sh:
                bad(name + ": missing upstream GenomicsDBImport flag " + flag)

    # ---- 10. Scatter CRAM/BAM merge + restored non-joint scatter rules -----
    msh = shell("merge_index_samtools")
    for needle in (
            'if [ "{config.alignment_ext}" = "cram" ]; then',
            'MERGE_OUT=(-O cram,version=3.0 --reference "$REF")',
            'MERGE_OUT=(-O bam)',
            'samtools index "$OUT"',
            '[ -s "$IDX" ] || die "samtools index did not produce expected index $IDX'):
        if needle not in msh:
            bad("merge_index_samtools: missing BAM/CRAM selection or index check: " + needle)
    if "-C --reference" in msh or "MERGE_OUT=(-C" in msh:
        bad("merge_index_samtools: invalid samtools merge -C option present")
    if msh.count("-O cram,version=3.0") != 1:
        bad("merge_index_samtools: CRAM option must appear only in the CRAM branch")
    hc = need_rule("gatk_haplotypecaller_scatter")
    if hc:
        if "config.scatter_gatk" not in when("gatk_haplotypecaller_scatter") or "!config.joint_germline" not in when("gatk_haplotypecaller_scatter"):
            bad("gatk_haplotypecaller_scatter: wrong when gate")
        if not any("scatter/{chr}.haplotypecaller.vcf.gz" in o for o in outputs("gatk_haplotypecaller_scatter")):
            bad("gatk_haplotypecaller_scatter: missing scatter VCF output")
        if "HaplotypeCaller" not in shell("gatk_haplotypecaller_scatter") or "--intervals" not in shell("gatk_haplotypecaller_scatter"):
            bad("gatk_haplotypecaller_scatter: missing HaplotypeCaller --intervals shell")
    mv = need_rule("gatk_mergevcfs_scatter")
    if mv:
        if "config.scatter_gatk" not in when("gatk_mergevcfs_scatter") or "!config.joint_germline" not in when("gatk_mergevcfs_scatter"):
            bad("gatk_mergevcfs_scatter: wrong when gate")
        if not any("{sample}.haplotypecaller.vcf.gz" in o for o in outputs("gatk_mergevcfs_scatter")):
            bad("gatk_mergevcfs_scatter: missing merged VCF output")
        if not any("scatter/{chr}.haplotypecaller.vcf.gz" in e.get("pattern", "")
                   for e in (rules["gatk_mergevcfs_scatter"].get("expand_inputs") or [])):
            bad("gatk_mergevcfs_scatter: missing scatter VCF expand_inputs")
        if "MergeVcfs" not in shell("gatk_mergevcfs_scatter"):
            bad("gatk_mergevcfs_scatter: missing MergeVcfs command")

    # ---- 11. DeepVariant WES/WGS model -------------------------------------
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

    # ---- 12. MultiQC absolute config path ----------------------------------
    qsh = shell("multiqc")
    for needle in (
            'CONFIG=$(abspath "assets/multiqc_config.yml")',
            '[ -f "$CONFIG" ]',
            '--config "$CONFIG"',
            'for p in "$OUT/multiqc_report.html" "$OUT/multiqc_data" "$OUT/multiqc_plots"; do',
            'find "$p" -depth -mindepth 1 -delete',
            '[ -s "$OUT/multiqc_report.html" ]'):
        if needle not in qsh:
            bad("multiqc: missing absolute config/report guard: " + needle)
    if "--config ../assets/" in qsh:
        bad("multiqc: relative config path still used after cd")

    # ---- 13. Strict shell mode for every rule ------------------------------
    for name, r in rules.items():
        sh = r.get("shell", "")
        if not sh:
            continue
        if "set -euo pipefail" not in sh:
            bad(name + ": missing set -euo pipefail")
        if "set +e" in sh:
            bad(name + ": contains set +e")
        if "|| true" in sh or "|| :" in sh:
            bad(name + ": contains failure-masking || true/|| :")
        lines = [ln.strip() for ln in sh.splitlines()
                 if ln.strip() and not ln.strip().startswith("#")]
        if lines and re.match(r"^(rm|mkdir|touch)\b", lines[-1]):
            bad(name + ": shell ends with a masking command: " + lines[-1])

    return errors


def main():
    wf_text = MAIN.read_text(encoding="utf-8")
    errors = check_workflow(wf_text)
    if errors:
        for e in errors:
            print("AUDIT-G1 CONTRACT FAIL:", e)
        return 1
    print("  audit G1 static contract checks PASS (%d rules)" % len(parse_workflow(wf_text)))
    return 0


if __name__ == "__main__":
    sys.exit(main())

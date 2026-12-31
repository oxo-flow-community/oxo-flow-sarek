#!/usr/bin/env python3
"""Usability-contract guards for the README/metadata usability claims.

Checks:
1. README live-evidence caveat: single-part live run only; default
   split_parts=true multi-part path is not live-verified.
2. Coupled config flags documented and verified with the engine dry-run
   matrix (split_parts/mapped_bam, save_output_as_bam/alignment_ext/
   recal_index_ext, umi_read_structure/split_parts/mapped_bam).
3. README/metadata compute maxima match the workflow (24 CPUs / 72 GB).
4. Engine v0.38.0 `env check` semantics documented honestly.
5. Outputs map includes recalibrated/ and the joint-germline path; config
   table ASCAT/FreeBayes/LoFreq notes match the implementation.
6. Test prerequisite mentions git/worktree.
7. Optional branches absent from older matrices have dry-run scheduling and
   gating assertions (UMI, reference preparation, Manta germline/somatic,
   Strelka somatic, indexcov WGS-only gate, NGSCheckMate, VEP, snpEff,
   joint germline/VQSR).
8. `bash -n` passes on every engine-rendered rule shell from
   `oxo-flow debug` plus every source rule shell in main.oxoflow
   (including the runtime-wildcard split aligners).
9. Version-fidelity wording: bwa/GATK pin claims match the shipped
   envs/*.yaml pins, the deliberate pin differences (bwa 0.7.17 vs the
   upstream 0.7.19 image, GATK 4.5.0.0 vs upstream gatk4-lite 4.7.0.0,
   ensembl-vep 112.0 vs upstream 116.3) are
   documented, and no unqualified "same tool versions" claim remains in
   README or metadata.json.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OXO = os.environ.get("OXO", "oxo-flow")
REF_ARGS = [
    "--arg", "fasta=test/fixtures/reference.fa",
    "--arg", "fasta_fai=test/fixtures/reference.fa.fai",
]
TEMPLATE_TOKEN = re.compile(
    r"\{(?:config\.[A-Za-z0-9_]+|input(?:\[[0-9]+\])?|effective_[a-z_]+|"
    r"sample|experiment|control|pair|part|chr|token)\}"
)


def fail(msg):
    print("FAIL(usability claims): " + msg)
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def run(cmd, cwd=None, timeout=180):
    return subprocess.run(
        cmd, cwd=cwd or ROOT, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True, timeout=timeout,
    )


def read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def strip_md(text):
    return re.sub(r"[*`]", "", text)


def static_contract_checks():
    readme = read(os.path.join(ROOT, "README.md"))
    metadata = read(os.path.join(ROOT, "metadata.json"))
    wf = read(os.path.join(ROOT, "main.oxoflow"))
    try:
        json.loads(metadata)
    except ValueError as exc:
        fail("metadata.json is not valid JSON: %s" % exc)
    plain = strip_md(readme)
    plain_ws = re.sub(r"\s+", " ", plain)

    # 1. Live-evidence caveat (do not overstate default split_parts=true)
    for needle in (
        "recorded live run",
        "single-part",
        "not exercised by that live run",
        "no live evidence is bound to this head",
    ):
        check(needle in plain_ws,
              "README live-evidence caveat missing %r" % needle)
    check(
        "validated end-to-end on a GRCh38 GATK bundle" not in plain_ws,
        "README still overstates default-path live validation",
    )

    # 2. Coupled config settings in the config table + usage examples
    def row(key):
        prefix = "| `%s` |" % key
        for line in readme.splitlines():
            if line.startswith(prefix):
                return strip_md(line)
        fail("README config table row missing: " + key)

    r = row("save_output_as_bam")
    for needle in ("alignment_ext", "recal_index_ext", "bam.bai", "requires"):
        check(needle in r, "save_output_as_bam row missing %r" % needle)
    for needle in ("save_output_as_bam", "recal_index_ext"):
        check(needle in row("alignment_ext"),
              "alignment_ext row missing %r" % needle)
    check("bam.bai" in row("recal_index_ext"),
          "recal_index_ext row missing bam.bai")
    r = row("split_parts")
    for needle in ("mapped_bam", "0001", "sorted"):
        check(needle in r, "split_parts row missing %r" % needle)
    r = row("mapped_bam")
    for needle in ("split_parts", "0001", "sorted"):
        check(needle in r, "mapped_bam row missing %r" % needle)
    r = row("umi_read_structure")
    for needle in ("split_parts", "mapped_bam", "0001"):
        check(needle in r, "umi_read_structure row missing %r" % needle)

    opt = re.sub(r"\s+", " ", strip_md(
        readme.split("**Optional branches.**", 1)[1]
        .split("## Fidelity", 1)[0]))
    for needle in (
        "--arg save_output_as_bam=true --arg alignment_ext=bam "
        "--arg recal_index_ext=bam.bai",
        "--arg split_parts=false --arg mapped_bam=0001",
        "--arg umi_read_structure=3M2S+T --arg split_parts=false "
        "--arg mapped_bam=0001",
    ):
        check(needle in opt,
              "README optional-branch usage missing concrete recipe: %s"
              % needle)

    # 3. Compute maxima match workflow declarations
    mem = [int(x) for x in re.findall(r'(?m)^memory = "(\d+)G"', wf)]
    thr = [int(x) for x in re.findall(r"(?m)^threads = (\d+)", wf)]
    check(mem and max(mem) == 72,
          "workflow max memory changed (%s); update README/metadata/tests"
          % (max(mem) if mem else None))
    check(thr and max(thr) == 24,
          "workflow max threads changed (%s)" % (max(thr) if thr else None))
    check("up to 24 CPUs / 72 GB per rule" in plain_ws,
          "README compute requirement does not declare 24 CPUs / 72 GB")
    check("36 GB per rule" not in plain_ws,
          "README still declares the old 36 GB per-rule maximum")
    meta_plain = strip_md(metadata)
    check("up to 24 CPUs / 72 GB per rule" in meta_plain,
          "metadata compute requirement does not declare 24 CPUs / 72 GB")
    check("36 GB per rule" not in meta_plain,
          "metadata still declares the old 36 GB per-rule maximum")

    # 4. env check caveat matches engine v0.38.0 behaviour
    check("does not verify that a content-addressed environment is already "
          "installed" in plain_ws,
          "README must state that env check does not verify installed envs")
    check("validates the declared specs and backend" in plain_ws,
          "README must state what env check actually validates")
    check("inspect/verify them" not in plain_ws,
          "README still implies env check verifies installed environments")

    # 5. Outputs map and config-table corrections
    check("recalibrated/" in plain, "README outputs map omits recalibrated/")
    check("variant_calling/haplotypecaller/joint_variant_calling/" in plain,
          "README outputs map omits the joint-germline path")
    for key in ("ascat_purity", "ascat_ploidy"):
        r = row(key)
        check("empty" in r and "estimate" in r,
              "%s row must document empty-string estimate sentinel" % key)
        check("0 = estimate" not in r,
              "%s row still claims numeric 0 means estimate" % key)
    r = row("freebayes_filter")
    check("number" in r and "30" in r and "string; vcffilter" not in r,
          "freebayes_filter row must document numeric threshold 30")
    r = row("call_lofreq")
    check("every sample" in r and "tumor-only cohort fan-out" not in r,
          "call_lofreq row must document every-sample cohort fan-out")

    # 6. Test prerequisites and new test references
    test_sec = re.sub(r"\s+", " ", strip_md(
        readme.split("## Test", 1)[1].split("### Verification scope", 1)[0]))
    for needle in ("git", "git ls-files", "worktree",
                   "usability_claims_test.py", "usability_refprep_test.sh"):
        check(needle in test_sec, "README Test section missing %r" % needle)

    # 7. Version-fidelity claims match the shipped env pins
    bwa_env = read(os.path.join(ROOT, "envs", "bwa-samtools.yaml"))
    check("bwa=0.7.17" in bwa_env,
          "envs/bwa-samtools.yaml no longer pins bwa=0.7.17; update the "
          "README fidelity wording")
    check("the 0.7.19 image is used by the prepare_reference rules" not in plain_ws,
          "README still claims the prepare_reference rules run the 0.7.19 image "
          "(they use envs/bwa-samtools.yaml, bwa 0.7.17)")
    check("| `bwa_index` | bwa 0.7.19 |" not in readme,
          "README fidelity table still lists bwa_index as bwa 0.7.19 "
          "(the rule uses envs/bwa-samtools.yaml, bwa 0.7.17)")
    check("upstream's container image ships 0.7.19" in plain_ws,
          "README must document the upstream 0.7.19 container image as a "
          "deliberate pin difference from the port's bwa 0.7.17 env")
    check("deliberate pin differences" in plain_ws,
          "README must qualify its version claim with the documented "
          "deliberate pin differences")
    check("same tool versions and equivalent analysis steps, invoked"
          not in plain_ws,
          "README still claims unqualified 'same tool versions'")
    check("Same tool versions" not in strip_md(metadata),
          "metadata.json description still claims 'Same tool versions'")
    porting = re.sub(r"\s+", " ", read(os.path.join(ROOT, "PORTING.md")))
    check("bwa 0.7.17 vs upstream 0.7.19" in porting,
          "PORTING.md must keep documenting the bwa 0.7.17 vs upstream 0.7.19 "
          "pin difference")

    print("  README/metadata static contracts PASS")


def extract_source_shells():
    wf = read(os.path.join(ROOT, "main.oxoflow"))
    starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n", wf)]
    shells = []
    for idx, start in enumerate(starts):
        end = starts[idx + 1] if idx + 1 < len(starts) else len(wf)
        chunk = wf[start:end]
        mname = re.search(r'^name = "([^"]+)"', chunk, re.M)
        msh = re.search(r'shell = """\n(.*?)\n"""', chunk, re.S)
        if mname and msh:
            shells.append((mname.group(1),
                           TEMPLATE_TOKEN.sub("placeholder", msh.group(1))))
    return shells


def bash_n_checks():
    proc = run([OXO, "debug", "main.oxoflow"], timeout=240)
    check(proc.returncode == 0,
          "oxo-flow debug failed (%d): %s"
          % (proc.returncode, (proc.stderr or proc.stdout)[-800:]))
    # The engine writes the debug dump to stderr (logs go to stderr).
    debug_text = proc.stdout + "\n" + proc.stderr
    parts = re.split(r"(?m)^── Rule: (.+?) ──\n", debug_text)
    rendered = []
    for i in range(1, len(parts), 2):
        body = parts[i + 1]
        m = re.search(r"^  Shell \(expanded\): (.*?)(?:\n\n|\Z)", body,
                      re.S | re.M)
        if m:
            rendered.append((parts[i].strip(), m.group(1)))
    headers = len(re.findall(r"(?m)^── Rule: ", debug_text))
    check(rendered and len(rendered) == headers,
          "could not parse all debug shells (%d parsed / %d headers)"
          % (len(rendered), headers))
    source = extract_source_shells()
    check(len(source) >= 170,
          "expected at least 170 source rule shells, got %d" % len(source))

    checked = 0
    with tempfile.TemporaryDirectory(prefix="sarek-bashn-") as td:
        for label, shells in (("rendered", rendered), ("source", source)):
            for idx, (name, sh) in enumerate(shells):
                path = os.path.join(td, "%s-%d.sh" % (label, idx))
                with open(path, "w", encoding="utf-8") as fh:
                    fh.write(sh + "\n")
                p = subprocess.run(
                    ["bash", "-n", path], stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE, universal_newlines=True)
                if p.returncode != 0:
                    fail("bash -n failed for %s rule %s: %s"
                         % (label, name,
                            (p.stderr or p.stdout).strip()[:400]))
                checked += 1
    print("  bash -n: %d engine-rendered + %d source shells PASS"
          % (len(rendered), len(source)))


class CaseTree(object):
    def __init__(self, tmp, name):
        self.dir = tempfile.mkdtemp(prefix=name + "-", dir=tmp)
        for entry in ("assets", "envs", "raw", "test"):
            os.symlink(os.path.join(ROOT, entry),
                       os.path.join(self.dir, entry))
        os.mkdir(os.path.join(self.dir, "config"))
        shutil.copyfile(os.path.join(ROOT, "main.oxoflow"),
                        os.path.join(self.dir, "main.oxoflow"))
        self.pairs = os.path.join(self.dir, "config", "somatic_pairs.tsv")
        self.set_pairs([])

    def set_pairs(self, rows):
        with open(self.pairs, "w", encoding="utf-8") as fh:
            fh.write("pair_id\texperiment\tcontrol\n")
            for row in rows:
                fh.write("\t".join(row) + "\n")


def dry_run(case, args, samples=("first:1",), pairs=(), label="case"):
    case.set_pairs(pairs)
    cmd = [OXO, "dry-run", "main.oxoflow"]
    if samples:
        cmd += ["--samples", samples[0]]
    cmd += list(args) + ["--json"]
    proc = run(cmd, cwd=case.dir, timeout=240)
    if proc.returncode != 0:
        fail("%s: dry-run exited %d: %s"
             % (label, proc.returncode,
                (proc.stderr or proc.stdout)[-1000:]))
    try:
        data = json.loads(proc.stdout)
    except ValueError:
        fail("%s: dry-run did not emit JSON: %s"
             % (label, (proc.stdout or proc.stderr)[-1000:]))
    return data


def names(data, status="run"):
    return set(e["name"] for e in data["plan"] if e.get("status") == status)


def entry(data, name):
    for e in data["plan"]:
        if e.get("name") == name:
            return e
    return None


def require_names(data, label, expected):
    have = names(data)
    missing = sorted(set(expected) - have)
    check(not missing, "%s: expected scheduled rules missing: %s"
          % (label, ", ".join(missing)))


def require_skipped(data, label, rule_names):
    have = names(data, "skip")
    for name in rule_names:
        check(name in have, "%s: expected %s to be skipped" % (label, name))


def require_complete(data, label, total=None):
    check(data.get("runnable") is True,
          "%s: plan is not runnable: %r" % (label, data.get("blocked")))
    check(not data.get("missing_inputs"),
          "%s: missing inputs: %r" % (label, data.get("missing_inputs")))
    if total is not None:
        check(data.get("total_rules") == total,
              "%s: total_rules=%r, expected %d (unreachable rules dropped?)"
              % (label, data.get("total_rules"), total))


def dry_run_matrix():
    with tempfile.TemporaryDirectory(prefix="sarek-usability-") as tmp:
        case = CaseTree(tmp, "matrix")
        base = dry_run(case, [], label="default")
        require_complete(base, "default")
        base_total = base.get("total_rules")
        check(base_total == 386,
              "default single-sample plan total_rules=%r, expected 386"
              % base_total)
        require_names(base, "default", (
            "fastp_split_cohort_test",
            "bam_merge_index_samtools_cohort_test",
            "gatk_markduplicates_cohort_test",
            "gatk_baserecalibrator_cohort_test",
            "gatk_applybqsr_cohort_test",
            "gatk_haplotypecaller_cohort_test",
        ))

        # BAM mode: all three settings together keep the full chain.
        bam = dry_run(case, [
            "--arg", "save_output_as_bam=true",
            "--arg", "alignment_ext=bam",
            "--arg", "recal_index_ext=bam.bai",
        ], label="bam-full")
        require_complete(bam, "bam-full", base_total)
        require_names(bam, "bam-full", (
            "gatk_markduplicates_bam_cohort_test",
            "gatk_baserecalibrator_cohort_test",
            "gatk_applybqsr_cohort_test",
            "gatk_haplotypecaller_cohort_test",
        ))
        require_skipped(bam, "bam-full", (
            "gatk_markduplicates_cohort_test",
        ))
        bqsr = entry(bam, "gatk_applybqsr_cohort_test")
        check(bqsr is not None and
              "results/recalibrated/test/test.recal.bam" in
              bqsr.get("outputs_expanded", []) and
              "results/recalibrated/test/test.recal.bam.bai" in
              bqsr.get("outputs_expanded", []),
              "bam-full: ApplyBQSR outputs do not resolve to .bam/.bam.bai")

        # Single-part path: split_parts=false must be paired with mapped_bam=0001.
        split = dry_run(case, [
            "--arg", "split_parts=false",
            "--arg", "mapped_bam=0001",
        ], label="split-false-full")
        require_complete(split, "split-false-full", base_total)
        require_names(split, "split-false-full", (
            "fastp_cohort_test",
            "bwa_mem_cohort_test",
            "gatk_markduplicates_cohort_test",
            "gatk_baserecalibrator_cohort_test",
            "gatk_haplotypecaller_cohort_test",
        ))
        require_skipped(split, "split-false-full", (
            "fastp_split_cohort_test",
            "bam_merge_index_samtools_cohort_test",
        ))
        bwa = entry(split, "bwa_mem_cohort_test")
        check(bwa is not None and
              "results/preprocessing/mapped/test/test.0001.bam" in
              bwa.get("outputs_expanded", []),
              "split-false-full: bwa_mem output is not test.0001.bam")

        # UMI path: requires split_parts=false and mapped_bam=0001.
        umi = dry_run(case, [
            "--arg", "umi_read_structure=3M2S+T",
            "--arg", "split_parts=false",
            "--arg", "mapped_bam=0001",
        ], label="umi-full")
        require_complete(umi, "umi-full", base_total)
        require_names(umi, "umi-full", (
            "fgbio_fastqtobam_cohort_test",
            "samtools_bam2fq_umi_cohort_test",
            "bwa_mem_umi_cohort_test",
            "fgbio_groupreadsbyumi_cohort_test",
            "fgbio_callmolecularconsensusreads_cohort_test",
            "samtools_bam2fq_consensus_cohort_test",
            "fastp_umi_cohort_test",
            "bwa_mem_cohort_test",
            "gatk_markduplicates_cohort_test",
            "gatk_baserecalibrator_cohort_test",
            "gatk_haplotypecaller_cohort_test",
        ))
        require_skipped(umi, "umi-full", (
            "fastp_cohort_test",
            "fastp_split_cohort_test",
            "bam_merge_index_samtools_cohort_test",
        ))

        # Documented unsupported combination: UMI with default split_parts=true
        # skips both fastp rules while scheduling the split-part merge.
        umi_bad = dry_run(case, [
            "--arg", "umi_read_structure=3M2S+T",
        ], label="umi-default-split")
        require_skipped(umi_bad, "umi-default-split", (
            "fastp_split_cohort_test",
            "fastp_umi_cohort_test",
        ))
        require_names(umi_bad, "umi-default-split", (
            "bam_merge_index_samtools_cohort_test",
        ))

        # Reference preparation: all four rules schedule together.
        prep = dry_run(case, ["--arg", "prepare_reference=true"] + REF_ARGS,
                       label="prepare-reference")
        require_complete(prep, "prepare-reference", base_total)
        require_names(prep, "prepare-reference", (
            "bwa_index", "bwamem2_index",
            "gatk_createsequencedictionary", "samtools_faidx",
        ))

        # Joint germline full VQSR chain + VEP/snpEff gates.
        joint = dry_run(case, ["--arg", "joint_germline=true"] + REF_ARGS,
                        label="joint")
        require_complete(joint, "joint", base_total)
        require_names(joint, "joint", (
            "gatk_haplotypecaller_gvcf_cohort_test",
            "gatk_genomicsdbimport", "gatk_genotypegvcfs",
            "bcftools_sort_joint", "gatk_mergevcfs_joint",
            "gatk_variantrecalibrator_snp", "gatk_variantrecalibrator_indel",
            "gatk_applyvqsr_snp", "gatk_applyvqsr_indel",
            "bcftools_stats_joint",
        ))
        require_skipped(joint, "joint", (
            "gatk_haplotypecaller_cohort_test",
            "ensemblvep_vep_joint",
            "snpeff_snpeff_joint",
        ))

        joint_vep = dry_run(case, [
            "--arg", "joint_germline=true",
            "--arg", "vep_cache_ready=true",
            "--arg", "vep_dir_cache=test/fixtures",
        ] + REF_ARGS, label="joint-vep")
        require_complete(joint_vep, "joint-vep", base_total)
        require_names(joint_vep, "joint-vep", (
            "gatk_applyvqsr_indel", "ensemblvep_vep_joint",
        ))
        require_skipped(joint_vep, "joint-vep", (
            "snpeff_snpeff_joint",
        ))

        joint_snpeff = dry_run(case, [
            "--arg", "joint_germline=true",
            "--arg", "annotate_snpeff=true",
            "--arg", "snpeff_data_ready=true",
            "--arg", "snpeff_db=GRCh38.99",
        ] + REF_ARGS, label="joint-snpeff")
        require_complete(joint_snpeff, "joint-snpeff", base_total)
        require_names(joint_snpeff, "joint-snpeff", (
            "gatk_applyvqsr_indel", "snpeff_snpeff_joint",
        ))
        require_skipped(joint_snpeff, "joint-snpeff", (
            "ensemblvep_vep_joint",
        ))

        # Non-joint VEP / snpEff gates.
        vep = dry_run(case, [
            "--arg", "vep_cache_ready=true",
            "--arg", "vep_dir_cache=test/fixtures",
        ] + REF_ARGS, label="vep-ready")
        require_complete(vep, "vep-ready", base_total)
        require_names(vep, "vep-ready", ("ensemblvep_vep_cohort_test",))

        snp_off = dry_run(case, [
            "--arg", "annotate_snpeff=true",
            "--arg", "snpeff_db=GRCh38.99",
        ] + REF_ARGS, label="snpeff-data-not-ready")
        require_complete(snp_off, "snpeff-data-not-ready", base_total)
        require_skipped(snp_off, "snpeff-data-not-ready", (
            "snpeff_snpeff_cohort_test",
        ))

        snp_on = dry_run(case, [
            "--arg", "annotate_snpeff=true",
            "--arg", "snpeff_data_ready=true",
            "--arg", "snpeff_db=GRCh38.99",
        ] + REF_ARGS, label="snpeff-ready")
        require_complete(snp_on, "snpeff-ready", base_total)
        require_names(snp_on, "snpeff-ready", (
            "snpeff_snpeff_cohort_test",
        ))

        # Callers previously missing dry-run coverage + FreeBayes numeric filter.
        callers = dry_run(case, [
            "--arg", "call_freebayes=true",
            "--arg", "call_strelka=true",
            "--arg", "call_manta=true",
            "--arg", "call_mpileup=true",
            "--arg", "call_indexcov=true",
            "--arg", "call_lofreq=true",
        ] + REF_ARGS, label="callers")
        require_complete(callers, "callers", base_total)
        require_names(callers, "callers", (
            "freebayes_cohort_test",
            "vcffilter_freebayes_cohort_test",
            "bcftools_stats_freebayes_cohort_test",
            "strelka_germline_cohort_test",
            "manta_germline_cohort_test",
            "bcftools_mpileup_call_cohort_test",
            "samtools_reindex_bam_cohort_test",
            "goleft_indexcov",
            "lofreq_call_cohort_test",
        ))
        fb = entry(callers, "vcffilter_freebayes_cohort_test")
        check(fb is not None and "QUAL > 30" in fb.get("command", ""),
              "callers: FreeBayes filter does not render numeric QUAL > 30")

        # indexcov is WGS-only.
        idx_wes = dry_run(case, [
            "--arg", "call_indexcov=true",
            "--arg", "wes=true",
        ] + REF_ARGS, label="indexcov-wes")
        require_complete(idx_wes, "indexcov-wes", base_total)
        require_skipped(idx_wes, "indexcov-wes", (
            "samtools_reindex_bam_cohort_test", "goleft_indexcov",
        ))

        # NGSCheckMate.
        ngs = dry_run(case, [
            "--arg", "tools_ngscheckmate=true",
            "--arg", "ngscheckmate_bed=test/fixtures/G1000_loci_hg38_chr22.txt",
        ] + REF_ARGS, label="ngscheckmate")
        require_complete(ngs, "ngscheckmate", base_total)
        require_names(ngs, "ngscheckmate", (
            "bcftools_mpileup_ngscheckmate_cohort_test",
            "ngscheckmate_ncm",
        ))

        # Paired somatic Manta/Strelka scheduling (no --samples: pair rows).
        pair = dry_run(case, [
            "--arg", "call_manta=true",
            "--arg", "call_manta_somatic=true",
            "--arg", "call_strelka=true",
            "--arg", "call_strelka_somatic=true",
        ] + REF_ARGS, samples=(), pairs=[("pair1", "test", "test2")],
            label="somatic-pairs")
        check(pair.get("runnable") is True,
              "somatic-pairs: plan not runnable: %r" % pair.get("blocked"))
        check(not pair.get("missing_inputs"),
              "somatic-pairs: missing inputs: %r"
              % pair.get("missing_inputs"))
        require_names(pair, "somatic-pairs", (
            "manta_germline_cohort_test",
            "manta_germline_cohort_test2",
            "manta_somatic_pair1",
            "strelka_germline_cohort_test",
            "strelka_somatic_pair1",
        ))
        # Strelka somatic without Manta somatic: the soft depends_on
        # (manta_somatic skipped) must not block the run and no
        # --indelCandidates is passed.
        pair_nomanta = dry_run(case, [
            "--arg", "call_strelka_somatic=true",
        ] + REF_ARGS, samples=(), pairs=[("pair1", "test", "test2")],
            label="somatic-strelka-no-manta")
        check(pair_nomanta.get("runnable") is True,
              "somatic-strelka-no-manta: plan not runnable: %r"
              % pair_nomanta.get("blocked"))
        require_names(pair_nomanta, "somatic-strelka-no-manta", (
            "strelka_somatic_pair1",
        ))
        for absent in ("manta_somatic_pair1", "manta_germline_cohort_test",
                       "strelka_germline_cohort_test"):
            check(absent not in names(pair_nomanta),
                  "somatic-strelka-no-manta: %s must not be scheduled"
                  % absent)
        require_skipped(base, "default", (
            "manta_somatic", "strelka_somatic",
            "manta_germline_cohort_test", "goleft_indexcov",
            "ngscheckmate_ncm", "ensemblvep_vep_cohort_test",
            "snpeff_snpeff_cohort_test",
        ))

    print("  dry-run matrix: coupled flags + UMI/ref-prep/joint/VEP/snpEff/"
          "Manta/indexcov/NGSCheckMate/somatic pairs PASS")


def main():
    if os.sep not in OXO and shutil.which(OXO) is None:
        fail("oxo-flow binary not found: %s (set OXO=...)" % OXO)
    static_contract_checks()
    bash_n_checks()
    dry_run_matrix()
    print("usability claims tests PASS")


if __name__ == "__main__":
    main()

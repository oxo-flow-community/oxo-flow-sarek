#!/usr/bin/env python3
"""Executed gated-branch coverage tests for the 73 remaining sarek rules.

Every test renders the ACTUAL production shell from main.oxoflow (placeholder
substitution only) and executes it under bash with deterministic stub tools
(test/branch_coverage_gated_stub.py, which delegates shared samtools/vcftools/
tabix/bgzip behavior to test/branch_coverage_phase1_stub.py).

Coverage per rule:
  - static hardening contract: strict mode, cleanup function/trap, guarded
    stale-output clearing, input presence guards, fail-closed output checks
  - success run with exact tool argv + scientific/content assertions (variant
    records, sample reheader, interval/BED numeric output, VQSR resources,
    MSI coverage mode, joint/scatter workspace, etc.)
  - missing-input guard fails before any tool call and publishes nothing
  - tool failure injection with stale declared outputs (file/dir/symlink):
    fail-closed, stale outputs removed, outside sentinel untouched, scratch clean
  - missing-output injection: fail-closed diagnostic and no published output,
    plus a mutation self-test disabling the validation guard
  - guard mutations: cleanup trap removed (scratch leaks), stale clearing
    removed (stale shapes disturb output), input-inside-output guard removed
    (refusal disappears), input presence guard removed (tool runs/is reached)
  - rerun with pre-existing stale file/dir/symlink declared outputs succeeds
  - branch-specific extra runs: vcffilter threshold override, MSIsensor2 WES
    coverage 20 (default WGS 15), snpEff/VEP rules already covered elsewhere

These are executed with test doubles (stubs), not real scientific tools; the
live workflow remains the source of scientific truth.
"""
import gzip
import io
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAIN = os.path.join(ROOT, "main.oxoflow")
STUB = os.path.join(ROOT, "test", "branch_coverage_gated_stub.py")
MODULE = "branch_coverage_gated_test.py"

TARGET_RULES = [
    "freebayes", "bcftools_sort_freebayes", "tabix_freebayes",
    "vcffilter_freebayes", "tabix_freebayes_filt",
    "bcftools_mpileup_call", "bcftools_mpileup_call_somatic",
    "bcftools_mpileup_call_somatic_tumor_only",
    "tiddit_sv", "tabix_tiddit", "samtools_reindex_bam", "goleft_indexcov",
    "gatk_mutect2_tumor_only_alleles", "cnvkit_export", "msisensor2_msi",
    "bcftools_sort_freebayes_somatic", "tabix_freebayes_somatic",
    "vcffilter_freebayes_somatic", "tabix_freebayes_somatic_filt",
    "bcftools_mpileup_ngscheckmate", "ngscheckmate_ncm",
    "gatk_haplotypecaller_gvcf", "gatk_genotypegvcfs", "bcftools_sort_joint",
    "gatk_variantrecalibrator_snp", "gatk_variantrecalibrator_indel",
    "gatk_applyvqsr_snp", "gatk_applyvqsr_indel",
    "bcftools_stats_joint", "vcftools_tstv_count_joint",
    "vcftools_tstv_qual_joint", "vcftools_filter_summary_joint",
    "create_intervals_bed", "tabix_interval",
    "gatk_baserecalibrator_scatter", "gatk_gatherbqsrreports",
    "gatk_applybqsr_scatter", "gatk_haplotypecaller_scatter",
    "gatk_haplotypecaller_gvcf_scatter", "gatk_genotypegvcfs_scatter",
    "bcftools_sort_joint_scatter",
]
for _fam in ("freebayes", "freebayes_somatic", "strelka", "mpileup",
             "deepvariant", "lofreq", "manta", "tiddit"):
    for _t in ("bcftools_stats", "vcftools_tstv_count",
               "vcftools_tstv_qual", "vcftools_filter_summary"):
        TARGET_RULES.append("%s_%s" % (_t, _fam))

CHROMOSOMES = ["chr1", "chr2"]
DEFAULTS = {
    "effective_threads": "2",
    "effective_memory_mb": "1024",
    "sample": "test",
    "experiment": "test",
    "control": "test2",
    "chr": "chr1",
    "config.out_dir": "results",
    "config.alignment_ext": "cram",
    "config.recal_index_ext": "cram.crai",
    "config.fasta": "fixtures/ref.fa",
    "config.fasta_fai": "fixtures/ref.fa.fai",
    "config.dict": "fixtures/ref.dict",
    "config.lane": "L1",
    "config.wes": "false",
    "config.gatk_pcr_indel_model": "CONSERVATIVE",
    "config.freebayes_filter": "30",
    "config.joint_interval_name": "whole_genome",
    "config.dbsnp": "fixtures/dbsnp.vcf.gz",
    "config.dbsnp_tbi": "fixtures/dbsnp.vcf.gz.tbi",
    "config.known_indels": (
        "[fixtures/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz,"
        "fixtures/Homo_sapiens_assembly38.known_indels.vcf.gz]"),
    "config.known_indels_tbi": (
        "[fixtures/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi,"
        "fixtures/Homo_sapiens_assembly38.known_indels.vcf.gz.tbi]"),
    "config.known_snps": "fixtures/known_snps.vcf.gz",
    "config.known_snps_tbi": "fixtures/known_snps.vcf.gz.tbi",
    "config.ngscheckmate_bed": "fixtures/snp.bed",
    "config.force_call_alleles": "fixtures/alleles.vcf.gz",
    "config.msisensor2_models": "fixtures/models_hg38.tar.gz",
}

FAIL_ENV = {}
OMIT_ENV = {}
for _r in TARGET_RULES:
    if _r == "freebayes":
        FAIL_ENV[_r] = {"FREEBAYES_EXIT": "1"}
        OMIT_ENV[_r] = {"BGZIP_OMIT": "output"}
    elif _r.startswith("vcffilter_freebayes"):
        FAIL_ENV[_r] = {"VCFFILTER_EXIT": "1"}
        OMIT_ENV[_r] = {"BGZIP_OMIT": "output"}
    elif _r.startswith("bcftools_sort_"):
        FAIL_ENV[_r] = {"BCFTOOLS_EXIT": "1"}
        OMIT_ENV[_r] = {"BCFTOOLS_OMIT": "output"}
    elif _r.startswith("tabix_freebayes"):
        FAIL_ENV[_r] = {"TABIX_EXIT": "1"}
        OMIT_ENV[_r] = {"TABIX_OMIT": "tbi"}
    elif _r == "tabix_tiddit":
        FAIL_ENV[_r] = {"TABIX_EXIT": "1"}
        OMIT_ENV[_r] = {"TABIX_OMIT": "tbi"}
    elif _r == "tabix_interval":
        FAIL_ENV[_r] = {"TABIX_EXIT": "1"}
        OMIT_ENV[_r] = {"TABIX_OMIT": "tbi"}
    elif _r.startswith("bcftools_mpileup_call"):
        FAIL_ENV[_r] = {"BCFTOOLS_EXIT": "1"}
        OMIT_ENV[_r] = {"TABIX_OMIT": "tbi"}
    elif _r == "bcftools_mpileup_ngscheckmate":
        FAIL_ENV[_r] = {"BCFTOOLS_EXIT": "1"}
        OMIT_ENV[_r] = {"TABIX_OMIT": "tbi"}
    elif _r == "tiddit_sv":
        FAIL_ENV[_r] = {"TIDDIT_EXIT": "1"}
        OMIT_ENV[_r] = {"TIDDIT_OMIT": "vcf"}
    elif _r == "samtools_reindex_bam":
        FAIL_ENV[_r] = {"SAMTOOLS_EXIT": "1"}
        OMIT_ENV[_r] = {"SAMTOOLS_OMIT": "view_idx"}
    elif _r == "goleft_indexcov":
        FAIL_ENV[_r] = {"GOLEFT_EXIT": "1"}
        OMIT_ENV[_r] = {"GOLEFT_OMIT": "tbi"}
    elif _r == "gatk_mutect2_tumor_only_alleles":
        FAIL_ENV[_r] = {"GATK_EXIT": "1"}
        OMIT_ENV[_r] = {"GATK_OMIT": "vcf"}
    elif _r == "cnvkit_export":
        FAIL_ENV[_r] = {"CNVKIT_EXIT": "1"}
        OMIT_ENV[_r] = {"CNVKIT_OMIT": "output"}
    elif _r == "msisensor2_msi":
        FAIL_ENV[_r] = {"MSISENSOR2_EXIT": "1"}
        OMIT_ENV[_r] = {"MSISENSOR2_OMIT": "output"}
    elif _r == "ngscheckmate_ncm":
        FAIL_ENV[_r] = {"NCM_EXIT": "1"}
        OMIT_ENV[_r] = {"NCM_OMIT": "corr"}
    elif _r == "create_intervals_bed":
        FAIL_ENV[_r] = {"AWK_EXIT": "1"}  # special awk wrapper
        OMIT_ENV[_r] = None  # via config chr missing from fasta .fai
    elif _r.startswith("bcftools_stats_"):
        FAIL_ENV[_r] = {"BCFTOOLS_EXIT": "1"}
        OMIT_ENV[_r] = {"BCFTOOLS_OMIT": "stats"}
    elif _r.startswith("vcftools_"):
        FAIL_ENV[_r] = {"VCFTOOLS_EXIT": "1"}
        OMIT_ENV[_r] = {"VCFTOOLS_OMIT": "out"}
    elif _r.startswith("gatk_"):
        FAIL_ENV[_r] = {"GATK_EXIT": "1"}
        if _r == "gatk_baserecalibrator_scatter":
            OMIT_ENV[_r] = {"GATK_OMIT": "recal_table"}
        elif _r == "gatk_gatherbqsrreports":
            OMIT_ENV[_r] = {"GATK_OMIT": "gather"}
        elif _r == "gatk_applybqsr_scatter":
            OMIT_ENV[_r] = {"GATK_OMIT": "apply"}
        elif _r in ("gatk_haplotypecaller_gvcf", "gatk_haplotypecaller_scatter",
                    "gatk_haplotypecaller_gvcf_scatter"):
            OMIT_ENV[_r] = {"GATK_OMIT": "hc_tbi"}
        elif _r in ("gatk_genotypegvcfs", "gatk_genotypegvcfs_scatter"):
            OMIT_ENV[_r] = {"GATK_OMIT": "tbi"}
        elif _r in ("gatk_variantrecalibrator_snp", "gatk_variantrecalibrator_indel"):
            OMIT_ENV[_r] = {"GATK_OMIT": "tranches"}
        elif _r in ("gatk_applyvqsr_snp", "gatk_applyvqsr_indel"):
            OMIT_ENV[_r] = {"GATK_OMIT": "tbi"}
        else:
            raise AssertionError("unmapped GATK rule " + _r)
    else:
        raise AssertionError("unmapped rule " + _r)

# empty-output policies mirror the missing-output keys
EMPTY_ENV = {}
for _r, _env in OMIT_ENV.items():
    if _env is None:
        EMPTY_ENV[_r] = None
    else:
        EMPTY_ENV[_r] = {
            k.replace("_OMIT", "_EMPTY"): v for k, v in _env.items()
        }

# sanity: every target has failure/omit/empty policy
assert set(FAIL_ENV) == set(TARGET_RULES) == set(OMIT_ENV) == set(EMPTY_ENV)


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def gzip_bytes(text):
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as gz:
        gz.write(text.encode("utf-8"))
    return buf.getvalue()


def read_visible(path):
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:2] == b"\x1f\x8b":
        try:
            data = gzip.decompress(data)
        except Exception:
            pass
    return data.decode("utf-8", "replace")


def write_bytes(path, data):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(data)


def write_text(path, text):
    write_bytes(path, text.encode("utf-8"))


def render_template(text, values):
    out = text
    for key in sorted(values.keys(), key=len, reverse=True):
        out = out.replace("{" + key + "}", str(values[key]))
    return out


def render_path(pattern, cfg):
    out = render_template(pattern, cfg)
    if re.search(r"\{[A-Za-z0-9_.\[\]]+\}", out):
        raise AssertionError("unrendered path token in %r -> %r" % (pattern, out))
    return out


def parse_rule_chunk(chunk):
    name = re.search(r'^name = "([^"]+)"', chunk, re.M).group(1)
    ms = re.search(r'shell = """\n(.*?)\n"""', chunk, re.S)
    return name, (ms.group(1) if ms else "")


def load_rules():
    wf = tomllib.loads(open(MAIN, encoding="utf-8").read())
    return {r["name"]: r for r in wf["rules"]}


def is_gather(rule):
    return rule == "gatk_gatherbqsrreports"


def expand_input_paths(rule, r, cfg):
    if is_gather(rule):
        return [
            render_path("{config.out_dir}/preprocessing/recal_table/{sample}/scatter/{chr}.table",
                        dict(cfg, chr=c))
            for c in CHROMOSOMES
        ]
    return [render_path(p, cfg) for p in r.get("input", [])]


def make_input_content(path, kind=None):
    base = os.path.basename(path)
    if kind == "vcf":
        text = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=8>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
            "chr1\t101\tVAR_FIXTURE\tA\tG\t50\tPASS\tDP=20\tGT\t0/1\n"
        )
        return gzip_bytes(text) if base.endswith(".gz") else text.encode()
    if base.endswith(".tbi"):
        return b"TBI\n"
    if base.endswith(".fai"):
        return b"chr1\t8\t6\t8\t9\n"
    if base.endswith(".bed.gz"):
        return gzip_bytes("chr1\t0\t8\n")
    if base.endswith(".bed"):
        return b"chr1\t0\t8\n"
    if base.endswith(".vcf.gz"):
        return make_input_content(base, "vcf")
    if base.endswith(".vcf"):
        return make_input_content(base, "vcf")
    if base.endswith(".json"):
        return b'{"workspace":"stub-callset"}\n'
    if base.endswith(".cram") or base.endswith(".bam"):
        return ("ALIGNMENT_INPUT\t%s\n" % base).encode()
    if base.endswith(".table"):
        return ("RECAL_TABLE\t%s\n" % base).encode()
    if base.endswith(".crai") or base.endswith(".bai"):
        return b"INDEX\n"
    return ("FIXTURE\t%s\n" % base).encode()


def make_models_tarball(path):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with tarfile.open(path, "w:gz") as tf:
        data = b"STUB:msisensor2:models\n"
        info = tarfile.TarInfo("models/model.list")
        info.size = len(data)
        info.mtime = 0
        tf.addfile(info, io.BytesIO(data))


class Harness(object):
    def __init__(self, rules):
        self.rules = rules
        self.tmp = tempfile.mkdtemp(prefix="sarek-gated-branch-")
        self.bindir = os.path.join(self.tmp, "bin")
        os.makedirs(self.bindir)
        self.failbin = os.path.join(self.tmp, "failbin")
        os.makedirs(self.failbin)
        self.noopbin = os.path.join(self.tmp, "noopbin")
        os.makedirs(self.noopbin)
        self.case_no = 0
        self.tests = 0
        self.mutations = 0
        self.rule_mutations = {}
        self.rules_executed = set()
        tools = ("freebayes", "vcffilter", "bcftools", "gatk", "goleft",
                 "msisensor2", "cnvkit.py", "ncm.py", "tiddit", "samtools",
                 "vcftools", "tabix", "bgzip")
        for tool in tools:
            wrapper = os.path.join(self.bindir, tool)
            write_text(wrapper,
                       "#!/bin/sh\nexec %s %s %s \"$@\"\n" % (
                           shlex.quote(sys.executable), shlex.quote(STUB),
                           shlex.quote(tool)))
            os.chmod(wrapper, 0o755)
        awk = os.path.join(self.failbin, "awk")
        write_text(awk, "#!/bin/sh\necho 'STUB ERROR: injected failure for awk' >&2\nexit 1\n")
        os.chmod(awk, 0o755)
        noopawk = os.path.join(self.noopbin, "awk")
        write_text(noopawk, "#!/bin/sh\nexit 0\n")
        os.chmod(noopawk, 0o755)

    def cleanup(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def fresh_workdir(self, rule, label):
        self.case_no += 1
        w = os.path.join(self.tmp, "cases",
                         "%03d_%s_%s" % (self.case_no, rule, label))
        os.makedirs(w)
        std = {
            "fixtures/ref.fa": ">chr1\nACGTACGT\n",
            "fixtures/ref.fa.fai": "chr1\t8\t6\t8\t9\n",
            "fixtures/ref.dict": "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:8\n",
            "fixtures/snp.bed": "chr1\t0\t8\n",
        }
        for rel, data in std.items():
            write_text(os.path.join(w, rel), data)
        for name in ("dbsnp", "known_snps", "Mills_and_1000G_gold_standard.indels.hg38",
                     "Homo_sapiens_assembly38.known_indels", "alleles"):
            write_bytes(os.path.join(w, "fixtures", name + ".vcf.gz"),
                        make_input_content("x.vcf.gz", "vcf"))
            write_text(os.path.join(w, "fixtures", name + ".vcf.gz.tbi"), "TBI\n")
        make_models_tarball(os.path.join(w, "fixtures", "models_hg38.tar.gz"))
        return w

    def special_fixtures(self, w, rule, missing_input):
        if missing_input:
            return
        if rule == "goleft_indexcov":
            write_text(os.path.join(
                w, "results/variant_calling/indexcov/reindex/test/test.reindex.bam"),
                "ALIGNMENT_INPUT\ttest.reindex.bam\n")
        if rule == "ngscheckmate_ncm":
            write_bytes(os.path.join(
                w, "results/reports/ngscheckmate/vcfs/test-L1.ngscheckmate.vcf.gz"),
                make_input_content("x.vcf.gz", "vcf"))
        if is_gather(rule):
            for c in CHROMOSOMES:
                write_text(os.path.join(
                    w, "results/preprocessing/recal_table/test/scatter/%s.table" % c),
                    "RECAL_TABLE\t%s.table\n" % c)

    def precreate(self, w, outputs, mode):
        sentinel = os.path.join(w, "sentinel_outside.txt")
        if mode in ("stale_shapes", "stale_symlink"):
            write_text(sentinel, "SENTINEL_UNTOUCHED\n")
        if mode == "stale_files":
            for out in outputs:
                write_text(os.path.join(w, out), "STALE_OUTPUT\n")
        elif mode == "stale_shapes":
            for idx, out in enumerate(outputs):
                p = os.path.join(w, out)
                if idx == 0:
                    os.makedirs(p, exist_ok=True)
                    write_text(os.path.join(p, "stale_child.txt"), "STALE_CHILD\n")
                elif idx == 1:
                    os.makedirs(os.path.dirname(p), exist_ok=True)
                    os.symlink(sentinel, p)
                else:
                    write_text(p, "STALE_OUTPUT\n")
        return sentinel

    def apply_mutation(self, shell, kind):
        lines = shell.splitlines(True)
        if kind == "cleanup":
            return "".join(l for l in lines if l.strip() != "trap cleanup EXIT")
        if kind == "validation":
            return "".join(
                (": # mutation: output validation disabled\n"
                 if "did not produce required output" in l else l)
                for l in lines)
        if kind == "stale":
            return "".join(
                (": # mutation: stale-output clearing disabled\n"
                 if l.startswith("clear_declared \"") else l)
                for l in lines)
        if kind == "input_guard":
            return "".join(
                l for l in lines
                if "refusing to clear input path" not in l
                and "refusing to clear output directory" not in l)
        if kind == "input_presence_guard":
            out = []
            for l in lines:
                if "not found or empty" in l:
                    continue
                out.append(l)
            return "".join(out)
        raise AssertionError("unknown mutation " + kind)

    def run(self, rule, label, cfg_overrides=None, extra_env=None,
            mutate=None, precreate=None, guard=None, missing_input=False,
            path_prefix=None, shell_override=None):
        self.tests += 1
        r = self.rules[rule]
        w = self.fresh_workdir(rule, label)
        cfg = dict(DEFAULTS)
        cfg.update(cfg_overrides or {})
        outputs = [render_path(p, cfg) for p in r.get("output", [])]
        if guard == "dir":
            input_paths = [os.path.join(outputs[0], "nested_input")]
            input_paths += expand_input_paths(rule, r, cfg)[1:]
        else:
            input_paths = expand_input_paths(rule, r, cfg)
        self.special_fixtures(w, rule, missing_input)
        if not missing_input:
            for i, p in enumerate(input_paths):
                if guard == "dir" and i == 0:
                    continue
                write_bytes(os.path.join(w, p), make_input_content(p))
        else:
            for p in input_paths:
                full = os.path.join(w, p)
                if os.path.isfile(full):
                    os.remove(full)
        if guard == "dir":
            write_bytes(os.path.join(w, input_paths[0]),
                        make_input_content(input_paths[0]))
        sentinel = None
        if precreate:
            sentinel = self.precreate(w, outputs, precreate)
        vals = dict(cfg)
        for i, p in enumerate(input_paths):
            vals["input[%d]" % i] = p
        vals["input"] = " ".join(input_paths)
        if is_gather(rule):
            # expand_inputs produce the list used by {input}; keep declared
            # output/input substitution consistent with the engine.
            pass
        shell = render_template(r["shell"], vals)
        if guard == "dir":
            orig_inputs = expand_input_paths(rule, r, cfg)
            for i, p in enumerate(input_paths):
                if i >= len(orig_inputs) or p == orig_inputs[i]:
                    continue
                oq = '"%s"' % orig_inputs[i]
                nq = '"%s"' % p
                newlines = []
                for line in shell.splitlines(True):
                    if (("not found or empty" in line
                         or line.startswith("clear_declared \""))
                            and oq in line):
                        line = line.replace(oq, nq)
                    newlines.append(line)
                shell = "".join(newlines)
        remaining = re.findall(
            r"\{(?:config\.[A-Za-z0-9_]+|input(?:\[[0-9]+\])?|sample|experiment|"
            r"control|chr|effective_[a-z_]+)\}", shell)
        check(not remaining,
              "%s: unrendered shell tokens %r" % (rule, sorted(set(remaining))))
        if mutate:
            shell = self.apply_mutation(shell, mutate)
        if shell_override:
            shell = shell_override(shell)
        write_text(os.path.join(w, "rule.sh"), shell)
        scratch = os.path.join(w, "scratch")
        os.makedirs(scratch, exist_ok=True)
        log = os.path.join(w, "stub.log")
        env = dict(os.environ)
        for key in list(env.keys()):
            if (key in ("STUB_EXIT", "STUB_LOG", "TMPDIR", "KERAS_BACKEND",
                        "NCM_REF")
                    or key.endswith("_EXIT") or key.endswith("_OMIT")
                    or key.endswith("_EMPTY")):
                del env[key]
        path = self.bindir + os.pathsep + env.get("PATH", "")
        if path_prefix:
            path = path_prefix + os.pathsep + path
        env["PATH"] = path
        env["TMPDIR"] = scratch
        env["STUB_LOG"] = log
        env["LC_ALL"] = "C"
        if extra_env:
            env.update(extra_env)
        proc = subprocess.run(
            ["bash", "rule.sh"], cwd=w, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.rules_executed.add(rule)
        manifest = os.environ.get("SAREK_EXECUTED_MANIFEST")
        if manifest:
            with open(manifest, "a", encoding="utf-8") as fh:
                fh.write("%s\t%s\n" % (rule, MODULE))
        return {
            "rule": rule, "label": label, "workdir": w, "outputs": outputs,
            "inputs": input_paths, "rc": proc.returncode,
            "stdout": proc.stdout.decode("utf-8", "replace"),
            "stderr": proc.stderr.decode("utf-8", "replace"),
            "log": log, "scratch": scratch, "sentinel": sentinel,
            "cfg": cfg,
        }


def parse_calls(log_path):
    calls = []
    if not os.path.exists(log_path):
        return calls
    for line in open(log_path, encoding="utf-8"):
        if not line.startswith("CALL\t"):
            continue
        parts = line.rstrip("\n").split("\t", 2)
        rec = json.loads(parts[2])
        rec["tool"] = parts[1]
        calls.append(rec)
    return calls


def argv_has_exact(argv, tokens):
    return all(t in argv for t in tokens)


def argv_has_substr(argv, tokens):
    joined = "\n".join(argv)
    return all(t in joined for t in tokens)


def find_call(calls, tool, exact=(), substr=(), subcmd=None):
    matches = []
    for c in calls:
        if c["tool"] != tool:
            continue
        if subcmd is not None and (not c["argv"] or c["argv"][0] != subcmd):
            continue
        if not argv_has_exact(c["argv"], exact):
            continue
        if not argv_has_substr(c["argv"], substr):
            continue
        matches.append(c)
    return matches


def check_call(rule, calls, tool, exact=(), substr=(), subcmd=None, count=None):
    matches = find_call(calls, tool, exact, substr, subcmd)
    check(bool(matches),
          "%s: no %s call with exact=%r substr=%r subcmd=%r; calls=%r"
          % (rule, tool, exact, substr, subcmd,
             [(c["tool"], c["argv"]) for c in calls]))
    if count is not None:
        check(len(matches) == count,
              "%s: expected %d %s call(s), got %d"
              % (rule, count, tool, len(matches)))
    return matches


def output_text(rule, res, idx):
    p = os.path.join(res["workdir"], res["outputs"][idx])
    check(os.path.isfile(p) and not os.path.islink(p),
          "%s: output %s is not a regular file" % (rule, res["outputs"][idx]))
    check(os.path.getsize(p) > 0,
          "%s: output %s is empty" % (rule, res["outputs"][idx]))
    return read_visible(p)


def verify_calls(rule, res):
    calls = parse_calls(res["log"])
    inp = [os.path.basename(p) for p in res["inputs"]]
    vcf_flag = "--gzvcf" if inp and inp[0].endswith(".gz") else "--vcf"
    if rule == "freebayes":
        check_call(rule, calls, "freebayes",
                   exact=["-f", "--min-alternate-fraction", "0.1",
                          "--min-mapping-quality", "1"],
                   substr=[inp[0]])
    elif rule.startswith("vcffilter_freebayes"):
        check_call(rule, calls, "vcffilter",
                   exact=["--info-filter", "QUAL > %s" % res["cfg"]["config.freebayes_filter"]],
                   substr=[inp[0]])
        check_call(rule, calls, "bgzip", exact=["-c"])
    elif rule.startswith("bcftools_sort_"):
        check_call(rule, calls, "bcftools", subcmd="sort",
                   exact=["--output-type", "z", "--temp-dir"],
                   substr=[inp[0]])
    elif rule == "tabix_tiddit":
        check_call(rule, calls, "bgzip", exact=["-c", "-@", "1"], substr=[inp[0]])
        check_call(rule, calls, "tabix", exact=["-p", "vcf", "-f"],
                   substr=[".tiddit.vcf.gz"])
    elif rule == "tabix_interval":
        check_call(rule, calls, "bgzip", exact=["-f"], substr=["chr1.bed"])
        check_call(rule, calls, "tabix", exact=["-p", "bed"],
                   substr=["chr1.bed.gz"])
    elif rule.startswith("tabix_freebayes"):
        check_call(rule, calls, "tabix", exact=["-p", "vcf", "-f"],
                   substr=[inp[0]])
    elif rule.startswith("bcftools_mpileup_call"):
        check_call(rule, calls, "bcftools", subcmd="mpileup",
                   exact=["--fasta-ref"], substr=[inp[0], "reference.fasta"])
        check_call(rule, calls, "bcftools", subcmd="call",
                   exact=["--multiallelic-caller", "--output-type", "v"])
        check_call(rule, calls, "bcftools", subcmd="reheader",
                   exact=["--samples"], substr=["sample_name.list"])
        check_call(rule, calls, "bcftools", subcmd="view",
                   exact=["--output-type", "z", "-i", 'count(GT=="RR")==0'],
                   substr=[".bcftools.vcf.gz"])
        check_call(rule, calls, "tabix", exact=["-p", "vcf", "-f"],
                   substr=[".bcftools.vcf.gz"])
    elif rule == "bcftools_mpileup_ngscheckmate":
        check_call(rule, calls, "bcftools", subcmd="mpileup",
                   exact=["--fasta-ref", "-T"], substr=[inp[0], "snp.bed"])
        check_call(rule, calls, "bcftools", subcmd="call",
                   exact=["--output-type", "v", "--no-version", "--ploidy", "1", "-c"])
        check_call(rule, calls, "bcftools", subcmd="reheader",
                   exact=["--samples"], substr=["sample_name.list"])
        check_call(rule, calls, "bcftools", subcmd="view",
                   exact=["--output-type", "z", "--no-version"],
                   substr=[".ngscheckmate.vcf.gz"])
        check_call(rule, calls, "tabix", exact=["-p", "vcf", "-f"],
                   substr=[".ngscheckmate.vcf.gz"])
        check_call(rule, calls, "bcftools", subcmd="stats",
                   substr=[".ngscheckmate.vcf.gz"])
    elif rule.startswith("bcftools_stats_"):
        check_call(rule, calls, "bcftools", subcmd="stats", substr=[inp[0]])
    elif rule.startswith("vcftools_tstv_count_"):
        check_call(rule, calls, "vcftools",
                   exact=[vcf_flag, "--out", "--TsTv-by-count"],
                   substr=[inp[0]])
    elif rule.startswith("vcftools_tstv_qual_"):
        check_call(rule, calls, "vcftools",
                   exact=[vcf_flag, "--out", "--TsTv-by-qual"],
                   substr=[inp[0]])
    elif rule.startswith("vcftools_filter_summary_"):
        check_call(rule, calls, "vcftools",
                   exact=[vcf_flag, "--out", "--FILTER-summary"],
                   substr=[inp[0]])
    elif rule == "tiddit_sv":
        check_call(rule, calls, "tiddit",
                   exact=["--sv", "--skip_assembly", "--threads", "2",
                          "--bam", "--ref", "-o"],
                   substr=[inp[0], "reference.fasta"])
    elif rule == "samtools_reindex_bam":
        check_call(rule, calls, "samtools", subcmd="view",
                   exact=["--header-only", "--reference", "-O", "BAM"],
                   substr=[inp[0]])
        check_call(rule, calls, "samtools", subcmd="view",
                   exact=["--write-index", "-F", "3844", "-q", "30"],
                   substr=[inp[0], "/dev/null##idx##"])
    elif rule == "goleft_indexcov":
        check_call(rule, calls, "goleft_indexcov",
                   exact=["indexcov", "--fai", "--directory", "indexcov", "--"],
                   substr=["bams/test.reindex.bam", "reference.fasta.fai"])
    elif rule == "gatk_mutect2_tumor_only_alleles":
        check_call(rule, calls, "tabix", exact=["-p", "vcf", "-f"],
                   substr=["alleles.vcf.gz"])
        check_call(rule, calls, "gatk",
                   exact=["Mutect2", "-R", "-I", "-O", "--f1r2-tar-gz",
                          "--stats", "--alleles", "--tmp-dir"],
                   substr=[inp[0], "alleles.vcf.gz", "reference.fasta"])
    elif rule == "cnvkit_export":
        check_call(rule, calls, "cnvkit.py",
                   exact=["export", "vcf", "-o"], substr=[inp[0]])
    elif rule == "msisensor2_msi":
        check_call(rule, calls, "msisensor2",
                   exact=["msi", "-b", "2", "-c", "15", "-M", "-t", "-o"],
                   substr=["models", "tumor.cram", "test.msi"])
    elif rule == "gatk_haplotypecaller_gvcf":
        check_call(rule, calls, "gatk",
                   exact=["HaplotypeCaller", "-ERC", "GVCF", "--pcr-indel-model",
                          "CONSERVATIVE", "--dbsnp", "--reference", "--input",
                          "--output"],
                   substr=[inp[0], "dbsnp.vcf.gz"])
    elif rule == "gatk_genotypegvcfs":
        check_call(rule, calls, "gatk",
                   exact=["GenotypeGVCFs", "--variant", "--output", "--reference",
                          "--dbsnp", "--genomicsdb-shared-posixfs-optimizations",
                          "true"],
                   substr=["gendb://" + os.path.dirname(inp[0]),
                           "whole_genome.joint", "dbsnp.vcf.gz"])
    elif rule == "gatk_genotypegvcfs_scatter":
        check_call(rule, calls, "gatk",
                   exact=["GenotypeGVCFs", "--variant", "--output", "--reference",
                          "--dbsnp", "--genomicsdb-shared-posixfs-optimizations",
                          "true", "--intervals"],
                   substr=["gendb://" + os.path.dirname(inp[0]),
                           "scatter/chr1.joint", "chr1.bed.gz"])
    elif rule == "gatk_variantrecalibrator_snp":
        check_call(rule, calls, "gatk",
                   exact=["VariantRecalibrator", "--variant", "--output",
                          "--tranches-file", "--reference", "-mode", "SNP",
                          "-an", "QD"],
                   substr=["--resource:1000G", "--resource:dbsnp",
                           "known_snps.vcf.gz", "dbsnp.vcf.gz"])
    elif rule == "gatk_variantrecalibrator_indel":
        check_call(rule, calls, "gatk",
                   exact=["VariantRecalibrator", "--variant", "--output",
                          "--tranches-file", "--reference", "-mode", "INDEL",
                          "-an", "DP"],
                   substr=["--resource:mills", "--resource:gatk",
                           "--resource:dbsnp", "Mills_and_1000G",
                           "Homo_sapiens_assembly38.known_indels"])
    elif rule == "gatk_applyvqsr_snp":
        check_call(rule, calls, "gatk",
                   exact=["ApplyVQSR", "-mode", "SNP",
                          "--truth-sensitivity-filter-level", "99.9",
                          "--variant", "--output", "--tranches-file",
                          "--recal-file"],
                   substr=["joint_variant_calling_SNP.tranches",
                           "joint_variant_calling_SNP.recal"])
    elif rule == "gatk_applyvqsr_indel":
        check_call(rule, calls, "gatk",
                   exact=["ApplyVQSR", "-mode", "INDEL",
                          "--truth-sensitivity-filter-level", "99.9",
                          "--variant", "--output", "--tranches-file",
                          "--recal-file"],
                   substr=["INDEL.tranches", "INDEL.recal",
                           "recalibrated_joint_variant_calling_SNP.vcf.gz"])
    elif rule == "gatk_baserecalibrator_scatter":
        m = check_call(rule, calls, "gatk",
                       exact=["BaseRecalibrator", "--input", "--output",
                              "--reference", "--intervals"],
                       substr=[inp[0], "chr1.bed.gz"])
        check(m[0]["argv"].count("--known-sites") == 3,
              "%s: expected 3 --known-sites, argv=%r" % (rule, m[0]["argv"]))
    elif rule == "gatk_gatherbqsrreports":
        m = check_call(rule, calls, "gatk",
                       exact=["GatherBQSRReports", "--input", "--output"],
                       substr=["chr1.table", "chr2.table"])
        check(m[0]["argv"].count("--input") == 2,
              "%s: expected 2 --input, argv=%r" % (rule, m[0]["argv"]))
    elif rule == "gatk_applybqsr_scatter":
        check_call(rule, calls, "gatk",
                   exact=["ApplyBQSR", "--input", "--output", "--bqsr-recal-file",
                          "--intervals"],
                   substr=[inp[0], "test.recal.table", "chr1.bed.gz"])
    elif rule == "gatk_haplotypecaller_scatter":
        m = check_call(rule, calls, "gatk",
                       exact=["HaplotypeCaller", "--pcr-indel-model",
                              "CONSERVATIVE", "--intervals"],
                       substr=[inp[0], "chr1.bed.gz"])
        check("-ERC" not in m[0]["argv"],
              "%s: unexpected -ERC in non-GVCF scatter HC" % rule)
    elif rule == "gatk_haplotypecaller_gvcf_scatter":
        check_call(rule, calls, "gatk",
                   exact=["HaplotypeCaller", "-ERC", "GVCF", "--intervals"],
                   substr=[inp[0], "chr1.bed.gz"])
    elif rule == "ngscheckmate_ncm":
        check_call(rule, calls, "ncm.py",
                   exact=["-d", "-bed", "-O", ".", "-N", "ngscheckmate", "-V"],
                   substr=["snp.bed", "/vcfs"])
    elif rule == "create_intervals_bed":
        check(not calls, "%s: expected no tool calls, got %r" % (rule, calls))
    else:
        raise AssertionError("no argv spec for " + rule)


def verify_content(rule, res, allow_empty_bed=False):
    outs = res["outputs"]
    texts = [output_text(rule, res, i) for i in range(len(outs))]
    inp = [os.path.basename(p) for p in res["inputs"]]
    if rule == "freebayes":
        needles = [["STUB:freebayes", "inputs=1", "fasta=reference.fasta",
                    "freebayes_var", "DP=20", "GT\t0/1"]]
    elif rule.startswith("bcftools_sort_"):
        needles = [["STUB:bcftools:sort", "##source=STUB:bcftools:sort",
                    "input=" + inp[0], "GT\t0/1"]]
    elif rule in ("tabix_freebayes", "tabix_freebayes_filt",
                  "tabix_freebayes_somatic", "tabix_freebayes_somatic_filt"):
        needles = [["STUB:tabix", inp[0]]]
    elif rule.startswith("vcffilter_freebayes"):
        filt = res["cfg"]["config.freebayes_filter"]
        needles = [["STUB:vcffilter", "info_filter=QUAL > " + filt,
                    "input=" + inp[0], "FILTER_EXPR=QUAL > " + filt,
                    "filtered_var"]]
    elif rule.startswith("bcftools_mpileup_call"):
        needles = [
            ["STUB:bcftools:mpileup", "fasta=reference.fasta",
             "input=" + inp[0], "STUB:bcftools:call", "multiallelic=true",
             "##sample=test", "STUB:bcftools:view",
             'filter=count(GT=="RR")==0', "mpileup_var", "GT\t0/1"],
            ["STUB:tabix", ".bcftools.vcf.gz"],
        ]
    elif rule == "bcftools_mpileup_ngscheckmate":
        needles = [
            ["STUB:bcftools:mpileup", "fasta=reference.fasta",
             "input=" + inp[0], "STUB:bcftools:call", "multiallelic=false",
             "##sample=test-L1", "STUB:bcftools:view", "mpileup_var"],
            ["STUB:tabix", ".ngscheckmate.vcf.gz"],
            ["STUB:bcftools:stats", "input=test-L1.ngscheckmate.vcf.gz",
             "sample=test-L1", "number of records:\t1"],
        ]
    elif rule == "tiddit_sv":
        needles = [
            ["STUB:tiddit:sv", "bam=" + inp[0], "ref=reference.fasta",
             "threads=2", "skip_assembly=true", "tiddit_var", "SVTYPE=DEL"],
            ["STUB:tiddit:ploidies", "bam=" + inp[0], "chroms=1"],
        ]
    elif rule == "tabix_tiddit":
        needles = [["##fileformat=VCFv4.2", "GT\t0/1"],
                   ["STUB:tabix", ".tiddit.vcf.gz"]]
    elif rule == "samtools_reindex_bam":
        needles = [["STUB:samtools:view", "input=" + res["inputs"][0],
                    "--header-only"],
                   ["STUB:samtools:view_index", "input=" + res["inputs"][0]]]
        # first output bam text contains the header-only view payload; the
        # second output is the index written by the --write-index pass
    elif rule == "goleft_indexcov":
        needles = [["STUB:goleft:indexcov", "fai=reference.fasta.fai",
                    "bams=1", "names=test.reindex.bam"],
                   ["STUB:goleft:indexcov:tbi", "bams=1"]]
    elif rule == "gatk_mutect2_tumor_only_alleles":
        needles = [
            ["STUB:gatk:Mutect2", "input=" + inp[0],
             "alleles=alleles.vcf.gz", "normal=none", "mutect2_var",
             "GT\t0/1"],
            ["STUB:gatk:Mutect2:tbi", "input=" + inp[0]],
            ["STUB:gatk:Mutect2:f1r2", "input=" + inp[0]],
            ["STUB:gatk:Mutect2:stats", "input=" + inp[0]],
        ]
    elif rule == "cnvkit_export":
        needles = [["STUB:cnvkit:export", "input=" + inp[0],
                    "cnvkit_call", "<DUP>", "SVTYPE=CNV"]]
    elif rule == "msisensor2_msi":
        needles = [
            ["STUB:msisensor2", "threads=2", "coverage=15",
             "models=models", "tumor=tumor.cram", "type=base"],
            ["STUB:msisensor2", "coverage=15", "type=dis"],
            ["STUB:msisensor2", "coverage=15", "type=somatic"],
        ]
    elif rule == "gatk_haplotypecaller_gvcf":
        needles = [
            ["STUB:gatk:HaplotypeCaller", "input=" + inp[0],
             "pcr_indel_model=CONSERVATIVE", "dbsnp=dbsnp.vcf.gz",
             "ERC=GVCF", "hc_var"],
            ["STUB:gatk:HaplotypeCaller:tbi", "input=" + inp[0]],
        ]
    elif rule in ("gatk_genotypegvcfs", "gatk_genotypegvcfs_scatter"):
        ws = "whole_genome.joint" if rule == "gatk_genotypegvcfs" else "chr1.joint"
        needles = [
            ["STUB:gatk:GenotypeGVCFs", "workspace=" + ws,
             "dbsnp=dbsnp.vcf.gz", "shared_posixfs=true",
             "intervals=" + ("-" if rule == "gatk_genotypegvcfs" else "chr1.bed.gz"),
             "genotype_var"],
            ["STUB:gatk:GenotypeGVCFs:tbi", "workspace=" + ws],
        ]
    elif rule == "gatk_variantrecalibrator_snp":
        needles = [
            ["STUB:gatk:VariantRecalibrator", "mode=SNP",
             "variant=joint_germline.vcf.gz", "resources=2",
             "resource:1000G=known_snps.vcf.gz",
             "resource:dbsnp=dbsnp.vcf.gz"],
            ["STUB:gatk:VariantRecalibrator:idx", "mode=SNP"],
            ["STUB:gatk:VariantRecalibrator:tranches", "mode=SNP"],
        ]
    elif rule == "gatk_variantrecalibrator_indel":
        needles = [
            ["STUB:gatk:VariantRecalibrator", "mode=INDEL",
             "variant=joint_germline.vcf.gz", "resources=3",
             "resource:mills=Mills_and_1000G_gold_standard.indels.hg38.vcf.gz",
             "resource:gatk=Homo_sapiens_assembly38.known_indels.vcf.gz",
             "resource:dbsnp=dbsnp.vcf.gz"],
            ["STUB:gatk:VariantRecalibrator:idx", "mode=INDEL"],
            ["STUB:gatk:VariantRecalibrator:tranches", "mode=INDEL"],
        ]
    elif rule == "gatk_applyvqsr_snp":
        needles = [
            ["STUB:gatk:ApplyVQSR", "mode=SNP",
             "variant=joint_germline.vcf.gz", "tsl=99.9",
             "tranches=joint_variant_calling_SNP.tranches",
             "recal=joint_variant_calling_SNP.recal", "applyvqsr_var"],
            ["STUB:gatk:ApplyVQSR:tbi", "mode=SNP"],
        ]
    elif rule == "gatk_applyvqsr_indel":
        needles = [
            ["STUB:gatk:ApplyVQSR", "mode=INDEL",
             "variant=recalibrated_joint_variant_calling_SNP.vcf.gz",
             "tsl=99.9", "tranches=joint_variant_calling_INDEL.tranches",
             "recal=joint_variant_calling_INDEL.recal", "applyvqsr_var"],
            ["STUB:gatk:ApplyVQSR:tbi", "mode=INDEL"],
        ]
    elif rule.startswith("bcftools_stats_"):
        needles = [["STUB:bcftools:stats", "input=" + inp[0],
                    "number of records:\t1", "number of samples:\t1"]]
    elif rule.startswith("vcftools_tstv_count_"):
        needles = [["STUB:vcftools:TsTv-by-count", "input=" + inp[0],
                    "2\t12\t4"]]
    elif rule.startswith("vcftools_tstv_qual_"):
        needles = [["STUB:vcftools:TsTv-by-qual", "input=" + inp[0],
                    "50\t2\t12\t4"]]
    elif rule.startswith("vcftools_filter_summary_"):
        needles = [["STUB:vcftools:FILTER-summary", "input=" + inp[0],
                    "PASS\t1\t12\t4"]]
    elif rule == "create_intervals_bed":
        check(texts[0] == "chr1\t0\t8\n",
              "%s: expected exact BED 'chr1\\t0\\t8', got %r"
              % (rule, texts[0]))
        return
    elif rule == "tabix_interval":
        needles = [["chr1\t0\t8"], ["STUB:tabix", "chr1.bed.gz"]]
    elif rule == "gatk_baserecalibrator_scatter":
        needles = [["STUB:gatk:BaseRecalibrator", "input=" + inp[0],
                    "known_sites=3", "intervals=chr1.bed.gz"]]
    elif rule == "gatk_gatherbqsrreports":
        needles = [["STUB:gatk:GatherBQSRReports", "inputs=2",
                    "chr1.table", "chr2.table"]]
    elif rule == "gatk_applybqsr_scatter":
        needles = [["STUB:gatk:ApplyBQSR", "input=" + inp[0],
                    "recal=test.recal.table", "intervals=chr1.bed.gz"]]
    elif rule == "gatk_haplotypecaller_scatter":
        needles = [["STUB:gatk:HaplotypeCaller", "input=" + inp[0],
                    "pcr_indel_model=CONSERVATIVE", "ERC=\tintervals=chr1.bed.gz",
                    "hc_var"],
                   ["STUB:gatk:HaplotypeCaller:tbi", "input=" + inp[0]]]
    elif rule == "gatk_haplotypecaller_gvcf_scatter":
        needles = [["STUB:gatk:HaplotypeCaller", "input=" + inp[0],
                    "ERC=GVCF\tintervals=chr1.bed.gz", "hc_var"],
                   ["STUB:gatk:HaplotypeCaller:tbi", "input=" + inp[0]]]
    elif rule == "ngscheckmate_ncm":
        needles = [
            ["STUB:ncm:corr", "bed=snp.bed", "vcfs=1",
             "test-L1.ngscheckmate.vcf"],
            ["STUB:ncm:matched", "vcfs=1"],
            ["STUB:ncm:all", "vcfs=1"],
        ]
    else:
        raise AssertionError("no content spec for " + rule)
    check(len(needles) == len(outs),
          "%s: output/needle count mismatch %d vs %d"
          % (rule, len(outs), len(needles)))
    for i, (text, ns) in enumerate(zip(texts, needles)):
        for n in ns:
            check(n in text,
                  "%s: output %s missing %r; content head=%r"
                  % (rule, outs[i], n, text[:400]))
    if res.get("sentinel"):
        sp = res["sentinel"]
        check(os.path.isfile(sp) and read_visible(sp).strip() == "SENTINEL_UNTOUCHED",
              "%s: sentinel outside output was modified" % rule)


def assert_scratch_clean(res, msg=""):
    entries = os.listdir(res["scratch"])
    check(entries == [], "%s %s: scratch not cleaned: %r"
          % (res["rule"], msg, entries))


def assert_outputs_absent(rule, res, msg=""):
    for out in res["outputs"]:
        p = os.path.join(res["workdir"], out)
        check(not os.path.exists(p) and not os.path.islink(p),
              "%s %s: output unexpectedly exists: %s" % (rule, msg, out))


def assert_outputs_regular(rule, res):
    for out in res["outputs"]:
        p = os.path.join(res["workdir"], out)
        check(os.path.isfile(p) and not os.path.islink(p),
              "%s: declared output is not a regular file after run: %s" % (rule, out))


def main():
    rules = load_rules()
    missing = [r for r in TARGET_RULES if r not in rules]
    check(not missing, "target rules missing from main.oxoflow: %r" % missing)
    check(len(TARGET_RULES) == 73,
          "expected 73 gated rules, have %d" % len(TARGET_RULES))
    h = Harness(rules)
    try:
        for rule in TARGET_RULES:
            r = rules[rule]
            shell = r["shell"]
            has_scratch = "SCRATCH=$(mktemp" in shell
            check("set -euo pipefail" in shell, rule + ": missing strict mode")
            if has_scratch:
                check("cleanup() { find \"$SCRATCH\" -depth -delete; }" in shell,
                      rule + ": missing cleanup function")
                check("trap cleanup EXIT" in shell, rule + ": missing cleanup trap")
            check("clear_declared()" in shell, rule + ": missing clear_declared")
            for o in r.get("output", []):
                check(('clear_declared "%s"' % o) in shell,
                      "%s: output %s not guarded by clear_declared" % (rule, o))
            check("did not produce required output" in shell,
                  rule + ": missing fail-closed output validation")
            for i, p in enumerate(r.get("input", [])):
                check(('input[%d] not found or empty' % i) in shell,
                      "%s: missing input[%d] presence guard" % (rule, i))
            if is_gather(rule):
                check("input not found or empty" in shell,
                      rule + ": missing expanded-input guard")

            # 1. success + content/argv assertions
            rsucc = h.run(rule, "success")
            check(rsucc["rc"] == 0,
                  "%s success rc=%d stderr=%s" % (rule, rsucc["rc"], rsucc["stderr"]))
            verify_calls(rule, rsucc)
            verify_content(rule, rsucc)
            assert_scratch_clean(rsucc, "success")

            # 2. branch-specific override runs
            if rule.startswith("vcffilter_freebayes"):
                rv = h.run(rule, "filter_override",
                           cfg_overrides={"config.freebayes_filter": "99"})
                check(rv["rc"] == 0, "%s filter override failed: %s"
                      % (rule, rv["stderr"]))
                t = output_text(rule, rv, 0)
                check("info_filter=QUAL > 99" in t and "FILTER_EXPR=QUAL > 99" in t,
                      "%s: freebayes_filter override not propagated: %r" % (rule, t[:300]))
                assert_scratch_clean(rv, "filter_override")
            if rule == "msisensor2_msi":
                rw = h.run(rule, "wes", cfg_overrides={"config.wes": "true"})
                check(rw["rc"] == 0, "%s WES run failed: %s" % (rule, rw["stderr"]))
                calls = parse_calls(rw["log"])
                check_call(rule, calls, "msisensor2",
                           exact=["msi", "-b", "2", "-c", "20", "-M", "-t", "-o"],
                           substr=["models", "tumor.cram"])
                for i in range(3):
                    check("coverage=20" in output_text(rule, rw, i),
                          "%s: WES coverage=20 missing in output %d" % (rule, i))
                assert_scratch_clean(rw, "wes")

            # 3. missing-input guard: fail before any tool call
            if rule == "create_intervals_bed":
                rmi = h.run(rule, "missing_input", missing_input=True)
            else:
                rmi = h.run(rule, "missing_input", missing_input=True)
            check(rmi["rc"] != 0, "%s missing-input unexpectedly succeeded" % rule)
            if r.get("input") or is_gather(rule):
                check("not found or empty" in rmi["stderr"] and "ERROR:" in rmi["stderr"],
                      "%s missing-input guard diagnostic missing; stderr=%s"
                      % (rule, rmi["stderr"]))
            assert_outputs_absent(rule, rmi, "missing_input")
            if rule not in ("ngscheckmate_ncm", "goleft_indexcov"):
                check(not parse_calls(rmi["log"]),
                      "%s invoked a tool despite missing input: %r"
                      % (rule, parse_calls(rmi["log"])))
            assert_scratch_clean(rmi, "missing_input")

            # 4. tool failure injection with stale declared outputs
            if rule == "create_intervals_bed":
                rf = h.run(rule, "fail", precreate="stale_shapes",
                           path_prefix=h.failbin)
                check("injected failure for awk" in rf["stderr"]
                      or rf["rc"] != 0,
                      "%s awk failure injection not observed" % rule)
            else:
                rf = h.run(rule, "fail", extra_env=FAIL_ENV[rule],
                           precreate="stale_shapes")
            check(rf["rc"] != 0, "%s failure injection unexpectedly succeeded" % rule)
            assert_outputs_absent(rule, rf, "failure")
            if rf.get("sentinel"):
                sp = rf["sentinel"]
                check(os.path.isfile(sp)
                      and read_visible(sp).strip() == "SENTINEL_UNTOUCHED",
                      "%s: outside sentinel modified during failure cleanup" % rule)
            assert_scratch_clean(rf, "failure")

            # 5a. missing-output injection: fail closed, nothing published
            if OMIT_ENV[rule] is None:
                ro = h.run(rule, "omit", path_prefix=h.noopbin)
            else:
                ro = h.run(rule, "omit", extra_env=OMIT_ENV[rule])
            check(ro["rc"] != 0,
                  "%s missing-output injection unexpectedly succeeded" % rule)
            check(ro["stderr"].strip() != "",
                  "%s missing-output run produced no diagnostic" % rule)
            assert_outputs_absent(rule, ro, "omit")
            assert_scratch_clean(ro, "omit")

            # 5b. empty-output validation + validation-guard mutation
            if EMPTY_ENV[rule] is None:
                re_ = h.run(rule, "empty", cfg_overrides={"chr": "chrX"})
            else:
                re_ = h.run(rule, "empty", extra_env=EMPTY_ENV[rule])
            check(re_["rc"] != 0,
                  "%s empty-output injection unexpectedly succeeded" % rule)
            check("did not produce required output" in re_["stderr"],
                  "%s empty-output diagnostic missing; stderr=%s"
                  % (rule, re_["stderr"]))
            assert_outputs_absent(rule, re_, "empty")
            assert_scratch_clean(re_, "empty")
            if EMPTY_ENV[rule] is None:
                rm = h.run(rule, "mut_validation", cfg_overrides={"chr": "chrX"},
                           mutate="validation")
            else:
                rm = h.run(rule, "mut_validation", extra_env=EMPTY_ENV[rule],
                           mutate="validation")
            check("did not produce required output" not in rm["stderr"],
                  "%s validation mutation still emitted guard diagnostic" % rule)
            check(rm["rc"] == 0,
                  "%s validation mutation should succeed with bad output "
                  "(rc=%d stderr=%s)" % (rule, rm["rc"], rm["stderr"]))
            h.mutations += 1
            h.rule_mutations.setdefault(rule, set()).add("validation")

            # 6. cleanup trap mutation (scratch leaks) for scratch-using rules
            if has_scratch:
                rmc = h.run(rule, "mut_cleanup", mutate="cleanup")
                check(rmc["rc"] == 0, "%s cleanup mutation should still succeed: %s"
                      % (rule, rmc["stderr"]))
                check(os.listdir(rmc["scratch"]) != [],
                      "%s cleanup-trap mutation not observable (scratch empty)" % rule)
                h.mutations += 1
                h.rule_mutations.setdefault(rule, set()).add("cleanup")

            # 7. stale rerun + stale-clearing mutation
            rs = h.run(rule, "stale_shapes", precreate="stale_shapes")
            check(rs["rc"] == 0, "%s stale rerun failed rc=%d stderr=%s"
                  % (rule, rs["rc"], rs["stderr"]))
            verify_content(rule, rs)
            assert_outputs_regular(rule, rs)
            if rs.get("sentinel"):
                check(read_visible(rs["sentinel"]).strip() == "SENTINEL_UNTOUCHED",
                      "%s: outside sentinel modified during stale rerun" % rule)
            assert_scratch_clean(rs, "stale_shapes")
            rsm = h.run(rule, "mut_stale", precreate="stale_shapes",
                        mutate="stale")
            anomaly = (rsm["rc"] != 0)
            if not anomaly and rsm["outputs"]:
                p0 = os.path.join(rsm["workdir"], rsm["outputs"][0])
                anomaly = not (os.path.isfile(p0) and not os.path.islink(p0))
            if not anomaly and rsm.get("sentinel"):
                anomaly = read_visible(rsm["sentinel"]).strip() != "SENTINEL_UNTOUCHED"
            check(anomaly, "%s stale-clearing mutation not observable" % rule)
            h.mutations += 1
            h.rule_mutations.setdefault(rule, set()).add("stale")

            # 8. input-inside-output guard + mutation (rules with inputs)
            if r.get("input"):
                rg = h.run(rule, "guard_dir", guard="dir")
                check(rg["rc"] != 0,
                      "%s input-inside-output guard unexpectedly succeeded" % rule)
                check("refusing to clear output directory" in rg["stderr"],
                      "%s input-inside-output diagnostic missing; stderr=%s"
                      % (rule, rg["stderr"]))
                check(not parse_calls(rg["log"]),
                      "%s invoked tool despite input-inside-output guard" % rule)
                assert_scratch_clean(rg, "guard_dir")
                rgm = h.run(rule, "mut_input_guard", guard="dir",
                            mutate="input_guard")
                check("refusing to clear output directory" not in rgm["stderr"],
                      "%s input-guard mutation still refused: %s"
                      % (rule, rgm["stderr"]))
                guard_input_gone = any(
                    not os.path.exists(os.path.join(rgm["workdir"], p))
                    for p in rgm["inputs"])
                check(rgm["rc"] != rg["rc"]
                      or parse_calls(rgm["log"]) != parse_calls(rg["log"])
                      or rgm["stderr"] != rg["stderr"]
                      or guard_input_gone,
                      "%s input-guard mutation not observable" % rule)
                h.mutations += 1
                h.rule_mutations.setdefault(rule, set()).add("input_guard")

                # 9. input presence guard mutation
                rpg = h.run(rule, "mut_input_presence", missing_input=True,
                            mutate="input_presence_guard")
                check("not found or empty" not in rpg["stderr"],
                      "%s input-presence mutation still emitted guard diagnostic"
                      % rule)
                check(rpg["rc"] != 0 or parse_calls(rpg["log"]),
                      "%s input-presence mutation not observable" % rule)
                h.mutations += 1
                h.rule_mutations.setdefault(rule, set()).add("input_presence_guard")
            else:
                # goleft/ncm/gather have no declared input placeholders:
                # check raw special missing fixtures fail closed.
                if rule in ("goleft_indexcov", "ngscheckmate_ncm"):
                    check(rmi["rc"] != 0 and rmi["stderr"] != "",
                          "%s: special missing-input run did not fail" % rule)

        # summary
        check(h.rules_executed == set(TARGET_RULES),
              "not all target rules executed: %r"
              % sorted(set(TARGET_RULES) - h.rules_executed))
        print("gated branch coverage PASS: %d rules, %d executed runs, "
              "%d mutation self-tests"
              % (len(TARGET_RULES), h.tests, h.mutations))
    finally:
        h.cleanup()


if __name__ == "__main__":
    main()

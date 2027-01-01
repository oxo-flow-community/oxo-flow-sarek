#!/usr/bin/env python3
"""Executed branch-coverage tests for the 33 phase-1 hardened sarek rules.

Every test renders the ACTUAL production shell from main.oxoflow (token
substitution only, no shell rewriting) and executes it under bash with
deterministic stub tools (test/branch_coverage_phase1_stub.py).  For each
selected rule/instance the matrix covers:
  - success with relative inputs, exact argv/flags and output content
  - success with absolute input and reference paths
  - tool failure injection: nonzero exit, stale declared outputs cleared,
    scratch cleaned
  - missing-input guard: each hardened shell fails closed before any tool
    call and publishes no output; multi-input rules also omit the later input
  - missing-output injection: fail-closed diagnostic, no published output
  - empty-output validation (or legitimate-empty acceptance + scratch-cleanup
    mutation for existence-only fastq outputs)
  - stale/rerun with pre-existing declared outputs shaped as a directory,
    symlink and regular file
  - input-inside-output guard: input equal to declared output, and input
    nested inside a directory-shaped declared output
  - mutation self-tests: removing the stale-clearing calls (every rule),
    removing the output-validation guards (all rules except existence-only
    fastq), removing the cleanup trap (every rule), removing the input-guard
    lines (representative), removing the input-presence guard lines
    (representative), restoring the old malformed snpEff double-brace guard
    (all 10 snpEff rules), and dropping the .csv suffix from the snpEff
    -csvStats argument (all 10 snpEff rules)

The stubs are test doubles, not scientific implementations.  The live
workflow remains the source of scientific truth; these tests prove branch
execution, argument fidelity and fail-closed shell behavior.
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
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAIN = os.path.join(ROOT, "main.oxoflow")
STUB = os.path.join(ROOT, "test", "branch_coverage_phase1_stub.py")

SELECTED = [
    "fgbio_fastqtobam", "samtools_bam2fq_umi", "bwa_mem_umi",
    "fgbio_groupreadsbyumi", "fgbio_callmolecularconsensusreads",
    "samtools_bam2fq_consensus",
    "bwa_mem", "bwa_mem_split", "bwa_mem2", "bwa_mem2_split",
    "gatk_markduplicates", "gatk_markduplicates_bam",
    "samtools_stats_md", "gatk_baserecalibrator", "gatk_applybqsr",
    "mosdepth_recal", "samtools_stats_recal",
    "gatk_haplotypecaller", "gatk_cnnscorevariants",
    "bcftools_stats", "vcftools_tstv_count", "vcftools_tstv_qual",
    "vcftools_filter_summary",
    "snpeff_snpeff", "snpeff_snpeff_freebayes", "snpeff_snpeff_strelka",
    "snpeff_snpeff_mpileup", "snpeff_snpeff_deepvariant",
    "snpeff_snpeff_manta", "snpeff_snpeff_tiddit", "snpeff_snpeff_joint",
    "snpeff_snpeff_freebayes_somatic", "snpeff_snpeff_lofreq",
]

SNPEFF_RULES = [r for r in SELECTED if r.startswith("snpeff_")]
RG_RULES = ["bwa_mem_umi", "bwa_mem", "bwa_mem_split", "bwa_mem2", "bwa_mem2_split"]

DEFAULTS = {
    "effective_threads": "2",
    "effective_memory_mb": "1024",
    "experiment": "test",
    "control": "test2",
    "sample": "test",
    "part": "0001",
    "config.out_dir": "results",
    "config.alignment_ext": "cram",
    "config.recal_index_ext": "cram.crai",
    "config.mapped_bam": "sorted",
    "config.genome": "GRCh38",
    "config.fasta": "fixtures/ref.fa",
    "config.fasta_fai": "fixtures/ref.fa.fai",
    "config.dict": "fixtures/ref.dict",
    "config.bwa_index_dir": "fixtures/bwa_idx",
    "config.bwa_mem2_index_dir": "fixtures/bwa_mem2_idx",
    "config.dbsnp": "fixtures/dbsnp.vcf.gz",
    "config.dbsnp_tbi": "fixtures/dbsnp.vcf.gz.tbi",
    "config.known_indels": "[fixtures/mills.vcf.gz,fixtures/known_indels.vcf.gz]",
    "config.known_indels_tbi": "[fixtures/mills.vcf.gz.tbi,fixtures/known_indels.vcf.gz.tbi]",
    "config.lane": "L1",
    "config.patient": "test",
    "config.seq_platform": "ILLUMINA",
    "config.seq_center": "",
    "config.gatk_pcr_indel_model": "CONSERVATIVE",
    "config.umi_read_structure": "3M2S+T",
    "config.group_by_umi_strategy": "Adjacency",
    "config.wes": "false",
    "config.mosdepth_fast_mode": "true",
    "config.save_output_as_bam": "false",
    "config.snpeff_db": "GRCh38.99",
    "config.snpeff_data_ready": "true",
}

RULE_CFG = {
    "bwa_mem_split": {"part": "0003"},
    "bwa_mem2_split": {"part": "0004"},
}

ABS_CONFIG_KEYS = [
    "config.fasta", "config.fasta_fai", "config.dict",
    "config.bwa_index_dir", "config.bwa_mem2_index_dir",
    "config.dbsnp", "config.dbsnp_tbi",
]

FAIL_ENV = {
    "fgbio_fastqtobam": {"FGBIO_EXIT": "1"},
    "samtools_bam2fq_umi": {"SAMTOOLS_EXIT": "1"},
    "bwa_mem_umi": {"BWA_EXIT": "1"},
    "fgbio_groupreadsbyumi": {"FGBIO_EXIT": "1"},
    "fgbio_callmolecularconsensusreads": {"FGBIO_EXIT": "1"},
    "samtools_bam2fq_consensus": {"SAMTOOLS_EXIT": "1"},
    "bwa_mem": {"BWA_EXIT": "1"},
    "bwa_mem_split": {"BWA_EXIT": "1"},
    "bwa_mem2": {"BWAMEM2_EXIT": "1"},
    "bwa_mem2_split": {"BWAMEM2_EXIT": "1"},
    "gatk_markduplicates": {"GATK_EXIT": "1"},
    "gatk_markduplicates_bam": {"GATK_EXIT": "1"},
    "samtools_stats_md": {"SAMTOOLS_EXIT": "1"},
    "gatk_baserecalibrator": {"GATK_EXIT": "1"},
    "gatk_applybqsr": {"GATK_EXIT": "1"},
    "mosdepth_recal": {"MOSDEPTH_EXIT": "1"},
    "samtools_stats_recal": {"SAMTOOLS_EXIT": "1"},
    "gatk_haplotypecaller": {"GATK_EXIT": "1"},
    "gatk_cnnscorevariants": {"GATK_EXIT": "1"},
    "bcftools_stats": {"BCFTOOLS_EXIT": "1"},
    "vcftools_tstv_count": {"VCFTOOLS_EXIT": "1"},
    "vcftools_tstv_qual": {"VCFTOOLS_EXIT": "1"},
    "vcftools_filter_summary": {"VCFTOOLS_EXIT": "1"},
}
for _r in SNPEFF_RULES:
    FAIL_ENV[_r] = {"SNPEFF_EXIT": "1"}

OMIT_ENV = {
    "fgbio_fastqtobam": {"FGBIO_OMIT": "bam"},
    "samtools_bam2fq_umi": {"BGZIP_OMIT": "output"},
    "bwa_mem_umi": {"SAMTOOLS_OMIT": "view_out"},
    "fgbio_groupreadsbyumi": {"FGBIO_OMIT": "hist"},
    "fgbio_callmolecularconsensusreads": {"FGBIO_OMIT": "bam"},
    "samtools_bam2fq_consensus": {"SAMTOOLS_OMIT": "fastq_other"},
    "bwa_mem": {"SAMTOOLS_OMIT": "sort_out"},
    "bwa_mem_split": {"SAMTOOLS_OMIT": "sort_out"},
    "bwa_mem2": {"SAMTOOLS_OMIT": "sort_out"},
    "bwa_mem2_split": {"SAMTOOLS_OMIT": "sort_out"},
    "gatk_markduplicates": {"GATK_OMIT": "md_metrics"},
    "gatk_markduplicates_bam": {"GATK_OMIT": "md_bai"},
    "samtools_stats_md": {"SAMTOOLS_OMIT": "stats"},
    "gatk_baserecalibrator": {"GATK_OMIT": "recal_table"},
    "gatk_applybqsr": {"SAMTOOLS_OMIT": "view_idx"},
    "mosdepth_recal": {"MOSDEPTH_OMIT": "summary"},
    "samtools_stats_recal": {"SAMTOOLS_OMIT": "stats"},
    "gatk_haplotypecaller": {"GATK_OMIT": "hc_tbi"},
    "gatk_cnnscorevariants": {"GATK_OMIT": "cnn_tbi"},
    "bcftools_stats": {"BCFTOOLS_OMIT": "stats"},
    "vcftools_tstv_count": {"VCFTOOLS_OMIT": "out"},
    "vcftools_tstv_qual": {"VCFTOOLS_OMIT": "out"},
    "vcftools_filter_summary": {"VCFTOOLS_OMIT": "out"},
}
for _r in SNPEFF_RULES:
    OMIT_ENV[_r] = {"SNPEFF_OMIT": "vcf"}

EMPTY_ENV = {
    "fgbio_fastqtobam": {"FGBIO_EMPTY": "bam"},
    "samtools_bam2fq_umi": {"BGZIP_OMIT": "output"},
    "bwa_mem_umi": {"SAMTOOLS_EMPTY": "view_out"},
    "fgbio_groupreadsbyumi": {"FGBIO_EMPTY": "bam,hist,metrics"},
    "fgbio_callmolecularconsensusreads": {"FGBIO_EMPTY": "bam"},
    # samtools_bam2fq_consensus is existence-only: handled specially.
    "bwa_mem": {"SAMTOOLS_EMPTY": "sort_out"},
    "bwa_mem_split": {"SAMTOOLS_EMPTY": "sort_out"},
    "bwa_mem2": {"SAMTOOLS_EMPTY": "sort_out"},
    "bwa_mem2_split": {"SAMTOOLS_EMPTY": "sort_out"},
    "gatk_markduplicates": {"GATK_EMPTY": "md_metrics"},
    "gatk_markduplicates_bam": {"GATK_EMPTY": "md_bai"},
    "samtools_stats_md": {"SAMTOOLS_EMPTY": "stats"},
    "gatk_baserecalibrator": {"GATK_EMPTY": "recal_table"},
    "gatk_applybqsr": {"SAMTOOLS_EMPTY": "view_out,view_idx"},
    "mosdepth_recal": {"MOSDEPTH_EMPTY": "global,summary,regions,csi"},
    "samtools_stats_recal": {"SAMTOOLS_EMPTY": "stats"},
    "gatk_haplotypecaller": {"GATK_EMPTY": "hc_vcf,hc_tbi"},
    "gatk_cnnscorevariants": {"GATK_EMPTY": "cnn_vcf,cnn_tbi"},
    "bcftools_stats": {"BCFTOOLS_EMPTY": "stats"},
    "vcftools_tstv_count": {"VCFTOOLS_EMPTY": "out"},
    "vcftools_tstv_qual": {"VCFTOOLS_EMPTY": "out"},
    "vcftools_filter_summary": {"VCFTOOLS_EMPTY": "out"},
}
for _r in SNPEFF_RULES:
    EMPTY_ENV[_r] = {"SNPEFF_EMPTY": "vcf,csv", "BGZIP_EMPTY": "output", "TABIX_EMPTY": "tbi"}

ACCEPT_EMPTY_ENV = {
    "samtools_bam2fq_umi": {"SAMTOOLS_EMPTY": "bam2fq"},
    "samtools_bam2fq_consensus": {
        "SAMTOOLS_EMPTY": "fastq_other,fastq_1,fastq_2,fastq_singleton"
    },
}

# (tool, match_subcommands, exact/substring needles, counts, keras)
ARG_SPECS = {
    "fgbio_fastqtobam": [
        ("fgbio", ["FastqToBam"],
         ["-Xmx1024m", "--async-io=true", "FastqToBam", "--read-structures",
          "3M2S+T", "--input", "--output", "--sample", "test-L1",
          "--library", "raw/test_R1.fastq.gz", "raw/test_R2.fastq.gz",
          "~--tmp-dir="], None, None),
    ],
    "samtools_bam2fq_umi": [
        ("samtools", ["bam2fq"],
         ["bam2fq", "-T", "RX", "-@", "1",
          "results/preprocessing/umi/test/test-L1.bam"], None, None),
        ("bgzip", [], [], None, None),
    ],
    "bwa_mem_umi": [
        ("bwa", ["mem"],
         ["mem", "-K", "100000000", "-p", "-C", "-Y", "-R", "@RG\\tID:test\\tPU:consensus\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
          "-t", "2", "~fixtures/bwa_idx/genome",
          "results/preprocessing/umi/test/test-L1_interleaved.fq.gz"], None, None),
        ("samtools", ["view"],
         ["view", "-bS", "-@", "2", "-o", "~test.umi_unsorted.bam"], None, None),
    ],
    "fgbio_groupreadsbyumi": [
        ("fgbio", ["GroupReadsByUmi"],
         ["GroupReadsByUmi", "-s", "Adjacency", "-i", "-o", "-f",
          "--grouping-metrics", "~test.umi_unsorted.bam"], None, None),
    ],
    "fgbio_callmolecularconsensusreads": [
        ("fgbio", ["CallMolecularConsensusReads"],
         ["--async-io=true", "--compression=1", "CallMolecularConsensusReads",
          "--input", "--output", "--min-reads", "1", "--min-input-base-quality",
          "10", "--threads", "2", "-S", "Coordinate"], None, None),
    ],
    "samtools_bam2fq_consensus": [
        ("samtools", ["collate"],
         ["collate", "-@", "1", "-O", "~test-L1_umi-consensus.bam",
          "~collate"], None, None),
        ("samtools", ["fastq"],
         ["fastq", "-@", "1", "-0", "-1", "-2", "-s", "~_other.fq.gz",
          "~_1.fq.gz", "~_2.fq.gz", "~_singleton.fq.gz"], None, None),
    ],
    "bwa_mem": [
        ("bwa", ["mem"],
         ["mem", "-K", "100000000", "-Y", "-R", "@RG\\tID:test.L1\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA", "-t", "2",
          "~fixtures/bwa_idx/genome",
          "results/preprocessing/fastp/test/0001.test-L1_R1.fastp.fastq.gz",
          "results/preprocessing/fastp/test/0001.test-L1_R2.fastp.fastq.gz"], None, None),
        ("samtools", ["sort"],
         ["sort", "--threads", "2", "-m", "512M", "-T", "-o",
          "~test.0001.bam", "-"], None, None),
    ],
    "bwa_mem_split": [
        ("bwa", ["mem"],
         ["mem", "-K", "100000000", "-Y", "-R", "@RG\\tID:test.L1\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA", "-t", "2",
          "~fixtures/bwa_idx/genome",
          "results/preprocessing/fastp/test/0003.test-L1_R1.fastp.fastq.gz",
          "results/preprocessing/fastp/test/0003.test-L1_R2.fastp.fastq.gz"], None, None),
        ("samtools", ["sort"],
         ["sort", "--threads", "2", "-m", "512M", "-T", "-o",
          "~test.0003.bam", "-"], None, None),
    ],
    "bwa_mem2": [
        ("bwa-mem2", ["mem"],
         ["mem", "-K", "100000000", "-Y", "-R", "@RG\\tID:test.L1\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA", "-t", "2",
          "~fixtures/bwa_mem2_idx/genome",
          "results/preprocessing/fastp/test/0001.test-L1_R1.fastp.fastq.gz",
          "results/preprocessing/fastp/test/0001.test-L1_R2.fastp.fastq.gz"], None, None),
        ("samtools", ["sort"],
         ["sort", "--threads", "2", "-m", "512M", "-T", "-o",
          "~test.0001.bam", "-"], None, None),
    ],
    "bwa_mem2_split": [
        ("bwa-mem2", ["mem"],
         ["mem", "-K", "100000000", "-Y", "-R", "@RG\\tID:test.L1\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA", "-t", "2",
          "~fixtures/bwa_mem2_idx/genome",
          "results/preprocessing/fastp/test/0004.test-L1_R1.fastp.fastq.gz",
          "results/preprocessing/fastp/test/0004.test-L1_R2.fastp.fastq.gz"], None, None),
        ("samtools", ["sort"],
         ["sort", "--threads", "2", "-m", "512M", "-T", "-o",
          "~test.0004.bam", "-"], None, None),
    ],
    "gatk_markduplicates": [
        ("gatk", ["MarkDuplicates"],
         ["--java-options", "-Xmx1024m -XX:-UsePerfData", "MarkDuplicates", "--INPUT",
          "--OUTPUT", "--METRICS_FILE", "--TMP_DIR", "--REFERENCE_SEQUENCE",
          "--REMOVE_DUPLICATES", "false", "--VALIDATION_STRINGENCY", "LENIENT",
          "~test.md.bam", "~test.md.metrics"], None, None),
        ("samtools", ["view"],
         ["view", "-Ch", "-T", "-O", "cram,version=3.0", "-o",
          "~test.md.cram"], None, None),
        ("samtools", ["index"],
         ["index", "~test.md.cram"], None, None),
    ],
    "gatk_markduplicates_bam": [
        ("gatk", ["MarkDuplicates"],
         ["MarkDuplicates", "--INPUT", "--OUTPUT", "--METRICS_FILE",
          "--CREATE_INDEX", "true", "--REMOVE_DUPLICATES", "false",
          "--VALIDATION_STRINGENCY", "LENIENT", "~test.md.bam"], None, None),
    ],
    "samtools_stats_md": [
        ("samtools", ["stats"],
         ["stats", "--threads", "1", "--reference", "~ref/reference.fasta",
          "results/preprocessing/markduplicates/test/test.md.cram"], None, None),
    ],
    "gatk_baserecalibrator": [
        ("gatk", ["BaseRecalibrator"],
         ["--java-options", "-Xmx1024m -XX:-UsePerfData", "BaseRecalibrator", "--input",
          "--output", "--reference", "--known-sites", "--tmp-dir",
          "~res/dbsnp.vcf.gz", "~res/mills.vcf.gz",
          "~res/known_indels.vcf.gz", "~test.recal.table"], {"--known-sites": 3}, None),
    ],
    "gatk_applybqsr": [
        ("gatk", ["ApplyBQSR"],
         ["--java-options", "-Xmx1024m -XX:-UsePerfData", "ApplyBQSR", "--input", "--output",
          "/dev/stdout", "--reference", "--bqsr-recal-file", "-OBI", "false",
          "--tmp-dir", "~test.recal.table"], None, None),
        ("samtools", ["view"],
         ["view", "--write-index", "-C", "--reference", "-O",
          "cram,version=3.0", "-o", "~test.recal.cram##idx##",
          "~test.recal.cram.crai", "-"], None, None),
    ],
    "mosdepth_recal": [
        ("mosdepth", [],
         ["--threads", "4", "--fasta", "-n", "--by", "500", "--fast-mode",
          "~test.recal", "results/recalibrated/test/test.recal.cram"], None, None),
    ],
    "samtools_stats_recal": [
        ("samtools", ["stats"],
         ["stats", "--threads", "1", "--reference", "~ref/reference.fasta",
          "results/recalibrated/test/test.recal.cram"], None, None),
    ],
    "gatk_haplotypecaller": [
        ("gatk", ["HaplotypeCaller"],
         ["--java-options", "-Xmx1024m -XX:-UsePerfData", "HaplotypeCaller", "--input",
          "--output", "--reference", "--native-pair-hmm-threads", "2",
          "--dbsnp", "--tmp-dir", "--pcr-indel-model", "CONSERVATIVE",
          "~res/dbsnp.vcf.gz", "~test.haplotypecaller.vcf.gz"], None, None),
    ],
    "gatk_cnnscorevariants": [
        ("gatk", ["CNNScoreVariants"],
         ["--java-options", "-Xmx1024m -XX:-UsePerfData", "CNNScoreVariants", "--variant",
          "--output", "--reference", "--tmp-dir",
          "~test.haplotypecaller.vcf.gz", "~test.cnn.vcf.gz"], None, "tensorflow"),
    ],
    "bcftools_stats": [
        ("bcftools", ["stats"],
         ["stats", "results/variant_calling/haplotypecaller/test/"
          "test.haplotypecaller.filtered.vcf.gz"], None, None),
    ],
    "vcftools_tstv_count": [
        ("vcftools", [],
         ["--gzvcf", "results/variant_calling/haplotypecaller/test/"
          "test.haplotypecaller.filtered.vcf.gz", "--TsTv-by-count", "--out",
          "~test.haplotypecaller.filtered"], None, None),
    ],
    "vcftools_tstv_qual": [
        ("vcftools", [],
         ["--gzvcf", "results/variant_calling/haplotypecaller/test/"
          "test.haplotypecaller.filtered.vcf.gz", "--TsTv-by-qual", "--out",
          "~test.haplotypecaller.filtered"], None, None),
    ],
    "vcftools_filter_summary": [
        ("vcftools", [],
         ["--gzvcf", "results/variant_calling/haplotypecaller/test/"
          "test.haplotypecaller.filtered.vcf.gz", "--FILTER-summary", "--out",
          "~test.haplotypecaller.filtered"], None, None),
    ],
}

# output content assertions (one list per declared output)
CONTENT = {
    "fgbio_fastqtobam": [["STUB:fgbio:FastqToBam", "test-L1", "3M2S+T",
                           "test_R1.fastq.gz", "test_R2.fastq.gz"]],
    "samtools_bam2fq_umi": [["STUB:samtools:bam2fq", "RX:Z:AAAA",
                             "test-L1.bam"]],
    "bwa_mem_umi": [["STUB:samtools:view", "STUB:bwa:mem", "BWA_SAM",
                     "READ1=test-L1_interleaved.fq.gz", "ARG_R=@RG\\tID:test\\tPU:consensus"]],
    "fgbio_groupreadsbyumi": [
        ["STUB:fgbio:GroupReadsByUmi", "Adjacency", "test.umi_unsorted.bam"],
        ["STUB:fgbio:GroupReadsByUmi:histogram", "UMI_COUNT\t5", "Adjacency"],
        ["STUB:fgbio:GroupReadsByUmi:metrics", "Adjacency",
         "test.umi_unsorted.bam"],
    ],
    "fgbio_callmolecularconsensusreads": [
        ["STUB:fgbio:CallMolecularConsensusReads", "min_reads=1",
         "min_quality=10", "Coordinate"],
    ],
    "samtools_bam2fq_consensus": [
        ["STUB:samtools:fastq", "output=other", "test-L1_umi-consensus.bam"],
        ["STUB:samtools:fastq", "output=r1", "test-L1_umi-consensus.bam"],
        ["STUB:samtools:fastq", "output=r2", "test-L1_umi-consensus.bam"],
        ["STUB:samtools:fastq", "output=singleton",
         "test-L1_umi-consensus.bam"],
    ],
    "bwa_mem": [["STUB:samtools:sort", "STUB:bwa:mem", "BWA_SAM",
                 "READ1=0001.test-L1_R1.fastp.fastq.gz", "ARG_K=100000000", "ARG_R=@RG\\tID:test.L1\\tPU:L1"]],
    "bwa_mem_split": [["STUB:samtools:sort", "STUB:bwa:mem", "BWA_SAM",
                       "READ1=0003.test-L1_R1.fastp.fastq.gz"]],
    "bwa_mem2": [["STUB:samtools:sort", "STUB:bwa-mem2:mem", "BWA_SAM",
                  "READ1=0001.test-L1_R1.fastp.fastq.gz"]],
    "bwa_mem2_split": [["STUB:samtools:sort", "STUB:bwa-mem2:mem", "BWA_SAM",
                        "READ1=0004.test-L1_R1.fastp.fastq.gz"]],
    "gatk_markduplicates": [
        ["STUB:samtools:view", "MarkDuplicates", "test.sorted.bam"],
        ["STUB:samtools:index", "test.md.cram"],
        ["STUB:gatk:MarkDuplicates:metrics", "DuplicationMetrics", "10\t1\t0.1",
         "test.sorted.bam"],
    ],
    "gatk_markduplicates_bam": [
        ["STUB:gatk:MarkDuplicates", "create_index=true", "test.sorted.bam"],
        ["STUB:gatk:MarkDuplicates:index", "test.sorted.bam"],
        ["STUB:gatk:MarkDuplicates:metrics", "DuplicationMetrics", "10\t1\t0.1"],
    ],
    "samtools_stats_md": [["STUB:samtools:stats", "raw total sequences:\t4",
                           "reads mapped:\t4", "threads=1"]],
    "gatk_baserecalibrator": [["STUB:gatk:BaseRecalibrator", "known_sites=3",
                               "test.md.cram"]],
    "gatk_applybqsr": [
        ["STUB:samtools:view", "STUB:gatk:ApplyBQSR", "test.md.cram",
         "test.recal.table"],
        ["STUB:samtools:view_index", "test.recal.cram"],
    ],
    "mosdepth_recal": [
        ["STUB:mosdepth:global", "0\t0.50\t8", "test.recal.cram"],
        ["STUB:mosdepth:summary", "mean=10.0\tmin=1\tmax=20",
         "test.recal.cram"],
        ["STUB:mosdepth:regions", "chr1\t1\t8\t10.0", "test.recal.cram"],
        ["STUB:mosdepth:csi", "test.recal.cram"],
    ],
    "samtools_stats_recal": [["STUB:samtools:stats", "raw total sequences:\t4",
                              "threads=1"]],
    "gatk_haplotypecaller": [
        ["STUB:gatk:HaplotypeCaller", "PCR_INDEL_MODEL=CONSERVATIVE",
         "DBSNP=dbsnp.vcf.gz", "test.recal.cram"],
        ["STUB:gatk:HaplotypeCaller:tbi", "test.recal.cram"],
    ],
    "gatk_cnnscorevariants": [
        ["STUB:gatk:CNNScoreVariants", "CNN_1D_SCORE=0.99",
         "KERAS=tensorflow", "test.haplotypecaller.vcf.gz"],
        ["STUB:gatk:CNNScoreVariants:tbi", "test.haplotypecaller.vcf.gz"],
    ],
    "bcftools_stats": [["STUB:bcftools:stats", "number of records:\t1",
                        "test.haplotypecaller.filtered.vcf.gz"]],
    "vcftools_tstv_count": [["STUB:vcftools:TsTv-by-count", "2\t12\t4",
                             "test.haplotypecaller.filtered.vcf.gz"]],
    "vcftools_tstv_qual": [["STUB:vcftools:TsTv-by-qual", "50\t2\t12\t4",
                            "test.haplotypecaller.filtered.vcf.gz"]],
    "vcftools_filter_summary": [["STUB:vcftools:FILTER-summary",
                                 "PASS\t1\t12\t4",
                                 "test.haplotypecaller.filtered.vcf.gz"]],
}


def gzip_bytes(text):
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as gz:
        gz.write(text.encode("utf-8"))
    return buf.getvalue()


def parse_array(chunk, key):
    m = re.search(r"(?m)^" + key + r"\s*=\s*\[(.*?)\]", chunk, re.S)
    return re.findall(r'"([^"]*)"', m.group(1)) if m else []


def load_rules():
    text = open(MAIN, encoding="utf-8").read()
    starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n", text)]
    out = {}
    for idx, st in enumerate(starts):
        en = starts[idx + 1] if idx + 1 < len(starts) else len(text)
        chunk = text[st:en]
        mname = re.search(r'^name = "([^"]+)"', chunk, re.M)
        if not mname:
            continue
        ms = re.search(r'shell = """\n(.*?)\n"""', chunk, re.S)
        out[mname.group(1)] = {
            "shell": ms.group(1) if ms else "",
            "input": parse_array(chunk, "input"),
            "output": parse_array(chunk, "output"),
        }
    return out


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


def render_shell(rule, shell, cfg, input_paths):
    vals = dict(cfg)
    for i, path in enumerate(input_paths):
        vals["input[%d]" % i] = path
    out = render_template(shell, vals)
    remaining = re.findall(
        r"\{(?:config\.[A-Za-z0-9_]+|input\[[0-9]+\]|experiment|control|sample|part|effective_[a-z_]+)\}",
        out)
    if remaining:
        raise AssertionError("unrendered shell tokens for %s: %r" % (rule, sorted(set(remaining))))
    return out


def make_input_content(rel):
    base = os.path.basename(rel)
    if base.endswith(".tbi") or base.endswith(".csi"):
        return b"TBI\n"
    if base.endswith(".vcf.gz") or base.endswith(".vcf"):
        text = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=8>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
            "chr1\t101\tVAR_%s\tA\tG\t50\tPASS\tDP=20\tGT\t0/1\n"
            % re.sub(r"[^A-Za-z0-9_.-]", "_", base)
        )
        return gzip_bytes(text) if base.endswith(".gz") else text.encode("utf-8")
    if base.endswith(".recal.table"):
        return ("RECAL_INPUT\t%s\n" % base).encode("utf-8")
    if "fastq" in base or base.endswith(".fq") or base.endswith(".fq.gz"):
        return "@READ\nACGTACGT\n+\nIIIIIIII\n".encode("utf-8")
    if base.endswith(".bam") or base.endswith(".cram"):
        return ("ALIGNMENT_INPUT\t%s\n" % base).encode("utf-8")
    return ("FIXTURE\t%s\n" % base).encode("utf-8")


def write_bytes(path, data):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(data)


def write_text(path, text):
    write_bytes(path, text.encode("utf-8"))


def read_visible(path):
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:2] == b"\x1f\x8b":
        try:
            data = gzip.decompress(data)
        except Exception:
            pass
    return data.decode("utf-8", "replace")


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


class Harness(object):
    def __init__(self, rules):
        self.rules = rules
        self.tmp = tempfile.mkdtemp(prefix="sarek-branch-phase1-")
        self.bindir = os.path.join(self.tmp, "bin")
        os.makedirs(self.bindir)
        self.case_no = 0
        self.tests = 0
        self.mutations = 0
        self.mutated_rules = set()
        for tool in ("bwa", "bwa-mem2", "samtools", "gatk", "fgbio", "snpEff",
                     "bgzip", "tabix", "bcftools", "vcftools", "mosdepth"):
            wrapper = os.path.join(self.bindir, tool)
            text = "#!/bin/sh\nexec %s %s %s \"$@\"\n" % (
                shlex.quote(sys.executable), shlex.quote(STUB), shlex.quote(tool))
            write_text(wrapper, text)
            os.chmod(wrapper, 0o755)

    def cleanup(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def fresh_workdir(self, rule, label):
        self.case_no += 1
        w = os.path.join(self.tmp, "cases", "%03d_%s_%s" % (self.case_no, rule, label))
        os.makedirs(w)
        # standard config/reference fixtures
        std = {
            "fixtures/ref.fa": ">chr1\nACGTACGT\n",
            "fixtures/ref.fa.fai": "chr1\t8\t6\t8\t9\n",
            "fixtures/ref.dict": "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:8\n",
            "fixtures/bwa_idx/genome.amb": "amb\n",
            "fixtures/bwa_idx/genome.ann": "ann\n",
            "fixtures/bwa_idx/genome.bwt": "bwt\n",
            "fixtures/bwa_idx/genome.pac": "pac\n",
            "fixtures/bwa_idx/genome.sa": "sa\n",
            "fixtures/bwa_mem2_idx/genome.amb": "amb\n",
            "fixtures/bwa_mem2_idx/genome.ann": "ann\n",
            "fixtures/bwa_mem2_idx/genome.bwt.2bit.64": "bwt\n",
        }
        for rel, data in std.items():
            write_text(os.path.join(w, rel), data)
        vcf = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr1,length=8>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
            "chr1\t101\tVAR_fixture\tA\tG\t50\tPASS\tDP=20\tGT\t0/1\n"
        )
        for name in ("dbsnp", "mills", "known_indels"):
            write_bytes(os.path.join(w, "fixtures", name + ".vcf.gz"), gzip_bytes(vcf))
            write_text(os.path.join(w, "fixtures", name + ".vcf.gz.tbi"), "TBI\n")
        return w

    def absolute_cfg(self, w, cfg):
        out = {}
        for key in ABS_CONFIG_KEYS:
            val = cfg[key]
            out[key] = val if os.path.isabs(val) else os.path.join(w, val)
        for key in ("config.known_indels", "config.known_indels_tbi"):
            vals = [x.strip() for x in cfg[key].strip("[]").split(",") if x.strip()]
            out[key] = "[" + ",".join(
                v if os.path.isabs(v) else os.path.join(w, v) for v in vals) + "]"
        return out

    def create_precreate(self, w, outputs, mode):
        sentinel = os.path.join(w, "sentinel_outside.txt")
        if mode in ("stale_shapes", "stale_symlink"):
            write_text(sentinel, "SENTINEL_UNTOUCHED\n")
        if mode == "stale_files":
            for out in outputs:
                p = out if os.path.isabs(out) else os.path.join(w, out)
                write_text(p, "STALE_OUTPUT\n")
        elif mode == "stale_shapes":
            for idx, out in enumerate(outputs):
                p = out if os.path.isabs(out) else os.path.join(w, out)
                if idx == 0:
                    os.makedirs(p, exist_ok=True)
                    write_text(os.path.join(p, "stale_child.txt"), "STALE_CHILD\n")
                elif idx == 1:
                    os.makedirs(os.path.dirname(p), exist_ok=True)
                    os.symlink(sentinel, p)
                else:
                    write_text(p, "STALE_OUTPUT\n")
        elif mode == "stale_symlink":
            p = outputs[0] if os.path.isabs(outputs[0]) else os.path.join(w, outputs[0])
            os.makedirs(os.path.dirname(p), exist_ok=True)
            os.symlink(sentinel, p)
        return sentinel

    def run(self, rule, label, cfg_overrides=None, abs_inputs=False,
            extra_env=None, mutate=None, precreate=None, guard=None,
            input_override=None, shell_override=None, missing_input=False,
            missing_input_index=None):
        self.tests += 1
        r = self.rules[rule]
        w = self.fresh_workdir(rule, label)
        cfg = dict(DEFAULTS)
        cfg.update(RULE_CFG.get(rule, {}))
        cfg.update(cfg_overrides or {})
        if abs_inputs:
            cfg.update(self.absolute_cfg(w, cfg))
        outputs = [render_path(p, cfg) for p in r["output"]]
        input_paths = [render_path(p, cfg) for p in r["input"]]
        if guard == "eq":
            input_override = {0: outputs[0]}
        elif guard == "dir":
            input_override = {0: os.path.join(outputs[0], "nested_input")}
        if input_override:
            for idx, val in input_override.items():
                input_paths[int(idx)] = val
        if abs_inputs and not input_override:
            input_paths = [
                p if os.path.isabs(p) else os.path.join(w, p) for p in input_paths
            ]
        omit_inputs = set()
        if missing_input:
            omit_inputs.update(range(len(input_paths)))
        if missing_input_index is not None:
            omit_inputs.add(int(missing_input_index))
        for idx, p in enumerate(input_paths):
            if idx in omit_inputs:
                continue
            full = p if os.path.isabs(p) else os.path.join(w, p)
            write_bytes(full, make_input_content(p))
        sentinel = None
        if precreate:
            sentinel = self.create_precreate(w, outputs, precreate)
        shell = render_shell(rule, r["shell"], cfg, input_paths)
        if mutate:
            shell = apply_mutation(shell, mutate)
        if shell_override:
            shell = shell_override(shell)
        write_text(os.path.join(w, "rule.sh"), shell)
        scratch = os.path.join(w, "scratch")
        os.makedirs(scratch, exist_ok=True)
        log = os.path.join(w, "stub.log")
        env = dict(os.environ)
        for key in list(env.keys()):
            if (key in ("STUB_EXIT", "KERAS_BACKEND", "STUB_LOG", "TMPDIR")
                    or key.endswith("_EXIT") or key.endswith("_OMIT")
                    or key.endswith("_EMPTY")):
                del env[key]
        env["PATH"] = self.bindir + os.pathsep + env.get("PATH", "")
        env["TMPDIR"] = scratch
        env["STUB_LOG"] = log
        env["LC_ALL"] = "C"
        if extra_env:
            env.update(extra_env)
        proc = subprocess.run(
            ["bash", "rule.sh"], cwd=w, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        manifest = os.environ.get("SAREK_EXECUTED_MANIFEST")
        if manifest:
            with open(manifest, "a", encoding="utf-8") as fh:
                fh.write("%s\t%s\n" % (rule, "branch_coverage_phase1_test.py"))
        return {
            "rule": rule, "label": label, "workdir": w, "outputs": outputs,
            "inputs": input_paths, "rc": proc.returncode,
            "stdout": proc.stdout.decode("utf-8", "replace"),
            "stderr": proc.stderr.decode("utf-8", "replace"),
            "log": log, "scratch": scratch, "sentinel": sentinel,
            "cfg": cfg,
        }


def apply_mutation(shell, kind):
    lines = shell.splitlines(True)
    if kind == "stale":
        out = []
        for l in lines:
            if "clear_declared " in l:
                out.append(": # mutation: stale-output clearing disabled\n")
            else:
                out.append(l)
        return "".join(out)
    if kind == "validation":
        out = []
        for l in lines:
            if "did not produce required output" in l:
                out.append(": # mutation: output validation disabled\n")
            else:
                out.append(l)
        return "".join(out)
    if kind == "cleanup":
        return "".join(l for l in lines if l.strip() != "trap cleanup EXIT")
    if kind == "input_guard":
        out = []
        for l in lines:
            if "refusing to clear input path" in l:
                continue
            if "refusing to clear output directory" in l:
                continue
            out.append(l)
        return "".join(out)
    if kind == "input_presence_guard":
        out = []
        removed = 0
        for l in lines:
            if "not found" in l and 'die "' in l and "input" in l:
                removed += 1
                continue
            out.append(l)
        if removed == 0:
            raise AssertionError("input_presence_guard mutation did not find input guard lines")
        return "".join(out)
    if kind == "snpeff_csv_suffix":
        out = []
        replaced = 0
        for l in lines:
            if "-csvStats " in l:
                new_l = l.replace('_snpEff.csv" "$IN"', '_snpEff" "$IN"')
                if new_l != l:
                    replaced += 1
                out.append(new_l)
            else:
                out.append(l)
        if replaced != 1:
            raise AssertionError("snpeff_csv_suffix mutation did not find -csvStats line")
        return "".join(out)
    if kind == "old_snpeff_guard":
        out = []
        replaced = 0
        for l in lines:
            if 'die "config.snpeff_db is empty' in l and l.lstrip().startswith("[ -n "):
                out.append(
                    'test -n "{config.snpeff_db}" || {{ echo "ERROR: config.snpeff_db is empty" >&2; exit 1; }}\n'
                )
                replaced += 1
            else:
                out.append(l)
        if replaced != 1:
            raise AssertionError("old_snpeff_guard mutation did not find guard line")
        return "".join(out)
    raise AssertionError("unknown mutation: " + kind)


def parse_calls(log_path):
    calls = []
    if not os.path.exists(log_path):
        return calls
    for line in open(log_path, encoding="utf-8"):
        if line.startswith("CALL\t"):
            parts = line.rstrip("\n").split("\t", 2)
            rec = json.loads(parts[2])
            calls.append(rec)
    return calls


def rg_value(res):
    for call in parse_calls(res["log"]):
        if "mem" in call["argv"] and "-R" in call["argv"]:
            argv = call["argv"]
            return argv[argv.index("-R") + 1]
    return None


def argv_has(argv, needle):
    if needle.startswith("~"):
        return any(needle[1:] in a for a in argv)
    return needle in argv


def verify_calls(rule, res):
    calls = parse_calls(res["log"])
    specs = ARG_SPECS.get(rule)
    if specs is None and rule.startswith("snpeff_"):
        in0 = res["inputs"][0]
        specs = [("snpEff", [], [
            "-Xmx819m", "-XX:-UsePerfData", "GRCh38.99", "-csvStats",
            in0], None, None)]
    check(specs is not None, "no ARG_SPECS for " + rule)
    for tool, match, needles, counts, keras in specs:
        matching = [c for c in calls if c["tool"] == tool]
        if match:
            matching = [c for c in matching if all(m in c["argv"] for m in match)]
        check(len(matching) >= 1,
              "%s: no %s call matching %r; calls=%r" % (rule, tool, match, calls))
        call = matching[-1] if tool == "samtools" else matching[0]
        argv = call["argv"]
        for needle in needles:
            check(argv_has(argv, needle),
                  "%s: %s argv missing %r: %r" % (rule, tool, needle, argv))
        if counts:
            for tok, n in counts.items():
                got = argv.count(tok)
                check(got == n, "%s: %s argv %s count %d != %d: %r"
                      % (rule, tool, tok, got, n, argv))
        if keras is not None:
            check(call.get("keras") == keras,
                  "%s: expected KERAS_BACKEND=%s, got %r" % (rule, keras, call.get("keras")))
        if rule == "gatk_markduplicates":
            check("--CREATE_INDEX" not in argv,
                  "gatk_markduplicates must not pass --CREATE_INDEX")
        if rule == "gatk_markduplicates_bam":
            check(not [c for c in calls if c["tool"] == "samtools"],
                  "gatk_markduplicates_bam must not invoke samtools")
        if rule == "bwa_mem2" or rule == "bwa_mem2_split":
            check(not [c for c in calls if c["tool"] == "bwa"],
                  "%s must invoke bwa-mem2 only" % rule)
    if rule in SNPEFF_RULES:
        csv_base = os.path.basename(res["outputs"][2])
        scalls = [c for c in calls if c["tool"] == "snpEff"]
        check(len(scalls) == 1, "%s: expected exactly one snpEff call, got %d"
              % (rule, len(scalls)))
        sargv = scalls[0]["argv"]
        check("-csvStats" in sargv, "%s: snpEff call missing -csvStats: %r"
              % (rule, sargv))
        idx = sargv.index("-csvStats")
        check(idx + 1 < len(sargv), "%s: -csvStats has no argument: %r"
              % (rule, sargv))
        csv_arg = sargv[idx + 1]
        check(os.path.isabs(csv_arg),
              "%s: -csvStats argument is not absolute: %r" % (rule, csv_arg))
        rel = os.path.relpath(csv_arg, res["scratch"])
        parts = rel.split(os.sep)
        check(not rel.startswith("..") and len(parts) == 3
              and parts[1:] == ["res", csv_base],
              "%s: -csvStats must equal $SCRATCH/res/%s (verbatim declared "
              "CSV basename), got %r" % (rule, csv_base, csv_arg))
    return calls


def verify_content(rule, res, allow_empty=False):
    outputs = res["outputs"]
    if rule.startswith("snpeff_"):
        specs = snpeff_content_specs(rule, res)
    else:
        specs = CONTENT.get(rule)
    check(specs is not None, "no CONTENT spec for " + rule)
    check(len(specs) == len(outputs),
          "%s: output/content spec count mismatch %d vs %d"
          % (rule, len(outputs), len(specs)))
    for out, needles in zip(outputs, specs):
        p = out if os.path.isabs(out) else os.path.join(res["workdir"], out)
        check(os.path.isfile(p), "%s: declared output is not a regular file: %s" % (rule, out))
        check(not os.path.islink(p), "%s: declared output is a symlink: %s" % (rule, out))
        if allow_empty:
            continue
        check(os.path.getsize(p) > 0, "%s: output is empty: %s" % (rule, out))
        text = read_visible(p)
        check("STUB:" in text, "%s: output lacks stub provenance marker: %s" % (rule, out))
        if rule.startswith("samtools_stats"):
            in_base = os.path.basename(res["inputs"][0])
            check(in_base in text,
                  "%s: stats output %s does not reference input %s; content head=%r"
                  % (rule, out, in_base, text[:300]))
        for needle in needles:
            check(needle in text,
                  "%s: output %s missing %r; content head=%r"
                  % (rule, out, needle, text[:300]))
    if res.get("sentinel"):
        check(os.path.isfile(res["sentinel"]),
              "%s: sentinel outside output was removed" % rule)
        check(read_visible(res["sentinel"]).strip() == "SENTINEL_UNTOUCHED",
              "%s: sentinel outside output was modified" % rule)
    if rule in SNPEFF_RULES:
        # snpEff 5.4c also writes the default HTML stats file into the rule
        # cwd (pre-existing undeclared side output; -noStats would disable the
        # CSV summary too). The stub models that real behavior.
        html = os.path.join(res["workdir"], "snpEff_summary.html")
        check(os.path.isfile(html),
              "%s: stub snpEff HTML summary missing at %s" % (rule, html))
        check("STUB:snpEff:html" in read_visible(html),
              "%s: snpEff HTML summary lacks stub provenance" % rule)


def snpeff_content_specs(rule, res):
    in_base = os.path.basename(res["inputs"][0])
    out0 = os.path.basename(res["outputs"][0])
    return [
        ["##snpEff_version=STUB\tDB=GRCh38.99", "SNPEFF_ANN=GRCh38.99|STUB",
         "DP=20", "VAR_"],
        ["STUB:tabix", out0],
        ["STUB:snpEff:csv", "db=GRCh38.99", "variants=1", in_base],
    ]


def assert_scratch_clean(res, msg=""):
    entries = os.listdir(res["scratch"])
    check(entries == [], "%s %s: scratch not cleaned: %r"
          % (res["rule"], msg, entries))


def assert_outputs_absent(res, msg=""):
    for out in res["outputs"]:
        p = out if os.path.isabs(out) else os.path.join(res["workdir"], out)
        check(not os.path.exists(p) and not os.path.islink(p),
              "%s %s: output unexpectedly exists: %s" % (res["rule"], msg, out))


def assert_abs_args(rule, res):
    calls = parse_calls(res["log"])
    w = res["workdir"]
    found = False
    for c in calls:
        for a in c["argv"]:
            if a.startswith(w + os.sep):
                found = True
    check(found, "%s: absolute-input run did not pass an absolute path under workdir to any tool: %r"
          % (rule, calls))


def main():
    rules = load_rules()
    missing = [r for r in SELECTED if r not in rules]
    check(not missing, "selected rules missing from main.oxoflow: %r" % missing)
    h = Harness(rules)
    try:
        for rule in SELECTED:
            # static shell checks for this rule
            shell = rules[rule]["shell"]
            check("trap cleanup EXIT" in shell, rule + ": missing function-form cleanup trap")
            check("cleanup() { find \"$SCRATCH\" -depth -delete; }" in shell, rule + ": missing cleanup function")
            check("clear_declared()" in shell, rule + ": missing clear_declared helper")
            if rule in SNPEFF_RULES:
                check("{{" not in shell, rule + ": double-brace guard remains")
                cfg = dict(DEFAULTS)
                cfg.update(RULE_CFG.get(rule, {}))
                rendered = render_shell(
                    rule, shell, cfg,
                    ["__input_%d__" % i for i in range(len(rules[rule]["input"]))])
                csv_base = os.path.basename(render_path(rules[rule]["output"][2], cfg))
                expected_csv_arg = '-csvStats "$SCRATCH/res/%s"' % csv_base
                check(expected_csv_arg in rendered,
                      "%s: snpEff -csvStats argument must be %r"
                      % (rule, expected_csv_arg))
                check("-Xmx$(( {effective_memory_mb} * 80 / 100 ))m -XX:-UsePerfData" in shell,
                      "%s: snpEff -Xmx must be 80%% of effective memory "
                      "(upstream task.memory * 0.8)" % rule)
                snpeff_outputs = [render_path(p, cfg) for p in rules[rule]["output"]]
                check(snpeff_outputs[0].endswith("_snpEff.ann.vcf.gz"),
                      "%s: annotated VCF must be <stem>_snpEff.ann.vcf.gz, got %r"
                      % (rule, snpeff_outputs[0]))
                check(snpeff_outputs[1].endswith("_snpEff.ann.vcf.gz.tbi"),
                      "%s: annotated VCF index must be <stem>_snpEff.ann.vcf.gz.tbi, got %r"
                      % (rule, snpeff_outputs[1]))
                check(snpeff_outputs[2].endswith("_snpEff.csv"),
                      "%s: CSV must be <stem>_snpEff.csv, got %r"
                      % (rule, snpeff_outputs[2]))
                check("/reports/snpeff/" in "/" + snpeff_outputs[2],
                      "%s: CSV must publish under reports/snpeff/, got %r"
                      % (rule, snpeff_outputs[2]))
                check("_snpeff.ann" not in shell and "_snpeff.ann" not in " ".join(snpeff_outputs),
                      "%s: legacy lowercase _snpeff.ann naming remains" % rule)
            # 1. success (relative)
            r = h.run(rule, "success")
            check(r["rc"] == 0, "%s success rc=%d stderr=%s" % (rule, r["rc"], r["stderr"]))
            verify_calls(rule, r)
            verify_content(rule, r)
            assert_scratch_clean(r, "success")
            # 2. absolute input/reference paths
            ra = h.run(rule, "abs", abs_inputs=True)
            check(ra["rc"] == 0, "%s abs rc=%d stderr=%s" % (rule, ra["rc"], ra["stderr"]))
            verify_content(rule, ra)
            assert_abs_args(rule, ra)
            assert_scratch_clean(ra, "abs")
            # 3. missing-input guards (all inputs absent, plus later input for
            # multi-input rules)
            rmi = h.run(rule, "missing_input", missing_input=True)
            check(rmi["rc"] != 0, "%s missing-input guard unexpectedly succeeded" % rule)
            check("not found" in rmi["stderr"] and "ERROR:" in rmi["stderr"],
                  "%s missing-input guard diagnostic missing; stderr=%s"
                  % (rule, rmi["stderr"]))
            check(not parse_calls(rmi["log"]),
                  "%s invoked a tool despite missing input" % rule)
            assert_outputs_absent(rmi, "missing_input")
            assert_scratch_clean(rmi, "missing_input")
            if len(rmi["inputs"]) > 1:
                rmi2 = h.run(rule, "missing_later_input",
                             missing_input_index=len(rmi["inputs"]) - 1)
                check(rmi2["rc"] != 0,
                      "%s later missing-input guard unexpectedly succeeded" % rule)
                check("not found" in rmi2["stderr"] and "ERROR:" in rmi2["stderr"],
                      "%s later missing-input guard diagnostic missing; stderr=%s"
                      % (rule, rmi2["stderr"]))
                check(not parse_calls(rmi2["log"]),
                      "%s invoked a tool despite missing later input" % rule)
                assert_outputs_absent(rmi2, "missing_later_input")
                assert_scratch_clean(rmi2, "missing_later_input")
            # 3. tool failure with stale outputs cleared
            rf = h.run(rule, "fail", extra_env=FAIL_ENV[rule], precreate="stale_files")
            check(rf["rc"] != 0, "%s failure injection unexpectedly succeeded" % rule)
            assert_outputs_absent(rf, "failure")
            assert_scratch_clean(rf, "failure")
            # 4. missing output injection
            ro = h.run(rule, "omit", extra_env=OMIT_ENV[rule])
            check(ro["rc"] != 0, "%s missing-output injection unexpectedly succeeded" % rule)
            check("did not produce required output" in ro["stderr"],
                  "%s missing-output diagnostic missing; stderr=%s" % (rule, ro["stderr"]))
            assert_outputs_absent(ro, "omit")
            assert_scratch_clean(ro, "omit")
            # 5. empty-output validation / mutation, or legitimate-empty + cleanup mutation
            if rule in EMPTY_ENV:
                re_ = h.run(rule, "empty", extra_env=EMPTY_ENV[rule])
                check(re_["rc"] != 0, "%s empty-output injection unexpectedly succeeded" % rule)
                check("did not produce required output" in re_["stderr"],
                      "%s empty-output diagnostic missing; stderr=%s" % (rule, re_["stderr"]))
                assert_outputs_absent(re_, "empty")
                assert_scratch_clean(re_, "empty")
                rm = h.run(rule, "mut_validation", extra_env=EMPTY_ENV[rule],
                           mutate="validation")
                check(rm["rc"] == 0,
                      "%s validation-guard mutation was not observable (rc=%d stderr=%s)"
                      % (rule, rm["rc"], rm["stderr"]))
                h.mutations += 1
                h.mutated_rules.add(rule)
            if rule in ACCEPT_EMPTY_ENV:
                r_acc = h.run(rule, "accept_empty", extra_env=ACCEPT_EMPTY_ENV[rule])
                check(r_acc["rc"] == 0,
                      "%s legitimate empty-output case failed rc=%d stderr=%s"
                      % (rule, r_acc["rc"], r_acc["stderr"]))
                for out in r_acc["outputs"]:
                    p = out if os.path.isabs(out) else os.path.join(r_acc["workdir"], out)
                    check(os.path.isfile(p), "%s accept_empty missing output %s" % (rule, out))
                    if rule == "samtools_bam2fq_consensus":
                        check(os.path.getsize(p) == 0,
                              "%s accept_empty expected zero-byte %s" % (rule, out))
                    else:
                        check(os.path.getsize(p) > 0,
                              "%s accept_empty expected non-empty bgzip stream %s" % (rule, out))
                        check(read_visible(p) == "",
                              "%s accept_empty expected empty fastq stream" % rule)
                assert_scratch_clean(r_acc, "accept_empty")
            if rule not in EMPTY_ENV and rule not in ACCEPT_EMPTY_ENV:
                raise AssertionError("no empty-output policy for " + rule)
            if rule == "samtools_bam2fq_consensus":
                # Existence-only fastq outputs: the validation loop guard is
                # the only custom diagnostic; remove it and prove the failure
                # notices the missing validation line (mv still fails closed).
                rm = h.run(
                    rule, "mut_validation_omit",
                    extra_env={"SAMTOOLS_OMIT":
                               "fastq_other,fastq_1,fastq_2,fastq_singleton"},
                    mutate="validation")
                check(rm["rc"] != 0,
                      "%s validation-guard mutation should still fail closed" % rule)
                check("did not produce required output" not in rm["stderr"],
                      "%s validation-guard mutation still emitted the guard diagnostic" % rule)
                assert_outputs_absent(rm, "validation_omit")
                assert_scratch_clean(rm, "validation_omit")
                h.mutations += 1
                h.mutated_rules.add(rule)
            # cleanup-trap mutation for every rule: scratch must leak when the
            # trap is removed, proving the per-rule cleanup trap is effective
            rmc = h.run(rule, "mut_cleanup", mutate="cleanup")
            check(rmc["rc"] == 0,
                  "%s cleanup mutation should still run to completion" % rule)
            check(os.listdir(rmc["scratch"]) != [],
                  "%s cleanup-trap mutation was not observable (scratch empty)" % rule)
            h.mutations += 1
            h.mutated_rules.add(rule)
            # 6. stale/rerun shapes
            rs = h.run(rule, "stale_shapes", precreate="stale_shapes")
            check(rs["rc"] == 0, "%s stale_shapes rc=%d stderr=%s"
                  % (rule, rs["rc"], rs["stderr"]))
            verify_content(rule, rs)
            assert_scratch_clean(rs, "stale_shapes")
            # dir shape child must be gone
            p0 = os.path.join(rs["workdir"], rs["outputs"][0])
            check(os.path.isfile(p0) and not os.path.isdir(p0),
                  "%s stale directory shape was not replaced by a regular file" % rule)
            check(not os.path.exists(os.path.join(p0, "stale_child.txt")),
                  "%s stale directory child survived" % rule)
            if len(rs["outputs"]) == 1:
                rsl = h.run(rule, "stale_symlink", precreate="stale_symlink")
                check(rsl["rc"] == 0, "%s stale_symlink rc=%d stderr=%s"
                      % (rule, rsl["rc"], rsl["stderr"]))
                verify_content(rule, rsl)
                assert_scratch_clean(rsl, "stale_symlink")
            # 7. input-inside-output guards (equality and directory containment)
            rge = h.run(rule, "guard_eq", guard="eq")
            check(rge["rc"] != 0, "%s guard_eq unexpectedly succeeded" % rule)
            check("refusing to clear input path" in rge["stderr"],
                  "%s guard_eq did not hit input-file guard; stderr=%s" % (rule, rge["stderr"]))
            gpin = os.path.join(rge["workdir"], rge["outputs"][0])
            check(os.path.isfile(gpin),
                  "%s guard_eq removed the input file at the declared output path" % rule)
            assert_scratch_clean(rge, "guard_eq")
            rgd = h.run(rule, "guard_dir", guard="dir")
            check(rgd["rc"] != 0, "%s guard_dir unexpectedly succeeded" % rule)
            check("refusing to clear output directory" in rgd["stderr"],
                  "%s guard_dir did not hit input-inside-output-directory guard; stderr=%s"
                  % (rule, rgd["stderr"]))
            nested = os.path.join(rgd["workdir"], rgd["outputs"][0], "nested_input")
            check(os.path.isfile(nested),
                  "%s guard_dir removed the nested input inside the declared output directory" % rule)
            assert_scratch_clean(rgd, "guard_dir")
            # guard-removal mutations on every rule: without the equality guard
            # the input at the declared output path is deleted; without the
            # containment guard the nested input inside the output dir is deleted.
            rmge = h.run(rule, "mut_guard_eq", guard="eq", mutate="input_guard")
            check("refusing to clear input path" not in rmge["stderr"],
                  "%s guard_eq mutation still emitted the removed guard diagnostic" % rule)
            m_gpin = os.path.join(rmge["workdir"], rmge["outputs"][0])
            check(not os.path.exists(m_gpin) and not os.path.islink(m_gpin),
                  "%s guard_eq mutation was not observable: input file still present" % rule)
            h.mutations += 1
            h.mutated_rules.add(rule)
            rmgd = h.run(rule, "mut_guard_dir", guard="dir", mutate="input_guard")
            check("refusing to clear output directory" not in rmgd["stderr"],
                  "%s guard_dir mutation still emitted the removed guard diagnostic" % rule)
            m_nested = os.path.join(rmgd["workdir"], rmgd["outputs"][0], "nested_input")
            check(not os.path.exists(m_nested),
                  "%s guard_dir mutation was not observable: nested input still present" % rule)
            h.mutations += 1
            h.mutated_rules.add(rule)
            # 8. stale-clear mutation for every rule
            rms = h.run(rule, "mut_stale", extra_env=FAIL_ENV[rule],
                        precreate="stale_files", mutate="stale")
            check(rms["rc"] != 0, "%s stale mutation should still fail on injected tool error" % rule)
            first_out = os.path.join(rms["workdir"], rms["outputs"][0])
            check(os.path.exists(first_out),
                  "%s stale-clear mutation was not observable: stale output was cleared" % rule)
            h.mutations += 1
            h.mutated_rules.add(rule)

        # 9. branch variants: BAM branch of ApplyBQSR + stats, mosdepth fast-mode off
        rbam = h.run("gatk_applybqsr", "bam_branch",
                     cfg_overrides={"config.alignment_ext": "bam",
                                    "config.recal_index_ext": "bam.bai"})
        check(rbam["rc"] == 0, "applybqsr BAM branch rc=%d stderr=%s" % (rbam["rc"], rbam["stderr"]))
        calls = parse_calls(rbam["log"])
        view = [c for c in calls if c["tool"] == "samtools" and "view" in c["argv"]]
        check(len(view) == 1, "applybqsr BAM branch expected one samtools view call")
        argv = view[0]["argv"]
        check("-b" in argv and "-C" not in argv,
              "applybqsr BAM branch expected -b without -C: %r" % (argv,))
        check(not any("cram,version=3.0" in a for a in argv),
              "applybqsr BAM branch must not pin CRAM in -O")
        check(any(".recal.bam##idx##" in a and ".recal.bam.bai" in a for a in argv),
              "applybqsr BAM branch output wiring wrong: %r" % (argv,))
        check(rbam["outputs"] == [
            "results/recalibrated/test/test.recal.bam",
            "results/recalibrated/test/test.recal.bam.bai",
        ], "applybqsr BAM branch outputs wrong: %r" % (rbam["outputs"],))
        assert_scratch_clean(rbam, "bam_branch")

        for stats_rule in ("samtools_stats_md", "samtools_stats_recal"):
            rbm = h.run(stats_rule, "bam_branch",
                        cfg_overrides={"config.alignment_ext": "bam"})
            check(rbm["rc"] == 0, "%s BAM branch rc=%d stderr=%s"
                  % (stats_rule, rbm["rc"], rbm["stderr"]))
            check(rbm["outputs"][0].endswith(".bam.stats"),
                  "%s BAM branch output path wrong: %r" % (stats_rule, rbm["outputs"]))
            check(rbm["inputs"][0].endswith(".md.bam")
                  or rbm["inputs"][0].endswith(".recal.bam"),
                  "%s BAM branch input path wrong: %r" % (stats_rule, rbm["inputs"]))
            verify_content(stats_rule, rbm)
            assert_scratch_clean(rbm, "bam_branch")

        rmf = h.run("mosdepth_recal", "fast_mode_off",
                    cfg_overrides={"config.mosdepth_fast_mode": "false"})
        check(rmf["rc"] == 0, "mosdepth fast-mode-off rc=%d stderr=%s"
              % (rmf["rc"], rmf["stderr"]))
        mcall = [c for c in parse_calls(rmf["log"]) if c["tool"] == "mosdepth"][0]
        check("--fast-mode" not in mcall["argv"],
              "mosdepth fast-mode-off still passed --fast-mode: %r" % (mcall["argv"],))
        check("-n" in mcall["argv"] and "--by" in mcall["argv"],
              "mosdepth fast-mode-off lost WGS -n/--by args: %r" % (mcall["argv"],))
        verify_content("mosdepth_recal", rmf)
        assert_scratch_clean(rmf, "fast_mode_off")

        # 10. empty snpEff DB guard and old double-brace regression mutation
        for rule in SNPEFF_RULES:
            rdb = h.run(rule, "empty_db", cfg_overrides={"config.snpeff_db": ""})
            check(rdb["rc"] != 0, "%s empty snpEff DB unexpectedly succeeded" % rule)
            check("config.snpeff_db is empty" in rdb["stderr"],
                  "%s empty snpEff DB diagnostic missing; stderr=%s" % (rule, rdb["stderr"]))
            calls = parse_calls(rdb["log"])
            check(not [c for c in calls if c["tool"] == "snpEff"],
                  "%s called snpEff despite an empty config.snpeff_db" % rule)
            assert_outputs_absent(rdb, "empty_db")
            assert_scratch_clean(rdb, "empty_db")
            # restore the old malformed shell guard and prove success is broken
            rold = h.run(rule, "mut_old_guard", mutate="old_snpeff_guard")
            check(rold["rc"] != 0,
                  "%s old double-brace guard mutation was not caught (rc=0)" % rule)
            old_calls = parse_calls(rold["log"])
            check(not [c for c in old_calls if c["tool"] == "snpEff"],
                  "%s called snpEff despite malformed old-style guard" % rule)
            assert_outputs_absent(rold, "old_guard")
            assert_scratch_clean(rold, "old_guard")
            h.mutations += 1
            h.mutated_rules.add(rule)
            # drop the .csv suffix from -csvStats: the stub writes the path
            # verbatim (like snpEff 5.4c), so the shell must fail closed
            rcsv = h.run(rule, "mut_csv_suffix", mutate="snpeff_csv_suffix")
            check(rcsv["rc"] != 0,
                  "%s snpEff -csvStats .csv suffix mutation was not caught" % rule)
            check("did not produce required output" in rcsv["stderr"],
                  "%s csv-suffix mutation diagnostic missing; stderr=%s"
                  % (rule, rcsv["stderr"]))
            check(".csv" in rcsv["stderr"],
                  "%s csv-suffix mutation diagnostic lacks .csv path; stderr=%s"
                  % (rule, rcsv["stderr"]))
            assert_outputs_absent(rcsv, "mut_csv_suffix")
            assert_scratch_clean(rcsv, "mut_csv_suffix")
            h.mutations += 1
            h.mutated_rules.add(rule)

        # 11. input-presence guard mutations (representative rules): without
        # the existence checks the shell reaches the stub, which fails on the
        # missing input, but the guard diagnostic is gone.
        for rule in ("fgbio_fastqtobam", "gatk_haplotypecaller", "snpeff_snpeff"):
            rmi = h.run(rule, "mut_input_presence_guard", missing_input=True,
                        mutate="input_presence_guard")
            check(rmi["rc"] != 0,
                  "%s input-presence guard mutation unexpectedly succeeded" % rule)
            check("not found" not in rmi["stderr"],
                  "%s input-presence guard mutation still emitted the removed guard diagnostic" % rule)
            check("STUB ERROR" in rmi["stderr"],
                  "%s input-presence guard mutation did not reach the stub; stderr=%s"
                  % (rule, rmi["stderr"]))
            assert_outputs_absent(rmi, "mut_input_presence_guard")
            assert_scratch_clean(rmi, "mut_input_presence_guard")
            h.mutations += 1
            h.mutated_rules.add(rule)

        # 12. read-group ID/PU/CN contract (upstream addReadgroupToMeta):
        # UMI ID=<sample> PU=consensus; non-UMI ID=<sample>.<lane> PU=<lane>;
        # optional CN from config.seq_center; mutation drops ${CN}.
        rg_default = {
            "bwa_mem_umi": "@RG\\tID:test\\tPU:consensus\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
            "bwa_mem": "@RG\\tID:test.L1\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
            "bwa_mem_split": "@RG\\tID:test.L1\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
            "bwa_mem2": "@RG\\tID:test.L1\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
            "bwa_mem2_split": "@RG\\tID:test.L1\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
        }
        rg_cn = {
            "bwa_mem_umi": "@RG\\tID:test\\tCN:BGI\\tPU:consensus\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
            "bwa_mem": "@RG\\tID:test.L1\\tCN:BGI\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
            "bwa_mem_split": "@RG\\tID:test.L1\\tCN:BGI\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
            "bwa_mem2": "@RG\\tID:test.L1\\tCN:BGI\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
            "bwa_mem2_split": "@RG\\tID:test.L1\\tCN:BGI\\tPU:L1\\tSM:test_test\\tLB:test\\tDS:fixtures/ref.fa\\tPL:ILLUMINA",
        }
        for rule in RG_RULES:
            r_def = h.run(rule, "rg_default")
            check(r_def["rc"] == 0, "%s rg_default rc=%d stderr=%s" % (rule, r_def["rc"], r_def["stderr"]))
            got = rg_value(r_def)
            check(got == rg_default[rule],
                  "%s default read group mismatch: expected %r got %r"
                  % (rule, rg_default[rule], got))
            r_cn = h.run(rule, "rg_seq_center", cfg_overrides={"config.seq_center": "BGI"})
            check(r_cn["rc"] == 0, "%s rg_seq_center rc=%d stderr=%s" % (rule, r_cn["rc"], r_cn["stderr"]))
            got_cn = rg_value(r_cn)
            check(got_cn == rg_cn[rule],
                  "%s seq_center read group mismatch: expected %r got %r"
                  % (rule, rg_cn[rule], got_cn))
            r_mut = h.run(rule, "mut_rg_cn", cfg_overrides={"config.seq_center": "BGI"},
                          shell_override=lambda s: s.replace("${CN}", ""))
            check(r_mut["rc"] == 0,
                  "%s rg_cn mutation unexpectedly failed: %s" % (rule, r_mut["stderr"]))
            got_mut = rg_value(r_mut)
            check(got_mut != rg_cn[rule] and "CN:BGI" not in (got_mut or ""),
                  "%s rg_cn mutation was not observable: %r" % (rule, got_mut))
            assert_scratch_clean(r_def, "rg_default")
            assert_scratch_clean(r_cn, "rg_seq_center")
            assert_scratch_clean(r_mut, "mut_rg_cn")
            h.mutations += 1
            h.mutated_rules.add(rule)

        print("  phase-1 branch coverage PASS: %d rules, %d executed runs, %d mutation self-tests"
              % (len(SELECTED), h.tests, h.mutations))
        print("  executed rules: " + ", ".join(SELECTED))
        return 0
    except AssertionError as exc:
        sys.stderr.write("FAIL: %s\n" % exc)
        return 1
    finally:
        h.cleanup()


if __name__ == "__main__":
    sys.exit(main())

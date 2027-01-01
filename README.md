# oxo-flow-sarek — WGS/WES germline and somatic variant calling

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-sarek-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-sarek-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-sarek-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-sarek/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-sarek/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> Official port of [`nf-core/sarek`](https://github.com/nf-core/sarek) @ `3.12.0` — the upstream tool stack at pinned versions with equivalent analysis steps (deliberate pin differences, e.g. bwa 0.7.17 / GATK 4.5.0.0, are documented per rule and in PORTING.md), invoked through oxo-flow. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Run the GATK best-practice variant-calling path for whole-genome and
whole-exome sequencing (WGS/WES) data, germline by default: FastQC quality
control, fastp trimming and splitting, BWA-MEM alignment with read-group
metadata, GATK MarkDuplicates with CRAM conversion, base quality score
recalibration (BQSR), single-sample HaplotypeCaller variant calling, CNN 1D
scoring with tranche filtering, VEP annotation (opt-in through the VEP-cache
gate: `vep_cache_ready = true` with a cache at `vep_dir_cache`), per-sample QC
(mosdepth, samtools stats, bcftools stats, vcftools TsTv/FILTER summaries)
and a final MultiQC report. You get CRAM alignments, recalibration tables,
filtered VCFs (annotated VCFs when the VEP cache is enabled), per-sample QC
reports and a MultiQC report.

Every optional upstream branch is ported alongside the default path and gated
by config flags: reference preparation (`prepare_reference`), the `bwa-mem2`
aligner (`aligner = "bwa-mem2"`), BAM output mode
(`save_output_as_bam = true` with `alignment_ext = "bam"` and
`recal_index_ext = "bam.bai"`), UMI consensus preprocessing
(`umi_read_structure = "3M2S+T"`, requires `split_parts = false` and
`mapped_bam = "0001"`), optional callers FreeBayes, Strelka2,
Manta, bcftools mpileup, TIDDIT (plus somatic TIDDIT/SVDB and somatic
FreeBayes / bcftools mpileup pair legs via `config/somatic_pairs.tsv`),
goleft indexcov (WGS only), DeepVariant, MuSE, MSIsensor-pro, CNVkit, LoFreq,
varlociraptor, ASCAT, Control-FREEC, MSIsensor2 and
NGSCheckMate (`call_*` / `tools_ngscheckmate`), and joint germline genotyping
with VQSR (`joint_germline = true`), per-chromosome scatter/gather for the
GATK steps (`scatter_gatk = true`), and per-caller VCF QC + VEP annotation
(auto-enabled with each `call_*` caller; VEP rules additionally require
`vep_cache_ready`). Upstream nf-core/sarek 3.12.0 defaults `params.tools` to
`null` (no variant caller or annotation tool selected). The port ships a
runnable germline default instead (`call_haplotypecaller = true`,
`annotate_vep = true`; set `call_haplotypecaller = false` and
`annotate_vep = false` for the upstream null-tools baseline), while the VEP
cache is user data that is not shipped here (upstream bundles it in its
container at `/.vep`). The port therefore keeps `annotate_vep = true` while
`vep_cache_ready = false` skips the VEP rules until a cache is staged at
`vep_dir_cache` and the flag is set; every other added branch appears only as
a skip until its flag is set. A default run without a cache is the port's
germline HaplotypeCaller plan minus VEP annotation.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.17.0** (the default `split_parts = true` path uses
the `output_pattern` primitive introduced on the 0.17 line; the 0.12–0.16
engines cannot run the default plan). Validated and CI-pinned on **oxo-flow
v0.38.0**; release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternatively via conda: `conda install -c bioconda oxo-flow-cli` (note: the
conda package may lag behind releases; other platform binaries are available
on the [releases page](https://github.com/Traitome/oxo-flow/releases)).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-sarek.git
cd oxo-flow-sarek
```

### 3. Requirements

- **Reference data (GRCh38, user-provided)** — point the `[config]` block of
  `main.oxoflow` at your bundle (or override on the command line, see Usage):
  - genome FASTA plus `.fai` and `.dict` (`fasta` / `fasta_fai` / `dict`);
  - a BWA index directory (`bwa_index_dir`) — and `bwa_mem2_index_dir` when
    using the `bwa-mem2` aligner (or build both with `prepare_reference = true`);
  - GATK bundle known-sites VCFs with `.tbi` (`dbsnp` + `dbsnp_tbi` and
    `known_indels` + `known_indels_tbi`): `dbsnp_146.hg38.vcf.gz`,
    `Mills_and_1000G_gold_standard.indels.hg38.vcf.gz`,
    `Homo_sapiens_assembly38.known_indels.vcf.gz`;
  - the 1000G omni2.5 SNP VCF (`known_snps` + `known_snps_tbi`): required
    by the default GATK FilterVariantTranches resource set (upstream
    `known_sites_snps` = dbSNP + known_snps) and by joint germline VQSR;
  - Mutect2 contamination estimation only: a common-variant sites VCF + `.tbi`
    (`contamination_resource` / `contamination_resource_tbi`, e.g. the
    upstream gnomAD `af-only-gnomad.hg38.vcf.gz`), required by GATK
    GetPileupSummaries;
  - NGSCheckMate only: the SNP position BED (`ngscheckmate_bed`);
  - a VEP cache (GRCh38, homo_sapiens, cache version 112 — must match the
    ensembl-vep 112 binary in envs/vep.yaml; upstream 3.12.0 pins
    ensembl-vep 116.3 with GRCh38 cache 116, a deliberate port pin
    difference; a gtf2vep-built subset cache works too) at `vep_dir_cache` +
    `vep_cache_ready = true` for the
    annotation step (upstream fails hard without the cache; the port gates
    the VEP rules on the flag instead, so with the shipped
    `vep_cache_ready = false` VEP annotation is skipped; `annotate_vep = true`
    still requests it, and setting `annotate_vep = false` opts out
    explicitly).
  The shipped reference defaults (`REPLACE_WITH_GRCh38_BUNDLE/...` and
  `REPLACE_WITH_VEP_CACHE`) are clearly marked placeholders, not bundled
  data; point them at your local bundle in `[config]` or override with
  `--arg` (concrete command under Usage). Rule shells fail fast with a clear
  message naming the missing or empty setting instead of staging a missing
  file.
- **Input reads** — paired-end FASTQ at `raw/{sample}_R1.fastq.gz` and
  `raw/{sample}_R2.fastq.gz`; the sample list comes from `[[sample_groups]]`
  (fixture samples `test`/`test2`) or `--samples` (see Usage). fastp splits
  reads into parts of `split_fastq` read pairs (~50M default): the default
  `split_parts = true` path discovers and aligns every emitted part (no input
  cap; requires `mapped_bam = "sorted"`), while `split_parts = false` aligns
  only part 0001 (~50M-pair single-part cap) and requires
  `mapped_bam = "0001"` (not auto-adjusted). `split_parts = false` is not a
  validated configuration on engines older than 0.17.
- **Compute** — up to 24 CPUs / 72 GB per rule (BWA-MEM/BWA-MEM2: 24 threads /
  30G; MuSE call/sump, LoFreq, MSIsensor-pro and MSIsensor2: 12 threads / 72G;
  VEP/snpEff: 6 threads / 36G).
- **Tools / environments** — every computational rule declares a pinned conda
  environment under `envs/`. **Conda or mamba is required**; `oxo-flow run`
  creates each content-addressed environment (`<name>-<hash8>`) from its spec
  on first use and reuses it. `oxo-flow env list main.oxoflow` lists the
  declared rule environments; on engine v0.38.0
  `oxo-flow env check main.oxoflow` validates the declared specs and backend
  availability only — it does not build environments and does **not** verify
  that a content-addressed environment is already installed (it can report
  all ✓ when none of the sarek `<name>-<hash8>` envs exist). To check
  installed environments use `conda env list` (look for `<name>-<hash8>`) or
  the env names printed when `oxo-flow run` builds them. For
  pre-staged/offline hosts create the exact runtime env with `conda env
  create -n <yaml-name>-<sha256(envs/<spec>)[:8]> -f envs/<spec>` (for
  example `bwa-samtools-6f827638` for `envs/bwa-samtools.yaml`, the SHA-256 of
  the spec bytes). No container runtime is required. The opt-in DeepVariant
  branch uses `envs/deepvariant.yaml` (prebuilt 1.10.0 binaries/models
  fetched and
  checksum-verified at env build time; see `PORTING.md` for the artifact
  cache details). **Host requirement:** the official 1.10.0 native modules
  require **GLIBC >= 2.34**; hosts with older glibc (for example Rocky Linux
  8 / glibc 2.28) build the env but the native entrypoints exit with an
  explicit `GLIBC >= 2.34` message. Run this opt-in branch on a glibc
  >= 2.34 host or build DeepVariant from source against the host glibc.
- **Disk** — `results/` grows with per-sample CRAMs, VCFs and reports; the
  GRCh38 reference bundle and VEP cache require substantial disk space of
  their own.

## Usage

```bash
# 1. Install oxo-flow (see Installation).
# 2. Preview the shipped fixture configuration (raw/test + raw/test2,
#    GRCh38 bundle and VEP cache placeholders, germline/BWA-MEM default):
oxo-flow validate main.oxoflow
oxo-flow lint main.oxoflow
oxo-flow dry-run main.oxoflow --samples first:1
# 3. Run your own data (concrete reference/cohort overrides below):
#    see "Run on your own data".
# 4. Run a subset:
oxo-flow run main.oxoflow -t multiqc --samples first:2
```

The bundled fixtures (`raw/test_R1.fastq.gz` / `raw/test_R2.fastq.gz`, from
nf-core/test-datasets; `raw/test2_R1.fastq.gz` / `raw/test2_R2.fastq.gz` are
symlinks to the same files for the default two-sample cohort) let you exercise
the plan from FastQC through BWA-MEM; an actual alignment needs a GRCh38 BWA
index (`bwa_index_dir`), and BQSR/HaplotypeCaller/VEP need the GATK bundle
files and a VEP cache. For synthetic-fixture FilterVariantTranches runs,
`test/fixtures/filtervarianttranches_fixture_resources.vcf.gz` (+ `.tbi`)
contains the 21 chr21 SNP sites called from these bundled reads on Broad
GRCh38; set `vqsr_snp_resources` / `vqsr_snp_resources_tbi` to it only for
fixture runs (real deployments leave the `vqsr_*` lists empty and keep the
Broad dbSNP + known-indels + known_snps defaults).

### Run on your own data

**Reads and sample cohort.** The workflow reads paired FASTQs from fixed
paths `raw/<sample>_R1.fastq.gz` and `raw/<sample>_R2.fastq.gz` relative to
the workflow directory; add your files there (or symlink them in, e.g.
`ln -sf /data/project/reads/P1_R1.fastq.gz raw/P1_R1.fastq.gz`). Declare the
cohort in a sheet with `name` and comma-separated `samples`:

```tsv
name	samples
cohort	P1,P2
```

Select it per run with `--samples @samples.tsv` (replaces the declared
sample set) or filter the default fixture cohort with `--samples test,test2` /
`--samples first:2`. For a permanent setup edit `[[sample_groups]]` in
`main.oxoflow`.

**Reference bundle (mandatory keys for the default germline path).** Point
`fasta`, `fasta_fai`, `dict`, `bwa_index_dir`, `dbsnp`, `dbsnp_tbi`,
`known_indels` and `known_indels_tbi` at your GRCh38 GATK bundle. `known_indels`
and `known_indels_tbi` are TOML arrays; pass array overrides as JSON lists:

```bash
oxo-flow dry-run main.oxoflow --samples @samples.tsv \
    --arg fasta=/data/ref/GRCh38/Homo_sapiens_assembly38.fasta \
    --arg fasta_fai=/data/ref/GRCh38/Homo_sapiens_assembly38.fasta.fai \
    --arg dict=/data/ref/GRCh38/Homo_sapiens_assembly38.dict \
    --arg bwa_index_dir=/data/ref/GRCh38/BWAIndex/ \
    --arg dbsnp=/data/ref/GRCh38/dbsnp_146.hg38.vcf.gz \
    --arg dbsnp_tbi=/data/ref/GRCh38/dbsnp_146.hg38.vcf.gz.tbi \
    --arg 'known_indels=["/data/ref/GRCh38/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz","/data/ref/GRCh38/Homo_sapiens_assembly38.known_indels.vcf.gz"]' \
    --arg 'known_indels_tbi=["/data/ref/GRCh38/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi","/data/ref/GRCh38/Homo_sapiens_assembly38.known_indels.vcf.gz.tbi"]' \
    --arg out_dir=/data/project/results
# replace dry-run with run (flags such as -j 8 / --samples come before or
# alongside --arg flags; overrides are applied to the config)
oxo-flow run main.oxoflow -j 8 --samples @samples.tsv \
    --arg fasta=/data/ref/GRCh38/Homo_sapiens_assembly38.fasta \
    --arg fasta_fai=/data/ref/GRCh38/Homo_sapiens_assembly38.fasta.fai \
    --arg dict=/data/ref/GRCh38/Homo_sapiens_assembly38.dict \
    --arg bwa_index_dir=/data/ref/GRCh38/BWAIndex/ \
    --arg dbsnp=/data/ref/GRCh38/dbsnp_146.hg38.vcf.gz \
    --arg dbsnp_tbi=/data/ref/GRCh38/dbsnp_146.hg38.vcf.gz.tbi \
    --arg 'known_indels=["/data/ref/GRCh38/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz","/data/ref/GRCh38/Homo_sapiens_assembly38.known_indels.vcf.gz"]' \
    --arg 'known_indels_tbi=["/data/ref/GRCh38/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi","/data/ref/GRCh38/Homo_sapiens_assembly38.known_indels.vcf.gz.tbi"]' \
    --arg out_dir=/data/project/results
```

To build the FASTA index, sequence dictionary and BWA index from your FASTA
instead, set `prepare_reference = true` and point `fasta_fai`, `dict` and
`bwa_index_dir` at the generated `results/reference/` outputs.

**Optional branches.** Enable callers with `--arg call_freebayes=true` etc.;
VEP annotation additionally requires `vep_dir_cache` (a version-112 GRCh38
cache) and `--arg vep_cache_ready=true`; the default FilterVariantTranches
path and joint germline need `known_snps` / `known_snps_tbi` (with `dbsnp`
and `known_indels`); somatic callers use pairs in `config/somatic_pairs.tsv`
(`pair_id`, `experiment`=tumor, `control`=normal; empty control = tumor-only).
Coupled settings must be changed together (the workflow does not auto-adjust
them):
- BAM output mode: `--arg save_output_as_bam=true --arg alignment_ext=bam --arg recal_index_ext=bam.bai`.
  Setting only `save_output_as_bam=true` leaves BQSR/calling inputs looking
  for CRAM and drops those rules from the plan as unreachable.
- Single-part alignment: `--arg split_parts=false --arg mapped_bam=0001`.
  Setting only `split_parts=false` leaves MarkDuplicates and downstream
  calling waiting on `{sample}.sorted.bam` and unreachable.
- UMI consensus: `--arg umi_read_structure=3M2S+T --arg split_parts=false --arg mapped_bam=0001`.
  UMI is unsupported with `split_parts = true`: with the default
  `split_parts = true`, both fastp rules are skipped while the split-part
  merge is scheduled, so the plan gives no fastp parts and fails at runtime.
The default `split_parts = true` aligns every fastp part (no input cap). See
Configuration for all 111 keys.

### Outputs and QC

Representative deliverables under `out_dir` (default `results/`):

- `preprocessing/` — `fastp/` trimmed/split FASTQ parts, `umi/` UMI
  consensus/grouped BAMs, `mapped/` alignment BAMs, `markduplicates/`
  markdup BAM/CRAM + metrics, `recal_table/` BQSR tables.
- `recalibrated/` — BQSR recalibrated alignments
  (`{sample}/{sample}.recal.{alignment_ext}` + matching `.crai`/`.bam.bai`
  index) consumed by all variant callers.
- `reports/` — `fastqc/`, `fastp/`, `mosdepth/`, `markduplicates/`,
  `samtools/`, `bcftools/`, `vcftools/`, `EnsemblVEP/`, `snpeff/`,
  `ngscheckmate/`, `umi/`.
- `variant_calling/` — per-caller VCFs/GVCFs (`haplotypecaller/`,
  `deepvariant/`, `freebayes/`, `strelka/`, `manta/`, `tiddit/`,
  `mutect2/`, `muse/`, `cnvkit/`, `ascat/`, `controlfreec/`,
  `msisensor2/`, `msisensorpro/`, `lofreq/`, `varlociraptor/`, `indexcov/`,
  `bcftools/`, `bcftoolssomatic/`, `freebayessomatic/`, `mantasomatic/`, ...)
  and joint-germline files under
  `variant_calling/haplotypecaller/joint_variant_calling/`
  (`joint_germline*.vcf.gz`, VQSR tranches/recal tables).
- `intervals/` — combined target intervals `target.bed` + `.bed.gz`/`.tbi`
  from the always-on `prepare_intervals` rule (`config.intervals` or contigs
  derived from `fasta_fai`), plus per-chromosome BEDs when `scatter_gatk = true`;
  `intermediates/` — Mutect2 contamination pileup/contamination/segmentation
  tables when `contamination_estimation = true`, and
  `intermediates/variant_calling/mantasomatic/{pair}/` Manta
  `candidate_small_indels` VCFs consumed by Strelka somatic when
  `call_manta_somatic = true`.
- `annotation/` — per-caller VEP/snpEff-annotated VCFs when enabled;
  `reference/` — reference preparation outputs when `prepare_reference=true`.
- `multiqc_report.html` (+ `multiqc_data/`, `multiqc_plots/`) at `out_dir` —
  aggregated MultiQC report.

**QC checklist before interpreting variants:**

- **Read/mapping quality:** FastQC, fastp/part metrics, mosdepth coverage
  (especially WES target coverage), samtools flagstat/stats.
- **Duplicates/recalibration:** MarkDuplicates metrics and BQSR reports
  (recalibration before variant calls).
- **Variant call quality:** bcftools/vcftools TsTv and FILTER summaries,
  VQSR/tranche counts for joint germline, caller-specific QC; confirm VEP
  cache version matches `vep_cache_version=112` when annotation is enabled.
- **Somatic pairs:** verify `config/somatic_pairs.tsv` orientation
  (tumor/normal) and contamination resources before trusting somatic calls.
- **MultiQC:** review all active sections together; fixture runs are tiny
  synthetic data (21 chr21 SNPs) and not biological truth.

### Configuration

All 111 `[config]` keys are listed below with defaults and units/allowed
values. Defaults mirror nf-core/sarek 3.12.0 except clearly marked fixture/
placeholder values (`REPLACE_WITH_GRCh38_BUNDLE/...`, `REPLACE_WITH_VEP_CACHE`)
and port-specific helpers (`split_parts = true`, `merge_wait_timeout`,
`msisensorpro_scan_ready`, `force_call_alleles`). `intervals` and
`vep_include_fasta` implement upstream `params.intervals` and
`params.vep_include_fasta` (defaults empty / `false`). Note `known_indels` and
`known_indels_tbi` are TOML arrays that must be updated together, and
`chromosomes` must match the reference `.fai` contigs when `scatter_gatk=true`.

#### Run, input, trimming and QC

| key | default | allowed / units / notes |
|---|---|---|
| `out_dir` | "results" | directory; output root |
| `genome` | "GRCh38" | string; genome build label (GRCh38) |
| `aligner` | "bwa-mem" | `bwa-mem` (default) or `bwa-mem2` |
| `trim_fastq` | false | bool; run fastp trimming even without splitting |
| `split_fastq` | 50000000 | int; read pairs per fastp part (`--split_by_lines = split_fastq * 4`); ~50M default |
| `split_parts` | true | bool; default true — discover all fastp parts and align/merge every part (no input cap; requires `mapped_bam="sorted"`); false forces single-part path (only part 0001, ~50M-pair cap) and **requires `mapped_bam="0001"`** (not auto-set) |
| `mapped_bam` | "sorted" | string; mapped-BAM stem fed to MarkDuplicates: `sorted` with `split_parts=true`, `0001` when `split_parts=false`; set together with `split_parts` (not auto-adjusted) |
| `merge_wait_timeout` | 1800 | int; seconds to wait for split parts/part BAMs before failing closed |
| `length_required` | 15 | int; fastp minimum read length (bp; 0 = tool default) |
| `wes` | false | bool; WES mode (mosdepth, deepvariant model, Strelka/Manta `--exome`, GenomicsDBImport `--merge-input-intervals`, Control-FREEC/CNVkit mode) |
| `save_output_as_bam` | false | bool; publish BAM instead of CRAM; **requires `alignment_ext="bam"` and `recal_index_ext="bam.bai"`** (set all three together) |
| `joint_germline` | false | bool; joint GVCF genotyping (GenomicsDBImport + GenotypeGVCFs + VQSR) |
| `gatk_pcr_indel_model` | "CONSERVATIVE" | GATK PCR indel model (`CONSERVATIVE`, ...) |
| `seq_platform` | "ILLUMINA" | string; read-group PL value |
| `seq_center` | (empty) | string; optional read-group CN value (`CN:<value>` field inserted only when non-empty; upstream `params.seq_center`, default null) |
| `skip_fastqc` | false | bool; skip this QC/output step |
| `skip_mosdepth` | false | bool; skip this QC/output step |
| `mosdepth_fast_mode` | true | bool; WGS mosdepth `--fast-mode` |
| `skip_samtools` | false | bool; skip this QC/output step |
| `skip_bcftools` | false | bool; skip this QC/output step |
| `skip_vcftools` | false | bool; skip this QC/output step |
| `skip_multiqc` | false | bool; skip this QC/output step |
| `alignment_ext` | "cram" | string; `cram` (default) or `bam` when `save_output_as_bam=true`; must match `recal_index_ext` |
| `recal_index_ext` | "cram.crai" | string; matching recalibration index extension: `cram.crai` (default) or `bam.bai` in BAM mode |
| `umi_read_structure` | (empty) | string; fgbio read structure (empty = UMI flow off; e.g. `3M2S+T`); **requires `split_parts=false` and `mapped_bam="0001"`** |
| `group_by_umi_strategy` | "Adjacency" | string; UMI grouping strategy (upstream default) |
| `joint_interval_name` | "whole_genome" | string; joint-genotyping interval name |
| `scatter_gatk` | false | bool; per-chromosome scatter/gather for BQSR/ApplyBQSR/HaplotypeCaller/joint GenotypeGVCFs |
| `chromosomes` | `[ "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY", "chrM", ]` | list; chromosomes for scatter_gatk; keep in sync with the reference `.fai` |

#### Sample metadata

| key | default | allowed / units / notes |
|---|---|---|
| `patient` | "test" | string; sample patient id (upstream meta.patient) |
| `sex` | "XX" | `XX` or `XY`; sample sex (used by ASCAT/sex-dependent tools) |
| `status` | 0 | int; sample status (upstream meta.status; 0 = normal/germline default) |
| `lane` | "L1" | string; lane id used in read-group ID (`{sample}.{lane}`) and non-UMI PU (`{lane}`); ignored for UMI alignment, whose ID is `{sample}` and PU is `consensus` as upstream |

#### Reference, VEP and snpEff

| key | default | allowed / units / notes |
|---|---|---|
| `vep_genome` | "GRCh38" | string; VEP genome (GRCh38) |
| `vep_species` | "homo_sapiens" | string; VEP species (homo_sapiens) |
| `vep_custom_args` | "--everything --filter_common --per_gene --total_length --offline --format vcf" | string; extra arguments appended to every VEP invocation (upstream `params.vep_custom_args` default); override with `--arg` to change VEP behavior |
| `vep_include_fasta` | false | bool; pass `--fasta <config.fasta>` (staging and validating `fasta` + `fasta_fai`) to every VEP call; upstream `params.vep_include_fasta` default false; false omits `--fasta` |
| `vep_cache_version` | 112 | int; VEP cache version; must match the ensembl-vep binary in envs/vep.yaml (112); upstream 3.12.0 pins ensembl-vep 116.3 / cache 116 (deliberate pin difference) |
| `vep_dir_cache` | "REPLACE_WITH_VEP_CACHE" | path; VEP cache directory (user data; placeholder default must be overridden) |
| `vep_cache_ready` | false | bool; gate for VEP rules; true only after staging a matching cache at vep_dir_cache |
| `annotate_snpeff` | false | bool; annotate every caller VCF with snpEff |
| `snpeff_db` | (empty) | string; snpEff database name (e.g. GRCh38.99); required when annotate_snpeff=true |
| `snpeff_data_ready` | false | bool; user has staged the snpEff data directory |
| `annotate_vep` | true | bool; request VEP annotation (port default true; upstream `params.tools` defaults to null; rules still need vep_cache_ready=true) |
| `intervals` | (empty) | path; optional uncompressed, tab-separated, coordinate-sorted/grouped target BED consumed by `prepare_intervals` (empty = derive whole-genome `[0, contig_length)` intervals from `fasta_fai`, matching upstream `params.intervals` default) |
| `fasta` | `"REPLACE_WITH_GRCh38_BUNDLE/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta"` | path; GRCh38 genome FASTA (clearly marked placeholder default; override with --arg) |
| `fasta_fai` | `"REPLACE_WITH_GRCh38_BUNDLE/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta.fai"` | path; FASTA index (`.fai`) |
| `dict` | `"REPLACE_WITH_GRCh38_BUNDLE/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.dict"` | path; sequence dictionary (`.dict`) |
| `bwa_index_dir` | `"REPLACE_WITH_GRCh38_BUNDLE/Sequence/BWAIndex/"` | directory; BWA index directory |
| `dbsnp` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/dbsnp_146.hg38.vcf.gz"` | path; dbSNP VCF for BQSR/VQSR |
| `dbsnp_tbi` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/dbsnp_146.hg38.vcf.gz.tbi"` | path; dbSNP index |
| `known_indels` | `[ "REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz", "REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/Homo_sapiens_assembly38.known_indels.vcf.gz", ]` | list; known-indels VCF paths (TOML array; update `known_indels_tbi` together) |
| `known_indels_tbi` | `[ "REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi", "REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/Homo_sapiens_assembly38.known_indels.vcf.gz.tbi", ]` | list; matching known-indels indexes |
| `prepare_reference` | false | bool; build BWA/BWAmem2 index + `.dict` + `.fai` into `results/reference/` |
| `bwa_mem2_index_dir` | `"REPLACE_WITH_GRCh38_BUNDLE/Sequence/BWAmem2Index/"` | directory; BWA-MEM2 index directory (used when `aligner="bwa-mem2"`) |

#### Variant callers and scoring

| key | default | allowed / units / notes |
|---|---|---|
| `call_haplotypecaller` | true | bool; GATK HaplotypeCaller germline calling (default true) |
| `call_freebayes` | false | bool; FreeBayes caller |
| `call_strelka` | false | bool; Strelka2 germline caller |
| `call_manta` | false | bool; Manta SV caller |
| `call_mpileup` | false | bool; bcftools mpileup caller |
| `call_tiddit` | false | bool; TIDDIT SV caller |
| `call_indexcov` | false | bool; goleft indexcov (WGS) |
| `call_deepvariant` | false | bool; DeepVariant caller (needs glibc >= 2.34 host) |
| `call_mutect2` | false | bool; GATK Mutect2 somatic/tumor-only caller (pairs from config/somatic_pairs.tsv) |
| `force_call_alleles` | (empty) | path; bgzip'd alleles VCF for Mutect2 `--alleles` (empty = off) |
| `call_strelka_somatic` | false | bool; Strelka2 somatic (paired) |
| `call_manta_somatic` | false | bool; Manta somatic (paired) |
| `call_muse` | false | bool; MuSE tumor-normal somatic caller |
| `call_msisensorpro` | false | bool; MSIsensor-pro scan + msisomatic |
| `msisensorpro_scan_ready` | false | bool; user supplies an msi-scan list (skip scan rule) |
| `msisensorpro_scan` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/MSIsensorPro/Homo_sapiens_assembly38.msisensor_scan.list"` | path; msi-scan list path |
| `call_cnvkit` | false | bool; CNVkit CNV calling |
| `cnvkit_targets` | (empty) | path; target BED passed as `--targets` to `cnvkit.py batch` when set (required for WES hybrid; optional for WGS; upstream supplies `intervals_bed_combined`; not auto-wired to `prepare_intervals`) |
| `call_lofreq` | false | bool; LoFreq SNV/indel caller (cohort fan-out over every sample; upstream wires LoFreq only on the tumor-only path) |
| `call_ascat` | false | bool; ASCAT somatic copy number/purity |
| `ascat_alleles` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/ASCAT/G1000_alleles_hg38_chr22.txt"` | path; G1000 allele files prefix/directory |
| `ascat_loci` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/ASCAT/G1000_loci_hg38_chr22.txt"` | path; G1000 loci files prefix/directory |
| `ascat_purity` | (empty) | float; optional manual ASCAT purity (`rho_manual`); **empty string (default) = estimate**; a numeric value including `0` is passed explicitly to runAscat |
| `ascat_ploidy` | (empty) | int/float; optional manual ASCAT ploidy (`psi_manual`); **empty string (default) = estimate**; a numeric value including `0` is passed explicitly to runAscat |
| `ascat_penalty` | "70" | float; ASCAT penalty |
| `ascat_genome` | "hg38" | string; ASCAT genomeVersion (hg19, hg38) |
| `ascat_min_base_qual` | "20" | int; ASCAT alleleCounter `min_base_qual` (upstream `params.ascat_min_base_qual`; empty omits the helper argument, which then keeps the ASCAT default) |
| `ascat_min_map_qual` | "35" | int; ASCAT alleleCounter `min_map_qual` (upstream `params.ascat_min_map_qual`; empty omits the helper argument) |
| `ascat_min_counts` | "10" | int; ASCAT alleleCounter `minCounts` (upstream `params.ascat_min_counts`; empty omits the helper argument) |
| `ascat_loci_gc` | (empty) | path; optional GC-content file or directory containing exactly one GC file for ASCAT LogR correction (`ascat.correctLogR` `GCcontentfile`; upstream `params.ascat_loci_gc`, consumed only by `ascat.correctLogR` at `modules/nf-core/ascat/main.nf:43-44,170,175`, not by `prepareHTS`; non-empty must exist and the correction plot is emitted; empty omits the argument and upstream warns only when both GC and RT are absent) |
| `ascat_loci_rt` | (empty) | path; optional replication-timing file or directory containing exactly one RT file for combined GC+RT correction (`rt_input`); requires non-empty `ascat_loci_gc` (the port fails closed on RT without GC; upstream silently ignores RT alone with no warning — its warning fires only when both `ascat_loci_gc` and `ascat_loci_rt` are absent) |
| `call_controlfreec` | false | bool; Control-FREEC somatic CNV calling |
| `cf_ploidy` | "2" | int; Control-FREEC ploidy |
| `cf_coeff` | 0.05 | float; Control-FREEC coefficient |
| `cf_contamination` | 0 | float; Control-FREEC contamination |
| `cf_contamination_adjustment` | false | bool; Control-FREEC contamination adjustment |
| `cf_mincov` | 0 | int; Control-FREEC minimum coverage |
| `cf_minqual` | 0 | int; Control-FREEC minimum base quality |
| `cf_window` | (empty) | int; Control-FREEC window size (bp) |
| `call_msisensor2` | false | bool; MSIsensor2 tumor-only MSI scoring |
| `msisensor2_models` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/MSIsensor2/models_hg38.tar.gz"` | path; models tarball (unpacks to models/; hg19 17-site fixture shipped) |
| `call_varlociraptor` | false | bool; Varlociraptor statistical calling (germline + tumor-only legs; somatic pair leg not ported) |
| `varlociraptor_fdr` | 0.05 | float; Varlociraptor FDR threshold |
| `varlociraptor_contamination` | 0.0 | float in [0,1]; port-global tumor contamination fraction rendered into the upstream `?contamination` template placeholder; upstream has no default and errors when a tumor sample omits the samplesheet `contamination` field (`assets/schema_input.json:106-110`, `subworkflows/local/samplesheet_to_channel/main.nf:458-459`), so the port's global 0.0 default is a documented deviation; invalid/non-numeric values fail closed |
| `contamination_estimation` | false | bool; Mutect2 GetPileupSummaries/CalculateContamination estimation |
| `contamination_resource` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/af-only-gnomad.hg38.vcf.gz"` | path; common-variant sites VCF for contamination estimation |
| `contamination_resource_tbi` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/af-only-gnomad.hg38.vcf.gz.tbi"` | path; index for contamination_resource |
| `tools_ngscheckmate` | false | bool; NGSCheckMate sample-identity QC |
| `freebayes_filter` | 30 | number; QUAL threshold for FreeBayes VCF filtering (upstream default `30`; interpolated as `QUAL > {value}`) |
| `ngscheckmate_bed` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/NGSCheckMate/SNP_GRCh38_hg38_wChr.bed"` | path; NGSCheckMate SNP position BED |
| `known_snps` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/1000G_omni2.5.hg38.vcf.gz"` | path; 1000G omni2.5 SNP VCF for the default FilterVariantTranches resource set and joint VQSR |
| `known_snps_tbi` | `"REPLACE_WITH_GRCh38_BUNDLE/Annotation/GATKBundle/1000G_omni2.5.hg38.vcf.gz.tbi"` | path; index for known_snps |
| `vqsr_snp_resources` | [] | list; FilterVariantTranches SNP resource VCFs (empty = Broad dbSNP/known-indels/known_snps; use fixture resource for synthetic fixture runs) |
| `vqsr_snp_resources_tbi` | [] | list; matching SNP resource indexes |
| `vqsr_indel_resources` | [] | list; FilterVariantTranches indel resource VCFs |
| `vqsr_indel_resources_tbi` | [] | list; matching indel resource indexes |

## Fidelity

Rows cover every upstream process/rule on the default main execution path plus
every ported optional branch (gated by config flags; branch defaults are noted
in the table — e.g. `split_parts = true` is on by default). "not ported" rows
carry a reason + evidence.

| Upstream process/rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| FASTQC | `fastqc` | fastqc 0.13.0 (envs/fastqc.yaml; wave image `community.wave.seqera.io/library/fastqc:0.13.0--b342db7b694c9af4` — upstream `modules/nf-core/fastqc/main.nf` @ 3.12.0; the pre-rebaseline biocontainers 0.12.1 image is retired) | same FastQC invocation; the port passes an explicit `--outdir "$SCRATCH/res"` and moves the validated html/zip outputs to the declared paths — FastQC 0.13 writes each input's report next to that input file by default, so the scratch-staged symlinks would otherwise land in scratch instead of the repo cwd |
| FASTP | `fastp` | fastp 1.1.0 | upstream default trimming/splitting module (TrimGalore does not exist in 3.12.0 — `grep -ri trimgalore` over the upstream tree is empty; the `--trim_fastq_trimgalore` param was dropped in 3.10.0) |
| BWA_MEM | `bwa_mem` | bwa 0.7.17 (envs/bwa-samtools.yaml; the same env serves the prepare_reference `bwa_index` rule — upstream's container image ships 0.7.19, a deliberate pin difference documented in PORTING.md) | upstream default aligner is `bwa-mem`, not `bwa-mem2`; read group from `workflows/sarek.nf:656-675` (`addReadgroupToMeta`); non-UMI ext.args from `conf/modules/aligner.config:68` `-K 100000000 -Y -R <read_group>` plus `-B 3` for tumor `meta.status == 1` (BWA-MEM mismatch penalty lowered from its default 4 to 3; not ported — see deviations): non-UMI ID `{sample}.{lane}`, PU `{lane}`, SM `{config.patient}_{sample}`, LB `{sample}`, DS `{config.fasta}`, PL `{config.seq_platform}`, optional CN `{config.seq_center}` (flowcell ID prefix not ported — see deviations); prefix `{meta.id}.{reads[0] token}` = `test.0001` under split_fastq; the same env pins samtools 1.21 + htslib 1.21 (the newest zlib-1.2-compatible pair for bwa 0.7.17; samtools 1.22+ requires libzlib >=1.3.1) |
| BWA_MEM2 | `bwa_mem2` | bwa-mem2 2.2.1 | `aligner = "bwa-mem2"` (upstream `params.aligner`); same `-K 100000000 -Y -R` args as BWA_MEM; shares bwa_mem's output path — the two rules are mutually exclusive via `when`, all downstream rules are unchanged; index from `bwa_mem2_index_dir` |
| GATK4_MARKDUPLICATES | `gatk_markduplicates` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pins at this tag are gatk4-lite 4.7.0.0 (most modules) and gatk4 4.5.0.0 (cnnscorevariants)) | default CRAM branch (`save_output_as_bam=false`) |
| GATK4_MARKDUPLICATES (BAM branch) | `gatk_markduplicates_bam` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pins at this tag are gatk4-lite 4.7.0.0 (most modules) and gatk4 4.5.0.0 (cnnscorevariants)) | `save_output_as_bam = true`; `--CREATE_INDEX true`, no CRAM conversion; `.md.bai` renamed to `.md.bam.bai` (upstream BAM_MERGE_INDEX_SAMTOOLS); downstream rules read `{config.alignment_ext}` / `{config.recal_index_ext}` (required together with `save_output_as_bam = true`: `"bam"` / `"bam.bai"`) |
| MOSDEPTH (post-MD) | `mosdepth_md` (WGS) / `mosdepth_md_wes` (WES) | mosdepth 0.3.14 (exact env pin) | `when` selects `!config.wes` vs `config.wes`. WGS: ext.prefix `{meta.id}.md`, `-n --by 500` + `--fast-mode` (`--fast-mode` additionally gated on `config.mosdepth_fast_mode`, upstream 3.12.0 #2351, default true) → regions BED/CSI. WES: upstream ext.args is empty, so the twin runs mosdepth without `-n/--by/--fast-mode` and publishes the actual per-base BED/CSI outputs instead of failing on missing regions |
| SAMTOOLS_STATS (post-MD) | `samtools_stats_md` | samtools 1.24 | ext.prefix `{meta.id}.md.{alignment_ext}`; 1.24 is the version in the `htslib_samtools` stats/index images (the BWA env pins samtools 1.21 + htslib 1.21 for bwa 0.7.17's zlib-1.2 ABI) |
| GATK4_BASERECALIBRATOR | `gatk_baserecalibrator` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pins at this tag are gatk4-lite 4.7.0.0 (most modules) and gatk4 4.5.0.0 (cnnscorevariants)) | known-sites = dbsnp + Mills gold standard + known indels (GRCh38); single whole-genome job by default; per-chromosome jobs under `scatter_gatk = true` (see the scatter/gather row) |
| GATK4_APPLYBQSR | `gatk_applybqsr` | gatk4 4.5.0.0 + samtools 1.14 (envs/gatk4.yaml; upstream module pins at this tag are gatk4-lite 4.7.0.0 (most modules) and gatk4 4.5.0.0 (cnnscorevariants)) | streaming form (upstream 3.12.0 #2318 `bam_applybqsr`): GATK emits BAM on stdout, `samtools view --write-index` writes the CRAM + index — CRAM pinned `-O cram,version=3.0` (explicit CRAM 3.0: GATK 4.5's htsjdk rejects CRAM 3.1; the GATK4 env pins samtools/htslib 1.14); BAM branch uses `-b`; single whole-genome job by default; per-chromosome jobs under `scatter_gatk = true` (see the scatter/gather row) |
| SAMTOOLS_INDEX (recal) | — (collapsed into `gatk_applybqsr`) | — | the 3.12.0 streaming form writes the index inside the ApplyBQSR rule via `samtools view --write-index` (upstream #2318); the standalone `samtools_index_recal` rule is retired and `mosdepth_recal` now edges on the stream-produced `.crai` |
| MOSDEPTH (recal) | `mosdepth_recal` (WGS) / `mosdepth_recal_wes` (WES) | mosdepth 0.3.14 (exact env pin) | ext.prefix `{meta.id}.recal`; same WGS regions vs WES per-base split and `config.mosdepth_fast_mode` gating (#2351) |
| SAMTOOLS_STATS (recal) | `samtools_stats_recal` | samtools 1.24 | ext.prefix `{meta.id}.recal.{alignment_ext}` |
| GATK4_HAPLOTYPECALLER | `gatk_haplotypecaller` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pins at this tag are gatk4-lite 4.7.0.0 (most modules) and gatk4 4.5.0.0 (cnnscorevariants)) | port default `call_haplotypecaller=true` (upstream `params.tools` defaults to `null`; see above); single-sample mode (no `-ERC GVCF`), `--pcr-indel-model CONSERVATIVE`; gated off when `joint_germline = true` (upstream picks the GVCF branch); single whole-genome job by default; per-chromosome jobs under `scatter_gatk = true` (see the scatter/gather row) |
| GATK4_CNNSCOREVARIANTS | `gatk_cnnscorevariants` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pin at this tag is gatk4 4.5.0.0 — matches the port) | VCF_VARIANT_FILTERING_GATK part 1; CNN 1D scoring (module default `--tensor-type 1D`); upstream keeps the `{sample}.cnn.vcf.gz` intermediate unpublished — the port stores it under `results/variant_calling/cnnscorevariants/` for DAG handoff; skipped in joint mode (upstream: no filtering of the joint VCF) |
| GATK4_FILTERVARIANTTRANCHES | `gatk_filtervarianttranches` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pins at this tag are gatk4-lite 4.7.0.0 (most modules) and gatk4 4.5.0.0 (cnnscorevariants)) | VCF_VARIANT_FILTERING_GATK part 2; ext.args `--info-key CNN_1D`, ext.prefix `{meta.id}.haplotypecaller`, known sites passed as `--resource`; empty `vqsr_snp_resources`/`vqsr_indel_resources` (+ `_tbi`) defaults pass the Broad GRCh38 resource set dbSNP + 2 known-indels + known_snps (1000G omni2.5, upstream `known_sites_indels.concat(known_sites_snps).unique()`), while non-empty override lists replace them for synthetic fixtures (GATK 4.5 takes repeated untyped `--resource` VCFs and needs at least one overlapping SNP or indel resource); produces `{sample}.haplotypecaller.filtered.vcf.gz` |
| BCFTOOLS_STATS | `bcftools_stats` | bcftools 1.23.1 | VCF_QC_BCFTOOLS_VCFTOOLS part 1; runs on the filtered VCF (prefix `{meta.id}.haplotypecaller.filtered`) |
| VCFTOOLS_TSTV_COUNT | `vcftools_tstv_count` | vcftools 0.1.17 (envs/vcftools.yaml) | VCF_QC_BCFTOOLS_VCFTOOLS part 2; runs on the filtered VCF |
| VCFTOOLS_TSTV_QUAL | `vcftools_tstv_qual` | vcftools 0.1.17 (envs/vcftools.yaml) | VCF_QC_BCFTOOLS_VCFTOOLS part 3; runs on the filtered VCF |
| VCFTOOLS_SUMMARY | `vcftools_filter_summary` | vcftools 0.1.17 (envs/vcftools.yaml) | VCF_QC_BCFTOOLS_VCFTOOLS part 4; runs on the filtered VCF |
| ENSEMBLVEP_VEP | `ensemblvep_vep` | ensembl-vep 112.0 (upstream module pin at this tag: 116.3 with cache 116) | annotates the filtered VCF (`{sample}.haplotypecaller.filtered_VEP.ann.vcf.gz`); **gated on `vep_cache_ready`** — upstream fails hard without the cache (bundled at `/.vep` via `--vep_cache`); default `annotate_vep = true` + `vep_cache_ready = false` skips the rule; set the flag after placing a cache at `vep_dir_cache`; `--cache_version 112` (matches the env binary — VEP caches are version-locked), GRCh38; appends config `vep_custom_args` (default `--everything --filter_common --per_gene --total_length --offline --format vcf`, upstream `params.vep_custom_args`). `vep_include_fasta` (default false, upstream `params.vep_include_fasta`) gates `--fasta <staged config.fasta>` across all 10 VEP rules; when true the rule validates/stages `fasta` + `fasta_fai` (missing either fails closed). Env residual: `envs/vep.yaml` does not pin upstream module's `perl-math-cdf=0.1`, `gzip=1.14`, `tar=1.35` (see deviations). |
| PREPARE_GENOME (BWA_INDEX) | `bwa_index` | bwa 0.7.17 (envs/bwa-samtools.yaml; upstream's container image ships 0.7.19 — deliberate pin difference, see PORTING.md) | `prepare_reference = true`; builds `results/reference/bwa/index.{amb,ann,bwt,pac,sa}` — fixed `index` prefix (upstream: fasta basename; irrelevant downstream, the BWA rules find the index by extension). Deviation: upstream does not publish the index unless `save_reference`; the port publishes it because oxo-flow outputs must be tracked |
| PREPARE_GENOME (BWAMEM2_INDEX) | `bwamem2_index` | bwa-mem2 2.2.1 | same gating/prefix note; `results/reference/bwamem2/index.{0123,amb,ann,bwt.2bit.64,pac}` |
| PREPARE_GENOME (GATK4_CREATESEQUENCEDICTIONARY) | `gatk_createsequencedictionary` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pins at this tag are gatk4-lite 4.7.0.0 (most modules) and gatk4 4.5.0.0 (cnnscorevariants)) | `--URI` is the fasta basename as upstream; the port passes an explicit `--OUTPUT "$SCRATCH/ref/reference.dict"` so the dictionary lands at the fixed output path (the earlier implicit-output/mv assumed GATK wrote the dict into the repo root, while GATK writes it beside the reference, so that path would fail when `prepare_reference` runs) |
| PREPARE_GENOME (SAMTOOLS_FAIDX) | `samtools_faidx` | samtools 1.24 | indexes a scratch-dir symlink of the fasta (the `{config.fasta}` path is treated as read-only; no multi-GB copy); output `results/reference/fai/reference.fasta.fai` |
| SAREK_UMI (FGBIO_FASTQTOBAM → SAMTOOLS_BAM2FQ → BWA_MEM → FGBIO_GROUPREADSBYUMI → FGBIO_CALLMOLECULARCONSENSUSREADS → BAM_CONVERT_SAMTOOLS → FASTP) | `fgbio_fastqtobam`, `samtools_bam2fq_umi`, `bwa_mem_umi`, `fgbio_groupreadsbyumi`, `fgbio_callmolecularconsensusreads`, `samtools_bam2fq_consensus`, `fastp_umi` | fgbio 3.1.2, bwa 0.7.17 (envs/bwa-samtools.yaml), samtools 1.24, fastp 1.1.0 | `umi_read_structure` set (e.g. `"3M2S+T"`) with `split_parts = false` and `mapped_bam = "0001"` (UMI is unsupported with `split_parts = true`); `bwa_mem_umi` uses upstream UMI read group (`ID:{sample}`, `PU:consensus`, `SM:{config.patient}_{sample}`, `LB:{sample}`, `DS:{config.fasta}`, `PL:{config.seq_platform}`, optional `CN:{config.seq_center}`) and args `-K 100000000 -p -C -Y -R` (`workflows/sarek.nf:656-675`; `conf/modules/umi.config:38`); `fastp_umi` shares the fastp output paths so BWA-MEM downstream is untouched; GroupReadsByUmi histogram/metrics go to `reports/umi/`; see deviations for the BAM_CONVERT_SAMTOOLS collapse |
| BAM_VARIANT_CALLING_FREEBAYES (FREEBAYES_GERMLINE, BCFTOOLS_SORT, TABIX_VC, VCFLIB_VCF_FILTER, TABIX_FILT) | `freebayes`, `bcftools_sort_freebayes`, `tabix_freebayes`, `vcffilter_freebayes`, `tabix_freebayes_filt` | freebayes 1.3.10, bcftools 1.23.1, vcflib 1.0.14 | `call_freebayes = true`; `--min-alternate-fraction 0.1 --min-mapping-quality 1`; QUAL filter threshold from `freebayes_filter` (30, upstream `params.freebayes_filter`); all four VCFs/TBI published to `variant_calling/freebayes/{sample}/` as upstream |
| STRELKA_GERMLINE | `strelka_germline` | strelka 2.9.10 | `call_strelka = true`; ext.prefix `{meta.id}.strelka`; passes upstream `--callRegions <staged bgzip+tabix target BED>` (`results/intervals/target.bed.gz` from `prepare_intervals`) and `--exome` when `wes = true` (upstream ext.args `params.wes ? '--exome' : ''`); target BED/index and missing/empty outputs fail closed, stale outputs are cleared before the tool; email-check disabled via a portable `sed -i.bak`; Strelka 2.9.10 writes `genome.S1.vcf.gz` + `variants.vcf.gz`, which upstream `STRELKA_GERMLINE` normalizes by globbing the single `genome.*.vcf.gz` to `.strelka.genome.vcf.gz` and `.strelka.variants.vcf.gz` (+ `.tbi`) |
| MANTA_GERMLINE | `manta_germline` | manta 1.6.0 | `call_manta = true`; ext.prefix `{meta.id}.manta`; passes `--reference <staged fasta>`, `--callRegions <staged target.bed.gz>` (`prepare_intervals`; index validated) and `--exome` when `wes = true`; stale outputs cleared and missing/short outputs fail closed before publishing; only the `diploid_sv` pair is published — candidateSmallIndels/candidateSV stay in the workdir, matching upstream |
| BCFTOOLS_MPILEUP (germline) | `bcftools_mpileup_call` | bcftools 1.23.1 | `call_mpileup = true`; args `--output-type v --multiallelic-caller`, filter `count(GT=="RR")==0`; the module's own bcftools_stats file stays unpublished (as upstream) |
| TIDDIT_SV + TABIX_BGZIP_TIDDIT_SV | `tiddit_sv`, `tabix_tiddit` | tiddit 3.9.5 | `call_tiddit = true`; `--skip_assembly` (upstream passes an empty bwa index channel on the germline, tumor-only and somatic paths); `.ploidies.tab` published as upstream |
| BAM_VARIANT_CALLING_INDEXCOV (SAMTOOLS_REINDEX_BAM + GOLEFT_INDEXCOV) | `samtools_reindex_bam`, `goleft_indexcov` | samtools 1.24, goleft 0.2.4 | WGS only (`!wes && call_indexcov`); per-sample header-only reindex with `-F 3844 -q 30` + `--write-index` over `/dev/null##idx##`; cohort run `--fai --directory indexcov` (no `--extranormalize` — inputs are BAMs, matching upstream's reindex path); bed.gz+tbi published to `variant_calling/indexcov/` |
| RUNDEEPVARIANT | `deepvariant` | DeepVariant 1.10.0 (envs/deepvariant.yaml; wrapper-only bioconda package replaced by pinned GCS prebuilt binaries + models via envs/_tools/deepvariant_1_10_0) | `call_deepvariant = true`; `--model_type=WES` when `config.wes=true` else `WGS` (upstream `conf/modules/deepvariant.config:20`) and `--sample_name {sample}`; `--regions=<staged combined target.bed>` from `prepare_intervals` (missing/empty fails closed); `--par_regions_bed` is never passed because upstream 3.12.0 hardcodes `par_bed = [[id:'null'],[]]` at its only call site (`subworkflows/local/bam_variant_calling_deepvariant/main.nf:27`); vcf + g.vcf pairs published to `variant_calling/deepvariant/{sample}/`; prebuilt binaries need GLIBC >= 2.34 (hosts with older glibc fail fast with an explicit message) |
| BAM_NGSCHECKMATE (BCFTOOLS_MPILEUP + NGSCHECKMATE_NCM) | `bcftools_mpileup_ngscheckmate`, `ngscheckmate_ncm` | bcftools 1.23.1, ngscheckmate 1.0.1 | `tools_ngscheckmate = true`; per-sample mpileup `--no-version --ploidy 1 -c` with `-T` SNP bed, reheader to `{sample}-{lane}`; cohort `NCM_REF=./reference.fasta ncm.py -d . -bed <bed> -O . -N ngscheckmate -V`; outputs published to `reports/ngscheckmate/` |
| Joint germline (GATK4_HAPLOTYPECALLER GVCF, GATK4_GENOMICSDBIMPORT, GATK4_GENOTYPEGVCFS, BCFTOOLS_SORT, GATK4_MERGEVCFS, GATK4_VARIANTRECALIBRATOR SNP+INDEL, GATK4_APPLYVQSR SNP+INDEL) | `gatk_haplotypecaller_gvcf`, `gatk_genomicsdbimport`, `gatk_genotypegvcfs`, `bcftools_sort_joint`, `gatk_mergevcfs_joint`, `gatk_variantrecalibrator_snp`, `gatk_variantrecalibrator_indel`, `gatk_applyvqsr_snp`, `gatk_applyvqsr_indel` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pins at this tag are gatk4-lite 4.7.0.0 (most modules) and gatk4 4.5.0.0 (cnnscorevariants)), bcftools 1.23.1 | `joint_germline = true`; always-on `prepare_intervals` builds the combined target BED (`config.intervals` or whole-genome contigs from the fasta `.fai`) and GenomicsDBImport consumes it as `--intervals`; GenomicsDBImport declares the per-sample GVCFs through `expand_inputs` (`config.samples_list`) instead of globbing (fixed target-BED input before expanded GVCFs; `prepare_intervals` `depends_on samtools_faidx` orders reference indexing), clears any stale `.joint` workspace, and validates `callset.json`; GenomicsDBImport always passes `--genomicsdb-shared-posixfs-optimizations true --bypass-feature-reader` and adds `--merge-input-intervals` when `wes = true` (upstream `conf/modules/joint_germline.config`); `gatk_mergevcfs_joint` stages `config.dict` and passes `--SEQUENCE_DICTIONARY`; VQSR resource labels from `conf/igenomes.config` GRCh38 (1000G omni2.5 SNP → `known_snps`, dbsnp; gatk+mills indels); upstream prefixes `joint_variant_calling_SNP/INDEL` (VQSR intermediates unpublished upstream — the port keeps them under `results/` for DAG handoff); final `joint_germline_recalibrated.vcf.gz`; combined target BED by default, per-chromosome under `scatter_gatk = true` (see the scatter/gather row) |
| Joint VCF QC + VEP | `bcftools_stats_joint`, `vcftools_tstv_count_joint`, `vcftools_tstv_qual_joint`, `vcftools_filter_summary_joint`, `ensemblvep_vep_joint` | bcftools 1.23.1, vcftools 0.1.17, ensembl-vep 112.0 (upstream 116.3/cache 116) | upstream runs VCF_QC + VEP on the joint VCF (`vcf_all`); the per-sample QC/VEP rules are gated off in joint mode and these cohort rules take over (prefix `joint_germline_recalibrated`); its VEP rule follows ENSEMBLVEP_VEP, including the `vep_include_fasta` gate |
| MULTIQC | `multiqc` | multiqc 1.35 | fan-in over all report producers (depends_on covers the gated branches — skipped rules auto-satisfy); resolves `assets/multiqc_config.yml` to an absolute path before `cd` (so non-default `config.out_dir` works), clears stale report outputs before running, validates `multiqc_report.html`, and links the shipped logo via `--cl-config "custom_logo: …"`, mirroring the nf-core multiqc module's logo argument |
| PREPARE_INTERVALS (BUILD_INTERVALS, CREATE_INTERVALS_BED, TABIX_BGZIPTABIX_INTERVAL_COMBINED/SPLIT) + per-interval scatter/gather of BQSR / ApplyBQSR / HaplotypeCaller / joint GenotypeGVCFs (GATK4_GATHERBQSRREPORTS, CRAM/BAM_MERGE_INDEX_SAMTOOLS, GATK4_MERGEVCFS) | `prepare_intervals`, `create_intervals_bed`, `tabix_interval`, `gatk_baserecalibrator_scatter`, `gatk_gatherbqsrreports`, `gatk_applybqsr_scatter`, `merge_index_samtools`, `gatk_haplotypecaller_scatter`, `gatk_mergevcfs_scatter`, `gatk_haplotypecaller_gvcf_scatter`, `gatk_genomicsdbimport_scatter`, `gatk_genotypegvcfs_scatter`, `bcftools_sort_joint_scatter`, `gatk_mergevcfs_joint_scatter` | samtools/htslib 1.24, gawk 5.3.0, gatk4 4.5.0.0 | `prepare_intervals` is always on (`when = true`, `depends_on = samtools_faidx`): it publishes `results/intervals/target.bed` + `.bed.gz` + `.bed.gz.tbi` from `config.intervals` (validated uncompressed tab-separated, coordinate-sorted and grouped by contig) or, when empty (default), one `[0, contig_length)` row per `config.fasta_fai` contig (upstream BUILD_INTERVALS + combined bgzip/tabix). Region-scoped consumers use the combined BED: Strelka/Manta `--callRegions` (`target.bed.gz` + index), DeepVariant `--regions`, LoFreq `-l`, Control-FREEC mpileup `-l`, joint GenomicsDBImport `--intervals`. Deviation: upstream `bedtools sort`s a user BED and splits intervals into duration-binned chunks plus `MergeVcfs`/mpileup concatenation; the port passes the single combined BED and requires user BEDs to be pre-sorted/grouped (no bedtools dependency). `scatter_gatk = true` (default off) is the separate per-chromosome scatter/gather branch: the engine's scatter takes a **static** value list, so intervals are one per chromosome (`config.chromosomes` — keep it in sync with the fasta `.fai`) instead of upstream's duration-binned windows (`nucleotides_per_second`); every downstream gather writes the same paths as the single-job branch. The non-joint scatter branch schedules `gatk_haplotypecaller_scatter` + `gatk_mergevcfs_scatter` (25 chromosomes x samples; dry-run asserts the full 50-producer chain plus cnnscore/filtertranches/QC and zero `unreachable` rules); the CRAM merge uses `-O cram,version=3.0 --reference "$REF"` (no invalid `-C` flag; BAM mode uses `-O bam`). Executed coverage: `test/audit_p2_test.sh` runs `prepare_intervals` (default `.fai`, custom BED, validation failures, stale outputs, mutation), `gatk_genomicsdbimport` and `gatk_genomicsdbimport_scatter` (WGS/WES flags, failures, mutations), and all three `gatk_mergevcfs*` rules (dictionary required, failures, mutations); `test/audit_g1_branch_test.sh` executes `gatk_genomicsdbimport_scatter` and `merge_index_samtools`; `test/branch_coverage_gated_test.py` stub-executes the remaining scatter/gather shells (`create_intervals_bed`, `tabix_interval`, `gatk_baserecalibrator_scatter`, `gatk_gatherbqsrreports`, `gatk_applybqsr_scatter`, `gatk_haplotypecaller_scatter`, `gatk_haplotypecaller_gvcf_scatter`, `gatk_genotypegvcfs_scatter`, `bcftools_sort_joint_scatter`) with failure/guard/stale/mutation checks. All of these are deterministic stub/fixture executions, not live runs; a full live run on a multi-chromosome reference is recommended before production use. |
| fastp split parts (multi-part BWA_MEM + BAM_MERGE_INDEX_SAMTOOLS) | `fastp_split`, `bwa_mem_split`, `bwa_mem2_split`, `bam_merge_index_samtools` | fastp 1.1.0, bwa 0.7.17 / bwa-mem2 2.2.1, samtools 1.24 | `split_parts = true` (default on since the data-loss fix; the off state
  requires setting `mapped_bam = "0001"` (not auto-adjusted) and aligns part 0001 only) — fastp's `--split_by_lines` parts are enumerated at runtime via the engine's `output_pattern` primitive (data-dependent part count, exactly like upstream's channel scan) and the per-part BWA_MEM/BWA_MEM2 + BAM_MERGE_INDEX_SAMTOOLS fan-out is reproduced: every part is aligned (`{sample}.NNNN.bam`, upstream prefix `{meta.id}.{token}`) and merged + indexed into `{sample}.sorted.bam` (upstream MERGE_BAM prefix `{meta.id}.sorted`) before MarkDuplicates — no input cap. Requires `mapped_bam = "sorted"`; not supported with `umi_read_structure`. See the deviation note below for the merge gating design. Requires the engine's `output_pattern` primitive — available on the oxo-flow 0.17 line (engine floor 0.17.0) |
| Mutect2 (paired + tumor-only, FilterMutectCalls, optional GetPileupSummaries → CalculateContamination) | `call_mutect2` (+ `contamination_estimation`) | off | pair-fanned via `config/somatic_pairs.tsv` (`pair_id, experiment=tumor, control=normal`; empty control = tumor-only). Deviation: Mutect2's optional `--germline-resource` / `--panel-of-normals` inputs are not wired; `contamination_estimation` instead uses `contamination_resource`/`contamination_resource_tbi` (gnomAD sites) for GetPileupSummaries, which now passes the required `--variant` and `--intervals` (upstream falls back to the variant VCF when no intervals file is supplied) and writes all intermediate pileups/contamination/segmentation tables under `{config.out_dir}/intermediates/...`. Adopted from 3.11/3.12: `FilterMutectCalls --stats` receives the caller stats file (upstream #2358, the rules stage `*.mutect2.stats` as an input); the paired vs tumor-only rule split carries the normal-sample argument: upstream `conf/modules/mutect2.config:19-23` ext.args is `ignore_soft_clipped_bases ? "--dont-use-soft-clipped-bases true" : ""` (default false, so no flag) plus `--f1r2-tar-gz ${task.ext.prefix}.f1r2.tar.gz` and `--normal-sample ${meta.patient}_${meta.normal_id}` when a normal exists (joined with spaces); paired Mutect2 passes the equivalent GATK `-normal {config.patient}_{control}` alias and the BAM read-group `SM:{config.patient}_{sample}` set by the aligner rules (tumor-only passes no normal); the upstream module adds `--intervals` when the intervals channel is non-empty and optional `--germline-resource`/`--panel-of-normals`, none of which the port passes; `config.force_call_alleles` adds `--alleles` via the complementary when-gated co-writers `gatk_mutect2_{paired,tumor_only}_alleles` (upstream #2365; `--force_call_alleles_tbi` auto-generated in-task); all Mutect2 rules (paired and tumor-only, including the `_alleles` co-writers) declare and publish the upstream `--f1r2-tar-gz` artifact (`{pair}.mutect2.f1r2.tar.gz` / `{experiment}.mutect2.f1r2.tar.gz`; no phantom `.baf.tsv` output, no `|| true` masking); `gatk_learnreadorientationmodel_paired` and `gatk_learnreadorientationmodel_tumor_only` consume it (upstream 3.12.0 runs `LearnReadOrientationModel` unconditionally on every Mutect2 call, tumor-only included), and both `gatk_filtermutectcalls_paired` and `gatk_filtermutectcalls_tumor_only` pass `--orientation-bias-artifact-priors` plus the contamination/segmentation tables when contamination estimation ran; `gatk_getpileupsummaries_tumor_only` and `gatk_calculatecontamination_tumor_only` implement the upstream `contamination_resource_provided` tumor-only branch (no matched normal); filtering stats are published as `<filtered.vcf.gz>.filteringStats.tsv` (the actual GATK suffix) |
| Strelka2 somatic | `call_strelka_somatic` (`strelka_somatic` + Manta candidate wiring) | off | paired only (upstream `configureStrelkaSomaticWorkflow.py` requires a normal BAM — tumor-only pairs skip it); passes `--callRegions <staged target.bed.gz>` (index validated), `--exome` when `wes = true`, and `--indelCandidates <staged Manta candidate_small_indels VCF>` when `call_manta_somatic = true` (upstream passes it whenever tools includes manta; the port gates on the Manta somatic toggle and consumes `manta_somatic`'s declared `results/intermediates/variant_calling/mantasomatic/{pair}/{pair}.manta.candidate_small_indels.vcf.gz` + `.tbi` via `depends_on`, failing closed when missing); stale outputs cleared and outputs validated; Strelka 2.9.10 lowercase `somatic.snvs/indels.vcf.gz` outputs are normalized to `{pair}.strelka.somatic_snvs/.somatic_indels.vcf.gz` (+ `.tbi`) as upstream |
| Manta somatic SV | `call_manta_somatic` (`manta_somatic`) | off | paired only (tumor-only SV runs the per-sample germline `manta_germline`); passes `--reference <staged fasta>`, `--callRegions <staged target.bed.gz>` (index validated) and `--exome` when `wes = true`; publishes `{pair}.manta.somatic_sv.vcf.gz` (+ `.tbi`) to `variant_calling/mantasomatic/{pair}/` and keeps `{pair}.manta.candidate_small_indels.vcf.gz` (+ `.tbi`) under `intermediates/variant_calling/mantasomatic/{pair}/` for Strelka `--indelCandidates` (the germline Manta rule publishes only diploid SV; upstream keeps candidates in the workdir); stale outputs cleared and missing/short outputs fail closed |
| TIDDIT somatic SV + SVDB merge | `call_tiddit` (paired via `config/somatic_pairs.tsv`) | off | the port's `call_tiddit` was the germline single-sample flag; the same flag now also drives the paired rules `tiddit_sv_somatic` + `svdb_merge_tiddit` (upstream `BAM_VARIANT_CALLING_SOMATIC_TIDDIT`: TIDDIT per pair member with pair-prefixed `{pair}.tiddit.normal`/`{pair}.tiddit.tumor` outputs, `--skip_assembly` on both legs because upstream passes the empty bwa index channel `[[id:'bwa'],[]]` for somatic pairs too (`workflows/sarek.nf:476-485`; `conf/modules/tiddit.config:18-20`) — then `SVDB_MERGE` with args2 `--output-type z --write-index=tbi`, consumed by `svdb_merge_tiddit` via the same pair-prefixed paths) |
| MuSE somatic SNV | `call_muse` (`muse_call`, `muse_sump`) | muse 2.1.2, htslib 1.22.1 | pair-fanned via `config/somatic_pairs.tsv` (paired only, like upstream `BAM_VARIANT_CALLING_SOMATIC_MUSE`). `muse_call` runs `MuSE call` on the pair (tumor BAM then normal BAM, per the upstream module) emitting `<pair>.MuSE.txt`; `muse_sump` runs `MuSE sump` against dbsnp after checking the SOURCE index mtime (a `.tbi` older than its VCF fails closed with a reindex message instead of being touched fresh; copied mtimes are preserved with `touch -r` so copy order cannot fake staleness), then bgzip + tabix → `<pair>.muse.vcf.gz` + `.tbi`. Both select `-E` for `wes = true` and `-G` for `wes = false` via an explicit shell assignment (upstream ext.args `params.wes ? '-E' : '-G'`; the previous `$(... echo -E || echo -G)` expanded to an empty argument for WES), run under `set -euo pipefail`, validate non-empty tool outputs, and clear stale outputs before calling the tool. MuSE.txt is published upstream but MultiQC has no muse module, so nothing feeds multiqc |
| MSIsensor-pro MSI | `call_msisensorpro` (`msisensorpro_scan`, `msisensorpro_msi`) | msisensor-pro 1.3.0 | pair-fanned via `config/somatic_pairs.tsv` (paired only, like upstream `MSISENSORPRO_MSISOMATIC`). `msisensorpro_scan` builds the msi-scan list from the reference once per run (`msisensor-pro scan`; when the user supplies one via `msisensorpro_scan_ready` the co-writer `msis_scan_stage` stages `config.msisensorpro_scan` onto the same canonical path — complementary when-gates) — upstream builds it in `prepare_genome` and only saves it with `save_reference`/`build_only_index`); `msisensorpro_msi` runs `msisensor-pro msi` per pair (`-d` the scan list, `-n` normal, `-t` tumor, `-g` fasta, `-b` threads; the port passes the pair BAMs directly — upstream combines the intervals channel but intervals are optional upstream too) → `<pair>`, `<pair>_dis`, `<pair>_all`, `<pair>_unstable` reports published to `variant_calling/msisensorpro/<pair>/` (upstream 3.12.0 #2370: the 3.10.0 `_germline`/`_somatic` pair is retired, `_all`/`_unstable` published per nf-core/modules#13613; the reference scan list publishes under `reference/msisensorpro/` per the same PR's doc correction). All three rules run under `set -euo pipefail`, clear stale declared outputs before the tool, validate non-empty outputs, and no longer leave the undeclared `_unstable.done` marker. MultiQC has no msisensorpro module (sompy is a different tool), so nothing feeds multiqc |
| CNVkit somatic CNV | `call_cnvkit` (`cnvkit_batch`, `cnvkit_genemetrics`, `cnvkit_export`) | cnvkit 0.9.12, htslib 1.21, samtools 1.21 | **paired tumor-normal port only**: pair-fanned via `config/somatic_pairs.tsv` with `when ... wildcard.control != ''`; upstream `BAM_VARIANT_CALLING_CNVKIT` also runs germline (normal-only, empty tumor, `--normal ` flag), tumor-only (`--normal` flat reference, no targets), and a separate `CNVKIT_CALL` process on the batch `.cns` (germline `--filter ci`; prefixes `${cns.baseName}.germline.call` / `.somatic.call` / `.tumor_only.call`), none of which are ported. `cnvkit_batch` converts both CRAMs to scratch `tumor.bam`/`normal.bam` with `samtools view` + index, runs `cnvkit.py batch tumor.bam --normal normal.bam --fasta ...` with `--method hybrid --diagram --scatter` for WES or `--method wgs --diagram --scatter` for WGS, `--targets` from `config.cnvkit_targets` when set (required for WES hybrid; upstream passes `intervals_bed_combined` there), and always `--output-reference my_reference.cnn` (upstream passes no `--output-reference` and has an optional precomputed reference input; upstream's `generate_pon` is hardcoded false). Because `cnvkit.py batch` names outputs after the tumor BAM, the rule renames batch outputs to `{pair}.*` (including the batch-produced `.call.cns`, used directly by `cnvkit_genemetrics --segment` and `cnvkit_export`; no separate `CNVKIT_CALL`, no `--filter ci`); upstream CRAM→BAM names `${BaseName}.bam`, and upstream `cnvkit_genemetrics`/`cnvkit_export` consume `CNVKIT_CALL.out.cns` with prefixes `${cnr.baseName}.genemetrics` / `${meta.id}.cnvcall`. Outputs published to `variant_calling/cnvkit/{pair}/`: target/antitarget BEDs (WGS antitarget BED is intentionally 0-byte), target/antitarget coverage `.cnn`, `.cnr`, `.cns`, `.call.cns`, diagrams/scatter PDF/PNG; `my_reference.cnn` is kept as an auxiliary file (not a declared DAG output). No SNV-VCF B-allele feed (upstream passes `[]` too) and no MultiQC module; `generate_pon` is not wired (upstream hardcodes false in this subworkflow) |
| LoFreq SNV/indel | `call_lofreq` (`lofreq_call` + the `bcftools_stats_lofreq`, `vcftools_tstv_count_lofreq`, `vcftools_tstv_qual_lofreq`, `vcftools_filter_summary_lofreq`, `ensemblvep_vep_lofreq`, `snpeff_snpeff_lofreq` family) | lofreq 2.1.5, htslib 1.21, samtools 1.21 | cohort fan-out over every sample (upstream 3.12.0 wires lofreq **only on the tumor-only path**: `LOFREQ_CALLPARALLEL` per samplesheet entry with `ext.args "--call-indels"` and prefix `${meta.id}.lofreq` — there is no paired lofreq leg, and pair members get the same call via the germline path). `lofreq_call` converts CRAM to BAM with `samtools view` first (lofreq cannot read CRAM natively), stages `results/intervals/target.bed` from `prepare_intervals` and runs `lofreq call-parallel --pp-threads N --call-indels -l target.bed -f ref -o {sample}.lofreq.vcf.gz`, then tabix → `variant_calling/lofreq/{sample}/`; missing/empty target BED fails closed and stale outputs are cleared. Interval scatter/MergeVcfs is not ported: the port passes the single combined target BED instead of upstream per-chunk `intervals` + `MergeVcfs` (upstream passes `-l` when intervals are present). QC/VEP/snpEff legs mirror the other small-variant callers; lofreq is in upstream's `small_variantcallers` eligibility list |
| Varlociraptor statistical calling | `call_varlociraptor` (`varlociraptor_call_germline`, `varlociraptor_call_tumor_only`) | varlociraptor 8.12.0, htslib 1.21, samtools 1.21, bcftools 1.23.1 | cohort fan-out for the germline leg and empty-control pair fan-out for the tumor-only leg, matching upstream POST_VARIANTCALLING (3.12.0 wires varlociraptor via `VCF_VARLOCIRAPTOR_GERMLINE` on the published caller VCFs — per sample: `estimate alignment-properties`, `preprocess variants` (with `--atomic-candidate-variants` on both non-freebayes candidate legs — upstream `conf/modules/varlociraptor.config:48,175,191`), `call variants --output P.bcf generic --scenario S --obs alias=<preprocess BCF>` (the preprocess output BCF, not the raw candidate VCF, matching upstream `VCF_VARLOCIRAPTOR_*`), `filter-calls control-fdr` (local-smart), final bcftools sort). The germline leg uses the haplotypecaller VCF as the candidate (`--obs normal=<preprocess BCF>`, events `germline`); the tumor-only leg binds the same preprocess output via `--obs tumor=<preprocess BCF>` and is pair-fanned over empty-control rows in `config/somatic_pairs.tsv` and gated on `call_mutect2` as well (its mutect2 tumor-only candidate VCF is produced only when `call_mutect2=true`; a missing or empty candidate fails closed in the rule shell), with the candidate-caller infix (`test.mutect2.*`) keeping the two legs' outputs distinct. Scenario templates ship verbatim from upstream 3.12.0 (`assets/varlociraptor_{germline,somatic,tumor_only}.yaml`) and are rendered inside each rule shell with `awk` (no `yte` CLI dependency): `?sex_string` is mapped from `config.sex` (`XX` → `female`, `XY` → `male`; any other value fails closed before the tool runs), and the tumor-only template's `?contamination` is rendered from `config.varlociraptor_contamination` (port default 0.0, validated numeric in [0,1]; upstream has no default and errors when a tumor sample omits the samplesheet field, so this global default is a deviation); unresolved `?` yte placeholders fail closed. The germline template's events are `germline`/`germline`; the tumor-only template keeps upstream events `somatic_tumor_high`/`somatic_tumor_low`/`germline`, tumor contamination by normal and universe `0.0 | 0.5 | 1.0`; sex-chromosome ploidy follows upstream male XY (2 X, 1 Y) vs female XX (2 X, 0 Y) definitions. Upstream runs no bcftools/vcftools QC on varlociraptor outputs (they feed annotation only), so no QC family is ported. The somatic tumor/normal pair leg (upstream `VCF_VARLOCIRAPTOR_SOMATIC` joint `--obs normal=... tumor=...` plus `CONCAT_SOMATIC_STRELKA`) is not ported: only the germline and tumor-only legs exist; `assets/varlociraptor_somatic.yaml` is shipped for upstream-template parity but is unused, and the somatic-pair computation is not covered by any rule or test |
| ASCAT somatic CNV | `call_ascat` (`ascat_somatic`) | ascat 3.2.0, cancerit-allelecount 4.3.0 | pair-fanned via `config/somatic_pairs.tsv` (paired only, like upstream `BAM_VARIANT_CALLING_SOMATIC_ASCAT`). The upstream R heredoc ships as `assets/ascat_run.R` (oxo-flow substitutes `{token}` patterns inside shell strings, so the R code is parameterized via `commandArgs`): allele/loci prefix resolution (dir case `path/<basename>_chr`, file case strips `_chr<N>.txt` + `Sys.glob` guards), `ascat.prepareHTS` with alleleCounter (`-r "{config.fasta}"` passed as the literal R value `additional_allelecounter_flags = '-r "fasta"'`, thresholds from upstream params `ascat_min_base_qual` 20 / `ascat_min_map_qual` 35 / `ascat_min_counts` 10 — empty omits the argument, non-integer fails closed — seed 42, gender from `config.sex` passed as the literal value (`XX`/`XY`; `NULL` when unset), `chrom_names` derived from `config.sex` exactly as upstream `conf/modules/ascat.config` (XX → `c(1:22, 'X')`, XY → `c(1:22, 'X', 'Y')`) and passed to `prepareHTS`, and `genomeVersion` from `config.ascat_genome`, default `hg38`, mirroring upstream `params.ascat_genome`), BED_file from `prepare_intervals` target.bed only when `wes = true` (missing/empty fails closed; upstream passes `intervals_bed_combined` for WES), `loadData`/`plotRawData`, optional GC/RT correction after `plotRawData` before `aspcf` (upstream semantics: GC only calls `ascat.correctLogR(..., GCcontentfile=gc, replictimingfile=NULL)` and plots `.after_correction_gc.`; GC+RT passes both and plots `.after_correction_gc_rt.`; a GC/RT path may be one file or a one-file directory, multiple files fail closed; RT without GC fails closed whereas upstream silently ignores RT alone with no warning), `aspcf`/`plotSegmentedData` (aspcf `penalty` from `config.ascat_penalty`, default 70 — upstream 3.11.0 #2328; seed 42), then the upstream 4-way `runAscat` branch (rho/psi from the optional `ascat_purity`/`ascat_ploidy`, empty = estimate, gamma 1), QC metrics. Outputs `{pair}.segments.txt/.cnvs.txt (cols 2:6)/.purityploidy.txt (tryCatch fallback 0,0)/.metrics.txt` published to `variant_calling/ascat/<pair>/`. CRAMs go straight to alleleCounter (htslib reads CRAM; upstream does not convert either). Allele/loci fixtures for the test genome ship in `test/fixtures/`; the rule runs `Rscript` from the scratch `res/` cwd with a relative pair prefix and absolute input paths (ASCAT 3.2.0 builds plot names with `file.path(".", ...)`, so an absolute prefix would produce `.//tmp/...` and fail), then moves the declared tables to results while plots/intermediates stay in scratch. The rule runs under `set -euo pipefail`, clears stale declared outputs before calling Rscript, validates all four non-empty outputs, and passes sex/chrom_names/purity/ploidy/penalty/genomeVersion/BED/thresholds/GC/RT without relying on `echo -E` command substitutions. Executed coverage: `test/ascat_mock_test.R` (6 success + 10 failure scenarios incl seed, thresholds, BED, GC/RT, purity/ploidy, numeric/structural outputs), `test/controlfreec_ascat_branch_test.sh` (rendered shell defaults/overrides/fail-closed branches + mutations), `test/somatic_contract_check.py` (static + 14 mutations) |
| Control-FREEC somatic CNV | `call_controlfreec` (`controlfreec_mpileup`, `controlfreec_freec`, `controlfreec_assesssignificance`, `controlfreec2bed`) | control-freec 11.6b, samtools 1.24 | pair-fanned via `config/somatic_pairs.tsv` (paired only, like upstream `BAM_VARIANT_CALLING_SOMATIC_CONTROLFREEC`). `controlfreec_mpileup` = SAMTOOLS_MPILEUP per pair member (`--fasta-ref` + `-l <staged results/intervals/target.bed>` + `--output` + bgzip; combined target BED from `prepare_intervals`; missing/empty fails closed; upstream SAMTOOLS_MPILEUP gets per-chunk intervals and concatenates them). `controlfreec_freec` regenerates the upstream config.txt verbatim: `[general]` (bedgraphoutput, breakPointThreshold/Type 1.2/4 WES vs 0.8/2 WGS, chrLenFile=`config.fasta_fai` staged in scratch, coefficientOfVariation=`cf_coeff`, contamination/contaminationAdjustment from `cf_contamination`/`cf_contamination_adjustment`, forceGCcontentNormalization, minimalSubclonePresence 30/20, noisyData, maxThreads, ploidy=`cf_ploidy`, printNA, readCountThreshold 50/10, sex=`config.sex`, window=`cf_window`), `[control]`/`[sample]` mpileup sections (pileup/FR), `[BAF]` (fastaFile=`config.fasta`, SNPfile=`config.dbsnp` staged in scratch, minimalCoveragePerPosition/minimalQualityPerPosition from `cf_mincov`/`cf_minqual`), `[target]` (captureRegions=`config.cnvkit_targets` for WES, empty for WGS as upstream passes `[]`; upstream uses `intervals_bed_combined`, a documented deviation); module-supplied reference keys mirror upstream `modules/nf-core/controlfreec/freec/main.nf:40-153`, and the rule fails closed before calling `freec` when FASTA/FAI/dbSNP/TBI (or the WES target BED) are missing or empty. Unset optional options echo blank lines — FREEC ignores them, matching upstream where chrFiles/mappability/makePileup are empty on the default WGS path. FREEC renames (`*_info.txt` → `{pair}.info.txt` etc.) use a scoped `find` + `while read` loop inside the per-instance scratch dir (no `{}` brace collision and no repo-root scan). `controlfreec_assesssignificance` runs `cat $(which assess_significance.R) | R --slave --args {cnvs} {ratio}` (the packaged script writes `{cnvs}.p.value.txt` beside the absolute CNVs input, which the rule moves to `{pair}.p.value.txt`); `controlfreec2bed` runs `freec2bed.pl -f {ratio} {cf_ploidy}` → `{pair}.bed`. All four Control-FREEC rules run under `set -euo pipefail`, clear stale declared outputs before calling tools, validate non-empty intermediate and declared outputs (mpileup, bgzip, renamed FREEC tables, p.value, BED), and stage `freec2bed.pl` output in scratch before moving it. FREEC2CIRCOS + MAKEGRAPH2 deliberately not ported (circos plots, heavy deps, no downstream consumer in the port) |
| MSIsensor2 MSI | `call_msisensor2` (`msisensor2_msi`) | msisensor2 0.1 | tumor-only fan-out (`wildcard.control == ''` rows, like upstream MSISENSOR2_MSI wired only on `bam_variant_calling_tumor_only_all`): stages the recalibrated CRAM/CRAI into scratch, untars `{config.msisensor2_models}` (models must be a tarball unpacking to a `models/` dir — upstream UNTAR_MSISENSOR2_MODELS), runs `msisensor2 msi -b {effective_threads} $([ "{config.wes}" = "true" ] && echo -E "-c 20" || echo -E "-c 15") -M "$SCRATCH/models" -t "$SCRATCH/tumor.{config.alignment_ext}" -o "$SCRATCH/res/{experiment}.msi"` and publishes the validated non-empty outputs `{sample}.msi`, `{sample}.msi_dis`, `{sample}.msi_somatic` to `variant_calling/msisensor2/{sample}/` (the rule shell's `{experiment}` token is the sample). Naming deviation: upstream 3.12.0's pinned `modules/nf-core/msisensor2/msi/main.nf` with `conf/modules/msisensor2.config` (no `ext.prefix`) passes `-o {prefix}` with `prefix = ${meta.id}` and publishes extensionless `{sample}`, `{sample}_dis`, `{sample}_somatic`; the port passes `-o .../{sample}.msi`, so the tool emits `{sample}.msi`, `{sample}.msi_dis`, `{sample}.msi_somatic` (the same three artifacts with a `.msi` base suffix). A `models_hg19_17sites.tar.gz` test fixture ships in `test/fixtures/` |
| Annotation beyond VEP: snpEff | `annotate_snpeff` (`snpeff_snpeff{,_freebayes,_strelka,_mpileup,_deepvariant,_manta,_tiddit,_joint,_freebayes_somatic}`) | snpeff 5.4.0c, htslib 1.24 (bgzip/tabix), xz 5.8.5 | one rule per caller VCF, mirroring the VEP fan-out (upstream `VCF_ANNOTATE_SNPEFF` on `vcf_all`): `<stem>_snpEff.ann.vcf.gz` + `.tbi` named via upstream `ext.prefix` (`conf/modules/annotate.config:21`, `modules/nf-core/snpeff/snpeff/main.nf:45`) and `-csvStats` writing `<stem>_snpEff.csv` under `reports/snpeff/<caller>/<sample>/` for MultiQC (`conf/modules/annotate.config:24`, `main.nf:42`); gated on `annotate_snpeff` + `snpeff_data_ready` (data dir is user data — upstream bundles it in the container), shells fail fast when `snpeff_db` is unset. `envs/snpeff.yaml` pins htslib 1.24 + xz alongside snpeff so every rule's `bgzip`/`tabix` come from the environment (upstream runs them from the separate `HTSLIB_BGZIPTABIX` env), not host/stub binaries. Every snpEff call passes upstream's default args `-nodownload -canon -v` (`conf/modules/annotate.config:20`, placed between the database and `-csvStats` as in `modules/nf-core/snpeff/snpeff/main.nf`) and sets `-Xmx` to 80% of the rule memory via integer arithmetic (upstream `(task.memory.mega * 0.8).intValue()`, `modules/nf-core/snpeff/snpeff/main.nf:32`). Deviation: reports use the port's caller directory names (`freebayessomatic`, joint `haplotypecaller/joint_variant_calling`) under `reports/snpeff/` rather than upstream's `meta.variantcaller`/`meta.id` layout; the port does not pass upstream's optional `-dataDir`; upstream's html/genes.txt MultiQC outputs are not declared (real snpEff 5.4c may still write them undeclared). SnpSift annmem/vardb, merge, and bcftools annotate `bcfann` are not ported |
| FreeBayes/mpileup somatic and tumor-only modes | `freebayes_somatic` (+ `bcftools_sort_freebayes_somatic`, `tabix_freebayes_somatic`, `vcffilter_freebayes_somatic`, `tabix_freebayes_somatic_filt`), `freebayes_somatic_tumor_only`, `bcftools_mpileup_call_somatic`, `bcftools_mpileup_call_somatic_tumor_only` | freebayes 1.3.10, vcflib 1.0.14, bcftools 1.23.1 | pair-fanned via `config/somatic_pairs.tsv` (empty control = tumor-only). Paired FreeBayes is the upstream joint two-BAM call with the somatic override args (`--pooled-continuous --genotype-qualities --report-genotype-likelihood-max --allele-balance-priors-off --min-alternate-fraction 0.01 --min-repeat-entropy 1 --min-alternate-count 2`, normal first, tumor second; upstream `conf/modules/freebayes.config:76-84`; tumor-only/germline keep the defaults `--min-alternate-fraction 0.1 --min-mapping-quality 1`) followed by the nf-core BCFTOOLS_SORT → TABIX → VCFLIB_VCFFILTER (`QUAL > {config.freebayes_filter}`) → TABIX chain; the paired mpileup leg publishes no VCF upstream (feeds Control-FREEC text only — the port wires it shape-faithfully for the future controlfreec leg), while the tumor-only path publishes both freebayes and mpileup VCFs into `vcf_all`. Per-caller QC/VEP legs for the paired filtered VCF ride the same fan-out (see the VCF_QC row); VEP legs additionally require `vep_cache_ready` |
| gatk4spark / bbsplit / SPRING / untar | — not ported | — | upstream Spark BQSR/ApplyBQSR/MarkDuplicates (`modules/nf-core/gatk4spark` + `*_spark` subworkflows), `bbsplit` contaminant split (`fastq_preprocess_gatk`), SPRING compressed FASTQ input (`samplesheet_to_channel` spring_1/spring_2 + `nf-core/spring`), and untar-based reference download in `prepare_genome` (UNTAR_BBSPLIT_INDEX / UNTAR_CHR_DIR / UNTAR_MSISENSOR2_MODELS); the port runs non-Spark GATK4, accepts raw FASTQ.gz, and requires user-provided reference files (the `assets/multiqc_config.yml` bbmap entry is an inert MultiQC glob leftover; the snpeff entry is now live — snpEff CSV stats auto-parse once `annotate_snpeff` runs) |
| Sentieon / Parabricks / DRAGMAP | — not ported | — | commercial accelerators (licensed binaries); out of scope |
| Upstream 3.11/3.12 additions declined (not ported) | — | — | `--tools deepsomatic` / `parabricks_*` GPU callers (`modules/nf-core/deepsomatic`, `modules/nf-core/parabricks/{applybqsr,deepsomatic,deepvariant,fq2bam,haplotypecaller,mutectcaller}` @ 3.12.0 ship **no `environment.yml`** — containers-only GPU stacks, outside this conda-first port; the licensed ones ride the commercial row above); `--joint_mutect2` patient-level joint calling (#2349/#2358 — it rides the somatic interval scatter the port does not run); `samtools fixmate` before fgbio UMI consensus on the `bwa-mem2` path (#2333 — the port's UMI branch is bwa-mem-only, there is no bwa-mem2 UMI leg to patch); `bedtools sort` of `--intervals` before splitting (#2352 — the port's intervals are the static per-chromosome `config.chromosomes` list, there is no split BED to sort; bedtools accordingly stays out of the tools census); the `MUTECT2_PAIRED`→`MUTECT2` process-label merge (#2349 — pure Nextflow `withName` relabeling, the port has no process labels to retarget) |
| VCF_QC + ENSEMBLVEP_VEP fan-out over the optional callers | `bcftools_stats_{freebayes,strelka,mpileup,deepvariant,manta,tiddit,lofreq}`, `vcftools_tstv_count_{...}`, `vcftools_tstv_qual_{...}`, `vcftools_filter_summary_{...}`, `ensemblvep_vep_{...}` (+ the paired `_somatic` variants for freebayes) | bcftools 1.23.1, vcftools 0.1.17, ensembl-vep 112.0 | upstream runs VCF_QC + VEP on every caller VCF (`vcf_all`); the port now mirrors that: when `call_freebayes`/`call_strelka`/`call_mpileup`/`call_deepvariant`/`call_manta`/`call_tiddit`/`call_lofreq` enables a caller, its VCF is QC'd (`reports/bcftools/<caller>/`, `reports/vcftools/<caller>/`) and annotated (`annotation/<caller>/`) with the same prefix conventions as the haplotypecaller rules; the somatic FreeBayes pair leg gets its own `_somatic` QC/VEP family over the paired filtered VCF (`reports/*/freebayessomatic/`, `annotation/freebayessomatic/`); tiddit's uncompressed `.vcf` uses `--vcf` instead of `--gzvcf` (as upstream). All rules are gated on their caller's flag (+ `skip_bcftools`/`skip_vcftools`/`annotate_vep`/`vep_cache_ready`) and feed the multiqc `depends_on`. VEP annotation requires a matching version-112 cache and `vep_cache_ready=true`; the pinned ensembl-vep 112.0 environment is otherwise not exercised by the default fixture path. VEP rules pass `--fasta <staged config.fasta>` only when `vep_include_fasta = true` (default false, matching upstream `params.vep_include_fasta=false`, `nextflow.config:138`; `modules/nf-core/ensemblvep/vep/main.nf:48-57`); the gate is wired across all 10 VEP rules and stages/validates `config.fasta` + `config.fasta_fai` (missing either fails closed). Env residual: `envs/vep.yaml` does not pin upstream module's `perl-math-cdf=0.1`, `gzip=1.14`, `tar=1.35` (see deviations). |

Deviations (all documented, nothing silently dropped):

- **One conda environment track.** Every computational rule declares exactly one conda environment (`envs/*.yaml`); the pre-existing system staging rule `msis_scan_stage` has no environment block. Deliberate pin differences from upstream module/image pins are documented in the Fidelity cells and audited offline by `test/env_pin_check.py` against the committed `test/env_metadata.json` snapshot (exact/immutable pins, dependency compatibility, and solved-closure transitive checks); see `PORTING.md` for the full pin rationale and DeepVariant environment details.
- **fastp split parts — runtime-discovered fan-out (`split_parts = true`)**: the
  engine has no fan-in/collection over runtime-discovered values (output_pattern
  v1), so the per-sample merge is a plan-time rule whose shell waits for the
  deterministic part count — fastp's parts are 1:1 with the part BAMs and
  `fastp_split`'s final `mv` lands all parts at once — then runs
  BAM_MERGE_INDEX_SAMTOOLS exactly once. A failed per-part alignment fails the
  run (fail-fast cancels the waiting merge), so the wait cannot hang on a
  healthy pipeline. `split_parts = true` is the default (flipped by the
  data-loss fix — the historical default aligned part `0001.` only, silently
  dropping parts 0002+ that fastp's multi-thread `--split_by_lines` emits);
  `split_parts = false` requires setting `mapped_bam = "0001"` (not
  auto-adjusted) and aligns part 0001 only, which small/medium inputs that
  fit a single part may use to skip the merge machinery. UMI consensus mode
  (`umi_read_structure`) is not supported with `split_parts` — the two gates
  are mutually exclusive; UMI requires `split_parts = false` and
  `mapped_bam = "0001"`.
- **Target intervals are combined, validated and always prepared**:
  `prepare_intervals` (always on, `depends_on = samtools_faidx`) publishes the
  combined target BED + bgzip/tabix copy under `results/intervals/` from
  `config.intervals` or the fasta `.fai` (`[0, contig_length)` per contig,
  matching upstream BUILD_INTERVALS' default `no_intervals=false`). A user
  `config.intervals` BED must be uncompressed, tab-separated,
  coordinate-sorted and grouped by contig; the rule fails closed on
  missing/empty/malformed BEDs and clears stale outputs. Upstream runs
  `bedtools sort` on a user BED and splits the BED into duration-binned chunks
  (with `MergeVcfs`/mpileup concatenation); the port passes the single
  combined BED (no bedtools dependency, no split). Consumers: Strelka/Manta
  `--callRegions` (`target.bed.gz` + `.tbi`), DeepVariant `--regions`, LoFreq
  `-l`, Control-FREEC mpileup `-l`, joint GenomicsDBImport `--intervals`.
  DeepVariant does not pass `--par_regions_bed` because upstream 3.12.0
  hardcodes `par_bed = [[id:'null'],[]]` at its only call site
  (`subworkflows/local/bam_variant_calling_deepvariant/main.nf:27`).
  Control-FREEC WES `captureRegions` and CNVkit WES `--targets` still use
  `config.cnvkit_targets` rather than `intervals_bed_combined`/`target.bed`.
- **scatter/gather is opt-in and uses per-chromosome intervals**: the
  upstream per-interval fan-out (duration-binned windows) becomes
  `scatter_gatk = true` in the port — one interval per chromosome (the
  engine's scatter needs a static value list, so `config.chromosomes`
  replaces upstream's `nucleotides_per_second` binning; both split a
  whole-genome interval set, but per-chromosome granularity is coarser),
  emitted by `create_intervals_bed`/`tabix_interval` from the `.fai`. Off by
  default: BQSR, ApplyBQSR, HaplotypeCaller (and joint GenotypeGVCFs) run as
  single whole-genome jobs (the joint path consumes the combined target
  `target.bed` from `prepare_intervals`). Every gather (GatherBQSRReports,
  samtools merge+index, MergeVcfs) writes the same output paths in both
  branches, so the branches are exchangeable without touching downstream
  rules.
- **WES/region-sensitive caller flags**: Strelka germline/somatic and Manta
  germline/somatic pass `--exome` when `wes = true` (upstream ext.args
  `params.wes ? '--exome' : ''`) and `--callRegions <staged target.bed.gz>`;
  Manta uses `--reference <fasta>` (not `--referenceFasta`); Strelka somatic
  passes `--indelCandidates` from Manta's `candidate_small_indels` when
  `call_manta_somatic = true` (upstream passes it whenever tools includes
  manta; port gates on the Manta somatic toggle, so `call_strelka_somatic`
  alone runs without it). Joint GenomicsDBImport always passes
  `--genomicsdb-shared-posixfs-optimizations true --bypass-feature-reader`
  and adds `--merge-input-intervals` for WES; all three MergeVcfs rules stage
  `config.dict` and pass `--SEQUENCE_DICTIONARY`. Missing target BEDs/indexes,
  Manta candidate VCFs/indexes and sequence dictionaries fail closed; stale
  outputs are cleared in these rules.
- **VEP environment residual**: `envs/vep.yaml` pins ensembl-vep 112.0 and
  htslib 1.21 but does not pin the upstream module environment's
  `perl-math-cdf=0.1`, `gzip=1.14`, `tar=1.35` (upstream also pins
  ensembl-vep 116.3 / cache 116; this port deliberately keeps the 112.0 env
  and cache 112). The missing pins are documented rather than faked; the
  `vep_include_fasta` gate (default false, upstream default) stages and
  validates `config.fasta` + `config.fasta_fai` before passing `--fasta`.
- **CNVkit scope**: the port implements only the paired tumor-normal CNVkit
  branch (no germline normal-only or tumor-only mode, no separate
  `CNVKIT_CALL` process, no germline `--filter ci`, pair-prefixed outputs
  from batch, scratch `tumor.bam`/`normal.bam` CRAM conversion instead of
  upstream `${BaseName}.bam`, always `--output-reference my_reference.cnn`,
  no optional precomputed reference; upstream hardcodes `generate_pon =
  false` in `bam_variant_calling_cnvkit`). See the Fidelity row for the exact
  upstream prefixes and target wiring.
- **snpEff remaining deviations**: args `-nodownload -canon -v`, `-Xmx` at
  80% of rule memory, `<stem>_snpEff.ann.vcf.gz` + `.tbi` and
  `<stem>_snpEff.csv` naming match upstream 3.12.0
  (`conf/modules/annotate.config:20-24`,
  `modules/nf-core/snpeff/snpeff/main.nf:32,42,45`). Reports publish under
  `reports/snpeff/<caller>/<sample>/` with the port's caller directory names
  (`freebayessomatic`, joint `haplotypecaller/joint_variant_calling`) rather
  than upstream's `meta.variantcaller`/`meta.id` layout; the port does not
  pass upstream's optional `-dataDir`, and upstream's HTML/genes.txt MultiQC
  outputs are not declared (real snpEff 5.4c may still write them
  undeclared).
- **Varlociraptor scenario rendering and somatic-pair scope**: the three
  upstream 3.12.0 yte scenario templates ship verbatim under `assets/` and are
  rendered in the rule shells with `awk` (`?sex_string` from `config.sex`
  values `XX`→`female`/`XY`→`male`, other values fail closed; tumor-only
  `?contamination` from `config.varlociraptor_contamination` validated in
  `[0,1]`; unresolved placeholders fail closed), so no `yte` CLI is needed.
  Upstream has no contamination default and errors when a tumor sample omits
  the samplesheet `contamination` field; the port's single global
  `varlociraptor_contamination = 0.0` default is a documented deviation.
  Only the germline and tumor-only legs are ported; upstream's somatic
  tumor/normal pair leg (joint `--obs normal=... tumor=...` plus
  `CONCAT_SOMATIC_STRELKA`) is not implemented, and
  `assets/varlociraptor_somatic.yaml` is shipped for template parity only and
  unused by any rule. This absence is not claimed as covered.
- **MSIsensor2 output naming**: upstream 3.12.0's pinned
  `modules/nf-core/msisensor2/msi/main.nf` with `conf/modules/msisensor2.config`
  (no `ext.prefix`) passes `-o {prefix}` with `prefix = ${meta.id}` and
  publishes extensionless `{sample}`, `{sample}_dis`, `{sample}_somatic`; the
  port passes `-o "$SCRATCH/res/{experiment}.msi"` and publishes
  `{sample}.msi`, `{sample}.msi_dis`, `{sample}.msi_somatic` (the same three
  artifacts with a `.msi` base suffix).
- **ASCAT correction/BED/threshold semantics**: `ascat_somatic` passes the
  staged `prepare_intervals` target BED as `BED_file` only when `wes = true`
  (fail-closed on missing/empty); upstream passes `intervals_bed_combined` for
  WES. Thresholds come from `ascat_min_base_qual`/`ascat_min_map_qual`/
  `ascat_min_counts` (upstream defaults 20/35/10, empty omits the helper
  argument, non-integers fail closed). GC-only and GC+RT `correctLogR` run
  after `plotRawData` and before `aspcf` with upstream plot suffixes
  `.after_correction_gc.`/`.after_correction_gc_rt.`; GC/RT inputs may be a
  file or one-file directory (multiple files fail closed). RT without GC fails
  closed in the port, whereas upstream silently ignores RT alone with no
  warning (upstream warns only when both GC and RT are absent). Upstream's
  single-file allele/loci basename quirk is unchanged. Seed 42 (prepareHTS and
  aspcf) and gamma 1 (`runAscat`) match upstream.
- **BAM_CONVERT_SAMTOOLS collapse (UMI path)**: at this upstream commit the
  four `samtools view` calls in `bam_convert_samtools` have no distinguishing
  `-f/-F` flags anywhere in `conf/` (grep-verified), so the view → merge →
  collate → cat machinery emits four identical BAMs and **doubles the reads**
  in the merged output. The port reproduces the functional intent with a
  single `samtools collate -O | samtools fastq` instead.
- **CNN-scored intermediate location**: upstream disables the
  CNNSCOREVARIANTS publishDir (the `{sample}.cnn.vcf.gz` stays in the task
  workdir); oxo-flow hands files between rules through `results/`, so the
  port keeps it under `results/variant_calling/cnnscorevariants/` (same for
  the joint VQSR intermediates, unpublished upstream).
- **reference-prep outputs are published**: upstream leaves built
  BWA/BWAmem2 indexes, `.dict` and `.fai` in the task workdir unless
  `save_reference`; oxo-flow requires tracked outputs, so the port publishes
  them under `results/reference/` — point `bwa_index_dir` /
  `bwa_mem2_index_dir` / `fasta_fai` / `dict` at those paths to use them.
- **single-lane model**: `meta.id` = `{sample}` from BWA-MEM onward
  (upstream: `{sample}-{lane}`); preprocessing stage files keep the upstream
  `{sample}-{lane}` prefix. Read-group IDs follow upstream
  `addReadgroupToMeta` (`workflows/sarek.nf:656-675`) except for the omitted
  flowcell prefix: non-UMI ID is `{sample}.{lane}` and PU `{lane}`, UMI ID is
  `{sample}` and PU `consensus`, SM is `{config.patient}_{sample}`, LB
  `{sample}`, DS `{config.fasta}`, PL `{config.seq_platform}`, plus
  `CN:{config.seq_center}` only when `seq_center` is non-empty. Upstream
  `sample_lane_id` prepends `${flowcell}.` when a flowcell is supplied; the
  port has no flowcell config key and omits that prefix.
- **BWA-MEM alignment args**: upstream `aligner.config` appends `-B 3` for
  tumor samples (`meta.status == 1`, BWA-MEM mismatch penalty `-B`
  lowered from the default 4 to 3 for tumor/normal pairs, not an
  insert-size penalty); the port's `bwa_mem` rules always run
  `-K 100000000 -Y` without `-B 3`, for all samples.
- **Per-rule reference staging**: rules do not copy the reference into the
  shared repository working directory. Each rule that needs the reference
  creates a private `mktemp -d` scratch tree
  (`${TMPDIR:-/tmp}/sarek.<rule>.<instance>.XXXXXX`, removed on exit), stages
  the reference FASTA/`.fai`/`.dict` and known-sites VCFs as symlinks inside
  it under the local names GATK expects (`reference.fasta`,
  `reference.fasta.fai`, `reference.dict`), and points `--tmp-dir`/`--TMP_DIR`
  (and `TMPDIR`) at its own scratch tmp directory. Configured reference paths
  may be relative (resolved against the repo root) or absolute (empty values
  are rejected with a key-naming error); scratch links always target absolute
  paths, and scratch setup (`mktemp`, scratch `mkdir`/`cd`) exits on failure
  even in non-strict optional shells. BWA rules read the index directly from
  `bwa_index_dir`/`bwa_mem2_index_dir` with discovery scoped to that directory
  (and fail fast unless exactly one `*.amb` index set is present, avoiding a
  silent pick between 32-bit/64-bit sets). Tool-produced outputs are also
  written into the per-instance scratch `res/` directory (explicit tool output
  paths/prefixes, e.g. fastqc `--outdir`, fastp `--out1/--out2/--json/--html`,
  GATK `--output`, bcftools/vcftools `--out`, mosdepth prefixes) and moved to
  the declared `{config.out_dir}` paths only after the tool completes; no rule
  `mv`s a tool output from the shared repository working directory. Helper
  scripts that derive output names from a prefix or cwd (ASCAT, Control-FREEC
  `assess_significance.R`, CNVkit/goleft workdirs) run inside scratch with
  absolute inputs and relative output names — ASCAT in particular gets a
  relative pair prefix from the scratch `res/` cwd because ASCAT 3.2.0 builds
  plot names via `file.path(".", ...)`, which breaks on absolute prefixes.
  Other tool-created scratch files (fastq input links, `sample_name.list`,
  `alleles.vcf.gz`, strelka/manta run dirs, deepvariant temp dirs,
  cnvkit/Control-FREEC work dirs, goleft indexcov, scatter per-sample
  intermediates) also use per-instance scratch directories. This removes the
  shared-cwd overwrite and temp-namespace races between concurrent
  samples/rules (including `--rerun`); `samtools_faidx` indexes a scratch
  symlink so the configured FASTA stays read-only.
- **`known_indels`** is a TOML array (2 GRCh38 files); both it and
  `known_indels_tbi` must be updated together when changing references.

## Test

```bash
bash test/run.sh
```

Runs the tracked-workflow container guard, DeepVariant helper-bundle hash
check, `oxo-flow validate`, `oxo-flow lint`, dry-run smoke/branch checks
(`test/g1_dryrun_checks.sh`: WES mosdepth, joint GenomicsDB GVCF expansion,
scatter interval edges, reference-FAI ordering, HaplotypeCaller scatter
chain, DeepVariant WES/WGS, Mutect2 paired/tumor-only orientation and
contamination wiring, scatter CRAM/BAM merge mode, CNVkit WGS/WES method
selection), the offline env-pin audit (`test/env_pin_check.py` +
`test/env_metadata.json`: exact/immutable pins, dependency compatibility and
solved-closure transitive checks), static contract checks
(`test/audit_g1_contract_check.py`), executed shell-branch tests with
deterministic stubs (`test/audit_g1_branch_test.sh`), regression/mutation
checks (`test/audit_g1_mutation_test.sh`), staging checks
(`test/staging_test.sh`), FilterVariantTranches fixture-resource checks
(`test/vqsr_check.py`) and executed scientific-alignment branch tests
(`test/audit_science_branch_test.sh`: default FilterVariantTranches resources,
all 10 VEP rules' default `vep_custom_args` + override, the `vep_include_fasta`
default-false and true `--fasta` branches, missing-FASTA/missing-index failure
injection and mutation checks). `test/audit_p2_test.sh` executes the P2
scientific-audit fixes against rendered production shells with deterministic
stubs: `prepare_intervals` (default `.fai`, custom BED, malformed/empty/missing
BED failures, stale outputs, mutation), Strelka/Manta germline and somatic
(`--callRegions`, WES `--exome` on/off, `--indelCandidates` Manta gate,
missing BED/index/candidate/output failures, stale clearing, mutations),
LoFreq `-l`/`--call-indels`, Control-FREEC mpileup `-l` on both legs,
DeepVariant `--regions` + `config.intervals` content propagation and no
`--par_regions_bed`, GenomicsDBImport `--bypass-feature-reader` + WES
`--merge-input-intervals`, and all three MergeVcfs `--SEQUENCE_DICTIONARY`
rules (failure injection + mutations proving each reversion fails a test).
Phase-1 branch-coverage executed shell tests
(`test/branch_coverage_phase1_test.py` + `test/branch_coverage_phase1_stub.py`)
render and run the actual production shells for 33 hardened rules (6 UMI,
4 BWA/BWA-MEM2 aligner rules including both split-part variants, 2
MarkDuplicates, 11 core stats/BaseRecalibrator/ApplyBQSR/mosdepth/
HaplotypeCaller/CNNScoreVariants/bcftools/vcftools rules, and all 10 snpEff
rules) with deterministic stub tools: exact tool argv/flag assertions,
numeric/content assertions, relative and absolute input paths, missing-input
negative runs for every rule (plus later-input omissions for multi-input
rules), stale file/directory/symlink shapes, failure and missing/empty output
injection, input-inside-output guard checks, exact snpEff `-csvStats`
declared-basename contract checks, and per-rule mutation self-tests for
stale-output clearing, output validation, scratch cleanup trap, input guards
and snpEff `-csvStats` suffix removal, plus representative input-presence
guard mutations and the snpEff old malformed double-brace guard regression.
The executed gated-branch suite (`test/branch_coverage_gated_test.py` +
`test/branch_coverage_gated_stub.py`) renders and runs the production shells
for the remaining 73 config-gated rules (FreeBayes germline/somatic chains,
bcftools mpileup, TIDDIT/SVDB, goleft indexcov, CNVkit batch/genemetrics/
export, MSIsensor2, NGSCheckMate, joint HaplotypeCaller GVCF/GenotypeGVCFs/
VQSR/scatter chains, per-caller QC rules and report tails) with deterministic
stubs: exact tool argv and content assertions, missing-input and tool-failure
injection with stale file/dir/symlink clearing, missing-output injection,
rerun and guard mutation self-tests (866 executed runs, 355 mutation
self-tests). `test/test_branch_truth_table.py` recomputes the 172-rule
expansion model from `main.oxoflow`, pins the config defaults, finds a
decisive toggling witness for every `when` atom (44 atoms), verifies all 43
pair-wildcard rules stay gated off with the header-only
`config/somatic_pairs.tsv` and expand correctly for filled pair/tumor-only
rows, compares the model with 16 engine `dry-run --json` scenarios (exact
instance names and run/skip status), and runs 7 gate-removal mutations
(one with an engine spot-check). `test/branch_coverage_inventory.json` +
`test/branch_coverage_inventory_test.py` record every rule's `when` atoms,
fan-out/default classification and actual executed-test evidence from the
suite's `SAREK_EXECUTED_MANIFEST` (harnesses append a rule only after
executing its rendered shell; no name matching), with 20 drift mutations
proving that rule, `when`, atom, config-default, fan-out, evidence,
output_pattern, and manifest per-rule run-count/total-run/module-set edits
fail the inventory check (the manifest cross-check compares exact per-rule
run counts, total runs, and module sets against the committed evidence).
`test/usability_claims_test.py` guards the coupled
config combinations (dry-run matrix for `split_parts`/`mapped_bam`,
`save_output_as_bam`/`alignment_ext`/`recal_index_ext`, `umi_read_structure`,
and `call_strelka_somatic` without `call_manta_somatic`), asserts dry-run
scheduling/gating for the optional branches (UMI, reference preparation,
Manta, indexcov, NGSCheckMate, VEP, snpEff, joint germline), checks the
README/metadata contracts documented
below, and runs `bash -n` on every engine-rendered rule shell plus the
source rule shells; `test/usability_refprep_test.sh` executes the reference
preparation rule shells with deterministic stubs. CI runs the same script
on every push.

The suite needs `bash`, `python3`, `git` (run from a git worktree; the
tracked-file guard uses `git ls-files`) and `oxo-flow`; it runs offline and
backs up/restores `config/somatic_pairs.tsv` around the branch dry-runs. It
uses temporary directories and does not delete pre-existing `results/`. CI
pins oxo-flow v0.38.0 with SHA-256 verification. `test/run.sh` creates a
temporary `SAREK_EXECUTED_MANIFEST` (unless one is supplied) and exports it
to the executed-shell harnesses, which append `<rule>\t<module>` only after
actually executing the rendered rule shell; the inventory test cross-checks
that manifest against the committed evidence (per-rule run counts, total runs,
and module sets) and the temp file is removed on exit (success or failure).
The manifest counts only deterministic harness executions: the optional
real-htslib snpEff shell check in `test/audit_p1_test.sh` runs when real
`bgzip` and `tabix` are on PATH but is excluded from the manifest because it
is host-dependent (the full committed manifest is 172 rules, 1708 runs,
13 modules).

### Verification scope and known limitations

- **Live evidence:** the most recent host live run (base commit `66eb795c`,
  oxo-flow v0.38.0) reported `Cluster: 36 succeeded, 0 skipped, 0 failed
  exit=0`, matching the default dry-run plan's 36 runnable instances over 19
  rule templates (17 sample-expanded ×2 plus 2 cohort singletons); the other
  151 rule templates are plan-skipped by default gates (including the 43
  pair-wildcard rules gated off by the header-only `config/somatic_pairs.tsv`)
  and the 2 `output_pattern` consumers (`bwa_mem_split`, `bwa_mem2_split`)
  are deferred to runtime part discovery. The earlier recorded live run (base
  commit `000dceb8`, oxo-flow v0.38.0, 2026-12-22, exit 0) executed the
  **single-part** configuration (`split_parts = false`, `mapped_bam = "0001"`;
  35 tasks, `vep_cache_ready = false`). The shipped **default**
  `split_parts = true` runtime-discovered multi-part path (`fastp_split` →
  `bwa_mem_split`/`bwa_mem2_split` → `bam_merge_index_samtools`) was **not**
  exercised by that live run, and this workflow revision has a different
  checksum from both live-tested base commits, so no live evidence is bound
  to this head. The default multi-part path is covered by validate/dry-run
  (which schedules `fastp_split` and `bam_merge_index_samtools`), `bash -n`
  on all rendered and source rule shells, and executed stub-shell tests:
  `fastp_split` and `bam_merge_index_samtools` in
  `test/audit_g1_branch_test.sh`, and both per-part BWA/BWA-MEM2 shells
  (`bwa_mem_split`, `bwa_mem2_split`) plus their single-part twins (`bwa_mem`,
  `bwa_mem2`) in `test/branch_coverage_phase1_test.py`. VEP
  annotation is skipped while `vep_cache_ready = false` (upstream `tools`
  defaults to `null`; the port ships a germline default, and the cache is
  user data that must match `vep_cache_version = 112`). The VEP
  `vep_include_fasta` gate defaults to false (upstream default) and is
  stub-executed for both false and true (staging/validating `fasta` +
  `fasta_fai` and passing `--fasta`), including missing-FASTA/missing-index
  failures and a mutation self-test.
- **Fixture runs:** the synthetic chr21 calls do not overlap Broad
  dbSNP/Mills/known-indels/known_snps, so FilterVariantTranches needs the
  bundled `test/fixtures/filtervarianttranches_fixture_resources.vcf.gz`
  (+ `.tbi`) via `vqsr_snp_resources`/`vqsr_snp_resources_tbi`; real data
  keeps the Broad resources with overlapping variants.
- **Branch coverage matrix (executed vs live):** the default live path is
  19 rule templates / 36 instances. All 172 rule templates have executed
  rendered-shell evidence recorded in `test/branch_coverage_inventory.json`
  (actual `SAREK_EXECUTED_MANIFEST` provenance; no name matching), but this
  is deterministic stub/fixture coverage, not live tool/data verification:
  `test/branch_coverage_gated_test.py` executes the 73 remaining gated rules
  (FreeBayes germline/somatic chains, bcftools mpileup, TIDDIT/SVDB, goleft
  indexcov, CNVkit export, MSIsensor2, NGSCheckMate, joint
  GVCF/GenotypeGVCFs/VQSR and scatter/gather chains, per-caller QC rules and
  report tails), `test/branch_coverage_phase1_test.py` executes 33 rules (all
  6 UMI rules, 4 BWA/BWA-MEM2 aligners, both MarkDuplicates, core
  stats/recalibration/HaplotypeCaller/CNNScoreVariants/bcftools/vcftools and
  all 10 snpEff rules), and the existing suites execute the rest (all 10 VEP
  rules, Manta, Strelka, LoFreq, Control-FREEC, ASCAT, Mutect2 family, MuSE,
  MSIsensor-pro, CNVkit batch/genemetrics, joint GenomicsDB/MergeVcfs,
  scatter merge, MultiQC, reference preparation, FastQC/fastp/mosdepth/
  DeepVariant/TIDDIT/SVDB). All source and rendered shells pass `bash -n`;
  dry-run matrix tests assert config gating (including the coupled settings
  above and no dropped rules). The 43 pair-wildcard rules stay gated off
  whenever `config/somatic_pairs.tsv` is header-only: they appear as
  unexpanded templates with skip status even when every `call_*` flag is on
  (truth-table scenario `somatic-flags-no-pairs`; engine lint emits the
  expected unexpanded-pair warnings). Filling the pair sheet expands them per
  pair: non-empty `control` selects paired rules and empty `control` selects
  tumor-only rules. Upstream nf-core/sarek 3.12.0 has no pair-file null
  fan-out — somatic pairs come explicitly from the samplesheet — so this
  file-driven gating is a documented port convention, verified against the
  engine in 16 dry-run scenarios. The snpEff rules follow upstream nf-core
  by passing `-csvStats` a path ending in `.csv` and leaving stats enabled (no
  `-noStats`, which in snpEff 5.4c disables CSV stats too); real snpEff
  therefore also writes an undeclared default `snpEff_summary.html` in the
  rule cwd and `<base>.genes.txt` in scratch. Only the CSV is declared for
  MultiQC, and the stub models those real side outputs. None of the gated
  callers, joint/VQSR, annotation, CNV/SV, UMI, scatter/gather or per-caller
  VEP/snpEff rules is live-run in the default fixture path; validate and run
  them with your reference data, VEP cache/snpEff database and real
  environments before production use. Real conda/pixi environments and the
  real gated tools are not built or executed in CI; the deterministic stubs
  are not substitutes for live tool runs.
- **DeepVariant** requires a glibc >= 2.34 host (see Requirements); the
  pinned env is not functional for its native entrypoints on older glibc.
- **Input size:** `split_parts = true` (default) has no input cap;
  `split_parts = false` requires `mapped_bam = "0001"` and relies on
  fastp's single-part output (~50M pairs).
- **Reference arrays:** `known_indels`/`known_indels_tbi` are arrays updated
  together; `chromosomes` must match the FASTA `.fai` when `scatter_gatk=true`.

## Source

Upstream: **[nf-core/sarek](https://github.com/nf-core/sarek)** @ `3.12.0`
(commit `786a11bb4f989751d1c4bb87908ffc6096635ff3`), MIT license. Created
2026-08-15; this workflow may lag behind upstream releases. See
[NOTICE.md](NOTICE.md) for attribution.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream attribution in
[NOTICE.md](NOTICE.md); the upstream MIT license is included verbatim at
[LICENSE.upstream](LICENSE.upstream).

# oxo-flow-sarek — WGS/WES germline and somatic variant calling

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-sarek-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-sarek-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-sarek-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-sarek/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-sarek/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Official port of [`nf-core/sarek`](https://github.com/nf-core/sarek) @ `3.12.0` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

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
(`save_output_as_bam = true`), UMI consensus preprocessing
(`umi_read_structure = "3M2S+T"`), optional callers FreeBayes, Strelka2,
Manta, bcftools mpileup, TIDDIT (plus somatic TIDDIT/SVDB and somatic
FreeBayes / bcftools mpileup pair legs via `config/somatic_pairs.tsv`),
goleft indexcov (WGS only), DeepVariant, MuSE, MSIsensor-pro, CNVkit, LoFreq,
varlociraptor, ASCAT, Control-FREEC, MSIsensor2 and
NGSCheckMate (`call_*` / `tools_ngscheckmate`), and joint germline genotyping
with VQSR (`joint_germline = true`), per-chromosome scatter/gather for the
GATK steps (`scatter_gatk = true`), and per-caller VCF QC + VEP annotation
(auto-enabled with each `call_*` caller; VEP rules additionally require
`vep_cache_ready`). The default configuration reproduces the upstream default
plan with one deliberate gate: upstream's default tool set includes VEP, but
the VEP cache is user data that is not shipped here (upstream bundles it in
the container at `/.vep`). The port therefore keeps `annotate_vep = true`
while `vep_cache_ready = false` skips the VEP rules until a cache is staged
at `vep_dir_cache` and the flag is set; every other added branch appears only
as a skip until its flag is set. A default run without a cache is the
upstream default plan minus VEP annotation.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.12.0**. Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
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
  `main.oxoflow` at your bundle:
  - genome FASTA plus `.fai` and `.dict` (`fasta` / `fasta_fai` / `dict`);
  - a BWA index directory (`bwa_index_dir`) — and `bwa_mem2_index_dir` when
    using the `bwa-mem2` aligner (or build both with `prepare_reference = true`);
  - GATK bundle known-sites VCFs with `.tbi` (`dbsnp` + `known_indels`):
    `dbsnp_146.hg38.vcf.gz`, `Mills_and_1000G_gold_standard.indels.hg38.vcf.gz`,
    `Homo_sapiens_assembly38.known_indels.vcf.gz`;
  - joint germline only: the 1000G omni2.5 SNP VCF (`known_snps` +
    `known_snps_tbi`) for VQSR;
  - Mutect2 contamination estimation only: a common-variant sites VCF + `.tbi`
    (`contamination_resource` / `contamination_resource_tbi`, e.g. the
    upstream gnomAD `af-only-gnomad.hg38.vcf.gz`), required by GATK
    GetPileupSummaries;
  - NGSCheckMate only: the SNP position BED (`ngscheckmate_bed`);
  - a VEP cache (GRCh38, homo_sapiens, cache version 112 — must match the
    ensembl-vep 112 binary in envs/vep.yaml; a gtf2vep-built subset cache
    works too) at `vep_dir_cache` (default `/.vep`, as upstream) +
    `vep_cache_ready = true` for the annotation step (upstream fails hard
    without the cache; the port gates the VEP rules on the flag instead, so
    with the shipped `vep_cache_ready = false` VEP annotation is skipped;
    `annotate_vep = true` still requests it, and setting `annotate_vep = false`
    opts out explicitly).
  The shipped reference defaults (`/data/references/GRCh38/...`, `/.vep`)
  mirror the upstream GRCh38 igenomes/container layout and are placeholders:
  point them at your local bundle in `[config]` (or override with `--arg`,
  e.g. a bench host profile). Rule shells fail fast with a clear message
  naming the missing or empty setting instead of staging a missing file.
- **Input reads** — paired-end FASTQ at `raw/{sample}_R1.fastq.gz` and
  `raw/{sample}_R2.fastq.gz`; supported input size is capped at ~50M read
  pairs per sample (fastp split cap; the default `split_parts = true` path
  aligns every emitted part — the historical single-part default silently
  dropped parts 0002+, see Fidelity).
- **Compute** — up to 24 CPUs / 36 GB per rule (BWA-MEM: 24 threads / 30G;
  VEP: 6 threads / 36G).
- **Tools** — conda environments declared per rule in `main.oxoflow`
  (`[rules.environment] conda = "envs/*.yaml"`; every computational rule uses
  a conda spec under `envs/`; the one pre-existing system staging rule
  `msis_scan_stage` has no environment block). The upstream module/image pins are retained
  in comments and the fidelity table as provenance; no rule requires a
  container runtime. The opt-in DeepVariant branch uses
  `envs/deepvariant.yaml` (DeepVariant 1.10.0 prebuilt release binaries and
  seven savedmodels fetched at environment-build time from Google's public
  GCS bucket, pinned by GCS generation + md5 via helper bundle
  `envs/_tools/deepvariant_1_10_0`; Python 3.10.14, TensorFlow 2.16.1,
  tf-keras 2.16.0, Keras 3.5.0, JAX/jaxlib 0.4.30, etils 1.7.0, intervaltree
  3.1.0, ml_collections 0.1.1, psutil 5.9.8, pinned pandas/scikit-learn/pysam/
  Pillow/altair/jsonschema/ipython/protobuf 4.21.9, and bioconda
  samtools/bcftools 1.15.1, parallel 20260922, unzip 6.0, crcmod 1.7). The
  launcher extracts each verified zipapp with Python and runs the entry
  script with the env's `sys.executable` (never its hardcoded
  `/usr/bin/python3`), so no container runtime or runtime network is needed.
  **Known host blocker:** the official 1.10.0 native modules (`_message.so`,
  `examples_from_stream.so`) require GLIBC >= 2.34; the bench host is Rocky
  Linux 8 / glibc 2.28, so the env builds and its Python stack imports but
  the four native-bearing entrypoints (`make_examples`, `call_variants`,
  `postprocess_variants`, `vcf_stats_report`) exit with an explicit
  GLIBC >= 2.34 message. Run this opt-in branch on a glibc >= 2.34 host, or
  build DeepVariant 1.10.0 from source against the host glibc. A
  `# helper-bundle-sha256` line in `envs/deepvariant.yaml` (checked by
  `test/run.sh`) makes any helper edit invalidate the env key; the installer
  accepts an optional `OXO_DV_ARTIFACT_CACHE` directory for slow/flaky egress;
  its layout is `<cache>/1.10.0/<artifact path>` (matching `artifacts.json`
  paths, e.g. `<cache>/1.10.0/bin/make_examples.zip` and
  `<cache>/1.10.0/models/wgs/...`), verified by pinned size + md5; the
  installer reads existing entries and does not populate the cache itself.
- **Disk** — `results/` grows with per-sample CRAMs, VCFs and reports; the
  GRCh38 reference bundle and VEP cache require substantial disk space of
  their own.

## Usage

```bash
# 1. install oxo-flow (see Requirements)
# 2. prepare data: raw/<sample>_R1.fastq.gz / _R2.fastq.gz (see bundled raw/ fixtures)
# 3. point the reference config at your GRCh38 bundle
#    (main.oxoflow [config] fasta/fasta_fai/dict/bwa_index_dir/dbsnp/known_indels)
# 4. preview the plan
oxo-flow dry-run main.oxoflow
# 5. run
oxo-flow run main.oxoflow -j 8
# 6. run a subset
oxo-flow run main.oxoflow -t multiqc --samples first:2
```

The bundled fixtures (`raw/test_R1.fastq.gz` / `raw/test_R2.fastq.gz`, from
nf-core/test-datasets; `raw/test2_R1.fastq.gz` / `raw/test2_R2.fastq.gz` are
symlinks to the same files for the default two-sample cohort) let you
exercise the DAG from FastQC through BWA-MEM; the BWA-MEM step itself needs a
GRCh38 index (`config.bwa_index_dir`), and the BQSR/Haplotypecaller/VEP steps
need the corresponding GATK bundle files and a VEP cache. For synthetic-fixture
FilterVariantTranches runs, `test/fixtures/filtervarianttranches_fixture_resources.vcf.gz`
(+ `.tbi`) contains the 21 chr21 SNP sites called from these bundled reads on
Broad GRCh38; set `vqsr_snp_resources` / `vqsr_snp_resources_tbi` to it only
for fixture runs. It is synthetic test input (not biological truth); real-data
deployments leave the `vqsr_*_resources` lists empty and keep the Broad
dbSNP + known_indels defaults.

## Source

Upstream: **[nf-core/sarek](https://github.com/nf-core/sarek)** @ `3.12.0`
(commit `786a11bb4f989751d1c4bb87908ffc6096635ff3`), MIT license. Created
2026-08-15; this workflow may lag behind upstream releases. See
[NOTICE.md](NOTICE.md) for attribution.

## Fidelity

Rows cover every upstream process/rule on the default main execution path plus
every ported optional branch (gated by config flags; branch defaults are noted
in the table — e.g. `split_parts = true` is on by default). "not ported" rows
carry a reason + evidence.

| Upstream process/rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| FASTQC | `fastqc` | fastqc 0.13.0 (envs/fastqc.yaml; wave image `community.wave.seqera.io/library/fastqc:0.13.0--b342db7b694c9af4` — upstream `modules/nf-core/fastqc/main.nf` @ 3.12.0; the pre-rebaseline biocontainers 0.12.1 image is retired) | same FastQC invocation; the port passes an explicit `--outdir "$SCRATCH/res"` and moves the validated html/zip outputs to the declared paths — FastQC 0.13 writes each input's report next to that input file by default, so the scratch-staged symlinks would otherwise land in scratch instead of the repo cwd |
| FASTP | `fastp` | fastp 1.1.0 | upstream default trimming/splitting module (TrimGalore does not exist in 3.12.0 — `grep -ri trimgalore` over the upstream tree is empty; the `--trim_fastq_trimgalore` param was dropped in 3.10.0) |
| BWA_MEM | `bwa_mem` | bwa 0.7.17 (envs/bwa-samtools.yaml; the 0.7.19 image is used by the prepare_reference rules) | upstream default aligner is `bwa-mem`, not `bwa-mem2`; read-group flags from sarek.nf; prefix `{meta.id}.{reads[0] token}` = `test.0001` under split_fastq; the same env pins samtools 1.21 + htslib 1.21 (the newest zlib-1.2-compatible pair for bwa 0.7.17; samtools 1.22+ requires libzlib >=1.3.1) |
| BWA_MEM2 | `bwa_mem2` | bwa-mem2 2.2.1 | `aligner = "bwa-mem2"` (upstream `params.aligner`); same `-K 100000000 -Y -R` args as BWA_MEM; shares bwa_mem's output path — the two rules are mutually exclusive via `when`, all downstream rules are unchanged; index from `bwa_mem2_index_dir` |
| GATK4_MARKDUPLICATES | `gatk_markduplicates` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pin at this tag is 4.6.2.0 for some processes) | default CRAM branch (`save_output_as_bam=false`) |
| GATK4_MARKDUPLICATES (BAM branch) | `gatk_markduplicates_bam` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pin at this tag is 4.6.2.0 for some processes) | `save_output_as_bam = true`; `--CREATE_INDEX true`, no CRAM conversion; `.md.bai` renamed to `.md.bam.bai` (upstream BAM_MERGE_INDEX_SAMTOOLS); downstream rules read `{config.alignment_ext}` / `{config.recal_index_ext}` (set `"bam"` / `"bam.bai"` together) |
| MOSDEPTH (post-MD) | `mosdepth_md` (WGS) / `mosdepth_md_wes` (WES) | mosdepth 0.3.14 (exact env pin) | `when` selects `!config.wes` vs `config.wes`. WGS: ext.prefix `{meta.id}.md`, `-n --by 500` + `--fast-mode` (`--fast-mode` additionally gated on `config.mosdepth_fast_mode`, upstream 3.12.0 #2351, default true) → regions BED/CSI. WES: upstream ext.args is empty, so the twin runs mosdepth without `-n/--by/--fast-mode` and publishes the actual per-base BED/CSI outputs instead of failing on missing regions |
| SAMTOOLS_STATS (post-MD) | `samtools_stats_md` | samtools 1.24 | ext.prefix `{meta.id}.md.{alignment_ext}`; 1.24 is the version in the `htslib_samtools` stats/index images (the BWA env pins samtools 1.21 + htslib 1.21 for bwa 0.7.17's zlib-1.2 ABI) |
| GATK4_BASERECALIBRATOR | `gatk_baserecalibrator` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pin at this tag is 4.6.2.0 for some processes) | known-sites = dbsnp + Mills gold standard + known indels (GRCh38); single whole-genome job by default; per-chromosome jobs under `scatter_gatk = true` (see the scatter/gather row) |
| GATK4_APPLYBQSR | `gatk_applybqsr` | gatk4 4.5.0.0 + samtools 1.14 (envs/gatk4.yaml; upstream module pin at this tag is 4.6.2.0 for some processes) | streaming form (upstream 3.12.0 #2318 `bam_applybqsr`): GATK emits BAM on stdout, `samtools view --write-index` writes the CRAM + index — CRAM pinned `-O cram,version=3.0` (explicit CRAM 3.0: GATK 4.5's htsjdk rejects CRAM 3.1 — cf. the #4 merge fix; the GATK4 env pins samtools/htslib 1.14); BAM branch uses `-b`; single whole-genome job by default; per-chromosome jobs under `scatter_gatk = true` (see the scatter/gather row) |
| SAMTOOLS_INDEX (recal) | — (collapsed into `gatk_applybqsr`) | — | the 3.12.0 streaming form writes the index inside the ApplyBQSR rule via `samtools view --write-index` (upstream #2318); the standalone `samtools_index_recal` rule is retired and `mosdepth_recal` now edges on the stream-produced `.crai` |
| MOSDEPTH (recal) | `mosdepth_recal` (WGS) / `mosdepth_recal_wes` (WES) | mosdepth 0.3.14 (exact env pin) | ext.prefix `{meta.id}.recal`; same WGS regions vs WES per-base split and `config.mosdepth_fast_mode` gating (#2351) |
| SAMTOOLS_STATS (recal) | `samtools_stats_recal` | samtools 1.24 | ext.prefix `{meta.id}.recal.{alignment_ext}` |
| GATK4_HAPLOTYPECALLER | `gatk_haplotypecaller` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pin at this tag is 4.6.2.0 for some processes) | default `tools=haplotypecaller,vep` → `call_haplotypecaller=true`; single-sample mode (no `-ERC GVCF`), `--pcr-indel-model CONSERVATIVE`; gated off when `joint_germline = true` (upstream picks the GVCF branch); single whole-genome job by default; per-chromosome jobs under `scatter_gatk = true` (see the scatter/gather row) |
| GATK4_CNNSCOREVARIANTS | `gatk_cnnscorevariants` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pin at this tag is 4.6.2.0 for some processes) | VCF_VARIANT_FILTERING_GATK part 1; CNN 1D scoring (module default `--tensor-type 1D`); upstream keeps the `{sample}.cnn.vcf.gz` intermediate unpublished — the port stores it under `results/variant_calling/cnnscorevariants/` for DAG handoff; skipped in joint mode (upstream: no filtering of the joint VCF) |
| GATK4_FILTERVARIANTTRANCHES | `gatk_filtervarianttranches` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pin at this tag is 4.6.2.0 for some processes) | VCF_VARIANT_FILTERING_GATK part 2; ext.args `--info-key CNN_1D`, ext.prefix `{meta.id}.haplotypecaller`, known sites passed as `--resource`; empty `vqsr_snp_resources`/`vqsr_indel_resources` (+ `_tbi`) defaults keep Broad GRCh38 dbSNP + 2 known-indels sets, while non-empty override lists replace them for synthetic fixtures (GATK 4.5 takes repeated untyped `--resource` VCFs and needs at least one overlapping SNP or indel resource); produces `{sample}.haplotypecaller.filtered.vcf.gz` |
| BCFTOOLS_STATS | `bcftools_stats` | bcftools 1.23.1 | VCF_QC_BCFTOOLS_VCFTOOLS part 1; runs on the filtered VCF (prefix `{meta.id}.haplotypecaller.filtered`) |
| VCFTOOLS_TSTV_COUNT | `vcftools_tstv_count` | vcftools 0.1.17 (envs/vcftools.yaml) | VCF_QC_BCFTOOLS_VCFTOOLS part 2; runs on the filtered VCF |
| VCFTOOLS_TSTV_QUAL | `vcftools_tstv_qual` | vcftools 0.1.17 (envs/vcftools.yaml) | VCF_QC_BCFTOOLS_VCFTOOLS part 3; runs on the filtered VCF |
| VCFTOOLS_SUMMARY | `vcftools_filter_summary` | vcftools 0.1.17 (envs/vcftools.yaml) | VCF_QC_BCFTOOLS_VCFTOOLS part 4; runs on the filtered VCF |
| ENSEMBLVEP_VEP | `ensemblvep_vep` | ensembl-vep 112.0 | annotates the filtered VCF (`{sample}.haplotypecaller.filtered_VEP.ann.vcf.gz`); **gated on `vep_cache_ready`** — upstream fails hard without the cache (bundled at `/.vep` via `--vep_cache`); default `annotate_vep = true` + `vep_cache_ready = false` skips the rule; set the flag after placing a cache at `vep_dir_cache`; `--cache_version 112` (matches the env binary — VEP caches are version-locked), GRCh38 |
| PREPARE_GENOME (BWA_INDEX) | `bwa_index` | bwa 0.7.19 | `prepare_reference = true`; builds `results/reference/bwa/index.{amb,ann,bwt,pac,sa}` — fixed `index` prefix (upstream: fasta basename; irrelevant downstream, the BWA rules find the index by extension). Deviation: upstream does not publish the index unless `save_reference`; the port publishes it because oxo-flow outputs must be tracked |
| PREPARE_GENOME (BWAMEM2_INDEX) | `bwamem2_index` | bwa-mem2 2.2.1 | same gating/prefix note; `results/reference/bwamem2/index.{0123,amb,ann,bwt.2bit.64,pac}` |
| PREPARE_GENOME (GATK4_CREATESEQUENCEDICTIONARY) | `gatk_createsequencedictionary` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pin at this tag is 4.6.2.0 for some processes) | `--URI` is the fasta basename as upstream; the port passes an explicit `--OUTPUT "$SCRATCH/ref/reference.dict"` so the dictionary lands at the fixed output path (the earlier implicit-output/mv assumed GATK wrote the dict into the repo root, while GATK writes it beside the reference, so that path would fail when `prepare_reference` runs) |
| PREPARE_GENOME (SAMTOOLS_FAIDX) | `samtools_faidx` | samtools 1.24 | indexes a scratch-dir symlink of the fasta (the `{config.fasta}` path is treated as read-only; no multi-GB copy); output `results/reference/fai/reference.fasta.fai` |
| SAREK_UMI (FGBIO_FASTQTOBAM → SAMTOOLS_BAM2FQ → BWA_MEM → FGBIO_GROUPREADSBYUMI → FGBIO_CALLMOLECULARCONSENSUSREADS → BAM_CONVERT_SAMTOOLS → FASTP) | `fgbio_fastqtobam`, `samtools_bam2fq_umi`, `bwa_mem_umi`, `fgbio_groupreadsbyumi`, `fgbio_callmolecularconsensusreads`, `samtools_bam2fq_consensus`, `fastp_umi` | fgbio 3.1.2, bwa 0.7.17 (envs/bwa-samtools.yaml), samtools 1.24, fastp 1.1.0 | `umi_read_structure` set (e.g. `"3M2S+T"`); `fastp_umi` shares the fastp output paths so BWA-MEM downstream is untouched; GroupReadsByUmi histogram/metrics go to `reports/umi/`; see deviations for the BAM_CONVERT_SAMTOOLS collapse |
| BAM_VARIANT_CALLING_FREEBAYES (FREEBAYES_GERMLINE, BCFTOOLS_SORT, TABIX_VC, VCFLIB_VCF_FILTER, TABIX_FILT) | `freebayes`, `bcftools_sort_freebayes`, `tabix_freebayes`, `vcffilter_freebayes`, `tabix_freebayes_filt` | freebayes 1.3.10, bcftools 1.23.1, vcflib 1.0.14 | `call_freebayes = true`; `--min-alternate-fraction 0.1 --min-mapping-quality 1`; QUAL filter threshold from `freebayes_filter` (30, upstream `params.freebayes_filter`); all four VCFs/TBI published to `variant_calling/freebayes/{sample}/` as upstream |
| STRELKA_GERMLINE | `strelka_germline` | strelka 2.9.10 | `call_strelka = true`; ext.prefix `{meta.id}.strelka`; email-check disabled via a portable `sed -i.bak`; Strelka 2.9.10 writes `genome.S1.vcf.gz` + `variants.vcf.gz`, which upstream `STRELKA_GERMLINE` normalizes by globbing the single `genome.*.vcf.gz` to `.strelka.genome.vcf.gz` and `.strelka.variants.vcf.gz` (+ `.tbi`) |
| MANTA_GERMLINE | `manta_germline` | manta 1.6.0 | `call_manta = true`; ext.prefix `{meta.id}.manta`; only the `diploid_sv` pair is published — candidateSmallIndels/candidateSV stay in the workdir exactly as upstream |
| BCFTOOLS_MPILEUP (germline) | `bcftools_mpileup_call` | bcftools 1.23.1 | `call_mpileup = true`; args `--output-type v --multiallelic-caller`, filter `count(GT=="RR")==0`; the module's own bcftools_stats file stays unpublished (as upstream) |
| TIDDIT_SV + TABIX_BGZIP_TIDDIT_SV | `tiddit_sv`, `tabix_tiddit` | tiddit 3.9.5 | `call_tiddit = true`; `--skip_assembly` (upstream passes an empty bwa index channel for germline); `.ploidies.tab` published as upstream |
| BAM_VARIANT_CALLING_INDEXCOV (SAMTOOLS_REINDEX_BAM + GOLEFT_INDEXCOV) | `samtools_reindex_bam`, `goleft_indexcov` | samtools 1.24, goleft 0.2.4 | WGS only (`!wes && call_indexcov`); per-sample header-only reindex with `-F 3844 -q 30` + `--write-index` over `/dev/null##idx##`; cohort run `--fai --directory indexcov` (no `--extranormalize` — inputs are BAMs, matching upstream's reindex path); bed.gz+tbi published to `variant_calling/indexcov/` |
| RUNDEEPVARIANT | `deepvariant` | DeepVariant 1.10.0 (envs/deepvariant.yaml; wrapper-only bioconda package replaced by pinned GCS prebuilt binaries + models via envs/_tools/deepvariant_1_10_0) | `call_deepvariant = true`; `--model_type=WES` when `config.wes=true` else `WGS` (upstream `conf/modules/deepvariant.config:20`) and `--sample_name {sample}`; vcf + g.vcf pairs published to `variant_calling/deepvariant/{sample}/`; prebuilt binaries need GLIBC >= 2.34 (bench host glibc 2.28 fails fast with explicit message) |
| BAM_NGSCHECKMATE (BCFTOOLS_MPILEUP + NGSCHECKMATE_NCM) | `bcftools_mpileup_ngscheckmate`, `ngscheckmate_ncm` | bcftools 1.23.1, ngscheckmate 1.0.1 | `tools_ngscheckmate = true`; per-sample mpileup `--no-version --ploidy 1 -c` with `-T` SNP bed, reheader to `{sample}-{lane}`; cohort `NCM_REF=./reference.fasta ncm.py -d . -bed <bed> -O . -N ngscheckmate -V`; outputs published to `reports/ngscheckmate/` (live-verify: ncm.py's exact output filenames, see Test) |
| Joint germline (GATK4_HAPLOTYPECALLER GVCF, GATK4_GENOMICSDBIMPORT, GATK4_GENOTYPEGVCFS, BCFTOOLS_SORT, GATK4_MERGEVCFS, GATK4_VARIANTRECALIBRATOR SNP+INDEL, GATK4_APPLYVQSR SNP+INDEL) | `gatk_haplotypecaller_gvcf`, `gatk_genomicsdbimport`, `gatk_genotypegvcfs`, `bcftools_sort_joint`, `gatk_mergevcfs_joint`, `gatk_variantrecalibrator_snp`, `gatk_variantrecalibrator_indel`, `gatk_applyvqsr_snp`, `gatk_applyvqsr_indel` | gatk4 4.5.0.0 (envs/gatk4.yaml; upstream module pin at this tag is 4.6.2.0 for some processes), bcftools 1.23.1 | `joint_germline = true`; GenomicsDBImport declares the per-sample GVCFs through `expand_inputs` (`config.samples_list`) instead of globbing, keeps the reference `.fai` as a declared fixed input before the expanded GVCFs (so `prepare_reference = true` orders `samtools_faidx` before GenomicsDB with no SCI-AGG-RACE warning), clears any stale `.joint` workspace, and validates `callset.json`; VQSR resource labels from `conf/igenomes.config` GRCh38 (1000G omni2.5 SNP → `known_snps`, dbsnp; gatk+mills indels); upstream prefixes `joint_variant_calling_SNP/INDEL` (VQSR intermediates unpublished upstream — the port keeps them under `results/` for DAG handoff); final `joint_germline_recalibrated.vcf.gz`; one whole-genome interval from the fasta `.fai` by default, per-chromosome under `scatter_gatk = true` (see the scatter/gather row) |
| Joint VCF QC + VEP | `bcftools_stats_joint`, `vcftools_tstv_count_joint`, `vcftools_tstv_qual_joint`, `vcftools_filter_summary_joint`, `ensemblvep_vep_joint` | bcftools 1.23.1, vcftools 0.1.17, ensembl-vep 112.0 | upstream runs VCF_QC + VEP on the joint VCF (`vcf_all`); the per-sample QC/VEP rules are gated off in joint mode and these cohort rules take over (prefix `joint_germline_recalibrated`) |
| MULTIQC | `multiqc` | multiqc 1.35 | fan-in over all report producers (depends_on covers the gated branches — skipped rules auto-satisfy); resolves `assets/multiqc_config.yml` to an absolute path before `cd` (so non-default `config.out_dir` works), clears stale report outputs before running, validates `multiqc_report.html`, and links the shipped logo via `--cl-config "custom_logo: …"`, mirroring the nf-core multiqc module's logo argument |
| PREPARE_INTERVALS (BUILD_INTERVALS, CREATE_INTERVALS_BED, TABIX_BGZIPTABIX) + per-interval scatter/gather of BQSR / ApplyBQSR / HaplotypeCaller / joint GenotypeGVCFs (GATK4_GATHERBQSRREPORTS, CRAM/BAM_MERGE_INDEX_SAMTOOLS, GATK4_MERGEVCFS) | `create_intervals_bed`, `tabix_interval`, `gatk_baserecalibrator_scatter`, `gatk_gatherbqsrreports`, `gatk_applybqsr_scatter`, `merge_index_samtools`, `gatk_haplotypecaller_scatter`, `gatk_mergevcfs_scatter`, `gatk_haplotypecaller_gvcf_scatter`, `gatk_genomicsdbimport_scatter`, `gatk_genotypegvcfs_scatter`, `bcftools_sort_joint_scatter`, `gatk_mergevcfs_joint_scatter` | gawk 5.3.0, samtools 1.24, gatk4 4.5.0.0 | `scatter_gatk = true` (default off). Deviation: the engine's scatter fan-out takes a **static** value list, so intervals are one per chromosome (`config.chromosomes` — keep it in sync with the fasta `.fai`) instead of upstream's duration-binned windows (`nucleotides_per_second`); every downstream gather is exact and writes the same paths as the single-job branch, so results are identical — the branch adds per-contig parallelism, it does not change outputs. The non-joint scatter branch restores and schedules `gatk_haplotypecaller_scatter` + `gatk_mergevcfs_scatter` (25 chromosomes x samples; dry-run asserts the full 50-producer chain plus cnnscore/filtertranches/QC and zero `unreachable` rules); the CRAM merge uses `-O cram,version=3.0 --reference "$REF"` (no invalid `-C` flag; BAM mode uses `-O bam`). Pre-staging live verification on tx-ubuntu 2026-08-27 (`scatter_gatk=true`, 13 rules + gathers, 0 failed; surfaced + fixed the CRAM 3.0 merge issue — see Test); those shells were then refactored to per-rule scratch outputs in this PR and have validate/dry-run/`bash -n` coverage only, not a fresh live run |
| fastp split parts (multi-part BWA_MEM + BAM_MERGE_INDEX_SAMTOOLS) | `fastp_split`, `bwa_mem_split`, `bwa_mem2_split`, `bam_merge_index_samtools` | fastp 1.1.0, bwa 0.7.17 / bwa-mem2 2.2.1, samtools 1.24 | `split_parts = true` (default on since the data-loss fix; the off state
  pins `mapped_bam = "0001"` and aligns part 0001 only) — fastp's `--split_by_lines` parts are enumerated at runtime via the engine's `output_pattern` primitive (data-dependent part count, exactly like upstream's channel scan) and the per-part BWA_MEM/BWA_MEM2 + BAM_MERGE_INDEX_SAMTOOLS fan-out is reproduced: every part is aligned (`{sample}.NNNN.bam`, upstream prefix `{meta.id}.{token}`) and merged + indexed into `{sample}.sorted.bam` (upstream MERGE_BAM prefix `{meta.id}.sorted`) before MarkDuplicates — no input cap. Requires `mapped_bam = "sorted"`; not supported with `umi_read_structure`. See the deviation note below for the merge gating design. Requires the engine's output_pattern primitive (Traitome/oxo-flow#235) — available on the oxo-flow 0.17 line (metadata engine floor is 0.17.0) |
| Mutect2 (paired + tumor-only, FilterMutectCalls, optional GetPileupSummaries → CalculateContamination) | `call_mutect2` (+ `contamination_estimation`) | off | pair-fanned via `config/somatic_pairs.tsv` (`pair_id, experiment=tumor, control=normal`; empty control = tumor-only). Deviation: Mutect2's optional `--germline-resource` / `--panel-of-normals` inputs are not wired; `contamination_estimation` instead uses `contamination_resource`/`contamination_resource_tbi` (gnomAD sites) for GetPileupSummaries, which now passes the required `--variant` and `--intervals` (upstream falls back to the variant VCF when no intervals file is supplied) and writes all intermediate pileups/contamination/segmentation tables under `{config.out_dir}/intermediates/...`. Adopted from 3.11/3.12: `FilterMutectCalls --stats` receives the caller stats file (upstream #2358, the rules stage `*.mutect2.stats` as an input); the paired vs tumor-only rule split carries the `meta.normal_id`-conditional normal-sample argument (upstream `conf/modules/mutect2.config:22`); `config.force_call_alleles` adds `--alleles` via the complementary when-gated co-writers `gatk_mutect2_{paired,tumor_only}_alleles` (upstream #2365; `--force_call_alleles_tbi` auto-generated in-task); all Mutect2 rules (paired and tumor-only, including the `_alleles` co-writers) declare and publish the upstream `--f1r2-tar-gz` artifact (`{pair}.mutect2.f1r2.tar.gz` / `{experiment}.mutect2.f1r2.tar.gz`; no phantom `.baf.tsv` output, no `|| true` masking); `gatk_learnreadorientationmodel_paired` and `gatk_learnreadorientationmodel_tumor_only` consume it (upstream 3.12.0 runs `LearnReadOrientationModel` unconditionally on every Mutect2 call, tumor-only included), and both `gatk_filtermutectcalls_paired` and `gatk_filtermutectcalls_tumor_only` pass `--orientation-bias-artifact-priors` plus the contamination/segmentation tables when contamination estimation ran; `gatk_getpileupsummaries_tumor_only` and `gatk_calculatecontamination_tumor_only` implement the upstream `contamination_resource_provided` tumor-only branch (no matched normal); filtering stats are published as `<filtered.vcf.gz>.filteringStats.tsv` (the actual GATK suffix) |
| Strelka2 somatic | `call_strelka_somatic` | off | paired only (upstream `configureStrelkaSomaticWorkflow.py` requires a normal BAM — tumor-only pairs skip it); Strelka 2.9.10 lowercase `somatic.snvs/indels.vcf.gz` outputs are normalized to `{pair}.strelka.somatic_snvs/.somatic_indels.vcf.gz` (+ `.tbi`) as upstream |
| Manta somatic SV | `call_manta_somatic` | off | paired only (tumor-only SV runs the per-sample germline `manta_germline`); publishes somaticSV.vcf.gz |
| TIDDIT somatic SV + SVDB merge | `call_tiddit` (paired via `config/somatic_pairs.tsv`) | off | the port's `call_tiddit` was the germline single-sample flag; the same flag now also drives the paired rules `tiddit_sv_somatic` + `svdb_merge_tiddit` (upstream `BAM_VARIANT_CALLING_SOMATIC_TIDDIT`: TIDDIT per pair member with pair-prefixed `{pair}.tiddit.normal`/`{pair}.tiddit.tumor` outputs, no `--skip_assembly` since these legs receive a bwa index — then `SVDB_MERGE` with args2 `--output-type z --write-index=tbi`, consumed by `svdb_merge_tiddit` via the same pair-prefixed paths) |
| MuSE somatic SNV | `call_muse` (`muse_call`, `muse_sump`) | muse 2.1.2, htslib 1.22.1 | pair-fanned via `config/somatic_pairs.tsv` (paired only, like upstream `BAM_VARIANT_CALLING_SOMATIC_MUSE`). `muse_call` runs `MuSE call` on the pair (tumor BAM then normal BAM, per the upstream module) emitting `<pair>.MuSE.txt`; `muse_sump` runs `MuSE sump` against dbsnp after checking the SOURCE index mtime (a `.tbi` older than its VCF fails closed with a reindex message instead of being touched fresh; copied mtimes are preserved with `touch -r` so copy order cannot fake staleness), then bgzip + tabix → `<pair>.muse.vcf.gz` + `.tbi`. Both select `-E` for `wes = true` and `-G` for `wes = false` via an explicit shell assignment (upstream ext.args `params.wes ? '-E' : '-G'`; the previous `$(... echo -E || echo -G)` expanded to an empty argument for WES), run under `set -euo pipefail`, validate non-empty tool outputs, and clear stale outputs before calling the tool. MuSE.txt is published upstream but MultiQC has no muse module, so nothing feeds multiqc |
| MSIsensor-pro MSI | `call_msisensorpro` (`msisensorpro_scan`, `msisensorpro_msi`) | msisensor-pro 1.3.0 | pair-fanned via `config/somatic_pairs.tsv` (paired only, like upstream `MSISENSORPRO_MSISOMATIC`). `msisensorpro_scan` builds the msi-scan list from the reference once per run (`msisensor-pro scan`; when the user supplies one via `msisensorpro_scan_ready` the co-writer `msis_scan_stage` stages `config.msisensorpro_scan` onto the same canonical path — complementary when-gates) — upstream builds it in `prepare_genome` and only saves it with `save_reference`/`build_only_index`); `msisensorpro_msi` runs `msisensor-pro msi` per pair (`-d` the scan list, `-n` normal, `-t` tumor, `-g` fasta, `-b` threads; the port passes the pair BAMs directly — upstream combines the intervals channel but intervals are optional upstream too) → `<pair>`, `<pair>_dis`, `<pair>_all`, `<pair>_unstable` reports published to `variant_calling/msisensorpro/<pair>/` (upstream 3.12.0 #2370: the 3.10.0 `_germline`/`_somatic` pair is retired, `_all`/`_unstable` published per nf-core/modules#13613; the reference scan list publishes under `reference/msisensorpro/` per the same PR's doc correction). All three rules run under `set -euo pipefail`, clear stale declared outputs before the tool, validate non-empty outputs, and no longer leave the undeclared `_unstable.done` marker. MultiQC has no msisensorpro module (sompy is a different tool), so nothing feeds multiqc |
| CNVkit somatic CNV | `call_cnvkit` (`cnvkit_batch`, `cnvkit_genemetrics`, `cnvkit_export`) | cnvkit 0.9.12, htslib 1.21, samtools 1.21 | pair-fanned via `config/somatic_pairs.tsv` (paired only, like upstream `BAM_VARIANT_CALLING_CNVKIT` whose pair-shaped cram channel passes tumor then normal). `cnvkit_batch` converts both CRAMs to BAM with `samtools view` first; because `cnvkit.py batch tumor.bam --normal normal.bam ...` emits `tumor.*` and reference-prefixed BEDs, the rule renames the tumor outputs to `{pair}.*`, discovers the unique `*.target.bed`/`*.antitarget.bed` pair explicitly, and validates the declared outputs before moving (the upstream module does exactly this when inputs are CRAM — cnvkit runs natively on CRAM but is prohibitively slow; indexes are unused, the module re-indexes internally). Method/target contract verified against cnvkit 0.9.12 source: WGS (`wes=false`) runs `--method wgs --diagram --scatter` without `--targets`, expects a non-empty target BED and a 0-byte antitarget BED (which the rule accepts and publishes), while WES (`wes=true`) runs `--method hybrid` and requires a non-empty `config.cnvkit_targets` BED passed via `--targets` (the upstream `intervals_bed_combined` equivalent), failing fast before the tool when unset or empty; both branches use explicit shell `if/else` assignments (no ternary command substitution) → target/antitarget beds, coverages, `.cnr`, `.cns`, `.call.cns`, diagrams/scatter plots published to `variant_calling/cnvkit/<pair>/`; `cnvkit_genemetrics` runs `cnvkit.py genemetrics` with `--segments` the call.cns (upstream prefix `{cnr.baseName}.genemetrics`); `cnvkit_export` runs `cnvkit.py export vcf` (upstream prefix `{meta.id}.cnvcall`). Not ported: `generate_pon` / user-supplied reference cnn (the port always builds `my_reference.cnn` from the pair), and the SNV-VCF B-allele feed into `CNVKIT_CALL -v` (upstream deliberately passes an empty VCF today). No MultiQC module in sarek's config, so nothing feeds multiqc |
| LoFreq SNV/indel | `call_lofreq` (`lofreq_call` + the `bcftools_stats_lofreq`, `vcftools_tstv_count_lofreq`, `vcftools_tstv_qual_lofreq`, `vcftools_filter_summary_lofreq`, `ensemblvep_vep_lofreq`, `snpeff_snpeff_lofreq` family) | lofreq 2.1.5, htslib 1.21, samtools 1.21 | cohort fan-out over every sample (upstream 3.12.0 wires lofreq **only on the tumor-only path**: `LOFREQ_CALLPARALLEL` per samplesheet entry with `ext.args "--call-indels"` and prefix `${meta.id}.lofreq` — there is no paired lofreq leg, and pair members get the same call via the germline path). `lofreq_call` converts CRAM to BAM with `samtools view` first (lofreq cannot read CRAM natively), runs `lofreq call-parallel --pp-threads N --call-indels -f ref -o {sample}.lofreq.vcf.gz`, then tabix → `variant_calling/lofreq/{sample}/`. Interval scatter/MergeVcfs is not ported (the port runs without interval scatter, like the germline chain). QC/VEP/snpEff legs mirror the other small-variant callers; lofreq is in upstream's `small_variantcallers` eligibility list |
| Varlociraptor statistical calling | `call_varlociraptor` (`varlociraptor_call_germline`, `varlociraptor_call_tumor_only`) | varlociraptor 8.12.0, htslib 1.21, samtools 1.21, bcftools 1.23.1 | cohort fan-out for the germline leg and empty-control pair fan-out for the tumor-only leg, matching upstream POST_VARIANTCALLING (3.12.0 wires varlociraptor via `VCF_VARLOCIRAPTOR_GERMLINE` on the published caller VCFs — per sample: `estimate alignment-properties`, `preprocess variants` (with `--atomic-candidate-variants` on both non-freebayes candidate legs — upstream `conf/modules/varlociraptor.config:48,175,191`), `call variants --output P.bcf generic --scenario S --obs alias=<candidate>`, `filter-calls control-fdr` (local-smart), final bcftools sort). The germline leg uses the haplotypecaller VCF as the candidate (`--obs normal=<candidate>`, events `germline`); the tumor-only leg is pair-fanned over empty-control rows in `config/somatic_pairs.tsv` and gated on `call_mutect2` as well (its mutect2 tumor-only candidate VCF is produced only when `call_mutect2=true`; a missing or empty candidate fails closed in the rule shell), with the candidate-caller infix (`test.mutect2.*`) keeping the two legs' outputs distinct. Scenarios ship as pre-rendered yaml: the upstream yte templates render `sex_string=female` for the port's fixed sex = "XX" and contamination fraction 0.0. Upstream runs no bcftools/vcftools QC on varlociraptor outputs (they feed annotation only), so no QC family is ported. The somatic tumor/normal pair leg (joint obs + CONCAT_SOMATIC_STRELKA) is not ported yet |
| ASCAT somatic CNV | `call_ascat` (`ascat_somatic`) | ascat 3.2.0, cancerit-allelecount 4.3.0 | pair-fanned via `config/somatic_pairs.tsv` (paired only, like upstream `BAM_VARIANT_CALLING_SOMATIC_ASCAT`). The upstream R heredoc ships as `assets/ascat_run.R` (oxo-flow substitutes `{token}` patterns inside shell strings, so the R code is parameterized via `commandArgs` — same pattern as the varlociraptor scenario yamls): allele/loci prefix resolution (dir case `path/<basename>_chr`, file case strips `_chr<N>.txt` + `Sys.glob` guards), `ascat.prepareHTS` with alleleCounter (`-r "{config.fasta}"` passed as the literal R value `additional_allelecounter_flags = '-r "fasta"'`, min_base_qual 20, min_map_qual 35, minCounts 10, seed 42, gender from `config.sex` passed as the literal value (`XX`/`XY`; `NULL` when unset), `chrom_names` derived from `config.sex` exactly as upstream `conf/modules/ascat.config` (XX → `c(1:22, 'X')`, XY → `c(1:22, 'X', 'Y')`) and passed to `prepareHTS`, and `genomeVersion` from `config.ascat_genome`, default `hg38`, mirroring upstream `params.ascat_genome`), `loadData`/`plotRawData`/`aspcf`/`plotSegmentedData` (aspcf `penalty` from `config.ascat_penalty`, default 70 — upstream 3.11.0 #2328), then the upstream 4-way `runAscat` branch (rho/psi from the optional `ascat_purity`/`ascat_ploidy`, empty = estimate), QC metrics. Outputs `{pair}.segments.txt/.cnvs.txt (cols 2:6)/.purityploidy.txt (tryCatch fallback 0,0)/.metrics.txt` published to `variant_calling/ascat/<pair>/`. CRAMs go straight to alleleCounter (htslib reads CRAM; upstream does not convert either). Allele/loci fixtures for the test genome ship in `test/fixtures/`; the rule runs `Rscript` from the scratch `res/` cwd with a relative pair prefix and absolute input paths (ASCAT 3.2.0 builds plot names with `file.path(".", ...)`, so an absolute prefix would produce `.//tmp/...` and fail), then moves the declared tables to results while plots/intermediates stay in scratch. The rule runs under `set -euo pipefail`, clears stale declared outputs before calling Rscript, validates all four non-empty outputs, and passes sex/chrom_names/purity/ploidy/penalty/genomeVersion without relying on `echo -E` command substitutions |
| Control-FREEC somatic CNV | `call_controlfreec` (`controlfreec_mpileup`, `controlfreec_freec`, `controlfreec_assesssignificance`, `controlfreec2bed`) | control-freec 11.6b, samtools 1.24 | pair-fanned via `config/somatic_pairs.tsv` (paired only, like upstream `BAM_VARIANT_CALLING_SOMATIC_CONTROLFREEC`). `controlfreec_mpileup` = SAMTOOLS_MPILEUP per pair member (`--fasta-ref` + bgzip; upstream MPILEUP_NORMAL/MPILEUP_TUMOR). `controlfreec_freec` regenerates the upstream config.txt verbatim: `[general]` (bedgraphoutput, breakPointThreshold/Type 1.2/4 WES vs 0.8/2 WGS, coefficientOfVariation=`cf_coeff`, contamination/contaminationAdjustment from `cf_contamination`/`cf_contamination_adjustment`, forceGCcontentNormalization, minimalSubclonePresence 30/20, noisyData, maxThreads, ploidy=`cf_ploidy`, printNA, readCountThreshold 50/10, sex=`config.sex`, window=`cf_window`), `[control]`/`[sample]` mpileup sections (pileup/FR), `[BAF]` (minimalCoveragePerPosition/minimalQualityPerPosition from `cf_mincov`/`cf_minqual`); unset options echo blank lines — FREEC ignores them, matching upstream where chrFiles/mappability/makePileup are empty on the default WGS path. FREEC renames (`*_info.txt` → `{pair}.info.txt` etc.) use a scoped `find` + `while read` loop inside the per-instance scratch dir (no `{}` brace collision and no repo-root scan). `controlfreec_assesssignificance` runs `cat $(which assess_significance.R) | R --slave --args {cnvs} {ratio}` (the packaged script writes `{cnvs}.p.value.txt` beside the absolute CNVs input, which the rule moves to `{pair}.p.value.txt`); `controlfreec2bed` runs `freec2bed.pl -f {ratio} {cf_ploidy}` → `{pair}.bed`. All four Control-FREEC rules run under `set -euo pipefail`, clear stale declared outputs before calling tools, validate non-empty intermediate and declared outputs (mpileup, bgzip, renamed FREEC tables, p.value, BED), and stage `freec2bed.pl` output in scratch before moving it. FREEC2CIRCOS + MAKEGRAPH2 deliberately not ported (circos plots, heavy deps, no downstream consumer in the port) |
| MSIsensor2 MSI | `call_msisensor2` (`msisensor2_msi`) | msisensor2 0.1 | tumor-only fan-out (`wildcard.control == ''` rows, like upstream MSISENSOR2_MSI wired only on `bam_variant_calling_tumor_only_all`): untars `{config.msisensor2_models}` (models must be a tarball unpacking to a `models/` dir — upstream UNTAR_MSISENSOR2_MODELS), runs `msisensor2 msi -b {threads} $([ "{config.wes}" = "true" ] && echo -c 20 || echo -c 15) -M models -t tumor.cram -o {sample}` → `{sample}.msi/_dis/_somatic` published to `variant_calling/msisensor2/{sample}/`. A `models_hg19_17sites.tar.gz` test fixture ships in `test/fixtures/` |
| Annotation beyond VEP: snpEff | `annotate_snpeff` (`snpeff_snpeff{,_freebayes,_strelka,_mpileup,_deepvariant,_manta,_tiddit,_joint,_freebayes_somatic}`) | snpeff 5.4.0c | one rule per caller VCF, mirroring the VEP fan-out (upstream `VCF_ANNOTATE_SNPEFF` on `vcf_all`): `<stem>_snpeff.ann.vcf.gz` + `.tbi` + `-csvStats` CSV under `reports/SnpEff/<caller>/` for MultiQC; gated on `annotate_snpeff` + `snpeff_data_ready` (data dir is user data — upstream bundles it in the container), shells fail fast when `snpeff_db` is unset. SnpSift annmem/vardb, merge, and bcftools annotate `bcfann` remain — not ported |
| FreeBayes/mpileup somatic and tumor-only modes | `freebayes_somatic` (+ `bcftools_sort_freebayes_somatic`, `tabix_freebayes_somatic`, `vcffilter_freebayes_somatic`, `tabix_freebayes_somatic_filt`), `freebayes_somatic_tumor_only`, `bcftools_mpileup_call_somatic`, `bcftools_mpileup_call_somatic_tumor_only` | freebayes 1.3.10, vcflib 1.0.14, bcftools 1.23.1 | pair-fanned via `config/somatic_pairs.tsv` (empty control = tumor-only). Paired FreeBayes is the upstream joint two-BAM call (`--min-alternate-fraction 0.1 --min-mapping-quality 1`, normal first, tumor second) followed by the nf-core BCFTOOLS_SORT → TABIX → VCFLIB_VCFFILTER (`QUAL > {config.freebayes_filter}`) → TABIX chain; the paired mpileup leg publishes no VCF upstream (feeds Control-FREEC text only — the port wires it shape-faithfully for the future controlfreec leg), while the tumor-only path publishes both freebayes and mpileup VCFs into `vcf_all`. Per-caller QC/VEP legs for the paired filtered VCF ride the same fan-out (see the VCF_QC row); VEP legs additionally require `vep_cache_ready` |
| gatk4spark / bbsplit / SPRING / untar | — not ported | — | upstream Spark BQSR/ApplyBQSR/MarkDuplicates (`modules/nf-core/gatk4spark` + `*_spark` subworkflows), `bbsplit` contaminant split (`fastq_preprocess_gatk`), SPRING compressed FASTQ input (`samplesheet_to_channel` spring_1/spring_2 + `nf-core/spring`), and untar-based reference download in `prepare_genome` (UNTAR_BBSPLIT_INDEX / UNTAR_CHR_DIR / UNTAR_MSISENSOR2_MODELS); the port runs non-Spark GATK4, accepts raw FASTQ.gz, and requires user-provided reference files (the `assets/multiqc_config.yml` bbmap entry is an inert MultiQC glob leftover; the snpeff entry is now live — snpEff CSV stats auto-parse once `annotate_snpeff` runs) |
| Sentieon / Parabricks / DRAGMAP | — not ported | — | commercial accelerators (licensed binaries); out of scope |
| Upstream 3.11/3.12 additions declined (not ported) | — | — | `--tools deepsomatic` / `parabricks_*` GPU callers (`modules/nf-core/deepsomatic`, `modules/nf-core/parabricks/{applybqsr,deepsomatic,deepvariant,fq2bam,haplotypecaller,mutectcaller}` @ 3.12.0 ship **no `environment.yml`** — containers-only GPU stacks, outside this conda-first port; the licensed ones ride the commercial row above); `--joint_mutect2` patient-level joint calling (#2349/#2358 — it rides the somatic interval scatter the port does not run); `samtools fixmate` before fgbio UMI consensus on the `bwa-mem2` path (#2333 — the port's UMI branch is bwa-mem-only, there is no bwa-mem2 UMI leg to patch); `bedtools sort` of `--intervals` before splitting (#2352 — the port's intervals are the static per-chromosome `config.chromosomes` list, there is no split BED to sort; bedtools accordingly stays out of the tools census); the `MUTECT2_PAIRED`→`MUTECT2` process-label merge (#2349 — pure Nextflow `withName` relabeling, the port has no process labels to retarget) |
| VCF_QC + ENSEMBLVEP_VEP fan-out over the optional callers | `bcftools_stats_{freebayes,strelka,mpileup,deepvariant,manta,tiddit,lofreq}`, `vcftools_tstv_count_{...}`, `vcftools_tstv_qual_{...}`, `vcftools_filter_summary_{...}`, `ensemblvep_vep_{...}` (+ the paired `_somatic` variants for freebayes) | bcftools 1.23.1, vcftools 0.1.17, ensembl-vep 112.0 | upstream runs VCF_QC + VEP on every caller VCF (`vcf_all`); the port now mirrors that: when `call_freebayes`/`call_strelka`/`call_mpileup`/`call_deepvariant`/`call_manta`/`call_tiddit`/`call_lofreq` enables a caller, its VCF is QC'd (`reports/bcftools/<caller>/`, `reports/vcftools/<caller>/`) and annotated (`annotation/<caller>/`) with the same prefix conventions as the haplotypecaller rules; the somatic FreeBayes pair leg gets its own `_somatic` QC/VEP family over the paired filtered VCF (`reports/*/freebayessomatic/`, `annotation/freebayessomatic/`); tiddit's uncompressed `.vcf` uses `--vcf` instead of `--gzvcf` (as upstream). All rules are gated on their caller's flag (+ `skip_bcftools`/`skip_vcftools`/`annotate_vep`/`vep_cache_ready`) and feed the multiqc `depends_on`. Verified coverage: the per-caller VCF_QC legs and VEP annotation were exercised in the bioinfo-wsx 2026-09-09 two-sample WES run described under Test (QC + ensembl-vep 115.2 with a v111 cache); the current pinned ensembl-vep 112.0 / cache-v112 combination and the fleet default-path live run do not cover VEP (`vep_cache_ready = false`) |

Deviations (all documented, nothing silently dropped):

- **One conda environment track.** Every computational rule declares exactly one conda environment (`envs/*.yaml`); the pre-existing system staging rule `msis_scan_stage` has no environment block. Upstream container image tags are kept only as provenance comments and in the fidelity table. Pins that deliberately differ from the upstream module/image pins are documented in the cells (bwa 0.7.17 vs upstream 0.7.19; gatk4 4.5.0.0 vs the 4.6.2.0 pins upstream uses for some processes; mosdepth exact 0.3.14 + htslib 1.23.1 after bioconda pruned 0.3.9; GATK4 env keeps python 3.6.15 + samtools/htslib 1.14 for the openssl-1.1/ncurses ABI; DeepVariant uses the Python-3.10-compatible pip build `pyh8b19718_2`; FreeBayes/vcflib use the co-solvable htslib 1.21 line required by `freebayes=1.3.10=hbefcdb2_0` and `vcflib=1.0.14=h34261f4_0`; VEP uses htslib 1.21 build `h5efdd21_0`, the build co-solvable with its perl-5.32 closure (`h566b1c6_1` needs libzlib >=1.3.1 and libcurl >=8.11.1, conflicting with `perl-bio-samtools` and libcurl 8.8.0 in that closure); full env pins are audited by `test/env_pin_check.py` against the committed metadata snapshot `test/env_metadata.json`, including inter-package dependency and range-compatibility checks plus solved-closure transitive validation for the recorded VEP closure (direct-pin checks use the unpatched Anaconda API metadata; closure checks use solver-visible repodata metadata, which includes upstream repodata patches such as widened libzlib/libdeflate bounds).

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
  `split_parts = false` pins `mapped_bam = "0001"` and aligns part 0001 only,
  which small/medium inputs that fit a single part may use to skip the merge
  machinery. UMI consensus mode (`umi_read_structure`) is not supported with
  `split_parts` — the two gates are mutually exclusive.
- **scatter/gather is opt-in and uses per-chromosome intervals**: the
  upstream per-interval fan-out (duration-binned windows) becomes
  `scatter_gatk = true` in the port — one interval per chromosome (the
  engine's scatter needs a static value list, so `config.chromosomes`
  replaces upstream's `nucleotides_per_second` binning; both split a
  whole-genome interval set, but per-chromosome granularity is coarser).
  Off by default: BQSR, ApplyBQSR, HaplotypeCaller (and joint
  GenotypeGVCFs) run as single whole-genome jobs (one interval from the
  fasta `.fai` for the joint path). Every gather (GatherBQSRReports,
  samtools merge+index, MergeVcfs) writes the same output paths in both
  branches, so the branches are exchangeable without touching downstream
  rules.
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
  `{sample}-{lane}` prefix. Read-group IDs are `{sample}.{lane}` as upstream.
- **BWA-MEM alignment args**: upstream `aligner.config` appends `-B 3` for
  tumor samples (`meta.status == 1`, longer insert-size penalty for
  tumor/normal pairs); the port's `bwa_mem` rules always run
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

Runs the tracked-workflow container guard + DeepVariant helper-bundle hash
check, `oxo-flow validate`, `oxo-flow lint` and `dry-run` smoke/branch checks
(`test/g1_dryrun_checks.sh` covers WES mosdepth, joint GenomicsDB GVCF expansion
(whole-genome and scatter interval edges) and reference-FAI ordering, the
restored non-joint HaplotypeCaller scatter chain with zero unreachable rules,
DeepVariant WES/WGS, Mutect2 paired +
tumor-only orientation/contamination wiring, scatter CRAM/BAM merge mode and
CNVkit WGS/WES method selection), the offline env-pin audit with metadata
dependency compatibility and solved-closure transitive checks
(`test/env_pin_check.py` + `test/env_metadata.json`: direct-pin Anaconda API
metadata, solver-visible repodata metadata, and the VEP linux-64 solved
closure witness), the G1 static contract checks (`test/audit_g1_contract_check.py`, Python 3.6+
raw parser), the executed G1 shell-branch suite (`test/audit_g1_branch_test.sh`
with deterministic stubs for mosdepth, fastp, samtools, TIDDIT/SVDB, Strelka,
CNVkit, GATK, GenomicsDBImport, DeepVariant and MultiQC), the executed G1
old-logic mutation suite (`test/audit_g1_mutation_test.sh`: 10 executed
mutation scenarios covering old non-strict fake-green publishing, invalid
samtools `merge -C`, CNVkit WGS empty-antitarget and WES hybrid-without-targets
old logic, tumor-only Mutect2 f1r2/orientation-prior omission, old
FilterMutectCalls stats suffix, GetPileupSummaries missing `--intervals`,
deleted scatter-rule unreachability, and 6 historical env-pin conflicts
including the unsatisfiable VEP htslib build and a corrupted closure-metadata
witness), plus
offline staging regression checks (`test/staging_test.sh`: static assertions
for fastqc `--outdir`/scratch staging and no repo-root `mv` source, and mock
fastqc/fastp/ASCAT/assess_significance smoke runs proving outputs land in the
declared results dirs and the scratch tree is cleaned) and FilterVariantTranches
fixture-resource checks (`test/vqsr_check.py`: override config defaults/wiring,
committed fixture VCF/index validity, strict mode and unmasked moves); CI runs
the same script on every push. The script backs up `config/somatic_pairs.tsv`
and restores it from that backup (it no longer uses `git checkout`, so user
edits survive and the script works outside a git worktree).

DeepVariant environment smoke test (csu-bioinfo bench host, Rocky Linux 8,
glibc 2.28, 2026-12-18): the env builds from the pinned GCS artifacts with
Python 3.10.14 / TensorFlow 2.16.1 / Keras 3.5.0 / JAX 0.4.30, and the three
small models load; `run_deepvariant --help` and `runtime_by_region_vis
--help` render usage, while the four native-bearing entrypoints exit with the
explicit GLIBC >= 2.34 message (`objdump -p` on `_message.so` requires
`GLIBC_2.34`/`2.33`/`2.32`). This is a documented host-runtime boundary, not
a silent pass; the opt-in `call_deepvariant` branch has not been live-run on
this host.

Live-test coverage boundary (fleet bench, 2026-12-15/16):

- The default-path live run on `csu-bioinfo-login01` (oxo-flow 0.35.1)
  succeeded on all 35 scheduled rules against a staged Broad GRCh38 reference
  passed through host profile overrides for `fasta`, `fasta_fai`, `dict`,
  `bwa_index_dir`, `dbsnp`, `dbsnp_tbi`, `known_indels` and
  `known_indels_tbi` before the strict per-rule mv staging. On `1e4fa1e`
  (run `2026-12-15T18-35-03-550`, 2026-12-16 02:35) strict mode exposed
  `gatk_filtervarianttranches_cohort_test`/`_test2` exit 2: the synthetic
  chr21 calls (21 SNPs, 0 indels) do not overlap Broad dbSNP/Mills/known-indels,
  so GATK reports "Neither SNP nor indel resource contains variants
  overlapping input"; the previous non-strict shell had masked GATK's exit 2
  because its trailing `mv` returned 0. The new `vqsr_snp_resources` /
  `vqsr_indel_resources` (+ `_tbi`) overrides let fixture runs use
  `test/fixtures/filtervarianttranches_fixture_resources.vcf.gz` (+ `.tbi`).
  A host real-GATK 4.5.0 probe executing the rendered rule shell with those
  overrides exited 0 for both `test` and `test2` and produced valid filtered
  VCF/tbi (2 SNPs filtered, 19 PASS each); the default empty-override
  dry-run still renders the same Broad dbSNP + known-indels `--resource`
  arguments as before. The full workflow live re-run is pending the host
  profile adding the fixture args below.
- That host profile runs the single-part path (`split_parts = false`,
  `mapped_bam = "0001"`) and leaves the VEP cache unstaged
  (`vep_cache_ready = false`), so the default `split_parts = true`
  runtime-discovered fan-out and VEP annotation are not exercised by that
  live run.
- The notes below describe a separate early bioinfo-wsx test run; they are
  not the fleet bench default-path evidence.

Live-verification status of the two newest gated branches:

- `scatter_gatk = true` (per-chromosome BQSR/ApplyBQSR/Haplotypecaller/joint
  GenotypeGVCFs + the GatherBQSRReports / samtools merge+index / MergeVcfs
  gathers) — **pre-staging live-verified on tx-ubuntu 2026-08-27** (0 failed;
  before the per-rule scratch-output refactor in this PR — the current shells
  have validate/dry-run/`bash -n` coverage only, not a fresh live run). The run
  surfaced a real bug, fixed in #4: `merge_index_samtools` wrote CRAM 3.1
  (samtools 1.24 default) which the gatk4 4.5.0.0 reader rejects
  (`CRAM version 3.1 is not supported`); the merge now pins
  `-O cram,version=3.0` like the markduplicates rule, and the CRAM invocation
  uses valid samtools `merge` options only (no `-C`). The restored non-joint
  scatter producer/merge rules and full-chain plan are covered by executed
  dry-run/old-logic mutation tests, not by a fresh live run.
- the per-caller VCF_QC + VEP fan-out — exercised on bioinfo-wsx
  2026-09-09 against a two-sample WES slice with `ensembl-vep 115.2` and a
  26 GB GRCh38 v111 cache (`--fork 6`; the env now pins ensembl-vep 112.0 /
  cache v112, which has not been re-run live, and the fleet bench profile
  leaves VEP off). FreeBayes annotation passed
  end-to-end (20 records, full CSQ, summary.html, tabix indexes); a manual
  VEP run on the unfiltered Haplotypecaller VCF annotated all 22 records,
  proving the germline annotation path itself. Two data/engine findings
  surfaced (both documented in [#8]): FilterVariantTranches on novel WES
  variants with zero exact-start resource overlap throws a GATK UserException
  — the same "0 SNPs in region" limitation nf-core sarek documents; strict mv
  staging (#29/#30) now surfaces that exit 2 instead of masking it behind a
  trailing `mv`, and synthetic fixture runs use the dedicated `vqsr_*`
  resource overrides (real data still needs dbSNP/known-indels resources with
  overlapping variants); and the bare-basename `tabix` reads in the four
  freebayes `tabix_*` rules failed at the workdir-root cwd (`tbx_index_build3
  failed`), fixed by indexing via `{input[0]}`.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. Upstream attribution in
[NOTICE.md](NOTICE.md); the upstream MIT license is included verbatim at
[LICENSE.upstream](LICENSE.upstream).

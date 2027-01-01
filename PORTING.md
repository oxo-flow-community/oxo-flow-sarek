# Porting notes — oxo-flow-sarek

Detailed provenance for the oxo-flow port of
[`nf-core/sarek`](https://github.com/nf-core/sarek) `3.12.0`
(commit `786a11bb4f989751d1c4bb87908ffc6096635ff3`). See `README.md` for
installation, usage, configuration, outputs, testing and known limitations.

## DeepVariant environment (`envs/deepvariant.yaml`)

The opt-in `call_deepvariant` branch uses prebuilt DeepVariant 1.10.0 release
binaries and seven savedmodels fetched at environment-build time from
Google's public GCS bucket, pinned by GCS generation and md5 through the
helper bundle `envs/_tools/deepvariant_1_10_0`. The environment also pins
Python 3.10.14, TensorFlow 2.16.1, tf-keras 2.16.0, Keras 3.5.0,
JAX/jaxlib 0.4.30, etils 1.7.0, intervaltree 3.1.0, ml_collections 0.1.1,
psutil 5.9.8, pandas/scikit-learn/pysam/Pillow/altair/jsonschema/ipython/protobuf
4.21.9, plus bioconda samtools/bcftools 1.15.1, parallel 20260922, unzip 6.0
and crcmod 1.7.

- The launcher extracts each verified zipapp with Python and runs the entry
  script with the environment's `sys.executable` (never its hardcoded
  `/usr/bin/python3`), so no container runtime or runtime network is needed.
- The official 1.10.0 native modules (`_message.so`,
  `examples_from_stream.so`) require GLIBC >= 2.34. Hosts with older glibc
  build the env and import the Python stack, but the native-bearing
  entrypoints (`make_examples`, `call_variants`, `postprocess_variants`,
  `vcf_stats_report`) exit with an explicit GLIBC >= 2.34 message. Use a
  glibc >= 2.34 host or build DeepVariant from source against the host glibc.
- A `# helper-bundle-sha256` line in `envs/deepvariant.yaml` (checked by
  `test/run.sh`) makes any helper edit invalidate the env key. The installer
  accepts an optional `OXO_DV_ARTIFACT_CACHE` directory for slow or flaky
  egress; layout is `<cache>/1.10.0/<artifact path>` (matching
  `artifacts.json`, e.g. `<cache>/1.10.0/bin/make_examples.zip` and
  `<cache>/1.10.0/models/wgs/...`), verified by pinned size + md5; the
  installer reads existing entries and does not populate the cache itself.

## Upstream 3.12.0 semantic notes (audit follow-up)

- **ASCAT**: `assets/ascat_run.R` mirrors the upstream `ascat` module heredoc
  with 19 positional arguments. Thresholds default to upstream
  `params.ascat_min_base_qual=20`, `ascat_min_map_qual=35`,
  `ascat_min_counts=10` through `ascat_somatic` config keys (empty omits the R
  argument; non-integer values fail closed in shell and R). WES passes the
  `prepare_intervals` target BED only when `wes = true`; GC-only and GC+RT
  corrections run after `plotRawData` before `aspcf` with the upstream
  `.after_correction_gc.` / `.after_correction_gc_rt.` plot suffixes and the
  upstream one-file-or-one-file-directory validation. RT without GC is a
  fail-closed error in the port; upstream silently ignores RT alone with no
  warning (its warning fires only when both `ascat_loci_gc` and
  `ascat_loci_rt` are absent, `subworkflows/local/samplesheet_to_channel/main.nf:380-382`).
  Seed 42 and gamma 1 are upstream constants.
- **Read groups**: UMI alignment uses upstream `addReadgroupToMeta` semantics
  (`ID:<sample>`, `PU:consensus`, `SM:<patient>_<sample>`, `LB:<sample>`,
  `DS:<fasta>`, `PL:<seq_platform>`, optional `CN:<seq_center>`) and upstream
  `conf/modules/umi.config:38` `bwa mem -K 100000000 -p -C -Y -R ...`;
  non-UMI rules use upstream `conf/modules/aligner.config:68`
  `-K 100000000 -Y -R ...` (upstream adds `-B 3`, a lower mismatch penalty
  than BWA-MEM's default 4, for tumor `meta.status == 1`, not ported), ID `<sample>.<lane>`, PU `<lane>`, same SM/LB/DS/PL/CN. The
  upstream optional `${flowcell}.` ID prefix is not ported because the port
  has no flowcell config key.
- **Varlociraptor scenarios**: the upstream 3.12.0 yte templates ship verbatim
  in `assets/varlociraptor_{germline,somatic,tumor_only}.yaml` and are
  rendered in the rule shell (`?sex_string` from `config.sex` as
  `XX`→female/`XY`→male, invalid values fail closed; tumor-only
  `?contamination` from `config.varlociraptor_contamination`, numeric in
  [0,1]; unresolved placeholders fail closed). Upstream `assets/schema_input.json:106-110`
  has no contamination default and `subworkflows/local/samplesheet_to_channel/main.nf:458-459`
  errors when a tumor sample omits it, so the port's global 0.0 default is a
  deviation. No `yte` CLI is required. The
  somatic tumor/normal pair leg is not ported; the somatic template is
  shipped for parity and unused, and no test or rule claims that branch.
- **Mutect2 comments**: the ext.args attribution now matches upstream
  `conf/modules/mutect2.config:19-23` (`--dont-use-soft-clipped-bases true`
  only when `ignore_soft_clipped_bases` is enabled — default false; always
  `--f1r2-tar-gz`; `--normal-sample` only for pairs). The port passes the
  `-normal` alias, `--f1r2-tar-gz` and `--stats`, and does not pass
  `--intervals`, `--germline-resource` or `--panel-of-normals` (documented
  deviations).

## Environment pinning

Every computational rule declares exactly one conda environment under
`envs/*.yaml`; the pre-existing system staging rule `msis_scan_stage` has no
environment block. Upstream container image tags are kept only as provenance
comments and in the README Fidelity table. Pins that deliberately differ from
upstream module/image pins are documented in the Fidelity cells: bwa 0.7.17
vs upstream 0.7.19; gatk4 4.5.0.0 vs upstream gatk4-lite 4.7.0.0 (most
modules at this tag; upstream cnnscorevariants pins gatk4 4.5.0.0);
ensembl-vep 112.0 / cache 112 vs upstream 116.3 / cache 116;
mosdepth 0.3.14 + htslib 1.23.1; the GATK4 environment keeps
python 3.6.15 + samtools/htslib 1.14 for the openssl-1.1/ncurses ABI;
DeepVariant uses the Python-3.10-compatible pip build `pyh8b19718_2`;
FreeBayes/vcflib use the co-solvable htslib 1.21 line required by
`freebayes=1.3.10=hbefcdb2_0` and `vcflib=1.0.14=h34261f4_0`; VEP uses
htslib 1.21 build `h5efdd21_0`, co-solvable with its perl-5.32 closure;
the upstream VEP module env additionally pins `perl-math-cdf=0.1`,
`gzip=1.14`, and `tar=1.35`, which `envs/vep.yaml` does not pin (documented
as a VEP environment residual).

Full env pins are audited offline by `test/env_pin_check.py` against the
committed metadata snapshot `test/env_metadata.json`, including inter-package
dependency and range-compatibility checks plus solved-closure transitive
validation for the recorded VEP closure. Direct-pin checks use the unpatched
Anaconda API metadata; closure checks use solver-visible repodata metadata,
which includes upstream repodata patches such as widened libzlib/libdeflate
bounds.

## Port-specific behavior notes

- `split_parts = true` is the default and aligns every fastp split part via
  runtime-discovered `output_pattern` fan-out plus BAM merge/index (requires
  `mapped_bam = "sorted"`); `split_parts = false` is the single-part path
  (requires `mapped_bam = "0001"`, not auto-adjusted; only part 0001,
  ~50M-pair cap) and corresponds to the historical default.
- Coupled config settings must be changed together: `save_output_as_bam = true`
  requires `alignment_ext = "bam"` and `recal_index_ext = "bam.bai"`;
  `umi_read_structure` requires `split_parts = false` and
  `mapped_bam = "0001"` (UMI is unsupported with `split_parts = true`).
- `merge_wait_timeout` bounds the wait for split parts/part BAMs.
- `known_indels` and `known_indels_tbi` are TOML arrays updated together.
- `known_snps` and `known_snps_tbi` (1000G omni2.5 hg38) are required by the
  default FilterVariantTranches resource set (upstream
  `known_sites_indels.concat(known_sites_snps).unique()`) and by joint
  germline VQSR.
- `vep_custom_args` defaults to upstream `params.vep_custom_args`
  (`--everything --filter_common --per_gene --total_length --offline
  --format vcf`) and is appended to every VEP rule invocation.
- `scatter_gatk = true` uses one interval per chromosome from
  `config.chromosomes` (keep in sync with the FASTA `.fai`) instead of
  upstream's duration-binned windows; gathers write the same paths as the
  single-job branch.
- `chromosomes` must match the reference `.fai` contigs when scattering.
- `prepare_intervals` is always on: it emits the combined target BED
  (`results/intervals/target.bed`, `.bed.gz`, `.bed.gz.tbi`) from
  `config.intervals` (must be pre-sorted and grouped by contig; the port has
  no bedtools sort/split step) or, when empty, one `[0, length)` interval per
  `config.fasta_fai` contig. Consumers use the combined BED: Strelka/Manta
  `--callRegions` (bgzip+tabix), DeepVariant `--regions`, LoFreq `-l`,
  Control-FREEC mpileup `-l`, and joint GenomicsDBImport `--intervals` with
  `--bypass-feature-reader` (plus `--merge-input-intervals` in WES mode).
  MergeVcfs passes `--SEQUENCE_DICTIONARY`. DeepVariant does not pass
  `--par_regions_bed` because upstream 3.12.0 always supplies a null par BED
  at its only call site.
- `vep_include_fasta` defaults to false (upstream `params.vep_include_fasta`);
  when true, every VEP rule stages/validates `config.fasta` + `config.fasta_fai`
  and passes `--fasta`.
- CNVkit support is paired tumor-normal only (batch -> export -> genemetrics);
  upstream germline normal-only, tumor-only, separate `CNVKIT_CALL` /
  `--filter ci`, CRAM naming, and precomputed reference modes are not ported.
- snpEff uses upstream `-nodownload -canon -v` args and `-Xmx` at 80% of
  rule memory (upstream `task.memory.mega * 0.8`), writes upstream-named
  `<stem>_snpEff.ann.vcf.gz` + `.tbi` and `<stem>_snpEff.csv`, and publishes
  CSV reports under `reports/snpeff/<caller>/<sample>/`; no `-dataDir`,
  html/genes.txt side outputs are not declared, and caller directories use
  the port's caller names instead of upstream `meta.variantcaller`/`meta.id`.

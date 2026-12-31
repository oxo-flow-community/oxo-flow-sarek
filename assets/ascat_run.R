#!/usr/bin/env Rscript
# ASCAT paired somatic CNV calling — ported from nf-core/sarek 3.10.0
# modules/nf-core/ascat/main.nf (ASCAT process R heredoc).
#
# Parameterized via commandArgs so the oxo-flow rule shell stays free of R
# braces (oxo-flow substitutes {token} patterns inside shell strings):
#   Rscript ascat_run.R <prefix> <tumor_cram> <normal_cram> <alleles> <loci>
#                       <fasta> <gender> <chrom_names> <purity> <ploidy>
#                       <threads> <penalty> <genomeVersion>
#                       <bed_file> <min_base_qual> <min_map_qual> <minCounts>
#                       <gc_input> <rt_input>
# gender: "XX"/"XY"/"NULL" (literal NULL string when sex not set)
# chrom_names: R vector literal, e.g. c(1:22, 'X') for XX / c(1:22, 'X', 'Y')
#              for XY (upstream conf/modules/ascat.config), or a comma-separated
#              token list (e.g. 1:22,X,Y); "NULL" when unset
# purity/ploidy: numeric, or NULL when unset (ascat_purity/ascat_ploidy)
# threads: integer for alleleCounter nthreads
# genomeVersion: ascat.prepareHTS/loadData genomeVersion (upstream
#                params.ascat_genome; "NULL" falls back to hg38 for older calls)
# bed_file: prepareHTS BED_file for WES (upstream passes intervals_bed_combined
#           only for WES); "NULL" for WGS (no BED_file argument)
# min_base_qual/min_map_qual/minCounts: upstream params.ascat_min_base_qual
#           (20) / ascat_min_map_qual (35) / ascat_min_counts (10); "NULL"
#           omits the prepareHTS argument like an unset ext.args entry
# gc_input/rt_input: optional ASCAT LogR correction inputs (upstream
#           params.ascat_loci_gc / ascat_loci_rt), each a file or a directory
#           containing exactly one file; "NULL" skips correction. Upstream
#           seed 42 (prepareHTS/aspcf) and gamma 1 (runAscat) are hardcoded.

suppressPackageStartupMessages({
  library(ASCAT)
})
options(bitmapType = "cairo")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 19) {
  stop(paste("usage: ascat_run.R <prefix> <tumor> <normal> <alleles> <loci>",
             "<fasta> <gender> <chrom_names> <purity> <ploidy> <threads>",
             "<penalty> <genomeVersion> <bed_file> <min_base_qual>",
             "<min_map_qual> <minCounts> <gc_input> <rt_input>"))
}
prefix      <- args[1]
tumourseq   <- args[2]
normalseq   <- args[3]
alleles_in  <- args[4]
loci_in     <- args[5]
fasta       <- args[6]
gender      <- args[7]
chrom_names <- args[8]
purity      <- if (args[9] != "NULL" && nzchar(args[9])) as.numeric(args[9]) else NULL
ploidy      <- if (args[10] != "NULL" && nzchar(args[10])) as.numeric(args[10]) else NULL
nthreads    <- as.integer(args[11])
# penalty: ascat.aspcf penalty (upstream 3.11.0 #2328 params.ascat_penalty,
# default 70); NULL falls back to the ascat::aspcf built-in default, as the
# nf-core ascat module does when args.penalty is unset.
penalty     <- if (args[12] != "NULL" && nzchar(args[12])) as.numeric(args[12]) else NULL
# genomeVersion: upstream params.ascat_genome; empty/NULL falls back to hg38
# (the port's previous hard-coded value) for older calls.
genome_version <- if (nzchar(args[13]) && args[13] != "NULL") args[13] else "hg38"

parse_optional_number <- function(x, what) {
  if (identical(x, "NULL") || !nzchar(x)) return(NULL)
  if (!grepl("^[0-9]+$", x)) stop(paste("invalid", what, "value:", x))
  as.numeric(x)
}
bed_arg         <- args[14]
min_base_qual   <- parse_optional_number(args[15], "min_base_qual")
min_map_qual    <- parse_optional_number(args[16], "min_map_qual")
min_counts      <- parse_optional_number(args[17], "minCounts")
gc_arg          <- args[18]
rt_arg          <- args[19]
# Note: upstream ASCAT module also accepts skip_allele_counting_*; the port
# has no such config inputs and never enables them, so they are not emitted.

# Parse chrom_names without evaling arbitrary R code. Upstream passes the R
# vector literal c(1:22, 'X') for XX and c(1:22, 'X', 'Y') for XY; accept that
# form plus simple comma-separated tokens (e.g. 1:22,X,Y). Returns a character
# vector (matching c(1:22, 'X'), which R coerces to character).
parse_chrom_names <- function(spec) {
  if (identical(spec, "NULL")) return(NULL)
  inner <- sub("^c\\((.*)\\)$", "\\1", trimws(spec))
  toks <- trimws(strsplit(inner, ",", fixed = TRUE)[[1]])
  out <- character(0)
  for (tok in toks) {
    tok <- gsub("^['\"]|['\"]$", "", tok)
    if (!nzchar(tok)) next
    if (grepl("^[0-9]+:[0-9]+$", tok)) {
      rng <- as.integer(strsplit(tok, ":", fixed = TRUE)[[1]])
      out <- c(out, as.character(seq(rng[1], rng[2])))
    } else if (grepl("^[A-Za-z0-9_.-]+$", tok)) {
      out <- c(out, tok)
    } else {
      stop(paste("invalid chrom_names token:", tok))
    }
  }
  if (length(out) == 0) stop(paste("invalid chrom_names specification:", spec))
  out
}

# --- allele/loci prefix resolution (mirrors upstream dir/file dual case) ---
resolve_prefix <- function(x, what) {
  if (dir.exists(x)) {
    # production use of a directory
    p <- normalizePath(x)
    return(paste0(p, "/", basename(x), "_chr"))
  } else if (file.exists(x)) {
    # testing use of a single file: G1000_alleles_hg38_chr22.txt -> ..._chr
    p <- normalizePath(x)
    return(sub("_chr[0-9]+\\.txt$", "_chr", p))
  }
  stop(paste("The specified", what, "files do not exist."))
}
allele_prefix <- resolve_prefix(alleles_in, "allele")
if (length(Sys.glob(paste0(allele_prefix, "*"))) == 0) {
  stop(paste("No allele files found matching", allele_prefix))
}
loci_prefix <- resolve_prefix(loci_in, "loci")
if (length(Sys.glob(paste0(loci_prefix, "*"))) == 0) {
  stop(paste("No loci files found matching", loci_prefix))
}

# --- prepareHTS: alleleCounter over tumor + normal CRAMs ---
# gender is passed as the literal value (upstream R heredoc assigns
# gender = "XX"/"XY"; the quotes there are R string delimiters, not content).
gender_arg <- gender
chrom_names_vec <- parse_chrom_names(chrom_names)
extra <- list()
# upstream R heredoc: additional_allelecounter_flags = '-r "fasta"'
extra$additional_allelecounter_flags <-
  paste0('-r "', fasta, '"')

prepare_args <- list(
  tumourseqfile = tumourseq,
  normalseqfile = normalseq,
  tumourname    = paste0(prefix, ".tumour"),
  normalname    = paste0(prefix, ".normal"),
  allelecounter_exe = "alleleCounter",
  alleles.prefix = allele_prefix,
  loci.prefix    = loci_prefix,
  gender         = gender_arg,
  genomeVersion  = genome_version,
  nthreads       = nthreads,
  additional_allelecounter_flags = extra$additional_allelecounter_flags,
  seed = 42
)
# Thresholds: upstream conf/modules/ascat.config passes params.ascat_min_*;
# NULL/empty omits the argument (prepareHTS default), matching the module's
# conditional min_base_qual_arg/min_map_qual_arg/minCounts_arg.
if (!is.null(min_base_qual)) prepare_args$min_base_qual <- min_base_qual
if (!is.null(min_map_qual)) prepare_args$min_map_qual <- min_map_qual
if (!is.null(min_counts)) prepare_args$minCounts <- min_counts
# WES BED (upstream passes intervals_bed_combined only when wes; WGS passes
# no BED_file). Fail closed if the selected BED is absent or empty.
if (!identical(bed_arg, "NULL") && nzchar(bed_arg)) {
  if (!file.exists(bed_arg)) stop(paste("BED_file does not exist:", bed_arg))
  if (file.info(bed_arg)$size <= 0) stop(paste("BED_file is empty:", bed_arg))
  prepare_args$BED_file <- normalizePath(bed_arg)
}
# Omit chrom_names when unset so ascat.prepareHTS keeps its own default,
# mirroring the upstream module (which only emits chrom_names when set).
if (!is.null(chrom_names_vec)) prepare_args$chrom_names <- chrom_names_vec
do.call(ascat.prepareHTS, prepare_args)

# --- load, plot, segment ---
ascat.bc <- ascat.loadData(
  Tumor_LogR_file    = paste0(prefix, ".tumour_tumourLogR.txt"),
  Tumor_BAF_file     = paste0(prefix, ".tumour_tumourBAF.txt"),
  Germline_LogR_file = paste0(prefix, ".tumour_normalLogR.txt"),
  Germline_BAF_file  = paste0(prefix, ".tumour_normalBAF.txt"),
  genomeVersion      = genome_version,
  gender             = gender_arg
)
ascat.plotRawData(ascat.bc, img.prefix = paste0(prefix, ".before_correction."))

# --- optional LogR GC/RT correction (upstream module after plotRawData) ---
# Each input may be a file or a directory containing a single file (sarek
# unzips loci gc/rt archives to directories). Messages match upstream.
resolve_correction_input <- function(x, what) {
  if (dir.exists(x)) {
    found <- list.files(x, recursive = TRUE, full.names = TRUE)
    if (length(found) != 1 || !file.exists(found)) {
      stop(paste0("A single ", what, " should be provided!"))
    }
    return(found)
  } else if (file.exists(x)) {
    return(normalizePath(x))
  }
  stop(paste0(what, " must be a file or folder containing one file"))
}
# Upstream only enters correction when GC is set, so an RT-only config would
# silently skip correction; fail closed instead (documented port deviation).
if (identical(gc_arg, "NULL") && !identical(rt_arg, "NULL") && nzchar(rt_arg)) {
  stop("rt_input requires gc_input (ASCAT LogR correction cannot use RT alone)")
}
if (!identical(gc_arg, "NULL") && nzchar(gc_arg)) {
  gc_file <- resolve_correction_input(gc_arg, "gc_input")
  if (!identical(rt_arg, "NULL") && nzchar(rt_arg)) {
    rt_file <- resolve_correction_input(rt_arg, "rt_input")
    ascat.bc <- ascat.correctLogR(ascat.bc, GCcontentfile = gc_file,
                                  replictimingfile = rt_file)
    ascat.plotRawData(ascat.bc, img.prefix = paste0(prefix, ".after_correction_gc_rt."))
  } else {
    ascat.bc <- ascat.correctLogR(ascat.bc, GCcontentfile = gc_file,
                                  replictimingfile = NULL)
    ascat.plotRawData(ascat.bc, img.prefix = paste0(prefix, ".after_correction_gc."))
  }
}

if (is.null(penalty)) {
  ascat.bc <- ascat.aspcf(ascat.bc, seed = 42)
} else {
  ascat.bc <- ascat.aspcf(ascat.bc, penalty = penalty, seed = 42)
}
ascat.plotSegmentedData(ascat.bc)

# --- runAscat: rho/psi manual cases mirror upstream 4-way branch ---
if (!is.null(purity) && !is.null(ploidy)) {
  ascat.output <- ascat.runAscat(ascat.bc, gamma = 1, rho_manual = purity, psi_manual = ploidy)
} else if (!is.null(purity) && is.null(ploidy)) {
  ascat.output <- ascat.runAscat(ascat.bc, gamma = 1, rho_manual = purity)
} else if (is.null(purity) && !is.null(ploidy)) {
  ascat.output <- ascat.runAscat(ascat.bc, gamma = 1, psi_manual = ploidy)
} else {
  ascat.output <- ascat.runAscat(ascat.bc, gamma = 1)
}

QC <- ascat.metrics(ascat.bc, ascat.output)

# segments (full), cnvs (cols 2:6), purity/ploidy (tryCatch fallback 0,0)
write.table(ascat.output[["segments"]], file = paste0(prefix, ".segments.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cnvs <- ascat.output[["segments"]][2:6]
write.table(cnvs, file = paste0(prefix, ".cnvs.txt"), sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = TRUE)
summary_tab <- tryCatch({
  matrix(c(ascat.output[["aberrantcellfraction"]], ascat.output[["ploidy"]]),
         ncol = 2, byrow = TRUE)
}, error = function(err) {
  print(paste("Could not find optimal solution: ", err))
  return(matrix(c(0, 0), nrow = 1, ncol = 2, byrow = TRUE))
})
colnames(summary_tab) <- c("AberrantCellFraction", "Ploidy")
write.table(summary_tab, file = paste0(prefix, ".purityploidy.txt"), sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(QC, file = paste0(prefix, ".metrics.txt"), sep = "\t",
            quote = FALSE, row.names = FALSE)

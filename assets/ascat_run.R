#!/usr/bin/env Rscript
# ASCAT paired somatic CNV calling — ported from nf-core/sarek 3.10.0
# modules/nf-core/ascat/main.nf (ASCAT process R heredoc).
#
# Parameterized via commandArgs so the oxo-flow rule shell stays free of R
# braces (oxo-flow substitutes {token} patterns inside shell strings):
#   Rscript ascat_run.R <prefix> <tumor_cram> <normal_cram> <alleles> <loci>
#                       <fasta> <gender> <chrom_names> [purity] [ploidy]
#                       [threads] [penalty] [genomeVersion]
# gender: "XX"/"XY"/"NULL" (literal NULL string when sex not set)
# chrom_names: R vector literal, e.g. c(1:22, 'X') for XX / c(1:22, 'X', 'Y')
#              for XY (upstream conf/modules/ascat.config), or a comma-separated
#              token list (e.g. 1:22,X,Y); "NULL" when unset
# purity/ploidy: numeric, or NULL when unset (ascat_purity/ascat_ploidy)
# threads: integer for alleleCounter nthreads
# genomeVersion: ascat.prepareHTS/loadData genomeVersion (upstream
#                params.ascat_genome; default "hg38" preserves prior behavior)

suppressPackageStartupMessages({
  library(ASCAT)
})
options(bitmapType = "cairo")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 8) {
  stop(paste("usage: ascat_run.R <prefix> <tumor> <normal> <alleles> <loci>",
             "<fasta> <gender> <chrom_names> [purity] [ploidy] [threads] [penalty] [genomeVersion]"))
}
prefix      <- args[1]
tumourseq   <- args[2]
normalseq   <- args[3]
alleles_in  <- args[4]
loci_in     <- args[5]
fasta       <- args[6]
gender      <- args[7]
chrom_names <- args[8]
purity      <- if (length(args) >= 9 && args[9] != "NULL") as.numeric(args[9]) else NULL
ploidy      <- if (length(args) >= 10 && args[10] != "NULL") as.numeric(args[10]) else NULL
nthreads    <- if (length(args) >= 11) as.integer(args[11]) else 1
# penalty: ascat.aspcf penalty (upstream 3.11.0 #2328 params.ascat_penalty,
# default 70); NULL falls back to the ascat::aspcf built-in default, as the
# nf-core ascat module does when args.penalty is unset.
penalty     <- if (length(args) >= 12 && args[12] != "NULL") as.numeric(args[12]) else NULL
# genomeVersion: upstream params.ascat_genome; empty/NULL falls back to hg38
# (the port's previous hard-coded value) when an older 12-arg call is made.
genome_version <- if (length(args) >= 13 && nzchar(args[13]) && args[13] != "NULL") args[13] else "hg38"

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
  min_base_qual  = 20,
  min_map_qual   = 35,
  minCounts      = 10,
  additional_allelecounter_flags = extra$additional_allelecounter_flags,
  seed = 42
)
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

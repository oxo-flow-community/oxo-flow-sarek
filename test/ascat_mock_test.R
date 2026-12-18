#!/usr/bin/env Rscript
# Executed branch tests for assets/ascat_run.R with a mock ASCAT package
# (injected through R_PROFILE_USER: no ASCAT/alleleCounter needed).
#
# Verifies:
#   - chrom_names parsing and propagation into ascat.prepareHTS (XX vs XY,
#     omitted when unset)
#   - genomeVersion parameterization into prepareHTS and loadData, with
#     hg38 fallback when NULL
#   - gender passed as the literal value (no embedded quote characters) and
#     additional_allelecounter_flags = '-r "fasta"' (upstream value)
#   - all four runAscat purity/ploidy branches and both aspcf penalty branches
#   - declared tables are written

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
script_path <- file.path(root, "assets", "ascat_run.R")
if (!file.exists(script_path)) stop("missing ", script_path)

exprs <- parse(script_path)
find_assignment <- function(name) {
  for (e in exprs) {
    if (is.call(e) && as.character(e[[1]]) %in% c("<-", "=") &&
        is.symbol(e[[2]]) && as.character(e[[2]]) == name) {
      return(e)
    }
  }
  NULL
}
fn_expr <- find_assignment("parse_chrom_names")
if (is.null(fn_expr)) stop("ascat_run.R must define parse_chrom_names()")
eval(fn_expr, envir = globalenv())

expect_identical <- function(actual, expected, label) {
  if (!identical(actual, expected)) {
    stop(sprintf("%s: expected [%s] got [%s]", label,
                 paste(expected, collapse = ","), paste(actual, collapse = ",")))
  }
}
expect_true <- function(cond, label) {
  if (!isTRUE(cond)) stop("expected TRUE: ", label)
}

expect_identical(parse_chrom_names("c(1:22, 'X')"),
                 c(as.character(1:22), "X"), "parse chrom XX")
expect_identical(parse_chrom_names("c(1:22, 'X', 'Y')"),
                 c(as.character(1:22), "X", "Y"), "parse chrom XY")
expect_identical(parse_chrom_names("1:22,X,Y"),
                 c(as.character(1:22), "X", "Y"), "parse chrom CSV")
expect_identical(parse_chrom_names("c('21', '22')"), c("21", "22"),
                 "parse chrom quoted list")
expect_true(is.null(parse_chrom_names("NULL")), "parse chrom NULL")

profile_lines <- c(
  "library <- function(...) invisible(NULL)",
  paste0(
    "record <- function(fn, args) {",
    " p <- Sys.getenv('ASCAT_MOCK_LOG');",
    " rec <- if (file.exists(p)) readRDS(p) else list();",
    " rec[[length(rec) + 1]] <- list(fn = fn, args = args);",
    " saveRDS(rec, p) }"
  ),
  "ascat.prepareHTS <- function(...) { record('prepareHTS', list(...)); invisible(NULL) }",
  paste0(
    "ascat.loadData <- function(...) {",
    " record('loadData', list(...)); structure(list(), class = 'mock_ascat') }"
  ),
  paste0(
    "ascat.plotRawData <- function(ASCATobj, img.prefix = '', ...) {",
    " writeLines('png', paste0(img.prefix, 'raw.png')); invisible(NULL) }"
  ),
  paste0(
    "ascat.aspcf <- function(ASCATobj, penalty = NULL, seed = NULL, ...) {",
    " record('aspcf', list(penalty = penalty, seed = seed)); ASCATobj }"
  ),
  "ascat.plotSegmentedData <- function(ASCATobj, ...) invisible(NULL)",
  paste0(
    "ascat.runAscat <- function(...) {",
    " a <- list(...); record('runAscat', a);",
    " list(segments = data.frame(chrom = 1, start = 1, end = 10,",
    " nMajor = 1, nMinor = 1, LRR = 0),",
    " aberrantcellfraction = 0.3, ploidy = 2.0) }"
  ),
  "ascat.metrics <- function(ASCATobj, ascat.output, ...) data.frame(metric = 1)"
)

get_call <- function(rec, fn) {
  hits <- Filter(function(x) identical(x$fn, fn), rec)
  if (length(hits) != 1) stop(sprintf("expected 1 %s call, got %d", fn, length(hits)))
  hits[[1]]$args
}

run_scenario <- function(name, gender, chrom_spec, genome, purity_arg,
                         ploidy_arg, penalty_arg, expected_chroms,
                         expected_genome, expected_gender,
                         expected_rho, expected_psi, expected_penalty) {
  td <- tempfile(paste0("ascat_mock_", name, "_"))
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  allele_file <- file.path(td, "G1000_alleles_hg38_chr22.txt")
  loci_file <- file.path(td, "G1000_loci_hg38_chr22.txt")
  ref_file <- file.path(td, "ref.fa")
  tumor_file <- file.path(td, "tumor.cram")
  normal_file <- file.path(td, "normal.cram")
  writeLines("alleles", allele_file)
  writeLines("loci", loci_file)
  writeLines(">chr22\nA", ref_file)
  writeLines("cram", tumor_file)
  writeLines("cram", normal_file)
  profile <- file.path(td, "mock_profile.R")
  writeLines(profile_lines, profile)
  log <- file.path(td, "calls.rds")

  old_wd <- getwd()
  old_profile <- Sys.getenv("R_PROFILE_USER", unset = "")
  old_log <- Sys.getenv("ASCAT_MOCK_LOG", unset = "")
  on.exit(setwd(old_wd), add = TRUE)
  on.exit({
    Sys.setenv(R_PROFILE_USER = old_profile, ASCAT_MOCK_LOG = old_log)
  }, add = TRUE)
  Sys.setenv(R_PROFILE_USER = profile, ASCAT_MOCK_LOG = log)
  setwd(td)
  out <- system2(
    file.path(R.home("bin"), "Rscript"),
    args = shQuote(c(script_path, "pairX", tumor_file, normal_file,
                     allele_file, loci_file, ref_file, gender, chrom_spec,
                     purity_arg, ploidy_arg, "4", penalty_arg, genome)),
    stdout = TRUE, stderr = TRUE
  )
  setwd(old_wd)
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) {
    stop(sprintf("scenario %s failed (status %s):\n%s", name, status,
                 paste(out, collapse = "\n")))
  }
  rec <- readRDS(log)

  prep <- get_call(rec, "prepareHTS")
  expect_identical(prep$gender, expected_gender, paste(name, "prepareHTS gender"))
  expect_identical(prep$genomeVersion, expected_genome,
                   paste(name, "prepareHTS genomeVersion"))
  if (is.null(expected_chroms)) {
    expect_true(!("chrom_names" %in% names(prep)),
                paste(name, "chrom_names omitted when NULL"))
  } else {
    expect_identical(prep$chrom_names, expected_chroms,
                     paste(name, "prepareHTS chrom_names"))
  }
  expect_identical(prep$additional_allelecounter_flags,
                   paste0('-r "', ref_file, '"'),
                   paste(name, "additional_allelecounter_flags"))
  expect_identical(prep$nthreads, 4L, paste(name, "nthreads"))
  expect_identical(prep$min_base_qual, 20, paste(name, "min_base_qual"))
  expect_identical(prep$min_map_qual, 35, paste(name, "min_map_qual"))
  expect_identical(prep$minCounts, 10, paste(name, "minCounts"))

  load <- get_call(rec, "loadData")
  expect_identical(load$genomeVersion, expected_genome,
                   paste(name, "loadData genomeVersion"))
  expect_identical(load$gender, expected_gender,
                   paste(name, "loadData gender"))

  aspcf <- get_call(rec, "aspcf")
  if (is.null(expected_penalty)) {
    expect_true(is.null(aspcf$penalty), paste(name, "aspcf penalty NULL"))
  } else {
    expect_identical(aspcf$penalty, expected_penalty,
                     paste(name, "aspcf penalty"))
  }

  run <- get_call(rec, "runAscat")
  expect_identical(run$gamma, 1, paste(name, "runAscat gamma"))
  if (is.null(expected_rho)) {
    expect_true(is.null(run$rho_manual), paste(name, "runAscat rho absent"))
  } else {
    expect_identical(run$rho_manual, expected_rho,
                     paste(name, "runAscat rho"))
  }
  if (is.null(expected_psi)) {
    expect_true(is.null(run$psi_manual), paste(name, "runAscat psi absent"))
  } else {
    expect_identical(run$psi_manual, expected_psi,
                     paste(name, "runAscat psi"))
  }

  for (suffix in c("segments.txt", "cnvs.txt", "purityploidy.txt", "metrics.txt")) {
    f <- file.path(td, paste0("pairX.", suffix))
    if (!file.exists(f) || file.info(f)$size <= 0) {
      stop(sprintf("scenario %s did not write %s", name, f))
    }
  }
  cat(sprintf("  PASS scenario %s\n", name))
}

run_scenario(
  "xx_hg38_both_null",
  gender = "XX", chrom_spec = "c(1:22, 'X')", genome = "hg38",
  purity_arg = "NULL", ploidy_arg = "NULL", penalty_arg = "70",
  expected_chroms = c(as.character(1:22), "X"),
  expected_genome = "hg38", expected_gender = "XX",
  expected_rho = NULL, expected_psi = NULL, expected_penalty = 70
)
run_scenario(
  "xy_hg19_both_set",
  gender = "XY", chrom_spec = "c(1:22, 'X', 'Y')", genome = "hg19",
  purity_arg = "0.4", ploidy_arg = "2.1", penalty_arg = "65",
  expected_chroms = c(as.character(1:22), "X", "Y"),
  expected_genome = "hg19", expected_gender = "XY",
  expected_rho = 0.4, expected_psi = 2.1, expected_penalty = 65
)
run_scenario(
  "xy_purity_only_penalty_null",
  gender = "XY", chrom_spec = "c(1:22, 'X', 'Y')", genome = "hg38",
  purity_arg = "0.35", ploidy_arg = "NULL", penalty_arg = "NULL",
  expected_chroms = c(as.character(1:22), "X", "Y"),
  expected_genome = "hg38", expected_gender = "XY",
  expected_rho = 0.35, expected_psi = NULL, expected_penalty = NULL
)
run_scenario(
  "xx_ploidy_only",
  gender = "XX", chrom_spec = "c(1:22, 'X')", genome = "hg38",
  purity_arg = "NULL", ploidy_arg = "2.4", penalty_arg = "70",
  expected_chroms = c(as.character(1:22), "X"),
  expected_genome = "hg38", expected_gender = "XX",
  expected_rho = NULL, expected_psi = 2.4, expected_penalty = 70
)
run_scenario(
  "unset_gender_chroms_genome",
  gender = "NULL", chrom_spec = "NULL", genome = "NULL",
  purity_arg = "NULL", ploidy_arg = "NULL", penalty_arg = "70",
  expected_chroms = NULL, expected_genome = "hg38",
  expected_gender = "NULL", expected_rho = NULL, expected_psi = NULL,
  expected_penalty = 70
)
cat("  ascat_run.R mock branch tests PASS (5 scenarios)\n")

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
#   - upstream ASCAT defaults/overrides: min_base_qual, min_map_qual,
#     minCounts, seed 42 (prepareHTS + aspcf), gamma 1 (runAscat)
#   - WES BED_file propagation and missing/empty BED fail-closed
#   - optional LogR GC/RT correction (file, one-file directory, GC-only,
#     GC+RT, multi-file/missing/RT-only fail-closed) and plot prefixes
#   - all four runAscat purity/ploidy branches and both aspcf penalty branches
#   - declared tables are written with the expected numeric/structural shape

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
    " record('plotRawData', list(img.prefix = img.prefix));",
    " writeLines('png', paste0(img.prefix, 'raw.png')); invisible(NULL) }"
  ),
  paste0(
    "ascat.correctLogR <- function(ASCATobj, GCcontentfile = NULL, replictimingfile = NULL, ...) {",
    " record('correctLogR', list(GCcontentfile = GCcontentfile, replictimingfile = replictimingfile));",
    " ASCATobj }"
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

get_calls <- function(rec, fn) {
  Filter(function(x) identical(x$fn, fn), rec)
}
get_call <- function(rec, fn) {
  hits <- get_calls(rec, fn)
  if (length(hits) != 1) stop(sprintf("expected 1 %s call, got %d", fn, length(hits)))
  hits[[1]]$args
}

new_scenario_ctx <- function(name) {
  td <- tempfile(paste0("ascat_mock_", name, "_"))
  dir.create(td)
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
  list(name = name, td = td, allele_file = allele_file, loci_file = loci_file,
       ref_file = ref_file, tumor_file = tumor_file, normal_file = normal_file,
       profile = profile, log = log)
}

invoke_ascat <- function(ctx, gender = "XX", chrom_spec = "c(1:22, 'X')",
                         genome = "hg38", purity_arg = "NULL",
                         ploidy_arg = "NULL", penalty_arg = "70",
                         bed_arg = "NULL", min_base_arg = "20",
                         min_map_arg = "35", min_counts_arg = "10",
                         gc_arg = "NULL", rt_arg = "NULL", threads = "4") {
  old_wd <- getwd()
  old_profile <- Sys.getenv("R_PROFILE_USER", unset = "")
  old_log <- Sys.getenv("ASCAT_MOCK_LOG", unset = "")
  on.exit(setwd(old_wd), add = TRUE)
  on.exit({
    Sys.setenv(R_PROFILE_USER = old_profile, ASCAT_MOCK_LOG = old_log)
  }, add = TRUE)
  Sys.setenv(R_PROFILE_USER = ctx$profile, ASCAT_MOCK_LOG = ctx$log)
  setwd(ctx$td)
  out <- system2(
    file.path(R.home("bin"), "Rscript"),
    args = shQuote(c(script_path, "pairX", ctx$tumor_file, ctx$normal_file,
                     ctx$allele_file, ctx$loci_file, ctx$ref_file, gender,
                     chrom_spec, purity_arg, ploidy_arg, threads, penalty_arg,
                     genome, bed_arg, min_base_arg, min_map_arg,
                     min_counts_arg, gc_arg, rt_arg)),
    stdout = TRUE, stderr = TRUE
  )
  list(status = attr(out, "status"), output = out)
}

read_calls <- function(ctx) {
  if (!file.exists(ctx$log)) return(NULL)
  readRDS(ctx$log)
}

make_gc_rt_arg <- function(ctx, mode, prefix) {
  if (mode == "none") return("NULL")
  if (mode == "file") {
    f <- file.path(ctx$td, paste0(prefix, ".txt"))
    writeLines(paste0(prefix, " data"), f)
    return(normalizePath(f))
  }
  if (mode == "dir") {
    d <- file.path(ctx$td, paste0(prefix, "_dir"))
    dir.create(d)
    f <- file.path(d, paste0(prefix, "_G1000.txt"))
    writeLines(paste0(prefix, " data"), f)
    return(normalizePath(d))
  }
  stop("bad mode: ", mode)
}

run_scenario <- function(name, gender, chrom_spec, genome, purity_arg,
                         ploidy_arg, penalty_arg, expected_chroms,
                         expected_genome, expected_gender,
                         expected_rho, expected_psi, expected_penalty,
                         bed_mode = "none", min_base_arg = "20",
                         min_map_arg = "35", min_counts_arg = "10",
                         gc_mode = "none", rt_mode = "none") {
  ctx <- new_scenario_ctx(name)
  on.exit(unlink(ctx$td, recursive = TRUE), add = TRUE)
  bed_arg <- "NULL"
  bed_file <- NULL
  if (bed_mode == "file") {
    bed_file <- file.path(ctx$td, "target.bed")
    writeLines("chr22\t0\t100", bed_file)
    bed_file <- normalizePath(bed_file)
    bed_arg <- bed_file
  }
  gc_arg <- make_gc_rt_arg(ctx, gc_mode, "gc")
  rt_arg <- make_gc_rt_arg(ctx, rt_mode, "rt")
  res <- invoke_ascat(
    ctx, gender = gender, chrom_spec = chrom_spec, genome = genome,
    purity_arg = purity_arg, ploidy_arg = ploidy_arg,
    penalty_arg = penalty_arg, bed_arg = bed_arg,
    min_base_arg = min_base_arg, min_map_arg = min_map_arg,
    min_counts_arg = min_counts_arg, gc_arg = gc_arg, rt_arg = rt_arg,
    threads = "4"
  )
  if (!is.null(res$status) && res$status != 0) {
    stop(sprintf("scenario %s failed (status %s):\n%s", name, res$status,
                 paste(res$output, collapse = "\n")))
  }
  rec <- read_calls(ctx)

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
                   paste0('-r "', ctx$ref_file, '"'),
                   paste(name, "additional_allelecounter_flags"))
  expect_identical(prep$nthreads, 4L, paste(name, "nthreads"))
  expect_identical(prep$seed, 42, paste(name, "prepareHTS seed 42"))
  for (spec in list(
    list(key = "min_base_qual", arg = min_base_arg),
    list(key = "min_map_qual", arg = min_map_arg),
    list(key = "minCounts", arg = min_counts_arg)
  )) {
    if (identical(spec$arg, "NULL")) {
      expect_true(!(spec$key %in% names(prep)),
                  paste(name, spec$key, "omitted when NULL"))
    } else {
      expect_identical(prep[[spec$key]], as.numeric(spec$arg),
                       paste(name, "prepareHTS", spec$key))
    }
  }
  if (is.null(bed_file)) {
    expect_true(!("BED_file" %in% names(prep)),
                paste(name, "BED_file omitted when NULL"))
  } else {
    expect_identical(prep$BED_file, bed_file,
                     paste(name, "prepareHTS BED_file"))
  }

  load <- get_call(rec, "loadData")
  expect_identical(load$genomeVersion, expected_genome,
                   paste(name, "loadData genomeVersion"))
  expect_identical(load$gender, expected_gender,
                   paste(name, "loadData gender"))

  correction <- get_calls(rec, "correctLogR")
  expect_gc <- gc_mode != "none"
  expect_rt <- rt_mode != "none"
  expected_plots <- paste0("pairX.before_correction.")
  if (expect_gc) {
    if (length(correction) != 1) {
      stop(sprintf("scenario %s: expected 1 correctLogR call, got %d",
                   name, length(correction)))
    }
    ca <- correction[[1]]$args
    if (gc_mode == "file") {
      expect_identical(ca$GCcontentfile, normalizePath(file.path(ctx$td, "gc.txt")),
                       paste(name, "correctLogR GC file"))
    } else {
      expect_identical(ca$GCcontentfile,
                       normalizePath(file.path(ctx$td, "gc_dir", "gc_G1000.txt")),
                       paste(name, "correctLogR GC dir file"))
    }
    if (expect_rt) {
      if (rt_mode == "file") {
        expect_identical(ca$replictimingfile,
                         normalizePath(file.path(ctx$td, "rt.txt")),
                         paste(name, "correctLogR RT file"))
      } else {
        expect_identical(ca$replictimingfile,
                         normalizePath(file.path(ctx$td, "rt_dir", "rt_G1000.txt")),
                         paste(name, "correctLogR RT dir file"))
      }
      expected_plots <- c(expected_plots, "pairX.after_correction_gc_rt.")
    } else {
      expect_true(is.null(ca$replictimingfile),
                  paste(name, "correctLogR RT NULL"))
      expected_plots <- c(expected_plots, "pairX.after_correction_gc.")
    }
    for (p in expected_plots) {
      if (!file.exists(file.path(ctx$td, paste0(p, "raw.png")))) {
        stop(sprintf("scenario %s missing plot prefix %s", name, p))
      }
    }
  } else {
    expect_true(length(correction) == 0,
                paste(name, "correctLogR omitted without GC"))
    expect_true(file.exists(file.path(ctx$td, "pairX.before_correction.raw.png")),
                paste(name, "before-correction plot"))
  }
  plots <- vapply(get_calls(rec, "plotRawData"),
                  function(x) x$args$img.prefix, character(1))
  expect_identical(plots, expected_plots, paste(name, "plotRawData prefixes"))

  aspcf <- get_call(rec, "aspcf")
  expect_identical(aspcf$seed, 42, paste(name, "aspcf seed 42"))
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
    f <- file.path(ctx$td, paste0("pairX.", suffix))
    if (!file.exists(f) || file.info(f)$size <= 0) {
      stop(sprintf("scenario %s did not write %s", name, f))
    }
  }
  cnvs <- read.delim(file.path(ctx$td, "pairX.cnvs.txt"), check.names = FALSE)
  if (ncol(cnvs) != 5 || nrow(cnvs) != 1) {
    stop(sprintf("scenario %s cnvs shape wrong: %dx%d", name, nrow(cnvs), ncol(cnvs)))
  }
  summary <- read.delim(file.path(ctx$td, "pairX.purityploidy.txt"), check.names = FALSE)
  if (nrow(summary) != 1 || ncol(summary) != 2 ||
      !isTRUE(all.equal(as.numeric(summary[1, "AberrantCellFraction"]), 0.3)) ||
      !isTRUE(all.equal(as.numeric(summary[1, "Ploidy"]), 2.0))) {
    stop(sprintf("scenario %s purityploidy values/shape wrong", name))
  }
  cat(sprintf("  PASS scenario %s\n", name))
}

expect_failure <- function(name, pattern, mutate = NULL, ...) {
  ctx <- new_scenario_ctx(name)
  on.exit(unlink(ctx$td, recursive = TRUE), add = TRUE)
  extra <- list(...)
  if (!is.null(mutate)) extra <- mutate(ctx, extra)
  res <- do.call(invoke_ascat, c(list(ctx = ctx), extra))
  if (is.null(res$status) || res$status == 0) {
    stop(sprintf("failure scenario %s unexpectedly succeeded", name))
  }
  text <- paste(res$output, collapse = "\n")
  if (!grepl(pattern, text, fixed = TRUE)) {
    stop(sprintf("failure scenario %s missing diagnostic [%s]:\n%s",
                 name, pattern, text))
  }
  cat(sprintf("  PASS failure %s\n", name))
}

run_scenario(
  "xx_hg38_both_null",
  gender = "XX", chrom_spec = "c(1:22, 'X')", genome = "hg38",
  purity_arg = "NULL", ploidy_arg = "NULL", penalty_arg = "70",
  expected_chroms = c(as.character(1:22), "X"),
  expected_genome = "hg38", expected_gender = "XX",
  expected_rho = NULL, expected_psi = NULL, expected_penalty = 70,
  bed_mode = "file"
)
run_scenario(
  "xy_hg19_both_set",
  gender = "XY", chrom_spec = "c(1:22, 'X', 'Y')", genome = "hg19",
  purity_arg = "0.4", ploidy_arg = "2.1", penalty_arg = "65",
  expected_chroms = c(as.character(1:22), "X", "Y"),
  expected_genome = "hg19", expected_gender = "XY",
  expected_rho = 0.4, expected_psi = 2.1, expected_penalty = 65,
  min_base_arg = "30", min_map_arg = "40", min_counts_arg = "5"
)
run_scenario(
  "xy_purity_only_penalty_null",
  gender = "XY", chrom_spec = "c(1:22, 'X', 'Y')", genome = "hg38",
  purity_arg = "0.35", ploidy_arg = "NULL", penalty_arg = "NULL",
  expected_chroms = c(as.character(1:22), "X", "Y"),
  expected_genome = "hg38", expected_gender = "XY",
  expected_rho = 0.35, expected_psi = NULL, expected_penalty = NULL,
  min_base_arg = "NULL", min_map_arg = "NULL", min_counts_arg = "NULL"
)
run_scenario(
  "xx_ploidy_only",
  gender = "XX", chrom_spec = "c(1:22, 'X')", genome = "hg38",
  purity_arg = "NULL", ploidy_arg = "2.4", penalty_arg = "70",
  expected_chroms = c(as.character(1:22), "X"),
  expected_genome = "hg38", expected_gender = "XX",
  expected_rho = NULL, expected_psi = 2.4, expected_penalty = 70,
  gc_mode = "file"
)
run_scenario(
  "unset_gender_chroms_genome",
  gender = "NULL", chrom_spec = "NULL", genome = "NULL",
  purity_arg = "NULL", ploidy_arg = "NULL", penalty_arg = "70",
  expected_chroms = NULL, expected_genome = "hg38",
  expected_gender = "NULL", expected_rho = NULL, expected_psi = NULL,
  expected_penalty = 70,
  gc_mode = "dir", rt_mode = "file"
)
run_scenario(
  "gc_dir_rt_dir_both",
  gender = "XY", chrom_spec = "c(1:22, 'X', 'Y')", genome = "hg38",
  purity_arg = "NULL", ploidy_arg = "NULL", penalty_arg = "70",
  expected_chroms = c(as.character(1:22), "X", "Y"),
  expected_genome = "hg38", expected_gender = "XY",
  expected_rho = NULL, expected_psi = NULL, expected_penalty = 70,
  gc_mode = "dir", rt_mode = "dir"
)

expect_failure(
  "bed_missing", "BED_file does not exist",
  mutate = function(ctx, extra) {
    extra$bed_arg <- file.path(ctx$td, "missing.bed"); extra
  }
)
expect_failure(
  "bed_empty", "BED_file is empty",
  mutate = function(ctx, extra) {
    f <- file.path(ctx$td, "empty.bed"); file.create(f)
    extra$bed_arg <- f; extra
  }
)
expect_failure(
  "bad_min_base_qual", "invalid min_base_qual value: abc",
  min_base_arg = "abc"
)
expect_failure(
  "negative_min_counts", "invalid minCounts value: -1",
  min_counts_arg = "-1"
)
expect_failure(
  "gc_missing", "gc_input must be a file or folder containing one file",
  mutate = function(ctx, extra) {
    extra$gc_arg <- file.path(ctx$td, "missing_gc.txt"); extra
  }
)
expect_failure(
  "gc_multi", "A single gc_input should be provided!",
  mutate = function(ctx, extra) {
    d <- file.path(ctx$td, "gc_multi"); dir.create(d)
    writeLines("a", file.path(d, "a.txt")); writeLines("b", file.path(d, "b.txt"))
    extra$gc_arg <- d; extra
  }
)
expect_failure(
  "rt_missing", "rt_input must be a file or folder containing one file",
  mutate = function(ctx, extra) {
    gc <- file.path(ctx$td, "gc.txt"); writeLines("gc", gc)
    extra$gc_arg <- gc; extra$rt_arg <- file.path(ctx$td, "missing_rt.txt"); extra
  }
)
expect_failure(
  "rt_multi", "A single rt_input should be provided!",
  mutate = function(ctx, extra) {
    gc <- file.path(ctx$td, "gc.txt"); writeLines("gc", gc)
    d <- file.path(ctx$td, "rt_multi"); dir.create(d)
    writeLines("a", file.path(d, "a.txt")); writeLines("b", file.path(d, "b.txt"))
    extra$gc_arg <- gc; extra$rt_arg <- d; extra
  }
)
expect_failure(
  "rt_without_gc", "rt_input requires gc_input",
  mutate = function(ctx, extra) {
    rt <- file.path(ctx$td, "rt.txt"); writeLines("rt", rt)
    extra$rt_arg <- rt; extra
  }
)
expect_failure(
  "invalid_chrom_names", "invalid chrom_names token: bad chrom",
  chrom_spec = "c(1:22, 'bad chrom')"
)
cat(sprintf("  ascat_run.R mock branch tests PASS (%d scenarios)\n",
            6 + 10))

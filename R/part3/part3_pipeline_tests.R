# =============================================================================
# R/part3/part3_pipeline_tests.R
#
# End-to-end tests of the Part 3 analysis pipeline on the 12 existing
# local_test files (results/part3/local_test/). No HPC access is needed and
# no formal results are created.
#
# All experiments run on COPIES of the 12 files inside a temporary folder; the
# originals are only read (their MD5 sums are checked before and after).
#
# Run from the PROJECT ROOT:
#   source("R/part3/part3_pipeline_tests.R")
# or:  Rscript --vanilla R/part3/part3_pipeline_tests.R
# =============================================================================

if (!file.exists("R/part3/part3_analysis.R")) {
  stop("Cannot find R/part3/part3_analysis.R. Set the working directory to the ",
       "project root. Current: ", getwd())
}
P3_NO_MAIN <- TRUE
source("R/part3/part3_analysis.R")     # also sources part3_model.R and part3_params.R

cat("R version:", R.version.string, "\n\n")

# ---- tiny test framework ------------------------------------------------------

state <- new.env()
state$passed <- character(0)
state$failed <- character(0)

run_test <- function(name, f) {
  ok <- tryCatch({ f(); TRUE }, error = function(e) {
    cat("  FAIL:", name, "\n        ", conditionMessage(e), "\n")
    FALSE
  })
  if (ok) {
    cat("  PASS:", name, "\n")
    state$passed <- c(state$passed, name)
  } else {
    state$failed <- c(state$failed, name)
  }
}

expect_error <- function(f) {
  failed <- tryCatch({ f(); FALSE }, error = function(e) TRUE)
  if (!failed) stop("expected an error but none occurred")
}

is_pdf <- function(path) {
  file.exists(path) && file.size(path) > 1000 &&
    identical(rawToChar(readBin(path, "raw", 4)), "%PDF")
}

# ---- set-up: copy the 12 local files into a temporary folder ------------------

src_dir <- P3_MODES$local_test$out_dir
src_files <- list.files(src_dir, pattern = p3_result_pattern("local_test"), full.names = TRUE)
md5_before <- tools::md5sum(src_files)
formal_dirs <- vapply(P3_MODES[c("planA", "planB")], function(m) m$out_dir, character(1))
formal_existed_before <- dir.exists(formal_dirs)

work <- file.path(tempdir(), "p3_pipeline_test")
unlink(work, recursive = TRUE)
fresh_copy <- function(name) {
  d <- file.path(work, name)
  unlink(d, recursive = TRUE)
  dir.create(d, recursive = TRUE)
  file.copy(src_files, d)
  d
}

cat("==== Pipeline tests ====\n")
cat("Source folder:", src_dir, "| files found:", length(src_files), "\n")

sm_full <- NULL

run_test("1 exactly 12 local_test files exist", function() {
  stopifnot(length(src_files) == 12)
})

run_test("2 full analysis: 36 records, 9 per s, valid RDA and PDF", function() {
  d <- fresh_copy("full")
  out <- file.path(work, "out_full")
  sm <- p3_analyse("local_test", in_dir = d, out_dir = out, verbose = FALSE)
  sm_full <<- sm
  stopifnot(nrow(sm$runs) == 36,
            identical(sum(sm$by_s$n_total), 36L),
            all(sm$by_s$n_total == 9),
            all(sm$by_s$n_jobs == 3),
            nrow(sm$missing_blocks) == 0,
            length(sm$complete_jobs) == 3,
            all(sm$by_s$n_fixation + sm$by_s$n_extinction + sm$by_s$n_censored == 9),
            !sm$is_formal,
            grepl("LOCAL TEST", sm$label),
            is_pdf(file.path(out, "part3_figure_local_test.pdf")))
  e <- new.env()
  load(file.path(out, "part3_summary_local_test.rda"), envir = e)
  stopifnot(identical(e$p3_summary$by_s, sm$by_s), !e$p3_summary$is_formal)
})

run_test("3 figure can be redrawn from the saved summary alone", function() {
  stopifnot(!is.null(sm_full))
  pdf_file <- file.path(work, "redraw.pdf")
  p3_plot_summary(sm_full, pdf_file)
  stopifnot(is_pdf(pdf_file))
})

run_test("4 excluding one file gives the correct smaller sample; restoring restores", function() {
  stopifnot(!is.null(sm_full))
  d <- fresh_copy("partial")
  target <- basename(p3_block_file(p3_get_config("local_test", 2), 3))   # job 2, s_index 3
  stopifnot(file.exists(file.path(d, target)))
  held <- file.path(work, paste0("held_", target))
  stopifnot(file.rename(file.path(d, target), held))

  sm2 <- p3_analyse("local_test", in_dir = d, out_dir = file.path(work, "out_partial"),
                    verbose = FALSE)
  stopifnot(nrow(sm2$runs) == 33,
            identical(as.integer(sm2$by_s$n_total), c(9L, 9L, 6L, 9L)),
            identical(as.integer(sm2$by_s$n_jobs), c(3L, 3L, 2L, 3L)),
            nrow(sm2$missing_blocks) == 1,
            sm2$missing_blocks$job == 2, sm2$missing_blocks$s_index == 3,
            length(sm2$complete_jobs) == 2,
            is_pdf(file.path(work, "out_partial", "part3_figure_local_test.pdf")))

  stopifnot(file.rename(held, file.path(d, target)))
  sm3 <- p3_analyse("local_test", in_dir = d, out_dir = file.path(work, "out_restored"),
                    verbose = FALSE)
  stopifnot(identical(sm3$by_s, sm_full$by_s),
            identical(sm3$runs, sm_full$runs),
            nrow(sm3$missing_blocks) == 0)
})

run_test("5 a whole missing parameter group (all s_index 4) does not crash", function() {
  d <- fresh_copy("no_s4")
  unlink(list.files(d, pattern = "_sidx4\\.rds$", full.names = TRUE))
  sm <- p3_analyse("local_test", in_dir = d, out_dir = file.path(work, "out_no_s4"),
                   verbose = FALSE)
  stopifnot(nrow(sm$runs) == 27,
            identical(as.integer(sm$by_s$n_total), c(9L, 9L, 9L, 0L)),
            is.na(sm$by_s$p_fix[4]),
            nrow(sm$missing_blocks) == 3,
            is_pdf(file.path(work, "out_no_s4", "part3_figure_local_test.pdf")))
})

run_test("6 groups with zero fixations / extinctions are plotted gracefully", function() {
  stopifnot(!is.null(sm_full))
  sm <- sm_full
  sm$fix_times <- lapply(sm$fix_times, function(x) numeric(0))
  f1 <- file.path(work, "no_fixations.pdf")
  p3_plot_summary(sm, f1)
  stopifnot(is_pdf(f1))
  sm$survival <- lapply(sm$survival, function(x) data.frame(time = 0, surv = 1))
  f2 <- file.path(work, "no_extinctions.pdf")
  p3_plot_summary(sm, f2)
  stopifnot(is_pdf(f2))
})

run_test("7 local files cannot be labelled as smoke/planA/planB results", function() {
  d <- fresh_copy("mislabel")
  # a) analysing the local copy under another source finds no matching files
  for (src in c("smoke", "planA", "planB")) {
    expect_error(function() p3_load_results(src, in_dir = d))
  }
  # b) renaming a local file to look like a planA file is caught by its metadata
  fake <- file.path(work, "fake_planA")
  dir.create(fake)
  file.copy(file.path(d, "local_test_J100_job001_sidx1.rds"),
            file.path(fake, "planA_J100_job001_sidx1.rds"))
  expect_error(function() p3_load_results("planA", in_dir = fake))
  # c) the default formal folders were not created by these tests
  stopifnot(identical(unname(dir.exists(formal_dirs)), unname(formal_existed_before)))
  # d) a local summary is never marked formal
  stopifnot(!sm_full$is_formal, !identical(sm_full$label, "Plan A HPC results"))
})

run_test("8 duplicate run identifiers are detected", function() {
  stopifnot(!is.null(sm_full))
  runs <- sm_full$runs
  expect_error(function() p3_check_duplicates(rbind(runs, runs[1, ])))
  stopifnot(isTRUE(p3_check_duplicates(runs)))
  # a duplicated block file under a different valid name is rejected
  d <- fresh_copy("dup_file")
  file.copy(file.path(d, "local_test_J100_job001_sidx1.rds"),
            file.path(d, "local_test_J100_job001_sidx2.rds"), overwrite = TRUE)
  expect_error(function() p3_load_results("local_test", in_dir = d))
})

run_test("9 inconsistent or tampered files are rejected", function() {
  d <- fresh_copy("tamper")
  f <- file.path(d, "local_test_J100_job002_sidx2.rds")
  b <- readRDS(f)
  b$runs$fixed[1] <- 1L - b$runs$fixed[1]            # flag no longer matches status
  saveRDS(b, f)
  expect_error(function() p3_load_results("local_test", in_dir = d))

  d2 <- fresh_copy("tamper_meta")
  f2 <- file.path(d2, "local_test_J100_job001_sidx1.rds")
  b2 <- readRDS(f2)
  b2$meta$max_generations <- 123                     # configuration mismatch
  saveRDS(b2, f2)
  expect_error(function() p3_load_results("local_test", in_dir = d2))

  d3 <- fresh_copy("tamper_md5")
  f3 <- file.path(d3, "local_test_J100_job003_sidx4.rds")
  b3 <- readRDS(f3)
  b3$meta$md5_model <- "0000"                        # mixed code versions
  saveRDS(b3, f3)
  expect_error(function() p3_load_results("local_test", in_dir = d3))
})

run_test("10 leftover temporary files are ignored but reported", function() {
  d <- fresh_copy("tmpfile")
  writeLines("partial", file.path(d, ".tmp_local_test_J100_job001_sidx1.rds_123"))
  sm <- p3_analyse("local_test", in_dir = d, out_dir = file.path(work, "out_tmp"),
                   verbose = FALSE)
  stopifnot(nrow(sm$runs) == 36, any(grepl("Ignored", sm$notes)))
})

run_test("11 censoring is never treated as extinction", function() {
  e0 <- p3_fix_estimates(10, 90, 0)
  stopifnot(e0$n_total == 100, abs(e0$p_fix - 0.10) < 1e-12,
            e0$ci_lower < 0.10, e0$ci_upper > 0.10)
  e1 <- p3_fix_estimates(10, 80, 10)
  stopifnot(is.na(e1$p_fix),
            abs(e1$p_lower_bound - 0.10) < 1e-12,
            abs(e1$p_upper_bound - 0.20) < 1e-12,
            abs(e1$p_fix_resolved - 10 / 90) < 1e-12,
            e1$ci_lower < 0.10, e1$ci_upper > 0.20)
  e2 <- p3_fix_estimates(0, 0, 0)
  stopifnot(e2$n_total == 0, is.na(e2$p_fix))
})

run_test("12 persistence curve: fixation is not extinction", function() {
  cv <- p3_km_persistence(c(1, 2, 5, 10), c("extinction", "extinction", "fixation", "censored"))
  stopifnot(identical(cv$time, c(0, 1, 2)),
            all(abs(cv$surv - c(1, 0.75, 0.5)) < 1e-12))
  cv2 <- p3_km_persistence(c(3, 4, 5), c("fixation", "fixation", "fixation"))
  stopifnot(nrow(cv2) == 1, cv2$surv == 1)
  cv3 <- p3_km_persistence(c(1, 2, 3), c("extinction", "extinction", "extinction"))
  stopifnot(abs(utils::tail(cv3$surv, 1)) < 1e-12)
  cv4 <- p3_km_persistence(numeric(0), character(0))
  stopifnot(nrow(cv4) == 0)
})

run_test("13 original local_test files were not modified", function() {
  md5_after <- tools::md5sum(src_files)
  stopifnot(identical(unname(md5_before), unname(md5_after)),
            length(list.files(src_dir, all.files = TRUE, no.. = TRUE)) == 12)
})

# ---- summary ------------------------------------------------------------------

unlink(work, recursive = TRUE)
cat("\n==== Pipeline test summary ====\n")
cat("Passed:", length(state$passed), "| Failed:", length(state$failed), "\n")
if (length(state$failed) > 0) {
  stop("Some pipeline tests failed: ", paste(state$failed, collapse = "; "))
}

# All tests passed: make the real local-test summary and figure for inspection.
cat("\nAll pipeline tests passed. Analysing the real local_test folder:\n")
p3_analyse("local_test")
cat("\nCheck the PDF: results/part3/analysis/local_test/part3_figure_local_test.pdf\n")

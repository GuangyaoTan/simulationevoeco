# =============================================================================
# R/part3/part3_analysis.R
#
# Reads the saved blocks of ONE explicitly selected data source, validates
# them, summarises them and draws the three-panel results figure.
# Base R only (plus the base packages grDevices, graphics, stats, tools).
#
# Usage, from the PROJECT ROOT:
#   Rscript --vanilla R/part3/part3_analysis.R <local_test|smoke|planA|planB>
# From the RStudio console:
#   P3_NO_MAIN <- TRUE; source("R/part3/part3_analysis.R")
#   p3_analyse("local_test")
#
# Outputs (one folder per source, so sources can never mix):
#   results/part3/analysis/<source>/part3_summary_<source>.rda  (object p3_summary)
#   results/part3/analysis/<source>/part3_figure_<source>.pdf
#
# Safety rules:
#   - Only files named "<source>_J..._job..._sidx....rds" are read. Any other
#     file in the folder (e.g. a leftover .tmp_ file) is ignored and reported.
#   - Every block is validated against the CURRENT configuration for that
#     source (part3_params.R). Any problem stops the analysis and lists all
#     problems; nothing is silently dropped.
#   - smoke/planA/planB blocks must record a PBS_JOBID.
#   - Duplicate run identifiers stop the analysis.
#   - Censored runs are never counted as extinctions: when any run in a group
#     is censored, the unconditional fixation probability is reported only as
#     lower/upper bounds (censored runs all extinct / all fixed).
# =============================================================================

if (!file.exists("R/part3/part3_model.R") || !file.exists("R/part3/part3_params.R")) {
  stop("Cannot find R/part3/part3_model.R and R/part3/part3_params.R. Set the ",
       "working directory to the project root. Current: ", getwd(), call. = FALSE)
}
source("R/part3/part3_model.R")
source("R/part3/part3_params.R")

P3_STATUSES <- c("extinction", "fixation", "censored")
P3_REQUIRED_META_FIELDS <- c("mode", "formal", "job", "J", "s", "s_index", "n_reps",
                             "nu_burn", "burn_in_generations", "max_generations",
                             "seed_burn", "seed_block", "n_fixation",
                             "n_extinction", "n_censored", "resident_richness",
                             "pbs_jobid", "r_version", "md5_model", "md5_params")


# -----------------------------------------------------------------------------
# Small helpers
# -----------------------------------------------------------------------------

p3_result_pattern <- function(source) {
  paste0("^", source, "_J[0-9]+_job[0-9]{3}_sidx[0-9]+\\.rds$")
}

# TRUE if any element is TRUE or NA (NA always counts as a problem).
p3_any_bad <- function(x) {
  anyNA(x) || any(x)
}

p3_check_duplicates <- function(runs) {
  dup <- duplicated(runs$run_id)
  if (any(dup)) {
    ids <- unique(runs$run_id[dup])
    stop("Duplicate run identifiers found (", length(ids), "), e.g.: ",
         paste(utils::head(ids, 5), collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

# Fixation probability estimates that treat censoring explicitly.
#   p_fix            unconditional estimate (only when nothing is censored)
#   ci_lower/upper   Wilson 95% interval; with censoring, the lower limit of the
#                    "censored = extinct" bound and the upper limit of the
#                    "censored = fixed" bound
#   p_lower_bound    n_fix / n_total
#   p_upper_bound    (n_fix + n_censored) / n_total
#   p_fix_resolved   n_fix / (n_fix + n_ext): conditional on resolution only
p3_fix_estimates <- function(n_fix, n_ext, n_cens, conf = 0.95) {
  n <- n_fix + n_ext + n_cens
  if (n == 0) {
    return(data.frame(n_total = 0L, p_fix = NA_real_, ci_lower = NA_real_,
                      ci_upper = NA_real_, p_lower_bound = NA_real_,
                      p_upper_bound = NA_real_, p_fix_resolved = NA_real_))
  }
  w_low <- p3_wilson_ci(n_fix, n, conf)
  w_high <- p3_wilson_ci(n_fix + n_cens, n, conf)
  data.frame(n_total = as.integer(n),
             p_fix = if (n_cens == 0) n_fix / n else NA_real_,
             ci_lower = unname(w_low["lower"]),
             ci_upper = if (n_cens == 0) unname(w_low["upper"]) else unname(w_high["upper"]),
             p_lower_bound = n_fix / n,
             p_upper_bound = (n_fix + n_cens) / n,
             p_fix_resolved = if (n_fix + n_ext > 0) n_fix / (n_fix + n_ext) else NA_real_)
}

# Kaplan-Meier curve for "invader still present".
# Event = extinction. Fixed invaders are never extinct (at risk forever).
# Censored runs leave the risk set after their censoring time.
# Returns data.frame(time, surv) starting at (0, 1).
p3_km_persistence <- function(time, status) {
  if (length(time) == 0) return(data.frame(time = numeric(0), surv = numeric(0)))
  ext <- time[status == "extinction"]
  if (length(ext) == 0) return(data.frame(time = 0, surv = 1))
  t_exit <- ifelse(status == "fixation", Inf, time)
  ev <- sort(unique(ext))
  d <- tabulate(match(ext, ev), nbins = length(ev))
  n_risk <- length(time) - findInterval(ev, sort(t_exit), left.open = TRUE)
  data.frame(time = c(0, ev), surv = c(1, cumprod(1 - d / n_risk)))
}


# -----------------------------------------------------------------------------
# Validation of one block
# -----------------------------------------------------------------------------

p3_validate_block <- function(path, block, source) {
  f <- basename(path)
  problems <- character(0)
  add <- function(...) problems <<- c(problems, paste0(f, ": ", ...))

  if (!is.list(block) || is.null(block$meta) || is.null(block$runs) ||
      is.null(block$resident)) {
    add("missing meta, runs or resident component")
    return(problems)
  }
  m <- block$meta
  r <- block$runs
  miss_meta <- setdiff(P3_REQUIRED_META_FIELDS, names(m))
  if (length(miss_meta)) {
    add("missing metadata fields: ", paste(miss_meta, collapse = ", "))
    return(problems)
  }
  if (!is.data.frame(r)) {
    add("runs is not a data.frame")
    return(problems)
  }
  miss_fields <- setdiff(P3_REQUIRED_RUN_FIELDS, names(r))
  if (length(miss_fields)) {
    add("missing run fields: ", paste(miss_fields, collapse = ", "))
    return(problems)
  }
  if (!identical(m$mode, source)) {
    add("metadata mode '", m$mode, "' is not the selected source '", source, "'")
    return(problems)
  }
  cfg <- tryCatch(p3_get_config(source, m$job), error = function(e) NULL)
  if (is.null(cfg)) {
    add("job ", m$job, " is not allowed for source '", source, "'")
    return(problems)
  }
  k <- as.integer(m$s_index)
  if (length(k) != 1 || is.na(k) || k < 1 || k > length(cfg$s_values)) {
    add("invalid s_index")
    return(problems)
  }

  expected_name <- basename(p3_block_file(cfg, k))
  if (f != expected_name) add("file name does not match its metadata (expected ", expected_name, ")")

  checks <- c(formal = identical(isTRUE(m$formal), isTRUE(cfg$formal)),
              J = isTRUE(all.equal(m$J, cfg$J)),
              s = isTRUE(all.equal(m$s, cfg$s_values[k])),
              n_reps = isTRUE(all.equal(m$n_reps, cfg$n_reps)),
              nu_burn = isTRUE(all.equal(m$nu_burn, cfg$nu_burn)),
              burn_in_generations = isTRUE(all.equal(m$burn_in_generations, cfg$burn_in_generations)),
              max_generations = isTRUE(all.equal(m$max_generations, cfg$max_generations)),
              seed_burn = identical(as.integer(m$seed_burn), cfg$seed_burn),
              seed_block = identical(as.integer(m$seed_block), cfg$seed_blocks[k]))
  if (!all(checks)) {
    add("metadata differs from the current configuration in: ",
        paste(names(checks)[!checks], collapse = ", "))
  }
  if (isTRUE(cfg$requires_pbs) && !(is.character(m$pbs_jobid) && nzchar(m$pbs_jobid))) {
    add("no PBS_JOBID recorded, so this was not produced by a PBS job")
  }

  if (nrow(r) != m$n_reps) add("contains ", nrow(r), " records but n_reps = ", m$n_reps)
  if (p3_any_bad(r$mode != source) || p3_any_bad(r$job != m$job) ||
      p3_any_bad(r$s_index != k) || p3_any_bad(abs(r$s - m$s) > 1e-12) ||
      p3_any_bad(r$J != m$J)) {
    add("records disagree with the block metadata")
  }
  st <- r$status
  if (p3_any_bad(!(st %in% P3_STATUSES))) add("unknown status values")
  if (sum(st == "fixation") != m$n_fixation || sum(st == "extinction") != m$n_extinction ||
      sum(st == "censored") != m$n_censored) {
    add("status counts disagree with the metadata counts")
  }
  if (p3_any_bad(r$fixed != as.integer(st == "fixation")) ||
      p3_any_bad(r$censored != (st == "censored"))) {
    add("fixed/censored flags are inconsistent with status")
  }
  Jn <- m$J
  max_steps <- ceiling(m$max_generations * Jn / 2)
  if (p3_any_bad(r$final_invader_n[st == "fixation"] != Jn) ||
      p3_any_bad(r$final_invader_n[st == "extinction"] != 0)) {
    add("absorbing states are inconsistent with final invader abundance")
  }
  cz <- st == "censored"
  if (any(cz, na.rm = TRUE) &&
      (p3_any_bad(r$time_steps[cz] != max_steps) ||
       p3_any_bad(r$final_invader_n[cz] <= 0 | r$final_invader_n[cz] >= Jn))) {
    add("censored records are inconsistent")
  }
  if (p3_any_bad(r$time_steps < 0 | r$time_steps > max_steps)) add("time_steps out of range")
  if (p3_any_bad(abs(r$time_generations - r$time_steps / (Jn / 2)) > 1e-9)) {
    add("time_generations inconsistent with time_steps")
  }
  if (anyDuplicated(r$rep) || !setequal(r$rep, seq_len(m$n_reps))) {
    add("replicate numbers are not exactly 1..n_reps")
  }
  expected_ids <- p3_run_id(source, Jn, m$job, k, r$rep)
  if (!identical(as.character(r$run_id), expected_ids)) {
    add("run_id values do not match the expected identifiers")
  }
  problems
}


# -----------------------------------------------------------------------------
# Loading
# -----------------------------------------------------------------------------

p3_load_results <- function(source, in_dir = NULL) {
  if (length(source) != 1 || !(source %in% names(P3_MODES))) {
    stop("source must be one of: ", paste(names(P3_MODES), collapse = ", "), call. = FALSE)
  }
  if (is.null(in_dir)) in_dir <- P3_MODES[[source]]$out_dir
  if (!dir.exists(in_dir)) stop("Result directory not found: ", in_dir, call. = FALSE)

  all_files <- list.files(in_dir, all.files = TRUE, no.. = TRUE)
  files <- sort(all_files[grepl(p3_result_pattern(source), all_files)])
  other <- setdiff(all_files, files)
  notes <- character(0)
  if (length(other)) {
    notes <- c(notes, paste0("Ignored ", length(other), " file(s) not belonging to source '",
                             source, "': ", paste(other, collapse = ", ")))
  }
  if (length(files) == 0) {
    stop("No result files for source '", source, "' in ", in_dir,
         if (length(other)) paste0(" (other files present: ", paste(other, collapse = ", "), ")"),
         call. = FALSE)
  }

  problems <- character(0)
  blocks <- list()
  for (f in files) {
    path <- file.path(in_dir, f)
    b <- tryCatch(readRDS(path), error = function(e) NULL)
    if (is.null(b)) {
      problems <- c(problems, paste0(f, ": cannot be read"))
      next
    }
    pr <- p3_validate_block(path, b, source)
    problems <- c(problems, pr)
    if (length(pr) == 0) blocks[[f]] <- b
  }
  if (length(problems)) {
    stop("Validation failed with ", length(problems), " problem(s); nothing was analysed:\n  ",
         paste(problems, collapse = "\n  "), call. = FALSE)
  }

  runs <- do.call(rbind, lapply(blocks, function(b) b$runs))
  rownames(runs) <- NULL
  p3_check_duplicates(runs)

  meta <- do.call(rbind, lapply(names(blocks), function(f) {
    m <- blocks[[f]]$meta
    data.frame(file = f, job = as.integer(m$job), s_index = as.integer(m$s_index),
               s = m$s, n = nrow(blocks[[f]]$runs), n_fixation = m$n_fixation,
               n_extinction = m$n_extinction, n_censored = m$n_censored,
               resident_richness = m$resident_richness,
               pbs_jobid = as.character(m$pbs_jobid), r_version = m$r_version,
               md5_model = m$md5_model, md5_params = m$md5_params,
               stringsAsFactors = FALSE)
  }))
  rownames(meta) <- NULL

  if (length(unique(meta$md5_model)) > 1 || length(unique(meta$md5_params)) > 1) {
    stop("Result files were produced by different versions of part3_model.R or ",
         "part3_params.R; they cannot be combined", call. = FALSE)
  }
  current_md5 <- unname(tools::md5sum(c("R/part3/part3_model.R", "R/part3/part3_params.R")))
  if (meta$md5_model[1] != current_md5[1] || meta$md5_params[1] != current_md5[2]) {
    notes <- c(notes, "Code MD5 in the results differs from the current local part3_model.R/part3_params.R")
  }
  if (length(unique(meta$r_version)) > 1) {
    notes <- c(notes, paste0("Results come from several R versions: ",
                             paste(unique(meta$r_version), collapse = "; ")))
  }

  # All blocks of one job must share the same burn-in community.
  for (j in unique(meta$job)) {
    res <- lapply(blocks[meta$file[meta$job == j]], function(b) as.integer(b$resident))
    if (!all(vapply(res, identical, logical(1), res[[1]]))) {
      stop("Blocks of job ", j, " have different burn-in communities", call. = FALSE)
    }
  }

  list(source = source, in_dir = in_dir, files = files, runs = runs, meta = meta,
       notes = notes)
}


# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

p3_build_summary <- function(loaded) {
  source <- loaded$source
  mode_cfg <- P3_MODES[[source]]
  svals <- P3_COMMON$s_values
  J <- P3_COMMON$J
  runs <- loaded$runs
  max_gen <- if (!is.null(mode_cfg$max_generations)) mode_cfg$max_generations else P3_COMMON$max_generations

  by_s <- do.call(rbind, lapply(seq_along(svals), function(k) {
    r <- runs[runs$s_index == k, , drop = FALSE]
    nf <- sum(r$status == "fixation")
    ne <- sum(r$status == "extinction")
    nc <- sum(r$status == "censored")
    est <- p3_fix_estimates(nf, ne, nc)
    exact <- p3_exact_pfix(J, svals[k])
    ok <- est$n_total > 0 && nc == 0
    cbind(data.frame(s_index = k, s = svals[k], n_jobs = length(unique(r$job)),
                     n_fixation = nf, n_extinction = ne, n_censored = nc),
          est,
          data.frame(exact_pfix = exact,
                     exact_in_ci = if (ok) exact >= est$ci_lower && exact <= est$ci_upper else NA,
                     z_vs_exact = if (ok) (est$p_fix - exact) / sqrt(exact * (1 - exact) / est$n_total) else NA_real_,
                     median_fix_time = if (nf > 0) median(r$time_generations[r$status == "fixation"]) else NA_real_))
  }))

  expected_jobs <- mode_cfg$job_range
  block_n <- matrix(0L, nrow = length(expected_jobs), ncol = length(svals),
                    dimnames = list(job = expected_jobs, s_index = seq_along(svals)))
  for (i in seq_len(nrow(loaded$meta))) {
    row <- as.character(loaded$meta$job[i])
    block_n[row, loaded$meta$s_index[i]] <- loaded$meta$n[i]
  }
  missing <- which(block_n == 0, arr.ind = TRUE)
  missing_blocks <- data.frame(job = expected_jobs[missing[, 1]],
                               s_index = as.integer(missing[, 2]),
                               s = svals[missing[, 2]])
  missing_blocks <- missing_blocks[order(missing_blocks$job, missing_blocks$s_index), , drop = FALSE]
  rownames(missing_blocks) <- NULL
  complete_jobs <- expected_jobs[rowSums(block_n > 0) == length(svals)]

  survival <- lapply(seq_along(svals), function(k) {
    r <- runs[runs$s_index == k, , drop = FALSE]
    p3_km_persistence(r$time_generations, r$status)
  })
  fix_times <- lapply(seq_along(svals), function(k) {
    r <- runs[runs$s_index == k & runs$status == "fixation", , drop = FALSE]
    r$time_generations
  })

  label <- switch(source,
                  local_test = "LOCAL TEST DATA - NOT HPC RESULTS",
                  smoke = "HPC SMOKE TEST - NOT FINAL RESULTS",
                  planA = "Plan A HPC results",
                  planB = "Plan B HPC results")

  list(source = source, is_formal = isTRUE(mode_cfg$formal), label = label,
       created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
       analysis_r_version = R.version.string,
       data_dir = loaded$in_dir, files = loaded$files,
       J = J, s_values = svals, max_generations = max_gen,
       n_reps_per_block = mode_cfg$n_reps,
       expected_jobs = expected_jobs, complete_jobs = complete_jobs,
       n_jobs_with_data = length(unique(loaded$meta$job)),
       by_s = by_s, block_n = block_n, missing_blocks = missing_blocks,
       resident_richness = unique(loaded$meta[, c("job", "resident_richness")]),
       survival = survival, fix_times = fix_times,
       runs = runs[, c("run_id", "job", "s_index", "s", "status", "time_generations")],
       code_md5 = c(model = loaded$meta$md5_model[1], params = loaded$meta$md5_params[1]),
       simulation_r_versions = unique(loaded$meta$r_version),
       notes = loaded$notes)
}


# -----------------------------------------------------------------------------
# Figure (drawn only from the summary object, so it can be remade from the RDA)
# -----------------------------------------------------------------------------

p3_plot_summary <- function(sm, pdf_file) {
  svals <- sm$s_values
  J <- sm$J
  bs <- sm$by_s
  maxg <- sm$max_generations
  base_cols <- c("grey35", "#56B4E9", "#E69F00", "#D55E00", "#009E73", "#CC79A7")
  cols <- rep(base_cols, length.out = length(svals))
  has <- bs$n_total > 0

  grDevices::pdf(pdf_file, width = 11, height = 4.4)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mfrow = c(1, 3), mar = c(4.5, 4.8, 2.5, 1), oma = c(0, 0, 3, 0),
      las = 1, cex.axis = 0.9, mgp = c(3.2, 0.7, 0))

  # ---- a) fixation probability vs s -----------------------------------------
  grid_s <- seq(min(svals), max(svals), length.out = 200)
  exact_grid <- vapply(grid_s, function(x) p3_exact_pfix(J, x), numeric(1))
  ymax <- max(c(exact_grid, bs$ci_upper[has], 1 / J), na.rm = TRUE) * 1.2
  xpad <- 0.08 * diff(range(svals))
  plot(NA, xlim = range(svals) + c(-xpad, xpad), ylim = c(0, ymax),
       xlab = expression(paste("Competitive advantage, ", italic(s))),
       ylab = "Probability of invader fixation")
  lines(grid_s, exact_grid, lwd = 1.5)
  abline(h = 1 / J, lty = 2, col = "grey50")
  for (i in seq_along(svals)) {
    if (!has[i]) {
      text(svals[i], 0, "no data", cex = 0.7, pos = 3, col = "grey40")
      next
    }
    if (bs$n_censored[i] == 0) {
      suppressWarnings(arrows(svals[i], bs$ci_lower[i], svals[i], bs$ci_upper[i],
                              angle = 90, code = 3, length = 0.04))
      points(svals[i], bs$p_fix[i], pch = 21, bg = cols[i], cex = 1.4)
    } else {
      segments(svals[i], bs$ci_lower[i], svals[i], bs$ci_upper[i], lwd = 3, col = cols[i])
      points(rep(svals[i], 2), c(bs$p_lower_bound[i], bs$p_upper_bound[i]),
             pch = c(25, 24), bg = cols[i])
    }
    text(svals[i], bs$ci_upper[i], paste0("n=", bs$n_total[i]), pos = 3, cex = 0.7)
  }
  leg <- c("Simulation (Wilson 95% CI)", "Exact death-first theory", "Neutral expectation 1/J")
  leg_pch <- c(21, NA, NA); leg_lty <- c(NA, 1, 2)
  if (any(bs$n_censored[has] > 0)) {
    leg <- c(leg, "Bounds (censored runs present)")
    leg_pch <- c(leg_pch, 24); leg_lty <- c(leg_lty, NA)
  }
  legend("topleft", legend = leg, pch = leg_pch, lty = leg_lty, pt.bg = "grey70",
         col = c("black", "black", "grey50", "black")[seq_along(leg)], bty = "n", cex = 0.8)
  title("a) Fixation probability", adj = 0, cex.main = 1.05)

  # ---- b) persistence (Kaplan-Meier, extinction = event) --------------------
  x_min <- 2 / J                         # one invasion step, in generations
  y_low <- 0.5 / max(c(bs$n_total, 2))   # half of the finest resolvable proportion
  plot(NA, log = "xy", xlim = c(x_min, maxg), ylim = c(y_low, 1),
       xlab = "Generations since introduction",
       ylab = "Proportion of runs with invader present")
  for (i in which(has)) {
    cv <- sm$survival[[i]]
    last <- utils::tail(cv$surv, 1)
    x <- c(x_min, cv$time[-1], maxg)
    y <- c(1, cv$surv[-1], last)
    lines(x, pmax(y, y_low), type = "s", col = cols[i], lwd = 2)
    segments(maxg * 0.3, bs$exact_pfix[i], maxg, bs$exact_pfix[i], lty = 3, col = cols[i])
    if (bs$n_censored[i] > 0) points(maxg, max(last, y_low), pch = 3, col = cols[i])
  }
  legend("bottomleft", legend = paste0("s = ", svals[has]), col = cols[has], lwd = 2,
         bty = "n", cex = 0.8)
  mtext("Dotted: exact fixation probability; curves at the bottom edge = 0",
        side = 3, line = 0.1, cex = 0.55, adj = 1)
  title("b) Invader persistence", adj = 0, cex.main = 1.05)

  # ---- c) time to fixation, conditional on success --------------------------
  all_t <- unlist(sm$fix_times)
  ytop <- if (length(all_t)) max(all_t) * 1.2 else 1
  plot(NA, xlim = c(0.5, length(svals) + 0.5), ylim = c(0, ytop), xaxt = "n",
       xlab = expression(paste("Competitive advantage, ", italic(s))),
       ylab = "Time to fixation (generations)")
  axis(1, at = seq_along(svals), labels = format(svals))
  for (i in seq_along(svals)) {
    ft <- sort(sm$fix_times[[i]])
    n_ft <- length(ft)
    if (n_ft > 0) {
      xs <- i + ((seq_len(n_ft) - 0.5) / n_ft - 0.5) * 0.4
      points(xs, ft, pch = 16, cex = 0.6, col = grDevices::adjustcolor(cols[i], 0.6))
      segments(i - 0.28, median(ft), i + 0.28, median(ft), lwd = 2.5)
    }
    text(i, ytop * 0.97, paste0("n = ", n_ft), cex = 0.75)
  }
  if (length(all_t) == 0) text(mean(c(1, length(svals))), ytop / 2, "No fixations observed", cex = 0.9)
  title("c) Time to fixation (successful invasions)", adj = 0, cex.main = 1.05)

  mtext(paste0(sm$label, "  |  J = ", J, "  |  jobs with data: ", sm$n_jobs_with_data,
               " of ", length(sm$expected_jobs)),
        outer = TRUE, line = 1.3, font = 2, col = if (sm$is_formal) "black" else "red3")
  mtext(paste0("Runs per s: ", paste(paste0(svals, ": ", bs$n_total), collapse = ";  "),
               "  |  censored: ", sum(bs$n_censored)),
        outer = TRUE, line = 0.2, cex = 0.7)
  invisible(pdf_file)
}


# -----------------------------------------------------------------------------
# Printing and main entry point
# -----------------------------------------------------------------------------

p3_print_summary <- function(sm) {
  cat("\n=====", sm$label, "=====\n")
  cat("Source:", sm$source, "| data folder:", sm$data_dir, "| files:", length(sm$files), "\n")
  cat("Jobs with data:", sm$n_jobs_with_data, "of", length(sm$expected_jobs),
      "| complete jobs:", length(sm$complete_jobs),
      "| missing blocks:", nrow(sm$missing_blocks), "\n")
  cols <- c("s", "n_jobs", "n_total", "n_fixation", "n_extinction", "n_censored",
            "p_fix", "ci_lower", "ci_upper", "exact_pfix", "exact_in_ci")
  out <- sm$by_s[, cols]
  num <- c("p_fix", "ci_lower", "ci_upper", "exact_pfix")
  out[num] <- lapply(out[num], function(x) round(x, 4))
  print(out, row.names = FALSE)
  if (any(sm$by_s$n_censored > 0)) {
    cat("NOTE: censored runs present; p_fix is NA for those s and only bounds are valid.\n")
  }
  if (length(sm$notes)) cat("Notes:\n ", paste(sm$notes, collapse = "\n  "), "\n")
  invisible(sm)
}

p3_analyse <- function(source, in_dir = NULL, out_dir = NULL, make_pdf = TRUE,
                       verbose = TRUE) {
  loaded <- p3_load_results(source, in_dir)
  p3_summary <- p3_build_summary(loaded)
  if (is.null(out_dir)) out_dir <- file.path("results/part3/analysis", source)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  rda_file <- file.path(out_dir, paste0("part3_summary_", source, ".rda"))
  pdf_file <- file.path(out_dir, paste0("part3_figure_", source, ".pdf"))
  p3_summary$output_files <- c(rda = rda_file, pdf = if (make_pdf) pdf_file else NA_character_)
  save(p3_summary, file = rda_file)
  if (make_pdf) p3_plot_summary(p3_summary, pdf_file)
  if (verbose) {
    p3_print_summary(p3_summary)
    cat("Saved:", rda_file, if (make_pdf) paste("and", pdf_file), "\n")
  }
  invisible(p3_summary)
}

if (!interactive() && !isTRUE(get0("P3_NO_MAIN", ifnotfound = FALSE))) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1) {
    stop("Usage: Rscript --vanilla R/part3/part3_analysis.R <local_test|smoke|planA|planB>",
         call. = FALSE)
  }
  p3_analyse(args[1])
}

#!/usr/bin/env Rscript
#
# DADA2 removeBimeraDenovo (consensus) parameter optimizer.
#
# Uses a three-phase approach (mirroring the vsearch optimizers):
#   Phase 1: Coarse one-at-a-time sensitivity scan
#   Phase 2: Random + guided search optimization
#   Phase 3: Local refinement around the best solution
#
# Ground truth is parsed from FASTA headers (status=chimeric|nonchimeric).
# Sequences with status=cont, lowq, offtarget are excluded from scoring.
#
# Each dataset (MOCK_1, MOCK_2) is optimized independently.
#
# NOTE on performance: DADA2's isBimeraDenovoTable is significantly slower than
# vsearch (~6 min per call on 10K sequences). Trial counts are therefore much
# lower than the vsearch optimizers. multithread=TRUE is used for all calls.
#
# NOTE on minSampleFraction / ignoreNNegatives: With single-sample FASTA inputs,
# the sequence table has 1 row. The consensus fraction is always 0/1 or 1/1,
# so minSampleFraction only distinguishes between <= 1.0 (flag all detected)
# and > 1.0 (flag nothing). ignoreNNegatives similarly has no meaningful effect
# with 1 sample. These parameters are therefore fixed at defaults and excluded
# from optimization. They would matter if using multi-sample tables.
#
# Usage:
#   Rscript optimize_dada2.R [--input-dir DIR] [--output-dir DIR]
#                              [--trials-phase2 N] [--trials-phase3 N]
#                              [--datasets MOCK_1 MOCK_2]

suppressPackageStartupMessages({
  library(dada2)
  library(parallel)
  library(jsonlite)
})

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

# DADA2 isBimeraDenovoTable defaults (consensus method)
DEFAULTS <- list(
  minFoldParentOverAbundance = 1.5,
  minParentAbundance         = 2,
  allowOneOff                = FALSE,
  minOneOffParentDistance     = 4,
  maxShift                   = 16
)

# Fixed consensus parameters (not optimized for single-sample data)
FIXED_CONSENSUS <- list(
  minSampleFraction = 0.9,
  ignoreNNegatives  = 1
)

# Parameter ranges for optimization
PARAM_RANGES <- list(
  minFoldParentOverAbundance = list(low = 1.0,  high = 8.0,   type = "float"),
  minParentAbundance         = list(low = 1,    high = 20,    type = "int"),
  allowOneOff                = list(values = c(TRUE, FALSE),  type = "bool"),
  minOneOffParentDistance     = list(low = 1,    high = 10,    type = "int"),
  maxShift                   = list(low = 0,    high = 64,    type = "int")
)

# Coarse grid for Phase 1 sensitivity scanning (reduced for DADA2 perf)
COARSE_GRID <- list(
  minFoldParentOverAbundance = c(1.0, 1.5, 2.0, 4.0, 8.0),
  minParentAbundance         = c(1, 2, 4, 8, 16),
  allowOneOff                = c(TRUE, FALSE),
  minOneOffParentDistance     = c(1, 4, 8),
  maxShift                   = c(0, 8, 16, 32, 64)
)

VALID_STATUSES <- c("chimeric", "nonchimeric")
POSITIVE_STATUS <- "chimeric"
NEGATIVE_STATUS <- "nonchimeric"

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
log_info <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S"), " [INFO] ", paste0(...))
  message(msg)
  flush(stderr())
}

log_warn <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S"), " [WARN] ", paste0(...))
  message(msg)
  flush(stderr())
}

# ---------------------------------------------------------------------------
# Ground truth parsing
# ---------------------------------------------------------------------------
parse_ground_truth <- function(fasta_path) {
  lines <- readLines(fasta_path)
  header_lines <- lines[grepl("^>", lines)]

  truth <- list()
  for (hdr in header_lines) {
    hdr <- sub("^>", "", hdr)
    parts <- strsplit(hdr, ";")[[1]]
    seq_id <- parts[1]
    status <- NULL
    for (p in parts) {
      if (grepl("^status=", p)) {
        status <- sub("^status=", "", p)
        break
      }
    }
    if (!is.null(status) && status %in% VALID_STATUSES) {
      truth[[seq_id]] <- status
    }
  }
  return(truth)
}

# ---------------------------------------------------------------------------
# Build sequence table from FASTA
# ---------------------------------------------------------------------------
build_seq_table <- function(fasta_path) {
  lines <- readLines(fasta_path)
  header_idx <- which(grepl("^>", lines))

  seqs <- character(length(header_idx))
  abundances <- integer(length(header_idx))
  seq_ids <- character(length(header_idx))

  for (i in seq_along(header_idx)) {
    hdr <- sub("^>", "", lines[header_idx[i]])
    parts <- strsplit(hdr, ";")[[1]]
    seq_ids[i] <- parts[1]

    size <- 1L
    for (p in parts) {
      if (grepl("^size=", p)) {
        size <- as.integer(sub("^size=", "", p))
        break
      }
    }
    abundances[i] <- size

    seq_start <- header_idx[i] + 1L
    if (i < length(header_idx)) {
      seq_end <- header_idx[i + 1L] - 1L
    } else {
      seq_end <- length(lines)
    }
    seqs[i] <- paste(lines[seq_start:seq_end], collapse = "")
  }

  seqtab <- matrix(abundances, nrow = 1, dimnames = list("sample1", seqs))
  seq_to_id <- setNames(seq_ids, seqs)

  return(list(seqtab = seqtab, seq_to_id = seq_to_id))
}

# ---------------------------------------------------------------------------
# Run DADA2 isBimeraDenovoTable
# ---------------------------------------------------------------------------
run_dada2_chimera <- function(seqtab, params) {
  start_time <- proc.time()["elapsed"]

  is_bimera <- tryCatch({
    isBimeraDenovoTable(
      seqtab,
      minSampleFraction          = FIXED_CONSENSUS$minSampleFraction,
      ignoreNNegatives           = as.integer(FIXED_CONSENSUS$ignoreNNegatives),
      minFoldParentOverAbundance = params$minFoldParentOverAbundance,
      minParentAbundance         = as.integer(params$minParentAbundance),
      allowOneOff                = params$allowOneOff,
      minOneOffParentDistance     = as.integer(params$minOneOffParentDistance),
      maxShift                   = as.integer(params$maxShift),
      multithread                = TRUE,
      verbose                    = FALSE
    )
  }, error = function(e) {
    log_warn("DADA2 error: ", e$message)
    return(NULL)
  })

  elapsed <- as.numeric(proc.time()["elapsed"] - start_time)

  if (is.null(is_bimera)) {
    return(list(chimera_seqs = character(0), nonchimera_seqs = character(0),
                elapsed = elapsed, error = TRUE))
  }

  all_seqs <- colnames(seqtab)
  chimera_seqs <- all_seqs[is_bimera]
  nonchimera_seqs <- all_seqs[!is_bimera]

  return(list(chimera_seqs = chimera_seqs, nonchimera_seqs = nonchimera_seqs,
              elapsed = elapsed, error = FALSE))
}

# ---------------------------------------------------------------------------
# Evaluation
# ---------------------------------------------------------------------------
compute_metrics <- function(truth, chimera_seqs, nonchimera_seqs, seq_to_id) {
  chimera_ids <- unname(seq_to_id[chimera_seqs])
  nonchimera_ids <- unname(seq_to_id[nonchimera_seqs])
  chimera_ids <- chimera_ids[!is.na(chimera_ids)]
  nonchimera_ids <- nonchimera_ids[!is.na(nonchimera_ids)]

  chimera_set <- unique(chimera_ids)

  tp <- 0L; fp <- 0L; fn <- 0L; tn <- 0L

  for (sid in names(truth)) {
    true_chimera <- (truth[[sid]] == POSITIVE_STATUS)
    pred_chimera <- (sid %in% chimera_set)

    if (true_chimera && pred_chimera) {
      tp <- tp + 1L
    } else if (true_chimera && !pred_chimera) {
      fn <- fn + 1L
    } else if (!true_chimera && pred_chimera) {
      fp <- fp + 1L
    } else {
      tn <- tn + 1L
    }
  }

  precision <- if ((tp + fp) > 0) tp / (tp + fp) else 0.0
  recall    <- if ((tp + fn) > 0) tp / (tp + fn) else 0.0
  f1        <- if ((precision + recall) > 0) 2 * precision * recall / (precision + recall) else 0.0
  specificity <- if ((tn + fp) > 0) tn / (tn + fp) else 0.0
  total <- tp + fp + fn + tn
  accuracy <- if (total > 0) (tp + tn) / total else 0.0

  return(list(
    tp = tp, fp = fp, fn = fn, tn = tn,
    precision = round(precision, 6),
    recall    = round(recall, 6),
    f1        = round(f1, 6),
    specificity = round(specificity, 6),
    accuracy  = round(accuracy, 6)
  ))
}

# ---------------------------------------------------------------------------
# Single trial runner
# ---------------------------------------------------------------------------
run_trial <- function(seqtab, truth, seq_to_id, params) {
  result <- run_dada2_chimera(seqtab, params)

  if (result$error) {
    return(list(
      params = params,
      metrics = list(tp=0, fp=0, fn=0, tn=0, precision=0, recall=0,
                      f1=0, specificity=0, accuracy=0),
      f1 = 0.0,
      elapsed = result$elapsed,
      error = TRUE
    ))
  }

  metrics <- compute_metrics(truth, result$chimera_seqs, result$nonchimera_seqs, seq_to_id)

  return(list(
    params = params,
    metrics = metrics,
    f1 = metrics$f1,
    elapsed = result$elapsed,
    error = FALSE
  ))
}

# ---------------------------------------------------------------------------
# Phase 1: Coarse one-at-a-time sensitivity scan
# ---------------------------------------------------------------------------
phase1_sensitivity_scan <- function(seqtab, truth, seq_to_id) {
  log_info(strrep("=", 70))
  log_info("PHASE 1: One-at-a-time parameter sensitivity scan")
  log_info(strrep("=", 70))

  total_combos <- 1  # baseline
  for (pname in names(COARSE_GRID)) total_combos <- total_combos + length(COARSE_GRID[[pname]])
  log_info(sprintf("Total Phase 1 evaluations: %d (this is the slowest phase)", total_combos))

  # Baseline with defaults
  log_info("Running baseline with defaults...")
  baseline <- run_trial(seqtab, truth, seq_to_id, DEFAULTS)
  log_info(sprintf("Baseline (defaults): F1=%.4f  P=%.4f  R=%.4f  (%.0fs)",
                   baseline$f1, baseline$metrics$precision, baseline$metrics$recall,
                   baseline$elapsed))

  sensitivity <- list()
  eval_count <- 1

  for (param_name in names(COARSE_GRID)) {
    values <- COARSE_GRID[[param_name]]
    param_results <- list()

    log_info(sprintf("Scanning %s (%d values)...", param_name, length(values)))

    for (val in values) {
      params <- DEFAULTS
      params[[param_name]] <- val
      eval_count <- eval_count + 1
      trial <- run_trial(seqtab, truth, seq_to_id, params)
      param_results[[length(param_results) + 1]] <- list(
        value = val, f1 = trial$f1, metrics = trial$metrics
      )
      log_info(sprintf("  [%d/%d] %s=%s -> F1=%.4f  (%.0fs)",
                       eval_count, total_combos, param_name, as.character(val),
                       trial$f1, trial$elapsed))
    }

    f1_values <- sapply(param_results, function(x) x$f1)
    f1_range <- max(f1_values) - min(f1_values)
    best_idx <- which.max(f1_values)
    best_val <- param_results[[best_idx]]$value
    best_f1 <- param_results[[best_idx]]$f1

    sensitivity[[param_name]] <- list(
      results = param_results,
      f1_range = f1_range,
      best_value = best_val,
      best_f1 = best_f1
    )

    log_info(sprintf("  => %s: F1 range=%.4f  best=%s -> F1=%.4f",
                     param_name, f1_range, as.character(best_val), best_f1))
  }

  # Rank by sensitivity
  rankings <- data.frame(
    param = names(sensitivity),
    f1_range = sapply(sensitivity, function(x) x$f1_range),
    stringsAsFactors = FALSE
  )
  rankings <- rankings[order(-rankings$f1_range), ]

  log_info("\nParameter sensitivity ranking (most to least sensitive):")
  for (i in seq_len(nrow(rankings))) {
    log_info(sprintf("  %d. %s: F1 range = %.4f", i, rankings$param[i], rankings$f1_range[i]))
  }

  return(list(
    baseline_f1 = baseline$f1,
    baseline_params = DEFAULTS,
    baseline_metrics = baseline$metrics,
    sensitivity = sensitivity,
    ranking = rankings
  ))
}

# ---------------------------------------------------------------------------
# Phase 2: Random + guided search optimization
# ---------------------------------------------------------------------------
phase2_optimization <- function(seqtab, truth, seq_to_id, phase1, n_trials) {
  log_info(strrep("=", 70))
  log_info("PHASE 2: Random + guided search optimization (", n_trials, " trials)")
  log_info(strrep("=", 70))

  best_f1 <- 0
  best_params <- DEFAULTS
  best_metrics <- NULL
  all_trials <- list()

  random_params <- function() {
    params <- list()
    for (pname in names(PARAM_RANGES)) {
      pr <- PARAM_RANGES[[pname]]
      if (pr$type == "float") {
        params[[pname]] <- runif(1, pr$low, pr$high)
      } else if (pr$type == "int") {
        params[[pname]] <- sample(pr$low:pr$high, 1)
      } else if (pr$type == "bool") {
        params[[pname]] <- sample(pr$values, 1)
      }
    }
    return(params)
  }

  nearby_params <- function(ref, fraction = 0.3) {
    params <- list()
    for (pname in names(PARAM_RANGES)) {
      pr <- PARAM_RANGES[[pname]]
      center <- ref[[pname]]
      if (pr$type == "float") {
        span <- (pr$high - pr$low) * fraction
        lo <- max(pr$low, center - span)
        hi <- min(pr$high, center + span)
        params[[pname]] <- runif(1, lo, hi)
      } else if (pr$type == "int") {
        span <- max(1, round((pr$high - pr$low) * fraction))
        lo <- max(pr$low, as.integer(center) - span)
        hi <- min(pr$high, as.integer(center) + span)
        params[[pname]] <- sample(lo:hi, 1)
      } else if (pr$type == "bool") {
        if (runif(1) < 0.7) params[[pname]] <- center
        else params[[pname]] <- !center
      }
    }
    return(params)
  }

  # Seed trials: defaults + phase1 best per-parameter + all-best combo
  seed_params_list <- list(DEFAULTS)
  for (pname in names(phase1$sensitivity)) {
    seeded <- DEFAULTS
    seeded[[pname]] <- phase1$sensitivity[[pname]]$best_value
    seed_params_list[[length(seed_params_list) + 1]] <- seeded
  }
  all_best <- DEFAULTS
  for (pname in names(phase1$sensitivity)) {
    all_best[[pname]] <- phase1$sensitivity[[pname]]$best_value
  }
  seed_params_list[[length(seed_params_list) + 1]] <- all_best

  # Run seed trials
  for (i in seq_along(seed_params_list)) {
    trial <- run_trial(seqtab, truth, seq_to_id, seed_params_list[[i]])
    all_trials[[length(all_trials) + 1]] <- trial
    if (trial$f1 > best_f1) {
      best_f1 <- trial$f1
      best_params <- trial$params
      best_metrics <- trial$metrics
    }
    log_info(sprintf("  Seed trial %d/%d: F1=%.4f  (%.0fs)",
                     i, length(seed_params_list), trial$f1, trial$elapsed))
  }
  log_info(sprintf("After seed trials (%d): best F1=%.4f", length(seed_params_list), best_f1))

  # Remaining trials
  n_remaining <- max(0, n_trials - length(seed_params_list))
  set.seed(42)

  for (i in seq_len(n_remaining)) {
    if (runif(1) < 0.35) {
      params <- random_params()
    } else {
      params <- nearby_params(best_params, fraction = 0.3)
    }

    trial <- run_trial(seqtab, truth, seq_to_id, params)
    all_trials[[length(all_trials) + 1]] <- trial

    trial_num <- length(all_trials)
    if (trial$f1 > best_f1) {
      best_f1 <- trial$f1
      best_params <- trial$params
      best_metrics <- trial$metrics
      log_info(sprintf("  Trial %d/%d: NEW BEST F1=%.4f  P=%.4f  R=%.4f  (%.0fs)",
                       trial_num, n_trials, trial$f1, trial$metrics$precision,
                       trial$metrics$recall, trial$elapsed))
    } else {
      log_info(sprintf("  Trial %d/%d: F1=%.4f  (%.0fs)",
                       trial_num, n_trials, trial$f1, trial$elapsed))
    }
  }

  # Sort and get top 10
  f1_vals <- sapply(all_trials, function(x) x$f1)
  top_idx <- order(-f1_vals)[1:min(10, length(all_trials))]
  top_10 <- lapply(top_idx, function(i) {
    list(trial = i, f1 = all_trials[[i]]$f1,
         params = all_trials[[i]]$params, metrics = all_trials[[i]]$metrics)
  })

  # Parameter importance via correlation
  importance <- list()
  for (pname in names(PARAM_RANGES)) {
    pr <- PARAM_RANGES[[pname]]
    vals <- sapply(all_trials, function(x) as.numeric(x$params[[pname]]))
    if (length(unique(vals)) > 1) {
      cor_val <- abs(cor(vals, f1_vals, use = "complete.obs"))
      if (is.na(cor_val)) cor_val <- 0
    } else {
      cor_val <- 0
    }
    importance[[pname]] <- round(cor_val, 4)
  }
  total_imp <- sum(unlist(importance))
  if (total_imp > 0) {
    importance <- lapply(importance, function(x) round(x / total_imp, 4))
  }

  log_info(sprintf("\nPhase 2 best: F1=%.6f", best_f1))
  log_info(sprintf("  Params: %s", format_params(best_params)))

  return(list(
    best_params = best_params, best_f1 = best_f1, best_metrics = best_metrics,
    n_trials = n_trials, importance = importance, top_10 = top_10
  ))
}

# ---------------------------------------------------------------------------
# Phase 3: Local refinement around the best solution
# ---------------------------------------------------------------------------
phase3_local_refinement <- function(seqtab, truth, seq_to_id, best_params, n_trials) {
  log_info(strrep("=", 70))
  log_info("PHASE 3: Local refinement around best solution (", n_trials, " trials)")
  log_info(strrep("=", 70))

  best_f1 <- 0
  refined_params <- best_params
  best_metrics <- NULL
  all_trials <- list()

  ref_trial <- run_trial(seqtab, truth, seq_to_id, best_params)
  best_f1 <- ref_trial$f1
  best_metrics <- ref_trial$metrics
  all_trials[[1]] <- ref_trial
  log_info(sprintf("  Reference: F1=%.4f  (%.0fs)", ref_trial$f1, ref_trial$elapsed))

  set.seed(123)

  for (i in seq_len(n_trials - 1)) {
    params <- list()
    for (pname in names(PARAM_RANGES)) {
      pr <- PARAM_RANGES[[pname]]
      center <- best_params[[pname]]
      if (pr$type == "float") {
        span <- (pr$high - pr$low) * 0.10
        lo <- max(pr$low, center - span)
        hi <- min(pr$high, center + span)
        params[[pname]] <- runif(1, lo, hi)
      } else if (pr$type == "int") {
        lo <- max(pr$low, as.integer(center) - 2L)
        hi <- min(pr$high, as.integer(center) + 2L)
        params[[pname]] <- sample(lo:hi, 1)
      } else if (pr$type == "bool") {
        if (runif(1) < 0.8) params[[pname]] <- center
        else params[[pname]] <- !center
      }
    }

    trial <- run_trial(seqtab, truth, seq_to_id, params)
    all_trials[[length(all_trials) + 1]] <- trial

    if (trial$f1 > best_f1) {
      best_f1 <- trial$f1
      refined_params <- trial$params
      best_metrics <- trial$metrics
      log_info(sprintf("  Refinement %d/%d: NEW BEST F1=%.6f  (%.0fs)", i, n_trials-1, trial$f1, trial$elapsed))
    } else {
      log_info(sprintf("  Refinement %d/%d: F1=%.4f  (%.0fs)", i, n_trials-1, trial$f1, trial$elapsed))
    }
  }

  log_info(sprintf("\nRefined best: F1=%.6f", best_f1))
  log_info(sprintf("  Params: %s", format_params(refined_params)))

  return(list(best_params = refined_params, best_f1 = best_f1, best_metrics = best_metrics))
}

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
format_params <- function(params) {
  parts <- character(0)
  for (k in sort(names(params))) {
    v <- params[[k]]
    if (is.logical(v)) {
      parts <- c(parts, sprintf("%s=%s", k, v))
    } else if (is.numeric(v) && v != as.integer(v)) {
      parts <- c(parts, sprintf("%s=%.4f", k, v))
    } else {
      parts <- c(parts, sprintf("%s=%s", k, v))
    }
  }
  return(paste(parts, collapse = " "))
}

# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------
generate_report <- function(dataset_name, fasta_path, truth, phase1, phase2, phase3, output_dir) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  n_chimeric <- sum(sapply(truth, function(x) x == POSITIVE_STATUS))
  n_nonchimeric <- sum(sapply(truth, function(x) x == NEGATIVE_STATUS))

  # Merge optimized params with fixed consensus params for the full param set
  full_best_params <- c(phase3$best_params, FIXED_CONSENSUS)

  # --- JSON report ---
  report <- list(
    dataset = dataset_name,
    fasta_path = fasta_path,
    ground_truth_counts = list(
      chimeric = n_chimeric, nonchimeric = n_nonchimeric,
      total_scored = length(truth)
    ),
    default_params = c(DEFAULTS, FIXED_CONSENSUS),
    default_f1 = phase1$baseline_f1,
    default_metrics = phase1$baseline_metrics,
    phase1_sensitivity = lapply(phase1$sensitivity, function(x) {
      list(f1_range = x$f1_range, best_value = x$best_value, best_f1 = x$best_f1)
    }),
    phase1_ranking = as.list(setNames(phase1$ranking$f1_range, phase1$ranking$param)),
    phase2_best_params = phase2$best_params,
    phase2_best_f1 = phase2$best_f1,
    phase2_best_metrics = phase2$best_metrics,
    phase2_top_10 = phase2$top_10,
    phase2_importance = phase2$importance,
    final_best_params = full_best_params,
    final_best_f1 = phase3$best_f1,
    final_best_metrics = phase3$best_metrics,
    improvement_over_default = round(phase3$best_f1 - phase1$baseline_f1, 6)
  )

  json_path <- file.path(output_dir, paste0(dataset_name, "_optimization_report.json"))
  write(toJSON(report, pretty = TRUE, auto_unbox = TRUE), json_path)
  log_info("JSON report saved: ", json_path)

  # --- Text summary ---
  txt_path <- file.path(output_dir, paste0(dataset_name, "_summary.txt"))
  f <- file(txt_path, "w")

  writeLines(c(
    strrep("=", 70),
    sprintf("  DADA2 removeBimeraDenovo (consensus) OPTIMIZATION REPORT - %s", dataset_name),
    strrep("=", 70),
    "",
    sprintf("Dataset: %s", fasta_path),
    sprintf("Ground truth: %d chimeric, %d nonchimeric (%d total scored)",
            n_chimeric, n_nonchimeric, length(truth)),
    "",
    "--- DEFAULT PARAMETERS ---",
    sprintf("  Parameters: %s", format_params(c(DEFAULTS, FIXED_CONSENSUS))),
    sprintf("  F1        = %.6f", phase1$baseline_f1),
    sprintf("  Precision = %.6f", phase1$baseline_metrics$precision),
    sprintf("  Recall    = %.6f", phase1$baseline_metrics$recall),
    sprintf("  TP=%d  FP=%d  FN=%d  TN=%d",
            phase1$baseline_metrics$tp, phase1$baseline_metrics$fp,
            phase1$baseline_metrics$fn, phase1$baseline_metrics$tn),
    "",
    "--- PHASE 1: SENSITIVITY ANALYSIS ---"
  ), f)

  for (i in seq_len(nrow(phase1$ranking))) {
    writeLines(sprintf("  %30s: F1 range = %.4f",
                       phase1$ranking$param[i], phase1$ranking$f1_range[i]), f)
  }
  writeLines("", f)

  writeLines("  Detailed sweep results:", f)
  for (pname in names(phase1$sensitivity)) {
    writeLines(sprintf("\n  %s:", pname), f)
    info <- phase1$sensitivity[[pname]]
    for (r in info$results) {
      marker <- if (identical(r$value, info$best_value)) " <-- best" else ""
      writeLines(sprintf("    %8s -> F1=%.4f%s", as.character(r$value), r$f1, marker), f)
    }
  }

  writeLines(c(
    "",
    sprintf("--- PHASE 2: RANDOM + GUIDED SEARCH (%d trials) ---", phase2$n_trials),
    sprintf("  Best F1   = %.6f", phase2$best_f1),
    sprintf("  Params    = %s", format_params(phase2$best_params)),
    sprintf("  Precision = %.6f", phase2$best_metrics$precision),
    sprintf("  Recall    = %.6f", phase2$best_metrics$recall),
    sprintf("  TP=%d  FP=%d  FN=%d  TN=%d",
            phase2$best_metrics$tp, phase2$best_metrics$fp,
            phase2$best_metrics$fn, phase2$best_metrics$tn),
    ""
  ), f)

  if (length(phase2$importance) > 0) {
    writeLines("  Parameter importance (correlation-based):", f)
    for (pname in names(phase2$importance)) {
      imp <- phase2$importance[[pname]]
      bar <- strrep("#", round(imp * 40))
      writeLines(sprintf("    %30s: %.4f %s", pname, imp, bar), f)
    }
    writeLines("", f)
  }

  writeLines("  Top 10 parameter combinations:", f)
  for (i in seq_along(phase2$top_10)) {
    t <- phase2$top_10[[i]]
    writeLines(sprintf("    %2d. F1=%.6f  %s", i, t$f1, format_params(t$params)), f)
  }

  writeLines(c(
    "",
    "--- PHASE 3: LOCAL REFINEMENT ---",
    sprintf("  Best F1   = %.6f", phase3$best_f1),
    sprintf("  Params    = %s", format_params(phase3$best_params)),
    sprintf("  Precision = %.6f", phase3$best_metrics$precision),
    sprintf("  Recall    = %.6f", phase3$best_metrics$recall),
    sprintf("  TP=%d  FP=%d  FN=%d  TN=%d",
            phase3$best_metrics$tp, phase3$best_metrics$fp,
            phase3$best_metrics$fn, phase3$best_metrics$tn),
    "",
    strrep("=", 70),
    "  FINAL RESULT",
    strrep("=", 70)
  ), f)

  delta <- phase3$best_f1 - phase1$baseline_f1
  sign_str <- if (delta >= 0) "+" else ""
  bp <- full_best_params
  writeLines(c(
    sprintf("  F1 improvement: %.6f -> %.6f (%s%.6f)",
            phase1$baseline_f1, phase3$best_f1, sign_str, delta),
    sprintf("  Optimal params: %s", format_params(bp)),
    "",
    "  R command:",
    '    removeBimeraDenovo(seqtab, method="consensus",',
    sprintf('      minFoldParentOverAbundance = %s,', bp$minFoldParentOverAbundance),
    sprintf('      minParentAbundance = %s,', bp$minParentAbundance),
    sprintf('      allowOneOff = %s,', bp$allowOneOff),
    sprintf('      minOneOffParentDistance = %s,', bp$minOneOffParentDistance),
    sprintf('      maxShift = %s,', bp$maxShift),
    sprintf('      minSampleFraction = %s,', bp$minSampleFraction),
    sprintf('      ignoreNNegatives = %s)', bp$ignoreNNegatives),
    strrep("=", 70)
  ), f)

  close(f)
  log_info("Text summary saved: ", txt_path)

  # --- Phase 1 sweep CSV ---
  csv_path <- file.path(output_dir, paste0(dataset_name, "_phase1_sweep.csv"))
  csv_rows <- list()
  for (pname in names(phase1$sensitivity)) {
    info <- phase1$sensitivity[[pname]]
    for (r in info$results) {
      csv_rows[[length(csv_rows) + 1]] <- data.frame(
        parameter = pname, value = as.character(r$value),
        f1 = round(r$f1, 6), precision = r$metrics$precision,
        recall = r$metrics$recall, tp = r$metrics$tp,
        fp = r$metrics$fp, fn = r$metrics$fn, tn = r$metrics$tn,
        stringsAsFactors = FALSE
      )
    }
  }
  csv_df <- do.call(rbind, csv_rows)
  write.csv(csv_df, csv_path, row.names = FALSE)
  log_info("Phase 1 CSV saved: ", csv_path)
}

# ---------------------------------------------------------------------------
# Main optimization for one dataset
# ---------------------------------------------------------------------------
optimize_dataset <- function(fasta_path, dataset_name, output_dir, n_trials_phase2, n_trials_phase3) {
  log_info(strrep("#", 70))
  log_info("# Optimizing: ", dataset_name, " (", fasta_path, ")")
  log_info(strrep("#", 70))

  truth <- parse_ground_truth(fasta_path)
  n_chim <- sum(sapply(truth, function(x) x == POSITIVE_STATUS))
  n_nonchim <- sum(sapply(truth, function(x) x == NEGATIVE_STATUS))
  log_info(sprintf("Ground truth: %d chimeric, %d nonchimeric (%d total)", n_chim, n_nonchim, length(truth)))

  log_info("Building sequence table from FASTA...")
  tbl <- build_seq_table(fasta_path)
  log_info(sprintf("Sequence table: %d samples x %d unique sequences", nrow(tbl$seqtab), ncol(tbl$seqtab)))

  # Phase 1
  t0 <- proc.time()["elapsed"]
  phase1 <- phase1_sensitivity_scan(tbl$seqtab, truth, tbl$seq_to_id)
  p1_time <- proc.time()["elapsed"] - t0
  log_info(sprintf("Phase 1 completed in %.0fs (%.1f min)", p1_time, p1_time/60))

  # Phase 2
  t0 <- proc.time()["elapsed"]
  phase2 <- phase2_optimization(tbl$seqtab, truth, tbl$seq_to_id, phase1, n_trials_phase2)
  p2_time <- proc.time()["elapsed"] - t0
  log_info(sprintf("Phase 2 completed in %.0fs (%.1f min)", p2_time, p2_time/60))

  # Phase 3
  t0 <- proc.time()["elapsed"]
  phase3 <- phase3_local_refinement(tbl$seqtab, truth, tbl$seq_to_id, phase2$best_params, n_trials_phase3)
  p3_time <- proc.time()["elapsed"] - t0
  log_info(sprintf("Phase 3 completed in %.0fs (%.1f min)", p3_time, p3_time/60))

  # Generate reports
  ds_output <- file.path(output_dir, dataset_name)
  generate_report(dataset_name, fasta_path, truth, phase1, phase2, phase3, ds_output)

  # Save chimeric/nonchimeric FASTA outputs using best params
  log_info("Generating final chimeric/nonchimeric FASTA outputs with best params...")
  final_result <- run_dada2_chimera(tbl$seqtab, phase3$best_params)

  lines <- readLines(fasta_path)
  header_idx <- which(grepl("^>", lines))

  chimera_fasta_path <- file.path(ds_output, paste0(dataset_name, "_chimeras.fasta"))
  nonchimera_fasta_path <- file.path(ds_output, paste0(dataset_name, "_nonchimeras.fasta"))

  chimera_seq_set <- final_result$chimera_seqs
  nonchimera_seq_set <- final_result$nonchimera_seqs

  chimera_lines <- character(0)
  nonchimera_lines <- character(0)

  for (i in seq_along(header_idx)) {
    hdr <- lines[header_idx[i]]
    seq_start <- header_idx[i] + 1L
    if (i < length(header_idx)) {
      seq_end <- header_idx[i + 1L] - 1L
    } else {
      seq_end <- length(lines)
    }
    seq_text <- paste(lines[seq_start:seq_end], collapse = "")

    if (seq_text %in% chimera_seq_set) {
      chimera_lines <- c(chimera_lines, hdr, seq_text)
    } else {
      nonchimera_lines <- c(nonchimera_lines, hdr, seq_text)
    }
  }

  writeLines(chimera_lines, chimera_fasta_path)
  writeLines(nonchimera_lines, nonchimera_fasta_path)
  log_info("Chimeric sequences written: ", chimera_fasta_path)
  log_info("Non-chimeric sequences written: ", nonchimera_fasta_path)

  return(list(
    dataset = dataset_name,
    default_f1 = phase1$baseline_f1,
    optimized_f1 = phase3$best_f1,
    best_params = phase3$best_params,
    best_metrics = phase3$best_metrics
  ))
}

# ---------------------------------------------------------------------------
# Command-line argument parsing
# ---------------------------------------------------------------------------
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  defaults <- list(
    input_dir = "/media/ali/HDD1/Leho_chimera/seq",
    output_dir = "/media/ali/HDD1/Leho_chimera/seq/optimization_results_dada2",
    trials_phase2 = 30,
    trials_phase3 = 15,
    datasets = NULL
  )

  i <- 1
  while (i <= length(args)) {
    if (args[i] == "--input-dir" && i < length(args)) {
      defaults$input_dir <- args[i + 1]; i <- i + 2
    } else if (args[i] == "--output-dir" && i < length(args)) {
      defaults$output_dir <- args[i + 1]; i <- i + 2
    } else if (args[i] == "--trials-phase2" && i < length(args)) {
      defaults$trials_phase2 <- as.integer(args[i + 1]); i <- i + 2
    } else if (args[i] == "--trials-phase3" && i < length(args)) {
      defaults$trials_phase3 <- as.integer(args[i + 1]); i <- i + 2
    } else if (args[i] == "--datasets") {
      datasets <- character(0)
      i <- i + 1
      while (i <= length(args) && !grepl("^--", args[i])) {
        datasets <- c(datasets, args[i])
        i <- i + 1
      }
      defaults$datasets <- datasets
    } else {
      i <- i + 1
    }
  }

  return(defaults)
}

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
main <- function() {
  opts <- parse_args()

  dir.create(opts$output_dir, showWarnings = FALSE, recursive = TRUE)

  if (!is.null(opts$datasets)) {
    fasta_files <- data.frame(
      name = opts$datasets,
      path = file.path(opts$input_dir, paste0(opts$datasets, ".fasta")),
      stringsAsFactors = FALSE
    )
  } else {
    fasta_paths <- sort(Sys.glob(file.path(opts$input_dir, "MOCK_*.fasta")))
    fasta_files <- data.frame(
      name = tools::file_path_sans_ext(basename(fasta_paths)),
      path = fasta_paths,
      stringsAsFactors = FALSE
    )
  }

  if (nrow(fasta_files) == 0) {
    stop("No MOCK_*.fasta files found in ", opts$input_dir)
  }

  log_info("Datasets found: ", paste(fasta_files$name, collapse = ", "))
  log_info("Trials Phase 2: ", opts$trials_phase2, ", Phase 3: ", opts$trials_phase3)
  log_info("Output: ", opts$output_dir)
  log_info("NOTE: DADA2 chimera detection is compute-intensive (~6 min/call on 10K seqs)")

  n_phase1 <- sum(sapply(COARSE_GRID, length)) + 1  # +1 for baseline
  total_evals <- (n_phase1 + opts$trials_phase2 + opts$trials_phase3) * nrow(fasta_files)
  log_info(sprintf("Estimated total evaluations: %d per dataset, %d total",
                   n_phase1 + opts$trials_phase2 + opts$trials_phase3, total_evals))

  all_results <- list()
  total_start <- proc.time()["elapsed"]

  for (i in seq_len(nrow(fasta_files))) {
    result <- optimize_dataset(
      fasta_path = fasta_files$path[i],
      dataset_name = fasta_files$name[i],
      output_dir = opts$output_dir,
      n_trials_phase2 = opts$trials_phase2,
      n_trials_phase3 = opts$trials_phase3
    )
    all_results[[i]] <- result
  }

  total_elapsed <- as.numeric(proc.time()["elapsed"] - total_start)

  log_info(strrep("=", 70))
  log_info(sprintf("  FINAL SUMMARY  (total time: %.1f min)", total_elapsed / 60))
  log_info(strrep("=", 70))

  for (r in all_results) {
    delta <- r$optimized_f1 - r$default_f1
    sign_str <- if (delta >= 0) "+" else ""
    log_info("")
    log_info(sprintf("  %s:", r$dataset))
    log_info(sprintf("    Default F1:   %.6f", r$default_f1))
    log_info(sprintf("    Optimized F1: %.6f  (%s%.6f)", r$optimized_f1, sign_str, delta))
    log_info(sprintf("    Best params:  %s", format_params(r$best_params)))
    m <- r$best_metrics
    log_info(sprintf("    TP=%d  FP=%d  FN=%d  TN=%d", m$tp, m$fp, m$fn, m$tn))
  }

  summary <- list(
    total_runtime_seconds = round(total_elapsed, 1),
    datasets = all_results
  )
  summary_path <- file.path(opts$output_dir, "combined_summary.json")
  write(toJSON(summary, pretty = TRUE, auto_unbox = TRUE), summary_path)
  log_info("\nCombined summary: ", summary_path)
}

main()

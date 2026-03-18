#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

root_dir <- normalizePath(".", winslash = "/", mustWork = TRUE)
out_dir <- file.path(root_dir, "chimera_analysis_output")
log_path <- file.path(out_dir, "pipeline.log")

mocks <- c("MOCK_1", "MOCK_2")
algorithms <- c("dada2", "uchime", "chimeras_denovo")
# Display labels used in publication plots (customize as needed).
algorithm_display <- c(
  dada2 = "removeBimeraDenovo_optimized",
  uchime = "uchime_denovo_optimized",
  chimeras_denovo = "chimeras_denovo_optimized"
)
blast_header <- c(
  "qseqid", "stitle", "qlen", "slen", "qstart", "qend", "sstart", "send",
  "evalue", "length", "nident", "mismatch", "gapopen", "gaps", "sstrand", "qcovs", "pident"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(character(), con = log_path)

log_msg <- function(msg) {
  line <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)
  cat(line, "\n", sep = "")
  cat(line, "\n", file = log_path, append = TRUE)
}

halt_gracefully <- function(msg, code = 1L) {
  log_msg(paste("HALT:", msg))
  message(msg)
  quit(save = "no", status = code)
}

run_cmd <- function(cmd, args = character(), fail_msg = NULL) {
  full_cmd <- paste(c(cmd, args), collapse = " ")
  log_msg(paste("RUN:", full_cmd))
  out <- system2(cmd, args = args, stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status")
  if (is.null(status)) status <- 0L
  if (length(out) > 0) {
    cat(paste0(out, collapse = "\n"), "\n", file = log_path, append = TRUE)
  }
  if (status != 0L) {
    if (is.null(fail_msg)) fail_msg <- paste("Command failed:", full_cmd)
    halt_gracefully(fail_msg)
  }
  invisible(out)
}

ensure_pkg <- function(pkg, required = TRUE, install_if_missing = TRUE) {
  if (!require(pkg, quietly = TRUE, character.only = TRUE) && install_if_missing) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  ok <- require(pkg, quietly = TRUE, character.only = TRUE)
  if (!ok && required) {
    halt_gracefully(paste("Failed to load required R package:", pkg))
  }
  ok
}

ensure_bioc_pkg <- function(pkg) {
  if (!require("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  if (!require(pkg, quietly = TRUE, character.only = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
  if (!require(pkg, quietly = TRUE, character.only = TRUE)) {
    halt_gracefully(paste("Failed to load required Bioconductor package:", pkg))
  }
}

required_cran <- c("data.table", "duckdb", "DBI", "duckplyr", "dplyr", "ggplot2", "ggdist", "ggforce", "patchwork", "ComplexUpset", "stringr", "tidyr")
for (pkg in required_cran) ensure_pkg(pkg)
arrow_available <- ensure_pkg("arrow", required = FALSE, install_if_missing = FALSE)
if (!arrow_available) {
  log_msg("Package 'arrow' is unavailable in this environment; CSV IO will use data.table::fread/fwrite fallback.")
}
ensure_bioc_pkg("Biostrings")

suppressPackageStartupMessages({
  library(data.table)
  if (arrow_available) library(arrow)
  library(duckdb)
  library(DBI)
  library(duckplyr)
  library(dplyr)
  library(ggplot2)
  library(ggdist)
  library(ggforce)
  library(patchwork)
  library(ComplexUpset)
  library(stringr)
  library(tidyr)
  library(Biostrings)
})

display_name <- function(alg) {
  if (alg %in% names(algorithm_display)) return(unname(algorithm_display[[alg]]))
  alg
}

check_required_tools <- function() {
  tool_map <- list(
    ITSx = "itsx",
    hmmscan = "hmmer",
    blastn = "blast",
    makeblastdb = "blast"
  )

  for (tool in names(tool_map)) {
    path <- Sys.which(tool)
    if (nchar(path) == 0) {
      pkg_name <- tool_map[[tool]]
      log_msg(paste("Tool missing:", tool, "-> installing package", pkg_name, "via mamba"))
      run_cmd(
        "mamba",
        c("install", "-y", "-n", "sim", "-c", "bioconda", "-c", "conda-forge", pkg_name),
        fail_msg = paste("Failed to install", pkg_name, "for missing tool", tool)
      )
      path <- Sys.which(tool)
      if (nchar(path) == 0) {
        halt_gracefully(paste("Tool still missing after install attempt:", tool))
      }
    }
    log_msg(paste("Tool OK:", tool, "at", path))
  }
}

extract_seq_id <- function(x) {
  sub("[;|].*$", "", x)
}

extract_status <- function(x) {
  m <- str_match(x, "status=([^;|]+)")
  status <- m[, 2]
  status[is.na(status)] <- "unknown"
  status
}

extract_abundance <- function(x) {
  m <- str_match(x, "size=([^;|]+)")
  vals <- suppressWarnings(as.numeric(m[, 2]))
  vals
}

read_fasta_dt <- function(path) {
  if (!file.exists(path)) halt_gracefully(paste("FASTA not found:", path))
  x <- Biostrings::readDNAStringSet(path, use.names = TRUE)
  dt <- data.table(
    header = names(x),
    seq_id = extract_seq_id(names(x)),
    sequence = as.character(x),
    length = Biostrings::width(x)
  )
  dt
}

write_fasta_unlimited <- function(dt, file_path, name_col = "header", seq_col = "sequence") {
  dir.create(dirname(file_path), recursive = TRUE, showWarnings = FALSE)
  seqs <- Biostrings::DNAStringSet(dt[[seq_col]])
  names(seqs) <- dt[[name_col]]
  # Use the Biostrings maximum-safe width to avoid aggressive wrapping.
  Biostrings::writeXStringSet(seqs, filepath = file_path, width = 200001L)
}

find_prediction_file <- function(mock, alg) {
  candidates <- switch(
    alg,
    dada2 = c(
      file.path(root_dir, "optimization_results_dada2", mock, paste0(mock, "_chimeras.fasta")),
      file.path(root_dir, "chimera_analysis_output", "intermediate_predictions", "dada2", mock, paste0(mock, "_dada2_chimeras.fasta"))
    ),
    uchime = c(
      file.path(root_dir, "chimera_analysis_output", "intermediate_predictions", "uchime", mock, paste0(mock, "_uchime_chimeras.fasta")),
      file.path(root_dir, "optimization_results_uchime", mock, paste0(mock, "_chimeras.fasta"))
    ),
    chimeras_denovo = c(
      file.path(root_dir, "chimera_analysis_output", "intermediate_predictions", "chimeras_denovo", mock, paste0(mock, "_chimeras_denovo_chimeras.fasta")),
      file.path(root_dir, "optimization_results_chimeras_denovo", mock, paste0(mock, "_chimeras.fasta"))
    )
  )

  for (p in candidates) {
    if (file.exists(p) && file.info(p)$size > 0) return(normalizePath(p, winslash = "/"))
  }

  # Fallback scan to satisfy discovery requirement.
  pattern <- sprintf("%s.*%s.*chimeras\\.fasta$", mock, alg)
  hits <- list.files(root_dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  hits <- hits[file.info(hits)$size > 0]
  if (length(hits) > 0) return(normalizePath(hits[1], winslash = "/"))

  halt_gracefully(paste("No prediction chimeras FASTA found for", mock, alg))
}

discover_fn_fp_inputs <- function() {
  discovery_dir <- file.path(out_dir, "input_discovery")
  dir.create(discovery_dir, recursive = TRUE, showWarnings = FALSE)
  discovery_file <- file.path(discovery_dir, "fn_fp_input_files.txt")

  lines <- c("Discovered algorithm prediction files used to derive FN/FP (scanned)", "")
  pred <- list()
  for (mock in mocks) {
    pred[[mock]] <- list()
    lines <- c(lines, sprintf("[%s]", mock))
    for (alg in algorithms) {
      p <- find_prediction_file(mock, alg)
      pred[[mock]][[alg]] <- p
      lines <- c(lines, sprintf("  %s: %s", alg, p))
    }
    lines <- c(lines, "")
  }
  writeLines(lines, con = discovery_file)
  log_msg(paste("Discovered FN/FP source files ->", discovery_file))
  pred
}

overlap_sets <- function(s1, s2, s3, alg_names) {
  a <- alg_names[1]
  b <- alg_names[2]
  c <- alg_names[3]
  list(
    all_three = Reduce(intersect, list(s1, s2, s3)),
    ab = intersect(s1, s2),
    ac = intersect(s1, s3),
    bc = intersect(s2, s3),
    specific_a = setdiff(s1, union(s2, s3)),
    specific_b = setdiff(s2, union(s1, s3)),
    specific_c = setdiff(s3, union(s1, s2)),
    labels = c(a, b, c)
  )
}

safe_write_csv <- function(dt, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ok <- TRUE
  if (arrow_available) {
    tryCatch(
      {
        arrow::write_csv_arrow(dt, path)
      },
      error = function(e) {
        ok <<- FALSE
        log_msg(paste("arrow::write_csv_arrow failed for", path, "-> using fwrite fallback"))
        data.table::fwrite(dt, path)
      }
    )
  } else {
    ok <- FALSE
    data.table::fwrite(dt, path)
  }
  invisible(ok)
}

make_raincloud <- function(dt, metric_col, title, out_path) {
  dt$group <- factor(dt$group, levels = unique(dt$group))
  pal <- c("#1f3b4d", "#2a9d8f", "#e76f51", "#7b2cbf", "#f4a261", "#264653")
  p <- ggplot(dt, aes(x = group, y = .data[[metric_col]], fill = group, color = group)) +
    ggdist::stat_halfeye(
      adjust = 0.6,
      width = 0.6,
      justification = -0.25,
      point_colour = NA,
      alpha = 0.45
    ) +
    geom_point(
      position = position_jitter(width = 0.08, height = 0),
      alpha = 0.6,
      size = 1.4
    ) +
    ggforce::geom_sina(alpha = 0.2, size = 0.8, maxwidth = 0.5) +
    scale_fill_manual(values = pal) +
    scale_color_manual(values = pal) +
    theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 20, hjust = 1),
      plot.title = element_text(face = "bold")
    ) +
    labs(title = title, x = "Group", y = metric_col)

  ggsave(out_path, p, width = 9, height = 5.5, dpi = 600)
}

make_upset_plot <- function(sets_by_alg, title, out_path) {
  all_ids <- sort(unique(unlist(sets_by_alg, use.names = FALSE)))
  if (length(all_ids) == 0) return(invisible(NULL))

  upset_dt <- data.table(seq_id = all_ids)
  for (alg in names(sets_by_alg)) {
    coln <- display_name(alg)
    upset_dt[, (coln) := seq_id %in% sets_by_alg[[alg]]]
  }

  set_cols <- setdiff(names(upset_dt), "seq_id")
  p <- ComplexUpset::upset(
    as.data.frame(upset_dt),
    set_cols,
    base_annotations = list(
      "Intersection size" = ComplexUpset::intersection_size(
        text = list(size = 3.8, vjust = -0.2)
      )
    ),
    themes = ComplexUpset::upset_default_themes(text = element_text(size = 12)),
    width_ratio = 0.24,
    min_size = 1
  ) +
    labs(title = title) +
    theme(
      plot.title = element_text(face = "bold", size = 15),
      legend.position = "none"
    )

  ggsave(out_path, p, width = 11, height = 7, dpi = 600, bg = "white")
}

run_stats_tests <- function(dt_metric, metric_name, out_txt) {
  groups <- unique(dt_metric$group)
  groups <- groups[!is.na(groups)]
  if (length(groups) < 2) {
    cat(sprintf("Metric: %s\nNot enough groups for tests.\n\n", metric_name), file = out_txt, append = TRUE)
    return(invisible(NULL))
  }

  kw <- kruskal.test(value ~ group, data = dt_metric)
  cat(sprintf("Metric: %s\n", metric_name), file = out_txt, append = TRUE)
  cat(sprintf("Kruskal-Wallis chi-squared=%.6f, df=%d, p=%.6g\n", kw$statistic, kw$parameter, kw$p.value), file = out_txt, append = TRUE)

  post <- pairwise.wilcox.test(dt_metric$value, dt_metric$group, p.adjust.method = "holm", exact = FALSE)
  cat("Post-hoc Mann-Whitney U (Holm-adjusted p-values):\n", file = out_txt, append = TRUE)
  capture <- capture.output(print(post$p.value))
  cat(paste(capture, collapse = "\n"), "\n\n", file = out_txt, append = TRUE)
}

analyze_error_type <- function(mock, error_type, sets_by_alg, truth_dt, out_base) {
  out_dir_local <- file.path(out_base, mock)
  dir.create(out_dir_local, recursive = TRUE, showWarnings = FALSE)

  ov <- overlap_sets(sets_by_alg[[algorithms[1]]], sets_by_alg[[algorithms[2]]], sets_by_alg[[algorithms[3]]], algorithms)
  common_ids <- ov$all_three

  if (length(common_ids) == 0) {
    log_msg(sprintf("%s %s: no common sequences across all three algorithms; skipping downstream for this task.", mock, error_type))
    return(list(success = FALSE, common_fasta = NA_character_))
  }

  counts_dt <- data.table(
    group = c(
      "all_three",
      paste(display_name(algorithms[1]), display_name(algorithms[2]), sep = " & "),
      paste(display_name(algorithms[1]), display_name(algorithms[3]), sep = " & "),
      paste(display_name(algorithms[2]), display_name(algorithms[3]), sep = " & "),
      paste0("specific_", display_name(algorithms[1])),
      paste0("specific_", display_name(algorithms[2])),
      paste0("specific_", display_name(algorithms[3]))
    ),
    count = c(length(ov$all_three), length(ov$ab), length(ov$ac), length(ov$bc), length(ov$specific_a), length(ov$specific_b), length(ov$specific_c))
  )
  safe_write_csv(counts_dt, file.path(out_dir_local, sprintf("%s_overlap_counts.csv", error_type)))

  details_file <- file.path(out_dir_local, sprintf("%s_overlap_details.txt", error_type))
  detail_lines <- c(
    sprintf("[%s] n=%d", "all_three", length(ov$all_three)), sort(ov$all_three), "",
    sprintf("[%s] n=%d", paste(display_name(algorithms[1]), display_name(algorithms[2]), sep = " & "), length(ov$ab)), sort(ov$ab), "",
    sprintf("[%s] n=%d", paste(display_name(algorithms[1]), display_name(algorithms[3]), sep = " & "), length(ov$ac)), sort(ov$ac), "",
    sprintf("[%s] n=%d", paste(display_name(algorithms[2]), display_name(algorithms[3]), sep = " & "), length(ov$bc)), sort(ov$bc), "",
    sprintf("[%s] n=%d", paste0("specific_", display_name(algorithms[1])), length(ov$specific_a)), sort(ov$specific_a), "",
    sprintf("[%s] n=%d", paste0("specific_", display_name(algorithms[2])), length(ov$specific_b)), sort(ov$specific_b), "",
    sprintf("[%s] n=%d", paste0("specific_", display_name(algorithms[3])), length(ov$specific_c)), sort(ov$specific_c)
  )
  writeLines(detail_lines, con = details_file)

  make_upset_plot(
    sets_by_alg,
    title = sprintf("%s %s overlaps across methods", mock, error_type),
    out_path = file.path(out_dir_local, sprintf("%s_upset.png", error_type))
  )

  # Common FASTA export with Biostrings and practically unbounded line width.
  common_dt <- truth_dt[seq_id %in% common_ids]
  common_dt[, header := sprintf("%s|origin=%s|mock=%s|status=%s|size=%s", seq_id, error_type, mock, status, ifelse(is.na(abundance), "NA", abundance))]
  common_fasta <- file.path(out_dir_local, sprintf("common_%s.fasta", error_type))
  write_fasta_unlimited(common_dt, common_fasta, name_col = "header", seq_col = "sequence")

  group_map <- data.table(
    seq_id = c(common_ids, ov$specific_a, ov$specific_b, ov$specific_c),
    group = c(
      rep("common", length(common_ids)),
      rep(paste0("specific_", display_name(algorithms[1])), length(ov$specific_a)),
      rep(paste0("specific_", display_name(algorithms[2])), length(ov$specific_b)),
      rep(paste0("specific_", display_name(algorithms[3])), length(ov$specific_c))
    )
  )

  if (nrow(group_map) == 0) {
    log_msg(sprintf("%s %s: no groups available for summary stats.", mock, error_type))
    return(list(success = TRUE, common_fasta = common_fasta))
  }

  # Use duckplyr for grouped summaries.
  joined <- duckplyr::as_duckdb_tibble(as.data.frame(group_map)) |>
    left_join(
      duckplyr::as_duckdb_tibble(as.data.frame(truth_dt[, .(seq_id, abundance, length)])),
      by = "seq_id"
    )

  summary_dt <- joined |>
    group_by(group) |>
    summarise(
      n_sequences = n(),
      abundance_n = sum(!is.na(abundance)),
      abundance_mean = mean(abundance, na.rm = TRUE),
      abundance_median = median(abundance, na.rm = TRUE),
      abundance_min = min(abundance, na.rm = TRUE),
      abundance_max = max(abundance, na.rm = TRUE),
      length_n = sum(!is.na(length)),
      length_mean = mean(length, na.rm = TRUE),
      length_median = median(length, na.rm = TRUE),
      length_min = min(length, na.rm = TRUE),
      length_max = max(length, na.rm = TRUE),
      .groups = "drop"
    ) |>
    as.data.frame() |>
    as.data.table()

  summary_cols <- c("abundance_mean", "abundance_median", "abundance_min", "abundance_max", "length_mean", "length_median", "length_min", "length_max")
  for (cn in summary_cols) summary_dt[is.infinite(get(cn)), (cn) := NA_real_]
  safe_write_csv(summary_dt, file.path(out_dir_local, sprintf("%s_summary_stats.csv", error_type)))

  metric_ab <- merge(group_map, truth_dt[, .(seq_id, abundance)], by = "seq_id", all.x = TRUE)
  metric_ab <- metric_ab[!is.na(abundance), .(group, value = abundance)]

  metric_len <- merge(group_map, truth_dt[, .(seq_id, length)], by = "seq_id", all.x = TRUE)
  metric_len <- metric_len[!is.na(length), .(group, value = length)]

  if (nrow(metric_ab) > 0) {
    make_raincloud(
      data.table(group = metric_ab$group, abundance = metric_ab$value),
      "abundance",
      sprintf("%s %s abundance", mock, error_type),
      file.path(out_dir_local, sprintf("%s_abundance_distribution.png", error_type))
    )
  }

  if (nrow(metric_len) > 0) {
    make_raincloud(
      data.table(group = metric_len$group, length = metric_len$value),
      "length",
      sprintf("%s %s length", mock, error_type),
      file.path(out_dir_local, sprintf("%s_length_distribution.png", error_type))
    )
  }

  tests_file <- file.path(out_dir_local, sprintf("%s_tests.txt", error_type))
  writeLines(c(sprintf("Statistical tests for %s %s", mock, error_type), ""), con = tests_file)
  if (nrow(metric_ab) > 1) run_stats_tests(metric_ab, "abundance", tests_file)
  if (nrow(metric_len) > 1) run_stats_tests(metric_len, "length", tests_file)

  list(success = TRUE, common_fasta = common_fasta)
}

build_blast_db_if_needed <- function() {
  db_prefix <- "/media/ali/HDD1/Leho_chimera/EUK"
  db_fasta <- "/media/ali/HDD1/Leho_chimera/EUK.fasta"
  needed <- paste0(db_prefix, c(".nhr", ".nin", ".nsq"))
  if (all(file.exists(needed))) {
    log_msg("BLAST database already indexed; skipping makeblastdb")
    return(invisible(db_prefix))
  }
  if (!file.exists(db_fasta)) halt_gracefully(paste("Missing BLAST reference FASTA:", db_fasta))
  run_cmd("makeblastdb", c("-in", db_fasta, "-dbtype", "nucl", "-out", db_prefix), fail_msg = "makeblastdb failed")
  db_prefix
}

first_two_words <- function(x) {
  toks <- str_extract_all(tolower(x), "[a-z][a-z0-9_.-]*")[[1]]
  if (length(toks) >= 2) return(paste(toks[1], toks[2]))
  if (length(toks) == 1) return(toks[1])
  ""
}

parse_origin_from_header <- function(h) {
  origin <- str_match(h, "origin=([^|]+)")[, 2]
  origin[is.na(origin)] <- "NA"
  origin
}

run_itsx_and_blast_for_mock <- function(mock, common_fn_fasta, common_fp_fasta, db_prefix) {
  itsx_mock_dir <- file.path(out_dir, "itsx", mock)
  blast_mock_dir <- file.path(out_dir, "blast", mock)
  dir.create(itsx_mock_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(blast_mock_dir, recursive = TRUE, showWarnings = FALSE)

  if (!file.exists(common_fn_fasta) || file.info(common_fn_fasta)$size == 0) {
    log_msg(sprintf("%s: missing/empty common FN FASTA; skipping Task 3 for this mock", mock))
    return(NULL)
  }
  if (!file.exists(common_fp_fasta) || file.info(common_fp_fasta)$size == 0) {
    log_msg(sprintf("%s: missing/empty common FP FASTA; skipping Task 3 for this mock", mock))
    return(NULL)
  }

  fn <- read_fasta_dt(common_fn_fasta)
  fp <- read_fasta_dt(common_fp_fasta)
  if (nrow(fn) == 0 && nrow(fp) == 0) {
    log_msg(sprintf("%s: both common FN and FP FASTAs are empty; skipping", mock))
    return(NULL)
  }

  combined <- rbindlist(list(fn, fp), fill = TRUE)
  combined <- unique(combined, by = "seq_id")
  combined[, header := ifelse(str_detect(header, "origin="), header, sprintf("%s|origin=NA|mock=%s", seq_id, mock))]

  combined_fasta <- file.path(itsx_mock_dir, "common_FN_FP_combined.fasta")
  write_fasta_unlimited(combined, combined_fasta, name_col = "header", seq_col = "sequence")

  itsx_prefix <- file.path(itsx_mock_dir, "itsx_out")
  its1_fa <- paste0(itsx_prefix, ".ITS1.fasta")
  its2_fa <- paste0(itsx_prefix, ".ITS2.fasta")

  if (!(file.exists(its1_fa) && file.info(its1_fa)$size > 0 && file.exists(its2_fa) && file.info(its2_fa)$size > 0)) {
    run_cmd(
      "ITSx",
      c(
        "-i", combined_fasta,
        "-o", itsx_prefix,
        "-t", "all",
        "--partial", "50",
        "--save_regions", "ITS1,ITS2",
        "--cpu", "8",
        "-E", "1e-5"
      ),
      fail_msg = sprintf("ITSx failed for %s", mock)
    )
  } else {
    log_msg(sprintf("%s: ITSx region files already exist and are non-empty; skipping ITSx run", mock))
  }

  if (!file.exists(its1_fa) || file.info(its1_fa)$size == 0) {
    log_msg(sprintf("%s: ITS1 output missing/empty; skipping BLAST ITS1", mock))
  }
  if (!file.exists(its2_fa) || file.info(its2_fa)$size == 0) {
    log_msg(sprintf("%s: ITS2 output missing/empty; skipping BLAST ITS2", mock))
  }

  run_blast_region <- function(region, input_fa) {
    result_file <- file.path(blast_mock_dir, sprintf("%s_blast_results.txt", region))
    best_file <- file.path(blast_mock_dir, sprintf("%s_best_hit.txt", region))

    if (!file.exists(input_fa) || file.info(input_fa)$size == 0) {
      log_msg(sprintf("%s %s: input missing/empty, BLAST skipped", mock, region))
      return(list(result = NA_character_, best = NA_character_))
    }

    if (!(file.exists(result_file) && file.info(result_file)$size > 0)) {
      tmp_out <- tempfile(pattern = paste0("blast_", region, "_"), fileext = ".txt")
      blast_outfmt <- shQuote(paste("6 delim=+", paste(blast_header, collapse = " ")))
      run_cmd(
        "blastn",
        c(
          "-query", input_fa,
          "-db", db_prefix,
          "-word_size", "7",
          "-task", "blastn",
          "-num_threads", "8",
          "-outfmt", blast_outfmt,
          "-evalue", "0.001",
          "-strand", "both",
          "-max_target_seqs", "10",
          "-max_hsps", "1",
          "-out", tmp_out
        ),
        fail_msg = sprintf("BLAST failed for %s %s", mock, region)
      )

      lines <- if (file.exists(tmp_out)) readLines(tmp_out, warn = FALSE) else character()
      if (length(lines) == 0) {
        log_msg(sprintf("%s %s: BLAST returned no hits", mock, region))
        return(list(result = NA_character_, best = NA_character_))
      }

      writeLines(c(paste(blast_header, collapse = "+"), lines), con = result_file)
      unlink(tmp_out)
    } else {
      log_msg(sprintf("%s %s: BLAST results already present; skipping blastn run", mock, region))
    }

    # Build first-hit file if needed.
    if (!(file.exists(best_file) && file.info(best_file)$size > 0)) {
      dt <- data.table::fread(result_file, sep = "+", header = TRUE, quote = "", fill = TRUE, encoding = "UTF-8")
      if (nrow(dt) == 0) {
        log_msg(sprintf("%s %s: no rows in BLAST result table", mock, region))
        return(list(result = result_file, best = NA_character_))
      }
      dt_best <- dt[!duplicated(qseqid)]
      fwrite(dt_best, best_file, sep = "+")
    }

    list(result = result_file, best = best_file)
  }

  b1 <- run_blast_region("ITS1", its1_fa)
  b2 <- run_blast_region("ITS2", its2_fa)

  if (is.na(b1$best) && is.na(b2$best)) {
    log_msg(sprintf("%s: both ITS1 and ITS2 BLAST best-hit outputs missing; halting this mock gracefully", mock))
    return(NULL)
  }

  origin_map <- data.table(seq_id = combined$seq_id, origin = parse_origin_from_header(combined$header))

  load_best <- function(path) {
    if (is.na(path) || !file.exists(path) || file.info(path)$size == 0) {
      return(data.table(qseqid = character(), stitle = character(), pident = numeric()))
    }
    dt <- fread(path, sep = "+", header = TRUE, quote = "", fill = TRUE, encoding = "UTF-8")
    if (!"qseqid" %in% names(dt)) return(data.table(qseqid = character(), stitle = character(), pident = numeric()))
    dt[, qseqid := sub("\\|origin=.*$", "", qseqid)]
    dt[, pident := suppressWarnings(as.numeric(pident))]
    dt[, .(qseqid, stitle, pident)]
  }

  its1_dt <- load_best(b1$best)
  its2_dt <- load_best(b2$best)

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  DBI::dbWriteTable(con, "origin_map", origin_map, overwrite = TRUE)
  DBI::dbWriteTable(con, "its1", its1_dt, overwrite = TRUE)
  DBI::dbWriteTable(con, "its2", its2_dt, overwrite = TRUE)

  join_sql <- "
WITH ids AS (
  SELECT seq_id FROM origin_map
  UNION
  SELECT qseqid AS seq_id FROM its1
  UNION
  SELECT qseqid AS seq_id FROM its2
)
SELECT
  ids.seq_id,
  COALESCE(o.origin, 'NA') AS origin,
  i1.stitle AS ITS1_top_hit,
  i1.pident AS ITS1_pident,
  i2.stitle AS ITS2_top_hit,
  i2.pident AS ITS2_pident
FROM ids
LEFT JOIN origin_map o ON ids.seq_id = o.seq_id
LEFT JOIN its1 i1 ON ids.seq_id = i1.qseqid
LEFT JOIN its2 i2 ON ids.seq_id = i2.qseqid
"

  summary_dt <- as.data.table(DBI::dbGetQuery(con, join_sql))
  if (nrow(summary_dt) == 0) {
    log_msg(sprintf("%s: BLAST summary join produced no rows", mock))
    return(NULL)
  }

  summary_dt[, pclass := fifelse(
    !is.na(ITS1_pident) & !is.na(ITS2_pident), pmin(ITS1_pident, ITS2_pident),
    fifelse(!is.na(ITS1_pident), ITS1_pident, ITS2_pident)
  )]
  summary_dt[, classification := fifelse(
    is.na(pclass), "no_hit",
    fifelse(pclass >= 97, "same_species_or_very_close",
            fifelse(pclass >= 90, "closely_related_species", "distant_or_potentially_novel"))
  )]

  summary_dt[, conflict_flag := "no"]
  summary_dt[!is.na(ITS1_top_hit) & !is.na(ITS2_top_hit), conflict_flag := mapply(
    function(a, b) ifelse(first_two_words(a) != "" && first_two_words(b) != "" && first_two_words(a) != first_two_words(b), "yes", "no"),
    ITS1_top_hit,
    ITS2_top_hit
  )]

  final_cols <- c("seq_id", "origin", "ITS1_top_hit", "ITS1_pident", "ITS2_top_hit", "ITS2_pident", "classification", "conflict_flag")
  summary_dt <- summary_dt[, ..final_cols]

  summary_csv <- file.path(blast_mock_dir, "blast_summary.csv")
  safe_write_csv(summary_dt, summary_csv)

  c1 <- summary_dt[, .N, by = classification]
  c2 <- summary_dt[, .N, by = conflict_flag]
  p1 <- ggplot(c1, aes(x = classification, y = N, fill = classification)) +
    geom_col() +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none") +
    labs(title = sprintf("%s BLAST classification", mock), x = "Classification", y = "Count")
  p2 <- ggplot(c2, aes(x = conflict_flag, y = N, fill = conflict_flag)) +
    geom_col() +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none") +
    labs(title = sprintf("%s ITS1/ITS2 conflict", mock), x = "Conflict flag", y = "Count")

  ggsave(
    file.path(blast_mock_dir, "blast_classification_summary.png"),
    p1 + p2 + patchwork::plot_layout(widths = c(2, 1)),
    width = 12,
    height = 5,
    dpi = 300
  )

  log_msg(sprintf("Task 3 complete for %s: %s", mock, summary_csv))
  summary_dt
}

main <- function() {
  log_msg("Starting chimera analysis pipeline (R)")
  check_required_tools()

  pred_files <- discover_fn_fp_inputs()

  fn_success <- list()
  fp_success <- list()
  fn_common <- list()
  fp_common <- list()

  for (mock in mocks) {
    truth_path <- file.path(root_dir, paste0(mock, ".fasta"))
    truth <- read_fasta_dt(truth_path)
    truth[, status := extract_status(header)]
    truth[, abundance := extract_abundance(header)]

    true_chim <- truth[status == "chimeric", unique(seq_id)]
    true_nonchim <- truth[status == "nonchimeric", unique(seq_id)]

    fn_sets <- list()
    fp_sets <- list()
    for (alg in algorithms) {
      pred <- read_fasta_dt(pred_files[[mock]][[alg]])
      pred_ids <- unique(pred$seq_id)
      fn_sets[[alg]] <- setdiff(true_chim, pred_ids)
      fp_sets[[alg]] <- intersect(pred_ids, true_nonchim)
    }

    fn_result <- analyze_error_type(mock, "FN", fn_sets, truth, file.path(out_dir, "FN"))
    fp_result <- analyze_error_type(mock, "FP", fp_sets, truth, file.path(out_dir, "FP"))

    fn_success[[mock]] <- isTRUE(fn_result$success)
    fp_success[[mock]] <- isTRUE(fp_result$success)
    fn_common[[mock]] <- fn_result$common_fasta
    fp_common[[mock]] <- fp_result$common_fasta

    cat(sprintf("Task 1 complete for %s: FN output in %s\n", mock, file.path(out_dir, "FN", mock)))
    cat(sprintf("Task 2 complete for %s: FP output in %s\n", mock, file.path(out_dir, "FP", mock)))
  }

  if (!any(unlist(fn_success)) || !any(unlist(fp_success))) {
    halt_gracefully("No valid common FN/FP outputs found for any mock; stopping before ITSx/BLAST.")
  }

  db_prefix <- build_blast_db_if_needed()
  blast_summaries <- list()
  for (mock in mocks) {
    blast_summaries[[mock]] <- run_itsx_and_blast_for_mock(mock, fn_common[[mock]], fp_common[[mock]], db_prefix)
  }

  valid_summaries <- Filter(Negate(is.null), blast_summaries)
  if (length(valid_summaries) == 0) {
    halt_gracefully("Task 3 produced no BLAST summaries; halting gracefully.")
  }

  combined <- rbindlist(valid_summaries, fill = TRUE)
  safe_write_csv(combined, file.path(out_dir, "blast", "blast_summary.csv"))
  cat(sprintf("Task 3 complete: BLAST outputs in %s\n", file.path(out_dir, "blast")))
  log_msg("Pipeline completed successfully")
}

tryCatch(
  main(),
  error = function(e) {
    halt_gracefully(paste("Unhandled error:", conditionMessage(e)))
  }
)

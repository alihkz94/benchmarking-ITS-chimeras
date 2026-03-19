#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

root_dir <- normalizePath(".", winslash = "/", mustWork = TRUE)
out_base <- file.path(root_dir, "chimera_analysis_output", "comparison_variants")
log_path <- file.path(out_base, "variant_comparison.log")
mocks <- c("MOCK_1", "MOCK_2")

dir.create(out_base, recursive = TRUE, showWarnings = FALSE)
writeLines(character(), con = log_path)

log_msg <- function(msg) {
  line <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)
  cat(line, "\n", sep = "")
  cat(line, "\n", file = log_path, append = TRUE)
}

halt <- function(msg, code = 1L) {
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
  if (length(out) > 0) cat(paste(out, collapse = "\n"), "\n", file = log_path, append = TRUE)
  if (status != 0L) {
    if (is.null(fail_msg)) fail_msg <- paste("Command failed:", full_cmd)
    halt(fail_msg)
  }
  invisible(out)
}

ensure_pkg <- function(pkg, bioc = FALSE) {
  if (!require(pkg, quietly = TRUE, character.only = TRUE)) {
    if (bioc) {
      if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
  if (!require(pkg, quietly = TRUE, character.only = TRUE)) halt(paste("Missing package:", pkg))
}

for (pkg in c("data.table", "stringr", "ComplexUpset", "ggplot2", "svglite")) ensure_pkg(pkg)
ensure_pkg("Biostrings", bioc = TRUE)
ensure_pkg("dada2", bioc = TRUE)

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(ComplexUpset)
  library(ggplot2)
  library(Biostrings)
  library(dada2)
})

extract_id <- function(h) sub("[;|].*$", "", h)
extract_status <- function(h) {
  m <- stringr::str_match(h, "status=([^;|]+)")[, 2]
  m[is.na(m)] <- "unknown"
  m
}
extract_size <- function(h) {
  m <- suppressWarnings(as.numeric(stringr::str_match(h, "size=([^;|]+)")[, 2]))
  m[is.na(m)] <- 1
  m
}

read_truth <- function(mock) {
  fasta <- file.path(root_dir, paste0(mock, ".fasta"))
  if (!file.exists(fasta)) halt(paste("Missing truth FASTA:", fasta))
  x <- Biostrings::readDNAStringSet(fasta, use.names = TRUE)
  dt <- data.table(
    header = names(x),
    seq_id = extract_id(names(x)),
    status = extract_status(names(x)),
    sequence = as.character(x),
    size = extract_size(names(x))
  )
  dt
}

write_fasta <- function(dt, path, header_col = "header", seq_col = "sequence") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  seqs <- Biostrings::DNAStringSet(dt[[seq_col]])
  names(seqs) <- dt[[header_col]]
  Biostrings::writeXStringSet(seqs, filepath = path, width = 200001L)
}

ensure_vsearch_defaults <- function(mock) {
  in_fa <- file.path(root_dir, paste0(mock, ".fasta"))

  uchime_dir <- file.path(root_dir, "chimera_analysis_output", "default_predictions", "uchime", mock)
  chd_dir <- file.path(root_dir, "chimera_analysis_output", "default_predictions", "chimeras_denovo", mock)
  dir.create(uchime_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(chd_dir, recursive = TRUE, showWarnings = FALSE)

  uchime_chim <- file.path(uchime_dir, paste0(mock, "_uchime_default_chimeras.fasta"))
  uchime_non <- file.path(uchime_dir, paste0(mock, "_uchime_default_nonchimeras.fasta"))
  if (!file.exists(uchime_chim)) {
    if (nchar(Sys.which("vsearch")) == 0) {
      halt(paste("vsearch not found; cannot generate missing default uchime output for", mock))
    }
    run_cmd(
      "vsearch",
      c("--uchime_denovo", in_fa, "--chimeras", uchime_chim, "--nonchimeras", uchime_non),
      fail_msg = paste("Failed to run uchime default for", mock)
    )
  }

  chd_chim <- file.path(chd_dir, paste0(mock, "_chimeras_denovo_default_chimeras.fasta"))
  chd_non <- file.path(chd_dir, paste0(mock, "_chimeras_denovo_default_nonchimeras.fasta"))
  if (!file.exists(chd_chim)) {
    if (nchar(Sys.which("vsearch")) == 0) {
      halt(paste("vsearch not found; cannot generate missing default chimeras_denovo output for", mock))
    }
    run_cmd(
      "vsearch",
      c("--chimeras_denovo", in_fa, "--chimeras", chd_chim, "--nonchimeras", chd_non),
      fail_msg = paste("Failed to run chimeras_denovo default for", mock)
    )
  }

  list(uchime = uchime_chim, chimeras_denovo = chd_chim)
}

ensure_dada2_default <- function(mock) {
  out_dir <- file.path(root_dir, "chimera_analysis_output", "default_predictions", "dada2", mock)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_chim <- file.path(out_dir, paste0(mock, "_removeBimeraDenovo_default_chimeras.fasta"))
  out_non <- file.path(out_dir, paste0(mock, "_removeBimeraDenovo_default_nonchimeras.fasta"))

  if (file.exists(out_chim) && file.exists(out_non)) return(out_chim)

  truth <- read_truth(mock)
  seq_abund <- truth[, .(abundance = sum(size)), by = sequence]
  sample_counts <- as.integer(seq_abund$abundance)
  names(sample_counts) <- seq_abund$sequence
  seqtab <- dada2::makeSequenceTable(list(sample1 = sample_counts))

  # Default removeBimeraDenovo behavior for comparison against optimized results.
  seqtab_nonchim <- dada2::removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE, verbose = FALSE)
  chim_seqs <- setdiff(colnames(seqtab), colnames(seqtab_nonchim))
  truth[, is_chim := sequence %in% chim_seqs]

  chim_dt <- truth[is_chim == TRUE, .(header, sequence)]
  non_dt <- truth[is_chim == FALSE, .(header, sequence)]

  write_fasta(chim_dt, out_chim)
  write_fasta(non_dt, out_non)
  out_chim
}

read_pred_ids <- function(path) {
  if (!file.exists(path) || file.info(path)$size == 0) return(character())
  x <- Biostrings::readDNAStringSet(path, use.names = TRUE)
  unique(extract_id(names(x)))
}

pretty_method_label <- function(x) {
  x <- stringr::str_replace(x, "_default$", "\n(default)")
  x <- stringr::str_replace(x, "_optimized$", "\n(optimized)")
  x <- stringr::str_replace_all(x, "_", " ")
  x
}

build_set_map <- function(mock) {
  truth <- read_truth(mock)
  true_chim <- unique(truth[status == "chimeric", seq_id])
  true_non <- unique(truth[status == "nonchimeric", seq_id])

  defaults <- ensure_vsearch_defaults(mock)
  dada2_default <- ensure_dada2_default(mock)

  files <- list(
    removeBimeraDenovo_default = dada2_default,
    removeBimeraDenovo_optimized = file.path(root_dir, "optimization_results_dada2", mock, paste0(mock, "_chimeras.fasta")),
    uchime_denovo_default = defaults$uchime,
    uchime_denovo_optimized = file.path(root_dir, "chimera_analysis_output", "intermediate_predictions", "uchime", mock, paste0(mock, "_uchime_chimeras.fasta")),
    chimeras_denovo_default = defaults$chimeras_denovo,
    chimeras_denovo_optimized = file.path(root_dir, "chimera_analysis_output", "intermediate_predictions", "chimeras_denovo", mock, paste0(mock, "_chimeras_denovo_chimeras.fasta"))
  )

  for (nm in names(files)) {
    if (!file.exists(files[[nm]])) halt(paste("Missing prediction file for", nm, "in", mock, ":", files[[nm]]))
  }

  fn_sets <- list()
  fp_sets <- list()
  counts <- data.table(method = character(), n_predicted_chimeras = integer(), n_fn = integer(), n_fp = integer())

  for (nm in names(files)) {
    pred_ids <- read_pred_ids(files[[nm]])
    fn <- setdiff(true_chim, pred_ids)
    fp <- intersect(true_non, pred_ids)
    fn_sets[[nm]] <- fn
    fp_sets[[nm]] <- fp
    counts <- rbind(counts, data.table(method = nm, n_predicted_chimeras = length(pred_ids), n_fn = length(fn), n_fp = length(fp)))
  }

  list(fn = fn_sets, fp = fp_sets, counts = counts, files = files)
}

make_upset <- function(set_map, title, out_png, out_svg) {
  ids <- sort(unique(unlist(set_map, use.names = FALSE)))
  if (length(ids) == 0) {
    log_msg(paste("No IDs available for", title, "- skipping plot"))
    return(invisible(NULL))
  }
  dt <- data.table(seq_id = ids)
  for (nm in names(set_map)) dt[, (nm) := seq_id %in% set_map[[nm]]]
  set_cols <- setdiff(names(dt), "seq_id")

  # Prettify method labels in the plot while preserving internal method keys in CSV outputs.
  plot_df <- as.data.frame(dt)
  pretty_cols <- vapply(set_cols, pretty_method_label, character(1))
  names(plot_df)[match(set_cols, names(plot_df))] <- pretty_cols

  p <- ComplexUpset::upset(
    plot_df,
    pretty_cols,
    base_annotations = list(
      "Intersection size" = ComplexUpset::intersection_size(text = list(size = 3.8, vjust = -0.25, hjust = 0, angle = 45))
    ),
    themes = ComplexUpset::upset_default_themes(text = element_text(size = 12)),
    width_ratio = 0.25,
    min_size = 1
  ) +
    labs(title = title) +
    theme(
      text = element_text(family = "Helvetica", colour = "#111827"),
      plot.title = element_text(face = "bold", size = 16, hjust = 0),
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#d1d5db", linewidth = 0.25),
      axis.text = element_text(colour = "#1f2937", size = 11),
      axis.title = element_text(colour = "#111827", size = 12, face = "bold")
    )

  ggsave(out_png, p, width = 13, height = 7, dpi = 600, bg = "white")
  ggsave(out_svg, p, width = 13, height = 7, bg = "white")
}

main <- function() {
  log_msg("Starting variant comparison with default + optimized methods")

  for (mock in mocks) {
    log_msg(paste("Processing", mock))
    out_dir <- file.path(out_base, mock)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    res <- build_set_map(mock)

    fwrite(res$counts, file.path(out_dir, "method_variant_counts.csv"))
    fwrite(data.table(method = names(res$files), file = unname(unlist(res$files))), file.path(out_dir, "method_variant_input_files.csv"))

    make_upset(
      res$fn,
      sprintf("%s FN: default vs optimized method overlaps", mock),
      file.path(out_dir, "FN_upset_default_vs_optimized_600dpi.png"),
      file.path(out_dir, "FN_upset_default_vs_optimized.svg")
    )
    make_upset(
      res$fp,
      sprintf("%s FP: default vs optimized method overlaps", mock),
      file.path(out_dir, "FP_upset_default_vs_optimized_600dpi.png"),
      file.path(out_dir, "FP_upset_default_vs_optimized.svg")
    )

    cat(sprintf("Variant comparison complete for %s -> %s\n", mock, out_dir))
  }
  log_msg("Variant comparison completed successfully")
}

tryCatch(main(), error = function(e) halt(paste("Unhandled error:", conditionMessage(e))))

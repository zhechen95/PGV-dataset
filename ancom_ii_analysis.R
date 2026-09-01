#!/usr/bin/env Rscript

# ANCOM-II differential-vOTU analysis using raw counts.
# Requires the archived ANCOM-II ancom.R file from ANCOM-Code-Archive.
# Usage: Rscript ancom_ii_analysis.R counts.tsv metadata.tsv ancom.R output_dir
# Metadata columns used by default: sample_id, cohort, gut_location, age, gender.

suppressPackageStartupMessages({
  library(tidyverse)
  library(nlme)
  library(compositions)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Usage: Rscript ancom_ii_analysis.R counts.tsv metadata.tsv ancom.R output_dir")
count_file <- args[1]
metadata_file <- args[2]
ancom_program <- args[3]
out_dir <- args[4]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
source(ancom_program)

counts <- read.delim(count_file, check.names = FALSE, stringsAsFactors = FALSE)
rownames(counts) <- counts[[1]]
counts <- counts[-1]
metadata <- read.delim(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
names(metadata)[1] <- "sample_id"
if (anyNA(counts) || any(as.matrix(counts) < 0)) stop("ANCOM-II requires nonnegative raw counts.")

run_ancom <- function(feature_table, meta_data, main_var, adj_formula, rand_formula, prefix) {
  needed <- c("sample_id", main_var)
  if (!all(needed %in% names(meta_data))) stop("Missing metadata column for ", prefix)
  prepro <- feature_table_pre_process(
    feature_table = feature_table,
    meta_data = meta_data,
    sample_var = "sample_id",
    group_var = main_var,
    out_cut = 0.05,
    zero_cut = 0.90,
    lib_cut = 0,
    neg_lb = TRUE
  )
  fit <- ANCOM(
    feature_table = prepro$feature_table,
    meta_data = prepro$meta_data,
    struc_zero = prepro$structure_zeros,
    main_var = main_var,
    p_adj_method = "BH",
    alpha = 0.05,
    adj_formula = adj_formula,
    rand_formula = rand_formula,
    lme_control = list(maxIter = 100, msMaxIter = 100, opt = "optim")
  )
  result <- fit$out
  result$vOTU <- rownames(result)
  # The manuscript's w0=0.9 criterion corresponds to detected_0.9.
  write.table(result, file.path(out_dir, paste0(prefix, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

run_pairwise_ancom <- function(feature_table, meta_data, main_var,
                               adj_formula, rand_formula, prefix) {
  groups <- sort(unique(meta_data[[main_var]][!is.na(meta_data[[main_var]])]))
  if (length(groups) < 2L) return(invisible(NULL))
  for (pair in combn(groups, 2L, simplify = FALSE)) {
    keep <- meta_data[[main_var]] %in% pair
    pair_meta <- droplevels(meta_data[keep, , drop = FALSE])
    pair_samples <- intersect(pair_meta$sample_id, colnames(feature_table))
    pair_meta <- pair_meta[match(pair_samples, pair_meta$sample_id), , drop = FALSE]
    pair_counts <- feature_table[, pair_samples, drop = FALSE]
    label <- gsub("[^A-Za-z0-9_.-]", "_", paste(pair, collapse = "_vs_"))
    run_ancom(pair_counts, pair_meta, main_var, adj_formula, rand_formula,
              paste0(prefix, "_", label))
  }
}

# Pig-cohort comparison: adjust for gut location and age; retain the stated
# gender random effect. Verify that this matches the model actually analyzed.
run_ancom(counts, metadata, main_var = "cohort",
          adj_formula = "gut_location + age", rand_formula = "~ 1 | gender",
          prefix = "ANCOMII_cohort_w0.9")
run_pairwise_ancom(counts, metadata, main_var = "cohort",
                   adj_formula = "gut_location + age", rand_formula = "~ 1 | gender",
                   prefix = "ANCOMII_cohort_posthoc_w0.9")

# Gut-location comparison: adjust for age and retain the stated gender effect.
run_ancom(counts, metadata, main_var = "gut_location",
          adj_formula = "age", rand_formula = "~ 1 | gender",
          prefix = "ANCOMII_gut_location_w0.9")
run_pairwise_ancom(counts, metadata, main_var = "gut_location",
                   adj_formula = "age", rand_formula = "~ 1 | gender",
                   prefix = "ANCOMII_gut_location_posthoc_w0.9")

#!/usr/bin/env Rscript

# Core community analyses for the PGVcom50 vOTU abundance matrix.
# Counts: rows=vOTUs, columns=samples, first column=vOTU ID.
# Metadata: first column=sample ID; may contain cohort, gut_location and age.
# Taxonomy: first column=vOTU ID and a column named family.
# Usage: Rscript statistical_analysis.R counts.tsv metadata.tsv taxonomy.tsv output_dir [bacteria_counts.tsv]

suppressPackageStartupMessages({
  library(vegan)
  library(ape)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L) {
  stop("Usage: Rscript statistical_analysis.R counts.tsv metadata.tsv taxonomy.tsv output_dir [bacteria_counts.tsv]")
}

count_file <- args[1]
metadata_file <- args[2]
taxonomy_file <- args[3]
out_dir <- args[4]
bacteria_file <- if (length(args) >= 5L) args[5] else NA_character_
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_feature_table <- function(path) {
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(x) <- x[[1]]
  x <- as.matrix(x[-1])
  storage.mode(x) <- "numeric"
  x
}

counts <- read_feature_table(count_file)
metadata <- read.delim(metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
taxonomy <- read.delim(taxonomy_file, check.names = FALSE, stringsAsFactors = FALSE)
names(metadata)[1] <- "sample_id"
names(taxonomy)[1] <- "vOTU"
stopifnot(!anyDuplicated(rownames(counts)), !anyDuplicated(metadata$sample_id))

samples <- intersect(colnames(counts), metadata$sample_id)
if (length(samples) < 2L) stop("Fewer than two matched samples.")
counts <- counts[, samples, drop = FALSE]
metadata <- metadata[match(samples, metadata$sample_id), , drop = FALSE]
if (anyNA(counts) || any(counts < 0)) stop("Counts must be nonnegative and nonmissing.")

# Prevalence and relative abundance of each vOTU.
prevalence <- data.frame(
  vOTU = rownames(counts),
  detected_samples = rowSums(counts > 0),
  prevalence = rowMeans(counts > 0),
  row.names = NULL
)
write.table(prevalence, file.path(out_dir, "vOTU_prevalence.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

lib_size <- colSums(counts)
if (any(lib_size == 0)) stop("At least one sample has zero total abundance.")
relative <- sweep(counts, 2, lib_size, "/")
write.table(cbind(vOTU = rownames(relative), relative),
            file.path(out_dir, "vOTU_relative_abundance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Sum vOTUs belonging to the same family and retain the top 20 by mean abundance.
if (!"family" %in% names(taxonomy)) stop("Taxonomy table requires a column named 'family'.")
family <- taxonomy$family[match(rownames(relative), taxonomy$vOTU)]
family[is.na(family) | family == ""] <- "Unassigned"
family_relative <- rowsum(relative, group = family, reorder = FALSE)
family_order <- order(rowMeans(family_relative), decreasing = TRUE)
top_family <- family_relative[head(family_order, 20L), , drop = FALSE]
write.table(cbind(family = rownames(top_family), top_family),
            file.path(out_dir, "top20_family_relative_abundance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Alpha diversity and nonparametric group comparisons.
alpha <- data.frame(
  sample_id = samples,
  Shannon = vegan::diversity(t(counts), index = "shannon"),
  Chao1 = vegan::estimateR(t(counts))["S.chao1", ],
  Simpson = vegan::diversity(t(counts), index = "simpson"),
  row.names = NULL
)
alpha <- merge(metadata, alpha, by = "sample_id", sort = FALSE)
write.table(alpha, file.path(out_dir, "alpha_diversity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

test_rows <- list()
for (variable in intersect(c("cohort", "gut_location", "age"), names(alpha))) {
  for (metric in c("Shannon", "Chao1", "Simpson")) {
    dat <- alpha[!is.na(alpha[[variable]]) & !is.na(alpha[[metric]]), , drop = FALSE]
    if (length(unique(dat[[variable]])) < 2L) next
    kw <- kruskal.test(dat[[metric]] ~ factor(dat[[variable]]))
    test_rows[[length(test_rows) + 1L]] <- data.frame(
      variable = variable, metric = metric, comparison = "global_Kruskal-Wallis",
      statistic = unname(kw$statistic), p_value = kw$p.value, p_adjusted = NA_real_
    )
    pw <- pairwise.wilcox.test(dat[[metric]], dat[[variable]], p.adjust.method = "BH", exact = FALSE)
    idx <- which(!is.na(pw$p.value), arr.ind = TRUE)
    if (nrow(idx)) {
      test_rows[[length(test_rows) + 1L]] <- data.frame(
        variable = variable, metric = metric,
        comparison = paste(rownames(pw$p.value)[idx[, 1]], colnames(pw$p.value)[idx[, 2]], sep = " vs "),
        statistic = NA_real_, p_value = NA_real_, p_adjusted = pw$p.value[idx]
      )
    }
  }
}
if (length(test_rows)) {
  write.table(do.call(rbind, test_rows), file.path(out_dir, "alpha_group_tests.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# Bray-Curtis PCoA.
bray <- vegan::vegdist(t(relative), method = "bray")
pcoa_fit <- ape::pcoa(bray)
pcoa <- data.frame(
  sample_id = rownames(pcoa_fit$vectors),
  PCoA1 = pcoa_fit$vectors[, 1],
  PCoA2 = pcoa_fit$vectors[, 2],
  row.names = NULL
)
pcoa <- merge(metadata, pcoa, by = "sample_id", sort = FALSE)
write.table(pcoa, file.path(out_dir, "bray_curtis_pcoa.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

group_var <- intersect(c("cohort", "gut_location", "age"), names(pcoa))[1]
if (!is.na(group_var)) {
  explained <- 100 * pcoa_fit$values$Relative_eig[1:2]
  p <- ggplot(pcoa, aes(x = PCoA1, y = PCoA2, color = .data[[group_var]])) +
    geom_point(size = 2.5) + theme_bw() +
    labs(x = sprintf("PCoA1 (%.2f%%)", explained[1]),
         y = sprintf("PCoA2 (%.2f%%)", explained[2]), color = group_var)
  ggsave(file.path(out_dir, "bray_curtis_pcoa.pdf"), p, width = 6, height = 5)
}

# Optional Procrustes comparison with a bacterial abundance table.
if (!is.na(bacteria_file)) {
  bacteria <- read_feature_table(bacteria_file)
  shared <- intersect(samples, colnames(bacteria))
  if (length(shared) < 3L) stop("Procrustes analysis requires at least three matched samples.")
  virus_ord <- ape::pcoa(vegan::vegdist(t(relative[, shared, drop = FALSE]), "bray"))$vectors[, 1:2]
  bacteria_lib <- colSums(bacteria[, shared, drop = FALSE])
  if (any(bacteria_lib == 0)) stop("A bacterial sample has zero total abundance.")
  bacteria_rel <- sweep(bacteria[, shared, drop = FALSE], 2, bacteria_lib, "/")
  bacteria_ord <- ape::pcoa(vegan::vegdist(t(bacteria_rel), "bray"))$vectors[, 1:2]
  proc_test <- vegan::protest(virus_ord, bacteria_ord, permutations = 999)
  write.table(data.frame(correlation = unname(proc_test$t0), p_value = proc_test$signif,
                         permutations = 999), file.path(out_dir, "virus_bacteria_procrustes.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

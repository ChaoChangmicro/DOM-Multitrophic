# Figure 1d and Table S4. The permutation unit is a sample, not a pair of samples.
if (!requireNamespace("vegan", quietly = TRUE)) stop("Stage 'distance' requires the R package vegan.")
pairs <- read_input("field_pairwise_distances.csv.gz", sample_ids = TRUE)
rows <- list()
for (taxon in unique(pairs$type)) {
  for (season in unique(pairs$season)) {
    for (axis in unique(pairs$p)) {
      sample_pairs <- pairs[pairs$type == taxon & pairs$season == season & pairs$p == axis, ]
      n <- (1 + sqrt(1 + 8 * nrow(sample_pairs))) / 2
      stopifnot(n == round(n))
      as_lower_dist <- function(values) {
        matrix <- matrix(0, n, n)
        matrix[lower.tri(matrix)] <- values
        as.dist(matrix)
      }
      fit <- lm(I(1 - bray) ~ dist, data = sample_pairs)
      set.seed(20261014)
      mantel <- vegan::mantel(as_lower_dist(sample_pairs$bray), as_lower_dist(sample_pairs$dist),
                              method = "pearson", permutations = 9999)
      interval <- confint(fit)[2, ]
      rows[[length(rows) + 1L]] <- data.frame(
        taxon, season, axis, n_samples = n, n_pairs = nrow(sample_pairs),
        slope = unname(coef(fit)[2]), ci_low = interval[1], ci_high = interval[2],
        r2 = summary(fit)$r.squared, p_naive_pairwise = summary(fit)$coefficients[2, 4],
        mantel_r = unname(mantel$statistic), p_mantel = mantel$signif, permutations = 9999)
    }
  }
}
results <- do.call(rbind, rows)
results$axis <- sub("^all_", "", results$axis)
results$q_mantel <- p.adjust(results$p_mantel, "BH")
save_table(results, "Table_S4_distance_decay.csv")

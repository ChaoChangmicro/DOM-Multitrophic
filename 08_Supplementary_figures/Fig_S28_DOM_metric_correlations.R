# Figure S28 and Table S51. Each seasonal matrix includes both symmetric halves.
field <- read_input("field_matched_profiles.csv")
metrics <- c("Mol_Richness", "Mol_Shannon", "RaoQ_HC", "RaoQ_NC", "RaoQ_AImod", "RaoQ_NOSC")
labels <- setNames(c("Richness", "Shannon", "RaoQ(H/C)", "RaoQ(N/C)", "RaoQ(AImod)", "RaoQ(NOSC)"), metrics)
rows <- list()
for (season in c("Spring", "Autumn")) {
  samples <- field[field$season == season, ]
  for (x in metrics) {
    for (y in metrics) {
      rho <- 1
      p <- NA_real_
      if (x != y) {
        test <- cor.test(samples[[x]], samples[[y]], method = "spearman", exact = FALSE)
        rho <- unname(test$estimate)
        p <- test$p.value
      }
      rows[[length(rows) + 1L]] <- data.frame(Season = season, Metric_x = unname(labels[x]),
                                              Metric_y = unname(labels[y]), rho, p_raw = p, n = nrow(samples))
    }
  }
}
save_table(do.call(rbind, rows), "Table_S51_dom_metric_correlations.csv")

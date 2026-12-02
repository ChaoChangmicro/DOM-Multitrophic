# Figure 5b, Figures S17–S18, Tables S21–S22. Correlation is calculated on observed
# field profiles. The station, not the individual seasonal visit, is the bootstrap unit.
field <- read_input("field_matched_profiles.csv")
dom <- c("Mol_Richness", "Mol_Shannon", "RaoQ_HC", "RaoQ_NC", "RaoQ_AImod", "RaoQ_NOSC")
biological <- grep("_(Richness|Shannon)$", setdiff(names(field), dom), value = TRUE)
modules <- grep("^M[0-9]{5}$", names(field), value = TRUE)
predictors <- c(biological, modules)
stopifnot(nrow(field) == 132, !anyDuplicated(field$Sample_ID),
          length(biological) == 12, length(modules) == 16,
          all(complete.cases(field[c(predictors, dom, "Station_ID")])))

compare_profiles <- function(samples, season) {
  rows <- list()
  for (predictor in predictors) {
    for (response in dom) {
      test <- cor.test(samples[[predictor]], samples[[response]], method = "spearman", exact = FALSE)
      rows[[length(rows) + 1L]] <- data.frame(
        Predictor = predictor, Response = response, Season = season, n = nrow(samples),
        Rho = unname(test$estimate), P_raw = test$p.value,
        Side = if (predictor %in% biological) "Biology_DOM" else "Genes_DOM")
    }
  }
  do.call(rbind, rows)
}
pooled <- compare_profiles(field, "Pooled")
pooled$Displayed <- pooled$P_raw < .10
set.seed(20261027)
stations <- unique(field$Station_ID)
station_visits <- split(seq_len(nrow(field)), field$Station_ID)
bootstrap <- replicate(999L, {
  draw <- sample(stations, length(stations), replace = TRUE)
  observations <- unlist(station_visits[draw], use.names = FALSE)
  cor(field[observations, predictors], field[observations, dom], method = "spearman")
})
for (i in seq_len(nrow(pooled))) {
  rho <- bootstrap[pooled$Predictor[i], pooled$Response[i], ]
  interval <- quantile(rho[is.finite(rho)], c(.025, .975), names = FALSE)
  pooled$Cluster_CI95_low[i] <- interval[1]
  pooled$Cluster_CI95_high[i] <- interval[2]
  pooled$Cluster_bootstrap_valid[i] <- sum(is.finite(rho))
}
save_table(pooled, "Table_S21_pooled_field_associations.csv")
seasonal <- lapply(c("Spring", "Autumn"), function(season) {
  compare_profiles(field[field$season == season, ], season)
})
save_table(do.call(rbind, seasonal), "Table_S22_seasonal_field_associations.csv")

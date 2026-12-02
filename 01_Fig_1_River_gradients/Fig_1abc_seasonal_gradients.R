# Tables S1–S3. CDDU is transformed before fitting each season separately.
diversity <- read_input("field_diversity.csv", sample_ids = TRUE)
traits <- read_input("field_mean_traits.csv", sample_ids = TRUE)
stopifnot(!anyDuplicated(rownames(diversity)), setequal(rownames(diversity), rownames(traits)))
seasons <- c("Spring", "Autumn")
stopifnot(identical(as.integer(table(factor(diversity$season, levels = seasons))), c(68L, 64L)))
metrics <- setdiff(names(diversity), c("season", "Network"))
descriptive <- list()
for (group in c("All", seasons)) {
  subset <- if (group == "All") diversity else diversity[diversity$season == group, ]
  for (metric in metrics) {
    descriptive[[length(descriptive) + 1L]] <- cbind(group, metric, summarize_values(subset[[metric]]))
  }
}
save_table(do.call(rbind, descriptive), "Table_S1_diversity_summaries.csv")

fit_gradients <- function(input) {
  rows <- list()
  for (season in seasons) {
    samples <- input[input$season == season, ]
    log_network <- log1p(samples$Network)
    for (metric in setdiff(names(samples), c("season", "Network"))) {
      model <- lm(samples[[metric]] ~ log_network)
      fit <- summary(model)
      slope <- coef(model)[2]
      ci <- confint(model)[2, ]
      # HC3 uses the leverage-adjusted residual for each observation.
      design <- model.matrix(model)
      bread <- solve(crossprod(design))
      leverage_adjusted <- residuals(model) / (1 - hatvalues(model))
      hc3 <- bread %*% crossprod(design * leverage_adjusted) %*% bread
      rows[[length(rows) + 1L]] <- data.frame(
        season, metric, n = nobs(model), slope = unname(slope), se = fit$coefficients[2, 2],
        ci_low = ci[1], ci_high = ci[2], t = fit$coefficients[2, 3], df = df.residual(model),
        p = fit$coefficients[2, 4], r2 = fit$r.squared, adj_r2 = fit$adj.r.squared,
        p_HC3 = 2 * pt(-abs(slope / sqrt(hc3[2, 2])), df.residual(model)),
        shapiro_p = shapiro.test(residuals(model))$p.value)
    }
  }
  do.call(rbind, rows)
}
gradients <- fit_gradients(diversity)
dom <- c("S(Mol)", "H(Mol)", "FD(N/C)", "FD(H/C)", "DF(AImod)", "DF(NOSC)")
gradients$family <- ifelse(gradients$metric %in% dom, "DOM_12", "Biology_24")
gradients$q <- ave(gradients$p, gradients$family, FUN = function(p) p.adjust(p, "BH"))
save_table(gradients, "Table_S2_seasonal_gradients.csv")
mean_traits <- fit_gradients(traits)
mean_traits$q <- p.adjust(mean_traits$p, "BH")
save_table(mean_traits, "Table_S3_mean_trait_gradients.csv")

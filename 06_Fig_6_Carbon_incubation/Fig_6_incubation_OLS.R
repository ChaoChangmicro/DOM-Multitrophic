# Figure 6. Biological network/gene values vary by bottle. Each substrate has one
# day-28 minus day-0 DOM contrast. Both levels of the published analysis are retained.
bottles <- read_input("incubation_bottles.csv")
families <- read_input("incubation_carbon_classes.csv")
classes <- c("Recalcitrant", "Labile")
associations <- c("Overall_CTAs", "Positive_CTAs", "Negative_CTAs",
                  "Overall_WTAs", "Positive_WTAs", "Negative_WTAs")
total <- c("Overall_CTAs", "Overall_WTAs")
gene_diversity <- "Carbon_KO_Shannon"
dom <- c("Delta_RaoQ_HC", "Delta_RaoQ_NC", "Delta_RaoQ_AImod", "Delta_RaoQ_NOSC")
modules <- grep("^M[0-9]{5}$", names(bottles), value = TRUE)
stopifnot(nrow(bottles) == 17L, !anyDuplicated(bottles$sample), !"F-28-1" %in% bottles$sample,
          setequal(bottles$treatment, LETTERS[1:6]), length(modules) == 16L,
          all(table(factor(bottles$carbon_class, levels = classes)) == c(9L, 8L)),
          all(bottles$Overall_CTAs == bottles$Positive_CTAs + bottles$Negative_CTAs),
          all(bottles$Overall_WTAs == bottles$Positive_WTAs + bottles$Negative_WTAs))
for (metric in dom) {
  within_treatment <- tapply(bottles[[metric]], bottles$treatment, function(z) length(unique(z)))
  stopifnot(all(within_treatment == 1L))
}

# Edge counts are reported per thousand. Slopes and intercepts retain the recorded scales.
fit_ols <- function(samples, predictor, response) {
  divisor <- if (predictor == gene_diversity) 1 else 1000
  x <- samples[[predictor]] / divisor
  y <- samples[[response]]
  stopifnot(all(is.finite(x)), all(is.finite(y)), length(unique(x)) > 1)
  model <- lm(y ~ x)
  fit <- summary(model)
  data.frame(predictor, response, carbon_class = samples$carbon_class[1],
             predictor_divisor = divisor, n_biological_rows = nrow(samples),
             n_treatments = length(unique(samples$treatment)),
             independent_DOM_contrasts = if (response %in% dom) length(unique(samples$treatment)) else NA_integer_,
             intercept = unname(coef(model)[1]), slope = unname(coef(model)[2]),
             R_squared = fit$r.squared, signed_R = cor(x, y), P_OLS_nominal = fit$coefficients[2, 4],
             residual_df = df.residual(model))
}
models <- list()
for (class in classes) {
  group <- bottles[bottles$carbon_class == class, ]
  for (predictor in c(associations, gene_diversity)) {
    outcomes <- if (predictor == gene_diversity) dom else c(gene_diversity, dom, modules)
    for (response in outcomes) {
      models[[length(models) + 1L]] <- fit_ols(group, predictor, response)
    }
  }
}
models <- do.call(rbind, models)
main <- subset(models, predictor %in% c(total, gene_diversity) & response %in% c(dom, gene_diversity))
main$Panel <- "e"
for (i in seq_along(total)) {
  main$Panel[main$predictor == total[i] & main$response %in% dom] <- c("a", "b")[i]
  main$Panel[main$predictor == total[i] & main$response == gene_diversity] <- c("c", "d")[i]
}
save_table(main, "Table_S31_Fig_6_ols.csv")
save_table(subset(models, predictor %in% setdiff(associations, total) & response %in% c(dom, gene_diversity)),
           "Table_S32_signed_network_ols.csv")
save_table(subset(models, response %in% modules), "Table_S34_module_ols.csv")

# The four carbon classes have separate denominators for the two relative abundance outcomes.
class_results <- list()
response_units <- c("Pool_relative_percent", "All_KO_relative_percent", "Within_family_Shannon")
stopifnot(length(unique(families$Family)) == 4L, nrow(families) == 4L * nrow(bottles),
          !anyDuplicated(families[c("sample", "Family")]), setequal(families$sample, bottles$sample))
for (family in unique(families$Family)) {
  for (class in classes) {
    group <- families[families$Family == family & families$carbon_class == class, ]
    for (predictor in associations) {
      for (response in response_units) {
        class_results[[length(class_results) + 1L]] <- cbind(Family = family, fit_ols(group, predictor, response))
      }
    }
  }
}
class_results <- do.call(rbind, class_results)
names(class_results)[names(class_results) == "n_biological_rows"] <- "n_biological_samples"
names(class_results)[names(class_results) == "n_treatments"] <- "n_substrate_treatments"
save_table(class_results, "Table_S33_carbon_class_ols.csv")

# One row per substrate is the independent unit for the treatment-level DOM analysis.
treatments <- aggregate(bottles[c(total, gene_diversity, dom)],
                        by = bottles[c("treatment", "carbon_class")], FUN = mean)
checks <- list()
for (class in classes) {
  group <- treatments[treatments$carbon_class == class, ]
  stopifnot(nrow(group) == 3L)
  for (predictor in c(total, gene_diversity)) {
    for (response in dom) {
      fit <- fit_ols(group, predictor, response)
      checks[[length(checks) + 1L]] <- data.frame(
        Predictor = predictor, Response = response, Carbon_class = class, n_DOM_contrasts = nrow(group),
        Intercept = fit$intercept, Slope = fit$slope, R_squared = fit$R_squared,
        P_OLS = fit$P_OLS_nominal, residual_df = fit$residual_df)
    }
  }
}
save_table(do.call(rbind, checks), "Table_S35_independent_dom_contrasts.csv")

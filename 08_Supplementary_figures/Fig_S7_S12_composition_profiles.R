# Figs. S7–S12 and Table S17. Match seasonal plotting profiles to the available field samples.
# The range S7 to S12 follows the order of groups below.
field <- read_input("field_diversity.csv", sample_ids = TRUE)
groups <- c("archaea", "bacteria", "fungi", "algae", "protozoa", "invertebrate")
descriptions <- list()
for (i in seq_along(groups)) {
  group <- groups[i]
  for (season in c("Spring", "Autumn")) {
    filename <- paste0("composition/", group, "_", tolower(season), ".csv")
    profiles <- read_input(filename, sample_ids = TRUE)
    available <- intersect(names(profiles), rownames(field)[field$season == season])
    profiles <- profiles[, available, drop = FALSE]
    stopifnot(length(available) > 0, all(abs(colSums(profiles) - 1) < 1e-6))
    # Retain the archived taxon labels and actual sample coverage for each figure.
    values <- as.matrix(profiles) * 100
    descriptions[[length(descriptions) + 1L]] <- data.frame(
      group, season, taxon = rownames(values), n = length(available),
      mean = rowMeans(values), sd = apply(values, 1, sd), median = apply(values, 1, median))
    ordered <- available[order(field[available, "Network"])]
    table <- data.frame(taxon = rownames(values), values[, ordered, drop = FALSE], check.names = FALSE)
    save_table(table, paste0("Fig_S", i + 6L, "_", tolower(season), "_plot_data.csv"))
  }
}
save_table(do.call(rbind, descriptions), "Table_S17_taxonomic_composition.csv")

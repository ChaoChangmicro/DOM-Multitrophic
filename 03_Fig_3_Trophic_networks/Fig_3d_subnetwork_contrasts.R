# Read size-specific mother networks and the sample subnetworks derived from them.
subnets <- read_input("field_group_subnetworks.csv", sample_ids = TRUE)
metrics <- setdiff(names(subnets), c("group", "S(Mol)", "H(Mol)", "FD(N/C)", "FD(H/C)",
                                   "DF(AImod)", "DF(NOSC)"))
stopifnot(length(metrics) == 16L)
descriptions <- list()
comparisons <- list()
for (metric in metrics) {
  for (group in c("SN", "MN", "LN")) {
    observations <- subnets[subnets$group == group, metric]
    descriptions[[length(descriptions) + 1L]] <- cbind(group, metric, summarize_values(observations))
  }
  # BH adjustment is applied to the three pairwise tests for each network metric.
  pairs <- list(c("MN", "SN"), c("LN", "SN"), c("LN", "MN"))
  metric_tests <- lapply(pairs, function(groups) {
    first <- subnets[subnets$group == groups[1], metric]
    second <- subnets[subnets$group == groups[2], metric]
    test <- suppressWarnings(wilcox.test(first, second))
    u <- unname(test$statistic)
    data.frame(metric, group1 = groups[1], group2 = groups[2], n1 = length(first),
               n2 = length(second), W = u, p = test$p.value,
               rank_biserial = 2 * u / (length(first) * length(second)) - 1, method = test$method)
  })
  metric_tests <- do.call(rbind, metric_tests)
  metric_tests$q <- p.adjust(metric_tests$p, "BH")
  comparisons[[metric]] <- metric_tests
}
save_table(do.call(rbind, descriptions), "Table_S7_sample_subnetworks.csv")
save_table(do.call(rbind, comparisons), "Table_S8_subnetwork_contrasts.csv")

# The remaining three S7 rows describe each size-specific mother network as a whole.
mother_networks <- lapply(c("SN", "MN", "LN"), function(group) {
  path <- file.path(root, "inputs", paste0("field_", group, "_mother_network.tsv"))
  cbind(group, read.delim(path, check.names = FALSE))
})
save_table(do.call(rbind, mother_networks), "Table_S7_mother_networks.csv")

# Figure 4g and Table S9 use sample subnetworks extracted from the global mother network.
# The metrics in Table S8 come from a different set of mother networks (stage 03).
network <- read_input("field_global_subnetworks.csv", sample_ids = TRUE)
dom <- read_input("field_dom.csv", sample_ids = TRUE)
save_table(rank_matrix(network, dom), "Table_S9_global_network_dom.csv")

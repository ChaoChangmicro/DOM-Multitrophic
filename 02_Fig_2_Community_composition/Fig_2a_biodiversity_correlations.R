biology <- read_input("field_biodiversity.csv", sample_ids = TRUE)
dom <- read_input("field_dom.csv", sample_ids = TRUE)
save_table(rank_matrix(biology, dom), "Table_S5_biodiversity_dom.csv")

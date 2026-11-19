# CHANGED: header discovery now reads sheet = 2, not 3
measurement_cols_bcell <- map(file_list_bcell, function(f) {
  headers <- suppressMessages(read_excel(f, sheet = 2, n_max = 0) %>% colnames())
  setdiff(headers, non_measurement_cols_bcell)
}) %>% unlist() %>% unique()

if (length(measurement_cols_bcell) == 0) stop("No B-cell measurement columns found.")

# CHANGED: data_sheet = 2 for B-cell workbooks
combined_data_bcell <- map_dfr(
  file_list_bcell,
  process_file,
  master_measurements = measurement_cols_bcell,
  data_sheet          = 2
)

combined_data_bcell <- combined_data_bcell %>%
  mutate(
    Vaccine = case_when(
      grepl("TMd21", Vaccine) ~ "TMd21",
      grepl("SOL",   Vaccine) ~ "SOL",
      grepl("IC",    Vaccine) ~ "IC",
      grepl("TM",    Vaccine) ~ "TM"
    )
  )

write.csv(
  combined_data_bcell,
  file.path(onedrivefolder, "data/B cell data", "Data_Master_B_Cell.csv"),
  row.names = FALSE
)
# Load packages
library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(glue)
library(ggplot2)

file_path <- "C:/Projects/Synergy"

onedrivefolder = glue("C:/Projects/Synergy")

figure_folder = glue("{onedrivefolder}/output/plots/")

table_folder = glue("{onedrivefolder}/output/tables/")

# Folders to read from
data_folders <- c(
  glue("{onedrivefolder}/data/T cell data/CD8 T cell data"),
  glue("{onedrivefolder}/data/T cell data/CD4 T cell data")
)


# Get all xls/xlsx files from both folders
file_list <- list.files(
  path       = data_folders,
  pattern    = "\\.xlsx?$",
  full.names = TRUE
)

# Define the output folder
output_folder_Tcell_master <- glue("{onedrivefolder}/data/T cell data")

# Define the columns that are NOT measurements
non_measurement_cols <- c("Exp label", "Vaccine", "Sex", "Mouse #", "Exclude (Y/N)")

bcell_folder   <- glue("{onedrivefolder}/Data/B cell data")

file_list_bcell <- list.files(
  path       = bcell_folder,
  pattern    = "\\.xlsx?$",
  full.names = TRUE
)

non_measurement_cols_bcell <- c(
  "Exp label", "Vaccine", "Sex", "Mouse #", "Exclude (Y/N)", "Timepoint"
)

theme_set(theme_bw())

vaccine_levels <- c("TM", "TMd21", "SOL", "IC")
formulation_cols <- c(
  TM    = "#2F75B5",
  TMd21 = "#D99A2B",
  SOL   = "#4A9E7D",
  IC    = "#B86691"
)

subject_to_exclude = c(11171, 10236)

# Load libraries
library(tidyverse)
library(ComplexHeatmap)
library(circlize)

# Configuration
main_dir <- "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/data/dbcan"
output_file <- "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/fig_plotting/v2/20.enzyme_substrate_heatmap_grouped_by_substrate_HORIZONTAL.pdf"
min_tools <- 2

# ============================================================================
# 1. DATA LOADING AND PREPROCESSING
# ============================================================================

# Find and read all overview.tsv files
tsv_files <- list.files(
  path = main_dir,
  pattern = "overview\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)

combined_df <- map_dfr(tsv_files, function(file_path) {
  bin_name <- basename(dirname(file_path))
  read_tsv(file_path, show_col_types = FALSE) %>%
    mutate(bin = bin_name)
}) %>%
  filter(`#ofTools` >= min_tools)



# ============================================================================
# 2. PREPARE HEATMAP DATA
# ============================================================================

heatmap_data <- combined_df %>%
  filter(`Recommend Results` != "-", Substrate != "-") %>%
  mutate(
    enzyme_family = str_extract(`Recommend Results`, "^[A-Z]+[0-9]*"),
    enzyme_class = str_extract(enzyme_family, "^[A-Z]+"),
    substrate_category = case_when(
      str_detect(Substrate, "cellulose|xylan|beta-glucan|hemicellulose") ~ "Plant Cell Wall",
      str_detect(Substrate, "chitin") ~ "Chitin",
      str_detect(Substrate, "peptidoglycan") ~ "Peptidoglycan",
      str_detect(Substrate, "alpha-glucan|starch|glycogen|trehalose|sucrose") ~ "Storage Carbs",
      str_detect(Substrate, "pectin") ~ "Pectin",
      str_detect(Substrate, "alginate") ~ "Alginate",
      str_detect(Substrate, "host glycan|mucin") ~ "Host Glycan",
      str_detect(Substrate, "lignin") ~ "Lignin",
      str_detect(Substrate, "mannan") ~ "Mannan",
      str_detect(Substrate, "fructan") ~ "Fructan",
      str_detect(Substrate, "unknown") ~ "Unknown",
      TRUE ~ "Other"
    )
  ) %>%
  separate_rows(Substrate, sep = ";") %>%
  filter(!is.na(enzyme_family)) %>%
  mutate(pair = paste0(enzyme_family, " → ", Substrate))

# Filter for informative pairs (present in multiple bins or high frequency)
informative_pairs <- heatmap_data %>%
  group_by(pair) %>%
  summarise(
    n_bins = n_distinct(bin),
    total_count = n(),
    .groups = "drop"
  ) %>%
  filter(n_bins >= 2 | total_count >= 3) %>%
  pull(pair)

# Create count matrix
matrix_data <- heatmap_data %>%
  filter(pair %in% informative_pairs) %>%
  count(pair, bin) %>%
  pivot_wider(names_from = bin, values_from = n, values_fill = 0) %>%
  column_to_rownames("pair") %>%
  as.matrix()

# ============================================================================
# 3. CREATE ANNOTATIONS
# ============================================================================

# Define categorical orders
enzyme_class_order <- c("AA", "CBM", "CE", "GH", "GT", "PL")
substrate_category_order <- c(
  "Plant Cell Wall", "Pectin", "Alginate", "Mannan", "Fructan",
  "Storage Carbs", "Chitin", "Peptidoglycan", "Host Glycan",
  "Lignin", "Other", "Unknown"
)

# Prepare column annotations (one row per unique pair)
column_annotation_data <- heatmap_data %>%
  filter(pair %in% colnames(t(matrix_data))) %>%
  group_by(pair) %>%
  slice(1) %>%  # Take first occurrence of each pair
  ungroup() %>%
  select(pair, enzyme_family, enzyme_class, substrate_category) %>%
  mutate(
    enzyme_class = factor(enzyme_class, levels = enzyme_class_order),
    substrate_category = factor(substrate_category, levels = substrate_category_order)
  ) %>%
  arrange(substrate_category, enzyme_class, enzyme_family) %>%
  column_to_rownames("pair")

# Transpose matrix to match annotation order
matrix_data_transposed <- t(matrix_data[rownames(column_annotation_data), ])

# Define colors
enzyme_class_colors <- c(
  "AA" = "#E41A1C", "CBM" = "#377EB8", "CE" = "#4DAF4A",
  "GH" = "#984EA3", "GT" = "#FF7F00", "PL" = "#FFFF33"
)

substrate_colors <- c(
  "Plant Cell Wall" = "#756BB1", "Chitin" = "#756BB1",
  "Peptidoglycan" = "#756BB1", "Storage Carbs" = "#756BB1",
  "Pectin" = "#756BB1", "Alginate" = "#756BB1",
  "Host Glycan" = "#756BB1", "Lignin" = "#756BB1",
  "Mannan" = "#756BB1", "Fructan" = "#756BB1",
  "Unknown" = "#756BB1", "Other" = "#756BB1"
)

# Create annotation objects
top_annotation <- HeatmapAnnotation(
  `Substrate Category` = column_annotation_data$substrate_category,
  col = list(`Substrate Category` = substrate_colors),
  annotation_legend_param = list(
    `Substrate Category` = list(title = "Substrate Type", title_gp = gpar(fontsize = 10))
  ),
  show_annotation_name = TRUE,
  annotation_name_gp = gpar(fontsize = 9),
  gap = unit(2, "mm"),
  show_legend = FALSE  # Hide the legend
)

bottom_annotation <- HeatmapAnnotation(
  `Enzyme Class` = column_annotation_data$enzyme_class,
  col = list(`Enzyme Class` = enzyme_class_colors),
  annotation_legend_param = list(
    `Enzyme Class` = list(title = "Enzyme Class", title_gp = gpar(fontsize = 10))
  ),
  show_annotation_name = TRUE,
  annotation_name_gp = gpar(fontsize = 9),
  gap = unit(2, "mm")
)

# ============================================================================
# 4. CREATE AND SAVE HEATMAP
# ============================================================================

heatmap_plot <- Heatmap(
  matrix_data_transposed,
  name = "Gene Count",
  col = colorRamp2(
    c(0, 5, 10),
    c("white", "#FCAE91", "#CB181D")
  ),
  column_split = column_annotation_data$substrate_category,
  column_title_rot = 45,
  column_gap = unit(2, "mm"),
  border = TRUE,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  cluster_column_slices = FALSE,
  show_row_names = TRUE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 8),
  top_annotation = top_annotation,
  bottom_annotation = bottom_annotation,
  row_title = "Bins (Microorganisms)",
  row_title_gp = gpar(fontsize = 12, fontface = "bold"),
  heatmap_legend_param = list(
    title = "Genes",
    title_gp = gpar(fontsize = 10),
    labels_gp = gpar(fontsize = 8),
    legend_height = unit(3, "cm")
  ),
  width = unit(20, "cm"),
  height = unit(12, "cm")
)

# Display heatmap
draw(heatmap_plot)

# Save to PDF
pdf(output_file, width = 17, height = 13)
draw(heatmap_plot)
dev.off()

cat("✓ Heatmap saved to:", output_file, "\n")


colnames(matrix_data_transposed) <- gsub("→", "->", colnames(matrix_data_transposed))

write.csv(matrix_data_transposed,
          file = "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/ms/ms-v3-2/ms-v3/20.enzyme_substrate.csv",
          row.names = TRUE,
          fileEncoding = "UTF-8",
          quote = TRUE)  # Keep quotes to preserve special characters

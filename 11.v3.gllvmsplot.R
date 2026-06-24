# =============================================================================
# Family-Genus Coefficients Plot (NO CONNECTIONS)
# AND Separate Horizontal Legend Plot
# =============================================================================
# This script creates:
# 1. A unified figure showing Family and Genus-level GLLVM coefficients
#    without connection lines. Saved to 'gllvm.pdf'.
# 2. A separate PDF containing only the horizontal Phylum Group legend.
#    Saved to 'gllvms_leg.pdf'.
# =============================================================================

# --- Load packages ---
library(tidyverse)
library(phyloseq)
library(gllvm)
library(ggtext)
library(patchwork) # Still useful for legend extraction, but not primary plot combo

# =============================================================================
# 1. SETUP PATHS AND LOAD DATA
# =============================================================================

work_dir <- "anal/butterfly_project_anal/data/gllvms"
plotting_dir <- "anal/butterfly_project_anal/fig_plotting/V5"
out_dir <- file.path(plotting_dir, "gllvms")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load both GLLVM models
load(file.path(work_dir, "genus_fit_env13_fit_model.RData")) 
load(file.path(work_dir, "genus_fit_env11_fit_model.RData")) # Genus-level model

# Load phyloseq object
load("anal/butterfly_project_anal/data/gg2_reanno/cinxia_gg2_PlantMicrobesRemoved.RData")

# =============================================================================
# 2. DEFINE PARAMETERS
# =============================================================================

focal_phyla <- c("Pseudomonadota", "Actinomycetota", "Bacteroidota", "Bacillota")
top_n_taxa <- 15
selected_covariate <- "Precip_larva_period"

phylum_colors <- c(
  "Pseudomonadota" = "#4A6FA5",
  "Actinomycetota" = "#A65E2E",
  "Bacteroidota"   = "#437A57",
  "Bacillota"      = "#8A3A4F",
  "Other"          = "black"
)

# =============================================================================
# 3. PREPARE FAMILY-LEVEL DATA
# =============================================================================

cat("\n--- Preparing Family-level data ---\n")

# Collapse to Family level
ps_family <- tax_glom(cinxia, taxrank = "Family")

# Extract coefficients and SEs from Family model
family_coef <- Family_fit_env11$models[[3]]$params$Xcoef
family_se <- Family_fit_env11$models[[3]]$sd$Xcoef

# Reshape to long format
df_coef_fam <- as.data.frame(family_coef) %>%
  tibble::rownames_to_column("response") %>%
  tidyr::pivot_longer(-response, names_to = "covariate", values_to = "estimate")

df_se_fam <- as.data.frame(family_se) %>%
  tibble::rownames_to_column("response") %>%
  tidyr::pivot_longer(-response, names_to = "covariate", values_to = "SE")

df_long_fam <- dplyr::left_join(df_coef_fam, df_se_fam, by = c("response", "covariate")) %>%
  dplyr::mutate(
    lower = estimate - 1.96 * SE,
    upper = estimate + 1.96 * SE
  )

# Extract taxonomy
tax_df_fam <- as.data.frame(tax_table(ps_family)) %>%
  tibble::rownames_to_column("OTU") %>%
  dplyr::select(OTU, Family, Phylum)

# Calculate abundance
family_abund <- tibble(
  Family = as.vector(tax_table(ps_family)[, "Family"]),
  Abundance = taxa_sums(ps_family)
) %>%
  dplyr::filter(!is.na(Family)) %>%
  dplyr::group_by(Family) %>%
  dplyr::summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  dplyr::arrange(desc(Abundance))

# Select top N families
families_keep <- head(family_abund$Family, top_n_taxa)

# Combine all data
plot_data_family <- df_long_fam %>%
  dplyr::left_join(tax_df_fam, by = c("response" = "OTU")) %>%
  dplyr::mutate(Family = if_else(is.na(Family), response, Family)) %>%
  dplyr::left_join(family_abund, by = "Family") %>%
  dplyr::filter(Family %in% families_keep, !is.na(Abundance)) %>%
  dplyr::rename(Taxon = Family) %>%
  dplyr::mutate(phylum_group = if_else(Phylum %in% focal_phyla, Phylum, "Other"))

cat("  Top families:", paste(unique(plot_data_family$Taxon), collapse = ", "), "\n")

# =============================================================================
# 4. PREPARE GENUS-LEVEL DATA
# =============================================================================

cat("\n--- Preparing Genus-level data ---\n")

# Extract coefficients and SEs from Genus model
genus_coef <- genus_fit_env11$models[[3]]$params$Xcoef
genus_se <- genus_fit_env11$models[[3]]$sd$Xcoef

# Reshape to long format
df_coef_gen <- as.data.frame(genus_coef) %>%
  tibble::rownames_to_column("response") %>%
  tidyr::pivot_longer(-response, names_to = "covariate", values_to = "estimate")

df_se_gen <- as.data.frame(genus_se) %>%
  tibble::rownames_to_column("response") %>%
  tidyr::pivot_longer(-response, names_to = "covariate", values_to = "SE")

df_long_gen <- dplyr::left_join(df_coef_gen, df_se_gen, by = c("response", "covariate")) %>%
  dplyr::mutate(
    lower = estimate - 1.96 * SE,
    upper = estimate + 1.96 * SE
  )

# Extract taxonomy
tax_df_gen <- as.data.frame(tax_table(cinxia)) %>%
  tibble::rownames_to_column("OTU") %>%
  dplyr::select(OTU, Genus, Family, Phylum)

# Calculate abundance
genus_abund <- tibble(
  Genus = as.vector(tax_table(cinxia)[, "Genus"]),
  Abundance = taxa_sums(cinxia)
) %>%
  dplyr::filter(!is.na(Genus)) %>%
  dplyr::group_by(Genus) %>%
  dplyr::summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  dplyr::arrange(desc(Abundance))

# Select top N genera
genera_keep <- head(genus_abund$Genus, top_n_taxa)

# Combine all data
plot_data_genus <- df_long_gen %>%
  dplyr::left_join(tax_df_gen, by = c("response" = "OTU")) %>%
  dplyr::mutate(Genus = if_else(is.na(Genus), response, Genus)) %>%
  dplyr::left_join(genus_abund, by = "Genus") %>%
  dplyr::filter(Genus %in% genera_keep, !is.na(Abundance)) %>%
  dplyr::rename(Taxon = Genus) %>%
  dplyr::mutate(phylum_group = if_else(Phylum %in% focal_phyla, Phylum, "Other"))

cat("  Top genera:", paste(unique(plot_data_genus$Taxon), collapse = ", "), "\n")

# =============================================================================
# 5. CREATE FAMILY-GENUS MAPPING (FOR DATA EXPORT ONLY)
# =============================================================================

cat("\n--- Creating Family-Genus mapping (for export) ---\n")

# Filter to selected covariate and add positions
fam_df <- plot_data_family %>%
  dplyr::filter(covariate == selected_covariate) %>%
  dplyr::arrange(desc(Abundance)) %>%
  dplyr::mutate(y_pos = rank(-Abundance))

gen_df <- plot_data_genus %>%
  dplyr::filter(covariate == selected_covariate) %>%
  dplyr::arrange(desc(Abundance)) %>%
  dplyr::mutate(y_pos = rank(-Abundance))

# Create mapping dataframe
mapping_df <- tax_df_gen %>%
  dplyr::filter(
    Family %in% fam_df$Taxon,
    Genus %in% gen_df$Taxon
  ) %>%
  dplyr::select(Genus, Family, Phylum) %>%
  dplyr::distinct() %>%
  dplyr::left_join(
    fam_df %>% dplyr::select(Taxon, y_pos_fam = y_pos),
    by = c("Family" = "Taxon")
  ) %>%
  dplyr::left_join(
    gen_df %>% dplyr::select(Taxon, y_pos_gen = y_pos),
    by = c("Genus" = "Taxon")
  ) %>%
  dplyr::filter(!is.na(y_pos_fam), !is.na(y_pos_gen)) %>%
  dplyr::mutate(phylum_group = if_else(Phylum %in% focal_phyla, Phylum, "Other"))

cat("  Number of potential connections:", nrow(mapping_df), "\n")
if (nrow(mapping_df) > 0) {
  # print(mapping_df) # Suppress print
} else {
  cat("  WARNING: No matching Family-Genus pairs found!\n")
}

# =============================================================================
# 6. CREATE PLOTTING COMPONENTS (FOR MAIN PLOT AND LEGEND)
# =============================================================================

cat("\n--- Creating plot components ---\n")

# Create colored y-axis labels
taxon_colors_fam <- fam_df %>%
  dplyr::distinct(Taxon, phylum_group) %>%
  dplyr::mutate(col = phylum_colors[phylum_group]) %>%
  { setNames(.$col, .$Taxon) }

taxon_colors_gen <- gen_df %>%
  dplyr::distinct(Taxon, phylum_group) %>%
  dplyr::mutate(col = phylum_colors[phylum_group]) %>%
  { setNames(.$col, .$Taxon) }

# Calculate tile positions
x_tile_fam <- max(fam_df$upper, na.rm = TRUE) + 0.3
x_tile_gen <- min(gen_df$lower, na.rm = TRUE) - 0.3

# LEFT PANEL: FAMILY COEFFICIENTS
p_family <- ggplot(fam_df, aes(x = estimate, y = reorder(Taxon, Abundance))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper, color = phylum_group),
    height = 0.2,
    linewidth = 0.7
  ) +
  geom_point(aes(color = phylum_group), size = 3) +
  geom_tile(
    aes(x = x_tile_fam, y = Taxon, fill = Abundance),
    linetype = 0,
    width = 0.15,
    height = 0.5
  ) +
  scale_color_manual(name = "Phylum Group", values = phylum_colors) +
  scale_fill_gradient(name = "Total Abundance", low = "white", high = "red") +
  scale_y_discrete(
    position = "right",
    labels = function(taxa) {
      purrr::map_chr(taxa, ~{
        col <- taxon_colors_fam[.x]
        if (is.na(col)) col <- "black"
        paste0("<span style='color:", col, "'>", .x, "</span>")
      })
    }
  ) +
  labs(x = "Coefficient Estimate", y = NULL, title = "Family") +
  theme_minimal(base_family = "serif") +
  theme(
    panel.grid = element_blank(),
    axis.text.y.right = ggtext::element_markdown(size = 10),
    axis.text.x = element_text(size = 9),
    axis.title.x = element_text(size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position = "none", # Hide legend for the main plot
    plot.margin = margin(10, 5, 10, 10)
  )

# RIGHT PANEL: GENUS COEFFICIENTS
p_genus <- ggplot(gen_df, aes(x = estimate, y = reorder(Taxon, Abundance))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper, color = phylum_group),
    height = 0.2,
    linewidth = 0.7
  ) +
  geom_point(aes(color = phylum_group), size = 3) +
  geom_tile(
    aes(x = x_tile_gen, y = Taxon, fill = Abundance),
    linetype = 0,
    width = 0.15,
    height = 0.5
  ) +
  scale_color_manual(name = "Phylum Group", values = phylum_colors) +
  scale_fill_gradient(name = "Total Abundance", low = "white", high = "red") +
  scale_y_discrete(
    position = "left",
    labels = function(taxa) {
      purrr::map_chr(taxa, ~{
        col <- taxon_colors_gen[.x]
        if (is.na(col)) col <- "black"
        paste0("<span style='color:", col, "'>", .x, "</span>")
      })
    }
  ) +
  labs(x = "Coefficient Estimate", y = NULL, title = "Genus") +
  theme_minimal(base_family = "serif") +
  theme(
    panel.grid = element_blank(),
    axis.text.y.left = ggtext::element_markdown(size = 10),
    axis.text.x = element_text(size = 9),
    axis.title.x = element_text(size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position = "none", # Hide legend for the main plot
    plot.margin = margin(10, 10, 10, 5)
  )

# =============================================================================
# 7. CREATE MAIN PLOT (NO CONNECTIONS)
# =============================================================================

cat("\n--- Combining Family and Genus panels (no connections) ---\n")

# Combine only Family (p_family) and Genus (p_genus) plots horizontally
main_plot_no_connections <- p_family + p_genus +
  plot_layout(widths = c(1, 1)) # 1:1 width ratio

print(main_plot_no_connections)

# =============================================================================
# 8. CREATE SEPARATE LEGEND PLOT
# =============================================================================

cat("\n--- Creating separate legend plot ---\n")

# Create a dummy ggplot object to extract the legend from.
# It's important to use the same aesthetic mappings (color, fill) to get all legends.
dummy_legend_plot <- ggplot(fam_df, aes(x = estimate, y = Taxon, color = phylum_group, fill = Abundance)) +
  geom_point() + # Need some geom to generate the legend
  scale_color_manual(name = "Phylum Group", values = phylum_colors) +
  scale_fill_gradient(name = "Total Abundance", low = "white", high = "red") +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal", # Arrange multiple legends horizontally
    legend.box.just = "center",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )

# Extract the legend using patchwork's guide_area() on the collected guides
# This requires rendering the plot temporarily
# Use a temporary patchwork combination to extract the legend
extracted_legends <- patchwork::wrap_plots(dummy_legend_plot) &
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.box.just = "center",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10)
  )

# Get the legend grob
# This method works by rendering the plot and extracting the grob
g_legend <- ggplotGrob(extracted_legends)$grobs
legend_grob <- g_legend[[which(sapply(g_legend, function(x) x$name == "guide-box"))]]

# Create a new blank plot for just the legend
p_legend_only_final <- ggplot() +
  annotation_custom(legend_grob) +
  theme_void() +
  theme(plot.margin = margin(5, 5, 5, 5)) # Add some margin around the legend

print(p_legend_only_final) # Display the legend plot

# =============================================================================
# 9. SAVE OUTPUTS (TWO PDFs)
# =============================================================================

cat("\n--- Saving outputs (two PDF files) ---\n")

# Output path for the main plot (no connections)
output_file_main <- "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/fig_plotting/v2/gllvm.pdf"

# Output path for the legend only plot
output_file_legend <- "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/fig_plotting/v2/gllvms_leg.pdf"

# Save the main plot (Family + Genus, no connections)
ggsave(
  filename = output_file_main,
  plot = main_plot_no_connections,
  width = 10, # Adjusted width for two panels
  height = 8,
  units = "in",
  dpi = 300
)

# Save the legend only plot
ggsave(
  filename = output_file_legend,
  plot = p_legend_only_final,
  width = 8, # Appropriate width for a horizontal legend
  height = 1.5, # Small height for just the legend
  units = "in",
  dpi = 300
)


cat("\n=== GLLVM MODEL FIT ===\n")

# Family model
cat("\nFamily-level model:\n")
cat("  AIC:", AIC(Family_fit_env11$models[[3]]), "\n")
cat("  BIC:", BIC(Family_fit_env11$models[[3]]), "\n")
cat("  Log-likelihood:", logLik(Family_fit_env11$models[[3]]), "\n")

# Genus model
cat("\nGenus-level model:\n")
cat("  AIC:", AIC(genus_fit_env11$models[[3]]), "\n")
cat("  BIC:", BIC(genus_fit_env11$models[[3]]), "\n")
cat("  Log-likelihood:", logLik(genus_fit_env11$models[[3]]), "\n")

# =============================================================================
# 2. FAMILY-LEVEL RESULTS (TOP 15)
# =============================================================================

cat("\n\n=== FAMILY-LEVEL RESULTS (TOP 15) ===\n")

# Extract coefficients for precipitation
family_stats <- fam_df %>%
  select(Taxon, Phylum, phylum_group, Abundance, estimate, SE, lower, upper) %>%
  mutate(
    p_value = 2 * (1 - pnorm(abs(estimate / SE))),  # Two-tailed p-value
    sig = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  arrange(desc(Abundance))

print(family_stats, n = 15)

# =============================================================================
# 3. GENUS-LEVEL RESULTS (TOP 15)
# =============================================================================

cat("\n\n=== GENUS-LEVEL RESULTS (TOP 15) ===\n")

# Extract coefficients for precipitation
genus_stats <- gen_df %>%
  select(Taxon, Phylum, phylum_group, Abundance, estimate, SE, lower, upper) %>%
  mutate(
    p_value = 2 * (1 - pnorm(abs(estimate / SE))),  # Two-tailed p-value
    sig = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  arrange(desc(Abundance))

print(genus_stats, n = 15)

# =============================================================================
# 4. SAVE TO FILE (OPTIONAL)
# =============================================================================

write.csv(family_stats, "family_gllvm_statisticsTableS10.csv", row.names = FALSE)
write.csv(genus_stats, "genus_gllvm_statisticsTableS10.csv", row.names = FALSE)























# =============================================================================
# GENUS-ONLY PLOT
# =============================================================================

cat("\n--- Creating Genus-only plot ---\n")

# Colored y-axis labels
x_tile_gen <- min(gen_df$lower, na.rm = TRUE) - 0.3

# Ordered taxon levels (by abundance)
taxon_order <- gen_df %>%
  dplyr::arrange(Abundance) %>%
  dplyr::pull(Taxon) %>%
  unique()

gen_df <- gen_df %>%
  dplyr::mutate(Taxon = factor(Taxon, levels = taxon_order))

# GENUS PLOT
p_genus <- ggplot(gen_df, aes(x = estimate, y = Taxon)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper, color = phylum_group),
    height = 0.2,
    linewidth = 0.7
  ) +
  geom_point(aes(color = phylum_group), size = 3) +
  scale_color_manual(values = phylum_colors, guide = "none") +
  labs(x = "Coefficient Estimate", y = NULL, title = "Genus") +
  theme_minimal(base_family = "serif") +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text.y = element_text(size = 10, face = "italic", color = "black"),
    axis.text.x = element_text(size = 9),
    axis.title.x = element_text(size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.margin = margin(10, 10, 10, 10)
  )

print(p_genus)


# SAVE
ggsave(
  filename = file.path(plotting_dir, "gllvm_genus.pdf"),
  plot = p_genus,
  width = 5,
  height = 8,
  units = "in",
  dpi = 300
)

cat("  Saved to:", file.path(out_dir, "gllvm_genus.pdf"), "\n")

# ============================================================================
# dbRDA: Metagenomic bins ~ Climate (Aitchison distance)
# Marginal BOXPLOTS (per year), standard arrows, matched to 16S style
# ============================================================================

# ============================================================================
# SECTION 0: SETUP
# ============================================================================

library(tidyverse)
library(vegan)
library(compositions)
library(ggrepel)
library(cowplot)
library(ggpubr)

# --- Paths ---
main_dir   <- "anal/butterfly_project_anal/data/metagenomic_data"
output_dir <- "anal/butterfly_project_anal/fig_plotting/V5"

# --- Parameters ---
TPM_THRESHOLD <- 300

# ============================================================================
# SECTION 1: LOAD AND PROCESS COVERAGE DATA
# ============================================================================

df <- read_tsv(file.path(main_dir, "all_samples_coverage_bin.tsv"), show_col_types = FALSE)

tpm_cols <- grep("TPM$", colnames(df), value = TRUE)

tpm_wide <- df %>%
  dplyr::select(Genome, all_of(tpm_cols)) %>%
  filter(Genome != "unmapped") %>%
  rename_with(~ gsub(" TPM$", "", .), all_of(tpm_cols))

# Transpose: rows = samples, columns = bins
tpm_matrix <- tpm_wide %>%
  column_to_rownames("Genome") %>%
  t() %>%
  as.data.frame()

# Parse Year from sample names
sample_info <- tibble(Sample_full = rownames(tpm_matrix)) %>%
  mutate(
    Year_code = str_extract(Sample_full, "^[^-_]+"),
    Year = case_when(
      Year_code %in% c("09", "AF09") ~ 2009L,
      Year_code == "AF10" ~ 2010L,
      Year_code == "AF11" ~ 2011L,
      Year_code == "AF12" ~ 2012L,
      Year_code == "AF18" ~ 2018L,
      Year_code %in% c("AF19", "af19") ~ 2019L,
      Year_code %in% c("AF20", "af20") ~ 2020L,
      Year_code %in% c("AF21", "af21") ~ 2021L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(!is.na(Year))

tpm_matrix <- tpm_matrix[sample_info$Sample_full, ]

cat("Samples:", nrow(tpm_matrix), "\n")
cat("Bins:", ncol(tpm_matrix), "\n")
cat("Years:", sort(unique(sample_info$Year)), "\n")

# ============================================================================
# SECTION 2: LOAD CLIMATE DATA
# ============================================================================

climate <- read.csv(
  "anal/butterfly_project_anal/data/env/Jomala.csv",
  header = TRUE, check.names = FALSE
)
colnames(climate) <- c("Station", "Year", "Month", "Day", "LocalTime", "Temp", "Precip")
climate <- climate %>%
  mutate(
    Temp   = as.numeric(Temp),
    Precip = as.numeric(Precip),
    Month  = as.integer(Month),
    Year   = as.integer(Year)
  )

climate_daily <- read.csv(
  "anal/butterfly_project_anal/data/env/Jomala_daily.csv",
  header = TRUE, check.names = FALSE
) %>%
  dplyr::rename(
    Max_Temp = `Maximum temperature [°C]`,
    Min_Temp = `Minimum temperature [°C]`
  )

df_month <- climate %>%
  group_by(Year) %>%
  summarise(
    Temp_Annual         = mean(Temp, na.rm = TRUE),
    Precip_Annual       = mean(Precip, na.rm = TRUE),
    Temp_larva_period   = mean(Temp[Month %in% 6:8], na.rm = TRUE),
    Precip_larva_period = mean(Precip[Month %in% 6:8], na.rm = TRUE),
    .groups = "drop"
  )

df_dtr <- climate_daily %>%
  group_by(Year) %>%
  summarise(
    DTR_Annual       = mean(Max_Temp - Min_Temp, na.rm = TRUE),
    DTR_larva_period = mean((Max_Temp - Min_Temp)[Month %in% 6:8], na.rm = TRUE),
    .groups = "drop"
  )

climate_df <- df_month %>% left_join(df_dtr, by = "Year")

sample_info <- sample_info %>% left_join(climate_df, by = "Year")

# ============================================================================
# SECTION 3: CLR TRANSFORMATION
# ============================================================================

pseudo <- min(tpm_matrix[tpm_matrix > 0], na.rm = TRUE) * 0.5
tpm_pseudo <- tpm_matrix
tpm_pseudo[tpm_pseudo == 0] <- pseudo

clr_matrix <- as.data.frame(clr(tpm_pseudo))
rownames(clr_matrix) <- rownames(tpm_matrix)

# ============================================================================
# SECTION 4: ENVIRONMENTAL MATRIX
# ============================================================================

env_sub <- sample_info %>%
  dplyr::select(Year, Temp_Annual, Precip_larva_period, Temp_larva_period) %>%
  mutate(Year = as.numeric(Year)) %>%
  as.data.frame()
rownames(env_sub) <- sample_info$Sample_full

# Remove incomplete cases
keep     <- complete.cases(env_sub)
clr_use  <- clr_matrix[keep, ]
env_use  <- env_sub[keep, ]
comm_use <- as.matrix(tpm_matrix[keep, ])
meta_use <- sample_info[keep, ]

# ============================================================================
# SECTION 5: db-RDA
# ============================================================================

set.seed(123)
dbrda <- capscale(
  clr_use ~ Year + Temp_Annual + Precip_larva_period + Temp_larva_period,
  data = env_use,
  distance = "euclidean"
)

# --- Permutation tests ---
set.seed(123)
cat("\n--- db-RDA ANOVA (overall) ---\n")
dbrda_anova <- anova.cca(dbrda, permutations = 999)
print(dbrda_anova)

set.seed(123)
cat("\n--- db-RDA ANOVA (by margin) ---\n")
dbrda_anova_margin <- anova.cca(dbrda, by = "margin", permutations = 999)
print(dbrda_anova_margin)

# --- Sequential ANOVA (Type I SS) with % variance ---
set.seed(123)
cat("\n--- db-RDA ANOVA (by terms, sequential) ---\n")
dbrda_anova_terms <- anova.cca(dbrda, by = "terms", permutations = 999)
anova_terms_df <- as.data.frame(dbrda_anova_terms)
anova_terms_df$Percent_Variance <- anova_terms_df$Variance / sum(anova_terms_df$Variance) * 100
cat("\n--- Sequential (Type I) SS with % variance explained ---\n")
print(round(anova_terms_df, 3))

# Variance explained
eigs     <- eigenvals(dbrda)
pct_var  <- eigs / sum(eigs) * 100
cap1_pct <- pct_var[["CAP1"]]
cap2_pct <- pct_var[["CAP2"]]

# ============================================================================
# SECTION 6: EXTRACT SCORES
# ============================================================================

# --- Site scores ---
sites <- as.data.frame(scores(dbrda, display = "wa", choices = 1:2)) %>%
  setNames(c("Axis1", "Axis2")) %>%
  rownames_to_column("SampleID") %>%
  left_join(meta_use %>% dplyr::select(Sample_full, Year),
            by = c("SampleID" = "Sample_full")) %>%
  mutate(Year = as.factor(as.integer(Year)))

# --- Biplot arrows (env vectors) ---
arrow_scale <- 4
arrows <- as.data.frame(scores(dbrda, display = "bp", choices = 1:2)) %>%
  setNames(c("Axis1", "Axis2")) %>%
  rownames_to_column("Variable") %>%
  mutate(
    Label = recode(Variable,
                   Year                = "Year",
                   Temp_Annual         = "Annual Temp.",
                   Precip_larva_period = "Larval Precip.",
                   Temp_larva_period   = "Larval Temp."
    ),
    Axis1s = Axis1 * arrow_scale,
    Axis2s = Axis2 * arrow_scale
  )

# --- Species scores (bins) ---
sppscores(dbrda) <- comm_use
species <- as.data.frame(scores(dbrda, display = "sp", choices = 1:2)) %>%
  setNames(c("Axis1", "Axis2")) %>%
  rownames_to_column("Bin") %>%
  mutate(importance = sqrt(Axis1^2 + Axis2^2)) %>%
  filter(importance >= 1)

# --- Centroids per year ---
centroids <- sites %>%
  group_by(Year) %>%
  summarise(Axis1 = mean(Axis1), Axis2 = mean(Axis2), .groups = "drop")

# ============================================================================
# SECTION 7: COLOUR PALETTE — hardcoded from 16S (14 years) for consistency
# ============================================================================

all_years <- sort(unique(sites$Year))
yr_num    <- as.numeric(as.character(all_years))

year_pal_full <- c(
  "1995" = "#D1C4E9", "2006" = "#BDAEDE", "2007" = "#A999D3",
  "2009" = "#9484C8", "2010" = "#816FBD", "2011" = "#6D5AB2",
  "2012" = "#5945A7", "2013" = "#44309C", "2014" = "#311B92",
  "2018" = "#FFF59D", "2019" = "#F8CC75", "2020" = "#F2A34E",
  "2021" = "#EC7927", "2022" = "#E65100"
)

# Subset to years present in bins data
year_pal <- year_pal_full[as.character(sort(yr_num))]

# ============================================================================
# SECTION 8: THEME
# ============================================================================

theme_fig <- theme_bw() +
  theme(
    panel.grid      = element_blank(),
    text            = element_text(size = 12, family = "serif"),
    legend.position = "none"
  )

# ============================================================================
# SECTION 9: MAIN db-RDA PLOT
# ============================================================================

max_imp <- ceiling(max(species$importance) * 2) / 2

# Define 3-level legend breaks based on actual importance range
imp_min <- floor(min(species$importance))
imp_max <- floor(max(species$importance))
imp_mid <- round((imp_min + imp_max) / 2)
imp_breaks <- unique(c(imp_min, imp_mid, imp_max))

p_main <- ggplot(sites, aes(Axis1, Axis2)) +
  # Sample points
  geom_point(aes(colour = Year), alpha = 0.3, size = 2.5, show.legend = FALSE) +
  # Centroids (filled circle, thin border)
  geom_point(data = centroids, aes(fill = Year),
             size = 6, shape = 21, colour = "black", stroke = 0.3) +
  # Year labels (centroids)
  geom_text_repel(data = centroids, aes(label = Year),
                  size = 3.5, family = "serif", fontface = "bold",
                  nudge_y = 0.05, box.padding = 1.0, point.padding = 0.6,
                  force = 3, force_pull = 0.5,
                  min.segment.length = 0, segment.size = 0.3,
                  max.overlaps = Inf, seed = 42) +
  # Environmental arrows (standard)
  geom_segment(data = arrows,
               aes(x = 0, y = 0, xend = Axis1s, yend = Axis2s),
               arrow = arrow(length = unit(0.3, "cm")),
               colour = "black", linewidth = 0.8) +
  geom_text_repel(data = arrows, aes(Axis1s, Axis2s, label = Label),
                  size = 3.5, family = "serif", fontface = "bold",
                  box.padding = 0.5, segment.color = "grey50") +
  # Top bins (species scores) — size mapped to importance
  geom_point(data = species, aes(size = importance),
             colour = "darkred", shape = 15) +
  geom_text_repel(data = species, aes(label = Bin), force = 5,
                  size = 3, family = "serif", fontface = "italic",
                  colour = "darkred", nudge_y = -0.05,
                  box.padding = 0.6, point.padding = 0.4,
                  segment.color = "darkred", segment.size = 0.3,
                  min.segment.length = 0,
                  max.overlaps = Inf, seed = 42) +
  # Scales
  scale_colour_manual(values = year_pal, guide = "none") +
  scale_fill_manual(values = year_pal, name = "Year",
                    guide = guide_legend(override.aes = list(
                      shape = 21, size = 6, alpha = 1, stroke = 0.3))) +
  scale_size_continuous(range = c(3, 7), name = "Bin\nImportance",
                        breaks = imp_breaks,
                        limits = c(imp_min, max(species$importance))) +
  coord_fixed(ratio = 1 / 2.5) +
  labs(x = sprintf("dbRDA1 (%.1f%%)", cap1_pct),
       y = sprintf("dbRDA2 (%.1f%%)", cap2_pct),
       title = "db-RDA: Metagenomic bins (Aitchison distance)") +
  theme_fig +
  theme(legend.position = "right",
        legend.text  = element_text(size = 10, family = "serif"),
        legend.title = element_text(size = 12, family = "serif", face = "bold"))

# ============================================================================
# SECTION 10: STATISTICAL TESTS — Pre-2018 vs Post-2018
# ============================================================================

# Create period grouping
sites <- sites %>%
  mutate(Period = ifelse(as.numeric(as.character(Year)) < 2018, "Pre-2018", "Post-2018"),
         Period = factor(Period, levels = c("Pre-2018", "Post-2018")))

# --- Wilcoxon rank-sum test (two groups) ---
wt_axis1 <- wilcox.test(Axis1 ~ Period, data = sites)
wt_axis2 <- wilcox.test(Axis2 ~ Period, data = sites)

cat("\n--- Wilcoxon (Pre-2018 vs Post-2018): Axis1 (dbRDA1) ---\n")
print(wt_axis1)
cat("\n--- Wilcoxon (Pre-2018 vs Post-2018): Axis2 (dbRDA2) ---\n")
print(wt_axis2)

# Format p-values for annotation
fmt_p <- function(p) {
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  return("ns")
}

label_axis1 <- fmt_p(wt_axis1$p.value)
label_axis2 <- fmt_p(wt_axis2$p.value)

cat("\nAxis1 p =", signif(wt_axis1$p.value, 3), label_axis1, "\n")
cat("Axis2 p =", signif(wt_axis2$p.value, 3), label_axis2, "\n")

# ============================================================================
# SECTION 11: MARGINAL BOXPLOTS — per year
# ============================================================================

# Extract axis ranges from main plot to ensure alignment
ax1_range <- layer_scales(p_main)$x$range$range
ax2_range <- layer_scales(p_main)$y$range$range

# --- Top plot: Axis1 (dbRDA1) scores by Year ---
p_box_top <- ggplot(sites, aes(x = Year, y = Axis1, fill = Year)) +
  geom_boxplot(alpha = 0.7, colour = NA, outlier.shape = NA) +
  stat_summary(fun = median, fun.min = median, fun.max = median,
               geom = "errorbar",
               width = 0.7, linewidth = 0.3,
               colour = "black", show.legend = FALSE) +
  scale_fill_manual(values = year_pal) +
  scale_y_continuous(limits = ax1_range, expand = expansion(0)) +
  coord_flip() +
  labs(y = NULL, x = NULL) +
  theme_fig +
  theme(
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y  = element_text(size = 7, family = "serif"),
    plot.margin  = margin(2, 0, 0, 0)
  )

# --- Right plot: Axis2 (dbRDA2) scores by Year ---
p_box_right <- ggplot(sites, aes(x = Year, y = Axis2, fill = Year)) +
  geom_boxplot(alpha = 0.7, colour = NA, outlier.shape = NA) +
  stat_summary(fun = median, fun.min = median, fun.max = median,
               geom = "errorbar",
               width = 0.7, linewidth = 0.3,
               colour = "black", show.legend = FALSE) +
  scale_fill_manual(values = year_pal) +
  scale_y_continuous(limits = ax2_range, expand = expansion(0)) +
  labs(y = NULL, x = NULL) +
  theme_fig +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x  = element_text(size = 7, family = "serif"),
    plot.margin  = margin(0, 2, 0, 0)
  )

# ============================================================================
# SECTION 12: ASSEMBLE COMPOSITE FIGURE
# ============================================================================

p_composite <- p_main %>%
  insert_xaxis_grob(p_box_top,   grid::unit(1.5, "in"), position = "top") %>%
  insert_yaxis_grob(p_box_right, grid::unit(1.5, "in"), position = "right") %>%
  ggdraw()

print(p_composite)

# ============================================================================
# SECTION 13: SAVE OUTPUT
# ============================================================================

ggsave(
  file.path(output_dir, "dbrda_bins_boxplot_margins.pdf"),
  p_composite, width = 12, height = 10, dpi = 300
)
ggsave(
  file.path(output_dir, "dbrda_bins_boxplot_margins.png"),
  p_composite, width = 12, height = 10, dpi = 300
)

cat("\n--- Figure saved ---\n")

# ============================================================================
# SECTION 14: EXPORT STATISTICAL RESULTS
# ============================================================================

wilcox_summary <- tibble(
  Axis      = c("dbRDA1", "dbRDA2"),
  Test      = "Wilcoxon (Pre-2018 vs Post-2018)",
  Statistic = c(wt_axis1$statistic, wt_axis2$statistic),
  p_value   = c(wt_axis1$p.value, wt_axis2$p.value),
  Significance = c(label_axis1, label_axis2)
)

write_csv(wilcox_summary, file.path(output_dir, "wilcoxon_pre_post_bins_dbrda_axes.csv"))

cat("\n--- Statistical results exported ---\n")

# ============================================================================
# SECTION 15: SUPPLEMENTARY TABLES — export to mgdbrda/
# ============================================================================

out_dir <- file.path(output_dir, "mgdbrda")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- Model summary ---
cat("\n============================================================\n")
cat("Supplementary: Model summary for Aitchison-based db-RDA\n")
cat("============================================================\n\n")

print(summary(dbrda))

# --- Eigenvalues and % variance explained ---
cat("\n--- Eigenvalues and % variance explained ---\n")
print(round(pct_var, 2))

# --- Biplot scores (environmental vectors) ---
biplot_scores <- as.data.frame(scores(dbrda, display = "bp", choices = c(1, 2)))
cat("\n--- Biplot scores (environmental vectors) ---\n")
print(biplot_scores)

# --- Top bins by importance ---
top_bins <- as.data.frame(scores(dbrda, display = "sp", choices = c(1, 2))) %>%
  setNames(c("dbRDA1", "dbRDA2")) %>%
  rownames_to_column("Bin") %>%
  mutate(importance = sqrt(dbRDA1^2 + dbRDA2^2)) %>%
  slice_max(importance, n = 10) %>%
  arrange(desc(importance))

cat("\n--- Top 10 bins by importance ---\n")
print(top_bins)

# --- Export CSVs ---

# Table a: Variance partitioning
partitioning <- data.frame(
  Component  = c("Total", "Constrained", "Unconstrained"),
  Inertia    = c(dbrda$tot.chi, dbrda$CCA$tot.chi, dbrda$CA$tot.chi),
  Proportion = c(1, dbrda$CCA$tot.chi / dbrda$tot.chi, dbrda$CA$tot.chi / dbrda$tot.chi)
)
write.csv(partitioning, file.path(out_dir, "Table_S_partitioning.csv"), row.names = FALSE)

# Table b: Sequential ANOVA (Type I) with % variance
anova_export_df <- tibble::rownames_to_column(anova_terms_df, "Term")
write.csv(anova_export_df, file.path(out_dir, "Table_S_anova_terms.csv"), row.names = FALSE)

# Table c: Marginal ANOVA
margin_df <- as.data.frame(dbrda_anova_margin)
margin_df <- tibble::rownames_to_column(margin_df, "Term")
write.csv(margin_df, file.path(out_dir, "Table_S_anova_margin.csv"), row.names = FALSE)

# Table d: Top bins
write.csv(top_bins, file.path(out_dir, "Table_S_top_bins.csv"), row.names = FALSE)

cat("\n--- Supplementary CSV files written to mgdbrda/ ---\n")
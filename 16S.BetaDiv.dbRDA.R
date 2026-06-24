# ============================================================================
# Figure 4: db-RDA (Weighted UniFrac) with marginal boxplots + CLD
# ggarrow distinct arrow heads, no in-plot arrow labels
# ============================================================================

# ============================================================================
# SECTION 0: SETUP
# ============================================================================

library(phyloseq)
library(tidyverse)
library(vegan)
library(ggrepel)
library(cowplot)
library(ggforce)
library(ggpubr)

# --- Paths ---
output_dir <- "anal/butterfly_project_anal/fig_plotting/V5"

# ============================================================================
# SECTION 1: DATA PREPARATION
# ============================================================================

ps <- readRDS("anal/butterfly_project_anal/data/bnti/ps_Abundant.rds")

# Community matrix (samples x taxa)
comm <- otu_table(ps)
if (taxa_are_rows(ps)) comm <- t(comm)
comm <- as(comm, "matrix")

# Metadata
meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE) %>%
  rownames_to_column("SampleID")

# Environmental variables
env_sub <- transform(
  data.frame(sample_data(ps))[, c("Year", "Temp_Annual", "Precip_larva_period", "Temp_larva_period")],
  Year = as.numeric(as.character(Year))
)

# Remove incomplete cases
comm    <- comm[complete.cases(env_sub), ]
env_sub <- env_sub[complete.cases(env_sub), ]
meta    <- meta %>% filter(SampleID %in% rownames(comm))

# Distance matrix (Weighted UniFrac)
dist_wuf <- UniFrac(ps, weighted = TRUE, normalized = TRUE, parallel = FALSE)
dist_mat <- as.matrix(dist_wuf)

# Taxonomy lookup
tax <- as.data.frame(tax_table(ps)) %>%
  rownames_to_column("OTU")

# ============================================================================
# SECTION 2: db-RDA
# ============================================================================

set.seed(123)
dbrda <- capscale(
  dist_mat ~ Year + Temp_Annual + Precip_larva_period + Temp_larva_period,
  data = env_sub
)

# --- Permutation tests ---
set.seed(123)
cat("\n--- db-RDA ANOVA (overall) ---\n")
print(anova.cca(dbrda, permutations = 999))

set.seed(123)
cat("\n--- db-RDA ANOVA (by margin) ---\n")
dbrda_anova_margin_fig <- anova.cca(dbrda, by = "margin", permutations = 999)
print(dbrda_anova_margin_fig)

# --- Sequential ANOVA (Type I SS) with % variance ---
set.seed(123)
cat("\n--- db-RDA ANOVA (by terms, sequential) ---\n")
dbrda_anova_terms_fig <- anova.cca(dbrda, by = "terms", permutations = 999)
anova_terms_fig_df <- as.data.frame(dbrda_anova_terms_fig)
anova_terms_fig_df$Percent_Variance <- anova_terms_fig_df$SumOfSqs / sum(anova_terms_fig_df$SumOfSqs) * 100
cat("\n--- Sequential (Type I) SS with % variance explained ---\n")
print(round(anova_terms_fig_df, 3))

# Variance explained
eigs     <- eigenvals(dbrda)
pct_var  <- eigs / sum(eigs) * 100
cap1_pct <- pct_var[["CAP1"]]
cap2_pct <- pct_var[["CAP2"]]

# ============================================================================
# SECTION 3: EXTRACT SCORES
# ============================================================================

# --- Site scores ---
sites <- as.data.frame(scores(dbrda, display = "wa")) %>%
  setNames(c("Axis1", "Axis2")) %>%
  rownames_to_column("SampleID") %>%
  left_join(meta %>% dplyr::select(SampleID, Year, Temp_Annual,
                                   Precip_larva_period, Temp_larva_period),
            by = "SampleID") %>%
  mutate(Year = as.factor(as.integer(Year)))

# --- Biplot arrows (env vectors) ---
arrow_scale <- 2.5
arrows <- as.data.frame(scores(dbrda, display = "bp")) %>%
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

# --- Species scores (top 10) ---
sppscores(dbrda) <- comm
species <- as.data.frame(scores(dbrda, display = "sp")) %>%
  setNames(c("Axis1", "Axis2")) %>%
  rownames_to_column("OTU") %>%
  left_join(tax %>% dplyr::select(OTU, Genus), by = "OTU") %>%
  mutate(importance = sqrt(Axis1^2 + Axis2^2)) %>%
  filter(importance >= 1 & importance <= 2)

# --- Centroids per year ---
centroids <- sites %>%
  group_by(Year) %>%
  summarise(Axis1 = mean(Axis1), Axis2 = mean(Axis2), .groups = "drop")

# ============================================================================
# SECTION 4: COLOUR PALETTE (purple = pre-2018, orange = post-2018)
# ============================================================================

all_years <- sort(unique(sites$Year))
yr_num    <- as.numeric(as.character(all_years))

cols_pre  <- colorRampPalette(c("#D1C4E9", "#311B92"))(sum(yr_num < 2018))
cols_post <- colorRampPalette(c("#FFF59D", "#E65100"))(sum(yr_num >= 2018))
year_pal  <- setNames(c(cols_pre, cols_post), as.character(all_years))

# ============================================================================
# SECTION 6: THEME
# ============================================================================

theme_fig <- theme_bw() +
  theme(
    panel.grid      = element_blank(),
    text            = element_text(size = 12, family = "serif"),
    legend.position = "none"
  )

# ============================================================================
# SECTION 7: MAIN db-RDA PLOT
# ============================================================================

max_imp <- ceiling(max(species$importance) * 2) / 2

p_main <- ggplot(sites, aes(Axis1, Axis2)) +
  # Sample points
  geom_point(aes(colour = Year), alpha = 0.3, size = 2.5, show.legend = FALSE) +
  # Centroids (triangles)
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
  # Top taxa (species scores) — fixed size, no scale
  geom_point(data = species,
             colour = "darkred", shape = 15, size = 5) +
  geom_text_repel(data = species, aes(label = Genus), force = 5,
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
  coord_fixed(ratio = 1 / 1.8) +
  labs(x = sprintf("dbRDA1 (%.1f%%)", cap1_pct),
       y = sprintf("dbRDA2 (%.1f%%)", cap2_pct),
       title = "Distance-based RDA (Weighted UniFrac)") +
  theme_fig +
  theme(legend.position = "right",
        legend.text  = element_text(size = 10, family = "serif"),
        legend.title = element_text(size = 12, family = "serif", face = "bold"))

# ============================================================================
# SECTION 9: STATISTICAL TESTS — pre-2018 vs post-2018
# ============================================================================

# Create period grouping
sites <- sites %>%
  mutate(Period = ifelse(as.numeric(as.character(Year)) < 2018, "Pre-2018", "Post-2018"),
         Period = factor(Period, levels = c("Pre-2018", "Post-2018")))

# --- Wilcoxon rank-sum test (two groups) ---
wt_axis1 <- wilcox.test(Axis1 ~ Period, data = sites)
wt_axis2 <- wilcox.test(Axis2 ~ Period, data = sites)

cat("\n--- Wilcoxon (Pre vs Post 2018): Axis1 (dbRDA1) ---\n")
print(wt_axis1)
cat("\n--- Wilcoxon (Pre vs Post 2018): Axis2 (dbRDA2) ---\n")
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
# SECTION 10: MARGINAL BOXPLOTS — axis-matched via manual limits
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

# Step 1: Main plot with marginal boxplots
p_composite <- p_main %>%
  insert_xaxis_grob(p_box_top,   grid::unit(1.5, "in"), position = "top") %>%
  insert_yaxis_grob(p_box_right, grid::unit(1.5, "in"), position = "right") %>%
  ggdraw()

print(p_composite)

# ============================================================================
# SECTION 13: SAVE OUTPUT
# ============================================================================

ggsave(
  file.path(output_dir, "dbrda_16S_boxplot_margins.pdf"),
  p_composite, width = 12, height = 10, dpi = 300
)
ggsave(
  file.path(output_dir, "dbrda_16S_boxplot_margins.png"),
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

write_csv(wilcox_summary, file.path(output_dir, "wilcoxon_pre_post_16S_dbrda_axes.csv"))

cat("\n--- Statistical results exported ---\n")

out_dir <- "anal/butterfly_project_anal/fig_plotting/V5/dbrda"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# Table S8: Model summary for Weighted UniFrac distance-based db-RDA
# ============================================================================

# ----------------------------------------------------------------------------
# 1. Data preparation (consistent with Figure 4)
# ----------------------------------------------------------------------------

ps <- readRDS("anal/butterfly_project_anal/data/bnti/ps_Abundant.rds")

# Community matrix (samples x taxa)
comm <- otu_table(ps)
if (taxa_are_rows(ps)) comm <- t(comm)
comm <- as(comm, "matrix")

# Metadata
meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE) %>%
  rownames_to_column("SampleID")

# Environmental variables
env_vars <- c("Year", "Temp_Annual", "Precip_larva_period", "Temp_larva_period")
env <- data.frame(sample_data(ps))
env$Year <- as.numeric(as.character(env$Year))
env_sub <- env[, env_vars]

# Remove incomplete cases
keep <- complete.cases(env_sub)
comm     <- comm[keep, ]
env_sub  <- env_sub[keep, ]
meta     <- meta %>% filter(SampleID %in% rownames(comm))

# Distance matrix (Weighted UniFrac — consistent with Figure 4)
dist_wuf <- UniFrac(ps, weighted = TRUE, normalized = TRUE, parallel = FALSE)
dist_mat <- as.matrix(dist_wuf)

# Taxonomy lookup
tax <- as.data.frame(tax_table(ps)) %>%
  rownames_to_column("OTU")

# ----------------------------------------------------------------------------
# 2. db-RDA
# ----------------------------------------------------------------------------

set.seed(123)
dbrda <- capscale(
  dist_mat ~ Year + Temp_Annual + Precip_larva_period + Temp_larva_period,
  data = env_sub
)

# ----------------------------------------------------------------------------
# 3. Model summary
# ----------------------------------------------------------------------------

cat("\n============================================================\n")
cat("Table S8. Model summary for Weighted UniFrac based db-RDA\n")
cat("============================================================\n\n")

print(summary(dbrda))

# ----------------------------------------------------------------------------
# 4. Overall ANOVA permutation test
# ----------------------------------------------------------------------------

set.seed(123)
dbrda_anova <- anova.cca(dbrda, permutations = 999)

cat("\n--- Overall ANOVA (permutation test) ---\n")
print(dbrda_anova)

# ----------------------------------------------------------------------------
# 5. ANOVA by terms (sequential, Type I SS) with % variance
# ----------------------------------------------------------------------------

set.seed(123)
dbrda_anova_terms <- anova.cca(dbrda, by = "terms", permutations = 999)
anova_terms_df <- as.data.frame(dbrda_anova_terms)
anova_terms_df$Percent_Variance <- anova_terms_df$SumOfSqs / sum(anova_terms_df$SumOfSqs) * 100

cat("\n--- ANOVA by terms (sequential, Type I) with % variance ---\n")
print(round(anova_terms_df, 3))

# ----------------------------------------------------------------------------
# 6. ANOVA by margin (Type III SS)
# ----------------------------------------------------------------------------

set.seed(123)
dbrda_anova_margin <- anova.cca(dbrda, by = "margin", permutations = 999)
dbrda_anova_margin_df <- as.data.frame(dbrda_anova_margin)
dbrda_anova_margin_df$Percent_Variance <- dbrda_anova_margin_df$SumOfSqs / sum(dbrda_anova_margin_df$SumOfSqs) * 100

cat("\n--- ANOVA by margin ---\n")
print(dbrda_anova_margin_df)

# ----------------------------------------------------------------------------
# 7. Eigenvalues and % variance explained
# ----------------------------------------------------------------------------

eigs    <- eigenvals(dbrda)
pct_var <- eigs / sum(eigs) * 100

cat("\n--- Eigenvalues and % variance explained ---\n")
print(round(pct_var, 2))

# ----------------------------------------------------------------------------
# 8. Top 10 taxa by importance (species scores)
# ----------------------------------------------------------------------------

sppscores(dbrda) <- comm

sp_scores <- scores(dbrda, display = "sp", choices = c(1, 2))
top_taxa <- as.data.frame(sp_scores) %>%
  setNames(c("dbRDA1", "dbRDA2")) %>%
  rownames_to_column("OTU") %>%
  left_join(tax %>% dplyr::select(OTU, Genus), by = "OTU") %>%
  mutate(importance = sqrt(dbRDA1^2 + dbRDA2^2)) %>%
  slice_max(importance, n = 10) %>%
  arrange(desc(importance))

cat("\n--- Top 10 taxa by importance ---\n")
print(top_taxa)

# ----------------------------------------------------------------------------
# 9. Biplot scores (environmental vectors)
# ----------------------------------------------------------------------------

biplot_scores <- as.data.frame(scores(dbrda, display = "bp", choices = c(1, 2)))

cat("\n--- Biplot scores (environmental vectors) ---\n")
print(biplot_scores)

# ----------------------------------------------------------------------------
# 10. Export key results to CSV
# ----------------------------------------------------------------------------

partitioning <- data.frame(
  Component  = c("Total", "Constrained", "Unconstrained"),
  Inertia    = c(dbrda$tot.chi, dbrda$CCA$tot.chi, dbrda$CA$tot.chi),
  Proportion = c(1, dbrda$CCA$tot.chi / dbrda$tot.chi, dbrda$CA$tot.chi / dbrda$tot.chi)
)
write.csv(partitioning, file.path(out_dir, "Table_S8a_partitioning.csv"), row.names = FALSE)

# Export sequential ANOVA with % variance
anova_export_df <- anova_terms_df
anova_export_df <- tibble::rownames_to_column(anova_export_df, "Term")
write.csv(anova_export_df, file.path(out_dir, "Table_S8b_anova_terms.csv"), row.names = FALSE)

margin_df <- as.data.frame(dbrda_anova_margin_df)
margin_df <- tibble::rownames_to_column(margin_df, "Term")
write.csv(margin_df, file.path(out_dir, "Table_S8c_anova_margin.csv"), row.names = FALSE)

write.csv(top_taxa, file.path(out_dir, "Table_S8d_top_taxa.csv"), row.names = FALSE)

cat("\n--- CSV files written ---\n")
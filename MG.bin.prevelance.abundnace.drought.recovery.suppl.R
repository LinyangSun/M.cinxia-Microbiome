# ============================================================================
# Figure S14: Abundance boxplot (5×5 facet)
# Figure S15: Prevalence barplot (5×5 facet)
# Each PDF: 169×240 mm, 8pt font, serif
# ============================================================================

library(tidyverse)
library(dunn.test)
library(patchwork)

# ----------------------------------------------------------------------------
# 0. Configuration
# ----------------------------------------------------------------------------
main_dir      <- "anal/butterfly_project_anal/data/metagenomic_data"
TPM_THRESHOLD <- 300
out_dir       <- "anal/butterfly_project_anal/fig_plotting/V5"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Page dimensions
page_w_in <- 169 / 25.4   # ~6.65 in
page_h_in <- 240 / 25.4   # ~9.45 in

# Font sizes
base_size       <- 8
text_size_label <- 2.5   # geom_text size (ggplot mm units, ~8pt)
text_size_tag   <- 3.2   # figure number tag

# Colour palette
period_cols <- c(
  "Pre-drought"  = "#4393C3",
  "2018"         = "#D6604D",
  "2019"         = "#F4A582",
  "Post-drought" = "#92C5DE"
)

# Key comparisons for significance annotation
# Use all 6 pairwise comparisons — match regardless of dunn.test output order
key_pairs <- list(
  c("Pre-drought", "2018"),
  c("Pre-drought", "2019"),
  c("Pre-drought", "Post-drought"),
  c("2018", "2019"),
  c("2018", "Post-drought"),
  c("2019", "Post-drought")
)

# Helper: normalize a comparison string so order doesn't matter
normalize_comparison <- function(comp) {
  parts <- str_trim(str_split(comp, " - ")[[1]])
  paste(sort(parts), collapse = " - ")
}

key_normalized <- sapply(key_pairs, function(p) paste(sort(p), collapse = " - "))

# ----------------------------------------------------------------------------
# 1. Data loading & processing
# ----------------------------------------------------------------------------
df <- read_tsv(file.path(main_dir, "all_samples_coverage_bin.tsv"))
tpm_cols <- grep("TPM$", colnames(df), value = TRUE)

coverage_df <- df %>%
  dplyr::select(Genome, all_of(tpm_cols)) %>%
  filter(Genome != "unmapped")
colnames(coverage_df) <- c("Genome", gsub(" TPM$", "", tpm_cols))

coverage_long <- coverage_df %>%
  pivot_longer(cols = -Genome, names_to = "Sample_full", values_to = "TPM") %>%
  mutate(
    Year_code = str_extract(Sample_full, "^[^-_]+"),
    Year = case_when(
      Year_code %in% c("09", "AF09") ~ 2009,
      Year_code == "AF10" ~ 2010,
      Year_code == "AF11" ~ 2011,
      Year_code == "AF12" ~ 2012,
      Year_code == "AF18" ~ 2018,
      Year_code %in% c("AF19", "af19") ~ 2019,
      Year_code %in% c("AF20", "af20") ~ 2020,
      Year_code %in% c("AF21", "af21") ~ 2021,
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(Year)) %>%
  mutate(
    TPM_filtered = ifelse(TPM < TPM_THRESHOLD, 0, TPM),
    present      = as.integer(TPM_filtered > 0),
    is_2018      = ifelse(Year == 2018, 1, 0)
  )

# ----------------------------------------------------------------------------
# 2. Period grouping + remove all-zero samples
# ----------------------------------------------------------------------------
coverage_long <- coverage_long %>%
  group_by(Sample_full) %>%
  filter(sum(TPM) > 0) %>%
  ungroup() %>%
  mutate(
    period = case_when(
      Year %in% c(2009, 2010, 2011, 2012) ~ "Pre-drought",
      Year == 2018                         ~ "2018",
      Year == 2019                         ~ "2019",
      Year %in% c(2020, 2021)              ~ "Post-drought"
    ),
    period = factor(period, levels = c("Pre-drought", "2018", "2019", "Post-drought"))
  )

cat("\n=== Samples per period ===\n")
print(coverage_long %>% distinct(Sample_full, period) %>% count(period))

# ----------------------------------------------------------------------------
# 3. Helper function
# ----------------------------------------------------------------------------
parse_comparison <- function(df) {
  # Use sub() with first/last match to split on " - " without breaking "Pre-drought"
  df %>%
    mutate(
      group1 = str_trim(sub(" - .*$", "", comparison)),
      group2 = str_trim(sub("^.*? - ", "", comparison)),
      x1 = case_when(
        group1 == "Pre-drought"  ~ 1L, group1 == "2018" ~ 2L,
        group1 == "2019"         ~ 3L, group1 == "Post-drought" ~ 4L,
        TRUE ~ NA_integer_
      ),
      x2 = case_when(
        group2 == "Pre-drought"  ~ 1L, group2 == "2018" ~ 2L,
        group2 == "2019"         ~ 3L, group2 == "Post-drought" ~ 4L,
        TRUE ~ NA_integer_
      )
    )
}

# ----------------------------------------------------------------------------
# 4. Abundance: KW + Dunn's post-hoc
# ----------------------------------------------------------------------------
bins <- unique(coverage_long$Genome)

kw_dunn_results <- lapply(bins, function(bin) {
  d <- coverage_long %>% filter(Genome == bin)
  kw <- kruskal.test(TPM_filtered ~ period, data = d)
  dunn <- dunn.test::dunn.test(d$TPM_filtered, d$period, method = "bh", altp = TRUE)
  dunn_df <- tibble(
    comparison = dunn$comparisons,
    z          = dunn$Z,
    p_adj      = dunn$altP.adjusted
  )
  tibble(Genome = bin, kw_chi2 = kw$statistic, kw_pval = kw$p.value, dunn = list(dunn_df))
}) %>% bind_rows() %>%
  mutate(kw_padj = p.adjust(kw_pval, method = "BH"))

# ----------------------------------------------------------------------------
# 5. Prevalence: Chi-squared + pairwise Fisher's exact
# ----------------------------------------------------------------------------
fisher_results <- lapply(bins, function(bin) {
  d <- coverage_long %>% filter(Genome == bin)
  tab_global <- table(d$period, d$present)
  chi_global <- chisq.test(tab_global)
  pairs <- combn(levels(d$period), 2, simplify = FALSE)
  fisher_df <- lapply(pairs, function(pair) {
    sub <- d %>% filter(period %in% pair) %>% mutate(period = droplevels(period))
    tab <- table(sub$period, sub$present)
    ft  <- fisher.test(tab)
    tibble(comparison = paste(pair[1], "-", pair[2]), p_val = ft$p.value)
  }) %>% bind_rows() %>%
    mutate(p_adj = p.adjust(p_val, method = "BH"))
  tibble(Genome = bin, chi2_stat = chi_global$statistic, chi2_pval = chi_global$p.value,
         fisher = list(fisher_df))
}) %>% bind_rows() %>%
  mutate(chi2_padj = p.adjust(chi2_pval, method = "BH"))

# ----------------------------------------------------------------------------
# 6. Supplementary tables
# ----------------------------------------------------------------------------
supp_abundance <- kw_dunn_results %>%
  unnest(dunn) %>%
  dplyr::select(Genome, kw_chi2, kw_padj, comparison, z, p_adj) %>%
  dplyr::rename(dunn_z = z, dunn_p_adj = p_adj)

supp_prevalence <- fisher_results %>%
  unnest(fisher) %>%
  dplyr::select(Genome, chi2_stat, chi2_padj, comparison, p_val, p_adj) %>%
  dplyr::rename(fisher_p = p_val, fisher_p_adj = p_adj)

write.csv(supp_abundance,
          file.path(out_dir, "supp_table_abundance_kw_dunn.csv"), row.names = FALSE)
write.csv(supp_prevalence,
          file.path(out_dir, "supp_table_prevalence_fisher.csv"), row.names = FALSE)

# ----------------------------------------------------------------------------
# 7. Common theme (publication-ready, 8pt)
# ----------------------------------------------------------------------------
theme_pub <- theme_minimal(base_family = "serif", base_size = base_size) +
  theme(
    strip.text     = element_text(face = "bold", size = base_size),
    axis.title     = element_text(size = base_size),
    axis.text.x    = element_text(size = base_size, angle = 30, hjust = 1),
    axis.text.y    = element_text(size = base_size),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(color = "grey80", fill = NA, linewidth = 0.4),
    plot.title       = element_text(size = base_size, face = "bold",
                                    hjust = 0, margin = margin(b = 4)),
    plot.margin      = margin(6, 4, 4, 4)
  )

# ============================================================================
# 8. Figure S14: Abundance boxplot — 5 col × 5 row
# ============================================================================

# --- Significance annotations ---
# Show ALL significant pairwise comparisons (no filtering by specific pairs)

# DEBUG: print raw comparison strings from dunn.test
cat("\n=== DEBUG: Raw dunn.test comparison strings ===\n")
raw_comps <- kw_dunn_results %>% unnest(dunn) %>% pull(comparison) %>% unique()
print(raw_comps)

dunn_annot <- kw_dunn_results %>%
  unnest(dunn) %>%
  dplyr::select(Genome, comparison, p_adj) %>%
  mutate(
    sig = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  ) %>%
  parse_comparison() %>%
  filter(sig != "ns") %>%
  filter(!is.na(x1), !is.na(x2))    # safety: drop any unmatched groups

cat("\n=== Dunn significant annotations ===\n")
print(dunn_annot %>% dplyr::select(Genome, comparison, sig, x1, x2), n = Inf)

y_ranges <- coverage_long %>%
  mutate(log_tpm = log1p(TPM_filtered)) %>%
  group_by(Genome) %>%
  summarise(ymax = max(log_tpm), .groups = "drop")

dunn_annot <- dunn_annot %>%
  left_join(y_ranges, by = "Genome") %>%
  group_by(Genome) %>%
  mutate(rank = row_number(), y_pos = ymax * (1.02 + 0.06 * (rank - 1))) %>%
  ungroup()

# --- Plot data ---
plot_data <- coverage_long %>% mutate(log_tpm = log1p(TPM_filtered))

p_abund <- ggplot(plot_data, aes(x = period, y = log_tpm)) +
  geom_boxplot(aes(fill = period), outlier.shape = NA, width = 0.65, linewidth = 0.3) +
  geom_jitter(width = 0.12, size = 0.3, alpha = 0.25, color = "grey30") +
  geom_segment(
    data = dunn_annot,
    aes(x = x1, xend = x2, y = y_pos, yend = y_pos),
    linewidth = 0.3, color = "grey30", inherit.aes = FALSE
  ) +
  geom_text(
    data = dunn_annot,
    aes(x = (x1 + x2) / 2, y = y_pos, label = sig),
    vjust = -0.2, size = text_size_label, inherit.aes = FALSE
  ) +
  facet_wrap(~Genome, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = period_cols, name = NULL) +
  scale_x_discrete(labels = c("Pre", "2018", "2019", "Post")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  labs(
    x     = NULL,
    y     = expression(log(TPM + 1)),
    title = "Figure S14"
  ) +
  theme_pub

cat("\n>>> Saving Figure S14: Abundance\n")
ggsave(
  filename = file.path(out_dir, "FigureS14_Abundance.pdf"),
  plot     = p_abund,
  width    = page_w_in,
  height   = page_h_in,
  dpi      = 300,
  device   = "pdf"
)

# ============================================================================
# 9. Figure S15: Prevalence barplot — 5 col × 5 row
# ============================================================================

# --- Prevalence summary ---
prev_by_bin_period <- coverage_long %>%
  group_by(Genome, period) %>%
  summarise(
    prevalence = mean(present),
    n = n(),
    se = sqrt(prevalence * (1 - prevalence) / n),
    .groups = "drop"
  )

# --- Significance annotations ---
# Show ALL significant pairwise comparisons
fisher_annot <- fisher_results %>%
  unnest(fisher) %>%
  dplyr::select(Genome, comparison, p_adj) %>%
  mutate(
    sig = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  ) %>%
  parse_comparison() %>%
  filter(sig != "ns") %>%
  filter(!is.na(x1), !is.na(x2)) %>%
  group_by(Genome) %>%
  mutate(rank = row_number(), y_pos = 1.02 + 0.06 * (rank - 1)) %>%
  ungroup()

cat("\n=== Fisher significant annotations ===\n")
print(fisher_annot %>% dplyr::select(Genome, comparison, sig, x1, x2), n = Inf)

p_prev <- ggplot(prev_by_bin_period, aes(x = period, y = prevalence)) +
  geom_col(aes(fill = period), width = 0.65, color = "grey50", linewidth = 0.2) +
  geom_errorbar(aes(ymin = pmax(prevalence - se, 0), ymax = pmin(prevalence + se, 1)),
                width = 0.2, linewidth = 0.3) +
  geom_segment(
    data = fisher_annot,
    aes(x = x1, xend = x2, y = y_pos, yend = y_pos),
    linewidth = 0.3, color = "grey30", inherit.aes = FALSE
  ) +
  geom_text(
    data = fisher_annot,
    aes(x = (x1 + x2) / 2, y = y_pos, label = sig),
    vjust = -0.2, size = text_size_label, inherit.aes = FALSE
  ) +
  facet_wrap(~Genome, ncol = 5) +
  scale_fill_manual(values = period_cols, name = NULL) +
  scale_x_discrete(labels = c("Pre", "2018", "2019", "Post")) +
  coord_cartesian(ylim = c(0, 1.40), clip = "on") +
  scale_y_continuous(labels = scales::percent, breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  labs(
    x     = NULL,
    y     = "Prevalence",
    title = "Figure S15"
  ) +
  theme_pub

cat("\n>>> Saving Figure S15: Prevalence\n")
ggsave(
  filename = file.path(out_dir, "FigureS15_Prevalence.pdf"),
  plot     = p_prev,
  width    = page_w_in,
  height   = page_h_in,
  dpi      = 300,
  device   = "pdf"
)

cat("\n>>> Done. Figures saved to:", out_dir, "\n")
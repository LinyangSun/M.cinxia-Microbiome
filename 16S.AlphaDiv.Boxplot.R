library(tidyr)
library(tibble)
library(stringr)
library(dplyr)
library(phyloseq)
library(ggplot2)
library(cowplot)
library(ggnewscale)

# read data

load("anal/butterfly_project_anal/data/gg2_reanno/cinxia_gg2_PlantMicrobesRemoved.RData")
ps_genus <- tax_glom(cinxia, taxrank = "Genus")
ps_genus <- prune_taxa(taxa_sums(ps_genus) > 0, ps_genus)

# Alpha diversity
alpha_div <- estimate_richness(ps_genus, measures = c("Shannon", "Observed")) %>%
  rownames_to_column(var = "Sample")
alpha_div$Sample <- str_replace_all(alpha_div$Sample, "\\.", "-")
alpha_div$Year <- sample_data(ps_genus)$Year
alpha_div$Temp <- sample_data(ps_genus)$Temp_larva_period
alpha_div$Precip <- sample_data(ps_genus)$Precip_larva_period
alpha_div$Year_f <- factor(alpha_div$Year)

# Annual environment (for color strips)
annual_env <- alpha_div %>%
  group_by(Year_f) %>%
  summarise(Temp = mean(Temp), Precip = mean(Precip))

# ====================================================================
# Common theme
# ====================================================================
theme_clean <- theme(
  panel.background = element_rect(fill = "white", color = NA),
  axis.line = element_line(color = "black", size = 0.4),
  text = element_text(size = 12, family = "serif"),
  axis.title.y = element_text(size = 14, angle = 90, hjust = 0.5, vjust = 2),
  panel.grid = element_blank(),
  axis.text.y = element_text(size = 12, family = "serif"),
  plot.margin = margin(5, 10, 0, 10)
)

# ====================================================================
# Top panel: Observed Species
# ====================================================================
p_observed <- ggplot(alpha_div, aes(x = Year_f, y = Observed)) +
  geom_boxplot(fill = "white", color = "grey30", outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.3, color = "grey40") +
  labs(x = NULL, y = "Observed Species") +
  theme_clean +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

# ====================================================================
# Bottom panel: Shannon
# ====================================================================
p_shannon <- ggplot(alpha_div, aes(x = Year_f, y = Shannon)) +
  geom_boxplot(fill = "white", color = "grey30", outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.3, color = "grey40") +
  labs(x = NULL, y = "Shannon Index") +
  theme_clean +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

# ====================================================================
# Combined color strips using ggnewscale
# ====================================================================
p_strips <- ggplot() +
  # Temperature strip (y = 2)
  geom_tile(data = annual_env, aes(x = Year_f, y = 2, fill = Temp),
            height = 0.5, width = 1) +
  scale_fill_gradient(low = "white", high = "#D32F2F", name = "Temperature") +
  
  # New scale for precipitation
  new_scale_fill() +
  
  # Precipitation strip (y = 1)
  geom_tile(data = annual_env, aes(x = Year_f, y = 1, fill = Precip),
            height = 0.5, width = 1) +
  scale_fill_gradient(low = "white", high = "#1565C0", name = "Precipitation") +
  
  scale_y_continuous(breaks = c(1, 2), labels = c("Precip", "Temp"),
                     limits = c(0.5, 2.5)) +
  labs(x = NULL, y = NULL) +
  theme_void() +
  theme(
    axis.text.y = element_text(size = 10, family = "serif", hjust = 1),
    axis.text.x = element_text(size = 12, family = "serif", angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.text = element_text(size = 9, family = "serif"),
    legend.title = element_text(size = 10, family = "serif"),
    legend.key.size = unit(0.4, "cm"),
    legend.margin = margin(0, 20, 0, 20),
    plot.margin = margin(0, 10, 5, 10)
  )

# ====================================================================
# Combine
# ====================================================================
combined <- plot_grid(
  p_observed,
  p_shannon,
  p_strips,
  ncol = 1,
  align = "v",
  axis = "lr",
  rel_heights = c(3, 3, 2)
)

print(combined)

# Save
plotting_dir <- "anal/butterfly_project_anal/fig_plotting/V4"
ggsave(file.path(plotting_dir, "Figure2_AlphaDiversity_with_env_strips.pdf"),
       plot = combined,
       width = 8, height = 8, units = "in", dpi = 300, bg = "white")


# ====================================================================
# Linear model: temporal trend
# ====================================================================

results <- data.frame(
  Index = character(),
  Slope = numeric(),
  F_statistic = numeric(),
  R_squared = numeric(),
  p_value = numeric(),
  Significance = character(),
  stringsAsFactors = FALSE
)

for (idx in c("Shannon", "Observed")) {
  
  lm_fit <- lm(as.formula(paste(idx, "~ Year")), data = alpha_div)
  lm_summary <- summary(lm_fit)
  f_stat <- lm_summary$fstatistic[1]
  lm_p <- pf(f_stat, lm_summary$fstatistic[2], lm_summary$fstatistic[3], lower.tail = FALSE)
  slope <- coef(lm_fit)["Year"]
  r_sq <- lm_summary$r.squared
  
  results <- rbind(results, data.frame(
    Index = idx,
    Slope = round(slope, 5),
    F_statistic = round(f_stat, 4),
    R_squared = round(r_sq, 4),
    p_value = round(lm_p, 5),
    Significance = ifelse(lm_p < 0.05, "*", "ns")
  ))
}

# ====================================================================
# Save
# ====================================================================
write.csv(results, "alpha_diversity_lm_stats.csv", row.names = FALSE)

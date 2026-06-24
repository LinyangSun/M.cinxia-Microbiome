# ============================================================================
# Figure S5–S13: db-RDA panels — 5 PDFs (169×240 mm each)
# Each PDF: 2 db-RDA plots stacked vertically (last PDF has 1)
# 9 combinations: 3 distance metrics × 3 datasets
# Order: Bray×Rare, Bray×Abundant, Bray×All,
#        Jaccard×Rare, Jaccard×Abundant, Jaccard×All,
#        WUniFrac×Rare, WUniFrac×Abundant, WUniFrac×All
# ============================================================================

library(phyloseq)
library(tidyverse)
library(vegan)
library(ggrepel)
library(cowplot)
library(patchwork)

# ----------------------------------------------------------------------------
# 0. Configuration
# ----------------------------------------------------------------------------
datasets <- list(
  Rare     = "anal/butterfly_project_anal/data/bnti/ps_rare.rds",
  Abundant = "anal/butterfly_project_anal/data/bnti/ps_Abundant.rds",
  All      = "anal/butterfly_project_anal/data/bnti/ps_All.rds"
)

dist_methods <- c("bray", "jaccard", "unifrac")

dist_labels <- c(
  bray    = "Bray-Curtis",
  jaccard = "Jaccard",
  unifrac = "Weighted UniFrac"
)

dataset_labels <- c(
  Rare     = "Rare",
  Abundant = "Abundant",
  All      = "All"
)

out_dir <- "anal/butterfly_project_anal/fig_plotting/V5"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Page dimensions in mm → inches for ggsave
page_w_mm <- 169
page_h_mm <- 240
page_w_in <- page_w_mm / 25.4   # ~6.65 in
page_h_in <- page_h_mm / 25.4   # ~9.45 in

# Base font size (pt)
base_size <- 8

# geom_text / annotate size values (ggplot mm units)
# Bumped up from original (2 → 2.5, labels; 2.8 → 3.2, figure tag)
text_size_label <- 2.5   # year labels, arrow labels, genus labels
text_size_tag   <- 3.2   # figure number tag (top-left)

# ----------------------------------------------------------------------------
# Helper: compute distance matrix
# ----------------------------------------------------------------------------
compute_dist <- function(ps, comm, method) {
  if (method == "unifrac") {
    dist_out <- UniFrac(ps, weighted = TRUE, normalized = TRUE, parallel = FALSE)
  } else {
    dist_out <- vegdist(comm, method = method)
  }
  return(dist_out)
}

# ----------------------------------------------------------------------------
# Helper: run db-RDA and build ONE panel plot
# Arguments:
#   ps           — phyloseq object
#   dataset_name — "Rare" / "Abundant" / "All"
#   dist_method  — "bray" / "jaccard" / "unifrac"
#   fig_label    — e.g. "Figure S5"
# Returns a ggplot object
# ----------------------------------------------------------------------------
run_dbrda_panel <- function(ps, dataset_name, dist_method, fig_label) {
  
  # --- Data preparation ---
  
  comm <- otu_table(ps)
  if (taxa_are_rows(ps)) comm <- t(comm)
  comm <- as(comm, "matrix")
  
  meta <- data.frame(sample_data(ps), stringsAsFactors = FALSE) %>%
    rownames_to_column("SampleID")
  
  env_sub <- transform(
    data.frame(sample_data(ps))[, c("Year", "Temp_Annual",
                                    "Precip_larva_period",
                                    "Temp_larva_period")],
    Year = as.numeric(as.character(Year))
  )
  
  # Remove incomplete cases
  keep     <- complete.cases(env_sub)
  comm     <- comm[keep, ]
  env_sub  <- env_sub[keep, ]
  meta     <- meta %>% filter(SampleID %in% rownames(comm))
  
  # For UniFrac we need to prune the phyloseq to matching samples
  if (dist_method == "unifrac") {
    ps_sub   <- prune_samples(rownames(comm), ps)
    dist_bc  <- compute_dist(ps_sub, comm, dist_method)
  } else {
    dist_bc  <- compute_dist(ps, comm, dist_method)
  }
  dist_mat <- as.matrix(dist_bc)
  
  # Taxonomy lookup
  tax <- as.data.frame(tax_table(ps)) %>%
    rownames_to_column("OTU")
  
  # --- db-RDA ---
  set.seed(123)
  dbrda <- capscale(
    dist_mat ~ Year + Temp_Annual + Precip_larva_period + Temp_larva_period,
    data = env_sub
  )
  
  # Permutation tests
  set.seed(123)
  anova_overall <- anova.cca(dbrda, permutations = 999)
  set.seed(123)
  anova_margin  <- anova.cca(dbrda, by = "margin", permutations = 999)
  
  cat(sprintf("\n=== %s | %s | %s ===\n",
              fig_label, dataset_name, dist_labels[dist_method]))
  cat("--- Overall ANOVA ---\n"); print(anova_overall)
  cat("--- Margin ANOVA ---\n");  print(anova_margin)
  
  # Variance explained
  eigs     <- eigenvals(dbrda)
  pct_var  <- eigs / sum(eigs) * 100
  cap1_pct <- pct_var[["CAP1"]]
  cap2_pct <- pct_var[["CAP2"]]
  
  # --- Extract scores ---
  sites <- as.data.frame(scores(dbrda, display = "wa")) %>%
    setNames(c("Axis1", "Axis2")) %>%
    rownames_to_column("SampleID") %>%
    left_join(meta %>% dplyr::select(SampleID, Year, Temp_Annual,
                                     Precip_larva_period, Temp_larva_period),
              by = "SampleID") %>%
    mutate(Year = as.factor(as.integer(Year)))
  
  # Biplot arrows
  arrow_scale <- 2.5
  arrows <- as.data.frame(scores(dbrda, display = "bp")) %>%
    setNames(c("Axis1", "Axis2")) %>%
    rownames_to_column("Variable") %>%
    mutate(
      Label  = recode(Variable,
                      Year               = "Year",
                      Temp_Annual         = "Annual Temp.",
                      Precip_larva_period = "Larval Precip.",
                      Temp_larva_period   = "Larval Temp."),
      Axis1s = Axis1 * arrow_scale,
      Axis2s = Axis2 * arrow_scale
    )
  
  # Species scores (top 10)
  sppscores(dbrda) <- comm
  species <- as.data.frame(scores(dbrda, display = "sp")) %>%
    setNames(c("Axis1", "Axis2")) %>%
    rownames_to_column("OTU") %>%
    left_join(tax %>% dplyr::select(OTU, Genus), by = "OTU") %>%
    mutate(importance = sqrt(Axis1^2 + Axis2^2)) %>%
    slice_max(importance, n = 10)
  
  # Centroids
  centroids <- sites %>%
    group_by(Year) %>%
    summarise(Axis1 = mean(Axis1), Axis2 = mean(Axis2), .groups = "drop")
  
  # --- Colour palette ---
  all_years <- sort(unique(sites$Year))
  yr_num    <- as.numeric(as.character(all_years))
  cols_pre  <- colorRampPalette(c("#D1C4E9", "#311B92"))(sum(yr_num < 2018))
  cols_post <- colorRampPalette(c("#FFF59D", "#E65100"))(sum(yr_num >= 2018))
  year_pal  <- setNames(c(cols_pre, cols_post), as.character(all_years))
  
  max_imp <- ceiling(max(species$importance) * 2) / 2
  
  # --- Build plot title: "dist_type × group" ---
  plot_title <- paste0(dist_labels[dist_method], " \u00D7 ", dataset_labels[dataset_name])
  
  # --- Theme: publication-ready, 8pt base ---
  theme_pub <- theme_bw(base_size = base_size, base_family = "serif") +
    theme(
      panel.grid       = element_blank(),
      plot.title        = element_text(size = base_size, face = "bold",
                                       hjust = 0.5, margin = margin(b = 4)),
      axis.title        = element_text(size = base_size),
      axis.text         = element_text(size = base_size),
      legend.position   = "right",
      legend.text       = element_text(size = base_size),
      legend.title      = element_text(size = base_size, face = "bold"),
      legend.key.size   = unit(0.3, "cm"),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      plot.margin       = margin(6, 4, 4, 4)
    )
  
  # --- Compute label position (top-left of plot area) ---
  x_range <- range(c(sites$Axis1, arrows$Axis1s, species$Axis1))
  y_range <- range(c(sites$Axis2, arrows$Axis2s, species$Axis2))
  label_x <- x_range[1] - diff(x_range) * 0.02
  label_y <- y_range[2] + diff(y_range) * 0.08
  
  # --- Plot ---
  p <- ggplot(sites, aes(Axis1, Axis2)) +
    # Sample points
    geom_point(aes(colour = Year), alpha = 0.3, size = 1.5) +
    # Centroids
    geom_point(data = centroids, aes(fill = Year),
               size = 2.5, shape = 24) +
    # Year labels
    geom_text_repel(data = centroids, aes(label = Year),
                    size = text_size_label, family = "serif", fontface = "bold",
                    nudge_y = 0.03, box.padding = 0.2,
                    point.padding = 0.2, max.overlaps = 20,
                    seed = 42) +
    # Environmental arrows
    geom_segment(data = arrows,
                 aes(x = 0, y = 0, xend = Axis1s, yend = Axis2s),
                 arrow = arrow(length = unit(0.15, "cm")),
                 colour = "black", linewidth = 0.4) +
    geom_text_repel(data = arrows, aes(Axis1s, Axis2s, label = Label),
                    size = text_size_label, family = "serif", fontface = "bold",
                    box.padding = 0.2, segment.color = "grey50",
                    max.overlaps = 20, seed = 42) +
    # Top taxa
    geom_point(data = species, aes(size = importance),
               colour = "darkred", shape = 15) +
    geom_text_repel(data = species, aes(label = Genus),
                    size = text_size_label, family = "serif", fontface = "italic",
                    colour = "darkred", nudge_y = -0.03,
                    segment.color = "darkred", segment.size = 0.3,
                    max.overlaps = 20, seed = 42) +
    # Figure number label (top-left)
    annotate("text", x = label_x, y = label_y,
             label = fig_label, size = text_size_tag,
             fontface = "bold", family = "serif", hjust = 0, vjust = 1) +
    # Scales
    scale_colour_manual(values = year_pal, guide = "none") +
    scale_fill_manual(values = year_pal, name = "Year",
                      guide = guide_legend(override.aes = list(
                        shape = 21, size = 2, alpha = 1))) +
    scale_size_continuous(range = c(1, 3), name = "Genus\nImportance",
                          limits = c(0, max_imp)) +
    coord_fixed(ratio = 1 / 1.25) +
    labs(
      title = plot_title,
      x     = sprintf("dbRDA1 (%.1f%%)", cap1_pct),
      y     = sprintf("dbRDA2 (%.1f%%)", cap2_pct)
    ) +
    theme_pub
  
  return(p)
}

# ----------------------------------------------------------------------------
# 1. Define the 9 panel combinations (distance × dataset)
#    Order: Bray×Rare, Bray×Abundant, Bray×All,
#           Jaccard×Rare, Jaccard×Abundant, Jaccard×All,
#           WUniFrac×Rare, WUniFrac×Abundant, WUniFrac×All
# ----------------------------------------------------------------------------
panel_combos <- expand.grid(
  dist   = dist_methods,
  ds     = names(datasets),
  stringsAsFactors = FALSE
)
# expand.grid iterates the first argument fastest, so re-order:
# we want dist as outer loop, ds as inner loop
panel_combos <- panel_combos[order(match(panel_combos$dist, dist_methods),
                                   match(panel_combos$ds, names(datasets))), ]
rownames(panel_combos) <- NULL

# Assign figure numbers S5 to S13
panel_combos$fig_num   <- paste0("Figure S", 5:(5 + nrow(panel_combos) - 1))

cat("\n--- Panel assignment ---\n")
print(panel_combos)

# ----------------------------------------------------------------------------
# 2. Pre-load all phyloseq objects (avoid repeated I/O)
# ----------------------------------------------------------------------------
ps_objects <- lapply(datasets, readRDS)

# ----------------------------------------------------------------------------
# 3. Generate all 9 plots
# ----------------------------------------------------------------------------
all_plots <- vector("list", nrow(panel_combos))

for (i in seq_len(nrow(panel_combos))) {
  dm      <- panel_combos$dist[i]
  ds_name <- panel_combos$ds[i]
  fig_lab <- panel_combos$fig_num[i]
  
  cat(sprintf("\n>>> [%d/9] %s: %s × %s\n", i, fig_lab, dist_labels[dm], ds_name))
  
  all_plots[[i]] <- tryCatch(
    run_dbrda_panel(ps_objects[[ds_name]], ds_name, dm, fig_lab),
    error = function(e) {
      cat(sprintf("  !! ERROR: %s\n", e$message))
      ggplot() +
        annotate("text", x = 0.5, y = 0.5,
                 label = sprintf("Error:\n%s\n%s × %s",
                                 fig_lab, dist_labels[dm], ds_name),
                 size = text_size_label, hjust = 0.5) +
        theme_void()
    }
  )
}

# ----------------------------------------------------------------------------
# 4. Pair plots into 5 PDFs (2 per page; last page has 1)
# ----------------------------------------------------------------------------
# Pairing: PDF1 = {1,2}, PDF2 = {3,4}, PDF3 = {5,6}, PDF4 = {7,8}, PDF5 = {9}
pdf_pairs <- list(
  c(1, 2),
  c(3, 4),
  c(5, 6),
  c(7, 8),
  c(9)
)

for (pdf_idx in seq_along(pdf_pairs)) {
  
  pair    <- pdf_pairs[[pdf_idx]]
  n_plots <- length(pair)
  
  # Build filename from figure numbers
  first_fig <- panel_combos$fig_num[pair[1]]
  last_fig  <- panel_combos$fig_num[pair[length(pair)]]
  fname     <- sprintf("dbRDA_%s_%s.pdf",
                       gsub(" ", "", first_fig),
                       gsub(" ", "", last_fig))
  
  cat(sprintf("\n>>> Saving PDF %d: %s\n", pdf_idx, fname))
  
  if (n_plots == 2) {
    # Two plots stacked vertically
    combined <- all_plots[[pair[1]]] / all_plots[[pair[2]]] +
      plot_layout(ncol = 1, nrow = 2, heights = c(1, 1))
  } else {
    # Single plot on top half; leave bottom blank
    combined <- all_plots[[pair[1]]] / plot_spacer() +
      plot_layout(ncol = 1, nrow = 2, heights = c(1, 1))
  }
  
  ggsave(
    filename = file.path(out_dir, fname),
    plot     = combined,
    width    = page_w_in,
    height   = page_h_in,
    dpi      = 300,
    device   = "pdf"
  )
}

cat("\n>>> All 5 PDFs saved to:", out_dir, "\n")
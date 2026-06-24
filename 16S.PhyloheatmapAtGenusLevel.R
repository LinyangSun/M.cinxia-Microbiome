# --- Install and load required packages ---
# Uncomment the following line if you haven't installed ggtreeExtra yet
# devtools::install_github("xiangpin/ggtreeExtra")

# Load libraries
library(phyloseq)
library(dplyr)
library(tidyr)
library(scales)
library(ggplot2)
library(ggtreeExtra)
library(msa)
library(ape)
library(phangorn)
library(ggtree)
library(ggnewscale)

phylum_colors <- c(
  "Pseudomonadota" = "#bd4da3",
  "Actinomycetota" = "#8182da",
  "Bacteroidota"   = "#b58581",
  "Bacillota"      = "#fbf065",
  "Other"          = "black"
)



# Load data
load("./data/gg2_reanno/cinxia_gg2_PlantMicrobesRemoved.RData")
ps_genus <- cinxia

# Filter out OTUs with relative abundance <= 0.001
otu_sums <- taxa_sums(ps_genus)
total_counts <- sum(otu_sums)
relative_abundance <- otu_sums / total_counts
otus_to_keep <- names(relative_abundance[relative_abundance > 0.001])
ps_filtered <- prune_taxa(otus_to_keep, ps_genus)

# Remove taxa with any "unclassified" labels in the taxonomic table
tax_mat <- tax_table(ps_filtered)[, -c(7,8)]
unclassified_flag <- apply(tax_mat, 1, function(x) {
  any(tolower(as.character(x)) == "unclassified")
})
ps_genus <- prune_taxa(!unclassified_flag, ps_filtered)


# --- Prepare taxonomic data for merging with the tree ---
# Extract taxonomic table and adjust the Phylum names:
tax_df <- as.data.frame(as.matrix(tax_table(ps_genus)))
tax_df$Phylum <- ifelse(tax_df$Phylum %in% c("Pseudomonadota", "Actinomycetota", "Bacteroidota", "Bacillota"),
                        tax_df$Phylum,
                        "Other")
# Add row names as a separate column for proper merging
tax_df <- cbind(RowName = rownames(tax_df), tax_df)

# --- Create base tree plot and merge taxonomic data ---


# --- Prepare additional data for fruit layers ---
# Transform counts to relative abundance and melt to long format
ps_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))
df_long <- psmelt(ps_rel)

# Calculate prevalence
df_prevalence <- df_long %>%
  group_by(OTU, Year) %>%
  summarize(prevalence = mean(Abundance > 0), .groups = "drop") %>%
  mutate(Year = factor(Year)) %>% 
  # FIX 1: Ensure the data is a complete grid (every OTU has a row for every Year)
  # This prevents geom_tile from guessing widths incorrectly.
  complete(OTU, Year, fill = list(prevalence = 0))

# Calculate mean relative abundance per OTU
df_abund <- df_long %>%
  group_by(OTU) %>%
  summarize(MeanRelAbundance = mean(Abundance), .groups = "drop")


# --- 2. Create the Tree Plot ---

p <- ggtree(phy_tree(ps_rel), branch.length = 'none', layout = 'circular') %<+% tax_df +
  geom_tippoint(aes(colour = Phylum), size = 2) +
  scale_colour_manual(
    name   = "Phylum",
    values = phylum_colors,
    guide  = guide_legend(direction = "vertical", order = 1)
  ) +
  theme(legend.position = "bottom")

p2 <- p +
  geom_fruit(
    data    = df_prevalence,
    geom    = geom_tile,
    mapping = aes(y = OTU, x = Year, fill = prevalence),
    pwidth  = 0.3,
    offset  = 0.03,
    color   = NA
  ) +
  scale_fill_gradientn(
    colors = c("gray98", "#74ADD1", "#FCAE91"),
    values = scales::rescale(c(0, 0.6, 1)),
    name   = "Prevalence",
    guide  = guide_colourbar(
      direction      = "horizontal",
      title.position = "top",
      order          = 2
    )
  ) +
  new_scale_fill()

print(p2)

# 3) Abundance ring
p3 <- p2 +
  geom_fruit(
    data    = df_abund,
    geom    = geom_bar,
    mapping = aes(
      y    = OTU,
      x    = MeanRelAbundance,
      fill = "Mean Rel.Abundance"
    ),
    orientation = "y",
    stat        = "identity",
    width       = 0.8,
    offset      = 0.03
  ) +
  scale_fill_manual(
    name   = NULL,
    values = c("Mean Rel.Abundance" = "#9e9e9e"),
    guide  = guide_legend(
      direction      = "horizontal",
      title.position = "top",
      order          = 3
    )
  ) +
  theme(
    text         = element_text(family = "serif"),
    legend.text  = element_text(size = 10, family = "serif"),
    legend.title = element_text(size = 12, family = "serif"),
    legend.position = "bottom"
  )

print(p3)


# --- Add genus labels for top 15 abundant OTUs ---

top15 <- df_abund %>%
  arrange(desc(MeanRelAbundance)) %>%
  slice_head(n = 15)

tax_df$RowName <- as.character(tax_df$RowName)

top15_label <- tax_df %>%
  as.data.frame() %>%
  filter(RowName %in% top15$OTU) %>%
  dplyr::select(RowName, Genus) %>%
  dplyr::rename(OTU = RowName, label = Genus)

top15_label <- left_join(top15, top15_label, by = "OTU")

p4 <- p3 +
  geom_tiplab(
    data    = function(d) subset(d, label %in% top15_label$OTU),
    mapping = aes(
      label = ifelse(label %in% top15_label$OTU,
                     top15_label$label[match(label, top15_label$OTU)],
                     NA)
    ),
    offset   = 8.5,
    size     = 3,
    family   = "serif",
    fontface = "italic",
    hjust    = 0
  )

print(p4)

print(p4)
plotting_dir <- "./anal/butterfly_project_anal/fig_plotting/V5"

ggsave(file.path(plotting_dir, "Figure 1.phyloheatmap-of-whole-communities-after-plant-micro-remove.pdf"), 
       plot = p4, width = 10, height = 10, dpi = 300)


head(df_prevalence)
head(df_abund)


tax_info <- as.data.frame(tax_table(ps_genus)) %>%
  tibble::rownames_to_column("OTU")

# 2. Pivot Prevalence to Wide Format
#    This turns 'Year' rows into columns (e.g., Prevalence_1995, Prevalence_1996...)
df_prevalence_wide <- df_prevalence %>%
  pivot_wider(
    names_from = Year, 
    values_from = prevalence, 
    names_prefix = "Prevalence_" # Adds a prefix to column names so they aren't just numbers
  )

# 3. Merge All Data (Abundance + Taxonomy + Prevalence)
#    We start with abundance, join taxonomy, then join the wide prevalence data
stat_df <- df_abund %>%
  left_join(tax_info, by = "OTU") %>%
  left_join(df_prevalence_wide, by = "OTU")

# --- Inspect and Save ---

# View the first few rows
head(stat_df)

write.csv(stat_df, "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/Output_data/phyloheatmap_data.csv", row.names = FALSE)


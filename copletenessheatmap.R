# ============================================================================
# KEGG PATHWAY COMPLETENESS HEATMAP — TWO SUBSET FIGURES (VERTICAL LAYOUT)
# Subset A: Central Metabolism, Cofactor Biosynthesis, Amino Acid Biosynthesis
# Subset B: All remaining categories
# Both: 8pt fonts, row height = 8pt per pathway, auto-sized PDF canvas
# ============================================================================

# ============================================================================
# SECTION 0: SETUP
# ============================================================================

library(tidyverse)
library(vegan)
library(ComplexHeatmap)
library(circlize)

# --- Paths ---
main_dir    <- "anal/butterfly_project_anal/data/metagenomic_data"
kegg_dir    <- "anal/butterfly_project_anal/data/KeggDecoderPathwayCompletness"
output_dir  <- "anal/butterfly_project_anal/fig_plotting/V5"

output_file_A <- file.path(output_dir, "heatmap_SUBSET_A_vertical.pdf")
output_file_B <- file.path(output_dir, "heatmap_SUBSET_B_vertical.pdf")

# --- Parameters ---
TPM_THRESHOLD  <- 300
MIN_PREVALENCE <- 0.05
FONT_SIZE      <- 8
ROW_HEIGHT_PT  <- 10   # slightly larger than 8pt font to avoid overlap

# ============================================================================
# SECTION 1: LOAD TAXONOMY & QUALITY DATA
# ============================================================================

checkm2_df <- read_tsv(file.path(main_dir, "quality_report.tsv"), show_col_types = FALSE)
gtdb_df    <- read_tsv(file.path(main_dir, "gtdbtk.bac120.summary.tsv"), show_col_types = FALSE)

annot_df <- checkm2_df %>%
  left_join(
    dplyr::select(gtdb_df, user_genome, classification),
    by = c(Name = "user_genome")
  ) %>%
  filter(!is.na(classification), classification != "Unclassified") %>%
  separate(classification,
           into = c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
           sep = ";", fill = "right") %>%
  mutate(
    Phylum  = str_remove(Phylum, "^p__")  %>% str_trim(),
    Family  = str_remove(Family, "^f__")  %>% str_trim(),
    Genus   = str_remove(Genus, "^g__")   %>% str_trim(),
    Species = str_remove(Species, "^s__") %>% str_trim(),
    Species = if_else(Species == "", "Uclas.", Species),
    label   = paste0(Name, "(", if_else(
      Species == "Uclas.", paste0(Genus, "_Uclas."), Species
    ), ")")
  ) %>%
  dplyr::select(Name, Family, Phylum, Completeness, Contamination, label)

# ============================================================================
# SECTION 2: LOAD & PROCESS KEGG DECODER OUTPUT
# ============================================================================

kegg_raw <- read_tsv(file.path(kegg_dir, "output_table.tsv"), show_col_types = FALSE)
bin_col <- colnames(kegg_raw)[1]

# ============================================================================
# SECTION 3: DEFINE PATHWAY CATEGORIES
# ============================================================================

pathway_categories <- list(
  "Central Metabolism" = c(
    "glycolysis", "gluconeogenesis", "TCA Cycle",
    "Entner-Doudoroff Pathway", "Glyoxylate shunt", "Anaplerotic genes"
  ),
  "Respiration" = c(
    "NADH-quinone oxidoreductase", "Na-NADH-ubiquinone oxidoreductase",
    "F-type ATPase", "Cytochrome c oxidase", "Ubiquinol-cytochrome c reductase",
    "Cytochrome o ubiquinol oxidase", "Cytochrome c oxidase, cbb3-type",
    "Cytochrome bd complex"
  ),
  "Carbohydrate Degradation" = c(
    "diacetylchitobiose deacetylase", "D-galacturonate epimerase",
    "oligogalacturonide lyase", "chitinase", "beta-N-acetylhexosaminidase",
    "D-galacturonate isomerase", "alpha-amylase", "beta-glucosidase",
    "starch/glycogen degradation"
  ),
  "Nitrogen Cycling" = c(
    "nitrite oxidation", "dissim nitrate reduction", "DNRA"
  ),
  "Sulfur Cycling" = c(
    "sulfide oxidation", "sulfur assimilation", "DMSO reductase"
  ),
  "Cofactor Biosynthesis" = c(
    "thiamin biosynthesis", "riboflavin biosynthesis", "cobalamin biosynthesis"
  ),
  "Transporters" = c(
    "transporter: vitamin B12", "transporter: thiamin", "transporter: urea",
    "transporter: phosphonate", "transporter: phosphate",
    "Cobalt transporter CorA", "Copper transporter CopA",
    "Ferrous iron transporter FeoB", "Ferric iron ABC-type substrate-binding AfuA",
    "Fe-Mn transporter MntH"
  ),
  "Motility" = c("Flagellum", "Chemotaxis"),
  "Photosynthesis" = c("Retinal biosynthesis"),
  "Fermentation" = c(
    "Mixed acid: Formate", "Mixed acid: Acetate",
    "Mixed acid: Ethanol, Acetate to Acetylaldehyde",
    "Mixed acid: Ethanol, Acetyl-CoA to Acetylaldehyde (reversible)",
    "Mixed acid: PEP to Succinate via OAA, malate & fumarate"
  ),
  "Biofilm/Competence" = c(
    "Biofilm PGA Synthesis protein",
    "Colanic acid and Biofilm transcriptional regulator",
    "Biofilm regulator BssS", "Curli fimbriae biosynthesis"
  ),
  "Secretion Systems" = c(
    "Type III Secretion", "Type II Secretion", "Type VI Secretion",
    "Sec-SRP", "Twin Arginine Targeting"
  ),
  "Amino Acid Biosynthesis" = c(
    "histidine", "arginine", "lysine", "serine", "threonine",
    "asparagine", "glutamine", "cysteine", "glycine", "proline",
    "alanine", "valine", "methionine", "phenylalanine",
    "isoleucine", "leucine", "tryptophan", "tyrosine",
    "aspartate", "glutamate"
  ),
  "Storage/Other" = c(
    "starch/glycogen synthesis", "bidirectional polyphosphate",
    "C-P lyase cleavage PhnJ", "CP-lyase complex", "CP-lyase operon",
    "Arsenic reduction"
  )
)

pathway_to_category <- tibble(
  pathway  = unlist(pathway_categories),
  category = rep(names(pathway_categories), lengths(pathway_categories))
)

# ============================================================================
# SECTION 4: CLEAN KEGG DATA
# ============================================================================

label_map <- setNames(annot_df$label, annot_df$Name)
kegg_raw[[bin_col]] <- label_map[kegg_raw[[bin_col]]]
kegg_raw <- kegg_raw %>% filter(!is.na(.data[[bin_col]]))
kegg_raw <- kegg_raw %>% dplyr::select(-any_of(c("Completeness", "Mean_Rel_Abund")))

pathways_in_data <- intersect(colnames(kegg_raw)[-1], pathway_to_category$pathway)
kegg_clean <- kegg_raw %>% dplyr::select(all_of(c(bin_col, pathways_in_data)))

kegg_mat <- kegg_clean %>%
  column_to_rownames(bin_col) %>%
  as.matrix()

kegg_mat[kegg_mat < 0.5] <- 0

pathway_counts <- colSums(kegg_mat > 0)
kegg_mat <- kegg_mat[, pathway_counts >= 4]

pathway_annot <- pathway_to_category %>%
  filter(pathway %in% colnames(kegg_mat)) %>%
  arrange(match(pathway, colnames(kegg_mat)))

# ============================================================================
# SECTION 5: CALCULATE MEAN RELATIVE ABUNDANCE PER BIN
# ============================================================================

raw_cov <- read_tsv(file.path(main_dir, "all_samples_coverage_bin.tsv"), show_col_types = FALSE)

coverage_long <- raw_cov %>%
  filter(Genome != "unmapped") %>%
  dplyr::select(Genome, ends_with("TPM")) %>%
  rename_with(~ gsub(" TPM$", "", .), ends_with("TPM")) %>%
  pivot_longer(-Genome, names_to = "Sample", values_to = "TPM") %>%
  mutate(TPM = ifelse(TPM < TPM_THRESHOLD, 0, TPM))

bin_rel_abund <- coverage_long %>%
  group_by(Sample) %>%
  mutate(Rel_Abund = TPM / sum(TPM)) %>%
  ungroup() %>%
  group_by(Genome) %>%
  summarise(Mean_Rel_Abund = mean(Rel_Abund, na.rm = TRUE) * 100, .groups = "drop") %>%
  mutate(label = label_map[Genome]) %>%
  filter(!is.na(label))

# ============================================================================
# SECTION 6: TRANSPOSE FULL MATRIX
# ============================================================================

kegg_mat <- t(kegg_mat)

# Full pathway annotation (aligned to transposed matrix rows)
row_pathway_annot_full <- pathway_to_category %>%
  filter(pathway %in% rownames(kegg_mat)) %>%
  arrange(match(pathway, rownames(kegg_mat)))

# ============================================================================
# SECTION 7: DEFINE SUBSET CATEGORIES
# ============================================================================

categories_A <- c("Central Metabolism", "Cofactor Biosynthesis", "Amino Acid Biosynthesis")
categories_B <- setdiff(unique(row_pathway_annot_full$category), categories_A)

# ============================================================================
# SECTION 8: HELPER FUNCTION — build & save one subset heatmap
# ============================================================================

make_subset_heatmap <- function(kegg_mat_full, categories, category_order,
                                annot_df, bin_rel_abund, label_map,
                                col_fun, output_path) {
  
  # --- Subset rows (pathways) ---
  sub_annot <- row_pathway_annot_full %>%
    filter(category %in% categories) %>%
    mutate(category = factor(category, levels = category_order))
  
  sub_pathways <- sub_annot$pathway
  mat_sub <- kegg_mat_full[sub_pathways, , drop = FALSE]
  
  n_pathways   <- nrow(mat_sub)
  n_categories <- length(unique(sub_annot$category))
  
  cat("  Subset:", n_pathways, "pathways,", ncol(mat_sub), "bins,",
      n_categories, "categories\n")
  
  # --- Align column data ---
  col_data <- annot_df %>%
    filter(label %in% colnames(mat_sub)) %>%
    arrange(match(label, colnames(mat_sub)))
  
  abund_data <- bin_rel_abund %>%
    filter(label %in% colnames(mat_sub)) %>%
    arrange(match(label, colnames(mat_sub)))
  
  stopifnot(all(col_data$label   == colnames(mat_sub)))
  stopifnot(all(abund_data$label == colnames(mat_sub)))
  
  # --- Row annotation (LEFT): category color bar ---
  sub_cats <- levels(sub_annot$category)
  cat_colors <- setNames(rep("#756BB1", length(sub_cats)), sub_cats)
  
  row_ha <- rowAnnotation(
    Category = sub_annot$category,
    col = list(Category = cat_colors),
    annotation_name_side = "top",
    show_legend = FALSE
  )
  
  # --- Column split by Family ---
  family_map <- setNames(col_data$Family, col_data$label)
  col_family  <- family_map[colnames(mat_sub)]
  keep_families <- c("Enterobacteriaceae", "Pseudomonadaceae")
  col_family <- ifelse(col_family %in% keep_families, col_family, "Others")
  col_family <- factor(col_family, levels = c("Pseudomonadaceae", "Enterobacteriaceae", "Others"))
  
  # --- Column annotation (BOTTOM) ---
  col_ha_bottom <- HeatmapAnnotation(
    "Mean Rel. Abund. (%)" = anno_barplot(
      abund_data$Mean_Rel_Abund,
      gp = gpar(fill = "#4DBBD5B2"),
      border = FALSE,
      height = unit(2, "cm")
    ),
    "Bin Completeness" = anno_points(
      col_data$Completeness,
      pch = 16,
      size = unit(1.5, "mm")
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = FONT_SIZE, fontface = "bold"),
    which = "column"
  )
  
  # --- Heatmap body height: ROW_HEIGHT_PT per pathway + gaps ---
  body_height <- unit(n_pathways * ROW_HEIGHT_PT, "pt") +
    unit((n_categories - 1) * 2, "mm")
  
  # --- Build heatmap ---
  ht <- Heatmap(
    mat_sub,
    name = "Pathway\nCompleteness",
    col  = col_fun,
    
    # Row (pathways)
    left_annotation  = row_ha,
    row_split        = sub_annot$category,
    row_title_rot    = 0,
    row_title_gp     = gpar(fontsize = FONT_SIZE, fontface = "bold"),
    row_gap          = unit(2, "mm"),
    row_names_side   = "left",
    row_names_gp     = gpar(fontsize = FONT_SIZE),
    cluster_rows     = FALSE,
    show_row_dend    = FALSE,
    
    # Column (bins)
    bottom_annotation = col_ha_bottom,
    column_split      = col_family,
    column_title_rot  = 0,
    column_title_gp   = gpar(fontsize = FONT_SIZE, fontface = "bold"),
    column_gap        = unit(2, "mm"),
    column_names_rot  = 90,
    column_names_gp   = gpar(fontsize = FONT_SIZE),
    column_names_side = "bottom",
    cluster_columns   = FALSE,
    
    # Layout: height matched to font, width auto
    border = TRUE,
    height = body_height,
    
    # Legend
    heatmap_legend_param = list(
      title     = "Completeness",
      title_gp  = gpar(fontsize = FONT_SIZE, fontface = "bold"),
      labels_gp = gpar(fontsize = FONT_SIZE),
      direction = "vertical"
    )
  )
  
  # --- Auto-size PDF canvas ---
  # Estimate total height: body + col names (~4cm rotated) + bottom annot (~3cm)
  #                        + col title (~0.5cm) + padding (~0.5cm)
  body_h_cm <- convertUnit(body_height, "cm", valueOnly = TRUE)
  pdf_h_cm  <- body_h_cm + 4 + 3 + 0.5 + 0.5
  # Estimate total width: row names (~6cm) + row annot (~0.5cm) + row titles (~3cm)
  #                       + heatmap body (~ncol*0.25cm) + legend (~2cm) + padding
  pdf_w_cm  <- 6 + 0.5 + 3 + ncol(mat_sub) * 0.45 + 2 + 0.5
  
  pdf(output_path,
      width  = pdf_w_cm / 2.54,
      height = pdf_h_cm / 2.54)
  draw(ht,
       heatmap_legend_side = "right",
       padding = unit(c(2, 2, 2, 2), "mm"))
  dev.off()
  
  cat("  Saved:", output_path,
      "(", round(pdf_w_cm, 1), "x", round(pdf_h_cm, 1), "cm )\n")
}

# ============================================================================
# SECTION 9: COLOR FUNCTION & GENERATE BOTH SUBSETS
# ============================================================================

col_fun <- colorRamp2(c(0, 0.5, 1), c("white", "#FCAE91", "#CB181D"))

cat("=== Generating Subset A ===\n")
make_subset_heatmap(
  kegg_mat_full  = kegg_mat,
  categories     = categories_A,
  category_order = categories_A,
  annot_df       = annot_df,
  bin_rel_abund  = bin_rel_abund,
  label_map      = label_map,
  col_fun        = col_fun,
  output_path    = output_file_A
)

cat("=== Generating Subset B ===\n")
make_subset_heatmap(
  kegg_mat_full  = kegg_mat,
  categories     = categories_B,
  category_order = categories_B,
  annot_df       = annot_df,
  bin_rel_abund  = bin_rel_abund,
  label_map      = label_map,
  col_fun        = col_fun,
  output_path    = output_file_B
)

cat("=== Done! Both subset heatmaps saved. ===\n")

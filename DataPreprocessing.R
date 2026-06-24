library(qiime2R)
library(dplyr)
library(tibble)  
library(phyloseq)
library(readr)
library(DESeq2)
# import data

setwd("C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/data")
tax=read_qza("./gg2_reanno/OriginalDataWithStandardRef/final-taxonomy.qza")$data
tree=read_qza("./gg2_reanno/OriginalDataWithStandardRef/final_tree.qza")$data
table=read_qza("./gg2_reanno/OriginalDataWithStandardRef/final_otu.qza")$data
pop=read.csv("C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/data/env/Cinxia_abund_2000-2023.csv")
meta1=read_table("./gg2_reanno/OriginalDataWithStandardRef/MetadataWithoutControl.txt",  col_names = TRUE)
#first, read and clean data from sourcetracker2
################################################################################



#make phyloseq object
################################################################################
taxonomy_data <- tax %>%
  dplyr::select(-Confidence) %>%
  separate(Taxon, 
           into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
           sep = ";", 
           fill = "right") %>%
  mutate(across(where(is.character), 
                ~ na_if(trimws(sub("^\\s*[a-z]__", "", .x)), ""))) %>%  # regex matches leading spaces
  mutate(across(everything(), ~ replace_na(.x, "Unclassified"))) %>%
  column_to_rownames("Feature.ID")

clean_taxonomy_with_suffix <- function(taxonomy_df) {
  
  # Helper function to clean individual genus names
  clean_single_genus <- function(genus_name) {
    if (is.na(genus_name) || genus_name == "") {
      return(genus_name)
    }
    
    # Pattern 1: Remove [A-Z]+[0-9]+ at the end (e.g., GenusAB123 -> Genus)
    if (grepl("^[A-Z]{1}[a-z]+[A-Z]+[0-9]+$", genus_name)) {
      genus_name <- sub("[A-Z]+[0-9]+$", "", genus_name)
    }
    
    # Pattern 2: Remove [0-9]+ at the end (e.g., Genus123 -> Genus)
    if (grepl("^[A-Z]{1}[a-z]+[0-9]+$", genus_name)) {
      genus_name <- sub("[0-9]+$", "", genus_name)
    }
    
    # Pattern 3: Remove [A-Z]+ at the end (e.g., GenusABC -> Genus)
    if (grepl("^[A-Z]{1}[a-z]+[A-Z]+$", genus_name)) {
      genus_name <- sub("[A-Z]+$", "", genus_name)
    }
    
    return(genus_name)
  }
  
  # Make a copy to avoid modifying original data frame
  cleaned_tax <- taxonomy_df
  
  # ===== Step 1: Clean Kingdom to Family - remove suffix after underscore =====
  taxonomic_ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family")
  existing_ranks <- intersect(taxonomic_ranks, colnames(cleaned_tax))
  
  for (rank in existing_ranks) {
    cleaned_tax[[rank]] <- sub("_.*$", "", cleaned_tax[[rank]])
  }
  
  # ===== Step 2: Remove all underscores from Family names =====
  if ("Family" %in% colnames(cleaned_tax)) {
    cleaned_tax$Family <- gsub("_", "", cleaned_tax$Family)
  }
  
  # ===== Step 3: Remove trailing _numbers from Genus =====
  # This preserves patterns like _A, _AB, _ANB but removes _390118
  # Example: Ornithinimicrobium_A_390118 -> Ornithinimicrobium_A
  if ("Genus" %in% colnames(cleaned_tax)) {
    cleaned_tax$Genus <- sub("_[0-9]+$", "", cleaned_tax$Genus)
  }
  
  # ===== Step 4: Remove unwanted columns =====
  columns_to_remove <- c("Feature.ID", "Species")
  existing_cols_to_remove <- intersect(columns_to_remove, colnames(cleaned_tax))
  
  if (length(existing_cols_to_remove) > 0) {
    cleaned_tax <- cleaned_tax[, !colnames(cleaned_tax) %in% existing_cols_to_remove, drop = FALSE]
  }
  
  # ===== Step 5: Clean genus names by family =====
  if ("Genus" %in% colnames(cleaned_tax) && "Family" %in% colnames(cleaned_tax)) {
    
    # Get unique families (excluding NA)
    families <- unique(cleaned_tax$Family)
    families <- families[!is.na(families)]
    
    # Process each family
    for (current_family in families) {
      # Get row indices belonging to this family
      family_row_indices <- which(cleaned_tax$Family == current_family)
      
      # Clean genus names for each row in this family
      for (row_idx in family_row_indices) {
        original_genus <- cleaned_tax$Genus[row_idx]
        cleaned_genus <- clean_single_genus(original_genus)
        cleaned_tax$Genus[row_idx] <- cleaned_genus
        
        # Print changes for tracking
        if (!is.na(original_genus) && original_genus != cleaned_genus) {
          cat(sprintf("Family: %s | %s -> %s\n",
                      current_family, original_genus, cleaned_genus))
        }
      }
    }
  }
  
  return(cleaned_tax)
}




################################################################################
clean_taxonomy_table_without_suffix <- function(taxonomy_df) {
  
  # ==========================================================================
  # HELPER FUNCTIONS
  # ==========================================================================
  
  clean_single_genus <- function(genus_name) {
    if (is.na(genus_name) || genus_name == "") {
      return(genus_name)
    }
    
    # Pattern 1: Remove [A-Z]+[0-9]+ at the end (e.g., GenusAB123 -> Genus)
    if (grepl("^[A-Z]{1}[a-z]+[A-Z]+[0-9]+$", genus_name)) {
      genus_name <- sub("[A-Z]+[0-9]+$", "", genus_name)
    }
    
    # Pattern 2: Remove [0-9]+ at the end (e.g., Genus123 -> Genus)
    if (grepl("^[A-Z]{1}[a-z]+[0-9]+$", genus_name)) {
      genus_name <- sub("[0-9]+$", "", genus_name)
    }
    
    # Pattern 3: Remove [A-Z]+ at the end (e.g., GenusABC -> Genus)
    if (grepl("^[A-Z]{1}[a-z]+[A-Z]+$", genus_name)) {
      genus_name <- sub("[A-Z]+$", "", genus_name)
    }
    
    return(genus_name)
  }
  
  clean_higher_ranks <- function(df) {
    # Clean Kingdom to Family - remove suffix after underscore
    taxonomic_ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family")
    existing_ranks <- intersect(taxonomic_ranks, colnames(df))
    
    for (rank in existing_ranks) {
      df[[rank]] <- sub("_.*$", "", df[[rank]])
    }
    
    return(df)
  }
  
  clean_family_and_genus_suffixes <- function(df) {
    # Remove underscores from Family
    if ("Family" %in% colnames(df)) {
      df$Family <- gsub("_", "", df$Family)
    }
    
    # Remove trailing underscore + numbers from Genus (e.g., _390118)
    # This preserves patterns like _A, _AB, _ANB
    if ("Genus" %in% colnames(df)) {
      df$Genus <- sub("_[0-9]+$", "", df$Genus)
    }
    
    return(df)
  }
  
  remove_unwanted_columns <- function(df) {
    columns_to_remove <- c("Feature.ID", "Species")
    existing_cols_to_remove <- intersect(columns_to_remove, colnames(df))
    
    if (length(existing_cols_to_remove) > 0) {
      df <- df[, !colnames(df) %in% existing_cols_to_remove, drop = FALSE]
    }
    
    return(df)
  }
  
  clean_genus_names_by_family <- function(df) {
    if (!("Genus" %in% colnames(df) && "Family" %in% colnames(df))) {
      return(df)
    }
    
    # Get unique families (excluding NA)
    families <- unique(df$Family)
    families <- families[!is.na(families)]
    
    # Process each family
    for (current_family in families) {
      family_row_indices <- which(df$Family == current_family)
      
      # Clean genus names for each row in this family
      for (row_idx in family_row_indices) {
        original_genus <- df$Genus[row_idx]
        cleaned_genus <- clean_single_genus(original_genus)
        df$Genus[row_idx] <- cleaned_genus
        
        # Print changes for tracking
        if (!is.na(original_genus) && original_genus != cleaned_genus) {
          cat(sprintf("Family: %s | %s -> %s\n",
                      current_family, original_genus, cleaned_genus))
        }
      }
    }
    
    return(df)
  }
  
  # ==========================================================================
  # MAIN PROCESSING PIPELINE
  # ==========================================================================
  
  # Make a copy to avoid modifying original data frame
  cleaned_tax <- taxonomy_df
  
  # Step 1: Clean higher taxonomic ranks
  cleaned_tax <- clean_higher_ranks(cleaned_tax)
  
  # Step 2: Clean Family and Genus suffixes
  cleaned_tax <- clean_family_and_genus_suffixes(cleaned_tax)
  
  # Step 3: Remove unwanted columns
  cleaned_tax <- remove_unwanted_columns(cleaned_tax)
  
  # Step 4: Clean genus names by family
  cleaned_tax <- clean_genus_names_by_family(cleaned_tax)
  
  return(cleaned_tax)
}



taxonomy_df <- clean_taxonomy_table_without_suffix(taxonomy_data)

#


# find which 
TAX      <- tax_table(as.matrix(taxonomy_df))
OTU      <- otu_table(table, taxa_are_rows = TRUE)
tree      <- phy_tree(tree)
colnames(meta1)[1]="SampleID"
meta1=meta1 %>% column_to_rownames("SampleID")
META     <- sample_data(meta1)
table(meta1$Env)
PHY=phyloseq(OTU, TAX, tree, META)
PHY_source <- subset_samples(PHY, SourceSink == "Source")
PHY_ori <- subset_samples(PHY, SourceSink == "Sink")

# DESeq2 analysis find plant enrich microbes
################################################################################
ps_source_clean <- PHY_source %>%
  prune_taxa(taxa_sums(.) > 0, .) %>%
  tax_glom(taxrank = "Genus") %>%
  prune_samples(sample_sums(.) > 0, .)

dds <- phyloseq_to_deseq2(ps_source_clean, ~ Env)

# THIS IS THE KEY LINE - add sfType="poscounts"
dds <- DESeq(dds, test="Wald", fitType="parametric", sfType="poscounts")
dds <- estimateSizeFactors(dds, type="poscounts")
resultsNames(dds)
res_df <- results(dds) %>% as.data.frame() %>%
  rownames_to_column(var = "OTU") %>%
  merge(taxonomy_df %>% rownames_to_column(var = "OTU"), by = "OTU", all.x = TRUE) %>%
  mutate(significance = case_when(
    padj < 0.001 ~ "padj < 0.001",
    padj < 0.01 ~ "padj < 0.01",
    padj < 0.05 ~ "padj < 0.05",
    TRUE ~ "Not significant"
  ))%>%
  filter(baseMean > 10)

Figs3=ggplot(res_df, aes(x = Genus, y = log2FoldChange))  +
  geom_jitter(aes(color = significance), width = 0.2, size = 2, alpha = 0.7) +
  geom_hline(yintercept = 3, linetype = "dashed", color = "red") +
  scale_color_manual(values = c("padj < 0.001" = "darkred",
                                "padj < 0.01" = "red",
                                "padj < 0.05" = "orange",
                                "Not significant" = "grey60")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
  labs(title = "Log2 Fold Change by Genus(larva-specific microbes)",
       x = "Genus",
       y = "Log2 Fold Change (Plant vs Larva)",
       color = "Significance")


#Plant enriched genus 
PlantEnrichedGENUS<- res_df %>%
  filter(log2FoldChange > 3 ) %>%
  arrange(desc(log2FoldChange))

unique(PlantEnrichedGENUS$Genus)

res_df <- res_df %>%
  mutate(identified_as_plant_micro = ifelse(OTU %in% PlantEnrichedGENUS$OTU, "Yes", "No"))

write.csv(res_df, "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/Output_data/deseq2_plant_microbe.csv", row.names = FALSE)
################################################################################





# remove them from 30years phyloseq, and clean phyloseq
################################################################################

ps_plant_removed <- PHY_ori %>%
                   subset_taxa(!Genus %in% PlantEnrichedGENUS$Genus) %>%
                   subset_taxa(!Family %in% c("Chloroplast", "Mitochondria") &
                               !Order %in% c("Chloroplast", "Mitochondria")) %>%
                   prune_taxa(taxa_sums(.) > 0, .) %>%
                   prune_samples(sample_sums(.) > 0, .)
################################################################################




# update 
################################################################################
metadata <- data.frame(sample_data(ps_plant_removed))
metadata=rownames_to_column(metadata,var = "OriginalSampleName")
sample_names <- rownames(metadata)
df <- data.frame(OriginalSampleName = metadata$OriginalSampleName,rename_sample_name = sub("^P", "Sample-P", metadata$OriginalSampleName),stringsAsFactors = FALSE)
split_list <- str_split(df$rename_sample_name, pattern = "-")
max_len <- max(sapply(split_list, length))
split_matrix <- t(sapply(split_list, function(x) {
  c(x, rep(NA, max_len - length(x)))
}))
metadata1 <- data.frame(OriginalSampleName = df$OriginalSampleName,split_matrix,stringsAsFactors = FALSE)
colnames(metadata1)[3]="Plate"
colnames(metadata1)[2]="Con-sam"
colnames(metadata1)[4] <- "Year"
metadata2=merge(metadata,metadata1,by="OriginalSampleName")
head(metadata2)
metadata2$Year <- as.numeric(as.character(metadata2$Year))

# Transform to full year
metadata2$Year <- ifelse(metadata2$Year < 50, 
                         2000 + metadata2$Year,
                         ifelse(metadata2$Year < 100, 
                                1900 + metadata2$Year, 
                                metadata2$Year))



climate <- read.csv("anal/butterfly_project_anal/data/env/Jomala.csv",
                    header = TRUE, 
                    check.names = FALSE)
head(climate)
climate_daily <- read.csv("anal/butterfly_project_anal/data/env/Jomala_daily.csv",
                          header = TRUE, 
                          check.names = FALSE)


climate_daily <- climate_daily %>%
  dplyr::rename(
    Max_Temp = `Maximum temperature [°C]`,
    Min_Temp = `Minimum temperature [°C]`
  )
head(climate_daily)
df_dtr <- climate_daily %>%
  group_by(Year) %>%
  summarise(
    DTR_Annual = mean(Max_Temp - Min_Temp, na.rm = TRUE),
    DTR_larva_period = mean((Max_Temp - Min_Temp)[Month %in% 6:8], na.rm = TRUE)
  ) %>%
  ungroup()

colnames(climate) <- c("Station", "Year", "Month", "Day", "LocalTime", "Temp", "Precip")
climate$Temp   <- as.numeric(climate$Temp)
climate$Precip <- as.numeric(climate$Precip)
climate$Month  <- as.integer(climate$Month)
climate$Year   <- as.integer(climate$Year)

df_month <- climate %>%
  group_by(Year) %>%
  summarise(
    Temp_Annual = mean(Temp, na.rm = TRUE),
    Precip_Annual = mean(Precip, na.rm = TRUE),
    Precip_larva_period = mean(Precip[Month %in% 6:8], na.rm = TRUE),
    Temp_larva_period = mean(Temp[Month %in% 6:8], na.rm = TRUE)
  ) %>%
  ungroup()

df_summary <- df_month %>%
  left_join(df_dtr, by = "Year")
climate_df1 <- df_summary[df_summary$Year %in% unique(metadata2$Year), ]
climate_df <- climate_df1 %>%
  left_join(pop, by = c("Year" = "year"))%>%dplyr::select(-measure)

final_metadata <- metadata2 %>%
  left_join(climate_df, by = "Year")
head(climate_df)



rownames(final_metadata) <- final_metadata$OriginalSampleName  
sample_data(ps_plant_removed) <- final_metadata
#####################################################
library(phyloseq)
library(ggplot2)
library(dplyr)

# Calculate sequencing depth per sample
depth_df <- data.frame(
  Sample = sample_names(ps_plant_removed),
  Depth = sample_sums(ps_plant_removed)
)

# Add metadata if you want to color by groups
if (!is.null(sample_data(ps_plant_removed))) {
  depth_df <- depth_df %>%
    bind_cols(as(sample_data(ps_plant_removed), "data.frame"))
}

# Basic histogram
p1 <- ggplot(depth_df, aes(x = Depth)) +
  geom_histogram(bins = 100, fill = "steelblue", color = "black", alpha = 0.7) +
  theme_bw() +
  labs(title = "Sequencing Depth Distribution",
       x = "Read Count per Sample",
       y = "Number of Samples") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  scale_x_continuous(breaks = seq(0, max(depth_df$Depth), by = 1000))

p1
plotting_dir <- "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/fig_plotting/v3"

ggsave(file.path(plotting_dir, "Figure S2.sequencing depth.pdf"), 
       plot = p1, width = 10, height = 10)

cinxia <- ps_plant_removed %>%
  # 1. Aggregate to genus level
  tax_glom(taxrank = "Genus") %>%
  prune_taxa(taxa_sums(.) > 0, .) %>%
  # 2. Filter low abundance taxa (>10 total reads)
  prune_taxa(taxa_sums(.) > 10, .) %>%
  # 3. Rarefy to even depth
  rarefy_even_depth(sample.size = 1000, rngseed = 123123, verbose = TRUE)

# 4. Remove samples with low richness (<20 genera)
binary_otu <- otu_table(cinxia)
binary_otu@.Data <- ifelse(binary_otu > 0, 1, 0)
richness <- colSums(binary_otu)
samples_to_keep <- names(richness[richness >= 20])

cinxia <- prune_samples(samples_to_keep, cinxia)


save(cinxia, file = "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/data/gg2_reanno/cinxia_gg2_PlantMicrobesRemoved.RData")
################################################################################
# statistic after cleaning
# Calculate ASV count per sample
asv_df <- data.frame(
  Sample = sample_names(cinxia),
  ASV_count = apply(otu_table(cinxia), 2, function(x) sum(x > 0))
)

# Calculate mean
mean_asv <- mean(asv_df$ASV_count)

# Plot
p_asv <- ggplot(asv_df, aes(x = Sample, y = ASV_count)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  geom_hline(yintercept = mean_asv, linetype = "dashed", color = "red", size = 1) +
  theme_bw() +
  labs(title = "genera Number per Sample",
       x = NULL,
       y = "Number of ASVs") +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

print(p_asv)

# Statistics
summary(asv_df$ASV_count)
sd(asv_df$ASV_count)

plotting_dir <- "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/fig_plotting/v3"

ggsave(file.path(plotting_dir, "Figure S4.ASV_count.pdf"), 
       plot = p_asv, width = 10, height = 10)

# make a ps object, only include plant enriched microbes
################################################################################
ps_ori <- PHY_ori %>%
  subset_taxa(!Family %in% c("Chloroplast", "Mitochondria") &
                !Order %in% c("Chloroplast", "Mitochondria")) %>%
  prune_taxa(taxa_sums(.) > 0, .) %>%
  prune_samples(sample_sums(.) > 0, .)

sample_data(ps_ori) <- final_metadata

ps_ori <- ps_ori %>%
  # 1. Aggregate to genus level
  tax_glom(taxrank = "Genus") %>%
  prune_taxa(taxa_sums(.) > 0, .) %>%
  # 2. Filter low abundance taxa (>10 total reads)
  prune_taxa(taxa_sums(.) > 10, .) %>%
  # 3. Rarefy to even depth
  rarefy_even_depth(sample.size = 1000, rngseed = 123123, verbose = TRUE)

# 4. Remove samples with low richness (<20 genera)
binary_otu <- otu_table(ps_ori)
binary_otu@.Data <- ifelse(binary_otu > 0, 1, 0)
richness <- colSums(binary_otu)
samples_to_keep <- names(richness[richness >= 20])

ps_ori <- prune_samples(samples_to_keep, ps_ori)

################################################################################
ps_source <- PHY_source %>%
  subset_taxa(!Family %in% c("Chloroplast", "Mitochondria") &
                !Order %in% c("Chloroplast", "Mitochondria")) %>%
  prune_taxa(taxa_sums(.) > 0, .) %>%
  prune_samples(sample_sums(.) > 0, .)

binary_otu <- otu_table(ps_source)
binary_otu@.Data <- ifelse(binary_otu > 0, 1, 0)
richness <- colSums(binary_otu)
samples_to_keep <- names(richness[richness >= 20])
ps_source <- prune_samples(samples_to_keep, ps_source)
# Rename "Env" column to "traits"
colnames(sample_data(ps_source))[colnames(sample_data(ps_source)) == "Env"] <- "traits"
save(ps_source, file = "C:/Users/linyangs/Project-helsinki/project_30years-butterfly/anal/butterfly_project_anal/data/gg2_reanno/PlantLarva.RData")

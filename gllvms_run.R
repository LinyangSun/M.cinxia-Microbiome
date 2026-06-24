# run gllvms

library(dplyr)
library(compositions)
library(gllvm)
setwd("/scratch/project_2009135/linyang/butterfly_analysis/gllvm_1")

load("cinxia_gg2.RData")
work_dir <- "/scratch/project_2009135/linyang/butterfly_analysis/gllvm_1"


run_fit_results <- function(cinxia,level, top_n = 50) {
  
  ps_agg <- tax_glom(cinxia, taxrank = level)
  tax_mat <- tax_table(ps_agg)
  tax_mat <- tax_mat[, !apply(is.na(tax_mat), 2, any), drop = FALSE]
  
  unclassified_flag <- apply(tax_mat, 1, function(x) {
    any(tolower(as.character(x)) == "unclassified")
  })
  
  ps_clean <- prune_taxa(!unclassified_flag, ps_agg)
  topN_taxa <- names(sort(taxa_sums(ps_clean), decreasing = TRUE))[1:top_n]
  
  # Keep the phyloseq object corresponding to the top top_n taxa
  ps_topN <- prune_taxa(topN_taxa, ps_clean)
  ps_final <- prune_taxa(taxa_sums(ps_topN) > 0, ps_topN)
  otu <- as.data.frame(as.matrix(t(otu_table(ps_final))))
  
  
  env <- as.data.frame(as.matrix(sample_data(ps_clean)))[, c(6,13)]
  env <- lapply(env, as.numeric)
  
  # ---------------------------
  # 0-1 normalize numeric environmental variables
  # ---------------------------
  env_norm <- as.data.frame(env) %>% 
    mutate_if(is.numeric, function(x) {
      # Prevent division by 0: if max equals min, return all 0s
      if(max(x, na.rm = TRUE) == min(x, na.rm = TRUE)) {
        rep(0, length(x))
      } else {
        (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
      }
    })
  print(str(env_norm))
  
  env <- as.data.frame(as.matrix(sample_data(ps_clean)))
  print(str(env))
  sDesign<-data.frame(Year=env$Year)
  print(head(env_norm))
  print(str(env_norm))
  if (any(is.na(otu))) stop("Missing values in OTU table")
  if (any(is.na(env_norm))) stop("Missing values in environmental data")
  if (nrow(otu) != nrow(env_norm)) stop("Row count mismatch between OTU and env_log")
  
  print("start modeling")
  
  
  # Initialize a list to store fit results
  
  zinb = list(models = list(), aic = NULL)
  
  # Fit Zero-Inflated Negative Binomial (ZINB) models with 1 to 10 latent variables (LVs)
  for(i in 1:5) {
    tryCatch({
      fit_zinb <- gllvm(
        y = otu,
        X = env_norm,  # Use the normalized environmental variables
        family = "ZINB",
        num.lv = i, row.eff = TRUE,
        method = "EVA",
        sd.errors = TRUE,
        seed = 1234
      )
      zinb$models[[i]] <- fit_zinb
      zinb$aic[i] <- summary(fit_zinb)$AICc
    }, error = function(e) {
      message("Error fitting ZINB model with ", i, " LVs: ", e$message)
      zinb$models[[i]] <- NA
      zinb$aic[i] <- NA
    })
  }
  
  return(zinb)
}

#genus_fit = run_fit_results(cinxia, "Family", 15)
#save(genus_fit, file = file.path(work_dir, "genus_fit_model.RData"))

run_fit_results_without_env <- function(cinxia,level, top_n = 50) {
  
  ps_agg <- tax_glom(cinxia, taxrank = level)
  tax_mat <- tax_table(ps_agg)
  tax_mat <- tax_mat[, !apply(is.na(tax_mat), 2, any), drop = FALSE]
  
  unclassified_flag <- apply(tax_mat, 1, function(x) {
    any(tolower(as.character(x)) == "unclassified")
  })
  
  ps_clean <- prune_taxa(!unclassified_flag, ps_agg)
  topN_taxa <- names(sort(taxa_sums(ps_clean), decreasing = TRUE))[1:top_n]
  
  # Keep the phyloseq object corresponding to the top top_n taxa
  ps_topN <- prune_taxa(topN_taxa, ps_clean)
  ps_final <- prune_taxa(taxa_sums(ps_topN) > 0, ps_topN)
  otu <- as.data.frame(as.matrix(t(otu_table(ps_final))))
  
  num_zero_rows <- sum(rowSums(otu) == 0)
  cat("Number of rows with zero counts:", num_zero_rows, "\n")
  
  # Filter out all rows that are entirely zero
  otu_filtered <- otu[rowSums(otu) > 0, ]
  env <- as.data.frame(as.matrix(sample_data(ps_clean)))[, c(6,12,13,15)]
  env <-lapply(env, as.numeric)
  # Initialize a list to store fit results
  
  zinb = list(models = list(), aic = NULL)
  
  # Fit Zero-Inflated Negative Binomial (ZINB) models with 1 to 10 latent variables (LVs)
  for(i in 1:5) {
    tryCatch({
      fit_zinb <- gllvm(
        y = otu,
        family = "ZINB",
        num.lv = i, row.eff = TRUE,
        method = "EVA",
        sd.errors = TRUE,
        seed = 1234
      )
      zinb$models[[i]] <- fit_zinb
      zinb$aic[i] <- summary(fit_zinb)$AICc
    }, error = function(e) {
      message("Error fitting ZINB model with ", i, " LVs: ", e$message)
      zinb$models[[i]] <- NA
      zinb$aic[i] <- NA
    })
  }
  
  return(zinb)
}
#genus_fit_no_env = run_fit_results_without_env(cinxia, "Family", 15)
#save(genus_fit_no_env,  file = file.path(work_dir, "genus_fit_no_env_fit_model.RData"))

run_fit_results_with_specific_env <- function(cinxia,level, envnum,top_n = 50) {
  
  ps_agg <- tax_glom(cinxia, taxrank = level)
  tax_mat <- tax_table(ps_agg)
  tax_mat <- tax_mat[, !apply(is.na(tax_mat), 2, any), drop = FALSE]
  
  unclassified_flag <- apply(tax_mat, 1, function(x) {
    any(tolower(as.character(x)) == "unclassified")
  })
  
  ps_clean <- prune_taxa(!unclassified_flag, ps_agg)
  topN_taxa <- names(sort(taxa_sums(ps_clean), decreasing = TRUE))[1:top_n]
  
  # Keep the phyloseq object corresponding to the top top_n taxa
  ps_topN <- prune_taxa(topN_taxa, ps_clean)
  ps_final <- prune_taxa(taxa_sums(ps_topN) > 0, ps_topN)
  otu <- as.data.frame(as.matrix(t(otu_table(ps_final))))
  env <- as.data.frame(as.matrix(sample_data(ps_clean)))[, c(6,13)]
  env <- lapply(env, as.numeric)
  
  # ---------------------------
  # 0-1 normalize numeric environmental variables
  # ---------------------------
  env_norm <- as.data.frame(env) %>% 
    mutate_if(is.numeric, function(x) {
      # Prevent division by 0: if max equals min, return all 0s
      if(max(x, na.rm = TRUE) == min(x, na.rm = TRUE)) {
        rep(0, length(x))
      } else {
        (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
      }
    })
  print(str(env_norm))
  a=env_norm[, envnum, drop = FALSE]
  
  print(head(a))
  
  # Initialize a list to store fit results
  
  zinb = list(models = list(), aic = NULL)
  
  # Fit Zero-Inflated Negative Binomial (ZINB) models with 1 to 10 latent variables (LVs)
  for(i in 1:5) {
    tryCatch({
      fit_zinb <- gllvm(
        y = otu,
        X = a,  # Use the normalized environmental variables
        family = "ZINB",
        num.lv = i, row.eff = TRUE,
        method = "EVA",
        sd.errors = TRUE,
        seed = 1234
      )
      zinb$models[[i]] <- fit_zinb
      zinb$aic[i] <- summary(fit_zinb)$AICc
    }, error = function(e) {
      message("Error fitting ZINB model with ", i, " LVs: ", e$message)
      zinb$models[[i]] <- NA
      zinb$aic[i] <- NA
    })
  }
  
  return(zinb)
}

######################################################################################################
genus_env_fit = run_fit_results(cinxia, "Genus", 15)
save(genus_env_fit,  file = file.path(work_dir, "genus_fit_withall_env_model.RData"))
genus_fit=run_fit_results_without_env(cinxia, "Genus", 15)
save(genus_fit,  file = file.path(work_dir, "genus_fit_without_env_model.RData"))
genus_fit_env6 = run_fit_results_with_specific_env(cinxia, "Genus",1, 15)
save(genus_fit_env6,  file = file.path(work_dir, "genus_fit_env6_fit_model.RData"))
genus_fit_env13 = run_fit_results_with_specific_env(cinxia, "Genus",2, 15)
save(genus_fit_env13,  file = file.path(work_dir, "genus_fit_env13_fit_model.RData"))


Family_env_fit = run_fit_results(cinxia, "Family", 15)
save(Family_env_fit,  file = file.path(work_dir, "Family_fit_withall_env_model.RData"))
Family_fit=run_fit_results_without_env(cinxia, "Family", 15)
save(Family_fit,  file = file.path(work_dir, "Family_fit_without_env_model.RData"))
Family_fit_env6 = run_fit_results_with_specific_env(cinxia, "Family",1, 15)
save(Family_fit_env6,  file = file.path(work_dir, "Family_fit_env6_fit_model.RData"))
Family_fit_env13 = run_fit_results_with_specific_env(cinxia, "Family",2, 15)
save(Family_fit_env13,  file = file.path(work_dir, "Family_fit_env13_fit_model.RData"))
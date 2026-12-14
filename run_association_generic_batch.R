args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages({
  library(tidyverse)
  library(dplyr)
})

source("/mnt/sannaLAB-Temp/dasha/olink/scripts/utility_functions_generic_association_analysis.R")



fname1 <- args[1]
fname2 <- args[2]
covar_fname <- args[3]
prot_list_fname <- args[4]
out_fname <- args[5]
pheno_type <- args[6]

run_svs <- F
run_lmm <- T
run_gam <- F

if(pheno_type == "SV") run_svs <- T

run_interaction <- ifelse(pheno_type == 'inter', T, F)

cat("Phenotype type:", pheno_type, "\n")
cat("Run interaction analysis with age?:", run_interaction, "\n")

d1 <- read_reformat_input(fname1)
d2 <- read_reformat_input(fname2)

if (prot_list_fname == 'all') {
  prot_list <- setdiff(colnames(d1), c("SampleID", "ID", "TP", "phase"))
} else {
  prot_list <- read.delim(prot_list_fname, as.is = T, check.names = F, sep = "\t", header = F)$V1
}
pheno_list <- colnames(d2)[!colnames(d2) %in%  c("SampleID", "ID", "TP", "phase")]

# format covariates
covariates <- read_reformat_input(covar_fname)
covariate_list <- colnames(covariates)[!colnames(covariates) %in% c("SampleID", "ID", "TP", "phase")]

if ("from" %in% colnames(covariates)) {
  covariates$from <- substr(covariates$from, 1, 1)       
  covariates$from <- relevel(as.factor(covariates$from), ref = "T")
}
if ("batch" %in% colnames(covariates)) covariates$batch <- relevel(as.factor(covariates$batch), ref = "batch2")
if ("season" %in% colnames(covariates)) covariates$season <- relevel(as.factor(covariates$season), ref = "Winter")
if ("Bristol_stool_scale" %in% colnames(covariates)) {
  covariates$Bristol_stool_scale = sub(" ", "_", covariates$Bristol_stool_scale)
  covariates$Bristol_stool_scale = relevel(as.factor(covariates$Bristol_stool_scale), ref = "Normal_stools")
}

if (run_svs) {
  abund <- as.data.frame(t(read.delim("/mnt/sannaLAB-Temp/dasha/mb_SV_calling/results_assoc/merged_abundance.CLR.tsv", check.names = F, as.is = T, row.names = 1))) %>%
    rownames_to_column(var = "SampleID")
}

cat("Running association analysis for ", length(prot_list), " features\n")
cat("File 1: ", fname1, "\n")
cat("File 2: ", fname2, "\n")
cat ("Covariates: ", covariate_list, "\n")
cat("Run LMM:", run_lmm, "; Run GAM:", run_gam, "\n")

if (run_gam){
  if (! run_interaction){
    gam_res <- data.frame(matrix(nrow = length(prot_list) * length(pheno_list), ncol = 7))
    colnames(gam_res) <- c("feature1", "feature2", "pval", "est", "se", "n", " n_samples")
  } else {
    gam_res <- data.frame(matrix(nrow = length(prot_list) * length(pheno_list), ncol = 8))
    colnames(gam_res) <- c("feature1", "feature2", "pval", "est", "se", "n", " n_samples", "interaction_pval")
  }
}

if (run_lmm) {
  lmm_res <- data.frame(matrix(nrow = length(prot_list) * length(pheno_list), ncol = 9))
  colnames(lmm_res) <- c("feature1", "feature2", "estimate", "pval", "se", "tval", "N", "N_unique", "singular_fit")
}


n_prot  <- length(prot_list)
n_ph    <- length(pheno_list)
total   <- n_prot * n_ph
t_start <- Sys.time()

fmt_sec <- function(s) {
  s <- max(0, round(s))
  sprintf("%02d:%02d:%02d", s %/% 3600L, (s %/% 60L) %% 60L, s %% 60L)
}

cnt <- 1
for (i in seq_along(prot_list)) {
  prot <- prot_list[i]
  for (j in seq_along(pheno_list)){
    ph  <- pheno_list[j]
    
    # ---- progress line ----
    elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
    frac    <- cnt / total
    eta     <- if (cnt > 1) elapsed / (cnt - 1) * (total - cnt + 1) else NA_real_
    
    cat(sprintf(
      "\r[%d/%d] %5.1f%% | prot %d/%d: %s | ph %d/%d: %s | %s elapsed | ETA %s   ",
      cnt, total, 100 * frac,
      i, n_prot, strtrim(prot, 30),
      j, n_ph,   strtrim(ph,   30),
      fmt_sec(elapsed),
      ifelse(is.na(eta), "--:--:--", fmt_sec(eta))
    ))
    flush.console()
    
    # ---- 
    
    if (run_svs){
      sp = gsub("__.*", "",gsub(".*__MGY", "MGY",ph))
      all_covars <- full_join(covariates, abund[,c("SampleID", sp)],  by = "SampleID")
      all_covars$SampleID <- NULL
      
      colnames(d2)[1] <- "SampleID"
    } else {
      all_covars <- covariates
    }
    if (run_gam){
      res_gam <- gam_prot_pheno_adj_covar(d1, d2, prot, ph, all_covars, scale = T, adjust_timepoint = 'spline', add_age_interaction = run_interaction)
      gam_res[cnt,] <- c(prot, ph, unlist(res_gam))
    }
    if (run_lmm) {
      res_lmm <- lmm_pheno_prot_adj_covar(d1, d2, prot, ph, all_covars, scale = T, adjust_timepoint = 'cubic', report_singular = T)
      lmm_res[cnt,] <- c(prot, ph, unlist(res_lmm))
    }
    cnt <- cnt + 1
  }
}
cat("\n")
if (run_gam){
  gam_res <- na.omit(gam_res) %>%
    mutate(across(-c(feature1, feature2), as.numeric)) 
  gam_res <- gam_res[order(gam_res$pval),]
  write.table(gam_res, file = paste0(out_fname, ".GAM_results.txt"), quote = F, sep = "\t", row.names = FALSE)
}

if (run_lmm) {
  lmm_res <- na.omit(lmm_res) %>%
    mutate(across(-c(feature1, feature2), as.numeric)) 
  lmm_res <- lmm_res[order(lmm_res$pval),]
  write.table(lmm_res, file = paste0(out_fname, ".LMM_results.txt"), quote = F, sep = "\t", row.names = FALSE)
}

cat("Finished!\n")
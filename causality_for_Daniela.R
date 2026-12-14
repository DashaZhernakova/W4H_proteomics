library(reshape2)
library(rlang)
library(parallel)
library(mgcv)


#####
# Test casuality in both directions 
# d_wide - dataset 1. Needs to have columns SampleID, ID and phase
# pheno - dataset 2. Needs to have column SampleID
# covariates - dataset with covariates to correct for. Needs to have columns SampleID, ID and phase
# pair - the pair of features from dataset 1 and dataset 2 to test for causality

run_wide_models <- function(d_wide, pheno, covariates, pair){
  protein <- pair$prot # feature 1
  ph <- pair$pheno # feature 2
  
  # combine all datasets into one
  subs <- left_join(
    left_join(d_wide[,c("SampleID", "ID", "phase", protein)], pheno[,c("SampleID", ph)], by = "SampleID"), 
    covariates, by = c("SampleID", "ID", "phase"))
  
   subs <- subs %>% 
     filter(complete.cases(.)) %>%
     mutate(ID = factor(ID)) %>%
     rename(pheno = all_of(ph)) %>%
     rename(prot = all_of(protein)) %>%
     droplevels() %>%
     select (-SampleID)
  
  # scale both features
  subs$pheno <- as.numeric(scale(subs$pheno))
  subs$prot <- as.numeric(scale(subs$prot))
  
  covar_names = colnames(covariates)[! colnames(covariates) %in% c("SampleID", "ID", "TP", "phase")]
  
  # create a list of covariates relevant for this protein: e.g. remove batch if protein measured in one batch
  covariate_names <- covar_names[
    vapply(
      subs[, covar_names, drop = FALSE],
      function(x) {
        dplyr::n_distinct(x, na.rm = TRUE) > 1
      },
      logical(1)
    )
  ]
  
  # create a wide dataset (phases in columns)
  wide_data <- reshape(
    subs,
    timevar = "phase",
    idvar = "ID",
    direction = "wide"
  )
  wide_data$ID <- as.factor(wide_data$ID)
  
  # test all consecutive phase pairs
  
  # 2 -> 1
  formula_direct_1 <- as.formula(paste0("prot.O ~ pheno.F + prot.F + ",
                                        paste(paste0(covariate_names, ".F"), collapse = "+")))
  formula_inverse_1 <- as.formula(paste0("pheno.O ~ prot.F + pheno.F + ",
                                         paste(paste0(covariate_names, ".F"), collapse = "+")))
  
  fit_direct_1 <- lm(formula_direct_1, data = wide_data)
  fit_inverse_1 <- lm(formula_inverse_1, data = wide_data)
  
  p_direct_1 <- summary(fit_direct_1)$coefficients["pheno.F", "Pr(>|t|)"]
  p_inverse_1 <- summary(fit_inverse_1)$coefficients["prot.F", "Pr(>|t|)"]
  
  est_direct_1  <- formatC(summary(fit_direct_1)$coefficients["pheno.F", "Estimate"], digits = 2)
  est_inverse_2 <- formatC(summary(fit_inverse_2)$coefficients["prot.O", "Estimate"], digits = 2)
  
  direction1 <- ifelse(p_direct_1 < 0.05 & p_inverse_1 >= 0.05, paste(ph, "→", protein),
                       ifelse(p_inverse_1 < 0.05 & p_direct_1 >= 0.05, paste(protein, "→", ph),
                              ifelse(p_direct_1 < 0.05 & p_inverse_1 < 0.05, "both directions significant", "nothing significant")))
  
  estimate1 <- ifelse(p_direct_1 < 0.05 & p_inverse_1 >= 0.05, est_direct_1,
                      ifelse(p_inverse_1 < 0.05 & p_direct_1 >= 0.05, est_inverse_1,
                             ifelse(p_direct_1 < 0.05 & p_inverse_1 < 0.05, paste(est_direct_1, est_inverse_1), "NA")))
  
  
  # 3 -> 2
  formula_direct_2 <- as.formula(paste0("prot.EL ~ pheno.O + prot.O + ",
                                        paste(paste0(covariate_names, ".O"), collapse = "+")))
  formula_inverse_2 <- as.formula(paste0("pheno.EL ~ prot.O + pheno.O +",
                                         paste(paste0(covariate_names, ".O"), collapse = "+")))
  
  fit_direct_2 <- lm(formula_direct_2,  data = wide_data)
  fit_inverse_2 <- lm(formula_inverse_2,  data = wide_data)
  
  p_direct_2 <- summary(fit_direct_2)$coefficients["pheno.O", "Pr(>|t|)"]
  p_inverse_2 <- summary(fit_inverse_2)$coefficients["prot.O", "Pr(>|t|)"]
  
  est_direct_2 <- formatC(summary(fit_direct_2)$coefficients["pheno.O", "Estimate"], digits = 2)
  est_inverse_2 <- formatC(summary(fit_direct_2)$coefficients["prot.O", "Estimate"], digits = 2)
  
  direction2 <- ifelse(p_direct_2 < 0.05 & p_inverse_2 >= 0.05, paste(ph, "→", protein),
                       ifelse(p_inverse_2 < 0.05 & p_direct_2 >= 0.05, paste(protein, "→", ph),
                              ifelse(p_direct_2 < 0.05 & p_inverse_2 < 0.05, "both directions significant", "nothing significant")))
  estimate2 <- ifelse(p_direct_2 < 0.05 & p_inverse_2 >= 0.05, est_direct_2,
                      ifelse(p_inverse_2 < 0.05 & p_direct_2 >= 0.05, est_inverse_2,
                             ifelse(p_direct_2 < 0.05 & p_inverse_2 < 0.05, paste(est_direct_2, est_inverse_2), "NA")))
  
  
  # 4 -> 3
  formula_direct_3 <- as.formula(paste0("prot.LL ~ pheno.EL + prot.EL  +",
                                        paste(paste0(covariate_names, ".EL"), collapse = "+")))
  formula_inverse_3 <- as.formula(paste0("pheno.LL ~ prot.EL + pheno.EL  +",
                                         paste(paste0(covariate_names, ".EL"), collapse = "+")))
  
  fit_direct_3 <- lm(formula_direct_3,  data = wide_data)
  fit_inverse_3 <- lm(formula_inverse_3,  data = wide_data)
  
  p_direct_3 <- summary(fit_direct_3)$coefficients["pheno.EL", "Pr(>|t|)"]
  p_inverse_3 <- summary(fit_inverse_3)$coefficients["prot.EL", "Pr(>|t|)"]
  
  est_direct_3 <- formatC(summary(fit_direct_3)$coefficients["pheno.EL", "Estimate"], digits = 2)
  est_inverse_3 <- formatC(summary(fit_inverse_3)$coefficients["prot.EL", "Estimate"], digits = 2)
  
  direction3 <- ifelse(p_direct_3 < 0.05 & p_inverse_3 >= 0.05, paste(ph, "→", protein),
                       ifelse(p_inverse_3 < 0.05 & p_direct_3 >= 0.05, paste(protein, "→", ph),
                              ifelse(p_direct_3 < 0.05 & p_inverse_3 < 0.05, "both directions significant", "nothing significant")))
  estimate3 <- ifelse(p_direct_3 < 0.05 & p_inverse_3 >= 0.05, est_direct_3,
                      ifelse(p_inverse_3 < 0.05 & p_direct_3 >= 0.05, est_inverse_3,
                             ifelse(p_direct_3 < 0.05 & p_inverse_3 < 0.05, paste(est_direct_3, est_inverse_3), "NA")))
  
  # make the result dataframe
  l<- list (
    data.frame(
      phenotype = ph,
      protein = protein,
      summary = paste0("1:", direction1,";2:", direction2, ";3:", direction3),
      summary_short = gsub(";?[1-3]:nothing significant","",paste0("1:", direction1,";2:", direction2, ";3:", direction3) ),
      estimate = gsub(";?t[1-3]:NA;?","", paste0("t1:", estimate1,";t2:", estimate2, ";t3:", estimate3) )
    ),
    data.frame(
      direction_1_to_2 = direction1,
      p_sem_X1_to_Y2 = p_direct_1,
      p_sem_Y1_to_X2 = p_inverse_1,
      est_sem_X1_to_Y2 = est_direct_1,
      est_sem_Y1_to_X2 = est_inverse_1
    ),
    data.frame(
      direction_2_to_3 = direction2,
      p_sem_X2_to_Y3 = p_direct_2,
      p_sem_Y2_to_X3 = p_inverse_2,
      est_sem_X2_to_Y3 = est_direct_2,
      est_sem_Y2_to_X3 = est_inverse_2
    ),
    data.frame(
      direction_3_to_4 = direction3,
      p_sem_X3_to_Y4 = p_direct_3,
      p_sem_Y3_to_X4 = p_inverse_3,
      est_sem_X3_to_Y4 = est_direct_3,
      est_sem_Y3_to_X4 = est_inverse_3
    )
  )
  return(do.call(cbind,l))
}

######
# Read the data
#####
setwd("/mnt/sannaLAB-Temp/dasha/olink/all_batches/")
# proteins
d_wide <- read.delim("data/olink_batch12.intensity.bridged_all_proteins_lod150_wide_rm_outliers_4sd.phase_avg.txt", as.is = T, check.names = F, sep = "\t")

if (! "ID" %in% colnames(d_wide)){
  d_wide$ID <- gsub("_.*", "", d_wide$SampleID)
  d_wide$phase <- gsub(".*_", "", d_wide$SampleID)
  d_wide <- d_wide %>%
    dplyr::select(SampleID, ID, phase, everything())
}

d_wide$phase <- relevel(factor(d_wide$phase, levels = c("F", "O", "EL", "LL")), ref = "F")

all_phases <- c("F", "O", "EL", "LL")

# covariates
covariates <- read.delim("results12/covariates_olink_batch12.phase_avg.txt", sep = "\t", check.names = F, as.is = T)

if (! "ID" %in% colnames(covariates)){
  covariates$ID <- gsub("_.*", "", covariates$SampleID)
  covariates$phase <- gsub(".*_", "", covariates$SampleID)
  covariates <- covariates %>%
    dplyr::select(SampleID, ID, phase, everything())
}
covariates$phase <- relevel(factor(covariates$phase, levels = c("F", "O", "EL", "LL")), ref = "F")

covariates[] <- lapply(covariates, function(col) {
  if (length(unique(col)) < 3) {
    return(factor(col))
  } else {
    return(col)
  }
})
covariate_names <- c("Age","BMI","batch", "from", "storage_months")
covariates$from <- relevel(as.factor(covariates$from), ref = "X")


# hormones and phenotypes
pheno <- read.delim("../../phenotypes/batch12/cleaned_phenotypes_251125_uniformed_adjusted.withHOMA.log_some.phase_avg.txt", as.is = T, check.names = F, sep = "\t")            

all_hormones <- c("PROG", "FSH", "17BES", "LH", "PRL")
all_phenos <- c("INS", "HOMA_B", "HOMA_IR", "GL", "AST", "ALT", "TRI", "COL", "HDL", "LDL")

if (! "ID" %in% colnames(pheno)){
  pheno$ID <- gsub("_.*", "", pheno$SampleID)
  pheno$phase <- gsub(".*_", "", pheno$SampleID)
  pheno <- pheno %>%
    dplyr::select(SampleID, ID, phase, everything())
}

pheno$phase <- relevel(factor(pheno$phase, levels = c("F", "O", "EL", "LL")), ref = "F")


# Read the significant associations to test for causality
gam_res <- read.delim(paste0(out_basedir, "prot_vs_hormones.gam.spline.all_prots.txt"), as.is = T, check.names = F, sep = "\t")
pairs <- gam_res[gam_res$BH_pval < 0.05, c("prot", "pheno")]


######
# Run the causality estimation
######

ncores <- detectCores()-1
results_list <- mclapply(seq_len(nrow(pairs)), function(i) {
  run_wide_models(d_wide, pheno, covariates, pairs[i, ])
}, mc.cores = ncores)
results_df <- do.call(rbind, results_list)

write.table(results_df, file = paste0(out_basedir, "causality/prot_vs_hormones.causality_wide.linear.txt"), quote = F, sep = "\t", row.names = F)


suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(mgcv)
})

read_reformat_input <- function(fname, perphase = T, covariate_file = F) {
  d <- read.delim(fname, as.is = T, check.names = F, sep = "\t")
  if (perphase) {
    if (! "ID" %in% colnames(d)){
      d <- d %>% 
        mutate( ID = sub("_.*", "", SampleID), 
                phase = sub(".*_", "", SampleID)
        ) %>% 
        select(SampleID, ID, phase, everything())
    } 
    d$phase <- relevel( factor(sub(".*_", "", d$SampleID), levels = c("F", "O", "EL", "LL")), ref = "F" )
  } else {
    if (! "ID" %in% colnames(d)){
      d <- d %>% 
        mutate( ID = sub("_.*", "", SampleID), 
                TP = sub(".*_", "", SampleID)
        ) %>% 
        select(SampleID, ID, TP, everything())
    } 
    d$TP <- as.numeric(d$TP)
  }
  
  if (covariate_file) {
    d <- d %>% 
      mutate( across( everything(), ~ if (n_distinct(.x) < 4) factor(.x) else .x ), 
              across( any_of(c("from", "batch", "season")), 
                      ~ { ref <- case_when( 
                        cur_column() == "from" ~ "Trieste", 
                        cur_column() == "batch" ~ "batch2", 
                        cur_column() == "season" ~ "Winter" ) 
                      relevel(factor(.x), ref = ref) } 
              ) 
      )
  }
  cat("Read file", fname, "; dim:", dim(d) , "\n")
  return(d)
}

#' Performs association analysis between protein levels and phase or visit using GAMs
#'
#' @param d_wide data frame with proteins (in columns) for all samples (in rows). 
#' @param prot protein name to run the GAM for 
#' @param covariates data frame with all covariates to add to the model
#' @param scale Logical. Whether to scale the data. Default is FALSE.
#' @param rm_outliers Logical. Whether to remove outliers. Default is FALSE.
#' @param predict Logical. Whether to generate predicted fitted values. Default is TRUE.
#' @param anova_pval Logical. Whether to compute ANOVA p-values instead of normal GAM reported. Default is FALSE.
#' @param n_points Numeric. Number of time points to use for predictions. Default is 20.
#' 
gam_prot_tp_adj_covar <- function(d_wide, prot, covariates, scale = T, rm_outliers = F, predict = T, n_points = 20, use_cyclic_spline = F){
  # if d_wide has phases instead of visits convert phase letter into phase number
  phases = F
  if(! "TP" %in% colnames(d_wide) & "phase" %in% colnames(d_wide)){
    phases = T
    #cat("Working with phases not visit numbers!\n")
    d_wide$TP <- as.numeric(d_wide$phase)
    d_wide$phase <- NULL
    
    covariates$TP <- as.numeric(covariates$phase)
    covariates$phase = NULL
  }
  
  # combine protein and covariate datasets
  d_subs <- inner_join(d_wide[,c(prot, "SampleID", "ID", "TP")], covariates, by = c("SampleID", "ID", "TP"))
  colnames(d_subs)[1] <- "prot"
  
  d_subs$TP <- as.numeric(d_subs$TP)
  d_subs$ID <- as.factor(d_subs$ID)
  d_subs <- na.omit(d_subs)
  
  if (rm_outliers) d_subs <- remove_outliers_zscore(d_subs, "prot")
  
  if (scale) d_subs$prot <- scale(d_subs$prot)
  
  # handle proteins completely missing for some batches
  covariate_names <- setdiff(
    colnames(covariates),
    c("SampleID", "ID", "TP", "phase")
  )
  
  # handle the cases when the factor (e.g. batch) has only one level  
  d_subs <- droplevels(d_subs)
  covariate_names <- covariate_names[
    vapply(
      d_subs[, covariate_names, drop = FALSE],
      function(x) length(unique(x[!is.na(x)])) > 1,
      logical(1)
    )
  ]
  
  # make GAM formula and run 
  
  if (! use_cyclic_spline){
    fo_gam <- as.formula(paste("prot ~ s(TP, k = 4) + s(ID,  bs = 're') + ", paste(covariate_names, collapse = "+")))
    model <- gam(fo_gam, data = d_subs,  method = 'REML')
  } else {
    fo_gam <- as.formula(paste("prot ~ s(TP, bs = 'cc', k = 4) +  s(ID,  bs = 're') + ", paste(covariate_names, collapse = "+")))
    model <- gam(fo_gam, data = d_subs,  method = 'REML', knots = list(TP = c(0.5, 4.5)))
  }
  
  pval <- summary(model)$s.table["s(TP)","p-value"]
  edf <- summary(model)$s.table["s(TP)","edf"]
  fval <- summary(model)$s.table["s(TP)","F"]
  
  if (predict){
    covar_means <- as.data.frame(lapply(covariates[,covariate_names], function(x) {
      if(is.numeric(x)) {
        mean(x, na.rm = TRUE)
      } else {
        levels(x)[1]  # Use first factor level
      }
    }))
    
    new_data <- expand.grid(
      TP = seq(1, 4, length.out = n_points),
      ID = unique(d_subs$ID),
      predicted = NA
    ) %>%
      bind_cols(
        covar_means[1,] 
      )
    
    predictions <- predict.gam(model, newdata = new_data,  exclude = "s(ID)", se.fit = T)
    new_data$predicted <- predictions$fit
    new_data$SE <- predictions$se.fit
    new_data$lower <- new_data$predicted - 1.96 * new_data$SE
    new_data$upper <- new_data$predicted + 1.96 * new_data$SE
    
    new_data2 <- unique(new_data[,c("TP", "predicted", "lower", "upper")])
    
    return(list(pval = pval,  edf = edf, fval = fval, n = nrow(d_subs), n_samples = length(unique(d_subs$ID)), predicted = new_data2$predicted, lower = new_data2$lower, upper = new_data2$upper))
  } 
  return(list(pval = pval,  edf = edf, fval = fval, n = nrow(d_subs), n_samples = length(unique(d_subs$ID))))
}





#' Performs association analysis between protein and hormone/phenotype levels using LMMs
#'
#' @param d_wide data frame with proteins (in columns) for all samples (in rows). 
#' @param pheno data frame with phenotypes (in columns) for all samples (in rows). 
#' @param prot protein name to use in the association
#' @param ph phenotype name to use in the association
#' @param covariates data frame with all covariates to add to the model
#' @param scale Logical. Whether to scale the data. Default is FALSE.
#' @param adjust_timepoint how to adjust for the phase/visit. Can be one of "none" (do not adjust for timepoint), "linear" (add timepoint as a linear term), "cubic" (add timepoint as 3rd degree polynomial terms)
#' @param longitudinal Logical. Whether to run a LMM with random intercept (default) or a simple lm with no random effect
#' 
lmm_pheno_prot_adj_covar <- function(d_wide, pheno, prot, ph, covariates, scale = F, adjust_timepoint = "cubic", longitudinal = T, report_singular = F){
  # if data has phases instead of visits convert phase letter into phase number
  phases = F
  if(! "TP" %in% colnames(d_wide) & "phase" %in% colnames(d_wide)){
    phases = T
    #cat("Working with phases not visit numbers!\n")
    d_wide$TP <- as.numeric(d_wide$phase)
    d_wide$phase <- NULL
    pheno$TP <- as.numeric(pheno$phase)
    pheno$phase <- NULL
    
    covariates$TP <- as.numeric(covariates$phase)
    covariates$phase <- NULL
  }
  
  if(! ("TP" %in% colnames(covariates) || "phase" %in% colnames(covariates)) ){
    d_subs <- inner_join(inner_join(d_wide[,c("SampleID", "ID", "TP", prot)], pheno[,c("SampleID" ,ph)], by = c("SampleID")),
                         covariates, by = c("ID"))
  } else {
    d_subs <- inner_join(inner_join(d_wide[,c("SampleID", "ID", "TP", prot)], pheno[,c("SampleID" ,ph)], by = c("SampleID")),
                         covariates, by = c("ID", "TP"))
    d_subs$SampleID.y <- NULL
    covariates$TP = NULL
  }
  
  colnames(d_subs)[1:5] <- c("SampleID", "ID", "TP", "prot", "pheno")
  d_subs$TP <- as.numeric(d_subs$TP)
  d_subs <- na.omit(d_subs)
  
  if (scale) {
    d_subs$prot <- scale(d_subs$prot)
    d_subs$pheno <- scale(d_subs$pheno)
  }
  
  covariate_names <- colnames(covariates)[! colnames(covariates) %in% c("SampleID", "ID", "TP", "phase")]
  if ("batch" %in% covariate_names &&
      dplyr::n_distinct(d_subs$batch) < 2L) {
    covariate_names <- setdiff(covariate_names, "batch")
  }
  
  if (longitudinal){
    if (adjust_timepoint == 'cubic'){
      fo_lmm <- as.formula(paste("prot ~ poly(TP, 3) + pheno +", paste(covariate_names, collapse = "+"), "+ (1|ID)"))
      fo_lmm_base <- as.formula(paste("prot ~ poly(TP, 3) + ", paste(covariate_names, collapse = "+"), "+ (1|ID)"))
    } else if (adjust_timepoint == 'linear') {
      fo_lmm <- as.formula(paste("prot ~ TP + pheno +", paste(covariate_names, collapse = "+"), "+ (1|ID)"))
      fo_lmm_base <- as.formula(paste("prot ~ TP + ", paste(covariate_names, collapse = "+"), "+ (1|ID)"))
    } else if (adjust_timepoint == 'none') {
      fo_lmm <- as.formula(paste("prot ~ pheno +", paste(covariate_names, collapse = "+"), "+ (1|ID)"))
      fo_lmm_base <- as.formula(paste("prot ~ ", paste(covariate_names, collapse = "+"), "+ (1|ID)"))
    } else if (adjust_timepoint == 'factor') {
      d_subs$TP_factor <- as.factor(d_subs$TP)
      fo_lmm <- as.formula(paste("prot ~ pheno + TP_factor+", paste(covariate_names, collapse = "+"), "+ (1|ID)"))
      fo_lmm_base <- as.formula(paste("prot ~ TP_factor+", paste(covariate_names, collapse = "+"), "+ (1|ID)"))
    } else {
      stop ("Wrong adjust_timepoint argument. Should be one of cubic, linear or none.")
    }
    model <- lmer(fo_lmm, data = d_subs)
    
  } else {
    fo_lmm <- as.formula(paste("prot ~ pheno +", paste(covariate_names, collapse = "+")))
    fo_lmm_base <- as.formula(paste("prot ~ ", paste(covariate_names, collapse = "+")))
    model <- lm(fo_lmm, data = d_subs)
  }
  est <- summary(model)$coefficients["pheno", "Estimate"]
  se <- summary(model)$coefficients["pheno","Std. Error"]
  tval <- summary(model)$coefficients["pheno","t value"]
  pval <- summary(model)$coefficients["pheno","Pr(>|t|)"]
  singular <- isSingular(model)
  
  if (report_singular) return(list(estimate = est, pval = pval, se = se, tval = tval, n = nrow(d_subs), n_samples = length(unique(d_subs$ID)), issingular = singular))
  return(list(estimate = est, pval = pval, se = se, tval = tval, n = nrow(d_subs), n_samples = length(unique(d_subs$ID))))
}

lmm_prot_tp_interaction_pheno_adj_covar <- function(d_wide, pheno, prot, ph, covariates, scale = F, adjust_timepoint = "cubic"){
  d_subs <- inner_join(inner_join(d_wide[,c("SampleID", "ID", "TP", prot)], pheno[,c("SampleID" ,ph)], by = c("SampleID")),
                       covariates, by = c("ID"))
  colnames(d_subs)[1:5] <- c("SampleID", "ID", "TP", "prot", "pheno")
  d_subs$TP <- as.numeric(d_subs$TP)
  d_subs <- na.omit(d_subs)
  
  if (scale) {
    d_subs$prot <- scale(d_subs$prot)
    d_subs$pheno <- scale(d_subs$pheno)
  }
  
  if (adjust_timepoint == 'cubic'){
    fo_lmm <- as.formula(paste("prot ~ poly(TP, 3) + pheno +  poly(TP, 3) * pheno +", paste(colnames(covariates)[-1], collapse = "+"), "+ (1|ID)"))
    fo_lmm_base <- as.formula(paste("prot ~ poly(TP, 3) + pheno +", paste(colnames(covariates)[-1], collapse = "+"), "+ (1|ID)"))
  } else if (adjust_timepoint == 'linear') {
    fo_lmm <- as.formula(paste("prot ~ TP + pheno + TP * pheno + ", paste(colnames(covariates)[-1], collapse = "+"), "+ (1|ID)"))
    fo_lmm_base <- as.formula(paste("prot ~ TP + pheno + ", paste(colnames(covariates)[-1], collapse = "+"), "+ (1|ID)"))
  } else {
    stop ("Wrong adjust_timepoint argument. Should be one of cubic or linear.")
  }
  
  model <- lmer(fo_lmm, data = d_subs)
  model0 <- lmer(fo_lmm_base, data = d_subs)
  
  #est <- summary(model)$coefficients["pheno", "Estimate"]
  #se <- summary(model)$coefficients["pheno",2]
  #tval <- summary(model)$coefficients["pheno",3]
  an <- suppressMessages(anova(model, model0))
  pval <- an$`Pr(>Chisq)`[2]
  
  return( pval)
}

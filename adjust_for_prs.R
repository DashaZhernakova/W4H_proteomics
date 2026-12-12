

no_prs_prots <- names(colSums(is.na(prs))[colSums(is.na(prs)) > 0])
prs[,no_prs_prots] <- NULL

d_adj <- d_wide[,c("SampleID", "ID", "TP")]

for (p in all_prots){
  if (p %in% colnames(prs)){
    cur_covar <- left_join(all_covariates,prs[,c("IID", p)], by = c("ID" = "IID"))
    colnames(cur_covar) <- gsub(p, "PRS", colnames(cur_covar))
    cur_covariate_names <- c("batch", "storage_months", "median_NPX", "season", "PRS")
    cur_covar$PRS <- scale(cur_covar$PRS)
  } else {
    cur_covar = all_covariates
    cur_covariate_names <- c("batch", "storage_months", "median_NPX", "season")
  }
  
  subs <- left_join(d_wide[,c("SampleID", p)], cur_covar[,c("SampleID", "ID", "TP", cur_covariate_names)], by = "SampleID")
  subs <- subs %>%
    filter(complete.cases(.)) %>%
    mutate(ID = factor(ID)) %>%
    rename(prot = all_of(p)) %>%
    droplevels()
  
  valid_covars <- cur_covariate_names[
    vapply(
      subs[, cur_covariate_names, drop = FALSE],
      function(x) {
        dplyr::n_distinct(x, na.rm = TRUE) > 1
      },
      logical(1)
    )
  ]
  
  fo_lmm <- as.formula(paste("prot ~ ", paste(valid_covars, collapse = "+"), "+ (1|ID)"))
  lmm_fit <- lmer(fo_lmm, data = subs)
  prediction <- lme4:::predict.merMod(lmm_fit, re.form = NA)
  intercept <- unname(lme4::fixef(lmm_fit)["(Intercept)"])
  
  subs[[p]] <- subs$prot - prediction + intercept
  d_adj <- left_join(d_adj, subs[, c("SampleID", p)], by = "SampleID")
}

fwrite(d_adj, file = "../olink/all_batches/data/per_visit/olink_all_batches.lod150_wide_rm_outliers_4sd.adj_technical_PRS.301126.txt", sep = "\t")

d_adj_ph <- rename_samples_use_phases(phases_fname, d_adj)
fwrite(d_adj_ph, file = "../olink/all_batches/data/per_phase/olink_all_batches.lod150_wide_rm_outliers_4sd.adj_technical_PRS.301126.phase_avg.txt", sep = "\t")

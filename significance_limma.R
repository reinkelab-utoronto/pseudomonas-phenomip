# ==============================================================================
# significance_limma.R
# Moderated t-tests (limma) of each strain's per-plate AUC and regression slope,
# each pathogen vs. the uninfected (mock) control, within each pool.
#
# Source right after making_zscores.R (needs total_auc_df and total_regression_df,
# which hold one AUC / slope value per strain x condition x replicate plate,
# calculated from median-centred log2 fold changes).
#
# Creates:
#   phenomip_significance   one row per pool x strain x pathogen: AUC and slope
#                           differences from mock, effect sizes, moderated t, p, FDR
#   phenomip_sig_summary    % of wild isolates (controls excluded) with FDR < 0.05
#                           per pathogen and metric, for the Results text
# ==============================================================================
library(limma)

fdr_threshold   <- 0.05
assay_duration  <- 5                                   # generations 4 -> 9; AUC / 5 = mean log2 difference
control_strains <- c("CB4856", "JU1400", "VC20019")
pathogens       <- c("PA", "PV", "M395", "M114", "M117")

# One pool, one metric: strains x plates matrix -> lmFit -> contrasts vs. MO -> eBayes
limma_one_pool <- function(df, value_col, pool_name) {
  d <- df %>% filter(pool == pool_name) %>%
    mutate(plate = paste(condition, replicate, sep = "_"))
  mat <- d %>% dplyr::select(strain, plate, value = all_of(value_col)) %>%
    tidyr::pivot_wider(names_from = plate, values_from = value) %>%
    tibble::column_to_rownames("strain") %>% as.matrix()
  mat  <- mat[complete.cases(mat), , drop = FALSE]
  cond <- factor(sub("_.*", "", colnames(mat)), levels = c("MO", pathogens))
  design <- model.matrix(~ 0 + cond); colnames(design) <- levels(cond)
  fit  <- lmFit(mat, design)
  cmat <- makeContrasts(contrasts = paste0(pathogens, " - MO"), levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cmat))           # strain variances shrunk towards the pool-wide value
  bind_rows(lapply(seq_along(pathogens), function(k) {
    tt <- topTable(fit2, coef = k, number = Inf, sort.by = "none")
    data.frame(pool = pool_name, strain = rownames(tt), condition = pathogens[k],
               diff = tt$logFC, t = tt$t, p = tt$P.Value)
  }))
}

run_limma <- function(df, value_col) {
  bind_rows(lapply(sort(unique(df$pool)), function(p) limma_one_pool(df, value_col, p))) %>%
    mutate(FDR = p.adjust(p, method = "BH"))        # BH across all strain x pathogen combinations
}

auc_res   <- run_limma(total_auc_df, "auc_value")
slope_res <- run_limma(total_regression_df, "slope")

phenomip_significance <- auc_res %>%
  transmute(pool, strain, condition,
            auc_diff = diff, auc_effect_log2 = diff / assay_duration,   # mean log2 difference from mock
            auc_t = t, auc_p = p, auc_FDR = FDR) %>%
  full_join(slope_res %>% transmute(pool, strain, condition,
                                    slope_diff = diff,               # log2 change per generation vs. mock
                                    slope_t = t, slope_p = p, slope_FDR = FDR),
            by = c("pool", "strain", "condition")) %>%
  mutate(control = ifelse(strain %in% control_strains, "yes", "no"),
         auc_significant   = auc_FDR   < fdr_threshold,
         slope_significant = slope_FDR < fdr_threshold) %>%
  arrange(pool, strain, condition)

# % of wild isolates (controls excluded) with a significant effect, per pathogen and metric
phenomip_sig_summary <- phenomip_significance %>%
  filter(control == "no") %>%
  group_by(condition) %>%
  summarise(n_wild_isolates = n_distinct(strain),
            auc_n_sig     = sum(auc_significant),
            auc_n_lower   = sum(auc_significant & auc_diff < 0),
            auc_n_higher  = sum(auc_significant & auc_diff > 0),
            slope_n_sig   = sum(slope_significant),
            slope_n_lower = sum(slope_significant & slope_diff < 0),
            slope_n_higher= sum(slope_significant & slope_diff > 0),
            .groups = "drop") %>%
  mutate(auc_pct_sig = round(100 * auc_n_sig / n_wild_isolates, 1),
         slope_pct_sig = round(100 * slope_n_sig / n_wild_isolates, 1))

limma_version <- as.character(packageVersion("limma"))   # quote this version in the Methods
message("limma ", limma_version, ": ", sum(phenomip_significance$auc_significant), " AUC and ",
        sum(phenomip_significance$slope_significant), " slope strain x pathogen pairs with FDR < ", fdr_threshold)

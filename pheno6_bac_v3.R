# ==============================================================================
# Run log
# ------------------------------------------------------------------------------
# Copies this run to logs/run_log_<date>_<time>.txt. The console still shows
# everything it normally would, including messages, warnings and errors: printed
# output is split to both places, and messages and warnings are copied to the log
# as they pass through, not diverted. So a quiet console means the script is busy,
# not broken, exactly as before.
#
# If a run is interrupted the output sink can stay open and the console goes quiet.
# Run reset_log() to get it back.
# ==============================================================================
reset_log <- function() {
  if (sink.number(type = "message") > 0) sink(type = "message")
  while (sink.number() > 0) sink()
  cat("console restored\n")
}
reset_log()                                   # clear anything left by a failed run

# Keep the log readable: no terminal colour codes, no progress bars.
options(crayon.enabled = FALSE, readr.show_progress = FALSE, cli.progress_show_after = Inf)

dir.create("logs", showWarnings = FALSE)
LOG_FILE <- file.path("logs", format(Sys.time(), "run_log_%Y-%m-%d_%H%M%S.txt"))
.log_con <- file(LOG_FILE, open = "wt")
sink(.log_con, split = TRUE)                  # printed output -> console + log

cat("Run started :", format(Sys.time()), "\n")
cat("R version   :", R.version.string, "\n")
cat("Working dir :", getwd(), "\n")
cat("Log file    :", LOG_FILE, "\n\n")

# The braces below do not create a scope, so every object the script makes is still
# global afterwards. Messages and warnings are copied to the log and then allowed to
# continue to the console untouched.
withCallingHandlers({

library(plyr)
library(data.table)
library(dplyr)
library(ggplot2)
library(gplots)
library(ggdendro)
library(reshape2)
library(grid)
library(cluster) 
library(gplots)
library(tidyr)
library(stringr)
library(pracma)
library(rstatix)
library(writexl)
library(readr)
library(scales)
library(cowplot)
library(pheatmap)
library(purrr)
library(broom)

# ------------------------------------------------------------------------------
# [v3] Version 3: exploratory analyses that are not part of any main or supplementary
# figure or data file are commented out (lines starting with "#v3# "). Scripts whose
# objects ARE needed downstream are still run, but through source_without_plots(),
# which skips their exploratory PDFs (ggsave() and pdf() become no-ops while they run).
# To restore everything, remove the "#v3# " prefixes and change source_without_plots()
# back to source().
# ------------------------------------------------------------------------------
source_without_plots <- function(file) {
  assign("ggsave", function(...) invisible(NULL), envir = globalenv())
  assign("pdf",    function(...) grDevices::pdf(NULL), envir = globalenv())   # dev.off() still works
  on.exit(rm(list = c("ggsave", "pdf"), envir = globalenv()), add = TRUE)
  source(file)
}


pathogen_name <- "bac"
pool1 <- read.csv("upstream/PhenoMIP6.0_bac_P1/by.rep/growth.curve.data/GC.abundance.all.data.txt", 
                  sep = "\t")
pool2 <- read.csv("upstream/PhenoMIP6.0_bac_P2/by.rep/growth.curve.data/GC.abundance.all.data.txt", 
                  sep = "\t")
pool3 <- read.csv("upstream/PhenoMIP6.0_bac_P3/by.rep/growth.curve.data/GC.abundance.all.data.txt", 
                  sep = "\t")
pool_names <- c("pool1", "pool2", "pool3")

# Define the columns to remove
cols_to_remove <- c("PV.R08.E05", "M395.R14.E05", "MO.R03.E09", "MO.R02.E09", 
                    "MO.R03.E05", "MO.R02.E05", "MO.R03.E07", "MO.R02.E07",
                    "M395.R13.E05", "M114.R09.E05", "M117.R12.E05", "M117.R11.E05", 
                    "M114.R10.E05", "PV.R07.E05")

# Remove the specified columns
pool1 <- pool1 %>% 
  select(-all_of(cols_to_remove))

# Strains are named by their CaeNDR isotype throughout (e.g. "PB306", obtained as CaeNDR
# strain ECA259). NemaScan needs CaeNDR strain names, so in its input files any name that is
# an isotype but not itself a CaeNDR strain is replaced by that isotype's reference strain.
caendr_strain_data <- read.csv("20231213_c_elegans_strain_data.csv")
isotype_reference <- caendr_strain_data %>%
  filter(as.logical(isotype_ref_strain)) %>%
  dplyr::select(isotype, reference_strain = strain)
to_caendr_strain_name <- function(df) {
  df %>%
    left_join(isotype_reference, by = c("strain" = "isotype")) %>%
    mutate(strain = if_else(!strain %in% caendr_strain_data$strain & !is.na(reference_strain),
                            reference_strain, strain)) %>%
    dplyr::select(-reference_strain)
}
  


pools <- list(pool1, pool2, pool3)

final_freezing_plan <- read.csv("final_freezing_plan.csv")


pool_one <- c(1, 4, 9, 11, 16)
pool_two <- c(2,3,6,8, 15)
pool_three <- c(10,12,14)
pool_four <- c(5,7,13)
control <- c("CB4856", "JU1400", "VC20019")

pool <- c()
for (i in 1:nrow(final_freezing_plan)) {
  subpool <- final_freezing_plan[i, "Subpool"]
  
  if (subpool %in% pool_one) {
    pool <- append(pool, "pool1")
  } else if (subpool %in% pool_two) {
    pool <- append(pool, "pool2")
  } else if (subpool %in% pool_three) {
    pool <- append(pool, "pool3")
  } else if (subpool %in% pool_four) {
    pool <- append(pool, "pool4")
  } else if (identical(subpool, "Control")) {
    pool <- append(pool, "control")
  } else {
    pool <- append(pool, "removed")
  }
  
}
final_freezing_plan$pool <- pool

all_strains_pool <- c()
for (i in 1:nrow(pool1)) {
  strain <- pool1[i, 2]
  if (strain %in% final_freezing_plan$Strain) {
    pool_assigned <- final_freezing_plan$pool[final_freezing_plan$Strain == strain]
  } else {
    pool_assigned <- "did_not_freeze"
  }
  all_strains_pool <- append(all_strains_pool, pool_assigned)
}
pool1_strains <- data.frame(pool1$strain.name, all_strains_pool)
pool1$pool <- all_strains_pool
write.csv(pool1, "GC.abundance.all.pool1.csv")

all_strains_pool <- c()
for (i in 1:nrow(pool2)) {
  strain <- pool2[i, 2]
  if (strain %in% final_freezing_plan$Strain) {
    pool_assigned <- final_freezing_plan$pool[final_freezing_plan$Strain == strain]
  } else {
    pool_assigned <- "did_not_freeze"
  }
  all_strains_pool <- append(all_strains_pool, pool_assigned)
}
pool2_strains <- data.frame(pool2$strain.name, all_strains_pool)
pool2$pool <- all_strains_pool
write.csv(pool2, "GC.abundance.all.pool2.csv")

all_strains_pool <- c()
for (i in 1:nrow(pool3)) {
  strain <- pool3[i, 2]
  if (strain %in% final_freezing_plan$Strain) {
    pool_assigned <- final_freezing_plan$pool[final_freezing_plan$Strain == strain]
  } else {
    pool_assigned <- "did_not_freeze"
  }
  all_strains_pool <- append(all_strains_pool, pool_assigned)
}
pool3_strains <- data.frame(pool3$strain.name, all_strains_pool)
pool3$pool <- all_strains_pool
write.csv(pool3, "GC.abundance.all.pool3.csv")


check_pool_strains <- list(pool1_strains, pool2_strains, pool3_strains)

divergent_strains <- c("CB4856",
                       "ECA347",
                       "ECA592",
                       "ECA594",
                       "ECA703",
                       "ECA705",
                       "ECA722",
                       "ECA733",
                       "ECA738",
                       "ECA742",
                       "ECA743",
                       "ECA744",
                       "ECA807",
                       "ECA923",
                       "ECA928",
                       "ECA930",
                       "JU3225",
                       "XZ2019")

good_strains <- read.csv("good_strains.csv")

source("figure_style.R")        # figure sizes, fonts and the shared condition colours
source("./making_zscores.R")
source("./significance_limma.R")

#v3# # Compute R^2 values for auc vs abundance sum
#v3# auc_vs_abundancesum <- total_auc_df %>%
#v3#   group_by(pool) %>%
#v3#   summarize(r2 = summary(lm(auc_value ~ abundance_sum))$r.squared) %>%
#v3#   mutate(label = paste0("R² = ", round(r2, 3)))

#v3# auc_vs_abundancesum_p <- ggplot(total_auc_df, aes(x = auc_value, y = abundance_sum, color = condition)) +
#v3#   geom_point() +
#v3#   geom_smooth(method = "lm", se = FALSE, color = "black", fullrange = TRUE, size = 0.5) + # Regression line with full range
#v3#   facet_wrap(~ pool) +
#v3#   geom_text(data = auc_vs_abundancesum, aes(x = Inf, y = -Inf, label = label),
#v3#             inherit.aes = FALSE, hjust = 1.1, vjust = -0.5, size = 5, color = "red") +
#v3#   labs(
#v3#     title = "Correlation between AUC and Sum of Abundance",
#v3#     x = "AUC Value",
#v3#     y = "Abundance Sum",
#v3#     color = "Condition"
#v3#   ) +
#v3#     theme(
#v3#       axis.title = element_text(size = 20),   # Increase axis title font size
#v3#       axis.text = element_text(size = 20),    # Increase axis text font size
#v3#       strip.text = element_text(size = 20),   # Increase facet label font size
#v3#       plot.title = element_text(size = 20, face = "bold"),  
#v3#       legend.position = "bottom", # Increase plot title size
#v3#       plot.subtitle = element_text(size = 20) # Increase subtitle size
#v3#     )
#v3# ggsave("auc_vs_abundancesum.pdf", plot =auc_vs_abundancesum_p, units = 'mm', width = 297, height = 210)

merged_pc <- merged_pc %>%
  filter(!strain %in% divergent_strains) %>%
  filter(!strain == "VC20019") #because VC20019 not in cendr

auc_median_sd_summary <- auc_all_conditions_sds %>%
  group_by(strain, pool) %>%
  summarize(median_sd = first(median_sd), .groups = 'drop')

#auc_sd <- ggplot(auc_all_conditions_sds, aes(x = strain, y = sd_of_auc_values)) +
#  geom_violin(alpha = 0.5) +  # Violin plot with transparency
#  geom_jitter(width = 0.2, size = 2, alpha = 0.8, aes(color = condition)) +  # Overlay points with jitter
#  geom_point(data = auc_median_sd_summary, aes(y = median_sd), color = "red", size = 2.5) +  # Add median_sd as red points
#  labs(x = "Strain", y = "SD of AUC of each condition", title = "Variation in AUC Values by Strain") +
#  facet_grid(~pool, scale = "free") +
#  theme(axis.text.x = element_text(angle = 45, hjust = 1), 
#        legend.position = "bottom")  # Rotate x-axis labels for readability
#
#ggsave(paste0("auc_sd", ".pdf"), plot =auc_sd, units = 'mm', width = 297, height = 210)

#regression_median_sd_summary <- regression_all_conditions_sds %>%
#  group_by(strain, pool) %>%
#  summarize(median_sd = first(median_sd), .groups = 'drop')
#
#regression_sd <- ggplot(regression_all_conditions_sds, aes(x = strain, y = sd_of_slope_values)) +
#  geom_violin(alpha = 0.5) +  # Violin plot with transparency
#  geom_jitter(width = 0.2, size = 2, alpha = 0.8, aes(color = condition)) +  # Overlay points with jitter
#  geom_point(data = regression_median_sd_summary, aes(y = median_sd), color = "red", size = 2.5) +  # Add median_sd as red points
#  labs(x = "Strain", y = "SD of regression slope of each condition", title = "Variation in Slope Values by Strain") +
#  facet_grid(~pool, scale ="free")+
#  theme(axis.text.x = element_text(angle = 45, hjust = 1), 
#        legend.position = "bottom")  # Rotate x-axis labels for readability
#ggsave(paste0("regression_sd", ".pdf"), plot =regression_sd, units = 'mm', width = 297, height = 210)


#PCA
source_without_plots("./bac_PCA_all.R") #PC1_byall_df is condition level PCA, not by pool
#v3# source("./bac_PCA_bycondition.R") #total_PC1_df is by condition
#v3# source("./bac_PCA_bycluster.R") #median between conditions
#v3# source("./bac_PCA_bycluster_mean.R") #mean between conditions



# Compute R^2 values for each condition and method (move to supp fig3)
#r2_data <- total_correlation_df %>%
#  group_by(method, condition) %>%
#  summarize(r2 = summary(lm(z_R2 ~ z_R1))$r.squared) %>%
#  mutate(label = paste0("R² = ", round(r2, 3)))
#
#total_correlation_p <- ggplot(total_correlation_df, aes(x = z_R1, y = z_R2, color= pool)) +
#  geom_point() +
#  geom_smooth(method = "lm", se = FALSE, color = "black", fullrange = TRUE, size = 0.5) + # Regression line with full range
#  facet_grid(condition ~ method) +
#  labs(
#    x = "Z-score (Replicate 1)",
#    y = "Z-score (Replicate 2)",
#    title = paste("Comparison of Z-scores calculated from AUC between Replicates (PhenoMIP 6.0)")) +
#  # Add R² labels
#  geom_text(data = r2_data, aes(x = Inf, y = -Inf, label = label),
#            inherit.aes = FALSE, hjust = 1.1, vjust = -0.5, size = 5, color = "red") +
#  theme(
#    legend.position = "bottom",
#    theme(
#      axis.title = element_text(size = 20),   # Increase axis title font size
#      axis.text = element_text(size = 20),    # Increase axis text font size
#      strip.text = element_text(size = 20),   # Increase facet label font size
#      plot.title = element_text(size = 20, face = "bold"),  # Increase plot title size
#      plot.subtitle = element_text(size = 20) # Increase subtitle size
#    ))
#ggsave(paste0("phenomip6_", pathogen_name, "_","auc_regression_correlation.pdf"), plot =total_correlation_p, units = 'mm', width = 297, height = 210)


#broad sense heritability
#v3# total_h2_plot <- ggplot(h2_df, aes(x = condition, y = broad_sense_heritability, fill = pool)) +
#v3#   geom_bar(stat = "identity", position = "dodge") +
#v3#   geom_text(aes(label = round(broad_sense_heritability, 2)), 
#v3#             position = position_dodge(width = 0.9), 
#v3#             vjust = -0.5, 
#v3#             size = 2.5) +  # Add text annotations
#v3#   facet_grid(~method) +
#v3#   labs(
#v3#     title = paste("Broad-sense Heritability by Condition for PhenoMIP 6.0", pathogen_name, sep = " "),
#v3#     y = "Broad-sense Heritability",
#v3#     x = "Condition"
#v3#   ) +
#v3#   theme(
#v3#     legend.position = "bottom",
#v3#     plot.title = element_text(size = 20, face = "bold"),  # Increase title text size
#v3#     axis.title.x = element_text(size = 20),              # Increase x-axis title text size
#v3#     axis.title.y = element_text(size = 20),              # Increase y-axis title text size
#v3#     axis.text = element_text(size = 20),                 # Increase axis tick label text size
#v3#     legend.text = element_text(size = 20),               # Increase legend label text size
#v3#     legend.title = element_text(size = 20)               # Increase legend title text size
#v3#   )
#v3# ggsave(paste0("phenomip6_", pathogen_name, "_","broadsense.pdf"), plot =total_h2_plot, units = 'mm', width = 297, height = 210)

total_correlation_df$average <- (total_correlation_df$z_R1 + total_correlation_df$z_R2) / 2

total_correlation_df_auc <- total_correlation_df %>%
  filter(method == "AUC z-score")
total_correlation_df_regression <- total_correlation_df %>%
  filter(method == "regression z-score")


#to combine with other pathogen data
auc_avg_zscore_df <- total_auc_df %>%
  group_by(pool, strain, condition) %>%
  summarise(average = mean(z_score, na.rm = TRUE), .groups = "drop") 

regression_avg_zscore_df <- total_regression_df %>%
  group_by(pool, strain, condition) %>%
  summarise(average = mean(z_score, na.rm = TRUE), .groups = "drop") 

auc_avg_zscore_df2 <- total_auc_df %>%
  group_by(pool, strain, condition) %>%
  summarise(value = mean(z_score, na.rm = TRUE), .groups = "drop") 
auc_avg_zscore_df2$method <- rep("AUC", nrow(auc_avg_zscore_df2))

regression_avg_zscore_df2 <- total_regression_df %>%
  group_by(pool, strain, condition) %>%
  summarise(value = mean(z_score, na.rm = TRUE), .groups = "drop") 
regression_avg_zscore_df2$method <- rep("slope", nrow(regression_avg_zscore_df2))

#v3# total_PC1_dfx <- data.frame(pool= total_PC1_df$pool, 
#v3#                             strain= total_PC1_df$strain, 
#v3#                             condition= total_PC1_df$condition, 
#v3#                             value= total_PC1_df$PC1, 
#v3#                             method= rep("PC1", nrow(total_PC1_df)))
all_3data <- rbind(auc_avg_zscore_df2, regression_avg_zscore_df2)   # [v3] PC1 rows removed
all_3data$condition[all_3data$condition == "MO"] <- "MO-bac"
write.csv(all_3data, "bac_all3data.csv", row.names = F)

#v3# # Create a list of data frames
#v3# data_list <- list(AUC = total_auc_df, average_AUC= total_correlation_df_auc, Regression = total_regression_df, 
#v3#                   average_regression = total_correlation_df_regression,
#v3#                   PC1_bypool = total_PC1_df)

#v3# # Write to an Excel file
#v3# write_xlsx(data_list, paste0("Pheno6_", pathogen_name, "_output.xlsx"))

# phenoMIP data for the 9 strains also tested in the mini-phenoMIP, read by the
# Figure 1E and Supp. Fig. S5 correlation scripts. These two files used to be made by hand.
#  - M117 is dropped (not tested in the mini-phenoMIP)
#  - M395 replicates R13/R14 are renamed R11/R12 to match the mini-phenoMIP numbering
#  - the control strain VC20019 is in all three pools: each replicate's values are averaged
#    across the pools, so VC20019 has one value per replicate like the other strains
minipheno_strains <- c("ED3005", "JU1530", "JU2250", "JU2522", "JU2610",
                       "JU2907", "JU782", "VC20019", "WN2050")
make_9strain_table <- function(df) {
  df <- df %>%
    filter(strain %in% minipheno_strains, condition != "M117") %>%
    mutate(replicate = case_when(
      condition == "M395" & replicate == "R13" ~ "R11",
      condition == "M395" & replicate == "R14" ~ "R12",
      TRUE ~ as.character(replicate)))
  vc20019 <- df %>%
    filter(strain == "VC20019") %>%
    group_by(strain, condition, replicate) %>%
    summarise(across(where(is.numeric), mean),
              pool = "pool1-3 mean", method = first(method), .groups = "drop")
  bind_rows(filter(df, strain != "VC20019"), vc20019) %>%
    select(all_of(names(df)))
}
write.csv(make_9strain_table(total_auc_df), "pheno6_9strains_auc.csv", row.names = FALSE)
write.csv(make_9strain_table(total_regression_df), "pheno6_9strains_regression.csv", row.names = FALSE)

#v3# total_PC1_df3 <- total_PC1_df
#v3# all_strains_pool <- c()
#v3# for (i in 1:nrow(total_PC1_df)) {
#v3#   strain <- total_PC1_df$strain[i]
#v3#   if (strain %in% final_freezing_plan$Strain) {
#v3#     pool_assigned <- final_freezing_plan$pool[final_freezing_plan$Strain == strain]
#v3#   } else {
#v3#     pool_assigned <- "did_not_freeze"
#v3#   }
#v3#   all_strains_pool <- append(all_strains_pool, pool_assigned)
#v3# }
#v3# total_PC1_df$pool <- all_strains_pool

#v3# #ranked z-scores and PC1
#v3# for (i in 2:length(condition)) {
#v3#   condition_name <- condition[i]
#v3#   print(condition[i])
#v3#   auc_each_condition_zscore <- total_correlation_df_auc %>%
#v3#     filter(condition == condition_name)
  
#v3#   auc_long <- auc_each_condition_zscore %>%
#v3#     pivot_longer(cols = c(z_R1, z_R2, average), names_to = "metric", values_to = "value")
  
#v3#   auc_p <- ggplot(auc_long, aes(x = reorder(strain, -value), y = value, color = metric)) +
#v3#     geom_point(size = 2) +  # Plot points
#v3#     geom_hline(yintercept = c(10, -10), linetype = "dashed", color = "red") +  # Add horizontal lines
#v3#     facet_wrap(~pool, scales = "free_x") +  # Facet by pool
#v3#     labs(
#v3#       x = "Strain",
#v3#       y = "Z-Score",
#v3#       color = "Metric",
#v3#       title = "AUC z-scores by Pool"
#v3#     ) +
#v3#     theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1, size = 10), 
#v3#           legend.position = "bottom")  # Rotate x-axis labels for better readability
  
  
#v3#   auc_plot_name <- paste0("phenomip6.0_nemascan_input/", condition_name, "/Pheno6_", condition_name, "_auc_zscore_ordered.pdf")
#v3#   dir.create(dirname(auc_plot_name), recursive = TRUE, showWarnings = FALSE)
  
#v3#   ggsave(auc_p, filename = auc_plot_name, width = 45, height = 21, 
#v3#          units = "cm", device='pdf')  
  
#v3#   regression_each_condition_zscore <- total_correlation_df_regression %>%
#v3#     filter(condition == condition_name)
  
#v3#   regression_long <- regression_each_condition_zscore %>%
#v3#     pivot_longer(cols = c(z_R1, z_R2, average), names_to = "metric", values_to = "value")
  
#v3#   regression_p <- ggplot(regression_long, aes(x = reorder(strain, -value), y = value, color = metric)) +
#v3#     geom_point(size = 2) +  # Plot points
#v3#     facet_wrap(~pool, scales = "free_x") +  # Facet by pool
#v3#     labs(
#v3#       x = "Strain",
#v3#       y = "Z-Score",
#v3#       color = "Metric",
#v3#       title = "regression z-scores by Pool"
#v3#     ) +
#v3#     theme(axis.text.x = element_text(angle = 90, hjust = 1,vjust = 1,  size = 10), 
#v3#           legend.position = "bottom")  # Rotate x-axis labels for better readability
  
#v3#   regression_plot_name <- paste0("phenomip6.0_nemascan_input/", condition_name, "/Pheno6_", condition_name, "_regression_zscore_ordered.pdf")
#v3#   dir.create(dirname(regression_plot_name), recursive = TRUE, showWarnings = FALSE)
  
#v3#   ggsave(regression_p, filename = regression_plot_name, width = 45, height = 21, 
#v3#          units = "cm", device='pdf')
  
#v3#   PC1_each_condition <- total_PC1_df %>%
#v3#     filter(condition == condition_name)
  
#v3#   PC1_each_condition_long <- PC1_each_condition %>%
#v3#     pivot_longer(cols = c(mean_zscore_G7, mean_zscore_G9, PC1), names_to = "metric", values_to = "value")
  
#v3#   pc1_p <- ggplot(PC1_each_condition_long, aes(x = reorder(strain, -value), y = value, color = metric)) +
#v3#     geom_point(size = 2) +  # Plot points
#v3#     labs(
#v3#       x = "Strain",
#v3#       y = "PC1",
#v3#       color = "Metric",
#v3#       title = "PC1"
#v3#     ) +
#v3#     facet_grid(~pool, scales = "free_x") +  # Facet by pool
#v3#     theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 1, size = 9), 
#v3#           legend.position = "bottom")  # Rotate x-axis labels for better readability
  
#v3#   pc1_plot_name <- paste0("phenomip6.0_ranked_plots/", condition_name, "/Pheno6_", condition_name, "_PC1_ordered.pdf")
#v3#   dir.create(dirname(pc1_plot_name), recursive = TRUE, showWarnings = FALSE)
  
#v3#   ggsave(pc1_p, filename = pc1_plot_name, width = 40, height = 21, 
#v3#          units = "cm", device='pdf')  
  
#v3# }

#control strains correlation
#write.csv(total_correlation_df, "total_correlation_df.csv", row.names = F)
#write.csv(total_auc_df, "total_auc_df.csv", row.names = F)
#write.csv(total_regression_df, "total_regression_df.csv", row.names = F)

source_without_plots("./pheno6_controls_correlation.R")




 #auc_heatmap <- ggplot(total_correlation_df_auc, aes(x = condition, y = strain, fill = average)) +
#  geom_tile() +  
#  scale_fill_gradient2(low = "red", mid = "white", high = "blue", midpoint = 0, name = "Average modified Z-score") +
#  labs(x = "Condition", y = "Strain", title = "Heatmap of Average Z-Scores", subtitle = "Calculated using AUC") +
#  theme(
#    axis.text.x = element_text(angle = 45, hjust = 1),
#    legend.position = "bottom"
#  )
#
#final_plot <- tree_plot | auc_heatmap
#final_plot


# For creating the heatmaps
total_auc_df_no_control <- total_auc_df %>%
  filter(!strain %in% c("CB4856", "VC20019", "JU1400"))
#write.csv(total_correlation_df_auc_no_control, "bac_total_correlation_df_auc_no_control.csv", row.names = F)

total_correlation_df_auc_no_control <- total_auc_df_no_control %>%
  group_by(pool, strain, condition) %>%
  summarise(average = mean(z_score, na.rm = TRUE), .groups = "drop")

source_without_plots("./pheno6_bac_auc_heatmap_dendro.R")



auc_heatmap <- ggplot(total_correlation_df_auc_no_control, aes(x = condition, y = strain, fill = average)) +
  geom_tile() +  # Create the heatmap tiles
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red", midpoint = 0, 
    limits = c(-10, 10),  # Set explicit scale limits
    oob = squish,  # Cap values beyond ±10
    name = "Average modified Z-score"
  ) +
  facet_wrap(~pool, scales = "free") +  # Facet by the 'pool' column
  labs(
    x = "Condition", 
    y = "Strain", 
    title = "Heatmap of average z-scores", 
    subtitle = "Calculated using AUC"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),  # Rotate x-axis labels for better readability
    legend.position = "bottom"  # Move legend to the bottom
  )

total_regression_df_no_control <- total_regression_df %>%
  filter(!strain %in% c("CB4856", "VC20019", "JU1400"))
#write.csv(total_correlation_df_regression_no_control, "bac_total_correlation_df_regression_no_control.csv", row.names = F)

total_correlation_df_regression_no_control <- total_regression_df_no_control %>%
  group_by(pool, strain, condition) %>%
  summarise(average = mean(z_score, na.rm = TRUE), .groups = "drop")
#write.csv(total_correlation_df_regression_no_control, "bac_total_correlation_df_regression_no_control.csv", row.names = F)

source_without_plots("./pheno6_bac_regression_heatmap_dendro.R")

regression_heatmap <- ggplot(total_correlation_df_regression, aes(x = condition, y = strain, fill = average)) +
  geom_tile() +  # Create the heatmap tiles
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,  name = "Average modified Z-score") +  # Adjust the color gradient and legend title
  facet_wrap(~pool, scale = "free") +  # Facet by the 'pool' column
  labs(x = "Condition", y = "Strain", title = "Heatmap of average z-scores", subtitle = "Calculated using regression slope") +  # Label the axes
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),  # Rotate x-axis labels for better readability
    legend.position = "bottom"  # Move legend to the bottom
  )



#v3# total_PC1_df_no_control <- total_PC1_df %>%
#v3#   filter(!strain %in% c("CB4856", "VC20019", "JU1400"))
#v3# #write.csv(total_PC1_df_no_control, "bac_total_PC1_df_no_control.csv", row.names = F)

#v3# source("./pheno6_bac_PC1_heatmap_dendro.R")

#v3# pc1_heatmap <- ggplot(total_PC1_df, aes(x = condition, y = strain, fill = PC1)) +
#v3#   geom_tile() +  # Create the heatmap tiles
#v3#   scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,  name = "PC1") +  # Adjust the color gradient and legend title
#v3#   facet_wrap(~pool, scale = "free") +  # Facet by the 'pool' column
#v3#   labs(x = "Condition", y = "Strain", title = "Heatmap of PC1 values") +  # Label the axes
#v3#   theme(
#v3#     axis.text.x = element_text(angle = 45, hjust = 1),  # Rotate x-axis labels for better readability
#v3#     legend.position = "bottom"  # Move legend to the bottom
#v3#   )

#v3# total_PC1_df_control <- total_PC1_df3 %>%
#v3#   filter(strain %in% c("CB4856", "VC20019", "JU1400")) %>%
#v3#   select(pool, strain, condition, avg_z_score = PC1)
#v3# total_PC1_df_control$method <- rep("PC1", nrow(total_PC1_df_control))

filtered_auc_avg_zscore_df$method <- rep("AUC", nrow(filtered_auc_avg_zscore_df))
filtered_regression_avg_zscore_df$method <- rep("regression slope", nrow(filtered_regression_avg_zscore_df))
filtered_df <- rbind(filtered_auc_avg_zscore_df, filtered_regression_avg_zscore_df)
#filtered_df <- rbind(filtered_df, total_PC1_df_control)


colnames(filtered_df) <- c("pool", "strain", "condition", "metric", "method")

filtered_df$condition <- factor(
  filtered_df$condition,
  levels = c("MO", "M114", "M117", "M395", "PA", "PV")
)

filtered_df$method <- factor(
  filtered_df$method,
  levels = c("AUC", "regression slope")
)





#hclust

#AUC
source_without_plots("./auc_hclust.R") #removed controls in auc_avg_zscore_df

#regression
source_without_plots("./regression_hclust.R") #removed controls in regression_avg_zscore_df


auc_avg_zscore_df <- total_auc_df %>%
  group_by(strain, condition) %>%
  summarise(average = mean(z_score, na.rm = TRUE), .groups = "drop") 
  
regression_avg_zscore_df <- total_regression_df %>%
  group_by(strain, condition) %>%
  summarise(average = mean(z_score, na.rm = TRUE), .groups = "drop") 

#v3# PC1_df_avg_zscore_df <- total_PC1_df %>%
#v3#   group_by(strain, condition) %>%
#v3#   summarise(average = mean(PC1, na.rm = TRUE), .groups = "drop") 


#nemascan input
#for (i in 1:length(condition)) {
#  condition_name <- condition[i]
#  
#  auc_avg_zscore_df <- auc_avg_zscore_df[!auc_avg_zscore_df$strain == "VC20019",]
#  
#  auc_each_condition_zscore <- auc_avg_zscore_df %>%
#    filter(condition == condition_name) %>%
#    select(strain, average)
#  
#  colnames(auc_each_condition_zscore) <- c("strain", paste0(condition_name, "_avg_auc_zscore"))
#  
#  regression_avg_zscore_df <- regression_avg_zscore_df[!regression_avg_zscore_df$strain == "VC20019",]
#  regression_each_condition_zscore <- regression_avg_zscore_df %>%
#    filter(condition == condition_name) %>%
#    select(strain, average)
#  
#  colnames(regression_each_condition_zscore) <- c("strain", paste0(condition_name, "_avg_slope_zscore"))
#  
#  
#  PC1_df_avg_zscore_df <- PC1_df_avg_zscore_df[!PC1_df_avg_zscore_df$strain == "VC20019",]
#
#  PC1_input <- PC1_df_avg_zscore_df %>%
#    filter(condition == condition_name) %>%
#    select(strain, average)
#  
#  colnames(PC1_input) <- c("strain", paste0(condition_name, "_avg_PC1"))
#  
#  
#  output_folder <- paste0("phenomip6.0_nemascan_input/", condition_name)
#  dir.create(output_folder, recursive = TRUE)
#  
#  auc_file_name <- paste0(output_folder,"/Pheno6_", condition_name, "_all_pools_", "avg_auc_zscore_nemascan_input.tsv")
#  regression_file_name <- paste0(output_folder, "/Pheno6_", condition_name, "_all_pools_", "avg_regression_zscore_nemascan_input.tsv")
#v3# #  PC1_file_name <- paste0(output_folder, "/Pheno6_", condition_name, "_all_pools_", "PC1_nemascan_input.tsv")
#  
#  write_tsv(auc_each_condition_zscore, auc_file_name)
#  write_tsv(regression_each_condition_zscore, regression_file_name)
#  write_tsv(PC1_input, PC1_file_name)
#  
#}




non_divergent_auc_avg_zscore_df <- auc_avg_zscore_df %>%
  filter(!strain %in% divergent_strains) %>%
  filter(! strain == "VC20019")

non_divergent_auc_avg_zscore_df_noMO <- auc_avg_zscore_df %>%
  filter(!strain %in% divergent_strains) %>%
  filter(! strain == "VC20019") %>%
  filter(! condition == "MO")

non_divergent_regression_avg_zscore_df <- regression_avg_zscore_df %>%
  filter(!strain %in% divergent_strains) %>%
  filter(! strain == "VC20019")

non_divergent_regression_avg_zscore_df_noMO <- regression_avg_zscore_df %>%
  filter(!strain %in% divergent_strains) %>%
  filter(! strain == "VC20019") %>%
  filter(! condition == "MO")

#v3# non_divergent_PC1_df_avg_zscore_df <- PC1_df_avg_zscore_df %>%
#v3#   filter(!strain %in% divergent_strains)

#non divergent nemascan input
for (i in 2:length(condition)) {
  condition_name <- condition[i]
  
  auc_each_condition_zscore <- non_divergent_auc_avg_zscore_df %>%
    filter(condition == condition_name) %>%
    select(strain, average)
  
  colnames(auc_each_condition_zscore) <- c("strain", paste0(condition_name, "_avg_auc_zscore"))
  
  regression_each_condition_zscore <- non_divergent_regression_avg_zscore_df %>%
    filter(condition == condition_name) %>%
    select(strain, average)
  
  colnames(regression_each_condition_zscore) <- c("strain", paste0(condition_name, "_avg_slope_zscore"))
  

#v3#   PC1_input <- non_divergent_PC1_df_avg_zscore_df %>%
#v3#     filter(condition == condition_name) %>%
#v3#     select(strain, average)
  
#v3#   colnames(PC1_input) <- c("strain", paste0(condition_name, "_avg_PC1"))
  
  
  output_folder <- paste0("non_divergent_nemascan_input/", condition_name)
  dir.create(output_folder, recursive = TRUE)
  
  auc_file_name <- paste0(output_folder,"/Pheno6_", condition_name, "_all_pools_", "avg_auc_zscore_nemascan_input.tsv")
  regression_file_name <- paste0(output_folder, "/Pheno6_", condition_name, "_all_pools_", "avg_regression_zscore_nemascan_input.tsv")
#v3#   PC1_file_name <- paste0(output_folder, "/Pheno6_", condition_name, "_all_pools_", "PC1_nemascan_input.tsv")
  
  # NemaScan needs CaeNDR strain names (see to_caendr_strain_name() at the top)
  write_tsv(to_caendr_strain_name(auc_each_condition_zscore), auc_file_name)
  write_tsv(to_caendr_strain_name(regression_each_condition_zscore), regression_file_name)
#v3#   write_tsv(to_caendr_strain_name(PC1_input), PC1_file_name)
  
}


#heritability input
#v3# source("./auc_heritability_input.R")
#v3# source("./slope_heritability_input.R")
#no input for PC1 because lack of "technical replicates"- PCA will group strains so each strain only has 1 PC1 value

#worldmap
source("./worldmapv2.R")


#correlation between genetic distance and z-scores
#v3# source("./genetic_distance_zscorediff_auc.R")
#v3# source("./genetic_distance_zscorediff_regression.R")
#v3# source("./genetic_distance_PC1diff.R")



# Binomial mixed model for normalised embryo number and % gravid (Figures 3E, 4E-F,
# 5C-E, S14, S18C): fitted once here, and the figure scripts look up their
# significance stars from it. Reads gravid_counts_long.csv, which make_gravid_files.R
# writes from percent_gravid_raw.xlsx, so run that first if the counts have changed.
source("make_avg_embryos.R")
source("make_gravid_files.R")
source("binomial_model.R")
source("binomial_model_panels.R")

#main figures
# The mini-phenoMIP analysis writes minipheno_auc.csv and minipheno_regression.csv,
# which Figure 1E reads, so it has to run before Figure 1 (supp_fig4 runs it again later)
source("minipheno/mini_pheno_analysis.R", local = new.env())

source("main_figure1.R")
source("main_figure2.R")
source("main_figure3.R") #M114 BSA full stats
source("main_figure4.R") #PA14 BSA half stats
source("main_figure5.R") #JU2250-M395 BSA stats, chr X RILs
source("main_figure6.R") #strain level FISH for M114, PA14 and M395

#supp figures
system2("Rscript", "run_supp_fig1.R")
source("supp_fig2.R") #correlation of MIPs
source("supp_fig3.R") #correlation of z-scores
source("supp_fig4_reordered.R") #mini pheno correlation between replicates
source("supp_fig5_reordered.R") #mini pheno correlation between pheno6 and minipheno, by condition
source("supp_fig6_reodered.R") #full trees
source("supp_fig7_reordered.R") #PCA, H^2, bacteria spearman correlation
source("supp_fig8_reordered.R") #location
source("supp_fig9_reordered.R") #divergence
source("supp_fig10.R") # gwas

#supp 11 is BSA biorender
source("supp_fig12_reordered.R") #BSA stats low for M114
source("supp_fig13_reordered.R") #M114 BSA N2 allele f and log10 odds ratio
source("supp_fig14.R") #wild isolates tested for M114 candidate gene
source("supp_fig15.R") #BSA stats low of PA14
source("supp_fig16_reordered.R") #PA14 BSA N2 allele f and log10 odds ratio
source("supp_fig17.R") #M114 and PA14 RILs all chr 
source("supp_fig18_reordered.R") #BSA stats for EG4946, chr X RILs
source("supp_fig19_reordered.R") #M395 BSA N2 allele f and log10 odds ratio
source("supp_fig20.R") #M395 JU2250 and EG4946 RILs all chr
#supp 21 is FISH stain bacteria
source("supp_fig22.R") #FISH body size
#supp 23 is PA14 FISH
#supp 24 is M114 FISH
#supp 25 is M395 FISH

source("supp_data.R")
source("make_figure_pngs.R")
source("minipheno_plots.R")
source("phenomip_plots.R")
source("phenomip_regression_plots.R")

}, message = function(m) {
     cat(conditionMessage(m), file = .log_con, sep = "")
   },
   warning = function(w) {
     cat("WARNING: ", conditionMessage(w), "\n", file = .log_con, sep = "")
   })

# ==============================================================================
# Close the run log
# ==============================================================================
cat("\n", strrep("-", 70), "\n", sep = "")
cat("Run finished:", format(Sys.time()), "\n")
sink()
close(.log_con)
cat("Log written to", LOG_FILE, "\n")

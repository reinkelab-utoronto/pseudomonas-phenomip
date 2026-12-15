#world map
library("ggplot2")
library(rnaturalearth)
library(rnaturalearthdata)
library(dplyr)
library(tidyr)
library(purrr)
library(dunn.test)
library(sf)
library(ggpubr)
library(ggrepel)  # For nice labels

# Shapiro-Wilk that returns NA instead of erroring (n < 3, n > 5000, or all values identical)
safe_shapiro <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3 || length(x) > 5000 || sd(x) == 0) return(c(W = NA_real_, p = NA_real_))
  t <- shapiro.test(x)
  c(W = unname(t$statistic), p = t$p.value)
}

all_locations <- read.csv("20231213_c_elegans_strain_data.csv")
all_divergence <- read.csv("wild_isolate_variants.csv")
world_map <- map_data("world")

#sf::sf_use_s2(FALSE)  # Temporarily disable s2 geometry engine
# Get world map with both country and continent information
world <- ne_countries(scale = "large", returnclass = "sf")

# Convert your data to spatial points (keeping your NA handling)
all_locations_sf <- st_as_sf(all_locations,
                             coords = c("longitude", "latitude"),
                             crs = 4326,
                             na.fail = FALSE)

# Perform spatial join to get BOTH country and continent information
sf::sf_use_s2(FALSE)
result <- st_join(all_locations_sf, world[c("name", "continent", "iso_a3")])

# Add new columns to original data frame
all_locations$country <- result$name        # Country name
all_locations$country_code <- result$iso_a3 # 3-letter country code
all_locations$continent <- result$continent # Continent

# Optional: Reorder columns to group the new geographic info together
col_order <- c(setdiff(names(all_locations), c("country", "country_code", "continent")),
               "country", "country_code", "continent")
all_locations <- all_locations[, col_order]

all_locations$location <- all_locations$continent
all_locations$location[all_locations$country == "New Zealand"] <- "New Zealand"
all_locations$location[all_locations$country == "Australia"] <- "Australia"

# Check if any cell in a row contains "Hawaii" (case-insensitive)
hawaii_rows <- apply(all_locations, 1, function(row) {
  any(grepl("hawaii", row, ignore.case = TRUE))
})

# Update the location column to "Hawaii" where the condition is TRUE
all_locations$location[hawaii_rows] <- "Hawaii"

# Our strains are named by CaeNDR isotype, so take each isotype's coordinates from its
# reference strain. Strains with no CaeNDR coordinates (VC20019, CB4852, PB306) get NA
# and are dropped below by filter(!is.na(location)).
isotype_locations <- all_locations %>%
  filter(as.logical(isotype_ref_strain)) %>%
  dplyr::select(strain = isotype, latitude, longitude, location)

all_strains_pool <- c()
for (i in 1:nrow(auc_avg_zscore_df)) {
  strain <- as.data.frame(auc_avg_zscore_df)[i, 1]
  if (strain %in% final_freezing_plan$Strain) {
    pool_assigned <- final_freezing_plan$pool[final_freezing_plan$Strain == strain]
  } else {
    pool_assigned <- "did_not_freeze"
  }
  all_strains_pool <- append(all_strains_pool, pool_assigned)
}
auc_avg_zscore_df$pool <- all_strains_pool

all_strains_pool <- c()
for (i in 1:nrow(regression_avg_zscore_df)) {
  strain <- as.data.frame(regression_avg_zscore_df)[i, 1]
  if (strain %in% final_freezing_plan$Strain) {
    pool_assigned <- final_freezing_plan$pool[final_freezing_plan$Strain == strain]
  } else {
    pool_assigned <- "did_not_freeze"
  }
  all_strains_pool <- append(all_strains_pool, pool_assigned)
}
regression_avg_zscore_df$pool <- all_strains_pool

# Start with the right columns, so filtering works even if no Dunn's test runs
empty_dunn <- data.frame(comparison = character(), Z = numeric(), p = numeric(),
                         p_adjusted = numeric(), pathogen = character(),
                         method = character())
dunn_df_sig_total <- empty_dunn   # significant comparisons only (for brackets)
dunn_df_total     <- empty_dunn   # ALL comparisons (for the supplementary table)
total_location_df <- data.frame()
kw_total <- data.frame()

# Collected across the loop for the supplementary tables (divergence figures)
div_stats_total <- data.frame()
div_norm_total  <- data.frame()
div_data_total  <- data.frame()

# Initialize the figure number counter starting at 10
fig_num <- 10

for (i in 2:nrow(conditions)) {
  each_condition <- conditions[i, 1]
  print(each_condition)
  
  auc_avg_zscore_df_condition <- auc_avg_zscore_df %>%
    filter(condition == each_condition)
  
  regression_avg_zscore_df_condition <- regression_avg_zscore_df %>%
    filter(condition == each_condition)
  
  print("Strains in our set but not in CENDR geography locations")
  print(setdiff(auc_avg_zscore_df_condition$strain, isotype_locations$strain))
  print(setdiff(regression_avg_zscore_df_condition$strain, isotype_locations$strain))
  
  print("Strains in our set but not in divergence paper:")
  print(setdiff(auc_avg_zscore_df_condition$strain, all_divergence$Isotype.reference.strain))
  print(setdiff(regression_avg_zscore_df_condition$strain, all_divergence$Isotype.reference.strain))
  
  auc_avg_zscore_with_location <- auc_avg_zscore_df_condition %>%
    left_join(isotype_locations,
              by = "strain") %>%
    filter(!is.na(average) & !is.na(location))
  auc_avg_zscore_with_location$method <- rep("AUC", nrow(auc_avg_zscore_with_location))
  
  regression_avg_zscore_with_location <- regression_avg_zscore_df_condition %>%
    left_join(isotype_locations,
              by = "strain") %>%
    filter(!is.na(average) & !is.na(location))
  regression_avg_zscore_with_location$method <- rep("regression", nrow(regression_avg_zscore_with_location))
  
  total_location_df <- rbind(total_location_df, auc_avg_zscore_with_location)
  total_location_df <- rbind(total_location_df, regression_avg_zscore_with_location)
  
  auc_kw_result <- kruskal.test(average ~ location, data = auc_avg_zscore_with_location)
  
  if (auc_kw_result$p.value < 0.05) {
    message("[all locations, exploratory] AUC Kruskal-Wallis p < 0.05: running Dunn's test. ",
            "Not the analysis reported in the paper - that one drops locations with fewer than ",
            "three strains (Asia, New Zealand) and lives in supp_fig8_reordered.R.")
    # altp = TRUE: two-sided p-values, so the p < 0.05 filter below is correct
    # kw/table/interpret = FALSE: compute silently. dunn.test() otherwise prints the
    # Kruskal-Wallis header, the full pairwise table and the FDR rule to the console,
    # which put an eight-location result in the run log next to the six-location one
    # the manuscript reports.
    dunn_result <- dunn.test(auc_avg_zscore_with_location$average, auc_avg_zscore_with_location$location,
                             method = "bh", altp = TRUE,
                             kw = FALSE, table = FALSE, interpret = FALSE)

    dunn_summary <- data.frame(
      comparison = dunn_result$comparisons,
      Z = dunn_result$Z,
      p = dunn_result$altP,
      p_adjusted = dunn_result$altP.adjusted
    )
    
    dunn_summary$pathogen <- rep(each_condition, nrow(dunn_summary))
    dunn_summary$method <- rep("AUC", nrow(dunn_summary))
    
    dunn_df_total <- rbind(dunn_df_total, dunn_summary)   # all comparisons
    
    # View only significant comparisons
    dunn_summary_sig <- dunn_summary %>%
      filter(p_adjusted < 0.05) %>%
      arrange(p_adjusted)
    
    dunn_df_sig_total <- rbind(dunn_df_sig_total, dunn_summary_sig)
    
  } else {
    message("[all locations, exploratory] AUC Kruskal-Wallis p >= 0.05: Dunn's test skipped.")
  }
  
  regression_kw_result <- kruskal.test(average ~ location, data = regression_avg_zscore_with_location)
  
  if (regression_kw_result$p.value < 0.05) {
    message("[all locations, exploratory] Regression Kruskal-Wallis p < 0.05: running Dunn's test. ",
            "Not the analysis reported in the paper - see supp_fig8_reordered.R.")
    # See the AUC block above for why kw/table/interpret are FALSE.
    dunn_result <- dunn.test(regression_avg_zscore_with_location$average, regression_avg_zscore_with_location$location,
                             method = "bh", altp = TRUE,
                             kw = FALSE, table = FALSE, interpret = FALSE)

    dunn_summary <- data.frame(
      comparison = dunn_result$comparisons,
      Z = dunn_result$Z,
      p = dunn_result$altP,
      p_adjusted = dunn_result$altP.adjusted
    )
    
    dunn_summary$pathogen <- rep(each_condition, nrow(dunn_summary))
    dunn_summary$method <- rep("regression", nrow(dunn_summary))
    
    dunn_df_total <- rbind(dunn_df_total, dunn_summary)   # all comparisons
    
    # View only significant comparisons
    dunn_summary_sig <- dunn_summary %>%
      filter(p_adjusted < 0.05) %>%
      arrange(p_adjusted)
    
    dunn_df_sig_total <- rbind(dunn_df_sig_total, dunn_summary_sig)
    
  } else {
    message("[all locations, exploratory] Regression Kruskal-Wallis p >= 0.05: Dunn's test skipped.")
  }
  
  kw_log <- data.frame(
    condition = each_condition,
    AUC_p = auc_kw_result$p.value,
    regression_p = regression_kw_result$p.value
  )
  
  kw_total <- rbind(kw_total, kw_log)
  
  AUC_merged_data <- auc_avg_zscore_with_location %>%
    left_join(all_divergence, by = c("strain" = "Isotype.reference.strain"))
  regression_merged_data <- regression_avg_zscore_with_location %>%
    left_join(all_divergence, by = c("strain" = "Isotype.reference.strain"))
  #CB4952 not in worldmap so not here
  
  print("Are 2 data frames identical?")
  print(identical(nrow(AUC_merged_data), nrow(regression_merged_data)))
  
  AUC_merged_data$method <- rep("AUC", nrow(auc_avg_zscore_with_location))
  regression_merged_data$method <- rep("regression", nrow(regression_avg_zscore_with_location))
  
  joint_coordinates_divergence <- rbind(AUC_merged_data, regression_merged_data)
  
  joint_coordinates_divergence$method <- factor(
    joint_coordinates_divergence$method,
    levels = c("AUC", "regression")
  )
  # [v3] per-condition world maps and divergence figures (old Supp. Figs. S10-S14) switched off;
  #      the divergence figure is now supp_fig9_reordered.R (one combined figure).
  
#v3#   # Plot with strain locations
#v3#   map_p <- ggplot() +
#v3#     geom_map(data = world_map, map = world_map,
#v3#              aes(map_id = region),
#v3#              fill = "white", color = "grey", size = 0.3) +
#v3#     geom_point(data = joint_coordinates_divergence,
#v3#                aes(x = longitude, y = latitude, fill = average, color = average),
#v3#                shape = 21, size = 1., stroke = 0.4) +
#v3#     scale_fill_gradient2(
#v3#       low = "blue", mid = "white", high = "red",
#v3#       midpoint = 0, limits = c(-10, 10),
#v3#       oob = scales::squish
#v3#     ) +
#v3#     scale_color_gradient2(
#v3#       low = "blue", mid = "white", high = "red",
#v3#       midpoint = 0, limits = c(-10, 10),
#v3#       oob = scales::squish
#v3#     ) +
#v3#     coord_cartesian(ylim = c(-50, 60)) +
#v3#     facet_wrap(~method) +
#v3#     theme_minimal() +
#v3#     theme(
#v3#       axis.title = element_blank(),
#v3#       axis.text = element_blank(),
#v3#       panel.grid = element_blank(),
#v3#       legend.position = "bottom",
#v3#       legend.title = element_text(size = 14),
#v3#       legend.text = element_text(size = 12),
#v3#       strip.text = element_text(size = 14, face = "bold"),
#v3#       plot.title = element_text(size = 18, face = "bold"),
#v3#       plot.subtitle = element_text(size = 14),
#v3#       panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
#v3#     ) +
#v3#     labs(title = "Geographic distributions of C. elegans wild isolates",
#v3#          subtitle = each_condition,
#v3#          fill = "Z-Score") +
#v3#     guides(fill = guide_colorbar(title = "Value (z-score)"), color = "none")
  
#v3#   ggsave(paste0("phenomip6_", each_condition, "_", "worldmap.pdf"), plot = map_p, units = 'mm', width = 500, height = 210)
  
#v3#   #correlation of z-scores with divergence
#v3#   long_data <- joint_coordinates_divergence %>%
#v3#     pivot_longer(
#v3#       cols = c(Hyper.divergent.genome..kb.,
#v3#                Fraction.hyper.divergent,
#v3#                Genome.wide.variants,
#v3#                Divergent.region.variants,
#v3#                Fraction.divergent.region.variants),
#v3#       names_to = "divergence_metric",
#v3#       values_to = "divergence_value"
#v3#     )
  
#v3#   long_data$divergence_metric <- factor(
#v3#     long_data$divergence_metric,
#v3#     levels = c(
#v3#       "Genome.wide.variants",
#v3#       "Hyper.divergent.genome..kb.",
#v3#       "Fraction.hyper.divergent",
#v3#       "Divergent.region.variants",
#v3#       "Fraction.divergent.region.variants"
#v3#     ),
#v3#     labels = c(
#v3#       "Genome-wide\nVariants",
#v3#       "Hyper-divergent\nGenome (kb)",
#v3#       "Fraction\nHyper-divergent",
#v3#       "Divergent Region\nVariants",
#v3#       "Fraction Divergent\nRegion Variants"
#v3#     )
#v3#   )
  
#v3#   long_data$method <- factor(
#v3#     long_data$method,
#v3#     levels = c("AUC", "regression")
#v3#   )
  
#v3#   r2_labels <- long_data %>%
#v3#     group_by(method, divergence_metric) %>%
#v3#     summarise(
#v3#       model = list(lm(average ~ divergence_value, data = cur_data())),
#v3#       .groups = "drop"
#v3#     ) %>%
#v3#     mutate(r2 = map_dbl(model, ~summary(.x)$r.squared)) %>%
#v3#     mutate(label = paste0("R² = ", round(r2, 2)))
  
#v3#   # ----------------------------------------------------------------------------
#v3#   # Supplementary tables for this condition (tagged with this figure's number)
#v3#   # ----------------------------------------------------------------------------
#v3#   div_data <- long_data %>%
#v3#     dplyr::filter(!is.na(divergence_value), !is.na(average))
  
#v3#   # Stats table: one row per facet (method x divergence metric)
#v3#   div_stats <- div_data %>%
#v3#     dplyr::group_by(method, divergence_metric) %>%
#v3#     dplyr::summarize(
#v3#       n            = dplyr::n(),
#v3#       r2           = summary(lm(average ~ divergence_value))$r.squared,  # = plot label
#v3#       pearson_r    = cor(divergence_value, average),
#v3#       pearson_p    = cor.test(divergence_value, average)$p.value,
#v3#       spearman_rho = cor(divergence_value, average, method = "spearman"),
#v3#       spearman_p   = suppressWarnings(
#v3#         cor.test(divergence_value, average, method = "spearman")$p.value),
#v3#       .groups = "drop"
#v3#     ) %>%
#v3#     dplyr::mutate(supp_fig = fig_num, condition = each_condition, .before = 1)
  
#v3#   # Normality of the regression residuals, per facet
#v3#   div_norm <- div_data %>%
#v3#     dplyr::group_by(method, divergence_metric) %>%
#v3#     dplyr::summarize(
#v3#       n         = dplyr::n(),
#v3#       shapiro_W = unname(safe_shapiro(resid(lm(average ~ divergence_value)))["W"]),
#v3#       shapiro_p = unname(safe_shapiro(resid(lm(average ~ divergence_value)))["p"]),
#v3#       .groups = "drop"
#v3#     ) %>%
#v3#     dplyr::mutate(supp_fig = fig_num, condition = each_condition, .before = 1)
  
#v3#   # Plotted data for the data workbook
#v3#   div_plot_data <- div_data %>%
#v3#     dplyr::select(strain, pool, location, method, average,
#v3#                   divergence_metric, divergence_value) %>%
#v3#     dplyr::mutate(supp_fig = fig_num, condition = each_condition, .before = 1)
  
#v3#   div_stats_total <- rbind(div_stats_total, div_stats)
#v3#   div_norm_total  <- rbind(div_norm_total,  div_norm)
#v3#   div_data_total  <- rbind(div_data_total,  div_plot_data)
  
#v3#   divergence_correlation_p <- ggplot(long_data, aes(x = divergence_value, y = average, color = pool)) +
#v3#     geom_point(alpha = 0.8, size = 1.5) +
#v3#     geom_smooth(method = "lm", se = FALSE, color = "red", linewidth = 0.5) +
#v3#     facet_grid(method ~ divergence_metric, scales = "free_x") +
#v3#     scale_color_manual(values = c("pool1" = "purple", "pool2" = "green", "pool3" = "orange", "control" = "pink")) +
#v3#     geom_text(
#v3#       data = r2_labels,
#v3#       aes(x = -Inf, y = Inf, label = label),
#v3#       hjust = -0.1, vjust = 1.5,
#v3#       inherit.aes = FALSE,
#v3#       size = 8 / .pt,
#v3#       color = "black"
#v3#     ) +
#v3#     labs(
#v3#       title = "Correlation of Divergence Metrics with Average Z-score",
#v3#       subtitle = each_condition,
#v3#       x = "Divergence Metric Value",
#v3#       y = "Value (z-score)",
#v3#       color = "Pool"
#v3#     ) +
#v3#     theme_bw(base_size = 8) +
#v3#     theme(
#v3#       legend.position = "bottom",
#v3#       axis.title = element_text(size = 8),
#v3#       axis.text.x = element_text(size = 6, angle = 45, hjust = 1),
#v3#       axis.text.y = element_text(size = 6),
#v3#       strip.text = element_text(size = 8, face = "bold"),
#v3#       plot.title = element_text(size = 8, face = "bold"),
#v3#       plot.subtitle = element_text(size = 8),
#v3#       legend.title = element_text(size = 8),
#v3#       legend.text = element_text(size = 6),
#v3#       panel.grid.minor = element_blank()
#v3#     )
  
#v3#   # Updated saving line using the figure number counter
#v3#   ggsave(paste0("supp_fig", fig_num, ".pdf"), plot = divergence_correlation_p, units = 'mm',
#v3#          width = 180, height = 220/2)
  
#v3#   # Increment the counter for the next condition (keep this AFTER the tables above)
#v3#   fig_num <- fig_num + 1
}

#v3# # ==============================================================================
#v3# # One data frame per divergence figure: stats_suppNN, normality_suppNN, data_suppNN
#v3# # ==============================================================================
#v3# # Line breaks in the facet labels look messy in Excel, so replace them with spaces
#v3# div_stats_total$divergence_metric <- gsub("\n", " ", div_stats_total$divergence_metric)
#v3# div_norm_total$divergence_metric  <- gsub("\n", " ", div_norm_total$divergence_metric)
#v3# div_data_total$divergence_metric  <- gsub("\n", " ", div_data_total$divergence_metric)

#v3# for (f in unique(div_stats_total$supp_fig)) {
#v3#   assign(paste0("stats_supp", f),     dplyr::filter(div_stats_total, supp_fig == f))
#v3#   assign(paste0("normality_supp", f), dplyr::filter(div_norm_total,  supp_fig == f))
#v3#   assign(paste0("data_supp", f),      dplyr::filter(div_data_total,  supp_fig == f))
#v3# }

#v3# # Which condition went into which figure
#v3# print(dplyr::distinct(div_stats_total, supp_fig, condition))

#v3# # Kruskal-Wallis results for every condition (Supp Fig 9)
#v3# kw_total

#The Kruskal-Wallis test indicated a significant difference in average z-scores among locations (p = 0.04).
#However, no individual pairwise comparisons reached statistical significance after adjustment for multiple testing,
#suggesting that differences may be subtle or distributed across multiple locations rather than driven by a few specific pairs.

total_location_df <- na.omit(total_location_df)

total_location_df <- total_location_df %>%
  filter(! condition == "MO")

#v3# dunn_df_sig_total

#v3# # 1. Prepare the significance data
#v3# sig_comparisons_regression <- dunn_df_sig_total %>%
#v3#   filter(pathogen == "PV", method == "regression") %>%
#v3#   separate(comparison, into = c("group1", "group2"), sep = " - ") %>%
#v3#   mutate(
#v3#     p.adj = p_adjusted,
#v3#     p.adj.signif = case_when(
#v3#       p.adj < 0.001 ~ "***",
#v3#       p.adj < 0.01 ~ "**",
#v3#       p.adj < 0.05 ~ "*",
#v3#       TRUE ~ "ns"
#v3#     ),
#v3#     condition = "PV",
#v3#     method = "regression"
#v3#   )

#v3# sig_comparisons <- sig_comparisons_regression

#v3# # 2. Calculate optimal y-positions
#v3# y_max <- max(total_location_df$average, na.rm = TRUE)
#v3# step_size <- 0.1 * y_max
#v3# sig_comparisons <- sig_comparisons %>%
#v3#   arrange(method, desc(p.adj)) %>%
#v3#   group_by(method) %>%  # separate brackets per facet row
#v3#   mutate(y.position = y_max * 1.1 + (row_number() * step_size)) %>%
#v3#   ungroup()

#v3# labelled_points <- total_location_df %>%
#v3#   filter(average > 25 | average < -25)  # Adjust threshold as needed

#v3# total_location_df$condition <- factor(
#v3#   total_location_df$condition,
#v3#   levels = c("M114", "M117", "M395", "PA", "PV")
#v3# )

#v3# total_location_df$method <- factor(
#v3#   total_location_df$method,
#v3#   levels = c("AUC", "regression")
#v3# )

#v3# sig_comparisons$method <- factor(
#v3#   sig_comparisons$method,
#v3#   levels = c("AUC", "regression")
#v3# )

#v3# # Only draw brackets if at least one comparison is significant;
#v3# # geom_bracket() errors on an empty data frame, and ggplot ignores NULL layers
#v3# bracket_layer <- if (nrow(sig_comparisons) > 0) {
#v3#   geom_bracket(
#v3#     data = sig_comparisons,
#v3#     aes(xmin = group1, xmax = group2, label = p.adj.signif, y.position = y.position),
#v3#     tip.length = 0.02,
#v3#     vjust = -0.2,
#v3#     inherit.aes = FALSE
#v3#   )
#v3# } else {
#v3#   NULL
#v3# }

#v3# # 3. Create the plot
#v3# location_p <- ggplot(total_location_df, aes(x = location, y = average)) +
#v3#   geom_boxplot(
#v3#     alpha = 0.7, width = 0.6, outlier.shape = NA, color = "black"
#v3#   ) +
#v3#   geom_jitter(
#v3#     aes(color = pool),
#v3#     width = 0.15, height = 0,
#v3#     alpha = 0.5, size = 1.5
#v3#   ) +
#v3#   geom_text_repel(
#v3#     data = labelled_points,
#v3#     aes(label = strain),
#v3#     size = 3,
#v3#     max.overlaps = 20
#v3#   ) +
#v3#   # Significance brackets (NULL when nothing is significant)
#v3#   bracket_layer +
#v3#   facet_grid(method ~ condition) +
#v3#   scale_color_manual(values = c(
#v3#     "pool1" = "purple",
#v3#     "pool2" = "green",
#v3#     "pool3" = "brown",
#v3#     "control" = "pink",
#v3#     "did_not_freeze" = "grey60"
#v3#   )) +
#v3#   labs(x = "Location", y = "Value (Z-score)", color = "Pool",
#v3#        title = "Geographic Variation in wild isolates phenotypes",
#v3#        subtitle = "Statistical comparison across wild isolate locations using Kruskal-Wallis and Dunn's post-hoc tests") +
#v3#   theme(
#v3#     axis.text.x = element_text(angle = 45, hjust = 1),
#v3#     legend.position = "bottom"
#v3#   ) +
#v3#   coord_cartesian(clip = "off")

#v3# ggsave("location_comparison.pdf", plot = location_p, units = 'mm', width = 297, height = 210)

#kruskal-wallis is like ANOVA but use rank sum, compares rank sums between every pair of groups
#because >3 groups, non normal data, unequal sample sizes
#dunn test to see which differ

#v3# #one world map
#v3# world_map <- map_data("world")

#v3# map <- ggplot() +
#v3#   geom_polygon(data = world_map,
#v3#                aes(x = long, y = lat, group = group),
#v3#                fill = "white",
#v3#                color = "grey70",
#v3#                linewidth = 0.2) +
#v3#   geom_point(data = joint_coordinates_divergence,
#v3#              aes(x = longitude, y = latitude, color = pool),
#v3#              size = 1.5,
#v3#              alpha = 0.8) +
#v3#   coord_cartesian(ylim = c(-50, 60)) +
#v3#   theme_void() +
#v3#   theme(legend.position = "bottom")

#v3# ggsave("world_map.pdf", plot = map, units = 'mm', width = 297, height = 130)
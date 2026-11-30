# supp_fig1.R  -  Supp. Fig. S1 (based on Aaron's male_04_plos_figure.R)
# Run through run_supp_fig1.R (after male_02_sequencing.R, male_03_generation_sensitivity.R and
# male_05_statistics.R). Panel C uses the same median-centred standardised differences as
# Figures 1-2 (male_00_common.R reproduces making_zscores.R exactly).
# male_04_plos_figure.R
# Three-panel figure on male frequency, sized for PLOS Genetics (full page width).
#   A  counted % males on every plate and generation        (pheno8_percent_males.csv),
#      with a "Mean" column and the generation tests of male_05_statistics.R
#   B  outcrossing signature (marker separation) vs % males (table from male_02_sequencing.R)
#   C  strain z-scores with and without generation 9        (table from male_03_generation_sensitivity.R)
# Run from the repository root after male_02_sequencing.R, male_03_generation_sensitivity.R
# and male_05_statistics.R.
#
# PLOS figure requirements met here: TIFF with LZW compression, 7.5 in wide (2250 px at
# 300 dpi; saved at 600 dpi), height below 8.75 in, Arial, all text 8-12 pt, file < 10 MB.
# Output: male_analysis/<fig_name>.tif and .pdf
source("male_00_common.R")

fig_name   <- "S1_Fig"     # PLOS file name: "S1_Fig" (supporting) or e.g. "Fig7" (main text)
# Size comes from figure_style.R: A and B share one row, C is the second (rows = 2).
FIG1_ROWS  <- 3
p_adjust   <- "p_holm"     # column used for the brackets in A: "p_holm" (family-wise) or "p_bh" (FDR)
fig_font   <- FIG_FONT     # figure_style.R ("" = device default)
pt <- function(points) points / ggplot2::.pt      # font size in points for geom_text()

plate_file <- file.path(out_dir, "male_stats_plate_level.csv")
z_file     <- file.path(out_dir, "male_zscores_by_generation_window.csv")
gen_file   <- file.path(out_dir, "male_stats_tests_generation.csv")
if (!all(file.exists(plate_file, z_file, gen_file)))
  stop("Run male_02_sequencing.R, male_03_generation_sensitivity.R and male_05_statistics.R first.")

theme_plos <- function() {
  theme_bw(base_size = 8, base_family = fig_font) +
    theme(text = element_text(colour = "black"),
          axis.title = element_text(size = 9), axis.text = element_text(size = 8, colour = "black"),
          strip.text = element_text(size = 9, face = "bold"),
          strip.background = element_rect(fill = "grey90"),
          legend.title = element_text(size = 9), legend.text = element_text(size = 8),
          legend.key.size = unit(3.5, "mm"), legend.margin = margin(0, 0, 0, 0),
          panel.grid.minor = element_blank(),
          plot.tag = element_text(size = 12, face = "bold"))
}
gen_levels <- c("G5", "G7", "G9")
rho <- function(x, y) cor(x, y, method = "spearman")

# ------------------------------------------------------------------------------
# A. Counted % males: every plate and generation
# ------------------------------------------------------------------------------
mA <- males %>% mutate(gen_lab = factor(gen_lab, levels = gen_levels),
                       cond_rev = factor(cond_s1, levels = rev(cond_levels)))
pA <- ggplot(mA, aes(gen_lab, cond_rev, fill = pct_male)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = pct_male, colour = pct_male > 18), size = pt(8), family = fig_font,
            show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  scale_fill_gradientn(colours = c("#FFFFFF", "#FEE8C8", "#FDBB84", "#E34A33", "#7F0000"),
                       values = scales::rescale(c(0, 5, 10, 20, 35)), limits = c(0, 35),
                       name = "Males (%)") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  facet_grid(. ~ pool_rep) +
  labs(x = "Generation", y = NULL) +
  theme_plos() +
  theme(panel.grid = element_blank(), panel.spacing.x = unit(1.2, "mm"),
        legend.position = "bottom", legend.key.width = unit(9, "mm"),
        legend.key.height = unit(2.5, "mm"), legend.title = element_text(vjust = 1))

# Mean over the six populations, with the generation tests of male_05_statistics.R:
#   brackets on top:    change between consecutive generations, all 42 plates
stars <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns"))))
gen_tests <- read.csv(gen_file) %>%
  filter(readout == "pct_male", plates == "All", comparison %in% c("G7 vs G5", "G9 vs G7")) %>%
  mutate(lab = stars(.data[[p_adjust]]),
         x_from = c(`G7 vs G5` = 1/6, `G9 vs G7` = 3/6)[comparison] + 0.035,   # column centres, npc
         x_to = x_from + 2/6 - 0.07)
# Brackets are drawn above the facet strip, in mm above the top of the panel, as grobs so
# that they do not change the axis scales.
bracket_grob <- function(x_from, x_to, lab, y_mm = 6.2) {
  y <- unit(1, "npc") + unit(y_mm, "mm")
  grid::grobTree(
    grid::polylineGrob(x = unit(c(x_from, x_from, x_to, x_to), "npc"),
                       y = grid::unit.c(y - unit(0.9, "mm"), y, y, y - unit(0.9, "mm")),
                       gp = grid::gpar(lwd = 0.8)),
    grid::textGrob(lab, x = unit((x_from + x_to) / 2, "npc"),
                   y = y + unit(ifelse(lab == "ns", 1.6, 0.9), "mm"),
                   gp = grid::gpar(fontsize = 8, fontfamily = fig_font)))
}
mMean <- mA %>% group_by(cond_s1, cond_rev, gen_lab, generation) %>%
  summarise(mean_male = mean(pct_male), .groups = "drop") %>%
  mutate(lab = round(mean_male))
pMean <- ggplot(mMean, aes(gen_lab, cond_rev, fill = mean_male)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = lab, colour = mean_male > 18), size = pt(8), family = fig_font,
            show.legend = FALSE) +
  lapply(seq_len(nrow(gen_tests)), function(i)
    annotation_custom(bracket_grob(gen_tests$x_from[i], gen_tests$x_to[i], gen_tests$lab[i]))) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  scale_fill_gradientn(colours = c("#FFFFFF", "#FEE8C8", "#FDBB84", "#E34A33", "#7F0000"),
                       values = scales::rescale(c(0, 5, 10, 20, 35)), limits = c(0, 35), guide = "none") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  facet_grid(. ~ "Mean") +
  labs(x = NULL, y = NULL) +
  theme_plos() +
  theme(panel.grid = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        plot.margin = margin(t = 5.5, r = 2, b = 2, l = 0, unit = "mm"))

# ------------------------------------------------------------------------------
# B. Marker separation (outcrossing signature) vs counted % males, one point per sample
# ------------------------------------------------------------------------------
plate_level <- read.csv(plate_file) %>% mutate(gen_lab = factor(gen_lab, levels = gen_levels))
lab_B <- sprintf("\u03c1 = %.2f (all pools)\n\u03c1 = %.2f (pool 3)",
                 rho(plate_level$pct_male, plate_level$median_excess),
                 with(subset(plate_level, pool == "pool3"), rho(pct_male, median_excess)))
pB <- ggplot(plate_level, aes(pct_male, median_excess)) +
  geom_point(aes(colour = pool_lab, shape = gen_lab), size = 1.6, alpha = 0.85) +
  annotate("text", x = 0, y = Inf, label = lab_B, hjust = 0, vjust = 1.3, size = pt(8),
           family = fig_font, lineheight = 1) +
  scale_colour_manual(values = pool_cols, name = NULL) +
  scale_shape_manual(values = c(G5 = 1, G7 = 17, G9 = 16), name = NULL) +
  labs(x = "Males (%)", y = expression("Marker separation (median over strains, " * log[2] * ")")) +
  theme_plos() +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"))

# ------------------------------------------------------------------------------
# C. Strain z-scores: all generations vs generation 9 excluded
# ------------------------------------------------------------------------------
z <- read.csv(z_file) %>%
  mutate(condition = factor(condition, levels = c("PA", "PV", "M395", "M114", "M117")),
         metric_lab = factor(recode(as.character(metric_lab),
                                   "AUC z-score" = "Standardised AUC difference",
                                   "Slope z-score" = "Standardised slope difference"),
                            levels = c("Standardised AUC difference", "Standardised slope difference")))
lab_C <- z %>% group_by(metric_lab, condition) %>%
  summarise(lab = sprintf("\u03c1 = %.2f", rho(z_full, z_no_G9)), .groups = "drop")
z_trans  <- scales::pseudo_log_trans(sigma = 3, base = 10)   # linear near 0, log in the tails
z_breaks <- c(-30, -10, 0, 10, 30)
pC <- ggplot(z, aes(z_full, z_no_G9)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey40") +
  geom_point(aes(colour = pool_lab), size = 0.8, alpha = 0.75) +
  geom_text(data = lab_C, aes(x = -Inf, y = Inf, label = lab), hjust = -0.1, vjust = 1.5,
            size = pt(8), family = fig_font) +
  scale_colour_manual(values = pool_cols, guide = "none") +
  scale_x_continuous(trans = z_trans, breaks = z_breaks) +
  scale_y_continuous(trans = z_trans, breaks = z_breaks) +
  facet_grid(metric_lab ~ condition, labeller = labeller(
    condition = as_labeller(c(PA   = "atop(italic('P. aeruginosa'), PA14)",
                              PV   = "atop(italic('P. vranovensis'), BIGb446)",
                              M395 = "atop(italic('P. canadensis'), MYb395)",
                              M114 = "atop(italic('P. poae'), MYb114)",
                              M117 = "atop(italic('P. poae'), MYb117)"), label_parsed),
    metric_lab = label_wrap_gen(width = 18))) +
  labs(x = "Standardised difference, generations 5, 7 and 9",
       y = "Standardised difference, generations 5 and 7 only") +
  theme_plos()

# ------------------------------------------------------------------------------
# Assemble and save
# ------------------------------------------------------------------------------
tag <- function(p, letter) p + labs(tag = letter)
fig <- (tag(pA, "A") + pMean + tag(pB, "B") + plot_layout(widths = c(6, 1.05, 3.6))) / tag(pC, "C") +
  plot_layout(heights = c(1, 1.2)) &
  theme(plot.tag = element_text(size = 10, face = "plain", family = fig_font))   # same letters as the other figures

# PDF in the project folder, like the other figures. For a PLOS submission a TIFF can be made with
# tiff(..., res = 600, compression = "lzw", type = "cairo", bg = "white"); print(fig); dev.off()
save_figure(fig, "supp_fig1.pdf", rows = FIG1_ROWS)

# Numbers quoted in the legend
print(as.data.frame(gen_tests[, c("comparison", "n_plates", "n_increase", "n_decrease", "p", "p_holm")]))
cat(sprintf("B: %d samples; rho all = %.2f; pool 3 (%d samples) = %.2f\n", nrow(plate_level),
            rho(plate_level$pct_male, plate_level$median_excess), sum(plate_level$pool == "pool3"),
            with(subset(plate_level, pool == "pool3"), rho(pct_male, median_excess))))
cat("B: testable strains per sample, median (range):", median(plate_level$n_testable),
    paste0("(", min(plate_level$n_testable), "-", max(plate_level$n_testable), ")"), "\n")
cat("C: strains per panel by pool:", paste(table(z$pool[z$metric == "auc" & z$condition == "PA"]), collapse = " / "), "\n")
print(as.data.frame(lab_C))

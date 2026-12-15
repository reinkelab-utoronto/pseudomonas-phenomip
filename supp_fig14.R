# Supp. Fig. S14 (previously s14). Object names (e.g. for supp_data.R) are unchanged for now.
library(tidyverse)
library(patchwork)
library(DescTools)

# ==============================================================================
# 0. Shared Plot Styling (same as Figure 6)
# ==============================================================================
my_plot_theme <- theme_bw(base_size = 8) +
  theme(
    legend.position = "bottom",
    plot.title      = element_text(size = 8, face = "plain", hjust = 0),
    axis.title      = element_text(size = 8),
    axis.text       = element_text(size = 6),
    strip.text      = element_text(size = 8, face = "bold"),
    legend.title    = element_text(size = 8),
    legend.text     = element_text(size = 6),
    legend.key.size = unit(3, "mm"),
    plot.margin     = margin(5, 5, 5, 5)
  )


# ==============================================================================
# 1. Helpers
# ==============================================================================

# Read one CSV (one column per strain) into long format, keeping column order
read_fish <- function(file) {
  wide <- readr::read_csv(file, show_col_types = FALSE)   # handles the BOM
  wide %>%
    pivot_longer(everything(), names_to = "strain", values_to = "value") %>%
    filter(!is.na(value)) %>%
    mutate(strain = factor(strain, levels = names(wide)))
}

stars_from_p <- function(p) {
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

# Binomial mixed model of every strain vs N2 (fitted in binomial_model_panels.R).
# The plotted means are checked against the data the model used.
if (!exists("binomial_p")) source("binomial_model_panels.R")
binomial_vs_N2 <- function(d, figure, model_measure) {
  m <- d %>%
    filter(strain != "N2") %>%
    group_by(strain) %>%
    summarise(mean = mean(value), .groups = "drop") %>%
    mutate(strain = as.character(strain))
  tibble(strain = m$strain,
         p_adj  = binomial_p(figure, model_measure, m$strain, m$mean)) %>%
    mutate(label = stars_from_p(p_adj))
}

# x-axis labels: italicise the gene name in pmk-1(km25)
strain_labels <- function(x) {
  lab <- ifelse(x == "pmk-1(km25)",
                'italic("pmk-1")*"(km25)"',
                paste0('"', x, '"'))
  parse(text = lab)
}

# Highest point or SD bar in one dataset
panel_top <- function(d) {
  summ <- d %>%
    group_by(strain) %>%
    summarise(mean = mean(value), sd = sd(value), .groups = "drop")
  max(c(d$value, summ$mean + replace_na(summ$sd, 0)))
}

# One panel: replicate points, mean +/- SD, brackets vs N2 from the binomial mixed model
# top = where the brackets start; pass the same value to every panel
# to give them a shared y-axis
#   y_breaks = tick positions on the y-axis (default: chosen automatically)
fish_panel <- function(d, y_label, figure, model_measure, title = NULL, top = panel_top(d),
                       n_brackets = NULL, y_breaks = waiver()) {
  sig <- binomial_vs_N2(d, figure, model_measure)
  print(sig)   # p-values in the console for the figure legend
  
  summ <- d %>%
    group_by(strain) %>%
    summarise(mean = mean(value), sd = sd(value), .groups = "drop")
  
  # Stack brackets above the top, nearest strain lowest
  if (is.null(n_brackets)) n_brackets <- nrow(sig)
  step <- top * 0.10
  sig  <- sig %>%
    mutate(strain = factor(strain, levels = levels(d$strain))) %>%
    arrange(strain) %>%
    mutate(y = top + step * row_number())
  tip <- step * 0.2   # bracket tip length, same in every panel
  
  ggplot(d, aes(x = strain, y = value)) +
    geom_jitter(width = 0.15, height = 0, size = 0.8, alpha = 0.6, color = "gray50") +
    geom_errorbar(data = summ, inherit.aes = FALSE,
                  aes(x = strain, ymin = pmax(mean - sd, 0), ymax = mean + sd),
                  width = 0, color = "gray20", linewidth = 0.35) +
    geom_point(data = summ, inherit.aes = FALSE,
               aes(x = strain, y = mean), size = 1.5, color = "black") +
    # Brackets: horizontal bar from N2 to each strain, with short end tips
    geom_segment(data = sig, inherit.aes = FALSE,
                 aes(x = 1, xend = as.numeric(strain), y = y, yend = y),
                 linewidth = 0.3) +
    geom_segment(data = sig, inherit.aes = FALSE,
                 aes(x = 1, xend = 1, y = y, yend = y - tip),
                 linewidth = 0.3) +
    geom_segment(data = sig, inherit.aes = FALSE,
                 aes(x = as.numeric(strain), xend = as.numeric(strain),
                     y = y, yend = y - tip),
                 linewidth = 0.3) +
    geom_text(data = sig, inherit.aes = FALSE,
              aes(x = (1 + as.numeric(strain)) / 2, y = y, label = label),
              vjust = ifelse(sig$label == "ns", -0.4, 0.2), size = 2.3) +
    scale_x_discrete(labels = strain_labels) +
    scale_y_continuous(limits = c(0, top + step * (n_brackets + 1.5)),
                       breaks = y_breaks,
                       expand = expansion(mult = c(0, 0))) +
    labs(title = title, x = NULL, y = y_label) +
    my_plot_theme +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1))
}

# ==============================================================================
# 2. Load Data and Build Panels
# ==============================================================================
embryo <- read_fish("JU2610_wild_isolates_canddiategenetest_avg_embryo.csv")   # <-- EDIT path if needed
gravid <- read_fish("JU2610_wild_isolates_canddiategenetest_gravid.csv")       # <-- EDIT path if needed

# Axis titles as in Figure 5; each panel keeps its own y-axis scale
s14a <- fish_panel(embryo, "Average normalised embryo number", "Fig S14A", "normalised embryo number")
# % gravid: ticks stop at 100 so the space for the brackets doesn't read as >100%
s14b <- fish_panel(gravid, "% gravid", "Fig S14B", "% gravid", y_breaks = seq(0, 100, 25))

# ==============================================================================
# 3. Patchwork Assembly
# ==============================================================================
supp_fig14 <- s14a + s14b +
  plot_layout(ncol = 2) +
  plot_annotation(
    tag_levels = 'A',
    theme = theme(plot.tag = element_text(size = 10, face = "plain"))
  ) &
  theme(plot.tag = element_text(size = 10, face = "plain"))

supp_fig14   # view in RStudio

ggsave("supp_fig14.pdf",
       plot   = supp_fig14,
       width  = 180,
       height = 220/3,
       units  = "mm",
       device = cairo_pdf)

# ==============================================================================
# 4. Stats tables + supplementary data
# ==============================================================================
panels_s14 <- list(Embryo = embryo, Gravid = gravid)

# Shapiro-Wilk that returns NA instead of erroring (n < 3, or all values identical)
safe_shapiro <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3 || length(x) > 5000 || sd(x) == 0) return(c(W = NA_real_, p = NA_real_))
  t <- shapiro.test(x)
  c(W = unname(t$statistic), p = t$p.value)
}

# Stats table: descriptives (match the plotted mean +/- SD) + Dunnett vs N2
fish_stats <- function(d, panel) {
  desc <- d %>%
    group_by(strain) %>%
    summarise(n = n(), mean = mean(value), sd = sd(value),
              median = median(value), .groups = "drop") %>%
    mutate(strain = as.character(strain))
  
  # Binomial mixed model, from the same fit that gives the figure its asterisks.
  dun_df <- binomial_full(figure  = if (panel == "Embryo") "Fig S14A" else "Fig S14B",
                          measure = if (panel == "Embryo") "normalised embryo number" else "% gravid",
                          suffix  = "N2", strains = d$strain) %>%
    rename(strain = name)
  
  desc %>%
    left_join(dun_df, by = "strain") %>%   # N2 row gets NA comparison columns
    mutate(measure = panel, .before = 1)
}

# Normality: Shapiro-Wilk per strain + on the pooled ANOVA residuals
fish_normality <- function(d, panel) {
  per_strain <- d %>%
    group_by(strain) %>%
    summarise(n         = n(),
              shapiro_W = unname(safe_shapiro(value)["W"]),
              shapiro_p = unname(safe_shapiro(value)["p"]),
              .groups = "drop") %>%
    mutate(strain = as.character(strain))
  
  res <- safe_shapiro(residuals(aov(value ~ strain, data = d)))
  pooled <- tibble(strain = "All strains (ANOVA residuals)", n = nrow(d),
                   shapiro_W = unname(res["W"]), shapiro_p = unname(res["p"]))
  
  bind_rows(per_strain, pooled) %>% mutate(measure = panel, .before = 1)
}

# Levene's test (median-centred) for equal variances across strains
fish_levene <- function(d, panel) {
  lev <- DescTools::LeveneTest(value ~ strain, data = d)
  tibble(measure  = panel,
         F_value  = lev[1, "F value"],
         df1      = lev[1, "Df"],
         df2      = lev[2, "Df"],
         levene_p = lev[1, "Pr(>F)"])
}

stats_s14     <- bind_rows(imap(panels_s14, fish_stats))
normality_s14 <- bind_rows(imap(panels_s14, fish_normality))
levene_s14    <- bind_rows(imap(panels_s14, fish_levene))

stats_s14
normality_s14
levene_s14

# Supplementary data: every replicate value plotted (same layout as fig5de$raw)
panels_s14_raw <- list("A: Average normalised embryo number" = embryo,
                       "B: % gravid"                  = gravid)

data_s14 <- bind_rows(imap(panels_s14_raw, ~ .x %>%
                             arrange(strain) %>%
                             mutate(strain = as.character(strain), panel = .y, .before = 1)))

data_s14

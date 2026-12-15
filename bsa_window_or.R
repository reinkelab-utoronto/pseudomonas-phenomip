# Log10 odds ratios for the bulk segregant figures (Supp. Figs S13, S16, S19, panels B and D).
#
# The odds ratio is calculated from read counts summed over all sites in a sliding
# window, not site by site. A per-site ratio is undefined when a sample has no reads
# for one allele; summing first avoids that without replacing 0 or 1 by a constant.
#
# Sites with unusually high depth are removed first. In a sum each site counts in
# proportion to its depth, and the deepest sites (clusters in repeats) do not follow
# the allele-frequency change around them. Measured over the six populations in the
# run of 2026-12-11, the cap removes 2-6% of sites holding 17-37% of the reads; the
# per-population figures are printed by cap_depth() below. These are higher than the
# 2-4% / 20-40% estimated before biallelic_snv() was added, because the cap is now
# applied to a site set the indel filter has already thinned.

# Restrict to biallelic SNVs on the nuclear chromosomes, the same filter the QTL
# mapping applies (BSA_all_populations.R: nchar(REF) == 1 & nchar(ALT) == 1).
# Note on placement: the figure scripts call this at step B, before the allele
# frequencies are calculated, so it applies to the GAM panels (A and C) as well as
# the odds-ratio panels (B and D). That is deliberate: the Methods state that indels,
# multi-allelic sites and mitochondrial variants were excluded from the bulk segregant
# analysis as a whole, not from the odds ratios alone.
# <POP>_allele_depths.tsv carries no REF/ALT columns, so they are read from the
# companion <POP>_allele_depths_columns.tsv and matched on chromosome and position.
# Without this, indels stay in and a multi-allelic site is silently truncated to its
# first two counts by separate(..., sep = ","), rather than being removed.
# If the companion file is missing the data are returned unchanged, with a warning,
# so the omission is visible rather than silent.
biallelic_snv <- function(d, depths_file) {
  f <- sub("_allele_depths\\.tsv$", "_allele_depths_columns.tsv", depths_file)
  if (!file.exists(f)) {
    warning("biallelic_snv(): ", f, " not found; indels and multi-allelic sites kept")
    return(d)
  }
  ra <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE,
                   colClasses = "character")
  names(ra) <- sub("^#", "", names(ra))
  keep   <- paste(ra$CHROM, as.integer(ra$POS))[nchar(ra$REF) == 1 & nchar(ra$ALT) == 1]
  before <- nrow(d)
  d <- d[paste(d$chrom, as.integer(d$pos)) %in% keep, ]
  message(sprintf("  biallelic SNVs: %d of %d sites kept (%.1f%% removed)",
                  nrow(d), before, 100 * (before - nrow(d)) / max(before, 1)))
  d
}

# Remove sites whose depth exceeds k x the sample median in any sample.
#   samples: column prefixes; REF and ALT counts are in <prefix>_r and <prefix>_a
cap_depth <- function(d, samples, k = 3) {
  dp  <- do.call(cbind, lapply(samples, function(s)
           d[[paste0(s, "_r")]] + d[[paste0(s, "_a")]]))
  lim <- k * apply(dp, 2, median)
  ok  <- apply(sweep(dp, 2, lim, "<="), 1, all)
  # Report what the cap removes. The dropped sites are a small share of all sites
  # but hold a large share of the reads, which is the point of the filter and the
  # figure quoted in the Methods.
  message(sprintf("  depth cap: %d -> %d sites (%.1f%% removed, holding %.1f%% of reads)",
                  nrow(d), sum(ok), 100 * mean(!ok),
                  100 * sum(dp[!ok, , drop = FALSE]) / sum(dp)))
  d[ok, ]
}

# Log10 odds ratio (infected / control) of the REF (N2) allele in sliding windows.
#   d            data frame with chrom, pos (bp) and the count columns
#   infected     column prefix of the infected sample
#   control      column prefix of its uninfected control
#   window, step in bp
#   min_sites    windows with fewer sites are dropped
window_log10_or <- function(d, infected, control,
                            window = 1e6, step = 1e5, min_sites = 20) {
  cols <- paste0(rep(c(infected, control), each = 2), c("_r", "_a"))
  out <- lapply(split(d, d$chrom, drop = TRUE), function(x) {
    x <- x[order(x$pos), ]
    centres <- seq(min(x$pos), max(x$pos), by = step)
    first <- findInterval(centres - window / 2, x$pos, left.open = TRUE)  # sites before the window
    last  <- findInterval(centres + window / 2, x$pos)                    # last site inside it
    tot <- lapply(cols, function(col) { z <- c(0, cumsum(x[[col]])); z[last + 1] - z[first + 1] })
    res <- data.frame(chrom = x$chrom[1], pos_Mb = centres / 1e6, n_sites = last - first,
                      log10_OR = log10((tot[[1]] / tot[[2]]) / (tot[[3]] / tot[[4]])))
    res[res$n_sites >= min_sites & is.finite(res$log10_OR), ]
  })
  do.call(rbind, out)
}

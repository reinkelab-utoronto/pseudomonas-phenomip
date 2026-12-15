# ==============================================================================
# binomial_model.R
#
# Binomial mixed model for "events out of a total" measured once per strain per
# replicate, with every strain compared with a control strain.
#
#   % gravid         events = gravid worms,            total = worms scored
#   embryo number    events = embryos on the pathogen, total = embryos on the pathogen
#                    + embryos on the control food (same strain, same replicate).
#                    The odds events / (total - events) are the normalised embryo number.
#
# Model:   logit(p) = strain + replicate effect,   events ~ Binomial(total, p)
#          glmer(cbind(events, total - events) ~ 0 + strain + (1 | obs), family = binomial)
#          "obs" is one strain in one replicate, so the random effect is the
#          replicate-to-replicate variation on the log-odds scale.
#
# Tests:   each strain against the control, adjusted for the number of strains tested
#          (single-step, Dunnett-type).
#   p            small-sample Wald test: covariance x N / (N - groups), multivariate t
#                with N - groups df (N = number of replicate values in the panel)
#   p_bootstrap  parametric bootstrap of the same statistics (if bootstrap > 0)
#
# Nothing in this file is specific to one data set. Needs lme4 and mvtnorm.
# ==============================================================================

suppressPackageStartupMessages({ library(lme4); library(mvtnorm) })

# ---- contrasts of every group against the control ----------------------------
.contrast_matrix <- function(groups, control) {
  i0 <- match(control, groups); others <- setdiff(seq_along(groups), i0)
  K <- matrix(0, length(others), length(groups), dimnames = list(groups[others], groups))
  K[cbind(seq_along(others), others)] <- 1; K[, i0] <- -1
  K
}

.dunnett_p <- function(tval, C, df) {
  vapply(abs(tval), function(q) {
    if (length(tval) == 1) return(2 * pt(-q, df))
    max(0, 1 - pmvt(lower = rep(-q, length(tval)), upper = rep(q, length(tval)), df = df, corr = C,
                    algorithm = GenzBretz(maxpts = 100000, abseps = 1e-5))[1])
  }, numeric(1))
}

.dunnett_crit <- function(C, df, level = 0.95) {
  if (nrow(C) == 1) return(qt(1 - (1 - level) / 2, df))
  mvtnorm::qmvt(level, tail = "both.tails", df = df, corr = C,
                algorithm = GenzBretz(maxpts = 100000, abseps = 1e-5))$quantile
}

.fit_binomial_mixed <- function(d) {
  glmer(cbind(events, total - events) ~ 0 + strain + offset(off) + (1 | obs), data = d, family = binomial,
        nAGQ = 25, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5)))
}

# ---- main function ------------------------------------------------------------
# data      one row per strain per replicate, with columns strain, events, total
#           (and optionally off, an offset on the log-odds scale)
# control   name of the control strain
# bootstrap number of parametric bootstrap samples (0 = none)
# Returns one row per tested strain.
binomial_vs_control <- function(data, control, bootstrap = 0, cores = 1, seed = 1) {
  d <- data.frame(strain = factor(as.character(data$strain)), events = data$events, total = data$total,
                  off = if (is.null(data$off)) 0 else data$off)
  if (!control %in% levels(d$strain)) stop("control strain '", control, "' not found")
  if (any(d$events < 0 | d$events > d$total)) stop("events must lie between 0 and total")
  d$obs <- factor(seq_len(nrow(d)))
  groups <- levels(d$strain); N <- nrow(d); k <- length(groups); df <- N - k
  if (df < 1) stop("need more replicate values than strains")
  ev <- tapply(d$events, d$strain, sum); tt <- tapply(d$total, d$strain, sum)
  if (any(ev == 0 | ev == tt))
    stop("no estimate possible for ", paste(groups[ev == 0 | ev == tt], collapse = ", "),
         ": events are 0 (or equal to the total) in every replicate. Leave such a strain out and report it separately.")
  K <- .contrast_matrix(groups, control)

  fit <- suppressMessages(.fit_binomial_mixed(d))
  beta <- fixef(fit); V <- as.matrix(vcov(fit))
  est <- drop(K %*% beta); VK <- K %*% V %*% t(K); se <- sqrt(diag(VK))
  se_adj <- se * sqrt(N / df)                       # small-sample correction
  out <- data.frame(strain = rownames(K), control = control,
                    n = as.integer(table(d$strain)[rownames(K)]), n_control = as.integer(table(d$strain)[control]),
                    log_ratio = est, ratio = exp(est), se = se_adj, t = est / se_adj, df = df,
                    p = .dunnett_p(est / se_adj, cov2cor(VK), df),
                    replicate_sd = sqrt(as.numeric(VarCorr(fit)$obs)), row.names = NULL)
  # Simultaneous 95% interval, from the same multivariate-t reference distribution as
  # the adjusted p-values, so an interval excludes 1 exactly when its p is below 0.05.
  crit     <- .dunnett_crit(cov2cor(VK), df)
  out$lwr  <- exp(est - crit * se_adj)
  out$upr  <- exp(est + crit * se_adj)

  if (bootstrap > 0) {
    sigma <- out$replicate_sd[1]; eta <- drop(model.matrix(~ 0 + strain, d) %*% beta) + d$off
    t_obs <- abs(est / se)
    one <- function(b) {
      set.seed(seed + b)
      d$events <- rbinom(N, d$total, plogis(eta + rnorm(N, 0, sigma)))
      tot_g <- tapply(d$events, d$strain, sum); max_g <- tapply(d$total, d$strain, sum)
      if (any(tot_g == 0 | tot_g == max_g)) return(rep(NA_real_, nrow(K)))   # a strain at 0% or 100%: no estimate
      f <- tryCatch(suppressWarnings(suppressMessages(.fit_binomial_mixed(d))), error = function(e) NULL)
      if (is.null(f)) return(rep(NA_real_, nrow(K)))
      e <- drop(K %*% fixef(f)); s <- sqrt(diag(K %*% as.matrix(vcov(f)) %*% t(K)))
      abs((e - est) / s)                              # studentised deviation from the value simulated from
    }
    tb <- do.call(rbind, parallel::mclapply(seq_len(bootstrap), one, mc.cores = cores))
    ok <- stats::complete.cases(tb); tb <- tb[ok, , drop = FALSE]; mx <- apply(tb, 1, max)
    out$p_bootstrap <- vapply(t_obs, function(q) (1 + sum(mx >= q)) / (length(mx) + 1), numeric(1))
    out$bootstrap_samples <- sum(ok)
  }
  out
}

# ---- current test, for comparison: Dunnett on the replicate values ------------
dunnett_vs_control <- function(value, strain, control) {
  strain <- factor(as.character(strain)); groups <- levels(strain)
  fit <- lm(value ~ 0 + strain); K <- .contrast_matrix(groups, control)
  est <- drop(K %*% coef(fit)); VK <- K %*% vcov(fit) %*% t(K); se <- sqrt(diag(VK))
  data.frame(strain = rownames(K), diff = est, p = .dunnett_p(est / se, cov2cor(VK), df.residual(fit)), row.names = NULL)
}

# ---- data helpers ---------------------------------------------------------------
# Per-worm embryo counts (columns exp.name, strain, bacteria, date, embryo.count) ->
# one row per strain per replicate.
embryo_counts <- function(file, pathogen, control_food = "E. coli OP50") {
  d <- read.csv(file, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM", check.names = FALSE)
  d$replicate <- paste0(d$date, ifelse(grepl("-R[0-9]+$", d$exp.name), sub(".*(-R[0-9]+)$", "\\1", d$exp.name), ""))
  agg <- function(b) {
    x <- d[d$bacteria == b, ]
    if (nrow(x) == 0) stop("no rows for '", b, "' in ", file)
    a <- aggregate(x$embryo.count, list(strain = x$strain, replicate = x$replicate), function(v) c(sum = sum(v), n = length(v)))
    data.frame(strain = a$strain, replicate = a$replicate, sum = a$x[, "sum"], n = a$x[, "n"])
  }
  m <- merge(agg(pathogen), agg(control_food), by = c("strain", "replicate"), suffixes = c("_p", "_c"))
  data.frame(strain = m$strain, replicate = m$replicate,
             events = m$sum_p, total = m$sum_p + m$sum_c,
             off = log(m$n_p / m$n_c),                          # allows for unequal numbers of worms
             value = (m$sum_p / m$n_p) / (m$sum_c / m$n_c))     # normalised embryo number, as plotted
}

# % gravid -> one row per strain per replicate, from the recorded counts.
# gravid_counts_long.csv is written by make_gravid_files.R straight from
# percent_gravid_raw.xlsx, with columns
#   experiment, date, bacteria, strain, gravid, scored, percent
# The counts are used as they stand: the number of worms scored per replicate is
# not always 100 (it ranges from 27 to 127), and a binomial model weights each
# replicate by it, so reconstructing counts from a rounded percentage would both
# lose that weighting and move the values.
GRAVID_LONG_FILE <- "gravid_counts_long.csv"

gravid_counts <- function(experiment, pathogen, keep = NULL, file = GRAVID_LONG_FILE) {
  if (!file.exists(file))
    stop("Gravid counts not found: ", file, "\n  Run make_gravid_files.R first.")
  d <- read.csv(file, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM", check.names = FALSE)
  d <- d[d$experiment == experiment & d$bacteria == pathogen, ]
  if (nrow(d) == 0)
    stop("No gravid counts for experiment '", experiment, "', pathogen '", pathogen,
         "' in ", file, "\n  Experiments present: ",
         paste(unique(read.csv(file)$experiment), collapse = ", "))
  if (!is.null(keep)) {
    missing <- setdiff(keep, d$strain)
    if (length(missing) > 0)
      stop(experiment, ": strain(s) not in ", file, ": ", paste(missing, collapse = ", "))
    d <- d[d$strain %in% keep, ]
  }
  data.frame(strain = d$strain, replicate = as.character(d$date),
             events = d$gravid, total = d$scored,
             value  = 100 * d$gravid / d$scored)   # % gravid, as plotted
}

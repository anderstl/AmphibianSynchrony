## =============================================================================
## tail_bounds_sensitivity.R -- does the "no tail dependence" conclusion depend
## on using the lower and upper halves of the copula?
##
## Re-runs the sum_taildep test (Walter et al. 2022) at several symmetric
## cutoffs: lower = c(0, b), upper = c(1 - b, 1). All cutoffs are tested
## against the SAME surrogate datasets, so differences among rows reflect the
## cutoff, not surrogate noise.
##
## Requires tail_functions.R (version with lower_bounds / upper_bounds).
## =============================================================================

source("code/tail_functions.R")

#' @param dat     SITE x YEAR matrix (as used by tail_matrices); NAs allowed
#' @param cutoffs window widths b; 0.5 reproduces the original halves
#' @param n_surr  number of surrogate datasets
#' @param null    "ncsurrog": Gaussian copula with each pond's OBSERVED values
#'                  re-assigned by rank (ncsurrog_r), so marginals, zeros and
#'                  ties match the data. Recommended here, because tied zeros
#'                  shift ranks in the lower window and a tie-free null does
#'                  not reproduce that.
#'                "gaussian": the tie-free normal surrogates of
#'                  surrogate_tail_test(), for comparison with the draft.
#' @param seed    RNG seed
#' @return data.frame, one row per cutoff
tail_bounds_sensitivity <- function(dat, cutoffs = c(0.5, 0.4, 0.3, 0.25, 0.2),
                                    n_surr = 999,
                                    null = c("ncsurrog", "gaussian"),
                                    seed = NULL, verbose = TRUE) {
  null <- match.arg(null)
  if (!is.null(seed)) set.seed(seed)
  if (any(cutoffs <= 0 | cutoffs > 0.5)) stop("cutoffs must be in (0, 0.5]")
  ut <- upper.tri(diag(nrow(dat)))
  
  tds <- lapply(cutoffs, function(b) make_tail_dep(c(0, b), c(1 - b, 1)))
  
  # observed
  obs <- lapply(tds, function(td) tail_matrices(dat, td))
  obs_sum <- vapply(obs, function(o) tail_stats(o$upper, o$lower)[["sum_taildep"]],
                    numeric(1))
  
  # surrogates: one set, reused for every cutoff
  if (null == "ncsurrog") {
    arr <- ncsurrog_r(t(dat), n_surr)                # years x sites x n_surr
    get_surr <- function(s) { z <- t(arr[, , s]); dimnames(z) <- dimnames(dat); z }
  } else {
    R <- 2 * sin(pi * cor(t(dat), method = "spearman",
                          use = "pairwise.complete.obs") / 6)
    R[is.na(R)] <- 0; diag(R) <- 1
    if (min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) < 1e-8)
      R <- nearest_corr(R)
    get_surr <- function(s) {
      z <- t(MASS::mvrnorm(ncol(dat), rep(0, nrow(dat)), R))
      dimnames(z) <- dimnames(dat); z
    }
  }
  
  surr_sum <- matrix(NA_real_, n_surr, length(cutoffs))
  for (s in seq_len(n_surr)) {
    z <- get_surr(s)
    for (k in seq_along(cutoffs)) {
      m <- tail_matrices(z, tds[[k]])
      surr_sum[s, k] <- tail_stats(m$upper, m$lower)[["sum_taildep"]]
    }
    if (verbose && s %% 100 == 0) message("surrogate ", s, " of ", n_surr)
  }
  
  # two-sided p: is observed sum_taildep further from the surrogate centre
  # than expected? Also one-sided p for lower-tail dominance (negative sum).
  data.frame(
    lower_window   = sprintf("0-%.2f", cutoffs),
    upper_window   = sprintf("%.2f-1", 1 - cutoffs),
    sum_taildep    = obs_sum,
    surr_median    = apply(surr_sum, 2, median),
    surr_q025      = apply(surr_sum, 2, quantile, 0.025),
    surr_q975      = apply(surr_sum, 2, quantile, 0.975),
    p_two_sided    = vapply(seq_along(cutoffs), function(k) {
      d <- abs(surr_sum[, k] - median(surr_sum[, k]))
      (sum(d >= abs(obs_sum[k] - median(surr_sum[, k]))) + 1) / (n_surr + 1)
    }, numeric(1)),
    p_lower_dominant = vapply(seq_along(cutoffs), function(k)
      (sum(surr_sum[, k] <= obs_sum[k]) + 1) / (n_surr + 1), numeric(1)),
    # share of off-diagonal pairs with an exact 0 in a window: high values
    # mean little information per pair at that cutoff
    zero_lower     = vapply(obs, function(o) mean(o$lower[ut] == 0, na.rm = TRUE), numeric(1)),
    zero_upper     = vapply(obs, function(o) mean(o$upper[ut] == 0, na.rm = TRUE), numeric(1))
  )
}

## ---- Use ---------------------------------------------------------------------
## dat: the same SITE x YEAR matrix the draft's tail analysis uses.
## Start with n_surr = 99 to check timing, then 999.
##
## res <- tail_bounds_sensitivity(dat, n_surr = 999, null = "ncsurrog", seed = 1)
## res_g <- tail_bounds_sensitivity(dat, n_surr = 999, null = "gaussian", seed = 1)
## print(res, digits = 3); print(res_g, digits = 3)
##
## Reading it: sum_taildep < 0 means lower-tail (crash) dominance. The 0.50 row
## should be close to the draft's result. If p_lower_dominant drops below 0.05
## as the window narrows, the "no tail dependence" conclusion depends on the
## halves. Treat rows with zero_lower or zero_upper above ~0.5 with caution.
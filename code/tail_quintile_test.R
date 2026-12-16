# tail_sync_test.R  (version 2: ponds with missing years are kept)
# Own-quintile test for synchronized extremes (e.g., synchronized crashes).
#
# For each pond, flag the years in that pond's own lower (or upper) tail,
# ranking the pond only among the years it was actually counted. Then compute,
# for each year, the share of ponds flagged among the ponds counted that year.
# The null circularly shifts each pond's whole series (flags AND gaps) by a
# random amount, which keeps each pond's number of flagged years, its gap
# pattern, and its temporal clustering, but breaks alignment among ponds. The
# test statistic is the largest yearly share; per-year p-values compare each
# year's share with the null distribution of that maximum, so they are
# already corrected for looking at every year.
#
# Input: numeric matrix, ponds in rows, years in columns (the wsyn layout),
# years as column names. NA = not counted. Do NOT impute before using this.
# Years to exclude (e.g., 2014) can be passed in `exclude`.
# Ponds counted in fewer than `min_years` retained years are dropped.
# Years with fewer than `min_ponds` ponds counted get no share (NA) in both the
# observed data and every null draw, so a thinly surveyed year cannot drive
# the maximum.

# ---- Data preparation ----------------------------------------------------

prep_tail_matrix <- function(m, exclude = NULL, min_years = 10) {
  m <- as.matrix(m)
  if (is.null(colnames(m))) stop("Columns must be named by year.")
  if (!is.null(exclude)) m <- m[, !colnames(m) %in% as.character(exclude),
                                drop = FALSE]
  m <- m[, colSums(!is.na(m)) > 0, drop = FALSE]
  n_obs <- rowSums(!is.na(m))
  bad <- n_obs < min_years
  if (any(bad)) {
    message("Dropping ", sum(bad), " pond(s) counted in fewer than ",
            min_years, " years: ", paste(rownames(m)[bad], collapse = ", "))
    m <- m[!bad, , drop = FALSE]
  }
  if (any(is.na(m)))
    message(sum(rowSums(is.na(m)) > 0), " pond(s) have missing years; each is ",
            "ranked within its counted years (", sum(is.na(m)),
            " pond-years missing).")
  m
}

# ---- Flagging ------------------------------------------------------------

#' Flag the tail years of one pond's series, ranking only counted years.
#' @param x numeric vector (one pond); NA = not counted, returned as NA
#' @param prob tail proportion (0.2 = quintile); k = round(prob * n counted)
#' @param tail "lower" or "upper"
#' @param ties how to treat values tied at the cutoff:
#'   "inclusive" flags every year at or beyond the k-th most extreme value
#'     (can flag more than k years, e.g. when several years are zero);
#'   "random" breaks ties at random, so exactly k years are flagged;
#'   "exclusive" flags only years strictly beyond the cutoff value
#'     (can flag fewer than k years).
#' @return logical vector, same length as x, NA where x is NA
flag_tail <- function(x, prob = 0.2, tail = c("lower", "upper"),
                      ties = c("inclusive", "random", "exclusive")) {
  tail <- match.arg(tail)
  ties <- match.arg(ties)
  out <- rep(NA, length(x))
  ok <- !is.na(x)
  xo <- x[ok]
  if (tail == "upper") xo <- -xo
  n <- length(xo)
  k <- max(1L, round(prob * n))
  if (ties == "random") {
    f <- rank(xo, ties.method = "random") <= k
  } else {
    sx <- sort(xo)
    if (ties == "inclusive") {
      f <- xo <= sx[k]
    } else {
      # exclusive: flag only years strictly more extreme than the (k+1)-th
      # value, so exactly k are flagged when nothing ties across the boundary
      f <- if (k >= n) rep(TRUE, n) else xo < sx[k + 1]
    }
  }
  out[ok] <- f
  out
}

#' Flag matrix for all ponds (ponds x years); NA where not counted.
flag_matrix <- function(m, prob = 0.2, tail = "lower", ties = "inclusive") {
  f <- t(apply(m, 1, flag_tail, prob = prob, tail = tail, ties = ties))
  dimnames(f) <- dimnames(m)
  f
}

#' Share of counted ponds flagged in each year; NA if < min_ponds counted.
year_shares <- function(f, min_ponds = 5) {
  s <- colMeans(f, na.rm = TRUE)
  s[colSums(!is.na(f)) < min_ponds] <- NA
  s
}

# ---- Null ----------------------------------------------------------------

circ_shift <- function(v, s) {
  n <- length(v)
  if (s %% n == 0) return(v)
  v[((seq_len(n) - 1 + s) %% n) + 1]
}

#' Shift each row of f by its own amount in sh (gaps move with the series).
shift_rows <- function(f, sh) {
  out <- f
  for (j in seq_len(nrow(f))) out[j, ] <- circ_shift(f[j, ], sh[j])
  out
}

# ---- Main test ----------------------------------------------------------

#' Test for synchronized extremes in one tail.
#' @param m ponds x years matrix of counts (NA = not counted; do not impute)
#' @param exclude years (column names) to drop before flagging, e.g. "2014"
#' @param prob tail proportion
#' @param tail "lower" or "upper"
#' @param ties see flag_tail()
#' @param nsim number of null draws
#' @param n_tiebreak if ties = "random", number of random tie-breaks averaged
#'   for the observed shares (the null redraws ties in every simulation)
#' @param min_years ponds counted in fewer retained years are dropped
#' @param min_ponds years with fewer ponds counted get no share
#' @param seed RNG seed
#' @return list with per-year table, null maxima, max-test p, and settings
quintile_sync_test <- function(m, exclude = NULL, prob = 0.2,
                           tail = c("lower", "upper"),
                           ties = c("inclusive", "random", "exclusive"),
                           nsim = 9999, n_tiebreak = 200,
                           min_years = 10, min_ponds = 5, seed = NULL) {
  tail <- match.arg(tail)
  ties <- match.arg(ties)
  if (!is.null(seed)) set.seed(seed)
  m <- prep_tail_matrix(m, exclude, min_years)
  np <- nrow(m); ny <- ncol(m)
  n_counted <- colSums(!is.na(m))
  
  # observed flags and shares
  if (ties == "random") {
    reps <- replicate(n_tiebreak,
                      year_shares(flag_matrix(m, prob, tail, ties), min_ponds))
    share <- rowMeans(reps)
    flags <- flag_matrix(m, prob, tail, ties) # one draw, for counts per pond
  } else {
    flags <- flag_matrix(m, prob, tail, ties)
    share <- year_shares(flags, min_ponds)
  }
  names(share) <- colnames(m)
  
  # null distribution of the maximum yearly share
  null_max <- numeric(nsim)
  for (i in seq_len(nsim)) {
    f <- if (ties == "random") flag_matrix(m, prob, tail, ties) else flags
    shifted <- shift_rows(f, sample.int(ny, np, replace = TRUE) - 1)
    null_max[i] <- max(year_shares(shifted, min_ponds), na.rm = TRUE)
  }
  
  obs_max <- max(share, na.rm = TRUE)
  p_max <- (sum(null_max >= obs_max - 1e-12) + 1) / (nsim + 1)
  p_year <- vapply(share, function(s) if (is.na(s)) NA_real_ else
    (sum(null_max >= s - 1e-12) + 1) / (nsim + 1), numeric(1))
  
  per_year <- data.frame(
    year = as.integer(colnames(m)),
    total_counted = colSums(m, na.rm = TRUE),
    n_counted = n_counted,
    n_flagged = round(share * n_counted, 2),
    share = share,
    p_familywise = p_year,
    row.names = NULL
  )
  
  flags_per_pond <- rowSums(flags, na.rm = TRUE)
  k_pond <- pmax(1L, round(prob * rowSums(!is.na(m))))
  if (ties != "random" && any(flags_per_pond != k_pond)) {
    message(sum(flags_per_pond != k_pond), " of ", np, " ponds have a flag ",
            "count other than their nominal k because of ties (", ties,
            " rule).")
  }
  
  structure(list(
    per_year = per_year,
    null_max = null_max,
    null_q95 = unname(quantile(null_max, 0.95)),
    obs_max = obs_max,
    year_max = per_year$year[which.max(share)],
    p_max = p_max,
    flags = flags,
    flags_per_pond = flags_per_pond,
    k_per_pond = k_pond,
    settings = list(prob = prob, tail = tail, ties = ties, nsim = nsim,
                    n_tiebreak = if (ties == "random") n_tiebreak else NA,
                    n_ponds = np, n_years = ny, min_years = min_years,
                    min_ponds = min_ponds, n_missing = sum(is.na(m)),
                    excluded = exclude)
  ), class = "tail_sync")
}

print.quintile_sync <- function(x, ...) {
  s <- x$settings
  cat(sprintf("Own-%s-tail synchrony test (%s %g%%, ties = %s)\n",
              s$tail, s$tail, 100 * s$prob, s$ties))
  cat(sprintf("%d ponds x %d years (%d pond-years not counted); k per pond %s\n",
              s$n_ponds, s$n_years, s$n_missing,
              paste(sort(unique(x$k_per_pond)), collapse = "/")))
  cat(sprintf("Max share = %.0f%% in %d; null 95th pct of max = %.0f%%; p = %.4f\n",
              100 * x$obs_max, x$year_max, 100 * x$null_q95, x$p_max))
  cat(sprintf("Mean yearly share = %.0f%% (nominal %.0f%%)\n",
              100 * mean(x$per_year$share, na.rm = TRUE), 100 * s$prob))
  sig <- x$per_year[!is.na(x$per_year$share) & x$per_year$share > x$null_q95, ]
  if (nrow(sig)) {
    cat("Years above the null 95th percentile:\n")
    print(transform(sig, share = sprintf("%.0f%%", 100 * share)),
          row.names = FALSE)
  }
  invisible(x)
}

# ---- Both tails and sensitivity -----------------------------------------

#' Run lower and upper tails across a grid of cutoffs and tie rules.
quintile_sync_grid <- function(m, exclude = NULL, probs = c(0.1, 0.2, 0.25),
                           ties = c("inclusive", "random", "exclusive"),
                           nsim = 2999, seed = 1, ...) {
  out <- list()
  for (tl in c("lower", "upper")) for (p in probs) for (tr in ties) {
    r <- quintile_sync_test(m, exclude = exclude, prob = p, tail = tl, ties = tr,
                        nsim = nsim, seed = seed, ...)
    out[[length(out) + 1]] <- data.frame(
      tail = tl, prob = p, ties = tr,
      mean_share = mean(r$per_year$share, na.rm = TRUE),
      max_share = r$obs_max, year_max = r$year_max,
      null_q95 = r$null_q95, p_max = r$p_max,
      years_above_q95 = paste(r$per_year$year[!is.na(r$per_year$share) &
                                                r$per_year$share > r$null_q95],
                              collapse = ", "))
  }
  do.call(rbind, out)
}

# ---- Asymmetry: are crashes more synchronized than booms? ---------------

#' Test whether lower-tail synchrony exceeds upper-tail synchrony.
#'
#' Each pond's lower- and upper-tail flag series (with its gaps) are shifted
#' by the SAME random amount in the null, so the null keeps each pond's own
#' pattern of good, bad, and uncounted years and breaks only the alignment
#' among ponds. The statistic is lower minus upper, so it is positive when
#' crashes are more synchronized than booms.
#'
#' Two statistics are returned:
#'   "max"  - largest yearly share (lower) minus largest yearly share (upper);
#'            sensitive to a single extreme year, as in the one-tail test.
#'   "disp" - variance of yearly shares (lower) minus variance (upper);
#'            measures how clumped flags are across ALL years, so it is less
#'            dominated by one event.
#' Use ties = "random" (default here) so both tails have exactly k flags per
#' pond; with "inclusive", zero ties give the lower tail extra flags and tilt
#' the comparison toward asymmetry.
#'
#' @param alternative "greater" (lower > upper, one-sided) or "two.sided"
#' @return list with observed statistics, null draws, p-values, and settings
quintile_asym_test <- function(m, exclude = NULL, prob = 0.2,
                           ties = c("random", "inclusive", "exclusive"),
                           alternative = c("greater", "two.sided"),
                           nsim = 9999, n_tiebreak = 200,
                           min_years = 10, min_ponds = 5, seed = NULL) {
  ties <- match.arg(ties)
  alternative <- match.arg(alternative)
  if (!is.null(seed)) set.seed(seed)
  m <- prep_tail_matrix(m, exclude, min_years)
  np <- nrow(m); ny <- ncol(m)
  
  vr <- function(s) { s <- s[!is.na(s)]; mean((s - mean(s))^2) }
  stats_from <- function(fl, fu) {
    sl <- year_shares(fl, min_ponds); su <- year_shares(fu, min_ponds)
    c(max = max(sl, na.rm = TRUE) - max(su, na.rm = TRUE),
      disp = vr(sl) - vr(su),
      max_lower = max(sl, na.rm = TRUE), max_upper = max(su, na.rm = TRUE))
  }
  draw_flags <- function() list(
    lower = flag_matrix(m, prob, "lower", ties),
    upper = flag_matrix(m, prob, "upper", ties))
  
  # observed (averaged over tie-breaks if random)
  if (ties == "random") {
    obs_all <- replicate(n_tiebreak, {
      f <- draw_flags(); stats_from(f$lower, f$upper)
    })
    obs <- rowMeans(obs_all)
  } else {
    f0 <- draw_flags()
    obs <- stats_from(f0$lower, f0$upper)
  }
  
  # null: same circular shift for a pond's lower and upper series
  null <- matrix(NA_real_, nsim, 4, dimnames = list(NULL, names(obs)))
  fixed <- if (ties != "random") f0 else NULL
  for (i in seq_len(nsim)) {
    f <- if (is.null(fixed)) draw_flags() else fixed
    sh <- sample.int(ny, np, replace = TRUE) - 1
    null[i, ] <- stats_from(shift_rows(f$lower, sh), shift_rows(f$upper, sh))
  }
  
  pval <- function(o, nd) {
    if (alternative == "greater") (sum(nd >= o - 1e-12) + 1) / (nsim + 1)
    else (sum(abs(nd) >= abs(o) - 1e-12) + 1) / (nsim + 1)
  }
  structure(list(
    observed = obs,
    p = c(max = pval(obs["max"], null[, "max"]),
          disp = pval(obs["disp"], null[, "disp"])),
    null = null,
    settings = list(prob = prob, ties = ties, alternative = alternative,
                    nsim = nsim,
                    n_tiebreak = if (ties == "random") n_tiebreak else NA,
                    n_ponds = np, n_years = ny, min_years = min_years,
                    min_ponds = min_ponds, n_missing = sum(is.na(m)),
                    excluded = exclude)
  ), class = "tail_asym")
}

print.quintile_asym <- function(x, ...) {
  s <- x$settings; o <- x$observed
  cat(sprintf("Tail asymmetry test (%g%% tails, ties = %s, %s)\n",
              100 * s$prob, s$ties, s$alternative))
  cat(sprintf("%d ponds x %d years (%d pond-years not counted), %d null draws\n",
              s$n_ponds, s$n_years, s$n_missing, s$nsim))
  cat(sprintf("Max share: lower %.0f%%, upper %.0f%%, difference %+.0f points, p = %.4f\n",
              100 * o["max_lower"], 100 * o["max_upper"], 100 * o["max"],
              x$p["max"]))
  cat(sprintf("Dispersion of yearly shares: lower - upper = %+.4f, p = %.4f\n",
              o["disp"], x$p["disp"]))
  invisible(x)
}

# ---- Figure 2B-style plot -----------------------------------------------

#' Plot lower-tail shares (down, red) and upper-tail shares (up, blue)
#' with the null 95th percentiles of the yearly maximum (dashed).
#' @param lower,upper tail_sync objects from tail_sync_test()
#' @param show_years optional vector of all years to draw (gaps for excluded)
plot_quintile_sync <- function(lower, upper, show_years = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Needs ggplot2.")
  d <- rbind(
    data.frame(year = lower$per_year$year, share = -lower$per_year$share,
               tail = "Bottom tail"),
    data.frame(year = upper$per_year$year, share = upper$per_year$share,
               tail = "Top tail"))
  d <- d[!is.na(d$share), ]
  ref <- data.frame(y = c(-lower$null_q95, upper$null_q95))
  g <- ggplot2::ggplot(d, ggplot2::aes(year, share, fill = tail)) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3) +
    ggplot2::geom_hline(data = ref, ggplot2::aes(yintercept = y),
                        linetype = "dashed", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = c("Bottom tail" = "#C0392B",
                                          "Top tail" = "#2E6DB4")) +
    ggplot2::scale_y_continuous(
      labels = function(v) paste0(abs(round(100 * v)), "%"),
      limits = c(-1, 1)) +
    ggplot2::labs(x = NULL, fill = NULL,
                  y = sprintf("Share of counted ponds in own %s%% tail",
                              round(100 * lower$settings$prob))) +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "top")
  if (!is.null(show_years))
    g <- g + ggplot2::scale_x_continuous(breaks = show_years[show_years %% 2 == 0],
                                         limits = range(show_years) + c(-0.5, 0.5))
  g
}

# ---- Example ------------------------------------------------------------
# m: ponds x years matrix of RAW or cleaned counts with NA where a pond was
# not counted (e.g. tail_dat from the pipeline, or the un-imputed counts),
# columns named "2006".."2026". Do not impute.
#
# lo <- quintile_sync_test(m, exclude = "2014", tail = "lower", ties = "random", seed = 20261214)
# hi <- quintile_sync_test(m, exclude = "2014", tail = "upper", ties = "random", seed = 20261214)
# lo; hi
# lo$per_year                       # per-year shares, ponds counted, p-values
# plot_quintile_sync(lo, hi, show_years = 2006:2026)
# quintile_sync_grid(m, exclude = "2014")  # cutoffs x tie rules, both tails
# quintile_asym_test(m, exclude = "2014", seed = 20261214)   # crashes vs booms
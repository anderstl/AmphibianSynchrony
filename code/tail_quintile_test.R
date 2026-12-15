# tail_sync_test.R
# Own-quintile test for synchronized extremes (e.g., synchronized crashes).
#
# For each pond, flag the years in that pond's own lower (or upper) tail,
# then compute the share of ponds flagged in each year. The null circularly
# shifts each pond's flag series by a random amount, which keeps each pond's
# number of flagged years and their temporal clustering but breaks alignment
# among ponds. The test statistic is the largest yearly share; per-year
# p-values compare each year's share with the null distribution of that
# maximum, so they are already corrected for looking at every year.
#
# Input: a numeric matrix with ponds in rows and years in columns
# (the wsyn layout), with years as column names. Years to exclude
# (e.g., 2014) can be passed in `exclude` or set to NA for every pond.
# Ponds with any NA in the retained years are dropped with a message.

# ---- Flagging ------------------------------------------------------------

#' Flag the tail years of one pond's series.
#' @param x numeric vector (one pond, retained years only, no NA)
#' @param prob tail proportion (0.2 = quintile)
#' @param tail "lower" or "upper"
#' @param ties how to treat values tied at the cutoff:
#'   "inclusive" flags every year at or beyond the k-th most extreme value
#'     (can flag more than k years, e.g. when several years are zero);
#'   "random" breaks ties at random, so exactly k years are flagged;
#'   "exclusive" flags only years strictly beyond the cutoff value
#'     (can flag fewer than k years).
#' @return logical vector, same length as x
flag_tail <- function(x, prob = 0.2, tail = c("lower", "upper"),
                      ties = c("inclusive", "random", "exclusive")) {
  tail <- match.arg(tail)
  ties <- match.arg(ties)
  if (tail == "upper") x <- -x
  n <- length(x)
  k <- max(1L, round(prob * n))
  if (ties == "random") {
    r <- rank(x, ties.method = "random")
    return(r <= k)
  }
  sx <- sort(x)
  if (ties == "inclusive") return(x <= sx[k])
  # exclusive: flag only years strictly more extreme than the (k+1)-th value,
  # so exactly k years are flagged when nothing ties across the boundary
  if (k >= n) return(rep(TRUE, n))
  x < sx[k + 1]
}

#' Flag matrix for all ponds (ponds x years).
flag_matrix <- function(m, prob = 0.2, tail = "lower", ties = "inclusive") {
  f <- t(apply(m, 1, flag_tail, prob = prob, tail = tail, ties = ties))
  dimnames(f) <- dimnames(m)
  f
}

# ---- Null ----------------------------------------------------------------

circ_shift <- function(v, s) {
  n <- length(v)
  if (s %% n == 0) return(v)
  v[((seq_len(n) - 1 + s) %% n) + 1]
}

# ---- Main test ----------------------------------------------------------

#' Test for synchronized extremes in one tail.
#' @param m ponds x years matrix of counts
#' @param exclude years (column names) to drop before flagging, e.g. "2014"
#' @param prob tail proportion
#' @param tail "lower" or "upper"
#' @param ties see flag_tail()
#' @param nsim number of null draws
#' @param n_tiebreak if ties = "random", number of random tie-breaks averaged
#'   for the observed shares (the null redraws ties in every simulation)
#' @param seed RNG seed
#' @return list with per-year table, null maxima, max-test p, and settings
tail_quintile_test <- function(m, exclude = NULL, prob = 0.2,
                           tail = c("lower", "upper"),
                           ties = c("inclusive", "random", "exclusive"),
                           nsim = 9999, n_tiebreak = 200, seed = NULL) {
  tail <- match.arg(tail)
  ties <- match.arg(ties)
  if (!is.null(seed)) set.seed(seed)
  m <- as.matrix(m)
  if (is.null(colnames(m))) stop("Columns must be named by year.")
  if (!is.null(exclude)) m <- m[, !colnames(m) %in% as.character(exclude),
                                drop = FALSE]
  # drop years that are NA for every pond, then ponds with any NA
  m <- m[, colSums(!is.na(m)) > 0, drop = FALSE]
  bad <- rowSums(is.na(m)) > 0
  if (any(bad)) {
    message("Dropping ", sum(bad), " pond(s) with missing years: ",
            paste(rownames(m)[bad], collapse = ", "))
    m <- m[!bad, , drop = FALSE]
  }
  np <- nrow(m); ny <- ncol(m)
  k <- max(1L, round(prob * ny))
  
  # observed flags and shares
  if (ties == "random") {
    reps <- replicate(n_tiebreak,
                      colMeans(flag_matrix(m, prob, tail, ties)))
    share <- rowMeans(reps)
    flags <- flag_matrix(m, prob, tail, ties) # one draw, for counts per pond
  } else {
    flags <- flag_matrix(m, prob, tail, ties)
    share <- colMeans(flags)
  }
  names(share) <- colnames(m)
  
  # null distribution of the maximum yearly share
  null_max <- numeric(nsim)
  for (i in seq_len(nsim)) {
    f <- if (ties == "random") flag_matrix(m, prob, tail, ties) else flags
    shifted <- t(apply(f, 1, function(v) circ_shift(v, sample.int(ny, 1) - 1)))
    null_max[i] <- max(colMeans(shifted))
  }
  
  obs_max <- max(share)
  p_max <- (sum(null_max >= obs_max - 1e-12) + 1) / (nsim + 1)
  p_year <- vapply(share, function(s) (sum(null_max >= s - 1e-12) + 1) /
                     (nsim + 1), numeric(1))
  
  per_year <- data.frame(
    year = as.integer(colnames(m)),
    total = colSums(m),
    n_flagged = round(share * np, 2),
    share = share,
    p_familywise = p_year,
    row.names = NULL
  )
  
  flags_per_pond <- rowSums(flags)
  if (ties != "random" && any(flags_per_pond != k)) {
    message(sum(flags_per_pond != k), " of ", np, " ponds have a flag count ",
            "other than k = ", k, " because of ties (", ties, " rule). ",
            "Flags per pond range ", min(flags_per_pond), "-",
            max(flags_per_pond), ".")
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
    settings = list(prob = prob, tail = tail, ties = ties, nsim = nsim,
                    k = k, n_ponds = np, n_years = ny,
                    excluded = exclude)
  ), class = "tail_sync")
}

print.tail_sync <- function(x, ...) {
  s <- x$settings
  cat(sprintf("Own-%s-tail synchrony test (%s %g%%, ties = %s)\n",
              s$tail, s$tail, 100 * s$prob, s$ties))
  cat(sprintf("%d ponds x %d years; k = %d flagged years per pond nominal\n",
              s$n_ponds, s$n_years, s$k))
  cat(sprintf("Max share = %.0f%% in %d; null 95th pct of max = %.0f%%; p = %.4f\n",
              100 * x$obs_max, x$year_max, 100 * x$null_q95, x$p_max))
  cat(sprintf("Mean yearly share = %.0f%% (nominal %.0f%%)\n",
              100 * mean(x$per_year$share), 100 * s$prob))
  sig <- x$per_year[x$per_year$share > x$null_q95, ]
  if (nrow(sig)) {
    cat("Years above the null 95th percentile:\n")
    print(transform(sig, share = sprintf("%.0f%%", 100 * share)),
          row.names = FALSE)
  }
  invisible(x)
}

# ---- Both tails and sensitivity -----------------------------------------

#' Run lower and upper tails across a grid of cutoffs and tie rules.
tail_quintile_grid <- function(m, exclude = NULL, probs = c(0.1, 0.2, 0.25),
                           ties = c("inclusive", "random", "exclusive"),
                           nsim = 2999, seed = 1, ...) {
  out <- list()
  for (tl in c("lower", "upper")) for (p in probs) for (tr in ties) {
    r <- tail_quintile_test(m, exclude = exclude, prob = p, tail = tl, ties = tr,
                        nsim = nsim, seed = seed, ...)
    out[[length(out) + 1]] <- data.frame(
      tail = tl, prob = p, ties = tr,
      mean_share = mean(r$per_year$share),
      max_share = r$obs_max, year_max = r$year_max,
      null_q95 = r$null_q95, p_max = r$p_max,
      years_above_q95 = paste(r$per_year$year[r$per_year$share > r$null_q95],
                              collapse = ", "))
  }
  do.call(rbind, out)
}

# ---- Asymmetry: are crashes more synchronized than booms? ---------------

#' Test whether lower-tail synchrony exceeds upper-tail synchrony.
#'
#' Each pond's lower- and upper-tail flag series are shifted by the SAME
#' random amount in the null, so the null keeps each pond's own pattern of
#' good and bad years and breaks only the alignment among ponds. The
#' statistic is lower minus upper, so it is positive when crashes are more
#' synchronized than booms.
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
                           nsim = 9999, n_tiebreak = 200, seed = NULL) {
  ties <- match.arg(ties)
  alternative <- match.arg(alternative)
  if (!is.null(seed)) set.seed(seed)
  m <- as.matrix(m)
  if (is.null(colnames(m))) stop("Columns must be named by year.")
  if (!is.null(exclude)) m <- m[, !colnames(m) %in% as.character(exclude),
                                drop = FALSE]
  m <- m[, colSums(!is.na(m)) > 0, drop = FALSE]
  bad <- rowSums(is.na(m)) > 0
  if (any(bad)) {
    message("Dropping ", sum(bad), " pond(s) with missing years: ",
            paste(rownames(m)[bad], collapse = ", "))
    m <- m[!bad, , drop = FALSE]
  }
  np <- nrow(m); ny <- ncol(m)
  
  stats_from <- function(fl, fu) {
    sl <- colMeans(fl); su <- colMeans(fu)
    c(max = max(sl) - max(su),
      disp = mean((sl - mean(sl))^2) - mean((su - mean(su))^2),
      max_lower = max(sl), max_upper = max(su))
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
    fl <- t(vapply(seq_len(np), function(j) circ_shift(f$lower[j, ], sh[j]),
                   logical(ny)))
    fu <- t(vapply(seq_len(np), function(j) circ_shift(f$upper[j, ], sh[j]),
                   logical(ny)))
    null[i, ] <- stats_from(fl, fu)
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
                    nsim = nsim, n_ponds = np, n_years = ny,
                    excluded = exclude)
  ), class = "tail_asym")
}

print.quintile_asym <- function(x, ...) {
  s <- x$settings; o <- x$observed
  cat(sprintf("Tail asymmetry test (%g%% tails, ties = %s, %s)\n",
              100 * s$prob, s$ties, s$alternative))
  cat(sprintf("%d ponds x %d years, %d null draws\n",
              s$n_ponds, s$n_years, s$nsim))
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
                  y = sprintf("Share of ponds in own %s%% tail",
                              round(100 * lower$settings$prob))) +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "top")
  if (!is.null(show_years))
    g <- g + ggplot2::scale_x_continuous(breaks = show_years[show_years %% 2 == 0],
                                         limits = range(show_years) + c(-0.5, 0.5))
  g
}

# ---- Example ------------------------------------------------------------
# m: ponds x years matrix of egg-mass counts for the 18 complete-census ponds,
# columns named "2006".."2026".
#
# lo <- tail_sync_test(m, exclude = "2014", tail = "lower", seed = 20261214)
# hi <- tail_sync_test(m, exclude = "2014", tail = "upper", seed = 20261214)
# lo; hi
# lo$per_year                       # per-year shares and familywise p-values
# plot_tail_sync(lo, hi, show_years = 2006:2026)
# tail_sync_grid(m, exclude = "2014")  # cutoffs x tie rules, both tails
# tail_asym_test(m, exclude = "2014", seed = 20261214)   # crashes vs booms
# tail_asym_test(m, exclude = "2014", ties = "inclusive", seed = 20261214)
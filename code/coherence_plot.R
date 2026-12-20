plotmag_gg <- function(object, sigthresh = c(0.95, 0.99), bandprows = "all",
                       base_size = 11) {
  ts     <- wsyn::get_timescales(object)
  coher  <- wsyn::get_coher(object)
  sig    <- wsyn::get_signif(object)
  bandp  <- wsyn::get_bandp(object)
  x      <- log(1 / ts)
  
  df <- data.frame(x = x, coher = Mod(coher))
  has_sig <- !any(is.na(sig))
  rg <- range(df$coher, na.rm = TRUE)
  
  p <- ggplot(df, aes(x = x))
  
  # surrogate quantile lines + signif coherence
  if (has_sig) {
    qs <- apply(Mod(sig$scoher), 2, stats::quantile, probs = sigthresh, na.rm = TRUE)
    if (length(sigthresh) == 1) qs <- matrix(qs, nrow = 1)
    qdf <- do.call(rbind, lapply(seq_len(nrow(qs)), function(i)
      data.frame(x = x, value = qs[i, ], q = factor(sigthresh[i]))))
    df$sigcoher <- Mod(sig$coher)
    rg <- range(c(df$coher, df$sigcoher, qs), na.rm = TRUE)
    
    p <- p +
      geom_line(data = qdf, aes(y = value, group = q), colour = "black") +
      geom_line(data = df, aes(y = sigcoher), colour = "red", linetype = "dashed")
  }
  
  p <- p + geom_line(data = df, aes(y = coher), colour = "red")
  
  # band brackets and p-values (same layout logic as plotmag.coh)
  if (has_sig && !any(is.na(bandp))) {
    if (!identical(bandprows, "all")) bandp <- bandp[bandprows, , drop = FALSE]
    nb  <- nrow(bandp)
    prc <- 0.15
    drg <- diff(rg)
    top <- rg[2] + nb * prc * drg
    
    segs <- list(); labs <- list()
    for (i in seq_len(nb)) {
      b1 <- max(unname(bandp[i, 1]), min(ts))
      b2 <- min(unname(bandp[i, 2]), max(ts))
      pv <- unname(bandp[i, 3])
      htl <- top - (i - 1/4 - 0.1) * prc * drg
      wwd <- 0.07 * prc * drg
      htt <- top - (i - 1.2/2 - 0.1) * prc * drg
      xb  <- log(1 / c(b1, b2))
      segs[[i]] <- data.frame(
        x    = c(xb[1], xb[1], xb[2]),
        xend = c(xb[2], xb[1], xb[2]),
        y    = c(htl, htl - wwd, htl - wwd),
        yend = c(htl, htl + wwd, htl + wwd))
      labs[[i]] <- data.frame(x = mean(xb), y = htt,
                              label = paste0("p=", round(pv, 4)))
    }
    p <- p +
      geom_segment(data = do.call(rbind, segs),
                   aes(x = x, xend = xend, y = y, yend = yend)) +
      geom_text(data = do.call(rbind, labs), aes(x = x, y = y, label = label),
                size = base_size * 0.66 / .pt)
    rg[2] <- top
  }
  
  xlocs <- unique(c(min(ts), pretty(ts, n = 8)))
  xlocs <- xlocs[xlocs >= min(ts) & xlocs <= max(ts)]
  
  p +
    scale_x_continuous(breaks = log(1 / xlocs), labels = xlocs) +
    coord_cartesian(ylim = rg) +
    labs(x = "Timescale", y = "Coherence") +
    theme_classic(base_size = base_size)
}
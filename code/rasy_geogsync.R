########################################################
#########Wood Frog Synchrony###########
########################################################

###Author: Tom Anderson
###Last Updated: March 9, 2026
library(ncf)
library(ggplot2)
library(wsyn)
library(plyr)
library(dplyr)
library(tidyr)

####Daniel Boone Conservation Area Analysis####

#Load data
rasy <- read.csv("data/rasy.csv",fileEncoding="latin1")
pond_info <- read.csv("data/pond_attributes.csv",na.strings=c(""))
rasy<-merge(rasy,pond_info,by="pondname")

#replace 2014 with time series median due to shit surveys that year
rasy<-rasy %>%
  rowwise() %>%
  mutate(X2014 = if_else(
    is.na(X2014),
    X2014,
    as.integer(median(c_across(X2006:X2026), na.rm = TRUE))
  )) %>%
  ungroup()

#Convert to long format
rasy_long<-rasy%>%
  select(pondname,X2006:X2026)%>%
  pivot_longer(X2006:X2026,names_to="Year",values_to="Count")
rasy_long$Year<-as.numeric(sub('X', '', rasy_long$Year))

#Plot time series
png("results/mo_rasy.timeseries.png",height=5,width=5,res=500,units="in")
#pdf('woodfrog_synchrony.pdf')
ggplot(rasy_long,aes(Year,Count,color=pondname))+
  geom_point(show.legend = F)+
  geom_line(aes(color=pondname),show.legend = F)+
  labs(y="Number of Egg Masses")+
  theme_classic()+
  theme(axis.text=element_text(size=12),axis.title=element_text(size=14))+
  scale_y_continuous(breaks=seq(0,200,25))+
  scale_x_continuous(breaks=seq(2006,2026,1),labels=c("2006",rep("",3),"2010",rep("",3),"2014",rep("",3),"2018",rep("",3),"2022",rep("",3),"2026"))
dev.off()

#Remove data sets that are > 50% 0 or all NA
rasymat <- rasy %>%
  select(X2006:X2026)

keep <- rowMeans(rasymat == 0, na.rm = TRUE) <= 0.5 & rowSums(!is.na(rasymat)) > 0
rasymat_filtered <- rasymat[keep, , drop = FALSE]

#scale matrix
rasymat_dt<-rasymat_filtered%>%
  rowwise() %>%
  mutate(
    # Store row mean and standard deviation
    row_mean = mean(c_across(everything()),na.rm=T),
    row_sd = sd(c_across(everything()),na.rm=T),
    # Scale all original columns
    across(X2006:X2026, ~ (.x - row_mean) / row_sd)
  ) %>%
  ungroup()%>%
  select(X2006:X2026)

# Standard Synchrony Analysis ---------------------------------------------
rasy_filtered <- rasy[keep, , drop = FALSE]

#perform cross correlation analysis
rasy.syn<-Sncf(x=rasy_filtered$Longitude,
               y=rasy_filtered$Latitude,na.rm=T,
               z=rasymat_dt,resamp = 1000,latlon = T,quiet=T)

#find degree of synchrony across study area
summary(rasy.syn)$Regional.sync #0.15
mSynch(as.matrix(rasymat_dt),na.rm=T)

#png("rasy_sncf.png",res=500,height=5,width=5,units="in")
par(mar=c(4,5,2,1))
plot(rasy.syn,xlab="Distance (km)",cex.lab=1.5,cex.axis=1.25,las=1,ylim=c(-1,1))
title(main="DBCA Wood Frog Egg Mass Counts, 2006-2026",cex=0.5)
#dev.off()

#manually plot geographic distance vs correlation
distmat<-gcdist(rasy_filtered$Longitude,rasy_filtered$Latitude)
cormat <- cor(t(as.matrix(rasymat_dt)), method="pearson",use = "pairwise.complete.obs")
diag(cormat) <- NA

png("results/Fig2_distdecay.png",res=500,height=5,width=5,units="in")
ggplot()+
  geom_ribbon(aes(x=as.vector(rasy.syn$boot$boot.summary$predicted$x),
                  ymin = as.vector(rasy.syn$boot$boot.summary$predicted$y[2,]),
                  ymax = as.vector(rasy.syn$boot$boot.summary$predicted$y[10,])),fill="gray")+
  geom_point(aes(as.vector(distmat),as.vector(cormat)),shape=21,fill="cornflowerblue")+
  labs(y="Pearson Correlation",x="Distance (km)")+
  geom_line(aes(as.vector(rasy.syn$real$predicted$x),as.vector(rasy.syn$real$predicted$y)),size=1)+
  theme_classic()+
  scale_x_continuous(breaks=seq(0,5,0.5),limits=c(0,5),labels=c(0,"",1,"",2,"",3,"",4,"",5))+
  scale_y_continuous(breaks=seq(-1,1,.25),limits=c(-1,1))+
  geom_hline(yintercept=0)+
  theme(axis.text=element_text(size=14),axis.title=element_text(size=17))
dev.off()

#perform cross correlation analysis on complete time series (rasy_comp from timescale code)
gps<-rasy%>%
  filter(pondname%in%c(unique(rasy_comp$pondname)))%>%
  select(pondname,Latitude,Longitude)%>%
  arrange(pondname)

rasy.syn<-Sncf(x=gps$Longitude,
               y=gps$Latitude,na.rm=T,
               z=rasy_compmat,resamp = 1000,latlon = T,quiet=T)

#find degree of synchrony across study area
summary(rasy.syn)$Regional.sync #0.12

#png("rasy_sncf.png",res=500,height=5,width=5,units="in")
par(mar=c(4,5,2,1))
plot(rasy.syn,xlab="Distance (km)",cex.lab=1.5,cex.axis=1.25,las=1,ylim=c(-1,1))
title(main="DBCA Wood Frog Egg Mass Counts, 2006-2026",cex=0.5)
#dev.off()

#manually plot geographic distance vs correlation
distmat<-gcdist(gps$Longitude,gps$Latitude)
cormat <- cor(t(as.matrix(rasy_compmat)), method="pearson")
diag(cormat) <- NA

png("results/rasycomp_dist.png",res=500,height=5,width=5,units="in")
mo_sncf<-ggplot()+
  geom_ribbon(aes(x=as.vector(rasy.syn$boot$boot.summary$predicted$x),
                  ymin = as.vector(rasy.syn$boot$boot.summary$predicted$y[2,]),
                  ymax = as.vector(rasy.syn$boot$boot.summary$predicted$y[10,])),fill="gray")+
  geom_point(aes(as.vector(distmat),as.vector(cormat)),shape=21,fill="cornflowerblue")+
  labs(y="Pearson Correlation",x="Distance (km)")+
  geom_line(aes(as.vector(rasy.syn$real$predicted$x),as.vector(rasy.syn$real$predicted$y)),size=1)+
  theme_classic()+
  scale_x_continuous(breaks=seq(0,3.5,0.5),limits=c(0,3.5))+
  scale_y_continuous(breaks=seq(-0.75,1,.25),limits=c(-0.75,1))+
  geom_hline(yintercept=0)+
  theme(axis.text=element_text(size=14),axis.title=element_text(size=17))
mo_sncf
dev.off()
saveRDS(mo_sncf,'results/mo_sncf.rds')

# Geography of Synchrony --------------------------------------------------
source("code/sync_data_assessment.R")
rasy.wide<-rasy%>%
  select(pondname,X2006:X2026)
m <- prep_wide(rasy.wide, site_col = "pondname")

site_summary(m)            # per-site years, gaps, completeness, zeros
year_summary(m)            # per-year sites surveyed, zeros
sites_by_years(m)          # sites with >= X years (any vs consecutive)

# zero inflation: first look, then choose a cutoff
zero_summary(m)
plot_zeros(m, cutoffs = c(0.25, 0.5))
compare_zero_tolerance(m, cutoffs = c(0.25, 0.5, 0.75, 1), min_len = 10)

# imputation tolerance (default is 90% complete)
compare_missing_tolerance(m, completeness = c(1, 0.9), min_len = 10)

# main trade-off with chosen rules
tr <- window_tradeoff(m, min_len = 10, min_complete = 0.9, max_zero_prop = 0.5)
tr[tr$pareto, ]
plot_tradeoff(tr)

# chosen option, e.g. 17 years (use the SAME rules throughout):
best <- tr[tr$n_years == 17, ]
plot_coverage(m, best$start, best$end, min_complete = 0.9, max_zero_prop = 0.5)
dat_use <- window_sites(m, best$start, best$end, min_complete = 0.9,
                        max_zero_prop = 0.5)
attr(dat_use, "site_stats")       # NAs and zeros per site in the window
attr(dat_use, "n_NA_remaining")   # values to impute

rules <- list(min_complete = 0.9, max_zero_prop = 0.5, min_nonzero = 8)
start <- 2010; end <- 2026          # your chosen window

sel <- do.call(window_sites, c(list(m, start, end), rules))

keep_sites <- rownames(sel)
keep_years <- start:end

rasy_17yr <- sel %>%
  as.data.frame() %>%
  mutate(row_mean = round(rowMeans(select(., `2010`:`2026`), na.rm = TRUE), 0),
         across(`2010`:`2026`, ~ coalesce(., row_mean))) %>%
  mutate(pondname = row.names(sel)) %>%
  left_join(rasy %>% select(pondname, Latitude, Longitude,
                            Hydroperiod, Area),          
            by = "pondname")

stopifnot(identical(rasy_17yr$pondname, keep_sites))   # silent if OK; also catches duplicate ponds in `rasy`

rasy_17yr_mat <- rasy_17yr %>%
  select(`2010`:`2026`) %>%
  as.matrix()

rownames(rasy_17yr_mat) <- keep_sites
# 24 sites for 17 years, which drops zero-inflated ponds

# Scale data
rasy_17yr_dt <- cleandat(rasy_17yr_mat, times = 2010:2026, clev = 5)$cdat

# Confirm timescale structure still exists in shorter time series
mo_wmf17 <- wmf(rasy_17yr_dt, keep_years)
plotmag(mo_wmf17)
mo_wpmf17 <- wpmf(rasy_17yr_dt, keep_years, sigmethod = "quick")
plotmag(mo_wpmf17, sigthresh = 0.99)

# Matrix Regression to Examine Geography ------------------------------------

# Density dependence functions
# DD slope (direct, t-1) for a single site time series
dd_slope <- function(x) {
  xt  <- x[-length(x)]
  xt1 <- x[-1]
  keep <- !is.na(xt) & !is.na(xt1)  # zeros are real, only drop NAs
  xt  <- xt[keep]
  xt1 <- xt1[keep]
  if (sum(keep) < 2) return(NA)
  coef(lm(log1p(xt1) ~ log1p(xt)))[2]
}

# Direct (t-1) and delayed (t-2) DD slopes for one site
dd_slope_lag2 <- function(x) {
  n <- length(x)
  if (n < 4) return(c(beta1 = NA, beta2 = NA))
  
  xt  <- x[3:n]        # response, time t
  xt1 <- x[2:(n - 1)]  # lag 1 (t-1) -- direct DD
  xt2 <- x[1:(n - 2)]  # lag 2 (t-2) -- delayed DD
  
  keep <- !is.na(xt) & !is.na(xt1) & !is.na(xt2)
  xt  <- xt[keep]; xt1 <- xt1[keep]; xt2 <- xt2[keep]
  
  if (sum(keep) < 4) return(c(beta1 = NA, beta2 = NA))
  
  fit <- lm(log1p(xt) ~ log1p(xt1) + log1p(xt2))
  co  <- coef(fit)
  c(beta1 = unname(co[2]), beta2 = unname(co[3]))
}

# Master function: list of site x year matrices -> pairwise |xi - xj| matrices
calc_dd_dissim <- function(d_list, lag = 1, scale_by_meanSD = TRUE) {
  site.means <- lapply(d_list, function(mat) rowMeans(log1p(mat), na.rm = TRUE))
  
  if (lag == 1) {
    beta <- lapply(d_list, function(mat) apply(mat, 1, dd_slope))
    beta_list <- list(beta1 = beta)
  } else if (lag == 2) {
    betas <- lapply(d_list, function(mat) apply(mat, 1, dd_slope_lag2))
    beta_list <- list(
      beta1 = lapply(betas, function(b) b["beta1", ]),
      beta2 = lapply(betas, function(b) b["beta2", ])
    )
  } else {
    stop("lag must be 1 or 2")
  }
  
  dist1d <- function(x_list, scale = TRUE) {
    sdX <- if (scale) mean(sapply(x_list, sd, na.rm = TRUE)) else 1
    lapply(x_list, function(x) as.matrix(dist(x / sdX)))
  }
  
  list(
    mean_dist = dist1d(site.means, scale = scale_by_meanSD),
    beta_dist = lapply(beta_list, dist1d, scale = scale_by_meanSD)
  )
}

rasy_dd <- calc_dd_dissim(list(RASY = rasy_17yr_mat), lag = 2, scale_by_meanSD = FALSE)

# Mean abundance and lag-1 / lag-2 Pollard estimates as dissimilarities
meanabun_dist <- as.dist(rasy_dd$mean_dist$RASY)
dd1_dist      <- as.dist(rasy_dd$beta_dist$beta1$RASY)
dd2_dist      <- as.dist(rasy_dd$beta_dist$beta2$RASY)

# Topography ----------------------------------------------------------------
dbca_topo17yr <- readRDS("data/dbca_topo.rds") %>%
  sf::st_drop_geometry() %>%
  filter(pondname %in% keep_sites) %>%
  slice(match(keep_sites, pondname))                 #put rows in master order

stopifnot(identical(dbca_topo17yr$pondname, keep_sites))

east     <- dist(as.numeric(dbca_topo17yr$eastness))
north    <- dist(as.numeric(dbca_topo17yr$northness))
slope    <- dist(as.numeric(dbca_topo17yr$slope))
slopeavg <- dist(as.numeric(dbca_topo17yr$slope_mean_r300))
swnorth  <- dist(as.numeric(dbca_topo17yr$sw_northness_r300))
sweast   <- dist(as.numeric(dbca_topo17yr$sw_eastness_r300))
tpi      <- dist(as.numeric(dbca_topo17yr$tpi_r300))
elevsd   <- dist(as.numeric(dbca_topo17yr$elev_sd_r300))

# Hydroperiod and area (Hydroperiod/Area already joined above, in order) ------
eph    <- as.numeric(rasy_17yr$Hydroperiod == "ephem")   # 1 = ephemeral, 0 = permanent
n_eph  <- as.dist(outer(eph, eph, "+"))                  # 0, 1, 2 ephemeral ponds in pair
same_h <- as.dist(outer(eph, eph, "=="))                 # 1 = same hydroperiod, 0 = mixed

areadist <- dist(as.numeric(rasy_17yr$Area))

# Geographic distance --------------------------------------------------------
distmat17yr <- gcdist(rasy_17yr$Longitude, rasy_17yr$Latitude)

# Synchrony matrices (rows follow rasy_17yr_dt = master order) ---------------
cor17yr_xwt4_8 <- synmat(rasy_17yr_dt, times = 2010:2026, method = "ReXWT", tsrange = c(4, 8))
cor17yr_xwt2_4 <- synmat(rasy_17yr_dt, times = 2010:2026, method = "ReXWT", tsrange = c(2, 4))
cor17yr_pear   <- synmat(rasy_17yr_dt, times = 2010:2026, method = "pearson")

vars <- list(tpi=tpi, elevsd=elevsd, swnorth=swnorth, sweast=sweast, slopeavg=slopeavg,
             dd1_dist=dd1_dist, dd2_dist=dd2_dist, meanabun_dist=meanabun_dist,
             area_dist=areadist, samehydro_dist=same_h,n_eph=n_eph)

#make synchrony matrices into distance objects
y4_8 <- as.dist(cor17yr_xwt4_8)
y2_4 <- as.dist(cor17yr_xwt2_4)
geog <- as.dist(distmat17yr)
#ycor <- as.dist(cor17yr_pear)

#set up lists to store results
#mrmrescor <- list()
mrmres4_8 <- list()
mrmres2_4 <- list()

#loop through predictors, controlling for geographic distance
library(ecodist)
for (nm in names(vars)) {
  dat <- list(y4_8 = y4_8, y2_4 = y2_4, x = as.dist(vars[[nm]]),geog_dist=geog)
  names(dat)[3] <- nm
  
  f4_8 <- as.formula(paste("y4_8 ~", nm,"+geog_dist"))
  f2_4 <- as.formula(paste("y2_4 ~", nm,"+geog_dist"))
  #fcor <- as.formula(paste("ycor ~", nm,"+geog_dist"))
  
  r4_8 <- MRM(f4_8, data = dat, nperm = 10000)$coef
  r2_4 <- MRM(f2_4, data = dat, nperm = 10000)$coef
  #rcor <- MRM(fcor, data = dat, nperm = 10000)$coef
  
  # label rows with the model name: "tpi:Int", "tpi:tpi", "tpi:geog_dist"
  rownames(r4_8) <- paste(nm, rownames(r4_8), sep = ":")
  rownames(r2_4) <- paste(nm, rownames(r2_4), sep = ":")
  #rownames(rcor) <- paste(nm, rownames(rcor), sep = ":")
  
  mrmres4_8[[nm]] <- r4_8
  mrmres2_4[[nm]] <- r2_4
  #mrmrescor[[nm]] <- rcor
  
}

#combine results into table
mrmrestab4_8 <- round(do.call(rbind, mrmres4_8), 3)
mrmrestab2_4 <- round(do.call(rbind, mrmres2_4), 3)
#mrmrestabcor <- round(do.call(rbind, mrmrescor), 3)

tabs1 <- cbind(mrmrestab2_4, mrmrestab4_8)

tabs1<-cbind(mrmrestab2_4,mrmrestab4_8)
tabs1
write.csv(tabs1,'results/mrm_results.csv')

# Pairs table for MLPE ---------------------------------------------------------
nm <- function(x) { m <- as.matrix(x); dimnames(m) <- list(keep_sites, keep_sites); m }

lt  <- lower.tri(diag(length(keep_sites)))
idx <- which(lt, arr.ind = TRUE)          # same column-major order as m[lt]

pairs <- data.frame(
  pop1      = factor(keep_sites[idx[, 1]], levels = keep_sites),
  pop2      = factor(keep_sites[idx[, 2]], levels = keep_sites),
  #sync_pear = nm(cor17yr_pear)[lt],
  sync_2_4  = nm(cor17yr_xwt2_4)[lt],
  sync_4_8  = nm(cor17yr_xwt4_8)[lt],
  dist      = nm(distmat17yr)[lt],
  meanab    = nm(meanabun_dist)[lt],
  dd1       = nm(dd1_dist)[lt],
  dd2       = nm(dd2_dist)[lt],
  area      = nm(areadist)[lt],
  n_eph     = factor(nm(n_eph)[lt]),      # 0/1/2: categorical
  same_h    = as.numeric(nm(same_h)[lt]),
  east      = nm(east)[lt],
  north     = nm(north)[lt],
  slope     = nm(slope)[lt],
  slopeavg  = nm(slopeavg)[lt],
  swnorth   = nm(swnorth)[lt],
  sweast    = nm(sweast)[lt],
  tpi       = nm(tpi)[lt],
  elevsd    = nm(elevsd)[lt]
)
stopifnot(nrow(pairs) == choose(length(keep_sites), 2))   # 276 for 24 sites

# Responses: Fisher z for Pearson; check ReXWT ranges before transforming
pairs$sync_pear_z <- atanh(pairs$sync_pear)
range(pairs$sync_2_4); range(pairs$sync_4_8)

# Standardize continuous predictors (comparable coefficients)
cont <- c("dist", "meanab", "dd1", "dd2", "area",
          "east", "north", "slope", "slopeavg", "swnorth", "sweast", "tpi", "elevsd")
pairs[cont] <- lapply(pairs[cont], function(v) as.numeric(scale(v)))

# MLPE models ------------------------------------------------------------------
responses <- c(xwt2_4 = "sync_2_4", xwt4_8 = "sync_4_8") #pearson = "sync_pear_z", 
preds <- c("meanab", "dd1", "dd2", "area", "n_eph", "same_h",
           "east", "north", "slope", "slopeavg", "swnorth", "sweast", "tpi", "elevsd")

fit_mlpe <- function(resp, pred = NULL, method = "REML") {
  f <- reformulate(c("dist", pred), response = resp)
  gls(f, correlation = corMLPE(form = ~ pop1 + pop2),
      data = pairs, method = method)
}

library(nlme)
library(corMLPE)
mlpe_res <- list()
for (r in names(responses)) {
  resp <- responses[[r]]
  m0   <- fit_mlpe(resp, method = "ML")                 # dist-only baseline
  
  for (p in preds) {
    out <- tryCatch({
      m_reml <- fit_mlpe(resp, p)
      m_ml   <- fit_mlpe(resp, p, method = "ML")
      
      tt   <- summary(m_reml)$tTable
      ci   <- intervals(m_reml, which = "coef")$coef
      rows <- grep(paste0("^", p), rownames(tt))        # >1 row for factor n_eph
      lrt  <- anova(m0, m_ml)
      
      data.frame(
        response = r, predictor = p, term = rownames(tt)[rows],
        est = tt[rows, "Value"], se = tt[rows, "Std.Error"], p_wald = tt[rows, "p-value"],
        lwr = ci[rows, "lower"], upr = ci[rows, "upper"],
        dist_est = tt["dist", "Value"], dist_p = tt["dist", "p-value"],
        p_lrt = lrt$`p-value`[2], dAIC = AIC(m_ml) - AIC(m0),
        rho = coef(m_reml$modelStruct$corStruct, unconstrained = FALSE)
      )
    }, error = function(e) {
      message(r, " / ", p, ": ", conditionMessage(e))
      NULL
    })
    mlpe_res[[paste(r, p)]] <- out
  }
}

mlpe_results <- do.call(rbind, mlpe_res); rownames(mlpe_results) <- NULL
mlpe_results[order(mlpe_results$response, mlpe_results$p_lrt), ]
p.adjust(mlpe_results$p_lrt, "fdr")

write.csv(mlpe_results,'results/mlpe_results.csv')

# Test Modularity and Clustering ------------------------------------------
source('code/geogsync_helperfunctions.R') #clustSignif, mod.in.out, spline_fit

diag(cor17yr_pear)<-0
m<-cluseigen(cor17yr_pear)
modularity(cor17yr_pear,m[[length(m)]],decomp = T) 

diag(cor17yr_xwt2_4)<-0
m<-cluseigen(cor17yr_xwt2_4)
modularity(cor17yr_xwt2_4,m[[length(m)]],decomp = T) 

diag(cor17yr_xwt4_8)<-0
m<-cluseigen(cor17yr_xwt4_8)
modularity(cor17yr_xwt4_8,m[[length(m)]],decomp = T) 

rasy.corclust<-clust(dat = rasy_17yr_dt$cdat,
                     times = 2010:2026,
                     coords = data.frame(lon=rasy_17yr$Longitude,
                                         lat=rasy_17yr$Latitude),
                     method="pearson",
                     weighted = T)
#figure out mean synchrony (pearson correlation) by cluster
mean(rasy.corclust$adj[rasy.corclust$clusters[[2]]==1,],na.rm=T)
mean(rasy.corclust$adj[rasy.corclust$clusters[[2]]==2,],na.rm=T)
plotmap(rasy.corclust)

rasy.xwtclust48<-clust(dat = rasy_17yr_dt,
                     times = 2010:2026,
                     coords = data.frame(lon=rasy_17yr$Longitude,
                                         lat=rasy_17yr$Latitude),
                     method="ReXWT",
                     tsrange = c(4,8),
                     weighted = T)
#png('xwt_clusters.png',res=500,height=5,width=5,units="in")

#dev.off()

rasy.xwtclust24<-clust(dat = rasy_17yr_dt,
                     times = 2010:2026,
                     coords = data.frame(lon=rasy_17yr$Longitude,
                                         lat=rasy_17yr$Latitude),
                     method="ReXWT",
                     tsrange = c(2,4),
                     weighted = T)

png('results/timescale_clust.png',res=600,height=7,width=5,units="in")
clustmap48<-plotmap_gg(rasy.xwtclust48,spltlvl = 1)+
  labs(y="Latitude",x="Longitude")+
  scale_color_manual(values="maroon")
clustmap24<-plotmap_gg(rasy.xwtclust24,spltlvl = 1)+
  labs(y="Latitude",x="")+
  scale_color_manual(values="maroon")
cowplot::plot_grid(clustmap24,clustmap48,ncol=1,labels=c("A","B"))
dev.off()

rasy.xwtclust48<-addwpmfs(rasy.xwtclust48)
par(mfrow=c(1,2))
#png('xwt_mf_clust2.png',res=500,width=5,height=4,units="in")
plotmag(get_wpmfs(rasy.xwtclust48)[[2]][[1]],las=1)
plotmag(get_wpmfs(rasy.xwtclust48)[[2]][[2]])

mean(rasy.xwtclust48$adj[rasy.xwtclust48$clusters[[2]]==1,],na.rm=T) #0.22
mean(rasy.xwtclust48$adj[rasy.xwtclust48$clusters[[2]]==2,],na.rm=T) #0.43

rasy.xwtclust24<-addwpmfs(rasy.xwtclust24)
par(mfrow=c(1,2))
#png('xwt_mf_clust2.png',res=500,width=5,height=4,units="in")
plotmag(get_wpmfs(rasy.xwtclust24)[[2]][[1]],las=1)
plotmag(get_wpmfs(rasy.xwtclust24)[[2]][[2]])

mean(rasy.xwtclust24$adj[rasy.xwtclust24$clusters[[2]]==1,],na.rm=T) #0.22
mean(rasy.xwtclust24$adj[rasy.xwtclust24$clusters[[2]]==2,],na.rm=T) #0.43

#run significance testing for modularity against surrogate datasets
d_rasy<-t(rasy_17yr_dt)
clustsig.rasy2<-ClustSignif(d_rasy,numreps=1000,burnin=500,tsranges=list(short=c(2,4),long=c(4,8)),clev = 3)
clustsig.rasy$summary

# clustsigcor.rasy<-ClustSignif(d_rasy,numreps=1000,burnin=500,method="pearson")
# clustsigcor.rasy$summary

text(x=0.1,y=250,"P = 0.95")

png('results/qvalues.png',res=500,height=7,width=3.5,units="in")
qshort<-ggplot()+
  geom_histogram(aes(clustsig.rasy$surrmod[,1]),fill="lightgray",color="black")+
  geom_vline(aes(xintercept = clustsig.rasy$summary$Q_obs[1]),linewidth=2,color="steelblue")+
  theme_classic()+
  labs(y="Number of surrogates",x="Q values")
qlong<-ggplot()+
  geom_histogram(aes(clustsig.rasy$surrmod[,2]),fill="lightgray",color="black")+
  geom_vline(aes(xintercept = clustsig.rasy$summary$Q_obs[2]),linewidth=2,color="steelblue")+
  theme_classic()+
  labs(y="Number of surrogates",x="Q values")
cowplot::plot_grid(qshort,qlong,ncol=1,labels=LETTERS[1:2])
dev.off()

#compare clusters and geographic distance for each timescale (NOT INCLUDED IN PAPER)
distmat17yr<-gcdist(rasy_17yr$Longitude,rasy_17yr$Latitude)
geog.dist<-distmat17yr[lower.tri(distmat17yr)]

#do spline fits
splinexwt48.rasy<-spline.fit(geog.dist,rasy.xwtclust48$adj) #4-8 yr timescales

colors=c("red","blue") #blue for in-module, red for out-of-module

rasy.xwtinout48<-mod.in.out(rasy.xwtclust48$clusters[[length(rasy.xwtclust48$clusters)]])

png('crosswavelet_clusters.png',res=600,height=5,width=5,units="in")
plot(splinexwt48.rasy$emp.spline$x, splinexwt48.rasy$emp.spline$y, type="l",# main="Clusters of ReXWT (4-6 yr)",
     xlab="Distance (km)", xaxt="n",las=1,ylab="Synchrony", ylim=c(-1,1), cex.main=1, lwd=2)
abline(h=0, col="grey")
axis(1,at=seq(0,4,0.5))
#abline(h=mean(lower(clust.mido.st$adj)),col="grey")
lines(splinexwt48.rasy$emp.spline$x, splinexwt48.rasy$emp.spline$y,lwd=2)
lines(splinexwt48.rasy$emp.spline$x, splinexwt48.rasy$spline.quantiles[1,], lty=2)
lines(splinexwt48.rasy$emp.spline$x, splinexwt48.rasy$spline.quantiles[2,], lty=2)
points(geog.dist, lower(rasy.xwtclust48$adj), pch=20, col=colors[lower(rasy.xwtinout48)],cex=0.8)
points(4,mean(lower(rasy.xwtclust48$adj*ifelse(rasy.xwtinout48==2,1,NA)),na.rm=T),col="blue",pch=18,cex=2)
points(4,mean(lower(rasy.xwtclust48$adj*ifelse(rasy.xwtinout48==1,1,NA)),na.rm=T),col="red",pch=18,cex=2)
#dev.off()

#do spline fits
splinexwt24.rasy<-spline.fit(geog.dist,rasy.xwtclust24$adj) #4-6 yr timescales

colors=c("red","blue") #blue for in-module, red for out-of-module

rasy.xwtinout24<-mod.in.out(rasy.xwtclust24$clusters[[length(rasy.xwtclust24$clusters)]])

png('crosswavelet_clusters.png',res=600,height=5,width=5,units="in")
plot(splinexwt24.rasy$emp.spline$x, splinexwt24.rasy$emp.spline$y, type="l",# main="Clusters of ReXWT (4-6 yr)",
     xlab="Distance (km)", xaxt="n",las=1,ylab="Synchrony", ylim=c(-1,1), cex.main=1, lwd=2)
abline(h=0, col="grey")
axis(1,at=seq(0,4,0.5))
#abline(h=mean(lower(clust.mido.st$adj)),col="grey")
lines(splinexwt24.rasy$emp.spline$x, splinexwt24.rasy$emp.spline$y,lwd=2)
lines(splinexwt24.rasy$emp.spline$x, splinexwt24.rasy$spline.quantiles[1,], lty=2)
lines(splinexwt24.rasy$emp.spline$x, splinexwt24.rasy$spline.quantiles[2,], lty=2)
points(geog.dist, lower(rasy.xwtclust24$adj), pch=20, col=colors[lower(rasy.xwtinout24)],cex=0.8)
points(4,mean(lower(rasy.xwtclust24$adj*ifelse(rasy.xwtinout24==2,1,NA)),na.rm=T),col="blue",pch=18,cex=2)
points(4,mean(lower(rasy.xwtclust24$adj*ifelse(rasy.xwtinout24==1,1,NA)),na.rm=T),col="red",pch=18,cex=2)
#dev.off()

#using pearman correlation
splinecor.rasy<-spline.fit(geog.dist,rasy.corclust$adj)

colors=c("red","blue") #blue for in-module, red for out-of-module

rasy.corinout<-mod.in.out(rasy.corclust$clusters[[length(rasy.corclust$clusters)]])

#clusters using corman correlations
plot(splinecor.rasy$emp.spline$x, splinecor.rasy$emp.spline$y, type="l", main="Clusters of corman Correlation",
     xlab="Distance (km)", ylab="Synchrony", ylim=c(-0.5,1), cex.main=1, lwd=2)
abline(h=0, col="grey")
#abline(h=mean(lower(clust.mido.st$adj)),col="grey")
lines(splinecor.rasy$emp.spline$x, splinecor.rasy$emp.spline$y,lwd=2)
lines(splinecor.rasy$emp.spline$x, splinecor.rasy$spline.quantiles[1,], lty=2)
lines(splinecor.rasy$emp.spline$x, splinecor.rasy$spline.quantiles[2,], lty=2)
points(geog.dist, lower(rasy.corclust$adj), pch=20, col=colors[lower(rasy.corinout)],cex=0.8)
points(4,mean(lower(rasy.corclust$adj*ifelse(rasy.corinout==2,1,NA)),na.rm=T),col="blue",pch=18,cex=2)
points(4,mean(lower(rasy.corclust$adj*ifelse(rasy.corinout==1,1,NA)),na.rm=T),col="red",pch=18,cex=2)



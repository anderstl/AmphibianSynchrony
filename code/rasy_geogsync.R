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

#Remove time series that are > 50% 0 or all NA
rasymat <- rasy %>%
  mutate(X2014=NA)%>%
  select(X2006:X2026)

n_obs <- rowSums(!is.na(rasymat))
keep  <- rowMeans(rasymat == 0, na.rm = TRUE) <= 0.5 & n_obs >= 8
ov <- crossprod(!is.na(t(as.matrix(rasymat[keep, ]))))
min(ov[upper.tri(ov)])     # smallest number of shared years for any pair

rasy_filtered <- rasy[keep, , drop = FALSE]

nrow(rasy_filtered)          # compare with the number of ponds in rasy.csv
rasymat_filtered<-rasy_filtered%>%
  select(X2006:X2026)
  
#detrend time series
detrend_na <- function(x, t) { ok <- !is.na(x); x[ok] <- resid(lm(x[ok] ~ t[ok])); x }
yrs <- 2006:2026
rasymat_dt <- t(apply(as.matrix(rasymat_filtered), 1, detrend_na, t = yrs))

# Standard Synchrony Analysis ---------------------------------------------

#perform cross correlation analysis
rasy.syn<-Sncf(x=rasy_filtered$Longitude,
               y=rasy_filtered$Latitude,na.rm=T,
               z=rasymat_dt,resamp = 1000,latlon = T,quiet=T)

#find degree of synchrony across study area
summary(rasy.syn)$Regional.sync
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

ecodist::mantel(cormat~distmat)

png("results/Fig2_distdecay.png",res=500,height=5,width=5,units="in")
ggplot()+
  geom_ribbon(aes(x=as.vector(rasy.syn$boot$boot.summary$predicted$x),
                  ymin = as.vector(rasy.syn$boot$boot.summary$predicted$y[2,]),
                  ymax = as.vector(rasy.syn$boot$boot.summary$predicted$y[10,])),fill="gray")+
  geom_point(aes(as.vector(distmat),as.vector(cormat)),shape=21,fill="cornflowerblue")+
  labs(y="Pearson Correlation",x="Distance (km)")+
  geom_line(aes(as.vector(rasy.syn$real$predicted$x),as.vector(rasy.syn$real$predicted$y)),linewidth=1)+
  theme_classic()+
  scale_x_continuous(breaks=seq(0,5,0.5),limits=c(0,5),labels=c(0,"",1,"",2,"",3,"",4,"",5))+
  scale_y_continuous(breaks=seq(-1,1,.25),limits=c(-1,1))+
  geom_hline(yintercept=0)+
  theme(axis.text=element_text(size=14),axis.title=element_text(size=17))
dev.off()

# #perform cross correlation analysis on complete time series (rasy_comp from timescale code)
# gps<-rasy%>%
#   filter(pondname%in%c(unique(rasy_comp$pondname)))%>%
#   select(pondname,Latitude,Longitude)%>%
#   arrange(pondname)
# 
# rasy.syn<-Sncf(x=gps$Longitude,
#                y=gps$Latitude,na.rm=T,
#                z=rasy_compmat,resamp = 1000,latlon = T,quiet=T)
# 
# #find degree of synchrony across study area
# summary(rasy.syn)$Regional.sync #0.12
# 
# #png("rasy_sncf.png",res=500,height=5,width=5,units="in")
# par(mar=c(4,5,2,1))
# plot(rasy.syn,xlab="Distance (km)",cex.lab=1.5,cex.axis=1.25,las=1,ylim=c(-1,1))
# title(main="DBCA Wood Frog Egg Mass Counts, 2006-2026",cex=0.5)
# #dev.off()
# 
# #manually plot geographic distance vs correlation
# distmat<-gcdist(gps$Longitude,gps$Latitude)
# cormat <- cor(t(as.matrix(rasy_compmat)), method="pearson")
# diag(cormat) <- NA
# 
# png("results/rasycomp_dist.png",res=500,height=5,width=5,units="in")
# mo_sncf<-ggplot()+
#   geom_ribbon(aes(x=as.vector(rasy.syn$boot$boot.summary$predicted$x),
#                   ymin = as.vector(rasy.syn$boot$boot.summary$predicted$y[2,]),
#                   ymax = as.vector(rasy.syn$boot$boot.summary$predicted$y[10,])),fill="gray")+
#   geom_point(aes(as.vector(distmat),as.vector(cormat)),shape=21,fill="cornflowerblue")+
#   labs(y="Pearson Correlation",x="Distance (km)")+
#   geom_line(aes(as.vector(rasy.syn$real$predicted$x),as.vector(rasy.syn$real$predicted$y)),size=1)+
#   theme_classic()+
#   scale_x_continuous(breaks=seq(0,3.5,0.5),limits=c(0,3.5))+
#   scale_y_continuous(breaks=seq(-0.75,1,.25),limits=c(-0.75,1))+
#   geom_hline(yintercept=0)+
#   theme(axis.text=element_text(size=14),axis.title=element_text(size=17))
# mo_sncf
# dev.off()
# saveRDS(mo_sncf,'results/mo_sncf.rds')

# Geography of Synchrony --------------------------------------------------
source("code/sync_data_assessment.R")
rasy.wide <- rasy %>% select(pondname, X2006:X2026)
m <- prep_wide(rasy.wide, site_col = "pondname")
# ... diagnostics as before, using the SAME rules below ...

rules <- list(min_complete = 0.9, max_zero_prop = 0.5, min_nonzero = 8)   # one rule set
start <- 2010; end <- 2026
sel <- do.call(window_sites, c(list(m, start, end), rules))
keep_sites <- rownames(sel); keep_years <- start:end
obs_mask <- !is.na(as.matrix(sel))                     # TRUE = real count

rasy_geocomp <- sel %>%
  as.data.frame() %>%
  mutate(row_mean = round(rowMeans(select(., `2010`:`2026`), na.rm = TRUE)),  # observed years only
         across(`2010`:`2026`, ~ coalesce(., row_mean))) %>%
  mutate(pondname = row.names(sel)) %>%
  left_join(rasy %>% select(pondname, Latitude, Longitude,Hydroperiod,Area), by = "pondname")
stopifnot(nrow(rasy_geocomp) == nrow(sel), !anyNA(rasy_geocomp$Latitude))       # no duplicates, all matched

rasy_geomat <- rasy_geocomp %>% select(`2010`:`2026`) %>% as.matrix()
rasy_geo_dt  <- cleandat(rasy_geomat, clev = 5, times = keep_years)  # wavelets: complete series

geo_dat <- rasy_geo_dt$cdat
rownames(geo_dat) <- rasy_geocomp$pondname

# Confirm timescale structure still exists in shorter time series
mo_wmf17 <- wmf(geo_dat, keep_years)
plotmag(mo_wmf17)
mo_wpmf17 <- wpmf(geo_dat, keep_years, sigmethod = "quick")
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

rasy_dd <- calc_dd_dissim(list(RASY = rasy_geomat), lag = 2, scale_by_meanSD = FALSE)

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
eph    <- as.numeric(rasy_geocomp$Hydroperiod == "ephem")   # 1 = ephemeral, 0 = permanent
n_eph  <- as.dist(outer(eph, eph, "+"))                  # 0, 1, 2 ephemeral ponds in pair
same_h <- as.dist(outer(eph, eph, "=="))                 # 1 = same hydroperiod, 0 = mixed

areadist <- dist(as.numeric(rasy_geocomp$Area))

# Geographic distance --------------------------------------------------------
library(ncf)
distmat17yr <- gcdist(rasy_geocomp$Longitude, rasy_geocomp$Latitude)

#timescales
long=c(4,6)
short=c(2,3)

# Synchrony matrices (rows follow geo_dat = master order) ---------------
cor17yr_xwt_long <- synmat(geo_dat, times = 2010:2026, method = "ReXWT", tsrange = long)
cor17yr_xwt_short <- synmat(geo_dat, times = 2010:2026, method = "ReXWT", tsrange = short)
#cor17yr_pear   <- synmat(geo_dat, times = 2010:2026, method = "pearson")

vars <- list(tpi=tpi, elevsd=elevsd, swnorth=swnorth, sweast=sweast, slopeavg=slopeavg,
             dd1_dist=dd1_dist, dd2_dist=dd2_dist, meanabun_dist=meanabun_dist,
             area_dist=areadist, samehydro_dist=same_h,n_eph=n_eph)

#make synchrony matrices into distance objects
y_long <- as.dist(cor17yr_xwt_long)
y_short <- as.dist(cor17yr_xwt_short)
geog <- as.dist(distmat17yr)
#ycor <- as.dist(cor17yr_pear)

#set up lists to store results
#mrmrescor <- list()
mrmres_long <- list()
mrmres_short <- list()

#loop through predictors, controlling for geographic distance
library(ecodist)
for (nm in names(vars)) {
  dat <- list(y_long = y_long, y_short = y_short, x = as.dist(vars[[nm]]),geog_dist=geog)
  names(dat)[3] <- nm
  
  f_long <- as.formula(paste("y_long ~", nm,"+geog_dist"))
  f_short <- as.formula(paste("y_short ~", nm,"+geog_dist"))
  #fcor <- as.formula(paste("ycor ~", nm,"+geog_dist"))
  
  r_long <- MRM(f_long, data = dat, nperm = 10000)$coef
  r_short <- MRM(f_short, data = dat, nperm = 10000)$coef
  #rcor <- MRM(fcor, data = dat, nperm = 10000)$coef
  
  # label rows with the model name: "tpi:Int", "tpi:tpi", "tpi:geog_dist"
  rownames(r_long) <- paste(nm, rownames(r_long), sep = ":")
  rownames(r_short) <- paste(nm, rownames(r_short), sep = ":")
  #rownames(rcor) <- paste(nm, rownames(rcor), sep = ":")
  
  mrmres_long[[nm]] <- r_long
  mrmres_short[[nm]] <- r_short
  #mrmrescor[[nm]] <- rcor
  
}

#combine results into table
mrmrestab_long <- round(do.call(rbind, mrmres_long), 3)
mrmrestab_short <- round(do.call(rbind, mrmres_short), 3)
#mrmrestabcor <- round(do.call(rbind, mrmrescor), 3)

tabs2_mrm<-cbind(mrmrestab_short,mrmrestab_long)
colnames(tabs2_mrm) <- c("y_short", "pval_short", "y_long", "pval_long")

tab_noInt <- tabs2_mrm |>
  as.data.frame() |>
  rownames_to_column("term") |>
  filter(!grepl(":Int$", term))

write.csv(tab_noInt,'results/mrm_results.csv')

# Pairs table for MLPE ---------------------------------------------------------
nm <- function(x) { m <- as.matrix(x); dimnames(m) <- list(keep_sites, keep_sites); m }

lt  <- lower.tri(diag(length(keep_sites)))
idx <- which(lt, arr.ind = TRUE)          # same column-major order as m[lt]

pairs <- data.frame(
  pop1      = factor(keep_sites[idx[, 1]], levels = keep_sites),
  pop2      = factor(keep_sites[idx[, 2]], levels = keep_sites),
  #sync_pear = nm(cor17yr_pear)[lt],
  sync__short  = nm(cor17yr_xwt_short)[lt],
  sync__long  = nm(cor17yr_xwt_long)[lt],
  dist      = nm(distmat17yr)[lt],
  meanab    = nm(meanabun_dist)[lt],
  dd1       = nm(dd1_dist)[lt],
  dd2       = nm(dd2_dist)[lt],
  area      = nm(areadist)[lt],
  n_eph     = as.numeric(nm(n_eph)[lt]),      # 0/1/2: categorical
  same_h    = as.numeric(nm(same_h)[lt]),
  #east      = nm(east)[lt],
  #north     = nm(north)[lt],
  #slope     = nm(slope)[lt],
  slopeavg  = nm(slopeavg)[lt],
  swnorth   = nm(swnorth)[lt],
  sweast    = nm(sweast)[lt],
  tpi       = nm(tpi)[lt],
  elevsd    = nm(elevsd)[lt]
)
stopifnot(nrow(pairs) == choose(length(keep_sites), 2))   

# Responses: Fisher z for Pearson; check ReXWT ranges before transforming
#pairs$sync_pear_z <- atanh(pairs$sync_pear)
#range(pairs$sync__short); range(pairs$sync__long)

# Standardize continuous predictors (comparable coefficients)
cont <- c("dist", "meanab", "dd1", "dd2", "area","n_eph",
          "slopeavg", "swnorth", "sweast", "tpi", "elevsd")
pairs[cont] <- lapply(pairs[cont], function(v) as.numeric(scale(v)))

# MLPE models ------------------------------------------------------------------
responses <- c(xwt_short = "sync__short", xwt_long = "sync__long") #pearson = "sync_pear_z", 
preds <- c("meanab", "dd1", "dd2", "area", "n_eph", "same_h",
           "slopeavg", "swnorth", "sweast", "tpi", "elevsd")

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
tabs2_mlpe<-mlpe_results %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))%>%
  select(response:dist_p)
p.adjust(mlpe_results$p_lrt, "fdr")

write.csv(tabs2_mlpe,'results/mlpe_results.csv',row.names = F)

# Test Modularity and Clustering ------------------------------------------
source('code/geogsync_helperfunctions.R') #clustSignif, mod.in.out, spline_fit

diag(cor17yr_pear)<-0
m<-cluseigen(cor17yr_pear)
modularity(cor17yr_pear,m[[length(m)]],decomp = T) 

diag(cor17yr_xwt_short)<-0
m<-cluseigen(cor17yr_xwt_short)
modularity(cor17yr_xwt_short,m[[length(m)]],decomp = T) 

diag(cor17yr_xwt_long)<-0
m<-cluseigen(cor17yr_xwt_long)
modularity(cor17yr_xwt_long,m[[length(m)]],decomp = T) 

# rasy.corclust<-clust(dat = geo_dat$cdat,
#                      times = 2010:2026,
#                      coords = data.frame(lon=rasy_17yr$Longitude,
#                                          lat=rasy_17yr$Latitude),
#                      method="pearson",
#                      weighted = T)
#figure out mean synchrony (pearson correlation) by cluster
#mean(rasy.corclust$adj[rasy.corclust$clusters[[2]]==1,],na.rm=T)
#mean(rasy.corclust$adj[rasy.corclust$clusters[[2]]==2,],na.rm=T)
#plotmap(rasy.corclust)

rasy.xwtclust46<-clust(dat = geo_dat,
                     times = 2010:2026,
                     coords = data.frame(lon=rasy_geocomp$Longitude,
                                         lat=rasy_geocomp$Latitude),
                     method="ReXWT",
                     tsrange = long,
                     weighted = T)
#png('xwt_clusters.png',res=500,height=5,width=5,units="in")
plotmap(rasy.xwtclust46)
#dev.off()

rasy.xwtclust23<-clust(dat = geo_dat,
                     times = 2010:2026,
                     coords = data.frame(lon=rasy_geocomp$Longitude,
                                         lat=rasy_geocomp$Latitude),
                     method="ReXWT",
                     tsrange = short,
                     weighted = T)

png('results/timescale_clust.png',res=600,height=7,width=5,units="in")
clustmap46<-plotmap_gg(rasy.xwtclust46)+
  labs(y="Latitude",x="Longitude")
  #scale_color_manual(values="maroon")
clustmap23<-plotmap_gg(rasy.xwtclust23)+
  labs(y="Latitude",x="")
  #scale_color_manual(values="maroon")
cowplot::plot_grid(clustmap23,clustmap46,ncol=1,labels=c("A","B"))
dev.off()

rasy.xwtclust46<-addwpmfs(rasy.xwtclust46)
par(mfrow=c(1,2))
#png('xwt_mf_clust2.png',res=500,width=5,height=4,units="in")
plotmag(get_wpmfs(rasy.xwtclust46)[[2]][[1]],las=1)
plotmag(get_wpmfs(rasy.xwtclust46)[[2]][[2]])

mean(rasy.xwtclust46$adj[rasy.xwtclust46$clusters[[2]]==1,],na.rm=T) #0.16
mean(rasy.xwtclust46$adj[rasy.xwtclust46$clusters[[2]]==2,],na.rm=T) #0.34

rasy.xwtclust23<-addwpmfs(rasy.xwtclust23)
par(mfrow=c(1,2))
#png('xwt_mf_clust2.png',res=500,width=5,height=4,units="in")
plotmag(get_wpmfs(rasy.xwtclust23)[[2]][[1]],las=1)
plotmag(get_wpmfs(rasy.xwtclust23)[[2]][[2]])

mean(rasy.xwtclust23$adj[rasy.xwtclust23$clusters[[2]]==1,],na.rm=T) #0.22
mean(rasy.xwtclust23$adj[rasy.xwtclust23$clusters[[2]]==2,],na.rm=T) #0.

#run significance testing for modularity against surrogate datasets
d_rasy<-t(geo_dat)
clustsig.rasy<-ClustSignif(d_rasy,numreps=999,burnin=500,tsranges=list(short=short,long=long),clev = 3)
clustsig.rasy$summary

# clustsigcor.rasy<-ClustSignif(d_rasy,numreps=1000,burnin=500,method="pearson")
# clustsigcor.rasy$summary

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

#EXTRA Stuff, not run
#compare clusters and geographic distance for each timescale (NOT INCLUDED IN PAPER)
# distmat17yr<-gcdist(rasy_17yr$Longitude,rasy_17yr$Latitude)
#geog.dist<-distmat17yr[lower.tri(distmat17yr)]
# 
# #do spline fits
#splinexwt46.rasy<-spline.fit(geog.dist,rasy.xwtclust46$adj) #4-8 yr timescales
# 
# colors=c("red","blue") #blue for in-module, red for out-of-module
# 
# rasy.xwtinout46<-mod.in.out(rasy.xwtclust46$clusters[[length(rasy.xwtclust46$clusters)]])
# 
# png('crosswavelet_clusters.png',res=600,height=5,width=5,units="in")
# plot(splinexwt46.rasy$emp.spline$x, splinexwt46.rasy$emp.spline$y, type="l",# main="Clusters of ReXWT (4-6 yr)",
#      xlab="Distance (km)", xaxt="n",las=1,ylab="Synchrony", ylim=c(-1,1), cex.main=1, lwd=2)
# abline(h=0, col="grey")
# axis(1,at=seq(0,4,0.5))
# #abline(h=mean(lower(clust.mido.st$adj)),col="grey")
# lines(splinexwt46.rasy$emp.spline$x, splinexwt46.rasy$emp.spline$y,lwd=2)
# lines(splinexwt46.rasy$emp.spline$x, splinexwt46.rasy$spline.quantiles[1,], lty=2)
# lines(splinexwt46.rasy$emp.spline$x, splinexwt46.rasy$spline.quantiles[2,], lty=2)
# points(geog.dist, lower(rasy.xwtclust46$adj), pch=20, col=colors[lower(rasy.xwtinout46)],cex=0.8)
# points(4,mean(lower(rasy.xwtclust46$adj*ifelse(rasy.xwtinout46==2,1,NA)),na.rm=T),col="blue",pch=18,cex=2)
# points(4,mean(lower(rasy.xwtclust46$adj*ifelse(rasy.xwtinout46==1,1,NA)),na.rm=T),col="red",pch=18,cex=2)
# #dev.off()
# 
# #do spline fits
# splinexwt23.rasy<-spline.fit(geog.dist,rasy.xwtclust23$adj) #4-6 yr timescales
# 
# colors=c("red","blue") #blue for in-module, red for out-of-module
# 
# rasy.xwtinout23<-mod.in.out(rasy.xwtclust23$clusters[[length(rasy.xwtclust23$clusters)]])
# 
# png('crosswavelet_clusters.png',res=600,height=5,width=5,units="in")
# plot(splinexwt23.rasy$emp.spline$x, splinexwt23.rasy$emp.spline$y, type="l",# main="Clusters of ReXWT (4-6 yr)",
#      xlab="Distance (km)", xaxt="n",las=1,ylab="Synchrony", ylim=c(-1,1), cex.main=1, lwd=2)
# abline(h=0, col="grey")
# axis(1,at=seq(0,4,0.5))
# #abline(h=mean(lower(clust.mido.st$adj)),col="grey")
# lines(splinexwt23.rasy$emp.spline$x, splinexwt23.rasy$emp.spline$y,lwd=2)
# lines(splinexwt23.rasy$emp.spline$x, splinexwt23.rasy$spline.quantiles[1,], lty=2)
# lines(splinexwt23.rasy$emp.spline$x, splinexwt23.rasy$spline.quantiles[2,], lty=2)
# points(geog.dist, lower(rasy.xwtclust23$adj), pch=20, col=colors[lower(rasy.xwtinout23)],cex=0.8)
# points(4,mean(lower(rasy.xwtclust23$adj*ifelse(rasy.xwtinout23==2,1,NA)),na.rm=T),col="blue",pch=18,cex=2)
# points(4,mean(lower(rasy.xwtclust23$adj*ifelse(rasy.xwtinout23==1,1,NA)),na.rm=T),col="red",pch=18,cex=2)
# #dev.off()
# 
# #using pearman correlation
# splinecor.rasy<-spline.fit(geog.dist,rasy.corclust$adj)
# 
# colors=c("red","blue") #blue for in-module, red for out-of-module
# 
# rasy.corinout<-mod.in.out(rasy.corclust$clusters[[length(rasy.corclust$clusters)]])
# 
# #clusters using man correlations
# plot(splinecor.rasy$emp.spline$x, splinecor.rasy$emp.spline$y, type="l", main="Clusters of corman Correlation",
#      xlab="Distance (km)", ylab="Synchrony", ylim=c(-0.5,1), cex.main=1, lwd=2)
# abline(h=0, col="grey")
# #abline(h=mean(lower(clust.mido.st$adj)),col="grey")
# lines(splinecor.rasy$emp.spline$x, splinecor.rasy$emp.spline$y,lwd=2)
# lines(splinecor.rasy$emp.spline$x, splinecor.rasy$spline.quantiles[1,], lty=2)
# lines(splinecor.rasy$emp.spline$x, splinecor.rasy$spline.quantiles[2,], lty=2)
# points(geog.dist, lower(rasy.corclust$adj), pch=20, col=colors[lower(rasy.corinout)],cex=0.8)
# points(4,mean(lower(rasy.corclust$adj*ifelse(rasy.corinout==2,1,NA)),na.rm=T),col="blue",pch=18,cex=2)
# points(4,mean(lower(rasy.corclust$adj*ifelse(rasy.corinout==1,1,NA)),na.rm=T),col="red",pch=18,cex=2)
# 
# 

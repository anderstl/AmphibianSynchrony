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

#set 2014 to be NA since counts were late that year
rasymat <- rasy %>%
  mutate(X2014=NA)%>%
  select(X2006:X2026)

#Remove time series that are > 50% 0 or all NA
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
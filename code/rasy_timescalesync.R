###Author: Tom Anderson

library(ggplot2)
library(wsyn)
library(plyr)
library(dplyr)
library(tidyr)
library(Matrix)

#Load and combine data
rasy <- read.csv("data/rasy.csv",fileEncoding="latin1")
pond_info <- read.csv("data/pond_attributes.csv",na.strings=c(""))
rasy<-merge(rasy,pond_info,by="pondname")

#Data Cleaning

#replace 2014 with time series median due to shit surveys that year
rasy<-rasy %>%
  rowwise() %>%
  mutate(X2014 = if_else(
    is.na(X2014),
    X2014,
    as.integer(median(c_across(X2006:X2026), na.rm = TRUE))
  )) %>%
  ungroup()

# Assess data completeness ------------------------------------------------

#assess missing values and 0 inflation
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
best <- tr[tr$n_years == 21, ]
plot_coverage(m, best$start, best$end, min_complete = 0.9, max_zero_prop = 0.5)
dat_use <- window_sites(m, best$start, best$end, min_complete = 0.9,
                        max_zero_prop = 0.5)
attr(dat_use, "site_stats")       # NAs and zeros per site in the window
attr(dat_use, "n_NA_remaining")   # values to impute

rules <- list(min_complete = 0.9, max_zero_prop = 0.5, min_nonzero = 8)
start <- 2006; end <- 2026          # your chosen window

sel <- do.call(window_sites, c(list(m, start, end), rules))

keep_sites <- rownames(sel)
keep_years <- start:end

#plot time series
eggs_use <- rasy|>
  select(pondname,X2006:X2026)|>
  pivot_longer(X2006:X2026,names_to="Year",values_to="Count")|>
  mutate(Year=as.numeric(sub('X', '', Year))) |>
  filter(as.character(pondname) %in% keep_sites,
         Year >= start, Year <= end)
ts_plot<-eggs_use%>%
  ggplot(aes(Year,Count,color=pondname))+
  geom_point(show.legend = F)+
  geom_line(aes(color=pondname),show.legend = F)+
  labs(y="Number of Egg Masses",subtitle="Complete Time Series")+
  theme_classic()+
  theme(axis.text=element_text(size=14),axis.title=element_text(size=17))+
  scale_x_continuous(breaks=seq(2006,2026,1),labels=c("2006",rep("",3),"2010",rep("",3),"2014",rep("",3),"2018",rep("",3),"2022",rep("",3),"2026"))
ts_plot

#best option is 21 years for 21 sites (2001-2026)

rasy_comp <- sel %>%
  as.data.frame()%>%
  mutate(row_mean = round(rowMeans(select(., `2006`:`2026`), na.rm = TRUE),0),
         across(`2006`:`2026`, ~ coalesce(., row_mean)))%>%
  mutate(pondname=row.names(sel))%>%
  left_join(rasy%>%select(pondname,Latitude,Longitude,Hydroperiod),by="pondname")%>%
  select(!row_mean)

rasy_compmat<-rasy_comp%>%
  select(`2006`:`2026`)%>%
  as.matrix()
#21 sites for 21 years which drops zero inflated ponds

#standardize data sets using Box-Cox transformation
rasy_dt<-cleandat(as.matrix(rasy_compmat),clev=5,times=keep_years)

#wavelet phasor mean fields- phase synchrony 
png('results/mo_wpmf.png',res=500,height=4,width=5,units="in")

#load custom plotting code
source('code/wmf_plotting.R')

rasy.wpmf<-wpmf(rasy_dt$cdat,times=keep_years,sigmethod = "quick")

#plotmag(rasy.wpmf,sigthresh = 0.99,las=1,title="all")
mo_wpmf<-plotwmf_gg(rasy.wpmf,sigthresh = 0.99)+
  labs(x="")+
  scale_x_continuous(breaks=seq(2006,2026,2),labels=c(2006,"",2010,"",2014,"",2018,"",2022,"",2026))+
  theme(axis.text=element_text(size=12),axis.title=element_text(size=14))
mo_wpmf
dev.off()

#wavelet mean fields
rasy.wmf<-wmf(rasy_dt$cdat,times=keep_years)

png('rasy_wmf.png',res=500,height=4,width=5,units="in")
#plotmag(rasy.wmf,title="all")
mo_wmf<-plotwmf_gg(rasy.wmf)+
  labs(x="Year")+
  scale_x_continuous(breaks=seq(2006,2026,2),labels=c(2006,"",2010,"",2014,"",2018,"",2022,"",2026))+
  theme(axis.text=element_text(size=12),axis.title=element_text(size=14))
mo_wmf
dev.off()

png('results/Fig3_wavs.png',res=600,width=4,height=7,units="in")
cowplot::plot_grid(mo_wpmf,mo_wmf,labels=c("A","B"),ncol=1)
dev.off()

#mean fields by hydroperiod
#convert to matrix
rasy_ephmat <- rasy_comp %>%
  filter(Hydroperiod=="ephem")%>%
  select(-c(pondname,Latitude,Longitude,Hydroperiod))
rasy_permmat <- rasy_comp %>%
  filter(Hydroperiod=="perm")%>%
  select(-c(pondname,Latitude,Longitude,Hydroperiod))
#standardize data sets using Box-Cox transformation
rasy_ephdt<-cleandat(as.matrix(rasy_ephmat),clev=5,times=keep_years)
rasy_permdt<-cleandat(as.matrix(rasy_permmat),clev=5,times=keep_years)

rasy.ephwpmf<-wpmf(rasy_ephdt$cdat,times=keep_years,sigmethod = "quick")
mo_ephwpmf<-plotwmf_gg(rasy.ephwpmf,sigthresh = 0.99)+
  labs(x="",subtitle = "Ephemeral")+
  scale_x_continuous(breaks=seq(2006,2026,2),labels=c(2006,"",2010,"",2014,"",2018,"",2022,"",2026))+
  theme(axis.text=element_text(size=12),axis.title=element_text(size=14))
mo_ephwpmf
rasy.permwpmf<-wpmf(rasy_permdt$cdat,times=keep_years,sigmethod = "quick")
mo_permwpmf<-plotwmf_gg(rasy.permwpmf,sigthresh = 0.99)+
  labs(x="",subtitle = "Permanent")+
  scale_x_continuous(breaks=seq(2006,2026,2),labels=c(2006,"",2010,"",2014,"",2018,"",2022,"",2026))+
  theme(axis.text=element_text(size=12),axis.title=element_text(size=14))
mo_permwpmf

rasy.ephwmf<-wmf(rasy_ephdt$cdat,times=keep_years)
mo_ephwmf<-plotwmf_gg(rasy.ephwmf)+
  labs(x="Year")+
  scale_x_continuous(breaks=seq(2006,2026,2),labels=c(2006,"",2010,"",2014,"",2018,"",2022,"",2026))+
  theme(axis.text=element_text(size=12),axis.title=element_text(size=14))
mo_ephwmf
rasy.permwmf<-wmf(rasy_permdt$cdat,times=keep_years)
mo_permwmf<-plotwmf_gg(rasy.permwmf)+
  labs(x="Year")+
  scale_x_continuous(breaks=seq(2006,2026,2),labels=c(2006,"",2010,"",2014,"",2018,"",2022,"",2026))+
  theme(axis.text=element_text(size=12),axis.title=element_text(size=14))
mo_permwmf

png('results/figS5_hydro.png',res=600,units="in",height=7,width=9)
cowplot::plot_grid(mo_ephwpmf,mo_permwpmf,mo_ephwmf,mo_permwmf,labels=LETTERS[1:4])
dev.off()



# Coherence Testing -------------------------------------------------------

#to get lag: delay = phase / 2π × period

#load 2-yr lagged climate and weather values
#turn into a list of repeated entry matrices
#allwx_lag2<-readRDS('data/allwx_lag2.rds') #daymet data- currently missing most recent year

#coherence with breeding conditions of the current year and 2 years prior
summer_wx<-readRDS('data/summerwx_gridmet.rds')
mo_wx<-summer_wx%>%
  filter(breed_year%in%keep_years & site=="mo")

summerlist <- lapply(mo_wx, function(x) {
  matrix(x, nrow = length(keep_sites), ncol = length(keep_years), byrow = TRUE)
})

#tmean
summerrain<-cleandat(summerlist$rain_total2,clev=5,times=keep_years)
plotmag(wt(summerrain$cdat[1,],times = keep_years))

res1<-coh(dat1=summerrain$cdat,dat2=rasy_dt$cdat,times=keep_years,
          norm="powall",
          sigmethod="fast",
          nrand=10000,
          f0=1)

res1<-bandtest(res1,c(2,4))
res1<-bandtest(res1,c(4,8))
res1p<-get_bandp(res1)

#coherence with breeding conditions of the current year and 2 years prior
breed_wx<-readRDS('data/breedingwx_gridmet.rds')
mo_wx<-breed_wx%>%
  filter(year%in%keep_years & site=="mo")

breedlist <- lapply(mo_wx, function(x) {
  matrix(x, nrow = length(keep_sites), ncol = length(keep_years), byrow = TRUE)
})

#tmean
breedtmean<-cleandat(breedlist$tmean,clev=5,times=keep_years)
plotmag(wt(breedtmean$cdat[1,],times = keep_years))

res1<-coh(dat1=breedtmean$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res1<-bandtest(res1,c(2,4))
res1<-bandtest(res1,c(4,8))
res1p<-get_bandp(res1)

#precip
breedprcp<-cleandat(breedlist$rain_total,clev=5,times=keep_years)
plotmag(wt(breedprcp$cdat[1,],times = keep_years))

res2<-coh(dat1=breedprcp$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res2<-bandtest(res2,c(2,4))  
res2<-bandtest(res2,c(4,8))
res2p<-get_bandp(res2)

#coherence with breeding conditions 2 years prior
breedtmean2<-cleandat(breedlist$tmean2,clev=5,times=keep_years)
plotmag(wt(breedtmean2$cdat[1,],times = keep_years))

#tmean lag 2
res3<-coh(dat1=breedtmean2$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res3<-bandtest(res3,c(2,4))
res3<-bandtest(res3,c(4,8))
get_bandp(res3)

#precip
breedprcp2<-cleandat(breedlist$rain_total2,clev=5,times=keep_years)
plotmag(wt(breedprcp2$cdat[1,],times = keep_years))

res4<-coh(dat1=breedprcp2$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res4<-bandtest(res4,c(2,4))  
res4<-bandtest(res4,c(4,8))
get_bandp(res4)

#coherence with winter conditions
winter_wx<-readRDS('data/winterwx_gridmet.rds')
mowinter_wx<-winter_wx%>%
  filter(breed_year%in%keep_years & site=="mo")

winterlist <- lapply(mowinter_wx, function(x) {
  matrix(x, nrow = length(keep_sites), ncol = length(keep_years), byrow = TRUE)
})

#freeze thaw cycles
ftcycles<-cleandat(winterlist$ft_cycles,clev=5,times=keep_years)
plotmag(wt(ftcycles$cdat[1,],times = keep_years))

res5<-coh(dat1=ftcycles$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res5<-bandtest(res5,c(2,4)) 
res5<-bandtest(res5,c(4,8))
res5p<-get_bandp(res5) 

#freezing degree days
fdd<-cleandat(winterlist$fdd,clev=5,times=keep_years)
plotmag(wt(fdd$cdat[1,],times = keep_years))

res6<-coh(dat1=fdd$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res6<-bandtest(res6,c(2,4)) 
res6<-bandtest(res6,c(4,8))
res6p<-get_bandp(res6) 

#mean winter temp
tmean_djf<-cleandat(winterlist$tmean_djf,clev=5,times=keep_years)
plotmag(wt(tmean_djf$cdat[1,],times = keep_years))

res7<-coh(dat1=tmean_djf$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res7<-bandtest(res7,c(2,4)) 
res7<-bandtest(res7,c(4,8))
res7p<-get_bandp(res7) 

#freeze thaw cycles 1 year lag
ftcycles1<-cleandat(winterlist$ft_cycles1,clev=5,times=keep_years)
plotmag(wt(ftcycles1$cdat[1,],times = keep_years))

res8<-coh(dat1=ftcycles1$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res8<-bandtest(res8,c(2,4)) 
res8<-bandtest(res8,c(4,8))
get_bandp(res8) 

#freezing degree days 1 year lag
fdd1<-cleandat(winterlist$fdd1,clev=5,times=keep_years)
plotmag(wt(fdd1$cdat[1,],times = keep_years))

res9<-coh(dat1=fdd1$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res9<-bandtest(res9,c(2,4)) 
res9<-bandtest(res9,c(4,8))
get_bandp(res9) 

#mean winter temp 1 year lag
tmean_djf1<-cleandat(winterlist$tmean1,clev=5,times=keep_years)
plotmag(wt(tmean_djf1$cdat[1,],times = keep_years))

res10<-coh(dat1=tmean_djf1$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res10<-bandtest(res10,c(2,4)) 
res10<-bandtest(res10,c(4,8))
get_bandp(res10) 

#freeze thaw cycles 1 year lag
ftcycles2<-cleandat(winterlist$ft_cycles2,clev=5,times=keep_years)
plotmag(wt(ftcycles2$cdat[1,],times = keep_years))

res11<-coh(dat1=ftcycles2$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res11<-bandtest(res11,c(2,4)) 
res11<-bandtest(res11,c(4,8))
get_bandp(res11) 

#freezing degree days 1 year lag
fdd2<-cleandat(winterlist$fdd2,clev=5,times=keep_years)
plotmag(wt(fdd2$cdat[1,],times = keep_years))

res12<-coh(dat1=fdd2$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res12<-bandtest(res12,c(2,4)) 
res12<-bandtest(res12,c(4,8))
get_bandp(res12) 

#mean winter temp 2 year lag
tmean_djf2<-cleandat(winterlist$tmean2,clev=5,times=keep_years)
plotmag(wt(tmean_djf2$cdat[1,],times = keep_years))

res13<-coh(dat1=tmean_djf2$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res13<-bandtest(res13,c(2,4)) 
res13<-bandtest(res13,c(4,8))
get_bandp(res13) 

#coherence with drought and ENSO
winclim<-readRDS('data/winclim.rds')
moclim<-winclim%>%
  filter(year%in%keep_years)

climlist <- lapply(moclim, function(x) {
  matrix(x, nrow = length(keep_sites), ncol = length(keep_years), byrow = TRUE)
})

ensowin<-cleandat(climlist$winenso_avg,clev=5,times=keep_years)
plotmag(wt(ensowin$cdat[1,],times = keep_years)) 

res14<-coh(dat1=ensowin$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)
res14<-bandtest(res14,c(2,4)) 
res14<-bandtest(res14,c(4,8)) #significant, phase = -2.55 
res14p<-get_bandp(res14) 
-2.55/(2*pi)*8
plotphase(res14)

ensowinlagres14pensowinlag1<-cleandat(climlist$winenso_lag1,clev=5,times=keep_years)
plotmag(wt(ensowinlag1$cdat[1,],times = keep_years)) 

res15<-coh(dat1=ensowinlag1$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res15<-bandtest(res15,c(2,4)) 
res15<-bandtest(res15,c(4,8)) #significant, phase = 2.22; delay = 1.4-2.1 yrs but already a lag so 3.4-4.1
get_bandp(res15)
plotphase(res15)
#phasemean(res = res15,tsrange=c(4,8))

ensowinlag2<-cleandat(climlist$winenso_lag2,clev=5,times=keep_years)
plotmag(wt(ensowinlag2$cdat[1,],times = keep_years)) 

res16<-coh(dat1=ensowinlag2$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res16<-bandtest(res16,c(2,4)) 
res16<-bandtest(res16,c(4,8))
get_bandp(res16)
plotphase(res16)
#phasemean(res = res16,tsrange=c(4,8))

pdsi_avg<-readRDS('data/pdsi_avg.rds')
mopdsi<-pdsi_avg%>%
  filter(year%in%keep_years & state_div=="2302")

pdsi_list <- lapply(mopdsi, function(x) {
  matrix(x, nrow = length(keep_sites), ncol = length(keep_years), byrow = TRUE)
  })
mopdsi_lag2<-cleandat(pdsi_list$pdsi_lag2,clev=5,times=keep_years)
plotmag(wt(mopdsi_lag2$cdat[1,],times = keep_years)) 

res17<-coh(dat1=mopdsi_lag2$cdat,dat2=rasy_dt$cdat,times=keep_years,
         norm="powall",
         sigmethod="fast",
         nrand=10000,
         f0=1)

res17<-bandtest(res17,c(2,4)) #significant for 2-3,in phase
res17<-bandtest(res17,c(4,8))
res17p<-get_bandp(res17)

#test whether drought predicted counts for hydroperiod categegories
res17a<-coh(dat1=mopdsi_lag2$cdat[1:nrow(rasy_ephdt$cdat),],dat2=rasy_ephdt$cdat,times=keep_years,
           norm="powall",
           sigmethod="fast",
           nrand=10000,
           f0=1)

res17a<-bandtest(res17a,c(2,4)) #significant for 2-3,in phase
res17a<-bandtest(res17a,c(4,8))
get_bandp(res17a)

res17b<-coh(dat1=mopdsi_lag2$cdat[1:nrow(rasy_permdt$cdat),],dat2=rasy_permdt$cdat,times=keep_years,
            norm="powall",
            sigmethod="fast",
            nrand=10000,
            f0=1)

res17b<-bandtest(res17b,c(2,4)) #significant for 2-3,in phase
res17b<-bandtest(res17b,c(4,8))
get_bandp(res17b)

#combine results into table
tab2<-bind_rows(res1p,res2p,res5p,res6p,res7p,res14p,res17p)
tab2$Timescale<-rep(c("Short (2-4 yr)","Long (4-8 yr)"),7)
tab2$Period<-c(rep("Breeding",4),rep("Winter",10))
tab2$Variable<-c(rep("Tmean",2),rep("Prcp",2),rep("FT Cycles",2),rep("FDD",2),rep("Tmean",2),rep("ENSO",2),rep("PDSI",2))
tab2<-tab2%>%
  select(Variable,Period,Timescale,p_val,mn_phs)%>%
  mutate(pi_rad=abs(mn_phs/pi))%>%
  mutate(round(across(p_val:pi_rad),digits=3))
         
tab2
write.csv(tab2,'results/tab2.csv',row.names=F)

#plot coherences- should look at dashed line in comparison to black lines
source('code/coherence_plot.R')
tmean.coh<-plotmag_gg(res1)+labs(x="") #breed tmean
pcp.coh<-plotmag_gg(res2)+labs(x="",y="") #breed precip
ftcycle.coh<-plotmag_gg(res5)+labs(x="") #ft cycles
fdd.coh<-plotmag_gg(res6)+labs(x="",y="") #fdd
tmeanwin.coh<-plotmag_gg(res7)+labs(x="") #winter mean
enso.coh<-plotmag_gg(res14)+labs(y="") #enso
pdsi.coh<-plotmag_gg(res17) #drought

library(cowplot)
png('results/figs2.png',res=600,height=9,width=7,units="in")
plot_grid(tmean.coh,pcp.coh,ftcycle.coh,
          fdd.coh,tmeanwin.coh,enso.coh,pdsi.coh,
          ncol=2,labels=LETTERS[1:7])
dev.off()

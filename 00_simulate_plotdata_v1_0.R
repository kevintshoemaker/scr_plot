
# Script: generate plot data analogous to connectivity plots with locations for all captures

rm(list=ls())

# load packages -------

library(tidyverse)

# make 1d plot data -----
    # for testing on simplified 1d "plot"

sim_plotdata_1d <- function(ni,nv,s,p,xp,xs){
  t1 = rep(runif(ni,xs[1],xs[2]),each=nv)
  temp = data.frame(
    ind = rep(1:ni,each=nv),
    surv = rep(1:nv,ni),
    ax=t1 ,
    x= rnorm(length(t1),t1,s)
  )
  temp$inp = ifelse(temp$x>xp[1]&temp$x<xp[2],1,0) 
  temp$pcap = temp$inp*p
  temp$cap = rbinom(nrow(temp),1,temp$pcap)
  df_s=subset(temp,cap==1)
  df_s$ind = as.numeric(as.factor(df_s$ind))
  # df$y=1
  list(
    orig=temp,
    df=df_s
  )
}

# set.seed(2020)
# temp = sim_plotdata_1d(ni=100,nv=5,s=0.2,p=1,xp=c(-0.5,0.5),xs=c(-1.5,1.5))
# write_csv(temp$orig,"df_sim_all.csv")
# write_csv(temp$df,"df_sim_obs.csv")

sim_plotdata_2d = function(ninds,n_surv,sigma,p,xlim_p,xlim_s,ylim_p,ylim_s){
  
  # simulate plot data --------
  
      # generate activity centers
  activity_centers = cbind(x=do.call("runif",as.list(c(ninds,xlim_s))),y=do.call("runif",as.list(c(ninds,ylim_s))))
  
       # visualize activity centers
  plot(activity_centers,pch=15,cex=.3,col="darkgreen")
  polygon(c(xlim_p,rev(xlim_p)),rep(ylim_p,each=2),border="red",lty=2,lwd=2 )
  
      # generate locations at each survey
  # n=10000;a=c(0,0);s=0.3
  thisloc <- function(i,n,a,s){
    x = rnorm(n,0,s); y = rnorm(n,0,s)
    cbind(ind=i,surv=1:n, x=a[1]+x, y=a[2]+y )     
  }
  df = as.data.frame(do.call("rbind",lapply(1:ninds,function(t) thisloc(t,n_surv,activity_centers[t,],sigma)   ) ) )
  
  tovis = sample(1:ninds, 10)
  a = lapply(1:length(tovis), function(t) subset(df,ind==t)  )
  temp = sapply(a,function(t) points(t$x,t$y,col=rainbow(15)[sample(1:15,1)],pch=20))
  
   # determine if each plot is in the plot
  inplot_f <- function(x,y) all(do.call("between",as.list(c(x,xlim_p))),do.call("between",as.list(c(y,ylim_p))) )
  df$inplot = sapply(1:nrow(df),function(t) inplot_f(df$x[t],df$y[t]) )
  
  df$p = p*df$inplot
  
  # generate observations based on detection prob
  
  df$seen = rbinom(nrow(df),1,df$p)
  
  # observed data from this simulation (condition on being seen: analog to real data set) ---------
  
  obs_df <- subset(df,seen==1)[,c("ind","surv","x","y")]
  obs_df$ind <- as.numeric(as.factor(obs_df$ind))
  
  # write data to CSV
  list(
    orig = df,
    df = obs_df
  )
}

# # define inputs
# xlim_p=c(-0.5,0.5) ; ylim_p=c(-0.5,0.5); xlim_s=c(-1.5,1.5); ylim_s=c(-1.5,1.5)
# n_surv = 20; ninds = 500; p = 1; sigma = 0.3    # short term movement distance from activity center
# 
# temp = sim_plotdata_2d(ninds,n_surv,sigma,p,xlim_p,xlim_s,ylim_p,ylim_s)
# write.csv(temp$obs_df,file="scrtest_obs_r1.csv", row.names = F)  # observed data
# write.csv(temp$df,file="scrtest_real_r1.csv", row.names = F)   # true data


# end script ---------------


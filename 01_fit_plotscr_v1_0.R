
# Script: use plot data (real or generated) to estimate abundance using SCR

# NEXT STEPS: build 2d likelihood function and test it for bias at low sigma
#   explore the built in 1D integrator in stan?

# clear workspace -------

rm(list=ls())

# load packages ------------

library(tidyverse)
library(cmdstanr)
library(bayesplot)
options(mc.cores = 4) # Use multiple cores

# functions --------

## testing function= transform simulated data into capture history format.
make_ch <- function(df, xy=T){
  ni = max(df$ind)
  nocc = max(df$surv)
  ch = matrix(0,ni,nocc)
  nc = nrow(df)
  if(!xy){
    for(c in 1:nc) ch[df$ind[c],df$surv[c]] = 1
  }
  if(xy){
    ch= list(x=ch,y=ch)
    for(c in 1:nc){ch$x[df$ind[c],df$surv[c]] = df$x[c]; ch$y[df$ind[c],df$surv[c]] = df$y[c] }
  }
  ch
}

# source simulation scripts --------------

source("00_simulate_plotdata_v1_0.R")

# read and prep data ----------

# df = read.csv("scrtest_obs_r1.csv")

## one dimensional data for testing --------

# {
#   if(!exists("seed")) seed=2025
#   seed=seed+1
#   set.seed(seed)
#   ni=100
#   nv=5
#   sigma=0.25
#   p0=0.75
#   nq=50
#   xlim_s = c(-1.5,1.5)  # 
#   xlim_p = c(-0.5,0.5)
#   # ni=ni;nv=nv;s=sigma;p=p0;xp=xlim_p;xs=xlim_s
#   temp <- sim_plotdata_1d(ni=ni,nv=nv,s=sigma,p=p0,xp=xlim_p,xs=xlim_s)
#   orig = temp$orig
#   df=temp$df
# }

## 2d data for testing ------------
{
  # if(!exists("seed")) seed=2025
  # seed=seed+1
  # set.seed(seed)
  ni=500
  nv=3
  sigma=0.05
  p0=0.75
  nq=50
  xlim_s = c(-1.5,1.5)  # 
  xlim_p = c(-0.5,0.5)
  ylim_s = c(-1.5,1.5)  # 
  ylim_p = c(-0.5,0.5)
  # ni=ni;nv=nv;s=sigma;p=p0;xp=xlim_p;xs=xlim_s
  temp <- sim_plotdata_2d(ni,nv,sigma,p0,xlim_p,xlim_s,ylim_p,ylim_s)
  orig = temp$orig
  df=temp$df
}

# compile stan model --------

mod <- cmdstan_model("scrplot_stan_v1_03.stan") # Compile stan model

# bundle stan data ------------

stan_data <- list(   # bundle data for stan
  n_ind = length(unique(df$ind)),  #ni, #length(unique(df$ind)),   #  condition on first capture for now
  n_surv = max(df$surv),
  n_cap = nrow(df),
  xlim_p = c(-0.5,0.5),
  ylim_p = c(-0.5,0.5),
  xlim_s=c(-1.5,1.5),
  ylim_s=c(-1.5,1.5),
  cap_i = df$ind,
  cap_s = df$surv,
  cap_x = df$x,
  cap_y = df$y,
  n_quad1d = 12    # for integrating across activity centers
)
# stan_data


# run stan ----------

fit <- mod$sample(
  data = stan_data,
  chains = 4,
  iter_warmup = 500,
  iter_sampling = 500    
)
fit

fit$summary()
samples <- fit$draws(format="draws_df")    # extract samples

samples$sig_xy
samples$p0

# look at results -----

names(samples)
# mcmc_trace(samples,"logp")  
mcmc_trace(samples,"p0")
quantile(samples$p0,c(0.05,0.5,0.95)) 
# mcmc_trace(samples,"sig_xy_l")
mcmc_trace(samples,"sig_xy")
quantile(samples$sig_xy,c(0.05,0.5,0.95))   # overestimating for small sigma less than around 30. 
# mcmc_dens(samples,"sig_dist")

setdiff(1:ni,unique(df$ind))

thisi = 4
# mcmc_trace(samples,sprintf("a_x[%s]",thisi))   
# quantile(samples[[sprintf("a_x[%s]",thisi)]],c(0.05,0.5,0.95))

# samples[[sprintf("p_on[%s]",thisi)]]
# quantile(samples[[sprintf("p_on[%s]",thisi)]],c(0.05,0.5,0.95))

# mcmc_trace(samples,sprintf("a_y[%s]",thisi))
# mcmc_trace(samples,sprintf("p[%s]",thisi))


p = mcmc_dens(samples,"N")
mean(samples$N)
quantile(samples$N, c(0.025,0.5,0.975))

real_dat = orig
# real_N= length(unique(real_dat$ind[real_dat$inplot==1]))
real_N = max(real_dat$ind)

p+
  # xlim(c(0,200)) +
  geom_vline(xintercept = real_N, col="darkred",lwd=2)


nrow(df)


mcmc_dens(samples,"sig_xy") +
  geom_vline(xintercept = sigma, col="darkred",lwd=2)

mcmc_dens(samples,"p0") +
  geom_vline(xintercept = p0, col="darkred",lwd=2)

# a0 = make_ch(df,F)   # for testing
# a = make_ch(df,T)
# chx=a$x;chy=a$y




# end script --------------







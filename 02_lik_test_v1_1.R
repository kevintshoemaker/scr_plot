
# FOR TESTING: R-based likelihood functions to explore likelihood surface and evaluate biases etc. 

# NOTE: try adding log factorial of the number of captures to the likelihood?

rm(list=ls())

# load packages --------------

library(tidyverse)
library(matrixStats)
library(VGAM)
library(Rmpfr)
library(ggplot2)
library(fdrtool)

# source simulation scripts --------------

source("00_simulate_plotdata_v1_0.R")

# helper functions -----------

  ## function for safely working with log probabilities
log_diff_exp <- function(a, b) {   # Calculate using log1mexp for stability
  if (a == b){
    return(-Inf)
  }else if (a<b){
    stop("a must be gt b")
  }else{
    return(a + log1p(-exp(b - a)) )
  }
}
# exp(log_diff_exp(log(1),log(0.01)))

## function for determining if a point is in or out of the plot
infunc1d = function(x,xp,sigl){
  halfdist = (xp[2] - xp[1]) / 2
  ctr = xp[1] + halfdist
  thisdistx = -abs(x-ctr) + c(-halfdist,halfdist)
  log_diff_exp( pnorm(thisdistx[2],0,exp(sigl),log=T), pnorm(thisdistx[1],0,exp(sigl),log=T) )    # use symmetry
}
# exp(infunc1d(0.15,xlim_p,log(0.87)))

infunc2d = function(x,y,hdx,hdy,ctrx,ctry,xp,yp,sigl){
  thisdistx = -abs(x-ctrx) + c(-hdx,hdx)
  thisdisty = -abs(y-ctry) + c(-hdy,hdy)
  log_diff_exp( pnorm(thisdistx[2],0,exp(sigl),log=T), pnorm(thisdistx[1],0,exp(sigl),log=T) ) +
    log_diff_exp( pnorm(thisdisty[2],0,exp(sigl),log=T), pnorm(thisdisty[1],0,exp(sigl),log=T) ) # use symmetry
}
# exp(infunc2d(0.15,0.15,0.5,0.5,0,0,c(-0.5,0.5),c(-0.5,0.5),log(0.87)))


# nq1=5;xp=c(-0.5,0.5);yp=c(-0.5,0.5);xs=c(-1.5,1.5);ys=c(-1.5,1.5)
global_ll <- function(nq1,xp,yp,xs,ys){
  ret = list()
  ret$hdx = (xp[2] - xp[1]) / 2    # distance from center to edge in x direction
  ret$hdy = (yp[2] - yp[1]) / 2    # distance from center to edge in x direction
  ret$ctrx = xp[1] + ret$hdx
  ret$ctry = yp[1] + ret$hdy
  incx = (xs[2]-ret$ctrx)/nq1   
  incy = (ys[2]-ret$ctry)/nq1
  ret$x_seq = ret$ctrx+incx/2 + 0:(nq1-1) * incx    # # range of true distances of activity center from center
  ret$y_seq = ret$ctry+incy/2 + 0:(nq1-1) * incy
  ret$nq = nq1*nq1
  ret$q = expand.grid(x=ret$x_seq,y=ret$y_seq)
  
  ret$quad_prob = rep(1/ret$nq,ret$nq)
  ret$xp = xp ; ret$yp = yp
  ret$xs = xs ; ret$ys = ys
  
  return(ret)
}
g=global_ll(5,c(-0.5,0.5),c(-0.5,0.5),c(-1.5,1.5),c(-1.5,1.5))

# nv=4;sigl=log(0.01);plgt=qlogis(0.8)
pre_ll <- function(g=g,nv,sigl,plgt){
  ret=list()
  ret$logp = plgt + Rmpfr::log1mexp(-plogis(plgt,log.p = T))   # convert logit to log log inv logit
  ret$sigl = sigl
  # prob of being observed in plot per visit
  ret$q <- g$q
  ret$q$lp_in = sapply(1:nrow(g$q),function(t) infunc2d(g$q$x[t],g$q$y[t],g$hdx,g$hdy, 
                                                        g$ctrx,g$ctry, g$xp, g$yp, ret$sigl) )
  if(any(ret$q$lp_in==0)) ret$q$lp_in[which(ret$q$lp_in==0)] = -exp(-700)  
  ret$q$lp_off = Rmpfr::log1mexp(-ret$q$lp_in)  #log1mexp(-lp_in)
  if(any(ret$q$lp_off==0)) ret$q$lp_off[which(ret$q$lp_off==0)] = -exp(-700) 
  # ggplot(ret$q,aes(x,y,fill=lp_in)) + geom_tile()  # prob of being in plot at any one visit
  # ggplot(ret$q,aes(x,y,fill=lp_off)) + geom_tile()  # prob of being in plot at any one visit
  
  ret$q$lp_cap = ret$q$lp_in + ret$logp       # log prob of capture across all possible activity centers
  ret$q$lp_miss= Rmpfr::log1mexp(-ret$q$lp_cap)    # log prob of not seen (either on plot and not captured or off plot)
  if(any(ret$q$lp_miss==0)) ret$q$lp_miss[which(ret$q$lp_miss==0)] = -exp(-700) 
  # ggplot(ret$q,aes(x,y,fill=lp_cap)) + geom_tile()
  # ggplot(ret$q,aes(x,y,fill=lp_miss)) + geom_tile()
  
  # prob of detecting individual at least once for each potential activity center
  ret$q$lp_star_quad = Rmpfr::log1mexp( -nv * ret$q$lp_miss)   # this is the same for all individuals for a given sigma- need to compute prob
  # if(any(ret$q$lp_star_quad==0)) ret$q$lp_star_quad[which(ret$q$lp_star_quad==0)] = -exp(-700)
  # ggplot(ret$q,aes(x,y,fill=lp_star_quad)) + geom_tile()
  ret$lp_star = logSumExp(ret$q$lp_star_quad + log(g$quad_prob))  # probability of seeing an individual 
  ret$nv = nv
  return(ret)
}
# p = pre_ll(g,3,log(0.25),qlogis(0.8))

  ## function for computing the likelihood of the data for a single individual
# thisind = 1
# df_sub= subset(df,ind==thisind)
# d=df_sub;nv=nv;sigl=log(sigma);p_l=qlogis(p0);nq=nq;xp=xlim_p;xs=xlim_s
# sigl=log(0.3); p_l=qlogis(0.8)
# di=df_sub
# g; p;di
ind_ll <- function(g,pre,di){
  ncap = nrow(di)
  xloc = di$x      # observed x locations for this individual
  yloc = di$y
  signx = sign(mean(xloc)) 
  signy = sign(mean(yloc)) 
  distsx = t(sapply(xloc, function(t) abs(signx*t-pre$q$x ) ))   # dimension: caps by quads
  distsy = t(sapply(yloc, function(t) abs(signy*t-pre$q$y ) ))   # dimension: caps by quads
  # dim(dists)  
  # likelihood
  llq = rep(0,g$nq)
  theta = sqrt(pi/2)/exp(pre$sigl);c=1
  if(ncap>0){
    for(c in 1:ncap){      # note: maybe discretize the normal density per the quadrature
      llq = (llq + pre$logp) + dhalfnorm(distsx[c,],theta,log = T) + dhalfnorm(distsy[c,],theta,log = T)   
    } 
  } 
  if((pre$nv-ncap)>0) for(nc in 1:(pre$nv-ncap)) llq = llq + pre$q$lp_miss
  llq = llq + lfactorial(pre$nv) - lfactorial(pre$nv-ncap)
  # q=pre$q
  # q$llq = llq
  # ggplot(q,aes(x,y,fill=llq)) + geom_tile()
  # 
  logSumExp(llq + log(g$quad_prob)) -  pre$lp_star   # conditional  
}
# ind_ll(g,p,d)

## full likelihood function
pars=c(log(0.1),qlogis(0.8));gl=g
full_ll = function(pars,gl,nv,d){   # p,
  allinds= sort(unique(d$ind))  # 1:ni # sort(unique(d$ind))  #   
  ninds = length(allinds)
  pre = pre_ll(g=gl,nv=nv,sigl=pars[1],plgt=pars[2])
  ind_lls = sapply(allinds, function(t){
    di= subset(d,ind==t);
    ind_ll(g=gl,p=pre,di=di)}  )
  ind_lls
  sum(ind_lls)
  # ll = 0.0; i=1
  # for(i in 1:ninds){
  #   thisdf = subset(d,ind==allinds[i])
  #   g=gl;p=p;d=d
  #   ll = ll + ind_ll(gl,p,d=thisdf) 
  # }
  # ll
}

# read in test data --------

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

{
  if(!exists("seed")) seed=2025
  seed=seed+1
  set.seed(seed)
  ni=100
  nv=10
  sigma=0.1
  p0=0.75
  nq=20
  xlim_s = c(-1.5,1.5)  #
  xlim_p = c(-0.5,0.5)
  ylim_s = c(-1.5,1.5)  #
  ylim_p = c(-0.5,0.5)
  # ni=ni;nv=nv;s=sigma;p=p0;xp=xlim_p;xs=xlim_s
  temp <- sim_plotdata_2d(ninds=ni,n_surv=nv,sigma=sigma,p=p0,xlim_p=xlim_p,xlim_s=xlim_s,
                          ylim_p=ylim_p,ylim_s=ylim_s )
  orig = temp$orig
  df=temp$df
}

# likelihood analysis- --------

## assess individual likelihood ----------

g = global_ll(nq,xlim_p,ylim_p,xlim_s,ylim_s)

thisind = 1
df_sub= subset(df,ind==thisind)
di=df_sub ; d=df
sigl=log(.1); plgt=qlogis(.88)
pre = pre_ll(g,nv,sigl,plgt)
ind_ll(g,pre,di)

allinds=unique(df$ind)
ind_lls = sapply(allinds, function(t){di= subset(df,ind==t) ; ind_ll(g,pre,di) }  )
ind_lls
sum(ind_lls)

## assess full likelihood -------

pars=c(log(.01),qlogis(0.88));gl=g;nv=nv;d=df
full_ll(pars=pars,gl=g,nv=nv,d=df)  

## visualize likelihood surface -------

sigseq = seq(0.02,0.5,length=25)
pseq = seq(0.4,0.95,length=25)
likdf = as.data.frame(expand.grid(sig=sigseq,p=pseq))
likdf$sigl = log(likdf$sig)
likdf$pl = qlogis(likdf$p)
likdf$LL = sapply(1:nrow(likdf),function(t) full_ll(pars=unlist(likdf[t,c("sigl","pl")]), gl=g, nv=nv, d=df) )
max(likdf$LL,na.rm=T)
maxLL=max(likdf$LL)
LL_plot_2D <- ggplot(likdf,mapping =aes(x=sig,y=p)) +  # Visualize the likelihood surface
  geom_raster(aes(fill=LL)) +
  geom_contour(aes(z=LL),breaks=seq(maxLL-25,maxLL,10) ,lwd=1.2) +
  geom_contour(aes(z=LL),breaks=maxLL-(qchisq(0.95,2)/2),lwd=2,col="black") +
  scale_fill_gradient(limits=c(maxLL-100,maxLL))
LL_plot_2D + annotate("text", x = sigma, y = p0, label = c("X"))


## find MLE ------------

opt = optim(fn=full_ll,par=c(-1,-1),control= list(fnscale=-1), gl=g, nv=nv, d=df)
exp(opt$par[1])  # sigma
plogis(opt$par[2])   # detection


## Old testing code ----------

   # plot likelihood slice for sigma
# liks = sapply(seq(0.1,0.8,length=25),function(t) full_ll(pars=c(t,p0),d=df,nv=nv,nq=50,    # p=p0,
#                                               xp=xlim_p,xs=xlim_s)  )
# plot(seq(0.05,0.8,length=25),liks,type="l")
# 
#    # plot likelihood slice for p
# liks = sapply(seq(0.2,0.95,length=25),function(t) full_ll(pars=c(sigma,t),d=df,nv=nv,nq=50,    # p=p0,
#                                                          xp=xlim_p,xs=xlim_s)  )
# plot(seq(0.05,0.8,length=25),liks,type="l")

# optimize(f=full_ll,interval=c(0.1,0.8),maximum=T,    # for 1d optimization
         # p=p0,d=df,nv=nv,nq=100,xp=xlim_p,xs=xlim_s)




# For sig = 0.2: -29.95365
# For sig = 0.3: -120.9666


# end script -----------

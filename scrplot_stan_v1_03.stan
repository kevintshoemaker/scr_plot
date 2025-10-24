// template taken from: https://github.com/mbjoseph/scr-stan/blob/master/ch05/scr0-data-augmentation.stan

// this version adds consideration of combinatorics in the likelihood

functions {
  real signnum(real x) {
    return x < 0.0 ? -1.0 : 1.0;
  }
  
  vector infunc(real sigl, vector xq, vector yq, 
                real hdx, real hdy, real ctrx,real ctry, int nq){
    vector[nq] thislp;
    row_vector[2] thisdistx,thisdisty;
    real xpart,ypart;
    for(q in 1:nq){
      thisdistx = rep_row_vector(-abs(xq[q]-ctrx),2) + [-hdx,hdx];
      thisdisty = rep_row_vector(-abs(yq[q]-ctry),2) + [-hdy,hdy];
      xpart = log_diff_exp( normal_lcdf(thisdistx[2] | 0,exp(sigl)), 
                                   normal_lcdf(thisdistx[1] | 0,exp(sigl)) );
      ypart = log_diff_exp( normal_lcdf(thisdisty[2] | 0,exp(sigl)), 
                                   normal_lcdf(thisdisty[1] | 0,exp(sigl)) );
      thislp[q] = xpart + ypart;    // use symmetry
    }
    return thislp;
  }
}

data {
  int<lower = 1> n_ind;   // number of inds observed 
  int<lower = 1> n_surv;  // number of survey days
  int<lower = 1> n_cap;   // total number of captures
  vector[2] xlim_p,xlim_s;  // plot boundaries and study area boundaries
  vector[2] ylim_p,ylim_s;
  array [n_cap] int<lower = 1, upper = n_ind> cap_i;  // index of individual
  array [n_cap] int<lower = 1, upper = n_surv> cap_s;  // index of survey
  vector [n_cap] cap_x,cap_y;    // location of each capture
  int<lower=1> n_quad1d;   // number of quadrature points in each dimension
}

transformed data {
  
  // make the quadrature points
  int n_quad = n_quad1d * n_quad1d;  // total number of quadrature points
  
  real halfdist_x = (xlim_p[2] - xlim_p[1]) / 2.0;   //  distance from center to edge
  real halfdist_y = (ylim_p[2] - ylim_p[1]) / 2.0;   //  distance from center to edge
  real ctr_x = xlim_p[1] + halfdist_x;     // centerpoint in the x direction
  real ctr_y = ylim_p[1] + halfdist_y;     // centerpoint in the y direction
  real inc_x = (xlim_s[2]-ctr_x)/n_quad1d;     // separation of quadrature points in x direction
  real inc_y = (ylim_s[2]-ctr_y)/n_quad1d;     // separation of quadrature points in y direction
  vector [n_quad] quad_x, quad_y, quad_prob;
  int counter = 1;
  for(qx in 1:n_quad1d){
    for(qy in 1:n_quad1d){
      quad_x[counter] = (ctr_x + 0.5*inc_x) + (qx-1)*inc_x;
      quad_y[counter] = (ctr_y + 0.5*inc_y) + (qy-1)*inc_y;
      quad_prob[counter] = 1.0/n_quad;
      counter += 1;
    }
  }
  
  // compute mean location for all individuals
  vector [n_ind] mean_cap_x = rep_vector(0.0,n_ind);
  vector [n_ind] mean_cap_y = rep_vector(0.0,n_ind);
  vector [n_ind] n_cap_ind = rep_vector(0.0,n_ind);
  for(c in 1:n_cap){
    mean_cap_x[cap_i[c]] += cap_x[c];   // intermediate step: sum the x and y coordinates for each ind
    mean_cap_y[cap_i[c]] += cap_y[c];
    n_cap_ind[cap_i[c]] += 1.0;    // number of captures per individual
  }
  
  for(i in 1:n_ind){
    mean_cap_x[i] = mean_cap_x[i] / n_cap_ind[i];
    mean_cap_y[i] = mean_cap_y[i] / n_cap_ind[i];
  }
  
  // make capture history arrays
  real signx, signy;
  array[n_ind,n_surv] int y_ch = rep_array(0,n_ind,n_surv);
  array[n_ind,n_surv] int y_ch_ndx = rep_array(0,n_ind,n_surv);
  array[n_cap] vector[n_quad] y_dist2x, y_dist2y;
  array[n_ind] int y_ncap = rep_array(0,n_ind);
  for(c in 1:n_cap){
    y_ncap[cap_i[c]] += 1;
    y_ch[cap_i[c],cap_s[c]] = 1;
    y_ch_ndx[cap_i[c],cap_s[c]] = c;
    signx = signnum(mean_cap_x[cap_i[c]]); 
    signy = signnum(mean_cap_y[cap_i[c]]);
    y_dist2x[c] = abs(signx*cap_x[c] - quad_x)^2;  // the squared distance of the observed point from each possible activity center  abs(sign*t-x_seq )
    y_dist2y[c] = abs(signy*cap_y[c] - quad_y)^2; 
  }
  
  real halfnorm_const = 0.5 * (log(2) - log(pi()));
}


parameters {
  real p_l;    // baseline prob det - on logit scale
  real sig_xy_l;   // define range of daily activity from activity center in any direction. Log scale
}

transformed parameters {
  real ll = 0.0;   // log likelihood accumulator
  real p0 = inv_logit(p_l);
  real logp = log_inv_logit(p_l);    //p_l + log1m(p0);  //   l convert logit prob to log prob
  real sig_xy = exp(sig_xy_l); 
  real lp_star;
  
  {  // closed scope- do not monitor
    vector[n_quad] lp_in = infunc(sig_xy_l, quad_x,quad_y, 
                                   halfdist_x,halfdist_y, ctr_x,ctr_y, n_quad);   // for each activity center, probability of being on plot
    vector[n_quad] lp_off = log1m_exp(lp_in);
    vector[n_quad] lp_cap = lp_in + rep_vector(logp,n_quad);
    vector[n_quad] lp_miss = log1m_exp(lp_cap);
    lp_star = log_sum_exp(log1m_exp( n_surv * lp_miss) + log(quad_prob));   // move to ind loop when ind level covs are included
    vector[n_quad] ll_quad;
    for (i in 1:n_ind) {
      ll_quad = log(quad_prob);  // initialize log likelihood for each possible activity center
      for(s in 1:n_surv){
        if(y_ch[i,s]==1){     // if captured at this occasion  
          ll_quad = ll_quad + rep_vector(logp,n_quad) + 
                (halfnorm_const - sig_xy_l - (y_dist2x[y_ch_ndx[i,s]]/(2.0*sig_xy^2)) ) +
                (halfnorm_const - sig_xy_l - (y_dist2y[y_ch_ndx[i,s]]/(2.0*sig_xy^2)) );
        } 
        if(y_ch[i,s]==0){
          ll_quad = ll_quad + lp_miss; 
        } 
      }  // end loop through surveys
      
      ll_quad = ll_quad + lgamma(n_surv+1) - lgamma(n_surv - y_ncap[i] + 1);   // account for combinatorics
      
      ll += log_sum_exp(ll_quad) -  lp_star;   // condition on at least one capture of this individual (ala Huggins closed capture approach)
    } // end loop through inds
  } // end closed scoping
} // end transformed params

model {
  // priors
  sig_xy_l ~ normal(-2,1); //exponential(1);  // 
  p_l ~ normal(0,0.5);
  // likelihood of capture history and location data
  target += ll;
}

generated quantities {
  real p_ind = exp(lp_star);   // probability of observing each individual
  real N = n_ind*(1/p_ind);   // horvitz thompson estimator of abundance [total number on the plot in at least one capture occasion]
}

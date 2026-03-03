data {
  int sites; 
  int pairs;

  vector[pairs] dissim;
  vector[pairs] sd_dissim;
  vector[pairs] nvc_diff;
  vector[pairs] geo_dist;
  vector[pairs] ysf;

  array[pairs] int<lower=1> site1_ID;
  array[pairs] int<lower=1> site2_ID;
}

parameters {
  real alpha_mu;  // Intercept
  
  real geo_dist_b;     // Beta for geo_dist
  real geo_dist_sq_b;  // Beta for geo_dist squared
  real nvc_diff_b;     // Beta for nvc_diff
  real ysf_b;          // Beta for ysf
  real ysf_x_nvc_b;    // Beta for interaction: ysf x nvc_dff
  
  real<lower=0> sigma_site;     // SD for site-specific random effect
  real<lower=0> sigma;          // Process variance
  vector[sites] sigma_site_nc;  // Noncentered random effect
  
}

transformed parameters {
  vector[sites] alpha_site;
  real linear_diss[pairs];
  vector[pairs] mu;
  vector[pairs] tot_sd;
  
  for (i in 1:sites){
    alpha_site[i] = sigma_site * sigma_site_nc[i]; // site random effect
  }

  for (i in 1:pairs){
      // predicted dissim
      linear_diss[i] = alpha_mu + alpha_site[site1_ID[i]] + alpha_site[site2_ID[i]] + 
                       geo_dist_b * geo_dist[i] + 
                       geo_dist_sq_b * square(geo_dist[i]) + 
                       nvc_diff_b * nvc_diff[i] + 
                       ysf_b * ysf[i] + 
                       ysf_x_nvc_b * (ysf[i] * nvc_diff[i]);
                       
      mu[i] = inv_logit(linear_diss[i]);
                       
      // Combine the process error (sigma) with measurement error (sd_dissim)
      tot_sd[i] = sqrt(square(sd_dissim[i]) + square(sigma));                 
  }

}
model {
  // Likelihood: 

  // Derived parameter uncertainty
  for (i in 1:pairs){
    dissim[i] ~ normal(mu[i], tot_sd[i]);
  }

  // Priors :
  alpha_mu ~ logistic(0, 1);
  
  geo_dist_b ~ normal(0, 1);
  geo_dist_sq_b ~ normal(0, 1);
  nvc_diff_b ~ normal(0, 1);
  ysf_b ~ normal(0, 1);
  ysf_x_nvc_b ~ normal(0,1);
  
  sigma ~ gamma(1,1);
  sigma_site ~ gamma(1,1);
  sigma_site_nc ~ normal(0,1);
}

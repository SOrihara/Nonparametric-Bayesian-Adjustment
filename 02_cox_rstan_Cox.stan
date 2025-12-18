data{
  int<lower=1> NN;
  int<lower=1> ll;
  vector[NN] AA;
  vector[NN] ZZ1;
  vector[NN] ZZ2;
  int<lower=0, upper=1> dd[NN];
  int<lower=1> ss[NN];
  int<lower=1> KK[ll];
  int<lower=1> NN_k[ll];
}

parameters{
  real betaa;
  real beta1;
  real beta2;
  real<lower=0> lambda1;
  real<lower=0> lambda2;
}

transformed parameters{
  vector[NN] ln_cox;
  ln_cox = AA * betaa + ZZ1 * beta1 + ZZ2 * beta2;
}

model{
  for(kk in 1:ll){
    vector[NN_k[kk]] ln_cox_k;
    int dd_k[NN_k[kk]];
    int idx = 1;
    
    for(ii in 1:NN){
      if(ss[ii] == KK[kk]){
        ln_cox_k[idx] = ln_cox[ii];
        dd_k[idx] = dd[ii];
        idx += 1;
      }
    }
    for(ii in 1:NN_k[kk]) target += dd_k[ii]*(ln_cox_k[ii]-log_sum_exp(ln_cox_k[ii:NN_k[kk]]));
  }
  target += normal_lpdf(betaa|0,sqrt(2)) + normal_lpdf(beta1|0,sqrt(2*lambda1^2)) + normal_lpdf(beta2|0,sqrt(2*lambda2^2)) + cauchy_lpdf(lambda1|0,1) + cauchy_lpdf(lambda2|0,1);
}



rm(list=ls())
rootpath <- ###


##### It is necessary for only the first time #####
# install.packages(paste(rootpath, "/fastdCRP_1.0.tar.gz", sep = ""), repos = NULL, type = "source")
# remove.packages("fastdCRP")
# install.packages('./fastdCRP_1.0.tar.gz', repos = NULL, type = "source")
##############################################


library(Rcpp)
library(MASS)
library(rstan)
library(nimble)
library(survival)
library(fastdCRP)

stmodel_1 <- stan_model(file = paste(rootpath, "/02_cox_rstan_Cox.stan", sep = ""))

SceN <- as.numeric(commandArgs(trailingOnly = T)[1])
# 11, 12, 13, 14, 21, 22, 23, 24

kekka_func <- function(read, out, nn, KK){
  DD <- read.csv(paste(rootpath, read, sep = ""))[, -1]
  
  # nn <- 800
  # KK <- 20
  
  
  ### From here, doParallel ###
  library(doParallel)
  cores <- getOption("mc.cores",detectCores()/2)
  cl <- makeCluster(cores)
  registerDoParallel(cl)
  
  
  # tic()
  kekka_sum <- matrix(0, nrow=KK, ncol=25)
  for(ii in 1:KK){
    DD1 <- DD[DD$kk == ii,][1:nn,]
    DD1 <- DD1[order(DD1$TT),]
    
    
    AA <- DD1$AA; TT <- DD1$TT; dd <- DD1$dd
    ZZ1 <- DD1$ZZ1; ZZ2 <- DD1$ZZ2
    UU <- DD1$UU
    
    
    ## Simple Cox regression
    kekka_1 <- summary(coxph(Surv(TT, dd) ~ AA + ZZ1 + ZZ2 + strata(UU), data = DD1))[[7]]
    kekka_2 <- summary(coxph(Surv(TT, dd) ~ AA + ZZ1 + ZZ2, data = DD1))[[7]]
    
    ## 2SPS & SRI
    AA1_fit <- lm(AA ~ ZZ1, data = DD1)
    AA2_fit <- lm(AA ~ ZZ1 + ZZ2, data = DD1)
    kekka_3 <- summary(coxph(Surv(TT, dd) ~ AA1_fit$fit + ZZ1 + ZZ2, data = DD1))[[7]]
    kekka_4 <- summary(coxph(Surv(TT, dd) ~ AA + AA2_fit$resi + ZZ1 + ZZ2, data = DD1))[[7]]
    
    
    ## General & nonparametric Bayes-based proposed method
    rep <- 1200;  burn <- 200
    
    beta_post <- matrix(0, ncol=3, nrow=rep - burn)
    lambda_post <- matrix(0, ncol=2, nrow=rep - burn)
    # alphaZ1_post <- matrix(0, ncol=1, nrow=rep - burn)
    sigma.aa_post <- gam_post <- II_st_post <- rep(0, nrow=rep - burn)
    
    
    ### Initial parameter values (fixed)
    aa <- 0.01; bb <- 100
    sigma.z <- sqrt(5)
    nu <- 50; sigma0 <- sqrt(1)
    
    ### Initial cluster ID (CRP)
    gam <- rgamma(1, aa + 50, bb)
    kk_ini <- 1
    while(kk_ini == 1){
      ss <- rCRP(1, conc = gam, size = nn)
      kk_ini <- length(unique(ss));  # kk_ini
    }
    kk <- kk_max <- kk_max_ <- length(unique(ss))
    
    
    for(ll in 1:rep){
      if(ll==1){
        ### Initial values
        lambda <- c(2,2)
        beta <- rnorm(3, 0, sd = sqrt(2)*c(1, lambda^2))
        alpha0 <- rnorm(kk, 0, sd = sigma.z)
        alphaZ1 <- rnorm(1, 0, sd = sigma.z)
        alphaZ2 <- rnorm(kk, 0, sd = sigma.z)
        sigma.aa <- sqrt(1/rgamma(1, nu/2, (nu*sigma0^2)/2))
        # sigma.aa <- sqrt(sigma0^2)
      }
      if(ll >= 2 & kk_max_ < kk_max){
        alpha0 <- c(alpha0, alp0_up)
        alphaZ2 <- c(alphaZ2, alpZ2_up)
      }
      
      
      ### Sampling for parameters of exposure distribution
      WW2 <- cbind(ZZ1)
      WW2_crs <- crossprod(WW2)
      Sig2 <- solve(WW2_crs + sigma.aa^2/sigma.z^2*diag(ncol(WW2)))
      ln <- numeric(nn); for(mm in unique(ss)) ln[ss==mm] <- alpha0[mm] + alphaZ2[mm]*ZZ2[ss==mm]
      mu2 <- c(Sig2 %*% crossprod(WW2, (AA - ln)))
      alphaW <- mvrnorm(1, mu2, (sigma.aa^2)*Sig2)
      alphaZ1 <- alphaW[1]
      
      
      ### Sampling for parameters of unmeasured confounder distribution (nonparametric Bayes procedure)
      for(mm in unique(ss)){
        if(sum(ss==mm) >= 2){
          DD_sb <- DD1[ss==mm, ]
          
          WW1 <- cbind(1, DD_sb$ZZ2)
          WW1_crs <- crossprod(WW1)
          Sig1 <- solve(WW1_crs + sigma.aa^2/sigma.z^2*diag(ncol(WW1)))
          mu1 <- c(Sig1 %*% crossprod(WW1, (DD_sb$AA - alphaZ1 * DD_sb$ZZ1)))
          alphaW <- mvrnorm(1, mu1, (sigma.aa^2)*Sig1)
          alpha0[mm] <- alphaW[1]; alphaZ2[mm] <- alphaW[2]
        }
      }
      
      
      ### Sampling for parameters of variance component
      SSR <- sum((AA - (ln + alphaZ1*ZZ1))^2)
      sigma.aa <- sqrt(1/rgamma(1, (nu + nn)/2, (nu*sigma0^2 + SSR)/2))
      
      
      ### Sampling for parameters of CPHM (general Bayes procedure)
      data1 <- list(NN = nn, AA=DD1$AA, dd=DD1$dd, ZZ1=DD1$ZZ1, ZZ2=DD1$ZZ2, 
                    ss=ss, KK=unique(ss), ll=length(unique(ss)), NN_k=table(factor(ss, levels = unique(ss))))
      fit1 <- suppressWarnings(
              sampling(stmodel_1, data=data1, pars=c("betaa", "beta1", "beta2", "lambda1", "lambda2"),
                       init = function() list(betaa = beta[1], beta1 = beta[2], beta2 = beta[3], lambda1 = lambda[1], lambda2 = lambda[2]),
                       chain = 1, iter = 2, warmup = 1, thin = 1,
                       refresh = F, show_messages = F)
              )
      kk1 <- extract(fit1)
      beta <- c(mean(kk1$betaa), mean(kk1$beta1), mean(kk1$beta2))
      lambda <- c(mean(kk1$lambda1), mean(kk1$lambda2))
      
      
      ### Updating cluster IDs
      ss_ <- ss
      if(ll==1 || kk_max_ < kk_max)   kk_tmp <- kk_max + 1
      else if(kk_max_ == kk_max)   kk_tmp <- kk_max
      alp0_up <- rnorm(1, 0, sd = sigma.z); alpZ1_up <- rnorm(1, 0, sd = sigma.z); alpZ2_up <- rnorm(1, 0, sd = sigma.z)
      
      ln_mat <- c(cbind(DD1$AA, DD1$ZZ1, DD1$ZZ2)%*%beta)
      
      
      results_inner <- foreach(jj = 1:nn, .combine = 'rbind', .packages = c('Rcpp', 'fastdCRP')) %dopar% {
        DD_jj <- DD1[jj, ]
        ss_jj <- ss_
        ln_jj <- sum(c(DD_jj$AA, DD_jj$ZZ1, DD_jj$ZZ2) * beta)
        
        kk_up <- pr_up <- numeric(kk_tmp)
        
        for(mm in 1:kk_tmp){
          ss_jj[jj] <- mm
          kk_up[mm] <- fast_dCRP(ss_jj, conc = gam, size = nn, log = TRUE)
          
          DD_sb <- rbind(DD1[ss_ == mm, ], DD_jj)
          ln <- ln_mat[ss_ == mm]
          TT_order <- order(DD_sb$TT)
          ln <- c(ln, ln_jj)[TT_order]
          
          if(DD_jj$dd == 0) pr_up[mm] <- 0
          else if(is.null(DD_jj$TT < DD_sb$TT)) pr_up[mm] <- ln_jj
          else pr_up[mm] <- DD_jj$dd * (ln_jj - log(sum(exp(ln[DD_jj$TT < DD_sb$TT[TT_order]]))))
        }
        kk_up2 <- exp(kk_up - max(kk_up))/sum(exp(kk_up - max(kk_up)))
        pr_up2 <- exp(pr_up)
        pr_up2[pr_up2==Inf|pr_up2==-Inf|is.na(pr_up2)|is.nan(pr_up2)] <- 1
        
        if(ll==1 || kk_max_ < kk_max) pr <- dnorm(DD_jj$AA, mean = c(alpha0, alp0_up) + DD_jj$ZZ1 * c(alphaZ1, alpZ1_up) + DD_jj$ZZ2 * c(alphaZ2, alpZ2_up), sd = sigma.aa) * pr_up2 * kk_up2
        else if(kk_max_ == kk_max) pr <- dnorm(DD_jj$AA, mean = c(alpha0[-kk_max_], alp0_up) + DD_jj$ZZ1 * alphaZ1 + DD_jj$ZZ2 * c(alphaZ2[-kk_max_], alpZ2_up), sd = sigma.aa) * pr_up2 * kk_up2
        
        if (sum(pr) == 0) pr[ss_[jj]] <- 1
        return(sample.int(kk_tmp, 1, prob = pr))
      }
      
      ss <- as.numeric(results_inner[,1])
      
      kk_max_ <- max(kk_max_, max(ss_))
      kk_max <- max(kk_max, kk_max_, max(ss))
      
      kk_ <- length(unique(ss_))
      kk <- length(unique(ss))
      
      II <- kk_
      II_st <- kk
      eta <- rbeta(1, gam + 1, II)
      
      pi <- ((aa+II_st-1)/(II*(bb-log(eta))))/(1+(aa+II_st-1)/(II*(bb-log(eta))))
      ind <- rbinom(1, 1, pi)
      gam <- ind*rgamma(1,aa+II_st,bb-log(eta))+(1-ind)*rgamma(1,aa+II_st-1,bb-log(eta))
      
      
      if(ll>burn){
        beta_post[ll-burn,] <- c(beta)
        lambda_post[ll-burn,] <- c(lambda)
        # alphaZ1_post[ll-burn,] <- c(alphaZ1)
        sigma.aa_post[ll-burn] <- c(sigma.aa)
        gam_post[ll-burn] <- c(gam)
        II_st_post[ll-burn] <- c(II_st)
      }
      
      # if(ll%%10==0) print(ll)
    }
    
    # plot(sigma.aa_post^2, type="l")
    # plot(gam_post, type="l")
    # plot(II_st_post, type="l")
    # plot(alphaZ1_post, type="l")
    # plot(beta_post[,1], type="l")
    # plot(beta_post[,2], type="l")
    # plot(beta_post[,3], type="l")
    # plot(lambda_post[,1], type="l")
    # plot(lambda_post[,2], type="l")
    # 
    # acf(sigma.aa_post)
    # acf(gam_post)
    # acf(II_st_post)
    # acf(alphaZ1_post)
    # acf(beta_post[,1])
    # acf(beta_post[,2])
    # acf(beta_post[,3])
    # acf(lambda_post[,1])
    # acf(lambda_post[,2])
    # 
    # table(ss, UU)
    # plot(c(alpha0[unique(ss)]), c(alphaZ2[unique(ss)]))
    
    
    qq <- quantile(beta_post[,1],c(0.025,0.975))
    
    kk_CI3 <- 0
    if(-0.1 > qq[1]&-0.1 < qq[2]) kk_CI3 <- 1
    
    
    kekka_sum[ii, ] <- c(kekka_1[1, 1], kekka_1[1, 3],
                         kekka_2[1, 1], kekka_2[1, 3],
                         kekka_3[1, 1], kekka_3[1, 3],
                         kekka_4[1, 1], kekka_4[1, 3],
                         mean(beta_post[, 1]), sd(beta_post[, 1]), qq, kk_CI3, 
                         mean(beta_post[, 2]), sd(beta_post[, 2]),  mean(beta_post[, 3]), sd(beta_post[, 3]), 
                         mean(lambda_post[, 1]), sd(lambda_post[, 1]),  mean(lambda_post[, 2]), sd(lambda_post[, 2]), 
                         mean(II_st_post), sd(II_st_post), # mean(alphaZ1_post), sd(alphaZ1_post), 
                         mean(sigma.aa_post), sd(sigma.aa_post)
                         )
    
    print(ii)
  }
  # toc()
  stopCluster(cl)
  ### To here, doParallel ###
  
  
  # summary(kekka_sum[,c(1,3,5,7,9)])
  # summary(kekka_sum[,c(2,4,6,8,10)])
  # mean(kekka_sum[,13])
  # summary(kekka_sum[,c(14,16,18,20,22,24,26)])
  
  write.csv(kekka_sum, paste(rootpath, out, sep = ""))
}


kekka_func(read = paste0("/01_data_", SceN, ".csv"), out = paste0("/03_kekka_", SceN, "_n1200_K200.csv"), nn = 1200, KK = 200)




############
############ A Unified Framework for Robust Blinded Sample Size Re-estimation Based on Nuisance Parameters
############

###### Simulation
###### Authors: Long-Hao Xu
###### Email: longhao.xu@outlook.com


rm(list = ls())

### samples from an contaminated normal population
# install.packages("EnvStats")
library(EnvStats)

# install.packages("robustbase")
library(robustbase)

library(MASS)

### unblinded variance, when computing the final test statistics
getZ_un <- function(data_t,data_c){
    n_t <- length(data_t)
    n_c <- length(data_c)

    S <- ( mean(data_t) - mean(data_c) ) / sqrt( var(data_t)/n_t + var(data_c)/n_c )
    return(S)
}


### 1:1 allocation ratio

alpha <- 0.025
beta <- 0.2

delta_1 <- 0.5
mu_1 <- 0 # delta_1
mu_2 <- 0

sigma_1 <- 1
sigma_2 <- 2

n_1 <- 50 ## sample size of internal pilot study for each group, if balanced design, sample size of internal pilot study is 2*n_1

## IF <- (qt(alpha,df=2*n_1-2)+qt(beta,df=2*n_1-2))^2/(qnorm(alpha)+qnorm(beta))^2
IF <- 1

simN <- 100000 

sd_1 <- 4 ## Outlier in contamination model, sd_1=4

eps_grid <- c(0,0.1,0.2,0.3)

mean_os <- numeric(length(eps_grid))
mean_un <- numeric(length(eps_grid))
mean_robust_1_k_1.5 <- numeric(length(eps_grid))
mean_robust_1_k_1.345 <- numeric(length(eps_grid))
mean_robust_1_k_1.2 <- numeric(length(eps_grid))


sd_os <- numeric(length(eps_grid))
sd_un <- numeric(length(eps_grid))
sd_robust_1_k_1.5 <- numeric(length(eps_grid))
sd_robust_1_k_1.345 <- numeric(length(eps_grid))
sd_robust_1_k_1.2 <- numeric(length(eps_grid))


type_1_os <- numeric(length(eps_grid))
type_1_un <- numeric(length(eps_grid))
type_1_robust_1_k_1.5 <- numeric(length(eps_grid))
type_1_robust_1_k_1.345 <- numeric(length(eps_grid))
type_1_robust_1_k_1.2 <- numeric(length(eps_grid))


for(e in seq_along(eps_grid)){
  
  epsilon <- eps_grid[e]
  
  count_os <- 0
  count_un <- 0
  count_robust_1_k_1.5 <- 0
  count_robust_1_k_1.345 <- 0
  count_robust_1_k_1.2 <- 0


  n_os_store <- NULL
  n_un_store <- NULL
  n_robust_1_store_k_1.5 <- NULL
  n_robust_1_store_k_1.345 <- NULL
  n_robust_1_store_k_1.2 <- NULL


for (ii in 1:simN){

    data_1 <- rnormMix(n_1, mean1 = mu_1, sd1 = sd_1, mean2 = mu_1, sd2 = sigma_1, p.mix = 1-epsilon ) 
    data_2 <- rnorm(n_1, mean=mu_2, sd=sigma_2) 
    pooldata <- c(data_1, data_2)

    s_os <- var(c(data_1,data_2))
    s_un <- (sum((data_1-mean(data_1))^2)+sum((data_2-mean(data_2))^2))/(2*n_1-2)
    s_robust_1_k_1.5 <- (hubers(c(data_1,data_2), k=1.5)$s)^2
    s_robust_1_k_1.345 <- (hubers(c(data_1,data_2), k=1.345)$s)^2
    s_robust_1_k_1.2 <- (hubers(c(data_1,data_2), k=1.2)$s)^2


    ### sample per group
    ### case 1: equal variance, case 2: unequal variance
    n_os <- min( ceiling(IF*2*(qnorm(alpha)+qnorm(beta))^2*s_os/delta_1^2), 1000 )
    n_un <- min( ceiling(IF*2*(qnorm(alpha)+qnorm(beta))^2*s_un/delta_1^2), 1000 )
    n_robust_1_k_1.5 <- min( ceiling(IF*2*(qnorm(alpha)+qnorm(beta))^2*s_robust_1_k_1.5/delta_1^2), 1000 )
    n_robust_1_k_1.345 <- min( ceiling(IF*2*(qnorm(alpha)+qnorm(beta))^2*s_robust_1_k_1.345/delta_1^2), 1000 )
    n_robust_1_k_1.2 <- min( ceiling(IF*2*(qnorm(alpha)+qnorm(beta))^2*s_robust_1_k_1.2/delta_1^2), 1000 )


    ### store n 
    n_os_store <- c(n_os_store, max(n_1,n_os))
    n_un_store <- c(n_un_store, max(n_1,n_un))
    n_robust_1_store_k_1.5 <- c(n_robust_1_store_k_1.5, max(n_1,n_robust_1_k_1.5))
    n_robust_1_store_k_1.345 <- c(n_robust_1_store_k_1.345, max(n_1,n_robust_1_k_1.345))
    n_robust_1_store_k_1.2   <- c(n_robust_1_store_k_1.2,   max(n_1,n_robust_1_k_1.2))


    ### one sample variance
    if ( n_os-n_1 <= 0) {data_1_new_os <- NULL} 
    if ( n_os-n_1 > 0) {data_1_new_os <- rnormMix(max(0,n_os-n_1), mean1 = mu_1, sd1 = sd_1, mean2 = mu_1, sd2 = sigma_1, p.mix = 1-epsilon )  }    
    data_2_new_os <- rnorm(max(0,n_os-n_1), mean=mu_2, sd=sigma_2) 
    
    Pool_1_os <- c(data_1,data_1_new_os)
    Pool_2_os <- c(data_2,data_2_new_os)
    n_os <- length(Pool_1_os)

    test_statistics_os <- getZ_un(c(data_1,data_1_new_os), c(data_2,data_2_new_os)) 
    if (test_statistics_os >  qt(1-alpha,df=2*n_os-2) ) {count_os <- count_os + 1}


    ### unblinded sample variance
    if ( n_un-n_1 <= 0) {data_1_new_un <- NULL} 
    if ( n_un-n_1 > 0) { data_1_new_un <- rnormMix(max(0,n_un-n_1), mean1 = mu_1, sd1 = sd_1, mean2 = mu_1, sd2 = sigma_1, p.mix = 1-epsilon )  } 
    data_2_new_un <- rnorm(max(0,n_un-n_1), mean=mu_2, sd=sigma_2) 

    Pool_1_un <- c(data_1,data_1_new_un)
    Pool_2_un <- c(data_2,data_2_new_un)
    n_un <- length(Pool_1_un)
     
    test_statistics_un <- getZ_un(c(data_1,data_1_new_un), c(data_2,data_2_new_un)) 
    if (test_statistics_un >  qt(1-alpha,df=2*n_un-2) ) {count_un <- count_un + 1}

    
    ### robust_1_k_1.5
    if ( n_robust_1_k_1.5-n_1 <= 0) {data_1_new_robust_1_k_1.5 <- NULL} 
    if ( n_robust_1_k_1.5-n_1 > 0) { data_1_new_robust_1_k_1.5 <- rnormMix(max(0,n_robust_1_k_1.5-n_1), mean1 = mu_1, sd1 = sd_1, mean2 = mu_1, sd2 = sigma_1, p.mix = 1-epsilon )  } 
    data_2_new_robust_1_k_1.5 <- rnorm(max(0,n_robust_1_k_1.5-n_1), mean=mu_2, sd=sigma_2)

    Pool_1_robust_1_k_1.5 <- c(data_1,data_1_new_robust_1_k_1.5)
    Pool_2_robust_1_k_1.5 <- c(data_2,data_2_new_robust_1_k_1.5)
    n_robust_1_k_1.5 <- length(Pool_1_robust_1_k_1.5)

    test_statistics_robust_1_k_1.5 <- getZ_un(c(data_1,data_1_new_robust_1_k_1.5), c(data_2,data_2_new_robust_1_k_1.5))
    if (test_statistics_robust_1_k_1.5 > qt(1-alpha,df=2*n_robust_1_k_1.5-2) ) {count_robust_1_k_1.5 <- count_robust_1_k_1.5 + 1}
   
    
    ### robust_1_k_1.345
    if ( n_robust_1_k_1.345-n_1 <= 0) {data_1_new_robust_1_k_1.345 <- NULL} 
    if ( n_robust_1_k_1.345-n_1 > 0) { data_1_new_robust_1_k_1.345 <- rnormMix(max(0,n_robust_1_k_1.345-n_1), mean1 = mu_1, sd1 = sd_1, mean2 = mu_1, sd2 = sigma_1, p.mix = 1-epsilon )   } 
    data_2_new_robust_1_k_1.345 <- rnorm(max(0,n_robust_1_k_1.345-n_1), mean=mu_2, sd=sigma_2) 
    
    Pool_1_robust_1_k_1.345 <- c(data_1,data_1_new_robust_1_k_1.345)
    Pool_2_robust_1_k_1.345 <- c(data_2,data_2_new_robust_1_k_1.345)
    n_robust_1_k_1.345 <- length(Pool_1_robust_1_k_1.345)

    test_statistics_robust_1_k_1.345 <- getZ_un(c(data_1,data_1_new_robust_1_k_1.345), c(data_2,data_2_new_robust_1_k_1.345))
    if (test_statistics_robust_1_k_1.345 > qt(1-alpha,df=2*n_robust_1_k_1.345-2) ) {count_robust_1_k_1.345 <- count_robust_1_k_1.345 + 1}


    ### robust_1_k_1.2
    if ( n_robust_1_k_1.2-n_1 <= 0) {data_1_new_robust_1_k_1.2 <- NULL} 
    if ( n_robust_1_k_1.2-n_1 > 0) { data_1_new_robust_1_k_1.2 <-  rnormMix(max(0,n_robust_1_k_1.2-n_1), mean1 = mu_1, sd1 = sd_1, mean2 = mu_1, sd2 = sigma_1, p.mix = 1-epsilon )  } 
    data_2_new_robust_1_k_1.2 <- rnorm(max(0,n_robust_1_k_1.2-n_1), mean=mu_2, sd=sigma_2) 

    Pool_1_robust_1_k_1.2 <- c(data_1,data_1_new_robust_1_k_1.2)
    Pool_2_robust_1_k_1.2 <- c(data_2,data_2_new_robust_1_k_1.2)
    n_robust_1_k_1.2 <- length(Pool_1_robust_1_k_1.2)

    test_statistics_robust_1_k_1.2 <- getZ_un(c(data_1,data_1_new_robust_1_k_1.2), c(data_2,data_2_new_robust_1_k_1.2))
    if (test_statistics_robust_1_k_1.2 > qt(1-alpha,df=2*n_robust_1_k_1.2-2) ) {count_robust_1_k_1.2 <- count_robust_1_k_1.2 + 1}

    
}

 type_1_os[e] <- count_os/simN 
 type_1_un[e] <- count_un/simN 
 type_1_robust_1_k_1.5[e] <- count_robust_1_k_1.5/simN 
 type_1_robust_1_k_1.345[e] <- count_robust_1_k_1.345/simN 
 type_1_robust_1_k_1.2[e] <- count_robust_1_k_1.2/simN 


 mean_os[e] <- mean(n_os_store)
 mean_un[e] <- mean(n_un_store)
 mean_robust_1_k_1.5[e] <- mean(n_robust_1_store_k_1.5)
 mean_robust_1_k_1.345[e] <- mean(n_robust_1_store_k_1.345)
 mean_robust_1_k_1.2[e] <- mean(n_robust_1_store_k_1.2)


 sd_os[e] <- sd(n_os_store)
 sd_un[e] <- sd(n_un_store)
 sd_robust_1_k_1.5[e] <- sd(n_robust_1_store_k_1.5)
 sd_robust_1_k_1.345[e] <- sd(n_robust_1_store_k_1.345)
 sd_robust_1_k_1.2[e] <- sd(n_robust_1_store_k_1.2)


}



c(mean_os,mean_un,mean_robust_1_k_1.5,mean_robust_1_k_1.345,mean_robust_1_k_1.2)
c(sd_os,sd_un,sd_robust_1_k_1.5,sd_robust_1_k_1.345,sd_robust_1_k_1.2)
c(type_1_os,type_1_un,type_1_robust_1_k_1.5,type_1_robust_1_k_1.345,type_1_robust_1_k_1.2)


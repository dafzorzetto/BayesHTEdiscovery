#####################################################################
#         --   Bayesian causal effect discovery  --
#                    -- Simulation study --
#####################################################################


#####################################################################
#                --   ESTIMATION MODEL  --
#####################################################################

setwd("~/Documents/PROJECTS/CIBB26_falco/R_v2_oct26/simulation study")
source('../src/gibbs_bcf_spike_slab.R')
source('../src/gibbs_bcf_spike_slab_Ybinary.R')
source('../src/gibbs_bcf_spike_pmom.R')
source('../src/gibbs_bcf_spike_pmom_Ybinary.R')
source("../src/make_categorical_design.R")
source("../src/bcf_cart.R")
library(parallel)

load("Data_1_n300.RData")
load("Data_2_n300.RData")
load("Data_3_n300.RData")
load("Data_4_n300.RData")

load("Data_1_n500.RData")
load("Data_2_n500.RData")
load("Data_3_n500.RData")
load("Data_4_n500.RData")

load("Data_1_n1000.RData")
load("Data_2_n1000.RData")
load("Data_3_n1000.RData")
load("Data_4_n1000.RData")


running_code <- function(data, f_slab=c("pmom","norm")){
  
  n_units=length(data$Y)
  dim_X= dim(data$X)[2]
  binom_X <- sapply(1:dim_X, function(x) all(data$X[,x] %in% c(0, 1)))
  binom_Y <- all(data$Y %in% c(0, 1))
  
  if(any(binom_X)==FALSE){
    X_cutoff <- make_cutoff_design(data$X, quantiles = c(0.25, 0.50, 0.75))
  } else {
    X_cutoff <- c(make_cutoff_design(data$X[,binom_X==FALSE], quantiles = c(0.25, 0.50, 0.75)),
                  make_categorical_design(data$X[, binom_X==TRUE], type = rep("onehot", sum(binom_X))))
  }
  
  mcid = sd(data$Y)*0.5
  
  if(f_slab=='pmom'){
    if(binom_Y==FALSE){
      model <- gibbs_bcf_spike_pmom(Y = data$Y, Z = data$Tr, 
                                    X = data$X, X_list = X_cutoff,
                                    n_iter = 5000, burn_in = 3000,
                                    mcid = mcid, p_exceed = 0.8,
                                    psi_calibration = "variance",
                                    slab_scale = "prior", a_scale = 6)
    } else {
      model <- gibbs_bcf_spike_pmom_probit(Y = data$Y, Z = data$Tr, 
                                           X = data$X, X_list = X_cutoff,
                                           n_iter = 5000, burn_in = 3000,
                                           mcid = mcid, p_exceed = 0.8,
                                           psi_calibration = "variance",
                                           slab_scale = "prior", a_scale = 3)
    }
  } else {
    if(binom_Y==FALSE){
      model <- gibbs_bcf_spike_slab(Y = data$Y, Z = data$Tr, 
                                    X = data$X, X_list = X_cutoff,
                                    n_iter = 5000, burn_in = 3000,
                                    mcid = mcid, p_exceed = 0.8,
                                    slab_scale = "prior", a_scale = 6)
    } else {
      model <- gibbs_bcf_spike_slab_probit(Y = data$Y, Z = data$Tr, 
                                           X = data$X, X_list = X_cutoff,
                                           n_iter = 5000, burn_in = 3000,
                                           mcid = mcid, p_exceed = 0.8,
                                           slab_scale = "prior", a_scale = 3)
    }
  }
  return(model$summary_kq)
}


#####################################################################
#                --   ESTIMATION MODEL  --
#####################################################################

# n=300
results_1_pmom_n300 <- mclapply(Data_1_n300, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_1_pmom_n300, file='results_1_pmom_n300.RData')
results_1_norm_n300 <- mclapply(Data_1_n300, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_1_norm_n300, file='results_1_norm_n300.RData')

results_2_pmom_n300 <- mclapply(Data_2_n300, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_2_pmom_n300, file='results_2_pmom_n300.RData')
results_2_norm_n300 <- mclapply(Data_2_n300, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_2_norm_n300, file='results_2_norm_n300.RData')

results_3_pmom_n300 <- mclapply(Data_3_n300, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_3_pmom_n300, file='results_3_pmom_n300.RData')
results_3_norm_n300 <- mclapply(Data_3_n300, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_3_norm_n300, file='results_3_norm_n300.RData')

results_4_pmom_n300 <- mclapply(Data_4_n300, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_4_pmom_n300, file='results_4_pmom_n300.RData')
results_4_norm_n300 <- mclapply(Data_4_n300, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_4_norm_n300, file='results_4_norm_n300.RData')


# n=500
results_1_pmom_n500 <- mclapply(Data_1_n500, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_1_pmom_n500, file='results_1_pmom_n500.RData')
results_1_norm_n500 <- mclapply(Data_1_n500, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_1_norm_n500, file='results_1_norm_n500.RData')
results_1_bcf_n500 <- lapply(Data_1_n500, function(d) BCF_est(d))
save(results_1_bcf_n500, file='results_1_bcf_n500.RData')
results_1_cart_n500 <- lapply(1:100, function(d) cart_est(tau=est_bcf_1_n500[d,], X=Data_1_n500[[d]]$X))
save(results_1_cart_n500, file='results_1_cart_n500.RData')

results_2_pmom_n500 <- mclapply(Data_2_n500, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_2_pmom_n500, file='results_2_pmom_n500.RData')
results_2_norm_n500 <- mclapply(Data_2_n500, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_2_norm_n500, file='results_2_norm_n500.RData')
results_2_bcf_n500 <- lapply(Data_2_n500, function(d) BCF_est(d))
save(results_2_bcf_n500, file='results_2_bcf_n500.RData')
results_2_cart_n500 <- lapply(1:100, function(d) cart_est(tau=est_bcf_2_n500[d,], X=Data_2_n500[[d]]$X))
save(results_2_cart_n500, file='results_2_cart_n500.RData')

results_3_pmom_n500 <- mclapply(Data_3_n500, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_3_pmom_n500, file='results_3_pmom_n500.RData')
results_3_norm_n500 <- mclapply(Data_3_n500, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_3_norm_n500, file='results_3_norm_n500.RData')
results_3_bcf_n500 <- lapply(Data_3_n500, function(d) BCF_est(d))
save(results_3_bcf_n500, file='results_3_bcf_n500.RData')
results_3_cart_n500 <- lapply(1:100, function(d) cart_est(tau=est_bcf_3_n500[d,], X=Data_3_n500[[d]]$X))
save(results_3_cart_n500, file='results_3_cart_n500.RData')

results_4_pmom_n500 <- mclapply(Data_4_n500, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_4_pmom_n500, file='results_4_pmom_n500.RData')
results_4_norm_n500 <- mclapply(Data_4_n500, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_4_norm_n500, file='results_4_norm_n500.RData')


# n=1000
results_1_pmom_n1000 <- mclapply(Data_1_n1000, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_1_pmom_n1000, file='results_1_pmom_n1000.RData')
results_1_norm_n1000 <- mclapply(Data_1_n1000, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_1_norm_n1000, file='results_1_norm_n1000.RData')
results_1_bcf_n1000 <- lapply(Data_1_n1000, function(d) BCF_est(d))
save(results_1_bcf_n1000, file='results_1_bcf_n1000.RData')
results_1_cart_n1000 <- lapply(1:100, function(d) cart_est(tau=est_bcf_1_n1000[d,], X=Data_1_n1000[[d]]$X))
save(results_1_cart_n1000, file='results_1_cart_n1000.RData')

results_2_pmom_n1000 <- mclapply(Data_2_n1000, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_2_pmom_n1000, file='results_2_pmom_n1000.RData')
results_2_norm_n1000 <- mclapply(Data_2_n1000, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_2_norm_n1000, file='results_2_norm_n1000.RData')
results_2_bcf_n1000 <- lapply(Data_2_n1000, function(d) BCF_est(d))
save(results_2_bcf_n1000, file='results_2_bcf_n1000.RData')
results_2_cart_n1000 <- lapply(1:100, function(d) cart_est(tau=est_bcf_2_n1000[d,], X=Data_2_n1000[[d]]$X))
save(results_2_cart_n1000, file='results_2_cart_n1000.RData')

results_3_pmom_n1000 <- mclapply(Data_3_n1000, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_3_pmom_n1000, file='results_3_pmom_n1000.RData')
results_3_norm_n1000 <- mclapply(Data_3_n1000, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_3_norm_n1000, file='results_3_norm_n1000.RData')
results_3_bcf_n1000 <- lapply(Data_3_n1000, function(d) BCF_est(d))
save(results_3_bcf_n1000, file='results_3_bcf_n1000.RData')
results_3_cart_n1000 <- lapply(1:100, function(d) cart_est(tau=est_bcf_3_n1000[d,], X=Data_3_n1000[[d]]$X))
save(results_3_cart_n1000, file='results_3_cart_n1000.RData')

results_4_pmom_n1000 <- mclapply(Data_4_n1000, function(d) running_code(data = d, f_slab="pmom"), mc.cores = 2)
save(results_4_pmom_n1000, file='results_4_pmom_n1000.RData')
results_4_norm_n1000 <- mclapply(Data_4_n1000, function(d) running_code(data = d, f_slab="norm"), mc.cores = 2)
save(results_4_norm_n1000, file='results_4_norm_n1000.RData')



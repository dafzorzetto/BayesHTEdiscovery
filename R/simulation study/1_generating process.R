#####################################################################
#         --   Bayesian causal effect discovery  --
#                    -- Simulation study --
#####################################################################


#####################################################################
#                --   GENERATING DATA  --
#####################################################################

setwd("~/Documents/PROJECTS/CIBB26_falco/R_v2_oct26/simulation study")

library(mvtnorm)
n_rep = 100

Generating_Process_1 <- function(Rep,n_units){
  
  set.seed(Rep)
  # confounders
  X <- matrix(rnorm(n_units*5, 0, 1), 
              nrow=n_units, ncol=5)
  
  # treatment
  exp_regX <- exp(X%*%seq(0.07,-0.08,length.out=5) )
  Tr <- rbinom(n_units, 1, exp_regX/(1+exp_regX))
  
  # outcome
  prognostic <- 2-exp(X[,1]-1) + abs(X[,4]) + 2*X[,5] # + 0.5*(X[,2]*X[,3])
  Tr_effect <- 1 + 3*(X[,1]>0) + 2*(X[,2]>-0.65) - 3*(X[,3]>0.65) 
  
  Y <- rnorm(n_units, prognostic + Tr*Tr_effect,1)
  
  return(list(X=X, Tr=Tr, Y=Y, prognostic=prognostic, Tr_effect=Tr_effect))
}

set.seed(111)
Data_1_n300 <- lapply(1:n_rep, function(s) Generating_Process_1(s, n_units=300))
Data_1_n500 <- lapply(1:n_rep, function(s) Generating_Process_1(s, n_units=500))
Data_1_n1000 <- lapply(1:n_rep, function(s) Generating_Process_1(s, n_units=1000))

save(Data_1_n300, file='Data_1_n300.RData')
save(Data_1_n500, file='Data_1_n500.RData')
save(Data_1_n1000, file='Data_1_n1000.RData')

Generating_Process_2 <- function(Rep,n_units){
  
  set.seed(Rep)
  # confounders
  X <- matrix(rnorm(n_units*10, 0, 1), 
              nrow=n_units, ncol=10)
  X_bin <- matrix(rbinom(n_units*5, 1, 0.5), 
                  nrow=n_units, ncol=5)
  
  # treatment
  exp_regX <- exp(X%*%seq(0.07,-0.08,length.out=10) )
  Tr <- rbinom(n_units, 1, exp_regX/(1+exp_regX))
  
  # outcome
  prognostic <- 2-exp(X[,1]-1) + abs(X[,4]) + 2*X[,5] + X_bin%*%seq(-0.5,0.5,length.out=5)
  Tr_effect <- 1 + 3*(X[,1]>0) + 2*(X[,2]>-0.65) - 3*(X[,3]>0.65) 
  
  Y <- rnorm(n_units, prognostic + Tr*Tr_effect,1)
  
  return(list(X=cbind(X,X_bin) , Tr=Tr, Y=Y, prognostic=prognostic, Tr_effect=Tr_effect))
}

set.seed(111)
Data_2_n300 <- lapply(1:n_rep, function(s) Generating_Process_2(s, n_units=300))
Data_2_n500 <- lapply(1:n_rep, function(s) Generating_Process_2(s, n_units=500))
Data_2_n1000 <- lapply(1:n_rep, function(s) Generating_Process_2(s, n_units=1000))

save(Data_2_n300, file='Data_2_n300.RData')
save(Data_2_n500, file='Data_2_n500.RData')
save(Data_2_n1000, file='Data_2_n1000.RData')

Generating_Process_1_rho <- function(Rep,n_units, rho){
  
  set.seed(Rep)
  # confounders
  sd_matrix <- matrix(rho, 5, 5)
  diag(sd_matrix) <- 1
  X <- rmvnorm(n_units,rep(0,5), sd_matrix)
  
  # treatment
  exp_regX <- exp(X%*%seq(0.07,-0.08,length.out=5) )
  Tr <- rbinom(n_units, 1, exp_regX/(1+exp_regX))
  
  # outcome
  prognostic <- 2-exp(X[,1]-1) + abs(X[,4]) + 2*X[,5] # + 0.5*(X[,2]*X[,3])
  Tr_effect <- 1 + 3*(X[,1]>0) + 2*(X[,2]>-0.65) - 3*(X[,3]>0.65) 
  
  Y <- rnorm(n_units, prognostic + Tr*Tr_effect,1)
  
  return(list(X=X, Tr=Tr, Y=Y, prognostic=prognostic, Tr_effect=Tr_effect))
}

set.seed(111)
Data_3_n300 <- lapply(1:n_rep, function(s) Generating_Process_1_rho(s, n_units=300, rho=0.4))
Data_3_n500 <- lapply(1:n_rep, function(s) Generating_Process_1_rho(s, n_units=500, rho=0.4))
Data_3_n1000 <- lapply(1:n_rep, function(s) Generating_Process_1_rho(s, n_units=1000, rho=0.4))

save(Data_3_n300, file='Data_3_n300.RData')
save(Data_3_n500, file='Data_3_n500.RData')
save(Data_3_n1000, file='Data_3_n1000.RData')


Generating_Process_1_binom <- function(Rep,n_units){
  
  set.seed(Rep)
  # confounders
  X <- matrix(rnorm(n_units*5, 0, 1), 
              nrow=n_units, ncol=5)
  
  # treatment
  exp_regX <- exp(X%*%seq(0.07,-0.08,length.out=5) )
  Tr <- rbinom(n_units, 1, exp_regX/(1+exp_regX))
  
  # outcome
  prognostic <- -0.5 -0.7*exp(X[,1]-1) +0.5*abs(X[,4]) - 0.75*X[,5]
  Tr_effect <- -0.5 + 1*(X[,1]>0) + 2*(X[,2]>-0.65) - 1.2*(X[,3]>0.65)
  
  Y <- rbinom(n_units,1, pnorm(prognostic + Tr*Tr_effect))
  
  return(list(X=X, Tr=Tr, Y=Y, prognostic=prognostic, Tr_effect=Tr_effect))
}

set.seed(111)
Data_4_n300 <- lapply(1:n_rep, function(s) Generating_Process_1_binom(s, n_units=300))
Data_4_n500 <- lapply(1:n_rep, function(s) Generating_Process_1_binom(s, n_units=500))
Data_4_n1000 <- lapply(1:n_rep, function(s) Generating_Process_1_binom(s, n_units=1000))

save(Data_4_n300, file='Data_4_n300.RData')
save(Data_4_n500, file='Data_4_n500.RData')
save(Data_4_n1000, file='Data_4_n1000.RData')

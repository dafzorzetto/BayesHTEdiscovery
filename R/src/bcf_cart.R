#####################################################################
#                --   ESTIMATION MODEL FUNCIIONS  --
#                --   competitor: BCF + CART  --
#####################################################################

library(bcf)
library(rpart.plot)
library(rattle)

BCF_est <- function(data){
  Y = data$Y
  Tr = data$Tr
  X = data$X
  n = length(Tr) 
  
  bcf_fit <- bcf(Y, Tr, X, X, pihat=rep(0.5, n),
                 nburn = 500, nsim = 500, n_chains=4)
  tau=apply(bcf_fit$tau,2,mean)
  
  return(tau)
}


# CART
cart_est <- function(tau, X){
  
  variables= as.data.frame(cbind(tau, X))
  fit.tree <- rpart(tau ~ ., data= variables, cp=0.01, minsplit=5)
  
  # Reading the tree
  #tree <- print(fit.tree)
  
  vi <- fit.tree$variable.importance
  imp_vi<- round(vi / sum(vi), 3)     # rescaled to sum to 1
  
  fr <- fit.tree$frame
  is_split <- fr$var != "<leaf>"
  idx <- cumsum(c(1, fr$ncompete + fr$nsurrogate + is_split))[c(is_split, FALSE)]
  
  splits_tab <- data.frame(
    #node     = as.integer(rownames(fr))[is_split],
    var      = as.character(fr$var[is_split]),
    cutpoint = unname(fit.tree$splits[idx, "index"])
  )
  
  splits_tab$var[splits_tab$var=="V2"]<- 1
  splits_tab$var[splits_tab$var=="V3"]<- 2
  splits_tab$var[splits_tab$var=="V4"]<- 3
  splits_tab$var[splits_tab$var=="V5"]<- 4
  splits_tab$var[splits_tab$var=="V6"]<- 5
  
  return(splits_tab)
}




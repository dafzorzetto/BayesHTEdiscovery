#####################################################################
#         --   Bayesian causal effect discovery  --
#                    -- Simulation study --
#####################################################################


#####################################################################
#                --   POST-PROCESS RESULTS  --
#####################################################################

library(ggplot2)

load("results_1_pmom_n300.RData")
load("results_1_norm_n300.RData")
load("results_2_pmom_n300.RData")
load("results_2_norm_n300.RData")
load("results_3_pmom_n300.RData")
load("results_3_norm_n300.RData")
load("results_4_pmom_n300.RData")
load("results_4_norm_n300.RData")

load("results_1_pmom_n500.RData")
load("results_1_norm_n500.RData")
load("results_2_pmom_n500.RData")
load("results_2_norm_n500.RData")
load("results_3_pmom_n500.RData")
load("results_3_norm_n500.RData")
load("results_4_pmom_n500.RData")
load("results_4_norm_n500.RData")

load("results_1_pmom_n1000.RData")
load("results_1_norm_n1000.RData")
load("results_2_pmom_n1000.RData")
load("results_2_norm_n1000.RData")
load("results_3_pmom_n1000.RData")
load("results_3_norm_n1000.RData")
load("results_4_pmom_n1000.RData")
load("results_4_norm_n1000.RData")

postprocess_results <- function(results){
  var_all <- paste0(results[[1]]$variable, '_', results[[1]]$split)
  
  PIP_all <- sapply(results, function(x) x$PIP)
  P_exc_mcid_all <- sapply(results, function(x) x$P_exceed_MCID)
  beta_all <- sapply(results, function(x) x$beta_mean)
  pi_all <- sapply(results, function(x) x$pi_mean)
  
  rownames(PIP_all)<- rownames(P_exc_mcid_all)<-rownames(beta_all)<- rownames(pi_all)<- var_all
  
  return(list("PIP"=PIP_all, "P_exceed_MCID"=P_exc_mcid_all,
              "beta"=beta_all, "pi"=pi_all))
}

# n_units= 300
post_results_1_norm_n300 <- postprocess_results(results_1_norm_n300)
post_results_1_pmom_n300 <- postprocess_results(results_1_pmom_n300)
post_results_2_norm_n300 <- postprocess_results(results_2_norm_n300)
post_results_2_pmom_n300 <- postprocess_results(results_2_pmom_n300)
post_results_3_norm_n300 <- postprocess_results(results_3_norm_n300)
post_results_3_pmom_n300 <- postprocess_results(results_3_pmom_n300)
post_results_4_norm_n300 <- postprocess_results(results_4_norm_n300)
post_results_4_pmom_n300 <- postprocess_results(results_4_pmom_n300)

# n_units= 500
post_results_1_norm_n500 <- postprocess_results(results_1_norm_n500)
post_results_1_pmom_n500 <- postprocess_results(results_1_pmom_n500)
post_results_2_norm_n500 <- postprocess_results(results_2_norm_n500)
post_results_2_pmom_n500 <- postprocess_results(results_2_pmom_n500)
post_results_3_norm_n500 <- postprocess_results(results_3_norm_n500)
post_results_3_pmom_n500 <- postprocess_results(results_3_pmom_n500)
post_results_4_norm_n500 <- postprocess_results(results_4_norm_n500)
post_results_4_pmom_n500 <- postprocess_results(results_4_pmom_n500)

# n_units= 1000
post_results_1_norm_n1000 <- postprocess_results(results_1_norm_n1000)
post_results_1_pmom_n1000 <- postprocess_results(results_1_pmom_n1000)
post_results_2_norm_n1000 <- postprocess_results(results_2_norm_n1000)
post_results_2_pmom_n1000 <- postprocess_results(results_2_pmom_n1000)
post_results_3_norm_n1000 <- postprocess_results(results_3_norm_n1000)
post_results_3_pmom_n1000 <- postprocess_results(results_3_pmom_n1000)
post_results_4_norm_n1000 <- postprocess_results(results_4_norm_n1000)
post_results_4_pmom_n1000 <- postprocess_results(results_4_pmom_n1000)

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

est_mcid <- function(data){
  
  mcid = sapply(data, function(d) sd(d$Y)*0.5)
  all_Y = sapply(data, function(d) d$Y)
  return(list("mcid" = mcid, "all_Y" = all_Y))
}

mcid_1_n300_all <- est_mcid(Data_1_n300)
mcid_1_n300 = sd(c(mcid_1_n300_all$all_Y))*0.5
mcid_1_n500_all <- est_mcid(Data_1_n500)
mcid_1_n500 = sd(c(mcid_1_n500_all$all_Y))*0.5
mcid_1_n1000_all <- est_mcid(Data_1_n1000)
mcid_1_n1000 = sd(c(mcid_1_n1000_all$all_Y))*0.5

mcid_2_n300_all <- est_mcid(Data_2_n300)
mcid_2_n300 = sd(c(mcid_2_n300_all$all_Y))*0.5
mcid_2_n500_all <- est_mcid(Data_2_n500)
mcid_2_n500 = sd(c(mcid_2_n500_all$all_Y))*0.5
mcid_2_n1000_all <- est_mcid(Data_2_n1000)
mcid_2_n1000 = sd(c(mcid_2_n1000_all$all_Y))*0.5

mcid_3_n300_all <- est_mcid(Data_3_n300)
mcid_3_n300 = sd(c(mcid_3_n300_all$all_Y))*0.5
mcid_3_n500_all <- est_mcid(Data_3_n500)
mcid_3_n500 = sd(c(mcid_3_n500_all$all_Y))*0.5
mcid_3_n1000_all <- est_mcid(Data_3_n1000)
mcid_3_n1000 = sd(c(mcid_3_n1000_all$all_Y))*0.5

mcid_4_n300_all <- est_mcid(Data_4_n300)
mcid_4_n300 = sd(c(mcid_4_n300_all$all_Y))*0.5
mcid_4_n500_all <- est_mcid(Data_4_n500)
mcid_4_n500 = sd(c(mcid_4_n500_all$all_Y))*0.5
mcid_4_n1000_all <- est_mcid(Data_4_n1000)
mcid_4_n1000 = sd(c(mcid_4_n1000_all$all_Y))*0.5


###################################################

sum_which<-function(x){sum(x>0.5)}

# n_units= 300
apply(post_results_1_norm_n300$pi, 1, sum_which)
apply(post_results_1_pmom_n300$pi, 1, sum_which)
apply(post_results_2_norm_n300$pi, 1, sum_which)
apply(post_results_2_pmom_n300$pi, 1, sum_which)
apply(post_results_3_norm_n300$pi, 1, sum_which)
apply(post_results_3_pmom_n300$pi, 1, sum_which)
apply(post_results_4_norm_n300$pi, 1, sum_which)
apply(post_results_4_pmom_n300$pi, 1, sum_which)

apply(post_results_1_norm_n300$PIP, 1, sum_which)
apply(post_results_1_pmom_n300$PIP, 1, sum_which)
apply(post_results_2_norm_n300$PIP, 1, sum_which)
apply(post_results_2_pmom_n300$PIP, 1, sum_which)
apply(post_results_3_norm_n300$PIP, 1, sum_which)
apply(post_results_3_pmom_n300$PIP, 1, sum_which)
apply(post_results_4_norm_n300$PIP, 1, sum_which)
apply(post_results_4_pmom_n300$PIP, 1, sum_which)

round(apply(post_results_1_norm_n300$beta, 1, mean), digit=2)
round(apply(post_results_1_pmom_n300$beta, 1, mean), digit=2)
round(apply(post_results_2_norm_n300$beta, 1, mean), digit=2)
round(apply(post_results_2_pmom_n300$beta, 1, mean), digit=2)
round(apply(post_results_3_norm_n300$beta, 1, mean), digit=2)
round(apply(post_results_3_pmom_n300$beta, 1, mean), digit=2)
round(apply(post_results_4_norm_n300$beta, 1, mean), digit=2)
round(apply(post_results_4_pmom_n300$beta, 1, mean), digit=2)


# n_units= 500
apply(post_results_1_norm_n500$pi, 1, sum_which)
apply(post_results_1_pmom_n500$pi, 1, sum_which)
apply(post_results_2_norm_n500$pi, 1, sum_which)
apply(post_results_2_pmom_n500$pi, 1, sum_which)
apply(post_results_3_norm_n500$pi, 1, sum_which)
apply(post_results_3_pmom_n500$pi, 1, sum_which)
apply(post_results_4_norm_n500$pi, 1, sum_which)
apply(post_results_4_pmom_n500$pi, 1, sum_which)

apply(post_results_1_norm_n500$PIP, 1, sum_which)
apply(post_results_1_pmom_n500$PIP, 1, sum_which)
apply(post_results_2_norm_n500$PIP, 1, sum_which)
apply(post_results_2_pmom_n500$PIP, 1, sum_which)
apply(post_results_3_norm_n500$PIP, 1, sum_which)
apply(post_results_3_pmom_n500$PIP, 1, sum_which)
apply(post_results_4_norm_n500$PIP, 1, sum_which)
apply(post_results_4_pmom_n500$PIP, 1, sum_which)

round(apply(post_results_1_norm_n500$beta, 1, mean), digit=2)
round(apply(post_results_1_pmom_n500$beta, 1, mean), digit=2)
round(apply(post_results_2_norm_n500$beta, 1, mean), digit=2)
round(apply(post_results_2_pmom_n500$beta, 1, mean), digit=2)
round(apply(post_results_3_norm_n500$beta, 1, mean), digit=2)
round(apply(post_results_3_pmom_n500$beta, 1, mean), digit=2)
round(apply(post_results_4_norm_n500$beta, 1, mean), digit=2)
round(apply(post_results_4_pmom_n500$beta, 1, mean), digit=2)


# n_units= 1000
apply(post_results_1_norm_n1000$pi, 1, sum_which)
apply(post_results_1_pmom_n1000$pi, 1, sum_which)
apply(post_results_2_norm_n1000$pi, 1, sum_which)
apply(post_results_2_pmom_n1000$pi, 1, sum_which)
apply(post_results_3_norm_n1000$pi, 1, sum_which)
apply(post_results_3_pmom_n1000$pi, 1, sum_which)
apply(post_results_4_norm_n1000$pi, 1, sum_which)
apply(post_results_4_pmom_n1000$pi, 1, sum_which)

apply(post_results_1_norm_n1000$PIP, 1, sum_which)
apply(post_results_1_pmom_n1000$PIP, 1, sum_which)
apply(post_results_2_norm_n1000$PIP, 1, sum_which)
apply(post_results_2_pmom_n1000$PIP, 1, sum_which)
apply(post_results_3_norm_n1000$PIP, 1, sum_which)
apply(post_results_3_pmom_n1000$PIP, 1, sum_which)
apply(post_results_4_norm_n1000$PIP, 1, sum_which)
apply(post_results_4_pmom_n1000$PIP, 1, sum_which)

round(apply(post_results_1_norm_n1000$beta, 1, mean), digit=2)
round(apply(post_results_1_pmom_n1000$beta, 1, mean), digit=2)
round(apply(post_results_2_norm_n1000$beta, 1, mean), digit=2)
round(apply(post_results_2_pmom_n1000$beta, 1, mean), digit=2)
round(apply(post_results_3_norm_n1000$beta, 1, mean), digit=2)
round(apply(post_results_3_pmom_n1000$beta, 1, mean), digit=2)
round(apply(post_results_4_norm_n1000$beta, 1, mean), digit=2)
round(apply(post_results_4_pmom_n1000$beta, 1, mean), digit=2)


#####################################################################
#                --   SUMMARY RESULTS  --
#####################################################################


#####################################################################
#                --   FDR and power  --
#####################################################################

#FDR e power vanno calcolati per ogni cut-covariata (j, q) across replicates.
#Per ogni replica m \in {1, ..., M} e per ogni (j, q) hai un indicatore di selezione S_{jq}^{(m)} (cioè P(|β_{jq}| > MCID | data) > θ). 
#Definendo T_{jq} = 1 se la coppia (j, q) è veramente attiva nel DGP (cioè è una delle 3 cut-covariate vere) e 0 altrimenti.

#calcoli per ogni cella:
#  - power_{jq} = (1/M) Σ_m S_{jq}^{(m)} · T_{jq}, calcolato solo per le celle con T_{jq} = 1
#  - FDR_{jq} = Σ_m S_{jq}^{(m)} · (1 - T_{jq}) / max(1, Σ_m S_{jq}^{(m)}), calcolato solo per le celle con T_{jq} = 0


power_n_FDR_function <- function(post_results, true_activ){
  
  selection_pi <- rowSums(post_results$pi>0.5)/100
  selection_PIP <- rowSums(post_results$PIP>0.5)/100
  selection_Pexc <- rowSums(post_results$P_exceed_MCID>0.5)/100
  
  # power: reject Ho when H1 true
  power_mcid_pi <- colSums(post_results$pi[true_activ==1,]>0.5)/sum(true_activ)
  power_mcid_PIP <- colSums(post_results$PIP[true_activ==1,]>0.5)/sum(true_activ)
  power_mcid_Pexc <- colSums(post_results$P_exceed_MCID[true_activ==1,]>0.5)/sum(true_activ)
  
  # FDR
  fdr_pi<- colSums(post_results$pi[true_activ==0,]>0.5)/colSums(post_results$pi>0.5)
  fdr_PIP<- colSums(post_results$PIP[true_activ==0,]>0.5)/colSums(post_results$PIP>0.5)
  fdr_Pexc<- colSums(post_results$P_exceed_MCID[true_activ==0,]>0.5)/colSums(post_results$P_exceed_MCID>0.5)
  
  
  return(list(selection_pi=selection_pi, selection_PIP=selection_PIP, selection_Pr_exceed_MCID=selection_Pexc,
              power_pi=power_mcid_pi, power_PIP=power_mcid_PIP, power_Pr_exceed_MCID=power_mcid_Pexc,
              FDR_pi=fdr_pi, FDR_PIP=fdr_PIP, FDR_Pr_exceed_MCID=fdr_Pexc))
}

true_activ = c(0,1,0,
               1,0,0,
               0,0,1,
               rep(0,6))

power_1_norm_n500 <- power_n_FDR_function(post_results = post_results_1_norm_n500,
                                     true_activ = true_activ)
power_1_pmom_n500 <- power_n_FDR_function(post_results = post_results_1_pmom_n500,
                                          true_activ = true_activ)
power_1_norm_n1000 <- power_n_FDR_function(post_results = post_results_1_norm_n1000,
                                          true_activ = true_activ)
power_1_pmom_n1000 <- power_n_FDR_function(post_results = post_results_1_pmom_n1000,
                                          true_activ = true_activ)

power_2_norm_n500 <- power_n_FDR_function(post_results = post_results_2_norm_n500,
                                          true_activ = c(true_activ,rep(0,20)))
power_2_pmom_n500 <- power_n_FDR_function(post_results = post_results_2_pmom_n500,
                                          true_activ = c(true_activ,rep(0,20)))
power_2_norm_n1000 <- power_n_FDR_function(post_results = post_results_2_norm_n1000,
                                           true_activ = c(true_activ,rep(0,20)))
power_2_pmom_n1000 <- power_n_FDR_function(post_results = post_results_2_pmom_n1000,
                                           true_activ = c(true_activ,rep(0,20)))

power_3_norm_n500 <- power_n_FDR_function(post_results = post_results_3_norm_n500,
                                          true_activ = true_activ)
power_3_pmom_n500 <- power_n_FDR_function(post_results = post_results_3_pmom_n500,
                                          true_activ = true_activ)
power_3_norm_n1000 <- power_n_FDR_function(post_results = post_results_3_norm_n1000,
                                           true_activ = true_activ)
power_3_pmom_n1000 <- power_n_FDR_function(post_results = post_results_3_pmom_n1000,
                                           true_activ = true_activ)


col=c("#F2AB26","#0C6CCC")
list_model=c("Norm slab","p-mom slab")

boxplot_results <- function(results, criteria=c('power','FDR'), var=c("pi", "PIP","Pr_exceed_MCID")){
  
  name_var= paste0(criteria, "_", var)
  
  dataset = as.data.frame(cbind(Xi=c(sapply(results, function(x) x[[name_var]])),
                                model=rep(rep(list_model, each=100), 3),
                                scenario= rep(1:3, each= 100*2)))
  dataset$Xi = as.numeric(dataset$Xi)
  dataset$model = factor(dataset$model)
  dataset$model=ordered(dataset$model, levels =list_model)
  dataset$scenario = factor(dataset$scenario)
  dataset$scenario=ordered(dataset$scenario, levels =c("1","2","3"))
  
  list_name_var <- paste0("Scenario ", 1:3)
  
  p <- ggplot(dataset, aes(x=scenario, y=Xi, fill=model, color=model, alpha=0.2)) + 
    scale_fill_manual(values=col, name="models:")+  
    scale_color_manual(values=col, name="")+  
    geom_boxplot(lwd=0.3,fatten = 1.5, outlier.size = 0.3)+
    scale_x_discrete(labels = list_name_var) +
    theme(panel.background = element_rect(fill='white'),
          plot.background = element_rect(fill ="white"),
          axis.title = element_text(size=14),
          legend.position = "top",
          legend.text=element_text(size=10),
          legend.title = element_text(size = 10),
          plot.title = element_text(hjust = 0.2),
          title =element_text(size=18),
          legend.background = element_rect(fill='transparent'),
          panel.grid.major = element_line(color = "grey",size = 0.1))+
    ylab(paste0(criteria, ": ", var)) +
    xlab("") +
    labs(fill = "") +
    guides(color = FALSE, alpha = FALSE)
  
  print(p)
}


results_n500 = list(power_1_norm_n500, power_1_pmom_n500, 
                    power_2_norm_n500, power_2_pmom_n500, 
                    power_3_norm_n500, power_3_pmom_n500)
results_n1000 = list(power_1_norm_n1000, power_1_pmom_n1000, 
                     power_2_norm_n1000, power_2_pmom_n1000, 
                     power_3_norm_n1000, power_3_pmom_n1000)

boxplot_results(results = results_n500, criteria = 'power', var = "pi")
boxplot_results(results = results_n500, criteria = 'power', var = "PIP")
boxplot_results(results = results_n500, criteria = 'power', var = "Pr_exceed_MCID")
boxplot_results(results = results_n500, criteria = 'FDR', var = "pi")
boxplot_results(results = results_n500, criteria = 'FDR', var = "PIP")
boxplot_results(results = results_n500, criteria = 'FDR', var = "Pr_exceed_MCID")

boxplot_results(results = results_n1000, criteria = 'power', var = "pi")
boxplot_results(results = results_n1000, criteria = 'power', var = "PIP")
boxplot_results(results = results_n1000, criteria = 'power', var = "Pr_exceed_MCID")
boxplot_results(results = results_n1000, criteria = 'FDR', var = "pi")
boxplot_results(results = results_n1000, criteria = 'FDR', var = "PIP")
boxplot_results(results = results_n1000, criteria = 'FDR', var = "Pr_exceed_MCID")


table_results <- function(results, criteria=c('power','FDR'), var=c("pi", "PIP","Pr_exceed_MCID")){
  name_var= paste0(criteria, "_", var)
  
  Xi=sapply(results, function(x) x[[name_var]])
  table_final = matrix(colMeans(Xi), nrow=2,3)
  row.names(table_final) = list_model
  colnames(table_final) = paste0("Scenario ", 1:3)
  
  return(table_final)
}

table_results(results = results_n500, criteria = 'power', var = "pi")
table_results(results = results_n500, criteria = 'power', var = "PIP")
table_results(results = results_n500, criteria = 'power', var = "Pr_exceed_MCID")
table_results(results = results_n500, criteria = 'FDR', var = "pi")
table_results(results = results_n500, criteria = 'FDR', var = "PIP")
table_results(results = results_n500, criteria = 'FDR', var = "Pr_exceed_MCID")

table_results(results = results_n1000, criteria = 'power', var = "pi")
table_results(results = results_n1000, criteria = 'power', var = "PIP")
table_results(results = results_n1000, criteria = 'power', var = "Pr_exceed_MCID")
table_results(results = results_n1000, criteria = 'FDR', var = "pi")
table_results(results = results_n1000, criteria = 'FDR', var = "PIP")
table_results(results = results_n1000, criteria = 'FDR', var = "Pr_exceed_MCID")



###########################################################################
#                      analysis BCF+CART
###########################################################################

load("results_1_cart_n500.RData")
load("results_2_cart_n500.RData")
load("results_3_cart_n500.RData")

load("results_1_cart_n1000.RData")
load("results_2_cart_n1000.RData")
load("results_3_cart_n1000.RData")

true_cut<-list(true=c(0,-0.65,0.65, NA, NA),
               low=c(-0.05,-0.70,0.60, NA,NA),
               up=c(0.05,-0.60,0.70, NA,NA))

cut_analysis<- function(cart_table){
  
  length_var=length(true_cut$true)
  results=list()
  
  for (c in 1:length_var){
    temp <- sapply(cart_table$cutpoint[cart_table$var==c], function(i) i>true_cut$low[c] & i<true_cut$up[c])
    temp[is.na(temp)] <- FALSE
    results[[c]]<- temp
  }
  
  return(results)
}

included_cut_1_n500 = lapply(results_1_cart_n500, function(x) cut_analysis(x))
included_cut_2_n500 = lapply(results_2_cart_n500, function(x) cut_analysis(x))
included_cut_3_n500 = lapply(results_3_cart_n500, function(x) cut_analysis(x))

included_cut_1_n1000 = lapply(results_1_cart_n1000, function(x) cut_analysis(x))
included_cut_2_n1000 = lapply(results_2_cart_n1000, function(x) cut_analysis(x))
included_cut_3_n1000 = lapply(results_3_cart_n1000, function(x) cut_analysis(x))


power_FDR_function_CART <- function(post_results){
  
  true_var_active <- c(1,1,1,0,0)
  which_activated <- sapply(1:5, function(x) (length(post_results[[x]])>0)*x)
  length_selected<- sum(sapply(post_results, function(x) length(x)))
  
  power <- sum(sapply(which(true_var_active==1), function(x) sum(post_results[[x]]))>0)/3
  FDR_temp <- unlist(sapply(which_activated[which_activated>0], function(x) (post_results[[x]]==FALSE)/length(post_results[[x]])))
  FDR <- sum(FDR_temp)/length(FDR_temp)
  
  return(list(power=power, FDR=FDR))
}


test_CART_1_n500 <- lapply(included_cut_1_n500, function(x) power_FDR_function_CART(x))
test_CART_2_n500 <- lapply(included_cut_2_n500, function(x) power_FDR_function_CART(x))
test_CART_3_n500 <- lapply(included_cut_3_n500, function(x) power_FDR_function_CART(x))

test_CART_1_n1000 <- lapply(included_cut_1_n1000, function(x) power_FDR_function_CART(x))
test_CART_2_n1000 <- lapply(included_cut_2_n1000, function(x) power_FDR_function_CART(x))
test_CART_3_n1000 <- lapply(included_cut_3_n1000, function(x) power_FDR_function_CART(x))


round(c(mean(sapply(test_CART_1_n500, function(i) i$power)),
        mean(sapply(test_CART_2_n500, function(i) i$power)),
        mean(sapply(test_CART_3_n500, function(i) i$power))), digit=3)
round(c(mean(sapply(test_CART_1_n1000, function(i) i$power)),
        mean(sapply(test_CART_2_n1000, function(i) i$power)),
        mean(sapply(test_CART_3_n1000, function(i) i$power))), digit=3)

round(c(mean(sapply(test_CART_1_n500, function(i) i$FDR)),
        mean(sapply(test_CART_2_n500, function(i) i$FDR)),
        mean(sapply(test_CART_3_n500, function(i) i$FDR))), digit=4)
round(c(mean(sapply(test_CART_1_n1000, function(i) i$FDR)),
        mean(sapply(test_CART_2_n1000, function(i) i$FDR)),
        mean(sapply(test_CART_3_n1000, function(i) i$FDR))), digit=4)



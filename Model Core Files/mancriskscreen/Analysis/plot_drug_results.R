library(tidyverse)
library(ggplot2)
library(ggrepel)

det_output_path <- "Deterministic results/drug_analysis/"

# Deterministic results
strategies <- c(3, 0, 1, 1) #vector of strategies to simulate
nrisk_by_strategy <- c(1, 1, 5, 5)
drug_strategies <- c(0, 0, 0, 1) #Vector of drug options (0 = no drug, 1 = age-stratified Anastrazole/Tamoxifen)

n_strategies <- length(strategies)

for (i in seq(n_strategies)){
  strategy <- strategies[i]
  drug_strategy <- drug_strategies[i]
  
  for (j in seq(nrisk_by_strategy[i])){
    fname_pos <- paste(det_output_path, "Determ_", strategy, ifelse(drug_strategy==1,
                                                                    "_1_",
                                                                    "_"), j,
                           ".Rdata", sep = "")
    load(fname_pos)
    if (i==1 & j==1){
      all_results <- results %>%
        mutate(strategy = paste(strategy, ", ", ifelse(drug_strategy==0,
                                                      "no drug",
                                                      "drug"), sep = ""))
    }
    else{
      all_results <- rbind(all_results, (results %>%
                                           mutate(strategy = paste(strategy, ", ", ifelse(drug_strategy==0,
                                                                                     "no drug",
                                                                                     "drug"), sep = ""))))
    }
    
    fname_neg <- paste(det_output_path, strategy, "_", j,
                       "_negresults.Rdata", sep = "")
    load(fname_neg)
    all_results <- rbind(all_results, (results %>%
                                         mutate(strategy = paste(strategy, ", ", ifelse(drug_strategy==0,
                                                                                       "no drug",
                                                                                       "drug"), sep = ""))))
  }
}

econ_df <- all_results %>%
  select(c(QALY, strategy)) %>%
  group_by(strategy) %>%
  summarise(QALY = mean(QALY, na.rm = TRUE)) %>%
  left_join(
    all_results %>%
      select(c(Cost, strategy)) %>%
      group_by(strategy) %>%
      summarise(Cost = mean(Cost, na.rm = TRUE))
  ) %>%
  mutate(cost_per_qaly = Cost / QALY)
gradmat <- econ_df %>%
  mutate(grad_0 = (Cost - Cost[1])/(QALY - QALY[1]),
         grad_3 = (Cost - Cost[2])/(QALY - QALY[2]),
         grad_10 = (Cost - Cost[3])/(QALY - QALY[3]),
         grad_11 = (Cost - Cost[4])/(QALY - QALY[4])) %>%
  select(c(grad_0,
           grad_3,
           grad_10,
           grad_11)) %>%
  as.matrix(nrow = 4,
         ncol = 4)

flag <- TRUE
old_idx <- which.min(econ_df$QALY)
frontier_idxs <- c(old_idx)
while(flag){
  possible_targets <- which(econ_df$QALY > econ_df$QALY[old_idx])
  new_idx_unadjusted <- which.min(gradmat[old_idx, possible_targets])
  new_idx <- possible_targets[new_idx_unadjusted]
  frontier_idxs[length(frontier_idxs) + 1] <- new_idx
  if (new_idx==which.max(econ_df$QALY)){
    flag <- FALSE
  }
  old_idx <- new_idx
}

econ_df <- econ_df %>%
  mutate(frontier = "off")
econ_df$frontier[frontier_idxs] <- "on"
econ_df <- econ_df %>%
  group_by(frontier)

econ_df %>%
  ggplot(aes(x = QALY,
             y = Cost,
             label = strategy,
             group = frontier)) +
  geom_point() +
  geom_line(aes(alpha = frontier)) +
  geom_label_repel() +
  scale_alpha_manual(values = c("off" = 0, 
                                "on" = 1)) +
  theme(legend.position = "none")

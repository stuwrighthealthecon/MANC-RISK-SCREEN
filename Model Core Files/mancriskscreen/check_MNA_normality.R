# Script for confirming posterior samples from networked metanalysis of effects
# of Anastrozole and Tamoxifen are approximately normal

library(tidyverse)
library(ggplot2)

posterior_samples <- readRDS("Data/posterior_outputs.rds")

# First do efficacy

efficacy_samples <- posterior_samples$post_HRs[[1]] %>%
  select(c(HR_Tam_v_Plac,
           HR_Anas_v_Plac)) %>%
  pivot_longer(cols = c(HR_Tam_v_Plac,
                        HR_Anas_v_Plac),
               names_to = "Drug") %>%
  mutate(value = log(value)) %>%
  group_by(Drug)

efficacy_pars <- efficacy_samples %>%
  summarise(mean = mean(value),
            sd = sd(value),
            median = median(value))


efficacy_samples %>%
  ggplot(aes(x = value)) +
  geom_histogram(aes(y = after_stat(density), fill = Drug),
                 breaks = seq( min(efficacy_samples$value)-.01, max(efficacy_samples$value)+.01, by = .01),
                 alpha = .8,
                 position = "identity") +
  stat_function(fun = dnorm,
                args = list(mean = efficacy_pars %>%
                              filter(Drug == "HR_Anas_v_Plac") %>%
                              select(mean) %>%
                              deframe(),
                            sd = efficacy_pars %>%
                              filter(Drug == "HR_Anas_v_Plac") %>%
                              select(sd) %>%
                              deframe()),
                xlim = c(min(efficacy_samples$value), max(efficacy_samples$value))) +
  stat_function(fun = dnorm,
                args = list(mean = efficacy_pars %>%
                              filter(Drug == "HR_Tam_v_Plac") %>%
                              select(mean) %>%
                              deframe(),
                            sd = efficacy_pars %>%
                              filter(Drug == "HR_Tam_v_Plac") %>%
                              select(sd) %>%
                              deframe()),
                xlim = c(min(efficacy_samples$value), max(efficacy_samples$value)))


# Now do adherence

adherence_samples <- posterior_samples$post_HRs[[2]] %>%
  select(c(HR_Tam_v_Plac,
           HR_Anas_v_Plac)) %>%
  pivot_longer(cols = c(HR_Tam_v_Plac,
                        HR_Anas_v_Plac),
               names_to = "Drug") %>%
  mutate(value = log(value)) %>%
  group_by(Drug)

adherence_pars <- adherence_samples %>%
  summarise(mean = mean(value),
            sd = sd(value),
            median = median(value))


adherence_samples %>%
  ggplot(aes(x = value)) +
  geom_histogram(aes(y = after_stat(density), fill = Drug),
                 breaks = seq( min(adherence_samples$value)-.01, max(adherence_samples$value)+.01, by = .01),
                 alpha = .8,
                 position = "identity") +
  stat_function(fun = dnorm,
                args = list(mean = adherence_pars %>%
                              filter(Drug == "HR_Anas_v_Plac") %>%
                              select(mean) %>%
                              deframe(),
                            sd = adherence_pars %>%
                              filter(Drug == "HR_Anas_v_Plac") %>%
                              select(sd) %>%
                              deframe()),
                xlim = c(min(adherence_samples$value), max(adherence_samples$value))) +
  stat_function(fun = dnorm,
                args = list(mean = adherence_pars %>%
                              filter(Drug == "HR_Tam_v_Plac") %>%
                              select(mean) %>%
                              deframe(),
                            sd = adherence_pars %>%
                              filter(Drug == "HR_Tam_v_Plac") %>%
                              select(sd) %>%
                              deframe()),
                xlim = c(min(adherence_samples$value), max(adherence_samples$value)))

# Now do invasivw

invasive_samples <- posterior_samples$post_HRs[[3]] %>%
  select(c(HR_Tam_v_Plac,
           HR_Anas_v_Plac)) %>%
  pivot_longer(cols = c(HR_Tam_v_Plac,
                        HR_Anas_v_Plac),
               names_to = "Drug") %>%
  mutate(value = log(value)) %>%
  group_by(Drug)

invasive_pars <- invasive_samples %>%
  summarise(mean = mean(value),
            sd = sd(value),
            median = median(value))


invasive_samples %>%
  ggplot(aes(x = value)) +
  geom_histogram(aes(y = after_stat(density), fill = Drug),
                 breaks = seq( min(invasive_samples$value)-.01, max(invasive_samples$value)+.01, by = .01),
                 alpha = .8,
                 position = "identity") +
  stat_function(fun = dnorm,
                args = list(mean = invasive_pars %>%
                              filter(Drug == "HR_Anas_v_Plac") %>%
                              select(mean) %>%
                              deframe(),
                            sd = invasive_pars %>%
                              filter(Drug == "HR_Anas_v_Plac") %>%
                              select(sd) %>%
                              deframe()),
                xlim = c(min(invasive_samples$value), max(invasive_samples$value))) +
  stat_function(fun = dnorm,
                args = list(mean = invasive_pars %>%
                              filter(Drug == "HR_Tam_v_Plac") %>%
                              select(mean) %>%
                              deframe(),
                            sd = invasive_pars %>%
                              filter(Drug == "HR_Tam_v_Plac") %>%
                              select(sd) %>%
                              deframe()),
                xlim = c(min(invasive_samples$value), max(invasive_samples$value)))

# Now do noninvasive
noninvasive_samples <- posterior_samples$post_HRs[[4]] %>%
  select(c(HR_Tam_v_Plac,
           HR_Anas_v_Plac)) %>%
  pivot_longer(cols = c(HR_Tam_v_Plac,
                        HR_Anas_v_Plac),
               names_to = "Drug") %>%
  mutate(value = log(value)) %>%
  group_by(Drug)

noninvasive_pars <- noninvasive_samples %>%
  summarise(mean = mean(value),
            sd = sd(value),
            median = median(value))


noninvasive_samples %>%
  ggplot(aes(x = value)) +
  geom_histogram(aes(y = after_stat(density), fill = Drug),
                 breaks = seq( min(noninvasive_samples$value)-.01, max(noninvasive_samples$value)+.01, by = .01),
                 alpha = .8,
                 position = "identity") +
  stat_function(fun = dnorm,
                args = list(mean = noninvasive_pars %>%
                              filter(Drug == "HR_Anas_v_Plac") %>%
                              select(mean) %>%
                              deframe(),
                            sd = noninvasive_pars %>%
                              filter(Drug == "HR_Anas_v_Plac") %>%
                              select(sd) %>%
                              deframe()),
                xlim = c(min(noninvasive_samples$value), max(noninvasive_samples$value))) +
  stat_function(fun = dnorm,
                args = list(mean = noninvasive_pars %>%
                              filter(Drug == "HR_Tam_v_Plac") %>%
                              select(mean) %>%
                              deframe(),
                            sd = noninvasive_pars %>%
                              filter(Drug == "HR_Tam_v_Plac") %>%
                              select(sd) %>%
                              deframe()),
                xlim = c(min(noninvasive_samples$value), max(noninvasive_samples$value)))



# Compare with old outputs
loghaz_ests <- readRDS("Data/PreventionOutputs.RDS")
efficacy_mu <- loghaz_ests$AnyBC$means
efficacy_sigma <- loghaz_ests$AnyBC$vcov
dropout_mu <- loghaz_ests$Adherence$means
dropout_sigma <- loghaz_ests$Adherence$vcov

log_efficacy_samples <- posterior_samples$post_HRs[[1]] %>%
  select(c(HR_Tam_v_Plac,
           HR_Anas_v_Plac)) %>%
  mutate(Anastrozole = HR_Anas_v_Plac,
         Tamoxifen = HR_Tam_v_Plac) %>%
  select(-c(HR_Tam_v_Plac,
            HR_Anas_v_Plac)) %>%
  log()
log_dropout_samples <- posterior_samples$post_HRs[[2]] %>%
  select(c(HR_Tam_v_Plac,
           HR_Anas_v_Plac)) %>%
  mutate(Anastrozole = HR_Anas_v_Plac,
         Tamoxifen = HR_Tam_v_Plac) %>%
  select(-c(HR_Tam_v_Plac,
            HR_Anas_v_Plac)) %>%
  log()

new_efficacy_mu <- log_efficacy_samples %>%
  pivot_longer(cols = c(Tamoxifen,
                        Anastrozole),
               names_to = "Drug") %>%
  group_by(Drug) %>%
  summarise(mean = mean(value))

new_dropout_mu <- log_dropout_samples %>%
  pivot_longer(cols = c(Tamoxifen,
                        Anastrozole),
               names_to = "Drug") %>%
  group_by(Drug) %>%
  summarise(mean = mean(value))

# Plot efficacy and dropout samples

efficacy_samples %>%
  rename(eff = value) %>%
  add_column(dropout = adherence_samples$value) %>%
  ggplot(aes(x = eff, y = dropout, colour = Drug)) +
  geom_point()

# Check correlation
efficacy_samples %>%
  rename(eff = value) %>%
  add_column(dropout = adherence_samples$value) %>%
  summarise(cor = cor(eff, dropout))


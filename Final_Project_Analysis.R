# Nudge intervention and student achievement: causal analysis

# Libraries ------------------------------------------------------------------
library(tidyverse)
library(Hmisc)
library(cobalt)
library(sandwich)  # for robust SEs
library(lmtest)    # for coeftest and inference

# Reading and Doing Basic Exploration on the Data ---------------------------

data <- read.csv('data.csv')
print(head(data))
print(unique(data$z)) # so nudge intervention is binary (0,1)

# checking the shape of dataset
print(dim(data)) # There are total of 10,391 students (who are experimental units as well as measurment units in our study)

# Counting missing values in each of the column
print(sapply(data, function(x) sum(is.na(x)))) # So there are no missing values in the dataset

# Proportion of students treated (who received nudge-like intervention)
print(table(data$z))
print(sum(data$z==1) / nrow(data)) # so basically just 32.57% of students are treated, rest didn't receive the intervention

# Sample Charts -------------------------------------------------------------

# plotting the distribution of intervention (nudge)

print(
  ggplot(data, aes(x = as.factor(z), fill = as.factor(z))) +
    geom_bar() +
    labs(title = "Treatment Distribution", x = "Treatment (z)", y = "# Students", fill = "Treatment Status")
)

# plotting the distribution of outcome (student's acheivement) based on the nudge
print(
  ggplot(data, aes(x = as.factor(z), y = y, fill = as.factor(z))) +
    geom_boxplot() +
    labs(title = "Outcome Y by Treatment Group (z)", x = "Treatment (z)",
         y = "Student Achievement", fill = "Treatment Group (z)")
)

print(
  data %>%
    group_by(z) %>%
    summarise(mean_Y = mean(y),
              sd_Y = sd(y),
              count = n())
)

# Based on the above simple box plot, I can see the treated students group
# that received the intervention has visibly higher median than the control
# group, as well as has the wider IQR and also contain many positive outliers
# going up above 4. So on average treated group has better outcomes,
# suggesting a positive effect on the achievement because of nudge.
# But I want to conduct more exploration checking the covariate balance and
# estimating the causal effect with the adjustment.

# Covariate Balance Between the Treatment Groups (before and after adjusting for SchoolID) ----

covariates <- c("selfrpt", "race", "gender", "fgen",
                "urban", "mindset", "test", "sch_race", "pov", "size")

# Plotting the covariate balance before adjustment
p1 <- love.plot(x = subset(data, select = c("selfrpt", "race", "gender", "fgen",
                                            "urban", "mindset", "test", "sch_race", "pov", "size")), treat = data$z, stars = "std",
                stat = "mean.diffs")+
  theme(legend.position = "none")

# Plotting the covariate balance, stratified/blocked by school_ID
bal <- bal.tab(z ~ selfrpt + race + gender + fgen +
                 urban + mindset + test + sch_race + pov + size,
               data = data, subclass = data$schoolid, un = TRUE)

# Plot love plot for within-school covariate balance
p2 <- love.plot(bal, stat = "mean.diffs", thresholds = c(m = 0.1), abs = FALSE, stars = "std")

print(p2)

print(
  love.plot(z ~ selfrpt + race + gender + fgen +
              urban + mindset + test + sch_race + pov + size,
            data = data,
            subclass = data$schoolid,
            stat = "mean.diffs",
            thresholds = c(m = 0.1),
            abs = FALSE,
            stars = "std",
            #which = "both",  # Show both unadjusted and subclass-adjusted
            colors = c("red", "blue"),
            title = "Covariate Balance: Before vs. Post Stratification")
)

# From above metric imbalance charts (love charts), I can clearly see all the
# imbalances corresponding to school are handled after adjusting/ blocking for
# School_ID. However, one covariate at student level called selfrpt is still
# needs to adjusted as it is clearly imbalanced even after adjusting for
# schools.

# Design Based Analysis -----------------------------------------------------
# We can do this in two ways.
# 1) Further stratifying the blocks using joint blocks (schoolid * selfrpt)
# and estimating the treatment effect on the outcome.
# 2) Blocked regression with adjustment for selfrpt covariate
# Let's start with option 1

# Option 1: Design-based stratifying the blocks (schoolid * selfrpt) --------

# Custom clubbing the selfrpt based on my interpretation
data <- data %>%
  mutate(selfrpt_bin = case_when(
    selfrpt %in% c(1, 2, 3) ~ "low",
    selfrpt %in% c(4, 5)     ~ "mid",
    selfrpt %in% c(6, 7)     ~ "high",
    TRUE                     ~ NA_character_
  )) %>%
  mutate(selfrpt_bin = factor(selfrpt_bin, levels = c("low", "mid", "high")))

data <- data %>% mutate(joint_block = interaction(schoolid, selfrpt_bin, drop = TRUE))

block_ests <- data %>%
  group_by(joint_block) %>%
  summarise(
    n_b1 = sum(z == 1),
    n_b0 = sum(z == 0),
    y_1_bar = mean(y[z == 1], na.rm = TRUE),
    y_0_bar = mean(y[z == 0], na.rm = TRUE),
    s_1_2 = var(y[z == 1]),
    s_0_2 = var(y[z == 0]),
    tau_b_est = y_1_bar - y_0_bar,
    n_b = n()
  )

students_before <- sum(block_ests$n_b)

block_ests  <- block_ests %>%  filter(!is.na(tau_b_est), n_b1 >= 2, n_b0 >= 2)  # remove degenerate blocks

students_after <- sum(block_ests$n_b)

block_ests <- block_ests %>% mutate(weight_b = n_b / sum(n_b))
block_ests <- block_ests %>% mutate(var_b_est = (s_1_2/n_b1) + (s_0_2/n_b0) )

stopifnot(abs(sum(block_ests$weight_b) - 1) < 1e-6)

# global ATE and variance
tau_hat <- sum(block_ests$weight_b * block_ests$tau_b_est)
var_hat <- sum((block_ests$weight_b^2) * block_ests$var_b_est)

# 95% CI for global ATE
se_hat <- sqrt(var_hat)
ci_lower <- tau_hat - 1.96 * se_hat
ci_upper <- tau_hat + 1.96 * se_hat

cat("Estimated ATE =", round(tau_hat, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")

# Joint blocks that are dropped (because of very small / uninformative strata) ----

block_ests_full <- data %>%
  group_by(joint_block) %>%
  summarise(
    n_b1 = sum(z == 1),
    n_b0 = sum(z == 0),
    y_1_bar = mean(y[z == 1]),
    y_0_bar = mean(y[z == 0]),
    s_1_2 = var(y[z == 1]),
    s_0_2 = var(y[z == 0]),
    tau_b_est = y_1_bar - y_0_bar,
    var_b_est = (s_1_2/n_b1) + (s_0_2/n_b0),
    n_b = n(),
    .groups = "drop"
  ) %>%
  mutate(
    status = case_when(
      n_b1 < 2 ~ "fewer than 2 treated",
      n_b0 < 2 ~ "fewer than 2 control",
      n_b1 > 1 & n_b0 > 1 ~ "valid"
    )
  )

print(table(block_ests_full$status))

# Names of dropped blocks
dropped_blocks <- block_ests_full %>% filter(status != "valid")
cat("Dropped blocks (either no treated or no control):\n")
cat("% of Students covered by valid joint blocks ", round(students_after*100/students_before, 2), "\n")

print(length(dropped_blocks$joint_block)) # count of joint blocks that are dropped

print(
  ggplot(block_ests_full %>% filter(status == "valid"), aes(x = n_b, y = tau_b_est, size = n_b/ sum(n_b))) +
    geom_point(alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(title = "Block Size vs Estimated Treatment Effect (tau_b)",
         x = "Block Size", y = "Block-level Treatment Effect") +
    labs(
      title = "Block Size vs Estimated Treatment Effect (tau_b)",
      x = "Block Size",
      y = "Block-level Treatment Effect",
      size = "Block Weight"
    ) +
    theme_minimal()
)

# Post-stratification the data (using schoolid, selfrpt_bin, and fgen) ------

# Create joint block using interaction between schoolid and selfrpt_bin
data_v2 <- data %>%
  mutate(joint_block = interaction(schoolid, selfrpt_bin, fgen, drop = TRUE))

block_ests_v2 <- data_v2 %>%
  group_by(joint_block) %>%
  summarise(
    n_b1 = sum(z == 1),
    n_b0 = sum(z == 0),
    y_1_bar = mean(y[z == 1], na.rm = TRUE),
    y_0_bar = mean(y[z == 0], na.rm = TRUE),
    s_1_2 = var(y[z == 1]),
    s_0_2 = var(y[z == 0]),
    tau_b_est = y_1_bar - y_0_bar,
    n_b = n()
  )

students_before <- sum(block_ests_v2$n_b)

block_ests_v2  <- block_ests_v2 %>%  filter(!is.na(tau_b_est), n_b1 >= 2, n_b0 >= 2)  # remove degenerate blocks

students_after <- sum(block_ests_v2$n_b)

block_ests_v2 <- block_ests_v2 %>% mutate(weight_b = n_b / sum(n_b))
block_ests_v2 <- block_ests_v2 %>% mutate(var_b_est = (s_1_2/n_b1) + (s_0_2/n_b0) )

stopifnot(abs(sum(block_ests$weight_b) - 1) < 1e-6)

# global ATE and variance
tau_hat_v2 <- sum(block_ests_v2$weight_b * block_ests_v2$tau_b_est)
var_hat_v2 <- sum((block_ests_v2$weight_b^2) * block_ests_v2$var_b_est)

# 95% CI for global ATE
se_hat_v2 <- sqrt(var_hat_v2)
ci_lower_v2 <- tau_hat_v2 - 1.96 * se_hat_v2
ci_upper_v2 <- tau_hat_v2 + 1.96 * se_hat_v2

cat("Estimated ATE =", round(tau_hat_v2, 4), "\n")
cat("95% CI: [", round(ci_lower_v2, 4), ",", round(ci_upper_v2, 4), "]\n")

# Option 2: Fixed-effects Regression with Adjustment ------------------------

# fitting the linear model
model_blocked <- lm(y ~ z + selfrpt_bin + factor(schoolid), data = data)

# measuring robust standard errors
robust_se <- vcovCL(model_blocked, cluster = ~schoolid)

summary_blocked <- coeftest(model_blocked, vcov = robust_se)

# Pulling treatment effect estimate and CI
tau_hat_reg <- summary_blocked["z", "Estimate"]
se_hat_reg <- summary_blocked["z", "Std. Error"]
ci_reg <- confint(model_blocked, vcov. = robust_se)["z", ]

cat("ATE Estimate (Blocked Regression):", round(tau_hat_reg, 4), "\n")
cat("Robust SE:", round(se_hat_reg, 4), "\n")
cat("95% CI: [", round(ci_reg[1], 4), ",", round(ci_reg[2], 4), "]\n")

# Option 2: Fixed-effects Regression with Adjustment (using fgen as well) ----

# fitting the linear model
model_blocked <- lm(y ~ z + selfrpt_bin + fgen + factor(schoolid), data = data)

# measuring robust standard errors
robust_se <- vcovCL(model_blocked, cluster = ~schoolid)

summary_blocked <- coeftest(model_blocked, vcov = robust_se)

# Pulling treatment effect estimate and CI
tau_hat_reg <- summary_blocked["z", "Estimate"]
se_hat_reg <- summary_blocked["z", "Std. Error"]
ci_reg <- confint(model_blocked, vcov. = robust_se)["z", ]

cat("ATE Estimate (Blocked Regression):", round(tau_hat_reg, 4), "\n")
cat("Robust SE:", round(se_hat_reg, 4), "\n")
cat("95% CI: [", round(ci_reg[1], 4), ",", round(ci_reg[2], 4), "]\n")

# Propensity Score-Based Estimation -----------------------------------------

# estimating propensity scores
ps_model <- glm(z ~ selfrpt_bin + factor(schoolid), data = data, family = binomial)

data$pscore <- predict(ps_model, type = "response") # adding propensity scores to the data

# Plot propensity score distributions by treatment
print(
  ggplot(data, aes(x = pscore, fill = as.factor(z))) +
    geom_histogram(binwidth = 0.02, position = "identity", alpha = 0.7) +
    labs(title = "Propensity Score Overlap by Treatment Status",
         x = "Propensity Score", y = "Count", fill = "Treatment (z)") +
    theme_minimal()
)

# Computing stabilized IP weights (optional for better finite sample behavior)
treated_prob <- mean(data$z == 1)
control_prob <- mean(data$z == 0)

data <- data %>%
  mutate(
    weight_ipw = ifelse(z == 1, treated_prob / pscore, control_prob / (1 - pscore))
  )

# Weighted regression of Y on z using IPW
model_ipw <- lm(y ~ z, data = data, weights = weight_ipw)

# Robust SEs (you can use ordinary SEs for weighted regressions too)
se_ipw <- sqrt(diag(vcovHC(model_ipw, type = "HC2")))

# Extract ATE estimate and 95% CI
tau_hat_ipw <- coef(model_ipw)["z"]
ci_ipw <- confint(model_ipw, level = 0.95)

# Print results
cat("ATE Estimate (IPW):", round(tau_hat_ipw, 4), "\n")
cat("95% CI: [", round(ci_ipw["z", 1], 4), ",", round(ci_ipw["z", 2], 4), "]\n")

# Propensity Score-Based Estimation (using fgen as well) --------------------

# estimating propensity scores
ps_model <- glm(z ~ selfrpt_bin + fgen+ factor(schoolid), data = data, family = binomial)

data$pscore <- predict(ps_model, type = "response") # adding propensity scores to the data

# Plot propensity score distributions by treatment
print(
  ggplot(data, aes(x = pscore, fill = as.factor(z))) +
    geom_histogram(binwidth = 0.02, position = "identity", alpha = 0.7) +
    labs(title = "Propensity Score Overlap by Treatment Status",
         x = "Propensity Score", y = "Count", fill = "Treatment (z)") +
    theme_minimal()
)

# Computing stabilized IP weights (optional for better finite sample behavior)
treated_prob <- mean(data$z == 1)
control_prob <- mean(data$z == 0)

data <- data %>%
  mutate(
    weight_ipw = ifelse(z == 1, treated_prob / pscore, control_prob / (1 - pscore))
  )

# Weighted regression of Y on z using IPW
model_ipw <- lm(y ~ z, data = data, weights = weight_ipw)

# Robust SEs (you can use ordinary SEs for weighted regressions too)
se_ipw <- sqrt(diag(vcovHC(model_ipw, type = "HC2")))

# Extract ATE estimate and 95% CI
tau_hat_ipw <- coef(model_ipw)["z"]
ci_ipw <- confint(model_ipw, level = 0.95)

# Print results
cat("ATE Estimate (IPW):", round(tau_hat_ipw, 4), "\n")
cat("95% CI: [", round(ci_ipw["z", 1], 4), ",", round(ci_ipw["z", 2], 4), "]\n")

# Normalize weights for Hajek Estimator -------------------------------------

# Normalize weights
sum_treated_weights <- sum(data$weight_ipw[data$z == 1])
sum_control_weights <- sum(data$weight_ipw[data$z == 0])

data <- data %>%
  mutate(
    weight_hajek = ifelse(z == 1, weight_ipw / sum_treated_weights,
                          weight_ipw / sum_control_weights)
  )

# Re-run weighted regression with Hajek weights
model_hajek <- lm(y ~ z, data = data, weights = weight_hajek)

# Extract and print Hajek estimate
tau_hat_hajek <- coef(model_hajek)["z"]

#ci_hajek <- confint(model_hajek, level = 0.95)
#cat("ATE Estimate (Hajek Normalized IPW):", round(tau_hat_hajek, 4), "\n")
#cat("95% CI: [", round(ci_hajek["z", 1], 4), ",", round(ci_hajek["z", 2], 4), "]\n")

#-----------------------------------------------------------------------------

robust_se <- sqrt(diag(vcovHC(model_hajek, type = "HC2")))
ci_lower <- tau_hat_hajek - 1.96 * robust_se["z"]
ci_upper <- tau_hat_hajek + 1.96 * robust_se["z"]

cat("Estimated ATE =", round(tau_hat_hajek, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")

# Covariate Balance Across Adjustments (absolute SMD) -----------------------
# Moved here from the exploration section: needs weight_ipw and weight_hajek.

# Create balance object with subclass - ADD un = TRUE to get unadjusted values
bal_subclass <- bal.tab(
  z ~ selfrpt + race + gender + fgen +
    urban + mindset + test + sch_race + pov + size,
  data = data,
  subclass = data$schoolid,
  s.d.denom = "pooled",
  un = TRUE
)

# Create other balance objects
bal_ipw <- bal.tab(
  z ~ selfrpt + race + gender + fgen +
    urban + mindset + test + sch_race + pov + size,
  data = data,
  weights = "weight_ipw",
  s.d.denom = "pooled"
)

bal_hajek <- bal.tab(
  z ~ selfrpt + race + gender + fgen +
    urban + mindset + test + sch_race + pov + size,
  data = data,
  weights = "weight_hajek",
  s.d.denom = "pooled"
)

# For subclass object, extract both unadjusted and adjusted
bal_unadj_df <- data.frame(
  variable = rownames(bal_subclass$Balance),
  diff = abs(bal_subclass$Balance$Diff.Un),
  method = "Unadjusted",
  stringsAsFactors = FALSE
)

bal_strat_df <- data.frame(
  variable = rownames(bal_subclass$Balance),
  diff = abs(bal_subclass$Balance$Diff.Adj),
  method = "Stratified",
  stringsAsFactors = FALSE
)

bal_ipw_df <- data.frame(
  variable = rownames(bal_ipw$Balance),
  diff = abs(bal_ipw$Balance$Diff.Adj),
  method = "IPW",
  stringsAsFactors = FALSE
)

bal_hajek_df <- data.frame(
  variable = rownames(bal_hajek$Balance),
  diff = abs(bal_hajek$Balance$Diff.Adj),
  method = "Hajek",
  stringsAsFactors = FALSE
)

# Combine all balance statistics
bal_df <- bind_rows(
  bal_unadj_df,
  bal_strat_df,
  bal_ipw_df,
  bal_hajek_df
)

# Remove any rows with missing values
bal_df <- bal_df %>% filter(!is.na(diff))

# Order covariates by descending unadjusted AMD
unadj_order <- bal_unadj_df %>%
  arrange(diff) %>%
  pull(variable)

# Set factor levels with this order
bal_df$variable <- factor(bal_df$variable, levels = unadj_order)

# Set factor levels for method
bal_df$method <- factor(bal_df$method,
                        levels = c("Unadjusted", "Stratified", "IPW", "Hajek"))

# Create the love plot without lines
print(
  ggplot(bal_df, aes(x = diff, y = variable, color = method, shape = method)) +
    geom_vline(xintercept = 0.1, linetype = "dashed", color = "black", linewidth = 0.6) +
    geom_point(size = 4, alpha = 0.9) +
    scale_color_manual(
      name = "Type",
      values = c("Unadjusted" = "red",
                 "Stratified" = "blue",
                 "IPW" = "purple",
                 "Hajek" = "darkgreen")
    ) +
    scale_shape_manual(
      name = "Type",
      values = c("Unadjusted" = 16,    # circle
                 "Stratified" = 15,    # square
                 "IPW" = 17,           # triangle
                 "Hajek" = 18)         # diamond
    ) +
    labs(
      title = "Covariate Balance Across Different Adjustments",
      x = "Absolute Standardized Mean Differences",
      y = ""
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "right",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 11),
      axis.text.x = element_text(size = 10),
      axis.title.x = element_text(size = 12, face = "bold")
    )
)

# Covariate Balance Across Adjustments (signed) -----------------------------

# Stratification (ATE) weights by school; weight_strat was used but never defined
# in the Rmd: (school share of all students) / (school share of own arm)
data <- data %>%
  group_by(schoolid) %>%
  mutate(n_school = n()) %>%
  group_by(schoolid, z) %>%
  mutate(n_school_arm = n()) %>%
  group_by(z) %>%
  mutate(weight_strat = (n_school / nrow(data)) / (n_school_arm / n())) %>%
  ungroup() %>%
  select(-n_school, -n_school_arm) %>%
  as.data.frame()

# Create all balance objects
bal_unadj <- bal.tab(
  z ~ selfrpt + race + gender + fgen +
    urban + mindset + test + sch_race + pov + size,
  data = data,
  s.d.denom = "pooled"
)

bal_strat <- bal.tab(
  z ~ selfrpt + race + gender + fgen +
    urban + mindset + test + sch_race + pov + size,
  data = data,
  weights = "weight_strat",
  s.d.denom = "pooled"
)

bal_ipw <- bal.tab(
  z ~ selfrpt + race + gender + fgen +
    urban + mindset + test + sch_race + pov + size,
  data = data,
  weights = "weight_ipw",
  s.d.denom = "pooled"
)

bal_hajek <- bal.tab(
  z ~ selfrpt + race + gender + fgen +
    urban + mindset + test + sch_race + pov + size,
  data = data,
  weights = "weight_hajek",
  s.d.denom = "pooled"
)

# Extract balance statistics
extract_balance_correct <- function(bal_obj, method_name) {
  bal_table <- bal_obj$Balance
  
  df <- data.frame(
    variable = rownames(bal_table),
    diff = bal_table$Diff.Adj,
    method = method_name,
    stringsAsFactors = FALSE
  )
  
  if (method_name == "Unadjusted") {
    df$diff <- bal_table$Diff.Un
  }
  
  return(df)
}

# Combine all balance statistics
bal_df <- bind_rows(
  extract_balance_correct(bal_unadj, "Unadjusted"),
  extract_balance_correct(bal_strat, "Stratified"),
  extract_balance_correct(bal_ipw, "IPW"),
  extract_balance_correct(bal_hajek, "Hajek")
)

# Remove any rows with missing values
bal_df <- bal_df %>% filter(!is.na(diff))

# Define the covariate order
covariate_order <- c("selfrpt", "race", "gender_2", "fgen",
                     "urban", "mindset", "test", "sch_race", "pov", "size")

# Reverse the order for plotting
bal_df$variable <- factor(bal_df$variable, levels = rev(covariate_order))

# Create the love plot matching the image format
print(
  ggplot(bal_df, aes(x = diff, y = variable, color = method, shape = method)) +
    geom_vline(xintercept = 0, linetype = "solid", color = "black", linewidth = 0.8) +
    geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed", color = "black", linewidth = 0.6) +
    geom_point(size = 4, alpha = 0.8) +
    scale_color_manual(
      name = "Sample",
      values = c("Unadjusted" = "red",
                 "Stratified" = "blue",
                 "IPW" = "purple",
                 "Hajek" = "darkgreen")
    ) +
    scale_shape_manual(
      name = "Sample",
      values = c("Unadjusted" = 16,  # circle
                 "Stratified" = 16,  # circle
                 "IPW" = 16,         # circle
                 "Hajek" = 16)       # circle
    ) +
    labs(
      title = "Covariate Balance: Before vs. Post Stratification\nAcross Subclasses",
      x = "Mean Differences",
      y = ""
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "right",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "gray90"),
      axis.text.y = element_text(size = 11),
      axis.text.x = element_text(size = 10),
      axis.title.x = element_text(size = 12, face = "bold")
    )
)

print(head(data))

# AIPW: Augmented Inverse Probability Weighting Estimator -------------------

# Fitting outcome models by the treatment group
model_0 <- lm(y ~ selfrpt_bin + factor(schoolid), data = filter(data, z == 0))
model_1 <- lm(y ~ selfrpt_bin + factor(schoolid), data = filter(data, z == 1))

# Predict outcomes for all students under both treatment conditions
data$mu_0 <- predict(model_0, newdata = data)
data$mu_1 <- predict(model_1, newdata = data)

# AIPW estimator for ATE
data <- data %>%
  mutate(
    aipw_term = (z * (y - mu_1) / pscore) - ((1 - z) * (y - mu_0) / (1 - pscore)) + (mu_1 - mu_0)
  )

# Estimate ATE and its variance
tau_hat_aipw <- mean(data$aipw_term)
se_hat_aipw <- sd(data$aipw_term) / sqrt(nrow(data))
ci_lower <- tau_hat_aipw - 1.96 * se_hat_aipw
ci_upper <- tau_hat_aipw + 1.96 * se_hat_aipw

# Print results
cat("AIPW Estimate (tau_hat):", round(tau_hat_aipw, 4), "\n")
cat("Robust SE:", round(se_hat_aipw, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")

# AIPW: Augmented Inverse Probability Weighting Estimator (using fgen as well) ----

# Fitting outcome models by the treatment group
model_0 <- lm(y ~ selfrpt_bin + fgen + factor(schoolid), data = filter(data, z == 0))
model_1 <- lm(y ~ selfrpt_bin + fgen + factor(schoolid), data = filter(data, z == 1))

# Predict outcomes for all students under both treatment conditions
data$mu_0 <- predict(model_0, newdata = data)
data$mu_1 <- predict(model_1, newdata = data)

# AIPW estimator for ATE
data <- data %>%
  mutate(
    aipw_term = (z * (y - mu_1) / pscore) - ((1 - z) * (y - mu_0) / (1 - pscore)) + (mu_1 - mu_0)
  )

# Estimate ATE and its variance
tau_hat_aipw <- mean(data$aipw_term)
se_hat_aipw <- sd(data$aipw_term) / sqrt(nrow(data))
ci_lower <- tau_hat_aipw - 1.96 * se_hat_aipw
ci_upper <- tau_hat_aipw + 1.96 * se_hat_aipw

# Print results
cat("AIPW Estimate (tau_hat):", round(tau_hat_aipw, 4), "\n")
cat("Robust SE:", round(se_hat_aipw, 4), "\n")
cat("95% CI: [", round(ci_lower, 4), ",", round(ci_upper, 4), "]\n")

# Conclusion:
# The close agreement across all the data analysis methods provide strong
# evidence that the nudge intervention had a positive and statistically
# significant impact on the student achievement. I carefully adjusted for
# school context and student prior expectations, which were shown to be key
# confounders.
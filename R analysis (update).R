library(tidyverse)
library(ggridges)
library(ggplot2)
library(extrafont)
windowsFonts(Arial = windowsFont("Arial"))
library(lme4)
library(lmerTest) #to get p values from "summary(lm_model)", " ANOVA III with Satterthwaite’s approximation for degrees of freedom""
library(DHARMa)  #testDispersion, simulateResiduals
library(emmeans)
library(glmmTMB) #Beta-Binomial, NB, "ar1" function
library(car) #ANOVA III with Wald chi-square tests
library(mgcv) #gam

####<1. RT: Rank>####
#"Rank" represents one lunar cycle, total of 28 days
Rank_RT.UPDATE  <- read_csv("C:/Users/lamkw/Downloads/3. R test/Nano Project (Louis Laptop)/1. Rank_RT(Update).csv")

Rank_RT.UPDATE$M <-as.factor(Rank_RT.UPDATE$M)
Rank_RT.UPDATE$Rank <- as.numeric(Rank_RT.UPDATE$Rank)
Rank_RT.UPDATE$Lunar_Month <-as.factor(Rank_RT.UPDATE$Lunar_Month)
Rank_RT.UPDATE$lunar_day <-as.numeric(Rank_RT.UPDATE$lunar_day)
Rank_RT.UPDATE$Source <- as.factor(Rank_RT.UPDATE$Source)
Rank_RT.UPDATE$colony_id <-as.factor(Rank_RT.UPDATE$colony_id)
Rank_RT.UPDATE$Tank <- as.factor(Rank_RT.UPDATE$Tank)
Rank_RT.UPDATE$RO <- as.integer(Rank_RT.UPDATE$RO)
head(Rank_RT.UPDATE)

#Find weighted.MLD
#For RT, remove "Temp" first as "Temp" has more NAs than "RO" (in "RO, NA = no collection)
#If not,  "na.omit" code will remove rows that have "RO" but NA in "Temp" -> affecting MLD
Rank_RT.UPDATE.noTemp <-
  Rank_RT.UPDATE%>%
  select(-"Temp")

#1. Find monthly sum RO
RT_sum_Update <-
  Rank_RT.UPDATE.noTemp%>%
  group_by(colony_id, Source, M)%>%
  mutate(month.sum = sum(RO, na.rm=T))

#2. calculate RT weight based on RO/month.sum
RT_weight_Update <- 
  RT_sum_Update%>%
  mutate(RT_weight = (RO/month.sum))

#Remove NA (NAs because no collection)
RT_weight_no.NA_Update_Update <- na.omit(RT_weight_Update)

#3. MLD
#(1) MLD of each colony --> for "1.2 Analysis" LMER analysis
RT.MLD_Update <- 
  RT_weight_no.NA_Update_Update%>%
  group_by(colony_id, Source, Tank, M)%>%
  summarise(W.MLD = weighted.mean(Rank,RT_weight))
print(RT.MLD_Update, n=79)
write.csv(RT.MLD_Update, file = "RT.MLD_Update2.csv", row.names = FALSE)

#Find the mean W.MLD of each population within each reproductive cycle
rt <- read.csv("RT.MLD_Update2.csv")

lunar_lookup <- Rank_RT.UPDATE |>
  distinct(M, Rank, lunar_day)

rt |>
  filter(is.finite(W.MLD)) |>
  group_by(M, Source) |>
  summarise(
    n = n(),
    mean_W.MLD = mean(W.MLD),
    .groups = "drop"
  ) |>
  mutate(Rank = floor(mean_W.MLD + 0.5)) |>
  left_join(lunar_lookup, by = c("M", "Rank")) |>
  arrange(M, Source)


####*1.1.1 Plot ####
#x = Rank -> then transform "x value" manually back to corresponding lunar day. 
#OL
OL_RT_subset<-
  RT_weight_no.NA_Update%>%
  filter(Source =="OL")

#set reproductive cycles in order
OL_RT_subset$Lunar_Month <- factor(OL_RT_subset$M, 
                                   levels=c("M1", "M2", "M3", "M4", "M5", "M6"))
OL.plot <-
  ggplot(data=OL_RT_subset, aes(y=M, x=Rank)) +
  geom_density_ridges(aes(height=after_stat(density),
                          weight=RT_weight),    
                      scale= 0.95,
                      stat="density", fill="#D55E00", bw=0.5)+    #specify bandwidth
  scale_x_continuous(limits=c(1, 30), breaks=c(1,5,10,15,20,25))+
  scale_y_discrete(limits = rev)+
  geom_vline(xintercept=5, linetype="dashed", 
             color = "black", linewidth=0.5)+
  theme_classic()+
  xlab("Lunar day")+
  ylab("Reproductive cycle")+
  theme(text=element_text(size=14,  family="Arial"))+
  theme(axis.title.y = element_text(margin = margin(r=10)),
        axis.title.x = element_text(margin = margin(t=10)))
OL.plot


#IL
IL_RT_subset<-
  RT_weight_no.NA_Update%>%
  filter(Source =="IL")

#set reproductive cycles in order
IL_RT_subset$Lunar_Month <- factor(IL_RT_subset$M, 
                                   levels=c("M1", "M2", "M3", "M4", "M5", "M6"))

IL.plot <-
  ggplot(data=IL_RT_subset, aes(y=M, x=Rank)) +
  geom_density_ridges(aes(height=after_stat(density),
                          weight=RT_weight),    
                      scale= 0.95,
                      stat="density", fill="#0072B2", bw=0.5)+
  scale_x_continuous(limits=c(1, 30), breaks=c(1,5,10,15,20,25))+
  scale_y_discrete(limits = rev)+
  geom_vline(xintercept=5, linetype="dashed", 
             color = "black", linewidth=0.5)+
  theme_classic()+
  xlab("Lunar day")+
  ylab("Reproductive cycle")+
  theme(text=element_text(size=14,  family="Arial"))+
  theme(axis.title.y = element_text(margin = margin(r=10)),
        axis.title.x = element_text(margin = margin(t=10)))
IL.plot


####*1.1.2 Analysis####
#Linear mixed effect model
WT.MLD.lmer <- lmer(W.MLD~Source*M + (1|Tank) + (1|colony_id), data=RT.MLD_Update)

#check assumptions
plot(fitted(WT.MLD.lmer),residuals(WT.MLD.lmer))
hist(residuals(WT.MLD.lmer))
qqnorm(residuals(WT.MLD.lmer))
simulationOutput.WT.MLD.lmer <- simulateResiduals(fittedModel = WT.MLD.lmer, plot = T)
testDispersion(simulationOutput.WT.MLD.lmer)

summary(WT.MLD.lmer)
#Random effects:
# Groups    Name        Variance Std.Dev.
# colony_id (Intercept) 0.38147  0.6176  
# Tank      (Intercept) 0.02467  0.1571  
# Residual              3.80381  1.9503 
# => Random effect: colony_id: 9.06%, Tank = 0.59%

anova(WT.MLD.lmer)
#          Sum Sq Mean Sq NumDF  DenDF F value   Pr(>F)    
#Source    16.814  16.814     1 13.274  4.4204 0.055135 .  
#M        186.522  46.630     4 55.268 12.2589 3.34e-07 ***
#Source:M  71.722  17.931     4 55.573  4.7138 0.002398 ** 


#Post hoc
#[1] Within same month, IL vs OL
W.MLD.posthoc <- emmeans(WT.MLD.lmer, pairwise~Source|M)
#M = M1:
# contrast estimate    SE   df t.ratio p.value
# IL - OL     4.015 0.964 63.6   4.163 <0.00011 ***

#M = M2:
#contrast estimate    SE   df t.ratio p.value
#IL - OL     0.686 1.140 66.0   0.599  0.5513

#M = M3:
#  contrast estimate    SE   df t.ratio p.value
#IL - OL     1.191 1.100 65.2   1.086  0.2815

#M = M4:
#  contrast estimate    SE   df t.ratio p.value
#IL - OL    -1.765 1.030 65.1  -1.718  0.0905

#M = M6:
#  contrast estimate    SE   df t.ratio p.value
#IL - OL     1.476 0.964 63.6   1.531  0.1308

#[2] Within same source, month vs month
W.MLD.posthoc2 <- emmeans(WT.MLD.lmer, pairwise~M|Source)
#Source = IL:
# contrast estimate    SE   df t.ratio p.value
# M1 - M2   2.29030 1.060 56.7   2.169  0.2062
# M1 - M3   5.46677 0.996 55.8   5.487 <0.0001    ***
# M1 - M4   4.74805 0.952 54.4   4.985 <0.0001 ***
# M1 - M6   1.03395 0.919 53.3   1.125  0.7929
# M2 - M3   3.17647 1.090 54.7   2.907  0.0403 *
# M2 - M4   2.45775 1.090 58.1   2.251  0.1758
# M2 - M6  -1.25635 1.060 56.7  -1.190  0.7570
# M3 - M4  -0.71872 1.030 57.2  -0.697  0.9563 
# M3 - M6  -4.43282 0.996 55.8  -4.449  0.0004 ***
# M4 - M6  -3.71410 0.952 54.4  -3.900  0.0024    **

#Source = OL:
# contrast estimate    SE   df t.ratio p.value
# M1 - M2  -1.03879 0.996 55.8  -1.043  0.8343
# M1 - M3   2.64325 0.996 55.8   2.653  0.0744
# M1 - M4  -1.03127 0.952 54.4  -1.083  0.8143
# M1 - M6  -1.50457 0.919 53.3  -1.636  0.4814
# M2 - M3   3.68205 1.040 53.3   3.532  0.0074 **
# M2 - M4   0.00752 1.020 57.3   0.007  1.0000
# M2 - M6  -0.46578 0.996 55.8  -0.468  0.9899
# M3 - M4  -3.67453 1.020 57.3  -3.587  0.0060 **
# M3 - M6  -4.14783 0.996 55.8  -4.164  0.0010 **
# M4 - M6  -0.47330 0.952 54.4  -0.497  0.9873




####<1.2 W.MLD vs Temp>####
#Individual MLD vs corresponding mean monthly temp.
#Getting MLD
#1. Remove NA in "RO"
Rank_RT.noNA <- 
  Rank_RT.UPDATE%>%
  filter(!is.na(RO))

#2. Find monthly sum RO
RT_sum.2 <-
  Rank_RT.noNA%>%
  group_by(colony_id, Source, M)%>%
  mutate(month.sum = sum(RO, na.rm=T))

#3. calculate RT weight based on RO/month.sum
RT_weight.2 <- 
  RT_sum.2%>%
  mutate(RT_weight = (RO/month.sum))

#4. MLD and monthly temp
RT.MLD.2 <- 
  RT_weight.2%>%
  group_by(colony_id, Source, Tank, M)%>%
  summarise(
    MM = mean(Temp, na.rm = TRUE), 
    W.MLD = weighted.mean(Rank, RT_weight, na.rm = TRUE)
  )


#### *1.2.1 Analysis####
RT.MLD.2$Source<-as.factor(RT.MLD.2$Source)

MLD_temp_lmm <- lmer(
  W.MLD ~ poly(MM, 2, raw = TRUE) * Source + (1 | Tank) + (1 | colony_id),
  data = RT.MLD.2,
  REML = TRUE
)

MLD_temp_lmm_reduced <- lmer(
  W.MLD ~ poly(MM, 2, raw = TRUE) + Source + (1 | Tank) + (1 | colony_id),
  data = RT.MLD.2, 
  REML = TRUE
)

anova(MLD_temp_lmm, MLD_temp_lmm_reduced)   
#                     npar    AIC    BIC  logLik -2*log(L)  Chisq Df Pr(>Chisq)
#MLD_temp_lmm_reduced    7 361.24 377.83 -173.62    347.24                       -> use this one
#MLD_temp_lmm            9 361.17 382.49 -171.58    343.17 4.0741  2     0.1304
# => identical AIC, but smaller BIC for "MLD_temp_lmm_reduced"

sim_res <- simulateResiduals(MLD_temp_lmm_reduced, plot = TRUE)
anova(MLD_temp_lmm_reduced, type = 3)   
#Type III Analysis of Variance Table with Satterthwaite's method
#                         Sum Sq Mean Sq NumDF  DenDF F value    Pr(>F)    
#poly(MM, 2, raw = TRUE) 175.900  87.950     2 61.429 18.6283 4.748e-07 ***
#Source                   28.471  28.471     1 13.414  6.0303    0.0284 *  

summary(MLD_temp_lmm_reduced)
# Random effects:
#Groups    Name        Variance Std.Dev.
#colony_id (Intercept) 0.26916  0.5188  
#Tank      (Intercept) 0.05995  0.2449  
#Residual              4.72131  2.1729 
#=> Random effect: Colony_id: 5.33%, Tank: 1.19%

# Fixed effects:
#                          Estimate Std. Error        df t value Pr(>|t|)   
#poly(MM, 2, raw = TRUE)1   29.1498     9.8425   61.6294   2.962  0.00434 **
#poly(MM, 2, raw = TRUE)2   -0.5361     0.1883   61.6417  -2.847  0.00599 **
#SourceOL                   -1.3510     0.5501   13.4138  -2.456  0.02840 * 



####*1.2.2 Plot####
# 1. Recover the observations used in your statistical model
fit_data <- model.frame(MLD_temp_lmm_reduced)

# With raw = TRUE, the first polynomial column is MM in °C
plot_df <- data.frame(
  MM     = fit_data[["poly(MM, 2, raw = TRUE)"]][, 1],
  W.MLD  = fit_data$W.MLD,
  Source = fit_data$Source
)

# 2. Predict W.MLD across the observed temperature range for both sources
temp_grid <- seq(min(plot_df$MM), max(plot_df$MM), length.out = 100)

predict_df <- expand.grid(
  MM = temp_grid,
  Source = c("IL", "OL"),
  stringsAsFactors = FALSE
)

predict_df$pred_seq_day <- predict(
  MLD_temp_lmm_reduced,
  newdata = predict_df,
  re.form = NA
)

# 3. Plot observed W.MLD values and model-predicted curves
WMLD_MMT <- ggplot() +
  geom_point(
    data = plot_df,
    aes(x = MM, y = W.MLD, color = Source, shape = Source),
    alpha = 0.5,
    size = 2.5,
    position = position_jitter(width = 0.05, height = 0, seed = 1)
  ) +
  geom_line(
    data = predict_df,
    aes(x = MM, y = pred_seq_day, color = Source),
    linewidth = 1.2
  ) +
  scale_color_manual(
    values = c(IL = "#0072B2", OL = "#D55E00"),
    breaks = c("IL", "OL"),
    labels = c("Inlet", "Outlet")
  ) +
  scale_shape_manual(
    values = c(IL = 16, OL = 17),
    breaks = c("IL", "OL"),
    labels = c("Inlet", "Outlet")
  ) +
  scale_y_continuous(
    limits = c(1, 25),
    breaks = seq(1, 25, by = 5)
  ) +
  labs(
    x = "Mean monthly temperature (°C)",
    y = "Lunar day",
    color = "Coral source",
    shape = "Coral source"
  ) +
  theme_classic() +
  theme(
    text = element_text(size = 12, family = "Arial"),
    legend.position = "top",
    axis.text = element_text(color = "black")
  )
WMLD_MMT


####<1.3 Autocorrelation>####
library(readr)
library(dplyr)
library(ggplot2)
library(minpack.lm)
acf_data  <- read_csv("C:/Users/lamkw/Downloads/3. R test/Nano Project (Louis Laptop)/1.1 RT_Autocorrelation (Update).csv",
                      na = c("", "NA"),
                      col_types = cols(
                        colony_id = col_character(),
                        Date = col_date(format = "%m/%d/%Y"),
                        RO = col_integer()
                      ))

#Checking file:
#For exmaple, read_csv() converts "12" in RO to the integer 12 and "11/13/2023" in Date to a date. If it finds "twelve" in a column specified as integers, 
#it records a parsing problem. 
#A blank that you’ve told R to read as NA is handled as an expected missing value.
stop_for_problems(acf_data)
#Check and stop the script if any row is missing a colony ID or if the file contains a number of distinct colony IDs other than 18. The L makes 18L an integer in R.
stopifnot(!anyNA(acf_data$colony_id), n_distinct(acf_data$colony_id) == 18L)

# 1. Calculate the ACF on each complete daily series
acf_results <- acf_data %>%
  group_by(colony_id) %>%
  group_modify(~ {
    daily <- arrange(.x, Date)
    stopifnot(
      nrow(daily) == 177L,
      !anyNA(daily$Date),
      all(diff(as.integer(daily$Date)) == 1L)
    )
    
    ro <- daily$RO
    acf_res <- stats::acf(
      ro, lag.max = 100L, plot = FALSE, na.action = stats::na.pass
    )
    
    lags <- as.integer(acf_res$lag)[-1L]
    observed <- !is.na(ro)
    n_pairs <- vapply(lags, function(k) {
      i <- seq_len(length(ro) - k)
      sum(observed[i] & observed[i + k])
    }, integer(1))
    
    tibble(Lag = lags, ACF = as.numeric(acf_res$acf)[-1L], N_pairs = n_pairs)
  }) %>%
  ungroup() %>%
  rename(Colony = colony_id)

# 2. Apply the empirical peak rule with missing lags in place
get_acf_peaks <- function(df, threshold = 0.1) {
  df <- arrange(df, Lag)
  previous <- dplyr::lag(df$ACF)
  following <- dplyr::lead(df$ACF)
  
  peak_idx <- which(
    is.finite(df$ACF) & is.finite(previous) & is.finite(following) &
      df$ACF > threshold & df$ACF > previous & df$ACF > following
  )
  
  if (length(peak_idx) == 0L) {
    return(tibble(Peak_Lag = NA_integer_, Peak_ACF = NA_real_, N_pairs = NA_integer_))
  }
  
  tibble(
    Peak_Lag = df$Lag[peak_idx],
    Peak_ACF = df$ACF[peak_idx],
    N_pairs = df$N_pairs[peak_idx]
  )
}

acf_peak_table <- acf_results %>%
  group_by(Colony) %>%
  group_modify(~ get_acf_peaks(.x)) %>%
  ungroup()

# 3. Save one summary row per colony
acf_peak_summary <- acf_peak_table %>%
  group_by(Colony) %>%
  summarise(
    Peak_Lags = if (all(is.na(Peak_Lag))) NA_character_ else
      paste(Peak_Lag, collapse = ", "),
    Peak_ACF = if (all(is.na(Peak_ACF))) NA_character_ else
      paste(round(Peak_ACF, 3), collapse = ", "),
    .groups = "drop"
  )

write_csv(acf_peak_summary, "acf_peak_summary_calendar_days.csv")

# 4. Fit the curve for Figure 3 using finite ACF estimates
fit_damped_sine <- function(df, colony) {
  fit_data <- filter(df, is.finite(ACF))
  df$Fit <- NA_real_
  
  if (nrow(fit_data) <= 4L) return(df)
  
  fit <- tryCatch(
    nlsLM(
      ACF ~ a * sin(b * Lag + d) * exp(-c * Lag),
      data = fit_data,
      start = list(a = 1, b = 2 * pi / 28, c = 0.01, d = 0),
      lower = c(a = -Inf, b = -Inf, c = 0, d = -Inf),
      control = nls.lm.control(maxiter = 500)
    ),
    error = function(e) {
      warning(
        paste0(colony, " — damped sine fit failed: ", conditionMessage(e)),
        call. = FALSE
      )
      NULL
    }
  )
  
  if (is.null(fit)) return(df)
  
  if (!isTRUE(fit$convInfo$isConv)) {
    warning(
      paste0(colony, " — damped sine fit did not converge: ",
             fit$convInfo$stopMessage),
      call. = FALSE
    )
    return(df)
  }
  
  df$Fit <- predict(fit, newdata = df)
  df
}

fitted_results <- acf_results %>%
  group_by(Colony) %>%
  group_modify(~ fit_damped_sine(.x, colony = .y$Colony[[1L]])) %>%
  ungroup()
#Warning: I6 — damped sine fit failed: singular gradient matrix at initial parameter estimates 

# Plot 
ACF <- ggplot(fitted_results, aes(x = Lag)) +
  geom_point(aes(y = ACF), na.rm = TRUE) +
  geom_line(aes(y = Fit), color = "blue", na.rm = TRUE) +
  facet_wrap(~ Colony, scales = "fixed") +
  labs(x = "Lag (days)", y = "ACF") +
  theme_classic() +
  theme(
    text = element_text(size = 12, family = "Arial"),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.title.x = element_text(margin = margin(t = 10))
  )


#### <1.4 RO vs Temp>####
# Monthly sum reproductive output (RO)/colony and MEAN temperature (Temp) per tank
ROvsTemp_monthly <- Rank_RT.UPDATE %>%
  group_by(M, Tank, Source, colony_id) %>%
  summarise(
    Monthly_Sum_RO = sum(RO, na.rm = TRUE),
    MM_Temp        = mean(Temp, na.rm = TRUE), # Skips daily NAs to calculate monthly mean
    .groups = "drop"
  )


#### 1.4.1 Analysis####
# Fit GAMM with smooth temperature curves by Source and colony random effect
ROvsTemp_gamm <- gam(
  Monthly_Sum_RO ~ Source + s(MM_Temp, by = Source, k = 6) + 
    s(Tank, bs = "re") + s(colony_id, bs = "re"),
  data = ROvsTemp_monthly,
  family = nb()
)

#Check assumption
#gam.check checks whether the model fitted successfully and whether its prediction errors still show a pattern
gam.check(ROvsTemp_gamm)

summary(ROvsTemp_gamm)
#                         edf Ref.df Chi.sq  p-value  
#s(MM_Temp):SourceIL 2.409979  2.755 15.666 0.000691 ***
#s(MM_Temp):SourceOL 1.823848  2.094  4.350 0.134185    
#s(Tank)             0.921743  2.000  1.508 0.193704    
#s(colony_id)        0.002633 16.000  0.002 0.782844 

#calculating random effect contribution (%) to the total variance 
temp_vc <- mgcv::gam.vcomp(ROvsTemp_gamm)
temp_theta <- ROvsTemp_gamm$family$getTheta(TRUE)

# Expected monthly planula counts with both random intercepts set to zero
temp_mu <- exp(predict(
  ROvsTemp_gamm,
  type = "link",
  exclude = c("s(Tank)", "s(colony_id)")
))

# Random-intercept variances on the log scale
temp_var_tank_log <- temp_vc["s(Tank)", "std.dev"]^2
temp_var_colony_log <- temp_vc["s(colony_id)", "std.dev"]^2
temp_var_log <- temp_var_tank_log + temp_var_colony_log

# Variance components on the monthly planula-count scale
temp_mean_mu <- mean(temp_mu)
temp_mean_mu_squared <- mean(temp_mu^2)
temp_mean_squared_expected_count <- temp_mean_mu_squared * exp(temp_var_log)

temp_var_source_mm_temp <- mean((temp_mu - temp_mean_mu)^2) * exp(temp_var_log)
temp_var_tank <- temp_mean_squared_expected_count * expm1(temp_var_tank_log)
temp_var_colony <- temp_mean_squared_expected_count * expm1(temp_var_colony_log)
temp_var_joint <- temp_mean_squared_expected_count *
  expm1(temp_var_tank_log) * expm1(temp_var_colony_log)

temp_var_remaining <- temp_mean_mu * exp(temp_var_log / 2) +
  temp_mean_mu_squared * exp(2 * temp_var_log) / temp_theta

temp_var_combined <- temp_var_tank + temp_var_colony + temp_var_joint
temp_var_total <- temp_var_source_mm_temp + temp_var_combined + temp_var_remaining

temp_random_effect_percent <- 100 * c(
  Tank = temp_var_tank,
  Colony_ID = temp_var_colony,
  Combined = temp_var_combined
) / temp_var_total

temp_random_effect_percent
#       Tank   Colony_ID    Combined 
#2.324974359 0.002735406 2.327910500 



#### 1.4.2 Plot####
## 1. GENERATE PREDICTIONS FROM THE FITTED GAMM
# Create a smooth temperature grid (100 points) for both IL and OL
temp_seq <- seq(
  min(ROvsTemp_monthly$MM_Temp, na.rm = TRUE),
  max(ROvsTemp_monthly$MM_Temp, na.rm = TRUE),
  length.out = 100
)

pred_grid <- expand.grid(
  MM_Temp = temp_seq,
  Source  = factor(c("IL", "OL")),
  # Exclude random effects by assigning dummy levels (exclude terms in predict.gam)
  Tank      = ROvsTemp_monthly$Tank[1],
  colony_id = ROvsTemp_monthly$colony_id[1]
)

# Predict on the link (log) scale excluding random effects, then transform to response scale
pred_raw <- predict(
  ROvsTemp_gamm,
  newdata = pred_grid,
  type = "link",
  se.fit = TRUE,
  exclude = c("s(Tank)", "s(colony_id)")
)

# Convert log predictions and 95% CIs to the original scale (number of planulae)
pred_grid$fit <- ROvsTemp_gamm$family$linkinv(pred_raw$fit)
pred_grid$lwr <- ROvsTemp_gamm$family$linkinv(pred_raw$fit - 1.96 * pred_raw$se.fit)
pred_grid$upr <- ROvsTemp_gamm$family$linkinv(pred_raw$fit + 1.96 * pred_raw$se.fit)

## 2. PLOT FIGURE 5a USING MODEL PREDICTIONS
fig5a <- ggplot() +
  # Raw observations
  geom_point(
    data = ROvsTemp_monthly, 
    aes(x = MM_Temp, y = Monthly_Sum_RO, color = Source),
    size = 3.5, alpha = 0.7
  ) + 
  # 95% Confidence Interval Ribbons from GAMM model
  geom_ribbon(
    data = pred_grid, 
    aes(x = MM_Temp, ymin = lwr, ymax = upr, fill = Source),
    alpha = 0.2
  ) +
  # Fitted GAMM Curves
  geom_line(
    data = pred_grid, 
    aes(x = MM_Temp, y = fit, color = Source),
    linewidth = 1.2
  ) +
  facet_wrap(~Source) + 
  scale_color_manual(values = c("IL" = "#0072B2", "OL" = "#D55E00")) +
  scale_fill_manual(values = c("IL" = "#0072B2", "OL" = "#D55E00")) +
  theme_classic() +
  theme(
    text = element_text(size = 12, family = "Arial"),
    legend.position = "top",
    axis.text = element_text(color = "black"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(x = "Mean monthly tank temperature (°C)",
       y = "Number of planulae (ind.)")
print(fig5a)


####<2. RO>####
#Monthly RO per colony
RO <- read_csv("C:/Users/lamkw/Downloads/3. R test/Nano Project (Louis Laptop)/2. RO (Update).csv")

RO$Lunar_Month_Year <- factor(RO$Lunar_Month_Year, levels=c("Oct_2023", "Nov_2023", "Dec_2023", "Jan_2024", "Mar_2024"))
RO$Measured_month <-as.factor(RO$Measured_month)
RO$Source <- as.factor(RO$Source)
RO$Tank_ID <- as.factor(RO$Tank_ID)
RO$ID <-as.factor(RO$ID)
RO$RO<-as.integer(RO$RO)
head(RO)


####*2.1 Plot####
system_boxplot <- 
  ggplot(data=RO, aes(x=Measured_month, y=RO, fill=Source)) + 
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.7), 
             size=1.5) +
  scale_fill_manual(values = c("#0072B2","#D55E00"))+
  labs(y = "Number of planulae (ind.)", x="Reproductive cycle", fill = "Coral source")+
  theme_classic()+
  theme(text=element_text(size=12,  family="Arial"))+
  theme(axis.title.y = element_text(margin = margin(r=10)),
        axis.title.x = element_text(margin = margin(t=10)))
system_boxplot


####*2.2 Analysis####
RO$Lunar_Month_Year <- as.factor(RO$Lunar_Month_Year)
head(RO)

#take a look at reproductive output
plot(RO$RO)
hist(RO$RO)

#m1 (Poisson mixed-effects model)
m1 <- glmmTMB(RO ~ Source*Measured_month+ 
                (1|Tank_ID) + 
                ar1(Measured_month + 0|ID),
              data = RO, 
              family = poisson)

#check assumptions
plot(fitted(m1),residuals(m1))
hist(residuals(m1))
qqnorm(residuals(m1))
simulationOutput.m1 <- simulateResiduals(fittedModel = m1, plot = T)
testDispersion (simulationOutput.m1)

summary(m1)

#Calculate random effect (%) to total variance
# Random-effect variances on the log scale
ro_vc <- VarCorr(m1)$cond
ro_var_tank_log <- ro_vc[["Tank_ID"]][1, 1]

# The AR(1) model uses the same marginal variance at each month
ro_var_colony_log <- ro_vc[["ID"]][1, 1]
ro_var_log <- ro_var_tank_log + ro_var_colony_log

# Expected planula counts with both random effects set to zero
ro_mu <- predict(m1, type = "response", re.form = NA)

# Variance components on the planula-count scale
ro_mean_mu <- mean(ro_mu)
ro_mean_mu_squared <- mean(ro_mu^2)
ro_mean_squared_expected_count <- ro_mean_mu_squared * exp(ro_var_log)

ro_var_source_month <- mean((ro_mu - ro_mean_mu)^2) * exp(ro_var_log)
ro_var_tank <- ro_mean_squared_expected_count * expm1(ro_var_tank_log)
ro_var_colony <- ro_mean_squared_expected_count * expm1(ro_var_colony_log)
ro_var_joint <- ro_mean_squared_expected_count *
  expm1(ro_var_tank_log) * expm1(ro_var_colony_log)

# For a Poisson model, conditional variance equals the expected count
ro_var_poisson <- ro_mean_mu * exp(ro_var_log / 2)

ro_var_combined <- ro_var_tank + ro_var_colony + ro_var_joint
ro_var_total <- ro_var_source_month + ro_var_combined + ro_var_poisson

ro_percent_of_total <- 100 * c(
  Tank = ro_var_tank,
  Colony_AR1 = ro_var_colony,
  Combined = ro_var_combined
) / ro_var_total

ro_percent_of_total
#      Tank Colony_AR1   Combined 
#3.868981  48.974542  96.934935 

ro_percent_of_random_effect_variance <- 100 * c(
  Tank = ro_var_tank_log,
  Colony_AR1 = ro_var_colony_log
) / ro_var_log

ro_percent_of_random_effect_variance
#Tank Colony_AR1 
#20.32061   79.67939 

#Note:
# Percentage | Scale                | Calculation |
# 78.9%**    | Log scale            | The fitted colony-level AR(1) variance divided by the sum of the fitted tank and AR(1) variances, \(2.4659/(0.6589 + 2.4659)\). |
# 48.97%**   | Planula-count scale  | The colony-level AR(1) contribution alone divided by total model-estimated variance. The denominator included variation across source and month, the combined contribution of both random effects, and Poisson observation variance. |

Anova(m1, type = "III") 
#                        Chisq Df Pr(>Chisq)   
#Source                 5.6748  1    0.01721 *  
#Measured_month        34.7404  4  5.252e-07 ***
#Source:Measured_month  8.5217  4    0.07423 .  

#Posthoc
#[1] Between populations within each cycle
RO_posthoc1 <- emmeans(m1, pairwise~Source|Measured_month)
#Measured_month = 1st:
# contrast estimate    SE  df z.ratio p.value
# IL - OL     1.787 0.750 Inf   2.382  0.0172 *

#Measured_month = 2nd:
# contrast estimate    SE  df z.ratio p.value
# IL - OL    -0.376 0.815 Inf  -0.461  0.6447

#Measured_month = 3rd:
# contrast estimate    SE  df z.ratio p.value
# IL - OL    -0.624 0.789 Inf  -0.791  0.4291

#Measured_month = 4th:
# contrast estimate    SE  df z.ratio p.value
# IL - OL     0.735 0.777 Inf   0.946  0.3441

#Measured_month = 6th:
# contrast estimate    SE  df z.ratio p.value
# IL - OL    -0.580 0.754 Inf  -0.770  0.4415

#[2] Within each population across cycles
RO_posthoc2 <- emmeans(m1, pairwise~Measured_month|Source)
#Source = IL:
# contrast  estimate    SE  df z.ratio p.value
# 1st - 2nd    4.091 0.730 Inf   5.605 <0.0001 ***
# 1st - 3rd    3.232 0.760 Inf   4.252  0.0002 ***
# 1st - 4th    2.673 0.762 Inf   3.508  0.0041 **
# 1st - 6th    2.026 0.752 Inf   2.695  0.0546
# 2nd - 3rd   -0.859 0.745 Inf  -1.153  0.7783
# 2nd - 4th   -1.418 0.792 Inf  -1.792  0.3783
# 2nd - 6th   -2.065 0.792 Inf  -2.608  0.0688
# 3rd - 4th   -0.559 0.721 Inf  -0.776  0.9375
# 3rd - 6th   -1.205 0.763 Inf  -1.580  0.5103
# 4th - 6th   -0.646 0.704 Inf  -0.918  0.8901

#Source = OL:
# contrast  estimate    SE  df z.ratio p.value
# 1st - 2nd    1.928 0.720 Inf   2.678  0.0573
# 1st - 3rd    0.821 0.763 Inf   1.076  0.8190
# 1st - 4th    1.621 0.764 Inf   2.122  0.2105
# 1st - 6th   -0.341 0.751 Inf  -0.453  0.9913
# 2nd - 3rd   -1.107 0.736 Inf  -1.504  0.5598
# 2nd - 4th   -0.307 0.783 Inf  -0.392  0.9950
# 2nd - 6th   -2.269 0.780 Inf  -2.909  0.0298 *
# 3rd - 4th    0.800 0.723 Inf   1.106  0.8037
# 3rd - 6th   -1.162 0.763 Inf  -1.522  0.5480
# 4th - 6th   -1.961 0.703 Inf  -2.790  0.0420 *


####<3.1 TLE>####
Size  <- read_csv("C:/Users/lamkw/Downloads/3. R test/Nano Project (Louis Laptop)/3. Size.csv")

Size$Lunar <- as.Date(Size$Lunar, format ='%m/%d/%Y')
Size$Month <- as.factor(Size$Month)
Size$Site <- as.factor(Size$Site)
Size$ID <- as.factor(Size$ID)
Size$Tank <- as.factor(Size$Tank)
Size$RO <-as.integer(Size$RO)
head(Size)

Summary.size <-
  Size %>%
  group_by(Lunar, Month, Site)%>%
  summarise(mean=mean(TLE), sd=sd(TLE), n=n(), se =sd/sqrt(n) )
Summary.size


####*3.1.1 Plot####
Size_lineplot <-
  ggplot(Summary.size, aes(x=Lunar, y=mean, color=Site)) + 
  geom_line(size=1)+
  geom_point(size=2)+
  geom_errorbar(aes(ymin=mean-se, ymax=mean+se), width=0.5, size=0.7)+
  scale_x_date(limits = c(as.Date("2023-09-01"), as.Date("2024-02-15"))) + 
  ylim(0,300)+
  scale_color_manual(values = c("#0072B2","#D55E00"))+
  labs(x = "Lunar month", y="Total linear extension (TLE, mm)", color = "Coral source")+
  theme_classic()+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right")+
  theme(axis.title.y = element_text(margin = margin(r=10)),
        axis.title.x = element_text(margin = margin(t=10)))
Size_lineplot


####*3.1.2 Analysis####
#Linear mixed effect  model
Adult.TLE.lmer <- lmer(TLE~Site*Month + (1|Tank) + (1|ID), data=Size)

#Check assumptions
plot(fitted(Adult.fvfm.lmer),residuals(Adult.fvfm.lmer))
hist(residuals(Adult.fvfm.lmer))
qqnorm(residuals(Adult.fvfm.lmer))
testDispersion(Adult.TLE.lmer)
simulationOutput.Frag.TLE <- simulateResiduals(fittedModel = Adult.TLE.lmer, plot = T)

#Posthoc
Adult.TLE.lmer.contrast1 <- emmeans(Adult.TLE.lmer, pairwise~Site|Month)


####<3.2 RO vs TLE>####
####* 3.2.1 Analysis####
ROvsGrowth_gamm <- gam(
  RO ~ Site + s(TLE, by = Site, k = 6) + 
    s(Tank, bs = "re") + s(ID, bs = "re"),
  data = Size,
  family = nb())
head(Size)

#Check assumption
gam.check(ROvsGrowth_gamm)

summary(ROvsGrowth_gamm)
#                    edf Ref.df Chi.sq p-value
#s(TLE):SiteIL 1.000e+00      1  2.572   0.109
#s(TLE):SiteOL 1.000e+00      1  0.242   0.623
#s(Tank)       4.399e-05      2  0.000   0.579
#s(ID)         3.208e-04     16  0.000   0.859

# Calculate random effect (%) to the total variance 
vc <- mgcv::gam.vcomp(ROvsGrowth_gamm)
theta <- ROvsGrowth_gamm$family$getTheta(TRUE)

# Random-intercept variances on the log scale
vc <- mgcv::gam.vcomp(ROvsGrowth_gamm)
theta <- ROvsGrowth_gamm$family$getTheta(TRUE)

# Random-intercept variances on the log scale
var_tank_log <- vc["s(Tank)", "std.dev"]^2
var_colony_log <- vc["s(ID)", "std.dev"]^2
var_log <- var_tank_log + var_colony_log

mu <- exp(predict(
  ROvsGrowth_gamm,
  type = "link",
  exclude = c("s(Tank)", "s(ID)")
))
c(
  mean_mu = mean(mu),
  mean_mu_squared = mean(mu^2))

# Variance components on the planula-count scale
mean_mu <- mean(mu)
mean_mu_squared <- mean(mu^2)
mean_squared_expected_count <- mean_mu_squared * exp(var_log)

var_site_tle <- mean((mu - mean_mu)^2) * exp(var_log)
var_tank <- mean_squared_expected_count * expm1(var_tank_log)
var_colony <- mean_squared_expected_count * expm1(var_colony_log)
var_joint <- mean_squared_expected_count *
  expm1(var_tank_log) * expm1(var_colony_log)

var_remaining <- mean_mu * exp(var_log / 2) +
  mean_mu_squared * exp(2 * var_log) / theta

var_combined <- var_tank + var_colony + var_joint
var_total <- var_site_tle + var_combined + var_remaining

100 * c(
  Tank = var_tank,
  Colony_ID = var_colony,
  Combined = var_combined
) / var_total

#        Tank    Colony_ID     Combined 
#0.0001633058 0.0008986579 0.0010619675 

####* 3.2.2 Plot####
## 1. GENERATE PREDICTIONS FROM THE SIZE/TLE GAMM MODEL ##
# Create a smooth sequence of TLE values (100 points) across the observed range
tle_seq <- seq(
  min(Size$TLE, na.rm = TRUE),
  max(Size$TLE, na.rm = TRUE),
  length.out = 100
)

# Build a prediction grid for both IL and OL sites
pred_grid_size <- expand.grid(
  TLE   = tle_seq,
  Site  = factor(c("IL", "OL")),
  # Supply dummy levels for random effects (will be excluded during prediction)
  Tank = Size$Tank[1],
  ID   = Size$ID[1]
)

# Predict on the log-link scale excluding random intercepts for Tank and ID
pred_raw_size <- predict(
  ROvsGrowth_gamm,
  newdata = pred_grid_size,
  type = "link",
  se.fit = TRUE,
  exclude = c("s(Tank)", "s(ID)")
)

# Back-transform log-scale predictions and 95% CIs to the count scale (RO)
pred_grid_size$fit <- ROvsGrowth_gamm$family$linkinv(pred_raw_size$fit)
pred_grid_size$lwr <- ROvsGrowth_gamm$family$linkinv(pred_raw_size$fit - 1.96 * pred_raw_size$se.fit)
pred_grid_size$upr <- ROvsGrowth_gamm$family$linkinv(pred_raw_size$fit + 1.96 * pred_raw_size$se.fit)

## 2. PLOT FIGURE 5b USING MODEL PREDICTIONS
fig5b <- ggplot() +
  # Raw observations
  geom_point(
    data = Size, 
    aes(x = TLE, y = RO, color = Site),
    size = 3, alpha = 0.7
  ) +
  # 95% Confidence Interval Ribbons from GAMM model
  geom_ribbon(
    data = pred_grid_size, 
    aes(x = TLE, ymin = lwr, ymax = upr, fill = Site),
    alpha = 0.15
  ) +
  # Fitted GAMM Population-Level Curves
  geom_line(
    data = pred_grid_size, 
    aes(x = TLE, y = fit, color = Site),
    linewidth = 1.2
  ) +
  facet_wrap(~Site) +
  scale_color_manual(values = c("IL" = "#0072B2", "OL" = "#D55E00")) +
  scale_fill_manual(values = c("IL" = "#0072B2", "OL" = "#D55E00")) +
  theme_classic() +
  theme(
    text = element_text(size = 12, family = "Arial"),
    legend.position = "top",
    axis.text = element_text(color = "black"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(
    x = "Total linear extension (TLE, mm)",
    y = "Number of planulae (ind.)"
  )
print(fig5b)


####<4. FvFm>####
#adult
FVFM <- read_csv("C:/Users/lamkw/Downloads/3. R test/Nano Project (Louis Laptop)/4. FVFM.csv")

FVFM$Lunar <- as.Date(FVFM$Lunar, format ='%Y/%m/%d')
FVFM$Month <- as.factor(FVFM$Month)
FVFM$Site <- as.factor(FVFM$Site)
FVFM$ID <- as.factor(FVFM$ID)
FVFM$Tank <- as.factor(FVFM$Tank)
FVFM$Stage <- as.factor(FVFM$Stage)
head(FVFM)


####*4.1 Plot####
#Calculating Average, SD, SE
Summary <-
  FVFM %>%
  group_by(Lunar, Site)%>%
  summarise(mean=mean(fvfm), sd=sd(fvfm), n=n(), se =sd/sqrt(n) )
Summary
head(Summary)

#Plot
fvfm_lineplot <-
  ggplot(Summary, aes(x=Lunar, y=mean, color=Site)) + 
  geom_line(size=0.8)+
  geom_point(size=2.2)+
  geom_errorbar(aes(ymin=mean-se, ymax=mean+se), width=.2)+
  scale_color_manual(values = c("#0072B2","#D55E00"))+
  scale_x_date(limits = c(as.Date("2023-09-01"), as.Date("2024-02-15"))) + 
  ylim(0.5,1)+
  labs(y = "Fv/Fm", x="Lunar month", color = "Coral source")+
  theme_classic()+
  theme(text=element_text(size=12,  family="Arial"))+
  theme(axis.title.y = element_text(margin = margin(r=10)),
        axis.title.x = element_text(margin = margin(t=10)))
fvfm_lineplot


####*4.2 Analysis####
#Linear mixed effect model
Adult.fvfm.lmer <- lmer(fvfm~Site*Month + (1|Tank) + (1|ID), data=FVFM)

#Check assumptions
plot(fitted(Adult.fvfm.lmer),residuals(Adult.fvfm.lmer))
hist(residuals(Adult.fvfm.lmer))
qqnorm(residuals(Adult.fvfm.lmer))
testDispersion(Adult.fvfm.lmer)
simulationOutput.Adult.fvfm <- simulateResiduals(fittedModel = Adult.fvfm.lmer, plot = T)

#Posthoc
Contrast.fvfm <- emmeans(Adult.fvfm.lmer, pairwise~Site|Month)




####<5. Temp>####
Temp <- read_csv("0. Louis_Laptop/(2) R/1. R test/1. Nano Project/5. Temp.csv")
Temp$Date <- as.Date(Temp$Date, format='%Y/%m/%d')
Temp$Tank <- as.factor(Temp$Tank)
head(Temp)

ggplot(Temp, aes(x=Date, y=Daily_mean))+
  geom_line()+
  theme_bw()+
  facet_grid(Tank~.)+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right", axis.title.x = element_blank())+
  labs(y="Temperature (?XC)", x="")

####<6. Water chem>####
Water_chem <- read_csv("0. Louis_Laptop/(2) R/1. R test/1. Nano Project/6. Water chem.csv")
Water_chem$Date <- as.factor(Water_chem$Date)
Water_chem$Tank <- as.factor(Water_chem$Tank)
head(Water_chem)

#alk
ggplot(Water_chem, aes(x=Date, y=alk, group=Tank))+
  geom_line()+
  theme_bw()+
  facet_grid(Tank~.)+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right", axis.title.x = element_blank())+
  labs(y="", x="")+
  ylim(0,7)

#pH
ggplot(Water_chem, aes(x=Date, y=pH, group=Tank))+
  geom_line()+
  theme_bw()+
  facet_grid(Tank~.)+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right", axis.title.x = element_blank())+
  labs(y="", x="")+
  ylim(0,9)

#Ca
ggplot(Water_chem, aes(x=Date, y=Ca, group=Tank))+
  geom_line()+
  theme_bw()+
  facet_grid(Tank~.)+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right", axis.title.x = element_blank())+
  labs(y="", x="")+
  ylim(100,500)

#Mg
ggplot(Water_chem, aes(x=Date, y=Mg, group=Tank))+
  geom_line()+
  theme_bw()+
  facet_grid(Tank~.)+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right", axis.title.x = element_blank())+
  labs(y="", x="")+
  ylim(1000,1500)

#PHOS
ggplot(Water_chem, aes(x=Date, y=PHOS, group=Tank))+
  geom_line()+
  theme_bw()+
  facet_grid(Tank~.)+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right", axis.title.x = element_blank())+
  labs(y="", x="")+
  ylim(0,3)

#Amonia
ggplot(Water_chem, aes(x=Date, y=AMMO, group=Tank))+
  geom_line()+
  theme_bw()+
  facet_grid(Tank~.)+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right", axis.title.x = element_blank())+
  labs(y="", x="")+
  ylim(0,3)

#Nitrite
ggplot(Water_chem, aes(x=Date, y=NITRITE, group=Tank))+
  geom_line()+
  theme_bw()+
  facet_grid(Tank~.)+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right", axis.title.x = element_blank())+
  labs(y="", x="")+
  ylim(0,3)

#Nitrate
ggplot(Water_chem, aes(x=Date, y=NITRATE, group=Tank))+
  geom_line()+
  theme_bw()+
  facet_grid(Tank~.)+
  theme(text=element_text(size=12,  family="Arial"), legend.position ="right", axis.title.x = element_blank())+
  labs(y="", x="")+
  ylim(0,3)

####________####
####Save as HD####
setwd("C:\\Users\\lamkw\\Downloads\\3. R test\\Nano Project (Louis Laptop)\\Manuscript Figures")
png("Fig. 3.png", units="mm", width=250, height=150, res=1200)
ACF
dev.off()

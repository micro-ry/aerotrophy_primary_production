library(here)
library(tidyverse)
library(mgcv) #GAMs
library(svglite)
library(gratia) #GAM diagnostic plots
library(scales)

#Import the dataset
dat_all <- read.csv(here("data", "input.csv")) %>%
filter(Site != "NA") %>%
  mutate(
    H2.rate.20 = as.double(H2.rate.20),
    Region = as.factor(Region),
    Place = as.factor(Place),
    Site = as.factor(Site)
  )

#Generate smooth sequence of moisture values
moisture_seq <- seq(
  min(dat_all$Moisture, na.rm = TRUE),
  max(dat_all$Moisture, na.rm = TRUE),
  length.out = 200
)

#####################################################################################################################

#Hypothesis 1: Soil moisture significantly influences aerotrophy rates. 
    #Null: Site is a stronger influence.

#H2 oxidation rate at 4°C ~ soil moisture. 

#GAM with a Tweedie distribution to natively model continuous, positive data that contains exact zeroes (which I'm taking as true zeroes). 
#Basis dimension restricted to k=4 for biologically plausible monotonic or single-optimum response, with potential for different slopes either side of the optimum (k=3 would force a symmetrical parabola).
#Place as a random effect. 
h2_4_gam <- gam(
  H2.rate.4 ~ s(Moisture, k=4) + s(Place, bs = "re"),
  family = tw(link = "log"),
  data = dat_all,
  method = "REML"
)

#Model summary and save.
summary_h2_4 <- summary(h2_4_gam)
summary_h2_4
capture.output(
  print(summary_h2_4),
  cat(gam.check(h2_4_gam)),
  file = here("output/7_Moisture_model", "H2_4_GAM_summ.txt")
)

#Diagnostic plots
h2_4_gam_diag <- appraise(h2_4_gam)
h2_4_gam_diag

ggsave(filename = here("output/7_Moisture_model", "H2_4_GAM_diag.png"),
       plot = h2_4_gam_diag,
       width = 16,
       height = 14,
       units = "cm")


#Generate a plot of rate vs soil moisture with a line and 95% CI for the GAMM
#Construct a prediction dataframe using reference factor levels for random effects
pred_df_h2_4 <- data.frame(
  Moisture = moisture_seq,
  Place = dat_all$Place[1]
)

#Predict on the link (log) scale while excluding spatial random effects
preds_h2_4 <- predict(
  h2_4_gam, 
  newdata = pred_df_h2_4, 
  type = "link", 
  se.fit = TRUE, 
  exclude = "s(Place)"
)

#Back-transform predictions and 95% CIs to raw rate units
pred_df_h2_4 <- pred_df_h2_4 %>%
  mutate(
    fit_link = preds_h2_4$fit,
    se_link  = preds_h2_4$se.fit,
    fit_raw   = exp(fit_link),
    lower_raw = exp(fit_link - 1.96 * se_link),
    upper_raw = exp(fit_link + 1.96 * se_link)
  )

#Plot
moisture_h2_4_plot <- ggplot(pred_df_h2_4, aes(x = Moisture, y = fit_raw)) +
  geom_ribbon(aes(ymin = lower_raw, ymax = upper_raw), fill = "#f5cba3", alpha = 0.25) +
  geom_line(color = "#E88121", linewidth = 0.7) +
  geom_point(data = dat_all, aes(x = Moisture, y = H2.rate.4), alpha = 0.4, size = 0.8) +
  scale_y_log10(
    labels = scales::math_format(10^.x, format = log10)
    ) +
  scale_x_continuous(
    breaks = seq(0, 14, by = 2)
  ) +
  labs(
    x = "Gravitational Soil Moisture (%)",
    y = expression(H[2] ~ " consumption (nmol g"[dw]^{-1}*" h"^{-1}*")")
    ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 10)
  )

moisture_h2_4_plot

ggsave(filename = here("output/7_Moisture_model", "H2_4_moisture_GAM_plot.png"),
       plot = moisture_h2_4_plot,
       width = 8.5,
       height = 7,
       units = "cm")


####################################################################################################################

#H2 oxidation rate at -20°C ~ soil moisture. 

#GAMM with a Tweedie distribution to natively model continuous, positive data that contains exact zeroes (which I'm taking as true zeroes). 
h2_20_gam <- gam(
  H2.rate.20 ~ s(Moisture, k = 4) + s(Place, bs = "re"),
  family = tw(link = "log"),
  data = dat_all,
  method = "REML"
)

#Model summary and save.
summary_h2_20 <- summary(h2_20_gam)
summary_h2_20
capture.output(
  print(summary_h2_20),
  file = here("output/7_Moisture_model", "H2_20_GAM_summ.txt")
)

#Diagnostic plots
h2_20_gam_diag <- appraise(h2_20_gam)
h2_20_gam_diag

ggsave(filename = here("output/7_Moisture_model", "H2_20_GAM_diag.png"),
       plot = h2_20_gam_diag,
       width = 16,
       height = 14,
       units = "cm")


#Generate a plot of rate vs soil moisture with a line and 95% CI for the GAMM

#Construct a prediction dataframe using reference factor levels for random effects
pred_df_h2_20 <- data.frame(
  Moisture = moisture_seq,
  Place = dat_all$Place[1],
  Site = dat_all$Site[1]
)

# Predict on the link (log) scale while excluding spatial random effects
preds_h2_20 <- predict(
  h2_20_gam,
  newdata = pred_df_h2_20,
  type = "link",
  se.fit = TRUE,
  exclude = "s(Place)")

# Construct prediction dataframe and back-transform to raw rate units
preds_h2_20 <- data.frame(
  Moisture = pred_df_h2_20$Moisture,
  fit_link = as.numeric(preds_h2_20$fit),
  se_link = as.numeric(preds_h2_20$se.fit)
) %>%
  mutate(
    fit_raw = exp(fit_link),
    lower_raw = exp(fit_link - 1.96 * se_link),
    upper_raw = exp(fit_link + 1.96 * se_link)
  )

#Plot population-level GAMM
moisture_h2_20_plot <- ggplot(preds_h2_20, aes(x = Moisture, y = fit_raw)) +
  geom_ribbon(aes(ymin = lower_raw, ymax = upper_raw), fill = "#F9E0C8", alpha = 0.25) +
  geom_line(color = "#F1B67E", linewidth = 1.2) +
  geom_point(data = dat_all, aes(x = Moisture, y = H2.rate.20), alpha = 0.4, size = 1.8) +
  scale_y_log10(
    labels = scales::math_format(10^.x, format = log10)
  ) +
  scale_x_continuous(
    breaks = seq(0, 14, by = 2)
  ) +
  labs(
    x = "Gravitational Soil Moisture (%)",
    y = expression(H[2] ~ " Rate (nmol/h/g dry soil)"),
    #title = expression(H[2] ~ "Oxidation Rate at -20°C vs. Soil Moisture"),
    #subtitle = "Population-level GAMM smooth with 95% CI (excluding site/place random effects)"
  ) +
  theme_classic()

moisture_h2_20_plot

ggsave(filename = here("output/7_Moisture_model", "H2_20_moisture_GAM_plot.png"),
       plot = moisture_h2_20_plot,
       width = 14,
       height = 12,
       units = "cm")


#####################################################################################################################

#CO oxidation rate at 4°C ~ soil moisture. 
CO_4_gam <- gam(
  CO.rate.4 ~ s(Moisture, k=4) + s(Place, bs = "re"),
  family = tw(link = "log"),
  data = dat_all,
  method = "REML"
)

#Model summary and save.
summary_CO_4 <- summary(CO_4_gam)
summary_CO_4
capture.output(
  print(summary_CO_4),
  cat(gam.check(CO_4_gam)),
  file = here("output/7_Moisture_model", "CO_4_GAM_summ.txt")
)

#Diagnostic plots
CO_4_gam_diag <- appraise(CO_4_gam)
CO_4_gam_diag

ggsave(filename = here("output/7_Moisture_model", "CO_4_GAM_diag.png"),
       plot = h2_4_gam_diag,
       width = 16,
       height = 14,
       units = "cm")


#Generate a plot of rate vs soil moisture with a line and 95% CI for the GAMM
#Construct a prediction dataframe using reference factor levels for random effects
pred_df_CO_4 <- data.frame(
  Moisture = moisture_seq,
  Place = dat_all$Place[1]
)

#Predict on the link (log) scale while excluding spatial random effects
preds_CO_4 <- predict(
  CO_4_gam, 
  newdata = pred_df_CO_4, 
  type = "link", 
  se.fit = TRUE, 
  exclude = "s(Place)"
)

#Back-transform predictions and 95% CIs to raw rate units
pred_df_CO_4 <- pred_df_CO_4 %>%
  mutate(
    fit_link = preds_CO_4$fit,
    se_link  = preds_CO_4$se.fit,
    fit_raw   = exp(fit_link),
    lower_raw = exp(fit_link - 1.96 * se_link),
    upper_raw = exp(fit_link + 1.96 * se_link)
  )

#Plot
moisture_CO_4_plot <- ggplot(pred_df_CO_4, aes(x = Moisture, y = fit_raw)) +
  geom_ribbon(aes(ymin = lower_raw, ymax = upper_raw), fill = "#DEB7B7", alpha = 0.25) +
  geom_line(color = "#B35656", linewidth = 0.7) +
  geom_point(data = dat_all, aes(x = Moisture, y = CO.rate.4), alpha = 0.4, size = 0.8) +
  scale_y_log10(
    labels = scales::math_format(10^.x, format = log10)
  ) +
  scale_x_continuous(
    breaks = seq(0, 14, by = 2)
  ) +
  labs(
    x = "Gravitational Soil Moisture (%)",
    y = expression("CO consumption (nmol g"[dw]^{-1}*" h"^{-1}*")")
    ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 10)
  )

moisture_CO_4_plot

ggsave(filename = here("output/7_Moisture_model", "CO_4_moisture_GAM_plot.png"),
       plot = moisture_CO_4_plot,
       width = 8.5,
       height = 7,
       units = "cm")

#####################################################################################################################

#CH4 oxidation rate at 4°C ~ soil moisture. 

CH4_4_gam <- gam(
  CH4.rate.4 ~ s(Moisture, k=4) + s(Place, bs = "re"),
  family = tw(link = "log"),
  data = dat_all,
  method = "REML"
)

#Model summary and save.
summary_CH4_4 <- summary(CH4_4_gam)
summary_CH4_4
capture.output(
  print(summary_CH4_4),
  cat(gam.check(CH4_4_gam)),
  file = here("output/7_Moisture_model", "CH4_4_GAM_summ.txt")
)

#Diagnostic plots
CH4_4_gam_diag <- appraise(CH4_4_gam)
CH4_4_gam_diag

ggsave(filename = here("output/7_Moisture_model", "CH4_4_GAM_diag.png"),
       plot = h2_4_gam_diag,
       width = 16,
       height = 14,
       units = "cm")


#Generate a plot of rate vs soil moisture with a line and 95% CI for the GAMM
#Construct a prediction dataframe using reference factor levels for random effects
pred_df_CH4_4 <- data.frame(
  Moisture = moisture_seq,
  Place = dat_all$Place[1]
)

#Predict on the link (log) scale while excluding spatial random effects
preds_CH4_4 <- predict(
  CH4_4_gam, 
  newdata = pred_df_CH4_4, 
  type = "link", 
  se.fit = TRUE, 
  exclude = "s(Place)"
)

#Back-transform predictions and 95% CIs to raw rate units
pred_df_CH4_4 <- pred_df_CH4_4 %>%
  mutate(
    fit_link = preds_CH4_4$fit,
    se_link  = preds_CH4_4$se.fit,
    fit_raw   = exp(fit_link),
    lower_raw = exp(fit_link - 1.96 * se_link),
    upper_raw = exp(fit_link + 1.96 * se_link)
  )

#Plot
moisture_CH4_4_plot <- ggplot(pred_df_CH4_4, aes(x = Moisture, y = fit_raw)) +
  geom_ribbon(aes(ymin = lower_raw, ymax = upper_raw), fill = "#CAB6CE", alpha = 0.25) +
  geom_line(color = "#805A87", linewidth = 1.2) +
  geom_point(data = dat_all, aes(x = Moisture, y = CH4.rate.4), alpha = 0.4, size = 1.8) +
  scale_y_log10(
    labels = scales::math_format(10^.x, format = log10)
  ) +
  scale_x_continuous(
    breaks = seq(0, 14, by = 2)
  ) +
  labs(
    x = "Gravitational Soil Moisture (%)",
    y = expression(CH[4] ~ " Rate (nmol/h/g dry soil)")
  ) +
  theme_classic()

moisture_CH4_4_plot

ggsave(filename = here("output/7_Moisture_model", "CH4_4_moisture_GAM_plot.png"),
       plot = moisture_CH4_4_plot,
       width = 14,
       height = 12,
       units = "cm")

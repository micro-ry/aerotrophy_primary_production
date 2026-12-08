library(here)
library(scales)
library(fitdistrplus)
library(mgcv)
library(gratia)
library(svglite)
library(tidyverse)


#Import the dataset
dat_all <- read.csv(here("data", "input.csv")) %>%
  filter(Site != "NA") %>%
  mutate(
    H2.rate.20 = as.double(H2.rate.20),
    Region = as.factor(Region),
    Place = factor(Place, levels = c("Schirmacher Oasis", "Orvin Mountains", "Bunger Hills", "Robinson Ridge", "Morozumi Range")),
    Site = as.factor(Site)
  )

dat_cfix <- dat_all %>%
  filter(Cfix.assay == "Y",
         Sample != "DML-25-A-z") %>%
  select(-"Cfix.assay") %>%
  mutate(Cfix.light.4 = Cfix.light.4 - Cfix.dark.4,
         Cfix.light.20 = Cfix.light.20 - Cfix.dark.20,
         Cfix.light.4 = ifelse(Cfix.light.4 < 0, 0, Cfix.light.4),
         Cfix.light.20 = ifelse(Cfix.light.20 < 0, 0, Cfix.light.20),
         (across(contains("Cfix."), ~ .x * 2))
  )

dat_cfix_log <- dat_cfix %>%
  mutate(
    log.dark = log10(Cfix.dark.4 + 6e-05),
    log.H2 = log10(Cfix.darkH2.4 + 6e-05),
    log.light = log10(Cfix.light.4 + 6e-05)
  )

#Check distribution: dark
descdist(dat_cfix$Cfix.dark.4, boot = 1000) 
hist(dat_cfix$Cfix.dark.4, breaks = 20)

#Check distribution: dark + H2
descdist(dat_cfix$Cfix.darkH2.4, boot = 1000)
hist(dat_cfix$Cfix.darkH2.4, breaks = 20)

#Check distribution: light
descdist(dat_cfix$Cfix.light.4, boot = 1000)
hist(dat_cfix$Cfix.light.4, breaks = 20)

#Check log10-transformed distribution: dark
descdist(dat_cfix_log$log.dark, boot = 1000) #beta, but since doesn't meet requirements for that (0 < x < 1), need non-parametric. 
hist(dat_cfix_log$log.dark, breaks = 10) #left-skewed data from ~-4 to 3)

#Check log10-transformed distribution: dark + H2
descdist(dat_cfix_log$log.H2, boot = 1000) #beta, but since doesn't meet requirements for that (0 < x < 1), need non-parametric. 
hist(dat_cfix_log$log.H2, breaks = 10) #left-skewed data from ~-4 to 3)

#Check log10-transformed distribution: light
descdist(dat_cfix_log$log.light, boot = 1000) #beta, but since doesn't meet requirements for that (0 < x < 1), need non-parametric. 
hist(dat_cfix_log$log.light, breaks = 10) #left-skewed data from ~-4 to 3)


#Generate smooth sequence of moisture values
moisture_seq <- seq(
  min(dat_cfix$Moisture, na.rm = TRUE),
  max(dat_cfix$Moisture, na.rm = TRUE),
  length.out = 200
)

#And smooth sequence of pH values
pH_seq <- seq(
  min(0),
  max(14),
  length.out = 200
)


#####################################################################################################################


#Hypothesis 3: Soil moisture significantly influences carbon fixation rates. 

#H2-stimulated dark carbon fixation vs moisture, ignoring Place as a random effect

#GAM with a Tweedie distribution to natively model continuous, positive data that contains exact zeroes (which I'm taking as true zeroes). 
darkH2_moisture_gam <- gam(
  Cfix.darkH2.4 ~ s(Moisture),
  family = tw(link = "log"),
  data = dat_cfix,
  method = "REML"
)

summary(darkH2_moisture_gam)
gam.check(darkH2_moisture_gam)

capture.output(
  summary(darkH2_moisture_gam),
  cat(gam.check(darkH2_moisture_gam)),
  file = here("output/9_Cfix_Moisture_models", "darkH2_moisture_GAM_sum.txt")
)

#Diagnostic plots
darkH2_moisture_gam_diag <- appraise(darkH2_moisture_gam)
darkH2_moisture_gam_diag
ggsave(filename = here("output/9_Cfix_Moisture_models", "darkH2_moisture_GAM_diag.png"),
       plot = darkH2_moisture_gam_diag,
       width = 16,
       height = 14,
       units = "cm")

#Plot GAM with 95% CI on scatterplot
#Predict on the link (log) scale to ensure non-negative confidence intervals
pred_link <- predict(darkH2_moisture_gam, 
                     newdata = data.frame(Moisture = moisture_seq), 
                     se.fit = TRUE, 
                     type = "link" #,
                     #exclude = "s(Place, bs = \"re\""
                     )

#Combine predictions and convert back to response scale (exponentiate)
gam_preds <- data.frame(
  Moisture  = moisture_seq,
  predicted = exp(pred_link$fit),
  conf.low  = exp(pred_link$fit - 1.96 * pred_link$se.fit),
  conf.high = exp(pred_link$fit + 1.96 * pred_link$se.fit)
)

#Plot
darkH2_moisture_gam_plot <- ggplot() +
  geom_ribbon(
    data = gam_preds,
    aes(x = Moisture, ymin = conf.low, ymax = conf.high),
    fill = "gray40",
    alpha = 0.2
  ) +
  geom_line(
    data = gam_preds,
    aes(x = Moisture, y = predicted),
    color = "black",
    linewidth = 1
  ) +
  geom_point(
    data = dat_cfix,
    aes(x = Moisture, y = Cfix.darkH2.4, color = Place, shape = Place),
    size = 2.5
  ) +
  scale_color_manual(values = c("#1E88E5", "#156DBA", "#A25AE4", "#D81B60", "#429F4A")) +
  scale_shape_manual(values = c(21, 22, 23, 24, 25)) +
  #scale_y_log10(labels = scales::math_format(10^.x, format = log10)) +
  labs(
    x = "Soil Moisture (%)",
    y = expression("Carbon Fixed (Light-stimulated) (pmol g"[dw]^{-1}*" day"^{-1}*")")
  ) +
  theme(
    legend.position = c(0.9, 0.9),
    legend.justification = c(1,1),
    legend.key.height = unit(0.4, "cm")
  )

darkH2_moisture_gam_plot

ggsave(
  filename = here("output/9_Cfix_Moisture_models", "darkH2_moisture_GAM_plot.png"),
  plot = darkH2_moisture_gam_plot,
  width = 14,
  height = 12,
  units = "cm"
)


####################################################################################################################


#Same simple one variable model for light carbon fixation vs moisture

#GAM with a Tweedie distribution
light_moisture_gam <- gam(
  Cfix.light.4 ~ s(Moisture, k=4),
  family = tw(link = "log"),
  data = dat_cfix,
  method = "REML"
)

#Model summary and save.
summary(light_moisture_gam)
gam.check(light_moisture_gam)

capture.output(
  summary(light_moisture_gam),
  cat(gam.check(light_moisture_gam)),
  file = here("output/9_Cfix_Moisture_models", "light_moisture_GAM_sum.txt")
)

#Diagnostic plots
light_moisture_gam_diag <- appraise(light_moisture_gam)
light_moisture_gam_diag
ggsave(filename = here("output/9_Cfix_Moisture_models", "light_moisture_GAM_diag.png"),
       plot = light_moisture_gam_diag,
       width = 16,
       height = 14,
       units = "cm")


#Generate a plot of rate vs soil moisture with a line and 95% CI for the GAMM
#Construct a prediction dataframe using reference factor levels for random effects
pred_df_light <- data.frame(
  Moisture = moisture_seq
)

#Predict on the link (log) scale while excluding spatial random effects
preds_light <- predict(
  light_moisture_gam, 
  newdata = pred_df_light, 
  type = "link", 
  se.fit = TRUE
)

#Back-transform predictions and 95% CIs to raw rate units
pred_df_light <- pred_df_light %>%
  mutate(
    fit_link = preds_light$fit,
    se_link  = preds_light$se.fit,
    fit_raw   = exp(fit_link),
    lower_raw = exp(fit_link - 1.96 * se_link),
    upper_raw = exp(fit_link + 1.96 * se_link)
  )

#Plot
light_moisture_gam_plot <- ggplot(pred_df_light, aes(x = Moisture, y = fit_raw)) +
  #annotation_logticks(sides = "l", outside = TRUE,
  #                    short = unit(0.07, "cm"), mid = unit(0.07, "cm"), long = unit(0.11, "cm")) +
  geom_ribbon(aes(ymin = lower_raw, ymax = upper_raw), 
              fill = "#A7D699", 
              alpha = 0.25) +  
  geom_line(color = "#3E752F", 
            linewidth = 1.2) +
  geom_point(data = dat_cfix, 
             aes(x = Moisture, y = Cfix.light.4, color = Place, shape = Place), 
             size = 1.8) +
  scale_color_manual(values = c("#1E88E5", "#156DBA", "#A25AE4", "#D81B60", "#429F4A")) +
  scale_shape_manual(values = c(21, 22, 23, 24, 25)) +
  #scale_y_log10(labels = label_log(10)) +
  coord_cartesian(clip = "off") +
  labs(
    x = "Gravitational Soil Moisture (%)",
    y = expression("Carbon Fixed (Light-stimulated) (pmol g"[dw]^{-1}*" day"^{-1}*")")
  ) +
  theme(
    legend.position = c(0.95, 0.95),
    legend.justification = c(1,1),
    legend.key.height = unit(0.4, "cm")
  )

light_moisture_gam_plot

ggsave(filename = here("output/9_Cfix_Moisture_models", "light_moisture_GAM_plot.png"),
       plot = light_moisture_gam_plot,
       width = 14,
       height = 10,
       units = "cm")



#####################################################################################################################


#Adding complexity to the model to try and improve prediction, maybe through multivariate interactions. 

#For light rates, adding solar irradiation 

#GAM with a Tweedie distribution
light_moisture_solar_gam <- gam(
  Cfix.light ~ s(Moisture, k=4) + s(SolarSum, k=4) + Moisture:SolarSum,
  family = tw(link = "log"),
  data = dat_cfix,
  method = "REML"
)

#Model summary and save.
summary(light_moisture_solar_gam)
gam.check(light_moisture_solar_gam)

capture.output(
  summary(light_moisture_solar_gam),
  cat(gam.check(light_moisture_solar_gam)),
  file = here("output/9_Cfix_Moisture_models", "light_moisture_solar_GAM_sum.txt")
)

#Diagnostic plots
light_moisture_solar_gam_diag <- appraise(light_moisture_solar_gam)
light_moisture_solar_gam_diag
ggsave(filename = here("output/9_Cfix_Moisture_models", "light_moisture_solar_GAM_diag.png"),
       plot = light_moisture_solar_gam_diag,
       width = 16,
       height = 14,
       units = "cm")
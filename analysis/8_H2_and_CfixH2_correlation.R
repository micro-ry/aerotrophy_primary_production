library(here)
library(fitdistrplus)
library(tidyverse)
library(sjPlot)
library(svglite)

#Import the data
dat_all <- read.csv(here("data", "input.csv")) %>%
  filter(Site != "NA") %>%
  mutate(H2.rate.20 = as.double(H2.rate.20))

sample_dat <- c("Sample", "Region", "Site", "Replicate", "Place", "Coastal")

#Isolate TGO rate headers
TGO_rates <- dat_all %>%
  select(contains(".rate.")) %>% 
  names()

#Isolate Cfix rate headers
C_rates <- dat_all %>%
  select(contains("Cfix")) %>%
  select(-"Cfix.assay") %>% 
  names() 

var <- c("Moisture", "SolarSum", "Fe", "P.Colwell", "Na.ex.mg", "Elevation", "pH", "S")

var_logs <- c("Moisture", "SolarSum", "LogFe", "LogPCol", "LogNa", "Elevation", "pH", "LogS")

#Refine dataset
dat_cfix <- dat_all %>%
  filter(Cfix.assay == "Y",
         Sample != "DML-25-A-z") %>% #outlier
  mutate(Place = factor(Place, 
                        levels = c("Schirmacher Oasis", "Orvin Mountains", "Bunger Hills", "Robinson Ridge", "Morozumi Range")),
         Region = as.factor(Region),
         Cfix.light.4 = Cfix.light.4 - Cfix.dark.4,
         Cfix.light.20 = Cfix.light.20 - Cfix.dark.20,
         Cfix.light.4 = ifelse(Cfix.light.4 < 0, 0, Cfix.light.4),
         Cfix.light.20 = ifelse(Cfix.light.20 < 0, 0, Cfix.light.20),
         (across(all_of(C_rates), ~ .x * 2))
         ) %>%
  select(all_of(c(sample_dat, TGO_rates, C_rates, var))) %>%
  mutate(LogFe = log10(Fe),
         LogPCol = log10(P.Colwell),
         LogNa = log10(Na.ex.mg),
         LogS = log10(S),
         LogH2rate = log10(H2.rate.4)
  )


#Generating LFC (log2 fold change) values for H2 and light stimulation

Rate_LFCs <- c("H2_LFC", "Light_LFC")

#Add a column for LFC. 3e-05 is 1/100 of the minimum value in the entire rate dataset. 
dat_lfc <- dat_cfix %>%
  mutate(H2_LFC = log2((Cfix.darkH2.4 + 3e-05) / (Cfix.dark.4 + 3e-05)),
         Light_LFC = log2((Cfix.light.4 + 3e-05) / (Cfix.dark.4 + 3e-05))
  ) %>%
  select(all_of(c(sample_dat, Rate_LFCs, var)), LogH2rate) 


#####################################################################################################################

#Hypothesis 2: Sites with higher H2 oxidation rates at 4°C also exhibit higher stimulation of Cfix with H2 addition 

#H2 oxidation rate against H2-stimulated Cfix LFC
LFC_H2_plot <- ggplot(dat_lfc, aes(x = LogH2rate, y = H2_LFC)) +
  geom_point(aes(color = Place, shape = Place), size = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_color_manual(values = c("#1E88E5", "#156DBA", "#A25AE4", "#D81B60", "#429F4A")) +
  scale_shape_manual(values = c(21, 22, 23, 24, 25)) +
  scale_x_continuous(labels = scales::math_format(10^.x)) +
  scale_y_continuous(breaks = seq(-10, 15, by = 5)) +
  labs(x = expression(H[2]~"Consumption (nmol g"[dw]^{-1}*" h"^{-1}*")"),
       y = expression("LFC Carbon Fixed ([Dark + "~H[2]~"] - Dark)")
  ) +
  theme(
    legend.position = c(0.35, 1),
    legend.justification = c(1,1),
    legend.key.height = unit(0.4, "cm")
  )

LFC_H2_plot

ggsave(filename = here("output/8_Hyp2_H2-Cfix", "TGO-Log10H2_vsCfix-LFCH2.png"),
       plot = LFC_H2_plot,
       width = 14,
       height = 11,
       units = "cm")

#Scatterplot of H2 oxidation rate against light-stimulated Cfix LFC
LFC_light_plot <- ggplot(dat_lfc, aes(x = LogH2rate, y = Light_LFC)) +
  geom_point(aes(color = Place, shape = Place), size = 2) +
  geom_smooth(method = "glm", se = TRUE) +
  scale_color_manual(values = c("#1E88E5", "#156DBA", "#A25AE4", "#D81B60", "#429F4A")) +
  scale_shape_manual(values = c(21, 22, 23, 24, 25)) +
  scale_x_continuous(labels = scales::math_format(10^.x)) +
  scale_y_continuous(breaks = seq(-10, 15, by = 5)) +
  labs(x = expression(H[2]~"Consumption (nmol g"[dw]^{-1}*" h"^{-1}*")"),
       y = expression("LFC Carbon Fixed (Light - Dark)")
  ) +
  theme(
    legend.position = c(0.35, 1),
    legend.justification = c(1,1),
    legend.key.height = unit(0.4, "cm")
  )

LFC_light_plot

ggsave(filename = here("output/8_Hyp2_H2-Cfix", "TGO-Log10H2_vsCfix-LFCLight.png"),
       plot = LFC_light_plot,
       width = 14,
       height = 12,
       units = "cm")


#####################################################################################################################


#Pivot longer for LFC values
dat_lfc_long <- dat_lfc %>%
  pivot_longer(cols = all_of(Rate_LFCs),
               names_to = "Header",
               values_to = "RateLFC") %>%
  rename(TreatmentLFC = "Header")

#Check data distribution
descdist(dat_lfc_long$RateLFC, 
         discrete = FALSE,
         boot = 1000
         )
#Close to lognormal and gamma, but they both require positive only and my data spans positive and negative values. 

#Quick histogram
hist(dat_lfc_long$RateLFC, breaks = 40)
#Actually looks close enough to normal, just has long/heavy tails, but that's fine. 

#So trying a simple linear model - assumed parametric data, continuous response, normally-distributed errors.
H2stim_lm <- lm(H2_LFC ~ LogH2rate,
                data = dat_lfc)
summary(H2stim_lm)
capture.output(
  summary(H2stim_lm),
  file = here("output/8_Hyp2_H2-Cfix", "H2stim_LFC_LM.txt")
)

#Diagnostic plots
par(mfrow = c(2, 2)) 
plot(H2stim_lm)

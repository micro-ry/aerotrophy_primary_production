library(here)
library(tidyverse)
library(ggpmisc)
library(ggpubr)
library(svglite)

#Import the dataset. 
dat_all <- read.csv(here("data", "input_TripsAv.csv")) %>%
  mutate(Site = as.character(Site)) %>%
  mutate(H2.rate.20 = as.double(H2.rate.20)) %>%
  select(where(~ !all(is.na(.x))))

sample_dat <- c("Sample", "Region", "Site", "Place", "Coastal")

gases <- c("H2", "CO", "CH4")

TGO_rates <- dat_all %>%
  select(contains(".rate.")) %>% 
  names()

dat_tgo <- dat_all %>%
  select(all_of(c(sample_dat, TGO_rates))) %>%
  pivot_longer(cols = all_of(TGO_rates),
               names_to = "Header",
               values_to = "Rate") %>%
  separate(
    col = Header, 
    into = c("Gas", "Rate_Word", "Temperature"), 
    sep = "\\.", 
    remove = TRUE
  ) %>%
  select(-Rate_Word)

#--------------------------------------------------------------------------------------------------------

#Get data in nice shape for plotting
dat_tgo_RateAvLog <- dat_tgo %>%
  group_by(Gas, Place, Region, Site, Temperature, Coastal) %>%
  transform(RateAvLog = log10(Rate)) %>%
  mutate(
    Place = factor(Place, levels = c("Schirmacher Oasis", "Orvin Mountains", "Bunger Hills", "Robinson Ridge", "Morozumi Range")),
    Coastal = factor(Coastal, levels = c("C", "I")),
    PlotColours = paste(Gas, Temperature, sep = "_"),
    PlotColours = factor(PlotColours, levels = c("H2_4", "CO_4", "CH4_4", "H2_20", "CO_20", "CH4_20")),
    Gas = factor(Gas, levels = c("H2", "CO", "CH4")),
    Temperature = factor(Temperature, levels = c("4", "20"), labels = c("4°C", "-20°C")))


#Plot, faceted by gas and temp, with different column for each region.
dotplot_TGO_all <- ggplot(dat_tgo_RateAvLog, aes(x = Place, fill = PlotColours)) + 
  geom_jitter(aes(y = RateAvLog),
    width = 0.3,
    shape = 21,
    size = 2.5, 
    color = "black"
  ) +
  stat_summary(aes(y = Rate),
               fun = function(x) log10(mean(x, na.rm = TRUE)),
               fun.min = function(x) log10(mean(x, na.rm = TRUE)),
               fun.max = function(x) log10(mean(x, na.rm = TRUE)),
               geom = "crossbar",
               width = 0.6,
               color = "black",
               linewidth = 0.4) +
  facet_grid(Temperature ~ Gas) + 
  scale_fill_manual(
    values = c(
      "H2_4"   = "#E88121",
      "H2_20" = "#EDA15A",
      "CO_4"   = "#B35656",
      "CO_20" = "#C68080",
      "CH4_4"   = "#805A87",
      "CH4_20" = "#9F78A5")) +
  theme_classic() + 
  scale_y_continuous(
    labels = scales::math_format(10^.x),
    breaks = seq(0, -6, by = -2)
  ) +
  coord_cartesian(ylim = c(-6, 1)) +
  labs(
    x = "Region",
    y = expression("Rate (nmol g"[dw]^{-1}*" h"^{-1}*")")) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black"),
    axis.title.x = element_blank(),
    legend.position = "none", 
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5)
    )

dotplot_TGO_all

ggsave(filename = here("output/3_TGO", "all_places_dotplot.png"),
       plot = dotplot_TGO_all, 
       width = 17.75, 
       height = 11.85, 
       units = "cm")

ggsave(filename = here("output/3_TGO", "all_places_dotplot.svg"),
       plot = dotplot_TGO_all, 
       width = 17.75, 
       height = 11.85, 
       units = "cm")

#--------------------------------------------------------------------------------------------------------

#QQ plot to test normality of untransformed rates
ggplot(dat_tgo_RateAvLog, aes(sample = Rate)) +
  stat_qq() +
  stat_qq_line(color = "red") +
  facet_grid(Gas ~ Region, scales = "free") +
  theme_bw() +
  labs(title = "Normality Check: Q-Q Plots (Untransformed rates)")

#QQ plot to test normality of log-transformed rates
ggplot(dat_tgo_RateAvLog, aes(sample = RateAvLog)) +
  stat_qq() +
  stat_qq_line(color = "red") +
  facet_grid(Gas ~ Region, scales = "free") +
  theme_bw() +
  labs(title = "Normality Check: Q-Q Plots (Log10-transformed rates)")


#--------------------------------------------------------------------------------------------------------

#Analysis and plot for coastal vs inland 

tgo_diff_ttest_coast_inland <- "./output/3_TGO/ttest_coastal-inland_4deg.txt"

sink(tgo_diff_ttest_coast_inland)

for (g in gases) {
  cat("--------------------------------------------------------------------\n")
  cat(" GAS:", g, "  |  4°C", "\n")
  cat("--------------------------------------------------------------------\n")
  
  gas_subset <- dat_tgo_RateAvLog %>% 
    filter(Temperature == "4°C") %>%
    filter(Gas == g)
  
  t_test_output <- t.test(Rate ~ Coastal, data = gas_subset, var.equal = FALSE)
  
  print(t_test_output)
  cat("\n\n")
}

sink()


#Same again - stats to test regional difference at -20°C
tgo_ttest_coastal_inland_20 <- "./output/3_TGO/ttest_coastal-inland_-20deg.txt"

sink(tgo_ttest_coastal_inland_20)

for (g in gases) {
  cat("--------------------------------------------------------------------\n")
  cat(" GAS:", g, "  |  -20°C", "\n")
  cat("--------------------------------------------------------------------\n")
  
  gas_subset <- dat_tgo_RateAvLog %>% 
    filter(Temperature == "-20°C") %>%
    filter(Gas == g)
  
  t_test_output <- t.test(Rate ~ Coastal, data = gas_subset, var.equal = FALSE)
  
  print(t_test_output)
  cat("\n\n")
}

sink()

#p value correction
p_val_coastal <- c(0.001123, 0.2351, 3.763e-08, 0.01915, 0.8474, 0.458)
p_adj_coastal <- p.adjust(p_val_coastal, method = "BH")
print(p_adj_coastal)
#Copied these into a new text file with all results: ./output/3_TGO/ttest_coastal-inland_p-adj_vals.txt 

#Make stats df to add sig bar to the plot
stat_df <- data.frame(
  Temperature = rep(c("4°C", "-20°C"), each = 3),
  Gas = rep(c("H2", "CO", "CH4"), times = 2), 
  group1 = "C",
  group2 = "I",
  p.adj = p_adj_coastal
) %>%
  mutate(
    Temperature = factor(Temperature, levels = c("4°C", "-20°C")),
    Gas = factor(Gas, levels = c("H2", "CO", "CH4")),
    label = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

#Make a plot comparing coastal vs inland
boxplot_coastal_inland <- ggplot(dat_tgo_RateAvLog, aes(x = Coastal, fill = PlotColours)) +
  geom_jitter(aes(y = RateAvLog),
    width = 0.3,
    shape = 21,
    size = 2.5, 
    color = "black"
  ) +
  stat_summary(aes(y = Rate),
               fun = function(x) log10(mean(x, na.rm = TRUE)),
               fun.min = function(x) log10(mean(x, na.rm = TRUE)),
               fun.max = function(x) log10(mean(x, na.rm = TRUE)),
               geom = "crossbar",
               width = 0.6,
               color = "black",
               linewidth = 0.4
               ) +
  stat_pvalue_manual(stat_df,
                     label = "label",
                     y.position = 0.8,
                     tip.length = 0.015,
                     size = 3.5
                     ) + 
  facet_grid(. ~ Temperature + Gas) +
  scale_fill_manual(
    values = c(
      "H2_4"   = "#E88121",
      "H2_20" = "#F1B67E",
      "CO_4"   = "#B35656",
      "CO_20" = "#D39C9C",
      "CH4_4"   = "#805A87",
      "CH4_20" = "#B191B6")) +
  theme_classic() + 
  scale_y_continuous(
    limits = c(1,-6),
    breaks = seq(0, -8, by = -2),
    labels = scales::math_format(10^.x)) +
  labs(
    y = expression("Rate (nmol g"[dw]^{-1}*" h"^{-1}*")")) +
  theme(legend.position = "none",
        axis.title.x = element_blank())

boxplot_coastal_inland

ggsave(filename = here("output/3_TGO", "coastal_inland_boxplot.png"),
       plot = boxplot_coastal_inland, 
       width = 16, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/3_TGO", "coastal_inland_boxplot.svg"),
       plot = boxplot_coastal_inland, 
       width = 16, 
       height = 12, 
       units = "cm")

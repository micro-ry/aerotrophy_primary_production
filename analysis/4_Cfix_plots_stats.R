library(here)
library(tidyverse)
library(ggpubr)
library(svglite)

#Import the dataset and filter to keep only rows with C fixation data
dat_all <- read.csv(here("data", "input.csv")) %>%
  mutate(Site = as.character(Site)) %>%
  filter(Cfix.assay == "Y")

sample_dat <- c("Sample", "Region", "Site", "Replicate", "Place", "Coastal")

C_rates <- dat_all %>%
  select(contains("Cfix")) %>%
  select(-"Cfix.assay") %>% 
  names() 

dat_Cfix <- dat_all %>%
  select(all_of(c(sample_dat, C_rates))) %>%
  pivot_longer(cols = all_of(C_rates),
               names_to = "Header",
               values_to = "Rate") %>%
  separate(
    col = Header, 
    into = c("Cfix", "Treatment", "Temp"), 
    sep = "\\.", 
    remove = TRUE
  ) %>%
  select(-"Cfix") %>%
  filter(!is.na(Rate)) %>%
  mutate(Rate = Rate * 2) %>% #Doubling rates to account for 14CO2 being half the CO2 available
  filter(Sample != "DML-25-A-z") #Exclude outlier 

dat_Cfix_4 <- dat_Cfix %>%
  filter(Temp == 4)

#####################################################################################################################

#Check normality

#Quick QQ plot to test normality of untransformed data
ggplot(dat_Cfix_4, aes(sample = Rate)) +
  stat_qq() +
  stat_qq_line(color = "red") +
  facet_wrap(~ Treatment) +
  theme_bw() +
  labs(title = "Normality Check: Q-Q Plots, raw carbon fixation data")

#Check how it looks with a log transformation
dat_Cfix_4 <- dat_Cfix_4 %>%
  mutate(LogRate = log10(Rate))

ggplot(dat_Cfix_4, aes(sample = LogRate)) +
  stat_qq() +
  stat_qq_line(color = "red") +
  facet_grid(~ Treatment, scales = "free") +
  theme_bw() +
  labs(title = "Normality Check: Q-Q Plots, log10-transformed data")
#Log transformation helps but ignores all the zero values - bad. 

#####################################################################################################################

#Check smallest non-zero value to choose offset value and only add if needed (i.e., if val = 0)
min_pos <- min(dat_Cfix_4$Rate[dat_Cfix_4$Rate > 0], na.rm = TRUE)
offset_val <- min_pos / 100

dat_Cfix_4 <- dat_Cfix_4 %>%
  mutate(
    Rate_offset = if_else(Rate == 0, Rate + offset_val, Rate),
    Place_id = as.numeric(factor(Place))) %>%
  arrange(Place_id)

#Set up a file to log the stats results
stat_results <- here("output/4_Cfix", "Cfix_stats_results.txt")

#Friedman test (non-parametric test that accounts for paired samples) to show there are overall differences between treatments
fried <- friedman.test(Rate_offset ~ Treatment | Sample,
              data = dat_Cfix_4)

cat("FRIEDMAN TEST RESULTS\n", file = stat_results, append = FALSE)
cat(capture.output(fried), sep = "\n", file = stat_results, append = TRUE)

#Wilcoxon signed-rank tests (non-parametric t-test) for each of the three combinations specifically
WT_dark_darkH2 <- wilcox.test(dat_Cfix_4$Rate_offset[which(dat_Cfix_4$Treatment == "dark")], dat_Cfix_4$Rate_offset[which(dat_Cfix_4$Treatment == "darkH2")], paired = TRUE)

WT_dark_light <- wilcox.test(dat_Cfix_4$Rate_offset[which(dat_Cfix_4$Treatment == "dark")], dat_Cfix_4$Rate_offset[which(dat_Cfix_4$Treatment == "light")], paired = TRUE)

WT_darkH2_light <- wilcox.test(dat_Cfix_4$Rate_offset[which(dat_Cfix_4$Treatment == "darkH2")], dat_Cfix_4$Rate_offset[which(dat_Cfix_4$Treatment == "light")], paired = TRUE)

cat("WILCOXON RANK SUM TEST RESULTS\n", file = stat_results, append = TRUE)
cat(capture.output(WT_dark_darkH2), sep = "\n", file = stat_results, append = TRUE)
cat(capture.output(WT_dark_light), sep = "\n", file = stat_results, append = TRUE)
cat(capture.output(WT_darkH2_light), sep = "\n", file = stat_results, append = TRUE)

#Adjust p values for multiple testing
adjusted_wil <- p.adjust(c(0.01176, 0.008667, 0.6016), method = "BH")
cat(adjusted_wil, sep = "\n", file = stat_results, append = TRUE)

# Adjust group1/group2 to match your exact 'Treatment' x-axis factor levels
WT_stat_df <- tribble(
  ~group1,               ~group2,              ~p.adj,   ~y.position,
  "Dark",                "Dark + 10 ppm H2",   "*",    3.0,            #0.01764
  "Dark",                "Light",              "*",      3.5,         #0.01764 
  "Dark + 10 ppm H2",   "Light",              "ns",     3.2           #0.6016
)

#####################################################################################################################
#Plot all 4°C treatments and the -16°C dark treatment for paper

#Filter to relevant samples
dat_Cfix_plot <- dat_Cfix %>%
  filter(Temp == "4" | (Treatment == "dark" & Temp == "20")) %>%
  mutate(
    Region = factor(Region, levels = c("DML", "RR", "BH", "MR")),
    Place = factor(Place, levels = c("Schirmacher Oasis", "Orvin Mountains", "Bunger Hills", "Robinson Ridge", "Morozumi Range")),
    Treatment_Plot = case_when(
      Treatment == "dark"   & Temp == "4"   ~ "Dark",
      Treatment == "darkH2" & Temp == "4"   ~ "Dark + 10 ppm H2",
      Treatment == "light"  & Temp == "4"   ~ "Light",
      Treatment == "dark"   & Temp == "20" ~ "Dark (-16°C)"
    ),
    Treatment_Plot = factor(
      Treatment_Plot,
      levels = c("Dark", "Dark + 10 ppm H2", "Light", "Dark (-16°C)")
    ),
    Rate_offset = if_else(Rate == 0, Rate + offset_val, Rate),
    LogRate = log10(Rate)
  )

#Overall dotplot summary
dotplot_Cfix_summary <- ggplot(dat_Cfix_plot, aes(x = Treatment_Plot)) + 
  geom_jitter(aes(y = LogRate, fill = Treatment_Plot, shape = Place), #plotting the logged rates, not the offset ones, so the zero rates show right on the x axis. not in the plot
              width = 0.2,
              size = 2.5, 
              color = "black"
  ) +
  stat_summary(aes(y = Rate_offset),
               fun = function(x) log10(mean(x, na.rm = TRUE)),
               fun.min = function(x) log10(mean(x, na.rm = TRUE)),
               fun.max = function(x) log10(mean(x, na.rm = TRUE)),
               geom = "crossbar",
               width = 0.4,
               color = "black",
               linewidth = 0.4
  ) +
  stat_pvalue_manual(
    WT_stat_df,
    label = "p.adj",
    y.position = "y.position",
    tip.length = 0.0003,
    bracket.size = 0.5,
    label.size = 4
  ) +
#  geom_vline(xintercept = 3.5, linetype = "dashed", color = "grey60") +
  scale_fill_manual(
    values = c("Dark" = "#A55F1D", 
               "Dark + 10 ppm H2" = "#E88121",
               "Light" = "#3E752F",
               "Dark (-16°C)" = "#C48B56"),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c(21, 22, 23, 24, 25)
  ) +
  scale_x_discrete(
    labels = c(
      "Dark" = "Dark",
      "Dark + 10 ppm H2" = expression("Dark + 10 ppm H"[2]),
      "Light" = "Light",
      "Dark (-16°C)" = "Dark (-16°C)"
    )
  ) +
  scale_y_continuous(
    labels = scales::math_format(10^.x),
    breaks = seq(4, -4, by = -1)
  ) +
  coord_cartesian(ylim = c(-3, 3.5)) +
  labs(
    y = expression("Carbon assimilated (pmol g"[dw]^{-1}*" day"^{-1}*")"),
    x = NULL,
    fill = "Treatment",
    shape = "Region"
    ) +
  theme_classic() + 
  theme(legend.position = "inside",
        legend.justification = c(1, 0),
        legend.key.size = unit(0.4, "cm"),
        legend.background = element_rect(fill = "transparent")
  )

dotplot_Cfix_summary

ggsave(filename = here("output/4_Cfix", "Treatment_dotplot_sig.png"),
       plot = dotplot_Cfix_summary, 
       width = 13, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/4_Cfix", "Treatment_dotplot_4_sig.svg"),
       plot = dotplot_Cfix_summary, 
       width = 14, 
       height = 12, 
       units = "cm")


#####################################################################################################################


#Get data in nice shape for plotting
dat_Cfix_plot <- dat_Cfix_4 %>%
  mutate(
    Region = factor(Region, levels = c("DML", "RR", "BH", "MR")),
    Place = factor(Place, levels = c("Schirmacher Oasis", "Orvin Mountains", "Bunger Hills", "Robinson Ridge", "Morozumi Range")),
    Treatment = factor(Treatment, levels = c("dark", "darkH2", "light"),
                       labels = c("Dark", "Dark + 10 ppm H2", "Light")),
    Coastal = factor(Coastal, c("C", "I"))
  )

#Overall dotplot summary
dotplot_Cfix_summary <- ggplot(dat_Cfix_plot, aes(x = Treatment)) + 
  geom_jitter(aes(y = LogRate, fill = Treatment, shape = Place), #plotting the logged rates, not the offset ones, so the zero rates show right on the x axis. not in the plot
              width = 0.2,
              size = 2.5, 
              color = "black"
  ) +
  stat_summary(aes(y = Rate_offset),
               fun = function(x) log10(mean(x, na.rm = TRUE)),
               fun.min = function(x) log10(mean(x, na.rm = TRUE)),
               fun.max = function(x) log10(mean(x, na.rm = TRUE)),
               geom = "crossbar",
               width = 0.4,
               color = "black",
               linewidth = 0.4
  ) +
  stat_pvalue_manual(
    WT_stat_df,
    label = "p.adj",
    y.position = "y.position",
    tip.length = 0.0003,
    bracket.size = 0.5,
    label.size = 4
  ) +
  scale_fill_manual(
    values = c("Dark" = "#A55F1D", 
               "Dark + 10 ppm H2" = "#E88121",
               "Light" = "#3E752F"),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c(21, 22, 23, 24, 25)
  ) +
  theme_classic() + 
  scale_y_continuous(
    labels = scales::math_format(10^.x),
    breaks = seq(4, -4, by = -1)
  ) +
  coord_cartesian(ylim = c(-3, 3.5)) +
  labs(
    y = expression("Carbon assimilated (pmol g"[dw]^{-1}*" day"^{-1}*")"),
    x = NULL,
    fill = "Treatment") +
  theme(legend.position = "right",
        legend.justification = c(0.95, 0.05))

dotplot_Cfix_summary

ggsave(filename = here("output/4_Cfix", "Treatment_dotplot_4_sig.png"),
       plot = dotplot_Cfix_summary, 
       width = 15, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/4_Cfix", "Treatment_dotplot_4_sig.svg"),
       plot = dotplot_Cfix_summary, 
       width = 14, 
       height = 12, 
       units = "cm")


#####################################################################################################################

#Repeating the above just for the -20°C data. 
dat_Cfix_20 <- dat_Cfix %>%
  filter(!is.na(Rate), Temp == 20) %>%
  mutate(LogRate = log10(Rate),
         Rate_offset = if_else (Rate == 0, Rate + offset_val, Rate),
         Region = factor(Region, levels = c("DML", "RR", "BH", "MR")),
         Place = factor(Place, levels = c("Schirmacher Oasis", "Orvin Mountains", "Bunger Hills", "Robinson Ridge", "Morozumi Range")),
         Treatment = factor(Treatment, levels = c("dark", "darkH2", "light"),
                            labels = c("Dark", "Dark + 100 ppm H2", "Light"))
  )

#Trying some stats, despite low replicates
stat_results_20 <- here("output/4_Cfix", "Cfix_stats_results_20.txt")

#Friedman test (non-parametric test that accounts for paired samples) to show there are overall differences between treatments
fried_20 <- friedman.test(Rate_offset ~ Treatment | Sample,
                       data = dat_Cfix_20)

cat("FRIEDMAN TEST RESULTS\n", file = stat_results_20, append = FALSE)
cat(capture.output(fried_20), sep = "\n", file = stat_results_20, append = TRUE)

#Wilcoxon signed-rank tests (non-parametric t-test) for each of the three combinations specifically
WT_dark_darkH2_20 <- wilcox.test(dat_Cfix_20$Rate_offset[which(dat_Cfix_20$Treatment == "Dark")], dat_Cfix_20$Rate_offset[which(dat_Cfix_20$Treatment == "Dark + 100 ppm H2")], paired = TRUE)

WT_dark_light_20 <- wilcox.test(dat_Cfix_20$Rate_offset[which(dat_Cfix_20$Treatment == "Dark")], dat_Cfix_20$Rate_offset[which(dat_Cfix_20$Treatment == "Light")], paired = TRUE)

WT_darkH2_light_20 <- wilcox.test(dat_Cfix_20$Rate_offset[which(dat_Cfix_20$Treatment == "Dark + 100 ppm H2")], dat_Cfix_20$Rate_offset[which(dat_Cfix_20$Treatment == "Light")], paired = TRUE)

cat("WILCOXON RANK SUM TEST RESULTS\n", file = stat_results_20, append = TRUE)
cat(capture.output(WT_dark_darkH2_20), sep = "\n", file = stat_results_20, append = TRUE)
cat(capture.output(WT_dark_light_20), sep = "\n", file = stat_results_20, append = TRUE)
cat(capture.output(WT_darkH2_light_20), sep = "\n", file = stat_results_20, append = TRUE)

#Adjust p values for multiple testing
adjusted_wil_20 <- p.adjust(c(0.8438, 0.5625, 0.2188), method = "BH")
cat(adjusted_wil_20, sep = "\n", file = stat_results_20, append = TRUE)

# Create annotations matching treatment comparisons within Coastal facets
# Adjust group1/group2 to match your exact 'Treatment' x-axis factor levels
WT_stat_df_20 <- tribble(
  ~group1,               ~group2,              ~p.adj,   ~y.position,
  "Dark",                "Dark + 100 ppm H2",   "ns",    2.6,         #0.8438
  "Dark",                "Light",              "ns",      3,          #0.84375
  "Dark + 100 ppm H2",   "Light",              "ns",     2.75         #0.6564
)

#Overall dotplot summary
dotplot_Cfix_20 <- ggplot(dat_Cfix_20, aes(x = Treatment)) + 
  geom_jitter(aes(y = LogRate, fill = Treatment, shape = Place), #plotting the logged rates, not the offset ones, so the zero rates show right on the x axis. not in the plot
    width = 0.1,
    size = 2.5, 
    color = "black"
  ) +
  stat_summary(aes(y = Rate_offset),
               fun = function(x) log10(mean(x, na.rm = TRUE)),
               fun.min = function(x) log10(mean(x, na.rm = TRUE)),
               fun.max = function(x) log10(mean(x, na.rm = TRUE)),
               geom = "crossbar",
               width = 0.4,
               color = "black",
               linewidth = 0.4
  ) +
  scale_fill_manual(
    values = c("Dark" = "#A55F1D", 
               "Dark + 100 ppm H2" = "#E88121",
               "Light" = "#3E752F"),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c(21, 22, 23, 24, 25)
  ) +
  theme_classic() + 
  scale_y_continuous(
    labels = scales::math_format(10^.x),
    breaks = seq(4, -4, by = -1)
  ) +
  coord_cartesian(ylim = c(-3, 3.5)) +
  labs(
    y = NULL,
    x = NULL,
    fill = "Treatment") +
  theme(legend.position = "right",
        legend.justification = c(0.95, 0.05))

dotplot_Cfix_20


#####################################################################################################################


#Stitch the two plots together (facet_wrap ruins my nice stats stuff on the 4°C one)
library(patchwork)

plot_both <- dotplot_Cfix_summary + dotplot_Cfix_20 +
  plot_layout(guides = "collect",
              widths = c(3, 2)) +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = "right",
        legend.justification = c(0.95, 0.05),
       # axis.text.x = element_text(angle = 45, hjust = 1)
        )

plot_both


ggsave(filename = here("output/4_Cfix", "Treatment_dotplots_4and-20_patchwork.png"),
       plot = plot_both, 
       width = 18, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/4_Cfix", "Treatment_dotplots_4and-20_patchwork.svg"),
       plot = plot_both, 
       width = 18, 
       height = 12, 
       units = "cm")


#####################################################################################################################


#Trying a dumbell plot to link the 4 and -20°C samples
dat_Cfix_paired <- dat_Cfix %>%
  filter(!is.na(Rate), Temp %in% c("4", "20"),
         Rate >= 0) %>%
  group_by(Sample, Treatment) %>%
  filter(any(Temp == "4") & any(Temp == "20")) %>%
  ungroup() %>%
  # Create a unique ID for ggplot to draw the lines between pairs
  mutate(Pair_ID = paste(Sample, Treatment, sep = "_"),
         LogRate = log10(Rate),
         Temp = factor(Temp, levels = c("4", "20"), labels = c("4°C", "-20°C")),
         Region = factor(Region, levels = c("DML", "RR", "BH", "MR")),
         Place = factor(Place, levels = c("Schirmacher Oasis", "Orvin Mountains", "Bunger Hills", "Robinson Ridge", "Morozumi Range")),
         Treatment = factor(Treatment, levels = c("dark", "darkH2", "light"),
                            labels = c("Dark", "Dark + H2", "Light"))
  )

dumbbell_Cfix <- ggplot(dat_Cfix_paired, aes(x = Treatment, y = LogRate, group = Pair_ID)) + 
  geom_line(position = position_dodge(width = 0.75), color = "gray50", linewidth = 0.6) +
  geom_point(aes(fill = Treatment, shape = Place, alpha = Temp), 
             position = position_dodge(width = 0.75),
             size = 2.5, 
             color = "black") +
  scale_fill_manual(
    values = c("Dark" = "#A55F1D", 
               "Dark + H2" = "#E88121",
               "Light" = "#3E752F"),
    guide = "none" 
  ) +
  scale_shape_manual(
    values = c(21, 22, 23, 24, 25)
  ) +
  scale_alpha_manual(
    values = c("4°C" = 1, "-20°C" = 0.3) 
  ) +
  theme_classic() + 
  scale_y_continuous(
    labels = scales::math_format(10^.x),
    breaks = seq(2, -3, by = -1)
  ) +
  coord_cartesian(ylim = c(-3, 3)) +
  labs(
    y = expression("Carbon assimilated (pmol g"[dw]^{-1}*" day"^{-1}*")"),
    x = NULL,
    fill = "Treatment",
    shape = "Place",
    alpha = "Temperature") +
  theme(legend.position = "right",
        legend.justification = c(0.95, 0.05))

dumbbell_Cfix

ggsave(filename = here("output/4_Cfix", "Dumbell_plot_4and-20.png"),
       plot = dumbbell_Cfix, 
       width = 18, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/4_Cfix", "Dumbell_plot_4and-20.svg"),
       plot = dumbbell_Cfix, 
       width = 18, 
       height = 12, 
       units = "cm")


#####################################################################################################################
#A whole lot of other plotting options, not really needed any more. 

#Plot, with rates broken down by Place
dotplot_Cfix <- ggplot(dat_Cfix_plot, aes(x = Treatment)) + 
  geom_jitter(aes(y = LogRate, fill = Treatment),
              width = 0.2,
              size = 2.5, 
              color = "black"
  ) +
  stat_summary(aes(y = Rate_offset),
               fun = function(x) log10(mean(x, na.rm = TRUE)),
               fun.min = function(x) log10(mean(x, na.rm = TRUE)),
               fun.max = function(x) log10(mean(x, na.rm = TRUE)),
               geom = "crossbar",
               width = 0.4,
               color = "black",
               linewidth = 0.4
  ) +
  facet_wrap(~ Place) + 
  scale_fill_manual(
    values = c("Dark" = "#A55F1D", 
               "Dark + 10 ppm H2" = "#E88121",
               "Light" = "#3E752F")
    ) +
  theme_classic() + 
  scale_y_continuous(
    labels = scales::math_format(10^.x),
    breaks = seq(2, -2, by = -1),
    limits = c(-2, 2)
  ) +
  labs(
    y = expression("Carbon fixed (pmol g"[dw]^{-1}*" day"^{-1}*")"),
    x = NULL,
    fill = "Treatment") +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = c(0.85, 0.15), 
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5)
  )

dotplot_Cfix

ggsave(filename = here("output/4_Cfix", "Places_boxplot.png"),
       plot = dotplot_Cfix, 
       width = 16, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/4_Cfix", "Places_boxplot.svg"),
       plot = dotplot_Cfix, 
       width = 16, 
       height = 12, 
       units = "cm")


#####################################################################################################################

#Dotplot, coastal vs inland, faceted by treatment
dotplot_Cfix_coastal <- ggplot(dat_Cfix_plot, aes(x = Coastal, y = LogRate)) + 
  geom_jitter(aes(fill = Treatment, shape = Place),
    width = 0.1,
    size = 2.5, 
    color = "black"
  ) +
  stat_summary(
    fun = mean,
    fun.min = mean,
    fun.max = mean,
    geom = "crossbar",
    width = 0.4,
    color = "black",
    linewidth = 0.6
  ) +
  facet_wrap(~ Treatment) + 
  scale_fill_manual(
    values = c("Dark" = "#A55F1D", 
               "Dark + 10 ppm H2" = "#E88121",
               "Light" = "#3E752F"),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c(21, 22, 23, 24, 25),
    name = "Region"
  ) +
  theme_classic() + 
  scale_y_continuous(
    labels = scales::math_format(10^.x),
    breaks = seq(2, -2, by = -1),
    limits = c(-2.5, 3)
  ) +
  labs(
    y = expression("Carbon fixation rate (pmol g"^{-1}*" day"^{-1}*")"),
    x = NULL,
    fill = "Treatment") +
  theme(legend.position = "right")

dotplot_Cfix_coastal

ggsave(filename = here("output/4_Cfix", "coastal-inland_boxplot.png"),
       plot = dotplot_Cfix_coastal, 
       width = 16, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/4_Cfix", "coastal-inland_boxplot.svg"),
       plot = dotplot_Cfix_coastal, 
       width = 16, 
       height = 12, 
       units = "cm")

#####################################################################################################################

#Dotplot, treatment faceted by coastal vs inland
dotplot_Cfix_CvsI_treatment <- ggplot(dat_Cfix_plot, aes(x = Treatment, y = LogRate)) + 
  geom_jitter(aes(fill = Treatment, shape = Place),
              width = 0.1,
              size = 2.5, 
              color = "black"
  ) +
  facet_wrap(~ Coastal,
             labeller = as_labeller(c("C" = "Coastal", "I" = "Inland"))
             ) + 
  scale_fill_manual(
    values = c("Dark" = "#A55F1D", 
               "Dark + 10 ppm H2" = "#E88121",
               "Light" = "#3E752F"),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c(21, 22, 23, 24, 25),
    name = "Region"
  ) +
  theme_classic() + 
  scale_y_continuous(
    labels = scales::math_format(10^.x),
    breaks = seq(2, -2, by = -1),
    limits = c(-2.5, 3)
  ) +
  labs(
    y = expression("Carbon fixation rate (pmol g"^{-1}*" day"^{-1}*")"),
    x = NULL,
    fill = "Treatment") +
  theme(legend.position = "right")

dotplot_Cfix_CvsI_treatment

ggsave(filename = here("output/4_Cfix", "coastal-inland-treatment_boxplot.png"),
       plot = dotplot_Cfix_CvsI_treatment, 
       width = 18, 
       height = 12, 
       units = "cm")

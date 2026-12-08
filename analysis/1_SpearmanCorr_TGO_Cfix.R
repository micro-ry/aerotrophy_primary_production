library(here)
library(tidyverse)
library(svglite)
library(car)

#Datasets collated in an Excel spreadsheet (metadata, functional rates, DNA and 16S rRNA gene quantification, landscape analysis, soil physicochemistry).
#Numerous soil physicochemistry values were below analysis LOD and had values as "<[LOD]". These were converted to [LOD/10] to retain numerals only for the analysis. 

#######################################################################################################

#Data import and clean-up.
dat_all <- read.csv(here("data", "input.csv")) %>%
  mutate(Site = as.character(Site),
         H2.rate.20 = as.double(H2.rate.20)
         ) %>%
  filter(Site != "NA")

TGO_rates <- dat_all %>%
  select(contains(".rate.")) %>% 
  names()

Cfix_rates <- dat_all %>%
  filter(Sample != "DML-25-A-z") %>% #Excluded as outlier for weidly high rates.
  select(contains("Cfix")) %>%
  select(-"Cfix.assay") %>%
  names()

dat_all <- dat_all %>%
  mutate(
    Cfix.light.4 = Cfix.light.4 - Cfix.dark.4,
    Cfix.light.20 = Cfix.light.20 - Cfix.dark.20,
    Cfix.light.4 = ifelse(Cfix.light.4 < 0, 0, Cfix.light.4),
    Cfix.light.20 = ifelse(Cfix.light.20 < 0, 0, Cfix.light.20),
    (across(all_of(Cfix_rates), ~ .x * 2)) #to account for 14CO2 only being half the CO2 in the headspace.
  )

#List all variables for reference
var1 <- c("Latitude", "Longitude", "Elevation", "Slope", "SolarSum", "SolarMean", "TRI",  "Moisture", "DNA_ext", "DNA_soil", "X16S", "Ca.soluble", "Mg.soluble", "K.soluble", "P.soluble", "P.Bray.1", "P.Colwell", "P.Bray.2", "Nitrate.N", "NH4.N", "S", "pH", "Conductivity", "OM", "Ca.ex.cmol", "Ca.ex.mg", "Mg.ex.cmol", "Mg.ex.mg", "K.ex.cmol", "K.ex.mg", "Na.ex.cmol", "Na.ex.mg", "Al.ex.cmol", "Al.ex.mg", "H.ex.cmol", "H.ex.mg", "ECEC", "Ca.per", "Mg.per", "K.per", "Na.ESP.per", "Al.per", "H.per", "CaMg.ratio", "Zn", "Mn", "Fe", "Cu", "B", "Si", "C.tot", "N.tot", "CN.ratio", "Cl", "TOC")

#######################################################################################################

#Generic all v all heatmap to show correlations before showing against functional rates

dat_cor_all <- dat_all %>%
  select(all_of(var1)) %>%
  mutate(across(everything(), as.numeric))

cor_matrix_all <- cor(dat_cor_all, use = "pairwise.complete.obs", method = "spearman")

#Hierarchical clustering to order heatmap nicely
dist_matrix_all <- as.dist(1 - abs(cor_matrix_all))
clust_order_all <- hclust(dist_matrix_all, method = "complete")$order
ordered_var_all <- colnames(cor_matrix_all)[clust_order_all]

#Big ol' pivot_longer table

dat_cor_all_long <- cor_matrix_all %>%
  as.data.frame() %>%
  rownames_to_column(var = "Var1") %>%
  pivot_longer(
    cols = -Var1,
    names_to = "Var2",
    values_to = "Correlation"
  ) %>%
  mutate(
    Var1 = factor(Var1, levels = ordered_var_all),
    Var2 = factor(Var2, levels = ordered_var_all)
  )

cor_all_heatmap <- ggplot(dat_cor_all_long, aes(x = Var1, y = Var2, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "#B2182B", 
    mid = "white", 
    high = "#2166AC",
    midpoint = 0, 
    limit = c(-1, 1), 
    name = "Spearman r",
    na.value = "grey90"
  ) +
  labs(
    title = "Spearman Correlation Matrix - all variables",
    subtitle = "Predictors ordered by hierarchical similarity",
    x = NULL, 
    y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 14),
    plot.margin = margin(10, 10, 10, 10)
  )

cor_all_heatmap

ggsave(filename = here("output/1_Spearman", "Spearman_corr_all_variables.png"),
       plot = cor_all_heatmap, 
       width = 20, 
       height = 14, 
       units = "cm")


#######################################################################################################


#Manual removal of redundant variables, and H and Zn because over 80% of their values were <LOD. 
#Keeping only one type of unit for variables listed in multiple units. 
#Removing ratios derived directly from variables in the list.
var2 <- c("Latitude", "Longitude", "Elevation", "Slope", "SolarSum", "TRI",  "Moisture", "DNA_soil", "X16S", "Ca.soluble", "Mg.soluble", "K.soluble", "P.soluble", "P.Bray.1", "P.Colwell", "P.Bray.2", "Nitrate.N", "NH4.N", "S", "pH", "Conductivity", "Na.ex.mg", "Al.ex.mg", "Mn", "Fe", "Cu", "B", "Si", "N.tot", "TOC")

#Final list after stepwise removal of one at a time and VIF checking. All VIF <5. 
var3 <- c("Elevation", "Slope", "SolarSum", "TRI",  "Moisture", "X16S", "Ca.soluble", "Mg.soluble", "K.soluble", "P.soluble", "P.Colwell", "Nitrate.N", "NH4.N", "S", "pH", "Na.ex.mg", "Al.ex.mg", "Mn", "Fe", "Cu", "B", "Si", "N.tot", "TOC")

#Variance Inflation Analysis
test_formula <- as.formula(paste(TGO_rates[1], "~", paste(var3, collapse = " + ")))
VIF_test_model <- lm(test_formula, data = dat_all)
sort(car::vif(VIF_test_model), decreasing = TRUE)

#######################################################################################################

#Generic all v all heatmap to show correlations before showing against functional rates
dat_cor <- dat_all %>%
  select(all_of(var3)) %>%
  mutate(across(everything(), as.numeric)) %>%
  rename(
    "16S rRNA genes" = X16S,
    "Solar irradiation" = SolarSum,
    "Ex. Al" = Al.ex.mg,
    "B" = B,
    "Sol. Ca" = Ca.soluble,
    "Sol. K" = K.soluble,
    "Sol. Mg" = Mg.soluble,
    "Ex. Na" = Na.ex.mg, 
    "NH4+" = NH4.N, 
    "NO3-" = Nitrate.N, 
    "Sol. P" = P.soluble,
    "P (Colwell)" = P.Colwell,
    "S" = S,
    "TRI" = TRI,
    "Total N" = N.tot,
    "Elevation" = Elevation,
    "Slope" = Slope,
    "Moisture" = Moisture,
    "pH" = pH,
    "Mn" = Mn,
    "Fe" = Fe,
    "Cu" = Cu,
    "Si" = Si,
    "TOC" = TOC
    )

cor_matrix_var3 <- cor(dat_cor, use = "pairwise.complete.obs", method = "spearman")

#Hierarchical clustering to order heatmap nicely
dist_matrix_var3 <- as.dist(1 - abs(cor_matrix_var3))
clust_order_var3 <- hclust(dist_matrix_var3, method = "complete")$order
ordered_var3 <- colnames(cor_matrix_var3)[clust_order_var3]

#Big ol' pivot_longer table

dat_cor_long_var3 <- cor_matrix_var3 %>%
  as.data.frame() %>%
  rownames_to_column(var = "Var1") %>%
  pivot_longer(
    cols = -Var1,
    names_to = "Var2",
    values_to = "Correlation"
  ) %>%
  mutate(
    Var1 = factor(Var1, levels = ordered_var3),
    Var2 = factor(Var2, levels = ordered_var3)
  )

cor_var_heatmap <- ggplot(dat_cor_long_var3, aes(x = Var1, y = Var2, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "#B2182B", 
    mid = "white", 
    high = "#2166AC",
    midpoint = 0, 
    limit = c(-1, 1), 
    name = "Spearman r",
    na.value = "grey90"
  ) +
  labs(
    title = "Spearman Correlation Matrix - predictor variables",
    subtitle = "Retained predictors ordered by hierarchical similarity",
    x = NULL, 
    y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 14),
    plot.margin = margin(10, 10, 10, 10)
  )

cor_var_heatmap

ggsave(filename = here("output/1_Spearman", "Spearman_corr_var3.png"),
       plot = cor_var_heatmap, 
       width = 16, 
       height = 14, 
       units = "cm")

ggsave(filename = here("output/1_Spearman", "Spearman_corr_var3.svg"),
       plot = cor_var_heatmap, 
       width = 16, 
       height = 14, 
       units = "cm")

#######################################################################################################

#Now Spearman correlation of these variables with aerotrophy rates
dat_TGO <- dat_all %>%
  select(all_of(c(var3, TGO_rates))) %>%
  na.omit

#Spearman correlation analysis + Benjamini Hochberg correction 
TGO_cor_mat <- dat_TGO %>%
  pivot_longer(cols = all_of(var3), names_to = "predictor", values_to = "pred_val") %>%
  pivot_longer(cols = all_of(TGO_rates), names_to = "rate", values_to = "rate_val") %>%
  group_by(predictor, rate) %>%
  summarise(
    stats = list(cor.test(pred_val, rate_val, method = "spearman", exact = FALSE)),
    .groups = "drop"
  ) %>%
  mutate(
    rho = map_dbl(stats, ~ .x$estimate),
    p_value = map_dbl(stats, ~ .x$p.value),
    p_adj = p.adjust(p_value, method = "BH"),
    sig_label = ifelse(p_adj < 0.05, "*", ""),
    rate = factor(rate, levels = TGO_rates),
    predictor = factor(predictor, levels = var3)
  ) %>%
  select(-stats)

TGO_cor_mat

rate_labels <- c(
  expression(H[2]~"4°C"),
  expression(H[2]~"-20°C"),
  expression(CO~"4°C"),
  expression(CO~"-20°C"),
  expression(CH[4]~"4°C"),
  expression(CH[4]~"-20°C")
)

#Make nice variable labels for the plot
pred_labels <- c(
  "X16S"       = "16S rRNA genes",
  "SolarSum"   = "Solar irradiation",
  "Al.ex.mg"   = "Ex. Al",
  "B"          = "B",
  "Ca.soluble" = "Sol. Ca",
  "K.soluble"  = "Sol. K",
  "Mg.soluble" = "Sol. Mg",
  "Na.ex.mg"   = "Ex. Na",
  "NH4.N"      = "NH4+",
  "Nitrate.N"  = "NO3-",
  "P.soluble"  = "Sol. P",
  "P.Colwell"  = "P (Colwell)",
  "S"          = "S",
  "TRI"        = "TRI",
  "N.tot"      = "Total N",
  "Elevation"  = "Elevation",
  "Slope"      = "Slope",
  "Moisture"   = "Moisture",
  "pH"         = "pH",
  "Mn"         = "Mn",
  "Fe"         = "Fe",
  "Cu"         = "Cu",
  "Si"         = "Si",
  "TOC"        = "TOC"
)

#Correlation heatmap
TGO_cor_heatmap <- ggplot(TGO_cor_mat, aes(x = rate, y = predictor, fill = rho)) +
  geom_tile(color = "white", lwd = 0.3, linetype = 1) +
  geom_text(aes(label = sig_label), color = "black", size = 6, vjust = 0.75) +
  scale_x_discrete(position = "top", labels = rate_labels) +
  scale_y_discrete(labels = pred_labels) +
  scale_fill_gradient2(
    low = "#B2182B", 
    mid = "white", 
    high = "#2166AC",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman\nRho (ρ)") +
  labs(
    x = NULL, 
    y = "Predictor Variables") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(face = "bold", size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.justification = "bottom"
  )

TGO_cor_heatmap

ggsave(filename = here("output/1_Spearman", "Spearman_heatmap_TGO_continent.png"),
       plot = TGO_cor_heatmap, 
       width = 16, 
       height = 14, 
       units = "cm")

ggsave(filename = here("output/1_Spearman", "Spearman_heatmap_TGO_continent.svg"),
       plot = TGO_cor_heatmap, 
       width = 16, 
       height = 14, 
       units = "cm")


#######################################################################################################
#Again but with carbon fixation rates

cfix4 <- c("Cfix.dark.4", "Cfix.darkH2.4", "Cfix.light.4")

dat_Cfix <- dat_all %>%
  filter(Sample != "DML-25-A-z") %>% #Excluded as outlier for weidly high rates.
  filter(Cfix.assay =="Y") %>%
  select(all_of(c(var3, cfix4))) %>%
  na.omit()

#Whittle down variable list even smaller, since I have far less observations (n=39 compared to n=255).
#Chosen based on typical drivers identified in the literature as impacting microbial communities. 
var4 <- c("Elevation", "SolarSum", "Moisture", "X16S", "P.soluble", "NH4.N", "pH", "Na.ex.mg","Fe", "TOC")

#Spearman correlation analysis + Benjamini Hochberg correction 
Cfix_cor_mat <- dat_Cfix %>%
  pivot_longer(cols = all_of(var4), names_to = "predictor", values_to = "pred_val") %>%
  pivot_longer(cols = all_of(cfix4), names_to = "rate", values_to = "rate_val") %>%
  group_by(predictor, rate) %>%
  summarise(
    stats = list(cor.test(pred_val, rate_val, method = "spearman", exact = FALSE)),
    .groups = "drop"
  ) %>%
  mutate(
    rho = map_dbl(stats, ~ .x$estimate),
    p_value = map_dbl(stats, ~ .x$p.value),
    p_adj = p.adjust(p_value, method = "BH"),
    sig_label = ifelse(p_adj < 0.05, "*", ""),
    rate = factor(rate, levels = Cfix_rates),
    predictor = factor(predictor, levels = var3)
  ) %>%
  select(-stats)

Cfix_cor_mat

rate_labels <- c(
  "Dark",
  expression(Dark + H[2]),
  "Light")
  
#Correlation heatmap
Cfix_cor_heatmap <- ggplot(Cfix_cor_mat, aes(x = rate, y = predictor, fill = rho)) +
  geom_tile(color = "white", lwd = 0.3, linetype = 1) +
  geom_text(aes(label = sig_label), color = "black", size = 6, vjust = 0.75) +
  scale_x_discrete(position = "top", labels = rate_labels) +
  scale_y_discrete(labels = pred_labels) +
  scale_fill_gradient2(
    low = "#B2182B", 
    mid = "white", 
    high = "#2166AC",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman\nRho (ρ)") +
  labs(
    x = NULL, 
    y = "Predictor Variables") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(face = "bold", size = 10),
    axis.text.y = element_text(size = 9),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.justification = "bottom"
  )

Cfix_cor_heatmap

ggsave(filename = here("output/1_Spearman", "Spearman_heatmap_Cfix_continent.png"),
       plot = Cfix_cor_heatmap, 
       width = 12, 
       height = 8, 
       units = "cm")

ggsave(filename = here("output/1_Spearman", "Spearman_heatmap_Cfix_continent.svg"),
       plot = Cfix_cor_heatmap, 
       width = 14, 
       height = 16, 
       units = "cm")


#######################################################################################################

#Soil moisture and salts to plot against elevation
elev_var <- c("Elevation", "Moisture", "Cl", "Na.ex.mg", "Ca.soluble", "Mg.soluble", "K.soluble")

log_var <- c("Cl", "Na.ex.mg", "Ca.soluble", "Mg.soluble", "K.soluble")

#Format data nicely for elevation vs salts plots
dat_elev <- dat_all %>%
  select(all_of(elev_var)) %>%
  mutate(across(any_of(log_var), log10)) %>%
  pivot_longer(
    cols = -Elevation,
    names_to = "Variable",
    values_to = "Value"
  ) %>%
  mutate(
    Variable = factor(
      Variable,
      levels = c("Moisture", "Cl", "Na.ex.mg", "Ca.soluble", "Mg.soluble", "K.soluble"),
      labels = c(
        "Gravimetric soil moisture (%)",
        "log10(Chloride) (equiv. mg/kg)",
        "log10(Exchangeable sodium) (mg/kg)",
        "log10(Soluble calcium) (mg/kg)",
        "log10(Soluble magnesium) (mg/kg)",
        "log10(Soluble potassium) (mg/kg)"
      )
    )
  )

#Generate stats table using Benjamini-Hochberg correction for multiple comparisons.
elev_stats <- dat_elev %>%
  group_by(Variable) %>%
  summarise(
    mod = list(lm(Value ~ Elevation)),
    r2  = summary(mod[[1]])$r.squared,
    p   = summary(mod[[1]])$coefficients[2, 4],
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p, method = "BH"),
    label = ifelse(
      p_adj < 0.001,
      sprintf("italic(R)^2 == \"%.2f\" * ',' ~~ italic(p)[adj] < \"0.001\"", r2),
      sprintf("italic(R)^2 == \"%.2f\" * ',' ~~ italic(p)[adj] == \"%.3f\"", r2, p_adj)
    )
  )

#Check raw vs adjusted p-values
elev_stats %>% select(Variable, r2, p, p_adj)

# Elevation vs salts scatterplot
elev_plots <- ggplot(dat_elev, aes(x = Elevation, y = Value)) +
  geom_point(alpha = 0.5) +
  geom_smooth(method = "lm") +
  geom_text(
    data = elev_stats,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.05,
    vjust = 1.3,
    size = 3.5,
    parse = TRUE,
    inherit.aes = FALSE
  ) +
  facet_wrap(~ Variable, scales = "free_y") +
  labs(
    x = "Elevation (m a.s.l.)",
    y = "Variable (independent scale)"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 9),
    axis.text.y = element_text(size = 9),
    strip.text = element_text(size = 7)
  )

elev_plots

ggsave(filename = here("output/1_Spearman", "salts_vs_elevation.png"),
       plot = elev_plots, 
       width = 16, 
       height = 15, 
       units = "cm")
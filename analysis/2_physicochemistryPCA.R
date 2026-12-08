library(here)
library(tidyverse)
library(factoextra)
library(svglite)

#Import the dataset
dat_all <- read.csv(here("data", "input.csv")) %>%
  mutate(Site = as.character(Site)) %>%
  mutate(
    Region = factor(Region, levels = c("DML", "RR", "BH", "MR")),
    Place = factor(Place, levels = c("Schirmacher Oasis", "Orvin Mountains", "Bunger Hills", "Robinson Ridge", "Morozumi Range"))
  ) %>%
  filter(Site != "NA")
  
#Set up variable/functional groups
headers <- dat_all %>%
  colnames()

TGO_rates <- dat_all %>%
  select(contains(".rate.")) %>% 
  names()

Cfix <- dat_all %>%
  select(contains("Cfix.")) %>%
  select(-Cfix.assay) %>%
  names()

var3 <- c("Elevation", "Slope", "SolarSum", "TRI",  "Moisture", "DNA_soil", "X16S", "Ca.soluble", "Mg.soluble", "K.soluble", "P.soluble", "P.Colwell", "Nitrate.N", "NH4.N", "S", "pH", "Na.ex.mg", "Al.ex.mg", "Mn", "Fe", "Cu", "B", "Si", "N.tot", "TOC")

var3_names <- c("Elevation (m a.s.l.)", "Slope (°)", "Sunlight (Wh/m2/day)", "Terrain Roughness Index", "Moisture (%)", 
                "DNA (ng/[g dry soil])", "16S rRNA (log10 copies/[g dry soil])", "Sol. Ca (mg/kg)", "Sol. Mg (mg/kg)", "Sol. K (mg/kg)", 
                "Sol. P (mg/kg)", "P (Colwell) (log10 mg/kg P)", "NO3- (log10 mg/kg N)", "NH4+ (mg/kg N)", "S (log10 mg/kg S)", "pH", 
                "Ex. Na (mg/kg)", "Ex. Al (mg/kg)", "Mn (mg/kg)", "Fe (mg/kg)", "Cu (mg/kg)", "B (log10 mg/kg)", "Si (mg/kg Si)", 
                "Total N (%)", "TOC (%)")

#####################################################################################################################

#Make boxplots to show the spread of each variable across the 5 regions.
dat_box <- dat_all %>%
  mutate(
    Place = factor(Place, 
                   levels = c("Schirmacher Oasis", "Orvin Mountains", "Bunger Hills", "Robinson Ridge", "Morozumi Range"),
                   labels = c("SO", "OV", "BH", "RR", "MR")),
    B = log10(B),
    Nitrate.N = log10(Nitrate.N),
    P.Colwell = log10(P.Colwell),
    S = log10(S),
    X16S = log10(X16S)
  ) %>%
  rename(
    "16S rRNA (log10 copies/[g dry soil])" = X16S,
    "Sunlight (Wh/m2/day)" = SolarSum,
    "Ex. Al (mg/kg)" = Al.ex.mg,
    "B (log10 mg/kg)" = B,
    "Sol. Ca (mg/kg)" = Ca.soluble, # Fixed: added 'Sol. '
    "DNA (ng/[g dry soil])" = DNA_soil,
    "Sol. K (mg/kg)" = K.soluble,
    "Sol. Mg (mg/kg)" = Mg.soluble,
    "Ex. Na (mg/kg)" = Na.ex.mg, 
    "NH4+ (mg/kg N)" = NH4.N, 
    "NO3- (log10 mg/kg N)" = Nitrate.N, 
    "Sol. P (mg/kg)" = P.soluble,
    "P (Colwell) (log10 mg/kg P)" = P.Colwell,
    "S (log10 mg/kg S)" = S,
    "Terrain Roughness Index" = TRI,
    "Total N (%)" = N.tot,
    "Elevation (m a.s.l.)" = Elevation,
    "Slope (°)" = Slope,
    "Moisture (%)" = Moisture,
    "pH" = pH,
    "Mn (mg/kg)" = Mn,
    "Fe (mg/kg)" = Fe,
    "Cu (mg/kg)" = Cu,
    "Si (mg/kg Si)" = Si,
    "TOC (%)" = TOC
  ) %>%
  select(Place, all_of(var3_names)) %>%
  pivot_longer(cols = -Place,
               names_to = "Variable",
               values_to = "Value") %>%
  mutate(Value = as.numeric(Value))

box_comp <- ggplot(dat_box, aes(x = Place, y = Value, color = Place)) +
  geom_jitter(width = 0.2, alpha = 0.7, size = 1.5) +
  facet_wrap(~ Variable, scales = "free_y", ncol = 5) +
  scale_color_manual(values = c("#1E88E5", "#156DBA", "#A25AE4", "#D81B60", "#429F4A")) +
  labs(x = "Region", y = NULL) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 8),
    strip.text = element_text(size = 8),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

box_comp

ggsave(filename = here("output/2_physicochemistryPCA", "boxplots_var3.png"),
       plot = box_comp, 
       width = 22, 
       height = 18, 
       units = "cm")

ggsave(filename = here("output/2_physicochemistryPCA", "boxplots_var3.svg"),
       plot = box_comp, 
       width = 22, 
       height = 18, 
       units = "cm")

#####################################################################################################################


#Subset to soil physicochem only, remove the variables for nice plots, and run PCA
dat_pc_var3 <- dat_all %>%
  select(all_of(var3)) %>%
  rename(
    "Annual sunlight" = SolarSum,
    "Terrain Roughness" = TRI,
    "DNA" = DNA_soil,
    "16S rRNA" = X16S,
    "Ca" = Ca.soluble,
    "Mg" = Mg.soluble,
    "K" = K.soluble,
    "P (sol)" = P.soluble,
    "P (Col)" = P.Colwell,
    "NO3-" = Nitrate.N, 
    "NH4+" = NH4.N, 
    "Na" = Na.ex.mg, 
    "Al" = Al.ex.mg, 
    "Total N" = N.tot)

soil_pca_var3 <- prcomp(dat_pc_var3, center = TRUE, scale. = TRUE)

#PCA plot of all variables used going forward
pca_plot_place_var3 <- fviz_pca_ind(soil_pca_var3,
             geom.ind = "point",
             habillage = dat_all$Place,
             palette = c("#1E88E5", "#156DBA", "#A25AE4", "#D81B60", "#429F4A"),
             addEllipses = TRUE,
             mean.point = FALSE,
             xlab = "PC1",
             ylab = "PC2",
             axes.linetype = "solid",
             legend.title = "Region",
             title = ""
             ) +
  scale_shape_manual(values = c(16, 15, 18, 17, 25)) +
  theme(panel.grid.minor = element_blank()) +
  theme(legend.position = c(0.05,0.65),
        legend.justification = c(0,0),
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.5, "cm")
        )

pca_plot_place_var3

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_var3_Place.svg"),
       plot = pca_plot_place_var3, 
       width = 12, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_var3_Place.png"),
       plot = pca_plot_place_var3, 
       width = 12, 
       height = 12, 
       units = "cm")

#Loadings plot with the variable subset.
loadings_plot_var3 <- fviz_pca_var(soil_pca_var3,
                                   col.var = "contrib",
                                   repel = TRUE,
                                   col.circle = "transparent",
                                   xlab = "PC1",
                                   ylab = "PC2", 
                                   legend.title = "Contribution",
                                   title = "") +
  scale_color_viridis_c(option = "viridis") +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = c(0.925,0.15),
        legend.justification.bottom = c(0,0)
  )

loadings_plot_var3

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_loadings_var3.svg"),
       plot = loadings_plot_var3, 
       width = 12, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_loadings_var3.png"),
       plot = loadings_plot_var3, 
       width = 12, 
       height = 12, 
       units = "cm")


#Biplot var3
soil_biplot_var3 <- fviz_pca_biplot(soil_pca_var3,
                                    geom.var = c("point", "text"),
                                    habillage = dat_all$Place,
                                    palette = c("#1E88E5", "#156DBA", "#A25AE4", "#D81B60", "#429F4A"),
                                    alpha.ind = 0.5,
                                    col.var = "black",
                                    repel = TRUE,
                                    addEllipses = TRUE,
                                    mean.point = FALSE,
                                    label = "var",
                                    title = "",
                                    legend.title = "Region") +
  scale_shape_manual(values = c(21, 22, 23, 24, 25)) 

soil_biplot_var3

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_biplot_var3.png"),
       plot = soil_biplot_var3, 
       width = 16, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_biplot_var3.svg"),
       plot = soil_biplot_var3, 
       width = 16, 
       height = 12, 
       units = "cm")


################################################################################################

#Subset var3 to just the top5 predictors of aerotrophy (TGO only) identified by the Random Forest analysis.
pc_RF_subset <- c("NH4.N", "Moisture", "Fe", "TOC", "DNA_soil", "X16S", "Mg.soluble", "Cu", "Elevation", "Nitrate.N", "pH", "Mn", "S", 
                  "P.soluble", "Si", "SolarSum", "B", "Slope", "K.soluble")


#Subset to variables in Top 5 predictors from continental RF for aerotrophy and Cfix only. 
dat_pc_rf <- dat_all %>%
  select(all_of(pc_RF_subset)) %>%
  rename(
    "NH4+" = NH4.N,
    "DNA" = DNA_soil,
    "16S rRNA copies" = X16S,
    "Mg" = Mg.soluble,
    "NO3-" = Nitrate.N,
    "Annual sunlight" = SolarSum,
    "P (soluble)" = P.soluble,
    "K" = K.soluble
  )

soil_pca_rf <- prcomp(dat_pc_rf, center = TRUE, scale. = TRUE)

#PCA plot of all variables shown as top 5 predictors for aerotrophy or carbon fixation at continental scale
pca_plot_place_rf <- fviz_pca_ind(soil_pca_rf,
                               geom.ind = "point",
                               habillage = dat_all$Place,
                               palette = c("#1E88E5", "#156DBA", "#A25AE4", "#D81B60", "#429F4A"),
                               addEllipses = TRUE,
                               mean.point = FALSE,
                               xlab = "PC1",
                               ylab = "PC2",
                               axes.linetype = "solid",
                               title = "",
                               legend.title = "Region") +
  scale_shape_manual(values = c(16, 15, 18, 17, 25)) +
  theme(panel.grid.minor = element_blank(),
        legend.position = c(0.8,0.7),
        legend.justification = c(0,0),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.5, "cm")
  )

pca_plot_place_rf

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_RF-results_Place.svg"),
       plot = pca_plot_place_rf, 
       width = 12, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_RF-results_Place.png"),
       plot = pca_plot_place_rf, 
       width = 12, 
       height = 12, 
       units = "cm")

#Loadings plot with the Random Forest-highlighted variables only
loadings_plot_rf <- fviz_pca_var(soil_pca_rf,
                                   col.var = "contrib",
                                   repel = TRUE,
                                   col.circle = "transparent",
                                   title = "",
                                   xlab = "PC1",
                                   ylab = "PC2", 
                                   legend.title = "Contribution") +
  scale_color_viridis_c(option = "viridis") +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = c(0.92,0.15),
        legend.justification.bottom = c(0.1,0.1))

loadings_plot_rf

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_loadings_RF-results.svg"),
       plot = loadings_plot_rf, 
       width = 12, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_loadings_RF-results.png"),
       plot = loadings_plot_rf, 
       width = 12, 
       height = 12, 
       units = "cm")

#Biplot
soil_biplot_rf <- fviz_pca_biplot(soil_pca_rf,
                                  geom.var = c("point", "text"),
                                  habillage = dat_all$Place,
                                  palette = c("#1E88E5", "#156DBA", "#A25AE4", "#D81B60", "#429F4A"),
                                  alpha.ind = 0.7,
                                  repel = TRUE,
                                  addEllipses = TRUE,
                                  col.var = "black",
                                  mean.point = FALSE,
                                  label = "var",
                                  title = "",
                                  legend.title = "Region",
                                  axes.linetype = "solid") +
  scale_shape_manual(values = c(21, 22, 23, 24, 25)) + 
  #coord_cartesian(ylim = c(-5,5)) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = c(0.75,0.7),
    legend.justification = c(0,0),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.5, "cm")
  )

soil_biplot_rf

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_biplot_RF-results.png"),
       plot = soil_biplot_rf, 
       width = 14, 
       height = 14, 
       units = "cm")

ggsave(filename = here("output/2_physicochemistryPCA", "PCA_biplot_RF-results.svg"),
       plot = soil_biplot_rf, 
       width = 14, 
       height = 12, 
       units = "cm")

library(here)
library(tidyverse)
library(randomForest)
library(randomForestExplainer)
library(tidytext)
library(scales) 
library(svglite)

#Import the dataset
dat_all <- read.csv(here("data", "input.csv")) %>%
  mutate(Site = as.character(Site),
         H2.rate.20 = as.double(H2.rate.20)) %>%
  filter(Site != "NA")

#Set up variable/functional groups
sample_dat <- c("Sample", "Region", "Site", "Replicate", "Place", "Coastal")

TGO_rates <- dat_all %>%
  select(contains(".rate.")) %>% 
  names()

Cfix <- dat_all %>%
  select(contains("Cfix.")) %>%
  select(-Cfix.assay) %>%
  names()

#Revised variable list, after removing those with over half below LOD, and the sparsely distributed Latitude (better captured by Elevation anyway). 
var3 <- c("Elevation", "Slope", "SolarSum", "TRI",  "Moisture", "X16S", "Ca.soluble", "Mg.soluble", "K.soluble", "P.soluble", "P.Colwell", "Nitrate.N", "NH4.N", "S", "pH", "Na.ex.mg", "Al.ex.mg", "Mn", "Fe", "Cu", "B", "Si", "N.tot", "TOC")

#Make nice variable labels for the plot
var3_labels <- c(
  "X16S"       = "16S rRNA genes",
  "SolarSum"   = "Solar irradiation",
  "Al.ex.mg"   = "Al",
  "B"          = "B",
  "Ca.soluble" = "Ca",
  "K.soluble"  = "K",
  "Mg.soluble" = "Mg",
  "Na.ex.mg"   = "Na",
  "NH4.N"      = "NH4+",
  "Nitrate.N"  = "NO3-",
  "P.soluble"  = "Soluble P",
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


#####################################################################################################################

#RANDOM FOREST ANALYSIS

# Convert rates to log10(x + [mininum non-zero value]/2)
dat_scaled <- dat_all %>%
  select(all_of(c(sample_dat, TGO_rates, var3))) %>%
  mutate(
    across(all_of(TGO_rates), ~ log10(.x + min(.x[.x > 0], na.rm = TRUE) / 2))
  )

#Create empty lists to store the variables for each gas/temp combination and model summaries
rf_results <- list()
rf_summary <- list()

# Loop through RF for all 6 gas/temp combos
for (gas_temp in TGO_rates) {
  
  message(paste("\n--- Growing Random Forest for:", gas_temp, "---"))
  
  # Subset data and drop NAs
  rf_dat <- dat_scaled %>%
    select(all_of(c(gas_temp, var3))) %>%
    na.omit()
  
  rf_formula <- as.formula(paste(gas_temp, "~ ."))
  
  set.seed(123)
  rf_model <- randomForest(rf_formula, data = rf_dat, ntree = 1000, importance = TRUE)
  
  #Save overall model fit metrics
  final_mse <- tail(rf_model$mse, 1)
  final_var_exp <- tail(rf_model$rsq, 1) * 100
  
  rf_summary[[gas_temp]] <- data.frame(
    Model = gas_temp,
    n = nrow(rf_dat),
    mtry = rf_model$mtry,
    MSE = final_mse,
    RMSE = sqrt(final_mse),
    Var_Explained_Pct = round(final_var_exp, 2)
  )
  
  #Extract Variable Importance
  var_imp <- importance(rf_model)
  rf_imp_df <- data.frame(
    Model = gas_temp,
    Variable = rownames(var_imp),
    IncMSE = var_imp[, "%IncMSE"]
  ) %>%
    arrange(desc(IncMSE))
  
  rf_results[[gas_temp]] <- rf_imp_df
}

#Combine results into dfs
rf_results <- bind_rows(rf_results)
rf_summary <- bind_rows(rf_summary)

#View the side-by-side model fit summary
print(rf_summary)

#Export tables
write.csv(rf_results, here("output/5-1_Drivers_TGO_Continent", "RF_TGO_Continent.csv"), row.names = FALSE)
write.csv(rf_summary, here("output/5-1_Drivers_TGO_Continent", "RF_TGO_Continent_ModelFit.csv"), row.names = FALSE)



####################################################################################################################

#Random forest visualisation

#Define strip labels (must be in the exact 2x3 grid order)
model_labels <- c(
  "H2.rate.4"   = "bold('4' * degree * 'C ' * H[2])",
  "CO.rate.4"   = "bold('4' * degree * 'C CO')",
  "CH4.rate.4"  = "bold('4' * degree * 'C ' * CH[4])",
  "H2.rate.20"  = "bold('-20' * degree * 'C ' * H[2])",
  "CO.rate.20"  = "bold('-20' * degree * 'C CO')",
  "CH4.rate.20" = "bold('-20' * degree * 'C ' * CH[4])"
)

#Get data in nice shape
rf_plot_data <- rf_results %>%
  mutate(
    Gas = case_when(
      grepl("H2", Model) ~ "H2",
      grepl("CO", Model) ~ "CO",
      grepl("CH4", Model) ~ "CH4",
      TRUE ~ "Other"
    ),
    Temp = case_when(
      grepl("20", Model) ~ "-20°C",
      grepl("4", Model) ~ "4°C",
      TRUE ~ "Other"
      )
    ) %>%
  mutate(
    Gas = factor(Gas, levels = c("H2", "CO", "CH4")),
    Temp = factor(Temp, levels = c("4°C", "-20°C")),
  ) %>%
  group_by(Model) %>%
  slice_max(order_by = IncMSE, n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    Variable_label = unname(var3_labels[Variable]),
    Model = factor(Model, levels = names(model_labels))
  )

rf_continent_plot <- ggplot(rf_plot_data, aes(x = reorder_within(Variable_label, IncMSE, Model),
                                              y = IncMSE,
                                              fill = Gas)) +
  geom_col(show.legend = FALSE) +
  coord_flip() +
  facet_wrap(
    ~ Model,
    scales = "free_y",
    ncol = 3,
    labeller = as_labeller(model_labels, label_parsed)
  ) +
  scale_x_reordered() +
  scale_fill_manual(values = c("H2" = "#EC9646", "CO" = "#C07272", "CH4" = "#8C6293")) +
  labs(x = "Predictor Variable",
       y = "% Increase in MSE") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 12),
    strip.background = element_rect(fill = "white"),
    axis.text.y = element_text(size = 9),
    panel.grid = element_blank()
  )

rf_continent_plot

ggsave(filename = here("output/5-1_Drivers_TGO_Continent", "RF_TGO_Continent_Top5.png"),
       plot = rf_continent_plot, 
       width = 18, 
       height = 12, 
       units = "cm")

ggsave(filename = here("output/5-1_Drivers_TGO_Continent", "RF_TGO_Continent_Top5.svg"),
       plot = rf_continent_plot, 
       width = 18, 
       height = 12, 
       units = "cm")


####################################################################################################

#Make scatterplots of the top 5 predictor variables against TGO 4C, log10-transforming relevant variables

# Define the subset of variables to log10 transform
vars_to_log <- c("X16S", "Nitrate.N", "NH4.N", "TOC", "Ca.soluble", "S", "Mg.soluble", "Na.ex.mg", "B", "Fe", "K.soluble", "Elevation")

# Get data in right shape for facet grid.
top5_tgo_4C_logged <- rf_plot_data %>%
  filter(Temp == "4°C") %>%
  group_by(Gas) %>%
  arrange(desc(IncMSE), .by_group = TRUE) %>%
  mutate(
    Rank = row_number(),
    # Dynamically append "log10()" to the label if the variable is in the logged subset
    Display_Var = ifelse(Variable %in% vars_to_log, paste0("log10(", Variable, ")"), Variable),
    Facet_Title = paste0("#", Rank, ": ", Display_Var, " | +", round(IncMSE, 1), "% MSE")
  ) %>%
  ungroup()

grid_order_tgo <- top5_tgo_4C_logged %>%
  arrange(Rank, Gas) %>%
  pull(Facet_Title)

# Prep data to plot
scatter_tgo_data_logged <- dat_all %>%
  mutate(across(any_of(vars_to_log), log10)) %>%
  pivot_longer(
    cols = all_of(TGO_rates),
    names_to = "Model",
    values_to = "Rate"
  ) %>%
  pivot_longer(
    cols = all_of(var3),
    names_to = "Variable",
    values_to = "Predictor_Value"
  ) %>%
  inner_join(top5_tgo_4C_logged, by = c("Model", "Variable")) %>%
  drop_na(Rate, Predictor_Value) %>%
  filter(Rate > 0) %>%
  filter(!is.infinite(Predictor_Value)) %>%
  mutate(
    Facet_Title = factor(Facet_Title, levels = grid_order_tgo)
  ) 

# Plot with linear regression trendlines
tgo_continent_scatterplots_logged <- ggplot(scatter_tgo_data_logged, 
                                            aes(x = Predictor_Value, y = Rate, color = Gas)) +
  geom_point(alpha = 0.7, size = 2, show.legend = FALSE) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.15, linewidth = 0.8, show.legend = FALSE) +
  # geom_label block removed entirely
  scale_color_manual(values = c(
    "H2"  = "#EC9646", 
    "CO"  = "#C07272", 
    "CH4" = "#8C6293"
  )) +
  scale_y_log10(
    labels = trans_format("log10", math_format(10^.x))
  ) +
  facet_wrap(~ Facet_Title, scales = "free", ncol = 3) +
  labs(
    x = "Predictor Value (Independent Variable Scale)",
    y = expression("Trace gas oxidation rate (nmol g"[dw]^{-1}*" h"^{-1}*")")
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold", size = 9),
    strip.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 8, angle = 25, hjust = 1),
    axis.text.y = element_text(size = 8)
  )

tgo_continent_scatterplots_logged

ggsave(
  filename = here("output/5-1_Drivers_TGO_Continent", "RF_TGO_4C_Top5_Scatterplots_logged.png"),
  plot = tgo_continent_scatterplots_logged, 
  width = 24, 
  height = 28, 
  units = "cm",
  dpi = 300
)
ggsave(
  filename = here("output/5-1_Drivers_TGO_Continent", "RF_TGO_4C_Top5_Scatterplots_logged.svg"),
  plot = tgo_continent_scatterplots_logged, 
  width = 24, 
  height = 28, 
  units = "cm",
  dpi = 300
)

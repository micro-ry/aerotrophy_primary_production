library(here)
library(tidyverse)
library(randomForest)
library(tidytext)
library(scales) 
library(svglite)

#Import the dataset
dat_all <- read.csv(here("data", "input.csv"))

#Set up variable/functional groups
sample_dat <- c("Sample", "Region", "Site", "Replicate", "Place", "Coastal")
  
#Clean data for C fix analysis. Removing DML-25 because it was absurdly high and I don't trust it. 
datC <- dat_all %>%
  mutate(Site = as.character(Site)) %>%
  filter(Cfix.assay == "Y") %>%
  select(-Cfix.assay) %>%
  select(-(contains(".rate."))) %>%
  filter(Sample != "DML-25-A-z") %>%
  mutate(Cfix.photo.4 = Cfix.light.4 - Cfix.dark.4,
         Cfix.photo.20 = Cfix.light.20 - Cfix.dark.20,
         Cfix.photo.4 = ifelse(Cfix.light.4 < 0, 0, Cfix.light.4),
         Cfix.photo.20 = ifelse(Cfix.light.20 < 0, 0, Cfix.light.20),
         (across(contains("Cfix."), ~ .x * 2))
  )

#Just get 4°C column headers
Cfix_rates <- c("Cfix.dark.4", "Cfix.darkH2.4", "Cfix.light.4", "Cfix.photo.4")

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

# Convert rates to log10(x + [minimum non-zero value]/2)
dat_scaled <- datC %>%
  select(all_of(c(sample_dat, Cfix_rates, var3))) %>%
  mutate(
    across(all_of(Cfix_rates), ~ log10(.x + min(.x[.x > 0], na.rm = TRUE) / 2))
  )

# Create empty lists to store variable importance and model summaries
rf_results <- list()
rf_summary <- list()

# Loop through RF for all 3 Cfix conditions (dark, darkH2, light)
for (cond in Cfix_rates) {
  
  message(paste("\n--- Growing Random Forest for:", cond, "---"))
  
  # Subset data to each condition + covariates and drop NAs
  rf_dat <- dat_scaled %>%
    select(all_of(c(cond, var3))) %>%
    na.omit()
  
  rf_formula <- as.formula(paste(cond, "~ ."))
  
  set.seed(123)
  rf_model <- randomForest(rf_formula, data = rf_dat, ntree = 1000, importance = TRUE)
  
  # Save overall model fit metrics
  final_mse <- tail(rf_model$mse, 1)
  final_var_exp <- tail(rf_model$rsq, 1) * 100
  
  rf_summary[[cond]] <- data.frame(
    Model = cond,
    n = nrow(rf_dat),
    mtry = rf_model$mtry,
    MSE = final_mse,
    RMSE = sqrt(final_mse),
    Var_Explained_Pct = round(final_var_exp, 2)
  )
  
  # Extract Variable Importance
  var_imp <- importance(rf_model)
  rf_imp_df <- data.frame(
    Model = cond,
    Variable = rownames(var_imp),
    IncMSE = var_imp[, "%IncMSE"]
  ) %>%
    arrange(desc(IncMSE))
  
  rf_results[[cond]] <- rf_imp_df
}

# Combine results into dfs
rf_results <- bind_rows(rf_results)
rf_summary <- bind_rows(rf_summary)

# View the side-by-side model fit summary
print(rf_summary)

# Export tables (renamed so they don't overwrite your TGO files)
write.csv(rf_results, here("output/6-1_Drivers_Cfix_Continent", "RF_Cfix_Continent.csv"), row.names = FALSE)
write.csv(rf_summary, here("output/6-1_Drivers_Cfix_Continent", "RF_Cfix_Continent_ModelFit.csv"), row.names = FALSE)

####################################################################################################################

#Random Forest plotting (Dark+H2 only, as it's the only treatment with any predictive power in the random forest analysis)

rf_plot_data <- rf_results %>%
  filter(Model == "Cfix.darkH2.4") %>%
  slice_max(order_by = IncMSE, n = 5, with_ties = FALSE)

rf_continent_plot <- ggplot(rf_plot_data, aes(x = reorder(Variable, IncMSE), y = IncMSE)) +
  geom_col(fill = "#E88121") +
  coord_flip() +
  scale_x_discrete(labels = var3_labels) +
  labs(
    x = "Predictor Variable",
    y = "% Increase in MSE"
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 9),
    panel.grid = element_blank()
  )

rf_continent_plot

ggsave(
  filename = here("output/6-1_Drivers_Cfix_Continent", "RF_Cfix_Continent_DarkH2_Top5.png"),
  plot = rf_continent_plot, 
  width = 10, 
  height = 6, 
  units = "cm"
)

ggsave(
  filename = here("output/6-1_Drivers_Cfix_Continent", "RF_Cfix_Continent_DarkH2_Top5.svg"),
  plot = rf_continent_plot, 
  width = 10, 
  height = 6, 
  units = "cm"
)

#####################################################################################################################

#Log10-transforming specific variables for Dark+H2 scatterplots
vars_to_log <- c("Mg.soluble", "Fe","P.Colwell","Na.ex.mg")

#Rank the top 5 variables for Dark+H2 and make panel headers
top5_ranked_log <- rf_plot_data %>%
  arrange(desc(IncMSE)) %>%
  mutate(
    Rank = row_number(),
    Clean_Var = recode(Variable, !!!var3_labels),
    Display_Var = ifelse(Variable %in% vars_to_log, paste0("log10(", Clean_Var, ")"), Clean_Var),
    Facet_Title = paste0("#", Rank, ": ", Display_Var, " | +", round(IncMSE, 1), "% MSE")
  )

#Prep data for scatterplot (Dark+H2 only)
scatter_data_log <- datC %>%
  mutate(across(any_of(vars_to_log), log10)) %>%
  select(all_of(c(sample_dat, "Cfix.darkH2.4", var3))) %>%
  rename(Rate = Cfix.darkH2.4) %>%
  pivot_longer(
    cols = all_of(var3),
    names_to = "Variable",
    values_to = "Predictor_Value"
  ) %>%
  inner_join(top5_ranked_log, by = "Variable") %>%
  mutate(
    Facet_Title = factor(Facet_Title, levels = top5_ranked_log$Facet_Title)
  )

#Plot + linear trendline
rf_continent_scatterplots_logged <- ggplot(scatter_data_log, aes(x = Predictor_Value, y = Rate)) +
  geom_point(color = "#EC9646", alpha = 0.7, size = 2) +
  geom_smooth(method = "lm", color = "#EC9646", se = TRUE, alpha = 0.15, linewidth = 0.8) +
  scale_y_log10(
    labels = trans_format("log10", math_format(10^.x))
  ) +
  facet_wrap(~ Facet_Title, scales = "free_x", ncol = 1) +
  labs(
    x = "Predictor Value \n (independent variable scale)",
    y = expression("Carbon assimilated (pmol g"[dw]^{-1}*" day"^{-1}*")")
  ) +
  theme_classic() +
  theme(
    strip.text = element_text(size = 8),
    strip.background = element_rect(fill = "white"),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8),
    axis.title.x = element_text(size = 8)
  )

rf_continent_scatterplots_logged

ggsave(
  filename = here("output/6-1_Drivers_Cfix_Continent", "RF_Cfix_Continent_DarkH2_Top5_Scatterplots_Log10.svg"),
  plot = rf_continent_scatterplots_logged, 
  width = 6, 
  height = 18, 
  units = "cm",
  dpi = 300
)

library(here)
library(tidyverse)

#ANTARCTIC PENINSULA

#Import summary data
dat_AP <- read_csv(here("data/soil_temp_records", "soil_temp_sum_Peninsula.csv"), show_col_types = FALSE) %>%
  rename(
    Depth_cm = `Depth (cm)`,
    Temp_C   = `Temperature`
  ) %>%
  mutate(
    Date  = dmy(Date),
    Year  = year(Date),
    Month = month(Date, label = TRUE, abbr = TRUE) # Jan, Feb, Mar, ...
  )

#Aggregate hourly readings into daily mean temperatures per site
daily_temps_AP <- dat_AP %>%
  group_by(Place, Year, Month, Date) %>%
  summarise(
    daily_mean_temp = mean(Temp_C, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    in_neg20_range = between(daily_mean_temp, -25, -15), # -20 ± 5 °C
    in_pos4_range  = between(daily_mean_temp, -1, 9)     #   4 ± 5 °C
  )

#Count qualifying days per site and year
yearly_counts_AP <- daily_temps_AP %>%
  group_by(Place, Year) %>%
  summarise(
    days_recorded = n(),
    days_neg20    = sum(in_neg20_range, na.rm = TRUE),
    days_pos4     = sum(in_pos4_range, na.rm = TRUE),
    .groups = "drop"
  )

#Average days per year by site
site_averages_AP <- yearly_counts_AP %>%
  group_by(Place) %>%
  summarise(
    avg_days_neg20 = mean(days_neg20),
    avg_days_pos4  = mean(days_pos4),
    ann_days_neg20 = (sum(days_neg20) / sum(days_recorded)) * 365.25,
    ann_days_pos4  = (sum(days_pos4)  / sum(days_recorded)) * 365.25,
    .groups = "drop"
  )

print(site_averages_AP)

#Overall average across all sites
overall_average_AP <- site_averages_AP %>%
  summarise(
    overall_avg_neg20 = mean(avg_days_neg20),
    overall_avg_pos4  = mean(avg_days_pos4),
    overall_ann_neg20 = mean(ann_days_neg20),
    overall_ann_pos4  = mean(ann_days_pos4)
  )

print(overall_average_AP)

#Monthly average, min, and max (Jan–Dec) BY SITE
monthly_by_site_AP <- dat_AP %>%
  group_by(Place, Month) %>%
  summarise(
    avg_temp = mean(Temp_C, na.rm = TRUE),
    min_temp = min(Temp_C, na.rm = TRUE),
    max_temp = max(Temp_C, na.rm = TRUE),
    .groups = "drop"
  )

print(monthly_by_site_AP, n = Inf)

#Monthly average, min, and max (Jan–Dec) OVERALL across all sites
monthly_overall_AP <- daily_temps_AP %>%
  group_by(Month) %>%
  summarise(
    avg_temp = mean(daily_mean_temp, na.rm = TRUE),
    min_temp = min(daily_mean_temp, na.rm = TRUE),
    max_temp = max(daily_mean_temp, na.rm = TRUE),
    .groups = "drop"
  )

print(monthly_overall_AP)


################################################################################


#MCMURDO DRY VALLEYS 

#Import data
dat_MDV <- read_csv(here("data/soil_temp_records", "soil_temp_sum_MDV.csv"), show_col_types = FALSE) %>%
  rename(
    Depth_cm = `Depth (cm)`,
    Temp_C   = `Temperature`
  ) %>%
  mutate(
    Date  = dmy(Date),
    Year  = year(Date),
    Month = month(Date, label = TRUE, abbr = TRUE) # Jan, Feb, Mar, ...
  )

#Aggregate hourly readings into daily mean temperatures per site
daily_temps_MDV <- dat_MDV %>%
  group_by(Place, Year, Month, Date) %>%
  summarise(
    daily_mean_temp = mean(Temp_C, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    in_neg20_range = between(daily_mean_temp, -25, -15), # -20 ± 5 °C
    in_pos4_range  = between(daily_mean_temp, -1, 9)     #   4 ± 5 °C
  )

#Count qualifying days per site and year
yearly_counts_MDV <- daily_temps_MDV %>%
  group_by(Place, Year) %>%
  summarise(
    days_recorded = n(),
    days_neg20    = sum(in_neg20_range, na.rm = TRUE),
    days_pos4     = sum(in_pos4_range, na.rm = TRUE),
    .groups = "drop"
  )

#Average days per year by site
site_averages_MDV <- yearly_counts_MDV %>%
  group_by(Place) %>%
  summarise(
    avg_days_neg20 = mean(days_neg20),
    avg_days_pos4  = mean(days_pos4),
    ann_days_neg20 = (sum(days_neg20) / sum(days_recorded)) * 365.25,
    ann_days_pos4  = (sum(days_pos4)  / sum(days_recorded)) * 365.25,
    .groups = "drop"
  )

print(site_averages_MDV)

#Overall average across all four sites
overall_average_MDV <- site_averages_MDV %>%
  summarise(
    overall_avg_neg20 = mean(avg_days_neg20),
    overall_avg_pos4  = mean(avg_days_pos4),
    overall_ann_neg20 = mean(ann_days_neg20),
    overall_ann_pos4  = mean(ann_days_pos4)
  )

print(overall_average_MDV)

#Monthly average, min, and max (Jan–Dec) BY SITE
monthly_by_site_MDV <- dat_MDV %>%
  group_by(Place, Month) %>%
  summarise(
    avg_temp = mean(Temp_C, na.rm = TRUE),
    min_temp = min(Temp_C, na.rm = TRUE),
    max_temp = max(Temp_C, na.rm = TRUE),
    .groups = "drop"
  )

print(monthly_by_site_MDV, n = Inf)

#Monthly average, min, and max (Jan–Dec) OVERALL across all sites
monthly_overall_MDV <- dat_MDV %>%
  group_by(Month) %>%
  summarise(
    avg_temp = mean(Temp_C, na.rm = TRUE),
    min_temp = min(Temp_C, na.rm = TRUE),
    max_temp = max(Temp_C, na.rm = TRUE),
    .groups = "drop"
  )

print(monthly_overall_MDV)


########################################################################################################


#LARSEMANN HILLS

#Import summary data
dat_LH <- read_csv(here("data/soil_temp_records", "soil_temp_sum_East.csv"), show_col_types = FALSE) %>%
  rename(
    Depth_cm = `Depth (cm)`,
    Temp_C   = `Temperature`
  ) %>%
  mutate(
    Date  = dmy(Date),
    Year  = year(Date),
    Month = month(Date, label = TRUE, abbr = TRUE) # Jan, Feb, Mar, ...
  )

#Aggregate hourly readings into daily mean temperatures per site
daily_temps_LH <- dat_LH %>%
  group_by(Place, Year, Month, Date) %>%
  summarise(
    daily_mean_temp = mean(Temp_C, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    in_neg20_range = between(daily_mean_temp, -25, -15), # -20 ± 5 °C
    in_pos4_range  = between(daily_mean_temp, -1, 9)     #   4 ± 5 °C
  )

#Count qualifying days per site and year
yearly_counts_LH <- daily_temps_LH %>%
  group_by(Place, Year) %>%
  summarise(
    days_recorded = n(),
    days_neg20    = sum(in_neg20_range, na.rm = TRUE),
    days_pos4     = sum(in_pos4_range, na.rm = TRUE),
    .groups = "drop"
  )

#Average days per year by site
site_averages_LH <- yearly_counts_LH %>%
  filter(days_recorded >= 300) %>%
  group_by(Place) %>%
  summarise(
    avg_days_neg20 = mean(days_neg20),
    avg_days_pos4  = mean(days_pos4),
    ann_days_neg20 = (sum(days_neg20) / sum(days_recorded)) * 365.25,
    ann_days_pos4  = (sum(days_pos4)  / sum(days_recorded)) * 365.25,
    .groups = "drop"
  )

print(site_averages_LH)

#Overall average across all sites
overall_average_LH <- site_averages_LH %>%
  summarise(
    overall_avg_neg20 = mean(avg_days_neg20),
    overall_avg_pos4  = mean(avg_days_pos4),
    overall_ann_neg20 = mean(ann_days_neg20),
    overall_ann_pos4  = mean(ann_days_pos4)
  )

print(overall_average_LH)

#Monthly average, min, and max (Jan–Dec) BY SITE
monthly_by_site_LH <- dat_LH %>%
  group_by(Place, Month) %>%
  summarise(
    avg_temp = mean(Temp_C, na.rm = TRUE),
    min_temp = min(Temp_C, na.rm = TRUE),
    max_temp = max(Temp_C, na.rm = TRUE),
    .groups = "drop"
  )

print(monthly_by_site_LH, n = Inf)

#Monthly average, min, and max (Jan–Dec) OVERALL across all sites
monthly_overall_LH <- daily_temps_LH %>%
  group_by(Month) %>%
  summarise(
    avg_temp = mean(daily_mean_temp, na.rm = TRUE),
    min_temp = min(daily_mean_temp, na.rm = TRUE),
    max_temp = max(daily_mean_temp, na.rm = TRUE),
    .groups = "drop"
  )

print(monthly_overall_LH)



########################################################################################################

#GRAPH FOR OVERALL VISUALISATION

#Combine daily data from both regions and assign Austral seasons
combined_daily <- bind_rows(
  daily_temps_AP  %>% mutate(Region = "Antarctic Peninsula"),
  daily_temps_MDV %>% mutate(Region = "McMurdo Dry Valleys"),
  daily_temps_LH %>% mutate(Region = "Larsemann Hills")
  
) %>%
  mutate(
    Season = case_when(
      Month %in% c("Dec", "Jan", "Feb") ~ "Summer (DJF)",
      Month %in% c("Mar", "Apr", "May", "Sep", "Oct", "Nov") ~ "Spring/Autumn (MAM, SON)",
      Month %in% c("Jun", "Jul", "Aug") ~ "Winter (JJA)"
    ),
    Season = factor(
      Season,
      levels = c("Summer (DJF)", "Spring/Autumn (MAM, SON)", "Winter (JJA)")
    )
  )

#Seasonal summary stats + how well 4 °C and -20 °C fit
seasonal_assessment <- combined_daily %>%
  group_by(Region, Season) %>%
  summarise(
    mean_temp       = mean(daily_mean_temp, na.rm = TRUE),
    median_temp     = median(daily_mean_temp, na.rm = TRUE),
    q25             = quantile(daily_mean_temp, 0.25, na.rm = TRUE),
    q75             = quantile(daily_mean_temp, 0.75, na.rm = TRUE),
    pct_in_pos4     = mean(between(daily_mean_temp, -1, 9), na.rm = TRUE) * 100,
    pct_in_neg20    = mean(between(daily_mean_temp, -25, -15), na.rm = TRUE) * 100,
    #Percentile rank of the target temperatures within each season
    pctile_of_4C    = ecdf(daily_mean_temp)(4) * 100,
    pctile_of_neg20 = ecdf(daily_mean_temp)(-20) * 100,
    .groups = "drop"
  )

print(seasonal_assessment)

#Visualise seasonal distributions against 4 and -20 ± 5°C
combo_plot <- combined_daily %>%
  filter(is.finite(daily_mean_temp)) %>%
  mutate(Place = fct_reorder(Place, as.numeric(factor(Region)), .desc = TRUE)) %>%
  ggplot(aes(x = daily_mean_temp, y = Place, fill = Season)) +
  geom_boxplot(alpha = 0.75, outlier.size = 0.6) +
  geom_vline(xintercept = c(-20, 4), linetype = "dashed", colour = "red", linewidth = 0.7) +
  annotate("rect", xmin = -25, xmax = -15, ymin = -Inf, ymax = Inf, alpha = 0.1, fill = "blue") +
  annotate("rect", xmin = -1,  xmax = 9,   ymin = -Inf, ymax = Inf, alpha = 0.1, fill = "orange") +
  scale_fill_manual(values = c(
    "Summer (DJF)"             = "#E69F00",
    "Spring/Autumn (MAM, SON)" = "#009E73",
    "Winter (JJA)"             = "#56B4E9"
  )) +
  labs(
    x = "Daily Mean Soil Temperature (°C)",
    y = NULL
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom"
  )

combo_plot

ggsave(filename = here("output/10_soil_temps", "seasonal_mean_daily_soil_temps.png"),
       plot = combo_plot, 
       width = 16, 
       height = 18, 
       units = "cm")

#Plot Population and climate data 
library(dplyr)
climate <- read.csv("anal/butterfly_project_anal/data/env/Jomala.csv",
                    header = TRUE, 
                    check.names = FALSE)
head(climate)
climate_daily <- read.csv("anal/butterfly_project_anal/data/env/Jomala_daily.csv",
                          header = TRUE, 
                          check.names = FALSE)

pop=read.csv("anal/butterfly_project_anal/data/env/Cinxia_abund_2000-2023.csv")



climate_daily <- climate_daily %>%
  dplyr::rename(
    Max_Temp = `Maximum temperature [°C]`,
    Min_Temp = `Minimum temperature [°C]`
  )
head(climate_daily)
df_dtr <- climate_daily %>%
  group_by(Year) %>%
  summarise(
    DTR_Annual = mean(Max_Temp - Min_Temp, na.rm = TRUE),
    DTR_larva_period = mean((Max_Temp - Min_Temp)[Month %in% 6:8], na.rm = TRUE)
  ) %>%
  ungroup()

colnames(climate) <- c("Station", "Year", "Month", "Day", "LocalTime", "Temp", "Precip")
climate$Temp   <- as.numeric(climate$Temp)
climate$Precip <- as.numeric(climate$Precip)
climate$Month  <- as.integer(climate$Month)
climate$Year   <- as.integer(climate$Year)

df_month <- climate %>%
  group_by(Year) %>%
  summarise(
    Temp_Annual = mean(Temp, na.rm = TRUE),
    Precip_Annual = mean(Precip, na.rm = TRUE),
    Precip_larva_period = mean(Precip[Month %in% 6:8], na.rm = TRUE),
    Temp_larva_period = mean(Temp[Month %in% 6:8], na.rm = TRUE)
  ) %>%
  ungroup()

df_summary <- df_month %>%
  left_join(df_dtr, by = "Year")
climate_df <- df_summary %>%
  left_join(pop, by = c("Year" = "year"))%>%dplyr::select(-measure)


head(climate_df)




library(dplyr)
library(ggplot2)
library(tidyr)

# Prepare data for plotting


# Prepare data for plotting
df_plot <- climate_df %>%
  dplyr::select(Year, Temp_Annual, Temp_larva_period, Precip_larva_period,population_size) %>%
  pivot_longer(cols = -Year, 
               names_to = "Variable", 
               values_to = "Value") %>%
  mutate(Variable = factor(Variable, 
                           levels = c("Temp_Annual", "Temp_larva_period","Precip_larva_period","population_size"),
                           labels = c("Annual Temperature (°C)", "Larval period temperature (°C)",
                                      "Larva Period Precipitation (mm)",
                                      "Population Size")))
library(patchwork)  # or library(gridExtra)

# Split data by variable
df_tempannual <- df_plot %>% filter(Variable == "Annual Temperature (°C)")
df_templarval <- df_plot %>% filter(Variable == "Larval period temperature (°C)")
df_precip <- df_plot %>% filter(Variable == "Larva Period Precipitation (mm)")
df_pop <- df_plot %>% filter(Variable == "Population Size")
# Calculate means
mean_tempannual <- mean(df_tempannual$Value, na.rm = TRUE)
mean_templarval <- mean(df_templarval$Value, na.rm = TRUE)
mean_precip <- mean(df_precip$Value, na.rm = TRUE)
mean_pop <- mean(climate_df$population_size, na.rm = TRUE)

# Plot 1: Temperature
p1 <- ggplot(df_tempannual, aes(x = Year, y = Value)) +
  geom_line(linewidth = 1, color = "black") +
  geom_point(size = 4, color = "#FCAE91")  +
  geom_hline(yintercept = mean_tempannual, color = "black", linetype = "dotted", linewidth = 0.8) +
  geom_vline(xintercept = 2018, color = "red", linetype = "solid", linewidth = 0.8) +
  labs(y = "Annual Temperature (°C)") +
  theme_minimal() +
  theme(
    axis.title.x = element_blank(),
    axis.line = element_line(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


p2 <- ggplot(df_templarval, aes(x = Year, y = Value)) +
  geom_line(linewidth = 1, color = "black") +
  geom_point(size = 4, color = "#FCAE91")  +
  geom_hline(yintercept = mean_templarval, color = "black", linetype = "dotted", linewidth = 0.8) +
  geom_vline(xintercept = 2018, color = "red", linetype = "solid", linewidth = 0.8) +
  labs(y = "Annual Temperature (°C)") +
  theme_minimal() +
  theme(
    axis.title.x = element_blank(),
    axis.line = element_line(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


# Plot 2: Precipitation
p3 <- ggplot(df_precip, aes(x = Year, y = Value)) +
  geom_line(linewidth = 1, color = "black") +
  geom_point(size = 4, color = "#FCAE91")  +
  geom_hline(yintercept = mean_precip, color = "black", linetype = "dotted", linewidth = 0.8) +
  geom_vline(xintercept = 2018, color = "red", linetype = "solid", linewidth = 0.8) +
  labs(y = "Larva Period Precipitation (mm)") +
  theme_minimal() +
  theme(
    axis.title.x = element_blank(),
    axis.line = element_line(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p4 <- ggplot(df_pop, aes(x = Year, y = Value))  +
  geom_line(linewidth = 1, color = "black") +
  geom_point(size = 4, color = "#FCAE91") +
  geom_hline(yintercept = mean_pop, color = "black", linetype = "dotted", linewidth = 0.8) +
  geom_vline(xintercept = 2018, color = "red", linetype = "solid", linewidth = 0.8) +
  labs(y = "Population Size") +
  theme_minimal() +
  theme(
    axis.title.x = element_blank(),
    axis.line = element_line(color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# Combine plots
plot1 <- p1 / p2/p3/p4

# Display
plot1

plotting_dir <- "anal/butterfly_project_anal/fig_plotting/V4"

ggsave(
  filename = paste0(plotting_dir, "/Fig1_climate.pdf"),
  plot = plot1, 
  width = 9, height = 9, units = "in", dpi = 300
)





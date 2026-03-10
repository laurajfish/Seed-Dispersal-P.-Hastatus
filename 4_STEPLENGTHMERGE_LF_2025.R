library(dplyr)
library(ggplot2)
library(fitdistrplus)
library(mixtools)
library(sf)
library(mapview)
library(geosphere)

# Load Data
load("C:/Users/Laura/Desktop/Hastatus/Analysis/inbound_commute.RData")
load("C:/Users/Laura/Desktop/Hastatus/Analysis/Cluster_All.RData")

# Filter out NAs as there is no individual_id
inbound_commute <- inbound_commute %>%
  filter(!is.na(BatDay))

# Define the cave coordinates and cluster IDs
cave_info <- data.frame(
  cave = c("lagruta", "ajcave", "muddycave"),
  cluster = c(10, 11, 12),
  location_lat = c(9.396448, 9.440312, 9.387233),
  location_long = c(-82.271541, -82.274955, -82.264753)
)

# Merge inbound_commute with cave_info based on the "cave" column
inbound_commute <- left_join(inbound_commute, cave_info, by = "cave")

# Replace location_lat and location_long in inbound_commute with cave coordinates
inbound_commute$location_lat <- inbound_commute$location_lat.y
inbound_commute$location_long <- inbound_commute$location_long.y
print(inbound_commute$cluster)

# List columns in each data frame
inbound_cols <- names(inbound_commute)
cluster_cols <- names(cluster_all)

# Find common columns
common_cols <- intersect(inbound_cols, cluster_cols)
print(common_cols)

# Check data types
sapply(inbound_commute[, common_cols], class)
sapply(cluster_all[, common_cols], class)

# Perform a full join to keep all rows
merged_data <- full_join(inbound_commute, cluster_all, by = common_cols)

# Save merged data
save(merged_data, file = "C:/Users/Laura/Desktop/Hastatus/Analysis/Step Length/merged_data.RData")

####################################################################
## STEP LENGTH

# Calculate step lengths between consecutive GPS points
filtered_step_lengths_individual <- merged_data %>%
  arrange(individual_id, BatDay, timestamp) %>%
  group_by(individual_id, BatDay) %>%
  mutate(
    step_length = distHaversine(
      cbind(lag(location_long), lag(location_lat)),
      cbind(location_long, location_lat)
    )
  ) %>%
  ungroup()

# Filter out rows with step_length = 0 or NA
filtered_step_lengths_individual <- filtered_step_lengths_individual %>%
  filter(!is.na(step_length) & step_length > 0)

# Create visualizations of step lengths
# Box plot
ggplot(filtered_step_lengths_individual, aes(x = as.factor(individual_id), y = step_length)) +
  geom_boxplot(fill = "steelblue", alpha = 0.7) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(
    title = "Distribution of Step Lengths > 0 m",
    x = "Individual ID",
    y = "Step Length (m)"
  )

# Histogram
ggplot(filtered_step_lengths_individual, aes(x = step_length)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black", alpha = 0.7) +
  labs(
    title = "Histogram of Step Lengths",
    x = "Step Length [m]",
    y = "Frequency"
  ) +
  theme_minimal()

# Summary statistics of step lengths
summary(filtered_step_lengths_individual$step_length)
print(filtered_step_lengths_individual$step_length)

# Plot Step Lengths Over Time
ggplot(filtered_step_lengths_individual, aes(x = as.POSIXct(timestamp), y = step_length, color = as.factor(individual_id))) +
  geom_line(alpha = 0.7) +
  geom_point(size = 2) +
  labs(
    title = "Step Lengths Over Time",
    x = "Timestamp",
    y = "Step Length [m]"
  ) +
  theme_minimal()

# Convert tracks to sf Object for mapping
all_tracks_sf <- filtered_step_lengths_individual %>%
  st_as_sf(coords = c("location_long", "location_lat"), crs = 4326)

# Plot All Tracks on Mapview
mapview(all_tracks_sf, zcol = "BatDay", legend = TRUE) 

# Save processed step length data
merged_step_length <- filtered_step_lengths_individual
write.csv(merged_step_length, "C:/Users/Laura/Desktop/Hastatus/Analysis/Step Length/merged_step_length.csv", row.names = FALSE)
save(merged_step_length, file = "C:/Users/Laura/Desktop/Hastatus/Analysis/Step Length/merged_step_length.RData")

##########################################################
## FITTING DISTRIBUTION

# Distribution fitting
step_lengths <- merged_step_length$step_length

# Fit different distributions
fit_normal <- fitdist(step_lengths, "norm")
fit_logistic <- fitdist(step_lengths, "logis")
fit_lognormal <- fitdist(step_lengths, "lnorm")
fit_exponential <- fitdist(step_lengths, "exp")
fit_weibull <- fitdist(step_lengths, "weibull")

# Fit bimodal normal distribution
fit_bimodal <- normalmixEM(step_lengths, k = 2)

# Compare fits
comparison <- gofstat(list(fit_normal, fit_logistic, fit_lognormal, fit_exponential, fit_weibull),
                      fitnames = c("Normal", "Logistic", "Lognormal", "Exponential", "Weibull"))

print(comparison)

# Plot density comparisons
denscomp(list(fit_normal, fit_logistic, fit_lognormal, fit_exponential, fit_weibull),
         legendtext = c("Normal", "Logistic", "Lognormal", "Exponential", "Weibull"))
lines(density(step_lengths), col = "black", lwd = 2)
lines(seq(min(step_lengths), max(step_lengths), length.out = 1000),
      fit_bimodal$lambda[1] * dnorm(seq(min(step_lengths), max(step_lengths), length.out = 1000), 
                                    fit_bimodal$mu[1], fit_bimodal$sigma[1]) +
        fit_bimodal$lambda[2] * dnorm(seq(min(step_lengths), max(step_lengths), length.out = 1000), 
                                      fit_bimodal$mu[2], fit_bimodal$sigma[2]),
      col = "purple", lwd = 2)
legend("topright", legend = c("Empirical", "Bimodal"), col = c("black", "purple"), lwd = 2)

# Plot Q-Q plots
qqcomp(list(fit_normal, fit_logistic, fit_lognormal, fit_exponential, fit_weibull),
       legendtext = c("Normal", "Logistic", "Lognormal", "Exponential", "Weibull"))

# Plot P-P plots
ppcomp(list(fit_normal, fit_logistic, fit_lognormal, fit_exponential, fit_weibull),
       legendtext = c("Normal", "Logistic", "Lognormal", "Exponential", "Weibull"))

# Plot CDF comparisons
cdfcomp(list(fit_normal, fit_logistic, fit_lognormal, fit_exponential, fit_weibull),
        legendtext = c("Normal", "Logistic", "Lognormal", "Exponential", "Weibull"))

# Log-transformed analysis
step_lengths_log <- log(step_lengths)

# Fit distributions on log-transformed data
fit_normal_log <- fitdist(step_lengths_log, "norm")
fit_logistic_log <- fitdist(step_lengths_log, "logis")

# Fit bimodal normal distribution on log-transformed data
fit_bimodal_log <- normalmixEM(step_lengths_log, k = 2)

# Compare fits on log-transformed data
comparison_log <- gofstat(list(fit_normal_log, fit_logistic_log),
                          fitnames = c("Normal", "Logistic"))

print(comparison_log)

# Plot density comparisons for log-transformed data
denscomp(list(fit_normal_log, fit_logistic_log),
         legendtext = c("Normal", "Logistic"))
lines(density(step_lengths_log), col = "black", lwd = 2)
lines(seq(min(step_lengths_log), max(step_lengths_log), length.out = 1000),
      fit_bimodal_log$lambda[1] * dnorm(seq(min(step_lengths_log), max(step_lengths_log), length.out = 1000), 
                                        fit_bimodal_log$mu[1], fit_bimodal_log$sigma[1]) +
        fit_bimodal_log$lambda[2] * dnorm(seq(min(step_lengths_log), max(step_lengths_log), length.out = 1000), 
                                          fit_bimodal_log$mu[2], fit_bimodal_log$sigma[2]),
      col = "purple", lwd = 2)
legend("topright", legend = c("Empirical", "Bimodal"), col = c("black", "purple"), lwd = 2)

# Plot Q-Q plots for log-transformed data
qqcomp(list(fit_normal_log, fit_logistic_log),
       legendtext = c("Normal", "Logistic"))

# Calculate AIC for bimodal distribution
aic_bimodal <- 2 * (5 + 2) - 2 * fit_bimodal$loglik
aic_bimodal_log <- 2 * (5 + 2) - 2 * fit_bimodal_log$loglik

# Add AIC to comparisons
comparison$aic <- c(comparison$aic, Bimodal = aic_bimodal)
comparison_log$aic <- c(comparison_log$aic, Bimodal = aic_bimodal_log)

# Print updated comparisons
print(comparison)
print(comparison_log)

# Kernel Density Estimation
density_estimation <- density(merged_step_length$step_length)

# Plot Kernel Density Estimate
plot(density_estimation,
     main = "Kernel Density Estimate of Step Lengths",
     xlab = "Step Length (m)",
     ylab = "Density")


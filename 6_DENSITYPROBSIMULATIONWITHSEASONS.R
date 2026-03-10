# Function to simulate movement using direct sampling of step lengths
simulate_movement_with_direct_sampling <- function(data, observed_step_lengths, gpt_samples) {
  simulated_steps <- data.frame()
  
  # Iterate through each unique individual and bat day
  for (ind in unique(data$individual_id)) {
    for (bat_day in unique(data$BatDay[data$individual_id == ind])) {
      subset_data <- data %>% filter(individual_id == ind, BatDay == bat_day)
      cumulative_distance <- 0
      elapsed_time <- 0
      first_cluster <- subset_data$cluster[1]
      season <- subset_data$season[1] # Extract season for this individual and BatDay
      
      # Sample step lengths directly from observed data
      sampled_step_lengths <- sample(observed_step_lengths, size = nrow(subset_data), replace = TRUE)
      
      # Simulate movement for each step
      for (i in seq_len(nrow(subset_data) - 1)) {
        gpt_time <- sample(gpt_samples, size = 1)
        time_diff <- subset_data$time_diff[i]
        elapsed_time <- elapsed_time + time_diff
        
        # Calculate defecation probability using gamma distribution
        grt_prob <- dgamma(elapsed_time, shape = 2.23797039, rate = 0.02017478)
        
        # Reset distance and time if returning to first cluster
        if (subset_data$cluster[i + 1] == first_cluster) {
          cumulative_distance <- 0
          elapsed_time <- 0
        } else {
          cumulative_distance <- cumulative_distance + sampled_step_lengths[i]
        }
        
        # Record simulated step with season included
        simulated_steps <- rbind(simulated_steps, data.frame(
          individual_id = ind,
          BatDay = bat_day,
          from_cluster = subset_data$cluster[i],
          to_cluster = subset_data$cluster[i + 1],
          elapsed_time = elapsed_time,
          cumulative_distance = cumulative_distance,
          grt_prob = grt_prob,
          season = season # Add season column here
        ))
        
        # Reset if elapsed time exceeds gut passage time
        if (elapsed_time >= gpt_time) {
          elapsed_time <- 0
          cumulative_distance <- 0
        }
      }
    }
  }
  
  return(simulated_steps)
}


#Extract observed step lengths from data
observed_step_lengths <- filtered_step_lengths_individual$step_length

# Prepare data for simulation
prepared_data <- merged_step_length %>%
  arrange(individual_id, BatDay, timestamp) %>%
  group_by(individual_id, BatDay) %>%
  mutate(
    time_diff = as.numeric(difftime(lead(timestamp), timestamp, units = "mins")),
    total_time = sum(time_diff, na.rm = TRUE),
    relative_time_diff = time_diff / total_time
  ) %>%
  ungroup()

# Generate gut passage time (GPT) samples from a gamma distribution
set.seed(123) # For reproducibility
gpt_samples <- rgamma(1000, shape = 2.23797039, rate = 0.02017478)

cumulative_distance_simulated_reset <- simulate_movement_with_direct_sampling(prepared_data, observed_step_lengths, gpt_samples)

# Verify that the season column is included in the results
head(cumulative_distance_simulated_reset)

# Summary of simulated cumulative distances
summary(cumulative_distance_simulated_reset$cumulative_distance)

# Remove zeros from cumulative distances
cumulative_distance_no_zeros <- cumulative_distance_simulated_reset %>%
  filter(cumulative_distance > 0)

# Get summary of the filtered data
summary_no_zeros <- summary(cumulative_distance_no_zeros$cumulative_distance)
print(summary_no_zeros)

# Histogram of cumulative distances without zeros
hist(cumulative_distance_no_zeros$cumulative_distance,
     breaks = 30,
     main = "Frequency of Cumulated Distnaces",
     xlab = "Distance [m]",
     col = "grey",
     border = "black")



# Kernel density estimation for cumulative distances without zeros
simulated_density_no_zeros <- density(cumulative_distance_no_zeros$cumulative_distance)
simulated_kernel_df_no_zeros <- data.frame(distance = simulated_density_no_zeros$x, density = simulated_density_no_zeros$y)

# Plot density probability over distance (no zeros)
KDE_plot <- ggplot(simulated_kernel_df_no_zeros, aes(x = distance, y = density)) +
  geom_line(color = "black") +
  labs(title = "Simulated Dispersal Kernel",
       x = "Distance [m]",
       y = "Probability Density") +
  theme_minimal()

print(KDE_plot)

ggsave("C:/Users/Laura/Desktop/Hastatus/Analysis/Plots for Thesis/KDE_plot.png", plot = KDE_plot, width = 12, height = 8, units = "in", dpi = 300)

# Load required libraries
library(ggplot2)
library(dplyr)

# Plot defecation probability vs. distance
ggplot(cumulative_distance_simulated_reset, aes(x = cumulative_distance / 1000, y = grt_prob)) +
  geom_point(alpha = 0.2, color = "blue") +
  geom_smooth(method = "loess", color = "red", fill = "red", alpha = 0.2) +
  labs(title = "Defecation Probability vs. Distance",
       x = "Cumulative Distance (km)",
       y = "Defecation Probability") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

ggsave("C:/Users/Laura/Desktop/Hastatus/Analysis/Plots for Thesis/defecation_trend.png", plot = def_prob, width = 12, height = 8, units = "in", dpi = 300)


# Plot defecation probability vs. distance (log-transformed)
ggplot(cumulative_distance_simulated_reset, aes(x = cumulative_distance / 1000, y = grt_prob)) +
  geom_point(alpha = 0.2, color = "blue") +
  geom_smooth(method = "loess", color = "red", fill = "red", alpha = 0.2) +
  scale_x_log10(
    breaks = c(0.1, 0.5, 1, 5, 10, 50),
    labels = c("0.1", "0.5", "1", "5", "10", "50")
  ) +
  labs(title = "Defecation Probability vs. Distance (Log Scale)",
       x = "Cumulative Distance (km, log scale)",
       y = "Defecation Probability") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    axis.title = element_text(size = 12),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10)
  )

# Calculate standard deviation
std_dev <- sd(cumulative_distance_no_zeros$cumulative_distance)
print(std_dev)


##################################
#stats
# Shapiro-Wilk Test for Normality
shapiro.test(cumulative_distance_no_zeros$cumulative_distance)

# Kolmogorov-Smirnov Test for Normality
ks.test(cumulative_distance_no_zeros$cumulative_distance, "pnorm", 
        mean = mean(cumulative_distance_no_zeros$cumulative_distance), 
        sd = sd(cumulative_distance_no_zeros$cumulative_distance))

# Kruskal-Wallis Test for individual_id
kruskal.test(cumulative_distance ~ as.factor(individual_id), data = cumulative_distance_no_zeros)

# Kruskal-Wallis Test for BatDay
kruskal.test(cumulative_distance ~ as.factor(BatDay), data = cumulative_distance_no_zeros)


# Pairwise Wilcoxon Tests for individual_id
pairwise.wilcox.test(cumulative_distance_no_zeros$cumulative_distance, 
                     cumulative_distance_no_zeros$individual_id, 
                     p.adjust.method = "bonferroni")

# Pairwise Wilcoxon Tests for BatDay
pairwise.wilcox.test(cumulative_distance_no_zeros$cumulative_distance, 
                     cumulative_distance_no_zeros$BatDay, 
                     p.adjust.method = "bonferroni")

# Spearman Correlation between cumulative distance and elapsed time
cor.test(cumulative_distance_no_zeros$cumulative_distance, 
         cumulative_distance_no_zeros$elapsed_time, 
         method = "spearman")

# Spearman Correlation between cumulative distance and grt_prob
cor.test(cumulative_distance_no_zeros$cumulative_distance, 
         cumulative_distance_no_zeros$grt_prob, 
         method = "spearman")


# Kolmogorov-Smirnov Test for Gamma Distribution Fit
ks.test(cumulative_distance_no_zeros$cumulative_distance, "pgamma", 
        shape = 2.23797039, rate = 0.02017478)

# Anderson-Darling Test (requires 'nortest' package)
library(nortest)
ad.test(cumulative_distance_no_zeros$cumulative_distance)

# Summary statistics by individual_id
library(dplyr)
cumulative_distance_no_zeros %>%
  group_by(individual_id) %>%
  summarise(
    mean_dist = mean(cumulative_distance),
    median_dist = median(cumulative_distance),
    sd_dist = sd(cumulative_distance),
    min_dist = min(cumulative_distance),
    max_dist = max(cumulative_distance)
  )

# Summary statistics by BatDay
cumulative_distance_no_zeros %>%
  group_by(BatDay) %>%
  summarise(
    mean_dist = mean(cumulative_distance),
    median_dist = median(cumulative_distance),
    sd_dist = sd(cumulative_distance),
    min_dist = min(cumulative_distance),
    max_dist = max(cumulative_distance)
  )

# Summary statistics for cumulative distance by season
summary_stats_season <- cumulative_distance_no_zeros %>%
  group_by(season) %>%
  summarise(
    mean_dist = mean(cumulative_distance, na.rm = TRUE),
    median_dist = median(cumulative_distance, na.rm = TRUE),
    sd_dist = sd(cumulative_distance, na.rm = TRUE),
    min_dist = min(cumulative_distance, na.rm = TRUE),
    max_dist = max(cumulative_distance, na.rm = TRUE),
    total_rows = n() # Total number of rows for each season
  )

# Print summary statistics by season
print(summary_stats_season)
colnames(cumulative_distance_no_zeros)


# Kruskal-Wallis Test for individual_id
kruskal.test(cumulative_distance ~ as.factor(season), data = cumulative_distance_no_zeros)

# Pairwise Wilcoxon Tests for individual_id
pairwise.wilcox.test(cumulative_distance_no_zeros$cumulative_distance, 
                     cumulative_distance_no_zeros$season, 
                     p.adjust.method = "bonferroni")


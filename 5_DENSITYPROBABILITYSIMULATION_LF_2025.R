# observed step lengths (meters)
observed_step_lengths <- merged_step_length$step_length
observed_step_lengths <- observed_step_lengths[
  is.finite(observed_step_lengths) & observed_step_lengths > 0
]
stopifnot(length(observed_step_lengths) > 0)


# Function to simulate movement using direct sampling of step lengths
simulate_movement_with_direct_sampling <- function(data, observed_step_lengths, gpt_samples) {
  simulated_steps <- data.frame()
  
  for (ind in unique(data$individual_id)) {
    for (bat_day in unique(data$BatDay[data$individual_id == ind])) {
      subset_data <- data %>% filter(individual_id == ind, BatDay == bat_day)
      cumulative_distance <- 0
      elapsed_time <- 0
      first_cluster <- subset_data$cluster[1]
      
      # Sample step lengths directly from observed data
      sampled_step_lengths <- sample(observed_step_lengths, size = nrow(subset_data), replace = TRUE)
      
      for (i in seq_len(nrow(subset_data) - 1)) {
        gpt_time <- sample(gpt_samples, size = 1)
        time_diff <- subset_data$time_diff[i]
        elapsed_time <- elapsed_time + time_diff
        
        grt_prob <- dgamma(elapsed_time, shape = 2.23797039, rate = 0.02017478) #from gamma distribution GPT_LF_2025
        
        if (subset_data$cluster[i + 1] == first_cluster) {
          cumulative_distance <- 0
          elapsed_time <- 0
        } else {
          cumulative_distance <- cumulative_distance + sampled_step_lengths[i]
        }
        
        simulated_steps <- rbind(simulated_steps, data.frame(
          individual_id = ind,
          BatDay = bat_day,
          from_cluster = subset_data$cluster[i],
          to_cluster = subset_data$cluster[i + 1],
          elapsed_time = elapsed_time,
          cumulative_distance = cumulative_distance,
          grt_prob = grt_prob
        ))
        
        if (elapsed_time >= gpt_time) {
          elapsed_time <- 0
          cumulative_distance <- 0
        }
      }
    }
  }
  
  return(simulated_steps)
}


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

# Generate GPT samples from a gamma distribution
set.seed(123) # For reproducibility
gpt_samples <- rgamma(1000, shape = 2.23797039, rate = 0.02017478)

# Run the simulation using direct sampling of step lengths
cumulative_distance_simulated_reset <- simulate_movement_with_direct_sampling(prepared_data, observed_step_lengths, gpt_samples)

# Summary of simulated cumulative distances
summary(cumulative_distance_simulated_reset$cumulative_distance)

# Remove zeros from cumulative distances
cumulative_distance_no_zeros <- cumulative_distance_simulated_reset %>%
  filter(cumulative_distance > 0)

# Get summary of the filtered data
summary_no_zeros <- summary(cumulative_distance_no_zeros$cumulative_distance)
print(summary_no_zeros)

# Histogram of cumulative distances without zeros
hist(cumulative_distance_no_zeros$cumulative_distance / 1000,
     breaks = 30,
     main = "Histogram of Simulated Cumulative Distances (No Zeros)",
     xlab = "Distance (km)",
     col = "grey",
     border = "black")

# Kernel density for cumulative distances without zeros
simulated_density_no_zeros <- density(cumulative_distance_no_zeros$cumulative_distance / 1000)
simulated_kernel_df_no_zeros <- data.frame(distance = simulated_density_no_zeros$x, density = simulated_density_no_zeros$y)

# Plot density probability over distance (no zeros)
ggplot(simulated_kernel_df_no_zeros, aes(x = distance, y = density)) +
  geom_line(color = "black") +
  labs(title = "Simulated Dispersal Kernel",
       x = "Distance (km)",
       y = "Probability Density") +
  theme_minimal()

library(ggplot2)
library(dplyr)

# Density probability over distance
ggplot(simulated_kernel_df_no_zeros, aes(x = distance, y = density)) +
  geom_line(color = "black", size = 0.5) +
  labs(title = "Simulated Dispersal Kernel (All Individuals)",
       x = "Distance (km)",
       y = "Probability Density") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10)
  )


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

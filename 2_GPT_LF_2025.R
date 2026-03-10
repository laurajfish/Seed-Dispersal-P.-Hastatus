# Load required libraries
library(dplyr)
library(lubridate)
library(ggplot2)
library(fitdistrplus)

# Read the CSV file
data <- read.csv("C:/Users/Laura/Desktop/Hastatus/Analysis/GPT_FISH_2024.csv", 
                 sep = ",", stringsAsFactors = FALSE)

# Convert date and time_stamp to POSIXct
data$datetime <- as.POSIXct(paste(data$date, data$time_stamp), format = "%Y%m%d %H:%M:%S")

# Function to calculate time difference in minutes
time_diff_minutes <- function(time1, time2) {
  as.numeric(difftime(time2, time1, units = "mins"))
}

# Process data to calculate GRT
process_data <- function(data) {
  fb_events <- data %>%
    filter(event_type == "FB") %>%
    dplyr::select(datetime, colour, bat_ID)
  
  p_events <- data %>%
    filter(event_type == "P", !is.na(colour)) %>%
    dplyr::select(datetime, colour, bat_ID, seed_nr.)
  
  results <- list()
  
  for (bat in unique(fb_events$bat_ID)) {
    for (color in unique(fb_events$colour[fb_events$bat_ID == bat])) {
      fb_time <- fb_events %>%
        filter(bat_ID == bat, colour == color) %>%
        pull(datetime)
      
      p_times <- p_events %>%
        filter(bat_ID == bat, colour == color)
      
      if (nrow(p_times) > 0 && length(fb_time) > 0) {
        grt <- sapply(p_times$datetime, function(p) time_diff_minutes(fb_time[1], p))
        results[[paste(bat, color, sep = "_")]] <- data.frame(
          bat_ID = bat,
          color = color,
          p_time = p_times$datetime,
          grt = grt,
          seed_nr = p_times$seed_nr.
        )
      }
    }
  }
  
  do.call(rbind, results)
}

# Calculate GRT for each bat and color
results <- process_data(data)

# Display results
print(results)

save(results, file = "C:/Users/Laura/Desktop/Hastatus/Analysis/results_GPT.RData")

# Summary statistics
summary_stats <- results %>%
  group_by(bat_ID, color) %>%
  summarize(
    min_grt = min(grt),
    max_grt = max(grt),
    mean_grt = mean(grt),
    median_grt = median(grt),
    .groups = "drop"
  )

print(summary_stats)

# Total number of GRTs calculated
grt_count <- nrow(results)
cat("Total number of GRTs calculated:", grt_count, "\n")

# Number of pooping events (P) in the data
p_event_count <- sum(data$event_type == "P", na.rm = TRUE)
cat("Number of pooping events (P):", p_event_count, "\n")

# Number of pooping events (P) with NA or empty color
p_na_or_empty_color_count <- sum(data$event_type == "P" & (is.na(data$colour) | data$colour == ""), na.rm = TRUE)
cat("Number of pooping events (P) with NA or empty color:", p_na_or_empty_color_count, "\n")

##########################################################################################
  # Load required library
  library(fitdistrplus)
  library(ggplot2)
  
  # Extract GRT data
  grt_data <- results$grt
  
  # Fit distributions
  gamma_fit <- fitdist(grt_data, "gamma")
  lnorm_fit <- fitdist(grt_data, "lnorm")
  weibull_fit <- fitdist(grt_data, "weibull")
  normal_fit <- fitdist(grt_data, "norm")
  exponential_fit <- fitdist(grt_data, "exp")
  logistic_fit <- fitdist(grt_data, "logis")
  
  # Remove Cauchy distribution 
  #cauchy_fit <- fitdist(grt_data, "cauchy")
  #because the distribution of the gut passage time is bound by zero (you cannot have negative gut passage time).
  
  # Compare fits using AIC and BIC
  gof_stats <- gofstat(list(gamma_fit, lnorm_fit, weibull_fit, normal_fit, exponential_fit, logistic_fit))
  print(gof_stats)
  
  # Identify the best-fitting distribution based on AIC
  best_fit_index <- which.min(gof_stats$aic)
  best_dist <- c("Gamma", "Lognormal", "Weibull", "Normal", "Exponential", "Logistic")[best_fit_index]
  cat("Best-fitting distribution (AIC):", best_dist, "\n")
  
  # Lowest AIC and BIC values
  min_aic <- min(gof_stats$aic)
  min_bic <- min(gof_stats$bic)
  best_aic_dist <- c("Gamma", "Lognormal", "Weibull", "Normal", "Exponential", "Logistic")[which.min(gof_stats$aic)]
  best_bic_dist <- c("Gamma", "Lognormal", "Weibull", "Normal", "Exponential", "Logistic")[which.min(gof_stats$bic)]
  
  # Print AIC and BIC results
  cat("Lowest AIC:", min_aic, "for", best_aic_dist, "distribution\n")
  cat("Lowest BIC:", min_bic, "for", best_bic_dist, "distribution\n")
  
  # Extract parameters of the best-fitting distribution
  best_params <- list(gamma_fit, lnorm_fit, weibull_fit, normal_fit, exponential_fit, logistic_fit)[[best_fit_index]]$estimate
  print(best_params)
  
  # Q-Q plots for visual comparison
  par(mfrow = c(2, 2)) # Arrange plots in a 2x2 grid
  qqcomp(list(gamma_fit, lnorm_fit, weibull_fit, normal_fit, exponential_fit, logistic_fit), legendtext = c("Gamma", "Lognormal", "Weibull", "Normal", "Exponential", "Logistic"))
  qqcomp(gamma_fit)
  qqcomp(lnorm_fit)
  qqcomp(weibull_fit)
  qqcomp(normal_fit)
  qqcomp(exponential_fit)
  qqcomp(logistic_fit)
  
  # Density plot for the best-fitting distribution
  if (best_dist == "Gamma") {
    x <- seq(0, max(grt_data), length.out = 1000)
    y <- dgamma(x, shape = best_params[1], rate = best_params[2])
    
    ggplot() +
      geom_histogram(data = data.frame(grt = grt_data), aes(x = grt, y = ..density..), 
                     bins = 30, fill = "lightblue", color = "black") +
      geom_line(data = data.frame(x = x, y = y), aes(x = x, y = y), color = "red", size = 1) +
      labs(x = "Time since feeding begin [min]", 
           y = "Density",
           title = paste("Gut Passage Time Distribution", best_dist)) +
      theme_minimal()
  } else if (best_dist == "Lognormal") {
    x <- seq(0, max(grt_data), length.out = 1000)
    y <- dlnorm(x, meanlog = best_params[1], sdlog = best_params[2])
    
    ggplot() +
      geom_histogram(data = data.frame(grt = grt_data), aes(x = grt, y = ..density..), 
                     bins = 30, fill = "lightblue", color = "black") +
      geom_line(data = data.frame(x = x, y = y), aes(x = x, y = y), color = "red", size = 1) +
      labs(x = "Time since feeding begin [min]", 
           y = "Density",
           title = paste("Gut Retention Time Distribution - Best Fit:", best_dist)) +
      theme_minimal()
  } else if (best_dist == "Weibull") {
    x <- seq(0, max(grt_data), length.out = 1000)
    y <- dweibull(x, shape = best_params[1], scale = best_params[2])
    
    ggplot() +
      geom_histogram(data = data.frame(grt = grt_data), aes(x = grt, y = ..density..), 
                     bins = 30, fill = "lightblue", color = "black") +
      geom_line(data = data.frame(x = x, y = y), aes(x = x, y = y), color = "red", size = 1) +
      labs(x = "Time since feeding begin [min]", 
           y = "Density",
           title = paste("Gut Retention Time Distribution - Best Fit:", best_dist)) +
      theme_minimal()
  } else if (best_dist == "Normal") {
    x <- seq(0, max(grt_data), length.out = 1000)
    y <- dnorm(x, mean = best_params[1], sd = best_params[2])
    
    ggplot() +
      geom_histogram(data = data.frame(grt = grt_data), aes(x = grt, y = ..density..), 
                     bins = 30, fill = "lightblue", color = "black") +
      geom_line(data = data.frame(x = x, y = y), aes(x = x, y = y), color = "red", size = 1) +
      labs(x = "Time since feeding begin [min]", 
           y = "Density",
           title = paste("Gut Retention Time Distribution - Best Fit:", best_dist)) +
      theme_minimal()
  } else if (best_dist == "Exponential") {
    x <- seq(0, max(grt_data), length.out = 1000)
    y <- dexp(x, rate = best_params[1])
    
    ggplot() +
      geom_histogram(data = data.frame(grt = grt_data), aes(x = grt, y = ..density..), 
                     bins = 30, fill = "lightblue", color = "black") +
      geom_line(data = data.frame(x = x, y = y), aes(x = x, y = y), color = "red", size = 1) +
      labs(x = "Time since feeding begin [min]", 
           y = "Density",
           title = paste("Gut Retention Time Distribution - Best Fit:", best_dist)) +
      theme_minimal()
  } else if (best_dist == "Logistic") {
    x <- seq(0, max(grt_data), length.out = 1000)
    y <- dlogis(x, location = best_params[1], scale = best_params[2])
    
    ggplot() +
      geom_histogram(data = data.frame(grt = grt_data), aes(x = grt, y = ..density..), 
                     bins = 30, fill = "lightblue", color = "black") +
      geom_line(data = data.frame(x = x, y = y), aes(x = x, y = y), color = "red", size = 1) +
      labs(x = "Time since feeding begin [min]", 
           y = "Density",
           title = paste("Gut Retention Time Distribution - Best Fit:", best_dist)) +
      theme_minimal()
  }
  
  

##################################################################################
##probability and cumulative defecation oveer time

# Load necessary libraries
library(ggplot2)
library(goftest)

# Extract parameters from the fitted gamma distribution
shape <- gamma_fit$estimate[1]
rate <- gamma_fit$estimate[2]

# Create a sequence of time points
time_seq <- seq(0, max(results$grt), length.out = 1000)

# Calculate PDF and CDF for the gamma distribution
pdf_values <- dgamma(time_seq, shape = shape, rate = rate)
cdf_values <- pgamma(time_seq, shape = shape, rate = rate)

# Create a data frame for plotting
plot_data <- data.frame(
  time = time_seq,
  pdf = pdf_values,
  cdf = cdf_values
)

# Plot probability density function (PDF)
ggplot(plot_data, aes(x = time, y = pdf)) +
  geom_line(color = "black") +
  labs(
    x = "Gut passage time [min]",
    y = "Probability of defecation",
    title = "Probability of Defecation"
  ) +
  theme_minimal()

# Plot cumulative distribution function (CDF)
ggplot(plot_data, aes(x = time, y = cdf)) +
  geom_line(color = "black") +
  labs(
    x = "Gut passage time [min]",
    y = "Cumulative proportion of defecation events",
    title = "Cumulative Defecation Events"
  ) +
  theme_minimal()

# Generate random samples from the fitted gamma distribution
sampled_gpt <- rgamma(1000, shape = shape, rate = rate)

# Summary statistics of sampled values
summary(sampled_gpt)

# Histogram of sampled values with theoretical PDF overlay
hist(sampled_gpt, breaks = 30, probability = TRUE,
     main = "GPT with gamma distribution", xlab = "Gut passage time [min]", col = "grey")
curve(dgamma(x, shape = shape, rate = rate), add = TRUE, col = "red", lwd = 2)

# Kolmogorov-Smirnov Test for goodness-of-fit
ks_test <- ks.test(results$grt, "pgamma", shape = shape, rate = rate)
print(ks_test)

# Anderson-Darling Test for goodness-of-fit
ad_test <- ad.test(results$grt, null = "pgamma", shape = shape, rate = rate)
print(ad_test)      

#######################################################################################
#
summary(results)
str(results)

##################################################################################################
##Plots
library(ggplot2)
library(dplyr)

# Calculate summary statistics
summary_stats <- results %>%
  group_by(bat_ID) %>%
  summarize(
    mean_grt = mean(grt),
    median_grt = median(grt),
    sd_grt = sd(grt),
    min_grt = min(grt),
    max_grt = max(grt),
    .groups = "drop"
  )

# Boxplot of GRT
ggplot(results, aes(x = bat_ID, y = grt)) +
  geom_boxplot(fill = "lightblue") +
  labs(
    title = "Distribution of Gut Retention Times",
    x = "Bat ID",
    y = "Gut Retention Time (minutes)"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


#boxplot all bats
ggplot(results, aes(x = "All Bats", y = grt)) +
  geom_boxplot(fill = "orange", width = 0.5) +
  labs(
    title = "Distribution of Gut Passage Times",
    x = NULL,  # Remove x-axis label
    y = "Gut Passage Time [min[]"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 12))  # Increase x-axis text size


# Calculate the mean GRT
mean_grt <- mean(results$grt, na.rm = TRUE)

ggplot(results, aes(x = "All Bats", y = grt)) +
  geom_boxplot(fill = "orange", width = 0.5) +
  geom_point(aes(y = mean_grt), color = "red", size = 3, shape = 18) +
  labs(
    title = "Distribution of Gut Retention Times",
    x = NULL,
    y = "Gut Retention Time (minutes)"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 12)) +
  annotate("text", x = "All Bats", y = mean_grt, 
           label = paste(round(mean_grt, 2)), 
           vjust = -1, color = "red")



# Create a data frame for the mean point
mean_df <- data.frame(x = "All Bats", y = mean_grt, label = "Mean")

##bosplot mean colour
ggplot(results, aes(x = "All Bats", y = grt)) +
  geom_boxplot(fill = "orange", width = 0.5) +
  geom_point(data = mean_df, aes(x = x, y = y, color = label), size = 3, shape = 18) +
  scale_color_manual(values = c("Mean" = "red")) +
  labs(
    title = "Distribution of Gut Retention Times",
    x = NULL,
    y = "Gut Retention Time (minutes)",
    color = NULL  # Remove legend title
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 12),
    legend.position = "bottom"
  )


##boxplot mean shape
ggplot(results, aes(x = "All Bats", y = grt)) +
  geom_boxplot(fill = "orange", width = 0.5) +
  geom_point(data = mean_df, aes(x = x, y = y, shape = label), size = 4, color = "black") +
  scale_shape_manual(values = c("Mean" = 8, size = 1)) +  # Use a star shape (8) for the mean
  labs(
    title = "Distribution of Gut Retention Times",
    x = NULL,
    y = "Gut Retention Time (minutes)",
    shape = NULL  # Remove legend title
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 12),
    legend.position = "bottom"
  )



# Create a violin plot with the mean point
ggplot(results, aes(x = "All Bats", y = grt)) +
  geom_violin(fill = "orange", width = 0.5) +
  geom_point(data = mean_df, aes(x = x, y = y, shape = label), size = 2, color = "black") +
  scale_shape_manual(values = c("Mean" = 8)) +  # Use a star shape (8) for the mean
  labs(
    title = "Distribution of Gut Retention Times",
    x = NULL,
    y = "Gut Passage Time [min]",
    shape = NULL  # Remove legend title
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 12),
    legend.position = "bottom"
  )

# Calculate the median of gut retention times
median_value <- median(results$grt)

# Create a data frame for the median
median_df <- data.frame(
  x = "All Bats",
  y = median_value,
  label = "Median"
)

# Create a violin plot with the median point
ggplot(results, aes(x = "All Bats", y = grt)) +
  geom_violin(fill = "#FAC898", width = 0.5) +
  geom_point(data = median_df, aes(x = x, y = y), size = 2, color = "black") +
  labs(
    title = "Distribution of Gut Passage Times",
    x = NULL,
    y = "Gut Passage Time [min]"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 12)
  )

# Calculate standard deviation
std_dev <- sd(results$grt)
print(std_dev)
summary(results$grt)

colnames(results)
summary(results)
save(results, file = "C:/Users/Laura/Desktop/Hastatus/Analysis/Step Length/GPT_results.RData")

########################################################
## stats
# Shapiro-Wilk Test
shapiro.test(results$grt)

# Kolmogorov-Smirnov Test
ks.test(results$grt, "pnorm", mean = mean(results$grt), sd = sd(results$grt))

# Anderson-Darling Test
library(nortest)
ad.test(results$grt)

# Example: Compare GRT between two colors (e.g., "C" and "D")
wilcox.test(grt ~ color, data = results, subset = color %in% c("C", "D"))

# Example: Compare GRT across all bat IDs
kruskal.test(grt ~ bat_ID, data = results)

# Example: Compare GRT across all colors
kruskal.test(grt ~ color, data = results)

# Pairwise comparisons for bat_ID
pairwise.wilcox.test(results$grt, results$bat_ID, p.adjust.method = "bonferroni")

# Pairwise comparisons for color
pairwise.wilcox.test(results$grt, results$color, p.adjust.method = "bonferroni")

# Spearman correlation between GRT and seed number
cor.test(results$grt, results$seed_nr, method = "spearman", use = "complete.obs")


library(coin)

# Median test for GRT across bat IDs
median_test(grt ~ factor(bat_ID), data = results)

# Median test for GRT across colors
median_test(grt ~ factor(color), data = results)




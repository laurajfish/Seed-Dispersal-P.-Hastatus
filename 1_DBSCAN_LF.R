# Clean environment and memory
rm(list = ls())
gc()

# categorising colonoy and outbound and inbound commuting
# Define colony locations
library(dplyr)
library(lubridate)
library(ggplot2)
library(fpc)
library(dbscan)
library(factoextra)
library(mapview)
library(patchwork)
library(MASS)
library(lme4)
library(emmeans)
library(geosphere)

# Define the cave coordinates and cluster IDs
cave_info <- data.frame(
  cave = c("lagruta", "ajcave", "muddycave"),
  roost_cluster = c(-1, -2, -3),
  location_lat = c(9.396448, 9.440312, 9.387233),
  location_long = c(-82.271541, -82.274955, -82.264753)
)

# Load bats_behaviors dataset
load("C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Phyllostomus_HMMbehaviors.RData")

names(bats_behaviors)


# Ensure timestamp is in POSIXct format
bats_behaviors$timestamp <- as.POSIXct(bats_behaviors$timestamp, format = "%Y-%m-%d %H:%M:%S")

# Merge cave information with bats_behaviors
bats_behaviors <- bats_behaviors %>%
  left_join(cave_info, by = "cave")

##debug
# Rename columns using dplyr
bats_behaviors <- bats_behaviors %>%
  rename(
    location_lat = location_lat.x,
    location_long = location_long.x
  )


# Classify commuting points as outbound or inbound
bats_behaviors <- bats_behaviors %>%
  group_by(individual_id) %>%
  mutate(
    # Calculate distance to the assigned cave
    distance_to_cave = distHaversine(
      cbind(location_long, location_lat),
      cbind(location_long.y, location_lat.y)
    ),
    # Determine outbound or inbound based on distance change
    commute_type = case_when(
      behav == "commuting" & distance_to_cave > lag(distance_to_cave, default = first(distance_to_cave)) ~ "outbound",
      behav == "commuting" & distance_to_cave < lag(distance_to_cave, default = first(distance_to_cave)) ~ "inbound",
      TRUE ~ NA_character_
    )
  ) %>%
  ungroup()

# View summary of commute types
table(bats_behaviors$commute_type)

save(bats_behaviors, file = "C:/Users/Laura/Desktop/Hastatus/Analysis/Inbound_by_Camila.RData")

# Plot commuting trajectories
ggplot(bats_behaviors %>% filter(behav == "commuting"), 
       aes(x = location_long, y = location_lat, color = commute_type)) +
  geom_path(aes(group = interaction(individual_id, date)), alpha = 0.5) +
  geom_point(size = 1) +
  # Add cave locations
  geom_point(data = cave_info, aes(x = location_long, y = location_lat), 
             color = "red", size = 3, shape = 17) +
  facet_wrap(~date) +
  scale_color_manual(values = c("outbound" = "blue", "inbound" = "orange")) +
  theme_minimal() +
  labs(title = "Bat Commuting Trajectories",
       color = "Commute Type")

# Plot bat movements
ggplot(bats_behaviors, aes(x = location_long, y = location_lat, color = cave)) +
  geom_path(aes(group = individual_id), alpha = 0.5) +
  geom_point(data = cave_info, aes(x = location_long, y = location_lat), color = "red", size = 3) +
  labs(title = "Bat Movements and Cave Locations", x = "Longitude", y = "Latitude") +
  theme_minimal()



############################################################################################
###DBSCAN for clustering
library(fpc)
library(dbscan)
library(tidyverse)


######### February data ###########
# filter February data
foraging_bocas_feb <- bats_behaviors %>%
  filter(date>="2021-01-01"& date<="2022-02-28" & tag_local_identifier!="0C506E35_G")

# split February data by ID
foraging_bocasfeb_ls <- split(foraging_bocas_feb, foraging_bocas_feb$ID)

# find the appropiate eps to calculate cluster using dbscan
lapply(foraging_bocasfeb_ls, function(x){
  dbscan::kNNdistplot(as.matrix(x[,c("x","y")]), k =  3, minPts=5)
  abline(h = 50, lty = 2)
})

#set seed
set.seed(123)

# compute DBSCAN using fpc package
db <- fpc::dbscan(as.matrix(foraging_bocasfeb_ls[[2]][,c("x","y")]), eps = 15, MinPts = 5, method = "hybrid")# Plot DBSCAN results

# plot results of dbscan
plot(db, foraging_bocasfeb_ls[[2]][,c("x","y")], main = "DBSCAN", frame = FALSE)

# compute DBSCAN using fpc package for multiple individuals
db_feb <- lapply(foraging_bocasfeb_ls, function(id){
  db <- fpc::dbscan(as.matrix(id[,c("x","y")]), eps = 50, MinPts = 3, method = "hybrid")
  return(db)
})

# plot cluster of dbscane using lat and long in UTM
pdf(file="C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Cluster/clusterdbscn_feb.pdf")
lapply(1:length(db_feb), function(i){
  idname <- names(db_feb[i])
  plot(db_feb[[idname]], foraging_bocasfeb_ls[[idname]][,c("x","y")], main = idname, frame = FALSE)
})
dev.off()

# plot cluster of dbscan using different function
library("factoextra")
pdf(file="C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Cluster/clusterplot_feb.pdf")
lapply(1:length(db_feb), function(i){
  idname <- names(db_feb[i])
  fviz_cluster(db_feb[[idname]], foraging_bocasfeb_ls[[idname]][,c("x","y")], geom = "point", main = idname )
})
dev.off()

#include clustering column to the data frame
foraging_bocasfeb_ls <- lapply(1:length(db_feb), function(i){
  idname <- names(db_feb[i])
  foraging_bocasfeb_ls[[idname]]$cluster <- db_feb[[idname]]$cluster
  return(foraging_bocasfeb_ls[[idname]])
})


names(foraging_bocasfeb_ls) <-  names(db_feb)


library(mapview)


mapview::mapView(foraging_bocasfeb_ls[[49]], xcol="location_long", ycol="location_lat", zcol="cluster", legend=F, crs="EPSG:4326")
#check 15
#check 19
#check 34
#check 38
#check 44
#check 49
#check 52 2E500235_G_2022-02-03
#check 54 2E500235_G_2022-02-05
#check 59
#check 74
#check 88
#foraging_bocasfeb_ls[[96]]

foraging_bocasfeb_ls <- lapply(foraging_bocasfeb_ls, function(x){
  data <-  x[x$cluster!=0,]
  return(data)
})

########## March data #######

# filter only march data
foraging_bocas_march <- bats_behaviors%>%
  filter(date>="2022-02-28" & date <="2022-03-31" & year_cave== "2022_ajcave")

# create a list with splitting by ID
foraging_bocasmarch_ls <- split(foraging_bocas_march, foraging_bocas_march$ID)

# filter data with complete commutes
# foraging_bocasmarch_ls <- foraging_bocasmarch_ls[names(foraging_bocasmarch_ls) %in% c("PH_TS_011_2022-03-08","PH_TS_011_2022-03-12", "PH_TS_011_2022-03-15", "PH_TS_011_2022-03-17", "PH_TS_014_2022-03-07", "PH_TS_014_2022-03-08", "PH_TS_014_2022-03-09", "PH_TS_014_2022-03-10", "PH_TS_016_2022-03-09","PH_TS_016_2022-03-10", "PH_TS_074_2022-03-08", "PH_TS_074_2022-03-10", "PH_TS_074_2022-03-12", "PH_TS_079_2022-03-07",  "PH_TS_079_2022-03-16", "PH_TS_080_2022-03-09", "PH_TS_080_2022-03-10", "PH_TS_080_2022-03-11", "PH_TS_080_2022-03-14", "PH_TS_080_2022-03-15", "PH_TS_080_2022-03-16", "PH_TS_080_2022-03-17", "PH_TS_080_2022-03-18", "PH_TS_080_2022-03-19", "PH_TS_080_2022-03-20", "PH_TS_080_2022-03-21","PH_TS_100_2022-03-07", "PH_TS_100_2022-03-10", "PH_TS_100_2022-03-11", "PH_TS_100_2022-03-16", "PH_TS_100_2022-03-17", "PH_TS_100_2022-03-18", "PH_TS_112_2022-03-08", "PH_TS_112_2022-03-11", "PH_TS_120_2022-03-08", "PH_TS_120_2022-03-11") == TRUE]


foraging_bocasmarch_ls <- foraging_bocasmarch_ls[names(foraging_bocasmarch_ls) %in%  c("PH_TS_011_2022-03-07", "PH_TS_011_2022-03-08", "PH_TS_011_2022-03-09", "PH_TS_011_2022-03-10", "PH_TS_011_2022-03-11", "PH_TS_011_2022-03-12", "PH_TS_011_2022-03-13", "PH_TS_011_2022-03-14", "PH_TS_011_2022-03-15", "PH_TS_011_2022-03-16", "PH_TS_011_2022-03-17", "PH_TS_014_2022-03-07", "PH_TS_014_2022-03-08", "PH_TS_014_2022-03-09", "PH_TS_014_2022-03-10", "PH_TS_014_2022-03-11", "PH_TS_014_2022-03-12", "PH_TS_014_2022-03-13", "PH_TS_014_2022-03-14", "PH_TS_016_2022-03-09", "PH_TS_016_2022-03-10", "PH_TS_016_2022-03-11", "PH_TS_016_2022-03-16", "PH_TS_016_2022-03-17", "PH_TS_018_2022-03-08", "PH_TS_018_2022-03-09", "PH_TS_018_2022-03-10", "PH_TS_018_2022-03-11", "PH_TS_074_2022-03-08", "PH_TS_074_2022-03-09", "PH_TS_074_2022-03-10", "PH_TS_074_2022-03-11", "PH_TS_074_2022-03-12", "PH_TS_079_2022-03-10", "PH_TS_079_2022-03-11", "PH_TS_079_2022-03-12", "PH_TS_079_2022-03-13", "PH_TS_079_2022-03-14", "PH_TS_079_2022-03-15", "PH_TS_079_2022-03-18", "PH_TS_080_2022-03-08", "PH_TS_080_2022-03-09", "PH_TS_080_2022-03-10", "PH_TS_080_2022-03-11", "PH_TS_080_2022-03-12", "PH_TS_080_2022-03-14", "PH_TS_080_2022-03-16", "PH_TS_080_2022-03-17", "PH_TS_080_2022-03-19", "PH_TS_080_2022-03-20", "PH_TS_080_2022-03-21",  "PH_TS_083_2022-03-08", "PH_TS_083_2022-03-09", "PH_TS_083_2022-03-10", "PH_TS_083_2022-03-11", "PH_TS_083_2022-03-13", "PH_TS_098_2022-03-07", "PH_TS_098_2022-03-08", "PH_TS_098_2022-03-09",  "PH_TS_112_2022-03-09", "PH_TS_112_2022-03-11", "PH_TS_112_2022-03-12", "PH_TS_113_2022-03-08", "PH_TS_113_2022-03-10", "PH_TS_113_2022-03-12", "PH_TS_120_2022-03-08", "PH_TS_120_2022-03-09", "PH_TS_121_2022-03-08", "PH_TS_121_2022-03-10", "PH_TS_121_2022-03-11", "PH_TS_121_2022-03-14") == TRUE]

#removed this ids
#PH_TS_049 PH_TS_052 PH_TS_056 PH_TS_062 PH_TS_072 PH_TS_096


# find the appropiate eps to calculate cluster using dbscan
lapply(foraging_bocasmarch_ls, function(x){
  dbscan::kNNdistplot(as.matrix(x[,c("x","y")]), k =  3)
  abline(h = 50, lty = 2)
})

set.seed(123)

# compute DBSCAN using fpc package for multiple individuals
db_march <- lapply(foraging_bocasmarch_ls, function(id){
  db <- fpc::dbscan(as.matrix(id[,c("x","y")]), eps = 50, MinPts = 3, method = "hybrid")
  return(db)
})

# Save cluster plots as PDF in correct directory
pdf(file = "C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Cluster/clusterdbscn_march.pdf")
lapply(1:length(db_march), function(i) {
  idname <- names(db_march)[i]
  plot(db_march[[i]], foraging_bocasmarch_ls[[idname]][, c("x", "y")], main = idname, frame = FALSE)
})
dev.off()


# plot cluster of dbscan using diffferent function
library("factoextra")
pdf(file="C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Cluster/clusterplot_march.pdf")
lapply(1:length(db_march), function(i){
  idname <- names(db_march[i])
  fviz_cluster(db_march[[idname]], foraging_bocasmarch_ls[[idname]][,c("x","y")], geom = "point", main = idname )
})
dev.off()

#include clustering column to the data frame
foraging_bocasmarch_ls <- lapply(1:length(db_march), function(i){
  idname <- names(db_march[i])
  foraging_bocasmarch_ls[[idname]]$cluster <- db_march[[idname]]$cluster
  return(foraging_bocasmarch_ls[[idname]])
})


names(foraging_bocasmarch_ls) <-  names(db_march)

mapview::mapView(foraging_bocasmarch_ls[[35]], xcol="location_long", ycol="location_lat", zcol="cluster", legend=F, crs="EPSG:4326")

foraging_bocasmarch_ls <- lapply(foraging_bocasmarch_ls, function(x){
  data <-  x[x$cluster!=0,]
  return(data)
})

#foraging_bocasmarch_ls[[33]] 3 cluster maybe non

########## Wet season 2023 data #######

# filter only march data
foraging_bocas_wet <- bats_behaviors%>%
  filter(date >="2022-03-31")

# create a list with splitting by ID
foraging_bocaswet_ls <- split(foraging_bocas_wet, foraging_bocas_wet$ID)

foraging_bocaswet_ls <- foraging_bocaswet_ls[names(foraging_bocaswet_ls) %in% c("PHYL11_2023-08-15", "PHYL11_2023-08-16", "PHYL11_2023-08-17", "PHYL11_2023-08-18", "PHYL16_2023-08-14", "PHYL16_2023-08-15",  "PHYL25_2023-08-14", "PHYL25_2023-08-15", "PHYL25_2023-08-16", "PHYL25_2023-08-17", "PHYL25_2023-08-18", "PHYL28_2023-08-17", "PHYL28_2023-08-15", "PHYL7_2023-08-16", "PHYL7_2023-08-17", "PHYL7_2023-08-18", "PHYL9_2023-08-14", "PHYL9_2023-08-15", "PHYL9_2023-08-16", "PHYL9_2023-08-17", "PHYL9_2023-08-18") == TRUE]


# find the appropiate eps to calculate cluster using dbscan
lapply(foraging_bocaswet_ls, function(x){
  dbscan::kNNdistplot(as.matrix(x[,c("x","y")]), k =  3)
  abline(h = 50, lty = 2)
})

set.seed(123)

# compute DBSCAN using fpc package for multiple individuals
db_wet <- lapply(foraging_bocaswet_ls, function(id){
  db <- fpc::dbscan(as.matrix(id[,c("x","y")]), eps = 50, MinPts = 3, method = "hybrid")
  return(db)
})

# plot cluster of dbscane using lat and long in UTM
pdf(file="C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Cluster/clusterdbscn_wet.pdf")
lapply(1:length(db_wet), function(i){
  idname <- names(db_wet[i])
  plot(db_wet[[idname]], foraging_bocaswet_ls[[idname]][,c("x","y")], main = idname, frame = FALSE)
})
dev.off()

# plot cluster of dbscan using diffferent function
library("factoextra")
pdf(file="C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Cluster/clusterplot_wet.pdf")
lapply(1:length(db_wet), function(i){
  idname <- names(db_wet[i])
  fviz_cluster(db_wet[[idname]], foraging_bocaswet_ls[[idname]][,c("x","y")], geom = "point", main = idname)
})
dev.off()

#include clustering column to the data frame
foraging_bocaswet_ls <- lapply(1:length(db_wet), function(i){
  idname <- names(db_wet[i])
  foraging_bocaswet_ls[[idname]]$cluster <- db_wet[[idname]]$cluster
  return(foraging_bocaswet_ls[[idname]])
})


names(foraging_bocaswet_ls) <-  names(db_wet)

#foraging_bocaswet_ls <- foraging_bocaswet_ls[c(-15, -21)]

library(mapview)
mapview::mapView(foraging_bocaswet_ls[[19]], xcol="location_long", ycol="location_lat", zcol="cluster", legend=F, crs="EPSG:4326")


#remove cluster which are zero
foraging_bocaswet_ls <- lapply(foraging_bocaswet_ls, function(x){
  data <-  x[x$cluster!=0,]
  return(data)
})

#foraging_bocaswet_ls[[6]] second cluster belongs to the 1st
#foraging_bocaswet_ls[[12]] check
#remove foraging_bocaswet_ls[[15]]
#remove foraging_bocaswet_ls[[21]]

############## Merge clustering lists ###########

# convert to dataframe
cluster_feb <- do.call(rbind,foraging_bocasfeb_ls)
cluster_march <- do.call(rbind,foraging_bocasmarch_ls)
cluster_wet <- do.call(rbind,foraging_bocaswet_ls)

# merge dataframes
cluster_all <- rbind(cluster_feb, cluster_march, cluster_wet)
cluster_all$year_cave_f<- factor(cluster_all$year_cave, levels=c("2022_lagruta_Feb", "2022_ajcave",    "2023_ajcave"), labels=c("dry 2022-1", "dry 2022-2",  "wet 2023"))

summary_clusters <- cluster_all %>%
  group_by(year_cave_f, tag_local_identifier, date)%>%
  dplyr::summarise(mean_cluster=mean(cluster), sd_cluster=sd(cluster))

summary_clusters_days <- summary_clusters %>%
  group_by(tag_local_identifier)%>%
  dplyr::summarise(mean_cluster=mean(mean_cluster), count = n())

save(cluster_all, file = "C:/Users/Laura/Desktop/Hastatus/Analysis/Cluster_All.RData")


#plot cluster
cluster_plot <- ggplot(aes(x= year_cave_f,y=cluster, fill=year_cave_f), data=cluster_all) +
  geom_boxplot(alpha = 0.5) +
  #geom_point(position = position_jitter(seed = 1, width = 0.2)) +
  scale_fill_manual(values=c("#756BB1", "#21918c","#F0E442"))+
  #geom_jitter(aes(y=cluster), position = position_jitter(width = 0.2, height = 0.5))+
  stat_summary(fun = mean, color = "black") +
  stat_summary(
    fun.min = function(x) mean(x) - sd(x), 
    fun.max = function(x) mean(x) + sd(x), 
    geom = "errorbar",
    color = "black",
    width = .3
  )+
  ylab("No. of foraging \n patches")+
  xlab("Period")+
  guides(fill="none")+
  theme_classic()+
  theme(legend.position = "none", axis.title = element_text(size=20), axis.title.x = element_text(size = 20), axis.title.y=element_text(size=20), axis.text.y = element_text(size=14), axis.text.x = element_text(size=15))

cluster_plot 

ggsave(file="C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Cluster/foraging_patches_all.pdf")


cluster_mean <- cluster_all%>%
  group_by(year_cave_f, ID)%>%
  dplyr::summarise(no_cluster=n_distinct(cluster), meanpatches=mean(cluster), sdpatches=sd(cluster))


#plot cluster
cluster_id <- ggplot(aes(x=mean_cluster,y=tag_local_identifier, color=year_cave_f), data=summary_clusters) +
  #geom_boxplot(alpha = 0.5) +
  geom_point(aes(alpha=year_cave_f)) +
  scale_color_manual(values=c("#756BB1", "#21918c","#F0E442"), name="Period", labels=c("Dry 2022-1", "Dry 2022-2","Wet 2023"))+
  scale_alpha_manual(values = c(0.3, 0.3,0.3))+
  stat_summary(aes(color=year_cave_f),fun = mean) +
  stat_summary(aes(color=year_cave_f),
               fun.min = function(x) mean(x) - sd(x), 
               fun.max = function(x) mean(x) + sd(x), 
               geom = "errorbar",
               width = .3
  )+
  ylab("Individuals")+
  xlab("No. of foraging patches")+
  theme_classic()+
  guides(alpha="none")+
  theme(legend.position = "bottom", axis.title = element_text(size=20), axis.title.x = element_text(size = 20), axis.title.y=element_text(size=20), axis.text.y = element_text(size=14), axis.text.x = element_text(size=14))

cluster_id


#overlap and foraging patches
library(patchwork)

ggsave(file="C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Cluster/foraging_patches_byid.pdf", width = 10, height = 10)

### check all cluster by id and day
lapply(split(cluster_all, cluster_all$tag_local_identifier), function(x){
  ggplot(aes(x= location_long,y=location_lat, color=as.factor(date), shape=as.factor(cluster)), data=x) +
    geom_point()+
    ggtitle(unique(x$tag_local_identifier))
})


#### Test if the number of foraging patches change between periods

# Fit a Poisson mixed model
model <- glm(no_cluster ~ year_cave_f , 
             data = cluster_mean, 
             family = "poisson")

# Summarize the model
summary(model)

plot(model)

################################################################################
# Calculate residual deviance and degrees of freedom
deviance_value <- sum(residuals(model, type = "pearson")^2)
df_residual <- df.residual(model)

# Dispersion ratio
dispersion_ratio <- deviance_value / df_residual
dispersion_ratio

library(MASS)
library(lme4)
library(emmeans)

# Fit a Negative Binomial mixed model
model_nb <- glmer.nb(no_cluster ~ year_cave_f + (1 | ID), 
                     data = cluster_mean)
car::Anova(model_nb)

plot(model_nb)
# Post-hoc pairwise comparisons
emmeans(model_nb, pairwise ~ year_cave_f)



######################################################################################
####view clusgters
library(mapview)

# Plot clusters on a map
mapview::mapView(cluster_all, xcol = "location_long", ycol = "location_lat", zcol = "cluster", legend = TRUE, crs = "EPSG:4326")

str(cluster_all)
colnames(cluster_all)

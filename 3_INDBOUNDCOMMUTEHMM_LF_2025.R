library(ctmm)
library(ggplot2)
library(sf)
library(suntools)
library(plyr)
library(ggspatial)
library(geosphere)
library(lubridate)
library(momentuHMM)
library(viridisLite)
library(terra)


proj.ll <- '+proj=longlat +datum=WGS84'

cave.loc <- data.frame(
  cave=c('lagruta', 'ajcave', 'muddycave'),
  long=c(-82.271541, -82.274955, -82.264753),
  lat=c(9.396448, 9.440312, 9.387233)
)

adm <- rbind(st_read('C:/Users/Laura/Desktop/Hastatus/Analysis/von marielle kontrolliert/gadm41_PAN_shp/gadm41_PAN_0.shp', quiet=T),
             st_read('C:/Users/Laura/Desktop/Hastatus/Analysis/von marielle kontrolliert//gadm41_CRI_shp/gadm41_CRI_0.shp', quiet=T))

coastline <- st_union(adm)

library(terra)

#mask <- st_transform(coastline, st_crs(proj.utm))
#mask <- rasterize(vect(mask), y=rast(extent=ext(c(50000, 750000, 750000, 1300000)), resolution=c(100,100)), values=1, background=0)

#crs(mask) <- proj.utm
#d2coast <- distance(mask, vect(st_transform(coastline, st_crs(proj.utm))))
#d2coast <- log1p(d2coast/1000)

#writeRaster(d2coast, filename='output/d2coast_100m.tif', filetype='GTiff')

# Load bats_behaviors dataset
load("C:/Users/Laura/Desktop/Hastatus/Analysis/GPS Tracks/Phyllostomus_HMMbehaviors.RData")

# rename caves
bats_behaviors$cave[bats_behaviors$cave=='LG'] <- 'lagruta'
bats_behaviors$cave[bats_behaviors$cave=='MT'] <- 'ajcave'

# remove columns that contain no data
bats_behaviors <- bats_behaviors[,apply(bats_behaviors, 2, function(x){any(!is.na(x))})]

# assign season
bats_behaviors$season <- ifelse(bats_behaviors$month %in% c('Aug', 'Dec'), 'wet', 'dry')

# assign "day" by calculating time of day relative to solar noon
p <- st_as_sf(bats_behaviors, coords=c('location_long', 'location_lat'), crs=st_crs(proj.ll))
noon <- solarnoon(p, bats_behaviors$timestamp, POSIXct.out=T)

# fractional hours after noon
bats_behaviors$tod <- as.numeric(difftime(bats_behaviors$timestamp, noon$time, units = 'h'))%%24

# split individual tracks into separate days
bats_behaviors <- ddply(bats_behaviors, 'individual_id', function(x){
  x$day <- c(0, cumsum(diff(x$tod)<0)) + 1
  return(x)
})

# reprojecting everything (UTM zone 17N)
proj.utm <- '+proj=utm +zone=17 +ellps=GRS80 +units=m +no_defs +type=crs'
mask <- st_transform(coastline, st_crs(proj.utm))

p <- st_as_sf(bats_behaviors, coords=c('location_long', 'location_lat'), crs=st_crs(proj.ll))
p <- st_transform(p, st_crs(proj.utm))
bats_behaviors$x.utm <- st_coordinates(p)[,1]
bats_behaviors$y.utm <- st_coordinates(p)[,2]

## check sampling intervals
check.dt.before <- ddply(bats_behaviors, 'ID', function(x){
  data.frame(dt=diff(as.numeric(x$timestamp)))
})

#ggplot(check.dt.before, aes(x=dt)) +
 # geom_histogram(fill='grey90', colour='grey20') + 
  #scale_y_sqrt() + scale_x_sqrt(breaks=c(0,120,1200,3600,7200,14400,43200)) +
  #labs(x='Sampling interval (seconds)') +
  #theme_light()

bats.reg <- crawlWrap(bats_behaviors, timeStep=120, coord=c('x.utm', 'y.utm'), Time.name='timestamp')

save(bats.reg, file='C:/Users/Laura/Desktop/Hastatus/Analysis/von marielle kontrolliert/240411_bats_regularised_crawl.RData')

# prepare cave locations for angle calculation
p.caves <- st_as_sf(cave.loc, coords=c('long', 'lat'), crs=st_crs(proj.ll))
p.caves <- st_transform(p.caves, st_crs(proj.utm))
caves <- as.matrix(st_coordinates(p.caves))
dimnames(caves)[[1]] <- cave.loc$cave

# drop previously computed step ang angle columns to avoid conflicts with prepData()-function
bats.reg$crwPredict <- bats.reg$crwPredict[-which(names(bats.reg$crwPredict) %in% c('step', 'angle'))]

bats.reg$crwPredict <- ddply(bats.reg$crwPredict, 'ID', function(x){
  # calculate time of day relative to solar noon
  p <- st_as_sf(x, coords=c('mu.x', 'mu.y'), crs=st_crs(proj.utm))
  noon <- solarnoon(p, x$timestamp, POSIXct.out=T)
  x$tod <- as.numeric(difftime(x$timestamp, noon$time, units = 'h'))%%24
  
  # annotate locations with distance to land
  x$d2coast <- extract(d2coast, vect(p))$layer
  
  # assign cave
  x$cave <- unique(x$cave[!is.na(x$cave)])
  return(x)
})

# convert data to momentuHMM format
bats <- prepData(bats.reg, 
                 # coordNames = c('x.utm', 'y.utm'), 
                 # covNames=c('cave'), 
                 type = 'UTM', 
                 centers = caves)#, 
# spatialCovs = list(mask=raster(as.factor(mask))))

# make new angle covariate choosing the angle to the respective cave for each individual
bats$cave.angle <- unlist(lapply(1:nrow(bats), function(j){
  keep <- ifelse(bats$cave[j]=='lagruta', bats$lagruta.angle[j], 
                 ifelse(bats$cave[j]=='ajcave', bats$ajcave.angle[j], bats$muddycave.angle[j]))
}))

# make new distance covariate choosing the angle to the respective cave for each individual
bats$cave.dist <- unlist(lapply(1:nrow(bats), function(j){
  keep <- ifelse(bats$cave[j]=='lagruta', bats$lagruta.dist[j], 
                 ifelse(bats$cave[j]=='ajcave', bats$ajcave.dist[j], bats$muddycave.dist[j]))
}))

# # some more preparatory steps
# set steps exceeding what would be expected at a speed of 40 m/s to NA
bats$step[bats$step>((120*40))] <- NA

# time of day as covariate on the transition probability matrix
tpm.formula <- ~cosinor(tod, 24)

# fit simple model with 3 states and starting
mod.smpl <- fitHMM(data=bats,
                   nbStates=3, # number of states
                   dist=list(step='gamma', cave.angle='wrpcauchy'), # distributions for observations
                   estAngleMean=list(cave.angle=TRUE), # estimate mean angle for angle to cave?
                   Par=list(step=c(0.07,1.15,1.40, # starting parameters
                                   0.1,0.5,0.75),
                            cave.angle=c(0, pi, 0, 
                                         0.3,0.7,0.7)),
                   formula=tpm.formula, # formula for the transition probability matrix
                   stateNames=c('foraging','outbound','inbound')) # names for movement states

# extend formula on tpm
tpm.formula <- ~state1(d2coast) + cosinor(tod, 24)

# fix transitions so constrain transitions to foraging above water
# fix transitions
fix.beta <- matrix(c(NA,NA, NA,-100, NA,-100,
                     # NA,NA, NA,NA,   NA,NA,
                     rep(NA, 12),
                     NA,NA, -100,-100, -100,-100), nrow=4,byrow=T)


# Identify inbound and outbound commutes based on cave angle and distance
inbound_commute <- bats[bats$cave.angle < pi/4 & bats$cave.dist < 1000,]
outbound_commute <- bats[bats$cave.angle > pi/4 & bats$cave.dist > bats$cave.dist[1],]

# Save the data frame
save(inbound_commute, file = "inbound_commute.RData")
save(outbound_commute, file = "outbound_commute.RData")
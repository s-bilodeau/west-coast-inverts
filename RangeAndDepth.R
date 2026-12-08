#clear environment
rm (list=ls())

#set working directory
setwd()

#load packages
library(tidyverse)
library(rgbif)
library(terra)
library(sf)
library(isoraster) #for generating isobands in terra

#this script builds off the initial steps from the WestCoastGBIF.R script
#run that script first to generate the .RDS file utilized in this script
#this script is focused on summarizing range and depth data for only those species remaining 
#after the filtering from WestCoastGBIF.R

#read in the saved data from the WestCoastGBIF.R script
occ_short <- readRDS("cropped_occ_with_depth.rds") 
#this .RDS file is not included in the GitHub repo due to size, 
#so you will have to generate it yourself the first time

#read in the list of filtered species (with deep and terrestrial species removed)
spp <- read.csv("AllWestCoastSppSummarized.csv") 

#remove all observations for species not on the filtered list
occ_filtered <-  occ_short[occ_short$taxonKey %in% spp$taxonKey,]

#clean up environment (only necessary if memory is limited)
#rm(occ_short)

### snap observations to their nearest point along the coastline (for binning) ###

#read in raster with depth/elevation for the northeast Pacific (Panama up to Alaska)
#this is from the ETOPO 2022 Arc Minute Scale Ice Surface Topology model
r <- rast("ETOPO2022NEPacificIceSurfaceArcMinute.tiff", drivers="GTiff") #GeoTIFF from the Ice Surface version of the 2022 ETOPO 60 arc second (1 arc minute) model
#this raster's CRS is latlon WGS84, EPSG 4326
#GBIF data/coordinates uses this same CRS (EPSG 4326) by default, which is very convenient!

#constrain latitudinal extent more explicitly (this goes from Cabo San Lucas to Cape Flattery)
e <- ext(-127.66666999999998, -109.8927, 22.1, 48.3952) #xmin and ymin are existing values for r
r <- crop(r, e)

#plot cropped r with isoclines/isobaths (this is a visual check only)
#plot(r)
#contour(r, add=TRUE)

#create a contour line (vector) at elevation = 0 and plot
coast <- isoline_terra(r, line=0)
#plot(r)
#plot(coast, add=TRUE)

#convert coast line to sf format and interpolate points along it every 100 km 
csf <- st_as_sf(coast)
csfs <- st_cast(csf, "LINESTRING") #NOTE: only the top row here is the line we actually want; the rest are small islands/fragments
csfm <- st_as_sfc(csfs[1,])

#check length of coastline
st_length(csfm) #5124388 m, so mapping points every 100km might make sense (giving ~51 pts total)

#sample every 100km along the coast (these will be our range boundary bins)
#since our current CRS (EPSF 4326) uses unit degrees and we want to use meters, we will transform this to EPSF 3857 (still WGS 84)
pts <- st_line_sample(st_transform(csfm, 3857), density=1/100000) #one per 100km or 100,000m

#now transform the pts back to the original CRS
ptsd <- st_transform(pts, 4326)

#we can plot these to see that the points do appear evenly spaced along the coastline vector
plot(r)
plot(coast, add=TRUE)
plot(csfm, add=TRUE, lwd=3)
plot(ptsd, add=TRUE, lwd=2)

#it looks like the points from Pappalardo et al. 2015 do dip into bays but not into, e.g., rivers, so they may have been placed by hand
#our (automated) points tend to "bunch up" wherever the coastline is less straight, resulting in piles of closely-spaced points in bays and inlets
#but the natural break points as bays turn into, e.g., rivers or wetlands eliminate most of the areas that we would otherwise need to edit out,
#so the coastline vector is likely fine "as-is"

#the following chunk of code is just for plotting labeled points 
#and can be skipped if figure generation is not the goal

      ##let's label points from south to north
      #id <- seq(from = 100, to = 6300, by = 100) #create a vector of 100km distances along the coast for 63 points
      #id[seq(2, length(id), 2)] <- NA #set every other value to NA (for readability)
      #id[c(7,11,13,39,57,59)] <- NA #manually edit additional points with the most overlap
      #id[58] <- 5800
      #id[8] <- 800
      #
      ##convert our points into a more terra-friendly format for plotting
      #crds_c <- vect(crds(vect(ptsd)))
      #
      ##create a copy of the points offset to the west for labeling
      #crds_w <- shift(crds_c, dx=-1.5, dy=0)
      #
      #plot(r)
      #plot(coast, add=TRUE)
      #plot(csfm, add=TRUE, lwd=2)
      #points(crds_c, lwd=3, pch=1)
      #text(crds_w, id, jitter=1)

      
#now, let's snap GBIF observations to the coastline vector, 
#then measure the distance position (south to north) that each observation falls along that vector

#convert coast vector into sf format
v <- st_as_sf(csfm, st_crs=4326) 
      
#the indented code blocks below are for testing/demonstration purposes only 

      ##let's make some fake observation points to test:
      #d <- data.frame(x=c(-114.80,-121.28,-124.03), y=c(28.58,35.33,46.07))
      #d <- st_as_sf(d, coords=c("x", "y"), crs=4326)
      #
      ##plot points to check
      #plot(r) #raster (full color shading)
      #plot(coast, add=TRUE) #add coastine (elevation = 0 isobath)
      #plot(csfm, add=TRUE, lwd=3) #add simplified along-coast vector (south to north) in bold
      #points(d, col="red", lwd=3) #add fake observations in red

#convert all occurrence points to sf format
all_points  <-  st_transform(st_as_sf(occ_filtered[,c("gbifID", "decimalLatitude", "decimalLongitude")], 
                                            coords=c("decimalLongitude", "decimalLatitude"), crs=4326), st_crs(v)) 
      
#we will use this workflow from https://stackoverflow.com/a/72267454
#posted by hugh-allan, modified by community. See post 'Timeline' for change history
#retrieved 2026-12-07, License - CC BY-SA 4.0

#let's find the snapped points, AKA the closest point on the coastline vector to each starting set of coordinates
all_points %>% 
  mutate(
    my_linestring = st_nearest_points(geometry, v),
    distance=st_length(my_linestring), #this will let us detect points very far inland/offshore
    closest_point = st_cast(my_linestring, 'POINT')[seq(2, nrow(.)*2, 2)],
  ) %>% 
  {. ->> closest_points} #this will take a while to run!

#plot to check it out (do not try to plot this with all occurrences at once; subset as needed)
#ggplot()+
#  geom_sf(data = v, col = 'red')+ #coastline
#  geom_sf(data = all_points, shape = 1)+ #original points
#  geom_sf(data = closest_points$my_linestring, linetype = 'dotted')+ #connect original and snapped points
#  geom_sf(data = closest_points$closest_point, shape = 1, col = 'blue') #snapped points
      
#save snapped points as an RDS file to avoid hours of re-running this
saveRDS(closest_points, "snapped_points.RDS")

#read in the RDS file of snapped points (if this is not your first time running this script)
#closest_points <- readRDS("snapped_points.RDS") #these points are stored in sfc POINT format

#let's add these snapped points to the occurrence data
occ_filtered$snap <- closest_points$closest_point

#also add distance of snap (for filtering out points far off the coast/inland)
occ_filtered$snap_dist <- closest_points$distance

#clean up environment (only necessary if memory is limited)
#rm(closest_points, all_points)

#plot snapped points over coastline vector to check (not all at once!)
s <- st_as_sf(occ_filtered[1:50,52], crs=4326) #take the first 50 points
plot(r) #raster (full color shading)
plot(coast, add=TRUE) #add coastine (elevation = 0 isobath)
plot(v, add=TRUE, col="black", lwd=3) #add simplified along-coast vector (south to north) in bold
points(s, col="red", lwd=3) #add some observations in red (now snapped to coast)
#points(st_as_sf(occ_filtered[1:50,c("decimalLatitude", "decimalLongitude")], #original points
                #coords=c("decimalLongitude", "decimalLatitude"), crs=4326), col="blue", lwd=3)

#let's remove any observations with a snap distance >100km (100,000m)
occ_filtered$snap_dist <- as.numeric(occ_filtered$snap_dist) #convert snap distance from units (m) to numeric
occ_filtered <- occ_filtered[-which(occ_filtered$snap_dist>=100000),] #remove rows with distant snaps


#now that we have our points snapped to the coastline, 
#we will measure how far along that vector (south to north) each point falls

#make sf versions of both snapped points and coastline vector with the same, m distance-based CRS
line <- st_transform(csfm, 3857)
csnap <- st_as_sfc(st_as_sf(occ_filtered[,"snap"], crs=4326)) #this line and the next can be run in chunks (e.g., rows 1:50000) to save memory on the next steps
snaps <- st_transform(csnap, "EPSG:3857") #attempting to directly transform the sfc that is occ_filtered$snap results in empty geometries for some reason!

#measure along the coastline vector to each point (do this once for each chunk if dividing work to same RAM)
dist <- st_line_project(line, snaps, normalized=FALSE) #this is very memory-intensive; 500,000 rows of data requires 70-80 GB of RAM

#the below code is to assist in "chunking" the above operation to avoid too much active memory usage
#saveRDS(dist, "dist1.RDS") #run this line once per chunk; each list of distances only eats ~4MB of storage once made
#
#dist9 <- readRDS("dist9.RDS") #4,000,001 : 4,484,964
#dist8 <- readRDS("dist8.RDS") #3,500,001 : 4,000,000
#dist7 <- readRDS("dist7.RDS") #3,000,001 : 3,500,000
#dist6 <- readRDS("dist6.RDS") #2,500,001 : 3,000,000
#dist5 <- readRDS("dist5.RDS") #2,000,001 : 2,500,000
#dist4 <- readRDS("dist4.RDS") #1,500,001 : 2,000,000
#dist3 <- readRDS("dist3.RDS") #1,000,001 : 1,500,000
#dist2 <- readRDS("dist2.RDS") #500,001 : 1,000,000
#dist1 <- readRDS("dist1.RDS") #1 : 500,000 (rows)
#
#dists <- c(dist1, dist2, dist3, dist4, dist5, dist6, dist7, dist8, dist9)

occ_filtered$dist_km <- dists/1000 #initial measurement produces distances in m, so we divide by 1000 to get km

#the steps above take time and memory, so let's save the current version of the dataset
saveRDS(occ_filtered, "occWithDistance.RDS")

#read in save file to avoid running the above
#occ_filtered <- readRDS("occWithDistance.RDS")

#compare filtered, snapped data to the spp list in case any additional offshore/terrestrial species were excluded by location
spp <- spp[spp$taxonKey %in% occ_filtered$taxonKey,] #removes an additional 50+ spp from the list

#save a copy of the updated spp list
write.csv(spp, "AllWestCoastSppSummarized.csv", row.names=FALSE)

#let's get the kernal density based on distance along the coast and scale each observation accordingly
#with width=75, n should be the length of the coastline vector, divided by 75km
#n <- (as.numeric(st_length(line))/75000)
den <- density(occ_filtered$dist_km, width=75) #we are using width of 75km after Pappalardo et al. 


occ_filtered$denwt <- 1/#divide each occurrence by the density of occurrences at that location

#using the number of species-specific observations (occurrences) and the total occurrences at this point, we will weight each species and filter out range extremes

spp$wt <- spp$count/(nrow(occ_filtered)/as.numeric(st_length(line))) #add a column for weighting each species
#calculate 1.5% of the weighted occurrences for each species (this number of occurrences will be shaved off the range ends)
#for each species, order occurrences by alongshore distance (dist_km), then remove the n lowest and highest rows, where n is wt1.5



############ Code Below is for getting depth and range values for all remaining species and is currently incomplete ############
#
####summarize observations by species, recording the min, max, and median depth for each species (by both measurement systems) and the number of observations###
#  
##(we will eventually also want north/south boundaries, but not until we further constrain our area of interest)
##NOTE: there are many rows where individualCount is a value <1, so we won't attempt to quantify observed individuals this way 
#  
##summarize with max depths
#spp <- occ_short[,c(5,6,13,28,34,51)] %>% #phylum, class, scientificName, individualCount, depth, taxonKey, ETOPO2022NEPacificIceSurfaceArcMinute (AKA depth from bathymetry)
#  group_by(taxonKey, scientificName, phylum, class) %>%
#  summarize(
#    across(matches("depth|ETOPO2022NEPacificIceSurfaceArcMinute"), max, na.rm=T),
#    obs=n()
#  )
##summarize with min depths
#sppmin <- occ_short[,c(5,6,13,28,34,51)] %>% #phylum, class, scientificName, depth, taxonKey, ETOPO2022NEPacificIceSurfaceArcMinute (AKA depth from bathymetry)
#  group_by(taxonKey, scientificName, phylum, class) %>%
#  summarize(
#    across(matches("depth|ETOPO2022NEPacificIceSurfaceArcMinute"), min, na.rm=T),
#    obs=n()
#  )
##summarize with median depths
#sppmed <- occ_short[,c(5,6,13,28,34,51)] %>% #phylum, class, scientificName, depth, taxonKey, ETOPO2022NEPacificIceSurfaceArcMinute (AKA depth from bathymetry)
#  group_by(taxonKey, scientificName, phylum, class) %>%
#  summarize(
#    across(matches("depth|ETOPO2022NEPacificIceSurfaceArcMinute"), median, na.rm=T),
#    obs=n()
#  )
##rename columns and join max and min depth summaries
#names(spp) <- c("taxonKey",  "scientificName", "phylum", "class", "GBIF_depth_max", "ETOPO_depth_max", "Observations")
#names(sppmin) <- c("taxonKey",  "scientificName", "phylum", "class", "GBIF_depth_min", "ETOPO_depth_min", "Observations")
#names(sppmed) <- c("taxonKey",  "scientificName", "phylum", "class", "GBIF_depth_med", "ETOPO_depth_med", "Observations")
#spp <- left_join(spp, sppmin)
#spp <- left_join(spp, sppmed)
#
#
#
##our summarize function may have re-introduced some Inf values, despite filtering for them earlier, so let's remove those!
#spp25$GBIF_depth_min[is.infinite(spp25$GBIF_depth_min)] <- NA 
#spp25$GBIF_depth_med[is.infinite(spp25$GBIF_depth_med)] <- NA    
#spp25$GBIF_depth_max[is.infinite(spp25$GBIF_depth_max)] <- NA    
#
#
#hist(spp25$GBIF_depth_med) #most remaining species have a median depth of 500m or less
#shallow <- spp25[which(spp25$GBIF_depth_med<50),] 
#hist(shallow$GBIF_depth_med) #while many shallower spp have median depth <20m, 
##there is no clear bimodal distribution like Pappalardo et al. describe in their data







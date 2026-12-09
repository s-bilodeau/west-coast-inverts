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
#saveRDS(closest_points, "snapped_points.RDS")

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
#saveRDS(occ_filtered, "occWithDistance.RDS")

#read in save file to avoid running the above
#occ_filtered <- readRDS("occWithDistance.RDS")

#compare filtered, snapped data to the spp list in case any additional offshore/terrestrial species were excluded by location
spp <- spp[spp$taxonKey %in% occ_filtered$taxonKey,] #removes an additional 50+ spp from the list

#save a copy of the updated spp list
#write.csv(spp, "AllWestCoastSppSummarized.csv", row.names=FALSE)

#let's get the kernel density based on distance along the coast and scale each observation accordingly
coast_length <- as.numeric(st_length(line))/1000 #create a coastline length value we can reference
den <- density(occ_filtered$dist_km, width=75, from=0, to=coast_length) #we are using width of 75km after Pappalardo et al.;
#we will keep the default n=512 for now
plot(den) #visualize density (most sampling appears to happen in the middle of our study region)

#for each observation, get the corresponding kernel density estimation for the closest x (distance along the coast)
#we are using a solution from https://stackoverflow.com/a/43472391
#posted by asachet, modified by community. See post 'Timeline' for change history
#retrieved 2026-12-08, License - CC BY-SA 3.0
cuts <- c(-Inf, den$x[-1]-diff(den$x)/2, Inf) #make a list of breakpoints between the elements of den
occ_filtered$kde <- cut(occ_filtered$dist_km, breaks=cuts, labels=den$x) #bin distance along the coast into the intervals from den
occ_filtered$denwt <- 1/as.numeric(as.character(occ_filtered$kde)) #divide each occurrence by the density of occurrences at that (approximate) location

#calculate 1.5% of the weighted occurrences for each species (this number of occurrences will be shaved off the range ends)
#for each species, order occurrences by alongshore distance (dist_km), then remove the n lowest and highest rows, where n is wt1.5
#occ_dist <- occ_filtered[order(occ_filtered$dist_km, decreasing=FALSE),] #create a copy of the occurrence data sorted by distance

#we are going to skip the above step for now and focus on getting our range edges worked out,
#then return to tweak those edges as needed

#group by species and summarize count, adjusted count (from the denwt column), min/max/median depth, and min/max/median range distance
summary <- occ_filtered %>%
  group_by(taxonKey, scientificName, phylum, class) %>%
  summarize(depth_min = min(depth),
            depth_med = median(depth),
            depth_max = max(depth),
            dist_min = min(dist_km),
            dist_med = median(dist_km),
            dist_max = max(dist_km),
            obs_wt = sum(denwt),
            obs=n()
            )

#double-check any spp with a negative min depth (there should not be many at this stage!)
summary[which(summary$depth_min<0),]

#drop spp for which all depths are above sea level and further update the spp list
spp <- spp[-which(spp$taxonKey=="328BK"),] #removes one additional spp
#write.csv(spp, "AllWestCoastSppSummarized.csv", row.names=FALSE)

#smooth upper and lower range edges (we will use the same kernel width (75km) from our kde before)
upper <- density(summary$dist_max, width=75, from=0, to=coast_length) 
lower <- density(summary$dist_min, width=75, from=0, to=coast_length) 

#get coordinates for points at given distances along the coastline
cp <- st_line_interpolate(line, dist=c(0,1000000,2000000,3000000,4000000,5000000,6000000), normalized=FALSE) #distances in m, not km

#extract latitude from each point in the list
cp4326 <- st_transform(cp, crs=4326) #transform coordinates from crs 3857 back to crs 4326
cplat <- round(st_coordinates(cp4326)[,2],1) #get just latitude from transformed points (and round)

  #we can plot these to check that the crs and spacing are correct
  #plot(r)
  #plot(coast, add=TRUE)
  #points(cp4326, col="red")

  #to get/check coordinates for additional distances, use:
  #st_transform(st_line_interpolate(line, dist=), crs=4326) #remember, distance is in m

#plot range edges with labeling
      plot(upper, col="red", lwd=2, 
           main="Upper (Red) and Lower (Blue) Range Boundaries",
           xlab="Latitude (from distance along coast)",
           ylab="Species Density",
           xaxt="n" #suppress axis labels"
           )
      lines(lower, col="blue", lwd=2) #add lower bounds
      axis(1, at=c(0,1000,2000,3000,4000,5000,6000), labels=cplat) #add manual x-axis labels with (approximate) latitude, calculated above
      arrows(x0 =6000,
             y0 =0.0024,
             x1 =6000, 
             y1 =0.001,
             angle=15) #add Chelhalis River
      text(x =6000, y =0.0026, labels="Chehalis River")
      arrows(x0 =5210,
             y0 =0.0032,
             x1 =5210, 
             y1 =0.0007,
             angle=15) #add Alsea River
      text(x =5210, y =0.0034, labels="Alsea River")
      arrows(x0 =5030,
             y0 =0.0042,
             x1 =5030, 
             y1 =0.001,
             angle=15) #add Coos River
      text(x =5030, y =0.0044, labels="Coos River (Cape Arago)")
      arrows(x0 =4100,
             y0 =0.0033,
             x1 =4100, 
             y1 =0.0012,
             angle=15) #add Point Reyes
      text(x =4100, y =0.0035, labels="Point Reyes")
      arrows(x0 =3520,
             y0 =0.0028,
             x1 =3520, 
             y1 =0.001,
             angle=15) #add Monterey
      text(x =3520, y =0.0030, labels="Monterey Bay")
      arrows(x0 =2975,
             y0 =0.0043,
             x1 =2975, 
             y1 =0.0005,
             angle=15, lwd=2) #add Point Conception
      text(x =2950, y =0.0045, labels="Point Conception", lwd=2)
      arrows(x0 =2700,
             y0 =0.0049,
             x1 =2700, 
             y1 =0.0006,
             angle=15) #add Channel Islands
      text(x = 2700, y =0.0051, labels="Channel Islands")
      arrows(x0 =2550,
             y0 =0.0038,
             x1 =2550, 
             y1 =0.0025,
             angle=15) #add San Diego
      text(x = 2550, y =0.004, labels="San Diego")
      arrows(x0 =2350,
             y0 =0.003,
             x1 =2350, 
             y1 =0.001,
             angle=15) #add Cabo Banda
      text(x =2350, y =0.0032, labels="Cabo Banda")
      arrows(x0 =1355,
             y0 =0.0022,
             x1 =1355, 
             y1 =0.0012,
             angle=15) #add Punta Eugenia
      text(x =1355, y =0.0024, labels="Punta Eugenia")
      arrows(x0 =325,
             y0 =0.0032,
             x1 =325, 
             y1 =0.0008,
             angle=15) #add Magdalena
      text(x =325, y =0.0034, labels="Magdalena")
      
      
#plot species by phylum
      plotdat <- summary %>%
        group_by(phylum) %>%
        summarize(obs=n()) #count unique species by phylum 
      plotdat <- plotdat[order(plotdat$obs, decreasing=TRUE),] #order by frequency
      plotdat <- rbind(plotdat, c("Others", sum(plotdat[9:21,2]))) #pool those with <50 spp
      plotdat <- plotdat[-c(9:21),] 
      
      barplot(height=as.numeric(plotdat$obs), names.arg=plotdat$phylum, col="black", border=NA, space=0.05,
              xlab="Phylum", ylab="Total Species", ylim=c(0,1350), cex.lab=1.5)
      

      
# install.packages("circlize")
library(circlize)
library(ggplot2)
library(scatterpie)
library(dplyr)
library(tidyr)

#first let's get our data
#set our working directory
setwd("~/R_codes")

#import our stx alleles by location data (for Stx alleles with >= 500 sequences)
stx_500_location <- read.csv("VTEC_stx_alleles_500_location_260615.csv")

# Stx Data - Map with Pie Plots -------------------------------------------------
#now lets extract the world data
#world longitude and latitude - this contains the values
world <- map_data('world')

#find the centroids of the world regions so we plot in the middle of each region
library(sf)
#get the world map data
world_map <- map_data("world") %>% 
  st_as_sf(coords = c("long", "lat"), crs = 4326) # Set WGS84 projection

#group by region and combine polygons
world_sf <- world_map %>%
  group_by(region) %>%
  summarise(geometry = st_combine(geometry))

#compute centroids and extrac the coordinates
centroids <- st_centroid(world_sf)
centroid_coords <- st_coordinates(centroids)

#combine the region names with their centroid coordinates
world_centroids <- data.frame(
  region = centroids$region,
  long = centroid_coords[, "X"],
  lat = centroid_coords[, "Y"]
)

#append the longitude and latitude to our stx_location dataframe
stx_500_latlong <- stx_500_location %>%
  left_join(world_centroids %>% select(long,lat,region), by= c("Location" = "region"))

#Add lat and long values for anything that is missing
stx_500_latlong$lat[stx_500_latlong$Location == "United Kingdom"] <- 53.5500
stx_500_latlong$long[stx_500_latlong$Location == "United Kingdom"] <- -1.1743
stx_500_latlong$lat[stx_500_latlong$Location == "Korea"] <- 35.7424104
stx_500_latlong$long[stx_500_latlong$Location == "Korea"] <- 127.3347408
stx_500_latlong$lat[stx_500_latlong$Location == "Hong Kong"] <- 22.3027
stx_500_latlong$long[stx_500_latlong$Location == "Hong Kong"] <- 114.1772
stx_500_latlong$lat[stx_500_latlong$Location == "Czechia"] <- 49.8200
stx_500_latlong$long[stx_500_latlong$Location == "Czechia"] <- 15.4800
stx_500_latlong$lat[stx_500_latlong$Location == "France and Algeria"] <- 39.5000
stx_500_latlong$long[stx_500_latlong$Location == "France and Algeria"] <- 3.1500
#Modify the lat and long values for regions to make them fit nicely on our map
stx_500_latlong$lat[stx_500_latlong$Location == "Canada"] <- 60.000 #from 67.1423266
stx_500_latlong$long[stx_500_latlong$Location == "Canada"] <- -100.000 #from -87.378003
stx_500_latlong$lat[stx_500_latlong$Location == "Russia"] <- 62.00 #from 71.5629079
stx_500_latlong$long[stx_500_latlong$Location == "Russia"] <- 99.702679 #from 99.702679
stx_500_latlong$lat[stx_500_latlong$Location == "USA"] <- 40.000 #from 54.3267377
stx_500_latlong$long[stx_500_latlong$Location == "USA"] <- -102.000 #from -119.941984
stx_500_latlong$lat[stx_500_latlong$Location == "Chile"] <- -30.000 #from -44.9488242
stx_500_latlong$long[stx_500_latlong$Location == "Chile"] <- -72.252128 #from -72.252128
stx_500_latlong$lat[stx_500_latlong$Location == "India"] <- 23.6492768 #from 23.6492768
stx_500_latlong$long[stx_500_latlong$Location == "India"] <- 78.000 #from 83.573929


#filter out the stx data by Stx1 and Stx2
stx1_500 <- stx_500_latlong %>%
  filter(str_detect(Stx_allele, "Stx1")) %>% #pull out only the stx1 data
  arrange(Location)


# Stx1 data - map with pieplots -------------------------------------------

#how many stx1 alleles do we have?
unique(stx1_500$Stx_allele) #there are 8 stx1 alleles with over 500 sequence representatives

#we need a value column for scatterpie to work
stx1_500$value <- stx1_500$total_from_location_with_allele

#remove the countries that have all zeros - Burundi, Cuba, France and Algeria, 
stx1_500_filtered <- stx1_500 %>%
  group_by(Location) %>%
  filter(!(all(value[Stx_allele %in% c("Stx1a_15","Stx1a_19","Stx1a_30","Stx1a_36","Stx1a_9","Stx1c_12","Stx1c_26","Stx1d_4")] == 0))) %>%
  ungroup()

#also remove the "Not Provided" and South Korea rows (South Korea data is included with the Korea region)
stx1_500_filtered <- stx1_500_filtered %>%
  filter(Location != "Not Provided") %>%
  filter(Location != "South Korea")

#custom colour palettes
library(scales)
#colour palette for the stx1 alleles in the map
# Create a function that generates 5 colors from white -> base -> dark
my_palette <- colorRampPalette(c("white", "#1B9E77"))(20)
show_col(my_palette)

stx1_c8 <- c("#E7F4F0","#C3E5DB","#9FD6C5", #Stx1a_15, Stx1a_19, Stx1a_30
             "#87CBB7","#1B9E77", #Stx1a_36, Stx1a_9
             "#D95F02","#ECAF80",#Stx1c_12, Stx1c_26
             "#7570B3" #Stx1d_4
)

stx1map <- ggplot() +
  #geom_map(map=world,aes(long,lat,map_id=region),fill=NA,color="black") +
  geom_polygon(data=world, aes(x=long, y=lat, group = group),fill="grey95",color="black") +
  coord_fixed(1)+ 
  geom_scatterpie(aes(x=long, y=lat,
                      r=4,
                      group=Location),
                  alpha = 0.6,
                  data=stx1_500_filtered,
                  cols="Stx_allele",
                  long_format = TRUE) +
  scale_fill_manual(values = stx1_c8) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 12), axis.title.x = element_text(size = 14),
        axis.text.y = element_text(size = 12), axis.title.y = element_text(size = 14),
        legend.position = "top",
        legend.text = element_text(size = 12), legend.title = element_text(size = 15)
  ) +
  labs(x="Longitude",y="Latitude", fill="Stx1 Allele")

stx1map


# Stx1 data - chord diagram -----------------------------------------------

#pull out only the Stx1 data
library(stringr)
stx1_500 <- stx_500_location %>%
  filter(str_detect(Stx_allele, "Stx1")) %>% #pull out only the stx1 data
  filter(Location != "South Korea") %>% #remove the South Korea data, as this is included in the Korea category
  arrange(Location)

#remove the countries that have all zeros - , 
stx1_500_filtered <- stx1_500 %>%
  group_by(Location) %>%
  filter(!(all(total_from_location_with_allele[Stx_allele %in% c("Stx1a_15","Stx1a_19","Stx1a_30","Stx1a_36","Stx1a_9","Stx1c_12","Stx1c_26","Stx1d_4")] == 0))) %>%
  ungroup()

#convert to wide format
stx1_500_wide <-  stx1_500_filtered %>%
  arrange(Location) %>% #reorder dataframe alphabetically by country name
  pivot_wider( #make the df wide format
    id_cols = Stx_allele, 
    names_from = Location, 
    values_from = total_from_location_with_allele
  )

stx1_500_wide
row.names(stx1_500_wide) <- stx1_500_wide$Stx_allele
stx1_m <- as.matrix(stx1_500_wide)
stx1_m <- stx1_m[,-1]
mode(stx1_m) <- "numeric"

#customise a colour palette
colors2 <- c(Uruguay = "grey85", USA = "grey85",`Czech Republic` = "grey85", Canada = "grey85",
             France = "grey85", Argentina = "grey85", China = "grey85", Paraguay = "grey85",
             India = "grey85", Thailand = "grey85", Mexico = "grey85", Germany= "grey85",
             `United Kingdom`= "grey85", Italy = "grey85", Uganda = "grey85", Bangladesh = "grey85",
             Netherlands = "grey85", Peru = "grey85", `Burkina Faso` = "grey85",
             `Not Provided` = "grey85", Australia = "grey85", Cambodia = "grey85",
             Brazil = "grey85", Nigeria = "grey85", Ecuador = "grey85",
             Norway = "grey85",Ireland = "grey85",Cuba  = "grey85",Portugal = "grey85",
             Hungary = "grey85",Greece = "grey85",Spain = "grey85",Guyana = "grey85",
             Romania = "grey85",Japan = "grey85",Belgium = "grey85",Russia = "grey85",
             Honduras = "grey85",Denmark = "grey85",Ghana = "grey85",Nepal = "grey85",
             `New Zealand` = "grey85",Switzerland = "grey85",Rwanda = "grey85",
             Czechia = "grey85",Sweden = "grey85",`South Africa` = "grey85",
             Guadeloupe = "grey85",Guinea = "grey85", Bolivia = "grey85",Poland = "grey85",
             Korea = "grey85",Austria = "grey85",Slovenia = "grey85",Chile = "grey85",
             Philippines = "grey85",Finland = "grey85",Pakistan = "grey85",Kenya = "grey85",
             Syria = "grey85",Morocco = "grey85",Turkey = "grey85",`Hong Kong` = "grey85",
             Tanzania = "grey85",`United Arab Emirates` = "grey85",Burundi = "grey85",
             Georgia = "grey85",Israel = "grey85",Lebanon = "grey85",Iran = "grey85",
             Haiti = "grey85",`France and Algeria` = "grey85",Guatemala = "grey85",
             Stx1a_15="#E7F4F0", Stx1a_19="#C3E5DB", Stx1a_30="#9FD6C5", 
             Stx1a_36="#87CBB7", Stx1a_9="#1B9E77",
             Stx1c_12="#D95F02", Stx1c_26="#ECAF80", Stx1d_4="#7570B3") #"#95CC5E")

#create the chord diagram
#first reset the graphic parameters so it doesn't mess with our plot
circos.clear()

#add padding to the circle so the labels aren't cutoff - 0.3 means 30% of radius on all sides
circos.par(circle.margin = c(0.3, 0.3, 0.3, 0.3))

#create the and empty track containing the chords
chordDiagram(stx1_m, 
             grid.col = colors2, 
             annotationTrack = "grid", 
             #preAllocateTracks = list(track.height = max(strwidth(unlist(dimnames(stx1_m)))))
)

#add the track for stx1 alleles and regions
#Target and update the allocated track dynamically
circos.track(track.index = 1, panel.fun = function(x, y) {
  
  #Get the text string of the current sector
  sector.name = CELL_META$sector.index
  
  #Calculate coordinates for center positioning
  x_center = CELL_META$xcenter
  y_position = CELL_META$ylim[1]
  
  #Define formatting based on specific label conditions - if not in this list, labels are 90 degrees
  if (!(sector.name %in% c("USA", "United Kingdom", "Stx1a_9", "Stx1c_12"))) {
    # Rotate all other labels vertically (90 degrees outward)
    circos.text(
      CELL_META$xcenter, 
      CELL_META$ylim[2], #to move text further from the ring/track, increased from 1
      CELL_META$sector.index,
      labels = sector.name, 
      facing = "clockwise",   # Makes text run perpendicular to the circle
      niceFacing = TRUE,      # Flips text if it lands upside-down
      adj = c(0, 0.5),        # Left-align text relative to the start point
      cex = 0.7
    )
  } else {
    # Standard rule: Keep other labels horizontal
    circos.text(
      x = x_center, 
      y = y_position, 
      labels = sector.name, 
      facing = "inside",      # Keeps text running curved/parallel to the axis
      niceFacing = TRUE, 
      adj = c(0.5, -1.5),        # Center-align text, move it out of track = -1.5 value
      cex = 0.75
    )
  }
}, bg.border = "black") # Removes the track border for clean layout

#save the chord diagram using recordPlot function
stx1chord <- recordPlot()

#clear the graphics state
circos.clear()

#plot our object
stx1chord


# Stx2 data - map with pieplots -------------------------------------------

#filter out the stx data by Stx1 and Stx2
stx2_500 <- stx_500_latlong %>%
  filter(str_detect(Stx_allele, "Stx2")) %>% #pull out only the stx1 data
  arrange(Location)

#how many stx2 alleles do we have?
unique(stx2_500$Stx_allele) #there are 8 stx1 alleles with over 500 sequence representatives

#we need a value column for scatterpie to work
stx2_500$value <- stx2_500$total_from_location_with_allele

#remove the countries that have all zeros - Burundi, Cuba, France and Algeria, 
stx2_500_filtered <- stx2_500 %>%
  group_by(Location) %>%
  filter(!(all(value[Stx_allele %in% Stx_allele] == 0))) %>%
  ungroup()

#also remove the "Not Provided" and South Korea rows (South Korea is included in the Korea data)
stx2_500_filtered <- stx2_500_filtered %>%
  filter(Location != "Not Provided")  %>%
  filter(Location != "South Korea")

library(scales)
#colour palette for the stx2 alleles in the map

#the colours used for the phylogeny
grtr100cols <- c('#e6194b', #'#3cb44b', '#ffe119', #a, a-f-chimera, acd,
                 '#4363d8', #b 
                 '#f58231', '#911eb4',#'#000075', #c,d,dm-like,
                 '#46f0f0', '#f032e6',#'#000000', #e,f,f-like
                 '#bcf60c', #'#fabebe', '#008080', #g,h,i,
                 '#e6beff', #j
                 '#9a6324', #k,
                 #'#fffac8', '#800000', #l,m
                 '#aaffc3',#n
                 '#808000', '#ffd8b1',  '#808080', #o
                 '#ffffff'
)

# Create a function that generates n colors from white -> base -> dark
my_palette <- colorRampPalette(c("white", "#e6194b"))(30) #need 10 a's
show_col(my_palette)
print(my_palette)
my_palette <- colorRampPalette(c("white", "#46f0f0"))(5) #need 5
show_col(my_palette)
print(my_palette)

stx2_c24 <- c("#FAD7DF","#F7B7C7","#F6AFC0", #Stx2a_1,Stx2a_107,Stx2a_127
              "#F49FB4","#F28FA8","#F1809B", #Stx2a_128, Stx2a_153, Stx2a_16, 
              "#EE6889","#EC5076","#EA406A",#Stx2a_18, Stx2a_19, Stx2a_30
              "#E6194B", #Stx2a_6,
              "#DCE2F7","#BAC6F0","#98A9E9", #Stx2b_101,Stx2b_109,Stx2b_110
              "#768DE2","#4363D8",#,Stx2b_116, Stx2b_23
              "#FCDCC6","#FBD1B4","#F9BA8E","#F7A469","#F58231",#Stx2c_152,Stx2c_17,Stx2c_20,Stx2c_22,STx2c_7
              '#911eb4',#"#808080",#Stx2d_115
              "#D0FBFB","#46F0F0",#Stx2e_25,Stx2e_36
              "#f032e6"#Stx2f_89
)


stx2map <- ggplot() +
  #geom_map(map=world,aes(long,lat,map_id=region),fill=NA,color="black") +
  geom_polygon(data=world, aes(x=long, y=lat, group = group),fill="grey95",color="black") +
  coord_fixed(1)+ 
  geom_scatterpie(aes(x=long, y=lat,
                      r=4,
                      group=Location),
                  alpha = 0.7,
                  data=stx2_500_filtered,
                  cols="Stx_allele",
                  long_format = TRUE) +
  scale_fill_manual(values = stx2_c24) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 12), axis.title.x = element_text(size = 14),
        axis.text.y = element_text(size = 12), axis.title.y = element_text(size = 14),
        legend.position = "top",
        legend.text = element_text(size = 12), legend.title = element_text(size = 15)
  ) +
  labs(x="Longitude",y="Latitude",fill="Stx2 Allele") +
  guides(fill = guide_legend(nrow=3))

stx2map


# Stx2 data - chord diagram -----------------------------------------------

#convert to wide format
library(dplyr)
library(tidyr)
stx2_500_wide <-  stx2_500_filtered %>%
  arrange(Location) %>% #reorder dataframe alphabetically by country name
  pivot_wider( #make the df wide format
    id_cols = Stx_allele, 
    names_from = Location, 
    values_from = total_from_location_with_allele
  )

stx2_500_wide
row.names(stx2_500_wide) <- stx2_500_wide$Stx_allele
stx2_m <- as.matrix(stx2_500_wide)
stx2_m <- stx2_m[,-1]
mode(stx2_m) <- "numeric"
stx2_m

#customise a colour palette
colorsstx2 <- c(Uruguay = "grey85", USA = "grey85",`Czech Republic` = "grey85", Canada = "grey85",
             France = "grey85", Argentina = "grey85", China = "grey85", Paraguay = "grey85",
             India = "grey85", Thailand = "grey85", Mexico = "grey85", Germany= "grey85",
             `United Kingdom`= "grey85", Italy = "grey85", Uganda = "grey85", Bangladesh = "grey85",
             Netherlands = "grey85", Peru = "grey85", `Burkina Faso` = "grey85",
             `Not Provided` = "grey85", Australia = "grey85", Cambodia = "grey85",
             Brazil = "grey85", Nigeria = "grey85", Ecuador = "grey85",
             Norway = "grey85",Ireland = "grey85",Cuba  = "grey85",Portugal = "grey85",
             Hungary = "grey85",Greece = "grey85",Spain = "grey85",Guyana = "grey85",
             Romania = "grey85",Japan = "grey85",Belgium = "grey85",Russia = "grey85",
             Honduras = "grey85",Denmark = "grey85",Ghana = "grey85",Nepal = "grey85",
             `New Zealand` = "grey85",Switzerland = "grey85",Rwanda = "grey85",
             Czechia = "grey85",Sweden = "grey85",`South Africa` = "grey85",
             Guadeloupe = "grey85",Guinea = "grey85", Bolivia = "grey85",Poland = "grey85",
             Korea = "grey85",Austria = "grey85",Slovenia = "grey85",Chile = "grey85",
             Philippines = "grey85",Finland = "grey85",Pakistan = "grey85",Kenya = "grey85",
             Syria = "grey85",Morocco = "grey85",Turkey = "grey85",`Hong Kong` = "grey85",
             Tanzania = "grey85",`United Arab Emirates` = "grey85",Burundi = "grey85",
             Georgia = "grey85",Israel = "grey85",Lebanon = "grey85",Iran = "grey85",
             Haiti = "grey85",`France and Algeria` = "grey85",Guatemala = "grey85",
             Stx2a_1="#FAD7DF",Stx2a_107="#F7B7C7",Stx2a_127="#F6AFC0", #Stx2a_1,Stx2a_107,Stx2a_127
             Stx2a_128="#F49FB4",Stx2a_153="#F28FA8",Stx2a_16="#F1809B", #Stx2a_128, Stx2a_153, Stx2a_16, 
             Stx2a_18="#EE6889",Stx2a_19="#EC5076",Stx2a_30="#EA406A",#Stx2a_18, Stx2a_19, Stx2a_30
             Stx2a_6="#E6194B", #Stx2a_6,
             Stx2b_101="#DCE2F7",Stx2b_109="#BAC6F0",Stx2b_110="#98A9E9", #Stx2b_101,Stx2b_109,Stx2b_110
             Stx2b_116="#768DE2",Stx2b_23="#4363D8",#,Stx2b_116, Stx2b_23
             Stx2c_152="#FCDCC6",Stx2c_17="#FBD1B4",Stx2c_20="#F9BA8E",Stx2c_22="#F7A469",Stx2c_7="#F58231",#Stx2c_152,Stx2c_17,Stx2c_20,Stx2c_22,STx2c_7
             Stx2d_115='#911eb4',#Stx2d_115="#808080",#Stx2d_115
             Stx2e_25="#D0FBFB",Stx2e_36="#46F0F0",#Stx2e_25,Stx2e_36
             Stx2f_89="#f032e6")#Stx2f_89


#create the chord diagram
#first reset the graphic parameters so it doesn't mess with our plot
circos.clear()

#add padding to the circle so the labels aren't cutoff - 0.3 means 30% of radius on all sides
circos.par(circle.margin = c(0.3, 0.3, 0.3, 0.3))

#create the and empty track containing the chords
chordDiagram(stx2_m, 
             grid.col = colorsstx2, 
             annotationTrack = "grid", 
             #preAllocateTracks = list(track.height = max(strwidth(unlist(dimnames(stx1_m)))))
)

#add the track for stx1 alleles and regions
#Target and update the allocated track dynamically
circos.track(track.index = 1, panel.fun = function(x, y) {
  
  #Get the text string of the current sector
  sector.name = CELL_META$sector.index
  
  #Calculate coordinates for center positioning
  x_center = CELL_META$xcenter
  y_position = CELL_META$ylim[1]
  
  #Define formatting based on specific label conditions - if not in this list, labels are 90 degrees
  if (!(sector.name %in% c("USA", "United Kingdom", "Stx2c_17","Stx2a_1"))) {
    # Rotate all other labels vertically (90 degrees outward)
    circos.text(
      CELL_META$xcenter, 
      CELL_META$ylim[2], #to move text further from the ring/track, increased from 1
      CELL_META$sector.index,
      labels = sector.name, 
      facing = "clockwise",   # Makes text run perpendicular to the circle
      niceFacing = TRUE,      # Flips text if it lands upside-down
      adj = c(0, 0.5),        # Left-align text relative to the start point
      cex = 0.7
    )
  } else {
    # Standard rule: Keep other labels horizontal
    circos.text(
      x = x_center, 
      y = y_position, 
      labels = sector.name, 
      facing = "inside",      # Keeps text running curved/parallel to the axis
      niceFacing = TRUE, 
      adj = c(0.5, -1.5),        # Center-align text, move it out of track = -1.5 value
      cex = 0.75
    )
  }
}, bg.border = "black") # Removes the track border for clean layout

#save the chord diagram using recordPlot function
stx2chord <- recordPlot()

#clear the graphics state
circos.clear()

#plot our object
stx2chord



# Combining Chord Diagrams and Map Plots ----------------------------------
library(cowplot)

#the plots we have are
stx1map
stx1chord
stx2map
stx2chord

#Figure 7 - Stx1 plot
dpi=300
jpeg("stx1_chord_and_map_landscape.jpg", width=30*dpi, height=11*dpi, res=dpi)
#jpeg("stx1_chord_and_map_portrait.jpg", width=20*dpi, height=20*dpi, res=dpi)
plot_grid(stx1chord,
          stx1map,
          nrow = 1,
          rel_widths = c(0.4,0.7),
          scale = c(1,1),
          labels = c("a","b"), label_x = c(0.1,0), label_y = c(0.9,0.9), label_size = 20
)
dev.off()


#Figure 8 - Stx2 plot
jpeg("stx2_chord_and_map_landscape.jpg", width=30*dpi, height=11*dpi, res=dpi)
#jpeg("stx2_chord_and_map_portrait.jpg", width=20*dpi, height=20*dpi, res=dpi)
plot_grid(stx2chord,
          stx2map,
          nrow = 1,
          rel_widths = c(0.4,0.7),
          scale = c(1,1),
          labels = c("a","b"), label_x = c(0.1,0), label_y = c(0.9,0.9), label_size = 20
)
dev.off()

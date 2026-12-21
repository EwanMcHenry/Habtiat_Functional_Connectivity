##------ Wed Aug 31 14:12:23 2022 ------##
# functional connectivity metric dev
# sub 01.2 - setting constants
set.seed(37883)
sf_use_s2(FALSE)
troubleshooting = F # saves outputs for troubleshooting

# Note - also can config "Data\\hab costs and edge effects Eycott 2011.csv"

# read.csv(paste0(func.conect.path, "\\Data\\delphi point estimate summary.csv"))

# Directories ----
# maindrive = "D:\\Users\\Ewan McHenry\\OneDrive - the Woodland Trust"
# #maindrive = "C:\\Users\\emc2\\OneDrive - The Woodland Trust"
# ts.wd = paste0(maindrive , "\\Treescapes analysis")
func.conect.path = paste0(gis.wd, "\\Connectivity\\Habtiat_Functional_Connectivity") # the project directory for code, outputs etc 
leaflet.path = paste0(func.conect.path, 
                      "\\analysis outputs\\.maps\\leaflet maps")

## landscape directory - DEFINE focal LANDSCAPE(S) ----
# landscape must be a single polygon... obviously, st_union is to make sure.

Focal_landscape = st_read(paste0(gis.wd, "\\Data\\Landscapes\\treescapes.shp")) %>% st_transform( 27700) %>% arrange(name) # sf of landscapes for whcih connectivitty is to be calcualted

# Focal_landscape = st_read(paste0(gis.wd, "\\Data\\Landscapes\\BBNP\\bbnpa_poly.shp")) %>% st_transform( 27700) %>% st_union() %>% st_as_sf()
# Focal_landscape$name = "nau Brycheiniog National Park"

# Focal_landscape = st_read(paste0(gis.wd, "\\Data\\Landscapes\\Wye_Catchment\\Wye_Catchment.shp")) %>% st_transform( 27700) %>% st_union() %>% st_as_sf()
# Focal_landscape$name = "Wye Catchment"

# Focal_landscape = st_read(paste0(gis.wd, "\\Data\\Landscapes\\Usk Catchments\\Usk Catchments.shp")) %>% st_transform( 27700) %>% st_union() %>% st_as_sf()
# Focal_landscape$name = "Usk Catchment"

#### Wye & Usk Catchments ----
# Focal_landscape = bind_rows(
#   st_read(paste0(gis.wd, "\\Data\\Landscapes\\Usk Catchments\\Usk Catchments.shp")) %>% st_transform( 27700) %>% st_as_sf(),
#   st_read(paste0(gis.wd, "\\Data\\Landscapes\\Wye_Catchment\\Wye_Catchment.shp")) %>% st_transform( 27700) %>% st_as_sf()
# ) %>%
#   st_buffer(1) %>%  # to fix any topology issues
#   st_union() %>% st_as_sf()
# Focal_landscape$name = "Wye & Usk Catchments"


# Focal_landscape = st_read(paste0(gis.wd, "\\Data\\Landscapes\\FCF local_authority_boundaries\\FCF_local_authority_boundaries.shp")) %>% st_transform( 27700) %>% st_union() %>% st_as_sf()
# Focal_landscape$name = "Forth Climate Forest"

#### Northern Forest ----
# Focal_landscape = st_read(paste0(gis.wd, "\\Data\\Landscapes\\Northern_Forest - GIS file of boundary, 2025\\Northern_Forest.shp")) %>% st_transform( 27700) %>% arrange(name) # sf of landscapes for whcih connectivitty is to be calcualted
# Focal_landscape$name = "Northern Forest"


#### Example landscape in Northern Forest ----
# Focal_landscape = st_read(paste0(gis.wd, "\\Data\\Landscapes\\Northern_Forest - GIS file of boundary, 2025\\Northern_Forest.shp")) %>% st_transform( 27700) %>% arrange(name) 
# Focal_landscape$name = "e.g. NF landscape"
# 
# # # find center of landscape
# landscape_centroid = st_centroid(Focal_landscape$geometry)
# # cut out a 10x10 km square around the centroid and overwrite Focal_landscape
# centroid.square = st_buffer(landscape_centroid, 7071) %>% st_bbox() %>% st_as_sfc() # 7071m is half the diagonal of a 10x10km square
# Focal_landscape$geometry = st_intersection(Focal_landscape$geometry, centroid.square)

## AWI directory ----
awi.dir <- paste0(gis.wd, "\\Data\\ancient woodland\\original\\AWI_joined_v4.02.shp")

## NWSS directory ----
nwss.dir <- paste0(gis.wd, "\\Data\\NWSS\\Native_Woodland_Survey_of_Scotland.shp")

## roads directory ----
roads.dir <- paste0(gis.wd, "\\Data\\Roads\\UK_roads_major.gpkg")

# LCD refactoror tuning  -----
resample_tuning.lcd.refacteror <- FALSE # warnigns iwth this one, the operation is massive, and the question is answers is already answered
years_LCD_refactoror_tuning <- paste(2020:2024, collapse = "-")
scapes_LCD_refactoror_tuning <- "Cu-Dy-Ea-Fa-No-Ra-Sa-Sh-We"


# Define year ----
 years.considered = 2025# 2020:2024#c(2020, 2024) #
# years.considered = c(2024, 2020) # vector of years to be calcualted over -- must be LCM data availible and comparible for these years
# years.considered = c( 2019) # vector of years to be calcualted over -- must be LCM data availible and comparible for these years
# years for which change is calculated, 
## must be in years.considered and length 2
change_years <- sort(years.considered) 

pulling_landscapes <- Focal_landscape$name # vector of names of all landscapes to be combined together in final output

# Indicators ----
# high level metric scores
# target quantile to maximise
quantile_target = 0.7 # the 30% highest hex - a target for the conectivity metric to be maximised, spreading out naturerecovery

# SET MODEL CONSTANTS ----
constants <- list(
  # hex grid size  
  hexdist.v = 2000,
  hexdist.h = 2000,
  # - NOTE - hex size is smaller than max dispersal considered. Im happy with this, but if it is bigger it might cause problems later in cost dist calc subscript 05.. might not ... think about it
  lcm.res = "25", # "10", #resolution of lcm data to use, must be 25 or 10 
  
  
  ## patch identification ----
  focal.hab.num.lcm = 1, # 1 is broadleaf
  alt.hab.scot.nwss = 2, # if in scotland, conifer with >50% native canopy is also focal habitat, this is the lcm code for conifer= 2
  coastal_water_lcm = c(13, 15, 16, 17, 18, 19), # for calcualting costs etc over non-coastal areas.
  # patch clumping buffer -   # often single real life "patch" might be split by 1-2 cells in teh data, this is the distance to join such split-patches into one
  buffer.for.patchid = 50, # distance to buffer around LCM patchest to define patch ID, this is 1/2 the max distance separating clumps within the same patch
  # note FOBI uses 100m threshold for grouping patches

  ## patch quality modifiers  - taken from delphi expert opinion
  relative.edge.quality = 0.6, # relative value of edge habitat compared to core(1)
  non.awi.qual.eff = 1, # relative value of non awi
  awi.qual.eff =  10/7, # FOBI (prioritising how might be maniuplated) = 10/7, internal delphi = 1/0.45, # relative value of awi within patches
  
  # dispersal distance parameters - just change the dispersal.dist.set
  dispersal.dist.set = 1000, # distance where dispersal success probably is set
  prob.dispersal.at.set = 0.5, # probability of successful dispersal at dispersal.dist.set
  multiple.max.considered = 2, # factor to limit patch searching to an absolute max dispersal distance for computationall efficiency
  magic.lcd.refactoror = 7.509, # see D:/Users/Ewan McHenry/OneDrive - the Woodland Trust/GIS/Connectivity/Habtiat_Functional_Connectivity/Tuning in lcd refacteror!.qmd Im suyre all wil becoem clear.... lolz
  
  

  # dispersal cost parameters
  cost.dist.method = "terra", # method to use for cost distance calculations, "terra" or "gdistance" # terra runs x6-7 times faster than gdist
  focal.hab.cost.num = 1, # lcm code, 1 is broadleaf
  focalhab.cost = 0.05, # cost of moving through focal (bl woodland) habitat - given nominal amount to protect against imapct of super thin corridors
                # could consider to be 1
  
  agg_cost_surface = T, # if T will mean-aggregate the cost surface to reduce computing time, if F will use full resolution cost  -- note that is the only way to get perfectly symetrical costs to and from patches... if thats what you want
  cost.res = 100, # size of cell to be mean-aggregated over in m (vert and horiz) for dispersal cost. higher to reduce computing time. must be multiple of lcm.res (e.g. 100 is 4 x 25)
  
  #landscape buffer
  # used in sub03 - 
  # define resolution of the landscape and the very rough buffer beyond focal landscape, to consider outside impacts
  landscape.buffer.simplification.tolerance = c(100, 1000), 

  run_parallel = T, # run cost distance calculations in parallel, if F will run sequentially(safer, probably)
  cores_for_parallel = 3, # number of cores to use for parallel processing, if run_parallel = T
  chunk_up_patch_iding = T,
  chunk_size = 200  # tune this: 20–200 usually ideal
  )  


constants$cost_agg_n <- constants$cost.res/ as.numeric(constants$lcm.res)
# define dispersal costs set ----
dispers.costs = read.csv("Data\\hab costs and edge effects Eycott 2011.csv")  %>% 
  mutate(guy.cost = ifelse(guy.cost == 1000, 50, guy.cost)) %>% 
         #replace all 1000 costs with 50, as they are too high and mess with scaling
  mutate(hab = hab %>% as.factor(),
         hab.num = hab.num %>% as.factor(),
         ecolog.cost = guy.cost,
         edge.extent = eycott.edge.extent) %>% 
  # assign custom focal hab type cost
  mutate(ecolog.cost = ifelse (hab.num == constants$focal.hab.cost.num, 
                               constants$focalhab.cost, ecolog.cost))

# DERIVED CONSTANTS -----

sub.code.path = paste0(func.conect.path, "\\subparts of calculation") # subparts to code

this.tss = Focal_landscape$name # vector of names of all landscapes to be calculated over

  # derivative dispersal parameters
constants$alpha  = -log(constants$prob.dispersal.at.set)/constants$dispersal.dist.set # dispersal kernal scaleing parameter
constants$dispers_95 = -log(0.05)/constants$alpha # distance where dispersal success is 0.05
constants$max.dispersal.considered  = constants$dispers_95  * constants$multiple.max.considered # to limit max dispersal distance between patches for computationall efficiency
constants$max.p.considered = exp(-constants$alpha * constants$max.dispersal.considered)
constants$mean.effective.dispersal = -log(0.5)/constants$alpha
  
# derived landscape buffer
constants$buffer.roundLandscape = constants$max.dispersal.considered # buffer around landscape, to account for contribution of neighboring habitat

# derive scaling for dispersal costs to optimise cost distance calculations
# scale cost by fraction of maximum cost - cost clacs work best when costs close to 1, only use multiples becasue easy to scale final distances
constants$cost.scale.factor = 1#max(dispers.costs$ecolog.cost)/5
dispers.costs$scaled.ecolog.cost <-  dispers.costs$ecolog.cost/constants$cost.scale.factor



# output configuration ----
# for part of the shapefile output for sharing
## note theses need to match the names in hexgrid and DO NOT include gridid, geometry etc
## change is measured in each of these... so make sure that makes sense

unchanging_impotant_cols <-  c(
  "grid_id"
)
important.output.cols <- c("habitat_area", 
                           "sum.patch.area.effective.ha",
                           "sum.patch.ha",
                           
                           "n.clumps",
                           "med.patch.ha",
                           "mean.patch.ha",
                           "largest_patch_ha",
                           "largest_patch_quality_weighted_ha",
                           
                           "noncoastal_water_area",
                           
                           "sum.aw.patch.ha",
                           "sum.edge.patch.ha",
                           "sum.awi_edge.ha",
                           "awi_edge_area",
                           "nonawi_edge_area",
                           "awi_core_area",
                           "nonawi_core_area",
                           
                           "hex.lcd.eca",
                           "hex.standardised.lcd.eca",
                           "hex.euclid.eca",
                           "hex.standardised.euclid.eca",
                           "hex.lcd.eca.contrib",
                           "hex.euclid.eca.contrib")

important.cols_partial_name <- c(
  "ecolog.cost.not.sea"
)

# plot configuration

ts.pallette <- wt_palette[c(3, 5, 6, 8, 9, 11, 12, 13, 14)]

leaflet_config = list()
leaflet_config$conect_fillOpacity = 0.5
leaflet_config$conect.change_fillOpacity = 0.5
leaflet_config$hexline_opacity = 0
leaflet_config$hillshade_opacity = 0.4

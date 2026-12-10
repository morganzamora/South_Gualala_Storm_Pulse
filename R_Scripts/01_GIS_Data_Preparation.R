# GEOG 576 - Final Project
# South Fork Gualala River Storm Pulse Model
# Part 1: Import and validate GIS data

# Load required packages
library(sf)
library(terra)
library(tidyverse)
library(lubridate)
library(igraph)

# Import stream reach shapefile
streams <- st_read(
  "GIS_Data/Gualala_Stream_Reaches.shp"
)

# Import stream reach attribute table
reach_data <- read_csv(
  "GIS_Data/Gualala_Stream_Reaches.csv"
)

# Import watershed boundary
watershed <- st_read(
  "GIS_Data/Gualala_Watershed_Final.shp"
)

# Import original USGS gage
gage <- st_read(
  "GIS_Data/Gualala_Gage_Final.shp"
)

# Import snapped pour point
outlet <- st_read(
  "GIS_Data/Gualala_PourPoint_Final.shp"
)

# Verify stream reach counts
nrow(streams)
nrow(reach_data)

# Inspect attribute names
names(reach_data)

# Check coordinate reference system
st_crs(streams)

# Summarize reach characteristics
summary(reach_data$Length_m)
summary(reach_data$Slope)
table(reach_data$MAJORITY)


























# ==================================================
# Part 2: GIS data quality control
# ==================================================

# Check for duplicate reach identifiers
sum(duplicated(reach_data$grid_code))

# Check for duplicate arc identifiers
sum(duplicated(reach_data$arcid))

# Check for missing or invalid slopes
sum(is.na(reach_data$Slope))
sum(reach_data$Slope == -9999, na.rm = TRUE)

# Check for zero and negative slopes
sum(reach_data$Slope == 0, na.rm = TRUE)

sum(
  reach_data$Slope < 0 &
    reach_data$Slope != -9999,
  na.rm = TRUE
)

# Identify reaches with missing elevation data
reach_data %>%
  filter(
    Elev_Up == -9999 |
      Elev_Down == -9999 |
      Slope == -9999
  )

# Create a separate cleaned dataset
reach_clean <- reach_data %>%
  mutate(
    Slope = na_if(Slope, -9999),
    Elev_Up = na_if(Elev_Up, -9999),
    Elev_Down = na_if(Elev_Down, -9999)
  )

# Review corrected slope statistics
summary(reach_clean$Slope)

# Calculate total stream network length in kilometers
sum(reach_clean$Length_m, na.rm = TRUE) / 1000

# Identify potential terminal reaches
terminal_reaches <- reach_clean %>%
  filter(!to_node %in% from_node)

# Display terminal reaches
print(terminal_reaches, n = 30)

# Count terminal reaches
nrow(terminal_reaches)


# ==================================================
# Part 3: Stream network connectivity
# ==================================================

# Create a directed stream network
network <- igraph::graph_from_data_frame(
  reach_clean %>%
    select(from_node, to_node),
  directed = TRUE
)

# Count network nodes
igraph::vcount(network)

# Count network edges (stream reaches)
igraph::ecount(network)

# Check for circular flow paths
igraph::is_dag(network)

# Check for disconnected network components
igraph::components(
  network,
  mode = "weak"
)$no

# Identify the outlet node
outlet_node <- as.character(
  terminal_reaches$to_node[1]
)

print(outlet_node)

# Identify all nodes that drain to the outlet
upstream_nodes <- igraph::subcomponent(
  network,
  v = outlet_node,
  mode = "in"
)

# Count nodes connected to the outlet
length(upstream_nodes)

# Identify reaches connected to the outlet
connected_reaches <- reach_clean %>%
  filter(
    as.character(from_node) %in%
      igraph::as_ids(upstream_nodes),
    as.character(to_node) %in%
      igraph::as_ids(upstream_nodes)
  )

# Count connected reaches
nrow(connected_reaches)

# Count disconnected reaches
nrow(reach_clean) - nrow(connected_reaches)

# Percentage of reaches connected to outlet
100 * nrow(connected_reaches) / nrow(reach_clean)

# Check for downstream flow splits
sum(igraph::degree(network, mode = "out") > 1)


# ==================================================
# Part 4: Initial watershed map
# ==================================================

# Verify that spatial and tabular reach IDs match
stopifnot(
  setequal(streams$grid_code, reach_clean$grid_code)
)

# Project spatial data into UTM Zone 10N
# This allows spatial measurements in meters

streams_utm <- st_transform(streams, 32610)
watershed_utm <- st_transform(watershed, 32610)
gage_utm <- st_transform(gage, 32610)
outlet_utm <- st_transform(outlet, 32610)

# Create the initial stream network map

watershed_map <- ggplot() +
  geom_sf(
    data = watershed_utm,
    fill = "gray95",
    color = "gray30",
    linewidth = 0.5
  ) +
  geom_sf(
    data = streams_utm,
    aes(linewidth = factor(MAJORITY)),
    color = "#2171B5"
  ) +
  geom_sf(
    data = gage_utm,
    aes(color = "USGS Gage"),
    size = 3
  ) +
  geom_sf(
    data = outlet_utm,
    aes(color = "Snapped Outlet"),
    size = 3
  ) +
  scale_linewidth_manual(
    values = c(
      "1" = 0.10,
      "2" = 0.18,
      "3" = 0.28,
      "4" = 0.40,
      "5" = 0.55,
      "6" = 0.75,
      "7" = 1.00
    ),
    name = "Strahler Order"
  ) +
  scale_color_manual(
    values = c(
      "USGS Gage" = "darkgreen",
      "Snapped Outlet" = "red"
    ),
    name = "Location"
  ) +
  labs(
    title = "South Fork Gualala River Watershed",
    subtitle = "Synthetic Stream Network",
    caption = "GEOG 576 | Final Project | Zamora"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16
    ),
    legend.position = "right",
    panel.grid = element_blank(),
    axis.title = element_blank()
  )

# Display the map
print(watershed_map)

# Save the map to the Outputs folder
ggsave(
  filename = "Outputs/Gualala_Stream_Network.png",
  plot = watershed_map,
  width = 10,
  height = 10,
  dpi = 300
)
# ==================================================
# GEOG 576 - Final Project
# South Fork Gualala River Storm Pulse Model
# Part 3: Stream network routing
# ==================================================

library(sf)
library(tidyverse)
library(lubridate)
library(igraph)

# ==================================================
# STEP 14: Load prepared GIS and hydrology data
# ==================================================

# Import the stream reach geometry.

streams <- st_read(
  "GIS_Data/Gualala_Stream_Reaches.shp",
  quiet = TRUE
)

# Import the stream reach attribute table.

reach_clean <- read_csv(
  "GIS_Data/Gualala_Stream_Reaches.csv",
  show_col_types = FALSE
) %>%
  mutate(
    Slope = na_if(Slope, -9999),
    Elev_Up = na_if(Elev_Up, -9999),
    Elev_Down = na_if(Elev_Down, -9999)
  )

# Import the prepared January 2023 storm data.

prepared_storm <- readRDS(
  "Outputs/Prepared_Storm_Data.rds"
)

storm_rain <- prepared_storm$rainfall
storm_discharge <- prepared_storm$discharge
storm_metrics <- prepared_storm$metrics

# ==================================================
# Create a length-weighted directed stream network
# ==================================================

# Each edge represents an individual stream reach.
# The weight represents its length in meters.

network <- igraph::graph_from_data_frame(
  reach_clean %>%
    select(
      from_node,
      to_node,
      Length_m
    ),
  directed = TRUE
)

# Identify the terminal reach and outlet node.

terminal_reaches <- reach_clean %>%
  filter(!to_node %in% from_node)

stopifnot(
  nrow(terminal_reaches) == 1,
  igraph::is_dag(network),
  all(is.finite(reach_clean$Length_m)),
  all(reach_clean$Length_m > 0)
)

outlet_node <- as.character(
  terminal_reaches$to_node[1]
)

# ==================================================
# Calculate downstream distances to the outlet
# ==================================================

# Calculate the connected flow-path distance
# from every network node to the outlet.
#
# Using mode = "in" from the outlet allows us
# to trace the directed network upstream.

distance_matrix <- igraph::distances(
  network,
  v = outlet_node,
  to = igraph::V(network),
  mode = "in",
  weights = igraph::E(network)$Length_m
)

# Store the distances in a named vector.

node_distances <- setNames(
  as.numeric(distance_matrix[1, ]),
  colnames(distance_matrix)
)

# ==================================================
# Assign downstream distances to each stream reach
# ==================================================

routing_data <- reach_clean %>%
  mutate(
    
    # Distance from the upstream endpoint
    # to the watershed outlet.
    
    upstream_distance_m = unname(
      node_distances[as.character(from_node)]
    ),
    
    # Distance from the downstream endpoint
    # to the watershed outlet.
    
    downstream_distance_m = unname(
      node_distances[as.character(to_node)]
    ),
    
    # Distance from the midpoint of each reach
    # to the watershed outlet.
    
    midpoint_distance_m =
      (upstream_distance_m +
         downstream_distance_m) / 2,
    
    midpoint_distance_km =
      midpoint_distance_m / 1000
  )

# ==================================================
# Validate the downstream distance calculations
# ==================================================

# Every reach must have a finite distance
# to the watershed outlet.

stopifnot(
  nrow(routing_data) == 18236,
  all(is.finite(routing_data$upstream_distance_m)),
  all(is.finite(routing_data$downstream_distance_m)),
  all(routing_data$upstream_distance_m >=
        routing_data$downstream_distance_m)
)

# Verify that the difference between endpoint
# distances equals the original reach length.

distance_error <- abs(
  routing_data$upstream_distance_m -
    routing_data$downstream_distance_m -
    routing_data$Length_m
)

stopifnot(max(distance_error) < 0.001)

# ==================================================
# Calculate network distance statistics
# ==================================================

longest_flow_path_km <- max(
  routing_data$upstream_distance_m
) / 1000

mean_midpoint_distance_km <- mean(
  routing_data$midpoint_distance_km
)

total_network_length_km <- sum(
  routing_data$Length_m
) / 1000

cat("\nNETWORK DISTANCE RESULTS\n")

cat("Total stream reaches:",
    nrow(routing_data), "\n")

cat("Outlet node:",
    outlet_node, "\n")

cat("Total network length (km):",
    total_network_length_km, "\n")

cat("Longest connected flow path (km):",
    longest_flow_path_km, "\n")

cat("Mean reach distance to outlet (km):",
    mean_midpoint_distance_km, "\n")

cat("Maximum distance calculation error (m):",
    max(distance_error), "\n")

cat("Reaches with invalid distances:",
    sum(!is.finite(
      routing_data$midpoint_distance_m
    )), "\n")

# Inspect the terminal stream reach.

cat("\nTERMINAL REACH INFORMATION\n")

routing_data %>%
  filter(grid_code == 1633) %>%
  select(
    grid_code,
    Length_m,
    upstream_distance_m,
    downstream_distance_m,
    midpoint_distance_m
  ) %>%
  print(width = Inf)

# Save the routing distance calculations.

write_csv(
  routing_data,
  "Outputs/Stream_Routing_Distances.csv"
)

saveRDS(
  routing_data,
  "Outputs/Stream_Routing_Distances.rds"
)

cat("\nNETWORK DISTANCE VALIDATION PASSED\n")


# ==================================================
# STEP 15: Length-based travel-time model
# ==================================================

# Set an assumed effective routing velocity.
#
# This is a simplified modeling parameter,
# not a measured stream velocity.
#
# A constant velocity allows travel times to
# depend directly on connected stream lengths.

velocity_ms <- 2.0

stopifnot(
  is.finite(velocity_ms),
  velocity_ms > 0
)

# ==================================================
# Calculate cumulative travel times
# ==================================================

routing_data <- routing_data %>%
  mutate(
    
    # Assumed effective routing velocity
    
    velocity_ms = velocity_ms,
    
    # Time required to travel through
    # each individual stream reach.
    
    reach_travel_hours =
      Length_m / velocity_ms / 3600,
    
    # Remaining travel time from the upstream
    # endpoint to the watershed outlet.
    
    upstream_travel_hours =
      upstream_distance_m / velocity_ms / 3600,
    
    # Remaining travel time from the downstream
    # endpoint to the watershed outlet.
    
    downstream_travel_hours =
      downstream_distance_m / velocity_ms / 3600,
    
    # Remaining travel time from the midpoint
    # of each reach to the watershed outlet.
    
    midpoint_travel_hours =
      midpoint_distance_m / velocity_ms / 3600
  )

# ==================================================
# Calculate downstream pulse propagation delays
# ==================================================

# Determine the longest modeled travel time.

maximum_travel_hours <- max(
  routing_data$upstream_travel_hours
)

# Create a simplified distance-based pulse delay.
#
# Upstream reaches respond earlier.
# Reaches closer to the outlet respond later.
#
# This represents an illustrative 1D traveling
# pulse, rather than a hydraulic simulation or
# a contributing-area-weighted discharge model.

routing_data <- routing_data %>%
  mutate(
    
    pulse_delay_hours =
      maximum_travel_hours -
      midpoint_travel_hours,
    
    # Round cumulative delays for hourly lookup.
    # Preserve the original fractional values.
    
    pulse_delay_hourly =
      round(pulse_delay_hours)
  )

# ==================================================
# Validate travel-time calculations
# ==================================================

stopifnot(
  all(is.finite(routing_data$reach_travel_hours)),
  all(routing_data$reach_travel_hours > 0),
  all(is.finite(routing_data$pulse_delay_hours)),
  all(routing_data$pulse_delay_hours >= 0)
)

# Verify that downstream pulse delays increase
# along the connected network.

next_reach <- match(
  routing_data$to_node,
  routing_data$from_node
)

has_downstream <- !is.na(next_reach)

stopifnot(
  all(
    routing_data$pulse_delay_hours[
      next_reach[has_downstream]
    ] >=
      routing_data$pulse_delay_hours[
        has_downstream
      ]
  )
)

# ==================================================
# Summarize modeled travel times
# ==================================================

routing_metrics <- tibble(
  
  number_of_reaches = nrow(routing_data),
  
  outlet_node = outlet_node,
  
  total_network_length_km =
    sum(routing_data$Length_m) / 1000,
  
  longest_flow_path_km =
    max(routing_data$upstream_distance_m) / 1000,
  
  assumed_velocity_ms = velocity_ms,
  
  maximum_travel_hours =
    maximum_travel_hours,
  
  mean_midpoint_travel_hours =
    mean(routing_data$midpoint_travel_hours),
  
  minimum_pulse_delay_hours =
    min(routing_data$pulse_delay_hours),
  
  maximum_pulse_delay_hours =
    max(routing_data$pulse_delay_hours),
  
  maximum_hourly_delay =
    max(routing_data$pulse_delay_hourly),
  
  missing_slopes =
    sum(is.na(routing_data$Slope)),
  
  zero_slopes =
    sum(routing_data$Slope == 0, na.rm = TRUE)
)

cat("\nLENGTH-BASED ROUTING RESULTS\n")

print(
  as.data.frame(routing_metrics),
  row.names = FALSE
)

# ==================================================
# Save routing results
# ==================================================

write_csv(
  routing_data,
  "Outputs/Final_Stream_Routing_Attributes.csv"
)

write_csv(
  routing_metrics,
  "Outputs/Stream_Routing_Metrics.csv"
)

saveRDS(
  list(
    reaches = routing_data,
    metrics = routing_metrics
  ),
  "Outputs/Prepared_Routing_Data.rds"
)

cat("\nTRAVEL-TIME VALIDATION PASSED\n")
cat("ROUTING DATA SUCCESSFULLY SAVED\n")
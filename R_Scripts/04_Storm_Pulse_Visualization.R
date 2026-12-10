# ==================================================
# GEOG 576 - Final Project
# South Fork Gualala River Storm Pulse Model
# Part 4: Storm pulse visualization
# ==================================================

library(sf)
library(tidyverse)
library(lubridate)
library(patchwork)
library(scales)

# ==================================================
# STEP 16: Import prepared data
# ==================================================

# Load the previously calculated routing attributes.

prepared_routing <- readRDS(
  "Outputs/Prepared_Routing_Data.rds"
)

routing_data <- prepared_routing$reaches
routing_metrics <- prepared_routing$metrics

# Load the prepared January 2023 storm data.

prepared_storm <- readRDS(
  "Outputs/Prepared_Storm_Data.rds"
)

storm_rain <- prepared_storm$rainfall
storm_discharge <- prepared_storm$discharge
storm_metrics <- prepared_storm$metrics

storm_start <- storm_metrics$start_UTC[1]

# ==================================================
# Import spatial datasets
# ==================================================

# Project all spatial data into UTM Zone 10N.

streams_utm <- st_read(
  "GIS_Data/Gualala_Stream_Reaches.shp",
  quiet = TRUE
) %>%
  st_transform(32610)

watershed_utm <- st_read(
  "GIS_Data/Gualala_Watershed_Final.shp",
  quiet = TRUE
) %>%
  st_transform(32610)

gage_utm <- st_read(
  "GIS_Data/Gualala_Gage_Final.shp",
  quiet = TRUE
) %>%
  st_transform(32610)

outlet_utm <- st_read(
  "GIS_Data/Gualala_PourPoint_Final.shp",
  quiet = TRUE
) %>%
  st_transform(32610)

# ==================================================
# Join routing calculations to stream geometry
# ==================================================

# Match each spatial stream reach to its calculated
# routing delay using its unique grid_code.

pulse_network <- streams_utm %>%
  left_join(
    routing_data %>%
      select(
        grid_code,
        midpoint_distance_km,
        midpoint_travel_hours,
        pulse_delay_hours,
        pulse_delay_hourly
      ),
    by = "grid_code"
  )

# Confirm that all reaches received routing data.

stopifnot(
  nrow(pulse_network) == 18236,
  !anyNA(pulse_network$pulse_delay_hourly)
)

# ==================================================
# Create the hourly effective precipitation lookup
# ==================================================

# Each hourly rainfall value is associated with
# an elapsed storm hour.

rain_lookup <- setNames(
  storm_rain$effective_rain_mm,
  as.character(storm_rain$elapsed_hours)
)

# Establish a fixed maximum intensity for the
# color scale across every animation frame.

maximum_intensity <- max(
  storm_rain$effective_rain_mm
)

# ==================================================
# Create a function to calculate the storm pulse
# ==================================================

# For any selected storm hour, retrieve the effective
# precipitation from an earlier hour according to
# each stream reach's cumulative routing delay.
#
# This causes the precipitation signal to appear
# progressively farther downstream over time.

calculate_pulse <- function(current_hour) {
  
  source_hour <-
    current_hour -
    pulse_network$pulse_delay_hourly
  
  intensity <- unname(
    rain_lookup[as.character(source_hour)]
  )
  
  # Hours outside the modeled rainfall period
  # have no event-generated precipitation pulse.
  
  intensity[is.na(intensity)] <- 0
  
  intensity
}

# ==================================================
# Select a test visualization hour
# ==================================================

# Identify the hour of maximum effective rainfall.

peak_rain_hour <- storm_rain$elapsed_hours[
  which.max(storm_rain$effective_rain_mm)
]

# Advance four hours beyond the rainfall peak
# to visualize the pulse moving downstream.

test_hour <- peak_rain_hour + 4

test_datetime <- storm_start +
  hours(test_hour)

# Calculate the modeled pulse for every reach.

pulse_network$pulse_mm_hr <-
  calculate_pulse(test_hour)

# Separate active and inactive stream reaches.

active_streams <- pulse_network %>%
  filter(pulse_mm_hr > 0)

# ==================================================
# Calculate test-frame statistics
# ==================================================

active_count <- nrow(active_streams)

active_percent <-
  100 * active_count / nrow(pulse_network)

cat("\nSTATIC PULSE FRAME RESULTS\n")

cat("Storm hour:", test_hour, "\n")

cat(
  "Frame timestamp:",
  format(test_datetime, tz = "UTC"),
  "UTC\n"
)

cat("Total stream reaches:",
    nrow(pulse_network), "\n")

cat("Active stream reaches:",
    active_count, "\n")

cat("Active network percentage:",
    round(active_percent, 2), "%\n")

cat("Maximum frame intensity:",
    max(pulse_network$pulse_mm_hr),
    "mm/hr\n")

# ==================================================
# Create the static storm pulse map
# ==================================================

pulse_map <- ggplot() +
  
  # Draw the watershed boundary.
  
  geom_sf(
    data = watershed_utm,
    fill = "#F5F5F0",
    color = "#555555",
    linewidth = 0.5
  ) +
  
  # Draw the entire inactive network in gray.
  
  geom_sf(
    data = pulse_network,
    aes(linewidth = factor(MAJORITY)),
    color = "#C8CDD0"
  ) +
  
  # Overlay active streams using modeled
  # effective precipitation intensity.
  
  geom_sf(
    data = active_streams,
    aes(
      color = pulse_mm_hr,
      linewidth = factor(MAJORITY)
    )
  ) +
  
  # Draw the original USGS gage.
  
  geom_sf(
    data = gage_utm,
    shape = 21,
    fill = "darkgreen",
    color = "white",
    size = 3.5
  ) +
  
  # Draw the snapped watershed outlet.
  
  geom_sf(
    data = outlet_utm,
    shape = 21,
    fill = "#D73027",
    color = "white",
    size = 3
  ) +
  
  # Assign stream thickness by Strahler order.
  
  scale_linewidth_manual(
    values = c(
      "1" = 0.08,
      "2" = 0.14,
      "3" = 0.22,
      "4" = 0.32,
      "5" = 0.45,
      "6" = 0.65,
      "7" = 0.90
    ),
    name = "Strahler stream order"
  ) +
  
  # Assign stream color by pulse intensity.
  
  scale_color_gradientn(
    colors = c(
      "#D6EAF8",
      "#85C1E9",
      "#3498DB",
      "#2166AC",
      "#08306B"
    ),
    limits = c(0, maximum_intensity),
    name = "Lagged effective\nprecipitation (mm/hr)"
  ) +
  
  labs(
    title = "South Fork Gualala River Watershed",
    
    subtitle = paste0(
      "Modeled storm pulse | ",
      format(
        test_datetime,
        "%B %d, %Y %H:%M",
        tz = "UTC"
      ),
      " UTC | Hour ",
      test_hour
    ),
    
    caption = paste0(
      "Active reaches: ",
      scales::comma(active_count),
      " of ",
      scales::comma(nrow(pulse_network)),
      " (",
      round(active_percent, 1),
      "%)\n",
      "Assumed routing velocity: 2 m/s | ",
      "Maximum travel time: ",
      round(
        routing_metrics$maximum_travel_hours,
        2
      ),
      " hours\n",
      "Red: snapped outlet | Green: USGS gage\n",
      "Sources: USGS 11467510, CDEC Venado, ",
      "DEM-derived synthetic stream network"
    )
  ) +
  
  coord_sf(datum = NA) +
  
  theme_void(base_size = 12) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 18,
      color = "#173D5C"
    ),
    
    plot.subtitle = element_text(
      size = 12
    ),
    
    plot.caption = element_text(
      hjust = 0,
      size = 10,
      lineheight = 1.2
    ),
    
    legend.position = "right",
    
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    
    plot.margin = margin(15, 15, 15, 15)
  )

# ==================================================
# Display and save the static visualization
# ==================================================

print(pulse_map)

ggsave(
  filename = "Outputs/Gualala_Static_Storm_Pulse.png",
  plot = pulse_map,
  width = 12,
  height = 9,
  dpi = 300,
  bg = "white"
)

cat("\nSTATIC STORM PULSE MAP SAVED\n")

# ==================================================
# STEP 17: Synchronized hydrology graphs
# ==================================================

# Establish a common time axis for both graphs.

simulation_end_hour <- max(
  storm_discharge$elapsed_hours,
  max(storm_rain$elapsed_hours) +
    max(pulse_network$pulse_delay_hourly)
)

# ==================================================
# Create the precipitation graph
# ==================================================

precipitation_plot <- ggplot(storm_rain) +
  
  # Total observed precipitation
  
  geom_col(
    aes(
      x = elapsed_hours,
      y = rain_mm,
      fill = "Observed precipitation"
    ),
    width = 0.9
  ) +
  
  # Effective precipitation
  
  geom_col(
    aes(
      x = elapsed_hours,
      y = effective_rain_mm,
      fill = "Effective precipitation"
    ),
    width = 0.9
  ) +
  
  # Current simulation time
  
  geom_vline(
    xintercept = test_hour,
    color = "#D73027",
    linewidth = 0.8,
    linetype = "dashed"
  ) +
  
  scale_fill_manual(
    values = c(
      "Observed precipitation" = "#A6CEE3",
      "Effective precipitation" = "#2166AC"
    ),
    name = NULL
  ) +
  
  scale_x_continuous(
    limits = c(0, simulation_end_hour),
    breaks = seq(0, simulation_end_hour, 48),
    expand = expansion(mult = 0)
  ) +
  
  labs(
    title = "Hourly Precipitation",
    subtitle = "CDEC Venado precipitation station",
    x = NULL,
    y = "Rainfall (mm/hr)"
  ) +
  
  theme_minimal(base_size = 11) +
  
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

# ==================================================
# Create the observed discharge hydrograph
# ==================================================

discharge_plot <- ggplot(
  storm_discharge,
  aes(x = elapsed_hours, y = Q_m3s)
) +
  
  geom_area(
    fill = "#A6CEE3",
    alpha = 0.5
  ) +
  
  geom_line(
    color = "#08519C",
    linewidth = 0.7
  ) +
  
  # Current simulation time
  
  geom_vline(
    xintercept = test_hour,
    color = "#D73027",
    linewidth = 0.8,
    linetype = "dashed"
  ) +
  
  # Highlight the observed discharge at
  # the current simulation time.
  
  geom_point(
    data = storm_discharge %>%
      filter(elapsed_hours == test_hour),
    color = "#D73027",
    size = 2.5
  ) +
  
  scale_x_continuous(
    limits = c(0, simulation_end_hour),
    breaks = seq(0, simulation_end_hour, 48),
    expand = expansion(mult = 0)
  ) +
  
  labs(
    title = "Observed Discharge Hydrograph",
    subtitle = "USGS Gage 11467510",
    x = "Elapsed storm time (hours)",
    y = "Discharge (m³/s)"
  ) +
  
  theme_minimal(base_size = 11) +
  
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

# ==================================================
# Combine the two hydrology graphs
# ==================================================

hydrology_panel <-
  precipitation_plot / discharge_plot

print(hydrology_panel)

# Save the synchronized graphs.

ggsave(
  filename = "Outputs/Gualala_Storm_Hydrology.png",
  plot = hydrology_panel,
  width = 12,
  height = 7,
  dpi = 300,
  bg = "white"
)

cat("\nSYNCHRONIZED HYDROLOGY GRAPHS SAVED\n")


# ==================================================
# STEP 17: Synchronized hydrology graphs
# ==================================================

simulation_end_hour <- max(
  storm_discharge$elapsed_hours,
  max(storm_rain$elapsed_hours) +
    max(pulse_network$pulse_delay_hourly)
)

# Hourly precipitation graph

precipitation_plot <- ggplot(storm_rain) +
  geom_col(
    aes(
      x = elapsed_hours,
      y = rain_mm,
      fill = "Observed precipitation"
    ),
    width = 0.9
  ) +
  geom_col(
    aes(
      x = elapsed_hours,
      y = effective_rain_mm,
      fill = "Effective precipitation"
    ),
    width = 0.9
  ) +
  geom_vline(
    xintercept = test_hour,
    color = "#D73027",
    linewidth = 0.8,
    linetype = "dashed"
  ) +
  scale_fill_manual(
    values = c(
      "Observed precipitation" = "#A6CEE3",
      "Effective precipitation" = "#2166AC"
    ),
    name = NULL
  ) +
  scale_x_continuous(
    limits = c(0, simulation_end_hour),
    breaks = seq(0, simulation_end_hour, 48)
  ) +
  labs(
    title = "Hourly Precipitation",
    subtitle = "CDEC Venado precipitation station",
    x = NULL,
    y = "Rainfall (mm/hr)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

# Observed discharge hydrograph

discharge_plot <- ggplot(
  storm_discharge,
  aes(x = elapsed_hours, y = Q_m3s)
) +
  geom_area(
    fill = "#A6CEE3",
    alpha = 0.5
  ) +
  geom_line(
    color = "#08519C",
    linewidth = 0.7
  ) +
  geom_vline(
    xintercept = test_hour,
    color = "#D73027",
    linewidth = 0.8,
    linetype = "dashed"
  ) +
  geom_point(
    data = storm_discharge %>%
      filter(elapsed_hours == test_hour),
    color = "#D73027",
    size = 2.5
  ) +
  scale_x_continuous(
    limits = c(0, simulation_end_hour),
    breaks = seq(0, simulation_end_hour, 48)
  ) +
  labs(
    title = "Observed Discharge Hydrograph",
    subtitle = "USGS Gage 11467510",
    x = "Elapsed storm time (hours)",
    y = "Discharge (m³/s)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

# Combine both graphs

hydrology_panel <-
  precipitation_plot / discharge_plot

print(hydrology_panel)

# Save the graphs

ggsave(
  filename = "Outputs/Gualala_Storm_Hydrology.png",
  plot = hydrology_panel,
  width = 12,
  height = 7,
  dpi = 300,
  bg = "white"
)

cat("\nSYNCHRONIZED HYDROLOGY GRAPHS SAVED\n")


# ==================================================
# STEP 18: Combined storm pulse visualization
# ==================================================

# Simplify the map layout for the animation.

animation_map <- pulse_map +
  labs(
    title = "Modeled Storm Pulse",
    subtitle = NULL,
    caption = paste0(
      "Active reaches: ",
      scales::comma(active_count),
      " (", round(active_percent, 1), "%)\n",
      "Red: snapped outlet | Green: USGS gage"
    )
  ) +
  theme(
    plot.title = element_text(size = 15),
    plot.caption = element_text(size = 9),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.position = "right"
  )

# Combine the map and synchronized graphs.

combined_frame <-
  (animation_map | hydrology_panel) +
  plot_layout(
    widths = c(1.15, 1)
  ) +
  plot_annotation(
    title = "South Fork Gualala River | January 2023 Storm",
    
    subtitle = paste0(
      format(
        test_datetime,
        "%B %d, %Y | %H:%M",
        tz = "UTC"
      ),
      " UTC | Storm hour ",
      test_hour,
      " of ",
      simulation_end_hour
    ),
    
    caption = paste0(
      "18,236 stream reaches | ",
      "Longest flow path: 65.81 km | ",
      "Assumed velocity: 2 m/s | ",
      "Maximum travel time: 9.14 hours\n",
      "Storm rainfall: 26.55 inches | ",
      "Runoff ratio: 43.37%\n",
      "Sources: USGS 11467510, CDEC Venado, ",
      "DEM-derived stream network\n",
      "GEOG 576 | Final Project | Zamora"
    ),
    
    theme = theme(
      plot.title = element_text(
        size = 22,
        face = "bold",
        color = "#173D5C"
      ),
      
      plot.subtitle = element_text(
        size = 14
      ),
      
      plot.caption = element_text(
        size = 10,
        hjust = 0,
        lineheight = 1.2
      ),
      
      plot.background = element_rect(
        fill = "white",
        color = NA
      ),
      
      plot.margin = margin(15, 15, 15, 15)
    )
  )

# Display the combined visualization.

print(combined_frame)

# Save the combined frame.

ggsave(
  filename = "Outputs/Gualala_Combined_Storm_Frame.png",
  plot = combined_frame,
  width = 16,
  height = 9,
  dpi = 150,
  bg = "white"
)

cat("\nCOMBINED STORM FRAME SAVED\n")
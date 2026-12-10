# ==================================================
# GEOG 576 - Final Project
# South Fork Gualala River Storm Pulse Model
# Revised animation incorporating professor feedback
# ==================================================

library(sf)
library(tidyverse)
library(lubridate)
library(patchwork)
library(scales)
library(av)

# ==================================================
# PART 1: Load prepared data
# ==================================================

prepared_routing <- readRDS(
  "Outputs/Prepared_Routing_Data.rds"
)

routing_data <- prepared_routing$reaches
routing_metrics <- prepared_routing$metrics

prepared_storm <- readRDS(
  "Outputs/Prepared_Storm_Data.rds"
)

storm_rain <- prepared_storm$rainfall
storm_discharge <- prepared_storm$discharge
storm_metrics <- prepared_storm$metrics

storm_start <- storm_metrics$start_UTC[1]

# ==================================================
# PART 2: Import spatial data
# ==================================================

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

# Join routing attributes to stream geometry.

pulse_network <- streams_utm %>%
  left_join(
    routing_data %>%
      select(
        grid_code,
        pulse_delay_hours,
        pulse_delay_hourly
      ),
    by = "grid_code"
  )

stopifnot(
  nrow(pulse_network) == 18236,
  !anyNA(pulse_network$pulse_delay_hourly)
)

# ==================================================
# PART 3: Isolate the selected storm pulse
# ==================================================

# Animate a 48-hour window surrounding the
# maximum hourly rainfall intensity.

animation_start <- 144
animation_end <- 192

animation_hours <- animation_start:animation_end

window_start <- storm_start + hours(animation_start)
window_end <- storm_start + hours(animation_end)

# Retain only the selected period for the graphs.

rain_window <- storm_rain %>%
  filter(
    elapsed_hours >= animation_start,
    elapsed_hours <= animation_end
  )

discharge_window <- storm_discharge %>%
  filter(
    elapsed_hours >= animation_start,
    elapsed_hours <= animation_end
  )

# Calculate rainfall within the selected window.

window_rainfall_in <- storm_rain %>%
  filter(
    elapsed_hours > animation_start,
    elapsed_hours <= animation_end
  ) %>%
  summarise(total = sum(rain_in)) %>%
  pull(total)

window_peak_Q <- max(discharge_window$Q_m3s)

cat("\nSELECTED ANIMATION WINDOW\n")

print(window_start)
print(window_end)

cat(
  "Window rainfall:",
  round(window_rainfall_in, 2),
  "inches\n"
)

cat(
  "Window peak discharge:",
  round(window_peak_Q, 2),
  "m3/s\n"
)

# ==================================================
# PART 4: Calculate the modeled storm pulse
# ==================================================

# Use the FULL rainfall record for routing.
# This preserves rainfall contributions from
# before the selected animation window.

rain_lookup <- setNames(
  storm_rain$effective_rain_mm,
  as.character(storm_rain$elapsed_hours)
)

maximum_intensity <- max(
  storm_rain$effective_rain_mm
)

calculate_pulse <- function(current_hour) {
  
  source_hour <-
    current_hour -
    pulse_network$pulse_delay_hourly
  
  intensity <- unname(
    rain_lookup[as.character(source_hour)]
  )
  
  intensity[is.na(intensity)] <- 0
  
  intensity
}

# ==================================================
# PART 5: Establish graph colors and fixed axes
# ==================================================

rain_light <- "#F6C58B"
rain_dark <- "#C66A16"

discharge_fill <- "#B8D8C4"
discharge_line <- "#176447"

time_marker <- "#D73027"

rain_ymax <- max(rain_window$rain_mm) * 1.10

discharge_ymax <-
  max(discharge_window$Q_m3s) * 1.10

time_breaks <- seq(
  animation_start,
  animation_end,
  by = 12
)

# Display dates and times rather than only
# elapsed storm hours.

time_labels <- format(
  storm_start + hours(time_breaks),
  "%b %d\n%H:%M",
  tz = "UTC"
)

# Fixed map extent prevents movement between frames.

map_bbox <- st_bbox(watershed_utm)

# ==================================================
# PART 6: Create a reusable animation frame
# ==================================================

make_storm_frame <- function(current_hour) {
  
  frame_network <- pulse_network
  
  frame_network$pulse_mm_hr <-
    calculate_pulse(current_hour)
  
  # Assign NA to inactive reaches so they appear gray.
  
  frame_network$display_intensity <- ifelse(
    frame_network$pulse_mm_hr > 0,
    frame_network$pulse_mm_hr,
    NA_real_
  )
  
  active_count <- sum(
    frame_network$pulse_mm_hr > 0
  )
  
  active_percent <-
    100 * active_count / nrow(frame_network)
  
  frame_time <- storm_start +
    hours(current_hour)
  
  # ==================================================
  # LARGE WATERSHED MAP
  # ==================================================
  
  frame_map <- ggplot() +
    
    geom_sf(
      data = watershed_utm,
      fill = "#F5F5F0",
      color = "#555555",
      linewidth = 0.4
    ) +
    
    geom_sf(
      data = frame_network,
      aes(
        color = display_intensity,
        linewidth = factor(MAJORITY)
      )
    ) +
    
    geom_sf(
      data = gage_utm,
      shape = 21,
      fill = "darkgreen",
      color = "white",
      size = 4
    ) +
    
    geom_sf(
      data = outlet_utm,
      shape = 21,
      fill = "#D73027",
      color = "white",
      size = 3.5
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
      guide = "none"
    ) +
    
    scale_color_gradientn(
      colors = c(
        "#D6EAF8",
        "#85C1E9",
        "#3498DB",
        "#2166AC",
        "#08306B"
      ),
      limits = c(0, maximum_intensity),
      breaks = c(0, 2, 4, 6, 8),
      na.value = "#C8CDD0",
      name = "Lagged effective precipitation (mm/hr)",
      guide = guide_colorbar(
        title.position = "top",
        barwidth = grid::unit(12, "cm"),
        barheight = grid::unit(0.4, "cm")
      )
    ) +
    
    coord_sf(
      xlim = c(
        map_bbox["xmin"],
        map_bbox["xmax"]
      ),
      ylim = c(
        map_bbox["ymin"],
        map_bbox["ymax"]
      ),
      datum = NA,
      expand = TRUE
    ) +
    
    labs(
      title = "Modeled Storm Pulse",
      
      subtitle = paste0(
        "Active reaches: ",
        comma(active_count),
        " / 18,236 (",
        round(active_percent, 1),
        "%)"
      ),
      
      caption = paste0(
        "Red: snapped outlet | Green: USGS gage\n",
        "Gray: inactive | Thickness: Strahler order"
      )
    ) +
    
    theme_void(base_size = 12) +
    
    theme(
      plot.title = element_text(
        face = "bold",
        size = 16,
        color = "#173D5C"
      ),
      
      plot.subtitle = element_text(size = 12),
      
      plot.caption = element_text(
        size = 9,
        hjust = 0
      ),
      
      legend.position = "bottom",
      legend.direction = "horizontal",
      
      legend.title = element_text(size = 10),
      
      plot.margin = margin(3, 3, 3, 3)
    )
  
  # ==================================================
  # SMALL ORANGE PRECIPITATION GRAPH
  # ==================================================
  
  frame_rain <- ggplot(rain_window) +
    
    geom_col(
      aes(
        x = elapsed_hours,
        y = rain_mm,
        fill = "Observed"
      ),
      width = 0.85
    ) +
    
    geom_col(
      aes(
        x = elapsed_hours,
        y = effective_rain_mm,
        fill = "Effective"
      ),
      width = 0.85
    ) +
    
    geom_vline(
      xintercept = current_hour,
      color = time_marker,
      linewidth = 0.7,
      linetype = "dashed"
    ) +
    
    scale_fill_manual(
      values = c(
        "Observed" = rain_light,
        "Effective" = rain_dark
      ),
      breaks = c("Observed", "Effective"),
      name = NULL
    ) +
    
    scale_x_continuous(
      breaks = time_breaks,
      labels = time_labels
    ) +
    
    coord_cartesian(
      xlim = c(animation_start, animation_end),
      ylim = c(0, rain_ymax),
      expand = FALSE
    ) +
    
    labs(
      title = "Hourly Precipitation",
      subtitle = "CDEC Venado",
      x = NULL,
      y = "Rainfall (mm/hr)"
    ) +
    
    theme_minimal(base_size = 10) +
    
    theme(
      plot.title = element_text(
        face = "bold",
        size = 12,
        color = rain_dark
      ),
      
      legend.position = "bottom",
      legend.text = element_text(size = 9),
      
      panel.grid.minor = element_blank(),
      
      axis.text.x = element_text(size = 8),
      
      plot.margin = margin(5, 5, 5, 5)
    )
  
  # ==================================================
  # SMALL GREEN DISCHARGE HYDROGRAPH
  # ==================================================
  
  frame_discharge <- ggplot(
    discharge_window,
    aes(elapsed_hours, Q_m3s)
  ) +
    
    geom_area(
      fill = discharge_fill,
      alpha = 0.8
    ) +
    
    geom_line(
      color = discharge_line,
      linewidth = 0.8
    ) +
    
    geom_vline(
      xintercept = current_hour,
      color = time_marker,
      linewidth = 0.7,
      linetype = "dashed"
    ) +
    
    geom_point(
      data = discharge_window %>%
        filter(elapsed_hours == current_hour),
      color = time_marker,
      size = 2.5
    ) +
    
    scale_x_continuous(
      breaks = time_breaks,
      labels = time_labels
    ) +
    
    coord_cartesian(
      xlim = c(animation_start, animation_end),
      ylim = c(0, discharge_ymax),
      expand = FALSE
    ) +
    
    labs(
      title = "Observed Discharge",
      subtitle = "USGS Gage 11467510",
      x = "Date and time (UTC)",
      y = "Discharge (m³/s)"
    ) +
    
    theme_minimal(base_size = 10) +
    
    theme(
      plot.title = element_text(
        face = "bold",
        size = 12,
        color = discharge_line
      ),
      
      panel.grid.minor = element_blank(),
      
      axis.text.x = element_text(size = 8),
      
      plot.margin = margin(5, 5, 5, 5)
    )
  
  # ==================================================
  # COMBINE MAP AND SMALLER GRAPHS
  # ==================================================
  
  frame_hydrology <-
    frame_rain / frame_discharge
  
  final_frame <-
    (frame_map | frame_hydrology) +
    
    plot_layout(
      widths = c(7, 3)
    ) +
    
    plot_annotation(
      
      title = "South Fork Gualala River",
      
      subtitle = paste0(
        "January 2023 Storm Pulse | ",
        format(
          frame_time,
          "%B %d, %Y | %H:%M",
          tz = "UTC"
        ),
        " UTC | Window hour ",
        current_hour - animation_start,
        " of ",
        animation_end - animation_start
      ),
      
      caption = paste0(
        "18,236 reaches | Longest flow path: 65.81 km",
        " | Assumed velocity: 2 m/s",
        " | Max. travel time: 9.14 hrs\n",
        "Full-event rainfall: 26.55 in",
        " | Window rainfall: ",
        round(window_rainfall_in, 2),
        " in | Runoff ratio: 43.37%\n",
        "Illustrative routing model | ",
        "Sources: USGS, CDEC Venado, DEM-derived streams",
        " | GEOG 576 | Zamora"
      ),
      
      theme = theme(
        
        plot.title = element_text(
          face = "bold",
          size = 24,
          color = "#173D5C"
        ),
        
        plot.subtitle = element_text(
          size = 14
        ),
        
        plot.caption = element_text(
          size = 10,
          hjust = 0,
          lineheight = 1.1
        ),
        
        plot.background = element_rect(
          fill = "white",
          color = NA
        ),
        
        plot.margin = margin(8, 8, 8, 8)
      )
    )
  
  return(final_frame)
}

# ==================================================
# PART 7: Preview the revised layout
# ==================================================

revised_preview <- make_storm_frame(161)

print(revised_preview)

ggsave(
  filename = "Outputs/Gualala_Revised_Preview.png",
  plot = revised_preview,
  width = 16,
  height = 9,
  dpi = 120,
  bg = "white"
)

cat("\nREVISED ANIMATION PREVIEW SAVED\n")


system2("open", "Outputs/Gualala_Revised_Preview.png")


# ==================================================
# PART 8: Render the revised storm pulse animation
# ==================================================

dir.create(
  "Outputs/Final_Frames",
  showWarnings = FALSE
)

animation_hours <- animation_start:animation_end

frame_files <- file.path(
  "Outputs/Final_Frames",
  sprintf("frame_%04d.png", seq_along(animation_hours))
)

# Render each hourly frame.

for (i in seq_along(animation_hours)) {
  
  ggsave(
    filename = frame_files[i],
    plot = make_storm_frame(animation_hours[i]),
    device = ragg::agg_png,
    width = 16,
    height = 9,
    dpi = 120,
    bg = "white"
  )
  
  stopifnot(
    file.exists(frame_files[i]),
    file.info(frame_files[i])$size > 0
  )
  
  cat(
    "Rendered frame",
    i,
    "of",
    length(animation_hours),
    "\n"
  )
  
  gc(verbose = FALSE)
}

# Verify all frames exist.

stopifnot(all(file.exists(frame_files)))

# Convert frames into the final MP4.

av::av_encode_video(
  input = frame_files,
  output = "Outputs/Gualala_Final_Storm_Pulse.mp4",
  framerate = 3
)

stopifnot(
  file.exists("Outputs/Gualala_Final_Storm_Pulse.mp4")
)

cat("\nFINAL ANIMATION COMPLETED\n")

# Open the finished video.

system2(
  "open",
  "Outputs/Gualala_Final_Storm_Pulse.mp4"
)


final_frames <- sort(
  list.files(
    "Outputs/Final_Frames",
    pattern = "^frame_[0-9]+\\.png$",
    full.names = TRUE
  )
)

stopifnot(length(final_frames) == 49)

av::av_encode_video(
  input = final_frames,
  output = "Outputs/Gualala_Final_Storm_Pulse_Slow.mp4",
  framerate = 2
)

system2(
  "open",
  "Outputs/Gualala_Final_Storm_Pulse_Slow.mp4"
)
# ==================================================
# GEOG 576 - Final Project
# South Fork Gualala River Storm Pulse Model
# Part 5: Storm pulse animation
# ==================================================

library(sf)
library(tidyverse)
library(lubridate)
library(patchwork)
library(scales)
library(av)

# ==================================================
# STEP 19: Create a reusable animation frame
# ==================================================

make_storm_frame <- function(current_hour) {
  
  # Calculate pulse intensity for the current hour.
  
  frame_network <- pulse_network
  
  frame_network$pulse_mm_hr <-
    calculate_pulse(current_hour)
  
  frame_active <- frame_network %>%
    filter(pulse_mm_hr > 0)
  
  frame_count <- nrow(frame_active)
  
  frame_percent <-
    100 * frame_count / nrow(frame_network)
  
  frame_time <- storm_start +
    hours(current_hour)
  
  # ==================================================
  # Create the dynamic watershed map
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
      aes(linewidth = factor(MAJORITY)),
      color = "#C8CDD0"
    ) +
    
    geom_sf(
      data = frame_active,
      aes(
        color = pulse_mm_hr,
        linewidth = factor(MAJORITY)
      )
    ) +
    
    geom_sf(
      data = gage_utm,
      shape = 21,
      fill = "darkgreen",
      color = "white",
      size = 3.5
    ) +
    
    geom_sf(
      data = outlet_utm,
      shape = 21,
      fill = "#D73027",
      color = "white",
      size = 3
    ) +
    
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
      name = "Lagged effective precipitation (mm/hr)",
      guide = guide_colorbar(
        barwidth = 12,
        barheight = 0.6
      )
    ) +
    
    labs(
      title = "Modeled Storm Pulse",
      subtitle = paste0(
        "Active reaches: ",
        comma(frame_count),
        " / 18,236 (",
        round(frame_percent, 1),
        "%)"
      ),
      caption = paste0(
        "Red: snapped outlet | Green: USGS gage\n",
        "Stream thickness represents Strahler order"
      )
    ) +
    
    coord_sf(datum = NA) +
    
    theme_void(base_size = 12) +
    
    theme(
      plot.title = element_text(
        face = "bold",
        size = 16,
        color = "#173D5C"
      ),
      plot.subtitle = element_text(size = 11),
      plot.caption = element_text(
        size = 9,
        hjust = 0
      ),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_text(size = 10),
      plot.margin = margin(8, 8, 8, 8)
    )
  
  # ==================================================
  # Dynamic precipitation graph
  # ==================================================
  
  frame_rain <- ggplot(storm_rain) +
    
    geom_col(
      aes(
        elapsed_hours,
        rain_mm,
        fill = "Observed precipitation"
      ),
      width = 0.9
    ) +
    
    geom_col(
      aes(
        elapsed_hours,
        effective_rain_mm,
        fill = "Effective precipitation"
      ),
      width = 0.9
    ) +
    
    geom_vline(
      xintercept = current_hour,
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
      subtitle = "CDEC Venado",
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
  # Dynamic discharge hydrograph
  # ==================================================
  
  frame_discharge <- ggplot(
    storm_discharge,
    aes(elapsed_hours, Q_m3s)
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
      xintercept = current_hour,
      color = "#D73027",
      linewidth = 0.8,
      linetype = "dashed"
    ) +
    
    geom_point(
      data = storm_discharge %>%
        filter(elapsed_hours == current_hour),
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
  
  # ==================================================
  # Combine all three dynamic visualizations
  # ==================================================
  
  frame_hydrology <-
    frame_rain / frame_discharge
  
  final_frame <-
    (frame_map | frame_hydrology) +
    
    plot_layout(
      widths = c(1.2, 1)
    ) +
    
    plot_annotation(
      title = paste0(
        "South Fork Gualala River | ",
        "January 2023 Storm"
      ),
      
      subtitle = paste0(
        format(
          frame_time,
          "%B %d, %Y | %H:%M",
          tz = "UTC"
        ),
        " UTC | Storm hour ",
        current_hour,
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
        "Illustrative length-based routing model ",
        "| Sources: USGS, CDEC, DEM-derived streams\n",
        "GEOG 576 | Final Project | Zamora"
      ),
      
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 22,
          color = "#173D5C"
        ),
        plot.subtitle = element_text(size = 14),
        plot.caption = element_text(
          size = 10,
          hjust = 0
        ),
        plot.background = element_rect(
          fill = "white",
          color = NA
        ),
        plot.margin = margin(12, 12, 12, 12)
      )
    )
  
  return(final_frame)
}

# ==================================================
# Preview the updated layout
# ==================================================

print(make_storm_frame(161))

# ==================================================
# Generate 25 test animation frames
# ==================================================

dir.create(
  "Outputs/Test_Frames",
  showWarnings = FALSE
)

test_hours <- 145:169

test_frame_files <- file.path(
  "Outputs/Test_Frames",
  sprintf(
    "frame_%04d.png",
    seq_along(test_hours)
  )
)

for (i in seq_along(test_hours)) {
  
  current_hour <- test_hours[i]
  
  ggsave(
    filename = test_frame_files[i],
    plot = make_storm_frame(current_hour),
    width = 16,
    height = 9,
    dpi = 100,
    bg = "white"
  )
  
  cat(
    "Rendered frame",
    i,
    "of",
    length(test_hours),
    "| Storm hour:",
    current_hour,
    "\n"
  )
}

# ==================================================
# Convert the test frames into an MP4 video
# ==================================================

av::av_encode_video(
  input = test_frame_files,
  output = "Outputs/Gualala_Test_Animation.mp4",
  framerate = 5
)

cat("\nTEST ANIMATION COMPLETED\n")


system2("open", "Outputs/Gualala_Test_Animation.mp4")
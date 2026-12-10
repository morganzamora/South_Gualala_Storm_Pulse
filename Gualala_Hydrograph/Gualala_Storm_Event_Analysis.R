
# ============================================================
# GEOG 576 - SOUTH FORK GUALALA RIVER WATERSHED
# Historical Precipitation and Discharge Event Analysis
#
# USGS Station: 11467510
# Precipitation Station: Venado (VEN)
# Watershed Area: 162 square miles (StreamStats)
# Study Period: 2007-2026
#
# Adapted from the Santee Reloaded assignment
#
# OBJECTIVES:
# 1. Prepare hourly precipitation and 15-minute discharge
# 2. Identify individual precipitation events
# 3. Identify the five largest precipitation events
# 4. Calculate runoff ratios and lag times for every event
# 5. Create a top-five comparison hydrograph
# 6. Create an all-events comparison hydrograph
# 7. Create a histogram of runoff ratios
# ============================================================


# ============================================================
# STEP 1: INSTALL AND LOAD REQUIRED PACKAGES
# ============================================================

# Packages are additional tools that allow R to read data,
# perform calculations, manipulate dates, and create graphs.
# This section installs any packages that are missing.

packages <- c(
  "readr",
  "dplyr",
  "lubridate",
  "ggplot2",
  "patchwork",
  "scales"
)

for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
}

library(readr)
library(dplyr)
library(lubridate)
library(ggplot2)
library(patchwork)
library(scales)


# ============================================================
# STEP 2: LOCATE THE DATA FILES
# ============================================================

# These are the actual locations of the Gualala discharge
# and Venado precipitation files on the computer.

folder <- "Gualala_Hydrograph"

discharge_file <- file.path(
  folder,
  "DailyData15MinuteIntervalsEXCEL copy.csv.gz"
)

precip_file <- file.path(
  folder,
  "Venado_Hourly_Precipitation_2007-2026.csv"
)

# Check that both files exist before continuing.

if (!file.exists(discharge_file)) {
  stop("Discharge file could not be located.")
}

if (!file.exists(precip_file)) {
  stop("Precipitation file could not be located.")
}

# Create a separate folder for all graphs and calculations.
# This preserves the original input data.

output_folder <- file.path(
  folder,
  "Storm_Analysis_Results"
)

dir.create(
  output_folder,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# STEP 3: WATERSHED AREA AND ANALYSIS SETTINGS
# ============================================================

# The drainage area was obtained from the StreamStats
# watershed delineation for South Fork Gualala.

area_sqmi <- 162

# Convert square miles into square feet.

area_sqft <- area_sqmi * 5280^2

# Define separate precipitation events using a minimum
# of 24 consecutive hours without measurable rainfall.

dry_hours <- 24

# Include up to 24 hours of discharge response after
# the last rainfall observation in each event.

recession_hours <- 24

# Flag suspicious hourly rainfall increases.
# This is a screening threshold, not a physical maximum.
# Flagged observations must be reviewed before submission.

max_hourly_rain <- 3

cat("\nWATERSHED INFORMATION\n")
cat("Drainage area:", area_sqmi, "square miles\n")
cat("Drainage area:", area_sqft, "square feet\n")


# ============================================================
# STEP 4: IMPORT AND PREPARE USGS DISCHARGE DATA
# ============================================================

# Read the original continuous discharge measurements.
# Do not convert these measurements into daily averages,
# because we need their original timing for lag calculations.

discharge <- read_csv(
  discharge_file,
  show_col_types = FALSE
)

# Select the correct monitoring station and parameter.
# USGS parameter 00060 represents discharge in cfs.
# Convert timestamps into numeric seconds for calculations.

q <- discharge %>%
  filter(
    monitoring_location_id == "USGS-11467510",
    as.character(parameter_code) %in% c("60", "00060")
  ) %>%
  transmute(
    t = as.numeric(as.POSIXct(time, tz = "UTC")),
    Q = as.numeric(value)
  ) %>%
  filter(is.finite(t)) %>%
  arrange(t)

if (nrow(q) == 0) {
  stop("No valid Gualala discharge records were found.")
}

if (anyDuplicated(q$t) > 0) {
  stop("Duplicate discharge timestamps were detected.")
}

# Function for displaying numeric timestamps as UTC dates.

utc <- function(x) {
  as.POSIXct(
    x,
    origin = "1970-01-01",
    tz = "UTC"
  )
}

cat("\nDISCHARGE DATA INFORMATION\n")
cat("Number of observations:", nrow(q), "\n")
print(range(utc(q$t)))

# Check the intervals between discharge measurements.
# Most intervals should equal 15 minutes.

cat("\nDISCHARGE INTERVALS IN MINUTES\n")
print(table(diff(q$t) / 60))


# ============================================================
# STEP 5: IMPORT VENADO PRECIPITATION DATA
# ============================================================

# Unlike the Santee precipitation data, the Venado
# tipping-bucket measurements are cumulative readings.
# They must be converted into hourly rainfall amounts.

precip_raw <- read_csv(
  precip_file,
  show_col_types = FALSE,
  col_types = cols(.default = col_character())
)

# CDEC timestamps are interpreted as fixed Pacific
# Standard Time (UTC-8), rather than daylight-saving time.
# Converting to numeric timestamps aligns them with USGS UTC.

p <- precip_raw %>%
  filter(
    STATION_ID == "VEN",
    DURATION == "H",
    SENSOR_NUMBER == "16"
  ) %>%
  transmute(
    t = as.numeric(
      as.POSIXct(
        `DATE TIME`,
        format = "%Y%m%d %H%M",
        tz = "Etc/GMT+8"
      )
    ),
    counter = suppressWarnings(as.numeric(VALUE)),
    flag = trimws(coalesce(DATA_FLAG, ""))
  ) %>%
  filter(is.finite(t)) %>%
  arrange(t)

if (nrow(p) == 0) {
  stop("No Venado hourly precipitation records were found.")
}

if (anyDuplicated(p$t) > 0) {
  stop("Duplicate precipitation timestamps were detected.")
}

cat("\nPRECIPITATION DATA INFORMATION\n")
cat("Number of observations:", nrow(p), "\n")
print(range(utc(p$t)))


# ============================================================
# STEP 6: CONVERT CUMULATIVE PRECIPITATION TO HOURLY RAINFALL
# ============================================================

# Create a complete sequence of hourly timestamps.
# Missing hours are retained as missing data rather than
# incorrectly assuming that no precipitation occurred.

p <- tibble(
  t = seq(
    min(p$t),
    max(p$t),
    by = 3600
  )
) %>%
  left_join(p, by = "t")

# Calculate the difference between consecutive cumulative
# rainfall readings to obtain hourly precipitation.
#
# Example:
# Previous reading = 3.84 inches
# Current reading = 3.94 inches
# Hourly precipitation = 0.10 inches
#
# Negative differences indicate possible counter resets.
# Very large positive differences may indicate errors.
# Both are flagged instead of being treated as rainfall.

p <- p %>%
  mutate(
    counter = if_else(
      flag == "" & counter >= 0,
      counter,
      NA_real_
    ),
    
    change = round(
      counter - lag(counter),
      5
    ),
    
    rain = if_else(
      change >= 0 & change <= max_hourly_rain,
      change,
      NA_real_
    )
  )

# Export missing or suspicious rainfall observations
# so that the quality-control decisions can be reviewed.

rainfall_QA <- p %>%
  filter(is.na(rain)) %>%
  mutate(datetime_UTC = utc(t))

write_csv(
  rainfall_QA,
  file.path(output_folder, "Rainfall_QA.csv")
)

cat("\nRAINFALL QUALITY CONTROL\n")
cat(
  "Unknown or flagged hourly intervals:",
  sum(is.na(p$rain)),
  "\n"
)


# ============================================================
# STEP 7: MATCH THE PRECIPITATION AND DISCHARGE DATE RANGES
# ============================================================

# Only analyze periods where the precipitation and
# discharge datasets overlap.

overlap_start <- max(
  min(q$t),
  min(p$t)
)

overlap_end <- min(
  max(q$t),
  max(p$t)
)

p <- p %>%
  filter(
    t >= overlap_start,
    t <= overlap_end
  )

cat("\nMATCHED STUDY PERIOD (UTC)\n")
print(utc(overlap_start))
print(utc(overlap_end))


# ============================================================
# STEP 8: AUTOMATICALLY IDENTIFY PRECIPITATION EVENTS
# ============================================================

# This is one of the major differences from Santee.
#
# Instead of manually selecting two storm dates, R identifies
# every period containing measurable precipitation.
#
# A new event begins after at least 24 consecutive dry hours.
# Missing rainfall intervals are not considered dry periods.

wet <- which(
  !is.na(p$rain) & p$rain > 0
)

if (length(wet) == 0) {
  stop("No positive rainfall observations were found.")
}

# Track missing rainfall observations throughout the record.

unknown <- c(
  0,
  cumsum(is.na(p$rain))
)

# Determine where each new precipitation event begins.

new_event <- c(
  TRUE,
  
  diff(wet) > dry_hours |
    
    (
      unknown[wet[-1]] -
        unknown[wet[-length(wet)]] > 0
    )
)

# Assign a unique identification number to each storm.

spells <- split(
  wet,
  cumsum(new_event)
)

# Identify the first and last wet hour for each event.

first_wet <- vapply(
  spells,
  min,
  integer(1)
)

last_wet <- vapply(
  spells,
  max,
  integer(1)
)

# Hourly precipitation represents accumulation over the
# preceding hour. Subtract one hour to define event onset.

event_starts <- p$t[first_wet] - 3600

event_ends <- p$t[last_wet]

cat("\nSTORM IDENTIFICATION\n")
cat(
  "Candidate precipitation events identified:",
  length(spells),
  "\n"
)


# ============================================================
# STEP 9: CREATE A DISCHARGE INTEGRATION FUNCTION
# ============================================================

# This function uses trapezoidal integration, as in Santee.
#
# Discharge is measured in cubic feet per second.
# Multiplying discharge by elapsed seconds produces
# a water volume in cubic feet.
#
# A regular 15-minute discharge interval is 900 seconds.

trap <- function(y, t) {
  
  sum(
    (head(y, -1) + tail(y, -1)) /
      2 * diff(t)
  )
  
}


# ============================================================
# STEP 10: ITERATIVE ANALYSIS OF EVERY PRECIPITATION EVENT
# ============================================================

# This section addresses instruction 4 of the assignment.
#
# R loops through every identified precipitation event.
# For each event it calculates:
#
# - Event start and end dates
# - Total precipitation
# - Peak precipitation intensity
# - Peak discharge
# - Peak-to-peak lag time
# - Total precipitation volume
# - Total discharge volume
# - Estimated direct runoff volume
# - Runoff ratio
#
# Events affected by missing data are recorded and flagged.

rows <- vector(
  "list",
  length(spells)
)

curves <- vector(
  "list",
  length(spells)
)

bars <- vector(
  "list",
  length(spells)
)

for (i in seq_along(spells)) {
  
  # Define the beginning and end of the rainfall event.
  
  a <- event_starts[i]
  b <- event_ends[i]
  
  # Determine when the next storm begins.
  
  next_start <- if (i < length(spells)) {
    event_starts[i + 1]
  } else {
    Inf
  }
  
  # Include a recession period without extending into
  # the next identified precipitation event.
  
  finish <- min(
    b + recession_hours * 3600,
    next_start
  )
  
  # Locate rainfall observations during the event.
  
  ix <- which(
    p$t > a & p$t <= finish
  )
  
  # Locate the preceding dry period.
  
  pre <- which(
    p$t > a - dry_hours * 3600 &
      p$t <= a
  )
  
  wet_ix <- spells[[i]]
  
  # Calculate total precipitation in inches.
  
  total <- sum(
    p$rain[wet_ix]
  )
  
  # Convert rainfall depth to feet and multiply by
  # watershed area to calculate precipitation volume.
  
  precip_volume <- (
    total / 12
  ) * area_sqft
  
  # Identify maximum hourly precipitation.
  
  peak_rain <- max(
    p$rain[wet_ix]
  )
  
  # Retain all timestamps tied for maximum rainfall.
  
  rain_peak_times <- p$t[
    wet_ix[
      p$rain[wet_ix] == peak_rain
    ]
  ]
  
  # Extract corresponding discharge measurements.
  
  f <- q[
    seq.int(
      max(1, findInterval(a, q$t)),
      min(
        nrow(q),
        findInterval(finish, q$t) + 1
      )
    ),
  ]
  
  f <- f %>%
    filter(
      t >= a,
      t <= finish
    )
  
  # ----------------------------------------------------------
  # Check whether this event has sufficient valid data.
  # ----------------------------------------------------------
  
  reason <- character()
  
  if (
    length(pre) != dry_hours ||
    anyNA(p$rain[pre]) ||
    any(p$rain[pre] > 0, na.rm = TRUE)
  ) {
    reason <- c(
      reason,
      "Uncertain storm start"
    )
  }
  
  if (
    finish > overlap_end ||
    length(ix) != (finish - a) / 3600 ||
    anyNA(p$rain[ix])
  ) {
    reason <- c(
      reason,
      "Rainfall gap or incomplete window"
    )
  }
  
  if (
    finish < b + recession_hours * 3600
  ) {
    reason <- c(
      reason,
      "Recession truncated by next event"
    )
  }
  
  if (
    nrow(f) < 2 ||
    min(f$t) != a ||
    max(f$t) != finish ||
    any(diff(f$t) != 900) ||
    any(!is.finite(f$Q) | f$Q < 0)
  ) {
    reason <- c(
      reason,
      "Incomplete 15-minute discharge"
    )
  }
  
  # Initialize calculated values.
  # Missing values remain NA for incomplete events.
  
  peak_Q <- NA_real_
  Q_peak_time <- NA_real_
  lag_min <- NA_real_
  lag_max <- NA_real_
  discharge_volume <- NA_real_
  direct_volume <- NA_real_
  runoff_ratio <- NA_real_
  
  # Only calculate complete event statistics when the
  # event passes the quality-control checks.
  
  if (length(reason) == 0) {
    
    # --------------------------------------------------------
    # PEAK DISCHARGE AND LAG TIME
    # --------------------------------------------------------
    
    peak_Q <- max(f$Q)
    
    Q_peak_time <- f$t[
      which.max(f$Q)
    ]
    
    # Calculate exact differences between observed timestamps.
    # If rainfall peaks are tied, retain the possible lag range.
    # The earliest rainfall peak is the primary convention.
    
    lag_min <- (
      Q_peak_time - max(rain_peak_times)
    ) / 60
    
    lag_max <- (
      Q_peak_time - min(rain_peak_times)
    ) / 60
    
    # --------------------------------------------------------
    # TOTAL DISCHARGE VOLUME
    # --------------------------------------------------------
    
    discharge_volume <- trap(
      f$Q,
      f$t
    )
    
    # --------------------------------------------------------
    # BASEFLOW SEPARATION
    # --------------------------------------------------------
    
    # Adapt the straight-line baseflow separation method
    # used in the Santee Reloaded assignment.
    #
    # Estimate baseflow by connecting the discharge at
    # the beginning and end of the analysis window.
    
    baseflow <- approx(
      x = c(a, finish),
      y = c(
        f$Q[1],
        tail(f$Q, 1)
      ),
      xout = f$t
    )$y
    
    # Estimated baseflow cannot exceed measured discharge.
    
    baseflow <- pmin(
      baseflow,
      f$Q
    )
    
    # Direct runoff is the discharge above estimated baseflow.
    
    direct_Q <- pmax(
      f$Q - baseflow,
      0
    )
    
    # Integrate direct runoff over time.
    
    direct_volume <- trap(
      direct_Q,
      f$t
    )
    
    # --------------------------------------------------------
    # RUNOFF RATIO
    # --------------------------------------------------------
    
    # Runoff ratio = direct runoff volume /
    # estimated precipitation volume.
    #
    # Both volumes are in cubic feet, so the ratio
    # is dimensionless.
    
    runoff_ratio <- direct_volume /
      precip_volume
    
    # --------------------------------------------------------
    # PREPARE EVENT DATA FOR OVERLAPPING HYDROGRAPHS
    # --------------------------------------------------------
    
    # Convert actual timestamps to elapsed hours.
    # Each precipitation event begins at Hour 0.
    # Rainfall and discharge retain their relative timing.
    
    curves[[i]] <- tibble(
      id = i,
      hour = (f$t - a) / 3600,
      Q = f$Q
    )
    
    bars[[i]] <- tibble(
      id = i,
      hour = (p$t[wet_ix] - a) / 3600,
      rain = p$rain[wet_ix]
    )
    
  }
  
  # Store the calculations for this event in a table.
  
  rows[[i]] <- tibble(
    
    id = i,
    
    start_UTC = utc(a),
    
    rain_end_UTC = utc(b),
    
    response_end_UTC = utc(finish),
    
    total_rain_in = total,
    
    peak_rain_in_hr = peak_rain,
    
    peak_Q_cfs = peak_Q,
    
    peak_Q_time_UTC = utc(Q_peak_time),
    
    first_peak_rain_time_UTC =
      utc(min(rain_peak_times)),
    
    last_peak_rain_time_UTC =
      utc(max(rain_peak_times)),
    
    lag_minutes = lag_max,
    
    lag_min_minutes = lag_min,
    
    peak_rain_ties = length(rain_peak_times),
    
    rain_volume_ft3 = precip_volume,
    
    total_Q_ft3 = discharge_volume,
    
    direct_runoff_ft3 = direct_volume,
    
    total_Q_ratio =
      discharge_volume / precip_volume,
    
    runoff_ratio = runoff_ratio,
    
    status = if (length(reason) > 0) {
      paste(reason, collapse = "; ")
    } else {
      "OK"
    }
    
  )
  
}


# ============================================================
# STEP 11: COMBINE ALL INDIVIDUAL EVENT CALCULATIONS
# ============================================================

# Combine the results from the iterative analysis into
# a single table containing every candidate storm.

all_events <- bind_rows(rows)

write_csv(
  all_events,
  file.path(
    output_folder,
    "All_Event_Calculations.csv"
  )
)

# Select events that passed the quality-control checks.
# Rank them by total precipitation, largest to smallest.

valid_events <- all_events %>%
  filter(status == "OK") %>%
  arrange(desc(total_rain_in))

if (nrow(valid_events) < 5) {
  stop(
    "Fewer than five complete events were identified. ",
    "Review the event quality-control results."
  )
}


# ============================================================
# STEP 12: IDENTIFY THE TOP FIVE PRECIPITATION EVENTS
# ============================================================

# This addresses instructions 2 and 3 of the assignment.
#
# Select the five largest analyzable storms based on
# total precipitation, not peak discharge.

top5 <- head(
  valid_events,
  5
)

cat("\n========================================\n")
cat("TOP FIVE PRECIPITATION EVENTS\n")
cat("========================================\n")

print(
  as.data.frame(
    top5 %>%
      select(
        id,
        start_UTC,
        rain_end_UTC,
        total_rain_in,
        peak_Q_cfs,
        peak_rain_in_hr,
        lag_minutes,
        runoff_ratio
      )
  )
)

write_csv(
  top5,
  file.path(
    output_folder,
    "Top_5_Event_Calculations.csv"
  )
)


# ============================================================
# STEP 13: CREATE RUNOFF RATIO AND LAG TIME VECTORS
# ============================================================

# The professor specifically requires storing the runoff
# ratios for individual events in a vector.
#
# A vector is an ordered collection of values in R.

runoff_ratios <- valid_events$runoff_ratio

lag_times <- valid_events$lag_minutes

# Calculate the arithmetic mean across all valid events.

mean_runoff_ratio <- mean(
  runoff_ratios
)

mean_lag_minutes <- mean(
  lag_times
)

mean_lag_hours <- mean_lag_minutes / 60

# Count all identified events and successfully analyzed events.

number_of_candidates <- nrow(all_events)

number_of_events <- nrow(valid_events)

number_of_excluded_events <-
  number_of_candidates - number_of_events

# Create a summary table.

summary_stats <- tibble(
  
  candidate_events = number_of_candidates,
  
  analyzed_events = number_of_events,
  
  excluded_events = number_of_excluded_events,
  
  mean_runoff_ratio = mean_runoff_ratio,
  
  mean_runoff_percent = mean_runoff_ratio * 100,
  
  mean_lag_minutes = mean_lag_minutes,
  
  mean_lag_hours = mean_lag_hours,
  
  median_runoff_ratio = median(runoff_ratios),
  
  negative_lags = sum(lag_times < 0),
  
  ratios_above_one = sum(runoff_ratios > 1)
  
)

cat("\n========================================\n")
cat("HISTORICAL STORM ANALYSIS SUMMARY\n")
cat("========================================\n")

print(as.data.frame(summary_stats))

cat("\nEVENT QUALITY CONTROL STATUS\n")

print(table(all_events$status))

# Save summary statistics.

write_csv(
  summary_stats,
  file.path(
    output_folder,
    "Summary_Statistics.csv"
  )
)

# Save the vectors so they can be reopened in R later.

saveRDS(
  list(
    runoff_ratios = runoff_ratios,
    lag_times = lag_times
  ),
  file.path(
    output_folder,
    "Event_Vectors.rds"
  )
)


# ============================================================
# STEP 14: PREPARE DATA FOR BOTH HYDROGRAPHS
# ============================================================

# Combine the individual storm discharge curves and
# precipitation observations into plotting tables.

F <- bind_rows(curves)

P <- bind_rows(bars)

# Identify the five largest events.

top_ids <- as.character(top5$id)

# Assign a unique color to each of the top five storms.

event_colors <- setNames(
  c(
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#CC79A7",
    "#A6761D"
  ),
  top_ids
)

# Create detailed legend labels containing the statistics
# requested by the professor:
#
# - Event dates
# - Total precipitation
# - Peak discharge
# - Lag time
# - Runoff ratio

event_labels <- sprintf(
  
  "%s to %s | P: %.2f in | Peak Q: %.0f cfs | Lag: %.0f min | C: %.3f",
  
  format(
    top5$start_UTC,
    "%Y-%m-%d",
    tz = "UTC"
  ),
  
  format(
    top5$rain_end_UTC,
    "%Y-%m-%d",
    tz = "UTC"
  ),
  
  top5$total_rain_in,
  
  top5$peak_Q_cfs,
  
  top5$lag_minutes,
  
  top5$runoff_ratio
  
)

# Assign the top-five events their corresponding colors.

F <- F %>%
  mutate(
    key = factor(
      as.character(id),
      levels = top_ids
    )
  )

P <- P %>%
  mutate(
    key = factor(
      as.character(id),
      levels = top_ids
    )
  )

# Create separate tables for the top-five hydrograph.

F5 <- F %>%
  filter(!is.na(key))

P5 <- P %>%
  filter(!is.na(key))

# Create a text annotation summarizing all analyzed events.

summary_label <- sprintf(
  
  "%d analyzed events / %d candidates | Mean lag: %.2f hours | Mean runoff ratio: %.3f",
  
  number_of_events,
  
  number_of_candidates,
  
  mean_lag_hours,
  
  mean_runoff_ratio
  
)

# Establish a consistent visual style for all three figures.

graph_style <- theme_minimal(
  base_size = 13
) +
  
  theme(
    
    panel.grid.minor = element_blank(),
    
    plot.title = element_text(
      face = "bold",
      size = 19,
      color = "#173D5C"
    ),
    
    plot.subtitle = element_text(
      size = 11
    ),
    
    legend.position = "top",
    
    legend.text = element_text(
      size = 10
    ),
    
    plot.caption = element_text(
      size = 9,
      hjust = 0
    )
    
  )


# ============================================================
# STEP 15: CREATE A FUNCTION FOR OVERLAPPING HYDROGRAPHS
# ============================================================

# This function creates two versions of the hydrograph.
#
# Version 1 displays only the top five precipitation events.
#
# Version 2 displays all analyzable events using thin gray
# lines and highlights the five largest with thicker colors.
#
# Both graphs use elapsed hours rather than calendar dates.

make_hydrograph <- function(show_all = FALSE) {
  
  # Determine the full duration of the plotted events.
  
  xmax <- max(
    if (show_all) F$hour else F5$hour
  )
  
  # Use identical horizontal axes for rainfall and discharge.
  
  xscale <- scale_x_continuous(
    
    limits = c(0, xmax),
    
    expand = expansion(
      mult = c(0, 0.01)
    )
    
  )
  
  # Initialize empty discharge and precipitation plots.
  
  flow_plot <- ggplot()
  
  rain_plot <- ggplot()
  
  # ----------------------------------------------------------
  # Add all events using thin gray lines when requested.
  # ----------------------------------------------------------
  
  if (show_all) {
    
    flow_plot <- flow_plot +
      
      geom_line(
        
        data = F,
        
        aes(
          x = hour,
          y = Q,
          group = id
        ),
        
        color = "grey65",
        
        linewidth = 0.15,
        
        alpha = 0.45
        
      )
    
    rain_plot <- rain_plot +
      
      geom_segment(
        
        data = P,
        
        aes(
          x = hour,
          xend = hour,
          y = 0,
          yend = -rain
        ),
        
        color = "grey65",
        
        linewidth = 0.15,
        
        alpha = 0.45
        
      )
    
  }
  
  # ----------------------------------------------------------
  # Add the five largest discharge events in bold colors.
  # ----------------------------------------------------------
  
  flow_plot <- flow_plot +
    
    geom_line(
      
      data = F5,
      
      aes(
        x = hour,
        y = Q,
        color = key,
        group = id
      ),
      
      linewidth = 1.1
      
    ) +
    
    scale_color_manual(
      
      values = event_colors,
      
      breaks = top_ids,
      
      labels = event_labels,
      
      name = NULL
      
    ) +
    
    guides(
      color = guide_legend(ncol = 1)
    ) +
    
    xscale +
    
    scale_y_continuous(
      labels = comma
    ) +
    
    labs(
      y = "Discharge (cfs)",
      x = NULL
    ) +
    
    graph_style +
    
    theme(
      
      axis.text.x = element_blank(),
      
      axis.ticks.x = element_blank()
      
    )
  
  # ----------------------------------------------------------
  # Plot precipitation beneath the discharge hydrograph.
  # ----------------------------------------------------------
  
  # Negative rainfall values make the precipitation
  # lines extend downward, as in the Santee assignment.
  #
  # The displayed axis labels remain positive.
  
  rain_plot <- rain_plot +
    
    geom_segment(
      
      data = P5,
      
      aes(
        x = hour,
        xend = hour,
        y = 0,
        yend = -rain,
        color = key
      ),
      
      linewidth = if (show_all) 0.7 else 1.4,
      
      alpha = 0.8
      
    ) +
    
    scale_color_manual(
      
      values = event_colors,
      
      guide = "none"
      
    ) +
    
    xscale +
    
    scale_y_continuous(
      
      labels = function(x) {
        abs(x)
      }
      
    ) +
    
    labs(
      
      x = "Elapsed hours since precipitation event onset (UTC)",
      
      y = "Hourly precipitation (in)"
      
    ) +
    
    graph_style
  
  # ----------------------------------------------------------
  # Combine discharge and precipitation into one figure.
  # ----------------------------------------------------------
  
  combined_graph <- (
    
    flow_plot / rain_plot
    
  ) +
    
    plot_layout(
      heights = c(3, 1.2)
    ) +
    
    plot_annotation(
      
      title = if (show_all) {
        
        "South Fork Gualala River - All Analyzable Storm Events"
        
      } else {
        
        "South Fork Gualala River - Top Five Precipitation Events"
        
      },
      
      subtitle = summary_label,
      
      caption = paste(
        
        "USGS 11467510 | CDEC Venado (VEN) | StreamStats area: 162 sq mi",
        
        "\n24-hour dry separation; 24-hour recession window.",
        
        "C = estimated direct runoff / precipitation volume."
        
      ),
      
      theme = graph_style
      
    )
  
  return(combined_graph)
  
}


# ============================================================
# STEP 16: CREATE TOP-FIVE PRECIPITATION EVENT HYDROGRAPH
# ============================================================

# This is the first required figure.
# It displays the five largest analyzable precipitation
# events with their corresponding discharge responses.

top_graph <- make_hydrograph(
  show_all = FALSE
)

print(top_graph)


# ============================================================
# STEP 17: CREATE ALL-EVENTS HYDROGRAPH
# ============================================================

# This is the second required figure.
# All complete precipitation events are displayed.
# The five largest are emphasized using bold colored lines.

all_graph <- make_hydrograph(
  show_all = TRUE
)

print(all_graph)


# ============================================================
# STEP 18: CREATE HISTOGRAM OF RUNOFF RATIOS
# ============================================================

# This is the third required figure.
#
# The histogram shows the distribution of individual
# runoff ratios calculated across the historical record.
#
# The dashed orange line represents the arithmetic mean.
#
# Ratios greater than 1 are retained for investigation,
# rather than being automatically deleted.

hist_graph <- ggplot(
  
  valid_events,
  
  aes(x = runoff_ratio)
  
) +
  
  geom_histogram(
    
    bins = 35,
    
    fill = "#0072B2",
    
    color = "white"
    
  ) +
  
  geom_vline(
    
    xintercept = mean_runoff_ratio,
    
    color = "#D55E00",
    
    linewidth = 1.2,
    
    linetype = "dashed"
    
  ) +
  
  labs(
    
    title = "South Fork Gualala River - Distribution of Runoff Ratios",
    
    subtitle = summary_label,
    
    x = "Runoff ratio (direct runoff volume / precipitation volume)",
    
    y = "Number of precipitation events",
    
    caption = paste(
      
      "Dashed orange line represents the mean runoff ratio.",
      
      "\nPrecipitation measured at Venado is used as a watershed rainfall proxy."
      
    )
    
  ) +
  
  graph_style

print(hist_graph)


# ============================================================
# STEP 19: EXPORT ALL THREE FIGURES
# ============================================================

# Save all figures as high-resolution JPG files.
#
# Dimensions follow the landscape format used in Santee:
# Width = 17 inches
# Height = 11 inches
# Resolution = 300 dpi
#
# These files can be inserted into PowerPoint for
# additional annotations and final submission.

ggsave(
  
  filename = file.path(
    output_folder,
    "Top_5_Hydrograph.jpg"
  ),
  
  plot = top_graph,
  
  width = 17,
  
  height = 11,
  
  units = "in",
  
  dpi = 300,
  
  bg = "white"
  
)

ggsave(
  
  filename = file.path(
    output_folder,
    "All_Events_Hydrograph.jpg"
  ),
  
  plot = all_graph,
  
  width = 17,
  
  height = 11,
  
  units = "in",
  
  dpi = 300,
  
  bg = "white"
  
)

ggsave(
  
  filename = file.path(
    output_folder,
    "Runoff_Ratio_Histogram.jpg"
  ),
  
  plot = hist_graph,
  
  width = 17,
  
  height = 11,
  
  units = "in",
  
  dpi = 300,
  
  bg = "white"
  
)


# ============================================================
# STEP 20: DISPLAY FINAL RESULTS
# ============================================================

cat("\n========================================\n")
cat("FINAL GUALALA STORM ANALYSIS RESULTS\n")
cat("========================================\n")

cat(
  "Watershed area:",
  area_sqmi,
  "square miles\n"
)

cat(
  "Candidate precipitation events:",
  number_of_candidates,
  "\n"
)

cat(
  "Successfully analyzed events:",
  number_of_events,
  "\n"
)

cat(
  "Events excluded by quality control:",
  number_of_excluded_events,
  "\n"
)

cat(
  "Mean lag time:",
  round(mean_lag_minutes, 2),
  "minutes\n"
)

cat(
  "Mean lag time:",
  round(mean_lag_hours, 2),
  "hours\n"
)

cat(
  "Mean runoff ratio:",
  round(mean_runoff_ratio, 4),
  "\n"
)

cat(
  "Mean runoff percentage:",
  round(mean_runoff_ratio * 100, 2),
  "%\n"
)

cat(
  "Events with negative lag times:",
  sum(lag_times < 0),
  "\n"
)

cat(
  "Events with runoff ratios greater than 1:",
  sum(runoff_ratios > 1),
  "\n"
)

cat("\nTOP FIVE EVENTS\n")

print(
  as.data.frame(
    top5 %>%
      select(
        start_UTC,
        rain_end_UTC,
        total_rain_in,
        peak_Q_cfs,
        lag_minutes,
        runoff_ratio
      )
  )
)

cat("\nAll results saved to:\n")

cat(output_folder, "\n")

cat("\nANALYSIS COMPLETED\n")

cat(
  "Review rainfall quality, excluded events, peak ties,",
  "negative lag times and runoff ratios before submission.\n"
)

# Display the top-five hydrograph as the final plot.

print(top_graph)

# ============================================================
# END OF SCRIPT
# ============================================================






















# ============================================================
# STEP 21: AUDIT THE INITIAL STORM ANALYSIS
# ============================================================

# Check the 15 largest candidate storms, including
# those that were excluded by quality control.

cat("\n15 LARGEST CANDIDATE STORMS\n")

print(
  all_events %>%
    arrange(desc(total_rain_in)) %>%
    select(
      id,
      start_UTC,
      rain_end_UTC,
      total_rain_in,
      peak_Q_cfs,
      lag_minutes,
      runoff_ratio,
      status
    ) %>%
    head(15),
  width = Inf
)

# Check the largest excluded precipitation events.

cat("\nLARGEST EXCLUDED EVENTS\n")

print(
  all_events %>%
    filter(status != "OK") %>%
    arrange(desc(total_rain_in)) %>%
    select(
      id,
      start_UTC,
      total_rain_in,
      status
    ) %>%
    head(10),
  width = Inf
)

# Count negative, zero, and positive lag times.

cat("\nLAG TIME DISTRIBUTION\n")

print(
  valid_events %>%
    summarise(
      negative_lags = sum(lag_minutes < 0),
      zero_lags = sum(lag_minutes == 0),
      positive_lags = sum(lag_minutes > 0),
      minimum_lag = min(lag_minutes),
      maximum_lag = max(lag_minutes),
      median_lag = median(lag_minutes)
    ),
  width = Inf
)


# ============================================================
# STEP 22: INVESTIGATE THE TWO LARGEST EXCLUDED STORMS
# ============================================================

# These two storms were excluded during the initial
# quality-control process, despite ranking among the
# five largest recorded precipitation events.

inspect_ids <- c(469, 285)

for (event_id in inspect_ids) {
  
  # Retrieve the original event information.
  
  e <- all_events %>%
    filter(id == event_id)
  
  a <- as.numeric(e$start_UTC)
  b <- as.numeric(e$rain_end_UTC)
  finish <- as.numeric(e$response_end_UTC)
  
  cat("\n========================================\n")
  cat("INVESTIGATING EVENT:", event_id, "\n")
  cat("========================================\n")
  
  # Display the full event information without
  # truncating the quality-control explanation.
  
  print(as.data.frame(e))
  
  cat("\nFull exclusion reason:\n")
  cat(e$status, "\n")
  
  # Examine rainfall during the 24 hours preceding
  # the event to verify whether its start is reliable.
  
  pre_rain <- p %>%
    filter(
      t > a - 24 * 3600,
      t <= a
    )
  
  cat("\nRAINFALL BEFORE EVENT\n")
  cat("Missing hours:", sum(is.na(pre_rain$rain)), "\n")
  cat("Wet hours:", sum(pre_rain$rain > 0,
                        na.rm = TRUE), "\n")
  
  # Examine missing rainfall during the storm itself.
  
  storm_rain <- p %>%
    filter(t > a, t <= b)
  
  cat("\nMISSING RAINFALL DURING STORM\n")
  
  print(as.data.frame(
    storm_rain %>%
      filter(is.na(rain)) %>%
      mutate(datetime_UTC = utc(t))
  ))
  
  # Examine rainfall during the recession period.
  
  post_rain <- p %>%
    filter(
      t > b,
      t <= b + 24 * 3600
    )
  
  cat("\nRAINFALL DURING RECESSION PERIOD\n")
  cat("Missing hours:", sum(is.na(post_rain$rain)), "\n")
  cat("Wet hours:", sum(post_rain$rain > 0,
                        na.rm = TRUE), "\n")
  
  print(as.data.frame(
    post_rain %>%
      filter(is.na(rain) | rain > 0) %>%
      mutate(datetime_UTC = utc(t))
  ))
  
  # Extract the discharge measurements associated
  # with the original event response window.
  
  flow <- q %>%
    filter(t >= a, t <= finish) %>%
    mutate(
      datetime_UTC = utc(t),
      gap_minutes = (t - lag(t)) / 60
    )
  
  cat("\nDISCHARGE DATA CHECK\n")
  cat("Number of observations:", nrow(flow), "\n")
  
  if (nrow(flow) > 0) {
    
    cat("First observation:",
        format(utc(min(flow$t))), "\n")
    
    cat("Last observation:",
        format(utc(max(flow$t))), "\n")
    
    cat("Maximum observed discharge:",
        max(flow$Q, na.rm = TRUE), "cfs\n")
    
    cat("Largest discharge interval:",
        max(flow$gap_minutes, na.rm = TRUE),
        "minutes\n")
    
    # Identify the exact timestamps where discharge
    # observations are not spaced 15 minutes apart.
    
    cat("\nIRREGULAR DISCHARGE INTERVALS\n")
    
    print(as.data.frame(
      flow %>%
        filter(
          !is.na(gap_minutes),
          gap_minutes != 15
        ) %>%
        select(
          datetime_UTC,
          Q,
          gap_minutes
        )
    ))
    
    # Check whether the observed discharge peak
    # occurred near a missing measurement.
    
    peak_row <- which.max(flow$Q)
    
    cat("\nOBSERVED PEAK DISCHARGE TIME\n")
    print(flow$datetime_UTC[peak_row])
    
    cat("\nDISCHARGE AROUND THE OBSERVED PEAK\n")
    
    print(as.data.frame(
      flow %>%
        filter(
          abs(t - flow$t[peak_row]) <= 3600
        ) %>%
        select(
          datetime_UTC,
          Q,
          gap_minutes
        )
    ))
  }
}

cat("\nSTEP 22 AUDIT COMPLETED\n")


# ============================================================
# STEP 23: INVESTIGATE MISSING RAINFALL COUNTER READINGS
# ============================================================

# Venado measures cumulative precipitation.
# Comparing readings before and after a missing interval
# may allow us to recover the total rainfall across the gap.
#
# This does not automatically recover the exact hourly
# rainfall intensity within the missing interval.

inspect_ids <- c(469, 285)

for (event_id in inspect_ids) {
  
  e <- all_events %>%
    filter(id == event_id)
  
  a <- as.numeric(e$start_UTC)
  b <- as.numeric(e$rain_end_UTC)
  
  cat("\n========================================\n")
  cat("RAINFALL COUNTER AUDIT:", event_id, "\n")
  cat("========================================\n")
  
  # Examine the 48 hours preceding the storm.
  # This helps determine whether rainfall began earlier
  # than our original storm identification suggested.
  
  before <- p %>%
    filter(
      t >= a - 48 * 3600,
      t <= a + 6 * 3600
    ) %>%
    mutate(datetime_UTC = utc(t)) %>%
    select(
      datetime_UTC,
      counter,
      change,
      rain,
      flag
    )
  
  cat("\nRAINFALL BEFORE STORM START\n")
  print(as.data.frame(before))
  
  # Examine the rainfall immediately before and after
  # the identified end of the storm.
  
  after <- p %>%
    filter(
      t >= b - 6 * 3600,
      t <= b + 48 * 3600
    ) %>%
    mutate(datetime_UTC = utc(t)) %>%
    select(
      datetime_UTC,
      counter,
      change,
      rain,
      flag
    )
  
  cat("\nRAINFALL AFTER STORM END\n")
  print(as.data.frame(after))
  
  # Identify nearby candidate precipitation events.
  # These may be parts of the same larger storm system.
  
  nearby <- all_events %>%
    filter(
      as.numeric(start_UTC) <= b + 72 * 3600,
      as.numeric(rain_end_UTC) >= a - 72 * 3600
    ) %>%
    select(
      id,
      start_UTC,
      rain_end_UTC,
      total_rain_in,
      status
    )
  
  cat("\nNEARBY PRECIPITATION EVENTS\n")
  print(as.data.frame(nearby))
  
  # Check the original unmodified precipitation records.
  # This helps distinguish missing readings from readings
  # that were removed because of a data-quality flag.
  
  raw_check <- precip_raw %>%
    mutate(
      raw_time = as.numeric(
        as.POSIXct(
          `DATE TIME`,
          format = "%Y%m%d %H%M",
          tz = "Etc/GMT+8"
        )
      )
    ) %>%
    filter(
      (raw_time >= a - 48 * 3600 &
         raw_time <= a + 6 * 3600) |
        (raw_time >= b - 6 * 3600 &
           raw_time <= b + 48 * 3600)
    ) %>%
    mutate(datetime_UTC = utc(raw_time)) %>%
    select(
      datetime_UTC,
      VALUE,
      DATA_FLAG
    )
  
  cat("\nORIGINAL FLAGGED OR NONNUMERIC READINGS\n")
  
  print(as.data.frame(
    raw_check %>%
      filter(
        is.na(suppressWarnings(as.numeric(VALUE))) |
          trimws(coalesce(DATA_FLAG, "")) != ""
      )
  ))
}

cat("\nSTEP 23 AUDIT COMPLETED\n")

# ============================================================
# STEP 24: RECOVER RAINFALL ACROSS MISSING COUNTER READINGS
# ============================================================

# Preserve the original rainfall dataset.

p_original <- p
p_corrected <- p

# Track which rainfall values are reconstructed.

p_corrected$recovered <- FALSE
p_corrected$estimated_hourly <- FALSE

# Identify valid cumulative counter readings.

known <- which(is.finite(p_corrected$counter))

# Create a table documenting recovered rainfall gaps.

gap_records <- list()

# Examine consecutive valid counter readings.

for (j in seq_len(length(known) - 1)) {
  
  left <- known[j]
  right <- known[j + 1]
  
  gap_hours <- right - left
  
  # Only investigate gaps of up to 24 hours.
  # Longer gaps remain unresolved.
  
  if (gap_hours > 1 && gap_hours <= 24) {
    
    recovered_total <- round(
      p_corrected$counter[right] -
        p_corrected$counter[left],
      5
    )
    
    # Reject negative differences and suspicious increases.
    # These may represent counter resets or sensor errors.
    
    if (
      recovered_total >= 0 &&
      recovered_total / gap_hours <= max_hourly_rain
    ) {
      
      affected <- seq.int(left + 1, right)
      
      # Only reconstruct intervals that are missing.
      
      if (all(is.na(p_corrected$rain[affected]))) {
        
        # Distribute the recovered rainfall across the gap.
        # This preserves the total rainfall volume.
        # Positive reconstructed hourly values are estimates,
        # not actual measured hourly intensities.
        
        p_corrected$rain[affected] <-
          recovered_total / gap_hours
        
        p_corrected$recovered[affected] <- TRUE
        
        p_corrected$estimated_hourly[affected] <-
          recovered_total > 0
        
        # Record the correction for documentation.
        
        gap_records[[length(gap_records) + 1]] <-
          tibble(
            start_UTC = utc(p_corrected$t[left]),
            end_UTC = utc(p_corrected$t[right]),
            gap_hours = gap_hours,
            recovered_rain_in = recovered_total,
            estimated_hourly_in =
              recovered_total / gap_hours
          )
      }
    }
  }
}

# Combine all documented rainfall corrections.

gap_recovery <- bind_rows(gap_records)

# Compare missing rainfall before and after correction.

cat("\nRAINFALL RECOVERY SUMMARY\n")

cat(
  "Original unknown rainfall hours:",
  sum(is.na(p_original$rain)), "\n"
)

cat(
  "Remaining unknown rainfall hours:",
  sum(is.na(p_corrected$rain)), "\n"
)

cat(
  "Recovered hourly intervals:",
  sum(p_corrected$recovered), "\n"
)

cat(
  "Estimated positive rainfall intervals:",
  sum(p_corrected$estimated_hourly), "\n"
)

cat(
  "Total recovered rainfall:",
  sum(gap_recovery$recovered_rain_in),
  "inches\n"
)

# Display corrections containing positive rainfall.

cat("\nRECOVERED POSITIVE RAINFALL GAPS\n")

print(as.data.frame(
  gap_recovery %>%
    filter(recovered_rain_in > 0) %>%
    arrange(desc(recovered_rain_in)) %>%
    head(20)
))

# Save the correction log for documentation.

write_csv(
  gap_recovery,
  file.path(
    output_folder,
    "Rainfall_Gap_Recovery.csv"
  )
)

cat("\nSTEP 24 COMPLETED\n")


# ============================================================
# STEP 25: REIDENTIFY STORMS USING CORRECTED RAINFALL
# ============================================================

# Preserve the original event calculations for comparison.

original_events <- all_events
original_top5 <- top5

# Use the corrected precipitation dataset.

p <- p_corrected

# Identify all hours containing measurable precipitation.

wet <- which(!is.na(p$rain) & p$rain > 0)

# A separate storm requires at least 24 consecutive
# verified dry hours.
#
# Missing rainfall alone does not establish that
# one storm ended and another began.

new_event <- rep(FALSE, length(wet))
new_event[1] <- TRUE

for (j in seq.int(2, length(wet))) {
  
  previous <- wet[j - 1]
  current <- wet[j]
  
  between <- if (current - previous > 1) {
    p$rain[seq.int(previous + 1, current - 1)]
  } else {
    numeric(0)
  }
  
  # Identify consecutive verified dry hours.
  # Missing observations interrupt a verified dry period.
  
  dry <- !is.na(between) & between == 0
  
  runs <- rle(dry)
  
  longest_dry <- max(
    c(0, runs$lengths[runs$values])
  )
  
  new_event[j] <- longest_dry >= dry_hours
}

# Group rainfall observations into revised storm events.

spells <- split(wet, cumsum(new_event))

first_wet <- vapply(spells, min, integer(1))
last_wet <- vapply(spells, max, integer(1))

event_starts <- p$t[first_wet] - 3600
event_ends <- p$t[last_wet]

# Create a revised preliminary storm inventory.

revised_inventory <- bind_rows(
  lapply(seq_along(spells), function(i) {
    
    ix <- seq.int(first_wet[i], last_wet[i])
    
    observed <- ix[
      !is.na(p$rain[ix]) &
        !p$estimated_hourly[ix]
    ]
    
    # Identify the largest measured hourly rainfall.
    
    measured_peak <- if (length(observed) > 0) {
      max(p$rain[observed])
    } else {
      NA_real_
    }
    
    # Identify reconstructed rainfall gaps that
    # overlap this storm.
    
    event_gaps <- gap_recovery %>%
      filter(
        as.numeric(end_UTC) > event_starts[i],
        as.numeric(start_UTC) < event_ends[i],
        recovered_rain_in > 0
      )
    
    # If the total rainfall across a reconstructed
    # gap equals or exceeds the measured hourly peak,
    # the true peak timing cannot be guaranteed.
    
    uncertain_peak <-
      is.na(measured_peak) ||
      anyNA(p$rain[ix]) ||
      any(event_gaps$recovered_rain_in >= measured_peak)
    
    tibble(
      id = i,
      
      start_UTC = utc(event_starts[i]),
      
      rain_end_UTC = utc(event_ends[i]),
      
      duration_hours =
        (event_ends[i] - event_starts[i]) / 3600,
      
      total_rain_in =
        sum(p$rain[ix], na.rm = TRUE),
      
      unknown_rain_hours =
        sum(is.na(p$rain[ix])),
      
      reconstructed_hours =
        sum(p$estimated_hourly[ix]),
      
      measured_peak_rain =
        measured_peak,
      
      uncertain_peak_timing =
        uncertain_peak
    )
  })
)

# Rank the revised storms by recorded and recovered
# precipitation totals.
#
# Events with unresolved rainfall gaps may have
# incomplete totals and must be interpreted carefully.

revised_inventory <- revised_inventory %>%
  arrange(desc(total_rain_in))

# Save the revised storm inventory.

write_csv(
  revised_inventory,
  file.path(
    output_folder,
    "Revised_Storm_Inventory.csv"
  )
)

# Display the updated storm rankings.

cat("\n========================================\n")
cat("REVISED STORM IDENTIFICATION\n")
cat("========================================\n")

cat(
  "Original candidate events:",
  nrow(original_events), "\n"
)

cat(
  "Revised candidate events:",
  nrow(revised_inventory), "\n"
)

cat(
  "Events containing unresolved rainfall gaps:",
  sum(revised_inventory$unknown_rain_hours > 0),
  "\n"
)

cat(
  "Events with uncertain rainfall peak timing:",
  sum(revised_inventory$uncertain_peak_timing),
  "\n"
)

cat("\nREVISED TOP 10 PRECIPITATION EVENTS\n")

print(as.data.frame(
  head(revised_inventory, 10)
))

cat("\nSTEP 25 COMPLETED\n")


# ============================================================
# STEP 26: RECALCULATE ALL REVISED PRECIPITATION EVENTS
# ============================================================

# Use the revised storm boundaries and corrected rainfall.
# Preserve the original datasets and calculation tables.

# Allow a single missing 15-minute discharge observation
# for volume integration. Larger gaps remain unresolved.

max_Q_gap_minutes <- 30

# Keep the original 24-hour recession window so that
# the methodology remains consistent across events.

recession_hours <- 24

# Create new storage lists for the revised analysis.

final_rows <- vector("list", length(spells))
final_curves <- vector("list", length(spells))
final_bars <- vector("list", length(spells))


# ============================================================
# ITERATE THROUGH EVERY REVISED PRECIPITATION EVENT
# ============================================================

for (i in seq_along(spells)) {
  
  # Identify the beginning and end of the storm.
  
  a <- event_starts[i]
  b <- event_ends[i]
  
  # Identify the beginning of the next storm.
  
  next_start <- if (i < length(spells)) {
    event_starts[i + 1]
  } else {
    Inf
  }
  
  # Include the recession period without overlapping
  # the beginning of the next precipitation event.
  
  finish <- min(
    b + recession_hours * 3600,
    next_start,
    overlap_end
  )
  
  # Retrieve rainfall during this storm.
  
  ix <- seq.int(first_wet[i], last_wet[i])
  
  r <- p[ix, ]
  
  # Retrieve information from the revised storm inventory.
  
  inventory <- revised_inventory %>%
    filter(id == i)
  
  total_rain <- inventory$total_rain_in
  
  # Convert rainfall depth into precipitation volume.
  
  rain_volume <- (total_rain / 12) * area_sqft
  
  # Identify measured rainfall observations.
  # Do not treat reconstructed positive rainfall as
  # measured hourly precipitation.
  
  measured <- r %>%
    filter(
      !is.na(rain),
      !estimated_hourly
    )
  
  peak_rain <- if (nrow(measured) > 0) {
    max(measured$rain)
  } else {
    NA_real_
  }
  
  peak_rain_times <- measured$t[
    measured$rain == peak_rain
  ]
  
  rain_peak_time <- if (length(peak_rain_times) > 0) {
    min(peak_rain_times)
  } else {
    NA_real_
  }
  
  # Retrieve the original observed discharge measurements.
  
  f <- q %>%
    filter(
      t >= a,
      t <= finish
    ) %>%
    arrange(t)
  
  # Initialize results and quality-control flags.
  
  peak_Q <- NA_real_
  peak_Q_time <- NA_real_
  lag_minutes <- NA_real_
  lag_latest_minutes <- NA_real_
  
  total_Q_volume <- NA_real_
  direct_volume <- NA_real_
  runoff_ratio <- NA_real_
  
  largest_gap <- NA_real_
  Q_gap_near_peak <- FALSE
  
  notes <- character()
  
  # Check the dry period before the event.
  
  pre <- p %>%
    filter(
      t > a - dry_hours * 3600,
      t <= a
    )
  
  start_verified <-
    nrow(pre) == dry_hours &&
    !anyNA(pre$rain) &&
    all(pre$rain == 0)
  
  if (!start_verified) {
    notes <- c(notes, "Uncertain storm onset")
  }
  
  # Check rainfall completeness during the storm.
  
  rain_complete <- !anyNA(r$rain)
  
  if (!rain_complete) {
    notes <- c(notes, "Unresolved rainfall gap")
  }
  
  # Check the rainfall during the recession period.
  
  post <- p %>%
    filter(
      t > b,
      t <= finish
    )
  
  recession_complete <-
    finish == b + recession_hours * 3600 &&
    nrow(post) == recession_hours &&
    !anyNA(post$rain) &&
    all(post$rain == 0)
  
  if (!recession_complete) {
    notes <- c(notes, "Uncertain recession window")
  }
  
  # Check discharge coverage.
  
  flow_complete <- FALSE
  
  if (nrow(f) >= 2) {
    
    largest_gap <- max(diff(f$t)) / 60
    
    flow_complete <-
      min(f$t) == a &&
      max(f$t) == finish &&
      largest_gap <= max_Q_gap_minutes &&
      all(is.finite(f$Q)) &&
      all(f$Q >= 0)
    
  }
  
  if (!flow_complete) {
    notes <- c(notes, "Incomplete discharge coverage")
  }
  
  # ==========================================================
  # CALCULATE OBSERVED PEAK DISCHARGE AND LAG
  # ==========================================================
  
  # Calculate observed peak values even when an event
  # has quality-control limitations.
  
  if (nrow(f) > 0 && any(is.finite(f$Q))) {
    
    peak_Q <- max(f$Q, na.rm = TRUE)
    
    peak_Q_time <- f$t[
      which.max(f$Q)
    ]
    
    if (is.finite(rain_peak_time)) {
      
      lag_minutes <-
        (peak_Q_time - rain_peak_time) / 60
      
      lag_latest_minutes <-
        (peak_Q_time - max(peak_rain_times)) / 60
      
    }
    
    # Determine whether a discharge gap occurred
    # close to the observed peak.
    
    if (nrow(f) >= 2) {
      
      gap_positions <- which(diff(f$t) > 900)
      
      if (length(gap_positions) > 0) {
        
        Q_gap_near_peak <- any(
          f$t[gap_positions] <= peak_Q_time + 3600 &
            f$t[gap_positions + 1] >= peak_Q_time - 3600
        )
        
      }
    }
  }
  
  # Flag uncertain peak timing without changing
  # negative lag values into positive values.
  
  lag_reliable <-
    flow_complete &&
    start_verified &&
    rain_complete &&
    recession_complete &&
    !inventory$uncertain_peak_timing &&
    !Q_gap_near_peak &&
    is.finite(lag_minutes)
  
  if (!lag_reliable) {
    notes <- c(notes, "Observed lag uncertain")
  }
  
  # ==========================================================
  # CALCULATE DISCHARGE VOLUME AND RUNOFF RATIO
  # ==========================================================
  
  # Short discharge gaps are integrated using the
  # actual elapsed time between measurements.
  # This assumes linear change across those short gaps.
  
  if (
    flow_complete &&
    rain_complete &&
    rain_volume > 0
  ) {
    
    total_Q_volume <- trap(f$Q, f$t)
    
    # Estimate baseflow using the straight-line
    # separation method from Santee Reloaded.
    
    baseflow <- approx(
      x = c(a, finish),
      y = c(f$Q[1], tail(f$Q, 1)),
      xout = f$t
    )$y
    
    baseflow <- pmin(baseflow, f$Q)
    
    direct_Q <- pmax(f$Q - baseflow, 0)
    
    direct_volume <- trap(direct_Q, f$t)
    
    runoff_ratio <- direct_volume / rain_volume
    
  }
  
  # A runoff ratio is accepted into the primary mean
  # only when the event boundaries and data are adequate.
  
  ratio_reliable <-
    start_verified &&
    rain_complete &&
    recession_complete &&
    flow_complete &&
    is.finite(runoff_ratio)
  
  # Store all event results, including uncertain events.
  
  final_rows[[i]] <- tibble(
    
    id = i,
    
    start_UTC = utc(a),
    
    rain_end_UTC = utc(b),
    
    response_end_UTC = utc(finish),
    
    total_rain_in = total_rain,
    
    peak_rain_in_hr = peak_rain,
    
    peak_rain_time_UTC = utc(rain_peak_time),
    
    peak_Q_cfs = peak_Q,
    
    peak_Q_time_UTC = utc(peak_Q_time),
    
    lag_minutes = lag_minutes,
    
    lag_latest_minutes = lag_latest_minutes,
    
    lag_hours = lag_minutes / 60,
    
    peak_rain_ties = length(peak_rain_times),
    
    rain_volume_ft3 = rain_volume,
    
    total_Q_ft3 = total_Q_volume,
    
    direct_runoff_ft3 = direct_volume,
    
    total_Q_ratio = total_Q_volume / rain_volume,
    
    runoff_ratio = runoff_ratio,
    
    runoff_percent = runoff_ratio * 100,
    
    reconstructed_rain_hours =
      inventory$reconstructed_hours,
    
    unknown_rain_hours =
      inventory$unknown_rain_hours,
    
    largest_Q_gap_minutes = largest_gap,
    
    ratio_reliable = ratio_reliable,
    
    lag_reliable = lag_reliable,
    
    status = if (length(notes) == 0) {
      "OK"
    } else {
      paste(unique(notes), collapse = "; ")
    }
    
  )
  
  # ==========================================================
  # STORE DISCHARGE AND RAINFALL FOR GRAPHING
  # ==========================================================
  
  # Keep available observations even for events
  # with incomplete calculations.
  
  if (nrow(f) > 0) {
    
    # Break the plotted curve at large discharge gaps
    # rather than drawing misleading connecting lines.
    
    segment <- cumsum(
      c(TRUE, diff(f$t) > 1800)
    )
    
    final_curves[[i]] <- tibble(
      id = i,
      hour = (f$t - a) / 3600,
      Q = f$Q,
      segment = segment
    )
    
  }
  
  final_bars[[i]] <- r %>%
    filter(!is.na(rain), rain > 0) %>%
    transmute(
      id = i,
      hour = (t - a) / 3600,
      rain = rain,
      estimated_hourly = estimated_hourly
    )
  
}


# ============================================================
# COMBINE THE FINAL EVENT CALCULATIONS
# ============================================================

final_events <- bind_rows(final_rows) %>%
  arrange(desc(total_rain_in))

# Select the five largest recorded and reconstructed
# precipitation events, not merely the five largest
# events that passed every quality-control test.

final_top5 <- head(final_events, 5)

# Save every event, including uncertain events.

write_csv(
  final_events,
  file.path(
    output_folder,
    "Final_All_Event_Calculations.csv"
  )
)

write_csv(
  final_top5,
  file.path(
    output_folder,
    "Final_Top_5_Event_Calculations.csv"
  )
)


# ============================================================
# CREATE THE RUNOFF RATIO AND LAG TIME VECTORS
# ============================================================

# Preserve one entry for every identified event.
# Unreliable results are represented by NA.

runoff_ratios <- ifelse(
  final_events$ratio_reliable,
  final_events$runoff_ratio,
  NA_real_
)

lag_times <- ifelse(
  final_events$lag_reliable,
  final_events$lag_minutes,
  NA_real_
)

names(runoff_ratios) <- final_events$id
names(lag_times) <- final_events$id

# Calculate the arithmetic means using reliable results.

mean_runoff_ratio <- mean(
  runoff_ratios,
  na.rm = TRUE
)

mean_lag_minutes <- mean(
  lag_times,
  na.rm = TRUE
)

mean_lag_hours <- mean_lag_minutes / 60

median_runoff_ratio <- median(
  runoff_ratios,
  na.rm = TRUE
)

# Count the events included in each calculation.

number_of_events <- nrow(final_events)

number_of_valid_ratios <- sum(
  !is.na(runoff_ratios)
)

number_of_valid_lags <- sum(
  !is.na(lag_times)
)

# Save the vectors.

saveRDS(
  list(
    runoff_ratios = runoff_ratios,
    lag_times = lag_times
  ),
  file.path(
    output_folder,
    "Final_Event_Vectors.rds"
  )
)


# ============================================================
# FINAL SUMMARY STATISTICS
# ============================================================

final_summary <- tibble(
  
  identified_events = number_of_events,
  
  reliable_runoff_ratios =
    number_of_valid_ratios,
  
  reliable_lag_times =
    number_of_valid_lags,
  
  mean_runoff_ratio =
    mean_runoff_ratio,
  
  mean_runoff_percent =
    mean_runoff_ratio * 100,
  
  median_runoff_ratio =
    median_runoff_ratio,
  
  mean_signed_lag_minutes =
    mean_lag_minutes,
  
  mean_signed_lag_hours =
    mean_lag_hours,
  
  negative_lags =
    sum(lag_times < 0, na.rm = TRUE),
  
  zero_lags =
    sum(lag_times == 0, na.rm = TRUE),
  
  positive_lags =
    sum(lag_times > 0, na.rm = TRUE),
  
  runoff_ratios_above_one =
    sum(runoff_ratios > 1, na.rm = TRUE)
  
)

write_csv(
  final_summary,
  file.path(
    output_folder,
    "Final_Summary_Statistics.csv"
  )
)


# ============================================================
# PREPARE THE UPDATED GRAPH DATA
# ============================================================

# These objects will be used to regenerate all three
# figures after checking the final calculation results.

F_final <- bind_rows(final_curves)

P_final <- bind_rows(final_bars)


# ============================================================
# DISPLAY FINAL RESULTS IN THE CONSOLE
# ============================================================

cat("\n========================================\n")
cat("REVISED TOP FIVE PRECIPITATION EVENTS\n")
cat("========================================\n")

print(as.data.frame(
  final_top5 %>%
    select(
      id,
      start_UTC,
      rain_end_UTC,
      total_rain_in,
      peak_Q_cfs,
      peak_rain_in_hr,
      lag_minutes,
      runoff_ratio,
      ratio_reliable,
      lag_reliable
    )
))

cat("\nTOP FIVE EVENT QUALITY NOTES\n")

print(as.data.frame(
  final_top5 %>%
    select(id, status)
))

cat("\n========================================\n")
cat("REVISED HISTORICAL SUMMARY\n")
cat("========================================\n")

print(as.data.frame(final_summary))

cat("\nSTEP 26 COMPLETED\n")


# ============================================================
# STEP 27: CREATE THE THREE REVISED ASSIGNMENT FIGURES
# ============================================================
#
# Figure 1: Top five precipitation events
# Figure 2: All identified precipitation events
# Figure 3: Histogram of runoff ratios
#
# These figures use the revised calculations from Step 26.
# ============================================================

library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)


# ============================================================
# 27A: PREPARE COLORS AND EVENT LABELS
# ============================================================

# Assign a distinct color to each of the five largest storms.

top_ids <- as.character(final_top5$id)

event_colors <- setNames(
  c(
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#CC79A7",
    "#A6761D"
  ),
  top_ids
)

# Convert lag times into hours for easier interpretation.
# An asterisk identifies uncertain peak rainfall timing.

lag_labels <- ifelse(
  is.finite(final_top5$lag_hours),
  sprintf(
    "%+.2f h%s",
    final_top5$lag_hours,
    ifelse(final_top5$lag_reliable, "", "*")
  ),
  "Unavailable"
)

ratio_labels <- ifelse(
  is.finite(final_top5$runoff_ratio),
  sprintf(
    "%.3f%s",
    final_top5$runoff_ratio,
    ifelse(final_top5$ratio_reliable, "", "*")
  ),
  "Unavailable"
)

# Construct a detailed legend containing the information
# specifically requested by the professor.

event_labels <- sprintf(
  "%s to %s | Rain: %.2f in | Peak Q: %s cfs | Lag: %s | C: %s",
  
  format(final_top5$start_UTC,
         "%b %d, %Y", tz = "UTC"),
  
  format(final_top5$rain_end_UTC,
         "%b %d", tz = "UTC"),
  
  final_top5$total_rain_in,
  
  scales::comma(final_top5$peak_Q_cfs),
  
  lag_labels,
  
  ratio_labels
)


# ============================================================
# 27B: ORGANIZE THE REVISED GRAPH DATA
# ============================================================

# Assign the top-five event colors to the discharge
# and precipitation plotting tables.

F_plot <- F_final %>%
  mutate(
    key = factor(
      as.character(id),
      levels = top_ids
    )
  )

P_plot <- P_final %>%
  mutate(
    key = factor(
      as.character(id),
      levels = top_ids
    )
  )

# Separate the top five from the remaining events.

F5 <- F_plot %>%
  filter(!is.na(key))

P5 <- P_plot %>%
  filter(!is.na(key))

F_other <- F_plot %>%
  filter(is.na(key))

P_other <- P_plot %>%
  filter(is.na(key))

# Calculate the locations of observed peak discharge
# and measured peak rainfall for graph annotations.

peak_points <- final_top5 %>%
  mutate(
    key = factor(
      as.character(id),
      levels = top_ids
    ),
    
    peak_Q_hour = as.numeric(
      difftime(
        peak_Q_time_UTC,
        start_UTC,
        units = "hours"
      )
    ),
    
    peak_rain_hour = as.numeric(
      difftime(
        peak_rain_time_UTC,
        start_UTC,
        units = "hours"
      )
    )
  )

# Use a common time axis for both hydrographs.
# Round upward to the next complete 24-hour interval.

xmax <- ceiling(
  max(F_plot$hour, na.rm = TRUE) / 24
) * 24

# Use the same discharge scale on both graphs.

qmax <- ceiling(
  max(F_plot$Q, na.rm = TRUE) / 5000
) * 5000

# Use the same precipitation scale on both graphs.

pmax_axis <- ceiling(
  max(P_plot$rain, na.rm = TRUE) * 4
) / 4


# ============================================================
# 27C: CREATE A CONSISTENT PROFESSIONAL GRAPH STYLE
# ============================================================

final_theme <- theme_minimal(base_size = 15) +
  
  theme(
    panel.grid.minor = element_blank(),
    
    panel.grid.major = element_line(
      color = "grey88",
      linewidth = 0.35
    ),
    
    axis.title = element_text(
      face = "bold",
      color = "#173D5C"
    ),
    
    axis.text = element_text(
      color = "#333333"
    ),
    
    legend.position = "top",
    
    legend.text = element_text(
      size = 11
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 23,
      color = "#173D5C"
    ),
    
    plot.subtitle = element_text(
      size = 13,
      color = "#444444"
    ),
    
    plot.caption = element_text(
      size = 10,
      hjust = 0
    ),
    
    plot.margin = margin(12, 15, 12, 15)
  )

# Create summary text using the actual revised results.

summary_label <- sprintf(
  paste0(
    "%d identified events | ",
    "Mean C = %.4f (n = %d) | ",
    "Mean signed lag = %.2f h (n = %d)"
  ),
  
  number_of_events,
  mean_runoff_ratio,
  number_of_valid_ratios,
  mean_lag_hours,
  number_of_valid_lags
)


# ============================================================
# 27D: CREATE THE OVERLAPPING HYDROGRAPH FUNCTION
# ============================================================

make_final_hydrograph <- function(show_all = FALSE) {
  
  flow_plot <- ggplot()
  rain_plot <- ggplot()
  
  # For the all-events graph, draw the smaller storms
  # first using thin gray lines.
  
  if (show_all) {
    
    flow_plot <- flow_plot +
      
      geom_line(
        data = F_other,
        
        aes(
          x = hour,
          y = Q,
          group = interaction(id, segment)
        ),
        
        color = "grey55",
        linewidth = 0.18,
        alpha = 0.45
      )
    
    rain_plot <- rain_plot +
      
      geom_segment(
        data = P_other,
        
        aes(
          x = hour,
          xend = hour,
          y = 0,
          yend = -rain
        ),
        
        color = "grey55",
        linewidth = 0.15,
        alpha = 0.35
      )
  }
  
  # Draw the five largest events using thicker lines.
  # Each curve retains its original relative timing.
  
  flow_plot <- flow_plot +
    
    geom_line(
      data = F5,
      
      aes(
        x = hour,
        y = Q,
        color = key,
        group = interaction(id, segment)
      ),
      
      linewidth = 1.15
    ) +
    
    # Mark each observed peak discharge.
    
    geom_point(
      data = peak_points,
      
      aes(
        x = peak_Q_hour,
        y = peak_Q_cfs,
        color = key
      ),
      
      size = 3,
      show.legend = FALSE
    ) +
    
    scale_color_manual(
      values = event_colors,
      breaks = top_ids,
      labels = event_labels,
      name = NULL
    ) +
    
    guides(
      color = guide_legend(
        ncol = 1,
        override.aes = list(linewidth = 2)
      )
    ) +
    
    scale_x_continuous(
      limits = c(0, xmax),
      breaks = seq(0, xmax, 24),
      expand = expansion(mult = c(0, 0.01))
    ) +
    
    scale_y_continuous(
      limits = c(0, qmax),
      labels = comma,
      expand = expansion(mult = c(0, 0.03))
    ) +
    
    labs(
      x = NULL,
      y = "Discharge (cfs)"
    ) +
    
    final_theme +
    
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  
  # Plot measured precipitation as downward-facing
  # vertical lines. Do not stack rainfall amounts
  # from different storms together.
  
  rain_plot <- rain_plot +
    
    geom_segment(
      data = P5 %>%
        filter(!estimated_hourly),
      
      aes(
        x = hour,
        xend = hour,
        y = 0,
        yend = -rain,
        color = key
      ),
      
      linewidth = if (show_all) 0.65 else 1.1,
      alpha = 0.85
    ) +
    
    # Show reconstructed hourly precipitation using
    # dashed lines to distinguish it from observations.
    
    geom_segment(
      data = P5 %>%
        filter(estimated_hourly),
      
      aes(
        x = hour,
        xend = hour,
        y = 0,
        yend = -rain,
        color = key
      ),
      
      linewidth = 0.8,
      linetype = "dashed",
      alpha = 0.8
    ) +
    
    # Mark the maximum measured hourly rainfall.
    
    geom_point(
      data = peak_points,
      
      aes(
        x = peak_rain_hour,
        y = -peak_rain_in_hr,
        color = key
      ),
      
      size = 2.5,
      shape = 17,
      show.legend = FALSE
    ) +
    
    geom_hline(
      yintercept = 0,
      color = "grey40",
      linewidth = 0.4
    ) +
    
    scale_color_manual(
      values = event_colors,
      guide = "none"
    ) +
    
    scale_x_continuous(
      limits = c(0, xmax),
      breaks = seq(0, xmax, 24),
      expand = expansion(mult = c(0, 0.01))
    ) +
    
    scale_y_continuous(
      limits = c(-pmax_axis, 0),
      
      labels = function(x) {
        sprintf("%.2f", abs(x))
      },
      
      expand = expansion(mult = c(0.03, 0))
    ) +
    
    labs(
      x = "Elapsed time since precipitation onset (hours)",
      y = "Hourly precipitation (in)"
    ) +
    
    final_theme
  
  # Combine discharge and precipitation panels.
  
  combined <- (flow_plot / rain_plot) +
    
    plot_layout(
      heights = c(3.2, 1.4)
    ) +
    
    plot_annotation(
      
      title = if (show_all) {
        "South Fork Gualala River | Historical Storm Responses"
      } else {
        "South Fork Gualala River | Five Largest Identified Storms"
      },
      
      subtitle = if (show_all) {
        summary_label
      } else {
        paste(
          "Ranked by total precipitation, 2007-2026",
          "| Circles: peak Q | Triangles: measured peak rainfall"
        )
      },
      
      caption = paste0(
        "USGS 11467510 | CDEC Venado (VEN) | ",
        "StreamStats drainage area: 162 sq mi\n",
        
        "24-hour dry separation and recession window; ",
        "C = estimated direct runoff / precipitation volume.\n",
        
        "* Uncertain result; dashed rainfall = reconstructed hourly amounts. ",
        "Negative lag means peak Q preceded peak rainfall.\n",
        
        "Venado is a rainfall proxy; missing observations ",
        "and delayed runoff introduce uncertainty."
      ),
      
      theme = final_theme
    )
  
  return(combined)
}


# ============================================================
# 27E: FIGURE 1 - TOP FIVE PRECIPITATION EVENTS
# ============================================================

final_top_graph <- make_final_hydrograph(
  show_all = FALSE
)

print(final_top_graph)


# ============================================================
# 27F: FIGURE 2 - ALL IDENTIFIED PRECIPITATION EVENTS
# ============================================================

# All available event curves are displayed.
# The five largest storms are emphasized in color.

final_all_graph <- make_final_hydrograph(
  show_all = TRUE
)

print(final_all_graph)


# ============================================================
# 27G: FIGURE 3 - RUNOFF RATIO HISTOGRAM
# ============================================================

# Include only runoff ratios that passed the revised
# quality-control criteria.

hist_data <- final_events %>%
  filter(
    ratio_reliable,
    is.finite(runoff_ratio)
  )

# Calculate the percentage of accepted events with
# runoff ratios below 0.10.

below_ten_percent <- mean(
  hist_data$runoff_ratio < 0.10
) * 100

# Set a consistent histogram bin width.

bin_width <- 0.025

hist_xmax <- max(
  1,
  ceiling(max(hist_data$runoff_ratio) /
            bin_width) * bin_width
)

# Create a text annotation containing the statistics
# required by the professor.

hist_annotation <- sprintf(
  paste0(
    "Identified events: %d\n",
    "Accepted runoff ratios: %d\n",
    "Mean runoff ratio: %.4f\n",
    "Median runoff ratio: %.4f\n",
    "Mean signed lag: %.2f hours (n = %d)\n",
    "Events with C < 0.10: %.1f%%"
  ),
  
  number_of_events,
  number_of_valid_ratios,
  mean_runoff_ratio,
  median_runoff_ratio,
  mean_lag_hours,
  number_of_valid_lags,
  below_ten_percent
)

# Create the histogram.

final_hist_graph <- ggplot(
  hist_data,
  aes(x = runoff_ratio)
) +
  
  geom_histogram(
    binwidth = bin_width,
    boundary = 0,
    fill = "#0072B2",
    color = "white",
    linewidth = 0.4
  ) +
  
  # Orange dashed line represents the arithmetic mean.
  
  geom_vline(
    xintercept = mean_runoff_ratio,
    color = "#D55E00",
    linewidth = 1.3,
    linetype = "dashed"
  ) +
  
  # Green dotted line represents the median.
  
  geom_vline(
    xintercept = median_runoff_ratio,
    color = "#009E73",
    linewidth = 1.3,
    linetype = "dotted"
  ) +
  
  annotate(
    "label",
    x = hist_xmax * 0.97,
    y = Inf,
    label = hist_annotation,
    hjust = 1,
    vjust = 1.2,
    size = 4.5,
    fill = "white",
    color = "#173D5C"
  ) +
  
  scale_x_continuous(
    breaks = seq(0, hist_xmax, 0.1),
    labels = function(x) {
      sprintf("%.1f", x)
    }
  ) +
  
  coord_cartesian(
    xlim = c(0, hist_xmax)
  ) +
  
  scale_y_continuous(
    labels = comma,
    expand = expansion(mult = c(0, 0.08))
  ) +
  
  labs(
    title = paste(
      "South Fork Gualala River",
      "| Distribution of Runoff Ratios"
    ),
    
    subtitle = paste(
      "Historical precipitation events, 2007-2026",
      "| Bin width = 0.025"
    ),
    
    x = "Runoff ratio (C)",
    
    y = "Number of precipitation events",
    
    caption = paste0(
      "Orange dashed line: mean | Green dotted line: median\n",
      
      "Runoff ratio = estimated direct runoff volume / ",
      "precipitation volume.\n",
      
      "Only accepted ratios are included. ",
      "Precipitation at Venado is a watershed rainfall proxy."
    )
  ) +
  
  final_theme

print(final_hist_graph)


# ============================================================
# 27H: EXPORT THE THREE REVISED FIGURES
# ============================================================

# Save the revised figures separately from the original
# graphs so that the earlier work is preserved.

ggsave(
  filename = file.path(
    output_folder,
    "FINAL_Top_5_Hydrograph.jpg"
  ),
  plot = final_top_graph,
  width = 17,
  height = 11,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(
    output_folder,
    "FINAL_All_Events_Hydrograph.jpg"
  ),
  plot = final_all_graph,
  width = 17,
  height = 11,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(
    output_folder,
    "FINAL_Runoff_Ratio_Histogram.jpg"
  ),
  plot = final_hist_graph,
  width = 17,
  height = 11,
  units = "in",
  dpi = 300,
  bg = "white"
)


# ============================================================
# 27I: CONFIRM SUCCESSFUL EXPORT
# ============================================================

cat("\n========================================\n")
cat("THREE REVISED FIGURES EXPORTED\n")
cat("========================================\n")

cat("Total identified events:",
    number_of_events, "\n")

cat("Accepted runoff ratios:",
    number_of_valid_ratios, "\n")

cat("Accepted lag times:",
    number_of_valid_lags, "\n")

cat("Mean runoff ratio:",
    round(mean_runoff_ratio, 4), "\n")

cat("Mean signed lag in hours:",
    round(mean_lag_hours, 2), "\n")

cat("Percentage of accepted events with C < 0.10:",
    round(below_ten_percent, 2), "%\n")

cat("\nFigures saved in:\n")
cat(output_folder, "\n")

cat("\nSTEP 27 COMPLETED\n")

# Display the top-five hydrograph in RStudio.

print(final_top_graph)

# ============================================================
# END OF REVISED GRAPHING CODE
# ============================================================

# ============================================================
# STEP 28: CORRECT MISSING HISTOGRAM STATISTIC
# ============================================================

# Select runoff ratios that passed quality control.

hist_data <- final_events %>%
  filter(
    ratio_reliable,
    is.finite(runoff_ratio)
  )

# Calculate the percentage of accepted events
# with a runoff ratio below 0.10 (10%).

below_ten_percent <- mean(
  hist_data$runoff_ratio < 0.10
) * 100

cat(
  "Percentage of accepted events with C < 0.10:",
  round(below_ten_percent, 2), "%\n"
)

# Verify that all three revised graphs were actually saved.

graph_files <- file.path(
  output_folder,
  c(
    "FINAL_Top_5_Hydrograph.jpg",
    "FINAL_All_Events_Hydrograph.jpg",
    "FINAL_Runoff_Ratio_Histogram.jpg"
  )
)

print(data.frame(
  filename = basename(graph_files),
  successfully_saved = file.exists(graph_files)
))

cat("\nSTEP 28 COMPLETED\n")

# Verify that all three revised graphs exist.

print(data.frame(
  filename = basename(graph_files),
  successfully_saved = file.exists(graph_files)
))

# STEP 29: Check whether the revised graphs exist in R

cat("Top five hydrograph:",
    exists("final_top_graph"), "\n")

cat("All events hydrograph:",
    exists("final_all_graph"), "\n")

cat("Runoff ratio histogram:",
    exists("final_hist_graph"), "\n")

cat("Hydrograph function:",
    exists("make_final_hydrograph"), "\n")

cat("Output folder exists:",
    dir.exists(output_folder), "\n")

cat("Output folder location:",
    output_folder, "\n")


# Check that the revised calculations are available

exists("final_events")
exists("final_top5")
exists("F_final")
exists("P_final")

# Check whether the revised graphs were created

exists("final_top_graph")
exists("final_all_graph")
exists("final_hist_graph")




























# ============================================================
# STEP 30: FINAL GRAPH CREATION AND EXPORT
# SOUTH FORK GUALALA RIVER WATERSHED
# ============================================================

library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)

# Confirm that the revised calculations are available.

stopifnot(
  exists("final_events"),
  exists("final_top5"),
  exists("F_final"),
  exists("P_final")
)

# ============================================================
# 30A: PREPARE THE GRAPH DATA
# ============================================================

# Identify the five largest precipitation events.

top_ids <- as.character(final_top5$id)

# Assign each of the five storms a distinct color.

storm_colors <- setNames(
  c(
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#CC79A7",
    "#A6761D"
  ),
  top_ids
)

# Create legend labels with dates, rainfall, peak discharge,
# observed lag time, and runoff ratio.

storm_labels <- sprintf(
  "%s - %s | Rain: %.2f in | Peak Q: %s cfs | Lag: %.2f h%s | C: %.3f",
  format(final_top5$start_UTC, "%b %d, %Y", tz = "UTC"),
  format(final_top5$rain_end_UTC, "%b %d", tz = "UTC"),
  final_top5$total_rain_in,
  scales::comma(final_top5$peak_Q_cfs),
  final_top5$lag_hours,
  ifelse(final_top5$lag_reliable, "", "*"),
  final_top5$runoff_ratio
)

# Assign colors to the discharge and precipitation data.

flow_data <- F_final %>%
  mutate(
    storm = factor(
      as.character(id),
      levels = top_ids
    )
  )

rain_data <- P_final %>%
  mutate(
    storm = factor(
      as.character(id),
      levels = top_ids
    )
  )

# Separate the five largest storms from the other events.

flow_top <- flow_data %>% filter(!is.na(storm))
rain_top <- rain_data %>% filter(!is.na(storm))

flow_other <- flow_data %>% filter(is.na(storm))
rain_other <- rain_data %>% filter(is.na(storm))

# Identify peak discharge and measured rainfall locations.

peak_data <- final_top5 %>%
  mutate(
    storm = factor(as.character(id), levels = top_ids),
    
    Q_hour = as.numeric(
      difftime(peak_Q_time_UTC, start_UTC, units = "hours")
    ),
    
    rain_hour = as.numeric(
      difftime(peak_rain_time_UTC, start_UTC, units = "hours")
    )
  )

# Establish common axis limits for both hydrographs.

x_max <- ceiling(
  max(flow_data$hour, rain_data$hour, na.rm = TRUE) / 24
) * 24

q_max <- ceiling(
  max(flow_data$Q, na.rm = TRUE) / 5000
) * 5000

rain_max <- ceiling(
  max(rain_data$rain, na.rm = TRUE) * 4
) / 4


# ============================================================
# 30B: GRAPH APPEARANCE
# ============================================================

plot_style <- theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    
    panel.grid.major = element_line(
      color = "grey88",
      linewidth = 0.3
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 22,
      color = "#173D5C"
    ),
    
    plot.subtitle = element_text(
      size = 12,
      color = "#444444"
    ),
    
    axis.title = element_text(face = "bold"),
    
    legend.position = "top",
    
    legend.text = element_text(size = 11),
    
    plot.caption = element_text(
      size = 10,
      hjust = 0
    )
  )

# Calculate summary statistics for graph annotations.

hist_data <- final_events %>%
  filter(ratio_reliable, is.finite(runoff_ratio))

below_ten_percent <- mean(
  hist_data$runoff_ratio < 0.10
) * 100

summary_text <- sprintf(
  "%d identified events | Mean C: %.4f (n = %d) | Mean signed lag: %.2f h (n = %d)",
  number_of_events,
  mean_runoff_ratio,
  number_of_valid_ratios,
  mean_lag_hours,
  number_of_valid_lags
)


# ============================================================
# 30C: FUNCTION TO CREATE BOTH HYDROGRAPHS
# ============================================================

make_final_hydrograph <- function(show_all = FALSE) {
  
  discharge_plot <- ggplot()
  precipitation_plot <- ggplot()
  
  # Add the remaining historical events as thin gray lines.
  
  if (show_all) {
    
    discharge_plot <- discharge_plot +
      geom_line(
        data = flow_other,
        aes(
          x = hour,
          y = Q,
          group = interaction(id, segment)
        ),
        color = "grey55",
        linewidth = 0.18,
        alpha = 0.45
      )
    
    precipitation_plot <- precipitation_plot +
      geom_segment(
        data = rain_other,
        aes(
          x = hour,
          xend = hour,
          y = 0,
          yend = -rain
        ),
        color = "grey55",
        linewidth = 0.15,
        alpha = 0.4
      )
  }
  
  # Add the five largest storms as bold colored curves.
  
  discharge_plot <- discharge_plot +
    
    geom_line(
      data = flow_top,
      aes(
        x = hour,
        y = Q,
        color = storm,
        group = interaction(id, segment)
      ),
      linewidth = 1.2
    ) +
    
    # Circles indicate observed peak discharge.
    
    geom_point(
      data = peak_data,
      aes(
        x = Q_hour,
        y = peak_Q_cfs,
        color = storm
      ),
      size = 3,
      show.legend = FALSE
    ) +
    
    scale_color_manual(
      values = storm_colors,
      breaks = top_ids,
      labels = storm_labels,
      name = NULL
    ) +
    
    guides(color = guide_legend(ncol = 1)) +
    
    scale_x_continuous(
      limits = c(0, x_max),
      breaks = seq(0, x_max, 24),
      expand = expansion(mult = c(0, 0.01))
    ) +
    
    scale_y_continuous(
      limits = c(0, q_max),
      labels = scales::comma
    ) +
    
    labs(
      x = NULL,
      y = "Discharge (cfs)"
    ) +
    
    plot_style +
    
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  
  # Add the corresponding hourly precipitation.
  # Downward lines display rainfall without adding
  # precipitation amounts from different storms together.
  
  precipitation_plot <- precipitation_plot +
    
    geom_segment(
      data = rain_top %>% filter(!estimated_hourly),
      aes(
        x = hour,
        xend = hour,
        y = 0,
        yend = -rain,
        color = storm
      ),
      linewidth = 0.9,
      alpha = 0.85
    ) +
    
    # Dashed lines identify reconstructed hourly rainfall.
    
    geom_segment(
      data = rain_top %>% filter(estimated_hourly),
      aes(
        x = hour,
        xend = hour,
        y = 0,
        yend = -rain,
        color = storm
      ),
      linewidth = 0.8,
      linetype = "dashed"
    ) +
    
    # Triangles indicate maximum measured hourly rainfall.
    
    geom_point(
      data = peak_data,
      aes(
        x = rain_hour,
        y = -peak_rain_in_hr,
        color = storm
      ),
      shape = 17,
      size = 2.5,
      show.legend = FALSE
    ) +
    
    geom_hline(
      yintercept = 0,
      color = "grey40",
      linewidth = 0.4
    ) +
    
    scale_color_manual(
      values = storm_colors,
      guide = "none"
    ) +
    
    scale_x_continuous(
      limits = c(0, x_max),
      breaks = seq(0, x_max, 24),
      expand = expansion(mult = c(0, 0.01))
    ) +
    
    scale_y_continuous(
      limits = c(-rain_max, 0),
      labels = function(x) abs(x)
    ) +
    
    labs(
      x = "Elapsed hours since precipitation onset",
      y = "Hourly precipitation (in)"
    ) +
    
    plot_style
  
  # Combine discharge and precipitation into one figure.
  
  (discharge_plot / precipitation_plot) +
    
    plot_layout(heights = c(3.2, 1.4)) +
    
    plot_annotation(
      
      title = if (show_all) {
        "South Fork Gualala River | All Identified Storm Events"
      } else {
        "South Fork Gualala River | Top Five Precipitation Events"
      },
      
      subtitle = if (show_all) {
        summary_text
      } else {
        "2007-2026 | Circles: peak discharge | Triangles: measured peak rainfall"
      },
      
      caption = paste0(
        "USGS 11467510 | CDEC Venado | Drainage area: 162 sq mi\n",
        "24-hour dry separation and recession window. ",
        "C = estimated direct runoff / precipitation volume.\n",
        "* Uncertain observed lag. Negative lag indicates peak Q preceded peak rainfall.\n",
        "Dashed colored rainfall lines represent reconstructed hourly amounts. ",
        "Venado is a watershed rainfall proxy."
      ),
      
      theme = plot_style
    )
}


# ============================================================
# 30D: CREATE, DISPLAY AND SAVE THE TOP-FIVE HYDROGRAPH
# ============================================================

final_top_graph <- make_final_hydrograph(FALSE)

ggsave(
  filename = file.path(
    output_folder,
    "FINAL_Top_5_Hydrograph.jpg"
  ),
  plot = final_top_graph,
  width = 17,
  height = 11,
  units = "in",
  dpi = 300,
  bg = "white"
)

print(final_top_graph)

cat("\nTOP FIVE HYDROGRAPH SAVED\n")


# ============================================================
# 30E: CREATE, DISPLAY AND SAVE THE ALL-EVENTS HYDROGRAPH
# ============================================================

final_all_graph <- make_final_hydrograph(TRUE)

ggsave(
  filename = file.path(
    output_folder,
    "FINAL_All_Events_Hydrograph.jpg"
  ),
  plot = final_all_graph,
  width = 17,
  height = 11,
  units = "in",
  dpi = 300,
  bg = "white"
)

print(final_all_graph)

cat("\nALL EVENTS HYDROGRAPH SAVED\n")


# ============================================================
# 30F: CREATE THE RUNOFF RATIO HISTOGRAM
# ============================================================

# Use accepted runoff ratios only.
# Include mean and median reference lines.

hist_text <- sprintf(
  paste0(
    "Identified events: %d\n",
    "Accepted runoff ratios: %d\n",
    "Mean runoff ratio: %.4f\n",
    "Median runoff ratio: %.4f\n",
    "Mean signed lag: %.2f hours (n = %d)\n",
    "Events with C below 0.10: %.1f%%"
  ),
  number_of_events,
  number_of_valid_ratios,
  mean_runoff_ratio,
  median_runoff_ratio,
  mean_lag_hours,
  number_of_valid_lags,
  below_ten_percent
)

hist_max <- max(
  1,
  ceiling(max(hist_data$runoff_ratio) / 0.025) * 0.025
)

final_hist_graph <- ggplot(
  hist_data,
  aes(x = runoff_ratio)
) +
  
  geom_histogram(
    binwidth = 0.025,
    boundary = 0,
    fill = "#0072B2",
    color = "white"
  ) +
  
  geom_vline(
    xintercept = mean_runoff_ratio,
    color = "#D55E00",
    linewidth = 1.2,
    linetype = "dashed"
  ) +
  
  geom_vline(
    xintercept = median_runoff_ratio,
    color = "#009E73",
    linewidth = 1.2,
    linetype = "dotted"
  ) +
  
  annotate(
    "label",
    x = hist_max * 0.97,
    y = Inf,
    label = hist_text,
    hjust = 1,
    vjust = 1.2,
    size = 4.5,
    fill = "white"
  ) +
  
  scale_x_continuous(
    breaks = seq(0, hist_max, 0.1)
  ) +
  
  coord_cartesian(
    xlim = c(0, hist_max)
  ) +
  
  labs(
    title = "South Fork Gualala River | Runoff Ratio Distribution",
    
    subtitle = "Historical precipitation events, 2007-2026",
    
    x = "Runoff ratio (C)",
    
    y = "Number of precipitation events",
    
    caption = paste0(
      "Orange dashed line: mean | Green dotted line: median\n",
      "Bin width: 0.025. Only accepted runoff ratios are included.\n",
      "C = estimated direct runoff volume / precipitation volume."
    )
  ) +
  
  plot_style

# Save and display the histogram.

ggsave(
  filename = file.path(
    output_folder,
    "FINAL_Runoff_Ratio_Histogram.jpg"
  ),
  plot = final_hist_graph,
  width = 17,
  height = 11,
  units = "in",
  dpi = 300,
  bg = "white"
)

print(final_hist_graph)

cat("\nRUNOFF RATIO HISTOGRAM SAVED\n")


# ============================================================
# 30G: VERIFY THAT ALL THREE FILES WERE SAVED
# ============================================================

graph_files <- file.path(
  output_folder,
  c(
    "FINAL_Top_5_Hydrograph.jpg",
    "FINAL_All_Events_Hydrograph.jpg",
    "FINAL_Runoff_Ratio_Histogram.jpg"
  )
)

print(data.frame(
  filename = basename(graph_files),
  successfully_saved = file.exists(graph_files)
))

stopifnot(all(file.exists(graph_files)))

cat("\nALL THREE FINAL GRAPHS SUCCESSFULLY SAVED\n")

cat("\nOutput folder:\n", output_folder, "\n")

# Display the revised top-five hydrograph on the right
# side of RStudio when the script finishes.

print(final_top_graph)

# ============================================================
# END OF STEP 30
# ============================================================

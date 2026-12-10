# GEOG 576 - Final Project
# South Fork Gualala River Storm Pulse Model
# Part 2: Hydrology data preparation

library(tidyverse)
library(lubridate)

# ==================================================
# Part 1: Locate existing hydrology data
# ==================================================

# List all files from the previous assignment
hydrology_files <- list.files(
  "Gualala_Hydrograph",
  recursive = TRUE,
  full.names = TRUE
)

print(hydrology_files)

# ==================================================
# Part 2: Import precipitation and discharge
# ==================================================

# Import Venado hourly precipitation
precip_raw <- read_csv(
  "Gualala_Hydrograph/Venado_Hourly_Precipitation_2007-2026.csv"
)

# Import original discharge observations
discharge_raw <- read_csv(
  "Gualala_Hydrograph/DailyData15MinuteIntervalsEXCEL copy.csv.gz"
)

# Inspect precipitation data
dim(precip_raw)
names(precip_raw)
head(precip_raw, 10)

# Inspect discharge data
dim(discharge_raw)
names(discharge_raw)
head(discharge_raw, 10)

# ==================================================
# Part 3: Locate previous storm analysis results
# ==================================================

storm_files <- list.files(
  "Gualala_Hydrograph/Storm_Analysis_Results",
  recursive = TRUE,
  full.names = TRUE
)

print(storm_files)


# ==================================================
# Part 4: Review previous storm event calculations
# ==================================================

# Import final storm event calculations
storm_results <- read_csv(
  "Gualala_Hydrograph/Storm_Analysis_Results/Final_All_Event_Calculations.csv"
)

# Import final top five events
top5_events <- read_csv(
  "Gualala_Hydrograph/Storm_Analysis_Results/Final_Top_5_Event_Calculations.csv"
)

# Load previously processed event data
event_vectors <- readRDS(
  "Gualala_Hydrograph/Storm_Analysis_Results/Final_Event_Vectors.rds"
)

# Display the top five storm characteristics
top5_events %>%
  select(
    id,
    start_UTC,
    rain_end_UTC,
    total_rain_in,
    peak_Q_cfs,
    runoff_ratio,
    lag_hours,
    reconstructed_rain_hours,
    unknown_rain_hours,
    ratio_reliable,
    lag_reliable,
    status
  ) %>%
  print(width = Inf)

# Inspect the structure of saved event data
class(event_vectors)
length(event_vectors)
head(names(event_vectors), 10)

str(event_vectors, max.level = 2, list.len = 2)

# Confirm raw data were imported
names(precip_raw)
names(discharge_raw)


# ==================================================
# Part 5: Extract January 2023 storm
# ==================================================

# Select the largest complete rainfall event
selected_storm <- storm_results %>%
  filter(id == 463)

storm_start <- selected_storm$start_UTC[1]
rain_end <- selected_storm$rain_end_UTC[1]
storm_end <- selected_storm$response_end_UTC[1]

runoff_ratio <- selected_storm$runoff_ratio[1]

# Display selected storm information
print(selected_storm, width = Inf)

# ==================================================
# Prepare hourly precipitation
# ==================================================

precip_hourly <- precip_raw %>%
  filter(
    STATION_ID == "VEN",
    DURATION == "H",
    SENSOR_NUMBER == 16
  ) %>%
  transmute(
    datetime = as.POSIXct(
      `DATE TIME`,
      format = "%Y%m%d %H%M",
      tz = "Etc/GMT+8"
    ),
    counter = suppressWarnings(as.numeric(VALUE)),
    flag = trimws(coalesce(DATA_FLAG, ""))
  ) %>%
  filter(!is.na(datetime)) %>%
  mutate(
    datetime = with_tz(datetime, "UTC"),
    counter = if_else(
      flag == "" & counter >= 0,
      counter,
      NA_real_
    )
  ) %>%
  arrange(datetime) %>%
  mutate(
    interval_hours = as.numeric(
      difftime(datetime, lag(datetime), units = "hours")
    ),
    rain_in = round(counter - lag(counter), 5),
    rain_in = if_else(
      interval_hours == 1 & rain_in >= 0,
      rain_in,
      NA_real_
    )
  )

# Extract rainfall during selected storm
storm_rain <- precip_hourly %>%
  filter(
    datetime >= storm_start,
    datetime <= rain_end
  ) %>%
  select(datetime, rain_in)

# ==================================================
# Prepare observed discharge
# ==================================================

storm_discharge <- discharge_raw %>%
  filter(
    monitoring_location_id == "USGS-11467510",
    as.character(parameter_code) %in% c("60", "00060")
  ) %>%
  transmute(
    datetime = as.POSIXct(time, tz = "UTC"),
    Q_cfs = as.numeric(value)
  ) %>%
  filter(
    datetime >= storm_start,
    datetime <= storm_end
  ) %>%
  arrange(datetime)

# ==================================================
# Quality control
# ==================================================

cat("\nSTORM QUALITY CONTROL\n")

cat("Rainfall observations:", nrow(storm_rain), "\n")

cat("Missing rainfall values:",
    sum(is.na(storm_rain$rain_in)), "\n")

cat("Total rainfall (inches):",
    sum(storm_rain$rain_in, na.rm = TRUE), "\n")

cat("Peak hourly rainfall (inches):",
    max(storm_rain$rain_in, na.rm = TRUE), "\n")

cat("Discharge observations:",
    nrow(storm_discharge), "\n")

cat("Missing discharge values:",
    sum(is.na(storm_discharge$Q_cfs)), "\n")

cat("Peak discharge (cfs):",
    max(storm_discharge$Q_cfs, na.rm = TRUE), "\n")

cat("Runoff ratio:", runoff_ratio, "\n")

cat("Duplicate rainfall timestamps:",
    sum(duplicated(storm_rain$datetime)), "\n")

cat("Duplicate discharge timestamps:",
    sum(duplicated(storm_discharge$datetime)), "\n")

cat("Largest rainfall interval (hours):",
    max(diff(as.numeric(storm_rain$datetime))) / 3600,
    "\n")

cat("Largest discharge interval (minutes):",
    max(diff(as.numeric(storm_discharge$datetime))) / 60,
    "\n")

# Inspect the extracted data
head(storm_rain)
head(storm_discharge)


# ==================================================
# Part 6: Investigate missing rainfall observations
# ==================================================

# Identify the two missing rainfall timestamps
missing_rain <- storm_rain %>%
  filter(is.na(rain_in))

print(missing_rain)

# Examine cumulative rainfall readings surrounding
# each missing observation

for (i in seq_len(nrow(missing_rain))) {
  
  missing_time <- missing_rain$datetime[i]
  
  cat("\nMissing rainfall timestamp:\n")
  print(missing_time)
  
  nearby_readings <- precip_hourly %>%
    filter(
      datetime >= missing_time - hours(4),
      datetime <= missing_time + hours(4)
    ) %>%
    select(
      datetime,
      counter,
      flag,
      interval_hours,
      rain_in
    )
  
  print(nearby_readings, n = Inf, width = Inf)
}

# Inspect previous rainfall quality control results

rainfall_qa <- read_csv(
  "Gualala_Hydrograph/Storm_Analysis_Results/Rainfall_QA.csv",
  show_col_types = FALSE
)

rainfall_recovery <- read_csv(
  "Gualala_Hydrograph/Storm_Analysis_Results/Rainfall_Gap_Recovery.csv",
  show_col_types = FALSE
)

names(rainfall_qa)
head(rainfall_qa)

names(rainfall_recovery)
head(rainfall_recovery)


# ==================================================
# Part 7: Verify rainfall timestamps and counter gaps
# ==================================================

# Display cumulative rainfall readings at full precision

options(digits = 12)

precip_hourly %>%
  filter(
    datetime >= as.POSIXct(
      "2023-01-15 14:00:00", tz = "UTC"
    ),
    datetime <= as.POSIXct(
      "2023-01-15 17:00:00", tz = "UTC"
    )
  ) %>%
  print(n = Inf, width = Inf)

# ==================================================
# Compare against previous rainfall recovery records
# ==================================================

cat("\nPREVIOUS RAINFALL GAP RECOVERY\n")

rainfall_recovery %>%
  filter(
    start_UTC >= storm_start - days(1),
    end_UTC <= storm_end + days(1)
  ) %>%
  print(n = Inf, width = Inf)

# ==================================================
# Inspect original precipitation timestamps
# ==================================================

cat("\nORIGINAL PRECIPITATION RECORDS\n")

precip_raw %>%
  filter(
    grepl("20230115", `DATE TIME`)
  ) %>%
  select(
    `DATE TIME`,
    `OBS DATE`,
    VALUE,
    DATA_FLAG,
    UNITS
  ) %>%
  print(n = Inf, width = Inf)

# ==================================================
# Review timestamp processing in our previous R code
# ==================================================

previous_script <- readLines(
  "Gualala_Hydrograph/Gualala_Storm_Event_Analysis.R",
  warn = FALSE
)

# Find lines related to time zones and rainfall processing

relevant_lines <- grep(
  paste(
    "Etc/GMT",
    "America/Los_Angeles",
    "force_tz",
    "with_tz",
    "DATE TIME",
    "as.POSIXct",
    "ymd_hm",
    "max_hourly_rain",
    sep = "|"
  ),
  previous_script
)

# Display relevant lines and surrounding code

for (i in relevant_lines) {
  
  first_line <- max(1, i - 3)
  
  last_line <- min(
    length(previous_script),
    i + 3
  )
  
  cat("\nSCRIPT LINE:", i, "\n")
  
  cat(
    previous_script[first_line:last_line],
    sep = "\n"
  )
  
  cat("\n")
}

options(digits = 7)

cat("\nSTEP 11 AUDIT COMPLETED\n")


# ==================================================
# Part 8: Correct precipitation timestamp processing
# ==================================================

# Reimport precipitation as character data.
# This prevents R from automatically interpreting
# the original timestamps as UTC.

precip_raw <- read_csv(
  "Gualala_Hydrograph/Venado_Hourly_Precipitation_2007-2026.csv",
  col_types = cols(.default = col_character())
)

# Convert original CDEC timestamps from fixed
# Pacific Standard Time to UTC.
# This matches the previous storm analysis methodology.

precip_hourly <- precip_raw %>%
  filter(
    STATION_ID == "VEN",
    DURATION == "H",
    SENSOR_NUMBER == "16"
  ) %>%
  transmute(
    datetime = as.POSIXct(
      `DATE TIME`,
      format = "%Y%m%d %H%M",
      tz = "Etc/GMT+8"
    ),
    counter = suppressWarnings(as.numeric(VALUE)),
    flag = trimws(coalesce(DATA_FLAG, ""))
  ) %>%
  filter(!is.na(datetime)) %>%
  mutate(
    datetime = with_tz(datetime, "UTC"),
    counter = if_else(
      flag == "" & counter >= 0,
      counter,
      NA_real_
    )
  ) %>%
  arrange(datetime) %>%
  mutate(
    interval_hours = as.numeric(
      difftime(datetime, lag(datetime), units = "hours")
    ),
    rain_in = round(counter - lag(counter), 5),
    rain_in = if_else(
      interval_hours == 1 &
        rain_in >= 0 &
        rain_in <= 3,
      rain_in,
      NA_real_
    )
  )

# ==================================================
# Recover verified zero-rainfall intervals
# ==================================================

# Retrieve the previously documented rainfall gap
# recovery records for the selected storm.

storm_recovery <- rainfall_recovery %>%
  filter(
    start_UTC >= storm_start,
    end_UTC <= rain_end,
    recovered_rain_in == 0
  )

# Verify cumulative counter readings before
# filling missing hourly rainfall values.

for (i in seq_len(nrow(storm_recovery))) {
  
  gap_start <- storm_recovery$start_UTC[i]
  gap_end <- storm_recovery$end_UTC[i]
  
  before <- precip_hourly$counter[
    precip_hourly$datetime == gap_start
  ]
  
  after <- precip_hourly$counter[
    precip_hourly$datetime == gap_end
  ]
  
  if (
    length(before) == 1 &&
    length(after) == 1 &&
    is.finite(before) &&
    is.finite(after) &&
    abs(after - before) < 0.000001
  ) {
    
    affected <- which(
      precip_hourly$datetime > gap_start &
        precip_hourly$datetime <= gap_end &
        is.na(precip_hourly$rain_in)
    )
    
    precip_hourly$rain_in[affected] <- 0
    
    cat(
      "Verified zero-rainfall intervals recovered:",
      length(affected), "\n"
    )
  }
}

# ==================================================
# Extract corrected storm rainfall
# ==================================================

# Hourly rainfall represents the preceding hour.
# Exclude the storm start boundary to avoid
# including precipitation before the event.

storm_rain <- precip_hourly %>%
  filter(
    datetime > storm_start,
    datetime <= rain_end
  ) %>%
  select(datetime, rain_in)

# ==================================================
# Final rainfall quality control
# ==================================================

cat("\nCORRECTED STORM QUALITY CONTROL\n")

cat("Rainfall observations:",
    nrow(storm_rain), "\n")

cat("Missing rainfall values:",
    sum(is.na(storm_rain$rain_in)), "\n")

cat("Total rainfall (inches):",
    sum(storm_rain$rain_in, na.rm = TRUE), "\n")

cat("Previous rainfall total (inches):",
    selected_storm$total_rain_in, "\n")

cat("Rainfall difference (inches):",
    sum(storm_rain$rain_in, na.rm = TRUE) -
      selected_storm$total_rain_in, "\n")

cat("Peak hourly rainfall (inches):",
    max(storm_rain$rain_in, na.rm = TRUE), "\n")

cat("Peak rainfall timestamp:\n")

print(
  storm_rain %>%
    filter(rain_in == max(rain_in, na.rm = TRUE))
)

cat("Duplicate timestamps:",
    sum(duplicated(storm_rain$datetime)), "\n")

cat("Largest rainfall interval (hours):",
    max(diff(as.numeric(storm_rain$datetime))) / 3600,
    "\n")

# Confirm that the corrected rainfall matches
# the previous storm analysis before proceeding.

stopifnot(
  nrow(storm_rain) == 324,
  !anyNA(storm_rain$rain_in),
  !anyDuplicated(storm_rain$datetime),
  all(diff(as.numeric(storm_rain$datetime)) == 3600),
  abs(
    sum(storm_rain$rain_in) -
      selected_storm$total_rain_in
  ) < 0.000001
)

cat("\nRAINFALL VALIDATION PASSED\n")


# ==================================================
# Part 9: Calculate effective precipitation
# ==================================================

# Use the storm-specific runoff ratio calculated
# in the previous Gualala hydrograph assignment.

C <- selected_storm$runoff_ratio[1]

# Verify that the runoff ratio is physically valid.

stopifnot(
  is.finite(C),
  C >= 0,
  C <= 1
)

# Convert observed rainfall from inches to millimeters.
# Calculate effective rainfall for every hourly interval.
# Calculate elapsed time since the beginning of the storm.

storm_rain <- storm_rain %>%
  mutate(
    elapsed_hours = as.numeric(
      difftime(
        datetime,
        storm_start,
        units = "hours"
      )
    ),
    
    rain_mm = rain_in * 25.4,
    
    effective_rain_in = rain_in * C,
    
    effective_rain_mm = rain_mm * C,
    
    remaining_rain_mm =
      rain_mm - effective_rain_mm
  )

# ==================================================
# Convert observed discharge to metric units
# ==================================================

# Convert cubic feet per second to cubic meters
# per second for consistency with the GIS data.

storm_discharge <- storm_discharge %>%
  mutate(
    elapsed_hours = as.numeric(
      difftime(
        datetime,
        storm_start,
        units = "hours"
      )
    ),
    
    Q_m3s = Q_cfs * 0.028316846592
  )

# ==================================================
# Calculate storm summary statistics
# ==================================================

storm_metrics <- tibble(
  event_id = selected_storm$id[1],
  
  start_UTC = storm_start,
  
  rainfall_end_UTC = rain_end,
  
  response_end_UTC = storm_end,
  
  rainfall_duration_hours =
    as.numeric(
      difftime(rain_end, storm_start, units = "hours")
    ),
  
  total_rain_in = sum(storm_rain$rain_in),
  
  total_rain_mm = sum(storm_rain$rain_mm),
  
  runoff_ratio = C,
  
  runoff_percent = C * 100,
  
  effective_rain_in =
    sum(storm_rain$effective_rain_in),
  
  effective_rain_mm =
    sum(storm_rain$effective_rain_mm),
  
  peak_rain_mm_hr =
    max(storm_rain$rain_mm),
  
  peak_effective_rain_mm_hr =
    max(storm_rain$effective_rain_mm),
  
  peak_Q_cfs =
    max(storm_discharge$Q_cfs),
  
  peak_Q_m3s =
    max(storm_discharge$Q_m3s),
  
  observed_signed_lag_hours =
    selected_storm$lag_hours[1]
)

# Display the final storm statistics.

cat("\nFINAL STORM METRICS\n")

print(
  as.data.frame(storm_metrics),
  row.names = FALSE
)

# Verify that effective precipitation does not
# exceed observed precipitation.

stopifnot(
  all(storm_rain$effective_rain_mm >= 0),
  all(
    storm_rain$effective_rain_mm <=
      storm_rain$rain_mm
  ),
  !anyNA(storm_rain$effective_rain_mm),
  !anyNA(storm_discharge$Q_m3s)
)

# ==================================================
# Save processed hydrology data
# ==================================================

# These files will be used by our routing model
# and final animation script.

write_csv(
  storm_rain,
  "Outputs/Storm_Hourly_Precipitation.csv"
)

write_csv(
  storm_discharge,
  "Outputs/Storm_Observed_Discharge.csv"
)

write_csv(
  storm_metrics,
  "Outputs/Storm_Summary_Metrics.csv"
)

# Save the prepared R objects so that future scripts
# can load them without repeating data preparation.

saveRDS(
  list(
    rainfall = storm_rain,
    discharge = storm_discharge,
    metrics = storm_metrics,
    selected_storm = selected_storm
  ),
  "Outputs/Prepared_Storm_Data.rds"
)

cat("\nEFFECTIVE PRECIPITATION CALCULATED\n")
cat("PROCESSED HYDROLOGY DATA SAVED\n")



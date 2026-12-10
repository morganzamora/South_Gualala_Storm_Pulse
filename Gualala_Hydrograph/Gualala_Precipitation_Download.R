
# SOUTH FORK GUALALA RIVER WATERSHED
# Download Venado hourly precipitation data
# October 2007 - October 2026

# 1. Set project folder
folder <- "Gualala_Hydrograph"

# 2. Set download URL
url <- paste0(
  "https://cdec.water.ca.gov/dynamicapp/req/CSVDataServlet?",
  "Stations=VEN",
  "&SensorNums=16",
  "&dur_code=H",
  "&Start=2007-10-26",
  "&End=2026-10-07"
)

# 3. Set output filename
output_file <- file.path(
  folder,
  "Venado_Hourly_Precipitation_2007-2026.csv"
)

# 4. Allow extra time for the large download
options(timeout = 600)

# 5. Download data
download.file(
  url = url,
  destfile = output_file,
  method = "libcurl",
  mode = "wb"
)

# 6. Verify downloaded data
venado <- read.csv(
  output_file,
  check.names = FALSE
)

stopifnot(
  nrow(venado) > 0,
  all(c("STATION_ID", "DATE TIME", "VALUE") %in%
        names(venado)),
  all(venado$STATION_ID == "VEN")
)

cat("\nDOWNLOAD COMPLETED\n")
cat("File saved to:", output_file, "\n")
cat("Number of observations:", nrow(venado), "\n")

# 7. Preview the data
print(head(venado))

# 8. Check date range
print(range(venado[["DATE TIME"]], na.rm = TRUE))

# 9. Check file size in MB
print(file.info(output_file)$size / 1000000)

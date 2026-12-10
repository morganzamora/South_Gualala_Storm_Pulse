
# Storm Pulse Routing in the South Fork Gualala River Watershed

### A Reproducible GIS and Hydrological Analysis of the January 2023 Storm Event

**Author:** Morgan Zamora  
**Institution:** San Diego State University  
**Department:** Geography  
**Course:** GEOG 576 | Fall 2026 | Final Project

## Project Overview

This project integrates geographic information systems (GIS), historical hydrological observations, and R programming to investigate storm pulse propagation through the South Fork Gualala River watershed in northern California.

A DEM-derived synthetic stream network was characterized using stream reach length, Strahler stream order, channel slope, and network connectivity. A simplified length-based travel-time model was developed to illustrate downstream propagation of effective precipitation during the January 2023 storm event.

The final animation synchronizes modeled storm pulse propagation, hourly precipitation, and observed stream discharge.

## Key Results

| Metric | Result |
|---|---:|
| Watershed drainage area | 162 sq mi |
| Full-event precipitation | 26.55 in |
| Estimated runoff ratio | 43.37% |
| Peak observed discharge | 19,400 cfs |
| Synthetic stream reaches | 18,236 |
| Total stream network length | 2,775.93 km |
| Longest connected flow path | 65.81 km |
| Network connectivity to outlet | 100% |
| Assumed routing velocity | 2 m/s |
| Maximum modeled travel time | 9.14 hours |
| Animation window | 48 hours |
| Animation frames | 49 |

## Storm Pulse Animation

The final visualization focuses on a 48-hour period from January 8 to January 10, 2023.

- Blue: modeled lagged effective precipitation.
- Orange: observed and estimated effective precipitation.
- Green: observed stream discharge.
- Red dashed lines: synchronized simulation time.
- Gray stream reaches: no modeled precipitation signal.

The animation represents an illustrative routing model rather than a calibrated hydraulic simulation.

## Software and Tools

- ArcGIS Pro
- RStudio
- R 4.5.2
- Quarto 1.8.25
- sf
- terra
- tidyverse
- ggplot2
- igraph
- lubridate
- patchwork
- av

## Repository Structure

| Directory | Contents |
|---|---|
| `GIS_Data/` | Exported watershed and synthetic stream network datasets |
| `Gualala_Hydrograph/` | Historical hydrological data and storm calculations |
| `R_Scripts/` | Analytical R scripts |
| `Outputs/` | Calculated metrics, processed data, figures, and animation |
| `Quarto_Report/` | Scientific report and source document |
| `docs/` | Public-facing scientific report |

## Analytical Workflow

1. GIS data preparation and quality control.
2. Hydrological data preparation.
3. Stream network connectivity and travel-time modeling.
4. Storm pulse visualization.
5. Initial animation development.
6. Final synchronized storm pulse animation.
7. Scientific documentation using Quarto.

## Reproducibility

The R scripts use relative project paths. Open the RStudio project from the repository root before executing the analytical scripts.

The historical discharge dataset is stored in compressed CSV format to reduce file size without altering the underlying observations.

The exported GIS datasets support the R-based workflow without requiring the original ArcGIS Pro project.

Full independent workflow verification is pending.

## Data Sources

- [USGS Streamgage 11467510](https://waterdata.usgs.gov/monitoring-location/11467510/)
- [California Data Exchange Center](https://cdec.water.ca.gov/)
- [USGS National Map](https://www.usgs.gov/programs/national-geospatial-program/national-map)

## Project Links

- [Scientific Report](https://morganzamora.github.io/South_Gualala_Storm_Pulse/)
- [Final Storm Pulse Animation](https://morganzamora.github.io/South_Gualala_Storm_Pulse/Gualala_Final_Storm_Pulse_Slow.mp4)
- [Zenodo Permanent Archive and DOI](https://doi.org/10.5281/zenodo.25070460)
- [Professional GIS Portfolio](https://sites.google.com/view/morgan-zamora-portfolio)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25070460.svg)](https://doi.org/10.5281/zenodo.25070460)

## Assumptions and Limitations

The model assumes a constant effective routing velocity, a spatially uniform precipitation forcing, and a constant event runoff ratio.

The visualization does not explicitly simulate channel storage, hydraulic conditions, contributing-area-weighted discharge, or spatial variations in rainfall.

## Acknowledgments

Developed as a final project for GEOG 576 in the Department of Geography at San Diego State University.

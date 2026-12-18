# Data

Download `M13_data.zip` from the **Releases** page and unzip it here. All files are city-level daily tables
extracted from public sources; they are read only and never changed by the code.

| File | Content | Source |
|---|---|---|
| cams_eac4_daily_places_2003-01_to_2025-12.csv.gz | daily PM2.5 of the 41 places, 2003-2025 | CAMS global reanalysis EAC4 (Inness et al., 2019), Copernicus Atmosphere Data Store |
| pakistan_41city_daily_era5_firms_2000-11_to_2026-08.csv.gz | daily weather and fire counts per place | ERA5 (Copernicus Climate Data Store); NASA FIRMS MODIS active fires |
| firms_pk_daily_025deg.csv.gz | daily fire radiative power on a 0.25 degree grid | NASA FIRMS MODIS active fires |
| merra2_pm25_daily_places_1980-01_to_2026-10.csv.gz | daily dust PM2.5 per place (only dust is used) | NASA MERRA-2 aerosol diagnostics (GES DISC) |
| cnn_pm25_daily_41cities_2000-11_to_2026-07.csv.gz | daily PM2.5 per place (second product) | NASA MERRA2_CNN_HAQAST_PM25 V1, doi:10.5067/OCKK5HCFW5N3 |
| us_embassy_pm25_daily_2016_2026.csv | daily PM2.5 at the US Embassy and Consulates (Islamabad, Karachi, Lahore, Peshawar) | US Department of State AirNow |
| places_41_with_cells.csv | the 41 places, coordinates and model grid cells | this study |
| places_41_census2017_city_population.csv | city populations | Pakistan Bureau of Statistics, Census 2017 |
| places_41_altitude.csv, relief_pakistan.csv.gz | city altitude and map relief | NASA SRTM via AWS Terrain Tiles (precomputed by 00_altitude.R / 00_hillshade.R) |

Copernicus (CAMS, ERA5) data: generated using Copernicus Atmosphere Monitoring Service and Copernicus Climate Change
Service information; neither the European Commission nor ECMWF is responsible for any use of this information.

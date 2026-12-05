## R Script to prepare a test dataset for monthly temperature
## This file puts together monthly maximum, minimum, and mean temperatures
## for 2016-2025 and puts together train and test folds for each month

## Data is collected from Met Éireann's network
## and NI data from the UK Met Office (CEDA Archive)

# %%

library(dplyr)

## Need the read_from_sol function to pull in data
source("utilities/read_from_sol.R")

## Read daily temperatures from allclimat
sql_query <- paste0(
    "select stno, year, month, day, maxt, kmaxt, mint, kmint ",
    "from dba.allclimat ",
    "where year >= 2016 and year <= 2025"
)
allclimat_temperature <- read_from_sol(sql_query)

# %%

## Read daily temperatures from maxmin24
sql_query <- paste0(
    "select stno, year, month, day, maxdy, imaxdy, mindy, imindy ",
    "from dba.maxmin24 ",
    "where year >= 2016 and year <= 2025 and hour_end = 9"
)
maxmin_temperature <- read_from_sol(sql_query)

# %%

## Next we'll get NI data from the CEDA Archive
## Get metadata
NI_metadata <- read.csv(
    paste0(
        "Data/Monthly_Temperature/",
        "midas-open_uk-daily-temperature-obs_dv-202607_station-metadata.csv"
    ),
    skip = 48,
    header = TRUE
)
counties <- c("antrim", "armagh", "down", "derry", "tyrone", "fermanagh")

urls <- c()


for (county in counties) {

    stnos <- unique(NI_metadata[NI_metadata$historic_county == county, ]$src_id)
    stations <- unique(
        NI_metadata[NI_metadata$historic_county == county, ]$station_file_name
    )

    for (i in seq_along(stnos)) {

        stno <- stnos[i]
        station <- stations[i]

        for (year in 2016:2025) {
            url <- paste0(
                "https://dap.ceda.ac.uk/badc/ukmo-midas-open/",
                "data/uk-daily-temperature-obs/dataset-version-202607/",
                county, "/", stno, "_", station,
                "/qc-version-1/midas-open_uk-daily-temperature-obs_dv-202607_",
                county, "_", stno, "_", station, "_qcv-1_", year, ".csv"
            )

            urls <- c(urls, url)
        }
    }
}

# writeLines(urls, "Data/Monthly_Temperature/NI_Data/NI-2016-2025.txt")

# %%

library(lubridate)

## Get names of all downloaded NI files
NI_files <- list.files(
    "Data/Monthly_Temperature/NI_Data/",
    pattern = "\\.csv$", full.names = TRUE
)

## Open each file, convert to a daily maximum and minimum temperature
NI_dfs <- lapply(NI_files, read.csv, skip = 93)

NI_dfs <- lapply(
    NI_dfs,
    function(df) {
        main_interval <-
            as.integer(
                names(sort(table(df$ob_hour_count), decreasing = TRUE))[1]
            )

        if (main_interval == 12) {
            df <- df |>
                filter(ob_hour_count == 12) |>
                mutate(
                    ob_end_time = ymd_hms(ob_end_time),
                    date = as.Date(ob_end_time - hours(9))
                ) |>
                group_by(date) |>
                summarise(
                    stno = first(src_id),
                    maxt = max(max_air_temp, na.rm = TRUE),
                    mint = min(min_air_temp, na.rm = TRUE),
                    .groups = "drop"
                )
        } else if (main_interval == 24) {
            df <- df |>
                filter(ob_hour_count == 24) |>
                mutate(date = as.Date(ymd_hms(ob_end_time))) |>
                dplyr::rename(
                    stno = src_id,
                    maxt = max_air_temp,
                    mint = min_air_temp
                ) |>
                dplyr::select(stno, date, maxt, mint)
        } else {
            return(NULL)
        }

        df
    }
)

## Get longitude, latitude, and elevation of each station
NI_coords <- lapply(
    NI_files,
    function(filepath) {
        coords <- read.csv(filepath, header = FALSE)

        stno <- as.numeric(coords[101, 3])
        name <- coords[11, 3]
        longitude <- as.numeric(coords[17, 4])
        latitude <- as.numeric(coords[17, 3])
        elevation <- as.numeric(coords[18, 3])

        data.frame(
            stno = stno, name = name,
            lon = longitude, lat = latitude, elev = elevation
        )
    }
)
NI_coords <- bind_rows(NI_coords) |>
    group_by(stno) |>
    slice(1)

# %%

## Convert NI station coordinates to Irish Transverse Mercator
library(sf)
library(gstat)

NI_coords <- NI_coords |>
    st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
    st_transform(29903) |>
    mutate(
        east = st_coordinates(geometry)[, 1],
        north = st_coordinates(geometry)[, 2]
    ) |>
    st_drop_geometry()

## Interpolate grid geodata values at each NI station
grid <- read.csv("Data/General/grid_geodata.csv")
grid_sf <- st_as_sf(grid, coords = c("east", "north"), crs = NA)
NI_sf <- st_as_sf(NI_coords, coords = c("east", "north"), crs = NA)

geodata_vars <- names(grid)[5:ncol(grid)]
NI_coords[geodata_vars] <- NA

for (v in geodata_vars) {
    result <- idw(
        formula = as.formula(paste(v, "~ 1")),
        locations = grid_sf,
        newdata = NI_sf,
        idp = 2,
        nmax = 8
    )
    NI_coords[[v]] <- result$var1.pred
}

# %%

## Combine the NI daily observations with their station geodata
NI_df <- bind_rows(NI_dfs)
NI_df <- NI_df |>
    left_join(NI_coords, by = "stno")
NI_df <- NI_df[complete.cases(NI_df), ]

## Recover year, month, and day from the observation date
NI_df$year <- as.integer(format(NI_df$date, "%Y"))
NI_df$month <- as.integer(format(NI_df$date, "%m"))
NI_df$day <- as.integer(format(NI_df$date, "%d"))

## Add 99 to these station IDs to distinguish NI stations
NI_df$stno <- NI_df$stno + 9900000
NI_coords$stno <- NI_coords$stno + 9900000
NI_df$niflag <- TRUE

# %%

## Similarly, interpolate maximum, minimum, and mean LTAs for NI stations
LTAs_max_6190 <- read.csv(
    paste0(
        "Data/General/LTAs/Temperature/",
        "LTAs_Temperature_max_grid_1961-1990.csv"
    )
)
LTAs_max_9120 <- read.csv(
    paste0(
        "Data/General/LTAs/Temperature/",
        "LTAs_Temperature_max_grid_1991-2020.csv"
    )
)
LTAs_min_6190 <- read.csv(
    paste0(
        "Data/General/LTAs/Temperature/",
        "LTAs_Temperature_min_grid_1961-1990.csv"
    )
)
LTAs_min_9120 <- read.csv(
    paste0(
        "Data/General/LTAs/Temperature/",
        "LTAs_Temperature_min_grid_1991-2020.csv"
    )
)
LTAs_mean_6190 <- read.csv(
    paste0(
        "Data/General/LTAs/Temperature/",
        "LTAs_Temperature_mean_grid_1961-1990.csv"
    )
)
LTAs_mean_9120 <- read.csv(
    paste0(
        "Data/General/LTAs/Temperature/",
        "LTAs_Temperature_mean_grid_1991-2020.csv"
    )
)

NI_coordinates <- NI_coords |>
    dplyr::select(stno, east, north) |>
    mutate(stno = stno - 9900000)

LTA_vars <- c(paste0("m_", 1:12), "ann")
NI_coordinates[LTA_vars] <- NA

NI_coords_max_6190 <- NI_coordinates
NI_coords_max_9120 <- NI_coordinates
NI_coords_min_6190 <- NI_coordinates
NI_coords_min_9120 <- NI_coordinates
NI_coords_mean_6190 <- NI_coordinates
NI_coords_mean_9120 <- NI_coordinates

LTAs_max_6190_sf <-
    st_as_sf(LTAs_max_6190, coords = c("east", "north"), crs = NA)
LTAs_max_9120_sf <-
    st_as_sf(LTAs_max_9120, coords = c("east", "north"), crs = NA)
LTAs_min_6190_sf <-
    st_as_sf(LTAs_min_6190, coords = c("east", "north"), crs = NA)
LTAs_min_9120_sf <-
    st_as_sf(LTAs_min_9120, coords = c("east", "north"), crs = NA)
LTAs_mean_6190_sf <-
    st_as_sf(LTAs_mean_6190, coords = c("east", "north"), crs = NA)
LTAs_mean_9120_sf <-
    st_as_sf(LTAs_mean_9120, coords = c("east", "north"), crs = NA)

NI_max_6190_sf <- st_as_sf(
    NI_coords_max_6190, coords = c("east", "north"), crs = NA
)
NI_max_9120_sf <- st_as_sf(
    NI_coords_max_9120, coords = c("east", "north"), crs = NA
)
NI_min_6190_sf <- st_as_sf(
    NI_coords_min_6190, coords = c("east", "north"), crs = NA
)
NI_min_9120_sf <- st_as_sf(
    NI_coords_min_9120, coords = c("east", "north"), crs = NA
)
NI_mean_6190_sf <- st_as_sf(
    NI_coords_mean_6190, coords = c("east", "north"), crs = NA
)
NI_mean_9120_sf <- st_as_sf(
    NI_coords_mean_9120, coords = c("east", "north"), crs = NA
)

for (v in LTA_vars) {
    NI_coords_max_6190[[v]] <- idw(
        formula = as.formula(paste(v, "~ 1")),
        locations = LTAs_max_6190_sf,
        newdata = NI_max_6190_sf,
        idp = 2,
        nmax = 8
    )$var1.pred
    NI_coords_max_9120[[v]] <- idw(
        formula = as.formula(paste(v, "~ 1")),
        locations = LTAs_max_9120_sf,
        newdata = NI_max_9120_sf,
        idp = 2,
        nmax = 8
    )$var1.pred
    NI_coords_min_6190[[v]] <- idw(
        formula = as.formula(paste(v, "~ 1")),
        locations = LTAs_min_6190_sf,
        newdata = NI_min_6190_sf,
        idp = 2,
        nmax = 8
    )$var1.pred
    NI_coords_min_9120[[v]] <- idw(
        formula = as.formula(paste(v, "~ 1")),
        locations = LTAs_min_9120_sf,
        newdata = NI_min_9120_sf,
        idp = 2,
        nmax = 8
    )$var1.pred
    NI_coords_mean_6190[[v]] <- idw(
        formula = as.formula(paste(v, "~ 1")),
        locations = LTAs_mean_6190_sf,
        newdata = NI_mean_6190_sf,
        idp = 2,
        nmax = 8
    )$var1.pred
    NI_coords_mean_9120[[v]] <- idw(
        formula = as.formula(paste(v, "~ 1")),
        locations = LTAs_mean_9120_sf,
        newdata = NI_mean_9120_sf,
        idp = 2,
        nmax = 8
    )$var1.pred
}

NI_coords_max_6190 <- NI_coords_max_6190 |>
    dplyr::select(-east, -north) |>
    mutate(stno = stno + 9900000)
NI_coords_max_9120 <- NI_coords_max_9120 |>
    dplyr::select(-east, -north) |>
    mutate(stno = stno + 9900000)
NI_coords_min_6190 <- NI_coords_min_6190 |>
    dplyr::select(-east, -north) |>
    mutate(stno = stno + 9900000)
NI_coords_min_9120 <- NI_coords_min_9120 |>
    dplyr::select(-east, -north) |>
    mutate(stno = stno + 9900000)
NI_coords_mean_6190 <- NI_coords_mean_6190 |>
    dplyr::select(-east, -north) |>
    mutate(stno = stno + 9900000)
NI_coords_mean_9120 <- NI_coords_mean_9120 |>
    dplyr::select(-east, -north) |>
    mutate(stno = stno + 9900000)

# %%

## Update station geodata to include NI stations
station_geodata <- read.csv("Data/General/station_geodata.csv")

station_geodata <- bind_rows(
    station_geodata,
    NI_coords |>
        anti_join(station_geodata, by = "stno")
)

# write.csv(
#     station_geodata,
#     "Data/General/station_geodata.csv",
#     row.names = FALSE
# )

## Do the same for maximum, minimum, and mean LTAs
station_LTAs_max_6190 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_max_stations_1961-1990.csv"
)
station_LTAs_max_9120 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_max_stations_1991-2020.csv"
)
station_LTAs_min_6190 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_min_stations_1961-1990.csv"
)
station_LTAs_min_9120 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_min_stations_1991-2020.csv"
)
station_LTAs_mean_6190 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_mean_stations_1961-1990.csv"
)
station_LTAs_mean_9120 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_mean_stations_1991-2020.csv"
)

station_LTAs_max_6190 <- bind_rows(
    station_LTAs_max_6190,
    NI_coords_max_6190 |>
        anti_join(station_LTAs_max_6190, by = "stno")
)
station_LTAs_max_9120 <- bind_rows(
    station_LTAs_max_9120,
    NI_coords_max_9120 |>
        anti_join(station_LTAs_max_9120, by = "stno")
)
station_LTAs_min_6190 <- bind_rows(
    station_LTAs_min_6190,
    NI_coords_min_6190 |>
        anti_join(station_LTAs_min_6190, by = "stno")
)
station_LTAs_min_9120 <- bind_rows(
    station_LTAs_min_9120,
    NI_coords_min_9120 |>
        anti_join(station_LTAs_min_9120, by = "stno")
)
station_LTAs_mean_6190 <- bind_rows(
    station_LTAs_mean_6190,
    NI_coords_mean_6190 |>
        anti_join(station_LTAs_mean_6190, by = "stno")
)
station_LTAs_mean_9120 <- bind_rows(
    station_LTAs_mean_9120,
    NI_coords_mean_9120 |>
        anti_join(station_LTAs_mean_9120, by = "stno")
)

# write.csv(
#     station_LTAs_max_6190,
#     paste0(
#         "Data/General/LTAs/Temperature/",
#         "LTAs_Temperature_max_stations_1961-1990.csv"
#     ),
#     row.names = FALSE
# )

# write.csv(
#     station_LTAs_max_9120,
#     paste0(
#         "Data/General/LTAs/Temperature/",
#         "LTAs_Temperature_max_stations_1991-2020.csv"
#     ),
#     row.names = FALSE
# )

# write.csv(
#     station_LTAs_min_6190,
#     paste0(
#         "Data/General/LTAs/Temperature/",
#         "LTAs_Temperature_min_stations_1961-1990.csv"
#     ),
#     row.names = FALSE
# )

# write.csv(
#     station_LTAs_min_9120,
#     paste0(
#         "Data/General/LTAs/Temperature/",
#         "LTAs_Temperature_min_stations_1991-2020.csv"
#     ),
#     row.names = FALSE
# )

# write.csv(
#     station_LTAs_mean_6190,
#     paste0(
#         "Data/General/LTAs/Temperature/",
#         "LTAs_Temperature_mean_stations_1961-1990.csv"
#     ),
#     row.names = FALSE
# )

# write.csv(
#     station_LTAs_mean_9120,
#     paste0(
#         "Data/General/LTAs/Temperature/",
#         "LTAs_Temperature_mean_stations_1991-2020.csv"
#     ),
#     row.names = FALSE
# )

# %%

## Combine temperature observations
allclimat_temperature <- allclimat_temperature |>
    filter(kmint == 0, kmaxt == 0) |>
    dplyr::select(stno, year, month, day, mint, maxt)

maxmin_temperature <- maxmin_temperature |>
    filter(!stno %in% unique(allclimat_temperature$stno)) |>
    filter(imaxdy %in% 0:1 & imindy %in% 0:1) |>
    dplyr::rename(maxt = maxdy, mint = mindy) |>
    dplyr::select(stno, year, month, day, mint, maxt)

ROI_temperature <- bind_rows(
    allclimat_temperature,
    maxmin_temperature
) |>
    filter(!is.na(maxt), !is.na(mint))

NI_temperature <- NI_df |>
    dplyr::select(stno, year, month, day, mint, maxt) |>
    filter(!is.na(maxt), !is.na(mint))

# write.csv(
#     ROI_temperature,
#     "Data/Daily_Temperature/daily_temperature_ROI_2016-2025.csv",
#     row.names = FALSE
# )

# write.csv(
#     NI_temperature,
#     "Data/Daily_Temperature/daily_temperature_NI_2016-2025.csv",
#     row.names = FALSE
# )

# write.csv(
#     bind_rows(ROI_temperature, NI_temperature),
#     "Data/Daily_Temperature/daily_temperature_ROI_NI_2016-2025.csv",
#     row.names = FALSE
# )

# %%

## Aggregate daily temperatures into complete monthly values
library(lubridate)

temperature <- bind_rows(ROI_temperature, NI_temperature)

ROI_monthly_temperature <- ROI_temperature |>
    group_by(stno, year, month) |>
    filter(n_distinct(day) == days_in_month(make_date(year, month, 1))) |>
    summarise(
        maxt = max(maxt, na.rm = TRUE),
        mint = min(mint, na.rm = TRUE),
        .groups = "drop"
    ) |>
    mutate(meant = (maxt + mint) / 2)

NI_monthly_temperature <- NI_temperature |>
    group_by(stno, year, month) |>
    filter(n_distinct(day) == days_in_month(make_date(year, month, 1))) |>
    summarise(
        maxt = max(maxt, na.rm = TRUE),
        mint = min(mint, na.rm = TRUE),
        .groups = "drop"
    ) |>
    mutate(meant = (maxt + mint) / 2)

# write.csv(
#     ROI_monthly_temperature,
#     "Data/Monthly_Temperature/monthly_temperature_ROI_2016-2025.csv",
#     row.names = FALSE
# )

# write.csv(
#     NI_monthly_temperature,
#     "Data/Monthly_Temperature/monthly_temperature_NI_2016-2025.csv",
#     row.names = FALSE
# )

# write.csv(
#     bind_rows(ROI_monthly_temperature, NI_monthly_temperature),
#     "Data/Monthly_Temperature/monthly_temperature_ROI_NI_2016-2025.csv",
#     row.names = FALSE
# )

# %%

## We're going to drop stations that are too close (< 200m)
## Given we're testing gridding methods and most grid points
## are not right next to other stations, this should make
## our results more realistic

## Get geodata and station types for prioritising nearby stations
station_geodata <- read.csv("Data/General/station_geodata.csv")

sql_query <- paste0(
    "select stno, stationtype ",
    "from dba.ymd_stations"
)
station_types <- read_from_sol(sql_query)
station_types <- station_types |>
    filter(
        stno %in% c(
            ROI_monthly_temperature$stno,
            NI_monthly_temperature$stno
        )
    )

## Function for checking nearby stations
remove_close_stations <- function(
    data, threshold = 200, return_all = FALSE
) {

    stnos <- unique(data$stno)
    coords <- station_geodata |>
        filter(stno %in% stnos) |>
        dplyr::select(stno, east, north) |>
        distinct(stno, .keep_all = TRUE)

    ## Prioriy order: Synop -> TUSCON -> Climate -> CAMP -> Manual
    coords <- coords |>
        left_join(
            data |>
                dplyr::select(stno, stationtype) |>
                distinct(),
            by = "stno"
        ) |>
        mutate(
            priority = case_when(
                stationtype == "tucson" ~ 1,
                stationtype == "climate_manual" ~ 2,
                stationtype == "me_automatic_climate_aws" ~ 3,
                stationtype == "aviation_aws" ~ 4,
                stationtype == "rainfall_manual" ~ 5,
                TRUE ~ 6
            )
        ) |>
        arrange(priority, stno)

    ## Get distance matrix and find close pairs
    dist_matrix <- sqrt(
        outer(coords$east, coords$east, "-")^2 +
            outer(coords$north, coords$north, "-")^2
    )
    close_pairs <- which(
        upper.tri(dist_matrix) & dist_matrix < threshold,
        arr.ind = TRUE
    )

    if (return_all) {
        ## Get stnos of each close pair
        close_stnos <-
            matrix(NA, nrow = nrow(close_pairs), ncol = 2)
        for (k in seq_len(nrow(close_pairs))) {
            i <- close_pairs[k, 1]
            j <- close_pairs[k, 2]
            stno1 <- coords$stno[i]
            stno2 <- coords$stno[j]

            close_stnos[k, ] <- c(stno1, stno2)
        }

        close_stnos
    } else {
        ## Drop worse station from each pair
        removed_stnos <- c()
        for (k in seq_len(nrow(close_pairs))) {
            i <- close_pairs[k, 1]
            j <- close_pairs[k, 2]
            stno1 <- coords$stno[i]
            stno2 <- coords$stno[j]
            p1 <- coords$priority[coords$stno == stno1]
            p2 <- coords$priority[coords$stno == stno2]

            if (p1 < p2) {
                removed_stnos <- c(removed_stnos, stno2)
            } else if (p2 > p1) {
                removed_stnos <- c(removed_stnos, stno1)
            } else {
                removed_stnos <- c(removed_stnos, stno2)
            }
        }
        removed_stnos
    }
}

# %%

## We'll look at every month in the 2016-2025 dataset
monthly_data <-
    bind_rows(
        ROI_monthly_temperature,
        NI_monthly_temperature
    ) |>
    group_by(year, month) |>
    group_split()

## Create an 80/20 train/test split for each month
train_df <- list()
test_df  <- list()

## Loop through each month
for (i in seq_along(monthly_data)) {

    ## Drop stations that are too close together
    removed_stations <- remove_close_stations(
        monthly_data[[i]] |>
            left_join(station_types, by = "stno"),
        threshold = 200
    )

    monthly_data[[i]] <- monthly_data[[i]] |>
        filter(!stno %in% removed_stations)

    ## Available stations for the current month
    stations <- monthly_data[[i]] |>
        pull(stno)

    ## Randomly select 20% of stations and assign them to test
    test_stations <- sort(
        sample(
            stations,
            size = ceiling(length(stations) * 0.20),
            replace = FALSE
        )
    )

    train_df[[i]] <- monthly_data[[i]] |>
        filter(!stno %in% test_stations)
    test_df[[i]] <- monthly_data[[i]] |>
        filter(stno %in% test_stations)
}

test_df <- bind_rows(test_df)
train_df <- bind_rows(train_df)

# write.csv(
#     train_df,
#     "Data/Monthly_Temperature/folds/train_split_2016-2025.csv",
#     row.names = FALSE
# )
# write.csv(
#     test_df,
#     "Data/Monthly_Temperature/folds/test_split_2016-2025.csv",
#     row.names = FALSE
# )

# %%

## The 80-20 split was just a preliminary validation method
## for screening methods. I have identified the best ones
## and need to run a more thorough 10-fold CV for them

temperature <- read.csv(
    "Data/Monthly_Temperature/monthly_temperature_ROI_NI_2016-2025.csv"
)

close_stno_pairs <-
    remove_close_stations(
        temperature |>
            group_by(stno) |>
            slice(1) |>
            left_join(
                station_geodata |>
                    dplyr::select(east, north, stno),
                by = "stno"
            ) |>
            left_join(station_types, by = "stno"),
        threshold = 200,
        return_all = TRUE
    )

## Folds need to be defined according to station
set.seed(222)
nfolds <- 10
station_folds <- sample(unique(temperature$stno))
station_folds <- data.frame(
    stno = station_folds,
    fold = cut(
        seq_along(station_folds),
        breaks = nfolds,
        labels = FALSE
    )
)

## For close stations, manually set them to be in the same fold
for (i in seq_len(nrow(close_stno_pairs))) {
    stno_pair <- close_stno_pairs[i, ]
    first_stno_fold <- station_folds[
        station_folds$stno == stno_pair[1],
    ]$fold
    station_folds <- station_folds |>
        mutate(
            fold = if_else(
                stno == stno_pair[2],
                first_stno_fold,
                fold
            )
        )
}

temperature <- temperature |>
    dplyr::left_join(station_folds, by = "stno") |>
    left_join(
        station_geodata |>
            dplyr::select(stno, east, north),
        by = "stno"
    ) |>
    dplyr::distinct(year, month, east, north, .keep_all = TRUE) |>
    dplyr::select(stno, year, month, maxt, mint, meant, fold)

# write.csv(
#     temperature,
#     paste0(
#         "Data/Monthly_Temperature/folds/",
#         nfolds,
#         "fold_2016-2025.csv"
#     ),
#     row.names = FALSE
# )

# %%

## Add elevation-derived geodata for temperature stations
station_geodata <- read.csv("Data/General/station_geodata.csv")
grid_geodata <- read.csv("Data/General/grid_geodata.csv")

full_station_geodata <-
    read.csv("../DEMs/final_station_data/station_info_full.csv")

station_geodata <- station_geodata |>
    left_join(
        full_station_geodata |>
            dplyr::select(
                stno, points5_roughness,
                slope_1km, slope_5km, slope_10km
            ),
        by = "stno"
    )

geodata_vars <- c(
    "points5_roughness", "slope_1km", "slope_5km", "slope_10km"
)

library(sf)
library(gstat)

incomplete_stno_idx <-
    which(is.na(station_geodata$points5_roughness))
incomplete_stno_sf <-
    st_as_sf(
        station_geodata[incomplete_stno_idx, ],
        coords = c("east", "north"), crs = NA
    )
grid_sf <- st_as_sf(grid_geodata, coords = c("east", "north"), crs = NA)

for (v in geodata_vars) {
    result <- idw(
        formula = as.formula(paste(v, "~ 1")),
        locations = grid_sf,
        newdata = incomplete_stno_sf,
        idp = 2,
        nmax = 8
    )$var1.pred
    station_geodata[
        incomplete_stno_idx, v
    ] <- result
}

# write.csv(
#     station_geodata,
#     "Data/General/station_geodata.csv",
#     row.names = FALSE
# )


# %%

## New Test
## Currently CAMP is not included in the grids, so some of our
## models might lead to overfitting with not enough data
## However, the good news is we can now use the CAMP stations
## as our test dataset for some more experiments

## I'll go from Jan 2025 - Sep 2026, unfortunately can't use
## Northern Ireland stations as UK Met Office hasn't
## published them yet

## Get allclimat data
sql_query <- paste0(
    "select stno, year, month, day, maxt, kmaxt, mint, kmint ",
    "from dba.allclimat ",
    "where year >= 2024 and year <= 2026"
)
allclimat_temperature <- read_from_sol(sql_query)

# %%

## Read daily temperatures from maxmin24
sql_query <- paste0(
    "select stno, year, month, day, maxdy, imaxdy, mindy, imindy ",
    "from dba.maxmin24 ",
    "where year >= 2024 and year <= 2026 and hour_end = 9"
)
maxmin_temperature <- read_from_sol(sql_query)

# %%

## Load in CAMP stations (just STNOs that end in 85 available
## from the provisional tables)

## Read daily temperatures from maxmin24
sql_query <- paste0(
    "select * ",
    "from bcoonan.daily_temperature_provisional_clean ",
    "where year >= 2024 and year <= 2026"
)
CAMP_temperature <- read_from_sol(sql_query)

# %%

## Combine temperature observations
allclimat_temperature <- allclimat_temperature |>
    filter(kmint == 0, kmaxt == 0) |>
    dplyr::select(stno, year, month, day, mint, maxt)

maxmin_temperature <- maxmin_temperature |>
    filter(!stno %in% unique(allclimat_temperature$stno)) |>
    filter(imaxdy %in% 0:1 & imindy %in% 0:1) |>
    dplyr::rename(maxt = maxdy, mint = mindy) |>
    dplyr::select(stno, year, month, day, mint, maxt)

## IMPORTANT NOTE
## In provisional tables, dates are labelled according to end
## of 24hr instead of beginning (corrected here)

library(tidyr)
library(lubridate)
CAMP_temperature <- CAMP_temperature |>
    filter(ind == "qc_ok", stno %% 100 == 85) |>
    pivot_wider(
        id_cols = c(stno, year, month, day),
        names_from = "element",
        values_from = "temperature"
    ) |>
    mutate(
        date = make_date(year, month, day) + days(1),
        year = year(date),
        month = month(date),
        day = day(date)
    ) |>
    dplyr::select(-date) |>
    dplyr::rename(maxt = maxt9, mint = mint9) |>
    dplyr::select(stno, year, month, day, maxt, mint)

ROI_temperature <- bind_rows(
    allclimat_temperature,
    maxmin_temperature
) |>
    filter(!is.na(maxt), !is.na(mint))

ROI_monthly_temperature <- ROI_temperature |>
    group_by(stno, year, month) |>
    filter(n_distinct(day) == days_in_month(make_date(year, month, 1))) |>
    summarise(
        maxt = max(maxt, na.rm = TRUE),
        mint = min(mint, na.rm = TRUE),
        .groups = "drop"
    ) |>
    mutate(meant = (maxt + mint) / 2) |>
    filter(
        make_date(year, month, 1) >= make_date(2025, 1, 1),
        make_date(year, month, 1) < make_date(2026, 9, 1)
    ) |>
    left_join(
        station_geodata |>
            dplyr::select(stno, east, north) |>
            distinct(stno, .keep_all = TRUE),
        by = "stno"
    ) |>
    arrange(stno) |>
    group_by(year, month, east, north) |>
    filter(is.na(east) | is.na(north) | row_number() == 1) |>
    ungroup() |>
    dplyr::select(-east, -north)

CAMP_monthly_temperature <- CAMP_temperature |>
    group_by(stno, year, month) |>
    filter(n_distinct(day) == days_in_month(make_date(year, month, 1))) |>
    summarise(
        maxt = max(maxt, na.rm = TRUE),
        mint = min(mint, na.rm = TRUE),
        .groups = "drop"
    ) |>
    mutate(meant = (maxt + mint) / 2) |>
    filter(
        make_date(year, month, 1) >= make_date(2024, 9, 1),
        make_date(year, month, 1) < make_date(2026, 9, 1)
    ) |>
    left_join(
        station_geodata |>
            dplyr::select(stno, east, north) |>
            distinct(stno, .keep_all = TRUE),
        by = "stno"
    ) |>
    arrange(stno) |>
    group_by(year, month, east, north) |>
    filter(is.na(east) | is.na(north) | row_number() == 1) |>
    ungroup() |>
    dplyr::select(-east, -north)

# %%

# write.csv(
#     ROI_monthly_temperature,
#     "Data/Monthly_Temperature/folds/CAMP_train_split_2025-2026.csv",
#     row.names = FALSE
# )
# write.csv(
#     CAMP_monthly_temperature,
#     "Data/Monthly_Temperature/folds/CAMP_test_split_2025-2026.csv",
#     row.names = FALSE
# )

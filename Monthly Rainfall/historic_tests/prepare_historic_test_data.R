
## R Script to prepare a test dataset for monthly rain across Ireland
## This file puts together 57 years (1883-1940), samples 300 random
## and creates train and test folds for each of those months

## Data is collected from Met Éireann's historic data
## used to prepare monthly grids

# %%

library(dplyr)

ROI_rainfall <- read.csv(
    paste0(
        "Data/Monthly_rainfall/historic_data/",
        "roi_monthly_rain_1792-2024.csv"
    )
)
NI_rainfall <- read.csv(
    paste0(
        "Data/Monthly_rainfall/historic_data/",
        "ni_monthly_rain_1836-2023.csv"
    )
)

## Save these monthly dfs
ROI_rainfall <- ROI_rainfall |>
    dplyr::rename(rain = tot) |>
    dplyr::select(stno, year, month, rain, ind) |>
    filter(year >= 1883, year <= 1940)

NI_rainfall <- NI_rainfall |>
    dplyr::rename(rain = tot, stno = nistno) |>
    dplyr::select(stno, year, month, rain, ind) |>
    filter(year >= 1883, year <= 1940)

# write.csv(
#     bind_rows(ROI_rainfall, NI_rainfall),
#     "Data/Monthly_Rainfall/monthly_rain_ROI_NI_1883-1940.csv",
#     row.names = FALSE
# )

# %%

## Function for dropping pairs of stations that are too close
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
                select(stno, stationtype) |>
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

            close_stnos[k, ] <-
                c(stno1, stno2)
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

## Randomly sample 300 months
set.seed(222)
sample_300_months <- sample(
    seq(as.Date("1883-01-01"), as.Date("1940-12-31"), by = "month"),
    300,
    replace = FALSE
)
sample_300_months <- sort(sample_300_months)
sample_dates <- data.frame(
    year = as.integer(format(sample_300_months, "%Y")),
    month = as.integer(format(sample_300_months, "%m"))
)

## Pull those days from the data
sample_data <-
    bind_rows(
        ROI_rainfall,
        NI_rainfall
    ) |>
    dplyr::semi_join(sample_dates, by = c("year", "month")) |>
    group_by(year, month) |>
    group_split()

## We'll create a 80/20 train/test split for each of the 300 months
train_df <- list()
test_df <- list()

## Loop through each month
for (i in seq_along(sample_data)) {

    ## Drop stations that are too close together
    removed_stations <- remove_close_stations(
        sample_data[[i]],
        threshold = 300
    )
    sample_data[[i]] <- sample_data[[i]] |>
        filter(!stno %in% removed_stations)

    ## Available stations on current month
    stations <- sample_data[[i]] |>
        pull(stno)

    ## Randomly select 20% stations and assign to train/test
    test_stations <- sort(
        sample(
            stations,
            size = ceiling(length(stations) * 0.20),
            replace = FALSE
        )
    )
    train_df[[i]] <- sample_data[[i]] |>
        filter(!stno %in% test_stations)
    test_df[[i]] <- sample_data[[i]] |>
        filter(stno %in% test_stations)
}
test_df <- bind_rows(test_df)
train_df <- bind_rows(train_df)

# write.csv(
#     train_df,
#     "Data/Monthly_Rainfall/folds/train_split_1883-1940.csv",
#     row.names = FALSE
# )
# write.csv(
#     test_df,
#     "Data/Monthly_Rainfall/folds/test_split_1883-1940.csv",
#     row.names = FALSE
# )

# %%

## I want to make grids from 1883-2023, but many stations in
## the full historic data set don't have LTAs

## So I'll get them now and update the corresponding dfs

library(sf)
library(gstat)

## Read in full dfs

ROI_rainfall <- read.csv(
    paste0(
        "Data/Monthly_rainfall/historic_data/",
        "roi_monthly_rain_1792-2024.csv"
    )
) |>
    dplyr::rename(rain = tot) |>
    dplyr::select(stno, year, month, rain, ind)
NI_rainfall <- read.csv(
    paste0(
        "Data/Monthly_rainfall/historic_data/",
        "ni_monthly_rain_1836-2023.csv"
    )
) |>
    dplyr::rename(rain = tot, stno = nistno) |>
    dplyr::select(stno, year, month, rain, ind)

rainfall <- bind_rows(ROI_rainfall, NI_rainfall)

## geodata first
## find stnos in historic data that don't have geodata

ROI_geodata <- read.csv(
    paste0(
        "Data/Monthly_rainfall/historic_data/",
        "roi_stations_geo_data.csv"
    )
)
NI_geodata <- read.csv(
    paste0(
        "Data/Monthly_rainfall/historic_data/",
        "ni_stations_geo_data.csv"
    )
)

station_geodata <- bind_rows(
    ROI_geodata,
    NI_geodata
)

## There's only 2 so that's good
stno_drop_no_geodata <-
    unique(rainfall$stno)[
        !(unique(rainfall$stno) %in% station_geodata$STNO)
    ]

# %%

## Now lets check LTAs
station_LTAs <- bind_rows(
    read.csv(
        paste0(
            "Data/Monthly_Rainfall/historic_data/",
            "roi_stations_LTA8110_data.csv"
        )
    ),
    read.csv(
        paste0(
            "Data/Monthly_Rainfall/historic_data/",
            "ni_stations_LTA8110_data.csv"
        )
    )
) |>
    dplyr::rename(stno = STNO) |>
    rename_with(
        ~ sub("rr8110m", "m_", .x),
        matches("^rr8110m")
    ) |>
    dplyr::select(-east, -north)

## It's the same two! I'm just going to drop these
stno_no_LTAs <-
    unique(rainfall$stno)[
        !(unique(rainfall$stno) %in% station_LTAs$stno)
    ]


## Save the full monthly dfs
ROI_rainfall <- ROI_rainfall |>
    dplyr::select(stno, year, month, rain, ind) |>
    filter(year >= 1878, year <= 2023)

NI_rainfall <- NI_rainfall |>
    dplyr::select(stno, year, month, rain, ind) |>
    filter(year >= 1878, year <= 2023)

# write.csv(
#     bind_rows(ROI_rainfall, NI_rainfall),
#     "Data/Monthly_Rainfall/monthly_rain_ROI_NI_1878-2023.csv",
#     row.names = FALSE
# )

# %%

## The 80-20 split was just a preliminary validation method
## for screening methods. I have identified the best ones
## and need to run a more thorough 10-fold CV for them

rainfall <- read.csv(
    "Data/Monthly_Rainfall/monthly_rain_ROI_NI_1883-1940.csv"
)

close_stno_pairs <-
    remove_close_stations(
        rainfall |>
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
station_folds <- sample(unique(rainfall$stno))
station_folds <- data.frame(
    stno = station_folds,
    fold = cut(
        seq_along(station_folds),
        breaks = nfolds,
        labels = FALSE
    )
)


## For close stations, manually set them to be in the same fold
close_stno_pairs <-
    remove_close_stations(
        rainfall |>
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

rainfall <- rainfall |>
    dplyr::left_join(station_folds, by = "stno") |>
    left_join(
        station_geodata |>
            dplyr::select(stno, east, north),
        by = "stno"
    )  |>
    dplyr::distinct(year, month, east, north, .keep_all = TRUE) |>
    dplyr::select(stno, year, month, rain, fold) |>
    filter(!is.na(rain))


## Randomly sample 200 months
set.seed(222)
sample_200_months <- sample(
    seq(as.Date("1883-01-01"), as.Date("1940-12-31"), by = "month"),
    200,
    replace = FALSE
)
sample_200_months <- sort(sample_200_months)
sample_dates <- data.frame(
    year = as.integer(format(sample_200_months, "%Y")),
    month = as.integer(format(sample_200_months, "%m"))
)

## Pull those days from the data
sample_data <-
    rainfall |>
    dplyr::semi_join(sample_dates, by = c("year", "month")) |>
    group_by(year, month) |>
    group_split()

rainfall <- bind_rows(
    sample_data
)

# write.csv(
#     rainfall,
#     paste0(
#         "Data/Monthly_Rainfall/folds/",
#         nfolds,
#         "fold_1883-1940.csv"
#     ),
#     row.names = FALSE
# )
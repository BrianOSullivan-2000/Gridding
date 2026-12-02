## Code used to set up monthly temperature gridding with cross-validation folds ##

rm(list = ls())
library(dplyr)

## Station geodata and LTAs
station_geodata <- read.csv(
    "Data/General/station_geodata.csv"
) |>
    mutate(
        aspect_10km_cos = cos(aspect_10km),
        aspect_10km_sin = sin(aspect_10km)
    )
station_LTAs_max_9120 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_max_stations_1991-2020.csv"
)
station_LTAs_min_9120 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_min_stations_1991-2020.csv"
)
station_LTAs_mean_9120 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_mean_stations_1991-2020.csv"
)

## Grid geodata and LTAs
grid_geodata <- read.csv(
    "Data/General/grid_geodata.csv"
) |>
    mutate(
        aspect_10km_cos = cos(aspect_10km),
        aspect_10km_sin = sin(aspect_10km)
    )
LTAs_max_9120 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_max_grid_1991-2020.csv"
) |>
    semi_join(grid_geodata, by = c("east", "north"))
LTAs_min_9120 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_min_grid_1991-2020.csv"
) |>
    semi_join(grid_geodata, by = c("east", "north"))
LTAs_mean_9120 <- read.csv(
    "Data/General/LTAs/Temperature/LTAs_Temperature_mean_grid_1991-2020.csv"
) |>
    semi_join(grid_geodata, by = c("east", "north"))

island_outline <- read.csv("Data/General/Irlcoast.csv")

source("visualisation/base_grid_plot.R")
source("visualisation/prediction_plot.R")
source("utilities/metric_functions.R")

## Setup for cross-validation
temperature_data <- read.csv(paste0(
    "Data/Monthly_Temperature/folds/",
    "10fold_2016-2025.csv"
)) |>
    left_join(station_geodata, by = "stno") |>
    left_join(station_LTAs_max_9120, by = "stno") |>
    dplyr::select(-ann) |>
    dplyr::rename_with(
        \(x) paste0("maxt_", x),
        starts_with("m_")
    ) |>
    left_join(station_LTAs_min_9120, by = "stno") |>
    dplyr::select(-ann) |>
    dplyr::rename_with(
        \(x) paste0("mint_", x),
        starts_with("m_")
    ) |>
    left_join(station_LTAs_mean_9120, by = "stno") |>
    dplyr::select(-ann) |>
    dplyr::rename_with(
        \(x) paste0("meant_", x),
        starts_with("m_")
    ) |>
    mutate(
        predicted_maxt = NA,
        predicted_mint = NA,
        predicted_meant = NA
    ) |>
    group_by(year, month) |>
    mutate(t = cur_group_id()) |>
    ungroup()

dates <- temperature_data |>
    group_by(year, month) |>
    dplyr::select(year, month) |>
    slice(1)


get_monthly_temperature_data <- function(
    temperature_data,
    dates,
    date_index = NULL,
    current_fold = NULL,
    experiment_type = c("train_test", "all_data"),
    date_indices = date_index
) {
    experiment_type <- match.arg(experiment_type)

    if (is.null(date_indices) || !length(date_indices)) {
        stop("Provide one or more date_indices")
    }

    selected_dates <- dates[date_indices, , drop = FALSE] |>
        dplyr::select(year, month) |>
        dplyr::distinct()

    monthly_temperature_data <- temperature_data |>
        semi_join(selected_dates, by = c("year", "month")) |>
        rowwise() |>
        mutate(
            LTA_maxt = get(paste0("maxt_m_", month)),
            LTA_mint = get(paste0("mint_m_", month)),
            LTA_meant = get(paste0("meant_m_", month)),
            y_maxt = maxt - LTA_maxt,
            y_mint = mint - LTA_mint,
            y_meant = meant - LTA_meant
        ) |>
        ungroup()

    if (experiment_type == "train_test") {
        if (is.null(current_fold)) {
            stop("Need to give fold for train-test split")
        }

        monthly_temperature_data <- list(
            train = monthly_temperature_data |>
                filter(fold != current_fold),
            test = monthly_temperature_data |>
                filter(fold == current_fold)
        )
    }

    monthly_temperature_data
}


update_monthly_predictions <- function(
    temperature_data,
    y_hat_maxt,
    y_hat_mint,
    y_hat_meant,
    dates,
    date_index = NULL,
    current_fold,
    date_indices = date_index
) {
    monthly_temperature_data <- get_monthly_temperature_data_fold(
        temperature_data,
        dates,
        current_fold = current_fold,
        date_indices = date_indices
    )

    test_data <- monthly_temperature_data$test |>
        mutate(
            predicted_maxt = y_hat_maxt + LTA_maxt,
            predicted_mint = y_hat_mint + LTA_mint,
            predicted_meant = y_hat_meant + LTA_meant
        )

    selected_dates <- dates[date_indices, , drop = FALSE] |>
        dplyr::select(year, month) |>
        dplyr::distinct()

    target_rows <- temperature_data |>
        mutate(.row_id = row_number()) |>
        filter(fold == current_fold) |>
        semi_join(selected_dates, by = c("year", "month")) |>
        pull(.row_id)

    temperature_data$predicted_maxt[target_rows] <- test_data$predicted_maxt
    temperature_data$predicted_mint[target_rows] <- test_data$predicted_mint
    temperature_data$predicted_meant[target_rows] <- test_data$predicted_meant

    temperature_data
}


get_temperature_data <- function(
    temperature_data,
    current_fold = NULL,
    experiment_type = c("train_test", "all_data"),
    date_index = NULL,
    dates = NULL,
    date_indices = date_index
) {
    experiment_type <- match.arg(experiment_type)

    if (!is.null(date_indices)) {
        if (is.null(dates)) {
            stop("Provide dates when using date_indices")
        }

        selected_dates <- dates[date_indices, , drop = FALSE] |>
            dplyr::select(year, month) |>
            dplyr::distinct()
    }

    prepared_temperature_data <- temperature_data |>
        rowwise() |>
        mutate(
            LTA_maxt = get(paste0("maxt_m_", month)),
            LTA_mint = get(paste0("mint_m_", month)),
            LTA_meant = get(paste0("meant_m_", month)),
            y_maxt = maxt - LTA_maxt,
            y_mint = mint - LTA_mint,
            y_meant = meant - LTA_meant
        ) |>
        ungroup() |>
        group_by(year, month) |>
        mutate(t = cur_group_id()) |>
        ungroup()

    if (experiment_type == "train_test") {
        if (is.null(current_fold)) {
            stop("Need to give fold for train-test split")
        }

        prepared_temperature_data <- list(
            train = prepared_temperature_data |>
                filter(fold != current_fold),
            test = prepared_temperature_data |>
                filter(fold == current_fold)
        )

        if (!is.null(date_indices)) {
            prepared_temperature_data$train <-
                prepared_temperature_data$train |>
                semi_join(selected_dates, by = c("year", "month"))
            prepared_temperature_data$test <-
                prepared_temperature_data$test |>
                semi_join(selected_dates, by = c("year", "month"))
        }
    } else if (!is.null(date_indices)) {
        prepared_temperature_data <- prepared_temperature_data |>
            semi_join(selected_dates, by = c("year", "month"))
    }

    prepared_temperature_data
}


update_predictions <- function(
    temperature_data,
    y_hat_maxt,
    y_hat_mint,
    y_hat_meant,
    current_fold,
    dates = NULL,
    date_indices = NULL
) {
    prepared_temperature_data <- get_temperature_data_fold(
        temperature_data,
        current_fold = current_fold,
        dates = dates,
        date_indices = date_indices
    )

    test_data <- prepared_temperature_data$test |>
        mutate(
            predicted_maxt = y_hat_maxt + LTA_maxt,
            predicted_mint = y_hat_mint + LTA_mint,
            predicted_meant = y_hat_meant + LTA_meant
        )

    target_data <- temperature_data |>
        mutate(.row_id = row_number()) |>
        filter(fold == current_fold)

    if (!is.null(date_indices)) {
        selected_dates <- dates[date_indices, , drop = FALSE] |>
            dplyr::select(year, month) |>
            dplyr::distinct()

        target_data <- target_data |>
            semi_join(selected_dates, by = c("year", "month"))
    }

    target_rows <- target_data$.row_id

    if (length(target_rows) != nrow(test_data)) {
        stop("Prediction count does not match the selected test rows")
    }

    temperature_data$predicted_maxt[target_rows] <- test_data$predicted_maxt
    temperature_data$predicted_mint[target_rows] <- test_data$predicted_mint
    temperature_data$predicted_meant[target_rows] <- test_data$predicted_meant

    temperature_data
}


collect_metrics <- function(
    metrics_table,
    name,
    temperature_data
) {
    require(Metrics)

    rows <- list()
    elements <- c("mint", "maxt", "meant")
    element_names <- c(
        "Min Temperature",
        "Max Temperature",
        "Mean Temperature"
    )

    for (element_idx in seq_along(elements)) {
        element <- elements[element_idx]
        RMSEs <- c()
        MEs <- c()
        MAEs <- c()
        R2s <- c()
        ME10s <- c()

        for (current_fold in unique(temperature_data$fold)) {
            y <- temperature_data[
                temperature_data$fold == current_fold,
                element
            ]
            y_hat <- temperature_data[
                temperature_data$fold == current_fold,
                paste0("predicted_", element)
            ]

            RMSEs <- c(RMSEs, rmse(y_hat, y))
            MEs <- c(MEs, me(y_hat, y))
            MAEs <- c(MAEs, mae(y_hat, y))
            R2s <- c(R2s, R2(y_hat, y))
            ME10s <- c(
                ME10s,
                as.numeric(strsplit(ME10(y_hat, y), ",")[[1]])
            )
        }

        rows[[element_idx]] <- data.frame(
            Element = element_names[element_idx],
            Name = name,
            RMSE = mean(RMSEs),
            ME = mean(MEs),
            MAE = mean(MAEs),
            R2 = mean(R2s),
            ME10 = paste(
                sort(ME10s, decreasing = TRUE)[1:10],
                collapse = ", "
            )
        )
    }

    if (missing(metrics_table) || is.null(metrics_table)) {
        bind_rows(rows)
    } else {
        bind_rows(
            metrics_table,
            rows[[1]],
            rows[[2]],
            rows[[3]]
        )
    }
}

last_update <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

# save.image(file = "Data/Monthly_Temperature/train_test_ten_fold_2016-2025.RData")

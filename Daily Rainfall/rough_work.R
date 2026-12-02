
# %%

library(dplyr)

source("interpolation/MLE_kriging.R")
source("utilities/read_from_sol.R")
source("visualisation/base_grid_plot.R")

## Load starting data
load("Data/Daily_Rainfall/train_test_80_20_2016-2025.RData")

# %%

rainfall <- read.csv(
    "Data/Daily_Rainfall/daily_rain_ROI_NI_2016-2025.csv",
)

current_year <- 2025
current_month <- 1
current_day <- 1

rainfall_day <- rainfall |>
    filter(
        year == current_year,
        month == current_month,
        day == current_day
    ) |>
    left_join(station_LTAs_9120, by = "stno") |>
    left_join(station_geodata, by = "stno") |>
    mutate(
        LTA = .data[[paste0("m_", current_month)]],
        normalized_rain = rain / LTA,
        y = log1p(normalized_rain)
    ) |>
    filter(!duplicated(east))

COV_FUNCTION = "Exp"
FORMULA = y ~ east + north
INIT_PARS = c(0.001, 0.0001, 150)
LOWER = c(1e-8, 0, 10)
UPPER = c(0.5, 0.1, 1000)

y_hat <- MLE_kriging(
    rainfall_day,
    grid_geodata,
    rainfall_day[c("east", "north")],
    grid_geodata[c("east", "north")],

    cov_function = COV_FUNCTION,
    formula = FORMULA,
    init_pars = INIT_PARS,
    lower = LOWER, upper = UPPER
)$pred

plot_grid <- grid_geodata[c("east", "north")] |>
    mutate(rain = expm1(y_hat) * grid_LTAs_9120[paste0("m_", current_month)])

daily_rain_plot(
    plot_grid,
    rainfall_day,
    paste0(
        "../../Desktop/rain_",
        current_year,
        sprintf("%02d", current_month),
        sprintf("%02d", current_day), ".jpg"
    )
)

# %%

pub_rain <- read.csv("../../Desktop/IRL_DLY_RR_2024_grid.csv")

ROI_grid <- plot_grid |>
    left_join(pub_rain, by = c("east", "north")) |>
    filter(!is.na(.data[[paste0(
        "X", current_year,
        sprintf("%02d", current_month),
        sprintf("%02d", current_day))
    ]])) |>
    mutate(rain = .data[[paste0(
        "X", current_year,
        sprintf("%02d", current_month),
        sprintf("%02d", current_day))
    ]] / 10)

rainfall_day <- rainfall |>
    filter(
        year == current_year,
        month == current_month,
        day == current_day
    ) |>
    left_join(station_LTAs_9120, by = "stno") |>
    left_join(station_geodata, by = "stno") |>
    mutate(
        LTA = .data[[paste0("m_", current_month)]],
        normalized_rain = rain / LTA,
        y = log1p(normalized_rain)
    ) |>
    filter(!duplicated(east))


daily_rain_plot(
    ROI_grid,
    rainfall_day,
    paste0(
        "../../Desktop/pub_rain_",
        current_year,
        sprintf("%02d", current_month),
        sprintf("%02d", current_day), ".jpg"
    )
)

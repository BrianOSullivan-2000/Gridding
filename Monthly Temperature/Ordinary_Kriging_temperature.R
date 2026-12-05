
## Validation tests for monthly temperature grids ##
## Inverse Distance Weighting ##
## Simple method that uses weighted average based on inverse distance ##

# %%

library(dplyr)
source("interpolation/ordinary_kriging.R")

## Load starting data
load("Data/Monthly_Temperature/train_test_80_20_2016-2025.RData")

# %%

## Set up grid search for hyperparameters
cutoffs <- c(200000, 250000, 300000, 350000, 400000)
widths <- c(5000, 10000, 15000, 20000, 25000)
hyperparameters <- expand.grid(cutoff = cutoffs, width = widths)

for (hyperparameter_index in seq_len(nrow(hyperparameters))) {

    cutoff <- hyperparameters[hyperparameter_index, ]$cutoff
    width <- hyperparameters[hyperparameter_index, ]$width

    for (date_index in seq_len(nrow(dates))) {

        monthly_temperature_data <-
            get_monthly_temperature_data(
                temperature_data, dates, date_index
            )

        vgm_model <- "Sph"

        y_hat_maxt <-
            ordinary_kriging(
                monthly_temperature_data$train$y_maxt,
                monthly_temperature_data$train[c("east", "north")],
                monthly_temperature_data$test[c("east", "north")],

                cutoff = cutoff,
                width = width,
                flex_fit = TRUE,
                vgm_model = vgm_model,
                debug.level = 0
            )$var1.pred

        y_hat_mint <-
            ordinary_kriging(
                monthly_temperature_data$train$y_mint,
                monthly_temperature_data$train[c("east", "north")],
                monthly_temperature_data$test[c("east", "north")],

                cutoff = cutoff,
                width = width,
                flex_fit = TRUE,
                vgm_model = vgm_model,
                debug.level = 0
            )$var1.pred

        y_hat_meant <-
            ordinary_kriging(
                monthly_temperature_data$train$y_meant,
                monthly_temperature_data$train[c("east", "north")],
                monthly_temperature_data$test[c("east", "north")],

                cutoff = cutoff,
                width = width,
                flex_fit = TRUE,
                vgm_model = vgm_model,
                debug.level = 0
            )$var1.pred

        temperature_data <-
            update_monthly_predictions(
                temperature_data,
                y_hat_maxt,
                y_hat_mint,
                y_hat_meant,
                dates,
                date_index
            )
    }

    metrics_table <-
        collect_metrics(
            metrics_table,
            paste0("OK cutoff-", cutoff, " width-", width),
            temperature_data$test$maxt,
            temperature_data$test$predicted_maxt,
            temperature_data$test$mint,
            temperature_data$test$predicted_mint,
            temperature_data$test$meant,
            temperature_data$test$predicted_meant
        )

    print(hyperparameter_index)
}

# write.csv(
#     metrics_table,
#     paste0(
#         "Results/Monthly_Temperature/train_test_80_20_2016-2025/",
#         "OK_Sph_config.csv"
#     ),
#     row.names = FALSE
# )


# %%

## Set up grid search for hyperparameters
nmaxs <- c(8, 12, 15, 20, 50, Inf)

for (hyperparameter_index in seq_along(nmaxs)) {

    nmax <- nmaxs[hyperparameter_index]
    vgm_model <- "Sph"
    cutoff <- 400000
    width <- 20000

    for (date_index in seq_len(nrow(dates))) {

        monthly_temperature_data <-
            get_monthly_temperature_data(
                temperature_data, dates, date_index
            )

        vgm_model <- "Sph"

        y_hat_maxt <-
            ordinary_kriging(
                monthly_temperature_data$train$y_maxt,
                monthly_temperature_data$train[c("east", "north")],
                monthly_temperature_data$test[c("east", "north")],

                cutoff = cutoff,
                width = width,
                flex_fit = TRUE,
                vgm_model = vgm_model,
                debug.level = 0,

                nmax = nmax
            )$var1.pred

        y_hat_mint <-
            ordinary_kriging(
                monthly_temperature_data$train$y_mint,
                monthly_temperature_data$train[c("east", "north")],
                monthly_temperature_data$test[c("east", "north")],

                cutoff = cutoff,
                width = width,
                flex_fit = TRUE,
                vgm_model = vgm_model,
                debug.level = 0,

                nmax = nmax
            )$var1.pred

        y_hat_meant <-
            ordinary_kriging(
                monthly_temperature_data$train$y_meant,
                monthly_temperature_data$train[c("east", "north")],
                monthly_temperature_data$test[c("east", "north")],

                cutoff = cutoff,
                width = width,
                flex_fit = TRUE,
                vgm_model = vgm_model,
                debug.level = 0,

                nmax = nmax
            )$var1.pred

        temperature_data <-
            update_monthly_predictions(
                temperature_data,
                y_hat_maxt,
                y_hat_mint,
                y_hat_meant,
                dates,
                date_index
            )
    }

    metrics_table <-
        collect_metrics(
            metrics_table,
            paste0("OK nmax-", nmax),
            temperature_data$test$maxt,
            temperature_data$test$predicted_maxt,
            temperature_data$test$mint,
            temperature_data$test$predicted_mint,
            temperature_data$test$meant,
            temperature_data$test$predicted_meant
        )

    print(hyperparameter_index)
}

write.csv(
    metrics_table,
    paste0(
        "Results/Monthly_Temperature/train_test_80_20_2016-2025/",
        "OK_Sph_config_nmax.csv"
    ),
    row.names = FALSE
)

# %%

## Plot grids and check computation time

times <- c()

plot_grid <- grid_geodata[c("east", "north")]

for (date_index in seq_len(nrow(dates))) {

    st <- Sys.time()

    current_month <- dates[date_index, ]$month
    current_year <- dates[date_index, ]$year

    monthly_temperature_data <-
        get_monthly_temperature_data(
            temperature_data,
            dates,
            date_index,
            experiment_type = "all_data"
        )

    vgm_model <- "Sph"
    cutoff <- 350000
    width <- 25000
    nmax <- 20

    y_hat_maxt <-
        ordinary_kriging(
            monthly_temperature_data$y_maxt,
            monthly_temperature_data[c("east", "north")],
            grid_geodata[c("east", "north")],

            cutoff = cutoff,
            width = width,
            flex_fit = TRUE,
            vgm_model = vgm_model,
            nmax = nmax,
            debug.level = 0
        )$var1.pred

    y_hat_mint <-
        ordinary_kriging(
            monthly_temperature_data$y_mint,
            monthly_temperature_data[c("east", "north")],
            grid_geodata[c("east", "north")],

            cutoff = cutoff,
            width = width,
            flex_fit = TRUE,
            vgm_model = vgm_model,
            nmax = nmax,
            debug.level = 0
        )$var1.pred

    y_hat_meant <-
        ordinary_kriging(
            monthly_temperature_data$y_meant,
            monthly_temperature_data[c("east", "north")],
            grid_geodata[c("east", "north")],

            cutoff = cutoff,
            width = width,
            flex_fit = TRUE,
            vgm_model = vgm_model,
            nmax = nmax,
            debug.level = 0
        )$var1.pred

    grid_geodata$maxt <-
        y_hat_maxt + LTAs_max_9120[[paste0("m_", current_month)]]

    grid_geodata$mint <-
        y_hat_mint + LTAs_min_9120[[paste0("m_", current_month)]]

    grid_geodata$meant <-
        y_hat_meant + LTAs_mean_9120[[paste0("m_", current_month)]]

    monthly_temperature_plot(
        grid_geodata,
        monthly_temperature_data,
        plot_destination = paste0(
            "Figures/Monthly_Temperature/",
            "Ordinary_Kriging_Sph/Ordinary_Kriging_Sph_",
            current_year, "_",
            sprintf("%02d", current_month),
            ".jpg"
        )
    )

    et <- Sys.time()
    times <- c(times, et - st)

    print(
        paste0(
            date_index, "    ",
            sprintf("%02d", current_month), "-",
            current_year
        )
    )
}


print(
    paste(
        "Mean Time",
        mean(times)
    )
)

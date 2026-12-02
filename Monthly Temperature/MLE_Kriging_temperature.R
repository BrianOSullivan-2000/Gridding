
## Validation tests for monthly temperature grids ##

## Regression Kriging (MLE) ##

## Modelling temperature as a sum of a linear trend with geographic
## covariates + a smooth Gaussian process with spatial dependence

## Both components are fit as a joint model using maximum likelihood

# %%

library(dplyr)
source("interpolation/MLE_kriging.R")

## Load starting data
load("Data/Monthly_Temperature/train_test_80_20_2016-2025.RData")

# %%

## Regression Formulae

f_maxt <- as.formula(
    paste(
        "y_maxt ~",
        paste(
            "east", "north",
            "points5",
            "dist2c",
            # "aspect_10km_cos", "aspect_10km_sin",
            # "n5", "e5", "s5", "w5",
            # "ne5", "nw5", "se5", "sw5",
            sep = " + "
        )
    )
)

f_mint <- as.formula(
    paste(
        "y_mint ~",
        paste(
            "east", "north",
            "points5",
            "dist2c",
            # "aspect_10km_cos", "aspect_10km_sin",
            # "n5", "e5", "s5", "w5",
            # "ne5", "nw5", "se5", "sw5",
            sep = " + "
        )
    )
)

f_meant <- as.formula(
    paste(
        "y_meant ~",
        paste(
            "east", "north",
            "points5",
            "dist2c",
            # "aspect_10km_cos", "aspect_10km_sin",
            # "n5", "e5", "s5", "w5",
            # "ne5", "nw5", "se5", "sw5",
            sep = " + "
        )
    )
)

# %%

vgm_model <- "Sph"
INIT_PARS <- c(0.1, 0.05, 450)
LOWER <- c(0.02, 0, 50)
UPPER <- c(0.8, 0.2, 800)

for (date_index in seq_len(nrow(dates))) {

    monthly_temperature_data <-
        get_monthly_temperature_data(
            temperature_data, dates, date_index
        )

    y_hat_maxt <-
        MLE_kriging(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            cov_function = vgm_model,
            formula = f_maxt,

            init_pars = INIT_PARS,
            lower = LOWER,
            upper = UPPER
        )$pred

    y_hat_mint <-
        MLE_kriging(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            cov_function = vgm_model,
            formula = f_mint,

            init_pars = INIT_PARS,
            lower = LOWER,
            upper = UPPER
        )$pred

    y_hat_meant <-
        MLE_kriging(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            cov_function = vgm_model,
            formula = f_meant,

            init_pars = INIT_PARS,
            lower = LOWER,
            upper = UPPER
        )$pred

    temperature_data <-
        update_monthly_predictions(
            temperature_data,
            y_hat_maxt,
            y_hat_mint,
            y_hat_meant,
            dates,
            date_index
        )

    print(date_index)
}

metrics_table <-
    collect_metrics(
        metrics_table = NULL,
        paste0("MLE Kriging ", vgm_model),
        temperature_data$test$maxt,
        temperature_data$test$predicted_maxt,
        temperature_data$test$mint,
        temperature_data$test$predicted_mint,
        temperature_data$test$meant,
        temperature_data$test$predicted_meant
    )

write.csv(
    metrics_table,
    paste0(
        "Results/Monthly_Temperature/train_test_80_20_2016-2025/",
        "RK_", vgm_model, "_MLE.csv"
    ),
    row.names = FALSE
)


# %%

## Plot grids and check computation time

times <- c()

plot_grid <- grid_geodata[c("east", "north")]

vgm_model <- "Sph"
INIT_PARS <- c(0.1, 0.05, 450)
LOWER <- c(0.02, 0, 50)
UPPER <- c(0.8, 0.2, 800)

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

    y_hat_maxt <-
        MLE_kriging(
            monthly_temperature_data,
            grid_geodata,
            monthly_temperature_data[c("east", "north")],
            grid_geodata[c("east", "north")],

            cov_function = vgm_model,
            formula = f_maxt,

            init_pars = INIT_PARS,
            lower = LOWER,
            upper = UPPER
        )$pred

    y_hat_mint <-
        MLE_kriging(
            monthly_temperature_data,
            grid_geodata,
            monthly_temperature_data[c("east", "north")],
            grid_geodata[c("east", "north")],

            cov_function = vgm_model,
            formula = f_mint,

            init_pars = INIT_PARS,
            lower = LOWER,
            upper = UPPER
        )$pred

    y_hat_meant <-
        MLE_kriging(
            monthly_temperature_data,
            grid_geodata,
            monthly_temperature_data[c("east", "north")],
            grid_geodata[c("east", "north")],

            cov_function = vgm_model,
            formula = f_meant,

            init_pars = INIT_PARS,
            lower = LOWER,
            upper = UPPER
        )$pred

    plot_grid$maxt <-
        y_hat_maxt + LTAs_max_9120[[paste0("m_", current_month)]]

    plot_grid$mint <-
        y_hat_mint + LTAs_min_9120[[paste0("m_", current_month)]]

    plot_grid$meant <-
        y_hat_meant + LTAs_mean_9120[[paste0("m_", current_month)]]

    monthly_temperature_plot(
        plot_grid,
        monthly_temperature_data,
        plot_destination = paste0(
            "Figures/Monthly_Temperature/MLE_Kriging_", vgm_model,
            "/MLE_Kriging_", vgm_model, "_",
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

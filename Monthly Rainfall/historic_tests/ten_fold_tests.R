
## Validation tests for monthly rainfall grids ##
## Using the 80/20 split, I've established a collection
## of the best methods. Now we'll do a more thorough
## 10-fold CV to validate them fully

## I'm checking four
## Baseline
## IDW MLR
## Regression Kriging
## Likelihood-based kriging 

# %%

## Load starting data
load("Data/Monthly_Rainfall/train_test_ten_fold_1883-1940.RData")

# %%

## Set up a column matrix, where we will save all
## the results for each method

library(dplyr)

final_results <- rain_data |>
    dplyr::select(stno, year, month, rain, fold)

## Example test - monthly mean
monthly_means <- rain_data |>
    group_by(year, month) |>
    mutate(predicted_rain = mean(rain))

final_results <- bind_cols(
    final_results,
    data.frame(`Monthly Mean` = monthly_means$predicted_rain)
)

# %%

## Regression IDW using MLR for regression

source("interpolation/regression_IDW.R")
source("regression/MLR.R")

f <- y ~ east + north + points5

for (fold_idx in seq_along(unique(rain_data$fold))) {

    print(paste0("Starting Fold ", fold_idx))
    fold_time <- Sys.time()

    for (date_index in seq_len(nrow(dates))) {

        monthly_rain_data <-
            get_monthly_rain_data(
                rain_data,
                dates,
                date_index,
                current_fold = fold_idx
            )

        y_hat <-
            regression_IDW(
                monthly_rain_data$train,
                monthly_rain_data$test,
                monthly_rain_data$train[c("east", "north")],
                monthly_rain_data$test[c("east", "north")],

                regression_method = MLR,
                formula = f,

                idp = 1.5,
                nmax = 15
            )$var1.pred


        rain_data <-
            update_monthly_predictions(
                rain_data,
                y_hat,
                dates,
                date_index,
                current_fold = fold_idx
            )

        print(paste0(
            "Date index ", date_index, " completed"
        ))
    }

    print(paste0(
        "Fold ", fold_idx, " completed in ",
        Sys.time() - fold_time
    ))
}
dates[date_index, ]

metrics_table <-
    collect_metrics(
        metrics_table = NULL,
        "IDW",
        rain_data
    )

print(metrics_table)

write.csv(
    metrics_table,
    "Results/Monthly_Rainfall/ten_fold_1883-1940/IDW_MLR.csv",
    row.names = FALSE
)

final_results <- bind_cols(
    final_results,
    data.frame(`IDW MLR` = rain_data$predicted_rain)
)

# %%

## Regression Kriging using MLR

source("interpolation/regression_kriging.R")

f <- y ~ east + north + points5

for (fold_idx in seq_along(unique(rain_data$fold))) {

    print(paste0("Starting Fold ", fold_idx))
    fold_time <- Sys.time()

    for (date_index in seq_len(nrow(dates))) {

        monthly_rain_data <-
            get_monthly_rain_data(
                rain_data,
                dates,
                date_index,
                current_fold = fold_idx
            )

        y_hat <- tryCatch(
            {
                regression_kriging(
                    monthly_rain_data$train,
                    monthly_rain_data$test,
                    monthly_rain_data$train[c("east", "north")],
                    monthly_rain_data$test[c("east", "north")],
                    regression_method = MLR,
                    formula = f,
                    cutoff = 350000,
                    width = 15000,
                    nmax = 20,
                    flex_fit = TRUE,
                    vgm_model = "Exp",
                    debug.level = 0
                )$var1.pred
            },
            error = function(e) {
                message("First attempt failed: ", conditionMessage(e))
                message("Retrying with width = 20000")

                regression_kriging(
                    monthly_rain_data$train,
                    monthly_rain_data$test,
                    monthly_rain_data$train[c("east", "north")],
                    monthly_rain_data$test[c("east", "north")],
                    regression_method = MLR,
                    formula = f,
                    cutoff = 350000,
                    width = 20000,
                    nmax = 20,
                    flex_fit = TRUE,
                    vgm_model = "Exp",
                    debug.level = 0
                )$var1.pred
            }
        )

        rain_data <-
            update_monthly_predictions(
                rain_data,
                y_hat,
                dates,
                date_index,
                current_fold = fold_idx
            )

        print(paste0(
            "Date index ", date_index, " completed"
        ))
    }

    print(paste0(
        "Fold ", fold_idx, " completed in ",
        Sys.time() - fold_time
    ))
}

metrics_table <-
    collect_metrics(
        metrics_table = NULL,
        "Regression Kriging",
        rain_data
    )

print(metrics_table)

write.csv(
    metrics_table,
    "Results/Monthly_Rainfall/ten_fold_1883-1940/RK_Exp_MLR.csv",
    row.names = FALSE
)

final_results <- bind_cols(
    final_results,
    data.frame(`Regression Kriging MLR` = rain_data$predicted_rain)
)

# %%

## Likelihood-based Kriging (MLE)

source("interpolation/MLE_kriging.R")

f <- y ~ east + north + points5

for (fold_idx in seq_along(unique(rain_data$fold))) {

    print(paste0("Starting Fold ", fold_idx))
    fold_time <- Sys.time()

    for (date_index in seq_len(nrow(dates))) {

        monthly_rain_data <-
            get_monthly_rain_data(
                rain_data,
                dates,
                date_index,
                current_fold = fold_idx
            )

        y_hat <-
            MLE_kriging(
                monthly_rain_data$train |>
                    mutate(east = east / 1000, north = north / 1000),
                monthly_rain_data$test |>
                    mutate(east = east / 1000, north = north / 1000),
                monthly_rain_data$train[c("east", "north")],
                monthly_rain_data$test[c("east", "north")],

                cov_function = "Exp",

                formula = f,

                init_pars = c(0.001, 0.0001, 150),
                lower = c(1e-8, 0, 10),
                upper = c(0.05, 0.01, 500)
            )$pred

        rain_data <-
            update_monthly_predictions(
                rain_data,
                y_hat,
                dates,
                date_index,
                current_fold = fold_idx
            )

        print(paste0(
            "Date index ", date_index, " completed"
        ))
    }

    print(paste0(
        "Fold ", fold_idx, " completed in ",
        Sys.time() - fold_time
    ))
}


metrics_table <-
    collect_metrics(
        metrics_table = NULL,
        "Regression Kriging MLE",
        rain_data
    )

print(metrics_table)

write.csv(
    metrics_table,
    "Results/Monthly_Rainfall/ten_fold_1883-1940/MLE_Kriging.csv",
    row.names = FALSE
)

final_results <- bind_cols(
    final_results,
    data.frame(`MLE Kriging` = rain_data$predicted_rain)
)

# write.csv(
#     final_results,
#     "Results/Monthly_Rainfall/ten_fold_1883-1940/final_results.csv",
#     row.names = FALSE
# )


# %%

## Baseline method (prepare first)

## Regression model
full_formula <- Nrr ~ east + I(east^2) + north + I(north^2) + east * north +
    n5 + s5 + e5 + w5 + ne5 + se5 + sw5 + nw5 + elev +
    exp5k + exp10k + exp15k + exp20k + exp25k + dist2c


## Gridding function

compute_monthly_grid <- function(train_data, target_data) {

    require(sp)
    require(geoR)
    require(gstat)

    train_data <- train_data[!duplicated(train_data[c("east", "north")]), ]

    current_month <- train_data[1, ]$month

    # Fit regression model for different exposures to the sea
    exp_models <- list()
    exp_models[[1]] <- lm(
        update(
            full_formula, . ~ . - exp10k - exp15k - exp20k - exp25k
        ), train_data
    )
    exp_models[[2]] <- lm(
        update(
            full_formula, . ~ . - exp5k - exp15k - exp20k - exp25k
        ), train_data
    )
    exp_models[[3]] <- lm(
        update(
            full_formula, . ~ . - exp5k - exp10k - exp20k - exp25k
        ), train_data
    )
    exp_models[[4]] <- lm(
        update(
            full_formula, . ~ . - exp5k - exp10k - exp15k - exp25k
        ), train_data
    )
    exp_models[[5]] <- lm(
        update(
            full_formula, . ~ . - exp5k - exp10k - exp15k - exp20k
        ), train_data
    )

    # Apply stepwise regression to each formula
    exp_models <- lapply(exp_models, function(model) {
        model$call$data <- quote(train_data)
        step(model, trace = 0)
    })

    # Pick model that returns highest adjusted R-squared value
    adjrsqs <- lapply(exp_models, {
        function(x) summary(x)$adj.r.squared
    })
    coeff <- as.data.frame(exp_models[[which.max(adjrsqs)]]$coefficients)
    names(coeff) <- "Beta"

    # Add residuals to data
    train_data$residuals <-
        as.numeric(exp_models[[which.max(adjrsqs)]]$residuals)

    # Identify outliers (defined as 2.5 * standard deviation(residuals))
    outlier_idx <-
        train_data$residuals < (-2.5 * sd(train_data$residuals, na.rm = TRUE)) |
        train_data$residuals > (2.5 * sd(train_data$residuals, na.rm = TRUE))

    # Convert to spatial data for producing spatial variogram
    train_data_geo <- as.geodata(
        train_data,
        coords.col = which(names(train_data) %in% c("east", "north")),
        data.col = which(names(train_data) == "residuals")
    )
    train_data_no_outliers <- as.geodata(
        as.data.frame(train_data_geo)[!outlier_idx, ]
    )

    # Get empirical variogram of residuals
    widths <- c(0, 4000, 8000, seq(16000, 80000, by = 8000))

    # Fit a covariance function to the empirical variogram
    vgm_no_outliers <- variog(
        train_data_no_outliers,
        uvec = widths, message = 0
    )
    fit_vgm_no_outliers <- variofit(vgm_no_outliers, message = 0)

    # Occasionally geoR will fit a sill or range of zero
    # then just fit a nugget model
    if ((fit_vgm_no_outliers$cov.pars[1] < 1e-16) ||
            (fit_vgm_no_outliers$cov.pars[2] < 1e-16)) {
        # Using the fitted model, define a variogram in the gstat package
        gstat_vgm <- vgm(
            model = "Nug",
            psill = fit_vgm_no_outliers$cov.pars[1] +
                fit_vgm_no_outliers$nugget,
            range = 0
        )
    } else {
        # Using the fitted model, define a variogram in the gstat package
        gstat_vgm <- vgm(
            model = "Exp",
            psill = fit_vgm_no_outliers$cov.pars[1],
            nugget = 0, range = fit_vgm_no_outliers$cov.pars[2]
        )
    }

    # Convert data to sp dataframe for gstat
    train_data_sp <- train_data
    coordinates(train_data_sp) <- c("east", "north")

    # Do the same for the target data (either test set or grid)
    coordinates(target_data) <- c("east", "north")

    # Interpolate the residuals using kriging (20 nearest neighbours)
    grid_vals <- krige(
        residuals ~ 1, train_data_sp, target_data, gstat_vgm,
        nmax = 20, debug.level = 0
    )$var1.pred
    # Add the regression trend back to the interpolated residuals
    grid_vals <-
        predict(exp_models[[which.max(adjrsqs)]], target_data) +
        grid_vals

    # Reverse the effect of dividing by 1981-2010 LTAs
    grid_vals <- grid_vals * (target_data[[paste0("m_", current_month)]])

    grid_vals
}

# %%

for (fold_idx in seq_along(unique(rain_data$fold))) {

    print(paste0("Starting Fold ", fold_idx))
    fold_time <- Sys.time()

    for (date_index in seq_len(nrow(dates))) {

        monthly_rain_data <-
            get_monthly_rain_data(
                rain_data,
                dates,
                date_index,
                current_fold = fold_idx
            )
        monthly_rain_data$train <- monthly_rain_data$train |>
            mutate(Nrr = y)
            monthly_rain_data$test <- monthly_rain_data$test |>
            mutate(Nrr = y)

        y_hat <-
            compute_monthly_grid(
                train_data = monthly_rain_data$train,
                target_data = monthly_rain_data$test
            )

        rain_data <-
            update_monthly_predictions(
                rain_data,
                y_hat,
                dates,
                date_index,
                current_fold = fold_idx,
                baseline = TRUE
            )

        print(paste0(
            "Date index ", date_index, " completed"
        ))
    }

    print(paste0(
        "Fold ", fold_idx, " completed in ",
        Sys.time() - fold_time
    ))
}


metrics_table <-
    collect_metrics(
        metrics_table = NULL,
        "Baseline (Regression Kriging)",
        rain_data
    )

print(metrics_table)

# write.csv(
#     metrics_table,
#     "Results/Monthly_Rainfall/ten_fold_1883-1940/baseline.csv",
#     row.names = FALSE
# )

final_results <- bind_cols(
    final_results,
    data.frame(`Baseline` = rain_data$predicted_rain)
)

# write.csv(
#     final_results,
#     "Results/Monthly_Rainfall/ten_fold_1883-1940/final_results.csv",
#     row.names = FALSE
# )
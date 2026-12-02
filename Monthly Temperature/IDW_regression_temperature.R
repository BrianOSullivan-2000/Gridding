
## Validation tests for monthly temperature grids ##
## Inverse Distance Weighting with regression ##

## Step 1 is regression, fit trend to data based on geographic covariates ##
## Step 2 is interpolation, interpolate residuals using IDW ##

# %%

library(dplyr)
source("interpolation/regression_IDW.R")

## Load starting data
load("Data/Monthly_Temperature/train_test_80_20_2016-2025.RData")

# %%

## Regression Formulae

basic_terms <- c("east", "north")
safe_terms <- c("east", "north", "points5", "dist2c")
complex_terms <- c(
    "east", "north",
    "points5",
    "dist2c", "exp25k",
    "n5", "e5", "s5", "w5",
    "aspect_10km_cos", "aspect_10km_sin"
)
full_terms <- c(
    "east", "north",
    "points5",
    "dist2c", "exp5k", "exp10k", "exp15k",
    "exp20k", "exp25k",
    "n5", "e5", "s5", "w5",
    "ne5", "nw5", "se5", "sw5",
    "aspect_10km_cos", "aspect_10km_sin"
)
formulae_terms <- list(
    "Basic" = basic_terms,
    "Safe" = safe_terms,
    "Complex" = complex_terms,
    "Full" = full_terms
)

formulae_maxt <- lapply(
    formulae_terms,
    function(terms) {
        as.formula(
            paste(
                "y_maxt ~",
                paste(
                    terms,
                    collapse = " + "
                )
            )
        )
    }
)

formulae_mint <- lapply(
    formulae_terms,
    function(terms) {
        as.formula(
            paste(
                "y_mint ~",
                paste(
                    terms,
                    collapse = " + "
                )
            )
        )
    }
)

formulae_meant <- lapply(
    formulae_terms,
    function(terms) {
        as.formula(
            paste(
                "y_meant ~",
                paste(
                    terms,
                    collapse = " + "
                )
            )
        )
    }
)

## Regression Formula
f_maxt <- as.formula(
    paste(
        "y_maxt ~",
        paste(
            "east", "north",
            "points5",
            "dist2c",
            "exp25k",
            "aspect_10km_cos", "aspect_10km_sin",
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
            "exp25k",
            "aspect_10km_cos", "aspect_10km_sin",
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
            "exp25k",
            "aspect_10km_cos", "aspect_10km_sin",
            sep = " + "
        )
    )
)

# %%

## Stepwise Regression

source("regression/MLR.R")

idp <- 1.5
nmax <- 20

for (date_index in seq_len(nrow(dates))) {

    monthly_temperature_data <-
        get_monthly_temperature_data(
            temperature_data, dates, date_index
        )

    y_hat_maxt <-
        regression_IDW(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            regression_method = MLR,
            formula = f_maxt,

            idp = idp,
            nmax = nmax
        )$var1.pred

    y_hat_mint <-
        regression_IDW(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            regression_method = MLR,
            formula = f_mint,

            idp = 1,
            nmax = 15
        )$var1.pred

    y_hat_meant <-
        regression_IDW(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            regression_method = MLR,
            formula = f_meant,

            idp = idp,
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
        metrics_table = NULL,
        "IDW MLR",
        temperature_data$test$maxt,
        temperature_data$test$predicted_maxt,
        temperature_data$test$mint,
        temperature_data$test$predicted_mint,
        temperature_data$test$meant,
        temperature_data$test$predicted_meant
    )

print(metrics_table)

# write.csv(
#     metrics_table,
#     paste0(
#         "Results/Monthly_Temperature/train_test_80_20_2016-2025/",
#         "IDW_MLR_2.csv"
#     ),
#     row.names = FALSE
# )


# %%

# Elastic-net Regularization

source("regression/elastic-net.R")

idp <- 1.5
nmax <- 20

for (date_index in seq_len(nrow(dates))) {

    monthly_temperature_data <-
        get_monthly_temperature_data(
            temperature_data, dates, date_index
        )

    y_hat_maxt <-
        regression_IDW(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            regression_method = Elastic_Net,
            formula = f_maxt,

            idp = idp,
            nmax = nmax,
            alpha = 0.1
        )$var1.pred

    y_hat_mint <-
        regression_IDW(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            regression_method = Elastic_Net,
            formula = f_mint,

            idp = idp,
            nmax = nmax,
            alpha = 0.1
        )$var1.pred

    y_hat_meant <-
        regression_IDW(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            regression_method = Elastic_Net,
            formula = f_meant,

            idp = idp,
            nmax = nmax,
            alpha = 0.1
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
        metrics_table = NULL,
        "IDW ENET",
        temperature_data$test$maxt,
        temperature_data$test$predicted_maxt,
        temperature_data$test$mint,
        temperature_data$test$predicted_mint,
        temperature_data$test$meant,
        temperature_data$test$predicted_meant
    )

# write.csv(
#     metrics_table,
#     paste0(
#         "Results/Monthly_Temperature/train_test_80_20_2016-2025/",
#         "IDW_ENET.csv"
#     ),
#     row.names = FALSE
# )


# %%

# Generalised Least Squares

source("regression/GLS.R")

idp <- 1.5
nmax <- 20

for (date_index in seq_len(nrow(dates))) {

    monthly_temperature_data <-
        get_monthly_temperature_data(
            temperature_data, dates, date_index
        )

    y_hat_maxt <-
        regression_IDW(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            regression_method = GLS,
            formula = f_maxt,
            flex_fit = TRUE, flex_vgm = TRUE,
            idp = idp,
            nmax = nmax,

            vgm_model = "Sph"
        )$var1.pred

    y_hat_mint <-
        regression_IDW(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            regression_method = GLS,
            formula = f_mint,
            flex_fit = TRUE, flex_vgm = TRUE,
            idp = idp,
            nmax = nmax,

            vgm_model = "Sph"
        )$var1.pred

    y_hat_meant <-
        regression_IDW(
            monthly_temperature_data$train,
            monthly_temperature_data$test,
            monthly_temperature_data$train[c("east", "north")],
            monthly_temperature_data$test[c("east", "north")],

            regression_method = GLS,
            formula = f_meant,
            flex_fit = TRUE, flex_vgm = TRUE,
            idp = idp,
            nmax = nmax,

            vgm_model = "Sph"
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
        metrics_table = NULL,
        "IDW GLS",
        temperature_data$test$maxt,
        temperature_data$test$predicted_maxt,
        temperature_data$test$mint,
        temperature_data$test$predicted_mint,
        temperature_data$test$meant,
        temperature_data$test$predicted_meant
    )

# write.csv(
#     metrics_table,
#     paste0(
#         "Results/Monthly_Temperature/train_test_80_20_2016-2025/",
#         "IDW_GLS.csv"
#     ),
#     row.names = FALSE
# )

# %%

# Random Forests Grid Search

source("regression/random_forest.R")

options(ranger.num.threads = parallel::detectCores() - 1)
num_threads <- getOption("ranger.num.threads")
print(num_threads)

## Set up grid search for hyperparameters
idps <- c(1, 2)
nmaxs <- c(10, 15, 20)
mtrys <- c(3, 5, 8, 10)
min.node.sizes <- c(1, 2, 3)
formula_idx <- seq_along(formulae_maxt)
hyperparameters <- expand.grid(
    idp = idps,
    nmax = nmaxs,
    mtry = mtrys,
    min.node.size = min.node.sizes,
    formula_idx = formula_idx
)

for (hyperparameter_index in seq_len(nrow(hyperparameters))) {

    idp <- hyperparameters[hyperparameter_index, ]$idp
    nmax <- hyperparameters[hyperparameter_index, ]$nmax
    mtry <- hyperparameters[hyperparameter_index, ]$mtry
    min.node.size <- hyperparameters[hyperparameter_index, ]$min.node.size
    formula_idx <- hyperparameters[hyperparameter_index, ]$formula_idx

    if (
        mtry <
            length(
                attr(
                    terms(formulae_maxt[[formula_idx]]),
                    "term.labels"
                )
            )
    ) {

        for (date_index in seq_len(nrow(dates))) {
            monthly_temperature_data <-
                get_monthly_temperature_data(
                    temperature_data, dates, date_index
                )

            y_hat_maxt <-
                regression_IDW(
                    monthly_temperature_data$train,
                    monthly_temperature_data$test,
                    monthly_temperature_data$train[c("east", "north")],
                    monthly_temperature_data$test[c("east", "north")],
                    regression_method = Random_Forest,
                    formula = formulae_maxt[[formula_idx]],
                    mtry = mtry,
                    min.node.size = min.node.size,
                    idp = idp,
                    nmax = nmax
                )$var1.pred

            y_hat_mint <-
                regression_IDW(
                    monthly_temperature_data$train,
                    monthly_temperature_data$test,
                    monthly_temperature_data$train[c("east", "north")],
                    monthly_temperature_data$test[c("east", "north")],
                    regression_method = Random_Forest,
                    formula = formulae_mint[[formula_idx]],
                    mtry = mtry,
                    min.node.size = min.node.size,
                    idp = idp,
                    nmax = nmax
                )$var1.pred

            y_hat_meant <-
                regression_IDW(
                    monthly_temperature_data$train,
                    monthly_temperature_data$test,
                    monthly_temperature_data$train[c("east", "north")],
                    monthly_temperature_data$test[c("east", "north")],
                    regression_method = Random_Forest,
                    formula = formulae_meant[[formula_idx]],
                    mtry = mtry,
                    min.node.size = min.node.size,
                    idp = idp,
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
                paste0(
                    "IDW RF  ",
                    "idp-", idp,
                    " nmax-", nmax,
                    " mtry-", mtry,
                    " min.node.size-", min.node.size, " ",
                    c(
                        "basic", "safe", "complex", "full"
                    )[formula_idx]
                ),
                temperature_data$test$maxt,
                temperature_data$test$predicted_maxt,
                temperature_data$test$mint,
                temperature_data$test$predicted_mint,
                temperature_data$test$meant,
                temperature_data$test$predicted_meant
            )
    }

    print(hyperparameter_index)
}

write.csv(
    metrics_table,
    paste0(
        "Results/Monthly_Temperature/train_test_80_20_2016-2025/",
        "IDW_RF_config.csv"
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

    y_hat_maxt <-
        regression_IDW(
            monthly_temperature_data,
            grid_geodata,
            monthly_temperature_data[c("east", "north")],
            grid_geodata[c("east", "north")],

            regression_method = MLR,
            formula = f_maxt,

            idp = 1,
            nmax = 15
        )$var1.pred

    y_hat_mint <-
        regression_IDW(
            monthly_temperature_data,
            grid_geodata,
            monthly_temperature_data[c("east", "north")],
            grid_geodata[c("east", "north")],

            regression_method = MLR,
            formula = f_mint,

            idp = 1,
            nmax = 15
        )$var1.pred

    y_hat_meant <-
        regression_IDW(
            monthly_temperature_data,
            grid_geodata,
            monthly_temperature_data[c("east", "north")],
            grid_geodata[c("east", "north")],

            regression_method = MLR,
            formula = f_meant,

            idp = 1,
            nmax = 15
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
            "Figures/Monthly_Temperature/IDW_MLR/",
            "IDW_MLR_",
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

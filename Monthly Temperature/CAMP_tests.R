
## Validation tests for monthly temperature grids ##

## Testing climate and synop stations against CAMP
## When we have less stations, are we overfitting?

# %%

## Main thing I want to check is points5 and dist2c
## can we still include them

library(dplyr)
source("interpolation/MLE_kriging.R")
load("Data/Monthly_Temperature/CAMP_train_test_2025-2026.RData")

# %%

## Regression Formulae

formula_predictors <- list(
    east_north = c("east", "north"),
    east_north_points5 = c("east", "north", "points5"),
    east_north_dist2c = c("east", "north", "dist2c"),
    east_north_points5_dist2c = c("east", "north", "points5", "dist2c")
)

make_formulas <- function(response) {
    formula_env <- parent.frame()
    lapply(
        formula_predictors,
        reformulate,
        response = response,
        env = formula_env
    )
}

f_maxt <- make_formulas("y_maxt")
f_mint <- make_formulas("y_mint")
f_meant <- make_formulas("y_meant")

# %%

vgm_model <- "Sph"
INIT_PARS <- c(0.1, 0.05, 450)
LOWER <- c(0.02, 0, 50)
UPPER <- c(0.8, 0.2, 800)
metrics_table <- NULL

for (formula_type in names(formula_predictors)) {

    formulas <- list(
        maxt = f_maxt[[formula_type]],
        mint = f_mint[[formula_type]],
        meant = f_meant[[formula_type]]
    )
    formula_temperature_data <- temperature_data

    for (date_index in seq_len(nrow(dates))) {

        monthly_temperature_data <-
            get_monthly_temperature_data(
                formula_temperature_data, dates, date_index
            )

        train_coordinates <-
            monthly_temperature_data$train[c("east", "north")]
        test_coordinates <-
            monthly_temperature_data$test[c("east", "north")]

        predictions <- lapply(
            formulas,
            function(model_formula) {
                MLE_kriging(
                    monthly_temperature_data$train,
                    monthly_temperature_data$test,
                    train_coordinates,
                    test_coordinates,
                    cov_function = vgm_model,
                    formula = model_formula,
                    init_pars = INIT_PARS,
                    lower = LOWER,
                    upper = UPPER
                )$pred
            }
        )

        formula_temperature_data <-
            update_monthly_predictions(
                formula_temperature_data,
                predictions$maxt,
                predictions$mint,
                predictions$meant,
                dates,
                date_index
            )
    }

    metrics_table <- collect_metrics(
        metrics_table,
        paste("MLE Kriging", vgm_model, formula_type),
        formula_temperature_data$test$maxt,
        formula_temperature_data$test$predicted_maxt,
        formula_temperature_data$test$mint,
        formula_temperature_data$test$predicted_mint,
        formula_temperature_data$test$meant,
        formula_temperature_data$test$predicted_meant
    )
}

write.csv(
    metrics_table,
    paste0(
        "Results/Monthly_Temperature/CAMP_train_test_2025-2026/",
        "RK_", vgm_model, "_MLE.csv"
    ),
    row.names = FALSE
)

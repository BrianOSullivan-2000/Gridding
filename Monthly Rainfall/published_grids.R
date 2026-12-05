
## Making plots of our published grids

## Note - I don't want to have these saved on my laptop, so if you want to
## recreate these grids, you'll have to download the data from
## https://www.met.ie/monthly-rainfall-and-temperature-grids/

# %%

load("Data/Monthly_Rainfall/train_test_80_20_2016-2025.RData")

monthly_rain_plot
years <- 2016:2025

for (year in years) {
  
    rain <- read.csv(paste0(
      "../../Downloads/rr_mon_grid_",
      year, ".csv"
    )) 
    
    for (month in 1:12){
        
        rain$rain <-
            rain[paste0("X", year, sprintf("%02d", month))]
        
        base_grid_plot(
          rain,
          island_outline,
          response = "rain",
          breaks = c(
            0, 20, 50, 100, 150, 200, 250, 300, 400, 500, 600, 800
          ),
          grid_size = 0.02,
          bias = 0.5,
          plot_destination = paste0(
            "Figures/Monthly_Rainfall/",
            "Published_Grids/Published_Grids_",
            year, "_",
            sprintf("%02d", month),
            ".jpg"
          )
        )
    }
}

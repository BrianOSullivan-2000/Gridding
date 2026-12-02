source("utilities/read_from_reaserve.R")

requests <- data.frame(
	var = "instant_uv_sfc_10",
	lead_time = "24",
	year = c("2024", "2025"),
	month = "11",
	day = "01",
	hour = "00",
	lat_min = 51,
	lat_max = 56,
	lon_min = 5,
	lon_max = 11,
	stringsAsFactors = FALSE
)

st <- Sys.time()
forecast <- read_from_reaserve(requests = requests)
print(st - Sys.time())

stopifnot(
	is.data.frame(data),
	nrow(data) > 0,
	all(c("Latitude", "Longitude") %in% names(data)),
	all(is.finite(data$Latitude)),
	all(is.finite(data$Longitude)),
	all(data$Latitude >= requests$lat_min & data$Latitude <= requests$lat_max),
	all(data$Longitude >= requests$lon_min & data$Longitude <= requests$lon_max)
)

cat("Remote bounding-box filter test passed. Grid points:", nrow(data), "\n")
cat("Latitude range:", paste(range(data$Latitude), collapse = " to "), "\n")
cat("Longitude range:", paste(range(data$Longitude), collapse = " to "), "\n")

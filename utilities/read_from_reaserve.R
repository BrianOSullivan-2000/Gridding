
################################################################################

## Run commands in BASH to load NWP data from reaserve ##

################################################################################

read_from_reaserve <- function(var = "instant_uv_sfc_10", lead_time = "24",
                               year = "2024", month = "11",
                               day = "01", hour = "00",
                               username = Sys.getenv("REASERVE_USERNAME"),
                               password = Sys.getenv("REASERVE_PASSWORD"),
                               no_pwd = FALSE, remote_path = NA,
                               requests = NULL, lat_min = NA, lat_max = NA,
                               lon_min = NA, lon_max = NA) {

    # var                   -variable of interest. I'm not fully sure about the
    #                       naming convention, but I found this link:
    # www.dmi.dk/friedata/dokumentation/data/forecast-data-weather-model-harmonie
    #                       Note that I have not confirmed these are correct

    # year/month/day/hour   -specified time for model output
    # lead_time             -lead time for the forecast
    #                       (i.e. how far into future)
    # username              -username for reaserve account
    # password              -password for reaserve account

    # no_pwd
    # I have my password saved as a local variable on my laptop (in .Renviron)
    # so I don't have to enter it every time. If you set no_pwd to zero,
    # you'll get prompted to enter a password every time you call this function

    # remote_path           -if the templating with default arguments
    #                       doesn't get you the filepath you want,
    #                       you can do it manually
    # requests              -optional data frame with one request per row.
    #                       Columns can be var, lead_time, year, month, day,
    #                       hour, remote_path, lat_min, lat_max, lon_min, and
    #                       lon_max. Missing columns use the corresponding
    #                       arguments above. Provide all four bounds to crop.
    # lat_min/lat_max       -latitude bounds for an optional remote subset
    # lon_min/lon_max       -west/east longitude bounds for an optional subset

    require(ssh)
    require(jsonlite)

    request_fields <- c(
        "var", "lead_time", "year", "month", "day", "hour", "remote_path",
        "lat_min", "lat_max", "lon_min", "lon_max"
    )
    defaults <- list(
        var = var, lead_time = lead_time, year = year, month = month,
        day = day, hour = hour, remote_path = remote_path,
        lat_min = lat_min, lat_max = lat_max,
        lon_min = lon_min, lon_max = lon_max
    )

    if (is.null(requests)) {
        requests <- as.data.frame(
            lapply(defaults, identity), stringsAsFactors = FALSE
        )
        single_request <- TRUE
    } else {
        if (!is.data.frame(requests) || nrow(requests) == 0) {
            stop("requests must be a non-empty data frame")
        }
        unknown_fields <- setdiff(names(requests), request_fields)
        if (length(unknown_fields) > 0) {
            stop("Unknown request column(s): ", paste(unknown_fields, collapse = ", "))
        }
        single_request <- FALSE
    }

    request_values <- lapply(request_fields, function(field) {
        if (field %in% names(requests)) {
            requests[[field]]
        } else {
            if (length(defaults[[field]]) != 1) {
                stop("Argument '", field, "' must have length 1 when omitted from requests")
            }
            rep(defaults[[field]], nrow(requests))
        }
    })
    names(request_values) <- request_fields

    ## ssh into server
    if (no_pwd) {
        session <- ssh_connect(paste0(username, "@reaserve"))
    } else {
        session <- ssh_connect(
            paste0(username, "@reaserve"),
            passwd = password
        )
    }
    on.exit(ssh_disconnect(session), add = TRUE)

    results <- vector("list", nrow(requests))
    for (i in seq_len(nrow(requests))) {
        request <- lapply(request_values, function(values) values[[i]])
        names(request) <- request_fields
        request <- lapply(request, function(value) {
            if (length(value) == 0 || is.na(value)) NA_character_ else as.character(value)
        })

        bounds <- unlist(request[c("lat_min", "lat_max", "lon_min", "lon_max")])
        has_bounds <- !is.na(bounds)
        if (any(has_bounds) && !all(has_bounds)) {
            stop("Specify all four bounds: lat_min, lat_max, lon_min, and lon_max")
        }
        if (all(has_bounds)) {
            bounds <- suppressWarnings(as.numeric(bounds))
            if (anyNA(bounds) || any(!is.finite(bounds)) ||
                bounds[1] < -90 || bounds[2] > 90 || bounds[1] >= bounds[2] ||
                bounds[3] >= bounds[4]) {
                stop("Bounds must be finite, ordered, and within latitude -90 to 90")
            }
        }

        # Use the standard path template unless this request specifies a path.
        request_path <- request$remote_path
        if (is.na(request_path)) {
            request_path <- paste0(
                "../../nfs/archive/prod/archive/Harmonie/UWCW_DINIeps/",
                request$year, "/", request$month, "/", request$day, "/",
                request$hour, "/mbr000/fc", request$year, request$month,
                request$day, request$hour, "00_", request$lead_time, "_",
                request$var, "_geo_39.639_334.553_1909x1609x2000m.grib2"
            )
        }

        res <- ssh_exec_internal(
            session, paste("grib_ls -j", shQuote(request_path))
        )
        layers <- fromJSON(rawToChar(res$stdout))[[1]]$shortName
        data <- NULL

        for (n in seq_along(layers)) {
            remote_temp <- paste0("temp_data_", i, "_", n, ".csv")
            local_temp <- remote_temp
            awk_filter <- if (all(has_bounds)) {
                paste0(
                    "awk -v lat_min=", format(bounds[1], scientific = FALSE, trim = TRUE),
                    " -v lat_max=", format(bounds[2], scientific = FALSE, trim = TRUE),
                    " -v lon_min=", format(bounds[3], scientific = FALSE, trim = TRUE),
                    " -v lon_max=", format(bounds[4], scientific = FALSE, trim = TRUE),
                    " 'NR == 1 { print $1 \",\" $2 \",\" $3; next } ",
                    "{ lat = $1 + 0; lon = $2 + 0; ",
                    "while (lon > 180) lon -= 360; ",
                    "while (lon < -180) lon += 360; ",
                    "if (lat >= (lat_min + 0) && lat <= (lat_max + 0) && ",
                    "lon >= (lon_min + 0) && lon <= (lon_max + 0)) ",
                    "print lat \",\" lon \",\" $3 }'"
                )
            } else {
                "awk '{print $1\",\"$2\",\"$3}'"
            }
            cmd <- paste0(
                "grib_get_data -w shortName=", shQuote(layers[n]), " ",
                shQuote(request_path), " | ", awk_filter, " > ",
                shQuote(remote_temp)
            )

            ssh_exec_wait(session, cmd)
            scp_download(session, remote_temp, to = ".", verbose = FALSE)

            temp_data <- read.csv(local_temp)
            if (n == 1) {
                data <- temp_data[c("Latitude", "Longitude")]
            }
            data[layers[n]] <- temp_data$Value

            ssh_exec_wait(session, paste("rm -f", shQuote(remote_temp)))
            file.remove(local_temp)
        }
        results[[i]] <- data
    }

    if (single_request) results[[1]] else results
}

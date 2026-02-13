#' Automatic Southern Ocean map
#'
#' Given point locations (or a spatial object), automatically determine an
#' appropriate projection and extent, then create a map.
#'
#' The projection selection can delegate to the `gproj` package if installed,
#' or falls back to an internal family-based builder.
#'
#' @param x longitude vector, data.frame, matrix, sf, or terra object
#' @param y latitude vector (or NULL if x is an object)
#' @param centre_lon numeric: optional centre longitude
#' @param centre_lat numeric: optional centre latitude
#' @param target character: projection family ("stere", "laea", "lcc", etc.)
#'   or a full PROJ/WKT string
#' @param bathy logical: plot bathymetry?
#' @param land logical: plot coastline?
#' @param land_col character: coastline colour
#' @param ice logical: plot ice features?
#' @param ice_col character: ice colour
#' @param graticule logical: add graticule?
#' @param expand numeric: fraction to expand extent (default 0.05)
#' @param dim integer length 2: bathymetry dimensions
#' @param input_points logical: add input points to map?
#' @param input_lines logical: add input lines to map?
#' @param contours logical: add bathymetric contours?
#' @param levels numeric: contour levels
#' @param ... additional graphical parameters
#'
#' @return An object of class "somap_auto". Print or plot to display.
#' @export
#'
#' @examples
#' \dontrun{
#'   somap_auto(c(0, 50), c(-70, -50))
#'   somap_auto(runif(10, 130, 200), runif(10, -80, -10))
#' }
somap_auto <- function(x, y = NULL,
                       centre_lon = NULL, centre_lat = NULL,
                       target = "stere",
                       bathy = TRUE, land = TRUE, land_col = "black",
                       ice = TRUE, ice_col = "black",
                       graticule = TRUE, expand = 0.05,
                       dim = c(512L, 512L),
                       input_points = TRUE, input_lines = TRUE,
                       contours = FALSE, levels = c(-500, -1000, -2000),
                       ...) {

  ## ---- resolve input data ----
  if (missing(x) && is.null(y)) {
    ## demo mode: random SO points
    x <- runif(25, 0, 360)
    y <- runif(25, -80, -45)
  }
  if (is.null(y) && is.data.frame(x) && !inherits(x, c("sf", "sfc"))) {
    y <- x[[2]]; x <- x[[1]]
  }
  if (is.null(y) && is.matrix(x)) {
    y <- x[, 2]; x <- x[, 1]
  }

  xy_lonlat <- NULL
  src_crs <- "OGC:CRS84"

  if (is.numeric(x) && is.numeric(y)) {
    xy_lonlat <- cbind(x, y)
    ## find centre from data
    mp <- mid_point(xy_lonlat)
    if (is.null(centre_lon)) centre_lon <- mp[1]
    if (is.null(centre_lat)) centre_lat <- mp[2]
  } else if (inherits(x, c("sf", "sfc"))) {
    bb <- sf::st_bbox(sf::st_transform(x, "OGC:CRS84"))
    if (is.null(centre_lon)) centre_lon <- (bb["xmin"] + bb["xmax"]) / 2
    if (is.null(centre_lat)) centre_lat <- (bb["ymin"] + bb["ymax"]) / 2
    src_crs <- sf::st_crs(x)$proj4string
  } else if (inherits(x, "SpatRaster")) {
    bb <- as.vector(terra::ext(terra::project(terra::rast(terra::ext(x), crs = terra::crs(x)), "OGC:CRS84")))
    if (is.null(centre_lon)) centre_lon <- (bb[1] + bb[2]) / 2
    if (is.null(centre_lat)) centre_lat <- (bb[3] + bb[4]) / 2
    src_crs <- terra::crs(x)
  }

  ## ---- build projection ----
  if (nchar(target) > 10 && grepl("proj|EPSG|epsg", target)) {
    ## looks like a full CRS string, use as-is
    tgt_crs <- target
  } else {
    ## it's a family name, build a PROJ string
    ## try gproj if available
    if (requireNamespace("gproj", quietly = TRUE)) {
      tgt_crs <- gproj::gproj(centre_lon, centre_lat, family = target)
    } else {
      tgt_crs <- family_proj(target, centre_lon, centre_lat)
    }
  }

  ## ---- project input points ----
  xy_proj <- NULL
  if (!is.null(xy_lonlat)) {
    xy_proj <- reproj::reproj(xy_lonlat, target = tgt_crs, source = "OGC:CRS84")[, 1:2]
  }

  ## ---- compute target extent ----
  if (!is.null(xy_proj)) {
    xr <- range(xy_proj[, 1], na.rm = TRUE)
    yr <- range(xy_proj[, 2], na.rm = TRUE)
    if (abs(expand) > 0) {
      xr <- xr + c(-1, 1) * expand * diff(xr)
      yr <- yr + c(-1, 1) * expand * diff(yr)
    }
  } else if (inherits(x, c("sf", "sfc"))) {
    bb <- sf::st_bbox(sf::st_transform(x, tgt_crs))
    xr <- c(bb["xmin"], bb["xmax"])
    yr <- c(bb["ymin"], bb["ymax"])
  } else if (inherits(x, "SpatRaster")) {
    e <- terra::ext(terra::project(x, tgt_crs))
    xr <- c(e[1], e[2])
    yr <- c(e[3], e[4])
  } else {
    stop("Cannot determine extent from input")
  }

  extent <- c(xr[1], xr[2], yr[1], yr[2])

  ## ---- fetch bathymetry ----
  bathy_rast <- NULL
  if (isTRUE(bathy)) {
    bathy_rast <- tryCatch(
      sodata::so_bathymetry(extent = extent, dimension = dim, projection = tgt_crs),
      error = function(e) {
        warning("Could not fetch bathymetry: ", e$message)
        NULL
      }
    )
  }

  ## ---- colour palette ----
  bluepal <- grDevices::colorRampPalette(
    c("#54A3D1", "#60B3EB", "#78C8F0", "#98D1F5", "#B5DCFF",
      "#BDE1F0", "#CDEBFA", "#D6EFFF", "#EBFAFF",
      "grey92", "grey94", "grey96", "white")
  )(45)

  ## ---- build output ----
  out <- list(
    projection = tgt_crs,
    extent = extent,
    plot_sequence = character()
  )

  ## init
  out$init <- SO_plotter(
    plotfun = function(ext, crs) {
      plot.new()
      plot.window(xlim = ext[1:2], ylim = ext[3:4], xaxs = "i", yaxs = "i", asp = 1)
    },
    plotargs = list(ext = extent, crs = tgt_crs)
  )
  out$plot_sequence <- "init"

  ## bathy
  if (!is.null(bathy_rast)) {
    out$bathy <- SO_plotter(
      plotfun = function(x, col) {
        terra::image(x, add = TRUE, col = col, axes = FALSE)
      },
      plotargs = list(x = bathy_rast, col = bluepal)
    )
    out$plot_sequence <- c(out$plot_sequence, "bathy")
  }

  ## contours
  if (contours && !is.null(bathy_rast)) {
    out$contours <- SO_plotter(
      plotfun = function(x, levels, col) terra::contour(x, levels = levels, col = col, add = TRUE),
      plotargs = list(x = bathy_rast, levels = levels, col = "black")
    )
    out$plot_sequence <- c(out$plot_sequence, "contours")
  }

  ## coastline
  if (land) {
    coast <- tryCatch({
      c <- sf::st_transform(sodata::continent, tgt_crs)
      c <- sf::st_make_valid(c)
      sf::st_crop(c, xmin = extent[1], xmax = extent[2],
                  ymin = extent[3], ymax = extent[4])
    }, error = function(e) NULL)

    if (!is.null(coast) && nrow(coast) > 0) {
      out$coastline <- SO_plotter(
        plotfun = function(x, border) plot(sf::st_geometry(x), col = NA, border = border, add = TRUE),
        plotargs = list(x = coast, border = land_col)
      )
      out$plot_sequence <- c(out$plot_sequence, "coastline")
    }
  }

  ## ice
  if (ice) {
    icedat <- tryCatch({
      i <- sf::st_transform(sodata::ant_coast_ice, tgt_crs)
      i <- sf::st_make_valid(i)
      sf::st_crop(i, xmin = extent[1], xmax = extent[2],
                  ymin = extent[3], ymax = extent[4])
    }, error = function(e) NULL)

    if (!is.null(icedat) && nrow(icedat) > 0) {
      out$ice <- SO_plotter(
        plotfun = function(x, border) plot(sf::st_geometry(x), col = NA, border = border, add = TRUE),
        plotargs = list(x = icedat, border = ice_col)
      )
      out$plot_sequence <- c(out$plot_sequence, "ice")
    }
  }

  ## input points
  if (input_points && !is.null(xy_proj)) {
    out$points <- SO_plotter(
      plotfun = function(x, ...) points(x, ...),
      plotargs = c(list(x = xy_proj, pch = 19, col = 2, cex = 1), list(...))
    )
    out$plot_sequence <- c(out$plot_sequence, "points")
  }

  ## input lines
  if (input_lines && !is.null(xy_proj)) {
    out$lines <- SO_plotter(
      plotfun = function(x, ...) lines(x, ...),
      plotargs = c(list(x = xy_proj), list(...))
    )
    out$plot_sequence <- c(out$plot_sequence, "lines")
  }

  ## graticule
  if (graticule) {
    g <- tryCatch(
      so_graticule(target_ext = extent, crs = tgt_crs),
      error = function(e) NULL
    )
    if (!is.null(g) && nrow(g) > 0) {
      out$graticule <- SO_plotter(
        plotfun = function(x) plot(sf::st_geometry(x), col = "grey", add = TRUE),
        plotargs = list(x = g)
      )
      out$plot_sequence <- c(out$plot_sequence, "graticule")
    }
  }

  structure(out, class = "somap_auto")
}


#' @method plot somap_auto
#' @export
plot.somap_auto <- function(x, y, ...) print(x, ...)

#' @method print somap_auto
#' @export
print.somap_auto <- function(x, ...) {
  opar <- par(no.readonly = TRUE)
  socrs(x$projection)
  plot_all(x)
  graphics::clip(x$extent[1], x$extent[2], x$extent[3], x$extent[4])
  invisible(x)
}


## ---- internal helpers ----

#' Geodesic midpoint of lon/lat coordinates
#' @noRd
mid_point <- function(p) {
  gc <- "+proj=geocent +datum=WGS84"
  lc <- "OGC:CRS84"
  gp <- reproj::reproj(p, target = gc, source = lc)
  mp <- colMeans(gp[, 1:3, drop = FALSE], na.rm = TRUE)
  reproj::reproj(matrix(mp, 1L), target = lc, source = gc)[1L, 1:2]
}

#' Build PROJ string from family + centre
#'
#' Fallback when gproj is not installed.
#' @noRd
family_proj <- function(family = "stere", clon = 0, clat = 0,
                        true_scale = NULL, secant_range = NULL) {
  ts <- ""
  secant <- ""
  if (family %in% c("aea", "lcc")) {
    if (is.null(secant_range)) secant_range <- clat + c(-10, 10)
    secant_range <- pmax(pmin(secant_range, 90), -90)
    secant <- sprintf(" +lat_1=%s +lat_2=%s", secant_range[1], secant_range[2])
  }
  if (!is.null(true_scale)) ts <- sprintf(" +lat_ts=%s", true_scale)
  if (is.null(true_scale) && family == "stere") {
    ts <- sprintf(" +lat_ts=%s", -71 * sign(clat))
  }
  sprintf("+proj=%s +lon_0=%s +lat_0=%s%s%s +datum=WGS84",
          family, clon, clat, ts, secant)
}

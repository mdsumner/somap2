#' Southern Ocean Map
#'
#' Create a round Southern Ocean map with optional bathymetry, coastline,
#' ice features, ocean fronts, and management layers.
#'
#' This is the modernized successor to `SOmap::SOmap()`, using `terra` and `sf`
#' instead of `raster` and `sp`.
#'
#' @param trim numeric: latitude to trim the map to. Default -45.
#' @param bathy_legend logical or "space": if TRUE, show bathymetry legend.
#'   If "space", leave room but don't draw. If FALSE, no legend space.
#' @param border logical: if TRUE, draw longitude border ring.
#' @param border_col character length 2: alternating border colours.
#' @param border_width numeric: border thickness in degrees latitude.
#' @param graticules logical: if TRUE, draw graticule grid.
#' @param graticules_col character: colour for graticule lines.
#' @param land logical: if TRUE, plot coastline.
#' @param land_col character: coastline colour.
#' @param ice logical: if TRUE, plot ice features.
#' @param ice_col character: ice feature colour.
#' @param fronts logical or character: if TRUE or "orsi", plot Orsi fronts.
#'   If "park", plot Park & Durand 2019 fronts.
#' @param fronts_col character: front colours.
#' @param straight logical: if TRUE, leave space for a straight (non-circular) legend.
#' @param crs character: map projection. Default `sodata::so_crs()`.
#' @param bathy_dim integer length 2: bathymetry raster dimensions.
#'
#' @return An object of class "somap". Printing or plotting displays the map.
#' @export
#'
#' @examples
#' \dontrun{
#'   somap(trim = -45, graticules = TRUE)
#'   somap(trim = -55, fronts = TRUE, land_col = "grey40")
#' }
somap <- function(trim = -45,
                  bathy_legend = TRUE,
                  border = TRUE,
                  border_col = c("white", "black"),
                  border_width = 2,
                  graticules = FALSE,
                  graticules_col = "grey70",
                  land = TRUE,
                  land_col = "black",
                  ice = TRUE,
                  ice_col = "black",
                  fronts = FALSE,
                  fronts_col = c("hotpink", "orchid", "plum"),
                  straight = FALSE,
                  crs = sodata::so_crs(),
                  bathy_dim = c(512L, 512L)) {

  ## ---- resolve legend options ----
  if (is.null(bathy_legend)) bathy_legend <- "space"
  if (is.character(bathy_legend)) {
    bathy_legend <- match.arg(tolower(bathy_legend), "space")
    legend_space <- TRUE
    plot_legend <- FALSE
  } else if (is.logical(bathy_legend) && !is.na(bathy_legend)) {
    legend_space <- plot_legend <- bathy_legend
  } else {
    stop("bathy_legend should be TRUE, FALSE, NULL, or 'space'")
  }

  ## ---- resolve fronts ----
  if (is.character(fronts)) {
    fronts <- match.arg(tolower(fronts), c("park", "orsi"))
  } else if (!is.logical(fronts) || is.na(fronts)) {
    stop("'fronts' should be TRUE, FALSE, 'Park', or 'Orsi'")
  }

  ## ---- circular buffer for clipping ----
  buf <- sodata::so_buf(trim + border_width, crs = crs)

  ## ---- bathymetry extent ----
  ## extra latitude for legend space
  bathy_trim <- if (legend_space) trim + border_width + 11 else trim + border_width
  bathy_buf <- sodata::so_buf(bathy_trim, crs = crs)
  bathy_ext_sf <- sf::st_bbox(bathy_buf)
  bathy_ext <- c(bathy_ext_sf["xmin"], bathy_ext_sf["xmax"],
                 bathy_ext_sf["ymin"], bathy_ext_sf["ymax"])

  ## ---- fetch bathymetry ----
  bathy_rast <- sodata::so_bathymetry(
    extent = bathy_ext, dimension = bathy_dim, projection = crs
  )

  ## ---- colour palette ----
  ramp <- grDevices::colorRampPalette(
    c("#54A3D1", "#60B3EB", "#78C8F0", "#98D1F5", "#B5DCFF",
      "#BDE1F0", "#CDEBFA", "#D6EFFF", "#EBFAFF",
      "grey99", "grey90", "grey92", "grey94", "grey96", "white")
  )
  bluepal <- ramp(100)

  ## ---- build the output object ----
  out <- list(
    projection = crs,
    target = bathy_rast,
    trim = trim,
    straight = straight,
    plot_sequence = character()
  )

  ## ---- bathy layer ----
  out$bathy <- SO_plotter(
    plotfun = function(x, col, zlim) {
      terra::plot(x, col = col, axes = FALSE, legend = FALSE,
                  mar = rep(0, 4), zlim = zlim)
    },
    plotargs = list(x = bathy_rast, col = bluepal, zlim = c(-8000, 4000))
  )
  out$plot_sequence <- c(out$plot_sequence, "bathy")

  out$box <- SO_plotter(plotfun = "graphics::box", plotargs = list(col = "white"))
  out$plot_sequence <- c(out$plot_sequence, "box")

  ## ---- coastline ----
  if (land) {
    coast <- sodata::continent
    coast <- sf::st_transform(coast, crs)
    coast <- sf::st_make_valid(coast)
    coast <- tryCatch(
      sf::st_intersection(buf, coast),
      error = function(e) coast
    )
    out$coastline <- SO_plotter(
      plotfun = function(x, col, border) {
        plot(sf::st_geometry(x), col = col, border = border, add = TRUE)
      },
      plotargs = list(x = coast, col = NA, border = land_col)
    )
    out$plot_sequence <- c(out$plot_sequence, "coastline")
  }

  ## ---- ice features ----
  if (ice) {
    ice_data <- sodata::ant_coast_ice
    ice_data <- sf::st_transform(ice_data, crs)
    ice_data <- sf::st_make_valid(ice_data)
    ice_data <- tryCatch(
      sf::st_intersection(buf, ice_data),
      error = function(e) ice_data
    )
    out$ice <- SO_plotter(
      plotfun = function(x, col, border) {
        plot(sf::st_geometry(x), col = col, border = border, add = TRUE)
      },
      plotargs = list(x = ice_data, col = NA, border = ice_col)
    )
    out$plot_sequence <- c(out$plot_sequence, "ice")
  }

  ## ---- fronts ----
  if (isTRUE(fronts) || identical(fronts, "orsi")) {
    fdata <- sf::st_transform(sodata::fronts_orsi, crs)
    fdata <- tryCatch(sf::st_intersection(buf, fdata), error = function(e) fdata)
    out$fronts <- SO_plotter(
      plotfun = function(x, col) {
        plot(sf::st_geometry(x), col = col, add = TRUE)
      },
      plotargs = list(x = fdata, col = fronts_col)
    )
    out$plot_sequence <- c(out$plot_sequence, "fronts")
  } else if (identical(fronts, "park")) {
    fdata <- sf::st_transform(sodata::fronts_park, crs)
    fdata <- tryCatch(sf::st_intersection(buf, fdata), error = function(e) fdata)
    out$fronts <- SO_plotter(
      plotfun = function(x, col) {
        plot(sf::st_geometry(x), col = col, add = TRUE)
      },
      plotargs = list(x = fdata, col = fronts_col)
    )
    out$plot_sequence <- c(out$plot_sequence, "fronts")
  }

  ## ---- graticules ----
  if (graticules) {
    bext <- as.numeric(sf::st_bbox(bathy_buf))
    grat <- so_graticule(
      lons = seq(0, 360, by = 45),
      lats = c(seq(-90, trim - 1, by = 15), trim),
      target_ext = bext, crs = crs
    )
    out$graticule <- SO_plotter(
      plotfun = function(x, col) {
        plot(sf::st_geometry(x), col = col, lty = 3, add = TRUE)
      },
      plotargs = list(x = grat, col = graticules_col)
    )
    out$plot_sequence <- c(out$plot_sequence, "graticule")
  }

  ## ---- outer mask for legend space ----
  if (legend_space) {
    ## white mask over bathy beyond the border
    mask_tiles <- so_graticule_tiles(
      lons = seq(-180, 180, by = 1),
      lats = c(trim + border_width + 11.5, trim + border_width),
      crs = crs, nverts = 20L
    )
    out$outer_mask <- SO_plotter(
      plotfun = function(x) {
        plot(sf::st_geometry(x), col = "white", border = NA, add = TRUE)
      },
      plotargs = list(x = mask_tiles)
    )
    out$plot_sequence <- c(out$plot_sequence, "outer_mask")
  }

  ## ---- bathy legend ----
  if (plot_legend) {
    leg <- soleg(
      position = "bottomleft",
      type = "continuous",
      breaks = c(-8000, -6000, -4000, -2000, 0, 2000, 4000),
      border_width = border_width,
      col = ramp(80),
      trim = trim,
      crs = crs
    )
    out$bathy_legend <- list(leg)
    out$plot_sequence <- c(out$plot_sequence, "bathy_legend")
  }

  ## ---- border ring ----
  if (border) {
    bord <- so_border(trim, width = border_width, n_segments = 24, crs = crs)
    out$border <- SO_plotter(
      plotfun = function(x, cols) {
        fill <- rep(cols, length.out = nrow(x))
        plot(sf::st_geometry(x), col = fill, border = "black", add = TRUE)
      },
      plotargs = list(x = bord, cols = border_col)
    )
    out$plot_sequence <- c(out$plot_sequence, "border")
  }

  structure(out, class = "somap")
}


#' @method plot somap
#' @export
plot.somap <- function(x, y, ...) {
  print(x)
  invisible()
}

#' @method print somap
#' @export
print.somap <- function(x, ...) {
  op <- par(mar = rep(0.01, 4), mai = rep(0, 4))
  ## record current CRS for overplotting
  socrs(x$projection)
  soextent(c(-180, 180, -90, x$trim))
  ## draw all layers
  plot_all(x)
  invisible(x)
}


#' somap2 CRS state
#'
#' Get or set the CRS of the current map, used by `soplot()` for overplotting.
#'
#' @param crs character: if provided, set the current CRS. If NULL, return it.
#' @return The current CRS string (invisibly if setting).
#' @export
socrs <- function(crs = NULL) {
  if (!is.null(crs)) {
    options(somap.crs.inuse = crs)
    return(invisible(crs))
  }
  getOption("somap.crs.inuse")
}

#' @rdname socrs
#' @param extent numeric length 4: if provided, set the current extent.
#' @export
soextent <- function(extent = NULL) {
  if (!is.null(extent)) {
    options(somap.extent.inuse = extent)
    return(invisible(extent))
  }
  getOption("somap.extent.inuse")
}

#' Rounded legend for somap2 polar maps
#'
#' Create a circular arc legend for polar stereographic maps. Replaces
#' `SOmap::SOleg()` using `so_graticule_tiles()` instead of the `graticule`
#' package.
#'
#' @param x numeric: data values to derive range from (for continuous legends).
#' @param position character: "topleft", "topright", "bottomleft", or "bottomright".
#' @param col character: colours. For discrete legends, one per category.
#'   For continuous, a vector of colours (will be interpolated to fill tiles).
#' @param type character: "discrete" or "continuous".
#' @param breaks numeric: tick/break positions (continuous) or ignored (discrete).
#' @param ticks integer: number of ticks (continuous only). Derived from breaks if not set.
#' @param tlabs character: tick/category labels.
#' @param label character: legend title.
#' @param trim numeric: the trim latitude of the parent map.
#' @param border_width numeric: border thickness in degrees latitude.
#' @param crs character: target projection.
#' @param lcex numeric: label text size.
#' @param lsrt numeric: label rotation angle.
#' @param tcex numeric: title text size.
#' @param rnd integer: rounding for auto-generated labels.
#'
#' @return An object of class "somap_legend". Printing or plotting adds it
#'   to the current map.
#' @export
#'
#' @examples
#' \dontrun{
#'   somap()
#'   soleg(position = "topleft", col = hcl.colors(5, "Viridis"),
#'         tlabs = c("a", "b", "c", "d", "e"), trim = -45,
#'         label = "Species")
#' }
soleg <- function(x = NULL,
                  position = "topright",
                  col = NULL,
                  type = "discrete",
                  breaks = NULL,
                  ticks = NULL,
                  tlabs = NULL,
                  label = "",
                  trim = -45,
                  border_width = 2,
                  crs = sodata::so_crs(),
                  lcex = 0.75,
                  lsrt = 0,
                  tcex = 1,
                  rnd = NULL) {

  if (is.null(col)) {
    col <- c("#440154FF", "#3E4A89FF", "#26828EFF", "#35B779FF", "#B4DE2CFF")
  }

  ## ---- position → longitude range ----
  pos_ranges <- list(
    topright    = list(lons = c(5, 85),   lablon = 45,  srt = -45, start = 5),
    bottomright = list(lons = c(95, 175),  lablon = 135, srt = 45,  start = 95),
    bottomleft  = list(lons = c(185, 265), lablon = 225, srt = -45, start = 185),
    topleft     = list(lons = c(275, 355), lablon = 315, srt = 45,  start = 275)
  )
  position <- match.arg(position, names(pos_ranges))
  pr <- pos_ranges[[position]]

  ## ---- configure by type ----
  if (type == "discrete") {
    if (is.null(tlabs)) stop("'tlabs' required for discrete legends")
    nbins <- length(tlabs)
    cols <- col
    tick_offset <- (80 / nbins) / 2
  } else {
    ## continuous
    if (is.null(ticks) && is.null(breaks)) {
      stop("'ticks' or 'breaks' required for continuous legends")
    }
    if (!is.null(breaks) && is.null(ticks)) ticks <- length(breaks)
    if (!is.null(ticks) && !is.null(tlabs) && length(tlabs) != ticks) {
      stop("Number of ticks and labels do not match")
    }
    nbins <- 80
    tick_offset <- 0
    ## interpolate colours if needed
    if (length(col) < nbins) {
      cols <- grDevices::colorRampPalette(col)(nbins)
    } else {
      cols <- col[seq_len(nbins)]
    }
    ## auto-generate labels
    if (is.null(tlabs)) {
      if (!is.null(x) && !is.null(breaks)) {
        tlabs <- as.character(breaks)
      } else if (!is.null(x)) {
        lbs <- seq(min(x, na.rm = TRUE), max(x, na.rm = TRUE), length.out = ticks)
        if (!is.null(rnd)) lbs <- round(lbs, digits = rnd)
        tlabs <- as.character(lbs)
      } else if (!is.null(breaks)) {
        tlabs <- as.character(breaks)
      }
    }
  }

  ## ---- build colour tiles ----
  tile_lons <- seq(pr$lons[1], pr$lons[2], length.out = nbins + 1)
  tile_lats <- c(trim + border_width + 1, trim + border_width + 3)
  tiles <- so_graticule_tiles(tile_lons, tile_lats, crs = crs, nverts = 30L)

  ## ---- build tick marks ----
  if (type == "continuous" && !is.null(breaks) && !is.null(x)) {
    ## position ticks proportionally
    lmins <- min(breaks)
    lmax <- max(breaks)
    nms <- (breaks - lmins) / (lmax - lmins)
    tick_lons <- nms * 80 + pr$start
  } else if (type == "continuous" && !is.null(breaks)) {
    lmins <- min(breaks)
    lmax <- max(breaks)
    nms <- (breaks - lmins) / (lmax - lmins)
    tick_lons <- nms * 80 + pr$start
  } else {
    tick_lons <- seq(pr$lons[1] + tick_offset,
                     pr$lons[2] - tick_offset,
                     length.out = length(tlabs))
  }

  ## tick lines as projected line segments
  tick_lines <- lapply(tick_lons, function(lon) {
    pts <- cbind(lon, c(trim + border_width + 3, trim + border_width + 5))
    pts_proj <- terra::project(pts, from = "OGC:CRS84", to = crs)
    sf::st_linestring(pts_proj)
  })
  tick_sf <- sf::st_sf(
    geometry = sf::st_sfc(tick_lines, crs = crs)
  )

  ## ---- tick labels ----
  lab_pts <- cbind(tick_lons, rep(trim + 9, length(tick_lons)))
  lab_proj <- terra::project(lab_pts, from = "OGC:CRS84", to = crs)
  lab_df <- data.frame(label = tlabs, x = lab_proj[, 1], y = lab_proj[, 2])

  ## ---- title label ----
  title_pt <- terra::project(
    cbind(pr$lablon, trim + 12.5), from = "OGC:CRS84", to = crs
  )
  title_df <- data.frame(label = label, x = title_pt[, 1], y = title_pt[, 2])

  ## ---- white mask behind labels ----
  mask_tiles <- so_graticule_tiles(
    lons = seq(pr$lons[1] - 2, pr$lons[2] + 2, by = 1),
    lats = c(trim + 15, trim + 2),
    crs = crs, nverts = 15L
  )

  ## ---- assemble ----
  out <- list(
    projection = crs,
    plot_sequence = c("mask", "ticks", "legend", "tick_labels", "legend_labels"),
    mask = SO_plotter(
      plotfun = function(x) plot(sf::st_geometry(x), col = "white", border = NA, add = TRUE),
      plotargs = list(x = mask_tiles)
    ),
    ticks = SO_plotter(
      plotfun = function(x, col) plot(sf::st_geometry(x), col = col, add = TRUE),
      plotargs = list(x = tick_sf, col = "black")
    ),
    legend = c(
      ## tile borders
      SO_plotter(
        plotfun = function(x) plot(sf::st_geometry(x), col = NA, border = "black", lwd = 2, add = TRUE),
        plotargs = list(x = tiles)
      ),
      ## filled tiles
      SO_plotter(
        plotfun = function(x, cols) plot(sf::st_geometry(x), col = cols, border = NA, add = TRUE),
        plotargs = list(x = tiles, cols = cols)
      )
    ),
    tick_labels = SO_plotter(
      plotfun = function(df, cex, srt) text(df$x, df$y, labels = df$label, cex = cex, srt = srt),
      plotargs = list(df = lab_df, cex = lcex, srt = lsrt)
    ),
    legend_labels = SO_plotter(
      plotfun = function(df, cex, srt) text(df$x, df$y, labels = df$label, cex = cex, srt = srt),
      plotargs = list(df = title_df, cex = tcex, srt = pr$srt)
    )
  )
  structure(out, class = "somap_legend")
}


#' @method plot somap_legend
#' @export
plot.somap_legend <- function(x, y, ...) {
  print(x)
  invisible()
}

#' @method print somap_legend
#' @export
print.somap_legend <- function(x, ...) {
  plot_all(x)
  invisible(x)
}

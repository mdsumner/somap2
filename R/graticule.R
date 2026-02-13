#' Create graticule lines by contouring lon/lat bands
#'
#' Generate graticule lines (meridians and parallels) in any target projection
#' by creating a raster of longitude and latitude values and contouring them.
#' This replaces the `graticule` package dependency.
#'
#' @param lons numeric: longitude values for meridians
#' @param lats numeric: latitude values for parallels
#' @param target_ext numeric length 4: xmin, xmax, ymin, ymax in target CRS
#' @param crs character: target projection string
#' @param ndim integer length 2: raster dimensions for the lon/lat grids.
#'   Higher values give smoother curves. Default c(360, 360).
#' @return An `sf` object with LINESTRING geometries, with columns
#'   `type` ("lon" or "lat"), `value` (the lon or lat value), and `label`
#'   (a formatted degree label).
#' @export
#' @examples
#' \dontrun{
#'   crs <- sodata::so_crs()
#'   ext <- c(-3e6, 3e6, -3e6, 3e6)
#'   g <- so_graticule(
#'     lons = seq(0, 360, by = 45),
#'     lats = seq(-80, -40, by = 15),
#'     target_ext = ext, crs = crs
#'   )
#'   plot(sf::st_geometry(g), col = "grey70")
#' }
so_graticule <- function(lons = seq(0, 360, by = 45),
                         lats = seq(-80, -30, by = 15),
                         target_ext, crs,
                         ndim = c(360L, 360L)) {

  ## build a raster grid in the target CRS
  r <- terra::rast(
    nrows = ndim[2], ncols = ndim[1],
    xmin = target_ext[1], xmax = target_ext[2],
    ymin = target_ext[3], ymax = target_ext[4],
    crs = crs, nlyrs = 2
  )
  names(r) <- c("lon", "lat")

  ## get cell centres and back-project to lonlat
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  ll <- terra::project(xy, from = crs, to = "OGC:CRS84")

  ## normalize longitude to 0..360 to avoid wrapping issues in contour
  ## (users pass lons in 0..360 convention)
  lon_vals <- ll[, 1] %% 360
  lat_vals <- ll[, 2]

  ## fill the raster
  terra::values(r) <- cbind(lon_vals, lat_vals)

  ## contour the longitude band at requested meridians
  ## terra::as.contour returns SpatVector of lines
  lon_lines <- tryCatch({
    terra::as.contour(r[["lon"]], levels = lons %% 360)
  }, error = function(e) NULL)

  ## contour the latitude band at requested parallels
  lat_lines <- tryCatch({
    terra::as.contour(r[["lat"]], levels = lats)
  }, error = function(e) NULL)

  ## convert to sf and combine
  out_list <- list()
  if (!is.null(lon_lines) && length(lon_lines) > 0) {
    lsf <- sf::st_as_sf(lon_lines)
    lsf$type <- "lon"
    lsf$value <- as.numeric(as.character(lsf$level))
    ## format label: convert 0..360 back to -180..180 for display
    display_lon <- ifelse(lsf$value > 180, lsf$value - 360, lsf$value)
    lsf$label <- paste0(abs(display_lon), "\u00B0",
                         ifelse(display_lon >= 0, "E", "W"))
    out_list <- c(out_list, list(lsf))
  }
  if (!is.null(lat_lines) && length(lat_lines) > 0) {
    lsf <- sf::st_as_sf(lat_lines)
    lsf$type <- "lat"
    lsf$value <- as.numeric(as.character(lsf$level))
    lsf$label <- paste0(abs(lsf$value), "\u00B0",
                         ifelse(lsf$value >= 0, "N", "S"))
    out_list <- c(out_list, list(lsf))
  }

  if (length(out_list) == 0) {
    return(sf::st_sf(type = character(), value = numeric(),
                     label = character(), geometry = sf::st_sfc(crs = crs)))
  }
  out <- do.call(rbind, out_list)
  out <- out[, c("type", "value", "label", "geometry")]
  out
}


#' Create graticule tiles (filled polygons between graticule lines)
#'
#' Generates filled polygonal tiles bounded by adjacent longitude and latitude
#' lines. This is the key building block for the circular legend in SOmap-style
#' plots, where arc-shaped tiles are filled with colours.
#'
#' @param lons numeric: longitude boundaries for tiles. Tiles are created
#'   between consecutive pairs, so `n` values produce `n-1` tiles in the
#'   longitude direction.
#' @param lats numeric: latitude boundaries for tiles. As with lons, `n`
#'   values produce `n-1` tiles latitudinally.
#' @param crs character: target projection string
#' @param nverts integer: number of vertices along each tile edge.
#'   Higher = smoother arcs. Default 60.
#' @return An `sf` object with POLYGON geometries. Each polygon represents
#'   one tile, with columns `lon_bin` (integer), `lat_bin` (integer),
#'   `lon_lo`, `lon_hi`, `lat_lo`, `lat_hi`.
#' @export
#' @examples
#' \dontrun{
#'   crs <- sodata::so_crs()
#'   ## 5 tiles between lon 95..175 at lat -43..-39 (for a legend arc)
#'   tiles <- so_graticule_tiles(
#'     lons = seq(95, 175, length.out = 6),
#'     lats = c(-43, -39),
#'     crs = crs
#'   )
#'   plot(sf::st_geometry(tiles), col = viridisLite::viridis(5))
#' }
so_graticule_tiles <- function(lons, lats, crs, nverts = 60L) {
  stopifnot(length(lons) >= 2, length(lats) >= 2)

  nlon <- length(lons) - 1
  nlat <- length(lats) - 1

  polys <- vector("list", nlon * nlat)
  meta <- data.frame(
    lon_bin = integer(nlon * nlat),
    lat_bin = integer(nlon * nlat),
    lon_lo  = numeric(nlon * nlat),
    lon_hi  = numeric(nlon * nlat),
    lat_lo  = numeric(nlon * nlat),
    lat_hi  = numeric(nlon * nlat)
  )

  k <- 0L
  for (j in seq_len(nlat)) {
    for (i in seq_len(nlon)) {
      k <- k + 1L

      lo1 <- lons[i]; lo2 <- lons[i + 1]
      la1 <- lats[j]; la2 <- lats[j + 1]

      ## build a polygon in lonlat, densified along arcs
      ## bottom edge: (lo1..lo2, la1)
      bottom <- cbind(seq(lo1, lo2, length.out = nverts), la1)
      ## right edge: (lo2, la1..la2)
      right  <- cbind(lo2, seq(la1, la2, length.out = nverts))
      ## top edge: (lo2..lo1, la2)
      top    <- cbind(seq(lo2, lo1, length.out = nverts), la2)
      ## left edge: (lo1, la2..la1)
      left   <- cbind(lo1, seq(la2, la1, length.out = nverts))

      ring <- rbind(bottom, right[-1, ], top[-1, ], left[-1, ])
      ## close the ring
      ring <- rbind(ring, ring[1, , drop = FALSE])

      ## project to target CRS
      ring_proj <- terra::project(ring, from = "OGC:CRS84", to = crs)

      ## make sf polygon
      polys[[k]] <- sf::st_polygon(list(ring_proj))
      meta$lon_bin[k] <- i
      meta$lat_bin[k] <- j
      meta$lon_lo[k]  <- lo1
      meta$lon_hi[k]  <- lo2
      meta$lat_lo[k]  <- la1
      meta$lat_hi[k]  <- la2
    }
  }

  sf::st_sf(meta, geometry = sf::st_sfc(polys, crs = crs))
}


#' Create graticule border ring
#'
#' Builds a circular border made of alternating-colour tiles, typically placed
#' at the trim latitude of a polar map. This replaces the graticule-tiles-as-border
#' pattern from SOmap.
#'
#' @param trim numeric: the latitude at which to start the border
#' @param width numeric: width of the border in degrees of latitude. Default 2.
#' @param n_segments integer: number of border segments. Default 24 (every 15 degrees).
#' @param crs character: target projection. Default `sodata::so_crs()`.
#' @return An `sf` object with polygon tiles for the border ring
#' @export
so_border <- function(trim, width = 2, n_segments = 24L, crs = sodata::so_crs()) {
  lons <- seq(-180, 180, length.out = n_segments + 1)
  lats <- c(trim + width, trim)
  so_graticule_tiles(lons, lats, crs = crs)
}

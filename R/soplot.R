#' Reproject and add to current map
#'
#' Convenience function to reproject data and add it to the current somap plot.
#'
#' @param x longitude vector, data.frame, matrix, sf, or terra object
#' @param y latitude vector (if x is numeric)
#' @param target character: target CRS. Defaults to current map CRS via `socrs()`.
#' @param source character: source CRS. Default longlat.
#' @param add logical: if TRUE, add to existing plot.
#' @param ... arguments passed to `plot()` or `points()`
#' @export
#'
#' @examples
#' \dontrun{
#'   somap(trim = -45)
#'   soplot(c(-70, -60, -50), c(-50, -75, -45), pch = 19, col = "red", cex = 2)
#' }
soplot <- function(x, y = NULL, target = NULL, source = NULL, add = TRUE, ...) {
  if (is.null(target)) target <- socrs()
  if (is.null(target)) {
    message("No current map CRS; using default SO polar stereographic")
    target <- sodata::so_crs()
  }

  ## handle data.frame with two columns
  if (is.null(y) && is.data.frame(x) && !inherits(x, c("sf", "sfc"))) {
    y <- x[[2]]
    x <- x[[1]]
  }

  ## numeric x, y → project via reproj
  if (is.numeric(x) && is.numeric(y)) {
    if (is.null(source)) source <- "OGC:CRS84"
    xy <- reproj::reproj(cbind(x, y), target = target, source = source)
    if (add) {
      points(xy[, 1], xy[, 2], ...)
    } else {
      plot(xy[, 1], xy[, 2], ...)
    }
    return(invisible(xy[, 1:2]))
  }

  ## sf objects
  if (inherits(x, c("sf", "sfc"))) {
    x <- sf::st_transform(x, target)
    plot(sf::st_geometry(x), add = add, ...)
    return(invisible(x))
  }

  ## terra raster
  if (inherits(x, "SpatRaster")) {
    x <- terra::project(x, target)
    if (terra::nlyr(x) == 3) {
      terra::plotRGB(x, add = add, bgalpha = 0, ...)
    } else {
      terra::plot(x, add = add, ...)
    }
    return(invisible(x))
  }

  ## terra vector
  if (inherits(x, "SpatVector")) {
    x <- terra::project(x, target)
    terra::plot(x, add = add, ...)
    return(invisible(x))
  }

  ## matrix
  if (is.matrix(x) && is.null(y)) {
    if (is.null(source)) source <- "OGC:CRS84"
    xy <- reproj::reproj(x[, 1:2, drop = FALSE], target = target, source = source)
    if (add) points(xy[, 1], xy[, 2], ...) else plot(xy[, 1], xy[, 2], ...)
    return(invisible(xy[, 1:2]))
  }

  stop("Cannot handle input of class: ", paste(class(x), collapse = ", "))
}


#' Reproject to current map CRS
#'
#' A thin wrapper around [reproj::reproj()] that defaults to the current
#' map's CRS. For most use cases, calling `reproj::reproj()` directly is fine.
#'
#' @param x data to reproject (coordinates, sf, terra, etc.)
#' @param y optional latitude vector
#' @param target target CRS. Default: current map CRS.
#' @param source source CRS. Default: longlat for numeric input.
#' @param ... passed to `reproj::reproj()`
#' @return Reprojected data
#' @export
soproj <- function(x, y = NULL, target = NULL, source = NULL, ...) {
  if (is.null(target)) {
    target <- socrs()
    if (is.null(target)) {
      message("No current CRS; using default SO polar stereographic")
      target <- sodata::so_crs()
    }
  }

  ## numeric x,y
  if (is.numeric(x) && !is.null(y)) {
    if (is.null(source)) source <- "OGC:CRS84"
    return(reproj::reproj(cbind(x, y), target = target, source = source, ...)[, 1:2])
  }

  ## data.frame
  if (is.null(y) && is.data.frame(x) && !inherits(x, c("sf", "sfc"))) {
    if (is.null(source)) source <- "OGC:CRS84"
    return(reproj::reproj(as.matrix(x[, 1:2]), target = target, source = source, ...)[, 1:2])
  }

  ## sf
  if (inherits(x, c("sf", "sfc"))) {
    return(sf::st_transform(x, target))
  }

  ## terra raster
  if (inherits(x, "SpatRaster")) {
    return(terra::project(x, target))
  }

  ## terra vector
  if (inherits(x, "SpatVector")) {
    return(terra::project(x, target))
  }

  ## fallback: try reproj
  reproj::reproj(x, target = target, source = source, ...)
}

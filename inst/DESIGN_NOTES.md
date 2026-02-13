# somap2 Design Notes

## Package Split

```
sodata/          - Reference datasets (sf objects) + bathymetry accessor
  R/core.R       - so_crs(), so_bathymetry(), so_buf()
  data/*.rda     - Individual sf datasets (converted from SOmap_data)
  data-raw/      - Conversion scripts

somap2/          - Mapping functions (successor to SOmap)
  R/plotter.R    - SO_plotter architecture (preserved from SOmap)
  R/graticule.R  - so_graticule(), so_graticule_tiles(), so_border()
  R/somap.R      - somap() main function, socrs()/soextent()
  R/legend.R     - soleg() circular legend
  R/somap_auto.R - somap_auto() + projection helpers
  R/soplot.R     - soplot(), soproj() overplotting
```

## Dependency Elimination Map

| Old (SOmap)           | New (somap2)                  | Where |
|-----------------------|-------------------------------|-------|
| `raster::projection()`| `terra::crs()`               | everywhere |
| `raster::extent()`    | `terra::ext()` or `sf::st_bbox()` | everywhere |
| `raster::raster()`    | `terra::rast()`              | grid specs |
| `raster::image()`     | `terra::image()` / `terra::plot()` | bathy viz |
| `raster::plot()`      | `terra::plot()`              | raster plotting |
| `raster::projectRaster()` | `terra::project()`       | raster reprojection |
| `raster::trim()`      | `terra::trim()`              | bathy trimming |
| `raster::cellStats()`  | `terra::global()`           | min/max stats |
| `raster::cellFromXY()` | `terra::cellFromXY()`       | SObin |
| `sp::coordinates()`   | `sf::st_coordinates()`       | everywhere |
| `sp::spTransform()`   | `sf::st_transform()`         | everywhere |
| `sp::CRS()`           | character string             | CRS handling |
| `proj4::ptransform()` | `reproj::reproj()` or `terra::project()` | latmask only |
| `spbabel::sptable()`  | `sf::st_coordinates()`       | extent extraction |
| `spex::xlim()/ylim()` | `sf::st_bbox()` subsetting   | extent helpers |
| `spex::spex()`        | `sf::st_as_sfc(st_bbox())`   | bbox to polygon |
| `tabularaster::cellnumbers()` | `terra::cells()`      | SObin |
| `graticule::graticule()` | `so_graticule()`          | graticule lines |
| `graticule::graticule(tiles=TRUE)` | `so_graticule_tiles()` | legend, border |
| `graticule::graticule_labels()` | embedded in `so_graticule()` | labels |
| `stars::st_warp()`    | `vapour::gdal_raster_data()` | bathy warping |
| `assertthat::*`       | base `stopifnot()` or `stop()` | validation |
| `glue::glue()`        | `sprintf()`                  | family_proj only |
| `dplyr::*`            | base `tapply()`/`aggregate()` | SObin only |
| `tibble::tibble()`    | `data.frame()`               | SObin only |
| `uuid::UUIDgenerate()`| not needed (SOify removed)   | - |
| `methods::as()`       | not needed (no Spatial)       | - |

## The Graticule Approach

### Lines: contour-on-lon/lat-bands

```r
## Create a raster in the target CRS
r <- terra::rast(nrows=360, ncols=360, xmin=..., crs=target)

## Fill band 1 with longitude, band 2 with latitude of each cell
xy <- terra::xyFromCell(r, 1:ncell(r))
ll <- terra::project(xy, from = target, to = "OGC:CRS84")
values(r) <- cbind(ll[,1] %% 360, ll[,2])

## Contour to get graticule lines
meridians <- terra::as.contour(r[[1]], levels = seq(0, 360, by=45))
parallels <- terra::as.contour(r[[2]], levels = seq(-80, -40, by=15))
```

This gives sf LINESTRING geometries directly — no graticule package needed.
The contour approach naturally handles all projections including polar.

### Tiles: densified lon/lat polygons

For the legend's coloured arc segments, we build polygons in lonlat
(densified with many vertices along each edge for smooth arcs) and
project them:

```r
## One tile from lon1,lat1 to lon2,lat2
bottom <- cbind(seq(lon1, lon2, length.out=60), lat1)
right  <- cbind(lon2, seq(lat1, lat2, length.out=60))
top    <- cbind(seq(lon2, lon1, length.out=60), lat2)
left   <- cbind(lon1, seq(lat2, lat1, length.out=60))
ring   <- rbind(bottom, right, top, left, bottom[1,])
ring_proj <- terra::project(ring, from="OGC:CRS84", to=crs)
```

This is conceptually identical to what `graticule::graticule(tiles=TRUE)`
does internally, but without the sp dependency. The `so_graticule_tiles()`
function wraps this for arbitrary grids of tiles.

### Retreat plan

If the contour approach has artifacts (e.g. at the antimeridian or near poles),
the fallback options are:

1. **Rewrite `graticule` itself** to output sf instead of sp. The core algorithm
   (rhumb line discretization) is sound; it's the sp wrapping that's dated.
2. **Use `sf::st_graticule()`** for the grid lines (works fine), and keep a
   custom tile builder for the legend.
3. **Hybrid**: contour for lines, densified-polygon for tiles (this is essentially
   what the current code does anyway).

## SOgg Preservation Strategy

The SO_plotter architecture is preserved exactly. SOgg walks the plot_sequence
and translates each SO_plotter call. Key changes for SOgg compatibility:

1. **Data is sf, not sp.** SOgg already uses `geom_sf()` extensively. With sf
   data throughout, the `fortifylike()` shim and `as(x, "Spatial")` calls go away.
   
2. **Raster data is terra.** SOgg uses `raster::as.data.frame(x, xy=TRUE)` to
   convert bathy to a data frame for `geom_raster()`. Terra equivalent:
   `as.data.frame(x, xy=TRUE)` — same API!

3. **Legend tiles are sf polygons.** SOgg's legend handling currently unpacks
   sp polygons via fortifylike. With sf polygons, use `geom_sf()` directly.

4. **SOgg itself should be in somap2**, since it's tightly coupled to the
   SO_plotter structure. It's ~500 lines and can be modernized incrementally.

## Naming Conventions

| SOmap        | somap2       | Notes |
|--------------|-------------|-------|
| `SOmap()`    | `somap()`   | lowercase, R convention |
| `SOmap2()`   | dropped     | fold management into somap() or use somap() + somanagement() |
| `SOmap_auto()`| `somap_auto()` | |
| `SOleg()`    | `soleg()`   | |
| `SOgg()`     | `sogg()`    | eventually |
| `SOplot()`   | `soplot()`  | |
| `SOproj()`   | `soproj()`  | thin; users may prefer reproj::reproj() |
| `SOcrs()`    | `socrs()`   | |
| `SOmerge()`  | `somerge()` | eventually |
| `SOmanagement()` | `somanagement()` | eventually |
| `SObin()`    | consider controlledburn/denseburn | |
| `SOcode()`   | `socode()`  | keep if cheap |
| `SOmap_data` | individual datasets in sodata | `sodata::continent`, etc. |
| `Bathy`      | `sodata::so_bathymetry()` | on-demand, not bundled |

## What's NOT Yet in This Skeleton

- `somanagement()` — the management layer overlay. This is straightforward
  to port (table-driven sf operations) but verbose. Next step.
- `sogg()` — the ggplot converter. Port after base-graphics path is stable.
- `somerge()` — the object combiner. Carries over almost unchanged.
- `socode()` — code extraction. Low priority.
- Tests and vignettes.
- The `sodata` conversion script needs to actually run against old SOmap.

## Migration Path for Users

```r
## Old
library(SOmap)
SOmap(trim = -45, fronts = TRUE)
SOplot(lon, lat, pch = 19, col = "red")

## New
library(somap2)
somap(trim = -45, fronts = TRUE)
soplot(lon, lat, pch = 19, col = "red")
```

The API is deliberately similar. Main breaking changes:
- Function names are lowercase
- No Spatial objects anywhere
- Bathymetry is fetched on-demand (needs network for first use)
- `SOmap2()` removed (use `somap()` + `somanagement()`)
- `latmask()`, `is.discrete()` not ported

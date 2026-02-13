#' Construct a SO_plotter object
#'
#' somap2 objects contain all data and code required to draw a map, embedded
#' in `SO_plotter` objects. This is the same architecture as SOmap, preserved
#' for compatibility with SOgg-style conversions and SOcode extraction.
#'
#' @param plotfun function or string: the plotting function to call
#' @param plotargs list: arguments to pass to the function
#' @param name string: optional name for this element
#' @return A list of length 1 containing an object of class `SO_plotter`
#' @export
#' @examples
#' SO_plotter(plotfun = "graphics::box", plotargs = list(col = "red"))
SO_plotter <- function(plotfun, plotargs = NULL, name = NULL) {
  if (!is.character(plotfun) && !is.function(plotfun)) {
    stop("'plotfun' must be a function or a character string naming a function")
  }
  if (!is.null(plotargs) && !is.list(plotargs)) {
    stop("'plotargs' must be a list or NULL")
  }
  out <- list(structure(list(plotfun = plotfun, plotargs = plotargs),
                        class = "SO_plotter"))
  if (!is.null(name)) names(out) <- name
  out
}

## Internal: iterate through plot_sequence and execute all SO_plotter calls
plot_all <- function(x) {
  for (toplot in intersect(x$plot_sequence, names(x))) {
    allpf <- x[[toplot]]
    if (inherits(allpf, "SO_plotter")) allpf <- list(allpf)
    for (thispf in allpf) {
      if (inherits(thispf, "SO_plotter")) {
        thisfun <- thispf$plotfun
        args <- thispf$plotargs
        if (is.character(thisfun)) {
          do.call(eval(parse(text = thisfun)), args)
        } else {
          do.call(thisfun, args)
        }
      } else if (inherits(thispf, "somap_legend")) {
        plot(thispf)
      }
    }
  }
  invisible(NULL)
}

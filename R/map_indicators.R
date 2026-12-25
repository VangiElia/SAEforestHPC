#' Visualizes disaggregated estimates on a map
#'
#' Function \code{map_indicators} visualizes estimates from a
#' \code{\link{SAEforestObject}} on a specified map. The function can be seen as a modified
#' wrapper of \code{map_plot} from the package \pkg{emdi}.
#'
#' @param object An object of class \code{SAEforest}, containing estimates to be visualized.
#' @param indicator Optional character vector specifying indicators to be mapped: (i)
#' all calculated indicators ("all"); (ii) default indicators name: "Mean",
#' "Quant10", "Quant25", "Median", "Quant75", "Quant90", "Gini", "Hcr", "Pgap", "Qsr"
#' or the function name/s of "custom_indicator/s"; (iii) a vector of names of indicators.
#' If the \code{object} is estimated with option \code{meanOnly = TRUE},
#' indicator arguments are ignored and only "Mean" is visualized.
#' @param MSE Logical. If \code{TRUE}, the MSE is also visualized.
#' Defaults to \code{FALSE}.
#' @param CV Logical. If \code{TRUE}, the CV is also visualized.
#' Defaults to \code{FALSE}.
#' @param map_obj An \code{"sf", "data.frame"} object as defined by the
#' \pkg{sf} package on which the data should be visualized.
#' @param map_dom_id Character string containing the name of a variable in
#' \code{map_obj} that indicates the domains.
#' @param map_tab A \code{data.frame} object with two columns that matches the
#' domain variable from the population data set (first column) with the domain
#' variable in the map_obj (second column). This should only be used if domain-level identifiers
#' are different in both objects.
#' @param color A \code{vector} of length 2 defining the lowest and highest color in the map.
#' @param scale_points A structure defining the lowest, the mid and the highest
#' value of the colorscale. If a numeric vector of length two is given, this scale
#' will be used for every plot. Alternatively, a list defining colors for each plot separately may
#' be given.
#' @param guide Character passed to \code{scale_colour_gradient} from \pkg{ggplot2}.
#' Possible values are "none", "colourbar", and "legend".
#' @param return_data If set to \code{TRUE}, a fortified data frame including the
#' map data as well as the chosen indicators is returned. Customized maps can
#' easily be obtained from this data frame via the package \pkg{ggplot2}. Defaults to \code{FALSE}.
#' @param return_plot If set to \code{TRUE}, a list of individual plots produced by \pkg{ggplot2}
#' is returned for further individual customization and processing.
#' @param gg_theme Specify a predefined theme from \pkg{ggplot2}. Defaults to \code{theme_minimal}.
#'
#' @return Creates required plots and if selected, a fortified data.frame and a list of plots.
#'
#' @seealso \code{\link{SAEforest}}, \code{\link[sf]{sf}}, \code{\link[ggplot2]{ggplot}}.
#'
#' @examples
#' \donttest{
#' # Loading data
#' data("eusilcA_pop")
#' data("eusilcA_smp")
#'
#' # Load shape file
#' load_shapeaustria()
#'
#' income <- eusilcA_smp$eqIncome
#' X_covar <- eusilcA_smp[, -c(1, 16, 17, 18)]
#'
#' # Example 1:
#' # Calculating point estimates and discussing basic generic functions
#'
#' model1 <- SAEforest_model(
#'   Y = income, X = X_covar, dName = "district",
#'   smp_data = eusilcA_smp, pop_data = eusilcA_pop,
#'   num.trees = 50
#' )
#'
#' # Create map plot for mean indicator - point and MSE estimates but no CV
#'
#' map_indicators(
#'   object = model1, MSE = FALSE, CV = FALSE, map_obj = shape_austria_dis,
#'   indicator = c("Mean"), map_dom_id = "PB"
#' )
#'
#' # Create a suitable mapping table to use numerical identifiers of the shape
#' # file
#'
#' # First find the right order
#' dom_ord <- match(shape_austria_dis$PB, model1$Indicators$district)
#'
#' # Create the mapping table based on the order obtained above
#' map_tab <- data.frame(
#'   pop_data_id = model1$Indicators$district[dom_ord],
#'   shape_id = shape_austria_dis$BKZ
#' )
#'
#' # Create map plot for mean indicator - using the numerical domain
#' # identifiers of the shape file. Additionally save the figure in as a list element.
#'
#' map_obj <- map_indicators(
#'   object = model1, MSE = FALSE, CV = FALSE,
#'   map_obj = shape_austria_dis, indicator = c("Mean"),
#'   map_dom_id = "BKZ", map_tab = map_tab, return_plot = TRUE
#' )
#' }
#'
#' @export
map_indicators <- function(object,
                           indicator = "all",
                           MSE = FALSE,
                           CV = FALSE,
                           map_obj,
                           map_dom_id,
                           map_tab = NULL,
                           color = c("white", "darkgreen"),
                           scale_points = NULL,
                           guide = "colourbar",
                           return_data = FALSE,
                           return_plot = FALSE,
                           gg_theme = theme_minimal()) {
  if (!inherits(map_obj, "sf")) stop("map_obj must be an object of class sf.")
  if (!map_dom_id %in% names(map_obj)) stop(map_dom_id, " is not a variable of map_obj.")
  if (!is.null(map_tab) && !(is.data.frame(map_tab) && ncol(map_tab) == 2)) {
    stop("map_tab must be a data frame with two columns. See help(map_indicators).")
  }
  if (length(color) != 2) stop("color must be a vector of length 2.")
  check_flag(return_data, "return_data")
  check_flag(return_plot, "return_plot")
  check_gg_theme(gg_theme)

  estimates <- summarize_indicators(object, indicator, MSE = MSE, CV = CV)$ind
  layers <- names(estimates)[-1]
  ids <- dom_key(estimates[[1]])
  if (!is.null(map_tab)) {
    ids <- dom_key(map_tab[[2]])[match(ids, dom_key(map_tab[[1]]))]
  }
  matched <- dom_key(map_obj[[map_dom_id]]) %in% ids
  if (!any(matched)) {
    stop(
      "The domain identifiers of the estimates and of map_obj do not match: use or check ",
      "map_tab."
    )
  }
  if (!all(matched)) {
    warning(sum(!matched), " domains of map_obj have no estimate and are not drawn.")
  }
  map_data <- map_obj[matched, ]
  rows <- match(dom_key(map_data[[map_dom_id]]), ids)
  map_data[layers] <- lapply(estimates[layers], function(v) {
    v <- v[rows]
    v[!is.finite(v)] <- NA # e.g. CV of a zero estimate
    v
  })

  plots <- lapply(stats::setNames(layers, layers), function(layer) {
    ggplot(map_data, aes(fill = .data[[layer]])) +
      geom_sf(color = "azure3") +
      labs(x = "", y = "", fill = layer) +
      ggtitle(gsub("_", " ", layer)) +
      scale_fill_gradient(
        low = color[1], high = color[2], guide = guide,
        limits = scale_limits(map_data[[layer]], layer, scale_points)
      ) +
      gg_theme +
      theme(
        axis.ticks = element_blank(), axis.text = element_blank(),
        legend.title = element_blank()
      )
  })
  for (i in seq_along(plots)) {
    if (i > 1) pause_plot()
    print(plots[[i]])
  }

  if (return_data && return_plot) {
    return(list(mapObj = map_data, plotObj = plots))
  }
  if (return_data) {
    return(map_data)
  }
  if (return_plot) {
    return(plots)
  }
  invisible()
}

# Limits of the colour scale of one map: 'scale_points' if it is a pair of numbers, its element
# [[indicator]][["ind", "MSE" or "CV"]] if it is a list, otherwise the range of the values
scale_limits <- function(values, layer, scale_points) {
  limits <- scale_points
  if (is.list(scale_points)) {
    measure <- if (grepl("_(MSE|CV)$", layer)) sub(".*_", "", layer) else "ind"
    limits <- as.list(scale_points[[sub("_(MSE|CV)$", "", layer)]])[[measure]]
  }
  if (!is.null(scale_points) && !(is.numeric(limits) && length(limits) == 2)) {
    warning("scale_points has no pair of numbers for ", layer, ": the range of the values is used.")
    limits <- NULL
  }
  limits %||% range(values, na.rm = TRUE)
}

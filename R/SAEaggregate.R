#' Aggregate domain estimates to coarser levels with bootstrap MSE
#'
#' Aggregates the domain-level means and totals of a scalable \code{SAEforest_mean} model
#' (unit-level data, fitted with \code{MSE = "nonparametric"}) to groups of domains, e.g.
#' municipalities to provinces, regions or the whole country. Totals are sums of domain totals and
#' means are population-weighted means of domain means. MSEs are computed from the stored
#' bootstrap replicates of every domain, so that the correlation between domain estimates
#' induced by the common random forest is accounted for: the result is identical to
#' re-running \code{SAEforest_model} with \code{aggregate_to} (same seed).
#'
#' @param object An object of class \code{SAEforest_mean} with bootstrap replicates
#' (element \code{Bootstrap}), as returned by \code{\link{SAEforest_model}}.
#' @param groups Either a data.frame with two columns (domain identifier, group
#' identifier) or a vector of group identifiers named by domain. Use a single group
#' (e.g. \code{"country"}) for the overall estimate.
#' @param name Name of the group column in the output.
#'
#' @return A data.frame with, per group: number of domains, population units, \code{Mean},
#' \code{Mean_MSE}, \code{Mean_RMSE}, \code{Mean_RMSEp} (RMSE in \% of the estimate) and,
#' if the model was fitted with \code{total_factor}, the same for \code{Total}.
#' @export
SAEaggregate <- function(object, groups, name = "group") {
  if (!inherits(object, "SAEforest_mean") || is.null(object$PopInfo)) {
    stop(
      "object must be a SAEforest_mean object fitted with the scalable engine ",
      "(engine = 'auto')."
    )
  }
  doms <- dom_key(object$Indicators[[1]])
  group <- factor(domain_groups(groups, doms))

  # Weight of each domain in the mean of its group: its units, or its extent (e.g. forest area)
  # with total_factor. Mask cells with missing covariates are included (see total_units).
  total_factor <- object$PopInfo$total_factor
  N <- as.numeric(object$PopInfo$N_total[doms])
  W <- N * (total_factor %||% 1)
  by_group <- function(x) as.numeric(tapply(x, group, sum))
  W_g <- by_group(W)
  total <- by_group(object$Indicators$Mean * W)
  out <- data.frame(
    levels(group),
    n_domains = as.integer(table(group)), N_units = by_group(N), Mean = total / W_g
  )
  names(out)[1] <- name

  # The domain estimates share the same forest and are correlated: the MSE of a group cannot be
  # obtained from the MSEs of its domains, but needs the replicates.
  mse_total <- NULL
  if (!is.null(object$Bootstrap)) {
    error <- rowsum(object$Bootstrap$tau_star * W, group) -
      rowsum(object$Bootstrap$tau_b * W, group)
    mse_total <- rowMeans(error^2)
    out <- add_uncertainty(out, "Mean", mse_total / W_g^2)
  }
  if (!is.null(total_factor)) {
    out$Total <- total
    if (!is.null(mse_total)) out <- add_uncertainty(out, "Total", mse_total)
  }
  rownames(out) <- NULL
  out
}

# Group of each domain in 'doms', from the forms accepted by SAEaggregate()
domain_groups <- function(groups, doms) {
  if (is.data.frame(groups)) {
    if (ncol(groups) < 2) stop("groups must have a domain and a group column.")
    map <- data.frame(dom = dom_key(groups[[1]]), group = as.character(groups[[2]]))
  } else if (is.null(names(groups)) && length(groups) == 1) {
    return(rep(as.character(groups), length(doms)))
  } else {
    map <- data.frame(dom = dom_key(names(groups)), group = as.character(groups))
  }
  map <- unique(map[map$dom %in% doms, ])
  if (anyDuplicated(map$dom)) {
    stop(
      "Domains assigned to more than one group, e.g. ",
      paste(utils::head(unique(map$dom[duplicated(map$dom)]), 5), collapse = ", ")
    )
  }
  group <- map$group[match(doms, map$dom)]
  if (anyNA(group)) {
    stop(
      sum(is.na(group)), " domains have no group, e.g. ",
      paste(utils::head(doms[is.na(group)], 5), collapse = ", ")
    )
  }
  group
}

# Columns <what>_MSE, <what>_RMSE and <what>_RMSEp (% of the estimate)
add_uncertainty <- function(out, what, mse) {
  out[[paste0(what, "_MSE")]] <- mse
  out[[paste0(what, "_RMSE")]] <- sqrt(mse)
  out[[paste0(what, "_RMSEp")]] <- 100 * sqrt(mse) / out[[what]]
  out
}

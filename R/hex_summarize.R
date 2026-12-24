# R/hex_summarize.R
# Cell-level aggregation for HexData objects

#' Summarize Data by Hex Cell
#'
#' Aggregates data within each hexagonal cell, similar to
#' `dplyr::group_by(cell_id) |> summarize(...)`. Returns a data.frame
#' with one row per unique cell, including cell center coordinates and area.
#'
#' @param hex_data A HexData object (from [hexify()]).
#' @param ... Summary expressions (tidyeval). Each expression is
#'   evaluated per cell group with the group's columns available by name, and
#'   must return one value. Examples: `mean_temp = mean(temperature)`,
#'   `n_species = length(unique(species))`,
#'   `max_elev = max(elevation, na.rm = TRUE)`. An expression given without a
#'   name is named by its code, as `dplyr::summarise()` names it:
#'   `mean(temperature)` gives a column `mean(temperature)`. Provide either
#'   `...` or `.fns`, not both.
#' @param .fns Optional named list of functions for formula-style aggregation,
#'   each taking a cell's rows as a data frame and returning one value.
#'   Example: `.fns = list(mean_temp = ~mean(.x$temperature))`. Provide either
#'   `...` or `.fns`, not both.
#' @param geometry Logical. If `TRUE`, attach cell center points as an
#'   sf geometry column (requires sf). Default `FALSE`.
#'
#' @return A data.frame with columns:
#'   \describe{
#'     \item{cell_id}{Unique cell identifier}
#'     \item{cell_cen_lon, cell_cen_lat}{Cell center coordinates}
#'     \item{cell_area_km2}{Cell area in km^2}
#'     \item{n_points}{Number of data points in this cell}
#'     \item{...}{User-defined summary columns}
#'   }
#'   If `geometry = TRUE`, returns an sf object with POINT geometry.
#'
#' @details
#' The function works entirely in R (no C++ needed). It groups by `cell_id`
#' and evaluates the summary expressions within each group.
#'
#' If no summary expressions are provided, returns cell counts only.
#'
#' @seealso [hexify()] for creating HexData objects,
#'   [get_neighbors()] for finding neighboring cells
#'
#' @export
#' @examples
#' \donttest{
#' df <- data.frame(
#'   lon = runif(100, -10, 10),
#'   lat = runif(100, 40, 55),
#'   temperature = rnorm(100, 15, 5),
#'   species = sample(letters[1:5], 100, replace = TRUE)
#' )
#' hd <- hexify(df, lon = "lon", lat = "lat", area_km2 = 500)
#'
#' # Count points per cell
#' hex_summarize(hd)
#'
#' # Custom summaries
#' hex_summarize(hd, mean_temp = mean(temperature),
#'                   n_species = length(unique(species)))
#' }
hex_summarize <- function(hex_data, ..., .fns = NULL, geometry = FALSE) {
  if (!is_hex_data(hex_data)) {
    stop("hex_data must be a HexData object")
  }

  # Build the combined data.frame
  df <- as.data.frame(hex_data)

  # Capture user expressions; one given without a name is named by its code,
  # as dplyr::summarise() names it
  dots <- rlang::enquos(..., .named = TRUE)

  if (length(dots) > 0 && !is.null(.fns)) {
    stop("Provide summary expressions via either '...' or '.fns', not both")
  }
  if (!is.null(.fns) &&
      (!is.list(.fns) || is.null(names(.fns)) || any(!nzchar(names(.fns))))) {
    stop(".fns must be a named list of functions or formulas")
  }

  # One function of a cell's rows per summary
  summarisers <- if (length(dots) > 0) {
    lapply(dots, function(q) {
      function(grp) rlang::eval_tidy(q, data = grp)
    })
  } else {
    lapply(.fns, function(f) {
      if (inherits(f, "formula")) rlang::as_function(f) else f
    })
  }

  # The cell columns of the result keep their names, so a summary cannot
  # take one of them
  info_cols <- c("cell_id", "cell_cen_lon", "cell_cen_lat", "cell_area_km2",
                 "n_points")
  taken <- intersect(names(summarisers), info_cols)
  if (length(taken) > 0) {
    stop("hex_summarize() returns its own column(s) ",
         paste(sprintf("'%s'", taken), collapse = ", "),
         "; give the summary another name", call. = FALSE)
  }

  # Group by cell_id, preserving first-occurrence order so cell_ids stays
  # aligned with split_df's group order (split() would otherwise sort groups)
  cell_ids <- unique(df$cell_id)
  split_df <- split(df, factor(df$cell_id, levels = cell_ids))

  result <- data.frame(
    cell_id = cell_ids,
    n_points = vapply(split_df, nrow, integer(1)),
    stringsAsFactors = FALSE
  )
  if (length(summarisers) > 0 && length(split_df) > 0) {
    summaries <- lapply(seq_along(split_df), function(k) {
      vals <- lapply(summarisers, function(fn) fn(split_df[[k]]))
      size <- vapply(vals, NROW, integer(1))
      if (any(size != 1L)) {
        bad <- which(size != 1L)[1]
        stop(sprintf(paste0(
          "summary '%s' must return one value per cell; it returned %d for ",
          "cell %s"), names(vals)[bad], size[bad], as.character(cell_ids[k])),
          call. = FALSE)
      }
      as.data.frame(vals, stringsAsFactors = FALSE, optional = TRUE)
    })
    result <- data.frame(result, do.call(rbind, summaries),
                         stringsAsFactors = FALSE, check.names = FALSE)
  }

  # Attach cell center coordinates (use first occurrence per cell)
  first_idx <- match(cell_ids, df$cell_id)
  result$cell_cen_lon <- df$cell_cen_lon[first_idx]
  result$cell_cen_lat <- df$cell_cen_lat[first_idx]
  result$cell_area_km2 <- df$cell_area_km2[first_idx]

  # Reorder columns: cell info first, then summaries
  other_cols <- setdiff(names(result), info_cols)
  result <- result[, c(info_cols, other_cols), drop = FALSE]
  rownames(result) <- NULL


  if (geometry) {
    if (!requireNamespace("sf", quietly = TRUE)) {
      stop("Package 'sf' is required when geometry = TRUE")
    }
    result <- sf::st_as_sf(result,
                            coords = c("cell_cen_lon", "cell_cen_lat"),
                            crs = grid_crs(hex_data@grid))
  }

  result
}

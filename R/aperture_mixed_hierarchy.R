# =============================================================================
# Hierarchical navigation for mixed aperture grids
# =============================================================================
#
# Mixed grids have no DGGRID-standard hierarchical index (DGGRID rejects
# hierarchical indexing for any non-"PURE" aperture), so there is no Z7/Z3-style
# string to port. hexify instead defines the hierarchy geometrically, which is
# the mathematically correct relationship for how these grids are built:
#
# quad_xy_to_ij_mixed() quantizes the projected point once, by a single scalar
# scale, the product of sqrt(aperture) over the levels. A cell at resolution r
# and its parent at r-1 are therefore both direct quantizations of the SAME
# continuous quad-space at different scales -- so a cell's parent is simply the
# coarser cell whose lattice point contains the cell's centre
# (center-containment), with no accumulated per-step rotation to go wrong.
# Both lattices are integer lattices on the same quad axes, so the parent is
# computed exactly on them, ties included (mixed_get_parent()); children and the
# index follow from it.
#
# Every helper takes the aperture spelling alongside the resolution, since the
# coarser grid a parent lives on is the same spelling read at that resolution
# (see aperture_at_resolution()).
#
# The hierarchy is a relation between cell IDs, and a rotation of the solid
# carries cells and their centres together, so it is the same under every
# orientation and both face projections. It is computed with the grid's solid in
# its standard orientation on the ISEA projection, the frame the pole probes
# below are placed in. Every helper takes that solid as `polyhedron`.

mixed_cell_center <- function(cell_id, resolution, aperture,
                              polyhedron = "icosahedron") {
  lv <- isea_levels(aperture, resolution)
  cpp_cell_to_lonlat(standard_icosa(polyhedron), as_cell_id(cell_id),
                     lv$resolution, lv$aperture, lv$ap_seq)
}

mixed_point_to_cell <- function(lon, lat, resolution, aperture,
                                polyhedron = "icosahedron") {
  lv <- isea_levels(aperture, resolution)
  cpp_lonlat_to_cell(standard_icosa(polyhedron), as.numeric(lon), as.numeric(lat),
                     lv$resolution, lv$aperture, lv$ap_seq)
}

mixed_cell_qij <- function(cell_id, resolution, aperture,
                           polyhedron = "icosahedron") {
  lv <- isea_levels(aperture, resolution)
  cpp_cell_to_quad_ij(standard_icosa(polyhedron), as_cell_id(cell_id),
                      lv$resolution, lv$aperture, lv$ap_seq)
}

mixed_qij_cell <- function(quad, i, j, resolution, aperture,
                           polyhedron = "icosahedron") {
  lv <- isea_levels(aperture, resolution)
  cpp_quad_ij_to_cell(standard_icosa(polyhedron), as.integer(quad), as.numeric(i),
                      as.numeric(j), lv$resolution, lv$aperture, lv$ap_seq)
}

mixed_edge_dim <- function(resolution, aperture) {
  lv <- isea_levels(aperture, resolution)
  cpp_quad_edge_dim(lv$resolution, lv$aperture, lv$ap_seq)
}

#' All valid cells within a band of the (i,j) boundary of the diamond quads,
#' plus the poles. Non-nested ISEA seams -- especially near the vertices of the
#' solid (the vertex cells), where a parent's children spread into a polar cap
#' rather than onto a single edge line -- put children a few cells inside the
#' quad edge, so the band has width `w` (not just the edge line). The set is
#' O(w * sqrt(n_cells)), still cheap against the full grid.
#' @noRd
mixed_boundary_cells <- function(resolution, aperture, n_cells, w = 4L,
                                 polyhedron = "icosahedron") {
  m <- mixed_edge_dim(resolution, aperture) - 1L
  w <- min(w, as.integer(m) + 1L)
  lo <- 0:(w - 1L)
  hi <- (m - w + 1L):m
  band <- unique(c(lo, hi))            # (i,j) indices near either extreme
  band <- band[band >= 0 & band <= m]
  full <- 0:m
  # Two vertical strips (i in band, any j) and two horizontal strips (j in band).
  gi <- c(rep(band, times = length(full)), rep(full, times = length(band)))
  gj <- c(rep(full, each = length(band)), rep(band, each = length(full)))
  ne <- length(gi)
  n_diamonds <- polyhedron_diamonds(polyhedron)
  q <- rep(seq_len(n_diamonds), each = ne)
  ii <- rep(gi, times = n_diamonds)
  jj <- rep(gj, times = n_diamonds)
  cells <- mixed_qij_cell(q, ii, jj, resolution, aperture, polyhedron)
  cells <- c(cells,
             mixed_point_to_cell(0, 90, resolution, aperture, polyhedron),
             mixed_point_to_cell(0, -90, resolution, aperture, polyhedron))
  cells <- unique(cells)
  cells <- cells[!is.na(cells) & cells >= 1L & cells <= n_cells]
  # Keep only (i,j) that round-trip to a real cell.
  if (length(cells) == 0) return(cells)
  q2 <- mixed_cell_qij(cells, resolution, aperture, polyhedron)
  rt <- mixed_qij_cell(q2$quad, q2$i, q2$j, resolution, aperture, polyhedron)
  cells[rt == cells]
}

#' Parent of mixed cells (centre containment, decided on the lattice)
#'
#' The parent is the coarser cell nearest the cell's centre in the plane of the
#' cell's quad, found in exact integer lattice coordinates (cpp_mixed_parent()).
#' Child centres of an aperture-3 or aperture-4 step that sit on a parent
#' corner or edge midpoint go to a fixed one of the tied parents, so the result
#' does not depend on floating-point rounding. `levels` steps up one level at a
#' time, so the ancestors form a single tree.
#' @noRd
mixed_get_parent <- function(cell_id, resolution, aperture, levels = 1L,
                             polyhedron = "icosahedron") {
  icosa <- standard_icosa(polyhedron)
  cell_id <- as_cell_id(cell_id)
  for (r in seq(resolution, length.out = as.integer(levels), by = -1L)) {
    cell_id <- cpp_mixed_parent(icosa, cell_id, isea_levels(aperture, r)$ap_seq,
                                isea_levels(aperture, r - 1L)$ap_seq)
  }
  cell_id
}

#' Geometric children of a single mixed cell.
#'
#' Children are cells whose geometric parent (centre re-quantised at the coarser
#' resolution) is this cell -- an exact test. The work is producing a complete
#' candidate superset to run that test on. At coarse resolutions (few, huge
#' cells) every child cell is tested (cheap and exhaustive). Otherwise children
#' form a connected patch, so a breadth-first walk over neighbours, seeded from
#' an (i,j) box and grown only through cells that pass the parent test, visits
#' them all without relying on sampling density. Returns child IDs sorted,
#' none for an NA cell ID.
#' @noRd
mixed_get_children_one <- function(cell_id, resolution, child_res, aperture,
                                   n_cells_child, polyhedron = "icosahedron") {
  if (is.na(cell_id)) return(as_cell_id(cell_id)[0])
  # Coarse levels: exhaustive filter (no locality assumptions, cheap).
  if (n_cells_child <= 2000) {
    all_child <- as_cell_id(seq_len(n_cells_child))
    par <- mixed_get_parent(all_child, child_res, aperture, child_res - resolution,
                            polyhedron)
    return(sort(all_child[par == cell_id]))
  }

  ll <- mixed_cell_center(cell_id, resolution, aperture, polyhedron)

  # Seed set: (i,j) box around the central child, plus the pole cells.
  central <- mixed_point_to_cell(ll$lon_deg, ll$lat_deg, child_res, aperture,
                                 polyhedron)
  cq <- mixed_cell_qij(central, child_res, aperture, polyhedron)
  box <- 3L
  di <- rep(-box:box, times = 2 * box + 1)
  dj <- rep(-box:box, each = 2 * box + 1)
  seed <- mixed_qij_cell(rep(cq$quad, length(di)), cq$i + di, cq$j + dj,
                         child_res, aperture,
                         polyhedron)
  seed <- c(seed, central,
            mixed_point_to_cell(0, 90, child_res, aperture, polyhedron),
            mixed_point_to_cell(0, -90, child_res, aperture, polyhedron))
  seed <- unique(seed)
  seed <- seed[!is.na(seed) & seed >= 1L & seed <= n_cells_child]

  parent_of <- function(x) {
    mixed_get_parent(x, child_res, aperture, child_res - resolution, polyhedron)
  }

  found <- seed[parent_of(seed) == cell_id]
  if (length(found) == 0) {
    # Fall back to a broader probe if the box seed missed entirely.
    found <- central[parent_of(central) == cell_id]
  }
  visited <- unique(c(seed, found))
  frontier <- found

  # BFS over neighbours, keeping only genuine children.
  for (iter in seq_len(64)) {
    if (length(frontier) == 0) break
    lv <- isea_levels(aperture, child_res)
    nb <- cell_id_unlist(cpp_get_neighbors_isea(standard_icosa(polyhedron), frontier,
                                                lv$resolution, lv$aperture, lv$ap_seq))
    nb <- setdiff(nb[!is.na(nb)], visited)
    visited <- c(visited, nb)
    if (length(nb) == 0) break
    kids <- nb[parent_of(nb) == cell_id]
    found <- c(found, kids)
    frontier <- kids
  }

  # Seam children: non-nested ISEA seams (and the vertices of the solid,
  # which are quad corners) put a few children on a distant quad boundary that
  # the interior walk cannot reach. This can only happen when the PARENT's own
  # footprint touches a seam, i.e. its (i,j) is near a quad edge or corner. For
  # such parents -- an O(sqrt(n)) minority -- sweep the O(sqrt(n)) boundary band
  # and add any cell whose exact parent is this cell. Interior parents keep all
  # children in-quad, so the fast walk above is already complete for them.
  pq <- mixed_cell_qij(cell_id, resolution, aperture, polyhedron)
  m_parent <- mixed_edge_dim(resolution, aperture) - 1L
  gate <- 3L
  near_boundary <- min(pq$i, pq$j, m_parent - pq$i, m_parent - pq$j) < gate
  if (near_boundary) {
    bnd <- mixed_boundary_cells(child_res, aperture, n_cells_child,
                                polyhedron = polyhedron)
    if (length(bnd) > 0) {
      found <- c(found, bnd[parent_of(bnd) == cell_id])
    }
  }

  sort(unique(found))
}

# -----------------------------------------------------------------------------
# Hierarchical index string
# -----------------------------------------------------------------------------
# The index is prefix-hierarchical: a 2-digit base cell (the resolution-0 cell,
# one per vertex of the solid) followed by a 2-digit ordinal per resolution
# level, giving which child of its parent the cell is (children sorted ascending
# by cell ID). Two digits per level because near the vertices of the solid
# centre-containment can gather more than nine children into one coarse cell. Dropping the last two
# digits yields the parent's index, so the string sorts by spatial ancestry.
mixed_index_digit_width <- 2L

#' Encode a single mixed cell to its hierarchical index string; NA for an NA
#' cell ID.
#' @noRd
mixed_cell_to_index_one <- function(cell_id, resolution, aperture,
                                    polyhedron = "icosahedron") {
  if (is.na(cell_id)) return(NA_character_)
  if (resolution == 0) {
    return(sprintf("%02d", as.integer(cell_id)))
  }
  # Ancestor chain a[0..resolution]; a[resolution] = cell_id.
  anc <- as_cell_id(rep(NA, resolution + 1))
  anc[resolution + 1] <- as_cell_id(cell_id)
  for (k in resolution:1) {
    anc[k] <- mixed_get_parent(anc[k + 1], k, aperture, 1L, polyhedron)
  }
  w <- mixed_index_digit_width
  digits <- integer(resolution)
  for (k in 1:resolution) {
    kids <- mixed_get_children_one(anc[k], k - 1L, k, aperture,
                                   aperture_n_cells(aperture, k, polyhedron),
                                   polyhedron)
    pos <- match(anc[k + 1], kids)
    if (is.na(pos)) {
      stop("hexify internal error: mixed child enumeration missed a descendant ",
           "(cell ", as.character(cell_id), ", level ", k, ")")
    }
    digits[k] <- pos - 1L
  }
  if (any(digits >= 10^w)) {
    stop("hexify internal error: mixed child ordinal exceeds index digit width")
  }
  paste0(sprintf("%02d", as.integer(anc[1])),
         paste(sprintf(paste0("%0", w, "d"), digits), collapse = ""))
}

#' The mixed cell a hierarchical index string names: the inverse of
#' mixed_cell_to_index_one(), walking down from the base cell through the
#' child each two-digit ordinal picks.
#' @noRd
mixed_index_to_cell_one <- function(index, resolution, aperture,
                                    polyhedron = "icosahedron") {
  w <- mixed_index_digit_width
  cell <- as_cell_id(as.integer(substr(index, 1L, 2L)))
  for (k in seq_len(resolution)) {
    pos <- as.integer(substr(index, 3L + (k - 1L) * w, 2L + k * w))
    kids <- mixed_get_children_one(cell, k - 1L, k, aperture,
                                   aperture_n_cells(aperture, k, polyhedron),
                                   polyhedron)
    if (is.na(pos) || pos >= length(kids)) {
      stop(sprintf("index \"%s\" names no cell: level %d has %d children",
                   index, k, length(kids)), call. = FALSE)
    }
    cell <- kids[pos + 1L]
  }
  cell
}

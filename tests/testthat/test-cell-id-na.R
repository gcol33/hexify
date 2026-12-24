# A missing cell ID gives a missing result, as lonlat_to_cell() gives NA for
# a missing coordinate.

na_grids <- function() {
  list(
    ap3 = hex_grid(resolution = 4, aperture = 3),
    ap4 = hex_grid(resolution = 3, aperture = 4),
    ap7 = hex_grid(resolution = 2, aperture = 7),
    mixed = hex_grid(resolution = 4, aperture = "4/3"),
    hex9 = hex_grid(resolution = 2, aperture = 9),
    fuller = hex_grid(resolution = 3, aperture = 3, projection = "fuller"),
    h3 = suppressMessages(hex_grid(resolution = 2, type = "h3"))
  )
}

test_that("one value per cell is NA at an NA cell ID and unchanged elsewhere", {
  for (nm in names(na_grids())) {
    g <- na_grids()[[nm]]
    id <- lonlat_to_cell(c(10, NA, 30), c(50, 1, 20), g)
    expect_true(is.na(id[2]), info = nm)
    known <- id[c(1, 3)]

    ll <- cell_to_lonlat(id, g)
    expect_equal(ll[c(1, 3), ], cell_to_lonlat(known, g), ignore_attr = TRUE, info = nm)
    expect_true(all(is.na(ll[2, ])), info = nm)

    area <- suppressMessages(cell_area(id, g))
    expect_equal(unname(area[c(1, 3)]), unname(suppressMessages(cell_area(known, g))),
                 info = nm)
    expect_true(is.na(area[2]), info = nm)

    expect_identical(is_pentagon(id, g), c(FALSE, NA, FALSE), info = nm)

    parent <- get_parent(id, g)
    expect_identical(parent[c(1, 3)], get_parent(known, g), info = nm)
    expect_true(is.na(parent[2]), info = nm)

    index <- cell_to_index(id, g)
    expect_identical(index[c(1, 3)], cell_to_index(known, g), info = nm)
    expect_true(is.na(index[2]), info = nm)
    expect_identical(index_to_cell(index, g), id, info = nm)

    expect_identical(hex_distance(id, id[1], g)[2], NA_integer_, info = nm)
  }
})

test_that("a set of cells is empty at an NA cell ID and unchanged elsewhere", {
  for (nm in names(na_grids())) {
    g <- na_grids()[[nm]]
    id <- lonlat_to_cell(c(10, NA, 30), c(50, 1, 20), g)
    known <- id[c(1, 3)]
    sets <- list(
      children = function(x) get_children(x, g),
      siblings = function(x) get_siblings(x, g),
      neighbors = function(x) get_neighbors(x, g),
      with_self = function(x) get_neighbors(x, g, include_self = TRUE),
      two_rings = function(x) get_neighbors(x, g, k = 2),
      ring = function(x) get_neighbors(x, g, k = 2, ring = TRUE)
    )
    for (what in names(sets)) {
      got <- sets[[what]](id)
      expect_identical(got[c(1, 3)], sets[[what]](known), info = paste(nm, what))
      expect_length(got[[2]], 0L)
      expect_identical(class(got[[2]]), class(known), info = paste(nm, what))
    }
    with_distance <- get_neighbors(id, g, k = 2, distances = TRUE)
    expect_identical(nrow(with_distance[[2]]), 0L, info = nm)

    overlapping <- get_parent(id, g, overlapping = TRUE)
    expect_identical(overlapping[c(1, 3)], get_parent(known, g, overlapping = TRUE),
                     info = nm)
    expect_true(length(overlapping[[2]]) == 1L && is.na(overlapping[[2]]), info = nm)
  }
})

test_that("children as sf leave an NA cell ID out", {
  skip_if_not_installed("sf")
  g <- hex_grid(resolution = 3, aperture = 4)
  id <- lonlat_to_cell(c(10, NA), c(50, 1), g)
  kids <- get_children(id, g, as_sf = TRUE)
  expect_identical(kids$cell_id, get_children(id[1], g)[[1]])
  expect_true(all(kids$parent_id == id[1]))
})

test_that("the legacy cell conversions give an NA row for an NA cell ID", {
  id <- bit64::as.integer64(c(5, NA))
  convert <- list(hexify_cell_to_lonlat, hexify_cell_to_quad_ij,
                  hexify_cell_to_quad_xy, hexify_cell_to_icosa_tri,
                  hexify_cell_to_plane)
  for (fn in convert) {
    out <- as.data.frame(fn(id, 4, 3))
    expect_equal(out[1, ], as.data.frame(fn(id[1], 4, 3)), ignore_attr = TRUE)
    expect_true(all(is.na(out[2, ])))
  }
})

test_that("the integer and OGC forms of an NA cell ID are NA", {
  g7 <- hex_grid(resolution = 3, aperture = 7)
  id <- lonlat_to_cell(c(10, NA), c(50, 1), g7)
  for (form in c("int", "hex", "monotonic", "textZIRS", "uint64ZIRS")) {
    index <- cell_to_index(id, g7, form = form)
    expect_identical(index[1], cell_to_index(id[1], g7, form = form), info = form)
    expect_true(is.na(index[2]), info = form)
  }
  g3 <- hex_grid(resolution = 4, aperture = 3)
  id3 <- lonlat_to_cell(c(NA, 10), c(1, 50), g3)
  expect_identical(cell_to_index(id3, g3, form = "textZIRS"),
                   c(NA, cell_to_index(id3[2], g3, form = "textZIRS")))
})

test_that("functions over cell values keep working around an NA cell ID", {
  skip_if_not_installed("sf")
  for (nm in c("ap3", "hex9", "h3")) {
    g <- na_grids()[[nm]]
    id <- lonlat_to_cell(c(10, NA, 10.5), c(50, 1, 50.2), g)
    id[3] <- get_neighbors(id[1], g)[[1]][1]
    value <- c(1, 5, 3)

    smooth <- hex_smooth(id, value, g)
    expect_identical(smooth[2], 5, info = nm)
    expect_equal(smooth[c(1, 3)], hex_smooth(id[c(1, 3)], value[c(1, 3)], g), info = nm)

    rays <- hex_rays(id, value, g)
    expect_identical(as.character(rays$cell_id), as.character(id[c(1, 3)]), info = nm)

    triangles <- hex_triangles(id, g)
    expect_false(anyNA(triangles$cell_id), info = nm)
    expect_identical(nrow(triangles), nrow(hex_triangles(id[c(1, 3)], g)), info = nm)

    expect_error(hex_aggregate(id, value, g), "cell_id must not contain NA", info = nm)
  }
})

test_that("a crosswalk carries an NA cell ID as an NA row", {
  g <- hex_grid(resolution = 4, aperture = 3)
  h3 <- suppressMessages(hex_grid(resolution = 2, type = "h3"))
  id <- lonlat_to_cell(c(10, NA), c(50, 1), g)
  to_h3 <- h3_crosswalk(id, g)
  expect_identical(to_h3$isea_cell_id, id)
  expect_true(all(is.na(to_h3[2, c("h3_cell_id", "isea_area_km2", "area_ratio")])))

  h3_id <- lonlat_to_cell(c(10, NA), c(50, 1), h3)
  to_isea <- suppressMessages(
    h3_crosswalk(h3_id, h3, isea_grid = g, direction = "h3_to_isea"))
  expect_identical(to_isea$isea_cell_id, id)
  expect_true(is.na(to_isea$isea_area_km2[2]))
})

test_that("a cell ID that names no cell of the grid still stops", {
  g <- hex_grid(resolution = 4, aperture = 3)
  expect_error(cell_to_lonlat(c(5, 99999), g), "whole number in \\[1, 812\\]")
  expect_error(get_neighbors(0, g), "whole number in \\[1, 812\\]")
})

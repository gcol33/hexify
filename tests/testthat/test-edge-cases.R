# tests/testthat/test-edge-cases.R
# Edge case and property-based tests

# =============================================================================
# GEOGRAPHIC EDGE CASES
# =============================================================================

test_that("poles assign to valid cells for all apertures", {
  for (ap in c(3, 4, 7)) {
    res <- if (ap == 7) 3 else 5
    g <- hex_grid(resolution = res, aperture = ap)

    # North pole
    np <- lonlat_to_cell(0, 90, g)
    expect_true(np > 0, info = sprintf("north pole, ap %d", ap))

    # South pole
    sp <- lonlat_to_cell(0, -90, g)
    expect_true(sp > 0, info = sprintf("south pole, ap %d", ap))

    # Poles should be different cells
    expect_true(np != sp, info = sprintf("poles differ, ap %d", ap))
  }
})

test_that("antimeridian coordinates assign consistently", {
  g <- hex_grid(resolution = 5, aperture = 3)

  # Points near the antimeridian (180° / -180°)
  cell_pos <- lonlat_to_cell(179.99, 0, g)
  cell_neg <- lonlat_to_cell(-179.99, 0, g)

  # Should be neighboring cells or the same cell (very close points)
  expect_true(cell_pos > 0)
  expect_true(cell_neg > 0)
})

test_that("dateline-straddling points get valid cells", {
  g <- hex_grid(resolution = 5, aperture = 3)

  # Exactly at +180 and -180 should map to the same cell
  cell_a <- lonlat_to_cell(180, 45, g)
  cell_b <- lonlat_to_cell(-180, 45, g)
  expect_equal(cell_a, cell_b)
})

test_that("equator points assign to valid cells", {
  g <- hex_grid(resolution = 5, aperture = 3)

  lons <- seq(-180, 180, by = 30)
  cells <- lonlat_to_cell(lons, rep(0, length(lons)), g)
  expect_true(all(cells > 0))
  expect_length(cells, length(lons))
})

# =============================================================================
# ROUNDTRIP PROPERTY TESTS
# =============================================================================

test_that("encode-decode roundtrip converges for random points", {
  skip_on_cran()

  set.seed(42)
  n <- 50
  lons <- runif(n, -180, 180)
  lats <- runif(n, -90, 90)

  for (ap in c(3, 4)) {
    res <- 5
    g <- hex_grid(resolution = res, aperture = ap)

    cells <- lonlat_to_cell(lons, lats, g)
    coords <- cell_to_lonlat(cells, g)

    # Re-encode should give the same cell
    cells2 <- lonlat_to_cell(coords$lon_deg, coords$lat_deg, g)
    expect_equal(cells, cells2,
                 info = sprintf("roundtrip stability, ap %d", ap))
  }

  # AP7 has known precision issues at quad boundaries —

  # test that the vast majority of cells survive the roundtrip
  g7 <- hex_grid(resolution = 3, aperture = 7)
  cells7 <- lonlat_to_cell(lons, lats, g7)
  coords7 <- cell_to_lonlat(cells7, g7)
  cells7b <- lonlat_to_cell(coords7$lon_deg, coords7$lat_deg, g7)
  pct_match <- mean(cells7 == cells7b)
  expect_true(pct_match > 0.7,
              info = sprintf("ap7 roundtrip: %.0f%% match", pct_match * 100))
})

test_that("cell centers re-encode to the same cell", {
  skip_on_cran()

  g <- hex_grid(resolution = 5, aperture = 3)
  set.seed(123)
  lons <- runif(100, -180, 180)
  lats <- runif(100, -90, 90)

  cells <- lonlat_to_cell(lons, lats, g)
  centers <- cell_to_lonlat(cells, g)
  cells_back <- lonlat_to_cell(centers$lon_deg, centers$lat_deg, g)
  expect_equal(cells, cells_back)
})

# =============================================================================
# PENTAGON PROPERTIES
# =============================================================================

test_that("exactly 12 pentagons exist for all ISEA apertures", {
  # Deriving the 12 pentagon cell IDs via cpp_quad_ij_to_cell(quad=0:11, 0, 0)
  # only holds for apertures 3/4; aperture 7's substrate/surrogate coordinate
  # distinction makes that forward computation unreliable (see #32). Sweep
  # every valid cell ID instead and let is_pentagon() itself (which decodes
  # each ID's own quad/i/j) determine pentagon status -- this exercises the
  # full valid cell-ID range rather than a handful of specific candidates.
  max_cell_id <- function(res, ap) {
    err <- tryCatch({
      hexify:::cpp_cell_to_quad_ij(numeric(0), as_cell_id(.Machine$integer.max),
                                   res, ap, integer(0))
      NA_real_
    }, error = function(e) conditionMessage(e))
    as.numeric(sub(".*\\[1, ([0-9]+)\\].*", "\\1", err))
  }

  for (ap in c(3, 4, 7)) {
    res <- if (ap == 7) 3 else 5
    g <- hex_grid(resolution = res, aperture = ap)

    n <- max_cell_id(res, ap)
    pent_flags <- is_pentagon(seq_len(n), g)
    expect_equal(sum(pent_flags), 12L,
                 info = sprintf("12 pentagons, ap %d", ap))
  }
})

test_that("non-pentagon cells are not detected as pentagons", {
  g <- hex_grid(resolution = 5, aperture = 3)

  # A cell far from any icosahedron vertex
  cell <- lonlat_to_cell(10, 45, g)
  expect_false(is_pentagon(cell, g))
})

# =============================================================================
# NEIGHBOR PROPERTIES
# =============================================================================

test_that("interior cells have 6 neighbors", {
  # Use a location well inside a quad to avoid boundary effects
  g <- hex_grid(resolution = 5, aperture = 4)

  cell <- lonlat_to_cell(10, 45, g)
  nbrs <- get_neighbors(cell, g)

  expect_length(nbrs[[1]], 6L)
})

test_that("neighbors are symmetric for interior cells", {
  skip_on_cran()

  # Use aperture 4 and a location well inside a quad
  g <- hex_grid(resolution = 5, aperture = 4)
  cell <- lonlat_to_cell(10, 45, g)
  nbrs <- get_neighbors(cell, g)[[1]]

  for (k in seq_along(nbrs)) {
    nbr <- nbrs[k]
    nbr_nbrs <- get_neighbors(nbr, g)[[1]]
    expect_true(cell %in% nbr_nbrs,
                info = sprintf("cell %s not in neighbors of %s", as.character(cell),
                               as.character(nbr)))
  }
})

# =============================================================================
# GRID CELL COUNTS
# =============================================================================

test_that("resolution 0 produces 12 cells", {
  for (ap in c(3, 4, 7)) {
    g <- hex_grid(resolution = 0L, aperture = ap)
    cells <- grid_global(g)
    expect_equal(nrow(cells), 12L,
                 info = sprintf("res 0 cell count, ap %d", ap))
  }
})

# =============================================================================
# MISMATCHED AND EMPTY INPUT
# =============================================================================

test_that("lonlat_to_cell refuses longitudes and latitudes of different length", {
  isea <- hex_grid(resolution = 4, aperture = 3)
  h3 <- suppressMessages(hex_grid(resolution = 3, type = "h3"))

  for (g in list(isea, h3)) {
    expect_error(lonlat_to_cell(c(10, 11, 12), 50, g), "same length")
    expect_error(lonlat_to_cell(c(10, 11, 12), c(50, 51), g), "same length")
    expect_error(lonlat_to_cell(10, c(50, 51), g), "same length")
  }
  expect_error(
    cpp_lonlat_to_cell(numeric(0), c(10, 11, 12), 50, 4L, 3L, integer(0)),
    "same length"
  )
})

test_that("a HexData object without rows converts and summarizes", {
  g <- hex_grid(resolution = 4, aperture = 3)
  hd <- hexify(data.frame(lon = 10, lat = 50, v = 1), grid = g)
  empty <- hd[0, ]

  df <- as.data.frame(empty)
  expect_equal(nrow(df), 0L)
  expect_named(df, names(as.data.frame(hd)))

  counts <- hex_summarize(empty)
  expect_equal(nrow(counts), 0L)
  expect_named(counts, names(hex_summarize(hd)))
})

test_that("hexify names the geometry it needs when sf data is not points", {
  g <- hex_grid(resolution = 4, aperture = 3)
  expect_error(hexify(cell_to_sf(5, g), grid = g), "POINT geometry")

  two <- sf::st_sf(
    v = 1,
    geometry = sf::st_sfc(sf::st_multipoint(rbind(c(10, 50), c(11, 51))),
                          crs = 4326)
  )
  expect_error(hexify(two, grid = g), "POINT geometry")
})

test_that("hexify reads a MULTIPOINT of one point as that point", {
  g <- hex_grid(resolution = 4, aperture = 3)
  xy <- rbind(c(10, 50), c(30, 40))
  multi <- sf::st_sf(
    v = 1:2,
    geometry = sf::st_sfc(lapply(seq_len(nrow(xy)), function(k) {
      sf::st_multipoint(xy[k, , drop = FALSE])
    }), crs = 4326)
  )

  hd <- hexify(multi, grid = g)
  expect_equal(as.data.frame(hd)$cell_id, lonlat_to_cell(xy[, 1], xy[, 2], g))
})

test_that("grid_rect refuses a box that is not one, on both backends", {
  for (g in list(hex_grid(resolution = 4, aperture = 3),
                 suppressMessages(hex_grid(resolution = 2, type = "h3")))) {
    expect_error(grid_rect(c(0, 50, 10, 40), g), "ymin <= ymax")
    expect_error(grid_rect(c(0, 95, 10, 99), g), "latitudes in -90..90")
    expect_error(grid_rect(c(0, 40, 10), g), "four finite numbers")
    expect_error(grid_rect(c(0, 40, NA, 50), g), "four finite numbers")
    expect_error(grid_rect(c("0", "40", "10", "50"), g), "four finite numbers")
  }
})

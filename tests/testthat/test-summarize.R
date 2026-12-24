# tests/testthat/test-summarize.R
# Tests for hex_summarize()

test_that("hex_summarize returns cell counts with no expressions", {
  df <- data.frame(lon = c(10, 10, 10.5, 20), lat = c(50, 50, 50.1, 55))
  hd <- hexify(df, lon = "lon", lat = "lat", area_km2 = 1000)
  result <- hex_summarize(hd)

  expect_true(is.data.frame(result))
  expect_true("cell_id" %in% names(result))
  expect_true("n_points" %in% names(result))
  expect_true("cell_cen_lon" %in% names(result))
  expect_true("cell_cen_lat" %in% names(result))
  expect_true("cell_area_km2" %in% names(result))
  expect_equal(sum(result$n_points), nrow(df))
})

test_that("hex_summarize works with tidyeval expressions", {
  df <- data.frame(
    lon = runif(50, 5, 15),
    lat = runif(50, 45, 55),
    temp = rnorm(50, 15, 5)
  )
  hd <- hexify(df, lon = "lon", lat = "lat", area_km2 = 2000)
  result <- hex_summarize(hd, mean_temp = mean(temp))

  expect_true("mean_temp" %in% names(result))
  expect_true(is.numeric(result$mean_temp))
})

test_that("hex_summarize works with .fns argument", {
  df <- data.frame(
    lon = runif(50, 5, 15),
    lat = runif(50, 45, 55),
    temp = rnorm(50, 15, 5)
  )
  hd <- hexify(df, lon = "lon", lat = "lat", area_km2 = 2000)
  result <- hex_summarize(hd, .fns = list(mean_temp = ~mean(.x$temp)))

  expect_true("mean_temp" %in% names(result))
})

test_that("hex_summarize with geometry=TRUE returns sf", {
  skip_if_not_installed("sf")
  df <- data.frame(
    lon = runif(20, 5, 15),
    lat = runif(20, 45, 55)
  )
  hd <- hexify(df, lon = "lon", lat = "lat", area_km2 = 2000)
  result <- hex_summarize(hd, geometry = TRUE)

  expect_true(inherits(result, "sf"))
})

test_that("hex_summarize rejects non-HexData input", {
  expect_error(hex_summarize(data.frame(x = 1)), "HexData")
})

test_that("hex_summarize refuses a summary named like one of its own columns", {
  df <- data.frame(lon = c(10, 10.1, 30), lat = c(50, 50.1, 40), v = c(1, 2, 5))
  hd <- hexify(df, grid = hex_grid(resolution = 4, aperture = 3))

  expect_error(hex_summarize(hd, n_points = sum(v)), "'n_points'")
  expect_error(hex_summarize(hd, .fns = list(cell_area_km2 = ~sum(.x$v))),
               "'cell_area_km2'")
  expect_equal(hex_summarize(hd, total = sum(v))$total, c(3, 5))
})

test_that("hex_summarize names an unnamed expression by its code", {
  df <- data.frame(lon = c(10, 10.1, 30), lat = c(50, 50.1, 40), v = c(1, 2, 5))
  hd <- hexify(df, grid = hex_grid(resolution = 4, aperture = 3))

  result <- hex_summarize(hd, mean(v), total = sum(v))
  expect_identical(names(result)[6:7], c("mean(v)", "total"))
  expect_equal(result[["mean(v)"]], c(1.5, 5))
  expect_equal(result$total, c(3, 5))
})

test_that("hex_summarize names the summary that returns other than one value", {
  df <- data.frame(lon = c(10, 10.1, 30), lat = c(50, 50.1, 40), v = c(1, 2, 5))
  hd <- hexify(df, grid = hex_grid(resolution = 4, aperture = 3))
  first_cell <- as.character(hd$cell_id[1])

  expect_error(hex_summarize(hd, r = range(v)),
               paste0("summary 'r' must return one value per cell; it returned 2 ",
                      "for cell ", first_cell))
  expect_error(hex_summarize(hd, total = sum(v), none = v[0]),
               "summary 'none' must return one value per cell; it returned 0")
  expect_error(hex_summarize(hd, .fns = list(r = function(d) range(d$v))),
               "summary 'r' must return one value per cell")
})

test_that("hex_summarize needs a name for every function in .fns", {
  df <- data.frame(lon = c(10, 30), lat = c(50, 40), v = c(1, 5))
  hd <- hexify(df, grid = hex_grid(resolution = 4, aperture = 3))
  expect_error(hex_summarize(hd, .fns = list(function(d) sum(d$v))), "named list")
  expect_error(hex_summarize(hd, .fns = list(a = function(d) sum(d$v), function(d) 1)),
               "named list")
})

test_that("hex_summarize keeps the type of each summary", {
  df <- data.frame(lon = c(10, 10.1, 30), lat = c(50, 50.1, 40),
                   day = as.Date(c("2020-01-01", "2020-01-03", "2021-05-05")),
                   sp = c("a", "b", "c"))
  hd <- hexify(df, grid = hex_grid(resolution = 4, aperture = 3))
  result <- hex_summarize(hd, last = max(day), first_sp = sp[1])
  expect_s3_class(result$last, "Date")
  expect_identical(result$last, as.Date(c("2020-01-03", "2021-05-05")))
  expect_identical(result$first_sp, c("a", "c"))
})

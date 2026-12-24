test_that("hex_distance() of no cells is no distances", {
  for (g in list(hex_grid(resolution = 3, aperture = 3),
                 suppressMessages(hex_grid(resolution = 2, type = "h3")))) {
    a <- lonlat_to_cell(10, 50, g)
    expect_identical(hex_distance(a[0], a, g), integer(0))
    expect_identical(hex_distance(a, a[0], g), integer(0))
    expect_identical(hex_distance(a[0], a[0], g), integer(0))
  }
  g <- hex_grid(resolution = 3, aperture = 3)
  expect_identical(hex_distance(integer(0), 5, g), integer(0))
})

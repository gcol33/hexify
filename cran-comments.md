## Submission (v0.9.2)

This release fixes the failure in the valgrindExtra additional issue on the
CRAN check page, which Prof Ripley asked on 2026-12-04 to correct before
2027-01-11. It comes 27 days after 0.9.1 for that reason.

`test-ellipsoid.R` compared a grid's orientation bit for bit with the
17-digit literal `58.282525588538995`. The package holds the same literal as
a constant, read when the package is installed; the test's copy was read
under valgrind, where R's parser runs without extended precision, and landed
one unit in the last place away. The test now compares the orientation with
the package's constant, and the decimal value with a tolerance of 1e-14. No
valgrind error in the log comes from hexify's compiled code.

The release also adds `hex_globe_svg()`, which saves a globe as an SVG file
through the suggested package 'hexglobe' (0.2.0 or later); its example runs
only when that version is installed and writes to `tempfile()`.

## R CMD check results

0 errors | 0 warnings | 1 note

The note comes from the incoming feasibility check:

* Days since last update: 27 (see above).

* It lists 'hexglobe' in Suggests as not in a mainstream repository.
  'hexglobe' draws hexify's globes to PNG and SVG files through 'wgpu'; only
  `hex_globe_png(renderer = "wgpu")` and `hex_globe_svg()` use it, after
  `requireNamespace()`, and it is served from https://gcol33.r-universe.dev,
  declared in Additional_repositories.

`hex9_warp_download()` saves a 19 MB data file from the 'libhex9' repository
to `tools::R_user_dir("hexify", "data")` when the user calls it; its example
runs only in an interactive session, and no other function writes outside
`tempdir()` or a file the user names.

## Test environments

* local: Windows 11, R 4.6.0, R CMD check --as-cran (Status: OK)
* win-builder: R-devel (2026-11-17 r90926), R-release (4.6.2), Status: OK

## Downstream dependencies

There are currently no downstream dependencies for this package.

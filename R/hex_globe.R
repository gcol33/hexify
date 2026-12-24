# hex_globe.R
# An interactive globe of a grid, drawn with WebGPU

#' Interactive Globe of a Grid
#'
#' Draws the cells of a grid on a globe that turns under the mouse, rendered
#' on the graphics card through WebGPU. A slider folds the solid the
#' grid is built on into the sphere, and the shader blends the two surfaces.
#' Values given per cell fill the cells through a colour ramp.
#'
#' The cells of an ISEA grid are found per pixel on the graphics card, by the
#' same projection and cell numbering as \code{\link{lonlat_to_cell}}, so the
#' page holds the grid's description and the values rather than the cells'
#' outlines, and a grid of any resolution draws as fast as a coarse one.
#' Hex9 grids are found the same way; on Hex9's own projection
#' (\code{projection = "akw"}) the page also carries the warp field
#' (\code{\link{hex9_warp_download}}), 9.6 MB as a texture.
#' The values sit on the graphics card as a texture laid out like the grid's
#' quads, one block per quad and resolution, which the shader reads at the
#' place it finds a cell. Where the cells shrink below a pixel the fill is
#' read from the grid one resolution coarser, and so on, whose cells take the
#' mean of the values in them, so a fine grid seen whole shows its pattern
#' rather than noise. Borders keep their width at every zoom and fade out
#' where the cells get too small to see. The pointer shows the ID and value
#' of the cell under it. H3 cells are drawn from their outlines.
#'
#' With \code{lambert}, the slider instead follows Lambert's construction of
#' Snyder's projection (see \code{\link{projection_stages}}), on a grid with
#' that projection: from the sphere (0), every point swings about its face's
#' centre down onto the plane touching the sphere there, keeping its distance
#' from the centre (1, Lambert's azimuthal equal-area projection); within
#' that plane it moves to Snyder's azimuth and radius (2); and the plane
#' scales about the sphere's centre onto the face (3), the face of the solid
#' whose faces have the area of theirs on the sphere. The neighbouring faces'
#' planes come apart along the way and meet again on the solid. A menu
#' beside the slider switches between these three steps and one path per
#' point that changes the angle, azimuth and radius together.
#'
#' Drag to turn the globe. Drag with Shift held to turn the view about the
#' line of sight and, in the perspective view, to tilt the camera. The mouse
#' wheel moves the perspective camera closer or zooms the orthographic view.
#' The view starts where the camera arguments, those of the grid's
#' \code{\link[=plot,HexGridInfo,missing-method]{plot}} method, place it.
#'
#' The globe needs the 'htmlwidgets' package and a viewer or browser with
#' WebGPU: Chrome and Edge (on Linux with some graphics cards only), Firefox
#' on Windows and macOS, Safari 26, and RStudio's viewer. Without WebGPU the
#' widget shows a notice instead. The article
#' \url{https://gillescolling.com/hexify/articles/globe.html} lists the
#' versions.
#'
#' @inheritParams plot,HexGridInfo,missing-method
#' @param values Numeric values, one per cell in \code{cells}, filling the
#'   cells. \code{NULL} draws no fill.
#' @param cells Cell IDs to draw. \code{NULL} draws every cell of the grid.
#' @param surface Surface shown first, \code{"sphere"} or \code{"solid"},
#'   the flat faces of the grid's polyhedron; the slider folds one into the
#'   other. An H3 grid
#'   is drawn on the sphere only.
#' @param lambert \code{NULL}, or a number from 0 to 3: the slider follows
#'   Lambert's construction of Snyder's projection, and the globe opens at
#'   that step (0 the sphere, 1 the Lambert points, 2 the nudged points, 3
#'   the faces), in place of \code{surface}. Needs a grid with
#'   \code{projection = "isea"}.
#' @param lambert_path How the points move along the construction:
#'   \code{"steps"}, its three steps one after the other, or \code{"single"},
#'   one path each.
#' @param palette Colours of the ramp from low to high values, or the name of
#'   a palette of \code{\link[grDevices]{hcl.colors}}.
#' @param limits Values at the two ends of the ramp; \code{NULL} uses the
#'   range of \code{values}. Values outside are drawn in the end colours.
#' @param na_fill Fill colour of cells whose value is \code{NA}; \code{NA}
#'   leaves them unfilled.
#' @param smooth Whether the fill of an ISEA grid blends between the values
#'   of neighbouring cells, linearly across the triangles of cell centres,
#'   rather than filling each cell with its own value.
#' @param width,height Size of the widget, as CSS units or pixels.
#' @param elementId Id of the widget's HTML element.
#'
#' @return An htmlwidget.
#'
#' @seealso \code{\link[=plot,HexGridInfo,missing-method]{plot}} for the same
#'   view as a static plot
#'
#' @export
#' @examples
#' if (requireNamespace("htmlwidgets", quietly = TRUE)) {
#'   grid <- hex_grid(resolution = 3, aperture = 3)
#'   hex_globe(grid)
#'   hex_globe(grid, surface = "solid", center = "pacific")
#'
#'   cells <- seq_len(n_cells(grid))
#'   centres <- cell_to_lonlat(cells, grid)
#'   hex_globe(grid, values = centres$lat_deg, palette = "Blue-Red 3")
#'
#'   # Lambert's construction of Snyder's projection, opened at the Lambert
#'   # points
#'   hex_globe(grid, lambert = 1, land = FALSE)
#' }
hex_globe <- function(x,
                      values = NULL,
                      cells = NULL,
                      surface = c("sphere", "solid"),
                      lambert = NULL,
                      lambert_path = c("steps", "single"),
                      center = c(lon = 15, lat = 32),
                      projection = c("orthographic", "perspective"),
                      distance = NULL,
                      tilt = 0,
                      rotation = 0,
                      fov = NULL,
                      land = TRUE,
                      ocean_fill = "#F4F6F8",
                      land_fill = "#C9D0D6",
                      land_border = "#8C969F",
                      land_lwd = 0.4,
                      grid_border = "#0072B2",
                      grid_lwd = 0.8,
                      face_edges = NULL,
                      edge_col = "black",
                      edge_lwd = 1.1,
                      palette = "viridis",
                      limits = NULL,
                      na_fill = NA,
                      smooth = FALSE,
                      step = 0.01,
                      width = NULL,
                      height = NULL,
                      elementId = NULL) {
  if (!requireNamespace("htmlwidgets", quietly = TRUE)) {
    stop("hex_globe() needs the 'htmlwidgets' package. ",
         "Install with: install.packages('htmlwidgets')", call. = FALSE)
  }
  surface <- match.arg(surface)
  projection <- match.arg(projection)
  lambert_path <- match.arg(lambert_path)
  g <- extract_grid(x)
  face_edges <- resolve_surface(surface, face_edges, g)
  stage <- globe_stage(lambert, lambert_path, g)
  camera <- resolve_camera(projection, distance, tilt, rotation, fov)
  icosa <- icosa_arg(g)
  center <- resolve_center(center, icosa)
  land <- surface_land(land)
  arc <- step * atan(2)

  grid <- NULL
  fill <- NULL
  grid_lines <- NULL
  if (!isTRUE(smooth) && !isFALSE(smooth)) {
    stop("smooth must be TRUE or FALSE", call. = FALSE)
  }
  if (is_h3_grid(g)) {
    if (smooth) stop("smooth blends the cells of ISEA grids only", call. = FALSE)
    drawn <- globe_cell_layers(g, cells, values, limits, step)
    fill <- drawn$cells
    grid_lines <- drawn$grid_lines
  } else {
    grid <- globe_grid(g, cells, values, limits, smooth, globe_rgba(na_fill))
  }

  x <- list(
    shader = paste(readLines(system.file("wgsl", "globe.wgsl", package = "hexify")),
                   collapse = "\n"),
    camera = list(
      center = unname(center),
      projection = projection,
      distance = if (is.finite(camera$distance)) camera$distance,
      tilt = tilt,
      rotation = rotation,
      fov = if (!is.na(camera$fov)) camera$fov
    ),
    fold = if (surface == "sphere") 1 else 0,
    stage = stage,
    lift = GLOBE_LIFT,
    foldable = !is_h3_grid(g),
    surface = globe_mesh(cpp_globe_faces(icosa, GLOBE_MESH_SPACING),
                         tri = !is.null(grid)),
    land = if (!is.null(land) && !is.na(land_fill)) {
      globe_mesh(cpp_globe_polygons(icosa, sfc_polygons(land), GLOBE_MESH_SPACING))
    },
    grid = grid,
    cells = fill,
    palette = as.vector(grDevices::col2rgb(ramp_colours(palette), alpha = TRUE)) / 255,
    grid_lines = grid_lines,
    cell_width = sqrt(4 * pi / grid_n_cells(g)),
    land_lines = if (!is.null(land) && !is.na(land_border)) {
      globe_lines(land_surface_paths(land, arc, icosa))
    },
    edge_lines = if (face_edges) globe_lines(edge_surface_paths(arc, icosa)),
    style = list(
      ocean_fill = globe_rgba(ocean_fill),
      land_fill = globe_rgba(land_fill),
      land_border = globe_rgba(land_border),
      land_lwd = land_lwd,
      grid_border = globe_rgba(grid_border),
      grid_lwd = grid_lwd,
      edge_col = globe_rgba(edge_col),
      edge_lwd = edge_lwd,
      na_fill = globe_rgba(na_fill)
    )
  )

  widget <- htmlwidgets::createWidget(
    "hex_globe", x, width = width, height = height, package = "hexify",
    elementId = elementId,
    sizingPolicy = htmlwidgets::sizingPolicy(
      defaultWidth = 640, defaultHeight = 640, padding = 0,
      browser.fill = TRUE
    )
  )
  # The grid and its cells as given, which hex_globe_svg() draws as paths
  # where the widget finds an ISEA grid's cells per pixel; htmlwidgets sends
  # only `x` to the browser.
  widget$given <- list(grid = g, cells = cells, values = values, limits = limits,
                       smooth = smooth, step = step)
  widget
}

#' Save a Globe as a PNG Image
#'
#' Draws a globe made by \code{\link{hex_globe}} with the same WebGPU
#' shader and pipelines the widget uses, and saves the view it opens with,
#' without its controls, as a PNG file. The image is drawn on the graphics
#' card and read back from it, so it is the same on a machine without a
#' display. Pixels off the globe are transparent.
#'
#' \code{renderer = "wgpu"} draws through 'wgpu', the 'Rust' implementation
#' of WebGPU, in the 'hexglobe' package, with no browser.
#' \code{renderer = "chrome"} draws in headless Chrome, which needs the
#' 'chromote' and 'htmlwidgets' packages and a Chromium browser, such as
#' Chrome or Edge, that \code{chromote::find_chrome()} finds; the browser is
#' started with its GPU, which WebGPU draws on.
#'
#' @param widget A globe from \code{\link{hex_globe}}.
#' @param file Path of the PNG file to write.
#' @param width,height Size of the view in CSS pixels.
#' @param scale Image pixels per CSS pixel; 2 draws the view at twice the
#'   resolution.
#' @param timeout Seconds to wait for the globe to be drawn in Chrome.
#' @param renderer \code{"wgpu"} or \code{"chrome"}, as above.
#' @param background Colour behind the globe, or \code{NULL} for a clear
#'   background; drawn by \code{renderer = "wgpu"}.
#'
#' @return \code{file}, invisibly.
#'
#' @seealso \code{\link[=plot,HexGridInfo,missing-method]{plot}} for a static
#'   plot that needs no graphics card
#'
#' @export
#' @examples
#' # Drawing needs the hexglobe package and a GPU adapter
#' if (requireNamespace("hexglobe", quietly = TRUE) && interactive()) {
#'   grid <- hex_grid(resolution = 3, aperture = 3)
#'   globe <- hex_globe(grid, surface = "solid", center = "pacific")
#'   hex_globe_png(globe, tempfile(fileext = ".png"), scale = 2)
#' }
hex_globe_png <- function(widget, file, width = 800, height = 800, scale = 1,
                          timeout = 30, renderer = c("wgpu", "chrome"),
                          background = NULL) {
  check_globe_widget(widget)
  renderer <- match.arg(renderer)
  pkgs <- if (renderer == "wgpu") "hexglobe" else c("chromote", "htmlwidgets")
  for (pkg in pkgs) {
    need_globe_package(pkg, paste0("hex_globe_png(renderer = \"", renderer, "\")"))
  }
  if (renderer == "wgpu") {
    scene <- globe_scene(widget$x, width, height, scale, background)
    hexglobe::write_png(hexglobe::render_scene(scene), file)
    return(invisible(file))
  }
  if (!is.null(background)) {
    stop("background is drawn by renderer = \"wgpu\"", call. = FALSE)
  }
  png <- globe_in_chrome(widget, width, height, scale, timeout, function(session, read) {
    read("document.querySelector('.hexify-globe').hexGlobe.snapshot()")
  })
  writeBin(cpp_base64_decode(png), file)
  invisible(file)
}

#' Save a globe as an SVG file
#'
#' Draws a globe from \code{\link{hex_globe}} as an SVG drawing, in the view
#' the widget opens with: the ocean, the land, the cells and every line as
#' vector paths, placed and projected as the widget's shader places them.
#' The drawing is made on the CPU by the 'hexglobe' package and needs no
#' graphics card or browser.
#'
#' The cells of an ISEA grid, which the widget finds per pixel, are drawn as
#' one path per colour and their borders as polylines, so the file grows
#' with the number of cells drawn. Borders fade out where the cells shrink
#' below a few pixels, as in the widget. Values blended across cells
#' (\code{smooth = TRUE}) have no vector form and are refused;
#' \code{\link{hex_globe_png}} draws them.
#'
#' @param widget A globe from \code{\link{hex_globe}}.
#' @param file Path of the SVG file to write.
#' @param width,height Size of the drawing in pixels.
#' @param background Colour behind the globe, or \code{NULL} for none.
#'
#' @return \code{file}, invisibly.
#'
#' @seealso \code{\link{hex_globe_png}} for the same view as a PNG image
#'
#' @export
#' @examples
#' if (requireNamespace("hexglobe", quietly = TRUE) &&
#'     utils::packageVersion("hexglobe") >= "0.2.0") {
#'   grid <- hex_grid(resolution = 2, aperture = 3)
#'   globe <- hex_globe(grid, land = FALSE)
#'   hex_globe_svg(globe, tempfile(fileext = ".svg"), width = 300, height = 300)
#' }
hex_globe_svg <- function(widget, file, width = 800, height = 800, background = NULL) {
  check_globe_widget(widget)
  need_globe_package("hexglobe", "hex_globe_svg()", "0.2.0")
  x <- widget$x
  if (!is.null(x$grid)) {
    given <- widget$given
    if (isTRUE(given$smooth)) {
      stop("smooth blends the values across cells per pixel, which an SVG ",
           "cannot draw; hex_globe_png() draws it", call. = FALSE)
    }
    x[c("cells", "grid_lines")] <- globe_cell_layers(given$grid, given$cells, given$values,
                                                     given$limits, given$step)
    x["grid"] <- list(NULL)
  }
  svg <- hexglobe::render_svg(globe_scene(x, width, height, 1, background))
  writeLines(svg, file, sep = "", useBytes = TRUE)
  invisible(file)
}

#' Stop unless `widget` is a globe from hex_globe()
#' @noRd
check_globe_widget <- function(widget) {
  if (!inherits(widget, "hex_globe")) {
    stop("widget must be a globe from hex_globe()", call. = FALSE)
  }
}

#' Stop unless package `pkg` (at `version` or later) is installed, naming
#' the call that needs it and how to install it
#' @noRd
need_globe_package <- function(pkg, caller, version = NULL) {
  ok <- requireNamespace(pkg, quietly = TRUE) &&
    (is.null(version) || utils::packageVersion(pkg) >= version)
  if (ok) return(invisible())
  install <- if (pkg == "hexglobe") {
    paste0("install.packages('hexglobe', repos = c('https://gcol33.r-universe.dev', ",
           "getOption('repos')))")
  } else {
    paste0("install.packages('", pkg, "')")
  }
  stop(caller, " needs the '", pkg, "' package",
       if (!is.null(version)) paste0(" (", version, " or later)"),
       ". Install with: ", install, call. = FALSE)
}

#' The globe's place along Lambert's construction, as the widget reads it:
#' the step `t` it opens at, its `path` (0 three steps, 1 one path), R',
#' the `scale` R' / cos(g) from the inscribed solid to the one whose faces
#' have the area of theirs on the sphere, the `extent` 1 / cos(g), the
#' farthest the points reach from the centre (a vertex of the nudged face),
#' and the face centres, four numbers each, padded to 20 faces; NULL without
#' `lambert`
#' @noRd
globe_stage <- function(lambert, path, g) {
  if (is.null(lambert)) return(NULL)
  if (!is.numeric(lambert) || length(lambert) != 1L || !is.finite(lambert) ||
      lambert < 0 || lambert > 3) {
    stop("lambert must be NULL or a number from 0 to 3", call. = FALSE)
  }
  if (is_h3_grid(g)) {
    stop("lambert follows the construction of an ISEA grid's projection; ",
         "an H3 grid is built on a projection of its own", call. = FALSE)
  }
  check_lambert_grid(g)
  p <- cpp_globe_projection(icosa_arg(g))
  r1 <- p$constants[[7]]
  cos_g <- p$constants[[2]]
  centres <- numeric(80)
  for (f in seq_len(p$n_faces)) centres[4 * (f - 1) + 1:3] <- p$faces[16 * (f - 1) + 1:3]
  list(t = lambert, path = if (path == "single") 1L else 0L, r1 = r1,
       scale = r1 / cos_g, extent = 1 / cos_g, centres = centres)
}

#' The frame of a globe's view (view_frame()), holding the points out to
#' `extent` sphere radii from the centre along Lambert's construction: the
#' rim of the sphere of that radius seen from a perspective camera outside
#' it, else the sphere's frame widened by `extent`; a given field of view
#' keeps its frame. The widget's `currentView()` frames the same way.
#' @noRd
globe_frame <- function(view, fov, extent = NULL) {
  if (is.null(extent) || !is.na(fov)) return(view_frame(view, fov))
  if (!is.null(view$eye) && extent * view$horizon < 0.95) {
    return(view_frame(view, fov, horizon_ring(view, 721L, extent)))
  }
  frame <- view_frame(view, fov)
  frame[3] <- frame[3] * extent
  frame
}

#' A globe as hexglobe::render_scene() draws it
#'
#' The widget's layers, in the widget's drawing order (`buildLayers()` in
#' inst/htmlwidgets/hex_globe.js), each with its uniform and buffers as raw
#' vectors, and the camera of the view the widget opens with, for an image
#' of `width` by `height` CSS pixels at `scale` pixels each. A mesh shared by
#' two layers is one raw vector, which the renderer uploads once.
#' @noRd
globe_scene <- function(x, width, height, scale, background = NULL) {
  w <- as.integer(round(width * scale))
  h <- as.integer(round(height * scale))
  s <- x$style
  b64 <- function(text) if (!is.null(text)) cpp_base64_decode(text)
  meshes <- list()
  mesh <- function(name) {
    if (is.null(meshes[[name]])) {
      m <- x[[name]]
      meshes[[name]] <<- list(pos = b64(m$position), item = b64(m$item),
                              tri = b64(m$tri), index = b64(m$index),
                              count = m$n_index)
    }
    meshes[[name]]
  }
  palette <- le32(x$palette, "f32")
  none <- le32(numeric(4), "f32")
  clear <- numeric(4)

  uniform <- function(color, lift, width, shaded, ramped, fade = 0) {
    le32(c(color, lift, width * scale, shaded, ramped, fade * scale, 0, 0, 0), "f32")
  }
  mesh_layer <- function(name, lift, color, kind, values = NULL) {
    if (is.null(x[[name]]) || is.null(color)) return(NULL)
    c(mesh(name), list(kind = kind,
                       uniform = uniform(color, lift, 0, TRUE, !is.null(values)),
                       values = if (is.null(values)) none else values,
                       ramp = if (is.null(values)) none else palette))
  }
  line_layer <- function(lines, lift, color, width, fade = 0) {
    if (is.null(lines) || is.null(color) || lines$n_segment == 0 || !isTRUE(width > 0)) {
      return(NULL)
    }
    list(kind = 3L, count = lines$n_segment,
         uniform = uniform(color, lift, width, FALSE, FALSE, fade),
         points = b64(lines$position), segment = b64(lines$segment))
  }
  grid_layer <- function(g) {
    color <- s$grid_border
    c(mesh("surface"), list(
      kind = 2L,
      uniform = uniform(color %||% clear, x$lift$cells,
                        if (is.null(color)) 0 else s$grid_lwd, TRUE, g$valued),
      ramp = palette,
      grid = b64(g$uniform),
      textures = lapply(g$textures, function(t) {
        list(binding = t$binding, format = t$format, dimension = t$dimension,
             size = t$size, data = b64(t$data))
      })
    ))
  }

  layers <- list(
    mesh_layer("surface", x$lift$ocean, s$ocean_fill, 0L),
    mesh_layer("land", x$lift$land, s$land_fill, 0L),
    if (!is.null(x$grid)) grid_layer(x$grid),
    if (!is.null(x$cells)) {
      mesh_layer("cells", x$lift$cells, s$na_fill %||% clear, 1L, b64(x$cells$values))
    },
    line_layer(x$grid_lines, x$lift$grid, s$grid_border, s$grid_lwd, x$cell_width),
    line_layer(x$land_lines, x$lift$coast, s$land_border, s$land_lwd),
    line_layer(x$edge_lines, x$lift$edges, s$edge_col, s$edge_lwd)
  )
  list(shader = x$shader, camera = globe_camera_uniform(x, w, h), width = w,
       height = h, layers = Filter(Negate(is.null), layers),
       background = if (!is.null(background)) le32(globe_rgba(background), "f32"))
}

#' The Camera uniform of globe.wgsl for the view a globe opens with
#'
#' The view of surface_view() and its frame from view_frame(), widened along
#' Lambert's construction to the points' extent, and the construction's
#' step, as the widget's `writeCamera()` lays them out, for an image of `w`
#' by `h` pixels: 112 32-bit floats.
#' @noRd
globe_camera_uniform <- function(x, w, h) {
  cam <- x$camera
  persp <- cam$projection == "perspective"
  view <- surface_view(c(lon = cam$center[1], lat = cam$center[2]),
                       distance = if (persp) cam$distance %||% 3 else Inf,
                       tilt = if (persp) cam$tilt else 0,
                       rotation = cam$rotation)
  st <- x$stage
  frame <- globe_frame(view, if (persp && !is.null(cam$fov)) cam$fov else NA, st$extent)
  eye <- view$eye
  le32(c(view$cam[, 1], 0, view$cam[, 2], 0, view$cam[, 3], 0,
         if (is.null(eye)) c(0, 0, 0, 0) else c(eye, 1),
         frame, view$scale,
         w, h,
         if (is.null(eye)) c(0, 1) else c(view$near, sqrt(sum(eye^2)) + 1.5),
         view$light, x$fold,
         if (is.null(st)) numeric(84) else c(st$t, st$path + 1, st$r1, st$scale, st$centres)),
       "f32")
}

#' The Grid uniform of globe.wgsl: 1296 32-bit words, the face and edge
#' tables padded to the largest solid's and the levels to 32
#'
#' `levels` has a row per level of the table, finest first, with the columns
#' of cpp_globe_table()'s `levels`; `table` is that table, NULL for none,
#' when level 0 is the frame alone.
#' @noRd
globe_grid_uniform <- function(projection, frame, levels, table, all, valued, smooth,
                               per_quad, na_fill, ramp_map) {
  out <- raw(5184)
  put <- function(word, bytes) out[4 * word + seq_along(bytes)] <<- bytes
  put(0, le32(projection$constants[1:12], "f32"))
  put(12, le32(c(all, valued, smooth, projection$n_faces), "u32"))
  put(16, le32(c(per_quad, if (is.null(table)) 0 else nrow(levels),
                 isTRUE(table$keyed)), "u32"))
  if (!is.null(table)) put(20, le32(c(table$m, table$seed, table$buckets), "u32"))
  put(23, le32(as.numeric(frame$vertex_cells), "u32"))
  put(24, le32(na_fill %||% numeric(4), "f32"))
  put(28, le32(ramp_map %||% numeric(4), "f32"))
  put(32, le32(projection$faces, "f32"))
  put(352, le32(projection$edges, "i32"))
  if (is.null(levels)) {
    levels <- cbind(dim = frame$dim, index = frame$index, c = frame$c,
                    ga = frame$generator[1], gb = frame$generator[2], pr = 0, pc = 0,
                    hp = 0, wp = 0, base = 0, n_cells = as.numeric(frame$n_cells),
                    coset = frame$coset)
  }
  for (k in seq_len(nrow(levels))) {
    L <- levels[k, ]
    base_hi <- floor(L[["base"]] / 2^32)
    word <- 784 + 16 * (k - 1)
    put(word, le32(L[c("dim", "index", "c", "hp")], "u32"))
    put(word + 4, le32(L[c("ga", "gb", "pr", "pc")], "i32"))
    put(word + 8, le32(c(L[["wp"]], base_hi, L[["base"]] - base_hi * 2^32, L[["coset"]]),
                       "u32"))
    put(word + 12, le32(c(sqrt(4 * pi / L[["n_cells"]]), 0, 0, 0), "f32"))
  }
  out
}

#' The textures of globe.wgsl's cell table, as the widget and hexglobe make
#' them: the table's words, the perfect hash's keys and its offsets, one
#' word each where there is no table or no hash; and Hex9's warp field
#' (cpp_hex9_warp_texture()) for a grid on projection "akw", one word
#' otherwise
#' @noRd
globe_textures <- function(table, warp = NULL) {
  one <- function(words) cpp_base64_buffer(words, "u32")
  texture <- function(binding, format, dimension, size, data) {
    list(binding = binding, format = format, dimension = dimension,
         size = as.integer(size), data = data)
  }
  keyed <- isTRUE(table$keyed)
  list(
    texture(6L, "r32uint", "2d-array", table$size %||% c(1, 1, 1),
            table$values %||% one(2^32 - 1)),
    texture(7L, "rg32uint", "2d-array", if (keyed) table$size else c(1, 1, 1),
            if (keyed) table$keys else one(c(2^32 - 1, 2^32 - 1))),
    texture(8L, "r32uint", "2d", c(table$offsets_size %||% c(1, 1), 1),
            table$offsets %||% one(0)),
    texture(9L, "r32uint", "2d", c(warp$size %||% c(1, 1), 1), warp$data %||% one(0))
  )
}

#' Numbers as little-endian 32-bit floats ("f32"), signed ("i32") or unsigned
#' ("u32") integers; integers are written as their two 16-bit halves, as R's
#' integers stop short of 2^31
#' @noRd
le32 <- function(x, type) {
  x <- as.numeric(x)
  if (type == "f32") return(writeBin(x, raw(), size = 4L, endian = "little"))
  x <- x %% 2^32
  writeBin(as.integer(rbind(x %% 65536, x %/% 65536)), raw(), size = 2L,
           endian = "little")
}

#' Open a globe in headless Chrome, with its GPU, wait until it is drawn and
#' call `f(session, read)`, where `read(js)` evaluates JavaScript in the page
#' (awaiting a promise) and returns its value. A browser that does not answer
#' within `timeout` seconds, or whose WebGPU finds no graphics adapter, is
#' closed and another launched, up to `launches` in all: Chrome sometimes
#' starts without serving its debugging port, and on machines with two GPUs
#' its GPU process sometimes starts without one.
#' @noRd
globe_in_chrome <- function(widget, width, height, scale, timeout, f,
                            launches = 3) {
  dir <- tempfile("hex_globe_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  html <- file.path(dir, "globe.html")
  widget$width <- width
  widget$height <- height
  htmlwidgets::saveWidget(widget, html, selfcontained = FALSE, libdir = "lib")
  url <- paste0("file:///", normalizePath(html, winslash = "/"))

  args <- c(setdiff(chromote::default_chrome_args(), "--disable-gpu"),
            "--enable-unsafe-webgpu")
  for (launch in seq_len(launches)) {
    opened <- tryCatch(chrome_page(args, url, width, height, scale, timeout),
                       error = function(e) conditionMessage(e))
    if (is.character(opened)) {
      if (launch < launches) next
      stop("Chrome did not answer in ", launches, " launches: ", opened,
           call. = FALSE)
    }
    page <- tryCatch(globe_page(opened$session, timeout),
                     error = function(e) {
                       opened$browser$close()
                       stop(e)
                     })
    if (page$state != "no-adapter" || launch == launches) break
    opened$browser$close()
  }
  on.exit(opened$browser$close(), add = TRUE)
  if (page$state != "drawn") {
    stop("the globe could not be drawn: ", page$message, call. = FALSE)
  }
  f(page$session, page$read)
}

#' Launch Chrome and load the page at `url`, giving Chrome `timeout` seconds
#' to answer each step. A browser that fails on the way is closed; the
#' connection warnings that come with such a failure repeat its error.
#' @return List of the `browser` and the page's `session`
#' @noRd
chrome_page <- function(args, url, width, height, scale, timeout) {
  old <- options(chromote.timeout = timeout, timeout = max(1, ceiling(timeout)))
  on.exit(options(old))
  chrome <- suppressWarnings(chromote::Chrome$new(args = args))
  tryCatch({
    browser <- suppressWarnings(chromote::Chromote$new(browser = chrome))
    browser$default_timeout <- timeout
    session <- browser$new_session(width = width, height = height)
    session$Emulation$setDeviceMetricsOverride(
      width = width, height = height, deviceScaleFactor = scale, mobile = FALSE
    )
    session$Page$navigate(url)
    list(browser = browser, session = session)
  }, error = function(e) {
    chrome$close(wait = TRUE)
    stop(e)
  })
}

#' Wait until the globe of the page in `session` is drawn. `state` is "drawn", "no-adapter" or "failed", with the
#' widget's `message` when it is not drawn.
#' @noRd
globe_page <- function(session, timeout) {
  read <- function(js) {
    r <- session$Runtime$evaluate(js, awaitPromise = TRUE, returnByValue = TRUE,
                                  timeout_ = timeout)
    if (!is.null(r$exceptionDetails)) {
      stop("in the page: ", r$exceptionDetails$text, " ",
           r$exceptionDetails$exception$description, call. = FALSE)
    }
    r$result$value
  }
  state <- ""
  deadline <- Sys.time() + timeout
  while (Sys.time() < deadline) {
    state <- read("(document.querySelector('.hexify-globe') || {dataset: {}}).dataset.state || ''")
    if (state %in% c("drawn", "failed")) break
    Sys.sleep(0.1)
  }
  if (!state %in% c("drawn", "failed")) {
    stop("the globe was not drawn within ", timeout, " seconds", call. = FALSE)
  }
  message <- ""
  if (state == "failed") {
    message <- read("document.querySelector('.hexify-globe').dataset.message")
    if (identical(read("document.querySelector('.hexify-globe').dataset.reason"),
                  "no-adapter")) {
      state <- "no-adapter"
    }
  }
  list(session = session, read = read, state = state, message = message)
}

#' Cells of points found by the globe's shader, for testing it against
#' lonlat_to_cell(): a data frame of each point's cell `id`, the `word` the
#' cells' table holds for it (2^32 - 1 for none) and the `flags` of
#' spot_record() in globe.wgsl. The points go to the GPU as 32-bit floats;
#' `xyz` are their unit vectors as the GPU reads them. `...` goes to
#' hex_globe(), such as the values and cells the table holds.
#' @noRd
globe_shader_cells <- function(grid, xyz, ..., timeout = 120) {
  widget <- hex_globe(grid, land = FALSE, face_edges = FALSE, ...)
  chunks <- split(seq_len(nrow(xyz)), ceiling(seq_len(nrow(xyz)) / 2e5))
  out <- globe_in_chrome(widget, 64, 64, 1, timeout, function(session, read) {
    lapply(chunks, function(k) {
      b64 <- cpp_base64_buffer(as.vector(t(xyz[k, , drop = FALSE])), "f32")
      read(paste0("document.querySelector('.hexify-globe').hexGlobe.locate('", b64,
                  "').then(ids => Array.from(ids).join(','))"))
    })
  })
  m <- matrix(as.numeric(unlist(strsplit(unlist(out), ",", fixed = TRUE))), nrow = 3)
  id <- m[1, ]
  # The shader names a Hex9 cell by its key, its place in the quads
  if (is_hex9_grid(grid)) {
    lv <- isea_levels(grid@aperture, grid@resolution)
    id <- as.numeric(cpp_globe_key_cells(icosa_arg(grid), as_cell_id(id), lv$resolution,
                                         lv$aperture, lv$ap_seq))
  }
  data.frame(id = id, word = m[2, ], flags = m[3, ])
}

#' An ISEA grid as the widget reads it to find each pixel's cell
#'
#' The Grid uniform (see globe_grid_uniform()) and the textures of the
#' cells' table (cpp_globe_table()), base64. Values fill a table at the
#' grid's resolution and every coarser one; cells given without values fill
#' it at the grid's resolution, to mark them drawn. With no cells given every
#' cell is drawn, and with no values either there is no table.
#' @noRd
globe_grid <- function(g, cells, values, limits, smooth = FALSE, na_fill = NULL) {
  lv <- isea_levels(g@aperture, g@resolution)
  icosa <- icosa_arg(g)
  frame <- cpp_globe_frame(icosa, lv$resolution, lv$aperture, lv$ap_seq)
  # The shader reads a point to 32-bit float precision, a few millionths of
  # a radian; past this quad side its cells are finer than that.
  if (frame$dim >= 2^24) {
    stop("hex_globe() draws ISEA grids up to aperture 3 resolution 30, ",
         "aperture 4 resolution 23, aperture 7 resolution 16 and aperture 9 ",
         "resolution 14; this grid's cells are finer than the graphics card's ",
         "32-bit floats resolve", call. = FALSE)
  }
  all <- is.null(cells)
  valued <- !is.null(values)
  levels <- if (valued) {
    lapply(g@resolution:0, function(r) isea_levels(g@aperture, r))
  } else {
    list(lv)
  }
  table <- NULL
  map <- if (valued) ramp_map(values, limits)
  if (all && valued) {
    check_values(values, as.numeric(frame$n_cells))
    table <- cpp_globe_table(icosa, levels, bit64::integer64(0), as.numeric(values), TRUE,
                             map)
  } else if (!all) {
    cells <- as_cell_id(cells, "cells")
    if (anyNA(cells) || any(cells < 1L | cells > frame$n_cells)) {
      stop("cells must be cell IDs of the grid, from 1 to ",
           as.character(frame$n_cells), call. = FALSE)
    }
    if (anyDuplicated(cells)) stop("cells must not repeat", call. = FALSE)
    if (valued) check_values(values, length(cells))
    table <- cpp_globe_table(icosa, levels, cells,
                             if (valued) as.numeric(values) else numeric(0), FALSE,
                             map %||% numeric(0))
  }
  list(
    uniform = cpp_base64_bytes(
      globe_grid_uniform(cpp_globe_projection(icosa), frame, table$levels, table, all,
                         valued, smooth, split_u64(frame$per_quad), na_fill, map)),
    textures = globe_textures(table,
                              if (identical(grid_projection(g), "akw")) cpp_hex9_warp_texture()),
    hex9 = if (!is.null(frame$hex9)) {
      c(frame$hex9, list(per_quad = split_u64(frame$per_quad), dim = frame$dim,
                         index = frame$index, c = frame$c, coset = frame$coset))
    },
    all = all,
    valued = valued,
    levels = table$levels,
    given = table$given,
    keyed = isTRUE(table$keyed),
    ramp_map = map
  )
}

#' Non-negative integer64 values as their high and low 32-bit words,
#' interleaved, each as a double
#' @noRd
split_u64 <- function(x) {
  word <- bit64::as.integer64(2^32)
  hi <- x %/% word
  as.vector(rbind(as.numeric(hi), as.numeric(x - hi * word)))
}

#' H3 cells filled as one mesh of the sphere, item k being cell k of `cells`;
#' their edges are great-circle arcs, so each is a polygon of the sphere
#' @noRd
h3_surface_mesh <- function(cells, max_len) {
  rings <- lapply(cpp_h3_cellToBoundary(as.character(cells)), function(b) {
    b <- lonlat_ring_coords(b)
    if (any(b[1, ] != b[nrow(b), ])) b <- rbind(b, b[1, ])
    list(b)
  })
  cpp_globe_polygons(numeric(0), rings, max_len)
}

#' A grid's cells as the widget draws an H3 grid's: their fill, a mesh with
#' item k cell k of `cells` and its ramp position, when `values` are given,
#' and their boundaries as paths
#' @noRd
globe_cell_layers <- function(g, cells, values, limits, step) {
  cells <- grid_cells(g, cells)
  fill <- NULL
  if (!is.null(values)) {
    mesh <- if (is_h3_grid(g)) {
      h3_surface_mesh(cells, GLOBE_MESH_SPACING)
    } else {
      isea_surface_mesh(g, cells, step)
    }
    fill <- c(globe_mesh(mesh),
              values = cpp_base64_buffer(ramp_position(values, cells, limits), "f32"))
  }
  list(cells = fill, grid_lines = globe_lines(grid_surface_paths(g, cells, step)))
}

#' ISEA cells filled as one mesh of the sphere, item k being cell k of
#' `cells`: each cell's boundary from cpp_cell_surface_paths(), whose steps
#' are short enough that the great circles between its points follow it
#' @noRd
isea_surface_mesh <- function(g, cells, step) {
  icosa <- icosa_arg(g)
  paths <- grid_surface_paths(g, cells, step)
  ll <- xyz_to_lonlat(paths[, c("sphere_x", "sphere_y", "sphere_z"), drop = FALSE], icosa)
  rings <- lapply(split(seq_len(nrow(paths)), paths[, "cell"]), function(rows) {
    b <- ll[rows, , drop = FALSE]
    b <- b[c(TRUE, rowSums(abs(diff(b))) > 0), , drop = FALSE]
    if (any(b[1, ] != b[nrow(b), ])) b <- rbind(b, b[1, ])
    list(lonlat_ring_coords(b))
  })
  cpp_globe_polygons(icosa, unname(rings), GLOBE_MESH_SPACING)
}

#' Coastlines placed on the faces, one path per ring
#' @noRd
land_surface_paths <- function(land, max_angle, icosa) {
  rings <- unlist(sfc_polygons(land), recursive = FALSE)
  path <- rep(seq_along(rings), vapply(rings, nrow, integer(1)))
  ll <- do.call(rbind, rings)
  cpp_sphere_paths_on_faces(icosa, ll[, 1], ll[, 2], path, max_angle)
}

#' The solid's edges placed on the faces, one path per edge
#' @noRd
edge_surface_paths <- function(max_angle, icosa) {
  solid <- icosa_solid(icosa)
  V <- solid$vertices
  ends <- as.vector(t(solid$edges[, c("v1", "v2")]))
  ll <- vec_lonlat(V[ends, ], icosa)
  cpp_sphere_paths_on_faces(icosa, ll[, 1], ll[, 2],
                            rep(seq_len(nrow(solid$edges)), each = 2L), max_angle)
}

#' Values must be numbers, one per cell
#' @noRd
check_values <- function(values, n) {
  if (!is.numeric(values) || length(values) != n) {
    stop("values must be numeric, one per cell (", n, ")", call. = FALSE)
  }
}

#' Where values sit along the colour ramp: a value v at
#' `clamp((v - m[1]) * m[2] + m[3], 0, 1)`, the limits at its two ends, or
#' halfway when they coincide
#' @noRd
ramp_map <- function(values, limits) {
  if (is.null(limits)) {
    limits <- suppressWarnings(c(min(values, na.rm = TRUE), max(values, na.rm = TRUE)))
    if (identical(limits, c(Inf, -Inf))) limits <- c(0, 1)
  }
  if (!is.numeric(limits) || length(limits) != 2L || anyNA(limits)) {
    stop("limits must be two numbers", call. = FALSE)
  }
  span <- limits[2] - limits[1]
  if (span == 0) c(limits[1], 0, 0.5) else c(limits[1], 1 / span, 0)
}

#' Positions of values along the colour ramp: 0 to 1, -1 for NA
#' @noRd
ramp_position <- function(values, cells, limits) {
  check_values(values, length(cells))
  m <- ramp_map(values, limits)
  pos <- pmin(pmax((values - m[1]) * m[2] + m[3], 0), 1)
  pos[is.na(values)] <- -1
  pos
}

#' The 256 colours of a ramp
#' @noRd
ramp_colours <- function(palette) {
  key <- function(p) tolower(gsub("[^[:alnum:]]", "", p))
  if (length(palette) == 1L && key(palette) %in% key(grDevices::hcl.pals())) {
    return(grDevices::hcl.colors(256, palette))
  }
  if (length(palette) < 2L) {
    stop("palette must name a grDevices::hcl.colors() palette or give at ",
         "least two colours", call. = FALSE)
  }
  grDevices::colorRampPalette(palette, alpha = TRUE)(256)
}

#' A colour as red, green, blue and alpha from 0 to 1; NULL for NA
#' @noRd
globe_rgba <- function(col) {
  if (is.null(col) || is.na(col)) return(NULL)
  as.vector(grDevices::col2rgb(col, alpha = TRUE)) / 255
}

#' A mesh as the widget reads it: per vertex its solid and sphere
#' positions and its face (seven 32-bit floats) and item (from 0), with `tri`
#' also its triangle coordinates on its face, and the triangles' vertex
#' indices, each as base64 text
#' @noRd
globe_mesh <- function(m, tri = FALSE) {
  pos <- rbind(matrix(m$solid, nrow = 3L), matrix(m$sphere, nrow = 3L), m$face)
  list(
    position = cpp_base64_buffer(as.vector(pos), "f32"),
    item = cpp_base64_buffer(m$item - 1L, "u32"),
    tri = if (tri) cpp_base64_buffer(m$tri, "f32"),
    index = cpp_base64_buffer(m$index, "u32"),
    n_index = length(m$index)
  )
}

#' Paths as the widget reads them: per point its solid and sphere
#' positions and its face (seven 32-bit floats), and the first point (from 0)
#' of every segment between two points of one path on one face; a path
#' crossing an edge has a point on each face there, which the faces' planes
#' part along Lambert's construction. A path with sphere positions only, as
#' an H3 cell's, takes them for both surfaces and face 0.
#' @noRd
globe_lines <- function(paths) {
  n <- nrow(paths)
  if (n < 2L) return(NULL)
  sphere <- paths[, c("sphere_x", "sphere_y", "sphere_z"), drop = FALSE]
  solid <- paths[, c("solid_x", "solid_y", "solid_z"), drop = FALSE]
  if (anyNA(solid)) solid <- sphere
  face <- paths[, "face"]
  face[is.na(face)] <- 0
  segment <- which(paths[-1L, "cell"] == paths[-n, "cell"] &
                     face[-1L] == face[-n]) - 1L
  list(
    position = cpp_base64_buffer(as.vector(t(cbind(solid, sphere, face))), "f32"),
    segment = cpp_base64_buffer(segment, "u32"),
    n_segment = length(segment)
  )
}

test_that("aa_colors returns named character vector", {
  colors <- aa_colors()
  expect_type(colors, "character")
  expect_true(all(nzchar(names(colors))))
  expect_length(colors, 23)
})

test_that("aa_colors includes standard amino acids", {
  colors <- aa_colors()
  standard <- c(
    "Ala",
    "Arg",
    "Asn",
    "Asp",
    "Cys",
    "Gln",
    "Glu",
    "Gly",
    "His",
    "Ile",
    "Leu",
    "Lys",
    "Met",
    "Phe",
    "Pro",
    "Ser",
    "Thr",
    "Trp",
    "Tyr",
    "Val"
  )
  expect_true(all(standard %in% names(colors)))
})

test_that("aa_colors includes special amino acids", {
  colors <- aa_colors()
  expect_true(all(c("fMet", "Ile2", "SeC") %in% names(colors)))
})

test_that("aa_colors() without a set returns the original colors", {
  expect_equal(aa_colors(), aa_colors("original"))
  expect_equal(aa_colors()[["Ala"]], "#D5F6E2")
  expect_equal(aa_colors()[["SeC"]], "#FFC000")
})

test_that("every set colors the same amino acids as the original", {
  for (set in c("sorbet", "candy", "lagoon", "okabe-orchard", "stallion")) {
    colors <- aa_colors(set)
    expect_named(colors, names(aa_colors()))
    expect_match(colors, "^#[0-9A-F]{6}$")
    expect_length(unique(colors), 20)
    expect_equal(
      unname(colors[c("fMet", "Ile2", "SeC")]),
      unname(colors[c("Met", "Ile", "Ser")])
    )
  }
})

test_that("aa_colors() lists the sets when given an unknown one", {
  expect_snapshot(aa_colors("jewel"), error = TRUE)
})

test_that("aa_shapes() differ within each chemical group", {
  shapes <- aa_shapes()
  expect_named(shapes, names(aa_colors()))
  expect_setequal(shapes, 21:25)
  expect_setequal(
    c(unlist(aa_groups()), names(modified_aa())),
    names(aa_colors())
  )
  for (group in aa_groups()) {
    expect_equal(anyDuplicated(shapes[group]), 0)
  }
})

aa_plot <- function(aa, ...) {
  data <- data.frame(aa = aa, x = seq_along(aa))
  ggplot2::ggplot(
    data,
    ggplot2::aes(x, x, color = aa, fill = aa, shape = aa)
  ) +
    ggplot2::geom_point() +
    scale_aa(...)
}

test_that("scale_aa() draws modified amino acids hollow", {
  drawn <- ggplot2::layer_data(aa_plot(c("Met", "fMet"), "sorbet"))
  met <- aa_colors("sorbet")[["Met"]]
  expect_equal(drawn$colour, c(met, met))
  expect_equal(drawn$fill, c(met, "white"))
  expect_equal(drawn$shape, rep(aa_shapes()[["Met"]], 2))
})

test_that("scale_aa() can leave shapes out", {
  scales <- scale_aa("sorbet", shapes = FALSE)
  aesthetics <- vapply(scales, \(x) x$aesthetics, character(1))
  expect_equal(aesthetics, c("colour", "fill"))

  data <- data.frame(aa = c("Met", "fMet"), n = 1:2)
  p <- ggplot2::ggplot(data, ggplot2::aes(aa, n, fill = aa)) +
    ggplot2::geom_col() +
    scales
  expect_all_equal(
    ggplot2::layer_data(p)$fill,
    aa_colors("sorbet")[["Met"]]
  )
})

test_that("scale_aa() lists the plotted amino acids by group", {
  p <- ggplot2::ggplot_build(aa_plot(c("Val", "fMet", "Asp", "Met")))
  limits <- p$plot$scales$get_scales("fill")$get_limits()
  expect_equal(limits, c("Asp", "Met", "fMet", "Val"))
})

test_that("scale_aa() names values that are not amino acids, once", {
  p <- aa_plot(c("Met", "Und", "Sup"))
  expect_snapshot(drawn <- ggplot2::layer_data(p))
  expect_equal(drawn$colour[2:3], c("grey50", "grey50"))
  expect_equal(drawn$shape[2:3], c(4, 4))
})

test_that("scale_aa() checks `shapes`", {
  expect_snapshot(scale_aa(shapes = "no"), error = TRUE)
})

test_that("charging_colors returns named character vector", {
  colors <- charging_colors()
  expect_type(colors, "character")
  expect_named(colors, c("Charged", "Uncharged"))
  expect_length(colors, 2)
})

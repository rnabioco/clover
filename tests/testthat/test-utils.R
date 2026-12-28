test_that("shorten_trna_names strips prefix, tRNA-, and copy suffix", {
  expect_equal(
    shorten_trna_names("host-tRNA-Ser-CGT-1-1"),
    "Ser-CGT"
  )
  expect_equal(
    shorten_trna_names("phage-tRNA-Glu-TTC-2-1"),
    "Glu-TTC"
  )
})

test_that("shorten_trna_names works without source prefix", {
  expect_equal(shorten_trna_names("tRNA-Ala-AGC-3-1"), "Ala-AGC")
})

test_that("shorten_trna_names handles vector input", {
  input <- c(
    "host-tRNA-Ser-CGT-1-1",
    "phage-tRNA-Glu-TTC-2-1",
    "tRNA-Ala-AGC-3-1"
  )
  expect_equal(
    shorten_trna_names(input),
    c("Ser-CGT", "Glu-TTC", "Ala-AGC")
  )
})

test_that("shorten_trna_names respects custom strip_prefix", {
  expect_equal(
    shorten_trna_names("custom-tRNA-Ser-CGT-1-1", strip_prefix = "^custom-"),
    "Ser-CGT"
  )
  # Default pattern should not strip "custom-"
  expect_equal(
    shorten_trna_names("custom-tRNA-Ser-CGT-1-1"),
    "custom-tRNA-Ser-CGT"
  )
})

test_that("shorten_trna_names passes through non-matching strings", {
  expect_equal(shorten_trna_names("some-other-name"), "some-other-name")
})

test_that("dna_to_rna_anticodon converts T to U in anticodon", {
  expect_equal(
    dna_to_rna_anticodon("tRNA-Glu-TTC-1-1"),
    "tRNA-Glu-UUC-1-1"
  )
})

test_that("dna_to_rna_anticodon passes through non-matching strings", {
  expect_equal(dna_to_rna_anticodon("other"), "other")
})

test_that("plot_trna_labels() lengthens only the labels that tRNAs share", {
  # Sequences numbered apart, as in GtRNAdb
  expect_equal(
    plot_trna_labels(c(
      "tRNA-Leu-CAG-1-1",
      "tRNA-Leu-CAG-2-1",
      "tRNA-Leu-TAA-1-1"
    )),
    c("Leu-CAG-1", "Leu-CAG-2", "Leu-TAA")
  )
  # Sequences or gene copies that share the first number, as in E. coli
  expect_equal(
    plot_trna_labels(c("host-tRNA-Leu-CAG-1-1", "host-tRNA-Leu-CAG-1-3")),
    c("Leu-CAG-1-1", "Leu-CAG-1-3")
  )
  expect_equal(
    plot_trna_labels(c(
      "tRNA-Asn-GTT-8-1",
      "tRNA-Asn-GTT-9-1",
      "tRNA-Asn-GTT-9-2"
    )),
    c("Asn-GTT-8", "Asn-GTT-9-1", "Asn-GTT-9-2")
  )
  # Host and phage
  expect_equal(
    plot_trna_labels(c("host-tRNA-Gln-TTG-1-1", "phage-tRNA-Gln-TTG")),
    c("Gln-TTG", "phage-Gln-TTG")
  )
  expect_equal(plot_trna_labels("phage-tRNA-Gln-TTG"), "Gln-TTG")
  # Nuclear and mitochondrial
  expect_equal(
    plot_trna_labels(c("tRNA-Leu-TAA-1-1", "mito-tRNA-Leu-TAA")),
    c("Leu-TAA", "mito-Leu-TAA")
  )
})

test_that("plot_trna_labels() keeps repeats, factors, NA and other names", {
  x <- c("tRNA-Leu-CAG-1-1", NA, "tRNA-Leu-CAG-1-1", "some-other-name")
  expected <- c("Leu-CAG", NA, "Leu-CAG", "some-other-name")
  expect_equal(plot_trna_labels(x), expected)
  expect_equal(plot_trna_labels(factor(x)), expected)
  expect_equal(plot_trna_labels(character()), character())
  same <- c("host-tRNA-Ala-TGC-1-1", "tRNA-Ala-TGC-1-1")
  expect_equal(plot_trna_labels(same), same)
})

test_that("plot_trna_labels() gives every bundled tRNA its own label", {
  ids <- function(name) {
    path <- paste0("sprinzl/", name, "_global_coords.tsv.gz")
    unique(read_sprinzl_coords(clover_example(path))$trna_id)
  }
  sets <- list(
    ecoli_t4 = names(Biostrings::readDNAStringSet(
      clover_example("ecoli/trna_only.fa.gz")
    )),
    ecoli_t5 = c(ids("ecoliK12"), paste0("phage-", ids("phageT5"))),
    human = c(ids("hg38"), ids("hg38_mito")),
    yeast = c(ids("sacCer"), ids("sacCer_mito_draft")),
    old_yeast = paste0("nuc-", ids("sacCer")),
    fly = c(ids("dm6"), ids("dm6_mito_draft"))
  )
  for (name in names(sets)) {
    labels <- plot_trna_labels(sets[[name]])
    expect_equal(anyDuplicated(labels), 0, info = name)
  }
})

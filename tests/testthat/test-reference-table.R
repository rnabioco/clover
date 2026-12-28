ecoli_fasta <- function() clover_example("ecoli/validated.fa.gz")
ecoli_organisms <- c(host = "Escherichia coli", phage = "T4 phage")

adapter_5p <- "ACGTTGCAAGCTTGAC"
adapter_3p <- "TTGACCTAGGATCCGTAAGC"
trna_a <- "GGGGCTATAGCTCAGCTGGGAGAGCGCTTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCACCA"
trna_b <- "GCGGATTTAGCTCAGTTGGGAGAGCGCCAGACTGAAGATCTGGAGGTCCTGTGTTCGATCCACAGAATTCGCACCA"

test_that("create_reference_table() describes the bundled reference", {
  expect_no_warning(
    tbl <- create_reference_table(ecoli_fasta(), organism = ecoli_organisms)
  )

  expect_named(
    tbl,
    c(
      "ref",
      "name",
      "organism",
      "genome",
      "amino_acid",
      "anticodon",
      "reference",
      "bases_before",
      "bases_after",
      "bounds_from"
    )
  )
  expect_equal(tbl$ref, names(read_fasta(ecoli_fasta())))
  expect_equal(unique(tbl$bases_before), 24L)
  expect_equal(unique(tbl$bases_after), 40L)
  expect_equal(unique(tbl$bounds_from), "sequence")
  expect_equal(sum(tbl$genome == "phage"), 16)
  expect_equal(sum(tbl$reference == "uncharged"), 95)
  expect_equal(unique(tbl$organism[tbl$genome == "phage"]), "T4 phage")
})

test_that("bounds give the adapter-free sequences the pipeline wrote", {
  tbl <- create_reference_table(ecoli_fasta(), organism = ecoli_organisms)
  full <- as.character(read_fasta(ecoli_fasta()))
  trna <- as.character(read_fasta(clover_example("ecoli/trna_only.fa.gz")))

  cut <- substr(full, tbl$bases_before + 1, nchar(full) - tbl$bases_after)
  expect_equal(unname(cut), unname(trna[sub("-uncharged$", "", tbl$ref)]))
})

test_that("a reference without adapters has no bases around the tRNA", {
  tbl <- create_reference_table(
    clover_example("ecoli/trna_only.fa.gz"),
    organism = ecoli_organisms
  )

  expect_equal(unique(c(tbl$bases_before, tbl$bases_after)), 0L)
  expect_equal(unique(tbl$reference), NA_character_)
})

test_that("names follow one spelling and keep nuclear and mito apart", {
  parsed <- parse_reference_names(c(
    "host-tRNA-Glu-TTC-1-1",
    "tRNA-Glu-UUC-1-1-uncharged",
    "nuc-tRNA-Phe-GAA-1-1",
    "mito-tRNA-Phe-GAA",
    "mt-Ser-TGA",
    "phage-tRNA-Ile2-CAT",
    "pretRNA-Ile-TAT-1-1",
    "chrM.trna1"
  ))

  expect_equal(
    parsed$name,
    c(
      "tRNA-Glu-TTC-1-1",
      "tRNA-Glu-TTC-1-1",
      "tRNA-Phe-GAA-1-1",
      "mito-tRNA-Phe-GAA",
      "mito-tRNA-Ser-TGA",
      "phage-tRNA-Ile2-CAT",
      "pretRNA-Ile-TAT-1-1",
      NA
    )
  )
  expect_equal(
    parsed$genome,
    c(
      "host",
      NA,
      "nuclear",
      "mitochondrial",
      "mitochondrial",
      "phage",
      NA,
      NA
    )
  )
  expect_equal(parsed$anticodon[1:2], c("TTC", "TTC"))
})

test_that("names with a genome build or -adapted are understood", {
  parsed <- parse_reference_names(c(
    "nuc-hg38-Ala-AGC-1-1-adapted",
    "mito-hg38-Phe-GAA",
    "trna-Gln-TTG",
    "tRNA-Ala-AGC-1"
  ))

  expect_equal(
    parsed$name,
    c(
      "tRNA-Ala-AGC-1-1",
      "mito-tRNA-Phe-GAA",
      "tRNA-Gln-TTG",
      "tRNA-Ala-AGC-1"
    )
  )
  expect_equal(parsed$genome, c("nuclear", "mitochondrial", NA, NA))
})

test_that("adapters of different lengths can be mixed in one reference", {
  fasta <- c(
    "tRNA-Ala-TGC-1-1" = paste0(adapter_5p, "G", trna_a, adapter_3p),
    "tRNA-Ala-TGC-1-1-uncharged" = paste0("ACG", trna_a, "TTGAC"),
    "tRNA-Phe-GAA-1-1" = trna_b
  )
  tbl <- create_reference_table(
    fasta,
    sequences = c(trna_a, trna_b),
    organism = "Test",
    genome = "nuclear"
  )

  expect_equal(tbl$bases_before, c(17L, 3L, 0L))
  expect_equal(tbl$bases_after, c(20L, 5L, 0L))
})

test_that("a tRNA that ends in CCA before its tail keeps both", {
  body <- sub("CCA$", "", c(trna_a, trna_b))
  body[1] <- paste0(body[1], "CCA")
  fasta <- paste0(adapter_5p, body, "CCA", adapter_3p)
  names(fasta) <- c("tRNA-Ala-TGC-1-1", "tRNA-Phe-GAA-1-1")
  tbl <- create_reference_table(
    fasta,
    sequences = body,
    organism = "Test",
    genome = "nuclear"
  )

  expect_equal(tbl$bases_before, c(16L, 16L))
  expect_equal(tbl$bases_after, c(20L, 20L))
})

test_that("an unknown tRNA is placed by adapters seen on a known one", {
  fasta <- c(
    "tRNA-Ala-TGC-1-1" = paste0(adapter_5p, "G", trna_a, adapter_3p),
    "tRNA-Phe-GAA-1-1" = paste0(adapter_5p, "C", trna_b, adapter_3p)
  )
  tbl <- create_reference_table(
    fasta,
    sequences = trna_a,
    organism = "Test",
    genome = "nuclear"
  )

  expect_equal(tbl$bounds_from, c("sequence", "adapter"))
  expect_equal(tbl$bases_before, c(17L, 17L))
  expect_equal(tbl$bases_after, c(20L, 20L))
})

test_that("what cannot be worked out is left blank and reported", {
  fasta <- c(
    "tRNA-Ala-TGC-1-1" = trna_a,
    "tRNA-Phe-GAA-1-1" = paste0("ACGT", trna_b, "TTGA"),
    "spike{1}" = paste0(trna_a, "TT", trna_a)
  )
  expect_snapshot(
    tbl <- create_reference_table(fasta, sequences = trna_a)
  )
  expect_equal(tbl$bases_before, c(0L, NA, NA))
  expect_equal(tbl$bounds_from, c("sequence", NA, NA))
})

test_that("names that would mix up two tRNAs are reported", {
  fasta <- c(trna_a, trna_b, trna_a, trna_a)
  names(fasta) <- c(
    "host-tRNA-Ala-TGC-1-1",
    "nuc-tRNA-Ala-TGC-1-1",
    "phage-tRNA-Ala-TGC",
    "phage-tRNA-Ala-TGC"
  )
  expect_snapshot(
    tbl <- create_reference_table(
      fasta,
      sequences = c(trna_a, trna_b),
      organism = "Test"
    )
  )
})

test_that("supplied lengths win, and disagreement is reported", {
  fasta <- c(
    "tRNA-Ala-TGC-1-1" = paste0(adapter_5p, trna_a, adapter_3p),
    "tRNA-Phe-GAA-1-1" = paste0(adapter_5p, trna_b, adapter_3p)
  )
  expect_snapshot(
    tbl <- create_reference_table(
      fasta,
      sequences = trna_a,
      bases_before = 10,
      bases_after = 20,
      organism = "Test",
      genome = "nuclear"
    )
  )
  expect_equal(tbl$bases_before, c(10L, 10L))
  expect_equal(tbl$bounds_from, c("supplied", "supplied"))
})

test_that("create_reference_table() checks its input", {
  fasta <- c("tRNA-Ala-TGC-1-1" = trna_a)
  expect_snapshot(error = TRUE, {
    create_reference_table(unname(fasta))
    create_reference_table("missing.fa")
    create_reference_table(fasta, bases_before = 24)
    create_reference_table(fasta, bases_before = 40, bases_after = 40)
    create_reference_table(fasta, genome = "plastid")
    create_reference_table(fasta, organism = c(other = "Test"))
  })
})

test_that("a saved table can be corrected and read again", {
  tbl <- create_reference_table(
    c("tRNA-Ala-TGC-1-1" = trna_a),
    sequences = trna_a,
    organism = "Test",
    genome = "nuclear"
  )
  path <- withr::local_tempfile(fileext = ".tsv")
  readr::write_tsv(tbl, path)
  expect_equal(read_reference_table(path), tbl)

  writeLines(c("ref\tsource", "tRNA-Ala-TGC-1-1\tmine"), path)
  short <- read_reference_table(path)
  expect_named(short, c(names(tbl), "source"))
  expect_equal(short$bases_before, NA_integer_)

  expect_snapshot(error = TRUE, {
    add_reference_info(data.frame(x = 1), tbl)
    add_reference_info(data.frame(ref = "a"), data.frame(x = 1))
    add_reference_info(data.frame(ref = "a"), rbind(tbl, tbl))
  })
})

test_that("add_reference_info() keeps rows and can be repeated", {
  data <- tibble::tibble(ref = c("b", "a", "b", "c"), value = 1:4)
  tbl <- tibble::tibble(ref = c("a", "b"), organism = c("one", "two"))

  expect_snapshot(result <- add_reference_info(data, tbl))
  expect_equal(result[c("ref", "value")], data)
  expect_equal(result$organism, c("two", "one", "two", NA))

  tbl$organism[2] <- "corrected"
  again <- suppressWarnings(add_reference_info(result, tbl))
  expect_named(again, names(result))
  expect_equal(again$organism, c("corrected", "one", "corrected", NA))
})

test_that("organism can be named by genome when names don't give the genome", {
  fasta <- c("tRNA-Ala-TGC-1-1" = trna_a, "mito-tRNA-Phe-GAA" = trna_b)
  organism <- c(nuclear = "Yeast", mitochondrial = "Yeast mitochondria")
  expect_snapshot(
    tbl <- create_reference_table(
      fasta,
      sequences = c(trna_a, trna_b),
      organism = organism
    )
  )
  expect_equal(tbl$organism, c(NA, "Yeast mitochondria"))

  expect_no_warning(
    tbl <- create_reference_table(
      fasta,
      sequences = c(trna_a, trna_b),
      organism = organism,
      genome = "nuclear"
    )
  )
  expect_equal(tbl$organism, c("Yeast", "Yeast mitochondria"))
})

test_that("chloroplast tRNAs have their own genome and names", {
  fasta <- c("cp-tRNA-Ala-TGC-1-1" = trna_a, "tRNA-Phe-GAA-1-1" = trna_b)
  expect_no_warning(
    tbl <- create_reference_table(
      fasta,
      sequences = c(trna_a, trna_b),
      organism = "Arabidopsis thaliana",
      genome = "nuclear"
    )
  )
  expect_equal(tbl$genome, c("chloroplast", "nuclear"))
  expect_equal(tbl$name, names(fasta))

  tbl <- create_reference_table(
    fasta[2],
    sequences = trna_b,
    organism = "Arabidopsis thaliana",
    genome = "chloroplast"
  )
  expect_equal(tbl$genome, "chloroplast")

  # Never grouped or labeled with the nuclear tRNA of the same name
  both <- c("cp-tRNA-Ala-TGC-1-1", "tRNA-Ala-TGC-1-1", "mito-tRNA-Ala-TGC-1-1")
  expect_equal(
    add_trna_groups(data.frame(ref = both))$group,
    c("cp-tRNA-Ala-TGC", "tRNA-Ala-TGC", "mito-tRNA-Ala-TGC")
  )
  expect_equal(
    plot_trna_labels(both),
    c("cp-Ala-TGC", "Ala-TGC", "mito-Ala-TGC")
  )
})

# Mock modification dictionary for unit tests
mock_mod_dict <- function() {
  dplyr::tibble(
    new_abbrev = c("D", "P", "K", "t"),
    short_name = c("D", "pseudoU", "m1G", "m5U"),
    name = c(
      "dihydrouridine",
      "pseudouridine",
      "1-methylguanosine",
      "5-methyluridine"
    ),
    reference_moiety = c("U", "U", "G", "U")
  )
}

test_that("extract_mod_positions finds known modifications", {
  mod_dict <- mock_mod_dict()
  # Positions:    1234567
  seq <- "AUGDCGP"

  result <- extract_mod_positions(seq, mod_dict)

  expect_s3_class(result, "tbl_df")
  expect_named(result, c("pos", "mod_full", "mod1"))
  expect_equal(result$pos, c(4L, 7L))
  expect_equal(result$mod1, c("D", "pseudoU"))
  expect_equal(
    result$mod_full,
    c("dihydrouridine", "pseudouridine")
  )
})

test_that("extract_mod_positions returns empty for unmodified sequence", {
  mod_dict <- mock_mod_dict()
  result <- extract_mod_positions("AUGCAUGC", mod_dict)

  expect_equal(nrow(result), 0)
  expect_named(result, c("pos", "mod_full", "mod1"))
})

test_that("extract_mod_positions handles empty/NA input", {
  mod_dict <- mock_mod_dict()
  expect_equal(nrow(extract_mod_positions("", mod_dict)), 0)
  expect_equal(nrow(extract_mod_positions(NA, mod_dict)), 0)
})

test_that("strip_modifications replaces mod chars with parent base", {
  mod_dict <- mock_mod_dict()
  # D -> U, P -> U
  result <- strip_modifications("AUGDCGP", mod_dict)
  expect_equal(result, "AUGUCGU")
})

test_that("strip_modifications replaces unknowns with N", {
  mod_dict <- mock_mod_dict()
  # Z is not in mod_dict and not a standard base
  result <- strip_modifications("AUGZCG", mod_dict)
  expect_equal(result, "AUGNCG")
})

test_that("strip_modifications handles empty/NA input", {
  mod_dict <- mock_mod_dict()
  expect_equal(strip_modifications("", mod_dict), "")
  expect_equal(strip_modifications(NA, mod_dict), "")
})

test_that("transfer_positions maps through alignment", {
  skip_if_not_installed("pwalign")
  pattern <- Biostrings::DNAString("ACGTACGT")
  subject <- Biostrings::DNAString("ACGTACGT")
  aln <- pwalign::pairwiseAlignment(
    pattern,
    subject,
    type = "local"
  )

  mod_positions <- dplyr::tibble(
    pos = c(2L, 5L),
    mod_full = c("mod_a", "mod_b"),
    mod1 = c("mA", "mB")
  )

  result <- transfer_positions(aln, mod_positions)

  expect_equal(nrow(result), 2)
  expect_equal(result$pos, c(2L, 5L))
  expect_equal(result$mod1, c("mA", "mB"))
})

test_that("transfer_positions handles gaps in alignment", {
  skip_if_not_installed("pwalign")
  # Pattern has an insertion relative to subject (use global
  # alignment so all positions are covered)
  pattern <- Biostrings::DNAString("ACGTTACGT")
  subject <- Biostrings::DNAString("ACGTACGT")
  aln <- pwalign::pairwiseAlignment(
    pattern,
    subject,
    type = "global"
  )

  mod_positions <- dplyr::tibble(
    pos = c(1L, 9L),
    mod_full = c("mod_a", "mod_b"),
    mod1 = c("mA", "mB")
  )

  result <- transfer_positions(aln, mod_positions)

  # Position 1 should map to 1, position 9 to 8
  expect_equal(result$pos[result$mod1 == "mA"], 1L)
  expect_equal(result$pos[result$mod1 == "mB"], 8L)
})

test_that("find_aa_candidates matches amino acid in FASTA names", {
  fasta_names <- c(
    "tRNA-Ala-AGC-1",
    "tRNA-Ala-TGC-2",
    "tRNA-Gly-GCC-1",
    "tRNA-Met-CAT-1"
  )

  ala_idx <- find_aa_candidates("Ala", fasta_names)
  expect_equal(sort(ala_idx), c(1L, 2L))

  gly_idx <- find_aa_candidates("Gly", fasta_names)
  expect_equal(gly_idx, 3L)
})

test_that("find_aa_candidates matches numeric suffix variants (#29)", {
  fasta_names <- c(
    "tRNA-Ile-GAT-1",
    "tRNA-Ile2-CAT-1",
    "tRNA-Lys3-CTT-1",
    "tRNA-Alab-AGC-1"
  )

  ile_idx <- find_aa_candidates("Ile", fasta_names)
  expect_equal(sort(ile_idx), c(1L, 2L))

  lys_idx <- find_aa_candidates("Lys", fasta_names)
  expect_equal(lys_idx, 3L)

  ala_idx <- find_aa_candidates("Ala", fasta_names)
  expect_equal(length(ala_idx), 0L)
})

test_that("find_aa_candidates maps Ini to Met variants", {
  fasta_names <- c(
    "tRNA-Met-CAT-1",
    "tRNA-iMet-CAT-1",
    "tRNA-Ala-AGC-1"
  )

  ini_idx <- find_aa_candidates("Ini", fasta_names)
  expect_true(1L %in% ini_idx)
  expect_true(2L %in% ini_idx)
  expect_false(3L %in% ini_idx)
})

test_that("find_aa_candidates returns empty for unknown AA", {
  fasta_names <- c("tRNA-Ala-AGC-1", "tRNA-Gly-GCC-1")
  result <- find_aa_candidates("Xyz", fasta_names)
  expect_length(result, 0)
})

test_that("match_modomics_to_refs warns when no alignment passes min_identity", {
  skip_if_not_installed("pwalign")

  modomics_entries <- list(
    list(
      subtype = "Ala",
      anticodon = "AGC",
      mods = dplyr::tibble(
        pos = 4L,
        mod_full = "dihydrouridine",
        mod1 = "D"
      ),
      plain_seq = "AUGUCGAUGUCGA"
    )
  )

  # Candidate is found by name match, but min_identity > 1 guarantees
  # no alignment can pass — triggers the warning code path.
  ref_seq <- Biostrings::DNAStringSet("GGGGGGGGGGGGGGGGGGGG")
  names(ref_seq) <- "tRNA-Ala-AGC-1"

  expect_snapshot(
    result <- match_modomics_to_refs(
      modomics_entries,
      ref_seq,
      min_identity = 1.01
    )
  )

  expect_equal(nrow(result), 0)
})

test_that("match_modomics_to_refs rejects short local fragments", {
  skip_if_not_installed("pwalign")

  entry <- list(
    subtype = "Ala",
    anticodon = "AGC",
    mods = dplyr::tibble(pos = 4L, mod_full = "dihydrouridine", mod1 = "D"),
    plain_seq = "GGGGGGGGGGGGGGGGGGGGAUAUAUAUAUAUAUAUAUAU"
  )
  ref_seq <- Biostrings::DNAStringSet("GGGGGGGGGGCCCCCCCCCC")
  names(ref_seq) <- "tRNA-Ala-AGC-1"

  expect_snapshot(
    result <- match_modomics_to_refs(list(entry), ref_seq, min_identity = 0.7)
  )
  expect_equal(nrow(result), 0)
})

# Reference sequences, spelled out in the bundled Sprinzl tables
bundled_trnas <- function(files, pattern) {
  coords <- purrr::map(
    files,
    \(x) read_sprinzl_coords(clover_example(file.path("sprinzl", x)))
  ) |>
    dplyr::bind_rows() |>
    dplyr::filter(grepl(pattern, .data$trna_id)) |>
    dplyr::arrange(.data$trna_id, .data$pos)
  seqs <- split(chartr("Uu", "Tt", coords$residue), coords$trna_id)
  Biostrings::DNAStringSet(vapply(seqs, paste, "", collapse = ""))
}

test_that("mitochondrial modifications stay off nuclear tRNAs", {
  skip_if_not_installed("pwalign")

  pattern <- "tRNA-(Ala|Ile)-"
  nuclear <- bundled_trnas("hg38_global_coords.tsv.gz", pattern)
  both <- bundled_trnas(
    c("hg38_global_coords.tsv.gz", "hg38_mito_global_coords.tsv.gz"),
    pattern
  )

  expect_warning(
    nuclear_mods <- suppressMessages(modomics_mods(nuclear, "Homo sapiens")),
    "Left out 2 MODOMICS sequences with 12 modifications"
  )
  both_mods <- suppressMessages(modomics_mods(both, "Homo sapiens"))
  is_mito <- startsWith(both_mods$ref, "mito-")

  expect_setequal(
    both_mods$ref[is_mito],
    c("mito-tRNA-Ala-TGC", "mito-tRNA-Ile-GAT")
  )
  expect_equal(
    dplyr::as_tibble(nuclear_mods),
    dplyr::as_tibble(both_mods[!is_mito, ]),
    ignore_attr = TRUE
  )
})

test_that("one warning names every MODOMICS sequence left out", {
  skip_if_not_installed("pwalign")

  entry <- function(anticodon) {
    list(
      subtype = "Ala",
      anticodon = anticodon,
      mods = dplyr::tibble(pos = 4L, mod_full = "dihydrouridine", mod1 = "D"),
      plain_seq = "GGGGGGGGGGGGGGGGGGGGAUAUAUAUAUAUAUAUAUAU"
    )
  }
  ref_seq <- Biostrings::DNAStringSet("GGGGGGGGGGCCCCCCCCCC")
  names(ref_seq) <- "tRNA-Ala-AGC-1"

  expect_snapshot(
    result <- match_modomics_to_refs(
      list(entry("AGC"), entry("UGC")),
      ref_seq,
      min_identity = 0.7
    )
  )
})

test_that("modomics_mods warns once for the bundled E. coli tRNAs (#82)", {
  skip_if_not_installed("pwalign")

  fa <- read_fasta(clover_example("ecoli/trna_only.fa.gz"))
  messages <- character()
  withCallingHandlers(
    suppressMessages(modomics_mods(fa, "Escherichia coli")),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  expect_length(messages[grepl("MODOMICS sequences with", messages)], 1)
  expect_length(messages[grepl("on a base that can't carry", messages)], 1)
  expect_length(messages, 2)
})

test_that("match_modomics_to_refs reports duplicate entries once", {
  skip_if_not_installed("pwalign")

  entry <- list(
    subtype = "Ala",
    anticodon = "AGC",
    mods = dplyr::tibble(pos = 4L, mod_full = "dihydrouridine", mod1 = "D"),
    plain_seq = "GGGAAATTTCCCGGGAAATTT"
  )
  ref_seq <- Biostrings::DNAStringSet("GGGAAATTTCCCGGGAAATTT")
  names(ref_seq) <- "tRNA-Ala-AGC-1"

  result <- match_modomics_to_refs(
    list(entry, entry, entry),
    ref_seq,
    min_identity = 0.7
  )
  expect_equal(result$pos, 4L)
})

test_that("fetch_modomics_mods returns expected structure with mocked API", {
  skip_if_not_installed("httr2")
  skip_if_not_installed("jsonlite")
  skip_if_not_installed("pwalign")

  mock_mods_json <- jsonlite::toJSON(
    list(
      "1" = list(
        new_abbrev = "D",
        short_name = "D",
        name = "dihydrouridine",
        reference_moiety = list("U")
      ),
      "2" = list(
        new_abbrev = "P",
        short_name = "pseudoU",
        name = "pseudouridine",
        reference_moiety = list("U")
      )
    ),
    auto_unbox = TRUE
  )

  mock_seqs_json <- jsonlite::toJSON(
    list(
      "1" = list(
        subtype = "Ala",
        anticodon = "AGC",
        seq = "AUGDCGAUGPCGA"
      )
    ),
    auto_unbox = TRUE
  )

  local_mocked_bindings(
    fetch_modomics_modifications = function(cache_dir = NULL) {
      entries <- jsonlite::fromJSON(
        as.character(mock_mods_json),
        simplifyVector = FALSE
      )
      dplyr::tibble(
        new_abbrev = vapply(
          entries,
          \(e) e$new_abbrev %||% NA_character_,
          character(1)
        ),
        short_name = vapply(
          entries,
          \(e) e$short_name %||% NA_character_,
          character(1)
        ),
        name = vapply(
          entries,
          \(e) e$name %||% NA_character_,
          character(1)
        ),
        reference_moiety = vapply(
          entries,
          function(e) {
            rm_val <- e$reference_moiety
            if (is.null(rm_val) || length(rm_val) == 0) {
              return(NA_character_)
            }
            rm_val[[1]]
          },
          character(1)
        )
      )
    },
    fetch_modomics_sequences = function(organism, cache_dir = NULL) {
      entries <- jsonlite::fromJSON(
        as.character(mock_seqs_json),
        simplifyVector = FALSE
      )
      dplyr::tibble(
        subtype = vapply(
          entries,
          \(e) e$subtype %||% NA_character_,
          character(1)
        ),
        anticodon = vapply(
          entries,
          \(e) e$anticodon %||% NA_character_,
          character(1)
        ),
        seq = vapply(
          entries,
          \(e) e$seq %||% NA_character_,
          character(1)
        )
      )
    }
  )

  # Create a minimal FASTA with a matching sequence
  # AUGDCGAUGPCGA stripped = AUGUCGAUGUCGA, DNA = ATGTCGATGTCGA
  ref_seq <- Biostrings::DNAStringSet("ATGTCGATGTCGA")
  names(ref_seq) <- "tRNA-Ala-AGC-1"

  result <- fetch_modomics_mods(ref_seq, "test organism")

  expect_s3_class(result, "tbl_df")
  expect_named(result, c("ref", "pos", "mod_full", "mod1"))
  expect_gt(nrow(result), 0)
  expect_equal(result$ref[1], "tRNA-Ala-AGC-1")
})

test_that("fetch_modomics_mods works with ecoli data", {
  skip_on_cran()
  skip_if_not_installed("httr2")
  skip_if_not_installed("jsonlite")
  skip_if_not_installed("pwalign")
  skip_if_offline()

  fa <- read_fasta(clover_example("ecoli/validated.fa.gz"))
  mods <- fetch_modomics_mods(fa[3], "Escherichia coli")

  expect_s3_class(mods, "tbl_df")
  expect_named(mods, c("ref", "pos", "mod_full", "mod1"))
  expect_gt(nrow(mods), 0)
})

test_that("modomics_organisms returns expected organisms", {
  orgs <- modomics_organisms()
  expect_type(orgs, "character")
  expect_contains(orgs, "Escherichia coli")
  expect_contains(orgs, "Saccharomyces cerevisiae")
  expect_contains(orgs, "Homo sapiens")
})

test_that("modomics_mods works with E. coli data", {
  skip_if_not_installed("pwalign")

  fa <- read_fasta(clover_example("ecoli/validated.fa.gz"))
  mods <- modomics_mods(fa[3], "Escherichia coli")

  expect_s3_class(mods, "tbl_df")
  expect_named(mods, c("ref", "pos", "mod_full", "mod1"))
  expect_gt(nrow(mods), 0)
})

test_that("modomics_mods annotates non-canonical SeC tRNA (#30)", {
  skip_if_not_installed("pwalign")

  fa <- read_fasta(clover_example("ecoli/trna_only.fa.gz"))
  sec_idx <- grep("SeC", names(fa))
  expect_length(sec_idx, 1)

  # A second, unrelated 75-nt Sec record covers only a short fragment of
  # the reference and is rejected with a warning.
  mods <- suppressWarnings(
    suppressMessages(modomics_mods(fa[sec_idx], "Escherichia coli"))
  )

  expect_setequal(mods$ref, names(fa)[sec_idx])
  expect_setequal(mods$mod1, c("s4U", "D", "i6A", "m5U", "Y"))
  expect_equal(sort(mods$pos), c(10L, 20L, 38L, 72L, 73L))
})

test_that("fetch_modomics_modifications stores Gm under an ASCII # (#60)", {
  skip_if_not_installed("jsonlite")

  local_mocked_bindings(
    load_or_fetch = function(...) {
      paste0(
        '{"1": {"new_abbrev": "\uff03", "short_name": "Gm", ',
        '"name": "2\'-O-methylguanosine", "reference_moiety": ["G"]}}'
      )
    }
  )

  mod_dict <- fetch_modomics_modifications()

  expect_equal(unname(mod_dict$new_abbrev), "#")
  expect_equal(
    unname(extract_mod_positions("AU#C", mod_dict)$mod1),
    "Gm"
  )
  expect_equal(strip_modifications("AU#C", mod_dict), "AUGC")
})

test_that("bundled dictionary covers every symbol in bundled sequences (#60)", {
  mod_dict <- load_cached_modifications()
  seqs <- purrr::map(modomics_organisms(), \(x) load_cached_sequences(x)$seq)
  symbols <- unique(unlist(strsplit(unlist(seqs), "")))

  expect_equal(
    setdiff(symbols, c("A", "U", "G", "C", mod_dict$new_abbrev)),
    character()
  )
})

test_that("modomics_mods returns Gm18 for 14 E. coli tRNAs (#60)", {
  skip_if_not_installed("pwalign")

  fa <- read_fasta(clover_example("ecoli/trna_only.fa.gz"))
  mods <- suppressWarnings(
    suppressMessages(modomics_mods(fa, "Escherichia coli"))
  )
  gm <- dplyr::distinct(mods[mods$mod1 == "Gm", ])

  expect_equal(nrow(gm), 14)
  expect_equal(gm$pos[gm$ref == "host-tRNA-Gln-CTG-1-1"], 17L)
  expect_equal(gm$pos[gm$ref == "host-tRNA-Leu-CAA-1-1"], 18L)
})

test_that("modomics_mods annotates E. coli initiator tRNAs (#88)", {
  skip_if_not_installed("pwalign")

  fa <- read_fasta(clover_example("ecoli/trna_only.fa.gz"))
  fa <- fa[grepl("Met", names(fa))]
  mods <- suppressWarnings(
    suppressMessages(modomics_mods(fa, "Escherichia coli"))
  )
  fmet <- mods[grepl("fMet", mods$ref), ]

  # Copy 1-4 has A46, so it lacks the m7G
  g46 <- fmet[fmet$ref == "host-tRNA-fMet-CAT-1-1", ]
  expect_equal(unname(g46$mod1), c("s4U", "D", "Cm", "m7G", "m5U", "Y"))
  expect_equal(g46$pos, c(8L, 21L, 33L, 47L, 55L, 56L))

  a46 <- fmet[fmet$ref == "host-tRNA-fMet-CAT-1-4", ]
  expect_equal(unname(a46$mod1), c("s4U", "D", "Cm", "m5U", "Y"))
  expect_equal(a46$pos, c(8L, 21L, 33L, 55L, 56L))

  # Elongator tRNA-Met keeps its own modifications
  expect_in("ac4C", mods$mod1[mods$ref == "host-tRNA-Met-CAT-1-1"])
})

# Canaday et al. 1980, doi:10.1093/nar/8.7.1445, Fig. 3 and p. 1451: D16, D20,
# m1G37, T54 (m5U), Y55 and Y72, where about half of the molecules carry Y72
test_that("modomics_mods annotates the yeast mitochondrial initiator tRNA", {
  skip_if_not_installed("pwalign")

  table <- "sacCer_mito_draft_global_coords.tsv.gz"
  fa <- bundled_trnas(table, "tRNA-f?Met-")
  mods <- suppressWarnings(
    suppressMessages(modomics_mods(fa, "Saccharomyces cerevisiae"))
  )
  fmet <- mods[mods$ref == "mito-tRNA-fMet-CAT", ]

  coords <- read_sprinzl_coords(clover_example(file.path("sprinzl", table)))
  coords <- coords[coords$trna_id == "mito-tRNA-fMet-CAT", ]
  labels <- coords$sprinzl_label[match(fmet$pos, coords$pos)]

  expect_equal(unname(fmet$mod1), c("D", "D", "m1G", "m5U", "Y", "Y"))
  expect_equal(labels, c("16", "20", "37", "54", "55", "72"))
})

test_that("modomics_mods leaves out bases that MODOMICS lists as unknown (#87)", {
  skip_if_not_installed("pwalign")

  fa <- read_fasta(clover_example("ecoli/trna_only.fa.gz"))
  expect_message(
    mods <- modomics_mods(fa, "Enterobacteria phage T4"),
    "Left out 1 base that MODOMICS lists as unknown"
  )

  ile <- mods[mods$ref == "phage-tRNA-Ile2-CAT", ]
  expect_gt(nrow(ile), 0)
  expect_false(35L %in% ile$pos)
  expect_false("N" %in% mods$mod1)
})

test_that("modomics_mods reads ZJS in E. coli tRNA-Ser-UGA as i6A (#87)", {
  skip_if_not_installed("pwalign")

  fa <- read_fasta(clover_example("ecoli/trna_only.fa.gz"))
  fa <- fa["host-tRNA-Ser-TGA-1-1"]
  mods <- suppressWarnings(
    suppressMessages(modomics_mods(fa, "Escherichia coli"))
  )

  expect_contains(mods$mod1[mods$pos == 38], "i6A")
  expect_false("Ym" %in% mods$mod1)
})

test_that("fetch_modomics_sequences corrects ZJS in record 1478 only (#87)", {
  skip_if_not_installed("jsonlite")

  local_mocked_bindings(
    load_or_fetch = function(...) {
      paste0(
        '{"1478": {"subtype": "Ser", "anticodon": "NGA", "seq": "GAZJSAA"}, ',
        '"1": {"subtype": "Ser", "anticodon": "NGA", "seq": "GAZJSAA"}}'
      )
    }
  )
  seqs <- fetch_modomics_sequences("Escherichia coli")

  expect_equal(unname(seqs$seq), c("GA\u0427AA", "GAZJSAA"))
  expect_equal(
    unname(
      extract_mod_positions(seqs$seq[1], load_cached_modifications())$mod1
    ),
    "i6A"
  )
})

test_that("fetch_modomics_modifications gives no base to a symbol for any base", {
  skip_if_not_installed("jsonlite")

  local_mocked_bindings(
    load_or_fetch = function(...) {
      paste0(
        '{"1": {"new_abbrev": ".", "short_name": "N", ',
        '"name": "any ribonucleoside residue", ',
        '"reference_moiety": ["A", "C", "G", "U"]}}'
      )
    }
  )
  mod_dict <- fetch_modomics_modifications()

  expect_equal(unname(mod_dict$reference_moiety), NA_character_)
  expect_equal(strip_modifications("AU.C", mod_dict), "AUNC")
  expect_equal(nrow(extract_mod_positions("AU.C", mod_dict)), 0)
})

test_that("an unknown base is not counted as a mismatch (#87)", {
  skip_if_not_installed("pwalign")

  entry <- list(
    subtype = "Ala",
    anticodon = "AGC",
    mods = dplyr::tibble(pos = 8L, mod_full = "dihydrouridine", mod1 = "D"),
    plain_seq = "GGGCAAAUNUCCCGGGAAAUUU"
  )
  ref_seq <- Biostrings::DNAStringSet("GGGCAAATCTCCCGGGAAATTT")
  names(ref_seq) <- "tRNA-Ala-AGC-1"

  result <- match_modomics_to_refs(list(entry), ref_seq, min_identity = 1)
  expect_equal(result$pos, 8L)
})

test_that("one warning names modifications on a base that can't carry them (#87)", {
  skip_if_not_installed("pwalign")

  entry <- list(
    subtype = "Ala",
    anticodon = "AGC",
    mods = dplyr::tibble(
      pos = c(8L, 9L),
      mod_full = c("dihydrouridine", "pseudouridine"),
      mod1 = c("D", "Y")
    ),
    plain_seq = "GGGCAAAUUUCCCGGGAAAUUU"
  )
  ref_seq <- Biostrings::DNAStringSet("GGGCAAATCTCCCGGGAAATTT")
  names(ref_seq) <- "tRNA-Ala-AGC-1"

  expect_snapshot(
    result <- match_modomics_to_refs(list(entry), ref_seq, min_identity = 0.7)
  )
  expect_equal(result$pos, c(8L, 9L))
})

test_that("modomics_mods falls back for unsupported organism", {
  skip_if_not_installed("pwalign")

  ref_seq <- Biostrings::DNAStringSet("ATGTCGATGTCGA")
  names(ref_seq) <- "tRNA-Ala-AGC-1"

  local_mocked_bindings(
    fetch_modomics_mods = function(fasta, organism, ...) {
      dplyr::tibble(
        ref = "tRNA-Ala-AGC-1",
        pos = 1L,
        mod_full = "mock",
        mod1 = "m"
      )
    }
  )

  expect_message(
    result <- modomics_mods(ref_seq, "Unknown organism"),
    "No cached data"
  )

  expect_s3_class(result, "tbl_df")
  expect_named(result, c("ref", "pos", "mod_full", "mod1"))
})

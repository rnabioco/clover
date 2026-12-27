# Convert the bundled E. coli bcerror tables to tRNA-only positions and one
# entry per tRNA
#
# The original tables were made with an aa-tRNA-seq-pipeline version from
# before v0.2.0, which numbered positions on the adapted reference: 24 nt
# (23-nt 5' adapter plus one N), the tRNA, then a 40-nt 3' adapter. The
# pipeline has since dropped adapter positions and counted from the first tRNA
# nucleotide (rnabioco/aa-tRNA-seq-pipeline, commit 41e4793). This script
# applies the same conversion to the original tables. It does not recompute
# error rates from reads.
#
# The original reference lists each tRNA twice, as `X` and `X-uncharged`, with
# the same tRNA sequence and different 3' adapters. The script combines the two
# entries by adding up the reads behind each rate.
#
# The originals are read from git history, so the script can be run again.
#
# Run with: Rscript data-raw/ecoli-bcerror.R

original_commit <- "184caa1"
ecoli_dir <- "inst/extdata/ecoli"
offset_5p <- 24L
offset_3p <- 40L

read_seqs <- function(path) {
  as.character(Biostrings::readDNAStringSet(path))
}

adapted <- read_seqs(file.path(ecoli_dir, "validated.fa.gz"))
trna <- read_seqs(file.path(ecoli_dir, "trna_only.fa.gz"))

# The offsets must turn every adapted reference into its tRNA-only sequence
trimmed <- substr(adapted, offset_5p + 1L, nchar(adapted) - offset_3p)
stopifnot(identical(
  unname(trimmed),
  unname(trna[sub("-uncharged$", "", names(adapted))])
))

read_original <- function(path) {
  tmp <- tempfile(fileext = ".tsv.gz")
  on.exit(unlink(tmp))
  status <- system2(
    "git",
    c("show", paste0(original_commit, ":", path)),
    stdout = tmp
  )
  stopifnot(status == 0)
  # Keep every value as text so that only Position changes
  readr::read_tsv(tmp, col_types = readr::cols(.default = "c"))
}

# Combine the two entries of each tRNA. The rates are fractions of these reads:
# deletion and total error of Spanning_Reads, the others of Bases_Mapped.
per_spanning <- c("DeletionFreq", "BCErrorFreq")
per_mapped <- c(
  "A_Freq",
  "T_Freq",
  "G_Freq",
  "C_Freq",
  "N_freq",
  "MismatchFreq",
  "InsertionFreq"
)

combine_entries <- function(tbl) {
  whole <- function(x) stopifnot(abs(x - round(x)) < 1e-6)
  for (col in per_spanning) {
    whole(tbl[[col]] * tbl$Spanning_Reads)
  }
  for (col in per_mapped) {
    whole(tbl[[col]] * tbl$Bases_Mapped)
  }

  # A position without reads has rate 0, as in the pipeline output
  rate <- function(x, n) if (sum(n) == 0) 0 else sum(x * n) / sum(n)
  tbl |>
    dplyr::mutate(Reference = sub("-uncharged$", "", Reference)) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(per_spanning),
        \(x) rate(x, Spanning_Reads)
      ),
      # Assumes that the pipeline averages quality over mapped bases
      dplyr::across(
        dplyr::all_of(c(per_mapped, "MeanQual")),
        \(x) rate(x, Bases_Mapped)
      ),
      dplyr::across(c(Spanning_Reads, Bases_Mapped), sum),
      .by = c(Reference, Position)
    ) |>
    dplyr::select(dplyr::all_of(names(tbl)))
}

paths <- list.files(
  file.path(ecoli_dir, "summary", "tables"),
  pattern = "\\.bcerror\\.tsv\\.gz$",
  recursive = TRUE,
  full.names = TRUE
)

for (path in paths) {
  original <- read_original(path)
  pos <- as.integer(original$Position)
  ref_length <- nchar(adapted[original$Reference])
  stopifnot(
    !anyNA(ref_length),
    tapply(pos, original$Reference, max) ==
      tapply(ref_length, original$Reference, max)
  )

  keep <- pos > offset_5p & pos <= ref_length - offset_3p
  converted <- original[keep, ]
  converted$Position <- as.character(pos[keep] - offset_5p)
  converted <- combine_entries(readr::type_convert(
    converted,
    col_types = readr::cols(Reference = "c", .default = "d")
  ))
  readr::write_tsv(converted, path)
  message(basename(path), ": ", nrow(original), " -> ", nrow(converted))
}

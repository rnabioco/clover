# Convert the bundled E. coli charging tables to one entry per tRNA
#
# The reads were aligned to a reference that lists each tRNA twice, as `X` and
# `X-uncharged`. The two entries have the same tRNA sequence and different 3'
# adapters. The pipeline calls a read charged or uncharged from its signal, so
# both entries hold charged and uncharged reads. This script adds the counts of
# the two entries and recalculates counts per million (CPM) from the sums. It
# does not realign reads.
#
# The originals are read from git history, so the script can be run again.
#
# Run with: Rscript data-raw/ecoli-charging.R

library(dplyr)

original_commit <- "184caa1"
ecoli_dir <- "inst/extdata/ecoli"

# The two entries of every tRNA must hold the same tRNA sequence: the entries
# are the same up to the 3' adapter, which is 40 nt long
adapted <- as.character(Biostrings::readDNAStringSet(
  file.path(ecoli_dir, "validated.fa.gz")
))
without_3p <- substr(adapted, 1L, nchar(adapted) - 40L)
trna <- sub("-uncharged$", "", names(adapted))
stopifnot(
  table(trna) == 2,
  tapply(without_3p, trna, n_distinct) == 1
)

read_original <- function(path) {
  tmp <- tempfile(fileext = ".tsv.gz")
  on.exit(unlink(tmp))
  status <- system2(
    "git",
    c("show", paste0(original_commit, ":", path)),
    stdout = tmp
  )
  stopifnot(status == 0)
  readr::read_tsv(tmp, show_col_types = FALSE)
}

paths <- list.files(
  file.path(ecoli_dir, "summary", "tables"),
  pattern = "\\.charging\\.cpm\\.tsv\\.gz$",
  recursive = TRUE,
  full.names = TRUE
)

for (path in paths) {
  original <- read_original(path)
  total <- sum(original$counts_charged, original$counts_uncharged)
  # The original CPM values must follow from the counts in the same way
  stopifnot(
    setequal(original$tRNA, names(adapted)),
    all.equal(original$cpm_charged, original$counts_charged / total * 1e6),
    all.equal(original$cpm_uncharged, original$counts_uncharged / total * 1e6)
  )

  converted <- original |>
    mutate(tRNA = sub("-uncharged$", "", tRNA)) |>
    summarise(
      across(c(counts_charged, counts_uncharged), sum),
      .by = tRNA
    ) |>
    mutate(
      cpm_charged = counts_charged / total * 1e6,
      cpm_uncharged = counts_uncharged / total * 1e6
    )
  stopifnot(
    nrow(converted) == nrow(original) / 2,
    sum(converted$counts_charged) == sum(original$counts_charged),
    sum(converted$counts_uncharged) == sum(original$counts_uncharged)
  )
  readr::write_tsv(converted, path)
  message(basename(path), ": ", nrow(original), " -> ", nrow(converted))
}

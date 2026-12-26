# Write a reference and results the way aa-tRNA-seq-pipeline does, and return
# the config path. The counts and error rates are made up. The names, adapters,
# file layout, columns and numbering (1 = first tRNA base) follow the pipeline.
local_pipeline_run <- function(
  sequences,
  env = parent.frame(),
  uncharged = TRUE
) {
  before <- "CCTAAGAGCAAGAAGAAGCCTGGN"
  after <- c(
    charged = "GGCTTCTTCTTGCTCTTCCAACCTTGCCTTAAAAAAAAAA",
    uncharged = "GGCTTCTTCTTGCTCTTATGGAAGGTAGGCAAAAAAAAAA"
  )
  dir <- withr::local_tempdir(.local_envir = env)
  tables <- file.path(dir, "summary", "tables", "s1")
  dir.create(tables, recursive = TRUE)

  entries <- paste0(before, sequences, after[["charged"]])
  names(entries) <- names(sequences)
  lengths <- nchar(sequences)
  if (uncharged) {
    paired <- paste0(before, sequences, after[["uncharged"]])
    names(paired) <- paste0(names(sequences), "-uncharged")
    entries <- c(entries, paired)
    lengths <- c(lengths, lengths)
  }
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(entries),
    file.path(dir, "ref.fa")
  )
  writeLines("s1\t/data/s1", file.path(dir, "samples.tsv"))
  writeLines(
    c("samples: samples.tsv", "output_directory: '.'", "fasta: ref.fa"),
    file.path(dir, "config.yaml")
  )

  readr::write_tsv(
    tibble::tibble(
      tRNA = names(entries),
      counts_charged = 100,
      counts_uncharged = 50,
      cpm_charged = 10,
      cpm_uncharged = 5
    ),
    file.path(tables, "s1.charging.cpm.tsv.gz")
  )
  position <- sequence(lengths)
  readr::write_tsv(
    tibble::tibble(
      Reference = rep(names(entries), lengths),
      Position = position,
      Spanning_Reads = 100,
      Bases_Mapped = 100,
      A_Freq = 0,
      T_Freq = 0,
      G_Freq = 0,
      C_Freq = 0,
      N_freq = 0,
      MismatchFreq = position %% 7 / 100,
      InsertionFreq = 0,
      DeletionFreq = 0,
      BCErrorFreq = position %% 7 / 100,
      MeanQual = 20
    ),
    file.path(tables, "s1.bcerror.tsv.gz")
  )
  file.path(dir, "config.yaml")
}

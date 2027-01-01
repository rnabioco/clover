# Generate draft Sprinzl coordinates for human mitochondrial tRNAs
#
# Aligns each tRNA in data-raw/mito/hg38.fa to the tRNAscan-SE mammalian
# mitochondrial covariance model made for it. data-raw/mito/hg38.md explains
# the choice of models and where the positions are uncertain.
#
# Ser-GCT is in the table without any positions: it has no D arm, and its model
# has 76 columns that build_cm_mapping() cannot label. Two bases in the T loop of Lys-TTT have no
# position and keep an empty label.
#
# The genes do not encode CCA, which is added after transcription, so CCA is
# appended to every sequence, removed before aligning and labeled 74-76.
#
# Run from the package root, with the lib/tRNAscan-SE/models folder of a
# tRNAscan-SE 2.0 install:
#   TRNASCAN_MODELS=/path/to/models Rscript data-raw/sprinzl-mito.R
#
# Prerequisites:
#   - cmalign (Infernal) on PATH
#   - Biostrings, dplyr, cli and readr

source("data-raw/sprinzl-functions.R")

model_dir <- Sys.getenv("TRNASCAN_MODELS")
if (!dir.exists(model_dir)) {
  cli::cli_abort("Set {.envvar TRNASCAN_MODELS} to the tRNAscan-SE models.")
}
input_fasta <- "data-raw/mito/hg38.fa"
out_dir <- "inst/extdata/sprinzl"
no_positions <- "mito-tRNA-Ser-GCT"

fa <- Biostrings::readDNAStringSet(input_fasta)
names(fa) <- sub(" .*", "", names(fa))

# Leu and Ser have one model per anticodon, the others one per amino acid
mito_model <- function(id) {
  parts <- strsplit(sub("^mito-tRNA-", "", id), "-")[[1]]
  if (parts[1] %in% c("Leu", "Ser")) {
    parts[1] <- paste0(parts[1], parts[2])
  }
  file.path(model_dir, paste0("TRNAinf-mito-mammal-", parts[1], ".cm"))
}

numbered <- setdiff(names(fa), no_positions)
models <- vapply(numbered, mito_model, character(1))
stopifnot(file.exists(models), vapply(models, cm_clen, integer(1)) == 90L)

coords <- lapply(names(fa), function(id) {
  seq <- paste0(as.character(fa[[id]]), "CCA")
  if (id %in% no_positions) {
    bases <- strsplit(seq, "")[[1]]
    return(dplyr::tibble(
      trna_id = id,
      seq_index = seq_along(bases),
      sprinzl_label = NA_character_,
      global_index = NA_integer_,
      region = "unknown",
      residue = bases
    ))
  }
  one <- tempfile(fileext = ".fa")
  on.exit(unlink(one))
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(stats::setNames(seq, id)),
    one
  )
  generate_sprinzl_coords(
    one,
    models[[id]],
    strip_cca = TRUE,
    id_prefix = "^$",
    rna_anticodon = FALSE
  )
}) |>
  dplyr::bind_rows() |>
  check_3p_end()

fname <- "hg38_mito_global_coords.tsv.gz"
readr::write_tsv(coords, file.path(out_dir, fname))

md5 <- \(f) unname(tools::md5sum(f))
cmalign_version <- system2("cmalign", "-h", stdout = TRUE)[2]
writeLines(
  c(
    paste("table:", fname),
    "status: draft; the choice of models is not final",
    paste("built:", format(Sys.Date())),
    "script: data-raw/sprinzl-mito.R",
    paste("input_fasta:", basename(input_fasta), "(NC_012920.1, hg38 chrM)"),
    paste("input_fasta_md5:", md5(input_fasta)),
    paste("cmalign:", sub("^#\\s*", "", cmalign_version)),
    paste("trnas:", length(fa)),
    paste("without positions:", no_positions, "(no D arm)"),
    paste(
      "cca: input has no 3' CCA; CCA appended to every sequence, removed",
      "before alignment and labeled 74-76"
    ),
    "models: from tRNAscan-SE 2.0.12, one per tRNA (tRNA, model, md5)",
    paste0("  ", numbered, " ", basename(models), " ", md5(models))
  ),
  file.path(out_dir, "hg38_mito_global_coords.provenance.txt")
)
cli::cli_inform("Saved {nrow(coords)} positions for {length(fa)} tRNAs.")

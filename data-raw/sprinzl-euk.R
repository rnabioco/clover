# Generate Sprinzl coordinates for eukaryotic nuclear tRNAs
#
# Aligns each tRNA against the tRNAscan-SE eukaryotic covariance model
# (data-raw/structures/TRNAinf-euk.cm) with cmalign and assigns Sprinzl
# labels from the CM consensus columns, as data-raw/sprinzl.R does for
# bacteria. The eukaryotic CM has no CCA columns, so a 3' CCA is removed
# before aligning and labeled 74, 75, 76 afterwards.
#
# Selenocysteine tRNAs are left out: they need their own CM
# (TRNAinf-euk-SeC.cm), whose columns follow a different layout.
#
# Run from the package root:
#   Rscript data-raw/sprinzl-euk.R [path/to/hg38-mito-and-nuclear-tRNAs.fa]
#
# The default input is the FASTA in a sibling checkout of tRNAs-in-space.
# Only names starting with "nuc-" are used.
#
# Prerequisites:
#   - cmalign (Infernal) on PATH
#   - Biostrings, dplyr, cli and readr

source("data-raw/sprinzl-functions.R")

args <- commandArgs(trailingOnly = TRUE)
hg38_fasta <- if (length(args) >= 1) {
  args[1]
} else {
  "../tRNAs-in-space/fastas/hg38-mito-and-nuclear-tRNAs.fa"
}

cm_file <- "data-raw/structures/TRNAinf-euk.cm"
out_dir <- "inst/extdata/sprinzl"
fasta_dir <- "data-raw/structures/fasta"
dir.create(fasta_dir, showWarnings = FALSE, recursive = TRUE)

# Write the nuclear tRNAs, without SeC, to their own FASTA
extract_nuclear_fasta <- function(fasta_path, output_path) {
  fa <- Biostrings::readDNAStringSet(fasta_path)
  keep <- grepl("^nuc-", names(fa)) & !grepl("-SeC-", names(fa))
  fa <- fa[keep]
  Biostrings::writeXStringSet(fa, output_path)
  cli::cli_inform("Wrote {length(fa)} nuclear tRNA{?s} to {output_path}.")
  output_path
}

# --- Human nuclear tRNAs ---

cli::cli_h1("Human nuclear tRNAs")

hg38_nuc_fasta <- file.path(fasta_dir, "hg38-nuclear-tRNAs.fa")
extract_nuclear_fasta(hg38_fasta, hg38_nuc_fasta)

hg38_coords <- generate_sprinzl_coords(
  hg38_nuc_fasta,
  cm_file,
  strip_cca = TRUE,
  id_prefix = "^$"
)
fname <- "hg38_global_coords.tsv.gz"
readr::write_tsv(hg38_coords, file.path(out_dir, fname))
cli::cli_inform(
  "Saved {nrow(hg38_coords)} position{?s} for {length(unique(hg38_coords$trna_id))} tRNA{?s} to {fname}."
)

cli::cli_h1("Done")

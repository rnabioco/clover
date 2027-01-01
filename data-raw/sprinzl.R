# Generate Sprinzl coordinate files from cmalign output
#
# Aligns tRNA FASTA sequences against the tRNAscan-SE bacterial
# covariance model using cmalign, then assigns Sprinzl positions
# based on the CM consensus structure.
#
# Run with: pixi run Rscript data-raw/sprinzl.R
#
# Prerequisites:
#   - cmalign on PATH
#   - Bacterial CM at data-raw/structures/TRNAinf-bact.cm

devtools::load_all()

script_dir <- "data-raw/structures"
cm_file <- file.path(script_dir, "TRNAinf-bact.cm")
out_dir <- "inst/extdata/sprinzl"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

source("data-raw/sprinzl-functions.R")

# --- Extract T4 phage tRNAs from test data ---

extract_phage_fasta <- function(fasta_path, prefix, output_path) {
  fa <- Biostrings::readDNAStringSet(fasta_path)
  phage <- fa[grep(paste0("^", prefix), names(fa))]
  if (length(phage) == 0) {
    cli::cli_abort("No sequences matching prefix {.val {prefix}} found.")
  }
  Biostrings::writeXStringSet(phage, output_path)
  cli::cli_inform("Wrote {length(phage)} sequence{?s} to {output_path}.")
  output_path
}

# --- Extract T5 phage tRNAs from MODOMICS ---

extract_modomics_fasta <- function(organism, output_path) {
  mod_dict <- load_cached_modifications()
  seqs <- load_cached_sequences(organism)

  if (is.null(seqs) || nrow(seqs) == 0) {
    cli::cli_abort("No MODOMICS sequences for {.val {organism}}.")
  }

  plain_seqs <- vapply(
    seq_len(nrow(seqs)),
    function(i) strip_modifications(seqs$seq[i], mod_dict),
    character(1)
  )

  # Convert RNA (U) to DNA (T) for pipeline consistency
  dna_seqs <- chartr("U", "T", plain_seqs)

  # Build names: phage-tRNA-{AA}-{anticodon_DNA}
  anticodons_dna <- chartr("U", "T", seqs$anticodon)
  # Map 3-letter AA codes to pipeline-style names
  aa_map <- c(
    Ala = "Ala",
    Arg = "Arg",
    Asn = "Asn",
    Asp = "Asp",
    Cys = "Cys",
    Gln = "Gln",
    Glu = "Glu",
    Gly = "Gly",
    His = "His",
    Ile = "Ile",
    Leu = "Leu",
    Lys = "Lys",
    Met = "Met",
    Phe = "Phe",
    Pro = "Pro",
    Ser = "Ser",
    Thr = "Thr",
    Trp = "Trp",
    Tyr = "Tyr",
    Val = "Val",
    Ini = "fMet",
    SeC = "SeC"
  )
  aa_names <- aa_map[seqs$subtype]

  trna_names <- paste0("phage-tRNA-", aa_names, "-", anticodons_dna)

  fa <- Biostrings::DNAStringSet(dna_seqs)
  names(fa) <- trna_names
  Biostrings::writeXStringSet(fa, output_path)
  cli::cli_inform("Wrote {length(fa)} sequence{?s} to {output_path}.")
  output_path
}

# === Generate Sprinzl coordinates ===

fasta_dir <- "data-raw/structures/fasta"
dir.create(fasta_dir, showWarnings = FALSE, recursive = TRUE)

# --- T4 phage tRNAs ---

cli::cli_h1("Phage T4 tRNAs")

t4_fasta <- file.path(fasta_dir, "phageT4-tRNAs.fa")
extract_phage_fasta(
  "inst/extdata/ecoli/trna_only.fa.gz",
  "phage-",
  t4_fasta
)

t4_coords <- generate_sprinzl_coords(t4_fasta, cm_file)
fname <- "phageT4_global_coords.tsv.gz"
readr::write_tsv(t4_coords, file.path(out_dir, fname))
cli::cli_inform(
  "Saved {nrow(t4_coords)} position{?s} for {length(unique(t4_coords$trna_id))} tRNA{?s} to {fname}."
)

# --- T5 phage tRNAs ---

cli::cli_h1("Phage T5 tRNAs")

t5_fasta <- file.path(fasta_dir, "phageT5-tRNAs.fa")
extract_modomics_fasta("Enterobacteria phage T5", t5_fasta)

t5_coords <- generate_sprinzl_coords(t5_fasta, cm_file)
fname <- "phageT5_global_coords.tsv.gz"
readr::write_tsv(t5_coords, file.path(out_dir, fname))
cli::cli_inform(
  "Saved {nrow(t5_coords)} position{?s} for {length(unique(t5_coords$trna_id))} tRNA{?s} to {fname}."
)

# --- E. coli K12 host tRNAs ---

cli::cli_h1("E. coli K12 host tRNAs")

ecoli_fasta <- file.path(fasta_dir, "ecoliK12-tRNAs.fa")
extract_phage_fasta(
  "inst/extdata/ecoli/trna_only.fa.gz",
  "host-",
  ecoli_fasta
)

ecoli_coords <- generate_sprinzl_coords(ecoli_fasta, cm_file)
fname <- "ecoliK12_global_coords.tsv.gz"
readr::write_tsv(ecoli_coords, file.path(out_dir, fname))
cli::cli_inform(
  "Saved {nrow(ecoli_coords)} position{?s} for {length(unique(ecoli_coords$trna_id))} tRNA{?s} to {fname}."
)

cli::cli_h1("Done")

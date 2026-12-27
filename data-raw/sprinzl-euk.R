# Generate Sprinzl coordinates for eukaryotic nuclear tRNAs
#
# Aligns each tRNA against the tRNAscan-SE eukaryotic covariance model
# (data-raw/structures/TRNAinf-euk.cm) with cmalign and assigns Sprinzl
# labels from the CM consensus columns, as data-raw/sprinzl.R does for
# bacteria. The eukaryotic CM has no CCA columns, so a 3' CCA is removed
# before aligning and labeled 74, 75, 76 afterwards.
#
# Every tRNA in the GtRNAdb file is kept. Selenocysteine tRNAs (SeC) are
# aligned to the same CM as the others, as the bundled E. coli table does. They
# have a longer acceptor stem than the CM, so a few of their bases get no
# position. Two yeast genes that GtRNAdb names Und-NNN are kept under that name.
#
# Builds human (hg38), budding yeast (sacCer3) and fly (dm6) tables.
#
# Each tRNA has one entry, as in the E. coli table and in the references that
# aa-tRNA-seq-pipeline builds. Older references list a tRNA twice, as "<name>"
# and "<name>-uncharged". The two differ only in the 3' adapter, so both use the
# labels of "<name>".
#
# Run from the package root:
#   Rscript data-raw/sprinzl-euk.R
#
# Sequences are downloaded from GtRNAdb into data-raw/structures/fasta (an
# existing file there is reused); see prepare_gtrnadb_fasta().
#
# Prerequisites:
#   - cmalign (Infernal) on PATH
#   - Biostrings, dplyr, cli and readr

source("data-raw/sprinzl-functions.R")
source("data-raw/sprinzl-corrections.R")

cm_file <- "data-raw/structures/TRNAinf-euk.cm"
out_dir <- "inst/extdata/sprinzl"
fasta_dir <- "data-raw/structures/fasta"
dir.create(fasta_dir, showWarnings = FALSE, recursive = TRUE)

# Record how a table was built, next to it in inst/extdata/sprinzl
write_provenance <- function(
  path,
  table,
  input_fasta,
  cm_path,
  n_trnas,
  cca = "3' CCA removed before alignment and labeled 74-76",
  extra = character()
) {
  md5 <- \(f) unname(tools::md5sum(f))
  cm_name <- sub(
    "^NAME\\s+",
    "",
    grep("^NAME", readLines(cm_path, n = 5), value = TRUE)[1]
  )
  cmalign_version <- system2("cmalign", "-h", stdout = TRUE)[2]
  lines <- c(
    paste("table:", table),
    paste("built:", format(Sys.Date())),
    paste("script: data-raw/sprinzl-euk.R"),
    paste("input_fasta:", basename(input_fasta)),
    paste("input_fasta_md5:", md5(input_fasta)),
    paste("cm:", basename(cm_path), paste0("(", cm_name, ")")),
    paste("cm_md5:", md5(cm_path)),
    paste("cmalign:", sub("^#\\s*", "", cmalign_version)),
    paste("trnas:", n_trnas),
    "excluded: none (mitochondrial tRNAs are in a separate table)",
    paste("cca:", cca),
    extra
  )
  writeLines(lines, path)
  cli::cli_inform("Wrote provenance to {path}.")
}

# --- Build a table from GtRNAdb ---

# GtRNAdb's mature tRNA FASTAs have introns removed and no 3' CCA, because
# CCA is added after transcription and is not in the genome. They are in RNA
# and name each tRNA "<Genus_species>_tRNA-...". prepare_gtrnadb_fasta()
# removes the species, as in the E. coli table names, converts U to T for
# readDNAStringSet(), and appends CCA to every sequence. CCA goes on every sequence, not only those
# that lack it, because some acceptor stems end in CCA by chance; with
# strip_cca = TRUE generate_sprinzl_coords() then removes exactly the tail
# added here.
#
# encoded_cca lists the exceptions: genes whose sequence already includes the
# 74-76 tail. A trailing CCA alone does not show that, so check_3p_end() stops
# the build when a tRNA has more bases after 65 than 66-76 can hold.
encoded_cca <- "tRNA-Lys-CTT-11-1" # human
prepare_gtrnadb_fasta <- function(fasta_path, output_path) {
  fa <- Biostrings::readRNAStringSet(fasta_path)
  ids <- sub(" .*", "", names(fa))
  ids <- sub("^.*?_(tRNA-)", "\\1", ids, perl = TRUE)
  seqs <- paste0(
    chartr("U", "T", as.character(fa)),
    ifelse(ids %in% encoded_cca, "", "CCA")
  )
  dna <- Biostrings::DNAStringSet(stats::setNames(seqs, ids))
  Biostrings::writeXStringSet(dna, output_path)
  cli::cli_inform(
    "Wrote {length(dna)} nuclear tRNA{?s} to {output_path}."
  )
  output_path
}

# Positions 66-76 hold 11 bases. More than that after 65, in a tRNA that ends in
# CCACCA, means a second CCA. Without that ending the bases are an insertion, as
# in mouse tRNA-Lys-CTT-13-1, and are left without a number.
check_3p_end <- function(coords) {
  n_after <- coords |>
    dplyr::summarise(
      n = max(seq_index) - seq_index[match("65", sprinzl_label)],
      doubled = endsWith(paste(residue, collapse = ""), "CCACCA"),
      .by = trna_id
    )
  bad <- n_after$trna_id[which(n_after$n > 11 & n_after$doubled)]
  if (length(bad) > 0) {
    cli::cli_abort(
      "More than 11 bases after position 65, so CCA may be doubled: {.val {bad}}."
    )
  }
  coords
}

gtrnadb_url <- "https://gtrnadb.ucsc.edu/genomes/eukaryota"

build_gtrnadb <- function(name, genome_dir, genome) {
  src_url <- paste0(
    gtrnadb_url,
    "/",
    genome_dir,
    "/",
    genome,
    "-mature-tRNAs.fa"
  )
  src_fasta <- file.path(fasta_dir, basename(src_url))
  if (!file.exists(src_fasta)) {
    utils::download.file(src_url, src_fasta, quiet = TRUE)
  }
  nuc_fasta <- file.path(fasta_dir, paste0(name, "-nuclear-tRNAs.fa"))
  prepare_gtrnadb_fasta(src_fasta, nuc_fasta)

  coords <- generate_sprinzl_coords(
    nuc_fasta,
    cm_file,
    strip_cca = TRUE,
    id_prefix = "^$",
    rna_anticodon = FALSE
  ) |>
    check_3p_end() |>
    correct_sprinzl(sprinzl_corrections[[name]]) |>
    # assign_sprinzl() repeats 17a when a D loop has two bases after 17; keep
    # the first and leave the rest unnumbered, as data-raw/mito/build_draft.R
    dplyr::mutate(
      sprinzl_label = replace(sprinzl_label, duplicated(sprinzl_label), NA),
      .by = trna_id
    )
  n_input <- length(Biostrings::fasta.seqlengths(src_fasta))
  stopifnot(length(unique(coords$trna_id)) == n_input)
  fname <- paste0(name, "_global_coords.tsv.gz")
  readr::write_tsv(coords, file.path(out_dir, fname))
  cli::cli_inform(
    "Saved {nrow(coords)} position{?s} for {length(unique(coords$trna_id))} tRNA{?s} to {fname}."
  )
  write_provenance(
    file.path(out_dir, paste0(name, "_global_coords.provenance.txt")),
    table = fname,
    input_fasta = src_fasta,
    cm_path = cm_file,
    n_trnas = length(unique(coords$trna_id)),
    cca = paste(
      "input has no 3' CCA; CCA appended to every sequence except those in",
      "encoded_cca, removed before alignment and labeled 74-76"
    ),
    extra = c(
      paste("source:", src_url),
      paste(
        "corrected by hand (data-raw/sprinzl-corrections.R):",
        if (is.null(sprinzl_corrections[[name]])) {
          "none"
        } else {
          paste(names(sprinzl_corrections[[name]]), collapse = ", ")
        }
      )
    )
  )
  coords
}

cli::cli_h1("Human nuclear tRNAs")
hg38_coords <- build_gtrnadb("hg38", "Hsapi38", "hg38")

cli::cli_h1("Budding yeast nuclear tRNAs")
sacCer_coords <- build_gtrnadb("sacCer", "Scere3", "sacCer3")

cli::cli_h1("Fly nuclear tRNAs")
dm6_coords <- build_gtrnadb("dm6", "Dmela6", "dm6")

cli::cli_h1("Done")

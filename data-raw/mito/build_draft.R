# Draft Sprinzl tables for yeast and fly mitochondrial tRNAs
#
# build_draft() also works for chloroplast tRNAs, with genome = "cp".
#
# Drafts for review: the model choices below are suggestions that nobody has
# approved yet. The tables are bundled with "draft" in their names, and the
# existing yeast table, sacCer_mito_global_coords.tsv.gz, is not replaced.
# data-raw/mito/draft/ lists the model and the unnumbered bases of each tRNA.
#
#   Rscript data-raw/mito/build_draft.R <tRNAscan-SE lib/models folder>
#
# Needs Biostrings, dplyr, readr and cli, and cmalign (Infernal) on PATH.

source("data-raw/sprinzl-functions.R")
source("data-raw/sprinzl-corrections.R")
out_dir <- "data-raw/mito/draft"
dir.create(out_dir, showWarnings = FALSE)

# Model for each tRNA. Fly Ser-GCT has no D arm, so no model gives it columns
# that clover's list of positions can use; it is kept without any positions.
yeast_model <- function(aa, anticodon) "TRNAinf.cm"
fly_model <- function(aa, anticodon) {
  id <- paste0(aa, "-", anticodon)
  if (id == "Ser-GCT") {
    return(NA_character_)
  }
  if (id %in% c("Glu-TTC", "Leu-TAG")) {
    return("TRNAinf.cm")
  }
  if (aa %in% c("Leu", "Ser")) {
    aa <- paste0(aa, anticodon)
  }
  paste0("TRNAinf-mito-vert-", aa, ".cm")
}

unnumbered <- function(seq, id) {
  bases <- strsplit(seq, "")[[1]]
  dplyr::tibble(
    trna_id = id,
    seq_index = seq_along(bases),
    sprinzl_label = NA_character_,
    global_index = NA_integer_,
    region = "unknown",
    residue = bases
  )
}

build_one <- function(seq, name, model, models_dir, encoded_cca) {
  # CCA is added after transcription, so most genes don't include it
  if (!name %in% encoded_cca) {
    seq <- paste0(seq, "CCA")
  }
  if (is.na(model)) {
    return(unnumbered(seq, name))
  }
  fasta <- tempfile(fileext = ".fa")
  on.exit(unlink(fasta))
  Biostrings::writeXStringSet(
    Biostrings::DNAStringSet(stats::setNames(seq, name)),
    fasta
  )
  coords <- generate_sprinzl_coords(
    fasta,
    file.path(models_dir, model),
    strip_cca = TRUE
  )
  # generate_sprinzl_coords() spells anticodons with U; names here use T
  coords$trna_id <- name
  # assign_sprinzl() repeats a label when a loop has more extra bases than
  # there are positions for; keep the first and leave the rest unnumbered
  label <- coords$sprinzl_label
  coords$sprinzl_label[duplicated(label) & !is.na(label)] <- NA_character_
  stopifnot(paste(coords$residue, collapse = "") == seq)
  coords
}

# genome: "mito" or "cp", used in the table's name.
# encoded_cca: names of tRNAs whose gene already includes the 74-76 tail. The
# build stops if one that isn't listed ends up with two.
build_draft <- function(
  fasta,
  organism,
  pick_model,
  models_dir,
  genome = "mito",
  encoded_cca = character()
) {
  fa <- Biostrings::readDNAStringSet(fasta)
  names(fa) <- sub(" .*", "", names(fa))
  parts <- strsplit(names(fa), "-")
  model <- vapply(parts, \(p) pick_model(p[3], p[4]), character(1))

  tables <- Map(
    \(seq, name, model) build_one(seq, name, model, models_dir, encoded_cca),
    as.character(fa),
    names(fa),
    model
  )
  fixes <- sprinzl_corrections[[paste0(organism, "_", genome)]]
  coords <- dplyr::bind_rows(tables) |>
    check_3p_end() |>
    correct_sprinzl(fixes)
  tables <- split(coords, factor(coords$trna_id, names(fa)))
  file <- paste0(organism, "_", genome, "_draft_global_coords")
  table_path <- file.path("inst/extdata/sprinzl", paste0(file, ".tsv.gz"))
  readr::write_tsv(coords, table_path)

  md5 <- \(f) unname(tools::md5sum(f))
  used_models <- file.path(models_dir, sort(unique(model[!is.na(model)])))
  writeLines(
    c(
      paste("table:", basename(table_path)),
      "status: draft; the choice of models is not final",
      paste("built:", format(Sys.Date())),
      "script: data-raw/mito/build_draft.R",
      paste("input_fasta:", fasta),
      paste("input_fasta_md5:", md5(fasta)),
      paste(
        "cmalign:",
        sub("^#\\s*", "", system2("cmalign", "-h", stdout = TRUE)[2])
      ),
      paste("trnas:", length(fa)),
      if (length(encoded_cca) == 0) {
        "cca: not in the genes; appended, and labeled 74-76"
      } else {
        paste(
          "cca: labeled 74-76; appended, except where the gene includes it:",
          paste(encoded_cca, collapse = ", ")
        )
      },
      paste(
        "corrected by hand (data-raw/sprinzl-corrections.R):",
        paste(names(fixes), collapse = ", ")
      ),
      "models: from tRNAscan-SE 2.0.12 (model, md5)",
      paste0("  ", basename(used_models), " ", md5(used_models))
    ),
    file.path("inst/extdata/sprinzl", paste0(file, ".provenance.txt"))
  )

  used <- dplyr::bind_rows(Map(
    function(x, model) {
      gaps <- which(is.na(x$sprinzl_label))
      dplyr::tibble(
        trna_id = x$trna_id[1],
        model = ifelse(is.na(model), "none", model),
        n_unnumbered = length(gaps),
        unnumbered_bases = paste0(x$residue[gaps], gaps, collapse = " ")
      )
    },
    tables,
    model
  ))
  path <- file.path(out_dir, paste0(organism, "_", genome, "_models.tsv"))
  write.table(used, path, sep = "\t", quote = FALSE, row.names = FALSE)
  coords
}

models_dir <- commandArgs(TRUE)[1]
invisible(
  build_draft("data-raw/mito/sacCer3.fa", "sacCer", yeast_model, models_dir)
)
invisible(build_draft("data-raw/mito/dm6.fa", "dm6", fly_model, models_dir))

# Functions that assign Sprinzl coordinates from cmalign output
#
# Sourced by data-raw/sprinzl.R (bacteria and phages) and
# data-raw/sprinzl-euk.R (human and yeast nuclear). This file defines
# functions only, so sourcing it writes nothing.
#
# Needs Biostrings, dplyr and cli, and cmalign (Infernal) on PATH.

# --- CM-to-Sprinzl mapping table ---
#
# The bacterial tRNAscan-SE CM has 93 consensus columns. Each maps to
# a fixed Sprinzl label and structural region. Insert columns between
# consensus positions receive insertion labels (17a, 20a, 20b, 47).
#
# SS_cons structure (93 consensus + inserts):
# (((((((,,<<<<________>>>>,<<<<<_______>>>>>,,<<<<<<<____>>>>>>>,.,
# <<<<<_______>>>>>)))))))::::

# The eukaryotic CM (TRNAinf-euk.cm) has 90 consensus columns. Columns 1-89
# match the bacterial CM column for column; column 90 is the discriminator
# base (73), and there are no columns for the CCA tail (74-76). Pass
# n_cols = 90 for it and strip CCA before aligning (see
# generate_sprinzl_coords()).

build_cm_mapping <- function(n_cols = 93) {
  # Returns a data frame with columns: cm_col, sprinzl_label, region
  stopifnot(n_cols %in% c(90, 93))
  cm <- data.frame(
    cm_col = 1:93,
    sprinzl_label = NA_character_,
    region = NA_character_,
    stringsAsFactors = FALSE
  )

  assign_range <- function(cm_start, cm_end, sp_start, region) {
    idx <- cm_start:cm_end
    cm$sprinzl_label[idx] <<- as.character(
      sp_start:(sp_start + length(idx) - 1)
    )
    cm$region[idx] <<- region
  }

  assign_range(1, 7, 1, "acceptor-stem")
  cm$region[8:9] <- "unknown"
  cm$sprinzl_label[8:9] <- c("8", "9")
  assign_range(10, 13, 10, "D-stem")
  assign_range(14, 21, 14, "D-loop")
  assign_range(22, 25, 22, "D-stem")
  cm$sprinzl_label[26] <- "26"
  cm$region[26] <- "unknown"
  assign_range(27, 31, 27, "anticodon-stem")
  assign_range(32, 38, 32, "anticodon-loop")
  assign_range(39, 43, 39, "anticodon-stem")
  cm$sprinzl_label[44] <- "44"
  cm$region[44] <- "variable-region"
  cm$sprinzl_label[45] <- "45"
  cm$region[45] <- "variable-region"
  # CM 46-52: variable stem 5' (e-positions, handled per-tRNA)
  cm$region[46:52] <- "variable-arm"
  # CM 53-56: variable loop
  cm$sprinzl_label[53:56] <- paste0("e", 1:4)
  cm$region[53:56] <- "variable-arm"
  # CM 57-63: variable stem 3' (e-positions, handled per-tRNA)
  cm$region[57:63] <- "variable-arm"
  cm$sprinzl_label[64] <- "46"
  cm$region[64] <- "variable-region"
  cm$sprinzl_label[65] <- "48"
  cm$region[65] <- "variable-arm"
  assign_range(66, 70, 49, "T-stem")
  assign_range(71, 77, 54, "T-loop")
  assign_range(78, 82, 61, "T-stem")
  assign_range(83, 89, 66, "acceptor-stem")
  cm$sprinzl_label[90] <- "73"
  cm$region[90] <- "acceptor-tail"
  assign_range(91, 93, 74, "acceptor-tail")

  cm[seq_len(n_cols), ]
}

# --- Parse Stockholm alignment ---

parse_stockholm <- function(sto_file) {
  lines <- readLines(sto_file)

  # Extract RF and SS_cons (concatenate across wrapped blocks)
  rf_lines <- grep("^#=GC RF", lines, value = TRUE)
  rf_str <- paste0(sub("^#=GC RF\\s+", "", rf_lines), collapse = "")
  rf_chars <- strsplit(rf_str, "")[[1]]

  ss_lines <- grep("^#=GC SS_cons", lines, value = TRUE)
  ss_str <- paste0(sub("^#=GC SS_cons\\s+", "", ss_lines), collapse = "")
  ss_chars <- strsplit(ss_str, "")[[1]]

  # Extract sequence lines (not comments, not PP, not GC, not blank)
  seq_lines <- lines[!grepl("^#|^//|^$", lines)]
  seq_lines <- seq_lines[!grepl("\\s+PP\\s+", seq_lines)]

  # Concatenate wrapped sequence blocks by name
  seqs <- list()
  for (sl in seq_lines) {
    parts <- strsplit(trimws(sl), "\\s+")[[1]]
    name <- parts[1]
    chunk <- parts[2]
    if (is.null(seqs[[name]])) {
      seqs[[name]] <- chunk
    } else {
      seqs[[name]] <- paste0(seqs[[name]], chunk)
    }
  }

  list(rf = rf_chars, ss = ss_chars, seqs = seqs)
}

# --- Assign Sprinzl positions for one tRNA ---

assign_sprinzl <- function(aln_seq, rf_chars, cm_map) {
  aln_chars <- strsplit(aln_seq, "")[[1]]
  stopifnot(length(aln_chars) == length(rf_chars))

  # First pass: identify CM columns and which have bases
  cm_col <- 0L
  # Track which CM columns in the variable stem have bases
  var_stem5_present <- logical(7) # CM 46-52
  var_stem3_present <- logical(7) # CM 57-63

  for (i in seq_along(aln_chars)) {
    is_cons <- rf_chars[i] != "."
    if (is_cons) {
      cm_col <- cm_col + 1L
    }
    has_base <- toupper(aln_chars[i]) %in% c("A", "C", "G", "U", "T")
    if (has_base && is_cons) {
      if (cm_col >= 46 && cm_col <= 52) {
        var_stem5_present[cm_col - 45] <- TRUE
      }
      if (cm_col >= 57 && cm_col <= 63) {
        var_stem3_present[cm_col - 56] <- TRUE
      }
    }
  }

  # Compute e-position labels for variable stem
  n_stem5 <- sum(var_stem5_present)
  n_stem3 <- sum(var_stem3_present)

  # 5' strand: labels go e11, e12, ..., counting from outer to inner
  # The innermost position (closest to loop) gets the highest index
  # For n bases, labels are: e1(5-n) to e14 if n <= 4
  # For n > 4, extend: e11 to e1n
  stem5_labels <- character(7)
  if (n_stem5 > 0) {
    which_present <- which(var_stem5_present)
    if (n_stem5 <= 4) {
      start_idx <- 5 - n_stem5
    } else {
      start_idx <- 1
    }
    label_idx <- 1
    for (j in which_present) {
      stem5_labels[j] <- paste0("e1", start_idx + label_idx - 1)
      label_idx <- label_idx + 1
    }
  }

  # 3' strand: labels go e2N, e2(N-1), ..., e21 (inner to outer)
  # The innermost position (closest to loop) gets the highest index
  stem3_labels <- character(7)
  if (n_stem3 > 0) {
    which_present <- which(var_stem3_present)
    if (n_stem3 <= 4) {
      start_idx <- 5 - n_stem3
    } else {
      start_idx <- 1
    }
    # 3' strand labels decrease: innermost (leftmost in alignment) gets
    # highest number, outermost (rightmost) gets lowest
    label_idx <- n_stem3
    for (j in which_present) {
      stem3_labels[j] <- paste0("e2", start_idx + label_idx - 1)
      label_idx <- label_idx - 1
    }
  }

  # Second pass: assign Sprinzl positions
  cm_col <- 0L
  seq_pos <- 0L
  prev_cm <- 0L # track previous consensus column for insert labeling
  rows <- list()
  loop_rows <- integer(0) # rows in the 44-48 variable loop, for renumbering

  for (i in seq_along(aln_chars)) {
    is_cons <- rf_chars[i] != "."
    if (is_cons) {
      cm_col <- cm_col + 1L
    }
    has_base <- toupper(aln_chars[i]) %in% c("A", "C", "G", "U", "T")

    if (!has_base) {
      if (is_cons) {
        prev_cm <- cm_col
      }
      next
    }

    seq_pos <- seq_pos + 1L
    residue <- toupper(aln_chars[i])
    # Convert U to T for DNA convention
    if (residue == "U") {
      residue <- "T"
    }

    if (is_cons) {
      # Consensus position
      sp_label <- cm_map$sprinzl_label[cm_col]
      sp_region <- cm_map$region[cm_col]

      # Handle variable stem e-positions
      if (cm_col >= 46 && cm_col <= 52 && is.na(sp_label)) {
        sp_label <- stem5_labels[cm_col - 45]
      }
      if (cm_col >= 57 && cm_col <= 63 && is.na(sp_label)) {
        sp_label <- stem3_labels[cm_col - 56]
      }

      rows[[length(rows) + 1]] <- data.frame(
        seq_index = seq_pos,
        sprinzl_label = sp_label,
        global_index = i,
        region = sp_region,
        residue = residue,
        stringsAsFactors = FALSE
      )
      if (cm_col %in% c(44, 45, 64, 65)) {
        loop_rows <- c(loop_rows, length(rows))
      }
      prev_cm <- cm_col
    } else {
      # Insert position: label based on context
      sp_label <- NA_character_
      sp_region <- "unknown"

      if (prev_cm == 17) {
        # Insert between Sprinzl 17 and 18 → 17a
        sp_label <- "17a"
        sp_region <- "D-loop"
      } else if (prev_cm == 20) {
        # Insert between CM 20 and CM 21 → 20a, 20b. The numbering has no
        # name for a third, as in human tRNA-Leu-CAA-6-1, so it gets none.
        n_prev_inserts <- sum(
          vapply(
            rows,
            \(r) {
              !is.na(r$sprinzl_label) && r$sprinzl_label %in% c("20a", "20b")
            },
            logical(1)
          )
        )
        sp_label <- c("20a", "20b", NA)[min(n_prev_inserts, 2) + 1]
        sp_region <- "D-loop"
      } else if (prev_cm == 64) {
        # Insert between CM 64 and CM 65 → position 47
        sp_label <- "47"
        sp_region <- "variable-arm"
      } else {
        # Other inserts: label based on surrounding context
        sp_region <- cm_map$region[min(prev_cm, 93)]
      }

      rows[[length(rows) + 1]] <- data.frame(
        seq_index = seq_pos,
        sprinzl_label = sp_label,
        global_index = i,
        region = sp_region,
        residue = residue,
        stringsAsFactors = FALSE
      )
      if (prev_cm == 64) {
        loop_rows <- c(loop_rows, length(rows))
      }
    }
  }

  # Variable loop without an arm: the CM columns 44, 45, 64, the insert after
  # 64 and 65 carry 44, 45, 46, 47 and 48, which is right for a five-nucleotide
  # loop. A four-nucleotide loop is numbered 44, 45, 46, 48 whichever of those
  # five slots it fills, so it is numbered by its length, like the e-positions.
  has_arm <- any(
    vapply(rows, \(r) grepl("^e", r$sprinzl_label), logical(1)),
    na.rm = TRUE
  )
  if (length(loop_rows) == 4 && !has_arm) {
    for (k in seq_along(loop_rows)) {
      rows[[loop_rows[k]]]$sprinzl_label <- c("44", "45", "46", "48")[k]
    }
  }

  dplyr::bind_rows(rows)
}

# --- Run cmalign and generate Sprinzl coords ---

# Align globally (-g): in cmalign's default local mode a local end puts "~"
# in the RF line, which shifts the CM column count in assign_sprinzl().
run_cmalign <- function(fasta_path, cm_path) {
  sto_file <- tempfile(fileext = ".sto")
  system2(
    "cmalign",
    args = c("-g", "--notrunc", "-o", sto_file, cm_path, fasta_path),
    stdout = "",
    stderr = ""
  )
  sto_file
}

# Number of consensus columns (CLEN) in a CM file
cm_clen <- function(cm_path) {
  clen <- grep("^CLEN", readLines(cm_path, n = 50), value = TRUE)[1]
  as.integer(sub("^CLEN\\s+", "", clen))
}

# strip_cca: remove a 3' CCA before aligning and label it 74, 75, 76
# afterwards. Needed for the eukaryotic CM, which has no CCA columns.
# id_prefix: regular expression removed from FASTA names to make trna_id.
# rna_anticodon: spell the anticodon in trna_id with U, as the bundled E. coli
# and T4 tables do. The eukaryotic tables use T, as in GtRNAdb.
generate_sprinzl_coords <- function(
  fasta_path,
  cm_path,
  strip_cca = FALSE,
  id_prefix = "^host-|^phage-",
  rna_anticodon = TRUE
) {
  # Convert FASTA to RNA if needed
  fa <- Biostrings::readDNAStringSet(fasta_path)
  cm_map <- build_cm_mapping(cm_clen(cm_path))

  cli::cli_inform(
    "Aligning {length(fa)} sequence{?s} against {basename(cm_path)}."
  )

  # Align each sequence individually to avoid batch alignment artifacts
  # (batch alignments can introduce ~ characters in the RF line for
  # elided consensus columns, which breaks CM column counting)
  results <- list()
  for (i in seq_along(fa)) {
    name <- names(fa)[i]
    seq_i <- fa[i]
    has_cca <- strip_cca && endsWith(as.character(seq_i), "CCA")
    if (has_cca) {
      seq_i <- Biostrings::subseq(seq_i, end = Biostrings::width(seq_i) - 3)
    }
    rna_file <- tempfile(fileext = ".fa")
    rna <- Biostrings::RNAStringSet(seq_i)
    Biostrings::writeXStringSet(rna, rna_file)

    sto_file <- run_cmalign(rna_file, cm_path)
    parsed <- parse_stockholm(sto_file)
    unlink(c(rna_file, sto_file))

    coords <- assign_sprinzl(parsed$seqs[[name]], parsed$rf, cm_map)
    if (has_cca) {
      n <- nrow(coords)
      coords <- dplyr::bind_rows(
        coords,
        data.frame(
          seq_index = coords$seq_index[n] + 1:3,
          sprinzl_label = c("74", "75", "76"),
          global_index = length(parsed$rf) + 1:3,
          region = "acceptor-tail",
          residue = c("C", "C", "A")
        )
      )
    }
    # Build trna_id: strip prefix, convert anticodon DNA→RNA if asked
    trna_id <- sub(id_prefix, "", name)
    if (rna_anticodon) {
      trna_id <- sub(
        "(tRNA-[A-Za-z0-9]+-)([ACGT]{3})",
        paste0(
          "\\1",
          chartr(
            "T",
            "U",
            sub(".*tRNA-[A-Za-z0-9]+-([ACGT]{3}).*", "\\1", name)
          )
        ),
        trna_id
      )
    }
    coords$trna_id <- trna_id
    results[[name]] <- coords
  }

  dplyr::bind_rows(results) |>
    dplyr::select(
      trna_id,
      seq_index,
      sprinzl_label,
      global_index,
      region,
      residue
    )
}

# --- Check for a doubled CCA tail ---

# The build scripts add CCA to each gene, so a tRNA that ends in CCACCA either
# got a second tail or has a gene that ends in CCA by chance. Positions 66-76
# hold 11 bases: more than that after 65 means a second tail, and stops the
# build. Without the CCACCA ending the extra bases are an insertion, as in mouse
# tRNA-Lys-CTT-13-1, and are left without a number.
check_3p_end <- function(coords) {
  ends <- coords |>
    dplyr::summarise(
      n = max(seq_index) - seq_index[match("65", sprinzl_label)],
      doubled = endsWith(paste(residue, collapse = ""), "CCACCA"),
      .by = trna_id
    ) |>
    dplyr::filter(doubled)
  bad <- ends$trna_id[which(ends$n > 11)]
  if (length(bad) > 0) {
    cli::cli_abort(c(
      "More than 11 bases after position 65, so CCA may be doubled: {.val {bad}}.",
      i = "If the gene includes the CCA tail, add its name to {.code encoded_cca}."
    ))
  }
  fine <- ends$trna_id[which(ends$n <= 11)]
  if (length(fine) > 0) {
    cli::cli_inform(
      "{length(fine)} gene{?s} end{?s/} in CCA by chance and still got the tail,
       which fits positions 74-76: {.val {fine}}."
    )
  }
  unknown <- ends$trna_id[is.na(ends$n)]
  if (length(unknown) > 0) {
    cli::cli_warn(
      "CCA may be doubled in {.val {unknown}}. Without a position 65 this can't
       be checked, so look at the end of {?its/their} sequence{?s}."
    )
  }
  coords
}

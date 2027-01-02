# Build the bundled tables of tRNA identity elements
#
# Source: Giege R, Eriani G (2023) "The tRNA identity landscape for
# aminoacylation and beyond", Nucleic Acids Research 51(4):1528-1570,
# doi:10.1093/nar/gkad007.
#
# Input, in data-raw/:
# - identity-determinants.tsv: the Bacteria and Eukarya rows of Table 1, one
#   element per line, written as the paper writes them ("G2-C71" is a base
#   pair, "G3.U70" a wobble pair, "G15:G48" a tertiary contact, "A/G73" two
#   possible bases). It also holds the elements that the paper names in its text
#   and draws in Figure 2, and corrections to Table 1. `source` says which.
# - identity-antideterminants.tsv: the rows of Table 3 for E. coli, yeast and
#   human.
#
# Table 1 pools the species studied in each domain of life. An element goes into
# an organism's rows only if at least one of its bundled tRNAs for that amino
# acid has the named bases. The others are listed, with the reason, in
# data-raw/identity-left-out.tsv.
#
# Run with: Rscript data-raw/identity.R

library(dplyr, warn.conflicts = FALSE)

out_dir <- "inst/extdata/identity"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

organism_map <- tibble(
  organism = c(
    "Escherichia coli",
    "Saccharomyces cerevisiae",
    "Homo sapiens"
  ),
  domain = c("Bacteria", "Eukarya", "Eukarya")
)
coords_files <- c(
  "Escherichia coli" = "ecoliK12_global_coords.tsv.gz",
  "Saccharomyces cerevisiae" = "sacCer_global_coords.tsv.gz",
  "Homo sapiens" = "hg38_global_coords.tsv.gz"
)

# -- Bases of the bundled tRNAs --
read_bases <- function(file) {
  x <- utils::read.delim(
    file.path("inst/extdata/sprinzl", file),
    colClasses = "character"
  )
  tibble(
    trna_id = x$trna_id,
    amino_acid = sub("^tRNA-([A-Za-z]+).*", "\\1", x$trna_id),
    position = x$sprinzl_label,
    base = chartr("T", "U", x$residue)
  )
}
bases <- lapply(coords_files, read_bases)

# -- Parse an element into its bases --
parse_element <- function(element) {
  hits <- regmatches(
    element,
    gregexpr("([ACGUNRY](/[ACGU])*)(-1|[0-9]+a?)", element)
  )[[1]]
  separator <- sub(".*[0-9]a?([-.:x])[ACGUNRY].*", "\\1", element)
  tibble(
    nucleotide = sub("(-1|[0-9]+a?)$", "", hits),
    sprinzl_pos = sub("^[ACGUNRY/]+", "", hits),
    separator = if (length(hits) > 1) separator else NA_character_
  )
}

base_codes <- list(
  N = c("A", "C", "G", "U"),
  R = c("A", "G"),
  Y = c("C", "U")
)
allowed_bases <- function(nucleotide) {
  base_codes[[nucleotide]] %||% strsplit(nucleotide, "/")[[1]]
}

# Does any tRNA of this organism have every base of the element?
find_element <- function(parts, organism, amino_acid) {
  # The bundled coordinates have no label for G-1 of tRNA-His, which the paper
  # calls an identity element in all three domains of life
  if (identical(parts$sprinzl_pos, "-1")) {
    return(TRUE)
  }
  trnas <- bases[[organism]]
  trnas <- trnas[trnas$amino_acid == amino_acid, ]
  ids <- unique(trnas$trna_id)
  for (i in seq_len(nrow(parts))) {
    hit <- trnas$position == parts$sprinzl_pos[i] &
      trnas$base %in% allowed_bases(parts$nucleotide[i])
    ids <- intersect(ids, trnas$trna_id[hit])
  }
  length(ids) > 0
}

# -- Strength, from Figure 2 --
# Positions drawn in red, "conserved or nearly conserved strong" elements. Every
# other element is "weak": yellow in the figure, "weak determinants or
# determinants not conserved in the three domains of life", or not drawn.
anticodon <- c("34", "35", "36")
strong <- list(
  Ala = c("3", "70"),
  Arg = c("20", "35", "36", "73"),
  Asn = c(anticodon, "73"),
  Asp = c(anticodon, "38", "73"),
  Cys = c("15", "48", anticodon, "73"),
  Gln = c("1", "2", "3", "70", "71", "72", anticodon, "37", "38"),
  Glu = c(anticodon, "37"),
  Gly = c("35", "36", "73"),
  His = c("-1", "73"),
  Ile = c(anticodon, "73"),
  Leu = "73",
  Lys = c("35", "73"),
  Met = c(anticodon, "73"),
  Phe = c(anticodon, "73"),
  Pro = c("15", "35", "36", "37", "48", "72", "73"),
  Ser = c("30", "40", "73"),
  Thr = c("1", "72", anticodon),
  Trp = c("1", "72", anticodon, "73"),
  Tyr = c("34", "35", "73"),
  Val = c("35", "36", "73")
)

# -- Conserved in all three domains of life, from Table 4 --
universal <- list(
  Cys = c("U73", "G34", "C35", "A36"),
  Ile = "A35",
  Leu = c("A73", "long variable arm"),
  Met = "A73",
  Val = c("A73", "A35"),
  Trp = c("C34", "C35", "A36"),
  Tyr = c("A73", "G34", "U35"),
  Ala = c("G3", "U70"),
  Gly = c("G3", "C70", "C35", "C36"),
  Pro = c("G35", "G36"),
  Thr = c("G1", "C72", "G34", "U36"),
  Phe = c("A73", "G34", "A35", "A36")
)

find_region <- function(position) {
  n <- suppressWarnings(as.integer(sub("a$", "", position)))
  case_when(
    n == 73 ~ "discriminator",
    n <= 7 | n >= 66 ~ "acceptor_stem",
    n %in% c(8, 9, 26) ~ "linker",
    n <= 25 ~ "d_arm",
    n %in% 32:38 ~ "anticodon_loop",
    n <= 43 ~ "anticodon_stem",
    n <= 48 ~ "variable_loop",
    TRUE ~ "t_arm"
  )
}

pair_types <- c("-" = "wc", "." = "wobble", ":" = "tertiary", "x" = "mismatch")

pair_names <- c(
  wc = " base pair",
  wobble = " wobble pair",
  tertiary = " tertiary pair",
  mismatch = " mismatch"
)

name_element <- function(parts) {
  name <- paste0(parts$nucleotide, parts$sprinzl_pos, collapse = "-")
  if (nrow(parts) == 2) {
    paste0(name, pair_names[[pair_types[[parts$separator[1]]]]])
  } else if (nrow(parts) == 3) {
    paste0(name, " base triple")
  } else {
    name
  }
}

# -- One row per base and organism --
expand_element <- function(row, organism) {
  domain <- organism_map$domain[organism_map$organism == organism]
  note <- if (nzchar(row$note)) paste0(" (", row$note, ")") else ""
  out <- tibble(
    amino_acid = row$amino_acid,
    organism = organism,
    domain = domain
  )
  if (row$element %in% c("long variable arm", "-47")) {
    # Structural elements have no base to point at
    return(mutate(
      out,
      sprinzl_pos = NA_character_,
      nucleotide = NA_character_,
      region = "variable_loop",
      pair_pos = NA_character_,
      pair_type = NA_character_,
      description = if (row$element == "-47") {
        "no base at position 47"
      } else {
        "long variable arm (structural determinant)"
      }
    ))
  }

  parts <- parse_element(row$element)
  paired <- nrow(parts) == 2
  bind_cols(
    out[rep(1, nrow(parts)), ],
    tibble(
      sprinzl_pos = parts$sprinzl_pos,
      nucleotide = parts$nucleotide,
      region = find_region(parts$sprinzl_pos),
      pair_pos = if (paired) rev(parts$sprinzl_pos) else NA_character_,
      pair_type = if (paired) {
        unname(pair_types[parts$separator])
      } else {
        NA_character_
      },
      description = paste0(name_element(parts), note)
    )
  )
}

build_rows <- function(table, extra) {
  rows <- list()
  left_out <- list()
  for (i in seq_len(nrow(table))) {
    row <- table[i, ]
    organisms <- organism_map$organism[
      organism_map$domain == row$applies_to |
        organism_map$organism == row$applies_to
    ]
    parts <- parse_element(row$element)
    for (organism in organisms) {
      if (nrow(parts) > 0 && !find_element(parts, organism, row$amino_acid)) {
        left_out[[length(left_out) + 1]] <- tibble(
          amino_acid = row$amino_acid,
          organism = organism,
          element = row$element,
          source = row$source,
          reason = paste("No", row$amino_acid, "tRNA of this organism has it")
        )
        next
      }
      rows[[length(rows) + 1]] <- bind_cols(
        expand_element(row, organism),
        row[extra],
        row["source"]
      )
    }
  }
  list(rows = bind_rows(rows), left_out = bind_rows(left_out))
}

read_elements <- function(file) {
  x <- utils::read.delim(
    file.path("data-raw", file),
    colClasses = "character",
    na.strings = character(),
    quote = ""
  )
  x$source <- ifelse(
    startsWith(x$source, "T"),
    paste("Giege and Eriani 2023,", x$source),
    x$source
  )
  as_tibble(x)
}

family <- function(amino_acid) sub("^[fi]Met$", "Met", amino_acid)

# -- Determinants --
det <- build_rows(read_elements("identity-determinants.tsv"), "strength")
determinants <- det$rows |>
  rowwise() |>
  mutate(
    universal = (if (is.na(sprinzl_pos)) {
      description == "long variable arm (structural determinant)" &&
        "long variable arm" %in% universal[[amino_acid]]
    } else {
      any(
        paste0(allowed_bases(nucleotide), sprinzl_pos) %in%
          universal[[family(amino_acid)]]
      )
    }),
    strength = case_when(
      nzchar(strength) ~ strength,
      # Table 4 and the red arrow in Figure 2
      description == "long variable arm (structural determinant)" ~ "strong",
      sprinzl_pos %in% strong[[family(amino_acid)]] ~ "strong",
      TRUE ~ "weak"
    )
  ) |>
  ungroup() |>
  arrange(match(organism, organism_map$organism)) |>
  select(
    amino_acid,
    organism,
    domain,
    sprinzl_pos,
    nucleotide,
    region,
    strength,
    pair_pos,
    pair_type,
    universal,
    description,
    source
  )

# -- Antideterminants --
anti <- build_rows(
  read_elements("identity-antideterminants.tsv"),
  "against_aars"
)
antideterminants <- anti$rows |>
  mutate(
    description = paste0(
      description,
      " in tRNA-",
      amino_acid,
      " blocks ",
      against_aars
    )
  ) |>
  select(
    amino_acid,
    organism,
    domain,
    sprinzl_pos,
    nucleotide,
    region,
    against_aars,
    pair_pos,
    pair_type,
    description,
    source
  )

# -- What the paper lists and clover leaves out --
not_named <- tibble(
  amino_acid = c("Met", "iMet"),
  organism = "Saccharomyces cerevisiae, Homo sapiens",
  element = "tertiary interaction",
  source = "Giege and Eriani 2023, Table 1",
  reason = "The paper doesn't say which bases"
)
left_out <- bind_rows(
  determinant = bind_rows(det$left_out, not_named),
  antideterminant = anti$left_out,
  .id = "type"
)
utils::write.table(
  left_out,
  "data-raw/identity-left-out.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# -- Save --
cli::cli_inform("Saving determinants ({nrow(determinants)} rows).")
saveRDS(determinants, file.path(out_dir, "determinants.rds"))

cli::cli_inform("Saving antideterminants ({nrow(antideterminants)} rows).")
saveRDS(antideterminants, file.path(out_dir, "antideterminants.rds"))

cli::cli_inform("Saving organism map ({nrow(organism_map)} rows).")
saveRDS(organism_map, file.path(out_dir, "organism_map.rds"))

cli::cli_inform("Done.")

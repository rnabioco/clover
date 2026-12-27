# Check a table of Sprinzl positions before using it
#
#   Rscript data-raw/check-sprinzl.R <table.tsv.gz> [<input.fa>]
#
# <input.fa> is the FASTA the table was built from. With it, the script also
# checks that every tRNA is there with its whole sequence.
#
# Prints one line per check and names each tRNA to look at. A tRNA that is
# named is unusual or misnumbered: read its sequence to find out which.
# vignettes/articles/new-organism.Rmd explains each check.
#
# Needs readr, and Biostrings when an input FASTA is given.

args <- commandArgs(TRUE)
if (!length(args) %in% 1:2) {
  stop("Usage: Rscript data-raw/check-sprinzl.R <table.tsv.gz> [<input.fa>]")
}
coords <- readr::read_tsv(
  args[1],
  col_types = readr::cols(sprinzl_label = "c", .default = "?"),
  na = c("", "NA"),
  progress = FALSE
)
coords <- coords[order(coords$trna_id, coords$seq_index), ]
trnas <- split(coords, coords$trna_id)
n <- length(trnas)

report <- function(what, ok, look_at) {
  cat(sprintf("%-42s %d of %d\n", what, ok, n))
  for (line in look_at) {
    cat("    look at", line, "\n")
  }
}
numbered <- vapply(trnas, \(x) any(!is.na(x$sprinzl_label)), logical(1))
bases_at <- function(x, labels) {
  paste(x$residue[x$sprinzl_label %in% labels], collapse = "")
}

# Every tRNA of the input is there, with its whole sequence
if (length(args) == 2) {
  fa <- Biostrings::readBStringSet(args[2])
  input <- chartr("U", "T", toupper(as.character(fa)))
  names(input) <- sub("^.*?_(tRNA-)", "\\1", sub(" .*", "", names(fa)))
  table <- vapply(trnas, \(x) paste(x$residue, collapse = ""), "")
  table <- table[names(input)]
  # The table includes the CCA tail; the input may not
  same <- table == input | table == paste0(input, "CCA")
  same[is.na(same)] <- FALSE
  cat(sprintf(
    "%-42s %d of %d\n",
    "Input tRNAs with the same sequence",
    sum(same),
    length(input)
  ))
  for (id in names(input)[!same]) {
    cat("    look at", id, "\n")
  }
}

# The anticodon in the name is at 34-36
named <- sub("^.*tRNA-[^-]+-([ACGTUN]{3}).*$", "\\1", names(trnas))
named <- chartr("U", "T", named)
found <- vapply(trnas, bases_at, "", labels = c("34", "35", "36"))
ok <- found == named
report(
  "Anticodon at 34-36",
  sum(ok),
  ifelse(
    numbered,
    paste0(names(trnas), ": ", found, " at 34-36, ", named, " in the name"),
    paste0(names(trnas), ": no positions at all")
  )[!ok]
)

# No position is used twice in one tRNA
twice <- vapply(
  trnas,
  \(x) {
    labels <- x$sprinzl_label[!is.na(x$sprinzl_label)]
    paste(unique(labels[duplicated(labels)]), collapse = ", ")
  },
  ""
)
report(
  "No position used twice",
  sum(twice == ""),
  paste0(names(trnas), ": ", twice)[twice != ""]
)

# Bases without a position
gaps <- vapply(
  trnas,
  \(x) {
    i <- which(is.na(x$sprinzl_label))
    paste0(x$residue[i], x$seq_index[i], collapse = " ")
  },
  ""
)
report(
  "Every base has a position",
  sum(gaps == ""),
  paste0(names(trnas), ": ", gaps)[gaps != "" & numbered]
)

# Bases that almost all nuclear tRNAs share
cat("\nPosition  Usual base  tRNAs with it\n")
usual <- c(
  "8" = "T",
  "14" = "A",
  "18" = "G",
  "19" = "G",
  "33" = "T",
  "54" = "T",
  "55" = "T",
  "56" = "C",
  "58" = "A"
)
for (label in names(usual)) {
  has <- vapply(trnas, bases_at, "", labels = label) == usual[[label]]
  cat(sprintf("%-9s %-11s %d of %d\n", label, usual[[label]], sum(has), n))
}

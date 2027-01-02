# Record why a base in the bundled Sprinzl tables has no number
#
# Lists every base without a number from the tables in inst/extdata/sprinzl and
# adds a reading of each one: an extra base, or a mistake in the table. Stops
# when a base has no reading, or a reading has no base, so a rebuilt table has
# to be read again. Changes no number.
#
# The readings rest on each tRNA's own sequence and base pairs, not on published
# structures. For the older yeast mitochondrial table, sacCer_mito, they rest on
# a comparison with sacCer_mito_draft, which has the same sequences.
#
# Run from the package root:
#   Rscript data-raw/bases-without-number.R

library(dplyr)

dir <- "inst/extdata/sprinzl"
files <- sort(list.files(dir, "_global_coords\\.tsv\\.gz$"))
names(files) <- sub("_global_coords.tsv.gz", "", files, fixed = TRUE)

# A second base with the same number counts as having none, as in plots
read_table <- function(file) {
  readr::read_tsv(
    file.path(dir, file),
    col_types = readr::cols(sprinzl_label = "c", .default = "?"),
    progress = FALSE
  ) |>
    arrange(trna_id, seq_index) |>
    mutate(
      repeated = !is.na(sprinzl_label) & duplicated(sprinzl_label),
      number = replace(sprinzl_label, repeated, NA),
      .by = trna_id
    )
}
tables <- bind_rows(lapply(files, read_table), .id = "table") |>
  mutate(whole = all(is.na(number)), .by = c(table, trna_id))

unnumbered <- tables |>
  mutate(
    last = cummax(if_else(is.na(number), 0L, row_number())),
    after = number[replace(last, last == 0, NA)],
    .by = c(table, trna_id)
  ) |>
  filter(is.na(number), !whole) |>
  select(table, trna_id, pos = seq_index, residue, after, repeated)

# --- Read one by one ---

stem_bulge <- function(stem) {
  paste0(
    "One base too many in the ",
    stem,
    ". The bases on either side of it pair with the other strand, and this one ",
    "has no partner."
  )
}
sec_acceptor <- paste(
  "The numbering has room for seven pairs in the acceptor stem. The stem of",
  "this tRNA is longer, which leaves two more bases before position 10 than",
  "there are numbers for."
)
sec_pair <- paste(
  "The numbering has room for seven pairs in the acceptor stem. The stem of",
  "this tRNA is longer, and this base can pair with G9 in the extra part."
)

read_by_hand <- tribble(
  ~table                                                                                                                                                                           , ~trna_id            , ~pos , ~reading        , ~reason                      ,
  "dm6"                                                                                                                                                                            , "tRNA-SeC-TCA-1-1"  ,   10 , "extra base"    , sec_acceptor                 ,
  "dm6"                                                                                                                                                                            , "tRNA-SeC-TCA-1-1"  ,   11 , "extra base"    , sec_acceptor                 ,
  "dm6"                                                                                                                                                                            , "tRNA-SeC-TCA-1-1"  ,   78 , "extra base"    , sec_pair                     ,
  "dm6_mito_draft"                                                                                                                                                                 , "mito-tRNA-Lys-CTT" ,   51 , "extra base"    ,
  "The T loop has eight bases, and there are numbers for seven."                                                                                                                   ,
  "ecoliK12"                                                                                                                                                                       , "tRNA-SeC-UCA-1-1"  ,    8 , "extra base"    ,
  "The numbering has room for seven pairs in the acceptor stem. This tRNA has eight, and this base and G84 are the eighth."                                                        ,
  "ecoliK12"                                                                                                                                                                       , "tRNA-SeC-UCA-1-1"  ,    9 , "table mistake" ,
  "This base comes right before number 9, and no base in this tRNA has number 8. The table skipped a base it had a number for."                                                    ,
  "ecoliK12"                                                                                                                                                                       , "tRNA-SeC-UCA-1-1"  ,   57 , "table mistake" ,
  "The loop of the variable arm has five numbers, e1 to e5. The script that built this table only knows e1 to e4, so it left the fifth base without a number."                     ,
  "ecoliK12"                                                                                                                                                                       , "tRNA-SeC-UCA-1-1"  ,   58 , "extra base"    ,
  "The loop of the variable arm has six bases, and there are numbers for five, e1 to e5."                                                                                          ,
  "ecoliK12"                                                                                                                                                                       , "tRNA-SeC-UCA-1-1"  ,   84 , "extra base"    ,
  "The numbering has room for seven pairs in the acceptor stem. This tRNA has eight, and this base and C8 are the eighth."                                                         ,
  "ecoliK12"                                                                                                                                                                       , "tRNA-Ser-GCU-1-1"  ,   57 , "table mistake" ,
  "The loop of the variable arm has five numbers, e1 to e5. The script that built this table only knows e1 to e4, so it left the fifth base without a number."                     ,
  "hg38"                                                                                                                                                                           , "tRNA-Asn-GTT-25-1" ,   43 , "extra base"    , stem_bulge("anticodon stem") ,
  "hg38"                                                                                                                                                                           , "tRNA-Gly-GCC-5-1"  ,   51 , "extra base"    ,
  "The T loop has eight bases, and there are numbers for seven."                                                                                                                   ,
  "hg38"                                                                                                                                                                           , "tRNA-Leu-CAA-5-1"  ,   45 , "extra base"    ,
  "The variable loop has six bases, and there are numbers for five, 44 to 48."                                                                                                     ,
  "hg38"                                                                                                                                                                           , "tRNA-Leu-CAA-6-1"  ,   22 , "extra base"    ,
  "Three bases lie between positions 20 and 21, and there are numbers for two, 20a and 20b."                                                                                       ,
  "hg38"                                                                                                                                                                           , "tRNA-Phe-GAA-4-1"  ,   42 , "extra base"    , stem_bulge("anticodon stem") ,
  "hg38"                                                                                                                                                                           , "tRNA-Phe-GAA-6-1"  ,   42 , "extra base"    , stem_bulge("anticodon stem") ,
  "hg38"                                                                                                                                                                           , "tRNA-SeC-TCA-1-1"  ,   10 , "extra base"    , sec_acceptor                 ,
  "hg38"                                                                                                                                                                           , "tRNA-SeC-TCA-1-1"  ,   11 , "extra base"    , sec_acceptor                 ,
  "hg38"                                                                                                                                                                           , "tRNA-SeC-TCA-1-1"  ,   78 , "extra base"    , sec_pair                     ,
  "hg38"                                                                                                                                                                           , "tRNA-Ser-GCT-6-1"  ,    8 , "extra base"    ,
  "Four bases lie between the acceptor stem and the D stem, and there are numbers for two, 8 and 9."                                                                               ,
  "hg38"                                                                                                                                                                           , "tRNA-Ser-GCT-6-1"  ,    9 , "extra base"    ,
  "Four bases lie between the acceptor stem and the D stem, and there are numbers for two, 8 and 9."                                                                               ,
  "hg38"                                                                                                                                                                           , "tRNA-Thr-CGT-5-1"  ,   42 , "extra base"    , stem_bulge("anticodon stem") ,
  "hg38_mito"                                                                                                                                                                      , "mito-tRNA-Lys-TTT" ,   55 , "extra base"    ,
  "The T loop has nine bases, and there are numbers for seven."                                                                                                                    ,
  "hg38_mito"                                                                                                                                                                      , "mito-tRNA-Lys-TTT" ,   56 , "extra base"    ,
  "The T loop has nine bases, and there are numbers for seven."                                                                                                                    ,
  "phageT4"                                                                                                                                                                        , "tRNA-Ile2-CAU"     ,   23 , "extra base"    , stem_bulge("D stem")         ,
  "phageT4"                                                                                                                                                                        , "tRNA-Pro-UGG"      ,   74 , "extra base"    ,
  "Two bases lie between the acceptor stem and the CCA end, and there is a number for one, 73."                                                                                    ,
  "sacCer_mito_draft"                                                                                                                                                              , "mito-tRNA-Lys-TTT" ,   50 , "extra base"    , stem_bulge("T stem")         ,
  "sacCer_mito_draft"                                                                                                                                                              , "mito-tRNA-Met-CAT" ,   50 , "extra base"    , stem_bulge("T stem")         ,
  "sacCer_mito_draft"                                                                                                                                                              , "mito-tRNA-Phe-GAA" ,   50 , "extra base"    , stem_bulge("T stem")         ,
  "sacCer_mito_draft"                                                                                                                                                              , "mito-tRNA-Ser-GCT" ,   25 , "extra base"    ,
  "Two bases lie between the D stem and the anticodon stem, and there is a number for one, 26."                                                                                    ,
  "sacCer_mito_draft"                                                                                                                                                              , "mito-tRNA-Ser-GCT" ,   47 , "table mistake" ,
  "The table treats this base as one too many in the stem of the variable arm. But GAATT pairs with AATTC there with no base left over, and there are numbers for all five pairs." ,
  "sacCer_mito_draft"                                                                                                                                                              , "mito-tRNA-Thr-TAG" ,   32 , "extra base"    ,
  "The anticodon loop has eight bases, and there are numbers for seven."
)

# --- The older yeast mitochondrial table, by comparison with the draft ---

number_order <- c(
  1:17,
  "17a",
  18:20,
  "20a",
  "20b",
  21:45,
  paste0("e", c(11:17, 1:5, 27:21)),
  46:76
)

# The numbers on either side of a base, when some between them are not used
skipped_between <- function(number, i) {
  numbered <- which(!is.na(number))
  ends <- number[c(
    max(numbered[numbered < i], -Inf),
    min(numbered[numbered > i], Inf)
  )]
  at <- match(ends, number_order)
  if (anyNA(at) || at[2] - at[1] < 2) {
    return(NULL)
  }
  between <- number_order[(at[1] + 1):(at[2] - 1)]
  if (all(between %in% number)) NULL else ends
}

compare_with_draft <- function(x) {
  id <- chartr("U", "T", x$trna_id[1])
  draft <- filter(tables, table == "sacCer_mito_draft", trna_id == id)
  # Three tRNAs in the older table have no CCA
  draft <- draft[seq_len(nrow(x)), ]
  stopifnot(identical(draft$residue, x$residue))

  rows <- which(is.na(x$number))
  reasons <- vapply(
    rows,
    function(i) {
      if (is.na(draft$number[i])) {
        return(stem_bulge("T stem"))
      }
      ends <- skipped_between(x$number, i)
      why <- if (x$repeated[i]) {
        paste0(
          "The table gives number ",
          x$sprinzl_label[i],
          " to two bases. Plots use the first, so this one counts as having ",
          "no number."
        )
      } else if (!is.null(ends)) {
        paste0(
          "The table goes from number ",
          ends[1],
          " to ",
          ends[2],
          " and skips this base, although at least one number in between is unused."
        )
      } else {
        paste(
          "The table has the numbers near this base in the wrong place, and",
          "left this base without one."
        )
      }
      paste(why, "The newer table, sacCer_mito_draft, gives it a number.")
    },
    character(1)
  )
  tibble(
    table = "sacCer_mito",
    trna_id = x$trna_id[1],
    pos = x$seq_index[rows],
    reading = if_else(
      is.na(draft$number[rows]),
      "extra base",
      "table mistake"
    ),
    reason = reasons
  )
}
older <- filter(tables, table == "sacCer_mito")
read_by_comparison <- older |>
  filter(trna_id %in% trna_id[is.na(number)]) |>
  group_split(trna_id) |>
  lapply(compare_with_draft) |>
  bind_rows()

# --- tRNAs without any number ---

whole <- tables |>
  filter(whole) |>
  distinct(table, trna_id) |>
  mutate(
    reading = "no D arm",
    reason = paste(
      "The numbering expects a D arm. This tRNA has none, so none of its bases",
      "has a number."
    )
  )
stopifnot(identical(unique(whole$trna_id), "mito-tRNA-Ser-GCT"))

# --- Save ---

readings <- bind_rows(read_by_hand, read_by_comparison)
key <- c("table", "trna_id", "pos")
unread <- anti_join(unnumbered, readings, by = key)
gone <- anti_join(readings, unnumbered, by = key)
if (nrow(unread) + nrow(gone) > 0) {
  print(unread)
  print(gone)
  stop("Read the bases listed first, and remove the readings listed second.")
}

record <- unnumbered |>
  select(-repeated) |>
  inner_join(readings, by = key, relationship = "one-to-one") |>
  bind_rows(whole) |>
  arrange(table, trna_id, pos)
readr::write_tsv(record, file.path(dir, "bases_without_number.tsv"))

writeLines(
  c(
    "table: bases_without_number.tsv",
    paste("built:", format(Sys.Date())),
    "script: data-raw/bases-without-number.R",
    paste(
      "readings: from each tRNA's sequence and base pairs, not from published",
      "structures; sacCer_mito by comparison with sacCer_mito_draft"
    ),
    "tables read (file, md5):",
    paste0("  ", files, " ", tools::md5sum(file.path(dir, files)))
  ),
  file.path(dir, "bases_without_number.provenance.txt")
)
print(count(record, table, reading), n = Inf)

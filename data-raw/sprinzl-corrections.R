# Sprinzl numbers corrected by hand
#
# In these tRNAs, cmalign leaves a base without a number while a number that
# fits it is unused. Each entry gives the whole sequence, the first base to
# renumber, the new numbers from there on, and the reason. The reasons rest on
# the sequence and its base pairs, not on published structures.
#
# Sourced by data-raw/sprinzl-euk.R and data-raw/mito/build_draft.R.

leu_tag_arm <- list(
  sequence = paste0(
    "GGCAGCGTGGCCGAGCGGTCTAAGGCGCTGGTTTTAGGCACCAGTCCGAAAGGGCGTGGGTTCGAATCCC",
    "ACCGCTGTCACCA"
  ),
  from = 46,
  labels = c("e13", "e14", "e1", "e2", "e3", "e4", "e24", "e23", "46"),
  why = paste(
    "CC and GG pair around the loop GAAA, so these bases are the variable arm.",
    "The other fly Leu tRNAs have numbers there"
  )
)

sprinzl_corrections <- list(
  sacCer = list(
    "tRNA-Asp-GTC-2-1" = list(
      sequence = paste0(
        "TCCAACAAGTTTAATGGTCAGAATGGGCGCTTGTCGCGTGCCAGATCGGGGTTCAATTCCCCGTCGCGG",
        "AGCCA"
      ),
      from = 4,
      labels = c("4", "5", "6", "7", "9"),
      why = paste(
        "Eight bases precede position 10, one fewer than in the other Asp",
        "tRNAs, so one number is unused and no base is extra. A7 pairs with",
        "T66, and A9 matches the other Asp tRNAs, which leaves 8 unused"
      )
    )
  ),
  dm6 = list(
    "tRNA-Leu-TAG-1-1" = leu_tag_arm,
    "tRNA-Leu-TAG-1-2" = leu_tag_arm,
    "tRNA-SeC-TCA-1-1" = list(
      sequence = paste0(
        "GCCCCACTGAACTTCGGTGGTCCGGGGTGCGGACTTCAAATCCGTAGTCGATTTGCGTCGAAGTGGTTCG",
        "ATTCCACCTGGGGGGCGCCA"
      ),
      from = 9,
      labels = "9",
      why = "Human SeC has T8 and G9 in the same place"
    )
  ),
  dm6_mito = list(
    "mito-tRNA-Leu-TAA" = list(
      sequence = "TCTAATATGGCAGATTAGTGCAATAGATTTAAGCTCTATATATAAAGTATTTTACTTTTATTAGAACCA",
      from = 42,
      labels = as.character(c(46, 48:58, 61:65)),
      why = paste(
        "AAAGT and ACTTT pair as the T stem with no base left over, which",
        "leaves a T loop of five bases"
      )
    )
  ),
  sacCer_mito = list(
    "mito-tRNA-Tyr-GTA" = list(
      sequence = paste0(
        "GGAGGGATTTTCAATGTTGGTAGTTGGAGTTGAGCTGTAAACTCAATGACTTAGGTCTTCATAGGTTCAA",
        "TTCCTATTCCCTTCACCA"
      ),
      from = 24,
      labels = as.character(21:25),
      why = paste(
        "TGGA pairs with TTCA at 10 to 13, so it is 22 to 25. The base before",
        "it is then 21"
      )
    )
  )
)

# Apply the corrections to a table with columns trna_id, seq_index,
# sprinzl_label, region and residue
correct_sprinzl <- function(coords, corrections) {
  for (id in names(corrections)) {
    fix <- corrections[[id]]
    rows <- which(coords$trna_id == id)
    rows <- rows[order(coords$seq_index[rows])]
    # A different sequence means the correction may no longer apply
    stopifnot(
      identical(paste(coords$residue[rows], collapse = ""), fix$sequence)
    )
    to <- rows[seq(fix$from, length.out = length(fix$labels))]
    coords$sprinzl_label[to] <- fix$labels
    labels <- coords$sprinzl_label[rows]
    stopifnot(!anyDuplicated(labels[!is.na(labels)]))

    # Take each region from the other tRNAs with that number
    others <- coords[coords$trna_id != id, ]
    coords$region[to] <- vapply(
      fix$labels,
      \(x) names(which.max(table(others$region[others$sprinzl_label %in% x]))),
      character(1)
    )
  }
  coords
}

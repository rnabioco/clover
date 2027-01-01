# what cannot be worked out is left blank and reported

    Code
      tbl <- create_reference_table(fasta, sequences = trna_a)
    Condition
      Warning:
      Some entries in the reference need checking.
      ! name not understood (1): "spike{1}"
      ! no organism (3): "tRNA-Ala-TGC-1-1", "tRNA-Phe-GAA-1-1", "spike{1}"
      ! no genome (3): "tRNA-Ala-TGC-1-1", "tRNA-Phe-GAA-1-1", "spike{1}"
      ! tRNA start and end not found (2): "tRNA-Phe-GAA-1-1", "spike{1}"
      i For entries whose name does not give the genome, use the `genome` argument, such as `genome = "nuclear"`.

# names that would mix up two tRNAs are reported

    Code
      tbl <- create_reference_table(fasta, sequences = c(trna_a, trna_b), organism = "Test")
    Condition
      Warning:
      Some entries in the reference need checking.
      ! name repeated in the FASTA (1): "phage-tRNA-Ala-TGC"
      ! two entries for the same name (1): "nuc-tRNA-Ala-TGC-1-1"
      ! one name for different sequences (2): "host-tRNA-Ala-TGC-1-1", "nuc-tRNA-Ala-TGC-1-1"

# supplied lengths win, and disagreement is reported

    Code
      tbl <- create_reference_table(fasta, sequences = trna_a, bases_before = 10,
        bases_after = 20, organism = "Test", genome = "nuclear")
    Condition
      Warning:
      Some entries in the reference need checking.
      ! supplied lengths disagree with the tRNA sequence (1): "tRNA-Ala-TGC-1-1"

# create_reference_table() checks its input

    Code
      create_reference_table(unname(fasta))
    Condition
      Error in `create_reference_table()`:
      ! `fasta` must have at least one entry, and all need names.
    Code
      create_reference_table("missing.fa")
    Condition
      Error in `reference_sequences()`:
      ! Sequences must be a path to an existing FASTA file, a DNAStringSet or a character vector of non-empty sequences.
    Code
      create_reference_table(fasta, bases_before = 24)
    Condition
      Error in `create_reference_table()`:
      ! Supply both `bases_before` and `bases_after`.
    Code
      create_reference_table(fasta, bases_before = 40, bases_after = 40)
    Condition
      Error in `find_trna_bounds()`:
      ! `bases_before` and `bases_after` must both be given and leave some tRNA in "tRNA-Ala-TGC-1-1".
    Code
      create_reference_table(fasta, genome = "plastid")
    Condition
      Error in `check_genomes()`:
      ! `genome` must be one of "nuclear", "mitochondrial", "chloroplast", "host", and "phage", not "plastid".
    Code
      create_reference_table(fasta, organism = c(other = "Test"))
    Condition
      Error in `fill_reference_values()`:
      ! `organism` has names not in the reference: "other".

# a saved table can be corrected and read again

    Code
      add_reference_info(data.frame(x = 1), tbl)
    Condition
      Error in `add_reference_info()`:
      ! `data` must have a ref column.
    Code
      add_reference_info(data.frame(ref = "a"), data.frame(x = 1))
    Condition
      Error:
      ! The reference table must be a data frame with a ref column, or a path to one.
    Code
      add_reference_info(data.frame(ref = "a"), rbind(tbl, tbl))
    Condition
      Error:
      ! Each ref in the reference table must be present and appear once.

# add_reference_info() keeps rows and can be repeated

    Code
      result <- add_reference_info(data, tbl)
    Condition
      Warning:
      1 name in the data is not in the reference table: "c".

# organism can be named by genome when names don't give the genome

    Code
      tbl <- create_reference_table(fasta, sequences = c(trna_a, trna_b), organism = organism)
    Condition
      Warning:
      Some entries in the reference need checking.
      ! no organism (1): "tRNA-Ala-TGC-1-1"
      ! no genome (1): "tRNA-Ala-TGC-1-1"
      i For entries whose name does not give the genome, use the `genome` argument, such as `genome = "nuclear"`.


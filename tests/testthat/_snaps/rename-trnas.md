# rename_trnas() stops or warns when names don't fit

    Code
      rename_trnas(data, c(`tRNA-Ala-TGC-1-1` = "A", `tRNA-Glu-TTC-1-1` = "A"))
    Condition
      Error in `rename_trnas()`:
      ! Different tRNAs must have different names.
      x 1 name is shared. "A" is the name of "tRNA-Ala-TGC-1-1" and "tRNA-Glu-TTC-1-1".
    Code
      rename_trnas(data, c(`tRNA-Ala-TGC-1-1` = "tRNA-Glu-TTC-1-1"))
    Condition
      Error in `rename_trnas()`:
      ! Different tRNAs must have different names.
      x 1 name is shared. "tRNA-Glu-TTC-1-1" is the name of "tRNA-Ala-TGC-1-1" and "tRNA-Glu-TTC-1-1".
    Code
      rename_trnas(data, c(x = "y"))
    Condition
      Error in `rename_trnas()`:
      ! No old name in `names` matches a tRNA.
      i `names` has names like "x".
      i The data has names like "tRNA-Ala-TGC-1-1".
    Code
      rename_trnas(data, pattern = "^mt-", replacement = "mito-")
    Condition
      Error in `rename_trnas()`:
      ! No tRNA name has the pattern "^mt-".
      i The data has names like "tRNA-Ala-TGC-1-1".
    Code
      rename_trnas(data, c("A", "B"))
    Condition
      Error in `rename_trnas()`:
      ! `names` must be a data frame with the columns old and new, or a character vector named by the old names.
    Code
      rename_trnas(data, data.frame(old = c("x", "x"), new = c("y", "z")))
    Condition
      Error in `rename_trnas()`:
      ! `names` must list each old name once. Repeated: "x".
    Code
      rename_trnas(data)
    Condition
      Error in `rename_trnas()`:
      ! Supply either `names` or `pattern`.
    Code
      rename_trnas(data, pattern = "^tRNA-")
    Condition
      Error in `rename_trnas()`:
      ! Supply `pattern` and `replacement` together.
    Code
      rename_trnas("tRNA-Ala-TGC-1-1", c(x = "y"))
    Condition
      Error in `rename_trnas()`:
      ! `x` must be a clover object or a data frame with a ref column.

---

    Code
      . <- rename_trnas(data, c(`tRNA-Ala-TGC-1-1` = "A", x = "y"))
    Condition
      Warning in `rename_trnas()`:
      1 old name in `names` matches no tRNA: "x".

# a reference table can't give different tRNAs one name

    Code
      ecoli(reference_table = table)
    Condition
      Error:
      ! Different tRNAs must have different names.
      x 1 name is shared. "tRNA-Gln-TTG-1-1" is the name of "host-tRNA-Gln-TTG-1-1", "phage-tRNA-Gln-TTG", "phage-tRNA-Leu-TAA", "phage-tRNA-Gly-TCC", "phage-tRNA-Pro-TGG", "phage-tRNA-Ser-TGA", "phage-tRNA-Thr-TGT", "phage-tRNA-Ile2-CAT", and "phage-tRNA-Arg-TCT".


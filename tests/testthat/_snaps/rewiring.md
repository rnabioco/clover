# prepare_rewiring_matrix says how many pairs have no p-value

    Code
      mat <- prepare_rewiring_matrix(df)
    Message
      ! Left out 1 of 2 pairs of positions with no p-value.

# perform_pcoa explains when there is too little to plot

    Code
      perform_pcoa(mat)
    Condition
      Error in `perform_pcoa()`:
      ! PCoA with 2 dimensions needs at least 3 tRNAs and 2 pairs of positions.
      x `mat` has 2 tRNAs and 2 pairs.
      i If few changes are significant, use `sig_only = FALSE` in `prepare_rewiring_matrix()` to keep every tested pair.


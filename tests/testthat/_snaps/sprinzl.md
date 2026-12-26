# diff_sprinzl errors for an unknown tRNA

    Code
      diff_sprinzl(coords, "nope", coords, "nope")
    Condition
      Error in `sprinzl_trna()`:
      ! tRNA "nope" not found in `reference_coords`.

# heatmaps say when a tRNA has no Sprinzl positions

    Code
      one <- prep_mod_heatmap(data, sprinzl_coords = coords)
    Condition
      Warning:
      ! Not shown: 1 tRNA, 2 bases in 1 tRNA
      * No Sprinzl numbers in the table: mito-tRNA-Ser-GCT
      * Base with no Sprinzl number: mito-tRNA-Lys-TTT C55, A56
    Code
      grouped <- prep_group_heatmap(data, coords)
    Condition
      Warning:
      ! Not shown: 1 tRNA, 2 bases in 1 tRNA
      * No Sprinzl numbers in the table: mito-tRNA-Ser-GCT
      * Base with no Sprinzl number: mito-tRNA-Lys-TTT C55, A56

# trna_regions is deprecated

    Code
      . <- trna_regions()
    Condition
      Warning:
      `trna_regions()` was deprecated in clover 0.2.0.
      i Use the `region` column of `read_sprinzl_coords()` instead.


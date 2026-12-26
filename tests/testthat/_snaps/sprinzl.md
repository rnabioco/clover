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
      1 tRNA left out because it has no Sprinzl positions: "mito-tRNA-Ser-GCT".
    Code
      grouped <- prep_group_heatmap(data, coords)
    Condition
      Warning:
      1 tRNA left out because it has no Sprinzl positions: "mito-tRNA-Ser-GCT".

# trna_regions is deprecated

    Code
      . <- trna_regions()
    Condition
      Warning:
      `trna_regions()` was deprecated in clover 0.2.0.
      i Use the `region` column of `read_sprinzl_coords()` instead.


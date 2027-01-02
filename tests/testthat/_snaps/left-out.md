# heatmaps say what they leave out

    Code
      result <- prep_mod_heatmap(data, sprinzl_coords = ecoli)
    Condition
      Warning:
      ! Not shown: 1 tRNA, 6 bases in 2 tRNAs
      * Name not in the Sprinzl table, which has names like tRNA-Ile-GAU-1-1: tRNA-New-AAA-1-1
      * Base with no Sprinzl number: tRNA-SeC-UCA-1-1 C8, G9, G57, C58, G84; tRNA-Ser-GCU-1-1 A57
    Message
      i Left out 1 row outside the tRNAs in the Sprinzl table, such as adapter bases.
    Code
      grouped <- prep_group_heatmap(data, ecoli)
    Condition
      Warning:
      ! Not shown: 1 tRNA, 6 bases in 2 tRNAs
      * Name not in the Sprinzl table, which has names like tRNA-Ile-GAT-1-1: tRNA-New-AAA-1-1
      * Base with no Sprinzl number: tRNA-SeC-TCA-1-1 C8, G9, G57, C58, G84; tRNA-Ser-GCT-1-1 A57
    Message
      i Left out 1 row outside the tRNAs in the Sprinzl table, such as adapter bases.

# heatmaps stop when no tRNA name matches

    Code
      prep_mod_heatmap(data, sprinzl_coords = ecoli)
    Condition
      Error in `prep_mod_heatmap()`:
      ! No tRNA name in `data` matches `sprinzl_coords`.
      i `data` has names like "Escherichia_coli_tRNA-Ile-GAU-1-1".
      i `sprinzl_coords` has names like "tRNA-Ile-GAU-1-1".
    Code
      prep_group_heatmap(data, ecoli)
    Condition
      Error in `prep_group_heatmap()`:
      ! No tRNA name in `data` matches `sprinzl_coords`.
      i `data` has names like "Escherichia_coli_tRNA-Ile-GAU-1-1".
      i `sprinzl_coords` has names like "tRNA-Ile-GAT-1-1".

# heatmaps stop when no tRNA has Sprinzl numbers

    Code
      prep_group_heatmap(data, coords)
    Condition
      Error in `prep_group_heatmap()`:
      ! No tRNA in `data` has Sprinzl numbers in `sprinzl_coords`.
      i `sprinzl_coords` lists "mito-tRNA-Ser-GCT" without numbers, so there are no positions to plot.
    Code
      prep_mod_heatmap(data, sprinzl_coords = coords)
    Condition
      Error in `prep_mod_heatmap()`:
      ! No tRNA in `data` has Sprinzl numbers in `sprinzl_coords`.
      i `sprinzl_coords` lists "mito-tRNA-Ser-GCT" without numbers, so there are no positions to plot.

# tRNAs that could be either of two copies are named

    Code
      result <- prep_mod_heatmap(data, sprinzl_coords = sprinzl)
    Condition
      Warning:
      ! Not shown: 2 tRNAs
      * More than one gene copy, and the Sprinzl table doesn't say which it has: mt-tRNA-Phe-GAA-1-1; mt-tRNA-Phe-GAA-2-1

---

    Code
      prep_mod_heatmap(data[1:2, ], sprinzl_coords = sprinzl)
    Condition
      Error in `prep_mod_heatmap()`:
      ! No tRNA name in `data` matches `sprinzl_coords`.
      i `data` has names like "mt-tRNA-Phe-GAA-1-1".
      i `sprinzl_coords` has names like "mito-tRNA-Phe-GAA".
      i More than one gene copy, and the Sprinzl table doesn't say which it has


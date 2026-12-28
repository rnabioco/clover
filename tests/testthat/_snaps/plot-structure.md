# structure_trnas errors for unknown organism

    Code
      structure_trnas("Nonexistent organism")
    Condition
      Error in `structure_org_dir()`:
      ! No structure data found for "Nonexistent organism".
      i Use `structure_organisms()` to list available organisms.

# plot_tRNA_structure errors for unknown organism

    Code
      plot_tRNA_structure("tRNA-Ala-GGC", "Nonexistent organism")
    Condition
      Error in `structure_org_dir()`:
      ! No structure data found for "Nonexistent organism".
      i Use `structure_organisms()` to list available organisms.

# plot_tRNA_structure errors for unknown tRNA

    Code
      plot_tRNA_structure("tRNA-Fake-XXX", org)
    Condition
      Error in `plot_tRNA_structure()`:
      ! No structure SVG found for "tRNA-Fake-XXX".
      i Use `structure_trnas()` to list available tRNAs.

# structure_to_png errors for missing file

    Code
      structure_to_png("nonexistent.svg")
    Condition
      Error in `structure_to_png()`:
      ! SVG file not found: 'nonexistent.svg'.

# structure_html errors on missing file

    Code
      structure_html("nonexistent.svg")
    Condition
      Error in `structure_html()`:
      ! SVG file not found: 'nonexistent.svg'.

# plot_tRNA_diff errors when the reference does not match

    Code
      plot_tRNA_diff("tRNA-Gly-TCC", "Escherichia coli", reference_coords = ecoli,
        reference_id = "tRNA-Gly-GCC-1-1", query_coords = ecoli, query_id = "tRNA-Gly-UCC-1-1")
    Condition
      Error in `check_diff_matches_structure()`:
      ! `reference_coords` does not match the "tRNA-Gly-TCC" structure.
      x 43 of 75 positions differ between "tRNA-Gly-GCC-1-1" and the bundled cloverleaf.
      i Check that `reference_id` is the same tRNA as `trna`.

# check_diff_matches_structure accepts a CCA tail missing from the reference

    Code
      check_diff_matches_structure(reference, nucs, "x", "y")
    Condition
      Error in `check_diff_matches_structure()`:
      ! `reference_coords` does not match the "x" structure.
      x 1 of 6 positions differ between "y" and the bundled cloverleaf.
      i Check that `reference_id` is the same tRNA as `trna`.

# modifications of another gene copy move by Sprinzl position

    Code
      svg <- plot_tRNA_structure("tRNA-Ala-AGC", "Homo sapiens", modifications = mods)
    Message
      i Moved 2 modifications of "tRNA-Ala-AGC-11-1" to the same Sprinzl position of "tRNA-Ala-AGC-1-1", the gene copy on the drawing.
      ! Not shown: 1 modification in 1 tRNA
      * Modification at a position that the drawn gene copy lacks: tRNA-Ala-AGC-11-1 D 17

# modifications that can't be placed on the drawn copy are named

    Code
      svg <- plot_tRNA_structure("tRNA-Ala-AGC", "Homo sapiens", modifications = mods)
    Message
      i Skipped 2 modifications of 2 other tRNAs: the drawing is "tRNA-Ala-AGC".
      ! Not shown: 1 modification in 1 tRNA
      * Modification of a gene copy that clover has no positions for: tRNA-Ala-AGC-99-1 m2G 10


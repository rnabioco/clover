# identity_elements says when nothing is published

    Code
      result <- identity_elements("Homo sapiens", c("Gln", "Ala"), "determinant")
    Message
      No published identity elements for "Gln" in Homo sapiens.

# identity_elements errors for unsupported organism

    Code
      identity_elements("Mus musculus")
    Condition
      Error in `identity_elements()`:
      ! Organism "Mus musculus" is not supported.
      i Supported organisms: 'Escherichia coli', 'Saccharomyces cerevisiae', 'Homo sapiens'.
      i Use `identity_organisms()` to list them.

# map_identity_to_trna keeps only elements the tRNA has

    Code
      result <- map_identity_to_trna(elements, mock_coords, "tRNA-Arg-TCG")
    Message
      ! Not shown: 3 identity elements in 1 tRNA
      * Identity element where this tRNA has another base or pair: tRNA-Arg-TCG C3, G70
      * Identity element without a position: tRNA-Arg-TCG long arm

# map_identity_to_trna errors for missing tRNA

    Code
      map_identity_to_trna(elements, mock_coords, "tRNA-Ala-GGC")
    Condition
      Error in `map_identity_to_trna()`:
      ! tRNA "tRNA-Ala-GGC" not found in `sprinzl_coords`.


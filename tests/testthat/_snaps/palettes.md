# aa_colors() lists the sets when given an unknown one

    Code
      aa_colors("jewel")
    Condition
      Error in `aa_colors()`:
      ! `set` must be one of "original", "sorbet", "candy", "lagoon", "okabe-orchard", or "stallion", not "jewel".

# scale_aa() names values that are not amino acids, once

    Code
      drawn <- ggplot2::layer_data(p)
    Message
      ! 2 values drawn in gray: "Sup" and "Und"
      i `aa_colors()` has no color for them.

# scale_aa() checks `shapes`

    Code
      scale_aa(shapes = "no")
    Condition
      Error in `scale_aa()`:
      ! `shapes` must be `TRUE` or `FALSE`.


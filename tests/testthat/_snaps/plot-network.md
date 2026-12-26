# build_or_network returns NULL when no edges

    Code
      graph <- build_or_network(df, min_weight = 5)
    Condition
      Warning:
      No edges remain after filtering.

# network functions are deprecated

    Code
      graph <- build_or_network(df)
    Condition
      Warning:
      `build_or_network()` was deprecated in clover 0.2.0.
      i Please use `plot_chord_ror()` instead.
    Code
      . <- plot_arc_diagram(graph)
    Condition
      Warning:
      `plot_arc_diagram()` was deprecated in clover 0.2.0.
      i Please use `plot_chord_ror()` instead.


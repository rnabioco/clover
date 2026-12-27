# match_modomics_to_refs warns when no alignment passes min_identity

    Code
      result <- match_modomics_to_refs(modomics_entries, ref_seq, min_identity = 1.01)
    Condition
      Warning:
      ! Left out 1 MODOMICS sequence with 1 modification: no tRNA in the FASTA matches.
      * Best match for each: Ala-AGC (8% aligned, 100% identical).
      i A match needs 80% of the sequence aligned and 101% of the aligned bases identical.
      i If these are mitochondrial tRNAs, or tRNAs of another strain, add them to the FASTA to get their modifications.

# match_modomics_to_refs rejects short local fragments

    Code
      result <- match_modomics_to_refs(list(entry), ref_seq, min_identity = 0.7)
    Condition
      Warning:
      ! Left out 1 MODOMICS sequence with 1 modification: no tRNA in the FASTA matches.
      * Best match for each: Ala-AGC (25% aligned, 100% identical).
      i A match needs 80% of the sequence aligned and 70% of the aligned bases identical.
      i If these are mitochondrial tRNAs, or tRNAs of another strain, add them to the FASTA to get their modifications.

# one warning names every MODOMICS sequence left out

    Code
      result <- match_modomics_to_refs(list(entry("AGC"), entry("UGC")), ref_seq,
      min_identity = 0.7)
    Condition
      Warning:
      ! Left out 2 MODOMICS sequences with 2 modifications: no tRNA in the FASTA matches.
      * Best match for each: Ala-AGC (25% aligned, 100% identical), Ala-UGC (25% aligned, 100% identical).
      i A match needs 80% of the sequence aligned and 70% of the aligned bases identical.
      i If these are mitochondrial tRNAs, or tRNAs of another strain, add them to the FASTA to get their modifications.


# read_charging explains a file it can't use

    Code
      read_charging("names.tsv")
    Condition
      Error in `read_charging()`:
      ! 'names.tsv' doesn't have the columns of a charging file from aa-tRNA-seq-pipeline.
      x Missing columns: counts_charged and counts_uncharged.
      i Columns clover needs: tRNA, counts_charged, and counts_uncharged.
      i Columns in the file: tRNA, charged, and uncharged.
    Code
      read_charging("text.tsv")
    Condition
      Error in `read_charging()`:
      ! 'text.tsv' has values that clover can't read.
      x Column with the wrong kind of value: counts_charged.
      i The first is "many" in counts_charged, where clover expects a number.
    Code
      read_charging("empty.tsv")
    Condition
      Error in `read_charging()`:
      ! 'empty.tsv' doesn't have the columns of a charging file from aa-tRNA-seq-pipeline.
      x Missing columns: tRNA, counts_charged, and counts_uncharged.
      i Columns clover needs: tRNA, counts_charged, and counts_uncharged.
      i The file is empty.

# read_charging_multi names the file with the wrong columns

    Code
      read_charging_multi(c(s1 = "good.tsv", s2 = "bad.tsv"))
    Condition
      Error in `purrr::map()`:
      i In index: 2.
      i With name: s2.
      Caused by error in `.f()`:
      ! 'bad.tsv' doesn't have the columns of a charging file from aa-tRNA-seq-pipeline.
      x Missing columns: counts_charged and counts_uncharged.
      i Columns clover needs: tRNA, counts_charged, and counts_uncharged.
      i Columns in the file: tRNA and charged.

# read_odds_ratios explains a file it can't use

    Code
      read_odds_ratios("combined_sig_ors_mapped.tsv")
    Condition
      Error in `read_odds_ratios()`:
      ! 'combined_sig_ors_mapped.tsv' doesn't have the columns of an odds ratios file from aa-tRNA-seq-pipeline.
      x Missing columns: tRNA, pos1, pos2, odds_ratio, log_odds_ratio, p_value, and total_obs.
      i Columns clover needs: tRNA, pos1, pos2, odds_ratio, log_odds_ratio, p_value, and total_obs.
      i Columns in the file: trna_id, comparison, OR, fisher_or, corrected_p_value, both_modified, and total_reads.

# read_bcerror explains a file it can't use

    Code
      read_bcerror("full_ivt_residuals.tsv")
    Condition
      Error in `read_bcerror()`:
      ! 'full_ivt_residuals.tsv' has error rates from another pipeline, with background subtracted.
      x clover would drop BCErrorFreq_resid and return the rates before subtraction as error_rate.
      i Use the '.bcerror.tsv.gz' file from aa-tRNA-seq-pipeline.
    Code
      read_bcerror("incomplete.tsv")
    Condition
      Error in `read_bcerror()`:
      ! 'incomplete.tsv' doesn't have the columns of a bcerror file from aa-tRNA-seq-pipeline.
      x Missing columns: BCErrorFreq and MeanQual.
      i Columns clover needs: Reference, Position, Spanning_Reads, A_Freq, T_Freq, G_Freq, C_Freq, MismatchFreq, InsertionFreq, DeletionFreq, BCErrorFreq, and MeanQual.
      i Columns in the file: Reference, Position, Spanning_Reads, Bases_Mapped, A_Freq, T_Freq, G_Freq, C_Freq, N_freq, MismatchFreq, InsertionFreq, and DeletionFreq.

# read_bedmethyl and summarize_mod_calls explain files they can't use

    Code
      read_bedmethyl("mixed.bed")
    Condition
      Error in `read_bedmethyl()`:
      ! 'mixed.bed' isn't a bedMethyl file that clover can read.
      x It has 10 columns separated by tabs, and clover needs 18.
      i Use the output of `modkit pileup`. Some versions of modkit separate the last columns with spaces; replace those with tabs.
    Code
      summarize_mod_calls("calls.tsv")
    Condition
      Error in `summarize_mod_calls()`:
      ! 'calls.tsv' doesn't have the columns of a mod_calls file from modkit extract calls.
      x Missing columns: chrom, within_alignment, and call_code.
      i Columns clover needs: read_id, chrom, ref_position, within_alignment, and call_code.
      i Columns in the file: read_id and ref_position.
    Code
      compute_odds_ratios("calls.tsv")
    Condition
      Error in `compute_odds_ratios()`:
      ! 'calls.tsv' doesn't have the columns of a mod_calls file from modkit extract calls.
      x Missing columns: chrom, within_alignment, and call_code.
      i Columns clover needs: read_id, chrom, ref_position, within_alignment, and call_code.
      i Columns in the file: read_id and ref_position.

# read_sprinzl_coords names the missing columns

    Code
      read_sprinzl_coords("coords.tsv")
    Condition
      Error in `read_sprinzl_coords()`:
      ! 'coords.tsv' doesn't have the columns of a Sprinzl coordinates file.
      x Missing columns: seq_index, sprinzl_label, global_index, and region.
      i Columns clover needs: trna_id, seq_index, sprinzl_label, global_index, region, and residue.
      i Columns in the file: trna_id, pos, and residue.


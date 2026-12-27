# build_coldata errors when sample info is missing samples

    Code
      build_coldata(mat, sample_info)
    Condition
      Error in `build_coldata()`:
      ! `sample_info` must have a row for every sample in the counts.
      x Missing from the sample_id column: "s1" and "s3".

---

    Code
      build_coldata(mat, sample_info)
    Condition
      Error in `build_coldata()`:
      ! `sample_info` must have a row for every sample in the counts.
      x Missing from the sample_id column: "s1".


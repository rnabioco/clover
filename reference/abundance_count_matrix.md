# Build a tRNA abundance count matrix from charging data.

Pivot charging data into an integer matrix suitable for DESeq2, where
each row is a tRNA and each column is a sample. Values are total
abundance (charged + uncharged counts).

## Usage

``` r
abundance_count_matrix(charging_data, min_count = 10)
```

## Arguments

- charging_data:

  A tibble of combined charging data with columns `ref`,
  `counts_charged`, `counts_uncharged`, and `sample_id` (as returned by
  [`read_charging_multi()`](https://rnabioco.github.io/clover/reference/read_charging_multi.md)).

- min_count:

  Minimum total count across all samples for a tRNA to be retained.
  Default `10`.

## Value

An integer matrix with tRNA names as row names and sample IDs as column
names.

## Examples

``` r
results <- read_pipeline_results(
  clover_example("ecoli/config.yaml"),
  types = "charging"
)
abundance_count_matrix(results$charging)
#>                        wt-15-ctl-01 wt-15-ctl-02 wt-15-ctl-03 wt-15-inf-01
#> host-tRNA-Ala-GGC-1-1          4691         5411          996         3829
#> host-tRNA-Ala-GGC-1-2          6016         6636         1127         4936
#> host-tRNA-Ala-TGC-1-1          4303         5689         1211         3234
#> host-tRNA-Ala-TGC-1-2         18771        18074         2371        15073
#> host-tRNA-Ala-TGC-1-3          5980         7302         1292         4483
#> host-tRNA-Arg-ACG-1-1         11812        11875         2521         8585
#> host-tRNA-Arg-ACG-1-2         12650        12236         2696         8976
#> host-tRNA-Arg-ACG-1-3         14254        14999         2950        11488
#> host-tRNA-Arg-ACG-1-4         11826        11860         2567         8821
#> host-tRNA-Arg-CCG-1-1          1748         2193          424         1361
#> host-tRNA-Arg-CCT-1-1           784         1722          273          635
#> host-tRNA-Arg-TCT-1-1          2752         2279          588         1954
#> host-tRNA-Asn-GTT-1-1          2352         3069          935         2118
#> host-tRNA-Asn-GTT-1-2          2419         3002          897         2067
#> host-tRNA-Asn-GTT-1-3          2455         3122          960         2214
#> host-tRNA-Asn-GTT-1-4         17877        20046         3313        13811
#> host-tRNA-Asp-GTC-1-1          7599         9311         4080         5833
#> host-tRNA-Asp-GTC-1-2          9314        11496         4552         7082
#> host-tRNA-Asp-GTC-1-3          9507        11687         4550         7323
#> host-tRNA-Cys-GCA-1-1         10796        23630         4359         8591
#> host-tRNA-Gln-CTG-1-1          6102         6560         1780         4244
#> host-tRNA-Gln-CTG-1-2          7760         8346         1915         5732
#> host-tRNA-Gln-TTG-1-1          9860        10670         2720         7466
#> host-tRNA-Gln-TTG-1-2          4569         4525         1751         2982
#> host-tRNA-Glu-TTC-1-1          6608         7961         2242         4759
#> host-tRNA-Glu-TTC-1-2          6750         7816         2282         4808
#> host-tRNA-Glu-TTC-1-3          7787         8487         2314         5279
#> host-tRNA-Glu-TTC-1-4         13433        15711         2921         9752
#> host-tRNA-Gly-CCC-1-1          3271         5316         1152         2640
#> host-tRNA-Gly-GCC-1-1         11546        16836         3813         9268
#> host-tRNA-Gly-GCC-1-2         11644        16391         3684         9307
#> host-tRNA-Gly-GCC-1-3         11556        16905         3808         9323
#> host-tRNA-Gly-GCC-1-4          6499         9960         3213         4938
#> host-tRNA-Gly-TCC-1-1          7235        10335         2185         5257
#> host-tRNA-His-GTG-1-1         10775        12739         2910         8463
#> host-tRNA-Ile-GAT-1-1         13989        18699        30682        11298
#> host-tRNA-Ile-GAT-1-2         13219        17724        28948        11201
#> host-tRNA-Ile-GAT-1-3         13955        18484        30720        11283
#> host-tRNA-Ile2-CAT-1-1         1738         2213         2894         1314
#> host-tRNA-Ile2-CAT-1-2          228          414          388          345
#> host-tRNA-Leu-CAA-1-1          4791         7175         1198         3402
#> host-tRNA-Leu-CAG-1-1          7508         9482         2103         1807
#> host-tRNA-Leu-CAG-1-2         15566        15607         2422         4468
#> host-tRNA-Leu-CAG-1-3          5717         7219         1952         2239
#> host-tRNA-Leu-CAG-1-4         18435        18358         2584         5428
#> host-tRNA-Leu-GAG-1-1          9060        11827         1997         6394
#> host-tRNA-Leu-TAA-1-1          9544        12945         2831         6818
#> host-tRNA-Leu-TAG-1-1          7028         7163         1696         5014
#> host-tRNA-Lys-TTT-1-1          7002         6311         2324         6384
#> host-tRNA-Lys-TTT-1-2          4073         3591         1745         2897
#> host-tRNA-Lys-TTT-1-3          6935         6262         2413         6113
#> host-tRNA-Lys-TTT-1-4          6796         6174         2140         6240
#> host-tRNA-Lys-TTT-1-5          2826         2940         1285         2359
#> host-tRNA-Lys-TTT-1-6          4245         4135         1923         3006
#> host-tRNA-Met-CAT-1-1          9029        10127         2757         7699
#> host-tRNA-Met-CAT-1-2          4538         5152         2051         3615
#> host-tRNA-Phe-GAA-1-1          4352         5861         1709         3492
#> host-tRNA-Phe-GAA-1-2          2571         3756         1473         1962
#> host-tRNA-Pro-CGG-1-1         12317        16998         3233        10500
#> host-tRNA-Pro-GGG-1-1          2169         2901          454         1780
#> host-tRNA-Pro-TGG-1-1         13399        14903         2328        11531
#> host-tRNA-SeC-TCA-1-1          1247         5707          852          964
#> host-tRNA-Ser-CGA-1-1          1604         4243         2218         1260
#> host-tRNA-Ser-GCT-1-1         11207        14016         5013         8154
#> host-tRNA-Ser-GGA-1-1          6974         6824         2258         4132
#> host-tRNA-Ser-GGA-1-2          3365         5271         2029         2595
#> host-tRNA-Ser-TGA-1-1          7928         9779         3729         5324
#> host-tRNA-Thr-CGT-1-1          2722         5294         2159         2172
#> host-tRNA-Thr-CGT-1-2           346         1942          983          313
#> host-tRNA-Thr-GGT-1-1          6693         9965         6792         6213
#> host-tRNA-Thr-GGT-1-2          9945        12201         8244         8108
#> host-tRNA-Thr-TGT-1-1          8722        11367         8044         7047
#> host-tRNA-Trp-CCA-1-1         11042        32279         8581         9063
#> host-tRNA-Tyr-GTA-1-1         10755        12777         2905         7261
#> host-tRNA-Tyr-GTA-1-2          3825         5072         2299         2675
#> host-tRNA-Tyr-GTA-1-3          4011         5122         2467         2760
#> host-tRNA-Val-GAC-1-1          3616         5283         4675         3054
#> host-tRNA-Val-GAC-1-2          4738         5734         7744         3982
#> host-tRNA-Val-TAC-1-1          3083         4219         3327         3002
#> host-tRNA-Val-TAC-1-2          3848         4817         3395         3624
#> host-tRNA-Val-TAC-1-3          3788         4844         3435         3589
#> host-tRNA-Val-TAC-1-4          1901         3031         2975         1932
#> host-tRNA-Val-TAC-1-5          2030         2986         3150         2084
#> host-tRNA-fMet-CAT-1-1         9795        10199         1996         7392
#> host-tRNA-fMet-CAT-1-2         7158         7694         1608         5503
#> host-tRNA-fMet-CAT-1-3        13871        14214         2561         9980
#> host-tRNA-fMet-CAT-1-4         7549         9193         2086         5787
#> phage-tRNA-Arg-TCT              480         1649          232         3178
#> phage-tRNA-Gln-TTG             2348        15288         2070         5796
#> phage-tRNA-Gly-TCC             1993        12270         1811         5905
#> phage-tRNA-Ile2-CAT             511         1997          327         3100
#> phage-tRNA-Leu-TAA              317         1438          416         3165
#> phage-tRNA-Pro-TGG              668         1424          342         2972
#> phage-tRNA-Ser-TGA              463         2117          370         1827
#> phage-tRNA-Thr-TGT              382         1646          382         3286
#>                        wt-15-inf-02 wt-15-inf-03
#> host-tRNA-Ala-GGC-1-1          7480        14090
#> host-tRNA-Ala-GGC-1-2          9268        17001
#> host-tRNA-Ala-TGC-1-1          7857        14661
#> host-tRNA-Ala-TGC-1-2         26784        46130
#> host-tRNA-Ala-TGC-1-3         10075        19134
#> host-tRNA-Arg-ACG-1-1         19912        36126
#> host-tRNA-Arg-ACG-1-2         20573        38441
#> host-tRNA-Arg-ACG-1-3         29125        48699
#> host-tRNA-Arg-ACG-1-4         20271        37059
#> host-tRNA-Arg-CCG-1-1          3357         6289
#> host-tRNA-Arg-CCT-1-1          2805         3544
#> host-tRNA-Arg-TCT-1-1          3772         6574
#> host-tRNA-Asn-GTT-1-1          5281         9353
#> host-tRNA-Asn-GTT-1-2          5306         9248
#> host-tRNA-Asn-GTT-1-3          5406         9533
#> host-tRNA-Asn-GTT-1-4         37567        53783
#> host-tRNA-Asp-GTC-1-1         16142        28547
#> host-tRNA-Asp-GTC-1-2         20188        34928
#> host-tRNA-Asp-GTC-1-3         20451        35019
#> host-tRNA-Cys-GCA-1-1         37286        41214
#> host-tRNA-Gln-CTG-1-1         10760        18920
#> host-tRNA-Gln-CTG-1-2         14643        24384
#> host-tRNA-Gln-TTG-1-1         19500        31058
#> host-tRNA-Gln-TTG-1-2          6718        14890
#> host-tRNA-Glu-TTC-1-1          7301        23420
#> host-tRNA-Glu-TTC-1-2          7237        23369
#> host-tRNA-Glu-TTC-1-3          8397        27241
#> host-tRNA-Glu-TTC-1-4         13723        38439
#> host-tRNA-Gly-CCC-1-1          8804        12354
#> host-tRNA-Gly-GCC-1-1         31051        40400
#> host-tRNA-Gly-GCC-1-2         30513        39886
#> host-tRNA-Gly-GCC-1-3         30447        40141
#> host-tRNA-Gly-GCC-1-4         14957        23036
#> host-tRNA-Gly-TCC-1-1         13094        26334
#> host-tRNA-His-GTG-1-1         25642        36750
#> host-tRNA-Ile-GAT-1-1         35114        63744
#> host-tRNA-Ile-GAT-1-2         33448        60503
#> host-tRNA-Ile-GAT-1-3         34926        63833
#> host-tRNA-Ile2-CAT-1-1         4578         7657
#> host-tRNA-Ile2-CAT-1-2          879         1707
#> host-tRNA-Leu-CAA-1-1         18065        17430
#> host-tRNA-Leu-CAG-1-1         13248        23158
#> host-tRNA-Leu-CAG-1-2         24298        32019
#> host-tRNA-Leu-CAG-1-3         12374        17557
#> host-tRNA-Leu-CAG-1-4         27832        36944
#> host-tRNA-Leu-GAG-1-1         20790        33161
#> host-tRNA-Leu-TAA-1-1         27400        36540
#> host-tRNA-Leu-TAG-1-1         13308        23285
#> host-tRNA-Lys-TTT-1-1         14062        22249
#> host-tRNA-Lys-TTT-1-2          8082        15262
#> host-tRNA-Lys-TTT-1-3         13773        21695
#> host-tRNA-Lys-TTT-1-4         13993        21194
#> host-tRNA-Lys-TTT-1-5          6798        11744
#> host-tRNA-Lys-TTT-1-6          8161        15845
#> host-tRNA-Met-CAT-1-1         20874        29166
#> host-tRNA-Met-CAT-1-2         10220        16953
#> host-tRNA-Phe-GAA-1-1          9575        16458
#> host-tRNA-Phe-GAA-1-2          5830        10846
#> host-tRNA-Pro-CGG-1-1         26647        36610
#> host-tRNA-Pro-GGG-1-1          1735         6176
#> host-tRNA-Pro-TGG-1-1         23203        41175
#> host-tRNA-SeC-TCA-1-1          8489         7641
#> host-tRNA-Ser-CGA-1-1          6594         7436
#> host-tRNA-Ser-GCT-1-1         24362        31660
#> host-tRNA-Ser-GGA-1-1         13462        19199
#> host-tRNA-Ser-GGA-1-2          9112        13709
#> host-tRNA-Ser-TGA-1-1         17618        24694
#> host-tRNA-Thr-CGT-1-1          9012        12532
#> host-tRNA-Thr-CGT-1-2          2765         2799
#> host-tRNA-Thr-GGT-1-1         17862        27610
#> host-tRNA-Thr-GGT-1-2         22006        34796
#> host-tRNA-Thr-TGT-1-1         20060        33568
#> host-tRNA-Trp-CCA-1-1         51521        57818
#> host-tRNA-Tyr-GTA-1-1         22271        34953
#> host-tRNA-Tyr-GTA-1-2          8934        13309
#> host-tRNA-Tyr-GTA-1-3          8995        13686
#> host-tRNA-Val-GAC-1-1          9301        16003
#> host-tRNA-Val-GAC-1-2          8343        21119
#> host-tRNA-Val-TAC-1-1          7347        12448
#> host-tRNA-Val-TAC-1-2          7987        13233
#> host-tRNA-Val-TAC-1-3          7968        13596
#> host-tRNA-Val-TAC-1-4          5219         8761
#> host-tRNA-Val-TAC-1-5          5446         8573
#> host-tRNA-fMet-CAT-1-1        22236        29361
#> host-tRNA-fMet-CAT-1-2        17950        24014
#> host-tRNA-fMet-CAT-1-3        28808        39015
#> host-tRNA-fMet-CAT-1-4        18948        23249
#> phage-tRNA-Arg-TCT             4499         9689
#> phage-tRNA-Gln-TTG            28556        27472
#> phage-tRNA-Gly-TCC            26761        24963
#> phage-tRNA-Ile2-CAT            6962        11144
#> phage-tRNA-Leu-TAA             7940        11889
#> phage-tRNA-Pro-TGG             5983         9746
#> phage-tRNA-Ser-TGA             6224         8195
#> phage-tRNA-Thr-TGT             6919         9722
#> attr(,"clover_source")
#> attr(,"clover_source")$columns
#> attr(,"clover_source")$columns$.
#> attr(,"clover_source")$columns$.$type
#> [1] "read counts"
#> 
#> attr(,"clover_source")$columns$.$quantity
#> [1] "read counts"
#> 
#> attr(,"clover_source")$columns$.$compared
#> NULL
#> 
#> 
#> 
#> attr(,"clover_source")$filters
#> [1] "Kept: tRNAs with at least 10 reads in all"
#> 
#> attr(,"clover_source")$pipeline
#> NULL
#> 
#> attr(,"clover_source")$rows
#> [1] 95
#> 
```

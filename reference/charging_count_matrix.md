# Build a charging count matrix for differential charging analysis.

Create a count matrix with two columns per sample (charged and
uncharged), suitable for a DESeq2 interaction design that tests for
differences in charging ratios between conditions.

## Usage

``` r
charging_count_matrix(charging_data, min_count = 10)
```

## Arguments

- charging_data:

  A tibble of combined charging data with columns `ref`,
  `counts_charged`, `counts_uncharged`, and `sample_id` (as returned by
  [`read_charging_multi()`](https://rnabioco.github.io/clover/reference/read_charging_multi.md)).

- min_count:

  Minimum total count across all columns for a tRNA to be retained.
  Default `10`.

## Value

An integer matrix with tRNA names as row names. Column names are
`{sample_id}_charged` and `{sample_id}_uncharged`.

## Details

With DESeq2's default scaling, that design reports how each tRNA's
charging changed compared with the other tRNAs. A change that all tRNAs
share is scaled away. Use
[`test_charging_diffs()`](https://rnabioco.github.io/clover/reference/test_charging_diffs.md)
to test charging changes that include it.

## Examples

``` r
results <- read_pipeline_results(
  clover_example("ecoli/config.yaml"),
  types = "charging"
)
charging_count_matrix(results$charging)
#>                        wt-15-ctl-01_charged wt-15-ctl-01_uncharged
#> host-tRNA-Ala-GGC-1-1                  1347                   3344
#> host-tRNA-Ala-GGC-1-2                  2023                   3993
#> host-tRNA-Ala-TGC-1-1                  1741                   2562
#> host-tRNA-Ala-TGC-1-2                  5354                  13417
#> host-tRNA-Ala-TGC-1-3                  2488                   3492
#> host-tRNA-Arg-ACG-1-1                  4899                   6913
#> host-tRNA-Arg-ACG-1-2                  5724                   6926
#> host-tRNA-Arg-ACG-1-3                  5145                   9109
#> host-tRNA-Arg-ACG-1-4                  5048                   6778
#> host-tRNA-Arg-CCG-1-1                   635                   1113
#> host-tRNA-Arg-CCT-1-1                   417                    367
#> host-tRNA-Arg-TCT-1-1                  1006                   1746
#> host-tRNA-Asn-GTT-1-1                   289                   2063
#> host-tRNA-Asn-GTT-1-2                   293                   2126
#> host-tRNA-Asn-GTT-1-3                   286                   2169
#> host-tRNA-Asn-GTT-1-4                  1772                  16105
#> host-tRNA-Asp-GTC-1-1                  3373                   4226
#> host-tRNA-Asp-GTC-1-2                  3924                   5390
#> host-tRNA-Asp-GTC-1-3                  3879                   5628
#> host-tRNA-Cys-GCA-1-1                  3019                   7777
#> host-tRNA-Gln-CTG-1-1                  2573                   3529
#> host-tRNA-Gln-CTG-1-2                  2791                   4969
#> host-tRNA-Gln-TTG-1-1                  2787                   7073
#> host-tRNA-Gln-TTG-1-2                  2586                   1983
#> host-tRNA-Glu-TTC-1-1                  3552                   3056
#> host-tRNA-Glu-TTC-1-2                  3585                   3165
#> host-tRNA-Glu-TTC-1-3                  4284                   3503
#> host-tRNA-Glu-TTC-1-4                  4453                   8980
#> host-tRNA-Gly-CCC-1-1                  1159                   2112
#> host-tRNA-Gly-GCC-1-1                  2453                   9093
#> host-tRNA-Gly-GCC-1-2                  2557                   9087
#> host-tRNA-Gly-GCC-1-3                  2408                   9148
#> host-tRNA-Gly-GCC-1-4                  2359                   4140
#> host-tRNA-Gly-TCC-1-1                  2384                   4851
#> host-tRNA-His-GTG-1-1                  1566                   9209
#> host-tRNA-Ile-GAT-1-1                  9006                   4983
#> host-tRNA-Ile-GAT-1-2                  8601                   4618
#> host-tRNA-Ile-GAT-1-3                  9099                   4856
#> host-tRNA-Ile2-CAT-1-1                 1139                    599
#> host-tRNA-Ile2-CAT-1-2                  148                     80
#> host-tRNA-Leu-CAA-1-1                  2209                   2582
#> host-tRNA-Leu-CAG-1-1                  4362                   3146
#> host-tRNA-Leu-CAG-1-2                  5772                   9794
#> host-tRNA-Leu-CAG-1-3                  2655                   3062
#> host-tRNA-Leu-CAG-1-4                  7477                  10958
#> host-tRNA-Leu-GAG-1-1                  3511                   5549
#> host-tRNA-Leu-TAA-1-1                  4104                   5440
#> host-tRNA-Leu-TAG-1-1                  3266                   3762
#> host-tRNA-Lys-TTT-1-1                  2476                   4526
#> host-tRNA-Lys-TTT-1-2                  2481                   1592
#> host-tRNA-Lys-TTT-1-3                  2515                   4420
#> host-tRNA-Lys-TTT-1-4                  2233                   4563
#> host-tRNA-Lys-TTT-1-5                  1334                   1492
#> host-tRNA-Lys-TTT-1-6                  2704                   1541
#> host-tRNA-Met-CAT-1-1                  3282                   5747
#> host-tRNA-Met-CAT-1-2                  2620                   1918
#> host-tRNA-Phe-GAA-1-1                  1677                   2675
#> host-tRNA-Phe-GAA-1-2                  1327                   1244
#> host-tRNA-Pro-CGG-1-1                  3100                   9217
#> host-tRNA-Pro-GGG-1-1                   554                   1615
#> host-tRNA-Pro-TGG-1-1                  3137                  10262
#> host-tRNA-SeC-TCA-1-1                   427                    820
#> host-tRNA-Ser-CGA-1-1                   710                    894
#> host-tRNA-Ser-GCT-1-1                  2944                   8263
#> host-tRNA-Ser-GGA-1-1                  1616                   5358
#> host-tRNA-Ser-GGA-1-2                  1054                   2311
#> host-tRNA-Ser-TGA-1-1                  1453                   6475
#> host-tRNA-Thr-CGT-1-1                  1471                   1251
#> host-tRNA-Thr-CGT-1-2                   253                     93
#> host-tRNA-Thr-GGT-1-1                  3570                   3123
#> host-tRNA-Thr-GGT-1-2                  5643                   4302
#> host-tRNA-Thr-TGT-1-1                  4795                   3927
#> host-tRNA-Trp-CCA-1-1                  5289                   5753
#> host-tRNA-Tyr-GTA-1-1                  4917                   5838
#> host-tRNA-Tyr-GTA-1-2                  1678                   2147
#> host-tRNA-Tyr-GTA-1-3                  1850                   2161
#> host-tRNA-Val-GAC-1-1                  2299                   1317
#> host-tRNA-Val-GAC-1-2                  3067                   1671
#> host-tRNA-Val-TAC-1-1                  1838                   1245
#> host-tRNA-Val-TAC-1-2                  2134                   1714
#> host-tRNA-Val-TAC-1-3                  2013                   1775
#> host-tRNA-Val-TAC-1-4                  1442                    459
#> host-tRNA-Val-TAC-1-5                  1611                    419
#> host-tRNA-fMet-CAT-1-1                 1416                   8379
#> host-tRNA-fMet-CAT-1-2                 1227                   5931
#> host-tRNA-fMet-CAT-1-3                 3049                  10822
#> host-tRNA-fMet-CAT-1-4                 1680                   5869
#> phage-tRNA-Arg-TCT                      308                    172
#> phage-tRNA-Gln-TTG                      638                   1710
#> phage-tRNA-Gly-TCC                     1334                    659
#> phage-tRNA-Ile2-CAT                     353                    158
#> phage-tRNA-Leu-TAA                      194                    123
#> phage-tRNA-Pro-TGG                      165                    503
#> phage-tRNA-Ser-TGA                      273                    190
#> phage-tRNA-Thr-TGT                      235                    147
#>                        wt-15-ctl-02_charged wt-15-ctl-02_uncharged
#> host-tRNA-Ala-GGC-1-1                  1656                   3755
#> host-tRNA-Ala-GGC-1-2                  2372                   4264
#> host-tRNA-Ala-TGC-1-1                  2119                   3570
#> host-tRNA-Ala-TGC-1-2                  5131                  12943
#> host-tRNA-Ala-TGC-1-3                  2947                   4355
#> host-tRNA-Arg-ACG-1-1                  3860                   8015
#> host-tRNA-Arg-ACG-1-2                  4194                   8042
#> host-tRNA-Arg-ACG-1-3                  4049                  10950
#> host-tRNA-Arg-ACG-1-4                  3943                   7917
#> host-tRNA-Arg-CCG-1-1                   652                   1541
#> host-tRNA-Arg-CCT-1-1                  1041                    681
#> host-tRNA-Arg-TCT-1-1                   603                   1676
#> host-tRNA-Asn-GTT-1-1                   363                   2706
#> host-tRNA-Asn-GTT-1-2                   338                   2664
#> host-tRNA-Asn-GTT-1-3                   341                   2781
#> host-tRNA-Asn-GTT-1-4                  1799                  18247
#> host-tRNA-Asp-GTC-1-1                  4037                   5274
#> host-tRNA-Asp-GTC-1-2                  4886                   6610
#> host-tRNA-Asp-GTC-1-3                  5017                   6670
#> host-tRNA-Cys-GCA-1-1                  9413                  14217
#> host-tRNA-Gln-CTG-1-1                  2040                   4520
#> host-tRNA-Gln-CTG-1-2                  2490                   5856
#> host-tRNA-Gln-TTG-1-1                  2587                   8083
#> host-tRNA-Gln-TTG-1-2                  1926                   2599
#> host-tRNA-Glu-TTC-1-1                  4198                   3763
#> host-tRNA-Glu-TTC-1-2                  4170                   3646
#> host-tRNA-Glu-TTC-1-3                  4303                   4184
#> host-tRNA-Glu-TTC-1-4                  5283                  10428
#> host-tRNA-Gly-CCC-1-1                  1838                   3478
#> host-tRNA-Gly-GCC-1-1                  3325                  13511
#> host-tRNA-Gly-GCC-1-2                  3276                  13115
#> host-tRNA-Gly-GCC-1-3                  3241                  13664
#> host-tRNA-Gly-GCC-1-4                  3337                   6623
#> host-tRNA-Gly-TCC-1-1                  3083                   7252
#> host-tRNA-His-GTG-1-1                  2119                  10620
#> host-tRNA-Ile-GAT-1-1                 12263                   6436
#> host-tRNA-Ile-GAT-1-2                 11470                   6254
#> host-tRNA-Ile-GAT-1-3                 12052                   6432
#> host-tRNA-Ile2-CAT-1-1                 1500                    713
#> host-tRNA-Ile2-CAT-1-2                  307                    107
#> host-tRNA-Leu-CAA-1-1                  3289                   3886
#> host-tRNA-Leu-CAG-1-1                  4984                   4498
#> host-tRNA-Leu-CAG-1-2                  5883                   9724
#> host-tRNA-Leu-CAG-1-3                  3293                   3926
#> host-tRNA-Leu-CAG-1-4                  7773                  10585
#> host-tRNA-Leu-GAG-1-1                  4697                   7130
#> host-tRNA-Leu-TAA-1-1                  5397                   7548
#> host-tRNA-Leu-TAG-1-1                  3266                   3897
#> host-tRNA-Lys-TTT-1-1                  2040                   4271
#> host-tRNA-Lys-TTT-1-2                  1828                   1763
#> host-tRNA-Lys-TTT-1-3                  2091                   4171
#> host-tRNA-Lys-TTT-1-4                  1923                   4251
#> host-tRNA-Lys-TTT-1-5                  1178                   1762
#> host-tRNA-Lys-TTT-1-6                  2227                   1908
#> host-tRNA-Met-CAT-1-1                  3140                   6987
#> host-tRNA-Met-CAT-1-2                  2400                   2752
#> host-tRNA-Phe-GAA-1-1                  2029                   3832
#> host-tRNA-Phe-GAA-1-2                  1562                   2194
#> host-tRNA-Pro-CGG-1-1                  4212                  12786
#> host-tRNA-Pro-GGG-1-1                   604                   2297
#> host-tRNA-Pro-TGG-1-1                  2444                  12459
#> host-tRNA-SeC-TCA-1-1                  2163                   3544
#> host-tRNA-Ser-CGA-1-1                  1929                   2314
#> host-tRNA-Ser-GCT-1-1                  5984                   8032
#> host-tRNA-Ser-GGA-1-1                  2521                   4303
#> host-tRNA-Ser-GGA-1-2                  2382                   2889
#> host-tRNA-Ser-TGA-1-1                  4032                   5747
#> host-tRNA-Thr-CGT-1-1                  2573                   2721
#> host-tRNA-Thr-CGT-1-2                  1493                    449
#> host-tRNA-Thr-GGT-1-1                  4163                   5802
#> host-tRNA-Thr-GGT-1-2                  5087                   7114
#> host-tRNA-Thr-TGT-1-1                  3483                   7884
#> host-tRNA-Trp-CCA-1-1                 17126                  15153
#> host-tRNA-Tyr-GTA-1-1                  5471                   7306
#> host-tRNA-Tyr-GTA-1-2                  2309                   2763
#> host-tRNA-Tyr-GTA-1-3                  2285                   2837
#> host-tRNA-Val-GAC-1-1                  3360                   1923
#> host-tRNA-Val-GAC-1-2                  3773                   1961
#> host-tRNA-Val-TAC-1-1                  2635                   1584
#> host-tRNA-Val-TAC-1-2                  2803                   2014
#> host-tRNA-Val-TAC-1-3                  2808                   2036
#> host-tRNA-Val-TAC-1-4                  2198                    833
#> host-tRNA-Val-TAC-1-5                  2165                    821
#> host-tRNA-fMet-CAT-1-1                 1846                   8353
#> host-tRNA-fMet-CAT-1-2                 1699                   5995
#> host-tRNA-fMet-CAT-1-3                 2783                  11431
#> host-tRNA-fMet-CAT-1-4                 2103                   7090
#> phage-tRNA-Arg-TCT                     1247                    402
#> phage-tRNA-Gln-TTG                     3646                  11642
#> phage-tRNA-Gly-TCC                     8063                   4207
#> phage-tRNA-Ile2-CAT                    1578                    419
#> phage-tRNA-Leu-TAA                     1024                    414
#> phage-tRNA-Pro-TGG                      597                    827
#> phage-tRNA-Ser-TGA                     1282                    835
#> phage-tRNA-Thr-TGT                     1027                    619
#>                        wt-15-ctl-03_charged wt-15-ctl-03_uncharged
#> host-tRNA-Ala-GGC-1-1                   405                    591
#> host-tRNA-Ala-GGC-1-2                   434                    693
#> host-tRNA-Ala-TGC-1-1                   501                    710
#> host-tRNA-Ala-TGC-1-2                   754                   1617
#> host-tRNA-Ala-TGC-1-3                   533                    759
#> host-tRNA-Arg-ACG-1-1                   979                   1542
#> host-tRNA-Arg-ACG-1-2                  1056                   1640
#> host-tRNA-Arg-ACG-1-3                  1061                   1889
#> host-tRNA-Arg-ACG-1-4                  1018                   1549
#> host-tRNA-Arg-CCG-1-1                   127                    297
#> host-tRNA-Arg-CCT-1-1                   166                    107
#> host-tRNA-Arg-TCT-1-1                   192                    396
#> host-tRNA-Asn-GTT-1-1                   104                    831
#> host-tRNA-Asn-GTT-1-2                   113                    784
#> host-tRNA-Asn-GTT-1-3                   104                    856
#> host-tRNA-Asn-GTT-1-4                   335                   2978
#> host-tRNA-Asp-GTC-1-1                  2559                   1521
#> host-tRNA-Asp-GTC-1-2                  2786                   1766
#> host-tRNA-Asp-GTC-1-3                  2821                   1729
#> host-tRNA-Cys-GCA-1-1                  1853                   2506
#> host-tRNA-Gln-CTG-1-1                   769                   1011
#> host-tRNA-Gln-CTG-1-2                   791                   1124
#> host-tRNA-Gln-TTG-1-1                  1056                   1664
#> host-tRNA-Gln-TTG-1-2                   874                    877
#> host-tRNA-Glu-TTC-1-1                  1312                    930
#> host-tRNA-Glu-TTC-1-2                  1275                   1007
#> host-tRNA-Glu-TTC-1-3                  1235                   1079
#> host-tRNA-Glu-TTC-1-4                  1422                   1499
#> host-tRNA-Gly-CCC-1-1                   543                    609
#> host-tRNA-Gly-GCC-1-1                  1062                   2751
#> host-tRNA-Gly-GCC-1-2                  1070                   2614
#> host-tRNA-Gly-GCC-1-3                  1012                   2796
#> host-tRNA-Gly-GCC-1-4                  1120                   2093
#> host-tRNA-Gly-TCC-1-1                   826                   1359
#> host-tRNA-His-GTG-1-1                   885                   2025
#> host-tRNA-Ile-GAT-1-1                 25038                   5644
#> host-tRNA-Ile-GAT-1-2                 23399                   5549
#> host-tRNA-Ile-GAT-1-3                 24881                   5839
#> host-tRNA-Ile2-CAT-1-1                 2602                    292
#> host-tRNA-Ile2-CAT-1-2                  331                     57
#> host-tRNA-Leu-CAA-1-1                   661                    537
#> host-tRNA-Leu-CAG-1-1                  1289                    814
#> host-tRNA-Leu-CAG-1-2                  1398                   1024
#> host-tRNA-Leu-CAG-1-3                  1212                    740
#> host-tRNA-Leu-CAG-1-4                  1530                   1054
#> host-tRNA-Leu-GAG-1-1                  1067                    930
#> host-tRNA-Leu-TAA-1-1                  1441                   1390
#> host-tRNA-Leu-TAG-1-1                  1046                    650
#> host-tRNA-Lys-TTT-1-1                  1230                   1094
#> host-tRNA-Lys-TTT-1-2                  1137                    608
#> host-tRNA-Lys-TTT-1-3                  1235                   1178
#> host-tRNA-Lys-TTT-1-4                  1029                   1111
#> host-tRNA-Lys-TTT-1-5                   759                    526
#> host-tRNA-Lys-TTT-1-6                  1271                    652
#> host-tRNA-Met-CAT-1-1                  1501                   1256
#> host-tRNA-Met-CAT-1-2                  1378                    673
#> host-tRNA-Phe-GAA-1-1                  1126                    583
#> host-tRNA-Phe-GAA-1-2                  1026                    447
#> host-tRNA-Pro-CGG-1-1                   670                   2563
#> host-tRNA-Pro-GGG-1-1                    86                    368
#> host-tRNA-Pro-TGG-1-1                   376                   1952
#> host-tRNA-SeC-TCA-1-1                   367                    485
#> host-tRNA-Ser-CGA-1-1                  1288                    930
#> host-tRNA-Ser-GCT-1-1                  3057                   1956
#> host-tRNA-Ser-GGA-1-1                  1151                   1107
#> host-tRNA-Ser-GGA-1-2                  1103                    926
#> host-tRNA-Ser-TGA-1-1                  2439                   1290
#> host-tRNA-Thr-CGT-1-1                  1825                    334
#> host-tRNA-Thr-CGT-1-2                   845                    138
#> host-tRNA-Thr-GGT-1-1                  5271                   1521
#> host-tRNA-Thr-GGT-1-2                  6895                   1349
#> host-tRNA-Thr-TGT-1-1                  6880                   1164
#> host-tRNA-Trp-CCA-1-1                  5226                   3355
#> host-tRNA-Tyr-GTA-1-1                  2023                    882
#> host-tRNA-Tyr-GTA-1-2                  1708                    591
#> host-tRNA-Tyr-GTA-1-3                  1816                    651
#> host-tRNA-Val-GAC-1-1                  4087                    588
#> host-tRNA-Val-GAC-1-2                  6870                    874
#> host-tRNA-Val-TAC-1-1                  2881                    446
#> host-tRNA-Val-TAC-1-2                  2951                    444
#> host-tRNA-Val-TAC-1-3                  2958                    477
#> host-tRNA-Val-TAC-1-4                  2595                    380
#> host-tRNA-Val-TAC-1-5                  2776                    374
#> host-tRNA-fMet-CAT-1-1                  328                   1668
#> host-tRNA-fMet-CAT-1-2                  279                   1329
#> host-tRNA-fMet-CAT-1-3                  415                   2146
#> host-tRNA-fMet-CAT-1-4                  367                   1719
#> phage-tRNA-Arg-TCT                      164                     68
#> phage-tRNA-Gln-TTG                      516                   1554
#> phage-tRNA-Gly-TCC                     1198                    613
#> phage-tRNA-Ile2-CAT                     252                     75
#> phage-tRNA-Leu-TAA                      304                    112
#> phage-tRNA-Pro-TGG                      149                    193
#> phage-tRNA-Ser-TGA                      218                    152
#> phage-tRNA-Thr-TGT                      283                     99
#>                        wt-15-inf-01_charged wt-15-inf-01_uncharged
#> host-tRNA-Ala-GGC-1-1                   829                   3000
#> host-tRNA-Ala-GGC-1-2                  1202                   3734
#> host-tRNA-Ala-TGC-1-1                   780                   2454
#> host-tRNA-Ala-TGC-1-2                  3257                  11816
#> host-tRNA-Ala-TGC-1-3                  1330                   3153
#> host-tRNA-Arg-ACG-1-1                  2062                   6523
#> host-tRNA-Arg-ACG-1-2                  2285                   6691
#> host-tRNA-Arg-ACG-1-3                  2243                   9245
#> host-tRNA-Arg-ACG-1-4                  2203                   6618
#> host-tRNA-Arg-CCG-1-1                   319                   1042
#> host-tRNA-Arg-CCT-1-1                   331                    304
#> host-tRNA-Arg-TCT-1-1                   480                   1474
#> host-tRNA-Asn-GTT-1-1                   237                   1881
#> host-tRNA-Asn-GTT-1-2                   202                   1865
#> host-tRNA-Asn-GTT-1-3                   225                   1989
#> host-tRNA-Asn-GTT-1-4                  1387                  12424
#> host-tRNA-Asp-GTC-1-1                  2197                   3636
#> host-tRNA-Asp-GTC-1-2                  2359                   4723
#> host-tRNA-Asp-GTC-1-3                  2411                   4912
#> host-tRNA-Cys-GCA-1-1                  2045                   6546
#> host-tRNA-Gln-CTG-1-1                  1089                   3155
#> host-tRNA-Gln-CTG-1-2                  1217                   4515
#> host-tRNA-Gln-TTG-1-1                  1291                   6175
#> host-tRNA-Gln-TTG-1-2                  1090                   1892
#> host-tRNA-Glu-TTC-1-1                  2248                   2511
#> host-tRNA-Glu-TTC-1-2                  2263                   2545
#> host-tRNA-Glu-TTC-1-3                  2364                   2915
#> host-tRNA-Glu-TTC-1-4                  2873                   6879
#> host-tRNA-Gly-CCC-1-1                   614                   2026
#> host-tRNA-Gly-GCC-1-1                  1239                   8029
#> host-tRNA-Gly-GCC-1-2                  1259                   8048
#> host-tRNA-Gly-GCC-1-3                  1298                   8025
#> host-tRNA-Gly-GCC-1-4                  1068                   3870
#> host-tRNA-Gly-TCC-1-1                  1088                   4169
#> host-tRNA-His-GTG-1-1                  1071                   7392
#> host-tRNA-Ile-GAT-1-1                  7017                   4281
#> host-tRNA-Ile-GAT-1-2                  6940                   4261
#> host-tRNA-Ile-GAT-1-3                  7082                   4201
#> host-tRNA-Ile2-CAT-1-1                  837                    477
#> host-tRNA-Ile2-CAT-1-2                  204                    141
#> host-tRNA-Leu-CAA-1-1                  1255                   2147
#> host-tRNA-Leu-CAG-1-1                   754                   1053
#> host-tRNA-Leu-CAG-1-2                  1325                   3143
#> host-tRNA-Leu-CAG-1-3                   753                   1486
#> host-tRNA-Leu-CAG-1-4                  1877                   3551
#> host-tRNA-Leu-GAG-1-1                  1493                   4901
#> host-tRNA-Leu-TAA-1-1                  1560                   5258
#> host-tRNA-Leu-TAG-1-1                  1563                   3451
#> host-tRNA-Lys-TTT-1-1                  1603                   4781
#> host-tRNA-Lys-TTT-1-2                  1240                   1657
#> host-tRNA-Lys-TTT-1-3                  1500                   4613
#> host-tRNA-Lys-TTT-1-4                  1443                   4797
#> host-tRNA-Lys-TTT-1-5                   746                   1613
#> host-tRNA-Lys-TTT-1-6                  1274                   1732
#> host-tRNA-Met-CAT-1-1                  2201                   5498
#> host-tRNA-Met-CAT-1-2                  1598                   2017
#> host-tRNA-Phe-GAA-1-1                  1003                   2489
#> host-tRNA-Phe-GAA-1-2                   771                   1191
#> host-tRNA-Pro-CGG-1-1                  1129                   9371
#> host-tRNA-Pro-GGG-1-1                   159                   1621
#> host-tRNA-Pro-TGG-1-1                   757                  10774
#> host-tRNA-SeC-TCA-1-1                   346                    618
#> host-tRNA-Ser-CGA-1-1                   624                    636
#> host-tRNA-Ser-GCT-1-1                  2991                   5163
#> host-tRNA-Ser-GGA-1-1                  1234                   2898
#> host-tRNA-Ser-GGA-1-2                  1148                   1447
#> host-tRNA-Ser-TGA-1-1                  1508                   3816
#> host-tRNA-Thr-CGT-1-1                  1298                    874
#> host-tRNA-Thr-CGT-1-2                   233                     80
#> host-tRNA-Thr-GGT-1-1                  3355                   2858
#> host-tRNA-Thr-GGT-1-2                  4604                   3504
#> host-tRNA-Thr-TGT-1-1                  3865                   3182
#> host-tRNA-Trp-CCA-1-1                  3562                   5501
#> host-tRNA-Tyr-GTA-1-1                  2734                   4527
#> host-tRNA-Tyr-GTA-1-2                  1051                   1624
#> host-tRNA-Tyr-GTA-1-3                  1075                   1685
#> host-tRNA-Val-GAC-1-1                  1938                   1116
#> host-tRNA-Val-GAC-1-2                  2536                   1446
#> host-tRNA-Val-TAC-1-1                  1767                   1235
#> host-tRNA-Val-TAC-1-2                  1984                   1640
#> host-tRNA-Val-TAC-1-3                  1930                   1659
#> host-tRNA-Val-TAC-1-4                  1472                    460
#> host-tRNA-Val-TAC-1-5                  1617                    467
#> host-tRNA-fMet-CAT-1-1                  936                   6456
#> host-tRNA-fMet-CAT-1-2                  870                   4633
#> host-tRNA-fMet-CAT-1-3                 1872                   8108
#> host-tRNA-fMet-CAT-1-4                 1115                   4672
#> phage-tRNA-Arg-TCT                      726                   2452
#> phage-tRNA-Gln-TTG                     1464                   4332
#> phage-tRNA-Gly-TCC                     1997                   3908
#> phage-tRNA-Ile2-CAT                    2166                    934
#> phage-tRNA-Leu-TAA                      993                   2172
#> phage-tRNA-Pro-TGG                      231                   2741
#> phage-tRNA-Ser-TGA                      703                   1124
#> phage-tRNA-Thr-TGT                     1896                   1390
#>                        wt-15-inf-02_charged wt-15-inf-02_uncharged
#> host-tRNA-Ala-GGC-1-1                  2032                   5448
#> host-tRNA-Ala-GGC-1-2                  2664                   6604
#> host-tRNA-Ala-TGC-1-1                  2411                   5446
#> host-tRNA-Ala-TGC-1-2                  6772                  20012
#> host-tRNA-Ala-TGC-1-3                  3233                   6842
#> host-tRNA-Arg-ACG-1-1                  3900                  16012
#> host-tRNA-Arg-ACG-1-2                  4455                  16118
#> host-tRNA-Arg-ACG-1-3                  4738                  24387
#> host-tRNA-Arg-ACG-1-4                  4211                  16060
#> host-tRNA-Arg-CCG-1-1                   660                   2697
#> host-tRNA-Arg-CCT-1-1                  1557                   1248
#> host-tRNA-Arg-TCT-1-1                   653                   3119
#> host-tRNA-Asn-GTT-1-1                   536                   4745
#> host-tRNA-Asn-GTT-1-2                   531                   4775
#> host-tRNA-Asn-GTT-1-3                   567                   4839
#> host-tRNA-Asn-GTT-1-4                  3304                  34263
#> host-tRNA-Asp-GTC-1-1                  4759                  11383
#> host-tRNA-Asp-GTC-1-2                  5934                  14254
#> host-tRNA-Asp-GTC-1-3                  5949                  14502
#> host-tRNA-Cys-GCA-1-1                 14434                  22852
#> host-tRNA-Gln-CTG-1-1                  1691                   9069
#> host-tRNA-Gln-CTG-1-2                  2359                  12284
#> host-tRNA-Gln-TTG-1-1                  2387                  17113
#> host-tRNA-Gln-TTG-1-2                  1556                   5162
#> host-tRNA-Glu-TTC-1-1                  3763                   3538
#> host-tRNA-Glu-TTC-1-2                  3674                   3563
#> host-tRNA-Glu-TTC-1-3                  4147                   4250
#> host-tRNA-Glu-TTC-1-4                  4618                   9105
#> host-tRNA-Gly-CCC-1-1                  2288                   6516
#> host-tRNA-Gly-GCC-1-1                  3821                  27230
#> host-tRNA-Gly-GCC-1-2                  3845                  26668
#> host-tRNA-Gly-GCC-1-3                  3722                  26725
#> host-tRNA-Gly-GCC-1-4                  3094                  11863
#> host-tRNA-Gly-TCC-1-1                  3032                  10062
#> host-tRNA-His-GTG-1-1                  3417                  22225
#> host-tRNA-Ile-GAT-1-1                 21174                  13940
#> host-tRNA-Ile-GAT-1-2                 19989                  13459
#> host-tRNA-Ile-GAT-1-3                 21131                  13795
#> host-tRNA-Ile2-CAT-1-1                 2942                   1636
#> host-tRNA-Ile2-CAT-1-2                  585                    294
#> host-tRNA-Leu-CAA-1-1                  5966                  12099
#> host-tRNA-Leu-CAG-1-1                  4884                   8364
#> host-tRNA-Leu-CAG-1-2                  6693                  17605
#> host-tRNA-Leu-CAG-1-3                  3650                   8724
#> host-tRNA-Leu-CAG-1-4                  9319                  18513
#> host-tRNA-Leu-GAG-1-1                  4720                  16070
#> host-tRNA-Leu-TAA-1-1                  6558                  20842
#> host-tRNA-Leu-TAG-1-1                  3863                   9445
#> host-tRNA-Lys-TTT-1-1                  3155                  10907
#> host-tRNA-Lys-TTT-1-2                  2487                   5595
#> host-tRNA-Lys-TTT-1-3                  3211                  10562
#> host-tRNA-Lys-TTT-1-4                  3069                  10924
#> host-tRNA-Lys-TTT-1-5                  1699                   5099
#> host-tRNA-Lys-TTT-1-6                  2669                   5492
#> host-tRNA-Met-CAT-1-1                  4721                  16153
#> host-tRNA-Met-CAT-1-2                  3352                   6868
#> host-tRNA-Phe-GAA-1-1                  2528                   7047
#> host-tRNA-Phe-GAA-1-2                  1957                   3873
#> host-tRNA-Pro-CGG-1-1                  4579                  22068
#> host-tRNA-Pro-GGG-1-1                   372                   1363
#> host-tRNA-Pro-TGG-1-1                  1694                  21509
#> host-tRNA-SeC-TCA-1-1                  3286                   5203
#> host-tRNA-Ser-CGA-1-1                  2999                   3595
#> host-tRNA-Ser-GCT-1-1                  7787                  16575
#> host-tRNA-Ser-GGA-1-1                  3951                   9511
#> host-tRNA-Ser-GGA-1-2                  3498                   5614
#> host-tRNA-Ser-TGA-1-1                  4901                  12717
#> host-tRNA-Thr-CGT-1-1                  4924                   4088
#> host-tRNA-Thr-CGT-1-2                  2133                    632
#> host-tRNA-Thr-GGT-1-1                  8827                   9035
#> host-tRNA-Thr-GGT-1-2                 11373                  10633
#> host-tRNA-Thr-TGT-1-1                  8683                  11377
#> host-tRNA-Trp-CCA-1-1                 24022                  27499
#> host-tRNA-Tyr-GTA-1-1                  7400                  14871
#> host-tRNA-Tyr-GTA-1-2                  3236                   5698
#> host-tRNA-Tyr-GTA-1-3                  3365                   5630
#> host-tRNA-Val-GAC-1-1                  5575                   3726
#> host-tRNA-Val-GAC-1-2                  6314                   2029
#> host-tRNA-Val-TAC-1-1                  4381                   2966
#> host-tRNA-Val-TAC-1-2                  4620                   3367
#> host-tRNA-Val-TAC-1-3                  4605                   3363
#> host-tRNA-Val-TAC-1-4                  3696                   1523
#> host-tRNA-Val-TAC-1-5                  3884                   1562
#> host-tRNA-fMet-CAT-1-1                 3460                  18776
#> host-tRNA-fMet-CAT-1-2                 3184                  14766
#> host-tRNA-fMet-CAT-1-3                 5063                  23745
#> host-tRNA-fMet-CAT-1-4                 3812                  15136
#> phage-tRNA-Arg-TCT                     1971                   2528
#> phage-tRNA-Gln-TTG                     6230                  22326
#> phage-tRNA-Gly-TCC                    13459                  13302
#> phage-tRNA-Ile2-CAT                    4932                   2030
#> phage-tRNA-Leu-TAA                     3059                   4881
#> phage-tRNA-Pro-TGG                     1064                   4919
#> phage-tRNA-Ser-TGA                     2862                   3362
#> phage-tRNA-Thr-TGT                     3759                   3160
#>                        wt-15-inf-03_charged wt-15-inf-03_uncharged
#> host-tRNA-Ala-GGC-1-1                  4687                   9403
#> host-tRNA-Ala-GGC-1-2                  6290                  10711
#> host-tRNA-Ala-TGC-1-1                  5556                   9105
#> host-tRNA-Ala-TGC-1-2                 14404                  31726
#> host-tRNA-Ala-TGC-1-3                  7959                  11175
#> host-tRNA-Arg-ACG-1-1                 13345                  22781
#> host-tRNA-Arg-ACG-1-2                 14910                  23531
#> host-tRNA-Arg-ACG-1-3                 14806                  33893
#> host-tRNA-Arg-ACG-1-4                 13843                  23216
#> host-tRNA-Arg-CCG-1-1                  1896                   4393
#> host-tRNA-Arg-CCT-1-1                  2162                   1382
#> host-tRNA-Arg-TCT-1-1                  1895                   4679
#> host-tRNA-Asn-GTT-1-1                  1036                   8317
#> host-tRNA-Asn-GTT-1-2                   929                   8319
#> host-tRNA-Asn-GTT-1-3                  1089                   8444
#> host-tRNA-Asn-GTT-1-4                  5430                  48353
#> host-tRNA-Asp-GTC-1-1                 13801                  14746
#> host-tRNA-Asp-GTC-1-2                 16492                  18436
#> host-tRNA-Asp-GTC-1-3                 16260                  18759
#> host-tRNA-Cys-GCA-1-1                 12458                  28756
#> host-tRNA-Gln-CTG-1-1                  6665                  12255
#> host-tRNA-Gln-CTG-1-2                  8133                  16251
#> host-tRNA-Gln-TTG-1-1                  8349                  22709
#> host-tRNA-Gln-TTG-1-2                  6406                   8484
#> host-tRNA-Glu-TTC-1-1                 13326                  10094
#> host-tRNA-Glu-TTC-1-2                 13367                  10002
#> host-tRNA-Glu-TTC-1-3                 14665                  12576
#> host-tRNA-Glu-TTC-1-4                 16054                  22385
#> host-tRNA-Gly-CCC-1-1                  4359                   7995
#> host-tRNA-Gly-GCC-1-1                  7302                  33098
#> host-tRNA-Gly-GCC-1-2                  7409                  32477
#> host-tRNA-Gly-GCC-1-3                  7371                  32770
#> host-tRNA-Gly-GCC-1-4                  7251                  15785
#> host-tRNA-Gly-TCC-1-1                  7927                  18407
#> host-tRNA-His-GTG-1-1                  6008                  30742
#> host-tRNA-Ile-GAT-1-1                 45792                  17952
#> host-tRNA-Ile-GAT-1-2                 43197                  17306
#> host-tRNA-Ile-GAT-1-3                 45819                  18014
#> host-tRNA-Ile2-CAT-1-1                 5999                   1658
#> host-tRNA-Ile2-CAT-1-2                 1164                    543
#> host-tRNA-Leu-CAA-1-1                  8618                   8812
#> host-tRNA-Leu-CAG-1-1                 13124                  10034
#> host-tRNA-Leu-CAG-1-2                 14082                  17937
#> host-tRNA-Leu-CAG-1-3                  8311                   9246
#> host-tRNA-Leu-CAG-1-4                 17569                  19375
#> host-tRNA-Leu-GAG-1-1                 14916                  18245
#> host-tRNA-Leu-TAA-1-1                 17406                  19134
#> host-tRNA-Leu-TAG-1-1                 12151                  11134
#> host-tRNA-Lys-TTT-1-1                  8652                  13597
#> host-tRNA-Lys-TTT-1-2                  7960                   7302
#> host-tRNA-Lys-TTT-1-3                  8379                  13316
#> host-tRNA-Lys-TTT-1-4                  7938                  13256
#> host-tRNA-Lys-TTT-1-5                  5128                   6616
#> host-tRNA-Lys-TTT-1-6                  8811                   7034
#> host-tRNA-Met-CAT-1-1                 11232                  17934
#> host-tRNA-Met-CAT-1-2                  9259                   7694
#> host-tRNA-Phe-GAA-1-1                  6930                   9528
#> host-tRNA-Phe-GAA-1-2                  5439                   5407
#> host-tRNA-Pro-CGG-1-1                  7094                  29516
#> host-tRNA-Pro-GGG-1-1                  1146                   5030
#> host-tRNA-Pro-TGG-1-1                  5899                  35276
#> host-tRNA-SeC-TCA-1-1                  3018                   4623
#> host-tRNA-Ser-CGA-1-1                  3506                   3930
#> host-tRNA-Ser-GCT-1-1                 12066                  19594
#> host-tRNA-Ser-GGA-1-1                  6707                  12492
#> host-tRNA-Ser-GGA-1-2                  5865                   7844
#> host-tRNA-Ser-TGA-1-1                  8749                  15945
#> host-tRNA-Thr-CGT-1-1                  8570                   3962
#> host-tRNA-Thr-CGT-1-2                  2177                    622
#> host-tRNA-Thr-GGT-1-1                 17213                  10397
#> host-tRNA-Thr-GGT-1-2                 22882                  11914
#> host-tRNA-Thr-TGT-1-1                 21788                  11780
#> host-tRNA-Trp-CCA-1-1                 31021                  26797
#> host-tRNA-Tyr-GTA-1-1                 17868                  17085
#> host-tRNA-Tyr-GTA-1-2                  6759                   6550
#> host-tRNA-Tyr-GTA-1-3                  7102                   6584
#> host-tRNA-Val-GAC-1-1                 11951                   4052
#> host-tRNA-Val-GAC-1-2                 15939                   5180
#> host-tRNA-Val-TAC-1-1                  8812                   3636
#> host-tRNA-Val-TAC-1-2                  8863                   4370
#> host-tRNA-Val-TAC-1-3                  9089                   4507
#> host-tRNA-Val-TAC-1-4                  6870                   1891
#> host-tRNA-Val-TAC-1-5                  6813                   1760
#> host-tRNA-fMet-CAT-1-1                 4274                  25087
#> host-tRNA-fMet-CAT-1-2                 3910                  20104
#> host-tRNA-fMet-CAT-1-3                 6750                  32265
#> host-tRNA-fMet-CAT-1-4                 4490                  18759
#> phage-tRNA-Arg-TCT                     3828                   5861
#> phage-tRNA-Gln-TTG                     7503                  19969
#> phage-tRNA-Gly-TCC                    11573                  13390
#> phage-tRNA-Ile2-CAT                    8991                   2153
#> phage-tRNA-Leu-TAA                     6475                   5414
#> phage-tRNA-Pro-TGG                     1516                   8230
#> phage-tRNA-Ser-TGA                     3141                   5054
#> phage-tRNA-Thr-TGT                     6534                   3188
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

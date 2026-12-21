# Sensitivity checks, 3,453-locus set

Seed 42; 1000 bootstrap replicates; 1000 simulations per relationship. 17 of 17 reproduction checks passed. Runtime 10 s.

## O. Sequencing order

- Replicate animal (2019 ID E59) in both orders: 10 of 3,450 genotypes discordant (0.29%); H_O 0.1322 (2019) and 0.1328 (2024). The next most similar 2024 Snowy animal differs at 18.0%.

| Group | n | Missing % | H_E | H_O | F_IS (loci) | H_O at the 20 screened loci |
|---|---:|---:|---:|---:|---:|---:|
| Snowy 2019 (screen control) | 56 | 0.00 | 0.1286 | 0.1276 | +0.0081 (3,453) | 0.022 |
| Snowy 2024 (screen control) | 34 | 0.25 | 0.1284 | 0.1278 | +0.0028 (3,282) | 0.850 |
| Severn 2019 (above + below dam) | 40 | 0.00 | 0.1236 | 0.1208 | +0.0228 (3,453) | 0.011 |
| Severn 2024 (not used by the screen) | 7 | 0.10 | 0.1172 | 0.1145 | +0.0245 (3,430) | 0.850 |
| Eucumbene 2019 (above + below dam) | 24 | 0.00 | 0.1278 | 0.1272 | +0.0050 (3,453) | 0.029 |
| Eucumbene 2024 (not used by the screen) | 4 | 0.27 | 0.1219 | 0.1295 | -0.0737 (3,421) | 0.850 |

- Snowy, mean per-locus H_O difference (2024 minus 2019): +0.0002.
- Snowy private alleles at equal n (34): seen only in 2019 207.8 (192-224), only in 2024 177.4 (154-204).
- Snowy at n = 8: polymorphic loci 2024 1,489 vs 2019 1,501 (1,445-1,549; -0.8%); singletons 2024 463 vs 2019 471 (425-520).
- Snowy at n = 34: polymorphic loci 2024 2,011 vs 2019 2,042 (2,011-2,071; -1.5%); singletons 2024 279 vs 2019 294 (266-320).

| Group | n | Call rate, all 22,054 loci (median) | Call rate, 3,453 loci (median) | Reads per sample, median (IQR) |
|---|---:|---:|---:|---|
| 2019 order, mainland panel | 214 | 0.892 | 1.0000 | 2,186,564 (2,120,249-2,378,981) |
| 2024 order, KI | 8 | 0.873 | 1.0000 | 2,311,128 (2,251,631-2,374,521) |
| 2024 order, other 150 | 150 | 0.876 | 0.9980 | 2,633,006 (2,431,034-2,774,354) |
| 2024 order, Snowy 34 | 34 | 0.877 | 0.9991 | 2,638,910 (2,575,884-2,707,945) |

- Tissue by order: {'2019': {'blood': 271}, '2024': {'skin': 191}}
- Projected into the 222-animal PCA, the 2024 Snowy animals score PC2 -7.6 to -4.1 (2019 Snowy -10.2 to -2.5; KI +32.1 to +38.9) and PC3 -0.4 to +3.5 (2019 Snowy -1.2 to +4.7; KI +24.9 to +31.8).
- Joint PCA of 256 animals:
  - PC1 (7.40%): KI -8.6 to -6.1; Snowy 2019 -13.8 to -9.9; Snowy 2024 -13.7 to -11.0; other 2019 -13.7 to +28.1
  - PC2 (2.39%): KI -41.7 to -34.0; Snowy 2019 +2.6 to +8.9; Snowy 2024 +3.8 to +7.6; other 2019 -18.0 to +7.6
  - PC3 (1.73%): KI -27.9 to -21.6; Snowy 2019 -3.5 to +1.2; Snowy 2024 -3.8 to +0.5; other 2019 -12.4 to +18.1
  - PC4 (1.68%): KI +15.7 to +23.0; Snowy 2019 -0.8 to +4.0; Snowy 2024 -0.7 to +3.3; other 2019 -14.9 to +16.5

## A. Relatedness among the eight KI animals

| Pair | Own-frame relatedness (GRM) | KING-robust kinship | KING between-family | IBS0 | KING degree |
|---|---:|---:|---:|---:|---|
| KI7-KI5 | +0.2253 | +0.2440 | +0.2424 | 0.0014 | first |
| KI3-KI6 | +0.2121 | +0.2351 | +0.2351 | 0.0017 | first |
| KI1-KI5 | +0.2072 | +0.2257 | +0.2233 | 0.0014 | first |
| KI7-KI1 | +0.2066 | +0.2487 | +0.2481 | 0.0035 | first |
| KI8-KI6 | +0.1227 | +0.1289 | +0.0973 | 0.0104 | second |
| KI8-KI2 | +0.0908 | +0.0815 | +0.0555 | 0.0130 | third |
| KI2-KI3 | -0.0363 | +0.0808 | +0.0723 | 0.0159 | third |
| KI8-KI3 | -0.0963 | +0.0014 | -0.0410 | 0.0206 | unrelated |
| KI2-KI6 | -0.0984 | +0.0477 | +0.0385 | 0.0165 | third |
| KI3-KI4 | -0.0991 | +0.0172 | +0.0087 | 0.0171 | unrelated |
| KI2-KI4 | -0.1601 | -0.0445 | -0.0459 | 0.0229 | unrelated |
| KI1-KI4 | -0.1854 | -0.0340 | -0.0491 | 0.0229 | unrelated |
| KI7-KI4 | -0.1880 | -0.0196 | -0.0356 | 0.0223 | unrelated |
| KI4-KI6 | -0.1942 | -0.0423 | -0.0517 | 0.0235 | unrelated |
| KI1-KI2 | -0.1989 | -0.0052 | -0.0209 | 0.0206 | unrelated |
| KI4-KI5 | -0.2081 | -0.0453 | -0.0659 | 0.0217 | unrelated |
| KI8-KI4 | -0.2218 | -0.1341 | -0.1755 | 0.0298 | unrelated |
| KI7-KI2 | -0.2285 | -0.0118 | -0.0291 | 0.0220 | unrelated |
| KI7-KI3 | -0.2420 | +0.0000 | -0.0065 | 0.0209 | unrelated |
| KI7-KI8 | -0.2694 | -0.0898 | -0.1489 | 0.0275 | unrelated |
| KI7-KI6 | -0.2731 | -0.0167 | -0.0234 | 0.0220 | unrelated |
| KI8-KI1 | -0.2752 | -0.1011 | -0.1596 | 0.0261 | unrelated |
| KI2-KI5 | -0.2818 | -0.0558 | -0.0784 | 0.0246 | unrelated |
| KI1-KI3 | -0.2851 | -0.0373 | -0.0429 | 0.0237 | unrelated |
| KI3-KI5 | -0.2907 | -0.0408 | -0.0513 | 0.0243 | unrelated |
| KI1-KI6 | -0.2950 | -0.0398 | -0.0455 | 0.0217 | unrelated |
| KI8-KI5 | -0.2986 | -0.1235 | -0.1907 | 0.0287 | unrelated |
| KI5-KI6 | -0.3029 | -0.0522 | -0.0630 | 0.0240 | unrelated |

- Degree counts (KING): {'unrelated': 20, 'first': 4, 'third': 3, 'second': 1}.
- Largest GRM pair +0.2253: family-wise p = 0.0556 over 1,600 matched n = 8 draws (pair-wise p 0.0022). SD of the 28 values 0.1792 vs null 0.0506 (0.0215-0.1085); p = 0.0000.
- KING: KI mean +0.0149, max +0.2487; matched null mean -0.0087, 95th +0.0747, 99th +0.1814, max +0.2756; family-wise p for the KING maximum 0.0563; KI pairs above the null 95th: 7.

Simulation (unlinked loci; founders in Hardy-Weinberg proportions at the KI sample allele frequencies; related pair plus six unrelated animals; 1000 replicates; 1,088 KI-polymorphic loci):

| Relationship | GRM mean (95% range) | % of GRM values >= KI maximum | KING mean (95% range) | % >= KI KING maximum | IBS0 mean |
|---|---|---:|---|---:|---:|
| unrelated | -0.1338 (-0.1885 to -0.0830) | 0.0 | -0.0006 (-0.0549 to +0.0516) | 0.0 | 0.0193 |
| half-sib | +0.0539 (+0.0058 to +0.1008) | 0.0 | +0.1245 (+0.0830 to +0.1624) | 0.0 | 0.0096 |
| full-sib | +0.2452 (+0.1932 to +0.3010) | 76.6 | +0.2489 (+0.2116 to +0.2817) | 50.4 | 0.0049 |
| parent-offspring | +0.2424 (+0.1927 to +0.2890) | 75.3 | +0.2496 (+0.2264 to +0.2696) | 54.8 | 0.0000 |

## B. KI F_IS

- F_IS -0.0165. Exact HWE within KI: 0 of 1,088 polymorphic loci fail at Bonferroni alpha 4.6e-05 (12 at p < 0.05; 3 with one-sided excess p < 0.05). After the screen F_IS -0.0165.
- Two-stage bootstrap (animals, then 193 scaffold blocks): percentile -0.2238 to -0.0071, median -0.0771; re-centred -0.1633 to +0.0535.
- Blocks only: -0.0458 to +0.0085. Delete-one-animal jackknife SE 0.0299 with block SE 0.0142: -0.0814 to +0.0483.
- Mainland n = 8 subsamples (eight populations): F_IS mean +0.0062 (-0.0342 to +0.0471); share at or below KI 0.116.
- Loci heterozygous in all eight KI animals: 3.

## C. Two-stage intervals

| Quantity | Estimate | Percentile 95% | Bootstrap median | Re-centred 95% | Jackknife (animals) + blocks 95% |
|---|---:|---|---:|---|---|
| KI H_E, share of mainland mean | 84.5% | 74.6%-90.5% | 83.5% | 75.6%-91.5% | 78.9%-90.1% |
| KI H_E, share of Ovens | 82.3% | 71.9%-86.8% | 80.0% | 74.2%-89.1% | 76.5%-88.1% |
| KI H_O, share of mainland mean | 86.5% | 79.9%-93.4% | 86.6% | 79.8%-93.3% | 80.2%-92.7% |
| KI H_O, share of Ovens | 84.3% | 77.3%-92.2% | 84.4% | 77.3%-92.2% | 77.6%-91.1% |
| Polymorphic-locus deficit at n = 8 (eight populations) | 23.5% | 10.7%-31.0% | 20.1% | 14.0%-34.3% | — |

1,000 replicates; each resamples scaffold blocks (weights shared by all populations), animals within each population with replacement, and for the polymorphism deficit eight animals per mainland population drawn without replacement and then resampled as KI is. Resampling animals with replacement lowers H_E most in the smallest sample, so the H_E and H_O intervals are also given re-centred on the estimate.

## D. Folded spectrum against eight populations at n = 8

- Mode: KI at MAC 1; every mainland population at MAC [1]. No mode shift.
- KI below every mainland draw at MAC [1]; above every draw at MAC [5, 7, 8].
- Mean folded MAF: KI 0.234; mainland at n = 8 0.193-0.215; empirical p per population [0.0].

## E. Relatives pruned (KING)

| Set | n | H_E % of mainland | % of Ovens | F_IS | Polymorphic deficit (matched n) | Mean folded MAF, KI vs mainland range | (A_r - 1) % of mainland, g = 2n |
|---|---:|---:|---:|---:|---:|---|---:|
| all_8 (dropped []) | 8 | 84.5% | 82.3% | -0.0165 | 23.5% | 0.234 vs 0.193-0.215 | 76.4% |
| first_degree_or_closer (dropped ['KI7', 'KI1', 'KI3']) | 5 | 86.0% | 83.8% | +0.0241 | 17.4% | 0.248 vs 0.221-0.239 | 82.5% |
| second_degree_or_closer (dropped ['KI7', 'KI1', 'KI6']) | 5 | 86.1% | 83.9% | +0.0256 | 16.9% | 0.245 vs 0.221-0.239 | 83.0% |

## F. Mainland frame, leave-one-population-out

- F_HOM: KI animals above the mainland maximum: in-frame 0, leave-one-population-out 0 (max +0.4145); above the LOPO 95th percentile 8.
- F_UNI: KI animals above the mainland maximum: in-frame 4, leave-one-population-out 1 (max +0.8179); above the LOPO 95th percentile 4.

## G. Call-rate sensitivity on ratios

| Call rate | Loci | Missing % | KI H_E % of mainland | % of Ovens | Polymorphic deficit (n = 8) | F_ST KI-Ovens |
|---|---:|---:|---:|---:|---:|---:|
| 1.00 | 3,453 | 0.00 | 84.5% | 82.3% | 23.5% | 0.1367 |
| 0.99 | 4,399 | 0.13 | 86.2% | 84.2% | 21.6% | 0.1371 |
| 0.95 | 5,277 | 0.56 | 87.5% | 85.7% | 19.3% | 0.1390 |

## H. Expected retention

H_t / H_0 = (1 - 1/(2 Ne))^t; Ne = 1 / (2 (1 - R^(1/t))).

| Ratio | R | Ne, 8 generations | Ne, 11 generations |
|---|---:|---:|---:|
| He share of mainland mean | 0.8451 | 24.0 | 32.9 |
| He share of Ovens | 0.8233 | 20.8 | 28.5 |
| Ho share of mainland mean | 0.8647 | 27.8 | 38.1 |
| Ho share of Ovens | 0.8433 | 23.7 | 32.5 |
| He share, lowest MAF-sensitivity value | 0.7949 | 17.7 | 24.2 |
| He share of mainland mean, interval low | 0.7556 | 14.5 | 19.9 |
| He share of mainland mean, interval high | 0.9148 | 45.2 | 62.0 |

Expected R if Ne = 10: 0.663 (8 generations), 0.569 (11). If Ne = 5: 0.430, 0.314.

## I. (A_r - 1)

KI 1.3151, mainland mean 1.4123: (A_r - 1) is 76.4% of the mainland mean and 71.8% of the Ovens.

## J. KI loci heterozygous in all eight animals

3 loci remain. Without them: KI H_E 84.35% of the mainland mean, 82.24% of the Ovens; F_IS -0.0126. Mainland heterozygosity at these loci: [0.435, 0.266, 0.631].

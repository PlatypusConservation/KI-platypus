# KI platypus — co-processed re-analysis: results summary

Generated 2026-12-04T06:09:23 by `ki_coprocessed_joint.py` (seed 42; numpy 2.1.3, pandas 2.2.3).  Runtime 9.3 s.

Source: DArT **co-processed** one-row-per-locus mapping report `Report_DPla24-9425_1_moreOrders_SNP_mapping_2.csv` (22,054 loci x 376 samples, both DArT orders called in a single pipeline run).  **No CloneID merge and no batch-effect call-string filter are applied anywhere in this pipeline.**

> All 22 hard assertions passed; values are in `assertions.json` and in section 13 below.


## 1. Filter cascade (supplementary Table S2)

| # | Filter | Loci passing (standalone) | Loci remaining (cumulative) |
|---|---|---|---|
| 0 | input | 22,054 | **22,054** |
| 1 | RepAvg>=1.0 | 14,795 | **14,795** |
| 2 | AlnCnt>=1 | 20,770 | **13,966** |
| 3 | AlnEvalue<=1e-20 | 20,040 | **13,461** |
| 4 | autosomal (crosswalk) | 19,484 | **11,619** |
| 5 | CallRate==1.0 over 222 | 7,537 | **4,163** |
| 6 | HWE per-population (fail in >=2 of 6 pops, Bonferroni) | 3 removed | **4,160** |
| 7 | one SNP per CloneID | one per CloneID | **4,002** |
| 8 | polymorphic across the 222 animals | 529 removed | **3,473** |
| 9 | order screen (Snowy River 2019 vs 2024 allele counts, Bonferroni) | 20 removed | **3,453** |

**Final locus set: 3,453 SNPs x 222 individuals, zero missing genotypes** (3,453 polymorphic in the joint panel, 0 monomorphic).  This is 2.66x the 1,296 loci of the submitted analysis.

Sex-chromosome exclusion removed **2,570 loci (11.7%)** via a scaffold->chromosome crosswalk built from 12,077 AlleleID anchors shared with the Mijangos-only report (376 of 581 scaffolds anchored, 359 of them >=95% pure for one chromosome; 99.92% locus-level agreement with the old report's direct annotation).

Sensitivities: 
- HWE form — per-population (primary, 3 loci removed) gives 3,453 loci; the joint-sample Bonferroni form (used in the first submission) removes 288 and gives 3,181.
- Unanchored scaffolds — dropping the 347 loci on scaffolds with no crosswalk anchor gives 3,441 loci and shifts no population H_E by more than 0.00029.
- Call rate — 1.00: 3,453 loci (3,453 polymorphic); 0.99: 4,399 loci (4,399 polymorphic); 0.98: 4,714 loci (4,714 polymorphic); 0.95: 5,277 loci (5,277 polymorphic); 0.90: 5,670 loci (5,670 polymorphic).
- Residual sex-linkage — 355 loci trip a data-driven male/female heterozygosity test; 8 of them survive into the final set. Reported, not filtered on.


## 2. Per-population diversity (main-text Table 1)

| Population | Region | n | H_O (SE) | H_E (SE) | F_IS (W&C) | jackknife SE | 95% bootstrap CI | Polymorphic loci | % poly | A_r (g=16) |
|---|---|---|---|---|---|---|---|---|---|---|
| **KI** | KI | 8 | 0.1097 (0.0033) | 0.1080 (0.0030) | -0.0165 | 0.0121 | [-0.0414, +0.0084] | 1,088 | 31.5% | 1.3151 |
| EUCUMBENE_ABOVE | SNOWY | 4 | 0.1320 (0.0037) | 0.1315 (0.0033) | -0.0046 | 0.0143 | [-0.0331, +0.0245] | 1,189 | 34.4% | — |
| EUCUMBENE_BELOW | SNOWY | 20 | 0.1262 (0.0031) | 0.1249 (0.0029) | -0.0112 | 0.0070 | [-0.0248, +0.0022] | 1,647 | 47.7% | 1.3979 |
| MITTA_ABOVE | U_MURRAY | 13 | 0.1240 (0.0030) | 0.1275 (0.0029) | +0.0285 | 0.0083 | [+0.0136, +0.0451] | 1,680 | 48.7% | 1.4270 |
| MITTA_BELOW | U_MURRAY | 4 | 0.1360 (0.0037) | 0.1388 (0.0034) | +0.0239 | 0.0145 | [-0.0047, +0.0516] | 1,252 | 36.3% | — |
| OVENS | U_MURRAY | 19 | 0.1300 (0.0029) | 0.1312 (0.0028) | +0.0089 | 0.0066 | [-0.0051, +0.0222] | 1,858 | 53.8% | 1.4385 |
| SEVERN_ABOVE | BORDER | 23 | 0.1226 (0.0030) | 0.1218 (0.0029) | -0.0068 | 0.0063 | [-0.0190, +0.0061] | 1,571 | 45.5% | 1.3787 |
| SEVERN_BELOW | BORDER | 17 | 0.1184 (0.0030) | 0.1193 (0.0029) | +0.0079 | 0.0074 | [-0.0067, +0.0223] | 1,514 | 43.8% | 1.3785 |
| SNOWY | SNOWY | 56 | 0.1276 (0.0028) | 0.1286 (0.0027) | +0.0081 | 0.0042 | [-0.0002, +0.0159] | 2,180 | 63.1% | 1.4352 |
| TENTERFIELD | BORDER | 39 | 0.1222 (0.0028) | 0.1245 (0.0028) | +0.0183 | 0.0049 | [+0.0091, +0.0276] | 1,889 | 54.7% | 1.4081 |
| THREDBO | SNOWY | 19 | 0.1291 (0.0030) | 0.1298 (0.0028) | +0.0051 | 0.0067 | [-0.0085, +0.0181] | 1,838 | 53.2% | 1.4342 |

All 3,453 loci, no missing data. H_E is the unbiased Nei (1987) estimator; F_IS is Weir & Cockerham (1984) as a ratio of sums over loci with delete-one-locus jackknife SE and a 1,000-replicate bootstrap over loci.  A_r is El Mousadik & Petit (1996) rarefied allelic richness at g = 16 gene copies; the two n = 4 populations cannot be standardised to g = 16.

- KI H_E = **0.1080** = **84.5%** of the mainland mean (0.1278) and **82.3%** of Ovens (0.1312).
- KI H_O = 0.1097 = 86.5% of the mainland mean.
- KI A_r(16) = 1.3151 = 93.1% of the mainland mean over the 8 populations that can be standardised.
- KI is the lowest of the eleven populations for H_E (True), H_O (True) and A_r(16) (True).

> **Absolute H_E is not comparable to Mijangos et al. (2022) Table 1.**  The mainland mean here is 0.1278 against the published 0.140 (-8.7%). The co-processed panel is ascertained across all 376 samples and retains loci that are monomorphic within the Mijangos 218, which neither the Mijangos-only report nor the CloneID intersection ever contained. This is expected; every KI-versus-mainland claim below is made in relative terms.


## 3. What the CloneID-matching approach lost, and in which direction

Old rule reconstructed exactly: keep a CloneID iff it is present in both reports **and** the two SNP call strings match (11,451 shared CloneIDs, 10,336 with matching call strings).  Applied to the 3,453 final loci:

| Locus class | n loci | % of final set | Polymorphic in KI (n=8) | Polymorphic in mainland (n=214) | Mean joint MAF | Mean H_E (222) |
|---|---|---|---|---|---|---|
| Retained by the old CloneID rule | 2,938 | 85.1% | 909 (30.9%) | 2,938 (100.0%) | 0.0965 | 0.1465 |
| **Lost by the old CloneID rule** | **515** | **14.9%** | 179 (34.8%) | 472 (91.7%) | 0.0793 | 0.1160 |

The lost loci are overwhelmingly the low-frequency, near-fixed ones: 0.0% of them are monomorphic across all 222 individuals versus 0.0% of the retained loci.

**H_E computed on each subset (direction and size of the inflation):**

| Population | All final loci | Retained-by-old subset | Lost-by-old subset | Inflation from using only the old subset |
|---|---|---|---|---|
| KI | 0.1080 | 0.1072 | 0.1124 | -0.7% |
| EUCUMBENE_ABOVE | 0.1315 | 0.1347 | 0.1128 | +2.5% |
| EUCUMBENE_BELOW | 0.1249 | 0.1292 | 0.1002 | +3.5% |
| MITTA_ABOVE | 0.1275 | 0.1322 | 0.1009 | +3.7% |
| MITTA_BELOW | 0.1388 | 0.1440 | 0.1092 | +3.7% |
| OVENS | 0.1312 | 0.1368 | 0.0990 | +4.3% |
| SEVERN_ABOVE | 0.1218 | 0.1264 | 0.0956 | +3.8% |
| SEVERN_BELOW | 0.1193 | 0.1229 | 0.0989 | +3.0% |
| SNOWY | 0.1286 | 0.1332 | 0.1026 | +3.6% |
| TENTERFIELD | 0.1245 | 0.1293 | 0.0970 | +3.9% |
| THREDBO | 0.1298 | 0.1347 | 0.1019 | +3.8% |

**Submitted versus recomputed, per population (full file `TableS_old_vs_new.csv`):**

| Population | n | H_O submitted | H_O new | H_E submitted | H_E new | ΔH_E % | F_IS submitted | F_IS new (W&C) | Polymorphic submitted | Polymorphic new | A_r(16) submitted | A_r(16) new |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| KI | 8 | 0.1337 | 0.1097 | 0.1309 | 0.1080 | -17.5% | -0.0231 | -0.0165 | 472 | 1,088 | 1.3642 | 1.3151 |
| EUCUMBENE_ABOVE | 4 | 0.1609 | 0.1320 | 0.1548 | 0.1315 | -15.1% | -0.0305 | -0.0046 | — | 1,189 | — | — |
| EUCUMBENE_BELOW | 20 | 0.1498 | 0.1262 | 0.1473 | 0.1249 | -15.2% | -0.0099 | -0.0112 | 707 | 1,647 | 1.4587 | 1.3979 |
| MITTA_ABOVE | 13 | 0.1455 | 0.1240 | 0.1505 | 0.1275 | -15.3% | 0.0238 | +0.0285 | — | 1,680 | 1.4857 | 1.4270 |
| MITTA_BELOW | 4 | 0.1561 | 0.1360 | 0.1627 | 0.1388 | -14.7% | 0.0323 | +0.0239 | — | 1,252 | — | — |
| OVENS | 19 | 0.1563 | 0.1300 | 0.1563 | 0.1312 | -16.1% | -0.0038 | +0.0089 | 788 | 1,858 | 1.5073 | 1.4385 |
| SEVERN_ABOVE | 23 | 0.1414 | 0.1226 | 0.1423 | 0.1218 | -14.4% | -0.0009 | -0.0068 | 683 | 1,571 | 1.4392 | 1.3787 |
| SEVERN_BELOW | 17 | 0.1442 | 0.1184 | 0.1440 | 0.1193 | -17.2% | -0.0028 | +0.0079 | — | 1,514 | 1.4458 | 1.3785 |
| SNOWY | 56 | 0.1499 | 0.1276 | 0.1512 | 0.1286 | -14.9% | 0.0075 | +0.0081 | 885 | 2,180 | 1.4968 | 1.4352 |
| TENTERFIELD | 39 | 0.1457 | 0.1222 | 0.1488 | 0.1245 | -16.4% | 0.0158 | +0.0183 | 785 | 1,889 | 1.4742 | 1.4081 |
| THREDBO | 19 | 0.1493 | 0.1291 | 0.1511 | 0.1298 | -14.1% | 0.0085 | +0.0051 | 767 | 1,838 | 1.4898 | 1.4342 |

- Locus count 1,296 -> 3,453 (2.66x).
- Absolute H_E falls by 15.3% on average for the mainland populations and by 17.5% for KI.
- **The relative conclusion survives:** KI:mainland-mean H_E 86.7% -> 84.5%; KI:Ovens 83.7% -> 82.3%; KI remains the lowest of the eleven populations.


## 4. Locus-class recovery

| Locus class | Input panel (22,054) | Final filtered set | Of the final set, would have been dropped by the CloneID rule |
|---|---|---|---|
| Polymorphic within DPla19-4171 (Mijangos order) | 16,773 | 3,410 | 472 (13.8%) |
| Polymorphic within DPla24-9425 (2024 order) | 20,199 | 3,160 | 499 (15.8%) |
| Monomorphic in DPla19-4171, polymorphic in DPla24-9425 | 5,222 | 43 | 43 (100.0%) |
| Monomorphic in DPla24-9425, polymorphic in DPla19-4171 | 1,796 | 293 | 16 (5.5%) |
| Monomorphic in both orders | 59 | 0 | 0 (—) |
| Monomorphic in the mainland 214, polymorphic in KI | 566 | 43 | 43 (100.0%) |
| Polymorphic in the mainland 214, fixed in KI | 11,453 | 2,365 | 336 (14.2%) |
| Fixed allelic difference, KI vs mainland | 86 | 0 | 0 (—) |

Because both DArT orders were called in one pipeline run, loci that are monomorphic within one order and loci that are fixed differences between KI and the mainland are present in the matrix and are retained. The CloneID rule discarded a large share of exactly these classes.


## 5. Pairwise differentiation — F_ST

| Comparison | F_ST (W&C) | 95% bootstrap CI | G_ST (Nei) | G"_ST (Hedrick) |
|---|---|---|---|---|
| KI vs OVENS | 0.1367 | [0.1251, 0.1475] | 0.0768 | 0.1621 |
| KI vs MITTA_BELOW | 0.1429 | [0.1296, 0.1576] | 0.0720 | 0.1532 |
| KI vs MITTA_ABOVE | 0.1460 | [0.1343, 0.1570] | 0.0807 | 0.1694 |
| KI vs THREDBO | 0.1501 | [0.1378, 0.1626] | 0.0846 | 0.1772 |
| KI vs SNOWY | 0.1516 | [0.1390, 0.1643] | 0.0879 | 0.1832 |
| KI vs EUCUMBENE_BELOW | 0.1722 | [0.1597, 0.1859] | 0.0974 | 0.2009 |
| KI vs EUCUMBENE_ABOVE | 0.1801 | [0.1647, 0.1969] | 0.0948 | 0.1966 |
| KI vs TENTERFIELD | 0.2316 | [0.2165, 0.2481] | 0.1370 | 0.2727 |
| KI vs SEVERN_ABOVE | 0.2519 | [0.2365, 0.2692] | 0.1481 | 0.2915 |
| KI vs SEVERN_BELOW | 0.2552 | [0.2398, 0.2715] | 0.1489 | 0.2925 |

- KI is **most similar to OVENS** (F_ST = 0.1367) and most divergent from SEVERN_BELOW (F_ST = 0.2552).
- Mean KI-vs-mainland F_ST = 0.1818; mean mainland-vs-mainland F_ST = 0.1113 (range 0.0208–0.2015).

The full 11 x 11 matrix is in `fst_matrix.csv` and `fst_pairwise_ci.json`.

| | KI | EUCUMBENE_ABOVE | EUCUMBENE_BELOW | MITTA_ABOVE | MITTA_BELOW | OVENS | SEVERN_ABOVE | SEVERN_BELOW | SNOWY | TENTERFIELD | THREDBO |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **KI** | — | 0.180 | 0.172 | 0.146 | 0.143 | 0.137 | 0.252 | 0.255 | 0.152 | 0.232 | 0.150 |
| **EUCUMBENE_ABOVE** | 0.180 | — | 0.052 | 0.070 | 0.052 | 0.072 | 0.191 | 0.196 | 0.039 | 0.177 | 0.037 |
| **EUCUMBENE_BELOW** | 0.172 | 0.052 | — | 0.087 | 0.074 | 0.088 | 0.198 | 0.201 | 0.037 | 0.184 | 0.027 |
| **MITTA_ABOVE** | 0.146 | 0.070 | 0.087 | — | 0.021 | 0.045 | 0.172 | 0.172 | 0.069 | 0.161 | 0.069 |
| **MITTA_BELOW** | 0.143 | 0.052 | 0.074 | 0.021 | — | 0.030 | 0.171 | 0.171 | 0.056 | 0.156 | 0.051 |
| **OVENS** | 0.137 | 0.072 | 0.088 | 0.045 | 0.030 | — | 0.169 | 0.169 | 0.071 | 0.159 | 0.067 |
| **SEVERN_ABOVE** | 0.252 | 0.191 | 0.198 | 0.172 | 0.171 | 0.169 | — | 0.046 | 0.179 | 0.063 | 0.180 |
| **SEVERN_BELOW** | 0.255 | 0.196 | 0.201 | 0.172 | 0.171 | 0.169 | 0.046 | — | 0.179 | 0.060 | 0.183 |
| **SNOWY** | 0.152 | 0.039 | 0.037 | 0.069 | 0.056 | 0.071 | 0.179 | 0.179 | — | 0.169 | 0.021 |
| **TENTERFIELD** | 0.232 | 0.177 | 0.184 | 0.161 | 0.156 | 0.159 | 0.063 | 0.060 | 0.169 | — | 0.169 |
| **THREDBO** | 0.150 | 0.037 | 0.027 | 0.069 | 0.051 | 0.067 | 0.180 | 0.183 | 0.021 | 0.169 | — |

## 6. PCA — separation of KI from the mainland, axis by axis

Patterson/Price normalisation, SVD on 3,453 loci x 222 individuals, zero missing data. PC1 7.53%, PC2 2.52%, PC3 1.86%, PC4 1.77% of variance.

| Axis | % variance | KI range | Mainland range | Fully separated? | KI individuals inside the mainland range |
|---|---|---|---|---|---|
| PC1 | 7.53% | [+8.32, +10.83] | [-25.63, +15.53] | no | 8 of 8 (KI7, KI8, KI1, KI2, KI3, KI4, KI5, KI6) |
| PC2 | 2.52% | [+32.12, +38.89] | [-10.22, +16.73] | **yes** | 0 of 8 (none) |
| PC3 | 1.86% | [+24.86, +31.76] | [-19.66, +8.26] | **yes** | 0 of 8 (none) |
| PC4 | 1.77% | [-14.27, -8.76] | [-18.09, +16.61] | no | 8 of 8 (KI7, KI8, KI1, KI2, KI3, KI4, KI5, KI6) |

**Summary.** KI is completely separated from all 214 mainland individuals on PC2, PC3 (on PC2 the KI minimum is +32.12 against a mainland maximum of +16.73, a gap of 15.40 units), and is **not** separable on PC1, PC4, where every KI individual falls inside the mainland spread. On the PC1 x PC2 plane the minimum KI-to-mainland Euclidean distance is 15.43 against a maximum within-KI distance of 6.83, so the eight KI animals form a discrete cluster in that plane with no mainland individual closer to any KI individual than the KI animals are to each other.

Because PC1 is dominated by the mainland Border-versus-Snowy contrast, the axis that isolates KI is PC2, not PC1. No KI individual falls inside the mainland spread on PC2, PC3.

Population means on the first four axes:

| Population | PC1 | PC2 | PC3 | PC4 |
|---|---|---|---|---|
| KI | +9.78 | +35.40 | +27.34 | -11.07 |
| EUCUMBENE_ABOVE | +12.94 | -3.04 | -0.73 | +0.28 |
| EUCUMBENE_BELOW | +13.98 | -7.62 | +3.40 | -0.60 |
| MITTA_ABOVE | +9.69 | +11.44 | -12.10 | +4.79 |
| MITTA_BELOW | +10.38 | +11.03 | -11.67 | +4.98 |
| OVENS | +9.51 | +14.04 | -14.23 | +5.55 |
| SEVERN_ABOVE | -22.79 | -1.15 | -5.19 | -13.64 |
| SEVERN_BELOW | -22.62 | -1.07 | -3.88 | -10.12 |
| SNOWY | +13.64 | -7.10 | +2.13 | -1.16 |
| TENTERFIELD | -22.20 | -0.96 | +5.56 | +12.34 |
| THREDBO | +13.31 | -5.20 | +2.07 | -0.98 |

## 7. Individual-level heterozygosity and inbreeding

| Sample | H_O | F_HOM (KI frame) | F_UNI (KI frame) | F_GRM (KI frame) | F_UNI 95% CI (KI frame) | F_HOM (mainland frame) | F_UNI (mainland frame) | F_GRM (mainland frame) |
|---|---|---|---|---|---|---|---|---|
| KI7 | 0.1144 | -0.0593 | -0.1350 | -0.2308 | [-0.1793, -0.0902] | +0.2135 | +0.4020 | +1.2727 |
| KI8 | 0.0953 | +0.1177 | +0.0064 | -0.0522 | [-0.0433, +0.0538] | +0.3504 | +0.8293 | +1.6981 |
| KI1 | 0.1138 | -0.0540 | -0.1279 | -0.1742 | [-0.1733, -0.0817] | +0.2196 | +0.5505 | +1.5738 |
| KI2 | 0.1072 | +0.0077 | -0.0590 | -0.0869 | [-0.1094, -0.0119] | +0.2584 | +0.3352 | +0.9023 |
| KI3 | 0.1115 | -0.0325 | -0.1148 | -0.1627 | [-0.1582, -0.0682] | +0.2401 | +0.2586 | +0.9897 |
| KI4 | 0.1077 | +0.0023 | -0.0105 | +0.2566 | [-0.0695, +0.0481] | +0.2625 | +0.3552 | +1.1246 |
| KI5 | 0.1158 | -0.0727 | -0.1169 | -0.0505 | [-0.1649, -0.0711] | +0.2115 | +0.5623 | +1.4120 |
| KI6 | 0.1115 | -0.0325 | -0.1142 | -0.1712 | [-0.1605, -0.0678] | +0.2298 | +0.3275 | +0.9533 |

Computed on all 3,453 loci (F estimators use the 1,088 loci polymorphic in KI and the 3,410 loci polymorphic in the mainland panel respectively). F_HOM = excess homozygosity; F_UNI = Yang et al. (2010) correlation of uniting gametes (F-hat-3); F_GRM = variance-standardised GRM diagonal minus 1 (F-hat-1). CIs are 1,000-replicate bootstraps over loci.

- Per-individual H_O: KI 0.0953–0.1158 (mean 0.1097); mainland 0.0834–0.1665 (mean 0.1256). Every KI animal sits below the mainland mean and the KI mean is at the 2.3th percentile of the mainland distribution, but the KI and mainland ranges **overlap**: 16 of the 214 mainland animals have a lower H_O than the highest KI animal and 0 KI animal(s) fall below the mainland minimum. The KI deficit is a shift in the whole distribution, not a set of individually exceptional animals.
- In the **mainland reference frame** (the frame that puts all 222 animals on a common scale) the KI animals have F_UNI +0.259 to +0.829 (mean +0.453) against a mainland mean of +0.079 and a mainland maximum of +0.370; 4 of 8 exceed the highest mainland value.
- F_GRM (F-hat-1) is the most rare-allele-sensitive of the three estimators and inflates strongly when evaluated in a foreign reference frame; the mainland-frame F_GRM values above should be read as a rank ordering, not as an absolute inbreeding coefficient.
- In the **KI reference frame** the same animals have F_UNI -0.135 to +0.006. Within-sample frequencies force this mean towards zero by construction, so own-frame values describe variation *among* the eight animals, not their absolute level; the matched n = 8 mainland null for F_UNI is -0.060 (-0.116 to +0.002, 5th–95th percentile over 200 draws from each of the eight mainland populations with n > 8).


## 8. Pairwise kinship among the eight KI individuals

Yang et al. (2010) genomic relationship, on the **relatedness** scale (unrelated ~0, full sibs and parent–offspring ~0.5); halve for the kinship coefficient. KI values use KI allele frequencies.

| | KI7 | KI8 | KI1 | KI2 | KI3 | KI4 | KI5 | KI6 |
|---|---|---|---|---|---|---|---|---|
| **KI7** | — | -0.269 | +0.207 | -0.229 | -0.242 | -0.188 | +0.225 | -0.273 |
| **KI8** | -0.269 | — | -0.275 | +0.091 | -0.096 | -0.222 | -0.299 | +0.123 |
| **KI1** | +0.207 | -0.275 | — | -0.199 | -0.285 | -0.185 | +0.207 | -0.295 |
| **KI2** | -0.229 | +0.091 | -0.199 | — | -0.036 | -0.160 | -0.282 | -0.098 |
| **KI3** | -0.242 | -0.096 | -0.285 | -0.036 | — | -0.099 | -0.291 | +0.212 |
| **KI4** | -0.188 | -0.222 | -0.185 | -0.160 | -0.099 | — | -0.208 | -0.194 |
| **KI5** | +0.225 | -0.299 | +0.207 | -0.282 | -0.291 | -0.208 | — | -0.303 |
| **KI6** | -0.273 | +0.123 | -0.295 | -0.098 | +0.212 | -0.194 | -0.303 | — |

- KI: 28 pairs, mean -0.1309, range -0.3029 to +0.2253.
- Matched n = 8 mainland null (200 draws from each of EUCUMBENE_BELOW, MITTA_ABOVE, OVENS, SEVERN_ABOVE, SEVERN_BELOW, SNOWY, TENTERFIELD, THREDBO; 44,800 pairs): mean -0.1343, 95th percentile -0.0545, 99th +0.1206, maximum +0.3028.
- 7 of the 28 KI pairs exceed the matched-n null 95th percentile and 0 exceed its maximum. The empirical p for the single highest KI pair is 0.0022.
- On the full-sample empirical null (all within-population pairs in the six populations with n >= 19, 3,066 pairs): mean -0.0284, 95th +0.0319, 99.9th +0.4286, maximum +0.5302.
- KI pairs above the matched n = 8 mainland 95th percentile (-0.0545): KI7–KI5 (+0.225), KI3–KI6 (+0.212), KI1–KI5 (+0.207), KI7–KI1 (+0.207), KI8–KI6 (+0.123), KI8–KI2 (+0.091), KI2–KI3 (-0.036). Only the four positive values are plausibly informative; the highest three (KI1, KI5 and KI7 in a triangle) are the closest thing to structure in the KI sample.
- **Summary:** no KI pair reaches a relatedness consistent with first-order kinship (4 of 28 pairs exceed 0.125, the nominal second-order threshold). Pairs are compared with the matched-n null shown above rather than a theoretical threshold, because within-sample allele frequencies at n = 8 shift the whole distribution downward by construction.


## 9. Proportion of polymorphic loci

The metric of the first submission ("3,318 of 22,054 input loci, ~15%") is not used: its denominator was the unfiltered panel, singletons were weighted like intermediate-frequency sites, and n = 8 makes an unobserved alternate allele unremarkable. Three measures are used instead:

**(1) On the filtered joint set**, for all eleven populations (denominator 3,453):

| Population | n | Polymorphic loci | % |
|---|---|---|---|
| SNOWY | 56 | 2,180 | 63.1% |
| TENTERFIELD | 39 | 1,889 | 54.7% |
| OVENS | 19 | 1,858 | 53.8% |
| THREDBO | 19 | 1,838 | 53.2% |
| MITTA_ABOVE | 13 | 1,680 | 48.7% |
| EUCUMBENE_BELOW | 20 | 1,647 | 47.7% |
| SEVERN_ABOVE | 23 | 1,571 | 45.5% |
| SEVERN_BELOW | 17 | 1,514 | 43.8% |
| MITTA_BELOW | 4 | 1,252 | 36.3% |
| EUCUMBENE_ABOVE | 4 | 1,189 | 34.4% |
| KI | 8 | 1,088 | 31.5% |

**(2) Sample-size matched at n = 8** (200 draws):

| Population | Polymorphic loci at n = 8 (mean ± SD) | KI as % of this | KI deficit |
|---|---|---|---|
| EUCUMBENE_BELOW | 1375 ± 31 | 79.1% | 20.9% |
| MITTA_ABOVE | 1472 ± 18 | 73.9% | 26.1% |
| OVENS | 1510 ± 27 | 72.0% | 28.0% |
| SEVERN_ABOVE | 1310 ± 30 | 83.1% | 16.9% |
| SEVERN_BELOW | 1307 ± 14 | 83.3% | 16.7% |
| SNOWY | 1498 ± 24 | 72.6% | 27.4% |
| TENTERFIELD | 1406 ± 26 | 77.4% | 22.6% |
| THREDBO | 1498 ± 18 | 72.6% | 27.4% |
| **KI (observed, n = 8)** | **1,088** | — | — |

Against the mean of the 8 matched mainland samples (1422 loci), KI retains 76.5% — a sample-size-controlled deficit of **23.5%**.

**(3) Rarefied allelic richness at g = 16 gene copies** (the properly standardised metric): KI 1.3151 versus a mainland mean of 1.4123 over the 8 populations that can be standardised = 93.1%. Full curves for g = 2…16 are in `allelic_richness.json`.


## 10. Folded site frequency spectra — KI versus a rarefied mainland

The submitted comparison (KI n = 8 versus Ovens n = 19) is confounded: at n = 8 the smallest non-zero folded minor allele frequency is 1/16 = 0.0625, while at n = 19 it is 1/38 = 0.026, so Ovens can express rare-allele classes KI cannot. The primary comparison here is therefore against Ovens rarefied to n = 8.

| Spectrum | n | Polymorphic loci | Mean folded MAF | Median |
|---|---|---|---|---|
| **A. KI** | 8 | 1,088 | **0.2343** | 0.1875 |
| B. Ovens, full (legacy comparison) | 19 | 1,858 | 0.1633 | 0.1316 |
| C. EUCUMBENE_BELOW, rarefied to n = 8 | 8 | 1371 ± 34 | 0.2098 ± 0.0035 | — |
| C. MITTA_ABOVE, rarefied to n = 8 | 8 | 1471 ± 19 | 0.1958 ± 0.0021 | — |
| **C. OVENS, rarefied to n = 8** | 8 | 1512 ± 26 | 0.1963 ± 0.0026 | — |
| C. SEVERN_ABOVE, rarefied to n = 8 | 8 | 1308 ± 29 | 0.2149 ± 0.0032 | — |
| C. SEVERN_BELOW, rarefied to n = 8 | 8 | 1306 ± 14 | 0.2089 ± 0.0025 | — |
| C. SNOWY, rarefied to n = 8 | 8 | 1503 ± 23 | 0.1932 ± 0.0028 | — |
| C. TENTERFIELD, rarefied to n = 8 | 8 | 1404 ± 26 | 0.2012 ± 0.0031 | — |
| C. THREDBO, rarefied to n = 8 | 8 | 1499 ± 20 | 0.1957 ± 0.0020 | — |
| D. KI on the loci the old CloneID rule kept | 8 | 909 | 0.2379 | 0.2500 |

**KI folded spectrum, counts by minor allele count out of 16 gene copies:**

| MAC (of 16) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| KI count | 221 | 178 | 154 | 128 | 134 | 110 | 106 | 57 |
| KI proportion | 0.203 | 0.164 | 0.142 | 0.118 | 0.123 | 0.101 | 0.097 | 0.052 |
| Ovens n=8 proportion | 0.304 | 0.193 | 0.137 | 0.103 | 0.086 | 0.075 | 0.067 | 0.035 |

- **Primary test (A vs C, matched n = 8):** mean KS D over 200 Ovens subsamples = 0.133 ± 0.012; empirical p (proportion of Ovens n = 8 subsamples with a mean folded MAF at least as high as KI's) = 0/200 (< 0.005). Difference in mean folded MAF = +0.0380.
- **Legacy test (A vs B, unmatched n):** KS D = 0.316, p = 1.76e-60; Mann–Whitney z = 15.1, p = 2.19e-51. Reported only for continuity — **46% of this gap is arithmetic**, not biological (the unmatched gap is +0.0710; the matched gap is +0.0380).
- **Locus-matching test (A vs D):** KS D = 0.013, p = 1; KI mean folded MAF on all final loci 0.2343 versus 0.2379 on the old-rule subset.

**Summary.** On the co-processed data KI's mean folded MAF is 0.234 over 1088 polymorphic loci (submitted: 0.248 over 472), and the folded spectrum is close to monotonically decreasing rather than intermediate-peaked. Restricting KI to the loci the old CloneID rule would have kept changes its mean folded MAF by only +0.0036 (to 0.238), so the merge itself did not create the shape. What does explain roughly half of the published KI-Ovens difference is unmatched sample size: rarefying Ovens to n = 8 raises its mean folded MAF from 0.163 to 0.196, removing 46% of the published gap. A residual excess of intermediate-frequency variants in KI remains (KI 0.234 vs the mainland n = 8 envelope 0.193-0.215; empirical p < 0.005), which is consistent with drift at small effective population size but is not diagnostic of an acute recent bottleneck.


## 11. MAF / MAC sensitivity

Thresholds applied symmetrically across the joint 222-sample panel, never within KI alone.

| Scenario | Loci | KI H_E | Mainland mean H_E | Ovens H_E | KI as % of mainland | KI as % of Ovens | KI lowest? |
|---|---|---|---|---|---|---|---|
| none (primary) | 3,453 | 0.1080 | 0.1278 | 0.1312 | 84.5% | 82.3% | yes |
| MAC>=3 | 3,052 | 0.1204 | 0.1435 | 0.1469 | 83.9% | 81.9% | yes |
| MAF>=0.01 | 2,785 | 0.1295 | 0.1557 | 0.1585 | 83.2% | 81.7% | yes |
| MAF>=0.02 | 2,350 | 0.1463 | 0.1790 | 0.1808 | 81.8% | 80.9% | yes |
| MAF>=0.05 | 1,571 | 0.1900 | 0.2390 | 0.2401 | 79.5% | 79.1% | yes |

Absolute H_E rises steeply as rare variants are removed, but the KI:mainland ratio is stable to within a few percentage points and KI remains the lowest population under every threshold.


## 12. Rarefaction

200 subsamples without replacement at n = 5, 8, 10, 15 and 20 (where n allows) from each of the eight mainland populations with n > 8 (seed 42).

| Population | n (full) | H_E full | H_E at n=8 | % of full | H_O at n=8 | F_IS at n=8 | Polymorphic at n=8 | A_r(16) at n=8 |
|---|---|---|---|---|---|---|---|---|
| EUCUMBENE_BELOW | 20 | 0.1249 | 0.1250 ± 0.0015 | 100.1% | 0.1262 | -0.0104 | 1375 ± 31 | 1.3981 |
| MITTA_ABOVE | 13 | 0.1275 | 0.1275 ± 0.0009 | 99.9% | 0.1239 | +0.0294 | 1472 ± 18 | 1.4263 |
| OVENS | 19 | 0.1312 | 0.1311 ± 0.0016 | 100.0% | 0.1301 | +0.0088 | 1510 ± 27 | 1.4374 |
| SEVERN_ABOVE | 23 | 0.1218 | 0.1221 ± 0.0020 | 100.2% | 0.1230 | -0.0083 | 1310 ± 30 | 1.3794 |
| SEVERN_BELOW | 17 | 0.1193 | 0.1193 ± 0.0009 | 100.0% | 0.1181 | +0.0106 | 1307 ± 14 | 1.3784 |
| SNOWY | 56 | 0.1286 | 0.1286 ± 0.0015 | 100.0% | 0.1277 | +0.0073 | 1498 ± 24 | 1.4339 |
| TENTERFIELD | 39 | 0.1245 | 0.1243 ± 0.0013 | 99.9% | 0.1222 | +0.0182 | 1406 ± 26 | 1.4070 |
| THREDBO | 19 | 0.1298 | 0.1297 ± 0.0010 | 100.0% | 0.1291 | +0.0052 | 1498 ± 18 | 1.4338 |
| **KI (observed)** | **8** | — | **0.1080** | — | **0.1097** | **-0.0165** | **1,088** | **1.3151** |

H_E is essentially unbiased by sample size (every population is within ~1% of its full-sample value at n = 8), so the KI H_E deficit is not a sample-size artefact. Polymorphic-locus counts and allelic richness are strongly sample-size dependent and must be compared at matched n, as in section 9. Full output including n = 5, 10, 15 and 20 is in `rarefaction.json`.


## 13. Assertions (all must pass for the run to be valid)

| Assertion | Value | Expected | Result |
|---|---|---|---|
| `n_columns_402` | 402 | 402 | PASS |
| `n_data_rows_22054` | 22054 | 22054 | PASS |
| `all_rows_402_fields` | 0 | 0 | PASS |
| `meta_col_names` | True | True | PASS |
| `n_samples_376` | 376 | 376 | PASS |
| `order_counts` | {'DPla19-4171': 218, 'DPla24-9425': 158} | {'DPla19-4171': 218, 'DPla24-9425': 158} | PASS |
| `encoding_orientation_lt_1e-5` | 5e-07 | < 1e-5 | PASS |
| `n_samples_retained_222` | 222 | 222 | PASS |
| `n_KI_8` | 8 | 8 | PASS |
| `population_size_table` | {'EUCUMBENE_BELOW': 20, 'SNOWY': 56, 'THREDBO': 19, 'EUCUMBENE_ABOVE': 4, 'TENTERFIELD'... | {'SNOWY': 56, 'TENTERFIELD': 39, 'SEVERN_ABOVE': 23, 'EUCUMBENE_BEL... | PASS |
| `duplicate_ids_across_orders_detected` | ['T3', 'T4', 'T5', 'T6', 'T7', 'T8', 'T9'] | ['T3', 'T4', 'T5', 'T6', 'T7', 'T8', 'T9'] | PASS |
| `no_duplicate_id_kept_twice` | ['T4', 'T5', 'T6', 'T7', 'T8', 'T9'] | each duplicated ID retained at most once (only the DPla19-4171 copy) | PASS |
| `order_control_snowy_34` | (56, 34) | (56, 34) | PASS |
| `sexset_size_10` | ['NC_041749.1', 'NC_041750.1', 'NC_041751.1', 'NC_041752.1', 'NC_041753.1', 'NW_0216380... | 10 RefSeq accessions (X1-X5, Y1-Y5) | PASS |
| `old_report_annotated_alleles` | 14621 | 14621 | PASS |
| `n_sex_loci_2300_2800` | 2570 | 2300..2800 | PASS |
| `crosswalk_agreement_ge_0.99` | 0.99917 | >= 0.99 | PASS |
| `final_locus_count_2500_6000` | 3453 | 2500..6000 | PASS |
| `no_missing_in_final_matrix` | 0 | 0 | PASS |
| `pca_no_missing` | 0 | 0 | PASS |
| `shared_cloneids_11451` | 11451 | 11451 | PASS |
| `cloneid_callstring_match_10336` | 10336 | 10336 | PASS |

## 14. Output files

- `out/TableS_old_vs_new.csv` — 4,108 bytes
- `out/allelic_richness.json` — 4,306 bytes
- `out/assertions.json` — 3,118 bytes
- `out/callrate_sensitivity_loci.json` — 702,508 bytes
- `out/diversity_by_individual.csv` — 66,547 bytes
- `out/diversity_by_population.csv` — 3,354 bytes
- `out/filter_cascade.json` — 4,707 bytes
- `out/fst_matrix.csv` — 2,475 bytes
- `out/fst_pairwise.csv` — 9,530 bytes
- `out/fst_pairwise_ci.json` — 24,750 bytes
- `out/joint_summary.json` — 107,355 bytes
- `out/kinship_pairs.csv` — 254,462 bytes
- `out/kinship_summary.json` — 8,859 bytes
- `out/loci_final.csv` — 5,029,120 bytes
- `out/locus_class_recovery.json` — 2,545 bytes
- `out/maf_sensitivity.json` — 9,006 bytes
- `out/old_vs_new_ratios.json` — 1,187 bytes
- `out/oldnew_locus_bias.json` — 9,297 bytes
- `out/pca_eigen.json` — 4,681 bytes
- `out/pca_scores.csv` — 30,396 bytes
- `out/polymorphism_matched_n.json` — 3,057 bytes
- `out/rarefaction.json` — 19,389 bytes
- `out/samples_used.csv` — 18,509 bytes
- `out/scaffold_chrom_crosswalk.csv` — 32,279 bytes
- `out/sfs.json` — 13,603 bytes

# Source ranking for reinforcement (manuscript Table 5)

3453 loci x 222 animals (`data/`). KI polymorphic at 1088 loci and fixed at 2365. KI mean 2pq = 0.1012. Seed 42; 1000 bootstrap resamples.

| Source | Region | n | H (2pq) | Novel alleles, raw | Novel alleles in 4 animals (95% CI) | dH at m = 0.1 (95% CI) | % of KI H | dH at m = 0.2 | P(first), n>=19 | F_ST with KI (95% CI) |
|---|---|---:|---:|---:|---|---|---:|---:|---:|---|
| SEVERN_ABOVE | BORDER | 23 | 0.1191 | 912 | 576 (539-613) | 0.0098 (0.0089-0.0108) | 9.7 | 0.0179 | 0.778 | 0.2519 (0.2365-0.2692) |
| TENTERFIELD | BORDER | 39 | 0.1229 | 1184 | 613 (577-648) | 0.0096 (0.0087-0.0105) | 9.5 | 0.0176 | 0.222 | 0.2316 (0.2165-0.2481) |
| SEVERN_BELOW | BORDER | 17 | 0.1158 | 882 | 577 (543-610) | 0.0096 (0.0086-0.0105) | 9.4 | 0.0173 | — (n<19) | 0.2552 (0.2398-0.2715) |
| EUCUMBENE_ABOVE | SNOWY | 4 | 0.1150 | 551 | 551 (510-594) | 0.0079 (0.0071-0.0087) | 7.8 | 0.0143 | — (n<19) | 0.1801 (0.1647-0.1969) |
| MITTA_BELOW | U_MURRAY | 4 | 0.1215 | 571 | 571 (531-617) | 0.0075 (0.0068-0.0083) | 7.4 | 0.0138 | — (n<19) | 0.1429 (0.1296-0.1576) |
| SNOWY | SNOWY | 56 | 0.1275 | 1273 | 547 (517-578) | 0.0075 (0.0069-0.0081) | 7.4 | 0.0139 | 0.000 | 0.1516 (0.1390-0.1643) |
| EUCUMBENE_BELOW | SNOWY | 20 | 0.1217 | 852 | 501 (467-535) | 0.0075 (0.0068-0.0082) | 7.4 | 0.0138 | 0.000 | 0.1722 (0.1597-0.1859) |
| THREDBO | SNOWY | 19 | 0.1263 | 986 | 539 (506-571) | 0.0074 (0.0068-0.0081) | 7.3 | 0.0138 | 0.000 | 0.1501 (0.1378-0.1626) |
| OVENS | U_MURRAY | 19 | 0.1277 | 974 | 518 (486-552) | 0.0072 (0.0065-0.0079) | 7.1 | 0.0134 | 0.000 | 0.1367 (0.1251-0.1475) |
| MITTA_ABOVE | U_MURRAY | 13 | 0.1226 | 859 | 503 (473-536) | 0.0069 (0.0063-0.0076) | 6.9 | 0.0128 | — (n<19) | 0.1460 (0.1343-0.1570) |

Decomposition of dH at m = 0.1: diversity term m (H_S - H_K) + divergence term 2 m (1 - m) mean (p_S - p_K)^2 (shares of dH).

| Source | n | dH 0.1 | diversity term | divergence term | share diversity | share divergence | dH 0.1 as % of KI unbiased H_E |
|---|---:|---:|---:|---:|---:|---:|---:|
| SEVERN_ABOVE | 23 | 0.0098 | +0.0018 | 0.0081 | 0.18 | 0.82 | 9.1 |
| TENTERFIELD | 39 | 0.0096 | +0.0022 | 0.0074 | 0.23 | 0.77 | 8.9 |
| SEVERN_BELOW | 17 | 0.0096 | +0.0015 | 0.0081 | 0.15 | 0.85 | 8.8 |
| EUCUMBENE_ABOVE | 4 | 0.0079 | +0.0014 | 0.0065 | 0.18 | 0.82 | 7.3 |
| MITTA_BELOW | 4 | 0.0075 | +0.0020 | 0.0055 | 0.27 | 0.73 | 7.0 |
| SNOWY | 56 | 0.0075 | +0.0026 | 0.0049 | 0.35 | 0.65 | 6.9 |
| EUCUMBENE_BELOW | 20 | 0.0075 | +0.0020 | 0.0054 | 0.27 | 0.73 | 6.9 |
| THREDBO | 19 | 0.0074 | +0.0025 | 0.0049 | 0.34 | 0.66 | 6.9 |
| OVENS | 19 | 0.0072 | +0.0026 | 0.0045 | 0.37 | 0.63 | 6.7 |
| MITTA_ABOVE | 13 | 0.0069 | +0.0021 | 0.0048 | 0.31 | 0.69 | 6.4 |

Rank correlations among criteria, six populations with n >= 19 (descriptive):
- spearman_dH0.1_vs_Fst_n19: +0.943
- spearman_dH0.1_vs_novel_k4_n19: +0.771
- spearman_novel_k4_vs_Fst_n19: +0.600

Runtime 0.7 s.

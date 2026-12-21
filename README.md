# Drifting alone: genome-wide diversity in the isolated, introduced Kangaroo Island platypus

Code and data for:

> Bino, G., Hawke, T., Baring, R. & Gongora, J. **Drifting alone: genome-wide diversity in the
> isolated, introduced Kangaroo Island platypus (*Ornithorhynchus anatinus*)**. *Conservation
> Genetics* (in revision).

Repository: <https://github.com/PlatypusConservation/KI-platypus>
Archive and DOI: Zenodo, concept DOI `10.5281/zenodo.23052692` (see **How to cite**).
Corresponding author: Gilad Bino, <gilad.bino@unsw.edu.au>, Centre for Ecosystem Science, UNSW Sydney.

This is **version 2.0.0**, the code and data for the revised manuscript. Section 7 lists what changed
from version 1.0.0.

---

## 1. What the study is

The platypus (*Ornithorhynchus anatinus*) is endemic to eastern Australia. The Kangaroo Island (KI)
population in South Australia is the species' only population outside its native range. It was founded
by 19 animals released into the Rocky and Breakneck Rivers: three from Wynyard, Tasmania, in 1928,
and 16 from Healesville, Victoria, in 1941 and 1946. It descends mainly from the Victorian animals,
and has been closed since.

We genotyped eight KI platypuses captured in the Rocky River in May 2021 with DArTseq (order
DPla24-9425) and analysed them with the 214 published mainland samples of Mijangos et al. (2022)
(order DPla19-4171), from the Murray–Darling Basin and the Snowy River system. Both DArT orders were
called together in a single pipeline run, and filtering was applied once, to the joint matrix, so no
locus removal treats KI and mainland samples differently.

The analysis dataset is **3,453 biallelic SNPs, each polymorphic across the 222 individuals and
scored in all of them with no missing genotypes**. Every locus assigned to a sex chromosome is
excluded: 3,408 loci sit on autosome-anchored scaffolds, 33 on unplaced scaffolds and 12 on scaffolds
the scaffold-to-chromosome lookup could not anchor. The Snowy River was sampled in both DArT orders.
The 20 loci whose allele counts differed between the two Snowy River samples were removed as
sequencing-order artefacts. On this set KI has the lowest expected heterozygosity of the eleven
populations (H_E = 0.1080, 84.5% of the mainland mean), the lowest rarefied allelic richness of the
nine populations standardisable to 16 gene copies, 23.5% fewer polymorphic loci than the mean of the
eight mainland populations with n > 8 at a matched sample size of eight, and pairwise F_ST of
0.137–0.255 (mean 0.182) against every mainland population, least against the Victorian Ovens.

---

## 2. What is in this deposit

```
.
├── README.md        this file
├── LICENSE          MIT, for the code
├── CITATION.cff     citation metadata
├── .zenodo.json     Zenodo metadata
├── code/            the analysis pipeline, the source ranking, the R check, the figure scripts
├── data/            the filtered genotype matrix and the analysis tables
├── results/         every statistic the manuscript reports
└── figures/         the six figures, PNG and PDF
```

The main statistics can be recomputed from `data/` alone (section 4.2). The filter cascade and the
sensitivity checks need the raw report, which is not distributed (sections 3 and 4.3).

### 2.1 `data/`

| File | Rows | Columns | What it is |
|---|---:|---:|---|
| `genotypes_filtered_3453x222.csv` | 3,453 | 223 | **The analysis dataset.** Alternate-allele dosages (0 = reference homozygote, 1 = heterozygote, 2 = alternate homozygote) for the 3,453 retained loci in all 222 individuals. Column 1 is `AlleleID`; columns 2–215 are the 214 mainland identifiers, and columns 216–223 are the eight KI animals (`KI7`, `KI8`, `KI1`–`KI6`). No missing values. |
| `loci_filtered_3453.csv` | 3,453 | 31 | Per-locus metadata: CloneID, SNP, scaffold and position, chromosome assignment, DArT reproducibility and alignment statistics, each filter's pass flag (including the sequencing-order screen), and allele frequencies in the joint panel, in KI and on the mainland. `sexlinked_data_driven_flag` marks the eight loci that trip a data-driven male/female heterozygosity test; they are reported and kept. |
| `samples_analysed_222.csv` | 222 | 7 | Identifier, DArT order, identifier as spelled in the report, genotype-column index in the report, population, river region, field-recorded sex. |
| `ki_individuals_metadata.csv` | 8 | 8 | KI1–KI8: sex and age class at capture, capture month, river and protected area. |
| `diversity_by_population.csv` | 11 | 18 | Manuscript **Table 1**: H_O, unbiased H_E, F_IS with jackknife SE and bootstrap CI, polymorphic loci, rarefied allelic richness at g = 16, mean folded MAF. |
| `diversity_by_individual.csv` | 222 | 18 | Manuscript **Table 2** and Table S6: individual H_O and the Yang et al. (2010) inbreeding estimators in two reference frames, with bootstrap CIs. |
| `data_dictionary.csv` | 125 | 4 | Definition and units for every column of every data and result table. |

### 2.2 `results/`

| File | What it is |
|---|---|
| `RESULTS_SUMMARY.md` | The pipeline's numbers file, in 14 sections, with the 22 assertions. |
| `sensitivity_checks.json`, `SENSITIVITY_CHECKS.md` | Table S9 and the checks behind it: the sequencing-order checks, KING-robust kinship and simulated relationship ranges for the KI pairs, two-stage intervals for the KI ratios and F_IS, the spectrum against eight mainland populations, the ratios with relatives removed, call-rate sensitivity of the ratios, and the expected-retention arithmetic. The 150 non-KI animals of the 2024 order appear in aggregate only. |
| `fst_pairwise.csv`, `fst_matrix.csv`, `fst_pairwise_ci.json` | Manuscript **Table 3** and Table S8: Weir & Cockerham F_ST for all 55 pairs, with bootstrap 95% CIs, Nei G_ST, Hedrick G″_ST. |
| `pca_scores.csv`, `pca_eigen.json` | Figure 2: PC1–PC6 scores and variance explained. |
| `kinship_pairs.csv`, `kinship_summary.json` | Table S7 and Figure S1: Yang et al. (2010) relatedness and the mainland null. The KING-robust values in Table S7 are in `sensitivity_checks.json`. |
| `source_ranking.csv`, `source_ranking.json`, `SOURCE_RANKING.md` | Manuscript **Table 5**: each mainland population as a reinforcement source (alleles absent from KI in four source animals; gain in KI heterozygosity at 10% and 20% migrants; F_ST with KI; rank stability). |
| `rarefaction.json`, `polymorphism_matched_n.json`, `allelic_richness.json` | Table 4 and Figure S2: diversity at n = 5, 8, 10, 15 and 20, and rarefied allelic richness. |
| `sfs.json` | Figure 4: folded site-frequency spectra at matched n = 8. |
| `filter_cascade.json` | Table S2: the filter cascade and its sensitivities (Hardy–Weinberg form, unanchored scaffolds, call rate), and the sequencing-order screen with the AlleleIDs of the 20 loci it removed. |
| `scaffold_chrom_crosswalk.csv` | Table S3: the scaffold-to-chromosome lookup. |
| `maf_sensitivity.json` | Table S4: minor-allele-frequency and minor-allele-count thresholds. |
| `locus_class_recovery.json` | Table S5: locus classes in the input panel and in the final set. |
| `validation_R.txt`, `validation_R.csv` | The recomputation in R (12 checks; section 4.4). |
| `TableS_old_vs_new.csv`, `old_vs_new_ratios.json`, `oldnew_locus_bias.json` | Comparison with the analysis of the first submission. Kept for transparency; the revised manuscript no longer reports it. |
| `joint_summary.json`, `assertions.json` | The whole run in one object, and the 22 assertions. |

### 2.3 `figures/`

| File stem | Figure |
|---|---|
| `Figure_1_study_area` | Study area: founder sources, the KI population and the mainland populations; the Rocky River with the four capture sites. |
| `Figure_2_PCA` | PCA, PC1 × PC2 and PC2 × PC3, with 95% ellipses. |
| `Figure_3_diversity_individual` | Population and individual H_O; individual F_UNI in the mainland frame. |
| `Figure_4_SFS_matched_n` | Folded site-frequency spectra at matched n = 8. |
| `Figure_S1_kinship` | KI pairwise relatedness against the mainland null, with the simulated ranges for first-degree and half-sib pairs. |
| `Figure_S2_rarefaction` | Rarefaction of mainland diversity to the KI sample size. |

### 2.4 `code/`

| File | What it does |
|---|---|
| `ki_coprocessed_joint.py` | The analysis pipeline. Runs from the raw co-processed DArT report and writes the result tables; 22 assertions must pass. Seed 42. |
| `sensitivity_checks.py` | The checks behind Table S9, the KING-robust kinship and the two-stage intervals, from the raw report and the pipeline output. Seed 42. |
| `make_deposit_data.py` | Builds `data/` and `results/` from the pipeline output, reconstructing the genotype matrix from the report and checking it against the pipeline's own values. |
| `source_ranking.py` | The source ranking (Table 5), from `data/` and `results/fst_pairwise.csv`. Seed 42. |
| `reproduce_from_deposit.py` | Recomputes the main statistics from `data/genotypes_filtered_3453x222.csv` and checks them against `data/` and `results/`. Needs nothing outside this deposit. |
| `validate_in_R.R` | Recomputes H_O, H_E, F_IS, pairwise F_ST, A_r, polymorphic loci and the principal components with hierfstat, adegenet, StAMPP and base R, and compares them with the Python output. |
| `build_figures.py` | Figures 2, 3, 4, S1 and S2 from the pipeline output. |
| `build_fig1_v2.py` | Figure 1; needs GIS layers that are not distributed (section 3). |
| `requirements.txt` | Package versions used. |

---

## 3. Data provenance and permissions

**What is here is ours to release.** The eight KI genotypes (DArT order DPla24-9425) are ours, and
every table in `data/` and `results/` is a product of this analysis.

**What is deliberately not here.**

1. **The full co-processed DArT report** (`Report_DPla24-9425_1_moreOrders_SNP_mapping_2.csv`,
   22,054 loci × 376 samples). Of its 376 samples, 218 belong to Mijangos et al. (2022) and 150 are
   non-KI animals of order DPla24-9425 sequenced for other studies. Redistributing them needs the data
   owners' permission. The report is available from the corresponding author subject to that
   permission. The mainland genotypes are public in their own archive (Zenodo,
   `10.5281/zenodo.7039778`); please cite Mijangos et al. (2022) for them.
2. **Raw DArTseq reads**, for the same reason.
3. **The inputs of the sequencing-order screen and checks**: the list of report columns of the 34
   DPla24-9425 Snowy River animals (`order_control_snowy2024.csv`), the rivers of the 150 non-KI
   DPla24-9425 animals (`order2024_nonKI_rivers.csv`) and the DArT targets files with per-sample read
   counts. These animals belong to other studies and are used in aggregate only. The 20 loci the
   screen removed are listed in `results/filter_cascade.json`.
4. **Per-individual capture coordinates.** The platypus is listed Endangered in South Australia. All
   eight animals were captured in the Rocky River, Flinders Chase National Park, in May 2021; the
   individual-to-site assignment is not released.
5. **The GIS layers behind Figure 1**, which are third-party or site-sensitive. Figure 1 is supplied
   as PNG and PDF.

Animal ethics and permits: Flinders University Animal Welfare Committee approval AEC BIOL4071-3;
Ministerial Exemption ME9903147 (Primary Industries and Resources South Australia); permit U27033-1
to undertake scientific research in Flinders Chase National Park (South Australian Department for
Environment and Water). All individuals were released at their site of capture.

---

## 4. How to reproduce the results

### 4.1 Environment

| | Version |
|---|---|
| Python | 3.12.8 |
| numpy | 2.1.3 |
| pandas | 2.2.3 |
| matplotlib | 3.10.5 (figures only) |
| R (validation only) | 4.5.2, with hierfstat 0.5-11, adegenet 2.1.11, StAMPP 1.6.3, jsonlite |

The Python code needs no scipy or scikit-learn: the chi-square tail, the Kolmogorov–Smirnov test,
Mann–Whitney U and the binomial coefficients are implemented from `math` and `numpy`. Every random
step uses seed 42.

```bash
python -m venv venv
source venv/bin/activate            # Windows PowerShell: .\venv\Scripts\Activate.ps1
pip install -r code/requirements.txt
```

### 4.2 From this deposit alone (recommended)

```bash
python code/reproduce_from_deposit.py
python code/source_ranking.py        # rewrites results/source_ranking.* from data/
Rscript code/validate_in_R.R         # optional; writes results/validation_R.*
```

`reproduce_from_deposit.py` checks the matrix (3,453 loci × 222 individuals, no missing values),
then recomputes per-population H_O, unbiased H_E, F_IS, polymorphic loci, A_r(16) and mean folded MAF,
individual H_O, pairwise F_ST, the PCA and the KI folded spectrum, and compares each with the
deposited tables. It ends with:

```
all checks passed: the deposited result tables are reproduced from the deposited genotype matrix
```

### 4.3 From the raw report

This also reproduces the filter cascade. It needs the files listed in section 3 (on request), plus
the Mijangos et al. (2022) metadata files (`ID_Pop_Platypus.csv`, `new_pop_assignments.csv`,
`new_pop_assignments_regions.csv`, `chrom_platypus.csv`) and their report
`Report_DPla19-4171_SNP_mapping_2.csv`, which the pipeline uses only for the scaffold-to-chromosome
lookup and the comparison with the first submission. Set their locations with environment
variables, or place them in `raw/` beside `code/`:

| Variable | Default |
|---|---|
| `KI_DART_REPORT` | `raw/Report_DPla24-9425_1_moreOrders_SNP_mapping_2.csv` |
| `KI_MIJANGOS` | `raw/mijangos_data/` |
| `KI_SUBMITTED` | `raw/submitted/` (outputs of the first submission, for the comparison files) |
| `KI_ORDER_CONTROL` | `raw/order_control_snowy2024.csv` (columns `col_index`, `order`, `id_report`, `river`) |
| `KI_ORDER2024_RIVERS` | `raw/order2024_nonKI_rivers.csv` (same columns; `sensitivity_checks.py` only) |
| `KI_DART_TARGETS` | `raw/targets/`, holding `DPla19-4171/` and `DPla24-9425/` (`sensitivity_checks.py` only) |
| `KI_OUT` | `rerun/` (pipeline output) |

```bash
python code/ki_coprocessed_joint.py      # writes rerun/
python code/sensitivity_checks.py        # writes rerun/sensitivity_checks.*
python code/make_deposit_data.py         # rebuilds data/ and results/ from rerun/
python code/build_figures.py             # Figures 2, 3, 4, S1, S2 into figures/
```

`KI_DROP_ORDER=0` skips the sequencing-order screen and gives 3,473 loci. With `KI_DROP_MONO=0` as
well, loci with no variation across the 222 individuals are kept, as in version 1.0.0 (4,002 loci).

### 4.4 Checks run for this version

- The pipeline in `code/` was rerun from the raw report and reproduced every number used to build
  this deposit exactly; only run time and file provenance differ.
- `sensitivity_checks.py` was rerun and reproduced every number in `sensitivity_checks.json`; its
  17 reproduction checks pass.
- `reproduce_from_deposit.py` passes on this deposit.
- `validate_in_R.R` passes 12 of 12 checks; the largest difference from the Python output is below
  10⁻¹⁰.
- `build_figures.py` regenerates the PNG files of Figures 2, 3, 4, S1 and S2 byte for byte.
- `KI_DROP_ORDER=0` gives the 3,473-locus set, and adding `KI_DROP_MONO=0` gives the 4,002-locus set.

### 4.5 Which file each manuscript item comes from

| Manuscript item | File |
|---|---|
| Table 1 | `data/diversity_by_population.csv` |
| Table 2 | `data/diversity_by_individual.csv`, `data/ki_individuals_metadata.csv` |
| Table 3 | `results/fst_pairwise.csv` |
| Table 4 | `results/rarefaction.json` |
| Table 5 | `results/source_ranking.csv` |
| Table S1 | Ahrens et al. (2025), external benchmark; not computed here |
| Table S2 | `results/filter_cascade.json` |
| Table S3 | `results/scaffold_chrom_crosswalk.csv` |
| Table S4 | `results/maf_sensitivity.json` |
| Table S5 | `results/locus_class_recovery.json` |
| Table S6 | `data/diversity_by_individual.csv` |
| Table S7 | `results/kinship_pairs.csv`, `results/kinship_summary.json`; KING-robust values in `results/sensitivity_checks.json` |
| Table S8 | `results/fst_matrix.csv` |
| Table S9 | `results/sensitivity_checks.json` |
| Intervals for the KI H_E and H_O ratios, the polymorphism deficit and KI F_IS | `results/sensitivity_checks.json` |
| Figures 1–4, S1, S2 | `figures/` |

---

## 5. How to cite

**Cite the paper** for the findings:

> Bino, G., Hawke, T., Baring, R. & Gongora, J. Drifting alone: genome-wide diversity in the
> isolated, introduced Kangaroo Island platypus (*Ornithorhynchus anatinus*). *Conservation
> Genetics* (in revision).

**Cite this deposit** for the code and data:

> Bino, G., Hawke, T., Baring, R. & Gongora, J. (2026). *Code and data for "Drifting alone:
> genome-wide diversity in the isolated, introduced Kangaroo Island platypus (Ornithorhynchus
> anatinus)"* (v2.0.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.23052692

**Also cite the mainland dataset**, which is not ours:

> Mijangos, J.L., Gruber, B., Berry, O., Pacioni, C. & Georges, A. (2022). Data and code for
> "Contrasting genetic diversity and structure in the platypus across its range". Zenodo.
> https://doi.org/10.5281/zenodo.7039778

---

## 6. Licence

**Code** (everything in `code/`) is released under the **MIT Licence**; see `LICENSE`.
**Data, result tables and figures** (`data/`, `results/`, `figures/`) are released under **CC0 1.0
Universal**. These terms do not extend to the Mijangos et al. (2022) genotypes or to the GIS layers
behind Figure 1.

---

## 7. Changes from version 1.0.0

1. Loci with no variation across the 222 individuals are removed after the one-SNP-per-CloneID step:
   4,002 → 3,473 loci. Heterozygosities rise by the factor 4,002/3,473; ratios, F_IS, F_ST, the PCA,
   individual inbreeding, relatedness and the spectra are unchanged.
2. The call-rate sensitivity counts now treat missing genotypes as missing. In version 1.0.0 they were
   counted as alleles, which inflated the polymorphic-locus counts reported for call rates below 1.0.
3. New: the source ranking (`source_ranking.py`, Table 5) and the recomputation in R
   (`validate_in_R.R`).
4. Figures: Figure 2 without marginal strips; Figure 3 with directly labelled reference lines; the
   former Figure S3 is removed, and the supplementary figures are renumbered (relatedness is now S1,
   rarefaction S2).
5. Paths are set by environment variables, and the output files record input file names, not paths.
6. Sequencing-order screen: the Snowy River was sampled in both DArT orders (56 animals in
   DPla19-4171, 34 in DPla24-9425). Loci whose allele counts differ between the two Snowy River
   samples (2 × 2 chi-square, Bonferroni over the loci tested) are removed: 3,473 → 3,453 loci.
7. Matched-sample comparisons (polymorphic loci at n = 8, the spectra, rarefaction) use all eight
   mainland populations with n > 8, in place of the six with n ≥ 19.
8. New: `sensitivity_checks.py` and its output (Table S9, KING-robust kinship, two-stage intervals).
   Figure S1 shows the simulated ranges for first-degree and half-sib pairs in place of the nominal
   0.125 threshold.

---

## 8. References for the methods

El Mousadik, A. & Petit, R.J. (1996) *Theoretical and Applied Genetics* 92, 832–839.
Goudet, J. & Jombart, T. (2022) hierfstat, R package 0.5-11.
Jombart, T. (2008) *Bioinformatics* 24, 1403–1405.
Kilian, A. et al. (2012) *Methods in Molecular Biology* 888, 67–89.
Mijangos, J.L., Gruber, B., Berry, O., Pacioni, C. & Georges, A. (2022) *Molecular Ecology* 31, 5406–5425.
Nei, M. (1987) *Molecular Evolutionary Genetics*. Columbia University Press.
Patterson, N., Price, A.L. & Reich, D. (2006) *PLoS Genetics* 2, e190.
Pembleton, L.W., Cogan, N.O.I. & Forster, J.W. (2013) *Molecular Ecology Resources* 13, 946–952.
Weir, B.S. & Cockerham, C.C. (1984) *Evolution* 38, 1358–1370.
Yang, J. et al. (2010) *Nature Genetics* 42, 565–569.
Zhou, Y. et al. (2021) *Nature* 592, 756–762.

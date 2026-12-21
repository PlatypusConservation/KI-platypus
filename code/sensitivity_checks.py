#!/usr/bin/env python3
"""
sensitivity_checks.py  (version 2.0.0)

Checks on the 3,453-locus analysis of ki_coprocessed_joint.py (sequencing-order screen applied).
They supply Table S9, the KING-robust kinship values in Table S7, and the two-stage intervals,
spectrum comparisons, pruned-sample ratios, call-rate ratios and retention arithmetic reported in
the manuscript. Run after ki_coprocessed_joint.py.

  O1-O4  Sequencing-order checks: the animal genotyped in both orders; Snowy, Severn and Eucumbene
         by order (Severn and Eucumbene were not used by the screen); per-sample call rate and read
         depth by order; the 2024-order Snowy River animals projected into the PCA.
  A      Relatedness: KING-robust kinship and IBS0 (Manichaikul et al. 2010) for the 28 KI pairs;
         simulation calibration of the own-frame relatedness (Yang et al. 2010) for unrelated,
         half-sib, full-sib and parent-offspring pairs in eight-animal samples drawn from KI allele
         frequencies; family-wise p for the largest pair; dispersion of the 28 values.
  B      KI F_IS: exact Hardy-Weinberg screen within KI; two-stage interval (animals, then scaffold
         blocks); delete-one-animal jackknife combined with a scaffold-block bootstrap.
  C      Two-stage intervals for the KI H_E share of the mainland mean and of the Ovens, the H_O
         shares, and the matched n = 8 polymorphism deficit (all eight mainland populations n > 8).
  D      Folded spectrum against all eight populations with n > 8 at n = 8: mode and class-wise.
  E      Relatives pruned: one animal of each close pair removed; ratios recomputed at matched n.
  F      Mainland frame scored leave-one-population-out (F_HOM, F_UNI).
  G      Call-rate sensitivity on ratios (0.99, 0.95), with missing genotypes handled per locus.
  H      Expected-retention arithmetic: implied harmonic-mean Ne for the observed ratios.
  I      (A_r - 1) deficit.
  J      KI loci heterozygous in all eight animals: headline statistics with and without them.

Inputs, not distributed (README section 3): the co-processed DArT report ($KI_DART_REPORT); the
         DArT targets files with per-sample read counts ($KI_DART_TARGETS, a folder holding
         DPla19-4171/ and DPla24-9425/); the report columns of the 34 DPla24-9425 Snowy River
         animals ($KI_ORDER_CONTROL); the rivers of the 150 non-KI DPla24-9425 animals
         ($KI_ORDER2024_RIVERS).
         From the pipeline ($KI_OUT): samples_used, loci_final, filter_cascade, diversity_by_population,
         diversity_by_individual, kinship_summary, pca_scores, sfs, rarefaction, fst_pairwise,
         callrate_sensitivity_loci.
         If present, data/genotypes_filtered_3453x222.csv is checked against the report.
Outputs: $KI_OUT/sensitivity_checks.json and $KI_OUT/SENSITIVITY_CHECKS.md
Only aggregate statistics are written for the 150 non-KI animals of the 2024 order; no identifier
and no individual genotype of those animals is written. Seed 42. Python 3 with numpy and pandas only.
"""
import os, csv, json, math, itertools, time
import numpy as np
import pandas as pd

T0 = time.time()
SEED, NBOOT, NSIM = 42, 1000, 1000
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAW  = os.environ.get('KI_RAW', os.path.join(ROOT, 'raw'))
OUT  = os.environ.get('KI_OUT', os.path.join(ROOT, 'rerun'))
DATA = os.environ.get('KI_DEPOSIT_DATA', os.path.join(ROOT, 'data'))
REP  = os.environ.get('KI_DART_REPORT', os.path.join(RAW, 'Report_DPla24-9425_1_moreOrders_SNP_mapping_2.csv'))
TGTD = os.environ.get('KI_DART_TARGETS', os.path.join(RAW, 'targets'))
TGT19 = [os.path.join(TGTD, 'DPla19-4171', f) for f in
         ('targets_CD2CMANXX_3.csv', 'targets_CD2PLANXX_6.csv', 'targets_CD2PLANXX_7.csv')]
TGT24 = [os.path.join(TGTD, 'DPla24-9425', 'targets_223CHNLT1_1.csv')]
ORDER_CTRL = os.environ.get('KI_ORDER_CONTROL', os.path.join(RAW, 'order_control_snowy2024.csv'))
RIVERS24 = os.environ.get('KI_ORDER2024_RIVERS', os.path.join(RAW, 'order2024_nonKI_rivers.csv'))
RES, CHECKS = {}, []


def check(name, ok, got, want):
    CHECKS.append(dict(name=name, ok=bool(ok), got=got, want=want))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {got} (expected {want})")
    assert ok, name


def J(f):
    return json.load(open(os.path.join(OUT, f), encoding='utf-8'))


# ------------------------------------------------------------------ estimators (from the pipeline)
def locus_stats(d8):
    n = d8.shape[1]; d = d8.astype(np.float64); alt = d.sum(1)
    p = alt / (2.0 * n); q = 1.0 - p
    Ho = (d8 == 1).sum(1) / float(n)
    He_unb = (2.0 * n / (2.0 * n - 1.0)) * 2.0 * p * q
    b = (n / (n - 1.0)) * (p * q - ((2.0 * n - 1.0) / (4.0 * n)) * Ho)
    return dict(n=n, p=p, Ho=Ho, He_unb=He_unb, b=b, c=Ho / 2.0, alt=np.rint(alt).astype(np.int64))


def fis_wc(b, c, w=None):
    w = np.ones_like(b) if w is None else w
    return float(np.sum(w * b) / np.sum(w * (b + c)))


def kinship_matrix(d8, p_ref):
    use = (p_ref > 0) & (p_ref < 1); p = p_ref[use]
    Z = (d8[use].astype(np.float64) - 2.0 * p[:, None]) / np.sqrt(2.0 * p * (1.0 - p))[:, None]
    return (Z.T @ Z) / float(use.sum())


def individual_F(d8, p_ref, n_ref):
    use = (p_ref > 0) & (p_ref < 1); p = p_ref[use]; g = d8[use].astype(np.float64)
    L = int(use.sum()); twopq = 2.0 * p * (1.0 - p)
    corr = (2.0 * n_ref / (2.0 * n_ref - 1.0)) if n_ref > 1 else 1.0
    E_hom = float(np.sum(1.0 - twopq * corr))
    F_hom = ((g != 1).sum(0) - E_hom) / (L - E_hom)
    F_uni = ((g * g - (1.0 + 2.0 * p)[:, None] * g + 2.0 * (p * p)[:, None]) / twopq[:, None]).mean(0)
    return F_hom, F_uni, L


def allelic_richness(alt, twoN, g):
    lg = np.array([math.lgamma(k + 1) for k in range(twoN + 1)])
    lC = lambda N, k: lg[N] - lg[k] - lg[np.maximum(N - k, 0)]
    nref = twoN - alt
    r_alt = np.where(nref >= g, np.exp(lC(nref, g) - lC(twoN, g)), 0.0)
    r_ref = np.where(alt >= g, np.exp(lC(alt, g) - lC(twoN, g)), 0.0)
    return float(((1.0 - r_alt) + (1.0 - r_ref)).mean())


def king(d8):
    """KING-robust kinship (Manichaikul et al. 2010) for every pair of columns; no missing data.
       homogeneous-population form: (N_AaAa - 2 N_AA,aa) / (N_Aa(i) + N_Aa(j));
       between-family form: (N_AaAa - 2 N_AA,aa) / (2 N_min) + 1/2 - (N_Aa(i) + N_Aa(j)) / (4 N_min)."""
    het = (d8 == 1).astype(np.float64); h0 = (d8 == 0).astype(np.float64); h2 = (d8 == 2).astype(np.float64)
    hh = het.T @ het; ibs0 = h0.T @ h2 + h2.T @ h0; nh = het.sum(0)
    si, sj = np.meshgrid(nh, nh, indexing='ij')
    homog = (hh - 2.0 * ibs0) / (si + sj)
    nmin = np.minimum(si, sj)
    between = (hh - 2.0 * ibs0) / (2.0 * nmin) + 0.5 - (si + sj) / (4.0 * nmin)
    return homog, between, ibs0 / d8.shape[0]


def king_degree(k):
    return ('duplicate' if k > 0.354 else 'first' if k > 0.177 else 'second' if k > 0.0884
            else 'third' if k > 0.0442 else 'unrelated')


def ms_stats(sub):
    """Missing-aware per-locus statistics: sub is loci x n int8 with -1 = missing."""
    sc = sub >= 0; n = sc.sum(1).astype(float)
    alt = np.where(sc, sub, 0).sum(1).astype(float)
    p = np.where(n > 0, alt / (2 * np.maximum(n, 1)), np.nan)
    Ho = np.where(n > 0, ((sub == 1) & sc).sum(1) / np.maximum(n, 1), np.nan)
    He = np.where(n > 1, (2 * n / (2 * n - 1)) * 2 * p * (1 - p), np.nan)
    return dict(n=n, p=p, Ho=Ho, He=He, alt=alt)


def fis_wc_ms(sub):
    """WC F_IS on loci with no missing genotype in the group."""
    ok = (sub >= 0).all(1); s = locus_stats(sub[ok]); return fis_wc(s['b'], s['c']), int(ok.sum())


def fst_wc_arrays(n1, p1, h1, n2, p2, h2):
    """Weir & Cockerham theta for two samples, per-locus sample sizes (arrays); ratio of sums."""
    r = 2.0; nbar = (n1 + n2) / r
    nc = (r * nbar - (n1 * n1 + n2 * n2) / (r * nbar)) / (r - 1.0)
    pbar = (n1 * p1 + n2 * p2) / (n1 + n2)
    s2 = (n1 * (p1 - pbar) ** 2 + n2 * (p2 - pbar) ** 2) / ((r - 1.0) * nbar)
    hbar = (n1 * h1 + n2 * h2) / (n1 + n2)
    core = pbar * (1.0 - pbar) - ((r - 1.0) / r) * s2
    a = (nbar / nc) * (s2 - (1.0 / (nbar - 1.0)) * (core - hbar / 4.0))
    b = (nbar / (nbar - 1.0)) * (core - ((2.0 * nbar - 1.0) / (4.0 * nbar)) * hbar)
    c = hbar / 2.0
    ok = np.isfinite(a) & np.isfinite(b)
    return float(a[ok].sum() / (a[ok] + b[ok] + c[ok]).sum())


def hwe_exact(nhet, nhom1, nhom2):
    """Exact Hardy-Weinberg test (Wigginton et al. 2005): two-sided p and one-sided p for excess."""
    homc, homr = max(nhom1, nhom2), min(nhom1, nhom2)
    rare = 2 * homr + nhet; N = nhet + homc + homr
    if rare == 0:
        return 1.0, 1.0
    probs = np.zeros(rare + 1)
    mid = rare * (2 * N - rare) // (2 * N)
    if (mid % 2) != (rare % 2):
        mid += 1
    probs[mid] = 1.0
    cr, cc = (rare - mid) // 2, N - mid - (rare - mid) // 2
    h = mid
    while h >= 2:
        probs[h - 2] = probs[h] * h * (h - 1) / (4.0 * (cr + 1) * (cc + 1)); cr += 1; cc += 1; h -= 2
    cr, cc = (rare - mid) // 2, N - mid - (rare - mid) // 2
    h = mid
    while h <= rare - 2:
        probs[h + 2] = probs[h] * 4.0 * cr * cc / ((h + 2.0) * (h + 1.0)); cr -= 1; cc -= 1; h += 2
    probs /= probs.sum()
    return float(min(1.0, probs[probs <= probs[nhet] * (1 + 1e-9)].sum())), float(probs[nhet:].sum())


def q(v, lo=2.5, hi=97.5):
    return [float(np.percentile(v, lo)), float(np.percentile(v, hi))]


# ============================================================ load
print('loading the co-processed report ...')
DOSE = {'0': 0, '1': 2, '2': 1}
with open(REP, newline='', encoding='utf-8', errors='replace') as fh:
    rdr = csv.reader(fh); head = [next(rdr) for _ in range(7)]
    rows = [x for x in rdr if len(x) > 1]
ids = [s.strip() for s in head[6][26:]]
G = np.array([[DOSE.get(v.strip(), -1) for v in x[26:]] for x in rows], dtype=np.int8)
allele = [x[0] for x in rows]
SU = pd.read_csv(os.path.join(OUT, 'samples_used.csv'))
LF = pd.read_csv(os.path.join(OUT, 'loci_final.csv'), low_memory=False)
check('report_sample_order', list(SU.id_report) == ids, len(ids), 376)
check('report_locus_order', list(LF.AlleleID) == allele, len(allele), 22054)
FIN = np.where(LF.retained.values == 1)[0]
FC = J('filter_cascade.json')
ORD_RM = np.where(LF.AlleleID.isin(FC['order_screen']['removed_alleleids']).values)[0]
check('final_and_order_loci', (len(FIN), len(ORD_RM)) == (3453, 20), (len(FIN), len(ORD_RM)), (3453, 20))
INC = SU.index[SU.included == 1].to_numpy()
X = G[np.ix_(FIN, INC)].astype(np.int8)
check('matrix_complete', X.shape == (3453, 222) and int((X < 0).sum()) == 0, X.shape, (3453, 222))
_GMP = os.path.join(DATA, 'genotypes_filtered_3453x222.csv')
if os.path.exists(_GMP):
    GM = pd.read_csv(_GMP)
    check('matrix_equals_report_subset', np.array_equal(GM.drop(columns='AlleleID').to_numpy(np.int8), X) and
          list(GM.AlleleID) == list(LF.AlleleID.values[FIN]), X.shape, (3453, 222))
POP = SU.population.values[INC]
POPS = ['KI', 'EUCUMBENE_ABOVE', 'EUCUMBENE_BELOW', 'MITTA_ABOVE', 'MITTA_BELOW', 'OVENS',
        'SEVERN_ABOVE', 'SEVERN_BELOW', 'SNOWY', 'TENTERFIELD', 'THREDBO']
PC = {p: np.where(POP == p)[0] for p in POPS}
KI = PC['KI']; MAIN = np.where(POP != 'KI')[0]
MATCH = [p for p in POPS if p != 'KI' and len(PC[p]) > 8]
check('match_pops_8', len(MATCH) == 8, MATCH, 'eight mainland populations with n > 8')
DIV = pd.read_csv(os.path.join(OUT, 'diversity_by_population.csv')).set_index('population')
IND = pd.read_csv(os.path.join(OUT, 'diversity_by_individual.csv'))
KS = J('kinship_summary.json')
ST = {p: locus_stats(X[:, PC[p]]) for p in POPS}
ST_MAIN = locus_stats(X[:, MAIN])
check('KI_He_reproduced', abs(ST['KI']['He_unb'].mean() - DIV.loc['KI', 'He_unbiased']) < 1e-12,
      round(float(ST['KI']['He_unb'].mean()), 6), round(float(DIV.loc['KI', 'He_unbiased']), 6))
KIN_KI = kinship_matrix(X[:, KI], ST['KI']['p'])
check('KI_kinship_reproduced', np.allclose(np.round(KIN_KI, 5), np.array(KS['KI']['matrix']), atol=1e-5),
      'max |diff| %.1e' % np.abs(np.round(KIN_KI, 5) - np.array(KS['KI']['matrix'])).max(), '< 1e-5')
fh_m, fu_m, _ = individual_F(X, ST_MAIN['p'], len(MAIN))
check('mainland_frame_F_reproduced', np.allclose(fh_m, IND.F_hom_mainland.values) and
      np.allclose(fu_m, IND.F_uni_mainland.values), 'all 222', 'diversity_by_individual.csv')
He = {p: float(ST[p]['He_unb'].mean()) for p in POPS}
MAIN_POPS = [p for p in POPS if p != 'KI']
RIV = pd.read_csv(RIVERS24)
SN24 = pd.read_csv(ORDER_CTRL).col_index.values.astype(int)
riv_by_col = dict(zip(RIV.col_index, RIV.river.fillna('')))
check('nonKI_2024_animals_150', len(RIV) == 150 and set(SN24) <= set(RIV.col_index), len(RIV), 150)

# ============================================================ O1-O4  sequencing order
print('O  sequencing-order checks')
GF = G[FIN]                                   # 3,453 loci x 376 report columns
GO = G[ORD_RM]                                # the 20 order-screen loci
col = lambda oid, order: int(SU.index[(SU.id_report == oid) & (SU.order == order)][0])
E59 = col('E59', 'DPla19-4171')
rep_cands = [c for c in RIV.col_index if riv_by_col[c] == 'Snowy']
# the replicate: the 2024 Snowy animal with the lowest discordance to E59 (identified in exploration)
disc = {c: float((GF[:, E59] != GF[:, c])[(GF[:, E59] >= 0) & (GF[:, c] >= 0)].mean()) for c in rep_cands}
REPC = min(disc, key=disc.get)
x, y = GF[:, E59], GF[:, REPC]; ok = (x >= 0) & (y >= 0)
others = sorted(disc.values())[1:]
RES['O1_replicate'] = dict(
    note='one Snowy River female genotyped in both orders (2019 ID E59); 2024 ID not written',
    loci_both_called=int(ok.sum()), discordant=int((x[ok] != y[ok]).sum()),
    discordance_pct=float(100 * (x[ok] != y[ok]).mean()),
    crosstab={str(k): {str(kk): int(vv) for kk, vv in v.items()}
              for k, v in pd.crosstab(x[ok], y[ok]).to_dict().items()},
    Ho_2019=float((x[ok] == 1).mean()), Ho_2024=float((y[ok] == 1).mean()),
    next_lowest_discordance_pct_among_2024_snowy=float(100 * others[0]))
print(f"  replicate: {RES['O1_replicate']['discordant']} of {int(ok.sum())} discordant; next-lowest "
      f"pair {100*others[0]:.1f}%")

grp_cols = {
    'Snowy 2019 (screen control)': INC[PC['SNOWY']],
    'Snowy 2024 (screen control)': SN24,
    'Severn 2019 (above + below dam)': INC[np.r_[PC['SEVERN_ABOVE'], PC['SEVERN_BELOW']]],
    'Severn 2024 (not used by the screen)': np.array([c for c in RIV.col_index if riv_by_col[c] == 'Severn']),
    'Eucumbene 2019 (above + below dam)': INC[np.r_[PC['EUCUMBENE_ABOVE'], PC['EUCUMBENE_BELOW']]],
    'Eucumbene 2024 (not used by the screen)': np.array([c for c in RIV.col_index if riv_by_col[c] == 'Eucumbene']),
}
O2 = {}
for k, c in grp_cols.items():
    s = ms_stats(GF[:, c]); so = ms_stats(GO[:, c]); f, nl = fis_wc_ms(GF[:, c])
    O2[k] = dict(n=int(len(c)), missing_pct=float(100 * (GF[:, c] < 0).mean()),
                 He=float(np.nanmean(s['He'])), Ho=float(np.nanmean(s['Ho'])), Fis=f, Fis_loci=nl,
                 He_on_20_order_loci=float(np.nanmean(so['He'])), Ho_on_20_order_loci=float(np.nanmean(so['Ho'])))
    print(f"  {k:42s} n={len(c):3d} He {O2[k]['He']:.4f} Ho {O2[k]['Ho']:.4f} FIS {f:+.4f} | 20 order loci Ho "
          f"{O2[k]['Ho_on_20_order_loci']:.3f}")
s19, s24 = ms_stats(GF[:, grp_cols['Snowy 2019 (screen control)']]), ms_stats(GF[:, SN24])
O2['Snowy_mean_per_locus_Ho_difference_2024_minus_2019'] = float(np.nanmean(s24['Ho'] - s19['Ho']))
O2['Snowy_mean_per_locus_He_difference_2024_minus_2019'] = float(np.nanmean(s24['He'] - s19['He']))
# private alleles at equal n (34): alleles seen in one order's Snowy sample and not the other's
rng = np.random.default_rng(SEED)
def present(sub):
    sc = sub >= 0
    return (np.where(sc, sub, 0).sum(1) > 0), (np.where(sc, 2 - sub, 0).sum(1) > 0)
a24, r24 = present(GF[:, SN24]); p19, p24 = [], []
for _ in range(200):
    sub = rng.choice(grp_cols['Snowy 2019 (screen control)'], len(SN24), replace=False)
    a19, r19 = present(GF[:, sub])
    p19.append(int((a19 & ~a24).sum() + (r19 & ~r24).sum())); p24.append(int((a24 & ~a19).sum() + (r24 & ~r19).sum()))
O2['Snowy_private_alleles_equal_n34'] = dict(only_2019_mean=float(np.mean(p19)), only_2019_ci=q(p19),
                                             only_2024_mean=float(np.mean(p24)), only_2024_ci=q(p24))
# polymorphic loci and singletons by order at equal n (the KI comparison is made at n = 8)
def npoly_ms(sub):
    sc = sub >= 0; al = np.where(sc, sub, 0).sum(1); tot = 2 * sc.sum(1)
    mac = np.minimum(al, tot - al)
    return int(((al > 0) & (al < tot)).sum()), int((mac == 1).sum())
S19C = grp_cols['Snowy 2019 (screen control)']
for n_ in (8, 34):
    r24 = [npoly_ms(GF[:, rng.choice(SN24, n_, replace=False)]) for _ in range(500)] if n_ < len(SN24) \
        else [npoly_ms(GF[:, SN24])]
    r19 = [npoly_ms(GF[:, rng.choice(S19C, n_, replace=False)]) for _ in range(500)]
    a24_, a19_ = np.array(r24), np.array(r19)
    O2[f'Snowy_polymorphic_and_singletons_n{n_}'] = dict(
        poly_2024=float(a24_[:, 0].mean()), poly_2019=float(a19_[:, 0].mean()), poly_2019_ci=q(a19_[:, 0]),
        singletons_2024=float(a24_[:, 1].mean()), singletons_2019=float(a19_[:, 1].mean()),
        singletons_2019_ci=q(a19_[:, 1]), poly_diff_pct=float(100 * (a24_[:, 0].mean() / a19_[:, 0].mean() - 1)))
RES['O2_by_order'] = O2

# O3  call rate and read depth by order
crall = (G >= 0).mean(0); crfin = (GF >= 0).mean(0)
def tg(paths):
    return pd.concat([pd.read_csv(pth)[['genotype', 'ordernumber', 'tissue', 'tagcounttotal']] for pth in paths])
T = pd.concat([tg(TGT19), tg(TGT24)]).rename(columns={'genotype': 'id_report', 'ordernumber': 'order'})
T = T.groupby(['order', 'id_report'], as_index=False).agg(reads=('tagcounttotal', 'sum'))
M = SU.merge(T, on=['order', 'id_report'], how='left')
check('read_depth_found_for_all_376', int(M.reads.isna().sum()) == 0, int(M.reads.isna().sum()), 0)
grp = np.where(SU.order == 'DPla19-4171', np.where(SU.included == 1, '2019 order, mainland panel', '2019 order, excluded'),
               np.where(SU.population == 'KI', '2024 order, KI', '2024 order, other 150'))
O3 = {}
for g_ in ['2019 order, mainland panel', '2024 order, KI', '2024 order, other 150']:
    m = grp == g_
    O3[g_] = dict(n=int(m.sum()), callrate_all_loci_median=float(np.median(crall[m])),
                  callrate_all_loci_range=[float(crall[m].min()), float(crall[m].max())],
                  callrate_3453_median=float(np.median(crfin[m])),
                  reads_median=float(np.median(M.reads.values[m])),
                  reads_iqr=q(M.reads.values[m], 25, 75))
m = np.isin(np.arange(len(SU)), SN24)
O3['2024 order, Snowy 34'] = dict(n=int(m.sum()), callrate_all_loci_median=float(np.median(crall[m])),
                                  callrate_3453_median=float(np.median(crfin[m])),
                                  reads_median=float(np.median(M.reads.values[m])), reads_iqr=q(M.reads.values[m], 25, 75))
tis = pd.concat([tg(TGT19).assign(o='2019'), tg(TGT24).assign(o='2024')]).groupby('o').tissue.agg(
    lambda s: s.value_counts().to_dict())
O3['tissue_by_order'] = {k: {str(kk): int(vv) for kk, vv in v.items()} for k, v in tis.items()}
RES['O3_callrate_depth'] = O3
for k, v in O3.items():
    if 'n' in v:
        print(f"  {k:30s} n={v['n']:3d} call rate (all loci) {v['callrate_all_loci_median']:.3f} reads median {v['reads_median']:,.0f}")

# O4  PCA: the 34 Snowy 2024 animals projected into the 222-animal PCA, and a joint PCA
pj = locus_stats(X)['p']
sc_ = np.sqrt(2 * pj * (1 - pj)); sc_[sc_ == 0] = 1.0
Z = (X.T - 2 * pj) / sc_
U, S, Vt = np.linalg.svd(Z, full_matrices=False); scores = U * S
PCS = pd.read_csv(os.path.join(OUT, 'pca_scores.csv'))
for k in range(3):
    check(f'PC{k+1}_reproduced', np.allclose(np.abs(scores[:, k]), np.abs(PCS[f'PC{k+1}'].values), atol=1e-8),
          'abs scores', 'pca_scores.csv')
sgn = np.sign([np.dot(scores[:, k], PCS[f'PC{k+1}'].values) for k in range(3)])
Zn = (GF[:, SN24].T.astype(float) - 2 * pj) / sc_; Zn[GF[:, SN24].T < 0] = 0.0
proj = (Zn @ Vt[:3].T) * sgn
def rng_(v): return [float(v.min()), float(v.max())]
O4 = {'projection_into_222_PCA': {
        'Snowy_2024_PC2': rng_(proj[:, 1]), 'Snowy_2024_PC3': rng_(proj[:, 2]),
        'Snowy_2019_PC2': rng_(PCS.PC2.values[PC['SNOWY']]), 'Snowy_2019_PC3': rng_(PCS.PC3.values[PC['SNOWY']]),
        'KI_PC2': rng_(PCS.PC2.values[KI]), 'KI_PC3': rng_(PCS.PC3.values[KI]),
        'mainland_PC2': rng_(PCS.PC2.values[MAIN]), 'mainland_PC3': rng_(PCS.PC3.values[MAIN])}}
# joint PCA, 222 + 34, mean-imputed
XA = np.c_[G[np.ix_(FIN, INC)], GF[:, SN24]]
sc_ok = XA >= 0
pA = np.where(sc_ok, XA, 0).sum(1) / (2.0 * sc_ok.sum(1))
sA = np.sqrt(2 * pA * (1 - pA)); sA[sA == 0] = 1.0
ZA = (XA.T - 2 * pA) / sA; ZA[~sc_ok.T] = 0.0
UA, SA, _ = np.linalg.svd(ZA, full_matrices=False); scA = UA * SA
lab = np.r_[np.where(POP == 'KI', 'KI', np.where(POP == 'SNOWY', 'Snowy2019', 'other2019')), np.repeat('Snowy2024', len(SN24))]
joint = {}
for k in range(4):
    v = scA[:, k]
    joint[f'PC{k+1}'] = dict(variance_pct=float(100 * SA[k] ** 2 / (SA ** 2).sum()),
                             **{g_: rng_(v[lab == g_]) for g_ in ['KI', 'Snowy2019', 'Snowy2024', 'other2019']})
O4['joint_PCA_256'] = joint
RES['O4_pca'] = O4
print(f"  projection PC2: Snowy 2024 {rng_(proj[:,1])}, Snowy 2019 {O4['projection_into_222_PCA']['Snowy_2019_PC2']}, KI {O4['projection_into_222_PCA']['KI_PC2']}")

# ============================================================ A  relatedness
print('A  relatedness')
kh, kb, i0 = king(X[:, KI])
labs = list(SU.id_canonical.values[INC][KI])
pairs = list(itertools.combinations(range(8), 2))
A = {'pairs': [dict(a=labs[i], b=labs[j], grm=float(KIN_KI[i, j]), king_homog=float(kh[i, j]),
                    king_between=float(kb[i, j]), ibs0=float(i0[i, j]), degree=king_degree(kh[i, j]))
               for i, j in pairs]}
A['degree_counts'] = pd.Series([r['degree'] for r in A['pairs']]).value_counts().to_dict()
gv = np.array([KIN_KI[i, j] for i, j in pairs]); khv = np.array([kh[i, j] for i, j in pairs])
# matched n = 8 mainland draws, reproducing the pipeline's draws exactly
rng8 = np.random.default_rng(SEED)
null_all, null_max, null_sd, king_all, king_max = [], [], [], [], []
for p in MATCH:
    for _ in range(200):
        sub = rng8.choice(PC[p], 8, replace=False)
        K = kinship_matrix(X[:, sub], locus_stats(X[:, sub])['p'])
        v = K[np.triu_indices(8, 1)]
        null_all.extend(v.tolist()); null_max.append(v.max()); null_sd.append(v.std(ddof=1))
        kk = king(X[:, sub])[0][np.triu_indices(8, 1)]
        king_all.extend(kk.tolist()); king_max.append(kk.max())
null_all, null_max, null_sd = map(np.asarray, (null_all, null_max, null_sd))
king_all, king_max = np.asarray(king_all), np.asarray(king_max)
check('matched_null_reproduced', abs(np.percentile(null_all, 95) - KS['matched_n8_null']['kinship']['p95']) < 1e-12
      and abs(null_all.max() - KS['matched_n8_null']['kinship']['max']) < 1e-12,
      round(float(np.percentile(null_all, 95)), 6), round(KS['matched_n8_null']['kinship']['p95'], 6))
A['familywise'] = dict(
    KI_max_grm=float(gv.max()), draws=int(len(null_max)),
    p_draw_max_ge_KI_max=float((null_max >= gv.max()).mean()),
    pairwise_p_max_pair=float((null_all >= gv.max()).mean()),
    KI_sd_grm=float(gv.std(ddof=1)), null_sd_mean=float(null_sd.mean()), null_sd_ci=q(null_sd),
    p_null_sd_ge_KI=float((null_sd >= gv.std(ddof=1)).mean()),
    KI_max_king=float(khv.max()), KI_mean_king=float(khv.mean()),
    king_null_mean=float(king_all.mean()), king_null_p95=float(np.percentile(king_all, 95)),
    king_null_p99=float(np.percentile(king_all, 99)), king_null_max=float(king_all.max()),
    p_king_draw_max_ge_KI_max=float((king_max >= khv.max()).mean()),
    n_KI_pairs_king_above_null_p95=int((khv > np.percentile(king_all, 95)).sum()))
print(f"  KI GRM max {gv.max():+.4f}: family-wise p {A['familywise']['p_draw_max_ge_KI_max']:.4f}; "
      f"KING max {khv.max():+.4f} ({king_degree(khv.max())}); KING null p99 {np.percentile(king_all, 99):+.4f}")

# simulation calibration (unlinked loci, Hardy-Weinberg founders from KI frequencies)
pK = ST['KI']['p']; polyK = (pK > 0) & (pK < 1); pk = pK[polyK]; Lk = len(pk)
rs = np.random.default_rng(SEED + 7)
def hap(n):
    return (rs.random((n, Lk)) < pk).astype(np.int8)
def sample_with(rel):
    if rel == 'unrelated':
        g1 = hap(1)[0] + hap(1)[0]; g2 = hap(1)[0] + hap(1)[0]
    elif rel == 'parent-offspring':
        P = hap(2); pick = rs.integers(0, 2, Lk)
        g1 = P[0] + P[1]; g2 = np.where(pick == 0, P[0], P[1]) + hap(1)[0]
    elif rel == 'full-sib':
        Mh, Fh = hap(2), hap(2)
        c = lambda: np.where(rs.integers(0, 2, Lk) == 0, Mh[0], Mh[1]) + np.where(rs.integers(0, 2, Lk) == 0, Fh[0], Fh[1])
        g1, g2 = c(), c()
    elif rel == 'half-sib':
        Sh = hap(2)
        g1 = np.where(rs.integers(0, 2, Lk) == 0, Sh[0], Sh[1]) + hap(1)[0]
        g2 = np.where(rs.integers(0, 2, Lk) == 0, Sh[0], Sh[1]) + hap(1)[0]
    rest = hap(6) + hap(6)
    return np.vstack([g1, g2, rest]).T.astype(np.int8)       # loci x 8
SIM = {}
for rel in ['unrelated', 'half-sib', 'full-sib', 'parent-offspring']:
    gr, kg, ib = [], [], []
    for _ in range(NSIM):
        d8 = sample_with(rel)
        gr.append(kinship_matrix(d8, locus_stats(d8)['p'])[0, 1])
        h_, _, z_ = king(d8); kg.append(h_[0, 1]); ib.append(z_[0, 1] * d8.shape[0] / X.shape[0])
    gr, kg, ib = map(np.asarray, (gr, kg, ib))
    SIM[rel] = dict(grm_mean=float(gr.mean()), grm_ci=q(gr), king_mean=float(kg.mean()), king_ci=q(kg),
                    ibs0_mean=float(ib.mean()), ibs0_ci=q(ib),
                    pct_grm_ge_KI_max=float(100 * (gr >= gv.max()).mean()),
                    pct_king_ge_KI_king_max=float(100 * (kg >= khv.max()).mean()))
    print(f"  sim {rel:17s} GRM {gr.mean():+.3f} [{q(gr)[0]:+.3f},{q(gr)[1]:+.3f}]  KING {kg.mean():+.3f} "
          f"[{q(kg)[0]:+.3f},{q(kg)[1]:+.3f}]  >= KI max: GRM {100*(gr>=gv.max()).mean():.1f}%  KING {100*(kg>=khv.max()).mean():.1f}%")
A['simulation'] = dict(replicates=NSIM, loci=int(Lk), model='unlinked loci; founders in Hardy-Weinberg '
                       'proportions at the KI sample allele frequencies; related pair plus six unrelated animals',
                       by_relationship=SIM)
RES['A_relatedness'] = A

# ============================================================ B  F_IS for KI
print('B  KI F_IS')
gk = X[:, KI]
cnt = np.c_[(gk == 1).sum(1), (gk == 0).sum(1), (gk == 2).sum(1)]
polyKI = np.where(polyK)[0]
hw = np.array([hwe_exact(*cnt[l]) for l in polyKI])
alpha = 0.05 / len(polyKI)
fail = polyKI[hw[:, 0] < alpha]
allhet = np.where((gk == 1).all(1))[0]
sK = ST['KI']
B = dict(KI_polymorphic=int(len(polyKI)), hwe_bonferroni_alpha=alpha, hwe_fail=int(len(fail)),
         hwe_p_lt_0p05=int((hw[:, 0] < 0.05).sum()), hwe_excess_p_lt_0p05=int((hw[:, 1] < 0.05).sum()),
         loci_het_in_all_8=int(len(allhet)), Fis=fis_wc(sK['b'], sK['c']))
check('KI_Fis_reproduced', abs(B['Fis'] - DIV.loc['KI', 'Fis_WC']) < 1e-12, round(B['Fis'], 6),
      round(float(DIV.loc['KI', 'Fis_WC']), 6))
keep_hw = np.setdiff1d(np.arange(X.shape[0]), fail)
B['Fis_after_hwe_screen'] = fis_wc(sK['b'][keep_hw], sK['c'][keep_hw])
blocks = LF.scaffold.values[FIN]; ub, binv = np.unique(blocks, return_inverse=True); NB = len(ub)
def block_weights(r):
    return np.bincount(r.integers(0, NB, NB), minlength=NB)[binv].astype(float)
rb = np.random.default_rng(SEED + 11)
fb, fl = [], []
for _ in range(NBOOT):
    w = block_weights(rb)
    s = locus_stats(gk[:, rb.integers(0, 8, 8)])
    fb.append(fis_wc(s['b'], s['c'], w)); fl.append(fis_wc(sK['b'], sK['c'], w))
fb, fl = np.asarray(fb), np.asarray(fl)
jk = np.array([fis_wc(*(lambda s: (s['b'], s['c']))(locus_stats(np.delete(gk, i, 1)))) for i in range(8)])
se_an = math.sqrt(7 / 8 * ((jk - jk.mean()) ** 2).sum()); se_bl = float(fl.std(ddof=1))
F0 = B['Fis']
B['two_stage'] = dict(blocks=int(NB), replicates=NBOOT, percentile=q(fb), median=float(np.median(fb)),
                      recentred=[F0 + q(fb)[0] - float(np.median(fb)), F0 + q(fb)[1] - float(np.median(fb))])
B['blocks_only'] = dict(percentile=q(fl), se=se_bl)
B['jackknife_animals_plus_blocks'] = dict(se_animals=se_an, se_blocks=se_bl, se_total=math.sqrt(se_an ** 2 + se_bl ** 2),
                                          interval=[F0 - 1.96 * math.sqrt(se_an ** 2 + se_bl ** 2),
                                                    F0 + 1.96 * math.sqrt(se_an ** 2 + se_bl ** 2)],
                                          delete_one_values=jk.tolist())
# mainland matched n = 8 FIS distribution, for reference
rng_f = np.random.default_rng(SEED + 12); mf = []
for p in MATCH:
    for _ in range(200):
        s = locus_stats(X[:, rng_f.choice(PC[p], 8, replace=False)]); mf.append(fis_wc(s['b'], s['c']))
B['mainland_n8_Fis'] = dict(mean=float(np.mean(mf)), ci=q(mf), p_le_KI=float((np.asarray(mf) <= F0).mean()))
RES['B_Fis'] = B
print(f"  FIS {F0:+.4f}; HWE fails {len(fail)}; two-stage {q(fb)} (median {np.median(fb):+.4f}); "
      f"jackknife+blocks {B['jackknife_animals_plus_blocks']['interval']}; mainland n=8 {B['mainland_n8_Fis']}")

# ============================================================ C  two-stage intervals for the ratios
print('C  two-stage intervals')
rc = np.random.default_rng(SEED + 21)
def poly_w(sub, w):
    p_ = sub.sum(1); return float((w * ((p_ > 0) & (p_ < 2 * sub.shape[1]))).sum())
k_poly = int(((ST['KI']['p'] > 0) & (ST['KI']['p'] < 1)).sum())
rat = {k: [] for k in ['He_main', 'He_ovens', 'Ho_main', 'Ho_ovens', 'poly_def']}
for _ in range(NBOOT):
    w = block_weights(rc); W = w.sum()
    he, ho = {}, {}
    for p in POPS:
        s = locus_stats(X[:, rc.choice(PC[p], len(PC[p]), replace=True)])
        he[p] = float(w @ s['He_unb'] / W); ho[p] = float(w @ s['Ho'] / W)
    mm = np.mean([he[p] for p in MAIN_POPS]); mo = np.mean([ho[p] for p in MAIN_POPS])
    rat['He_main'].append(he['KI'] / mm); rat['He_ovens'].append(he['KI'] / he['OVENS'])
    rat['Ho_main'].append(ho['KI'] / mo); rat['Ho_ovens'].append(ho['KI'] / ho['OVENS'])
    kp = poly_w(X[:, KI[rc.integers(0, 8, 8)]], w)
    mp = np.mean([poly_w(X[:, rc.choice(rc.choice(PC[p], 8, replace=False), 8, replace=True)], w) for p in MATCH])
    rat['poly_def'].append(1 - kp / mp)
PM = J('polymorphism_matched_n.json'); R_ = J('joint_summary.json')['ratios']
est = dict(He_main=R_['KI_pct_of_mainland_mean_He'] / 100, He_ovens=R_['KI_pct_of_OVENS_He'] / 100,
           Ho_main=R_['KI_pct_of_mainland_mean_Ho'] / 100, Ho_ovens=R_['KI_pct_of_OVENS_Ho'] / 100,
           poly_def=PM['KI_deficit_vs_mainland_mean_at_n8_pct'] / 100)
C = {}
for k, v in rat.items():
    v = np.asarray(v); med = float(np.median(v))
    C[k] = dict(estimate=est[k], percentile=q(v), median=med,
                recentred=[est[k] + q(v)[0] - med, est[k] + q(v)[1] - med])
    print(f"  {k:9s} est {est[k]:.4f}  percentile [{q(v)[0]:.4f},{q(v)[1]:.4f}] median {med:.4f}  "
          f"re-centred [{C[k]['recentred'][0]:.4f},{C[k]['recentred'][1]:.4f}]")
# cross-check: stratified delete-one-animal jackknife (all 222 animals) combined with the block bootstrap
def ratios_from(he_, ho_):
    mm_ = np.mean([he_[p] for p in MAIN_POPS]); mo_ = np.mean([ho_[p] for p in MAIN_POPS])
    return dict(He_main=he_['KI'] / mm_, He_ovens=he_['KI'] / he_['OVENS'],
                Ho_main=ho_['KI'] / mo_, Ho_ovens=ho_['KI'] / ho_['OVENS'])
he0 = {p: float(ST[p]['He_unb'].mean()) for p in POPS}; ho0 = {p: float(ST[p]['Ho'].mean()) for p in POPS}
var_an = {k: 0.0 for k in ['He_main', 'He_ovens', 'Ho_main', 'Ho_ovens']}
for p in POPS:
    vals = []
    for i in range(len(PC[p])):
        s = locus_stats(X[:, np.delete(PC[p], i)])
        he_, ho_ = dict(he0), dict(ho0); he_[p] = float(s['He_unb'].mean()); ho_[p] = float(s['Ho'].mean())
        vals.append(ratios_from(he_, ho_))
    n_ = len(PC[p])
    for k in var_an:
        v = np.array([r[k] for r in vals]); var_an[k] += (n_ - 1) / n_ * ((v - v.mean()) ** 2).sum()
rj = np.random.default_rng(SEED + 22); blk = {k: [] for k in var_an}
for _ in range(NBOOT):
    w = block_weights(rj); W = w.sum()
    r_ = ratios_from({p: float(w @ ST[p]['He_unb'] / W) for p in POPS}, {p: float(w @ ST[p]['Ho'] / W) for p in POPS})
    for k in blk:
        blk[k].append(r_[k])
for k in var_an:
    se = math.sqrt(var_an[k] + np.var(blk[k], ddof=1))
    C[k]['jackknife_animals_plus_blocks'] = dict(se_animals=math.sqrt(var_an[k]), se_blocks=float(np.std(blk[k], ddof=1)),
                                                 interval=[est[k] - 1.96 * se, est[k] + 1.96 * se])
    print(f"  {k:9s} jackknife+blocks [{est[k]-1.96*se:.4f},{est[k]+1.96*se:.4f}]")
C['note'] = ('1,000 replicates; each resamples scaffold blocks (weights shared by all populations), animals '
             'within each population with replacement, and for the polymorphism deficit eight animals per '
             'mainland population drawn without replacement and then resampled as KI is. Resampling animals '
             'with replacement lowers H_E most in the smallest sample, so the H_E and H_O intervals are also '
             'given re-centred on the estimate.')
RES['C_intervals'] = C

# ============================================================ D  folded spectrum, eight populations
print('D  folded spectrum')
SF = J('sfs.json')
envp = [p for p in MATCH if f'{p}_rarefied_n8' in SF]
kip = np.array([SF['KI']['mac_proportions'][str(i)] for i in range(1, 9)])
mp_ = np.array([[SF[f'{p}_rarefied_n8']['mac_proportions_mean'][str(i)] for i in range(1, 9)] for p in envp])
lo_ = np.array([[SF[f'{p}_rarefied_n8']['mac_proportions_lo'][str(i)] for i in range(1, 9)] for p in envp]).min(0)
hi_ = np.array([[SF[f'{p}_rarefied_n8']['mac_proportions_hi'][str(i)] for i in range(1, 9)] for p in envp]).max(0)
D = dict(populations=envp, KI_mode_MAC=int(np.argmax(kip) + 1), mainland_mode_MAC=[int(np.argmax(r) + 1) for r in mp_],
         KI_proportions=kip.tolist(), mainland_mean_min=mp_.min(0).tolist(), mainland_mean_max=mp_.max(0).tolist(),
         mainland_draw_lo=lo_.tolist(), mainland_draw_hi=hi_.tolist(),
         classes_KI_below_all_draws=[i + 1 for i in range(8) if kip[i] < lo_[i]],
         classes_KI_above_all_draws=[i + 1 for i in range(8) if kip[i] > hi_[i]],
         KI_mean_folded_maf=SF['KI']['mean_folded_maf'],
         mainland_mean_folded_maf_range=SF['mainland_n8_envelope_mean_folded_maf'],
         empirical_p_each=[SF[f'{p}_rarefied_n8']['empirical_p_mean_maf_ge_KI'] for p in envp])
RES['D_sfs'] = D
print(f"  KI mode MAC {D['KI_mode_MAC']}; mainland modes {set(D['mainland_mode_MAC'])}; KI below all draws at "
      f"{D['classes_KI_below_all_draws']}, above at {D['classes_KI_above_all_draws']}")

# ============================================================ E  relatives pruned
print('E  relatives pruned')
def prune(th):
    close = [(i, j) for i, j in pairs if kh[i, j] > th]
    drop = set()
    while True:
        left = [(i, j) for i, j in close if i not in drop and j not in drop]
        if not left:
            break
        c_ = pd.Series([a for e in left for a in e]).value_counts()
        drop.add(int(c_.index[0]))
    return close, sorted(drop)
def ratios_for(keep_idx):
    n_ = len(keep_idx); cols = KI[keep_idx]; s = locus_stats(X[:, cols])
    he = float(s['He_unb'].mean()); polyk = int(((s['p'] > 0) & (s['p'] < 1)).sum())
    mac = np.minimum(s['alt'], 2 * n_ - s['alt']); pm_ = (s['p'] > 0) & (s['p'] < 1)
    maf = float((mac[pm_] / (2.0 * n_)).mean())
    re = np.random.default_rng(SEED + 31); mpoly, mmaf = [], []
    for p in MATCH:
        pp, mm = [], []
        for _ in range(200):
            t = locus_stats(X[:, re.choice(PC[p], n_, replace=False)])
            ok_ = (t['p'] > 0) & (t['p'] < 1); pp.append(ok_.sum())
            m_ = np.minimum(t['alt'], 2 * n_ - t['alt']); mm.append((m_[ok_] / (2.0 * n_)).mean())
        mpoly.append(np.mean(pp)); mmaf.append(np.mean(mm))
    g_ = 2 * n_
    ar_k = allelic_richness(s['alt'], 2 * n_, g_)
    ar_m = np.mean([allelic_richness(ST[p]['alt'], 2 * len(PC[p]), g_) for p in MAIN_POPS if 2 * len(PC[p]) >= g_])
    return dict(n=n_, He=he, He_pct_mainland=100 * he / np.mean([He[p] for p in MAIN_POPS]),
                He_pct_ovens=100 * he / He['OVENS'], Fis=fis_wc(s['b'], s['c']), KI_polymorphic=polyk,
                mainland_mean_polymorphic_matched=float(np.mean(mpoly)),
                poly_deficit_pct=100 * (1 - polyk / np.mean(mpoly)),
                KI_mean_folded_maf=maf, mainland_mean_folded_maf_range=[float(min(mmaf)), float(max(mmaf))],
                Ar_g=g_, Ar_KI=ar_k, Ar_mainland_mean=float(ar_m), Ar_minus1_pct=100 * (ar_k - 1) / (ar_m - 1))
E = {'all_8': ratios_for(np.arange(8))}
for nm, th in [('first_degree_or_closer', 0.177), ('second_degree_or_closer', 0.0884)]:
    close, drop = prune(th)
    E[nm] = dict(threshold_king=th, close_pairs=[(labs[i], labs[j]) for i, j in close],
                 dropped=[labs[i] for i in drop])
    if drop:
        E[nm].update(ratios_for(np.setdiff1d(np.arange(8), drop)))
    print(f"  {nm}: pairs {E[nm]['close_pairs']}, dropped {E[nm]['dropped']}")
RES['E_pruned'] = E

# ============================================================ F  leave-one-population-out mainland frame
print('F  leave-one-population-out frame')
lopo_h, lopo_u = np.full(222, np.nan), np.full(222, np.nan)
for p in MAIN_POPS:
    frame = np.setdiff1d(MAIN, PC[p]); sfr = locus_stats(X[:, frame])
    h_, u_, _ = individual_F(X[:, PC[p]], sfr['p'], len(frame))
    lopo_h[PC[p]] = h_; lopo_u[PC[p]] = u_
lopo_h[KI], lopo_u[KI] = fh_m[KI], fu_m[KI]
F_ = {}
for nm, inframe, lopo in [('F_HOM', fh_m, lopo_h), ('F_UNI', fu_m, lopo_u)]:
    F_[nm] = dict(KI=[float(v) for v in lopo[KI]], mainland_max_in_frame=float(inframe[MAIN].max()),
                  mainland_max_lopo=float(lopo[MAIN].max()), mainland_p95_lopo=float(np.percentile(lopo[MAIN], 95)),
                  n_KI_above_in_frame_max=int((inframe[KI] > inframe[MAIN].max()).sum()),
                  n_KI_above_lopo_max=int((lopo[KI] > lopo[MAIN].max()).sum()),
                  n_KI_above_lopo_p95=int((lopo[KI] > np.percentile(lopo[MAIN], 95)).sum()))
    print(f"  {nm}: KI above mainland max in-frame {F_[nm]['n_KI_above_in_frame_max']}, LOPO "
          f"{F_[nm]['n_KI_above_lopo_max']} (above LOPO 95th: {F_[nm]['n_KI_above_lopo_p95']})")
RES['F_lopo_frame'] = F_

# ============================================================ G  call-rate sensitivity on ratios
print('G  call-rate sensitivity on ratios')
CS = J('callrate_sensitivity_loci.json'); aid = {a: i for i, a in enumerate(allele)}
Gs = {}
for thr in ['1.00', '0.99', '0.95']:
    rows_ = np.array([aid[a] for a in CS[thr]]); sub = G[np.ix_(rows_, INC)]
    st = {p: ms_stats(sub[:, PC[p]]) for p in POPS}
    he = {p: float(np.nanmean(st[p]['He'])) for p in POPS}; mm = np.mean([he[p] for p in MAIN_POPS])
    a, o = st['KI'], st['OVENS']
    fst = fst_wc_arrays(a['n'], a['p'], a['Ho'], o['n'], o['p'], o['Ho'])
    re = np.random.default_rng(SEED + 41)
    def npoly(s2):
        sc2 = s2 >= 0; al = np.where(sc2, s2, 0).sum(1); tot = 2 * sc2.sum(1)
        return int(((al > 0) & (al < tot)).sum())
    kp = npoly(sub[:, PC['KI']])
    mp = np.mean([np.mean([npoly(sub[:, re.choice(PC[p], 8, replace=False)]) for _ in range(200)]) for p in MATCH])
    Gs[thr] = dict(loci=int(len(rows_)), missing_pct=float(100 * (sub < 0).mean()), KI_He=he['KI'],
                   He_pct_mainland=100 * he['KI'] / mm, He_pct_ovens=100 * he['KI'] / he['OVENS'],
                   poly_deficit_pct=100 * (1 - kp / mp), Fst_KI_Ovens=fst)
    print(f"  {thr}: {len(rows_)} loci, He {100*he['KI']/mm:.1f}% of mainland, {100*he['KI']/he['OVENS']:.1f}% of Ovens; "
          f"deficit {100*(1-kp/mp):.1f}%; FST KI-Ovens {fst:.4f}")
FP = pd.read_csv(os.path.join(OUT, 'fst_pairwise.csv'))
fko = FP[((FP.pop_i == 'KI') & (FP.pop_j == 'OVENS')) | ((FP.pop_i == 'OVENS') & (FP.pop_j == 'KI'))].Fst_WC.iloc[0]
check('callrate_1p00_reproduces_pipeline', abs(Gs['1.00']['He_pct_mainland'] - R_['KI_pct_of_mainland_mean_He']) < 1e-9
      and abs(Gs['1.00']['Fst_KI_Ovens'] - fko) < 1e-9, round(Gs['1.00']['Fst_KI_Ovens'], 6), round(float(fko), 6))
RES['G_callrate_ratios'] = Gs

# ============================================================ H  expected retention
print('H  expected retention')
def ne_for(R, t):
    return 1.0 / (2.0 * (1.0 - R ** (1.0 / t)))
H = {'formula': 'H_t / H_0 = (1 - 1/(2 Ne))^t; Ne = 1 / (2 (1 - R^(1/t)))', 'by_ratio': {}}
for nm, R in [('He share of mainland mean', est['He_main']), ('He share of Ovens', est['He_ovens']),
              ('Ho share of mainland mean', est['Ho_main']), ('Ho share of Ovens', est['Ho_ovens']),
              ('He share, lowest MAF-sensitivity value', min(v['KI_pct_of_mainland'] for v in J('maf_sensitivity.json').values()) / 100),
              ('He share of mainland mean, interval low', C['He_main']['recentred'][0]),
              ('He share of mainland mean, interval high', C['He_main']['recentred'][1])]:
    H['by_ratio'][nm] = dict(R=R, Ne_t8=ne_for(R, 8), Ne_t11=ne_for(R, 11))
H['expected_R_if_Ne_10'] = {f't{t}': (1 - 1 / 20) ** t for t in (8, 11)}
H['expected_R_if_Ne_5'] = {f't{t}': (1 - 1 / 10) ** t for t in (8, 11)}
RES['H_retention'] = H
for k, v in H['by_ratio'].items():
    print(f"  {k:44s} R {v['R']:.4f}: Ne {v['Ne_t8']:.1f} (8 gen) to {v['Ne_t11']:.1f} (11 gen)")

# ============================================================ I  (Ar - 1)
ar = {p: DIV.loc[p, 'Ar_g16'] for p in POPS if pd.notna(DIV.loc[p, 'Ar_g16'])}
arm = float(np.mean([ar[p] for p in ar if p != 'KI']))
RES['I_Ar_minus_1'] = dict(KI=float(ar['KI']), mainland_mean=arm, Ovens=float(ar['OVENS']),
                           pct_of_mainland_mean=100 * (ar['KI'] - 1) / (arm - 1),
                           pct_of_Ovens=100 * (ar['KI'] - 1) / (ar['OVENS'] - 1),
                           by_pop={p: 100 * (ar['KI'] - 1) / (ar[p] - 1) for p in ar if p != 'KI'})
print(f"  (Ar-1): KI {100*(ar['KI']-1)/(arm-1):.1f}% of mainland mean, {100*(ar['KI']-1)/(ar['OVENS']-1):.1f}% of Ovens")

# ============================================================ J  KI all-heterozygous loci
keepJ = np.setdiff1d(np.arange(X.shape[0]), allhet)
sj = {p: locus_stats(X[np.ix_(keepJ, PC[p])]) for p in POPS}
hej = {p: float(sj[p]['He_unb'].mean()) for p in POPS}
RES['J_allhet'] = dict(n_loci_het_in_all_8=int(len(allhet)), loci_left=int(len(keepJ)),
                       KI_He=hej['KI'], He_pct_mainland=100 * hej['KI'] / np.mean([hej[p] for p in MAIN_POPS]),
                       He_pct_ovens=100 * hej['KI'] / hej['OVENS'], Fis=fis_wc(sj['KI']['b'], sj['KI']['c']),
                       mainland_het_rate_at_these_loci=[float((X[l, MAIN] == 1).mean()) for l in allhet])
print(f"  all-het KI loci left: {len(allhet)}; without them He {RES['J_allhet']['He_pct_mainland']:.2f}% of mainland, "
      f"FIS {RES['J_allhet']['Fis']:+.4f}")

# ============================================================ write
RES['checks'] = CHECKS; RES['runtime_s'] = time.time() - T0
json.dump(RES, open(os.path.join(OUT, 'sensitivity_checks.json'), 'w', encoding='utf-8'), indent=1, default=float)
f4 = lambda v: f'{v:.4f}'; s4 = lambda v: f'{v:+.4f}'; pc = lambda v: f'{100*v:.1f}%'
L = ['# Sensitivity checks, 3,453-locus set', '',
     f'Seed {SEED}; {NBOOT} bootstrap replicates; {NSIM} simulations per relationship. '
     f'{sum(c["ok"] for c in CHECKS)} of {len(CHECKS)} reproduction checks passed. Runtime {RES["runtime_s"]:.0f} s.', '',
     '## O. Sequencing order', '']
o1 = RES['O1_replicate']
L += [f"- Replicate animal (2019 ID E59) in both orders: {o1['discordant']} of {o1['loci_both_called']:,} genotypes "
      f"discordant ({o1['discordance_pct']:.2f}%); H_O {o1['Ho_2019']:.4f} (2019) and {o1['Ho_2024']:.4f} (2024). "
      f"The next most similar 2024 Snowy animal differs at {o1['next_lowest_discordance_pct_among_2024_snowy']:.1f}%.", '',
      '| Group | n | Missing % | H_E | H_O | F_IS (loci) | H_O at the 20 screened loci |', '|---|---:|---:|---:|---:|---:|---:|']
for k, v in RES['O2_by_order'].items():
    if isinstance(v, dict) and 'n' in v:
        L.append(f"| {k} | {v['n']} | {v['missing_pct']:.2f} | {f4(v['He'])} | {f4(v['Ho'])} | {s4(v['Fis'])} ({v['Fis_loci']:,}) | "
                 f"{v['Ho_on_20_order_loci']:.3f} |")
pa = RES['O2_by_order']['Snowy_private_alleles_equal_n34']
L += ['', f"- Snowy, mean per-locus H_O difference (2024 minus 2019): {RES['O2_by_order']['Snowy_mean_per_locus_Ho_difference_2024_minus_2019']:+.4f}.",
      f"- Snowy private alleles at equal n (34): seen only in 2019 {pa['only_2019_mean']:.1f} ({pa['only_2019_ci'][0]:.0f}-{pa['only_2019_ci'][1]:.0f}), "
      f"only in 2024 {pa['only_2024_mean']:.1f} ({pa['only_2024_ci'][0]:.0f}-{pa['only_2024_ci'][1]:.0f}).",
      *[f"- Snowy at n = {n_}: polymorphic loci 2024 {v['poly_2024']:,.0f} vs 2019 {v['poly_2019']:,.0f} "
        f"({v['poly_2019_ci'][0]:,.0f}-{v['poly_2019_ci'][1]:,.0f}; {v['poly_diff_pct']:+.1f}%); singletons 2024 "
        f"{v['singletons_2024']:.0f} vs 2019 {v['singletons_2019']:.0f} ({v['singletons_2019_ci'][0]:.0f}-{v['singletons_2019_ci'][1]:.0f})."
        for n_, v in [(8, RES['O2_by_order']['Snowy_polymorphic_and_singletons_n8']),
                      (34, RES['O2_by_order']['Snowy_polymorphic_and_singletons_n34'])]], '',
      '| Group | n | Call rate, all 22,054 loci (median) | Call rate, 3,453 loci (median) | Reads per sample, median (IQR) |',
      '|---|---:|---:|---:|---|']
for k, v in RES['O3_callrate_depth'].items():
    if isinstance(v, dict) and 'n' in v:
        L.append(f"| {k} | {v['n']} | {v['callrate_all_loci_median']:.3f} | {v['callrate_3453_median']:.4f} | "
                 f"{v['reads_median']:,.0f} ({v['reads_iqr'][0]:,.0f}-{v['reads_iqr'][1]:,.0f}) |")
L += ['', f"- Tissue by order: {RES['O3_callrate_depth']['tissue_by_order']}"]
pj_ = RES['O4_pca']['projection_into_222_PCA']
L += [f"- Projected into the 222-animal PCA, the 2024 Snowy animals score PC2 {pj_['Snowy_2024_PC2'][0]:+.1f} to {pj_['Snowy_2024_PC2'][1]:+.1f} "
      f"(2019 Snowy {pj_['Snowy_2019_PC2'][0]:+.1f} to {pj_['Snowy_2019_PC2'][1]:+.1f}; KI {pj_['KI_PC2'][0]:+.1f} to {pj_['KI_PC2'][1]:+.1f}) and "
      f"PC3 {pj_['Snowy_2024_PC3'][0]:+.1f} to {pj_['Snowy_2024_PC3'][1]:+.1f} (2019 Snowy {pj_['Snowy_2019_PC3'][0]:+.1f} to "
      f"{pj_['Snowy_2019_PC3'][1]:+.1f}; KI {pj_['KI_PC3'][0]:+.1f} to {pj_['KI_PC3'][1]:+.1f}).", '- Joint PCA of 256 animals:']
for k, v in RES['O4_pca']['joint_PCA_256'].items():
    L.append(f"  - {k} ({v['variance_pct']:.2f}%): KI {v['KI'][0]:+.1f} to {v['KI'][1]:+.1f}; Snowy 2019 {v['Snowy2019'][0]:+.1f} to "
             f"{v['Snowy2019'][1]:+.1f}; Snowy 2024 {v['Snowy2024'][0]:+.1f} to {v['Snowy2024'][1]:+.1f}; other 2019 "
             f"{v['other2019'][0]:+.1f} to {v['other2019'][1]:+.1f}")
fw = RES['A_relatedness']['familywise']
L += ['', '## A. Relatedness among the eight KI animals', '',
      '| Pair | Own-frame relatedness (GRM) | KING-robust kinship | KING between-family | IBS0 | KING degree |', '|---|---:|---:|---:|---:|---|']
for r in sorted(RES['A_relatedness']['pairs'], key=lambda r: -r['grm']):
    L.append(f"| {r['a']}-{r['b']} | {s4(r['grm'])} | {s4(r['king_homog'])} | {s4(r['king_between'])} | {r['ibs0']:.4f} | {r['degree']} |")
L += ['', f"- Degree counts (KING): {RES['A_relatedness']['degree_counts']}.",
      f"- Largest GRM pair {s4(fw['KI_max_grm'])}: family-wise p = {fw['p_draw_max_ge_KI_max']:.4f} over {fw['draws']:,} matched n = 8 draws "
      f"(pair-wise p {fw['pairwise_p_max_pair']:.4f}). SD of the 28 values {fw['KI_sd_grm']:.4f} vs null {fw['null_sd_mean']:.4f} "
      f"({fw['null_sd_ci'][0]:.4f}-{fw['null_sd_ci'][1]:.4f}); p = {fw['p_null_sd_ge_KI']:.4f}.",
      f"- KING: KI mean {s4(fw['KI_mean_king'])}, max {s4(fw['KI_max_king'])}; matched null mean {s4(fw['king_null_mean'])}, "
      f"95th {s4(fw['king_null_p95'])}, 99th {s4(fw['king_null_p99'])}, max {s4(fw['king_null_max'])}; family-wise p for the KING maximum "
      f"{fw['p_king_draw_max_ge_KI_max']:.4f}; KI pairs above the null 95th: {fw['n_KI_pairs_king_above_null_p95']}.", '',
      f"Simulation ({RES['A_relatedness']['simulation']['model']}; {NSIM} replicates; {RES['A_relatedness']['simulation']['loci']:,} KI-polymorphic loci):", '',
      '| Relationship | GRM mean (95% range) | % of GRM values >= KI maximum | KING mean (95% range) | % >= KI KING maximum | IBS0 mean |',
      '|---|---|---:|---|---:|---:|']
for k, v in SIM.items():
    L.append(f"| {k} | {s4(v['grm_mean'])} ({s4(v['grm_ci'][0])} to {s4(v['grm_ci'][1])}) | {v['pct_grm_ge_KI_max']:.1f} | "
             f"{s4(v['king_mean'])} ({s4(v['king_ci'][0])} to {s4(v['king_ci'][1])}) | {v['pct_king_ge_KI_king_max']:.1f} | {v['ibs0_mean']:.4f} |")
b = RES['B_Fis']
L += ['', '## B. KI F_IS', '',
      f"- F_IS {s4(b['Fis'])}. Exact HWE within KI: {b['hwe_fail']} of {b['KI_polymorphic']:,} polymorphic loci fail at Bonferroni "
      f"alpha {b['hwe_bonferroni_alpha']:.1e} ({b['hwe_p_lt_0p05']} at p < 0.05; {b['hwe_excess_p_lt_0p05']} with one-sided excess p < 0.05). "
      f"After the screen F_IS {s4(b['Fis_after_hwe_screen'])}.",
      f"- Two-stage bootstrap (animals, then {b['two_stage']['blocks']} scaffold blocks): percentile {s4(b['two_stage']['percentile'][0])} to "
      f"{s4(b['two_stage']['percentile'][1])}, median {s4(b['two_stage']['median'])}; re-centred {s4(b['two_stage']['recentred'][0])} to "
      f"{s4(b['two_stage']['recentred'][1])}.",
      f"- Blocks only: {s4(b['blocks_only']['percentile'][0])} to {s4(b['blocks_only']['percentile'][1])}. Delete-one-animal jackknife SE "
      f"{b['jackknife_animals_plus_blocks']['se_animals']:.4f} with block SE {b['jackknife_animals_plus_blocks']['se_blocks']:.4f}: "
      f"{s4(b['jackknife_animals_plus_blocks']['interval'][0])} to {s4(b['jackknife_animals_plus_blocks']['interval'][1])}.",
      f"- Mainland n = 8 subsamples (eight populations): F_IS mean {s4(b['mainland_n8_Fis']['mean'])} "
      f"({s4(b['mainland_n8_Fis']['ci'][0])} to {s4(b['mainland_n8_Fis']['ci'][1])}); share at or below KI {b['mainland_n8_Fis']['p_le_KI']:.3f}.",
      f"- Loci heterozygous in all eight KI animals: {b['loci_het_in_all_8']}.", '',
      '## C. Two-stage intervals', '', '| Quantity | Estimate | Percentile 95% | Bootstrap median | Re-centred 95% | '
      'Jackknife (animals) + blocks 95% |', '|---|---:|---|---:|---|---|']
for k, lab_ in [('He_main', 'KI H_E, share of mainland mean'), ('He_ovens', 'KI H_E, share of Ovens'),
                ('Ho_main', 'KI H_O, share of mainland mean'), ('Ho_ovens', 'KI H_O, share of Ovens'),
                ('poly_def', 'Polymorphic-locus deficit at n = 8 (eight populations)')]:
    v = C[k]
    jj = v.get('jackknife_animals_plus_blocks')
    L.append(f"| {lab_} | {pc(v['estimate'])} | {pc(v['percentile'][0])}-{pc(v['percentile'][1])} | {pc(v['median'])} | "
             f"{pc(v['recentred'][0])}-{pc(v['recentred'][1])} | "
             + (f"{pc(jj['interval'][0])}-{pc(jj['interval'][1])} |" if jj else '— |'))
L += ['', C['note'], '', '## D. Folded spectrum against eight populations at n = 8', '',
      f"- Mode: KI at MAC {D['KI_mode_MAC']}; every mainland population at MAC {sorted(set(D['mainland_mode_MAC']))}. No mode shift.",
      f"- KI below every mainland draw at MAC {D['classes_KI_below_all_draws']}; above every draw at MAC {D['classes_KI_above_all_draws']}.",
      f"- Mean folded MAF: KI {D['KI_mean_folded_maf']:.3f}; mainland at n = 8 {D['mainland_mean_folded_maf_range'][0]:.3f}-"
      f"{D['mainland_mean_folded_maf_range'][1]:.3f}; empirical p per population {sorted(set(D['empirical_p_each']))}.", '',
      '## E. Relatives pruned (KING)', '', '| Set | n | H_E % of mainland | % of Ovens | F_IS | Polymorphic deficit (matched n) | '
      'Mean folded MAF, KI vs mainland range | (A_r - 1) % of mainland, g = 2n |', '|---|---:|---:|---:|---:|---:|---|---:|']
for k, v in E.items():
    if 'He' in v:
        L.append(f"| {k} (dropped {v.get('dropped', [])}) | {v['n']} | {v['He_pct_mainland']:.1f}% | {v['He_pct_ovens']:.1f}% | {s4(v['Fis'])} | "
                 f"{v['poly_deficit_pct']:.1f}% | {v['KI_mean_folded_maf']:.3f} vs {v['mainland_mean_folded_maf_range'][0]:.3f}-"
                 f"{v['mainland_mean_folded_maf_range'][1]:.3f} | {v['Ar_minus1_pct']:.1f}% |")
    else:
        L.append(f"| {k}: no pair above KING {v['threshold_king']} | | | | | | | |")
L += ['', '## F. Mainland frame, leave-one-population-out', '']
for k, v in F_.items():
    L.append(f"- {k}: KI animals above the mainland maximum: in-frame {v['n_KI_above_in_frame_max']}, leave-one-population-out "
             f"{v['n_KI_above_lopo_max']} (max {s4(v['mainland_max_lopo'])}); above the LOPO 95th percentile {v['n_KI_above_lopo_p95']}.")
L += ['', '## G. Call-rate sensitivity on ratios', '', '| Call rate | Loci | Missing % | KI H_E % of mainland | % of Ovens | '
      'Polymorphic deficit (n = 8) | F_ST KI-Ovens |', '|---|---:|---:|---:|---:|---:|---:|']
for k, v in Gs.items():
    L.append(f"| {k} | {v['loci']:,} | {v['missing_pct']:.2f} | {v['He_pct_mainland']:.1f}% | {v['He_pct_ovens']:.1f}% | "
             f"{v['poly_deficit_pct']:.1f}% | {v['Fst_KI_Ovens']:.4f} |")
L += ['', '## H. Expected retention', '', f"{H['formula']}.", '', '| Ratio | R | Ne, 8 generations | Ne, 11 generations |', '|---|---:|---:|---:|']
for k, v in H['by_ratio'].items():
    L.append(f"| {k} | {v['R']:.4f} | {v['Ne_t8']:.1f} | {v['Ne_t11']:.1f} |")
L += ['', f"Expected R if Ne = 10: {H['expected_R_if_Ne_10']['t8']:.3f} (8 generations), {H['expected_R_if_Ne_10']['t11']:.3f} (11). "
      f"If Ne = 5: {H['expected_R_if_Ne_5']['t8']:.3f}, {H['expected_R_if_Ne_5']['t11']:.3f}.", '',
      '## I. (A_r - 1)', '',
      f"KI {RES['I_Ar_minus_1']['KI']:.4f}, mainland mean {RES['I_Ar_minus_1']['mainland_mean']:.4f}: (A_r - 1) is "
      f"{RES['I_Ar_minus_1']['pct_of_mainland_mean']:.1f}% of the mainland mean and {RES['I_Ar_minus_1']['pct_of_Ovens']:.1f}% of the Ovens.", '',
      '## J. KI loci heterozygous in all eight animals', '',
      f"{RES['J_allhet']['n_loci_het_in_all_8']} loci remain. Without them: KI H_E {RES['J_allhet']['He_pct_mainland']:.2f}% of the mainland mean, "
      f"{RES['J_allhet']['He_pct_ovens']:.2f}% of the Ovens; F_IS {s4(RES['J_allhet']['Fis'])}. Mainland heterozygosity at these loci: "
      f"{[round(v, 3) for v in RES['J_allhet']['mainland_het_rate_at_these_loci']]}."]
open(os.path.join(OUT, 'SENSITIVITY_CHECKS.md'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print(f'done in {time.time() - T0:.0f} s; {len(CHECKS)} checks passed')

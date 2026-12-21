#!/usr/bin/env python3
"""
source_ranking.py  (version 2.0.0; manuscript Table 5)

Version 2.0.0 adds the two-term decomposition of dH (diversity term m (H_S - H_K) and divergence
term 2 m (1 - m) mean (p_S - p_K)^2, with their shares of dH) and dH as a percentage of KI unbiased
H_E, read from data/diversity_by_population.csv.

Ranks each mainland population as a candidate source for genetic reinforcement of the
Kangaroo Island (KI) platypus, from the jointly filtered genotypes (3,453 loci x 222 animals).

For each source population S:
  1. novel_k4   Expected number of alleles absent from the KI sample that a random group of
                k = 4 animals from S would carry: sum over KI-fixed loci of
                1 - C(N - a, 2k) / C(N, 2k), where N = 2 n_S gene copies and a = copies in S of
                the allele KI lacks (hypergeometric; rarefied, so comparable across sample sizes).
                novel_raw is the unrarefied count of KI-fixed loci at which S carries that allele.
  2. dH_m       Expected heterozygosity in KI after one generation of admixture at migrant
                proportion m (0.1, 0.2), minus KI's own: mean over loci of 2 p_m (1 - p_m) - 2 p_K q_K,
                with p_m = (1 - m) p_K + m p_S. Hardy-Weinberg form (2pq) for both terms, so the
                difference is not affected by the small-sample correction. This is a deterministic
                mixing calculation for the first generation after release, not a demographic or
                multi-generation projection.
  3. Fst        Weir & Cockerham (1984) F_ST between KI and S, read from the pipeline output
                (results/fst_pairwise.csv), as a measure of divergence and so of outbreeding risk.

Uncertainty: 95% intervals from 1,000 bootstrap resamples over loci (as for F_ST in the paper).
Rank stability: in 1,000 joint resamples over loci and over the animals of each source
population, the share of replicates in which each population gives the largest dH_0.1.
Main ranking: the six populations with n >= 19; the others are reported and flagged.

Inputs : data/genotypes_filtered_3453x222.csv, data/samples_analysed_222.csv,
         data/diversity_by_population.csv, results/fst_pairwise.csv
Outputs: results/source_ranking.csv, results/source_ranking.json, results/SOURCE_RANKING.md
Seed 42. Dependencies: numpy, pandas.
"""
import os, json, math, time
import numpy as np
import pandas as pd

T0 = time.time()
SEED, NBOOT, K_ANIMALS, MS = 42, 1000, 4, (0.1, 0.2)
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA, OUT = os.path.join(ROOT, 'data'), os.path.join(ROOT, 'results')

G = pd.read_csv(os.path.join(DATA, 'genotypes_filtered_3453x222.csv'))
S = pd.read_csv(os.path.join(DATA, 'samples_analysed_222.csv'))
X = G.drop(columns='AlleleID')
assert list(X.columns) == list(S['sample']), 'sample order mismatch'
X = X.to_numpy(np.int8)
L = X.shape[0]
assert X.shape == (3453, 222)
pops = S['population'].to_numpy()
region = dict(zip(S['population'], S['region']))
KI = np.where(pops == 'KI')[0]
SOURCES = sorted(set(pops) - {'KI'})
assert len(KI) == 8 and len(SOURCES) == 10

def freq(cols):
    return X[:, cols].sum(1) / (2.0 * len(cols))      # alternate-allele frequency per locus

pK = freq(KI)
HK = 2 * pK * (1 - pK)
fixed_alt_absent = pK == 0.0                       # KI lacks the alternate allele
fixed_ref_absent = pK == 1.0                       # KI lacks the reference allele
ki_fixed = fixed_alt_absent | fixed_ref_absent
print(f'{L} loci; KI polymorphic at {int((~ki_fixed).sum())}, fixed at {int(ki_fixed.sum())}')

lg = {}   # log-factorial tables keyed by number of gene copies

def per_locus_metrics(cols):
    """Per-locus contributions for one source: novel allele indicator, rarefied novel prob, dH."""
    n = len(cols); N = 2 * n; g = 2 * K_ANIMALS
    alt = X[:, cols].sum(1).astype(int)            # alternate copies in S
    a = np.where(fixed_alt_absent, alt, np.where(fixed_ref_absent, N - alt, 0))  # copies of KI-missing allele
    novel_raw = (a > 0).astype(float)
    t = None
    if N >= g:
        lgt = lg.setdefault(N, np.array([math.lgamma(i + 1) for i in range(N + 1)]))
        def lc(nn, kk): return lgt[nn] - lgt[kk] - lgt[nn - kk]
        miss = np.where(N - a >= g, np.exp(lc(np.maximum(N - a, g), g) - lc(N, g)), 0.0)
        miss = np.where(N - a >= g, miss, 0.0)
        t = np.where(a > 0, 1.0 - miss, 0.0)
    pS = alt / N
    dH = {m: 2 * ((1 - m) * pK + m * pS) * (1 - ((1 - m) * pK + m * pS)) - HK for m in MS}
    # algebra check: dH = m (H_S - H_K) + 2 m (1 - m) (p_K - p_S)^2, locus by locus
    HS = 2 * pS * (1 - pS)
    for m in MS:
        assert np.allclose(dH[m], m * (HS - HK) + 2 * m * (1 - m) * (pK - pS) ** 2, atol=1e-12)
    return novel_raw, t, dH

rows, PL = [], {}
for s in SOURCES:
    cols = np.where(pops == s)[0]
    nr, nk, dH = per_locus_metrics(cols)
    PL[s] = (nr, nk, dH)
    pS = freq(cols)
    HSm = float((2 * pS * (1 - pS)).mean()); D2 = float(((pS - pK) ** 2).mean())
    dec = {}
    for m in MS:
        div_t, dvg_t = m * (HSm - float(HK.mean())), 2 * m * (1 - m) * D2
        assert abs((div_t + dvg_t) - float(dH[m].mean())) < 1e-12
        dec.update({f'dH_{m}_diversity_term': div_t, f'dH_{m}_divergence_term': dvg_t,
                    f'dH_{m}_share_diversity': div_t / float(dH[m].mean()),
                    f'dH_{m}_share_divergence': dvg_t / float(dH[m].mean())})
    rows.append(dict(source=s, region=region[s], n=len(cols), mean_sq_freq_diff=D2, **dec,
                     H_source_2pq=float((2 * pS * (1 - pS)).mean()),
                     novel_raw=int(nr.sum()),
                     novel_k4=float(nk.sum()) if nk is not None else float('nan'),
                     **{f'dH_{m}': float(dH[m].mean()) for m in MS}))
R = pd.DataFrame(rows)
H_KI = float(HK.mean())
DIV = pd.read_csv(os.path.join(DATA, 'diversity_by_population.csv'))
HE_KI_UNB = float(DIV.loc[DIV.population == 'KI', 'He_unbiased'].iloc[0])
for m in MS:
    R[f'dH_{m}_pct_of_KI'] = 100 * R[f'dH_{m}'] / H_KI
    R[f'dH_{m}_pct_of_KI_He_unbiased'] = 100 * R[f'dH_{m}'] / HE_KI_UNB

# bootstrap over loci (shared resampling weights across sources, so rankings are paired)
rng = np.random.default_rng(SEED)
W = np.stack([np.bincount(rng.integers(0, L, L), minlength=L) for _ in range(NBOOT)]).astype(float) / L
for s in SOURCES:
    nr, nk, dH = PL[s]
    i = R.index[R.source == s][0]
    if nk is not None:
        v = W @ nk * L
        R.loc[i, 'novel_k4_lo95'], R.loc[i, 'novel_k4_hi95'] = np.percentile(v, [2.5, 97.5])
    for m in MS:
        v = W @ dH[m]
        R.loc[i, f'dH_{m}_lo95'], R.loc[i, f'dH_{m}_hi95'] = np.percentile(v, [2.5, 97.5])

# joint bootstrap over loci and source animals: how often is each source first on dH_0.1?
big = [s for s in SOURCES if (pops == s).sum() >= 19]
rng2 = np.random.default_rng(SEED + 1)
first_all, first_big = {s: 0 for s in SOURCES}, {s: 0 for s in big}
for r in range(NBOOT):
    w = np.bincount(rng2.integers(0, L, L), minlength=L).astype(float) / L
    val = {}
    for s in SOURCES:
        cols = np.where(pops == s)[0]
        cb = rng2.choice(cols, size=len(cols), replace=True)
        pS = X[:, cb].sum(1) / (2.0 * len(cb))
        pm = 0.9 * pK + 0.1 * pS
        val[s] = float(w @ (2 * pm * (1 - pm) - HK))
    first_all[max(val, key=val.get)] += 1
    first_big[max(big, key=lambda s: val[s])] += 1
R['p_first_dH_0.1_all'] = R.source.map(lambda s: first_all[s] / NBOOT)
R['p_first_dH_0.1_n19'] = R.source.map(lambda s: first_big.get(s, float('nan')) / NBOOT if s in big else float('nan'))

F = pd.read_csv(os.path.join(OUT, 'fst_pairwise.csv'))
F = F[(F.pop_i == 'KI') | (F.pop_j == 'KI')].copy()
F['source'] = np.where(F.pop_i == 'KI', F.pop_j, F.pop_i)
R = R.merge(F[['source', 'Fst_WC', 'Fst_lo95', 'Fst_hi95']], on='source', how='left')
R['n_ge_19'] = R.n >= 19
R = R.sort_values('dH_0.1', ascending=False).reset_index(drop=True)
R['rank_dH_0.1_n19'] = np.nan
R.loc[R.n_ge_19, 'rank_dH_0.1_n19'] = np.arange(1, R.n_ge_19.sum() + 1)
R.to_csv(os.path.join(OUT, 'source_ranking.csv'), index=False)

# simple correlations among criteria, six main populations (descriptive, n = 6)
B = R[R.n_ge_19]
def spearman(a, b):
    ra, rb = pd.Series(a).rank().to_numpy(), pd.Series(b).rank().to_numpy()
    return float(np.corrcoef(ra, rb)[0, 1])
COR = {'spearman_dH0.1_vs_Fst_n19': spearman(B['dH_0.1'], B['Fst_WC']),
       'spearman_dH0.1_vs_novel_k4_n19': spearman(B['dH_0.1'], B['novel_k4']),
       'spearman_novel_k4_vs_Fst_n19': spearman(B['novel_k4'], B['Fst_WC'])}

json.dump({'n_loci': L, 'n_KI': len(KI), 'KI_polymorphic': int((~ki_fixed).sum()),
           'KI_fixed': int(ki_fixed.sum()), 'H_KI_2pq': H_KI, 'He_KI_unbiased': HE_KI_UNB,
           'k_animals': K_ANIMALS,
           'migrant_proportions': list(MS), 'nboot': NBOOT, 'seed': SEED,
           'rank_correlations_n19': COR,
           'sources': R.to_dict(orient='records')},
          open(os.path.join(OUT, 'source_ranking.json'), 'w'), indent=1, default=float)

M = ['# Source ranking for reinforcement (manuscript Table 5)', '',
     f'{L} loci x 222 animals (`data/`). KI polymorphic at {int((~ki_fixed).sum())} loci and fixed at '
     f'{int(ki_fixed.sum())}. KI mean 2pq = {H_KI:.4f}. Seed {SEED}; {NBOOT} bootstrap resamples.', '',
     '| Source | Region | n | H (2pq) | Novel alleles, raw | Novel alleles in 4 animals (95% CI) | '
     'dH at m = 0.1 (95% CI) | % of KI H | dH at m = 0.2 | P(first), n>=19 | F_ST with KI (95% CI) |',
     '|---|---|---:|---:|---:|---|---|---:|---:|---:|---|']
for _, r in R.iterrows():
    nk = (f"{r.novel_k4:.0f} ({r.novel_k4_lo95:.0f}-{r.novel_k4_hi95:.0f})" if np.isfinite(r.novel_k4) else '—')
    pf = f"{r['p_first_dH_0.1_n19']:.3f}" if np.isfinite(r['p_first_dH_0.1_n19']) else '— (n<19)'
    M.append(f"| {r.source} | {r.region} | {r.n} | {r.H_source_2pq:.4f} | {r.novel_raw} | {nk} | "
             f"{r['dH_0.1']:.4f} ({r['dH_0.1_lo95']:.4f}-{r['dH_0.1_hi95']:.4f}) | "
             f"{r['dH_0.1_pct_of_KI']:.1f} | {r['dH_0.2']:.4f} | {pf} | "
             f"{r.Fst_WC:.4f} ({r.Fst_lo95:.4f}-{r.Fst_hi95:.4f}) |")
M += ['', 'Decomposition of dH at m = 0.1: diversity term m (H_S - H_K) + divergence term '
      '2 m (1 - m) mean (p_S - p_K)^2 (shares of dH).', '',
      '| Source | n | dH 0.1 | diversity term | divergence term | share diversity | share divergence | '
      'dH 0.1 as % of KI unbiased H_E |', '|---|---:|---:|---:|---:|---:|---:|---:|',
      *[f"| {r.source} | {r.n} | {r['dH_0.1']:.4f} | {r['dH_0.1_diversity_term']:+.4f} | "
        f"{r['dH_0.1_divergence_term']:.4f} | {r['dH_0.1_share_diversity']:.2f} | "
        f"{r['dH_0.1_share_divergence']:.2f} | {r['dH_0.1_pct_of_KI_He_unbiased']:.1f} |" for _, r in R.iterrows()],
      '', 'Rank correlations among criteria, six populations with n >= 19 (descriptive):',
      *[f'- {k}: {v:+.3f}' for k, v in COR.items()], '',
      f'Runtime {time.time() - T0:.1f} s.']
open(os.path.join(OUT, 'SOURCE_RANKING.md'), 'w', encoding='utf-8').write('\n'.join(M) + '\n')
print('\n'.join(M))

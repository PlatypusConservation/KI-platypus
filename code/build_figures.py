#!/usr/bin/env python3
"""
build_figures.py  (version 2.0.0)
=================================
Regenerates Figures 2, 3, 4, S1 and S2 of the manuscript from the pipeline's output folder
($KI_OUT, default rerun/ beside code/), and writes PNG (300 dpi) and PDF to $KI_FIGS (default figures/).

    Figure 2   PCA, two panels (PC1 x PC2, PC2 x PC3), 95% ellipses per region and for KI
    Figure 3   per-population H_O with individual values; individual F_UNI in the mainland frame
    Figure 4   folded site-frequency spectra at matched n = 8
    Figure S1  KI pairwise relatedness against the mainland null, with the simulated ranges for
               first-degree and half-sib pairs (sensitivity_checks.py)
    Figure S2  rarefaction of mainland diversity to the KI sample size (three panels)

Figure 1 (study area) is built by build_fig1_v2.py, which needs GIS layers that are not distributed.
The full-sample Ovens spectrum in Figure 4 is recomputed from the DArT report ($KI_DART_REPORT) on the
retained loci and checked against the pipeline's stored values; the report is not distributed.

British/Australian spelling; colourblind-safe (Okabe-Ito) palette. Python 3 + numpy + pandas +
matplotlib only.
"""

import os, json, shutil, sys
from pathlib import Path

WORK = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(WORK / ".mplcache"))
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Ellipse

ROOT     = WORK.parent
OUT      = Path(os.environ.get("KI_OUT", ROOT / "rerun"))
DERIVED  = OUT / "derived"
FIGS     = Path(os.environ.get("KI_FIGS", ROOT / "figures"))
REPORT   = Path(os.environ.get("KI_DART_REPORT",
                               ROOT / "raw" / "Report_DPla24-9425_1_moreOrders_SNP_mapping_2.csv"))
for d in (DERIVED, FIGS):
    d.mkdir(parents=True, exist_ok=True)

# ----------------------------------------------------------------- house style
plt.rcParams.update({
    "font.family":       "DejaVu Sans",
    "font.size":          8.5,
    "axes.labelsize":     9.0,
    "axes.titlesize":     9.5,
    "axes.titleweight":   "bold",
    "xtick.labelsize":    8.0,
    "ytick.labelsize":    8.0,
    "legend.fontsize":    7.8,
    "legend.frameon":     False,
    "axes.spines.top":    False,
    "axes.spines.right":  False,
    "axes.linewidth":     0.8,
    "xtick.major.width":  0.8,
    "ytick.major.width":  0.8,
    "lines.linewidth":    1.3,
    "savefig.dpi":        300,
    "savefig.bbox":       "tight",
    "pdf.fonttype":       42,
    "ps.fonttype":        42,
    "mathtext.default":   "regular",
})

# Okabe-Ito, colourblind-safe
C = {"BORDER": "#0072B2", "SNOWY": "#009E73", "U_MURRAY": "#CC79A7", "KI": "#D55E00"}
M = {"BORDER": "o",       "SNOWY": "s",       "U_MURRAY": "^",       "KI": "D"}
REGION_LABEL = {"BORDER":   "Border Rivers (NSW)",
                "SNOWY":    "Snowy (NSW)",
                "U_MURRAY": "Upper Murray (Vic.)",
                "KI":       "Kangaroo Island (S.A.)"}
GREY = "#4d4d4d"

HO = r"$H_\mathrm{O}$"; HE = r"$H_\mathrm{E}$"
FIS = r"$F_\mathrm{IS}$"; FST = r"$F_\mathrm{ST}$"; AR = r"$A_\mathrm{r}$"

PRETTY = {"KI": "Kangaroo Island", "EUCUMBENE_ABOVE": "Eucumbene above",
          "EUCUMBENE_BELOW": "Eucumbene below", "MITTA_ABOVE": "Mitta above",
          "MITTA_BELOW": "Mitta below", "OVENS": "Ovens",
          "SEVERN_ABOVE": "Severn above", "SEVERN_BELOW": "Severn below",
          "SNOWY": "Snowy", "TENTERFIELD": "Tenterfield", "THREDBO": "Thredbo"}


def save(fig, stem):
    png, pdf = FIGS / f"{stem}.png", FIGS / f"{stem}.pdf"
    fig.savefig(png, dpi=300)
    fig.savefig(pdf)
    plt.close(fig)
    print(f"  wrote {png.name} ({png.stat().st_size:,} B) and {pdf.name} ({pdf.stat().st_size:,} B)")


# ------------------------------------------------------- 95% confidence ellipse
# chi-square 0.95 quantile on 2 degrees of freedom, hard-coded so that no scipy
# dependency is introduced (scipy is not installed in the analysis environment).
CHI2_95_DF2 = 5.991464547107979


def conf_ellipse(ax, x, y, colour, lw=1.1, ls="-", alpha=0.95, zorder=3, label=None):
    """Draw the 95% ellipse of a bivariate normal fitted to (x, y).

    The ellipse is obtained from the eigen-decomposition of the sample
    covariance matrix (ddof = 1): the semi-axes are sqrt(chi2_{0.95,2} * lambda_i)
    and the orientation is the angle of the leading eigenvector.  This is the
    standard 95% concentration ellipse — the contour of constant Mahalanobis
    distance that contains 95% of the fitted distribution — not a confidence
    region for the group mean.  It needs at least three points.
    """
    x = np.asarray(x, float); y = np.asarray(y, float)
    if x.size < 3:
        return None
    cov = np.cov(np.vstack((x, y)), ddof=1)
    if not np.all(np.isfinite(cov)):
        return None
    vals, vecs = np.linalg.eigh(cov)          # ascending
    vals = vals[::-1]; vecs = vecs[:, ::-1]   # leading first
    vals = np.clip(vals, 0.0, None)
    if vals[0] <= 0:
        return None
    w, h = 2.0 * np.sqrt(CHI2_95_DF2 * vals)  # full widths
    ang = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
    e = Ellipse((x.mean(), y.mean()), width=w, height=h, angle=ang,
                facecolor="none", edgecolor=colour, lw=lw, ls=ls, alpha=alpha,
                zorder=zorder, label=label)
    ax.add_patch(e)
    return e


# =============================================================== load out/
print("loading out/ ...")
pop   = pd.read_csv(OUT / "diversity_by_population.csv")
ind   = pd.read_csv(OUT / "diversity_by_individual.csv")
pca   = pd.read_csv(OUT / "pca_scores.csv")
samp  = pd.read_csv(OUT / "samples_used.csv")
fstp  = pd.read_csv(OUT / "fst_pairwise.csv")
fstm  = pd.read_csv(OUT / "fst_matrix.csv", index_col=0)
oldnew= pd.read_csv(OUT / "TableS_old_vs_new.csv")
kinp  = pd.read_csv(OUT / "kinship_pairs.csv")

J   = lambda f: json.loads((OUT / f).read_text())
sfs        = J("sfs.json")
rare       = J("rarefaction.json")
ar         = J("allelic_richness.json")
kin        = J("kinship_summary.json")
polym      = J("polymorphism_matched_n.json")
eigen      = J("pca_eigen.json")
cascade    = J("filter_cascade.json")
lclass     = J("locus_class_recovery.json")
mafsens    = J("maf_sensitivity.json")
ratios     = J("old_vs_new_ratios.json")
locbias    = J("oldnew_locus_bias.json")
jsum       = J("joint_summary.json")
pchk       = J("sensitivity_checks.json")

REG = dict(zip(pop.population, pop.region))
REG["KI"] = "KI"
ind["region"] = ind.population.map(REG)
KI_ORDER = ["KI1", "KI2", "KI3", "KI4", "KI5", "KI6", "KI7", "KI8"]
# Sex and age class at capture, from Hawke et al. (2025) Australian Mammalogy 47, AM24042,
# Table A2 (capture year 2021). Field observations, not derived from the genotype data.
KI_SEX_AGE = {
    "KI1": ("Male", "Juvenile"),  "KI2": ("Female", "Juvenile"),
    "KI3": ("Female", "Adult"),   "KI4": ("Male", "Adult"),
    "KI5": ("Male", "Sub-adult"), "KI6": ("Female", "Adult"),
    "KI7": ("Male", "Juvenile"),  "KI8": ("Female", "Juvenile"),
}
VAR = eigen["variance_pct"]


# ============================================ derived: full-n Ovens folded SFS
def ovens_full_spectrum():
    """Folded SFS of the full n = 19 Ovens sample, by minor allele count out of
    38 gene copies.  out/ keeps only its summary statistics, so it is recomputed
    here from the DArT co-processed report on the retained locus set and checked
    against those stored statistics before use."""
    cache = DERIVED / "ovens_full_sfs.json"
    if cache.exists():
        return json.loads(cache.read_text())
    if not REPORT.exists():
        print("  ! DArT report not found; full-n Ovens spectrum unavailable")
        return None
    s = samp[(samp.population == "OVENS") & (samp.included == 1)]
    cols = [0] + [26 + int(c) for c in s.col_index]
    df = pd.read_csv(REPORT, skiprows=6, usecols=cols, low_memory=False)
    keep = set(pd.read_csv(OUT / "loci_final.csv",
                           usecols=["AlleleID", "retained"]).query("retained == 1").AlleleID)
    d = df[df.iloc[:, 0].isin(keep)]
    raw = d.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    # DArT one-row SNP report coding: 0 = hom reference, 1 = hom SNP, 2 = heterozygote
    dose = np.where(raw == 1, 2.0, np.where(raw == 2, 1.0, raw))
    n = dose.shape[1]
    p = dose.sum(axis=1) / (2 * n)
    f = np.minimum(p, 1 - p)
    poly = f > 0
    mac = np.round(f[poly] * 2 * n).astype(int)
    counts = np.bincount(mac, minlength=n + 1)[1:n + 1]
    exp_np, exp_mf = sfs["OVENS_full"]["n_polymorphic"], sfs["OVENS_full"]["mean_folded_maf"]
    assert int(poly.sum()) == exp_np, (poly.sum(), exp_np)
    assert abs(float(f[poly].mean()) - exp_mf) < 1e-9, (f[poly].mean(), exp_mf)
    out = {"n": n, "gene_copies": 2 * n, "n_polymorphic": int(poly.sum()),
           "mean_folded_maf": float(f[poly].mean()),
           "mac_counts": {str(i + 1): int(c) for i, c in enumerate(counts)},
           "mac_proportions": {str(i + 1): float(c / poly.sum()) for i, c in enumerate(counts)},
           "validated_against": {"out/sfs.json OVENS_full n_polymorphic": exp_np,
                                 "out/sfs.json OVENS_full mean_folded_maf": exp_mf}}
    cache.write_text(json.dumps(out, indent=1))
    print(f"  recomputed + validated full-n Ovens spectrum -> {cache.name}")
    return out


# =================================================================== FIGURE 2
def panel_tag(ax, tag, x=0.0, y=1.015):
    """Bare panel identifier, outside the plotting area at the top-left corner.

    House style: no titles, no subheadings, no in-panel annotations.  The panel
    identifier is a bare letter in parentheses only, so that the captions can
    refer to '(a)' and '(b)'; everything the figure used to say in words now
    lives in the caption.
    """
    ax.text(x, y, tag, transform=ax.transAxes, fontsize=9.5, fontweight="bold",
            ha="left", va="bottom", clip_on=False)


def figure2():
    print("Figure 2 PCA ...")
    fig = plt.figure(figsize=(7.4, 4.1))
    gs = fig.add_gridspec(1, 2, wspace=0.26)

    ki   = pca[pca.population == "KI"]
    main = pca[pca.population != "KI"]

    def scatter(ax, xk, yk):
        for reg in ("BORDER", "SNOWY", "U_MURRAY"):
            g = main[main.region == reg]
            ax.scatter(g[xk], g[yk], s=17, marker=M[reg], facecolor=C[reg],
                       edgecolor="white", linewidth=0.25, alpha=0.85, zorder=2,
                       label=REGION_LABEL[reg])
            # 95% ellipse for the regional group (n = 79, 99, 36)
            conf_ellipse(ax, g[xk], g[yk], C[reg], lw=1.0, ls="-", alpha=0.9, zorder=3)
        ax.scatter(ki[xk], ki[yk], s=52, marker=M["KI"], facecolor=C["KI"],
                   edgecolor="black", linewidth=0.6, zorder=5,
                   label=REGION_LABEL["KI"])
        # 95% ellipse for KI; dashed, because n = 8 makes it imprecise
        conf_ellipse(ax, ki[xk], ki[yk], C["KI"], lw=1.2, ls=(0, (4, 2)),
                     alpha=0.95, zorder=4)
        ax.axhline(0, color="#cccccc", lw=0.6, zorder=0)
        ax.axvline(0, color="#cccccc", lw=0.6, zorder=0)

    # ---- panel (a) PC1 x PC2
    axA = fig.add_subplot(gs[0, 0])
    lo, hi = eigen["overlap"]["PC1"]["mainland_range"]
    axA.axvspan(lo, hi, color="#bbbbbb", alpha=0.20, zorder=0, lw=0)
    scatter(axA, "PC1", "PC2")
    axA.set_xlabel(f"PC1 ({VAR[0]:.2f}% of variance)")
    axA.set_ylabel(f"PC2 ({VAR[1]:.2f}% of variance)")
    panel_tag(axA, "(a)")

    # ---- panel (b) PC2 x PC3
    axB = fig.add_subplot(gs[0, 1])
    scatter(axB, "PC2", "PC3")
    axB.set_xlabel(f"PC2 ({VAR[1]:.2f}% of variance)")
    axB.set_ylabel(f"PC3 ({VAR[2]:.2f}% of variance)")
    panel_tag(axB, "(b)")

    handles = [Line2D([0], [0], marker=M[r], color="none", markerfacecolor=C[r],
                      markeredgecolor="white", markersize=6, label=REGION_LABEL[r])
               for r in ("BORDER", "SNOWY", "U_MURRAY")]
    handles.append(Line2D([0], [0], marker="D", color="none", markerfacecolor=C["KI"],
                          markeredgecolor="black", markersize=7.5,
                          label=REGION_LABEL["KI"]))
    fig.legend(handles=handles, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.075),
               handletextpad=0.5, columnspacing=1.8)
    save(fig, "Figure_2_PCA")


# =================================================================== FIGURE 3
def figure3():
    print("Figure 3 individual diversity ...")
    order = ["KI"] + list(pop[pop.population != "KI"].sort_values("Ho", ascending=False).population)
    xpos = {p: i for i, p in enumerate(order)}
    rng = np.random.default_rng(7)

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.6, 4.3))
    fig.subplots_adjust(wspace=0.30)

    ki_max_ho = float(ind.loc[ind.population == "KI", "Ho_ind"].max())

    # ---- (a) population H_O with individuals overlaid
    for p in order:
        x = xpos[p]; reg = REG[p]
        g = ind[ind.population == p]
        axA.scatter(x + rng.uniform(-0.22, 0.22, len(g)), g.Ho_ind, s=11,
                    marker=M[reg], facecolor=C[reg], edgecolor="none", alpha=0.55, zorder=2)
        r = pop[pop.population == p].iloc[0]
        axA.errorbar(x, r.Ho, yerr=r.Ho_SE, fmt="_", color="black", markersize=17,
                     markeredgewidth=1.7, elinewidth=1.1, capsize=2.6, zorder=6)
        axA.plot([x - 0.30, x + 0.30], [r.He_unbiased] * 2, color=GREY, lw=1.1,
                 ls=(0, (3, 2)), zorder=5)
    axA.axhline(ki_max_ho, color=C["KI"], lw=0.9, ls=":", zorder=1)
    axA.set_xticks(range(len(order)))
    axA.set_xticklabels([PRETTY[p] for p in order], rotation=48, ha="right")
    axA.set_ylabel("Observed heterozygosity, " + HO)
    axA.set_xlim(-0.7, len(order) - 0.3)
    panel_tag(axA, "(a)")

    # ---- (b) individual F in the mainland reference frame
    mmax = jsum["individuals"]["mainland_F_uni_mainland_frame_max"]
    mmean = jsum["individuals"]["mainland_F_uni_mainland_frame_mean"]
    for p in order:
        x = xpos[p]; reg = REG[p]
        g = ind[ind.population == p]
        axB.scatter(x + rng.uniform(-0.22, 0.22, len(g)), g.F_uni_mainland, s=11,
                    marker=M[reg], facecolor=C[reg], edgecolor="none",
                    alpha=0.85 if p == "KI" else 0.55, zorder=3 if p == "KI" else 2)
    axB.axhline(mmax, color=GREY, lw=0.9, ls="--", zorder=1)
    axB.axhline(mmean, color=GREY, lw=0.7, ls=":", zorder=1)
    axB.axhline(0, color="#cccccc", lw=0.7, zorder=0)
    axB.set_xticks(range(len(order)))
    axB.set_xticklabels([PRETTY[p] for p in order], rotation=48, ha="right")
    axB.set_ylabel(r"Individual inbreeding $F_\mathrm{UNI}$ (mainland frame)")
    axB.set_xlim(-0.7, len(order) - 0.3)
    panel_tag(axB, "(b)")

    handles = [
        Line2D([0], [0], marker="_", color="black", lw=0, markersize=13,
               markeredgewidth=1.7, label="population " + HO + " ± SE"),
        Line2D([0], [0], color=GREY, lw=1.1, ls=(0, (3, 2)), label="population " + HE),
    ]
    axA.legend(handles=handles, loc="lower left", fontsize=7.4, handlelength=1.8,
               bbox_to_anchor=(0.0, 0.0))
    # reference lines labelled directly, away from the data 
    ytop = axA.get_ylim()[1]
    axA.annotate("highest KI individual", xy=(0.5, ki_max_ho), xytext=(-0.4, ytop - 0.006),
                 color=C["KI"], fontsize=7.2, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", color=C["KI"], lw=0.6, relpos=(0.15, 0.0)))
    xr = len(order) - 0.25
    axB.text(xr, mmax, "mainland\nmaximum", color=GREY, fontsize=7.2, ha="left", va="center",
             clip_on=False)
    axB.text(xr, mmean, "mainland\nmean", color=GREY, fontsize=7.2, ha="left", va="center",
             clip_on=False)
    save(fig, "Figure_3_diversity_individual")


# =================================================================== FIGURE 4
def figure4(ovens_full):
    print("Figure 4 folded SFS at matched n ...")
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.2, 3.5),
                                   gridspec_kw=dict(width_ratios=[1.45, 1.0], wspace=0.62))

    mac = [str(i) for i in range(1, 9)]
    x = np.arange(1, 9) / 16.0
    ki_p = np.array([sfs["KI"]["mac_proportions"][k] for k in mac])
    env_pops = [k[:-len("_rarefied_n8")] for k in sfs if k.endswith("_rarefied_n8")]
    print(f"  mainland envelope from {len(env_pops)} populations: {env_pops}")
    env = np.array([[sfs[f"{p}_rarefied_n8"]["mac_proportions_mean"][k] for k in mac]
                    for p in env_pops])

    axA.fill_between(x, env.min(0), env.max(0), color=C["SNOWY"], alpha=0.22, lw=0,
                     zorder=1, label="mainland envelope, rarefied to n = 8")
    axA.plot(x, env.mean(0), color=C["SNOWY"], lw=1.5, marker="s", ms=4.2, zorder=3,
             label="mainland mean, n = 8")
    axA.plot(x, ki_p, color=C["KI"], lw=1.8, marker="D", ms=5.0, zorder=4,
             label="Kangaroo Island, n = 8")
    handles_extra = []
    if ovens_full:
        nfull = ovens_full["n"]
        xf = np.arange(1, nfull + 1) / (2 * nfull)
        yf = np.array([ovens_full["mac_proportions"][str(i)] for i in range(1, nfull + 1)])
        axA.plot(xf, yf, color=GREY, lw=1.0, ls="--", marker=".", ms=3.0, zorder=2,
                 label="Ovens, full n = 19 (unmatched)")
        axA.axvline(1 / 16, color="#999999", lw=0.7, ls=":", zorder=0)
        handles_extra.append(Line2D([0], [0], color="#999999", lw=0.7, ls=":",
                                    label="smallest folded MAF at n = 8 (1/16)"))
    axA.set_xlabel("Folded minor allele frequency")
    axA.set_ylabel("Proportion of polymorphic loci")
    panel_tag(axA, "(a)")

    # ---- (b) decomposition of the published KI-Ovens gap
    vals = [("Ovens, full n = 19\n(unmatched)", sfs["OVENS_full"]["mean_folded_maf"], GREY),
            ("mainland, rarefied\nto n = 8", float(np.mean([sfs[f"{p}_rarefied_n8"]["mean_folded_maf"]
                                                            for p in env_pops])), C["SNOWY"]),
            ("Kangaroo Island,\nn = 8", sfs["KI"]["mean_folded_maf"], C["KI"])]
    ypos = np.arange(len(vals))[::-1]
    for y, (lab, v, col) in zip(ypos, vals):
        axB.barh(y, v, height=0.52, color=col, alpha=0.9, zorder=2)
    axB.set_yticks(ypos)
    axB.set_yticklabels([v[0] for v in vals], fontsize=7.4, linespacing=1.25)
    axB.set_xlim(0, 0.30)
    axB.set_ylim(-0.6, len(vals) - 0.4)
    axB.set_xlabel("Mean minor allele frequency of polymorphic loci")
    panel_tag(axB, "(b)")

    h, _ = axA.get_legend_handles_labels()
    fig.legend(handles=h + handles_extra, loc="lower center", ncol=3,
               bbox_to_anchor=(0.5, -0.16), handletextpad=0.7, columnspacing=1.8,
               labelspacing=0.45)
    save(fig, "Figure_4_SFS_matched_n")


# ================================================================== FIGURE S1
def figure_S2_rarefaction():
    print("Figure S2 rarefaction ...")
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.0))
    fig.subplots_adjust(wspace=0.40)
    axA, axB, axC = axes
    levels = [5, 8, 10, 15, 20]
    kiobs = rare["KI_observed"]

    for p, d in rare["by_pop"].items():
        reg = REG[p]
        ns = [n for n in levels if f"n{n}" in d] + [d["n_full"]]
        he = [d[f"n{n}"]["He_mean"] for n in levels if f"n{n}" in d] + [d["full"]["He"]]
        sd = [d[f"n{n}"]["He_sd"] for n in levels if f"n{n}" in d] + [0.0]
        axA.errorbar(ns, he, yerr=sd, color=C[reg], marker=M[reg], ms=3.4, lw=1.0,
                     elinewidth=0.8, capsize=2, alpha=0.9)
        npl = [d[f"n{n}"]["n_poly_mean"] for n in levels if f"n{n}" in d] + [d["full"]["n_poly"]]
        nsd = [d[f"n{n}"]["n_poly_sd"] for n in levels if f"n{n}" in d] + [0.0]
        axB.errorbar(ns, npl, yerr=nsd, color=C[reg], marker=M[reg], ms=3.4, lw=1.0,
                     elinewidth=0.8, capsize=2, alpha=0.9)

    for ax, val in ((axA, kiobs["He"]), (axB, kiobs["n_poly"])):
        ax.axhline(val, color=C["KI"], ls="--", lw=1.1, zorder=1)
        ax.scatter([8], [val], marker="D", s=46, color=C["KI"], edgecolor="black",
                   linewidth=0.6, zorder=6)
    axA.set_xlabel("Subsample size (individuals)"); axA.set_ylabel("Expected heterozygosity, " + HE)
    axB.set_xlabel("Subsample size (individuals)"); axB.set_ylabel("Polymorphic loci")
    panel_tag(axA, "(a)"); panel_tag(axB, "(b)")

    gs_ = [2, 4, 6, 8, 10, 12, 14, 16]
    for p, cur in ar["curve"].items():
        reg = REG[p]
        y = [cur[str(g)] for g in gs_]
        if p == "KI":
            axC.plot(gs_, y, color=C["KI"], lw=1.9, marker="D", ms=4.0, zorder=6)
        else:
            axC.plot(gs_, y, color=C[reg], lw=0.9, marker=M[reg], ms=2.8, alpha=0.75)
    axC.set_xlabel("Gene copies sampled, g")
    axC.set_ylabel("Rarefied allelic richness, " + AR)
    panel_tag(axC, "(c)")

    handles = [Line2D([0], [0], color=C[r], marker=M[r], ms=4, lw=1.1, label=REGION_LABEL[r])
               for r in ("BORDER", "SNOWY", "U_MURRAY")]
    handles.append(Line2D([0], [0], color=C["KI"], marker="D", ms=5, lw=1.6,
                          label=REGION_LABEL["KI"]))
    handles.append(Line2D([0], [0], color=C["KI"], ls="--", lw=1.1,
                          label="observed KI value, (a) and (b)"))
    fig.legend(handles=handles, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.16),
               handletextpad=0.5, columnspacing=1.6, labelspacing=0.45)
    save(fig, "Figure_S2_rarefaction")


# ================================================================== FIGURE S2
def figure_S1_kinship():
    print("Figure S1 kinship ...")
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.2, 3.3),
                                   gridspec_kw=dict(width_ratios=[1.25, 1.0], wspace=0.30))
    six = kin["empirical_null_n_ge_19"]["pops"]
    full_null = kinp[(kinp.within_pop == 1) & (kinp.population_i.isin(six))]["relatedness_scale"].to_numpy()
    assert len(full_null) == kin["empirical_null_n_ge_19"]["n_pairs"], len(full_null)
    sim = pchk["A_relatedness"]["simulation"]["by_relationship"]
    first_lo = min(sim["full-sib"]["grm_ci"][0], sim["parent-offspring"]["grm_ci"][0])
    first_hi = max(sim["full-sib"]["grm_ci"][1], sim["parent-offspring"]["grm_ci"][1])
    half_lo, half_hi = sim["half-sib"]["grm_ci"]
    ki_vals = np.array(kin["KI"]["values"], float)
    m8 = kin["matched_n8_null"]["kinship"]

    axA.hist(full_null, bins=60, color="#b8b8b8", edgecolor="none", zorder=1,
             label="mainland within-population pairs, six populations with n ≥ 19")
    axA.axvspan(m8["p05"], m8["p95"], color=C["SNOWY"], alpha=0.20, lw=0, zorder=2,
                label="matched n = 8 null, 5th–95th percentile")
    extra = []
    for v, ls, lab in ((m8["p95"], "--", "95th percentile"), (m8["p99"], "-.", "99th percentile"),
                       (m8["max"], ":", "maximum")):
        axA.axvline(v, color=C["SNOWY"], lw=1.0, ls=ls, zorder=3)
        extra.append(Line2D([0], [0], color=C["SNOWY"], lw=1.0, ls=ls,
                            label=f"matched n = 8 null, {lab}"))
    yr = axA.get_ylim()[1]
    axA.set_ylim(0, yr * 1.30)
    axA.scatter(ki_vals, np.full_like(ki_vals, yr * 1.13), marker="D", s=26,
                color=C["KI"], edgecolor="black", linewidth=0.4, zorder=6,
                label="the 28 KI pairs")
    axA.set_xlabel("Pairwise relatedness (Yang et al. 2010)")
    axA.set_ylabel("Number of pairs")
    panel_tag(axA, "(a)")

    o = np.argsort(ki_vals)
    axB.axhspan(m8["p05"], m8["p95"], color=C["SNOWY"], alpha=0.20, lw=0, zorder=1)
    axB.axhline(m8["p95"], color=C["SNOWY"], lw=1.0, ls="--", zorder=2)
    axB.axhline(m8["max"], color=C["SNOWY"], lw=1.0, ls=":", zorder=2)
    axB.axhspan(first_lo, first_hi, facecolor="none", edgecolor=GREY, hatch="////", lw=0, zorder=1)
    axB.axhspan(half_lo, half_hi, facecolor="none", edgecolor=GREY, hatch="....", lw=0, zorder=1)
    axB.scatter(np.arange(28), ki_vals[o], marker="D", s=24, color=C["KI"],
                edgecolor="black", linewidth=0.4, zorder=5)
    axB.set_xlabel("KI pair, ranked")
    axB.set_ylabel("Pairwise relatedness")
    axB.set_xlim(-1, 29)
    axB.set_ylim(-0.52, 0.40)
    panel_tag(axB, "(b)")

    h, _ = axA.get_legend_handles_labels()
    from matplotlib.patches import Patch
    h = h + extra + [Patch(facecolor="none", edgecolor=GREY, hatch="////",
                           label="simulated first-degree pairs, 95% range"),
                     Patch(facecolor="none", edgecolor=GREY, hatch="....",
                           label="simulated half-sibs, 95% range")]
    fig.legend(handles=h, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.28),
               handletextpad=0.7, columnspacing=2.0, labelspacing=0.45)
    save(fig, "Figure_S1_kinship")


# ================================================================== FIGURE S3
if __name__ == "__main__":
    ov = ovens_full_spectrum()
    figure2()
    figure3()
    figure4(ov)
    figure_S1_kinship()
    figure_S2_rarefaction()
    print("done.")

"""Generate publication figures + LaTeX tables for the SPION-vs-X-ray manuscript.

Reads the COMPLETED results on disk and regenerates every paper figure and table:

  Figures  (paper/figures/*.pdf  [vector]  +  docs/assets/*.png  [dashboard])
    fig_physics      mu(E) + 70/90 kVp spectra; monoenergetic delta-HU
    fig_recon        Study A phantom, EID/PCD x three cell densities, plus one noisy scan
    fig_cnr          object CNR from one scan, Study A and Study B, Rose 5
    fig_spectral     ideal-observer iron CNR vs kVp per Al filter (optimum.json)
    fig_3d           rabbit slice: EID, PCD, iron only

  Tables  (paper/tables/*.tex, booktabs)
    tab_composition, tab_loading_density, tab_thresholds (Rose-5 limits), tab_cnr

Detectability is read from results/single_scan/ (scripts/run_single_scan_cnr.py): one
scan per cell, object-level noise measured inside that image. Run from src/.
"""
from __future__ import annotations
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib import patheffects
from matplotlib import gridspec
import numpy as np

import conrad_backend
from config import (tumor_iron_conc, FE_FRACTION, DELIVERED_AT_10_MG, TUMOR_VOLUME_CM3, PAA_MASS_FRAC_BY_FORMULATION,
                    CELLULAR_LOADING, CELL_DENSITY_LEVELS, cfe_from_loading,
                    nanoparticle_conc_from_fe, STUDY_B_VESSEL_LEVELS,
                    VESSEL_VOLUME_FRACTION, DOSE_LEVELS)

REPO = conrad_backend.REPO_ROOT
FIGDIR = str(REPO / "paper" / "figures")
DASHDIR = str(REPO / "docs" / "assets")
TABDIR = str(REPO / "paper" / "tables")
SCAN = str(REPO / "results" / "single_scan")     # object CNR from ONE scan
TEXT_W = 6.75                                    # SPIE text width [in]: print size = figure size
for d in (FIGDIR, DASHDIR, TABDIR):
    os.makedirs(d, exist_ok=True)

# ----------------------------------------------------------------------------
# Global style: clean, legible, colorblind-safe (Okabe-Ito derived).
# ----------------------------------------------------------------------------
plt.rcParams.update({
    # Figures are drawn at their printed size, so these are real point sizes on paper.
    # Text matches the manuscript: Computer Modern at 10 pt (spie.cls, 10pt body).
    "font.size": 10, "font.family": "serif", "font.serif": ["cmr10", "Computer Modern Roman"],
    "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": False,
    "axes.labelsize": 10, "axes.titlesize": 10,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 10, "legend.title_fontsize": 10,
    "axes.grid": True, "grid.alpha": 0.3, "grid.linewidth": 0.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 150, "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "savefig.dpi": 300,
    "legend.frameon": False, "axes.linewidth": 0.8, "legend.handlelength": 1.6,
    "pdf.fonttype": 42,
})
FS = 10                # the one text size used for every label, legend and annotation
# Colours: FAU / Technische Fakultaet palette as used by the PRL website and agent-m (look.css).
FAU_BLUE = "#04316a"   # FAU blue
FAU_DARK = "#041e42"   # FAU dark blue
TF_METAL = "#8c9fb1"   # TechFak metallic
BLUE_62 = "#627ea2"    # FAU blue, 62 %
FAU_RED = "#c50f3c"    # FAU red (website)
FAU_GREEN = "#7bb725"  # green (website)
FAU_CYAN = "#18b4f1"   # light blue (website)
FAU_YELLOW = "#fdb735" # yellow (website)
MUTED = "#5b6b7d"      # muted text/grey (agent-m)
EID_C = FAU_BLUE       # energy-integrating
PCD_C = FAU_RED        # photon-counting
OPT_C = FAU_GREEN      # optimum spectrum
BASE_C = TF_METAL      # baseline spectrum
ROSE_C = FAU_CYAN      # Rose threshold


def _save(fig, name, png=True):
    fig.savefig(f"{FIGDIR}/{name}.pdf")
    if png:
        fig.savefig(f"{DASHDIR}/{name}.png", dpi=200)
    plt.close(fig)
    print(f"[fig] {name}.pdf" + (f" + {name}.png" if png else ""))


def _load(path):
    with open(path) as f:
        return json.load(f)


def _bone_off(rows):
    """Only bone=False cells (bone=True is degenerate, see module docstring)."""
    return [r for r in rows if not r["with_bone"]]


def _spec_label(kvp, filters):
    """Human-readable spectrum label, e.g. '70 kVp / Al 1.0'."""
    mat, mm = filters[0]
    sym = {"aluminium": "Al", "aluminum": "Al", "copper": "Cu"}.get(mat, mat)
    return f"{float(kvp):.0f} kVp / {sym} {float(mm):.1f}"


# ============================================================================
# FIGURE 1 -- physics: mu(E) + spectra, and mono dHU vs c_Fe
# ============================================================================
def fig_physics():
    import materials
    import spectrum as spec

    E = np.arange(20.0, 120.01, 0.5)
    mu_soft = materials.linear_attenuation_soft(E)
    ox = materials.oxide_contrast_massatten(E)                 # cm^2/g per g Fe
    # tumor mu at a representative iron load (1 mg Fe/ml == 1e-3 g/cm^3)
    mu_tumor1 = mu_soft + 1e-3 * ox
    mu_tumor10 = mu_soft + 10e-3 * ox

    opt = _load(str(REPO / "results" / "spectral" / "optimum.json"))
    opt_kvp = float(opt["kvp"]); opt_filters = [tuple(x) for x in opt["filters"]]
    bas = opt["baseline"]
    bas_kvp = float(bas["kvp"]); bas_filters = [tuple(x) for x in bas["filters"]]
    opt_lab = "70 kVp (optimum)"
    bas_lab = "90 kVp (baseline)"

    E70, f70 = spec.conrad_spectrum(opt_kvp)
    f70 = spec.apply_filters(E70, f70, opt_filters)            # current optimum
    E90, f90 = spec.conrad_spectrum(bas_kvp)
    f90 = spec.apply_filters(E90, f90, bas_filters)            # baseline
    f70n = f70 / f70.max()
    f90n = f90 / f90.max()

    fig = plt.figure(figsize=(TEXT_W, 2.75))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.25, 1.0], wspace=0.62)

    # (a) attenuation + spectra
    ax = fig.add_subplot(gs[0])
    ax.plot(E, mu_soft, color=MUTED, lw=2, label="soft tissue")
    ax.plot(E, mu_tumor1, color=PCD_C, lw=2.0, ls=":", label=r"tumor, 1 mg Fe/ml")
    ax.plot(E, mu_tumor10, color=PCD_C, lw=1.8, ls="--", label=r"tumor, 10 mg Fe/ml")
    ax.set_xlabel("energy [keV]")
    ax.set_ylabel(r"linear attenuation $\mu$ [cm$^{-1}$]")
    ax.set_yscale("log")
    ax.set_xlim(20, 120)
    ax.set_title("(a) Attenuation and spectra", loc="left")
    ax.set_yticks([0.2, 0.3, 0.5, 1.0]); ax.set_yticklabels(["0.2", "0.3", "0.5", "1.0"])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

    axr = ax.twinx()
    axr.grid(False)
    axr.fill_between(E70, 0, f70n, color=OPT_C, alpha=0.18)
    axr.plot(E70, f70n, color=OPT_C, lw=1.2, label=opt_lab)
    axr.plot(E90, f90n, color=BASE_C, lw=1.2, ls="-", label=bas_lab)
    axr.set_ylabel("normalized photon flux")
    axr.set_ylim(0, 2.0); axr.set_yticks([0, 0.5, 1.0])
    axr.spines["top"].set_visible(False)
    # Split the legend into the empty upper band so it clears the curves and spectra:
    # the three attenuation curves on top, the two spectra just below them.
    hc = ax.get_legend_handles_labels(); hs = axr.get_legend_handles_labels()
    leg_c = axr.legend(hc[0], hc[1], loc="upper right", bbox_to_anchor=(1.0, 1.0),
                       fontsize=FS, labelspacing=0.2, borderaxespad=0.3)
    axr.add_artist(leg_c)
    axr.legend(hs[0], hs[1], loc="upper right", bbox_to_anchor=(1.0, 0.66),
               fontsize=FS, labelspacing=0.2, borderaxespad=0.3)

    # (b) mono dHU vs c_Fe at 3 mono energies
    axb = fig.add_subplot(gs[1])
    cfe = np.linspace(0, 10, 60)
    for Emono, col in ((40.0, FAU_CYAN), (60.0, BLUE_62), (80.0, FAU_DARK)):
        mu_w = float(materials.linear_attenuation_soft(np.array([Emono]))[0])
        oxm = float(materials.oxide_contrast_massatten(np.array([Emono]))[0])
        dHU = 1000.0 * (1e-3 * cfe * oxm) / mu_w
        axb.plot(cfe, dHU, color=col, lw=1.8, label=f"{Emono:.0f} keV")
    axb.set_xlabel(r"tumor iron $c_{\mathrm{Fe}}$ [mg Fe/ml]")
    axb.set_ylabel(r"iron contrast $\Delta$HU")
    axb.legend(title="energy", title_fontsize=FS)
    axb.set_title("(b) Monoenergetic contrast", loc="left")

    _save(fig, "fig_physics")
    # headline: dHU at 60 keV for 1 mg Fe/ml
    mu_w60 = float(materials.linear_attenuation_soft(np.array([60.0]))[0])
    ox60 = float(materials.oxide_contrast_massatten(np.array([60.0]))[0])
    return 1000.0 * (1e-3 * 1.0 * ox60) / mu_w60


# ============================================================================
# Recon helpers (live CONRAD)
# ============================================================================
def _to_hu(img, sp, roi_mm=8.0):
    N = img.shape[0]
    yy, xx = np.mgrid[0:N, 0:N]
    c = N / 2.0
    bg = ((xx - c) ** 2 + (yy - c) ** 2) < (roi_mm / sp) ** 2
    mu_w = float(np.median(img[bg]))
    return 1000.0 * (img - mu_w) / mu_w, c


def _bh_recon(acc, det, geo, rf, seed=None):
    """Recon of one noisy scan (seed) or of the noise-free data (seed=None)."""
    import conrad_ct
    bh = rf.bh_poly_for(acc, det)
    return conrad_ct.fbp(rf.line_integral(acc, det, seed or 0, bh, noiseless=seed is None), geo)


# ============================================================================
# FIGURE -- phantom recon: EID/PCD rows x three densities (noise-free) + one scan
# ============================================================================
def fig_recon():
    import conrad_ct
    import conrad_phantom
    import conrad_project as cp
    import run_detectability as rf

    opt = _load(str(REPO / "results" / "spectral" / "optimum.json"))
    kvp = float(opt["kvp"]); filters = [tuple(x) for x in opt["filters"]]
    edges = tuple(opt["pcd_bin_edges_kev"])
    dens = [("1e8", r"$10^{8}$"), ("3e8", r"$3{\times}10^{8}$"), ("1e9", r"$10^{9}$")]

    WIN = 40
    fig, ax = plt.subplots(2, 4, figsize=(TEXT_W, 3.5), gridspec_kw=dict(
        wspace=0.03, hspace=0.03, left=0.035, right=0.90, top=0.87, bottom=0.01))
    for j, (dk, lab) in enumerate(dens):
        _, inserts = conrad_phantom.build_phantom(loading=True, with_bone=False,
                                                  density=CELL_DENSITY_LEVELS[dk])
        geo = conrad_ct.fan_geometry(n_pix=512, short_scan=True)
        base, geo = cp.project_base_materials(inserts, geo)
        sp = geo["voxel_mm"]
        acc = rf.polychromatic_accumulators(base, kvp=kvp, filters=filters,
                                            n0=DOSE_LEVELS["high"], bin_edges=edges)
        cols = [(j, None, lab + " cells/cm$^3$\n(noise-free)")]
        if dk == "1e9":
            cols.append((3, 7, lab + " cells/cm$^3$\n(one scan)"))
        for jj, seed, title in cols:
            for i, det in enumerate(("EID", "PCD")):
                hu, c = _to_hu(_bh_recon(acc, det, geo, rf, seed), sp)
                a = ax[i, jj]
                im = a.imshow(hu, cmap="gray", vmin=-WIN, vmax=WIN)
                h = 84.0 / sp
                a.set_xlim(c - h, c + h); a.set_ylim(c + h, c - h); a.axis("off")
                if i == 0:
                    a.set_title(title, fontsize=FS)
                if jj == 0:
                    a.text(-0.06, 0.5, det, transform=a.transAxes, rotation=90,
                           va="center", ha="center", fontsize=FS, fontweight="bold")
                if i == 0 and jj == 2:
                    for ins in inserts:
                        if ins.get("c_fe", 0) and ins["c_fe"] > 0:
                            cx, cy = ins["center_mm"]
                            k = 0.65                     # label inside the ring
                            a.text(k * cx / sp + c, k * cy / sp + c, f"{ins['c_fe']:.1f}",
                                   color=FAU_YELLOW, fontsize=8, ha="center", va="center",
                                   path_effects=[patheffects.withStroke(linewidth=1.2, foreground="black")])
    cax = fig.add_axes([0.915, 0.12, 0.015, 0.66])
    fig.colorbar(im, cax=cax).set_label("HU")
    _save(fig, "fig_recon")


# ============================================================================
# FIGURE -- object-level CNR from one scan: Study A (left) and Study B (right)
# ============================================================================
def fig_cnr():
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_W, 3.0), sharey=True,
                             gridspec_kw=dict(wspace=0.06))
    for ax, st, xk in ((axes[0], "a", "c_fe"), (axes[1], "b", "c_fe")):
        rows = _bone_off(_load(f"{SCAN}/study_{st}_optimum.json")["rows"])
        for det, col, mk in (("EID", EID_C, "o"), ("PCD", PCD_C, "s")):
            for dose, fill in (("high", col), ("low", "white")):
                rr = sorted([r for r in rows if r["detector"] == det and r["dose"] == dose],
                            key=lambda r: r[xk])
                ax.plot([r[xk] for r in rr], [r["cnr_obj"] for r in rr], mk, color=col,
                        mfc=fill, ms=3.6, mew=0.9, zorder=3, ls="-", lw=0.7, label=f"{det}, {dose} dose")
        ax.axhline(5, color=ROSE_C, lw=1.4, ls="--", zorder=1)
        ax.set_yscale("log"); ax.set_ylim(0.2, 150)
        ax.set_yticks([0.5, 1, 2, 5, 10, 20, 50, 100])
        ax.set_yticklabels(["0.5", "1", "2", "5", "10", "20", "50", "100"])
        ax.minorticks_off()
    a, b = axes
    a.set_xscale("log"); a.set_xlim(0.07, 10)
    a.set_xticks([0.1, 0.2, 0.5, 1, 2, 5, 10])
    a.set_xticklabels(["0.1", "0.2", "0.5", "1", "2", "5", "10"]); a.minorticks_off()
    # reference dose: 6 mg of whole particles in the tumor -> iron via the coating fraction
    c_np = DELIVERED_AT_10_MG / TUMOR_VOLUME_CM3
    ref = sorted(c_np * FE_FRACTION * (1 - p) for p in PAA_MASS_FRAC_BY_FORMULATION.values())
    a.axvspan(*ref, color=MUTED, alpha=0.18, lw=0, zorder=0)
    a.text(0.32, 120, "reference dose", rotation=90, fontsize=FS, ha="right", va="top",
           color=MUTED)
    a.text(6.0, 5.4, "Rose CNR = 5", color=ROSE_C, fontsize=FS, ha="center", va="bottom")
    a.set_xlabel(r"tumor iron $c_{\mathrm{Fe}}$ [mg Fe/ml]")
    a.set_ylabel("object CNR (one scan)")
    a.set_title("(a) Study A: cellular uptake", loc="left")
    b.set_xlim(0.4, 1.6)
    b.set_xticks([0.5, 0.7, 0.9, 1.1, 1.3, 1.5])
    b.set_xticklabels(["5", "7", "9", "11", "13", "15"])
    b.set_xlabel("vessel-local iron [mg Fe/ml]")
    b.set_title("(b) Study B: vascular injection", loc="left")
    b.legend(loc="lower right", ncol=1)
    _save(fig, "fig_cnr")


# ============================================================================
# FIGURE -- spectral sweep: ideal-observer CNR vs kVp per Al filter, EID vs PCD
# ============================================================================
def fig_spectral():
    """Analytic ideal-observer iron CNR (optimum.json), shared y-axis."""
    opt = _load(str(REPO / "results" / "spectral" / "optimum.json"))
    table = opt["cnr_table"]
    okv, ofl = float(opt["kvp"]), opt["filter"]
    filters = ["Al1.0", "Al2.5", "Al5.0", "Al8.0"]
    kvps = sorted(float(k) for k in table[filters[0]])
    fig, axes = plt.subplots(1, 2, figsize=(TEXT_W, 2.6), sharey=True,
                             gridspec_kw=dict(wspace=0.06))
    cmap = [FAU_BLUE, FAU_RED, FAU_GREEN, FAU_CYAN, FAU_YELLOW, TF_METAL][:len(filters)]
    for ax, det, t in zip(axes, ("EID", "PCD"), "ab"):
        for fl, col, mk in zip(filters, cmap, "os^D"):
            ax.plot(kvps, [table[fl][str(int(k))][det] for k in kvps], mk + "-",
                    color=col, ms=3.2, lw=1.2, label=fl.replace("Al", "") + " mm Al")
        ax.set_xlabel("tube voltage [kVp]"); ax.set_xticks(kvps); ax.set_ylim(0, 0.33)
        ax.set_title(f"({t}) {det}", loc="left")
    axes[0].set_ylabel("ideal-observer CNR per ray")
    axes[0].legend(title="added filter", title_fontsize=FS, ncol=2, loc="lower left")
    v = table[ofl][str(int(okv))]["PCD"]
    axes[1].annotate("optimum: 70 kVp, 1 mm Al", xy=(okv + 0.6, v + 0.004), xytext=(80, v + 0.027),
                     fontsize=FS, color=PCD_C, va="center",
                     arrowprops=dict(arrowstyle="->", color=PCD_C, lw=1.0))
    _save(fig, "fig_spectral")
    return v


def pcd_gain():
    """PCD/EID CNR ratio per spectrum, high dose, bone off. Uses the voxel noise of the one
    scan: same resolution in both detectors, and far more samples than the object noise."""
    out = {}
    for n in ("optimum", "baseline"):
        for st in "ab":
            q = {}
            for r in _bone_off(_load(f"{SCAN}/study_{st}_{n}.json")["rows"]):
                if r["dose"] == "high":
                    q.setdefault((r["config"], r["cell_density"]), {})[r["detector"]] = r["cnr_diff"]
            v = [d["PCD"] / d["EID"] for d in q.values()]
            out[(st, n)] = (np.mean(v), min(v), max(v))
    return out


# ============================================================================
# FIGURE -- 3D rabbit: EID, PCD, iron-only (slices saved by scripts/run_e5_3d.py)
# ============================================================================
def fig_3d(label="3e8"):
    d = np.load(str(REPO / "results" / "3d" / f"e5_slices_{label}.npz"))
    ol = d["outline"]; ys, xs = np.nonzero(d["eid"] > 0.3 * float(d["water_eid"]))
    y0, x0 = [int(v) for v in np.argwhere(ol).mean(0)]
    h = 46                                                       # half crop [voxels]
    ext = (x0 - h, x0 + h, y0 + h - 18, y0 - h - 18)
    fig, ax = plt.subplots(1, 3, figsize=(TEXT_W, 2.45), gridspec_kw=dict(
        wspace=0.04, left=0.005, right=0.90, top=0.90, bottom=0.01))
    for a, k, t in ((ax[0], "eid", "(a) EID"), (ax[1], "pcd", "(b) PCD")):
        hu = 1000.0 * (d[k] / float(d["water_" + k]) - 1.0)
        a.imshow(hu, cmap="gray", vmin=-300, vmax=400)
        a.contour(ol_fill(ol), levels=[0.5], colors=FAU_YELLOW, linewidths=1.0)
        a.set_title(t, loc="left")
    im = ax[2].imshow(d["iron_hu"], cmap="magma", vmin=0, vmax=20)
    ax[2].contour(ol_fill(ol), levels=[0.5], colors=FAU_CYAN, linewidths=1.0)
    ax[2].set_title("(c) PCD, iron only", loc="left")
    for a in ax:
        a.set_xlim(ext[0], ext[1]); a.set_ylim(ext[2], ext[3]); a.axis("off")
    n = 20.0 / float(d["voxel_mm"])
    ax[0].plot([ext[0] + 5, ext[0] + 5 + n], [ext[2] - 5] * 2, color="w", lw=2)
    ax[0].text(ext[0] + 5 + n / 2, ext[2] - 8, "2 cm", color="w", ha="center", va="bottom", fontsize=FS)
    cax = fig.add_axes([0.915, 0.10, 0.015, 0.72])
    fig.colorbar(im, cax=cax, ticks=[0, 5, 10, 15, 20]).set_label("iron signal [HU]")
    _save(fig, "fig_3d")


def ol_fill(outline):
    from scipy.ndimage import binary_fill_holes
    return binary_fill_holes(outline).astype(float)


# ============================================================================
# TABLES
# ============================================================================
def _write_tex(name, body):
    with open(f"{TABDIR}/{name}.tex", "w") as f:
        f.write(body)
    print(f"[tab] {name}.tex")


def tab_composition():
    phiI = PAA_MASS_FRAC_BY_FORMULATION["SPION_I"]
    phiII = PAA_MASS_FRAC_BY_FORMULATION["SPION_II"]
    # example: c_Fe = 1 mg/ml -> c_NP
    cnpI = nanoparticle_conc_from_fe(1.0, phiI)
    cnpII = nanoparticle_conc_from_fe(1.0, phiII)
    body = r"""\begin{tabular}{@{}llc@{}}
\toprule
Component & Description & Value \\
\midrule
Core & Magnetite Fe$_3$O$_4$ & iron fraction $F_{\mathrm{Fe}}=%.3f$ \\
Coating & Polyacrylic acid (PAA), (C$_3$H$_4$O$_2$)$_n$ & low-$Z$, tissue-equivalent \\
$\varphi$ (SPION~I) & PAA mass fraction (TGA, 12\,nm core) & %.2f \\
$\varphi$ (SPION~II) & PAA mass fraction (TGA, 8\,nm core) & %.2f \\
\midrule
\multicolumn{3}{@{}l}{Example conversion $c_{\mathrm{Fe}}=1.0$\,mg\,Fe/ml $\rightarrow$ whole-particle $c_{\mathrm{NP}}$:} \\
SPION~I  & $c_{\mathrm{NP}}=c_{\mathrm{Fe}}/[F_{\mathrm{Fe}}(1-\varphi)]$ & %.2f\,mg\,SPION/ml \\
SPION~II & & %.2f\,mg\,SPION/ml \\
\bottomrule
\end{tabular}""" % (FE_FRACTION, phiI, phiII, cnpI, cnpII)
    _write_tex("tab_composition", body)


def tab_loading_density():
    dens = [("1e8", r"$10^{8}$"), ("3e8", r"$3{\times}10^{8}$"), ("1e9", r"$10^{9}$")]
    lines = []
    for lab, form, pg0, pg24 in CELLULAR_LOADING:
        fshort = "I" if form == "SPION_I" else "II"
        cfg = lab.replace("_", "-")
        for tp, pg in ((r"0\,h", pg0), (r"24\,h", pg24)):
            cells = " & ".join(f"{cfe_from_loading(pg, CELL_DENSITY_LEVELS[dk]):.2f}"
                               for dk, _ in dens)
            lines.append(rf"{cfg}, {tp} & {fshort} & {pg:.2f} & {cells} \\")
    header = r"""\begin{tabular}{@{}llccccc@{}}
\toprule
 & & & \multicolumn{3}{c}{$c_{\mathrm{Fe}}$ [mg/ml] at cell density} \\
\cmidrule(l){4-6}
Configuration & Formulation & pg\,Fe/cell & """ + " & ".join(d[1] for d in dens) + r""" \\
\midrule
""" + "\n".join(lines) + r"""
\bottomrule
\end{tabular}"""
    _write_tex("tab_loading_density", header)


def _limit(rows, det, dose, bone, rose):
    """c_Fe where the object CNR reaches rose: rose * object noise / (HU per mg Fe/ml)."""
    q = [r for r in rows if r["detector"] == det and r["dose"] == dose and r["with_bone"] == bone]
    slope = np.polyfit([r["c_fe"] for r in q], [r["delta_hu_noisefree"] for r in q], 1)[0]
    return rose * np.mean([r["noise_obj"] for r in q]) / slope


def tab_thresholds():
    R = {n: _load(f"{SCAN}/study_a_{n}.json")["rows"] for n in ("optimum", "baseline")}
    lines = []
    for bone in (False, True):
        for det in ("EID", "PCD"):
            v = [f"{_limit(R[n], det, dose, bone, 5.0):.2f}"
                 for n in ("optimum", "baseline") for dose in ("low", "high")]
            lines.append(f"{det} & {'on' if bone else 'off'} & " + " & ".join(v) + r" \\")
    body = r"""\begin{tabular}{@{}llcccc@{}}
\toprule
 & & \multicolumn{2}{c}{Optimum (70 kVp, 1 mm Al)} & \multicolumn{2}{c}{Baseline (90 kVp, 2.5 mm Al)} \\
\cmidrule(lr){3-4}\cmidrule(l){5-6}
Detector & Bone & low dose & high dose & low dose & high dose \\
\midrule
""" + "\n".join(lines) + r"""
\bottomrule
\end{tabular}"""
    _write_tex("tab_thresholds", body)


def tab_cnr():
    """Object CNR per loading at 10^9 cells/cm^3, high dose, bone off and on (optimum)."""
    ro = _load(f"{SCAN}/study_a_optimum.json")["rows"]
    rb = _load(f"{SCAN}/study_a_baseline.json")["rows"]

    def g(rows, cfg, det, bone=False):
        return next(r["cnr_obj"] for r in rows if r["config"] == cfg and r["detector"] == det
                    and r["dose"] == "high" and r["cell_density"] == "1e9" and r["with_bone"] == bone)
    lines = []
    for lab, _form, pg0, pg24 in CELLULAR_LOADING:
        for t, pg in (("0h", pg0), ("24h", pg24)):
            c = f"{lab}_{t}"
            v = [g(ro, c, "EID"), g(ro, c, "PCD"), g(ro, c, "EID", True), g(ro, c, "PCD", True),
                 g(rb, c, "EID"), g(rb, c, "PCD")]
            lines.append(f"{lab.replace('_', '-')}, {t[:-1]}\\,h & {pg:.2f} & "
                         + " & ".join(f"{x:.1f}" for x in v) + r" \\")
    body = r"""\begin{tabular}{@{}lccccccc@{}}
\toprule
 & & \multicolumn{2}{c}{Optimum} & \multicolumn{2}{c}{Optimum, bone on} & \multicolumn{2}{c}{Baseline} \\
\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(l){7-8}
Configuration & $c_{\mathrm{Fe}}$ [mg/ml] & EID & PCD & EID & PCD & EID & PCD \\
\midrule
""" + "\n".join(lines) + r"""
\bottomrule
\end{tabular}"""
    _write_tex("tab_cnr", body)


# ============================================================================
def main():
    fig_cnr()
    fig_spectral()
    print("PCD/EID gain (mean, min, max):", pcd_gain())
    tab_composition(); tab_loading_density(); tab_thresholds(); tab_cnr()
    if os.path.exists(str(REPO / "results" / "3d" / "e5_slices_3e8.npz")):
        fig_3d()
    conrad_backend.setup()                      # live CONRAD from here on
    fig_physics()
    fig_recon()


if __name__ == "__main__":
    main()

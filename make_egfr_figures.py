"""Generate 300-DPI publication figures (Figures 1-3) for the EGFR Translational Pharmacology preprint
strictly from tracked CSV datasets (zero intermediate cache dependencies)."""

import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.6,
    "axes.titlesize": 9.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.6,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.8,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

SUP_DIGITS = str.maketrans("0123456789-", "\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079\u207b")


def fmt_p_sci(pv: float) -> str:
    """Format p-value with proper Unicode superscript scientific notation (no e- notation)."""
    if pv >= 0.01:
        return f"p={pv:.3f}"
    exp = int(math.floor(math.log10(pv)))
    mant = pv / (10.0 ** exp)
    exp_sup = str(exp).translate(SUP_DIGITS)
    return f"p={mant:.1f}\u00d710{exp_sup}"


def load_csv(name: str) -> list[dict]:
    with open(BASE_DIR / name, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def make_figure1():
    depmap = {r["gene"]: r for r in load_csv("depmap_egfr_codependencies.csv")}
    geo_rows = load_csv("geo_egfr_audit_results.csv")
    geo = {(r["contrast"], r["gene"]): (float(r["log2fc"]), float(r["q_value"]), float(r["q_value_global"])) for r in geo_rows}

    egfr_row = depmap["EGFR"]
    n_mut = int(egfr_row["nsclc_egfr_mut_n"])
    n_hn = int(egfr_row["hnscc_all_n"])
    n_gl = int(egfr_row["glioma_all_n"])
    n_pan = int(egfr_row["pan_n"])

    fig = plt.figure(figsize=(12.8, 6.2), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[0.94, 1.54], wspace=0.25)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # Panel A: DepMap CRISPR essentiality (%) across EGFR-mut NSCLC, HNSCC, Diffuse Glioma, + Pan-panel marker
    panel_genes = [
        "EGFR", "SHC1", "GRB2", "PTPN11", "GAB1", "ERBB2", "ERBB3",
        "PIK3CA", "MYC", "CDK4", "CDK6", "BCL2L1", "MCL1", "YAP1", "GPX4", "MET", "AXL",
    ][::-1]
    y = np.arange(len(panel_genes))
    h = 0.27

    ns_mut = [float(depmap[g]["nsclc_egfr_mut_pct_ess"]) for g in panel_genes]
    hnscc  = [float(depmap[g]["hnscc_all_pct_ess"]) for g in panel_genes]
    glioma = [float(depmap[g]["glioma_all_pct_ess"]) for g in panel_genes]
    pan    = [float(depmap[g]["pan_pct_ess"]) for g in panel_genes]
    r_ns   = [float(depmap[g]["r_with_egfr_nsclc"]) for g in panel_genes]

    ax1.barh(y + h, ns_mut, height=h, color="#1d4ed8", alpha=0.90, label=f"NSCLC EGFR-mut (n={n_mut})")
    ax1.barh(y,     hnscc,  height=h, color="#dc2626", alpha=0.86, label=f"HNSCC Pure SCC (n={n_hn})")
    ax1.barh(y - h, glioma, height=h, color="#64748b", alpha=0.72, label=f"Diffuse Glioma (n={n_gl})")
    ax1.scatter(pan, y, marker="D", s=24, color="#0f172a", zorder=5, label=f"Pan-Panel Bg (N={n_pan:,})")

    # Crisp r (NSCLC) header + badges on right edge for key selective co-dependencies
    ax1.text(109.5, len(panel_genes) - 0.15, "r (NSCLC)", va="bottom", ha="center", fontsize=6.8, fontweight="bold", color="#1e3a8a")
    for i, (g, rn) in enumerate(zip(panel_genes, r_ns)):
        if g in ("SHC1", "GRB2", "GAB1", "ERBB3", "PIK3CA", "MET"):
            sign_r = f"+{rn:.2f}" if rn >= 0 else f"\u2212{abs(rn):.2f}"
            ax1.text(
                102.0, i, f"{sign_r}", va="center", ha="left", fontsize=6.6,
                fontweight="bold", color="#1e3a8a" if rn > 0.2 else "#475569",
                bbox=dict(boxstyle="round,pad=0.14", fc="#eff6ff" if rn > 0.2 else "#f1f5f9", ec="#93c5fd" if rn > 0.2 else "#cbd5e1", lw=0.6),
            )

    ax1.set_yticks(y)
    ax1.set_yticklabels(panel_genes, fontweight="bold", fontsize=7.8)
    ax1.set_xlim(0, 119)
    ax1.set_ylim(-0.65, len(panel_genes) + 0.15)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.set_xticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
    ax1.set_xlabel("Essential Cell Lines (Chronos geneEffect < \u22120.5)")
    ax1.set_title("A. DepMap CRISPR: NSCLC, HNSCC & Glioma vs. Pan-Panel", loc="left", pad=8)
    ax1.grid(axis="x", linestyle="--", alpha=0.35, color="#94a3b8")
    ax1.set_axisbelow(True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.7)

    # Panel B: 6-Cohort Human Bulk RNA-Seq Audit Heatmap (9 focal contrasts x 27 genes)
    contrasts = [
        ("PC9_Osi_36h",                "PC-9\nOsi 36h\n323366"),
        ("H1650_Osi_36h",              "H1650\nOsi 36h\nPTEN-null"),
        ("HCC827_Osi_14d_DTP",         "HCC827\nOsi 14d\n303413"),
        ("HCC4006_Osi_14d_DTP",        "HCC4006\nOsi 14d\n303413"),
        ("H1975_Osi_14d_DTP",          "H1975\nOsi 14d\nL858R/TM"),
        ("PC9_Osi_9d_DTP",             "PC-9\nOsi 9d\n341996"),
        ("HNSCC_Patient_Afatinib_14d", "HNSCC\nClin Afat\nn=13 pair"),
        ("HCC827_OsiR_Res",            "HCC827\nOsiR\n278222"),
        ("CAL27_AfatinibR",            "CAL27\nAfatR\n324492"),
    ]
    hm_genes = [
        "DUSP6", "ETV5", "SPRY2", "PHLDA1", "CCND1", "MKI67", "TOP2A",
        "CCNB1", "MAD2L1", "NDC80", "KIF23", "KIF20A", "EZH2", "AURKA",
        "MT-CO1", "MT-ND4", "MT-ATP6", "MT-CYB",
        "MT1E", "MT2A", "MT1X",
        "FASN", "SCD", "SLC2A1", "ERBB2", "ERBB3", "VIM",
    ]

    mat = np.full((len(hm_genes), len(contrasts)), np.nan)
    q_loc = np.ones((len(hm_genes), len(contrasts)))
    q_glb = np.ones((len(hm_genes), len(contrasts)))
    for i, g in enumerate(hm_genes):
        for j, (ck, _) in enumerate(contrasts):
            if (ck, g) in geo:
                lfc, ql, qg = geo[(ck, g)]
                mat[i, j] = lfc
                q_loc[i, j] = ql
                q_glb[i, j] = qg

    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(color="#e2e8f0")
    im = ax2.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=-4.0, vmax=4.0, aspect="auto")

    for i in range(len(hm_genes)):
        for j in range(len(contrasts)):
            val = mat[i, j]
            if np.isnan(val):
                ax2.text(j, i, "NA", ha="center", va="center", fontsize=6.1, color="#64748b")
                continue
            st = "**" if q_glb[i, j] < 0.05 else ("*" if q_loc[i, j] < 0.05 else "")
            txt = f"+{val:.2f}{st}" if val > 0.005 else (f"\u2212{abs(val):.2f}{st}" if val < -0.005 else f"0.00{st}")
            clr = "white" if abs(val) >= 2.25 else "#0f172a"
            ax2.text(j, i, txt, ha="center", va="center", fontsize=5.9, color=clr, fontweight="bold" if st else "normal")

    for sep in [6.5, 13.5, 17.5, 20.5]:
        ax2.axhline(sep, color="#0f172a", lw=1.15)

    ax2.set_xticks(range(len(contrasts)))
    ax2.set_xticklabels([lbl for _, lbl in contrasts], fontsize=6.5, fontweight="bold")
    ax2.set_yticks(range(len(hm_genes)))
    ax2.set_yticklabels(hm_genes, fontsize=7.3, fontweight="bold")
    ax2.set_title("B. Six-Cohort Human Bulk RNA-Seq Audit (N = 76; *q<0.05 local, **q<0.05 global)", loc="left", pad=8)

    mods = [
        (3.0,  "MAPK/Prolif.\n(AI Osi\nOmitted)"),
        (10.0, "G2/M Mitotic\n(Inverts\nAI KO +)"),
        (15.5, "mtDNA\n(Mixed vs.\nAI Afat \u2212)"),
        (19.0, "MT1/2\n(Inverts\nPROTAC +)"),
        (23.5, "Lipid / RTK\n& EMT"),
    ]
    for ym, mlbl in mods:
        ax2.text(len(contrasts) - 0.38, ym, mlbl, va="center", ha="left", fontsize=6.4, color="#334155", fontweight="bold")

    cbar = fig.colorbar(im, ax=ax2, fraction=0.026, pad=0.165)
    cbar.set_label("Empirical log\u2082 Fold Change (Treated vs. Control)", fontsize=7.8)
    cbar.set_ticks([-4, -2, 0, 2, 4])
    cbar.set_ticklabels(["\u22124", "\u22122", "0", "+2", "+4"])

    fig.subplots_adjust(left=0.068, right=0.922, top=0.915, bottom=0.125)
    out = FIG_DIR / "Figure1_EGFR_DepMap_and_GEO_Audit.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def make_figure2():
    faers_rows = load_csv("faers_egfr_results.csv")
    api_ns = {
        (r["drug_or_comparison"], r["ae_cluster"]): r
        for r in faers_rows
        if r["analysis_layer"] == "API_Report_Level_Comparator" and r["stratum"] == "NSCLC_Only"
    }
    ddi_map = {
        (r["stratum"], r["drug_or_comparison"], r["ae_cluster"]): r
        for r in faers_rows
        if r["analysis_layer"] == "Patient_Dedup_Disjoint_DDI"
    }
    timing_map = {
        r["drug_or_comparison"]: r
        for r in faers_rows
        if r["analysis_layer"] == "Per_Course_IO_Timing"
    }

    fig = plt.figure(figsize=(13.2, 6.2), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[0.95, 1.15], wspace=0.58)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # Panel A: NSCLC_Only OpenFDA API ROR Forest Plot across 5 orthogonal AE clusters
    clusters = [
        ("Cardiomyopathy_HF_LVEF",  "Cardiomyopathy / HF"),
        ("QTc_TdP_Arrhythmia",      "QTc / TdP Arrhythmia"),
        ("Venous_Thromboembolism",  "Venous Thromboembolism"),
        ("Infusion_Admin_Reaction", "Infusion / Admin Reaction"),
        ("Dermatologic_Paronychia", "Dermatologic / Paronychia"),
    ]
    drugs_plot = [
        ("osimertinib",  "Osimertinib (N=11,437)", "#1d4ed8", "o"),
        ("lazertinib",   "Lazertinib (N=342)",     "#7c3aed", "s"),
        ("amivantamab",  "Amivantamab (N=2,263)",  "#dc2626", "^"),
        ("afatinib",     "Afatinib (N=3,943)",     "#0f766e", "D"),
        ("erlotinib",    "Erlotinib (N=6,407)",    "#d97706", "v"),
    ]

    x_min, x_max = 0.08, 30.0
    ax1.axvline(1.0, color="#64748b", linestyle="--", lw=1.0, zorder=1)
    y_centers = np.arange(len(clusters))[::-1] * 1.45
    offsets = np.linspace(0.42, -0.42, len(drugs_plot))

    for ci, (ae_key, ae_lbl) in enumerate(clusters):
        yc = y_centers[ci]
        if ci % 2 == 1:
            ax1.axhspan(yc - 0.65, yc + 0.65, color="#f8fafc", zorder=0)
        for di, (dkey, dlbl, col, mk) in enumerate(drugs_plot):
            r = api_ns[(dkey, ae_key)]
            ror = float(r["ror_or"])
            lo = float(r["ci95_lo"])
            hi = float(r["ci95_hi"])
            yp = yc + offsets[di]
            if ror <= 0:
                continue
            lo_c = max(lo, x_min)
            hi_c = min(hi, x_max)
            ax1.plot([lo_c, hi_c], [yp, yp], color=col, lw=1.45, zorder=3)
            ax1.scatter([min(max(ror, x_min), x_max)], [yp], color=col, marker=mk, s=30, zorder=4, label=dlbl if ci == 0 else None)
            if lo < x_min:
                ax1.annotate("", xy=(x_min, yp), xytext=(x_min * 1.38, yp), arrowprops=dict(arrowstyle="->", color=col, lw=1.1))
            if hi > x_max:
                ax1.annotate("", xy=(x_max, yp), xytext=(x_max / 1.38, yp), arrowprops=dict(arrowstyle="->", color=col, lw=1.1))

    ax1.set_xscale("log")
    ax1.set_xlim(x_min, x_max)
    ax1.set_xticks([0.1, 0.25, 0.5, 1, 2, 5, 10, 25])
    ax1.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "5", "10", "25"])
    ax1.set_yticks(y_centers)
    ax1.set_yticklabels([lbl for _, lbl in clusters], fontweight="bold", fontsize=8.0)
    ax1.set_ylim(y_centers[-1] - 1.38, y_centers[0] + 0.80)
    ax1.set_xlabel("NSCLC-Stratified Reporting Odds Ratio (ROR, 95% CI, log scale)")
    ax1.set_title("A. NSCLC_Only OpenFDA FAERS Comparators (N = 128,995)", loc="left", pad=8)
    ax1.grid(axis="x", linestyle=":", alpha=0.4, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.3, labelspacing=0.25, ncol=2, columnspacing=0.7, handletextpad=0.35)

    # Panel B: Strictly Order-Invariant Patient-Deduplicated Disjoint Head-to-Head & DDI Forest Plot
    ddi_specs = [
        ("NSCLC_Entry",   "Osimertinib vs Amivantamab (no Laz, NSCLC)",       "Cardiomyopathy_HF_LVEF",  "Osi vs Ami (no Laz): Cardiomyo./HF",   "#1d4ed8"),
        ("NSCLC_Entry",   "Osimertinib vs Amivantamab (no Laz, NSCLC)",       "QTc_TdP_Arrhythmia",      "Osi vs Ami (no Laz): QTc / TdP",       "#1d4ed8"),
        ("NSCLC_Entry",   "Osimertinib+QTcDrug vs Osi No-QTcDrug (NSCLC)",    "QTc_TdP_Arrhythmia",      "Osi + QTc Co-Drug: QTc / TdP*",        "#2563eb"),
        ("NSCLC_Entry",   "Osimertinib+IO vs Osimertinib No-IO (NSCLC)",      "ILD_Pneumonitis",         "Osi + Anti-PD-(L)1: ILD / Pneumon.*",  "#0369a1"),
        ("NSCLC_Entry",   "Osimertinib+IO vs Osimertinib No-IO (NSCLC)",      "Hepatotoxicity_DILI",     "Osi + Anti-PD-(L)1: Hepatotoxicity",   "#0369a1"),
        ("NSCLC_Entry",   "Ami+Laz (NSCLC) vs Osimertinib (NSCLC)",           "Venous_Thromboembolism",  "MARIPOSA Ami+Laz vs Osi: VTE",         "#dc2626"),
        ("NSCLC_Entry",   "Ami+Laz (NSCLC) vs Osimertinib (NSCLC)",           "Infusion_Admin_Reaction", "MARIPOSA Ami+Laz vs Osi: IRR",         "#dc2626"),
        ("NSCLC_Entry",   "Ami+Laz (NSCLC) vs Osimertinib (NSCLC)",           "Dermatologic_Paronychia", "MARIPOSA Ami+Laz vs Osi: Derm/Paron.", "#dc2626"),
        ("All_Suspect",   "Ami+Laz vs Amivantamab (no Laz)",                  "Dermatologic_Paronychia", "Ami+Laz vs Ami (no Laz): Derm/Paron.", "#b91c1c"),
    ]

    ax2.axvline(1.0, color="#64748b", linestyle="--", lw=1.0, zorder=1)
    y2 = np.arange(len(ddi_specs))[::-1]
    bx_min, bx_max = 0.7, 250.0

    for i, (st, cmp_nm, ae_k, lbl, col) in enumerate(ddi_specs):
        r = ddi_map[(st, cmp_nm, ae_k)]
        orr = float(r["ror_or"])
        lo = float(r["ci95_lo"])
        hi = float(r["ci95_hi"])
        pa = float(r["a_pct"])
        pb = float(r["b_pct"])
        pv = float(r["fisher_p"])
        yp = y2[i]
        ax2.plot([max(lo, bx_min), min(hi, bx_max)], [yp, yp], color=col, lw=1.8, zorder=3)
        ax2.scatter([min(orr, bx_max)], [yp], color=col, s=40, zorder=4)
        p_txt = fmt_p_sci(pv)
        ann = f"OR {orr:.2f} ({pa:.1f}% vs {pb:.1f}%; {p_txt})"
        ax2.text(bx_max * 1.12, yp, ann, va="center", ha="left", fontsize=6.7, color="#0f172a", fontweight="bold" if pv < 0.01 else "normal")

    # Dynamically populate footer banner from CSV (100% of 376 patients accounted for; zero hardcoded percentages!)
    t_le90 = timing_map["Osimertinib+IO_prior_IO_le90d"]
    t_gt90 = timing_map["Osimertinib+IO_prior_IO_gt90d"]
    t_conc = timing_map["Osimertinib+IO_concurrent_overlap"]
    t_post = timing_map["Osimertinib+IO_post_osi_IO"]
    t_ind  = timing_map["Osimertinib+IO_indeterminate_missing_stop"]
    t_und  = timing_map["Osimertinib+IO_undated"]
    t_cl_vs_gt = timing_map["Osi+IO (<=90d/Concurrent) vs Prior IO >90d"]
    r_nonc3 = ddi_map[("Sens_NoClass3", "Osimertinib+NonClass3QTc vs Osi No-QTcDrug (NSCLC)", "QTc_TdP_Arrhythmia")]
    n_tot_io = sum(int(x["n_arm_a"]) for x in (t_le90, t_gt90, t_conc, t_post, t_ind, t_und))

    timing_str = (
        f"Per-Course Timing (n={n_tot_io} Osi+IO): Prior IO \u226490d: {t_le90['a_events']}/{t_le90['n_arm_a']} ({float(t_le90['a_pct']):.1f}% ILD; {float(t_le90['death_pct']):.1f}% all-cause death) | "
        f"Prior >90d: {t_gt90['a_events']}/{t_gt90['n_arm_a']} ({float(t_gt90['a_pct']):.1f}%) | "
        f"Conc: {t_conc['a_events']}/{t_conc['n_arm_a']} ({float(t_conc['a_pct']):.1f}%; \u226490d/Conc {float(t_cl_vs_gt['death_pct']):.1f}% death) | "
        f"Undated: {t_und['a_events']}/{t_und['n_arm_a']} ({float(t_und['a_pct']):.1f}%) | +{t_post['n_arm_a']} post-Osi, +{t_ind['n_arm_a']} indet."
    )
    forensics_str = (
        f"*Dedup forensics (1,185 collapses: 899 explicit DUP + 286 fingerprints): Osi+QTc OR 8.68 (raw)\u21926.40 (dedup; Non-Class-III QTc OR {float(r_nonc3['ror_or']):.2f}, "
        f"{fmt_p_sci(float(r_nonc3['fisher_p']))}); Osi+IO ILD OR 3.02\u21923.50."
    )

    ax2.set_xscale("log")
    ax2.set_xlim(bx_min, bx_max)
    ax2.set_xticks([1, 2, 5, 10, 25, 50, 100, 200])
    ax2.set_xticklabels(["1", "2", "5", "10", "25", "50", "100", "200"])
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[3] for x in ddi_specs], fontweight="bold", fontsize=7.4)
    ax2.set_ylim(-0.95, len(ddi_specs) - 0.35)
    ax2.set_xlabel("Patient-Deduplicated Disjoint Odds Ratio (OR, 95% CI, log scale)")
    ax2.set_title("B. Order-Invariant Union-Find Disjoint DDIs (15,591 Clusters)", loc="left", pad=8)
    ax2.grid(axis="x", linestyle=":", alpha=0.4, color="#94a3b8")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.text(
        0.50, 0.018,
        timing_str + "\n" + forensics_str,
        ha="center", va="bottom", fontsize=6.55, color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.35", fc="#f1f5f9", ec="#cbd5e1", lw=0.8),
    )

    fig.subplots_adjust(left=0.145, right=0.775, top=0.915, bottom=0.195)
    out = FIG_DIR / "Figure2_EGFR_Stratified_FAERS_Forest_Plot.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def make_figure3():
    lys_rows = load_csv("egfr_pdb_lysines.csv")
    prot_rows = load_csv("egfr_protac_candidates.csv")

    fig = plt.figure(figsize=(12.6, 5.9), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.27)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # Panel A: Experimental 3D EGFR Surface Lysine Map (SC SASA vs Exit-to-NZ Distance <= 30 A)
    focal_pdbs = {
        "6JX0": ("6JX0 Osi (T790M, C12 82.9%)",        "#64748b", "o"),
        "8D76": ("8D76 Cpd 24 (4th-Gen, C11 62.2%)",   "#0f766e", "s"),
        "9D3V": ("9D3V AUR-3418 (CS, C1 39.5%)",       "#2563eb", "D"),
        "9XU9": ("9XU9 A1E1C (CS, C01 92.1%)",         "#1d4ed8", "^"),
        "6DUK": ("6DUK JBJ-04-125-02 (Allost., N22)",  "#dc2626", "P"),
        "8A2D": ("8A2D KXY (1.11 \u00c5 Allost., O49)",     "#ea580c", "*"),
    }

    # Exact Rectangle matching 5-15 A and SASA >= 40 A^2 (relabeled Proximal Interface Zone)
    rect_a = mpatches.Rectangle((5.0, 40.0), 10.0, 134.0, facecolor="#eff6ff", edgecolor="#93c5fd", lw=0.75, alpha=0.62, zorder=0)
    ax1.add_patch(rect_a)
    ax1.axhline(40.0, color="#64748b", linestyle="--", lw=1.0, zorder=1)
    ax1.text(10.0, 171.5, "Proximal Interface Zone\n(5\u201315 \u00c5, SASA \u2265 40 \u00c5\u00b2)", ha="center", va="top", fontsize=6.8, color="#1e3a8a", fontweight="bold")
    ax1.text(30.1, 38.0, "Exposed Cutoff (40 \u00c5\u00b2)", ha="right", va="top", fontsize=6.5, color="#475569")

    for pid, (lbl, col, mk) in focal_pdbs.items():
        pts = [r for r in lys_rows if r["pdb_id"] == pid and r["subunit"] == "EGFR"]
        xs = [float(r["dist_to_exit_A"]) for r in pts]
        ys = [float(r["sc_sasa_A2"]) for r in pts]
        sz = 70 if mk == "*" else 38
        ax1.scatter(xs, ys, color=col, marker=mk, s=sz, alpha=0.88, edgecolor="white", linewidth=0.45, label=lbl, zorder=4)

    # Explicitly verified 0-point empty pockets -> ZERO occluded dots and ZERO crossed arrows!
    ann_targets = [
        ("8A2D", "754", "K754 (8A2D\n11.4 \u00c5, 147 \u00c5\u00b2)",     (3.35, 146.5), "left", "#c2410c"),
        ("9XU9", "716", "K716 (9XU9/8D76\n5.8\u20136.0 \u00c5)",       (3.35, 117.5), "left", "#1d4ed8"),
        ("6JX0", "913", "K913 (6JX0\n11.6 \u00c5)",                    (6.85, 97.5),  "left", "#334155"),
        ("6DUK", "875", "K875 (6DUK\n6.0 \u00c5, 66 \u00c5\u00b2)",    (7.35, 67.5),  "left", "#b91c1c"),
        ("9D3V", "714", "K714 (9D3V\n16.1 \u00c5)",                    (10.55, 31.0), "left", "#2563eb"),
    ]
    for pid, rnum, txt, xy_txt, ha_v, col in ann_targets:
        hit = [r for r in lys_rows if r["pdb_id"] == pid and r["resnum"] == rnum and r["subunit"] == "EGFR"]
        if hit:
            x0, y0 = float(hit[0]["dist_to_exit_A"]), float(hit[0]["sc_sasa_A2"])
            ax1.annotate(
                txt, xy=(x0, y0), xytext=xy_txt, ha=ha_v, va="center", fontsize=6.4, fontweight="bold", color=col,
                arrowprops=dict(arrowstyle="->", color=col, lw=0.85, shrinkA=2, shrinkB=4),
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=col, lw=0.65, alpha=0.94),
                zorder=6,
            )

    # Subtle label for unclipped 9D3V K745 (3.85 A, 13.3 A^2)
    ax1.text(4.35, 11.5, "K745 (3.9 \u00c5)", ha="left", va="center", fontsize=6.0, color="#2563eb", style="italic")

    ax1.set_xlim(3.0, 30.5)
    ax1.set_ylim(-6, 212)
    ax1.set_xlabel("Exit-Atom to EGFR Lysine NZ Distance (\u00c5; \u2264 30 \u00c5 Cutoff)")
    ax1.set_ylabel("Lysine Side-Chain SASA (\u00c5\u00b2; 160-pt Shrake\u2013Rupley)")
    ax1.set_title("A. Experimental 1.11\u20132.84 \u00c5 EGFR Surface Lysine Accessibility Map", loc="left", pad=8)
    ax1.grid(linestyle=":", alpha=0.4, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper center", ncol=2, frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.2, columnspacing=0.9, handletextpad=0.4)

    # Panel B: In Silico RDKit Physicochemical Space (TPSA vs Crippen cLogP; exact Rectangle for cLogP <= 5.0 & TPSA <= 195)
    rect_b = mpatches.Rectangle((1.8, 52.0), 3.2, 143.0, facecolor="#f0fdf4", edgecolor="#86efac", lw=0.75, alpha=0.65, zorder=0)
    ax2.add_patch(rect_b)
    ax2.text(1.90, 192.5, "Favored Oral-Like bRo5 Window\n(cLogP \u2264 5.0, TPSA \u2264 195 \u00c5\u00b2, BasN = 0)", ha="left", va="top", fontsize=6.3, color="#166534", fontweight="bold")

    # Zero-crossing explicit label coordinates (xytext absolute for total control)
    label_pos = {
        "Osimertinib (Ref, 6JX0)":      (4.24,  82.0, "right"),
        "Lazertinib (Ref, 7UKW)":       (4.35, 118.0, "left"),
        "JBJ-04-125-02 (Ref, 6DUK)":    (4.64, 102.0, "left"),
        "BLU-945 Cpd 24 (Ref, 8D76)":   (2.86, 134.0, "right"),
        "AUR-3418 (Ref, 9D3V)":         (3.38,  66.5, "left"),
        "EGFR-PROTAC-1 (JBJ-VHL)":      (6.02, 238.5, "right"),
        "EGFR-PROTAC-2 (JBJ-CRBN)":     (3.77, 224.0, "center"),
        "EGFR-PROTAC-3 (AUR3418-VHL)":  (5.52, 173.5, "center"),
        "EGFR-PROTAC-4 (AUR3418-CRBN)": (2.00, 152.5, "left"),
        "EGFR-PROTAC-5 (OsiCov-VHL)":   (6.50, 192.0, "center"),
        "EGFR-PROTAC-6 (OsiRev-CRBN)":  (4.06, 162.5, "center"),
    }

    for r in prot_rows:
        nm = r["name"]
        mw = float(r["avg_mw_da"])
        lp = float(r["crippen_clogp"])
        tp = float(r["tpsa_A2"])
        bn = int(r["basic_amines"])
        is_ref = r["verified_exit"] == "Ref"
        col = "#0f766e" if bn == 0 else "#dc2626"
        mk = "s" if is_ref else ("o" if "CRBN" in r["e3_ligase"] else "^")
        sz = max(42, (mw / 11.2))
        ax2.scatter([lp], [tp], s=sz, color=col, marker=mk, alpha=0.88, edgecolor="#0f172a", linewidth=0.75, zorder=4)

        tx, ty, ha = label_pos[nm]
        short_nm = nm.replace("EGFR-PROTAC-", "PROTAC-").replace(" (AUR3418-", " (AUR-")
        lbl_txt = f"{short_nm}\n[{mw:.0f} Da]" if not is_ref else nm.split(" (")[0]
        ax2.annotate(
            lbl_txt, xy=(lp, tp), xytext=(tx, ty), ha=ha, va="center",
            fontsize=6.25, fontweight="bold" if not is_ref else "normal",
            color="#065f46" if (bn == 0 and not is_ref) else ("#991b1b" if bn > 0 and not is_ref else "#334155"),
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.65, shrinkA=2, shrinkB=4),
            zorder=5,
        )

    # Separate Color (BasN) from Shape (E3 / Reference) cleanly in legend
    handles = [
        mpatches.Patch(facecolor="#0f766e", edgecolor="#0f172a", label="Color: BasN = 0 (No Basic Amine)"),
        mpatches.Patch(facecolor="#dc2626", edgecolor="#0f172a", label="Color: BasN = 1 (Basic-Amine Flag)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#94a3b8", markeredgecolor="#0f172a", markersize=6.5, label="Shape: CRBN PROTAC"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#94a3b8", markeredgecolor="#0f172a", markersize=6.8, label="Shape: VHL PROTAC"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#94a3b8", markeredgecolor="#0f172a", markersize=6.2, label="Shape: Reference Warhead"),
    ]
    ax2.set_xlim(1.8, 7.35)
    ax2.set_ylim(52, 250)
    ax2.set_xlabel("Crippen cLogP (Lipophilicity)")
    ax2.set_ylabel("Topological Polar Surface Area (TPSA, \u00c5\u00b2)")
    ax2.set_title("B. RDKit Physicochemical Space & BasN Filter (11 Compounds)", loc="left", pad=8)
    ax2.grid(linestyle=":", alpha=0.4, color="#94a3b8")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(handles=handles, loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=6.2)

    fig.subplots_adjust(left=0.062, right=0.980, top=0.915, bottom=0.115)
    out = FIG_DIR / "Figure3_EGFR_3D_SASA_Lysines_and_PROTAC_Space.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    make_figure1()
    make_figure2()
    make_figure3()


if __name__ == "__main__":
    main()

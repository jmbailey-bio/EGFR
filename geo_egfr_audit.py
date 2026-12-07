"""Six-cohort human EGFR-mutant NSCLC and clinical HNSCC bulk RNA-seq audit of CellGemma perturbation predictions via NCBI GEO.

Cohorts (N = 76 unique human bulk RNA-seq profiles across 12 contrasts; zero human EGFR-PROTAC or EGFR-CRISPR-KO bulk RNA-seq cohorts exist in GEO):
1. GSE323366 (PMID 41932441, n=12): PC-9 (ex19del) and NCI-H1650 (ex19del/PTEN-null) acute 36h osimertinib (0.1 uM) & erlotinib (10 uM) vs DMSO.
2. GSE303413 (n=18): HCC827 (ex19del), HCC4006 (ex19del), and NCI-H1975 (L858R/T790M) 14d osimertinib (100 nM) DTPC vs Control (triplicate).
3. GSE341996 (PMID 42849656, n=6): PC-9 (ex19del) 9d osimertinib (2 uM) DTP vs Parental (triplicate, TPM).
4. GSE235910 (PMID 37531234, n=26): EORTC-90111 window-of-opportunity trial — 13 matched pre- vs post-14d oral afatinib (40 mg/day) human HNSCC clinical tumor biopsies (paired t-test).
5. GSE278222 (PMID 40414926, n=6): HCC827 parental vs acquired osimertinib-resistant HCC827-OsiR (triplicate).
6. GSE324492 (PMID 42531323, n=8 afatinib-arm samples): CAL27 and FaDu HNSCC parental vs afatinib-resistant derivatives.

Computes BOTH per-contrast BH-FDR (q_value) AND global multi-contrast BH-FDR (q_value_global).
"""

import csv
import gzip
import json
import math
import urllib.request
from pathlib import Path

import numpy as np
from scipy.stats import ttest_ind, ttest_rel

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
CELLGEMMA_JSON = BASE_DIR / "cellgemma_egfr_predictions.json"

AUDIT_GENES = [
    # Canonical EGFR/MAPK/proliferation shutdown (auditing osimertinib omission of DUSP6/ETV5/SPRY2/CCND1/MKI67)
    "EGFR", "DUSP6", "ETV5", "SPRY2", "PHLDA1", "MYC", "CCND1", "MKI67", "TOP2A",
    # G2/M mitotic surge hallucination audit (auditing EGFR CRISPR KO +CCNB1/+MAD2L1/+NDC80/+KIF23/+KIF20A/+EZH2 & amivantamab +AURKA)
    "CCNB1", "MAD2L1", "NDC80", "KIF23", "KIF20A", "EZH2", "AURKA",
    # Mitochondrial respiratory chain (mtDNA) collapse audit (auditing afatinib/KO/PROTAC -MT-CO1/-MT-ND4/-MT-ATP6/-MT-CYB/-MT-CO3)
    "MT-CO1", "MT-ND4", "MT-ATP6", "MT-CYB", "MT-CO3",
    # Metallothionein storm audit (auditing PROTAC +MT1E/+MT1G/+MT1H/+MT2A/+MT1F/+MT1X & osimertinib +MT1E/+MT1F)
    "MT1E", "MT1G", "MT1H", "MT2A", "MT1F", "MT1X",
    # Stress, angiogenesis, lipogenesis, ligand rebound (auditing osimertinib/afatinib/PROTAC)
    "VEGFA", "EREG", "ATF4", "DDIT4", "FTH1", "FASN", "SCD", "SLC2A1",
    # Adaptive RTK / EMT / survival bypass
    "ERBB2", "ERBB3", "MET", "AXL", "VIM", "CDH1", "BCL2L1", "MCL1", "BCL2", "YAP1",
]

# Verified canonical human GRCh38 Ensembl IDs (from MyGene/Ensembl)
SYM_TO_ENSG = {
    "EGFR": "ENSG00000146648", "DUSP6": "ENSG00000139318", "ETV5": "ENSG00000244405",
    "SPRY2": "ENSG00000136158", "PHLDA1": "ENSG00000139289", "MYC": "ENSG00000136997",
    "CCND1": "ENSG00000110092", "MKI67": "ENSG00000148773", "TOP2A": "ENSG00000131747",
    "CCNB1": "ENSG00000134057", "MAD2L1": "ENSG00000164109", "NDC80": "ENSG00000080986",
    "KIF23": "ENSG00000137807", "KIF20A": "ENSG00000112984", "EZH2": "ENSG00000106462",
    "AURKA": "ENSG00000087586", "MT-CO1": "ENSG00000198804", "MT-ND4": "ENSG00000198886",
    "MT-ATP6": "ENSG00000198899", "MT-CYB": "ENSG00000198727", "MT-CO3": "ENSG00000198938",
    "MT1E": "ENSG00000169715", "MT1G": "ENSG00000125144", "MT1H": "ENSG00000205358",
    "MT2A": "ENSG00000125148", "MT1F": "ENSG00000198417", "MT1X": "ENSG00000187193",
    "VEGFA": "ENSG00000112715", "EREG": "ENSG00000124882", "ATF4": "ENSG00000128272",
    "DDIT4": "ENSG00000168209", "FTH1": "ENSG00000167996", "FASN": "ENSG00000169710",
    "SCD": "ENSG00000099194", "SLC2A1": "ENSG00000117394", "ERBB2": "ENSG00000141736",
    "ERBB3": "ENSG00000065361", "MET": "ENSG00000105976", "AXL": "ENSG00000167601",
    "VIM": "ENSG00000026025", "CDH1": "ENSG00000039068", "BCL2L1": "ENSG00000171552",
    "MCL1": "ENSG00000143384", "BCL2": "ENSG00000171791", "YAP1": "ENSG00000137693",
}
ENSG_TO_SYM = {v: k for k, v in SYM_TO_ENSG.items()}

URLS = {
    "GSE323366_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE323nnn/GSE323366/suppl/GSE323366_gene_id_featureCounts.csv.gz",
    "GSE303413_counts.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303413/suppl/GSE303413_MN.P.rsem.count.tsv.gz",
    "GSE341996_tpm.csv.gz":    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE341nnn/GSE341996/suppl/GSE341996_TPM_allSamples.csv.gz",
    "GSE235910_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235910/suppl/GSE235910_raw_counts.csv.gz",
    "GSE278222_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278222/suppl/GSE278222_HCC827_counts.txt.gz",
    "GSE324492_cal27a.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/GSE324492/suppl/GSE324492_Group_CAL27P-vs-Group_CAL27A_normalized_counts.csv.gz",
    "GSE324492_fadua.csv.gz":  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/GSE324492/suppl/GSE324492_Group_FADUP-vs-Group_FADUA_normalized_counts.csv.gz",
}


def download(fname: str) -> Path:
    p = CACHE_DIR / fname
    if not p.exists():
        req = urllib.request.Request(URLS[fname], headers={"User-Agent": "jmbailey-bio-egfr/1.0"})
        with urllib.request.urlopen(req, timeout=120) as r:
            p.write_bytes(r.read())
    return p


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [1.0] * n
    prev = 1.0
    for rank_rev, idx in enumerate(reversed(order), start=1):
        rank = n - rank_rev + 1
        val = min(prev, pvals[idx] * n / rank)
        q[idx] = val
        prev = val
    return q


def evaluate_contrast(
    cohort: str, lineage: str, model: str, exposure: str, contrast: str,
    ctrl_mat: dict[str, list[float]], treat_mat: dict[str, list[float]],
    n_ctrl: int, n_treat: int, paired: bool = False,
) -> list[dict]:
    tmp = []
    for g in AUDIT_GENES:
        c = np.array(ctrl_mat.get(g, []), dtype=float)
        t = np.array(treat_mat.get(g, []), dtype=float)
        if len(c) < 2 or len(t) < 2:
            continue
        lfc = float(np.mean(t - c) if paired else (np.mean(t) - np.mean(c)))
        if paired:
            diff = t - c
            if np.std(diff) == 0:
                pval = 1.0
            else:
                _, pval = ttest_rel(t, c)
                if math.isnan(pval):
                    pval = 1.0
        else:
            if np.std(t) == 0 and np.std(c) == 0:
                pval = 1.0
            else:
                _, pval = ttest_ind(t, c, equal_var=False)
                if math.isnan(pval):
                    pval = 1.0
        tmp.append({
            "cohort": cohort,
            "lineage": lineage,
            "model": model,
            "exposure": exposure,
            "contrast": contrast,
            "test_type": "paired_t" if paired else "welch_t",
            "gene": g,
            "n_ctrl": n_ctrl,
            "n_treat": n_treat,
            "mean_ctrl_log2": round(float(np.mean(c)), 4),
            "mean_treat_log2": round(float(np.mean(t)), 4),
            "log2fc": round(lfc, 4),
            "p_value": float(pval),
        })
    qvals = bh_fdr([r["p_value"] for r in tmp])
    for r, q in zip(tmp, qvals):
        r["q_value"] = float(q)
    return tmp


def load_gse323366():
    """NSCLC PC-9 (ex19del) & NCI-H1650 (ex19del/PTEN-null): acute 36h Osimertinib 0.1 uM & Erlotinib 10 uM vs DMSO (PMID 41932441)."""
    p = download("GSE323366_counts.csv.gz")
    raw_by_sym = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f)
        hdr = next(rdr)
        scols = hdr[2:]
        lib_totals = np.zeros(len(scols), dtype=float)
        for row in rdr:
            sym = row[0].strip()
            vals = np.array([float(x) for x in row[2:]], dtype=float)
            lib_totals += vals
            if sym in AUDIT_GENES:
                if sym not in raw_by_sym or vals.sum() > raw_by_sym[sym].sum():
                    raw_by_sym[sym] = vals
    cidx = {c: i for i, c in enumerate(scols)}
    # Verified directly against GSE323366_series_matrix.txt.gz Library name descriptions:
    # S1/S11 = PC9 DMSO 0h; S3/S13 = PC9 Erlo 36h; S5/S15 = PC9 Osi 36h
    # S2/S12 = H1650 DMSO 0h; S4/S14 = H1650 Erlo 36h; S6/S16 = H1650 Osi 36h
    def arm_l2(cols):
        idxs = [cidx[c] for c in cols]
        return {g: list(np.log2((vals[idxs] / lib_totals[idxs]) * 1e6 + 1.0)) for g, vals in raw_by_sym.items()}

    rows = []
    rows.extend(evaluate_contrast("GSE323366", "NSCLC", "PC-9 (ex19del)", "36h 0.1uM Osi", "PC9_Osi_36h", arm_l2(["S1", "S11"]), arm_l2(["S5", "S15"]), 2, 2))
    rows.extend(evaluate_contrast("GSE323366", "NSCLC", "PC-9 (ex19del)", "36h 10uM Erlo", "PC9_Erlo_36h", arm_l2(["S1", "S11"]), arm_l2(["S3", "S13"]), 2, 2))
    rows.extend(evaluate_contrast("GSE323366", "NSCLC", "NCI-H1650 (ex19del/PTEN-null)", "36h 0.1uM Osi", "H1650_Osi_36h", arm_l2(["S2", "S12"]), arm_l2(["S6", "S16"]), 2, 2))
    rows.extend(evaluate_contrast("GSE323366", "NSCLC", "NCI-H1650 (ex19del/PTEN-null)", "36h 10uM Erlo", "H1650_Erlo_36h", arm_l2(["S2", "S12"]), arm_l2(["S4", "S14"]), 2, 2))
    return rows, len(scols)


def load_gse303413():
    """NSCLC HCC827 (ex19del), HCC4006 (ex19del), NCI-H1975 (L858R/T790M): 14d Osimertinib 100nM DTPC vs Control (n=18, triplicate)."""
    p = download("GSE303413_counts.tsv.gz")
    raw_by_sym = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        scols = hdr[1:]
        lib_totals = np.zeros(len(scols), dtype=float)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            sym = parts[0].strip()
            vals = np.array([float(x) for x in parts[1:]], dtype=float)
            lib_totals += vals
            if sym in AUDIT_GENES:
                if sym not in raw_by_sym or vals.sum() > raw_by_sym[sym].sum():
                    raw_by_sym[sym] = vals
    cidx = {c: i for i, c in enumerate(scols)}
    def arm_l2(cols):
        idxs = [cidx[c] for c in cols]
        return {g: list(np.log2((vals[idxs] / lib_totals[idxs]) * 1e6 + 1.0)) for g, vals in raw_by_sym.items()}

    # Verified directly from GSE303413_series_matrix.txt.gz:
    # HCC827 Ctrl: MN.P.23.1-3; DTPC: MN.P.23.4-6
    # HCC4006 Ctrl: MN.P.23.7-9; DTPC: MN.P.23.10-12
    # H1975 Ctrl: MN.P.23.13-15; DTPC: MN.P.23.16-18
    rows = []
    rows.extend(evaluate_contrast("GSE303413", "NSCLC", "HCC827 (ex19del)", "14d 100nM Osi DTPC", "HCC827_Osi_14d_DTP", arm_l2(["MN.P.23.1", "MN.P.23.2", "MN.P.23.3"]), arm_l2(["MN.P.23.4", "MN.P.23.5", "MN.P.23.6"]), 3, 3))
    rows.extend(evaluate_contrast("GSE303413", "NSCLC", "HCC4006 (ex19del)", "14d 100nM Osi DTPC", "HCC4006_Osi_14d_DTP", arm_l2(["MN.P.23.7", "MN.P.23.8", "MN.P.23.9"]), arm_l2(["MN.P.23.10", "MN.P.23.11", "MN.P.23.12"]), 3, 3))
    rows.extend(evaluate_contrast("GSE303413", "NSCLC", "NCI-H1975 (L858R/T790M)", "14d 100nM Osi DTPC", "H1975_Osi_14d_DTP", arm_l2(["MN.P.23.13", "MN.P.23.14", "MN.P.23.15"]), arm_l2(["MN.P.23.16", "MN.P.23.17", "MN.P.23.18"]), 3, 3))
    return rows, len(scols)


def load_gse341996():
    """NSCLC PC-9 (ex19del): 9d Osimertinib 2uM DTP vs Parental (PMID 42849656, n=6, TPM)."""
    p = download("GSE341996_tpm.csv.gz")
    vals_by_sym = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f)
        hdr = next(rdr)
        scols = hdr[1:]
        for row in rdr:
            sym = row[0].strip()
            if sym in AUDIT_GENES:
                arr = np.array([float(x) for x in row[1:]], dtype=float)
                if sym not in vals_by_sym or arr.sum() > vals_by_sym[sym].sum():
                    vals_by_sym[sym] = arr
    cidx = {c: i for i, c in enumerate(scols)}
    def arm_l2(cols):
        idxs = [cidx[c] for c in cols]
        return {g: list(np.log2(vals[idxs] + 1.0)) for g, vals in vals_by_sym.items()}

    rows = evaluate_contrast(
        "GSE341996", "NSCLC", "PC-9 (ex19del)", "9d 2uM Osi DTP", "PC9_Osi_9d_DTP",
        arm_l2(["PC9-Par-rep1", "PC9-Par-rep2", "PC9-Par-rep3"]),
        arm_l2(["PC9-DTP-rep1", "PC9-DTP-rep2", "PC9-DTP-rep3"]),
        3, 3
    )
    return rows, len(scols)


def load_gse235910():
    """EORTC-90111 Clinical Window-of-Opportunity Trial: 13 paired pre- vs post-14d oral Afatinib (40mg QD) primary human HNSCC tumor biopsies (PMID 37531234, n=26)."""
    p = download("GSE235910_counts.csv.gz")
    raw_by_sym = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split(";")
        scols = hdr[1:]
        lib_totals = np.zeros(len(scols), dtype=float)
        for line in f:
            parts = line.rstrip("\n").split(";")
            ensg = parts[0].split(".")[0].strip()
            vals = np.array([float(x) for x in parts[1:]], dtype=float)
            lib_totals += vals
            sym = ENSG_TO_SYM.get(ensg)
            if sym:
                if sym not in raw_by_sym or vals.sum() > raw_by_sym[sym].sum():
                    raw_by_sym[sym] = vals
    cidx = {c: i for i, c in enumerate(scols)}
    # Exact 13 matched Pre -> Post clinical biopsy pairs verified directly from GSE235910_series_matrix.txt.gz
    pairs = [
        ("C01", "C02"), ("C03", "C04"), ("C05", "C06"), ("C14", "C15"), ("C16", "C17"),
        ("C22", "C23"), ("C30", "C31"), ("C32", "C33"), ("C41", "C42"), ("C50", "C51"),
        ("C52", "C53"), ("C56", "C57"), ("C59", "C58"),
    ]
    pre_cols = [a for a, _ in pairs]
    post_cols = [b for _, b in pairs]
    def arm_l2(cols):
        idxs = [cidx[c] for c in cols]
        return {g: list(np.log2((vals[idxs] / lib_totals[idxs]) * 1e6 + 1.0)) for g, vals in raw_by_sym.items()}

    rows = evaluate_contrast(
        "GSE235910", "HNSCC_Clinical", "EORTC-90111 Patients (n=13 paired)", "14d 40mg QD Afatinib",
        "HNSCC_Patient_Afatinib_14d", arm_l2(pre_cols), arm_l2(post_cols), 13, 13, paired=True
    )
    return rows, len(scols)


def load_gse278222():
    """NSCLC HCC827 (ex19del): Parental vs acquired Osimertinib-resistant HCC827-OsiR (PMID 40414926, n=6, triplicate)."""
    p = download("GSE278222_counts.txt.gz")
    raw_by_sym = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        hdr = None
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = parts
                scols = hdr[6:]
                lib_totals = np.zeros(len(scols), dtype=float)
                continue
            ensg = parts[0].split(".")[0].strip()
            vals = np.array([float(x) for x in parts[6:]], dtype=float)
            lib_totals += vals
            sym = ENSG_TO_SYM.get(ensg)
            if sym:
                if sym not in raw_by_sym or vals.sum() > raw_by_sym[sym].sum():
                    raw_by_sym[sym] = vals
    cidx = {c: i for i, c in enumerate(scols)}
    def arm_l2(cols):
        idxs = [cidx[c] for c in cols]
        return {g: list(np.log2((vals[idxs] / lib_totals[idxs]) * 1e6 + 1.0)) for g, vals in raw_by_sym.items()}

    rows = evaluate_contrast(
        "GSE278222", "NSCLC", "HCC827 (ex19del)", "Chronic Acquired OsiR", "HCC827_OsiR_Res",
        arm_l2(["./HCC827-1.bam", "./HCC827-2.bam", "./HCC827-3.bam"]),
        arm_l2(["./OsiR-1.bam", "./OsiR-2.bam", "./OsiR-3.bam"]),
        3, 3
    )
    return rows, len(scols)


def load_gse324492():
    """HNSCC CAL27 & FaDu: Parental vs acquired Afatinib-resistant derivatives (PMID 42531323, n=8 afatinib-arm samples)."""
    rows = []
    n_tot = 0
    for fn, mod, cname, ccols, tcols in [
        ("GSE324492_cal27a.csv.gz", "CAL27 (HNSCC)", "CAL27_AfatinibR", ["CAL27-P-R1", "CAL27-P-R2"], ["CAL27-A-R1", "CAL27-A-R2"]),
        ("GSE324492_fadua.csv.gz", "FaDu (HNSCC)", "FaDu_AfatinibR", ["FADU-P-R1", "FADU-P-R2"], ["FADU-A-R1", "FADU-A-R2"]),
    ]:
        p = download(fn)
        vals_by_sym = {}
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
            rdr = csv.reader(f)
            hdr = next(rdr)
            scols = hdr[1:]
            n_tot += len(scols)
            for row in rdr:
                ensg = row[0].split(".")[0].strip()
                sym = ENSG_TO_SYM.get(ensg)
                if sym:
                    arr = np.array([float(x) for x in row[1:]], dtype=float)
                    if sym not in vals_by_sym or arr.sum() > vals_by_sym[sym].sum():
                        vals_by_sym[sym] = arr
        cidx = {c: i for i, c in enumerate(scols)}
        def arm_l2(cols):
            idxs = [cidx[c] for c in cols]
            return {g: list(np.log2(vals[idxs] + 1.0)) for g, vals in vals_by_sym.items()}
        rows.extend(evaluate_contrast("GSE324492", "HNSCC", mod, "Chronic Acquired AfatR", cname, arm_l2(ccols), arm_l2(tcols), 2, 2))
    return rows, n_tot


def main():
    all_rows = []
    cohort_counts = {}
    for loader, name in [
        (load_gse323366, "GSE323366"),
        (load_gse303413, "GSE303413"),
        (load_gse341996, "GSE341996"),
        (load_gse235910, "GSE235910"),
        (load_gse278222, "GSE278222"),
        (load_gse324492, "GSE324492"),
    ]:
        r, ns = loader()
        all_rows.extend(r)
        cohort_counts[name] = ns

    # Global multi-contrast BH-FDR sensitivity check across ALL gene-contrast tests
    q_glob = bh_fdr([r["p_value"] for r in all_rows])
    for r, qg in zip(all_rows, q_glob):
        r["q_value_global"] = float(qg)

    # Programmatically load tracked CellGemma predictions & annotate directional concordance
    assert CELLGEMMA_JSON.exists(), f"Missing tracked CellGemma predictions file: {CELLGEMMA_JSON}"
    cg_data = json.loads(CELLGEMMA_JSON.read_text(encoding="utf-8"))
    cg_runs = cg_data["cellgemma_runs"]
    gene_up_runs: dict[str, list[str]] = {}
    gene_dn_runs: dict[str, list[str]] = {}
    for rname, robj in cg_runs.items():
        for g in robj.get("key_up", []):
            gene_up_runs.setdefault(g, []).append(rname)
        for g in robj.get("key_down", []):
            gene_dn_runs.setdefault(g, []).append(rname)

    for r in all_rows:
        g = r["gene"]
        r["cellgemma_runs_up"] = ";".join(gene_up_runs.get(g, []))
        r["cellgemma_runs_down"] = ";".join(gene_dn_runs.get(g, []))

    out_csv = BASE_DIR / "geo_egfr_audit_results.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)

    print(f"Loaded {sum(cohort_counts.values())} bulk RNA-seq profiles across 6 GEO cohorts: {cohort_counts}")
    print(f"Wrote {out_csv} ({len(all_rows)} gene-contrast tests; global BH-FDR computed across {len(all_rows)} tests)")

    # Programmatic CellGemma directional concordance audit across benchmark contrasts
    by_gc = {(r["gene"], r["contrast"]): r for r in all_rows}
    run_benchmarks = [
        ("osimertinib", ["PC9_Osi_36h", "HCC827_Osi_14d_DTP", "HCC4006_Osi_14d_DTP", "H1975_Osi_14d_DTP", "PC9_Osi_9d_DTP"]),
        ("afatinib", ["HNSCC_Patient_Afatinib_14d", "CAL27_AfatinibR"]),
        ("amivantamab", ["PC9_Osi_36h", "HCC827_Osi_14d_DTP", "HCC4006_Osi_14d_DTP", "H1975_Osi_14d_DTP", "HNSCC_Patient_Afatinib_14d"]),
        ("EGFR_CRISPR_KO", ["PC9_Osi_36h", "HCC827_Osi_14d_DTP", "HCC4006_Osi_14d_DTP", "H1975_Osi_14d_DTP", "PC9_Osi_9d_DTP", "HNSCC_Patient_Afatinib_14d"]),
        ("EGFR_PROTAC_degrader", ["PC9_Osi_36h", "HCC827_Osi_14d_DTP", "HCC4006_Osi_14d_DTP", "H1975_Osi_14d_DTP", "PC9_Osi_9d_DTP", "HNSCC_Patient_Afatinib_14d"]),
    ]
    print("\n=== PROGRAMMATIC CELLGEMMA DIRECTIONAL CONCORDANCE AUDIT (from cellgemma_egfr_predictions.json) ===")
    for rname, c_list in run_benchmarks:
        robj = cg_runs[rname]
        pred_up = [g for g in robj["key_up"] if g in AUDIT_GENES]
        pred_dn = [g for g in robj["key_down"] if g in AUDIT_GENES]
        n_conc, n_inv, n_sig_conc, n_sig_inv = 0, 0, 0, 0
        for g in pred_up:
            for c in c_list:
                rec = by_gc.get((g, c))
                if not rec:
                    continue
                if rec["log2fc"] > 0:
                    n_conc += 1
                    if rec["q_value_global"] < 0.05:
                        n_sig_conc += 1
                elif rec["log2fc"] < 0:
                    n_inv += 1
                    if rec["q_value_global"] < 0.05:
                        n_sig_inv += 1
        for g in pred_dn:
            for c in c_list:
                rec = by_gc.get((g, c))
                if not rec:
                    continue
                if rec["log2fc"] < 0:
                    n_conc += 1
                    if rec["q_value_global"] < 0.05:
                        n_sig_conc += 1
                elif rec["log2fc"] > 0:
                    n_inv += 1
                    if rec["q_value_global"] < 0.05:
                        n_sig_inv += 1
        tot_eval = n_conc + n_inv
        tot_sig = n_sig_conc + n_sig_inv
        print(
            f"  {rname:22s} | assayed_pred={len(pred_up)}up/{len(pred_dn)}dn | "
            f"all_dir={n_conc}/{tot_eval} ({100*n_conc/max(1,tot_eval):4.1f}%) concordant | "
            f"global_FDR<0.05={n_sig_conc}/{tot_sig} ({100*n_sig_conc/max(1,tot_sig):4.1f}%) concordant, {n_sig_inv}/{tot_sig} inverted"
        )

    # Print clean summary matrix across key contrasts
    key_contrasts = [
        "PC9_Osi_36h", "H1650_Osi_36h", "HCC827_Osi_14d_DTP", "HCC4006_Osi_14d_DTP",
        "H1975_Osi_14d_DTP", "PC9_Osi_9d_DTP", "HNSCC_Patient_Afatinib_14d",
        "HCC827_OsiR_Res", "CAL27_AfatinibR", "FaDu_AfatinibR",
    ]
    print(f"\n{'Gene':9s} | " + " | ".join(f"{c[:9]:>9s}" for c in key_contrasts))
    for g in AUDIT_GENES:
        cells = []
        for c in key_contrasts:
            r = by_gc.get((g, c))
            if not r:
                cells.append(f"{'NA':>9s}")
            else:
                star = "**" if r["q_value_global"] < 0.05 else ("*" if r["q_value"] < 0.05 else "")
                cells.append(f"{r['log2fc']:+6.2f}{star:<3s}")
        print(f"{g:9s} | " + " | ".join(cells))


if __name__ == "__main__":
    main()

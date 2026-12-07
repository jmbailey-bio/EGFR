"""Reproducible DepMap CRISPR (Chronos) co-dependency audit for EGFR (ENSG00000146648)
using Open Targets Platform 26.09 Chronos gene-effect scores (ingesting DepMap 2026Q1) joined to
official Broad DepMap 24Q4 Model.csv & somatic mutation annotations.

Audits every cell line's Oncotree histology, EngineeredModel flag, and verified Cellosaurus
lineage exclusions so engineered derivatives, neuroendocrine/SCLC tumors, mucoepidermoid/thyroid
squamous carcinomas, salivary/NUT carcinomas, embryonal tumors, misidentified melanoma lines,
and sarcomatoid/gliosarcoma models do not leak into epithelial NSCLC, HNSCC, or non-sarcomatous
Diffuse Glioma subgroups.
"""

import csv
import json
import math
import statistics
import urllib.request
from collections import Counter
from pathlib import Path

from scipy.stats import mannwhitneyu

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Official Broad DepMap 24Q4 Public release (Figshare article 27993248)
DEPMAP_MODEL_URL = "https://ndownloader.figshare.com/files/51065297"
DEPMAP_HOTSPOT_URL = "https://ndownloader.figshare.com/files/51065750"
DEPMAP_SOMATIC_URL = "https://ndownloader.figshare.com/files/51065732"

MODEL_FILE = CACHE_DIR / "Model.csv"
HOTSPOT_FILE = CACHE_DIR / "OmicsSomaticMutationsMatrixHotspot.csv"
EGFR_SOMATIC_FILE = CACHE_DIR / "depmap_24q4_egfr_somatic_mutations.csv"

# Verified Ensembl IDs via Open Targets Platform GraphQL v4 (approvedSymbol asserted on fetch)
GENES = {
    "EGFR":   "ENSG00000146648",
    "ERBB2":  "ENSG00000141736",
    "ERBB3":  "ENSG00000065361",
    "MET":    "ENSG00000105976",
    "AXL":    "ENSG00000167601",
    "PTPN11": "ENSG00000179295",
    "SOS1":   "ENSG00000115904",
    "SHC1":   "ENSG00000160691",
    "GRB2":   "ENSG00000177885",
    "GAB1":   "ENSG00000109458",
    "KRAS":   "ENSG00000133703",
    "RAF1":   "ENSG00000132155",
    "MAPK1":  "ENSG00000100030",
    "PIK3CA": "ENSG00000121879",
    "MYC":    "ENSG00000136997",
    "CCND1":  "ENSG00000110092",
    "CDK4":   "ENSG00000135446",
    "CDK6":   "ENSG00000105810",
    "BCL2L1": "ENSG00000171552",
    "MCL1":   "ENSG00000143384",
    "YAP1":   "ENSG00000137693",
    "GPX4":   "ENSG00000167468",
}

QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    depMapEssentiality {
      tissueName
      screens {
        depmapId
        cellLineName
        diseaseFromSource
        geneEffect
      }
    }
  }
}
"""

# Pure epithelial NSCLC subtypes (excludes SCLC, Lung Carcinoid, SMARCA4-deficient undifferentiated,
# NUT Carcinoma, Mucoepidermoid Carcinoma, and Giant Cell / sarcomatoid carcinoma)
NSCLC_ALLOWED_SUBTYPES = {
    "Lung Adenocarcinoma",
    "Lung Squamous Cell Carcinoma",
    "Large Cell Lung Carcinoma",
    "Non-Small Cell Lung Cancer",
    "Lung Adenosquamous Carcinoma",
    "Poorly Differentiated Non-Small Cell Lung Cancer",
}

# Pure non-sarcomatous Diffuse Glioma subtypes (excludes Gliosarcoma, Embryonal/Medulloblastoma/ATRT/PNET, Meningioma)
GLIOMA_ALLOWED_SUBTYPES = {
    "Glioblastoma",
    "Astrocytoma",
    "Anaplastic Astrocytoma",
    "Oligodendroglioma",
}

# Verified Cellosaurus misclassified / non-epithelial / engineered derivatives excluded from clinical subgroups
NSCLC_CELLOSAURUS_EXCL = {
    "ACH-000585": "EPLC-272H (Cellosaurus: lung mucoepidermoid carcinoma)",
}
HNSCC_CELLOSAURUS_EXCL = {
    "ACH-000163": "SW579 (Cellosaurus: thyroid squamous cell carcinoma)",
    "ACH-002042": "T3M-5 (Cellosaurus: thyroid squamous cell carcinoma)",
}
GLIOMA_CELLOSAURUS_EXCL = {
    "ACH-000676": "LN-464 (Cellosaurus: misidentified probable melanoma)",
    "ACH-002269": "LNZTA3WT4 (Cellosaurus: engineered TP53/reporter derivative of LNZ308, PT-zboiLS)",
}
# Retained Diffuse Glioma lines with historical GBM-vs-astrocytoma annotation nuances (disclosed transparently)
GBM_ANNOTATION_NUANCES = {
    "ACH-000200": "NMC-G1 (DepMap Oncotree Glioblastoma; historical astrocytoma/glioma annotation)",
    "ACH-000760": "LNZ308 (DepMap Oncotree Glioblastoma; p53-null astrocytoma/GBM parental of LNZTA3WT4)",
    "ACH-000863": "DBTRG-05MG (DepMap Oncotree Glioblastoma; recurrent astrocytoma/GBM annotation)",
}

# Canonical oncogenic EGFR kinase-domain activating/resistance variants (exons 18-21: G719X, ex19del, ex20ins, S768I, T790M, L858R, L861Q)
CANONICAL_EGFR_KINASE_MARKERS = (
    "E746", "L747", "T751", "S752", "K745",
    "G719", "S768", "D770", "N771", "H773", "V769", "A767",
    "T790M", "C797", "L858R", "L861Q",
)


def ot_query(sym: str, ensg: str):
    cache_p = CACHE_DIR / f"{sym}_{ensg}.json"
    if cache_p.exists():
        return json.loads(cache_p.read_text(encoding="utf-8"))
    payload = json.dumps({"query": QUERY, "variables": {"id": ensg}}).encode()
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "jmbailey-bio-egfr/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        body = json.loads(r.read().decode("utf-8"))
    tgt = body["data"]["target"]
    assert tgt is not None, f"Null target for {sym} ({ensg})"
    assert tgt["approvedSymbol"] == sym, f"Symbol mismatch: expected {sym}, got {tgt['approvedSymbol']}"
    data = tgt["depMapEssentiality"] or []
    cache_p.write_text(json.dumps(data), encoding="utf-8")
    return data


def load_models() -> dict[str, dict[str, str]]:
    if not MODEL_FILE.exists():
        req = urllib.request.Request(DEPMAP_MODEL_URL, headers={"User-Agent": "jmbailey-bio-egfr/1.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            MODEL_FILE.write_bytes(r.read())
    models = {}
    with open(MODEL_FILE, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            models[row["ModelID"]] = row
    return models


def load_egfr_somatic_mutations() -> tuple[dict[str, list[dict]], dict[str, bool]]:
    """Fetch official Broad DepMap 24Q4 EGFR somatic mutations (missense hotspots + in-frame ex19del/ex20ins)."""
    if not HOTSPOT_FILE.exists():
        req = urllib.request.Request(DEPMAP_HOTSPOT_URL, headers={"User-Agent": "jmbailey-bio-egfr/1.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            HOTSPOT_FILE.write_bytes(r.read())

    if not EGFR_SOMATIC_FILE.exists():
        req = urllib.request.Request(DEPMAP_SOMATIC_URL, headers={"User-Agent": "jmbailey-bio-egfr/1.0"})
        with urllib.request.urlopen(req, timeout=180) as r, open(EGFR_SOMATIC_FILE, "w", encoding="utf-8") as out:
            hdr = r.readline().decode("utf-8", errors="replace")
            out.write(hdr)
            cols = next(csv.reader([hdr]))
            hc_idx = cols.index("HugoSymbol")
            for raw in r:
                if b",EGFR," in raw or b'"EGFR"' in raw:
                    line = raw.decode("utf-8", errors="replace")
                    row = next(csv.reader([line]))
                    if len(row) > hc_idx and row[hc_idx] == "EGFR":
                        out.write(line)

    hotspot_egfr = {}
    with open(HOTSPOT_FILE, encoding="utf-8") as f:
        rdr = csv.reader(f)
        hdr = next(rdr)
        idx_egfr = [i for i, h in enumerate(hdr) if h.startswith("EGFR (")][0]
        for row in rdr:
            hotspot_egfr[row[0]] = float(row[idx_egfr]) > 0

    by_model: dict[str, list[dict]] = {}
    with open(EGFR_SOMATIC_FILE, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            by_model.setdefault(row["ModelID"], []).append(row)

    # Assert 100% coverage of hotspot matrix calls inside extracted somatic mutation table
    missing_hot = {m for m, flag in hotspot_egfr.items() if flag} - set(by_model.keys())
    assert not missing_hot, f"Hotspot EGFR models missing from somatic extraction: {missing_hot}"
    return by_model, hotspot_egfr


def is_canonical_egfr_kinase_mutant(muts: list[dict]) -> tuple[bool, list[str]]:
    hits = []
    for m in muts:
        pc = m.get("ProteinChange", "") or ""
        vi = m.get("VariantInfo", "") or ""
        ex = m.get("Exon", "") or ""
        if any(mk in pc for mk in CANONICAL_EGFR_KINASE_MARKERS):
            hits.append(pc)
        elif ex.startswith(("18/", "19/", "20/", "21/")) and ("inframe" in vi or m.get("Hotspot") == "True"):
            hits.append(pc or vi)
    return (len(hits) > 0), hits


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else 0.0


def pct_ess(vals: list[float]) -> float:
    return round(100.0 * sum(v < -0.5 for v in vals) / len(vals), 1) if vals else 0.0


def med_val(vals: list[float]) -> float:
    return round(statistics.median(vals), 4) if vals else 0.0


def mwu_two_sided_p(xs: list[float], ys: list[float]) -> str:
    if len(xs) < 2 or len(ys) < 2:
        return ""
    _, pval = mannwhitneyu(xs, ys, alternative="two-sided")
    return f"{float(pval):.3e}"


def main():
    models = load_models()
    egfr_muts, hotspot_egfr = load_egfr_somatic_mutations()

    # Load all 22 genes from Open Targets GraphQL DepMap essentiality
    raw_scores: dict[str, dict[str, float]] = {}
    cell_meta: dict[str, tuple[str, str, str]] = {}
    for sym, ensg in GENES.items():
        smap = {}
        for t in ot_query(sym, ensg):
            tname = t.get("tissueName") or ""
            for sc in t.get("screens") or []:
                ge = sc.get("geneEffect")
                if ge is None:
                    continue
                cid = sc["depmapId"]
                smap[cid] = float(ge)
                if cid not in cell_meta:
                    cell_meta[cid] = (
                        sc.get("cellLineName") or "",
                        tname,
                        sc.get("diseaseFromSource") or "",
                    )
        raw_scores[sym] = smap

    all_raw_ids = sorted(raw_scores["EGFR"].keys())
    engineered_ids = sorted(c for c in all_raw_ids if models.get(c, {}).get("EngineeredModel", "").strip())
    # Exclude ALL DepMap 24Q4 EngineeredModel-flagged derivatives (n=15, incl. Lung HCC-827-GR5 & A549_CRAF_KD)
    excluded_set = set(engineered_ids)

    gene_scores = {
        sym: {cid: val for cid, val in smap.items() if cid not in excluded_set}
        for sym, smap in raw_scores.items()
    }
    egfr = gene_scores["EGFR"]

    # Transparent metadata audit on the 1,193-line non-engineered DepMap panel (OT 26.09 / DepMap 2026Q1 joined to 24Q4 Model.csv)
    missing_24q4_meta_ids = sorted(c for c in egfr if c not in models)
    non_cancerous_24q4_ids = sorted(
        c for c in egfr
        if c in models and "non-cancer" in (models[c].get("OncotreePrimaryDisease") or "").lower()
    )

    # Strict Oncotree + Cellosaurus histology audit across Lung, Head and Neck, and CNS/Brain
    nsclc_lines = []
    nsclc_excluded_hist = Counter()
    hnscc_lines = []
    hnscc_excluded_hist = Counter()
    glioma_lines = []
    gbm_lines = []
    cns_excluded_hist = Counter()

    for cid in sorted(egfr.keys()):
        m = models.get(cid, {})
        lin = m.get("OncotreeLineage", "")
        prim = m.get("OncotreePrimaryDisease", "")
        sub = m.get("OncotreeSubtype", "")

        if lin == "Lung":
            if cid in NSCLC_CELLOSAURUS_EXCL:
                nsclc_excluded_hist[("Cellosaurus_Excl", NSCLC_CELLOSAURUS_EXCL[cid])] += 1
            elif prim == "Non-Small Cell Lung Cancer" and sub in NSCLC_ALLOWED_SUBTYPES:
                nsclc_lines.append(cid)
            else:
                nsclc_excluded_hist[(prim, sub)] += 1
        elif lin == "Head and Neck":
            if cid in HNSCC_CELLOSAURUS_EXCL:
                hnscc_excluded_hist[("Cellosaurus_Excl", HNSCC_CELLOSAURUS_EXCL[cid])] += 1
            elif prim == "Head and Neck Squamous Cell Carcinoma":
                hnscc_lines.append(cid)
            else:
                hnscc_excluded_hist[(prim, sub)] += 1
        elif lin == "CNS/Brain":
            if cid in GLIOMA_CELLOSAURUS_EXCL:
                cns_excluded_hist[("Cellosaurus_Excl", GLIOMA_CELLOSAURUS_EXCL[cid])] += 1
            elif prim == "Diffuse Glioma" and sub in GLIOMA_ALLOWED_SUBTYPES:
                glioma_lines.append(cid)
                if sub == "Glioblastoma":
                    gbm_lines.append(cid)
            else:
                cns_excluded_hist[(prim, sub)] += 1

    # Stratify NSCLC strictly by canonical somatic EGFR kinase-domain mutation status
    nsclc_egfr_mut = []
    nsclc_egfr_wt = []
    nsclc_mut_details = []
    for cid in nsclc_lines:
        is_mut, hits = is_canonical_egfr_kinase_mutant(egfr_muts.get(cid, []))
        if is_mut:
            nsclc_egfr_mut.append(cid)
            nsclc_mut_details.append((cid, cell_meta[cid][0], models[cid]["OncotreeSubtype"], hits, round(egfr[cid], 4)))
        else:
            nsclc_egfr_wt.append(cid)

    # Also check Glioma extracellular EGFR hotspot mutants (A289D/V, G598V, L62R)
    glioma_egfr_mut = [c for c in glioma_lines if hotspot_egfr.get(c, False)]

    egfr_dep_pan = [c for c, v in egfr.items() if v < -0.5]
    nsclc_dep = [c for c in nsclc_lines if egfr[c] < -0.5]
    nsclc_mut_dep = [c for c in nsclc_egfr_mut if egfr[c] < -0.5]
    nsclc_wt_dep = [c for c in nsclc_egfr_wt if egfr[c] < -0.5]
    hnscc_dep = [c for c in hnscc_lines if egfr[c] < -0.5]
    glioma_dep = [c for c in glioma_lines if egfr[c] < -0.5]
    gbm_dep = [c for c in gbm_lines if egfr[c] < -0.5]

    print(f"Raw Open Targets 26.09 (DepMap 2026Q1) CRISPR lines: {len(all_raw_ids)}")
    print(f"Excluded DepMap 24Q4 EngineeredModel derivatives (n={len(engineered_ids)}): {[(c, cell_meta[c][0], models[c]['EngineeredModel']) for c in engineered_ids if models[c]['OncotreeLineage']=='Lung']} (+ {len(engineered_ids)-2} non-lung)")
    print(f"Non-engineered DepMap panel: N = {len(egfr)} unique lines ({len(missing_24q4_meta_ids)} lacking 24Q4 Model.csv metadata; {len(non_cancerous_24q4_ids)} carrying 24Q4 Non-Cancerous designations)")
    print(f"Pan-panel EGFR-dependent (Chronos < -0.5): {len(egfr_dep_pan)}/{len(egfr)} ({100*len(egfr_dep_pan)/len(egfr):.1f}%, med={med_val([egfr[c] for c in egfr_dep_pan]):.4f})")
    print(f"\nNSCLC pure epithelial (n={len(nsclc_lines)}; excluded non-epithelial/neuroendocrine/sarcomatoid/Cellosaurus: {dict(nsclc_excluded_hist)}):")
    print(f"  NSCLC All EGFR-dep:         {len(nsclc_dep)}/{len(nsclc_lines)} ({100*len(nsclc_dep)/len(nsclc_lines):.1f}%)")
    print(f"  NSCLC EGFR-kinase-mut (n={len(nsclc_egfr_mut)}): EGFR-dep={len(nsclc_mut_dep)}/{len(nsclc_egfr_mut)} ({100*len(nsclc_mut_dep)/len(nsclc_egfr_mut):.1f}%, med={med_val([egfr[c] for c in nsclc_egfr_mut]):.4f})")
    for row in sorted(nsclc_mut_details, key=lambda x: x[4]):
        print(f"    {row}")
    print(f"  NSCLC EGFR-WT         (n={len(nsclc_egfr_wt)}): EGFR-dep={len(nsclc_wt_dep)}/{len(nsclc_egfr_wt)} ({100*len(nsclc_wt_dep)/len(nsclc_egfr_wt):.1f}%, med={med_val([egfr[c] for c in nsclc_egfr_wt]):.4f})")
    print(f"  NSCLC EGFR-WT EGFR-dep lines (n={len(nsclc_wt_dep)}): {[(c, cell_meta[c][0], models[c]['OncotreeSubtype'], round(egfr[c],3)) for c in sorted(nsclc_wt_dep, key=lambda x: egfr[x])]}")
    print(f"\nHNSCC pure squamous (n={len(hnscc_lines)}; excluded: {dict(hnscc_excluded_hist)}):")
    print(f"  HNSCC EGFR-dep:             {len(hnscc_dep)}/{len(hnscc_lines)} ({100*len(hnscc_dep)/len(hnscc_lines):.1f}%, med_all={med_val([egfr[c] for c in hnscc_lines]):.4f}, med_dep={med_val([egfr[c] for c in hnscc_dep]):.4f})")
    print(f"\nCNS Diffuse Glioma pure non-sarcomatous (n={len(glioma_lines)}; GBM n={len(gbm_lines)}; excluded: {dict(cns_excluded_hist)}):")
    print(f"  Diffuse Glioma EGFR-dep:    {len(glioma_dep)}/{len(glioma_lines)} ({100*len(glioma_dep)/len(glioma_lines):.1f}%, med_all={med_val([egfr[c] for c in glioma_lines]):.4f})")
    print(f"  Glioblastoma   EGFR-dep:    {len(gbm_dep)}/{len(gbm_lines)} ({100*len(gbm_dep)/len(gbm_lines):.1f}%, med_all={med_val([egfr[c] for c in gbm_lines]):.4f})")
    print(f"  Glioma EGFR-ECD hotspot mut (n={len(glioma_egfr_mut)}): {[(c, cell_meta[c][0], round(egfr[c],3)) for c in glioma_egfr_mut]}")

    # Write audited subgroup manifest to .cache for traceability
    audit_manifest = {
        "chronos_source": "Open Targets Platform 26.09 (DepMap 2026Q1)",
        "metadata_source": "Broad DepMap 24Q4 Model.csv & OmicsSomaticMutations.csv",
        "raw_total_lines": len(all_raw_ids),
        "excluded_engineered_n": len(engineered_ids),
        "non_engineered_panel_n": len(egfr),
        "missing_24q4_metadata_n": len(missing_24q4_meta_ids),
        "non_cancerous_24q4_n": len(non_cancerous_24q4_ids),
        "nsclc_n": len(nsclc_lines),
        "nsclc_egfr_mut_n": len(nsclc_egfr_mut),
        "nsclc_egfr_wt_n": len(nsclc_egfr_wt),
        "nsclc_egfr_dep_n": len(nsclc_dep),
        "nsclc_wt_egfr_dep_n": len(nsclc_wt_dep),
        "hnscc_n": len(hnscc_lines),
        "hnscc_egfr_dep_n": len(hnscc_dep),
        "glioma_n": len(glioma_lines),
        "glioma_egfr_dep_n": len(glioma_dep),
        "glioma_egfr_median": med_val([egfr[c] for c in glioma_lines]),
        "gbm_n": len(gbm_lines),
        "gbm_egfr_dep_n": len(gbm_dep),
        "gbm_egfr_median": med_val([egfr[c] for c in gbm_lines]),
        "nsclc_mut_lines": nsclc_mut_details,
        "pc14_pc9_same_donor_note": "PC-14 (ACH-000030) and PC-9 (ACH-000779) share PatientID PT-nDRyc6 (documented same-donor derivative/synonym); genuinely unscreened canonical mutant lines are HCC4006, NCI-H3255, HCC2935, HCC-2279 (n=4).",
        "cellosaurus_lineage_exclusions": {
            "NSCLC": NSCLC_CELLOSAURUS_EXCL,
            "HNSCC": HNSCC_CELLOSAURUS_EXCL,
            "Diffuse_Glioma": GLIOMA_CELLOSAURUS_EXCL,
        },
        "gbm_annotation_nuances": GBM_ANNOTATION_NUANCES,
        "nsclc_excluded_histologies": {f"{k[0]} / {k[1]}": v for k, v in nsclc_excluded_hist.items()},
        "hnscc_excluded_histologies": {f"{k[0]} / {k[1]}": v for k, v in hnscc_excluded_hist.items()},
        "cns_excluded_histologies": {f"{k[0]} / {k[1]}": v for k, v in cns_excluded_hist.items()},
    }
    (CACHE_DIR / "egfr_depmap_audit_manifest.json").write_text(json.dumps(audit_manifest, indent=2), encoding="utf-8")

    # Compute pan-panel + lineage-stratified essentiality rates, medians, Pearson r with EGFR, and two-sided Mann-Whitney U tests
    mut_set = set(nsclc_egfr_mut)
    rows = []
    print(f"\n{'Gene':8s} | {'Pan%':5s} | {'NSall%':6s} {'NSmut%':6s} {'NSwt%':6s} {'NSdep%':6s} | {'HNSCC%':6s} {'HNdep%':6s} | {'Glio%':5s} {'GBM%':5s} | {'rPan':6s} {'rNS':6s} {'rHN':6s} | {'MWU_NS':9s} {'MWU_Pan':9s}")
    for sym in GENES:
        sm = gene_scores[sym]
        v_pan = [sm[c] for c in egfr if c in sm]
        v_pan_other = [sm[c] for c in egfr if c in sm and c not in mut_set]
        v_pan_dep = [sm[c] for c in egfr_dep_pan if c in sm]
        v_ns_all = [sm[c] for c in nsclc_lines if c in sm]
        v_ns_mut = [sm[c] for c in nsclc_egfr_mut if c in sm]
        v_ns_mut_dep = [sm[c] for c in nsclc_mut_dep if c in sm]
        v_ns_wt = [sm[c] for c in nsclc_egfr_wt if c in sm]
        v_ns_wt_dep = [sm[c] for c in nsclc_wt_dep if c in sm]
        v_ns_dep = [sm[c] for c in nsclc_dep if c in sm]
        v_hn_all = [sm[c] for c in hnscc_lines if c in sm]
        v_hn_dep = [sm[c] for c in hnscc_dep if c in sm]
        v_gl_all = [sm[c] for c in glioma_lines if c in sm]
        v_gbm_all = [sm[c] for c in gbm_lines if c in sm]

        sh_pan = [c for c in egfr if c in sm]
        sh_ns = [c for c in nsclc_lines if c in sm]
        sh_hn = [c for c in hnscc_lines if c in sm]
        sh_gl = [c for c in glioma_lines if c in sm]

        r_pan = round(pearson([egfr[c] for c in sh_pan], [sm[c] for c in sh_pan]), 4)
        r_ns = round(pearson([egfr[c] for c in sh_ns], [sm[c] for c in sh_ns]), 4)
        r_hn = round(pearson([egfr[c] for c in sh_hn], [sm[c] for c in sh_hn]), 4)
        r_gl = round(pearson([egfr[c] for c in sh_gl], [sm[c] for c in sh_gl]), 4)
        p_mwu_ns = mwu_two_sided_p(v_ns_mut, v_ns_wt)
        p_mwu_pan = mwu_two_sided_p(v_ns_mut, v_pan_other)

        row = {
            "gene": sym,
            "ensembl_id": GENES[sym],
            "pan_n": len(v_pan),
            "pan_pct_ess": pct_ess(v_pan),
            "pan_median": med_val(v_pan),
            "pan_egfr_dep_n": len(v_pan_dep),
            "pan_egfr_dep_pct_ess": pct_ess(v_pan_dep),
            "pan_egfr_dep_median": med_val(v_pan_dep),
            "nsclc_all_n": len(v_ns_all),
            "nsclc_all_pct_ess": pct_ess(v_ns_all),
            "nsclc_all_median": med_val(v_ns_all),
            "nsclc_egfr_mut_n": len(v_ns_mut),
            "nsclc_egfr_mut_pct_ess": pct_ess(v_ns_mut),
            "nsclc_egfr_mut_median": med_val(v_ns_mut),
            "nsclc_egfr_mut_dep_n": len(v_ns_mut_dep),
            "nsclc_egfr_mut_dep_pct_ess": pct_ess(v_ns_mut_dep),
            "nsclc_egfr_mut_dep_median": med_val(v_ns_mut_dep),
            "nsclc_egfr_wt_n": len(v_ns_wt),
            "nsclc_egfr_wt_pct_ess": pct_ess(v_ns_wt),
            "nsclc_egfr_wt_median": med_val(v_ns_wt),
            "nsclc_egfr_wt_dep_n": len(v_ns_wt_dep),
            "nsclc_egfr_wt_dep_pct_ess": pct_ess(v_ns_wt_dep),
            "nsclc_egfr_wt_dep_median": med_val(v_ns_wt_dep),
            "nsclc_egfr_dep_n": len(v_ns_dep),
            "nsclc_egfr_dep_pct_ess": pct_ess(v_ns_dep),
            "nsclc_egfr_dep_median": med_val(v_ns_dep),
            "hnscc_all_n": len(v_hn_all),
            "hnscc_all_pct_ess": pct_ess(v_hn_all),
            "hnscc_all_median": med_val(v_hn_all),
            "hnscc_egfr_dep_n": len(v_hn_dep),
            "hnscc_egfr_dep_pct_ess": pct_ess(v_hn_dep),
            "hnscc_egfr_dep_median": med_val(v_hn_dep),
            "glioma_all_n": len(v_gl_all),
            "glioma_all_pct_ess": pct_ess(v_gl_all),
            "glioma_all_median": med_val(v_gl_all),
            "gbm_all_n": len(v_gbm_all),
            "gbm_all_pct_ess": pct_ess(v_gbm_all),
            "gbm_all_median": med_val(v_gbm_all),
            "r_with_egfr_pan": r_pan,
            "r_with_egfr_nsclc": r_ns,
            "r_with_egfr_hnscc": r_hn,
            "r_with_egfr_glioma": r_gl,
            "mwu_p_mut_vs_wt_nsclc": p_mwu_ns,
            "mwu_p_mut_vs_pan_other": p_mwu_pan,
        }
        rows.append(row)
        print(
            f"{sym:8s} | {row['pan_pct_ess']:5.1f} | "
            f"{row['nsclc_all_pct_ess']:6.1f} {row['nsclc_egfr_mut_pct_ess']:6.1f} {row['nsclc_egfr_wt_pct_ess']:6.1f} {row['nsclc_egfr_dep_pct_ess']:6.1f} | "
            f"{row['hnscc_all_pct_ess']:6.1f} {row['hnscc_egfr_dep_pct_ess']:6.1f} | "
            f"{row['glioma_all_pct_ess']:5.1f} {row['gbm_all_pct_ess']:5.1f} | "
            f"{r_pan:+6.3f} {r_ns:+6.3f} {r_hn:+6.3f} | {p_mwu_ns:>9s} {p_mwu_pan:>9s}"
        )

    out_csv = BASE_DIR / "depmap_egfr_codependencies.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {out_csv} ({len(rows)} rows)")


if __name__ == "__main__":
    main()

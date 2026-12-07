"""Compile EGFR_Translational_Pharmacology_Preprint.md into a publication-typeset 300-DPI preprint PDF via Headless Chrome."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "EGFR_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "EGFR_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_EGFR_DepMap_and_GEO_Audit.png": (
        "Figure 1. Cellosaurus-Curated DepMap EGFR Co-Dependencies and Six-Cohort Human Bulk RNA-Seq Audit of CellGemma. "
        "(A) Open Targets 26.09 (DepMap 2026Q1) Chronos essentiality rates (geneEffect < −0.5; N = 1,193 non-engineered DepMap panel joined to "
        "Broad DepMap 24Q4 annotations after excluding 15 EngineeredModel entries) contrasting EGFR-mutant NSCLC (n = 5), pure squamous HNSCC "
        "(n = 70, excluding SW579/T3M-5), and non-sarcomatous Diffuse Glioma (n = 68, excluding LN-464/LNZTA3WT4) against pan-panel controls "
        "(diamonds), highlighting selective proximal SHC1 (80.0% EGFR-mut NSCLC vs. 10.3% pan-panel, Mann–Whitney p = 1.26 × 10⁻³, NSCLC r = +0.43) "
        "and GAB1 enrichment versus pan-essential MYC/BCL2L1 and 0.0% EGFR-mutant NSCLC MET/AXL essentiality. "
        "(B) Empirical log₂ fold-change heatmap across N = 76 human bulk RNA-seq profiles (27 genes × 9 focal contrasts; 532 total tests; "
        "* local BH-FDR q < 0.05, ** global BH-FDR q < 0.05) showing G2/M mitotic inversion of CellGemma EGFR CRISPR KO (except HCC4006 CCNB1 +0.08 NS; "
        "0/7 clinical HNSCC mitotic genes reaching global FDR), osimertinib MAPK omission, heterogeneous mtDNA trajectories (suppressed in HCC4006, flat "
        "in EORTC-90111 HNSCC biopsies GSE235910, elevated in H1975 persisters), and MT2A/MT1X/MT1E refutation alongside FASN/SCD/SLC2A1 shutdown, "
        "acute ERBB2/ERBB3 rebound, and chronic/clinical VIM EMT drift."
    ),
    "figures/Figure2_EGFR_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. NSCLC_Only OpenFDA FAERS Active Comparators, Order-Invariant Union-Find Disjoint DDIs, and Hardened Per-Course IO Timing. "
        "(A) NSCLC_Only OpenFDA API report-level RORs (95% CI, log scale; N = 128,995) across five focal agents—osimertinib (Cardiomyopathy ROR 2.32, "
        "QTc/TdP ROR 5.39), lazertinib (VTE ROR 3.47, IRR ROR 4.61, Derm ROR 4.87), amivantamab (VTE ROR 2.69, IRR ROR 11.38, Derm ROR 3.36), "
        "afatinib (Derm ROR 4.77, low cardio/QTc), and erlotinib (Derm ROR 3.33, VTE ROR 1.37). "
        "(B) Strictly order-invariant pairwise Union-Find patient-deduplicated (18,118 raw reports → 15,591 unique clusters; 899 explicit duplicate IDs "
        "+ 286 heuristic fingerprints collapsed), entry-suspect, disjoint Fisher exact DDIs across all nine plotted rows: osimertinib vs. amivantamab "
        "(no lazertinib) cardiomyopathy (OR 17.68, p = 2.7 × 10⁻¹⁷; strict chemo-excluded OR 11.88) and QTc/TdP (OR 26.37, p = 1.1 × 10⁻⁹); "
        "osimertinib + QTc co-drugs (OR 6.40, p = 8.7 × 10⁻¹⁰; attenuated from raw OR 8.68; non-Class-III QTc sensitivity OR 3.15, p = 3.7 × 10⁻³); "
        "osimertinib + anti-PD-(L)1 ILD (OR 3.50, p = 1.0 × 10⁻¹¹) and hepatotoxicity (OR 3.24, p = 8.3 × 10⁻⁷); MARIPOSA amivantamab + lazertinib "
        "vs. osimertinib (NSCLC_Entry) VTE (OR 2.70, p = 1.0 × 10⁻³), IRR (OR 46.81, p = 5.6 × 10⁻³¹), and dermatologic/paronychia (OR 6.38, p = 6.4 × 10⁻²⁴); "
        "and Row 9 MARIPOSA amivantamab + lazertinib vs. amivantamab (no lazertinib) dermatologic/paronychia (All_Suspect OR 1.98, p = 4.4 × 10⁻¹²). "
        "Footer dynamically summarizes all 376 osimertinib + IO clusters (41 pure prior ≤90 d [53.7% ILD, 40.9% all-cause death], 10 prior >90 d, 8 concurrent, "
        "303 undated, 1 post-Osi, 13 indeterminate)."
    ),
    "figures/Figure3_EGFR_3D_SASA_Lysines_and_PROTAC_Space.png": (
        "Figure 3. Experimental 1.11–2.84 Å EGFR Proximal Surface Lysine Map and Standalone RDKit PROTAC Physicochemical Space. "
        "(A) 160-point Fibonacci Shrake–Rupley lysine side-chain SASA vs. exit-atom to NZ distance (≤ 30 Å cutoff; unclipped from 3.0 Å showing 9D3V "
        "catalytic K745 at 3.85 Å; loaded strictly from tracked egfr_pdb_lysines.csv) mapping two orthogonal proximal POI–E3 interface faces (shaded "
        "rectangle: 5–15 Å, SASA ≥ 40 Å²): ATP solvent-front exits (9XU9 A1E1C C01 92.1% SASA, 8D76 BLU-945 series compound 24 C11 62.2%, 6JX0 "
        "osimertinib C12 82.9%, 9D3V AUR-3418 C1 39.5%) adjacent to N-lobe/hinge K716 (5.8–6.0 Å), K913 (11.6 Å), and K714 (16.1 Å) versus αC-helix-out "
        "allosteric exits completely spared from C797S (9.8–10.4 Å) and G796X (10.4–10.6 Å) mutations (6DUK JBJ-04-125-02 N22 facing C-lobe K875 at "
        "6.0 Å; 1.11 Å 8A2D KXY O49 100.0% free facing K754 at 11.4 Å). (B) In silico RDKit TPSA vs. Crippen cLogP with separate color encoding "
        "(teal BasN = 0 vs. red BasN = 1) and shape encoding (circle CRBN PROTAC, triangle VHL PROTAC, square reference warhead; shaded rectangle: "
        "cLogP ≤ 5.0, TPSA ≤ 195 Å²), highlighting compact ex19del+L858R C797S blueprints EGFR-PROTAC-4 (AUR3418–CRBN; 767.89 Da, cLogP 2.67) and "
        "EGFR-PROTAC-3 (AUR3418–VHL; 884.12 Da) plus L858R-selective allosteric EGFR-PROTAC-1/2 versus BasN = 1 osimertinib controls (PROTAC-5/6)."
    ),
    "figures/Figure4_EGFR_PROTAC_2D_Structures.png": (
        "Figure 4. 100% Standalone Offline RDKit-Validated 2D Chemical Structures of Verified EGFR Warheads and Six CCD-Anchored PROTAC Blueprints. "
        "(A) Top row shows clinical, allosteric, and fourth-generation reversible reference warheads verified directly against RCSB CCD graphs: "
        "osimertinib (6JX0 YY3), JBJ-04-125-02 (6DUK JBJ), BLU-945 series compound 24 (8D76 QFO), and 2025-released triple-mutant AUR-3418 (9D3V A1A5V). "
        "(B) Bottom three rows depict Series 1 L858R-selective allosteric C797S+G796X+L718Q-spared N-acylated BasN = 0 blueprints at 6DUK N22 "
        "(EGFR-PROTAC-1/2), Series 2 compact ex19del+L858R C797S-active BasN = 0 blueprints at 9D3V C1 (EGFR-PROTAC-3/4), and Series 3 covalent/reversible "
        "osimertinib BasN = 1 controls at 6JX0 C12 / 9BY4 Q6K C26/C27 (EGFR-PROTAC-5/6), all passing 8/8 automated negative-control assertions."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_EGFR_DepMap_and_GEO_Audit\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_EGFR_DepMap_and_GEO_Audit.png", 3.90),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_EGFR_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_EGFR_Stratified_FAERS_Forest_Plot.png", 3.30),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_EGFR_3D_SASA_Lysines_and_PROTAC_Space\.png</a>, and <strong>Figure 4</strong>, <a[^>]*>Figure4_EGFR_PROTAC_2D_Structures\.png</a>\.\)</em></p>",
            "",
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    m3 = "<h3>4.2 "
    assert m3 in html, "Missing Section 4.2 marker for Figure 3 placement"
    fig3_html = make_figure_html("figures/Figure3_EGFR_3D_SASA_Lysines_and_PROTAC_Space.png", 3.60)
    html = html.replace(m3, fig3_html + "\n" + m3, 1)

    m4 = "<h3>4.3 "
    assert m4 in html, "Missing Section 4.3 marker for Figure 4 placement"
    fig4_html = make_figure_html("figures/Figure4_EGFR_PROTAC_2D_Structures.png", 6.10)
    html = html.replace(m4, fig4_html + "\n" + m4, 1)
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(API report-level|Three additional contrasts)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h3>Data &amp; Code Availability</h3>\s*)<p>", r'\1<p class="left-block">', html)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html)

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)

    # Prevent mid-CI wrapping inside Table 3
    def fix_tbl3(m):
        block = m.group(0)
        block = re.sub(r"(\d+\.\d+\*?;?\s*\d+\.\d+–\d+\.\d+|\d+\.\d+–\d+\.\d+)", r'<span class="ci-nowrap">\1</span>', block)
        return block
    html = re.sub(r'<table class="tbl tbl-3">.*?</table>', fix_tbl3, html, flags=re.DOTALL)

    # Keep scientific expressions, p-values, sample sizes, BasN, OR, and units non-wrapping
    html = re.sub(r"(\d)\s+(Å²?)", r"\1&nbsp;\2", html)
    html = re.sub(r"(\d)\s+(h\b|d\b|ms\b|mo\b|Da\b)", r"\1&nbsp;\2", html)
    html = re.sub(r"\b([pqrPQ])\s*=\s*(\d+(?:\.\d+)?(?:\s*×\s*10[⁻−\-\d⁰¹²³⁴⁵⁶⁷⁸⁹]+)?)", r'<span class="ci-nowrap">\1&nbsp;=&nbsp;\2</span>', html)
    html = re.sub(r"\b([Nn])\s*=\s*([\d,]+)", r'<span class="ci-nowrap">\1&nbsp;=&nbsp;\2</span>', html)
    html = re.sub(r"\b(BasN\s*=\s*\d+)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"\b(OR\s+\d+(?:\.\d+)?)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"(×\s*10[⁻−\-\d⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r'<span class="ci-nowrap">\1</span>', html)

    # Keep short <code> pills and PMID pills non-wrapping (unless inside Table 1/5 long SMILES)
    def wrap_short_code(m):
        inner = m.group(1)
        if inner.startswith("PMID:") or inner.startswith("PMC") or (len(inner) <= 22 and " " not in inner.replace("\u00a0", "").replace("&nbsp;", "")):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"
    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.52in 0.54in 0.58in 0.54in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.75pt;
  line-height: 1.37;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.6pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 7pt 0;
  padding-bottom: 5.5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.5pt;
  color: #0f172a;
  margin: 9.5pt 0 4.5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.2pt;
  color: #1e3a8a;
  margin: 7pt 0 3pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 5.0pt 0; text-align: justify; hyphens: auto; }
p.meta-block, p.left-block { text-align: left; hyphens: none; line-height: 1.40; }
p.table-title { margin: 7pt 0 3pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 7.05pt; line-height: 1.29; color: #334155; text-align: left; hyphens: none; margin: -4.5pt 0 7.5pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 7pt 0; }
ul, ol { margin: 2.8pt 0 5.4pt 0; padding-left: 15.5pt; }
li { margin-bottom: 2.4pt; text-align: left; hyphens: none; }
ol.refs-list li { margin-bottom: 1.35pt; font-size: 7.95pt; line-height: 1.28; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.05pt;
  background: #f1f5f9;
  padding: 0.3pt 1.6pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 3.5pt 0 8pt 0;
  font-size: 6.7pt;
  line-height: 1.23;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.8pt 3.0pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 2.4pt 2.9pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: 5 columns */
table.tbl-1 { font-size: 6.45pt; line-height: 1.20; }
table.tbl-1 th:nth-child(1) { width: 13.5%; }
table.tbl-1 th:nth-child(2) { width: 17.5%; }
table.tbl-1 th:nth-child(3) { width: 19.5%; }
table.tbl-1 th:nth-child(4) { width: 37.5%; }
table.tbl-1 th:nth-child(5) { width: 12.0%; }
table.tbl-1 td:nth-child(1) code { font-size: 6.0pt; white-space: normal; }
table.tbl-1 td code { white-space: normal; font-size: 6.0pt; }

/* Table 2: 10 columns (Gene + 9 GEO contrasts) */
table.tbl-2 { font-size: 5.85pt; }
table.tbl-2 th, table.tbl-2 td { padding: 1.95pt 1.95pt; }
table.tbl-2 code { font-size: 5.6pt; padding: 0.15pt 0.85pt; }
table.tbl-2 th:nth-child(1) { width: 11.8%; }
table.tbl-2 th:nth-child(n+2) { width: 9.8%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; white-space: nowrap; }

/* Table 3: 7 columns (Drug + 6 AE clusters) */
table.tbl-3 { font-size: 6.0pt; }
table.tbl-3 th:nth-child(1) { width: 16.6%; }
table.tbl-3 th:nth-child(n+2) { width: 13.9%; }

/* Table 4: 12 columns (RDKit validation table) */
table.tbl-4 { font-size: 6.25pt; line-height: 1.21; }
table.tbl-4 th, table.tbl-4 td { padding: 2.2pt 2.0pt; }
table.tbl-4 th:nth-child(1) { width: 14.5%; }
table.tbl-4 th:nth-child(2) { width: 11.5%; }
table.tbl-4 th:nth-child(3) { width: 12.3%; }
table.tbl-4 th:nth-child(4) { width: 5.7%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.7%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 4.9%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(7) { width: 5.5%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(8) { width: 3.6%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(9) { width: 3.6%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(10) { width: 3.6%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(11) { width: 4.5%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(12) { width: 24.6%; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+11) { text-align: right; white-space: nowrap; }

/* Table 5: Appendix Canonical SMILES (3 columns) */
table.tbl-5 { font-size: 6.15pt; }
table.tbl-5 th:nth-child(1) { width: 20.5%; }
table.tbl-5 th:nth-child(2) { width: 8.5%; }
table.tbl-5 th:nth-child(3) { width: 71.0%; }
table.tbl-5 td:nth-child(3) code { font-size: 5.75pt; white-space: normal; overflow-wrap: anywhere; word-break: break-all; }

figure.pub-fig {
  margin: 6pt 0 8pt 0;
  padding: 5pt;
  border: 0.6pt solid #cbd5e1;
  border-radius: 3pt;
  background: #ffffff;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img {
  display: block;
  max-width: 100%;
  width: auto;
  margin: 0 auto 4pt auto;
}
figure.pub-fig figcaption {
  font-size: 6.95pt;
  line-height: 1.28;
  color: #334155;
  text-align: justify;
  hyphens: none;
}
"""


def find_chrome() -> str:
    for cand in CHROME_CANDIDATES:
        if cand and Path(cand).exists():
            return str(cand)
    raise RuntimeError("No Chrome/Chromium binary found for PDF compilation.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body_html = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body_html = inject_figures(body_html)
    body_html = postprocess_html(body_html)

    full_html = (
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\" />\n"
        f"<style>{CSS}</style>\n</head>\n<body>\n{body_html}\n</body>\n</html>\n"
    )
    TMP_HTML.write_text(full_html, encoding="utf-8")

    chrome = find_chrome()
    cmd = [
        chrome,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stderr, file=sys.stderr)
        raise RuntimeError(f"Chrome headless PDF build failed (rc={res.returncode})")
    print(f"Compiled {PDF_PATH} ({PDF_PATH.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()

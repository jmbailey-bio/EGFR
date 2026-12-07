"""Compile EGFR_Verified_AI_Target_Triage_Preprint.md into a publication-typeset 300-DPI preprint PDF via Headless Chrome."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "EGFR_Verified_AI_Target_Triage_Preprint.md"
PDF_PATH = BASE_DIR / "EGFR_Verified_AI_Target_Triage_Preprint.pdf"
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
        "Figure 1. Histology-Curated Broad DepMap EGFR Co-Dependencies and Six-Cohort Human Bulk RNA-Seq Audit of CellGemma. "
        "(A) Broad DepMap 24Q4 CRISPR Chronos essentiality rates (geneEffect < −0.5; N = 1,193 clean non-engineered lines after removing "
        "15 engineered derivatives) contrasting somatic EGFR-mutant NSCLC (n = 5), pure squamous HNSCC (n = 72), and non-sarcomatous "
        "CNS Diffuse Glioma (n = 70) against pan-cancer background controls (diamonds), highlighting selective proximal SHC1 (80.0% "
        "EGFR-mut NSCLC vs. 10.3% pan-cancer, NSCLC r = +0.42) and GAB1 enrichment versus pan-essential MYC/BCL2L1 and 0.0% baseline MET/AXL. "
        "(B) Empirical log₂ fold-change heatmap across N = 76 human bulk RNA-seq profiles (6 cohorts, 532 total tests; * local BH-FDR q < 0.05, "
        "** global 532-test BH-FDR q < 0.05) inverting CellGemma's EGFR CRISPR KO G2/M mitotic surge, osimertinib MAPK omission, afatinib/KO "
        "mtDNA collapse (flat in EORTC-90111 paired human HNSCC clinical biopsies GSE235910; elevated in H1975 persisters), and PROTAC "
        "metallothionein storm while confirming FASN/SCD/SLC2A1 shutdown, acute ERBB2/ERBB3 rebound, and DTP/resistant VIM EMT drift."
    ),
    "figures/Figure2_EGFR_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. Strict NSCLC_Only OpenFDA FAERS Active Comparators, Order-Invariant Union-Find Disjoint DDIs, and Per-Course IO Timing. "
        "(A) Strict NSCLC_Only OpenFDA API report-level RORs (95% CI, log scale; N = 128,995; zero SCLC leakage) contrasting osimertinib's "
        "cardio-oncology/QTc enrichment (Cardiomyopathy ROR 2.32, QTc/TdP ROR 5.39) against amivantamab/lazertinib VTE (ROR 2.69/3.47), "
        "infusion/admin reactions (ROR 11.38/4.61), and dermatologic/paronychia (ROR 3.36/4.87; afatinib ROR 4.77). "
        "(B) Strictly order-invariant pairwise Union-Find patient-deduplicated (18,118 raw reports collapsed to 15,591 unique patients; "
        "1,185 cross-manufacturer duplicates removed), entry-suspect, disjoint Fisher exact DDIs confirming osimertinib cardiomyopathy "
        "(OR 17.68 vs. amivantamab, p = 2.7e−17), QTc/TdP (OR 26.37; +QTc co-drugs OR 6.40, attenuated from raw OR 8.68), osimertinib + "
        "anti-PD-(L)1 ILD (OR 3.50, p = 1.0e−11; 56.8% in dated prior IO ≤90 d via per-course interval timing) and hepatotoxicity (OR 3.24), "
        "versus orthogonal MARIPOSA amivantamab + lazertinib VTE (OR 2.70), IRR (OR 46.81), and dermatologic/paronychia (OR 6.38)."
    ),
    "figures/Figure3_EGFR_3D_SASA_Lysines_and_PROTAC_Space.png": (
        "Figure 3. Experimental 1.11–2.84 Å EGFR Surface Lysine Accessibility Map and Standalone RDKit PROTAC Physicochemical Space. "
        "(A) 160-point Fibonacci Shrake–Rupley lysine side-chain SASA vs. exit-atom to NZ distance (≤ 30 Å cutoff; loaded strictly from "
        "tracked egfr_pdb_lysines.csv) mapping two orthogonal ubiquitin-acceptor faces: ATP solvent-front exits (9XU9 A1E1C C01 92.1% SASA, "
        "8D76 BLU-945 C11 62.2%, 6JX0 osimertinib C12 82.9%) facing N-lobe/hinge K716 (5.8–6.0 Å) and K913 (11.6 Å) versus αC-helix-out "
        "allosteric exits completely spared from C797S (9.8–10.4 Å) and G796X (10.4–10.6 Å) mutations (6DUK JBJ-04-125-02 N22 facing C-lobe "
        "K875 at 6.0 Å; 1.11 Å 8A2D KXY O49 100.0% free facing K754 at 11.4 Å). (B) In-silico RDKit TPSA vs. Crippen cLogP colored by "
        "aliphatic basic-amine count (BasN), highlighting BasN = 0 triple-mutant blueprints EGFR-PROTAC-4 (AUR3418–CRBN; 768 Da, cLogP 2.67) "
        "and EGFR-PROTAC-3 (AUR3418–VHL; 884 Da) alongside allosteric EGFR-PROTAC-1/2 versus BasN = 1 osimertinib controls (PROTAC-5/6)."
    ),
    "figures/Figure4_EGFR_PROTAC_2D_Structures.png": (
        "Figure 4. Standalone Offline RDKit-Validated 2D Chemical Structures of Verified EGFR Warheads and Six CCD-Anchored PROTAC Blueprints. "
        "(A) Top row shows clinical, allosteric, and fourth-generation reversible reference warheads verified directly against RCSB CCD graphs: "
        "osimertinib (6JX0 YY3), JBJ-04-125-02 (6DUK JBJ), BLU-945 (8D76 QFO), and 2025 triple-mutant AUR-3418 (9D3V A1A5V). "
        "(B) Bottom three rows depict Series 1 allosteric C797S+G796X-spared N-acylated BasN = 0 blueprints at 6DUK N22 (EGFR-PROTAC-1/2), "
        "Series 2 compact reversible triple-mutant BasN = 0 blueprints at 9D3V C1 (EGFR-PROTAC-3/4), and Series 3 covalent/reversible "
        "osimertinib BasN = 1 controls at C12 (EGFR-PROTAC-5/6), all passing strict (S,R,S) VHL CIP and zero-hemiaminal assertions."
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
            make_figure_html("figures/Figure1_EGFR_DepMap_and_GEO_Audit.png", 3.85),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_EGFR_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_EGFR_Stratified_FAERS_Forest_Plot.png", 3.75),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_EGFR_3D_SASA_Lysines_and_PROTAC_Space\.png</a>, and <strong>Figure 4</strong>, <a[^>]*>Figure4_EGFR_PROTAC_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_EGFR_3D_SASA_Lysines_and_PROTAC_Space.png", 3.65),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    marker = "<h2>4. Discussion</h2>"
    assert marker in html, "Missing Section 4 marker for Figure 4 placement"
    fig4_html = make_figure_html("figures/Figure4_EGFR_PROTAC_2D_Structures.png", 5.20)
    html = html.replace(marker, fig4_html + "\n" + marker, 1)
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(API report-level)", r'<p class="table-footnote"><em>\1', html)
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
        block = re.sub(r"(\d+\.\d+–\d+\.\d+)", r'<span class="ci-nowrap">\1</span>', block)
        return block
    html = re.sub(r'<table class="tbl tbl-3">.*?</table>', fix_tbl3, html, flags=re.DOTALL)

    # Keep scientific exponents and Angstrom/hour units non-wrapping
    html = re.sub(r"(\d)\s+(Å²?)", r"\1&nbsp;\2", html)
    html = re.sub(r"(\d)\s+(h\b|d\b|ms\b)", r"\1&nbsp;\2", html)
    html = re.sub(r"(×\s*10[⁻−\-\d⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r'<span class="ci-nowrap">\1</span>', html)

    # Keep short <code> pills and PMID pills non-wrapping
    def wrap_short_code(m):
        inner = m.group(1)
        if inner.startswith("PMID:") or (len(inner) <= 18 and " " not in inner.replace("\u00a0", "").replace("&nbsp;", "")):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"
    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.54in 0.54in 0.60in 0.54in;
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
  font-size: 8.85pt;
  line-height: 1.39;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.8pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8pt 0;
  padding-bottom: 6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.6pt;
  color: #0f172a;
  margin: 10pt 0 5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.3pt;
  color: #1e3a8a;
  margin: 7.5pt 0 3.5pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 5.4pt 0; text-align: justify; hyphens: auto; }
p.meta-block, p.left-block { text-align: left; hyphens: none; line-height: 1.42; }
p.table-title { margin: 7.5pt 0 3pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 7.2pt; line-height: 1.31; color: #334155; text-align: left; hyphens: none; margin: -5pt 0 8pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 7.5pt 0; }
ul, ol { margin: 3pt 0 5.8pt 0; padding-left: 15.5pt; }
li { margin-bottom: 2.6pt; text-align: left; hyphens: none; }
ol.refs-list li { margin-bottom: 1.45pt; font-size: 8.05pt; line-height: 1.30; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.15pt;
  background: #f1f5f9;
  padding: 0.35pt 1.7pt;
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
  margin: 4pt 0 8.5pt 0;
  font-size: 6.8pt;
  line-height: 1.24;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3pt 3.2pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 2.6pt 3.1pt;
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
table.tbl-1 th:nth-child(1) { width: 15.0%; }
table.tbl-1 th:nth-child(2) { width: 18.0%; }
table.tbl-1 th:nth-child(3) { width: 20.0%; }
table.tbl-1 th:nth-child(4) { width: 34.0%; }
table.tbl-1 th:nth-child(5) { width: 13.0%; }
table.tbl-1 td:nth-child(1) code { font-size: 6.2pt; white-space: normal; }

/* Table 2: 10 columns (Gene + 9 GEO contrasts) */
table.tbl-2 { font-size: 5.9pt; }
table.tbl-2 th, table.tbl-2 td { padding: 2.1pt 2.0pt; }
table.tbl-2 code { font-size: 5.65pt; padding: 0.2pt 0.9pt; }
table.tbl-2 th:nth-child(1) { width: 11.8%; }
table.tbl-2 th:nth-child(n+2) { width: 9.8%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; white-space: nowrap; }

/* Table 3: 7 columns (Drug + 6 AE clusters) */
table.tbl-3 { font-size: 6.05pt; }
table.tbl-3 th:nth-child(1) { width: 16.0%; }
table.tbl-3 th:nth-child(n+2) { width: 14.0%; }

/* Table 4: 12 columns (RDKit validation table) */
table.tbl-4 { font-size: 6.35pt; line-height: 1.22; }
table.tbl-4 th, table.tbl-4 td { padding: 2.3pt 2.1pt; }
table.tbl-4 th:nth-child(1) { width: 14.0%; }
table.tbl-4 th:nth-child(2) { width: 11.2%; }
table.tbl-4 th:nth-child(3) { width: 12.0%; }
table.tbl-4 th:nth-child(4) { width: 5.9%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.9%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 5.1%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(7) { width: 5.6%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(8) { width: 3.8%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(9) { width: 3.8%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(10) { width: 3.7%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(11) { width: 4.6%; text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(12) { width: 24.4%; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+11) { text-align: right; white-space: nowrap; }

/* Table 5: Appendix Canonical SMILES (3 columns) */
table.tbl-5 { font-size: 6.2pt; }
table.tbl-5 th:nth-child(1) { width: 20.0%; }
table.tbl-5 th:nth-child(2) { width: 8.5%; }
table.tbl-5 th:nth-child(3) { width: 71.5%; }
table.tbl-5 td:nth-child(3) code { font-size: 5.8pt; white-space: normal; overflow-wrap: anywhere; word-break: break-all; }

figure.pub-fig {
  margin: 7pt 0 9pt 0;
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
  font-size: 7.25pt;
  line-height: 1.32;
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

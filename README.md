# EGFR Verified AI Target-Triage (`ENSG00000146648`, UniProt `P00533`)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Multi-Modal Verified AI Target-Triage of Oncogenic `EGFR` Across NSCLC, HNSCC, and Glioma: Refuting Perturbation-Model Mitotic and Mitochondrial Hallucinations, Orthogonal MARIPOSA vs. Osimertinib FAERS Forensics, and 1.11–2.84 Å Structure-Guided C797S-Overcoming PROTAC Blueprints**

**Author:** Jacob M. Bailey (`Independent Researcher`) — [ORCID 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Preprint PDF:** [EGFR_Verified_AI_Target_Triage_Preprint.pdf](EGFR_Verified_AI_Target_Triage_Preprint.pdf)  
**Preprint Markdown:** [EGFR_Verified_AI_Target_Triage_Preprint.md](EGFR_Verified_AI_Target_Triage_Preprint.md)

---

## Executive Summary

1. **Histology-Curated Broad DepMap 24Q4 CRISPR Audit (`N = 1,193` clean non-engineered lines):** Excludes all `15` DepMap `EngineeredModel` derivatives (including Lung `HCC-827-GR5` and `A549_CRAF_KD`) and explicitly audits `OncotreePrimaryDisease`/`OncotreeSubtype` across pure epithelial NSCLC (`n = 91`), pure squamous HNSCC (`n = 72`, `66.7%` `EGFR`-dependent), and non-sarcomatous Diffuse Glioma (`n = 70`, `2.9%` `EGFR`-dependent). Identifies **`SHC1`** (`80.0%` `EGFR`-mutant NSCLC vs. `10.3%` pan-cancer background, NSCLC `r = +0.424`) and **`GAB1`** (`28.6%` `EGFR`-dep NSCLC, `31.2%` `EGFR`-dep HNSCC vs. `7.5%` pan-cancer) as the cleanest selective proximal co-dependencies, while distinguishing pan-essential `MYC`/`BCL2L1` (`95.1%`/`86.6%`) and confirming `0.0%` baseline `MET`/`AXL` essentiality.
2. **Six-Cohort Human Bulk RNA-Seq Audit of `CellGemma` (`N = 76` profiles, `532` gene-contrast tests; local & global BH-FDR):** Directly audits five sequential `CellGemma` runs (`osimertinib`, `afatinib`, `amivantamab`, `EGFR CRISPR KO`, `EGFR PROTAC degrader`) across `GSE323366`, `GSE303413`, `GSE341996`, paired human clinical HNSCC `afatinib` biopsies (`GSE235910`, EORTC-90111, `n = 13` pairs), `GSE278222`, and `GSE324492`. Empirically refutes `CellGemma`'s `EGFR CRISPR KO` G2/M mitotic surge (`−0.73**` to `−3.42**`), `osimertinib` MAPK omission (`DUSP6 −2.00**` to `−4.95**`, `ETV5 −1.49**` to `−5.46**`), sweeping mtDNA collapse (flat in human clinical `afatinib` biopsies; elevated `+1.31**` to `+1.94**` in `NCI-H1975` persisters), and `PROTAC` metallothionein storm (`MT2A −1.05**` to `−2.65`), while confirming `FASN`/`SCD`/`SLC2A1` suppression, acute `ERBB2`/`ERBB3` rebound, and chronic `VIM` EMT drift.
3. **Strict `NSCLC_Only` OpenFDA FAERS Forensics & 2025–2026 Labels (`N = 128,995` strict NSCLC; `15,591` unique patients):** Order-invariant pairwise Union-Find deduplication (unit-tested forward vs. reversed; collapsing `1,185` cross-manufacturer duplicates) and per-course `(start, end)` interval timing dissect an orthogonal toxicity axis: MARIPOSA `amivantamab + lazertinib` drives VTE (`7.73%` vs. `3.01%` `osimertinib`, OR `2.70`, `p = 1.02e−3`), IRR (`13.92%` vs. `0.34%`, OR `46.81`), and dermatologic/paronychia (`30.93%` vs. `6.56%`, OR `6.38`), whereas `osimertinib` drives cardiomyopathy/HF (`3.54%` vs. `0.21%` `amivantamab` mono, OR `17.68`, `p = 2.68e−17`, `22.2%` fatal) and QTc/TdP (`1.79%`, OR `26.37`; `+QTc` co-drugs `9.57%`, OR `6.40`, attenuated from raw OR `8.68` after deduplication), plus `osimertinib + anti-PD-(L)1` ILD (`19.22%` vs. `6.36%`, OR `3.50`, `p = 1.02e−11`; `56.8%` [`25/44`] in dated prior IO `≤ 90 d`, median washout `29 d`).
4. **1.11–2.84 Å 3D `EGFR` Crystal SASA, Lysine Map & Offline RDKit PROTAC Blueprints:** Direct 160-point Fibonacci Shrake–Rupley SASA across `11` human `EGFR` X-ray structures (`4ZAU`, `6JX0`, `6LUD`, `7UKW`, `5D41`, `6DUK`, `8A2D`, `8D76`, `9D3V`, `9XU9`, `9GL8`) maps orthogonal ubiquitination faces (`K716`/`K913` ATP solvent-front vs. `K875`/`K754` αC-helix-out allosteric C-lobe, `9.78–10.40 Å` clear of `Cys797`). Offline RDKit validation (passing `(S,R,S)` VHL CIP, exit-atom, bond-order, and zero-hemiaminal negative-control unit tests) nominates `BasN = 0` blueprints **`EGFR-PROTAC-4 (AUR3418–CRBN, 767.89 Da)`**, **`EGFR-PROTAC-3 (AUR3418–VHL, 884.12 Da)`**, and allosteric `C797S+G796X`-spared **`EGFR-PROTAC-1/2 (JBJ–VHL/CRBN)`**.

---

## Repository Contents

| File | Description |
|---|---|
| `EGFR_Verified_AI_Target_Triage_Preprint.md` / `.pdf` | Full 16-page publication-typeset preprint and Markdown source |
| `depmap_egfr_analysis.py` → `depmap_egfr_codependencies.csv` | Broad DepMap 24Q4 histology-audited CRISPR co-dependency pipeline |
| `geo_egfr_audit.py` → `geo_egfr_audit_results.csv` | Six-cohort human bulk RNA-seq audit with local & global BH-FDR |
| `faers_egfr_analysis.py` → `faers_egfr_results.csv` | Strict `NSCLC_Only` OpenFDA FAERS, order-invariant Union-Find, per-course IO timing & disjoint Fisher DDIs |
| `pdb_egfr_structure_sasa.py` → `egfr_pdb_sasa_summary.csv`, `egfr_pdb_lysines.csv` | 11-crystal 160-pt Fibonacci Shrake–Rupley SASA, steric clearance, dimer ablation & lysine map |
| `validate_egfr_protacs_rdkit.py` → `egfr_protac_candidates.csv` | Standalone offline RDKit stereochemical & exit-atom PROTAC validator + Figure 4 renderer |
| `make_egfr_figures.py` → `figures/Figure1–3_*.png` | 300-DPI figure generation strictly from tracked CSV files |
| `build_pdf.py` | Headless Chrome HTML/CSS-to-PDF manuscript compiler |

---

## Reproducibility

```bash
python3 depmap_egfr_analysis.py
python3 geo_egfr_audit.py
python3 faers_egfr_analysis.py
python3 pdb_egfr_structure_sasa.py
python3 validate_egfr_protacs_rdkit.py
python3 make_egfr_figures.py
python3 build_pdf.py
```

All scripts are 100% portable (`Path(__file__).resolve().parent`) with zero hardcoded local paths.

# EGFR Translational Pharmacology (`ENSG00000146648`, UniProt `P00533`)

Not yet passed internal AI review.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Oncogenic `EGFR` Across NSCLC, HNSCC, and Glioma: Multi-Cohort Transcriptomic Benchmarking, Orthogonal MARIPOSA vs. Osimertinib FAERS Pharmacovigilance, and 1.11–2.84 Å Structure-Guided C797S-Overcoming PROTAC Blueprints**

**Author:** Jacob M. Bailey (`Independent Researcher`) — [ORCID 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Preprint DOI:** [10.5281/zenodo.24917403](https://doi.org/10.5281/zenodo.24917403)  
**Preprint PDF:** [EGFR_Translational_Pharmacology_Preprint.pdf](EGFR_Translational_Pharmacology_Preprint.pdf)  
**Preprint Markdown:** [EGFR_Translational_Pharmacology_Preprint.md](EGFR_Translational_Pharmacology_Preprint.md)

---

## Executive Summary

1. **Cellosaurus-Curated DepMap CRISPR Audit (`N = 1,193` EngineeredModel-flag-filtered DepMap panel):** Joins Open Targets Platform `26.09` Chronos scores (ingesting DepMap `2026Q1`; `1,208` raw → `1,193` after excluding `15` `EngineeredModel` entries; `16` IDs lacking `24Q4` metadata and `9` carrying `Non-Cancerous` designations) to Broad DepMap `24Q4` metadata/mutations. Excludes Cellosaurus misclassified/engineered lines (`EPLC-272H`, `SW579`, `T3M-5`, `LN-464`, `LNZTA3WT4`) to define pure epithelial NSCLC (`n = 90`), pure squamous HNSCC (`n = 70`, `68.6%` `EGFR`-dependent), and non-sarcomatous Diffuse Glioma (`n = 68`, `2.9%` `EGFR`-dependent, median `+0.0073`; GBM `n = 50`, `4.0%`, median `+0.0168`). Identifies **`SHC1`** (`80.0%` `EGFR`-mutant NSCLC vs. `10.3%` pan-panel, two-sided Mann–Whitney U `p = 1.26 × 10⁻³`, NSCLC `r = +0.427`) and **`GAB1`** (`28.6%` `EGFR`-dep NSCLC, `31.2%` `EGFR`-dep HNSCC vs. `7.5%` pan-panel) as the cleanest selective proximal co-dependencies, while distinguishing pan-essential `MYC`/`BCL2L1` (`95.1%`/`86.6%`) and confirming `0.0%` baseline `MET`/`AXL` essentiality strictly within `EGFR`-mutant NSCLC.
2. **Six-Cohort Human Bulk RNA-Seq & Tracked `CellGemma` Audit (`N = 76` profiles, `532` gene-contrast tests; local & global BH-FDR):** Programmatically audits the five tracked `CellGemma` runs (`cellgemma_egfr_predictions.json`) across `GSE323366`, `GSE303413`, `GSE341996`, paired human clinical HNSCC `afatinib` biopsies (`GSE235910`, EORTC-90111, `n = 13` pairs), `GSE278222`, and `GSE324492`. Empirically inverts `CellGemma`'s `EGFR CRISPR KO` G2/M mitotic surge (`34/56` global-FDR hits inverted; `6/7` to `7/7` G2/M genes collapse `−0.25**` to `−3.42**`, except `HCC4006 14 d CCNB1 +0.08` NS and `0/7` clinical HNSCC mitotic genes reaching global FDR), `osimertinib` MAPK omission (`DUSP6 −2.00**` to `−4.95**`, `ETV5 −1.49**` to `−5.46**`), and `PROTAC` metallothionein storm (`6/7` paralogs assayed), documents heterogeneous mtDNA trajectories (`HCC4006` down, clinical HNSCC flat, `H1975` up `+1.07**` to `+1.94**`), and confirms `FASN`/`SCD`/`SLC2A1` suppression, acute `ERBB2`/`ERBB3` rebound, and chronic/clinical `VIM` EMT drift.
3. **OpenFDA FAERS Forensics, Offline Sensitivities & 2025–2026 Labels (`N = 128,995` `NSCLC_Only`; `15,591` unique clusters):** Order-invariant pairwise Union-Find with deterministic tied-version merging (collapsing `899` explicit duplicate IDs + `286` heuristic fingerprints; unit-tested across forward/reversed top-level, reversed inner `patient.drug[]`, and discordant tied versions), BH-FDR across `55` disjoint Fisher tests, chemo-excluded `Amivantamab (no Laz, no Plat/Pem)`, Class III antiarrhythmic–excluded `Osi + Non-Class-III QTc` (`OR 3.15`, `p = 3.66 × 10⁻³`), and MARIPOSA anticoagulant indication forensics (`2/23` prophylaxis, `1/23` recorded thrombosis indication (sequence undated), `2/23` unknown; `p = 0.401`) separate MARIPOSA VTE (`NSCLC_Entry 7.73%`, OR `2.70`; `All_Suspect 3.70%`, `p = 0.335`), IRR (`13.92%`, OR `46.81`), and dermatologic/paronychia (`30.93%`, OR `6.38`) from `osimertinib` cardiomyopathy (`3.54%` vs. `0.21%` `Ami no-Laz`, OR `17.68`; vs. `0.31%` `Ami Strict Mono`, OR `11.88`), QTc/TdP (`1.79%`, OR `26.37`; `+QTc` OR `6.40` → Non-Class-III OR `3.15`), and `osimertinib + anti-PD-(L)1` ILD (`19.22%`, OR `3.50`; `22/41 = 53.7%` pure `prior_IO_le90d`, median `28.5 d`, `80.6%` undated, `82.9%` Japanese PMDA, `p = 0.499` vs. `> 90 d`).
4. **1.11–2.84 Å 3D `EGFR` Crystal SASA, Proximal Interface Lysines & 100% Standalone RDKit PROTACs:** Direct 160-point Fibonacci Shrake–Rupley SASA across `11` human `EGFR` X-ray crystals (`4ZAU`, `6JX0`, `6LUD`, `7UKW` `A+C` dimer, `5D41` `EAI001`, `6DUK` `JBJ-04-125-02`, `8A2D` `KXY`, `8D76` `BLU-945` series compound 24 monomeric Assembly 1, `9D3V` `AUR-3418`, `9XU9` `A1E1C`, `9GL8` `STX-721`) maps orthogonal proximal POI–E3 interface landmarks (`K716`/`K913` vs. `K875`/`K754`). Standalone offline RDKit validation (zero sibling imports; passing `8/8` mandatory negative-control counterexamples including `SINGLE` exit bond, reference bond-order, VHL `(S,R,S)` CIP, and CRBN recruiter checks) nominates four *in silico* basic-amine-free (`BasN = 0`, pending patch-clamp hERG `IC₅₀`) blueprints: compact `ex19del+L858R` `C797S`-active **`EGFR-PROTAC-4 (AUR3418–CRBN, 767.89 Da)`** and **`EGFR-PROTAC-3 (AUR3418–VHL, 884.12 Da)`**, plus strictly `L858R`-selective `C797S+G796X+L718Q`-spared **`EGFR-PROTAC-1/2 (JBJ–VHL/CRBN)`**, alongside two `BasN = 1` osimertinib controls (`EGFR-PROTAC-5/6`, `6JX0 C12` / `9BY4 Q6K C26/C27`).

---

## Repository Contents

| File | Description |
|---|---|
| `EGFR_Translational_Pharmacology_Preprint.md` / `.pdf` | Publication-typeset preprint and Markdown source |
| `cellgemma_egfr_predictions.json` | Tracked Phase 1 `CellGemma` perturbation outputs & Open Targets `26.09` metadata |
| `depmap_egfr_analysis.py` → `depmap_egfr_codependencies.csv` | Open Targets `26.09` / DepMap `24Q4` Cellosaurus-curated CRISPR co-dependency & Mann–Whitney U pipeline |
| `geo_egfr_audit.py` → `geo_egfr_audit_results.csv` | Six-cohort human bulk RNA-seq & programmatic `CellGemma` concordance pipeline |
| `faers_egfr_analysis.py` → `faers_egfr_results.csv` | OpenFDA FAERS, order-invariant Union-Find, deterministic tied-version merge, per-course IO timing & 3 sensitivity analyses |
| `pdb_egfr_structure_sasa.py` → `egfr_pdb_sasa_summary.csv`, `egfr_pdb_lysines.csv` | 11-crystal 160-pt Fibonacci Shrake–Rupley SASA, biological assemblies, steric clearance & lysine map |
| `validate_egfr_protacs_rdkit.py` → `egfr_protac_candidates.csv` | 100% standalone offline RDKit validator (`8/8` negative controls) + Figure 4 renderer |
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

"""100% Standalone offline RDKit physicochemical validation, embedded RCSB CCD exit-atom, bond-order,
E3-recruiter & CIP stereochemical verification (with 8 mandatory negative-control counterexample tests
and zero sibling-module imports), and crisp 2-panel 300-DPI 2D structure rendering for EGFR references
and 6 anchored EGFR PROTAC blueprints.
"""

import csv
import math
import shlex
from io import BytesIO
from pathlib import Path

from PIL import Image, ImageChops, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, inchi, rdCoordGen, rdDepictor, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact clinical & crystal reference SMILES verified against RCSB CCD graphs:
#  - 6JX0/6LUD (YY3): Osimertinib (intact clinical acrylamide)
#  - 9BY4 (Q6K): Non-covalent reversible propionamide osimertinib (exit C26/C27 on N25)
#  - 7UKW (ZRT): Lazertinib (intact clinical acrylamide; CCD ZRT is covalent adduct)
#  - 6DUK (JBJ): JBJ-04-125-02 (2R allosteric L858R-selective, C797S+G796X-spared inhibitor)
#  - 8D76 (QFO): BLU-945 series compound 24 (3S,4R 4th-gen reversible C797S-active crystal ligand; PMC9340769)
#  - 9D3V (A1A5V): AUR-3418 (2025-released 4th-gen reversible L858R/T790M/C797S triple-mutant crystal; PMID:39666597)
OSIMERTINIB_SMI     = "Cn1cc(c2c1cccc2)c3ccnc(n3)Nc4cc(c(cc4OC)N(C)CCN(C)C)NC(=O)C=C"
OSIMERTINIB_REV_SMI = "Cn1cc(c2c1cccc2)c3ccnc(n3)Nc4cc(c(cc4OC)N(C)CCN(C)C)NC(=O)CC"
LAZERTINIB_SMI      = "C=CC(=O)Nc1cc(c(cc1N2CCOCC2)OC)Nc3nccc(n3)n4cc(c(n4)c5ccccc5)CN(C)C"
JBJ0412502_SMI      = "c1cc(ccc1c2ccc3c(c2)C(=O)N(C3)[C@H](c4cc(ccc4O)F)C(=O)Nc5nccs5)N6CCNCC6"
BLU945_CPD24_SMI    = "CC(C)c1cnc(c2c1cc(nc2)Nc3ccnc(n3)N4CC[C@H]([C@@](C4)(C)F)O)N5CC(C5)CS(=O)(=O)C"
AUR3418_SMI         = "Cc1cn2c(n1C(C)C)cc(n2)Nc3ccnc(n3)N4CCC(CC4)OC"

# Standard E3 ligase recruiter building blocks (ring closures %11-%13 prevent collisions):
#  - Exact (2S,4R)-hydroxyproline / (S)-tert-leucine VHL VH032 amide ((S,R,S) active stereoisomer!)
#  - Lenalidomide C5-piperazine CRBN recruiter (racemic glutarimide reflecting rapid in vivo epimerization)
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N%11C[C@H](O)C[C@H]%11C(=O)NCc%11ccc(-c%12scnc%12C)cc%11"
CRBN_PIP  = "N%11CCN(c%12ccc%13c(c%12)CN(C%12CCC(=O)NC%12=O)C%13=O)CC%11"

# Strict chiral/bond-order reference molecules for E3 ligase recruiters
VHL_SRS_REF = Chem.MolFromSmiles(f"C{VHL_AMIDE}")
CRBN_PIP_REF = Chem.MolFromSmiles(f"CC(=O){CRBN_PIP}")
assert VHL_SRS_REF is not None and CRBN_PIP_REF is not None


def assert_exact_substruct_bond_orders(mol: Chem.Mol, ref: Chem.Mol, label: str, use_chirality: bool = True) -> None:
    """Assert exact atom, chirality, bond-order, and aromaticity preservation of a reference substructure."""
    matches = mol.GetSubstructMatches(ref, useChirality=use_chirality)
    assert matches, f"{label} substructure NOT matched!"
    for match in matches:
        ok = True
        for rb in ref.GetBonds():
            u, v = rb.GetBeginAtomIdx(), rb.GetEndAtomIdx()
            pb = mol.GetBondBetweenAtoms(match[u], match[v])
            if pb is None or pb.GetBondType() != rb.GetBondType() or pb.GetIsAromatic() != rb.GetIsAromatic():
                ok = False
                break
        if ok:
            return
    raise AssertionError(f"{label} exact bond-order/aromaticity check FAILED!")


def assert_crbn_recruiter(mol: Chem.Mol) -> None:
    """Assert intact C5-piperazine lenalidomide CRBN recruiter (isoindolinone + glutarimide + piperazine)."""
    assert_exact_substruct_bond_orders(mol, CRBN_PIP_REF, "CRBN C5-piperazine lenalidomide recruiter", use_chirality=False)


def verify_reference_warhead(mol: Chem.Mol, name: str, expected_smi: str, expected_inchikey: str | None = None) -> None:
    """Verify exact atom count, bond-order, aromaticity, chirality, InChIKey, and zero-hemiaminal integrity of a reference warhead."""
    assert not mol.GetSubstructMatches(LABILE_HEMIAMINAL_ACETAL_SMARTS), f"Labile group in ref {name}"
    ref_mol = Chem.MolFromSmiles(expected_smi)
    assert ref_mol is not None, f"Failed to parse expected reference SMILES for {name}"
    assert mol.GetNumAtoms() == ref_mol.GetNumAtoms() and mol.GetNumBonds() == ref_mol.GetNumBonds(), (
        f"Reference warhead atom/bond count mismatch for {name}: got ({mol.GetNumAtoms()}, {mol.GetNumBonds()}), expected ({ref_mol.GetNumAtoms()}, {ref_mol.GetNumBonds()})"
    )
    assert_exact_substruct_bond_orders(mol, ref_mol, f"Reference warhead {name}", use_chirality=True)
    can_got = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    can_exp = Chem.MolToSmiles(ref_mol, isomericSmiles=True, canonical=True)
    assert can_got == can_exp, f"Reference canonical isomeric SMILES mismatch for {name}: {can_got} != {can_exp}"
    if expected_inchikey is not None:
        ik_got = inchi.MolToInchiKey(mol)
        assert ik_got == expected_inchikey, f"Reference InChIKey mismatch for {name}: {ik_got} != {expected_inchikey}"

# Independent canonical reference SMILES & InChIKeys (decoupled from CANDIDATES so accidental edits cannot self-validate)
EXPECTED_REFERENCE_SPECS = {
    "Osimertinib (Ref, 6JX0)":    ("C=CC(=O)Nc1cc(Nc2nccc(-c3cn(C)c4ccccc34)n2)c(OC)cc1N(C)CCN(C)C", "DUYJMQONPNNFPI-UHFFFAOYSA-N"),
    "Lazertinib (Ref, 7UKW)":     ("C=CC(=O)Nc1cc(Nc2nccc(-n3cc(CN(C)C)c(-c4ccccc4)n3)n2)c(OC)cc1N1CCOCC1", "RRMJMHOQSALEJJ-UHFFFAOYSA-N"),
    "JBJ-04-125-02 (Ref, 6DUK)":  ("O=C(Nc1nccs1)[C@@H](c1cc(F)ccc1O)N1Cc2ccc(-c3ccc(N4CCNCC4)cc3)cc2C1=O", "VHQVOTINPRYDAO-AREMUKBSSA-N"),
    "BLU-945 Cpd 24 (Ref, 8D76)": ("CC(C)c1cnc(N2CC(CS(C)(=O)=O)C2)c2cnc(Nc3ccnc(N4CC[C@@H](O)[C@@](C)(F)C4)n3)cc12", "KBRHRZPPQDIMOA-RLWLMLJZSA-N"),
    "AUR-3418 (Ref, 9D3V)":       ("COC1CCN(c2nccc(Nc3cc4n(C(C)C)c(C)cn4n3)n2)CC1", "ZZKCZHHGEXPUGC-UHFFFAOYSA-N"),
}
def assert_vhl_srs_cip(mol: Chem.Mol) -> None:
    """Assert exact (S,R,S) CIP configuration on the VHL VH032 recruiter (t-Leu S, Hyp-C4 R, Hyp-C2 S)."""
    matches = mol.GetSubstructMatches(VHL_SRS_REF, useChirality=True)
    assert matches, "VHL (S,R,S) VH032 chiral substructure NOT matched (inverted stereocenter detected!)"
    Chem.AssignStereochemistry(mol, force=True, cleanIt=True)
    chiral_centers = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    m_set = set(matches[0])
    vhl_cips = []
    for idx in sorted(m_set):
        if idx in chiral_centers:
            a = mol.GetAtomWithIdx(idx)
            # Identify t-Leu alpha-C (bonded to C(C)(C)C), Hyp C4-OH (bonded to O), Hyp C2 (ring CH bonded to C=O)
            nbs = a.GetNeighbors()
            if any(nb.GetAtomicNum() == 8 for nb in nbs):
                role = "Hyp_C4_OH"
                assert chiral_centers[idx] == "R", f"VHL Hyp_C4_OH must be R, got {chiral_centers[idx]}"
            elif a.IsInRing():
                role = "Hyp_C2"
                assert chiral_centers[idx] == "S", f"VHL Hyp_C2 must be S, got {chiral_centers[idx]}"
            else:
                role = "tLeu_Ca"
                assert chiral_centers[idx] == "S", f"VHL tLeu_Ca must be S, got {chiral_centers[idx]}"
            vhl_cips.append((role, chiral_centers[idx]))
    assert len(vhl_cips) == 3, f"Expected 3 VHL CIP stereocenters, found {vhl_cips}"

# Verify no labile hemiaminal / aminal / acetal / peroxide / anhydride linkages exist
# Matches sp3 CH/CH2 bonded to >=2 saturated heteroatoms (O or aliphatic N, excluding carbonyl/amide/aromatic/sulfonyl)
LABILE_HEMIAMINAL_ACETAL_SMARTS = Chem.MolFromSmarts(
    "[CX4;H2,H1]([OX2;!$(OC=O);!$(O[a]),NX3;!$(NC=O);!$(N[a]);!$(NS=O)])([OX2;!$(OC=O);!$(O[a]),NX3;!$(NC=O);!$(N[a]);!$(NS=O)])"
)
assert LABILE_HEMIAMINAL_ACETAL_SMARTS is not None

# Series 1: Allosteric C797S+G796X-spared JBJ-04-125-02 anchored strictly at 6DUK JBJ piperazine NH (N22; N-acylated -> BasN=0)
JBJ_PRE = "c1cc(ccc1c2ccc3c(c2)C(=O)N(C3)[C@H](c4cc(ccc4O)F)C(=O)Nc5nccs5)N6CCN("
JBJ_SUF = ")CC6"

# Series 2: 4th-Gen Reversible Triple-Mutant AUR-3418 anchored strictly at 9D3V A1A5V 4-methoxypiperidine O-methyl C1 (PEG ether-amide -> BasN=0)
AUR_PRE = "Cc1cn2c(n1C(C)C)cc(n2)Nc3ccnc(n3)N4CCC(CC4)OC"

# Series 3: Osimertinib Covalent (6JX0 YY3 C12) & Reversible (9BY4 Q6K C26/C27 on N25) Controls (N-CH2-CH2-O PEG -> zero hemiaminal)
OSI_COV_PRE = "Cn1cc(c2c1cccc2)c3ccnc(n3)Nc4cc(c(cc4OC)N(C)CCN(C)C"
OSI_COV_SUF = ")NC(=O)C=C"
OSI_REV_PRE = "Cn1cc(c2c1cccc2)c3ccnc(n3)Nc4cc(c(cc4OC)N(C)CCN(C)C"
OSI_REV_SUF = ")NC(=O)CC"

# Embedded standalone RCSB CCD warhead exit-atom topological signatures (unique single-atom SMARTS; offline reproducible)
WARHEAD_EXIT_SPECS = {
    ("6DUK", "JBJ"):   (JBJ0412502_SMI,      "[NH1;R1]1[CH2;R1][CH2;R1][N;R1]([c])[CH2;R1][CH2;R1]1", "N22"),
    ("9D3V", "A1A5V"): (AUR3418_SMI,         "[CH3][OX2][CH1;R1]1[CH2;R1][CH2;R1][N;R1][CH2;R1][CH2;R1]1", "C1"),
    ("6JX0", "YY3"):   (OSIMERTINIB_SMI,     "[CH3][NX3]([CH3])[CH2][CH2][NX3]([CH3])[c]", "C12"),
    ("9BY4", "Q6K"):   (OSIMERTINIB_REV_SMI, "[CH3][NX3]([CH3])[CH2][CH2][NX3]([CH3])[c]", "C26"),
}

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, expected_exit, design_note)
CANDIDATES = [
    ("Osimertinib (Ref, 6JX0)",      OSIMERTINIB_SMI,  "Ref Clinical (FDA)",     "Osimertinib (YY3)",        "None",
     None, None, None,
     "3rd-gen covalent EGFR TKI (Cys797 1.79 A; C12 exit 82.9% SASA; C797S vulnerable; BasN=1)"),
    ("Lazertinib (Ref, 7UKW)",       LAZERTINIB_SMI,   "Ref Clinical (FDA)",     "Lazertinib (ZRT)",         "None",
     None, None, None,
     "3rd-gen covalent MARIPOSA TKI (Cys797 1.72 A; morpholine C36 90.9% SASA in A+C dimer; BasN=1)"),
    ("JBJ-04-125-02 (Ref, 6DUK)",    JBJ0412502_SMI,   "Ref Preclinical Allost.","JBJ-04-125-02 (JBJ)",      "None",
     None, None, None,
     "Allosteric L858R-selective (ex19del-inactive) C797S+G796X-spared (2R) inhibitor (9.78 A from Cys797; N22 45.0% SASA; K875 6.03 A; BasN=1)"),
    ("BLU-945 Cpd 24 (Ref, 8D76)",   BLU945_CPD24_SMI, "Ref Preclinical (4th-Gen)","BLU-945 Cpd 24 (QFO)",   "None",
     None, None, None,
     "4th-gen reversible (3S,4R) BLU-945 series cpd 24 (PMC9340769; K745 2.81 A; C11 62.2% SASA; K716 6.01 A; BasN=0)"),
    ("AUR-3418 (Ref, 9D3V)",         AUR3418_SMI,      "Ref Preclinical (2025)", "AUR-3418 (A1A5V)",         "None",
     None, None, None,
     "2025-released compact 4th-gen reversible L858R/T790M/C797S warhead (PMID:39666597; MW 369.47 Da; C1 39.5% SASA; BasN=0)"),
    ("EGFR-PROTAC-1 (JBJ-VHL)",
     JBJ_PRE + "C(=O)COCC" + VHL_AMIDE + JBJ_SUF,
     "Series 1 (Allosteric L858R)", "JBJ-04-125-02 (6DUK N22)", "VHL (VH032 S,R,S)",
     "6DUK", "JBJ", "N22",
     "Allosteric L858R-selective (ex19del-inactive) VHL blueprint at N22 (45.0% SASA; proximal K875 6.03 A); C797S+G796X-spared; N-acylated BasN=0"),
    ("EGFR-PROTAC-2 (JBJ-CRBN)",
     JBJ_PRE + "C(=O)COCC(=O)" + CRBN_PIP + JBJ_SUF,
     "Series 1 (Allosteric L858R)", "JBJ-04-125-02 (6DUK N22)", "CRBN (Lenalidomide C5)",
     "6DUK", "JBJ", "N22",
     "Allosteric L858R-selective (ex19del-inactive) CRBN blueprint at N22 (proximal K875 6.03 A); C797S+G796X-spared; N-acylated BasN=0 (racemic glutarimide)"),
    ("EGFR-PROTAC-3 (AUR3418-VHL)",
     AUR_PRE + "COCC" + VHL_AMIDE,
     "Series 2 (4th-Gen C797S Rev.)", "AUR-3418 (9D3V C1)", "VHL (VH032 S,R,S)",
     "9D3V", "A1A5V", "C1",
     "Compact ex19del+L858R C797S VHL blueprint at C1 (MW 884.12 Da; BasN=0; zero hemiaminals; non-IMiD; L718/G796 contacts)"),
    ("EGFR-PROTAC-4 (AUR3418-CRBN)",
     AUR_PRE + "COCC(=O)" + CRBN_PIP,
     "Series 2 (4th-Gen C797S Rev.)", "AUR-3418 (9D3V C1)", "CRBN (Lenalidomide C5)",
     "9D3V", "A1A5V", "C1",
     "Lowest-MW ex19del+L858R C797S CRBN blueprint at C1 (MW 767.89 Da; BasN=0; cLogP 2.67; bRo5; L718/G796 contacts & racemic glutarimide)"),
    ("EGFR-PROTAC-5 (OsiCov-VHL)",
     OSI_COV_PRE + "COCC" + VHL_AMIDE + OSI_COV_SUF,
     "Series 3 (Osi Covalent Ctrl)", "Osimertinib (6JX0 C12)", "VHL (VH032 S,R,S)",
     "6JX0", "YY3", "C12",
     "Stoichiometric 1:1 covalent VHL control at C12 (82.9% SASA; K913 11.59 A); C797S-vulnerable; BasN=1 basic-amine flag"),
    ("EGFR-PROTAC-6 (OsiRev-CRBN)",
     OSI_REV_PRE + "COCC(=O)" + CRBN_PIP + OSI_REV_SUF,
     "Series 3 (Osi Reversible Ctrl)", "Osi-Propionamide (9BY4 C26/C27)", "CRBN (Lenalidomide C5)",
     "9BY4", "Q6K", "C26",
     "Catalytic reversible osimertinib CRBN control at Q6K C26/C27 on N25 (96.0% SASA; intact propionamide); BasN=1; racemic glutarimide"),
]

# Rule-based aliphatic basic-amine filter (sp3 N excluding amides, sulfonamides, aryl-bound N, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")


def in_silico_physchem_tier(mw, clogp, bas_n, series, e3_ligase):
    if "Ref" in series:
        if bas_n == 0 and mw <= 450:
            return "Compact Ro5 Triple-Mutant Reference (BasN=0)"
        if bas_n == 0:
            return "Ro5-Borderline 4th-Gen Reference (BasN=0)"
        return "Clinical/Allosteric Reference (BasN=1)"
    if "Covalent" in series:
        return "Stoichiometric Covalent Control (VHL, BasN=1)"
    if "Reversible Ctrl" in series:
        return "Catalytic Reversible Osi Control (CRBN, BasN=1)"
    if bas_n == 0 and mw <= 850 and clogp <= 4.5:
        return "Lead Low-MW ex19del+L858R C797S CRBN (BasN=0)"
    if bas_n == 0 and mw <= 920 and "VHL" in e3_ligase:
        return "Lead Compact ex19del+L858R C797S VHL (BasN=0)"
    if bas_n == 0 and "VHL" in e3_ligase:
        return "Allosteric L858R C797S+G796X-Spared VHL (BasN=0)"
    return "Allosteric L858R C797S+G796X-Spared CRBN (BasN=0)"


def _standalone_dist(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _standalone_parse_cif_ligand(path: Path, target_comp: str, lig_ch: str, lig_seq: str) -> list[tuple[str, str, tuple[float, float, float]]]:
    """100% standalone mmCIF HETATM ligand heavy-atom parser (zero sibling-module imports)."""
    cols = []
    lig = []
    in_atom = False
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if lig:
                    break
                in_atom = False
            elif in_atom and s:
                parts = shlex.split(s)
                if len(parts) < len(cols):
                    continue
                r = dict(zip(cols, parts))
                if r.get("label_alt_id", ".") not in (".", "?", "A"):
                    continue
                el = r["type_symbol"].upper()
                if el == "H":
                    continue
                if (
                    r["group_PDB"] == "HETATM"
                    and r["label_comp_id"] == target_comp
                    and r["auth_asym_id"] == lig_ch
                    and r["auth_seq_id"] == lig_seq
                ):
                    lig.append((r["label_atom_id"], el, (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))))
    return lig


def verify_protac_exit_standalone(mol: Chem.Mol, pid: str, ccd: str, expected_exit: str, e3_ligase: str, check_cif: bool = True) -> str:
    """Verify strictly from embedded RCSB CCD warhead SMILES (useChirality=True, exact bond-order &
    aromaticity preservation, induced-subgraph integrity, strict SINGLE exit-to-linker bond,
    zero hemiaminals/acetals, exact VHL (S,R,S) CIP / CRBN recruiter presence, and optional
    standalone cached mmCIF cross-check) that linker attaches ONLY at expected_exit."""
    # 1. Zero labile hemiaminal / aminal / acetal check
    labile_hits = mol.GetSubstructMatches(LABILE_HEMIAMINAL_ACETAL_SMARTS)
    assert not labile_hits, f"Labile hemiaminal/aminal/acetal detected at atom indices {labile_hits}"

    # 2. Strict E3 recruiter verification (VHL (S,R,S) CIP OR CRBN C5-piperazine lenalidomide core)
    if "VHL" in e3_ligase:
        assert_vhl_srs_cip(mol)
    elif "CRBN" in e3_ligase:
        assert_crbn_recruiter(mol)
    else:
        raise AssertionError(f"Unknown E3 ligase specification: {e3_ligase}")

    # 3. Embedded warhead graph + exact exit atom + SINGLE exit-to-linker bond check
    warhead_smi, exit_smarts, spec_exit = WARHEAD_EXIT_SPECS[(pid, ccd)]
    assert spec_exit == expected_exit, f"Spec exit {spec_exit} != expected {expected_exit}"
    wh_mol = Chem.MolFromSmiles(warhead_smi)
    assert wh_mol is not None
    q_exit = Chem.MolFromSmarts(exit_smarts)
    em = wh_mol.GetSubstructMatches(q_exit, uniquify=False)
    assert len(em) >= 1, f"Exit SMARTS failed on warhead {pid}/{ccd}"
    # Allow equivalent terminal methyls on dimethylamino (e.g., YY3 C12/C13 and Q6K C26/C27 symmetry)
    allowed_exit_indices = {m[0] for m in em}

    matches = mol.GetSubstructMatches(wh_mol, useChirality=True)
    assert matches, f"Chiral/bond-order warhead graph for {pid}/{ccd} NOT preserved in PROTAC"

    wh_bond_pairs = {
        (min(wb.GetBeginAtomIdx(), wb.GetEndAtomIdx()), max(wb.GetBeginAtomIdx(), wb.GetEndAtomIdx()))
        for wb in wh_mol.GetBonds()
    }
    valid_attached = []
    for match in matches:
        bonds_ok = True
        for wb in wh_mol.GetBonds():
            u, v = wb.GetBeginAtomIdx(), wb.GetEndAtomIdx()
            pb = mol.GetBondBetweenAtoms(match[u], match[v])
            if pb is None or pb.GetBondType() != wb.GetBondType() or pb.GetIsAromatic() != wb.GetIsAromatic():
                bonds_ok = False
                break
        if not bonds_ok:
            continue
        mset = set(match)
        idx_to_w = {p_i: w_i for w_i, p_i in enumerate(match)}
        extra_internal = False
        exit_bond_bad = False
        attached = set()
        for w_i, p_i in enumerate(match):
            for nb in mol.GetAtomWithIdx(p_i).GetNeighbors():
                nb_i = nb.GetIdx()
                if nb_i in mset:
                    w_j = idx_to_w[nb_i]
                    if (min(w_i, w_j), max(w_i, w_j)) not in wh_bond_pairs:
                        extra_internal = True
                        break
                else:
                    ex_bond = mol.GetBondBetweenAtoms(p_i, nb_i)
                    if ex_bond is None or ex_bond.GetBondType() != Chem.BondType.SINGLE or ex_bond.GetIsAromatic():
                        exit_bond_bad = True
                        break
                    attached.add(w_i)
            if extra_internal or exit_bond_bad:
                break
        if not extra_internal and not exit_bond_bad:
            valid_attached.append(attached)

    assert valid_attached, f"Exact bond-order/induced warhead subgraph or SINGLE exit-to-linker bond failed for {pid}/{ccd}"
    best_attached = min(valid_attached, key=len)
    assert len(best_attached) == 1 and best_attached.issubset(allowed_exit_indices), (
        f"Standalone exit-atom mismatch for {pid}/{ccd}: attached at {best_attached}, allowed {allowed_exit_indices}"
    )

    # Optional 100% standalone cross-check against cached mmCIF heavy-atom 3D coordinates when present
    cif_p = BASE_DIR / ".cache" / "pdb" / f"{pid}.cif"
    if check_cif and cif_p.exists():
        inst_map = {
            "6DUK": ("D", "1103"),
            "9D3V": ("A", "1101"),
            "6JX0": ("A", "1101"),
            "9BY4": ("A", "1302"),
        }
        if pid in inst_map:
            lch, lseq = inst_map[pid]
            lig = _standalone_parse_cif_ligand(cif_p, ccd, lch, lseq)
            assert lig, f"Ligand {ccd} not found in cached {cif_p} ({lch}:{lseq})"
            rw = Chem.RWMol()
            for anm, el, _ in lig:
                atom = Chem.Atom(el.capitalize())
                atom.SetProp("ccd_name", anm)
                rw.AddAtom(atom)
            for i in range(len(lig)):
                for j in range(i + 1, len(lig)):
                    d = _standalone_dist(lig[i][2], lig[j][2])
                    max_b = 1.95 if (lig[i][1] in ("S", "CL", "BR", "P") or lig[j][1] in ("S", "CL", "BR", "P")) else 1.72
                    if d < max_b:
                        rw.AddBond(i, j, Chem.BondType.SINGLE)
            ref_g = rw.GetMol()

            p_rw = Chem.RWMol(mol)
            for b in p_rw.GetBonds():
                b.SetBondType(Chem.BondType.SINGLE)
                b.SetIsAromatic(False)
            for a in p_rw.GetAtoms():
                a.SetIsAromatic(False)
            p_g = p_rw.GetMol()

            cmatches = p_g.GetSubstructMatches(ref_g)
            assert cmatches, f"mmCIF graph for {pid}/{ccd} not embedded in PROTAC"
            # Accept symmetric terminal methyls on dimethylamino nitrogens (YY3 C12/C13; Q6K C26/C27 on N25)
            if pid == "6JX0" and expected_exit == "C12":
                allowed_names = {"C12", "C13"}
            elif pid == "9BY4" and expected_exit == "C26":
                allowed_names = {"C26", "C27"}
            else:
                allowed_names = {expected_exit}
            matched_ok = False
            for match in cmatches:
                mset = set(match)
                att = set()
                for r_i, p_i in enumerate(match):
                    for nb in p_g.GetAtomWithIdx(p_i).GetNeighbors():
                        if nb.GetIdx() not in mset:
                            att.add(ref_g.GetAtomWithIdx(r_i).GetProp("ccd_name"))
                if len(att) == 1 and att.issubset(allowed_names):
                    matched_ok = True
                    break
            assert matched_ok, f"mmCIF 3D heavy-atom graph exit mismatch for {pid}/{ccd}; expected in {allowed_names}"
    return expected_exit


def run_negative_control_tests() -> None:
    """8 Mandatory automated negative-control assertions:
    (1) inverted VHL C4-OH, (2) inverted JBJ (R) stereocenter, (3) wrong exit atom regioisomer,
    (4) reduced covalent acrylamide bond order in PROTAC, (5) labile O-CH2-O acetal linker,
    (6) non-SINGLE (DOUBLE) exit-to-linker bond, (7) reduced acrylamide in reference-only Osimertinib,
    and (8) truncated CRBN recruiter MUST ALL raise AssertionError."""
    p1_smi = JBJ_PRE + "C(=O)COCC" + VHL_AMIDE + JBJ_SUF
    p3_smi = AUR_PRE + "COCC" + VHL_AMIDE
    p4_smi = AUR_PRE + "COCC(=O)" + CRBN_PIP
    p5_smi = OSI_COV_PRE + "COCC" + VHL_AMIDE + OSI_COV_SUF

    protac_tests = [
        (
            "1. Inverted VHL C4-OH stereocenter ([C@H](O) -> [C@@H](O) on EGFR-PROTAC-1)",
            p1_smi.replace("[C@H](O)", "[C@@H](O)", 1),
            "6DUK", "JBJ", "N22", "VHL (VH032 S,R,S)",
        ),
        (
            "2. Inverted warhead (R)->(S) stereocenter on JBJ-04-125-02 (EGFR-PROTAC-1)",
            p1_smi.replace("[C@H](c4cc(ccc4O)F)", "[C@@H](c4cc(ccc4O)F)", 1),
            "6DUK", "JBJ", "N22", "VHL (VH032 S,R,S)",
        ),
        (
            "3. Wrong exit atom regioisomer (linker moved from AUR-3418 C1 to imidazole methyl on EGFR-PROTAC-3)",
            f"C(COCC{VHL_AMIDE})c1cn2c(n1C(C)C)cc(n2)Nc3ccnc(n3)N4CCC(CC4)OC",
            "9D3V", "A1A5V", "C1", "VHL (VH032 S,R,S)",
        ),
        (
            "4. Wrong warhead bond order (reduced covalent acrylamide C=C -> C-C on EGFR-PROTAC-5)",
            p5_smi.replace("NC(=O)C=C", "NC(=O)CC", 1),
            "6JX0", "YY3", "C12", "VHL (VH032 S,R,S)",
        ),
        (
            "5. Labile hemiaminal/acetal (1-carbon O-CH2-O linker on EGFR-PROTAC-3)",
            AUR_PRE + "OCC" + VHL_AMIDE,
            "9D3V", "A1A5V", "C1", "VHL (VH032 S,R,S)",
        ),
        (
            "6. Non-SINGLE (DOUBLE) exit-to-linker bond (C1=C enol-ether attachment on EGFR-PROTAC-3)",
            AUR_PRE + "=COCC" + VHL_AMIDE,
            "9D3V", "A1A5V", "C1", "VHL (VH032 S,R,S)",
        ),
        (
            "8. Truncated CRBN recruiter (glutarimide/isoindolinone removed on EGFR-PROTAC-4)",
            AUR_PRE + "COCC(=O)N%11CCNCC%11",
            "9D3V", "A1A5V", "C1", "CRBN (Lenalidomide C5)",
        ),
    ]
    print("\n=== RDKit MANDATORY NEGATIVE-CONTROL COUNTEREXAMPLE UNIT TESTS (8/8) ===")
    for label, bad_smi, pid, ccd, exp_exit, e3 in protac_tests:
        bmol = Chem.MolFromSmiles(bad_smi)
        assert bmol is not None, f"Counterexample SMILES failed to parse: {label}"
        rejected = False
        err_msg = ""
        try:
            verify_protac_exit_standalone(bmol, pid, ccd, exp_exit, e3, check_cif=False)
        except AssertionError as exc:
            rejected = True
            err_msg = str(exc)
        assert rejected, f"FAILURE: Negative control was NOT rejected: {label}"
        print(f"  [PASS - REJECTED] {label} -> {err_msg}")

    # Test 7: Reference-only warhead bond-order check (osimertinib acrylamide -> propionamide MUST raise AssertionError)
    ref_bad_lbl = "7. Reference-only warhead bond-order mutation (Osimertinib acrylamide -> propionamide)"
    bad_osi_ref = Chem.MolFromSmiles(OSIMERTINIB_REV_SMI)
    assert bad_osi_ref is not None
    rejected_ref = False
    err_ref = ""
    try:
        verify_reference_warhead(bad_osi_ref, "Osimertinib (Ref, 6JX0)", OSIMERTINIB_SMI)
    except AssertionError as exc:
        rejected_ref = True
        err_ref = str(exc)
    assert rejected_ref, f"FAILURE: Negative control was NOT rejected: {ref_bad_lbl}"
    print(f"  [PASS - REJECTED] {ref_bad_lbl} -> {err_ref}")


def load_font(size: int, bold: bool = False):
    candidates = (
        ["/System/Library/Fonts/Supplemental/Arial Bold.ttf", "/System/Library/Fonts/Helvetica.ttc"]
        if bold
        else ["/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Helvetica.ttc"]
    )
    for fp in candidates:
        if Path(fp).exists():
            try:
                return ImageFont.truetype(fp, size)
            except Exception:
                pass
    return ImageFont.load_default()


def render_mol_card(mol, title: str, sub1: str, sub2: str, card_w: int, card_h: int, use_depictor: bool = False) -> Image.Image:
    mc = Chem.Mol(mol)
    if use_depictor:
        rdDepictor.SetPreferCoordGen(False)
        rdDepictor.Compute2DCoords(mc)
    else:
        try:
            rdCoordGen.AddCoords(mc)
        except Exception:
            rdDepictor.Compute2DCoords(mc)

    mol_h = card_h - 110
    d2d = Draw.MolDraw2DCairo(card_w - 20, mol_h)
    opts = d2d.drawOptions()
    opts.bondLineWidth = 2.1
    opts.minFontSize = 12
    opts.maxFontSize = 19
    opts.padding = 0.05
    opts.fixedBondLength = 0
    d2d.DrawMolecule(mc)
    d2d.FinishDrawing()
    m_img = Image.open(BytesIO(d2d.GetDrawingText())).convert("RGB")

    # Trim excess white margin and scale snugly into canvas
    bg = Image.new("RGB", m_img.size, (255, 255, 255))
    diff = ImageChops.difference(m_img, bg)
    bbox = diff.getbbox()
    if bbox:
        pad = 8
        box = (max(0, bbox[0] - pad), max(0, bbox[1] - pad), min(m_img.width, bbox[2] + pad), min(m_img.height, bbox[3] + pad))
        m_img = m_img.crop(box)

    avail_w, avail_h = card_w - 28, mol_h - 10
    scale = min(avail_w / m_img.width, avail_h / m_img.height)
    new_sz = (max(1, int(m_img.width * scale)), max(1, int(m_img.height * scale)))
    m_img = m_img.resize(new_sz, Image.Resampling.LANCZOS)

    card = Image.new("RGB", (card_w, card_h), (255, 255, 255))
    draw = ImageDraw.Draw(card)
    draw.rectangle([1, 1, card_w - 2, card_h - 2], outline=(203, 213, 225), width=2)
    draw.rectangle([2, 2, card_w - 3, 44], fill=(241, 245, 249))
    draw.line([(2, 44), (card_w - 3, 44)], fill=(203, 213, 225), width=1)

    f_title = load_font(22, bold=True)
    f_sub1 = load_font(20, bold=False)
    f_sub2 = load_font(19, bold=False)

    draw.text((14, 10), title, fill=(15, 23, 42), font=f_title)
    ox = (card_w - new_sz[0]) // 2
    oy = 48 + (mol_h - 6 - new_sz[1]) // 2
    card.paste(m_img, (ox, oy))

    draw.line([(10, card_h - 62), (card_w - 10, card_h - 62)], fill=(226, 232, 240), width=1)
    draw.text((14, card_h - 56), sub1, fill=(30, 58, 138), font=f_sub1)
    draw.text((14, card_h - 29), sub2, fill=(71, 85, 105), font=f_sub2)
    return card


def main():
    run_negative_control_tests()
    rows = []
    mols = {}

    print("\n=== RDKit EGFR REFERENCE & 6 IN SILICO PROTAC VALIDATION ===")
    for name, smi, series, warhead, e3, ref_pdb, ref_ccd, exp_exit, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"RDKit failed to parse SMILES for {name}"
        Chem.SanitizeMol(mol)
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)

        # Verify exit atom, bond orders, CIP chirality, E3 recruiter, and zero hemiaminals on every compound
        verified_exit = "Ref"
        if ref_pdb is not None:
            verified_exit = verify_protac_exit_standalone(mol, ref_pdb, ref_ccd, exp_exit, e3, check_cif=True)
        else:
            exp_smi, exp_ik = EXPECTED_REFERENCE_SPECS[name]
            verify_reference_warhead(mol, name, exp_smi, exp_ik)

        mw = round(Descriptors.MolWt(mol), 2)
        exact_mw = round(Descriptors.ExactMolWt(mol), 2)
        clogp = round(Crippen.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2)
        hbd = int(rdMolDescriptors.CalcNumHBD(mol))
        hba = int(rdMolDescriptors.CalcNumHBA(mol))
        rot = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        bas_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        tier = in_silico_physchem_tier(mw, clogp, bas_n, series, e3)

        mols[name] = mol
        rows.append({
            "name": name,
            "series": series,
            "warhead": warhead,
            "e3_ligase": e3,
            "verified_exit": verified_exit,
            "avg_mw_da": f"{mw:.2f}",
            "exact_mw_da": f"{exact_mw:.2f}",
            "crippen_clogp": f"{clogp:.2f}",
            "tpsa_A2": f"{tpsa:.2f}",
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rot,
            "basic_amines": bas_n,
            "physchem_tier": tier,
            "design_note": note,
            "canonical_smiles": can_smi,
        })
        print(
            f"  {name:30s} | exit={verified_exit:4s} | MW={mw:7.2f} | cLogP={clogp:5.2f} | "
            f"TPSA={tpsa:6.2f} | HBD={hbd} HBA={hba:2d} Rot={rot:2d} BasN={bas_n} | {tier}"
        )

    out_csv = BASE_DIR / "egfr_protac_candidates.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {out_csv} ({len(rows)} rows)")

    # Build crisp 2-panel 300-DPI 2D Chemical Structure Figure 4
    # Panel A: 4 top references in 1 row (Osimertinib, JBJ-04-125-02, BLU-945 Cpd 24, AUR-3418)
    # Panel B: 6 anchored EGFR PROTACs in 3 rows x 2 wide columns
    W = 2400
    pad = 26
    hdr_h = 56
    ref_names = ["Osimertinib (Ref, 6JX0)", "JBJ-04-125-02 (Ref, 6DUK)", "BLU-945 Cpd 24 (Ref, 8D76)", "AUR-3418 (Ref, 9D3V)"]
    prot_names = [r["name"] for r in rows if r["verified_exit"] != "Ref"]
    by_name = {r["name"]: r for r in rows}

    ref_w = (W - pad * 5) // 4
    ref_h = 415
    prot_w = (W - pad * 3) // 2
    prot_h = 490

    H = hdr_h + ref_h + pad + hdr_h + 3 * prot_h + 4 * pad + 18
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_sec = load_font(26, bold=True)

    draw.text((pad, 14), "A. Verified EGFR Clinical, Allosteric, and 4th-Generation Reversible Reference Warheads (RCSB CCD Graphs)", fill=(15, 23, 42), font=f_sec)
    y = hdr_h
    for i, rname in enumerate(ref_names):
        r = by_name[rname]
        x = pad + i * (ref_w + pad)
        sub1 = f"MW {r['avg_mw_da']} Da | cLogP {r['crippen_clogp']} | TPSA {r['tpsa_A2']} \u00c5\u00b2"
        sub2 = f"HBD {r['hbd']} | HBA {r['hba']} | Rot {r['rot_bonds']} | BasN={r['basic_amines']}"
        card = render_mol_card(mols[rname], rname, sub1, sub2, ref_w, ref_h)
        canvas.paste(card, (x, y))

    y += ref_h + pad
    draw.text((pad, y + 12), "B. Six In Silico CCD-Anchored EGFR PROTAC Blueprints (VHL (S,R,S) VH032 & CRBN Lenalidomide C5)", fill=(15, 23, 42), font=f_sec)
    y += hdr_h
    for idx, pname in enumerate(prot_names):
        r = by_name[pname]
        row_i, col_i = divmod(idx, 2)
        x = pad + col_i * (prot_w + pad)
        cy = y + row_i * (prot_h + pad)
        sub1 = f"{r['series']} | Exit: {r['warhead']} | E3: {r['e3_ligase']}"
        sub2 = f"MW {r['avg_mw_da']} Da | cLogP {r['crippen_clogp']} | TPSA {r['tpsa_A2']} \u00c5\u00b2 | HBD {r['hbd']} | HBA {r['hba']} | Rot {r['rot_bonds']} | BasN={r['basic_amines']}"
        # Use standard RDKit depictor for PROTAC-6 so the flexible PEG-CRBN layout fills vertical height cleanly
        card = render_mol_card(mols[pname], pname, sub1, sub2, prot_w, prot_h, use_depictor=("PROTAC-6" in pname))
        canvas.paste(card, (x, cy))

    out_fig = FIG_DIR / "Figure4_EGFR_PROTAC_2D_Structures.png"
    canvas.save(out_fig, dpi=(300, 300))
    print(f"Saved {out_fig} ({W}x{H} px, 300 DPI)")


if __name__ == "__main__":
    main()

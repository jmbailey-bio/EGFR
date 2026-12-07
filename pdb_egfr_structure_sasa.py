"""Experimental 3D EGFR (UniProt P00533) kinase & resistance-mutant atomic-contact, biological-assembly
coordinate-ablation, outward steric clearance, 160-point Fibonacci Shrake-Rupley SASA, and exposed
surface lysine audit across 11 high-resolution human X-ray crystal structures (1.11-2.84 A).

Covers WT, T790M, L858R/T790M, L858R/T790M/C797S triple-mutant, and D770_N771insNPG exon 20 insertion
across covalent 3rd-gen TKIs (osimertinib, lazertinib), allosteric C797S-active inhibitors (EAI001,
JBJ-04-125-02, 1.11 A KXY), 4th-gen reversible ATP-competitive inhibitors (BLU-945 series compound 24,
2025-released AUR-3418, Dec 2025 A1E1C), and 2025 ex20ins covalent inhibitor (STX-721).
"""

import csv
import math
import shlex
import urllib.request
from collections import defaultdict
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85}
PROBE = 1.40


def fib_sphere(n: int = 160):
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = phi * i
        pts.append((math.cos(th) * r, y, math.sin(th) * r))
    return pts


SPHERE = fib_sphere(160)


def download_cif(pid: str) -> Path:
    p = CACHE_DIR / f"{pid}.cif"
    if not p.exists():
        req = urllib.request.Request(
            f"https://files.rcsb.org/download/{pid}.cif",
            headers={"User-Agent": "jmbailey-bio-egfr/1.0"},
        )
        with urllib.request.urlopen(req, timeout=60) as r:
            p.write_bytes(r.read())
    return p


def dist(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sasa_atom(xyz, el: str, pool, skip=None) -> float:
    ri = VDW.get(el, 1.70) + PROBE
    tx, ty, tz = xyz
    nbrs = []
    for i, (nxyz, nr) in enumerate(pool):
        if i == skip:
            continue
        dx, dy, dz = nxyz[0] - tx, nxyz[1] - ty, nxyz[2] - tz
        md = ri + nr
        if dx * dx + dy * dy + dz * dz < md * md:
            nbrs.append((nxyz[0], nxyz[1], nxyz[2], nr * nr))
    exp = 0
    for ux, uy, uz in SPHERE:
        px, py, pz = tx + ri * ux, ty + ri * uy, tz + ri * uz
        occ = False
        for nx, ny, nz, nr2 in nbrs:
            if (px - nx) ** 2 + (py - ny) ** 2 + (pz - nz) ** 2 < nr2:
                occ = True
                break
        if not occ:
            exp += 1
    return 4.0 * math.pi * ri * ri * (exp / len(SPHERE))


def parse_cif_complex(path: Path, target_comp: str, egfr_ch: str, partner_chs: tuple[str, ...], lig_ch: str, lig_seq: str):
    cols = []
    prot = []
    lig = []
    in_atom = False
    allowed_chains = {egfr_ch} | set(partner_chs)

    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if prot or lig:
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
                ch = r["auth_asym_id"]
                xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
                if r["group_PDB"] == "ATOM" and ch in allowed_chains:
                    try:
                        seq_id = int(r["auth_seq_id"])
                    except ValueError:
                        continue
                    prot.append((ch, r["label_comp_id"], seq_id, r["label_atom_id"], el, xyz))
                elif r["group_PDB"] == "HETATM" and r["label_comp_id"] == target_comp and ch == lig_ch and r["auth_seq_id"] == lig_seq:
                    lig.append((r["label_atom_id"], el, xyz))
    return prot, lig


def outward_steric_clearance(ex_xyz, lig, prot) -> tuple[float, str]:
    """Compute outward vector clearance along the best solvent-open cone (sampling 160 directions
    away from ligand centroid) at 3.5 A and 5.0 A beyond the exit atom, returning max achievable
    minimum protein clearance (A) at 4.0 A along outward hemisphere."""
    cx = sum(a[2][0] for a in lig) / len(lig)
    cy = sum(a[2][1] for a in lig) / len(lig)
    cz = sum(a[2][2] for a in lig) / len(lig)
    vx, vy, vz = ex_xyz[0] - cx, ex_xyz[1] - cy, ex_xyz[2] - cz
    vn = math.sqrt(vx * vx + vy * vy + vz * vz) or 1.0
    vx, vy, vz = vx / vn, vy / vn, vz / vn

    prot_xyz = [a[5] for a in prot]
    best_clear = 0.0
    for ux, uy, uz in SPHERE:
        # Restrict strictly to outward hemisphere (dot product >= 0.25 with ligand-centroid -> exit ray)
        if ux * vx + uy * vy + uz * vz < 0.25:
            continue
        # Evaluate minimum protein distance at probe steps 2.5 A, 3.75 A, and 5.0 A along ray
        ray_min = 99.0
        for step in (2.5, 3.75, 5.0):
            pt = (ex_xyz[0] + step * ux, ex_xyz[1] + step * uy, ex_xyz[2] + step * uz)
            d_p = min(dist(pt, px) for px in prot_xyz)
            if d_p < ray_min:
                ray_min = d_p
        if ray_min > best_clear:
            best_clear = ray_min
    status = "Unobstructed" if best_clear >= 3.2 else ("Tight_Channel" if best_clear >= 2.2 else "Occluded")
    return round(best_clear, 2), status


# Curated 11-entry human EGFR (P00533) X-ray crystal suite (1.11-2.84 A):
# (pdb_id, res_A, rel_date, pmid, genotype, crystal_muts, assembly_note, modality, lig_ccd, egfr_ch, partner_chs, partner_lbl, lig_ch, lig_seq, exit_atom, exit_moiety)
STRUCTURES = [
    ("4ZAU", 2.80, "2015-11-11", "26522274", "WT",                    "None",                "Monomeric (A)",                       "3rd-Gen Covalent TKI",          "YY3",   "A", (),     "None",     "A", "1101", "C13", "Dimethylaminoethyl N-methyl (C13)"),
    ("6JX0", 2.53, "2020-04-22", "32672461", "T790M",                 "None",                "Monomeric (A)",                       "3rd-Gen Covalent TKI",          "YY3",   "A", (),     "None",     "A", "1101", "C12", "Dimethylaminoethyl N-methyl (C12)"),
    ("6LUD", 2.05, "2020-10-07", "32943545", "L858R/T790M/C797S",     "E865A/E866A/K867A",   "Monomeric (A)",                       "3rd-Gen Non-Covalent (CS)",     "YY3",   "A", (),     "None",     "A", "1101", "C28", "Aniline N-methyl exit (C28)"),
    ("7UKW", 2.60, "2022-11-23", "36518696", "T790M/V948R",           "V948R",               "PISA Dimer Assembly 1 (A+C)",         "3rd-Gen Covalent (MARIPOSA)",   "ZRT",   "C", ("A",), "SymDimer", "C", "1101", "C36", "Solvent-front morpholine C2 (C36)"),
    ("5D41", 2.31, "2016-06-08", "27251290", "T790M/V948R",           "V948R",               "PISA Dimer Assembly 1 (A+B)",         "1st-Gen Allosteric (EAI001)",   "57N",   "A", ("B",), "SymDimer", "A", "1103", "C02", "Buried phenyl edge (C02; occluded)"),
    ("6DUK", 2.20, "2019-06-05", "31092401", "T790M/V948R",           "V948R",               "PISA Dimer Assembly 2 (C+D)",         "2nd-Gen Allosteric (JBJ0412502)","JBJ",  "D", ("C",), "SymDimer", "D", "1103", "N22", "Piperazine free NH (N22)"),
    ("8A2D", 1.11, "2022-10-19", "36178776", "L858R/V948R",           "V948R",               "Monomeric (A)",                       "Next-Gen Allosteric (1.11A)",   "KXY",   "A", (),     "None",     "A", "1103", "O49", "Hydroxymethyl-piperidine OH (O49)"),
    ("8D76", 2.40, "2022-07-27", "35838760", "L858R/T790M/V948R",     "V948R",               "Two Monomeric Assemblies (A; B pack)","4th-Gen Rev. (BLU-945 Cpd 24)", "QFO",   "A", (),     "None",     "A", "1504", "C11", "Azetidine-sulfone C2 (C11)"),
    ("9D3V", 2.32, "2025-03-05", "39666597", "L858R/T790M/C797S",     "E865A/E866A/K867A",   "Monomeric (A)",                       "4th-Gen Rev. (AUR-3418, 2025)", "A1A5V", "A", (),     "None",     "A", "1101", "C1",  "4-Methoxypiperidine O-methyl (C1)"),
    ("9XU9", 2.84, "2025-12-24", "None",     "L858R/T790M/C797S",     "None",                "Monomeric (A)",                       "4th-Gen Rev. (A1E1C, 5-NO2)",   "A1E1C", "A", (),     "None",     "A", "1101", "C01", "N-Methylpiperazine methyl (C01)"),
    ("9GL8", 1.63, "2025-05-14", "40465424", "D770_N771insNPG/V948R", "V948R",               "Monomeric (A)",                       "Exon20ins Covalent (STX-721)",  "A1IMT", "A", (),     "None",     "A", "1105", "C26", "Dimethylaminocrotonamide Me (C26)"),
]

# Key catalytic, gatekeeper, solvent-front, and resistance residues on canonical EGFR (P00533)
KEY_RES = [
    (718, "L718"),
    (745, "K745"),
    (790, "Pos790"),
    (796, "G796"),
    (797, "Pos797"),
    (858, "Pos858"),
]

BB_ATOMS = {"N", "CA", "C", "O", "OXT"}


def main():
    summary_rows = []
    lysine_rows = []

    for pid, res_a, rel_dt, pmid, geno, crys_muts, assem_note, mod, ccd, egfr_ch, partner_chs, partner_lbl, lig_ch, lig_seq, exit_nm, exit_desc in STRUCTURES:
        cif_p = download_cif(pid)
        prot, lig = parse_cif_complex(cif_p, ccd, egfr_ch, partner_chs, lig_ch, lig_seq)
        assert lig, f"Ligand {ccd} not found in {pid} chain {lig_ch}:{lig_seq}"

        egfr_atoms = [a for a in prot if a[0] == egfr_ch]
        comp_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, _, _, _, e, x in prot] + [
            (x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig
        ]
        egfr_only_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, _, _, _, e, x in egfr_atoms] + [
            (x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig
        ]
        lig_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig]
        n_prot = len(prot)
        n_egfr = len(egfr_atoms)

        res_dists = {}
        res_names = {}
        for rnum, rlbl in KEY_RES:
            ra = [a for a in egfr_atoms if a[2] == rnum]
            if ra:
                res_dists[rlbl] = round(min(dist(la[2], r[5]) for la in lig for r in ra), 2)
                res_names[rlbl] = ra[0][1]
            else:
                res_dists[rlbl] = ""
                res_names[rlbl] = "MISS"

        # 160-pt Shrake-Rupley SASA: full complex AND partner-ablated EGFR-only monomer
        lig_sasa = {}
        lig_sasa_mono = {}
        for i, (anm, el, xyz) in enumerate(lig):
            sc = sasa_atom(xyz, el, comp_pool, n_prot + i)
            sc_m = sasa_atom(xyz, el, egfr_only_pool, n_egfr + i)
            sf = sasa_atom(xyz, el, lig_pool, i)
            lig_sasa[anm] = (sc, sf, 100.0 * sc / sf if sf > 0 else 0.0)
            lig_sasa_mono[anm] = (sc_m, sf, 100.0 * sc_m / sf if sf > 0 else 0.0)

        tot_sc = sum(v[0] for v in lig_sasa.values())
        tot_sc_m = sum(v[0] for v in lig_sasa_mono.values())
        tot_sf = sum(v[1] for v in lig_sasa.values())
        tot_pct = 100.0 * tot_sc / tot_sf if tot_sf else 0.0
        partner_burial_A2 = max(0.0, tot_sc_m - tot_sc)

        ex_atom = [a for a in lig if a[0] == exit_nm][0]
        ex_sc, ex_sf, ex_pct = lig_sasa[exit_nm]
        ex_sc_m, _, ex_pct_m = lig_sasa_mono[exit_nm]
        out_clear_A, out_status = outward_steric_clearance(ex_atom[2], lig, prot)

        # Exposed surface lysine map (SC SASA >= 40 A^2 within 30 A of exit atom)
        lys_groups = defaultdict(list)
        for idx, (ch, comp, rnum, anm, el, xyz) in enumerate(prot):
            if comp == "LYS":
                lys_groups[(ch, rnum)].append((idx, anm, el, xyz))

        egfr_exp_lys = []
        for (ch, rnum), atoms in sorted(lys_groups.items()):
            nz = [a for a in atoms if a[1] == "NZ"]
            if not nz:
                continue
            d_ex = dist(ex_atom[2], nz[0][3])
            if d_ex > 30.0:
                continue
            sc_sasa = sum(sasa_atom(xyz, el, comp_pool, idx) for idx, anm, el, xyz in atoms if anm not in BB_ATOMS)
            sub_lbl = "EGFR" if ch == egfr_ch else partner_lbl
            is_exp = sc_sasa >= 40.0
            lysine_rows.append({
                "pdb_id": pid,
                "genotype": geno,
                "modality": mod,
                "ligand_ccd": ccd,
                "exit_atom": exit_nm,
                "subunit": sub_lbl,
                "chain": ch,
                "resnum": rnum,
                "label": f"{sub_lbl} K{rnum}",
                "dist_to_exit_A": round(d_ex, 2),
                "sc_sasa_A2": round(sc_sasa, 2),
                "exposed_ge40": int(is_exp),
            })
            if is_exp and sub_lbl == "EGFR":
                egfr_exp_lys.append((round(d_ex, 2), rnum, round(sc_sasa, 1)))

        egfr_exp_lys.sort()
        nearest_lys = f"K{egfr_exp_lys[0][1]} ({egfr_exp_lys[0][0]:.2f} A; {egfr_exp_lys[0][2]:.1f} A^2)" if egfr_exp_lys else "None"
        top5_lys = "; ".join(f"K{r}({d:.1f}A)" for d, r, _ in egfr_exp_lys[:5])

        row = {
            "pdb_id": pid,
            "resolution_A": res_a,
            "release_date": rel_dt,
            "pubmed_id": pmid,
            "genotype": geno,
            "engineered_crystal_muts": crys_muts,
            "biological_assembly": assem_note,
            "modality": mod,
            "ligand_ccd": ccd,
            "egfr_chain": egfr_ch,
            "partner_chains": ",".join(partner_chs) if partner_chs else "None",
            "exit_atom": exit_nm,
            "exit_moiety": exit_desc,
            "exit_sasa_A2": round(ex_sc, 2),
            "exit_sasa_pct_free": round(ex_pct, 1),
            "exit_sasa_monomer_A2": round(ex_sc_m, 2),
            "exit_sasa_monomer_pct": round(ex_pct_m, 1),
            "outward_clearance_A": out_clear_A,
            "outward_status": out_status,
            "lig_total_sasa_A2": round(tot_sc, 1),
            "lig_total_pct_free": round(tot_pct, 1),
            "partner_burial_A2": round(partner_burial_A2, 1),
            "res790_aa": res_names["Pos790"],
            "d_Pos790_A": res_dists["Pos790"],
            "res797_aa": res_names["Pos797"],
            "d_Pos797_A": res_dists["Pos797"],
            "d_L718_A": res_dists["L718"],
            "d_G796_A": res_dists["G796"],
            "d_K745_A": res_dists["K745"],
            "res858_aa": res_names["Pos858"],
            "d_Pos858_A": res_dists["Pos858"],
            "egfr_exposed_lys_le30A": len(egfr_exp_lys),
            "nearest_egfr_lys": nearest_lys,
            "top5_egfr_lys": top5_lys,
        }
        summary_rows.append(row)
        print(
            f"{pid} ({res_a:.2f}A | {geno:21s} | {ccd:5s}) | exit {exit_nm:3s}={ex_sc:4.1f}A^2 ({ex_pct:5.1f}% free; mono={ex_pct_m:5.1f}%) | "
            f"out={out_clear_A:.2f}A({out_status:12s}) | d797({res_names['Pos797']})={res_dists['Pos797']} d790({res_names['Pos790']})={res_dists['Pos790']} d718={res_dists['L718']} d796={res_dists['G796']} dK745={res_dists['K745']} | "
            f"ExpLys={len(egfr_exp_lys):2d} nearest={nearest_lys}"
        )

    out_sum = BASE_DIR / "egfr_pdb_sasa_summary.csv"
    with open(out_sum, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    out_lys = BASE_DIR / "egfr_pdb_lysines.csv"
    with open(out_lys, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(lysine_rows[0].keys()))
        w.writeheader()
        w.writerows(lysine_rows)

    # Fetch & cross-check reversible propionamide osimertinib structure 9BY4 (Q6K) used as PROTAC-6 exit reference
    cif_9by4 = download_cif("9BY4")
    prot_9by4, lig_9by4 = parse_cif_complex(cif_9by4, "Q6K", "A", (), "A", "1302")
    comp_9by4 = [(a[5], VDW.get(a[4], 1.70) + PROBE) for a in prot_9by4] + [(x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig_9by4]
    lig_pool_9by4 = [(x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig_9by4]
    c26_idx = next(i for i, a in enumerate(lig_9by4) if a[0] == "C26")
    _, c26_el, c26_xyz = lig_9by4[c26_idx]
    c26_sc = sasa_atom(c26_xyz, c26_el, comp_9by4, len(prot_9by4) + c26_idx)
    c26_fr = sasa_atom(c26_xyz, c26_el, lig_pool_9by4, c26_idx)
    c26_pct = 100.0 * c26_sc / c26_fr if c26_fr > 0 else 0.0
    c26_clear, c26_stat = outward_steric_clearance(c26_xyz, lig_9by4, prot_9by4)
    print(f"9BY4 (2.31A | WT/Propionamide Ctrl | Q6K  ) | exit C26={c26_sc:5.2f}A^2 ({c26_pct:5.1f}% free) | out={c26_clear:.2f}A({c26_stat})")

    print(f"\nWrote {out_sum} ({len(summary_rows)} structures) and {out_lys} ({len(lysine_rows)} lysine records)")


if __name__ == "__main__":
    main()

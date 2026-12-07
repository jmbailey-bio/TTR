"""3D biological homotetramer reconstruction, multi-chain coordinate ablation, 160-point Shrake-Rupley SASA, exit-vector heavy-atom mapping, and polar vs. non-polar pocket-residue geometry audit across 8 human TTR PDB structures."""

import csv
import json
import math
import ssl
import urllib.request
from pathlib import Path

try:
    import certifi

    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

import gemmi

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

VDW = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "F": 1.47,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
}
PROBE = 1.40
POLAR_ELEMENTS = {"N", "O"}


def fib_sphere(n: int = 160) -> list[tuple[float, float, float]]:
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = phi * i
        pts.append((math.cos(th) * r, y, math.sin(th) * r))
    return pts


SPHERE = fib_sphere(160)

# 8 focal human TTR X-ray crystal structures (mature numbering = preprotein - 20 aa)
PDB_SPECS = [
    {
        "pdb_id": "3TCT",
        "comp_id": "3MI",
        "ligand_name": "Tafamidis",
        "variant_mature": "WT",
        "variant_hgvs": "WT",
        "class_tag": "Clinical_Benchmark_Acidic",
    },
    {
        "pdb_id": "4HIQ",
        "comp_id": "16V",
        "ligand_name": "Acoramidis (AG10)",
        "variant_mature": "V122I",
        "variant_hgvs": "p.Val142Ile",
        "class_tag": "Clinical_Benchmark_Acidic",
    },
    {
        "pdb_id": "9S94",
        "comp_id": "3MI",
        "ligand_name": "Tafamidis",
        "variant_mature": "L111M",
        "variant_hgvs": "p.Leu131Met",
        "class_tag": "2026_Mutant_CM_Acidic",
    },
    {
        "pdb_id": "9S95",
        "comp_id": "3MI",
        "ligand_name": "Tafamidis",
        "variant_mature": "I68L",
        "variant_hgvs": "p.Ile88Leu",
        "class_tag": "2026_Mutant_CM_Acidic",
    },
    {
        "pdb_id": "37DK",
        "comp_id": "A1DMZ",
        "ligand_name": "Pfizer Neutral Pyrazole-Piperidine (Phenyl)",
        "variant_mature": "WT",
        "variant_hgvs": "WT",
        "class_tag": "2026_CNS_Neutral_Heterocyclic",
    },
    {
        "pdb_id": "37DN",
        "comp_id": "A1DM0",
        "ligand_name": "Pfizer Neutral Pyrazole-Piperidine (2-MeO-Pyr)",
        "variant_mature": "WT",
        "variant_hgvs": "WT",
        "class_tag": "2026_CNS_Neutral_Heterocyclic",
    },
    {
        "pdb_id": "37EF",
        "comp_id": "A1DM6",
        "ligand_name": "Pfizer Neutral Pyrazole-Piperidine (2,4-diMeO-Pyr)",
        "variant_mature": "WT",
        "variant_hgvs": "WT",
        "class_tag": "2026_CNS_Neutral_Heterocyclic",
    },
    {
        "pdb_id": "9RY5",
        "comp_id": "A1JKR",
        "ligand_name": "Bivalent TTR Stabilizer (Wood, S.P., UCL)",
        "variant_mature": "WT",
        "variant_hgvs": "WT",
        "class_tag": "2026_Bivalent_Diacid",
    },
]

KEY_RESIDUES = [
    (15, "Lys15", "p.Lys35", "Outer_Channel_Ionic_Anchor", "NZ"),
    (17, "Leu17", "p.Leu37", "Hydrophobic_Channel_Wall", None),
    (30, "Val30", "p.Val50", "Canonical_hATTR_PN_Site", None),
    (60, "Thr60", "p.Thr80", "Canonical_Mixed_Site", None),
    (68, "Ile68", "p.Ile88", "CM_Mutation_Site_9S95", None),
    (106, "Thr106", "p.Thr126", "Middle_Channel_HBP2", None),
    (108, "Ala108", "p.Ala128", "Inner_Channel_HBP2_3", None),
    (110, "Leu110", "p.Leu130", "Inner_Channel_Hydrophobic", None),
    (111, "Leu111", "p.Leu131", "CM_Mutation_Site_9S94", None),
    (117, "Ser117", "p.Ser137", "Inner_DimerDimer_HBond_Anchor", "OG"),
    (119, "Thr119", "p.Thr139", "Inner_Pocket_HBP3_Stabilizer", "OG1"),
    (122, "Val122", "p.Val142", "CM_Mutation_Site_4HIQ", None),
]


def download_if_missing(url: str, path: Path) -> Path:
    if not path.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-ttr/2.0"})
        with urllib.request.urlopen(req, timeout=60, context=SSL_CTX) as r:
            path.write_bytes(r.read())
    return path


def fetch_rcsb_meta(pdb_id: str) -> dict:
    p = CACHE_DIR / f"{pdb_id}_meta.json"
    download_if_missing(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", p)
    return json.loads(p.read_text(encoding="utf-8"))


def dist3(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sasa_atom(xyz: tuple[float, float, float], el: str, pool: list[tuple[tuple[float, float, float], float]], skip: int | None = None) -> float:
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


def _alt_rank(altloc: str) -> tuple[int, str]:
    c = altloc if altloc not in ("\x00", " ") else ""
    return (0 if c in ("", "A") else 1, c)


def extract_polymer_atoms(chain: gemmi.Chain) -> tuple[list[tuple], dict[tuple[int, str], list[tuple[str, float, tuple[float, float, float]]]]]:
    """Extract highest-occupancy non-hydrogen polymer heavy atoms (selecting highest occupancy per atom,
    tie-breaking blank/'A' first) AND retain all crystallographic altlocs for key anchor atoms (Ser117 OG, Lys15 NZ)."""
    by_atom: dict[tuple[int, str], list[tuple[str, float, str, str, tuple[float, float, float]]]] = {}
    anchor_altlocs: dict[tuple[int, str], list[tuple[str, float, tuple[float, float, float]]]] = {}
    for res in chain:
        if res.entity_type != gemmi.EntityType.Polymer:
            continue
        sid = res.seqid.num
        for atom in res:
            if atom.element.name == "H":
                continue
            xyz = (atom.pos.x, atom.pos.y, atom.pos.z)
            alt_clean = "" if atom.altloc in ("\x00", " ") else atom.altloc
            occ = round(float(atom.occ), 3)
            by_atom.setdefault((sid, atom.name), []).append((res.name, occ, alt_clean, atom.element.name.upper(), xyz))
            if (sid == 117 and atom.name == "OG") or (sid == 15 and atom.name == "NZ"):
                anchor_altlocs.setdefault((sid, atom.name), []).append((alt_clean or "-", occ, xyz))

    out = []
    for (sid, aname), cands in by_atom.items():
        # Highest occupancy first; on exact ties (e.g., 0.50/0.50), prefer blank/'A' deterministically
        cands.sort(key=lambda x: (-x[1], _alt_rank(x[2])))
        rn, occ, alt_clean, el, xyz = cands[0]
        out.append((rn, sid, aname, el, xyz))
    for k in anchor_altlocs:
        anchor_altlocs[k].sort(key=lambda x: (-x[1], _alt_rank(x[0])))
    return out, anchor_altlocs


def extract_ligand_atoms(chain: gemmi.Chain, comp_id: str) -> tuple[list[tuple[str, str, tuple[float, float, float]]], list[float]]:
    """Extract a single conformer (altloc blank or 'A') of heavy atoms for target comp_id plus crystallographic occupancies."""
    for res in chain:
        if res.name == comp_id:
            atoms = []
            occs = []
            seen_names = set()
            for atom in res:
                if atom.element.name == "H":
                    continue
                if atom.altloc not in ("\x00", " ", "A"):
                    continue
                if atom.name in seen_names:
                    continue
                seen_names.add(atom.name)
                atoms.append((atom.name, atom.element.name.upper(), (atom.pos.x, atom.pos.y, atom.pos.z)))
                occs.append(round(float(atom.occ), 3))
            return atoms, occs
    return [], []


def transform_xyz(st: gemmi.Structure, op: gemmi.Op, shift: tuple[int, int, int], xyz: tuple[float, float, float]) -> tuple[float, float, float]:
    f = st.cell.fractionalize(gemmi.Position(*xyz))
    fn = op.apply_to_xyz([f.x, f.y, f.z])
    p = st.cell.orthogonalize(gemmi.Fractional(fn[0] + shift[0], fn[1] + shift[1], fn[2] + shift[2]))
    return (p.x, p.y, p.z)


def build_biological_homotetramer(cif_path: Path, comp_id: str) -> dict:
    """Build exact 4-chain biological TTR homotetramer and verify geometric invariants."""
    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    asm = st.assemblies[0]
    deposited_oligomer = asm.oligomeric_details or "unknown"

    bio_model = gemmi.make_assembly(asm, model, gemmi.HowToNameCopiedChain.AddNumber)
    poly_chains = [ch for ch in bio_model if any(r.entity_type == gemmi.EntityType.Polymer for r in ch)]

    chains_dict = {}
    anchor_altlocs_dict = {}
    ligands_dict = {}
    assembly_source = "RCSB_Assembly_1_Tetramer"
    applied_symop = "mmCIF_assembly_1"

    use_rcsb_asm1 = False
    if len(poly_chains) == 4:
        tmp_chains = {ch.name: extract_polymer_atoms(ch)[0] for ch in poly_chains}
        a_chs = sorted(c for c in tmp_chains if c.startswith("A"))
        b_chs = sorted(c for c in tmp_chains if c.startswith("B"))
        if len(a_chs) == 2 and len(b_chs) == 2:
            sa0 = next(xyz for rn, sid, an, el, xyz in tmp_chains[a_chs[0]] if sid == 117 and an == "CA")
            sa1 = next(xyz for rn, sid, an, el, xyz in tmp_chains[a_chs[1]] if sid == 117 and an == "CA")
            sb0 = next(xyz for rn, sid, an, el, xyz in tmp_chains[b_chs[0]] if sid == 117 and an == "CA")
            sb1 = next(xyz for rn, sid, an, el, xyz in tmp_chains[b_chs[1]] if sid == 117 and an == "CA")
            if 6.5 <= dist3(sa0, sa1) <= 12.5 and 6.5 <= dist3(sb0, sb1) <= 12.5:
                use_rcsb_asm1 = True
            else:
                assembly_source = (
                    f"Reconstructed_Cryst_2Fold_Tetramer (RCSB_Asm1_SplitChannel_Ser117_A1A2={dist3(sa0, sa1):.2f}A)"
                )

    if use_rcsb_asm1:
        for ch in poly_chains:
            patoms, aalts = extract_polymer_atoms(ch)
            chains_dict[ch.name] = patoms
            anchor_altlocs_dict[ch.name] = aalts
        ser117_ca = {}
        for cname, atoms in chains_dict.items():
            for rn, sid, an, el, xyz in atoms:
                if sid == 117 and an == "CA":
                    ser117_ca[cname] = xyz
                    break
        raw_ligs = []
        for ch in bio_model:
            la, loccs = extract_ligand_atoms(ch, comp_id)
            if la:
                cx = sum(x[2][0] for x in la) / len(la)
                cy = sum(x[2][1] for x in la) / len(la)
                cz = sum(x[2][2] for x in la) / len(la)
                raw_ligs.append((ch.name, (cx, cy, cz), la, loccs))
        kept_ligs = []
        for ch_name, cen, la, loccs in raw_ligs:
            if all(dist3(cen, kcen) > 3.5 for _, kcen, _, _ in kept_ligs):
                kept_ligs.append((ch_name, cen, la, loccs))
        for ch_name, cen, la, loccs in kept_ligs:
            ch_dists = sorted(
                (min(dist3(lx[2], px[4]) for lx in la for px in atoms), cname)
                for cname, atoms in chains_dict.items()
            )
            host_ch = ch_name if ch_name in chains_dict else ch_dists[0][1]
            same_letter = [c for c in chains_dict if c != host_ch and c[0] == host_ch[0]]
            partner_ch = same_letter[0] if same_letter else ch_dists[1][1]
            other_letter = [c for c in chains_dict if c[0] != host_ch[0]]
            dimer_mate = min(other_letter, key=lambda c: dist3(ser117_ca[host_ch], ser117_ca[c]))
            ligands_dict[f"Site_{host_ch[0]}"] = {
                "host_chain": host_ch,
                "dimer_mate": dimer_mate,
                "partner_chain": partner_ch,
                "atoms": la,
                "occs": loccs,
            }
    else:
        if len(poly_chains) == 2:
            assembly_source = f"Reconstructed_Cryst_2Fold_Tetramer (RCSB_Asm1_was_{deposited_oligomer})"
        asu_poly = [ch for ch in model if any(r.entity_type == gemmi.EntityType.Polymer for r in ch)]
        asu_parsed = {ch.name: extract_polymer_atoms(ch) for ch in asu_poly}
        asu_atoms = {k: v[0] for k, v in asu_parsed.items()}
        asu_aalts = {k: v[1] for k, v in asu_parsed.items()}
        ser117_a = next(xyz for rn, sid, an, el, xyz in asu_atoms["A"] if sid == 117 and an == "CA")
        ser117_b = next(xyz for rn, sid, an, el, xyz in asu_atoms["B"] if sid == 117 and an == "CA")
        ca_a = [xyz for rn, sid, an, el, xyz in asu_atoms["A"] if an == "CA"]
        ca_b = [xyz for rn, sid, an, el, xyz in asu_atoms["B"] if an == "CA"]

        sg = st.find_spacegroup()
        best_op = None
        for op in sg.operations():
            if op.triplet() == "x,y,z":
                continue
            for tx in (-2, -1, 0, 1, 2):
                for ty in (-2, -1, 0, 1, 2):
                    for tz in (-2, -1, 0, 1, 2):
                        p_new_a = transform_xyz(st, op, (tx, ty, tz), ser117_a)
                        p_new_b = transform_xyz(st, op, (tx, ty, tz), ser117_b)
                        d_aa = dist3(p_new_a, ser117_a)
                        d_bb = dist3(p_new_b, ser117_b)
                        if 6.5 <= d_aa <= 12.5 and 6.5 <= d_bb <= 12.5:
                            ca_a_new = [transform_xyz(st, op, (tx, ty, tz), p) for p in ca_a]
                            ca_b_new = [transform_xyz(st, op, (tx, ty, tz), p) for p in ca_b]
                            min_ca = min(
                                dist3(p1, p2)
                                for p1 in (ca_a + ca_b)
                                for p2 in (ca_a_new + ca_b_new)
                            )
                            if min_ca >= 4.0:
                                best_op = (op, (tx, ty, tz), d_aa, min_ca)
                                break
                    if best_op:
                        break
                if best_op:
                    break
            if best_op:
                break
        assert best_op is not None, f"Failed to find valid crystallographic 2-fold tetramer for {cif_path.name}"
        op, shift, d_aa, min_ca = best_op
        applied_symop = f"{op.triplet()} shift={shift}"

        chains_dict["A1"] = asu_atoms["A"]
        chains_dict["B1"] = asu_atoms["B"]
        chains_dict["A2"] = [(rn, sid, an, el, transform_xyz(st, op, shift, xyz)) for rn, sid, an, el, xyz in asu_atoms["A"]]
        chains_dict["B2"] = [(rn, sid, an, el, transform_xyz(st, op, shift, xyz)) for rn, sid, an, el, xyz in asu_atoms["B"]]
        anchor_altlocs_dict["A1"] = asu_aalts["A"]
        anchor_altlocs_dict["B1"] = asu_aalts["B"]
        anchor_altlocs_dict["A2"] = {
            k: [(alt, occ, transform_xyz(st, op, shift, xyz)) for alt, occ, xyz in v]
            for k, v in asu_aalts["A"].items()
        }
        anchor_altlocs_dict["B2"] = {
            k: [(alt, occ, transform_xyz(st, op, shift, xyz)) for alt, occ, xyz in v]
            for k, v in asu_aalts["B"].items()
        }

        for ch in model:
            la, loccs = extract_ligand_atoms(ch, comp_id)
            if la:
                host_ch = f"{ch.name}1"
                dimer_mate = "B1" if ch.name == "A" else "A1"
                partner_ch = f"{ch.name}2"
                ligands_dict[f"Site_{ch.name}"] = {
                    "host_chain": host_ch,
                    "dimer_mate": dimer_mate,
                    "partner_chain": partner_ch,
                    "atoms": la,
                    "occs": loccs,
                }

    assert len(chains_dict) == 4, f"Expected 4 chains, got {len(chains_dict)}"
    cnames = sorted(chains_dict.keys())
    a_chains = [c for c in cnames if c.startswith("A")]
    b_chains = [c for c in cnames if c.startswith("B")]
    assert len(a_chains) == 2 and len(b_chains) == 2
    ser_a0 = next(xyz for rn, sid, an, el, xyz in chains_dict[a_chains[0]] if sid == 117 and an == "CA")
    ser_a1 = next(xyz for rn, sid, an, el, xyz in chains_dict[a_chains[1]] if sid == 117 and an == "CA")
    ser_b0 = next(xyz for rn, sid, an, el, xyz in chains_dict[b_chains[0]] if sid == 117 and an == "CA")
    ser_b1 = next(xyz for rn, sid, an, el, xyz in chains_dict[b_chains[1]] if sid == 117 and an == "CA")
    ser117_aa_ca = dist3(ser_a0, ser_a1)
    ser117_bb_ca = dist3(ser_b0, ser_b1)
    assert 6.5 <= ser117_aa_ca <= 12.5 and 6.5 <= ser117_bb_ca <= 12.5

    site_a = ligands_dict["Site_A"]
    dimer1 = [site_a["host_chain"], site_a["dimer_mate"]]
    dimer2 = [c for c in cnames if c not in dimer1]
    ca_d1 = [xyz for c in dimer1 for rn, sid, an, el, xyz in chains_dict[c] if an == "CA"]
    ca_d2 = [xyz for c in dimer2 for rn, sid, an, el, xyz in chains_dict[c] if an == "CA"]
    min_dimer_dimer_ca = min(dist3(p1, p2) for p1 in ca_d1 for p2 in ca_d2)
    assert min_dimer_dimer_ca >= 4.0

    res_id_map = {sid: rn for rn, sid, an, el, xyz in chains_dict[a_chains[0]] if an == "CA"}

    return {
        "chains": chains_dict,
        "anchor_altlocs": anchor_altlocs_dict,
        "ligands": ligands_dict,
        "spacegroup": st.spacegroup_hm,
        "deposited_oligomer": deposited_oligomer,
        "assembly_source": assembly_source,
        "applied_symop": applied_symop,
        "ser117_aa_ca": round(ser117_aa_ca, 3),
        "ser117_bb_ca": round(ser117_bb_ca, 3),
        "min_dimer_dimer_ca": round(min_dimer_dimer_ca, 3),
        "res_68": res_id_map.get(68, "?"),
        "res_111": res_id_map.get(111, "?"),
        "res_122": res_id_map.get(122, "?"),
    }


def compute_site_sasa(lig_atoms, prot_monomer, prot_dimer, prot_tetramer):
    """Run 160-point Shrake-Rupley SASA across 4 coordinate-ablation states."""
    lig_pool = [(xyz, VDW.get(el, 1.70) + PROBE) for _, el, xyz in lig_atoms]
    mono_pool = lig_pool + [(xyz, VDW.get(el, 1.70) + PROBE) for _, _, _, el, xyz in prot_monomer]
    dim_pool = lig_pool + [(xyz, VDW.get(el, 1.70) + PROBE) for _, _, _, el, xyz in prot_dimer]
    tet_pool = lig_pool + [(xyz, VDW.get(el, 1.70) + PROBE) for _, _, _, el, xyz in prot_tetramer]

    per_atom = []
    for i, (aname, el, xyz) in enumerate(lig_atoms):
        s_iso = sasa_atom(xyz, el, lig_pool, skip=i)
        s_mon = sasa_atom(xyz, el, mono_pool, skip=i)
        s_dim = sasa_atom(xyz, el, dim_pool, skip=i)
        s_tet = sasa_atom(xyz, el, tet_pool, skip=i)
        per_atom.append(
            {
                "atom_id": aname,
                "element": el,
                "x": round(xyz[0], 3),
                "y": round(xyz[1], 3),
                "z": round(xyz[2], 3),
                "sasa_isolated_A2": round(s_iso, 3),
                "sasa_monomer_A2": round(s_mon, 3),
                "sasa_dimer_A2": round(s_dim, 3),
                "sasa_tetramer_A2": round(s_tet, 3),
                "delta_tet_vs_dim_A2": round(s_dim - s_tet, 3),
                "rel_exposed_tet_pct": round(100.0 * s_tet / s_iso, 2) if s_iso > 0 else 0.0,
            }
        )
    return per_atom


def main():
    summary_rows = []
    atom_rows = []
    pocket_rows = []

    for spec in PDB_SPECS:
        pid = spec["pdb_id"]
        comp = spec["comp_id"]
        cif_path = download_if_missing(f"https://files.rcsb.org/download/{pid}.cif", CACHE_DIR / f"{pid}.cif")
        meta = fetch_rcsb_meta(pid)
        rel_date = (meta.get("rcsb_accession_info", {}).get("initial_release_date") or "")[:10]
        res_a = meta.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0]
        cit = meta.get("rcsb_primary_citation", {})
        journal = cit.get("rcsb_journal_abbrev") or "To be published"
        year = cit.get("year") or ""
        first_author = (cit.get("rcsb_authors") or [""])[0]

        tet = build_biological_homotetramer(cif_path, comp)
        chains = tet["chains"]
        aalts = tet["anchor_altlocs"]

        for site_name in sorted(tet["ligands"].keys()):
            sinfo = tet["ligands"][site_name]
            host = sinfo["host_chain"]
            dmate = sinfo["dimer_mate"]
            partner = sinfo["partner_chain"]
            lig_atoms = sinfo["atoms"]
            lig_occs = sinfo["occs"]
            occ_str = f"{min(lig_occs):.2f}" if min(lig_occs) == max(lig_occs) else f"{min(lig_occs):.2f}-{max(lig_occs):.2f}"

            prot_monomer = chains[host]
            prot_dimer = chains[host] + chains[dmate]
            prot_tetramer = [a for c in sorted(chains.keys()) for a in chains[c]]

            per_atom = compute_site_sasa(lig_atoms, prot_monomer, prot_dimer, prot_tetramer)
            tot_iso = sum(a["sasa_isolated_A2"] for a in per_atom)
            tot_mon = sum(a["sasa_monomer_A2"] for a in per_atom)
            tot_dim = sum(a["sasa_dimer_A2"] for a in per_atom)
            tot_tet = sum(a["sasa_tetramer_A2"] for a in per_atom)

            buried_mon_pct = 100.0 * (1.0 - tot_mon / tot_iso) if tot_iso else 0.0
            buried_dim_pct = 100.0 * (1.0 - tot_dim / tot_iso) if tot_iso else 0.0
            buried_tet_pct = 100.0 * (1.0 - tot_tet / tot_iso) if tot_iso else 0.0
            delta_sasa_tet_vs_dim = tot_dim - tot_tet
            delta_burial_tet_vs_dim_pp = buried_tet_pct - buried_dim_pct

            ranked = sorted(per_atom, key=lambda x: x["sasa_tetramer_A2"], reverse=True)
            top_exit = ranked[:5]
            top_exit_str = "; ".join(f"{a['atom_id']}({a['element']}:{a['sasa_tetramer_A2']:.1f}A2)" for a in top_exit)

            def min_dist_to_res(chain_name: str, res_num: int, specific_atom: str | None = None, polar_only: bool = False):
                pts = [
                    (an, xyz)
                    for rn, sid, an, el, xyz in chains[chain_name]
                    if sid == res_num and (specific_atom is None or an == specific_atom)
                ]
                if not pts:
                    return None, "", "", ""
                best = None
                for la_name, la_el, lxyz in lig_atoms:
                    if polar_only and la_el not in POLAR_ELEMENTS:
                        continue
                    for pa_name, pxyz in pts:
                        d = dist3(lxyz, pxyz)
                        if best is None or d < best[0]:
                            best = (d, la_name, la_el, pa_name)
                return best if best is not None else (None, "", "", "")

            # Primary (highest-occupancy altloc) all-heavy vs polar N/O distances to Ser117 OG & Lys15 NZ
            ser_h_all, ser_h_all_a, ser_h_all_el, _ = min_dist_to_res(host, 117, "OG", polar_only=False)
            ser_p_all, ser_p_all_a, ser_p_all_el, _ = min_dist_to_res(partner, 117, "OG", polar_only=False)
            ser_h_pol, ser_h_pol_a, ser_h_pol_el, _ = min_dist_to_res(host, 117, "OG", polar_only=True)
            ser_p_pol, ser_p_pol_a, ser_p_pol_el, _ = min_dist_to_res(partner, 117, "OG", polar_only=True)

            # Evaluate ALL crystallographic Ser117 OG altlocs on host & partner for complete altloc audit
            def best_across_altlocs(ch_name: str, res_num: int, atom_nm: str, polar_only: bool) -> tuple[float | None, str]:
                al = aalts.get(ch_name, {}).get((res_num, atom_nm), [])
                if not al:
                    return None, ""
                best_d = None
                summaries = []
                for alt_id, occ, pxyz in al:
                    cand = [
                        (dist3(lxyz, pxyz), la_name, la_el)
                        for la_name, la_el, lxyz in lig_atoms
                        if (not polar_only) or (la_el in POLAR_ELEMENTS)
                    ]
                    if cand:
                        d_min, an, el = min(cand)
                        summaries.append(f"{alt_id}({occ:.2f}):{d_min:.2f}A[{an}]")
                        if best_d is None or d_min < best_d:
                            best_d = d_min
                return best_d, ";".join(summaries)

            ser_h_alt_pol_min, ser_h_alt_desc = best_across_altlocs(host, 117, "OG", polar_only=True)
            ser_p_alt_pol_min, ser_p_alt_desc = best_across_altlocs(partner, 117, "OG", polar_only=True)

            # Classify Ser117 polar H-bond regime strictly on N/O heteroatom H-bond cutoff <= 3.50 A
            h_hb = ser_h_pol is not None and ser_h_pol <= 3.50
            p_hb = ser_p_pol is not None and ser_p_pol <= 3.50
            if h_hb and p_hb:
                ser_regime = "Bilateral_Polar_HBond"
            elif h_hb or p_hb:
                ser_regime = "Unilateral_Polar_HBond"
            else:
                ser_regime = "NonPolar_Halogen_Contact_Only"

            lys_h_all, lys_h_all_a, lys_h_all_el, _ = min_dist_to_res(host, 15, "NZ", polar_only=False)
            lys_p_all, lys_p_all_a, lys_p_all_el, _ = min_dist_to_res(partner, 15, "NZ", polar_only=False)
            lys_h_pol, lys_h_pol_a, lys_h_pol_el, _ = min_dist_to_res(host, 15, "NZ", polar_only=True)
            lys_p_pol, lys_p_pol_a, lys_p_pol_el, _ = min_dist_to_res(partner, 15, "NZ", polar_only=True)

            thr119_host_min, _, _, _ = min_dist_to_res(host, 119, None)
            thr119_part_min, _, _, _ = min_dist_to_res(partner, 119, None)
            ala108_min = min(
                d for c in sorted(chains.keys()) for d, _, _, _ in [min_dist_to_res(c, 108, None)] if d is not None
            )
            leu110_min = min(
                d for c in sorted(chains.keys()) for d, _, _, _ in [min_dist_to_res(c, 110, None)] if d is not None
            )

            for a in per_atom:
                d_ser = min(
                    dist3((a["x"], a["y"], a["z"]), xyz)
                    for c in (host, partner)
                    for rn, sid, an, el, xyz in chains[c]
                    if sid == 117 and an == "OG"
                )
                d_lys = min(
                    dist3((a["x"], a["y"], a["z"]), xyz)
                    for c in (host, partner)
                    for rn, sid, an, el, xyz in chains[c]
                    if sid == 15 and an == "NZ"
                )
                atom_rows.append(
                    {
                        "pdb_id": pid,
                        "comp_id": comp,
                        "site": site_name,
                        "variant_mature": spec["variant_mature"],
                        "atom_id": a["atom_id"],
                        "element": a["element"],
                        "sasa_isolated_A2": a["sasa_isolated_A2"],
                        "sasa_monomer_A2": a["sasa_monomer_A2"],
                        "sasa_dimer_A2": a["sasa_dimer_A2"],
                        "sasa_tetramer_A2": a["sasa_tetramer_A2"],
                        "delta_tet_vs_dim_A2": a["delta_tet_vs_dim_A2"],
                        "rel_exposed_tet_pct": a["rel_exposed_tet_pct"],
                        "dist_to_Ser117_OG_A": round(d_ser, 3),
                        "dist_to_Lys15_NZ_A": round(d_lys, 3),
                        "is_top3_exit_vector": a["atom_id"] in {x["atom_id"] for x in ranked[:3]},
                    }
                )

            for res_num, mature_lbl, hgvs_lbl, role, spec_atom in KEY_RESIDUES:
                for subunit_role, cname in [("Host", host), ("Partner_2Fold", partner)]:
                    d_any, lig_a_any, lig_el_any, prot_a_any = min_dist_to_res(cname, res_num, None, polar_only=False)
                    d_spec_all, lig_a_spec_all, lig_el_spec_all, _ = (
                        min_dist_to_res(cname, res_num, spec_atom, polar_only=False) if spec_atom else (None, "", "", "")
                    )
                    d_spec_pol, lig_a_spec_pol, lig_el_spec_pol, _ = (
                        min_dist_to_res(cname, res_num, spec_atom, polar_only=True) if spec_atom else (None, "", "", "")
                    )
                    res_actual = next(
                        (rn for rn, sid, an, el, xyz in chains[cname] if sid == res_num), "?"
                    )
                    pocket_rows.append(
                        {
                            "pdb_id": pid,
                            "comp_id": comp,
                            "site": site_name,
                            "variant_mature": spec["variant_mature"],
                            "subunit_role": subunit_role,
                            "chain_id": cname,
                            "mature_pos": res_num,
                            "preprotein_hgvs_pos": res_num + 20,
                            "wt_mature_label": mature_lbl,
                            "wt_hgvs_label": hgvs_lbl,
                            "observed_resname": res_actual,
                            "functional_role": role,
                            "min_heavy_dist_A": round(d_any, 3) if d_any is not None else "",
                            "closest_lig_atom": f"{lig_a_any}({lig_el_any})" if lig_a_any else "",
                            "closest_prot_atom": prot_a_any,
                            "anchor_atom": spec_atom or "",
                            "anchor_allheavy_dist_A": round(d_spec_all, 3) if d_spec_all is not None else "",
                            "anchor_allheavy_lig_atom": f"{lig_a_spec_all}({lig_el_spec_all})" if lig_a_spec_all else "",
                            "anchor_polar_NO_dist_A": round(d_spec_pol, 3) if d_spec_pol is not None else "",
                            "anchor_polar_NO_lig_atom": f"{lig_a_spec_pol}({lig_el_spec_pol})" if lig_a_spec_pol else "",
                            "contact_lt_4A": (d_any is not None and d_any <= 4.0),
                        }
                    )

            summary_rows.append(
                {
                    "pdb_id": pid,
                    "release_date": rel_date,
                    "resolution_A": res_a,
                    "comp_id": comp,
                    "ligand_name": spec["ligand_name"],
                    "class_tag": spec["class_tag"],
                    "variant_mature": spec["variant_mature"],
                    "variant_hgvs": spec["variant_hgvs"],
                    "verified_res_68_111_122": f"{tet['res_68']}/{tet['res_111']}/{tet['res_122']}",
                    "site": site_name,
                    "host_chain": host,
                    "partner_chain": partner,
                    "n_lig_heavy_atoms": len(lig_atoms),
                    "lig_occupancy": occ_str,
                    "spacegroup": tet["spacegroup"],
                    "deposited_asm1_oligomer": tet["deposited_oligomer"],
                    "assembly_source": tet["assembly_source"],
                    "applied_symop": tet["applied_symop"],
                    "ser117_AA_CA_A": tet["ser117_aa_ca"],
                    "min_dimer_dimer_CA_A": tet["min_dimer_dimer_ca"],
                    "sasa_isolated_A2": round(tot_iso, 2),
                    "sasa_monomer_A2": round(tot_mon, 2),
                    "sasa_dimer_A2": round(tot_dim, 2),
                    "sasa_tetramer_A2": round(tot_tet, 2),
                    "buried_monomer_pct": round(buried_mon_pct, 2),
                    "buried_dimer_pct": round(buried_dim_pct, 2),
                    "buried_tetramer_pct": round(buried_tet_pct, 2),
                    "delta_sasa_tet_vs_dim_A2": round(delta_sasa_tet_vs_dim, 2),
                    "delta_burial_tet_vs_dim_pp": round(delta_burial_tet_vs_dim_pp, 2),
                    "dist_Ser117_host_polar_NO_A": round(ser_h_pol, 3) if ser_h_pol is not None else "",
                    "dist_Ser117_partner_polar_NO_A": round(ser_p_pol, 3) if ser_p_pol is not None else "",
                    "Ser117_polar_NO_atoms": f"{ser_h_pol_a}({ser_h_pol_el})/{ser_p_pol_a}({ser_p_pol_el})",
                    "Ser117_polar_hbond_regime": ser_regime,
                    "dist_Ser117_host_allheavy_A": round(ser_h_all, 3) if ser_h_all is not None else "",
                    "dist_Ser117_partner_allheavy_A": round(ser_p_all, 3) if ser_p_all is not None else "",
                    "Ser117_allheavy_atoms": f"{ser_h_all_a}({ser_h_all_el})/{ser_p_all_a}({ser_p_all_el})",
                    "Ser117_all_altlocs_polar_audit": f"H[{ser_h_alt_desc}] | P[{ser_p_alt_desc}]",
                    "dist_Lys15_host_polar_NO_A": round(lys_h_pol, 3) if lys_h_pol is not None else "",
                    "dist_Lys15_partner_polar_NO_A": round(lys_p_pol, 3) if lys_p_pol is not None else "",
                    "Lys15_polar_NO_atoms": f"{lys_h_pol_a}({lys_h_pol_el})/{lys_p_pol_a}({lys_p_pol_el})",
                    "dist_Lys15_host_allheavy_A": round(lys_h_all, 3) if lys_h_all is not None else "",
                    "dist_Lys15_partner_allheavy_A": round(lys_p_all, 3) if lys_p_all is not None else "",
                    "Lys15_allheavy_atoms": f"{lys_h_all_a}({lys_h_all_el})/{lys_p_all_a}({lys_p_all_el})",
                    "dist_Thr119_min_A": round(min(thr119_host_min, thr119_part_min), 3),
                    "dist_Ala108_min_A": round(ala108_min, 3),
                    "dist_Leu110_min_A": round(leu110_min, 3),
                    "top_exit_atom_id": top_exit[0]["atom_id"],
                    "top_exit_atom_sasa_A2": top_exit[0]["sasa_tetramer_A2"],
                    "top5_exit_atoms": top_exit_str,
                    "citation_first_author": first_author,
                    "citation_journal_year": f"{journal} {year}".strip(),
                }
            )
            print(
                f"{pid} {site_name:6s} ({comp:5s}, {spec['variant_mature']:5s}, occ={occ_str}) | "
                f"Tet={buried_tet_pct:5.1f}% (+{delta_burial_tet_vs_dim_pp:4.1f} pp / {delta_sasa_tet_vs_dim:5.1f}A2) | "
                f"Ser117_polar={ser_h_pol:.2f}/{ser_p_pol:.2f}A [{ser_regime}] (allHeavy={ser_h_all:.2f}/{ser_p_all:.2f}A {ser_h_all_a}/{ser_p_all_a}) | "
                f"Lys15_all={lys_h_all:.2f}/{lys_p_all:.2f}A (pol={lys_h_pol:.2f}/{lys_p_pol:.2f}A)"
            )

    for path, rows in [
        (BASE_DIR / "ttr_pdb_sasa_summary.csv", summary_rows),
        (BASE_DIR / "ttr_pdb_atom_sasa.csv", atom_rows),
        (BASE_DIR / "ttr_pdb_pocket_residues.csv", pocket_rows),
    ]:
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {path.name} ({len(rows)} rows)")


if __name__ == "__main__":
    main()

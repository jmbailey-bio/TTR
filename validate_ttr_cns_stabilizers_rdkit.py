"""Live RCSB CCD SMILES retrieval, RDKit physicochemical profiling, 2010 Wager CNS MPO v1 (0-6) scoring, and programmatic exit-vector + buried-core graph verification for 6 crystallographic TTR benchmarks and 6 achiral SASA-anchored neutral stabilizers."""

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

from rdkit import Chem
from rdkit.Chem import Descriptors, FilterCatalog, Lipinski, QED, rdFMCS, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "ccd"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

PYRAZOLE_PHARMACOPHORE_SMARTS = Chem.MolFromSmarts("Cc1[nH]nc(C)c1")
# Strict intact buried-core SMARTS: 3,5-dimethyl-1H-pyrazol-4-yl linked to an UNSUBSTITUTED piperidin-1,4-diyl
# (proving zero buried piperidine ring perturbation or stereocenters)
INTACT_BURIED_PYRAZOLE_PIPERIDINE_SMARTS = Chem.MolFromSmarts("Cc1[nH]nc(C)c1[N;R1;H0]2[CH2;R1][CH2;R1][CH1;R1]([CH2;R1][CH2;R1]2)a")
CARBOXYLIC_ACID_SMARTS = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
ARYL_PIPERIDINE_N_SMARTS = Chem.MolFromSmarts("[NX3;R](-[CX4;R])(-[CX4;R])-c")
ALIPHATIC_TERT_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H0;!$(NC=O);!$(Nc)](-[CX4])(-[CX4])-[CX4]")


def fetch_ccd_smiles(ccd_id: str) -> dict:
    """Fetch official RCSB CCD canonical SMILES and metadata live from data.rcsb.org."""
    p = CACHE_DIR / f"{ccd_id}.json"
    if not p.exists():
        req = urllib.request.Request(
            f"https://data.rcsb.org/rest/v1/core/chemcomp/{ccd_id}",
            headers={"User-Agent": "jmbailey-bio-ttr/2.0"},
        )
        with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as r:
            p.write_bytes(r.read())
    data = json.loads(p.read_text(encoding="utf-8"))
    descs = data.get("pdbx_chem_comp_descriptor", [])
    smi = None
    src = ""
    for pref_type in ("SMILES_CANONICAL", "SMILES"):
        for d in descs:
            if d.get("type") == pref_type and d.get("descriptor"):
                smi = d["descriptor"]
                src = f"{d.get('program', '')}:{pref_type}"
                break
        if smi:
            break
    assert smi is not None, f"No SMILES found in RCSB CCD for {ccd_id}"
    return {
        "ccd_id": ccd_id,
        "name": data.get("chem_comp", {}).get("name", ""),
        "smiles": smi,
        "smiles_source": src,
    }


def estimate_pka_and_logd74(mol: Chem.Mol, clogp: float) -> tuple[float, float, str, str]:
    """Deterministic functional-group ionization model for 2010 Wager CNS MPO v1 cLogD7.4 and most-basic pKa.

    In-silico physicochemical estimate (NOT measured pKa, LogD, or BBB permeability):
      - Carboxylic acid (-COOH): acidic pKa = 4.0; ionized at pH 7.4 (delta LogD capped at 3.20; 3.50 for zwitterionic diacid).
      - Aliphatic tertiary amine (9RY5 central linker): basic pKa = 8.6 (cationic at pH 7.4).
      - N-Aryl piperidine (4-(piperidin-1-yl)-3,5-dimethylpyrazole N8): nominal conjugate estimate pKa ~ 5.6;
        CAVEAT: steric twist induced by the two ortho-methyl substituents on 3,5-dimethylpyrazole can partially
        decouple N8 lone-pair conjugation and shift true experimental basicity upward (~6.5-7.5), which still
        remains below the Wager CNS MPO v1 pKa > 8.0 penalty ramp (T_pKa = 1.0) but warrants experimental pKa measurement.
      - Pyridine N (2-methoxy / 2,4-dimethoxy / 6-cyano): weakly basic pKa <= 3.5.
      - 3,5-Dimethylpyrazole ring N: weakly basic pKa ~ 4.1.
    """
    n_acid = len(mol.GetSubstructMatches(CARBOXYLIC_ACID_SMARTS))
    n_aliph_amine = len(mol.GetSubstructMatches(ALIPHATIC_TERT_AMINE_SMARTS))
    n_aryl_pip = len(mol.GetSubstructMatches(ARYL_PIPERIDINE_N_SMARTS))

    if n_aliph_amine > 0:
        basic_pka = 8.6
    elif n_aryl_pip > 0:
        basic_pka = 5.6
    elif mol.HasSubstructMatch(PYRAZOLE_PHARMACOPHORE_SMARTS):
        basic_pka = 4.1
    else:
        basic_pka = 2.0

    if n_acid >= 2 and n_aliph_amine >= 1:
        ion_state = "Zwitterionic_Diacid (net -1 at pH 7.4)"
        delta = 3.50
        formula = "LogD7.4 = cLogP - 3.50 (2x -COOH pKa~4.0, 1x tert-amine pKa~8.6)"
    elif n_acid >= 1:
        ion_state = "Anionic_Carboxylate (-1 at pH 7.4)"
        pka_acid = 4.0
        delta = min(3.20, math.log10(1.0 + 10.0 ** (7.4 - pka_acid)))
        formula = f"LogD7.4 = cLogP - min(3.20, log10(1+10^(7.4-{pka_acid})))"
    elif n_aliph_amine >= 1:
        ion_state = "Cationic_Amine (+1 at pH 7.4)"
        delta = math.log10(1.0 + 10.0 ** (basic_pka - 7.4))
        formula = f"LogD7.4 = cLogP - log10(1+10^({basic_pka}-7.4))"
    else:
        ion_state = "Neutral (pH 7.4)"
        delta = math.log10(1.0 + 10.0 ** (basic_pka - 7.4))
        formula = f"LogD7.4 = cLogP - log10(1+10^({basic_pka}-7.4)); ortho-dimethyl N8 steric-twist pKa caveat (est. 5.6-7.5)"

    clogd74 = clogp - delta
    return round(basic_pka, 2), round(clogd74, 2), ion_state, formula


def ramp_down(val: float, low_opt: float, high_zero: float) -> float:
    if val <= low_opt:
        return 1.0
    if val >= high_zero:
        return 0.0
    return (high_zero - val) / (high_zero - low_opt)


def tpsa_desirability(tpsa: float) -> float:
    """2010 Wager CNS MPO v1 (ACS Chem Neurosci 2010, PMID:22778837) hump-shaped TPSA desirability:
    0 at <=20 A2, linear up to 1.0 at 40 A2, 1.0 across [40, 90] A2, linear down to 0 at >=120 A2."""
    if tpsa <= 20.0 or tpsa >= 120.0:
        return 0.0
    if 40.0 <= tpsa <= 90.0:
        return 1.0
    if tpsa < 40.0:
        return (tpsa - 20.0) / 20.0
    return (120.0 - tpsa) / 30.0


def wager_cns_mpo_v1(clogp: float, clogd74: float, mw: float, tpsa: float, hbd: int, basic_pka: float) -> tuple[float, dict]:
    """Exact 6-component 2010 Wager CNS MPO v1 desirability score (0.0 to 6.0; PMID:22778837).
    Note: Distinct from 2016 CNS MPO v2 (PMID:26991242), which re-weighted HBD and dropped cLogP."""
    t_clogp = ramp_down(clogp, 3.0, 5.0)
    t_clogd = ramp_down(clogd74, 2.0, 4.0)
    t_mw = ramp_down(mw, 360.0, 500.0)
    t_tpsa = tpsa_desirability(tpsa)
    t_hbd = ramp_down(float(hbd), 0.5, 3.5)
    t_pka = ramp_down(basic_pka, 8.0, 10.0)
    total = t_clogp + t_clogd + t_mw + t_tpsa + t_hbd + t_pka
    return round(total, 3), {
        "T_cLogP": round(t_clogp, 3),
        "T_cLogD": round(t_clogd, 3),
        "T_MW": round(t_mw, 3),
        "T_TPSA": round(t_tpsa, 3),
        "T_HBD": round(t_hbd, 3),
        "T_pKa": round(t_pka, 3),
    }


def load_verified_exit_atoms() -> tuple[dict[tuple[str, str, str], dict], dict[tuple[str, str], int]]:
    """Load exact SASA-verified heavy-atom metrics and buried-core heavy-atom counts directly from ttr_pdb_atom_sasa.csv."""
    sasa_csv = BASE_DIR / "ttr_pdb_atom_sasa.csv"
    assert sasa_csv.exists(), "Run pdb_ttr_structure_sasa.py before validate_ttr_cns_stabilizers_rdkit.py"
    lookup = {}
    buried_counts: dict[tuple[str, str], int] = {}
    with open(sasa_csv, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["site"] == "Site_A":
                s_tet = float(row["sasa_tetramer_A2"])
                lookup[(row["pdb_id"], row["comp_id"], row["atom_id"])] = {
                    "sasa_tet_A2": s_tet,
                    "rel_exposed_pct": float(row["rel_exposed_tet_pct"]),
                    "d_lys15_A": float(row["dist_to_Lys15_NZ_A"]),
                    "d_ser117_A": float(row["dist_to_Ser117_OG_A"]),
                }
                if s_tet < 5.0:
                    key = (row["pdb_id"], row["comp_id"])
                    buried_counts[key] = buried_counts.get(key, 0) + 1
    return lookup, buried_counts


def main():
    exit_lookup, buried_counts = load_verified_exit_atoms()

    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    benchmarks = [
        ("Tafamidis (3MI)", "Benchmark_Clinical_Acidic", "3TCT", "3MI", "OAA", "Clinical reference stabilizer (anionic; BCRP inhibitor; ~125 nM human CSF at 20 mg QD per PMID:36691999)"),
        ("Acoramidis / AG10 (16V)", "Benchmark_Clinical_Acidic", "4HIQ", "16V", "OAD", "Clinical reference stabilizer (anionic; BCRP/OAT1 substrate; CYP2C9 inhibitor; non-BCRP inhibitor)"),
        ("Bivalent Diacid (A1JKR)", "Benchmark_2026_Bivalent", "9RY5", "A1JKR", "O09", "Jul 2026 UCL bivalent diacid spanning both T4 channels (MW 668.6, TPSA 140.6, in silico MPO 0.74)"),
        ("Pfizer 37DK (A1DMZ)", "Benchmark_2026_CNS_Neutral", "37DK", "A1DMZ", "C16", "Oct 2026 J Med Chem neutral phenyl-piperidine pyrazole hit (in silico MPO 4.52)"),
        ("Pfizer 37DN (A1DM0)", "Benchmark_2026_CNS_Neutral", "37DN", "A1DM0", "C17", "Oct 2026 J Med Chem neutral 2-methoxypyridine-piperidine pyrazole (in silico MPO 5.43)"),
        ("Pfizer 37EF (A1DM6)", "Benchmark_2026_CNS_Neutral", "37EF", "A1DM6", "C17", "Oct 2026 J Med Chem neutral 2,4-dimethoxypyridine-piperidine pyrazole (in silico MPO 5.43)"),
    ]

    # Six achiral, zero-alert, strictly solvent-exposed (SASA >= 9.0 A2) exit-vector-anchored neutral analogs
    # Each preserves 100% of the buried 3,5-dimethylpyrazole + unsubstituted piperidine + parent aryl/pyridine core
    designed = [
        {
            "compound_id": "TTR-CNS-1",
            "category": "Designed_CNS_Analog",
            "parent_pdb": "37EF",
            "parent_ccd": "A1DM6",
            "exit_atom_id": "C17",
            "expected_parent_core_smarts": "COc1ccnc(OC)c1C2CCN(CC2)c3c(C)[nH]nc3C",
            "smiles": "COc1cc(C#N)nc(OC)c1C2CCN(CC2)c3c(C)[nH]nc3C",
            "design_rationale": "6-Cyano cap directly at 37EF top exit-vector pyridine C17 (12.83 A2) to block C6 oxidation, lower cLogP (2.69), and project a neutral HBA toward outer-channel Lys15 (zero 2-halopyridine Brenk alert; in silico MPO 5.49)",
        },
        {
            "compound_id": "TTR-CNS-2",
            "category": "Designed_CNS_Analog",
            "parent_pdb": "37EF",
            "parent_ccd": "A1DM6",
            "exit_atom_id": "C21",
            "expected_parent_core_smarts": "COc1ccnc(O)c1C2CCN(CC2)c3c(C)[nH]nc3C",
            "smiles": "COc1ccnc(OC(F)F)c1C2CCN(CC2)c3c(C)[nH]nc3C",
            "design_rationale": "2-Difluoromethoxy bioisostere replacing 37EF solvent-exposed 2-methoxy methyl C21 (9.06 A2, 5.21 A to Lys15 NZ) to suppress O-demethylation (lipophilic matched pair to TTR-CNS-6; cLogP 3.42, in silico MPO 4.92)",
        },
        {
            "compound_id": "TTR-CNS-3",
            "category": "Designed_CNS_Analog",
            "parent_pdb": "37DN",
            "parent_ccd": "A1DM0",
            "exit_atom_id": "C17",
            "expected_parent_core_smarts": "COc1ncccc1C2CCN(CC2)c3c(C)[nH]nc3C",
            "smiles": "COc1nc(C#N)ccc1C2CCN(CC2)c3c(C)[nH]nc3C",
            "design_rationale": "6-Cyano cap directly at 37DN top exit-vector pyridine C17 (12.08 A2, 4.70 A to Lys15 NZ) adding a neutral H-bond acceptor toward outer-channel Lys15/water network (TPSA 77.8 A2, QED 0.943, in silico MPO 5.49)",
        },
        {
            "compound_id": "TTR-CNS-4",
            "category": "Designed_CNS_Analog",
            "parent_pdb": "37DN",
            "parent_ccd": "A1DM0",
            "exit_atom_id": "C21",
            "expected_parent_core_smarts": "Oc1ncccc1C2CCN(CC2)c3c(C)[nH]nc3C",
            "smiles": "Cc1[nH]nc(C)c1N2CCC(CC2)c3cccnc3OC4COC4",
            "design_rationale": "2-(Oxetan-3-yloxy) replacement of 37DN solvent-exposed 2-methoxy methyl C21 (12.08 A2) raising Fsp3 (0.56) and TPSA (63.3 A2) while blocking O-demethylation (achiral, HBD 1, peak in silico MPO 5.55)",
        },
        {
            "compound_id": "TTR-CNS-5",
            "category": "Designed_CNS_Analog",
            "parent_pdb": "37DK",
            "parent_ccd": "A1DMZ",
            "exit_atom_id": "C17",
            "expected_parent_core_smarts": "Cc1[nH]nc(C)c1N2CCC(CC2)c3ccccc3",
            "smiles": "CS(=O)(=O)c1ccc(cc1F)C2CCN(CC2)c3c(C)[nH]nc3C",
            "design_rationale": "3-Fluoro-4-methylsulfonyl neutral polar cap on 37DK unsubstituted phenyl ring (para-SO2Me directly attached at solvent-exposed C17 [10.57 A2]; meta-F projects onto symmetry-equivalent meta C16 [15.85 A2] / C18 [6.04 A2] rotamer pair), raising TPSA from 31.9 to 66.1 A2 (+0.84 MPO to 5.36)",
        },
        {
            "compound_id": "TTR-CNS-6",
            "category": "Designed_CNS_Analog",
            "parent_pdb": "37EF",
            "parent_ccd": "A1DM6",
            "exit_atom_id": "C21",
            "expected_parent_core_smarts": "COc1ccnc(O)c1C2CCN(CC2)c3c(C)[nH]nc3C",
            "smiles": "COc1ccnc(OC2COC2)c1C3CCN(CC3)c4c(C)[nH]nc4C",
            "design_rationale": "Achiral 2-(oxetan-3-yloxy) replacement strictly at 37EF solvent-exposed 2-methoxy methyl C21 (9.06 A2; zero buried-piperidine modification), retaining 4-methoxy HBP1 packing while lowering cLogP to 2.59 (MW 358.4 Da, TPSA 72.5 A2, Fsp3 0.58, HBD 1, in silico MPO 5.54)",
        },
    ]

    parent_mols: dict[str, Chem.Mol] = {}
    all_entries = []
    for cid_lbl, cat, pdb_id, ccd_id, exit_atom, rationale in benchmarks:
        ccd_info = fetch_ccd_smiles(ccd_id)
        pmol = Chem.MolFromSmiles(ccd_info["smiles"])
        assert pmol is not None
        parent_mols[ccd_id] = pmol
        all_entries.append(
            {
                "compound_id": cid_lbl,
                "category": cat,
                "parent_pdb": pdb_id,
                "parent_ccd": ccd_id,
                "exit_atom_id": exit_atom,
                "expected_parent_core_smarts": None,
                "smiles_raw": ccd_info["smiles"],
                "smiles_source": f"RCSB_CCD_{ccd_id} ({ccd_info['smiles_source']})",
                "design_rationale": rationale,
                "is_designed": False,
            }
        )
    for d in designed:
        all_entries.append(
            {
                "compound_id": d["compound_id"],
                "category": d["category"],
                "parent_pdb": d["parent_pdb"],
                "parent_ccd": d["parent_ccd"],
                "exit_atom_id": d["exit_atom_id"],
                "expected_parent_core_smarts": d["expected_parent_core_smarts"],
                "smiles_raw": d["smiles"],
                "smiles_source": "Rational_ExitVector_Design",
                "design_rationale": d["design_rationale"],
                "is_designed": True,
            }
        )

    out_rows = []
    for entry in all_entries:
        mol = Chem.MolFromSmiles(entry["smiles_raw"])
        assert mol is not None, f"Invalid SMILES for {entry['compound_id']}: {entry['smiles_raw']}"
        can_smi = Chem.MolToSmiles(mol, canonical=True)

        # Verify exit-vector atom exists in tracked SASA CSV and meets strict >= 9.0 A2 threshold
        ev_key = (entry["parent_pdb"], entry["parent_ccd"], entry["exit_atom_id"])
        assert ev_key in exit_lookup, f"Exit atom {ev_key} not found in ttr_pdb_atom_sasa.csv"
        ev_info = exit_lookup[ev_key]
        assert ev_info["sasa_tet_A2"] >= 9.0, f"Exit atom {ev_key} below 9.0 A2 threshold: {ev_info['sasa_tet_A2']}"

        has_pyrazole = mol.HasSubstructMatch(PYRAZOLE_PHARMACOPHORE_SMARTS)
        has_acid = mol.HasSubstructMatch(CARBOXYLIC_ACID_SMARTS)
        n_chiral = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
        parent_mol = parent_mols[entry["parent_ccd"]]
        mcs_atoms = parent_mol.GetNumHeavyAtoms()
        buried_core_ok = True

        if entry["is_designed"]:
            assert has_pyrazole, f"Designed analog {entry['compound_id']} lost 3,5-dimethylpyrazole pharmacophore!"
            assert not has_acid, f"Designed analog {entry['compound_id']} must be neutral (no carboxylic acid)!"
            assert n_chiral == 0, f"Designed analog {entry['compound_id']} has {n_chiral} chiral center(s); must be achiral!"
            # Programmatically verify ZERO buried-core perturbation (exact intact piperidine + pyrazole + parent aryl core)
            assert mol.HasSubstructMatch(INTACT_BURIED_PYRAZOLE_PIPERIDINE_SMARTS), (
                f"Designed analog {entry['compound_id']} altered buried pyrazole-piperidine core!"
            )
            core_q = Chem.MolFromSmarts(entry["expected_parent_core_smarts"])
            assert core_q is not None and mol.HasSubstructMatch(core_q), (
                f"Designed analog {entry['compound_id']} failed exact parent exit-vector core graph match!"
            )
            mcs = rdFMCS.FindMCS(
                [parent_mol, mol],
                ringMatchesRingOnly=True,
                completeRingsOnly=True,
                atomCompare=rdFMCS.AtomCompare.CompareElements,
                bondCompare=rdFMCS.BondCompare.CompareOrderExact,
            )
            mcs_atoms = mcs.numAtoms
            min_buried_expected = buried_counts[(entry["parent_pdb"], entry["parent_ccd"])]
            # For C21-replacement analogs, the single replaced methyl (1 atom) is solvent-exposed (SASA >= 9.0 A2),
            # so MCS must cover at least (parent_heavy - 1) atoms and exceed all buried atoms (< 5 A2).
            assert mcs_atoms >= parent_mol.GetNumHeavyAtoms() - 1 and mcs_atoms > min_buried_expected, (
                f"MCS mismatch for {entry['compound_id']}: mcs={mcs_atoms}, parent={parent_mol.GetNumHeavyAtoms()}, buried={min_buried_expected}"
            )

        mw = round(Descriptors.MolWt(mol), 2)
        clogp = round(Descriptors.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2)
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rotb = int(Lipinski.NumRotatableBonds(mol))
        fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol), 3)
        qed = round(QED.qed(mol), 3)
        basic_pka, clogd74, ion_state, logd_formula = estimate_pka_and_logd74(mol, clogp)
        mpo, mpo_parts = wager_cns_mpo_v1(clogp, clogd74, mw, tpsa, hbd, basic_pka)

        pains_hits = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
        brenk_hits = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]
        lipinski_pass = (mw <= 500 and clogp <= 5 and hbd <= 5 and hba <= 10)
        veber_pass = (rotb <= 10 and tpsa <= 140)

        if entry["is_designed"]:
            assert len(pains_hits) == 0, f"PAINS alert in {entry['compound_id']}: {pains_hits}"
            assert len(brenk_hits) == 0, f"Brenk alert in {entry['compound_id']}: {brenk_hits}"

        out_rows.append(
            {
                "compound_id": entry["compound_id"],
                "category": entry["category"],
                "parent_pdb": entry["parent_pdb"],
                "parent_ccd": entry["parent_ccd"],
                "verified_exit_atom_id": entry["exit_atom_id"],
                "exit_atom_tetramer_sasa_A2": round(ev_info["sasa_tet_A2"], 2),
                "exit_atom_dist_Lys15_A": round(ev_info["d_lys15_A"], 2),
                "smiles_canonical": can_smi,
                "smiles_source": entry["smiles_source"],
                "n_chiral_centers": n_chiral,
                "mcs_parent_heavy_atoms": f"{mcs_atoms}/{parent_mol.GetNumHeavyAtoms()}",
                "buried_core_intact": buried_core_ok,
                "retains_35dmpyrazole": has_pyrazole,
                "has_carboxylic_acid": has_acid,
                "anionic_bbb_exclusion_flag": has_acid,
                "ionization_pH74": ion_state,
                "mw_Da": mw,
                "clogp": clogp,
                "est_basic_pka": basic_pka,
                "est_clogd74": clogd74,
                "tpsa_A2": tpsa,
                "hbd": hbd,
                "hba": hba,
                "rot_bonds": rotb,
                "fsp3": fsp3,
                "qed": qed,
                "wager_cns_mpo_v1": mpo,
                "mpo_components": "; ".join(f"{k}={v}" for k, v in mpo_parts.items()),
                "lipinski_pass": lipinski_pass,
                "veber_pass": veber_pass,
                "pains_alerts": len(pains_hits),
                "brenk_alerts": len(brenk_hits),
                "brenk_details": "; ".join(brenk_hits),
                "logd74_model_note": f"2010 Wager CNS MPO v1 (PMID:22778837, 6-component); {logd_formula} (in-silico filter; NOT measured PK/potency/efflux)",
                "design_rationale": entry["design_rationale"],
            }
        )
        print(
            f"{entry['compound_id']:26s} | {entry['parent_pdb']}:{entry['exit_atom_id']}({ev_info['sasa_tet_A2']:4.1f}A2) | "
            f"chiral={n_chiral} MCS={mcs_atoms}/{parent_mol.GetNumHeavyAtoms()} | "
            f"MW={mw:6.1f} cLogP={clogp:4.2f} cLogD={clogd74:5.2f} TPSA={tpsa:5.1f} HBD={hbd} pKa={basic_pka:3.1f} "
            f"Fsp3={fsp3:.2f} QED={qed:.3f} | MPOv1={mpo:5.2f}/6 | PAINS={len(pains_hits)} Brenk={len(brenk_hits)}"
        )

    out_csv = BASE_DIR / "ttr_cns_stabilizer_candidates.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"Wrote {out_csv.name} ({len(out_rows)} compounds validated)")


if __name__ == "__main__":
    main()

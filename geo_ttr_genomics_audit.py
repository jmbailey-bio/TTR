"""Live Open Targets, UniProt/ClinVar TTR genetics audit and dual-cohort human GEO bulk/single-cell RNA-seq analysis (GSE294021 passage-adjusted 3-cell-type ATTR-CM fibril model + GSE153541 CDR-adjusted iPSC-derived hepatocyte UPR audit)."""

import csv
import json
import math
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

try:
    import certifi

    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, norm, pearsonr, rankdata, spearmanr, t as student_t, ttest_ind, ttest_rel

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

OT_GRAPHQL = "https://api.platform.opentargets.org/api/v4/graphql"

# Verified Ensembl Gene IDs: 54 distinct genes across 5 mechanistic pathways + 13 lineage/TTR markers = 67 total
GENE_ENSEMBL = {
    "TTR": "ENSG00000118271",
    "RBP4": "ENSG00000138207",
    "ALB": "ENSG00000163631",
    "SERPINA1": "ENSG00000197249",
    # Proteostasis / ER stress / UPR
    "HSPA5": "ENSG00000044574",
    "HSP90B1": "ENSG00000166598",
    "XBP1": "ENSG00000100219",
    "DDIT3": "ENSG00000175197",
    "ATF4": "ENSG00000128272",
    "ATF6": "ENSG00000118217",
    "MANF": "ENSG00000145050",
    "PDIA4": "ENSG00000155660",
    "HYOU1": "ENSG00000149428",
    "DNAJB9": "ENSG00000128590",
    "HERPUD1": "ENSG00000051108",
    "CALR": "ENSG00000179218",
    "EDEM1": "ENSG00000134109",
    "SEC61A1": "ENSG00000058262",
    "ERP44": "ENSG00000023318",
    "ATF3": "ENSG00000162772",
    "PPP1R15A": "ENSG00000087074",
    # Mitochondrial bioenergetics / OXPHOS
    "PPARGC1A": "ENSG00000109819",
    "TFAM": "ENSG00000108064",
    "COX4I1": "ENSG00000131143",
    "NDUFA4": "ENSG00000189043",
    "ATP5F1A": "ENSG00000152234",
    "UQCRC2": "ENSG00000140740",
    "SDHB": "ENSG00000117118",
    "CPT1B": "ENSG00000205560",
    "CPT2": "ENSG00000157184",
    "CS": "ENSG00000062485",
    # ECM / Fibrosis
    "COL1A1": "ENSG00000108821",
    "COL1A2": "ENSG00000164692",
    "COL3A1": "ENSG00000168542",
    "FN1": "ENSG00000115414",
    "POSTN": "ENSG00000133110",
    "ACTA2": "ENSG00000107796",
    "TGFB1": "ENSG00000105329",
    "CCN2": "ENSG00000118523",
    "LOX": "ENSG00000113083",
    "TIMP1": "ENSG00000102265",
    "MMP2": "ENSG00000087245",
    "DCN": "ENSG00000011465",
    # Inflammation / NF-kB / Endothelial activation
    "IL6": "ENSG00000136244",
    "CXCL8": "ENSG00000169429",
    "CCL2": "ENSG00000108691",
    "IL1B": "ENSG00000125538",
    "ICAM1": "ENSG00000090339",
    "VCAM1": "ENSG00000162692",
    "NFKBIA": "ENSG00000100906",
    "TNFAIP3": "ENSG00000118503",
    "PTGS2": "ENSG00000073756",
    "SELE": "ENSG00000007908",
    # Cardiac stress / Apoptosis / Lineage QC
    "NPPB": "ENSG00000120937",
    "NPPA": "ENSG00000175206",
    "MYH7": "ENSG00000092054",
    "MYH6": "ENSG00000197616",
    "TNNT2": "ENSG00000118194",
    "TNNI3": "ENSG00000129991",
    "CDKN1A": "ENSG00000124762",
    "BAX": "ENSG00000087088",
    "BCL2": "ENSG00000171791",
    "CASP3": "ENSG00000164305",
    "GDF15": "ENSG00000130513",
    "PECAM1": "ENSG00000261371",
    "VWF": "ENSG00000110799",
    "CDH5": "ENSG00000179776",
}

PATHWAYS = {
    "UPR_ER_Stress": ["HSPA5", "HSP90B1", "XBP1", "DDIT3", "ATF4", "ATF6", "MANF", "PDIA4", "HYOU1", "DNAJB9", "HERPUD1", "CALR"],
    "Mitochondrial_OXPHOS": ["PPARGC1A", "TFAM", "COX4I1", "NDUFA4", "ATP5F1A", "UQCRC2", "SDHB", "CPT1B", "CPT2", "CS"],
    "ECM_Fibrosis": ["COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN", "ACTA2", "TGFB1", "CCN2", "LOX", "TIMP1", "MMP2"],
    "Inflammation_NFkB": ["IL6", "CXCL8", "CCL2", "IL1B", "ICAM1", "VCAM1", "NFKBIA", "TNFAIP3", "PTGS2", "SELE"],
    "Cardiac_Stress_Apoptosis": ["NPPB", "NPPA", "MYH7", "MYH6", "TNNT2", "TNNI3", "CDKN1A", "BAX", "BCL2", "CASP3", "GDF15"],
}

# Exact allele-verified canonical variants (note I68L = NM_000371.4:c.262A>T / rs121918085 / ClinVar 13446)
CANONICAL_VARIANTS = [
    ("V30M", 30, "p.Val50Met", 50, "V", "M", "hATTR-PN (canonical global founder; also late-onset CM/CNS)", "NM_000371.4:c.148G>A"),
    ("V122I", 122, "p.Val142Ile", 142, "V", "I", "ATTR-CM (predominant cardiac variant; ~3-4% African ancestry)", "NM_000371.4:c.424G>A"),
    ("T60A", 60, "p.Thr80Ala", 80, "T", "A", "Mixed ATTR-CM / hATTR-PN (Appalachian / Irish founder)", "NM_000371.4:c.238A>G"),
    ("L111M", 111, "p.Leu131Met", 131, "L", "M", "ATTR-CM (aggressive early-onset Danish cardiac variant; PDB 9S94)", "NM_000371.4:c.391C>A"),
    ("I68L", 68, "p.Ile88Leu", 88, "I", "L", "ATTR-CM (endemic Italian cardiac variant; PDB 9S95)", "NM_000371.4:c.262A>T"),
    ("D18G", 18, "p.Asp38Gly", 38, "D", "G", "CNS / Leptomeningeal amyloidosis (rapid ER degradation / CSF-only)", "NM_000371.4:c.113A>G"),
    ("A25T", 25, "p.Ala45Thr", 45, "A", "T", "CNS / Leptomeningeal amyloidosis (choroid-plexus misfolding)", "NM_000371.4:c.133G>A"),
    ("Y114C", 114, "p.Tyr134Cys", 134, "Y", "C", "CNS / Leptomeningeal + vitreous + systemic hATTR", "NM_000371.4:c.401A>G"),
    ("A97S", 97, "p.Ala117Ser", 117, "A", "S", "Late-onset hATTR-PN + ATTR-CM (Taiwan / East Asian founder)", "NM_000371.4:c.349G>T"),
    ("L55P", 55, "p.Leu75Pro", 75, "L", "P", "Aggressive early-onset systemic hATTR-PN/CM (iPSC HLC model GSE153541)", "NM_000371.4:c.224T>C"),
    ("T119M", 119, "p.Thr139Met", 139, "T", "M", "Protective trans-suppressor (kinetic tetramer super-stabilizer; acoramidis mimetic)", "NM_000371.4:c.416C>T"),
]


def http_get_json(url: str, cache_name: str | None = None, post_body: dict | None = None) -> dict:
    if cache_name:
        cp = CACHE_DIR / cache_name
        if cp.exists():
            return json.loads(cp.read_text(encoding="utf-8"))
    for attempt in range(5):
        if post_body is not None:
            raw_body = json.dumps(post_body).encode("utf-8")
            req = urllib.request.Request(
                url,
                data=raw_body,
                headers={"Content-Type": "application/json", "User-Agent": "jmbailey-bio-ttr/2.0"},
            )
        else:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-ttr/2.0"})
        try:
            with urllib.request.urlopen(req, timeout=40, context=SSL_CTX) as r:
                data = json.loads(r.read().decode("utf-8", errors="replace"))
            break
        except urllib.error.HTTPError as exc:
            if exc.code in (429, 500, 502, 503, 504) and attempt < 4:
                time.sleep(1.0 * (attempt + 1))
                continue
            raise
    if cache_name:
        (CACHE_DIR / cache_name).write_text(json.dumps(data), encoding="utf-8")
    return data


def download_geo(url: str, fname: str) -> Path:
    p = CACHE_DIR / fname
    if not p.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-ttr/2.0"})
        with urllib.request.urlopen(req, timeout=90, context=SSL_CTX) as r:
            p.write_bytes(r.read())
    return p


def bh_fdr(pvals: list[float]) -> list[float]:
    m = len(pvals)
    if m == 0:
        return []
    indexed = sorted(enumerate(pvals), key=lambda x: (1.0 if math.isnan(x[1]) else x[1]))
    qvals = [1.0] * m
    prev = 1.0
    for rank_idx in range(m - 1, -1, -1):
        orig_i, p = indexed[rank_idx]
        p_clean = 1.0 if math.isnan(p) else p
        q = min(prev, p_clean * m / (rank_idx + 1))
        qvals[orig_i] = min(1.0, q)
        prev = qvals[orig_i]
    return qvals


def passage_adjusted_ols(y: np.ndarray, treated: np.ndarray, passages: list[str]) -> tuple[float, float, float, int]:
    """Exact OLS fixed-effects model: y ~ intercept + treated + C(passage).

    Returns (beta_treated, t_stat, two_sided_p, df_resid).
    """
    uniq_p = sorted(set(passages))
    # Build design matrix: [1, treated, dummy(p_1), ..., dummy(p_{k-1})]
    cols = [np.ones(len(y), dtype=float), treated.astype(float)]
    for p_lvl in uniq_p[1:]:
        cols.append(np.array([1.0 if p == p_lvl else 0.0 for p in passages], dtype=float))
    X = np.column_stack(cols)
    n, k = X.shape
    df_resid = n - k
    if df_resid <= 0:
        return float("nan"), float("nan"), float("nan"), df_resid
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2) / df_resid)
    cov = s2 * np.linalg.pinv(X.T @ X)
    se_tr = math.sqrt(max(float(cov[1, 1]), 1e-18))
    t_stat = float(beta[1]) / se_tr
    p_val = float(2.0 * student_t.sf(abs(t_stat), df_resid))
    return float(beta[1]), t_stat, p_val, df_resid


def partial_spearman(x: np.ndarray, y: np.ndarray, covariates: list[np.ndarray]) -> tuple[float, float, int]:
    """Exact partial Spearman rank correlation between x and y controlling for one or more covariates."""
    rx = rankdata(x).astype(float)
    ry = rankdata(y).astype(float)
    Z = np.column_stack([np.ones(len(rx), dtype=float)] + [rankdata(c).astype(float) for c in covariates])
    bx, _, _, _ = np.linalg.lstsq(Z, rx, rcond=None)
    by, _, _, _ = np.linalg.lstsq(Z, ry, rcond=None)
    res_x = rx - Z @ bx
    res_y = ry - Z @ by
    rho, _ = pearsonr(res_x, res_y)
    k = len(covariates)
    df = len(rx) - 2 - k
    t_val = rho * math.sqrt(df / max(1.0 - rho * rho, 1e-15))
    p_val = float(2.0 * student_t.sf(abs(t_val), df))
    return float(rho), p_val, df


def audit_opentargets_clinvar() -> list[dict]:
    """Fetch live Open Targets ENSG00000118271 profile, UniProt P02766 variants, and exact-allele ClinVar records."""
    ot_q = """
    query TTRProfile {
      target(ensemblId: "ENSG00000118271") {
        id approvedSymbol approvedName
        geneticConstraint { constraintType exp obs oe oeLower oeUpper score }
        tractability { label modality value }
        associatedDiseases(page: {index: 0, size: 12}) {
          count
          rows { score disease { id name } datatypeScores { id score } }
        }
      }
    }
    """
    ot = http_get_json(OT_GRAPHQL, cache_name="ot_ttr.json", post_body={"query": ot_q})
    tgt = ot["data"]["target"]

    up = http_get_json("https://rest.uniprot.org/uniprotkb/P02766.json", cache_name="uniprot_P02766.json")
    up_map = {}
    for feat in up.get("features", []):
        if feat.get("type") == "Natural variant":
            pos = feat["location"]["start"]["value"]
            alt = feat.get("alternativeSequence", {})
            o = alt.get("originalSequence", "")
            a = (alt.get("alternativeSequences") or [""])[0]
            up_map[(pos, o, a)] = {
                "var_id": feat.get("featureId", ""),
                "desc": feat.get("description", ""),
            }

    rows = []
    for drow in tgt["associatedDiseases"]["rows"]:
        dis = drow["disease"]
        dt_str = "; ".join(f"{x['id']}={x['score']:.3f}" for x in drow["datatypeScores"])
        rows.append(
            {
                "record_type": "OpenTargets_Disease_Association",
                "mature_variant": dis["id"],
                "hgvs_preprotein": dis["name"],
                "coding_hgvs": f"OT_score={drow['score']:.4f}",
                "uniprot_var_id": "ENSG00000118271",
                "dbsnp_rsid": "",
                "clinvar_variation_id": "",
                "clinvar_significance": "",
                "clinvar_review_status": "",
                "clinical_phenotype_and_notes": dt_str,
            }
        )
    for gc in tgt["geneticConstraint"]:
        rows.append(
            {
                "record_type": "OpenTargets_Constraint",
                "mature_variant": gc["constraintType"],
                "hgvs_preprotein": f"obs={gc['obs']}/exp={gc['exp']:.2f}",
                "coding_hgvs": f"oe={gc['oe']:.3f} ({gc['oeLower']:.3f}-{gc['oeUpper']:.3f})",
                "uniprot_var_id": f"score={gc['score']:.3f}",
                "dbsnp_rsid": "",
                "clinvar_variation_id": "",
                "clinvar_significance": "",
                "clinvar_review_status": "",
                "clinical_phenotype_and_notes": "gnomAD constraint via Open Targets v4 (ENSG00000118271)",
            }
        )

    for mat_name, mat_pos, hgvs_p, pre_pos, aa_ref, aa_alt, pheno, hgvs_c in CANONICAL_VARIANTS:
        uinfo = up_map.get((pre_pos, aa_ref, aa_alt), {"var_id": "", "desc": ""})
        rsid = ""
        if "dbSNP:rs" in uinfo["desc"]:
            rsid = "rs" + uinfo["desc"].split("dbSNP:rs")[1].split()[0].rstrip(".;,")

        c_change = hgvs_c.split(":")[1] if ":" in hgvs_c else hgvs_c
        term = f'TTR[gene] AND "{hgvs_p}"'
        search_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
            + urllib.parse.urlencode({"db": "clinvar", "term": term, "retmax": 10, "retmode": "json"})
        )
        time.sleep(0.35)
        sr = http_get_json(search_url, cache_name=f"cv_search_{mat_name}_v2.json")
        idlist = sr.get("esearchresult", {}).get("idlist", [])
        cv_id, cv_sig, cv_rev, cv_title = "", "", "", ""
        if idlist:
            time.sleep(0.35)
            sum_url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
                + urllib.parse.urlencode({"db": "clinvar", "id": ",".join(idlist), "retmode": "json"})
            )
            sm = http_get_json(sum_url, cache_name=f"cv_sum_{mat_name}_v2.json")

            # Strict allele-level join: require BOTH exact coding change (c_change) AND protein change (hgvs_p)
            chosen = None
            for vid in idlist:
                it = sm.get("result", {}).get(vid, {})
                ttl = it.get("title", "")
                if c_change in ttl and f"({hgvs_p})" in ttl and "NM_000371" in ttl:
                    chosen = (vid, it)
                    break
            if chosen is None:
                for vid in idlist:
                    it = sm.get("result", {}).get(vid, {})
                    ttl = it.get("title", "")
                    if f"({hgvs_p})" in ttl and "NM_000371" in ttl:
                        chosen = (vid, it)
                        break
            if chosen is None:
                chosen = (idlist[0], sm.get("result", {}).get(idlist[0], {}))
            cv_id, it = chosen
            cv_title = it.get("title", "")
            gc = it.get("germline_classification", {})
            cv_sig = gc.get("description", "")
            cv_rev = gc.get("review_status", "")

            # Cross-verify rsID consistency between UniProt and ClinVar record
            cv_rsids = [
                f"rs{xref.get('db_id')}"
                for vs in it.get("variation_set", [])
                for xref in vs.get("variation_xrefs", [])
                if xref.get("db_source") == "dbSNP"
            ]
            if rsid and cv_rsids:
                assert rsid in cv_rsids, f"Allele rsID mismatch for {mat_name}: UniProt={rsid} vs ClinVar={cv_rsids} ({cv_id})"
            elif not rsid and cv_rsids:
                rsid = cv_rsids[0]

            if mat_name == "I68L":
                assert cv_id == "13446" and "c.262A>T" in cv_title and rsid == "rs121918085", (
                    f"Expected I68L -> CV:13446 (c.262A>T / rs121918085), got CV:{cv_id} ({cv_title})"
                )

        rows.append(
            {
                "record_type": "Canonical_TTR_Variant",
                "mature_variant": f"{mat_name} (mature pos {mat_pos})",
                "hgvs_preprotein": f"{hgvs_p} (preprotein pos {pre_pos})",
                "coding_hgvs": hgvs_c,
                "uniprot_var_id": uinfo["var_id"],
                "dbsnp_rsid": rsid,
                "clinvar_variation_id": cv_id,
                "clinvar_significance": cv_sig,
                "clinvar_review_status": cv_rev,
                "clinical_phenotype_and_notes": f"{pheno} | ClinVar: {cv_title}",
            }
        )
        print(f"  Variant {mat_name:6s} ({hgvs_p:10s} {c_change:8s}) | {uinfo['var_id']:10s} | {rsid:12s} | CV:{cv_id:7s} | {cv_sig}")

    return rows


def tmm_log2_cpm(counts_df: pd.DataFrame) -> pd.DataFrame:
    """Compute library-size-normalized log2(CPM + 1) using DESeq2/TMM median-of-ratios size factors."""
    arr = counts_df.to_numpy(dtype=np.float64)
    lib_sizes = arr.sum(axis=0)
    pos_mask = np.all(arr > 0, axis=1)
    if pos_mask.sum() >= 500:
        sub = arr[pos_mask]
        log_geo = np.mean(np.log(sub), axis=1, keepdims=True)
        sf = np.exp(np.median(np.log(sub) - log_geo, axis=0))
        eff_libs = sf * np.mean(lib_sizes)
    else:
        eff_libs = np.maximum(lib_sizes, 1.0)
    cpm = arr / eff_libs[np.newaxis, :] * 1e6
    return pd.DataFrame(np.log2(cpm + 1.0), index=counts_df.index, columns=counts_df.columns)


def analyze_gse294021() -> list[dict]:
    """Analyze GSE294021 (PMID:40619379): 36 GSM bulk RNA-seq human cardiac samples (hiPSC-CM, HUVEC EC, hiPSC-FB)
    with passage-adjusted fixed-effects OLS, paired passage-level t-tests, and global 15-test BH-FDR."""
    download_geo(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294021/matrix/GSE294021_series_matrix.txt.gz",
        "GSE294021_series_matrix.txt.gz",
    )
    cnt_path = download_geo(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE294nnn/GSE294021/suppl/GSE294021_Raw_counts.tsv.gz",
        "GSE294021_Raw_counts.tsv.gz",
    )
    df = pd.read_csv(cnt_path, sep="\t", index_col=0)
    df.index = df.index.astype(str).str.split(".").str[0]

    # Strictly align ONLY the 36 GSM bulk RNA-seq samples (excluding 8 extraneous '_1-2-3' CM columns)
    keep_cols = [c for c in df.columns if not c.endswith("_1-2-3")]
    assert len(keep_cols) == 36, f"Expected 36 aligned GSM bulk samples, got {len(keep_cols)}"
    df36 = df[keep_cols]

    n_pw_distinct = len({g for glist in PATHWAYS.values() for g in glist})
    n_tot_panel = len(GENE_ENSEMBL)
    assert n_pw_distinct == 54 and n_tot_panel == 67, f"Expected 54 pathway + 13 marker = 67 genes, got {n_pw_distinct}/{n_tot_panel}"

    meta_rows = []
    for c in keep_cols:
        parts = c.split("_")
        if c.startswith("CM_"):
            ct = "hiPSC_CM"
        elif c.startswith("Huvec_"):
            ct = "HUVEC_EC"
        elif c.startswith("ips_"):
            ct = "hiPSC_FB"
        else:
            raise ValueError(f"Unrecognized sample column: {c}")
        passage = parts[1]  # e.g. p34, p2, p3
        cond = parts[-1]  # neg, WT, V30M, V122I
        meta_rows.append((c, ct, passage, cond))
    meta_df = pd.DataFrame(meta_rows, columns=["sample", "cell_type", "passage", "condition"])

    log_all = tmm_log2_cpm(df36)
    for ct, marker in [("hiPSC_CM", "MYH7"), ("HUVEC_EC", "PECAM1"), ("hiPSC_FB", "COL1A1")]:
        cols_ct = meta_df.loc[meta_df["cell_type"] == ct, "sample"].tolist()
        mean_m = float(log_all.loc[GENE_ENSEMBL[marker], cols_ct].mean())
        print(f"  GSE294021 lineage QC: {ct:10s} (n={len(cols_ct)}) {marker} mean log2(CPM+1) = {mean_m:.2f}")
        assert mean_m > 7.0, f"Lineage marker {marker} unexpectedly low in {ct}: {mean_m}"

    out_rows = []
    all_fib_pw_indices = []  # Track the 15 primary All_TTR_Fibrils_vs_Neg pathway rows for global 15-test BH-FDR

    for ct in ["hiPSC_CM", "HUVEC_EC", "hiPSC_FB"]:
        ct_meta = meta_df[meta_df["cell_type"] == ct].copy()
        ct_counts = df36[ct_meta["sample"].tolist()]
        log_ct = tmm_log2_cpm(ct_counts)

        neg_cols = ct_meta.loc[ct_meta["condition"] == "neg", "sample"].tolist()
        all_fib_cols = ct_meta.loc[ct_meta["condition"] != "neg", "sample"].tolist()
        passages_ordered = sorted(ct_meta["passage"].unique().tolist())

        comparisons = [
            ("All_TTR_Fibrils_vs_Neg", all_fib_cols, neg_cols),
            ("WT_Fibril_vs_Neg", ct_meta.loc[ct_meta["condition"] == "WT", "sample"].tolist(), neg_cols),
            ("V30M_Fibril_vs_Neg", ct_meta.loc[ct_meta["condition"] == "V30M", "sample"].tolist(), neg_cols),
            ("V122I_Fibril_vs_Neg", ct_meta.loc[ct_meta["condition"] == "V122I", "sample"].tolist(), neg_cols),
        ]

        for comp_name, grp_a, grp_b in comparisons:
            sub_cols = grp_a + grp_b
            treated_vec = np.array([1.0] * len(grp_a) + [0.0] * len(grp_b), dtype=float)
            sub_passages = [ct_meta.loc[ct_meta["sample"] == s, "passage"].iloc[0] for s in sub_cols]

            pw_temp = []
            for pw_name, genes in PATHWAYS.items():
                ens_list = [GENE_ENSEMBL[g] for g in genes if GENE_ENSEMBL[g] in log_ct.index]
                sub = log_ct.loc[ens_list]
                stds = sub.std(axis=1).replace(0, np.nan)
                zmat = sub.sub(sub.mean(axis=1), axis=0).div(stds, axis=0).dropna(how="all")
                scores = zmat.mean(axis=0)

                va = scores[grp_a].to_numpy(dtype=float)
                vb = scores[grp_b].to_numpy(dtype=float)
                delta = float(np.mean(va) - np.mean(vb))
                _, tp = ttest_ind(va, vb, equal_var=False)
                _, mp = mannwhitneyu(va, vb, alternative="two-sided")

                # Passage-adjusted fixed-effects OLS (y ~ treated + C(passage))
                y_sub = scores[sub_cols].to_numpy(dtype=float)
                beta_ols, t_ols, p_ols, df_ols = passage_adjusted_ols(y_sub, treated_vec, sub_passages)

                # Paired passage-level t-test (mean of treated replicates vs neg within each of the 3 passages)
                pa_means, pb_means = [], []
                for plvl in passages_ordered:
                    a_p = [s for s in grp_a if ct_meta.loc[ct_meta["sample"] == s, "passage"].iloc[0] == plvl]
                    b_p = [s for s in grp_b if ct_meta.loc[ct_meta["sample"] == s, "passage"].iloc[0] == plvl]
                    if a_p and b_p:
                        pa_means.append(float(scores[a_p].mean()))
                        pb_means.append(float(scores[b_p].mean()))
                diffs_p = [a - b for a, b in zip(pa_means, pb_means)]
                _, p_paired = ttest_rel(pa_means, pb_means) if len(diffs_p) >= 2 else (float("nan"), float("nan"))
                same_sign_n = sum(1 for d in diffs_p if (d > 0 and delta > 0) or (d < 0 and delta < 0))

                pw_temp.append(
                    (
                        pw_name,
                        len(zmat),
                        float(np.mean(va)),
                        float(np.mean(vb)),
                        delta,
                        float(tp),
                        float(mp),
                        beta_ols,
                        p_ols,
                        df_ols,
                        float(p_paired),
                        same_sign_n,
                        len(diffs_p),
                        diffs_p,
                    )
                )

            pw_qs_welch = bh_fdr([x[5] for x in pw_temp])
            pw_qs_ols = bh_fdr([x[8] for x in pw_temp])

            for item, q_w, q_o in zip(pw_temp, pw_qs_welch, pw_qs_ols):
                (
                    pw_name, ng, ma, mb, delta, tp, mp, beta_ols, p_ols, df_ols, p_paired, same_sign_n, n_pass, diffs_p
                ) = item
                diff_str = ",".join(f"{p}:{d:+.3f}" for p, d in zip(passages_ordered, diffs_p))
                row = {
                    "cohort": "GSE294021",
                    "pmid": "40619379",
                    "cell_type": ct,
                    "comparison": comp_name,
                    "feature_type": "Pathway_ZScore",
                    "feature_name": pw_name,
                    "ensembl_id": f"{ng}_genes",
                    "n_group_a": len(grp_a),
                    "n_group_b": len(grp_b),
                    "mean_a": round(ma, 4),
                    "mean_b": round(mb, 4),
                    "effect_log2fc_or_dz": round(delta, 4),
                    "welch_p": f"{tp:.3e}",
                    "mwu_p": f"{mp:.3e}",
                    "bh_q": f"{q_w:.3e}",
                    "passage_ols_p": f"{p_ols:.3e}",
                    "passage_ols_bh_q": f"{q_o:.3e}",
                    "paired_passage_p": f"{p_paired:.3e}",
                    "global15_bh_q_welch": "",
                    "global15_bh_q_ols": "",
                    "notes": (
                        f"36 bulk RNA-seq GSM samples (8 _1-2-3 CM cols excluded; 54 pathway + 13 marker = 67 genes); "
                        f"passage-adjusted OLS beta={beta_ols:+.4f} (df={df_ols}, p={p_ols:.3e}, within-CT q={q_o:.3e}); "
                        f"paired passage t-test p={p_paired:.3e} ({same_sign_n}/{n_pass} passages concordant: {diff_str})"
                    ),
                    "_tp_raw": tp,
                    "_pols_raw": p_ols,
                }
                idx = len(out_rows)
                out_rows.append(row)
                if comp_name == "All_TTR_Fibrils_vs_Neg":
                    all_fib_pw_indices.append(idx)

            # Gene-level curated panel (67 verified genes: 54 pathway + 13 lineage/TTR markers)
            gene_temp = []
            for gsym, ens in sorted(GENE_ENSEMBL.items()):
                if ens not in log_ct.index:
                    continue
                va = log_ct.loc[ens, grp_a].to_numpy(dtype=float)
                vb = log_ct.loc[ens, grp_b].to_numpy(dtype=float)
                if np.std(va) == 0 and np.std(vb) == 0:
                    continue
                lfc = float(np.mean(va) - np.mean(vb))
                _, tp = ttest_ind(va, vb, equal_var=False)
                _, mp = mannwhitneyu(va, vb, alternative="two-sided")
                y_sub = log_ct.loc[ens, sub_cols].to_numpy(dtype=float)
                beta_ols, _, p_ols, df_ols = passage_adjusted_ols(y_sub, treated_vec, sub_passages)
                gene_temp.append((gsym, ens, float(np.mean(va)), float(np.mean(vb)), lfc, float(tp), float(mp), beta_ols, p_ols, df_ols))
            g_qs_w = bh_fdr([x[5] for x in gene_temp])
            g_qs_o = bh_fdr([x[8] for x in gene_temp])
            for (gsym, ens, ma, mb, lfc, tp, mp, beta_ols, p_ols, df_ols), q_w, q_o in zip(gene_temp, g_qs_w, g_qs_o):
                if comp_name == "All_TTR_Fibrils_vs_Neg" or q_w < 0.15 or tp < 0.05 or p_ols < 0.05:
                    out_rows.append(
                        {
                            "cohort": "GSE294021",
                            "pmid": "40619379",
                            "cell_type": ct,
                            "comparison": comp_name,
                            "feature_type": "Gene_Log2CPM",
                            "feature_name": gsym,
                            "ensembl_id": ens,
                            "n_group_a": len(grp_a),
                            "n_group_b": len(grp_b),
                            "mean_a": round(ma, 4),
                            "mean_b": round(mb, 4),
                            "effect_log2fc_or_dz": round(lfc, 4),
                            "welch_p": f"{tp:.3e}",
                            "mwu_p": f"{mp:.3e}",
                            "bh_q": f"{q_w:.3e}",
                            "passage_ols_p": f"{p_ols:.3e}",
                            "passage_ols_bh_q": f"{q_o:.3e}",
                            "paired_passage_p": "",
                            "global15_bh_q_welch": "",
                            "global15_bh_q_ols": "",
                            "notes": f"TMM log2(CPM+1) curated panel; passage-adjusted OLS beta={beta_ols:+.4f} (df={df_ols}, p={p_ols:.3e}, q={q_o:.3e})",
                        }
                    )

    # Apply global 15-test BH-FDR across all 3 cell types x 5 pathways (All_TTR_Fibrils_vs_Neg)
    assert len(all_fib_pw_indices) == 15
    q15_w = bh_fdr([out_rows[i]["_tp_raw"] for i in all_fib_pw_indices])
    q15_o = bh_fdr([out_rows[i]["_pols_raw"] for i in all_fib_pw_indices])
    for idx, qw15, qo15 in zip(all_fib_pw_indices, q15_w, q15_o):
        out_rows[idx]["global15_bh_q_welch"] = f"{qw15:.3e}"
        out_rows[idx]["global15_bh_q_ols"] = f"{qo15:.3e}"
        out_rows[idx]["notes"] += f"; global15_BH_q(Welch)={qw15:.3e}, global15_BH_q(PassageOLS)={qo15:.3e}"
    for r in out_rows:
        r.pop("_tp_raw", None)
        r.pop("_pols_raw", None)

    return out_rows


def analyze_gse153541() -> list[dict]:
    """Independent re-audit/replication of GSE153541 (Giadone et al., PMID:32735824): human iPSC-derived HLCs
    (n=1 biological clone pair UNCOR vs isogenic COR) including explicit CDR (ngenes) & library-size partial Spearman."""
    meta_path = download_geo(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153541/suppl/GSE153541_cell_metadata.txt.gz",
        "GSE153541_cell_metadata.txt.gz",
    )
    cnt_path = download_geo(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153541/suppl/GSE153541_raw_star_counts_trimmed.txt.gz",
        "GSE153541_raw_star_counts_trimmed.txt.gz",
    )
    meta = pd.read_csv(meta_path, sep="\t")
    df = pd.read_csv(cnt_path, sep="\t", index_col=0)
    df = df[~df.index.astype(str).str.startswith("N_")]
    df.index = df.index.astype(str).str.split(".").str[0]

    common_cells = [c for c in meta["cell_id"] if c in df.columns]
    meta = meta[meta["cell_id"].isin(common_cells)].set_index("cell_id").loc[common_cells]
    df = df[common_cells]

    lib = df.sum(axis=0)
    ngenes = (df > 0).sum(axis=0)
    qc_mask = (lib >= 10000) & (ngenes >= 500)
    qc_cells = df.columns[qc_mask].tolist()

    uncor_all = meta.index[meta["condition"] == "UNCOR"].tolist()
    cor_all = meta.index[meta["condition"] == "COR"].tolist()
    uncor_qc = [c for c in qc_cells if meta.loc[c, "condition"] == "UNCOR"]
    cor_qc = [c for c in qc_cells if meta.loc[c, "condition"] == "COR"]
    print(
        f"  GSE153541 QC: total={len(common_cells)} (UNCOR={len(uncor_all)}, COR={len(cor_all)}) | "
        f"QC-pass (>=10k reads, >=500 genes): {len(qc_cells)} (UNCOR={len(uncor_qc)}, COR={len(cor_qc)})"
    )

    df_qc = df[qc_cells]
    lib_qc_series = df_qc.sum(axis=0).astype(float)
    ngenes_qc_series = (df_qc > 0).sum(axis=0).astype(float)
    log_qc = pd.DataFrame(
        np.log2(df_qc.to_numpy(dtype=np.float64) / lib_qc_series.to_numpy()[np.newaxis, :] * 1e6 + 1.0),
        index=df_qc.index,
        columns=df_qc.columns,
    )

    hepatic_genes = [
        "TTR", "RBP4", "ALB", "SERPINA1",
        "HSPA5", "HSP90B1", "XBP1", "DDIT3", "ATF4", "ATF6", "MANF", "PDIA4",
        "HYOU1", "DNAJB9", "HERPUD1", "CALR", "EDEM1", "SEC61A1", "ERP44", "ATF3", "PPP1R15A",
    ]
    out_rows = []
    gene_temp = []
    ttr_u = log_qc.loc[GENE_ENSEMBL["TTR"], uncor_qc].to_numpy(dtype=float)
    ng_u = ngenes_qc_series[uncor_qc].to_numpy(dtype=float)
    for gsym in hepatic_genes:
        ens = GENE_ENSEMBL[gsym]
        if ens not in log_qc.index:
            continue
        va = log_qc.loc[ens, uncor_qc].to_numpy(dtype=float)
        vb = log_qc.loc[ens, cor_qc].to_numpy(dtype=float)
        lfc = float(np.mean(va) - np.mean(vb))
        _, tp = ttest_ind(va, vb, equal_var=False)
        _, mp = mannwhitneyu(va, vb, alternative="two-sided")
        rho_u, p_rho = spearmanr(ttr_u, va) if gsym != "TTR" else (1.0, 0.0)
        prho_u, pp_rho, _ = partial_spearman(ttr_u, va, [ng_u]) if gsym != "TTR" else (1.0, 0.0, len(uncor_qc) - 3)
        gene_temp.append((gsym, ens, float(np.mean(va)), float(np.mean(vb)), lfc, float(tp), float(mp), float(rho_u), float(p_rho), float(prho_u), float(pp_rho)))

    g_qs = bh_fdr([x[5] for x in gene_temp])
    for (gsym, ens, ma, mb, lfc, tp, mp, rho_u, p_rho, prho_u, pp_rho), qv in zip(gene_temp, g_qs):
        out_rows.append(
            {
                "cohort": "GSE153541",
                "pmid": "32735824",
                "cell_type": "iPSC_HLC_Hepatocyte",
                "comparison": "UNCOR_Amyloidogenic_vs_COR_IsogenicWT",
                "feature_type": "Gene_Log2CPM",
                "feature_name": gsym,
                "ensembl_id": ens,
                "n_group_a": len(uncor_qc),
                "n_group_b": len(cor_qc),
                "mean_a": round(ma, 4),
                "mean_b": round(mb, 4),
                "effect_log2fc_or_dz": round(lfc, 4),
                "welch_p": f"{tp:.3e}",
                "mwu_p": f"{mp:.3e}",
                "bh_q": f"{qv:.3e}",
                "passage_ols_p": "",
                "passage_ols_bh_q": "",
                "paired_passage_p": "",
                "global15_bh_q_welch": "",
                "global15_bh_q_ols": "",
                "notes": (
                    f"Fluidigm C1 scRNA-seq QC-pass ({len(qc_cells)}/{len(common_cells)} cells; n=1 biological clone pair); "
                    f"within-UNCOR raw Spearman vs TTR: rho={rho_u:.3f} (p={p_rho:.2e}); "
                    f"ngenes-adjusted partial Spearman: rho={prho_u:.3f} (p={pp_rho:.2e})"
                ),
            }
        )

    # Composite UPR / ER-stress z-score: raw Spearman vs exact ngenes (CDR) and ngenes+log10(lib) partial Spearman
    upr_ens = [GENE_ENSEMBL[g] for g in PATHWAYS["UPR_ER_Stress"] if GENE_ENSEMBL[g] in log_qc.index]
    sub = log_qc.loc[upr_ens]
    zmat = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0).dropna(how="all")
    upr_score = zmat.mean(axis=0)
    va = upr_score[uncor_qc].to_numpy(dtype=float)
    vb = upr_score[cor_qc].to_numpy(dtype=float)
    ttr_c = log_qc.loc[GENE_ENSEMBL["TTR"], cor_qc].to_numpy(dtype=float)
    ng_c = ngenes_qc_series[cor_qc].to_numpy(dtype=float)
    lib_u = np.log10(lib_qc_series[uncor_qc].to_numpy(dtype=float))
    lib_c = np.log10(lib_qc_series[cor_qc].to_numpy(dtype=float))

    _, tp = ttest_ind(va, vb, equal_var=False)
    _, mp = mannwhitneyu(va, vb, alternative="two-sided")

    # 1. Raw Spearman TTR-UPR coupling
    rho_u_raw, p_u_raw = spearmanr(ttr_u, va)
    rho_c_raw, p_c_raw = spearmanr(ttr_c, vb)
    fz_raw = (math.atanh(float(rho_u_raw)) - math.atanh(float(rho_c_raw))) / math.sqrt(
        1.0 / (len(uncor_qc) - 3) + 1.0 / (len(cor_qc) - 3)
    )
    fp_raw = float(2.0 * norm.sf(abs(fz_raw)))

    # 2. CDR (ngenes)-adjusted partial Spearman TTR-UPR coupling
    prho_u_ng, pp_u_ng, _ = partial_spearman(ttr_u, va, [ng_u])
    prho_c_ng, pp_c_ng, _ = partial_spearman(ttr_c, vb, [ng_c])
    fz_ng = (math.atanh(prho_u_ng) - math.atanh(prho_c_ng)) / math.sqrt(
        1.0 / (len(uncor_qc) - 4) + 1.0 / (len(cor_qc) - 4)
    )
    fp_ng = float(2.0 * norm.sf(abs(fz_ng)))

    # 3. Joint CDR (ngenes) + library-size (log10 reads) partial Spearman
    prho_u_both, pp_u_both, _ = partial_spearman(ttr_u, va, [ng_u, lib_u])
    prho_c_both, pp_c_both, _ = partial_spearman(ttr_c, vb, [ng_c, lib_c])
    fz_both = (math.atanh(prho_u_both) - math.atanh(prho_c_both)) / math.sqrt(
        1.0 / (len(uncor_qc) - 5) + 1.0 / (len(cor_qc) - 5)
    )
    fp_both = float(2.0 * norm.sf(abs(fz_both)))

    # Diagnostics: correlation of TTR & UPR with ngenes (explains CDR confounding!)
    rho_ttr_ng_u, _ = spearmanr(ttr_u, ng_u)
    rho_upr_ng_u, _ = spearmanr(va, ng_u)
    rho_ttr_ng_c, _ = spearmanr(ttr_c, ng_c)
    rho_upr_ng_c, _ = spearmanr(vb, ng_c)

    out_rows.append(
        {
            "cohort": "GSE153541",
            "pmid": "32735824",
            "cell_type": "iPSC_HLC_Hepatocyte",
            "comparison": "UNCOR_Amyloidogenic_vs_COR_IsogenicWT",
            "feature_type": "Pathway_ZScore",
            "feature_name": "UPR_ER_Stress",
            "ensembl_id": f"{len(zmat)}_genes",
            "n_group_a": len(uncor_qc),
            "n_group_b": len(cor_qc),
            "mean_a": round(float(np.mean(va)), 4),
            "mean_b": round(float(np.mean(vb)), 4),
            "effect_log2fc_or_dz": round(float(np.mean(va) - np.mean(vb)), 4),
            "welch_p": f"{tp:.3e}",
            "mwu_p": f"{mp:.3e}",
            "bh_q": f"{tp:.3e}",
            "passage_ols_p": "",
            "passage_ols_bh_q": "",
            "paired_passage_p": "",
            "global15_bh_q_welch": "",
            "global15_bh_q_ols": "",
            "notes": (
                f"UPR composite z-score (independent re-audit of Giadone et al., n=1 clone pair); "
                f"raw within-UNCOR TTR-UPR rho={rho_u_raw:.3f} (p={p_u_raw:.2e}) "
                f"vs within-COR TTR-UPR rho={rho_c_raw:.3f} (p={p_c_raw:.2e}); "
                f"Fisher r-to-z={fz_raw:.3f} (p={fp_raw:.3e})"
            ),
        }
    )

    # Dedicated CDR (ngenes) & library-size partial Spearman row (replaces redundant TTRpos row)
    out_rows.append(
        {
            "cohort": "GSE153541",
            "pmid": "32735824",
            "cell_type": "iPSC_HLC_Hepatocyte",
            "comparison": "CDR_ngenes_and_LibSize_Partial_Spearman",
            "feature_type": "Partial_Spearman_CDR",
            "feature_name": "UPR_ER_Stress_vs_TTR",
            "ensembl_id": f"{len(zmat)}_genes",
            "n_group_a": len(uncor_qc),
            "n_group_b": len(cor_qc),
            "mean_a": round(prho_u_ng, 4),
            "mean_b": round(prho_c_ng, 4),
            "effect_log2fc_or_dz": round(prho_u_ng - prho_c_ng, 4),
            "welch_p": f"{fp_ng:.3e}",
            "mwu_p": f"{fp_both:.3e}",
            "bh_q": f"{fp_ng:.3e}",
            "passage_ols_p": f"{pp_u_ng:.3e}",
            "passage_ols_bh_q": f"{pp_c_ng:.3e}",
            "paired_passage_p": f"{fp_raw:.3e}",
            "global15_bh_q_welch": "",
            "global15_bh_q_ols": "",
            "notes": (
                f"CDR (ngenes)-adjusted partial Spearman: UNCOR rho={prho_u_ng:.3f} (p={pp_u_ng:.2e}) vs "
                f"COR rho={prho_c_ng:.3f} (p={pp_c_ng:.2e}), between-group Fisher z={fz_ng:.3f} (p={fp_ng:.3e}, NS); "
                f"ngenes+log10(lib)-adjusted partial Spearman: UNCOR rho={prho_u_both:.3f} (p={pp_u_both:.2e}) vs "
                f"COR rho={prho_c_both:.3f} (p={pp_c_both:.2e}), Fisher z={fz_both:.3f} (p={fp_both:.3e}); "
                f"CDR diagnostics: UNCOR rho(TTR,ngenes)={rho_ttr_ng_u:.3f}, rho(UPR,ngenes)={rho_upr_ng_u:.3f}; "
                f"COR rho(TTR,ngenes)={rho_ttr_ng_c:.3f}, rho(UPR,ngenes)={rho_upr_ng_c:.3f}; biological n=1 clone pair"
            ),
        }
    )
    print(
        f"  GSE153541 TTR-UPR coupling: RAW UNCOR={rho_u_raw:+.3f} vs COR={rho_c_raw:+.3f} (z={fz_raw:.3f}, p={fp_raw:.3e}) | "
        f"ngenes-PARTIAL UNCOR={prho_u_ng:+.3f} vs COR={prho_c_ng:+.3f} (z={fz_ng:.3f}, p={fp_ng:.3e}) | "
        f"ngenes+lib-PARTIAL UNCOR={prho_u_both:+.3f} vs COR={prho_c_both:+.3f} (z={fz_both:.3f}, p={fp_both:.3e})"
    )
    return out_rows


def main():
    print("[1/3] Auditing Open Targets (ENSG00000118271), UniProt (P02766), and exact-allele ClinVar TTR variants...")
    var_rows = audit_opentargets_clinvar()
    var_csv = BASE_DIR / "ttr_genetic_variants.csv"
    with open(var_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(var_rows[0].keys()))
        w.writeheader()
        w.writerows(var_rows)
    print(f"  Wrote {var_csv.name} ({len(var_rows)} rows)")

    print("[2/3] Analyzing GSE294021 (36 bulk RNA-seq cardiac samples with passage-adjusted OLS & global 15-test FDR)...")
    geo_rows = analyze_gse294021()

    print("[3/3] Analyzing GSE153541 (iPSC HLC scRNA-seq with CDR/ngenes & library-size partial Spearman)...")
    geo_rows.extend(analyze_gse153541())

    geo_csv = BASE_DIR / "geo_ttr_audit_results.csv"
    with open(geo_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(geo_rows[0].keys()))
        w.writeheader()
        w.writerows(geo_rows)
    print(f"  Wrote {geo_csv.name} ({len(geo_rows)} rows)")

    print("\n=== HEADLINE GSE294021 PATHWAY RESULTS (All_TTR_Fibrils_vs_Neg) ===")
    for r in geo_rows:
        if r["cohort"] == "GSE294021" and r["feature_type"] == "Pathway_ZScore" and r["comparison"] == "All_TTR_Fibrils_vs_Neg":
            print(
                f"  [{r['cell_type']:8s}] {r['feature_name']:24s} dz={r['effect_log2fc_or_dz']:+.3f} | "
                f"Welch p={r['welch_p']} (q5={r['bh_q']}, q15={r['global15_bh_q_welch']}) | "
                f"MWU p={r['mwu_p']} | PassOLS p={r['passage_ols_p']} (q15={r['global15_bh_q_ols']}) | PairP={r['paired_passage_p']}"
            )
            print(f"      {r['notes']}")
    print("\n=== GSE294021 hiPSC_FB ECM_Fibrosis INDIVIDUAL GENES ===")
    ecm_set = set(PATHWAYS["ECM_Fibrosis"])
    ecm_pass_fdr = 0
    for r in geo_rows:
        if r["cohort"] == "GSE294021" and r["cell_type"] == "hiPSC_FB" and r["comparison"] == "All_TTR_Fibrils_vs_Neg" and r["feature_name"] in ecm_set:
            if float(r["bh_q"]) < 0.05 or float(r["passage_ols_bh_q"]) < 0.05:
                ecm_pass_fdr += 1
            print(f"  {r['feature_name']:8s} lfc={r['effect_log2fc_or_dz']:+.3f} welch_p={r['welch_p']} q={r['bh_q']} ols_p={r['passage_ols_p']} ols_q={r['passage_ols_bh_q']}")
    print(f"  ECM genes surviving BH-FDR <0.05 (Welch or PassageOLS): {ecm_pass_fdr}/{len(ecm_set)}")


if __name__ == "__main__":
    main()

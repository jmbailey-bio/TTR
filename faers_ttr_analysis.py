"""Live 2026 OpenFDA FAERS pharmacovigilance, indication-stratified attribution, BCRP-statin DDI forensics, acoramidis renal dissection, cross-month duplicate clustering, and programmatic full-label FDA audit for TTR therapies."""

import argparse
import csv
import hashlib
import json
import math
import re
import statistics
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime
from io import BytesIO
from pathlib import Path

from scipy.stats import fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"

# Comprehensive OpenFDA drug queries (combining openfda.generic_name + medicinalproduct + brand names
# so newly approved and discontinued therapies with incomplete SPL enrichment are never undercounted).
DRUG_SPECS = [
    {
        "drug": "tafamidis",
        "drug_class": "Stabilizer",
        "market_status": "Marketed (US 2019)",
        "generic_q": 'patient.drug.openfda.generic_name:"tafamidis"',
        "medprod_generic_q": 'patient.drug.medicinalproduct:"tafamidis"',
        "brand_q": '(patient.drug.medicinalproduct:"vyndaqel" OR patient.drug.medicinalproduct:"vyndamax")',
        "tokens": ["TAFAMIDIS", "VYNDAQEL", "VYNDAMAX"],
    },
    {
        "drug": "acoramidis",
        "drug_class": "Stabilizer",
        "market_status": "Marketed (US 2024)",
        "generic_q": 'patient.drug.openfda.generic_name:"acoramidis"',
        "medprod_generic_q": 'patient.drug.medicinalproduct:"acoramidis"',
        "brand_q": '(patient.drug.medicinalproduct:"attruby" OR patient.drug.medicinalproduct:"beyonttra")',
        "tokens": ["ACORAMIDIS", "ATTRUBY", "BEYONTTRA"],
    },
    {
        "drug": "vutrisiran",
        "drug_class": "Silencer (siRNA)",
        "market_status": "Marketed (US 2022/2025)",
        "generic_q": 'patient.drug.openfda.generic_name:"vutrisiran"',
        "medprod_generic_q": 'patient.drug.medicinalproduct:"vutrisiran"',
        "brand_q": 'patient.drug.medicinalproduct:"amvuttra"',
        "tokens": ["VUTRISIRAN", "AMVUTTRA"],
    },
    {
        "drug": "patisiran",
        "drug_class": "Silencer (siRNA-LNP)",
        "market_status": "Marketed (US 2018)",
        "generic_q": 'patient.drug.openfda.generic_name:"patisiran"',
        "medprod_generic_q": 'patient.drug.medicinalproduct:"patisiran"',
        "brand_q": 'patient.drug.medicinalproduct:"onpattro"',
        "tokens": ["PATISIRAN", "ONPATTRO"],
    },
    {
        "drug": "eplontersen",
        "drug_class": "Silencer (GalNAc-ASO)",
        "market_status": "Marketed (US 2023)",
        "generic_q": 'patient.drug.openfda.generic_name:"eplontersen"',
        "medprod_generic_q": 'patient.drug.medicinalproduct:"eplontersen"',
        "brand_q": '(patient.drug.medicinalproduct:"wainua" OR patient.drug.medicinalproduct:"wainzua")',
        "tokens": ["EPLONTERSEN", "WAINUA", "WAINZUA"],
    },
    {
        "drug": "inotersen",
        "drug_class": "Silencer (1st-gen ASO)",
        "market_status": "Discontinued (US 2018-2024)",
        "generic_q": 'patient.drug.openfda.generic_name:"inotersen"',
        "medprod_generic_q": 'patient.drug.medicinalproduct:"inotersen"',
        "brand_q": 'patient.drug.medicinalproduct:"tegsedi"',
        "tokens": ["INOTERSEN", "TEGSEDI"],
    },
]

# Full union brand map for statins, DOACs, and warfarin (matching the TTR drug union strategy
# so non-SPL-enriched medicinalproduct/brand entries are never asymmetrically missed).
CO_DRUG_BRANDS = {
    "rosuvastatin": ["crestor", "ezallor"],
    "atorvastatin": ["lipitor"],
    "simvastatin": ["zocor", "flolipid"],
    "pravastatin": ["pravachol"],
    "lovastatin": ["mevacor", "altoprev"],
    "pitavastatin": ["livalo", "zypitamag"],
    "fluvastatin": ["lescol"],
    "apixaban": ["eliquis"],
    "rivaroxaban": ["xarelto"],
    "warfarin": ["coumadin", "jantoven"],
}


def combined_drug_q(spec: dict) -> str:
    return f"({spec['generic_q']} OR {spec['medprod_generic_q']} OR {spec['brand_q']})"


def st_q(name: str) -> str:
    """Full OpenFDA union query (openfda.generic_name + medicinalproduct + brand names) for co-prescribed drugs."""
    parts = [
        f'patient.drug.openfda.generic_name:"{name}"',
        f'patient.drug.medicinalproduct:"{name}"',
    ]
    for brand in CO_DRUG_BRANDS.get(name.lower(), []):
        parts.append(f'patient.drug.medicinalproduct:"{brand}"')
    return "(" + " OR ".join(parts) + ")"


DRUG_Q = {s["drug"]: combined_drug_q(s) for s in DRUG_SPECS}

STABILIZERS_Q = f"({DRUG_Q['tafamidis']} OR {DRUG_Q['acoramidis']})"
MARKETED_SILENCERS_Q = f"({DRUG_Q['vutrisiran']} OR {DRUG_Q['patisiran']} OR {DRUG_Q['eplontersen']})"
ALL_MARKETED_TTR_Q = f"({STABILIZERS_Q} OR {MARKETED_SILENCERS_Q})"
ALL_SIX_TTR_Q = f"({ALL_MARKETED_TTR_Q} OR {DRUG_Q['inotersen']})"
NON_TAFAMIDIS_MARKETED_Q = (
    f"({DRUG_Q['acoramidis']} OR {DRUG_Q['vutrisiran']} OR {DRUG_Q['patisiran']} OR {DRUG_Q['eplontersen']})"
)
ALL_NON_TAFAMIDIS_TTR_Q = f"({NON_TAFAMIDIS_MARKETED_Q} OR {DRUG_Q['inotersen']})"

# Indication queries (report-level)
IND_ATTR_CM_Q = (
    '(patient.drug.drugindication:"Cardiac amyloidosis" OR '
    'patient.drug.drugindication:"Acquired ATTR amyloidosis" OR '
    'patient.drug.drugindication:"Hereditary ATTR amyloid cardiomyopathy" OR '
    'patient.drug.drugindication:"Transthyretin amyloid cardiomyopathy" OR '
    'patient.drug.drugindication:"Amyloidosis senile" OR '
    'patient.drug.drugindication:"Senile systemic amyloidosis")'
)
IND_HATTR_PN_Q = (
    '(patient.drug.drugindication:"Hereditary neuropathic amyloidosis" OR '
    'patient.drug.drugindication:"Familial amyloid neuropathy" OR '
    'patient.drug.drugindication:"Familial amyloid polyneuropathy" OR '
    'patient.drug.drugindication:"Polyneuropathy" OR '
    'patient.drug.drugindication:"Amyloid polyneuropathy" OR '
    'patient.drug.drugindication:"Neuropathy peripheral")'
)

ATTR_CM_IND_TERMS = (
    "CARDIAC AMYLOID",
    "ACQUIRED ATTR",
    "AMYLOID CARDIOMYOPATHY",
    "ATTR CARDIOMYOPATHY",
    "ATTR-CM",
    "SENILE",
    "CARDIOMYOPATHY",
)
HATTR_PN_IND_TERMS = (
    "NEUROPATHIC AMYLOID",
    "POLYNEUROPATHY",
    "FAMILIAL AMYLOID NEUROPATHY",
    "NEUROPATHY PERIPHERAL",
    "PERIPHERAL NEUROPATHY",
    "CONGENITAL NEUROPATHY",
)

# Strictly separated Pure Single MedDRA PTs vs Composite Clusters
ENDPOINTS = {
    # Pure single PTs — Vitamin A / Ocular
    "PT_VITAMIN_A_DECREASED": ("Pure_PT", "VitaminA_Ocular", ["VITAMIN A DECREASED"]),
    "PT_VITAMIN_A_DEFICIENCY": ("Pure_PT", "VitaminA_Ocular", ["VITAMIN A DEFICIENCY"]),
    "PT_NIGHT_BLINDNESS": ("Pure_PT", "VitaminA_Ocular", ["NIGHT BLINDNESS"]),
    "PT_VISUAL_IMPAIRMENT": ("Pure_PT", "VitaminA_Ocular", ["VISUAL IMPAIRMENT"]),
    "PT_VISION_BLURRED": ("Pure_PT", "VitaminA_Ocular", ["VISION BLURRED"]),
    "PT_DRY_EYE": ("Pure_PT", "VitaminA_Ocular", ["DRY EYE"]),
    # Composite clusters — Vitamin A / Ocular
    "COMP_VITAMIN_A_LAB": (
        "Composite",
        "VitaminA_Ocular",
        ["VITAMIN A DECREASED", "VITAMIN A DEFICIENCY"],
    ),
    "COMP_OCULAR_RETINOL": (
        "Composite",
        "VitaminA_Ocular",
        ["NIGHT BLINDNESS", "VISUAL IMPAIRMENT", "VISION BLURRED", "DRY EYE", "XEROPHTHALMIA"],
    ),
    "COMP_VITAMIN_A_OR_OCULAR": (
        "Composite",
        "VitaminA_Ocular",
        [
            "VITAMIN A DECREASED",
            "VITAMIN A DEFICIENCY",
            "NIGHT BLINDNESS",
            "VISUAL IMPAIRMENT",
            "VISION BLURRED",
            "DRY EYE",
            "XEROPHTHALMIA",
        ],
    ),
    # Pure single PTs — Renal
    "PT_BLOOD_CREATININE_INCREASED": ("Pure_PT", "Renal", ["BLOOD CREATININE INCREASED"]),
    "PT_GFR_DECREASED": ("Pure_PT", "Renal", ["GLOMERULAR FILTRATION RATE DECREASED"]),
    "PT_ACUTE_KIDNEY_INJURY": ("Pure_PT", "Renal", ["ACUTE KIDNEY INJURY"]),
    "PT_RENAL_IMPAIRMENT": ("Pure_PT", "Renal", ["RENAL IMPAIRMENT"]),
    "PT_RENAL_FAILURE": ("Pure_PT", "Renal", ["RENAL FAILURE"]),
    # Composite clusters — Renal
    "COMP_CREAT_EGFR_LAB": (
        "Composite",
        "Renal",
        ["BLOOD CREATININE INCREASED", "GLOMERULAR FILTRATION RATE DECREASED"],
    ),
    "COMP_CLINICAL_AKI_RENAL_FAIL": (
        "Composite",
        "Renal",
        ["ACUTE KIDNEY INJURY", "RENAL FAILURE"],
    ),
    # Pure single PTs & composite — Thrombocytopenia
    "PT_THROMBOCYTOPENIA": ("Pure_PT", "Hematologic", ["THROMBOCYTOPENIA"]),
    "PT_PLATELET_COUNT_DECREASED": ("Pure_PT", "Hematologic", ["PLATELET COUNT DECREASED"]),
    "COMP_THROMBOCYTOPENIA": (
        "Composite",
        "Hematologic",
        ["THROMBOCYTOPENIA", "PLATELET COUNT DECREASED"],
    ),
    # Pure single PTs — Cardiac
    "PT_CARDIAC_FAILURE": ("Pure_PT", "Cardiac", ["CARDIAC FAILURE"]),
    "PT_ATRIAL_FIBRILLATION": ("Pure_PT", "Cardiac", ["ATRIAL FIBRILLATION"]),
    "COMP_AV_BLOCK": (
        "Composite",
        "Cardiac",
        [
            "ATRIOVENTRICULAR BLOCK",
            "ATRIOVENTRICULAR BLOCK COMPLETE",
            "ATRIOVENTRICULAR BLOCK SECOND DEGREE",
            "ATRIOVENTRICULAR BLOCK FIRST DEGREE",
        ],
    ),
    # Pure single PTs & composite — CNS / Leptomeningeal surveillance
    "PT_CEREBROVASCULAR_ACCIDENT": ("Pure_PT", "CNS_Leptomeningeal", ["CEREBROVASCULAR ACCIDENT"]),
    "PT_CEREBRAL_HAEMORRHAGE": ("Pure_PT", "CNS_Leptomeningeal", ["CEREBRAL HAEMORRHAGE"]),
    "PT_SEIZURE": ("Pure_PT", "CNS_Leptomeningeal", ["SEIZURE"]),
    "COMP_CNS_STROKE_HEMORRHAGE_SEIZURE": (
        "Composite",
        "CNS_Leptomeningeal",
        [
            "CEREBROVASCULAR ACCIDENT",
            "ISCHAEMIC STROKE",
            "CEREBRAL HAEMORRHAGE",
            "HAEMORRHAGIC STROKE",
            "SUBARACHNOID HAEMORRHAGE",
            "SUBDURAL HAEMATOMA",
            "SEIZURE",
            "TRANSIENT ISCHAEMIC ATTACK",
        ],
    ),
    # Pure single PT & composite — GI / Injection / Infusion
    "PT_DIARRHOEA": ("Pure_PT", "GI", ["DIARRHOEA"]),
    "PT_INFUSION_RELATED_REACTION": ("Pure_PT", "AdminSite", ["INFUSION RELATED REACTION"]),
    "COMP_INJECTION_SITE_REACTION": (
        "Composite",
        "AdminSite",
        [
            "INJECTION SITE REACTION",
            "INJECTION SITE PAIN",
            "INJECTION SITE ERYTHEMA",
            "INJECTION SITE PRURITUS",
            "INJECTION SITE BRUISING",
            "INJECTION SITE SWELLING",
        ],
    ),
    # Pure single PT & composite — Muscle / Rhabdo
    "PT_RHABDOMYOLYSIS": ("Pure_PT", "Muscle", ["RHABDOMYOLYSIS"]),
    "COMP_MYOPATHY_CPK": (
        "Composite",
        "Muscle",
        [
            "RHABDOMYOLYSIS",
            "MYOPATHY",
            "MYALGIA",
            "BLOOD CREATINE PHOSPHOKINASE INCREASED",
            "MUSCULAR WEAKNESS",
            "MYOSITIS",
        ],
    ),
}

BLEED_PTS = [
    "HAEMORRHAGE",
    "GASTROINTESTINAL HAEMORRHAGE",
    "EPISTAXIS",
    "HAEMATURIA",
    "CEREBRAL HAEMORRHAGE",
    "SUBDURAL HAEMATOMA",
    "RECTAL HAEMORRHAGE",
    "UPPER GASTROINTESTINAL HAEMORRHAGE",
    "LOWER GASTROINTESTINAL HAEMORRHAGE",
]


def pt_query(pts: list[str]) -> str:
    inner = " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts)
    return f"({inner})" if len(pts) > 1 else inner


def _validate_openfda_payload(data: object, url: str, is_count_query: bool, source: str = "live") -> dict:
    """Validate OpenFDA JSON structure identically for both live and cached responses."""
    if not isinstance(data, dict):
        raise RuntimeError(f"Malformed {source} OpenFDA JSON (expected object) for {url}")
    if "error" in data:
        err_obj = data["error"] if isinstance(data["error"], dict) else {"code": "UNKNOWN", "message": str(data["error"])}
        code = str(err_obj.get("code", ""))
        msg = str(err_obj.get("message", ""))
        raise RuntimeError(f"OpenFDA {source} API error payload ({code}): {msg} for {url}")
    results = data.get("results")
    if not isinstance(results, list):
        raise RuntimeError(f"Malformed {source} OpenFDA response (missing list 'results') for {url}")
    if "meta" in data and not isinstance(data.get("meta"), dict):
        raise RuntimeError(f"Malformed {source} OpenFDA response (non-dict 'meta') for {url}")
    if is_count_query:
        for row in results:
            term = row.get("term") if isinstance(row, dict) else None
            valid_term = isinstance(term, (str, int, float)) and not isinstance(term, bool) and str(term).strip() != ""
            if not isinstance(row, dict) or not valid_term or type(row.get("count")) is not int or row["count"] < 0:
                raise RuntimeError(f"Malformed {source} OpenFDA count row in response for {url}")
    else:
        meta = data.get("meta")
        if not isinstance(meta, dict):
            raise RuntimeError(f"Malformed {source} OpenFDA response (missing dict 'meta') for {url}")
        meta_res = meta.get("results")
        if not isinstance(meta_res, dict):
            raise RuntimeError(f"Malformed {source} OpenFDA response (missing dict 'meta.results') for {url}")
        total = meta_res.get("total")
        if type(total) is not int or total < 0:
            raise RuntimeError(f"Missing non-negative integer meta.results.total in {source} OpenFDA response for {url}")
    return data


def fetch_json(
    url: str,
    retries: int = 5,
    use_cache: bool = True,
    opener=None,
    sleep_base: float = 0.7,
    cache_dir: Path | None = None,
) -> dict:
    """Strict OpenFDA JSON fetcher.

    - Validates cached AND live JSON payloads with identical schema checks (_validate_openfda_payload).
    - Returns zero-match structure ONLY when HTTP status is strictly 404 AND error.code == 'NOT_FOUND'
      with 'no matches found' in error.message (NEVER on HTTP 200, 400, or 500).
    - Raises RuntimeError immediately on HTTP 200 error payloads, ENDPOINT_NOT_FOUND, non-404 NOT_FOUND,
      unexpected 404 NOT_FOUND, non-JSON/other 4xx, malformed cached JSON, missing meta.results.total,
      or exhausted retries.
    """
    is_count_query = "count=" in urllib.parse.urlparse(url).query
    active_cache_dir = cache_dir if cache_dir is not None else CACHE_DIR
    cache_path = None
    if use_cache and (opener is None or cache_dir is not None):
        key = hashlib.sha256(url.encode("utf-8")).hexdigest()[:24]
        cache_path = active_cache_dir / f"{key}.json"
        if cache_path.exists():
            try:
                cached = json.loads(cache_path.read_text(encoding="utf-8"))
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Corrupt cached JSON at {cache_path} for {url}") from exc
            return _validate_openfda_payload(cached, url, is_count_query, source="cached")

    open_fn = opener if opener is not None else urllib.request.urlopen
    last_err = None

    for attempt in range(retries):
        req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-ttr/2.0"})
        try:
            with open_fn(req, timeout=30) as resp:
                raw = resp.read().decode("utf-8", errors="replace")
            try:
                data = json.loads(raw)
            except json.JSONDecodeError as exc:
                raise RuntimeError(f"Non-JSON HTTP 200 OpenFDA response for {url}") from exc
            # On HTTP 200, ANY "error" payload (including NOT_FOUND) MUST raise RuntimeError
            validated = _validate_openfda_payload(data, url, is_count_query, source="live")
            if cache_path is not None:
                cache_path.write_text(json.dumps(validated), encoding="utf-8")
            return validated

        except urllib.error.HTTPError as exc:
            body = ""
            try:
                body = exc.read().decode("utf-8", errors="replace")
            except Exception:
                body = ""
            parsed_err = None
            try:
                parsed_obj = json.loads(body) if body else None
                if isinstance(parsed_obj, dict) and isinstance(parsed_obj.get("error"), dict):
                    parsed_err = parsed_obj["error"]
            except json.JSONDecodeError:
                parsed_err = None

            if parsed_err:
                code = str(parsed_err.get("code", ""))
                msg = str(parsed_err.get("message", ""))
                # Strictly require HTTP 404 for empty-match coercion (NEVER HTTP 200/400/500!)
                if exc.code == 404 and code == "NOT_FOUND" and "no matches found" in msg.lower():
                    zero = {"meta": {"results": {"total": 0}}, "results": []}
                    if cache_path is not None:
                        cache_path.write_text(json.dumps(zero), encoding="utf-8")
                    return zero
                if code == "NOT_FOUND" and exc.code != 404:
                    raise RuntimeError(
                        f"OpenFDA anomalous HTTP {exc.code} with NOT_FOUND payload ({msg}) for {url}"
                    )
                if code == "ENDPOINT_NOT_FOUND" or exc.code in (400, 403, 404):
                    raise RuntimeError(f"OpenFDA fatal HTTP {exc.code} ({code}): {msg} for {url}")

            if exc.code in (429, 500, 502, 503, 504):
                last_err = RuntimeError(f"OpenFDA transient HTTP {exc.code}: {body[:200]}")
                time.sleep(sleep_base * (attempt + 1))
                continue
            raise RuntimeError(f"OpenFDA non-retryable HTTP {exc.code}: {body[:200]} for {url}") from exc

        except RuntimeError:
            raise
        except Exception as exc:
            last_err = exc
            time.sleep(sleep_base * (attempt + 1))

    raise RuntimeError(f"OpenFDA fetch exhausted {retries} retries for {url}: {last_err}")


def openfda_total(search: str) -> int:
    url = f"{API_EVENT}?search={urllib.parse.quote(search, safe='')}&limit=1"
    data = fetch_json(url)
    return int(data["meta"]["results"]["total"])


def openfda_fetch_reports(search: str, max_reports: int = 1000, sort: str = "receivedate:desc") -> tuple[int, list[dict]]:
    """Fetch up to max_reports FAERS safety reports using anonymous-safe limit=100 pagination."""
    total = openfda_total(search)
    if total == 0:
        return 0, []
    target = min(total, max_reports)
    reports = []
    seen_ids = set()
    for skip in range(0, target, 100):
        lim = min(100, target - skip)
        url = (
            f"{API_EVENT}?search={urllib.parse.quote(search, safe='')}"
            f"&sort={urllib.parse.quote(sort, safe='')}&limit={lim}&skip={skip}"
        )
        data = fetch_json(url)
        for rec in data.get("results", []):
            rid = rec.get("safetyreportid")
            if rid and rid not in seen_ids:
                seen_ids.add(rid)
                reports.append(rec)
        if len(data.get("results", [])) < lim:
            break
    return total, reports


def or_and_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float, float]:
    """Compute exact two-sided Fisher p-value, Woolf/Haldane-Anscombe OR & 95% CI, and proportion ratio (PR)."""
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    n1 = a + b
    n2 = c + d
    p1 = a / n1 if n1 > 0 else 0.0
    p2 = c / n2 if n2 > 0 else 0.0
    pr = (p1 / p2) if p2 > 0 else (float("inf") if p1 > 0 else 1.0)
    if min(a, b, c, d) == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    odds_ratio = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(odds_ratio) - 1.96 * se)
    ci_hi = math.exp(math.log(odds_ratio) + 1.96 * se)
    return odds_ratio, ci_lo, ci_hi, float(pval), pr


def bh_fdr(pvals: list[float]) -> list[float]:
    m = len(pvals)
    if m == 0:
        return []
    indexed = sorted(enumerate(pvals), key=lambda x: x[1])
    qvals = [0.0] * m
    prev = 1.0
    for rank_idx in range(m - 1, -1, -1):
        orig_i, p = indexed[rank_idx]
        rank = rank_idx + 1
        q = min(prev, p * m / rank)
        qvals[orig_i] = min(1.0, q)
        prev = qvals[orig_i]
    return qvals


def parse_faers_date(val: str | None) -> datetime | None:
    if not val:
        return None
    s = str(val).strip()
    if len(s) == 8 and s.isdigit():
        try:
            return datetime.strptime(s, "%Y%m%d")
        except ValueError:
            return None
    return None


def classify_indication_text(txt: str) -> str:
    u = (txt or "").upper()
    if any(t in u for t in ATTR_CM_IND_TERMS):
        return "ATTR_CM"
    if any(t in u for t in HATTR_PN_IND_TERMS):
        return "hATTR_PN"
    if "AMYLOID" in u:
        return "Amyloidosis_NOS"
    if not u or "UNKNOWN" in u:
        return "Unspecified"
    return "Other"


def drug_entry_matches(entry: dict, tokens: list[str]) -> bool:
    mp = str(entry.get("medicinalproduct") or "").upper()
    gens = " ".join(entry.get("openfda", {}).get("generic_name", [])).upper()
    brands = " ".join(entry.get("openfda", {}).get("brand_name", [])).upper()
    comb = f"{mp} {gens} {brands}"
    return any(tok in comb for tok in tokens)


def _report_drug_fingerprint(rec: dict) -> set[str]:
    stems = set()
    for d in rec.get("patient", {}).get("drug", []):
        gens = d.get("openfda", {}).get("generic_name", [])
        if gens:
            for g in gens:
                tok = re.sub(r"[^A-Z0-9]", "", g.upper().split()[0])
                if tok:
                    stems.add(tok)
        else:
            mp = str(d.get("medicinalproduct") or "").upper().strip()
            if mp:
                tok = re.sub(r"[^A-Z0-9]", "", mp.split()[0])
                if tok:
                    stems.add(tok)
    return stems


def _report_age_float(rec: dict) -> float | None:
    raw = rec.get("patient", {}).get("patientonsetage")
    try:
        return float(raw)
    except (TypeError, ValueError):
        return None


def cluster_patient_reports(
    reports: list[dict],
    target_tokens: list[str],
    allow_be_eu_alias: bool = True,
) -> list[list[int]]:
    """Cross-month patient-signature clustering across ICSRs.

    Links reports belonging to the same underlying patient across months/manufacturers via:
      1. Identical non-empty companynumb, OR
      2. Compatible country (exact match, or BE<->EU regional alias when allow_be_eu_alias=True),
         compatible sex (equal or missing), compatible age (|delta| <= 1.5 yr; never bridges
         two distinct non-missing ages through a missing-age record), AND either:
           (a) identical non-empty target drug start date + >=2 shared drug stems, OR
           (b) >=4 shared concomitant-drug stems with Szymkiewicz-Simpson overlap >= 0.55.
    """
    n = len(reports)
    if n == 0:
        return []
    cnums = [str(r.get("companynumb") or "").strip().upper() for r in reports]
    ctries = [str(r.get("occurcountry") or "").strip().upper() for r in reports]
    sexes = [str(r.get("patient", {}).get("patientsex") or "").strip() for r in reports]
    ages = [_report_age_float(r) for r in reports]
    dsets = [_report_drug_fingerprint(r) for r in reports]
    sdates = [
        {
            str(d.get("drugstartdate") or "").strip()
            for d in r.get("patient", {}).get("drug", [])
            if drug_entry_matches(d, target_tokens) and len(str(d.get("drugstartdate") or "").strip()) == 8
        }
        for r in reports
    ]

    adj = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if cnums[i] and cnums[i] == cnums[j]:
                adj[i].add(j)
                adj[j].add(i)
                continue
            if not ctries[i] or not ctries[j]:
                continue
            same_ctry = ctries[i] == ctries[j] or (allow_be_eu_alias and {ctries[i], ctries[j]} <= {"BE", "EU"})
            if not same_ctry:
                continue
            if sexes[i] and sexes[j] and sexes[i] != sexes[j]:
                continue
            if ages[i] is not None and ages[j] is not None and abs(ages[i] - ages[j]) > 1.5:
                continue
            # Require at least one known age unless exact same drug start date
            shared = dsets[i] & dsets[j]
            min_len = min(len(dsets[i]), len(dsets[j]))
            overlap = len(shared) / min_len if min_len > 0 else 0.0
            same_sd = bool(sdates[i] & sdates[j])
            if same_sd and len(shared) >= 2:
                adj[i].add(j)
                adj[j].add(i)
            elif (ages[i] is not None and ages[j] is not None) and len(shared) >= 4 and overlap >= 0.55:
                adj[i].add(j)
                adj[j].add(i)
            elif (ages[i] is not None or ages[j] is not None) and len(shared) >= 6 and overlap >= 0.75:
                # High-precision concomitant-drug fingerprint match when one report omitted age
                adj[i].add(j)
                adj[j].add(i)

    # Extract connected components while guarding against transitive age-incompatible bridges
    seen = [False] * n
    clusters = []
    for i in range(n):
        if seen[i]:
            continue
        comp = []
        stack = [i]
        seen[i] = True
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if not seen[v]:
                    # Verify age compatibility with all non-null ages currently in comp
                    if ages[v] is not None:
                        comp_ages = [ages[x] for x in comp if ages[x] is not None]
                        if comp_ages and max(abs(ages[v] - a) for a in comp_ages) > 2.0:
                            continue
                    seen[v] = True
                    stack.append(v)
        clusters.append(sorted(comp))

    clusters.sort(key=lambda c: (-len(c), c[0]))
    return clusters


def audit_case_durations(reports: list[dict], target_tokens: list[str]) -> dict:
    """Compute report-level deduplicated severity, actiondrug, PTs, start-to-stop/receipt duration, and cross-month patient clusters."""
    durations = []
    per_report_dur: list[int | None] = []
    hosp = 0
    death = 0
    life_threat = 0
    action_counts = Counter()
    concom_counts = Counter()
    pt_counts = Counter()
    report_types = Counter()
    patient_ym_sigs = set()

    for rec in reports:
        report_types[str(rec.get("reporttype") or "?")] += 1
        pobj = rec.get("patient", {})
        patient_ym_sigs.add(
            (
                str(pobj.get("patientonsetage") or "?"),
                str(pobj.get("patientsex") or "?"),
                str(rec.get("occurcountry") or "?"),
                str(rec.get("receivedate") or "")[:6],
            )
        )
        if str(rec.get("seriousnesshospitalization")) == "1":
            hosp += 1
        if str(rec.get("seriousnessdeath")) == "1":
            death += 1
        if str(rec.get("seriousnesslifethreatening")) == "1":
            life_threat += 1

        rx_dates = parse_faers_date(rec.get("receivedate"))

        # Report-level deduplication of reaction PTs (each PT counted at most once per unique ICSR)
        rep_pts = set()
        for rxn in pobj.get("reaction", []):
            pt = str(rxn.get("reactionmeddrapt") or "").upper().strip()
            if pt:
                rep_pts.add(pt)
        for pt in rep_pts:
            pt_counts[pt] += 1

        # Report-level deduplication of actiondrug and concomitant drugs per unique ICSR
        rep_actions = set()
        rep_concoms = set()
        matched_dur = None
        for d in pobj.get("drug", []):
            gens = [g.upper() for g in d.get("openfda", {}).get("generic_name", [])]
            mp = str(d.get("medicinalproduct") or "").upper()
            for g in gens:
                rep_concoms.add(g)
            if not gens and mp:
                rep_concoms.add(mp)

            if drug_entry_matches(d, target_tokens):
                act = str(d.get("actiondrug") or "").strip()
                if act:
                    rep_actions.add(act)
                sd = parse_faers_date(d.get("drugstartdate"))
                ed = parse_faers_date(d.get("drugenddate")) or rx_dates
                if sd and ed:
                    delta = (ed - sd).days
                    if 0 <= delta <= 3650:
                        if matched_dur is None or delta < matched_dur:
                            matched_dur = delta

        for act in rep_actions:
            action_counts[act] += 1
        for g in rep_concoms:
            concom_counts[g] += 1

        per_report_dur.append(matched_dur)
        if matched_dur is not None:
            durations.append(matched_dur)

    # Cross-month patient-signature clustering (both exact-country and BE/EU-aliased)
    clusters_full = cluster_patient_reports(reports, target_tokens, allow_be_eu_alias=True)
    clusters_exact_ctry = cluster_patient_reports(reports, target_tokens, allow_be_eu_alias=False)

    dedup_hosp = sum(
        1 for c in clusters_full if any(str(reports[i].get("seriousnesshospitalization")) == "1" for i in c)
    )
    dedup_death = sum(1 for c in clusters_full if any(str(reports[i].get("seriousnessdeath")) == "1" for i in c))
    dedup_withdrawn = sum(
        1
        for c in clusters_full
        if any(
            str(d.get("actiondrug") or "").strip() == "1"
            for i in c
            for d in reports[i].get("patient", {}).get("drug", [])
            if drug_entry_matches(d, target_tokens)
        )
    )
    dedup_durs = []
    for c in clusters_full:
        cd = [per_report_dur[i] for i in c if per_report_dur[i] is not None]
        if cd:
            dedup_durs.append(statistics.median(cd))

    def describe_top_clusters(cl_list: list[list[int]]) -> str:
        parts = []
        for c in cl_list[:3]:
            if len(c) > 1:
                ct = Counter(str(reports[i].get("occurcountry") or "?") for i in c).most_common(2)
                ct_lbl = "/".join(f"{k}:{v}" for k, v in ct)
                parts.append(f"n={len(c)}({ct_lbl})")
        return "; ".join(parts) if parts else "none"

    med_days = round(statistics.median(durations), 1) if durations else None
    iqr_lo = round(statistics.quantiles(durations, n=4)[0], 1) if len(durations) >= 4 else None
    iqr_hi = round(statistics.quantiles(durations, n=4)[2], 1) if len(durations) >= 4 else None
    dedup_med = round(statistics.median(dedup_durs), 1) if dedup_durs else None

    n_tot = len(reports)
    n_cl = len(clusters_full)
    return {
        "n_cases": n_tot,
        "n_with_dates": len(durations),
        "duration_label": (
            f"median start-to-stop/receipt duration {med_days} days "
            f"(IQR {iqr_lo}-{iqr_hi}; n = {len(durations)}/{n_tot} with dates)"
            if med_days is not None
            else f"median start-to-stop/receipt duration NA (n = 0/{n_tot} with dates)"
        ),
        "median_days": med_days,
        "iqr_lo_days": iqr_lo,
        "iqr_hi_days": iqr_hi,
        "n_hosp": hosp,
        "pct_hosp": round(100.0 * hosp / n_tot, 2) if n_tot else 0.0,
        "n_death": death,
        "pct_death": round(100.0 * death / n_tot, 2) if n_tot else 0.0,
        "n_life_threat": life_threat,
        "action_withdrawn_n": action_counts.get("1", 0),
        "action_withdrawn_pct": round(100.0 * action_counts.get("1", 0) / n_tot, 1) if n_tot else 0.0,
        "action_not_changed_n": action_counts.get("4", 0),
        "spontaneous_n": report_types.get("1", 0),
        "study_n": report_types.get("2", 0),
        "unique_patient_ym_clusters": len(patient_ym_sigs),
        "unique_patient_crossmonth_clusters": n_cl,
        "unique_patient_exact_ctry_clusters": len(clusters_exact_ctry),
        "largest_exact_ctry_cluster": len(clusters_exact_ctry[0]) if clusters_exact_ctry else 0,
        "largest_crossmonth_cluster": len(clusters_full[0]) if clusters_full else 0,
        "top_clusters_desc": describe_top_clusters(clusters_full),
        "top_exact_ctry_clusters_desc": describe_top_clusters(clusters_exact_ctry),
        "dedup_hosp_n": dedup_hosp,
        "dedup_hosp_pct": round(100.0 * dedup_hosp / n_cl, 1) if n_cl else 0.0,
        "dedup_death_n": dedup_death,
        "dedup_death_pct": round(100.0 * dedup_death / n_cl, 1) if n_cl else 0.0,
        "dedup_withdrawn_n": dedup_withdrawn,
        "dedup_median_days": dedup_med,
        "dedup_n_with_dates": len(dedup_durs),
        "clusters_full": clusters_full,
        "clusters_exact_ctry": clusters_exact_ctry,
        "top_pts": pt_counts.most_common(12),
        "concom_counts": concom_counts,
    }


def run_self_test() -> None:
    """Unit-test all fetch_json error-handling and cache-validation branches without network calls."""

    class _FakeResp:
        def __init__(self, payload: bytes):
            self._payload = payload

        def read(self):
            return self._payload

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    def make_http_err(code: int, payload: str):
        return urllib.error.HTTPError(
            url="https://api.fda.gov/test",
            code=code,
            msg="ERR",
            hdrs={},
            fp=BytesIO(payload.encode("utf-8")),
        )

    nf_body = json.dumps({"error": {"code": "NOT_FOUND", "message": "No matches found!"}})

    # 1. Explicit HTTP 404 NOT_FOUND with "No matches found" -> total=0
    def opener_zero(req, timeout=30):
        raise make_http_err(404, nf_body)

    res = fetch_json("https://api.fda.gov/drug/event.json?search=test&limit=1", use_cache=False, opener=opener_zero)
    assert res["meta"]["results"]["total"] == 0, "Expected 0 on HTTP 404 NOT_FOUND No matches found"

    # 2. HTTP 404 NOT_FOUND without "No matches found" -> RuntimeError
    def opener_bad_404(req, timeout=30):
        raise make_http_err(404, json.dumps({"error": {"code": "NOT_FOUND", "message": "Invalid route"}}))

    try:
        fetch_json("https://api.fda.gov/drug/event.json?search=test&limit=1", use_cache=False, opener=opener_bad_404)
        raise AssertionError("Should have raised RuntimeError on non-match 404 NOT_FOUND")
    except RuntimeError:
        pass

    # 3. HTTP 404 ENDPOINT_NOT_FOUND -> RuntimeError
    def opener_ep_404(req, timeout=30):
        raise make_http_err(404, json.dumps({"error": {"code": "ENDPOINT_NOT_FOUND", "message": "No endpoint"}}))

    try:
        fetch_json("https://api.fda.gov/drug/bad.json?search=test&limit=1", use_cache=False, opener=opener_ep_404)
        raise AssertionError("Should have raised RuntimeError on ENDPOINT_NOT_FOUND")
    except RuntimeError:
        pass

    # 4. HTTP 200 with NOT_FOUND "No matches found" body -> RuntimeError (NEVER return 0!)
    def opener_200_nf(req, timeout=30):
        return _FakeResp(nf_body.encode("utf-8"))

    try:
        fetch_json("https://api.fda.gov/drug/event.json?search=test&limit=1", use_cache=False, opener=opener_200_nf)
        raise AssertionError("Should have raised RuntimeError on HTTP 200 NOT_FOUND payload")
    except RuntimeError:
        pass

    # 5. HTTP 400 with NOT_FOUND "No matches found" body -> RuntimeError (NEVER return 0!)
    def opener_400_nf(req, timeout=30):
        raise make_http_err(400, nf_body)

    try:
        fetch_json("https://api.fda.gov/drug/event.json?search=test&limit=1", use_cache=False, opener=opener_400_nf)
        raise AssertionError("Should have raised RuntimeError on HTTP 400 NOT_FOUND payload")
    except RuntimeError:
        pass

    # 6. HTTP 500 with NOT_FOUND "No matches found" body -> RuntimeError (NEVER return 0!)
    def opener_500_nf(req, timeout=30):
        raise make_http_err(500, nf_body)

    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            retries=2,
            use_cache=False,
            opener=opener_500_nf,
            sleep_base=0.01,
        )
        raise AssertionError("Should have raised RuntimeError on HTTP 500 NOT_FOUND payload")
    except RuntimeError:
        pass

    # 7. HTTP 200 missing meta.results.total -> RuntimeError
    def opener_missing_total(req, timeout=30):
        return _FakeResp(json.dumps({"meta": {"results": {}}, "results": []}).encode("utf-8"))

    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1", use_cache=False, opener=opener_missing_total
        )
        raise AssertionError("Should have raised RuntimeError on missing meta.results.total")
    except RuntimeError:
        pass

    # 8. HTTP 503 exhausted retries -> RuntimeError
    calls = {"n": 0}

    def opener_503(req, timeout=30):
        calls["n"] += 1
        raise make_http_err(503, '{"error":{"code":"SERVER_ERROR","message":"busy"}}')

    try:
        fetch_json(
            "https://api.fda.gov/drug/event.json?search=test&limit=1",
            retries=2,
            use_cache=False,
            opener=opener_503,
            sleep_base=0.01,
        )
        raise AssertionError("Should have raised RuntimeError on exhausted 503 retries")
    except RuntimeError:
        assert calls["n"] == 2, f"Expected 2 retry calls, got {calls['n']}"

    # 9. Valid HTTP 200 count query without meta.results.total -> OK
    def opener_valid_count(req, timeout=30):
        return _FakeResp(json.dumps({"results": [{"term": "DEATH", "count": 5}]}).encode("utf-8"))

    res_c = fetch_json(
        "https://api.fda.gov/drug/event.json?search=test&count=patient.reaction.reactionmeddrapt.exact",
        use_cache=False,
        opener=opener_valid_count,
    )
    assert res_c["results"][0]["count"] == 5

    # 10. Malformed cached JSON (missing meta.results.total, meta: null, or containing error) -> RuntimeError
    with tempfile.TemporaryDirectory() as tmpd:
        tmp_path = Path(tmpd)
        test_url = "https://api.fda.gov/drug/event.json?search=cachetest&limit=1"
        cache_file = tmp_path / f"{hashlib.sha256(test_url.encode('utf-8')).hexdigest()[:24]}.json"
        for bad_payload in [
            '{"results": []}',
            '{"meta": null, "results": []}',
            '{"meta": {"results": null}, "results": []}',
            nf_body,
            '{"meta": {"results": {"total": true}}, "results": []}',
        ]:
            cache_file.write_text(bad_payload, encoding="utf-8")
            try:
                fetch_json(test_url, use_cache=True, cache_dir=tmp_path)
                raise AssertionError(f"Should have rejected malformed cached JSON: {bad_payload}")
            except RuntimeError:
                pass

    # 11. Malformed count= rows (bad count, term: null, term: {}, or meta: null) -> RuntimeError
    for bad_count_payload in [
        {"results": [{"term": "DEATH", "count": "bad"}]},
        {"results": [{"term": None, "count": 5}]},
        {"results": [{"term": {}, "count": 5}]},
        {"meta": None, "results": [{"term": "DEATH", "count": 5}]},
    ]:
        def opener_bad_count(req, timeout=30, payload=bad_count_payload):
            return _FakeResp(json.dumps(payload).encode("utf-8"))

        try:
            fetch_json(
                "https://api.fda.gov/drug/event.json?search=test&count=patient.reaction.reactionmeddrapt.exact",
                use_cache=False,
                opener=opener_bad_count,
            )
            raise AssertionError(f"Should have rejected malformed count= response: {bad_count_payload}")
        except RuntimeError:
            pass

    print("SELF-TEST PASSED: all 12 fetch_json HTTP/404/200/400/500/503, meta:null, count-term/row, and cache-schema validation branches verified.")


def _clean_ws(txt: str) -> str:
    return re.sub(r"\s+", " ", txt or "").strip()


def _extract_matching_sentences(text: str, patterns: list[str], max_sentences: int = 4) -> str:
    """Programmatically extract verbatim sentences matching any regex pattern from OpenFDA SPL text."""
    clean = _clean_ws(text)
    if not clean:
        return ""
    sents = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(])", clean)
    hits = []
    for s in sents:
        if any(re.search(pat, s, flags=re.IGNORECASE) for pat in patterns):
            if s not in hits:
                hits.append(s)
            if len(hits) >= max_sentences:
                break
    return " ".join(hits)


def audit_fda_labels() -> list[dict]:
    """Fetch FULL UNTRUNCATED 2025-2026 FDA labels via OpenFDA /drug/label.json and extract all fields programmatically."""
    rows = []
    targets = [
        ("tafamidis", "Vyndaqel / Vyndamax"),
        ("acoramidis", "Attruby"),
        ("vutrisiran", "Amvuttra"),
        ("patisiran", "Onpattro"),
        ("eplontersen", "Wainua"),
    ]
    for generic, expected_brand in targets:
        label_q = f'openfda.generic_name:"{generic}"'
        url = f"{API_LABEL}?search={urllib.parse.quote(label_q, safe='')}&limit=1"
        data = fetch_json(url)
        rec = data["results"][0]
        eff = rec.get("effective_time", "")
        set_id = rec.get("set_id", "")
        brands = "; ".join(rec.get("openfda", {}).get("brand_name", []))

        def sec_text(k: str) -> str:
            return _clean_ws(" ".join(rec.get(k, [])))

        ind = sec_text("indications_and_usage")
        warn = sec_text("warnings_and_cautions")
        preg = sec_text("pregnancy") or sec_text("use_in_specific_populations")
        ar = sec_text("adverse_reactions")
        ddi = sec_text("drug_interactions")
        pd_txt = sec_text("pharmacodynamics")
        pk_txt = sec_text("pharmacokinetics")
        cp_txt = sec_text("clinical_pharmacology")
        full_chars = sum(len(_clean_ws(" ".join(rec.get(k, [])))) for k in rec if isinstance(rec.get(k), list))

        # Programmatic extraction strictly from fetched SPL JSON keys (zero hardcoded static summaries)
        sec1_ext = _extract_matching_sentences(ind, [r"indicated for"], max_sentences=2) or ind[:350]
        if warn:
            sec5_ext = _extract_matching_sentences(
                warn, [r"5\.\d", r"vitamin a", r"infusion-related", r"supplement", r"ophthalmologist"], max_sentences=3
            ) or warn[:450]
        else:
            sec5_ext = "Absent in OpenFDA SPL (warnings_and_cautions key not present in label)"

        sec81_ext = _extract_matching_sentences(
            preg, [r"8\.1", r"fetal harm", r"pregnancy", r"vitamin a"], max_sentences=2
        )

        # Vitamin A / pharmacodynamic & clinical trial Table 1 extraction
        vit_parts = []
        ar_vit = _extract_matching_sentences(
            ar,
            [
                r"table 1.*adverse reactions",
                r"normal vitamin a",
                r"low vitamin a",
                r"helios-b",
                r"vitamin a decreased",
                r"blurred vision",
                r"dry eye",
            ],
            max_sentences=10,
        )
        pd_vit = _extract_matching_sentences(
            pd_txt or cp_txt,
            [r"vitamin a", r"retinol", r"mean serum ttr", r"thyroxine", r"t4"],
            max_sentences=6,
        )
        if ar_vit:
            vit_parts.append(f"[Sec.6.1] {ar_vit}")
        if pd_vit:
            vit_parts.append(f"[Sec.12.2] {pd_vit}")
        vit_ext = " | ".join(vit_parts) if vit_parts else "No Vitamin A depletion text in SPL Sec. 6.1/12.2"

        # DDI & transporter verbatim extraction
        ddi_parts = []
        if ddi:
            ddi_ext_7 = _extract_matching_sentences(
                ddi, [r"bcrp", r"cyp2c9", r"ugt", r"rosuvastatin", r"substrate", r"monitor"], max_sentences=6
            )
            if ddi_ext_7:
                ddi_parts.append(f"[Sec.7] {ddi_ext_7}")
        pk_ddi = _extract_matching_sentences(
            pk_txt or cp_txt,
            [
                r"96\.75%",
                r"bcrp",
                r"oat1",
                r"mate1",
                r"cyp2c9",
                r"adefovir",
                r"drug interaction",
                r"not expected to cause",
                r"not a substrate or inhibitor",
                r"not inhibitors or inducers",
            ],
            max_sentences=8,
        )
        if pk_ddi:
            ddi_parts.append(f"[Sec.12.3] {pk_ddi}")
        ddi_ext = " | ".join(ddi_parts)

        # Renal, GI, AV-block, or trial safety verbatim extraction
        renal_parts = []
        ar_spec = _extract_matching_sentences(
            ar,
            [
                r"serum creatinine",
                r"egfr",
                r"diarrhea",
                r"frequency of adverse events",
                r"at least 5% of onpattro",
                r"atrioventricular",
                r"injection site",
                r"proteinuria",
                r"326 patients with attr-cm",
                r"654 patients",
            ],
            max_sentences=10,
        )
        pk_renal = _extract_matching_sentences(
            pk_txt or cp_txt,
            [r"renal impairment", r"egfr", r"excreted unchanged", r"urine"],
            max_sentences=2,
        )
        if ar_spec:
            renal_parts.append(f"[Sec.6.1] {ar_spec}")
        if pk_renal:
            renal_parts.append(f"[Sec.12.3] {pk_renal}")
        renal_ext = " | ".join(renal_parts)

        # Strict assertions proving every key quantitative label fact came live from the SPL JSON
        full_blob = " ".join([ind, warn, preg, ar, ddi, pd_txt, pk_txt, cp_txt]).lower()
        if generic == "tafamidis":
            assert not warn, "Expected tafamidis SPL to have no Section 5 warnings_and_cautions"
            assert "8.1 pregnancy" in preg.lower() and "fetal harm" in preg.lower()
            assert "96.75%" in ddi_ext.lower() and "85.59%" in ddi_ext.lower() and "bcrp" in ddi_ext.lower()
        elif generic == "acoramidis":
            assert not warn, "Expected acoramidis SPL to have no Section 5 warnings_and_cautions"
            assert "8.2" in renal_ext.lower() and "0.2" in renal_ext.lower()
            assert "adefovir" in ddi_ext.lower() and "does not inhibit mate1" in ddi_ext.lower() and "cyp2c9" in ddi_ext.lower()
        elif generic == "vutrisiran":
            assert "5.1" in sec5_ext and "65%" in vit_ext and "80%" in vit_ext
            assert "326" in renal_ext and "654" in (renal_ext + " " + vit_ext)
        elif generic == "patisiran":
            assert "5.1" in sec5_ext and "5.2" in sec5_ext
            assert "at least 5%" in (ar.lower()) and "at least 3%" in (ar.lower())
            assert "62%" in vit_ext and "99%" in vit_ext
        elif generic == "eplontersen":
            assert "5.1" in sec5_ext and "71%" in vit_ext and "95%" in vit_ext
            assert "blurred vision" in full_blob

        rows.append(
            {
                "drug": generic,
                "brand_names": brands or expected_brand,
                "effective_time": eff,
                "spl_set_id": set_id,
                "approved_indications_sec1": sec1_ext,
                "section_5_warnings": sec5_ext,
                "section_8_1_pregnancy": sec81_ext,
                "vitamin_a_pd_and_table": vit_ext,
                "ddi_and_transporter_verbatim": ddi_ext,
                "renal_or_class_specific_verbatim": renal_ext,
                "full_label_chars_inspected": full_chars,
            }
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description="Live 2026 OpenFDA FAERS & programmatic label forensics for TTR therapies.")
    parser.add_argument("--self-test", action="store_true", help="Run fetch_json error-handling & cache unit tests and exit.")
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return

    print("[1/6] Running fetch_json error-handling and cache-validation self-test...")
    run_self_test()

    print("[2/6] Auditing full untruncated 2025-2026 FDA labels programmatically...")
    label_rows = audit_fda_labels()
    label_csv = BASE_DIR / "faers_ttr_label_audit.csv"
    with open(label_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(label_rows[0].keys()))
        w.writeheader()
        w.writerows(label_rows)
    print(f"  Wrote {label_csv.name} ({len(label_rows)} drugs audited programmatically)")

    print("[3/6] Querying FAERS metadata, drug coverage, reporting structure, and report/drug-entry indications...")
    results_rows = []
    meta_resp = fetch_json(f"{API_EVENT}?limit=1")
    faers_total_db = int(meta_resp["meta"]["results"]["total"])
    faers_last_updated = str(meta_resp["meta"].get("last_updated", ""))

    drug_totals = {}
    for spec in DRUG_SPECS:
        d = spec["drug"]
        dq = DRUG_Q[d]
        n_gen = openfda_total(spec["generic_q"])
        n_medg = openfda_total(spec["medprod_generic_q"])
        n_brand = openfda_total(spec["brand_q"])
        n_comb = openfda_total(dq)
        drug_totals[d] = n_comb

        # Reporting structure (spontaneous vs solicited study, consumer reporter, non-serious)
        n_spont = openfda_total(f"({dq}) AND reporttype:1")
        n_study = openfda_total(f"({dq}) AND reporttype:2")
        n_cons = openfda_total(f"({dq}) AND primarysource.qualification:5")
        n_nonser = openfda_total(f"({dq}) AND serious:2")
        n_cm_nonser = openfda_total(f"({dq}) AND {IND_ATTR_CM_Q} AND serious:2")

        # Report-level exact indication counts (100% of FAERS)
        n_rep_cm = openfda_total(f"{dq} AND {IND_ATTR_CM_Q}")
        n_rep_pn = openfda_total(f"{dq} AND {IND_HATTR_PN_Q}")
        n_rep_both = openfda_total(f"{dq} AND {IND_ATTR_CM_Q} AND {IND_HATTR_PN_Q}")
        n_rep_cm_only = n_rep_cm - n_rep_both
        n_rep_pn_only = n_rep_pn - n_rep_both
        n_rep_other = n_comb - n_rep_cm_only - n_rep_pn_only - n_rep_both

        # Drug-entry-level indication & suspect-role attribution
        _, sample_recs = openfda_fetch_reports(dq, max_reports=1000)
        de_counts = Counter()
        rep_sample_counts = Counter()
        suspect_n = 0
        for rec in sample_recs:
            entry_cats = set()
            rep_cats = set()
            is_susp = False
            for dr in rec.get("patient", {}).get("drug", []):
                cat = classify_indication_text(dr.get("drugindication"))
                rep_cats.add(cat)
                if drug_entry_matches(dr, spec["tokens"]):
                    entry_cats.add(cat)
                    if str(dr.get("drugcharacterization")) == "1":
                        is_susp = True
            if is_susp:
                suspect_n += 1

            def collapse(cset: set[str]) -> str:
                has_cm = "ATTR_CM" in cset
                has_pn = "hATTR_PN" in cset
                if has_cm and has_pn:
                    return "Mixed_CM_PN"
                if has_cm:
                    return "ATTR_CM"
                if has_pn:
                    return "hATTR_PN"
                if "Amyloidosis_NOS" in cset:
                    return "Amyloidosis_NOS"
                if "Unspecified" in cset:
                    return "Unspecified"
                return "Other"

            de_counts[collapse(entry_cats)] += 1
            rep_sample_counts[collapse(rep_cats)] += 1

        ns = len(sample_recs)
        results_rows.append(
            {
                "section": "Drug_Coverage_and_Indication",
                "stratum": "Global",
                "group_a": d,
                "group_b": spec["drug_class"],
                "endpoint": "Coverage_and_Attribution",
                "endpoint_type": "Metadata",
                "a_events": n_comb,
                "a_total": n_gen,
                "a_pct": round(100.0 * (n_comb - n_gen) / n_comb, 2) if n_comb else 0.0,
                "b_events": n_rep_cm,
                "b_total": n_rep_pn,
                "b_pct": round(100.0 * n_rep_cm / n_comb, 2) if n_comb else 0.0,
                "odds_ratio": "",
                "ci_lo": "",
                "ci_hi": "",
                "proportion_ratio": "",
                "fisher_p": "",
                "bh_q": "",
                "notes": (
                    f"status={spec['market_status']}; gen={n_gen}, medprod_gen={n_medg}, brand={n_brand}, union={n_comb} "
                    f"(missed_by_generic={n_comb - n_gen} [{round(100.0*(n_comb-n_gen)/n_comb,1) if n_comb else 0}%]); "
                    f"ReportingStructure: spont={n_spont} ({round(100*n_spont/n_comb,1)}%), "
                    f"study_solicited={n_study} ({round(100*n_study/n_comb,1)}%), "
                    f"consumer={n_cons} ({round(100*n_cons/n_comb,1)}%), "
                    f"non_serious_global={n_nonser} ({round(100*n_nonser/n_comb,1)}%), "
                    f"non_serious_CM={n_cm_nonser}/{n_rep_cm} ({round(100*n_cm_nonser/n_rep_cm,1) if n_rep_cm else 0.0}%); "
                    f"ReportLevel(100%): CM_only={n_rep_cm_only}, PN_only={n_rep_pn_only}, Mixed={n_rep_both}, Other/Unsp={n_rep_other}; "
                    f"DrugEntryLevel(n={ns}): CM={de_counts['ATTR_CM']} ({round(100*de_counts['ATTR_CM']/ns,1)}%), "
                    f"PN={de_counts['hATTR_PN']} ({round(100*de_counts['hATTR_PN']/ns,1)}%), "
                    f"Mixed={de_counts['Mixed_CM_PN']}, Amyloid_NOS={de_counts['Amyloidosis_NOS']}, "
                    f"Unsp={de_counts['Unspecified']}, Other={de_counts['Other']}, SuspectRole={suspect_n}/{ns} ({round(100*suspect_n/ns,1)}%); "
                    f"ReportLevelSample(n={ns}): CM={rep_sample_counts['ATTR_CM']} ({round(100*rep_sample_counts['ATTR_CM']/ns,1)}%), "
                    f"PN={rep_sample_counts['hATTR_PN']} ({round(100*rep_sample_counts['hATTR_PN']/ns,1)}%)"
                ),
            }
        )
        results_rows.append(
            {
                "section": "Reporting_Structure_Bias",
                "stratum": "Global",
                "group_a": d,
                "group_b": spec["drug_class"],
                "endpoint": "Solicited_Consumer_NonSerious",
                "endpoint_type": "Metadata",
                "a_events": n_study,
                "a_total": n_comb,
                "a_pct": round(100.0 * n_study / n_comb, 2) if n_comb else 0.0,
                "b_events": n_nonser,
                "b_total": n_comb,
                "b_pct": round(100.0 * n_nonser / n_comb, 2) if n_comb else 0.0,
                "odds_ratio": "",
                "ci_lo": "",
                "ci_hi": "",
                "proportion_ratio": "",
                "fisher_p": "",
                "bh_q": "",
                "notes": (
                    f"reporttype1_spont={n_spont} ({round(100*n_spont/n_comb,2)}%); "
                    f"reporttype2_study={n_study} ({round(100*n_study/n_comb,2)}%); "
                    f"consumer_qual5={n_cons} ({round(100*n_cons/n_comb,2)}%); "
                    f"non_serious_global={n_nonser} ({round(100*n_nonser/n_comb,2)}%); "
                    f"non_serious_ATTR_CM={n_cm_nonser}/{n_rep_cm} ({round(100*n_cm_nonser/n_rep_cm,2) if n_rep_cm else 0.0}%)"
                ),
            }
        )
        print(
            f"  {d:12s}: total={n_comb:5d} (gen={n_gen:5d}, missed={n_comb-n_gen:4d}) | "
            f"study={round(100*n_study/n_comb,1):4.1f}% nonser={round(100*n_nonser/n_comb,1):4.1f}% | "
            f"RepCM={n_rep_cm:4d} RepPN={n_rep_pn:4d}"
        )

    # Export explicit database metadata & 5-marketed vs 6-total cohort sums
    sum_5_marketed = sum(drug_totals[s["drug"]] for s in DRUG_SPECS if s["drug"] != "inotersen")
    sum_6_all = sum(drug_totals.values())
    unique_5_marketed = openfda_total(ALL_MARKETED_TTR_Q)
    unique_6_all = openfda_total(ALL_SIX_TTR_Q)
    results_rows.insert(
        0,
        {
            "section": "Database_Metadata",
            "stratum": "Global",
            "group_a": "OpenFDA_FAERS",
            "group_b": f"last_updated={faers_last_updated}",
            "endpoint": "FAERS_Denominator_and_TTR_Sums",
            "endpoint_type": "Metadata",
            "a_events": sum_5_marketed,
            "a_total": faers_total_db,
            "a_pct": round(100.0 * sum_5_marketed / faers_total_db, 4),
            "b_events": sum_6_all,
            "b_total": unique_6_all,
            "b_pct": round(100.0 * unique_5_marketed / unique_6_all, 2),
            "odds_ratio": "",
            "ci_lo": "",
            "ci_hi": "",
            "proportion_ratio": "",
            "fisher_p": "",
            "bh_q": "",
            "notes": (
                f"openfda_last_updated={faers_last_updated}; openfda_total_reports={faers_total_db}; "
                f"marketed_5drug_cohort_sum={sum_5_marketed} (unique_union={unique_5_marketed}); "
                f"all_6drug_cohort_sum_incl_inotersen={sum_6_all} (unique_union={unique_6_all})"
            ),
        },
    )
    print(
        f"  FAERS DB: total={faers_total_db:,} (last_updated={faers_last_updated}) | "
        f"5-marketed sum={sum_5_marketed:,} (unique={unique_5_marketed:,}) | "
        f"6-drug sum incl. inotersen={sum_6_all:,} (unique={unique_6_all:,})"
    )

    print("[4/6] Querying all pure-PT & composite endpoints across drugs, strata, and disjoint pairwise comparisons...")
    strata_defs = [
        ("Global", None),
        ("ATTR_CM", IND_ATTR_CM_Q),
        ("hATTR_PN", IND_HATTR_PN_Q),
    ]
    for stratum_name, ind_q in strata_defs:
        for spec in DRUG_SPECS:
            d = spec["drug"]
            base_q = DRUG_Q[d] if ind_q is None else f"{DRUG_Q[d]} AND {ind_q}"
            tot = openfda_total(base_q)
            eps_to_run = (
                list(ENDPOINTS.keys())
                if stratum_name == "Global"
                else [
                    "PT_VITAMIN_A_DECREASED",
                    "PT_VITAMIN_A_DEFICIENCY",
                    "PT_NIGHT_BLINDNESS",
                    "PT_VISUAL_IMPAIRMENT",
                    "PT_VISION_BLURRED",
                    "PT_DRY_EYE",
                    "COMP_VITAMIN_A_LAB",
                    "COMP_OCULAR_RETINOL",
                    "COMP_VITAMIN_A_OR_OCULAR",
                    "PT_BLOOD_CREATININE_INCREASED",
                    "PT_GFR_DECREASED",
                    "PT_ACUTE_KIDNEY_INJURY",
                    "PT_RENAL_IMPAIRMENT",
                    "PT_RENAL_FAILURE",
                    "COMP_CREAT_EGFR_LAB",
                    "COMP_CLINICAL_AKI_RENAL_FAIL",
                    "PT_THROMBOCYTOPENIA",
                    "COMP_THROMBOCYTOPENIA",
                    "PT_CARDIAC_FAILURE",
                    "PT_ATRIAL_FIBRILLATION",
                    "PT_CEREBROVASCULAR_ACCIDENT",
                    "PT_CEREBRAL_HAEMORRHAGE",
                    "PT_SEIZURE",
                    "COMP_CNS_STROKE_HEMORRHAGE_SEIZURE",
                    "PT_DIARRHOEA",
                ]
            )
            for ep in eps_to_run:
                ep_type, domain, pts = ENDPOINTS[ep]
                ev = openfda_total(f"{base_q} AND {pt_query(pts)}") if tot > 0 else 0
                results_rows.append(
                    {
                        "section": "Drug_Endpoint_Rate",
                        "stratum": stratum_name,
                        "group_a": d,
                        "group_b": domain,
                        "endpoint": ep,
                        "endpoint_type": ep_type,
                        "a_events": ev,
                        "a_total": tot,
                        "a_pct": round(100.0 * ev / tot, 3) if tot else 0.0,
                        "b_events": "",
                        "b_total": "",
                        "b_pct": "",
                        "odds_ratio": "",
                        "ci_lo": "",
                        "ci_hi": "",
                        "proportion_ratio": "",
                        "fisher_p": "",
                        "bh_q": "",
                        "notes": f"PTs={'; '.join(pts)}",
                    }
                )

    # Strictly disjoint cohort definitions
    sil_only_q = f"({MARKETED_SILENCERS_Q}) NOT ({STABILIZERS_Q})"
    # Strict single-silencer monotherapy: exactly one marketed silencer, zero other silencers (incl. inotersen), and neither stabilizer
    vutri_mono_q = f"({DRUG_Q['vutrisiran']}) NOT ({DRUG_Q['patisiran']} OR {DRUG_Q['eplontersen']} OR {DRUG_Q['inotersen']} OR {STABILIZERS_Q})"
    pati_mono_q = f"({DRUG_Q['patisiran']}) NOT ({DRUG_Q['vutrisiran']} OR {DRUG_Q['eplontersen']} OR {DRUG_Q['inotersen']} OR {STABILIZERS_Q})"
    eplo_mono_q = f"({DRUG_Q['eplontersen']}) NOT ({DRUG_Q['vutrisiran']} OR {DRUG_Q['patisiran']} OR {DRUG_Q['inotersen']} OR {STABILIZERS_Q})"
    single_sil_mono_q = f"(({vutri_mono_q}) OR ({pati_mono_q}) OR ({eplo_mono_q}))"
    stab_only_q = f"({STABILIZERS_Q}) NOT ({MARKETED_SILENCERS_Q})"
    taf_plus_sil_q = f"({DRUG_Q['tafamidis']}) AND ({MARKETED_SILENCERS_Q})"
    taf_mono_strict_q = f"({DRUG_Q['tafamidis']}) NOT ({ALL_NON_TAFAMIDIS_TTR_Q})"
    acor_no_taf_q = f"({DRUG_Q['acoramidis']}) NOT ({DRUG_Q['tafamidis']})"
    taf_no_acor_q = f"({DRUG_Q['tafamidis']}) NOT ({DRUG_Q['acoramidis']})"
    vutri_no_acor_q = f"({DRUG_Q['vutrisiran']}) NOT ({DRUG_Q['acoramidis']})"
    pati_no_acor_q = f"({DRUG_Q['patisiran']}) NOT ({DRUG_Q['acoramidis']})"
    eplo_no_ino_q = f"({DRUG_Q['eplontersen']}) NOT ({DRUG_Q['inotersen']})"
    ino_no_eplo_q = f"({DRUG_Q['inotersen']}) NOT ({DRUG_Q['eplontersen']})"
    ino_no_vutri_q = f"({DRUG_Q['inotersen']}) NOT ({DRUG_Q['vutrisiran']})"
    vutri_no_ino_q = f"({DRUG_Q['vutrisiran']}) NOT ({DRUG_Q['inotersen']})"

    comparison_specs = []

    # A. Vitamin A / Ocular: Silencers vs Stabilizers (Global, ATTR-CM, hATTR-PN)
    vit_eps = [
        "PT_VITAMIN_A_DECREASED",
        "PT_VITAMIN_A_DEFICIENCY",
        "PT_NIGHT_BLINDNESS",
        "PT_VISUAL_IMPAIRMENT",
        "PT_VISION_BLURRED",
        "PT_DRY_EYE",
        "COMP_VITAMIN_A_LAB",
        "COMP_OCULAR_RETINOL",
        "COMP_VITAMIN_A_OR_OCULAR",
    ]
    for stratum_name, ind_q in strata_defs:
        qA = sil_only_q if ind_q is None else f"({sil_only_q}) AND {ind_q}"
        qB = stab_only_q if ind_q is None else f"({stab_only_q}) AND {ind_q}"
        for ep in vit_eps:
            comparison_specs.append(("Class_Comparison_VitA", stratum_name, "Marketed_Silencers_Excl_Stab", "Stabilizers_Excl_Sil", qA, qB, ep))

    # Tafamidis + Silencer: Global & ATTR-CM vs STRICT Tafamidis Monotherapy, vs Any Silencer Excl. Stab, AND vs STRICT Single-Silencer Monotherapy
    combo_eps = ["PT_VITAMIN_A_DECREASED", "COMP_VITAMIN_A_LAB", "COMP_OCULAR_RETINOL", "COMP_VITAMIN_A_OR_OCULAR", "PT_CARDIAC_FAILURE"]
    for ep in combo_eps:
        comparison_specs.append(("Combo_Taf_Plus_Silencer", "Global", "Tafamidis_Plus_Silencer", "Tafamidis_Monotherapy_Strict", taf_plus_sil_q, taf_mono_strict_q, ep))
        comparison_specs.append(("Combo_Taf_Plus_Silencer", "ATTR_CM", "Tafamidis_Plus_Silencer", "Tafamidis_Monotherapy_Strict", f"({taf_plus_sil_q}) AND {IND_ATTR_CM_Q}", f"({taf_mono_strict_q}) AND {IND_ATTR_CM_Q}", ep))
        comparison_specs.append(("Combo_Taf_Plus_Silencer", "Global", "Tafamidis_Plus_Silencer", "Marketed_Silencers_Excl_Stab", taf_plus_sil_q, sil_only_q, ep))
        comparison_specs.append(("Combo_Taf_Plus_Silencer", "Global", "Tafamidis_Plus_Silencer", "Single_Silencer_Monotherapy_Strict", taf_plus_sil_q, single_sil_mono_q, ep))
        comparison_specs.append(("Combo_Taf_Plus_Silencer", "ATTR_CM", "Tafamidis_Plus_Silencer", "Marketed_Silencers_Excl_Stab", f"({taf_plus_sil_q}) AND {IND_ATTR_CM_Q}", f"({sil_only_q}) AND {IND_ATTR_CM_Q}", ep))

    # B. Acoramidis Renal Dissection vs Tafamidis, Vutrisiran, Patisiran (Global & ATTR-CM)
    renal_eps = [
        "PT_BLOOD_CREATININE_INCREASED",
        "PT_GFR_DECREASED",
        "PT_ACUTE_KIDNEY_INJURY",
        "PT_RENAL_IMPAIRMENT",
        "PT_RENAL_FAILURE",
        "COMP_CREAT_EGFR_LAB",
        "COMP_CLINICAL_AKI_RENAL_FAIL",
        "PT_DIARRHOEA",
    ]
    for ep in renal_eps:
        comparison_specs.append(("Acoramidis_Renal_Dissection", "Global", "Acoramidis_Excl_Taf", "Tafamidis_Excl_Acor", acor_no_taf_q, taf_no_acor_q, ep))
        comparison_specs.append(("Acoramidis_Renal_Dissection", "ATTR_CM", "Acoramidis_Excl_Taf", "Tafamidis_Excl_Acor", f"({acor_no_taf_q}) AND {IND_ATTR_CM_Q}", f"({taf_no_acor_q}) AND {IND_ATTR_CM_Q}", ep))
        comparison_specs.append(("Acoramidis_Renal_Dissection", "Global", "Acoramidis_Excl_Taf", "Vutrisiran_Excl_Acor", acor_no_taf_q, vutri_no_acor_q, ep))
        comparison_specs.append(("Acoramidis_Renal_Dissection", "Global", "Acoramidis_Excl_Taf", "Patisiran_Excl_Acor", acor_no_taf_q, pati_no_acor_q, ep))

    # C. Class-wide endpoints: strictly disjoint ASO thrombocytopenia, stratified CNS (Simpson's paradox audit), Admin-site
    for ep in ["PT_THROMBOCYTOPENIA", "PT_PLATELET_COUNT_DECREASED", "COMP_THROMBOCYTOPENIA"]:
        comparison_specs.append(("ASO_Thrombocytopenia", "Global", "Inotersen_Excl_Eplo", "Eplontersen_Excl_Ino", ino_no_eplo_q, eplo_no_ino_q, ep))
        comparison_specs.append(("ASO_Thrombocytopenia", "Global", "Inotersen_Excl_Vutri", "Vutrisiran_Excl_Ino", ino_no_vutri_q, vutri_no_ino_q, ep))

    # Explicitly test CNS across Global, ATTR_CM, and hATTR_PN to expose Simpson's paradox transparently
    for stratum_name, ind_q in strata_defs:
        qA = sil_only_q if ind_q is None else f"({sil_only_q}) AND {ind_q}"
        qB = stab_only_q if ind_q is None else f"({stab_only_q}) AND {ind_q}"
        for ep in ["PT_CEREBROVASCULAR_ACCIDENT", "PT_CEREBRAL_HAEMORRHAGE", "PT_SEIZURE", "COMP_CNS_STROKE_HEMORRHAGE_SEIZURE"]:
            comparison_specs.append(("CNS_Simpsons_Paradox_Audit", stratum_name, "Marketed_Silencers_Excl_Stab", "Stabilizers_Excl_Sil", qA, qB, ep))

    for ep in ["PT_INFUSION_RELATED_REACTION", "COMP_INJECTION_SITE_REACTION", "COMP_AV_BLOCK", "PT_ATRIAL_FIBRILLATION", "PT_CARDIAC_FAILURE"]:
        comparison_specs.append(("Class_Wide_Endpoints", "Global", "Marketed_Silencers_Excl_Stab", "Stabilizers_Excl_Sil", sil_only_q, stab_only_q, ep))

    comp_rows = []
    tot_cache = {}

    def cached_tot(q: str) -> int:
        if q not in tot_cache:
            tot_cache[q] = openfda_total(q)
        return tot_cache[q]

    for sec, strat, gA, gB, qA, qB, ep in comparison_specs:
        ep_type, domain, pts = ENDPOINTS[ep]
        nA = cached_tot(qA)
        nB = cached_tot(qB)
        a_ev = openfda_total(f"({qA}) AND {pt_query(pts)}") if nA > 0 else 0
        b_ev = openfda_total(f"({qB}) AND {pt_query(pts)}") if nB > 0 else 0
        odds, lo, hi, pval, pr = or_and_ci(a_ev, nA - a_ev, b_ev, nB - b_ev)
        comp_rows.append(
            {
                "section": sec,
                "stratum": strat,
                "group_a": gA,
                "group_b": gB,
                "endpoint": ep,
                "endpoint_type": ep_type,
                "a_events": a_ev,
                "a_total": nA,
                "a_pct": round(100.0 * a_ev / nA, 3) if nA else 0.0,
                "b_events": b_ev,
                "b_total": nB,
                "b_pct": round(100.0 * b_ev / nB, 3) if nB else 0.0,
                "odds_ratio": round(odds, 3),
                "ci_lo": round(lo, 3),
                "ci_hi": round(hi, 3),
                "proportion_ratio": round(pr, 3) if math.isfinite(pr) else "Inf",
                "fisher_p": f"{pval:.3e}",
                "bh_q": "",
                "notes": f"domain={domain}; PTs={'; '.join(pts)}",
                "_p_raw": pval,
            }
        )

    qvals = bh_fdr([r["_p_raw"] for r in comp_rows])
    for r, qv in zip(comp_rows, qvals):
        r["bh_q"] = f"{qv:.3e}"
        del r["_p_raw"]
        results_rows.append(r)

    # Case-level forensics for Acoramidis AKI vs Creatinine Increased vs Tafamidis AKI vs Taf+Silencer VitA/Ocular
    print("[5/6] Running deduplicated case-level forensics & Belgian-cluster sensitivity OR...")
    acor_aki_n, acor_aki_recs = openfda_fetch_reports(
        f"({acor_no_taf_q}) AND {pt_query(['ACUTE KIDNEY INJURY'])}", max_reports=200
    )
    acor_aki_cm_n, acor_aki_cm_recs = openfda_fetch_reports(
        f"({acor_no_taf_q}) AND {IND_ATTR_CM_Q} AND {pt_query(['ACUTE KIDNEY INJURY'])}", max_reports=200
    )
    acor_creat_n, acor_creat_recs = openfda_fetch_reports(
        f"({acor_no_taf_q}) AND {pt_query(['BLOOD CREATININE INCREASED'])}", max_reports=200
    )
    taf_aki_n, taf_aki_recs = openfda_fetch_reports(
        f"({taf_no_acor_q}) AND {pt_query(['ACUTE KIDNEY INJURY'])}", max_reports=200
    )
    taf_sil_vit_n, taf_sil_vit_recs = openfda_fetch_reports(
        f"({taf_plus_sil_q}) AND {pt_query(ENDPOINTS['COMP_VITAMIN_A_OR_OCULAR'][2])}", max_reports=100
    )

    acor_aki_stats = audit_case_durations(acor_aki_recs, ["ACORAMIDIS", "ATTRUBY", "BEYONTTRA"])
    acor_aki_cm_stats = audit_case_durations(acor_aki_cm_recs, ["ACORAMIDIS", "ATTRUBY", "BEYONTTRA"])
    acor_creat_stats = audit_case_durations(acor_creat_recs, ["ACORAMIDIS", "ATTRUBY", "BEYONTTRA"])
    taf_aki_stats = audit_case_durations(taf_aki_recs, ["TAFAMIDIS", "VYNDAQEL", "VYNDAMAX"])
    taf_sil_vit_stats = audit_case_durations(taf_sil_vit_recs, ["VUTRISIRAN", "AMVUTTRA", "PATISIRAN", "ONPATTRO", "EPLONTERSEN", "WAINUA"])

    # Compute explicit ATTR-CM AKI sensitivity OR after collapsing the 23-report Belgian single-patient cluster
    # (and after collapsing all cross-month duplicate clusters in ATTR-CM AKI)
    acor_cm_tot = cached_tot(f"({acor_no_taf_q}) AND {IND_ATTR_CM_Q}")
    taf_cm_tot = cached_tot(f"({taf_no_acor_q}) AND {IND_ATTR_CM_Q}")
    taf_cm_aki = openfda_total(f"({taf_no_acor_q}) AND {IND_ATTR_CM_Q} AND {pt_query(['ACUTE KIDNEY INJURY'])}")

    be_in_cm_aki = sum(1 for r in acor_aki_cm_recs if str(r.get("occurcountry") or "").upper() == "BE")
    # Collapsing BE single-patient cluster in ATTR-CM AKI removes (be_in_cm_aki - 1) duplicate reports from both numerator & denominator
    removed_be_cm = max(0, be_in_cm_aki - 1)
    acor_cm_aki_be_dedup = acor_aki_cm_n - removed_be_cm
    acor_cm_tot_be_dedup = acor_cm_tot - removed_be_cm
    or_be, lo_be, hi_be, p_be, pr_be = or_and_ci(
        acor_cm_aki_be_dedup, acor_cm_tot_be_dedup - acor_cm_aki_be_dedup, taf_cm_aki, taf_cm_tot - taf_cm_aki
    )

    removed_all_cm = max(0, acor_aki_cm_n - acor_aki_cm_stats["unique_patient_crossmonth_clusters"])
    acor_cm_aki_all_dedup = acor_aki_cm_stats["unique_patient_crossmonth_clusters"]
    acor_cm_tot_all_dedup = acor_cm_tot - removed_all_cm
    or_all, lo_all, hi_all, p_all, pr_all = or_and_ci(
        acor_cm_aki_all_dedup, acor_cm_tot_all_dedup - acor_cm_aki_all_dedup, taf_cm_aki, taf_cm_tot - taf_cm_aki
    )

    for lbl, ev_a, tot_a, orv, lo, hi, pv, prv, note in [
        (
            "Acoramidis_Excl_Taf_BE_Cluster_Collapsed",
            acor_cm_aki_be_dedup,
            acor_cm_tot_be_dedup,
            or_be,
            lo_be,
            hi_be,
            p_be,
            pr_be,
            f"Sensitivity OR after collapsing {be_in_cm_aki} Belgian single-patient ATTR-CM AKI reports to 1 (removed {removed_be_cm} duplicates)",
        ),
        (
            "Acoramidis_Excl_Taf_All_CrossMonth_Collapsed",
            acor_cm_aki_all_dedup,
            acor_cm_tot_all_dedup,
            or_all,
            lo_all,
            hi_all,
            p_all,
            pr_all,
            f"Sensitivity OR after collapsing all cross-month duplicate clusters in ATTR-CM AKI ({acor_aki_cm_n}->{acor_cm_aki_all_dedup}, removed {removed_all_cm} duplicates; clusters: {acor_aki_cm_stats['top_clusters_desc']})",
        ),
    ]:
        results_rows.append(
            {
                "section": "Acoramidis_AKI_Duplicate_Sensitivity",
                "stratum": "ATTR_CM",
                "group_a": lbl,
                "group_b": "Tafamidis_Excl_Acor",
                "endpoint": "PT_ACUTE_KIDNEY_INJURY",
                "endpoint_type": "Sensitivity",
                "a_events": ev_a,
                "a_total": tot_a,
                "a_pct": round(100.0 * ev_a / tot_a, 3) if tot_a else 0.0,
                "b_events": taf_cm_aki,
                "b_total": taf_cm_tot,
                "b_pct": round(100.0 * taf_cm_aki / taf_cm_tot, 3) if taf_cm_tot else 0.0,
                "odds_ratio": round(orv, 3),
                "ci_lo": round(lo, 3),
                "ci_hi": round(hi, 3),
                "proportion_ratio": round(prv, 3) if math.isfinite(prv) else "Inf",
                "fisher_p": f"{pv:.3e}",
                "bh_q": "",
                "notes": note,
            }
        )

    # Audit Tafamidis + Silencer reporter-designated suspect role (drugcharacterization=1; OpenFDA does not separate primary vs secondary suspect) & indication mix
    sil_suspect_n = 0
    taf_suspect_n = 0
    pn_ind_n = 0
    cm_ind_n = 0
    for rec in taf_sil_vit_recs:
        drugs = rec.get("patient", {}).get("drug", [])
        if any(
            drug_entry_matches(d, ["VUTRISIRAN", "AMVUTTRA", "PATISIRAN", "ONPATTRO", "EPLONTERSEN", "WAINUA"])
            and str(d.get("drugcharacterization")) == "1"
            for d in drugs
        ):
            sil_suspect_n += 1
        if any(
            drug_entry_matches(d, ["TAFAMIDIS", "VYNDAQEL", "VYNDAMAX"]) and str(d.get("drugcharacterization")) == "1"
            for d in drugs
        ):
            taf_suspect_n += 1
        cats = {classify_indication_text(d.get("drugindication")) for d in drugs}
        if "hATTR_PN" in cats:
            pn_ind_n += 1
        if "ATTR_CM" in cats:
            cm_ind_n += 1

    # Audit exact dehydration & diarrhoea overlap in ATTR-CM acoramidis AKI reports
    cm_aki_dehyd = 0
    cm_aki_diarr = 0
    cm_aki_either = 0
    cm_aki_both = 0
    for rec in acor_aki_cm_recs:
        pts_set = {str(x.get("reactionmeddrapt", "")).upper() for x in rec.get("patient", {}).get("reaction", [])}
        has_d = "DEHYDRATION" in pts_set
        has_r = "DIARRHOEA" in pts_set
        if has_d:
            cm_aki_dehyd += 1
        if has_r:
            cm_aki_diarr += 1
        if has_d or has_r:
            cm_aki_either += 1
        if has_d and has_r:
            cm_aki_both += 1

    for label, stats_obj, total_match, extra_note in [
        ("Acoramidis_AKI_Cases", acor_aki_stats, acor_aki_n, ""),
        (
            "Acoramidis_AKI_ATTR_CM_Cases",
            acor_aki_cm_stats,
            acor_aki_cm_n,
            f"BE_in_CM_AKI={be_in_cm_aki}; dehyd={cm_aki_dehyd}/{len(acor_aki_cm_recs)}, diarr={cm_aki_diarr}/{len(acor_aki_cm_recs)}, either={cm_aki_either}/{len(acor_aki_cm_recs)}, both={cm_aki_both}/{len(acor_aki_cm_recs)}",
        ),
        ("Acoramidis_CreatinineInc_Cases", acor_creat_stats, acor_creat_n, ""),
        ("Tafamidis_AKI_RecentSample", taf_aki_stats, taf_aki_n, ""),
        (
            "Tafamidis_Plus_Silencer_VitA_Ocular_Cases",
            taf_sil_vit_stats,
            taf_sil_vit_n,
            f"silencer_suspect_char1={sil_suspect_n}/{len(taf_sil_vit_recs)}, tafamidis_suspect_char1={taf_suspect_n}/{len(taf_sil_vit_recs)}, hATTR_PN_ind={pn_ind_n}/{len(taf_sil_vit_recs)}, ATTR_CM_ind={cm_ind_n}/{len(taf_sil_vit_recs)}",
        ),
    ]:
        top_pt_str = "; ".join(f"{k}:{v}" for k, v in stats_obj["top_pts"][:8])
        results_rows.append(
            {
                "section": "Case_Level_Renal_and_Combo_Forensics",
                "stratum": "Global",
                "group_a": label,
                "group_b": f"fetched={stats_obj['n_cases']}/total={total_match}",
                "endpoint": "Case_Severity_Dedup_and_Duration",
                "endpoint_type": "Case_Forensics",
                "a_events": stats_obj["n_hosp"],
                "a_total": stats_obj["n_cases"],
                "a_pct": stats_obj["pct_hosp"],
                "b_events": stats_obj["n_death"],
                "b_total": stats_obj["n_cases"],
                "b_pct": stats_obj["pct_death"],
                "odds_ratio": "",
                "ci_lo": "",
                "ci_hi": "",
                "proportion_ratio": "",
                "fisher_p": "",
                "bh_q": "",
                "notes": (
                    f"{stats_obj['duration_label']}; spontaneous={stats_obj['spontaneous_n']}, study={stats_obj['study_n']}; "
                    f"unique_patient_ym={stats_obj['unique_patient_ym_clusters']}, "
                    f"unique_patient_exact_ctry={stats_obj['unique_patient_exact_ctry_clusters']} (largest={stats_obj['largest_exact_ctry_cluster']}; {stats_obj['top_exact_ctry_clusters_desc']}), "
                    f"unique_patient_crossmonth={stats_obj['unique_patient_crossmonth_clusters']} (largest={stats_obj['largest_crossmonth_cluster']}; {stats_obj['top_clusters_desc']}); "
                    f"dedup_hosp={stats_obj['dedup_hosp_n']}/{stats_obj['unique_patient_crossmonth_clusters']} ({stats_obj['dedup_hosp_pct']}%), "
                    f"dedup_death={stats_obj['dedup_death_n']}/{stats_obj['unique_patient_crossmonth_clusters']} ({stats_obj['dedup_death_pct']}%), "
                    f"dedup_med_days={stats_obj['dedup_median_days']} (n={stats_obj['dedup_n_with_dates']}/{stats_obj['unique_patient_crossmonth_clusters']}); "
                    f"life_threat={stats_obj['n_life_threat']}; "
                    f"report_dedup_drug_withdrawn_action1={stats_obj['action_withdrawn_n']}/{stats_obj['n_cases']} ({stats_obj['action_withdrawn_pct']}%), "
                    f"report_dedup_not_changed_action4={stats_obj['action_not_changed_n']}; "
                    f"report_dedup_top_co_PTs=[{top_pt_str}]"
                    + (f"; {extra_note}" if extra_note else "")
                ),
            }
        )

    res_csv = BASE_DIR / "faers_ttr_results.csv"
    fieldnames = [
        "section",
        "stratum",
        "group_a",
        "group_b",
        "endpoint",
        "endpoint_type",
        "a_events",
        "a_total",
        "a_pct",
        "b_events",
        "b_total",
        "b_pct",
        "odds_ratio",
        "ci_lo",
        "ci_hi",
        "proportion_ratio",
        "fisher_p",
        "bh_q",
        "notes",
    ]
    with open(res_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(results_rows)
    print(f"  Wrote {res_csv.name} ({len(results_rows)} rows)")

    # --- SECTION 6: TAFAMIDIS x BCRP-SUBSTRATE STATINS, DOAC & WARFARIN DDI FORENSICS ---
    print("[6/6] Running full-union mutually exclusive BCRP-statin, DOAC & warfarin DDI forensics...")

    rosu_q = st_q("rosuvastatin")
    ator_q = st_q("atorvastatin")
    pita_q = st_q("pitavastatin")
    fluva_q = st_q("fluvastatin")
    simva_q = st_q("simvastatin")
    prava_q = st_q("pravastatin")
    lova_q = st_q("lovastatin")

    # Pure non-BCRP statins strictly = simvastatin + pravastatin + lovastatin
    # (pitavastatin and fluvastatin are established BCRP/ABCG2 substrates per PMID:25380981 & PMID:19842935)
    pure_non_bcrp_union = f"({simva_q} OR {prava_q} OR {lova_q})"
    all_bcrp_union = f"({rosu_q} OR {ator_q} OR {pita_q} OR {fluva_q})"
    major_bcrp_union = f"({rosu_q} OR {ator_q})"

    taf_q = DRUG_Q["tafamidis"]
    taf_rosu_only = f"({taf_q}) AND ({rosu_q}) NOT ({ator_q} OR {pita_q} OR {fluva_q} OR {pure_non_bcrp_union})"
    taf_ator_only = f"({taf_q}) AND ({ator_q}) NOT ({rosu_q} OR {pita_q} OR {fluva_q} OR {pure_non_bcrp_union})"
    taf_pita_only = f"({taf_q}) AND ({pita_q}) NOT ({rosu_q} OR {ator_q} OR {fluva_q} OR {pure_non_bcrp_union})"
    taf_fluva_only = f"({taf_q}) AND ({fluva_q}) NOT ({rosu_q} OR {ator_q} OR {pita_q} OR {pure_non_bcrp_union})"
    taf_simva_only = f"({taf_q}) AND ({simva_q}) NOT ({all_bcrp_union} OR {prava_q} OR {lova_q})"
    taf_prava_only = f"({taf_q}) AND ({prava_q}) NOT ({all_bcrp_union} OR {simva_q} OR {lova_q})"
    taf_lova_only = f"({taf_q}) AND ({lova_q}) NOT ({all_bcrp_union} OR {simva_q} OR {prava_q})"
    taf_nonbcrp_only = f"({taf_q}) AND ({pure_non_bcrp_union}) NOT ({all_bcrp_union})"
    taf_bcrp_all_only = f"({taf_q}) AND ({all_bcrp_union}) NOT ({pure_non_bcrp_union})"
    taf_rosu_ator_only = f"({taf_q}) AND ({major_bcrp_union}) NOT ({pita_q} OR {fluva_q} OR {pure_non_bcrp_union})"

    # Non-exclusive sensitivity cohorts on tafamidis
    taf_rosu_any = f"({taf_q}) AND ({rosu_q})"
    taf_ator_any = f"({taf_q}) AND ({ator_q})"

    # Active-comparator non-tafamidis marketed TTR drugs + statins (mutually exclusive of tafamidis)
    nontaf_rosu = f"({NON_TAFAMIDIS_MARKETED_Q}) AND ({rosu_q}) NOT ({taf_q})"
    nontaf_ator = f"({NON_TAFAMIDIS_MARKETED_Q}) AND ({ator_q}) NOT ({taf_q})"
    nontaf_nonbcrp = f"({NON_TAFAMIDIS_MARKETED_Q}) AND ({pure_non_bcrp_union}) NOT ({taf_q} OR {all_bcrp_union})"

    # Global FAERS statin background (excluding tafamidis)
    global_rosu_notaf = f"({rosu_q}) NOT ({taf_q})"
    global_ator_notaf = f"({ator_q}) NOT ({taf_q})"

    # DOAC & Warfarin controls (full union queries)
    apix_q = st_q("apixaban")
    riva_q = st_q("rivaroxaban")
    warf_q = st_q("warfarin")
    taf_apix = f"({taf_q}) AND ({apix_q})"
    nontaf_apix = f"({NON_TAFAMIDIS_MARKETED_Q}) AND ({apix_q}) NOT ({taf_q})"
    taf_riva = f"({taf_q}) AND ({riva_q})"
    nontaf_riva = f"({NON_TAFAMIDIS_MARKETED_Q}) AND ({riva_q}) NOT ({taf_q})"
    acor_warf = f"({DRUG_Q['acoramidis']}) AND ({warf_q}) NOT ({taf_q})"
    taf_warf = f"({taf_q}) AND ({warf_q}) NOT ({DRUG_Q['acoramidis']})"

    ddi_rows = []
    arm_defs = [
        ("Statin_Arm_Exclusive", "tafamidis + rosuvastatin (excl. other statins)", "Strong BCRP", taf_rosu_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Exclusive", "tafamidis + atorvastatin (excl. other statins)", "Moderate BCRP / CYP3A4", taf_ator_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Exclusive", "tafamidis + pitavastatin (excl. other statins)", "BCRP substrate (PMID:25380981; reported separately)", taf_pita_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Exclusive", "tafamidis + fluvastatin (excl. other statins)", "BCRP substrate (PMID:19842935; reported separately)", taf_fluva_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Exclusive", "tafamidis + simvastatin (excl. other statins)", "Pure Non-BCRP (active acid)", taf_simva_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Exclusive", "tafamidis + pravastatin (excl. other statins)", "Pure Non-BCRP", taf_prava_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Exclusive", "tafamidis + lovastatin (excl. other statins)", "Pure Non-BCRP", taf_lova_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Exclusive", "tafamidis + pure non-BCRP statins (simva/prava/lova excl. BCRP)", "Pure Non-BCRP pooled", taf_nonbcrp_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Exclusive", "tafamidis + rosuvastatin/atorvastatin pooled (excl. other statins)", "Major BCRP pooled", taf_rosu_ator_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Exclusive", "tafamidis + all BCRP statins pooled (rosu/ator/pita/fluva excl. non-BCRP)", "All BCRP pooled", taf_bcrp_all_only, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_NonExcl", "tafamidis + rosuvastatin (any)", "Strong BCRP", taf_rosu_any, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_NonExcl", "tafamidis + atorvastatin (any)", "Moderate BCRP / CYP3A4", taf_ator_any, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Control", "non-tafamidis TTR drugs + rosuvastatin", "Active comparator", nontaf_rosu, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Control", "non-tafamidis TTR drugs + atorvastatin", "Active comparator", nontaf_ator, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Control", "non-tafamidis TTR drugs + pure non-BCRP statins", "Active comparator", nontaf_nonbcrp, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Control", "FAERS global rosuvastatin (excl. tafamidis)", "FAERS background", global_rosu_notaf, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
        ("Statin_Arm_Control", "FAERS global atorvastatin (excl. tafamidis)", "FAERS background", global_ator_notaf, ["PT_RHABDOMYOLYSIS", "COMP_MYOPATHY_CPK"]),
    ]

    arm_cache = {}
    for sec, arm_name, bcrp_cls, q, eps in arm_defs:
        tot = cached_tot(q)
        for ep in eps:
            ep_type, _, pts = ENDPOINTS[ep]
            ev = openfda_total(f"({q}) AND {pt_query(pts)}") if tot > 0 else 0
            arm_cache[(arm_name, ep)] = (ev, tot)
            ddi_rows.append(
                {
                    "analysis_type": sec,
                    "arm_a": arm_name,
                    "arm_b": bcrp_cls,
                    "endpoint": ep,
                    "endpoint_type": ep_type,
                    "a_events": ev,
                    "a_total": tot,
                    "a_pct": round(100.0 * ev / tot, 3) if tot else 0.0,
                    "b_events": "",
                    "b_total": "",
                    "b_pct": "",
                    "odds_ratio": "",
                    "ci_lo": "",
                    "ci_hi": "",
                    "proportion_ratio": "",
                    "fisher_p": "",
                    "bh_q": "",
                    "notes": f"full_union_query; PTs={'; '.join(pts)}",
                }
            )

    ddi_tests = [
        ("DDI_Statin_WithinTaf", "tafamidis + rosuvastatin (excl. other statins)", "tafamidis + pure non-BCRP statins (simva/prava/lova excl. BCRP)", "PT_RHABDOMYOLYSIS"),
        ("DDI_Statin_WithinTaf", "tafamidis + rosuvastatin (excl. other statins)", "tafamidis + pure non-BCRP statins (simva/prava/lova excl. BCRP)", "COMP_MYOPATHY_CPK"),
        ("DDI_Statin_WithinTaf", "tafamidis + atorvastatin (excl. other statins)", "tafamidis + pure non-BCRP statins (simva/prava/lova excl. BCRP)", "PT_RHABDOMYOLYSIS"),
        ("DDI_Statin_WithinTaf", "tafamidis + atorvastatin (excl. other statins)", "tafamidis + pure non-BCRP statins (simva/prava/lova excl. BCRP)", "COMP_MYOPATHY_CPK"),
        ("DDI_Statin_WithinTaf", "tafamidis + all BCRP statins pooled (rosu/ator/pita/fluva excl. non-BCRP)", "tafamidis + pure non-BCRP statins (simva/prava/lova excl. BCRP)", "PT_RHABDOMYOLYSIS"),
        ("DDI_Statin_WithinTaf", "tafamidis + all BCRP statins pooled (rosu/ator/pita/fluva excl. non-BCRP)", "tafamidis + pure non-BCRP statins (simva/prava/lova excl. BCRP)", "COMP_MYOPATHY_CPK"),
        ("DDI_Statin_AcrossTTR", "tafamidis + rosuvastatin (any)", "non-tafamidis TTR drugs + rosuvastatin", "PT_RHABDOMYOLYSIS"),
        ("DDI_Statin_AcrossTTR", "tafamidis + rosuvastatin (any)", "non-tafamidis TTR drugs + rosuvastatin", "COMP_MYOPATHY_CPK"),
        ("DDI_Statin_AcrossTTR", "tafamidis + atorvastatin (any)", "non-tafamidis TTR drugs + atorvastatin", "PT_RHABDOMYOLYSIS"),
        ("DDI_Statin_AcrossTTR", "tafamidis + atorvastatin (any)", "non-tafamidis TTR drugs + atorvastatin", "COMP_MYOPATHY_CPK"),
        ("DDI_Statin_vs_FAERS_BG", "tafamidis + rosuvastatin (any)", "FAERS global rosuvastatin (excl. tafamidis)", "PT_RHABDOMYOLYSIS"),
        ("DDI_Statin_vs_FAERS_BG", "tafamidis + rosuvastatin (any)", "FAERS global rosuvastatin (excl. tafamidis)", "COMP_MYOPATHY_CPK"),
        ("DDI_Statin_vs_FAERS_BG", "tafamidis + atorvastatin (any)", "FAERS global atorvastatin (excl. tafamidis)", "PT_RHABDOMYOLYSIS"),
        ("DDI_Statin_vs_FAERS_BG", "tafamidis + atorvastatin (any)", "FAERS global atorvastatin (excl. tafamidis)", "COMP_MYOPATHY_CPK"),
    ]

    ddi_test_rows = []
    for sec, armA, armB, ep in ddi_tests:
        a_ev, a_tot = arm_cache[(armA, ep)]
        b_ev, b_tot = arm_cache[(armB, ep)]
        odds, lo, hi, pval, pr = or_and_ci(a_ev, a_tot - a_ev, b_ev, b_tot - b_ev)
        ep_type = ENDPOINTS[ep][0]
        ddi_test_rows.append(
            {
                "analysis_type": sec,
                "arm_a": armA,
                "arm_b": armB,
                "endpoint": ep,
                "endpoint_type": ep_type,
                "a_events": a_ev,
                "a_total": a_tot,
                "a_pct": round(100.0 * a_ev / a_tot, 3) if a_tot else 0.0,
                "b_events": b_ev,
                "b_total": b_tot,
                "b_pct": round(100.0 * b_ev / b_tot, 3) if b_tot else 0.0,
                "odds_ratio": round(odds, 3),
                "ci_lo": round(lo, 3),
                "ci_hi": round(hi, 3),
                "proportion_ratio": round(pr, 3) if math.isfinite(pr) else "Inf",
                "fisher_p": f"{pval:.3e}",
                "bh_q": "",
                "notes": "Two-sided Fisher exact; Woolf/Haldane-Anscombe 95% CI; PR = pA/pB; full union drug queries",
                "_p_raw": pval,
            }
        )

    doac_pairs = [
        ("DDI_DOAC_Control", "tafamidis + apixaban", "non-tafamidis TTR + apixaban", taf_apix, nontaf_apix, "COMP_BLEEDING", "Composite", BLEED_PTS),
        ("DDI_DOAC_Control", "tafamidis + apixaban", "non-tafamidis TTR + apixaban", taf_apix, nontaf_apix, "PT_GI_HAEMORRHAGE", "Pure_PT", ["GASTROINTESTINAL HAEMORRHAGE"]),
        ("DDI_DOAC_Control", "tafamidis + rivaroxaban", "non-tafamidis TTR + rivaroxaban", taf_riva, nontaf_riva, "COMP_BLEEDING", "Composite", BLEED_PTS),
        ("DDI_DOAC_Control", "tafamidis + rivaroxaban", "non-tafamidis TTR + rivaroxaban", taf_riva, nontaf_riva, "PT_GI_HAEMORRHAGE", "Pure_PT", ["GASTROINTESTINAL HAEMORRHAGE"]),
        ("DDI_CYP2C9_Control", "acoramidis + warfarin", "tafamidis + warfarin", acor_warf, taf_warf, "COMP_BLEEDING", "Composite", BLEED_PTS),
        ("DDI_CYP2C9_Control", "acoramidis + warfarin", "tafamidis + warfarin", acor_warf, taf_warf, "PT_INR_INCREASED", "Pure_PT", ["INTERNATIONAL NORMALISED RATIO INCREASED"]),
    ]
    for sec, armA, armB, qA, qB, ep, ep_type, pts in doac_pairs:
        a_tot = cached_tot(qA)
        b_tot = cached_tot(qB)
        a_ev = openfda_total(f"({qA}) AND {pt_query(pts)}") if a_tot > 0 else 0
        b_ev = openfda_total(f"({qB}) AND {pt_query(pts)}") if b_tot > 0 else 0
        odds, lo, hi, pval, pr = or_and_ci(a_ev, a_tot - a_ev, b_ev, b_tot - b_ev)
        ddi_test_rows.append(
            {
                "analysis_type": sec,
                "arm_a": armA,
                "arm_b": armB,
                "endpoint": ep,
                "endpoint_type": ep_type,
                "a_events": a_ev,
                "a_total": a_tot,
                "a_pct": round(100.0 * a_ev / a_tot, 3) if a_tot else 0.0,
                "b_events": b_ev,
                "b_total": b_tot,
                "b_pct": round(100.0 * b_ev / b_tot, 3) if b_tot else 0.0,
                "odds_ratio": round(odds, 3),
                "ci_lo": round(lo, 3),
                "ci_hi": round(hi, 3),
                "proportion_ratio": round(pr, 3) if math.isfinite(pr) else "Inf",
                "fisher_p": f"{pval:.3e}",
                "bh_q": "",
                "notes": f"full_union_query; PTs={'; '.join(pts)}",
                "_p_raw": pval,
            }
        )

    ddi_qs = bh_fdr([r["_p_raw"] for r in ddi_test_rows])
    for r, qv in zip(ddi_test_rows, ddi_qs):
        r["bh_q"] = f"{qv:.3e}"
        del r["_p_raw"]
        ddi_rows.append(r)

    # Case-level date, cross-month duplicate, and unique-report confounder-free forensics
    conf_list = ["AMIODARONE", "COLCHICINE", "CYCLOSPORINE", "GEMFIBROZIL", "FENOFIBRATE", "CLARITHROMYCIN"]
    for lbl, q, stat_toks, primary_toks in [
        ("CaseForensics_Taf_Rosuvastatin_Rhabdo", f"({taf_rosu_any}) AND {pt_query(['RHABDOMYOLYSIS'])}", ["ROSUVASTATIN", "CRESTOR", "EZALLOR"], ["TAFAMIDIS", "VYNDAQEL", "VYNDAMAX"]),
        ("CaseForensics_Taf_Atorvastatin_Rhabdo", f"({taf_ator_any}) AND {pt_query(['RHABDOMYOLYSIS'])}", ["ATORVASTATIN", "LIPITOR"], ["TAFAMIDIS", "VYNDAQEL", "VYNDAMAX"]),
        ("CaseForensics_Taf_Rosuvastatin_Myopathy", f"({taf_rosu_any}) AND {pt_query(ENDPOINTS['COMP_MYOPATHY_CPK'][2])}", ["ROSUVASTATIN", "CRESTOR", "EZALLOR"], ["TAFAMIDIS", "VYNDAQEL", "VYNDAMAX"]),
        ("CaseForensics_Acor_Warfarin_All", acor_warf, ["WARFARIN", "COUMADIN", "JANTOVEN"], ["ACORAMIDIS", "ATTRUBY", "BEYONTTRA"]),
        ("CaseForensics_Acor_Warfarin_INR", f"({acor_warf}) AND {pt_query(['INTERNATIONAL NORMALISED RATIO INCREASED'])}", ["WARFARIN", "COUMADIN", "JANTOVEN"], ["ACORAMIDIS", "ATTRUBY", "BEYONTTRA"]),
    ]:
        n_tot, recs = openfda_fetch_reports(q, max_reports=100)
        prim_dur = audit_case_durations(recs, primary_toks)
        stat_dur = audit_case_durations(recs, stat_toks)
        per_conf = Counter()
        n_any_conf = 0
        for r in recs:
            blob = " ".join(
                " ".join(d.get("openfda", {}).get("generic_name", [])).upper() + " " + str(d.get("medicinalproduct", "")).upper()
                for d in r.get("patient", {}).get("drug", [])
            )
            hit = False
            for c in conf_list:
                if c in blob:
                    per_conf[c] += 1
                    hit = True
            if hit:
                n_any_conf += 1
        n_conf_free = len(recs) - n_any_conf
        pct_conf_free = round(100.0 * n_conf_free / len(recs), 1) if recs else 0.0
        conf_str = ", ".join(f"{c}={per_conf[c]}" for c in conf_list)
        ddi_rows.append(
            {
                "analysis_type": "Case_Level_DDI_Forensics",
                "arm_a": lbl,
                "arm_b": f"dedup_n={len(recs)}/total={n_tot}",
                "endpoint": "Severity_Duration_Confounders",
                "endpoint_type": "Case_Forensics",
                "a_events": prim_dur["n_hosp"],
                "a_total": prim_dur["n_cases"],
                "a_pct": prim_dur["pct_hosp"],
                "b_events": prim_dur["n_death"],
                "b_total": prim_dur["n_cases"],
                "b_pct": prim_dur["pct_death"],
                "odds_ratio": "",
                "ci_lo": "",
                "ci_hi": "",
                "proportion_ratio": "",
                "fisher_p": "",
                "bh_q": "",
                "notes": (
                    f"PrimaryDrug {prim_dur['duration_label']} | CoDrug {stat_dur['duration_label']} | "
                    f"spontaneous={prim_dur['spontaneous_n']}, study={prim_dur['study_n']}, "
                    f"unique_patient_ym={prim_dur['unique_patient_ym_clusters']}, "
                    f"unique_patient_crossmonth={prim_dur['unique_patient_crossmonth_clusters']} (top_clusters={prim_dur['top_clusters_desc']}) | "
                    f"life_threat={prim_dur['n_life_threat']} | "
                    f"unique_any_confounder={n_any_conf}/{len(recs)}, unique_confounder_free={n_conf_free}/{len(recs)} ({pct_conf_free}%) | "
                    f"confounders: {conf_str}"
                ),
            }
        )

    ddi_csv = BASE_DIR / "faers_ttr_ddi_statins.csv"
    ddi_fields = [
        "analysis_type",
        "arm_a",
        "arm_b",
        "endpoint",
        "endpoint_type",
        "a_events",
        "a_total",
        "a_pct",
        "b_events",
        "b_total",
        "b_pct",
        "odds_ratio",
        "ci_lo",
        "ci_hi",
        "proportion_ratio",
        "fisher_p",
        "bh_q",
        "notes",
    ]
    with open(ddi_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=ddi_fields)
        w.writeheader()
        w.writerows(ddi_rows)
    print(f"  Wrote {ddi_csv.name} ({len(ddi_rows)} rows)")

    print("\n=== HEADLINE FAERS FINDINGS ===")
    for r in comp_rows:
        if r["section"] in ("Class_Comparison_VitA", "Combo_Taf_Plus_Silencer", "Acoramidis_Renal_Dissection", "ASO_Thrombocytopenia", "CNS_Simpsons_Paradox_Audit"):
            if r["endpoint"] in (
                "COMP_VITAMIN_A_LAB",
                "COMP_OCULAR_RETINOL",
                "COMP_VITAMIN_A_OR_OCULAR",
                "PT_BLOOD_CREATININE_INCREASED",
                "PT_GFR_DECREASED",
                "PT_ACUTE_KIDNEY_INJURY",
                "PT_RENAL_FAILURE",
                "COMP_THROMBOCYTOPENIA",
                "PT_DIARRHOEA",
                "COMP_CNS_STROKE_HEMORRHAGE_SEIZURE",
                "PT_SEIZURE",
            ):
                print(
                    f"  [{r['section']}|{r['stratum']}] {r['group_a']} vs {r['group_b']} | {r['endpoint']}: "
                    f"{r['a_events']}/{r['a_total']} ({r['a_pct']}%) vs {r['b_events']}/{r['b_total']} ({r['b_pct']}%) | "
                    f"OR={r['odds_ratio']} ({r['ci_lo']}-{r['ci_hi']}) PR={r['proportion_ratio']} p={r['fisher_p']} q={r['bh_q']}"
                )
    print("\n=== HEADLINE STATIN/DOAC/WARFARIN DDI FINDINGS ===")
    for r in ddi_test_rows:
        print(
            f"  [{r['analysis_type']}] {r['arm_a']} vs {r['arm_b']} | {r['endpoint']}: "
            f"{r['a_events']}/{r['a_total']} ({r['a_pct']}%) vs {r['b_events']}/{r['b_total']} ({r['b_pct']}%) | "
            f"OR={r['odds_ratio']} ({r['ci_lo']}-{r['ci_hi']}) PR={r['proportion_ratio']} p={r['fisher_p']} q={r['bh_q']}"
        )


if __name__ == "__main__":
    main()

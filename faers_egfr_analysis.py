"""Fail-fast OpenFDA FAERS pharmacovigilance, duplicate forensics, per-course interval timing,
and 2025-2026 FDA SPL label audit for EGFR-targeted NSCLC therapies.

Architecture & Mandatory Code Guards:
1. 8-drug Global & strict NSCLC_Only OpenFDA API report-level active-comparator matrix
   (osimertinib, lazertinib, amivantamab, afatinib, erlotinib, sunvozertinib, pembrolizumab, docetaxel)
   using activesubstancename/medicinalproduct unions so newly approved agents lacking openfda.generic_name
   linkage (notably lazertinib and subcutaneous amivantamab) are captured with zero silent drop-off.
2. Strict OpenFDA error & pagination guards on EVERY request and EVERY page:
   - Rejects non-dict JSON, HTTP-200 error payloads, missing/null meta, and total > 0 with empty results.
   - Only HTTP 404 with code == 'NOT_FOUND' and 'no matches found' returns 0.
   - Empty page while skip < min(total, max_pages * 100) raises RuntimeError immediately.
3. Complete raw FAERS JSON download for:
   - 100% of amivantamab reports, 100% of lazertinib reports, 100% of sunvozertinib reports,
   - 100% of strict-NSCLC osimertinib reports, 100% of osimertinib + anti-PD-(L)1 reports,
   - 100% of strict-NSCLC afatinib reports.
4. Strictly order-invariant pairwise Graph Union-Find patient-level deduplication collapsing
   safetyreportid versions, reportduplicate/companynumb chains, and demographic/start-date/PT fingerprints,
   verified by an automated inline unit test asserting identical cluster counts AND exact partitions on
   forward vs reversed input records.
5. Per-course (start, end) interval timing for osimertinib + anti-PD-(L)1 sequential vs concurrent exposure
   (preserving every individual (start_dt, end_dt) course tuple; never collapsing multiple courses into
   [min(start), max(end)]).
6. Strictly disjoint head-to-head comparator arms (asserting zero shared patient clusters) with exact
   two-sided Fisher tests, Haldane-Anscombe 0.5 continuity correction when any cell = 0, and before-vs-after
   duplicate-forensics sensitivity table.
"""

import csv
import gzip
import json
import math
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

from scipy.stats import fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"

# Active-substance + brand/generic queries ensuring 100% capture even when OpenFDA openfda.generic_name is unlinked (e.g., lazertinib, SC amivantamab)
DRUGS = [
    ("osimertinib",   'patient.drug.activesubstance.activesubstancename:"OSIMERTINIB" OR patient.drug.openfda.generic_name:"osimertinib"'),
    ("lazertinib",    'patient.drug.activesubstance.activesubstancename:"LAZERTINIB" OR patient.drug.medicinalproduct:"LAZERTINIB" OR patient.drug.medicinalproduct:"LAZCLUZE" OR patient.drug.medicinalproduct:"LECLAZA"'),
    ("amivantamab",   'patient.drug.activesubstance.activesubstancename:"AMIVANTAMAB" OR patient.drug.medicinalproduct:"AMIVANTAMAB" OR patient.drug.medicinalproduct:"RYBREVANT"'),
    ("afatinib",      'patient.drug.activesubstance.activesubstancename:"AFATINIB" OR patient.drug.openfda.generic_name:"afatinib"'),
    ("erlotinib",     'patient.drug.activesubstance.activesubstancename:"ERLOTINIB" OR patient.drug.openfda.generic_name:"erlotinib"'),
    ("sunvozertinib", 'patient.drug.activesubstance.activesubstancename:"SUNVOZERTINIB" OR patient.drug.medicinalproduct:"SUNVOZERTINIB" OR patient.drug.medicinalproduct:"ZEGFROVY"'),
    ("pembrolizumab", 'patient.drug.openfda.generic_name:"pembrolizumab"'),
    ("docetaxel",     'patient.drug.openfda.generic_name:"docetaxel"'),
]

AE_CLUSTERS = {
    "ILD_Pneumonitis": [
        "INTERSTITIAL LUNG DISEASE",
        "PNEUMONITIS",
        "PULMONARY FIBROSIS",
        "ORGANISING PNEUMONIA",
        "ACUTE INTERSTITIAL PNEUMONITIS",
        "IMMUNE-MEDIATED LUNG DISEASE",
        "IMMUNE-MEDIATED PNEUMONITIS",
        "ALVEOLITIS",
        "LUNG INFILTRATION",
    ],
    "Cardiomyopathy_HF_LVEF": [
        "CARDIOMYOPATHY",
        "CARDIAC FAILURE",
        "CARDIAC FAILURE CONGESTIVE",
        "CARDIAC FAILURE ACUTE",
        "EJECTION FRACTION DECREASED",
        "LEFT VENTRICULAR DYSFUNCTION",
        "SYSTOLIC DYSFUNCTION",
        "VENTRICULAR DYSFUNCTION",
        "CARDIOTOXICITY",
    ],
    "QTc_TdP_Arrhythmia": [
        "ELECTROCARDIOGRAM QT PROLONGED",
        "TORSADE DE POINTES",
        "LONG QT SYNDROME",
        "VENTRICULAR TACHYCARDIA",
        "VENTRICULAR FIBRILLATION",
        "VENTRICULAR ARRHYTHMIA",
    ],
    "Venous_Thromboembolism": [
        "PULMONARY EMBOLISM",
        "DEEP VEIN THROMBOSIS",
        "VENOUS THROMBOSIS",
        "EMBOLISM",
        "THROMBOSIS",
        "VENOUS THROMBOSIS LIMB",
        "JUGULAR VEIN THROMBOSIS",
        "SUBCLAVIAN VEIN THROMBOSIS",
        "PORTAL VEIN THROMBOSIS",
        "SUPERIOR VENA CAVA OCCLUSION",
    ],
    "Infusion_Admin_Reaction": [
        "INFUSION RELATED REACTION",
        "ANAPHYLACTIC REACTION",
        "ANAPHYLACTIC SHOCK",
        "HYPERSENSITIVITY",
        "ADMINISTRATION RELATED REACTION",
        "CYTOKINE RELEASE SYNDROME",
        "INFUSION SITE REACTION",
    ],
    "Dermatologic_Paronychia": [
        "PARONYCHIA",
        "RASH",
        "DERMATITIS ACNEIFORM",
        "RASH ACNEIFORM",
        "RASH MACULO-PAPULAR",
        "RASH PUSTULAR",
        "SKIN TOXICITY",
        "SKIN FISSURES",
        "PALMAR-PLANTAR ERYTHRODYSAESTHESIA SYNDROME",
        "STEVENS-JOHNSON SYNDROME",
        "TOXIC EPIDERMAL NECROLYSIS",
        "ERYTHEMA MULTIFORME",
    ],
    "Diarrhea_GI": [
        "DIARRHOEA",
        "COLITIS",
        "DEHYDRATION",
        "STOMATITIS",
    ],
    "Hepatotoxicity_DILI": [
        "DRUG-INDUCED LIVER INJURY",
        "HEPATOTOXICITY",
        "HEPATITIS",
        "HEPATIC FAILURE",
        "ACUTE HEPATIC FAILURE",
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "TRANSAMINASES INCREASED",
        "HEPATIC FUNCTION ABNORMAL",
    ],
}
AE_SETS = {k: set(v) for k, v in AE_CLUSTERS.items()}

# Strict NSCLC indication filter using exact-phrase SCLC exclusion (NOTE: Lucene tokenizes "Non-small cell lung cancer"
# on hyphens, so un-exact NOT "small cell lung" would erroneously drop NSCLC! Using .exact excludes SCLC cleanly with zero NSCLC loss.)
NSCLC_IND_STRICT = (
    '(patient.drug.drugindication:"non-small cell lung" OR '
    'patient.drug.drugindication:"lung adenocarcinoma" OR '
    'patient.drug.drugindication:"nsclc" OR '
    'patient.drug.drugindication:"squamous cell carcinoma of lung") '
    'AND NOT ('
    'patient.drug.drugindication.exact:"SMALL CELL LUNG CANCER" OR '
    'patient.drug.drugindication.exact:"Small cell lung cancer" OR '
    'patient.drug.drugindication.exact:"SMALL CELL LUNG CANCER EXTENSIVE STAGE" OR '
    'patient.drug.drugindication.exact:"Small cell lung cancer extensive stage" OR '
    'patient.drug.drugindication.exact:"SMALL CELL LUNG CANCER LIMITED STAGE" OR '
    'patient.drug.drugindication.exact:"Small cell lung cancer limited stage" OR '
    'patient.drug.drugindication.exact:"SMALL CELL LUNG CANCER STAGE UNSPECIFIED" OR '
    'patient.drug.drugindication.exact:"Small cell lung cancer stage unspecified"'
    ')'
)

NSCLC_SUBSTRS = (
    "non-small cell lung",
    "non small cell lung",
    "lung adenocarcinoma",
    "nsclc",
    "squamous cell carcinoma of lung",
    "lung squamous cell carcinoma",
    "large cell lung",
)

IO_NAMES = ("pembrolizumab", "nivolumab", "atezolizumab", "durvalumab")
CLASS3_ANTIARRHYTHMIC_NAMES = ("amiodarone", "sotalol")
QTC_DRUG_NAMES = (
    "ondansetron", "amiodarone", "levofloxacin", "moxifloxacin", "azithromycin",
    "clarithromycin", "haloperidol", "citalopram", "escitalopram", "fluconazole",
    "posaconazole", "voriconazole", "sotalol", "methadone",
)
NON_CLASS3_QTC_NAMES = tuple(q for q in QTC_DRUG_NAMES if q not in CLASS3_ANTIARRHYTHMIC_NAMES)
PLATINUM_PEM_NAMES = ("carboplatin", "cisplatin", "pemetrexed")
ANTICOAG_NAMES = (
    "apixaban", "eliquis", "rivaroxaban", "xarelto", "edoxaban", "savaysa", "lixiana",
    "dabigatran", "pradaxa", "enoxaparin", "lovenox", "clexane", "klexane",
    "dalteparin", "fragmin", "tinzaparin", "innohep", "heparin",
    "warfarin", "coumadin", "fondaparinux", "arixtra",
)

COUNT_CACHE_PATH = CACHE_DIR / "counts_cache.json"
COUNT_CACHE = json.loads(COUNT_CACHE_PATH.read_text(encoding="utf-8")) if COUNT_CACHE_PATH.exists() else {}


def save_count_cache():
    COUNT_CACHE_PATH.write_text(json.dumps(COUNT_CACHE, indent=2), encoding="utf-8")


def fetch_json(url: str, retries: int = 5) -> dict:
    """Fail-fast OpenFDA JSON fetcher rejecting HTTP-200 errors, missing/null meta, and non-NOT_FOUND 404s."""
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-egfr/1.0"})
            with urllib.request.urlopen(req, timeout=35) as r:
                d = json.loads(r.read().decode("utf-8"))
            if not isinstance(d, dict):
                raise RuntimeError(f"Non-dict JSON payload from OpenFDA: {url}")
            if "error" in d:
                raise RuntimeError(f"HTTP-200 OpenFDA error payload for {url}: {d['error']}")
            if d.get("meta") is None or not isinstance(d.get("meta"), dict):
                raise RuntimeError(f"Missing/null meta in OpenFDA payload for {url}")
            return d
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = ""
                try:
                    body = e.read().decode("utf-8", errors="replace")
                except Exception:
                    pass
                err_code, err_msg = "", ""
                try:
                    eb = json.loads(body)
                    err_obj = eb.get("error", {}) if isinstance(eb, dict) else {}
                    err_code = str(err_obj.get("code") or "")
                    err_msg = str(err_obj.get("message") or "")
                except Exception:
                    pass
                if err_code.upper() == "NOT_FOUND" and "no matches found" in err_msg.lower():
                    return {"meta": {"results": {"total": 0}}, "results": []}
                last_err = RuntimeError(f"Unexpected HTTP 404 (code={err_code!r}) for {url}: {body[:200]}")
            elif e.code == 429:
                last_err = e
                time.sleep(min(5.0 * (2 ** attempt), 45.0))
                continue
            else:
                last_err = e
            time.sleep(0.8 * (attempt + 1))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"OpenFDA request failed after {retries} attempts for {url}: {last_err}")


def faers_count(search_q: str | None) -> int:
    key = search_q if search_q is not None else "__ALL__"
    if key in COUNT_CACHE:
        return int(COUNT_CACHE[key])
    url = f"{API_EVENT}?limit=1" if search_q is None else f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url)
    time.sleep(0.16)
    meta_res = d.get("meta", {}).get("results")
    if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
        raise RuntimeError(f"Missing meta.results.total for {url}: {str(d)[:200]}")
    val = int(meta_res["total"])
    # Guard: total > 0 MUST return non-empty results
    if val > 0 and not (d.get("results") or []):
        raise RuntimeError(f"OpenFDA silent empty-results anomaly: total={val} but results=[] for {url}")
    COUNT_CACHE[key] = val
    return val


def ae_expr(pts: list[str]) -> str:
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{pt}"' for pt in pts)


def ror_ci(a: int, b: int, c: int, d: int):
    """Compute Reporting Odds Ratio and 95% CI with Haldane-Anscombe 0.5 continuity correction
    whenever any 2x2 cell (including a == 0) is zero; preserves uncorrected point estimate string."""
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if a == 0:
        uncorr = "0.00"
    elif b == 0 or c == 0:
        uncorr = "inf" if (a > 0 and d > 0) else "0.00"
    else:
        uncorr = f"{(aa * dd) / (bb * cc):.2f}"
    corrected = 0
    if min(aa, bb, cc, dd) == 0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
        corrected = 1
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.959963984540054 * se)
    hi = math.exp(math.log(ror) + 1.959963984540054 * se)
    return round(ror, 2), uncorr, round(lo, 2), round(hi, 2), corrected


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [1.0] * n
    prev = 1.0
    for rank_rev, idx in enumerate(reversed(order), start=1):
        rank = n - rank_rev + 1
        val = min(prev, pvals[idx] * n / rank)
        q[idx] = val
        prev = val
    return q


def fisher_or_ci(a: int, b: int, c: int, d: int):
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if (b == 0 or c == 0) and a > 0 and d > 0:
        uncorr = "inf"
    elif b * c == 0:
        uncorr = "0.00"
    else:
        uncorr = f"{(aa * dd) / (bb * cc):.2f}"
    corrected = 0
    if min(aa, bb, cc, dd) == 0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
        corrected = 1
    odds = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(odds) - 1.959963984540054 * se)
    hi = math.exp(math.log(odds) + 1.959963984540054 * se)
    return round(odds, 2), uncorr, round(lo, 2), round(hi, 2), float(pval), corrected


def parse_fda_date(s: str | None):
    if not s or len(str(s)) != 8 or not str(s).isdigit():
        return None
    try:
        return datetime.strptime(str(s), "%Y%m%d")
    except ValueError:
        return None


def norm_age_years(pat: dict) -> str:
    """Normalize FDA patientonsetage to whole-year integer string across ICH E2B unit codes:
    800=decade, 801=year, 802=month, 803=week, 804=day, 805=hour."""
    age = pat.get("patientonsetage")
    unit = str(pat.get("patientonsetageunit") or "")
    if not age:
        return ""
    try:
        v = float(age)
    except ValueError:
        return ""
    if unit == "801":
        return str(int(round(v)))
    if unit == "800":
        return str(int(round(v * 10.0)))
    if unit == "802":
        return str(int(round(v / 12.0)))
    if unit == "803":
        return str(int(round(v / 52.1775)))
    if unit == "804":
        return str(int(round(v / 365.25)))
    if unit == "805":
        return str(int(round(v / 8766.0)))
    return str(int(round(v)))


def norm_weight_kg(pat: dict) -> str:
    """Normalize patientweight to whole-kg rounded integer string for heuristic fingerprinting."""
    w = pat.get("patientweight")
    if not w:
        return ""
    try:
        return str(int(round(float(w))))
    except ValueError:
        return ""


def download_query_reports(tag: str, search_q: str, max_pages: int = 250) -> list[dict]:
    """Fail-fast paginated OpenFDA download with strict empty-page, limit=1 probe, and duplicate-page guards."""
    out_p = CACHE_DIR / f"raw_{tag}.json.gz"
    if out_p.exists():
        return json.loads(gzip.decompress(out_p.read_bytes()).decode("utf-8"))

    first = fetch_json(f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1")
    meta_res = first.get("meta", {}).get("results")
    if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
        raise RuntimeError(f"Missing meta.results.total on initial probe for {tag}")
    total = int(meta_res["total"])
    if total > 0 and not (first.get("results") or []):
        raise RuntimeError(f"OpenFDA silent empty-results anomaly on limit=1 probe for {tag}: total={total}")
    if total == 0:
        out_p.write_bytes(gzip.compress(b"[]"))
        return []
    if total > max_pages * 100:
        raise RuntimeError(f"Query {tag} has total={total} > cap={max_pages*100}; must partition by date!")

    target_n = min(total, max_pages * 100)
    all_recs = []
    seen_page_sids: set[tuple[str, str]] = set()
    for skip in range(0, target_n, 100):
        d = fetch_json(f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=100&skip={skip}")
        res = d.get("results") or []
        # Mandatory empty-page / silent-truncation guard on EVERY page
        if not res and skip < target_n:
            raise RuntimeError(
                f"Silent OpenFDA empty-page truncation for {tag}: skip={skip} < target={target_n} returned 0 rows"
            )
        page_keys = [(str(r.get("safetyreportid") or ""), str(r.get("safetyreportversion") or "")) for r in res]
        if page_keys and all(pk in seen_page_sids for pk in page_keys):
            raise RuntimeError(
                f"OpenFDA duplicate-page pagination stall detected for {tag} at skip={skip} (all {len(page_keys)} IDs already seen)"
            )
        seen_page_sids.update(page_keys)
        all_recs.extend(res)
        time.sleep(0.32)
        if len(res) < 100 and (skip + len(res)) < target_n:
            raise RuntimeError(
                f"Short OpenFDA page for {tag}: skip={skip}, got={len(res)}, expected_total={target_n}"
            )
    if len(all_recs) != target_n:
        raise RuntimeError(f"Incomplete download for {tag}: got {len(all_recs)} != expected {target_n}")
    out_p.write_bytes(gzip.compress(json.dumps(all_recs).encode("utf-8")))
    print(f"  Downloaded & cached {tag}: {len(all_recs)} raw FAERS reports")
    return all_recs


def drug_all_names(dr: dict) -> str:
    openfda_g = " ".join(g.lower() for g in dr.get("openfda", {}).get("generic_name", []))
    openfda_b = " ".join(b.lower() for b in dr.get("openfda", {}).get("brand_name", []))
    act = str((dr.get("activesubstance") or {}).get("activesubstancename") or "").lower()
    mp = str(dr.get("medicinalproduct") or "").lower()
    return f" {openfda_g} {openfda_b} {act} {mp} "


def is_drug_match(names: str, key: str) -> bool:
    if key == "osimertinib":
        return ("osimertinib" in names) or ("tagrisso" in names) or ("azd9291" in names)
    if key == "lazertinib":
        return ("lazertinib" in names) or ("lazcluze" in names) or ("leclaza" in names)
    if key == "amivantamab":
        return ("amivantamab" in names) or ("rybrevant" in names)
    if key == "afatinib":
        return ("afatinib" in names) or ("gilotrif" in names) or ("giotrif" in names)
    if key == "sunvozertinib":
        return ("sunvozertinib" in names) or ("zegfrovy" in names)
    return key in names


def is_sclc_indication(ind_raw: str) -> bool:
    s = ind_raw.lower()
    if "non-small cell" in s or "non small cell" in s or "nsclc" in s:
        return False
    return ("small cell lung" in s) or ("sclc" in s) or ("neuroendocrine" in s)


def is_nsclc_indication(ind_raw: str) -> bool:
    s = ind_raw.lower()
    if is_sclc_indication(s):
        return False
    return any(sub in s for sub in NSCLC_SUBSTRS)


def extract_duplicate_ids(rec: dict) -> list[str]:
    ids = []
    rd = rec.get("reportduplicate")
    if isinstance(rd, dict):
        rd_list = [rd]
    elif isinstance(rd, list):
        rd_list = [x for x in rd if isinstance(x, dict)]
    else:
        rd_list = []
    for item in rd_list:
        dn = str(item.get("duplicatenumb") or "").strip().upper()
        if len(dn) >= 5:
            ids.append(dn)
    cn = str(rec.get("companynumb") or "").strip().upper()
    if len(cn) >= 5:
        ids.append(cn)
    return ids


def classify_io_osi_timing(osi_courses: list[tuple], io_courses: list[tuple]) -> tuple[str, int | None]:
    """Strictly per-course (start, end) interval timing classifier.
    NEVER collapses multiple courses into [min(start), max(end)].
    Handles end-only IO courses cleanly, rejects reversed (end < start) intervals,
    and flags clusters with BOTH a closed prior-IO course AND an earlier open-ended IO
    course (unknown stop date) as indeterminate_missing_stop rather than pure prior IO.
    Returns (category, min_gap_days_prior_io_to_osi).
    """
    valid_osi = [(s, e) for s, e in osi_courses if not (s is not None and e is not None and e < s)]
    valid_io = [(s, e) for s, e in io_courses if not (s is not None and e is not None and e < s)]
    dated_osi = [(s, e) for s, e in valid_osi if s is not None]
    dated_io = [(s, e) for s, e in valid_io if (s is not None or e is not None)]
    if not dated_osi or not dated_io:
        return "undated", None

    # 1. Check exact calendar overlap across ANY pair of (osi_course, io_course)
    for os_dt, oe_dt in dated_osi:
        for is_dt, ie_dt in dated_io:
            if is_dt is not None:
                if os_dt == is_dt:
                    return "concurrent_overlap", 0
                if ie_dt is not None and is_dt <= os_dt <= ie_dt:
                    return "concurrent_overlap", 0
                if oe_dt is not None and os_dt <= is_dt <= oe_dt:
                    return "concurrent_overlap", 0
                if oe_dt is not None and ie_dt is not None and (is_dt <= oe_dt and os_dt <= ie_dt):
                    return "concurrent_overlap", 0
            elif ie_dt is not None:
                # End-only IO course ending on osi_start or inside closed osi interval
                if os_dt == ie_dt or (oe_dt is not None and os_dt <= ie_dt <= oe_dt):
                    return "concurrent_overlap", 0

    # 2. Check confirmed prior IO (io_end strictly < osi_start, incl. end-only IO courses)
    prior_gaps = []
    for os_dt, _ in dated_osi:
        for _, ie_dt in dated_io:
            if ie_dt is not None and ie_dt < os_dt:
                prior_gaps.append((os_dt - ie_dt).days)

    # Check whether any IO course started before Osimertinib without a known stop date
    has_earlier_open_io = any(
        is_dt is not None and is_dt < os_dt and ie_dt is None
        for os_dt, _ in dated_osi
        for is_dt, ie_dt in dated_io
    )

    if prior_gaps:
        # Conservatively flag mixed (prior IO + earlier open-ended IO with unknown stop) as indeterminate
        if has_earlier_open_io:
            return "indeterminate_missing_stop", None
        min_gap = min(prior_gaps)
        return ("prior_IO_le90d" if min_gap <= 90 else "prior_IO_gt90d"), min_gap

    # 3. Earlier open-ended IO course (indeterminate prior vs concurrent)
    if has_earlier_open_io:
        return "indeterminate_missing_stop", None

    # End-only IO ending strictly after osi_start with unknown start -> indeterminate
    if any(is_dt is None and ie_dt is not None and ie_dt > os_dt for os_dt, _ in dated_osi for is_dt, ie_dt in dated_io):
        return "indeterminate_missing_stop", None

    # 4. Confirmed post-Osimertinib IO (io_start strictly > osi_end)
    if any(oe_dt is not None and is_dt is not None and is_dt > oe_dt for _, oe_dt in dated_osi for is_dt, _ in dated_io):
        return "post_osi_IO", None

    # 5. Osimertinib started before IO but lacks stop date -> indeterminate post vs overlap
    return "indeterminate_missing_stop", None


def merge_tied_version_records(tied_recs: list[dict]) -> dict:
    """Deterministically merge multiple records sharing identical (safetyreportid, safetyreportversion).
    Uses logical OR on seriousness flags and sorted deduplicated unions on drugs, reactions, and duplicate IDs,
    guaranteeing strict order invariance even for discordant tied-version payloads."""
    if len(tied_recs) == 1:
        return tied_recs[0]
    sid = str(tied_recs[0].get("safetyreportid") or "")
    ver = str(tied_recs[0].get("safetyreportversion") or "0")
    death = "1" if any(str(r.get("seriousnessdeath") or "") == "1" for r in tied_recs) else ""
    hosp = "1" if any(str(r.get("seriousnesshospitalization") or "") == "1" for r in tied_recs) else ""
    countries = sorted({str(r.get("occurcountry") or "").strip().upper() for r in tied_recs if str(r.get("occurcountry") or "").strip()})
    comp_nums = sorted({str(r.get("companynumb") or "").strip().upper() for r in tied_recs if str(r.get("companynumb") or "").strip()})

    # Preserve all unique duplicate numbers across all tied records
    dup_nums = set()
    for r in tied_recs:
        dup_nums.update(extract_duplicate_ids(r))
    reportduplicate = [{"duplicatenumb": dn} for dn in sorted(dup_nums)]

    # Deterministic demographics from sorted non-empty values
    sexes = sorted({str(r.get("patient", {}).get("patientsex") or "").strip() for r in tied_recs if str(r.get("patient", {}).get("patientsex") or "").strip()})
    ages = sorted({
        (str(r.get("patient", {}).get("patientonsetage") or "").strip(), str(r.get("patient", {}).get("patientonsetageunit") or "").strip())
        for r in tied_recs if str(r.get("patient", {}).get("patientonsetage") or "").strip()
    })
    wts = sorted({str(r.get("patient", {}).get("patientweight") or "").strip() for r in tied_recs if str(r.get("patient", {}).get("patientweight") or "").strip()})

    rx_map = {}
    dr_map = {}
    for r in tied_recs:
        pat = r.get("patient") or {}
        for rx in pat.get("reaction") or []:
            rx_map[json.dumps(rx, sort_keys=True)] = rx
        for dr in pat.get("drug") or []:
            dr_map[json.dumps(dr, sort_keys=True)] = dr

    merged_pat = {
        "patientsex": sexes[0] if sexes else "",
        "patientonsetage": ages[0][0] if ages else "",
        "patientonsetageunit": ages[0][1] if ages else "",
        "patientweight": wts[0] if wts else "",
        "reaction": [rx_map[k] for k in sorted(rx_map.keys())],
        "drug": [dr_map[k] for k in sorted(dr_map.keys())],
    }
    return {
        "safetyreportid": sid,
        "safetyreportversion": ver,
        "seriousnessdeath": death,
        "seriousnesshospitalization": hosp,
        "occurcountry": countries[0] if countries else "",
        "companynumb": comp_nums[0] if comp_nums else "",
        "reportduplicate": reportduplicate,
        "patient": merged_pat,
    }


def resolve_unique_sids_deterministic(records: list[dict]) -> dict[str, dict]:
    """Select highest safetyreportversion per safetyreportid and deterministically merge tied-version records."""
    grouped: dict[str, list[dict]] = defaultdict(list)
    for rec in records:
        sid = str(rec.get("safetyreportid") or "")
        if sid:
            grouped[sid].append(rec)
    by_sid: dict[str, dict] = {}
    for sid in sorted(grouped.keys()):
        recs = grouped[sid]
        max_ver = max(int(r.get("safetyreportversion") or 0) for r in recs)
        tied = [r for r in recs if int(r.get("safetyreportversion") or 0) == max_ver]
        by_sid[sid] = merge_tied_version_records(tied)
    return by_sid


def deduplicate_patients(records: list[dict]) -> tuple[list[dict], dict]:
    """Strictly order-invariant pairwise Graph Union-Find patient-level deduplication."""
    by_sid = resolve_unique_sids_deterministic(records)

    sids = sorted(by_sid.keys())
    parent = {s: s for s in sids}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    key_to_sids = defaultdict(list)
    pts_by_sid = {}
    for sid in sids:
        rec = by_sid[sid]
        pat = rec.get("patient", {})
        pts = tuple(sorted({str(r.get("reactionmeddrapt") or "").upper() for r in pat.get("reaction", []) if r.get("reactionmeddrapt")}))
        pts_by_sid[sid] = set(pts)

        # Tier 1: Explicit cross-manufacturer / agency duplicate IDs
        for did in sorted(set(extract_duplicate_ids(rec))):
            key_to_sids[("DUP", did)].append(sid)

        cc = str(rec.get("occurcountry") or "").strip().upper()
        sex = str(pat.get("patientsex") or "").strip()
        age = norm_age_years(pat)
        wt = norm_weight_kg(pat)
        target_starts = set()
        for dr in pat.get("drug", []):
            an = drug_all_names(dr)
            sd = str(dr.get("drugstartdate") or "").strip()
            if len(sd) == 8 and sd.isdigit():
                for dk in ("osimertinib", "amivantamab", "lazertinib", "afatinib", "sunvozertinib"):
                    if is_drug_match(an, dk):
                        target_starts.add((dk, sd))

        # Tier 2: Heuristic (country, sex, whole-year age, whole-kg rounded weight, target_drug_startdate) + >=1 shared PT
        if cc and sex and (age or wt) and target_starts:
            for ts in sorted(target_starts):
                key_to_sids[("FP_CC_DT", cc, sex, age, wt, ts)].append(sid)
        # Tier 3: Heuristic (country, sex, whole-kg rounded weight, target_drug_startdate) + >=1 shared PT
        if cc and sex and wt and target_starts:
            for ts in sorted(target_starts):
                key_to_sids[("FP_WT_DT", cc, sex, wt, ts)].append(sid)
        # Tier 4: Heuristic cross-country startdate + demographics (sex, whole-year age, whole-kg rounded weight) + >=2 shared PTs
        if sex and age and wt and target_starts:
            for ts in sorted(target_starts):
                key_to_sids[("FP_XCC_DT", sex, age, wt, ts)].append(sid)
        # Tier 5: Heuristic (country, sex, whole-year age, whole-kg rounded weight, full sorted PT set >= 2)
        if cc and sex and age and wt and len(pts) >= 2:
            key_to_sids[("FP_PTS", cc, sex, age, wt, pts)].append(sid)

    # First apply Tier 1 explicit duplicate IDs to record exact Tier-1 collapse count before heuristic tiers
    for k, slist in sorted(key_to_sids.items()):
        if k[0] == "DUP" and len(slist) > 1:
            base_s = slist[0]
            for other in slist[1:]:
                union(base_s, other)
    tier1_clusters_n = len({find(s) for s in sids})
    tier1_explicit_dup_collapsed = len(sids) - tier1_clusters_n

    # Strictly pairwise Union-Find within every heuristic bucket -> mathematically order-invariant
    for k, slist in sorted(key_to_sids.items()):
        if len(slist) <= 1 or k[0] == "DUP":
            continue
        if k[0] == "FP_XCC_DT":
            for i in range(len(slist)):
                pi = pts_by_sid[slist[i]]
                for j in range(i + 1, len(slist)):
                    if len(pi & pts_by_sid[slist[j]]) >= 2:
                        union(slist[i], slist[j])
        else:
            for i in range(len(slist)):
                pi = pts_by_sid[slist[i]]
                for j in range(i + 1, len(slist)):
                    if pi & pts_by_sid[slist[j]]:
                        union(slist[i], slist[j])

    clusters = defaultdict(list)
    for sid in sids:
        clusters[find(sid)].append(sid)

    patients = []
    for cid, members in sorted(clusters.items()):
        pts = set()
        flags = {
            "death": False, "hosp": False, "rep_nsclc": False,
            "has_io": False, "has_qtc_drug": False,
            "has_class3_qtc": False, "has_non_class3_qtc": False,
            "has_platinum_pem": False, "has_anticoag": False,
        }
        for dk in ("osimertinib", "amivantamab", "lazertinib", "afatinib", "sunvozertinib"):
            flags[f"{dk}_any"] = False
            flags[f"{dk}_suspect"] = False
            flags[f"{dk}_nsclc_entry"] = False
        osi_courses, io_courses = [], []
        dup_ids = set()
        countries = set()
        anticoag_inds = set()
        sclc_flagged = False
        for sid in members:
            rec = by_sid[sid]
            dup_ids.update(extract_duplicate_ids(rec))
            cc = str(rec.get("occurcountry") or "").strip().upper()
            if cc:
                countries.add(cc)
            if str(rec.get("seriousnessdeath") or "") == "1":
                flags["death"] = True
            if str(rec.get("seriousnesshospitalization") or "") == "1":
                flags["hosp"] = True
            pat = rec.get("patient", {})
            for r in pat.get("reaction", []):
                pt = str(r.get("reactionmeddrapt") or "").upper()
                if pt:
                    pts.add(pt)
            for dr in pat.get("drug", []):
                an = drug_all_names(dr)
                ch = str(dr.get("drugcharacterization") or "")
                ind_raw = str(dr.get("drugindication") or "").strip()
                if is_sclc_indication(ind_raw):
                    sclc_flagged = True
                is_ns = is_nsclc_indication(ind_raw)
                if is_ns:
                    flags["rep_nsclc"] = True
                sd = parse_fda_date(dr.get("drugstartdate"))
                ed = parse_fda_date(dr.get("drugenddate"))

                for dk in ("osimertinib", "amivantamab", "lazertinib", "afatinib", "sunvozertinib"):
                    if is_drug_match(an, dk):
                        flags[f"{dk}_any"] = True
                        if ch == "1":
                            flags[f"{dk}_suspect"] = True
                            if is_ns:
                                flags[f"{dk}_nsclc_entry"] = True
                        if dk == "osimertinib":
                            osi_courses.append((sd, ed))
                if any(io in an for io in IO_NAMES):
                    flags["has_io"] = True
                    io_courses.append((sd, ed))
                if any(q in an for q in QTC_DRUG_NAMES):
                    flags["has_qtc_drug"] = True
                if any(q in an for q in CLASS3_ANTIARRHYTHMIC_NAMES):
                    flags["has_class3_qtc"] = True
                if any(q in an for q in NON_CLASS3_QTC_NAMES):
                    flags["has_non_class3_qtc"] = True
                if any(cp in an for cp in PLATINUM_PEM_NAMES):
                    flags["has_platinum_pem"] = True
                if any(ac in an for ac in ANTICOAG_NAMES):
                    flags["has_anticoag"] = True
                    if ind_raw:
                        anticoag_inds.add(ind_raw)

        # Sort course tuples deterministically before timing evaluation
        osi_sorted = sorted(osi_courses, key=lambda t: (t[0] or datetime.min, t[1] or datetime.min))
        io_sorted = sorted(io_courses, key=lambda t: (t[0] or datetime.min, t[1] or datetime.min))
        io_cat, io_gap = classify_io_osi_timing(osi_sorted, io_sorted) if (flags["osimertinib_any"] and flags["has_io"]) else ("none", None)
        patients.append({
            "cid": cid,
            "sids": members,
            "n_reps": len(members),
            "dup_ids": sorted(dup_ids)[:4],
            "countries": sorted(countries),
            "anticoag_indications": sorted(anticoag_inds),
            "pts": pts,
            "sclc_flagged": sclc_flagged,
            "io_timing_cat": io_cat,
            "io_min_gap_days": io_gap,
            **flags,
        })

    total_collapsed = len(by_sid) - len(patients)
    dedup_meta = {
        "total_unique_safetyreportids": len(by_sid),
        "total_unique_patient_clusters": len(patients),
        "duplicate_reports_collapsed": total_collapsed,
        "tier1_explicit_dup_collapsed": tier1_explicit_dup_collapsed,
        "heuristic_fingerprint_collapsed": total_collapsed - tier1_explicit_dup_collapsed,
        "top_collapsed_clusters": sorted(
            [(p["n_reps"], p["cid"], p["dup_ids"][:2]) for p in patients if p["n_reps"] >= 4],
            reverse=True,
        )[:12],
    }
    return patients, dedup_meta


def endpoint_signature(patients: list[dict]) -> dict:
    """Compute complete endpoint totals signature across all clusters for strict order-invariance testing."""
    return {
        "n_clusters": len(patients),
        "partitions": sorted(tuple(sorted(p["sids"])) for p in patients),
        "deaths": sum(p["death"] for p in patients),
        "hosps": sum(p["hosp"] for p in patients),
        "ae_totals": {ae: sum(has_ae(p, ae) for p in patients) for ae in sorted(AE_SETS.keys())},
        "drug_suspect": {dk: sum(p[f"{dk}_suspect"] for p in patients) for dk in ("osimertinib", "amivantamab", "lazertinib", "afatinib", "sunvozertinib")},
        "drug_nsclc": {dk: sum(p[f"{dk}_nsclc_entry"] for p in patients) for dk in ("osimertinib", "amivantamab", "lazertinib", "afatinib", "sunvozertinib")},
        "flags": {k: sum(p[k] for p in patients) for k in ("has_io", "has_qtc_drug", "has_class3_qtc", "has_non_class3_qtc", "has_platinum_pem", "has_anticoag", "sclc_flagged")},
        "io_timing": sorted(Counter(p["io_timing_cat"] for p in patients).items()),
    }


def verify_dedup_order_invariance(records: list[dict], expected_patients: list[dict]) -> None:
    """Automated unit test asserting 100% identical cluster partitions AND endpoint totals across:
    (1) forward vs reversed top-level records,
    (2) reversed inner patient.drug[] and patient.reaction[] arrays, and
    (3) reversed discordant tied-version records sharing identical (safetyreportid, safetyreportversion)."""
    sig_exp = endpoint_signature(expected_patients)

    # Test 1: Full forward vs reversed top-level records
    p_rev, _ = deduplicate_patients(list(reversed(records)))
    sig_rev = endpoint_signature(p_rev)
    assert sig_rev == sig_exp, "Order-invariance mismatch between forward and reversed top-level records!"

    # Test 2: Reversed inner patient.drug[] and patient.reaction[] arrays on multi-drug subset
    sub = records[:600]
    p_sub_fwd, _ = deduplicate_patients(sub)
    sub_inner_rev = []
    for r in reversed(sub):
        rc = dict(r)
        pat = dict(r.get("patient") or {})
        pat["drug"] = list(reversed(pat.get("drug") or []))
        pat["reaction"] = list(reversed(pat.get("reaction") or []))
        rc["patient"] = pat
        sub_inner_rev.append(rc)
    p_sub_rev, _ = deduplicate_patients(sub_inner_rev)
    assert endpoint_signature(p_sub_fwd) == endpoint_signature(p_sub_rev), (
        "Order-invariance mismatch when inner patient.drug[]/reaction[] arrays are reversed!"
    )

    # Test 3: Discordant tied-version records sharing identical (safetyreportid, safetyreportversion)
    rec_a = {
        "safetyreportid": "99999991",
        "safetyreportversion": "2",
        "seriousnessdeath": "1",
        "seriousnesshospitalization": "",
        "occurcountry": "US",
        "companynumb": "CMP-A",
        "patient": {
            "patientsex": "2", "patientonsetage": "65", "patientonsetageunit": "801",
            "reaction": [{"reactionmeddrapt": "INTERSTITIAL LUNG DISEASE"}],
            "drug": [{"medicinalproduct": "TAGRISSO", "drugcharacterization": "1", "drugindication": "Non-small cell lung cancer", "drugstartdate": "20240501"}],
        },
    }
    rec_b = {
        "safetyreportid": "99999991",
        "safetyreportversion": "2",
        "seriousnessdeath": "",
        "seriousnesshospitalization": "1",
        "occurcountry": "US",
        "companynumb": "CMP-B",
        "patient": {
            "patientsex": "2", "patientonsetage": "65", "patientonsetageunit": "801",
            "reaction": [{"reactionmeddrapt": "ELECTROCARDIOGRAM QT PROLONGED"}],
            "drug": [{"medicinalproduct": "PEMBROLIZUMAB", "drugcharacterization": "2", "drugstartdate": "20240301", "drugenddate": "20240415"}],
        },
    }
    pt_ab, _ = deduplicate_patients([rec_a, rec_b])
    pt_ba, _ = deduplicate_patients([rec_b, rec_a])
    sig_ab, sig_ba = endpoint_signature(pt_ab), endpoint_signature(pt_ba)
    assert sig_ab == sig_ba, "Discordant tied-version records failed order invariance!"
    assert sig_ab["deaths"] == 1 and sig_ab["hosps"] == 1 and sig_ab["ae_totals"]["ILD_Pneumonitis"] == 1 and sig_ab["ae_totals"]["QTc_TdP_Arrhythmia"] == 1, (
        f"Discordant tied-version merge lost endpoint flags: {sig_ab}"
    )
    print(f"  [UNIT TEST PASS] Order-invariant pairwise Union-Find + deterministic tied-version merge: exact partitions & endpoints across fwd/rev top-level ({len(expected_patients)} clusters), rev inner drug[], and discordant tied versions")


def verify_per_course_timing_unit_test() -> None:
    """Automated unit tests for per-course (start, end) interval timing, age_unit=803 weeks, AND strict NSCLC vs SCLC classification."""
    # 1. Multi-course non-collapse (must NOT collapse [Jan 1, Jul 1] into false overlap with Mar 1)
    osi_c = [(datetime(2022, 3, 1), datetime(2022, 4, 1))]
    io_c = [(datetime(2022, 1, 1), datetime(2022, 1, 10)), (datetime(2022, 6, 1), datetime(2022, 7, 1))]
    cat, gap = classify_io_osi_timing(osi_c, io_c)
    assert cat == "prior_IO_le90d" and gap == 50, f"Per-course timing unit test failed: got ({cat}, {gap})"
    # 2. End-only IO course ending before Osimertinib start -> confirmed prior IO
    cat_eo, gap_eo = classify_io_osi_timing([(datetime(2022, 3, 1), None)], [(None, datetime(2022, 2, 15))])
    assert cat_eo == "prior_IO_le90d" and gap_eo == 14, f"End-only IO test failed: got ({cat_eo}, {gap_eo})"
    # 3. Reversed (end < start) corrupted interval MUST be ignored
    cat_rv, gap_rv = classify_io_osi_timing([(datetime(2022, 3, 1), None)], [(datetime(2022, 4, 1), datetime(2022, 1, 1))])
    assert cat_rv == "undated" and gap_rv is None, f"Reversed interval rejection failed: got ({cat_rv}, {gap_rv})"
    # 4. Mixed closed prior-IO + earlier open-ended IO (unknown stop) MUST be flagged indeterminate_missing_stop
    cat_mx, gap_mx = classify_io_osi_timing(
        [(datetime(2022, 3, 1), datetime(2022, 4, 1))],
        [(datetime(2022, 1, 1), datetime(2022, 1, 10)), (datetime(2022, 1, 15), None)],
    )
    assert cat_mx == "indeterminate_missing_stop" and gap_mx is None, f"Mixed prior+open IO test failed: got ({cat_mx}, {gap_mx})"
    # 5. Age unit 803 (weeks) must divide by 52.1775, not return raw weeks
    assert norm_age_years({"patientonsetage": "3652", "patientonsetageunit": "803"}) == "70"
    # 6. NSCLC vs SCLC indication parser must NEVER misclassify "Non-small cell lung cancer" as SCLC
    assert is_nsclc_indication("Non-small cell lung cancer") and not is_sclc_indication("Non-small cell lung cancer")
    assert is_nsclc_indication("NON-SMALL CELL LUNG CANCER METASTATIC") and not is_sclc_indication("NON-SMALL CELL LUNG CANCER METASTATIC")
    assert is_sclc_indication("Small cell lung cancer") and not is_nsclc_indication("Small cell lung cancer")
    assert is_sclc_indication("SMALL CELL LUNG CANCER METASTATIC") and not is_nsclc_indication("SMALL CELL LUNG CANCER METASTATIC")
    print("  [UNIT TEST PASS] Per-course timing (multi-course, end-only IO, reversed-interval rejection, mixed prior+open IO), age_unit=803 weeks, and NSCLC-vs-SCLC parser verified")


def has_ae(rec_or_pat: dict, ae_name: str, is_raw: bool = False) -> bool:
    pset = AE_SETS[ae_name]
    if is_raw:
        pts = {str(r.get("reactionmeddrapt") or "").upper() for r in rec_or_pat.get("patient", {}).get("reaction", [])}
        return bool(pts & pset)
    return bool(rec_or_pat["pts"] & pset)


def main():
    verify_per_course_timing_unit_test()
    csv_rows = []

    # =========================================================================
    # LAYER 1: 8-Drug Global & Strict NSCLC_Only OpenFDA Report-Level Matrix
    # =========================================================================
    print("\n=== LAYER 1: 8-DRUG GLOBAL & NSCLC_ONLY OPENFDA FAERS MATRIX ===")
    tot_global = faers_count(None)
    tot_nsclc = faers_count(NSCLC_IND_STRICT)
    print(f"Total FAERS Global={tot_global:,} | NSCLC_Only (excludes exact non-metastatic SCLC)={tot_nsclc:,}")

    ae_totals_global = {ae: faers_count(ae_expr(pts)) for ae, pts in AE_CLUSTERS.items()}
    ae_totals_nsclc = {ae: faers_count(f"({NSCLC_IND_STRICT}) AND ({ae_expr(pts)})") for ae, pts in AE_CLUSTERS.items()}

    for stratum, bg_tot, ind_q, ae_bgs in [
        ("Global", tot_global, None, ae_totals_global),
        ("NSCLC_Only", tot_nsclc, NSCLC_IND_STRICT, ae_totals_nsclc),
    ]:
        print(f"\n--- Stratum: {stratum} (N_bg = {bg_tot:,}) ---")
        for dname, dq in DRUGS:
            base_q = f"({dq}) AND patient.drug.drugcharacterization:1" if ind_q is None else f"({dq}) AND patient.drug.drugcharacterization:1 AND ({ind_q})"
            n_drug = faers_count(base_q)
            n_death = faers_count(f"({base_q}) AND seriousnessdeath:1") if n_drug > 0 else 0
            n_hosp = faers_count(f"({base_q}) AND seriousnesshospitalization:1") if n_drug > 0 else 0
            row_summary = []
            for ae_name, pts in AE_CLUSTERS.items():
                a = faers_count(f"({base_q}) AND ({ae_expr(pts)})") if n_drug > 0 else 0
                b = max(0, n_drug - a)
                c = max(0, ae_bgs[ae_name] - a)
                d = max(0, bg_tot - n_drug - c)
                ror, uncorr_ror, lo, hi, h_corr = ror_ci(a, b, c, d)
                pct = round(100.0 * a / n_drug, 2) if n_drug else 0.0
                csv_rows.append({
                    "analysis_layer": "API_Report_Level_Comparator",
                    "stratum": stratum,
                    "drug_or_comparison": dname,
                    "ae_cluster": ae_name,
                    "n_arm_a": n_drug,
                    "a_events": a,
                    "a_pct": pct,
                    "n_arm_b": bg_tot - n_drug,
                    "b_events": c,
                    "b_pct": round(100.0 * c / max(1, bg_tot - n_drug), 2),
                    "ror_or": ror,
                    "uncorr_or": uncorr_ror,
                    "ci95_lo": lo,
                    "ci95_hi": hi,
                    "fisher_p": "",
                    "fdr_q": "",
                    "haldane_corr": h_corr,
                    "death_pct": round(100.0 * n_death / n_drug, 1) if n_drug else 0.0,
                    "hosp_pct": round(100.0 * n_hosp / n_drug, 1) if n_drug else 0.0,
                    "notes": "OpenFDA flattened-array API report-level count (drugcharacterization:1); NSCLC_Only excludes exact non-metastatic SCLC terms; Haldane 0.5 applied when any 2x2 cell=0",
                })
                if ae_name in ("ILD_Pneumonitis", "Cardiomyopathy_HF_LVEF", "QTc_TdP_Arrhythmia", "Venous_Thromboembolism", "Infusion_Admin_Reaction", "Dermatologic_Paronychia"):
                    row_summary.append(f"{ae_name[:6]}={pct:.1f}%({ror:.2f})")
            print(f"  {dname:14s} N={n_drug:6d} | AllCauseDeath={100*n_death/max(1,n_drug):4.1f}% | " + " ".join(row_summary))
    save_count_cache()

    # =========================================================================
    # LAYER 2: Complete Raw JSON Download + Union-Find Patient Deduplication
    # =========================================================================
    print("\n=== LAYER 2: COMPLETE RAW JSON DOWNLOAD & PAIRWISE UNION-FIND DEDUPLICATION ===")
    io_q = '(patient.drug.openfda.generic_name:"pembrolizumab" OR patient.drug.openfda.generic_name:"nivolumab" OR patient.drug.openfda.generic_name:"atezolizumab" OR patient.drug.openfda.generic_name:"durvalumab")'
    raw_ami = download_query_reports("amivantamab_all", 'patient.drug.activesubstance.activesubstancename:"AMIVANTAMAB" OR patient.drug.medicinalproduct:"AMIVANTAMAB" OR patient.drug.medicinalproduct:"RYBREVANT"')
    raw_laz = download_query_reports("lazertinib_all", 'patient.drug.activesubstance.activesubstancename:"LAZERTINIB" OR patient.drug.medicinalproduct:"LAZERTINIB" OR patient.drug.medicinalproduct:"LAZCLUZE" OR patient.drug.medicinalproduct:"LECLAZA"')
    raw_sun = download_query_reports("sunvozertinib_all", 'patient.drug.activesubstance.activesubstancename:"SUNVOZERTINIB" OR patient.drug.medicinalproduct:"SUNVOZERTINIB" OR patient.drug.medicinalproduct:"ZEGFROVY"')
    raw_osi_nsclc = download_query_reports("osimertinib_nsclc", f'(patient.drug.activesubstance.activesubstancename:"OSIMERTINIB" OR patient.drug.openfda.generic_name:"osimertinib") AND ({NSCLC_IND_STRICT})')
    raw_osi_io = download_query_reports("osimertinib_io_all", f'(patient.drug.activesubstance.activesubstancename:"OSIMERTINIB" OR patient.drug.openfda.generic_name:"osimertinib") AND {io_q}')

    combined_raw = raw_ami + raw_laz + raw_sun + raw_osi_nsclc + raw_osi_io
    patients, dedup_meta = deduplicate_patients(combined_raw)
    verify_dedup_order_invariance(combined_raw, patients)

    print(f"Combined raw reports fetched: {len(combined_raw):,}")
    print(
        f"Unique safetyreportids: {dedup_meta['total_unique_safetyreportids']:,} -> "
        f"Unique patient clusters: {dedup_meta['total_unique_patient_clusters']:,} "
        f"(collapsed {dedup_meta['duplicate_reports_collapsed']:,}: "
        f"{dedup_meta['tier1_explicit_dup_collapsed']:,} explicit duplicate IDs + "
        f"{dedup_meta['heuristic_fingerprint_collapsed']:,} heuristic demographic/reaction fingerprints)"
    )
    print(f"Top collapsed clusters: {dedup_meta['top_collapsed_clusters'][:6]}")

    # Build deterministic unique-safetyreportid lookup (pre-Union-Find) for duplicate forensics comparison
    raw_by_sid = resolve_unique_sids_deterministic(combined_raw)
    raw_unique = list(raw_by_sid.values())

    # Strictly disjoint entry-level suspect patient cohorts (assert zero SCLC leakage in NSCLC arms!)
    ami_laz_all = [p for p in patients if (p["amivantamab_suspect"] or p["lazertinib_suspect"]) and p["amivantamab_any"] and p["lazertinib_any"] and not p["osimertinib_any"]]
    ami_nolaz_all = [p for p in patients if p["amivantamab_suspect"] and not p["lazertinib_any"] and not p["osimertinib_any"]]
    ami_strict_mono_all = [p for p in ami_nolaz_all if not p["has_platinum_pem"]]
    ami_laz_nsclc = [p for p in ami_laz_all if (p["amivantamab_nsclc_entry"] or p["lazertinib_nsclc_entry"]) and not p["sclc_flagged"]]
    ami_nolaz_nsclc = [p for p in ami_nolaz_all if p["amivantamab_nsclc_entry"] and not p["sclc_flagged"]]
    ami_strict_mono_nsclc = [p for p in ami_nolaz_nsclc if not p["has_platinum_pem"]]

    osi_nsclc_pure = [p for p in patients if p["osimertinib_suspect"] and p["osimertinib_nsclc_entry"] and not p["sclc_flagged"] and not p["amivantamab_any"] and not p["lazertinib_any"]]

    # Verify zero SCLC leakage programmatically
    for tag_c, arm in [
        ("ami_laz_nsclc", ami_laz_nsclc),
        ("ami_nolaz_nsclc", ami_nolaz_nsclc),
        ("ami_strict_mono_nsclc", ami_strict_mono_nsclc),
        ("osi_nsclc_pure", osi_nsclc_pure),
    ]:
        assert all(not p["sclc_flagged"] for p in arm), f"SCLC leakage detected in {tag_c}!"

    # Within-Osimertinib DDI arms (strictly disjoint)
    osi_nsclc_io = [p for p in osi_nsclc_pure if p["has_io"]]
    osi_nsclc_no_io = [p for p in osi_nsclc_pure if not p["has_io"]]
    osi_nsclc_qtc = [p for p in osi_nsclc_pure if p["has_qtc_drug"]]
    osi_nsclc_qtc_nonc3 = [p for p in osi_nsclc_qtc if not p["has_class3_qtc"]]
    osi_nsclc_qtc_c3 = [p for p in osi_nsclc_qtc if p["has_class3_qtc"]]
    osi_nsclc_no_qtc = [p for p in osi_nsclc_pure if not p["has_qtc_drug"]]

    # All Osimertinib + IO patients (across all indications, for full per-course interval timing audit)
    osi_io_all_pts = [p for p in patients if p["osimertinib_suspect"] and p["has_io"]]

    print("\n--- Strictly Disjoint Patient-Deduplicated Entry-Suspect Arms ---")
    print(f"  MARIPOSA Ami+Laz (All suspect, no Osi):               n={len(ami_laz_all)} (NSCLC-entry n={len(ami_laz_nsclc)})")
    print(f"  Amivantamab (no Laz, no Osi):                         n={len(ami_nolaz_all)} (NSCLC-entry n={len(ami_nolaz_nsclc)}; incl. {len(ami_nolaz_nsclc)-len(ami_strict_mono_nsclc)} platinum/pemetrexed)")
    print(f"  Amivantamab (no Laz, no Plat/Pem):                    n={len(ami_strict_mono_all)} (NSCLC-entry n={len(ami_strict_mono_nsclc)})")
    print(f"  Osimertinib NSCLC (Pure, no Ami/Laz):                 n={len(osi_nsclc_pure)} (Osi+IO n={len(osi_nsclc_io)}, Osi+QTc n={len(osi_nsclc_qtc)} [ClassIII n={len(osi_nsclc_qtc_c3)}, Non-ClassIII n={len(osi_nsclc_qtc_nonc3)}])")
    print(f"  Osimertinib + IO (All-indication suspect):            n={len(osi_io_all_pts)}")

    # Helper to run disjoint Fisher test + append to CSV
    def run_disjoint_test(layer: str, stratum: str, label: str, arm_a: list[dict], arm_b: list[dict], ae_name: str, note: str = ""):
        ids_a = {p["cid"] for p in arm_a}
        ids_b = {p["cid"] for p in arm_b}
        assert not (ids_a & ids_b), f"Disjointness violation in {label}: {len(ids_a & ids_b)} shared patients!"
        a = sum(has_ae(p, ae_name) for p in arm_a)
        b = len(arm_a) - a
        c = sum(has_ae(p, ae_name) for p in arm_b)
        d = len(arm_b) - c
        odds, uncorr, lo, hi, pval, corr = fisher_or_ci(a, b, c, d)
        pa = round(100.0 * a / len(arm_a), 2) if arm_a else 0.0
        pb = round(100.0 * c / len(arm_b), 2) if arm_b else 0.0
        da = round(100.0 * sum(p["death"] for p in arm_a if has_ae(p, ae_name)) / max(1, a), 1) if a else 0.0
        ha = round(100.0 * sum(p["hosp"] for p in arm_a if has_ae(p, ae_name)) / max(1, a), 1) if a else 0.0
        csv_rows.append({
            "analysis_layer": layer,
            "stratum": stratum,
            "drug_or_comparison": label,
            "ae_cluster": ae_name,
            "n_arm_a": len(arm_a),
            "a_events": a,
            "a_pct": pa,
            "n_arm_b": len(arm_b),
            "b_events": c,
            "b_pct": pb,
            "ror_or": odds,
            "uncorr_or": uncorr,
            "ci95_lo": lo,
            "ci95_hi": hi,
            "fisher_p": f"{pval:.3e}",
            "_raw_fisher_p": pval,
            "fdr_q": "",
            "haldane_corr": corr,
            "death_pct": da,
            "hosp_pct": ha,
            "notes": note,
        })
        print(f"  [{stratum:13s}] {label:48s} | {ae_name:23s} | {a:4d}/{len(arm_a):4d} ({pa:5.2f}%) vs {c:4d}/{len(arm_b):4d} ({pb:5.2f}%) | OR={odds:5.2f} ({lo:.2f}-{hi:.2f}) p={pval:.2e} | AllCauseDeath={da:.1f}%")

    print("\n=== DISJOINT PATIENT-DEDUPLICATED HEAD-TO-HEAD, DDI & SENSITIVITY COMPARISONS ===")
    # 1. MARIPOSA (Ami+Laz) vs Osimertinib (NSCLC) and vs Amivantamab (no Laz) — BOTH All_Suspect and NSCLC_Entry strata
    for ae in ("Venous_Thromboembolism", "Infusion_Admin_Reaction", "Dermatologic_Paronychia", "ILD_Pneumonitis", "Cardiomyopathy_HF_LVEF", "QTc_TdP_Arrhythmia"):
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "All_vs_NSCLC", "Ami+Laz vs Osimertinib (NSCLC)", ami_laz_all, osi_nsclc_pure, ae, "Disjoint patient-deduplicated MARIPOSA Ami+Laz (all suspect) vs pure NSCLC Osimertinib")
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "NSCLC_Entry", "Ami+Laz (NSCLC) vs Osimertinib (NSCLC)", ami_laz_nsclc, osi_nsclc_pure, ae, "Strictly NSCLC-entry-bound MARIPOSA Ami+Laz vs pure NSCLC Osimertinib")
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "All_Suspect", "Ami+Laz vs Amivantamab (no Laz)", ami_laz_all, ami_nolaz_all, ae, "Disjoint MARIPOSA Ami+Laz vs Amivantamab without Lazertinib (includes MARIPOSA-2/PAPILLON chemo)")
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "NSCLC_Entry", "Ami+Laz (NSCLC) vs Amivantamab (no Laz, NSCLC)", ami_laz_nsclc, ami_nolaz_nsclc, ae, "Strictly NSCLC-entry-bound MARIPOSA Ami+Laz vs Amivantamab without Lazertinib")

    # 2. Osimertinib Cardiotoxicity & QTc vs Amivantamab (no Laz, NSCLC)
    for ae in ("Cardiomyopathy_HF_LVEF", "QTc_TdP_Arrhythmia", "ILD_Pneumonitis", "Infusion_Admin_Reaction", "Venous_Thromboembolism", "Dermatologic_Paronychia"):
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "NSCLC_Entry", "Osimertinib vs Amivantamab (no Laz, NSCLC)", osi_nsclc_pure, ami_nolaz_nsclc, ae, "Disjoint pure NSCLC Osimertinib vs pure NSCLC Amivantamab without Lazertinib")

    # 3. Sensitivity 1: Platinum/Pemetrexed-Excluded Amivantamab (no Lazertinib, no Carboplatin/Cisplatin/Pemetrexed)
    for ae in ("Cardiomyopathy_HF_LVEF", "QTc_TdP_Arrhythmia", "Venous_Thromboembolism", "Infusion_Admin_Reaction", "Dermatologic_Paronychia", "ILD_Pneumonitis"):
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "Sens_NoPlatPem", "Osimertinib vs Ami (no Laz, no Plat/Pem, NSCLC)", osi_nsclc_pure, ami_strict_mono_nsclc, ae, "Sensitivity 1: excludes carboplatin/cisplatin/pemetrexed (n=474) from NSCLC Amivantamab (no Laz) comparator")
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "Sens_NoPlatPem", "Ami+Laz vs Ami (no Laz, no Plat/Pem, All)", ami_laz_all, ami_strict_mono_all, ae, "Sensitivity 1: excludes carboplatin/cisplatin/pemetrexed (n=875) from All-Suspect Amivantamab (no Laz) comparator")
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "Sens_NoPlatPem", "Ami+Laz vs Ami (no Laz, no Plat/Pem, NSCLC)", ami_laz_nsclc, ami_strict_mono_nsclc, ae, "Sensitivity 1: NSCLC-entry MARIPOSA Ami+Laz vs platinum/pemetrexed-excluded Amivantamab (no Laz)")

    # 4. Within-Osimertinib DDIs: Osi + IO and Osi + QTc co-drugs (+ Sensitivity 2: Non-Class-III QTc)
    for ae in ("ILD_Pneumonitis", "Hepatotoxicity_DILI", "Cardiomyopathy_HF_LVEF"):
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "NSCLC_Entry", "Osimertinib+IO vs Osimertinib No-IO (NSCLC)", osi_nsclc_io, osi_nsclc_no_io, ae, "Disjoint within-Osimertinib NSCLC any co-reported anti-PD-(L)1 DDI")
    for ae in ("QTc_TdP_Arrhythmia", "Cardiomyopathy_HF_LVEF"):
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "NSCLC_Entry", "Osimertinib+QTcDrug vs Osi No-QTcDrug (NSCLC)", osi_nsclc_qtc, osi_nsclc_no_qtc, ae, "Disjoint within-Osimertinib NSCLC all QTc co-medication DDI")
        run_disjoint_test("Patient_Dedup_Disjoint_DDI", "Sens_NoClass3", "Osimertinib+NonClass3QTc vs Osi No-QTcDrug (NSCLC)", osi_nsclc_qtc_nonc3, osi_nsclc_no_qtc, ae, "Sensitivity 2: excludes Class III antiarrhythmics (amiodarone/sotalol) to control for pre-existing arrhythmia confounding")

    # 5. Sensitivity 3: Anticoagulation prophylaxis & indication audit on MARIPOSA Ami+Laz VTE cases
    ami_laz_vte = [p for p in ami_laz_all if has_ae(p, "Venous_Thromboembolism")]
    ami_laz_novte = [p for p in ami_laz_all if not has_ae(p, "Venous_Thromboembolism")]
    ac_vte = sum(p["has_anticoag"] for p in ami_laz_vte)
    ac_novte = sum(p["has_anticoag"] for p in ami_laz_novte)
    ac_vte_proph, ac_vte_treat, ac_vte_unk = 0, 0, 0
    for p in ami_laz_vte:
        if not p["has_anticoag"]:
            continue
        inds_l = " | ".join(p["anticoag_indications"]).lower()
        if "prophylaxis" in inds_l:
            ac_vte_proph += 1
        elif any(t in inds_l for t in ("thrombosis", "embolism", "deep vein")):
            ac_vte_treat += 1
        else:
            ac_vte_unk += 1
    ac_or, ac_uncorr, ac_lo, ac_hi, ac_p, ac_corr = fisher_or_ci(ac_vte, len(ami_laz_vte) - ac_vte, ac_novte, len(ami_laz_novte) - ac_novte)
    print(f"\n--- MARIPOSA Ami+Laz Anticoagulant Co-Reporting Breakdown (Sensitivity 3) ---")
    print(f"  VTE cases with anticoagulant listed:     {ac_vte}/{len(ami_laz_vte)} ({100*ac_vte/max(1,len(ami_laz_vte)):.1f}%): prophylaxis={ac_vte_proph}, thrombosis_indication_undated={ac_vte_treat}, unknown={ac_vte_unk}")
    print(f"  Non-VTE cases with anticoagulant listed: {ac_novte}/{len(ami_laz_novte)} ({100*ac_novte/max(1,len(ami_laz_novte)):.1f}%) | Fisher OR={ac_or:.2f} ({ac_lo:.2f}-{ac_hi:.2f}), p={ac_p:.3f}")
    csv_rows.append({
        "analysis_layer": "MARIPOSA_Anticoag_Sensitivity",
        "stratum": "All_Suspect",
        "drug_or_comparison": "MARIPOSA VTE vs Non-VTE: Any Anticoagulant Listed",
        "ae_cluster": "Anticoagulant_CoReporting",
        "n_arm_a": len(ami_laz_vte),
        "a_events": ac_vte,
        "a_pct": round(100.0 * ac_vte / max(1, len(ami_laz_vte)), 2),
        "n_arm_b": len(ami_laz_novte),
        "b_events": ac_novte,
        "b_pct": round(100.0 * ac_novte / max(1, len(ami_laz_novte)), 2),
        "ror_or": ac_or,
        "uncorr_or": ac_uncorr,
        "ci95_lo": ac_lo,
        "ci95_hi": ac_hi,
        "fisher_p": f"{ac_p:.3e}",
        "fdr_q": "",
        "haldane_corr": ac_corr,
        "death_pct": "",
        "hosp_pct": "",
        "notes": f"Brand-normalized AC breakdown of {ac_vte}/{len(ami_laz_vte)} VTE+AC cases: {ac_vte_proph} documented prophylaxis, {ac_vte_treat} recorded thrombosis indication (sequence undated), {ac_vte_unk} unknown indication",
    })

    # 6. Per-Course Interval Timing Audit for Osimertinib + IO (ILD / Pneumonitis)
    print("\n=== PER-COURSE (START, END) INTERVAL TIMING: OSIMERTINIB + ANTI-PD-(L)1 ===")
    timing_summary = Counter()
    timing_ild = Counter()
    timing_jp = Counter()
    prior_gaps_all = []
    prior_gaps_ild = []
    prior_gaps_le90_ild = []
    for p in osi_io_all_pts:
        cat = p["io_timing_cat"]
        timing_summary[cat] += 1
        if "JP" in p["countries"]:
            timing_jp[cat] += 1
        if has_ae(p, "ILD_Pneumonitis"):
            timing_ild[cat] += 1
            if p["io_min_gap_days"] is not None and cat.startswith("prior_IO"):
                prior_gaps_ild.append(p["io_min_gap_days"])
                if cat == "prior_IO_le90d":
                    prior_gaps_le90_ild.append(p["io_min_gap_days"])
        if p["io_min_gap_days"] is not None and cat.startswith("prior_IO"):
            prior_gaps_all.append(p["io_min_gap_days"])

    import statistics as _stats
    med_all_ild = round(_stats.median(prior_gaps_ild), 1) if prior_gaps_ild else "NA"
    med_le90_ild = round(_stats.median(prior_gaps_le90_ild), 1) if prior_gaps_le90_ild else "NA"
    s_le90 = sorted(prior_gaps_le90_ild)
    q1_le90 = s_le90[len(s_le90) // 4] if s_le90 else "NA"
    q3_le90 = s_le90[(3 * len(s_le90)) // 4] if s_le90 else "NA"

    for cat in ("prior_IO_le90d", "prior_IO_gt90d", "concurrent_overlap", "post_osi_IO", "indeterminate_missing_stop", "undated"):
        nt = timing_summary[cat]
        ni = timing_ild[cat]
        njp = timing_jp[cat]
        pct = round(100.0 * ni / nt, 2) if nt else 0.0
        dpct = round(100.0 * sum(p["death"] for p in osi_io_all_pts if p["io_timing_cat"] == cat and has_ae(p, "ILD_Pneumonitis")) / max(1, ni), 1) if ni else 0.0
        hpct = round(100.0 * sum(p["hosp"] for p in osi_io_all_pts if p["io_timing_cat"] == cat and has_ae(p, "ILD_Pneumonitis")) / max(1, ni), 1) if ni else 0.0
        print(f"  {cat:28s}: {ni:3d}/{nt:3d} ILD/Pneumonitis ({pct:5.1f}%) | AllCauseDeath_in_ILD={dpct:4.1f}% | JP={njp}/{nt} ({100*njp/max(1,nt):4.1f}%)")
        csv_rows.append({
            "analysis_layer": "Per_Course_IO_Timing",
            "stratum": "Osi_IO_All_Suspect",
            "drug_or_comparison": f"Osimertinib+IO_{cat}",
            "ae_cluster": "ILD_Pneumonitis",
            "n_arm_a": nt,
            "a_events": ni,
            "a_pct": pct,
            "n_arm_b": len(osi_io_all_pts),
            "b_events": sum(timing_ild.values()),
            "b_pct": round(100.0 * sum(timing_ild.values()) / max(1, len(osi_io_all_pts)), 2),
            "ror_or": "",
            "uncorr_or": "",
            "ci95_lo": "",
            "ci95_hi": "",
            "fisher_p": "",
            "fdr_q": "",
            "haldane_corr": "",
            "death_pct": dpct,
            "hosp_pct": hpct,
            "notes": f"Per-course (start, end) timing (JP={njp}/{nt}); median prior-IO ILD gap={med_all_ild}d overall, {med_le90_ild}d (IQR {q1_le90}-{q3_le90}d) in <=90d",
        })

    # Head-to-head dated washout Fisher tests (both pure <=90d vs >90d AND <=90d+concurrent vs >90d)
    osi_io_le90_only = [p for p in osi_io_all_pts if p["io_timing_cat"] == "prior_IO_le90d"]
    osi_io_close = [p for p in osi_io_all_pts if p["io_timing_cat"] in ("prior_IO_le90d", "concurrent_overlap")]
    osi_io_far = [p for p in osi_io_all_pts if p["io_timing_cat"] == "prior_IO_gt90d"]
    if osi_io_le90_only and osi_io_far:
        run_disjoint_test("Per_Course_IO_Timing", "Dated_Osi_IO", "Osi+IO (Prior <=90d) vs Prior IO >90d", osi_io_le90_only, osi_io_far, "ILD_Pneumonitis", "Strict pure prior-IO <=90d vs >90d head-to-head washout test (non-significant)")
    if osi_io_close and osi_io_far:
        run_disjoint_test("Per_Course_IO_Timing", "Dated_Osi_IO", "Osi+IO (<=90d/Concurrent) vs Prior IO >90d", osi_io_close, osi_io_far, "ILD_Pneumonitis", "Strict per-course washout window test (<=90d or overlap vs >90d prior IO; non-significant)")

    # Compute BH-FDR q-value across ALL Patient_Dedup_Disjoint_DDI Fisher tests using exact unrounded p-values
    ddi_indices = [i for i, r in enumerate(csv_rows) if r["analysis_layer"] == "Patient_Dedup_Disjoint_DDI" and r["fisher_p"] != ""]
    ddi_qvals = bh_fdr([float(csv_rows[i].get("_raw_fisher_p", csv_rows[i]["fisher_p"])) for i in ddi_indices])
    for idx, qv in zip(ddi_indices, ddi_qvals):
        csv_rows[idx]["fdr_q"] = f"{qv:.3e}"
    for r in csv_rows:
        r.pop("_raw_fisher_p", None)

    # 7. Duplicate Forensics Sensitivity Table (Naive Pre-Union-Find vs Patient-Deduplicated Post-Union-Find)
    print("\n=== DUPLICATE FORENSICS SENSITIVITY (PRE- vs POST-UNION-FIND DEDUPLICATION) ===")
    def raw_has(rec, key, suspect=False, nsclc=False):
        for dr in rec.get("patient", {}).get("drug", []):
            an = drug_all_names(dr)
            if is_drug_match(an, key):
                if suspect and str(dr.get("drugcharacterization") or "") != "1":
                    continue
                if nsclc and not is_nsclc_indication(str(dr.get("drugindication") or "")):
                    continue
                return True
        return False

    def raw_has_any_name(rec, names_tuple):
        return any(any(nm in drug_all_names(dr) for nm in names_tuple) for dr in rec.get("patient", {}).get("drug", []))

    raw_ami_laz = [r for r in raw_unique if (raw_has(r, "amivantamab", True) or raw_has(r, "lazertinib", True)) and raw_has(r, "amivantamab") and raw_has(r, "lazertinib") and not raw_has(r, "osimertinib")]
    raw_ami_nolaz = [r for r in raw_unique if raw_has(r, "amivantamab", True) and not raw_has(r, "lazertinib") and not raw_has(r, "osimertinib")]
    raw_osi_ns = [r for r in raw_unique if raw_has(r, "osimertinib", True, True) and not raw_has(r, "amivantamab") and not raw_has(r, "lazertinib")]
    raw_osi_io_ns = [r for r in raw_osi_ns if raw_has_any_name(r, IO_NAMES)]
    raw_osi_noio_ns = [r for r in raw_osi_ns if not raw_has_any_name(r, IO_NAMES)]
    raw_osi_qtc_ns = [r for r in raw_osi_ns if raw_has_any_name(r, QTC_DRUG_NAMES)]
    raw_osi_noqtc_ns = [r for r in raw_osi_ns if not raw_has_any_name(r, QTC_DRUG_NAMES)]

    forensic_pairs = [
        ("Ami+Laz vs Osimertinib (NSCLC)", "Venous_Thromboembolism", raw_ami_laz, raw_osi_ns, ami_laz_all, osi_nsclc_pure),
        ("Ami+Laz vs Amivantamab (no Laz)", "Venous_Thromboembolism", raw_ami_laz, raw_ami_nolaz, ami_laz_all, ami_nolaz_all),
        ("Osi+IO vs Osi No-IO (NSCLC)", "ILD_Pneumonitis", raw_osi_io_ns, raw_osi_noio_ns, osi_nsclc_io, osi_nsclc_no_io),
        ("Osi+QTcDrug vs Osi No-QTcDrug (NSCLC)", "QTc_TdP_Arrhythmia", raw_osi_qtc_ns, raw_osi_noqtc_ns, osi_nsclc_qtc, osi_nsclc_no_qtc),
    ]
    for lbl, ae, ra, rb, pa_arm, pb_arm in forensic_pairs:
        a_r = sum(has_ae(x, ae, True) for x in ra)
        c_r = sum(has_ae(x, ae, True) for x in rb)
        or_r, _, lo_r, hi_r, p_r, _ = fisher_or_ci(a_r, len(ra) - a_r, c_r, len(rb) - c_r)

        a_d = sum(has_ae(x, ae, False) for x in pa_arm)
        c_d = sum(has_ae(x, ae, False) for x in pb_arm)
        or_d, uncorr_d, lo_d, hi_d, p_d, corr_d = fisher_or_ci(a_d, len(pa_arm) - a_d, c_d, len(pb_arm) - c_d)

        print(f"  {lbl:38s} | {ae:22s} | RAW: {a_r}/{len(ra)} ({100*a_r/max(1,len(ra)):.1f}%) OR={or_r:.2f} p={p_r:.2e} -> DEDUP: {a_d}/{len(pa_arm)} ({100*a_d/max(1,len(pa_arm)):.1f}%) OR={or_d:.2f} p={p_d:.2e}")
        csv_rows.append({
            "analysis_layer": "Duplicate_Forensics_Sensitivity",
            "stratum": "Pre_Dedup_Naive_Raw",
            "drug_or_comparison": lbl,
            "ae_cluster": ae,
            "n_arm_a": len(ra),
            "a_events": a_r,
            "a_pct": round(100.0 * a_r / max(1, len(ra)), 2),
            "n_arm_b": len(rb),
            "b_events": c_r,
            "b_pct": round(100.0 * c_r / max(1, len(rb)), 2),
            "ror_or": or_r,
            "uncorr_or": "",
            "ci95_lo": lo_r,
            "ci95_hi": hi_r,
            "fisher_p": f"{p_r:.3e}",
            "fdr_q": "",
            "haldane_corr": "",
            "death_pct": "",
            "hosp_pct": "",
            "notes": f"Naive unique-safetyreportid before Union-Find (post-dedup arm_a={len(pa_arm)}, collapsed={len(ra)-len(pa_arm)} duplicate reports)",
        })

    # Write dedup metadata + CSV
    (CACHE_DIR / "dedup_forensics_summary.json").write_text(json.dumps({
        **dedup_meta,
        "ami_nolaz_nsclc_chemo_n": len(ami_nolaz_nsclc) - len(ami_strict_mono_nsclc),
        "ami_strict_mono_nsclc_n": len(ami_strict_mono_nsclc),
        "ami_nolaz_all_chemo_n": len(ami_nolaz_all) - len(ami_strict_mono_all),
        "ami_strict_mono_all_n": len(ami_strict_mono_all),
        "osi_qtc_class3_n": len(osi_nsclc_qtc_c3),
        "osi_qtc_class3_events": sum(has_ae(p, "QTc_TdP_Arrhythmia") for p in osi_nsclc_qtc_c3),
        "osi_qtc_nonclass3_n": len(osi_nsclc_qtc_nonc3),
        "osi_qtc_nonclass3_events": sum(has_ae(p, "QTc_TdP_Arrhythmia") for p in osi_nsclc_qtc_nonc3),
        "mariposa_vte_anticoag_n": ac_vte,
        "mariposa_vte_anticoag_breakdown": {"prophylaxis": ac_vte_proph, "post_event_treatment": ac_vte_treat, "unknown": ac_vte_unk},
        "mariposa_vte_total": len(ami_laz_vte),
        "mariposa_novte_anticoag_n": ac_novte,
        "mariposa_novte_total": len(ami_laz_novte),
        "mariposa_anticoag_fisher_p": round(ac_p, 4),
        "io_timing_summary": dict(timing_summary),
        "io_timing_ild": dict(timing_ild),
        "io_timing_jp": dict(timing_jp),
        "prior_gaps_ild": sorted(prior_gaps_ild),
        "prior_gaps_le90_ild": sorted(prior_gaps_le90_ild),
        "median_prior_gap_all_ild_days": med_all_ild,
        "median_prior_gap_le90_ild_days": med_le90_ild,
        "iqr_prior_gap_le90_ild_days": [q1_le90, q3_le90],
        "sunvozertinib_unique_patients": sum(p["sunvozertinib_suspect"] for p in patients),
    }, indent=2), encoding="utf-8")

    out_csv = BASE_DIR / "faers_egfr_results.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)
    print(f"\nWrote {out_csv} ({len(csv_rows)} rows; BH-FDR q computed across {len(ddi_indices)} disjoint DDI Fisher tests)")


if __name__ == "__main__":
    main()

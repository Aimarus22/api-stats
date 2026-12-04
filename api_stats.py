#!/usr/bin/env python3
"""
Reproducible Descriptive Statistics & Spatial Coverage Script (Termux / Android)
================================================================================
Dataset: Historical distribution of managed honeybee colonies (Apis mellifera)
         in 18th-century Spain: A standardized dataset (Catastro de Ensenada)
Author:  Aimar Rollán-González (ORCID: https://orcid.org/0009-0005-2969-1006)
License: CC BY 4.0 (data) / MIT (code)

Zero-dependency edition:
    Uses ONLY the Python 3 Standard Library (no pandas, numpy, geopandas,
    shapely, or requests required). Designed to run smoothly on Android via
    Termux (`pkg install python`) with minimal RAM and storage footprint.

Exact statistical parity with R and desktop Python:
    - Sample standard deviation (ddof = 1, equivalent to R `sd()`).
    - Linear-interpolated quartiles (equivalent to R `quantile(..., type = 7)`
      and pandas/numpy default linear interpolation).
    - Exact planar polygon area in km² from Eurostat GISCO EPSG:3035
      equal-area coordinates using the Shoelace formula (with interior holes
      subtracted), matching `sf::st_area()` and `geopandas.GeoSeries.area`.

Online Spatial Data Source (for area in km²):
    Eurostat (GISCO) — Local Administrative Units (LAU), 1:1M, 2024, EPSG:3035
    (ETRS89 / LAEA Europe equal-area projection):
    - Catalog:  https://ec.europa.eu/eurostat/web/gisco/geodata/statistical-units/local-administrative-units
    - Endpoint: https://gisco-services.ec.europa.eu/distribution/v2/lau/geojson/LAU_RG_01M_2024_3035.geojson

# Change the name if the version is different 

Usage in Termux:
    python generate_readme_stats_termux.py --csv ROLLAN_Api_Baseline_v5-1.csv
    python generate_readme_stats_termux.py --csv ROLLAN_Api_Baseline_v5-1.csv --skip-spatial
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
import ssl
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

# -----------------------------------------------------------------------------
# Configuration & Constants
# -----------------------------------------------------------------------------
GISCO_LAU_URL = (
    "https://gisco-services.ec.europa.eu/distribution/v2/lau/geojson/"
    "LAU_RG_01M_2024_3035.geojson"
)
GISCO_CACHE_FILE = Path("cache/LAU_RG_01M_2024_3035_ES.json")
GISCO_FULL_CACHE_FILE = Path("cache/LAU_RG_01M_2024_3035.geojson")

# Non-peninsular Spanish INE/GISCO province prefixes (Balearic Islands,
# Canary Islands, Ceuta, Melilla)
NON_PENINSULAR_PREFIXES = ("ES_07", "ES_35", "ES_38", "ES_51", "ES_52")

ID_PATTERN = re.compile(r"^ID\d{5}$")
LAU_PATTERN = re.compile(r"^ES_\d{5}(;ES_\d{5})*$")

# Future-proof mapping from current_province to Autonomous Community (CCAA)
PROVINCE_TO_CCAA: Dict[str, str] = {
    # Extremadura
    "Cáceres": "Extremadura",
    "Badajoz": "Extremadura",
    # Andalucía
    "Huelva": "Andalucía",
    "Sevilla": "Andalucía",
    "Cádiz": "Andalucía",
    "Córdoba": "Andalucía",
    "Jaén": "Andalucía",
    "Málaga": "Andalucía",
    "Granada": "Andalucía",
    "Almería": "Andalucía",
    # Región de Murcia
    "Murcia": "Región de Murcia",
    # Castilla-La Mancha
    "Albacete": "Castilla-La Mancha",
    "Ciudad Real": "Castilla-La Mancha",
    "Toledo": "Castilla-La Mancha",
    "Cuenca": "Castilla-La Mancha",
    "Guadalajara": "Castilla-La Mancha",
    # Comunitat Valenciana (enclaves castellanos)
    "Alicante": "Comunitat Valenciana",
    "Valencia": "Comunitat Valenciana",
    "Castellón": "Comunitat Valenciana",
    # Comunidad de Madrid
    "Madrid": "Comunidad de Madrid",
    # Castilla y León
    "Ávila": "Castilla y León",
    "Burgos": "Castilla y León",
    "León": "Castilla y León",
    "Palencia": "Castilla y León",
    "Salamanca": "Castilla y León",
    "Segovia": "Castilla y León",
    "Soria": "Castilla y León",
    "Valladolid": "Castilla y León",
    "Zamora": "Castilla y León",
    # Galicia, Asturias, Cantabria, La Rioja
    "A Coruña": "Galicia",
    "Lugo": "Galicia",
    "Ourense": "Galicia",
    "Pontevedra": "Galicia",
    "Asturias": "Principado de Asturias",
    "Cantabria": "Cantabria",
    "La Rioja": "La Rioja",
}

ANDALUCIA_OCCIDENTAL = {"Huelva", "Sevilla", "Cádiz", "Córdoba"}
ANDALUCIA_ORIENTAL = {"Jaén", "Málaga", "Granada", "Almería"}


# -----------------------------------------------------------------------------
# Pure-Python Statistics Helpers (Exact R type=7 & ddof=1 Parity)
# -----------------------------------------------------------------------------
def quantile_type7(sorted_vals: Sequence[float], prob: float) -> float:
    """
    Compute quantile with linear interpolation identical to R's default
    quantile(..., type = 7) and pandas/numpy default interpolation='linear'.
    """
    n = len(sorted_vals)
    if n == 0:
        return math.nan
    if n == 1:
        return float(sorted_vals[0])
    h = (n - 1) * prob
    lo = math.floor(h)
    hi = math.ceil(h)
    if lo == hi:
        return float(sorted_vals[lo])
    return float(sorted_vals[lo] + (h - lo) * (sorted_vals[hi] - sorted_vals[lo]))


def sample_std(vals: Sequence[float], mean_val: float) -> float:
    """Compute sample standard deviation (ddof = 1)."""
    n = len(vals)
    if n < 2:
        return math.nan
    ss = sum((x - mean_val) ** 2 for x in vals)
    return math.sqrt(ss / (n - 1))


def split_laus(lau_field: str) -> List[str]:
    """Split a semicolon-separated `lau_code` string into clean codes."""
    return [code.strip() for code in lau_field.split(";") if code.strip()]


# -----------------------------------------------------------------------------
# CSV Loading & Structural Validation
# -----------------------------------------------------------------------------
def parse_optional_int(raw: str) -> Optional[int]:
    raw_clean = raw.strip()
    if raw_clean == "":
        return None
    return int(raw_clean)


def load_dataset(csv_path: Path) -> List[Dict[str, Any]]:
    """Read standardized RFC 4180 UTF-8 CSV without external libraries."""
    rows: List[Dict[str, Any]] = []
    with csv_path.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        required = {
            "id",
            "lau_code",
            "current_name",
            "current_province",
            "historical_name",
            "historical_province",
            "survey_year",
            "total_hives",
            "primary_source_reference",
        }
        missing_cols = required - set(reader.fieldnames or [])
        if missing_cols:
            raise ValueError(f"Missing required CSV columns: {sorted(missing_cols)}")

        for line_num, raw in enumerate(reader, start=2):
            prov = raw["current_province"].strip()
            try:
                year_val = parse_optional_int(raw["survey_year"])
                hives_val = parse_optional_int(raw["total_hives"])
            except ValueError as exc:
                raise ValueError(
                    f"Non-integer value on CSV line {line_num}: {exc}"
                ) from exc

            rows.append(
                {
                    "id": raw["id"].strip(),
                    "lau_code": raw["lau_code"].strip(),
                    "lau_list": split_laus(raw["lau_code"]),
                    "current_name": raw["current_name"].strip(),
                    "current_province": prov,
                    "ccaa": PROVINCE_TO_CCAA.get(prov, "Otra / Sin asignar"),
                    "historical_name": raw["historical_name"].strip(),
                    "historical_province": raw["historical_province"].strip(),
                    "survey_year": year_val,
                    "total_hives": hives_val,
                    "primary_source_reference": raw["primary_source_reference"].strip(),
                }
            )
    return rows


def validate_dataset(rows: Sequence[Dict[str, Any]]) -> List[str]:
    """Run structural integrity checks matching Frictionless schema."""
    warnings: List[str] = []

    ids = [r["id"] for r in rows]
    if len(ids) != len(set(ids)):
        warnings.append("Duplicate values detected in `id`.")

    bad_ids = [rid for rid in ids if not ID_PATTERN.match(rid)]
    if bad_ids:
        warnings.append(f"{len(bad_ids)} invalid `id` format(s): {bad_ids[:5]}")

    bad_laus = [r["lau_code"] for r in rows if not LAU_PATTERN.match(r["lau_code"])]
    if bad_laus:
        warnings.append(f"{len(bad_laus)} invalid `lau_code` format(s).")

    lau_counts: Counter[str] = Counter()
    for r in rows:
        lau_counts.update(r["lau_list"])
    dup_laus = sorted(code for code, cnt in lau_counts.items() if cnt > 1)
    if dup_laus:
        warnings.append(f"Duplicate exploded `lau_code` values: {dup_laus}")

    if any(r["total_hives"] is not None and r["total_hives"] < 0 for r in rows):
        warnings.append("Negative values detected in `total_hives`.")

    if any(
        r["survey_year"] is not None and (r["survey_year"] < 1750 or r["survey_year"] > 1756)
        for r in rows
    ):
        warnings.append("`survey_year` values outside 1750–1756 detected.")

    return warnings


# -----------------------------------------------------------------------------
# Descriptive Statistics Engine
# -----------------------------------------------------------------------------
def compute_stats_block(sub: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    """Compute exact descriptive statistics block for a subset of rows."""
    n_rows = len(sub)
    unique_laus: Set[str] = set()
    for r in sub:
        unique_laus.update(r["lau_list"])
    n_lau = len(unique_laus)

    valid_vals = sorted(r["total_hives"] for r in sub if r["total_hives"] is not None)
    n_valid = len(valid_vals)
    n_zeros = sum(1 for v in valid_vals if v == 0)
    n_missing = n_rows - n_valid

    if n_valid > 0:
        total = int(sum(valid_vals))
        mean_val = total / n_valid
        sd_val = sample_std(valid_vals, mean_val)
        median_val = quantile_type7(valid_vals, 0.50)
        q1 = quantile_type7(valid_vals, 0.25)
        q3 = quantile_type7(valid_vals, 0.75)
        iqr_val = q3 - q1
        min_val: Optional[int] = int(valid_vals[0])
        max_val: Optional[int] = int(valid_vals[-1])
    else:
        total = 0
        mean_val = sd_val = median_val = iqr_val = math.nan
        min_val = max_val = None

    valid_rows = [r for r in sub if r["total_hives"] is not None]
    valid_rows.sort(key=lambda r: (-r["total_hives"], r["current_name"]))
    top5_str = "; ".join(
        f"{r['current_name']} ({r['total_hives']})" for r in valid_rows[:5]
    )

    return {
        "n_rows": n_rows,
        "n_lau": n_lau,
        "n_valid": n_valid,
        "n_zeros": n_zeros,
        "n_missing": n_missing,
        "total_hives": total,
        "mean": round(mean_val, 2) if not math.isnan(mean_val) else "",
        "sd": round(sd_val, 2) if not math.isnan(sd_val) else "",
        "median": round(median_val, 1) if not math.isnan(median_val) else "",
        "iqr": round(iqr_val, 2) if not math.isnan(iqr_val) else "",
        "min": min_val if min_val is not None else "",
        "max": max_val if max_val is not None else "",
        "top_5": top5_str,
    }


# -----------------------------------------------------------------------------
# Pure-Python Geometry Area Calculator (EPSG:3035 Equal-Area GeoJSON)
# -----------------------------------------------------------------------------
def ring_area_m2(ring: Sequence[Sequence[float]]) -> float:
    """Planar polygon ring area in m² via the Shoelace formula (EPSG:3035)."""
    n = len(ring)
    if n < 3:
        return 0.0
    total = 0.0
    x1, y1 = ring[0][0], ring[0][1]
    for i in range(1, n):
        x2, y2 = ring[i][0], ring[i][1]
        total += x1 * y2 - x2 * y1
        x1, y1 = x2, y2
    # Close ring if first and last coordinates differ
    x0, y0 = ring[0][0], ring[0][1]
    if x1 != x0 or y1 != y0:
        total += x1 * y0 - x0 * y1
    return abs(total) * 0.5


def polygon_area_m2(rings: Sequence[Sequence[Sequence[float]]]) -> float:
    """Area of a single GeoJSON Polygon (exterior ring minus interior holes)."""
    if not rings:
        return 0.0
    area = ring_area_m2(rings[0])
    for hole in rings[1:]:
        area -= ring_area_m2(hole)
    return max(area, 0.0)


def geometry_area_km2(geometry: Optional[Dict[str, Any]]) -> float:
    """Compute exact km² for a GeoJSON Polygon or MultiPolygon in EPSG:3035."""
    if not geometry:
        return 0.0
    gtype = geometry.get("type")
    coords = geometry.get("coordinates", [])
    if gtype == "Polygon":
        return polygon_area_m2(coords) / 1_000_000.0
    if gtype == "MultiPolygon":
        return sum(polygon_area_m2(poly) for poly in coords) / 1_000_000.0
    return 0.0


def download_gisco_spain_areas(
    gisco_url: str = GISCO_LAU_URL,
    es_cache_path: Path = GISCO_CACHE_FILE,
    full_geojson_path: Optional[Path] = None,
) -> Tuple[Dict[str, float], str]:
    """
    Obtain Spain LAU areas (GISCO_ID -> km²) using only the Python standard
    library.

    To save storage and RAM on Android/Termux, once the official Eurostat GISCO
    GeoJSON is downloaded and parsed, a compact Spain-only JSON cache
    (`cache/LAU_RG_01M_2024_3035_ES.json`, ~250 KB) is saved for instant
    subsequent runs.
    """
    if es_cache_path.exists():
        print(f"Using compact cached Spain LAU area table: {es_cache_path}")
        payload = json.loads(es_cache_path.read_text(encoding="utf-8"))
        return payload["areas_km2"], payload["area_method"]

    # Reuse full local GeoJSON if the user already has it in cache/
    source_bytes: Optional[bytes] = None
    if full_geojson_path and full_geojson_path.exists():
        print(f"Reading local GeoJSON: {full_geojson_path}")
        source_bytes = full_geojson_path.read_bytes()
    elif GISCO_FULL_CACHE_FILE.exists():
        print(f"Reading local GeoJSON: {GISCO_FULL_CACHE_FILE}")
        source_bytes = GISCO_FULL_CACHE_FILE.read_bytes()
    else:
        print(f"Downloading Eurostat GISCO LAU GeoJSON (compressed if supported):\n  {gisco_url}")
        req = urllib.request.Request(
            gisco_url,
            headers={
                "User-Agent": "api-stat-termux/1.0 (+https://orcid.org/0009-0005-2969-1006)",
                "Accept-Encoding": "gzip",
            },
        )
        ctx = ssl.create_default_context()
        with urllib.request.urlopen(req, timeout=240, context=ctx) as resp:
            raw_chunks: List[bytes] = []
            downloaded = 0
            while True:
                chunk = resp.read(256 * 1024)
                if not chunk:
                    break
                raw_chunks.append(chunk)
                downloaded += len(chunk)
                print(f"\r  Downloaded {downloaded / (1024 * 1024):.1f} MB...", end="", flush=True)
            print(" done.")
            raw_data = b"".join(raw_chunks)
            if resp.headers.get("Content-Encoding", "").lower() == "gzip":
                source_bytes = gzip.decompress(raw_data)
            else:
                source_bytes = raw_data

    print("Parsing Spain (CNTR_CODE == 'ES') polygons...")
    geojson = json.loads(source_bytes.decode("utf-8"))
    features = geojson.get("features", [])

    es_features = [
        feat for feat in features if feat.get("properties", {}).get("CNTR_CODE") == "ES"
    ]
    if not es_features:
        raise RuntimeError("No Spanish features (CNTR_CODE == 'ES') found in GISCO GeoJSON.")

    # Check if official AREA_KM2 attribute exists and is populated for all ES LAUs
    has_full_area_attr = all(
        feat.get("properties", {}).get("AREA_KM2") not in (None, "")
        for feat in es_features
    )

    areas_km2: Dict[str, float] = {}
    if has_full_area_attr:
        area_method = "Eurostat GISCO official AREA_KM2 attribute (fallback: EPSG:3035 Shoelace)"
        for feat in es_features:
            props = feat.get("properties", {})
            gisco_id = str(props["GISCO_ID"])
            try:
                areas_km2[gisco_id] = float(props["AREA_KM2"])
            except (TypeError, ValueError):
                areas_km2[gisco_id] = geometry_area_km2(feat.get("geometry"))
    else:
        area_method = "Exact polygon area computed in EPSG:3035 via pure-Python Shoelace"
        for feat in es_features:
            props = feat.get("properties", {})
            gisco_id = str(props["GISCO_ID"])
            areas_km2[gisco_id] = geometry_area_km2(feat.get("geometry"))

    # Save compact Spain-only cache (~250 KB) to keep Android storage clean
    es_cache_path.parent.mkdir(parents=True, exist_ok=True)
    es_cache_path.write_text(
        json.dumps(
            {
                "source_url": gisco_url,
                "area_method": area_method,
                "es_lau_count": len(areas_km2),
                "areas_km2": areas_km2,
            },
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    print(f"Saved compact Spain area cache ({len(areas_km2)} LAUs) to: {es_cache_path}")

    return areas_km2, area_method


def compute_spatial_coverage(
    rows: Sequence[Dict[str, Any]],
    areas_km2: Dict[str, float],
    area_method: str,
    gisco_url: str = GISCO_LAU_URL,
) -> Tuple[Dict[str, Any], Dict[str, float]]:
    """Compute covered km², % of Spain/Peninsular Spain, and km² per province."""
    spain_total_km2 = sum(areas_km2.values())
    spain_peninsular_km2 = sum(
        area
        for gid, area in areas_km2.items()
        if not gid.startswith(NON_PENINSULAR_PREFIXES)
    )

    covered_laus: Set[str] = set()
    prov_area_accum: Dict[str, float] = defaultdict(float)

    for r in rows:
        prov = r["current_province"]
        for gid in r["lau_list"]:
            covered_laus.add(gid)
            if gid in areas_km2:
                prov_area_accum[prov] += areas_km2[gid]

    matched_laus = [gid for gid in covered_laus if gid in areas_km2]
    unmatched_laus = sorted(gid for gid in covered_laus if gid not in areas_km2)
    covered_km2 = sum(areas_km2[gid] for gid in matched_laus)

    prov_area = {prov: round(area, 2) for prov, area in prov_area_accum.items()}

    summary: Dict[str, Any] = {
        "area_method": area_method,
        "gisco_url": gisco_url,
        "covered_laus_matched": len(matched_laus),
        "unmatched_laus_count": len(unmatched_laus),
        "unmatched_laus": unmatched_laus,
        "covered_km2": round(covered_km2, 2),
        "spain_total_km2": round(spain_total_km2, 2),
        "spain_peninsular_km2": round(spain_peninsular_km2, 2),
        "pct_spain_total": round((covered_km2 / spain_total_km2) * 100.0, 2),
        "pct_spain_peninsular": round((covered_km2 / spain_peninsular_km2) * 100.0, 2),
    }
    return summary, prov_area


# -----------------------------------------------------------------------------
# Output Formatting Helpers
# -----------------------------------------------------------------------------
def write_dict_csv(path: Path, rows: Sequence[Dict[str, Any]], fieldnames: Sequence[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def format_table(rows: Sequence[Dict[str, Any]], columns: Sequence[str]) -> str:
    """Format a neat aligned ASCII table without pandas/tabulate."""
    str_rows = [[str(r.get(col, "")) for col in columns] for r in rows]
    widths = [
        max(len(col), *(len(row[i]) for row in str_rows)) if str_rows else len(col)
        for i, col in enumerate(columns)
    ]

    def fmt_line(vals: Sequence[str]) -> str:
        parts = []
        for i, val in enumerate(vals):
            if i == 0:
                parts.append(val.ljust(widths[i]))
            else:
                parts.append(val.rjust(widths[i]))
        return "  ".join(parts)

    out = [fmt_line(columns), fmt_line(["-" * w for w in widths])]
    for row in str_rows:
        out.append(fmt_line(row))
    return "\n".join(out)


# -----------------------------------------------------------------------------
# Main Pipeline
# -----------------------------------------------------------------------------
def main() -> None:
    parser = argparse.ArgumentParser(
        description="Zero-dependency Termux/Android script to reproduce README.md statistics."
    )
    parser.add_argument(
        "--csv",
        type=Path,
        default=Path("ROLLAN_Api_Baseline_v5-1.csv"),
        help="Path to the standardized ROLLAN_Api_Baseline CSV file.",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("outputs"),
        help="Directory to write summary CSV tables and text report.",
    )
    parser.add_argument(
        "--geojson",
        type=Path,
        default=None,
        help="Optional path to a locally downloaded Eurostat GISCO GeoJSON file.",
    )
    parser.add_argument(
        "--skip-spatial",
        action="store_true",
        help="Skip downloading Eurostat GISCO boundaries for km² calculations.",
    )
    args = parser.parse_args()

    if not args.csv.exists():
        raise FileNotFoundError(f"CSV file not found: {args.csv}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    rows = load_dataset(args.csv)

    # 1. Integrity checks
    warnings = validate_dataset(rows)

    # 2. Global summary
    global_stats = compute_stats_block(rows)

    # 3. Provincial summary
    by_prov: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for r in rows:
        by_prov[r["current_province"]].append(r)

    prov_rows: List[Dict[str, Any]] = []
    for prov in sorted(by_prov):
        grp = by_prov[prov]
        entry = {"current_province": prov, "ccaa": grp[0]["ccaa"]}
        entry.update(compute_stats_block(grp))
        prov_rows.append(entry)

    # 4. Regional summary (CCAA + Andalucía Occidental/Oriental)
    by_ccaa: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for r in rows:
        by_ccaa[r["ccaa"]].append(r)

    reg_rows: List[Dict[str, Any]] = []
    for ccaa in sorted(by_ccaa):
        entry = {"region": ccaa}
        entry.update(compute_stats_block(by_ccaa[ccaa]))
        reg_rows.append(entry)

    and_occ = [r for r in rows if r["current_province"] in ANDALUCIA_OCCIDENTAL]
    if and_occ:
        entry = {"region": "Andalucía Occidental"}
        entry.update(compute_stats_block(and_occ))
        reg_rows.append(entry)

    and_ori = [r for r in rows if r["current_province"] in ANDALUCIA_ORIENTAL]
    if and_ori:
        entry = {"region": "Andalucía Oriental"}
        entry.update(compute_stats_block(and_ori))
        reg_rows.append(entry)

    # 5. Historical province & survey year distributions
    hist_counts = Counter(r["historical_province"] for r in rows).most_common()
    year_counts = sorted(
        Counter(r["survey_year"] for r in rows if r["survey_year"] is not None).items()
    )

    # 6. Spatial coverage (km²) from online Eurostat GISCO
    spatial_summary: Optional[Dict[str, Any]] = None
    if not args.skip_spatial:
        areas_km2, area_method = download_gisco_spain_areas(
            gisco_url=GISCO_LAU_URL,
            es_cache_path=GISCO_CACHE_FILE,
            full_geojson_path=args.geojson,
        )
        spatial_summary, prov_area = compute_spatial_coverage(
            rows=rows,
            areas_km2=areas_km2,
            area_method=area_method,
            gisco_url=GISCO_LAU_URL,
        )
        for entry in prov_rows:
            area = prov_area.get(entry["current_province"], 0.0)
            entry["covered_area_km2"] = area
            entry["hives_per_km2"] = round(entry["total_hives"] / area, 3) if area > 0 else ""

    # Save tabular CSV summaries
    prov_fields = [
        "current_province",
        "ccaa",
        "n_rows",
        "n_lau",
        "n_valid",
        "n_zeros",
        "n_missing",
        "total_hives",
        "mean",
        "sd",
        "median",
        "iqr",
        "min",
        "max",
        "top_5",
    ]
    if spatial_summary is not None:
        prov_fields += ["covered_area_km2", "hives_per_km2"]

    reg_fields = [
        "region",
        "n_rows",
        "n_lau",
        "n_valid",
        "n_zeros",
        "n_missing",
        "total_hives",
        "mean",
        "sd",
        "median",
        "iqr",
        "min",
        "max",
        "top_5",
    ]

    write_dict_csv(args.outdir / "summary_by_province_termux.csv", prov_rows, prov_fields)
    write_dict_csv(args.outdir / "summary_by_region_termux.csv", reg_rows, reg_fields)

    # Build human-readable report matching README.md
    lines: List[str] = [
        "=" * 78,
        f"REPRODUCIBLE README STATISTICS REPORT (Termux / Stdlib) — {args.csv.name}",
        "=" * 78,
    ]

    if warnings:
        lines.append("\n[!] SCHEMA / INTEGRITY WARNINGS:")
        for w in warnings:
            lines.append(f"  - {w}")
    else:
        lines.append(
            "\n[OK] All structural integrity checks passed (IDs, LAU codes, years, values)."
        )

    lines.append("\n--- 1. GLOBAL SUMMARY ---")
    for k in (
        "n_rows",
        "n_lau",
        "n_valid",
        "n_zeros",
        "n_missing",
        "total_hives",
        "mean",
        "sd",
        "median",
        "iqr",
        "min",
        "max",
    ):
        lines.append(f"  {k:15s}: {global_stats[k]}")
    lines.append(f"  Top 5 overall  : {global_stats['top_5']}")

    if spatial_summary is not None:
        lines.append("\n--- 2. SPATIAL COVERAGE (ONLINE EUROSTAT GISCO LAU, EPSG:3035) ---")
        lines.append(f"  Source URL             : {spatial_summary['gisco_url']}")
        lines.append(f"  Method                 : {spatial_summary['area_method']}")
        lines.append(f"  Matched LAU polygons   : {spatial_summary['covered_laus_matched']}")
        lines.append(f"  Covered area (km²)     : {spatial_summary['covered_km2']:,.2f}")
        lines.append(f"  Total Spain (km²)      : {spatial_summary['spain_total_km2']:,.2f}")
        lines.append(f"  Peninsular Spain (km²) : {spatial_summary['spain_peninsular_km2']:,.2f}")
        lines.append(f"  % Total Spain          : {spatial_summary['pct_spain_total']:.2f} %")
        lines.append(f"  % Peninsular Spain     : {spatial_summary['pct_spain_peninsular']:.2f} %")
        if spatial_summary["unmatched_laus_count"] > 0:
            lines.append(f"  [!] Unmatched LAUs     : {spatial_summary['unmatched_laus']}")

    lines.append("\n--- 3. SURVEY YEAR DISTRIBUTION ---")
    for yr, cnt in year_counts:
        lines.append(f"  {yr}: {cnt}")

    lines.append("\n--- 4. HISTORICAL PROVINCE DISTRIBUTION ---")
    for hp, cnt in hist_counts:
        lines.append(f"  {hp:18s}: {cnt}")

    lines.append("\n--- 5. SUMMARY BY REGION / CCAA ---")
    lines.append(
        format_table(
            reg_rows,
            [
                "region",
                "n_rows",
                "n_lau",
                "n_valid",
                "n_zeros",
                "n_missing",
                "total_hives",
                "mean",
                "sd",
                "median",
                "iqr",
            ],
        )
    )

    lines.append("\n--- 6. SUMMARY BY CURRENT PROVINCE ---")
    prov_display_cols = [
        "current_province",
        "n_rows",
        "n_lau",
        "n_valid",
        "n_zeros",
        "n_missing",
        "total_hives",
        "mean",
        "sd",
        "median",
        "iqr",
        "min",
        "max",
    ]
    if spatial_summary is not None:
        prov_display_cols += ["covered_area_km2", "hives_per_km2"]
    lines.append(format_table(prov_rows, prov_display_cols))

    lines.append("\n--- 7. TOP 5 MUNICIPALITIES PER PROVINCE ---")
    for entry in prov_rows:
        lines.append(f"  {entry['current_province']}: {entry['top_5']}")

    lines.append("\n--- 8. ZERO-HIVE & MISSING-DATA LISTS BY PROVINCE ---")
    for prov in sorted(by_prov):
        grp = by_prov[prov]
        zeros = [r["current_name"] for r in grp if r["total_hives"] == 0]
        miss = [r["current_name"] for r in grp if r["total_hives"] is None]
        lines.append(
            f"  {prov} — Zeros ({len(zeros)}): {', '.join(zeros) if zeros else 'Ninguno'}"
        )
        lines.append(
            f"  {prov} — Missing ({len(miss)}): {', '.join(miss) if miss else 'Ninguno'}"
        )

    report_text = "\n".join(lines)
    report_path = args.outdir / "readme_stats_report_termux.txt"
    report_path.write_text(report_text, encoding="utf-8")

    print(report_text)
    print(f"\nSaved outputs to: {args.outdir.resolve()}")


if __name__ == "__main__":
    main()
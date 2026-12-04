# api-stats

Zero-dependency Python script (`api_stats.py`) to audit and reproduce all descriptive statistics, regional/provincial summaries, and spatial coverage metrics (km²) for the dataset:

> **Historical distribution of managed honeybee colonies (*Apis mellifera*) in 18th-century Spain: A standardized dataset** (Catastro de Ensenada, 1750–1756)  
> Zenodo DOI: [https://doi.org/10.5281/zenodo.23620650](https://doi.org/10.5281/zenodo.23620650)

## Features
- **100% Python Standard Library:** No external dependencies (`pandas`, `numpy`, `geopandas`, etc. not required). Runs identically on desktop (Linux/macOS/Windows) and Android (Termux).
- **Exact statistical parity:** Sample standard deviation (`ddof=1`) and linear-interpolated quartiles (matching R `quantile(..., type = 7)`).
- **Online spatial coverage:** Fetches official Eurostat GISCO LAU boundaries (`LAU_RG_01M_2024_3035.geojson`, EPSG:3035) to compute exact covered area (km²), % of Spain / Peninsular Spain, and colony density (`hives_per_km2`), caching a compact Spain-only JSON locally.

## Usage
```bash
# Full run (statistics + online Eurostat GISCO km² calculation)
python3 api_stats.py --csv ROLLAN_Api_Baseline_v5-1.csv # Remember to change the name if the version is different

# Offline mode (statistics and integrity checks only)
python3 api_stats.py --csv ROLLAN_Api_Baseline_v5-1.csv --skip-spatial
```

Outputs are written to `outputs/` (`readme_stats_report_termux.txt`, `summary_by_province_termux.csv`, and `summary_by_region_termux.csv`).

## Author & License
- **Author:** Aimar Rollán-González ([ORCID: 0009-0005-2969-1006](https://orcid.org/0009-0005-2969-1006))
- **License:** MIT License
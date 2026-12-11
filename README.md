# Disease Outbreak Forecasting (Lassa Fever)

This project builds a reproducible weekly disease-surveillance pipeline that cleans an epidemic curve, produces a short-horizon case forecast with uncertainty, and computes a simple effective reproduction-number proxy.

## What This Project Does

- Assembles a weekly national/state Lassa fever case series (NCDC-sitrep-style structure)
- Builds a cleaned national epidemic curve and state burden summary
- Forecasts the next 8 weeks using a seasonal ARIMA (SARIMA) model with 50%/80% intervals
- Benchmarks against a seasonal-naive baseline (same week last year)
- Estimates a simple Rt proxy to indicate whether recent case growth is above/below 1

## Key Results (simulated NCDC-style series)

- Observed window: 2021-01-04 to 2025-12-22 (260 weekly points, national)
- 8-week holdout MAE: SARIMA 4.01 vs seasonal-naive 5.75 cases/week
- 8-week forward forecast: 155.2 total cases (19.4/week average), with uncertainty intervals
- Latest smoothed Rt proxy: 1.46 (illustrative; >1 suggests recent growth in this proxy)

See `outputs/metrics_summary.json` and `outputs/evaluation_summary.md`.

## Data Source / Reproducibility

- **Intended real source:** Nigeria Centre for Disease Control (NCDC) Lassa fever weekly situation reports (`https://ncdc.gov.ng/diseases/sitreps/?cat=5&name=An%20update%20of%20Lassa%20fever%20outbreak%20in%20Nigeria`). The sitrep PDFs are publicly linked but require PDF table extraction/cleaning for a full state-week panel.
- **This run uses a simulated, NCDC-structured weekly series** (`data/lassa_weekly_cases.csv`, seed `20261204`) that preserves key surveillance properties: dry-season seasonality, zero-inflation in low season, state burden concentration, and a small recent reporting-delay artifact. The pipeline is designed to transfer to extracted NCDC sitrep data by replacing the input CSV with the same schema.

## Project Structure

```text
.
├── README.md
├── data/
│   └── lassa_weekly_cases.csv
├── docs/
│   ├── data_dictionary.md
│   └── methodology.md
├── figures/
│   ├── epidemic_curve.png
│   ├── forecast_8_weeks.png
│   ├── rt_proxy.png
│   └── state_burden.png
├── outputs/
│   ├── evaluation_summary.md
│   ├── forecast_8_weeks.csv
│   ├── metrics_summary.json
│   ├── rt_series.csv
│   └── state_summary_latest_year.csv
├── reports/
│   └── outbreak_brief.md
└── src/
    ├── generate_data.py
    └── analyze_outbreak.py
```

## How to Run

```bash
py -3 src/generate_data.py
py -3 src/analyze_outbreak.py
```

## Limitations

- Results shown are based on simulated data, not official NCDC case counts.
- SARIMA captures seasonality but not mechanistic transmission, interventions, or reporting backfill.
- Rt is a simple ratio proxy (cases / mean of prior 7 weeks, smoothed), not a full Bayesian/EpiEstim reproduction-number estimate.
- Real NCDC sitreps may contain case-definition changes, revisions, and reporting delays that require careful reconciliation.

## Author

**Ajayi Ayomide Samuel**

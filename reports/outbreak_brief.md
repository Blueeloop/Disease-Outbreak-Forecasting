# Outbreak Brief (Lassa Fever)

## Situation
- Weekly national Lassa fever cases show a seasonal pattern with dry-season peaks and low/zero-inflated off-season weeks.
- The most recent smoothed Rt proxy is 1.46, indicating recent growth in observed cases in this series (proxy, not a confirmed transmission estimate).

## 8-week outlook
- SARIMA projects ~155 total cases over the next 8 weeks (~19/week average).
- Uncertainty bands (50%/80%) are provided in `figures/forecast_8_weeks.png` and `outputs/forecast_8_weeks.csv`.

## Operational notes
- Treat the latest week cautiously due to potential reporting delays/backfill.
- For deployment on real NCDC sitreps, re-run after PDF extraction and reconcile any revised historical weeks/case-definition changes.

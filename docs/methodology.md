# Methodology

## Epidemic curve
- Aggregate state-level weekly confirmed cases to a national weekly series.
- Preserve zero weeks (no ad-hoc imputation) and flag/report the recent reporting-delay artifact.

## Forecast
- Model: SARIMA(1,0,1)(1,0,1,52) on weekly national cases.
- Holdout: last 8 weeks withheld for MAE comparison vs seasonal-naive (lag-52) baseline.
- Final forecast: refit on full series and produce 8-week-ahead point forecast with 50%/80% intervals.

## Effective reproduction number proxy (Rt)
- Simple proxy: `Rt_t = cases_t / mean(cases_{t-7..t-1})`, with 3-week centered smoothing for display.
- Interpreted as an illustrative growth signal (>1 rising, <1 declining), not a formal epidemiological Rt estimate.

## Surveillance caveats handled/acknowledged
- Seasonality (dry-season peak pattern)
- Zero-inflation in low-transmission periods
- Reporting delay (recent-week undercount artifact)
- Case-definition/report revisions (documented as limitation for real NCDC ingestion)

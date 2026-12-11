from __future__ import annotations

import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "lassa_weekly_cases.csv"
SEED = 20261204

# Simulated weekly Lassa fever series (Nigeria) anchored to known seasonality:
# peaks in dry season (roughly weeks 1-12 / Nov-Mar), low in rainy season.
# States reflect typical burden pattern (Ondo, Edo, Bauchi among highest).
STATES = ["Ondo", "Edo", "Bauchi", "Taraba", "Ebonyi", "Others"]


def seasonal_multiplier(week: int) -> float:
    # peak around week 6-8, trough around week 28-32
    return 0.35 + 0.95 * np.exp(-((week - 7) ** 2) / (2 * 6.5 ** 2)) + 0.25 * np.exp(-((week - 52) ** 2) / (2 * 5.0 ** 2))


def main() -> None:
    rng = np.random.default_rng(SEED)
    rows = []
    # 2021-W01 to 2025-W52 (5 years) gives history; we will forecast from 2025-W52
    start = pd.Timestamp("2021-01-04")  # Monday
    periods = 52 * 5
    for i in range(periods):
        dt = start + pd.Timedelta(weeks=i)
        iso = dt.isocalendar()
        year, week = int(iso.year), int(iso.week)
        if week == 53:
            week = 52
        base = 18 * seasonal_multiplier(week)
        # year effect (2023/2024 higher)
        year_factor = {2021: 0.75, 2022: 1.0, 2023: 1.15, 2024: 1.25, 2025: 1.05}[year]
        state_shares = np.array([0.30, 0.25, 0.15, 0.08, 0.07, 0.15])
        state_noise = rng.lognormal(mean=0.0, sigma=0.25, size=len(STATES))
        for s, share, noise in zip(STATES, state_shares, state_noise):
            lam = max(0.05, base * year_factor * share * noise)
            # zero-inflation in low season
            if seasonal_multiplier(week) < 0.45 and rng.random() < 0.15:
                cases = 0
            else:
                cases = int(rng.poisson(lam))
            rows.append({
                "week_start": dt.date().isoformat(),
                "year": year,
                "epi_week": week,
                "state": s,
                "confirmed_cases": cases,
                "source": "simulated_ncdc_style",
            })
    df = pd.DataFrame(rows)
    # ensure a small reporting-delay artifact: last 1 week slightly lower (will be noted)
    last_week = df["week_start"].max()
    mask = df["week_start"] == last_week
    df.loc[mask, "confirmed_cases"] = (df.loc[mask, "confirmed_cases"] * 0.7).astype(int)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, index=False)
    nat = df.groupby(["week_start", "year", "epi_week"], as_index=False)["confirmed_cases"].sum()
    print(f"wrote {OUT} rows={len(df)} weeks={len(nat)} range={df['week_start'].min()}..{df['week_start'].max()}")
    print(nat["confirmed_cases"].describe().round(2).to_string())


if __name__ == "__main__":
    main()

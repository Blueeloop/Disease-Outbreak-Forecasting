from __future__ import annotations

from pathlib import Path
import json
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statsmodels.tsa.statespace.sarimax import SARIMAX

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "lassa_weekly_cases.csv"
OUT = ROOT / "outputs"
FIG = ROOT / "figures"
HORIZON = 8


def load_national() -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(DATA, parse_dates=["week_start"])
    nat = (
        df.groupby(["week_start", "year", "epi_week"], as_index=False)["confirmed_cases"].sum()
        .sort_values("week_start")
        .reset_index(drop=True)
    )
    return nat, df


def fit_forecast(nat: pd.DataFrame) -> dict:
    y = nat["confirmed_cases"].astype(float)
    train = y.iloc[:-HORIZON]
    test = y.iloc[-HORIZON:]
    naive = y.shift(52).iloc[-HORIZON:].values

    model = SARIMAX(train, order=(1, 0, 1), seasonal_order=(1, 0, 1, 52),
                    enforce_stationarity=False, enforce_invertibility=False)
    res = model.fit(disp=False, maxiter=200)
    fc = res.get_forecast(steps=HORIZON)
    pred = np.asarray(fc.predicted_mean).astype(float)

    def mae(a, p):
        return float(np.mean(np.abs(a - p)))

    holdout = {
        "horizon_weeks": HORIZON,
        "sarima_mae": mae(test.values, pred),
        "seasonal_naive_mae": mae(test.values, naive),
    }

    model_f = SARIMAX(y, order=(1, 0, 1), seasonal_order=(1, 0, 1, 52),
                      enforce_stationarity=False, enforce_invertibility=False)
    res_f = model_f.fit(disp=False, maxiter=200)
    fc_f = res_f.get_forecast(steps=HORIZON)
    fut_mean = np.clip(np.asarray(fc_f.predicted_mean).astype(float), 0, None)
    fut_ci = np.clip(np.asarray(fc_f.conf_int(alpha=0.2)), 0, None)
    fut_ci50 = np.clip(np.asarray(fc_f.conf_int(alpha=0.5)), 0, None)

    last_date = nat["week_start"].iloc[-1]
    future_dates = [last_date + pd.Timedelta(weeks=i) for i in range(1, HORIZON + 1)]
    forecast_rows = []
    for i in range(HORIZON):
        forecast_rows.append({
            "week_start": future_dates[i].date().isoformat(),
            "horizon_week": i + 1,
            "forecast_cases": round(float(fut_mean[i]), 2),
            "lo80": round(float(fut_ci[i, 0]), 2),
            "hi80": round(float(fut_ci[i, 1]), 2),
            "lo50": round(float(fut_ci50[i, 0]), 2),
            "hi50": round(float(fut_ci50[i, 1]), 2),
        })
    pd.DataFrame(forecast_rows).to_csv(OUT / "forecast_8_weeks.csv", index=False)

    FIG.mkdir(parents=True, exist_ok=True)
    recent = nat[nat["week_start"] >= "2024-01-01"]
    fig, ax = plt.subplots(figsize=(10, 4.8))
    ax.plot(recent["week_start"], recent["confirmed_cases"], color="#1f2933", linewidth=1.6, label="Observed weekly cases")
    fdates = pd.to_datetime([r["week_start"] for r in forecast_rows])
    ax.plot(fdates, [r["forecast_cases"] for r in forecast_rows], color="#1f6f78", marker="o", linewidth=1.8, label="SARIMA forecast (8 weeks)")
    ax.fill_between(fdates, [r["lo80"] for r in forecast_rows], [r["hi80"] for r in forecast_rows], color="#1f6f78", alpha=0.12, label="80% interval")
    ax.fill_between(fdates, [r["lo50"] for r in forecast_rows], [r["hi50"] for r in forecast_rows], color="#1f6f78", alpha=0.20, label="50% interval")
    ax.axvline(last_date, color="#7b8794", linestyle="--", linewidth=1)
    ax.set_title("Lassa fever weekly cases (Nigeria) — 8-week forecast")
    ax.set_ylabel("Confirmed cases (weekly)")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "forecast_8_weeks.png", dpi=160)
    plt.close(fig)

    holdout["forecast_next_8_weeks_total"] = round(float(np.sum(fut_mean)), 2)
    holdout["forecast_next_8_weeks_avg"] = round(float(np.mean(fut_mean)), 2)
    return holdout


def estimate_rt(nat: pd.DataFrame) -> dict:
    y = nat["confirmed_cases"].astype(float).copy()
    denom = y.shift(1).rolling(7).mean()
    rt = (y / denom.replace(0, np.nan)).replace([np.inf, -np.inf], np.nan)
    nat = nat.copy()
    nat["rt"] = rt
    nat["rt_smooth"] = nat["rt"].rolling(3, center=True).mean()

    valid = nat.dropna(subset=["rt_smooth"])
    latest_rt = float(valid["rt_smooth"].iloc[-1]) if len(valid) else float("nan")

    FIG.mkdir(parents=True, exist_ok=True)
    show = nat[nat["week_start"] >= "2024-01-01"].copy()
    fig, ax = plt.subplots(figsize=(10, 4.2))
    ax.plot(show["week_start"], show["rt_smooth"], color="#b7791f", linewidth=1.6, label="Rt proxy (3-week smoothed)")
    ax.axhline(1.0, color="#c2410c", linestyle="--", linewidth=1, label="Rt = 1 threshold")
    ax.set_title("Simple effective reproduction number proxy (Rt)")
    ax.set_ylabel("Rt proxy")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "rt_proxy.png", dpi=160)
    plt.close(fig)

    nat[["week_start", "confirmed_cases", "rt", "rt_smooth"]].to_csv(OUT / "rt_series.csv", index=False)
    return {
        "latest_rt_proxy": round(latest_rt, 3) if pd.notna(latest_rt) else None,
        "method": "ratio proxy: cases_t / mean(cases_{t-7..t-1}) with 3-week smoothing (illustrative, not EpiEstim)",
    }


def state_summary(df: pd.DataFrame) -> None:
    latest_year = int(df["year"].max())
    recent = df[df["year"] == latest_year]
    by_state = (recent.groupby("state", as_index=False)["confirmed_cases"].sum()
                .sort_values("confirmed_cases", ascending=False))
    by_state.to_csv(OUT / "state_summary_latest_year.csv", index=False)

    FIG.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.bar(by_state["state"], by_state["confirmed_cases"], color="#1f6f78")
    ax.set_title(f"Confirmed Lassa fever cases by state ({latest_year}, simulated)")
    ax.set_ylabel("Confirmed cases")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "state_burden.png", dpi=160)
    plt.close(fig)


def epidemic_curve(nat: pd.DataFrame) -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(10, 4.2))
    ax.plot(nat["week_start"], nat["confirmed_cases"], color="#1f6f78", linewidth=1.4)
    ax.set_title("Weekly Lassa fever epidemic curve (Nigeria, national)")
    ax.set_ylabel("Confirmed cases")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIG / "epidemic_curve.png", dpi=160)
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    nat, df = load_national()
    epidemic_curve(nat)
    holdout = fit_forecast(nat)
    rt = estimate_rt(nat)
    state_summary(df)

    summary = {
        "disease": "Lassa fever",
        "geography": "Nigeria (national) with state breakdown",
        "weeks_observed": int(len(nat)),
        "date_range": {"start": str(nat["week_start"].min().date()), "end": str(nat["week_start"].max().date())},
        "holdout": holdout,
        "rt": rt,
        "notes": [
            "Data is simulated in an NCDC-sitrep style for demonstration; pipeline is transferable to NCDC weekly sitrep extracts.",
            "Zero-inflation and dry-season seasonality are present; last week reflects a reporting-delay artifact.",
            "Rt is a simple ratio proxy (not a full EpiEstim reproduction-number estimate).",
        ],
    }
    (OUT / "metrics_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    lines = [
        "# Disease outbreak forecast summary",
        "",
        f"- Disease: {summary['disease']} (Nigeria, national)",
        f"- Observed weeks: {summary['weeks_observed']} ({summary['date_range']['start']} to {summary['date_range']['end']})",
        f"- 8-week holdout MAE (SARIMA): {holdout['sarima_mae']:.2f} cases/week",
        f"- 8-week holdout MAE (seasonal-naive): {holdout['seasonal_naive_mae']:.2f} cases/week",
        f"- Forecast next 8 weeks: total {holdout['forecast_next_8_weeks_total']:.1f}, avg {holdout['forecast_next_8_weeks_avg']:.1f} cases/week",
        f"- Latest Rt proxy (smoothed): {rt['latest_rt_proxy']:.3f}",
    ]
    (OUT / "evaluation_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

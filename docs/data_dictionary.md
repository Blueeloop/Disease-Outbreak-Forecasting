# Data Dictionary

`data/lassa_weekly_cases.csv` (weekly state-level panel)

| Column | Type | Description |
|---|---|---|
| week_start | date | ISO week start (Monday) |
| year | int | Year |
| epi_week | int | Epidemiological week number (1-52) |
| state | string | State name (top-burden states + Others) |
| confirmed_cases | int | Weekly confirmed cases (simulated) |
| source | string | Data origin label (`simulated_ncdc_style`) |

`outputs/forecast_8_weeks.csv`

| Column | Description |
|---|---|
| week_start | Forecast week start date |
| horizon_week | 1-8 week ahead horizon |
| forecast_cases | Point forecast |
| lo80/hi80 | 80% prediction interval |
| lo50/hi50 | 50% prediction interval |

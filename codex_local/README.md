# Local JSON GDAS Workflow

This directory contains a non-invasive local wrapper around `extractor/gdastool`.
It writes only under `codex_local/` and does not use Google Sheets,
`gspread`, OAuth credentials, or external spreadsheet metadata.

## Config

Required keys:

- `site_name`
- `latitude_deg`
- `longitude_deg`
- `date_range.start` and `date_range.end` as inclusive `YYYY-MM-DD` dates
- `sampling.mode`: `hourly` or `average`
- `sampling.step_hours`: positive integer divisible by 3

Optional keys:

- `timezone`: IANA timezone used to interpret local datetimes. Defaults to `UTC`.
- `keep_intermediate`: keeps `average` mode instantaneous files when `true`.

Longitudes in `[-180, 180)` are converted to `[0, 360)` before calling
`gdastool`.

Native GDAS execution uses 1-degree latitude-longitude archive data on a
3-hour UTC grid. The wrapper rejects `step_hours` values that are not divisible
by 3 because interpolation mode is not implemented here. Generated local
timestamps must also convert to UTC timestamps at `00, 03, 06, 09, 12, 15, 18,
21`.

## Usage

Dry run:

```bash
bash codex_local/run_profile_from_json.sh --dry-run codex_local/configs/example_profile.json
```

Run:

```bash
bash codex_local/run_profile_from_json.sh codex_local/configs/example_profile.json
```

Hourly mode writes one native `gdastool` atmospheric `.dat` file per generated local
datetime under:

```text
codex_local/output/<site_slug>/hourly/
```

Average mode runs `gdastool` once per generated local datetime, then writes one
repository-style averaged profile:

```text
codex_local/output/<site_slug>/atmprof_<site_slug>_<start>_<end>_average.dat
```

For January 2026, `step_hours=1` would imply 744 requested timestamps, but that
is not native GDAS resolution in this workflow and is rejected.

For January 2026 with `step_hours=3`, both modes run 248 native timestamps.
Hourly mode produces 248 final `.dat` outputs; average mode produces one final
averaged `.dat` profile from those 248 generated profiles.

# Codex.md — Safe local workflow for GDAS-based atmospheric profile generation

## Purpose

You are working inside the `atmospheres` repository. Your task is to add a **new, non-invasive local workflow** that allows a user to generate **monthly averaged atmospheric profiles** from **JSON configuration files** that specify:

- a site name or job label,
- geographic coordinates,
- a date range (`from day/month/year to day/month/year`),
- and execution parameters for GDAS-based extraction.

The generated profile files must preserve the **native output format** used by this repository for monthly averaged profiles.

## Scientific and software context

The repository stores and generates **monthly averaged local atmospheric profiles** derived from **instantaneous GDAS profiles** for simulation work in astroparticle physics, especially CORSIKA/ARTI workflows. The README states that the method builds monthly averaged local profiles from GDAS and that the package includes a slightly modified version of **`gdastool`**, which is publicly available and has been included in **CORSIKA since version 7.6300**. The README also points to the LAGO monthly-profile methodology paper and to GDAS metadata. citeturn573889search0turn573889search2turn573889search8

GDAS is the NOAA/NCEP global data assimilation system used to place a wide range of atmospheric observations into a gridded model space and is distributed by NOAA/NCEI. citeturn573889search2turn573889search4

The GDAS one-degree archive used by the native workflow is a 1-degree latitude-longitude meteorological archive with 3-hourly data. NOAA ARL describes the GDAS1 archive as 3-hourly archive data, post-processed to 1 degree latitude-longitude grids, and further describes the ARL archive as a 3-hourly, global, 1 degree latitude-longitude dataset on pressure surfaces. NOAA NCEI likewise describes GDAS 1-degree products with model cycles at 00, 06, 12, and 18 UTC and output timesteps at analysis, +00, +03, +06, and +09 hours. This is an implementation constraint for the local wrapper rules, not a requirement to fetch data automatically. See NOAA ARL's [GDAS1 Archive Information](https://www.ready.noaa.gov/gdas1.php) and NOAA NCEI's [Global Data Assimilation System products](https://www.ncei.noaa.gov/products/weather-climate-models/global-data-assimilation).

For Codex execution safety, prefer the default lower-risk local mode: `workspace-write` with `on-request` approvals. OpenAI documents that this mode lets Codex read files, edit within the workspace, and run local commands, while asking approval before going beyond that boundary or using network access. citeturn353433search0turn353433search1turn353433search3

## What I found in this repository

Inspect the existing codebase before changing anything. The key findings are:

1. `extractor/gdastool` is the core executable that builds an atmospheric profile from:
   - a UTC timestamp (`-t`),
   - output filename (`-o`),
   - coordinates (`-c LAT LON`),
   - and optional GDAS cache directory (`-p`), min height (`-m`), max height (`-M`), etc.

2. `extractor/extractor.py` already contains the **monthly averaging logic**, including:
   - local-hour sampling at **00:00 and 12:00 local time**,
   - conversion to UTC timestamps,
   - loading the generated instantaneous atmosphere files,
   - computing density and depth on the altitude grid,
   - and writing the final `atmprof*.dat` monthly file.

3. `extractor/extractor.py` is **not suitable as-is** for ad hoc user-defined coordinates because it depends on:
   - a Google Sheet with site metadata,
   - `access-data.json` credentials,
   - and the repository’s predefined site definitions.

4. Therefore, you must **not modify** `extractor/extractor.py` or `extractor/gdastool`. Instead, create a **new wrapper workflow** outside the original code.

## Non-negotiable rules

1. **Do not modify any original repository file.**
   - No edits to `extractor/gdastool`
   - No edits to `extractor/extractor.py`
   - No edits to existing `atmprof/` data files
   - No edits to `README.md`
   - No edits to tracked scripts unless explicitly told later

2. **Only create new files in a dedicated local workspace**, for example:

```text
codex_local/
  bin/
  lib/
  configs/
  output/
  tmp/
  cache/
```

3. **The orchestration entry point must be Bash.**
   - You may create small helper scripts in Python **inside `codex_local/lib/`** if needed.
   - Bash should be the user-facing launcher that reads a JSON file and triggers the workflow.

4. **Do not overwrite existing outputs silently.**
   - If an output file already exists, stop unless a future explicit `--force` option is implemented.

5. **Do not assume network access is unrestricted.**
   - Use Codex in `workspace-write` mode.
   - If GDAS downloads are needed, the user may need to approve networked steps depending on Codex settings. citeturn353433search0turn353433search1

## High-level implementation goal

Create a new workflow that allows commands like:

```bash
bash codex_local/bin/run_profile_from_json.sh codex_local/configs/atmos_bue_jan_2026.json
```

where the JSON file defines a site and a date range, and the workflow produces one **monthly averaged atmospheric profile per covered month**, using the repository’s existing `gdastool` plus newly created wrappers.

## Required deliverables to create

Create the following **new** files only:

```text
codex_local/bin/run_profile_from_json.sh
codex_local/bin/batch_run_profiles.sh              # optional but recommended
codex_local/lib/build_monthly_profile.py
codex_local/lib/json_utils.py                      # optional
codex_local/configs/example_profile.json
codex_local/README_local.md                        # brief usage notes
```

If you need one more helper script, keep it under `codex_local/lib/`.

## JSON contract

Support a JSON structure similar to this:

```json
{
  "job_name": "bue_jan_2026",
  "site": {
    "name": "Buenos Aires",
    "latitude": -34.6037,
    "longitude": -58.3816,
    "timezone": "America/Argentina/Buenos_Aires"
  },
  "date_range": {
    "start": "2026-01-01",
    "end": "2026-01-31"
  },
  "sampling": {
    "local_hours": [0, 12]
  },
  "gdas": {
    "min_height_km": 0.0,
    "max_height_km": 0.0,
    "gdas_cache_dir": "./codex_local/cache/gdas"
  },
  "output": {
    "base_dir": "./codex_local/output",
    "keep_instantaneous": true
  }
}
```

### Important coordinate rule

`gdastool` expects longitude in a convention suitable for its grid lookup. Implement automatic normalization:

- if longitude is already in `[0, 360)`, keep it;
- if longitude is in `[-180, 180)`, convert using `lon360 = longitude if longitude >= 0 else longitude + 360`.

Preserve the original user longitude in logs if useful, but pass the normalized value to `gdastool`.

### Date semantics

- `start` and `end` are **inclusive** dates.
- If the range covers multiple months, produce one monthly file per month.
- Group sampling by **local calendar month**, not UTC month.

### Temporal-resolution constraint

The native GDAS workflow used by `extractor/gdastool` must be treated as a 3-hourly workflow on a 1-degree latitude-longitude meteorological grid. Native execution timestamps are restricted to UTC-equivalent sampling steps at:

```text
00, 03, 06, 09, 12, 15, 18, 21 UTC
```

More generally, JSON-driven wrappers may only call native GDAS execution for `step_hours` values that are multiples of 3 hours. This is consistent with NOAA documentation for the GDAS one-degree archive and with the local `gdastool` behavior, which rounds requested times to the nearest 3-hour grid before reading the archive.

If a JSON request uses `step_hours` not divisible by 3, the wrapper must either:

1. reject the request with a clear error; or
2. enter a separately named interpolation mode, if such a mode is ever implemented.

The wrapper must never label interpolated hourly outputs as native GDAS outputs.

### JSON execution modes

JSON-driven wrappers must explicitly distinguish these modes:

1. `hourly`
   - Expands the inclusive date range into timestamps separated by `step_hours`.
   - This mode is only valid as native GDAS execution if `step_hours` is a multiple of 3.
   - One day with `step_hours=3` produces 8 native atmospheric profiles.
   - January 2026 with `step_hours=3` produces 248 native profiles.
   - If `step_hours=1` is requested, Codex must not silently pretend these are native GDAS profiles. It must reject the request or use a separately named interpolation mode if one exists.

2. `average`
   - Expands timestamps according to the same sampling rule.
   - Runs `gdastool` for each valid native timestamp.
   - Produces one final averaged atmospheric profile from the generated profiles, suitable for downstream use only if the averaging workflow is explicitly requested.
   - Clearly distinguish the many instantaneous `.dat` profiles used as inputs from the one averaged `.dat` profile produced as final output.

### Practical interpretation

- If the user wants 8 `.dat` files for `01/01/2026` ready for CORSIKA, that corresponds naturally to native GDAS sampling every 3 hours.
- If the user wants 24 profiles for one day, that is not native GDAS resolution in this workflow and would require interpolation or another data source.

## Required behavior

### 1) User-facing launcher in Bash

Create `codex_local/bin/run_profile_from_json.sh` that:

- validates the JSON path,
- validates required keys,
- creates the working directories under `codex_local/`,
- extracts parameters from the JSON,
- computes the list of local datetimes to sample,
- runs `extractor/gdastool` for each sampling datetime,
- stores instantaneous files under a temporary working area,
- calls the monthly-averaging helper,
- writes the final monthly `atmprof_*.dat` files to `codex_local/output/`.

This script must be the primary entry point.

### 2) Monthly averaging helper

Create `codex_local/lib/build_monthly_profile.py` that:

- reproduces the averaging logic already used in `extractor/extractor.py`,
- reads the instantaneous atmosphere files produced by `gdastool`,
- uses the same altitude grid as the existing code:
  - `0..24 km` in `1 km` steps,
  - `25..47.5 km` in `2.5 km` steps,
  - `50..120 km` in `5 km` steps,
- computes monthly mean:
  - density,
  - thickness,
  - refractive index term `n-1` (use the same constant strategy already present in the repository unless later instructed otherwise),
- writes the output file with the same **column layout and header structure** used by the repository monthly files.

Do **not** import `gspread`, Google credentials, or any site spreadsheet logic.

### 3) Local-time sampling logic

The new workflow must mimic the repository approach by sampling **00:00 and 12:00 local time** for each day in the requested date range, unless the JSON provides a different `local_hours` array.

Implementation notes:

- If `site.timezone` exists, use it directly.
- If `site.timezone` is absent, infer it from coordinates using `timezonefinder`.
- Convert each local datetime to UTC epoch seconds for `gdastool -t`.
- Keep month grouping based on the **local date**.

### 4) Output naming

Use user-friendly filenames because the new workflow is coordinate-based rather than repository-site-ID-based.

Recommended naming scheme:

```text
codex_local/output/<job_name>/atmprof_<job_name>_<YYYYMM>.dat
```

Examples:

```text
codex_local/output/bue_jan_2026/atmprof_bue_jan_2026_202601.dat
codex_local/output/bue_q1_2026/atmprof_bue_q1_2026_202601.dat
codex_local/output/bue_q1_2026/atmprof_bue_q1_2026_202602.dat
codex_local/output/bue_q1_2026/atmprof_bue_q1_2026_202603.dat
```

The **content format** must match the repository’s monthly profile layout.

### 5) Instantaneous file storage

Store intermediate files under:

```text
codex_local/tmp/<job_name>/<YYYY>/<MM>/instantaneous/
```

and name them deterministically, for example:

```text
atmg_<job_name>_<localdate>_<localhour>_<utc>.atm
```

This keeps the workflow reproducible without touching repository data.

## Recommended implementation approach

### Bash responsibilities

The Bash launcher should:

1. parse the input JSON using Python stdlib or a very small helper,
2. create directories,
3. loop over local dates and hours,
4. call `extractor/gdastool`,
5. collect generated file paths per month,
6. call `build_monthly_profile.py` once per month.

### Python responsibilities

The Python helper should:

1. receive a list of instantaneous files for one month,
2. read the first 4 rows from each instantaneous atmosphere file,
3. apply the same `get_layer`, `depth`, and `density` logic as in `extractor/extractor.py`,
4. average over all files in that month,
5. write the final monthly profile with the native repository-style header.

## What not to do

- Do not edit original files to “make it easier”.
- Do not refactor the repository.
- Do not replace `gdastool`.
- Do not depend on the Google Sheet site database.
- Do not hardcode one city or one month.
- Do not move existing `atmprof/` data.
- Do not require Docker unless explicitly requested later.

## Validation checklist

Before finishing, verify all of the following:

1. `git status --short` shows only **new files under `codex_local/`**.
2. The launcher is executable:

```bash
chmod +x codex_local/bin/run_profile_from_json.sh
```

3. The example JSON is valid.
4. The script can print a clear dry-run plan or useful logs.
5. The final monthly output file has the same structure as existing files in `atmprof/`:
   - three header lines,
   - four numeric columns,
   - altitude in km,
   - density in g/cm^3,
   - thickness in g/cm^2,
   - `n-1` column.
6. Existing repository files remain untouched.

## Suggested first Codex prompt

Use this as the first implementation prompt inside the repository root:

```text
Read Codex.md and inspect the repository. Implement the requested workflow exactly as specified, creating only new files under codex_local/. Do not modify any original repository files. Reuse the logic of extractor/extractor.py only by reproducing the necessary parts in new helper files under codex_local/lib/. The user-facing entry point must be a Bash script that accepts a JSON config file with coordinates and an inclusive date range, runs extractor/gdastool for each local sampling datetime, and writes native-format monthly atmospheric profiles to codex_local/output/.
```

## Suggested safe way to launch Codex

From the repository root:

```bash
codex --sandbox workspace-write --ask-for-approval on-request
```

This keeps Codex constrained to the project workspace and aligned with OpenAI’s documented lower-risk local workflow. citeturn353433search0turn353433search1turn353433search2

## Acceptance criteria

This task is complete only if:

- a JSON-driven Bash launcher exists,
- the workflow works for arbitrary coordinates and inclusive date ranges,
- outputs are monthly and native-format,
- original repository files are untouched,
- and all newly added logic lives under `codex_local/` only.

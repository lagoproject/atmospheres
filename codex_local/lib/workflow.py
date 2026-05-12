#!/usr/bin/env python3
"""JSON-driven local workflow for gdastool profile extraction."""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from dataclasses import dataclass
from datetime import date, datetime, time, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo, ZoneInfoNotFoundError

from build_profile import build_average, write_profile


REPO_ROOT = Path(__file__).resolve().parents[2]
CODEX_LOCAL = REPO_ROOT / "codex_local"
GDASTOOL = REPO_ROOT / "extractor" / "gdastool"


@dataclass(frozen=True)
class TimestampPlan:
    local_dt: datetime
    utc_dt: datetime
    epoch: int
    output_path: Path


@dataclass(frozen=True)
class Config:
    site_name: str
    site_slug: str
    latitude: float
    longitude_original: float
    longitude_gdas: float
    start_date: date
    end_date: date
    mode: str
    step_hours: int
    keep_intermediate: bool
    timezone_name: str
    output_dir: Path
    tmp_dir: Path
    cache_dir: Path


def _die(message: str) -> None:
    raise SystemExit(f"error: {message}")


def _slug(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9]+", "_", value.strip()).strip("_").lower()
    return slug or "site"


def _parse_date(value: object, key: str) -> date:
    if not isinstance(value, str):
        _die(f"{key} must be a date string in YYYY-MM-DD format")
    try:
        return date.fromisoformat(value)
    except ValueError:
        _die(f"{key} must be a valid date in YYYY-MM-DD format")


def _require_number(data: dict, key: str, low: float, high: float) -> float:
    value = data.get(key)
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        _die(f"{key} must be a number")
    value = float(value)
    if not low <= value <= high:
        _die(f"{key} must be between {low} and {high}")
    return value


def _resolve_date_range(raw: object) -> tuple[date, date]:
    if not isinstance(raw, dict):
        _die("date_range must be an object with start and end")
    start = _parse_date(raw.get("start"), "date_range.start")
    end = _parse_date(raw.get("end"), "date_range.end")
    if end < start:
        _die("date_range.end must be on or after date_range.start")
    return start, end


def _normalize_longitude(longitude: float) -> float:
    if 0.0 <= longitude < 360.0:
        return longitude
    if -180.0 <= longitude < 180.0:
        return longitude if longitude >= 0.0 else longitude + 360.0
    _die("longitude_deg must be in [-180, 180) or [0, 360)")


def _load_config(path: Path) -> Config:
    try:
        with path.open("r", encoding="utf-8") as handle:
            data = json.load(handle)
    except FileNotFoundError:
        _die(f"config file not found: {path}")
    except json.JSONDecodeError as exc:
        _die(f"invalid JSON at line {exc.lineno}, column {exc.colno}: {exc.msg}")

    if not isinstance(data, dict):
        _die("config root must be a JSON object")

    site_name = data.get("site_name")
    if not isinstance(site_name, str) or not site_name.strip():
        _die("site_name must be a non-empty string")
    latitude = _require_number(data, "latitude_deg", -90.0, 90.0)
    longitude_original = _require_number(data, "longitude_deg", -180.0, 360.0)
    longitude_gdas = _normalize_longitude(longitude_original)
    start_date, end_date = _resolve_date_range(data.get("date_range"))

    sampling = data.get("sampling")
    if not isinstance(sampling, dict):
        _die("sampling must be an object")
    mode = sampling.get("mode")
    if mode not in {"hourly", "average"}:
        _die('sampling.mode must be "hourly" or "average"')
    step_hours = sampling.get("step_hours")
    if isinstance(step_hours, bool) or not isinstance(step_hours, int):
        _die("sampling.step_hours must be a positive integer")
    if step_hours <= 0:
        _die("sampling.step_hours must be greater than zero")
    if step_hours % 3 != 0:
        _die(
            "sampling.step_hours must be divisible by 3 for native GDAS "
            "execution; hourly interpolation is not implemented"
        )

    keep_intermediate = data.get("keep_intermediate", False)
    if not isinstance(keep_intermediate, bool):
        _die("keep_intermediate must be true or false when provided")

    timezone_name = data.get("timezone", "UTC")
    if not isinstance(timezone_name, str) or not timezone_name.strip():
        _die("timezone must be a non-empty IANA timezone string when provided")
    try:
        ZoneInfo(timezone_name)
    except ZoneInfoNotFoundError:
        _die(f"unknown timezone: {timezone_name}")

    site_slug = _slug(site_name)
    return Config(
        site_name=site_name.strip(),
        site_slug=site_slug,
        latitude=latitude,
        longitude_original=longitude_original,
        longitude_gdas=longitude_gdas,
        start_date=start_date,
        end_date=end_date,
        mode=mode,
        step_hours=step_hours,
        keep_intermediate=keep_intermediate,
        timezone_name=timezone_name,
        output_dir=CODEX_LOCAL / "output" / site_slug,
        tmp_dir=CODEX_LOCAL / "tmp" / site_slug,
        cache_dir=CODEX_LOCAL / "cache" / "gdas",
    )


def _timestamps(config: Config) -> list[datetime]:
    tzinfo = ZoneInfo(config.timezone_name)
    current = datetime.combine(config.start_date, time(0, 0), tzinfo=tzinfo)
    end_exclusive = datetime.combine(
        config.end_date + timedelta(days=1), time(0, 0), tzinfo=tzinfo
    )
    step = timedelta(hours=config.step_hours)
    values: list[datetime] = []
    while current < end_exclusive:
        values.append(current)
        current += step
    return values


def _instant_path(config: Config, local_dt: datetime, epoch: int) -> Path:
    year = f"{local_dt.year:04d}"
    month = f"{local_dt.month:02d}"
    stamp = local_dt.strftime("%Y%m%dT%H%M")
    name = f"atmg_{config.site_slug}_{stamp}_local_{epoch}_utc.dat"
    return config.tmp_dir / year / month / "instantaneous" / name


def _hourly_output_path(config: Config, local_dt: datetime, epoch: int) -> Path:
    stamp = local_dt.strftime("%Y%m%dT%H%M")
    name = f"atmprof_{config.site_slug}_{stamp}_local_{epoch}_utc.dat"
    return config.output_dir / "hourly" / name


def _build_plan(config: Config) -> list[TimestampPlan]:
    plan: list[TimestampPlan] = []
    for local_dt in _timestamps(config):
        utc_dt = local_dt.astimezone(timezone.utc)
        epoch = int(utc_dt.timestamp())
        output = (
            _hourly_output_path(config, local_dt, epoch)
            if config.mode == "hourly"
            else _instant_path(config, local_dt, epoch)
        )
        plan.append(TimestampPlan(local_dt, utc_dt, epoch, output))
    return plan


def _average_output_path(config: Config) -> Path:
    start = config.start_date.strftime("%Y%m%d")
    end = config.end_date.strftime("%Y%m%d")
    name = f"atmprof_{config.site_slug}_{start}_{end}_average.dat"
    return config.output_dir / name


def _check_outputs(config: Config, plan: list[TimestampPlan], fail_on_existing: bool) -> None:
    outputs = [item.output_path for item in plan]
    if config.mode == "average":
        outputs.append(_average_output_path(config))
    seen: set[Path] = set()
    duplicates = [path for path in outputs if path in seen or seen.add(path)]
    if duplicates:
        _die(f"deterministic output naming collision: {duplicates[0]}")
    existing = [path for path in outputs if path.exists()]
    if existing and fail_on_existing:
        _die(f"refusing to overwrite existing output: {existing[0]}")
    if existing:
        print(f"existing_outputs: {len(existing)}")


def _check_native_gdas_grid(plan: list[TimestampPlan]) -> None:
    for item in plan:
        if (
            item.utc_dt.minute != 0
            or item.utc_dt.second != 0
            or item.utc_dt.microsecond != 0
            or item.utc_dt.hour % 3 != 0
        ):
            _die(
                "generated timestamp is not on the native GDAS 3-hour UTC "
                f"grid: local={item.local_dt.isoformat()}, "
                f"utc={item.utc_dt.isoformat()}"
            )


def _print_plan(config: Config, plan: list[TimestampPlan]) -> None:
    output_count = len(plan) if config.mode == "hourly" else 1
    print(f"site_name: {config.site_name}")
    print(f"timezone: {config.timezone_name}")
    print(
        "coordinates: "
        f"lat={config.latitude:.6f}, "
        f"lon_input={config.longitude_original:.6f}, "
        f"lon_gdastool={config.longitude_gdas:.6f}"
    )
    print(f"date_range: {config.start_date.isoformat()} to {config.end_date.isoformat()} inclusive")
    print(f"sampling: mode={config.mode}, step_hours={config.step_hours}")
    print("native_gdas_grid: 3-hour UTC")
    print(f"timestamps: {len(plan)}")
    print(f"final_outputs: {output_count}")
    if plan:
        print(f"first_local: {plan[0].local_dt.isoformat()}")
        print(f"last_local: {plan[-1].local_dt.isoformat()}")
    if config.mode == "average":
        print(f"average_output: {_average_output_path(config)}")
        print(f"keep_intermediate: {config.keep_intermediate}")
    else:
        print(f"hourly_output_dir: {config.output_dir / 'hourly'}")


def _run_gdastool(config: Config, item: TimestampPlan) -> None:
    item.output_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        sys.executable,
        str(GDASTOOL),
        "-t",
        str(item.epoch),
        "-o",
        str(item.output_path),
        "-p",
        str(config.cache_dir),
        "-m",
        "0.0",
        "-M",
        "0.0",
        "-c",
        f"{config.latitude:.10f}",
        f"{config.longitude_gdas:.10f}",
    ]
    subprocess.run(cmd, cwd=str(REPO_ROOT), check=True)


def _remove_intermediates(config: Config, plan: list[TimestampPlan]) -> None:
    touched_dirs: set[Path] = set()
    for item in plan:
        item.output_path.unlink(missing_ok=True)
        touched_dirs.add(item.output_path.parent)

    for directory in sorted(touched_dirs, key=lambda path: len(path.parts), reverse=True):
        current = directory
        while current != config.tmp_dir.parent and current.is_relative_to(config.tmp_dir):
            try:
                current.rmdir()
            except OSError:
                break
            current = current.parent


def run(config_path: Path, dry_run: bool) -> int:
    config = _load_config(config_path)
    if not GDASTOOL.is_file():
        _die(f"gdastool not found: {GDASTOOL}")
    plan = _build_plan(config)
    if not plan:
        _die("date range produced no timestamps")
    _check_native_gdas_grid(plan)
    _check_outputs(config, plan, fail_on_existing=not dry_run)
    _print_plan(config, plan)
    if dry_run:
        return 0

    config.output_dir.mkdir(parents=True, exist_ok=True)
    config.tmp_dir.mkdir(parents=True, exist_ok=True)
    config.cache_dir.mkdir(parents=True, exist_ok=True)

    for index, item in enumerate(plan, start=1):
        print(
            f"[{index}/{len(plan)}] gdastool {item.local_dt.isoformat()} "
            f"-> {item.output_path}"
        )
        _run_gdastool(config, item)

    if config.mode == "average":
        average_output = _average_output_path(config)
        rows = build_average([item.output_path for item in plan])
        model_id = f"{config.site_slug}_{config.start_date:%Y%m%d}_{config.end_date:%Y%m%d}"
        write_profile(average_output, model_id, rows)
        print(f"Wrote {average_output} from {len(plan)} profiles")
        if not config.keep_intermediate:
            _remove_intermediates(config, plan)
            print("Removed intermediates generated by this run")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Run local JSON gdastool workflow.")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("config", type=Path)
    args = parser.parse_args()
    return run(args.config, args.dry_run)


if __name__ == "__main__":
    raise SystemExit(main())

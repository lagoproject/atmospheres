#!/usr/bin/env python3
"""Build averaged repository-style atmospheric profiles from gdastool outputs."""

from __future__ import annotations

import argparse
import math
from pathlib import Path


ALTITUDE_KM = (
    [float(i) for i in range(0, 25)]
    + [25.0 + 2.5 * i for i in range(10)]
    + [50.0 + 5.0 * i for i in range(15)]
)


def _load_atm_coefficients(path: Path) -> list[list[float]]:
    rows: list[list[float]] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            rows.append([float(value) for value in stripped.split()])
            if len(rows) == 4:
                break
    if len(rows) != 4:
        raise ValueError(f"{path}: expected at least four numeric coefficient rows")
    if any(len(row) < 5 for row in rows):
        raise ValueError(f"{path}: coefficient rows must contain five columns")
    return rows


def _layer(height_cm: float, atm: list[list[float]]) -> int:
    layer = 4
    for index in range(1, 5):
        if height_cm < atm[0][index]:
            layer = index - 1
            break
    return layer


def _depth(height_cm: float, atm: list[list[float]]) -> float:
    layer = _layer(height_cm, atm)
    if layer == 4:
        return atm[1][layer] - atm[2][layer] * height_cm / atm[3][layer]
    return atm[1][layer] + atm[2][layer] * math.exp(-height_cm / atm[3][layer])


def _density(height_cm: float, atm: list[list[float]]) -> float:
    layer = _layer(height_cm, atm)
    if layer == 4:
        if height_cm == 0:
            return 1e-5
        return (atm[2][layer] / atm[3][layer]) * (atm[0][layer] / height_cm)
    return atm[2][layer] * math.exp(-height_cm / atm[3][layer]) / atm[3][layer]


def build_average(input_paths: list[Path]) -> list[tuple[float, float, float, float]]:
    if not input_paths:
        raise ValueError("at least one instantaneous profile is required")

    rho = [0.0 for _ in ALTITUDE_KM]
    thick = [0.0 for _ in ALTITUDE_KM]
    refractivity = [0.0 for _ in ALTITUDE_KM]

    for path in input_paths:
        atm = _load_atm_coefficients(path)
        for index, altitude_km in enumerate(ALTITUDE_KM):
            height_cm = altitude_km * 1.0e5
            rho[index] += _density(height_cm, atm)
            thick[index] += _depth(height_cm, atm)
            refractivity[index] += 3.0e-3

    count = float(len(input_paths))
    rows: list[tuple[float, float, float, float]] = []
    for index, altitude_km in enumerate(ALTITUDE_KM):
        r_value = rho[index] / count
        t_value = thick[index] / count
        n_value = refractivity[index] / count
        if r_value < 0:
            r_value = 1e-5
        if t_value < 0:
            t_value = 1e-5
        if n_value < 0:
            n_value = 1e-5
        rows.append((altitude_km, r_value, t_value, n_value))

    last_altitude, last_rho, _, last_n = rows[-1]
    rows[-1] = (last_altitude, last_rho, 0.0, last_n)
    return rows


def write_profile(
    output_path: Path,
    model_id: str,
    rows: list[tuple[float, float, float, float]],
) -> None:
    if output_path.exists():
        raise FileExistsError(f"refusing to overwrite existing output: {output_path}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as handle:
        handle.write(f"# Atmospheric Model {model_id}\n")
        handle.write("# Col. #1          #2           #3            #4\n")
        handle.write("# Alt [km]    rho [g/cm^3] thick [g/cm^2]    n-1\n")
        for altitude_km, rho, thick, refractivity in rows:
            handle.write(
                f"{altitude_km:.5E} {rho:.5E} {thick:.5E} {refractivity:.5E}\n"
            )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Average gdastool instantaneous atmosphere files."
    )
    parser.add_argument("--model-id", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("profiles", nargs="+", type=Path)
    args = parser.parse_args()

    rows = build_average(args.profiles)
    write_profile(args.output, args.model_id, rows)
    print(f"Wrote {args.output} from {len(args.profiles)} profiles")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

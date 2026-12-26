#!/usr/bin/env python3
"""Verify reproduced CSF blade geometry against reference results."""

import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--projection",
        choices=("affine", "projected"),
        default="affine",
    )
    parser.add_argument("--models", type=Path)
    args = parser.parse_args()

    expected = ROOT / "expected" / args.projection
    actual = args.models or (
        ROOT / "reproduced" / args.projection / "composite_final"
    )

    ref = json.loads((expected / "status.json").read_text())
    got = json.loads((actual / "status.json").read_text())

    for key in (
        "complete", "intervals", "passed", "failed",
        "junctions", "vertices", "source_sha256",
        "retry_samples", "retry_max_refine",
    ):
        require(ref[key] == got[key], f"Status mismatch: {key}")
        print(f"PASS: {key} = {got[key]}")

    require(
        got.get("projection", "projected") == args.projection,
        "Projection mismatch",
    )

    require(
        got.get("retry_geometry_method", got["method"]) == "boolean",
        "Geometry method mismatch",
    )

    require(
        read_csv(expected / "segments.csv")
        == read_csv(actual / "segments.csv"),
        "Accepted segment manifest mismatch",
    )
    print("PASS: Accepted segment manifest")

    reference = read_csv(expected / "audit.csv")
    reproduced = read_csv(actual / "audit.csv")

    require(len(reference) == len(reproduced), "Audit length mismatch")

    fields = (
        "file", "s0", "s1", "z0_m", "z1_m",
        "active_layers", "domains", "method0", "method1",
        "status", "reason",
    )

    for a, b in zip(reference, reproduced):
        for key in fields:
            require(
                a[key] == b[key],
                f"Audit mismatch: {a['file']} / {key}",
            )

        if a["status"] == "PASS":
            for key in ("max_overlap_m2", "max_outside_m2"):
                require(
                    math.isclose(
                        float(a[key]),
                        float(b[key]),
                        rel_tol=1e-6,
                        abs_tol=1e-9,
                    ),
                    f"Numerical mismatch: {a['file']} / {key}",
                )

            require(
                (actual / b["file"]).is_file(),
                f"Missing CSF model: {b['file']}",
            )

    print("PASS: Interval topology and acceptance")
    print("PASS: Geometric audit indicators")

    reference_joints = read_csv(expected / "junctions.csv")
    actual_joints = read_csv(actual / "junctions.csv")

    require(
        len(reference_joints) == len(actual_joints),
        "Junction count mismatch",
    )

    for a, b in zip(reference_joints, actual_joints):
        require(a.keys() == b.keys(), "Junction schema mismatch")

        for key in a:
            if a[key] == b[key]:
                continue

            try:
                equal = math.isclose(
                    float(a[key]),
                    float(b[key]),
                    rel_tol=1e-6,
                    abs_tol=1e-9,
                )
            except (ValueError, TypeError):
                equal = False

            require(equal, f"Junction mismatch: {key}")

    print("PASS: Junction audit")

    covered = math.fsum(
        float(row["z1_m"]) - float(row["z0_m"])
        for row in reproduced
        if row["status"] == "PASS"
    )

    print(f"Covered length: {covered:.9f} m")
    print(f"Missing length: {117.0 - covered:.9f} m")
    print(f"Coverage: {100.0 * covered / 117.0:.6f}%")

    print("\nREPRODUCIBILITY CHECK: PASS")
    print("Geometry only; no structural validation.")


if __name__ == "__main__":
    main()

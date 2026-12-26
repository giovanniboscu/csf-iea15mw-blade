#!/usr/bin/env python3
"""Reproduce the IEA-15-240-RWT CSF blade geometry."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SCRIPTS = ROOT / "scripts"
SOURCE = ROOT / "source"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument(
        "--projection",
        choices=("affine", "projected"),
        default="affine",
    )
    args = parser.parse_args()

    if args.workers < 1:
        parser.error("--workers must be positive")

    output = ROOT / "reproduced" / args.projection

    if output.exists():
        raise FileExistsError(
            f"Output already exists: {output}"
        )

    output.mkdir(parents=True)

    env = os.environ.copy()

    for key in list(env):
        if key.startswith("CSF_BLADE_"):
            del env[key]

    env["CSF_BLADE_PROJECTION"] = args.projection
    env["CSF_BLADE_GEOMETRY_METHOD"] = "boolean"
    env["OPENBLAS_NUM_THREADS"] = "1"

    def run(title, command, allowed=(0,)):
        print(f"\n=== {title} ===", flush=True)
        result = subprocess.run(
            [str(x) for x in command],
            cwd=ROOT,
            env=env,
        )
        if result.returncode not in allowed:
            raise RuntimeError(
                f"{title}: exit code {result.returncode}"
            )

    def script(name, *arguments):
        return [sys.executable, SCRIPTS / name, *arguments]

    knots = SOURCE / "adaptive_0.1pct_knots.csv"

    run(
        "1. Download and verify original source",
        ["bash", ROOT / "download_source.sh"],
    )

    run(
        "2. Generate blade geometry and adaptive knots",
        script(
            "blade_geometry.py",
            "--model", SOURCE / "IEA-15-240-RWT.yaml",
            "--output", SOURCE,
            "--points", "241",
            "--method", "rthick",
        ),
    )

    run(
        "3. Generate CSF reference envelope",
        script(
            "generate_csf.py",
            "--knots", knots,
            "--vertices", "240",
            "--method", "rthick",
            "--output", output / "reference",
        ),
    )

    run(
        "4. Generate composite blade",
        script(
            "build_blade.py",
            "--workers", args.workers,
            "--vertices", "240",
            "--knots", knots,
            "--output", output / "composite",
            "--no-compare",
        ),
        allowed=(0, 2),
    )

    for number, source, destination in (
        (5, "composite", "composite_refined"),
        (6, "composite_refined", "composite_final"),
    ):
        run(
            f"{number}. Refine rejected intervals",
            script(
                "retry_composite_intervals.py",
                "--models", output / source,
                "--output", output / destination,
                "--workers", args.workers,
                "--samples", "101",
                "--max-refine", "4",
            ),
            allowed=(0, 2),
        )

    run(
        "7. Load and validate accepted CSF segments",
        script(
            "load_composite_blocks_sections.py",
            "--models", output / "composite_final",
            "--workers", "1",
        ),
    )

    print("\nREPRODUCTION PIPELINE FINISHED")
    print("Projection:", args.projection)
    print("Results:", output / "composite_final")
    print("Reference comparison must still be performed.")
    print("Geometry only; rejected intervals are not filled.")


if __name__ == "__main__":
    main()

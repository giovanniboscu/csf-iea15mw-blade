"""Reproduce the staged IEA 15 MW composite geometry from original source data."""
from pathlib import Path
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
from blade_projection import projection_mode

ROOT = Path(__file__).resolve().parent.parent


def run(script, *args, legacy=False, merge=False, allow_partial=False):
    env = os.environ.copy()
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["CSF_BLADE_LEGACY_WEB_CLIP"] = "1" if legacy else "0"
    env["CSF_BLADE_DISABLE_LAYER_MERGE"] = "0" if merge else "1"
    cmd = [sys.executable, str(ROOT / "scripts" / script), *map(str, args)]
    print("\n>>>", subprocess.list2cmdline(cmd), flush=True)
    result = subprocess.run(cmd, cwd=ROOT, env=env)
    if result.returncode not in ((0, 2) if allow_partial else (0,)):
        raise RuntimeError(f"{script} failed: exit code {result.returncode}")


def status(path):
    return json.loads((path / "status.json").read_text())


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def compare(output, expected):
    actual, ref = status(output), status(expected)
    keys = ("complete", "intervals", "passed", "failed", "junctions",
            "source_sha256", "vertices", "samples", "method")
    diffs = []
    actual_projection = actual.get("projection", "projected")
    ref_projection = ref.get("projection", "projected")
    if actual_projection != ref_projection:
        diffs.append(f"projection: actual={actual_projection!r}, "
                     f"expected={ref_projection!r}")
    for key in keys:
        if actual.get(key) != ref.get(key):
            diffs.append(f"{key}: actual={actual.get(key)!r}, expected={ref.get(key)!r}")
    # Compare interval identity, geometry domain counts and accepted/rejected state.
    # This is not a byte-for-byte comparison of YAML vertex arrays.
    fields = {
        "segments.csv": ("file","s0","s1","z0_m","z1_m","active_layers","domains"),
        "audit.csv": ("file","s0","s1","z0_m","z1_m","active_layers","domains","status"),
        "junctions.csv": ("z_m","status","changed_layers"),
    }
    numeric = {"s0", "s1", "z0_m", "z1_m", "z_m"}
    for name, columns in fields.items():
        def signature(path):
            return [tuple(float(r[k]) if k in numeric else r[k] for k in columns)
                    for r in rows(path)]
        if signature(output / name) != signature(expected / name):
            diffs.append(f"{name}: interval/junction records differ")
    return diffs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--output", type=Path, default=ROOT / "composite")
    parser.add_argument("--knots", type=Path, default=ROOT / "source/adaptive_0.1pct_knots.csv")
    parser.add_argument("--vertices", type=int, default=240)
    parser.add_argument("--expected", type=Path, default=ROOT / "expected")
    parser.add_argument("--no-compare", action="store_true", help="For a changed discretization")
    parser.add_argument("--keep-work", action="store_true")
    parser.add_argument("--plan-only", action="store_true")
    a = parser.parse_args()
    projection = projection_mode()
    print(f"Projection convention: {projection}", flush=True)
    if a.workers < 1 or a.vertices < 8:
        parser.error("Invalid workers or vertices")
    output = a.output.resolve()
    knots = a.knots.resolve()
    expected = a.expected.resolve()
    common = ["--knots", knots, "--vertices", a.vertices]
    run("import_reinforcements.py")
    if a.plan_only:
        run("generate_composite_blade.py", *common, "--plan-only", legacy=True)
        return 0
    if output.exists():
        parser.error(f"Output already exists: {output}")
    if not a.no_compare and not all((expected/n).is_file() for n in
                                     ("status.json","segments.csv","audit.csv","junctions.csv")):
        parser.error(f"Missing reference reports at {expected}")
    output.parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=".blade-build-", dir=output.parent))
    try:
        # Keep the original algorithm order: strict initial geometry, topology
        # retries, numerical web-clipping fix, and finally same-layer merging.
        current = work / "initial"
        run("generate_composite_blade.py", *common, "--workers", a.workers,
            "--samples", 11, "--max-refine", 1, "--output", current,
            legacy=True, allow_partial=True)
        print("Initial:", status(current)["passed"], "accepted", flush=True)
        stages = (
            ("topology1", 21, 1, True, False),
            ("topology2", 21, 2, True, False),
            ("web_clip", 21, 0, False, False),
            ("layer_merge", 101, 0, False, True),
        )
        for name, samples, refine, legacy, merge in stages:
            following = work / name
            run("retry_composite_intervals.py", "--models", current,
                "--output", following, "--workers", a.workers,
                "--samples", samples, "--max-refine", refine,
                legacy=legacy, merge=merge, allow_partial=True)
            st = status(following)
            print(f"{name}: {st['passed']}/{st['intervals']} accepted; {st['failed']} rejected",
                  flush=True)
            if not a.keep_work:
                shutil.rmtree(current)
            current = following
        # Verify the generated accepted blocks using the existing native loader.
        run("load_composite_blocks_sections.py", "--models", current,
            "--workers", 1)
        current.rename(output)
        differences = [] if a.no_compare else compare(output, expected)
        if differences:
            print("\nReference comparison: DIFFERENT")
            for item in differences:
                print(" -", item)
        elif not a.no_compare:
            print("\nReference comparison: MATCH (intervals, domain counts, junctions)")
        st = status(output)
        print(f"Output: {output}")
        print(f"Accepted: {st['passed']}; rejected: {st['failed']}; complete: {st['complete']}")
        if a.keep_work:
            print(f"Work directory: {work}")
        else:
            shutil.rmtree(work)
        return 3 if differences else 0
    except Exception:
        print(f"Build interrupted; intermediate files retained in {work}", file=sys.stderr)
        raise


if __name__ == "__main__":
    raise SystemExit(main())

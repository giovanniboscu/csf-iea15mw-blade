"""Load contiguous runs of accepted CSF composite trunks without filling gaps."""
from pathlib import Path
import argparse
import csv
import json
import math
from decimal import Decimal
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from csf.CSFStacked import CSFStacked
from csf.io.csf_reader import CSFReader
from load_composite_blade import section_groups, TOL

ROOT = Path(__file__).resolve().parent.parent


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def read_field(path):
    result = CSFReader().read_file(str(path))
    if not result.ok or result.field is None:
        raise ValueError(f"{path}: {result.issues}")
    return result.field


def read_manifest(directory):
    """Validate metadata without loading any segment geometry."""
    directory = Path(directory)
    status = json.loads((directory / "status.json").read_text())
    rows = read_rows(directory / "segments.csv")
    audit = read_rows(directory / "audit.csv")
    good = [r for r in audit if r["status"] == "PASS"]
    bad = [r for r in audit if r["status"] == "FAIL"]
    if not rows or len(rows) != status["passed"] or len(audit) != status["intervals"]:
        raise ValueError("Manifest count differs from status.json")
    if len(bad) != status["failed"] or len(good) != len(rows):
        raise ValueError("Audit and status disagree")
    fields = ("file", "s0", "s1", "z0_m", "z1_m", "active_layers", "domains")
    if any(any(a[k] != b[k] for k in fields) for a, b in zip(rows, good)):
        raise ValueError("Accepted manifest differs from audit")
    if float(audit[0]["s0"]) != 0.0 or float(audit[-1]["s1"]) != 1.0:
        raise ValueError("Audit does not cover the full source span")
    if any(float(r["s1"]) <= float(r["s0"]) or float(r["z1_m"]) <= float(r["z0_m"]) for r in audit):
        raise ValueError("Nonpositive interval")
    if any(float(a["s1"]) != float(b["s0"]) or float(a["z1_m"]) != float(b["z0_m"]) for a, b in zip(audit, audit[1:])):
        raise ValueError("Audit has missing or unordered intervals")

    return directory, status, rows, audit, bad


def load_blocks(directory, workers=1, zmin=None, zmax=None):
    # Return one native CSFStacked object for each proven contiguous run.
    directory, status, rows, audit, bad = read_manifest(directory)

    if zmin is not None or zmax is not None:
        lo = float(audit[0]["z0_m"])
        hi = float(audit[-1]["z1_m"])

        if (zmin is None or zmax is None or not math.isfinite(zmin)
                or not math.isfinite(zmax) or not lo <= zmin < zmax <= hi):
            raise ValueError(f"Require {lo:g} <= zmin < zmax <= {hi:g}")

        # Select whole trunks with a positive-length intersection.
        audit = [
            r for r in audit
            if float(r["z1_m"]) > zmin and float(r["z0_m"]) < zmax
        ]

        rows = [r for r in audit if r["status"] == "PASS"]
        bad = [r for r in audit if r["status"] == "FAIL"]

        if not rows:
            raise ValueError("No accepted trunks in the requested interval")

        print(f"Requested Z range: [{zmin:g}, {zmax:g}] m")
        print(
            f"Whole-trunk audit span: [{float(audit[0]['z0_m']):.9f}, "
            f"{float(audit[-1]['z1_m']):.9f}] m"
        )

        print(f"Selected {len(rows)} of {status['passed']} accepted trunks.")
        print("Whole trunks only; no clipping or filling of gaps.")

    stacks = []
    previous = None
    ordinary = transitions = 0
    bounds = status["source_transitions"]
    paths = [directory / r["file"] for r in rows]

    def append_loaded(loaded):
        nonlocal previous, ordinary, transitions
        for i, (row, field) in enumerate(zip(rows, loaded), 1):
            z0, z1 = float(row["z0_m"]), float(row["z1_m"])
            s0, s1 = float(row["s0"]), float(row["s1"])
            if (field.s0.z, field.s1.z) != (z0, z1):
                raise ValueError(f"{row['file']}: manifest z mismatch")
            start, end = section_groups(field.s0), section_groups(field.s1)
            active = set(row["active_layers"].split(";"))
            if set(start) != active or set(end) != active:
                raise ValueError(f"{row['file']}: source layer mismatch")
            count = int(row["domains"])
            if len(field.s0.polygons) != count or len(field.s1.polygons) != count:
                raise ValueError(f"{row['file']}: domain count mismatch")
            if previous is None or s0 > previous[0]:
                if previous is not None and z0 <= previous[1]:
                    raise ValueError("Inconsistent gap")
                stacks.append(CSFStacked())
            else:
                last_s, last_z, last = previous
                if s0 != last_s or z0 != last_z:
                    raise ValueError("Overlapping or inconsistent consecutive trunks")
                changed = set(last) ^ set(start)
                if changed:
                    if not all(name in bounds and s0 in bounds[name] for name in changed):
                        raise ValueError(f"Unexpected layer transition at z={z0}")
                    transitions += 1
                else:
                    diff = max(last[n].symmetric_difference(start[n]).area for n in start)
                    if diff > TOL:
                        raise ValueError(f"Geometrically inconsistent junction at z={z0}: {diff} m²")
                    ordinary += 1
            stacks[-1].append(field)
            previous = (s1, z1, end)
            if i % 10 == 0 or i == len(rows):
                print(f"Loaded {i}/{len(rows)} accepted trunks...", flush=True)

    if workers == 1:
        append_loaded(map(read_field, paths))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            append_loaded(pool.map(read_field, paths, chunksize=1))

    covered = 0.0
    print(f"Loaded {len(rows)} CSF YAML files into {len(stacks)} independent CSFStacked blocks.")
    for i, stack in enumerate(stacks, 1):
        stack.validate_contiguity()
        lo, hi = stack.segments[0].z_start, stack.segments[-1].z_end
        covered += hi - lo
        print(f"Block {i}: [{lo:.9f}, {hi:.9f}] m, {len(stack.segments)} trunks")
    total = float(audit[-1]["z1_m"]) - float(audit[0]["z0_m"])
    missing = sum(float(r["z1_m"]) - float(r["z0_m"]) for r in bad)
    if abs(covered + missing - total) > 1e-8:
        raise ValueError("Covered and rejected lengths do not account for the full span")
    print(f"Covered length: {covered:.9f} / {total:.9f} m ({100 * covered / total:.4f}%)")
    print(f"Missing length: {missing:.9f} m in {len(bad)} rejected intervals.")
    print(f"Verified {ordinary} ordinary junctions and {transitions} prescribed layer transitions.")
    print("Geometry only. No gap filled, no structural analysis performed.")
    return stacks


def plot_blocks(stacks, line_percent=5, aspect_z=0.35, separate=False, solid=False,
                line_width=0.02, line_alpha=None):
    """Use CSF's native renderer for each block; combine native wire lines if requested."""
    import numpy as np
    import matplotlib.pyplot as plt
    if separate:
        for i, stack in enumerate(stacks, 1):
            stack.plot_volume_3d_global(
                title=f"IEA 15 MW composite blade - block {i}/{len(stacks)}",
                wire=not solid, colors=False, line_percent=line_percent, line_width=line_width,
                box_aspect_scale=(1.0, 1.0, aspect_z),
            )
        return None

    fig = plt.figure(figsize=(12, 8))
    ax = fig.add_subplot(111, projection="3d")
    lower = np.full(3, np.inf)
    upper = np.full(3, -np.inf)
    for i, stack in enumerate(stacks, 1):
        native = stack.plot_volume_3d_global(
            title=f"CSF block {i}", wire=True, colors=True,
            line_percent=line_percent, line_width=line_width,
        )
        for line in native.get_lines():
            xyz = tuple(np.asarray(v, dtype=float) for v in line.get_data_3d())
            if not all(np.isfinite(v).any() for v in xyz):
                continue
            lower = np.minimum(lower, [np.nanmin(v) for v in xyz])
            upper = np.maximum(upper, [np.nanmax(v) for v in xyz])
            ax.plot(*xyz, color=line.get_color(),
                    linewidth=line.get_linewidth(), alpha=line_alpha)
        plt.close(native.figure)
    span = np.maximum(upper - lower, 1e-12)
    for i, lim in enumerate((ax.set_xlim, ax.set_ylim, ax.set_zlim)):
        lim(lower[i] - 0.05 * span[i], upper[i] + 0.05 * span[i])
    ax.set_box_aspect((span[0], span[1], span[2] * aspect_z))
    ax.view_init(elev=18, azim=120)
    ax.set_xlabel("X [m]")
    ax.set_ylabel("Y [m]")
    ax.set_zlabel("Z [m]")
    ax.set_title(f"IEA 15 MW composite blade - {len(stacks)} contiguous CSFStacked blocks")
    return ax


def section_at(stacks, z):
    """Return the block and its native section properties, or None in a gap."""
    for i, stack in enumerate(stacks, 1):
        lo = stack.segments[0].z_start
        hi = stack.segments[-1].z_end
        if lo <= z <= hi:
            return i, stack.section_full_analysis(z)
    return None, None


def print_section_properties(stacks, stations, show_sections=False, legend=False):
    """Print a CSV-style list of all native properties, one row per station."""
    keys = ("A", "Cx", "Cy", "Ix", "Iy", "Ixy", "Ip", "Wx", "Wy",
            "K_torsion", "Q_na", "J_sv_cell", "J_sv_wall", "J_s_vroark",
            "J_s_vroark_fidelity", "I1", "I2", "theta_rad", "theta_deg",
            "rx", "ry")
    import sys
    writer = csv.writer(sys.stdout, lineterminator="\n")
    print("\nSection properties (coordinates in m; geometry only):")
    writer.writerow(("z_m", "block", "status", *keys))
    for z in stations:
        block, properties = section_at(stacks, z)
        if properties is None:
            writer.writerow((f"{z:.12g}", "", "UNAVAILABLE", *([""] * len(keys))))
        else:
            writer.writerow((f"{z:.12g}", block, "OK",
                             *(f"{properties[k]:.9e}" for k in keys)))
            if show_sections:
                import matplotlib.pyplot as plt
                _, ax = plt.subplots(figsize=(16, 8) if legend else (7, 7))
                stacks[block - 1].plot_section_2d(
                    z, show_ids=legend, show_weights=legend,
                    show_vertex_ids=False, show_legenda=legend,
                    title=f"Blade section - block {block};", ax=ax,
                )
                ax.set_xlabel("X [m]")
                ax.set_ylabel("Y [m]")


def station_range(xi, xf, step):
    """Generate an increasing grid and include xf if the last step is shorter."""
    start, stop, delta = map(lambda x: Decimal(str(x)), (xi, xf, step))
    q = start
    while q <= stop:
        yield float(q)
        if q == stop:
            return
        q += delta
    yield float(stop)


def create_section_selector(models, cache_size=None):
    """Share the validated selective loader between batch and interactive views."""
    directory, status, rows, audit, _ = read_manifest(models)
    bounds = status["source_transitions"]

    indexed = []
    previous = None
    block = 0

    for row in rows:
        if previous is None or float(row["s0"]) > float(previous["s1"]):
            block += 1
        indexed.append((block, row))
        previous = row

    @lru_cache(maxsize=cache_size)
    def load_selected(name):
        row = by_name[name]
        field = read_field(directory / name)

        if (field.s0.z, field.s1.z) != (
            float(row["z0_m"]), float(row["z1_m"])
        ):
            raise ValueError(f"{name}: manifest z mismatch")

        start = section_groups(field.s0)
        end = section_groups(field.s1)
        active = set(row["active_layers"].split(";"))

        if set(start) != active or set(end) != active:
            raise ValueError(f"{name}: source layer mismatch")

        count = int(row["domains"])
        if len(field.s0.polygons) != count or len(field.s1.polygons) != count:
            raise ValueError(f"{name}: domain count mismatch")

        return field, start, end

    by_name = {row["file"]: row for row in rows}

    def select(z):
        matches = [
            (i, row) for i, row in indexed
            if float(row["z0_m"]) <= z <= float(row["z1_m"])
        ]
        if not matches:
            return None

        block_id = matches[0][0]
        if any(i != block_id for i, _ in matches):
            raise ValueError(f"Ambiguous block at z={z}")

        stack = CSFStacked()
        previous = None

        for _, row in matches:
            field, start, end = load_selected(row["file"])
            if previous is not None:
                last_row, last = previous
                s0 = float(row["s0"])

                if (float(last_row["s1"]), float(last_row["z1_m"])) != (
                    s0, float(row["z0_m"])
                ):
                    raise ValueError(f"Noncontiguous selected trunks at z={z}")

                changed = set(last) ^ set(start)
                if changed:
                    if not all(name in bounds and s0 in bounds[name] for name in changed):
                        raise ValueError(f"Unexpected layer transition at z={z}")
                else:
                    diff = max(last[n].symmetric_difference(start[n]).area for n in start)
                    if diff > TOL:
                        raise ValueError(f"Inconsistent junction at z={z}: {diff} m²")

            stack.append(field)
            previous = (row, end)

        stack.validate_contiguity()
        return block_id, stack, len(matches)

    span = (float(audit[0]["z0_m"]), float(audit[-1]["z1_m"]))
    return select, load_selected.cache_info, len(rows), span


def plot_fast_sections(models, stations, show_sections, save_sections, legend):
    """Plot selected sections without loading or analysing the entire blade."""
    import matplotlib.pyplot as plt

    select, cache_info, total, _ = create_section_selector(models)

    if save_sections is not None:
        save_sections.mkdir(parents=True, exist_ok=True)

    for z in stations:
        result = select(z)
        if result is None:
            print(f"Z={z:g} m: UNAVAILABLE (gap or outside model)")
            continue

        block_id, stack, count = result
        fig, ax = plt.subplots(figsize=(16, 8) if legend else (7, 7))

        stack.plot_section_2d(
            z, show_ids=legend, show_weights=legend,
            show_vertex_ids=False, show_legenda=legend,
            title=f"Blade section - block {block_id};", ax=ax,
        )

        ax.set_xlabel("X [m]")
        ax.set_ylabel("Y [m]")

        print(f"Z={z:g} m: block {block_id}; {count} selected trunk(s)")

        if save_sections is not None:
            filename = save_sections / f"section_z_{z:.12g}m.webp"
            fig.savefig(filename, format="webp", dpi=100,
                        pil_kwargs={"lossless": True, "method": 6})
            print(f"Saved: {filename}")

        if not show_sections:
            plt.close(fig)

    print(f"Loaded {cache_info().misses}/{total} accepted YAML files.")
    print("Selected sections only; no full geometry or property verification.")

    if show_sections:
        plt.show()


def explore_sections(models, initial, destination, legend):
    """Interactive section browser with selective loading and clean WebP export."""
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Slider, TextBox, Button, CheckButtons

    select, cache_info, total, span = create_section_selector(models, cache_size=32)
    lo, hi = span
    z0 = lo if initial is None else initial

    if not lo <= z0 <= hi:
        raise ValueError(f"Initial station must be within [{lo}, {hi}] m")

    fig = plt.figure(figsize=(12, 9))
    ax = fig.add_axes([0.09, 0.29, 0.82, 0.65])

    slider = Slider(
        fig.add_axes([0.13, 0.19, 0.72, 0.035]),
        "Z [m]", lo, hi, valinit=z0, valfmt="%.3f"
    )

    entry = TextBox(
        fig.add_axes([0.17, 0.115, 0.18, 0.045]),
        "Z [m] ", initial=f"{z0:.12g}"
    )

    check = CheckButtons(
        fig.add_axes([0.43, 0.103, 0.18, 0.068]),
        ["Legend"], [legend]
    )

    save = Button(
        fig.add_axes([0.72, 0.115, 0.18, 0.045]),
        "Save WebP"
    )

    message = fig.text(0.5, 0.06, "", ha="center", fontsize=9)
    state = {"z": None, "result": None}

    def set_message(text):
        message.set_text(text)
        fig.canvas.draw_idle()

    def sync_controls(z):
        for widget, setter, value in (
            (slider, slider.set_val, z),
            (entry, entry.set_val, f"{z:.12g}"),
        ):
            old = widget.eventson
            widget.eventson = False
            try:
                setter(value)
            finally:
                widget.eventson = old

    def draw_section(target, selected, z, show_legend):
        block_id, stack, _ = selected
        stack.plot_section_2d(
            z, show_ids=show_legend, show_weights=show_legend,
            show_vertex_ids=False, show_legenda=show_legend,
            title=f"Blade section - block {block_id};", ax=target,
        )
        target.set_xlabel("X [m]")
        target.set_ylabel("Y [m]")

    def render(z, force=False):
        if not math.isfinite(z) or not lo <= z <= hi:
            set_message(f"Enter a station between {lo:g} and {hi:g} m")
            return

        if z == state["z"] and not force:
            return

        sync_controls(z)
        ax.clear()
        state.update(z=z, result=None)

        try:
            result = select(z)

            if result is None:
                ax.set_title(f"Z = {z:g} m - unavailable")
                set_message("No accepted geometry at this station; no gap filled.")
                return

            draw_section(ax, result, z, check.get_status()[0])
            state["result"] = result
            block_id, _, count = result

            set_message(
                f"Z = {z:g} m | Block {block_id} | {count} trunk(s) | "
                f"YAML cached: {cache_info().currsize}/32"
            )

        except Exception as exc:
            ax.clear()
            ax.set_title(f"Z = {z:g} m - error")
            set_message(str(exc))
            print(f"Section error: {exc}")

    def on_release(event):
        if slider.val != state["z"]:
            render(float(slider.val))

    def on_entry(value):
        try:
            z = float(value.strip().replace(",", "."))
        except ValueError:
            set_message("Enter a numerical station in metres.")
            return

        render(z)

    def on_save(event):
        result = state["result"]

        if result is None:
            set_message("No available section to save.")
            return

        z = state["z"]
        show_legend = check.get_status()[0]

        export_fig, export_ax = plt.subplots(
            figsize=(16, 8) if show_legend else (7, 7)
        )

        try:
            draw_section(export_ax, result, z, show_legend)
            destination.mkdir(parents=True, exist_ok=True)
            filename = destination / f"section_z_{z:.12g}m.webp"

            export_fig.savefig(
                filename, format="webp", dpi=100,
                pil_kwargs={"lossless": True, "method": 6}
            )

            print(f"Saved: {filename}")
            set_message(f"Saved: {filename.name}")

        except Exception as exc:
            set_message(f"Save failed: {exc}")

        finally:
            plt.close(export_fig)

    fig.canvas.mpl_connect("button_release_event", on_release)
    entry.on_submit(on_entry)
    check.on_clicked(lambda _: render(state["z"], force=True))
    save.on_clicked(on_save)

    render(z0)
    plt.show()

    print(f"Interactive session: {cache_info().misses} YAML loads; {total} available.")
    print("Selected sections only; no full geometry or property verification.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", type=Path, default=ROOT / "composite")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--zmin", type=float,
                        help="Lower Z limit for selecting whole 3D trunks")
    parser.add_argument("--zmax", type=float,
                        help="Upper Z limit for selecting whole 3D trunks")
    parser.add_argument("--show", action="store_true")
    parser.add_argument("--save", type=Path, help="Save a combined wireframe figure")
    parser.add_argument("--separate", action="store_true", help="Native figure for every block")
    parser.add_argument("--solid", action="store_true", help="Native solid rendering; requires --separate")
    parser.add_argument("--line-percent", type=float, default=5)
    parser.add_argument("--line-width", type=float, default=0.02,
                        help="3D wireframe line width in points")
    parser.add_argument("--line-alpha", type=float, default=None,
                        help="Combined 3D wireframe opacity (0 to 1)")
    parser.add_argument("--aspect-z", type=float, default=0.35, help="Display aspect only; does not change model coordinates")
    parser.add_argument("--z", "--x", dest="z", type=float, nargs="+", metavar="Z",
                        help="Print native CSF section properties at global stations in metres")
    parser.add_argument("--xi", type=float, help="Initial longitudinal station in m")
    parser.add_argument("--xf", type=float, help="Final longitudinal station in m")
    parser.add_argument("--step", type=float, help="Station spacing in m")
    parser.add_argument("--interactive", action="store_true",
                        help="Explore sections with a slider and export WebP images")
    parser.add_argument("--fast-sections", action="store_true",
                        help="Load only trunks containing requested stations; skip full analysis")
    parser.add_argument("--save-sections", type=Path,
                        help="WebP output directory for fast or interactive sections")
    parser.add_argument("--show-sections", action="store_true",
                        help="Plot a native CSF 2D section at every requested valid station")
    parser.add_argument("--legend", action=argparse.BooleanOptionalAction, default=False,
                        help="Show polygon legend and IDs in each 2D section")
    args = parser.parse_args()
    range_args = (args.xi, args.xf, args.step)
    has_range = any(v is not None for v in range_args)
    if has_range:
        if args.z is not None:
            parser.error("Use either --z/--x or --xi --xf --step")
        if not all(v is not None and math.isfinite(v) for v in range_args):
            parser.error("--xi, --xf and --step must all be finite numbers")
        if args.step <= 0 or args.xf < args.xi:
            parser.error("Require step > 0 and xf >= xi")
    elif args.z is not None and not all(math.isfinite(z) for z in args.z):
        parser.error("Stations must be finite")
    if args.show_sections and not (has_range or args.z is not None):
        parser.error("--show-sections requires a station range or --z/--x")
    if args.legend and not (args.show_sections or args.save_sections or args.interactive):
        parser.error("--legend requires section figures")
    if not 0 < args.line_width < float("inf"):
        parser.error("--line-width must be positive and finite")
    if args.line_alpha is not None:
        if not 0 <= args.line_alpha <= 1:
            parser.error("--line-alpha must be between 0 and 1")
        if args.separate:
            parser.error("--line-alpha requires combined rendering")

    if args.workers < 1 or not 0 <= args.line_percent <= 100 or args.aspect_z <= 0:
        parser.error("Invalid workers, line percentage or aspect ratio")
    if args.solid and not args.separate:
        parser.error("--solid requires --separate")
    if args.save and args.separate:
        parser.error("--save is for the combined figure")
    partial_3d = args.zmin is not None or args.zmax is not None

    if partial_3d:
        if (args.zmin is None or args.zmax is None
                or not math.isfinite(args.zmin) or not math.isfinite(args.zmax)
                or args.zmin >= args.zmax):
            parser.error("Provide finite --zmin and --zmax with zmin < zmax")

        if not (args.show or args.save):
            parser.error("A 3D range requires --show or --save")

        if (has_range or args.z is not None or args.show_sections
                or args.fast_sections or args.interactive or args.save_sections):
            parser.error("The 3D range cannot be combined with section modes")

    if args.interactive:
        if has_range or (args.z is not None and len(args.z) != 1):
            parser.error("--interactive accepts at most one initial --z")
        if args.show or args.save or args.separate or args.solid:
            parser.error("--interactive cannot be combined with 3D rendering")

        explore_sections(
            args.models, args.z[0] if args.z else None,
            args.save_sections or ROOT / "img", args.legend
        )
        return

    if args.save_sections and not args.fast_sections:
        parser.error("--save-sections requires --fast-sections")

    if args.fast_sections:
        if not (has_range or args.z is not None):
            parser.error("--fast-sections requires requested stations")
        if not (args.show_sections or args.save_sections):
            parser.error("--fast-sections requires --show-sections or --save-sections")
        if args.show or args.save or args.separate or args.solid:
            parser.error("--fast-sections cannot be combined with 3D rendering")

        stations = station_range(*range_args) if has_range else args.z
        plot_fast_sections(args.models, stations, args.show_sections,
                           args.save_sections, args.legend)
        return

    stacks = load_blocks(args.models, args.workers, args.zmin, args.zmax)
    if has_range:
        print_section_properties(stacks, station_range(args.xi, args.xf, args.step),
                                 args.show_sections, args.legend)
    elif args.z is not None:
        print_section_properties(stacks, args.z, args.show_sections, args.legend)
    if args.show or args.save:
        import matplotlib.pyplot as plt
        ax = plot_blocks(stacks, args.line_percent, args.aspect_z,
                         args.separate, args.solid,
                         line_width=args.line_width,
                         line_alpha=args.line_alpha)
        if partial_3d and ax is not None:
            lo = stacks[0].segments[0].z_start
            hi = stacks[-1].segments[-1].z_end
            ax.set_title(f"IEA 15 MW blade - Z = {lo:.3f} to {hi:.3f} m (whole trunks)")

        if args.save:
            args.save.parent.mkdir(parents=True, exist_ok=True)
            kwargs = {}

            if args.save.suffix.lower() == ".webp":
                kwargs = {
                    "format": "webp",
                    "pil_kwargs": {"lossless": True, "method": 6}
                }

            ax.figure.savefig(args.save, dpi=160, bbox_inches="tight", **kwargs)
            print(f"Saved figure: {args.save}")
    if args.show or args.show_sections:
        import matplotlib.pyplot as plt
        plt.show()


if __name__ == "__main__":
    main()

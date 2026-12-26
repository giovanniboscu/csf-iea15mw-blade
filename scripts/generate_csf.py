"""Generate one independent CSF YAML for each consecutive pair of blade stations."""
from pathlib import Path
import argparse
import csv
import json
import hashlib
import numpy as np
from shapely.geometry import Polygon
from sectionproperties.pre.geometry import Geometry
from csf.utils.sp_csf import sp_to_csf_yaml
from blade_geometry import Blade
from blade_projection import projection_mode, correct_xy

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_KNOTS = ROOT / "source/adaptive_0.1pct_knots.csv"

def read_knots(path):
    with path.open(newline="") as f:
        return np.array([float(r["s"]) for r in csv.DictReader(f)], dtype=float)

def generate(model, knots, vertices, output, method="rthick"):
    projection = projection_mode()
    knots = np.asarray(knots, dtype=float)
    if (len(knots) < 2 or not np.isfinite(knots).all()
        or knots[0] != 0. or knots[-1] != 1. or np.any(np.diff(knots) <= 0)):
        raise ValueError("Knots must be strictly increasing from 0 to 1.")
    if vertices < 8:
        raise ValueError("--vertices must be at least 8")
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Output directory is not empty: {output}. Choose a new --output.")
    # Exactly N vertices per station: only remove a duplicate closing point.
    # A finite-thickness trailing edge has two distinct endpoints, so sample
    # the open arc with N points including both endpoints instead.
    blade = Blade(model, vertices+1, method)
    xyz_full, _, axis, u, v = blade.evaluate(knots)
    closed = np.linalg.norm(xyz_full[:, 0] - xyz_full[:, -1], axis=1) <= 1e-12
    xyz = xyz_full[:, :-1].copy()
    if np.any(~closed):
        xyz[~closed] = Blade(model, vertices, method).evaluate(knots[~closed])[0]
    xy = xyz[:, :, :2].copy()
    for i in range(len(knots)):
        xy[i] = correct_xy(xy[i], axis[i], u[i], v[i], projection)
    z = axis[:, 2]
    # CSFStacked uses horizontal sections at z=z_axis.
    # XY coordinates follow the selected projection convention.
    projected_dz = float(np.max(np.abs(xyz[:, :, 2] - z[:, None])))
    area2 = np.sum(xy[:,:,0]*np.roll(xy[:,:,1],-1,axis=1)
                   -xy[:,:,1]*np.roll(xy[:,:,0],-1,axis=1),axis=1)
    if np.all(area2 < 0):
        xy = xy[:, ::-1, :].copy()
    elif not np.all(area2 > 0):
        raise ValueError("Unexpected contour winding; vertex homology cannot be guaranteed")
    geometries=[]
    for i, p in enumerate(xy):
        polygon=Polygon(p)
        if not polygon.is_valid or polygon.area <= 0:
            raise ValueError(f"Invalid contour at station {knots[i]}")
        g=Geometry(polygon)
        coords=np.array(g.geom.exterior.coords)[:-1]
        if coords.shape != p.shape or not np.allclose(coords,p,rtol=0,atol=1e-10):
            raise RuntimeError(f"SP altered contour correspondence at station {knots[i]}")
        geometries.append(g)
    output.mkdir(parents=True,exist_ok=True)
    records=[]
    for i in range(len(knots)-1):
        name=f"segment_{i:04d}.yaml"
        sp_to_csf_yaml(
            geometry_s0=geometries[i],
            geometry_s1=geometries[i+1],
            z0=float(z[i]), z1=float(z[i+1]),
            output_path=output/name,
            n=None, morph_mode="native", auto_align=False,
            name="blade_outer_envelope", solid_weight=1.0,
            precision=12, twist0_deg=0, twist1_deg=0,
            comment="IEA 15 MW outer contour only; unit weight, not a physical material; units m.",
        )
        records.append((name, knots[i], knots[i+1], round(float(z[i]),12),round(float(z[i+1]),12),vertices))
    with (output/"segments.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["file","s0","s1","z0_m","z1_m","vertices"])
        w.writerows(records)
    print(f"Generated {len(records)} CSF YAML models in {output}")
    print(f"Global z: {z[0]:.6f} to {z[-1]:.6f} m; {vertices} vertices per polygon")
    print(f"Max discarded axial offset at sampled vertices: {projected_dz:.6f} m")
    status = dict(
        projection=projection,
        airfoil_method=method,
        vertices=vertices,
        intervals=len(records),
        source_sha256=hashlib.sha256(model.read_bytes()).hexdigest(),
        max_discarded_axial_offset_m=projected_dz,
    )
    (output/"status.json").write_text(json.dumps(status, indent=2)+"\n")
    print(f"Projection convention: {projection}")
    return records

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model",type=Path,default=ROOT/"source/IEA-15-240-RWT.yaml")
    group=p.add_mutually_exclusive_group()
    group.add_argument("--segments",type=int,help="Number of uniform segments")
    group.add_argument("--knots",type=Path,help="CSV with normalized s column")
    p.add_argument("--vertices",type=int,default=240)
    p.add_argument("--method",choices=["rthick","span"],default="rthick")
    p.add_argument("--output",type=Path,default=ROOT/"models")
    a=p.parse_args()
    if a.segments is not None:
        if a.segments < 1:
            p.error("--segments must be positive")
        knots=np.linspace(0,1,a.segments+1)
    else:
        knots=read_knots(a.knots or DEFAULT_KNOTS)
    generate(a.model,knots,a.vertices,a.output,a.method)

if __name__=="__main__":
    main()

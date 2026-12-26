"""Generate independent geometry-only CSF models of the two WindIO shear webs."""
from pathlib import Path
import argparse
import csv
import numpy as np
import yaml
from shapely.geometry import Polygon, LineString
from csf.io.csf_reader import CSFReader
from blade_geometry import Blade

ROOT = Path(__file__).resolve().parent.parent

def field(data, s):
    g = np.asarray(data["grid"], dtype=float)
    v = np.asarray(data["values"], dtype=float)
    if g.ndim != 1 or v.shape != g.shape or np.any(np.diff(g) <= 0):
        raise ValueError("Expected a strictly increasing scalar grid")
    if s < g[0] or s > g[-1]:
        raise ValueError("No extrapolation allowed")
    return float(np.interp(s, g, v))

def arc_point(contour, f):
    # WindIO starts at the trailing-edge midpoint, runs via suction and
    # pressure sides, and returns to the midpoint (also for flatbacks).
    te = (contour[0] + contour[-1]) / 2
    pts = np.vstack([te, contour, te])
    arc = np.r_[0., np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    keep = np.r_[True, np.diff(arc) > 1e-14]
    return np.array([np.interp(f*arc[-1], arc[keep], pts[keep,i]) for i in range(2)])

def clipped_line(polygon, center, direction, normal, offset):
    mid = center + offset*normal
    size = 4*np.linalg.norm(np.array(polygon.bounds[2:])-polygon.bounds[:2])
    line = LineString([mid-size*direction, mid+size*direction])
    intersection = polygon.intersection(line)
    candidates = ([intersection] if intersection.geom_type == "LineString"
                  else [g for g in getattr(intersection, "geoms", [])
                        if g.geom_type == "LineString"])
    if not candidates:
        raise ValueError("Web boundary does not intersect envelope")
    # Use the connected interval nearest the web midpoint.
    seg = min(candidates, key=lambda g: g.distance(LineString([mid-size*1e-12*direction,mid+size*1e-12*direction])))
    arr = np.asarray(seg.coords)
    order = np.argsort((arr-mid)@direction)
    return arr[order[0]], arr[order[-1]]

def web_geometry(contour, axis, u, v, s, anchor, layers):
    polygon = Polygon(contour)
    if not polygon.is_valid:
        raise ValueError(f"Invalid outer contour at s={s}")
    p0 = arc_point(contour, field(anchor["start_nd_arc"],s))
    p1 = arc_point(contour, field(anchor["end_nd_arc"],s))
    direction = p1-p0
    direction /= np.linalg.norm(direction)
    normal = np.array([-direction[1],direction[0]])
    # Local coordinate 1 is chordwise, increasing toward the trailing edge.
    if normal[1] < 0:
        normal *= -1
    t = np.array([field(l["thickness"],s) for l in layers])
    if np.any(t <= 0):
        raise ValueError("Nonpositive web layer thickness")
    bounds = np.r_[-t.sum()/2, -t.sum()/2+np.cumsum(t)]
    edges = [clipped_line(polygon,(p0+p1)/2,direction,normal,b) for b in bounds]
    result = {}
    local_polys = []
    for i, layer in enumerate(layers):
        a,b = edges[i]
        c,d = edges[i+1]
        local = np.array([a,b,d,c])
        poly = Polygon(local)
        if not poly.is_valid or poly.area <= 0:
            raise ValueError(f"Invalid strip {layer['name']} at s={s}")
        local_polys.append(poly)
        # Match the existing CSF blade projection: global X/Y at axis Z.
        xyz = axis+local[:,0,None]*u+local[:,1,None]*v
        xy = xyz[:,:2]
        signed = np.sum(xy[:,0]*np.roll(xy[:,1],-1)-xy[:,1]*np.roll(xy[:,0],-1))
        if signed < 0:
            xy = xy[::-1]
        result[layer["name"]] = {"weight":1.0, "vertices":xy.tolist()}
    return result, local_polys, t

def generate(source, reinforcement, manifest, output):
    original = yaml.safe_load(source.read_text())
    data = yaml.safe_load(reinforcement.read_text())
    structure = data["components"]["blade"]["structure"]
    orig = original["components"]["blade"]["structure"]
    for key in ("webs","layers","anchors"):
        if structure[key] != orig[key]:
            raise ValueError(f"Imported {key} differ from original source")
    if data["materials"] != original["materials"]:
        raise ValueError("Imported materials differ from source")
    with manifest.open(newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError("Empty blade manifest")
    vertices = {int(row["vertices"]) for row in rows}
    if len(vertices) != 1:
        raise ValueError("Mixed blade contour resolutions")
    blade = Blade(source, vertices.pop()+1, "rthick")
    knots = np.array([float(r["s0"]) for r in rows]+[float(rows[-1]["s1"])])
    if np.any(np.diff(knots) <= 0) or any(float(a["s1"]) != float(b["s0"]) for a,b in zip(rows,rows[1:])):
        raise ValueError("Blade manifest is not contiguous")
    _, contours, axes, us, vs = blade.evaluate(knots)
    anchor_map = {a["name"]:a for a in structure["anchors"]}
    reader = CSFReader()
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Output directory is not empty: {output}")
    output.mkdir(parents=True,exist_ok=True)
    records = []
    cache = {}
    expected = {"web0","web1"}
    if {w["name"] for w in structure["webs"]} != expected:
        raise ValueError("This importer targets the supplied two-web IEA blade")
    for web in structure["webs"]:
        name = web["name"]
        anchor = anchor_map[name]
        layers = [l for l in structure["layers"] if l.get("web") == name]
        if [l["name"] for l in layers] != [name+"_skinLE",name+"_filler",name+"_skinTE"]:
            raise ValueError(f"Unexpected layup of {name}")
        # Positive sampled range only: a zero-thickness polygon is not a
        # material domain. Do not invent epsilon thickness for the end bands.
        grid = np.asarray(layers[0]["thickness"]["grid"])
        if any(not np.array_equal(grid,l["thickness"]["grid"]) for l in layers):
            raise ValueError("Unexpected differing web thickness grids")
        active = np.all([np.asarray(l["thickness"]["values"])>0 for l in layers],axis=0)
        idx = np.flatnonzero(active)
        if not len(idx) or np.any(np.diff(idx)!=1):
            raise ValueError("Expected a single positive web interval")
        lo,hi = grid[idx[0]],grid[idx[-1]]
        if not np.any(knots==lo) or not np.any(knots==hi):
            raise ValueError("Positive web endpoints must be present in blade manifest")
        web_dir = output/name
        web_dir.mkdir()
        selected = [i for i in range(len(rows)) if knots[i]>=lo and knots[i+1]<=hi]
        sections = {}
        for j in sorted({j for i in selected for j in (i,i+1)}):
            s = knots[j]
            polys,local,t = web_geometry(contours[j],axes[j],us[j],vs[j],s,anchor,layers)
            if j in cache:
                if any(a.intersection(b).area>1e-10 for a in local for b in cache[j]):
                    raise ValueError(f"Two webs overlap at s={s}")
            else:
                cache[j] = local
            sections[j] = polys
        for i in selected:
            row = rows[i]
            z0,z1 = float(row["z0_m"]),float(row["z1_m"])
            if not np.allclose([z0,z1],axes[[i,i+1],2],rtol=0,atol=1e-10):
                raise ValueError("Manifest z mismatch")
            model = {"CSF":{"sections":{
                "S0":{"z":z0,"polygons":sections[i]},
                "S1":{"z":z1,"polygons":sections[i+1]}}}}
            path = web_dir/row["file"]
            path.write_text("# Geometry-only web layers; coordinates in m; weight is a placeholder.\n"+yaml.safe_dump(model,sort_keys=False),encoding="utf-8")
            result = reader.read_file(str(path))
            if not result.ok or result.field is None:
                raise RuntimeError(f"CSFReader rejected {path}: {result.issues}")
            records.append(dict(row,web=name,vertices=4,domains=3))
        print(f"{name}: {len(selected)} CSF models; s=[{lo:.12g}, {hi:.12g}], z=[{blade.axis[2](lo):.6f}, {blade.axis[2](hi):.6f}] m")
    for name in sorted(expected):
        with (output/name/"segments.csv").open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=["file","s0","s1","z0_m","z1_m","vertices","web","domains"])
            writer.writeheader()
            writer.writerows(r for r in records if r["web"]==name)
    (output/"action.yaml").write_text("CSF_ACTIONS:\n  actions:\n    - plot_volume_3d:\n        params:\n          equalize_z: true\n",encoding="utf-8")
    print(f"Generated and validated {len(records)} independent CSF YAML models.")
    print("Zero-thickness transition bands excluded; original blade files unchanged.")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=ROOT/"source/IEA-15-240-RWT.yaml")
    p.add_argument("--reinforcements",type=Path,default=ROOT/"reinforcements.yaml")
    p.add_argument("--manifest",type=Path,default=ROOT/"reference/segments.csv")
    p.add_argument("--output",type=Path,default=ROOT/"webs")
    a=p.parse_args()
    generate(a.source,a.reinforcements,a.manifest,a.output)

if __name__=="__main__":
    main()

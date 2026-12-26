"""Generate independent geometry-only CSF ribbons for all twelve shell layers."""
from pathlib import Path
import argparse
import csv
import numpy as np
import yaml
from shapely.geometry import Polygon
from csf.io.csf_reader import CSFReader
from blade_geometry import Blade

ROOT = Path(__file__).resolve().parent.parent

def field(data, s):
    g = np.asarray(data["grid"], dtype=float)
    v = np.asarray(data["values"], dtype=float)
    if g.ndim != 1 or v.shape != g.shape or np.any(np.diff(g) <= 0):
        raise ValueError("Invalid source grid")
    if s < g[0] or s > g[-1]:
        raise ValueError("No extrapolation")
    return float(np.interp(s,g,v))

def resolve_arc(node, anchors, s, visited=()):
    if "anchor" not in node:
        return field(node,s)
    ref = node["anchor"]
    key = (ref["name"],ref["handle"])
    if key in visited:
        raise ValueError(f"Circular anchor {key}")
    return resolve_arc(anchors[key[0]][key[1]],anchors,s,visited+(key,))

def arc_table(contour):
    te = (contour[0]+contour[-1])/2
    pts = np.vstack([te, contour, te])
    arc = np.r_[0.,np.cumsum(np.linalg.norm(np.diff(pts,axis=0),axis=1))]
    keep = np.r_[True,np.diff(arc)>1e-14]
    return arc[keep]/arc[-1],pts[keep]

def strip_points(contour,lo,hi,t,n):
    arc,pts = arc_table(contour)
    ss = np.linspace(lo,hi,n+1)
    outer=np.column_stack([np.interp(ss,arc,pts[:,i]) for i in range(2)])
    closed = lo==0 and hi==1
    if closed:
        outer[-1]=outer[0]
    tang = np.diff(outer,axis=0)
    length = np.linalg.norm(tang,axis=1)
    if np.any(length<=1e-12):
        raise ValueError("Collapsed contour edge")
    tang /= length[:,None]
    signed = np.sum(pts[:,0]*np.roll(pts[:,1],-1)-pts[:,1]*np.roll(pts[:,0],-1))
    normals = np.sign(signed)*np.column_stack([-tang[:,1],tang[:,0]])
    # Intersections of adjacent offset edge lines: thickness measured normal
    # to each sampled chord, no arbitrary radial rescaling.
    def miter(a,b):
        denom = 1+np.dot(a,b)
        if denom < 1e-10:
            raise ValueError("Offset reverses direction")
        return (a+b)/denom
    offset = np.empty_like(outer)
    offset[0] = miter(normals[-1],normals[0]) if closed else normals[0]
    offset[-1] = offset[0] if closed else normals[-1]
    for j in range(1,len(outer)-1):
        offset[j] = miter(normals[j-1],normals[j])
    return outer,outer+t*offset

def model_polygons(outer,inner,axis,u,v,name,parts):
    result={}
    rings=[]
    for i in range(parts):
        lo=i*(len(outer)-1)//parts
        hi=(i+1)*(len(outer)-1)//parts
        local=np.vstack([outer[lo:hi+1],inner[lo:hi+1][::-1]])
        p=Polygon(local)
        if not p.is_valid or p.area<=0:
            raise ValueError("Invalid ribbon (offset self-intersection or collapse)")
        rings.append(p)
        xyz=axis+local[:,0,None]*u+local[:,1,None]*v
        xy=xyz[:,:2]
        signed=np.sum(xy[:,0]*np.roll(xy[:,1],-1)-xy[:,1]*np.roll(xy[:,0],-1))
        if signed<0:
            xy=xy[::-1]
        key=name if parts==1 else f"{name}_{i+1}"
        result[key]={"weight":1.0,"vertices":xy.tolist()}
    if any(a.intersection(b).area>1e-11 for j,a in enumerate(rings) for b in rings[j+1:]):
        raise ValueError("Ribbon parts overlap")
    return result

def generate(source,reinf,manifest,output,arc_cells):
    raw=yaml.safe_load(source.read_text())
    data=yaml.safe_load(reinf.read_text())
    structure=data["components"]["blade"]["structure"]
    orig=raw["components"]["blade"]["structure"]
    for k in ("webs","layers","anchors"):
        if structure[k]!=orig[k]:
            raise ValueError(f"Imported {k} differ from source")
    if data["materials"]!=raw["materials"]:
        raise ValueError("Imported materials differ from source")
    with manifest.open(newline="") as f:
        rows=list(csv.DictReader(f))
    if not rows:
        raise ValueError("Empty blade manifest")
    knots=np.array([float(r["s0"]) for r in rows]+[float(rows[-1]["s1"])])
    if np.any(np.diff(knots)<=0) or any(float(a["s1"])!=float(b["s0"]) for a,b in zip(rows,rows[1:])):
        raise ValueError("Noncontiguous manifest")
    vertices={int(r["vertices"]) for r in rows}
    if len(vertices)!=1:
        raise ValueError("Mixed blade contour resolutions")
    blade=Blade(source,vertices.pop()+1,"rthick")
    _,contours,axes,us,vs=blade.evaluate(knots)
    anchors={a["name"]:a for a in structure["anchors"]}
    reader=CSFReader()
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Output directory is not empty: {output}")
    output.mkdir(parents=True,exist_ok=True)
    total=0
    report=[]
    for layer in structure["layers"]:
        if "web" in layer:
            continue
        name=layer["name"]
        tdata=layer["thickness"]
        grid=np.asarray(tdata["grid"])
        active=np.flatnonzero(np.asarray(tdata["values"])>0)
        if len(active)<2 or np.any(np.diff(active)!=1):
            raise ValueError(f"Unsupported active thickness interval: {name}")
        lo,hi=grid[active[0]],grid[active[-1]]
        if not np.any(knots==lo) or not np.any(knots==hi):
            raise ValueError(f"Missing positive endpoints in blade manifest: {name}")
        selected=[i for i in range(len(rows)) if knots[i]>=lo and knots[i+1]<=hi]
        ids=sorted({j for i in selected for j in (i,i+1)})
        arcs={j:(resolve_arc(layer["start_nd_arc"],anchors,knots[j]),
                 resolve_arc(layer["end_nd_arc"],anchors,knots[j])) for j in ids}
        if any(not 0<=a<b<=1 for a,b in arcs.values()):
            raise ValueError(f"Invalid arc interval: {name}")
        width=max(b-a for a,b in arcs.values())
        # Fixed topology per layer, split closed rings into two ordinary
        # CSF polygons; no holes or nonphysical thickness are introduced.
        parts=2 if width>0.95 else 1
        n=max(4,int(np.ceil(arc_cells*width)))
        n=int(np.ceil(n/parts))*parts
        section={}
        failures={}
        for j in ids:
            a,b=arcs[j]
            t=field(tdata,knots[j])
            try:
                outer,inner=strip_points(contours[j],a,b,t,n)
                section[j]=model_polygons(outer,inner,axes[j],us[j],vs[j],name,parts)
            except ValueError as exc:
                failures[j]=str(exc)
        directory=output/name
        directory.mkdir()
        records=[]
        for i in selected:
            row=rows[i]
            if i in failures or i+1 in failures:
                report.append({"layer":name,"file":row["file"],"status":"excluded_invalid_geometry","reason":failures.get(i,failures.get(i+1))})
                continue
            z0,z1=float(row["z0_m"]),float(row["z1_m"])
            if not np.allclose([z0,z1],axes[[i,i+1],2],atol=1e-10,rtol=0):
                raise ValueError("Manifest z mismatch")
            model={"CSF":{"sections":{"S0":{"z":z0,"polygons":section[i]},"S1":{"z":z1,"polygons":section[i+1]}}}}
            path=directory/row["file"]
            path.write_text("# Standalone shell ribbon at outer reference surface; geometry only; units m.\n"+yaml.safe_dump(model,sort_keys=False),encoding="utf-8")
            result=reader.read_file(str(path))
            if not result.ok or result.field is None:
                raise RuntimeError(f"CSFReader rejected {path}: {result.issues}")
            records.append(dict(row,vertices=2*(n//parts+1),domains=parts,layer=name))
        with (directory/"segments.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=["file","s0","s1","z0_m","z1_m","vertices","domains","layer"])
            w.writeheader();w.writerows(records)
        total+=len(records)
        print(f"{name}: {len(records)}/{len(selected)} chunks; {parts} domain(s); {len(failures)} invalid boundary sections")
    with (output/"excluded.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["layer","file","status","reason"])
        w.writeheader();w.writerows(report)
    (output/"action.yaml").write_text("CSF_ACTIONS:\n  actions:\n    - plot_volume_3d:\n        params:\n          equalize_z: true\n",encoding="utf-8")
    print(f"Generated and validated {total} independent CSF models; excluded {len(report)} chunks.")
    print("Standalone ribbons only: cumulative laminate offsets and zero-thickness transitions not assembled.")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=ROOT/"source/IEA-15-240-RWT.yaml")
    p.add_argument("--reinforcements",type=Path,default=ROOT/"reinforcements.yaml")
    p.add_argument("--manifest",type=Path,default=ROOT/"reference/segments.csv")
    p.add_argument("--output",type=Path,default=ROOT/"shell_layers")
    p.add_argument("--arc-cells",type=int,default=120)
    a=p.parse_args()
    if a.arc_cells<8:
        p.error("--arc-cells must be at least 8")
    generate(a.source,a.reinforcements,a.manifest,a.output,a.arc_cells)
if __name__=="__main__":
    main()

"""Parametric geometry-only CSF blade generator; refuses unverified intervals."""
from pathlib import Path
import argparse,csv,json,math,hashlib,multiprocessing
from functools import lru_cache
from collections import Counter
import numpy as np
import yaml
from shapely.geometry import Polygon
from shapely.ops import unary_union
from shapely.strtree import STRtree
from csf.io.csf_reader import CSFReader
import generate_composite_chunk_v3 as radial
import generate_composite_chunk_v5 as boolean
from conforming_boundaries import conform_pair
from blade_geometry import Blade

_WORK=None
def _run_job(args):return _WORK(args)

ROOT=Path(__file__).resolve().parent.parent
TOL=1e-9 # m²; geometric checks, not a physical thickness

def read_rows(p):
    with p.open(newline="") as f:return list(csv.DictReader(f))

def write_rows(p,rows,keys):
    with p.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)

def layer_name(name):return name.split("__")[0]

def layer_unions(polys):
    groups={}
    for name,p in polys.items():groups.setdefault(layer_name(name),[]).append(Polygon(p))
    return {name:unary_union(geoms) for name,geoms in groups.items()}

def compare_sections(a,b):
    if a.keys()!=b.keys():return math.inf
    return max((a[n].symmetric_difference(b[n]).area for n in a),default=0.)

def make_section(contour,st,s,active,method):
    import os
    method = os.environ.get("CSF_BLADE_GEOMETRY_METHOD", method)
    if method not in ("auto", "radial", "boolean"):
        raise ValueError(f"Invalid geometry method: {method}")
    anchors={a["name"]:a for a in st["anchors"]}
    shell=[l for l in st["layers"] if "web" not in l]
    vals=[(radial.resolve_arc(l["start_nd_arc"],anchors,s),radial.resolve_arc(l["end_nd_arc"],anchors,s),radial.field(l["thickness"],s)) if l["name"] in active else (0.,1.,0.) for l in shell]
    if any(t<=0 or not 0<=a<b<=1 for l,(a,b,t) in zip(shell,vals) if l["name"] in active):raise ValueError("Invalid active shell arc")
    recipe=radial.sector_recipe(vals)
    paths,indices=radial.section_samples([contour,contour],[recipe,recipe])
    outer=Polygon(contour)
    modes=[radial,boolean] if method=="auto" else [radial if method=="radial" else boolean]
    errors=[]
    for mode in modes:
        try:
            sh=mode.shell_section(paths[0],indices,vals,recipe,shell)
            shapes=radial.check_partition(sh,outer,"shell")
            original_cavity=outer.difference(
                unary_union(list(shapes.values()))
            )

            # Regularize numerical gaps before clipping the webs.
            from shapely import set_precision
            grid=1e-12

            cavity=set_precision(outer,grid).difference(
                unary_union([
                    set_precision(p,grid)
                    for p in shapes.values()
                ])
            )

            if original_cavity.symmetric_difference(cavity).area>TOL:
                raise ValueError("Cavity regularization altered geometry")
            if cavity.geom_type=="MultiPolygon":
                parts=sorted(cavity.geoms,key=lambda p:p.area,reverse=True)
                if sum(p.area for p in parts[1:])>TOL:raise ValueError("Multiple substantial cavities")
                cavity=parts[0]
            if cavity.geom_type!="Polygon" or cavity.is_empty:raise ValueError("Invalid cavity")
            for w in st["webs"]:
                ls=[l for l in st["layers"] if l.get("web")==w["name"] and l["name"] in active]
                if ls:sh.update(radial.web_section(contour,cavity,anchors[w["name"]],ls,s))
            radial.check_partition(sh,outer,"composite")
            if set(map(layer_name,sh))!=set(active):raise ValueError("Missing source layer")
            return sh,mode.__name__
        except ValueError as exc:errors.append(str(exc))
    raise ValueError("; ".join(errors))

def validate_field(field,outer0,outer1,samples,max_outside):
    over=0.;outside=0.
    for i,t in enumerate(np.linspace(0,1,samples)):
        z=(1-t)*field.s0.z+t*field.s1.z
        sec=field.section(float(z))
        polys=[Polygon([(v.x,v.y) for v in p.vertices]) for p in sec.polygons]
        if not all(p.is_valid and p.area>0 for p in polys):raise ValueError(f"Invalid polygon at z={z}")
        for j,k in zip(*STRtree(polys).query(polys,predicate="intersects")):
            if j<k:over=max(over,polys[j].intersection(polys[k]).area)
        outer=Polygon((1-t)*outer0+t*outer1)
        extra=unary_union(polys).difference(outer).area
        outside=max(outside,extra)
        if i in (0,samples-1) and extra>TOL:raise ValueError(f"Endpoint extra area: {extra:.9g}")
    if over>TOL:raise ValueError(f"Interpolated overlap: {over:.9g} m²")
    if max_outside is not None and outside>max_outside:raise ValueError(f"Outside envelope: {outside:.9g} m²")
    return over,outside

import os
import os
import os
import os
from blade_projection import projection_mode, project_local

def generate(a):
    projection = projection_mode()
    geometry_method = os.environ.get("CSF_BLADE_GEOMETRY_METHOD", a.method)
    if geometry_method not in ("auto", "radial", "boolean"):
        raise ValueError(f"Invalid geometry method: {geometry_method!r}")
    raw=yaml.safe_load(a.source.read_text())
    data=yaml.safe_load(a.reinforcements.read_text())
    st=data["components"]["blade"]["structure"];orig=raw["components"]["blade"]["structure"]
    if any(st[k]!=orig[k] for k in ("webs","layers","anchors")) or data["materials"]!=raw["materials"]:raise ValueError("Imported data differ from source")
    bounds={}
    for l in st["layers"]:
        t=l["thickness"];positive=np.flatnonzero(np.asarray(t["values"])>0)
        if len(positive)<2 or np.any(np.diff(positive)!=1):raise ValueError(f"Unsupported thickness activation: {l['name']}")
        bounds[l["name"]]=(float(t["grid"][positive[0]]),float(t["grid"][positive[-1]]))
    if a.segments is not None:knots=np.linspace(0,1,a.segments+1)
    elif a.knots:knots=np.array([float(r["s"]) for r in read_rows(a.knots)])
    else:
        rr=read_rows(a.manifest)
        if not rr or any(float(x["s1"])!=float(y["s0"]) for x,y in zip(rr,rr[1:])):raise ValueError("Invalid input manifest")
        knots=np.array([float(r["s0"]) for r in rr]+[float(rr[-1]["s1"])])
    if not np.isfinite(knots).all() or len(knots)<2 or knots[0]!=0 or knots[-1]!=1 or np.any(np.diff(knots)<=0):raise ValueError("Expected increasing normalized knots from 0 to 1")
    # Keep every input knot and every thickness/activation knot.
    mandatory={float(s) for l in st["layers"] for s in l["thickness"]["grid"]}
    knots=np.array(sorted(set(knots)|mandatory))
    if a.plan_only:
        print(f"Planned intervals: {len(knots)-1}; vertices per envelope: {a.vertices}")
        print(f"Includes all {len(mandatory)} distinct source thickness knots.")
        return True
    if a.output.exists() and any(a.output.iterdir()):raise FileExistsError(a.output)
    a.output.mkdir(parents=True,exist_ok=True)
    blade=Blade(a.source,a.vertices+1,"rthick")
    # Evaluate all initial stations together; adaptive midpoints use same evaluator.
    _,c,axis,u,v=blade.evaluate(knots)
    geom={float(s):(c[i],axis[i],u[i],v[i]) for i,s in enumerate(knots)}
    def geometry(s):
        if s not in geom:
            _,c,ax,u,v=blade.evaluate([s]);geom[s]=(c[0],ax[0],u[0],v[0])
        return geom[s]
    @lru_cache(maxsize=32)
    def section(s,active):
        c,ax,u,v=geometry(s)
        sh,mode=make_section(c,st,s,active,a.method)
        return sh,mode
    def project(p,s):
        c,ax,u,v=geometry(s)
        return project_local(p,ax,u,v,projection)
    def active_at(mid):return tuple(n for n,(lo,hi) in bounds.items() if lo<=mid<=hi)
    report=[];records=[];junctions=[];previous=None;counter=0;endpoint_records=[]
    def interval(lo,hi,depth,label=None):
        nonlocal counter,previous
        active=active_at((lo+hi)/2)
        z0=round(float(geometry(lo)[1][2]),12);z1=round(float(geometry(hi)[1][2]),12)
        name=f"segment_{counter:04d}.yaml" if label is None else f"segment_{label}.yaml"
        file=a.output/name
        record=dict(file=name,s0=lo,s1=hi,z0_m=z0,z1_m=z1,active_layers=";".join(active),domains="",method0="",method1="",max_overlap_m2="",max_outside_m2="",status="FAIL",reason="")
        try:
            p0,m0=section(lo,active);p1,m1=section(hi,active)
            record.update(method0=m0,method1=m1)
            p,q=conform_pair(p0,p1)
            ends=[{n:radial.ccw(project(v,s)) for n,v in polys.items()} for s,polys in ((lo,p),(hi,q))]
            canonical=[layer_unions({n:project(v,s) for n,v in polys.items()}) for s,polys in ((lo,p0),(hi,p1))]
            endpoint=[layer_unions(p) for p in ends]
            if max(compare_sections(x,y) for x,y in zip(canonical,endpoint))>TOL:raise ValueError("Endpoint geometry changed during matching")
            result={f"S{k}":{"z":z,"polygons":{n:{"weight":1.0,"vertices":v.tolist()} for n,v in ps.items()}} for k,(z,ps) in enumerate(zip([z0,z1],ends))}
            file.write_text("# Geometry only; units m.\n"+yaml.dump({"CSF":{"sections":result}},Dumper=yaml.CSafeDumper,sort_keys=False))
            r=CSFReader().read_file(str(file))
            if not r.ok or r.field is None:raise ValueError(f"CSFReader: {r.issues}")
            overlap,outside=validate_field(r.field,project(geometry(lo)[0],lo),project(geometry(hi)[0],hi),a.samples,a.max_outside)
            record.update(domains=len(p),max_overlap_m2=overlap,max_outside_m2=outside,status="PASS")
            if previous is not None and previous[0]==lo:
                _,prev_active,prev_end=previous
                changed=set(prev_active)^set(active)
                if not changed:
                    diff=compare_sections(prev_end,endpoint[0]);status="PASS" if diff<=TOL else "FAIL"
                else:
                    # Only prescribed abrupt layer starts/stops are allowed.
                    diff=math.nan;status="SOURCE_TRANSITION" if all(lo in bounds[n] for n in changed) else "FAIL"
                junctions.append(dict(z_m=z0,status=status,changed_layers=";".join(sorted(changed)),max_layer_difference_m2=diff))
            endpoint_records.append((lo,hi,active,endpoint))
            previous=(hi,active,endpoint[1])
            records.append({k:record[k] for k in ("file","s0","s1","z0_m","z1_m","active_layers","domains")})
            (a.output/f"action_{name.removeprefix('segment_').removesuffix('.yaml')}.yaml").write_text(f"CSF_ACTIONS:\n  stations:\n    ends: [{z0}, {z1}]\n  actions:\n    - plot_volume_3d:\n        params:\n          equalize_z: true\n    - plot_section_2d:\n        stations: [ends]\n        show_ids: false\n        show_vertex_ids: false\n")
        except Exception as exc:
            file.unlink(missing_ok=True)
            record["status"]="FAIL";record["reason"]=str(exc)
            if depth<a.max_refine:
                mid=(lo+hi)/2
                interval(lo,mid,depth+1,None if label is None else label+"a");interval(mid,hi,depth+1,None if label is None else label+"b");return
            previous=None
        report.append(record);counter+=1
        print(f"{name}: {z0:.6f}-{z1:.6f} m {record['status']} {record['reason']}",flush=True)
    if a.workers==1:
        for lo,hi in zip(knots,knots[1:]):interval(float(lo),float(hi),0)
    else:
        # Each worker has its own canonical section cache. Only the parent
        # validates junctions and writes manifests, in deterministic span order.

        def job(args):
            nonlocal counter,previous,report,records,junctions,endpoint_records
            i,lo,hi=args
            counter=i;previous=None;report=[];records=[];junctions=[];endpoint_records=[]
            interval(lo,hi,0,f"{i:04d}")
            return report,records,endpoint_records
        global _WORK
        _WORK=job
        jobs=[(i,float(lo),float(hi)) for i,(lo,hi) in enumerate(zip(knots,knots[1:]))]
        with multiprocessing.get_context("fork").Pool(a.workers) as pool:
            results=list(pool.imap(_run_job,jobs))
        report=[];records=[];junctions=[];prior=None
        for batch,rr,ee in results:
            report.extend(batch);records.extend(rr)
            by_start={e[0]:e for e in ee}
            for rec in batch:
                if rec["status"]!="PASS":prior=None;continue
                lo,hi,active,endpoint=by_start[rec["s0"]]
                if prior is not None:
                    last,prev_active,prev_end=prior
                    changed=set(active)^set(prev_active)
                    if last!=lo:status="FAIL";diff=math.inf
                    elif changed:status="SOURCE_TRANSITION" if all(lo in bounds[n] for n in changed) else "FAIL";diff=math.nan
                    else:diff=compare_sections(prev_end,endpoint[0]);status="PASS" if diff<=TOL else "FAIL"
                    junctions.append(dict(z_m=rec["z0_m"],status=status,changed_layers=";".join(sorted(changed)),max_layer_difference_m2=diff))
                prior=(hi,active,endpoint[1])
    write_rows(a.output/"audit.csv",report,list(report[0]))
    write_rows(a.output/"segments.csv",records,["file","s0","s1","z0_m","z1_m","active_layers","domains"])
    write_rows(a.output/"junctions.csv",junctions,["z_m","status","changed_layers","max_layer_difference_m2"])
    complete=all(r["status"]=="PASS" for r in report) and len(junctions)==len(records)-1 and all(r["status"]!="FAIL" for r in junctions)
    info=dict(complete=complete,intervals=len(report),passed=len(records),failed=len(report)-len(records),junctions=dict(Counter(r["status"] for r in junctions)),samples=a.samples,vertices=a.vertices,method=geometry_method,method_requested=a.method,projection=projection,max_refine=a.max_refine,source_sha256=hashlib.sha256(a.source.read_bytes()).hexdigest(),source_transitions={n:b for n,b in bounds.items()},max_outside_m2=a.max_outside,observed_max_outside_m2=max((float(r["max_outside_m2"]) for r in report if r["status"]=="PASS"),default=None))
    (a.output/"status.json").write_text(json.dumps(info,indent=2)+"\n")
    print(json.dumps(info,indent=2))
    return complete

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=ROOT/"source/IEA-15-240-RWT.yaml")
    p.add_argument("--reinforcements",type=Path,default=ROOT/"reinforcements.yaml")
    g=p.add_mutually_exclusive_group()
    g.add_argument("--manifest",type=Path,default=ROOT/"reference/segments.csv")
    g.add_argument("--segments",type=int)
    g.add_argument("--knots",type=Path)
    p.add_argument("--vertices",type=int,default=240)
    p.add_argument("--samples",type=int,default=11)
    p.add_argument("--max-refine",type=int,default=0)
    p.add_argument("--plan-only",action="store_true",help="Report initial discretization without generating files")
    p.add_argument("--workers",type=int,default=1,help="Linux process workers")
    p.add_argument("--method",choices=["auto","radial","boolean"],default="auto")
    p.add_argument("--max-outside",type=float,default=None,help="Optional limit on sampled area outside simple interpolated envelope, m²; always reported")
    p.add_argument("--output",type=Path,default=ROOT/"composite_generated")
    a=p.parse_args()
    if a.workers<1 or a.vertices<8 or a.samples<3 or a.max_refine<0 or (a.max_outside is not None and a.max_outside<0) or (a.segments is not None and a.segments<1):p.error("Invalid resolution/tolerance")
    raise SystemExit(0 if generate(a) else 2)
if __name__=="__main__":main()

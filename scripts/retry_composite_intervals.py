"""Retry only previously failed composite intervals, without changing accepted YAMLs."""
from generate_composite_blade import (ROOT,TOL,read_rows,write_rows,layer_unions,compare_sections,
    make_section,validate_field,Blade,radial,conform_pair,CSFReader)
from transition_boundaries import pair as transition_pair
from blade_projection import projection_mode, project_local
from pathlib import Path
from functools import lru_cache
import argparse, csv, json, shutil, hashlib, multiprocessing, math, os
from collections import Counter
import numpy as np
import yaml
from shapely.geometry import Polygon

_WORK=None
def _job(row):return _WORK(row)

def generate(args):
    input=args.models;output=args.output
    if output.exists() and any(output.iterdir()):raise FileExistsError(output)
    status=json.loads((input/"status.json").read_text())
    projection = projection_mode()
    input_projection = status.get("projection", "projected")
    if projection != input_projection:
        raise ValueError(
            f"Projection mismatch: input={input_projection!r}, "
            f"requested={projection!r}"
        )
    input_method = status["method"]
    geometry_method = os.environ.get(
        "CSF_BLADE_GEOMETRY_METHOD", input_method
    )
    if geometry_method not in ("auto", "radial", "boolean"):
        raise ValueError(f"Invalid geometry method: {geometry_method!r}")
    if "method_requested" in status:
        if geometry_method != input_method:
            raise ValueError(
                f"Geometry method mismatch: input={input_method!r}, "
                f"requested={geometry_method!r}"
            )
    else:
        print("WARNING: legacy geometry method metadata; "
              "historical method consistency cannot be guaranteed",
              flush=True)
    status["retry_geometry_method"] = geometry_method
    status["projection"] = projection
    output.mkdir(parents=True,exist_ok=True)
    rows=read_rows(input/"audit.csv")
    raw=yaml.safe_load(args.source.read_text())
    imp=yaml.safe_load(args.reinforcements.read_text())
    st=imp["components"]["blade"]["structure"];orig=raw["components"]["blade"]["structure"]
    if any(st[k]!=orig[k] for k in ("webs","layers","anchors")) or imp["materials"]!=raw["materials"]:raise ValueError("Source mismatch")
    if hashlib.sha256(args.source.read_bytes()).hexdigest()!=status["source_sha256"]:raise ValueError("Source checksum differs")
    b=Blade(args.source,int(status["vertices"])+1,"rthick")
    keys=list(rows[0])
    # Carry forward accepted YAML files byte-for-byte, never rewrite them.
    for r in rows:
        if r["status"]=="PASS":
            file=r["file"];action=file.replace("segment_","action_")
            shutil.copyfile(input/file,output/file);shutil.copyfile(input/action,output/action)
    @lru_cache(maxsize=32)
    def geometry(s):
        _,c,ax,u,v=b.evaluate([s]);return c[0],ax[0],u[0],v[0]
    @lru_cache(maxsize=32)
    def section(s,active):
        return make_section(geometry(s)[0],st,s,active,geometry_method)
    def project(p,s):
        c,ax,u,v=geometry(s)
        return project_local(p,ax,u,v,projection)
    def retry(row):
        if row["status"]=="PASS":return [row]
        active=tuple(row["active_layers"].split(";"))
        got=[]
        def attempt(lo,hi,label,depth):
            name=f"segment_{label}.yaml";file=output/name
            z0=round(float(geometry(lo)[1][2]),12);z1=round(float(geometry(hi)[1][2]),12)
            r=dict(row,file=name,s0=lo,s1=hi,z0_m=z0,z1_m=z1,status="FAIL",reason="",domains="",max_overlap_m2="",max_outside_m2="")
            try:
                p0,m0=section(lo,active);p1,m1=section(hi,active);r.update(method0=m0,method1=m1)
                if p0.keys()!=p1.keys():
                    if os.environ.get("CSF_BLADE_DISABLE_LAYER_MERGE") == "1":
                        raise ValueError("Different domain partitions; same-layer merge disabled")
                    from repartition_domains import harmonize
                    a,b=harmonize(p0,p1)
                    try:p,q=conform_pair(a,b)
                    except ValueError:p,q=transition_pair(a,b)
                    method="same_layer_merge"
                else:
                    try:p,q=conform_pair(p0,p1);method="strict"
                    except ValueError:p,q=transition_pair(p0,p1);method="edge_contraction"
                ends=[{n:radial.ccw(project(v,s)) for n,v in ps.items()} for s,ps in ((lo,p),(hi,q))]
                canonical=[layer_unions({n:project(v,s) for n,v in ps.items()}) for s,ps in ((lo,p0),(hi,p1))]
                if max(compare_sections(layer_unions(x),y) for x,y in zip(ends,canonical))>TOL:raise ValueError("Endpoint geometry changed")
                result={f"S{k}":{"z":z,"polygons":{n:{"weight":1.0,"vertices":v.tolist()} for n,v in ps.items()}} for k,(z,ps) in enumerate(zip([z0,z1],ends))}
                file.write_text("# Geometry only; units m.\n"+yaml.dump({"CSF":{"sections":result}},Dumper=yaml.CSafeDumper,sort_keys=False))
                read=CSFReader().read_file(str(file))
                if not read.ok or read.field is None:raise ValueError(f"CSFReader: {read.issues}")
                overlap,outside=validate_field(read.field,project(geometry(lo)[0],lo),project(geometry(hi)[0],hi),args.samples,args.max_outside)
                r.update(status="PASS",domains=len(p),max_overlap_m2=overlap,max_outside_m2=outside)
                r["reason"]="" # successful retry method goes into separate log
                action=output/name.replace("segment_","action_")
                action.write_text(f"CSF_ACTIONS:\n  stations:\n    ends: [{z0}, {z1}]\n  actions:\n    - plot_volume_3d:\n        params:\n          equalize_z: true\n    - plot_section_2d:\n        stations: [ends]\n        show_ids: false\n        show_vertex_ids: false\n")
                print(f"{name} PASS {method} overlap={overlap:.9g}",flush=True)
            except Exception as e:
                file.unlink(missing_ok=True)
                r.update(status="FAIL",reason=str(e))
                if depth<args.max_refine:
                    mid=(lo+hi)/2
                    attempt(lo,mid,label+"a",depth+1);attempt(mid,hi,label+"b",depth+1);return
                print(f"{name}: FAIL {e}",flush=True)
            got.append(r)
        attempt(float(row["s0"]),float(row["s1"]),row["file"].removeprefix("segment_").removesuffix(".yaml"),0)
        return got
    global _WORK
    _WORK=retry
    if args.workers==1:results=list(map(retry,rows))
    else:
        with multiprocessing.get_context("fork").Pool(args.workers) as pool:results=list(pool.imap(_job,rows))
    report=[r for group in results for r in group]
    records=[{k:r[k] for k in ("file","s0","s1","z0_m","z1_m","active_layers","domains")} for r in report if r["status"]=="PASS"]
    # Recheck junctions from model files, grouping by original source layer.
    # Only ordinary contiguous accepted pairs are compared.
    from load_composite_blade import section_groups
    prior=None;junctions=[]
    reader=CSFReader()
    for r in records:
        read=reader.read_file(str(output/r["file"]))
        if not read.ok:raise ValueError(f"Cannot reread {r['file']}")
        f=read.field;start=section_groups(f.s0);end=section_groups(f.s1)
        if prior and prior[0]==float(r["s0"]):
            s=float(r["s0"]);changed=set(prior[1])^set(start)
            if changed:
                state="SOURCE_TRANSITION" if all(s in status["source_transitions"][n] for n in changed) else "FAIL"
                diff=math.nan
            else:
                diff=compare_sections(prior[1],start);state="PASS" if diff<=TOL else "FAIL"
            junctions.append(dict(z_m=f.s0.z,status=state,changed_layers=";".join(sorted(changed)),max_layer_difference_m2=diff))
        prior=(float(r["s1"]),end)
    write_rows(output/"audit.csv",report,keys)
    write_rows(output/"segments.csv",records,["file","s0","s1","z0_m","z1_m","active_layers","domains"])
    write_rows(output/"junctions.csv",junctions,["z_m","status","changed_layers","max_layer_difference_m2"])
    complete=len(records)==len(report) and len(junctions)==len(records)-1 and all(r["status"]!="FAIL" for r in junctions)
    status.update(complete=complete,intervals=len(report),passed=len(records),failed=len(report)-len(records),junctions=dict(Counter(r["status"] for r in junctions)),retry_samples=args.samples,retry_max_refine=args.max_refine,observed_max_outside_m2=max(float(r["max_outside_m2"]) for r in report if r["status"]=="PASS"))
    (output/"status.json").write_text(json.dumps(status,indent=2)+"\n")
    print(json.dumps({k:v for k,v in status.items() if k!="source_transitions"},indent=2),flush=True)
    return complete

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--models",type=Path,default=ROOT/"composite_parametric_refined")
    p.add_argument("--output",type=Path,default=ROOT/"composite_retry")
    p.add_argument("--source",type=Path,default=ROOT/"source/IEA-15-240-RWT.yaml")
    p.add_argument("--reinforcements",type=Path,default=ROOT/"reinforcements.yaml")
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--samples",type=int,default=21)
    p.add_argument("--max-refine",type=int,default=1)
    p.add_argument("--max-outside",type=float,default=None)
    a=p.parse_args()
    if a.workers<1 or a.samples<3 or a.max_refine<0:p.error("Invalid resolution")
    raise SystemExit(0 if generate(a) else 2)
if __name__=="__main__":main()

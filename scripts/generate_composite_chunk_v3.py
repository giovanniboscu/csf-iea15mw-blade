"""Generate one composite CSF blade chunk directly from WindIO section data."""
from pathlib import Path
import argparse,csv,os
import numpy as np
import yaml
from shapely.geometry import Polygon, LineString, Point
from shapely.ops import unary_union
from csf.io.csf_reader import CSFReader
from blade_geometry import Blade
from generate_shell_layers import field,resolve_arc,arc_table
from generate_webs import arc_point

ROOT=Path(__file__).resolve().parent.parent
TOL=1e-9

def ccw(v):
    v=np.asarray(v,float)
    if np.sum(v[:,0]*np.roll(v[:,1],-1)-v[:,1]*np.roll(v[:,0],-1))<0:
        v=v[::-1].copy()
    return v

def interp(arc,pts,q):
    return np.column_stack([np.interp(q,arc,pts[:,i]) for i in range(2)])

def unique(values,tol=1e-11):
    out=[]
    for x in sorted(values):
        if not out or x-out[-1]>tol:
            out.append(float(x))
    return np.array(out)

def boundaries(layers,anchors,s):
    values=[]
    for l in layers:
        a=resolve_arc(l["start_nd_arc"],anchors,s)
        b=resolve_arc(l["end_nd_arc"],anchors,s)
        if not 0<=a<b<=1:
            raise ValueError(f"Bad arc interval for {l['name']}")
        values.append((a,b,field(l["thickness"],s)))
    return values

def sector_recipe(vals):
    # Boundaries shared by adjoining layers are represented once, with
    # a stable semantic label so both stations have identical topology.
    tags=[(0.,("TE_start",)),(1.,("TE_end",))]
    tags += [(a,(i,"a")) for i,(a,b,t) in enumerate(vals) if t>0]
    tags += [(b,(i,"b")) for i,(a,b,t) in enumerate(vals) if t>0]
    groups=[]
    for v,tag in sorted(tags,key=lambda x:x[0]):
        if groups and abs(v-groups[-1][0])<1e-12:
            groups[-1][1].append(tag)
        else:
            groups.append((v,[tag]))
    return [(v,tuple(sorted(l,key=str))) for v,l in groups]

def section_samples(contours, recipes):
    tables=[arc_table(c) for c in contours]
    output=[[],[]]
    indices=[0]
    for i in range(len(recipes[0])-1):
        frac=[0.,1.]
        for k,(arc,pts) in enumerate(tables):
            a,b=recipes[k][i][0],recipes[k][i+1][0]
            frac.extend((arc[(arc>a)&(arc<b)]-a)/(b-a))
        q=unique(frac)
        for k,(arc,pts) in enumerate(tables):
            a,b=recipes[k][i][0],recipes[k][i+1][0]
            path=interp(arc,pts,a+(b-a)*q)
            output[k].extend(path if i==0 else path[1:])
        indices.append(indices[-1]+len(q)-1)
    return [np.asarray(p) for p in output],indices

def clip_kernel(k,p):
    p=ccw(np.asarray(p.exterior.coords)[:-1])
    for a,b in zip(p,np.roll(p,-1,axis=0)):
        e=b-a
        if np.linalg.norm(e)<1e-14:continue
        d=e[0]*(k[:,1]-a[1])-e[1]*(k[:,0]-a[0])
        ok=d>=-1e-13
        if ok.all():continue
        if not ok.any():return np.empty((0,2))
        points=[]
        for i,j in enumerate(np.r_[np.arange(1,len(k)),0]):
            if ok[i]:points.append(k[i])
            if ok[i]!=ok[j]:points.append(k[i]+d[i]/(d[i]-d[j])*(k[j]-k[i]))
        k=np.asarray(points)
        if len(k)<3:return np.empty((0,2))
    return k

def check_partition(polys,outer,context):
    shapes={name:Polygon(v) for name,v in polys.items()}
    for name,p in shapes.items():
        if not p.is_valid or p.area<=0:
            raise ValueError(f"{context}: invalid polygon {name}")
        if p.difference(outer).area>TOL:
            raise ValueError(f"{context}: {name} extends outside the original envelope")
    items=list(shapes.items())
    for i,(a,p) in enumerate(items):
        for b,q in items[i+1:]:
            overlap=p.intersection(q).area
            if overlap>TOL:
                raise ValueError(f"{context}: {a} and {b} overlap by {overlap:.9g} m²")
    return shapes

def shell_section(path,indices,vals,recipe,layers):
    # Build nested offset shells; use common radial cuts as partition
    # boundaries, preventing overlapping mitered ribbons at sharp corners.
    outer=Polygon(path[:-1])
    stacks=[]
    depths={0.}
    for i in range(len(indices)-1):
        mid=(recipe[i][0]+recipe[i+1][0])/2
        depth=0.
        entries=[]
        for j,(lo,hi,t) in enumerate(vals):
            if t<=0 or not lo<mid<hi:
                continue
            entries.append((j,depth,depth+t))
            depth+=t
            depths.add(round(depth,12))
        stacks.append(entries)
    regions={}
    x0,y0,x1,y1=outer.bounds
    kernel=np.array([[x0,y0],[x1,y0],[x1,y1],[x0,y1]])
    for depth in sorted(depths):
        region=outer.buffer(-depth,join_style=2) if depth else outer
        if region.geom_type!="Polygon" or region.is_empty:
            raise ValueError(f"Offset shell collapsed or split at depth {depth}")
        regions[depth]=region
        kernel=clip_kernel(kernel,region)
        if len(kernel)<3 or Polygon(kernel).area<1e-14:
            raise ValueError(f"No common visibility kernel at depth {depth}")
    center=np.asarray(Polygon(kernel).centroid.coords[0])
    cache={0.:path}
    def at_depth(depth):
        depth=round(depth,12)
        if depth not in cache:
            region=regions[depth]
            if region.geom_type!="Polygon" or not region.contains(Point(center)):
                raise ValueError("Offset shell has collapsed or split")
            points=[]
            for q in path[:-1]:
                ray=LineString([center,q])
                inter=region.intersection(ray)
                if inter.geom_type!="LineString":
                    raise ValueError(f"Offset shell is not star-shaped about section centroid at depth {depth}, intersection {inter.geom_type}, ray {q}")
                pts=np.asarray(inter.coords)
                r=pts[np.argmax(np.linalg.norm(pts-center,axis=1))]
                points.append(r)
            cache[depth]=np.vstack([points,points[0]])
        return cache[depth]
    # Insert all neighbouring depth breakpoints on every shared radial cut.
    # This ensures the actual shared edge vertices interpolate identically.
    def cuts(i):
        left=stacks[(i-1)%len(stacks)]
        right=stacks[i%len(stacks)]
        return unique([0.]+[x for _,d,e in left+right for x in (d,e)])
    polys={}
    for i,entries in enumerate(stacks):
        a,b=indices[i],indices[i+1]
        left=cuts(i);right=cuts(i+1)
        for j,d,e in entries:
            p=at_depth(d)[a:b+1]
            q=at_depth(e)[a:b+1]
            edger=[at_depth(x)[b] for x in right if d+1e-11<x<e-1e-11]
            edgel=[at_depth(x)[a] for x in left[::-1] if d+1e-11<x<e-1e-11]
            polys[f"{layers[j]['name']}__{i:02d}"]=ccw(np.vstack([p,*edger,q[::-1],*edgel]))
    return polys

def web_section(contour,cavity,anchor,layers,s):
    a=arc_point(contour,field(anchor["start_nd_arc"],s))
    b=arc_point(contour,field(anchor["end_nd_arc"],s))
    d=(b-a)/np.linalg.norm(b-a)
    n=np.array([-d[1],d[0]])
    if n[1]<0:n=-n
    t=np.array([field(l["thickness"],s) for l in layers])
    if np.any(t<=0):raise ValueError("Selected chunk must have positive web thickness")
    h=4*np.linalg.norm(np.ptp(contour,axis=0))
    c=(a+b)/2
    offsets=np.r_[-t.sum()/2,-t.sum()/2+np.cumsum(t)]
    out={}
    for i,l in enumerate(layers):
        p,q=offsets[i:i+2]
        strip=Polygon([c-h*d+p*n,c+h*d+p*n,c+h*d+q*n,c-h*d+q*n])
        result=strip.intersection(cavity)
        # The baseline reproduces the original strict clipping path.
        if os.environ.get("CSF_BLADE_LEGACY_WEB_CLIP") == "1":
            if result.geom_type!="Polygon" or result.is_empty or len(result.interiors):
                raise ValueError(f"Web {l['name']} has unsupported clipping topology")
        if result.geom_type!="Polygon":
            # GEOS may return a valid web polygon plus zero-area contacts
            # or roundoff fragments. Retain the actual area-bearing region.
            # Do not discard any substantial positive-area component.
            def parts(g):
                if g.geom_type=="Polygon":
                    return [g] if not g.is_empty else []
                return [p for child in getattr(g,"geoms",[]) for p in parts(child)]
            pieces=sorted(parts(result),key=lambda p:p.area,reverse=True)
            residue=sum(p.area for p in pieces[1:])
            if not pieces or residue>1e-14:
                raise ValueError(f"Web {l['name']} has unsupported clipping topology (secondary area {residue:.9g} m²)")
            print(f"Web {l['name']}: discarded only zero-dimensional contacts or numerical residue ({residue:.9g} m²)",flush=True)
            result=pieces[0]
        if result.is_empty or (os.environ.get("CSF_BLADE_LEGACY_WEB_CLIP") != "1" and result.area<=0) or len(result.interiors):
            raise ValueError(f"Web {l['name']} has unsupported clipping topology")
        v=ccw(np.asarray(result.exterior.coords)[:-1])
        # Start each ring on the leading-side offset at the suction-side end.
        coord=(v-c)@n
        near=np.flatnonzero(np.abs(coord-p)<1e-8)
        if not len(near):raise ValueError("Missing web strip side after clipping")
        start=near[np.argmin((v[near]-c)@d)]
        out[l["name"]]=np.roll(v,-start,axis=0)
    return out

def match_rings(v,w):
    # Preserve every existing corner, adding only collinear samples to
    # establish equal vertex counts in the two sections.
    def table(p):
        p=np.vstack([p,p[0]])
        a=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
        return a/a[-1],p
    a,p=table(v); b,q=table(w)
    t=unique(np.r_[a,b])
    return interp(a,p,t)[:-1],interp(b,q,t)[:-1]

def generate(source,reinf,manifest,segment,output):
    raw=yaml.safe_load(source.read_text())
    data=yaml.safe_load(reinf.read_text())
    st=data["components"]["blade"]["structure"]
    orig=raw["components"]["blade"]["structure"]
    if any(st[k]!=orig[k] for k in ("webs","layers","anchors")) or data["materials"]!=raw["materials"]:
        raise ValueError("Extracted data differ from source")
    rows=list(csv.DictReader(manifest.open()))
    row=next(r for r in rows if r["file"]==segment)
    ss=np.array([float(row["s0"]),float(row["s1"])])
    zs=[float(row["z0_m"]),float(row["z1_m"])]
    blade=Blade(source,int(row["vertices"])+1,"rthick")
    _,contours,axes,us,vs=blade.evaluate(ss)
    if not np.allclose(zs,axes[:,2],rtol=0,atol=1e-10):raise ValueError("Manifest z mismatch")
    anchors={a["name"]:a for a in st["anchors"]}
    shell=[l for l in st["layers"] if "web" not in l]
    vals=[boundaries(shell,anchors,s) for s in ss]
    recipes=[sector_recipe(v) for v in vals]
    if [t for _,t in recipes[0]] != [t for _,t in recipes[1]]:
        raise ValueError("Arc-boundary topology differs between endpoints")
    paths,indices=section_samples(contours,recipes)
    polys=[]
    for k,s in enumerate(ss):
        outer=Polygon(contours[k])
        sh=shell_section(paths[k],indices,vals[k],recipes[k],shell)
        shapes=check_partition(sh,outer,f"S{k} shell")
        cavity=outer.difference(unary_union(list(shapes.values())))
        if cavity.is_empty:raise ValueError("No inner cavity")
        if cavity.geom_type=="MultiPolygon":
            cavity=max(cavity.geoms,key=lambda p:p.area)
        for w in st["webs"]:
            name=w["name"]
            layers=[l for l in st["layers"] if l.get("web")==name]
            sh.update(web_section(contours[k],cavity,anchors[name],layers,s))
        check_partition(sh,outer,f"S{k} composite")
        polys.append(sh)
    from conforming_boundaries import conform_pair
    polys=conform_pair(*polys)
    result={}
    for k in range(2):
        ps={}
        for name,v in polys[k].items():
            xyz=axes[k]+v[:,0,None]*us[k]+v[:,1,None]*vs[k]
            ps[name]={"weight":1.0,"vertices":ccw(xyz[:,:2]).tolist()}
        result[f"S{k}"]={"z":zs[k],"polygons":ps}
    # Verify a common, refined outer contour at the endpoints and interior
    # stations. Record geometric drift relative to the original CSF contour.
    a,b=result["S0"]["polygons"],result["S1"]["polygons"]
    original=[axes[k]+contours[k][:,0,None]*us[k]+contours[k][:,1,None]*vs[k] for k in range(2)]
    refined=[axes[k]+paths[k][:-1,0,None]*us[k]+paths[k][:-1,1,None]*vs[k] for k in range(2)]
    max_drift=0.
    for s in np.linspace(0,1,11):
        p={name:(1-s)*np.array(a[name]["vertices"])+s*np.array(b[name]["vertices"]) for name in a}
        out=Polygon((1-s)*refined[0][:,:2]+s*refined[1][:,:2])
        old=Polygon((1-s)*original[0][:,:2]+s*original[1][:,:2])
        if s in (0.,1.) and old.symmetric_difference(out).area>TOL:
            raise ValueError("Endpoint outer geometry changed")
        max_drift=max(max_drift,out.boundary.hausdorff_distance(old.boundary))
        check_partition(p,out,f"Interpolated section {s:.2f}")
    print(f"Maximum sampled outer-contour drift: {max_drift:.9g} m")
    output.mkdir(parents=True,exist_ok=True)
    file=output/segment
    if file.exists():raise FileExistsError(file)
    file.write_text("# Composite geometry only; units m.\n"+yaml.safe_dump({"CSF":{"sections":result}},sort_keys=False))
    read=CSFReader().read_file(str(file))
    if not read.ok or read.field is None:raise RuntimeError(read.issues)
    (output/"action.yaml").write_text(f"CSF_ACTIONS:\n  stations:\n    ends: [{zs[0]}, {zs[1]}]\n  actions:\n    - plot_volume_3d:\n        params:\n          equalize_z: true\n    - plot_section_2d:\n        stations: [ends]\n        show_ids: false\n        show_vertex_ids: false\n")
    print(f"{file}: {len(a)} domains, z={zs}, validated 11 sampled sections")
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=ROOT/"source/IEA-15-240-RWT.yaml")
    p.add_argument("--reinforcements",type=Path,default=ROOT/"reinforcements.yaml")
    p.add_argument("--manifest",type=Path,default=ROOT/"reference/segments.csv")
    p.add_argument("--segment",default="segment_0030.yaml")
    p.add_argument("--output",type=Path,default=ROOT/"composite_trial")
    a=p.parse_args()
    generate(a.source,a.reinforcements,a.manifest,a.segment,a.output)
if __name__=="__main__":main()

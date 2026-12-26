"""Load only a complete validated collection of composite CSF YAMLs."""
from pathlib import Path
import argparse,csv,json,math
from csf.CSFStacked import CSFStacked
from csf.io.csf_reader import CSFReader
from shapely.geometry import Polygon
from shapely.ops import unary_union

ROOT=Path(__file__).resolve().parent.parent
TOL=1e-9

def section_groups(section):
    groups={}
    for p in section.polygons:
        name=p.name.split("__")[0]
        groups.setdefault(name,[]).append(Polygon([(v.x,v.y) for v in p.vertices]))
    return {n:unary_union(g) for n,g in groups.items()}

def load_stack(directory):
    directory=Path(directory)
    status=json.loads((directory/"status.json").read_text())
    if not status["complete"]:
        raise ValueError(f"Incomplete blade: {status['failed']} failed intervals; inspect audit.csv and junctions.csv")
    with (directory/"segments.csv").open(newline="") as f:rows=list(csv.DictReader(f))
    if not rows or len(rows)!=status["intervals"]:raise ValueError("Invalid manifest count")
    if float(rows[0]["s0"])!=0 or float(rows[-1]["s1"])!=1:raise ValueError("Incomplete normalized span")
    stack=CSFStacked();reader=CSFReader();prev=None;continuous=transitions=0
    bounds=status["source_transitions"]
    for row in rows:
        result=reader.read_file(str(directory/row["file"]))
        if not result.ok or result.field is None:raise ValueError(f"{row['file']}: {result.issues}")
        f=result.field
        if [f.s0.z,f.s1.z]!=[float(row["z0_m"]),float(row["z1_m"])]:raise ValueError("Manifest z mismatch")
        start,end=section_groups(f.s0),section_groups(f.s1)
        active=set(row["active_layers"].split(";"))
        if set(start)!=active or set(end)!=active:raise ValueError("Layer manifest mismatch")
        if len(f.s0.polygons)!=int(row["domains"]) or len(f.s1.polygons)!=int(row["domains"]):raise ValueError("Domain manifest mismatch")
        if prev is not None:
            last,last_s,last_z=prev
            s=float(row["s0"])
            if last_s!=s or last_z!=f.s0.z:raise ValueError("Noncontiguous manifest")
            change=set(last)^set(start)
            if change:
                if not all(s in bounds[n] for n in change):raise ValueError("Unexpected layer transition")
                transitions+=1
            else:
                diff=max(last[n].symmetric_difference(start[n]).area for n in start)
                if diff>TOL:raise ValueError(f"Geometrically inconsistent junction at {f.s0.z}: {diff} m²")
                continuous+=1
        stack.append(f)
        prev=(end,float(row["s1"]),f.s1.z)
    stack.validate_contiguity()
    print(f"Loaded {len(stack.segments)} composite CSF YAML files.")
    print(f"Global z interval: [{stack.segments[0].z_start}, {stack.segments[-1].z_end}] m")
    print(f"{continuous} geometrically matching junctions; {transitions} prescribed layer transitions.")
    print("No structural analysis performed.")
    return stack

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--models",type=Path,default=ROOT/"composite_generated")
    p.add_argument("--show",action="store_true")
    a=p.parse_args()
    stack=load_stack(a.models)
    if a.show:
        import matplotlib.pyplot as plt
        ax=stack.plot_volume_3d_global(title="IEA 15 MW composite blade - CSFStacked",wire=True,colors=True,line_percent=5,line_width=0.5)
        ax.set_xlabel("X [m]");ax.set_ylabel("Y [m]");ax.set_zlabel("Z [m]")
        plt.show()
if __name__=="__main__":main()

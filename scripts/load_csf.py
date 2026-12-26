"""Read the independent YAML models and append them to CSFStacked. No analysis."""
from pathlib import Path
import argparse
import csv
import math
from csf.io.csf_reader import CSFReader
from csf.io.csf_issues import CSFIssues
from csf.CSFStacked import CSFStacked

ROOT=Path(__file__).resolve().parent.parent

def same_section(a,b):
    if a.z != b.z or len(a.polygons)!=len(b.polygons):
        return False
    return all(p.name==q.name and p.vertices==q.vertices and p.weight==q.weight
               for p,q in zip(a.polygons,b.polygons))

def load_stack(directory):
    directory=Path(directory)
    with (directory/"segments.csv").open(newline="") as f:
        rows=list(csv.DictReader(f))
    if not rows:
        raise ValueError("Empty segment manifest")
    stack=CSFStacked()
    previous=None
    reader=CSFReader()
    for row in rows:
        path=directory/row["file"]
        result=reader.read_file(str(path))
        if not result.ok or result.field is None:
            raise RuntimeError(f"{path}: {CSFIssues.format_report(result.issues)}")
        field=result.field
        if not (math.isclose(field.s0.z,float(row["z0_m"]),rel_tol=0,abs_tol=1e-10)
                and math.isclose(field.s1.z,float(row["z1_m"]),rel_tol=0,abs_tol=1e-10)):
            raise ValueError(f"Manifest z mismatch in {path}")
        if any(len(sec.polygons)!=1 or len(sec.polygons[0].vertices)!=int(row["vertices"])
               for sec in (field.s0,field.s1)):
            raise ValueError(f"Unexpected polygon layout in {path}")
        if previous is not None and not same_section(previous.s1,field.s0):
            raise ValueError(f"Discontinuous junction at {path}")
        stack.append(field)
        previous=field
    stack.validate_contiguity()
    return stack

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--models",type=Path,default=ROOT/"models")
    a=p.parse_args()
    stack=load_stack(a.models)
    print(f"Loaded {len(stack.segments)} CSF YAML files into CSFStacked.")
    print(f"Global z interval: [{stack.segments[0].z_start}, {stack.segments[-1].z_end}] m")
    print(f"Verified {len(stack.segments)-1} geometrically identical junctions.")
    print("No section or structural analysis performed.")

    import matplotlib.pyplot as plt

    ax = stack.plot_volume_3d_global(
        title="IEA 15 MW blade - CSFStacked",
        wire=True,
        colors=True,
        line_percent=100,
        line_width=0.1,
        box_aspect_scale=(1.0, 1.0, 0.3)
    )
    ax.set_xlabel("X [m]")
    ax.set_ylabel("Y [m]")
    ax.set_zlabel("Z [m]")
    plt.show()

if __name__=="__main__":
    main()

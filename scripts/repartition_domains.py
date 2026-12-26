"""Merge connected domains of the same original layer and match partitions.
All retained layer geometry is checked by symmetric difference. A change
that requires vanishing or splitting disconnected polygons is rejected.
"""
import numpy as np
from scipy.optimize import linear_sum_assignment
from shapely.geometry import Polygon
from generate_composite_blade import layer_name,layer_unions,compare_sections,TOL
from generate_composite_chunk_v3 import ccw

def merge_small(g,count):
    g=list(g)
    while len(g)>count:
        best=None
        for i in sorted(range(len(g)),key=lambda i:g[i].area):
            candidates=[]
            for j in range(len(g)):
                if j==i:continue
                q=g[i].union(g[j])
                if q.geom_type=="Polygon" and not q.interiors and q.is_valid:
                    candidates.append((g[i].boundary.intersection(g[j].boundary).length,j,q))
            if candidates:
                _,j,q=max(candidates,key=lambda x:x[0]);best=i,j,q;break
        if best is None:return g
        i,j,q=best;g=[v for k,v in enumerate(g) if k not in (i,j)]+[q]
    return g

def harmonize(a,b):
    out=[{},{}]
    for name in sorted(set(layer_name(n) for n in a)):
        gs=[[Polygon(v) for n,v in p.items() if layer_name(n)==name] for p in (a,b)]
        n=min(map(len,gs))
        gs=[merge_small(g,n) for g in gs]
        if len(gs[0])!=len(gs[1]):raise ValueError(f"{name} cannot merge {list(map(len,gs))}")
        ca,cb=[np.array([g.centroid.coords[0] for g in p]) for p in gs]
        ii,jj=linear_sum_assignment(np.linalg.norm(ca[:,None]-cb[None],axis=-1))
        for k,(i,j) in enumerate(zip(ii,jj)):
            key=f"{name}__matched{k:02d}"
            for d,g in enumerate((gs[0][i],gs[1][j])):
                out[d][key]=ccw(np.array(g.exterior.coords)[:-1])
    if max(compare_sections(layer_unions(x),layer_unions(y)) for x,y in zip((a,b),out))>TOL:raise ValueError("Merge altered layer geometry")
    return out

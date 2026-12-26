"""Experimental topology correspondence by contraction of interface edges.
No polygon or material thickness is removed; all resulting fields require geometric checks.
"""
import numpy as np
from functools import lru_cache
from conforming_boundaries import noded_rings,common_points

def align(a,b):
    # All cyclic shifts of b; select unique minimum insert/delete edit sequence.
    la=[x[0] for x in a]; lb=[x[0] for x in b]
    sols=[]
    for shift in range(len(b)):
        bi=list(range(shift,len(b)))+list(range(shift))
        @lru_cache(None)
        def f(i,j):
            if i==len(a) and j==len(b):return (0,())
            candidates=[]
            if i<len(a) and j<len(b) and la[i]==lb[bi[j]]:
                k,p=f(i+1,j+1);candidates.append((k,((i,bi[j]),)+p))
            if i<len(a):
                k,p=f(i+1,j);candidates.append((k+1,((i,None),)+p))
            if j<len(b):
                k,p=f(i,j+1);candidates.append((k+1,((None,bi[j]),)+p))
            return min(candidates,key=lambda x:x[0])
        sols.append(f(0,0))
    return min(sols,key=lambda x:x[0])[1]

def pair(p0,p1):
    if p0.keys()!=p1.keys():raise ValueError("Domain keys differ")
    v0,c0=noded_rings(p0);v1,c1=noded_rings(p1)
    final=[{},{}]
    # Sample actual interface chain in both sections at common normalized arc.
    # A missing interface is collapsed to the start of the next surviving chain.
    prep={}
    for name in p0:
        al=align(c0[name],c1[name]);prep[name]=al
        for k,(v,c) in enumerate(((v0,c0),(v1,c1))):
            selected=[x[k] for x in al]
            paths=[]
            for j,idx in enumerate(selected):
                if idx is not None:paths.append(v[c[name][idx][1]])
                else:
                    nxt=next(selected[(j+d)%len(selected)] for d in range(1,len(selected)+1) if selected[(j+d)%len(selected)] is not None)
                    pt=v[c[name][nxt][1][0]]
                    paths.append(np.vstack([pt,pt]))
            final[k][name]=paths
    out=[{},{}]
    for name in p0:
        rings=[[],[]]
        for a,b in zip(final[0][name],final[1][name]):
            if np.linalg.norm(np.diff(a,axis=0),axis=1).sum()==0:
                x=np.repeat(a[:1],len(b),axis=0);y=b
            elif np.linalg.norm(np.diff(b,axis=0),axis=1).sum()==0:
                x=a;y=np.repeat(b[:1],len(a),axis=0)
            else:x,y=common_points(a,b)
            rings[0].append(x[:-1]);rings[1].append(y[:-1])
        for k in range(2):out[k][name]=np.vstack(rings[k])
    return out

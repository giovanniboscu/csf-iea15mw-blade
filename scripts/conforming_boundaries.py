"""Experimental shared-boundary correspondence between two polygon partitions."""
import numpy as np
from shapely.geometry import LineString, Point
from shapely.strtree import STRtree
from collections import defaultdict

EPS=1e-9

def noded_rings(polys):
    vals=np.concatenate(list(polys.values()))
    pts=[Point(v) for v in vals]
    tree=STRtree(pts)
    parent=list(range(len(vals)))
    def find(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for i,j in zip(*tree.query(pts,predicate="dwithin",distance=EPS)):
        a,b=find(int(i)),find(int(j))
        if a!=b:parent[max(a,b)]=min(a,b)
    roots=np.array([find(i) for i in range(len(vals))])
    ring={}
    off=0
    for name,p in polys.items():
        ids=roots[off:off+len(p)];off+=len(p)
        out=[]
        for i,j in zip(ids,np.roll(ids,-1)):
            if i==j:continue
            u,v=vals[i],vals[j];d=v-u;ll=d@d
            cand=tree.query(LineString([u,v]),predicate="dwithin",distance=EPS)
            candidates=set(roots[cand])-set(ids)
            candidates.update([i,j])
            t=[(float((vals[k]-u)@d/ll),int(k)) for k in candidates if k not in (i,j)]
            out.append(int(i))
            out.extend(k for f,k in sorted(t) if EPS< f*np.sqrt(ll) and EPS<(1-f)*np.sqrt(ll))
        if len(set(out))!=len(out):raise ValueError(f"Repeated boundary node in {name}")
        ring[name]=out
    owners=defaultdict(list)
    for name,ids in ring.items():
        for i,j in zip(ids,ids[1:]+ids[:1]):
            owners[tuple(sorted((i,j)))].append(name)
    if any(len(x)>2 for x in owners.values()):raise ValueError("Nonmanifold shared edge")
    chains={}
    for name,ids in ring.items():
        labels=[]
        for i,j in zip(ids,ids[1:]+ids[:1]):
            adj=owners[tuple(sorted((i,j)))]
            labels.append(next((x for x in adj if x!=name),"~free"))
        starts=[i for i in range(len(ids)) if labels[i]!=labels[i-1]]
        if not starts:
            if all(label == "~free" for label in labels):
                other_nodes = {
                    node
                    for other, nodes in ring.items()
                    if other != name
                    for node in nodes
                }
                contacts = [i for i, node in enumerate(ids)
                            if node in other_nodes]
                if len(contacts) == 1:
                    starts = contacts
            if not starts:
                raise ValueError(f"No interface corner in {name}")
        raw=[]
        for i,nexti in zip(starts,starts[1:]+[starts[0]+len(ids)]):
            chain=[ids[k%len(ids)] for k in range(i,nexti+1)]
            raw.append((labels[i],chain))
        sigs=[tuple(x[0] for x in raw[i:]+raw[:i]) for i in range(len(raw))]
        best=min(sigs)
        if sigs.count(best)>1:raise ValueError(f"Ambiguous cyclic interface order in {name}")
        i=sigs.index(best)
        chains[name]=raw[i:]+raw[:i]
    return vals,chains

def common_points(a,b):
    def arc(x):
        d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(x,axis=0),axis=1))]
        return d/d[-1]
    aa,bb=arc(a),arc(b)
    ts=[]
    for t in sorted(np.r_[aa,bb]):
        if not ts or t-ts[-1]>1e-12:ts.append(t)
    return [np.column_stack([np.interp(ts,t,p[:,i]) for i in range(2)]) for t,p in ((aa,a),(bb,b))]

def conform_pair(p0,p1):
    if p0.keys()!=p1.keys():raise ValueError("Domain keys differ")
    v0,c0=noded_rings(p0);v1,c1=noded_rings(p1)
    for name in c0:
        if [x[0] for x in c0[name]]!=[x[0] for x in c1[name]]:
            raise ValueError(f"Interface topology differs in {name}: {[x[0] for x in c0[name]]} vs {[x[0] for x in c1[name]]}")
    final=[{},{}]
    done={}
    for name,c in c0.items():
        for i,(adj,nodes) in enumerate(c):
            key=(name,i)
            if key in done:continue
            arr=common_points(v0[nodes],v1[c1[name][i][1]])
            done[key]=arr
            if adj!="~free":
                candidates=[j for j,(other,ns) in enumerate(c0[adj]) if other==name and ns==nodes[::-1]]
                if len(candidates)!=1:raise ValueError(f"Missing reversed interface {name} / {adj}")
                j=candidates[0]
                if c1[adj][j][1]!=c1[name][i][1][::-1]:
                    raise ValueError(f"Shared interface correspondence changed {name} / {adj}")
                done[(adj,j)]=[a[::-1] for a in arr]
    for name,c in c0.items():
        for k in range(2):
            final[k][name]=np.vstack([done[(name,i)][k][:-1] for i in range(len(c))])
    return final

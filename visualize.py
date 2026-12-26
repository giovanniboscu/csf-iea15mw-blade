"""Plot the saved CSF polygon endpoints and their linear interpolation; no gap filling."""
import argparse,csv,math
from pathlib import Path
import numpy as np
import yaml
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from mpl_toolkits.mplot3d.art3d import Line3DCollection
ROOT=Path(__file__).resolve().parent

def rows(directory):
    with (directory/'segments.csv').open() as f: return list(csv.DictReader(f))

def endpoints(directory,r):
    s=yaml.load((directory/r['file']).read_text(),Loader=yaml.CSafeLoader)['CSF']['sections']; a,b=s['S0'],s['S1']
    if set(a['polygons'])!=set(b['polygons']): raise ValueError('Polygon correspondence mismatch')
    for name,p in a['polygons'].items():
        v=np.asarray(p['vertices']); w=np.asarray(b['polygons'][name]['vertices'])
        if v.shape!=w.shape: raise ValueError('Vertex correspondence mismatch')
        yield name,v,w

def at(v,w,z,a,b): return v+(w-v)*((z-a)/(b-a))
def closed(v): return np.vstack([v,v[0]])
def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('mode',choices=['section','sections','sector','full']); p.add_argument('--model',choices=['reference','composite'],default='composite'); p.add_argument('--directory',type=Path); p.add_argument('--x',type=float); p.add_argument('--xi',type=float); p.add_argument('--xf',type=float); p.add_argument('--step',type=float); p.add_argument('--line-percent',type=float,default=5); p.add_argument('--line-width',type=float,default=0.1); p.add_argument('--aspect',type=float,default=1.0,help='Longitudinal Z display scale for full and sector views (1 = true proportions)'); p.add_argument('--save',type=Path); p.add_argument('--no-show',action='store_true'); a=p.parse_args()
    if not math.isfinite(a.aspect) or a.aspect<=0: p.error('--aspect must be finite and positive')
    d=a.directory or ROOT/a.model; rr=rows(d); lo=float(rr[0]['z0_m']); hi=float(rr[-1]['z1_m']); colors={}
    def color(n):
        n=n.split('__')[0]; return colors.setdefault(n,plt.get_cmap('tab20')(len(colors)%20))
    if a.mode in ('section','sections'):
        if a.mode=='section':
            if a.x is None: p.error('--x required')
            stations=[a.x]
        else:
            if None in (a.xi,a.xf,a.step) or not all(map(math.isfinite,(a.xi,a.xf,a.step))) or a.step<=0 or a.xf<a.xi: p.error('Require finite xi <= xf and step > 0')
            stations=list(np.arange(a.xi,a.xf,a.step))+[a.xf]
        if any(not math.isfinite(z) or not lo<=z<=hi for z in stations): p.error('Station outside span')
        for i,z in enumerate(stations):
            r=next((r for r in rr if float(r['z0_m'])<=z<=float(r['z1_m'])),None)
            if r is None: print(f'{z}: UNAVAILABLE (gap)'); continue
            fig,ax=plt.subplots(); polys=[]; cc=[]
            for n,v,w in endpoints(d,r): polys.append(at(v,w,z,float(r['z0_m']),float(r['z1_m']))); cc.append(color(n))
            ax.add_collection(PolyCollection(polys,facecolors=cc,edgecolors='black',linewidths=.2)); ax.autoscale(); ax.set_aspect('equal'); ax.set(xlabel='X [m]',ylabel='Y [m]',title=f'Section Z = {z:g} m')
            if a.save: fig.savefig(a.save if len(stations)==1 else a.save.with_name(f'{a.save.stem}_{i:03d}{a.save.suffix}'),dpi=140)
    else:
        start,end=(lo,hi) if a.mode=='full' else (a.xi,a.xf)
        if None in (start,end) or not lo<=start<end<=hi: p.error('Require span limits within model and xi < xf')
        if not 0<a.line_percent<=100: p.error('line-percent must be in (0,100]')
        fig=plt.figure(figsize=(12,8)); ax=fig.add_subplot(projection='3d'); lines=[]; cc=[]
        for r in rr:
            x,y=float(r['z0_m']),float(r['z1_m']); l,h=max(x,start),min(y,end)
            if l>=h: continue
            for n,v,w in endpoints(d,r):
                v0,v1=at(v,w,l,x,y),at(v,w,h,x,y); c=color(n)
                q0=np.column_stack([closed(v0),np.full(len(v0)+1,l)]); q1=np.column_stack([closed(v1),np.full(len(v1)+1,h)])
                lines.extend([q0,q1]); cc.extend([c,c]); stride=max(1,round(100/a.line_percent))
                for j in range(0,len(v0),stride): lines.append(np.array([q0[j],q1[j]])); cc.append(c)
        if not lines: p.error('No accepted geometry in requested sector')
        ax.add_collection3d(Line3DCollection(lines,colors=cc,linewidths=a.line_width),autolim=False); pts=np.concatenate(lines); ax.auto_scale_xyz(*pts.T); span=np.maximum(np.ptp(pts,axis=0),1e-6); span[2]*=a.aspect; ax.set_box_aspect(span); ax.set(xlabel='X [m]',ylabel='Y [m]',zlabel='Z [m]',title=f'{a.model}: {start:g}–{end:g} m (accepted geometry only)')
        if a.save: fig.savefig(a.save,dpi=140)
    if not a.no_show: plt.show()
if __name__=='__main__': main()

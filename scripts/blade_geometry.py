"""Outer blade loft from WindIO, plus geometric vertex interpolation experiment."""
from pathlib import Path
import argparse
import csv
import numpy as np
from scipy.interpolate import PchipInterpolator
import yaml

ROOT=Path(__file__).resolve().parent.parent

class Blade:
    def __init__(self, path, n=241, method="rthick"):
        self.N=n
        d=yaml.safe_load(Path(path).read_text())
        b=d["components"]["blade"]
        o=b["outer_shape"]
        self.axis=[self.field(b["reference_axis"][k]) for k in "xyz"]
        self.chord=self.field(o["chord"])
        self.twist=self.field(o["twist"])
        self.offy=self.field(o["section_offset_y"])
        self.offx=self.field(o.get("section_offset_x",{"grid":[0,1],"values":[0,0]}))
        self.thick=self.field(o["rthick"])
        af={a["name"]:a for a in d["airfoils"]}
        # Equal surface-arc fractions, not equal chordwise x.
        def profile(a):
            p=np.column_stack([a["coordinates"][k] for k in "xy"])
            arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]
            keep=np.r_[True,np.diff(arc)>1e-14]
            return PchipInterpolator(arc[keep]/arc[-1],p[keep],axis=0)(np.linspace(0,1,n))
        self.master_s=np.array([a["spanwise_position"] for a in o["airfoils"]])
        self.master_names=[a["name"] for a in o["airfoils"]]
        self.master_t=np.array([af[name]["rthick"] for name in self.master_names])
        master=np.array([profile(af[name]) for name in self.master_names])
        self.method=method
        if method=="rthick":
            t,idx=np.unique(self.master_t,return_index=True)
            self.profiles=PchipInterpolator(t,master[idx],axis=0,extrapolate=False)
            self.thick_bounds=(t.min(),t.max())
        else:
            self.profiles=PchipInterpolator(self.master_s,master,axis=0,extrapolate=False)
        self.knots=np.unique(np.r_[0,1,self.master_s,*[v["grid"] for v in b["reference_axis"].values()],*[o[k]["grid"] for k in ("chord","twist","section_offset_y","rthick")]])
    @staticmethod
    def field(d):
        return PchipInterpolator(d["grid"],d["values"],extrapolate=False)
    def evaluate(self,s):
        s=np.atleast_1d(s)
        a=np.column_stack([f(s) for f in self.axis])
        t=np.column_stack([f.derivative()(s) for f in self.axis])
        t/=np.linalg.norm(t,axis=1)[:,None]
        # Here y-axis coordinate is identically zero, hence the tangent is in x-z.
        # Rotate about global y to align the plane normal with tangent.
        assert np.max(np.abs(t[:,1]))<1e-12
        ex=np.column_stack((t[:,2],np.zeros(len(s)),-t[:,0]))
        ey=np.tile([0.,1.,0.],(len(s),1))
        th=np.deg2rad(self.twist(s))
        u=np.cos(th)[:,None]*ex-np.sin(th)[:,None]*ey
        v=np.sin(th)[:,None]*ex+np.cos(th)[:,None]*ey
        q=self.profiles(np.clip(self.thick(s),*self.thick_bounds) if self.method=="rthick" else s)
        # airfoil coordinate x is chordwise, y positive suction side.
        local=np.stack((q[:,:,1]*self.chord(s)[:,None]+self.offx(s)[:,None],
                        q[:,:,0]*self.chord(s)[:,None]-self.offy(s)[:,None]),axis=-1)
        # Snap numerically coincident endpoints without closing open trailing edges.
        closed = np.linalg.norm(local[:,0,:]-local[:,-1,:],axis=1)<1e-12
        local[closed,-1,:] = local[closed,0,:]
        p=a[:,None,:]+local[:,:,0,None]*u[:,None,:]+local[:,:,1,None]*v[:,None,:]
        assert np.all(np.isfinite(p))
        assert np.max(np.abs(np.einsum("sni,si->sn",p-a[:,None,:],t)))<1e-10
        return p,local,a,u,v
def area(p):
    x,y=np.moveaxis(p,-1,0)
    return .5*np.abs(np.sum(x*np.roll(y,-1,axis=-1)-y*np.roll(x,-1,axis=-1),axis=-1))
def write_vtk(path,p):
    m,n,_=p.shape
    # Surface only: root and tip uncapped; TE endpoints are retained.
    with open(path,"w") as f:
        f.write("# vtk DataFile Version 3.0\nWindIO blade outer loft; meters\nASCII\nDATASET POLYDATA\n")
        f.write(f"POINTS {m*n} double\n")
        np.savetxt(f,p.reshape(-1,3),fmt="%.10g")
        f.write(f"POLYGONS {(m-1)*(n-1)} {(m-1)*(n-1)*5}\n")
        for i in range(m-1):
            for j in range(n-1):
                k=i*n+j
                f.write(f"4 {k} {k+1} {k+n+1} {k+n}\n")
def study(b,out):
    s=np.unique(np.r_[np.linspace(0,1,4001),b.knots])
    ref,loc,ax,u,v=b.evaluate(s)
    ar=area(loc); assert ar.min()>0
    rows=[]
    for n in [10,20,50,100,200]:
        k=np.linspace(0,1,n+1)
        rows.append(metrics(b,k,s,ref,ax,u,v,ar,str(n)))
    for subdivisions in [1,2,4,8,16]:
        k=np.unique(np.concatenate([np.linspace(a,c,subdivisions+1) for a,c in zip(b.knots[:-1],b.knots[1:])]))
        rows.append(metrics(b,k,s,ref,ax,u,v,ar,f"source_knots_x{subdivisions}"))
    # Pure rotation of a fixed polygon: at midpoint, area ratio cos(delta/2)^2.
    with open(out/"twist_only.csv","w",newline="") as f:
        wr=csv.writer(f); wr.writerow(["segments","max_endpoint_twist_difference_deg","max_midpoint_area_loss_pct"])
        for n in [10,20,50,100,200]:
            delta=np.max(np.abs(np.diff(b.twist(np.linspace(0,1,n+1)))))
            wr.writerow([n,delta,100*np.sin(np.deg2rad(delta)/2)**2])
    # Adaptive bisection; acceptance is sampled, not a rigorous bound.
    for tol in [1.0,0.1]:
        k=adaptive_knots(b,tol)
        rows.append(metrics(b,k,s,ref,ax,u,v,ar,f"adaptive_{tol:g}pct"))
        np.savetxt(out/f"adaptive_{tol:g}pct_knots.csv",np.column_stack([k,b.axis[2](k)]),delimiter=",",header="s,z_m",comments="")
    with open(out/"convergence.csv","w",newline="") as f:
        wr=csv.writer(f); wr.writerow(["scheme","segments","max_point_error_m","rms_point_error_m","max_projected_area_error_pct","s_at_max_area_error","max_area_error_pct_before_98pct_span"]);wr.writerows(rows)
    print("Vertex interpolation experiment:")
    for r in rows: print(r)
def adaptive_knots(b,tol):
    # Use the input breakpoints and test seven interior points per interval.
    # Require both projected-area error and pointwise deviation <= 1 cm.
    def split(lo,hi,depth=0):
        s=np.linspace(lo,hi,9)
        ref,loc,ax,u,v=b.evaluate(s)
        r=metrics(b,np.array([lo,hi]),s,ref,ax,u,v,area(loc),"")
        if r[4]<=tol and r[2]<=.01:
            return [lo]
        if depth>=18:
            raise RuntimeError("adaptive refinement failed")
        mid=(lo+hi)/2
        return split(lo,mid,depth+1)+split(mid,hi,depth+1)
    return np.array([x for lo,hi in zip(b.knots[:-1],b.knots[1:]) for x in split(lo,hi)]+[1.])
def metrics(b,k,s,ref,a,u,v,ar,label):
    p,*_=b.evaluate(k)
    j=np.clip(np.searchsorted(k,s,side="right")-1,0,len(k)-2)
    w=(s-k[j])/(k[j+1]-k[j])
    p=p[j]*(1-w[:,None,None])+p[j+1]*w[:,None,None]
    e=np.linalg.norm(p-ref,axis=2)
    diff=p-a[:,None,:]
    projected=np.stack((np.einsum("sni,si->sn",diff,u),np.einsum("sni,si->sn",diff,v)),axis=-1)
    rel=100*np.abs(area(projected)/ar-1)
    return [label,len(k)-1,float(e.max()),float(np.sqrt(np.mean(e**2))),float(rel.max()),float(s[rel.argmax()]),float(rel[s<=.98].max()) if np.any(s<=.98) else float("nan")]
def plots(b,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    s=np.unique(np.r_[np.linspace(0,1,301),b.knots])
    p,_,a,*_=b.evaluate(s)
    from matplotlib.collections import PolyCollection
    fig=plt.figure(figsize=(14,8),layout="constrained",facecolor="white")
    gs=fig.add_gridspec(3,2,height_ratios=[.85,.65,1.5])
    ax=fig.add_subplot(gs[0,:])
    # Orthographic rendering of the actual 3D surface, without aspect exaggeration.
    # Camera points partly toward the root, and from suction side and above.
    cam=np.array([.78,.55,-.25]); cam/=np.linalg.norm(cam)
    horizontal=np.array([0.,0.,1.]); horizontal-=np.dot(horizontal,cam)*cam
    horizontal/=np.linalg.norm(horizontal)
    vertical=np.cross(cam,horizontal); vertical/=np.linalg.norm(vertical)
    pp=p[::2,::2,:]
    quads=np.stack([pp[:-1,:-1],pp[:-1,1:],pp[1:,1:],pp[1:,:-1]],axis=2).reshape(-1,4,3)
    normals=np.cross(quads[:,1]-quads[:,0],quads[:,3]-quads[:,0])
    normals/=np.maximum(np.linalg.norm(normals,axis=1)[:,None],1e-14)
    # Choose the outward orientation locally, using the reference axis as proxy.
    light=np.array([.7,.6,.35]);light/=np.linalg.norm(light)
    shade=.42+.52*np.abs(normals@light)
    rgb=shade[:,None]*np.array([.27,.68,.79])[None,:]+.07
    order=np.argsort(quads.mean(axis=1)@cam)
    q2=np.stack([quads@horizontal,quads@vertical],axis=-1)
    ax.add_collection(PolyCollection(q2[order],facecolors=rgb[order],edgecolors="face",linewidths=.12))
    ax.autoscale_view();ax.set_aspect("equal",adjustable="box");ax.axis("off")
    ax.set_title("3D outer surface - orthographic, true proportions",fontsize=13)
    ax2=fig.add_subplot(gs[1,:])
    # Root coordinate side projection: all surface points form envelope, with reference axis.
    ax2.fill_between(a[:,2],p[:,:,0].min(axis=1),p[:,:,0].max(axis=1),color="#86c1d0",alpha=.85,label="Section x envelope")
    ax2.plot(a[:,2],a[:,0],color="#13374a",lw=1.5,label="Reference axis")
    ax2.set_aspect("equal",adjustable="box"); ax2.set_xlim(-2,119); ax2.set_xlabel("Reference-axis z [m]");ax2.set_ylabel("x [m]"); ax2.legend(loc="upper right",fontsize=8,ncol=2);ax2.grid(alpha=.2)
    ax3=fig.add_subplot(gs[2,0]); ss=np.array([0,.15,.25,.5,.75,1])
    _,local,*_=b.evaluate(ss)
    colors=plt.cm.viridis(np.linspace(.1,.9,len(ss)))
    for i,q in enumerate(local):
        z=np.vstack([q,q[0]])
        ax3.plot(z[:,1],z[:,0],color=colors[i],label=f"{ss[i]*100:g}%")
    ax3.set_aspect("equal");ax3.set_xlabel("Local chordwise [m]");ax3.set_ylabel("Local normal [m]");ax3.set_title("Untwisted section contours");ax3.legend(ncol=2,fontsize=8);ax3.grid(alpha=.2)
    ax4=fig.add_subplot(gs[2,1])
    ax4.plot(a[:,2],b.chord(s),color="#178297",label="Chord")
    ax4.set_xlabel("Reference-axis z [m]"); ax4.set_ylabel("Chord [m]",color="#178297");ax4.tick_params(axis="y",labelcolor="#178297");ax4.grid(alpha=.2)
    tw=ax4.twinx();tw.plot(a[:,2],b.twist(s),color="#b65c24",label="Twist");tw.set_ylabel("Twist [deg]",color="#b65c24");tw.tick_params(axis="y",labelcolor="#b65c24")
    ax4.set_title("Input chord and twist")
    fig.suptitle("IEA 15 MW reference blade | WindIO 2.0 reconstruction",fontsize=17,fontweight="bold")
    fig.savefig(out/"blade_geometry.png",dpi=180);plt.close(fig)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model",type=Path,default=ROOT/"source/IEA-15-240-RWT.yaml")
    parser.add_argument("--output",type=Path,default=ROOT/"output")
    parser.add_argument("--points",type=int,default=241)
    parser.add_argument("--method",choices=["rthick","span"],default="rthick")
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    b=Blade(args.model,args.points,args.method)
    s=np.unique(np.r_[np.linspace(0,1,301),b.knots])
    p,loc,a,u,v=b.evaluate(s)
    write_vtk(args.output/"blade_surface.vtk",p)
    np.savez_compressed(args.output/"sections.npz",s=s,xyz=p,local_xy=loc,reference_axis=a,u=u,v=v)
    study(b,args.output);plots(b,args.output)
    print("Surface:",p.shape,"reference axis length ~",np.linalg.norm(np.diff(a,axis=0),axis=1).sum())
if __name__=="__main__":main()

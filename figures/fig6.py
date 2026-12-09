import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from s6_aniso import run, energy
from s1b_so3_escape import solid_angle
data={12:([0.5,0.9,1.0,1.02,1.05,1.1,1.15,1.2,1.3],[-7.3000,-7.2969,-7.2946,-7.0573,-5.9838,-4.1035,-1.9237,0.8011,8.3704]),
      24:([0.5,0.9,1.0,1.02,1.05,1.1,1.15,1.2],[-6.4178,-6.4210,-6.4167,-5.9788,-4.6973,-2.0475,2.1914,9.1666]),
      40:([1.0,1.02,1.05,1.06,1.1,1.12,1.15],[-6.1383,-5.6392,-4.0662,-3.4931,-0.1288,2.4998,8.4260])}
lc={}
for R,(l,g) in data.items():
    l=np.array(l); g=np.array(g); i=np.nonzero(g>0)[0][0]; lc[R]=l[i-1]-g[i-1]*(l[i]-l[i-1])/(g[i]-g[i-1])
print("lambda_c:",lc)
fig,axs=plt.subplots(1,4,figsize=(22,5.2))
ax=axs[0]
for R,(l,g) in data.items(): ax.plot(l,g,"o-",label=f"R={R}")
ax.axhline(0,color="k",lw=.8); ax.axvline(1,color="k",ls=":",lw=.8); ax.set_xlabel("λ = ρ_e/ρ_n"); ax.set_ylabel("growth rate of tilt × R²"); ax.legend(); ax.grid(alpha=.3)
ax.set_title("linear stability of the vortex about n\n(<0 stable, >0 axis tilts)",fontsize=11)
ax=axs[1]
Rs=np.array(sorted(lc)); y=1/np.sqrt(np.array([lc[R] for R in Rs])-1); x=np.log(Rs-1.5)
c=(y*np.pi/2-x).mean(); xx=np.linspace(2,4,10)
ax.plot(x,y,"ro",ms=9,label="simulation"); ax.plot(xx,2/np.pi*(xx+c),"k--",label=f"(2/π)·ln(R/a),  a={np.exp(-c):.2f}")
ax.set_xlabel("ln R"); ax.set_ylabel("1/√(λ_c − 1)"); ax.legend(); ax.grid(alpha=.3); ax.set_title("threshold vs size:  λ_c = 1 + [π / 2 ln(R/a)]²",fontsize=11)
print("a_eff",np.exp(-c),"c per size",y*np.pi/2-x)
for k,lam in enumerate([0.8,1.3]):
    R=24; f,inside,X,Y,h,c3=run(50,lam,int(8*R*R/0.1),tilt=0.05)
    n=f[...,:,2]; m=np.where(inside,1.0,np.nan)
    a=n[:-1,:-1];b=n[:-1,1:];cc=n[1:,1:];d=n[1:,:-1]; ok=inside[:-1,:-1]&inside[:-1,1:]&inside[1:,1:]&inside[1:,:-1]
    qd=(solid_angle(a,b,cc)+solid_angle(a,cc,d))*ok/(4*np.pi); Qc=qd[24,24]; Q=qd.sum()-Qc
    ax=axs[2+k]; s=3
    im=ax.imshow(n[...,2]*m,origin="lower",cmap="RdBu_r",vmin=-1,vmax=1,extent=[X.min(),X.max(),Y.min(),Y.max()])
    ax.quiver(X[::s,::s],Y[::s,::s],(n[...,0]*m)[::s,::s],(n[...,1]*m)[::s,::s],scale=26,width=0.004)
    plt.colorbar(im,ax=ax,fraction=0.046); ax.set_xticks([]);ax.set_yticks([])
    ax.set_title(f"λ={lam}: relaxed n (colour n_z)\nn_z at core={n[24:26,24:26,2].mean():.2f},  Q[n] outside core plaquette={Q:+.2f}",fontsize=11)
    print(lam,"core nz",n[24:26,24:26,2].mean(),"Qcore",Qc,"final tilt",h[-1,1],"min nz",n[inside][:,2].min(),"Q",Q,"E",energy(f,inside,c3))
for lam in [1.15,1.5,1.8]:
    f,inside,X,Y,h,c3=run(50,lam,int(8*24*24/0.1),tilt=0.05); n=f[...,:,2]
    a=n[:-1,:-1];b=n[:-1,1:];cc=n[1:,1:];d=n[1:,:-1]; ok=inside[:-1,:-1]&inside[:-1,1:]&inside[1:,1:]&inside[1:,:-1]
    qd=(solid_angle(a,b,cc)+solid_angle(a,cc,d))*ok/(4*np.pi)
    print(lam,"core nz",n[24:26,24:26,2].mean(),"Q outside core",qd.sum()-qd[24,24],"total",qd.sum(),flush=True)
plt.tight_layout(); plt.savefig("../figures/fig6_axis_tilt_threshold.png",dpi=110)

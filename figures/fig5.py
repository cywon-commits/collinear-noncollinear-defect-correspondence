import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from s1_skyrmion_vortices import skyrmion, relax, vorticity, plaquette_flux, proj
L=80; r=-0.3; e0=np.sqrt(-r/2)
# A: pair inherited from a skyrmion
nA,X,Y=skyrmion(L,10,1); eA=relax(nA,r,steps=12000)
wA=np.rint(vorticity(eA,nA)[0]); ys,xs=np.nonzero(wA); posA=[(X[a,b]+.5,Y[a,b]+.5) for a,b in zip(ys,xs)]
print("A zeros",[(p,int(wA[a,b])) for p,(a,b) in zip(posA,zip(ys,xs))])
# B: vortex-antivortex pair on uniform n, same positions
nB=np.zeros_like(nA); nB[...,2]=1
(x1,y1),(x2,y2)=posA[0],posA[1]
th=np.arctan2(Y-y1,X-x1)-np.arctan2(Y-y2,X-x2)
amp=e0*np.tanh(np.hypot(X-x1,Y-y1)/1.5)*np.tanh(np.hypot(X-x2,Y-y2)/1.5)
eB0=np.stack([amp*np.cos(th),amp*np.sin(th),0*th],-1)
def relax_from(e,n,steps,dt=0.1,K=1.0,u=1.0):
    for t in range(steps):
        lap=np.zeros_like(e); cnt=np.zeros(e.shape[:2]+(1,))
        lap[1:]+=e[:-1];cnt[1:]+=1; lap[:-1]+=e[1:];cnt[:-1]+=1; lap[:,1:]+=e[:,:-1];cnt[:,1:]+=1; lap[:,:-1]+=e[:,1:];cnt[:,:-1]+=1
        e2=np.einsum("...i,...i",e,e)[...,None]
        e=proj(e+dt*(K*(lap-cnt*e)-2*r*e-4*u*e2*e),n)
    return e
eB=relax_from(eB0,nB,150)
eBlate=relax_from(eB0,nB,30000); eAlate=relax_from(eA,nA,30000)
print("after long relaxation: zeros A:",int(np.abs(np.rint(vorticity(eAlate,nA)[0])).sum())," zeros B:",int(np.abs(np.rint(vorticity(eBlate,nB)[0])).sum()))
fig=plt.figure(figsize=(21,10))
ext=[X.min(),X.max(),Y.min(),Y.max()]; s=4
for row,(n,e,lab) in enumerate([(nA,eA,"A: pair inherited from a skyrmion"),(nB,eB,"B: pair nucleated from the uniform state")]):
    w,tot,hol=vorticity(e,n); wi=np.rint(w); flux=plaquette_flux(n)
    ax=fig.add_subplot(2,4,4*row+1)
    ax.imshow(n[...,2],origin="lower",cmap="RdBu_r",vmin=-1,vmax=1,extent=ext)
    ax.quiver(X[::s,::s],Y[::s,::s],n[::s,::s,0],n[::s,::s,1],scale=28,width=0.004)
    ax.set_title(f"{lab}\ncollinear axis n (colour n_z):  Q[n] = {flux.sum()/4/np.pi:+.0f}",fontsize=11); ax.set_xticks([]);ax.set_yticks([])
    ax=fig.add_subplot(2,4,4*row+2)
    ax.imshow(np.linalg.norm(e,axis=-1)/e0,origin="lower",cmap="viridis",vmin=0,vmax=1.05,extent=ext)
    ax.quiver(X[::s,::s],Y[::s,::s],e[::s,::s,0],e[::s,::s,1],color="w",scale=e0*28,width=0.004)
    for a,b in zip(*np.nonzero(wi)):
        c="r" if wi[a,b]>0 else "cyan"
        ax.plot(X[a,b]+.5,Y[a,b]+.5,"o" if wi[a,b]>0 else "s",mfc="none",mec=c,ms=15,mew=2.5)
        ax.text(X[a,b]+3,Y[a,b]+3,f"w={int(wi[a,b]):+d}",color=c,fontsize=13,weight="bold")
    ax.set_title("transverse order e (arrows: xy proj., colour |e|)\nvortex signs measured about n",fontsize=11); ax.set_xticks([]);ax.set_yticks([])
    ax=fig.add_subplot(2,4,4*row+3,projection="3d")
    uu,vv=np.mgrid[0:2*np.pi:40j,0:np.pi:20j]
    ax.plot_wireframe(np.cos(uu)*np.sin(vv),np.sin(uu)*np.sin(vv),np.cos(vv),color="0.8",lw=0.4)
    P=n.reshape(-1,3)[::3]; ax.scatter(P[:,0],P[:,1],P[:,2],c=P[:,2],cmap="RdBu_r",vmin=-1,vmax=1,s=6 if row==0 else 120)
    ax.set_box_aspect((1,1,1)); ax.set_axis_off(); ax.view_init(18,35)
    ax.set_title("image of the plane under n on S²\n"+("covers the sphere once" if row==0 else "a single point"),fontsize=11)
    ax=fig.add_subplot(2,4,4*row+4)
    xc=X[:-1,:-1]+.5; yc=Y[:-1,:-1]+.5; rr=np.hypot(xc,yc); Rs=np.arange(1,38)
    Sw=np.array([wi[rr<R].sum() for R in Rs]); F=np.array([flux[rr<R].sum()/(2*np.pi) for R in Rs])
    ax.plot(Rs,Sw,"r-o",ms=3,label="Σw inside loop of radius R")
    ax.plot(Rs,F,"b-",lw=2,label="2Q(R) = flux of n / 2π")
    ax.plot(Rs,Sw-F,"k--",label="winding of e on the loop  (Σw − 2Q)")
    ax.set_ylim(-2.4,1.3); ax.grid(alpha=.3); ax.set_xlabel("loop radius R"); ax.legend(fontsize=9,loc="upper right")
    ax.set_title("Mermin–Ho bookkeeping",fontsize=11)
plt.tight_layout(); plt.savefig("../figures/fig5_two_kinds_of_pairs.png",dpi=110)

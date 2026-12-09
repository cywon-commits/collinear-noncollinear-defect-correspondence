"""Anisotropic frame (symmetric top) model at T=0:  E = -sum_<ij> sum_a c_a f_a(i).f_a(j)
c1=c2=lam/2, c3=1-lam/2  ->  rho_perp = 1 (rotations that move n=f_3), rho_3 = lam (rotation about n).
Disk, rim fixed to Rz(phi) (a 2pi vortex about n).  Is the n-axis vortex stable against tilting its rotation axis?"""
import numpy as np, sys, pickle, time
def setup(L, tilt=1e-3, seed=0):
    x=np.arange(L)-(L-1)/2; X,Y=np.meshgrid(x,x,indexing="xy"); rho=np.hypot(X,Y); phi=np.arctan2(Y,X)
    Rd=(L-1)/2-0.5; inside=rho<=Rd; rim=inside&(rho>Rd-1.5)
    c,s=np.cos(phi),np.sin(phi); f=np.zeros((L,L,3,3))
    f[...,0,0]=c; f[...,1,0]=s; f[...,0,1]=-s; f[...,1,1]=c; f[...,2,2]=1
    th=tilt*np.random.default_rng(seed).normal(size=(L,L,3))*(inside&~rim)[...,None]
    return rot(f,th),inside,rim,X,Y
def rot(f,th):
    a=np.linalg.norm(th,axis=-1)[...,None,None]+1e-30; k=(th[...,None]/a)   # (L,L,3,1)
    kxv=np.cross(np.broadcast_to(k,f.shape),f,axis=-2); kdv=(k*f).sum(-2,keepdims=True)
    return f*np.cos(a)+kxv*np.sin(a)+k*kdv*(1-np.cos(a))
def torque(f,inside,c):
    T=np.zeros(f.shape[:2]+(3,))
    for ax,sh in [(0,1),(0,-1),(1,1),(1,-1)]:
        g=np.roll(f,sh,axis=ax); v=(np.roll(inside,sh,axis=ax)&inside)[...,None]
        T+=v*(np.cross(f,g,axis=-2)*c).sum(-1)
    return T
def energy(f,inside,c):
    e=0
    for ax,sh in [(0,1),(1,1)]:
        g=np.roll(f,sh,axis=ax); v=(np.roll(inside,sh,axis=ax)&inside)
        e+=(v*(c*(1-(f*g).sum(-2))).sum(-1)).sum()
    return e
def run(L,lam,steps,dt=0.1,tilt=1e-3,rec=50,seed=0):
    f,inside,rim,X,Y=setup(L,tilt,seed); c=np.array([lam/2,lam/2,1-lam/2]); free=(inside&~rim)
    hist=[]
    for t in range(steps+1):
        if t%rec==0: hist.append((t*dt,np.sqrt((f[...,0,2]**2+f[...,1,2]**2)[free].mean())))
        f=rot(f,dt*torque(f,inside,c)*free[...,None])
        if t%2000==0:
            u,_,vt=np.linalg.svd(f); f=u@vt
    return f,inside,X,Y,np.array(hist),c
if __name__=="__main__":
    L=int(sys.argv[1]); lams=[float(x) for x in sys.argv[2].split(",")]; R=(L-1)/2-0.5
    out={}
    for lam in lams:
        t0=time.time(); steps=int(1.6*R*R/0.1)
        f,inside,X,Y,h,c=run(L,lam,steps,tilt=1e-7)
        m=(h[:,0]>0.8*R*R)&(h[:,1]<1e-2)&(h[:,1]>1e-13); g=np.polyfit(h[m,0],np.log(h[m,1]),1)[0]
        out[lam]=g; print(f"L={L} R={R:.1f} lam={lam:.2f} growth rate*R^2={g*R*R:+.4f}  ({time.time()-t0:.0f}s)",flush=True)
    pickle.dump(out,open(f"s6_L{L}_{sys.argv[3]}.pkl","wb"))

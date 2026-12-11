"""Structure of a saved skyrmion state (n, canting field m): which coordinates besides R distinguish states.
Printed: centre, mean radius R (area of n_z < 0), ellipticity (from the second moments of the core),
zeros of e (radius from centre, azimuth, n_z, winding), orientation of e in the wall:
 <cos 2chi> over the wall (|n_z| < 0.5), chi = angle of e from the radial frame vector e_theta (cos 2chi = +1: e radial, -1: e azimuthal),
 and the winding of e (in the frame of n) along loops of increasing radius.
usage: n6_structure.py STATE [STATE ...]   (run from data/)"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s1_skyrmion_vortices import vorticity

def analyse(path):
    d = np.load(path); n, m = d["n"], d["m"]; L = n.shape[0]; lam = float(d["lam"])
    x = np.arange(L) - (L - 1)/2; X, Y = np.meshgrid(x, x, indexing="xy")
    core = n[..., 2] < 0
    if core.sum() == 0: print(f"{path}: no skyrmion"); return
    cx, cy = X[core].mean(), Y[core].mean(); dx, dy = X - cx, Y - cy; r = np.hypot(dx, dy); ph = np.arctan2(dy, dx)
    Ixx, Iyy, Ixy = (dx[core]**2).mean(), (dy[core]**2).mean(), (dx[core]*dy[core]).mean()
    ev = np.linalg.eigvalsh([[Ixx, Ixy], [Ixy, Iyy]]); ecc = np.sqrt(ev[1]/ev[0])
    e = m - (m*n).sum(-1)[..., None]*n
    # local frame: e_theta = d n / d theta direction ~ component of radial unit vector orthogonal to n (Neel), e_phi = n x e_theta
    rad = np.stack([dx/np.maximum(r, 1e-9), dy/np.maximum(r, 1e-9), np.zeros_like(r)], -1)
    eth = rad - (rad*n).sum(-1)[..., None]*n; eth /= np.linalg.norm(eth, axis=-1, keepdims=True) + 1e-12; eph = np.cross(n, eth)
    c, s = (e*eth).sum(-1), (e*eph).sum(-1); chi = np.arctan2(s, c); wall = np.abs(n[..., 2]) < 0.5
    w = np.rint(vorticity(e, n)[0]); idx = np.nonzero(w)
    zs = sorted([(np.hypot(X[i, j] + .5 - cx, Y[i, j] + .5 - cy), np.degrees(np.arctan2(Y[i, j] + .5 - cy, X[i, j] + .5 - cx)), n[i:i+2, j:j+2, 2].mean(), int(w[i, j])) for i, j in zip(*idx)])
    zs = [z for z in zs if z[0] < 3*np.sqrt(core.sum()/np.pi) + 5]
    # winding of e along circles, in the frame (e_theta, e_phi)
    wind = []
    for rr in (0.3, 0.6, 0.9, 1.2, 1.6, 2.2):
        R = rr*np.sqrt(core.sum()/np.pi); t = np.linspace(0, 2*np.pi, 721)
        ii = np.clip(np.rint(cy + (L - 1)/2 + R*np.sin(t)).astype(int), 0, L - 1); jj = np.clip(np.rint(cx + (L - 1)/2 + R*np.cos(t)).astype(int), 0, L - 1)
        a = chi[ii, jj]; wind.append((rr, np.rint(np.sum(np.angle(np.exp(1j*np.diff(a))))/(2*np.pi)).astype(int)))
    print(f"{os.path.basename(path)}  rho_e={lam:.3f}  centre=({cx:+.1f},{cy:+.1f})  R={np.sqrt(core.sum()/np.pi):.2f}  axis ratio={ecc:.3f}  "
          f"<cos2chi>_wall={np.average(np.cos(2*chi[wall]), weights=(e[wall]**2).sum(-1)):+.3f}  |e|^2 wall/bulk={(e[wall]**2).sum(-1).mean()/(e[r > 0.8*L/2 - 8]**2).sum(-1).mean():.3f}")
    print("   zeros (r, azimuth deg, n_z, w):", [(round(a, 1), round(b), round(cc, 2), dd) for a, b, cc, dd in zs])
    print("   winding of chi (frame-relative) on circles r/R:", wind)

for p in sys.argv[1:]: analyse(p)

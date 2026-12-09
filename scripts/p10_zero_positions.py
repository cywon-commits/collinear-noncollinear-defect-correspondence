"""P10/P9: zeros of the transverse order e on a Belavin-Polyakov skyrmion of degree Q.
London (Coulomb-gas) prediction: 2Q zeros on a ring where n_z = -1/(2Q);  E_e = 2 pi Q rho_e ln(R/xi) + const.
Model as in s1: E = (K/2) sum |e_i-e_j|^2 + sum (r|e|^2 + u|e|^4), e.n = 0, n fixed.  Run from data/."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np, pickle
from s1_skyrmion_vortices import proj, vorticity, plaquette_flux

def bp_skyrmion(L, R, Q):
    x = np.arange(L) - (L-1)/2
    X, Y = np.meshgrid(x, x, indexing="xy")
    w = ((X + 1j*Y)/R)**Q                       # n = -z at the centre, +z at infinity
    a = np.abs(w)**2
    n = np.stack([2*w.real/(1+a), 2*w.imag/(1+a), (a-1)/(a+1)], -1)
    return n, X, Y

def step(e, n, r, u=1.0, K=1.0, dt=0.1):
    lap = np.zeros_like(e); cnt = np.zeros(e.shape[:2]+(1,))
    lap[1:] += e[:-1]; cnt[1:] += 1; lap[:-1] += e[1:]; cnt[:-1] += 1
    lap[:, 1:] += e[:, :-1]; cnt[:, 1:] += 1; lap[:, :-1] += e[:, 1:]; cnt[:, :-1] += 1
    e2 = np.einsum("...i,...i", e, e)[..., None]
    return proj(e + dt*(K*(lap - cnt*e) - 2*r*e - 4*u*e2*e), n)

def energy(e, r, u=1.0, K=1.0):
    g = ((e[1:]-e[:-1])**2).sum() + ((e[:, 1:]-e[:, :-1])**2).sum()
    e2 = (e**2).sum(-1)
    return 0.5*K*g + (r*e2 + u*e2**2).sum()

def zero_radii(e, n, X, Y):
    """sub-lattice zero positions from a quadratic fit of |e|^2 around each vortex plaquette"""
    w = np.rint(vorticity(e, n)[0]); out = []
    a2 = (e**2).sum(-1)
    for i, j in zip(*np.nonzero(w)):
        sl = (slice(i-2, i+4), slice(j-2, j+4))
        xs, ys, v = X[sl].ravel(), Y[sl].ravel(), a2[sl].ravel()
        A = np.stack([np.ones_like(xs), xs, ys, xs*xs, xs*ys, ys*ys], 1)
        c = np.linalg.lstsq(A, v, rcond=None)[0]
        x0, y0 = np.linalg.solve([[2*c[3], c[4]], [c[4], 2*c[5]]], [-c[1], -c[2]])
        out.append((float(np.hypot(x0, y0)), float(np.degrees(np.arctan2(y0, x0))), int(w[i, j])))
    return out

if __name__ == "__main__":
    r = float(sys.argv[2]) if len(sys.argv) > 2 else -0.3; e0 = np.sqrt(-r/2); res = {}
    cases = [(1, 6), (1, 9), (1, 14), (1, 20), (2, 8), (2, 14)] if len(sys.argv) < 2 else [tuple(int(v) for v in c.split(":")) for c in sys.argv[1].split(",")]
    for Q, R in cases:
        L = 8*R
        n, X, Y = bp_skyrmion(L, R, Q)
        e = proj(np.broadcast_to(e0*np.array([1.0, 0, 0]), n.shape).copy(), n)
        prev = None
        for blk in range(60):
            for t in range(max(1000, 15*R*R)): e = step(e, n, r)
            z = zero_radii(e, n, X, Y); rad = np.mean([q[0] for q in z]) if z else np.nan
            if prev is not None and abs(rad-prev) < 2e-3*R: break
            prev = rad
        # n_z at the zeros and prediction
        nz = (rad**(2*Q) - R**(2*Q))/(rad**(2*Q) + R**(2*Q))
        Rpred = R*((1-1/(2*Q))/(1+1/(2*Q)))**(1/(2*Q))
        dE = energy(e, r) - (-L*L*r*r/4)
        res[(Q, R)] = dict(zeros=z, rad=rad, nz=nz, Rpred=Rpred, dE=dE, L=L, blocks=blk+1)
        print(f"Q={Q} R={R} L={L}: zeros={len(z)} sum w={sum(q[2] for q in z):+d}  ring radius {rad:.2f} (pred {Rpred:.2f})  n_z at zeros {nz:+.3f} (pred {-1/(2*Q):+.3f})  E_e-E_uniform={dE:.4f}  azimuths {[round(q[1]) for q in z]}  blocks {blk+1}", flush=True)
    pickle.dump(res, open(f"p10_r{-r}_{'_'.join(f'{q}-{rr}' for q, rr in cases)}.pkl", "wb"))

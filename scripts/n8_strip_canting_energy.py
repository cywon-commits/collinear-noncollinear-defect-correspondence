"""Canting energy on rigid skyrmion textures: round (radius R) vs stadium-shaped (half-length a, end radius w).
Prediction of the meron picture: each end cap of a strip carries Q = -1/2 and one zero (w = -1), i.e. is neutral,
so the canting energy of a long strip saturates with its length, while for a round skyrmion E_e ~ 2 pi Q rho_e ln R.
Texture: Neel wall of width delta around the domain, n_z = cos theta, theta = 2 arctan(exp(-d/delta)), d = signed distance
to the domain boundary (inside d < 0), in-plane part along the outward normal (same chirality as bp()).
n frozen, canting field relaxed (rho_e = 0.03 reference, xi_e = 4.08).  LSIZE = 160.  Run from data/."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("LSIZE", "160")
import numpy as np, pickle
import n3_dmi_collapse as m

def stadium(a, w, delta=4.0):
    X, Y = m.X, m.Y; px = np.clip(X, -a, a); dx, dy = X - px, Y; dist = np.hypot(dx, dy); d = dist - w
    gx, gy = dx/np.maximum(dist, 1e-9), dy/np.maximum(dist, 1e-9)
    gx = np.where(dist < 1e-9, 0.0, gx); gy = np.where(dist < 1e-9, 1.0, gy)
    th = 2*np.arctan(np.exp(-d/delta)); return np.stack([np.sin(th)*gx, np.sin(th)*gy, np.cos(th)], -1)

if __name__ == "__main__":
    out = []
    shapes = [("round", 0, w) for w in (10, 14, 20, 28)] + [("strip", a, 10) for a in (8, 16, 28, 40)]
    for kind, a, w in shapes:
        n = stadium(a, w); n[m.rim] = [0, 0, 1.0]
        _, e = m.relax(n, m.m_init(n, 1.0) + 0.002*np.random.default_rng(0).normal(size=n.shape), 0, 0, 1.0, 120000, free_n=False)
        q = m.measure(n, e); Ee = m.e_energy(n, e, 1.0); Q = m.plaquette_flux(n).sum()/(4*np.pi)
        out.append((kind, a, w, Ee/m.RHO_REF, q[2], q[3], Q))
        print(f"{kind:5s} a={a:3d} w={w:3d}  Q={Q:+.3f}  zeros={q[2]} (sum w={q[3]:+d})  E_e/rho_e={Ee/m.RHO_REF:8.3f}", flush=True)
    pickle.dump(out, open("n8_strip_canting_energy.pkl", "wb"))

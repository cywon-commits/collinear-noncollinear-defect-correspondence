"""Peierls energy of one zero of the canting field in the effective theory on the square lattice (n uniform, so only the
soft-spin XY part of the canting sector remains):  E = (K/2) sum_bonds |m_i - m_j|^2 + sum_i (r|m|^2 + u|m|^4),
|m0|^2 = -r/2u, rho_e = K|m0|^2, xi_e = sqrt(K/|r|) as in n3_dmi_collapse.py.
One lattice and one rim for all positions: sites at x half-integer, y integer, disk about the bond midpoint c = (0, 0); the
rim is fixed to the vortex about the chosen centre x0, so the rim adds a smooth spring k|x0 - c|^2/2, measured from the two
equivalent sites (0.5, 0) and (1.5, 0) and removed.  Bond midpoint: both mirrors kept exact (gradient symmetrised);
plaquette centre (0, 0.5): mirror x -> -x kept; sites: free.  Also prints the half-amplitude radius r_1/2 of the zero.
usage: q3_xy_peierls.py XI [XI ...]   (run from data/)"""
import sys, numpy as np
from scipy.optimize import minimize

K = 1.0; m0 = 1.0; R = 30.0
n = int(R + 4)
xs = np.arange(-n, n) + 0.5; ys = np.arange(-n, n + 1).astype(float)
X, Y = np.meshgrid(xs, ys, indexing="ij"); rr = np.hypot(X, Y)
inside = rr <= R; rim = inside & (rr > R - 2.5); free = inside & ~rim; idx = np.nonzero(free)
im = np.array([np.argmin(abs(xs + x)) for x in xs]); jm = np.array([np.argmin(abs(ys + y)) for y in ys])
bx = inside[1:, :] & inside[:-1, :]; by = inside[:, 1:] & inside[:, :-1]

def run(xi, x0, y0, mirrors=()):
    r = -K/xi**2; u = -r/(2*m0**2)
    d = np.hypot(X - x0, Y - y0); phi = np.arctan2(Y - y0, X - x0)
    M0 = m0*np.stack([np.cos(phi), np.sin(phi)], -1)*np.tanh(d/(1.5*xi))[..., None]
    def unpack(v): Mm = M0.copy(); Mm[idx] = v.reshape(-1, 2); return Mm
    def fun(v):
        Mm = unpack(v); G = np.zeros_like(Mm)
        dx = (Mm[1:, :] - Mm[:-1, :])*bx[..., None]; dy = (Mm[:, 1:] - Mm[:, :-1])*by[..., None]
        E = 0.5*K*((dx**2).sum() + (dy**2).sum())
        G[1:, :] += K*dx; G[:-1, :] -= K*dx; G[:, 1:] += K*dy; G[:, :-1] -= K*dy
        a2 = (Mm**2).sum(-1); E += ((r*a2 + u*a2**2 + r*r/(4*u))*inside).sum(); G += ((2*r + 4*u*a2)*inside)[..., None]*Mm
        if "x" in mirrors: G = 0.5*(G + G[im]*np.array([-1, 1]))
        if "y" in mirrors: G = 0.5*(G + G[:, jm]*np.array([1, -1]))
        return E, G[idx].ravel()
    res = minimize(fun, M0[idx].ravel(), jac=True, method="L-BFGS-B", options=dict(maxiter=50000, maxfun=100000, gtol=1e-12, ftol=1e-16, maxcor=30))
    Mm = unpack(res.x); amp = np.linalg.norm(Mm, axis=-1); k = np.unravel_index(np.argmin(np.where(inside, amp, 9)), amp.shape)
    dd = np.hypot(X - X[k], Y - Y[k]); prof_r = np.linspace(0.0, 4*xi + 2, 400)
    prof = np.array([amp[(abs(dd - q) < 0.75) & inside].mean() if ((abs(dd - q) < 0.75) & inside).any() else np.nan for q in prof_r])
    ok = ~np.isnan(prof); r_half = np.interp(0.5*m0, np.maximum.accumulate(prof[ok]), prof_r[ok])
    return res.fun, np.abs(res.jac).max(), r_half, (X[k], Y[k])

print("# square lattice, rho_e = K m0^2 = 1, R = 30; energies in units of rho_e")
for xi in map(float, sys.argv[1:]):
    s1 = run(xi, 0.5, 0.0); s2 = run(xi, 1.5, 0.0); k = s2[0] - s1[0]          # spring: E(1.5) - E(0.5) = k
    pl = run(xi, 0.0, 0.5, ("x",)); bd = run(xi, 0.0, 0.0, ("x", "y"))
    E_site = s1[0] - k*0.125; E_plaq = pl[0] - k*0.125; E_bond = bd[0]
    emin = min(E_site, E_plaq); where = "site" if E_site < E_plaq else "plaquette"
    print(f"xi_e={xi:.2f}  r_1/2={s1[2]:.2f}  spring k={k:.2e}  E(site)-E(plaq)={E_site - E_plaq:+.3e}  minimum at {where};  "
          f"barrier E(bond)-E(min) = {E_bond - emin:.3e} rho_e  (site core settled at {tuple(round(float(v), 2) for v in s1[3])}, max|grad| {max(s1[1], s2[1], pl[1], bd[1]):.0e})", flush=True)

"""Path dependence of large DMI skyrmions under growing canting order.
modes
  relax  STATE D Ku lam CHUNKS OUT   : continue a saved state at fixed rho_e = lam, print R, Q, zeros, total energy per chunk, save OUT.npz
  jump   STATE D Ku "l1,l2,..." CHUNKS OUT : from a saved state, step through the listed rho_e values, CHUNKS chunks each (no early stop)
  ramp   STATE D Ku DRHO TSTEP OUT     : raise rho_e from the saved value in steps of DRHO, relaxing TSTEP time units per step
                                        (rate = DRHO/TSTEP), until the skyrmion collapses; print rho_e and R per step
environment: RECENTRE=1 shifts the saved skyrmion to the lattice centre first.
One chunk = 9000 time units (60000 steps of dt = 0.15, or the same time with the stable dt).  LSIZE = 192.
Total energy = n-sector (exchange + interfacial DMI + easy-axis anisotropy) + canting sector, relative to the uniform state.
Run from data/."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("LSIZE", "192")
import numpy as np
import n3_dmi_collapse as m

def e_n(n, D, Ku):
    n = n.copy(); n[m.rim] = [0, 0, 1.0]
    E = 0.5*(((n[1:] - n[:-1])**2).sum() + ((n[:, 1:] - n[:, :-1])**2).sum()) + Ku*(1 - n[..., 2]**2).sum()
    return E + D*m.dm_energy(n)

def total(n, e, D, Ku, u): return e_n(n, D, Ku) + m.e_energy(n, e, u)

def centre(n):
    core = n[..., 2] < 0
    return (m.X[core].mean(), m.Y[core].mean()) if core.any() else (np.nan, np.nan)

def recentre(n, e):
    """shift the skyrmion to the lattice centre (np.roll; the region near the edges is uniform)."""
    cx, cy = centre(n); sx, sy = -int(round(cx)), -int(round(cy))
    return np.roll(np.roll(n, sy, 0), sx, 1), np.roll(np.roll(e, sy, 0), sx, 1)

def report(tag, n, e, D, Ku, u, lam):
    q = m.measure(n, e); E = total(n, e, D, Ku, u); c = centre(n)
    print(f"{tag}  rho_e={lam:.3f}  R={q[0]:6.2f}  centre=({c[0]:+6.1f},{c[1]:+6.1f})  Q={q[1]:+.3f}  zeros={q[2]} (w={q[3]:+d})  n_z={q[4]:+.3f}  E={E:.4f}", flush=True)
    return q, E

if __name__ == "__main__":
    mode, st, D, Ku = sys.argv[1], np.load(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
    n, e, lam0 = st["n"], st["m"], float(st["lam"])
    if os.environ.get("RECENTRE"): n, e = recentre(n, e)
    if mode == "ramp":
        drho, tstep, lam = float(sys.argv[5]), float(sys.argv[6]), lam0; uprev = m.RHO_REF/lam0
        while lam < 3:
            lam = round(lam + drho, 6); u = m.RHO_REF/lam; e = e*np.sqrt(uprev/u); uprev = u
            n, e = m.relax(n, e, D, Ku, u, int(round(tstep/0.15)))
            q = m.measure(n, e); print(f"rate={drho/tstep:.3e}  rho_e={lam:.4f}  R={q[0]:6.2f}  Q={q[1]:+.3f}", flush=True)
            if q[0] == 0: break
        sys.exit(0)
    lams = [float(sys.argv[5])] if mode == "relax" else [float(v) for v in sys.argv[5].split(",")]
    chunks, out = int(sys.argv[6]), sys.argv[7]; uprev = m.RHO_REF/lam0
    for lam in lams:
        u = m.RHO_REF/lam; e = e*np.sqrt(uprev/u); uprev = u
        for k in range(chunks):
            n, e = m.relax(n, e, D, Ku, u, 60000)
            q, E = report(f"chunk {k+1:2d}", n, e, D, Ku, u, lam)
            if q[0] == 0: break
        np.savez_compressed(f"{out}_{lam:g}.npz", n=n, m=e, lam=lam)
        if q[0] == 0: break

"""Note: the strip-out DMI of this model is D_c = 4 sqrt(A K_u)/pi with A = rho_n/2, i.e. (4/pi) sqrt(K_u/2) for rho_n = 1.
Collapse condition for a skyrmion stabilised by DMI and easy-axis anisotropy when the canting order grows.
Both n and the canting field are dynamic; the rim is the uniform state (n = +z, e = e0 x).
rho_n = 1 is fixed and rho_e = K|r|/(2u) is varied through u at fixed xi_e (the e-sector energy scales exactly as 1/u).
Collective-coordinate prediction:  E(R) = -4 pi D R + 2 pi D R^2/R0 + rho_e F(R),  F(R) -> 2 pi ln R for R >> xi_e,
fold of the large-radius branch at rho_e = D R0/2.
Needs: gcc -O3 -march=native -o /tmp/relax_dmi ../src/relax_dmi.c -lm.  Run from data/.
modes:  R0 D Ku | pinned D Ku | sweep D Ku up R0   (environment: LAMS = comma list of rho_e, TAG = file suffix, LSIZE = lattice size, R_INIT = starting radius in R0 mode,
DMR = D_m/D, the DMI on the canting field in units of D; default 0)"""
import os, sys, subprocess; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np, pickle
DMR = float(os.environ.get("DMR", "0")); CHI = float(os.environ.get("CHI", "0"))   # CHI: angle of the bulk canting direction about z
EB = np.array([np.cos(CHI), np.sin(CHI), 0.0])
from s1_skyrmion_vortices import vorticity, plaquette_flux
L = int(os.environ.get('LSIZE', '128')); K, r, Lam = 1.0, -0.06, 4.0; RHO_REF = 0.03                      # rho_e at u = 1
if os.environ.get("XI"):                                   # canting correlation length xi_e = sqrt(K/|r|) (default 4.08)
    r = -K/float(os.environ["XI"])**2; RHO_REF = -r/2
x = np.arange(L) - (L-1)/2; X, Y = np.meshgrid(x, x, indexing="xy"); rho = np.hypot(X, Y)
inside = np.ones((L, L), bool); rim = (np.abs(X) > L/2 - 3) | (np.abs(Y) > L/2 - 3)

def bp(R, ell=None):
    """Belavin-Polyakov texture of radius R; with ell, the tail is cut off as in a DMI skyrmion (n_z = 0 stays at R)."""
    g = np.maximum(rho, 1e-9)/R*(1.0 if ell is None else np.exp((rho - R)/ell)); a = g*g; rr = np.maximum(rho, 1e-9)
    return np.stack([2*g/(1+a)*X/rr, 2*g/(1+a)*Y/rr, (a-1)/(a+1)], -1)

def relax(n, m, D, Ku, u, steps, free_n=True, free_m=True, sgn=1.0, Dm=0.0, H=0.0):
    n = n.copy(); m = m.copy(); n[rim] = [0, 0, 1.0]; m[rim] = (np.sqrt(-r/(2*u)) if free_m else 0.0)*EB
    tag = os.getpid()
    with open(f"n3_in_{tag}.bin", "wb") as f:
        for arr in (n, m): f.write(np.ascontiguousarray(arr, np.float64).tobytes())
        for arr in (inside, ~rim & free_n, ~rim & free_m): f.write(arr.astype(np.uint8).tobytes())
    # explicit step: the penalty (Lam/2)(n.e)^2 couples the tilts of n and e; the staggered mode in which n tilts towards e and
    # e towards n has curvature 8*max(K, rho_n) + Lam*(1 + |e|^2), so dt*(8 + Lam*(1 + |e|^2)) < 2 is needed (|e|^2 = |r|/2u)
    dt = min(0.15, 1.6/(8*max(K, 1.0) + Lam*(1 + (-r/(2*u))))); steps = int(round(steps*0.15/dt))     # same physical time per call
    subprocess.run(["/tmp/relax_dmi", f"n3_in_{tag}.bin", f"n3_out_{tag}.bin"] + [str(v) for v in (L, 1.0, sgn*D, Ku, K, r, u, Lam, dt, steps, steps, Dm, H)], check=True, stdout=subprocess.DEVNULL)
    s = np.fromfile(f"n3_out_{tag}.bin").reshape(-1, 2, L, L, 3)[-1]; os.remove(f"n3_in_{tag}.bin"); os.remove(f"n3_out_{tag}.bin")
    return s[0], s[1]

def relax_c(n, m, D, Ku, u, steps, Mt, kap, free_m=True, Dm=0.0, free_n=True):
    """relax with the area constraint (kap/2)(M - Mt)^2, M = sum (1 - n_z); returns n, m and the final effective field
    H = kap (M - Mt) = -dE/dM of the unconstrained energy at that M."""
    n = n.copy(); m = m.copy(); n[rim] = [0, 0, 1.0]; m[rim] = (np.sqrt(-r/(2*u)) if free_m else 0.0)*EB
    tag = os.getpid()
    with open(f"n3_in_{tag}.bin", "wb") as f:
        for arr in (n, m): f.write(np.ascontiguousarray(arr, np.float64).tobytes())
        for arr in (inside, ~rim & free_n, ~rim & free_m): f.write(arr.astype(np.uint8).tobytes())
    dt = min(0.15, 1.6/(8*max(K, 1.0) + Lam*(1 + (-r/(2*u))))); steps = int(round(steps*0.15/dt))
    assert kap*inside.sum()*dt < 1.0, "area constraint too stiff for the explicit step"
    out = subprocess.run(["/tmp/relax_dmi", f"n3_in_{tag}.bin", f"n3_out_{tag}.bin"] + [str(v) for v in (L, 1.0, D, Ku, K, r, u, Lam, dt, steps, steps, Dm, 0.0, Mt, kap)],
                         check=True, capture_output=True, text=True)
    s = np.fromfile(f"n3_out_{tag}.bin").reshape(-1, 2, L, L, 3)[-1]; os.remove(f"n3_in_{tag}.bin"); os.remove(f"n3_out_{tag}.bin")
    return s[0], s[1], float(out.stdout.split()[0])

def dm_energy(f):
    """sum_<ij> (z x d).(f_i x f_j) on the square lattice (bonds along +y = axis 0 and +x = axis 1)."""
    cy = np.cross(f[:-1], f[1:]); cx = np.cross(f[:, :-1], f[:, 1:]); return -cy[..., 0].sum() + cx[..., 1].sum()

def e_energy(n, m, u, Dm=0.0):
    E = 0.5*K*(((m[1:] - m[:-1])**2).sum() + ((m[:, 1:] - m[:, :-1])**2).sum()) + Dm*dm_energy(m); m2 = (m**2).sum(-1)
    return E + (r*m2 + u*m2**2 + 0.5*Lam*(n*m).sum(-1)**2).sum() + L*L*r*r/(4*u)       # relative to the uniform canted state

def measure(n, m):
    core = n[..., 2] < 0; R = np.sqrt(core.sum()/np.pi); Q = plaquette_flux(n).sum()/(4*np.pi)
    e = m - (m*n).sum(-1)[..., None]*n; w = np.rint(vorticity(e, n)[0]); a2 = (e**2).sum(-1)
    if core.sum() == 0: return R, Q, 0, 0, np.nan, np.nan
    cx, cy = X[core].mean(), Y[core].mean(); near = np.hypot(X[:-1, :-1] - cx, Y[:-1, :-1] - cy) < 3*R + 3
    idx = np.nonzero(w*near); nz = [n[i:i+2, j:j+2, 2].mean() for i, j in zip(*idx)]
    return R, Q, len(nz), int(w[idx].sum()), (np.mean(nz) if nz else np.nan), a2[core].mean()/a2[rim].mean()

def m_init(n, u): return np.sqrt(-r/(2*u))*(EB - (n @ EB)[..., None]*n)

if __name__ == "__main__":
    mode, D, Ku = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    if mode == "R0":                                                       # skyrmion without canting order
        for sgn in (1.0,):
            n = bp(float(os.environ.get('R_INIT', '10')))
            for k in range(6):
                n, _ = relax(n, np.zeros_like(n), D, Ku, 1.0, 60000, free_m=False, sgn=sgn); R, Q = measure(n, np.zeros_like(n) + [1e-9, 0, 0])[:2]
                print(f"sign {sgn:+.0f}  t={(k+1)*9000}  R={R:.3f}  Q={Q:+.3f}", flush=True)
    elif mode == "pinned":                                                 # F(R): canting energy on a rigid BP texture
        out = []
        for R in ([float(v) for v in os.environ['RS'].split(',')] if os.environ.get('RS') else (1.5, 2, 2.5, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16)):
            n = bp(R, 1/np.sqrt(Ku)); n[rim] = [0, 0, 1.0]; _, m = relax(n, m_init(n, 1.0) + 0.002*np.random.default_rng(0).normal(size=n.shape), 0, 0, 1.0, 60000 if R < 9 else 120000, free_n=False, Dm=DMR*D)
            Ee = e_energy(n, m, 1.0, DMR*D); out.append((R, Ee/RHO_REF) + measure(n, m)[2:]); print(f"R={R:5.1f}  F=E_e/rho_e={out[-1][1]:8.4f}  zeros={out[-1][2]} (sum w={out[-1][3]:+d})  n_z={out[-1][4]:+.3f}  |e|^2 core/bulk={out[-1][5]:.3f}", flush=True)
        pickle.dump(np.array(out, float), open(f"n3_pinned_F{os.environ.get('TAG', '')}.pkl", "wb"))
    else:                                                                  # quasi-static sweep of rho_e
        lams = [0.01, 0.03, 0.05, 0.07, 0.09, 0.11, 0.13, 0.15, 0.18, 0.22, 0.28, 0.36]
        if os.environ.get("LAMS"): lams = [float(v) for v in os.environ["LAMS"].split(",")]      # optional grid and file tag
        if sys.argv[4] == "down": lams = lams[::-1]
        R0 = float(sys.argv[5]); n = bp(R0 if sys.argv[4] == "up" else float(sys.argv[6])); m = None; out = []
        if os.environ.get("START"):                                   # continue from a saved state (n, m, lam)
            st = np.load(os.environ["START"]); n, m, uprev = st["n"], st["m"], RHO_REF/float(st["lam"])
        for lam in lams:
            u = RHO_REF/lam; m = m_init(n, u) + 0.002*np.random.default_rng(0).normal(size=n.shape) if m is None else m*np.sqrt(uprev/u); uprev = u
            for k in range(6):
                Rold = measure(n, m)[0]; n, m = relax(n, m, D, Ku, u, 60000, Dm=DMR*D); q = measure(n, m)
                if abs(q[0] - Rold) < 0.01 and k > 0: break
            out.append((lam,) + q + (e_energy(n, m, u, DMR*D),)); print(f"{sys.argv[4]} rho_e={lam:.3f}  R={q[0]:6.2f}  Q={q[1]:+.3f}  zeros={q[2]} (sum w={q[3]:+d})  n_z={q[4]:+.3f}  |e|^2 core/bulk={q[5]:.3f}  ({k+1} x 9000 t)", flush=True)
            if os.environ.get("SAVE"): np.savez_compressed(f"n3_state{os.environ.get('TAG', '')}_{lam:g}.npz", n=n, m=m, lam=lam)
            if q[0] == 0 and sys.argv[4] == "up": break
        pickle.dump(np.array(out, float), open(f"n3_sweep_{sys.argv[4]}{os.environ.get('TAG', '')}.pkl", "wb"))

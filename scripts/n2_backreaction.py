"""Born-Oppenheimer test of 'n pinned' in the effective theory.  Both n and the canting field are dynamic; only a rim keeps
the Belavin-Polyakov values (a confined skyrmion).  lambda = rho_e/rho_n is varied through rho_n; lambda = 0 is n pinned.
Predictions with n pinned: two zeros at n_z = -1/2;  n stays a BP texture.
Needs: gcc -O3 -march=native -o /tmp/relax_ne ../src/relax_ne.c -lm.  Run from data/."""
import os, sys, subprocess; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np, pickle
from scipy.ndimage import map_coordinates
from s1_skyrmion_vortices import vorticity, plaquette_flux

def run(rho_n, R0=16.0, K=1.0, r=-0.06, u=1.0, Lam=4.0, steps=400000, nsnap=20000, pin_n=False, seed=0):
    L = 2*int(4*R0); x = np.arange(L) - (L-1)/2; X, Y = np.meshgrid(x, x, indexing="xy"); rho = np.hypot(X, Y)
    Rd = L/2 - 1; inside = rho <= Rd; rim = inside & (rho > Rd - 2)
    a = rho**2/R0**2; n = np.stack([2*X/R0/(1+a), 2*Y/R0/(1+a), (a-1)/(a+1)], -1)
    e0 = np.sqrt(-r/(2*u)); m = np.array([1.0, 0, 0]) - n[..., :1]*n; m *= e0
    m += 0.002*np.random.default_rng(seed).normal(size=m.shape)*(inside & ~rim)[..., None]
    free_m = inside & ~rim; free_n = free_m & (not pin_n)
    with open(f"n2_in_{os.getpid()}.bin", "wb") as f:
        for arr in (n, m): f.write(np.ascontiguousarray(arr, np.float64).tobytes())
        for arr in (inside, free_n, free_m): f.write(arr.astype(np.uint8).tobytes())
    subprocess.run(["/tmp/relax_ne", f"n2_in_{os.getpid()}.bin", f"n2_out_{os.getpid()}.bin"] + [str(v) for v in (L, rho_n if not pin_n else 1.0, K, r, u, Lam, 0.1, steps, nsnap)], check=True)
    snaps = np.fromfile(f"n2_out_{os.getpid()}.bin").reshape(-1, 2, L, L, 3); os.remove(f"n2_in_{os.getpid()}.bin"); os.remove(f"n2_out_{os.getpid()}.bin")
    rows = []
    for k, (nk, mk) in enumerate(snaps):
        e = mk - np.einsum("...i,...i", mk, nk)[..., None]*nk
        Reff = np.sqrt(((nk[..., 2] < 0) & inside).sum()/np.pi)
        cx = X[(nk[..., 2] < 0) & inside].mean(); cy = Y[(nk[..., 2] < 0) & inside].mean()
        w = np.rint(vorticity(e, nk)[0]); ok = (inside[:-1, :-1] & inside[1:, 1:]) & (np.hypot(X[:-1, :-1]-cx, Y[:-1, :-1]-cy) < 3*Reff)
        zs = []
        a2 = (e**2).sum(-1)
        for i, j in zip(*np.nonzero(w*ok)):
            sl = (slice(i-2, i+4), slice(j-2, j+4)); xs, ys, v = X[sl].ravel(), Y[sl].ravel(), a2[sl].ravel()
            A = np.stack([np.ones_like(xs), xs, ys, xs*xs, xs*ys, ys*ys], 1); c = np.linalg.lstsq(A, v, rcond=None)[0]
            x0, y0 = np.linalg.solve([[2*c[3], c[4]], [c[4], 2*c[5]]], [-c[1], -c[2]])
            nz = map_coordinates(nk[..., 2], [[y0 + (L-1)/2], [x0 + (L-1)/2]], order=1)[0]       # n_z interpolated at the zero
            zs.append((float(np.hypot(x0-cx, y0-cy)), int(w[i, j]), float(nz)))
        rr = np.hypot(X-cx, Y-cy); msk = inside & (rr < 2.5*Reff)
        resid = np.sqrt(((nk[..., 2] - (rr**2-Reff**2)/(rr**2+Reff**2))[msk]**2).mean())
        Q = (plaquette_flux(nk)*(inside[:-1, :-1] & inside[1:, 1:])).sum()/(4*np.pi)
        rows.append((k*nsnap*0.1, Q, Reff, len(zs), np.mean([z[0] for z in zs]) if zs else np.nan, np.mean([z[2] for z in zs]) if zs else np.nan, resid, sum(z[1] for z in zs)))
    return np.array(rows), e0*e0*K

if __name__ == "__main__":
    out = {}
    cases = [("pinned", None), (1.0, 1.0), (0.3, 0.3), (0.1, 0.1), (0.05, 0.05)] if len(sys.argv) < 2 else [(v, None if v == "pinned" else float(v)) for v in sys.argv[1].split(",")]
    R0 = float(sys.argv[2]) if len(sys.argv) > 2 else 16.0; steps = int(sys.argv[3]) if len(sys.argv) > 3 else 400000
    for tag, rn in cases:
        rows, rho_e = run(rn or 1.0, R0=R0, steps=steps, nsnap=steps//20, pin_n=(rn is None)); out[tag] = rows
        lam = 0.0 if rn is None else rho_e/rn
        print(f"rho_n={tag}  lambda=rho_e/rho_n={lam:.3f}:  (t, Q, R, #zeros, sum w, zero radius/R, n_z at zeros, rms(n_z - BP))")
        for q in rows[[0, len(rows)//4, len(rows)//2, -2, -1]]:
            print(f"   t={q[0]:7.0f}  Q={q[1]:+.3f}  R={q[2]:6.2f}  zeros={int(q[3])} (sum w={int(q[7]):+d})  r_v/R={q[4]/q[2]:.3f}  n_z={q[5]:+.3f}  resid={q[6]:.4f}", flush=True)
    pickle.dump(out, open(f"n2_backreaction_{len(sys.argv)}_{R0:g}.pkl" if len(sys.argv) > 1 else "n2_backreaction.pkl", "wb"))

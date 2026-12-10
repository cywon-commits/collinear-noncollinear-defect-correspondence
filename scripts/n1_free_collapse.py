"""Is 'n pinned' a controlled approximation?  Let ALL spins move (overdamped flow, no pinning except the rim) and follow a
skyrmion of n = -S_A while it slowly shrinks.  Adiabatic picture: n stays a Belavin-Polyakov texture whose only slow
coordinate is its radius R(t); the canting field e follows instantly, with its two vortices on the ring n_z = -1/2.
Needs the compiled C relaxer: gcc -O3 -march=native -o /tmp/relax3c ../src/relax3c.c -lm.  Run from data/."""
import os, sys, subprocess; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pickle
from s7_three_coupling import Lattice
from m2_quartic_stiffness import bp
from m3_stable_skyrmion import diagnostics

def vortices(lat, S, R, cx=0.0, cy=0.0):
    sh = lambda a, s: np.roll(a, s, axis=(0, 1))
    T = np.stack([S, sh(S, (-1, 0)), sh(S, (0, -1))], -2); subs = np.stack([lat.sub, sh(lat.sub, (-1, 0)), sh(lat.sub, (0, -1))], -1)
    T = np.take_along_axis(T, np.argsort(subs, -1)[..., None], axis=-2)
    nn = -T[..., 0, :]; d = T[..., 1, :] - T[..., 2, :]; e = d - np.einsum("...i,...i", d, nn)[..., None]*nn
    den = 1 + nn[..., 2] + 1e-12; t1 = np.stack([1 - nn[..., 0]**2/den, -nn[..., 0]*nn[..., 1]/den, -nn[..., 0]], -1); t2 = np.cross(nn, t1)
    psi = np.einsum("...i,...i", e, t1) + 1j*np.einsum("...i,...i", e, t2)
    a = psi; b = sh(psi, (-1, 0)); c = sh(psi, (-1, -1)); dd = sh(psi, (0, -1))
    with np.errstate(all="ignore"):
        w = np.nan_to_num((np.angle(b/a) + np.angle(c/b) + np.angle(dd/c) + np.angle(a/dd))/(2*np.pi))
    px = lat.x + 1.25 - cx; py = lat.y + np.sqrt(3)/2*(1/3 + 1/2) - cy; pr = np.hypot(px, py)
    ok = (pr < 3*R) & (nn[..., 2] > -0.9) & sh(lat.inside, (-1, -1)) & lat.inside     # n_z < -0.9: singular point of the tangent frame
    idx = list(zip(*np.nonzero(np.rint(w)*ok)))
    # n_z at the vortex: average of -S_A over the A sites of the plaquette's two triangles
    return [(float(pr[i]), int(round(w[i])), float(nn[i][2]), float(px[i]), float(py[i])) for i in idx]

def run(g, R0, steps, nsnap, L=None, dt=0.1, seed=0, rim_bp=False):
    L = L or (int((4*R0 + 1)*4/np.sqrt(3)) + 2); L += (3 - L % 3) % 3
    lat = Lattice(L, g); rim = lat.inside & (lat.rho > lat.Rd - 2.5)
    body = lat.ground()[lat.sub]; n = bp(lat.x, lat.y, R0)
    if not rim_bp: n = np.where(rim[..., None], [0, 0, 1.0], n)      # rim_bp: the rim keeps the Belavin-Polyakov values (confined skyrmion)
    e1 = np.array([1.0, 0, 0]) - n[..., :1]*n; e1 /= np.linalg.norm(e1, axis=-1, keepdims=True) + 1e-12
    S = body[..., 2:3]*n + body[..., 0:1]*e1
    S += 0.01*np.random.default_rng(seed).normal(size=S.shape)*(~rim)[..., None]; S /= np.linalg.norm(S, axis=-1, keepdims=True)
    S[~lat.inside] = [0, 0, 1.0]
    with open("n1_in.bin", "wb") as f:
        f.write(S.astype(np.float64).tobytes()); f.write(lat.inside.astype(np.uint8).tobytes()); f.write((lat.inside & ~rim).astype(np.uint8).tobytes())
    subprocess.run(["/tmp/relax3c", "n1_in.bin", "n1_out.bin", str(L), str(g), str(dt), str(steps), str(nsnap)], check=True)
    snaps = np.fromfile("n1_out.bin").reshape(-1, L, L, 3); os.remove("n1_in.bin"); os.remove("n1_out.bin")
    E0 = lat.energy(lat.ground()[lat.sub]); rows = []
    A = lat.inside & (lat.sub == 0)
    for k, Sk in enumerate(snaps):
        Q, Reff, nzmin = diagnostics(lat, Sk)
        if abs(Q) < 0.5: rows.append((k*nsnap*dt, lat.energy(Sk)-E0, Q, Reff, np.nan, np.nan, 0, np.nan)); break
        nA = -Sk[A]; cx = (lat.x[A]*(nA[:, 2] < 0)).sum()/max((nA[:, 2] < 0).sum(), 1); cy = (lat.y[A]*(nA[:, 2] < 0)).sum()/max((nA[:, 2] < 0).sum(), 1)
        rr = np.hypot(lat.x[A]-cx, lat.y[A]-cy); m = rr < 2.5*Reff
        nz_bp = (rr**2 - Reff**2)/(rr**2 + Reff**2); resid = np.sqrt(((nA[:, 2] - nz_bp)[m]**2).mean())      # deviation of n from a BP profile
        v = vortices(lat, Sk, Reff, cx, cy)
        rows.append((k*nsnap*dt, lat.energy(Sk)-E0, Q, Reff, np.mean([q[0] for q in v]) if v else np.nan, np.mean([q[2] for q in v]) if v else np.nan, len(v), resid))
    return np.array(rows), (lat, snaps[-1], v)

if __name__ == "__main__":
    out = {}; mode = sys.argv[1] if len(sys.argv) > 1 else "confined"
    cases = [(0.45, 12.0, 100000), (0.52, 12.0, 300000), (0.56, 12.0, 300000), (0.65, 12.0, 300000), (0.8, 12.0, 300000)] if mode == "confined" else [(0.56, 12.0, 160000), (0.45, 12.0, 160000)]
    for g, R0, steps in cases:
        rows, (lat, Sf, v) = run(g, R0, steps, steps//40, rim_bp=(mode == "confined")); out[g] = (rows, Sf)
        print(f"g={g}: t, E-E0, Q, R(t), vortex ring radius, n_z at vortices, #vortices, rms(n_z - BP)")
        for r in rows[::(13 if mode == "confined" else 2)]:
            print(f"   {r[0]:8.0f} {r[1]:8.4f} {r[2]:+.2f}  R={r[3]:5.2f}  r_v={r[4]:5.2f}  r_v/R={r[4]/r[3]:.3f}  n_z={r[5]:+.3f}  nv={int(r[6])}  resid={r[7]:.4f}", flush=True)
        print("   final vortices (x, y, w, n_z):", [(round(q[3], 1), round(q[4], 1), q[1], round(q[2], 3)) for q in v], flush=True)
    pickle.dump(out, open(f"n1_{mode}.pkl", "wb"))

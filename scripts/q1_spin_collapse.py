"""Spin-model check of the collapse rule and of the local (meron <-> one zero) form of the count.
Three-coupling triangular model (J_AB = J_AC = 1, J_BC = g) with a stabiliser on n = -S_A only: interfacial DMI on the A-A
bonds and easy-axis anisotropy on A (src/relax3d.c).  Per unit area: D = Daa, K_u = Kua*2/(3 sqrt3), rho_n = (2 - g)/sqrt3 on the
collinear side.  Raising g through 1/2 switches on the canting order with rho_e = g (1 - c^2)/sqrt3, c = 1/(2g), xi_e^2 = g/[2(2g - 1)].
The rim is held in the uniform state (n = +z, e = x) of the current g.
Coarse fields on the up-triangles (one A, B, C each): n = -S_A, e = (S_B - S_C) projected perpendicular to n; Q and the zeros of e
use the frame-free plaquette flux and transport-corrected winding of s1_skyrmion_vortices.
In the canted phase the frame energy is (1/2)(rho_1 w_1^2 + rho_2 w_2^2 + rho_3 w_3^2) about e, the plane normal and n, and the
identity rho_2 = rho_1 + rho_3 makes it exactly (rho_1/2)|grad n|^2 + (rho_3/2)|grad e|^2: the n stiffness of the effective theory is
rho_1 = sqrt3 g c^2 (rho_n = (2 - g)/sqrt3 on the collinear side, continuous at g = 1/2), and lambda = rho_e/rho_1 = (4g^2 - 1)/3.
rho_1 falls with g, which by itself enlarges the skyrmion; with SCALE=1 the stabiliser is scaled with it, D = Daa rho_1/rho_1(1/2)
and likewise K_u, so that the bare n texture is unchanged and only lambda grows.
usage: q1_spin_collapse.py TAG L Daa Kua R_init G1,G2,...  (run from data/; environment DOWN=1 also runs the grid back down, SCALE=1 as above)"""
import os, sys, subprocess; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s7_three_coupling import Lattice
from s1_skyrmion_vortices import vorticity, plaquette_flux

TAG, L, Daa, Kua, R_init = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
GS = [float(v) for v in sys.argv[6].split(",")]
s3 = np.sqrt(3)

def body(g):
    c = min(1.0, 1/(2*g)); s = np.sqrt(1 - c*c); return np.array([[0, 0, -1.0], [s, 0, c], [-s, 0, c]])

def build(lat, n, g, seed=0):
    e1 = np.array([1.0, 0, 0]) - n[..., :1]*n; e1 /= np.linalg.norm(e1, axis=-1, keepdims=True) + 1e-12
    b = body(max(g, 0.5001))[lat.sub]; S = b[..., 2:3]*n + b[..., 0:1]*e1
    S += 1e-3*np.random.default_rng(seed).normal(size=S.shape); return S/np.linalg.norm(S, axis=-1, keepdims=True)

def rhobar(g):                                             # n stiffness of the effective theory
    if g <= 0.5: return (2 - g)/s3
    c = 1/(2*g); return s3*g*c*c

def relax(lat, S, g, steps, rim):
    sc = rhobar(g)/rhobar(0.5) if os.environ.get("SCALE") else 1.0
    b = body(max(g, 0.5))[lat.sub]; S = S.copy(); S[rim] = b[rim][:, [0, 1, 2]] * 0 + b[rim]      # rim: n = z, e = x
    tag = os.getpid()
    with open(f"q1_in_{tag}.bin", "wb") as f:
        f.write(np.ascontiguousarray(S, np.float64).tobytes()); f.write(lat.inside.astype(np.uint8).tobytes()); f.write((lat.inside & ~rim).astype(np.uint8).tobytes())
    subprocess.run(["/tmp/relax3d", f"q1_in_{tag}.bin", f"q1_out_{tag}.bin", str(L), str(g), str(Daa*sc), str(Kua*sc), "0.12", str(steps), str(steps)], check=True)
    S = np.fromfile(f"q1_out_{tag}.bin").reshape(-1, L, L, 3)[-1]; os.remove(f"q1_in_{tag}.bin"); os.remove(f"q1_out_{tag}.bin"); return S

def coarse(lat, S):
    """n and e on the up-triangle of every site (i, j): sites (i, j), (i+1, j), (i, j+1); grid kept in (i, j) order."""
    T = np.stack([S[:-1, :-1], S[1:, :-1], S[:-1, 1:]], -2)
    subs = np.stack([lat.sub[:-1, :-1], lat.sub[1:, :-1], lat.sub[:-1, 1:]], -1)
    T = np.take_along_axis(T, np.argsort(subs, -1)[..., None], axis=-2)
    n = -T[..., 0, :]; d = T[..., 1, :] - T[..., 2, :]; e = d - np.einsum("...i,...i", d, n)[..., None]*n
    x = lat.x[:-1, :-1] + 0.5 + 0.25; y = lat.y[:-1, :-1] + s3/4                       # rough centroid of the triangle
    ok = lat.inside[:-1, :-1] & lat.inside[1:, :-1] & lat.inside[:-1, 1:]
    return n, e, x, y, ok

def measure(lat, S, rim):
    n, e, x, y, ok = coarse(lat, S)
    okp = ok[:-1, :-1] & ok[1:, 1:] & ok[1:, :-1] & ok[:-1, 1:]
    flux = np.where(okp, plaquette_flux(n), 0.0); Q = flux.sum()/(4*np.pi)
    w, _, _ = vorticity(e, n); w = np.where(okp & (np.hypot(x[:-1, :-1], y[:-1, :-1]) < lat.Rd - 4), np.rint(w), 0)
    A = lat.inside & (lat.sub == 0); core = A & (S[..., 2] > 0)                          # S_A^z > 0  <=>  n_z < 0
    R = np.sqrt(core.sum()*(3*s3/2)/np.pi); Msm = (1 + S[..., 2])[A].sum()*(3*s3/2)/(2*np.pi)      # smooth area measure
    # halves along the long axis of the core
    out = dict(R=R, Rsm=np.sqrt(max(Msm, 0)), Q=Q, zeros=int(np.abs(w).sum()), wsum=int(w.sum()))
    if core.sum() > 3:
        px, py = lat.x[core], lat.y[core]; cx, cy = px.mean(), py.mean(); C = np.cov(np.stack([px - cx, py - cy]))
        ev, V = np.linalg.eigh(C); ax = V[:, 1]; out["axis_ratio"] = float(np.sqrt(ev[1]/max(ev[0], 1e-9)))
        X, Y = x[:-1, :-1] - cx, y[:-1, :-1] - cy; side = (X*ax[0] + Y*ax[1]) > 0
        out["Q_halves"] = (flux[side].sum()/(4*np.pi), flux[~side].sum()/(4*np.pi))
        out["w_halves"] = (int(w[side].sum()), int(w[~side].sum()))
        zi = np.nonzero(w); out["zero_pos"] = [(round(float(X[i]), 1), round(float(Y[i]), 1), int(w[i])) for i in zip(*zi)]
        nz = n[:-1, :-1, 2]; out["nz_at_zeros"] = [round(float(nz[i]), 2) for i in zip(*zi)]
    return out

lat0 = Lattice(L, 0.5); rim = lat0.inside & (lat0.rho > lat0.Rd - 2.5)
from m2_quartic_stiffness import bp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
n = bp(lat0.x, lat0.y, R_init); S = build(lat0, n, GS[0])
grid = GS + (GS[-2::-1] if os.environ.get("DOWN") else [])
Ku = Kua*2/(3*s3)
print(f"# {TAG}: L={L} Daa={Daa} Kua={Kua} (K_u per area {Ku:.5f}); D_c(rho_n at g=1/2) = {4/np.pi*np.sqrt(np.sqrt(3)/2*Ku/2):.4f}", flush=True)
for g in grid:
    lat = Lattice(L, g); Rold = None
    for k in range(60):
        S = relax(lat, S, g, 15000, rim); q = measure(lat, S, rim)
        if Rold is not None and abs(q["Rsm"] - Rold) < 0.004 and k >= 2: break
        if q["R"] == 0: break
        Rold = q["Rsm"]
    c = min(1, 1/(2*g)); rho_e = g*(1 - c*c)/s3 if g > 0.5 else 0.0
    rho1, rho2 = (s3*g*c*c, g*(2*c*c + 1)/s3) if g > 0.5 else ((2 - g)/s3,)*2
    print(f"g={g:.3f}  rho_e={rho_e:.4f}  rho_1,2={rho1:.3f},{rho2:.3f}  lambda=rho_e/rho_1={rho_e/rhobar(g):.3f}  R={q['R']:6.2f} Rsm={q['Rsm']:6.2f}  Q={q['Q']:+.3f}  zeros={q['zeros']} (sum w={q['wsum']:+d})"
          f"  axis={q.get('axis_ratio', np.nan):.2f}  Q halves={tuple(round(v, 2) for v in q.get('Q_halves', ()))}  w halves={q.get('w_halves')}"
          f"  zeros at {q.get('zero_pos') if q['zeros'] < 9 else '...'} n_z={q.get('nz_at_zeros') if q['zeros'] < 9 else '...'}  ({k+1} x 15000)", flush=True)
    np.save(f"q1_{TAG}_{g:.3f}.npy", S)
    if q["R"] == 0 and not os.environ.get("DOWN"): break

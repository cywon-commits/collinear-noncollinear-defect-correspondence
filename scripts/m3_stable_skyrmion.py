"""Is a skyrmion of n = -S_A stable in the SO(3)-symmetric three-coupling model with J2, on the canted side?
Prediction (P13): E(R) = 2 pi rho_e ln R + A/R^2  ->  R* = sqrt(A/(pi rho_e)),  A = -(2 pi/3)(K - 27 J2)/sqrt3, K = 2J - J',
rho_e = (J' - 6 J2) sin^2(theta)/sqrt3.  All spins free except a rim held in the uniform canted state."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np, pickle
from scipy.spatial import Delaunay
from s7_three_coupling import Lattice
from m2_quartic_stiffness import bp

def solid_angle(a, b, c):
    num = np.einsum("...i,...i", a, np.cross(b, c))
    den = 1 + np.einsum("...i,...i", a, b) + np.einsum("...i,...i", b, c) + np.einsum("...i,...i", c, a)
    return 2*np.arctan2(num, den)

def diagnostics(lat, S):
    m = lat.inside & (lat.sub == 0); pts = np.stack([lat.x[m], lat.y[m]], -1); n = -S[m]
    tri = Delaunay(pts).simplices
    p = pts[tri]; u, v = p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]; orient = np.sign(u[:, 0]*v[:, 1] - u[:, 1]*v[:, 0])
    ok = np.linalg.norm(p - p.mean(1, keepdims=True), axis=-1).max(1) < 1.2          # A sites are sqrt3 apart: centroid distance 1          # drop hull slivers
    Q = (orient*solid_angle(n[tri[:, 0]], n[tri[:, 1]], n[tri[:, 2]]))[ok].sum()/(4*np.pi)
    Reff = np.sqrt((n[:, 2] < 0).sum()*(3*np.sqrt(3)/2)/np.pi)
    return Q, Reff, n[:, 2].min()

def run(g, J2, R0, L=96, rounds=16, block=4000):
    lat = Lattice(L, g, J2); rim = lat.inside & (lat.rho > lat.Rd - 2.5)
    c = 1/(2*g); s = np.sqrt(1-c*c); body = lat.ground()[lat.sub]                 # (x: e, z: n) components
    n = bp(lat.x, lat.y, R0); n = np.where(rim[..., None], [0, 0, 1.0], n)
    # local frame: e1 = x projected on the tangent plane (zeros where n = +-x), then normalised
    e1 = np.array([1.0, 0, 0]) - n[..., :1]*n; e1 /= np.linalg.norm(e1, axis=-1, keepdims=True) + 1e-12
    S = body[..., 2:3]*n + body[..., 0:1]*e1
    S += 0.02*np.random.default_rng(0).normal(size=S.shape)*(~rim)[..., None]; S /= np.linalg.norm(S, axis=-1, keepdims=True)
    E0 = lat.energy(lat.ground()[lat.sub]); hist = []; free = (lat.inside & ~rim)[..., None]
    # overdamped gradient flow (a quasi-Newton minimiser takes steps large enough to unwind a lattice skyrmion)
    for k in range(rounds):
        Q, Reff, nzmin = diagnostics(lat, S); E = lat.energy(S); hist.append((k*block*0.15, E-E0, Q, Reff))
        print(f"   g={g} J2={J2} R0={R0} t={k*block*0.15:7.0f}: E-E0={E-E0:.5f}  Q={Q:+.3f}  R_eff={Reff:.2f}  min n_z={nzmin:+.2f}", flush=True)
        if abs(Q) < 0.5: break
        for t in range(block):
            H = lat.field(S); H -= np.einsum("...i,...i", H, S)[..., None]*S
            S = S + 0.15*H*free; S /= np.linalg.norm(S, axis=-1, keepdims=True)
    return lat, S, hist

if __name__ == "__main__":
    g, J2 = float(sys.argv[1]), float(sys.argv[2]); out = {}
    c = 1/(2*g); K = 2-g; rho_e = (g - 6*J2)*(1-c*c)/np.sqrt(3); A = -(2*np.pi/3)*(K - 27*J2)/np.sqrt(3)
    print(f"g={g} J2={J2}: rho_e={rho_e:.4f}  A={A:+.3f}  predicted R* = {np.sqrt(A/(np.pi*rho_e)) if A > 0 and rho_e > 0 else float('nan'):.2f}", flush=True)
    for R0 in [float(v) for v in sys.argv[3].split(",")]:
        lat, S, hist = run(g, J2, R0); out[R0] = (S, hist)
    pickle.dump(out, open(f"m3_g{g}_J2{J2}.pkl", "wb"))

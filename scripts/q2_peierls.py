"""Peierls energy of one canting zero (an e-vortex about n) in the three-coupling triangular model.
Uniform n (taken along x so that no spin sits at a pole of the L-BFGS angles), one zero of winding w, rim fixed to the ideal
vortex about the disk centre.  (1) relax from many starting core positions in the sqrt3 x sqrt3 cell -> local minima and
their energies; (2) string method (E, Ren, Vanden-Eijnden 2007) between two equivalent minima one magnetic period apart
-> minimum energy path and barrier.  Units J = 1; rho_e = g(1 - c^2)/sqrt3, xi_e^2 = g/[2(2g - 1)].
usage: q2_peierls.py g [L]   (run from data/)"""
import os, sys, pickle
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s7_three_coupling import Lattice

g = float(sys.argv[1]); L = int(sys.argv[2]) if len(sys.argv) > 2 else 72; W = 1
lat = Lattice(L, g); s3 = np.sqrt(3); c = 1/(2*g); s = np.sqrt(1 - c*c)
rho_e = g*(1 - c*c)/s3; xi = np.sqrt(g/(2*(2*g - 1)))
rim = lat.inside & (lat.rho > lat.Rd - 2.5); free = lat.inside & ~rim
N = np.array([1.0, 0, 0]); E1, E2 = np.array([0, 1.0, 0]), np.array([0, 0, 1.0])

def vortex(x0, y0, amp=1.0):
    a = W*np.arctan2(lat.y - y0, lat.x - x0); e = np.cos(a)[..., None]*E1 + np.sin(a)[..., None]*E2
    r = np.hypot(lat.x - x0, lat.y - y0); sa = s*np.tanh(r/(1.2*xi))**amp          # canting amplitude dips at the core
    ca = np.sqrt(1 - sa**2)
    S = np.where((lat.sub == 0)[..., None], -N, np.where((lat.sub == 1)[..., None], ca[..., None]*N + sa[..., None]*e,
                                                          ca[..., None]*N - sa[..., None]*e))
    return S

S_rim = vortex(0.0, 0.0)
def with_rim(S): S = S.copy(); S[rim] = S_rim[rim]; S[~lat.inside] = S_rim[~lat.inside]; return S

def core(S):
    """zero position: weighted centroid of the canting deficit on up- and down-triangles near its minimum."""
    pts, val = [], []
    for tri in ([(0, 0), (1, 0), (0, 1)], [(1, 0), (0, 1), (1, 1)]):              # up, down triangles (i, j offsets)
        T = [S[a:L-1+a, b:L-1+b] for a, b in tri]; sub = [lat.sub[a:L-1+a, b:L-1+b] for a, b in tri]
        ok = np.ones((L-1, L-1), bool)
        for a, b in tri: ok &= free[a:L-1+a, b:L-1+b]
        Sb = sum(np.where((sb == 1)[..., None], t, 0) for t, sb in zip(T, sub)); Sc = sum(np.where((sb == 2)[..., None], t, 0) for t, sb in zip(T, sub))
        d = Sb - Sc; d = d - (d @ N)[..., None]*N; amp = np.linalg.norm(d, axis=-1)/2
        xc = sum(lat.x[a:L-1+a, b:L-1+b] for a, b in tri)/3; yc = sum(lat.y[a:L-1+a, b:L-1+b] for a, b in tri)/3
        pts.append(np.stack([xc[ok], yc[ok]], -1)); val.append(amp[ok])
    P = np.concatenate(pts); V = np.concatenate(val); k = np.argmin(V); near = np.hypot(*(P - P[k]).T) < 2.0
    w = np.clip(s - V[near], 0, None)**2; return (P[near]*w[:, None]).sum(0)/w.sum(), V.min()

def relax_lbfgs(S):
    T, E, gmax = lat.minimise(with_rim(S), free, maxiter=40000, gtol=1e-11); return T, E, gmax

# (1) minima ---------------------------------------------------------------------------------------------------
starts = [(dx, dy) for dx in np.linspace(-0.9, 0.9, 7) for dy in np.linspace(-0.9, 0.9, 7)]
mins = []
for (dx, dy) in starts:
    T, E, gm = relax_lbfgs(vortex(dx, dy)); p, vmin = core(T)
    mins.append((E, p[0], p[1], dx, dy, gm, T))
mins.sort(key=lambda t: t[0])
E0 = mins[0][0]
print(f"# g={g}  rho_e={rho_e:.4f}  xi_e={xi:.3f}  L={L}  (energies relative to the lowest, units J)")
uniq = []
for m in mins:
    if all(np.hypot(m[1] - u[1], m[2] - u[2]) > 0.15 for u in uniq): uniq.append(m)
for u in uniq:
    i = np.argmin(np.hypot(lat.x - u[1], lat.y - u[2])); site = "ABC"[lat.sub.ravel()[i]]
    print(f"minimum at ({u[1]:+.3f}, {u[2]:+.3f})  E - E0 = {u[0] - E0:.6f}  nearest site {site} at {np.hypot(lat.x.ravel()[i] - u[1], lat.y.ravel()[i] - u[2]):.2f}  |grad|={u[5]:.1e}", flush=True)

# (2) string between the lowest minimum and its copy one A-A period away (along each of two directions) ----------
def descend(S, n, dt=0.08):
    for _ in range(n):
        F = lat.field(S); F -= np.einsum("...i,...i", F, S)[..., None]*S
        S = np.where(free[..., None], S + dt*F, S); S /= np.linalg.norm(S, axis=-1, keepdims=True)
    return S

def string(SA, SB, M=21, iters=4000):
    xa, xb = np.array(core(SA)[0]), np.array(core(SB)[0])
    imgs = [SA] + [descend(with_rim(vortex(*(xa + (xb - xa)*t/(M - 1)))), 20) for t in range(1, M - 1)] + [SB]
    Eold = None
    for it in range(iters):
        imgs = [imgs[0]] + [descend(S, 2) for S in imgs[1:-1]] + [imgs[-1]]
        X = np.array([S[free].ravel() for S in imgs]); d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(X, axis=0), axis=1))]
        t = np.linspace(0, d[-1], M); Xn = np.array([np.interp(t, d, X[:, k]) for k in range(X.shape[1])]).T
        for k in range(1, M - 1):
            v = Xn[k].reshape(-1, 3); v /= np.linalg.norm(v, axis=1, keepdims=True); S = imgs[k].copy(); S[free] = v; imgs[k] = S
        if it % 100 == 99:
            E = np.array([lat.energy(S) for S in imgs])
            if Eold is not None and np.abs(E - Eold).max() < 1e-9: break
            Eold = E
    E = np.array([lat.energy(S) for S in imgs]); P = np.array([core(S)[0] for S in imgs])
    return E, P, d, imgs

res = dict(g=g, rho_e=rho_e, xi=xi, L=L, minima=[(u[0] - E0, u[1], u[2]) for u in uniq])
Smin = mins[0][6]; p0 = np.array(mins[0][1:3])
for name, vec in (("a1", np.array([1.5, s3/2])), ("a2", np.array([0.0, s3]))):
    T, E, gm = relax_lbfgs(vortex(*(p0 + vec))); p1 = np.array(core(T)[0])
    print(f"[{name}] second end at ({p1[0]:+.3f}, {p1[1]:+.3f}), dE(ends) = {E - mins[0][0]:+.2e}  (rim bias)", flush=True)
    Es, Ps, ds, imgs = string(Smin, T)
    Eb = Es - Es[0]; k = np.argmax(Eb)
    print(f"[{name}] path length {np.linalg.norm(p1 - p0):.3f}; barrier dE_P = {Eb.max():.6f} J = {Eb.max()/rho_e:.4f} rho_e at image {k}, core ({Ps[k][0]:+.2f},{Ps[k][1]:+.2f})", flush=True)
    print("   profile:", " ".join(f"{v:.5f}" for v in Eb)); print("   core x:", " ".join(f"{p[0]:+.2f}" for p in Ps)); print("   core y:", " ".join(f"{p[1]:+.2f}" for p in Ps), flush=True)
    res[name] = dict(E=Eb, P=Ps, end=p1, dEends=E - mins[0][0])
pickle.dump(res, open(f"q2_peierls_g{g:.2f}.pkl", "wb"))

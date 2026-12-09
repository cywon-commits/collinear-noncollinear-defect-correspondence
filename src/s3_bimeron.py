"""S3: Ising (easy-axis) collinear phase <-> spin-flop (easy-plane) phase for the Neel/collinear axis n.
E = -J sum n_i.n_j - K sum n_z^2 + D sum (z x r_ij).(n_i x n_j) - hx sum n_x     (K>0: Ising, K<0: flopped)
(i) skyrmion at K>0  --(K -> -K)-->  bimeron, Q conserved.   (ii) straight Ising wall: width ~ sqrt(J/2K) diverges at the flop point.
"""
import numpy as np, matplotlib, pickle
matplotlib.use("Agg")

J = 1.0

def heff(n, K, D, hx):
    H = np.zeros_like(n)
    for ax, sh, r in [(1, -1, (1, 0)), (1, 1, (-1, 0)), (0, -1, (0, 1)), (0, 1, (0, -1))]:
        nj = np.roll(n, sh, axis=ax)
        d = np.array([-r[1], r[0], 0.0])           # z x r_ij
        H += J*nj - D*np.cross(nj, d)
    H[..., 2] += 2*K*n[..., 2]
    H[..., 0] += hx
    return H

def energy(n, K, D, hx):
    e = 0.0
    for ax, sh, r in [(1, -1, (1, 0)), (0, -1, (0, 1))]:
        nj = np.roll(n, sh, axis=ax); d = np.array([-r[1], r[0], 0.0])
        e += (-J*np.einsum("...i,...i", n, nj) + D*np.einsum("...i,...i", np.cross(n, nj), np.broadcast_to(d, n.shape))).sum()
    return e - K*(n[..., 2]**2).sum() - hx*n[..., 0].sum()

def solid_angle(a, b, c):
    num = np.einsum("...i,...i", a, np.cross(b, c))
    den = 1 + np.einsum("...i,...i", a, b) + np.einsum("...i,...i", b, c) + np.einsum("...i,...i", c, a)
    return 2*np.arctan2(num, den)

def Qdens(n):
    a = n; b = np.roll(n, -1, axis=1); c = np.roll(np.roll(n, -1, axis=1), -1, axis=0); d = np.roll(n, -1, axis=0)
    return (solid_angle(a, b, c) + solid_angle(a, c, d))/(4*np.pi)

def relax(n, K, D, hx, steps, dt=0.1, snaps=()):
    out = {}
    for t in range(steps+1):
        if t in snaps: out[t] = n.copy()
        H = heff(n, K, D, hx)
        H -= np.einsum("...i,...i", H, n)[..., None]*n
        n = n + dt*H
        n /= np.linalg.norm(n, axis=-1, keepdims=True)
    return n, out

def skyrmion(L, R):
    x = np.arange(L) - (L-1)/2
    X, Y = np.meshgrid(x, x, indexing="xy")
    rho = np.hypot(X, Y) + 1e-9; phi = np.arctan2(Y, X)
    th = 2*np.arctan2(R, rho)*np.exp(-0*rho)
    th = np.pi*np.clip(1 - rho/(2*R), 0, 1)
    return np.stack([np.sin(th)*np.cos(phi), np.sin(th)*np.sin(phi), np.cos(th)], -1), X, Y

if __name__ == "__main__":
    L = 64; D = 0.25; K0 = 0.08
    rg = np.random.default_rng(0)
    n, X, Y = skyrmion(L, 6)
    n, _ = relax(n, K0, D, 0.0, 20000)
    q0 = Qdens(n).sum()
    print("Ising-side skyrmion: Q=", round(q0, 3), "E-E_FM=", round(energy(n, K0, D, 0)-(-2*J-K0)*L*L, 4), "min nz", n[..., 2].min().round(3), "radius(nz=0) ~", np.sqrt((n[..., 2] < 0).sum()/np.pi).round(2))
    res = {"sk": n.copy()}
    # sweep the anisotropy through the flop point, small in-plane field picks the flopped direction
    n = n + 0.01*rg.normal(size=n.shape); n /= np.linalg.norm(n, axis=-1, keepdims=True)
    Ks = [0.06, 0.04, 0.02, 0.0, -0.02, -0.04, -0.06, -0.08]
    hist = []
    for K in Ks:
        n, _ = relax(n, K, D, 0.01, 15000)
        q = Qdens(n)
        hist.append((K, q.sum(), n[..., 2].min(), n[..., 2].max(), n[..., 0].mean(), n[..., 2].mean()))
        print("K=%+.2f Q=%+.3f nz[min,max]=[%.2f,%.2f] <nx>=%.3f <nz>=%.3f" % hist[-1], flush=True)
        res[K] = n.copy()
    n, _ = relax(n, -0.08, D, 0.0, 30000)
    q = Qdens(n)
    print("final K=-0.08, hx=0: Q=%+.3f nz[min,max]=[%.2f,%.2f]" % (q.sum(), n[..., 2].min(), n[..., 2].max()))
    res["final"] = n.copy(); res["hist"] = hist
    pickle.dump(res, open("s3.pkl", "wb"))

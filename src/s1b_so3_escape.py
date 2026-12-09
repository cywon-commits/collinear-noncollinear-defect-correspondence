"""S1b: SO(3) frame model deep in the noncollinear phase.
R_i in SO(3) written with unit quaternions q_i (q ~ -q).  E = sum_<ij> [1-(q_i.q_j)^2]  (= isotropic frame stiffness, Tr R_i^T R_j = 4(q.q)^2-1)
Disk with fixed rim: R(phi) = rotation about z by m*phi.  m=1: Z2 vortex (cannot be removed).  m=2: trivial -> core escapes, n=R z covers S^2 once.
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def setup(L, m, seed=0, init="planar"):
    x = np.arange(L) - (L-1)/2
    X, Y = np.meshgrid(x, x, indexing="xy")
    rho = np.hypot(X, Y); phi = np.arctan2(Y, X)
    Rd = (L-1)/2 - 0.5
    inside = rho <= Rd
    rim = inside & (rho > Rd-1.5)
    q = np.stack([np.cos(m*phi/2), 0*phi, 0*phi, np.sin(m*phi/2)], -1)
    rg = np.random.default_rng(seed)
    if init == "escape":   # tilt the rotation axis in the core:  q -> great hemisphere
        beta = 0.5*np.pi*np.clip(rho/Rd, 0, 1)
        qe = np.stack([np.sin(beta)*np.cos(m*phi/2), np.cos(beta), 0*phi, np.sin(beta)*np.sin(m*phi/2)], -1)
        q = np.where(rim[..., None], q, qe)
    if init == "random":
        q = np.where(rim[..., None], q, rg.normal(size=q.shape))
    q += 0.05*rg.normal(size=q.shape)*(~rim)[..., None]
    q /= np.linalg.norm(q, axis=-1, keepdims=True)
    return q, inside, rim, X, Y

def neighbors(q, inside):
    """yield (shifted q, valid mask) for the 4 neighbours"""
    for ax, sh in [(0, 1), (0, -1), (1, 1), (1, -1)]:
        qs = np.roll(q, sh, axis=ax); ms = np.roll(inside, sh, axis=ax)
        yield qs, (ms & inside)

def energy_density(q, inside):
    e = np.zeros(q.shape[:2])
    for qs, v in neighbors(q, inside):
        e += 0.5*v*(1-np.einsum("...i,...i", q, qs)**2)
    return e

def relax(q, inside, rim, steps=40000, dt=0.05):
    free = (inside & ~rim)[..., None]
    for t in range(steps):
        F = np.zeros_like(q)
        for qs, v in neighbors(q, inside):
            d = np.einsum("...i,...i", q, qs)[..., None]
            F += 2*v[..., None]*d*qs
        F -= np.einsum("...i,...i", F, q)[..., None]*q
        q = np.where(free, q + dt*F, q)
        q /= np.linalg.norm(q, axis=-1, keepdims=True)
    return q

def rot(q, v):
    w = q[..., 0:1]; u = q[..., 1:]
    v = np.broadcast_to(v, u.shape)
    return v + 2*np.cross(u, np.cross(u, v) + w*v)

def solid_angle(a, b, c):
    num = np.einsum("...i,...i", a, np.cross(b, c))
    den = 1 + np.einsum("...i,...i", a, b) + np.einsum("...i,...i", b, c) + np.einsum("...i,...i", c, a)
    return 2*np.arctan2(num, den)

def skyrmion_number(n, inside):
    a = n[:-1, :-1]; b = n[:-1, 1:]; c = n[1:, 1:]; d = n[1:, :-1]
    ok = inside[:-1, :-1] & inside[:-1, 1:] & inside[1:, 1:] & inside[1:, :-1]
    return ((solid_angle(a, b, c) + solid_angle(a, c, d))*ok).sum()/(4*np.pi)

if __name__ == "__main__":
    sizes = [17, 25, 33, 49]
    runs = [(1, "planar"), (1, "random"), (2, "planar"), (2, "escape"), (2, "random")]
    E = {r: [] for r in runs}; keep = {}
    for L in sizes:
        for m, init in runs:
            q, inside, rim, X, Y = setup(L, m, init=init, seed=3)
            q = relax(q, inside, rim, steps=int(40*L*L)+4000)
            ed = energy_density(q, inside)
            n = rot(q, np.array([0, 0, 1.0]))
            Qn = skyrmion_number(n, inside)
            E[(m, init)].append(ed.sum())
            print(L, m, init, "E=", round(ed.sum(), 4), "max e-dens", round(ed.max(), 4), "Q[n]=", round(Qn, 3), "min n_z", round(n[inside][:, 2].min(), 3), flush=True)
            if L == 49: keep[(m, init)] = (q, inside, X, Y, ed, Qn)
    import pickle; pickle.dump((sizes, E, keep), open("s1b.pkl", "wb"))

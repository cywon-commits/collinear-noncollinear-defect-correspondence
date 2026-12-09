"""S1: collinear (S^2) -> noncollinear (SO(3)) : a skyrmion of n forces 2Q zeros of the transverse order e.
n fixed (skyrmion), e_i in R^3 with e_i.n_i=0.
E = (K/2) sum_<ij> |e_i-e_j|^2 + sum_i ( r|e|^2 + u|e|^4 )
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rng = np.random.default_rng(1)

def skyrmion(L, R, Q=1, helicity=0.0):
    x = np.arange(L) - (L-1)/2
    X, Y = np.meshgrid(x, x, indexing="xy")
    rho = np.hypot(X, Y) + 1e-12; phi = np.arctan2(Y, X)
    # Belavin-Polyakov profile of degree Q: w = (z/R)^Q ; n=-z at centre, +z outside
    # compact profile: n=-z at centre, exactly +z for rho>=2R (so that all emergent flux is inside the box)
    th = np.pi*np.clip(1-rho/(2*R), 0, 1)
    n = np.stack([np.sin(th)*np.cos(Q*phi+helicity), np.sin(th)*np.sin(Q*phi+helicity), np.cos(th)], -1)
    return n, X, Y

def solid_angle(a, b, c):
    num = np.einsum("...i,...i", a, np.cross(b, c))
    den = 1 + np.einsum("...i,...i", a, b) + np.einsum("...i,...i", b, c) + np.einsum("...i,...i", c, a)
    return 2*np.arctan2(num, den)

def plaquette_flux(n):
    a = n[:-1, :-1]; b = n[:-1, 1:]; c = n[1:, 1:]; d = n[1:, :-1]
    return solid_angle(a, b, c) + solid_angle(a, c, d)

def proj(e, n):
    return e - np.einsum("...i,...i", e, n)[..., None]*n

def relax(n, r, u=1.0, K=1.0, steps=20000, dt=0.1, seed=0):
    L = n.shape[0]
    rg = np.random.default_rng(seed)
    e = proj(np.sqrt(max(-r,1e-3)/2)*np.array([1.0,0,0])+0.01*rg.normal(size=n.shape), n)
    for t in range(steps):
        lap = np.zeros_like(e); cnt = np.zeros(e.shape[:2]+(1,))
        lap[1:] += e[:-1]; cnt[1:] += 1
        lap[:-1] += e[1:]; cnt[:-1] += 1
        lap[:, 1:] += e[:, :-1]; cnt[:, 1:] += 1
        lap[:, :-1] += e[:, 1:]; cnt[:, :-1] += 1
        e2 = np.einsum("...i,...i", e, e)[..., None]
        F = K*(lap - cnt*e) - 2*r*e - 4*u*e2*e
        e = proj(e + dt*F, n)
    return e

def transport(e_i, n_i, n_j):
    """parallel transport e_i (tangent at n_i) to the tangent plane at n_j (minimal rotation)."""
    ax = np.cross(n_i, n_j); c = np.einsum("...i,...i", n_i, n_j)[..., None]
    return e_i*c + np.cross(ax, e_i) + ax*np.einsum("...i,...i", ax, e_i)[..., None]/(1+c)

def link_angle(e_i, n_i, e_j, n_j):
    t = transport(e_i, n_i, n_j)
    s = np.einsum("...i,...i", n_j, np.cross(t, e_j)); c = np.einsum("...i,...i", t, e_j)
    return np.arctan2(s, c)

def vorticity(e, n):
    a = (slice(None, -1), slice(None, -1)); b = (slice(None, -1), slice(1, None))
    c = (slice(1, None), slice(1, None)); d = (slice(1, None), slice(None, -1))
    tot = (link_angle(e[a], n[a], e[b], n[b]) + link_angle(e[b], n[b], e[c], n[c])
           + link_angle(e[c], n[c], e[d], n[d]) + link_angle(e[d], n[d], e[a], n[a]))
    # holonomy of the transport around the plaquette = solid angle; remove it
    hol = plaquette_flux(n)
    w = (tot + hol)/(2*np.pi)
    return w, tot, hol

if __name__ == "__main__":
    L = 80
    fig, axs = plt.subplots(2, 3, figsize=(15, 9.6))
    out = []
    for row, (Q, R) in enumerate([(1, 10), (2, 12)]):
        n, X, Y = skyrmion(L, R, Q)
        flux = plaquette_flux(n)
        Qnum = flux.sum()/(4*np.pi)
        for col, r in enumerate([-0.02, -0.3]):
            e = relax(n, r, steps=30000 if r > -0.1 else 12000)
            amp = np.linalg.norm(e, axis=-1)
            w, tot, hol = vorticity(e, n)
            wi = np.rint(w)
            ys, xs = np.nonzero(np.abs(wi) > 0.5)
            out.append((Q, r, Qnum, float(w.sum()), [(int(a), int(b), int(wi[a, b])) for a, b in zip(ys, xs)]))
            ax = axs[row, col+1]
            im = ax.imshow(amp/np.sqrt(-r/2), origin="lower", cmap="viridis", extent=[X.min(), X.max(), Y.min(), Y.max()], vmin=0, vmax=1.05)
            s = 4
            ax.quiver(X[::s, ::s], Y[::s, ::s], e[::s, ::s, 0], e[::s, ::s, 1], color="w", scale=np.sqrt(-r/2)*28, width=0.004)
            for a, b in zip(ys, xs):
                ax.plot(X[a, b]+0.5, Y[a, b]+0.5, "o", mfc="none", mec="r", ms=14, mew=2)
            ax.contour(X, Y, n[..., 2], levels=[0], colors="w", linestyles=":", linewidths=1)
            ax.set_title(f"Q={Q}, r={r}: |e|/e0 and e (xy proj.)\nzeros of e: {len(ys)},  total vorticity {w.sum():+.0f}", fontsize=10)
            plt.colorbar(im, ax=ax, fraction=0.046)
        ax = axs[row, 0]
        im = ax.imshow(n[..., 2], origin="lower", cmap="RdBu_r", extent=[X.min(), X.max(), Y.min(), Y.max()], vmin=-1, vmax=1)
        s = 4
        ax.quiver(X[::s, ::s], Y[::s, ::s], n[::s, ::s, 0], n[::s, ::s, 1], scale=28, width=0.004)
        ax.set_title(f"collinear axis n: skyrmion Q={Qnum:+.0f}\nemergent flux = {flux.sum()/(2*np.pi):+.0f} x 2π", fontsize=10)
        plt.colorbar(im, ax=ax, fraction=0.046)
    plt.tight_layout(); plt.savefig("../figures/fig1_skyrmion_to_vortices.png", dpi=130)
    for o in out: print(o)

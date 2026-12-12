"""Fig. 15 (supplement): Peierls barrier of one canting zero against xi_e.  Spin model: hop between neighbouring A sites
(saddle at the B-C bond midpoint), string method, scripts/q2_peierls.py, rim spring removed; pinning lattice = A sublattice,
|G1| = 4 pi/3.  Effective theory on the square lattice: bond-midpoint saddle minus plaquette minimum, scripts/q3_xy_peierls.py;
|G1| = 2 pi.  Lines: fits dE_P/rho_e = A exp(-kappa |G1| xi_e).  Run from figures/."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
spin = np.array([[0.707, 0.3561], [0.816, 0.2770], [0.935, 0.1707], [1.225, 0.0421]])     # g = 1.0, 0.8, 0.7, 0.6
spin_ub = (1.658, 0.005)                                                                   # g = 0.55: upper bound
sq = np.array([[0.9, 0.0239], [1.2, 0.00266], [1.6, 8.2e-5], [2.0, 3.9e-6]])
sq_small = np.array([[0.5, 0.124], [0.7, 0.0669]])
fig, ax = plt.subplots(figsize=(3.6, 3.0))
for d, G, col, lab in ((spin, 4*np.pi/3, "#257de0", "three-coupling spin model ($|G_1| = 4\\pi/3$)"), (sq, 2*np.pi, "#f47230", "effective theory, square lattice ($|G_1| = 2\\pi$)")):
    p = np.polyfit(d[:, 0], np.log(d[:, 1]), 1); xx = np.linspace(0.4, 2.2, 50)
    ax.semilogy(d[:, 0], d[:, 1], "o", color=col, ms=5, label=f"{lab}\n  fit $\\kappa$ = {-p[0]/G:.2f}")
    ax.semilogy(xx, np.exp(np.polyval(p, xx)), "-", color=col, lw=1, alpha=0.6)
ax.semilogy(*sq_small.T, "o", color="#f47230", mfc="white", ms=5)
ax.annotate("", xy=(spin_ub[0], spin_ub[1]*0.25), xytext=spin_ub, arrowprops=dict(arrowstyle="->", color="#257de0", lw=1))
ax.plot(*spin_ub, "_", color="#257de0", ms=10, mew=2)
ax.set_xlabel("$\\xi_e$ (lattice spacings)"); ax.set_ylabel("$\\Delta E_P/\\rho_e$"); ax.set_ylim(1e-6, 1); ax.set_xlim(0.4, 2.2)
ax.legend(fontsize=6, frameon=False, loc="lower left")
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.tick_params(labelsize=7.5); fig.tight_layout(); fig.savefig("fig15_peierls.png", dpi=200)

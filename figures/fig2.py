import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/
import pickle, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from s1b_so3_escape import rot
sizes, E, keep = pickle.load(open("s1b.pkl", "rb"))
fig, axs = plt.subplots(2, 4, figsize=(19, 9.6))
rows = [((1, "planar"), "rim 2π (m=1): Z2 vortex"), ((2, "planar"), "rim 4π (m=2): two Z2 vortices"), ((2, "escape"), "rim 4π (m=2): escaped = skyrmion")]
def panel(ax, F, col, key, title, cmap):
    q, inside, X, Y, ed, Qn = keep[key]
    ext = [X.min(), X.max(), Y.min(), Y.max()]; s = 3
    v = rot(q, np.array(F, float)); m = np.where(inside, 1.0, np.nan)
    im = ax.imshow(v[..., 2]*m, origin="lower", cmap=cmap, vmin=-1, vmax=1, extent=ext)
    ax.quiver(X[::s, ::s], Y[::s, ::s], (v[..., 0]*m)[::s, ::s], (v[..., 1]*m)[::s, ::s], scale=26, width=0.004)
    ax.set_title(title, fontsize=10); ax.set_xticks([]); ax.set_yticks([])
    return im
# top row: e=Rx for the three states, + energy
for c, (key, lab) in enumerate(rows):
    panel(axs[0, c], [1, 0, 0], c, key, lab + "\n e = R x̂ (arrows xy, colour e_z)", "PuOr")
    q, inside, X, Y, ed, Qn = keep[key]
    im = panel(axs[1, c], [0, 0, 1], c, key, f"n = R ẑ  (colour n_z),  Q[n] = {Qn:+.2f},  max energy density {ed.max():.2f}", "RdBu_r")
ax = axs[0, 3]
Rr = (np.array(sizes)-1)/2-0.5
ax.semilogx(Rr, E[(1, "planar")], "o-", label="m=1  Z2 vortex")
ax.semilogx(Rr, E[(2, "planar")], "s-", label="m=2  two Z2 vortices")
ax.semilogx(Rr, E[(2, "escape")], "^-", label="m=2  escaped (skyrmion)")
ax.axhline(4*np.pi, color="k", ls=":", lw=1); ax.text(Rr[0], 4*np.pi+0.2, "4π (great hemisphere of S³)", fontsize=9)
ax.set_xlabel("disk radius R"); ax.set_ylabel("E"); ax.legend(fontsize=9); ax.grid(alpha=.3); ax.set_title("energy vs disk size")
ax = axs[1, 3]
for key, lab in rows:
    q, inside, X, Y, ed, Qn = keep[key]
    L = q.shape[0]; ax.semilogy(X[L//2], ed[L//2]+1e-6, label=lab.split(":")[1])
ax.set_xlabel("x (cut through centre)"); ax.set_ylabel("energy density"); ax.legend(fontsize=9); ax.grid(alpha=.3)
plt.tight_layout(); plt.savefig("../figures/fig2_so3_escape.png", dpi=120)
for k in E: print(k, np.round(E[k], 3))

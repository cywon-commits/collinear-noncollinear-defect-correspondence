"""Manuscript Fig. 1 (concept).
(a) Canting angle theta(g) of the three-coupling model, cos(theta) = 1/(2g), with sublattice icons: collinear ferrimagnet (S^2), canted coplanar (SO(3)), 120 deg.
(b) Fibration S^1 -> SO(3) -> S^2 and the boundary map x2.
(c) Computed texture: canting field e on a rigid Belavin-Polyakov skyrmion (Q = -1, R = 9, xi_e = 1.8); two same-sign vortices of e.
Run from manuscript/figures/."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "scripts"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src"))
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from p10_zero_positions import bp_skyrmion, step, zero_radii
from s1_skyrmion_vortices import proj

INK, MUTED, BLUE, ORANGE = "#1a1a1a", "#6b6b6b", "#257de0", "#f47230"
div = LinearSegmentedColormap.from_list("div", ["#2a6fdb", "#efefef", "#d64545"])
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7})
fig = plt.figure(figsize=(7.0, 2.6)); gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 1.0], wspace=0.35)

# (a) canting angle and sublattice icons
ax = fig.add_subplot(gs[0]); g = np.linspace(0.3, 1.3, 400); th = np.degrees(np.arccos(np.clip(1/(2*g), -1, 1)))
ax.plot(g, np.where(g > 0.5, th, 0), color=BLUE, lw=2)
ax.axvline(0.5, color=MUTED, lw=0.8, ls=":"); ax.axvline(1.0, color=MUTED, lw=0.8, ls=":")
ax.set_xlabel(r"$g = J'/J$"); ax.set_ylabel(r"canting angle $\theta$ (deg)"); ax.set_xlim(0.3, 1.3); ax.set_ylim(-5, 125)
ax.text(0.415, 117, "collinear\n$S^2$", ha="center", va="top", fontsize=7, color=INK)
ax.text(0.75, 117, "canted\nSO(3)", ha="center", va="top", fontsize=7, color=INK)
ax.text(1.15, 117, "120°\nat $g=1$", ha="center", va="top", fontsize=7, color=INK)
for gg, x0 in ((0.40, 0.40), (0.75, 0.75), (1.0, 1.15)):            # spin icons: A up, B and C canted by theta from down
    t = np.arccos(min(1, 1/(2*gg))) if gg > 0.5 else 0.0; y0 = 82; s = 15
    for (dx, dy), c in zip(((0, 1), (np.sin(t), -np.cos(t)), (-np.sin(t), -np.cos(t))), ("A", "B", "C")):
        ax.annotate("", xy=(x0 + 0.085*dx, y0 + s*dy), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=1.0, color=INK if c == "A" else ORANGE, mutation_scale=7))
ax.set_title("(a) three-coupling model", loc="left")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)

# (b) fibration and boundary map
ax = fig.add_subplot(gs[1]); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.set_title("(b) what maps to what", loc="left")
ax.text(0.5, 0.88, r"$S^1 \;\rightarrow\; \mathrm{SO}(3) \;\rightarrow\; S^2$", ha="center", fontsize=9)
ax.text(0.5, 0.78, r"(rotations about $\mathbf{n}$)      (frame)      ($\mathbf{n}$)", ha="center", fontsize=6.5, color=MUTED)
ax.text(0.5, 0.56, r"$\pi_2(S^2)=\mathbb{Z}\;\rightarrow\;\pi_1(S^1)=\mathbb{Z}\;\rightarrow\;\pi_1(\mathrm{SO}(3))=\mathbb{Z}_2$", ha="center", fontsize=6.8)
ax.text(0.36, 0.63, r"$\times 2$", ha="center", fontsize=7, color=ORANGE)
ax.text(0.5, 0.40, r"skyrmion $Q$  $\longmapsto$  canting winding $\sum w = 2Q$", ha="center", fontsize=7.5)
ax.text(0.5, 0.27, r"$2Q$ zeros of $\mathbf{e}$ (Euler class of $TS^2$)", ha="center", fontsize=7.5)
ax.text(0.5, 0.10, "number: topology    positions, energy: elasticity", ha="center", fontsize=6.5, color=MUTED)

# (c) computed texture
ax = fig.add_subplot(gs[2]); L, R, Q, r = 48, 9, 1, -0.3
n, X, Y = bp_skyrmion(L, R, Q); e = proj(np.broadcast_to(np.sqrt(-r/2)*np.array([1.0, 0, 0]), n.shape).copy(), n)
for t in range(6000): e = step(e, n, r)
z = zero_radii(e, n, X, Y)
ax.imshow(n[..., 2], origin="lower", cmap=div, vmin=-1, vmax=1, extent=(X.min() - .5, X.max() + .5, Y.min() - .5, Y.max() + .5))
k = 3; sl = (slice(1, None, k), slice(1, None, k))
ax.quiver(X[sl], Y[sl], e[sl][..., 0], e[sl][..., 1], color=INK, scale=4.0, width=0.006, headwidth=3)
for rad, azi, w in z:
    x0, y0 = rad*np.cos(np.radians(azi)), rad*np.sin(np.radians(azi))
    ax.add_patch(plt.Circle((x0, y0), 1.8, fill=False, ec=ORANGE, lw=1.6))
ax.add_patch(plt.Circle((0, 0), R/np.sqrt(3), fill=False, ec=MUTED, lw=0.8, ls="--"))
ax.set_xlim(-20, 20); ax.set_ylim(-20, 20); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.set_title(r"(c) canting field on a skyrmion", loc="left")
ax.text(0, -23, r"colour: $n_z$; circles: zeros of $\mathbf{e}$; dashed: $n_z=-1/2$", ha="center", va="top", fontsize=6, color=INK)
print("zeros (radius, azimuth, w):", [(round(a, 2), round(b), c) for a, b, c in z])
fig.savefig("fig1_concept.png", dpi=300, bbox_inches="tight"); fig.savefig("fig1_concept.pdf", bbox_inches="tight")

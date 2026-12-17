"""Fig. 2: a skyrmion forces 2Q same-sign zeros of the canting field; a thermal vortex-antivortex pair on uniform n is neutral.
Effective theory with n fixed (Belavin-Polyakov-like compact profile, R = 10) and the canting field e relaxed (GL, r = -0.3, L = 80).
(a) Q = 1, (b) Q = 2: |e|/e0 (grey scale), e (arrows), n_z = 0 (dashed ring), zeros with their winding w about n.
(c) vortex-antivortex pair on uniform n after short relaxation.  (d) Mermin-Ho bookkeeping inside a loop of radius R:
sum of windings and 2Q(R) = flux of n / 2 pi.  Run from manuscript/figures/; writes fig2_pairs.png."""
import os, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "..", "..", "src")); sys.path.insert(0, here)
import numpy as np
from _style import plt, WIDTH, BLUE, ORANGE, AQUA, GREY, letter
from s1_skyrmion_vortices import skyrmion, relax, vorticity, plaquette_flux, proj

L, r, R = 80, -0.3, 10.0; e0 = np.sqrt(-r/2)

def relax_from(e, n, steps, dt=0.1, K=1.0, u=1.0):
    for _ in range(steps):
        lap = np.zeros_like(e); cnt = np.zeros(e.shape[:2] + (1,))
        lap[1:] += e[:-1]; cnt[1:] += 1; lap[:-1] += e[1:]; cnt[:-1] += 1
        lap[:, 1:] += e[:, :-1]; cnt[:, 1:] += 1; lap[:, :-1] += e[:, 1:]; cnt[:, :-1] += 1
        e2 = np.einsum("...i,...i", e, e)[..., None]
        e = proj(e + dt*(K*(lap - cnt*e) - 2*r*e - 4*u*e2*e), n)
    return e

def make():
    cases = []
    for Q in (1, 2):
        n, X, Y = skyrmion(L, R, Q); e = relax(n, r, steps=12000); cases.append((n, e, X, Y))
    nA, eA, X, Y = cases[0]
    w = np.rint(vorticity(eA, nA)[0]); pos = [(X[a, b] + .5, Y[a, b] + .5) for a, b in zip(*np.nonzero(w))]
    nB = np.zeros_like(nA); nB[..., 2] = 1; (x1, y1), (x2, y2) = pos[0], pos[1]
    th = np.arctan2(Y - y1, X - x1) - np.arctan2(Y - y2, X - x2)
    amp = e0*np.tanh(np.hypot(X - x1, Y - y1)/1.5)*np.tanh(np.hypot(X - x2, Y - y2)/1.5)
    eB = relax_from(np.stack([amp*np.cos(th), amp*np.sin(th), 0*th], -1), nB, 150)
    cases.append((nB, eB, X, Y))

    fig = plt.figure(figsize=(WIDTH, 2.25))
    gs = fig.add_gridspec(1, 6, width_ratios=[1, 1, 1, 0.05, 0.5, 1.3], wspace=0.14, left=0.03, right=0.99, bottom=0.17, top=0.86)
    titles = ["$Q = 1$: two zeros", "$Q = 2$: four zeros", "uniform $\\mathbf{n}$: neutral pair"]
    half = 26; s = 4
    for k, (n, e, X, Y) in enumerate(cases):
        ax = fig.add_subplot(gs[k]); m = np.linalg.norm(e, axis=-1)/e0
        im = ax.imshow(m, origin="lower", cmap="Greys_r", vmin=0, vmax=1.05, extent=[X.min(), X.max(), Y.min(), Y.max()])
        sl = (slice(None, None, s), slice(None, None, s))
        ax.quiver(X[sl], Y[sl], e[sl][..., 0], e[sl][..., 1], color=BLUE, scale=e0*26, width=0.006, headwidth=4)
        if k < 2: ax.contour(X, Y, n[..., 2], [0], colors=[ORANGE], linewidths=1.0, linestyles="--")
        wi = np.rint(vorticity(e, n)[0])
        for a, b in zip(*np.nonzero(wi)):
            neg = wi[a, b] < 0
            ax.plot(X[a, b] + .5, Y[a, b] + .5, "s" if neg else "o", ms=6, mfc="white", mec="k", mew=1.0)
            if k == 2: ax.text(X[a, b] + .5, Y[a, b] + (-5.5 if neg else 5.5), "$w = -1$" if neg else "$w = +1$", fontsize=7, ha="center", va="center",
                               bbox=dict(fc="white", ec="none", pad=0.8))
        ax.set_xlim(-half, half); ax.set_ylim(-half, half); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(0.6)
        ax.set_title(titles[k], fontsize=8, x=0.08); letter(ax, "abc"[k], dx=-0.01, dy=1.03)
        tot = int(wi.sum()); Qn = plaquette_flux(n).sum()/(4*np.pi)
        ax.text(0.03, 0.03, f"$\\Sigma w = {tot:+d}$, $Q[\\mathbf{{n}}] = {Qn:+.0f}$".replace("+0$", "0$"), transform=ax.transAxes, fontsize=7,
                color="k", bbox=dict(fc="white", ec="none", pad=1.2))
        if k == 0:
            ax.plot([-23, -13], [21.5, 21.5], color="white", lw=2); ax.text(-18, 17.5, "10", color="white", fontsize=7, ha="center")
    cax = fig.add_subplot(gs[3]); cb = fig.colorbar(im, cax=cax, ticks=[0, 0.5, 1]); cb.set_label("$|\\mathbf{e}|/e_0$", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    ax = fig.add_subplot(gs[5]); letter(ax, "d", dx=-0.28, dy=1.03)
    for (n, e, X, Y), lab, col, mk in ((cases[0], "skyrmion", BLUE, "o"), (cases[2], "neutral pair", ORANGE, "s")):
        wi = np.rint(vorticity(e, n)[0]); fl = plaquette_flux(n); xc = X[:-1, :-1] + .5; yc = Y[:-1, :-1] + .5; rr = np.hypot(xc, yc)
        Rs = np.arange(1, 37); Sw = np.array([wi[rr < q].sum() for q in Rs]); F = np.array([fl[rr < q].sum()/(2*np.pi) for q in Rs])
        ax.step(Rs, Sw, where="mid", color=col, lw=1.4, label=f"$\\Sigma w$, {lab}")
        ax.plot(Rs, F, color=col, lw=1.0, ls="--", label=f"$2Q(R)$, {lab}")
    ax.set_xlabel("loop radius $R$"); ax.set_ylabel("count inside the loop"); ax.set_yticks([-2, -1, 0]); ax.set_ylim(-2.4, 0.5)
    ax.set_title("both totals agree far out", fontsize=8); ax.legend(fontsize=6.5, loc="center right", bbox_to_anchor=(1.0, 0.47), handlelength=1.6)
    ax.set_xlim(0, 48)
    out = os.path.join(here, "fig2_pairs.png"); fig.savefig(out); return fig, out

if __name__ == "__main__":
    make()

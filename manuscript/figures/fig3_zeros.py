"""Fig. 3: where the zeros sit and what they cost.  Effective theory, n fixed to a Belavin-Polyakov-like skyrmion of radius R,
canting field relaxed; xi_e = sqrt(kappa/|r|).  (a) n_z at the zeros against R/xi_e (Q = 1 at r = -0.3 and -0.08, Q = 2 at
r = -0.3; spin model with the A sublattice pinned, R = 11, g = 0.56 and g >= 0.65 where the zeros are lattice-pinned).
(b) canting energy above the uniform state, in units of 2 pi rho_e, against ln R; lines of slope Q.
(c) local form of the count: canting energy of rigid stadium-shaped textures (cap radius 10) is independent of length, that of
round textures grows as 2 pi ln R; x = radius of the circle of equal area.  Run from manuscript/figures/; writes fig3_zeros.png."""
import os, sys, glob, pickle, re
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from _style import plt, WIDTH, BLUE, ORANGE, AQUA, PURPLE, GREY, letter
DATA = os.path.join(here, "..", "..", "data")
SETS = [(0.3, 1, "o", BLUE, "$Q = 1$, $r = -0.3$"), (0.08, 1, "s", ORANGE, "$Q = 1$, $r = -0.08$"), (0.3, 2, "^", AQUA, "$Q = 2$")]


def load_runs():
    runs = {}
    for f in glob.glob(os.path.join(DATA, "p10_*.pkl")):
        b = os.path.basename(f); r = 0.3 if "_r" not in b else float(b.split("_r")[1].split("_")[0])
        for k, v in pickle.load(open(f, "rb")).items(): runs[(r,) + k] = v
    return runs


def make():
    runs = load_runs()
    fig, axs = plt.subplots(1, 3, figsize=(WIDTH, 2.35), gridspec_kw=dict(wspace=0.42, left=0.08, right=0.99, bottom=0.19, top=0.87))

    ax = axs[0]
    for r, Q, mk, c, lab in SETS:
        xi = 1/np.sqrt(r); pts = sorted((R/xi, v["nz"]) for (rr, q, R), v in runs.items() if rr == r and q == Q)
        ax.plot(*zip(*pts), mk + "-", color=c)
        xe, ye = pts[-1]
        if (r, Q) == (0.3, 1): ax.text(xe + 0.4, ye + 0.03, lab, fontsize=7, color=c, va="center")
        elif Q == 1: ax.text(4.3, -0.628, lab, fontsize=7, color=c, va="center")
        else: ax.text(xe + 0.4, ye, lab, fontsize=7, color=c, va="center")
    ax.axhline(-0.5, color=BLUE, ls=":", lw=1); ax.axhline(-0.25, color=AQUA, ls=":", lw=1)
    ax.text(0.5, -0.475, "$-1/2$", fontsize=7, color=GREY); ax.text(0.5, -0.225, "$-1/4$", fontsize=7, color=GREY)
    xi56 = np.sqrt(0.56/(2*(2*0.56 - 1))); ax.plot(11/xi56, -0.54, "D", color=PURPLE, ms=5)
    ax.text(11/xi56 + 0.5, -0.555, "spin, $g = 0.56$", fontsize=7, color=PURPLE, ha="left", va="center")
    xs = [11/np.sqrt(g/(2*(2*g - 1))) for g in (0.65, 0.8)]
    ax.plot(xs, [-0.20, -0.20], "D", mfc="white", mec=PURPLE, ms=5); ax.text(np.mean(xs), -0.165, "spin, pinned", fontsize=7, color=PURPLE, ha="center")
    ax.set_xlabel("$R/\\xi_e$"); ax.set_ylabel("$n_z$ at the zeros"); ax.set_ylim(-0.66, -0.12); ax.set_xlim(0, 16)
    ax.set_title("zeros sit at $n_z = -1/2Q$", fontsize=9); letter(ax, "a", dx=-0.3)

    ax = axs[1]
    for r, Q, mk, c, lab in SETS:
        rho = r/2; pts = sorted((np.log(R), v["dE"]/(2*np.pi*rho)) for (rr, q, R), v in runs.items() if rr == r and q == Q)
        x, y = map(np.array, zip(*pts)); ax.plot(x, y, mk, color=c, ms=5)
        xx = np.array([x.min() - 0.1, x.max() + 0.1]); ax.plot(xx, y.mean() + Q*(xx - x.mean()), "-", color=c, lw=0.9)
        ax.text(xx[1] + 0.04, y.mean() + Q*(xx[1] - x.mean()), lab, fontsize=7, color=c, ha="left", va="center")
        print(f"Q={Q} r={-r}: fitted slope {np.polyfit(x, y, 1)[0]:.3f} (prediction {Q})")
    ax.set_xlabel("$\\ln R$"); ax.set_ylabel("$\\Delta E_e/2\\pi\\rho_e$"); ax.set_title("energy grows as $2\\pi Q\\rho_e \\ln R$", fontsize=9)
    ax.text(0.97, 0.05, "lines: slope $Q$", transform=ax.transAxes, fontsize=7, color=GREY, ha="right", va="bottom"); ax.margins(0.06)
    ax.set_xlim(1.6, 4.0); ax.set_xticks([2.0, 2.5, 3.0])
    letter(ax, "b", dx=-0.3)

    ax = axs[2]
    rows = [re.search(r"(round|strip) a=\s*(\d+) w=\s*(\d+).*E_e/rho_e=\s*([\d.]+)", l) for l in open(os.path.join(DATA, "n8_strip_canting_energy.log"))]
    rows = [(m.group(1), int(m.group(2)), int(m.group(3)), float(m.group(4))) for m in rows if m]
    for kind, c, mk, lab in (("round", BLUE, "o", "round"), ("strip", ORANGE, "s", "stadium, cap radius 10")):
        pts = sorted((np.sqrt(w*w + 4*a*w/np.pi), E) for k, a, w, E in rows if k == kind)
        ax.plot(*zip(*pts), mk + "-", color=c)
        ax.text(pts[-1][0]*1.04, pts[-1][1] + (0.0 if kind == "round" else -0.45), lab, fontsize=7, color=c, va="center",
                ha="right" if kind == "strip" else "left")
    ax.set_xscale("log"); ax.set_xticks([10, 15, 20, 30]); ax.set_xticklabels(["10", "15", "20", "30"]); ax.minorticks_off()
    ax.set_xlabel("equal-area radius"); ax.set_ylabel("$E_e/\\rho_e$"); ax.set_title("a long strip costs no more", fontsize=9)
    ax.set_ylim(10.5, 17.0); ax.set_xlim(9, 40); letter(ax, "c", dx=-0.3)

    out = os.path.join(here, "fig3_zeros.png"); fig.savefig(out); return fig, out


if __name__ == "__main__":
    make()

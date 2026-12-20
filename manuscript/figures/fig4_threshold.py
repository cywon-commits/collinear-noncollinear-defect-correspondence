"""Fig. 4: when the correspondence can be undone.  (a) growth rate of the axis tilt (times R^2) of a vortex about n against
lambda = rho_e/rho_n, frame model, free core and fixed rim, R = 12, 24, 40 (negative: stable).  (b) threshold beyond lambda = 1
against ln R: frame model (points), spin model (bars: (rho_3 - rho_1)/rho_2 between the last stable and first unstable g), and
[pi/2 ln(R/a)]^2 with a fitted to the frame model.  (c) energy of the kink that flips n on a ring and changes Q by 1, on a lattice
disk of radius 160 (kink at r0 = 12): symmetric top against lambda in units of rho_n; three-coupling model (asymmetric top) against
lambda_eff = 2 rho_3/rho_2 in units of rho_2; lines 4 pi sqrt(1 - lambda) (dashed: infinite plane, solid: truncated to the disk).
Run from manuscript/figures/; writes fig4_threshold.png."""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
for p in ("src", "scripts"): sys.path.insert(0, os.path.join(here, "..", "..", p))
sys.path.insert(0, here)
import numpy as np
from _style import plt, WIDTH, BLUE, ORANGE, AQUA, PURPLE, GREY, letter
from s6_aniso import energy
from p8_kink_energy import frame
from s7_three_coupling import Lattice

GROWTH = {12: ([0.5, 0.9, 1.0, 1.02, 1.05, 1.1, 1.15, 1.2, 1.3], [-7.3000, -7.2969, -7.2946, -7.0573, -5.9838, -4.1035, -1.9237, 0.8011, 8.3704]),
          24: ([0.5, 0.9, 1.0, 1.02, 1.05, 1.1, 1.15, 1.2], [-6.4178, -6.4210, -6.4167, -5.9788, -4.6973, -2.0475, 2.1914, 9.1666]),
          40: ([1.0, 1.02, 1.05, 1.06, 1.1, 1.12, 1.15], [-6.1383, -5.6392, -4.0662, -3.4931, -0.1288, 2.4998, 8.4260])}   # figures/fig6.py
SPIN = [(11.6, 1.15, 1.20), (23.7, 1.10, 1.15)]          # disk radius, last stable g, first unstable g (draft Sec. IV)


def depth(g):
    r1, r2, r3 = Lattice(6, g).stiffness(); return (r3 - r1)/r2


def make():
    fig, axs = plt.subplots(1, 3, figsize=(WIDTH, 2.35), gridspec_kw=dict(wspace=0.42, left=0.08, right=0.99, bottom=0.19, top=0.87))
    cols = {12: BLUE, 24: ORANGE, 40: AQUA}; mks = {12: "o", 24: "s", 40: "^"}
    ax = axs[0]; lc = {}
    for R, (l, g) in GROWTH.items():
        l, g = np.array(l), np.array(g); ax.plot(l, g, mks[R] + "-", color=cols[R], ms=3.5, label=f"$R = {R}$")
        i = np.nonzero(g > 0)[0][0]; lc[R] = l[i-1] - g[i-1]*(l[i] - l[i-1])/(g[i] - g[i-1])
    ax.axhline(0, color=GREY, lw=0.7); ax.axvline(1, color=GREY, lw=0.7, ls=":")
    ax.legend(fontsize=7, loc="lower right", handlelength=1.4); ax.margins(y=0.06)
    ax.set_xlim(0.85, 1.42); ax.set_xlabel("$\\lambda = \\rho_e/\\rho_n$"); ax.set_ylabel("tilt growth rate $\\times R^2$")
    ax.set_title("the vortex survives past $\\lambda = 1$", fontsize=9); letter(ax, "a", dx=-0.3)
    ax.text(0.87, 3.0, "unstable", fontsize=7, color=GREY); ax.text(0.87, -3.3, "stable", fontsize=7, color=GREY)

    ax = axs[1]
    Rs = np.array(sorted(lc)); x = np.log(Rs - 1.5); y = np.array([lc[R] - 1 for R in Rs])
    c = (np.pi/(2*np.sqrt(y)) - x).mean(); a = np.exp(-c)
    xx = np.linspace(2.0, 4.0, 100); ax.plot(xx, (np.pi/(2*(xx + c)))**2, color=GREY, lw=1, label=f"$[\\pi/2\\ln(R_f/a)]^2$, $a = {a:.2f}$")
    ax.plot(x, y, "o", color=BLUE, ms=5, label="frame model, $\\lambda_c - 1$")
    for k, (R, g0, g1) in enumerate(SPIN):
        d0, d1 = depth(g0), depth(g1); xs = np.log(R - 1.5)
        ax.plot([xs, xs], [d0, d1], "-", color=PURPLE, lw=2.2, solid_capstyle="butt", label="spin model, $(\\rho_3 - \\rho_1)/\\rho_2$" if k == 0 else None)
        print(f"spin R={R}: depth {d0:.3f}-{d1:.3f}, theory {(np.pi/(2*(xs + c)))**2:.3f}")
    print("frame lambda_c:", {R: round(v, 3) for R, v in lc.items()}, "a =", round(a, 3))
    ax.set_xlabel("$\\ln R_f$ (free-disk radius)"); ax.set_ylabel("threshold depth"); ax.set_ylim(0, 0.37); ax.set_xlim(1.95, 4.1)
    ax.set_title("window closes as $1/\\ln^2 R_f$", fontsize=9); ax.legend(fontsize=7, loc="upper right", handlelength=1.4, borderaxespad=0.1)
    letter(ax, "b", dx=-0.3)

    ax = axs[2]
    L = 322; Rd = (L - 1)/2 - 0.5; r0 = 12
    f0, ins = frame(L, lambda r: 0*r)
    lams = np.array([0.0, 0.25, 0.5, 0.75, 0.9]); Es = []
    for lam in lams:
        k = np.sqrt(1 - lam); f1, _ = frame(L, lambda r: 2*np.arctan((r0/r)**k))
        cc = np.array([lam/2, lam/2, 1 - lam/2]); Es.append(energy(f1, ins, cc) - energy(f0, ins, cc))
    gs = (0.55, 0.6, 0.7, 0.85, 0.95); la, Ea = [], []
    for g in gs:
        r1, r2, r3 = Lattice(6, g).stiffness(); cc = np.array([(r2 + r3 - r1)/2, (r1 + r3 - r2)/2, (r1 + r2 - r3)/2])
        k = np.sqrt((r1 - r3)/r2); f1, _ = frame(L, lambda r: 2*np.arctan((r0/r)**k))
        la.append(2*r3/r2); Ea.append((energy(f1, ins, cc) - energy(f0, ins, cc))/r2)
    ll = np.linspace(0, 1, 200); kk = np.sqrt(1 - ll)
    ax.plot(ll, 4*np.pi*kk, "--", color=GREY, lw=0.9, label="$4\\pi\\sqrt{1-\\lambda}$")
    trunc = lambda lam: 4*np.pi*np.sqrt(1 - lam)*0.5*(np.tanh(np.sqrt(1 - lam)*np.log(Rd/r0)) + np.tanh(np.sqrt(1 - lam)*np.log(r0/0.5)))
    ax.plot(ll, trunc(ll), "-", color=GREY, lw=0.9, label="truncated to the disk")
    ax.plot(lams, Es, "o", color=BLUE, ms=5, label="symmetric top")
    ax.plot(la, Ea, "D", color=PURPLE, ms=4.5, label="three-coupling model")
    for lam, E in zip(lams, Es): print(f"sym lambda={lam}: lattice {E:.3f}, truncated {trunc(lam):.3f} ({(E/trunc(lam) - 1)*100:+.1f} %)")
    for g, lam, E in zip(gs, la, Ea): print(f"asym g={g}: lambda_eff={lam:.3f}, lattice {E:.3f}, truncated {trunc(lam):.3f} ({(E/trunc(lam) - 1)*100:+.1f} %)")
    ax.set_xlabel("$\\lambda$ (asymmetric: $2\\rho_3/\\rho_2$)"); ax.set_ylabel("kink energy / stiffness")
    ax.set_title("barrier to change $Q$ by one", fontsize=9); ax.legend(fontsize=7, loc="lower left", handlelength=1.4); ax.set_xlim(-0.03, 1.03)
    letter(ax, "c", dx=-0.3)
    out = os.path.join(here, "fig4_threshold.png"); fig.savefig(out); return fig, out


if __name__ == "__main__":
    make()

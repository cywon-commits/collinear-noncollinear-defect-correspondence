"""Fig. 5: lifetime of the skyrmion under growing canting order.  (a) radius against rho_e/(D R0) for DMI + anisotropy
stabilisation, D/D_c = 0.67, 0.76, 0.89, 0.95 (sets A, B, C, M; n and canting field both relaxed; x: collapsed).
(b) collapse coefficient rho_e,c/(D R0): sweep (bars: last surviving to first collapsed value; C from the ramp-rate fit) against
max P/lambda with the restoring pressure P(R) measured at fixed area and the canting load lambda(R) measured with n relaxed
(filled) or the Belavin-Polyakov load 2 pi phi(R/xi_e) (open).  (c) three-coupling spin model with the stabiliser on n:
radius against lambda/lambda_c (lambda = rho_e/rho_1, lambda_c from the continuum rule); collapse where the barrier of the
zeros is negligible (g ~ 0.55), none where the zeros are lattice-pinned (lambda_c at g ~ 0.66).
Run from manuscript/figures/; writes fig5_lifetime.png."""
import os, sys, re, pickle
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from _style import plt, WIDTH, BLUE, ORANGE, AQUA, PURPLE, GREY, letter
DATA = os.path.join(here, "..", "..", "data")
pat = re.compile(r"rho_e=([\d.]+)\s+R=\s*([\d.]+)\s+Q=([-+\d.]+)")
SETS = [("A", 0.03, 0.0025, 11.6, ["n3_sweep_up.pkl", "n3_sweep_up_A2.pkl"], BLUE, "o", (0.13, 0.15), 0.139),
        ("B", 0.034, 0.0025, 16.7, ["n3_sweep_up_B.pkl"], ORANGE, "s", (0.21, 0.22), None),
        ("C", 0.04, 0.0025, 32.3, ["sw_C.log:0.3", "sw_Cok.log"], AQUA, "^", (0.436, 0.448), 0.445),
        ("M", 0.0855, 0.01, 24.6, ["sw_M.log"], PURPLE, "D", (0.70, 0.75), 0.713)]


def load(files):
    rows = []
    for f in files:
        lim = None
        if ":" in f: f, lim = f.split(":"); lim = float(lim)
        if f.endswith(".pkl"): rows += [list(r[:3]) for r in pickle.load(open(os.path.join(DATA, f), "rb"))]; continue
        for l in open(os.path.join(DATA, f)):
            m = pat.search(l)
            if m and (lim is None or float(m.group(1)) <= lim): rows.append([float(v) for v in m.groups()])
    a = np.array(rows); a = a[np.argsort(a[:, 0])]; _, i = np.unique(a[:, 0], return_index=True); return a[i]


def bp_rule(name):
    """max over R of P/(2 pi phi): P from the fixed-area scan (smooth dM/dR), phi from rigid Belavin-Polyakov textures."""
    d = pickle.load(open(os.path.join(DATA, f"n9_{name}.pkl"), "rb")); a = d["rows"]; R, M, H = a[:, 2], a[:, 1], a[:, 4]
    P = R*H*np.polyval(np.polyder(np.polyfit(R, M, 3)), R)
    Pf = pickle.load(open(os.path.join(DATA, "n3_pinned_F.pkl"), "rb")); Rf = Pf[:, 0]; phif = Rf*np.gradient(Pf[:, 1], Rf)/(2*np.pi)
    ratio = P/(2*np.pi*np.interp(R, Rf, phif, right=1.0)); ok = R < R.max() - 0.5
    return ratio[ok].max()


def spin(log):
    rows = [re.search(r"lambda=rho_e/rho_1=([\d.]+)\s+R=\s*([\d.]+)", l) for l in open(os.path.join(DATA, log))]
    return np.array([[float(m.group(1)), float(m.group(2))] for m in rows if m])


def make():
    fig, axs = plt.subplots(1, 3, figsize=(WIDTH, 2.4), gridspec_kw=dict(wspace=0.42, left=0.08, right=0.99, bottom=0.19, top=0.87))
    ax = axs[0]
    for name, D, Ku, R0, files, c, mk, _, _ in SETS:
        a = load(files); Dc = 4/np.pi*np.sqrt(Ku/2); ok = a[:, 1] > 0
        ax.plot(a[ok, 0]/(D*R0), a[ok, 1]/R0, mk + "-", color=c, ms=3.5, label=f"{name}: $D/D_c = {D/Dc:.2f}$")
        if (~ok).any(): ax.plot(a[~ok, 0][0]/(D*R0), 0, "x", ms=6, mew=1.6, color=c)
    ax.set_xlabel("$\\rho_e/DR_0$"); ax.set_ylabel("$R/R_0$"); ax.set_ylim(-0.05, 1.08); ax.set_xlim(-0.02, 0.88); ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8])
    ax.legend(fontsize=7, loc="upper right", handlelength=1.4, borderaxespad=0.1); ax.text(0.86, 0.1, "×: collapsed", fontsize=7, color=GREY, ha="right", va="center")
    ax.set_title("collapse near $\\rho_e \\approx 0.37\\,DR_0$", fontsize=9); letter(ax, "a", dx=-0.3)

    ax = axs[1]; lo, hi = 0.18, 0.5
    ax.plot([lo, hi], [lo, hi], color=GREY, lw=0.8)
    for name, D, Ku, R0, files, c, mk, (m0, m1), pred in SETS:
        s = D*R0; ym, ye = (m0 + m1)/2/s, (m1 - m0)/2/s
        if pred is None: p, pe = 0.22/s, 0.01/s                     # B: load equals 2 pi within 2-13 %, rule with BP phi
        else: p, pe = pred/s, 0
        ax.errorbar(p, ym, yerr=ye, xerr=pe if pe else None, fmt=mk, color=c, ms=5, capsize=0, lw=1.2)
        b = bp_rule(name)/s; ax.errorbar(b, ym, yerr=ye, fmt=mk, mfc="white", mec=c, color=c, ms=5, capsize=0, lw=0.8)
        dx, ha = (-0.014, "right") if name == "M" else (0.012, "left")
        ax.text(p + dx, ym, name, fontsize=7, color=c, va="center", ha=ha)
        print(f"{name}: measured {ym:.3f} +- {ye:.3f}; measured-load rule {p:.3f}; BP rule {b:.3f}")
    ax.plot([], [], "o", color="k", ms=5, label="measured load"); ax.plot([], [], "o", mfc="white", mec="k", ms=5, label="BP load $2\\pi\\phi$")
    ax.legend(fontsize=7, loc="upper left", handlelength=1.0, borderaxespad=0.1)
    ax.set_xlim(lo, hi); ax.set_ylim(0.28, 0.46); ax.set_xlabel("predicted $\\rho_{e,c}/DR_0$"); ax.set_ylabel("sweep $\\rho_{e,c}/DR_0$")
    ax.set_title("pressure balance predicts it", fontsize=9); letter(ax, "b", dx=-0.3)

    ax = axs[2]
    for log, lc, c, mk, lab in (("q1_S3.log", 0.059, BLUE, "o", "$\\lambda_c$ at $g \\approx 0.55$"), ("q1_S1.log", 0.25, ORANGE, "s", "$\\lambda_c$ at $g \\approx 0.66$")):
        a = spin(log); R0 = a[a[:, 0] == 0][-1, 1]; ok = a[:, 1] > 0
        ax.plot(a[ok, 0]/lc, a[ok, 1]/R0, mk + "-", color=c, ms=3.5, label=lab)
        if (~ok).any(): ax.plot(a[~ok, 0][0]/lc, 0, "x", ms=6, mew=1.6, color=c)
    ax.axvline(1, color=GREY, lw=0.7, ls=":"); ax.text(1.05, 1.0, "continuum\ncollapse", fontsize=7, color=GREY, va="top")
    ax.text(2.05, 0.6, "zeros\nlattice-pinned", fontsize=7, color=ORANGE, ha="right", va="top")
    ax.set_xlabel("$\\lambda/\\lambda_c$"); ax.set_ylabel("$R/R_0$"); ax.set_ylim(-0.05, 1.08); ax.set_xlim(-0.05, 2.2)
    ax.legend(fontsize=7, loc="lower left", handlelength=1.4, borderaxespad=0.1)
    ax.set_title("spin model: pinning blocks it", fontsize=9); letter(ax, "c", dx=-0.3)
    out = os.path.join(here, "fig5_lifetime.png"); fig.savefig(out); return fig, out


if __name__ == "__main__":
    make()

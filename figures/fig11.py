"""Fig. 11: thermal activation of the core-n flip of a 2 pi vortex about n (frame model, rho_n = 1, disk radius 20).
(a) ln P(core n_z < 0) vs 1/T for three lambda, with linear fits.  (b) activation energy vs lambda: Langevin (points),
sine-Gordon boundary-value problem on the disk (band r_c = 1 to 1.5), size-independent kink 4 pi sqrt(1 - lambda) (dashed).
Run from figures/ after scripts/v1_langevin_barrier.py run (data in data/langevin/)."""
import os, sys; sys.path.insert(0, "../scripts")
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from v1_langevin_barrier import CASES, e_min
C = {0.8: "#257de0", 0.9: "#f47230", 0.95: "#00b894"}
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0)); Ea = {}
for lam, Ts in CASES.items():
    P = np.array([np.mean(np.fromfile(f"../data/langevin/lw_{lam}_{T}.bin") < 0) for T in Ts]); x = 1/np.array(Ts)
    a, b = np.polyfit(x, np.log(P), 1); Ea[lam] = -a
    ax[0].plot(x, np.log(P), "o", ms=6, color=C[lam], label=f"$\\lambda$ = {lam}"); xx = np.linspace(x.min()*0.95, x.max()*1.05, 10); ax[0].plot(xx, a*xx + b, "-", lw=1.5, color=C[lam])
ax[0].set_xlabel("$1/T$"); ax[0].set_ylabel(r"$\ln P(n_z^{\rm core}<0)$"); ax[0].legend(fontsize=7, frameon=False); ax[0].set_title("(a) Arrhenius", fontsize=9, loc="left")
lg = np.linspace(0.7, 0.99, 30)
lo = np.array([e_min(l, 1.0) for l in lg]); hi = np.array([e_min(l, 1.5) for l in lg])
ax[1].fill_between(lg, lo, hi, color="#257de0", alpha=0.25, lw=0, label="boundary value on the disk ($r_c$ = 1–1.5)")
ax[1].plot(lg, 4*np.pi*np.sqrt(1 - lg), "--", color="0.4", lw=1.2, label=r"kink $4\pi\sqrt{1-\lambda}$")
ax[1].plot(list(Ea), list(Ea.values()), "o", ms=7, color="#1a1a1a", label="Langevin")
ax[1].set_xlabel(r"$\lambda=\rho_e/\rho_n$"); ax[1].set_ylabel("activation energy ($\\rho_n$)"); ax[1].set_ylim(0, 7); ax[1].legend(fontsize=7, frameon=False, loc="upper right")
ax[1].set_title("(b) activation energy", fontsize=9, loc="left")
for a_ in ax: a_.spines[["top", "right"]].set_visible(False); a_.tick_params(labelsize=8)
fig.tight_layout(); fig.savefig("fig11_langevin_activation.png", dpi=200)

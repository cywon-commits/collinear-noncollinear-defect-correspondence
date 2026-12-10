"""Fig. 9: collapse of a DMI + anisotropy stabilised skyrmion as the canting stiffness rho_e grows (rho_n = 1).
(a) radius vs rho_e/(D R0) (R0 = radius at rho_e = 0 of each calculation): relaxed (n and canting field both free) and collective-coordinate prediction.
(b) radial derivative of the canting energy on a rigid texture, R F'(R)/2pi (1 = logarithmic law).  Run from figures/."""
import pickle, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = "../data/"; C = {"A": "#257de0", "B": "#f47230"}
sets = {"A": (0.03, 11.62, ["n3_sweep_up.pkl", "n3_sweep_up_A2.pkl"], "n3_collective_0.03.pkl"),
        "B": (0.034, 16.74, ["n3_sweep_up_B.pkl"], "n3_collective_0.034.pkl")}
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
for k, (D, R0, sw, cc) in sets.items():
    S = np.concatenate([pickle.load(open(d + f, "rb")) for f in sw]); S = S[np.argsort(S[:, 0])]; S = S[np.r_[True, np.diff(S[:, 0]) > 0]]
    lab = f"$D={D}$, $R_0={R0:.1f}$"
    ax[0].plot(S[:, 0]/(D*R0), S[:, 1]/R0, "o", ms=5, color=C[k], label=lab + " (relaxed)")
    B = pickle.load(open(d + cc, "rb"))["branch"]; R0a = B[0, 1]; ok = B[:, 1] > 0
    ax[0].plot(B[ok, 0]/(D*R0a), B[ok, 1]/R0a, "-", lw=2, color=C[k], label="collective coordinate")
ax[0].axvline(0.5, color="0.5", lw=1, ls=":"); ax[0].text(0.505, 0.9, "harmonic rule\n$\\rho_e=DR_0/2$", fontsize=7, color="0.35", va="top")
ax[0].set_xlabel(r"$\rho_e/(D R_0)$"); ax[0].set_ylabel(r"$R/R_0$"); ax[0].set_ylim(-0.03, 1.05); ax[0].set_xlim(0, 0.6)
ax[0].legend(fontsize=6.5, frameon=False, loc="center left", bbox_to_anchor=(0.0, 0.32)); ax[0].set_title("(a) skyrmion radius", fontsize=9, loc="left")
P = pickle.load(open(d + "n3_pinned_F.pkl", "rb")); R, F = P[:, 0], P[:, 1]; xi = np.sqrt(1.0/0.06)
ax[1].plot(R/xi, R*np.gradient(F, R)/(2*np.pi), "o-", ms=5, lw=2, color="#257de0")
ax[1].axhline(1, color="0.5", lw=1, ls=":"); ax[1].text(3.9, 1.06, "$2\\pi\\ln R$ law", fontsize=7, color="0.35", ha="right")
ax[1].set_xlabel(r"$R/\xi_e$"); ax[1].set_ylabel(r"$R\,F'(R)/2\pi$"); ax[1].set_ylim(0, 1.2)
ax[1].set_title("(b) shrink pressure per unit $\\rho_e$", fontsize=9, loc="left")
for a in ax: a.spines[["top", "right"]].set_visible(False); a.tick_params(labelsize=8)
fig.tight_layout(); fig.savefig("fig9_dmi_collapse.png", dpi=200)

"""Fig. 14 (supplement): the collapse rule with measured ingredients.  (a) restoring pressure P(R) = -R dE_stab/dR of the bare
DMI + anisotropy skyrmion at fixed size (area constraint, scripts/n9_restoring_pressure.py), in units of the collective-coordinate
maximum pi D R0.  (b) canting load per unit rho_e at fixed size, lam(R) = load/rho_e, in units of the BP value 2 pi
(scripts/n10_canting_load.py; filled: n and e relaxed together at rho_e near the collapse value; open: n frozen at the bare profile).
The collapse point is rho_e,c = max P/lam.  Run from figures/."""
import pickle, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sets = [("A", "#257de0"), ("B", "#f47230"), ("C", "#00b894"), ("M", "#8e5cd9")]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0))
for nm, col in sets:
    d = pickle.load(open(f"../data/n9_{nm}.pkl", "rb")); a = d["rows"]; R, M, H = a[:, 2], a[:, 1], a[:, 4]
    P = R*H*np.polyval(np.polyder(np.polyfit(R, M, 3)), R); D, Ku, R0 = d["D"], d["Ku"], d["R0"]
    axs[0].plot(R/R0, P/(np.pi*D*R0), "o-", ms=3, lw=1.4, color=col, label=f"{nm}: $R_0/\\ell$ = {R0*np.sqrt(Ku):.1f}")
    try:
        e = pickle.load(open(f"../data/n10_{nm}.pkl", "rb")); o = e["out"]
        axs[1].plot(o[:, 0]/R0, o[:, 4]/(2*np.pi), "o-", ms=3.5, lw=1.4, color=col, label=f"{nm}: $\\rho_e$ = {o[0, 2]:g}")
        axs[1].plot(o[:, 0]/R0, e["lam_rigid"]/(2*np.pi), "o--", ms=3.5, lw=1, color=col, mfc="white")
    except FileNotFoundError:
        ld = d["load"]; i = [int(np.argmin(abs(R - r))) for r in ld[:, 1]]; g_raw = np.gradient(M, R)[i]; g_sm = np.polyval(np.polyder(np.polyfit(R, M, 3)), R)[i]
        axs[1].plot(ld[:, 1]/R0, ld[:, 3]*g_sm/g_raw/(2*np.pi*ld[:, 0]), "s-", ms=4, lw=1.4, color=col, label=f"{nm}: $\\rho_e$ = {ld[0, 0]:g} (3 sizes)")
axs[0].axhline(1, color="0.6", lw=0.8, ls=":"); axs[0].set_ylim(-0.1, 1.1); axs[0].set_xlim(0, 1.2)
axs[0].set_xlabel("$R/R_0$"); axs[0].set_ylabel("$P/(\\pi D R_0)$"); axs[0].set_title("(a) restoring pressure, canting off", fontsize=9, loc="left")
axs[0].text(0.6, 1.02, "parabolic ansatz: max = 1 at $R_0/2$", fontsize=6.5, color="0.4", ha="center", va="bottom")
axs[0].legend(fontsize=6.5, frameon=False, loc="lower left")
axs[1].axhline(1, color="0.6", lw=0.8, ls=":"); axs[1].set_ylim(0, 1.25); axs[1].set_xlim(0, 1.2)
axs[1].set_xlabel("$R/R_0$"); axs[1].set_ylabel("$\\lambda(R)/2\\pi$"); axs[1].set_title("(b) canting load per unit $\\rho_e$", fontsize=9, loc="left")
axs[1].text(1.18, 0.04, "filled: n relaxed   open: n frozen", fontsize=6.5, color="0.4", ha="right")
axs[1].legend(fontsize=6.5, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 0.08))
for ax in axs:
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=7.5)
fig.tight_layout(); fig.savefig("fig14_pressure_and_load.png", dpi=200)

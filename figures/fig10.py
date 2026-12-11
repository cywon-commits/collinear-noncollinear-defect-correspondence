"""Fig. 10: DMI acting also on the canting field, D_m = +D, 0, -D (calculation A: D = 0.03, K_u = 0.0025, R0 = 11.6).
(a) shrink pressure per unit rho_e on a rigid texture, R F'(R)/2pi.  (b) radius vs rho_e/(D R0) with n and canting field free.
Run from figures/ after n3_dmi_collapse.py (pinned and sweep with DMR = +1, -1)."""
import pickle, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = "../data/"; D, R0, xi = 0.03, 11.62, np.sqrt(1/0.06)
cases = [("$D_m=+D$", "_Dm1", ["n3_sweep_up_Dm1.pkl"], "#257de0"), ("$D_m=0$", "", ["n3_sweep_up.pkl", "n3_sweep_up_A2.pkl"], "#f47230"),
         ("$D_m=-D$", "_Dm-1", ["n3_sweep_up_Dm-1.pkl"], "#00b894")]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
for lab, tag, sw, c in cases:
    P = pickle.load(open(d + f"n3_pinned_F{tag}.pkl", "rb")); R, F = P[:, 0], P[:, 1]
    ax[0].plot(R/xi, R*np.gradient(F, R)/(2*np.pi), "o-", ms=4, lw=2, color=c, label=lab)
    S = np.concatenate([pickle.load(open(d + f, "rb")) for f in sw]); S = S[np.argsort(S[:, 0])]; S = S[np.r_[True, np.diff(S[:, 0]) > 0]]
    ok = S[:, 1] > 0; k = np.argmax(~ok) if (~ok).any() else len(S)                        # first collapsed point
    ax[1].plot(S[ok, 0]/(D*R0), S[ok, 1]/R0, "o-", ms=4, lw=1.5, color=c, label=lab)
    if k < len(S): ax[1].plot(S[k, 0]/(D*R0), 0, "x", ms=7, mew=2, color=c)
ax[0].axhline(1, color="0.5", lw=1, ls=":"); ax[0].set_xlabel(r"$R/\xi_e$"); ax[0].set_ylabel(r"$R\,F'(R)/2\pi$"); ax[0].set_ylim(0, 1.25)
ax[0].set_title("(a) shrink pressure per unit $\\rho_e$", fontsize=9, loc="left"); ax[0].legend(fontsize=7, frameon=False, loc="lower right")
ax[1].set_xlabel(r"$\rho_e/(D R_0)$"); ax[1].set_ylabel(r"$R/R_0$"); ax[1].set_ylim(-0.03, 1.05); ax[1].set_xlim(0, 0.5)
ax[1].text(0.47, 0.06, "× : collapsed", fontsize=7, color="0.35", ha="right"); ax[1].set_title("(b) skyrmion radius", fontsize=9, loc="left"); ax[1].legend(fontsize=7, frameon=False, loc="lower left")
for a in ax: a.spines[["top", "right"]].set_visible(False); a.tick_params(labelsize=8)
fig.tight_layout(); fig.savefig("fig10_dmi_on_canting.png", dpi=200)

"""Fig. 12: skyrmion radius vs canting stiffness rho_e (rho_n = 1) for four DMI + anisotropy parameter sets, labelled by D/D_c.
Small skyrmions (R0 < ell) collapse early; R0 > ell survive past the 120 deg point of the three-coupling model (lambda = 0.75).
Data parsed from the sweep logs in data/ (only time-step-stable points: see notes/remaining-items-2026-12-11.md section 7).
Run from figures/."""
import re, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
pat = re.compile(r"rho_e=([\d.]+)\s+R=\s*([\d.]+)\s+Q=([-+\d.]+)")
def load(files, lam_max=1.3):
    rows = []
    for f in files:
        if f.endswith(".pkl"):
            rows += [list(r[:3]) for r in __import__("pickle").load(open("../data/" + f, "rb"))]; continue
        for l in open("../data/" + f):
            m = pat.search(l)
            if m: rows.append([float(v) for v in m.groups()])
    a = np.array(rows); a = a[np.argsort(a[:, 0])]
    if lam_max is not None: a = a[a[:, 0] <= lam_max]
    _, i = np.unique(a[:, 0], return_index=True); return a[i]
sets = [("A", 0.03, 0.0025, 11.6, ["n3_sweep_up.pkl", "n3_sweep_up_A2.pkl"] , "#257de0"),
        ("B", 0.034, 0.0025, 16.7, ["n3_sweep_up_B.pkl"], "#f47230"),
        ("C", 0.04, 0.0025, 32.3, ["sw_C.log", "sw_C2.log"], "#00b894"),
        ("T2", 0.09, 0.01, 50.0, ["sw_T2.log"], "#8e5cd9")]
fig, ax = plt.subplots(figsize=(4.6, 3.2))
for name, D, Ku, R0, files, c in sets:
    files = [f for f in files if __import__("os").path.exists("../data/" + f)]
    if not files: continue
    a = load(files); Dc = 4/np.pi*np.sqrt(Ku); ok = a[:, 1] > 0
    ax.plot(a[ok, 0], a[ok, 1]/R0, "o-", ms=4, lw=1.5, color=c, label=f"{name}: $D/D_c$ = {D/Dc:.2f}, $R_0/\\ell$ = {R0*np.sqrt(Ku):.1f}")
    if (~ok).any(): ax.plot(a[~ok, 0][0], 0, "x", ms=8, mew=2, color=c)
b = load(["sw_Cs_part1.log", "sw_Cs.log"]); ok = b[:, 1] > 0      # set C along a coarse path (steps of 0.3)
ax.plot(b[ok, 0], b[ok, 1]/32.3, "s--", ms=4, lw=1, color="#00b894", mfc="white", label="C, coarse path ($\\Delta\\rho_e$ = 0.3)")
ax.plot(b[~ok, 0][0], 0, "x", ms=8, mew=2, color="#00b894")
ax.axvline(0.75, color="0.5", lw=1, ls=":"); ax.text(0.77, 1.0, "120° state\nof the model", fontsize=6.5, color="0.35", va="top")
ax.set_xlabel(r"$\rho_e/\rho_n$"); ax.set_ylabel(r"$R/R_0$"); ax.set_ylim(-0.03, 1.08); ax.set_xlim(0, 1.4)
ax.legend(fontsize=6.5, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 0.08)); ax.spines[["top", "right"]].set_visible(False)
ax.text(1.37, 0.03, "× : collapsed;  points up to $\\rho_e$ = 1.3 (stable time step)", fontsize=6.5, color="0.35", ha="right")
fig.tight_layout(); fig.savefig("fig12_collapse_vs_DDc.png", dpi=200)

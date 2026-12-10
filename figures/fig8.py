"""Fig. 8: is 'n pinned' controlled?  Effective theory with both fields free, skyrmion confined by its rim (R0 = 16, xi_e = 2).
(a) equilibrium radius vs lambda = rho_e/rho_n with the collective-coordinate prediction E(R) = k(R-R0)^2/2 + 2 pi rho_e ln R;
(b) n_z at the zeros and the deviation of n from a Belavin-Polyakov profile.  Run from data/ (reads n2_backreaction*.pkl)."""
import numpy as np, pickle, glob, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
rows = {}
for f in glob.glob("n2_backreaction*.pkl"):
    for k, v in pickle.load(open(f, "rb")).items():
        if "9.6" in f: rows["pinned9.6"] = v
        else: rows[k] = v
rho_e = 0.03; R0 = rows["pinned"][-1][2]
lam = lambda k: 0.0 if k == "pinned" else rho_e/float(k)
keys = sorted([k for k in rows if k != "pinned9.6"], key=lam)
stable = [(lam(k), rows[k][-1][2], rows[k][-1][5], rows[k][-1][6]) for k in keys if rows[k][-1][2] > 0 and abs(rows[k][-1][2]-rows[k][-3][2]) < 0.02]
creep = [(lam(k), rows[k][-1][2], rows[k][-1][5]) for k in keys if rows[k][-1][2] > 0 and abs(rows[k][-1][2]-rows[k][-3][2]) >= 0.02]
gone = [lam(k) for k in keys if rows[k][-1][2] == 0]
st = np.array(stable)
k1 = (2*np.pi*rho_e/st[1, 1])/(R0 - st[1, 1])*st[1, 0]/rho_e          # k/rho_n from the smallest nonzero lambda
fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
ax = axs[0]; ll = np.linspace(0, 0.25, 400); disc = R0**2 - 4*2*np.pi*ll/k1
ax.plot(ll[disc > 0], (R0 + np.sqrt(disc[disc > 0]))/2, "k-", lw=1, label="collective coordinate: k(R0−R)R = 2πρ_e")
lc = k1*R0**2/(8*np.pi); ax.axvline(lc, color="k", ls=":", lw=1); ax.text(lc+0.004, 15, f"fold λ_c = {lc:.3f}\n(R = R0/2)", fontsize=9)
ax.plot(st[:, 0], st[:, 1], "o", ms=8, label="stable (rim held, all else free)")
if creep: ax.plot([c[0] for c in creep], [c[1] for c in creep], "v", ms=8, mfc="none", label="still shrinking (9.6 at t = 4e4, 9.0 at t = 1e5)")
ax.plot(gone, np.zeros(len(gone)), "x", ms=9, color="r", label="collapsed (Q lost)")
ax.set_xlabel("λ = ρ_e/ρ_n"); ax.set_ylabel("skyrmion radius R"); ax.legend(fontsize=8, loc="center right"); ax.grid(alpha=.3)
ax.set_title("(a) the canting order shrinks the skyrmion", fontsize=11)
ax = axs[1]
ax.plot(st[:, 0], st[:, 2], "o-", ms=8, label="n_z at the zeros, n free")
ax.axhline(-0.5, color="k", ls="--", lw=1); ax.text(0.001, -0.492, "London limit −1/2", fontsize=9)
ax.set_xlabel("λ = ρ_e/ρ_n"); ax.set_ylabel("n_z at the zeros"); ax.set_ylim(-0.62, -0.45); ax.grid(alpha=.3)
a2 = ax.twinx(); a2.plot(st[:, 0], st[:, 3], "s--", color="C1", ms=7, label="rms(n_z − BP)"); a2.set_ylabel("deviation of n from BP", color="C1"); a2.set_ylim(0, 0.05)
ax.legend(fontsize=8, loc="lower left"); a2.legend(fontsize=8, loc="upper left")
ax.set_title("(b) the pinned-n results survive at small λ", fontsize=11)
plt.tight_layout(); plt.savefig("../figures/fig8_backreaction.png", dpi=120)
print("stable:", np.round(st, 4).tolist(), "creep:", creep, "collapsed at lambda:", gone, "k/rho_n:", round(k1, 5), "lambda_c:", round(lc, 4), "pinned at R=9.5: n_z", rows["pinned9.6"][-1][5])

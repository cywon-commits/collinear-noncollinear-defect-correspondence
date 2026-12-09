"""Fig. 7: analytic predictions vs small-system numerics (P9, P10, P8, junction twist).  Run from data/."""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "src")); sys.path.insert(0, os.path.join(here, "..", "scripts"))
import numpy as np, pickle, glob, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from s6_aniso import energy
from p8_kink_energy import frame
from y_junction_twist_profile import twist_profile, model, fit

runs = {}
for f in glob.glob("p10_*.pkl"):
    r = 0.3 if "_r" not in f else float(f.split("_r")[1].split("_")[0])
    for k, v in pickle.load(open(f, "rb")).items(): runs[(r,)+k] = v
fig, axs = plt.subplots(1, 4, figsize=(21, 4.8))
ax = axs[0]
for (r, Q, mk) in [(0.3, 1, "o"), (0.08, 1, "s"), (0.3, 2, "^")]:
    xi = np.sqrt(1/(4*r)); pts = sorted((R/xi, v["nz"]) for (rr, q, R), v in runs.items() if rr == r and q == Q)
    ax.plot(*zip(*pts), mk+"-", label=f"Q={Q}, r={-r}")
ax.axhline(-0.5, color="C0", ls="--", lw=1); ax.axhline(-0.25, color="C2", ls="--", lw=1)
ax.text(16, -0.485, "−1/2 (Q=1)", fontsize=9); ax.text(16, -0.243, "−1/4 (Q=2)", fontsize=9); ax.set_ylim(-0.62, -0.22)
ax.set_xlabel("R / ξ_e"); ax.set_ylabel("n_z at the zeros of e"); ax.legend(fontsize=9); ax.grid(alpha=.3)
ax.set_title("(a) zeros sit where n_z = −1/(2Q)", fontsize=11)
ax = axs[1]
for (r, Q, mk) in [(0.3, 1, "o"), (0.08, 1, "s"), (0.3, 2, "^")]:
    rho = r/2; pts = sorted((np.log(R), v["dE"]/(2*np.pi*rho)) for (rr, q, R), v in runs.items() if rr == r and q == Q)
    x, y = map(np.array, zip(*pts)); ax.plot(x, y, mk, ms=8, label=f"Q={Q}, r={-r}")
    ax.plot(x, y[-1] + Q*(x-x[-1]), "k--", lw=1)
ax.set_xlabel("ln R"); ax.set_ylabel("(E_e − E_uniform) / 2πρ_e"); ax.legend(fontsize=9); ax.grid(alpha=.3)
ax.set_title("(b) E_e = 2πQρ_e ln R + const  (dashed: slope Q)", fontsize=11)
ax = axs[2]
L = 322; lams = np.array([0.0, 0.25, 0.5, 0.75, 0.9]); E = []
for lam in lams:
    k = np.sqrt(1-lam); c = np.array([lam/2, lam/2, 1-lam/2])
    f0, ins = frame(L, lambda r: 0*r); f1, ins = frame(L, lambda r: 2*np.arctan((12/r)**k))
    E.append(energy(f1, ins, c) - energy(f0, ins, c))
ll = np.linspace(0, 1, 100); Rd = (L-1)/2-0.5
ax.plot(ll, 4*np.pi*np.sqrt(1-ll), "k--", label="4π√(1−λ)  (infinite plane)")
kk = np.sqrt(1-ll); ax.plot(ll, 4*np.pi*kk*0.5*(np.tanh(kk*np.log(Rd/12)) + np.tanh(kk*np.log(24))), "k-", lw=1, label="same, truncated to the disk")
ax.plot(lams, E, "ro", ms=8, label="lattice (R=160, r0=12)")
ax.set_xlabel("λ = ρ_e/ρ_n"); ax.set_ylabel("E_kink / ρ_n"); ax.legend(fontsize=9); ax.grid(alpha=.3)
ax.set_title("(c) barrier for flipping the vortex axis", fontsize=11)
ax = axs[3]
for name, mk in [("s2_Yuni.pkl", "o"), ("s2_Y2.pkl", "s")]:
    r, D = twist_profile(name); l, rms = fit(r, D)
    ax.plot(r, D, mk, ms=8, label=f"{name[3:-4]}: fit l = {l:.0f}")
    x = np.linspace(r[0], 38.5, 100); ax.plot(x, model(l, r, D)(x)[0], "k-", lw=1)
ax.set_xlabel("distance from the junction r"); ax.set_ylabel("twist Δ between walls (deg)"); ax.legend(fontsize=9); ax.grid(alpha=.3)
ax.set_title("(d) Y junction: Δ'' = Δ/(l r), free at the rim", fontsize=11)
plt.tight_layout(); plt.savefig("../figures/fig7_analytic_checks.png", dpi=110)

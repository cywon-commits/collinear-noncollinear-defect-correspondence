"""Fig. 13: delayed collapse under a finite ramp of the canting stiffness (set C, D/D_c = 0.89).
rho_e is raised from 0.42 in steps of 0.005, relaxing T_step time units per step (rate = 0.005/T_step).
Collapse point vs rate with the fit rho_coll = rho_c + a rate^beta (rho_c, a, beta free).  Run from figures/ (data/n6_ramps_C.log)."""
import re, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
rows = [(float(a), float(b), float(c)) for a, b, c in re.findall(r"rate=([\d.e+-]+)\s+rho_e=([\d.]+)\s+R=\s*([\d.]+)", open("../data/n6_ramps_C.log").read())]
rates = sorted(set(r for r, _, _ in rows)); pts = []
for rt in rates:
    sel = [(b, c) for r, b, c in rows if r == rt]; coll = [b for b, c in sel if c == 0][0]; pts.append((rt, coll - 0.0025))
r, rho = np.array(pts).T
f = lambda x, c, a, b: c + a*x**b; p, cov = curve_fit(f, r, rho, p0=(0.44, 50, 0.67)); e = np.sqrt(np.diag(cov))
fig, ax = plt.subplots(figsize=(3.6, 2.8)); xx = np.logspace(np.log10(r.min()*0.5), np.log10(r.max()*1.5), 100)
ax.axhspan(0.42, 0.46, color="0.88", lw=0, label="quasi-static sweep: 0.42–0.46")
ax.plot(xx, f(xx, *p), "-", color="#257de0", lw=2, label=f"fit: $\\rho_c$ = {p[0]:.3f}, $\\beta$ = {p[2]:.2f}")
ax.plot(r, rho, "o", color="#1a1a1a", ms=6, label="ramped relaxation")
ax.set_xscale("log"); ax.set_xlabel(r"ramp rate $d\rho_e/dt$"); ax.set_ylabel(r"$\rho_e$ at collapse"); ax.legend(fontsize=6.5, frameon=False, loc="upper left")
ax.spines[["top", "right"]].set_visible(False); ax.tick_params(labelsize=7)
fig.tight_layout(); fig.savefig("fig13_ramp_delay.png", dpi=200); print(np.round(p, 3), np.round(e, 3))

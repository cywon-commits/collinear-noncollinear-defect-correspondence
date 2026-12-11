"""Collective-coordinate prediction for the DMI-stabilised skyrmion with canting order, compared with the full relaxation.
E(R) = E_n(R) + rho_e F(R):  E_n(R) = lattice energy of the tail-cut BP ansatz minimised over the tail length,
F(R) = canting energy on a rigid texture (n3_pinned_F.pkl).  Run from data/ after n3_dmi_collapse.py."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pickle
from scipy.optimize import minimize_scalar
from scipy.interpolate import CubicSpline
from n3_dmi_collapse import bp, rim, X, Y
D = float(sys.argv[1]) if len(sys.argv) > 1 else 0.03; Ku = 0.0025; R0_RELAXED = float(sys.argv[2]) if len(sys.argv) > 2 else 11.62
SWEEPS = sys.argv[3].split(',') if len(sys.argv) > 3 else ['n3_sweep_up.pkl']

def E_n(n):
    n = n.copy(); n[rim] = [0, 0, 1.0]
    E = 0.5*(((n[1:] - n[:-1])**2).sum() + ((n[:, 1:] - n[:, :-1])**2).sum()) + Ku*(1 - n[..., 2]**2).sum()
    cy = np.cross(n[:-1], n[1:]); cx = np.cross(n[:, :-1], n[:, 1:])          # bonds along +y and +x;  v = z x d
    return E + D*(-cy[..., 0].sum() + cx[..., 1].sum())

Rs = np.arange(1.5, 16.01, 0.25); En = []
for R in Rs:
    o = minimize_scalar(lambda l: E_n(bp(R, l)), bounds=(2, 80), method="bounded"); En.append(o.fun)
En = np.array(En); FTAG = os.environ.get("FTAG", ""); P = pickle.load(open(f"n3_pinned_F{FTAG}.pkl", "rb")); F = CubicSpline(P[:, 0], P[:, 1])(Rs)
i0 = En.argmin(); print(f"ansatz: R0 = {Rs[i0]:.2f}   E_n(R0) - 4 pi = {En[i0] - 4*np.pi:.3f}   (relaxed skyrmion: R0 = {R0_RELAXED})")
print("F'(R) R / 2 pi (1 = logarithmic law):", " ".join(f"R={R:g}:{np.gradient(F, Rs)[np.argmin(abs(Rs - R))]*R/(2*np.pi):.2f}" for R in (3, 5, 8, 12, 15)))
S = np.concatenate([pickle.load(open(f, "rb")) for f in SWEEPS]); out = []
for lam in np.arange(0.0, 0.30, 0.005):
    E = En + lam*F; loc = [i for i in range(1, len(Rs) - 1) if E[i] < E[i-1] and E[i] <= E[i+1]]
    out.append((lam, max(Rs[loc]) if loc else 0.0, min(Rs[loc]) if loc else 0.0))
out = np.array(out); fold = out[out[:, 1] > 4][-1]
P = -Rs*np.gradient(En, Rs); m = Rs < Rs[i0]
print(f"pressure rule max_R(-R E_n')/2pi = {P[m].max()/(2*np.pi):.3f} at R = {Rs[m][P[m].argmax()]:.2f};  harmonic rule D R0/2 = {D*R0_RELAXED/2:.3f} (relaxed R0)")
print(f"fold of the large-radius branch: rho_e = {fold[0]:.3f} at R = {fold[1]:.2f}  (R/R0 = {fold[1]/Rs[i0]:.2f});  asymptotic rule D R0/2 = {D*Rs[i0]/2:.3f}")
for row in S: print(f"rho_e={row[0]:.3f}   relaxed R = {row[1]:5.2f}   collective coordinate R = {out[np.argmin(abs(out[:, 0] - row[0])), 1]:5.2f}")
pickle.dump(dict(Rs=Rs, En=En, F=F, branch=out), open(f"n3_collective_{D:g}{FTAG}.pkl", "wb"))

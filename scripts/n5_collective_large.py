"""Collective-coordinate collapse prediction for the larger skyrmions (sets C and T2), on the same L = 192 lattice.
E_n(R): tail-cut BP ansatz minimised over the tail length (DMI + anisotropy on n).  Shrinking pressure per unit rho_e:
2 pi phi(R/xi_e), phi from the rigid-texture measurement n3_pinned_F.pkl (xi_e = 4.08), phi -> 1 beyond its range.
Fold: rho_e,c = max over R < R0 of P(R)/(2 pi phi), P = -R dE_n/dR.  Run from data/ with LSIZE=192."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pickle
from scipy.optimize import minimize_scalar
import n3_dmi_collapse as m

def E_n(n, D, Ku):
    n = n.copy(); n[m.rim] = [0, 0, 1.0]
    E = 0.5*(((n[1:] - n[:-1])**2).sum() + ((n[:, 1:] - n[:, :-1])**2).sum()) + Ku*(1 - n[..., 2]**2).sum()
    cy = np.cross(n[:-1], n[1:]); cx = np.cross(n[:, :-1], n[:, 1:])
    return E + D*(-cy[..., 0].sum() + cx[..., 1].sum())

P0 = pickle.load(open("n3_pinned_F.pkl", "rb")); Rp, Fp = P0[:, 0], P0[:, 1]; phip = Rp*np.gradient(Fp, Rp)/(2*np.pi)
phi = lambda R: np.interp(R, Rp, phip, right=1.0)
for D, Ku, R0rel in ((0.04, 0.0025, 32.3), (0.09, 0.01, 50.0)):
    Rs = np.arange(2.0, 60.01, 0.5); En = np.array([minimize_scalar(lambda l: E_n(m.bp(R, l), D, Ku), bounds=(2, 120), method="bounded").fun for R in Rs])
    i0 = En.argmin(); P = -Rs*np.gradient(En, Rs); sel = Rs < Rs[i0]; ratio = P[sel]/(2*np.pi*phi(Rs[sel]))
    j = ratio.argmax()
    print(f"D={D} Ku={Ku}: ansatz R0={Rs[i0]:.1f} (relaxed {R0rel});  fold rho_e,c={ratio[j]:.3f} at R={Rs[sel][j]:.1f};  "
          f"rho_e,c/(D R0_ansatz)={ratio[j]/(D*Rs[i0]):.3f};  harmonic D R0/2={D*Rs[i0]/2:.3f}", flush=True)
    pickle.dump(dict(Rs=Rs, En=En, P=P), open(f"n5_collective_D{D}.pkl", "wb"))

"""Canting load on a skyrmion of fixed size, rigid and relaxed, and the collapse point from the measured load.
For each size (area constraint, see n9) the bare texture n_R (canting off) is stored; then
  rigid:   n frozen at n_R, the canting field relaxed  ->  F(R) = E_e/rho_e,  lam_rigid(R) = R dF/dR
  relaxed: n and e relaxed together at fixed M       ->  load = R (H_0 - H_rho) dM/dR,  lam(R) = load/rho_e
lam = 2 pi for a BP-like core with R >> xi_e (n3_pinned_F.pkl).  Predicted collapse: rho_e,c = max_{R<R0} P(R)/lam(R), P from n9.
usage: n10_canting_load.py NAME D Ku L R0 RHO [RHO2]   (run from data/; RHO near the expected collapse value, RHO2 for a linearity check)"""
import os, sys
name, D, Ku, L, R0, RHO = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], float(sys.argv[5]), float(sys.argv[6])
RHO2 = float(sys.argv[7]) if len(sys.argv) > 7 else None
os.environ["LSIZE"] = L; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pickle
import n3_dmi_collapse as m, n6_path_dependence as p6
from n9_restoring_pressure_lib import radius

kap = 0.6/(m.inside.sum()*0.15); zero = None
def hold(n, e, Mt, free_m, u=1.0, free_n=True):
    Hold = None
    for k in range(40):
        n, e, H = m.relax_c(n, e, D, Ku, u, 20000, Mt, kap, free_m=free_m, free_n=free_n)
        if Hold is not None and abs(H - Hold) < 2e-6 + 0.002*abs(H): break
        Hold = H
    return n, e, H

fn = f"n10_{name}_bare.npz"
if os.path.exists(fn):
    z = np.load(fn); states, rows, M0 = list(z["states"]), z["rows"], float(z["M0"])
else:
    n = m.bp(R0); zero = np.zeros_like(n); n, _ = m.relax(n, zero, D, Ku, 1.0, 60000, free_m=False); M0 = (1 - n[..., 2]).sum()
    states, rows = [], []
    for f in np.concatenate([np.linspace(1.1, 0.3, 17), np.linspace(0.25, 0.08, 5)]):
        n, _, H = hold(n, zero, f*M0, False)
        R = radius(n)
        if R == 0: break
        states.append(n.copy()); rows.append([f*M0, (1 - n[..., 2]).sum(), R, p6.e_n(n, D, Ku), H])
        print(f"bare Mt/M0={f:.3f}  R={R:6.2f}  H0={H:+.6f}", flush=True)
        np.savez_compressed(fn, states=np.array(states), rows=np.array(rows), M0=M0)
    rows = np.array(rows)
M, R, E, H0 = rows[:, 1], rows[:, 2], rows[:, 3], rows[:, 4]
cM = np.polyfit(R, M, 3); dMdR = np.polyval(np.polyder(cM), R); P = R*H0*dMdR

out = []
for i in range(0, len(R), 2):
    n0 = states[i]; res = [R[i], P[i]]
    for rho in [RHO] + ([RHO2] if RHO2 else []):
        u = m.RHO_REF/rho; e0 = np.sqrt(-m.r/(2*u))*m.EB*np.ones_like(n0); e0 = e0 - (e0*n0).sum(-1)[..., None]*n0
        _, e_r, _ = hold(n0, e0, rows[i, 0], True, u, free_n=False)                 # rigid n
        Fr = m.e_energy(n0, e_r, u)/rho
        n1, e1, Hr = hold(n0, e0, rows[i, 0], True, u)                              # relaxed
        lam = R[i]*(H0[i] - Hr)*dMdR[i]/rho
        res += [rho, Fr, lam, radius(n1)]
        print(f"R={R[i]:6.2f}  rho_e={rho:.3f}  F_rigid={Fr:8.4f}  lam_relaxed={lam:7.4f}  (2 pi = 6.283)  R with canting={radius(n1):6.2f}  P={P[i]:.4f}", flush=True)
    out.append(res)
out = np.array(out); Rs, Fr = out[:, 0], out[:, 3]
lam_rigid = Rs*np.gradient(Fr, Rs)
print(f"\n{name}: lam_rigid(R) = R dF/dR on the bare profiles:", np.round(lam_rigid, 3))
pred = out[:, 1]/out[:, 4]; ok = Rs < 0.97*R.max()
print(f"{name}: P/lam(R) = {np.round(pred, 3)}  at R = {np.round(Rs, 1)}")
print(f"{name}: predicted rho_e,c = max P/lam = {pred[ok].max():.3f};  /(D R0) = {pred[ok].max()/(D*R0):.3f}", flush=True)
pickle.dump(dict(out=out, lam_rigid=lam_rigid, rows=rows, P=P, D=D, Ku=Ku, R0=R0), open(f"n10_{name}.pkl", "wb"))

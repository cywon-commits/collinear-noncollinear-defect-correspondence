"""Restoring pressure of the bare DMI + anisotropy skyrmion and the canting load on it, both measured at fixed size.
The size is held by an area constraint (kap/2)(M - Mt)^2, M = sum (1 - n_z) (relax_dmi Mt kap), which works on the branch that a
field alone cannot hold.  At each Mt the constraint's field H = kap (M - Mt) equals -dE/dM of the rest of the energy, so
  bare (canting off):   P(R) = -R dE_stab/dR = R H_0 dM/dR            (checked against finite differences of E_stab)
  with canting rho_e:   load(R) = R [H_0 - H_rho] dM/dR,  rule: load = 2 pi rho_e phi(R/xi_e)  (phi from n3_pinned_F.pkl)
and the predicted collapse point is rho_e,c = max_{R<R0} P / (2 pi phi).
usage: n9_restoring_pressure.py NAME D Ku L R0 [RHOS]   (run from data/; RHOS: comma list of canting stiffnesses for the load check)"""
import os, sys
name, D, Ku, L, R0 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], float(sys.argv[5])
RHOS = [float(x) for x in sys.argv[6].split(",")] if len(sys.argv) > 6 else []
os.environ["LSIZE"] = L; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pickle
import n3_dmi_collapse as m, n6_path_dependence as p6

kap = 0.6/(m.inside.sum()*0.15)
n = m.bp(R0); zero = np.zeros_like(n)
n, _ = m.relax(n, zero, D, Ku, 1.0, 60000, free_m=False)
M0 = (1 - n[..., 2]).sum()
Pf = pickle.load(open("n3_pinned_F.pkl", "rb")); Rf = Pf[:, 0]; phif = Rf*np.gradient(Pf[:, 1], Rf)/(2*np.pi)
def phi(R): return np.interp(R, Rf, phif, right=1.0)

def radius(n):
    """radius of the n_z = 0 contour from the azimuthally averaged profile about the core centre (smooth in M, unlike the area count)."""
    w = np.clip(-n[..., 2], 0, None); cx, cy = (w*m.X).sum()/w.sum(), (w*m.Y).sum()/w.sum()
    rr = np.hypot(m.X - cx, m.Y - cy).ravel(); nz = n[..., 2].ravel(); b = np.arange(0, rr.max(), 0.5)
    k = np.digitize(rr, b); prof = np.array([nz[k == i].mean() if (k == i).any() else np.nan for i in range(1, len(b))]); rc = b[:-1] + 0.25
    i = np.where((prof[:-1] < 0) & (prof[1:] >= 0))[0]
    if len(i) == 0: return 0.0
    i = i[0]; return rc[i] + (0 - prof[i])*(rc[i+1] - rc[i])/(prof[i+1] - prof[i])

def hold(n, m_, Mt, free_m, u=1.0):
    Hold = None
    for k in range(40):
        n, m_, H = m.relax_c(n, m_, D, Ku, u, 20000, Mt, kap, free_m=free_m)
        if Hold is not None and abs(H - Hold) < 2e-6 + 0.002*abs(H): break
        Hold = H
    return n, m_, H

rows = []; state = {}
for f in np.concatenate([np.linspace(1.0, 0.3, 15), np.linspace(0.27, 0.06, 8)]):
    Mt = f*M0
    n, _, H = hold(n, zero, Mt, False)
    M = (1 - n[..., 2]).sum(); R = radius(n); E = p6.e_n(n, D, Ku)
    if R == 0: print(f"Mt={Mt:.0f}: no core left", flush=True); break
    rows.append([Mt, M, R, E, H]); state[round(f, 4)] = n.copy()
    print(f"Mt/M0={f:.3f}  M={M:8.1f}  R={R:6.2f}  E_stab={E:9.4f}  H0={H:+.6f}", flush=True)
a = np.array(rows); M, R, E, H0 = a[:, 1], a[:, 2], a[:, 3], a[:, 4]
dMdR = np.gradient(M, R); P = R*H0*dMdR; P_fd = -R*np.gradient(E, R)
ratio = P/(2*np.pi*phi(R)); j = np.argmax(ratio[1:]) + 1
print(f"\n{name}: P (constraint field) vs P (finite differences), median ratio {np.median(P[1:-1]/P_fd[1:-1]):.3f}")
for i in range(len(R)): print(f"  R={R[i]:6.2f}  P={P[i]:7.4f}  P_fd={P_fd[i]:7.4f}  phi={phi(R[i]):.3f}  P/(2 pi phi)={ratio[i]:.4f}")
print(f"{name}: predicted rho_e,c = max P/(2 pi phi) = {ratio[j]:.3f} at R = {R[j]:.1f};  /(D R0) = {ratio[j]/(D*R0):.3f}", flush=True)

load = []
for rho in RHOS:          # canting on, size held: the load at a few sizes
    u = m.RHO_REF/rho
    for f in (1.0, 0.6, 0.35):
        if round(f, 4) not in state: continue
        n1 = state[round(f, 4)]; m1 = np.sqrt(-m.r/(2*u))*m.EB*np.ones_like(n1)
        m1 = m1 - (m1*n1).sum(-1)[..., None]*n1
        i = int(np.argmin(abs(a[:, 0] - f*M0)))
        n1, m1, Hr = hold(n1, m1, f*M0, True, u)
        Rr = radius(n1); L_ = R[i]*(H0[i] - Hr)*dMdR[i]
        load.append([rho, R[i], Rr, L_, 2*np.pi*rho*phi(R[i])])
        print(f"  rho_e={rho:.3f} R={R[i]:6.2f} (with canting {Rr:6.2f})  load={L_:7.4f}  rule 2 pi rho phi={2*np.pi*rho*phi(R[i]):7.4f}  ratio {L_/(2*np.pi*rho*phi(R[i])):.3f}", flush=True)
pickle.dump(dict(M0=M0, rows=a, P=P, P_fd=P_fd, ratio=ratio, load=np.array(load), D=D, Ku=Ku, R0=R0), open(f"n9_{name}.pkl", "wb"))

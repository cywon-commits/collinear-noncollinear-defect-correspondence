"""Also: fraction of Q in the middle third of the long axis (a strip with meron end caps has little charge there).
Split a saved skyrmion state by the perpendicular bisector of its long axis and measure, in each half,
the skyrmion charge Q (plaquette solid angles / 4 pi) and the zeros of the canting field (with their winding).
Tests the local form of sum w = 2Q: each end cap of an elongated skyrmion is a meron (Q = -1/2) carrying one zero.
usage: n7_half_charges.py STATE [STATE ...]   (run from data/)"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s1_skyrmion_vortices import vorticity, plaquette_flux

for path in sys.argv[1:]:
    d = np.load(path); n, m = d["n"], d["m"]; L = n.shape[0]
    x = np.arange(L) - (L - 1)/2; X, Y = np.meshgrid(x, x, indexing="xy"); core = n[..., 2] < 0
    cx, cy = X[core].mean(), Y[core].mean(); dx, dy = X[core] - cx, Y[core] - cy
    ev, evec = np.linalg.eigh(np.cov(np.vstack([dx, dy]))); ax_ = evec[:, 1]                     # long axis
    q = plaquette_flux(n)/(4*np.pi); Xp, Yp = X[:-1, :-1] + 0.5, Y[:-1, :-1] + 0.5               # plaquette centres
    side = np.sign((Xp - cx)*ax_[0] + (Yp - cy)*ax_[1])
    e = m - (m*n).sum(-1)[..., None]*n; w = np.rint(vorticity(e, n)[0])
    r = np.hypot(Xp - cx, Yp - cy); near = r < 3*np.sqrt(core.sum()/np.pi) + 10
    out = []
    for s in (+1, -1):
        sel = side == s; out.append((q[sel].sum(), int(w[sel & near].sum()), int((np.abs(w) > 0)[sel & near].sum())))
    proj = (Xp - cx)*ax_[0] + (Yp - cy)*ax_[1]; ext = np.abs(dx*ax_[0] + dy*ax_[1]).max()   # half length of the core
    mid = np.abs(proj) < ext/3; qmid = q[mid].sum()
    print(f"   Q in the middle third of the long axis: {qmid:+.3f} ({abs(qmid):.0%} of |Q|); outer thirds {q[~mid].sum():+.3f}")
    print(f"{os.path.basename(path)} rho_e={float(d['lam']):.2f}  axis ratio={np.sqrt(ev[1]/ev[0]):.2f}  total Q={q.sum():+.3f}  "
          + "  ".join(f"half {k}: Q={a:+.3f}, zeros={c} (sum w={b:+d})" for k, (a, b, c) in zip("+-", out)))

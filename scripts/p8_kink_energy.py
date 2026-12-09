"""P8: energy of the 'axis-flip' kink of a vortex about n in the symmetric-top frame model.
Ansatz R = Rz(phi) Ry(beta(r)), beta = 2 arctan[(r0/r)^k], k = sqrt(1-lambda) (sine-Gordon kink in s = ln r).
Prediction: E_kink = 4 pi rho_n sqrt(1-lambda), independent of r0.  Static lattice evaluation."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s6_aniso import energy

def frame(L, beta_of_r):
    x = np.arange(L) - (L-1)/2; X, Y = np.meshgrid(x, x, indexing="xy"); r = np.hypot(X, Y); phi = np.arctan2(Y, X)
    b = beta_of_r(r); c, s, cb, sb = np.cos(phi), np.sin(phi), np.cos(b), np.sin(b)
    f = np.zeros((L, L, 3, 3))                      # columns = body axes of Rz(phi) Ry(beta)
    f[..., 0, 0] = c*cb; f[..., 1, 0] = s*cb; f[..., 2, 0] = -sb
    f[..., 0, 1] = -s;   f[..., 1, 1] = c
    f[..., 0, 2] = c*sb; f[..., 1, 2] = s*sb; f[..., 2, 2] = cb
    return f, r <= (L-1)/2 - 0.5

if __name__ == "__main__":
    L = 322
    for lam in (0.0, 0.5, 0.75, 0.9):
        k = np.sqrt(1-lam); c = np.array([lam/2, lam/2, 1-lam/2])
        f0, inside = frame(L, lambda r: 0*r)
        E0 = energy(f0, inside, c)
        out = []
        for r0 in (6, 12, 24):
            f, inside = frame(L, lambda r: 2*np.arctan((r0/r)**k))
            Rd = (L-1)/2 - 0.5
            frac = 0.5*(np.tanh(k*np.log(Rd/r0)) + np.tanh(k*np.log(r0/0.5)))   # part of the kink inside a < r < R
            out.append((r0, round(energy(f, inside, c) - E0, 3), round(4*np.pi*k*frac, 3)))
        print(f"lambda={lam}: 4 pi sqrt(1-lambda) = {4*np.pi*k:.3f};  (r0, lattice E_kink, prediction truncated to the disk): {out}")

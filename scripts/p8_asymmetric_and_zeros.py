"""(1) Axis-flip kink energy for the asymmetric top of the three-coupling model: Delta E = 4 pi sqrt(rho_2 (rho_1 - rho_3)).
    Coplanar order obeys rho_2 = rho_1 + rho_3 (perpendicular-axis theorem), so the frame model has c = (rho_3, 0, rho_1).
(2) Zeros of e on a pinned BP skyrmion in the spin model at larger g, with a quasi-Newton minimiser for B and C."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s6_aniso import energy
from p8_kink_energy import frame
from s7_three_coupling import Lattice
from m2_quartic_stiffness import bp

if __name__ == "__main__":
    print("(1) kink energy, lattice (R = 160, r0 = 12) vs 4 pi sqrt(rho_2 (rho_1 - rho_3)) truncated to the disk")
    L = 322; Rd = (L-1)/2 - 0.5; r0 = 12
    for g in (0.55, 0.6, 0.7, 0.85, 0.95):
        r1, r2, r3 = Lattice(6, g).stiffness(); c = np.array([(r2+r3-r1)/2, (r1+r3-r2)/2, (r1+r2-r3)/2])
        k = np.sqrt((r1-r3)/r2)
        f0, ins = frame(L, lambda r: 0*r); f1, ins = frame(L, lambda r: 2*np.arctan((r0/r)**k))
        pred = 4*np.pi*np.sqrt(r2*(r1-r3)); trunc = pred*0.5*(np.tanh(k*np.log(Rd/r0)) + np.tanh(k*np.log(r0/0.5)))
        print(f"   g={g}: rho=({r1:.4f},{r2:.4f},{r3:.4f}) c={np.round(c, 4)}  lattice {energy(f1, ins, c)-energy(f0, ins, c):.4f}  truncated prediction {trunc:.4f}  (infinite plane {pred:.4f})")
    print("(2) zeros of e in the spin model (A pinned to BP, R = 11), L-BFGS for B and C")
    for g in (0.56, 0.65, 0.8):
        R = 11.0; Lm = int((4*R + 1)*4/np.sqrt(3)) + 2; Lm += (3 - Lm % 3) % 3
        lat = Lattice(Lm, g); rim = lat.inside & (lat.rho > lat.Rd - 3)
        body = lat.ground()[lat.sub]; n = bp(lat.x, lat.y, R)
        e1 = np.array([1.0, 0, 0]) - n[..., :1]*n; e1 /= np.linalg.norm(e1, axis=-1, keepdims=True) + 1e-12
        S = body[..., 2:3]*n + body[..., 0:1]*e1; S /= np.linalg.norm(S, axis=-1, keepdims=True)
        free = (lat.sub != 0) & ~rim
        for M in (np.eye(3), np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]), np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]]), np.eye(3)):
            S, E, gm = lat.minimise(S @ M.T, free, maxiter=8000, gtol=1e-10); S = S @ M
        sh = lambda a, s: np.roll(a, s, axis=(0, 1))
        T = np.stack([S, sh(S, (-1, 0)), sh(S, (0, -1))], -2); subs = np.stack([lat.sub, sh(lat.sub, (-1, 0)), sh(lat.sub, (0, -1))], -1)
        T = np.take_along_axis(T, np.argsort(subs, -1)[..., None], axis=-2)
        nn = -T[..., 0, :]; d = T[..., 1, :] - T[..., 2, :]; e = d - np.einsum("...i,...i", d, nn)[..., None]*nn
        den = 1 + nn[..., 2] + 1e-12; t1 = np.stack([1 - nn[..., 0]**2/den, -nn[..., 0]*nn[..., 1]/den, -nn[..., 0]], -1); t2 = np.cross(nn, t1)
        psi = np.einsum("...i,...i", e, t1) + 1j*np.einsum("...i,...i", e, t2)
        a = psi; b_ = sh(psi, (-1, 0)); c_ = sh(psi, (-1, -1)); dd = sh(psi, (0, -1))
        w = (np.angle(b_/a) + np.angle(c_/b_) + np.angle(dd/c_) + np.angle(a/dd))/(2*np.pi)
        px = lat.x + 1.25; py = lat.y + np.sqrt(3)/6 + np.sqrt(3)/4; pr = np.hypot(px, py); ok = (pr < 3*R) & (pr > 1.5)
        z = [(round(float(px[i]), 1), round(float(py[i]), 1), int(round(w[i]))) for i in zip(*np.nonzero(np.rint(w)*ok))]
        rad = np.mean([np.hypot(q[0], q[1]) for q in z])
        print(f"   g={g}: |grad|={gm:.1e}  vortices {z}  ring radius {rad:.2f} (prediction {R/np.sqrt(3):.2f})  n_z {(rad**2-R**2)/(rad**2+R**2):+.3f} (prediction -0.500)", flush=True)

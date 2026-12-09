"""Quartic stiffness A of the collinear axis n = -S_A in the three-coupling model (+ optional J2 on second neighbours).
E_skyrmion(R) = E_inf + A/R^2 for a Belavin-Polyakov texture pinned on the A sublattice, B and C relaxed.
Rigid prediction: rho_n = (K - 9 J2)/sqrt3,  A = -(2 pi/3)(K - 27 J2)/sqrt3,  K = 2J - J'.
Also: Luttinger-Tisza check that the collinear state stays the ground state."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s7_three_coupling import Lattice, NN, NNN

def bp(x, y, R):
    a = (x*x + y*y)/R**2
    return np.stack([2*x/R/(1+a), 2*y/R/(1+a), (a-1)/(a+1)], -1)

def lt_min(g, J2, n=121):
    """lowest eigenvalue of the 3x3 exchange matrix J_ab(q) over the Brillouin zone, and its location"""
    Jm = np.array([[0, 1, 1], [1, 0, g], [1, g, 0]]); best = (1e9, None)
    pos = lambda di, dj: np.array([di + 0.5*dj, np.sqrt(3)/2*dj])
    for qx in np.linspace(-np.pi, np.pi, n):
        for qy in np.linspace(-np.pi, np.pi, n):
            q = np.array([qx, qy])*1.2; M = np.zeros((3, 3), complex)
            for a in range(3):
                for (di, dj) in NN: M[a, (a+di-dj) % 3] += Jm[a, (a+di-dj) % 3]*np.exp(1j*q @ pos(di, dj))
                for (di, dj) in NNN: M[a, a] += J2*np.exp(1j*q @ pos(di, dj))
            w = np.linalg.eigvalsh(M)[0]
            if w < best[0] - 1e-9: best = (w, q)
    return best

def skyrmion_energy(g, J2, R, relax=True, steps=4000):
    L = int((4*R + 1)*4/np.sqrt(3)) + 2; L += (3 - L % 3) % 3
    lat = Lattice(L, g, J2); sgn = np.where(lat.sub == 0, -1.0, 1.0)[..., None]
    S0 = sgn*np.array([0, 0, 1.0]); S = sgn*bp(lat.x, lat.y, R)
    E_rigid = lat.energy(S) - lat.energy(S0)
    if relax:
        free = (lat.sub != 0) & (lat.rho < lat.Rd - 3)        # outer rim held rigid: no edge reconstruction
        for t in range(steps):
            H = lat.field(S); H -= np.einsum("...i,...i", H, S)[..., None]*S
            S = S + 0.15*H*free[..., None]; S /= np.linalg.norm(S, axis=-1, keepdims=True)
        tq = np.abs(H[free]).max()
    return E_rigid, (lat.energy(S) - lat.energy(S0)) if relax else None, (tq if relax else None)

if __name__ == "__main__":
    Rs = np.array([4, 6, 8, 11, 15])
    for g, J2 in [(0.3, 0.0), (0.45, 0.0), (0.3, 0.12), (0.45, 0.10)]:
        K = 2 - g; rho = (K - 9*J2)/np.sqrt(3); Apred = -(2*np.pi/3)*(K - 27*J2)/np.sqrt(3)
        w, q = lt_min(g, J2, n=61)
        e0 = np.linalg.eigvalsh(3*np.array([[0, 1, 1], [1, 0, g], [1, g, 0]]) + 6*J2*np.eye(3))[0]
        Er, El = [], []
        for R in Rs:
            a, b, tq = skyrmion_energy(g, J2, R, steps=4000 if g < 0.4 else 20000); Er.append(a); El.append(b)
        fr = np.polyfit(1/Rs[1:]**2, Er[1:], 1); fl = np.polyfit(1/Rs[1:]**2, El[1:], 1)
        print(f"g={g} J2={J2}: rho_n={rho:.4f} (4 pi rho_n x 16/17 = {4*np.pi*rho*16/17:.4f})  LT min {w:.4f} at q={np.round(q,3)} vs q=0 value {e0:.4f}")
        print(f"   rigid:   E(R)={np.round(Er, 4)}  fit E_inf={fr[1]:.4f}, A={fr[0]:+.3f}  (prediction A={Apred:+.3f})")
        print(f"   relaxed: E(R)={np.round(El, 4)}  fit E_inf={fl[1]:.4f}, A={fl[0]:+.3f}   max torque {tq:.1e}", flush=True)

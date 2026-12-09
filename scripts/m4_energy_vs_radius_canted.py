"""E(R) of a skyrmion on the canted side: A sublattice pinned to a Belavin-Polyakov profile of radius R, B and C relaxed.
Compare with E = E_inf + 2 pi rho_e ln R + A/R^2."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s7_three_coupling import Lattice
from m2_quartic_stiffness import bp

def energy(g, J2, R, steps=30000):
    L = int((4*R + 1)*4/np.sqrt(3)) + 2; L += (3 - L % 3) % 3
    lat = Lattice(L, g, J2); rim = lat.inside & (lat.rho > lat.Rd - 3)
    body = lat.ground()[lat.sub]; n = bp(lat.x, lat.y, R)
    e1 = np.array([1.0, 0, 0]) - n[..., :1]*n; e1 /= np.linalg.norm(e1, axis=-1, keepdims=True) + 1e-12
    S = body[..., 2:3]*n + body[..., 0:1]*e1; S /= np.linalg.norm(S, axis=-1, keepdims=True)
    Sref = body[..., 2:3]*np.array([0, 0, 1.0]) + body[..., 0:1]*np.array([1.0, 0, 0])
    free = ((lat.sub != 0) & lat.inside & ~rim)[..., None]
    for t in range(steps):
        H = lat.field(S); H -= np.einsum("...i,...i", H, S)[..., None]*S
        S = S + 0.15*H*free; S /= np.linalg.norm(S, axis=-1, keepdims=True)
    # canting amplitude at the centre and far away (B sublattice: component perpendicular to -S_A of its nearest A site is ~ sin(theta))
    B = lat.inside & (lat.sub == 1); nA = -np.roll(S, (1, 0), axis=(0, 1))          # A neighbour of a B site
    cant = np.sqrt(np.clip(1 - np.einsum("...i,...i", S, nA)**2, 0, 1))
    return lat.energy(S) - lat.energy(Sref), np.abs(H[free[..., 0]]).max(), cant[B & (lat.rho < 1.5)].mean(), cant[B & (lat.rho > 3*R) & ~rim].mean()

if __name__ == "__main__":
    g, J2 = float(sys.argv[1]), float(sys.argv[2]); Rs = [float(v) for v in sys.argv[3].split(",")]
    c = 1/(2*g); K = 2-g; rho_e = (g - 6*J2)*(1-c*c)/np.sqrt(3); A = -(2*np.pi/3)*(K - 27*J2)/np.sqrt(3)
    print(f"g={g} J2={J2}: sin(theta)={np.sqrt(1-c*c):.3f}  rho_e={rho_e:.4f}  2 pi rho_e={2*np.pi*rho_e:.4f}  A(rigid, collinear formula)={A:+.3f}")
    E = []
    for R in Rs:
        e, tq, c0, cinf = energy(g, J2, R); E.append(e)
        print(f"   R={R}: E={e:.4f}  torque {tq:.1e}  canting at centre {c0:.3f}, far {cinf:.3f}", flush=True)
    Rs = np.array(Rs); E = np.array(E)
    M = np.stack([np.ones_like(Rs), np.log(Rs), 1/Rs**2], 1); co = np.linalg.lstsq(M, E, rcond=None)[0]
    print(f"   fit E = {co[0]:.4f} + {co[1]:.4f} ln R + {co[2]:+.3f}/R^2")

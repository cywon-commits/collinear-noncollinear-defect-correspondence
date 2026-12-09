"""P1/P10 in the actual three-coupling spin model: A sublattice pinned to a BP skyrmion (n = -S_A), B and C relaxed.
Canting field e = (S_B - S_C) projected perpendicular to n on each up-triangle; zeros located by the winding of e."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s7_three_coupling import Lattice
from m2_quartic_stiffness import bp

def run(g, R, J2=0.0, steps=40000):
    L = int((4*R + 1)*4/np.sqrt(3)) + 2; L += (3 - L % 3) % 3
    lat = Lattice(L, g, J2); rim = lat.inside & (lat.rho > lat.Rd - 3)
    body = lat.ground()[lat.sub]; n = bp(lat.x, lat.y, R)
    e1 = np.array([1.0, 0, 0]) - n[..., :1]*n; e1 /= np.linalg.norm(e1, axis=-1, keepdims=True) + 1e-12
    S = body[..., 2:3]*n + body[..., 0:1]*e1; S /= np.linalg.norm(S, axis=-1, keepdims=True)
    free = ((lat.sub != 0) & lat.inside & ~rim)[..., None]
    for t in range(steps):
        H = lat.field(S); H -= np.einsum("...i,...i", H, S)[..., None]*S
        S = S + 0.15*H*free; S /= np.linalg.norm(S, axis=-1, keepdims=True)
    sh = lambda a, s: np.roll(a, s, axis=(0, 1))
    T = np.stack([S, sh(S, (-1, 0)), sh(S, (0, -1))], -2); subs = np.stack([lat.sub, sh(lat.sub, (-1, 0)), sh(lat.sub, (0, -1))], -1)
    T = np.take_along_axis(T, np.argsort(subs, -1)[..., None], axis=-2)
    nn = -T[..., 0, :]; d = T[..., 1, :] - T[..., 2, :]; e = d - np.einsum("...i,...i", d, nn)[..., None]*nn
    # tangent frame smooth everywhere except n = -z (the skyrmion centre)
    den = 1 + nn[..., 2] + 1e-12
    t1 = np.stack([1 - nn[..., 0]**2/den, -nn[..., 0]*nn[..., 1]/den, -nn[..., 0]], -1); t2 = np.cross(nn, t1)
    psi = np.einsum("...i,...i", e, t1) + 1j*np.einsum("...i,...i", e, t2)
    xc = lat.x + 0.5; yc = lat.y + np.sqrt(3)/6
    a = psi; b = sh(psi, (-1, 0)); c = sh(psi, (-1, -1)); dd = sh(psi, (0, -1))
    w = (np.angle(b/a) + np.angle(c/b) + np.angle(dd/c) + np.angle(a/dd))/(2*np.pi)
    px = xc + 0.75; py = yc + np.sqrt(3)/4; pr = np.hypot(px, py)
    ok = (pr < 3*R) & (pr > 1.5)                                   # exclude the frame singularity at the centre
    z = [(round(float(px[i]), 1), round(float(py[i]), 1), int(round(w[i]))) for i in zip(*np.nonzero(np.rint(w)*ok))]
    rad = np.mean([np.hypot(q[0], q[1]) for q in z]) if z else np.nan
    return z, rad, (rad**2 - R**2)/(rad**2 + R**2)

if __name__ == "__main__":
    for g, R in [(0.56, 11.0), (0.65, 11.0), (0.8, 11.0), (0.8, 16.0)]:
        z, rad, nz = run(g, R)
        print(f"g={g} R={R}: vortices of e (x, y, w) = {z};  ring radius {rad:.2f} (prediction {R/np.sqrt(3):.2f});  n_z there {nz:+.3f} (prediction -0.500)", flush=True)

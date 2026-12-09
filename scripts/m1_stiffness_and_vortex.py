"""Three-coupling model, cut J_AB = J_AC = J, J_BC = gJ.
(1) rigid-twist stiffnesses rho_1, rho_2, rho_3 against the lattice energy of a twisted state;
(2) stability of a 2pi vortex about n (= -S_A) versus g: prediction (rho_3 - rho_1)/rho_2 = [pi/(2 ln(R/a))]^2, i.e. g slightly above 1."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s7_three_coupling import Lattice, rotz

def rodrigues(S, axis, ang):
    a = np.asarray(axis, float); c, s = np.cos(ang)[..., None], np.sin(ang)[..., None]
    return S*c + np.cross(np.broadcast_to(a, S.shape), S)*s + a*(S @ a)[..., None]*(1-c)

if __name__ == "__main__":
    print("(1) stiffness: lattice (twist q = 0.02 along x, bulk sites only) vs formula")
    for g in (0.3, 0.6, 0.8, 1.0, 1.3):
        lat = Lattice(60, g); S0 = lat.ground()[lat.sub]; q = 0.02; num = []
        bulk = lat.rho < lat.Rd - 3
        def ebulk(S):
            e = 0.5*sum(c*np.einsum("...i,...i", S, np.roll(S, sh, axis=(0, 1))) for sh, c in lat.bonds)
            return e[bulk].sum()
        for a in range(3):
            ax = np.eye(3)[a]; S = rodrigues(S0, ax, q*lat.x)
            num.append((ebulk(S) - ebulk(S0))/(0.5*q*q*bulk.sum()*np.sqrt(3)/2))
        print(f"  g={g}: lattice rho_(1,2,3) = {np.round(num, 4)}   formula = {np.round(lat.stiffness(), 4)}")
    print("(2) vortex about n: rms transverse part of S_A in the annulus R/3 < r < 2R/3 after minimisation")
    for L in (30, 58):
        for g in (0.8, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2, 1.3, 1.5):
            lat = Lattice(L, g); R = lat.Rd; rim = lat.inside & (lat.rho > R - 2.0)
            S = rotz(lat.ground()[lat.sub], lat.phi)
            rg = np.random.default_rng(0); S = S + 1e-3*rg.normal(size=S.shape)*(~rim)[..., None]; S /= np.linalg.norm(S, axis=-1, keepdims=True)
            # tilt the polar axis of the parametrisation away from the A spins (which sit at -z): work in a rotated frame
            Rm = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]); lat2 = lat
            S, E, gmax = lat.minimise(S @ Rm.T, ~rim); S = S @ Rm
            ann = lat.inside & (lat.sub == 0) & (lat.rho > R/3) & (lat.rho < 2*R/3)
            core = lat.inside & (lat.sub == 0) & (lat.rho < 3)
            r1, r2, r3 = lat.stiffness()
            print(f"  R={R:.1f} g={g}: (rho3-rho1)/rho2={(r3-r1)/r2:+.3f}  rms|S_A perp| annulus={np.sqrt((S[ann][:, :2]**2).sum(-1).mean()):.4f}  core={np.sqrt((S[core][:, :2]**2).sum(-1).mean()):.3f}  min S_A^z... max={S[lat.inside & (lat.sub==0)][:, 2].max():+.3f}  |grad|={gmax:.1e}", flush=True)

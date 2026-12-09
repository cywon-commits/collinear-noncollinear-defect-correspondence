"""Small-system checks of the numbered predictions (P1, P7) in the research plan. Run: pytest tests/"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s1_skyrmion_vortices import skyrmion, relax, vorticity, plaquette_flux
from s6_aniso import run


def zeros_of_e(Q, L=48, R=6):
    n, X, Y = skyrmion(L, R, Q)
    e = relax(n, -0.3, steps=6000)
    w = np.rint(vorticity(e, n)[0])
    return plaquette_flux(n).sum()/(4*np.pi), int(np.abs(w).sum()), int(w.sum())


def test_P1_skyrmion_forces_2Q_vortices():
    for Q in (1, 2):
        Qn, nzeros, wsum = zeros_of_e(Q)
        assert abs(abs(Qn) - Q) < 1e-6
        assert nzeros == 2*Q            # 2Q zeros of the transverse order
        assert wsum == round(2*Qn)      # sum of vorticities = 2Q (same sign convention)


def growth_rate(lam, L=26):
    R = (L-1)/2 - 0.5
    f, inside, X, Y, h, c = run(L, lam, int(1.6*R*R/0.1), tilt=1e-7)
    m = (h[:, 0] > 0.8*R*R) & (h[:, 1] < 1e-2) & (h[:, 1] > 1e-13)
    return np.polyfit(h[m, 0], np.log(h[m, 1]), 1)[0]


def test_P7_axis_tilt_threshold_between_1_and_1p3():
    assert growth_rate(1.0) < 0       # vortex about n is stable at the isotropic point
    assert growth_rate(1.15) < 0      # still stable below lambda_c(R=12) = 1.185
    assert growth_rate(1.3) > 0       # rotation axis tilts above threshold


def test_P8_axis_flip_kink_energy():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
    from p8_kink_energy import frame
    from s6_aniso import energy
    L = 162; Rd = (L-1)/2 - 0.5; r0 = 8
    for lam in (0.0, 0.5):
        k = np.sqrt(1-lam); c = np.array([lam/2, lam/2, 1-lam/2])
        f0, ins = frame(L, lambda r: 0*r); f1, ins = frame(L, lambda r: 2*np.arctan((r0/r)**k))
        pred = 4*np.pi*k*0.5*(np.tanh(k*np.log(Rd/r0)) + np.tanh(k*np.log(r0/0.5)))
        assert abs(energy(f1, ins, c) - energy(f0, ins, c) - pred) < 0.02*pred   # 4 pi rho_n sqrt(1-lambda), truncated to the disk


def test_P10_zeros_sit_at_nz_minus_half():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
    from p10_zero_positions import bp_skyrmion, step, zero_radii
    from s1_skyrmion_vortices import proj
    R, Q, r = 9, 1, -0.3; L = 8*R
    n, X, Y = bp_skyrmion(L, R, Q)
    e = proj(np.broadcast_to(np.sqrt(-r/2)*np.array([1.0, 0, 0]), n.shape).copy(), n)
    for t in range(4000): e = step(e, n, r)
    z = zero_radii(e, n, X, Y); rad = np.mean([q[0] for q in z])
    nz = (rad**2 - R**2)/(rad**2 + R**2)
    assert len(z) == 2 and abs(nz + 0.5) < 0.06                                   # London prediction n_z = -1/(2Q)


def test_three_coupling_stiffness_formulas():
    from s7_three_coupling import Lattice
    for g in (0.3, 0.8, 1.0):
        lat = Lattice(12, g); r1, r2, r3 = lat.stiffness(); c = min(1.0, 1/(2*g))
        if g < 0.5:
            assert abs(r1 - (2-g)/np.sqrt(3)) < 1e-12 and abs(r3) < 1e-12
        else:
            assert abs(r1 - np.sqrt(3)*g*c*c) < 1e-12 and abs(r2 - g*(2*c*c+1)/np.sqrt(3)) < 1e-12 and abs(r3 - g*(1-c*c)/np.sqrt(3)) < 1e-12
    lat = Lattice(12, 1.0); r1, r2, r3 = lat.stiffness()
    assert abs(r1 - r3) < 1e-12 and abs(r2 - 2*r1) < 1e-12      # 120-degree state: in-plane axes equivalent, normal axis twice as stiff

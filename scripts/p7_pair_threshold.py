"""P7 for a same-sign pair: disk rim fixed to Rz(2 phi) (two 2pi vortices about n, n uniform).
Relax the planar two-vortex state, then measure the growth rate of a small tilt of n versus lambda."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
from s6_aniso import rot, torque

def planar_pair(L, steps, dt=0.1, seed=0):
    x = np.arange(L) - (L-1)/2; X, Y = np.meshgrid(x, x, indexing="xy"); rho = np.hypot(X, Y); phi = np.arctan2(Y, X)
    Rd = (L-1)/2 - 0.5; inside = rho <= Rd; rim = inside & (rho > Rd-1.5); free = inside & ~rim
    ang = 2*phi + 0.3*np.random.default_rng(seed).normal(size=phi.shape)*free
    c, s = np.cos(ang), np.sin(ang); f = np.zeros((L, L, 3, 3))
    f[..., 0, 0] = c; f[..., 1, 0] = s; f[..., 0, 1] = -s; f[..., 1, 1] = c; f[..., 2, 2] = 1
    cc = np.array([0.5, 0.5, 0.5])
    for t in range(steps):
        T = torque(f, inside, cc)*free[..., None]; T[..., :2] = 0          # stay planar
        f = rot(f, dt*T)
    # vortex positions: plaquette winding of the in-plane angle
    a = np.arctan2(f[..., 1, 0], f[..., 0, 0]); w = lambda d: (d+np.pi) % (2*np.pi) - np.pi
    v = (w(a[:-1, 1:]-a[:-1, :-1]) + w(a[1:, 1:]-a[:-1, 1:]) + w(a[1:, :-1]-a[1:, 1:]) + w(a[:-1, :-1]-a[1:, :-1]))/(2*np.pi)
    ok = inside[:-1, :-1] & inside[:-1, 1:] & inside[1:, 1:] & inside[1:, :-1]
    pos = [(float(X[i, j]+.5), float(Y[i, j]+.5), int(round(v[i, j]))) for i, j in zip(*np.nonzero(np.rint(v)*ok))]
    return f, inside, free, pos

def growth(f, inside, free, lam, T, dt=0.1, seed=1):
    R = (f.shape[0]-1)/2 - 0.5; c = np.array([lam/2, lam/2, 1-lam/2])
    f = rot(f, 1e-7*np.random.default_rng(seed).normal(size=f.shape[:2]+(3,))*free[..., None]); h = []
    for t in range(int(T*R*R/dt)+1):
        if t % 50 == 0: h.append((t*dt, np.sqrt((f[..., 0, 2]**2 + f[..., 1, 2]**2)[free].mean())))
        f = rot(f, dt*torque(f, inside, c)*free[..., None])
    h = np.array(h); m = (h[:, 0] > 0.5*T*R*R) & (h[:, 1] < 1e-2) & (h[:, 1] > 1e-13)
    if m.sum() < 5: m = (h[:, 1] < 1e-2) & (h[:, 1] > 3e-6)      # fast growth: fit before saturation
    return np.polyfit(h[m, 0], np.log(h[m, 1]), 1)[0]*R*R

if __name__ == "__main__":
    L = int(sys.argv[1]); lams = [float(v) for v in sys.argv[2].split(",")]; R = (L-1)/2 - 0.5
    f, inside, free, pos = planar_pair(L, int(40*R*R))
    print(f"L={L} R={R}: vortices at {pos}  (|r|/R = {[round(np.hypot(p[0], p[1])/R, 3) for p in pos]})", flush=True)
    g = []
    for lam in lams:
        g.append(growth(f.copy(), inside, free, lam, 1.6)); print(f"  lambda={lam:.2f}: growth rate*R^2 = {g[-1]:+.3f}", flush=True)
    g = np.array(g); l = np.array(lams); i = np.nonzero(g > 0)[0]
    if len(i) and i[0] > 0:
        i = i[0]; lc = l[i-1] - g[i-1]*(l[i]-l[i-1])/(g[i]-g[i-1])
        print(f"  lambda_c = {lc:.3f};  effective log range ln(R_eff/a) = pi/(2 sqrt(lc-1)) = {np.pi/2/np.sqrt(lc-1):.2f}  ->  R_eff = {0.27*np.exp(np.pi/2/np.sqrt(lc-1)):.1f} (a=0.27),  R_eff/R = {0.27*np.exp(np.pi/2/np.sqrt(lc-1))/R:.2f}")

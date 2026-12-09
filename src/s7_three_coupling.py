"""Three-coupling triangular Heisenberg model on the sqrt3 x sqrt3 sublattices (A, B, C):
H = J sum_{AB, AC} S.S + J' sum_{BC} S.S  (+ J2 on second neighbours, same sublattice),  g = J'/J.
g < 1/2: collinear ferrimagnet (B, C parallel, A antiparallel).  g > 1/2: coplanar, cos(theta) = 1/(2g)."""
import numpy as np
from scipy.optimize import minimize

NN = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]
NNN = [(1, 1), (-1, -1), (2, -1), (-2, 1), (1, -2), (-1, 2)]

class Lattice:
    def __init__(self, L, g, J2=0.0, J=1.0):
        self.L, self.g, self.J, self.J2 = L, g, J, J2
        i, j = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
        self.x = i + 0.5*j; self.y = np.sqrt(3)/2*j; self.sub = (i - j) % 3
        self.x -= self.x.mean(); self.y -= self.y.mean()
        self.rho = np.hypot(self.x, self.y); self.phi = np.arctan2(self.y, self.x)
        self.Rd = np.sqrt(3)/4*(L-1) - 1.0; self.inside = self.rho <= self.Rd
        Jm = np.array([[0, J, J], [J, 0, g*J], [J, g*J, 0]])
        self.bonds = []
        for (di, dj) in NN + (NNN if J2 else []):
            sh = (-di, -dj); ok = self.inside & np.roll(self.inside, sh, axis=(0, 1))
            c = Jm[self.sub, np.roll(self.sub, sh, axis=(0, 1))] if (di, dj) in NN else J2*np.ones((L, L))
            self.bonds.append((sh, c*ok))

    def ground(self):
        """sublattice directions in the body frame: n = z (collinear axis = -S_A), e = x"""
        c = min(1.0, 1/(2*self.g)); s = np.sqrt(1-c*c)
        return np.array([[0, 0, -1.0], [s, 0, c], [-s, 0, c]])

    def stiffness(self):
        """rigid-twist stiffnesses about e (1), the plane normal (2) and n (3)"""
        S0 = self.ground(); J, Jp = self.J, self.g*self.J; out = []
        for a in range(3):
            k = sum(-Jb*(S0[p] @ S0[q] - S0[p][a]*S0[q][a]) for Jb, p, q in [(J, 0, 1), (J, 0, 2), (Jp, 1, 2)])
            out.append(k/np.sqrt(3))
        return np.array(out)

    def energy(self, S):
        return 0.5*sum((c*np.einsum("...i,...i", S, np.roll(S, sh, axis=(0, 1)))).sum() for sh, c in self.bonds)

    def field(self, S):                                    # -dE/dS
        return -sum(c[..., None]*np.roll(S, sh, axis=(0, 1)) for sh, c in self.bonds)

    def minimise(self, S, free, maxiter=20000, gtol=1e-10):
        idx = np.nonzero(free & self.inside)
        def unpack(x):
            th, ph = x[:len(idx[0])], x[len(idx[0]):]
            T = S.copy(); T[idx] = np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)], -1)
            return T, th, ph
        def fun(x):
            T, th, ph = unpack(x); F = self.field(T)[idx]
            dth = np.stack([np.cos(th)*np.cos(ph), np.cos(th)*np.sin(ph), -np.sin(th)], -1)
            dph = np.stack([-np.sin(th)*np.sin(ph), np.sin(th)*np.cos(ph), 0*th], -1)
            return self.energy(T), -np.concatenate([(F*dth).sum(-1), (F*dph).sum(-1)])
        # rotate to x-polar parametrisation is unnecessary as long as no free spin sits exactly at +-z
        x0 = np.concatenate([np.arccos(np.clip(S[idx][:, 2], -1, 1)), np.arctan2(S[idx][:, 1], S[idx][:, 0])])
        res = minimize(fun, x0, jac=True, method="L-BFGS-B", options=dict(maxiter=maxiter, maxfun=2*maxiter, gtol=gtol, ftol=1e-16, maxcor=30))
        return unpack(res.x)[0], res.fun, np.abs(res.jac).max()

def rotz(S, ang):
    c, s = np.cos(ang), np.sin(ang)
    return np.stack([c*S[..., 0] - s*S[..., 1], s*S[..., 0] + c*S[..., 1], S[..., 2]], -1)

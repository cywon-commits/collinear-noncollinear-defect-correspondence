"""Thermal activation of the n-flip at the core of a 2 pi vortex about n (symmetric-top frame model, rho_n = 1, rho about n = lambda).
Disk L = 42 (rim radius 20) with the rim fixed to Rz(phi); overdamped Langevin (src/langevin_frame.c), dt = 0.05, 4e5 steps.
Observable: P(core n_z < 0), core = r < 2.5.  Arrhenius slope of ln P vs 1/T = activation energy.
Prediction: E = pi rho_n min_beta int_{ln r_c}^{ln R} [beta_s^2 + (1-lambda) sin^2 beta] ds with beta(r_c) = pi/2, beta(R) = 0
(sine-Gordon in s = ln r, solved on the finite disk); it tends to the kink energy 4 pi sqrt(1-lambda) only for ln(R/r_c) sqrt(1-lambda) >> 1.
Needs: gcc -O3 -march=native -o /tmp/langevin_frame ../src/langevin_frame.c -lm.  Run from data/ (mode 'run' regenerates langevin/*.bin)."""
import os, sys, subprocess, numpy as np
from scipy.optimize import minimize
CASES = {0.8: (0.35, 0.45, 0.55), 0.9: (0.3, 0.4, 0.5), 0.95: (0.25, 0.32, 0.4)}
SEED = {0.8: 7, 0.9: 5, 0.95: 7}

def e_min(lam, rc, R=20.0, bc=np.pi/2, N=200):
    k2 = 1 - lam; s = np.linspace(np.log(rc), np.log(R), N); h = s[1] - s[0]
    def E(b):
        bb = np.concatenate([[bc], b, [0.0]]); d = np.diff(bb)/h; m = 0.5*(bb[1:] + bb[:-1])
        return np.pi*np.sum((d**2 + k2*np.sin(m)**2)*h)
    return minimize(E, bc*(1 - (s[1:-1] - s[0])/(s[-1] - s[0])), method="L-BFGS-B").fun

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "run":
        os.makedirs("langevin", exist_ok=True)
        for lam, Ts in CASES.items():
            for T in Ts: subprocess.run(["/tmp/langevin_frame", f"langevin/lw_{lam}_{T}.bin", "42", str(lam), str(T), "0.05", "400000", "25", "2.5", str(SEED[lam])], check=True)
    for lam, Ts in CASES.items():
        P = [np.mean(np.fromfile(f"langevin/lw_{lam}_{T}.bin") < 0) for T in Ts]
        slope = np.polyfit([1/T for T in Ts], np.log(P), 1)[0]
        print(f"lambda={lam}: P(core flipped) = {np.round(P, 4).tolist()}  activation energy {-slope:.2f};  boundary-value prediction "
              f"{e_min(lam, 1.0):.2f} (r_c = 1), {e_min(lam, 1.5):.2f} (r_c = 1.5);  kink 4 pi sqrt(1-lambda) = {4*np.pi*np.sqrt(1-lam):.2f}")

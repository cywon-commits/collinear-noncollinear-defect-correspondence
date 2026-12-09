import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/
import sys, pickle
from s3_bimeron import *
D = float(sys.argv[1]); hx = float(sys.argv[2]); tag = sys.argv[3]
L = 64; K0 = 0.08
rg = np.random.default_rng(0)
n, X, Y = skyrmion(L, 6)
n, _ = relax(n, K0, D, 0.0, 30000)
print(tag, "skyrmion: Q=", round(Qdens(n).sum(), 3), "radius ~", np.sqrt((n[..., 2] < 0).sum()/np.pi).round(2), flush=True)
res = {"sk": n.copy()}
n = n + 0.01*rg.normal(size=n.shape); n /= np.linalg.norm(n, axis=-1, keepdims=True)
snaps = (200, 500, 1000, 2000, 5000, 20000, 60000)
n, out = relax(n, -K0, D, hx, 60000, snaps=snaps)
for t in snaps:
    m = out[t]; print(tag, "t=", t, "Q=%+.3f nz[min,max]=[%.2f,%.2f] <nx>=%.3f" % (Qdens(m).sum(), m[..., 2].min(), m[..., 2].max(), m[..., 0].mean()), flush=True)
res["quench"] = out
n, _ = relax(n, -K0, D, 0.0, 40000)
print(tag, "final hx=0: Q=%+.3f nz[min,max]=[%.2f,%.2f] E-Euni=%.4f" % (Qdens(n).sum(), n[..., 2].min(), n[..., 2].max(), energy(n, -K0, D, 0)+2*J*L*L))
res["final"] = n.copy()
pickle.dump(res, open(f"s3c_{tag}.pkl", "wb"))

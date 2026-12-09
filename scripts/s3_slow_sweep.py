import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/
import sys, pickle
from s3_bimeron import *
D = float(sys.argv[1]); hx = float(sys.argv[2]); tag = sys.argv[3]
L = 64; K0 = 0.08
rg = np.random.default_rng(0)
n, X, Y = skyrmion(L, 5)
n, _ = relax(n, K0, D, 0.0, 20000)
print(tag, "skyrmion: Q=", round(Qdens(n).sum(), 3), "radius ~", np.sqrt((n[..., 2] < 0).sum()/np.pi).round(2), flush=True)
res = {"sk": n.copy()}
n = n + 0.01*rg.normal(size=n.shape); n /= np.linalg.norm(n, axis=-1, keepdims=True)
hist = []
for K in [0.05, 0.03, 0.015, 0.0, -0.015, -0.03, -0.05, -0.08]:
    n, _ = relax(n, K, D, hx, 15000)
    q = Qdens(n)
    hist.append((K, q.sum(), n[..., 2].min(), n[..., 2].max(), n[..., 0].mean(), n[..., 2].mean()))
    print(tag, "K=%+.3f Q=%+.3f nz[min,max]=[%.2f,%.2f] <nx>=%.3f <nz>=%.3f" % hist[-1], flush=True)
    res[K] = n.copy()
n, _ = relax(n, -0.08, D, 0.0, 30000)
print(tag, "final hx=0: Q=%+.3f nz[min,max]=[%.2f,%.2f]" % (Qdens(n).sum(), n[..., 2].min(), n[..., 2].max()))
res["final"] = n.copy(); res["hist"] = hist
pickle.dump(res, open(f"s3_{tag}.pkl", "wb"))

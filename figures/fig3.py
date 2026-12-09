import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/
import pickle, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from s3_bimeron import Qdens
res = pickle.load(open("s3c_b.pkl", "rb"))
for t,v_ in res["quench"].items(): res[t]=v_
L = res["sk"].shape[0]
x = np.arange(L) - (L-1)/2; X, Y = np.meshgrid(x, x, indexing="xy")
def vort(n):
    a = np.arctan2(n[..., 1], n[..., 0])
    w = lambda d: (d + np.pi) % (2*np.pi) - np.pi
    return (w(np.roll(a, -1, 1)-a) + w(np.roll(np.roll(a, -1, 1), -1, 0)-np.roll(a, -1, 1)) + w(np.roll(a, -1, 0)-np.roll(np.roll(a, -1, 1), -1, 0)) + w(a-np.roll(a, -1, 0)))/(2*np.pi)
keys = [("sk", "K=+0.08 (Ising side): skyrmion"), (200, "K→−0.08, t=200"), (500, "t=500"), (2000, "t=2000"), ("final", "K=−0.08 (flopped side), relaxed: bimeron")]
fig, axs = plt.subplots(2, 5, figsize=(22, 9))
for c, (k, lab) in enumerate(keys):
    n = res[k]; q = Qdens(n); v = np.rint(vort(n))
    ax = axs[0, c]; s = 3
    im = ax.imshow(n[..., 2], origin="lower", cmap="RdBu_r", vmin=-1, vmax=1, extent=[x[0], x[-1], x[0], x[-1]])
    ax.quiver(X[::s, ::s], Y[::s, ::s], n[::s, ::s, 0], n[::s, ::s, 1], scale=30, width=0.004)
    ys, xs = np.nonzero(v)
    info = []
    for a, b in zip(ys, xs):
        if k == "sk": continue
        pol = n[a:a+2, b:b+2, 2].mean()
        ax.plot(x[b]+.5, x[a]+.5, "o" if v[a, b] > 0 else "s", mfc="none", mec="lime", ms=13, mew=2)
        info.append(f"w={int(v[a,b]):+d},p={np.sign(pol):+.0f}")
    if k == "sk": info = ["(n_z=0 ring = closed Ising wall)"]
    ax.set_title(f"{lab}\nQ={q.sum():+.2f}   {'  '.join(info)}", fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])
    ax = axs[1, c]
    im = ax.imshow(q, origin="lower", cmap="PiYG", vmin=-abs(q).max(), vmax=abs(q).max(), extent=[x[0], x[-1], x[0], x[-1]])
    ax.set_title("topological charge density q(r)", fontsize=10, pad=3); ax.set_xticks([]); ax.set_yticks([])
    print(k, q.sum(), [(int(a), int(b), int(v[a, b]), float(n[a:a+2, b:b+2, 2].mean().round(2))) for a, b in zip(ys, xs)])
plt.tight_layout(h_pad=2.0); plt.savefig("../figures/fig3_skyrmion_to_bimeron.png", dpi=110)

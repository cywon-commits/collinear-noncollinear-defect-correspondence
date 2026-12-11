"""helpers shared by n9/n10"""
import numpy as np
import n3_dmi_collapse as m

def radius(n):
    """radius of the n_z = 0 contour from the azimuthally averaged profile about the core centre (smooth in M, unlike the area count)."""
    w = np.clip(-n[..., 2], 0, None); cx, cy = (w*m.X).sum()/w.sum(), (w*m.Y).sum()/w.sum()
    rr = np.hypot(m.X - cx, m.Y - cy).ravel(); nz = n[..., 2].ravel(); b = np.arange(0, rr.max(), 0.5)
    k = np.digitize(rr, b); prof = np.array([nz[k == i].mean() if (k == i).any() else np.nan for i in range(1, len(b))]); rc = b[:-1] + 0.25
    i = np.where((prof[:-1] < 0) & (prof[1:] >= 0))[0]
    if len(i) == 0: return 0.0
    i = i[0]; return rc[i] + (0 - prof[i])*(rc[i+1] - rc[i])/(prof[i+1] - prof[i])


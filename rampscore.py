# Fast edge-band score for a RAW+JPEG pair (all four edges).
#   usage: python3 rampscore.py path/to/DSC01234 [more...]   (stem without extension: reads DSC01234.ARW + DSC01234.JPG)
#   A banded A7 V 16:9 + DRO Lv5 frame scores ~10-30 at the bottom edge; the other edges (noise floor) ~1-7.
#   res = log(JPEG_lin) - f(log RAW_lin); f = global tone curve (quantile-binned medians, interior subsample)
#   per edge & column: line fit on d in [160,400) px, ramp A*(1-d/142) fit to the residual on d < 160
#   prints: median|A| (signed median, fraction of columns used) and a knee profile: median |r(d)| at d = 0,50,100,140,200,300 px
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gainmap import raw_quads, jpeg_quads
L = 142.0
rng = np.random.default_rng(0)

def resid_map(arw, jpg):
    R, G, B, s = raw_quads(arw)
    J = jpeg_quads(jpg)
    Yraw = 0.2126*R + 0.7152*G + 0.0722*B
    Yj = 0.2126*J[..., 0] + 0.7152*J[..., 1] + 0.0722*J[..., 2]
    r0, c0 = s.crop_top_margin//2, s.crop_left_margin//2
    hh, ww = Yj.shape
    Yr = Yraw[r0:r0+hh, c0:c0+ww]
    ok = (Yr > 20) & (Yj > 0.003) & (Yj < 0.9)
    lr = np.log(np.maximum(Yr, 1)); lj = np.log(np.maximum(Yj, 1e-4))
    inner = np.zeros_like(ok); inner[200:-200, 200:-200] = True
    sel = np.flatnonzero(ok & inner)
    sel = rng.choice(sel, min(600_000, sel.size), replace=False)
    a, b = lr.ravel()[sel], lj.ravel()[sel]
    o = np.argsort(a); a, b = a[o], b[o]
    ctr = np.array([np.median(c) for c in np.array_split(a, 150)])
    med = np.array([np.median(c) for c in np.array_split(b, 150)])
    f = np.interp(lr, ctr, med)
    return np.where(ok, lj - f, np.nan), lr, (s.crop_width, s.crop_height)

def edge_stats(v, q, smooth_thr=0.3):
    d = 2*np.arange(200) + 1.0
    P, Q = v[:200], q[:200]
    inner = d >= 160
    X = np.stack([np.ones(inner.sum()), d[inner]], 1)
    basis = np.clip(1 - d/L, 0, None)
    cols = np.flatnonzero((np.nanstd(Q, axis=0) < smooth_thr) & (np.isfinite(P).mean(0) > 0.8))
    A = []; R = []
    for j in cols:
        p = P[:, j]; mf = np.isfinite(p); mi = mf & inner
        if mi.sum() < 40: continue
        coef, *_ = np.linalg.lstsq(X[mi[inner]], p[mi], rcond=None)
        r = p - (coef[0] + coef[1]*d)
        mo = mf & (d < 160)
        A.append((basis[mo] @ r[mo]) / (basis[mo] @ basis[mo])); R.append(r)
    if len(A) < 0.03*P.shape[1]: return None
    A = np.array(A); R = np.abs(np.array(R))
    knee = [100*np.nanmedian(R[:, int(x//2)]) for x in (0, 50, 100, 140, 200, 300)]
    return 100*np.median(np.abs(A)), 100*np.median(A), len(A)/P.shape[1], knee

if __name__ == "__main__":
    for stem in sys.argv[1:]:
        try:
            res, lr, geo = resid_map(stem + ".ARW", stem + ".JPG")
        except Exception as e:
            print(stem, "ERR", e, flush=True); continue
        parts = []
        for k, (v, q) in {"bottom": (res[::-1, :], lr[::-1, :]), "top": (res, lr),
                          "left": (res.T, lr.T), "right": (res.T[::-1, :], lr.T[::-1, :])}.items():
            st = edge_stats(v, q)
            parts.append(f"{k}: --" if st is None else
                         f"{k}:{st[0]:5.1f}({st[1]:+5.1f},n={st[2]:.0%}) knee[" + " ".join(f"{x:.1f}" for x in st[3]) + "]")
        print(f"{os.path.basename(os.path.dirname(stem))}/{os.path.basename(stem)} {geo[0]}x{geo[1]}  " + "  ".join(parts), flush=True)

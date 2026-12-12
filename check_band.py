#!/usr/bin/env python3
"""JPEG-only check for the A7 V edge band (no RAW needed).

Usage:  python3 check_band.py IMG1.JPG [IMG2.JPG ...]

Meant for TEST SHOTS of a smooth target (overcast sky, plain wall, defocused) - on ordinary
photos there is usually too little smooth area for a reliable reading (then it says so; use
rampscore.py, which compares against the ARW and works on normal photos).
For each edge (in the stored/sensor orientation, i.e. ignoring the EXIF rotation flag)
it fits a straight line to the brightness profile 160-600 px inside the edge, extrapolates
it to the edge, and reports how far the outermost rows deviate from that line, using only
smooth columns.  The A7 V band shows up as a deviation that starts ~142 px from the
bottom edge and grows linearly to the edge (typically 5-40 %).  Normal photos read ~0-2 %.
"""
import sys
import numpy as np
from PIL import Image

L = 142  # px: where the ramp starts in the 7008x3944 (16:9) JPEGs


def lin_luma(path):
    a = np.asarray(Image.open(path).convert("RGB"), dtype=np.float32) / 255.0
    a = np.where(a <= 0.04045, a / 12.92, ((a + 0.055) / 1.055) ** 2.4)
    return 0.2126 * a[..., 0] + 0.7152 * a[..., 1] + 0.0722 * a[..., 2]


def edge_score(v):
    """v: 2-D array, row 0 = the edge. Returns (median |dev| % at edge, median signed %, used fraction)."""
    depth = 600
    if v.shape[0] < depth + 1:
        return None
    w = v.shape[1] // 16 * 16
    p = np.log(np.maximum(v[:depth, :w], 1e-4)).reshape(depth, -1, 16).mean(axis=2)  # 16-px column bins
    d = np.arange(depth) + 0.5
    inner = d >= 160
    X = np.stack([np.ones(inner.sum()), d[inner]], 1)
    coef, *_ = np.linalg.lstsq(X, p[inner], rcond=None)
    fit_in = X @ coef
    smooth = (p[inner] - fit_in).std(axis=0) < 0.01          # column bins that are smooth 160-600 px in
    if smooth.mean() < 0.20:
        return None
    pred_edge = coef[0] + coef[1] * 4.0                       # extrapolate the line to ~4 px from the edge
    dev = p[:8].mean(axis=0) - pred_edge
    dev = dev[smooth]
    return 100 * np.median(np.abs(dev)), 100 * np.median(dev), smooth.mean()


def main(paths):
    print("file                      size        bottom            top               left              right")
    for path in paths:
        Y = lin_luma(path)
        views = {"bottom": Y[::-1, :], "top": Y, "left": Y.T, "right": Y.T[::-1, :]}
        cells = []
        for k in ("bottom", "top", "left", "right"):
            s = edge_score(views[k])
            cells.append("   (too little smooth area)" if s is None else f"{s[0]:5.1f}% ({s[1]:+5.1f}) n={s[2]:3.0%}")
        name = path.split("/")[-1]
        print(f"{name:<25} {Y.shape[1]*1}x{Y.shape[0]:<6} " + "  ".join(cells))
    print("\nbottom >> other edges (e.g. 5-40 % vs 0-2 %) = band present.  (signed) <0 darker, >0 brighter at the edge.")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    main(sys.argv[1:])

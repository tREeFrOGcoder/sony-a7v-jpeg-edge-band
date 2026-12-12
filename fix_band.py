#!/usr/bin/env python3
"""fix_band.py - repair the Sony A7 V (ILCE-7M5) 16:9 bottom-edge band in in-camera JPEGs, from the JPEG alone.

Usage (needs numpy + jpeglib, see requirements.txt):
    python3 fix_band.py <files or folders> --out DIR [--jobs N] [--dry-run] [--copy-unchanged]

What it does, per 7008x3944 JPEG (other sizes are skipped):
  1. reads the DCT coefficients (jpeglib/libjpeg), decodes only the bottom 244 rows;
  2. estimates the band a(x) from the JPEG itself (staircase signature + smooth-region fit, see docs/technical-notes.md);
  3. if a clear band is found, rescales the LUMA of the last 18 MCU rows (rows 3800-3943) by exp(-a(x) t(y))
     (a linear-light gain for neutral colours), re-quantizes those blocks with the ORIGINAL quantization tables;
     the chroma (Cb/Cr) is left untouched, because the camera's band is luma-only (see _correct_rows);
  4. writes a new file: original header bytes (EXIF/MakerNotes/XMP/MPF/tables) + re-encoded scan + the
     MPF preview (band fixed the same way) with the MPF offsets patched.  Everything above row 3800 is
     byte-identical in the entropy-coded data, so it decodes bit-identically.
Inputs are never modified.  A CSV log of every file is written to DIR/fix_band_log.csv.
"""
import argparse
import csv
import os
import re
import shutil
import struct
import sys
import tempfile
import time
from multiprocessing import Pool

import numpy as np

# ----------------------------------------------------------------------------- geometry of the defect
W_REF, H_REF = 7008, 3944
Y0 = 3800                       # first affected row (an MCU-row boundary: 3800 = 475 * 8)
STEP = 3.5538                   # staircase period in rows (= 7008 / 1972)
G = 16                          # column group width for estimation
NODE = W_REF / 50.0             # node spacing of the smooth a(x) model
A_MAX = 1.0                     # physical bound on |a| (largest seen ~1.0 log units)
GATE = 8                        # minimum number of significant nodes to correct an image at all
EST_ROW0 = 3700                 # estimator reads rows 3700..3943
STEP_SE_SCALE = 1.9             # step-signature SEs are ~1.9x too small (texture is correlated across columns); calibrated on 4:3 controls
SMOOTH_SE_FLOOR = 0.026         # smooth-fit error on natural smooth content (robust SD on controls)
TEX_E1, TEX_E2 = 0.03, 0.15     # texture energy range (robust SD of 1-row log differences) from smooth to textured
TEX_BETA = 1.0                  # step estimates are scaled down by up to 1+TEX_BETA in texture (sharpening/clarity inflate the steps)
TEX_GAMMA = 0.25                # extra relative uncertainty of step estimates in texture

_steps = np.round(Y0 + STEP * np.arange(0, 64))
_steps = _steps[_steps < H_REF]
T_FULL = np.searchsorted(_steps, np.arange(H_REF), side="right") / float(len(_steps))   # t(y), 0..1
# Shape deviations (used only by fix_band_raw.py, measured against the RAW): hat functions of the distance d from the
# bottom edge, peaks every 24 rows (d = 120, 96, ..., 0), all 0 for d >= 144.  Added to a(x) t(y) they let the band
# profile differ from the straight ramp where the RAW shows it does (2026-12-11: the 11.28 hawk series, e.g. DSC09620,
# has an extra step in the first ~40 rows of the band that the ramp alone leaves as a visible line in the sky).
DEV_KNOTS = (120, 96, 72, 48, 24, 0)
DEV_HALF = 24.0
_d_full = (H_REF - 1) - np.arange(H_REF, dtype=float)
DEV_FULL = [np.where(_d_full < H_REF - Y0, np.clip(1 - np.abs(_d_full - k) / DEV_HALF, 0, 1), 0.0) for k in DEV_KNOTS]


# ----------------------------------------------------------------------------- DCT helpers
_n = np.arange(8)
_M = np.sqrt(2 / 8) * np.cos((2 * _n[None, :] + 1) * _n[:, None] * np.pi / 16)
_M[0] /= np.sqrt(2)
_MT = np.ascontiguousarray(_M.T)


def blocks_to_plane(C, q):
    """Dequantize + 8x8 IDCT (orthonormal, = JPEG's) of a block array (rows, cols, 8, 8) -> pixel plane."""
    F = C.astype(np.float64) * q
    X = np.matmul(np.matmul(_MT, F), _M) + 128.0
    br, bc = C.shape[:2]
    return X.transpose(0, 2, 1, 3).reshape(br * 8, bc * 8)


def plane_to_blocks(X, q):
    """8x8 FDCT of a pixel plane + quantization with table q -> int16 block array."""
    br, bc = X.shape[0] // 8, X.shape[1] // 8
    B = (X - 128.0).reshape(br, 8, bc, 8).transpose(0, 2, 1, 3)
    F = np.matmul(np.matmul(_M, np.ascontiguousarray(B)), _MT)
    return np.round(F / q).astype(np.int16)


def ycc_to_lin_luma(Yp, Cb, Cr):
    """JFIF full-range YCbCr (chroma at half horizontal res) -> linear luminance."""
    Cb = np.repeat(Cb, 2, axis=1)[:, :Yp.shape[1]] - 128.0
    Cr = np.repeat(Cr, 2, axis=1)[:, :Yp.shape[1]] - 128.0
    rgb = np.stack([Yp + 1.402 * Cr, Yp - 0.344136 * Cb - 0.714136 * Cr, Yp + 1.772 * Cb], -1)
    v = np.clip(rgb / 255.0, 0, 1)
    lin = np.where(v <= 0.04045, v / 12.92, ((v + 0.055) / 1.055) ** 2.4)
    return 0.2126 * lin[..., 0] + 0.7152 * lin[..., 1] + 0.0722 * lin[..., 2]


# ----------------------------------------------------------------------------- estimator
_ys = np.arange(Y0 + 1, H_REF)
_IS_STEP = T_FULL[_ys] > T_FULL[_ys - 1] + 1e-9
_DSTEP = float(np.mean(T_FULL[_ys][_IS_STEP] - T_FULL[_ys - 1][_IS_STEP]))


def _tukey(r, c=4.685):
    u = np.clip(np.abs(r) / c, 0, 1)
    return (1 - u ** 2) ** 2


def _smooth_fit(P, rows, iters=4):
    t = T_FULL[rows]
    y = (rows - Y0) / 100.0
    X = np.stack([np.ones_like(y), y, t], 1)
    Wt = np.ones_like(P)
    for _ in range(iters):
        XtW = np.einsum("rk,rb->bkr", X, Wt)
        A = np.einsum("bkr,rl->bkl", XtW, X) + np.eye(3)[None] * 1e-9
        coef = np.linalg.solve(A, np.einsum("bkr,rb->bk", XtW, P)[..., None])[..., 0]
        R = P - X @ coef.T
        s = 1.4826 * np.median(np.abs(R), axis=0) + 1e-4
        Wt = _tukey(R / s)
    se = s * np.sqrt(np.maximum(np.linalg.inv(A)[:, 2, 2], 0))
    return coef[:, 2], se, s


def _trimmed(v, frac=0.2):
    v = np.sort(v, axis=1)
    k = int(v.shape[1] * frac)
    core = v[:, k:v.shape[1] - k]
    return core.mean(1), core.std(1) / np.sqrt(core.shape[1]) * 1.25


def _step_fit(L, mode="d1"):
    """Staircase signature per column group.  L: log luminance, rows Y0-1 .. H_REF-1.
    d1: mean first difference at step rows minus at flat rows (trimmed means).
    d2: robust matched filter on the second difference e(y) = d(y) - (d(y-1)+d(y+1))/2, whose signature is
        +a*DSTEP at step rows and -a*DSTEP/2 on the rows next to a step (local gradients cancel)."""
    d = np.diff(L, axis=0)[-len(_ys):]                       # d[i] = L(y) - L(y-1), y = Y0+1 .. H_REF-1
    ng = d.shape[1] // G
    if mode == "d1":
        dg = d[:, :ng * G].reshape(len(_ys), ng, G)
        S = dg[_IS_STEP].transpose(1, 0, 2).reshape(ng, -1)
        F = dg[~_IS_STEP].transpose(1, 0, 2).reshape(ng, -1)
        ms, ses = _trimmed(S)
        mf, sef = _trimmed(F)
        return (ms - mf) / _DSTEP, np.sqrt(ses ** 2 + sef ** 2) / _DSTEP
    e = d[1:-1] - 0.5 * (d[:-2] + d[2:])                      # rows y = Y0+2 .. H_REF-2
    st = _IS_STEP.astype(float)
    h = st[1:-1] - 0.5 * (st[:-2] + st[2:])                   # expected signature (per unit a*DSTEP)
    E = e[:, :ng * G].reshape(len(h), ng, G).transpose(1, 0, 2).reshape(ng, len(h), G)   # groups x rows x cols
    hh = h[None, :, None]
    a = (E * hh).sum((1, 2)) / (hh ** 2).sum() / G / _DSTEP   # LS start
    for _ in range(4):                                       # Tukey IRLS on per-pixel residuals
        R = E - a[:, None, None] * _DSTEP * hh
        s = 1.4826 * np.median(np.abs(R), axis=(1, 2)) + 1e-6
        Wt = _tukey(R / s[:, None, None])
        a = (Wt * E * hh).sum((1, 2)) / ((Wt * hh ** 2).sum((1, 2)) + 1e-12) / _DSTEP
    se = s / np.sqrt((Wt * hh ** 2).sum((1, 2)) + 1e-12) / _DSTEP * 1.2
    return a, se


def _hat(xc, width):
    nodes = np.arange(0, width + NODE / 2, NODE)
    return np.clip(1 - np.abs(xc[:, None] - nodes[None, :]) / NODE, 0, None), nodes


def _fuse(a_g, se_g, xc, width, lam=3.0, ridge=0.05, floor=0.015, iters=4):
    B, nodes = _hat(xc, width)
    n = B.shape[1]
    D = np.diff(np.eye(n), 2, axis=0)
    good = np.isfinite(a_g) & np.isfinite(se_g)
    if good.sum() < 3:
        return np.zeros(n), np.full(n, np.inf)
    w0 = np.where(good, 1.0 / (np.nan_to_num(se_g, nan=1.0) ** 2 + floor ** 2), 0.0)
    al = np.nan_to_num(a_g)
    scale = np.median(w0[good])
    w = w0.copy()
    s = 1.0
    for _ in range(iters):
        A = B.T @ (B * w[:, None]) + lam * scale * (D.T @ D) + ridge * scale * np.eye(n)
        a_n = np.linalg.solve(A, B.T @ (w * al))
        r = (al - B @ a_n) * np.sqrt(w0)
        s = max(1.4826 * np.median(np.abs(r[good])), 1.0)
        w = w0 * _tukey(r / s) * good
    Ainv = np.linalg.inv(A)
    se_n = np.sqrt(np.maximum(np.diag(Ainv @ (B.T @ (B * w[:, None])) @ Ainv), 0)) * s
    return a_n, se_n


def estimate(Ylin, width=W_REF, dark=0.001, smooth_sig=0.015, step_mode="d1"):
    """Ylin: linear luminance of rows EST_ROW0..H_REF-1. Returns a(x) (len width) and diagnostics."""
    rows = np.arange(EST_ROW0, H_REF)
    ng = width // G
    Yg = Ylin[:, :ng * G].reshape(len(rows), ng, G).mean(2)
    P = np.log(np.maximum(Yg, 1e-5))
    a_s, se_s, sig_s = _smooth_fit(P, rows)
    a_t, se_t = _step_fit(np.log(np.maximum(Ylin[rows >= Y0 - 1], 1e-5)), step_mode)
    # texture energy above the band (robust SD of 1-row log differences): adaptive sharpening / clarity inflate the
    # staircase steps in texture (they are 1-row edges), so step estimates are scaled down by k(E) and made less certain
    La = np.log(np.maximum(Ylin[(rows >= EST_ROW0) & (rows < Y0 - 4)], 1e-5))
    dA = np.diff(La, axis=0)[:, :ng * G].reshape(-1, ng, G).transpose(1, 0, 2).reshape(ng, -1)
    E = 1.4826 * np.median(np.abs(dA - np.median(dA, 1, keepdims=True)), 1)
    tex = np.clip((E - TEX_E1) / (TEX_E2 - TEX_E1), 0, 1)
    k = 1 + TEX_BETA * tex
    a_t2 = a_t / k
    se_t2 = np.sqrt((se_t * STEP_SE_SCALE) ** 2 + (TEX_GAMMA * tex * a_t2) ** 2)
    smooth = (sig_s < smooth_sig) & (np.abs(a_s - a_t2) < 3 * se_t + 0.05)
    a_g = np.where(smooth, a_s, a_t2)
    se_g = np.where(smooth, np.sqrt(se_s ** 2 + SMOOTH_SE_FLOOR ** 2), se_t2)
    a_g[Yg.mean(0) < dark] = np.nan                         # near-black: too little signal
    xc = np.arange(ng) * G + G / 2 - 0.5
    a_n, se_n = _fuse(a_g, se_g, xc, width)
    snr2 = (a_n / np.maximum(se_n, 1e-6)) ** 2
    a_ns = np.clip(a_n * snr2 / (1 + snr2), -A_MAX, A_MAX)
    sig = int(np.sum((np.abs(a_n) > 3 * se_n) & (np.abs(a_n) > 0.05)))
    B_full, _ = _hat(np.arange(width, dtype=float), width)
    return B_full @ a_ns, dict(sig_nodes=sig, frac_smooth=float(smooth.mean()))


# ----------------------------------------------------------------------------- JPEG container
def parse_jpeg(b, start=0):
    """Returns (segments [(marker, offset, length)], scan_start, eoi_offset) for the JPEG starting at `start`."""
    if b[start:start + 2] != b"\xff\xd8":
        raise ValueError("not a JPEG (no SOI)")
    i = start + 2
    segs = []
    while True:
        if b[i] != 0xFF:
            raise ValueError("corrupt marker at %d" % i)
        m = b[i + 1]
        if m == 0xFF:
            i += 1
            continue
        L = struct.unpack(">H", b[i + 2:i + 4])[0]
        segs.append((m, i, L))
        if m == 0xDA:
            scan = i + 2 + L
            break
        i += 2 + L
    k = scan
    while True:
        k = b.find(b"\xff", k)
        if k < 0 or k + 1 >= len(b):
            raise ValueError("truncated JPEG (no end-of-image marker)")
        n = b[k + 1]
        if n == 0x00 or 0xD0 <= n <= 0xD7:
            k += 2
            continue
        if n == 0xD9:
            return segs, scan, k
        raise ValueError("unexpected marker 0x%02X inside scan" % n)


def sof_info(b, segs):
    for m, i, L in segs:
        if m in (0xC0, 0xC1, 0xC2):
            seg = b[i + 4:i + 2 + L]
            h, w = struct.unpack(">HH", seg[1:5])
            comps = [(seg[6 + 3 * k], seg[7 + 3 * k] >> 4, seg[7 + 3 * k] & 15) for k in range(seg[5])]
            return m, w, h, comps
    return None, 0, 0, []


def mpf_entries(b, segs):
    """Locate the MPF APP2 and return (base, endian, entry_table_offset, [ (attr,size,offset,d1,d2) ])."""
    for m, i, L in segs:
        if m == 0xE2 and b[i + 4:i + 8] == b"MPF\x00":
            base = i + 8
            e = "<" if b[base:base + 2] == b"II" else ">"
            ifd = base + struct.unpack(e + "I", b[base + 4:base + 8])[0]
            n = struct.unpack(e + "H", b[ifd:ifd + 2])[0]
            for k in range(n):
                tag, typ, cnt, val = struct.unpack(e + "HHII", b[ifd + 2 + 12 * k: ifd + 14 + 12 * k])
                if tag == 0xB002:
                    tab = base + val
                    ents = [struct.unpack(e + "IIIHH", b[tab + 16 * j: tab + 16 * (j + 1)]) for j in range(cnt // 16)]
                    return base, e, tab, ents
    return None


def sony_hidden_info(b, segs):
    """Return (file_pos_of_value, tiff_base, endian, offset, length) for Sony MakerNote tag 0x2044, or None."""
    for m, i, L in segs:
        if m != 0xE1 or b[i + 4:i + 10] != b"Exif\x00\x00":
            continue
        base = i + 10
        e = "<" if b[base:base + 2] == b"II" else ">"
        def ifd_entries(off):
            n = struct.unpack(e + "H", b[base + off:base + off + 2])[0]
            for k in range(n):
                p = base + off + 2 + 12 * k
                tag, typ, cnt = struct.unpack(e + "HHI", b[p:p + 8])
                yield tag, typ, cnt, p + 8
        ifd0 = struct.unpack(e + "I", b[base + 4:base + 8])[0]
        exif = next((struct.unpack(e + "I", b[v:v + 4])[0] for t, _, _, v in ifd_entries(ifd0) if t == 0x8769), None)
        if exif is None:
            return None
        mk = next(((cnt, struct.unpack(e + "I", b[v:v + 4])[0]) for t, _, cnt, v in ifd_entries(exif) if t == 0x927C), None)
        if mk is None:
            return None
        cnt, moff = mk
        start = moff + 12 if b[base + moff:base + moff + 4] == b"SONY" else moff
        for t, typ, c, v in ifd_entries(start):
            if t == 0x2044 and c * 4 == 8:
                vp = base + struct.unpack(e + "I", b[v:v + 4])[0]
                off, ln = struct.unpack(e + "II", b[vp:vp + 8])
                return vp, base, e, off, ln
        return None
    return None


# ----------------------------------------------------------------------------- correction
def _correct_rows(im, a_x, t_rows, br0, extra=None):
    """Scale the LUMA of block rows br0.. of a jpeglib DCT image: Y' -> (Y'+14.025)*k - 14.025 with
    k = exp(-(a(x) t(y) + sum_j c_j(x) f_j(y)) / 2.4) (= a linear-light gain for neutral colours);
    extra = optional list of (c_j(x), f_j rows) shape-deviation terms (fix_band_raw.py).
    Cb/Cr are not touched (their DCT coefficients stay identical): the camera's band changes luma only.
    Until 2026-12-11 the chroma was scaled by k as well (assumed an RGB gain); measured on ~1,300 smooth coloured
    64-px spans in 148 photos, the band moves chroma by 0.07x (Cb) / -0.04x (Cr) of what an RGB gain would, and
    scaling it gave e.g. the blue sky of DSC09620 a yellowish strip."""
    qy = im.qt[0]
    Yp = blocks_to_plane(im.Y[br0:], qy)
    E = np.outer(t_rows, a_x[:Yp.shape[1]])
    for c_x, f_rows in (extra or []):
        E = E + np.outer(f_rows, c_x[:Yp.shape[1]])
    k = np.exp(-E / 2.4)
    Yn = np.clip((Yp + 14.025) * k - 14.025, 0, 255)
    im.Y[br0:] = plane_to_blocks(Yn, qy)


def _reencode_scan(im, tmpdir, name):
    import jpeglib  # noqa: F401  (imported lazily so --help works without it)
    p = os.path.join(tmpdir, name)
    im.write_dct(p)
    nb = open(p, "rb").read()
    os.remove(p)
    _, s0, e0 = parse_jpeg(nb)
    return nb[s0:e0]


def _t_scaled(n_rows, scale, row_offset=0, tmpl=None):
    """Box-average of a row template (default T_FULL) over the footprint of each row of a downscaled image."""
    tmpl = T_FULL if tmpl is None else tmpl
    out = np.zeros(n_rows)
    for r in range(n_rows):
        y = (row_offset + r + (np.arange(8) + 0.5) / 8) / scale
        out[r] = tmpl[np.clip(y.astype(int), 0, H_REF - 1)].mean()
    return out


def fix_preview(pb, a_x, tmpdir, extra=None):
    """Fix the 16:9 MPF preview (e.g. 1920x1080) with the same a(x), t(y) (and extra terms) mapped to its scale."""
    import jpeglib
    segs, s0, e0 = parse_jpeg(pb)
    _, w, h, comps = sof_info(pb, segs)
    if w * 9 != h * 16 or [c[1:] for c in comps] != [(2, 1), (1, 1), (1, 1)]:
        return pb, False
    scale = w / float(W_REF)
    p = os.path.join(tmpdir, "prev.jpg")
    open(p, "wb").write(pb)
    im = jpeglib.read_dct(p)
    os.remove(p)
    br0 = int(np.floor(Y0 * scale / 8))
    t_rows = _t_scaled(h - br0 * 8, scale, br0 * 8)
    xp = (np.arange(w) + 0.5) / scale - 0.5
    a_p = np.interp(xp, np.arange(W_REF), a_x)
    ex = [(np.interp(xp, np.arange(W_REF), c_x), _t_scaled(h - br0 * 8, scale, br0 * 8, f_full))
          for c_x, f_full in (extra or [])]
    _correct_rows(im, a_p, t_rows, br0, ex)
    new_scan = _reencode_scan(im, tmpdir, "prev_out.jpg")
    return pb[:s0] + new_scan + b"\xff\xd9" + pb[e0 + 2:], True


def process(src, dst, dry_run=False, tmpdir=None, estimator=None):
    """estimator: optional callable(Ylin, width) -> (a_x, info) used instead of the JPEG-only estimate()
    (fix_band_raw.py passes one that measures a(x) from the matching ARW)."""
    import jpeglib
    t0 = time.time()
    row = dict(file=src, out="", size="", firmware="", action="", sig_nodes="", a_min="", a_max="", a_absmed="",
               preview="", identical_prefix_bytes="", seconds="", error="")
    try:
        b = open(src, "rb").read()
        segs, s0, e0 = parse_jpeg(b)
        sof, w, h, comps = sof_info(b, segs)
        row["size"] = f"{w}x{h}"
        app1 = b"".join(b[i:i + 2 + L] for m, i, L in segs if m == 0xE1)
        fw = re.search(rb"ILCE-7M5 v[0-9.]+", app1)
        row["firmware"] = fw.group(0).decode() if fw else ""
        if b"ILCE-7M5" not in app1:
            row["action"] = "skip:not-ILCE-7M5"
            return row
        if (w, h) != (W_REF, H_REF) or sof != 0xC0 or [c[1:] for c in comps] != [(2, 1), (1, 1), (1, 1)] \
                or any(m == 0xDD for m, _, _ in segs):
            row["action"] = "skip:not-7008x3944-baseline-422"
            return row
        im = jpeglib.read_dct(src)
        br_est = EST_ROW0 // 8                               # 462 -> rows 3696..
        Yp = blocks_to_plane(im.Y[br_est:], im.qt[0])
        Cb = blocks_to_plane(im.Cb[br_est:], im.qt[1])
        Cr = blocks_to_plane(im.Cr[br_est:], im.qt[1])
        Ylin = ycc_to_lin_luma(Yp, Cb, Cr)[EST_ROW0 - br_est * 8:]
        a_x, info = (estimator or estimate)(Ylin, W_REF)
        row.update(sig_nodes=info["sig_nodes"], a_min=f"{a_x.min():+.3f}", a_max=f"{a_x.max():+.3f}",
                   a_absmed=f"{np.median(np.abs(a_x)):.3f}")
        if info["sig_nodes"] < GATE or np.max(np.abs(a_x)) < 0.02:
            row["action"] = "skip:no-clear-band"
            return row
        if dry_run:
            row["action"] = "would-fix"
            return row
        tmp = tmpdir or os.path.dirname(dst)
        extra = info.get("extra")                            # optional shape-deviation terms (fix_band_raw.py)
        _correct_rows(im, a_x, T_FULL[Y0:], Y0 // 8, [(c_x, f_full[Y0:]) for c_x, f_full in (extra or [])])
        new_scan = _reencode_scan(im, tmp, os.path.basename(dst) + ".tmp.jpg")
        old_scan = b[s0:e0]
        same = 0
        lim = min(len(old_scan), len(new_scan))
        step = 1 << 16
        while same < lim and old_scan[same:same + step] == new_scan[same:same + step]:
            same += step
        same = min(same, lim)
        while same < lim and old_scan[same] == new_scan[same]:
            same += 1
        row["identical_prefix_bytes"] = same
        if same < 0.9 * len(old_scan):                       # sanity: only the tail may change
            raise RuntimeError(f"scan differs too early ({same}/{len(old_scan)} bytes) - refusing to write")
        header = bytearray(b[:s0])
        main_new_len = s0 + len(new_scan) + 2
        tail = b[e0 + 2:]
        mp = mpf_entries(b, segs)
        out_tail = tail
        row["preview"] = "none"
        if mp:
            base, e, tab, ents = mp
            shift = main_new_len - (e0 + 2)                  # how far everything after the main image moves
            out = bytearray()
            pos = e0 + 2
            final = {0: (ents[0][0], main_new_len, 0, ents[0][3], ents[0][4])}
            status = []
            chunks = []                                      # (orig_start, orig_end, new_start) of copied bytes
            for j in sorted(range(1, len(ents)), key=lambda j: ents[j][2]):
                attr, size, off, d1, d2 = ents[j]
                absoff = base + off
                if absoff < pos:
                    raise RuntimeError("unexpected MPF layout")
                chunks.append((pos, absoff, main_new_len + len(out)))
                out += b[pos:absoff]                         # bytes between images (e.g. Sony hidden data)
                sub = b[absoff:absoff + size]
                try:
                    fixed, ok = fix_preview(sub, a_x, tmp, extra)
                except Exception:
                    fixed, ok = sub, False
                status.append("fixed" if ok else "kept")
                final[j] = (attr, len(fixed), absoff + shift - base, d1, d2)
                out += fixed
                shift += len(fixed) - size
                pos = absoff + size
            chunks.append((pos, len(b), main_new_len + len(out)))
            out += b[pos:]
            out_tail = bytes(out)
            hid = sony_hidden_info(b, segs)
            if hid:
                vp, tbase, he, hoff, hlen = hid
                absp = tbase + hoff
                for o0, o1, n0 in chunks:
                    if o0 <= absp < o1:
                        struct.pack_into(he + "I", header, vp, n0 + (absp - o0) - tbase)
                        break
            for j, ent in final.items():
                struct.pack_into(e + "IIIHH", header, tab + 16 * j, *ent)
            row["preview"] = "+".join(status) or "none"
        data = bytes(header) + new_scan + b"\xff\xd9" + out_tail
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        part = dst + ".part"
        with open(part, "wb") as f:
            f.write(data)
        shutil.copystat(src, part)
        os.replace(part, dst)
        row["out"] = dst
        row["action"] = "fixed"
        return row
    except Exception as ex:                                   # log and continue with the next file
        row["action"] = "error"
        row["error"] = f"{type(ex).__name__}: {ex}"
        return row
    finally:
        row["seconds"] = f"{time.time() - t0:.2f}"


# ----------------------------------------------------------------------------- CLI
def collect(paths, recursive):
    out = []
    for p in paths:
        p = os.path.abspath(p)
        if os.path.isdir(p):
            if recursive:
                for root, dirs, files in os.walk(p):
                    dirs[:] = [d for d in dirs if not d.startswith((".", "_"))]
                    out += [(os.path.join(root, f), p) for f in sorted(files)
                            if f.lower().endswith((".jpg", ".jpeg")) and not f.startswith("._")]
            else:
                out += [(os.path.join(p, f), p) for f in sorted(os.listdir(p))
                        if f.lower().endswith((".jpg", ".jpeg")) and not f.startswith("._")]
        elif os.path.isfile(p):
            out.append((p, os.path.dirname(p)))
    return out


def _work(args):
    src, dst, dry, copy_unchanged = args
    tmpdir = tempfile.mkdtemp(prefix="fixband_")
    try:
        r = process(src, dst, dry_run=dry, tmpdir=tmpdir)
        if copy_unchanged and not dry and r["action"].startswith("skip"):
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(src, dst)
            r["out"] = dst
            r["action"] += "+copied"
        return r
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+", help="JPEG files and/or folders")
    ap.add_argument("--out", required=True, help="output folder (must differ from the input folders)")
    ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--dry-run", action="store_true", help="only estimate and log, write no images")
    ap.add_argument("--recursive", "-r", action="store_true", help="descend into sub-folders (skips . and _ folders)")
    ap.add_argument("--copy-unchanged", action="store_true", help="also copy files that need no fix into --out")
    ap.add_argument("--overwrite", action="store_true", help="replace existing files in --out")
    a = ap.parse_args()
    out_root = os.path.abspath(a.out)
    items = collect(a.inputs, a.recursive)
    if not items:
        sys.exit("no JPEG files found")
    jobs = []
    for src, root in items:
        rel = os.path.relpath(src, root) if len(a.inputs) == 1 and os.path.isdir(a.inputs[0]) else os.path.basename(src)
        dst = os.path.join(out_root, rel)
        if os.path.realpath(dst) == os.path.realpath(src):
            sys.exit(f"refusing to overwrite the input: {src}")
        if os.path.exists(dst) and not a.overwrite and not a.dry_run:
            continue
        jobs.append((src, dst, a.dry_run, a.copy_unchanged))
    os.makedirs(out_root, exist_ok=True)
    log_path = os.path.join(out_root, "fix_band_dryrun.csv" if a.dry_run else "fix_band_log.csv")
    fields = ["file", "out", "size", "firmware", "action", "sig_nodes", "a_min", "a_max", "a_absmed", "preview",
              "identical_prefix_bytes", "seconds", "error"]
    t0 = time.time()
    counts = {}
    with open(log_path, "a", newline="") as fh, Pool(a.jobs) as pool:
        wr = csv.DictWriter(fh, fieldnames=fields)
        if fh.tell() == 0:
            wr.writeheader()
        for n, r in enumerate(pool.imap_unordered(_work, jobs), 1):
            wr.writerow(r)
            fh.flush()
            key = r["action"].split(":")[0]
            counts[key] = counts.get(key, 0) + 1
            el = time.time() - t0
            eta = el / n * (len(jobs) - n)
            sys.stderr.write(f"\r[{n}/{len(jobs)}] {el:6.0f}s elapsed, ETA {eta:5.0f}s  " +
                             "  ".join(f"{k}={v}" for k, v in sorted(counts.items())) + "   ")
            sys.stderr.flush()
    sys.stderr.write("\n")
    print(f"done: {len(jobs)} files in {time.time() - t0:.0f}s  " + "  ".join(f"{k}={v}" for k, v in sorted(counts.items())))
    print(f"log: {log_path}")


if __name__ == "__main__":
    main()

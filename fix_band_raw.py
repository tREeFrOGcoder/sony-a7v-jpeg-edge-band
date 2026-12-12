#!/usr/bin/env python3
"""fix_band_raw.py - RAW-assisted repair of the Sony A7 V 16:9 bottom-edge band.

Same output format as fix_band.py (only rows 3800-3943 of the main image and the band rows of the MPF preview
change; EXIF/MakerNotes/XMP/MPF/Sony hidden data are copied, offsets patched), but the band a(x) is MEASURED
from the matching ARW (the RAW is clean) instead of being estimated from the JPEG.  Use it when the ARW is
available: it also handles dark / textured photos that fix_band.py skips or only partly corrects.

Usage (needs numpy, pillow, rawpy, jpeglib, see requirements.txt):
    python3 fix_band_raw.py <JPEG files or folders> --out DIR [--raw-root DIR] [--copy-unchanged]

ARW lookup per JPEG: same folder, then (if --raw-root is given) <raw-root>/<name>.ARW and
<raw-root>/<YYYY.MM.DD of DateTimeOriginal>/<name>.ARW (RAWs are only read).  No ARW -> skip:no-arw (never a silent fallback
to the JPEG-only estimate).  Inputs are never modified.  Log: DIR/fix_band_raw_log.csv.
"""
import argparse
import csv
import os
import shutil
import sys
import tempfile
import time
from multiprocessing import Pool

import warnings

import numpy as np

warnings.simplefilter("ignore", getattr(getattr(np, "exceptions", np), "RankWarning", Warning))
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fix_band as fb  # noqa: E402

DEFAULT_RAW_ROOT = None          # optional folder that holds the ARW files (see find_arw)
GROUP = fb.G // 2               # 16 px column groups = 8 quads, same grouping as fix_band
CELL_Q = 2                      # cell = 2 quad rows x 8 quad cols = 4 x 16 px (averaged in linear light: less RAW noise)
D_MAX = 400                     # px above the bottom edge used per column group
REF = (144, 320)                # reference rows (px from the bottom) for the local linear trend; the band is d < 144
STRIP_G = 9                     # column groups per local tone-curve fit (~144 px, about one DRO grid cell)
SE_SCALE = 1.0                  # multiplier on the per-group standard error (calibrated on band-free controls)
MISMATCH_SD = 0.25              # median tone-fit residual SD above this -> ARW is not this JPEG's RAW
DEV_S_MAX = 0.008               # shape deviations only from groups whose stage-2 residual scale is below this (smooth
                                # content; sky in DSC09620 ~0.002-0.004, textured DSC09681 0.02-0.05)
DEV_MAX = 0.08                  # a group whose deviations exceed this is a model failure (e.g. DSC09668's corner, where
                                # the edge cells are black and a*t itself is off): it keeps a*t only.  Intended
                                # deviations are small: DSC09620's sky <= 0.045
DEV_FLOOR = 0.004               # error floor for the shape deviations (RAW-measured; in smooth areas SE ~ 0.001-0.003)
MED_GATE = 0.05                 # median |a(x)| needed to correct at all: band-free controls (textured 4:3, DRO Auto)
                                # measured <= 0.035, banded 16:9 + DRO Lv5 frames >= 0.068 (2026-12-11, n = 13 / 12)


def t_of_d(d):
    """Band template by distance from the bottom edge (px): 1 at the edge, 0 for d >= 144 (staircase, like fix_band)."""
    d = np.asarray(d)
    return np.where(d <= fb.H_REF - 1, fb.T_FULL[np.clip(fb.H_REF - 1 - d, 0, fb.H_REF - 1)], 0.0)


def dev_of_d(d):
    """Shape-deviation basis by distance from the bottom edge: one row per fix_band.DEV_FULL hat."""
    d = np.asarray(d)
    idx = np.clip(fb.H_REF - 1 - d, 0, fb.H_REF - 1)
    return np.stack([np.where(d <= fb.H_REF - 1, f[idx], 0.0) for f in fb.DEV_FULL])


def find_arw(jpg, raw_root):
    stem = os.path.splitext(os.path.basename(jpg))[0]
    for ext in (".ARW", ".arw"):
        p = os.path.join(os.path.dirname(jpg), stem + ext)
        if os.path.isfile(p):
            return p
    if raw_root:
        for ext in (".ARW", ".arw"):
            p = os.path.join(raw_root, stem + ext)
            if os.path.isfile(p):
                return p
        from PIL import Image
        dto = Image.open(jpg).getexif().get_ifd(0x8769).get(0x9003)      # DateTimeOriginal "YYYY:MM:DD hh:mm:ss"
        if dto:
            day = dto[:10].replace(":", ".")
            for ext in (".ARW", ".arw"):
                p = os.path.join(raw_root, day, stem + ext)
                if os.path.isfile(p):
                    return p
    return None


def _irls(X, y, iters=6):
    """Robust (Tukey) LS; returns coef, robust residual scale, covariance (unscaled)."""
    w = np.ones(len(y))
    for _ in range(iters):
        Xw = X * w[:, None]
        A = X.T @ Xw + 1e-9 * np.eye(X.shape[1])
        coef = np.linalg.solve(A, Xw.T @ y)
        r = y - X @ coef
        s = max(1.4826 * np.median(np.abs(r)), 1e-3)
        w = fb._tukey(r / s)
    return coef, s, np.linalg.inv(A)


def luma_pair(jpg, arw, rows=D_MAX):
    """Bottom `rows` px on the 2x2-Bayer-quad grid: RAW linear luminance, the JPEG's linear luminance (sRGB-decoded,
    as validated in October / by fix_band_raw v1) and the JPEG's luma Y' (0..255, from the DCT data), per quad."""
    import jpeglib
    from gainmap import raw_quads, jpeg_quads
    R, G_, B, s = raw_quads(arw)
    r0, c0 = s.crop_top_margin // 2, s.crop_left_margin // 2
    J = jpeg_quads(jpg)
    hh, ww = J.shape[:2]
    Yl = (0.2126 * J[..., 0] + 0.7152 * J[..., 1] + 0.0722 * J[..., 2])[hh - rows // 2:]
    im = jpeglib.read_dct(jpg)
    H = im.height
    br0 = (H - rows) // 8
    r_off = (H - rows) - br0 * 8
    Yp = fb.blocks_to_plane(im.Y[br0:], im.qt[0])[r_off:r_off + rows]
    Yy = Yp[:, :ww * 2].reshape(rows // 2, 2, ww, 2).mean((1, 3))
    Yr = (0.2126 * R + 0.7152 * G_ + 0.0722 * B)[r0 + hh - rows // 2:r0 + hh, c0:c0 + ww]
    if Yr.shape != Yl.shape or Yy.shape != Yl.shape:
        raise RuntimeError(f"RAW crop {Yr.shape} != JPEG quads {Yl.shape} / {Yy.shape}")
    return Yr, Yl, Yy


def measure_band(jpg, arw):
    """Band per 16-px column group, measured against the RAW.
    1. bottom 400 px averaged into 4x16 px cells: RAW linear luminance, JPEG linear luminance and JPEG luma Y';
    2. stage 1 (the validated model): per ~144 px strip a cubic tone curve log RAW -> log JPEG luminance fitted on
       reference cells (d >= 144 px); per group the residual is fitted robustly as c0 + c1*d + a*t(d) over the band
       cells and the reference cells d in [144, 320)  (t = the 144-row staircase ramp);
    3. stage 2, smooth groups only: the same on 2.4*log(Y'+14.025) (the luma the fix actually scales; the band is
       luma-only), r(d) - a*t(d) fitted with its own trend + the shape-deviation hats (fix_band.DEV_FULL, peaks every
       24 rows; 0 on the reference cells, so this trend comes from d >= 144 only).  The hats take what the band needs
       beyond a*t: a profile that is not a straight ramp, and the luma-vs-luminance difference of coloured content.
       Groups whose stage-2 residual scale is >= DEV_S_MAX (texture) or with any |deviation| > DEV_MAX (model
       failure) keep NaN: there the fix is a*t alone.
    Returns dict(a_g, se_a, dev_g (K x ng), se_dev, s_dev, fit_sd): NaN where unmeasurable."""
    Yr, Yl, Yy = luma_pair(jpg, arw)
    _, ww = Yl.shape
    ng = ww // GROUP
    nq = D_MAX // 2
    yr, yj, yy = Yr[:, :ng * GROUP], Yl[:, :ng * GROUP], Yy[:, :ng * GROUP]
    ok = (yr > 20) & (yj > 0.003) & (yj < 0.9)
    shp = (nq // CELL_Q, CELL_Q, ng, GROUP)
    cnt = ok.reshape(shp).sum((1, 3))
    Rc = np.where(ok, yr, 0).reshape(shp).sum((1, 3)) / np.maximum(cnt, 1)
    Jc = np.where(ok, yj, 0).reshape(shp).sum((1, 3)) / np.maximum(cnt, 1)
    Yc = np.where(ok, yy, 0).reshape(shp).sum((1, 3)) / np.maximum(cnt, 1)
    valid = cnt >= (CELL_Q * GROUP) // 2
    lr, lj = np.log(np.maximum(Rc, 1)), np.log(np.maximum(Jc, 1e-4))
    ly = 2.4 * np.log(Yc + 14.025)
    d_px = (D_MAX - 1) - np.arange(D_MAX)                     # distance from the bottom, per px row of the strip
    d_cell = d_px.reshape(-1, 2 * CELL_Q).mean(1)
    t_cell = t_of_d(d_px).reshape(-1, 2 * CELL_Q).mean(1)
    dev_cell = dev_of_d(d_px).reshape(len(fb.DEV_FULL), -1, 2 * CELL_Q).mean(2)     # K x cells
    ref = (d_cell >= REF[0]) & (d_cell < REF[1])
    inb = t_cell > 0
    use = inb | ref
    X = np.stack([np.ones(use.sum()), d_cell[use] / 100.0, t_cell[use]], 1)
    D = dev_cell[:, use].T                                     # cells(use) x K
    K = D.shape[1]
    a = np.full(ng, np.nan); se_a = np.full(ng, np.nan)
    dv = np.full((K, ng), np.nan); se_dv = np.full((K, ng), np.nan); s_dv = np.full(ng, np.nan)
    fit_sd = []
    for g0 in range(0, ng, STRIP_G):
        gs = slice(g0, min(ng, g0 + STRIP_G))
        m = valid[:, gs] & (d_cell >= REF[0])[:, None]
        if m.sum() < 60:
            continue
        xu, yu = lr[:, gs][m], lj[:, gs][m]
        mu_, sd_ = xu.mean(), max(xu.std(), 1e-3)
        deg = 3 if sd_ > 0.15 else 1                           # narrow brightness range: a line is enough
        c = np.polyfit((xu - mu_) / sd_, yu, deg)
        cy = np.polyfit((xu - mu_) / sd_, ly[:, gs][m], deg)  # same curve in the luma domain (stage 2)
        ru = yu - np.polyval(c, (xu - mu_) / sd_)
        fit_sd.append(1.4826 * np.median(np.abs(ru - np.median(ru))))
        lo, hi = np.quantile(xu, [0.01, 0.99])
        lo, hi = lo - 0.1, hi + 0.1                            # don't trust f far outside what it was fitted on
        for gi in range(gs.start, gs.stop):
            res = lj[:, gi] - np.polyval(c, (lr[:, gi] - mu_) / sd_)
            mg = (valid[:, gi] & (lr[:, gi] > lo) & (lr[:, gi] < hi))[use]
            if mg[inb[use]].sum() < 12 or mg[~inb[use]].sum() < 15:
                continue
            coef, s1, cov = _irls(X[mg], res[use][mg])
            a[gi] = coef[2]
            se_a[gi] = SE_SCALE * s1 * np.sqrt(cov[2, 2])
            # stage 2: residual after a*t, refitted with its own trend + the hats.  The hats are 0 on the reference
            # cells, so this trend is set by d >= 144 alone (in stage 1 an unmodelled shape can tilt the trend and
            # hide part of the band); the hats then take whatever the band region needs beyond a*t.
            resy = ly[:, gi] - np.polyval(cy, (lr[:, gi] - mu_) / sd_)
            r2 = (resy[use] - a[gi] * X[:, 2])[mg]
            X2 = np.column_stack([X[mg, :2], D[mg]])
            cf2, s2, cov2 = _irls(X2, r2)
            s_dv[gi] = s2
            if s2 < DEV_S_MAX and np.max(np.abs(cf2[2:])) <= DEV_MAX:   # smooth content only: in texture the RAW-vs-JPEG
                dv[:, gi] = cf2[2:]                            # residual follows the content (clarity/sharpening),
                se_dv[:, gi] = SE_SCALE * s2 * np.sqrt(np.diag(cov2)[2:])   # and shape errors are invisible there
    return dict(a_g=a, se_a=se_a, dev_g=dv, se_dev=se_dv, s_dev=s_dv,
                fit_sd=(float(np.median(fit_sd)) if fit_sd else np.nan))


def measure_a(jpg, arw):
    """Backward-compatible wrapper: (a_g, se_a, fit_sd)."""
    m = measure_band(jpg, arw)
    return m["a_g"], m["se_a"], m["fit_sd"]


def a_from_groups(a_g, se_g, width=fb.W_REF, floor=0.015):
    """Fuse group measurements into the same smooth node model fix_band uses (hat basis, ~140 px nodes), then shrink
    each node by its SNR.  Used for a(x) (floor 0.015, as validated) and the shape deviations (DEV_FLOOR)."""
    xc = np.arange(len(a_g)) * fb.G + fb.G / 2 - 0.5
    a_n, se_n = fb._fuse(a_g, se_g, xc, width, floor=floor)
    snr2 = (a_n / np.maximum(se_n, 1e-6)) ** 2
    a_ns = np.clip(a_n * snr2 / (1 + snr2), -fb.A_MAX, fb.A_MAX)
    sig = int(np.sum((np.abs(a_n) > 3 * se_n) & (np.abs(a_n) > 0.05)))
    B_full, _ = fb._hat(np.arange(width, dtype=float), width)
    return B_full @ a_ns, sig


def _work(args):
    src, dst, raw_root, copy_unchanged = args
    t0 = time.time()
    extra = dict(arw="", measured_frac="", tone_fit_sd="", dev_absmax="")
    tmpdir = tempfile.mkdtemp(prefix="fixbandraw_")
    try:
        from PIL import Image
        with Image.open(src) as im:
            size = im.size
        arw = find_arw(src, raw_root) if size == (fb.W_REF, fb.H_REF) else None
        if size != (fb.W_REF, fb.H_REF):
            r = dict(file=src, size=f"{size[0]}x{size[1]}", action="skip:not-7008x3944")
        elif not arw:
            r = dict(file=src, action="skip:no-arw")
        else:
            extra["arw"] = arw
            try:
                m = measure_band(src, arw)
                fit_sd = m["fit_sd"]
                extra["measured_frac"] = f"{np.isfinite(m['a_g']).mean():.2f}"
                extra["tone_fit_sd"] = f"{fit_sd:.3f}"
                if not np.isfinite(fit_sd) or fit_sd > MISMATCH_SD:
                    r = dict(file=src, action="skip:arw-mismatch-or-unmeasurable")
                else:
                    a_x, sig = a_from_groups(m["a_g"], m["se_a"])
                    terms = [(a_from_groups(m["dev_g"][j], m["se_dev"][j], floor=DEV_FLOOR)[0], fb.DEV_FULL[j])
                             for j in range(len(fb.DEV_FULL))]
                    extra["dev_absmax"] = f"{max(np.abs(c).max() for c, _ in terms):.3f}"
                    if np.median(np.abs(a_x)) < MED_GATE:
                        sig = 0                                # too weak to be the band: process() logs a skip
                    r = fb.process(src, dst, tmpdir=tmpdir,
                                   estimator=lambda _Ylin, _w: (a_x, dict(sig_nodes=sig, extra=terms)))
            except Exception as ex:
                r = dict(file=src, action="error", error=f"{type(ex).__name__}: {ex}")
        if copy_unchanged and r["action"].startswith("skip"):
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(src, dst)
            r["out"] = dst
            r["action"] += "+copied"
        r.update(extra)
        r["seconds"] = f"{time.time() - t0:.2f}"
        return r
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+", help="JPEG files and/or folders")
    ap.add_argument("--out", required=True, help="output folder (must differ from the input folders)")
    ap.add_argument("--raw-root", default=DEFAULT_RAW_ROOT, help="folder with the ARW files when they are not next to the JPEGs: <name>.ARW or <YYYY.MM.DD>/<name>.ARW")
    ap.add_argument("--jobs", type=int, default=3, help="parallel files (each holds a full RAW in memory)")
    ap.add_argument("--recursive", "-r", action="store_true", help="descend into sub-folders (skips . and _ folders)")
    ap.add_argument("--copy-unchanged", action="store_true", help="also copy files that need no fix into --out")
    ap.add_argument("--overwrite", action="store_true", help="replace existing files in --out")
    a = ap.parse_args()
    out_root = os.path.abspath(a.out)
    items = fb.collect(a.inputs, a.recursive)
    if not items:
        sys.exit("no JPEG files found")
    jobs = []
    for src, root in items:
        rel = os.path.relpath(src, root) if len(a.inputs) == 1 and os.path.isdir(a.inputs[0]) else os.path.basename(src)
        dst = os.path.join(out_root, rel)
        if os.path.realpath(dst) == os.path.realpath(src):
            sys.exit(f"refusing to overwrite the input: {src}")
        if os.path.exists(dst) and not a.overwrite:
            continue
        jobs.append((src, dst, a.raw_root, a.copy_unchanged))
    os.makedirs(out_root, exist_ok=True)
    log_path = os.path.join(out_root, "fix_band_raw_log.csv")
    fields = ["file", "out", "size", "firmware", "action", "sig_nodes", "a_min", "a_max", "a_absmed", "preview",
              "identical_prefix_bytes", "arw", "measured_frac", "tone_fit_sd", "dev_absmax", "seconds", "error"]
    counts = {}
    t0 = time.time()
    with open(log_path, "a", newline="") as fh, Pool(a.jobs) as pool:
        wr = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        if fh.tell() == 0:
            wr.writeheader()
        for n, r in enumerate(pool.imap_unordered(_work, jobs), 1):
            wr.writerow(r)
            fh.flush()
            key = r["action"].split(":")[0]
            counts[key] = counts.get(key, 0) + 1
            print(f"[{n}/{len(jobs)}] {os.path.basename(r['file'])}: {r['action']}"
                  + (f"  ({r['error']})" if r.get("error") else ""), flush=True)
    print(f"done: {len(jobs)} files in {time.time() - t0:.0f}s  " + "  ".join(f"{k}={v}" for k, v in counts.items()))
    print(f"log: {log_path}")


if __name__ == "__main__":
    main()

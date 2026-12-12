# Compare in-camera JPEG against the RAW it came from: effective gain = linear(JPEG) / linear(RAW),
# computed on 2x2 Bayer quads so no demosaic is involved.
import sys, numpy as np, rawpy
from PIL import Image

def srgb_to_lin(v):
    v = v / 255.0
    return np.where(v <= 0.04045, v / 12.92, ((v + 0.055) / 1.055) ** 2.4)

def raw_quads(path):
    with rawpy.imread(path) as r:
        raw = r.raw_image.astype(np.float32)
        pat = r.raw_pattern
        blk = np.array(r.black_level_per_channel, np.float32)
        wb = np.array(r.camera_whitebalance, np.float32)
        s = r.sizes
    q = {}
    for dy in (0, 1):
        for dx in (0, 1):
            c = int(pat[dy][dx])
            q[c] = raw[dy::2, dx::2] - blk[c]
    R = q[0] * wb[0] / wb[1]
    G = (q[1] + q[3]) / 2
    B = q[2] * wb[2] / wb[1]
    return R, G, B, s

def jpeg_quads(path):
    a = np.asarray(Image.open(path).convert('RGB'), dtype=np.float32)
    lin = srgb_to_lin(a)
    H, W = lin.shape[:2]
    lin = lin[:H//2*2, :W//2*2].reshape(H//2, 2, W//2, 2, 3).mean(axis=(1, 3))
    return lin


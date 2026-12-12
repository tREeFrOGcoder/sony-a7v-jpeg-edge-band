# Original files from the camera

Straight out of a Sony α7 V (ILCE-7M5, firmware 1.00): not edited, not re-saved, full EXIF.

| File | Where to look | Exposure |
|---|---|---|
| `DSC08208.JPG` + `DSC08208.ARW` | **Bottom edge** of the grey sky: darker on the left and in the middle, lighter on the right | 2026-09-27, 180 mm, f/3.5, 1/1600 s, ISO 160 |
| `DSC09620.JPG` | Vertical shot, so on screen it is the **right edge**. In the blue sky: lighter patches along the edge, starting at a sharp line 144 px in | 2026-11-28, 180 mm, f/4, 1/1000 s, ISO 200 |
| `DSC09786.JPG` | **Bottom edge**, in the out-of-focus background: darker, strongest in the right half | 2026-12-06, 180 mm, f/4.5, 1/4000 s, ISO 200 |

**Settings of all three:**
- Aspect ratio 16:9, DRO Lv5, RAW + JPEG (Extra Fine).
- Creative Look ST with Clarity +1.
- Tamron 70-180mm F2.8 Di III VXD G2.

**How to see it:**
- Zoom in on the last 150 pixel rows. Raising the contrast (levels or curves) makes it obvious.
- Or measure it, from the main folder of this repository:

```bash
python3 check_band.py samples/DSC08208.JPG        # bottom about 16 %, the other edges 1–2 %
python3 check_band.py samples/DSC09620.JPG        # bottom about 10 %, the other edges 1 %
python3 rampscore.py samples/DSC08208             # with the RAW: bottom about 16, the other edges below 1
```

`check_band.py` can't measure DSC09786, because too little of its edge is smooth. `fix_band.py` repairs all three:

```bash
python3 fix_band.py samples/ --out fixed/
```

**Checksums:** `cd samples && shasum -a 256 -c SHA256SUMS`.

**License:** the photos are © 2026 tREeFrOGcoder. You may use them to study, test or report on this issue, with credit. Please ask first for any other use.

# Sony α7 V (ILCE-7M5): a band along the bottom edge of in-camera JPEGs (16:9 + DRO)

**What happens.** In-camera JPEGs from the Sony α7 V shot at **aspect ratio 16:9 with DRO Lv5** carry a brightness error in the **last 144 pixel rows of the frame**.
- The error is strongest at the very edge, up to about −40 % / +45 %.
- It varies along the edge, so it shows as dark smudges and bright patches along the bottom of landscape shots, or along the right edge of vertical shots.

**Where it is and isn't.**
- The **RAW data is clean**.
- The full-size JPEG preview embedded in the ARW has the same band.
- 4:3 frames don't show it.

**What this repository has.**
- The measurements.
- A way to check your own photos.
- Two tools that repair affected JPEGs. They touch only those 144 rows and keep all metadata.
- [Original files straight from the camera](samples/), one of them with its RAW.

Found, measured and documented by [@tREeFrOGcoder](https://github.com/tREeFrOGcoder), first noticed in October 2026. Not acknowledged by Sony as of December 2026.

![DSC08208: the frame, the bottom strip at normal contrast, at contrast ×6, and the same strip rendered from the RAW](figures/what_it_looks_like.png)

*DSC08208 (16:9, DRO Lv5, firmware 1.00).*
- *A: the frame.*
- *B: the bottom 600 px at normal contrast.*
- *C: the same strip at contrast ×6. The band starts 142–144 px above the edge: darker on the left and centre, brighter on the right.*
- *D: the same strip rendered from the camera's own RAW data, with the same tone curve. There is no band.*

## At a glance

| | |
|---|---|
| Camera | Sony α7 V (ILCE-7M5) |
| Firmware | seen on **1.00**. 1.01 (2026-02) and 2.00 (2026-05) exist. Their release notes don't mention it. **2.00 not tested yet** |
| Settings that show it | Aspect ratio **16:9** (JPEG 7008 × 3944) + **DRO Lv5**. My frames also had Creative Look ST/NT with **Clarity +1** |
| Settings that don't | **4:3**: 0 of 23 frames, with DRO Lv5 or DRO Auto. 16:9 in Intelligent Auto (DRO Auto, Creative Look off): no clear band, a faint ramp in a few frames |
| Not tested | 3:2, 1:1, DRO Lv1–4, 16:9 with Clarity 0, HEIF |
| Where | The last 144 rows of the stored image (rows 3800–3943). In landscape shots that is the **bottom edge**. In my vertical shots (Orientation = *Rotate 270 CW*) it is the **right edge**; turned the other way it would be the left edge |
| Size | Up to about −40 % / +45 % brightness at the edge, varying slowly along it |
| Which files | In-camera JPEG, its 1920 × 1080 MPF preview, and the full-size JPEG preview inside the ARW. **The RAW sensor data is clean** |
| Lenses | Tamron 70-180mm F2.8 G2 and Sony FE 24-70mm F2.8 GM II, so it is not the lens |
| How often | I shot about 4,400 frames at 16:9 + DRO Lv5 from July to December 2026. Of the sampled frames I could measure, 19 of 20 clearly have it: 11 of 11 from Jul–Sep and 8 of 9 from Oct–Dec (the 9th was too busy to call) |
| Deterministic | Two frames of the same scene 0.43 s apart have the same error profile along the edge (r = 0.96) |

You see it where the bottom of the frame is smooth: sky, water, walls, out-of-focus backgrounds. In busy texture it is hard to see, but it is still there.

## Hardware and settings

For anyone who wants to reproduce it. These settings are recorded in the EXIF. They were the same in all 26 frames I checked (16:9 + DRO Lv5, July to December), apart from the lens and the look:

| | |
|---|---|
| Body | Sony α7 V (ILCE-7M5), firmware 1.00 |
| Lenses | Tamron 70-180mm F2.8 Di III VXD G2 (lens firmware 01.000), Sony FE 24-70mm F2.8 GM II (02.000) |
| File format | RAW + JPEG: lossless compressed ARW (6.0) and Extra Fine JPEG, sRGB |
| Aspect ratio | **16:9** |
| D-Range Optimizer | **Lv5** |
| Creative Look | ST, some frames NT. Sharpness 4, Sharpness Range 3, Clarity 1, everything else 0 |
| Lens compensation | Shading Auto, chromatic aberration Auto, distortion Off |
| Noise reduction | High ISO NR Normal |
| Exposure | Manual, ISO 160–500 in the September–December frames |

**Steps:**
1. Set the aspect ratio to 16:9, DRO to Lv5, and the file format to RAW + JPEG.
2. Fill the bottom of the frame with something smooth: an overcast sky, a plain wall, or an out-of-focus background.
3. Zoom in on the bottom 150 pixel rows of the JPEG, or run the check below.
4. Compare with 4:3 at the same settings: my 4:3 frames don't have it.

## Check your own photos

Install the dependencies: `pip install -r requirements.txt`. That is numpy, pillow, rawpy ≥ 0.27 for A7 V ARW files, and jpeglib.

**With the ARW (works on normal photos).** Pass the path without extension. It reads `DSC01234.ARW` and `DSC01234.JPG`:

```bash
python3 rampscore.py path/to/DSC01234
```

- A banded frame scores about 10–30 at the bottom edge.
- The other three edges are the noise floor, about 1–7.
- To try it, run `python3 rampscore.py samples/DSC08208`. It should print about 16 for the bottom and less than 1 for the other edges.

**JPEG only (test shots).**
1. Shoot an overcast sky or a plain wall at 16:9 + DRO Lv5.
2. Run:

```bash
python3 check_band.py DSC01234.JPG
```

It needs a smooth target. On busy photos it says it cannot measure.

Both scripts report each edge in the *stored* orientation, so "bottom" means the sensor's bottom edge even for vertical shots.

## Repair affected JPEGs

**If you have the ARW, use `fix_band_raw.py`.**
- It measures the band from the RAW, which is clean, so it works on dark and textured photos too.
- The ARW is looked for next to each JPEG, then in `--raw-root`.

```bash
python3 fix_band_raw.py path/to/jpegs/ --out fixed/ --copy-unchanged     # -r for sub-folders, --jobs N
```

**If you only have JPEGs, use `fix_band.py`.**
- It estimates the band from the JPEG alone, using the staircase signature described below.
- Smooth areas come out almost perfect.
- Textured and dark areas are corrected conservatively.
- Very dark or busy frames are skipped.

```bash
python3 fix_band.py path/to/jpegs/ --out fixed/ --dry-run     # see what would be fixed; drop --dry-run to write
```

**What both tools do:**
- **They never modify the inputs.** `--out` must be a different folder.
- They only process 7008 × 3944 in-camera JPEGs from this camera. Everything else is skipped.
- A frame without a clear band is skipped, or copied as-is with `--copy-unchanged`.
- **What changes:** only the **luma** DCT coefficients of the last 18 MCU rows (rows 3800–3943), and the band rows of the 1920 × 1080 MPF preview.
- **What stays the same:**
  - Chroma is untouched, because the camera's band is luma-only (see below).
  - Everything above row 3800 decodes bit-identically.
  - EXIF, MakerNotes, XMP, MPF and Sony's hidden data are copied byte for byte. Only the offsets that point past the re-encoded scan are patched.
  - `exiftool -validate` passes, and the orientation tag is kept.
- Every file gets a line in a CSV log in `--out`.

![Bottom 600 px of DSC08208 at contrast ×6: in-camera, after fix_band_raw.py, after fix_band.py, and rendered from the RAW](figures/before_after_DSC08208.png)

**Results, scored against the RAW** (bottom-edge ramp score, median, lower is better; the noise floor is about 1–7):

| | in-camera | `fix_band.py` (JPEG only) | `fix_band_raw.py` (with ARW) |
|---|---|---|---|
| 12 banded frames, Sep–Dec 2026 | 21.1 | 8.8 (3 frames skipped, counted as unfixed) | **5.0** |

The score fits a straight ramp, so it understates what `fix_band_raw.py` does to the band's shape. Measured directly against the RAW in the smooth sky of the vertical example below, the remaining error is 0.8 % (median; worst 2.7 %).

**Known limits:**
- **Dark areas aren't fully fixed.** In dark areas the band is stronger than a pure gain, so both tools only partly fix it. In the vertical example below, a dark shrub in the corner keeps 20–46 % in places. Spots like that are usually dark enough that it doesn't show.
- **The EXIF thumbnail isn't fixed.** It is 160 × 120, where the band is about 4 px.
- **HEIF isn't handled.**

## A vertical shot

![Right edge of a vertical frame (sky): in-camera and fixed, at normal contrast and ×3](figures/vertical_shot_right_edge_DSC09620.jpg)

*The right edge of a vertical frame of sky, as displayed: in-camera vs `fix_band_raw.py`, at normal contrast and ×3. The light patch and the darker spots along the edge are the band.*

## More examples

![Four photos. Left: the whole frame with the crop marked. Middle: the crop from the in-camera JPEG at contrast ×3. Right: the same crop after fix_band_raw.py](figures/more_examples.jpg)

*The red bars mark the affected 144 rows. Vertical shots are shown as stored, so the band is always at the bottom. Both crops of a photo use the same contrast settings.*

- Along the edge the band is darker in some places and lighter in others. At normal contrast it looks like a smudge or a pale strip at the very edge.
- The repair isn't perfect: in DSC09695 a faint light patch is left next to the horizon.

**Originals.** Three of the photos on this page are in [samples/](samples/) as they came out of the camera, full EXIF included: DSC08208 (with its RAW), DSC09620 and DSC09786.

## What the band looks like in the data

Each JPEG was compared with the brightness predicted from the same frame's RAW data:
- 2 × 2 Bayer averages, black level removed, camera white balance;
- one tone curve, fitted per frame (or per short stretch of the edge) above the band.

What the comparison shows:

- **A sharp start.** Rows above 3800 agree with the RAW to about 1 % in smooth areas. Row 3800 is exactly 144 rows above the edge, and an MCU-row boundary.
- **A staircase, not a smooth ramp.** From row 3800 down to the edge the error grows in **41 steps, one every 3.5538 rows** (= 7008 / 1972). That suggests a gain map at about 1/3.55 of full resolution whose rows are repeated rather than interpolated.
- **Separable.** On smooth areas the error is close to log Y = log Y<sub>true</sub> + a(x)·t(y).
  - t(y) is that staircase, 0 above row 3800 and 1 at the edge.
  - a(x) varies slowly along the edge, positive in some places and negative in others.
  - Frames shot in one session have an extra step in the first ~40 rows of the band.
- **Luma only.** The camera changes Y′ and leaves Cb/Cr essentially alone. On about 1,300 smooth coloured stretches in 148 frames, the chroma change was 0.07 (Cb) and −0.04 (Cr) times what a uniform RGB gain would give. In blue sky, fixing it as an RGB gain leaves a yellowish strip.
- **Not the RAW, not the lens.**
  - The 16:9 crop leaves 364 sensor rows of clean image below the JPEG's bottom edge.
  - Both lenses show it.
  - Shading compensation was Auto in all 16:9 frames, including the Intelligent Auto ones that have no clear band.

**My guess at the cause, not confirmed.** A local tone-mapping stage (DRO, possibly together with Clarity) computes its last row of gains wrongly when the frame is the 16:9 crop:
- 16:9 is cut from the 3:2 sensor at the top and bottom, while 4:3 keeps the full height.
- 144 rows is about one cell of a coarse grid (3944 / 28 ≈ 141).
- The error is luma-only, like a luma-domain tone-mapping stage.

More detail, the measurement code and the validation are in [docs/technical-notes.md](docs/technical-notes.md).

## Help wanted

If you have an α7 V, or another recent Sony body, a few test shots would answer the open questions.

**What to shoot.** A plain overcast sky or a smooth wall filling the bottom of the frame, RAW + JPEG, 16:9 + DRO Lv5.

**What to test:**
- **firmware 2.00 or later**;
- **3:2 and 1:1**;
- **DRO Lv1–4**;
- **Clarity 0**;
- **HEIF**.

**How to report.**
1. Run `check_band.py`, or `rampscore.py` with the ARW.
2. Open an issue with the output, the body, the firmware version and the settings.
3. You don't need to upload photos. If you do, the original file is the most useful. Check it for a location first (`exiftool -gps:all file.jpg`), and remove it if there is one: `exiftool -gps:all= file.jpg`.

## Credit and license

- Found and documented by **@tREeFrOGcoder**.
- If you write about this or build on it, please link back to this repository. GitHub's "Cite this repository" button uses [CITATION.cff](CITATION.cff).
- Code is under the [MIT License](LICENSE).
- Figures and text are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- The original photos in [samples/](samples/) are © tREeFrOGcoder: use them to study, test or report on this issue, with credit. Please ask first for any other use.

---

### 中文简介

索尼 α7 V（ILCE-7M5）用 **16:9 + DRO Lv5** 拍的机内 JPG（包括 ARW 里内嵌的全尺寸预览），在画面存储方向**最底下 144 行**有一条明暗不均的条带：
- 横拍在底边，竖拍在右边（另一个方向竖拍则在左边）；
- 边缘处亮度最多偏 −40% / +45%；
- 只改亮度，不改颜色。

**不受影响的：** RAW 数据是干净的；4:3 没有。

**这个 repo 里有：**
- 测量结果；
- 检查方法；
- 两个修复工具：只改这 144 行的亮度，元数据和预览全部保留，原图不动；
- `samples/` 里有三张相机直出的原图，其中一张带 RAW。

截至 2026 年 12 月，索尼还没有确认这个问题。

### 日本語の概要

α7 V（ILCE-7M5）で **16:9 + DRO Lv5** で撮った JPEG（ARW 内蔵のプレビューも含む）では、長辺側の端 144 px に明暗の帯が出ます。RAW データには出ません。

このリポジトリには、次のものがあります：
- 測定結果
- 確認方法
- 修復ツール（その 144 行の輝度だけを直します）
- カメラから出力したままの元ファイル（`samples/`、うち 1 枚は ARW 付き）

# Technical notes

These notes cover how the band was measured, the model the repair tools use, and how the tools were validated. Everything here was measured on Sony α7 V (ILCE-7M5) frames shot on firmware 1.00, 16:9 (7008 × 3944), DRO Lv5.

## 1. Measuring a JPEG against its own RAW

The RAW sensor data is free of the band, so it serves as ground truth. `gainmap.py` and `rampscore.py` make the comparison without demosaicing:

1. **RAW side:**
   - Each 2 × 2 Bayer quad becomes one value: black level removed, camera white balance applied.
   - Luminance is taken as Y = 0.2126 R + 0.7152 G + 0.0722 B.
   - The JPEG's 16:9 crop is located in the sensor frame with the crop margins LibRaw reports. That crop leaves 364 clean sensor rows below the JPEG's bottom edge.
2. **JPEG side:**
   - sRGB is decoded to linear light and averaged over the same 2 × 2 blocks.
   - Luminance uses the same weights.
3. **Tone curve.** One global tone curve, log RAW → log JPEG, is fitted on the frame interior, as quantile-binned medians. The residual `res = log JPEG − f(log RAW)` is then the JPEG's local error.
4. **Score.** `rampscore.py`, for each edge and each column with enough smooth area:
   - fits a line to the residual 160–400 px inside the edge;
   - then fits a ramp A·(1 − d/142) to what is left within 160 px of the edge.
   - The score is median |A| × 100.
   - Banded frames score about 10–30 at the bottom edge. The other three edges show the noise floor, about 1–7.

`check_band.py` measures the same ramp from the JPEG alone. It extrapolates a line fitted 160–600 px inside each edge, so it only works on smooth test targets.

## 2. Shape of the band

**Start.** The first affected row is **3800**, exactly 144 rows above the bottom edge. It is also an MCU-row boundary (475 × 8). Every row above it agrees with the RAW to about 1 % in smooth areas.

**Staircase.** From row 3800 the error grows in **41 steps of 3.5538 rows** (= 7008 / 1972) up to row 3943. Within a step the error is constant.

**Separable model.** On smooth areas the error is close to

```
log Y_jpeg = log Y_true + a(x) · t(y)
```

- **t(y)** is the staircase: 0 above row 3800, rising to 1 at the last row.
- **a(x)** varies slowly along the edge. The tools model it with hat functions every 7008 / 50 ≈ 140 px.
- **Size of a(x):** in DSC08208 it runs from about −0.55 to +0.39 (log units), i.e. −42 % to +47 % at the edge. The largest |a| seen is about 1.

**Shape deviations.**
- In most frames t(y) fits well: about 2,700 smooth spans were checked.
- One shooting session had an extra step of about +3 % in the first ~40 rows of the band. A straight ramp leaves that as a thin line along the band's inner edge.
- `fix_band_raw.py` measures such deviations with hat functions every 24 rows (see section 4).

**Luma only.**
- The camera changes Y′ and leaves Cb/Cr essentially untouched.
- How this was measured:
  - about 1,300 smooth, coloured 64-px spans with a clear band, in 148 frames;
  - in each span, the chroma change across the band was compared with what a uniform RGB gain of the same size would produce.
- Result: the chroma change was 0.07 × the prediction for Cb and −0.04 × for Cr.
- The first version of the repair scaled chroma too. In blue sky that left a yellowish strip, Δb* +1.1 to +1.6.
- Both tools now change luma only.

**Dark areas.** Where the frame is dark, the error is larger than the gain model predicts. A dark shrub can be 50–60 % too dark at the edge. A pure gain fixes only part of that.

**Deterministic, but different in every frame.**
- Two frames of the same scene shot 0.43 s apart have the same a(x): r = 0.96.
- Across different frames, profiles correlate only about 0.24.
- So no fixed correction works. Using one fixed average profile for every frame made 34 % of edge positions worse. Each frame has to be measured.

**What is not involved.**
- **The lens.** Two different lenses both show it.
- **Shading compensation on its own.** It was Auto in all 16:9 frames, including Intelligent Auto frames that show no clear band.
- **The RAW.** It is smooth across the band region.

## 3. `fix_band.py`: estimating a(x) from the JPEG alone

The tool decodes only rows 3700–3943, and estimates a(x) in 16-px column groups with two estimators:

- **Smooth-region fit.** A robust fit of "line + t(y)" to log luminance, where the content is smooth. It is accurate when it applies.
- **Staircase signature.** The mean row-to-row difference on the 41 step rows, minus the mean difference on the other rows. Natural image content doesn't jump in step with those rows, so this works on gradients and mild texture.
  - In-camera sharpening (+4 in my frames) and Clarity exaggerate the steps in texture, by about 1.2–3×.
  - So in texture the estimate is scaled down by texture energy, and its uncertainty is raised.

The group estimates are then combined:
1. They are merged into the 140-px hat model, with robust reweighting.
2. Each node is shrunk toward 0 according to its signal-to-noise ratio.
3. A frame with fewer than 8 significant nodes is left alone.

## 4. `fix_band_raw.py`: measuring a(x) from the ARW

**Stage 1, in linear luminance.**
1. Take the bottom 400 px and average 4 × 16 px cells in linear light.
2. Fit a local tone curve log RAW → log JPEG, about 144 px at a time along the edge, from rows above the band.
3. In each 16-px group, robustly fit "linear trend + a·t(y)" to the residual, with the trend taken from 144–320 px above the edge.
4. Merge into the same 140-px hat model.

Two gates decide whether to correct at all:
- at least 8 significant nodes;
- **median |a(x)| ≥ 0.05**. Band-free controls measured ≤ 0.035, from textured 4:3 frames and DRO Auto frames. Banded frames measured ≥ 0.068.

**Stage 2, in Y′, smooth groups only.**
- It measures the shape deviations: hats every 24 rows, added on top of a·t(y).
- A group is used only if its residual scale is below 0.008 and none of its deviations exceeds 0.08.
- Larger deviations mean the model failed there, for example black edge cells. Such groups keep a·t(y) alone.

**ARW not found.** The file is logged as `skip:no-arw`. The tool never falls back to the JPEG-only estimate without saying so.

## 5. Writing the corrected file

**Image data.** Only the **luma** DCT coefficients of the last 18 MCU rows (rows 3800–3943) are decoded. They are rescaled by

```
Y' → (Y' + 14.025) · k − 14.025,    k = exp(−E / 2.4),    E = a(x) · t(y) [+ shape deviations]
```

and re-quantized with the original tables.
- For neutral colours this equals a linear-light gain of exp(−E).
- 14.025 = 0.055 × 255, the offset in the sRGB curve.
- Chroma coefficients are not touched.

**Everything else is copied byte for byte.**
- libjpeg re-encodes the scan, and the entropy-coded data is byte-identical to Sony's up to row 3800. Everything above row 3800 therefore decodes bit-identically.
- The header (EXIF/MakerNotes, XMP, MPF, tables) is copied as is. Only 7 offset bytes change: two MPF entries and Sony's HiddenDataOffset.

**Preview.** The 1920 × 1080 MPF preview has the band too. It is corrected with the same E, scaled to its size: only its last 5 block rows change.

**Checks on every output:**
- `exiftool -validate` passes;
- all tags are identical apart from offsets;
- the orientation tag is kept;
- the input file is never modified.

## 6. Validation

**JPEG-only tool, October 2026.** Scored against the RAW. The "chroma scaled" note means this ran before the luma-only change. On the December frames, that change moved JPEG-only scores by at most 0.4.

| | tuning set (chroma scaled) | held-out set (chroma scaled) |
|---|---|---|
| fixed / skipped | 25 / 7 | 11 / 3 |
| bottom-edge ramp score, median | 19.1 → 7.4 | 24.5 → 8.0 |
| per-280-px strip error vs RAW, median | 0.131 → 0.039 | 0.116 → 0.040 |
| strips over-corrected (sign flipped and > 0.1) | 1.4 % | 1.5 % |
| controls (4:3, DRO Auto) | 30/30 4:3 skipped; 7/8 Intelligent Auto skipped (the 8th had a faint band and got a light fix) | 6/6 Intelligent Auto skipped |

On the held-out set no frame got worse.

**Both tools, December 2026, current versions, 12 banded frames (bottom-edge ramp score):**

| frame | in-camera | `fix_band.py` | `fix_band_raw.py` |
|---|---|---|---|
| DSC09786 | 26.5 | 10.5 | 3.9 |
| DSC09668 | 25.3 | 12.7 | 6.8 |
| DSC09681 | 23.3 | 13.2 | 5.0 |
| DSC08385 | 22.7 | skipped | 13.0 |
| DSC09716 | 22.0 | 5.8 | 4.9 |
| DSC09787 | 21.3 | 5.2 | 3.8 |
| DSC09783 | 20.9 | skipped | 13.3 |
| DSC09695 | 20.1 | 6.6 | 7.1 |
| DSC09776 | 14.8 | 2.6 | 2.9 |
| DSC09784 | 14.6 | 7.0 | 2.8 |
| DSC09620 | 13.0 | 3.2 | 1.0 |
| DSC09761 | 10.9 | skipped | 6.7 |
| **median** | **21.1** | **8.8** (skipped = unfixed) | **5.0** |

The two frames left at about 13 are only half fixed:
- **DSC08385:** a wave's edge crosses the band boundary.
- **DSC09783:** dark areas.

Both look joined up at normal contrast.

**Where stage 2 applied a shape correction,** the mean |residual| inside the band went down in all four frames checked:

| frame | before | after |
|---|---|---|
| DSC09620 | 1.07 % | 0.41 % |
| DSC09668 | 1.30 % | 0.77 % |
| DSC09716 | 3.22 % | 2.37 % |
| DSC09787 | 1.23 % | 1.09 % |

**Sky of DSC09620 (vertical example in the README).** The median of the maximum residual per smooth span went from 1.68 % to 0.78 %: p90 from 3.7 % to 1.9 %, worst from 4.4 % to 2.7 %.

## 7. Tried and rejected

- **Measuring stage 1 in Y′ instead of linear light:** dark DSC09681 went from 4.9 to 8.5. Dark areas aren't a pure gain, and the two domains weight them differently.
- **A fixed "onset" component, a 64-row linear rise, for the extra step:** it fitted best on average but was too slow for DSC09620.
- **Tone-curve models instead of a gain:** no better.
- **A second-difference matched filter:** worse.
- **A quantile shift:** too noisy.
- **A texture measure in the coded domain:** fixed more, but over-corrected more often.
- **More aggressive settings in the JPEG-only tool:** p90 error went from 0.276 to 0.19, but over-corrected strips rose from 1.4 % to 5.5–7.3 %.

## 8. Limits

- Dark areas are only partly fixed. The band there is stronger than a gain.
- In texture, Clarity and sharpening create small false readings. The RAW-assisted tool can be off by 0.1–0.3 at single nodes on textured 4:3 controls. A visual check of rocks, feathers and water found nothing.
- The 160 × 120 EXIF thumbnail isn't corrected: the band is about 4 px there.
- HEIF, other image sizes and JPEGs exported by other software are skipped.
- If a later firmware fixes the band, new frames will measure as band-free and be skipped. The log records the firmware version of each file.

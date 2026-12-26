# PULSAR - Script Reference

A toolkit for batch processing of astronomical FITS images.

---

## Script Quick Reference

| Script | Purpose |
|--------|---------|
| **add.py** | Addition `result = input + operand + offset`; `--screen` = screen composite |
| **sub.py** | Subtraction: `result = input - operand + offset` |
| **mul.py** | Multiplication: `result = input * operand * scale` |
| **div.py** | Division: `result = (input / operand) * scale` |
| **arith.py** | Universal arithmetic (add/sub/mul/div in one script) |
| **sum.py** | Stack summation with EXPTIME update |
| **med.py** | Median combining (tiled parallel mode) |
| **calibrate.py** | Calibration: dark, bias, flat, cosmetic correction |
| **autocalibrate.py** | Auto-calibration from dark/flat trees with EXPTIME/FILTER matching |
| **normalize.py** | Brightness normalization between frames (linear regression) |
| **ngain.py** | Gain normalization (scale median to target value) |
| **noffset.py** | Offset normalization (shift median to target value) |
| **autoflat.py** | Background field flattening |
| **backflat.py** | RGB background flattening using a starless image, an object mask and masked diffusion |
| **cosme.py** | Hot pixel correction from coordinate list |
| **make_cosme.py** | Hot pixel list generation from dark frame |
| **makedark.py** | Master dark and cosme.lst creation from raw darks |
| **makeflat.py** | Master flat creation per filter from raw flats |
| **newflat.py** | Add entry to maintenance log (for autocalibrate --flatlog) |
| **darkopt.py** | Optimized dark subtraction (K coefficient fitting) |
| **sortfits.py** | FITS sorting by time, session splitting |
| **autosolve.py** | Astrometric solving (WCS), reprojection, alignment, JPEG input/output |
| **fits2tiff.py** | Convert FITS to TIFF, JPEG, PNG |
| **tiff2fits.py** | TIFF to FITS conversion (with header recovery) |
| **raw2fits.py** | Camera RAW to FITS conversion (raw Bayer CFA, currently Canon CR2/CR3) |
| **fft_align.py** | FFT-based frame alignment (rotation, scale, shift) |
| **absession.py** | Generate AstroBin acquisition session CSV |
| **binxy.py** | Software 2×2 / 4×4 pixel binning |
| **crop.py** | Crop FITS images (by size/center or margins) |
| **flip.py** | Mirror/flip along axes: flip-Y (`Ynew=H-Y-1`, top/bottom), flip-X (`Xnew=W-X-1`, left/right) |
| **debayer.py** | Demosaic Bayer-pattern FITS to RGB |
| **hotfix.py** | Remove single hot (and cold) pixels |
| **lrgb.py** | LRGB composition (combine luminance with RGB color) |
| **mtf.py** | Nonlinear brightness stretch (auto levels, color preservation) |
| **makemask.py** | Mask making: greyscale, black/white clip (percentile or absolute) + stretch, morphological grow/shrink, invert |
| **blend.py** | Combine two images through an opacity mask (or a flat opacity `-o N`): out = source*(1-m) + operand*m; `-o`/`--opacity` scales the final opacity, --mtf, --invert |
| **stack.py** | Optimal weighted stacking with sigma-fade clipping |
| **rgbbalance.py** | RGB color balance and brightness normalization |
| **bestof.py** | Select best frames by FWHM (seeing quality) |
| **rgb.py** | Merge/split RGB channels (3 mono ↔ 1 RGB FITS) |
| **staralign.py** | Star-based image registration (Automatic, Thin Plate Spline) |
| **cometalign.py** | Comet-nucleus alignment of a star-aligned sequence (interactive mark of first/last frame + time-linear shift) |
| **xisf2fits.py** | Convert XISF (PixInsight) files to FITS |
| **animate.py** | Animate a frame sequence: video (H.264/FFV1), 16-bit SER, or a PNG series; per-frame stretch, crop, burned time+filename label |

---

## General Rules for All Scripts

### Input Data Formats (input_spec)

- **Single file**: `image.fit`
- **Numbered sequence**: `light0001.fit` → automatically discovers light0002.fit, light0003.fit, ...
- **Force single file**: `=image.fit` — the `=` prefix bypasses sequence detection
- **Wildcard mask**: `*.fit`, `light_*.fit`
- **List file**: `@list.txt` or `list.txt` (one path per line)

### Numeric Constants as Operands

Arithmetic scripts (add, sub, mul, div, arith) support numeric constants as operands. A constant is interpreted as a "virtual file" filled with that value.

**Allowed constant formats** (strict parsing):
- Integers: `123`, `-456`, `+789`
- Decimals: `123.456`, `-0.5`, `+1.0`

**NOT allowed**:
- Exponential notation: `1e5`, `1E-3`
- Special values: `inf`, `-inf`, `nan`
- Digit separators: `1_000`, `1,000`
- Incomplete numbers: `.5`, `5.`

**Important**: At least one argument must be a file — image dimensions and FITS header are taken from it.

**Use case**: Useful for calibration on thermally stabilized CCDs where BIAS frames can be replaced with zero or a known offset constant.

### Output Data Formats (output_spec)

- **Single file**: `output.fit`
- **Numbered pattern**: `out0001.fit` → auto-increment for each input file
- **Directory**: `output_dir/` → preserves input filenames

### Data Types

**Supported formats:**
- Integer: int8, int16, int32, int64 (signed/unsigned)
- Floating-point: float32, float64

**Output conversion:**
- Integer FITS: result is clamped to type range and rounded
- Floating-point FITS: saved as-is
- NaN, Inf, -Inf: replaced with 0 (never written to output files)

**When float64 is used:**
- Multiplication/division by coefficients ~1.0 (normalization, flat correction)
- Mean calculation (rounding error accumulation)
- Operations with fractional coefficients

**When float64 is NOT needed:**
- Addition/subtraction of integers or images
- Median (element selection, no arithmetic)
- Min/max operations

---

## Detailed Script Descriptions

---

### add.py

**Purpose**: Add a value or image to input frames. The `--screen` mode does a screen composite instead of addition (the inverse of unscreen).

**Formula**: `result = input + operand + offset` (add) or `result = 1 - (1 - input) * (1 - operand)` (`--screen`)

**Syntax**:
```
add.py input_spec output_spec operand [offset]
add.py input_spec output_spec operand --screen
```

**Parameters**:
- `input_spec` — input files
- `output_spec` — output files
- `operand` — numeric constant OR FITS file OR numbered FITS pattern
- `offset` — optional numeric offset (default 0; add mode only)
- `--screen` — screen composite instead of addition: `1 - (1 - input) * (1 - operand)`, elementwise, 2D and 3D (RGB). Float data is treated as [0,1] (white = 1.0); integer data uses its dtype range. Takes no offset. Used to recombine a stars layer onto a starless layer (inverse of unscreen).

**Examples**:
```bash
add light0001.fit cal0001.fit 100
add *.fit out0001.fit bias.fit
add light0001.fit result0001.fit dark0001.fit 500
add image.fit result.fit 1024           # add constant to all pixels
add starless.fit combined.fit stars.fit --screen   # recombine stars (screen)
```

---

### sub.py

**Purpose**: Subtract a value or image from input frames.

**Formula**: `result = input - operand + offset`

**Syntax**:
```
sub.py input_spec output_spec operand [offset]
```

**Parameters**:
- `input_spec` — input files
- `output_spec` — output files
- `operand` — numeric constant OR FITS file (value to subtract)
- `offset` — optional offset (default 0)

**Options**:
- `--continuum [snr]` — Continuum subtraction mode. Detects stars in both input and operand, cross-matches them (tolerance 1.5 px), and scales the operand so star flux matches before subtraction. Stars subtract to zero, leaving only emission line signal (e.g. H-alpha). SNR threshold for star detection (default: 38).
- `--bgcomp [P]` — Background-level compensation (only with `--continuum`). Subtracting `K*operand` lowers the background by ~`K*background(operand)`; this option adds it back so the result keeps the input's original background level. The amount added is the P-th percentile of the SCALED operand (`K*operand`), i.e. its background level, computed over NON-ZERO pixels only (the zero/no-data borders of aligned frames are ignored — otherwise, with more than P% zeros, the background would collapse to 0 and the compensation would do nothing). P is the background-detection factor (default 10, range 0..100). Stacks with `offset`.
- `--float` — Write the result as float32 instead of clamping to the input's integer range. Integer output otherwise clips values below 0 (e.g. continuum residuals → 0 for unsigned types) or above the type maximum (converting to another integer type would lose the large positives); float32 keeps both. Float inputs keep their own dtype. Default: off (output keeps the input dtype — the old behavior).

**Formula with --continuum**: `result = input - K * operand + offset`, where K = sum(flux_input) / sum(flux_operand) computed from matched star photometry.

**Formula with --continuum --bgcomp**: `result = input - K * operand + bg + offset`, where `bg` is the P-th percentile of `K*operand` over non-zero pixels (P default 10), restoring the background to its original level.

**Examples**:
```bash
sub light0001.fit dark_sub0001.fit master_dark.fit
sub raw.fit calibrated.fit dark.fit 100
sub light0001.fit cal0001.fit 0         # subtract zero (for thermally stable CCDs without bias)
sub light0001.fit cal0001.fit 1024      # subtract offset constant
sub ha.fit continuum_sub.fit red.fit --continuum
sub ha.fit output.fit broadband.fit --continuum 50
sub ha0001.fit out0001.fit red0001.fit 1000 --continuum   # with offset
sub ha.fit hae.fit red.fit --continuum --bgcomp           # background preserved (10% percentile)
sub ha.fit hae.fit red.fit --continuum --bgcomp 5         # background-detection factor 5%
sub ha.fit hae.fit red.fit --continuum --float            # float32: negative residuals kept
```

---

### mul.py

**Purpose**: Multiply input frames by a value or image.

**Formula**: `result = input * operand * scale`

**Syntax**:
```
mul.py input_spec output_spec operand [scale]
```

**Parameters**:
- `input_spec` — input files
- `output_spec` — output files
- `operand` — multiplier (numeric constant or FITS)
- `scale` — additional multiplier (default 1.0)

**Examples**:
```bash
mul light0001.fit scaled0001.fit 2.5
mul image.fit result.fit gain_map.fit
mul light0001.fit doubled0001.fit 2     # multiply by constant
```

---

### div.py

**Purpose**: Divide input frames by a value or image.

**Formula**: `result = (input / operand) * scale`

**Notes**: Division by zero yields 0.

**Syntax**:
```
div.py input_spec output_spec operand [scale]
```

**Parameters**:
- `input_spec` — input files
- `output_spec` — output files
- `operand` — divisor (numeric constant or FITS)
- `scale` — result multiplier (default 1.0)

**Examples**:
```bash
div light0001.fit flat_div0001.fit master_flat.fit 5000
div image.fit normalized.fit 32768      # divide by constant (range normalization)
div light0001.fit norm0001.fit 1 5000   # divide by 1 with scaling (equivalent to mul)
```

---

### arith.py

**Purpose**: Universal arithmetic tool (combines add/sub/mul/div).

**Syntax**:
```
arith.py (add|sub|mul|div) input_spec output_spec operand [param]
```

**Operations**:
- `add` → `result = input + operand + offset`
- `sub` → `result = input - operand + offset`
- `mul` → `result = input * operand * scale`
- `div` → `result = (input / operand) * scale`

**Parameters**:
- `operand` — numeric constant OR FITS file OR numbered pattern
- `param` — for add/sub this is offset (default 0), for mul/div this is scale (default 1)

**Examples**:
```bash
arith add light0001.fit out0001.fit 100
arith sub light0001.fit cal0001.fit dark.fit 500
arith sub light0001.fit cal0001.fit 0           # subtract zero (bias replacement for thermally stable CCDs)
arith div image.fit result.fit flat.fit 5000
arith mul light0001.fit scaled0001.fit 2.5      # multiply by constant
```

---

### sum.py

**Purpose**: Sum a stack of FITS images.

**Features**:
- Updates EXPTIME (total exposure)
- Updates DATE-OBS (earliest time)
- For integer FITS: scales result to type maximum
- For floating-point FITS: computes average

**Syntax**:
```
sum.py input_spec output.fit
```

**Parameters**:
- `input_spec` — input files (sequence, mask, or single file)
- `output.fit` — output file

**Examples**:
```bash
sum light0001.fit stacked.fit
sum *.fit combined.fit
```

---

### med.py

**Purpose**: Median combining of a FITS image stack.

**Features**:
- Parallel I/O; auto horizontal-strip tiling when the stack exceeds the memory budget
- Exact per-pixel median
- Optional zero-ignoring mode (`--zero`)
- Uses all CPU cores

**Syntax**:
```
med.py input_spec output.fit [--memory N] [--zero]
```

**Parameters**:
- `input_spec` — input files
- `output.fit` — output file
- `--memory N` — memory budget for the stack in GB (default 16; above it, processing switches to horizontal strips)
- `--zero` — ignore zero pixels: a pixel `== 0` in a frame is excluded from that position's median; the output pixel is `0` only where every frame is `0` there

**Examples**:
```bash
med dark0001.fit master_dark.fit
med flat*.fit master_flat.fit
med @list.txt median.fit --memory 8
med aligned*.fit stacked.fit --zero
```

---

### calibrate.py

**Purpose**: Image calibration (dark/bias subtraction, flat division, cosmetic correction).

**Formula**: `result = ((raw - bias) - dark * OPTIMIZ) * K / flat`

**Syntax**:
```
calibrate.py input_spec output_spec -d dark.fit [-b bias.fit] [-f flat.fit K] [-c cosme.lst] [-optimize|-o]
```

**Parameters**:
- `input_spec` — raw files
- `output_spec` — output files
- `-d dark.fit` — master dark (required)
- `-b bias.fit` — master bias (optional)
- `-f flat.fit K` — master flat and multiplier K (optional)
- `-c cosme.lst` — hot pixel list (optional)
- `-optimize` or `-o` — optimize dark coefficient for each frame

**Examples**:
```bash
calibrate raw0001.fit cal0001.fit -d dark10s.fit
calibrate raw0001.fit cal0001.fit -d dark.fit -b bias.fit -f flat.fit 5000
calibrate raw0001.fit cal0001.fit -d dark.fit -f flat.fit 5000 -c cosme.lst -o
```

---

### autocalibrate.py

**Purpose**: Automatic calibration with dark/flat matching by EXPTIME and FILTER.

**Features**:
- Searches darks by EXPTIME and JD (closest in time)
- Searches flats by FILTER and JD (closest, no more than N days in the future)
- Automatically finds cosme.lst in darks folder (by name: dark600s.fit → cosme600s.lst)
- MULT multiplier is computed automatically as flat frame median

**Syntax**:
```
autocalibrate.py [options] rawfiles.fit out_path dark_path flat_path
```

**Parameters**:
- `rawfiles.fit` — raw files (file, list, mask)
- `out_path` — output files base name
- `dark_path` — directory with master darks and cosme*.lst
- `flat_path` — directory with master flats

**Options**:
- `--bestflat` — auto-select best flat for each session (by minimum σ after division)
- `--debug` — save previews to ./debug/ for visual flat selection verification
- `--flat-future-days N` — max days in the future for flat search (default 2)
- `--flatlog FILE` — CSV flat update log for strict interval-based matching
- `--filter NAME` — treat ALL lights as filter NAME (ignoring the FILTER header) for flat matching, and stamp `FILTER=NAME` into the output. For when an external filter was shot but the header reported another (e.g. `--filter Ha` matches `flat_h`).

**Filter matching**: exact (case-sensitive) first, then a case-insensitive fallback if none match (`ha` finds `Ha`; when both `Ha` and `ha` exist, the exact case wins).

**Calibration formula**: `result = ((raw - dark) * MULT) / flat`

Order: dark subtraction → cosmetic correction → flat division

**Output file format**: `<base>_exp<EXPTIME>_<FILTER>_<N>.fit`

**--bestflat mode**:
- Groups files by filter and session (noon-to-noon by local time)
- For each group creates preview: 4×4 downscale after dark subtraction
- For each flat: 16px median blur → downscale → division → gradient removal → σ
- Selects flat with minimum σ (fewer dust/vignetting artifacts)

**--flatlog mode**:
- CSV format: `DATETIME_UTC,CAMERA_ID[,COMMENT]`
- Camera ID is matched as substring against INSTRUME
- Flat selection logic:
  1. First searches in current interval (between log entries)
  2. If multiple flats in interval — takes closest (no newer than +N days)
  3. If nothing with +N days but interval has a flat — takes it (interval = priority)
  4. If interval is empty — searches globally (by +N days, as without flatlog)
  5. L fallback at the end if exact filter not found

**Examples**:
```bash
# Basic usage
autocalibrate raw*.fit calibrated darks/ flats/

# With best flat auto-selection
autocalibrate --bestflat raw*.fit calibrated darks/ flats/

# With debug previews
autocalibrate --bestflat --debug raw*.fit calibrated darks/ flats/

# With camera maintenance log
autocalibrate --flatlog maintenance.csv raw*.fit cal darks/ flats/

# Combined options
autocalibrate --bestflat --flat-future-days 3 --flatlog maint.csv raw*.fit out darks/ flats/

# External Ha shot while header says L: treat as Ha and match flat_h
autocalibrate M8-Ha25*.fit cal/ darks/T-10 flats/.../h --filter Ha
```

---

### newflat.py

**Purpose**: Add entry to camera maintenance log (for --flatlog in autocalibrate).

**Use case**: Marks the moment when flat frames become invalid (sensor cleaning, filter change, etc.)

**Syntax**:
```
newflat.py --camera CAMERA_ID --log FILE [--date DATETIME] [--comment TEXT]
```

**Parameters**:
- `--camera` — camera identifier (must be a substring of INSTRUME in FITS)
- `--log` — path to CSV log file
- `--date` — optional: date/time in ISO format (default: current UTC)
- `--comment` — optional: comment

**Log format**:
```csv
# Maintenance log
DATETIME_UTC,CAMERA_ID,COMMENT
2024-05-18T14:30:00,2600MM,Cleaned sensor
2024-12-21T10:00:00,2600MM,Changed dust cover
```

**Examples**:
```bash
# Add entry with current time
newflat --camera 2600MM --log maintenance.csv

# With specified date
newflat --camera 2600MM --log maintenance.csv --date 2024-05-18T14:30:00

# With comment
newflat --camera "ASI2600" --log maint.csv --comment "Sensor cleaning"
```

---

### normalize.py

**Purpose**: Brightness normalization of images relative to a reference frame.

**Model**: `I = B * R + C` → normalized result: `(I - C) / B`

**Syntax**:
```
normalize.py input_spec output_spec [basefile.fit] [method] [--sat F] [--zero]
```

**Parameters**:
- `input_spec` — input files
- `output_spec` — output files
- `basefile.fit` — reference frame (default: first input)
- `method` — normalization method:
  - `1` — linear regression, OLS (default)
  - `2` — robust regression (sigma-clipping) — recommended for frames with stars
  - `3` — global iterative normalization of all frames (robust fits)
- `--sat F` — optional saturation pre-cut: before fitting, ignore pixels brighter than `F × P99.5` in either frame, where `P99.5` is the 99.5th-percentile value (a robust "max", resistant to single hot pixels). `F` in (0, 1]. Off by default.
- `--zero` (`-z`) — preserve no-data zeros: after the fit (which already ignores zeros) and the affine transform, restore the input frame's exact-zero pixels to `0` in the output, so normalization never shifts a `0` (registration border / no-data) to the non-zero value `-C/B`. Off by default.

**Pixel handling (robustness)**:
- **Zero pixels** (no-data borders from registration) are excluded from the fit in **all** methods — otherwise a matched `(0, 0)` population anchors the regression at the origin (leverage) and biases the offset `C` toward 0. With `--zero` they are additionally restored to `0` in the output.
- **Saturation** is rejected by the residual sigma-clipping of methods **2** and **3**, not by a value threshold: after calibration the clip level is `raw_sat / flat`, which varies across the field, so no constant tracks it. Method **1** (plain OLS) excludes zeros but does not reject saturation — use method 2 or 3 (or add `--sat`) for frames with saturated stars.
- `--sat F` is an optional blunt extra guard on top of the above.

**Examples**:
```bash
normalize light0001.fit norm0001.fit
normalize light0001.fit norm0001.fit reference.fit 2
normalize *.fit normalized0001.fit 3
normalize *.fit norm0001.fit 2 --sat 0.8     # also drop pixels above 80% of P99.5
normalize *.fit norm0001.fit 2 --zero        # restore no-data zeros in the output
```

---

### ngain.py

**Purpose**: Gain normalization — scales each frame's median to target value.

**Formula**: `result = input * (target_median / current_median)`

**Equivalent**: NGAIN in Iris.

**Features**:
- Supports all data types: signed/unsigned int 8/16/32/64, float 32/64
- All computations in float64
- Proper conversion back with range boundary control
- Zero median images are copied unchanged

**Syntax**:
```
ngain.py input_spec output_spec target_median
```

**Parameters**:
- `input_spec` — input files
- `output_spec` — output files
- `target_median` — target median value for all output images

**Examples**:
```bash
ngain flat0001.fit norm_flat0001.fit 10000
ngain *.fit normalized0001.fit 5000
ngain @list.txt out0001.fit 32768
```

---

### noffset.py

**Purpose**: Offset normalization — shifts each frame's median to target value by adding a constant.

**Formula**: `result = input + (target_median - current_median)`

**Equivalent**: NOFFSET in Iris.

**Features**:
- Supports all data types: signed/unsigned int 8/16/32/64, float 32/64
- All computations in float64
- Proper conversion back with range boundary control
- Preserves relative pixel brightness (unlike ngain)

**Syntax**:
```
noffset.py input_spec output_spec target_median
```

**Parameters**:
- `input_spec` — input files
- `output_spec` — output files
- `target_median` — target median value for all output images

**Examples**:
```bash
noffset bias0001.fit norm_bias0001.fit 1000
noffset *.fit normalized0001.fit 5000
noffset light0001.fit out0001.fit 10000
```

---

### autoflat.py

**Purpose**: Background field flattening with two estimation modes.

**Mode 1** (default): Cell-based — divides image into cells, sigma-clipped median per cell, median filters, polynomial fit. Handles zero borders and central object masking.

**Mode 2**: Min-binning — zero expansion, median filter, iterative min-pooling, polynomial fit.

**Syntax**:
```
autoflat.py [-d] [--mode {1,2}] input_spec [output_spec] [options]
```

**Output**: `--save FILE` (background model), `--subtract` (subtract model, default).

**Mode 1 options**: `--cell N` (64), `--clip K` (1.7), `--poly N` (3), `--mask-center [D]`.

**Examples**:
```bash
autoflat input.fit output.fit
autoflat input.fit output.fit --poly 4 --mask-center
autoflat --mode 2 input.fit output.fit
```

---

### backflat.py

**Purpose**: Build a Masked Diffusion Background (MDB; Russian: FMF) from an RGB composite and subtract it channel by channel while adding the same neutral background level to R, G and B. Circular medians and Gaussian filters act on the starless image; extended objects are masked manually and filled from fixed shores. No polynomial or background-sampling grid is fitted.

```text
backflat.py input_spec output_spec --starless starless_spec [options]
backflat.py input_spec output_spec --sxt [options]
backflat.py input_spec output_spec --starnet [options]
```

The primary workflow is `--starless`: supply a matching starless RGB FITS in the same intensity units, registered apart from a possible Y reversal. Input layout is `(3,H,W)`. Integer and floating FITS are accepted; floats need not be normalized. Shared `batch_utils` input rules apply: single, `=single`, sequence, wildcard, list. A starless batch must match the input count; one mask may be shared by a batch.

**Saving:** successful completion always writes three files: the corrected image `output_spec`, the background model `background.fit` and the mask `back_mask.fit`. Default background/mask paths are beside a single corrected output, or in a separate `<output_stem>_backflat/` directory per batch output. `--out-back SPEC` and `--out-mask SPEC` override these destinations. Batch overrides use standard numbered output patterns or directories; explicit relative paths are relative to the working directory. `--mask SPEC` only selects the input mask.

If any output already exists, the entire run stops **before processing or opening the editor**, listing the files. Use `--overwrite` or `-y` to allow replacement, including when reopening a saved mask archive. Repeated saves of a mask already written in the current session are allowed.

Both the **result and background are float32**, with float64 calculations. The full RGB model is subtracted per channel, then the mean of its three channel means is added equally to R, G and B:
```text
K = (mean(background[R]) + mean(background[G]) + mean(background[B])) / 3
out[c] = image[c] - background[c] + K
```
This avoids restoring the model's constant color bias. The overall RGB mean is preserved, rather than each channel mean. Residual sky neutrality depends on the accuracy of the model; K does not remove noise or modeling errors.
Negative values are retained. Zeros are ordinary samples, not an implicit coverage mask. Non-finite input/output samples are replaced with zero with a warning. Observation/WCS headers are retained; storage cards are regenerated and HISTORY records the parameters, mask, starless source, median backend and absence of quantization. Output paths must not overwrite an input image.

All pixel sizes refer to diagonal 7515 px (approximately 6248x4176) and scale by `hypot(W,H)/7515`. Median sizes are **circular diameters**. Gaussian sizes are **FWHM**, with `sigma = FWHM / sqrt(8*ln(2))`.

| Option | Default | Meaning |
|---|---:|---|
| `--median1 D` | 40 | First circular median of the starless image |
| `--edge F` | 0.025 | Mirrored strip width as a diagonal fraction; left/right, then top/bottom |
| `--blur1 D` | 40 | Preparation Gaussian FWHM |
| `--median2 D` | 60 | Second circular median |
| `--median-mode MODE` | fast | `fast`: DIPlib; `exact`: SciPy reference. Both float64, no quantization |
| `--median2-scale N` | 4 | Maximum second-median spatial reduction per axis: 1, 2 or 4 |
| `--diffusion-scale N` | 4 | Maximum diffusion reduction: 1, 2 or 4; 1 is full resolution |
| `--lake-mask D` | 100 | Gaussian FWHM of the lake blending mask, followed by auto-levels to 0..1 |
| `--lake-blur D` | 250 | Filled-lake Gaussian FWHM |
| `--blur D` | 60 | Global Gaussian FWHM |
| `--center-plateau F` | 0.5 | Threshold as a fraction of maximum distance to the nearest side |
| `--center-mask D` | 150 | Central mask Gaussian FWHM |
| `--center-blur D` | 225 | Additional central Gaussian FWHM |
| `--margin D` | 1% diagonal | Object-mask margin; explicit D uses reference pixels |
| `--mask SPEC` | existing archive | Mono opacity mask; any positive sample excludes the pixel |
| `--no-gui` | off | Headless calculation, requiring an existing mask |
| `--out-back SPEC` | background.fit | Override the saved background model path |
| `--out-mask SPEC` | back_mask.fit | Override the saved mask path |
| `-y`, `--overwrite` | off | Allow replacing existing output files |
| `--starless SPEC` | none | Matching starless images; Y orientation is checked |
| `--starless-flip-y` | off | Force Y reversal of starless data instead of measuring |
| `--starless-no-flip` | off | Keep starless row order without checking |
| `--sxt` / `--starnet` | off | Alternative to `--starless`; choose exactly one source |
| `--sxt-exe FILE` / `--starnet-exe FILE` | search PATH | Selected external engine executable |
| `--cache-dir DIR` | .backflat-cache beside mask | Temporary cache; cleaned when the run ends |
| `-h`, `--help` | — | Full built-in help |

**Precision and acceleration**: fast uses [DIPlib](https://diplib.org/diplib-docs/nonlinear.html) (Apache 2.0); exact uses SciPy. The first circular median always runs at full resolution. Fast mode defaults to up to 4x spatial reduction per axis for the second median, after the preparation Gaussian: float64 block averages are filtered and bilinearly reconstructed at the original pixel centers. Intensities are neither quantized nor clipped. Final float32 storage is a separate rounding step.

Diffusion also defaults to up to 4x spatial reduction. Only known, unmasked sky contributes to block averages, including partially covered blocks; masked source values are excluded before reduction. Original full-resolution shores are restored exactly after interpolation. Lake, global and center filters run at full resolution. Reduction automatically retains at least 2 samples per coverage sigma; the second median additionally needs 12 samples per diameter and 2 per preparation Gaussian sigma. Small images/kernels reduce less or stay full-size.

Use `--median2-scale 1 --diffusion-scale 1` for computation without spatial reduction, or 2 for an intermediate setting. `--median-mode exact` selects SciPy and forces full-size medians; diffusion scale is controlled separately. On the supplied RGB 6248x4176 image, the new defaults reduced computation from about 599 to 74 s; background differences were RMS 0.003, maximum 0.033 in original intensity units. These measurements apply to that image and hardware.

**Progress log**: timestamps and durations cover FITS reads, both medians, mirrored borders, Gaussian filters, diffusion, masks, blends, subtraction and writes. Long median/diffusion stages report channel/rows or iteration approximately every 5 s. The GUI shows the active operation and elapsed time while computing. All console output is ASCII and can be redirected to a file.

**Processing**: first median, mirrored borders, preparation Gaussian, second median; then iterative Gaussian hole filling, lake blending, global blur and mandatory central blur. The fill propagates support with FWHM 20 and normalized supported RGB with FWHM 80, densifies alpha by 2, and restores unmasked samples every iteration. Masked source values never participate. The filled region is blurred at FWHM 250 and blended through the object mask blurred at FWHM 100, then linearly auto-leveled using its own min/max: `(mask-min)/(max-min)`, without percentile clipping. Empty masks remain zero; constant masks do not amplify numerical noise. It stops when the holes close; this is progressive Gaussian filling, not a claim of an exact Laplace solution. A fully masked image is rejected; an empty mask is allowed. The central mask comes from distance to the rectangular image boundary; black-point correction keeps every boundary pixel at zero.

**GUI**: pygame only. The prepared image fits the viewport; reduced intensity views use block averages. MTF is display-only. The full-resolution mask is white at 20% opacity, with a separate margin outline.

| Control | Action |
|---|---|
| Left/right mouse | Paint/erase |
| Wheel / Shift+wheel | Brush diameter +/-1 / +/-10 image pixels |
| `+` / `-`, middle drag | Zoom at cursor / pan |
| Home/End | MTF brighter/darker, factor 1.4 |
| M, Ctrl+Z | Toggle mask / undo one stroke |
| Tab | Mask / parameter mode |
| `1`, `2`, `3`, `4` | Original, prepared, background, corrected |
| Click value | Type a number; Enter commits, Esc cancels editing |
| Up/down, left/right | Select/change a parameter; Shift uses a fine step |
| Apply, B, Enter | Save the mask and recompute previews; final images are written on exit |
| S | Save mask without leaving |
| Q, Esc, close | Apply, save mask, background and corrected image, exit |

**Mask archive**: always saved at `--out-mask` or the default `back_mask.fit` path described above. The uint16 `0/65535` primary HDU is compatible with `makemask`/`blend`; `RAWMASK` stores editable strokes in the same uint16 format and `BFMARGIN` records the applied margin. Reopening does not compound the margin. When `RAWMASK` exists, it takes precedence: editing only the primary HDU externally does not change the editable mask. Ordinary masks without `RAWMASK` use the primary HDU. Masks are binary: finite positive values exclude pixels; empty masks are allowed, fully masked images are rejected. `--mask` supplies a source mask; an archive is still saved. An existing archive at the selected output path is reused automatically when replacement is allowed (`-y`), with its saved margin unless `--margin` is explicit. Choose a new `--out-mask` path or another output directory to start fresh.

**Temporary cache**: only external star removal is cached on disk, keyed by source contents and executable identity. Default directory: `.backflat-cache` beside the mask output; override with `--cache-dir DIR`. After closing the editor and saving results, or on an error or Ctrl+C, recognized Backflat cache FITS files are deleted, followed by the empty directory. A batch is cleaned after the entire run. `--starless` creates no cache, but an old cache at the selected location is still cleaned. Argument/output preflight failures leave the cache untouched.

Cleanup recognizes 64-hex-digit FITS filenames with `backflat starless cache:` in HISTORY. Input/output files, unrelated files, subdirectories and links are retained; a directory containing them remains. Cleanup permission errors are reported and produce a nonzero exit code. A force-killed process cannot guarantee cleanup. The next `--sxt`/`--starnet` invocation removes stars again; use `--starless FILE` for a permanent starless reference.

Within a session, the starless image and latest preparation remain in RAM: parameter changes never rerun the external engine, and stage-C changes reuse the preparation.

**Starless orientation:** all three sources (`--starless`, `--sxt`, `--starnet`), including cached frames, use the same check before preparation, mask loading or opening the editor. The supplied row order is compared with a Y reversal. Measurement uses an area-averaged RGB preview up to 1024 pixels, linear detrending, high-pass features at two scales and robust limiting of bright stars in the measurement copy only. Both scales must prefer the same orientation by a correlation gap of at least 0.05. A confident Y reversal is applied and logged; a correctly oriented image passes without an extra message. The decision, method and correlations are recorded in both image outputs' HISTORY.

Symmetric/flat fields, previews smaller than 32 pixels on the short side or conflicting scores stop the run with an explanation. Mutually exclusive `--starless-flip-y` and `--starless-no-flip` force a Y reversal or keep the row order without measuring. They apply to the supplied file or raw engine output: there is no additional SxT-specific flip. Masks remain in input-image coordinates. Only Y reversal is tested; X reversal, shifts, rotation and geometric scale are not solved. Matching dimensions, registration apart from Y reversal, and intensity units are still required.

Each batch pair is checked; a changed required orientation or an ambiguous pair stops the whole batch. Earlier completed outputs remain. Calibration on NGC 300 and controlled variations gave 0.303 versus 0.015 and 0.298 versus 0.055 at the two scales, taking about 0.7–0.8 s on RGB 6248x4176. This is limited calibration, not a guarantee for arbitrary fields. See the [implementation notes](Backflat/DEVELOPMENT.md) (Russian).

**Dependencies**: numpy, astropy, scipy; `diplib==3.6.1` for `fast`, pygame for GUI. `--no-gui --median-mode exact` needs neither of the last two. External engines and their models are not PULSAR dependencies and are never installed or activated by this script. `--sxt` uses a licensed RC-Astro CLI (`--sxt-exe FILE` overrides PATH). `--starnet` uses StarNet2 with FITS and `--linear` support (2.6+; `--starnet-exe FILE` overrides PATH); legacy TIFF-only StarNet++ is rejected. See [RC-Astro](https://www.rc-astro.com/) and the [official StarNet CLI reference](https://starnetastro.com/documentation/starnet/command-line-tool/). Engines receive a reversibly scaled common RGB range and results are returned to original units. `--starless` works without either engine. Every source uses the orientation check described above. The cache retains raw engine row order; the `backflat-starless-v3-raw-y` key rejects older conventions, including `:sxt-flip-y-v1`. Cached frames pass through the same check on each read, preventing cumulative flips. Real StarNet2 was unavailable in the development environment; its adapter and both row orders were tested with a simulated engine.

```bash
backflat rgb.fit corrected.fit --starless starless.fit
backflat rgb.fit corrected.fit --starless starless.fit --out-back sky.fit --out-mask objects.fit
backflat rgb.fit corrected.fit --starless starless.fit --mask back_mask.fit --no-gui -y
backflat rgb.fit corrected.fit --sxt
backflat rgb.fit corrected.fit --starless starless.fit --median-mode exact
```

Full-size medians and diffusion across large holes can take minutes. Apply runs in a worker thread so the window remains responsive; this is not a real-time filter. Implementation findings, measurements and limitations: [Backflat/DEVELOPMENT.md](Backflat/DEVELOPMENT.md) (Russian).

---

### cosme.py

**Purpose**: Hot pixel correction from coordinate list.

**Algorithm**: Replaces hot pixels with mean value of neighbors (3×3).

**Syntax**:
```
cosme.py input_spec output_spec cosme.lst [-t]
```

**Parameters**:
- `input_spec` — input files
- `output_spec` — output files
- `cosme.lst` — hot pixel list (format: `P x y`)
- `-t` — test mode: creates mask instead of correction

**cosme.lst format**:
```
P 123 456
P 789 101
# comment
```

**Examples**:
```bash
cosme light0001.fit clean0001.fit cosme.lst
cosme image.fit mask.fit cosme.lst -t
```

---

### make_cosme.py

**Purpose**: Generate hot pixel list from master dark.

**Alias**: `find_hot` (the `find_hot` command calls this same script)

**Algorithm**: Finds 10000 brightest pixels in the image.

**Syntax**:
```
make_cosme.py input.fit cosme.lst
```

**Parameters**:
- `input.fit` — master dark
- `cosme.lst` — output list file

**Examples**:
```bash
make_cosme master_dark.fit cosme.lst
```

---

### makedark.py

**Purpose**: Automatic master dark and cosmetic correction list creation from raw darks.

**Meta-script**: Uses sub.py, med.py, make_cosme.py.

**Algorithm**:
1. Scans input files, selects those with `IMAGETYP='Dark Frame'`
2. Groups by exposure time (`EXPTIME` or `EXPOSURE`)
3. For each group:
   - Subtracts bias from each dark
   - Median combines
   - Generates hot pixel list

**Syntax**:
```
makedark.py input_spec [bias_spec]
```

**Parameters**:
- `input_spec` — directory OR mask OR dark sequence
- `bias_spec` — optional: numeric constant OR FITS file OR bias file list/mask (default 0)

**Output files** (to current directory):
- `dark<exp>.fit` — master dark for each exposure
- `cosme<exp>.lst` — hot pixel list
- `bias.fit` — master bias (if bias file list was specified)

**Name format**: `dark300s.fit` (≥1s), `dark500ms.fit` (<1s), `dark500mks.fit` (microseconds, <1ms — so 0.0005s is not lost as `0ms`)

**Examples**:
```bash
makedark /path/to/darks                   # all darks from folder, bias=0
makedark dark0001.fit                     # dark sequence, bias=0
makedark *.fit 1024                       # mask, bias=constant
makedark /path/to/darks master_bias.fit   # with ready master bias
makedark /path/to/darks bias0001.fit      # will create bias.fit from sequence
```

---

### makeflat.py

**Purpose**: Automatic master flat creation for each filter from raw flats.

**Meta-script**: Uses sub.py, ngain.py, med.py, cosme.py, makedark.py.

**Algorithm**:
1. Scans input files, selects those with `IMAGETYP='Flat Frame'` (or all matched files if `--ignore-type` is given)
2. Groups by filter (`FILTER`)
3. Validates: all files in group must have same exposure
4. Searches for `dark<exp>.fit` and `cosme<exp>.lst` (first in current, then in input directory)
5. If darks not found — runs `makedark` automatically
6. For each filter group:
   - Subtracts corresponding dark
   - Normalizes (ngain) to target_median
   - Median combines
   - Applies cosmetic correction

**Syntax**:
```
makeflat.py input_spec [target_median] [--filter NAME] [--ignore-type]
```

**Parameters**:
- `input_spec` — directory OR mask OR flat sequence
- `target_median` — optional: target median for normalization (default 5000)
- `--filter NAME` — force ALL flats to filter NAME, ignoring the FILTER header, and stamp `FILTER=NAME` into the master. For when an external filter was shot but the wheel/header reported another (e.g. `--filter Ha` → `flat_h.fit`).
- `--ignore-type` — treat EVERY matched file as a flat, ignoring the `IMAGETYP` header (e.g. sky flats whose acquisition software left `IMAGETYP` unset). Default: strict, only `IMAGETYP='Flat Frame'` files are used.

**Output files** (to current directory):
- `flat_<filter>.fit` — master flat for each filter

**Filter codes**:
| FILTER | File code |
|--------|-----------|
| OIII | flat_o.fit |
| SII | flat_s.fit |
| Ha | flat_h.fit |
| L | flat_l.fit |
| R | flat_r.fit |
| G | flat_g.fit |
| B | flat_b.fit |
| (other) | flat_<full_name>.fit |

**Examples**:
```bash
makeflat /path/to/flats                   # all flats from folder, median=5000
makeflat /path/to/flats 10000             # with different target_median
makeflat flat*.fit                        # file mask
makeflat @list.txt 8000                   # from list
makeflat /path/to/flats --filter Ha       # external Ha (headers say L) -> flat_h.fit, FILTER=Ha
makeflat skyflat_l*.fit --ignore-type     # sky flats with no IMAGETYP -> all treated as flats
```

---

### darkopt.py

**Purpose**: Optimized dark subtraction with K coefficient fitting.

**Formula**: `result = input - K * dark`

**K fitting algorithm**:
- Splits image into 64×64 tiles
- Excludes tiles with zeros or saturation
- Selects darkest tile
- Computes K using least squares method

**Syntax**:
```
darkopt.py input_spec output_spec master_dark.fit [cosme.lst]
```

**Parameters**:
- `input_spec` — input files
- `output_spec` — output files
- `master_dark.fit` — master dark
- `cosme.lst` — optional hot pixel list

**Examples**:
```bash
darkopt light0001.fit opt0001.fit master_dark.fit
darkopt light0001.fit opt0001.fit dark.fit cosme.lst
```

---

### sortfits.py

**Purpose**: Sort FITS files by observation time, split into sessions.

**Syntax**:
```
sortfits.py input_spec output_pattern [-s|--sessions] [--gap-hours H]
```

**Parameters**:
- `input_spec` — input files
- `output_pattern` — output name pattern
- `-s`, `--sessions` — session mode (output names: `<base>_Sssss_Fffff.fit`)
- `--gap-hours H` — gap in hours for session splitting (default 1.0)
- `--auto` — auto-naming mode: output names based on FITS headers: `{OBJECT}_exp{TIME}_{FILTER}[_S{SSSS}]_{NNNN}.fit`
- `--name NAME` — override OBJECT header value (use with --auto)
- `--group-num` — restart numbering per group (use with --auto)

**Examples**:
```bash
sortfits light0001.fit sorted0001.fit
sortfits *.fit session.fit --sessions --gap-hours 2
sortfits *.fit sorted/ --auto
sortfits *.fit sorted/ --auto --name NGC1097
sortfits *.fit sorted/ --auto --group-num
```

---

### autosolve.py

**Purpose**: Astrometric solving (WCS), reprojection to tangent plane (TAN), subpixel alignment.

**Features**:
- Uses astrometry.net (solve-field) via WSL
- Reprojection to gnomonic (TAN) projection
- Subpixel alignment via FFT
- WCS refit from .corr files
- Supports RGB FITS input — solves on green channel, reprojects all three channels
- Accepts FITS or JPEG input; a JPEG input yields a JPEG output with the solved WCS packed into its header

**Syntax**:
```
autosolve.py [options] input_spec output_spec
```

**Main options**:
- `--no-solve` — skip astrometric solving
- `--rectify` — reproject to tangent plane (TAN)
- `--rect-center-ra` — projection center RA (degrees)
- `--rect-center-dec` — projection center Dec (degrees)
- `--individual` — separate projection center for each file
- `--align` — subpixel alignment
- `--ref file.fit` — reference frame for alignment
- `--scale-low`, `--scale-high` — scale range (arcsec/pixel)
- `--radius` — search radius (degrees)
- `--no-rotate` — rectify without derotation — corrects distortion while preserving field rotation. No size change, no black borders. For mosaics and surveys.
- `--reuse-wcs` — if the input already carries a ready WCS (our JPEG with WCS in a COM marker, or a plain solved FITS), skip solve-field and reproject straight from it (with `-r`; `--no-rotate` strips SIP, edges = 0). No WCS → warning + normal solve. JPEG in → JPEG out; FITS in → FITS (`_rect.fit`), display JPEG via `fits2tiff` separately.
- `--jpeg [Q]` — JPEG output quality 1–100 (default 99); applies when the input is a JPEG
- `--fovx D` / `--fovy D` — field of view width / height in **degrees**; the pixel scale is computed from it (give one)
- `--ra V` / `--dec V` — search centre: decimal **degrees** or sexagesimal (RA in **hours**)
- `--name "ID"` — search centre from an object name via SIMBAD/Sesame
- `--radius D` — search-cone radius (degrees)
- `--downsample N` — source-extraction downsampling (default 1; 2–4 speeds up large frames)

**Reprojection (--rectify)**:
Transforms image to gnomonic (TAN) projection — projection onto a plane tangent to the celestial sphere. By default center is taken from first file; can be set explicitly via `--rect-center-ra` and `--rect-center-dec`.

- `--rect-method {wcsresample,interp,exact}` — resampling engine (default `wcsresample`; `interp` = bilinear, `exact` = highest fidelity).

Out-of-footprint (no-data) pixels after rectification are always set to **0** (black = no-data): tile/overlay consumers rely on this for clean edge fades, and mosaic/stacking must exclude them via a coverage mask anyway. (Filling with the median would fabricate grey 'sky' where there is no data — fake content, avoided by policy.)

**JPEG input/output**:
When the input is a JPEG, autosolve decodes it, solves, and writes the result back to a JPEG with the solved WCS packed into a COM marker (the same format fits2tiff writes). Output: `<base>_wcs.jpg` (and `<base>_rect.jpg` with `--rectify`). If the input JPEG already carries an embedded FITS header (e.g. exported by fits2tiff), acquisition hints `FOCALLEN`/`RA`/`DEC` are recovered from it so the solve runs faster. Requires Pillow. A JPEG input always yields a JPEG output (FITS output is not available for JPEG input).

A header with coordinates (`RA`/`DEC` or `OBJCTRA`/`OBJCTDEC`) speeds up the solve even without `FOCALLEN`: the search is constrained to a cone around those coordinates (a wide one when the scale is unknown) instead of an all-sky search.

**Solve hints (scale and position)**:
A processed JPEG usually carries no header with `FOCALLEN`/coordinates, so solve-field falls back to a slow blind search over the whole sky and all scales. Hints make the solve fast (and often possible at all).

*Scale* — via the field of view in **degrees** (`--fovx` = width, `--fovy` = height; give one). The pixel scale (arcsec/px) is computed from the frame size, with a ±25 % window for estimation error:
```bash
--fovx 1.1     # 1.1-deg-wide field (= 66')
--fovy 0.5     # 0.5-deg-tall field (= 30')
```
The FOV must be **reasonably accurate** (±25 % window): a gross error (e.g. 28° for a true 41° field) pushes the real scale outside the window and the solve fails. Rule of thumb: 50 mm on full-frame → ~40° wide.

*Position* — three notations (all equivalent for Abell 35):
```bash
--ra 193.39 --dec -22.87            # decimal DEGREES
--ra "12 53 32" --dec "-22 52 23"   # sexagesimal: RA in HOURS, Dec in degrees
--ra 12:53:32   --dec -22:52:23     # separator: space or colon
--name "PN A66 35"                  # by object name via SIMBAD
```
Key: a decimal `--ra` is **degrees** (not hours!), a sexagesimal `--ra` is **hours**. `--ra/--dec` take precedence over `--name`.

About `--name`: names resolve per SIMBAD's rules. Mind ambiguous names — `"Abell 35"` is the galaxy cluster; the planetary nebula is `"PN A66 35"`.

*Radius* — `--radius 5` (degrees; default from FOV, else wide). *Downsampling* — `--downsample 2` (2–4 speeds up large frames; was hardcoded to 1).

*Index coverage*: before solving, autosolve **checks** whether any installed index suits the frame scale and, if none does, prints a warning telling which index scales to download (and from where). Manually: `wsl bash -lc "ls /usr/share/astrometry"` lists installed indexes; `-v` shows which ones solve-field tries.

**Output name**: if an output is given, the solved result takes that **exact** name (no suffix added); if omitted, files are written next to the inputs with a `_wcs` (and `_rect` with `--rectify`) suffix.

**Examples**:
```bash
autosolve light0001.fit solved0001.fit
autosolve --rectify --rect-center-ra 180.5 --rect-center-dec 45.2 *.fit out0001.fit
autosolve *.jpg --jpeg 95            # solve JPEGs, return JPEGs with WCS in the header
# Header-less JPEG with name + field-of-view hints:
autosolve helix.jpg helix_wcs.jpg --name "NGC 7293" --fovy 0.5 --downsample 2 --jpeg 99
```

**Installing astrometry.net (Windows, via WSL)**:

```bash
# 1. Install WSL (from PowerShell as Administrator):
wsl --install

# 2. In WSL, install astrometry.net:
sudo apt update
sudo apt install astrometry.net

# 3. Download index files (choose based on your field of view):
#    http://data.astrometry.net/4200/
#    Files index-42XX.fits — number determines the size of the star patterns:
#      4200-4206 = 2'-22'   (narrow field, small sensor / long focal length)
#      4207 = 22'-30'    (4200 to 4207 are split into several files each)
#      4208 = 30'-42'
#      4209 = 42'-60'
#      4210 = 1°-1.4°
#      4211 = 1.4°-2°
#      4212 = 2°-2.8°
#      4213 = 2.8°-4°
#      4214 = 4°-5.7°
#      4215 = 5.7°-8°
#      4216 = 8°-11°
#      4217 = 11°-17°
#      4218 = 17°-23°
#      4219 = 23°-33°   (ultra wide-angle)
#    Download those between about 10% and 100% of your telescope/lens FOV.

# Example downloads:
cd /usr/share/astrometry
sudo wget http://data.astrometry.net/4200/index-4212.fits
sudo wget http://data.astrometry.net/4200/index-4213.fits

# 4. Verify installation:
solve-field --help
```

**Python dependencies**: scipy, reproject (`pip install scipy reproject`)

---

### fits2tiff.py

**Purpose**: Convert FITS images to TIFF, JPEG, or PNG.

**Features**:
- Output format determined by file extension (`.tif`, `.jpg`, `.png`) or `--format` flag
- Selectable bit depth: 8-bit (stretch), 16-bit (clamp), 32-bit float (normalized to [0,1])
- Auto bit depth detection from FITS data type
- Wildcard output pattern: `*.tif` preserves input filenames
- 32-bit float normalized to [0.0, 1.0] for Photoshop compatibility
- `--stretch` — auto screen transfer (MTF-like nonlinear stretch)
- `--keepcolor` — preserve color during stretch (stretches luminance, scales RGB)
- `--bin 2|4` — downscale by 2x or 4x before saving
- `--jpeg Q` — JPEG quality (1-100, default 95)

**Dependencies**: Pillow (`pip install Pillow`)

**Syntax**:
```
fits2tiff.py [--bits 8|16|32] [--format tiff|jpeg|png] [--stretch] [--keepcolor] [--bin 2|4] [--jpeg Q] [--flip] input_spec output_spec
```

**Parameters**:
- `input_spec` — input files (standard formats: file, mask, sequence, @list)
- `output_spec` — output `.tif`/`.jpg`/`.png` file, numbered pattern, or wildcard
- `--bits 8` — linear stretch [min,max] → [0,255], uint8
- `--bits 16` — clamp to [0,65535], uint16
- `--bits 32` — normalize [min,max] → [0.0,1.0], float32
- (no --bits) — auto: int8/uint8→8, int16/uint16→16, everything else→32
- `--format F` — output format: tiff, jpeg, png (default: by extension)
- `--stretch` — nonlinear auto stretch for screen display; honors `--bits` for TIFF (16/32 = stretched TIFF without banding), JPEG/PNG stay 8-bit
- `--keepcolor` — preserve color during stretch
- `--bin 2|4` — downscale by 2x or 4x
- `--jpeg Q` — JPEG quality (1-100)
- `--flip` — vertical flip (FITS bottom-left → TIFF top-left)

JPEG and PNG output automatically embeds the full FITS header as metadata (WCS coordinates, object name, exposure, etc.)

**Examples**:
```bash
# Single file (auto bit depth)
fits2tiff image.fit image.tif

# Batch conversion preserving filenames
fits2tiff *.fit *.tif

# 8-bit for previews
fits2tiff --bits 8 light0001.fit preview0001.tif

# JPEG with auto stretch for previews
fits2tiff --stretch --bin 2 *.fit *.jpg

# Stretched 16-bit TIFF (no banding, for further editing)
fits2tiff sum_l.fit out_l.tif --stretch --bits 16

# Numbered output
fits2tiff --bits 16 *.fit out0001.tif
```

---

### tiff2fits.py

**Purpose**: Convert TIFF images back to FITS format with header recovery.

**Features**:
- Automatic header recovery from existing output FITS file being overwritten
- Explicit header source via `--header`
- Supports TIFF 8-bit (L), 16-bit (I;16), 32-bit float (F)
- RGB TIFF automatically converted to grayscale

**Dependencies**: Pillow (`pip install Pillow`)

**Header logic** (priority order):
1. `--header source.fit` — headers from specified file
2. Output file already exists — headers read from it before overwriting
3. Neither — minimal header (dimensions and data type only)

**Syntax**:
```
tiff2fits.py [--flip] [--header source.fit] input_spec output_spec
```

**Parameters**:
- `input_spec` — input TIFF files (file, mask, numbered sequence, @list)
- `output_spec` — output FITS file, numbered pattern (`out0001.fit`), or wildcard (`*.fit`)
- `--header F` — take FITS headers from file F (applied to all outputs)
- `--flip` — vertical flip (reverses fits2tiff --flip)

**Examples**:
```bash
# Reverse conversion — headers taken from existing .fit files being overwritten
tiff2fits *.tif *.fit

# With explicit header source
tiff2fits edited.tif result.fit --header original.fit

# Batch conversion with numbering
tiff2fits img0001.tif out0001.fit --header reference.fit
```

**Typical workflow** (Photoshop):
```bash
# 1. Export to TIFF
fits2tiff *.fit *.tif

# 2. Edit in Photoshop, save .tif

# 3. Import back — headers picked up from existing .fit files
tiff2fits *.tif *.fit
```

---

### raw2fits.py

**Purpose**: Convert Camera RAW files to FITS with raw Bayer sensor data. Currently supports Canon CR2/CR3.

**Features**:
- Default mode: raw CFA Bayer mosaic (2D monochrome uint16, original sensor values)
- Optional `--debaer`: linear demosaicing to 3-channel RGB FITS (uint16)
- Full EXIF to FITS header mapping (camera, exposure, ISO, date, temperature)
- Built-in CR3 ISOBMFF parser (no external tools needed for Canon's new format)
- Canon MakerNote parsing for camera body temperature (CCD-TEMP)
- Auto dark/light frame detection based on bright pixel fraction
- Wildcard output pattern: `*.fit` preserves input filenames

**Dependencies**: rawpy (`pip install rawpy`), exifread (`pip install exifread`)

**FITS header mapping**:
| Source | FITS keyword | Description |
|--------|-------------|-------------|
| Make + Model | INSTRUME | Camera make and model |
| ExposureTime | EXPTIME, EXPOSURE | Exposure time in seconds |
| ISOSpeedRatings | GAIN | ISO speed |
| DateTimeOriginal | DATE-OBS | Observation date/time (ISO format) |
| (from DATE-OBS) | JD | Julian Date |
| Canon ShotInfo | CCD-TEMP | Camera body temperature (Celsius) |
| raw_pattern | BAYERPAT | Bayer pattern (e.g. RGGB) |
| (auto-detect) | IMAGETYP | "Dark Frame" or "Light Frame" |
| — | FILTER | "CFA" (raw) or "RGB" (debaer) |
| black_level_per_channel | BLKLVL_R/G/B/G2 | Per-channel black levels |

**Syntax**:
```
raw2fits.py [--debaer] [--debug] input_spec output_spec
```

**Parameters**:
- `input_spec` — input RAW files (file, wildcard `*.cr2`, numbered sequence `IMG0001.CR3`, @list.txt)
- `output_spec` — output FITS file, numbered pattern (`out0001.fit`), or wildcard (`*.fit`)
- `--debaer` — demosaic (debayer) to linear RGB instead of raw CFA
- `--debug` — write detailed diagnostic log (`<input_name>.log`) for each file

**Examples**:
```bash
# Single file
raw2fits IMG_0001.CR2 test.fit

# Batch — preserve filenames
raw2fits *.cr3 *.fit

# Numbered output
raw2fits IMG0001.CR3 out0001.fit

# Demosaiced RGB
raw2fits --debaer *.cr3 *.fit

# Debug mode (creates .log files)
raw2fits --debug IMG_0001.CR3 test.fit
```

---

### fft_align.py

**Purpose**: FFT-based frame alignment (rotation, scale, subpixel shift).

**Features**:
- Phase correlation for shift detection
- Pyramidal angle and scale search
- Post-processing: local affine correction
- Parallel processing

**Syntax**:
```
fft_align.py reference input_spec output_spec [options]
```

**Main options**:
- `--superfine` — high-precision pyramidal mode
- `--post-correction` — local affine correction
- `--max-angle N` — maximum search angle (default 5°)
- `--scale-delta N` — scale range ±N (default 0.01)
- `--flux` — flux preservation mode (linear interpolation)

**Examples**:
```bash
fft_align ref.fit light0001.fit aligned0001.fit
fft_align ref.fit *.fit out0001.fit --superfine --post-correction
fft_align ref.fit light0001.fit aligned0001.fit --flux --max-angle 2
```

---

### absession.py

**Purpose**: Generate AstroBin-compatible CSV acquisition session list from FITS files.

**Features**:
- Recursive directory scanning for FITS files
- Two modes: FITS header reading (default) or filename parsing (`--parsename`, no dependencies)
- Session date from DATE-OBS header (or file mtime as fallback); pre-noon files count as previous evening
- Grouping by date, filter, and exposure time
- CSV output compatible with AstroBin's CSV import format
- Summary statistics per filter

**Dependencies**: astropy (default mode), none (`--parsename` mode)

**AstroBin Filter IDs**:

> **IMPORTANT:** The filter IDs in the script are EXAMPLES. You MUST edit the
> `ASTROBIN_FILTER_IDS` dictionary in `absession.py` to match YOUR filters
> on AstroBin. Search for your filter at:
> `https://app.astrobin.com/equipment/explorer/filter?page=1`
> The ID is the number in the filter page URL, e.g.:
> `.../filter/4388/filter-name-...` → ID = 4388

| Filter | ID (example) |
|--------|--------------|
| L | 5652 |
| R | 5656 |
| G | 5646 |
| B | 5642 |
| Ha | 4388 |
| SII | 4396 |
| OIII | 4392 |

**Syntax**:
```
absession.py [options] [directory]
```

**Parameters**:
- `directory` — path to scan (default: current directory)
- `--parsename` — extract filter and exposure from filenames (no dependencies)
- `--out FILE` — write CSV to file (default: stdout)
- `--flat` — do not recurse into subdirectories

**Filename convention (`--parsename` mode)**:
```
Name_Type_FILTER_SeqNum_Binning_EXPOSURE_Temp.fit

Example: NGC253_L_R_54205_Bin1x1_120s_-10C.fit
         |      | | |     |      |    |
         |      | | |     |      |    +-- temperature (ignored)
         |      | | |     |      +------ exposure: 120 seconds
         |      | | |     +------------- binning (ignored)
         |      | | +------------------- sequence number (ignored)
         |      | +--------------------- FILTER: R, G, B, L, Ha, SII, OIII
         |      +----------------------- exposure type (ignored)
         +------------------------------ object name

Mosaic variant (panel number in object name, e.g. "M8_02"):
M8_02_L_G_11788_Bin1x1_120s_-10C.fit
|  |  | | |     |      |    |
|  |  | | |     |      |    +-- temperature (ignored)
|  |  | | |     |      +------ exposure: 120 seconds
|  |  | | |     +------------- binning (ignored)
|  |  | | +------------------- sequence number (ignored)
|  |  | +--------------------- FILTER: G
|  |  +----------------------- exposure type (ignored)
|  +-------------------------- mosaic panel number (ignored)
+------------------------------ object name
```
Detection: 7 fields (excl. extension) = normal frame, 8 fields = mosaic.
Only FILTER and EXPOSURE fields are used; all others are ignored.
Configure this naming pattern in APT, N.I.N.A., SGPro, or your imaging capture software.

**Session date logic**: files with DATE-OBS (or mtime) before noon are counted as part of the previous evening's session.

**Examples**:
```bash
# Current directory (reads FITS headers)
absession

# Specific directory
absession /path/to/NGC3576

# Filename parsing mode (no astropy needed)
absession --parsename /path/to/data

# Save to file
absession --out sessions.csv /path/to/data

# Non-recursive
absession --flat .
```

---

### staralign.py

**Purpose**: Star-based image registration for astronomical frames.

Automatically detects stars, matches them across frames, and aligns images with sub-pixel accuracy. Handles scale differences, rotation, mirror, and non-linear distortions (TPS). Robust to cross-filter matching (e.g. R-reference vs Ha-narrowband).

**Dependencies**: scipy, sep

**Operating modes:**

1. **With `--ref`** — align all target frames to the given reference frame by stars.
2. **Without `--ref`, several frames (default)** — align all frames to the **first** frame.
3. **Without `--ref`, a single file or `--rgb`** — chromatic correction: align R and B channels to G within each file (atmospheric refraction + chromatic aberration).

**Syntax**:
```
staralign input_spec output_spec [--ref reference.fit] [options]
staralign *.fit out0001.fit                 (no --ref: align to the first frame)
staralign color.fit corrected.fit           (single file: chromatic correction)
staralign *.fit out0001.fit --rgb           (chromatic correction on each file)
```

**Parameters**:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--ref FILE` | first frame | Reference frame (omitted → defaults to the first input frame) |
| `--model {tps\|projective}` | tps | Registration model |
| `--smoothness F` | 0.25 | TPS smoothness (0 = exact interpolation) |
| `--descriptors N` | 20 | Pentagons per star (5-50) |

**Matching parameters:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--hash-tol F` | 0.05 | Pentagon hash tolerance in 6D. Increase to 0.1-0.15 for cross-filter |
| `--angle-tol F` | 0.15 | Angular verification tolerance (radians). Increase to 0.25-0.3 for sparse fields |
| `--min-vote N` | 2 | Min hash votes per star pair. Set to 1 for difficult cases |
| `--tolerance F` | 3.0 | RANSAC inlier tolerance (pixels). Increase to 5-10 for large distortion |

**Star detection:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--snr F` | 5.0 | Detection SNR threshold (lower = more stars) |
| `--max-stars N` | 150 | Initial max stars. Auto-retries with 2x, 2.5x, 3x on failure |
| `--no-retry` | off | Disable auto-retry with more stars |

**Other:**

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--threads N` | CPU-1 | Worker threads (forced to 1 in --debug mode) |
| `--debug` | off | Detailed per-frame diagnostics and timing |
| `--no-mirror` | off | Disable mirror fallback |
| `--rgb` | off | Chromatic correction (R,B→G) within each input file, instead of aligning frames |

**Auto-retry**: on matching failure, automatically retries with more stars: levels [N, 2N, 2.5N, 3N], capped by detected count. Disable with `--no-retry`.

**Recommended settings for difficult cases:**

| Scenario | Recommended Settings |
|----------|---------------------|
| Same filter, same scope | defaults work |
| Cross-filter (R vs Ha) | `--max-stars 200` |
| Different focal lengths | `--tolerance 5` or higher |
| Very sparse field (<30 stars) | `--min-vote 1 --angle-tol 0.25` |
| Very different star counts | `--max-stars 300 --hash-tol 0.1` |

**Output**: each line shows `[N/M] filename: OK inliers, tps_pairs, residual_px` or `FAIL reason`.
- **inliers** — star pairs that survived RANSAC outlier rejection
- **tps_pairs** — star pairs used for final TPS warp (typically 30-300)
- **residual_px** — median positional error in pixels (lower = better)

Final summary: counts, timing, list of failed files.

**Examples**:
```bash
# Align all frames to reference
staralign *.fit out0001.fit --ref ref.fit

# Cross-filter: R-reference, Ha-targets
staralign Ha_*.fit aligned0001.fit --ref R_ref.fit --max-stars 200

# Multi-threaded
staralign *.fit out0001.fit --ref ref.fit --threads 4

# No --ref: align all frames to the first
staralign *.fit out0001.fit

# Chromatic correction in a single RGB file
staralign color.fit corrected.fit

# Batch chromatic correction (per-channel, each file)
staralign *.fit out0001.fit --rgb
```

---

## Dependencies

**Required**:
- Python 3.6+
- numpy
- astropy

**For advanced features**:
- scipy (fft_align, autoflat, autosolve, staralign)
- reproject (autosolve reprojection)
- astrometry.net (autosolve solving)
- Pillow (fits2tiff, tiff2fits, autosolve JPEG input/output)
- rawpy (raw2fits)
- exifread (raw2fits)
- sep (bestof, rgbbalance --autostar, sub --continuum, staralign)
- xisf (xisf2fits)

---

## Installation

**Windows — one-click installer:** run `setup.bat` in the project root. It checks Python, installs dependencies, and adds commands to PATH.

**PATH only (no dependency install):** run `Commands\setup.bat` to add the Commands folder to PATH.

After that, scripts are available as commands: `add`, `sub`, `med`, `calibrate`, etc.

On Linux, run scripts directly with python:
```bash
python Add/add.py --help
```

---

### binxy.py

**Purpose**: Software 2×2 / 4×4 pixel binning.

Reduces image dimensions by summing adjacent pixels. Supports 2D (H×W) and 3D (N×H×W) FITS images.

**Syntax**:
```
binxy input_spec output_spec --2|--4 [--keep_bitness]
```

**Parameters**:
- `--2` — 2×2 binning (reduce dimensions by 2)
- `--4` — 4×4 binning (two passes of 2×2)
- `--keep_bitness` — integer: divide sum by 4, keep original dtype (no promotion)

**Behavior by dtype**:

| Input | Operation | Output |
|-------|-----------|--------|
| Integer | Sum 2×2 block | Same or promoted if overflow (8→16→32→64) |
| Integer + `--keep_bitness` | Sum 2×2 → `// 4` | Same as input |
| Float | Average 2×2 block (×0.25) | Same as input |

Updates headers: `XPIXSZ`, `YPIXSZ`, `XBINNING`, `YBINNING`. Odd dimensions cropped to even.

**Examples**:
```bash
# 2x2 binning
binxy img0001.fit out0001.fit --2

# 4x4 binning (sequence)
binxy img0001.fit out0001.fit --4

# 2x2, keep original dtype (integer divide by 4)
binxy img0001.fit out0001.fit --2 --keep_bitness
```

---

### crop.py

**Purpose**: Crop FITS images by size/center or margins.

Two modes: fixed output size with center point, or trim margins from edges. Supports auto-centering on the brightest object. Out-of-bounds regions are zero-padded.

**Syntax**:
```
crop input_spec output_spec [options]
```

**Mode 1 — Crop to size**:
- `--width WW` — output width in pixels
- `--height HH` — output height in pixels
- `--center XX YY` — center point (default: image center)
- `--autocenter [P]` — auto-detect center by brightness (P = threshold, default 50)
- `--positions FILE` — per-file centers from CSV

**Positions CSV format**:
```
filename,cx,cy
009A7220.fit,1960,1091
009A7221.fit,1960,1091
```
Extra columns (e.g. `radius`) are ignored.

**Mode 2 — Trim margins**:
- `--top N`, `--bottom N`, `--left N`, `--right N` — pixels to trim

**Examples**:
```bash
# Crop 1000x1000 from image center
crop img.fit out.fit --width 1000 --height 1000

# Crop around specific point
crop img.fit out.fit --width 1000 --height 1000 --center 3000 2000

# Auto-center on brightest object
crop img.fit out.fit --width 1000 --height 1000 --autocenter

# Trim margins
crop img0001.fit out0001.fit --top 100 --bottom 100 --left 200 --right 200
```

---

### flip.py

**Purpose**: Mirror FITS images along the X and/or Y axis (a pixel flip).

**IMPORTANT - terminology.** "Flip along an axis" is ambiguous in everyday
speech and people pick the wrong axis about half the time. Here a flip means
REVERSING THAT COORDINATE, defined strictly by the pixel formula:
- `--y` - flip along Y: `Ynew = H - Yold - 1` (reverse the row index) -> TOP <-> BOTTOM (vertical flip, image upside down). Left/right are NOT changed.
- `--x` - flip along X: `Xnew = W - Xold - 1` (reverse the column index) -> LEFT <-> RIGHT (horizontal mirror). Top/bottom are NOT changed.

So "flip along Y" reverses the Y coordinate (top<->bottom); it is NOT a reflection across the Y-axis line (that would be left<->right, i.e. `--x`). When in doubt, trust the coordinate formula, not the words.

Axes may be combined (`--x --y` = a 180-degree rotation). Pixel values and dtype are preserved exactly (a flip is a lossless, reversible geometric remap). WCS keywords are NOT adjusted (pixel flip only). Supports 2D and 3-channel (3×H×W or H×W×3) - only the spatial axes are flipped.

**Syntax**:
```
flip input_spec output_spec (--x | --y | --x --y)
```

**Parameters**:
- `--y` - flip along Y: `Ynew = H - Yold - 1`, top <-> bottom (vertical flip)
- `--x` - flip along X: `Xnew = W - Xold - 1`, left <-> right (horizontal mirror)
- at least one axis required; both may be given

**Examples**:
```bash
# Vertical flip (top <-> bottom)
flip in.fit out.fit --y

# Horizontal mirror (left <-> right), batch
flip *.fit flipped/ --x

# Both axes = 180-degree rotation
flip in.fit out.fit --x --y
```

**Dependencies**: numpy/astropy only (batch_utils).

---

### debayer.py

**Purpose**: Demosaic Bayer-pattern FITS images to 3-channel RGB.

Input: 2D monochrome FITS with CFA Bayer pattern (H×W).
Output: 3-channel RGB FITS (3×H×W).

**Syntax**:
```
debayer input_spec output_spec [--pattern PAT] [--method METHOD]
```

**Parameters**:
- `--pattern PAT` — Bayer pattern: RGGB, BGGR, GRBG, GBRG (default: from BAYERPAT header or RGGB)
- `--method METHOD` — demosaicing algorithm

**Methods**:

| Method | Quality | Speed | Dependency |
|--------|---------|-------|------------|
| `bilinear` | Basic | Fast | None (numpy) |
| `vng` | High (VNG) | Moderate | OpenCV (`pip install opencv-python`) |

**Examples**:
```bash
# Default (bilinear, pattern from header)
debayer img0001.fit out0001.fit

# VNG with explicit pattern
debayer *.fit rgb/ --method vng --pattern RGGB
```

---

### hotfix.py

**Purpose**: Remove single hot (and cold) pixels from FITS images.

For each pixel, computes mean and std of its 8 neighbors. If the pixel exceeds `mean + N*sigma`, replaces it with the neighbor mean. Stars are preserved: their PSF spans multiple pixels, so neighbors are also bright. Fully vectorized (no Python pixel loops). Supports 2D and 3D FITS.

**Syntax**:
```
hotfix input_spec output_spec [options]
```

**Parameters**:
- `--sigma N` — detection threshold in standard deviations (default 5)
- `--floor N` — minimum noise level in ADU (default: auto)
- `--cold` — also fix cold (dead) pixels below `mean - N*sigma`
- `--debug` — diagnostic output for the first file

**Examples**:
```bash
# Default (5 sigma, hot only)
hotfix img0001.fit out0001.fit

# Stricter threshold
hotfix *.fit fixed/ --sigma 7

# Fix both hot and cold pixels
hotfix img0001.fit out0001.fit --sigma 4 --cold
```

---

### mtf.py

**Purpose**: Nonlinear brightness stretch with auto levels and color preservation.

Applies tone curve: `mtf(x, m) = (1-m)*x / (m + x*(1-2*m))`

**Syntax**:
```
mtf input_spec output_spec K [K2 K3 ...] [options]
mtf input_spec output_spec --median T [options]
mtf input_spec output_spec --inverse
```

**Parameters**:
- `K [K2 ...]` — midtones balance values (0..1). Multiple K: result = average of all MTFs. Duplicates act as weights.
- `--median T` (`-m T`) — instead of giving K, auto-pick K so the image median maps to T (0..1); for color the median is taken from luminance. Mutually exclusive with K.
- `--zero` (`-z`) — zero handling for aligned/invalid borders: ignore zeros when computing `--median`, and restore the input's zero pixels in the output so MTF never shifts a 0 to a non-zero value.
- `--auto` — auto black/white level detection (linked for color images)
- `--keepcolor [K]` — preserve color via luminance ratio scaling
- `--keepcolor-hsl [K]` — preserve color via HSL (better for aggressive stretch)
- `--equal` — equal-weight luminance (R+G+B)/3 instead of (R+2G+B)/4
- `--inverse` — numerically undo a previously applied MTF and restore the linear data. Takes only input and output (no K). Errors if no record is present or the transform was non-invertible.

**Reversible transform**: every forward run records the exact transform in the FITS header (`MTFINV` flag plus `MTFK`/`MTFBLK`/`MTFWHT`/`MTFNMIN`/`MTFNMAX`/`MTFLUM`/`MTFCOL`), so `--inverse` restores linearity by the numbers — e.g. stretch → star removal → `--inverse`. Inversion is exact only for non-saturated pixels (values clipped to 0/1 are lost); keep float between the two passes for best fidelity. Non-invertible: multiple K, `--clip`, or a partial `--keepcolor` blend (`0<K<1`).

**Examples**:
```bash
mtf img.fit out.fit 0.2
mtf img.fit out.fit 0.1 0.1 0.4 --auto
mtf img.fit out.fit 0.01 --keepcolor-hsl --auto
mtf img.fit out.fit --median 0.25 --auto
mtf aligned.fit out.fit --median 0.25 --auto --zero
mtf stretched.fit linear.fit --inverse
```

---

### makemask.py

**Purpose**: Build processing masks from FITS images.

Optional pipeline, applied in this order:
1. colour -> greyscale via `g = (R + 2*G + B) / 4` (only for 3-channel input)
2. black/white clip + linear stretch (`--black` / `--white`). Each endpoint is given in ONE of two modes:
   - **percentile** - with a trailing `%` sign (0..100): the endpoint sits at that brightness percentile of the frame. E.g. `--white 90%` puts white at the 90th percentile (the brightest 10% saturate to white).
   - **absolute brightness** - without `%`: a 0..1 value read as a fraction of the format's full scale. Full scale is the dtype maximum for integer frames (65535 for uint16, 255 for uint8, ...) and 1.0 for float. E.g. `--black 0.01` is 0.01 on a float frame and `0.01*65535` on a uint16 frame.

   The two modes may be **mixed** (e.g. `--black 1% --white 0.95`). Both endpoints are computed on the ORIGINAL frame, BEFORE the stretch, which then maps [black_level, white_level] onto the full output range (integer: [0, dtype max]; float: [0, 1]). White, like black, is measured from 0 (an absolute level, not "the top X %"). The defaults are `--black 0 --white 1` (absolute): a true no-op, the frame is unchanged. The form `--black 0% --white 100%` also clips nothing, but it stretches the frame's actual min/max onto the full range (a min-max normalization) - identical to the input only when the frame already spans the full range. Giving either endpoint is enough; the other falls back to its default. The resolved black level must be strictly below white, otherwise an error is raised.
3. morphological grow/shrink by a circular aperture (`--grow R`): R>0 dilates (stars grow, max filter), R<0 erodes (min filter); applied BEFORE inversion
4. inversion (`--invert`): negative image, done last

Output is always single-channel. The input dtype is preserved.

**Syntax**:
```
makemask.py input_spec output_spec [options]
```

**Parameters**:
- `input_spec` - single file, wildcard (*.fit), numbered, or @list.txt
- `output_spec` - single file, numbered pattern, or directory
- `--black LEVEL` - black point (maps to 0). Two modes: `90%` - percentile (0..100); `0.01` - absolute brightness, a fraction of full scale (0..1)
- `--white LEVEL` - white point (maps to full scale), same two modes. Giving either enables the stretch; the missing side defaults to black `0` / white `1`. Modes may be mixed. Requires resolved black < white.
- `--grow R` - circular aperture radius (px): R>0 grows (max), R<0 shrinks (min); before inversion
- `--invert` - negative image (done last)

**Examples**:
```bash
# Mixed: black at absolute 0.01 (=0.01*full scale), white at the 90th percentile (brightest 10% -> white)
makemask src.fit mask.fit --black 0.01 --white 90%

# Mixed: black at the 1st percentile, white at absolute 0.95 of full scale
makemask src.fit mask.fit --black 1% --white 0.95

# Star mask: isolate bright by percentile, grow, invert (protect the background)
makemask light.fit starmask.fit --black 92% --white 99.8% --grow 3 --invert

# Colour frame -> grey mask
makemask rgb.fit mask.fit --black 50% --white 99%
```

**Note for float frames**: in absolute mode float full scale is taken as 1.0. For linear float frames with an arbitrary range use percentile mode (`--black 1% --white 99%`), not absolute fractions.

**Dependencies**: scipy (morphology).

---

### blend.py

**Purpose**: Combine two FITS images through an opacity mask.

The mask is a greyscale image whose value is the OPACITY of the operand at each pixel. With the normalized mask m in [0, 1]:

```
output = source * (1 - m) + operand * m
```
- white mask pixel (m = 1) -> output = operand
- black mask pixel (m = 0) -> output = source
- grey mask pixel (m = 0.5) -> arithmetic mean of source and operand

Mask normalization: scaled to [0, 1] by its OWN full scale - the dtype maximum for integer masks (65535 for uint16, 255 for uint8, ...) and 1.0 for float masks (a float mask must already be in [0, 1]). A colour mask is reduced to grey with `(R + 2*G + B) / 4`; non-finite pixels map to 0 (fully source).

**Syntax**:
```
blend.py source output mask operand [--mtf [K]] [--invert] [-o N]
blend.py source output operand -o N [--mtf [K]] [--invert]      (no mask)
```

The final opacity `m` is built in THIS ORDER:
1. base - the mask (normalized to [0,1]) or, if no mask is given, a flat `1.0`;
2. `--mtf` - reshape the base opacity's midtones;
3. `--invert` - `m -> 1 - m`;
4. `-o N` - multiply the whole result by `N`, applied LAST.

So `-o` only scales the FINAL opacity down ("do everything as usual, but at N strength"): with a mask -> a weaker mask (`m*N`), without a mask -> a flat `N`.

**Parameters**:
- `source` - base image(s): single file, wildcard (*.fit), numbered, or @list.txt
- `output` - single file, numbered pattern, or directory
- `mask` - greyscale opacity image (FITS file, or a sequence matching the source count). NOT a numeric constant. May be omitted ONLY together with `-o/--opacity` (then a flat opacity is used).
- `operand` - image blended in where opacity is high: a FITS file, a matching sequence, or a numeric constant (flat level)
- `-o N`, `--opacity N` - multiply the final opacity by `N`, applied LAST (after `--mtf` and `--invert`). `N` is a fraction in [0,1] or a percent with a `%` suffix (e.g. `0.3` or `30%`); `N` defaults to `0.5` when the flag is given without a value. With a mask it weakens it to N strength; with the mask argument omitted it gives a flat opacity `N`.
- `--mtf [K]` - apply the MTF to the BASE opacity in [0,1], BEFORE `--invert` and BEFORE `-o`. K is the midtones balance (0<K<1), same as mtf.py: K<0.5 raises opacity (more operand), K>0.5 lowers it. K defaults to 0.25 when omitted. On a flat `1.0` base (no mask) MTF has no effect - it has no midtones.
- `--invert` - use the inverted opacity (`m -> 1 - m`); AFTER `--mtf`, BEFORE `-o`. With no mask, inverting the flat `1.0` gives `0` (nothing is blended in).

**Examples**:
```bash
# Blend stars.fit over base.fit where mask.fit is bright
blend base.fit out.fit mask.fit stars.fit

# Apply the same mask at half strength (mask * 0.5)
blend base.fit out.fit mask.fit stars.fit -o 50%

# Flat 30% overlay of stars.fit (no mask)
blend base.fit out.fit stars.fit -o 30%

# An even 50/50 average of the two images
blend base.fit out.fit hi.fit -o 0.5

# Brighten the mask midtones before blending (more of hi.fit)
blend base.fit out.fit mask.fit hi.fit --mtf 0.2

# Blend where the mask is DARK instead of bright
blend base.fit out.fit mask.fit hi.fit --invert
```

`source` and `operand` must share shape and data scale; the output keeps the `source` dtype and header. 2D and 3-channel colour images are supported (a mono mask or the flat opacity is broadcast across channels). If the operand is a numeric constant, give `--mtf` an explicit K (e.g. `--mtf 0.3`) so the constant is not read as K.

**Dependencies**: numpy/astropy only (batch_utils).

---

### rgbbalance.py

**Purpose**: RGB color balance and brightness normalization for color FITS.

Neutralizes background color, applies white balance (auto or manual), and normalizes brightness across a sequence of frames. Input: 3-channel RGB FITS (3×H×W).

**Syntax**:
```
rgbbalance input_spec output_spec [options]
```

**Parameters**:
- `--auto [file]` — auto white balance: scale R & B to match Green channel range. Reference from file (default: first input)
- `--autoeach` — auto white balance computed independently per file
- `--rgb R G B` — manual per-channel scaling coefficients
- `--kmin N` — percent of darkest pixels for black level estimation (default 5)
- `--kmax N` — percent of brightest pixels for white level estimation (default 5)
- `--autostar [file]` — star-based white balance: detects stars on G channel, cross-matches with R and B (tolerance 1.5 px), measures flux via aperture photometry, computes K from total star flux ratios. More accurate than `--auto` for narrowband/broadband mixing. Reference from file (default: first input).
- `--snr N` — SNR threshold for --autostar star detection (default: 38)
- `--warmth W` — color temperature shift along Planck curve (-1..+1, default 0)

`--rgb`, `--auto`, `--autoeach`, `--autostar` are mutually exclusive. Without any — only background neutralization and inter-frame brightness normalization.

**Algorithm**:
1. Quantile medians for each channel (bottom kmin%, top kmax%)
2. Black neutralization: shift channels to average min_median
3. Color balance around black point (auto: `K_R = range_G/range_R`)
4. Brightness normalization between frames

**Examples**:
```bash
# Auto white balance
rgbbalance img0001.fit out0001.fit --auto

# Auto white balance, specific reference
rgbbalance img0001.fit out0001.fit --auto ref.fit

# Manual coefficients
rgbbalance img0001.fit out0001.fit --rgb 1.1 2.0 0.5

# Only background + brightness normalization
rgbbalance img0001.fit out0001.fit

# Star-based white balance
rgbbalance img.fit out.fit --autostar
rgbbalance img0001.fit out0001.fit --autostar ref.fit --snr 50
```

---

### stack.py

**Purpose**: Optimal weighted stacking with smooth outlier rejection.

Multi-pass pipeline: analyze frames (SNR, FWHM) → weighted average → iterative sigma-clip with fade. Frames with better signal-to-noise contribute more to the result.

**Syntax**:
```
stack.py input_spec output.fit [--sigma [N]] [--fade N] [--iter [N]] [--fwhm [K]] [--nosnr] [--equalize [K]]
```

**Weight equalization** (`--equalize [K]`, K in [0,1], opt-in, default OFF): pull every frame's stacking weight toward equal by fraction K (default 1.0 = fully equal). Disables the SNR/FWHM weighting in the SUM while keeping per-frame normalization (dark/light) and the sigma-clip fade. For frames whose SNR is not comparable (e.g. very different scales from different processing). Weights are scaled to mean 1, then `Wnew = w*(1-K) + K`; K=0 = no change. --equalize affects ONLY the final weighted sum: the sigma-clip reference, deviation map and RMS are always built from the optimal weights, so outlier rejection (fade) is identical to a default run and does not depend on K.

**Border-ring background** (`--bg-border [W]`, opt-in, default OFF): estimate each frame's sky level (`dark`) from a thin ring of data pixels just inside the real-data edge instead of the whole frame. For mosaics of mixed-footprint frames with a centred object this removes the DC seam at the footprint boundary (the ring is object-free → unbiased sky). `W` = ring width in px (default auto = 5% of the short side). The no-data exterior is found by flood-fill from the array edge (interior holes excluded); a full-frame input falls back to the outer array-border band; a degenerate ring falls back to the whole-frame background. Do NOT use if the object touches the frame edge.

**Starless SNR** (optional; default star-based SNR is unchanged):
By default the per-frame signal (for the SNR² weight and gain normalization) is the median reference-star flux, so a star-less field fatally errors. `--starless` instead estimates the signal from bright cells: the frame is gridded into small cells (`--signal-cell N`, default 16, auto-halving 16→8→4→2→1); signal cells are those valid on every frame (no zero, no saturated pixel) with `mean − background > 5σ` on every frame; the signal is the median, over the middle 30% by brightness, of those cells' `mean − background`. Saturation = `--sat-frac F` (default 0.5) × the per-frame robust max (P99.5), and is disabled when that would fall into the sky/signal range. If even 1px cells yield <3 signal cells, stack exits non-zero so a caller can fall back to median/sum. `--fwhm` is ignored in starless mode.

**Examples**:
```bash
stack *.fit result.fit --sigma
stack *.fit result.fit --sigma --fwhm
stack *.fit result.fit --sigma --debug log.txt
stack neb_*.fit result.fit --sigma --starless          # nebula-only / star-poor field
stack neb_*.fit result.fit --starless --signal-cell 8
stack obj_*.fit result.fit --sigma --bg-border         # mixed-footprint mosaic, centred object
stack mix_*.fit result.fit --sigma --equalize          # equal frame weights (incomparable SNR)
```

---

### lrgb.py

**Purpose**: Combine luminance channel with RGB color data.

Replaces the brightness information in a color image with a higher-quality luminance, preserving color.

**Methods**:
- `ratio` (default) — `C_out = C × L_fit / (R+G+B + eps)`. Using `R+G+B` (not the perceptual `(R+2G+B)/4`) gives the identity `sum(C_out) = L_fit` and stays consistent with the super-luminance.
- `hsl` — RGB→HSL, replace L (after LinearFit), HSL→RGB.

**Super-luminance (`--superlum`)**: optional max-SNR master luminance — inverse-variance (SNR²) blend of `L` and the synthetic luminance `R+G+B` (both scale-matched). Noise is measured from the background; the `SNR_L:SNR_syn` ratio and expected gain are printed. Off by default: `L` is used as-is (the input `L` may already be a super-luminance). **Assumption**: RGB must already be balanced — otherwise the synthetic `R+G+B` luminance is skewed and the SNR weights biased; use `--auto` or pre-balance the channels first.

**Syntax**:
```
lrgb.py L.fit R.fit G.fit B.fit output.fit [options]
lrgb.py L.fit RGB.fit output.fit [options]
```

**Parameters**:
- `--method M` — ratio (default) or hsl
- `--saturation S` — saturation boost (default 1.0)
- `--warmth W` — color temperature shift along Planck curve (-1..+1, default 0)
- `--lightness K` — MTF on lightness (default 0.5 = identity)
- `--superlum` — build super-luminance (SNR² blend of `L` + `R+G+B`) before combining
- `--dry-run` — measure and print the `L:syn` noise ratio and expected SNR gain, then exit
- `--eps E` — ratio denominator floor (default 0.002, normalized [0,1]); shadow numerical stability only
- `--bg-desat K` — pull low-signal pixels toward neutral grey: colour kept for signal ≥ K·sigma above background, faded below (default 0 = off; typically 2–4). Cleans background colour noise
- `--auto` — full pipeline: RGB balance + background flatten + LRGB combine
- `--mask-center` — use central region for background estimation (with `--auto`)

**Examples**:
```bash
lrgb L.fit R.fit G.fit B.fit result.fit
lrgb L.fit RGB.fit result.fit --method hsl --saturation 1.3
lrgb L.fit R.fit G.fit B.fit result.fit --superlum --bg-desat 3
lrgb L.fit R.fit G.fit B.fit result.fit --superlum --dry-run
lrgb --auto L.fit R.fit G.fit B.fit result.fit
```

---

### cometalign.py

**Purpose**: Re-align a star-aligned FITS sequence onto a comet's nucleus.

Input frames are already registered on the stars (shared pixel grid). In a
pygame view you mark the comet nucleus on the FIRST and LAST frames (by capture
time); every frame is then shifted by a time-linear interpolation of the comet's
motion, so the comet stays fixed and the stars trail - ready to stack into a
comet-locked image.

**Syntax**:
```
cometalign.py input_spec output_spec [options]
```

**Parameters**:
- `input_spec` - star-aligned frames (wildcard, numbered, or @list.txt)
- `output_spec` - single file, numbered pattern, or directory
- `--start X Y` / `--stop X Y` - comet nucleus (px) on the earliest / latest
  frame. Give BOTH to skip the GUI (you guarantee the coords belong to the
  first/last frame by time).
- `--ref first|last` - frame the comet is parked on (default `first`)
- `--mtf M` - initial display midtones (default 0.05, smaller = brighter; GUI)
- `--fill V` - value for out-of-footprint pixels after the shift (default 0)

**GUI controls** (also shown as text in the status bar):

| Key | Action |
|-----|--------|
| Left click | place the comet crosshair on the current frame |
| Tab | toggle FIRST / LAST frame (pan/zoom kept) |
| Arrows | pan the view (Shift = faster) |
| +/- or wheel | zoom in / out (wheel zooms at the cursor) |
| Home/End | display brighter / darker (MTF) |
| Enter | confirm (both crosshairs set) and close |
| Q/Escape | cancel (writes nothing) |

**How it works**: times come from the header (`JD` -> `MJD-OBS` -> `DATE-OBS`).
With marks `p0` (first, `t0`) and `p1` (last, `t1`), each frame at time `ti` is
shifted by `ref - (p0 + f*(p1-p0))`, `f = (ti-t0)/(t1-t0)`, via cubic subpixel
resampling; out-of-footprint pixels get `--fill`. The marks are saved to a
`*.cometpts.csv` sidecar and printed as a ready `--start/--stop` line for
reproducible re-runs.

**Dependencies**: pygame (interactive mode), scipy (subpixel shift).

**Examples**:
```bash
# Interactive: click the nucleus on the first frame, Tab, on the last, Enter
cometalign aligned*.fit comet/c0001.fit

# Headless (coords given manually)
cometalign aligned*.fit comet/c0001.fit --start 1520 980 --stop 1495 1012

# Comet fixed relative to the last frame
cometalign aligned*.fit comet/c0001.fit --ref last
```

---

### bestof.py

**Purpose**: Select best frames by FWHM (seeing quality).

Analyses star FWHM across a set of FITS images using SEP-based star detection. Can copy best N% frames, filter by FWHM threshold, and/or write a CSV report.

**Dependencies**: sep (`pip install sep`)

**Syntax**:
```
bestof input_spec [output_spec] [options]
```

**Selection modes** (at least one required unless --csv only):
- `--best P` — copy best P percent of frames (lowest FWHM), 1-99
- `--threshold T` — copy frames with FWHM <= T pixels

**Options**:
- `--csv FILE` — write CSV report: fwhm,filename (sorted by FWHM)
- `--snr N` — SNR threshold for star detection (default: 10)

**Examples**:
```bash
bestof light0001.fit best0001.fit --best 70
bestof *.fit selected/ --threshold 3.5
bestof *.fit --csv report.csv
bestof *.fit best/ --best 80 --csv report.csv
```

---

### rgb.py

**Purpose**: Merge/split RGB channels in FITS files.

Merge: combines 3 monochrome 2D FITS (R, G, B) into one 3-channel RGB FITS (3, H, W).
Split: extracts R, G, B channels from RGB FITS (3, H, W) into 3 monochrome FITS. Sets FILTER header to R/G/B for each channel.

**Syntax**:
```
rgb --merge inR inG inB --out outRGB
rgb --split inRGB --out outR outG outB
```

**Parameters**:
All file arguments support standard specs: single file, wildcard, numbered sequence, @list.txt. For merge, all three inputs must expand to the same number of files.

**Examples**:
```bash
# Merge single files
rgb --merge r.fit g.fit b.fit --out rgb.fit

# Merge sequences
rgb --merge r0001.fit g0001.fit b0001.fit --out rgb0001.fit

# Split single file
rgb --split rgb.fit --out r.fit g.fit b.fit

# Split sequence
rgb --split rgb0001.fit --out r0001.fit g0001.fit b0001.fit
```

---

### xisf2fits.py

**Purpose**: Convert XISF (PixInsight) files to FITS format.

Preserves pixel data as-is (float32/float64/uint16, no type conversion). Restores FITS header keywords from XISF FITSKeyword metadata. Handles RGB (HWC→CHW axis conversion) and mono images.

**Dependencies**: xisf (`pip install xisf`)

**Syntax**:
```
xisf2fits input_spec output_spec
```

**Parameters**:
- `input_spec` — single .xisf file, wildcard (*.xisf), or @list.txt
- `output_spec` — single .fit file, numbered pattern (out0001.fit), or directory (outdir/)

**Examples**:
```bash
xisf2fits image.xisf image.fit
xisf2fits *.xisf converted/
xisf2fits @list.txt out0001.fit
```

---

### animate.py

**Purpose**: Build an animation from a FITS frame sequence - a video, a 16-bit SER file, or a PNG series. Two typical jobs: publishing animations of objects/comets, and blinking / transient review (solar-system and deep-sky).

**Pipeline** (identical per frame): collect the sequence -> sort by acquisition time (`DATE-OBS`) -> optional crop -> black/white points from the **non-zero** pixels (zeros = alignment borders are ignored) -> MTF putting the median at a target -> quantize -> burned label (timestamp + source filename) -> assemble into the chosen format.

**Output format - by output extension / flag**:
- Video (default, `.mp4`/`.mkv`) via PyAV: `--quality lossless` (FFV1, default) / `youtube` (H.264 crf16) / `uncompressed`.
- `.ser` - uncompressed **16-bit SER** (mono/RGB) with a per-frame UTC timestamp trailer, for SER Player / PIPP / AutoStakkert (no PyAV needed).
- `--png` - a numbered PNG series (8-bit; mono -> grayscale, colour -> RGBA).

**Dependencies**: numpy, astropy (always); PyAV for video (offered as `pip install av` on first run); Pillow for `--png`; SER has no external dependency (`lib/ser_writer.py`).

**Syntax**:
```
animate.py input_spec output [options]
```

**Parameters**:
- `input_spec` - directory, wildcard (`*.fit`), numbered (`img0001.fit`) or `@list.txt`
- `output` - output path: `.mp4`/`.mkv` (video), `.ser` (SER), or a base name for `--png` (no extension -> a default container is chosen by `--quality`)
- `--median T` - target median for the MTF (default 0.2)
- `--black P` - black point as a percentile (default 0.1), **or**
- `--autoblack [N]` - black point = `median - N*MAD` of the non-zero pixels (N=5), signed and robust; mutually exclusive with `--black`
- `--white P` - white-point percentile (default 99.9)
- `--fps N` - frames per second (30; 2-4 for blinking)
- `--quality lossless|youtube|uncompressed` - video codec
- `--loop N`, `--boomerang` - repeat / ping-pong (seamless loop)
- `--label [utc|local]` - timezone for the label (default utc). The label (timestamp + source filename) is burned into **every** output by default
- `--nostamp` - do not burn any label (no timestamp, no filename)
- `--png` - PNG series instead of a video
- Crop: `--center W H` (central WxH crop; with `--width/--height`, `--center X Y` is the centre point), `--width W --height H [--center X Y]`, margins `--top/--bottom/--left/--right`
- `--sort date|name` - ordering (default DATE-OBS; missing header -> warn and fall back to filename order)
- `--threads N` - frame-processing threads (default cores-1)
- `--probe FILE` - diagnostic: inspect a produced video (frame count, timestamps, brightness)

Zero (alignment-border) pixels are always ignored in the stretch statistics. RGB: background is neutralized, one shared MTF from luminance (hue preserved). Source files are only read. Any number of frames (streaming write, disk-limited).

**Examples**:
```batch
:: YouTube clip (H.264), 15 fps
animate out_exp120_L*.fit anim\m20.mp4 --quality youtube --fps 15

:: transient blink: slow, ping-pong
animate frames\ anim\blink.mkv --fps 3 --boomerang

:: uncompressed 16-bit SER for SER Player, central 2000x2000 crop
animate out*.fit anim\m20.ser --center 2000 2000

:: PNG series with burned timestamp + filename
animate out*.fit anim\m20 --png
```

---

## Testing

Each script folder contains `run.bat` for testing:

```bash
cd Add
run.bat
```

Test data is located in `Samples1/`, `Samples2/`, `1/` folders.

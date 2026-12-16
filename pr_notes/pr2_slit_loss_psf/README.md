# Path loss: compute the slit loss from the telescope PSF at the slit

## Problem

`LookupTablePSF.path_loss` reads the `LOSS` extension of `nirspec_merged_s200a1_exp_psf_lookup_001.fits`.
msaexp-calibration `notebooks/lookup-table-psf.ipynb` (cell 39) built that extension as follows:

- the cross-dispersion profile of a bright fixed-slit star is measured **on the detector**;
- it is fitted as a sum of pixel-integrated Gaussians (`fcprofn`);
- the loss is the fraction of that profile inside a 2-pixel window, shifted by 2 x pixels.

Light is lost at the slit, where only the telescope PSF matters. The detector profile also contains the
spectrograph optics and the 0.1 arcsec pixel:

| wavelength (µm) | table profile FWHM (px) | telescope 1.03 λ/D (px) | table LOSS, centered source |
|---|---|---|---|
| 0.96 | 1.25 | 0.31 | 0.868 |
| 2.08 | 1.25 | 0.68 | 0.857 |
| 2.77 | 1.28 | 0.90 | 0.843 |
| 4.28 | 1.62 | 1.40 | 0.792 |
| 4.99 | 1.88 | 1.63 | 0.755 |

Two consequences follow:

1. The table loses too much light at short wavelengths: 13 % of a centered point source at 1 µm, where the
   Airy core is 0.03 arcsec wide in a 0.2 arcsec slit.
2. The loss relative to a centered source, which is what msaexp applies, hardly changes with wavelength. At
   x = 0.227 it is 0.906 at 1 µm and 0.919 at 4.46 µm, while the PSF grows five times.

The WebbPSF version of the table in msaexp-calibration (`nirspec_webbpsf_prism_clear_s200a1_exp_psf_lookup_001.fits`)
is built the same way and is just as flat (0.886 and 0.885 at x = 0.227). So the method causes the flatness, not
the star data.

## Fix

**New module `msaexp/slit_loss.py` (197 lines).** It computes `LOSS` on the table's own grids (`WAVE`, `SIGMA`,
`LOSS_XOFFSET`) in three steps:

- the x-marginal of an obscured Airy pattern (6.5 m pupil, 0.11 linear obstruction);
- convolved with the table's own exponential source profile (half-light `SIGMA` pixels of 0.1 arcsec);
- integrated over the 0.2 arcsec slit shifted by `x_offset` slit widths.

`use_psf_slit_loss(prf)` replaces `psf_slit_loss` and `psf_slit_loss_frac` and leaves the extraction profile
(`PROF`) untouched.

**`msaexp/utils/general.py`, 15 lines.** `LookupTablePSF(..., slit_loss="psf")` is the new default (line 4357).
After `read_data()` it calls `use_psf_slit_loss` (lines 4436-4439). `slit_loss="table"` keeps the old behavior.

```diff
     def __init__(
         self,
         psf_file="nirspec_merged_s200a1_exp_psf_lookup_001.fits",
+        slit_loss="psf",
         **kwargs,
     ):
 ...
         self.read_data()
+
+        # Slit loss from the telescope PSF at the slit rather than from the
+        # detector-plane profile of the table, see `msaexp.slit_loss`
+        if (slit_loss == "psf") & (self.psf_data is not None):
+            from ..slit_loss import use_psf_slit_loss
+
+            use_psf_slit_loss(self)
```

**Cost.** 1.7 s on the first table per process; the result is cached for the life of the process.

## Tests

New file `msaexp/tests/test_slit_loss.py`:

- the default loss follows the PSF: centered throughput at 1 µm above 0.93; at x = 0.3, above 0.95 at 1 µm and
  below 0.85 at 4.46 µm; a source on the slit edge keeps 0.45 to 0.65 of its centered light;
- `slit_loss="table"` reproduces the table (0.906, 0.919 at x = 0.227);
- the Airy marginal is normalized.

| | output |
|---|---|
| Before (base `water`, 60183c7) | `assert 0.869 > 0.93`; `AttributeError: 'LookupTablePSF' object has no attribute 'slit_loss_model'`; `ModuleNotFoundError: No module named 'msaexp.slit_loss'` (3 failed) |
| After | 3 passed |

**Full suite:**

- **Before:** 33 passed, 2 failed, 2 skipped. The two failures, `test_combine.py::test_slit_group` and
  `test_msa.py::test_shutter_image`, predate this change.
- **After:** 36 passed, the same 2 failed, 2 skipped.

## Effect on spectra

**Re-extraction** of three DJA v4 sources with this branch, all other settings as in DJA. The flux ratio equals
the `path_corr` ratio to 1e-4:

| source | planned x | flux new / old at 1.0, 1.5, 2.8, 4.0, 4.6 µm | red over blue, water-index windows | index (paper; PL) |
|---|---|---|---|---|
| uncover-a2744-20698 | +0.227 | 0.916, 0.943, 0.973, 1.024, 1.032 | −0.05 % | −0.204 → −0.205; −0.206 → −0.216 |
| capers-udsp1 23216 | −0.190 | 0.932, 0.956, 0.978, 1.020, 1.027 | +0.09 % | −0.292 → −0.291; −0.253 → −0.256 |
| wide-egs 2974 | −0.175 | 0.940, 0.961, 0.980, 1.019, 1.025 | +0.08 % | −0.351 → −0.351; −0.305 → −0.310 |

**All of DJA v4.6** (41,595 PRISM spectra with a planned position and a profile width; flux change
`L_old / L_new` at each band):

| band | median | 5th to 95th percentile |
|---|---|---|
| F090W | 0.976 | 0.939 to 1.017 |
| F150W | 0.988 | 0.962 to 1.021 |
| F277W | 1.000 | 0.981 to 1.022 |
| F444W | 1.036 | 1.016 to 1.048 |

So DJA spectra become redder by about 6 % from 0.9 to 4.4 µm in the median.

## Effect on DJA stacks (x, y, wavelength, compactness)

Spectrum over imaging relative to centered sources of the same sample. The harness is water project
`scripts/msaexp_pr_harness.py`. Before is open, after filled:

![PR 2 alone](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr2_slit_loss_psf/harness_pr2_psf.png)

χ² of the cells against zero (bins away from the center, all bands), before → after:

| map | compact | extended | stars | profsig < 0.20 px |
|---|---|---|---|---|
| against \|x\|, shape (relative to F410M) | 166 → 76 (55) | 217 → 144 (64) | 22.5 → 7.3 (17) | 23.6 → 13.5 (18) |
| against \|x\|, level | 85 → 81 (64) | 197 → 163 (68) | 19.3 → 16.9 (29) | 19.1 → 16.1 (24) |
| against y, level | 314 → 311 (131) | 479 → 449 (136) | 116 → 105 (41) | 131 → 132 (72) |

The wavelength shape against x improves by a factor 1.5 to 3 in every sample. That is what this PR is about: the
table's flat relative loss leaves the red loss of off-center sources in the spectra. The level against x and y
improves a little. Against y the change is small, as expected for an x-only change (the y maps are dominated by
the bar shadow, a separate PR).

### Together with the units fix (MSA `source_xpos` in pitch units)

The two fixes are separate PRs; this is the result with both applied:

![PR 1 + PR 2](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr2_slit_loss_psf/harness_pr12.png)

| map | compact | extended | stars | profsig < 0.20 px |
|---|---|---|---|---|
| against \|x\|, shape | 166 → 115 | 217 → 293 | 22.5 → 7.1 | 23.6 → 15.4 |
| against \|x\|, level | 85 → 154 | 197 → 114 | 19.3 → 19.0 | 19.1 → 24.1 |

With x in the correct units, both the table and the PSF model predict more loss at large planned |x| than compact
sources show. At |x| = 0.28 the level overshoots by 9 to 13 %. Extended sources get flatter.

That the geometry is right is not in doubt:

- the planned |x| of 41,595 DJA spectra drops at 0.36 to 0.38 (the open-area edge in pitch units is 0.373);
- the planned |y| drops at 0.40 to 0.42 (edge 0.435);
- the STScI table loses half the light at x = 0.373.

The remaining excess loss of compact sources at large |x| is an open question: actual against planned positions,
or the source profile model. It should be looked at before the units fix is merged; this PR does not depend on it.

## Not validated / what could still change

- **PSF model:** an obscured circular Airy pattern. It has no hexagonal segments, no wavefront error, no pointing
  jitter, and no fore-optics before the MSA. The real PSF has more light in its wings at short wavelengths; the
  test on stars (17 cells) favors the model's shape (χ² 22.5 to 7.3).
- **Source profile:** the profile across the slit is assumed to be the table's exponential with the fitted
  cross-dispersion width.
- **Fixed-slit spectra:** they also get the PSF-based loss (same code path); not re-extracted.
- **Positions:** the stacks use planned positions.

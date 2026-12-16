# Bar shadow: a point-source y term (`bar_corr_mode="psf"`), the uniform map for the sky only

**A new, optional mode. The default (`bar_corr_mode="wave"`) is unchanged.** On DJA stacks the new mode makes
stars flat against y but makes galaxies of every size less flat (see "Effect on DJA stacks"), so it is not proposed
as the default.

## Problem

The DJA PRISM slitlets carry the STScI uniform-light bar-shadow correction (`BARSHADOW`). With
`undo_barshadow=2` (DJA default), `SlitGroup.apply_spline_bar_correction` replaces it with msaexp's own
uniform-light map, `msautils.get_prism_wave_bar_correction`:

```python
self.sci *= self.bar / bar      # slit_combine.py, apply_spline_bar_correction
```

Every pixel is divided by a map made for sky that fills the shutter. The path loss
(`get_flat_diff_arrays`, `lookup_prf.path_loss(..., x_offset=source_xpos)`) has no y term. So a compact source
next to a bar gets a per-pixel division by the sky map:

- **A point source loses little.** At `source_ypos` = 0.3 pitch it loses 2 to 11 % of its light on the bar
  (an obscured Airy pattern through the 0.46 arcsec open height, 1 to 4.5 µm; the STScI point-source path loss,
  CRDS `jwst_nirspec_pathloss_0010`, gives 3.6 to 7.5 %).
- **The sky map boosts it by much more.** Weighted by the trace profile, it raises such a source by 19 to 39 %
  relative to a centered one (1.5 to 4.4 µm, more at the lower bar).
- **Stars show it.** In DJA v4.6, stars next to a bar are 22 to 31 % too bright at F277W relative to centered stars.
- **The STScI pipeline does it differently.** It applies the bar shadow only to extended sources
  (`jwst/barshadow`). Point sources get a 2D (x, y) point-source path loss.

The re-extracted slitlets measure the size of the boost directly. The default over the run with no bar-shadow
correction is 1.25, 1.44 and 1.43 at 1.5, 2.8 and 4.1 µm for uncover-a2744-20698 (y = −0.31). The boost also
swings by 21 % (full range) on 1 µm scales along that trace, because the profile-weighted pixels move across the map
with wavelength. For a source on the bar it fails the other way: capers-udsp1 23216 in its second visit
(`source_ypos` = +0.48) keeps only 26 to 56 % of the flux of its first visit (+0.28) after the default correction.

## Fix

**New module `msaexp/bar_psf.py` (234 lines).** `bar_throughput(wave, y, sigma)` returns

    Ty(λ; y, σ) = F(λ; y, σ) / F(λ; 0, σ)

`F` is built in three steps:

- the y-marginal of an obscured Airy pattern (6.5 m pupil, 0.11 linear obstruction);
- convolved with the exponential source profile of `LookupTablePSF` (half-light `sigma` pixels of 0.1 arcsec);
- integrated over the 0.460 arcsec open height of a shutter of pitch 0.529 arcsec, with the source at `y`
  (`source_ypos`, pitch units).

Light that falls on the bar or crosses into a neighboring shutter is not counted. For a source inside the open area
the 2D throughput separates, `T(x, y) = Tx(x) Ty(y)`, so `Ty` multiplies the existing x path loss. The marginal is
self-similar in λ/D, so it is computed once (0.4 s) and cached. `open_fraction` gives the absolute fraction.

**`msaexp/slit_combine.py`, 67 lines, all in the new mode.**

- `slit_combine.py:1934`. With `bar_corr_mode="psf"`, `meta["undo_barshadow"]` is set to `True` after the uniform
  map is computed. `SlitGroup.data` then returns `(sci - sky) * bar`: the source pixels are uncorrected, and the
  uniform map scales only the sky model.
- `slit_combine.py:3743-3754`. In `get_flat_diff_arrays`, the path loss of each exposure is multiplied by `Ty` at
  that slit's `source_ypos` and the fitted profile width. The header gets `YPOS{i}`, next to `XPOS{i}`.
- `slit_combine.py:3546`. The new method `SlitGroup.bar_psf_throughput(i, sigma)` calls the module. It returns ones
  if `source_ypos` is undefined, and it logs a warning if the source center is behind the bar
  (|y| > 0.435).
- `slit_combine.py:694`. Docstring of `bar_corr_mode`.

```diff
         if self.meta["undo_barshadow"] == 2:
             self.apply_spline_bar_correction()
             self.meta["undo_barshadow"] = False

+        if (self.meta["bar_corr_mode"] == "psf") & (not self.IS_FIXED_SLIT):
+            # Point-source bar shadow: ``data`` returns (sci - sky) * bar, so
+            # the uniform map scales only the sky and the source pixels are
+            # uncorrected; the y loss goes into the path loss
+            self.meta["undo_barshadow"] = True
```

```diff
+                if (
+                    with_pathloss
+                    & (self.meta["bar_corr_mode"] == "psf")
+                    & (not self.IS_FIXED_SLIT)
+                ):
+                    path_i = path_i * self.bar_psf_throughput(
+                        i, sigma=0.0 if fit is None else fit[exp]["sigma"]
+                    )
```

**Where the uniform map is still used.** With `undo_barshadow=2` it is msaexp's map; otherwise it is the pipeline
map.

- **Sky.** It multiplies the sky model in `data`: `estimate_sky`, `set_background_spectra` and `sky_file` are fit
  in bar-corrected units, as in the default. With nod differences the sky cancels pixel by pixel and the map does
  not enter.
- **`min_bar` mask.** The mask is `bar > min_bar` on the same map, so the masked pixels are the same as in the
  default. The moving-mask study (planned PR 4) found that no mask variant removes the wander of 20698. This mode
  removes it (wiggle range 21.5 % to 3.1 %, below). A different mask could later be applied unchanged here.
- **Stuck-shutter detection and sky fits.** They see `sci` in bar-corrected units, as before.

**Two design choices, with the evidence.**

- **Normalization to a centered source of the same width.** Centered sources keep their calibration. With a
  centered point source as reference, centered extended sources would gain 4 to 6 % (profsig 0.35 to 0.70 px) and
  19 to 20 % (≥ 0.70 px). The DJA spectrum-over-imaging ratios of centered sources do not support such a term: they
  are not monotonic in size (+2 to +7, −11 to +3, −11 to −22, −14 to −25, −9 to +1 % for stars and the four profsig
  bins).
- **Neighboring open shutters are not counted.** Counting them raises `Ty` by 0.7 to 3.1 % (point source,
  y = 0.3, 1 to 4.5 µm). But the open side changes with the nod (`x11`, `1x1`, `11x`), and the term is below what
  the star stacks can test (cell errors 6 to 16 %).

**`Ty` against the STScI point-source path loss** (x = 0, relative to y = 0):

| y (pitch) | 1 µm | 2 µm | 3 µm | 4.5 µm |
|---|---|---|---|---|
| 0.3 | 0.981 / 0.964 | 0.963 / 0.952 | 0.950 / 0.941 | 0.892 / 0.925 |
| 0.4 | 0.881 / 0.696 | 0.745 / 0.683 | 0.682 / 0.673 | 0.639 / 0.711 |

Each cell gives `Ty` / STScI.

![correction factors before and after, Ty against y](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr5_bar_shadow_point_sources/fig_pr5_model.png)

*a: the factor applied to a source at y = ±0.3 by DJA (msaexp's map, profile-weighted) and by this PR (1 / Ty, for
σ = 0 and 0.3 px). b: their ratio, i.e. flux after / before. c: Ty against y for four profile widths, with the
STScI point-source path loss.*

## Tests

New file `msaexp/tests/test_bar_psf.py` (4 tests), on the PRISM slitlets of the test data (1345_933):

- **`test_psf_mode_leaves_source_pixels_uncorrected`.** Checks `data` of the psf mode against `data * bar` of the
  default, on the same map and the same `min_bar` cut. The outlier flags may differ in a few pixels (41 of
  25,575 here).
- **`test_psf_mode_pathloss_includes_y_throughput[±0.3]`.** With `source_ypos` = ±0.3, the `pathloss` column of
  `get_flat_diff_arrays(with_pathloss=True)` equals the table's x path loss times `bar_throughput` at the fitted
  width, per exposure, to 1e-6.
- **`test_bar_throughput_against_2d_airy`.** `Ty` equals a brute-force 2D Airy sum at 4 µm (to 0.004), is symmetric
  in y, and equals 1 at the center for every width.

| | output |
|---|---|
| Before (base `water`, 60183c7) | `assert np.allclose(obj_psf.data[ok], expected)`: −0.01918 vs −0.01599, the psf mode falls back to the map; `ImportError: cannot import name 'bar_psf' from 'msaexp'` (3 tests). 4 failed |
| After | 4 passed |

**Full suite** (`pytest msaexp/tests`), water project jwst env:

- **Before:** 33 passed, 2 failed, 2 skipped. The failures, `test_combine.py::test_slit_group` and
  `test_msa.py::test_shutter_image`, predate this change.
- **After:** 37 passed, the same 2 failed, 2 skipped.

## Effect on spectra

**Re-extraction** of three DJA v4 sources from their slitlets with this branch: `nod` (default), `nod_psf` (this
PR), `nod_undobar` (no bar-shadow correction). All other DJA settings are unchanged.

![LRD spectra before, after and ratio](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr5_bar_shadow_point_sources/fig_pr5_lrds.png)

*a–c: spectra in the three modes, with NIRCam imaging (squares), and their ratio to the default. d: 23216 per visit;
the bottom panel is visit 2 (y = +0.48, on the bar) over visit 1 (y = +0.28).*

The table gives, per source and `source_ypos`:

- the PR 5 / default flux ratio at 1.0, 1.5, 2.8, 4.1, 4.6 µm;
- the change of that ratio between the red and blue water-index windows;
- the water index of the paper: default → PR 5 (no correction in brackets);
- the wiggle of the applied correction, rms / range: (mode / none) in 0.06 µm bins, about a quadratic.

| source (`source_ypos`) | PR 5 / default | red over blue window | index (paper) | wiggle [%] |
|---|---|---|---|---|
| uncover-a2744-20698 (−0.29 to −0.32) | 0.856, 0.858, 0.751, 0.806, 0.837 | +7.44 % | −0.204 → −0.134 (−0.146) | 5.32 / 21.5 → 0.79 / 3.1 |
| wide-egs 2974 (+0.06 to +0.08) | 0.993, 0.993, 0.963, 0.940, 0.936 | −0.01 % | −0.351 → −0.351 | 0.52 / 3.0 → 0.33 / 1.8 |
| capers-udsp1 23216, both visits | 1.079, 0.992, 0.927, 1.019, 1.065 | +1.62 % | −0.292 → −0.250 (−0.283) | 4.54 / 20.4 → 5.79 / 48.0 |
| 23216 visit 1 (+0.27 to +0.28) | | | −0.279 → −0.276 (−0.276) | 3.56 / 15.0 → 1.61 / 10.7 |
| 23216 visit 2 (+0.47 to +0.48) | | | −0.237 → −0.236 (−0.213) | 13.8 / 120 → 4.7 / 36 |

- **20698.** The wander of the bar correction disappears. The index moves next to two independent reductions:
  the STScI pipeline gives −0.142 and CAMPFIRE −0.149. The applied 1 / Ty is 1.05 (1 µm) to 1.16 (4.6 µm).
  Spectrum over imaging, F150W to F480M:
  - default: 0.75, 0.96, 0.99, 0.83, 0.78, 0.70, 0.66, 0.62;
  - PR 5: 0.64, 0.79, 0.74, 0.72, 0.64, 0.57, 0.55, 0.55.
- **23216.** Visit 2 / visit 1 at 1.5, 2.5, 3.5, 4.5 µm:
  - default: 0.33, 0.26, 0.40, 0.56;
  - PR 5: 0.94, 0.67, 0.88, 1.09;
  - no correction: 0.34, 0.27, 0.38, 0.51.

  The uncorrected ratio confirms that the source sits on the bar in visit 2. For the combined spectrum the errors
  grow by 41 % (2.5 to 4.8 µm): the on-bar visit is boosted by 1 / Ty and keeps its full weight.
- **2974** (y = +0.07, near the center). The flux is unchanged to 1 % below 2 µm and 4 to 6 % lower at 2.8 to
  4.6 µm. This is the default's boost being removed (no correction over default: 0.960, 0.935, 0.941); `1 / Ty` is
  1.00. The index is unchanged.

## Effect on DJA stacks (x, y, wavelength, compactness)

The emulation applies, per spectrum, F = 1 / (msaexp's profile-weighted map boost × Ty at its planned y and profile
width) to the DJA v4.6 spectrum-over-imaging values. It covers 41,595 spectra and is run with water project
`scripts/msaexp_pr_harness.py`. The emulation does not include the trace, profile and mask changes of a real
re-extraction, which for 20698 add a +7 % window change.

![stacks before, after and difference](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr5_bar_shadow_point_sources/fig_pr5_stacks.png)

![harness](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr5_bar_shadow_point_sources/harness_pr5_ybar.png)

**Flatness against y** (χ² of the y-map cells against zero, before → after):

| sample | χ² before → after | cells |
|---|---|---|
| stars | 116 → 27 | 41 |
| profsig < 0.20 px | 131 → 279 | 72 |
| compact (< 0.35 px) | 314 → 997 | 131 |
| extended (≥ 0.35 px) | 479 → 1145 | 136 |

**Cells at y = −0.3 / +0.3**, F277W (ln ratio relative to centered, before → after):

| sample | before | after |
|---|---|---|
| stars | +31 / +22 | +6 / +12 |
| profsig < 0.20 px | −19 / +4 | −41 / −8 |
| compact | −6 / −4 | −20 / −11 |
| extended | −8 / −9 | −17 / −12 |

The |x| map is unchanged.

**Reading.**

- **Stars are fixed.** χ² per cell drops from 2.8 to 0.66: point sources follow the model.
- **Galaxies get worse, even the most compact.** All sizes become less flat by factors 2 to 3, including profsig
  < 0.20 px. Next to the bars they lose more than the PSF convolved with their fitted profile predicts. In the
  default, the uniform map partly made up for that extra loss. Its origin is open: source structure beyond the
  fitted exponential, position errors, or the extraction.
- **The lower-minus-upper asymmetry is in no model.** For compact sources at F444W it is −16 % before and −22 % after.
  `Ty` is symmetric, so the PR leaves it unexplained. The change comes from the y distribution inside the two
  bins.
- **Window slopes at the LRD positions change by under 0.3 %** in the emulation (compact, relative to F410M):
  20698 −2.75 → −2.67 %, 23216 +1.48 → +1.23 %.

## Not validated / what could still change

- **Extraction response.** `Ty` is the light fraction through the open area. msaexp's extraction fits an
  unvignetted profile to the pixels with map > `min_bar`, so it partly extrapolates over the vignetted light.
  - An idealized 1D model of the extraction puts the point-source response at y = 0.3, 4.5 µm, at 0.92 to 0.96,
    against `Ty` = 0.89.
  - The same model predicts a default boost of only 1.05 to 1.11 where the slitlets measure 1.25 to 1.44, so it was
    not used.
  - Real star slitlets next to the bars were not re-extracted.
- **Galaxies.** The mode is right for point sources and wrong on average for galaxies of every fitted size. Which
  class a given compact source (for example an LRD) belongs to is not decided by its profile width.
- **Variances.** As with `undo_barshadow=True`, the variances stay in bar-corrected units while the data are
  uncorrected. Errors near a bar are therefore conservative, and the weights favor pixels away from the bar.
  Exposures boosted by 1 / Ty keep their weight. This is unchanged here.
- **Sources on the bar** (|y| > 0.435). `Ty` is steep there, so a 0.02 pitch position error changes it by tens of
  per cent. 23216's on-bar visit is left 7 to 33 % low at 1.5 to 3.5 µm.
- **Header keywords.** `YPOS{i}` repeats the overwrite behavior of `XPOS{i}` when several groups are combined.
- **Gratings and fixed slits.** Gratings take the same code path (pipeline map for sky and mask) but were not
  re-extracted. Fixed slits are excluded.
- **Shutter geometry.** The open height (0.460 arcsec) and pitch (0.529 arcsec) are nominal; per-quadrant geometry
  is not used.

# Lookup table: cross-fade the grating tables where they overlap, so that path loss and profile do not jump at 3.0 µm

Independent of the path-loss PRs (x units, slit loss from the telescope PSF). This PR changes only what the merged
lookup table contains and which version is loaded by default, not how msaexp uses it.

## Problem

msaexp reads two things from one table, `nirspec_merged_s200a1_exp_psf_lookup_001.fits`:

- **LOSS**: the path loss of a source at offset x with profile width sigma, relative to a centered point source.
  `SlitGroup` divides every pixel by it.
- **PROF**: the cross-dispersion profile used as the weight of the optimal extraction.

DJA uses this table for PRISM spectra (`lookup_prf_type="merged"`). It was made in msaexp-calibration
`notebooks/lookup-table-psf.ipynb` (cells 57-58) by concatenating four fixed-slit tables:

- G140M/F070LP below 1.2 µm;
- G140M/F100LP from 1.2 to 2.0 µm;
- G235M/F170LP from 2.0 to 3.0 µm;
- G395M/F290LP above 3.0 µm.

There is no blending at the joins. With the per-grating tables of msaexp-calibration commit bf44939, this recipe
rebuilds the shipped 001 tables exactly, for S200A1 and for S1600A1.

**At 3.0 µm the table steps.** The last G235M node (2.9952 µm) and the first G395M node (3.000 µm) are 0.005 µm
apart. Between the DJA bundle pixels 2.9897 and 3.0026 µm:

- the path loss of a point source at x = 0.227 changes by +0.99 % (0.9050 to 0.9140);
- the profile width (Σp)² / Σp² changes by +6.25 % (2.285 to 2.428 px).

An optimal estimate with too wide a model profile comes out high. The path-loss step and the profile step have
opposite signs, and their sum depends on x and on the profile width of the source. Over all sigma and x nodes, the
largest change between two wavelengths 0.005 µm apart is:

| | path loss | profile (optimal-extraction flux step) |
|---|---|---|
| at the 3.0 µm join | 6.39 % (at x = 0.5) | 3.32 % |
| anywhere else in 0.62-5.28 µm | 0.21 % | 0.07 % |

**The 1.2 and 2.0 µm joins are ramps, not steps.** There, the nodes of the two gratings are 0.065 and 0.13 µm apart.
Between the bundle pixels around each join:

- at 1.2 µm: path loss +0.05 %, profile width −0.44 %;
- at 2.0 µm: path loss +0.16 %, profile width +0.43 %.

At 2.0 µm, the F100LP table is used out to 2.0 µm, beyond the nominal end of F100LP (1.84 µm).

**The step is in the DJA spectra.** Water project, v48: 2622 DJA v4.6 PRISM spectra with S/N ≥ 15 per pixel at
2.82-3.18 µm. Per spectrum, ln f is fitted with a quadratic plus a step between 2.9897 and 3.0026 µm.

- The measured step follows the step that the table predicts (path loss + profile): slope k = 0.92 ± 0.06.
- Against the path loss alone, the slope is 0.51 ± 0.04.
- The median step is −0.31 ± 0.09 %. It runs from −1.07 % (sources far off center) to +0.80 % (compact, centered
  sources).

## Fix

**New module `msaexp/utils/lookup_merge.py`** (248 lines). `merge_lookup_tables()` (line 108) rebuilds the merged
table from the per-grating tables.

- Inside each window, it cross-fades neighboring gratings linearly: `(1 - f) * table_i + f * table_i+1`, with
  f = (λ − w0) / (w1 − w0). Each table is interpolated between its own nodes, as `LookupTablePSF` does.
- The window is where both gratings measure first-order light: the overlap of their nominal ranges.
- Outside the windows, it keeps the nodes of 001.

PROF and LOSS are both linear in the PSF profile, so LOSS stays the slit loss of PROF. For 001, for 002 and for the
grating tables, LOSS equals the trapezoid sum of PROF over |y − 2x| < 1 px to better than 0.001 %.

```python
# msaexp/utils/lookup_merge.py:53
#: Cross-fade windows (microns) between neighboring gratings: the overlaps of
#: their nominal ranges (JDox "NIRSpec Dispersers and Filters": G140M/F070LP
#: 0.70-1.27, G140M/F100LP 0.97-1.84, G235M/F170LP 1.66-3.07, G395M/F290LP
#: 2.87-5.10)
BLEND_WINDOWS = ((0.97, 1.27), (1.66, 1.84), (2.87, 3.07))
```

**New data files** `msaexp/data/psf/nirspec_merged_{s200a1,s1600a1}_exp_psf_lookup_002.fits`:

- built with this module from msaexp-calibration bf44939;
- 50 and 51 wavelength nodes; 001 has 38 and 39;
- 8.8 and 9.0 MB;
- symlinks for S200A2 and S400A1, as for 001.

**Default version 001 → 002 for the merged tables only.** The per-grating tables exist only as 001.

```diff
# msaexp/slit_combine.py:5341 (set_lookup_prf)
-    version="001",
+    version=None,
# msaexp/slit_combine.py:5410
+    if version is None:
+        version = "002" if lookup_prf_type == "merged" else "001"
# msaexp/slit_combine.py:5482 (extract_spectra)
-    lookup_prf_version="001",
+    lookup_prf_version=None,
# msaexp/utils/general.py:4356 (LookupTablePSF)
-        psf_file="nirspec_merged_s200a1_exp_psf_lookup_001.fits",
+        psf_file="nirspec_merged_s200a1_exp_psf_lookup_002.fits",
# msaexp/cloud/combine.py:344 (DJA driver, merged tables)
-            lookup_prf_version="001",
+            lookup_prf_version="002",
```

- `set_lookup_prf` and `extract_spectra`: `None` selects 002 for `lookup_prf_type="merged"` and 001 for
  `"by_grating"`. A plain switch to "002" would ask for per-grating files that do not exist.
- `LookupTablePSF`: the class default follows the merged table.
- `cloud/combine.py`: the DJA driver passes the version explicitly, always with merged tables.
- An explicit `version="001"` still loads the old table, so DJA v4 extractions can be reproduced.

**Alternative not taken: the PRISM-measured table** (`nirspec_prism_clear_s200a1_exp_psf_lookup_001.fits`).

- It has no step at 3.0 µm: the largest change over 0.005 µm is 0.03 %.
- Below 1.1 µm, however, its node-to-node changes are larger than the 001 joins at 1.2 and 2.0 µm:
  - 1.26 % in the path loss at 0.93 µm;
  - 0.54 % in the profile at 1.06 µm;
  - the path loss at x = 0.227 reaches 0.992 at 1.0 µm, against 0.91-0.93 at all other wavelengths.
- Its profile is 2-5 % wider at 1.5-3 µm, so it would change every spectrum at every wavelength, not only at the
  joins.

![tables](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr3_lookup_table_seams/pr3_tables.png)

*Rows 1-2: path loss at x = 0.227 and profile width at sigma = 0, around each join. Lines: the four grating tables
(dashed), 001 (black), 002 (orange) and the PRISM-measured table (violet). Row 3: 002 / 001 − 1. Row 4: largest change
between wavelengths 0.005 µm apart, over all sigma and x nodes, before and after; the dashed line is the 0.5 % limit
of the test. Shaded: cross-fade windows.*

## Tests

New file `msaexp/tests/test_lookup_seams.py`:

- **`test_merged_pathloss_no_jumps`**: `LookupTablePSF().path_loss` at sigma 0, 0.2, 0.5 and 1.0 px and x 0.1, 0.25,
  0.4 and 0.5. Over 0.65-5.25 µm, |ln L(λ + 0.005 µm) / L(λ)| must stay below 0.5 %.
- **`test_merged_profile_no_jumps`**: `LookupTablePSF().evaluate` at the same sigma values. The optimal-extraction
  flux step Σ p(λ) p(λ + 0.005) / Σ p(λ)² − 1 must stay below 0.5 %.
- **`test_lookup_prf_default_versions`** (`LookupTablePSF` monkeypatched, no file reads):
  - `set_lookup_prf()` gives the merged 002 file;
  - `version="001"` still gives 001;
  - `by_grating` gives the 001 per-grating file;
  - the merged default exists in the package for S200A1, S200A2, S400A1 and S1600A1.

Before (base `water`, 60183c7):

```
E   AssertionError: nirspec_merged_s200a1_exp_psf_lookup_001.fits: path loss changes by 1.16% from 2.9950 to 3.0000 um (sigma=0.0, x_offset=0.25)
E   AssertionError: nirspec_merged_s200a1_exp_psf_lookup_001.fits: profile step 3.22% from 2.9950 to 3.0000 um (sigma=0.0)
E   AssertionError: assert 'nirspec_merg...okup_001.fits' == 'nirspec_merg...okup_002.fits'
3 failed
```

After: `3 passed`.

The 0.5 % limit is 2.4 times the largest node-to-node change inside a single grating table (0.21 %). With 002, the
largest change is 0.21 % (path loss) and 0.13 % (profile, at 2.995 µm).

Full suite (`pytest msaexp/tests`), msaexp at 60183c7, env `water-msaexp`:

- **Before:** 33 passed, 2 failed, 2 skipped. The two failures, `test_combine.py::test_slit_group` (an assertion,
  76 < 64) and `test_msa.py::test_shutter_image` (`np.alltrue` removed in numpy 2), predate this change.
- **After:** 36 passed, the same 2 failed with the same values, 2 skipped.

The module rebuilds the two shipped 002 files exactly from the msaexp-calibration tables. That check needs the
per-grating tables (3-6 MB each, not in the package), so it lives in the validation script (water project
`scripts/pr3_tables.py`), not in the test suite.

## Effect on spectra

**Re-extraction of the three LRDs** (DJA v4 slitlets and settings). Both runs use this branch; one has
`lookup_prf_version="001"` (as pinned in the DJA `.extract.yml` files), the other "002".

- **Path loss.** `path_corr` new / old equals L_001 / L_002 to 0.02 % (median).
- **Profile.** The optimal extraction refits the profile width: it is 0.2-0.3 % smaller with 002 (e.g., 20698:
  0.1202 → 0.1199 px).
- **Outside the windows,** flux changes by 0.015-0.05 % (median |after / before − 1|). The exceptions are pixels with
  S/N < 1 at 0.86-0.9 µm in 23216.

Flux after / before at the bundle pixels on either side of each join, and the largest change inside the windows:

| source | x (pitch) | profsig (px) | 1.187 / 1.204 µm | 1.991 / 2.009 µm | 2.990 / 3.003 µm | largest change in the windows |
|---|---|---|---|---|---|---|
| uncover-a2744-20698 | +0.227 | 0.120 | 0.9927 / 0.9942 | 1.0090 / 1.0068 | 1.0145 / 0.9920 | 1.45 % |
| wide-egs-2974 | −0.175 | 0.178 | 0.9976 / 0.9984 | 1.0019 / 0.9998 | 1.0055 / 0.9984 | 1.78 % (at 1.81 µm) |
| capers-udsp1-23216 | −0.190 | 0.158 | 0.9989 / 0.9974 | 0.9931 / 0.9894 | 0.9981 / 1.0016 | 2.36 % (at 1.86 µm) |

At 3.0 µm the ratio jumps by −2.2 % (20698) and −0.7 % (2974): the 001 step is removed. For 23216 it jumps by
+0.35 %.

The emulation in the figure (dots) multiplies the path-loss change by a profile factor computed with uniform weights
and a centered trace. Inside the windows, the re-extracted ratio differs from the emulation as follows:

| source | rms | largest difference |
|---|---|---|
| uncover-a2744-20698 | 0.48 % | 1.60 % at 1.94 µm |
| wide-egs-2974 | 0.17 % | 0.61 % at 2.95 µm |
| capers-udsp1-23216 | 0.48 % | 1.52 % at 1.96 µm |

The path-loss part is exact, so these differences come from the profile part. For 23216, the profile part averaged
over 2.85-3.00 µm is +0.16 % measured against +0.55 % emulated, which is why its ratio jumps the other way at 3.0 µm.

![re-extraction](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr3_lookup_table_seams/pr3_reextract.png)

*Rows 1, 3, 5: f_ν with 001 (black) and 002 (orange) around the joins. Rows 2, 4, 6: after / before − 1 (orange) and
the emulation (blue dots).*

**All of DJA v4.6** (41,595 PRISM spectra with a planned x and a profile width). Each spectrum is multiplied by
F = L_001 / L_002 × Q(sigma), where Q is the emulated profile factor.

- **Band centers.** F changes the flux only where the tables differ:
  - F182M: median −1.06 % (5th-95th percentile −1.7 to −0.7 %);
  - F200W: −0.50 % (−0.9 to 0.0 %);
  - F300M: −0.27 % (−1.0 to +0.7 %);
  - F115W: −0.06 % (−0.3 to +0.1 %);
  - all 13 other harness bands: no change.
- **Largest |ln F| per spectrum** (median and 95th percentile):
  - 1.60-2.10 µm: 0.62 % and 1.30 % from the path loss, 0.62 % and 0.71 % from the profile;
  - 2.85-3.10 µm: 0.73 % and 1.34 % from the path loss, 0.48 % and 1.12 % from the profile;
  - 0.95-1.30 µm: under 0.4 %.

## Effect on DJA stacks (x, y, wavelength, compactness)

**v48 step test, redone** (2510 of the 2622 spectra: those with a planned x and a profile width). After = DJA × F.

| | predicted step of the table | measured step |
|---|---|---|
| before (001) | −0.59 % (path loss −1.19 %, profile +0.68 %) | −0.35 ± 0.10 % |
| after (002) | −0.01 % (5th-95th percentile −0.33 to +0.34 %) | +0.11 ± 0.09 % |

- **Measured minus predicted:** +0.10 ± 0.09 %, before and after. All terms are linear in ln f, so this difference is
  the same in both states.
- **The measured step no longer follows the 001 prediction:** slope k = 0.93 ± 0.06 before, +0.07 ± 0.06 after.

Median measured step, before → after, in bins:

| split | bins | before | after |
|---|---|---|---|
| 001 prediction | −1.06 % (n 1221) … +0.66 % (n 516) | −1.13 % … +0.77 % | −0.08 % … +0.29 % |
| planned \|x\| | 0-0.1 / 0.1-0.2 / 0.2-0.3 / ≥ 0.3 | +0.29 / −0.24 / −0.78 / −1.42 % | +0.36 / +0.08 / −0.15 / −0.04 % |
| profsig | 0.20-0.35 / 0.35-0.70 / ≥ 0.70 px | +0.67 / −0.10 / −0.90 % | +0.07 / +0.18 / +0.04 % |
| planned y | < −0.2 / −0.2 to 0.2 / > 0.2 | +0.26 / −0.27 / −0.96 % | +0.58 / +0.17 / −0.51 % |

The dependence on x and on compactness disappears. A dependence on y remains: the table has no y axis, so it does not
come from the table.

Controls at seams that do not exist:

- 3.22 µm: +0.02 → +0.04 ± 0.09 %;
- 2.80 µm: −0.42 → −0.35 ± 0.09 %. Its window reaches into the 2.87-3.07 µm cross-fade.

![step test](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr3_lookup_table_seams/pr3_step_3um.png)

*a. Median residual from a quadratic across 3.0 µm, for the 2344 spectra with a predicted path-loss step below
−0.5 %: before, after and after − before. b. Measured step against the step 001 predicts, in bins: before, after and
after − before.*

**Observed-frame residual stack, redone** (water project v49 recipe; 23120 spectra). Each spectrum's ln f minus a
17-pixel Savitzky-Golay fit, median-stacked.

- **3.0 µm.** The dipole at 2.9897 / 3.0026 µm goes from +0.30 / −0.15 % to +0.10 / +0.12 % (stack error 0.06 %).
  The rms over 2.85-3.10 µm drops from 0.112 to 0.069 %.
- **1.2 µm.** The stack does not change (largest change 0.02 %).
- **2.0 µm.** The feature at 1.955 / 2.009 µm (−0.43 / +0.37 %) is not changed (−0.47 / +0.37 % after). It does not
  come from the table.
- **Whole range.** The rms over 0.7-5.3 µm goes from 0.157 to 0.154 %.

![residual stack](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr3_lookup_table_seams/pr3_residual_stack.png)

*Top: median residual before (black, ±1σ shaded) and after (orange) around each join. Bottom: after − before.*

**Spectrum over imaging against x and y** (water project harness, `scripts/msaexp_pr_harness.py`). Of its 17 bands,
only F115W, F182M, F200W and F300M have their centers in the changed range.

- **Cell changes:** at most 1.3 % (F200W, stars, |x| = 0.28). The cell errors are 3-5 % (F200W) to 10-20 % (F300M),
  so the harness cannot resolve this change.
- **Flatness against |x| for these four bands** (χ² of the cells against zero, before → after / number of cells):
  - R_abs: compact 10.6 → 12.1 / 15, extended 43.6 → 45.8 / 16, stars 5.0 → 4.8 / 8;
  - R_rel (relative to F410M): compact 54.9 → 44.3 / 14, extended 69.4 → 59.2 / 16.
- **Against y:** R_abs compact 54.5 → 53.9 / 31, extended 105.3 → 106.1 / 32.
- **LRD index windows** (4.1-4.8 µm bands): unchanged.

![harness bands](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr3_lookup_table_seams/pr3_harness_bands.png)

*Spectrum over imaging relative to centered sources, against planned |x| (rows 1-2) and y (rows 3-4), for compact and
extended sources: before (open), after (filled) and after − before.*

## Not validated / what could still change

- **The profile part on DJA is emulated** (uniform weights, centered trace). On the three re-extractions it is right
  to 0.17-0.48 % rms inside the windows, and to 1.6 % at single pixels near 1.95 µm. The path-loss part is exact.
- **The window edges** are the nominal JDox ranges. Near their ends the grating tables hold copied nodes, not fits:
  - G235M below 1.75 µm (nodes 1.55, 1.65 and 1.75 are identical): weight below 0.5 in the window;
  - G395M below 2.87 µm (nodes 2.6, 2.7 and 2.8 are identical): inside the window, it interpolates between the 2.8 and
    3.0 µm nodes.

  Other window choices change 002 inside the windows by up to the difference between the gratings: 1 % in the path
  loss and 6 % in 1 / Σp² at 3.0 µm.
- **Not re-extracted:** grating spectra, fixed-slit spectra and the S1600A1 table. The DJA driver uses the merged table
  for the gratings too, so their spectra change in the same windows.
- **Reprocessing:** DJA's `.extract.yml` files pin `lookup_prf_version: '001'`. A rerun from those files keeps the old
  table. Only the driver default (`cloud/combine.py`) and the function defaults move to 002.
- **Remaining features** that this PR leaves: the 2.0 µm feature of the residual stack, the 2.7-2.78 µm wiggle, and the
  y-dependence of the 3.0 µm step.
- **Interaction with the slit-loss PR** (slit loss from the telescope PSF). That PR replaces LOSS by default; this PR's
  PROF fix is still needed there. Both PRs edit the `LookupTablePSF.__init__` signature (adjacent lines), so the second
  one to merge has a one-line conflict.
- **Package size:** the two data files add 17.8 MB.

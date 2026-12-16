# Path loss: convert MSA `source_xpos` to the slit-width units of the lookup table

**Status: the geometry is correct, but the data do not yet support merging.** Alone, this fix over-corrects compact
sources and stars at large |x|. Together with the slit-loss rebuild (PR 2) the wavelength shape is best for stars,
but compact sources still overshoot by 9 to 13 % at |x| = 0.28 (see "Together with PR 2"). Compact sources lose
less light at large planned |x| than either path-loss model predicts with x in the correct units. That should be
understood before this is merged.

## Problem

`SlitGroup.get_flat_diff_arrays` evaluates the path loss as

```python
path_i = self.lookup_prf.path_loss(self.wave[i, :], sigma=fit[exp]["sigma"], x_offset=self.slits[i].source_xpos, ...)
```

The units of the two sides differ:

- **The lookup table** (`nirspec_merged_s200a1_exp_psf_lookup_001.fits`) has its x axis in units of the
  0.2 arcsec S200A1 slit width. msaexp-calibration `notebooks/lookup-table-psf.ipynb`, cell 39 says: "source x
  offset goes from (-0.5, 0.5) corresponding to (-1, 1) pixels". So `x_offset = 0.5` is the slit edge.
- **`source_xpos` of an MSA slitlet** is a fraction of the 0.268 arcsec shutter pitch. The 0.200 arcsec open area
  ends at ±0.373. The STScI MOS path-loss reference (CRDS `jwst_nirspec_pathloss_0010`, PS, MOS1x1) uses the same
  convention: a point source at x = 0.373 keeps 0.53 (1.2 µm) to 0.59 (4.46 µm) of its centered throughput.

As a result, x enters the path loss 0.268 / 0.200 = 1.34 times too small for every MSA spectrum.

## Fix

`msaexp/slit_combine.py`:

- line 194: a new constant, `MSA_XPOS_TO_SLIT_WIDTH = 0.268 / 0.200`, with a comment on the two conventions.
- lines 3684-3692: for MSA slitlets (`not self.IS_FIXED_SLIT`), `x_offset = source_xpos * MSA_XPOS_TO_SLIT_WIDTH`.
  Fixed-slit positions are unchanged, since they are already in slit-width units.

```diff
+                    x_offset = self.slits[i].source_xpos
+                    if not self.IS_FIXED_SLIT:
+                        x_offset = x_offset * MSA_XPOS_TO_SLIT_WIDTH
+
                     path_i = self.lookup_prf.path_loss(
                         self.wave[i, :],
                         sigma=fit[exp]["sigma"],
-                        x_offset=self.slits[i].source_xpos,
+                        x_offset=x_offset,
```

Not changed: the header keyword `XPOS{i}` still records `source_xpos` as given. Positions beyond the open edge
(|x| > 0.373) reach the end of the table at 0.5 and are clamped there, as before. The legacy helpers
`slit_prf_fraction` / `average_path_loss` / `get_spectrum_path_loss` assume the same convention, but msaexp does not
call them; they are left for a separate change.

## Tests

New file `msaexp/tests/test_pathloss_units.py`:

- **`test_msa_pathloss_uses_slit_units`.** Builds a `SlitGroup` from the PRISM slitlets of the test data
  (1345_933), sets `source_xpos = 0.3`, fits the traces, and checks that the `pathloss` column of
  `get_flat_diff_arrays(with_pathloss=True)` equals the table at x = 0.3 × 1.34.
- **`test_msa_xpos_conversion_factor`.**

Before (base `water`, 60183c7):

```
E   AttributeError: module 'msaexp.slit_combine' has no attribute 'MSA_XPOS_TO_SLIT_WIDTH'
E   assert False  (np.allclose: applied [0.8357, 0.8359, ...] against expected [0.7089, 0.7093, ...])
2 failed
```

After: `2 passed`.

Full suite (`pytest msaexp/tests`), msaexp at 60183c7, jwst env of the water project:

- **Before:** 33 passed, 2 failed, 2 skipped. The two failures, `test_combine.py::test_slit_group` (an assertion)
  and `test_msa.py::test_shutter_image` (a numpy `AttributeError`), predate this change.
- **After:** 35 passed, the same 2 failed, 2 skipped.

## Effect on spectra

**Re-extraction** of three DJA v4 sources from their slitlets with this branch (all other DJA settings unchanged).
The flux ratio new/old equals the ratio of `path_corr`, as expected for a multiplicative path loss:

| source | planned x (pitch) | flux new / old at 1.5, 2.8, 4.5 µm |
|---|---|---|
| uncover-a2744-20698 | +0.227 | 1.104, 1.099, 1.093 |
| capers-udsp1 23216 | −0.190 | 1.067, 1.063, 1.059 |
| wide-egs 2974 | −0.175 | 1.046, 1.045, 1.043 |

**All of DJA v4.6** (41,595 PRISM spectra with a planned position and a profile width). Since the re-extraction
shows the change is exactly `L_old / L_new`, it is applied per spectrum at 17 NIRCam band centers:

- median flux change +2.5 % (F460M) to +3.1 % (F182M);
- 5th to 95th percentile −0.1 % to +12 to +15 %.

## Effect on DJA stacks (x, y, wavelength, compactness)

Spectrum over imaging, relative to centered sources of the same sample. The harness is water project
`scripts/msaexp_pr_harness.py`.

![before/after stacks](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr1_msa_xpos_units/harness_pr1_xunits.png)

**Flatness against |x|** (χ² of the |x| cells against zero, as reduced, before → after):

| sample | χ² before → after | n |
|---|---|---|
| extended | 197 → 87 | 68 |
| profsig ≥ 0.70 px | 149 → 82 | |
| compact (profsig < 0.35 px) | 85 → 104 | 64 |
| stars | 19 → 37 | 29 |
| profsig < 0.20 px | 19 → 34 | |

**Change at |x| = 0.28** (after minus before):

| sample | change |
|---|---|
| extended | +6.2 to +7.4 % |
| compact | +9.2 to +11.6 % |
| stars | +10.9 to +16.2 % |

Compact sources move from −2 to −5 % to +5 to +8 % at F150W to F444W. Against y the maps change by under 2.5 %, as
expected for an x-only change.

**Reading.**

- **Extended sources become flatter against |x|.**
- **Compact sources and stars overshoot.** The table loses too much light at a given x for compact sources. It was
  built from the detector-plane profile, whose FWHM is 1.25 px from 1 to 2.8 µm, while the telescope PSF at the
  slit is 0.31 to 0.90 px.
- **The two errors partly cancel in DJA today.** This PR removes one of them, so merge it together with the
  slit-loss rebuild (bug 2).
- **Neither changes the shape between nearby wavelengths.** The table's relative loss is flat in wavelength, so the
  flux ratio between windows 0.18 µm apart changes by under 0.05 %.

![table x axis and models](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr1_msa_xpos_units/d01_pathloss_x.png)

## Together with PR 2 (slit loss from the telescope PSF)

χ² of the |x| cells against zero, before → PR 1 + PR 2 (PR 2 alone in brackets):

| | compact | extended | stars | profsig < 0.20 px |
|---|---|---|---|---|
| shape (relative to F410M) | 166 → 115 (76) | 217 → 293 (144) | 22.5 → 7.1 (7.3) | 23.6 → 15.4 (13.5) |
| level | 85 → 154 (81) | 197 → 114 (163) | 19.3 → 19.0 (16.9) | 19.1 → 24.1 (16.1) |

Evidence that `source_xpos` is in pitch units:

- the planned |x| of 41,595 DJA v4.6 spectra drops sharply at 0.36 to 0.38 (open-area edge 0.373 in pitch units);
- the planned |y| drops at 0.40 to 0.42 (edge 0.435);
- in open-area units both would run to 0.5;
- the STScI MOS path-loss reference loses half the light at x = 0.373.

So the units are right. Yet extended sources become flatter with them, while compact sources lose less light at
large planned |x| than the path-loss models predict. The candidates are the actual positions against the planned
ones, and the source profile assumed across the slit.

![PR 1 + PR 2](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr2_slit_loss_psf/harness_pr12.png)

## Not validated / what could still change

- **Positions:** the stacks use planned positions (MSA metadata), so pointing errors are not separated from the
  effect.
- **Fixed-slit spectra:** not re-extracted (code path unchanged).
- **The `pitch / open width` ratio:** it uses the nominal 268 and 200 mas; the per-quadrant shutter geometry is not
  used.

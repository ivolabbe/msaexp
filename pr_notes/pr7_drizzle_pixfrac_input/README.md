## Problem

`pseudo_drizzle` takes `pixfrac` in units of half an output bin and applies it along y only by default
(`sample_axes="y"`). Along the dispersion each input pixel lands in the one output bin that holds its center: a
point kernel. With `wave_sample` > 1 and few sub-pixel phases (one grating visit, 2-3 nods), output bins catch 2
input pixels instead of about 20, and the spectrum shows spikes. `pixel_table_to_1d`, which writes SPEC1D, bins
pixel centers in the same way, so the 1D spectrum has the same problem even when the 2D kernel is wider.

Case: A2744-45924, 8204 G395M y+07, `wave_sample` 1.575: 10.1 % of the continuum pixels at 3.95-4.45 um are more
than 30 % off a 15-pixel running median. With upstream's point kernel, going from `wave_sample` 1.575 to 2 raises
the G235M photometry rms of the two groups from 1.5 to 4.8 % and from 2.8 to 8.5 %.

## Fix

`pixfrac_input`: the standard drizzle drop size, in input pixels, on each sampled axis. Along x the input pixel
width is the dispersion per pixel (`DLDS`) of the grating's dispersion file.

`msaexp/slit_combine.py:4375` new `input_pixel_dispersion(grating, wave)`: input pixel width in microns.
`:4392` `_with_input_dx` and `:4399` `_oned_kws` pass it from the drizzle keywords to `pseudo_drizzle` and to
`pixel_table_to_1d`.

`slit_combine.py:4508-4509` (`pseudo_drizzle`): with `pixfrac_input`, the drop half-widths are set in input pixels:

```python
        gx = 0.5 * pixfrac_input * (gx if input_dx is None else np.asarray(input_dx))
        gy = 0.5 * pixfrac_input * np.asarray(input_dy) * np.ones_like(gy)
```

`slit_combine.py:4655` (`pixel_table_to_1d`): each pixel is spread over `pixfrac_input` input pixels along
wavelength in sub-samples; flux sums take the fraction f of a pixel in a bin, variance sums f**2. Without
`pixfrac_input` it reduces to the previous point binning (test below).

Default change, `slit_combine.py:4867, 5073, 5314` (`DRIZZLE_KWS`, `drizzle_grating_group`, `extract_from_pixtab`):

```python
    dkws=dict(oversample=16, pixfrac=0.8, pixfrac_input=0.75, sample_axes="xy"),
```

This branch builds on `feat/stsci-pathloss-0010` (4cb2eda), which is not yet in `water`.

## Tests

New `msaexp/tests/test_drizzle_pixfrac_input.py`, 6 tests on synthetic pixel tables:
`test_point_kernel_leaves_empty_bins_at_2x` and `test_pixel_table_to_1d_default_matches_point_binning` pin the
behavior without `pixfrac_input` (pass before and after). The 4 others test the new path: bins filled at 2x and the
flux level kept, footprint = fraction of an input pixel, `input_pixel_dispersion` against the dispersion file, and
the 1D extraction at 2x.

Before (4cb2eda code, branch tests):

```
FAILED t_pfi.py::test_pixfrac_input_fills_bins_and_conserves_level - TypeError
FAILED t_pfi.py::test_pixfrac_input_footprint_is_fraction_of_input_pixel - TypeError
FAILED t_pfi.py::test_input_pixel_dispersion_matches_disp_file - AttributeError
FAILED t_pfi.py::test_pixel_table_to_1d_pixfrac_input_fills_bins_at_2x - TypeError
4 failed, 2 passed
```

After: `6 passed`.

Full suite (`msaexp/tests`): before (4cb2eda) 48 passed, 2 failed, 2 skipped; after 54 passed, 2 failed, 2 skipped. The two failures (`test_combine.py::test_slit_group`, `test_msa.py::test_shutter_image`) are the same on both and were already failing on upstream (PR #5).

## Effect

![pixfrac_input](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr7_drizzle_pixfrac_input/msaexp_pixfrac_input_before_after.png)

A2744-45924, `ps0010` mode, from the same DJA slitlets. Black: `wave_sample` 1.575 with the point kernel (current).
Blue: `wave_sample` 2 with `pixfrac_input` 0.75, xy. Lower panels: ratio in 4-pixel bins (plain means). The figure
changes two things at once (grid and kernel); the tests above isolate the kernel.

| quantity | before | after |
|---|---|---|
| G395M y+07 spike fraction (3.95-4.45 um) | 10.1 % | 0 % |
| G395M y+07 photometry rms | 4.3 % | 3.3 % |
| PRISM [OIII] FWHM (2561 v004) | 193 +- 1 A | 189 +- 1 A |
| PRISM photometry rms | 4.0 % | 4.0 % |
| lag-1 noise correlation, PRISM / G395M | -0.12 / +0.02 | +0.39 / +0.48 |
| G395M y+07 Halpha line flux / before | 1 | 1.00 |

Flux in 0.1 um bins (inverse-variance means), after / before: median 1.001 in all three groups; range 0.976-1.043
(PRISM) and 0.987-1.014 (G395M). In the G395M panel the window integral is 1.145 because the spikes of the point
kernel include large negative pixels; the binned ratio is flat.

Super drizzles of all visits (registered, tilt-corrected, `ps0010`), photometry rms before / after: PRISM 3.1 / 3.3 %,
G235M 5.4 / 4.1 %, G395M 3.5 / 2.6 %.

## Not validated

- The default change alters every product of this fork that uses the default `dkws`, at any `wave_sample`.
  Measured on one source (9 visit groups); no other source was rerun.
- Calls that pass their own `dkws` without `pixfrac_input` keep the point kernel.
- The kernel correlates neighboring pixels (table): per-pixel errors understate the noise of binned quantities.
- `sample_axes="xy"` widens the drop along y too; the effect on the spatial profile and the optimal-extraction
  weights was not measured on its own.

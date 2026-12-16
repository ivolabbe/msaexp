## Problem

With `bar_corr_mode="psf"` (PR #4) the point-source bar throughput Ty is evaluated at the planned `source_ypos` of the
MSA metadata, while the extraction profile follows the fitted trace (planned trace plus the offset `fit_all_traces`
finds). Next to a bar Ty is steep: at 4.5 um it changes by about 2 % per 0.01 shutter pitch for a compact source. When
the source does not sit where it was planned, Ty is taken at the wrong place.

Measured positions (planned -> fitted trace, in the bar map's coordinate, per nod):

| source | planned -> fitted |
|---|---|
| uncover-a2744-20698 | -0.306/-0.318/-0.294 -> -0.303/-0.336/-0.270 |
| wide-egs-2974 | +0.070/+0.060/+0.081 -> -0.114/-0.145/-0.082 (0.1 arcsec off) |
| capers-udsp1-23216 visit 1 | +0.278/+0.282/+0.274 -> +0.285/+0.269/+0.301 |
| capers-udsp1-23216 visit 2 | +0.478/+0.482/+0.474 -> +0.462/+0.446/+0.478 (on the bar flank) |

## Fix

`msaexp/slit_combine.py:3552` new `SlitGroup.trace_shutter_ypos(i)`: the shutter coordinate of the bar map
(`fixed_yshutter`, computed without its mask, because the trace may cross masked pixels next to a bar) interpolated at
the fitted trace row (`base_coeffs` + `trace_coeffs`) in every column; median over columns minus the nearest integer
(shutter centers are integers).

`msaexp/slit_combine.py:3634` `bar_psf_throughput` uses it; it falls back to `source_ypos` when the position cannot be
measured, and logs both:

```python
        yfit = self.trace_shutter_ypos(i)
        if np.isfinite(yfit):
            ...
            ypos = yfit
```

`msaexp/slit_combine.py:3828` writes the fitted position to the header as `YFIT<i>` next to `YPOS<i>` (only when finite:
FITS headers reject NaN).

## Tests

New `test_psf_mode_uses_fitted_trace_position` (`msaexp/tests/test_bar_psf.py`): the test slitlet's source sits at
y = -0.11 to -0.16 and the planned position is set to 0.3. Before: the applied Ty at 4-5 um is Ty(0.3).

```
E   assert np.float64(0.8551218705046921) > (np.float64(0.8551218705046921) + 0.02)
3 failed, 2 passed
```

After: 5 passed. The test also checks that moving the fitted trace by +1 pixel moves the position by the bar map's
pixel scale, and that the position is measured when the trace pixels are masked.
`test_psf_mode_pathloss_includes_y_throughput` (PR #4) now expects Ty at `trace_shutter_ypos` instead of the planned y.

Full suite: before (water a2c3931) 45 passed, 2 failed, 2 skipped; after 46 passed, 2 failed, 2 skipped. The two
failures (`test_slit_group`, `test_shutter_image`) fail on upstream as well.

## Effect on the three LRDs

![fitted_ypos](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr6_bar_psf_fitted_ypos/fitted_ypos.png)

Re-extracted from the DJA v4 slitlets with DJA's parameters (water branch otherwise unchanged), each scaled to the
imaging with one factor:

| source | H2O index, Ty at planned y | Ty at fitted trace | PL-normalized index | imaging residual rms |
|---|---|---|---|---|
| uncover-a2744-20698 | -0.135 +- 0.019 | -0.135 +- 0.019 | -0.154 -> -0.140 | 10.4 -> 10.5 % |
| wide-egs-2974 | -0.351 +- 0.051 | -0.351 +- 0.051 | -0.312 -> -0.313 | 5.9 -> 6.0 % |
| capers-udsp1-23216 | -0.252 +- 0.041 | -0.280 +- 0.038 | -0.227 -> -0.251 | 12.5 -> 13.4 % |

20698: the nod offsets cancel in the mean; the spectrum changes by less than 0.4 %. 2974 sits near the shutter center
either way. 23216: visit 2 lies on the bar flank, where Ty is steep; the index moves by -0.027 (0.7 sigma).

## Not validated

- No comparison against stacks of DJA sources: the archive spectra carry the planned positions only, so the stack
  harness of PRs #1-#4 cannot emulate this change without re-extracting every spectrum.
- Only `bar_corr_mode="psf"` changes; the default `"wave"` mode and the x path loss (still at the planned
  `source_xpos`, which the trace does not measure) are unchanged.
- The position relies on msaexp's trace fit and on `fixed_yshutter` being aligned with the bars. A planned position
  and the STScI extraction box disagree with msaexp's fit by up to about 1 pixel for these sources; which one is right
  is not tested here.

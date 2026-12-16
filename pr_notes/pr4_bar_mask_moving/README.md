# Bar-edge mask: not the cause of the wandering correction (no PR)

This is a finding, not a pull request. No code change is proposed.

## Question

With the DJA defaults (`undo_barshadow: 2`, `bar_corr_mode: wave`, `min_bar: 0.4`), `SlitGroup.parse_data` divides
each PRISM slitlet by msaexp's uniform-light bar map. It then masks the pixels where that map is ≤ 0.4
(`self.mask &= self.bar > self.meta["min_bar"]`, `msaexp/slit_combine.py:1927-1928`).

For uncover-a2744-20698, a point source at planned y = −0.306 pitch next to the lower bar, the DJA spectrum divided
by the spectrum without bar correction wanders by ±10 % (full range 21.5 %) on 1 µm scales. The suspicion was that
the masked set moves with wavelength, because the map depends on wavelength, and that this makes the correction
wander.

## Test

20698 was re-extracted from the DJA v4 slitlets with msaexp 60183c7. The DJA extraction parameters were used, and
the bar correction was left unchanged; only the pixel mask changed.

- Spectrum ratio: the run over the run without any bar correction (`undo_barshadow: True`).
- Wiggle: the rms and the full range of that ratio in 0.06 µm bins, about a quadratic in wavelength, 1.0 to 5.2 µm.
- Window ratio: the change of the red-over-blue window ratio against the default (windows 4.443-4.511 and
  4.624-4.692 µm).
- S/N: the median flux / error from 1.5 to 5.0 µm.
- Pixels: the pixels the extraction used.

| mask | wiggle rms / range [%] | paper index | PL index | window ratio vs default [%] | median S/N | pixels used |
|---|---|---|---|---|---|---|
| DJA default: map(y, λ) ≤ 0.4 masked | 5.32 / 21.48 | −0.204 ± 0.014 | −0.206 ± 0.012 | 0 | 51.7 | 111,849 |
| no bar mask (`min_bar: None`) | 4.99 / 20.15 | −0.200 ± 0.013 | −0.215 ± 0.012 | +0.38 | 52.4 | 124,298 |
| minimum of the map over wavelength (fixed in shutter y) | 4.94 / 19.91 | −0.204 ± 0.014 | −0.201 ± 0.012 | +0.01 | 50.7 | 110,292 |
| msaexp's flat map (`prism_3_bar_coeffs.yaml`) | 5.33 / 21.71 | −0.204 ± 0.014 | −0.207 ± 0.012 | −0.00 | 51.7 | 112,082 |
| whole detector rows (map ≤ 0.4 anywhere along the row) | 4.34 / 16.64 | −0.182 ± 0.017 | −0.198 ± 0.015 | +1.47 | 43.9 | 85,993 |

- With no mask at all, the wander is as large as with the default mask.
- Wavelength-independent masks change nothing measurable.
- Masking whole detector rows lowers the wander only by dropping the source core in one nod position. That costs
  15 % in S/N and 23 % of the pixels.

The other two LRDs tested, wide-egs-2974 (y +0.070) and capers-udsp1-23216 (y +0.278), change by under 1 % between
these masks (23216 from 1.3 µm on; its blue end is noise).

![mask variants](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr4_bar_mask_moving/uncover-a2744-20698_variants.png)

Panels:
- a: the bar-map boost along the trace (solid: profile² weights; dotted: the extraction's ivm weights).
- b: the weighted shutter y of the used pixels.
- c: each run over no bar correction.
- d: each run over the default.

## Diagnosis

![diagnosis](https://raw.githubusercontent.com/ivolabbe/msaexp/pr-notes/pr_notes/pr4_bar_mask_moving/diagnosis_20698.png)

1. **The 0.4 contour hardly moves.**
   - The 3-shutter map (`prism_3_bar_coeffs_wave.yaml`) drops below 0.4 only at the two ends of the slitlet.
   - At the inner bars its minimum is 0.403 to 0.476, so they are never masked.
   - At the lower end the contour moves from y = −1.447 at 0.7 µm to −1.416 at 5.3 µm: 0.033 pitch, or 0.17 px.
2. **The detector rows move under the trace.**
   - The DJA cutouts are not rectified. The trace of 20698 crosses a detector row every 0.6 to 1.5 µm (panels a and
     d).
   - Each time, the pixel nearest the trace slides across the steep flank of the map; next to the inner bar the map
     there falls from 0.95 to 0.56. So 1 / bar of the pixels that carry the point source follows a sawtooth along
     the spectrum.
   - Any mask defined in shutter y keeps these crossings.
   - The mask itself matters only in the nod position where the source sits 0.5 px from the slitlet's end. There a
     row entering at the 0.4 contour makes steps of 3 to 6 % over about 0.2 µm.
3. **The extraction gives the masked pixels little weight anyway.**
   - Pixels are weighted by profile² / var_total, and var_total scales as 1 / bar². A pixel at map 0.4 carries
     0.16 times the weight it would have at map 1.
   - 1 / bar weighted this way over the 1D aperture tracks the spectrum ratio with correlation 0.95.

**Conclusion.** The wander comes from dividing a point source whose core lies on a bar flank by the uniform-light
map, with a pixel phase that changes along the trace. It is part of the point-source term in y; removing it needs a
model of the profile clipped by the bar. A change of the `min_bar` mask does not remove it, so no mask PR is proposed.

## Not tested

- Three sources only. Stacks of DJA sources were not re-extracted, since no code change remains.
- Fixed-slit and grating spectra (the msaexp map is PRISM-only).
- Slitlets with more than three shutters (wrapped map), where the inner bars reach 0.403 to 0.476 as well.

Data, scripts and the full numbers: water project, `analysis/v52_msaexp_prs/pr4_barmask/README.md`.

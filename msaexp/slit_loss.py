"""
Slit loss across the slit (x) computed from the telescope PSF at the slit plane.

The path-loss tables of `~msaexp.utils.LookupTablePSF` were built from the
cross-dispersion profile of a fixed-slit star measured on the detector
(msaexp-calibration ``notebooks/lookup-table-psf.ipynb``, cell 39): the loss is
the fraction of that profile inside a window of the slit width.  The detector
profile includes the spectrograph optics and the 0.1" pixel (FWHM 1.25 pix from
1 to 2.8 um), while light is lost at the slit, where only the telescope PSF
matters (1.03 lambda / D = 0.33 pix at 1 um, 1.5 pix at 4.6 um).  The table
therefore loses too much at short wavelengths and its loss relative to a
centered source hardly changes with wavelength.

This module computes the same LOSS array, on the same grids, from the
x-marginal of an obscured Airy pattern (circular pupil of diameter
``TEL_DIAMETER`` with central obstruction ``TEL_OBSCURATION``), convolved with
the table's exponential source profile, integrated over the slit width.
`use_psf_slit_loss` replaces ``psf_slit_loss`` and ``psf_slit_loss_frac`` of a
`~msaexp.utils.LookupTablePSF` and leaves its extraction profile (``PROF``)
unchanged.
"""

import numpy as np

__all__ = [
    "airy_x_marginal",
    "slit_loss_grid",
    "use_psf_slit_loss",
]

TEL_DIAMETER = 6.5  # m
TEL_OBSCURATION = 0.11  # linear fraction of the pupil
SLIT_WIDTH = 0.2  # arcsec, the x axis of the lookup tables is in units of this
PIXEL_SCALE = 0.1  # arcsec / pix, units of the tables' profile width SIGMA

_CACHE = {}


def airy_x_marginal(
    wave,
    x_arcsec,
    diameter=TEL_DIAMETER,
    obscuration=TEL_OBSCURATION,
    y_half=2.0,
    step=0.004,
):
    """
    x-marginal of an obscured Airy pattern (the PSF integrated over y)

    Parameters
    ----------
    wave : float
        Wavelength, microns

    x_arcsec : array-like
        Regular grid of x offsets, arcsec, where the marginal is evaluated

    diameter, obscuration : float
        Pupil diameter (m) and linear central obstruction

    y_half, step : float
        Half extent (arcsec) and step (arcsec) of the 2D grid that is summed
        over y

    Returns
    -------
    lsf : array-like
        Marginal on ``x_arcsec``, normalized to unit integral over the grid
    """
    from scipy.special import j1

    x_arcsec = np.asarray(x_arcsec, dtype=float)
    yy = np.arange(-y_half, y_half + step / 2, step)
    xg, yg = np.meshgrid(x_arcsec, yy)
    r = np.hypot(xg, yg) / 206264.806
    v = np.pi * diameter * r / (wave * 1.0e-6)
    v[v == 0] = 1.0e-9
    eps = obscuration
    amp = (2 * j1(v) / v - eps**2 * 2 * j1(eps * v) / (eps * v)) / (1 - eps**2)
    lsf = (amp**2).sum(axis=0)
    dx = np.gradient(x_arcsec)
    lsf /= (lsf * dx).sum()
    return lsf


def _exp_profile(x_arcsec, sigma_pix, pixel_scale=PIXEL_SCALE):
    """
    The tables' exponential source profile (half-light ``sigma_pix`` pixels)
    """
    if sigma_pix <= 0:
        return None
    gw = sigma_pix * pixel_scale
    prof = np.exp(-np.abs(x_arcsec) / gw * np.log(2))
    return prof / prof.sum()


def slit_loss_grid(
    waves,
    sigmas,
    xoffsets,
    slit_width=SLIT_WIDTH,
    pixel_scale=PIXEL_SCALE,
    x_half=2.0,
    step=0.004,
    **kwargs,
):
    """
    Fraction of the light inside the slit, on the grids of a lookup table

    Parameters
    ----------
    waves : array-like
        Wavelengths, microns (``WAVE`` of the table)

    sigmas : array-like
        Source profile widths, pixels (``SIGMA``)

    xoffsets : array-like
        Source offsets across the slit in units of ``slit_width``
        (``LOSS_XOFFSET``, 0 to 0.5 = the slit edge)

    slit_width, pixel_scale : float
        Slit width (arcsec) and pixel scale of ``sigmas`` (arcsec / pix)

    x_half, step : float
        Extent and step (arcsec) of the x grid

    kwargs : dict
        Passed to `airy_x_marginal`

    Returns
    -------
    loss : array-like
        Throughput through the slit, dimensions ``(len(waves), len(sigmas),
        len(xoffsets))``, like the ``LOSS`` extension of the tables
    """
    key = (
        tuple(np.round(waves, 6)),
        tuple(np.round(sigmas, 6)),
        tuple(np.round(xoffsets, 6)),
        slit_width,
        pixel_scale,
        x_half,
        step,
        tuple(sorted(kwargs.items())),
    )
    if key in _CACHE:
        return _CACHE[key].copy()

    xg = np.arange(-x_half, x_half + step / 2, step)
    loss = np.zeros((len(waves), len(sigmas), len(xoffsets)))
    for k, w in enumerate(waves):
        lsf = airy_x_marginal(w, xg, **kwargs) * step
        for i, s in enumerate(sigmas):
            prof = _exp_profile(xg, s, pixel_scale=pixel_scale)
            if prof is None:
                conv = lsf
            else:
                conv = np.convolve(lsf, prof, mode="same")
            # cumulative light at the upper edge of each grid cell
            cum = np.cumsum(conv)
            xe = xg + step / 2
            for j, xo in enumerate(xoffsets):
                lo = xo * slit_width - slit_width / 2
                hi = xo * slit_width + slit_width / 2
                loss[k, i, j] = np.interp(hi, xe, cum) - np.interp(lo, xe, cum)

    _CACHE[key] = loss.copy()
    return loss


def use_psf_slit_loss(prf, **kwargs):
    """
    Replace the path loss of a `~msaexp.utils.LookupTablePSF` with the slit
    loss of the telescope PSF, on the table's own grids

    Parameters
    ----------
    prf : `~msaexp.utils.LookupTablePSF`
        Table with ``psf_wave``, ``psf_sigma``, ``psf_xoffset`` already read

    kwargs : dict
        Passed to `slit_loss_grid`

    Returns
    -------
    prf : `~msaexp.utils.LookupTablePSF`
        The same object with ``psf_slit_loss`` and ``psf_slit_loss_frac``
        (relative to a centered point source) replaced
    """
    loss = slit_loss_grid(
        prf.psf_wave, prf.psf_sigma, prf.psf_xoffset, **kwargs
    )
    prf.psf_slit_loss = loss
    prf.psf_slit_loss_frac = loss / loss[:, :1, :1]
    prf.slit_loss_model = "psf"
    return prf

"""
Point-source bar shadow: the cross-dispersion (y) throughput of an MSA shutter
for a compact source, from the telescope PSF at the MSA.

The uniform-light bar-shadow maps (the jwst ``BARSHADOW`` extension and
`~msaexp.utils.get_prism_wave_bar_correction`) describe sky that fills the
shutter.  Divided into the pixels of a point source next to a bar, they boost
it by 15 to 35 % at ``|source_ypos| = 0.3``, while the source itself loses only
a few per cent of its light on the bar.

This module computes the fraction of the light of a source at ``y`` (in units
of the shutter pitch, ``source_ypos``) that passes the open area of its
shutter, relative to the same source at the shutter center:

    Ty(wave; y, sigma) = F(wave; y, sigma) / F(wave; 0, sigma)

where ``F`` is the y-marginal of an obscured Airy pattern (circular pupil of
diameter ``TEL_DIAMETER`` with linear central obstruction ``TEL_OBSCURATION``)
convolved with the exponential source profile of the lookup tables of
`~msaexp.utils.LookupTablePSF` (half-light width ``sigma`` pixels of
``PIXEL_SCALE`` arcsec), integrated over the open height of the shutter.
Light that falls on the bar or passes into a neighboring shutter is not
counted.  For a source inside the open area the 2D throughput separates,
``T(x, y) = Tx(x) Ty(y)``, so ``Ty`` multiplies the x path loss.

``Ty`` is normalized to a centered source of the same width, so a centered
source keeps its calibration and only the dependence on position changes.
The light that an extended source loses at the shutter edges even when
centered, ``F(wave; 0, sigma) / F(wave; 0, 0)``, is not applied: the profile
extraction of `~msaexp.slit_combine` fits the profile to the unmasked pixels
and so extrapolates over the bar shadow (use `open_fraction` for that term).
"""

import numpy as np

__all__ = [
    "airy_marginal_cdf",
    "open_fraction",
    "bar_throughput",
]

TEL_DIAMETER = 6.5  # m
TEL_OBSCURATION = 0.11  # linear fraction of the pupil
SHUTTER_PITCH_Y = 0.529  # arcsec, MSA shutter pitch along the slitlet
SHUTTER_OPEN_Y = 0.460  # arcsec, open height of a shutter (bar 0.069")
PIXEL_SCALE = 0.1  # arcsec / pix, units of the profile width ``sigma``

RAD_TO_ARCSEC = 206264.806

_CACHE = {}


def airy_marginal_cdf(obscuration=TEL_OBSCURATION, half_width=50.0, step=0.02):
    """
    Cumulative distribution of the y-marginal of an obscured Airy pattern

    The Airy pattern is self-similar in units of ``lambda / D``, so the
    marginal is computed once on a grid of ``u = y D / lambda``.

    Parameters
    ----------
    obscuration : float
        Linear central obstruction of the pupil

    half_width, step : float
        Extent and step of the ``u`` grid, units of ``lambda / D``

    Returns
    -------
    u : array-like
        Grid, units of ``lambda / D``

    cdf : array-like
        Fraction of the light below ``u``, 0 at ``-half_width`` and 1 at
        ``+half_width``
    """
    from scipy.special import j1

    key = (obscuration, half_width, step)
    if key in _CACHE:
        return _CACHE[key]

    upos = np.arange(0, half_width + step / 2, step)
    eps = obscuration

    # radial intensity on a fine grid, interpolated below
    r = np.arange(0, half_width * np.sqrt(2) + 2 * step, step / 4)
    v = np.pi * r
    v[0] = 1.0e-9
    amp = (2 * j1(v) / v - eps**2 * 2 * j1(eps * v) / (eps * v)) / (1 - eps**2)
    intensity = amp**2

    # marginal m(u) = integral of I(sqrt(u^2 + w^2)) over w, in chunks of u
    w = upos
    marg = np.zeros_like(upos)
    for i0 in range(0, upos.size, 256):
        uu = upos[i0 : i0 + 256, None]
        rr = np.sqrt(uu**2 + w[None, :] ** 2)
        f = np.interp(rr, r, intensity)
        # trapezoid over w >= 0, doubled for w < 0
        trapz = f.sum(axis=1) - 0.5 * (f[:, 0] + f[:, -1])
        marg[i0 : i0 + 256] = 2 * step * trapz

    u = np.append(-upos[:0:-1], upos)
    m = np.append(marg[:0:-1], marg)
    cdf = np.append(0.0, np.cumsum(0.5 * (m[1:] + m[:-1]) * step))
    cdf /= cdf[-1]

    _CACHE[key] = (u, cdf)
    return u, cdf


def _exp_kernel(sigma, pixel_scale=PIXEL_SCALE, nsteps=301, extent=12.0):
    """
    Offsets (arcsec) and weights of the exponential source profile
    ``exp(-|t| ln2 / h)``, ``h = sigma * pixel_scale`` (half-light width)
    """
    h = sigma * pixel_scale
    if (not np.isfinite(h)) | (h < 1.0e-4):
        return np.zeros(1), np.ones(1)

    edges = np.linspace(-extent * h, extent * h, 2 * nsteps + 1)
    cdf = np.where(
        edges < 0,
        0.5 * np.exp(edges / h * np.log(2)),
        1 - 0.5 * np.exp(-edges / h * np.log(2)),
    )
    # outer bins take the tails
    cdf[0], cdf[-1] = 0.0, 1.0
    return 0.5 * (edges[1:] + edges[:-1]), np.diff(cdf)


def open_fraction(
    wave,
    y,
    sigma=0.0,
    pitch=SHUTTER_PITCH_Y,
    open_height=SHUTTER_OPEN_Y,
    pixel_scale=PIXEL_SCALE,
    diameter=TEL_DIAMETER,
    obscuration=TEL_OBSCURATION,
):
    """
    Fraction of the light of a source that passes the open area of its shutter
    in the y direction

    Parameters
    ----------
    wave : array-like
        Wavelengths, microns

    y : float
        Source position in the shutter (``source_ypos``), units of the shutter
        pitch; the open area ends at ``+/- open_height / pitch / 2``

    sigma : float
        Half-light width of the exponential source profile, pixels of
        ``pixel_scale`` (the ``sigma`` of `~msaexp.utils.LookupTablePSF`)

    pitch, open_height, pixel_scale : float
        Shutter pitch and open height (arcsec) and pixel scale of ``sigma``
        (arcsec / pix)

    diameter, obscuration : float
        Pupil diameter (m) and linear central obstruction

    Returns
    -------
    frac : array-like
        Fraction of the light inside the open height, same shape as ``wave``
    """
    wave = np.asarray(wave, dtype=float)
    u, cdf = airy_marginal_cdf(obscuration=obscuration)

    lam_over_d = wave.flatten() * 1.0e-6 / diameter * RAD_TO_ARCSEC
    t, wt = _exp_kernel(sigma, pixel_scale=pixel_scale)

    yc = y * pitch
    half = open_height / 2.0
    hi = (yc + half - t[:, None]) / lam_over_d[None, :]
    lo = (yc - half - t[:, None]) / lam_over_d[None, :]
    frac = wt.dot(np.interp(hi, u, cdf) - np.interp(lo, u, cdf))

    return frac.reshape(wave.shape)


def bar_throughput(wave, y, sigma=0.0, wave_step=0.02, **kwargs):
    """
    y throughput ``Ty`` of a source at ``y`` in its shutter, relative to the
    same source at the shutter center

    Parameters
    ----------
    wave : array-like
        Wavelengths, microns (non-finite values give NaN)

    y : float
        Source position in the shutter (``source_ypos``), units of the shutter
        pitch

    sigma : float
        Half-light width of the exponential source profile, pixels

    wave_step : float
        Step (microns) of the wavelength nodes where ``Ty`` is computed and
        then interpolated to ``wave``

    kwargs : dict
        Passed to `open_fraction`

    Returns
    -------
    ty : array-like
        Throughput relative to the same source at the shutter center, same
        shape as ``wave``
    """
    wave = np.asarray(wave, dtype=float)
    ok = np.isfinite(wave)
    ty = np.full(wave.shape, np.nan)
    if ok.sum() == 0:
        return ty

    # nodes on multiples of wave_step, so a wavelength gets the same value
    # whatever the other elements of ``wave`` are
    wmin, wmax = np.min(wave[ok]), np.max(wave[ok])
    nodes = np.arange(
        np.floor(wmin / wave_step), np.ceil(wmax / wave_step) + 1.5
    ) * wave_step

    ref = open_fraction(nodes, 0.0, sigma=sigma, **kwargs)
    frac = open_fraction(nodes, y, sigma=sigma, **kwargs)

    ty[ok] = np.interp(wave[ok], nodes, frac / ref)
    return ty

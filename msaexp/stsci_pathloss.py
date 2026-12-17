"""
STScI point-source path loss for ``bar_corr_mode="psf"``

With ``SlitGroup(stsci_pathloss=...)`` the path loss of each exposure is taken
from the point-source (``PS``, aperture ``MOS1x1``) cube of a CRDS NIRSpec
``PATHLOSS`` reference file, relative to a source at the shutter center:

    path_i(lambda) = PS(lambda, y_i, x_i) / PS(lambda, 0, 0)

with ``x_i`` the planned ``source_xpos`` (the MSA unit the ``jwst`` pathloss
step uses) and ``y_i`` the fitted trace position in the shutter
(`~msaexp.slit_combine.SlitGroup.trace_shutter_ypos`; ``source_ypos`` if that
cannot be measured).  It replaces both the x path loss of the lookup table and
the y throughput of `msaexp.bar_psf`, since the table holds the wall (x) and
bar (y) losses together.

``"0010"`` (the default of `~msaexp.slit_combine.SlitGroup`) is the in-flight
table operational in CRDS context ``jwst_1614.pmap``; its ``PS``/``MOS1x1``
extension ships with msaexp in ``data/pathloss``.  Any other version is read
from ``$CRDS_PATH/references/jwst/nirspec``, or give a file path.
"""

import os

import numpy as np

__all__ = ["pathloss_file", "ps_interpolator", "relative_throughput"]

SHIPPED = {
    "0010": "jwst_nirspec_pathloss_0010_ps_mos1x1.fits",
}

_CACHE = {}


def pathloss_file(version):
    """
    Path of the ``PATHLOSS`` file for ``version``

    Parameters
    ----------
    version : str
        CRDS version (e.g. ``"0010"``, ``"0005"``) or a file path

    Returns
    -------
    path : str
        The shipped ``data/pathloss`` copy for a shipped version, else
        ``$CRDS_PATH/references/jwst/nirspec/jwst_nirspec_pathloss_{version}.fits``
    """
    if os.path.exists(str(version)):
        return str(version)
    if version in SHIPPED:
        return os.path.join(
            os.path.dirname(__file__), "data", "pathloss", SHIPPED[version]
        )
    crds = os.environ.get("CRDS_PATH", os.path.expanduser("~/crds_cache"))
    path = os.path.join(
        crds, "references", "jwst", "nirspec",
        f"jwst_nirspec_pathloss_{version}.fits",
    )
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"stsci_pathloss: {path} not found (crds sync --files "
            f"jwst_nirspec_pathloss_{version}.fits)"
        )
    return path


def ps_interpolator(version, aperture="MOS1x1"):
    """
    Interpolator of the ``PS`` cube over (wavelength [um], y, x)

    Parameters
    ----------
    version : str
        See `pathloss_file`

    aperture : str
        ``APERTURE`` of the ``PS`` extension

    Returns
    -------
    interp : `scipy.interpolate.RegularGridInterpolator`
        Linear, extrapolating outside the grid (callers clip)
    """
    from astropy.io import fits
    from scipy.interpolate import RegularGridInterpolator

    path = pathloss_file(version)
    key = (path, aperture)
    if key in _CACHE:
        return _CACHE[key]

    with fits.open(path) as hdul:
        ext = [
            h for h in hdul
            if h.name == "PS" and h.header.get("APERTURE") == aperture
        ]
        if len(ext) == 0:
            raise ValueError(f"{path}: no PS extension for {aperture}")
        data = np.asarray(ext[0].data, dtype=float)
        h = ext[0].header

    lam = (h["CRVAL3"] + h["CDELT3"] * np.arange(data.shape[0])) * 1.0e6
    y = h["CRVAL2"] + h["CDELT2"] * np.arange(data.shape[1])
    x = h["CRVAL1"] + h["CDELT1"] * np.arange(data.shape[2])
    interp = RegularGridInterpolator(
        (lam, y, x), data, bounds_error=False, fill_value=None
    )
    _CACHE[key] = interp
    return interp


def relative_throughput(interp, wave, x, y):
    """
    ``PS(lambda, y, x) / PS(lambda, 0, 0)``

    Parameters
    ----------
    interp : `scipy.interpolate.RegularGridInterpolator`
        From `ps_interpolator`

    wave : array-like
        Wavelengths, microns; clipped to the table range

    x, y : float
        Position in the shutter, clipped to +/- 0.5

    Returns
    -------
    ratio : array-like
        Same shape as ``wave``; 1 where ``wave`` is not finite
    """
    lam = np.clip(np.asarray(wave, dtype=float), interp.grid[0][0], interp.grid[0][-1])
    xs = float(np.clip(x, -0.5, 0.5))
    ys = float(np.clip(y, -0.5, 0.5))
    ok = np.isfinite(lam)
    out = np.ones_like(lam)
    n = ok.sum()
    pts = np.c_[lam[ok], np.full(n, ys), np.full(n, xs)]
    cen = np.c_[lam[ok], np.zeros(n), np.zeros(n)]
    out[ok] = interp(pts) / interp(cen)
    return out

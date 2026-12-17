"""
Point-source bar shadow (``bar_corr_mode="psf"``): the source pixels are not
divided by the uniform-light bar map, and the path loss gets the y throughput
of `msaexp.bar_psf`.
"""

import os
import glob

import numpy as np
import pytest

from .. import utils as msautils
from .. import slit_combine


def data_path():
    return os.path.join(os.path.dirname(__file__), "data")


def _slit_group(bar_corr_mode, ypos, prf, stsci_pathloss=None):
    os.chdir(data_path())
    files = sorted(glob.glob("*phot.*1345_933.fits"))
    obj = slit_combine.SlitGroup(
        files,
        f"bar_psf_{bar_corr_mode}",
        position_key="y_index",
        diffs=True,
        undo_barshadow=2,
        min_bar=0.4,
        bar_corr_mode=bar_corr_mode,
        undo_pathloss=True,
        trace_with_xpos=False,
        trace_with_ypos=False,
        trace_from_yoffset=True,
        lookup_prf=prf,
        stsci_pathloss=stsci_pathloss,
    )
    for slit in obj.slits:
        slit.source_ypos = ypos
    return obj


@pytest.fixture(scope="module")
def prf():
    return msautils.LookupTablePSF()


def test_psf_mode_leaves_source_pixels_uncorrected(prf):
    """
    With ``bar_corr_mode="psf"`` the data are the default (``wave``) data
    times msaexp's uniform map: no division by the map on the source pixels,
    same map and same ``min_bar`` mask
    """
    obj_wave = _slit_group("wave", 0.3, prf)
    obj_psf = _slit_group("psf", 0.3, prf)

    # same uniform map and the same min_bar cut
    assert np.allclose(obj_psf.bar, obj_wave.bar, equal_nan=True)
    for obj in (obj_wave, obj_psf):
        assert not np.any(obj.mask & ~(obj.bar > 0.4))

    # the outlier flags see different data and may differ in a few pixels
    ok = obj_psf.mask & obj_wave.mask
    assert (obj_psf.mask != obj_wave.mask).sum() < 0.01 * ok.sum()

    ok &= (obj_psf.bar < 0.95) & np.isfinite(obj_wave.data)
    assert ok.sum() > 100

    expected = (obj_wave.data * obj_wave.bar)[ok]
    assert np.allclose(obj_psf.data[ok], expected, rtol=1.0e-6)

    # and the default divides by the map, which differs by > 5 % there
    assert np.nanmedian(obj_wave.data[ok] / obj_psf.data[ok]) > 1.05


@pytest.mark.parametrize("ypos", [-0.3, 0.3])
def test_psf_mode_pathloss_includes_y_throughput(prf, ypos):
    """
    The path loss of ``bar_corr_mode="psf"`` is the x path loss of the lookup
    table times `msaexp.bar_psf.bar_throughput` at the fitted trace position
    in the shutter (`SlitGroup.trace_shutter_ypos`) and the fitted profile
    width
    """
    from .. import bar_psf

    obj = _slit_group("psf", ypos, prf)
    obj.fit_all_traces(niter=1)
    tab = obj.get_flat_diff_arrays(fit=obj.fit, with_pathloss=True)

    wave = np.asarray(tab["wave"])
    path = np.asarray(tab["pathloss"])
    expi = np.asarray(tab["exposure_index"])
    ok = np.isfinite(wave) & np.isfinite(path) & (wave > 1.0) & (wave < 5.0)
    assert ok.sum() > 100

    exp_of_index = {}
    for exp in obj.fit:
        for i in np.where(obj.unp[exp])[0]:
            exp_of_index[i] = exp

    y_loss = np.full(wave.shape, np.nan)
    for i in np.unique(expi[ok]):
        sel = ok & (expi == i)
        sigma = obj.fit[exp_of_index[i]]["sigma"]
        # MSA x in slit-width units where slit_combine converts it
        xscale = getattr(slit_combine, "MSA_XPOS_TO_SLIT_WIDTH", 1.0)
        tx = prf.path_loss(
            wave[sel],
            sigma=sigma,
            x_offset=obj.slits[i].source_xpos * xscale,
            order=slit_combine.LOOKUP_PRF_ORDER,
        )
        ty = bar_psf.bar_throughput(
            wave[sel], obj.trace_shutter_ypos(i), sigma=sigma
        )
        assert np.allclose(path[sel], tx * ty, rtol=1.0e-6)
        y_loss[sel] = path[sel] / tx

    # the source sits at y = -0.11 to -0.16: a little light is lost at 4-5 um
    assert 0.9 < np.nanmedian(y_loss[ok & (wave > 4.0)]) < 1.0


def test_psf_mode_uses_fitted_trace_position(prf):
    """
    ``Ty`` is evaluated where the fitted trace sits in the shutter, not at the
    planned ``source_ypos``.  The source of the test data sits at y = -0.11 to
    -0.16; the planned position is set to 0.3, where ``Ty`` is several per
    cent lower at 4-5 microns.  Moving the fitted trace by one pixel moves the
    position by the pixel scale of the bar map's coordinate.
    """
    from .. import bar_psf

    obj = _slit_group("psf", 0.3, prf)
    obj.fit_all_traces(niter=1)
    tab = obj.get_flat_diff_arrays(fit=obj.fit, with_pathloss=True)
    wave = np.asarray(tab["wave"])
    path = np.asarray(tab["pathloss"])
    expi = np.asarray(tab["exposure_index"])
    red = np.isfinite(wave) & np.isfinite(path) & (wave > 4.0) & (wave < 5.0)
    assert red.sum() > 50

    xscale = getattr(slit_combine, "MSA_XPOS_TO_SLIT_WIDTH", 1.0)
    for i in np.unique(expi[red]):
        sel = red & (expi == i)
        exp = [e for e in obj.fit if obj.unp[e][i]][0]
        sigma = obj.fit[exp]["sigma"]
        tx = prf.path_loss(
            wave[sel],
            sigma=sigma,
            x_offset=obj.slits[i].source_xpos * xscale,
            order=slit_combine.LOOKUP_PRF_ORDER,
        )
        ty_applied = np.nanmedian(path[sel] / tx)
        ty_planned = np.nanmedian(
            bar_psf.bar_throughput(wave[sel], 0.3, sigma=sigma)
        )
        # the planned position would lose > 2 % more than what is applied
        assert ty_applied > ty_planned + 0.02

    # moving the trace by +1 pixel moves the position by the local pixel
    # scale of the bar map's coordinate
    i = 0
    y0 = obj.trace_shutter_ypos(i)

    # measured also where the trace pixels are masked (next to a bar)
    keep = obj.mask[i, :].copy()
    obj.mask[i, :] = False
    assert np.isclose(obj.trace_shutter_ypos(i), y0)
    obj.mask[i, :] = keep

    ysh = obj.fixed_yshutter[i, :].reshape(obj.sh)
    per_pixel = np.nanmedian(np.diff(ysh, axis=0))
    obj.trace_coeffs[i] = obj.trace_coeffs[i] + np.array(
        [0.0] * (len(obj.trace_coeffs[i]) - 1) + [1.0]
    )
    y1 = obj.trace_shutter_ypos(i)
    assert np.isclose(y1 - y0, per_pixel, atol=0.01)


def test_bar_throughput_against_2d_airy():
    """
    ``Ty`` equals the fraction of an obscured Airy pattern (summed over x on a
    2D grid) inside the 0.46 arcsec open height, relative to a centered source
    """
    from scipy.special import j1
    from .. import bar_psf

    lam = 4.0
    step = 0.002
    grid = np.arange(-2.0, 2.0 + step / 2, step)
    xx, yy = np.meshgrid(grid, grid)
    v = np.pi * 6.5 * np.hypot(xx, yy) / 206264.806 / (lam * 1.0e-6)
    v[v == 0] = 1.0e-9
    eps = 0.11
    amp = 2 * j1(v) / v - eps**2 * 2 * j1(eps * v) / (eps * v)
    psf = (amp / (1 - eps**2)) ** 2
    marg = psf.sum(axis=1)

    def frac(y):
        yc = y * 0.529
        return marg[np.abs(grid - yc) < 0.23].sum()

    for y in [0.2, 0.3, 0.4]:
        expected = frac(y) / frac(0.0)
        ty = bar_psf.bar_throughput(np.array([lam]), y)[0]
        assert np.isclose(ty, expected, atol=0.004)
        assert np.isclose(bar_psf.bar_throughput(np.array([lam]), -y)[0], ty)

    # a centered source of any width is the reference; off center, extended
    # sources lose more than point sources
    for sigma in [0.0, 0.3, 1.0]:
        ty0 = bar_psf.bar_throughput(np.array([lam]), 0.0, sigma=sigma)[0]
        assert np.isclose(ty0, 1.0)

    assert bar_psf.open_fraction(np.array([lam]), 0.0, sigma=1.0)[0] < 0.8
    assert (
        bar_psf.bar_throughput(np.array([lam]), 0.3, sigma=0.3)[0]
        < bar_psf.bar_throughput(np.array([lam]), 0.3, sigma=0.0)[0]
    )


def test_psf_mode_default_uses_stsci_pathloss_0010(prf):
    """
    By default (``stsci_pathloss="0010"``) the ``psf`` path loss is the STScI
    point-source table ``PS(lambda, y, x) / PS(lambda, 0, 0)`` at
    ``source_xpos`` and the fitted trace position, read from the shipped copy
    of ``jwst_nirspec_pathloss_0010.fits``.
    """
    from astropy.io import fits
    from scipy.interpolate import RegularGridInterpolator
    from .. import stsci_pathloss

    os.chdir(data_path())
    files = sorted(glob.glob("*phot.*1345_933.fits"))
    obj = slit_combine.SlitGroup(
        files,
        "bar_psf_default",
        position_key="y_index",
        undo_barshadow=2,
        bar_corr_mode="psf",
        lookup_prf=prf,
    )
    assert obj.meta["stsci_pathloss"] == "0010"
    for slit in obj.slits:
        slit.source_ypos = 0.3
    obj.fit_all_traces(niter=1)
    tab = obj.get_flat_diff_arrays(fit=obj.fit, with_pathloss=True)
    wave = np.asarray(tab["wave"])
    path = np.asarray(tab["pathloss"])
    expi = np.asarray(tab["exposure_index"])
    ok = np.isfinite(wave) & np.isfinite(path) & (wave > 1.0) & (wave < 5.0)
    assert ok.sum() > 100

    # independent evaluation of the table
    path_file = stsci_pathloss.pathloss_file("0010")
    with fits.open(path_file) as hdul:
        d = hdul["PS"].data.astype(float)
        h = hdul["PS"].header
    lam = (h["CRVAL3"] + h["CDELT3"] * np.arange(d.shape[0])) * 1.0e6
    yy = h["CRVAL2"] + h["CDELT2"] * np.arange(d.shape[1])
    xx = h["CRVAL1"] + h["CDELT1"] * np.arange(d.shape[2])
    rgi = RegularGridInterpolator((lam, yy, xx), d)
    for i in np.unique(expi[ok]):
        sel = ok & (expi == i)
        x = np.clip(obj.slits[i].source_xpos, -0.5, 0.5)
        y = np.clip(obj.trace_shutter_ypos(i), -0.5, 0.5)
        w = np.clip(wave[sel], lam[0], lam[-1])
        one = np.ones_like(w)
        expect = rgi(np.c_[w, y * one, x * one]) / rgi(np.c_[w, 0 * one, 0 * one])
        assert np.allclose(path[sel], expect, rtol=1.0e-6)

    # differs from the msaexp lookup x loss times the bar_psf y throughput
    old = _slit_group("psf", 0.3, prf, stsci_pathloss=None)
    old.fit_all_traces(niter=1)
    tab_old = old.get_flat_diff_arrays(fit=old.fit, with_pathloss=True)
    path_old = np.asarray(tab_old["pathloss"])
    assert np.nanmax(np.abs(path[ok] / path_old[ok] - 1)) > 0.005


def test_stsci_relative_throughput_center_and_corner():
    """
    ``relative_throughput`` is 1 at the center and matches the 0010 cube
    ratio at a grid node (y = x = 0.3 is node 24 of 31)
    """
    from astropy.io import fits
    from .. import stsci_pathloss

    interp = stsci_pathloss.ps_interpolator("0010")
    wave = np.array([1.0, 3.0, 4.5])
    assert np.allclose(
        stsci_pathloss.relative_throughput(interp, wave, 0.0, 0.0), 1.0
    )
    d = fits.getdata(stsci_pathloss.pathloss_file("0010"), "PS")
    h = fits.getheader(stsci_pathloss.pathloss_file("0010"), "PS")
    k = 10  # wavelength node
    lam_k = (h["CRVAL3"] + h["CDELT3"] * k) * 1.0e6
    j = int(round((0.3 - h["CRVAL2"]) / h["CDELT2"]))
    expect = d[k, j, j] / d[k, 15, 15]
    got = stsci_pathloss.relative_throughput(interp, [lam_k], 0.3, 0.3)[0]
    assert np.isclose(got, expect, rtol=1.0e-6)
    assert np.isnan(
        stsci_pathloss.relative_throughput(interp, [np.nan], 0.3, 0.3)
    ).sum() == 0

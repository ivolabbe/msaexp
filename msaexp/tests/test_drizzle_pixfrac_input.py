import numpy as np

from msaexp import slit_combine


def _grid(nx=40):
    """Input pixel centres at integer x (one sub-pixel phase), three rows in y"""
    x, y = np.meshgrid(np.arange(nx, dtype=float), np.array([-1.0, 0.0, 1.0]))
    return x.ravel(), y.ravel()


def test_point_kernel_leaves_empty_bins_at_2x():
    x, y = _grid()
    xbin = np.arange(5, 35.01, 0.5)  # output bins half an input pixel wide
    ybin = np.arange(-1.5, 1.6, 1.0)
    one = np.ones_like(x)
    num, vnum, den, ntot = slit_combine.pseudo_drizzle(
        x, y, one, one, one, xbin, ybin, oversample=16, pixfrac=0.8, sample_axes="y"
    )
    assert (den[1] == 0).sum() >= len(xbin) // 2 - 1  # every other bin empty


def test_pixfrac_input_fills_bins_and_conserves_level():
    x, y = _grid()
    xbin = np.arange(5, 35.01, 0.5)
    ybin = np.arange(-1.5, 1.6, 1.0)
    one = np.ones_like(x)
    num, vnum, den, ntot = slit_combine.pseudo_drizzle(
        x, y, 3.0 * one, one, one, xbin, ybin, oversample=16,
        pixfrac_input=0.75, input_dx=np.ones(len(xbin)), sample_axes="xy",
    )
    assert (den[1] > 0).all()
    np.testing.assert_allclose(num[1] / den[1], 3.0)


def test_pixfrac_input_footprint_is_fraction_of_input_pixel():
    # one input pixel at x = 0; output bins 0.25 input pixel wide; drop 0.75 px
    xbin = np.arange(-1.0, 1.001, 0.25)
    ybin = np.array([-0.5, 0.5])
    num, vnum, den, ntot = slit_combine.pseudo_drizzle(
        np.array([0.0]), np.array([0.0]), np.array([1.0]), np.array([1.0]),
        np.array([1.0]), xbin, ybin, oversample=16, pixfrac_input=0.75,
        input_dx=np.ones(len(xbin)), sample_axes="x",
    )
    covered = (xbin[:-1] + 0.125)[den[0] > 0]
    assert covered.min() >= -0.375 - 0.125 and covered.max() <= 0.375 + 0.125
    np.testing.assert_allclose(den.sum(), 1.0)  # total weight conserved


def test_input_pixel_dispersion_matches_disp_file():
    w = np.array([1.0, 3.0, 5.0])
    d = slit_combine.input_pixel_dispersion("PRISM", w)
    assert np.all(d > 0) and d[0] > d[1]  # prism um per pixel falls from 1 to 3 um
    assert slit_combine.input_pixel_dispersion("G395M", np.array([4.0]))[0] > 1.5e-3


def _pixtab(wave, sci, seed=1):
    from astropy.table import Table

    rng = np.random.default_rng(seed)
    n = len(wave)
    return Table({
        "wave": wave, "sci": sci, "var_rnoise": np.full(n, 0.04), "var_total": np.full(n, 0.05),
        "profile": rng.uniform(0.2, 1.0, n), "yslit": rng.uniform(-2, 2, n),
        "pathloss": np.full(n, 0.9), "sky": rng.normal(0, 0.1, n),
    })


def test_pixel_table_to_1d_default_matches_point_binning():
    from scipy.stats import binned_statistic

    rng = np.random.default_rng(3)
    wave = np.sort(rng.uniform(2.0, 3.0, 4000))
    tab = _pixtab(wave, rng.normal(1.0, 0.2, wave.size))
    grid = np.arange(2.05, 2.95, 0.01)
    out = slit_combine.pixel_table_to_1d(tab, grid, weight=1 / tab["var_rnoise"])
    bins = slit_combine.msautils.array_to_bin_edges(grid)
    w = 1 / tab["var_rnoise"]
    num = binned_statistic(tab["wave"], tab["sci"] / tab["pathloss"] * w * tab["profile"], "sum", bins).statistic
    den = binned_statistic(tab["wave"], w * tab["profile"] ** 2, "sum", bins).statistic
    np.testing.assert_allclose(out["flux"], num / den, rtol=1e-10)


def test_pixel_table_to_1d_pixfrac_input_fills_bins_at_2x():
    # one sub-pixel phase: pixel centres at integer steps of 0.01 um
    wave = np.repeat(np.arange(2.0, 3.0, 0.01), 3)
    tab = _pixtab(wave, np.zeros(wave.size))
    tab["sci"] = 2.0 * tab["profile"]  # optimal extraction returns 2 / pathloss
    grid = np.arange(2.1, 2.9, 0.005)  # half the input pixel
    old = slit_combine.pixel_table_to_1d(tab, grid, weight=1 / tab["var_rnoise"])
    new = slit_combine.pixel_table_to_1d(
        tab, grid, weight=1 / tab["var_rnoise"], pixfrac_input=0.75,
        input_dx=np.full(grid.size, 0.01),
    )
    assert np.isfinite(old["flux"]).mean() < 0.6  # point binning: about every other bin empty
    assert np.isfinite(new["flux"]).all()
    np.testing.assert_allclose(new["flux"], 2.0 / 0.9, rtol=1e-10)
    np.testing.assert_allclose(new["npix"].sum(), old["npix"].sum(), rtol=1e-10)

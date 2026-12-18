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

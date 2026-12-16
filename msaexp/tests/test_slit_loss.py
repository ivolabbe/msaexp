"""
Slit loss across the slit from the telescope PSF at the slit plane
(`msaexp.slit_loss`), used by default by `~msaexp.utils.LookupTablePSF`.
"""

import numpy as np

from .. import utils as msautils


def test_default_slit_loss_follows_the_psf():
    """
    The telescope PSF at the slit grows ~5 times from 1 to 4.6 um, so an
    off-center point source loses much more light in the red, and a centered
    source in a 0.2" slit loses little at 1 um.  The table built from the
    detector-plane profile is nearly flat (0.906 at 1 um, 0.919 at 4.46 um at
    x = 0.227) and loses 13 % of a centered source at 1 um.
    """
    prf = msautils.LookupTablePSF()
    wave = np.array([1.0, 4.46])

    # centered point source, absolute throughput through the 0.2" slit
    l0 = np.interp(wave, prf.psf_wave, prf.psf_slit_loss[:, 0, 0])
    assert l0[0] > 0.93
    assert 0.75 < l0[1] < 0.86

    # off-center point source, relative to centered: chromatic
    rel = prf.path_loss(wave, sigma=0.0, x_offset=0.3)
    assert rel[0] > 0.95
    assert rel[1] < 0.85

    # a point source on the slit edge keeps about half of its centered light
    edge = prf.path_loss(np.array([1.5, 3.0, 4.5]), sigma=0.0, x_offset=0.5)
    assert np.all((edge > 0.45) & (edge < 0.65))


def test_table_slit_loss_still_available():
    """``slit_loss="table"`` keeps the LOSS extension of the file"""
    prf = msautils.LookupTablePSF(slit_loss="table")
    assert prf.slit_loss_model == "table"
    rel = prf.path_loss(np.array([1.0, 4.46]), sigma=0.0, x_offset=0.227)
    assert np.allclose(rel, [0.906, 0.919], atol=0.003)


def test_airy_marginal_normalized():
    from ..slit_loss import airy_x_marginal

    x = np.arange(-3, 3.001, 0.002)
    lsf = airy_x_marginal(2.0, x)
    assert np.isclose((lsf * 0.002).sum(), 1.0, rtol=1.0e-6)
    assert np.argmax(lsf) == len(x) // 2

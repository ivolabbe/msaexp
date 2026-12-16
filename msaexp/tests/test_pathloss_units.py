"""
Path loss of MSA slitlets: ``source_xpos`` (shutter pitch units) must be
converted to the slit-width units of the S200A1 lookup table.
"""

import os
import glob

import numpy as np

from .. import utils as msautils
from .. import slit_combine


def data_path():
    return os.path.join(os.path.dirname(__file__), "data")


def _slit_group():
    os.chdir(data_path())
    files = sorted(glob.glob("*phot.*1345_933.fits"))
    prf = msautils.LookupTablePSF()
    obj = slit_combine.SlitGroup(
        files,
        "pathloss_units",
        position_key="y_index",
        diffs=True,
        undo_barshadow=2,
        min_bar=0.4,
        bar_corr_mode="wave",
        undo_pathloss=True,
        trace_with_xpos=False,
        trace_with_ypos=False,
        trace_from_yoffset=True,
        lookup_prf=prf,
    )
    return obj, prf


def test_msa_xpos_conversion_factor():
    """Pitch / open width of the MSA shutters in the dispersion direction"""
    assert np.isclose(slit_combine.MSA_XPOS_TO_SLIT_WIDTH, 0.268 / 0.200)


def test_msa_pathloss_uses_slit_units():
    """
    The path loss of an MSA slitlet evaluates the lookup table at
    ``source_xpos * 0.268 / 0.200``: a source on the edge of the open area
    (``source_xpos`` = 0.373) sits at the slit edge of the table (0.5).
    """
    obj, prf = _slit_group()
    assert not obj.IS_FIXED_SLIT

    xpos = 0.3
    for slit in obj.slits:
        slit.source_xpos = xpos

    obj.fit_all_traces(niter=1)
    fit = obj.fit
    for exp in fit:
        fit[exp]["sigma"] = 0.0

    tab = obj.get_flat_diff_arrays(fit=fit, with_pathloss=True)

    wave = np.asarray(tab["wave"])
    path = np.asarray(tab["pathloss"])
    ok = np.isfinite(wave) & np.isfinite(path) & (wave > 1.0) & (wave < 5.0)
    assert ok.sum() > 100

    expected = prf.path_loss(
        wave[ok], sigma=0.0, x_offset=xpos * 0.268 / 0.200
    )
    unscaled = prf.path_loss(wave[ok], sigma=0.0, x_offset=xpos)

    assert np.allclose(path[ok], expected, rtol=1.0e-6)
    # and the two conventions differ by several per cent at this offset
    assert np.nanmedian(unscaled / expected) > 1.05

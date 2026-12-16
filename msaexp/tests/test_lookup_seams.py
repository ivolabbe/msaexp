"""
The default grating-merged lookup table must not jump where the per-grating
tables join (1.2, 2.0 and 3.0 microns), neither in the path loss (LOSS) nor in
the profile of the optimal extraction (PROF).
"""

import os

import numpy as np

from .. import utils as msautils
from .. import slit_combine

# Wavelength step, microns: about half a PRISM pixel at 3 microns
DLAM = 0.005

# Largest relative change allowed over DLAM.  The changes between the nodes
# of a single grating are below 0.25 per cent; the joins of version 001 jump
# by up to 6 per cent (path loss) and 3 per cent (profile) at 3.0 microns.
MAX_JUMP = 0.005

WAVE = np.arange(0.65, 5.25, 0.0025)
SIGMAS = [0.0, 0.2, 0.5, 1.0]
X_OFFSETS = [0.1, 0.25, 0.4, 0.5]


def test_merged_pathloss_no_jumps():
    """
    Path loss relative to a centered point source, at wavelengths DLAM apart
    """
    prf = msautils.LookupTablePSF()

    for sigma in SIGMAS:
        for x in X_OFFSETS:
            p0 = prf.path_loss(WAVE, sigma=sigma, x_offset=x)
            p1 = prf.path_loss(WAVE + DLAM, sigma=sigma, x_offset=x)
            jump = np.abs(np.log(p1 / p0))
            i = np.argmax(jump)
            assert jump[i] < MAX_JUMP, (
                f"{prf.psf_file}: path loss changes by {jump[i]:.2%} "
                f"from {WAVE[i]:.4f} to {WAVE[i] + DLAM:.4f} um "
                f"(sigma={sigma}, x_offset={x})"
            )


def test_merged_profile_no_jumps():
    """
    Flux step of an optimal extraction, sum(p0 p1) / sum(p0^2) - 1, between
    the profiles at wavelengths DLAM apart
    """
    prf = msautils.LookupTablePSF()
    yslit = np.arange(-6, 6.001, 0.05)

    profiles = {}
    for dw in [0.0, DLAM]:
        w2d, y2d = np.meshgrid(WAVE + dw, yslit)
        profiles[dw] = [
            prf.evaluate(sigma=sigma, dy=0.0, slit_coords=(w2d, y2d))
            for sigma in SIGMAS
        ]

    for sigma, p0, p1 in zip(SIGMAS, profiles[0.0], profiles[DLAM]):
        step = np.abs((p0 * p1).sum(axis=0) / (p0**2).sum(axis=0) - 1)
        i = np.argmax(step)
        assert step[i] < MAX_JUMP, (
            f"{prf.psf_file}: profile step {step[i]:.2%} "
            f"from {WAVE[i]:.4f} to {WAVE[i] + DLAM:.4f} um (sigma={sigma})"
        )


def test_lookup_prf_default_versions(monkeypatch):
    """
    Merged tables default to version 002, per-grating tables stay at 001
    """

    class FileName:
        def __init__(self, psf_file=None, **kwargs):
            self.psf_file = psf_file

    monkeypatch.setattr(slit_combine.msautils, "LookupTablePSF", FileName)
    # set_lookup_prf sets the module global; restore it after the test
    monkeypatch.setattr(slit_combine, "LOOKUP_PRF", slit_combine.LOOKUP_PRF)

    prf = slit_combine.set_lookup_prf()
    assert prf.psf_file == "nirspec_merged_s200a1_exp_psf_lookup_002.fits"

    prf = slit_combine.set_lookup_prf(version="001")
    assert prf.psf_file == "nirspec_merged_s200a1_exp_psf_lookup_001.fits"

    prf = slit_combine.set_lookup_prf(
        grating="G395M", filter="F290LP", lookup_prf_type="by_grating"
    )
    assert (
        prf.psf_file == "nirspec_g395m_f290lp_s200a1_exp_psf_lookup_001.fits"
    )

    # Every merged default is shipped with the package
    path = os.path.join(msautils.module_data_path(), "psf")
    for fixed_slit in ["s200a1", "s200a2", "s400a1", "s1600a1"]:
        prf = slit_combine.set_lookup_prf(fixed_slit=fixed_slit)
        assert os.path.exists(os.path.join(path, prf.psf_file))

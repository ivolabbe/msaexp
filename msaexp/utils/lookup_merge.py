"""
Build the grating-merged lookup tables of `~msaexp.utils.LookupTablePSF`.

The merged tables ``nirspec_merged_{slit}_exp_psf_lookup_{version}.fits``
cover 0.5 to 5.7 microns, which no single grating does, so they are built from
the per-grating fixed-slit tables of the msaexp-calibration repository
(https://github.com/gbrammer/msaexp-calibration, ``data/``).

Version 001 concatenated the tables at 1.2, 2.0 and 3.0 microns
(msaexp-calibration ``notebooks/lookup-table-psf.ipynb``). At 3.0 microns
the G235M and G395M nodes are 0.005 microns apart and differ by 1 per cent in
the path loss (point source at x = 0.23) and by 6 per cent in
``1 / sum(p**2)`` of the profile, so the path loss and the profile used for
the optimal extraction jump there. Version 002 cross-fades neighboring tables
linearly over the wavelengths that both gratings cover (``BLEND_WINDOWS``).
Outside these windows it keeps the nodes of version 001.

Version 002 was made with

.. code-block:: python

    from msaexp.utils import lookup_merge

    for slit in ["s200a1", "s1600a1"]:
        hdul = lookup_merge.merge_lookup_tables(
            path="msaexp-calibration/data", slit=slit
        )
        hdul.writeto(f"nirspec_merged_{slit}_exp_psf_lookup_002.fits")

from msaexp-calibration commit bf44939.
"""

import os

import numpy as np
import astropy.io.fits as pyfits
import grizli.utils

__all__ = ["MERGE_GRATINGS", "BLEND_WINDOWS", "merge_lookup_tables"]

#: Per-grating tables, in wavelength order
MERGE_GRATINGS = (
    "g140m_f070lp",
    "g140m_f100lp",
    "g235m_f170lp",
    "g395m_f290lp",
)

#: Cross-fade windows (microns) between neighboring gratings: the overlaps of
#: their nominal ranges (JDox "NIRSpec Dispersers and Filters": G140M/F070LP
#: 0.70-1.27, G140M/F100LP 0.97-1.84, G235M/F170LP 1.66-3.07, G395M/F290LP
#: 2.87-5.10)
BLEND_WINDOWS = ((0.97, 1.27), (1.66, 1.84), (2.87, 3.07))

#: Nodes kept, microns, as in version 001; the table is then padded with
#: copies of its first and last nodes at ``PAD_WAVE``
WAVE_RANGE = (0.4, 5.3)
PAD_WAVE = (0.5, 5.7)


def _read_table(file: str) -> dict:
    """
    Read a lookup table and keep its valid wavelength nodes, as
    `~msaexp.utils.LookupTablePSF.read_data` does: nodes where the profile is
    NaN everywhere are dropped and remaining NaN values set to zero.
    """
    with pyfits.open(file) as im:
        prof = im["PROF"].data.astype(float)
        valid = np.isfinite(prof[:, :, 0]).sum(axis=0) > 0
        tab = {
            "PROF": np.nan_to_num(prof[:, valid, :], nan=0.0),
            "WAVE": im["WAVE"].data[valid].astype(float),
            "LOSS": np.nan_to_num(
                im["LOSS"].data[valid, :, :].astype(float), nan=0.0
            ),
        }
        for ext in ["YSLIT", "SIGMA", "LOSS_XOFFSET"]:
            tab[ext] = im[ext].data.astype(float)

    if np.any(np.diff(tab["WAVE"]) <= 0):
        raise ValueError(f"{file}: wavelength nodes not increasing")

    return tab


def _interp_nodes(tab: dict, wave: np.ndarray) -> tuple:
    """
    PROF and LOSS of ``tab`` at wavelengths ``wave``, linear between its
    nodes and constant beyond them (as `~msaexp.utils.LookupTablePSF`
    interpolates with ``order=1``)
    """
    wi = np.interp(wave, tab["WAVE"], np.arange(len(tab["WAVE"])))
    i0 = np.floor(wi).astype(int)
    i1 = np.minimum(i0 + 1, len(tab["WAVE"]) - 1)
    f = wi - i0

    prof = (
        tab["PROF"][:, i0, :] * (1 - f)[None, :, None]
        + tab["PROF"][:, i1, :] * f[None, :, None]
    )
    loss = (
        tab["LOSS"][i0, :, :] * (1 - f)[:, None, None]
        + tab["LOSS"][i1, :, :] * f[:, None, None]
    )
    return prof, loss


def merge_lookup_tables(
    path: str = "./",
    slit: str = "s200a1",
    gratings: tuple = MERGE_GRATINGS,
    windows: tuple = BLEND_WINDOWS,
    version: str = "001",
    verbose: bool = True,
) -> pyfits.HDUList:
    """
    Merge per-grating lookup tables, cross-fading them where they overlap

    Between windows the merged table holds the nodes of one grating, unchanged.
    Inside a window ``(w0, w1)`` between gratings ``i`` and ``i+1`` it holds
    the nodes of both, plus nodes at ``w0`` and ``w1``, and each extension
    (PROF and LOSS) is ``(1 - f) * table_i + f * table_i+1``, with
    ``f = (wave - w0) / (w1 - w0)``, where each table is interpolated
    linearly between its own nodes. PROF and LOSS are both linear in the PSF
    profile, so the merged LOSS is the slit loss of the merged PROF.

    Parameters
    ----------
    path : str
        Directory with the files
        ``nirspec_{grating}_{slit}_exp_psf_lookup_{version}.fits``

    slit : str
        Fixed slit of the tables, e.g., "s200a1" or "s1600a1"

    gratings : tuple of str
        Grating and filter keys, in wavelength order

    windows : tuple of (float, float)
        Cross-fade windows, microns, one between each pair of neighboring
        gratings

    version : str
        Version of the per-grating tables

    verbose : bool
        Log messages

    Returns
    -------
    hdul : `~astropy.io.fits.HDUList`
        Merged table, with the extensions of the input tables
    """
    if len(windows) != len(gratings) - 1:
        raise ValueError(
            f"{len(gratings)} gratings need {len(gratings) - 1} windows"
        )

    edges = np.array(windows, dtype=float).flatten()
    if np.any(np.diff(edges) <= 0):
        raise ValueError(f"windows {windows} must be increasing and disjoint")

    files = [
        os.path.join(path, f"nirspec_{g}_{slit}_exp_psf_lookup_{version}.fits")
        for g in gratings
    ]
    tabs = [_read_table(file) for file in files]

    for ext in ["YSLIT", "SIGMA", "LOSS_XOFFSET"]:
        for file, tab in zip(files[1:], tabs[1:]):
            if not np.array_equal(tab[ext], tabs[0][ext]):
                raise ValueError(f"{ext} of {file} differs from {files[0]}")

    # Range of each grating outside the windows
    lo = np.hstack([WAVE_RANGE[0], edges[1::2]])
    hi = np.hstack([edges[0::2], WAVE_RANGE[1]])

    nodes = []
    for i, tab in enumerate(tabs):
        w = tab["WAVE"]
        nodes.append(w[(w >= lo[i]) & (w < hi[i])])
        if i < len(windows):
            w0, w1 = windows[i]
            wn = tabs[i + 1]["WAVE"]
            nodes += [
                [w0, w1],
                w[(w > w0) & (w < w1)],
                wn[(wn > w0) & (wn < w1)],
            ]

    wave = np.unique(np.hstack(nodes))

    # Cross-fade weight of each grating at each node
    weights = np.zeros((len(tabs), len(wave)))
    for i in range(len(tabs)):
        weights[i, (wave >= lo[i]) & (wave <= hi[i])] = 1.0

    for i, (w0, w1) in enumerate(windows):
        inw = (wave > w0) & (wave < w1)
        f = (wave[inw] - w0) / (w1 - w0)
        weights[i, inw] = 1 - f
        weights[i + 1, inw] = f

    ny, _, nsig = tabs[0]["PROF"].shape
    prof = np.zeros((ny, len(wave), nsig))
    loss = np.zeros((len(wave),) + tabs[0]["LOSS"].shape[1:])
    for i, tab in enumerate(tabs):
        use = weights[i] > 0
        prof_i, loss_i = _interp_nodes(tab, wave[use])
        prof[:, use, :] += prof_i * weights[i, use][None, :, None]
        loss[use, :, :] += loss_i * weights[i, use][:, None, None]

    # Pad the ends as in version 001
    wave = np.hstack([PAD_WAVE[0], wave, PAD_WAVE[1]])
    prof = np.concatenate([prof[:, :1, :], prof, prof[:, -1:, :]], axis=1)
    loss = np.concatenate([loss[:1], loss, loss[-1:]], axis=0)

    hdul = pyfits.HDUList(
        [
            pyfits.PrimaryHDU(),
            pyfits.ImageHDU(data=prof, name="PROF"),
            pyfits.ImageHDU(data=tabs[0]["YSLIT"], name="YSLIT"),
            pyfits.ImageHDU(data=wave, name="WAVE"),
            pyfits.ImageHDU(data=tabs[0]["SIGMA"], name="SIGMA"),
            pyfits.ImageHDU(data=tabs[0]["LOSS_XOFFSET"], name="LOSS_XOFFSET"),
            pyfits.ImageHDU(data=loss, name="LOSS"),
        ]
    )
    hdul["WAVE"].header["BUNIT"] = "micron"

    h = hdul[0].header
    h["SLIT"] = slit, "Fixed slit of the input tables"
    for i, file in enumerate(files):
        h[f"INFILE{i}"] = os.path.basename(file), "Input table"
    for i, (w0, w1) in enumerate(windows):
        h[f"BLEND{i}LO"] = w0, f"Cross-fade window {i} start, micron"
        h[f"BLEND{i}HI"] = w1, f"Cross-fade window {i} end, micron"

    msg = (
        f"msaexp.utils.lookup_merge: {slit} {len(wave)} nodes from "
        + ", ".join(gratings)
        + f", cross-faded over {windows} micron"
    )
    grizli.utils.log_comment(
        grizli.utils.LOGFILE, msg, verbose=verbose, show_date=False
    )

    return hdul

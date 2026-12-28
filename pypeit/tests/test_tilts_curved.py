"""
Tests of the wavelength tilts in a synthetic, curved echelle order.

The light of a line that crosses the slit center at the spectral pixel ``y0``
is placed on the pixels given by :func:`line_offset`.  The tilts are therefore
known exactly for all pixels, including those far away from any line.  The
curvature of the order and the tilts of the lines are similar to those of the
X-Shooter NIR arm, scaled to a smaller detector.
"""
import numpy as np
import pytest

from pypeit import find_objects
from pypeit import extraction
from pypeit import PypeItError
from pypeit import slittrace
from pypeit import specobjs
from pypeit import wavetilts
from pypeit.images.buildimage import TiltImage
from pypeit.images.detector_container import DetectorContainer
from pypeit.images.pypeitimage import PypeItImage
from pypeit.par import pypeitpar
from pypeit.spectrographs.util import load_spectrograph
from pypeit.tests import tstutils


NSPEC = 800
"""Number of spectral pixels in the image with the synthetic order."""

NSPAT = 140
"""Number of spatial pixels in the image with the synthetic order."""

HALF_WIDTH = 15.
"""Half the width of the order in pixels."""


def slit_center(spec):
    """
    Return the spatial pixel of the center of the order at spectral pixel
    ``spec``.
    """
    u = 2. * spec / (NSPEC - 1) - 1.
    return 115. - 15. * u - 70. * u**2 - 5. * u**4


def line_offset(spec, dspat):
    """
    Return the difference between the spectral pixel at a distance ``dspat``
    from the slit center and the one at the slit center, ``spec``, for a line.
    """
    u = 2. * spec / (NSPEC - 1) - 1.
    return (0.2 + 0.15 * u) * dspat + 2e-4 * dspat**2


def true_tilts(spec, spat):
    """
    Return the spectral pixel at which the light on the pixels ``(spec, spat)``
    crosses the slit center; i.e., invert :func:`line_offset`.
    """
    tilts = np.array(spec, dtype=float)
    for _ in range(30):
        tilts = spec - line_offset(tilts, spat - slit_center(tilts))
    return tilts


def tilts_error(tilts, slitmask, flexure=0.):
    """
    Return the absolute error, in spectral pixels, of the ``tilts`` of the
    pixels on the slit for an image that is shifted by ``flexure``.
    """
    spec, spat = np.where(slitmask != -1)
    return np.absolute((NSPEC - 1) * tilts[spec,spat] - true_tilts(spec, spat - flexure))


def build_tilts(path, lines, flexure=None, binning=1, par=None):
    """
    Trace and fit the tilts using an image of arc lines.

    Parameters
    ----------
    path : :obj:`str`, :class:`pathlib.Path`
        Directory used for the names of the calibration frames.
    lines : :class:`numpy.ndarray`
        Spectral pixels at which the lines cross the slit center.
    flexure : :obj:`float`, optional
        Shift of the order in the arc image with respect to its traced edges.
        If None, there is no shift and no flexure correction.
    binning : :obj:`int`, optional
        Number of pixels of the arc image, along each axis, that correspond to
        one pixel of the image used to trace the edges.
    par : :class:`~pypeit.par.pypeitpar.WaveTiltsPar`, optional
        Parameters used to trace and fit the tilts.  If None, use the defaults.

    Returns
    -------
    tilts : :class:`~pypeit.wavetilts.WaveTilts`
        The fit to the tilts.
    slits : :class:`~pypeit.slittrace.SlitTraceSet`
        The edges of the order.
    """
    center = slit_center(np.arange(NSPEC))[:,None]
    slits = slittrace.SlitTraceSet(
        center - HALF_WIDTH, center + HALF_WIDTH, 'Echelle', nspat=NSPAT,
        PYP_SPEC='vlt_xshooter_nir', ech_order=np.array([11])
    )
    slits.set_paths(str(path), 'A', '1', 'DET01')

    # Pixels of the arc image in the coordinates of the slits; see resize_slits2arc
    spec, spat = np.meshgrid(
        np.linspace(0, NSPEC-1, NSPEC*binning), np.arange(NSPAT*binning) / binning, indexing='ij'
    )
    tilts = true_tilts(spec, spat - (0. if flexure is None else flexure))
    arc = 100. + 5000. * np.sum(
        [np.exp(-(tilts - line)**2 / 2 / 1.5**2) for line in lines], axis=0
    )
    arc += np.sqrt(arc) * np.random.default_rng(seed=99).normal(size=arc.shape)
    tiltimg = TiltImage(
        arc, detector=DetectorContainer(**tstutils.default_detector()),
        PYP_SPEC='vlt_xshooter_nir'
    )
    tiltimg.set_paths(str(path), 'A', '1', 'DET01')

    builder = wavetilts.BuildWaveTilts(
        tiltimg, slits, load_spectrograph('vlt_xshooter_nir'),
        pypeitpar.WaveTiltsPar() if par is None else par,
        pypeitpar.WavelengthSolutionPar(fwhm=3.5*binning, fwhm_fromlines=False),
        spat_flexure=flexure
    )
    return builder.run(doqa=False), slits


def arc_lines(spec_min, spec_max):
    """
    Return the spectral pixels of a set of irregularly spaced arc lines between
    ``spec_min`` and ``spec_max``.
    """
    lines = np.arange(20., NSPEC, 25.)
    lines += np.random.default_rng(seed=42).uniform(-5., 5., size=lines.size)
    return lines[(lines > spec_min) & (lines < spec_max)]


def test_curved_order(tmp_path):
    tilts, slits = build_tilts(tmp_path, arc_lines(0., NSPEC))
    slitmask = slits.slit_img(initial=True)
    error = tilts_error(tilts.fit2tiltimg(slitmask), slitmask)
    assert np.percentile(error, 95) < 0.05, 'The tilts of a curved order should be accurate'


@pytest.mark.parametrize('spec_min, spec_max', [(350., NSPEC), (0., 450.)])
def test_beyond_lines(tmp_path, spec_min, spec_max):
    tilts, slits = build_tilts(tmp_path, arc_lines(spec_min, spec_max))
    slitmask = slits.slit_img(initial=True)
    error = tilts_error(tilts.fit2tiltimg(slitmask), slitmask)
    spec = np.where(slitmask != -1)[0]
    has_lines = (spec > spec_min) & (spec < spec_max)
    assert np.percentile(error[has_lines], 95) < 0.05, \
        'The tilts should not be affected by the region without arc lines'
    assert np.percentile(error[np.logical_not(has_lines)], 95) < 0.1, \
        'The tilts should continue smoothly beyond the arc lines'


def test_minmax_extrap(tmp_path):
    images = []
    for minmax_extrap in [[0., 0.], [NSPEC, 0.]]:
        tilts, slits = build_tilts(
            tmp_path, arc_lines(350., NSPEC),
            par=pypeitpar.WaveTiltsPar(minmax_extrap=minmax_extrap)
        )
        images.append(tilts.fit2tiltimg(slits.slit_img(initial=True)))
    assert np.amax(np.absolute(images[1] - images[0])[:350]) > 1. / (NSPEC - 1), \
        'The higher-order fit should be used beyond the arc lines if requested'


def test_all_rejected(tmp_path):
    tilts, slits = build_tilts(
        tmp_path, arc_lines(0., NSPEC), par=pypeitpar.WaveTiltsPar(maxdev2d=1e-9)
    )
    slitmask = slits.slit_img(initial=True)
    spec, spat = np.where(slitmask != -1)
    assert np.allclose(tilts.fit2tiltimg(slitmask)[spec,spat], spec / (NSPEC - 1)), \
        'There should be no tilt if the fit rejects all of the arc lines'


def test_binned_arc(tmp_path):
    tilts, slits = build_tilts(tmp_path, arc_lines(0., NSPEC), binning=2)
    slitmask = slits.slit_img(initial=True)
    error = tilts_error(tilts.fit2tiltimg(slitmask), slitmask)
    assert np.percentile(error, 95) < 0.05, \
        'The tilts should not depend on the binning of the arc image'


@pytest.mark.parametrize(
    'tilt_flexure, sci_flexure', [(None, 5.), (None, -5.), (4., None), (4., 4.), (4., -2.5)]
)
def test_spatial_flexure(tmp_path, tilt_flexure, sci_flexure):
    tilts, slits = build_tilts(tmp_path, arc_lines(0., NSPEC), flexure=tilt_flexure)
    spectrograph = load_spectrograph('vlt_xshooter_nir')
    par = spectrograph.default_pypeit_par()
    par['calibrations']['tiltframe']['process']['spat_flexure_correct'] = tilt_flexure is not None
    par['scienceframe']['process']['spat_flexure_correct'] = sci_flexure is not None
    image = np.ones((NSPEC, NSPAT))
    sciimg = PypeItImage(
        image, ivar=image, detector=DetectorContainer(**tstutils.default_detector()),
        spat_flexure=sci_flexure
    )
    for reduction in [
        find_objects.FindObjects.get_instance(
            sciimg, slits, spectrograph, par, 'science', waveTilts=tilts
        ),
        extraction.Extract.get_instance(
            sciimg, slits, specobjs.SpecObjs(), spectrograph, par, 'science', waveTilts=tilts,
            waveimg=image
        )
    ]:
        error = tilts_error(
            reduction.tilts, reduction.slitmask, flexure=0. if sci_flexure is None else sci_flexure
        )
        assert np.percentile(error, 95) < 0.05, 'The tilts should be shifted with the slits'


def test_slit_center(tmp_path):
    tilts, slits = build_tilts(tmp_path, arc_lines(0., NSPEC), flexure=4.)
    assert np.allclose(tilts.slit_cen, slits.center), \
        'The slit centers should not include the flexure of the tilt image'

    slitmask = slits.slit_img(initial=True)
    with pytest.raises(PypeItError):
        # Image with the wrong number of spectral pixels
        tilts.fit2tiltimg(slitmask[1:])
    # Tilts from an older version of PypeIt
    tilts.slit_cen = None
    with pytest.raises(PypeItError):
        tilts.fit2tiltimg(slitmask)

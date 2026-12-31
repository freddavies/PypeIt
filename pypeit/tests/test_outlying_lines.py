"""
Tests of the rejection of traced lines with a tilt that does not match the
other lines of the same slit.
"""
import numpy as np
import pytest

from pypeit import slittrace
from pypeit import wavetilts
from pypeit.core import tracewave
from pypeit.images.buildimage import TiltImage
from pypeit.images.detector_container import DetectorContainer
from pypeit.par import pypeitpar
from pypeit.spectrographs.util import load_spectrograph
from pypeit.tests import tstutils


NSPEC = 800
"""Number of spectral pixels."""

NSPAT = 60
"""Number of spatial pixels."""

CENTER = 30.
"""Spatial pixel of the center of the slit."""

HALF_WIDTH = 20.
"""Half the width of the slit in pixels."""


def slope(spec):
    """Return the tilt of a line at spectral pixel ``spec``."""
    x = spec / (NSPEC - 1)
    return 0.15 + 0.1 * x + 0.02 * x**2


def arc_lines(nlines, spec_max=450.):
    """Return the spectral pixels of a set of irregularly spaced arc lines."""
    lines = np.linspace(20., spec_max, nlines)
    return lines + np.random.default_rng(seed=42).uniform(-3., 3., size=nlines)


def traced_lines(lines, slopes, fwhm=4.):
    """
    Return a dictionary with the elements of the output of
    :func:`~pypeit.core.tracewave.trace_tilts_work` that are needed to find
    outlying lines.

    Parameters
    ----------
    lines : :class:`numpy.ndarray`
        Spectral pixels at which the lines cross the slit center.
    slopes : :class:`numpy.ndarray`
        Tilts of the lines.
    fwhm : :obj:`float`, optional
        FWHM of the lines.
    """
    nlines = lines.size
    dspat = np.tile(np.arange(NSPAT) - CENTER, (nlines, 1)).T
    # The slopes have small errors
    _slopes = slopes + np.random.default_rng(seed=1).normal(scale=0.001, size=nlines)
    return dict(
        nlines=nlines, fwhm=fwhm, use_tilt=np.ones(nlines, dtype=bool), tilts_dspat=dspat,
        tilts_mask=np.absolute(dspat) < HALF_WIDTH, tilts_bpm=np.zeros(dspat.shape, dtype=bool),
        tilts_spec=np.tile(lines, (NSPAT, 1)), tilts_fit=lines + _slopes * dspat
    )


def test_no_outliers():
    lines = arc_lines(18)
    trace_dict = traced_lines(lines, slope(lines))
    assert not np.any(tracewave.find_outlying_lines(trace_dict)), 'All lines are good'

    # The last line is far away from the others
    lines[-1] = 780.
    trace_dict = traced_lines(lines, slope(lines))
    assert not np.any(tracewave.find_outlying_lines(trace_dict)), \
        'Should not reject a good line because it is isolated'

    # The last line is only measured in part of the slit
    trace_dict['tilts_bpm'][int(CENTER):,-1] = True
    trace_dict['tilts_fit'][int(CENTER):,-1] += 5.
    assert not np.any(tracewave.find_outlying_lines(trace_dict)), \
        'Should not compare lines at positions where they are not measured'


@pytest.mark.parametrize('spec', [[600.], [5.], [230.], [560., 640.], [5., 600.]])
def test_level_lines(spec):
    lines = np.append(arc_lines(18), spec)
    slopes = slope(lines)
    slopes[18:] = 0.
    srt = np.argsort(lines)
    trace_dict = traced_lines(lines[srt], slopes[srt])
    assert np.array_equal(tracewave.find_outlying_lines(trace_dict), srt >= 18), \
        'Should only reject the lines without a tilt'
    assert not np.any(tracewave.find_outlying_lines(trace_dict, maxdev=100.)), \
        'Should not reject any lines with a high threshold'

    # Lines that are not used are not tested
    trace_dict['use_tilt'][srt >= 18] = False
    assert not np.any(tracewave.find_outlying_lines(trace_dict)), 'Should ignore unused lines'


def test_no_common_trend():
    lines = arc_lines(18)
    slopes = slope(lines)
    slopes[::3] = 0.
    assert not np.any(tracewave.find_outlying_lines(traced_lines(lines, slopes))), \
        'Should use all lines if there are too many outliers'

    lines = arc_lines(7)
    slopes = slope(lines)
    slopes[-1] = 0.
    assert not np.any(tracewave.find_outlying_lines(traced_lines(lines, slopes))), \
        'Should use all lines if there are only a few'


def build_tilts(path, streaks, maxdev_lines):
    """
    Trace and fit the tilts using a synthetic image of arc lines that has
    additional, level streaks of light in the slit.

    Parameters
    ----------
    path : :class:`pathlib.Path`
        Directory used for the names of the calibration frames.
    streaks : :obj:`list`
        Spectral pixels of the streaks.
    maxdev_lines : :obj:`float`
        Maximum deviation of the tilt of a line from that of the other lines.

    Returns
    -------
    lines : :class:`numpy.ndarray`
        Spectral pixels of the lines used to fit the tilts.
    error : :class:`numpy.ndarray`
        Error of the tilts in spectral pixels.  Shape is
        :math:`(N_{\rm spec}, N_{\rm spat})`; pixels off the slit are 0.
    """
    edge = np.full((NSPEC, 1), CENTER)
    slits = slittrace.SlitTraceSet(
        edge - HALF_WIDTH, edge + HALF_WIDTH, 'Echelle', nspat=NSPAT, PYP_SPEC='vlt_xshooter_vis',
        ech_order=np.array([16])
    )
    slits.set_paths(str(path), 'A', '1', 'DET01')

    # Spectral pixel at which the light of each pixel crosses the slit center
    spec, spat = np.meshgrid(np.arange(NSPEC), np.arange(NSPAT), indexing='ij')
    tilts = spec.astype(float)
    for _ in range(30):
        tilts = spec - slope(tilts) * (spat - CENTER)

    arc = 100. + 5000. * np.sum(
        [np.exp(-(tilts - line)**2 / 2 / 1.5**2) for line in arc_lines(18)]
        + [np.exp(-(spec - streak)**2 / 2 / 1.5**2) for streak in streaks], axis=0
    )
    arc += np.sqrt(arc) * np.random.default_rng(seed=99).normal(size=arc.shape)
    tiltimg = TiltImage(
        arc, detector=DetectorContainer(**tstutils.default_detector()),
        PYP_SPEC='vlt_xshooter_vis'
    )
    tiltimg.set_paths(str(path), 'A', '1', 'DET01')

    builder = wavetilts.BuildWaveTilts(
        tiltimg, slits, load_spectrograph('vlt_xshooter_vis'),
        pypeitpar.WaveTiltsPar(maxdev_lines=maxdev_lines),
        pypeitpar.WavelengthSolutionPar(fwhm=3.5, fwhm_fromlines=False), spat_flexure=None
    )
    slitmask = slits.slit_img(initial=True)
    error = (NSPEC - 1) * builder.run(doqa=False).fit2tiltimg(slitmask) - tilts
    use_tilt = builder.trace_dict['use_tilt']
    assert builder.trace_dict['nuse'] == np.sum(use_tilt), 'Wrong number of used lines'
    return builder.trace_dict['tilts_spec'][0,use_tilt], np.where(slitmask == -1, 0., error)


def test_streak(tmp_path):
    default = pypeitpar.WaveTiltsPar()['maxdev_lines']
    # Image without the streak
    lines, error = build_tilts(tmp_path, [], default)
    assert np.amax(np.absolute(error[:500])) < 0.1, 'The tilts should be accurate'

    # The streak affects the tilts beyond the arc lines if it is used
    _lines, _error = build_tilts(tmp_path, [600.], 100.)
    assert np.isclose(np.amax(_lines), 600., atol=0.5), 'The streak should be traced'
    assert np.amax(np.absolute(_error[:500])) > 1., 'The streak should spoil the tilts'

    _lines, _error = build_tilts(tmp_path, [600.], default)
    assert _lines.size == lines.size and np.allclose(_lines, lines, atol=0.01), \
        'Should use the same lines as without the streak'
    assert np.allclose(_error[:500], error[:500], atol=0.01), \
        'The tilts should be the same as without the streak'

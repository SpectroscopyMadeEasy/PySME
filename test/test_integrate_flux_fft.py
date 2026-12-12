# -*- coding: utf-8 -*-
"""The FFT convolution in integrate_flux must agree with the direct convolution."""
import numpy as np
import pytest
from scipy.ndimage import convolve

import pysme.synthesize as synthesize
from pysme.synthesize import Synthesizer, _convolve_nearest


def _gaussian(sigma, half):
    kernel = np.exp(-0.5 * (np.arange(-half, half + 1) / sigma) ** 2)
    return kernel / kernel.sum()


@pytest.mark.parametrize(
    "kernel",
    [
        _gaussian(94.0, 940),  # vmac = 5 km/s at 0.075 km/s per point, os = 2
        _gaussian(6.0, 60),  # 121 points
        _gaussian(3.0, 32),  # 65 points, just above the threshold
        np.r_[np.linspace(0.0, 1.0, 100), 0.5, np.zeros(99)] / 50.5,  # asymmetric
        _gaussian(2.0, 10),  # short: direct path
        np.ones(100) / 100,  # even length: direct path
    ],
)
def test_convolve_nearest_matches_ndimage(kernel):
    rng = np.random.default_rng(3)
    values = 1 - 0.5 * rng.random(5000)
    reference = convolve(values, kernel, mode="nearest")
    np.testing.assert_allclose(_convolve_nearest(values, kernel), reference, rtol=0, atol=1e-12)


def test_convolve_nearest_kernel_longer_than_data():
    values = np.linspace(1.0, 2.0, 50)
    kernel = _gaussian(60.0, 300)
    np.testing.assert_allclose(
        _convolve_nearest(values, kernel),
        convolve(values, kernel, mode="nearest"),
        rtol=0,
        atol=1e-12,
    )


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_a_bad_point_only_affects_its_neighbourhood(bad):
    values = np.ones(500)
    values[100] = bad
    kernel = _gaussian(15.0, 50)
    result = _convolve_nearest(values, kernel)
    np.testing.assert_array_equal(result, convolve(values, kernel, mode="nearest"))
    assert np.isfinite(result[200:]).all()


def test_fft_path_is_used_for_long_kernels(monkeypatch):
    calls = []
    real = synthesize.fftconvolve
    monkeypatch.setattr(synthesize, "fftconvolve", lambda *a, **k: calls.append(1) or real(*a, **k))
    _convolve_nearest(np.ones(500), _gaussian(20.0, 200))
    assert calls
    calls.clear()
    _convolve_nearest(np.ones(500), _gaussian(2.0, 10))
    assert not calls


@pytest.mark.parametrize("vsini, vmac", [(0.0, 5.0), (0.0, 0.0), (4.0, 3.0), (30.0, 8.0)])
def test_integrate_flux_matches_direct_convolution(monkeypatch, vsini, vmac):
    rng = np.random.default_rng(7)
    mu = np.sqrt((np.arange(12)[::-1] + 0.5) / 12)
    inten = 1 - 0.6 * rng.random((mu.size, 4000))
    deltav = 0.2
    fft = Synthesizer.integrate_flux(mu, inten, deltav, vsini, vmac)
    monkeypatch.setattr(synthesize, "_FFT_CONVOLVE_MIN_KERNEL", 10 ** 9)
    direct = Synthesizer.integrate_flux(mu, inten, deltav, vsini, vmac)
    np.testing.assert_allclose(fft, direct, rtol=0, atol=1e-12)

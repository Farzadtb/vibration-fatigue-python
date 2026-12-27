"""Fatigue damage directly from a stress PSD."""

from math import gamma, sqrt

import numpy as np


def spectral_moments(freq, psd, orders=(0, 1, 2, 4)):
    """Return the moments m_n = integral of f^n G(f) df (trapezoidal rule)."""
    f = np.asarray(freq, dtype=float)
    g = np.asarray(psd, dtype=float)
    moments = []
    for n in orders:
        y = f**n * g
        moments.append(float(np.sum((y[1:] + y[:-1]) * np.diff(f)) / 2))
    return tuple(moments)


def narrow_band_damage_rate(freq, psd, curve):
    """Damage per second when every cycle amplitude is Rayleigh distributed.

    This is conservative for a broad-band signal.
    """
    m0, _, m2, _ = spectral_moments(freq, psd)
    zero_crossings = sqrt(m2 / m0)
    return (
        zero_crossings * sqrt(8 * m0) ** curve.m * gamma(1 + curve.m / 2) / curve.C
    )


def dirlik_damage_rate(freq, psd, curve):
    """Damage per second from Dirlik's rainflow range distribution (1985)."""
    m0, m1, m2, m4 = spectral_moments(freq, psd)
    peaks = sqrt(m4 / m2)
    irregularity = m2 / sqrt(m0 * m4)
    xm = m1 / m0 * sqrt(m2 / m4)

    d1 = 2 * (xm - irregularity**2) / (1 + irregularity**2)
    r = (irregularity - xm - d1**2) / (1 - irregularity - d1 + d1**2)
    d2 = (1 - irregularity - d1 + d1**2) / (1 - r)
    d3 = 1 - d1 - d2
    q = 1.25 * (irregularity - d3 - d2 * r) / d1

    m = curve.m
    # Closed form of the m-th moment of the range distribution.
    range_moment = (2 * sqrt(m0)) ** m * (
        d1 * q**m * gamma(1 + m)
        + sqrt(2) ** m * gamma(1 + m / 2) * (d2 * abs(r) ** m + d3)
    )
    return peaks * range_moment / curve.C

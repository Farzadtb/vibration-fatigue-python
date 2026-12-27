"""Synthetic random signals, so that the project needs no measured data."""

import numpy as np


def time_series_from_psd(freq, psd, duration, fs, seed=None):
    """Return (t, x): a zero-mean Gaussian signal with the given one-sided PSD.

    freq in Hz (increasing), psd in unit^2/Hz, duration in s, fs in Hz.
    The PSD is taken as zero outside the range of freq.
    """
    n = int(round(duration * fs))
    f = np.fft.rfftfreq(n, d=1 / fs)
    g = np.interp(f, freq, psd, left=0.0, right=0.0)
    g[0] = 0.0
    rng = np.random.default_rng(seed)
    # E[|X_k|^2] = G(f_k) * fs * n / 2 for a one-sided PSD G.
    sigma = np.sqrt(g * fs * n / 4)
    spectrum = sigma * (rng.standard_normal(f.size) + 1j * rng.standard_normal(f.size))
    if n % 2 == 0:
        spectrum[-1] = 0.0
    return np.arange(n) / fs, np.fft.irfft(spectrum, n)

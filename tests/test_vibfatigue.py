from math import sqrt

import numpy as np
import pytest

from vibfatigue import (
    Mode,
    SNCurve,
    count_cycles,
    dirlik_damage_rate,
    miner_damage,
    narrow_band_damage_rate,
    spectral_moments,
    stress_psd,
    time_series_from_psd,
)

CURVE = SNCurve.from_point(stress_range=100, cycles=2e6, m=5)


def test_rainflow_matches_astm_e1049_example():
    ranges, counts = count_cycles([-2, 1, -3, 5, -1, 3, -4, 4, -2])
    table = {r: counts[ranges == r].sum() for r in np.unique(ranges)}
    assert table == {3: 0.5, 4: 1.5, 6: 0.5, 8: 1.0, 9: 0.5}


def test_rainflow_of_constant_and_empty_signal():
    assert count_cycles([])[0].size == 0
    assert count_cycles([2, 2, 2])[0].size == 0


def test_sine_damage_matches_hand_calculation():
    t = np.arange(0, 100, 1 / 1000)
    ranges, counts = count_cycles(50 * np.sin(2 * np.pi * 5 * t))
    # 500 cycles with a 100 MPa range, on a curve with N = 2e6 at 100 MPa.
    assert miner_damage(ranges, counts, CURVE) == pytest.approx(500 / 2e6, rel=0.01)


def test_synthetic_signal_has_the_requested_rms():
    freq = np.array([10.0, 100.0])
    _, x = time_series_from_psd(freq, [2.0, 2.0], duration=200, fs=512, seed=1)
    assert x.std() == pytest.approx(sqrt(180), rel=0.02)


def test_sdof_response_matches_closed_form():
    # White noise a on a single mode: var(displacement) = pi/2 * G * fn / (2 zeta wn^4).
    freq = np.arange(0.01, 2000, 0.01)
    mode = Mode(frequency=50, damping=0.05, stress_factor=1.0)
    m0 = spectral_moments(freq, stress_psd(freq, np.ones_like(freq), [mode]))[0]
    wn = 2 * np.pi * 50
    assert m0 == pytest.approx(np.pi / 2 * 50 / (2 * 0.05) / wn**4, rel=0.01)


def test_dirlik_range_distribution_integrates_to_one():
    freq = np.linspace(10, 200, 5000)
    psd = np.ones_like(freq)
    flat = SNCurve(C=1.0, m=0)  # with m = 0 the damage rate is the peak rate
    _, _, m2, m4 = spectral_moments(freq, psd)
    assert dirlik_damage_rate(freq, psd, flat) == pytest.approx(sqrt(m4 / m2))


@pytest.mark.parametrize("band", [(48, 52), (10, 200)])
def test_dirlik_agrees_with_rainflow(band):
    freq = np.linspace(*band, 2000)
    psd = np.full_like(freq, 400 / (band[1] - band[0]))
    rates = []
    for seed in range(4):
        _, x = time_series_from_psd(freq, psd, duration=300, fs=2048, seed=seed)
        rates.append(miner_damage(*count_cycles(x), CURVE) / 300)
    assert dirlik_damage_rate(freq, psd, CURVE) == pytest.approx(
        np.mean(rates), rel=0.15
    )


def test_narrow_band_is_conservative_for_broad_band_signal():
    freq = np.linspace(10, 200, 2000)
    psd = np.ones_like(freq)
    assert narrow_band_damage_rate(freq, psd, CURVE) > dirlik_damage_rate(
        freq, psd, CURVE
    )

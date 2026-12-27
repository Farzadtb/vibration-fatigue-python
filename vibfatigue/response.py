"""Stress response of a linear structure to base acceleration."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Mode:
    """One vibration mode.

    stress_factor is the stress per unit modal displacement (MPa/m). In a real
    project it comes from a finite element model.
    """

    frequency: float  # Hz
    damping: float  # fraction of critical damping
    stress_factor: float  # MPa/m


def stress_psd(freq, base_acceleration_psd, modes):
    """Stress PSD (MPa^2/Hz) for a base acceleration PSD in (m/s^2)^2/Hz."""
    omega = 2 * np.pi * np.asarray(freq, dtype=float)
    transfer = np.zeros(omega.shape, dtype=complex)
    for mode in modes:
        wn = 2 * np.pi * mode.frequency
        transfer += mode.stress_factor / (
            wn**2 - omega**2 + 2j * mode.damping * wn * omega
        )
    return np.abs(transfer) ** 2 * np.asarray(base_acceleration_psd, dtype=float)

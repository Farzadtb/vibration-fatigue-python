"""S-N curve and linear damage accumulation."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class SNCurve:
    """Basquin curve N = C / S^m, with S as the stress range in MPa.

    There is no fatigue limit and no mean stress correction.
    """

    C: float
    m: float

    @classmethod
    def from_point(cls, stress_range, cycles, m):
        """Build the curve from one known point and the slope m."""
        return cls(C=cycles * stress_range**m, m=m)

    def cycles_to_failure(self, stress_range):
        return self.C / np.asarray(stress_range, dtype=float) ** self.m


def miner_damage(ranges, counts, curve):
    """Palmgren-Miner damage sum. Failure is expected at 1."""
    ranges = np.asarray(ranges, dtype=float)
    return float(np.sum(np.asarray(counts) * ranges**curve.m) / curve.C)

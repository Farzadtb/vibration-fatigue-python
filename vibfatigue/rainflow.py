"""Rainflow cycle counting after ASTM E1049-85, section 5.4.4."""

import numpy as np


def reversals(signal):
    """Return the peaks and valleys of a signal, including both end points."""
    x = np.asarray(signal, dtype=float)
    if x.size == 0:
        return x
    x = x[np.concatenate(([True], np.diff(x) != 0))]
    if x.size < 3:
        return x
    slope = np.sign(np.diff(x))
    turning = np.flatnonzero(slope[1:] != slope[:-1]) + 1
    return x[np.concatenate(([0], turning, [x.size - 1]))]


def count_cycles(signal):
    """Return (ranges, counts). Each count is 1.0 (full) or 0.5 (half cycle)."""
    ranges, counts, stack = [], [], []
    for point in reversals(signal).tolist():
        stack.append(point)
        while len(stack) >= 3:
            latest = abs(stack[-1] - stack[-2])
            previous = abs(stack[-2] - stack[-3])
            if latest < previous:
                break
            ranges.append(previous)
            if len(stack) == 3:
                # The range contains the starting point: half a cycle.
                counts.append(0.5)
                stack.pop(0)
            else:
                counts.append(1.0)
                last = stack.pop()
                del stack[-2:]
                stack.append(last)
    for a, b in zip(stack, stack[1:]):
        ranges.append(abs(b - a))
        counts.append(0.5)
    return np.array(ranges), np.array(counts)

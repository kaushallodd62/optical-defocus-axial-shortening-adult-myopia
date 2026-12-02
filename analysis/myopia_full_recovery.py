"""Fit all six reported mean readings around removal of myopic defocus.

Delshad et al. (2020), DOI 10.1038/s41598-020-65151-5, Figure 2, and
Delshad thesis, DOI 10.5204/thesis.eprints.116542, Figure 2.3.
Time zero is the final reading with the lens still in place. Values are
shortening relative to the same session's baseline, in micrometers.
Unweighted errors summarize group means from the same 26 participants.
"""

from itertools import product
from math import exp, inf, isclose, sqrt
from statistics import mean


TIMES = (0, 2, 5, 10, 15, 20)
# Rounded values from the text at 0, ~2 and 20 minutes, and approximate
# digitized thesis-figure means at 5, 10 and 15 minutes.
SHORTENING = (8.0, 5.0, 6.2, 6.4, 6.3, 4.0)
# Figure 2.3 shows the no-defocus session separately. These means are
# graph readings to approximately the nearest micrometer.
CONTROL = (2.0, 2.0, 2.0, 0.0, 1.0, 1.0)
SCENARIOS = (("Lasting offset", inf), ("2 hours", 120), ("16 hours", 960),
             ("3 days", 4320), ("7 days", 10080))
FAST_TIMES = (0.0,) + tuple(0.02 * 3000 ** (index / 1200) for index in range(1201))


def remaining(minutes, time_constant):
    if time_constant == 0:
        return float(minutes == 0)
    return exp(-minutes / time_constant)


def fit_slow_time(slow_time, observed):
    """Profile the fast time with nonnegative amplitudes at each grid point."""
    slow = tuple(remaining(t, slow_time) for t in TIMES)
    slow_norm = sum(value ** 2 for value in slow)
    slow_observed = sum(value * reading for value, reading in zip(slow, observed))
    best = (inf, 0, 0, 0)
    for fast_time in FAST_TIMES:
        fast = tuple(remaining(t, fast_time) for t in TIMES)
        fast_norm = sum(value ** 2 for value in fast)
        fast_observed = sum(value * reading for value, reading in zip(fast, observed))
        cross = sum(f * s for f, s in zip(fast, slow))
        determinant = fast_norm * slow_norm - cross ** 2
        fast_amp = (slow_norm * fast_observed - cross * slow_observed) / determinant
        slow_amp = (fast_norm * slow_observed - cross * fast_observed) / determinant
        amplitudes = [(fast_observed / fast_norm, 0), (0, slow_observed / slow_norm)]
        if fast_amp >= 0 and slow_amp >= 0:
            amplitudes.append((fast_amp, slow_amp))
        for fast_amp, slow_amp in amplitudes:
            sse = sum((f * fast_amp + s * slow_amp - reading) ** 2
                      for f, s, reading in zip(fast, slow, observed))
            if sse < best[0] - 1e-12:
                best = (sse, fast_time, fast_amp, slow_amp)
    return best


def monotone_error_floor(values):
    """Least-squares error of the closest nonincreasing series."""
    blocks = []
    for value in values:
        blocks.append([value])
        while len(blocks) > 1 and mean(blocks[-2]) < mean(blocks[-1]):
            latest = blocks.pop()
            blocks[-1].extend(latest)
    return sqrt(mean((value - mean(block)) ** 2 for block in blocks for value in block))


def main():
    print("Myopic defocus recovery. All six within-session means (µm):", SHORTENING)
    floor = monotone_error_floor(SHORTENING)
    print(f"Best possible nonincreasing fit RMSE: {floor:.3f} µm")

    followup = (20, 120, 1440, 4320)
    print("\nShortening predicted (µm). Readings stop at minute 20.")
    print("Slow assumption | Fit RMSE | Fast constant (min) | 20 min | 2 h | 24 h | 72 h")
    fits = []
    for label, slow_time in SCENARIOS:
        sse, fast_time, fast_amp, slow_amp = fit_slow_time(slow_time, SHORTENING)
        rmse = sqrt(sse / len(TIMES))
        assert rmse >= floor
        predictions = tuple(fast_amp * remaining(t, fast_time) + slow_amp * remaining(t, slow_time)
                            for t in followup)
        fits.append(predictions)
        print(f"{label:15} | {rmse:.3f} | {fast_time:19.3f} | "
              + " | ".join(f"{prediction:.3f}" for prediction in predictions))
    assert isclose(remaining(1, inf), 1)
    assert remaining(1, 0) == 0 and remaining(0, 0) == 1

    print("\nOptical reading: adjusted error half-width must be below these gaps/2 (µm)")
    print("Comparison with lasting offset | 2 h | 24 h | 72 h")
    for label, predictions in zip(("2 hours", "16 hours", "3 days", "7 days"), fits[1:]):
        budgets = [abs(a - b) / 2 for a, b in zip(fits[0][1:], predictions[1:])]
        print(f"{label:30} | " + " | ".join(f"{value:.3f}" for value in budgets))

    print("\nDirect wall reading if the lasting offset is entirely at the wall (µm)")
    print("Seven-day reversible comparison | Gap at 24 h | Gap at 72 h")
    for fraction in (0.0, 0.5, 1.0):
        gaps = [abs(a - fraction * b) for a, b in zip(fits[0][2:], fits[-1][2:])]
        print(f"Reversible motion at wall {fraction:>4.0%} | {gaps[0]:.3f} | {gaps[1]:.3f}")

    adjusted = tuple(value - control for value, control in zip(SHORTENING, CONTROL))
    print("\nSensitivity: subtract the separately plotted clear condition.")
    print("Approximate adjusted means (µm):", tuple(round(value, 1) for value in adjusted))
    for label, slow_time in SCENARIOS:
        sse, _, _, _ = fit_slow_time(slow_time, adjusted)
        print(f"{label:15}: RMSE {sqrt(sse / len(TIMES)):.3f} µm")

    # Text values at 0, 2 and 20 minutes are integers, so each may be off by up to 0.5 µm.
    print("\nRounding sensitivity: shift each text-rounded mean by ±0.5 µm (8 corner cases).")
    rounded = (0, 1, 5)
    wins = {label: 0 for label, _ in SCENARIOS}
    ranges = {label: [inf, -inf] for label, _ in SCENARIOS}
    for signs in product((-0.5, 0.5), repeat=len(rounded)):
        series = list(SHORTENING)
        for index, shift in zip(rounded, signs):
            series[index] += shift
        errors = {label: sqrt(fit_slow_time(slow_time, series)[0] / len(TIMES))
                  for label, slow_time in SCENARIOS}
        wins[min(errors, key=errors.get)] += 1
        for label, error in errors.items():
            ranges[label] = [min(ranges[label][0], error), max(ranges[label][1], error)]
    print("Scenario        | RMSE range (µm) | Corner cases where it fits best")
    for label, _ in SCENARIOS:
        low, high = ranges[label]
        print(f"{label:15} | {low:.3f}–{high:.3f}   | {wins[label]}")
    print("Reversible time constants are sensitivity assumptions. Error gaps are illustrative,")
    print("with no statistical preference or measurement-precision estimate implied.")


if __name__ == "__main__":
    main()

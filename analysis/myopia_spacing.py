"""Test continuous-to-interrupted transfer for myopic defocus.

Continuous and interrupted means come from Delshad thesis Figure 4.2,
https://doi.org/10.5204/thesis.eprints.116542. The trial is
https://doi.org/10.1111/opo.12833. The 63% retention assumption comes
from a separate protocol, https://doi.org/10.1038/s41598-020-65151-5.
"""

import argparse
import csv
import math

from myopia_break_response import predict_blocks, rmse


CLEAR_MINUTES = 2
BLUR_MINUTES = 15
CUMULATIVE_BLUR = (15, 30, 45, 60)
BREAK_TIMES = (17, 34, 51, 68)
RETAINED_AT_TWO_MINUTES = 0.63


def load_series(path):
    with open(path, newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    continuous = [row for row in rows if row["schedule"] == "continuous"]
    interrupted = [row for row in rows if row["schedule"] == "2_min_break"]
    if (
        len(rows) != len(continuous) + len(interrupted)
        or tuple(float(row["elapsed_min"]) for row in continuous) != (2.3, *CUMULATIVE_BLUR)
        or tuple(float(row["defocus_min"]) for row in continuous) != (2.3, *CUMULATIVE_BLUR)
        or tuple(float(row["elapsed_min"]) for row in interrupted) != BREAK_TIMES
        or tuple(float(row["defocus_min"]) for row in interrupted) != CUMULATIVE_BLUR
    ):
        raise ValueError("Unexpected myopic-defocus schedules")
    return continuous, interrupted


def rise(time, time_constant):
    return -math.expm1(-time / time_constant)


def fit_continuous(times, measured):
    """Profile a first-order response, solving for the target at each rate."""
    best_error = math.inf
    for index in range(1201):
        time_constant = 0.5 * 600 ** (index / 1200)
        fractions = [rise(time, time_constant) for time in times]
        target = (sum(change * fraction for change, fraction in zip(measured, fractions))
                  / sum(fraction ** 2 for fraction in fractions))
        target = min(0.0, target)
        error = rmse(measured, [target * fraction for fraction in fractions])
        if error < best_error:
            best_error, best_target, best_time = error, target, time_constant
    return best_target, best_time, best_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurements", help="CSV of digitized myopic-defocus means")
    continuous, interrupted = load_series(parser.parse_args().measurements)
    measured = [float(row["axial_change_um"]) for row in interrupted]
    continuous_values = [float(row["axial_change_um"]) for row in continuous]
    times = [float(row["elapsed_min"]) for row in continuous]
    target, time_constant, train_error = fit_continuous(times, continuous_values)

    def predict(retention):
        return predict_blocks(target, time_constant, CLEAR_MINUTES, BLUR_MINUTES, len(BREAK_TIMES),
                              retained_at_two=retention)

    dose_only = [target * rise(time, time_constant) for time in CUMULATIVE_BLUR]
    partial = predict(RETAINED_AT_TWO_MINUTES)
    reset = predict(0.0)
    assert all(math.isclose(a, b) for a, b in zip(dose_only, predict(1.0)))
    assert all(a <= b <= c for a, b, c in zip(dose_only, partial, reset))

    print(f"Continuous fit: target {target:+.2f} µm, time constant {time_constant:.2f} min, "
          f"RMSE {train_error:.2f} µm")
    print("\nNet blur | Elapsed | Observed ± SEM | Dose-only | Partial reset | Full reset")
    for blur, elapsed, row, a, b, c in zip(CUMULATIVE_BLUR, BREAK_TIMES, interrupted,
                                           dose_only, partial, reset):
        print(f"{blur:>8} | {elapsed:>7} | "
              f"{float(row['axial_change_um']):+5.2f} ± {float(row['sem_um']):.2f}   | "
              f"{a:+8.2f} | {b:+13.2f} | {c:+10.2f}")

    print("\nInterrupted schedule RMSE (µm; smaller is better)")
    for label, prediction in (("No change", [0.0] * len(measured)), ("Dose-only", dose_only),
                              ("Partial reset", partial), ("Full reset", reset)):
        print(f"  {label:14} all {rmse(measured, prediction):.2f}; after first break "
              f"{rmse(measured[1:], prediction[1:]):.2f}")
    endpoint_contrast = measured[-1] - continuous_values[-1]
    print(f"Observed end-of-exposure contrast, interrupted minus continuous: {endpoint_contrast:+.2f} µm")
    print("Descriptive errors for repeated group means. No interrupted values were used in fitting.")


if __name__ == "__main__":
    main()

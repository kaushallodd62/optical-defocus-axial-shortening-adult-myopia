"""Test whether a transient response can explain the clear-break experiment.

Run with the same publisher workbook as myopia_defocus_benchmark.py.
Uses group-level outcomes from the recovery paper and the clear-break
experiment. The thesis provides the full schedule and myopic outcomes.
"""

import argparse
import math

from myopia_defocus_benchmark import check, fit_continuous, load_axial_changes


# Fractions remaining after ~2 and 20 minutes of clear vision, in Results
# of Delshad et al. (2020), https://doi.org/10.1038/s41598-020-65151-5.
RECOVERY = {"Behind retina": (0.37, 0.09), "In front of retina": (0.63, 0.50)}

# Continuous mean, then (clear minutes, blur minutes, interrupted mean, SD).
# Hyperopic outcomes are from https://doi.org/10.1111/opo.12833. Schedules
# and myopic outcomes are from https://doi.org/10.5204/thesis.eprints.116542,
# Chapter 4, Table 4.1 and Results. Sixty net minutes of blur were delivered
# over 68 elapsed minutes, and the last measurement was taken during blur.
CLEAR_BREAK_OUTCOMES = {
    "Behind retina": (9.0, [(2.0, 15.0, 2.0, 10.0), (1.0, 7.5, 6.0, 8.0)]),
    "In front of retina": (-5.0, [(2.0, 15.0, -2.0, 7.0)]),
}


def interrupted_prediction(clear_minutes, blur_minutes, elapsed, target, rise_time, retained_at_two):
    """Alternate clear and blur, starting with a break, and return the endpoint."""
    response = 0.0
    while elapsed > 0:
        clear = min(clear_minutes, elapsed)
        response *= retained_at_two ** (clear / 2)
        elapsed -= clear
        blur = min(blur_minutes, elapsed)
        response = target + (response - target) * math.exp(-blur / rise_time)
        elapsed -= blur
    return response


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", help="Unmodified Delshad et al. supplement XLSX")
    args = parser.parse_args()
    data = load_axial_changes(args.workbook)
    check(data)

    print("Fraction of the change still present after 20 minutes of clear viewing")
    for direction, (after_two, after_twenty) in RECOVERY.items():
        print(f"  {direction}: observed {after_twenty:.0%}; constant decay fitted at 2 min {after_two**10:.1%}")

    # Transfer the rise time from the continuous-blur workbook. Normalize
    # amplitude to the clear-break study's continuous outcome, without using
    # its interrupted outcomes for calibration.
    _, rise_times = fit_continuous(data.mean(axis=0)[:2])
    print("\nEndpoint change after 68 elapsed minutes (micrometers)")
    print("  Direction | break / blur | observed mean ± SD | prediction | complete reset")
    for rise_time, (direction, (continuous, interrupted)) in zip(rise_times, CLEAR_BREAK_OUTCOMES.items()):
        target = continuous / -math.expm1(-60 / rise_time)
        retained_at_two = RECOVERY[direction][0]
        for clear, blur, observed, standard_deviation in interrupted:
            elapsed = 60 + 60 / blur * clear
            predicted = interrupted_prediction(clear, blur, elapsed, target, rise_time, retained_at_two)
            reset = interrupted_prediction(clear, blur, elapsed, target, rise_time, 0.0)
            assert elapsed == 68 and abs(reset) <= abs(predicted) <= abs(target)
            print(f"  {direction} | {clear:g} / {blur:g} min | "
                  f"{observed:+.0f} ± {standard_deviation:.0f} | {predicted:+.2f} | {reset:+.2f}")


if __name__ == "__main__":
    main()

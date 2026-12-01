"""Check a fixed inner-wall prediction against published group means.

Under a fixed inner wall, a one-micrometer increase in choroid thickness
predicts a one-micrometer decrease in cornea-to-retina axial length.
The readings do not independently locate the sclera.
"""

import csv
from math import isfinite, sqrt
from pathlib import Path
from statistics import mean


RECOVERY_DATA = (
    Path(__file__).resolve().parents[1]
    / "data/derived/chakraborty_2012_recovery_means.csv"
)
MEASURES = ("axial_length", "subfoveal_choroidal_thickness")
HOURS = (9, 12, 15, 18, 21)

# Li et al. (2026), doi:10.3389/fnins.2026.1783536. Values are changes
# in the defocused eye minus changes in the fellow eye. Use the abstract's
# ChT estimates, which agree with the signs and t statistics in the paper.
LI_ESTIMATES = (
    ("Neutral density", -8.20, 3.01, -0.73, 1.78),
    ("Longpass", -1.11, 4.27, -4.56, 1.73),
)


def load_recovery(path):
    measurements = {}
    with path.open(newline="") as file:
        for row in csv.DictReader(file):
            day, session = int(row["day"]), int(row["session"])
            if day not in (1, 3):
                continue
            key = (day, row["eye"], session, row["measure"])
            value = float(row["mean_um"])
            error = float(row["mean_digitization_error_um"])
            if key in measurements or not isfinite(value) or not isfinite(error) or error < 0:
                raise ValueError(f"Invalid or duplicate recovery reading {key}")
            measurements[key] = value, error
    expected = {
        (day, eye, session, measure)
        for day in (1, 3)
        for eye in ("right", "left")
        for session in range(1, 6)
        for measure in MEASURES
    }
    if measurements.keys() != expected:
        raise ValueError("Expected both measures in both eyes at each baseline and recovery visit")
    return measurements


def recovery_changes(measurements, eye):
    changes = {}
    for session in range(1, 6):
        for measure in MEASURES:
            baseline, baseline_error = measurements[1, eye, session, measure]
            recovery, recovery_error = measurements[3, eye, session, measure]
            changes[session, measure] = recovery - baseline, recovery_error + baseline_error
    return changes


def rms(values):
    return sqrt(mean(value ** 2 for value in values))


def report_recovery(label, changes):
    print(f"\n{label}")
    print("Clock | Observed length change | Choroid change | Predicted length change | Residual")
    observed, residuals, length_error, residual_error = [], [], [], []
    for session, hour in enumerate(HOURS, 1):
        axial, axial_error = changes[session, MEASURES[0]]
        choroid, choroid_error = changes[session, MEASURES[1]]
        residual = axial + choroid
        observed.append(axial)
        residuals.append(residual)
        length_error.append(axial_error)
        residual_error.append(axial_error + choroid_error)
        print(f"{hour:02}:00 | {axial:+.2f} | {choroid:+.2f} | {-choroid:+.2f} | {residual:+.2f}")
    print(f"RMSE from same-time baseline alone: {rms(observed):.2f} µm")
    print(f"RMSE with choroid: {rms(residuals):.2f} µm")
    print(
        "Digitization-only bounds on changes in those RMSEs: "
        f"±{rms(length_error):.2f} and ±{rms(residual_error):.2f} µm"
    )


def main():
    measurements = load_recovery(RECOVERY_DATA)
    right = recovery_changes(measurements, "right")
    left = recovery_changes(measurements, "left")
    adjusted = {
        key: (value - left[key][0], error + left[key][1])
        for key, (value, error) in right.items()
    }
    print("Chakraborty et al. 2012. Recovery minus baseline, matched by scheduled visit.")
    print("All values in µm. Positive is longer or thicker.")
    report_recovery("Previously defocused right eye", right)
    report_recovery("Right eye minus fellow eye sensitivity check", adjusted)
    print("Group means from repeated visits. No paired sampling uncertainty is recovered.")

    print("\nLi et al. 2026. After 60 minutes of defocus, differences between eyes.")
    print("Filter | Observed length change | Choroid change | Predicted length change | Model residual | Baseline residual")
    for label, axial, axial_se, choroid, choroid_se in LI_ESTIMATES:
        print(
            f"{label} | {axial:+.2f} | {choroid:+.2f} | {-choroid:+.2f} "
            f"| {axial + choroid:+.2f} | {axial:+.2f}"
        )
        print(
            f"  Residual SE sensitivity (unknown covariance): "
            f"{abs(axial_se - choroid_se):.2f} to {axial_se + choroid_se:.2f} µm"
        )
    print("Length and choroid means have different sample sizes (22 and 21).")


if __name__ == "__main__":
    main()

"""Test an anatomical estimate of chick outer ocular length on held-out protocols."""

import argparse
import csv
import math
from pathlib import Path
from statistics import fmean


def relative_change(row, structure):
    return int(row[f"{structure}_treated_um"]) - int(row[f"{structure}_fellow_um"])


def rmse(observed, predicted):
    squared_errors = [(actual - estimate) ** 2 for actual, estimate in zip(observed, predicted)]
    return math.sqrt(fmean(squared_errors))


def recovery_benchmark(path, gain):
    with path.open(newline="") as source:
        rows = list(csv.DictReader(source))

    recovery = {}
    for endpoint in rows:
        if endpoint["days"] == "0":
            continue
        group = endpoint["group"]
        eye = endpoint["eye"]
        removal = next(row for row in rows if (row["group"], row["eye"], row["days"]) == (group, eye, "0"))
        recovery.setdefault(group, {})[eye] = {
            structure: int(endpoint[f"{structure}_um"]) - int(removal[f"{structure}_um"])
            for structure in ("outer", "vitreous", "choroid", "anterior", "lens")
        }

    assert len(recovery) == 4 and all(set(eyes) == {"treated", "fellow", "relative"} for eyes in recovery.values())
    relative = [eyes["relative"] for eyes in recovery.values()]
    observed = [changes["outer"] for changes in relative]
    vitreous = [changes["vitreous"] for changes in relative]
    geometric = [changes["vitreous"] + changes["choroid"] for changes in relative]
    augmented = [value + changes["anterior"] + changes["lens"] for value, changes in zip(geometric, relative)]
    print("\nLens removal to recovery, relative outer-length change RMSE (µm)")
    for label, predictions in [
        ("Zero relative change", [0] * len(observed)),
        ("Vitreous change alone", vitreous),
        ("Vitreous plus choroid", geometric),
        ("Vitreous plus choroid, original calibration", [gain * value for value in geometric]),
        ("Vitreous plus choroid, anterior chamber and lens", augmented),
    ]:
        print(f"  {label}: {rmse(observed, predictions):.1f}")

    print("\nGroup | Treated absolute | Fellow absolute | Observed relative | Geometric relative")
    for (group, eyes), target, estimate in zip(recovery.items(), observed, geometric):
        print(f"{group:>8} | {eyes['treated']['outer']:>16} | {eyes['fellow']['outer']:>15} | "
              f"{target:>17} | {estimate:>18}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("means", type=Path, help="Zhu and Wallman (2009), Table 1 group means")
    parser.add_argument("--recovery", type=Path, help="Zhu and McFadden (2020), Table 2 group means")
    args = parser.parse_args()
    with args.means.open(newline="") as source:
        rows = list(csv.DictReader(source))

    # Groups 8 and 13 are shared controls in the paper's plots. Keep them in experiment 1 only.
    assert {int(row["group"]) for row in rows} == set(range(1, 26)) and len(rows) == 25
    training = [row for row in rows if row["experiment"] == "1"]
    held_out = [row for row in rows if row["experiment"] == "2"]
    assert {int(row["group"]) for row in training} == set(range(1, 14))
    assert {int(row["group"]) for row in held_out} == set(range(14, 26))

    training_sum = [relative_change(row, "vitreous") + relative_change(row, "choroid") for row in training]
    training_outer = [relative_change(row, "outer") for row in training]
    gain = sum(inner * outer for inner, outer in zip(training_sum, training_outer))
    gain /= sum(inner ** 2 for inner in training_sum)

    vitreous = [relative_change(row, "vitreous") for row in held_out]
    choroid = [relative_change(row, "choroid") for row in held_out]
    geometric = [v + c for v, c in zip(vitreous, choroid)]
    observed = [relative_change(row, "outer") for row in held_out]

    print(f"Fitted gain from experiment 1 ({len(training)} groups): {gain:.4f}")
    print(f"Experiment 2 ({len(held_out)} groups), relative outer-length change RMSE (µm)")
    for label, predictions in [
        ("Zero relative change", [0] * len(observed)),
        ("Vitreous change alone", vitreous),
        ("Vitreous plus choroid", geometric),
        ("Calibrated vitreous plus choroid", [gain * value for value in geometric]),
    ]:
        print(f"  {label}: {rmse(observed, predictions):.1f}")

    print("\nGroup | Treated absolute | Fellow absolute | Observed relative | Geometric relative")
    for row, target, estimate in zip(held_out, observed, geometric):
        print(f"{row['group']:>5} | {row['outer_treated_um']:>16} | {row['outer_fellow_um']:>15} | "
              f"{target:>17} | {estimate:>18}")
    print("The ultrasound target shares components with the predictors. These are group means during lens wear.")
    if args.recovery:
        recovery_benchmark(args.recovery, gain)


if __name__ == "__main__":
    main()

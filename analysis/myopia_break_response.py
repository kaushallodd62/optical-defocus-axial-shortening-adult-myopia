"""Compare fixed and reduced responses to blur after clear-viewing breaks.

Run with data/derived/clear_break_hyperopic_means.csv as the argument. The
series are approximate group means digitized from Figure 4.2 of Delshad's
thesis, https://doi.org/10.5204/thesis.eprints.116542. The two protocols
belong to the same study. There are no observations inside a clear break.
"""

import argparse
import csv
import math
from collections import defaultdict
from statistics import mean


# Fraction retained after approximately two minutes of clear vision, from
# the separate recovery protocol in https://doi.org/10.1038/s41598-020-65151-5.
RETENTION_AT_TWO_MINUTES = 0.37


def load_means(path):
    series = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            series[row["schedule"]].append((float(row["elapsed_min"]), float(row["axial_change_um"])))
    expected_times = {
        "continuous": [2.1, 15, 30, 45, 60],
        "2_min_break": [17, 34, 51, 68],
        "1_min_break": [8.5, 17, 25.5, 34, 42.5, 51, 59.5, 68],
    }
    actual_times = {key: [time for time, _ in values] for key, values in series.items()}
    if actual_times != expected_times:
        raise ValueError("Unexpected protocol times in Figure 4.2 data")
    return series


def predict_blocks(target, rise_time, clear, blur, blocks, response_after_two_min=1.0,
                   *, retained_at_two=RETENTION_AT_TWO_MINUTES):
    rise = -math.expm1(-blur / rise_time)
    retention = retained_at_two ** (clear / 2)
    # For transfer only, assume a constant proportional effect per minute of
    # clear vision. No data from the one-minute schedule set this parameter.
    reduced_target = target * response_after_two_min ** (clear / 2)
    values = [rise * target]
    for _ in range(1, blocks):
        values.append(rise * reduced_target + (1 - rise) * retention * values[-1])
    return values


def rmse(observations, predictions):
    return math.sqrt(mean((observed - predicted) ** 2
                          for observed, predicted in zip(observations, predictions)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurements", help="CSV of digitized Figure 4.2 means")
    series = load_means(parser.parse_args().measurements)
    continuous = series["continuous"]
    initial_time, initial_change = continuous[0]
    plateau = mean(value for _, value in continuous[1:])
    rise_time = -initial_time / math.log1p(-initial_change / plateau)

    long_break = [value for _, value in series["2_min_break"]]
    short_break = [value for _, value in series["1_min_break"]]
    first_block, second_block = long_break[:2]
    rise = -math.expm1(-15 / rise_time)
    break_target = first_block / rise
    carryover = (1 - rise) * RETENTION_AT_TWO_MINUTES * first_block
    response_after_two_min = (second_block - carryover) / first_block
    # Fit a fixed response to the same two endpoints used by the flexible model.
    fixed_unit_response = predict_blocks(1.0, rise_time, 2, 15, 2)
    fixed_target = (sum(value * observed for value, observed in zip(fixed_unit_response, long_break[:2]))
                    / sum(value**2 for value in fixed_unit_response))

    print(f"Continuous-blur plateau: {plateau:.2f} µm; rise time constant: {rise_time:.2f} min")
    print(f"2-min-break first endpoint: {first_block:+.2f} µm; lowest later mean: {min(long_break[1:]):+.2f} µm")
    print(f"Fitted response after a 2-min break: {response_after_two_min:.0%} of the first block's target")
    print("Held-back group-mean RMSE (µm)               2-min schedule  1-min schedule")

    candidates = [
        ("Reset only, continuous calibration", plateau, 1.0),
        ("Reset only, first-block calibration", break_target, 1.0),
        ("Reset only, first two blocks", fixed_target, 1.0),
        ("Reduced response after each break", break_target, response_after_two_min),
    ]
    for name, target, response in candidates:
        long_prediction = predict_blocks(target, rise_time, 2, 15, len(long_break), response)
        short_prediction = predict_blocks(target, rise_time, 1, 7.5, len(short_break), response)
        if response == response_after_two_min:
            assert all(math.isclose(predicted, observed)
                       for predicted, observed in zip(long_prediction[:2], long_break[:2]))
        print(f"  {name:42} {rmse(long_break[2:], long_prediction[2:]):14.2f}"
              f" {rmse(short_break, short_prediction):15.2f}")
    print("2-min test: last two endpoints. 1-min test: all eight endpoints.")
    print("Descriptive comparison of group averages; paired participant data would be needed for inference.")


if __name__ == "__main__":
    main()

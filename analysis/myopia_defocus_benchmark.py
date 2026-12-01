"""Compare short-term defocus models against published adult measurements.

Requires Python 3, NumPy and openpyxl. Run with the publisher's XLSX as
the first argument. The workbook is Supporting Information S1 from
Delshad et al. (2020), https://doi.org/10.1371/journal.pone.0243076.s001.

Only the continuous protocols are used to fit the models. The alternating
protocols were run in the same participants and test new input sequences.
The models predict a change in optical biometry, in micrometers. They do
not represent the sclera or test lasting changes in eye length.
"""

import argparse

import numpy as np
from openpyxl import load_workbook


# 0 denotes focus behind the retina; 1 denotes focus in front of the retina.
# Each entry represents 15 minutes under one direction of defocus.
PROTOCOLS = np.array([
    [0, 0, 0, 0],
    [1, 1, 1, 1],
    [0, 0, 1, 1],
    [1, 1, 0, 0],
    [0, 1, 0, 1],
    [1, 0, 1, 0],
])
MINUTES = np.array([15, 30, 45, 60])
AFTER_SWITCH = np.cumsum(PROTOCOLS[2:] != PROTOCOLS[2:, :1], axis=1) > 0
TIME_CONSTANTS = np.geomspace(0.5, 300, 601)
STEP_RESPONSE = 1 - np.exp(-MINUTES / TIME_CONSTANTS[:, None])
STEP_NORM = np.einsum("ij,ij->i", STEP_RESPONSE, STEP_RESPONSE)
MODEL_NAMES = ("Signed exposure", "One reversible response", "Two reversible responses")


def load_axial_changes(path):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = list(book["OCULAR BIOMETRY DATA"].iter_rows(max_col=31, values_only=True))
    finally:
        book.close()
    expected = ["BASELINE", "15MIN", "30MIN", "45MIN", "60MIN"] * len(PROTOCOLS)
    if list(rows[2][1:]) != expected:
        raise ValueError("Unexpected layout for axial-length measurements")
    headers = [rows[1][1 + 5 * i] for i in range(len(PROTOCOLS))]
    expected_headers = [
        "CONTINUOUS HYPEROPIC DEFOCUS", "CONTINUOUS MYOPIC DEFOCUS",
        "30 MIN ALT HYPEROPIC THEN MYOPIC DEFOCUS", "30 MIN ALT MYOPIC THEN HYPEROPIC DEFOCUS",
        "15 MIN ALT HYPEROPIC THEN MYOPIC DEFOCUS", "15 MIN ALT MYOPIC THEN HYPEROPIC DEFOCUS",
    ]
    if headers != expected_headers:
        raise ValueError("Unexpected protocol order")
    participants = [row for row in rows[3:] if row[0] is not None]
    if len(participants) != 16 or len({row[0] for row in participants}) != 16:
        raise ValueError("Expected 16 distinct participants")
    data = np.array([row[1:] for row in participants], dtype=float).reshape(16, 6, 5)
    if not np.isfinite(data).all():
        raise ValueError("Missing axial-length measurement")
    return 1000 * (data[:, :, 1:] - data[:, :, :1])


def fit_continuous(continuous):
    """Estimate the steady target and time constant for each blur direction."""
    projections = STEP_RESPONSE @ continuous.T
    best = np.argmax(projections**2 / STEP_NORM[:, None], axis=0)
    targets = projections[best, np.arange(2)] / STEP_NORM[best]
    return targets, TIME_CONSTANTS[best]


def predict(continuous, protocols):
    """Fit the steady-exposure data and predict every 15-minute interval."""
    rates = continuous @ MINUTES / (MINUTES @ MINUTES)
    exposure = np.cumsum(15 * rates[protocols], axis=1)
    targets, time_constants = fit_continuous(continuous)
    decay = np.exp(-15 / time_constants)

    single = np.zeros(len(protocols))
    separate = np.zeros((len(protocols), 2))
    single_curve, separate_curve = [], []
    for direction in protocols.T:
        single = targets[direction] + (single - targets[direction]) * decay[direction]
        # Continuous sessions give no off-rate. Assume onset and decay share it.
        active_targets = targets * (direction[:, None] == np.arange(2))
        separate = active_targets + (separate - active_targets) * decay
        single_curve.append(single)
        separate_curve.append(separate.sum(axis=1))

    return np.stack((exposure, np.array(single_curve).T, np.array(separate_curve).T))


def score(group_means):
    predictions = predict(group_means[:2], PROTOCOLS[2:])
    errors = predictions - group_means[2:]
    return np.sqrt(np.mean(errors[:, AFTER_SWITCH] ** 2, axis=1)), predictions


def check(data):
    # Independent transcription of the rounded means in the paper's Table 1.
    published = [[5, 6, 7, 7], [-4, -6, -7, -8], [5, 7, 1, 0],
                 [-4, -6, 0, -2], [5, -1, -2, -4], [-3, -2, -4, -3]]
    np.testing.assert_array_equal(np.rint(data.mean(axis=0)), published)
    curves = predict(data.mean(axis=0)[:2], PROTOCOLS[:2])
    np.testing.assert_allclose(curves[1], curves[2])
    assert AFTER_SWITCH.sum() == 10


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", help="Unmodified Delshad et al. supplement XLSX")
    args = parser.parse_args()
    data = load_axial_changes(args.workbook)
    check(data)
    group_means = data.mean(axis=0)
    errors, predictions = score(group_means)

    # Pair all protocols within each resampled participant and refit each time.
    rng = np.random.default_rng(2020)
    indices = rng.integers(0, len(data), size=(5000, len(data)))
    sampled_means = data[indices].mean(axis=1)
    sampled_errors = np.array([score(means)[0] for means in sampled_means])
    differences = sampled_errors[:, 1:] - sampled_errors[:, :1]
    interval = np.quantile(differences, [0.025, 0.975], axis=0)

    print(f"Participants: {len(data)}. Test: {AFTER_SWITCH.sum()} group means after the first switch.")
    print("After-switch RMSE (micrometers, lower is better)")
    for name, error in zip(MODEL_NAMES, errors):
        print(f"  {name}: {error:.2f}")
    print("RMSE difference vs signed exposure (95% participant bootstrap interval)")
    for i, name in enumerate(MODEL_NAMES[1:]):
        print(f"  {name}: {errors[i+1] - errors[0]:+.2f} [{interval[0, i]:+.2f}, {interval[1, i]:+.2f}]")

    print("Minute 60: observed, signed exposure, one response, two responses (micrometers)")
    for label, observed, models in zip("CDEF", group_means[2:, -1], predictions[:, :, -1].T):
        values = ", ".join(f"{value:+.2f}" for value in [observed, *models])
        print(f"  {label}: {values}")


if __name__ == "__main__":
    main()

"""Test what paired length and choroid readings can say about the inner wall.

Uses Delshad et al.'s public workbook, DOI 10.1371/journal.pone.0243076.s001.
This is a geometric sensitivity check. The two instruments sampled at
different times and may not share an exact axis. The sum is a proxy for
distance to the inner scleral boundary, with no outer-wall measurement.
"""

import argparse

import numpy as np
from openpyxl import load_workbook

from myopia_defocus_benchmark import check, load_axial_changes


def load_choroid_changes(path):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = list(book["OCULAR BIOMETRY DATA"].values)
    finally:
        book.close()
    if rows[0][31] != "SUBFOVEAL CHOROIDAL THICKNESS (µm)":
        raise ValueError("Unexpected measurement or units in choroid columns")
    if tuple(rows[2][31:43]) != ("BASELINE", "60MIN") * 6:
        raise ValueError("Unexpected choroid measurement times")
    if tuple(rows[1][31:43:2]) != tuple(f"CONDITION {label}" for label in "ABCDEF"):
        raise ValueError("Unexpected choroid protocol order")
    observations = [[np.nan if value in (None, "n/a") else float(value) for value in row[31:43]]
                    for row in rows[3:] if row[0] is not None]
    pairs = np.array(observations).reshape(16, 6, 2)
    return pairs[:, :, 1] - pairs[:, :, 0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", help="Unmodified Delshad et al. supplement XLSX")
    path = parser.parse_args().workbook
    axial = load_axial_changes(path)
    check(axial)
    choroid = load_choroid_changes(path)
    rng = np.random.default_rng(2026)
    print("Group means in micrometers. Positive = longer or thicker.")
    print("Condition | Paired eyes | Optical length | Choroid | Inner-wall proxy [95% bootstrap interval]")
    for i, label in enumerate("ABCDEF"):
        paired = np.isfinite(choroid[:, i])
        length_change = axial[paired, i, -1]
        thickness_change = choroid[paired, i]
        proxy_change = length_change + thickness_change
        count = len(proxy_change)
        draws = rng.integers(0, count, size=(10000, count))
        low, high = np.quantile(proxy_change[draws].mean(axis=1), [0.025, 0.975])
        print(f"  {label} | {count} | {length_change.mean():+.2f} | {thickness_change.mean():+.2f}"
              f" | {proxy_change.mean():+.2f} [{low:+.2f}, {high:+.2f}]")
    print("Intervals reflect participant variation only. They omit scan timing and registration error.")


if __name__ == "__main__":
    main()

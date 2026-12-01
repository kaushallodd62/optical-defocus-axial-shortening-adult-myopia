"""Compare matched initial blur periods across visits in the Delshad workbook."""

import argparse

import numpy as np
from openpyxl import load_workbook

from myopia_defocus_benchmark import PROTOCOLS, check, load_axial_changes


def refractive_groups(path):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        demographics = list(book["DEMOGRAPHICS"].values)
        if (demographics[0][0], demographics[0][4]) != ("Subject ID", "Refractive Group"):
            raise ValueError("Unexpected demographic columns")
        group_by_id = {row[0]: row[4] for row in demographics[1:] if row[0] is not None}
        ids = [row[0] for row in list(book["OCULAR BIOMETRY DATA"].values)[3:]
               if row[0] is not None]
    finally:
        book.close()
    if set(ids) != set(group_by_id):
        raise ValueError("Demographics and biometry participant IDs do not match")
    groups = np.array([group_by_id[person] for person in ids])
    if sorted(groups.tolist()) != ["MYOPE"] * 4 + ["NON-MYOPE"] * 12:
        raise ValueError("Unexpected refractive-group labels")
    return groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", help="Unmodified Delshad et al. supplement XLSX")
    path = parser.parse_args().workbook
    data = load_axial_changes(path)
    check(data)
    groups = refractive_groups(path)
    # Optical length relative to that visit's baseline at 15 minutes.
    front = np.round(data[:, PROTOCOLS[:, 0] == 1, 0], 6)
    behind = np.round(data[:, PROTOCOLS[:, 0] == 0, 0], 6)
    for group, t_critical in (("MYOPE", 3.1824463), ("NON-MYOPE", 2.2009852)):
        observed = front[groups == group]
        opposite = behind[groups == group]
        counts = np.bincount(np.sum(observed < 0, axis=1), minlength=4)
        person_contrasts = observed.mean(axis=1) - opposite.mean(axis=1)
        print(f"{group}, {len(observed)} people")
        print("  Front-focus change per visit, µm:", observed.mean(axis=0).round(2))
        print("  Behind-focus change per visit, µm:", opposite.mean(axis=0).round(2))
        print("  People with shortening on 0, 1, 2, or 3 front-focus visits:", counts)
        print(f"  Front-minus-behind contrast, mean {person_contrasts.mean():+.2f} µm; "
              f"{np.count_nonzero(person_contrasts < 0)}/{len(observed)} people below zero")
        # The critical values use n−1 degrees of freedom for groups of 4 and 12.
        center = person_contrasts.mean()
        half_width = t_critical * person_contrasts.std(ddof=1) / np.sqrt(len(observed))
        omitted_means = (person_contrasts.sum() - person_contrasts) / (len(observed) - 1)
        print(f"  Descriptive 95% t interval: [{center - half_width:+.2f}, "
              f"{center + half_width:+.2f}] µm")
        print(f"  Range of means omitting one person: [{omitted_means.min():+.2f}, "
              f"{omitted_means.max():+.2f}] µm")
        if group == "MYOPE":
            print("  Each person's front-focus changes (µm):", observed.tolist())


if __name__ == "__main__":
    main()

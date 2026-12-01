"""Compare a front-mounted porcine shell with published inflation measurements."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from skfem import Basis, ElementTriP2, ElementVector, FacetBasis, MeshTri, asm, condense, solve

from myopia_eye_mechanics import elasticity
from myopia_pressure_check import MMHG_TO_MPA, pressure_traction

RADIUS_MM = 12.8
MOUNT_RADIUS_MM = 3.75
POISSON = 0.49
YOUNG_MPA = 1.1
SAMPLE_RADII_MM = (1.75, 3.5)
BASELINE_MMHG = 5.0
CALIBRATION_LIMIT_MMHG = 15.0


def shell_response(angular_cells, thickness_cells, young):
    """Calculate axial compliance at a posterior surface band."""
    # theta=0 is posterior. The opposite end is the edge of the anterior opening.
    end = np.pi - np.arcsin(MOUNT_RADIUS_MM / RADIUS_MM)
    angles = np.linspace(0, end, angular_cells + 1)
    mesh = MeshTri.init_tensor(angles, np.linspace(0, 1, thickness_cells + 1))
    theta, depth = mesh.p
    thickness = np.interp(theta, [0, np.pi / 2, end], [1.12, 0.58, 0.89])
    radius = RADIUS_MM - (1 - depth) * thickness
    shell = MeshTri(np.array([radius * np.sin(theta), radius * np.cos(theta)]), mesh.t)
    element = ElementVector(ElementTriP2())
    basis = Basis(shell, element, intorder=5)
    mu = young / (2 * (1 + POISSON))
    lam = young * POISSON / ((1 + POISSON) * (1 - 2 * POISSON))
    stiffness = asm(elasticity, basis, lam=lam, mu=mu)

    boundary = shell.boundary_facets()
    inner_surface = boundary[(depth[shell.facets[:, boundary]] == 0).all(axis=0)]
    traction_basis = FacetBasis(shell, element, facets=inner_surface, intorder=5)
    load = asm(pressure_traction, traction_basis, pressure=MMHG_TO_MPA)
    rim = basis.get_dofs(nodes=np.flatnonzero(theta == end)).all()
    axis = basis.get_dofs(nodes=np.flatnonzero(theta == 0)).all(["u^1"])
    motion = solve(*condense(stiffness, load, D=np.union1d(rim, axis)))
    posterior = (depth == 1) & (theta < np.pi / 2)
    radii = shell.p[0, posterior]
    values = motion[basis.nodal_dofs[1, posterior]]
    # Uniform weights in radius approximate a cross-sectional rather than surface-area mean.
    samples = np.linspace(*SAMPLE_RADII_MM, 101)
    compliance = float(np.interp(samples, radii, values).mean() * 1000)
    if not np.isfinite(compliance) or compliance <= 0:
        raise ValueError("Pressure should give finite outward displacement")
    return compliance


def stiffening_displacement(increment, initial_compliance, rate):
    """Reduced-order response with exponentially increasing tangent stiffness."""
    if rate == 0.0:
        return initial_compliance * increment
    return initial_compliance * np.log1p(rate * increment) / rate



def check_external(path, shell_compliance, linear, stiffening):
    with path.open(newline="") as source:
        rows = list(csv.DictReader(source))
    pressure = np.array([float(row["pressure_mmhg"]) for row in rows])
    assert pressure[0] == BASELINE_MMHG and (np.diff(pressure) > 0).all()
    increment = pressure[1:] - BASELINE_MMHG
    predictions = [
        ("Zero movement", np.zeros_like(increment)),
        ("Original porcine shell", shell_compliance * increment),
        ("Original linear fit", linear * increment),
        ("Original stiffening fit", stiffening_displacement(increment, *stiffening)),
    ]

    print("\nWhitford et al. Figure 9, changes re-anchored at 5 mmHg, with no refit")
    print("Region                 | Observed at 25 | Model                    | Predicted at 25 | RMSE (µm)")
    for name, column in [
        ("Posterior pole", "posterior_pole_um"),
        ("Posterior sclera (5)", "posterior_sclera_panel5_um"),
    ]:
        measured = np.array([float(row[column]) for row in rows])
        changes = measured[1:] - measured[0]
        for model, prediction in predictions:
            error = np.sqrt(np.mean((prediction - changes) ** 2))
            print(f"{name:22} | {changes[-1]:14.1f} | {model:24} | {prediction[-1]:15.1f} | {error:9.1f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Pavlatos et al. Fig. 5A pressure-displacement means")
    parser.add_argument("--external", type=Path, help="Whitford et al. Figure 9 digitized data")
    args = parser.parse_args()
    with args.data.open(newline="") as source:
        rows = list(csv.DictReader(source))
    pressure = np.array([float(row["pressure_mmhg"]) for row in rows])
    measured = np.array([float(row["posterior_sclera_um"]) for row in rows])
    increment = pressure - BASELINE_MMHG
    calibration = (increment > 0) & (pressure <= CALIBRATION_LIMIT_MMHG)
    held_out = pressure > CALIBRATION_LIMIT_MMHG
    assert pressure[0] == BASELINE_MMHG and measured[0] == 0 and (np.diff(pressure) > 0).all()
    assert sum(calibration) >= 3 and sum(held_out) >= 3

    coarse = shell_response(120, 4, YOUNG_MPA)
    fine = shell_response(240, 8, YOUNG_MPA)
    assert abs(coarse - fine) / fine < 0.02
    train_pressure = increment[calibration]
    train_displacement = measured[calibration]
    linear = float(np.dot(train_pressure, train_displacement) / np.dot(train_pressure, train_pressure))
    fitted = least_squares(
        lambda p: stiffening_displacement(train_pressure, *p) - train_displacement,
        x0=[linear, 0.05], bounds=([0, 0], [np.inf, np.inf]),
    )
    assert fitted.success

    predictions = [
        ("Independent-parameter shell", fine * increment),
        ("Linear (low-pressure fit)", linear * increment),
        ("Stiffening (low-pressure fit)", stiffening_displacement(increment, *fitted.x)),
    ]
    print(f"Shell compliance, coarse / fine (µm/mmHg): {coarse:.3f} / {fine:.3f}")
    print(f"Low-pressure fit: linear {linear:.3f} µm/mmHg, stiffening "
          f"initial {fitted.x[0]:.3f} µm/mmHg, rate {fitted.x[1]:.4f} per mmHg")
    print("Model                             | Predicted at 30 mmHg | Held-out RMSE (µm)")
    for name, predicted in predictions:
        error = np.sqrt(np.mean((predicted[held_out] - measured[held_out]) ** 2))
        print(f"{name:33} | {predicted[-1]:20.1f} | {error:18.1f}")
    print("\nPressure (mmHg) | Measured | Independent shell | Linear fit | Stiffening fit (µm)")
    for p, target, shell, line, stiff in zip(pressure, measured, *(values for _, values in predictions)):
        print(f"{p:15.1f} | {target:8.1f} | {shell:17.1f} | {line:10.1f} | {stiff:14.1f}")


    if args.external:
        check_external(args.external, fine, linear, fitted.x)


if __name__ == "__main__":
    main()

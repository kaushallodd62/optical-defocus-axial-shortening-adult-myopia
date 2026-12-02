"""Compare hypothetical ways the measured myopic-defocus response could recover."""

import argparse
import math
import statistics

from myopia_eye_mechanics import myopic_continuous_pairs, posterior_mesh, simulate


# Illustrative reduced-eye optics. The cornea and lens power stay constant.
POSTERIOR_INDEX = 1.336
PRINCIPAL_PLANE_TO_RETINA_M = 0.0225
FOLLOW_UP_HOURS = (0, 2, 6, 24, 72, 168, 336, 672, 1344)
CHOROID_RECOVERY_HOURS = 2
WALL_RECOVERIES = (("2 h", 2), ("3 d", 72), ("7 d", 168), ("14 d", 336), ("30 d", 720))
# Two-sided 97.5% Student t quantiles by degrees of freedom (standard tables).
T_975 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306}


def refraction_change(length_change_um):
    initial = PRINCIPAL_PLANE_TO_RETINA_M
    shifted = initial + length_change_um * 1e-6
    return POSTERIOR_INDEX * (1 / shifted - 1 / initial)


def wall_gap(magnitude_um, elapsed_hours, recovery_hours):
    """Gap between a persistent and a decaying wall shift of equal initial size."""
    return magnitude_um * -math.expm1(-elapsed_hours / recovery_hours)


def separation_crossing(magnitude_um, recovery_hours, error_um):
    """Time at which equal bounded error bands just touch."""
    if 2 * error_um >= magnitude_um:
        return math.inf
    return -recovery_hours * math.log1p(-2 * error_um / magnitude_um)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry", help="Pinned Feel++ Eye.step")
    parser.add_argument("workbook", help="Unmodified Delshad et al. supplement XLSX")
    args = parser.parse_args()

    axial_changes, thickness_changes = myopic_continuous_pairs(args.workbook)
    initial_length = float(axial_changes.mean())
    initial_thickness = float(thickness_changes.mean())
    mesh, partitions, wall_facets = posterior_mesh(args.geometry, 0.10)
    gain = float(dict(simulate(mesh, partitions, wall_facets, 1.0))["Fixed outer wall"][0])
    # The length and thickness readings were acquired at different times.
    # Treat their nominal difference as a scenario amplitude, not measured wall motion.
    extra = initial_length - gain * initial_thickness
    assert math.isclose(gain * initial_thickness + extra, initial_length)
    print(f"Observed anchors (µm): choroid {initial_thickness:+.3f}, optical length {initial_length:+.3f}")
    print(f"Mechanics predicts {gain * initial_thickness:+.3f} µm from choroid alone.")
    print(f"Illustrative extra displacement: {extra:+.3f} µm (shared by all wall scenarios at hour zero).")
    print("Hours | Choroid  | Choroid-only length | Persistent length | Persistent refraction")
    for hours in FOLLOW_UP_HOURS:
        choroid = initial_thickness * math.exp(-hours / CHOROID_RECOVERY_HOURS)
        optical = gain * choroid
        print(f"{hours:5d} | {choroid:+8.3f} | {optical:+19.3f} | {optical + extra:+17.3f}"
              f" | {refraction_change(optical + extra):+.5f} D")
    print("\nWall position gap from persistent case (µm)")
    print("Hours | Fixed wall | Transient wall with recovery constants " +
          ", ".join(label for label, _ in WALL_RECOVERIES))
    magnitude = abs(extra)
    for hours in FOLLOW_UP_HOURS:
        # The additive wall shift translates the local retinal shell by the same amount.
        gaps = [magnitude] + [wall_gap(magnitude, hours, tau) for _, tau in WALL_RECOVERIES]
        print(f"{hours:5d} | " + " | ".join(f"{gap:.3f}" for gap in gaps))

    print("\nDays until both error bands just touch; later readings separate them")
    print("Transient recovery constant | ±0.5 µm | ±1.0 µm | ±1.5 µm")
    for label, tau in WALL_RECOVERIES:
        times = [separation_crossing(magnitude, tau, error) for error in (0.5, 1.0, 1.5)]
        formatted = [f"{hours / 24:.2f}" if math.isfinite(hours) else "never" for hours in times]
        print(f"{label:27} | " + " | ".join(formatted))
    print("The error bound includes residual drift and alignment error in the adjusted group reading.")
    print("Recovery times and persistent wall motion are hypothetical. No off-exposure values were fitted.")

    # Uncertainty in the scenario amplitude itself: one residual per paired myopic participant.
    residuals = [a - gain * c for a, c in zip(axial_changes, thickness_changes)]
    n = len(residuals)
    sd = statistics.stdev(residuals)
    half = T_975[n - 1] * sd / math.sqrt(n)
    print(f"\nPer-participant residuals (µm, n={n}): " +
          ", ".join(f"{value:+.2f}" for value in sorted(residuals)))
    print(f"Mean {extra:+.3f}, SD {sd:.3f}, descriptive 95% t interval "
          f"{extra - half:+.3f} to {extra + half:+.3f} µm (includes zero: {extra - half <= 0 <= extra + half})")
    print("Same-time AL and ChT were not measured, so each residual also carries timing error.")
    amplitudes = (("Interval bound nearer zero", min(abs(extra - half), abs(extra + half))
                   if (extra - half) * (extra + half) > 0 else 0.0),
                  ("Mean", magnitude),
                  ("Interval bound farther from zero", max(abs(extra - half), abs(extra + half))))
    print("\nAmplitude case | |w0| (µm) | 56-day half-width ceiling, 30 d / 60 d (µm) | Refraction (D)")
    for label, amplitude in amplitudes:
        ceilings = [wall_gap(amplitude, 56 * 24, days * 24) / 2 for days in (30, 60)]
        print(f"{label:32} | {amplitude:9.3f} | {ceilings[0]:.3f} / {ceilings[1]:.3f}"
              f" | {refraction_change(-amplitude):+.4f}")

    # Scale reference: axial shortening that would remove 1 D of myopia in the same reduced eye.
    one_dioptre = POSTERIOR_INDEX / (POSTERIOR_INDEX / PRINCIPAL_PLANE_TO_RETINA_M + 1.0)
    one_dioptre_um = (PRINCIPAL_PLANE_TO_RETINA_M - one_dioptre) * 1e6
    print(f"\nScale: removing 1.00 D in this reduced eye needs about {one_dioptre_um:.0f} µm of shortening,"
          f" {one_dioptre_um / magnitude:.0f} times the mean scenario amplitude.")


if __name__ == "__main__":
    main()

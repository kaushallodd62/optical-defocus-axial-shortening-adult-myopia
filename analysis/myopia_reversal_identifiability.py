"""Illustrate which kinds of recovery match the published 20-minute data.

Uses approximate group-average fractions in Delshad et al. (2020),
https://doi.org/10.1038/s41598-020-65151-5, after myopic defocus is removed.
The models are counterexamples, with no inference about eye-wall anatomy.
Predictions beyond minute 20 are hypothetical and do not establish washout.
"""

import math


INITIAL_SHORTENING_UM = 8.0
AFTER_TWO_MIN = 0.63
AFTER_TWENTY_MIN = 0.50
# Approximate positive shortening magnitudes and plotted SEMs, in µm.
# Digitized from Delshad's thesis Figure 2.3, DOI 10.5204/thesis.eprints.116542.
# These points were not used to fit any of the recovery curves.
INTERMEDIATE_RECOVERY = ((5, 6.2, 1.9), (10, 6.4, 2.1), (15, 6.3, 2.0))


def root(function, upper):
    """Find a root on [0, upper] by bisection with a verified bracket."""
    lower = 0.0
    lower_value = function(lower)
    if lower_value * function(upper) >= 0:
        raise ValueError("The bracket does not contain a sign change")
    for _ in range(60):
        middle = (lower + upper) / 2
        if lower_value * function(middle) > 0:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def persistent_model():
    # r is the fraction of the fast component left after two minutes.
    def offset(r):
        return (AFTER_TWO_MIN - r) / (1 - r)

    retention = root(lambda r: offset(r) + (1 - offset(r)) * r**10 - AFTER_TWENTY_MIN,
                     AFTER_TWO_MIN)
    remaining = offset(retention)
    return lambda minutes: remaining + (1 - remaining) * retention ** (minutes / 2)


def reversible_model(slow_minutes):
    # Fix an illustrative slow time constant and fit the fast rate and mixture.
    slow_retention = math.exp(-2 / slow_minutes)

    def slow_fraction(fast):
        return (AFTER_TWO_MIN - fast) / (slow_retention - fast)

    def residual(fast):
        weight = slow_fraction(fast)
        return weight * slow_retention**10 + (1 - weight) * fast**10 - AFTER_TWENTY_MIN

    fast_retention = root(residual, AFTER_TWO_MIN)
    weight = slow_fraction(fast_retention)
    assert 0 < weight < 1
    return lambda minutes: (weight * slow_retention ** (minutes / 2)
                            + (1 - weight) * fast_retention ** (minutes / 2))


def main():
    candidates = [("Persistent offset", persistent_model())]
    for slow_minutes in (90, 120, 240, 480, 960):
        candidates.append((f"Reversible, slow {slow_minutes} min", reversible_model(slow_minutes)))

    print("Predicted shortening still present (positive magnitudes, µm)")
    print("First three times are calibration anchors. Later columns are illustrative.")
    times = (0, 2, 20, 120, 360, 1440)
    print(f"{'Model':29}" + "".join(f"{minutes:>9} m" for minutes in times))
    for label, model in candidates:
        assert math.isclose(model(0), 1.0)
        assert math.isclose(model(2), AFTER_TWO_MIN)
        assert math.isclose(model(20), AFTER_TWENTY_MIN)
        print(f"{label:29}" + "".join(f"{INITIAL_SHORTENING_UM * model(t):>11.2f}" for t in times))

    print("\nHeld-back recovery readings: approximate shortening magnitudes (µm)")
    print("Minutes | Plotted mean ± SEM | Persistent model | Two-hour reversible model")
    persistent = persistent_model()
    reversible = reversible_model(120)
    for minutes, observed, sem in INTERMEDIATE_RECOVERY:
        print(f"{minutes:>7} | {observed:.1f} ± {sem:.1f} | "
              f"{INITIAL_SHORTENING_UM * persistent(minutes):.2f} | "
              f"{INITIAL_SHORTENING_UM * reversible(minutes):.2f}")
    print("Same-participant readings. The plotted SEMs alone do not give a formal lack-of-fit test.")


if __name__ == "__main__":
    main()

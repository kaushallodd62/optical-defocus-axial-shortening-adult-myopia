"""Compare later follow-up and a separate eye-wall readout in simulation.

Both models match the same approximate 0-, 2- and 20-minute recovery means
from Delshad et al. (2020), DOI 10.1038/s41598-020-65151-5. Slow recovery
times and the location of temporary movement are sensitivity assumptions.
The error budgets are deterministic bounds on an adjusted group mean,
including any remaining bias and drift. They are not instrument precision
estimates, confidence intervals, or a sample-size calculation.
"""

import math

from myopia_reversal_identifiability import (
    AFTER_TWENTY_MIN,
    AFTER_TWO_MIN,
    INITIAL_SHORTENING_UM,
    persistent_model,
    reversible_model,
)


def half_gap(first, second):
    """Each model's closed ±error band is disjoint if error < this value."""
    return INITIAL_SHORTENING_UM * abs(first - second) / 2


def main():
    persistent = persistent_model()
    persistent_wall = persistent(math.inf)
    followup_hours = (2, 6, 24, 72)
    slow_hours = (2, 16, 72, 168)

    print("Optical axial length: equal error half-width must be below the values shown (µm)")
    print(f"{'Slow recovery constant':25}" + "".join(f"{hours:>7} h" for hours in followup_hours))
    for hours in slow_hours:
        reversible = reversible_model(hours * 60)
        assert math.isclose(reversible(2), AFTER_TWO_MIN)
        assert math.isclose(reversible(20), AFTER_TWENTY_MIN)
        budgets = [half_gap(persistent(t * 60), reversible(t * 60)) for t in followup_hours]
        print(f"{hours:>4} h{'':19}" + "".join(f"{value:>9.3f}" for value in budgets))

    # Stress-test anatomical localization with the three-day example. The
    # persistent model assigns only its offset to sclera. The reversible model
    # assigns a specified fraction of its remaining response to actual wall
    # motion and the rest to other tissues.
    reversible = reversible_model(72 * 60)
    anatomy_hours = (24, 72)
    print("\nDirect posterior-wall position: equal error half-width must be below (µm)")
    print(f"{'Wall share of reversible change':35}" + "".join(f"{t:>7} h" for t in anatomy_hours))
    for wall_share in (0.0, 0.5, 1.0):
        budgets = [half_gap(persistent_wall, wall_share * reversible(t * 60)) for t in anatomy_hours]
        if wall_share == 0:
            assert all(math.isclose(x, INITIAL_SHORTENING_UM * persistent_wall / 2) for x in budgets)
        print(f"{wall_share:>4.0%}{'':30}" + "".join(f"{value:>9.3f}" for value in budgets))
    print("If temporary recovery can be arbitrarily slow, no finite delay guarantees optical separation.")


if __name__ == "__main__":
    main()

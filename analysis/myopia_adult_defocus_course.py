"""Benchmark the published four-month relative response to adult defocus.

Kubota et al. Table 3, https://pmc.ncbi.nlm.nih.gov/articles/PMC9279468/#Tab3.
Use each visit's baseline-adjusted between-eye change in optical axial length.
Do not sum successive visits. Positive means relative shortening of the treated
eye. The red-light comparison is from https://doi.org/10.3390/jcm11247498.
"""

from math import isclose, sqrt
from statistics import mean, stdev


# Columns are the same seven participants in each row. Units are micrometers.
VISITS = (
    (-5.9, -12.5, -16.7, 3.3, -2.5, -7.5, 26.7),
    (13.3, -10.0, -15.0, -5.8, 18.4, 22.5, 15.0),
    (28.3, -4.1, 2.5, -1.7, -5.0, 36.7, 31.7),
    (30.8, -1.6, 9.2, -5.0, 6.7, 26.7, 47.5),
)


def forecast_month_four(monthly_values):
    """Fit a line through the baseline of zero using only months 1–3."""
    months = (1, 2, 3)
    slope = sum(month * value for month, value in zip(months, monthly_values)) / sum(
        month ** 2 for month in months
    )
    return 4 * slope


def main():
    visit_means = tuple(mean(values) for values in VISITS)
    endpoint = visit_means[-1]
    endpoint_sd = stdev(VISITS[-1])
    # Verify the provenance of the ambiguous prose endpoint against the table.
    assert (round(endpoint, 2), round(endpoint_sd, 2)) == (16.33, 19.19)
    half_width = 2.446912 * endpoint_sd / sqrt(len(VISITS[-1]))  # t, df=6

    print("Kubota: change relative to the fellow eye (µm; positive favors treated eye)")
    for month, values in enumerate(VISITS, start=1):
        print(f"  Month {month}: {mean(values):+.2f} (participant SD {stdev(values):.2f})")
    print(f"Month 4 descriptive 95% t interval: [{endpoint - half_width:+.2f}, {endpoint + half_width:+.2f}]")

    prediction = forecast_month_four(visit_means[:3])
    forecasts = [forecast_month_four(values) for values in zip(*VISITS[:3])]
    trend_rmse = sqrt(mean((predicted - observed) ** 2
                          for predicted, observed in zip(forecasts, VISITS[-1])))
    zero_rmse = sqrt(mean(observed ** 2 for observed in VISITS[-1]))
    assert isclose(mean(forecasts), prediction)
    print(f"Month 4 group forecast: {prediction:+.2f} (trend) or +0.00 (no relative change)")
    print(f"Month 4 individual RMSE: {trend_rmse:.2f} (trend) vs {zero_rmse:.2f} (no relative change)")
    print("Same participants; descriptive forecast of relative optical length only.")

    print("\nIllustrative absolute changes that yield the same relative readings (µm)")
    print("Month | Fellow stable: treated / fellow | Treated stable: treated / fellow"
          " | Both lengthen: treated / fellow")
    for month, relative in enumerate(visit_means, start=1):
        # With both eyes lengthening by month four, the treated eye still
        # appears shorter relative to the fellow eye. The 5 µm/month is illustrative.
        scenarios = ((-relative, 0), (0, relative), (5 * month, 5 * month + relative))
        for treated, fellow in scenarios:
            assert isclose(fellow - treated, relative)
        pairs = " | ".join(f"{treated:+.2f} / {fellow:+.2f}" for treated, fellow in scenarios)
        print(f"  {month:>3} | {pairs}")

    print("\nLiu red-light comparison (separate study, active group changes in µm)")
    axial_change = -60
    choroid_change = 18.34
    print(f"Optical length {axial_change:+d}, choroid {choroid_change:+.2f}, "
          f"approximate sum {axial_change + choroid_change:+.0f}.")
    print("The sum assumes a common axis and uses rounded group averages.")
    print("It does not measure the outer eye wall or establish persistence after stopping.")


if __name__ == "__main__":
    main()

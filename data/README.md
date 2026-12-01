# Data provenance

## Published workbook

Delshad S, Collins MJ, Read SA, and Vincent SJ (2020), *Ocular biometry data for each of the defocus conditions for all subjects enrolled in the study*. [S1 Dataset, PLOS ONE](https://doi.org/10.1371/journal.pone.0243076.s001). [Figshare metadata](https://api.figshare.com/v2/articles/13320645) specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The workbook is included under its local filename with the original contents.

File `raw/delshad-2020-biometry.xlsx` has SHA-256 `344abd82f5c9f3006140c2c02b97b1cf4f50fef8cd74ce4709e7bd5ee4f2f24f`.

## Derived summaries

These files contain published group means or figure readings. They may contain differences due to digitization or source rounding. They represent aggregate observations.

| File in `derived/` | Source |
| --- | --- |
| `clear_break_hyperopic_means.csv` | [Delshad doctoral thesis](https://doi.org/10.5204/thesis.eprints.116542), Figure 4.2 and Table 4.1; corresponding [journal article](https://doi.org/10.1111/opo.12833) |
| `clear_break_myopic_means.csv` | [Delshad doctoral thesis](https://doi.org/10.5204/thesis.eprints.116542), Figure 4.2 and Table 4.1; corresponding [journal article](https://doi.org/10.1111/opo.12833) |
| `chakraborty_2012_recovery_means.csv` | [Chakraborty et al. (2012)](https://doi.org/10.1016/j.exer.2012.08.002), Figures 2 and 3 |
| `pavlatos_2018_pressure_displacement.csv` | [Pavlatos et al. (2018)](https://doi.org/10.1167/iovs.18-24462), Figure 5A |
| `whitford_2016_pressure_displacement.csv` | [Whitford et al. (2016)](https://doi.org/10.1186/s40662-016-0052-8), Figure 9, final and fifth panels |
| `zhu_wallman_2009_chick_means.csv` | [Zhu and Wallman (2009)](https://doi.org/10.1167/iovs.08-2102), Table 1 |
| `zhu_mcfadden_2020_chick_recovery.csv` | [Zhu and McFadden (2020)](https://doi.org/10.1097/OPX.0000000000001542), Table 2 |

## External CAD input

The mechanics scripts use `Eye.step` from [Feel++ mesh.eye, commit 984627a](https://github.com/feelpp/mesh.eye/tree/984627af0c5dfda6c3832a5fc36f10d84d2e52ab), distributed upstream under GPL-3.0. The reproduction runner downloads it into `raw/feelpp-eye/` and checks SHA-256 `3d78bae7591b0224170c722e6a300ba47d3955e0c7413257016e625529abfcc8`.

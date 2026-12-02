# Optical Defocus and Axial Shortening in Adults

[Read the paper (PDF)](paper/optical-defocus-and-axial-shortening-in-adults.pdf)

Kaushal Lodd · Student, University of Minnesota Twin Cities · [lodd0002@umn.edu](mailto:lodd0002@umn.edu)

This independent study reanalyzes published optical-defocus measurements and uses biomechanical simulations to ask whether short-term changes in adult axial length can distinguish a transient retinal shift from persistent shortening of the posterior eye wall. The University of Minnesota was uninvolved, and the author speaks in a personal capacity.

## Findings

- **Scale.** In four myopic adults, optical shortening beyond choroidal thickening averaged 2.89 µm (descriptive 95% t interval for the signed residual, −14.74 to +8.96 µm). Even if entirely structural, that corresponds to about 0.008 D, whereas removing 1.00 D needs about 373 µm of shortening in a reduced eye.
- **Persistence cannot be tested with existing data.** Recovery scenarios with slow time constants from two hours to infinity fit the published 20-minute record within 0.05 µm of each other. That spread is smaller than the effect of rounding in the published means, and the ranking reverses after control subtraction.
- **Wall motion.** With choroidal expansion confined to the thickness direction, the posterior-cap simulation moved the outer sclera slightly away from the cornea under every tested support. The fixed-wall, one-for-one choroid rule did not improve on zero change in two external adult checks.
- **Short-term response.** On alternating-blur schedules withheld from fitting, the signed-exposure model had a group-mean RMSE of 2.48 µm, against 5.16 and 4.37 µm for one- and two-state relaxation models in the same 16 adults. Continuous versus interrupted myopic defocus was inconclusive.
- **What a direct test needs.** Separating a persistent 2.89 µm shift from 30-day recovery at eight weeks would require registered posterior-wall position with total error below about ±0.8 µm on the adjusted group mean.

## Artifacts

| Path | Contents |
| --- | --- |
| [Paper](paper/optical-defocus-and-axial-shortening-in-adults.pdf) | Methods, results, figures, references, and analysis commands |
| [Manuscript](manuscript/README.md) | LaTeX source and figures for the paper |
| [Analysis](analysis/) | Sixteen Python scripts for the adult reanalyses, recovery, and biomechanical benchmarks |
| [Data](data/README.md) | Public workbook, derived group summaries, and data provenance |
| [Scripts](scripts/) | Pinned geometry retrieval and a single analysis entry point |
| [Citation](CITATION.cff) | Citation metadata |
| [License](LICENSE-data-and-text.md) | Terms for code, data, text, and third-party material |

## Reproduce the analyses

Use Python 3.12 from the repository root. Gmsh may require the system GLU library on Linux.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
bash scripts/reproduce.sh
```

The runner retrieves a pinned external CAD file, verifies its SHA-256 hash, and prints the analysis results. The paper's reproduction appendix gives commands for individual analyses and explains calculations made directly from published tables.

## Build the paper

The paper source is in [manuscript/](manuscript/). With [Tectonic](https://tectonic-typesetting.github.io/) installed, run `tectonic main.tex` from that directory. The released PDF was built with Tectonic 0.17.0.

## Revision history

- **1.1 (2026-12-01).** Revised after a referee-style review. The abstract and conclusion now lead with the scale of any structural change and the required posterior-wall precision. The recovery analysis reports every slow-recovery scenario, a rounding check, and the two-hour scenario in Figure 2. The mechanics add thickness-only choroidal expansion (`--expansion thickness`) and an elastic outer-wall support sweep (`--foundation K`). The off-exposure analysis reports the uncertainty of the wall amplitude and the micrometers-per-diopter scale. A mismatched diurnal-variation citation was removed, and `scripts/reproduce.sh` now also runs the uniform-expansion case quoted in Section 3.4. Every numerical result from version 1.0 is reproduced unchanged; the mechanics table gained an expansion column, and the new outputs are additions.
- **1.0.** First release of the paper and analyses (commit `4f339d9`).

## License

The code in `analysis/` and `scripts/` is under the [MIT License](LICENSE). The derived data in `data/derived/` are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The manuscript and paper are © 2026 Kaushal Lodd, all rights reserved. The included Delshad et al. workbook keeps its original CC BY 4.0 license. See [LICENSE-data-and-text.md](LICENSE-data-and-text.md) for details and third-party terms.

## Research status and contributions

This repository is a snapshot of an independent exploratory study, revised once after publication (version 1.1). No new experiments are planned.

Kaushal Lodd directed the study and authored the manuscript. OpenAI Codex assisted with literature review, extraction of published values, analysis code, computational checks, figures, and manuscript preparation. Claude (Anthropic) assisted with the post-publication review, the version 1.1 sensitivity analyses, and the revision.

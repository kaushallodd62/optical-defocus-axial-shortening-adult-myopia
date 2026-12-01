# Optical Defocus and Axial Shortening in Adults

[Read the paper (PDF)](paper/optical-defocus-and-axial-shortening-in-adults.pdf)

Kaushal Lodd · Student, University of Minnesota Twin Cities · [lodd0002@umn.edu](mailto:lodd0002@umn.edu)

This independent study reanalyzes published optical-defocus measurements and uses biomechanical simulations to ask whether short-term changes in adult axial length can distinguish a transient retinal shift from persistent shortening of the posterior eye wall. The University of Minnesota was uninvolved, and the author speaks in a personal capacity.

## Findings

- On alternating-blur schedules withheld from fitting, the signed-exposure model had a group-mean RMSE of 2.48 µm. One- and two-state relaxation models gave 5.16 and 4.37 µm. The schedules came from the same 16 adults as the fitting data.
- Continuous and interrupted myopic defocus produced different mean changes, with an inconclusive comparison. A persistent offset and a fully reversible slow-recovery scenario fit the published 20-minute record almost equally well.
- A fixed-wall, one-for-one choroid rule did not improve nominal prediction errors in two external adult checks. The four-month peripheral-defocus study reported a between-eye contrast. Persistent structural shortening remains unestablished.

## Artifacts

| Path | Contents |
| --- | --- |
| [Paper](paper/optical-defocus-and-axial-shortening-in-adults.pdf) | Methods, results, figures, references, and analysis commands |
| [Analysis](analysis/) | Sixteen Python scripts for the adult reanalyses, recovery, and biomechanical benchmarks |
| [Data](data/README.md) | Public workbook, derived group summaries, and data provenance |
| [Scripts](scripts/) | Pinned geometry retrieval and a single analysis entry point |
| [Citation](CITATION.cff) | Citation metadata |

## Reproduce the analyses

Use Python 3.12 from the repository root. Gmsh may require the system GLU library on Linux.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
bash scripts/reproduce.sh
```

The runner retrieves a pinned external CAD file, verifies its SHA-256 hash, and prints the analysis results. The paper's reproduction appendix gives commands for individual analyses and explains calculations made directly from published tables.

## Research status and contributions

This repository is a completed snapshot of an independent exploratory study. No ongoing experiments or active maintenance are planned at publication.

Kaushal Lodd directed the study and authored the manuscript. OpenAI Codex assisted with literature review, extraction of published values, analysis code, computational checks, figures, and manuscript preparation.

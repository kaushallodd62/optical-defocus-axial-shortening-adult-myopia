# Licenses for data, text, and third-party material

Different parts of this repository are under different terms.

| Path | Terms |
| --- | --- |
| `analysis/`, `scripts/` | [MIT License](LICENSE), © 2026 Kaushal Lodd |
| `data/derived/` | [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/), © 2026 Kaushal Lodd |
| `data/raw/delshad-2020-biometry.xlsx` | Third-party dataset under CC BY 4.0. See below. |
| `manuscript/`, `paper/` | © 2026 Kaushal Lodd. All rights reserved. |

## Derived data

The CSV files in `data/derived/` contain values transcribed or digitized from published tables and figures. The license covers this compilation and its digitization. It does not cover the underlying studies. When you reuse these files, please cite this repository (see [CITATION.cff](CITATION.cff)) and the original sources listed in [data/README.md](data/README.md).

## Third-party material

- **Delshad et al. (2020) participant workbook.** Redistributed unchanged under its original [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) license. Source: [S1 Dataset, PLOS ONE](https://doi.org/10.1371/journal.pone.0243076.s001). Credit belongs to its authors, not to this repository.
- **Feel++ eye geometry (`Eye.step`).** Not included in this repository. `scripts/fetch_geometry.py` downloads it from [feelpp/mesh.eye](https://github.com/feelpp/mesh.eye/tree/984627af0c5dfda6c3832a5fc36f10d84d2e52ab), where it is distributed under GPL-3.0.
- **Python dependencies** listed in `requirements.txt` are installed separately and keep their own licenses.

## Manuscript and paper

The manuscript source and the paper PDF are not openly licensed at this time. You may read them and cite them. To request permission for other uses, contact the author.

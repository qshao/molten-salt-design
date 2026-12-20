# Sources and reuse

This repository accompanies the [study of crystallization in five molten alkali halide mixtures](paper/manuscript.pdf) by Qing Shao, Department of Chemical and Materials Engineering, University of Kentucky. The [citation record](CITATION.cff) identifies the manuscript and the saltbounds software separately.

## Data provenance

| Material | Source | Where to trace it |
|---|---|---|
| Melting temperatures and final crystals | [Basin et al.](https://doi.org/10.1134/S003602360809026X) | [Transcribed table](src/saltbounds/basin.csv) and [unit conversions](src/saltbounds/data.py) |
| Pure salt reference functions and the assessed mixing model | [Sangster and Pelton](https://doi.org/10.1063/1.555803) | [Thermodynamic functions](src/saltbounds/thermo.py) and [assessment comparison](docs/THERMODYNAMICS.md) |
| Drop calorimetry of the mixtures and pure salts | [Strzelecki et al.](https://doi.org/10.1063/5.0144910) | [Transfer analysis](history/research-cycles/frontiers/forecast/DROP.md) and [Supporting Information](paper/supporting.pdf) |
| Five binary melts and 25 LiF–KF mixing enthalpies | [Section S10 and Tables S20–S23](paper/supporting.pdf#page=51) and the [original inputs](history/mathematical-thermodynamics/overlap36/inputs/) | [Calculation](tools/binaries.py) and [source-specific deviations](results/binary_sources.csv) |
| Other salts, digitized phase diagrams and historical comparisons | [Study ledger](history/mathematical-thermodynamics/overlap36/sources.md) and [evidence definitions](history/research-plan/EVIDENCE.md) | [Study index](docs/MODELS.md) and the source notes accompanying individual studies |

Files under [results](results/) are derived calculations. The [history](history/) archive includes measurements, digitizations, intermediate calculations and earlier model predictions. Its study notes describe the original units and limitations. The historical Sangster–Pelton control is a project implementation of published equations.

## Release terms

No public license has been selected for the code, manuscript, figures or data compilation. This repository grants no separate permission for third-party material. Consult the original sources for their terms and retain the provenance of any material you use. The [reproduction guide](docs/RELEASE.md) documents how to repeat the calculations.

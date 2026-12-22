# Companion notebook: Agentic Optimization of Gas Chromatography Methods

This repository hosts the companion Jupyter notebook of the publication *Agentic Optimization of Gas Chromatography Methods*. It is an executable version of the manuscript and generates all figures of the main text and the Supplementary Information from the raw experimental data and the agent's record.

GC-Agent, the system described in the paper, has its own page with documentation: https://myonics.github.io/gc-agent/

The data is on Zenodo: https://doi.org/10.5281/zenodo.25535059

## In Google Colab

The easiest way to run the notebook is Google Colab. Open it with the link below and choose *Runtime > Run all*. The first cell clones this repository, installs the missing packages and downloads the data.

<a href="https://colab.research.google.com/github/MyonicS/Agentic_GC_Paper/blob/main/Manuscript_Agentic_GC.ipynb" target="_parent"><img src="https://colab.research.google.com/assets/colab-badge.svg" alt="Open In Colab"/></a>

## On your own computer

1. Clone the repository:
   ```sh
   git clone https://github.com/MyonicS/Agentic_GC_Paper
   ```
2. Install the packages, with [uv](https://docs.astral.sh/uv/) (`uv sync`, the versions the figures were made with) or with pip in an environment of your own (`pip install -r requirements.txt`, Python 3.12 or later).
3. Install `rsvg-convert`, which makes the PDFs and the previews (Debian/Ubuntu: `apt install librsvg2-bin`, macOS: `brew install librsvg`), and the font Liberation Sans (`fonts-liberation`). Without `rsvg-convert` the figures are still written as SVG.
4. Run the notebook. Its first cell downloads the data. You can also download the zip file from Zenodo yourself and unpack it, so that `data/2026-12-01-alcohol-mixuture/` and `data/2026-12-09-calibration-bottle/` exist.

## What is here

| Path | What |
|---|---|
| `Manuscript_Agentic_GC.ipynb` | the notebook |
| `utils/` | shared code: reading the campaign exports, scoring, drawing, the download |
| `drawings/` | figures and panels drawn by hand (Excalidraw files, screenshots, icons with their licences) |
| `results/` | tables of campaign 2 that the notebook computes and the figures read |
| `data/`, `figures/` | the dataset and the finished figures (SVG and PDF), made when the notebook runs |

The notebook runs the agent's own analysis code from the dataset, on a copy in `.work/`.

## Citing

Please cite the publication (reference to follow) and, for the data, the Zenodo record https://doi.org/10.5281/zenodo.25535059.

## Licence

The code is under the MIT licence. The text of the manuscript (the markdown sections of the notebook) and its figures are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Both are in [LICENSE](LICENSE). The dataset on Zenodo is licensed in the same way: CC BY 4.0, and MIT for the code in it. The icons in `drawings/icons/` are from Lucide (ISC/MIT) and EOS Icons (MIT), see the licence files there.

Bug reports and questions are welcome as issues.

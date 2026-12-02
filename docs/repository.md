# Repository

| Path | Content |
|:--|:--|
| [`src/`](../src/) | kernels and command line |
| [`include/chps/`](../include/chps/) | interfaces |
| [`tests/`](../tests/) | tests |
| [`scripts/`](../scripts/) | data preparation and trees |
| [`bench/`](../bench/) | benchmarks producing `results/` |
| [`results/`](../results/) | measurement tables |
| [`notebooks/`](../notebooks/) | analysis notebook, uses `python/` plotting helpers |
| [`report/`](../report/) | LaTeX report and summary, uses `figures/` |

## Rebuild the notebook, figures and PDFs

Needs Python 3.11, Tectonic, and `pdftocairo` (Poppler) to convert the TikZ diagrams (NvPD, eWFA-GPU, solver choice) to SVG.

```bash
python3.11 -m venv .venv-figures
. .venv-figures/bin/activate
python -m pip install -r notebooks/requirements.txt
python report/figures/phylograms.py
python report/figures/render_decision.py
python -m jupyter nbconvert --to notebook --execute --inplace notebooks/profil_nvpd.ipynb
(cd report && tectonic rapport.tex && tectonic tldr.tex)
```

[Bibliography](../report/tex/references.bib)

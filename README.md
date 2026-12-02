<div align="center">

# NvPD

**Parallel edit distance for DNA, on CPU, GPU and clusters.**<br>
OpenMP, CUDA, Kokkos and MPI. Pairs, matrices, whole chromosomes.

</div>

`editdist` computes the global Levenshtein distance between two DNA sequences (unit cost for insertion, deletion, substitution). NvPD records the last occurrence of each symbol in the target, so all columns of a row can be computed in parallel ([Sadiq et al.](https://doi.org/10.1007/s10586-019-02962-w)). The repository holds the CPU and GPU solvers, their measurements on ROMEO, and tools that build phylogenetic trees from the distances.

## Quick start

Requires CMake ≥ 3.22, a C compiler, a C++20 compiler with OpenMP, and Python 3.

```bash
git clone https://github.com/wolf75222/nvpd-edit-distance.git
cd nvpd-edit-distance
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

Align two sequences:

```bash
printf '>alpha\nACGT\n>beta\nAGGT\n' > build/pair.fa
build/editdist pair --algorithm hirschberg --trace --input build/pair.fa
```

```json
{"distance":1, "cigar":"1=1X2=", ...}
```

## Highlights

| Setup | Result |
|:--|:--|
| GH200, 100 kb pairs, 10 % edits | `nvpd-hybrid-score` 68.82 ms vs 99.30 ms for WFA2 on one Grace core |
| 8 EPYC cores, 1 Mb pairs, 5 % edits | vectorised NvPD 14.79 s vs 196.86 s with anti-diagonals |
| HG002 chr1, two assembly revisions | 28.19 ms, 3.0–4.1× faster than WFA2 on one core |
| 768 CHM13 regions, 2 EPYC nodes | 294,528 pairs in 1.183 s, 85.2 % strong efficiency |

<div align="center">

[Build](docs/build.md) · [Usage](docs/usage.md) · [Algorithms](docs/algorithms.md) · [Human genomes](docs/human.md) · [CPU/GPU and MPI](docs/distributed.md) · [Profiling](docs/profiling.md) · [Repository](docs/repository.md)

[Full report](report/rapport.pdf) · [Short summary](report/tldr.pdf) · [Notebook](notebooks/profil_nvpd.ipynb) · [Figures](figures/montage.png) · [Results](results/README.md)

<br>

<sub>Papers: <a href="https://doi.org/10.1007/s10586-019-02962-w">NvPD</a> · <a href="https://doi.org/10.1093/bioinformatics/btw753">Edlib</a> · <a href="https://doi.org/10.1093/bioinformatics/btaa777">WFA</a> · <a href="https://doi.org/10.1093/bioinformatics/btad074">BiWFA</a> · <a href="https://doi.org/10.1093/bioinformatics/btad701">WFA-GPU</a> · <a href="https://doi.org/10.1093/bioinformatics/btaf112">QuickEd</a> · <a href="https://doi.org/10.4230/LIPIcs.WABI.2024.17">A*PA2</a> · <a href="report/tex/references.bib">All references</a></sub>

</div>

# Algorithms

Pick a solver with `--algorithm`.

| Solver or CMake option | What it does |
|:--|:--|
| `seq`, `diagonal`, `nvpd-omp` | Sequential DP, OpenMP anti-diagonals, or NvPD row by row. `--threads` sets the OpenMP team. |
| `edlib`, `wfa2`, `biwfa` | Edlib (Šošić & Šikić), bit-parallel. WFA2 (Marco-Sola et al.), wavefronts of increasing cost. BiWFA runs them from both ends. Both WFA variants accept `--trace`. |
| `nvpd-adaptive` | Score only. An edit bound limits NvPD columns; the band widens until it covers an optimal path. |
| `nvpd-split`, `nvpd-sparse` | Verified cuts spread fragments across cores. For scores, `nvpd-sparse` tries a wavefront bounded at 128 edits per large fragment, then falls back to BiWFA. Both rebuild the CIGAR from the initial split. |
| `packed-wfa` | Score on A/C/G/T. Bidirectional wavefront comparing 32 bases per 64-bit word. Falls back to BiWFA past 96 edits or on other symbols. |
| `banded`, `banded-trim` | Band widened until it covers the distance. `banded-trim` first strips the common prefix and suffix. |
| `hirschberg` | Path in linear memory. `--trace` also works with Edlib and, up to 20,000 bases per sequence, with `seq` and NvPD. |
| `-DCHPS_CUDA=ON` | `nvpd-cuda` and `nvpd-cuda-local`. Auto mode bounds the grid with a distance estimate. `nvpd-cuda-local` walks the dense grid with a halo per column block. |
| `-DCHPS_KOKKOS=ON` | `nvpd-kokkos`. Score mode keeps a team on CPU and fuses two rows on GPU. |
| `-DCHPS_MPI=ON` | `editdist-mpi`: `pair` splits one alignment across ranks, `pairs` handles consecutive FASTA pairs, `matrix` computes all pairwise distances. |
| `-DCHPS_QUICKED=ON` | `editdist-quicked`, scores checked against Edlib. |

## GPU hybrid

`nvpd-hybrid-score` picks the solver without knowing the edit rate. On the GH200, over fifteen new 100 kb pairs, it uses WFA2 on CPU at 2 and 5 % and NvPD on GPU at 10 %. At 5 %, the second bound lowers the mean from 72.96 to 28.36 ms. At 10 %, the hybrid takes 68.82 ms vs 99.30 ms for WFA2 on one Grace core. GPU alone at 1 Mb and 2 %: NvPD/WFA2 ratio 0.996 (95 % CI 0.986–1.007).

The `backend` field reports the chosen routine. If the GPU refuses a cooperative launch, it can fall back to the ordinary banded kernel.

```bash
build-gpu/editdist pair --algorithm nvpd-cuda-persistent --input build/pair.fa
build-gpu/editdist pair --algorithm nvpd-hybrid-score --input build/pair.fa
```

[Solver choice](../results/repeated/nvpd-launch/refinement/) · [Banded computation](../results/repeated/nvpd-focus/)

## CPU

On eight EPYC cores, vectorised NvPD scores two 1 Mb sequences at 5 % in 14.79 s on average, vs 196.86 s with anti-diagonals. [OpenMP runs](../results/romeo/completion-1m/paired/)

## Other aligners

A\*PA2 (Groot Koerkamp) combines SIMD block traversal with a remaining-cost heuristic. QuickEd (Doblas et al.) estimates a bound to rebuild the alignment in a bit-parallel band. If every optimal path leaves the band, the best reachable alignment can cost more. A separate read error at a bit-word edge affects two cases on EPYC; the adapter guards that edge, replays the path and widens the search if its cost differs from Edlib.

[Chromosome 21 comparison](../results/alternatives/human/README.md) · [Comparison with upstream QuickEd](../results/alternatives/README.md)

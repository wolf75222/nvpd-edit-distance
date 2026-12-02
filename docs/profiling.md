# Profiling

## NvPD on CPU (MAQAO)

On ROMEO, Spack provides MAQAO 2026.1.1 on EPYC and Grace. LProf finds the loops that take the cycles, CQA analyses their vector instructions.

In NvPD, eight neighbouring columns could read eight scattered scores. The AVX-512 kernel groups sixteen columns and picks their predecessors with in-register permutes. To time it on the chr21 windows:

```bash
python3 bench/hybrid/matrix/prepare.py
python3 bench/cpu/maqao/inputs.py build/hybrid-matrix/inputs build/editdist build/maqao/inputs
build/editdist pair --algorithm nvpd-omp --threads 4 --input build/maqao/inputs/near_32768.fa
```

On four EPYC 9654 cores, two homologous 100 kb windows go from 1.033 to 0.275 s, index construction included. Row over-alignment is experimental: on the second node it speeds up the kernel at 65,553 bases and slows it at 65,536. Slurm scripts reproduce the comparison and generate MAQAO HTML reports.

[Timings and protocol](../results/profile/maqao/dense/) · [Profiler captures](../results/profile/maqao/) · [MAQAO docs](https://www.maqao.org/documentation.html) · [Collection settings](../results/profile/maqao/versions/)

## CUDA tiles

`nvpd-cuda` uses the cost of a first alignment to bound the columns to visit. On four-letter inputs, its index encodes 32 columns with four masks and four positions. When the band is too wide it falls back to dense tiles.

| Option | Effect |
|:--|:--|
| `CHPS_CUDA_TILE_ROWS` | tile height (default 16) |
| `CHPS_CUDA_PACKED_MATCHES=ON` | four offsets packed in a 32-bit word; far occurrences are recovered at the start of each 256-column slice |

```bash
cmake -S . -B build-gpu -DCMAKE_BUILD_TYPE=Release -DCHPS_CUDA=ON \
  -DCMAKE_CUDA_ARCHITECTURES=90 -DCHPS_CUDA_TILE_ROWS=16 -DCHPS_CUDA_PACKED_MATCHES=ON
cmake --build build-gpu --parallel 8 --target editdist
build-gpu/editdist pair --algorithm nvpd-cuda-local --input build/pair.fa
```

A 524,288 bp GRCh38 window matches a CHM13 region with an extra 9,540 bp segment between two homologous blocks. At 16 rows per tile, packing cuts mean time from 1.878 to 1.461 s and GPU energy from 534.0 to 427.7 J per alignment (cumulative GPU counter). The Roofline model combines bandwidth from a reference copy with traffic estimated from tile geometry.

[Energy and profiles](../results/energy/gh200/) · [Traffic model](../results/roofline/gpu/)

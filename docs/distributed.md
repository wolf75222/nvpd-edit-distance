# CPU/GPU routing and MPI

## Split a matrix between CPU and GPU

On a CUDA node, `editdist-route` builds a symmetric global distance matrix. It estimates similarity from shared 15-mers. The prepare script downloads GRCh38 and CHM13 if its cache is empty.

```bash
cmake -S . -B build-route -DCMAKE_BUILD_TYPE=Release -DCHPS_CUDA=ON \
  -DCMAKE_CUDA_ARCHITECTURES=90 -DCHPS_CUDA_TILE_ROWS=16 -DCHPS_CUDA_PACKED_MATCHES=ON
cmake --build build-route --target editdist-route --parallel 4
python3 bench/hybrid/matrix/prepare.py
build-route/editdist-route --input build/hybrid-matrix/inputs/mixed.fa \
  --policy hybrid-share --threads 4 --warmups 1 --repeats 1 \
  --matrix build/hybrid-matrix/distances.tsv --decisions build/hybrid-matrix/decisions.tsv
```

| Policy | Behaviour |
|:--|:--|
| `hybrid-share` | WFA2 on CPU for close pairs; idle threads take some remaining pairs with Edlib while NvPD runs on GPU. |
| `hybrid-counts` | Also sends close pairs with a large symbol-count gap to Edlib. |

The CSV on stdout times the whole matrix, estimation included; FASTA reading and TSV writing are excluded.

- 28 pairs, two loci: 1.342 s with Edlib on four cores → 0.990 s with routing and fallback.
- 2,016 pairs, viral cohort: count-based choice between Edlib and WFA2, 2.433 → 2.241 s vs Edlib alone.

[Protocol](../results/hybrid/matrix-gh200/) · [Human windows](../results/hybrid/matrix-gh200/trials.csv) · [Viral matrix](../results/hybrid/matrix-gh200/composition/trials.csv)

## Grace multi-chip

CHM13 chr1–4, fragment solver, four cores on four Grace chips of one node. For 28.345 Gnt cumulative (sequences reused), speedup from one to four cores is 1.665; weak-scaling efficiency is 42.02 %.

On four cores of one chip, letting each core load its own chromosome cuts loading from 1.826 to 0.619 s and the 64 scores gain 1.42 ms. On cores 0 and 72 (two chips), the batch takes 0.683 s with local copies and 1.471 s reading from the neighbour chip.

End to end (FASTA reading and memory release included), a per-chip local copy pays off from 25 alignments. At 31 the gain is 73.1 ms (simultaneous 95 % CI 45.8–100.3 ms); at 64, 3.356 → 2.864 s.

[Local vs remote](../results/human/grace-scaling/interchip/) · [Scaling](../results/human/grace-scaling/) · [Placement](../results/human/grace-scaling/placement/) · [End to end](../results/human/grace-scaling/amortization/)

## Distributed human matrix (MPI)

Prepare CHM13 chr1 (see [Human genomes](human.md)), then extract 768 disjoint regions of 512–3,072 bp. The Slurm script books two 192-core EPYC nodes and runs the same matrix on one and two nodes. Put dependency archives in `deps/` and set `ROMEO_PROJECT` to your Slurm account.

```bash
python3 bench/mpi/chromosome/cohort.py data/human/chm13-panel/chr1.fa data/human/mpi-chr1
sbatch -A "$ROMEO_PROJECT" bench/mpi/chromosome/run.sbatch data/human/mpi-chr1
```

Inside a two-node allocation: 24 Open MPI ranks per node, eight OpenMP workers per rank (384 physical cores), static, work-stealing and length-weighted Hilbert schedules.

```bash
cmake -S . -B build-mpi -DCMAKE_BUILD_TYPE=Release -DCHPS_MPI=ON
cmake --build build-mpi --parallel 8 --target editdist-mpi
for policy in static steal hilbert-weighted; do
  mpirun -n 48 --map-by ppr:24:node:PE=8 --bind-to core build-mpi/editdist-mpi matrix \
    --input data/human/mpi-chr1/chr1.fa --algorithm nvpd-indexed --threads 8 \
    --workers openmp --schedule "$policy" --grain 4 --length-bound 1 > "build/${policy}.tsv"
done
```

With `--length-bound 1`, if the longer sequence is at least 3× the shorter, containment is tested first; on success the distance is the length difference. It resolves 39,679 of 294,528 pairs. On 384 cores with weighted Hilbert order, it takes WFA2 from 1.2931 ± 0.0021 to 1.0742 ± 0.0053 s and Edlib from 0.1680 ± 0.0006 to 0.1645 ± 0.0007 s.

`--schedule hilbert` and `--schedule cyclic` give unweighted Hilbert and cyclic distribution. With `-DCHPS_KOKKOS=ON` and Kokkos/OpenMP, `--workers kokkos` runs workers through Kokkos.

Indexed NvPD with work stealing on Kokkos workers: 2.015 s on one node, 1.183 s on two (85.2 % strong efficiency). OpenMP/Kokkos time ratio on two nodes: 1.0009 (95 % CI 0.9962–1.0056).

[Campaign](../results/mpi/chromosome/) · [768 regions](../results/mpi/chromosome/839322/trials.csv) · [OpenMP vs Kokkos](../results/mpi/chromosome/workers/)

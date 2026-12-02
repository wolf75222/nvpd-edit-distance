# Human genomes

## Whole chromosomes (HG002)

HG002 v1.1 and v1.2 give four whole-chromosome pairs of 44 to 252 Mb. The script extracts chromosomes from the FASTA and applies the VCF variants to the first version to check it reproduces the second.

```bash
python3 bench/cpu/chromosome-dispatch/prepare.py data/human/hg002
for chrom in chr1_MATERNAL chr1_PATERNAL chr21_MATERNAL chr21_PATERNAL; do
  cat "data/human/hg002/${chrom}.v1.1.fa" "data/human/hg002/${chrom}.v1.2.fa" > "build/${chrom}.fa"
  build/editdist pair --algorithm nvpd-sparse --threads 8 --input "build/${chrom}.fa"
done
```

| Chromosome | Maternal | Paternal |
|:--|--:|--:|
| chr1 | 54 edits | 111 edits |
| chr21 | 6 edits | 15 edits |

On one EPYC 9654 core, `nvpd-sparse` is 3.03–4.05× faster than WFA2. chr1 maternal scores in 28.19 ± 0.06 ms with a mean peak RSS of 477 MiB. chr21 paternal has 2,300,690 `N` in each version. On chr1 paternal, keeping already-aligned ends cuts the fragment solver from 21.07 to 10.76 ms.

[HG002 data](https://github.com/marbl/HG002) · [Five blocks per configuration](../results/human/chromosome-dispatch/) · [Flanks](../results/human/chromosome-dispatch/flanks/)

## CHM13 v1.0 vs v1.1

18 whole chromosomes. On chr1 the path has 176 edits: 11.81 ms with fragments on eight cores vs 183.11 ms for WFA2 on one core. The memory-page benchmark separates a single alignment from a series reusing the sequences.

```bash
python3 scripts/datasets/chm13_panel.py --cache build/t2t-cache --out data/human/chm13-panel
build/editdist pair --algorithm nvpd-split --threads 8 --trace --input data/human/chm13-panel/chr1.fa
```

[Chromosome CIGARs](../results/trace/chromosomes/) · [4 KiB vs 2 MiB pages](../results/profile/huge-pages/839316/)

## 1000 Genomes cohort

Both haplotypes of 512 phase 3 individuals in a 32,768 bp window of chr21 (GRCh37): 1,024 haplotypes, 523,776 pairs, 386 distinct sequences. `--unique` aligns the 74,305 distinct pairs and restores the matrix in the original order. For $u$ sequences, `editdist matrix` stores $u(u-1)/2$ scores and writes both halves of the TSV.

```bash
python3.12 -m venv build/phase3-env
build/phase3-env/bin/python -m pip install pysam==0.24.1
build/phase3-env/bin/python bench/cpu/packed-cohort/prepare.py data/human/phase3-window
build/editdist matrix --algorithm packed-wfa --unique --threads 8 \
  --input data/human/phase3-window/cohort.fa > build/phase3.tsv
```

On 64 EPYC cores:

| Solver | Full matrix | Deduplicated |
|:--|--:|--:|
| 2-bit bidirectional wavefront | 56.31 ± 0.32 ms | 17.94 ± 0.33 ms |
| Byte wavefront | 54.51 ± 0.03 ms | |
| WFA2 | 74.24 ± 0.26 ms | 17.61 ± 0.12 ms |
| Edlib | 5.712 ± 0.002 s | |

Deduplicated times include restoring duplicates. Across five paired blocks, 2-bit minus WFA2 is +0.33 ms (95 % CI −0.09 to +0.76 ms).

[Manifest and protocol](../results/human/packed-cohort/) · [Fixed-load runs](../results/human/packed-cohort/trials-64.csv) · [Hardware counters](../results/human/packed-pmu/counters.csv)

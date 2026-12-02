# Usage

`build/editdist --help` lists all modes and options.

## Align a pair

The two sequences differ by one substitution at position 2.

```bash
printf '>alpha\nACGT\n>beta\nAGGT\n' > build/pair.fa
build/editdist pair --algorithm nvpd-omp --threads 4 --input build/pair.fa
build/editdist pair --algorithm hirschberg --trace --input build/pair.fa
```

Both print a JSON object with `"distance":1`. The second adds `"cigar":"1=1X2="` (match, mismatch, two matches).

| Field | Meaning |
|:--|:--|
| `seconds` | alignment time, after FASTA parsing |
| `peak_rss_kib` | process peak memory, KiB |
| `device_bytes` | explicit GPU buffers |

`pair` expects two FASTA records. The first word of each header is the identifier and must be unique. Case is ignored and IUPAC symbols are compared literally: `N` vs `N` costs 0, `N` vs `A` costs 1.

For FASTA files with fixed line width, index them with `samtools faidx`. `--fai` uses the indexed lengths to reserve memory before reading:

```bash
samtools faidx build/pair.fa
build/editdist pair --algorithm biwfa --trace --input build/pair.fa --fai build/pair.fa.fai
```

## Distance matrix and trees

```bash
cp build/pair.fa build/batch.fa
printf '>gamma\nTTTT\n' >> build/batch.fa
build/editdist matrix --algorithm edlib --input build/batch.fa > build/distances.tsv
python3 scripts/phylogeny/tree.py build/distances.tsv --method upgma --out build/upgma.nwk
python3 scripts/phylogeny/tree.py build/distances.tsv --method nj --out build/nj.nwk
```

The TSV keeps identifiers on rows and columns. `gamma` is 3 edits from both others, so UPGMA joins `alpha` and `beta` first.

### SARS-CoV-2 cohort

Wuhan-Hu-1 plus nine complete genomes from each of seven lineages: 64 versioned accessions. With NCBI `datasets` installed, `python3 scripts/datasets/ncbi_sars.py` rebuilds the FASTA in `data/sars/cohort.fa`. The repository stores the 2,016 distances and both trees.

A fixed band of half-width 323 overestimates two distances (5 and 19 edits), yet the Robinson–Foulds distance to the reference tree is 0 for both UPGMA and NJ.

On 32 EPYC cores, splitting matrix rows takes Edlib from 1.645 to 0.343 s and WFA2 from 3.616 to 0.775 s. For the NvPD/BiWFA hybrid, a letter-count filter cuts kernel time from 584 to 448 ms. WFA-GPU (Aguado-Puig et al.) sends 15 pairs to the GPU and 2,001 to WFA2 on CPU: 6.844 s vs 6.874 s for WFA2 alone with four CPU workers, the 95 % CI of the ratio covers 1.

[Data and manifests](../data/README.md) · [SARS-CoV-2 and φX174 matrices](../results/phylogeny/README.md) · [Band sensitivity](../results/phylogeny/sensitivity/README.md) · [ROMEO timings](../results/phylogeny/sars-romeo/README.md) · [Filter ablation](../results/phylogeny/sars-ablation/README.md) · [WFA-GPU](../results/wfa-gpu/README.md)

## Synthetic pairs and benchmarks

Generate a 5,000 bp reference, apply 5 % edits, time two solvers:

```bash
python3 scripts/datasets/synthetic.py --lengths 5000 --rates 0.05 --pairs 1 --out build/synthetic
python3 bench/campaign/run.py --binary build/editdist --manifest build/synthetic/manifest.tsv \
  --target cpu --algorithms seq nvpd-omp --threads 1 4 --trials 3 --output build/runs.csv
python3 bench/campaign/summarize.py build/runs.csv > build/summary.csv
```

The TSV manifest records the FASTA path, seed, lengths and per-operation counts. With the default seed (2026), all nine runs give distance 245 for 250 injected edits. Use a new `--output` name to rerun.

Without options the generator writes 60 pairs to `data/synthetic/`: uniform A/C/G/T references of 5 k, 20 k, 100 k and 1 M nt, five pairs per length at 2, 5 and 10 %. Positions are drawn without replacement, each edit type with probability 1/3. At 1 Mnt the sequential baseline uses the first pair of each rate. `python3 bench/campaign/check_course_corpus.py` regenerates the FASTA and checks hashes and archived scores.

The summary reports median time and speedup over sequential on the same pair. For dense methods, throughput is $mn/(10^9 T)$ GCUPS. Repeated measurements in the report use warmed processes and give means, standard deviations and confidence intervals.

[Synthetic manifest](../data/synthetic/manifest.tsv) · [ROMEO campaigns](../results/romeo/README.md) · [Slurm on ROMEO](../bench/README.md) · [Repeated measurements](../results/repeated/README.md)

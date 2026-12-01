# Permutation-Based Inference for Benford's Law under Skewed Generalized Error Distributions

[![Cite (BibTeX)](https://img.shields.io/badge/Cite-BibTeX-blue)](https://github.com/mevalerio/Piscopo_et_al_2026_NPC_Benford/releases/latest/download/citation.bib) [![DOI](https://img.shields.io/badge/DOI-10.1007%2Fs00362--026--01970--4-blue)](https://doi.org/10.1007/s00362-026-01970-4)

Code and simulation output to reproduce the results of:

> Piscopo G., Ficcadenti V., Giacalone M., Longobardi M. (2026). Permutation-Based Inference for
> Benford's Law under Skewed Generalized Error Distributions. *Statistical Papers*.
> https://doi.org/10.1007/s00362-026-01970-4

If you use this code or the simulation output, please cite the article (see [How to cite](#how-to-cite)).

## Contents

| File | Purpose |
|------|---------|
| `benford_sged_unified.R` | Full Monte Carlo simulation: draws SGED samples, computes chi-square, MAD and the NPC global test, and writes the raw results, all tables and all heatmaps |
| `regenerate_tables.R` | Rebuilds the tables from the archived raw results in a few minutes, without rerunning the simulation |
| `citation.bib` | BibTeX entry for the article |
| `check_replication.R` | Reruns five replications of one grid cell and checks them against the archive (a few minutes) |
| `outputs/raw/sged_benford_unified.csv.xz` | Raw output of the simulation reported in the article: 400 grid cells × 1,000 replications = 400,000 rows, 44 columns |
| `outputs/tables/`, `outputs/figures/` | Tables 2–10 and Figures 3–11 of the article, as produced by the code |

The raw output is compressed with xz (79 MB; 296 MB uncompressed). R reads it directly with
`read.csv()`. SHA-256 of the uncompressed file:
`1a4c7df30b463545df75b33aaeeaf407ea0f043a7dd9ebfc4ffdd88a6034a50b`.

## Requirements

- R (≥ 4.0) with `fGarch`, `xtable` and `nortest` (installed automatically if missing); `parallel` is part of base R.
- pdfLaTeX with PGFPlots, only to compile the LaTeX tables and heatmaps.

## Simulation design

| Component | Value | Command-line argument |
|-----------|-------|-----------------------|
| Shape grid ν | 0.25, 0.50, …, 5.00 (20 values) | `p_values` |
| Skewness grid ξ | 0.25, 0.50, …, 5.00 (20 values) | `xis` |
| Sample size per replication | n = 10,000 | `n` |
| Replications per cell | R = 1,000 | `repetitions` |
| Null resamples per test | B = 500 | `n_perm` |
| Master seed | 20240926 | `seed` |
| Location and scale | (μ, σ) = (0, 1) | fixed in the script |

The shape argument is called `p_values` and the skewness argument `xis`. The script falls back to
its small default grid for any argument name it does not recognise.

## How to reproduce the results

### 1. Tables from the archived output (minutes)

```bash
Rscript regenerate_tables.R outdir=outputs
```

This reads `outputs/raw/sged_benford_unified.csv.xz` and rewrites the tables in `outputs/tables/`.

### 2. Check that the simulation reproduces the archive (minutes)

```bash
Rscript check_replication.R
```

The script reruns replications 1–5 of the cell (ξ, ν) = (0.25, 0.25) and reports which
random-number generator setting (`rng_kind`, see below) reproduces the first five rows of the
archive exactly.

### 3. Full rerun of the simulation (many hours)

Use the `rng_kind` value reported in step 2, and write to a new folder so that the archived
outputs are not overwritten:

```bash
Rscript benford_sged_unified.R n=10000 repetitions=1000 n_perm=500 seed=20240926 \
  p_values=0.25,0.5,0.75,1,1.25,1.5,1.75,2,2.25,2.5,2.75,3,3.25,3.5,3.75,4,4.25,4.5,4.75,5 \
  xis=0.25,0.5,0.75,1,1.25,1.5,1.75,2,2.25,2.5,2.75,3,3.25,3.5,3.75,4,4.25,4.5,4.75,5 \
  test_mode=FALSE rng_kind=<value from step 2> outdir=outputs_replication
```

Add `cores=k` to set the number of parallel workers. With `rng_kind` set explicitly, the number of
cores does not affect the results, because every replication is seeded individually.

The files correspond to the article as follows:

| Article | File |
|---------|------|
| Tables 2–4 | `tables/ranking_comparison_{first,second,joint}_digit.tex` |
| Table 5 | `tables/best_parameter_combinations_npc.tex` |
| Tables 6–8 | `tables/{first,second,joint}_digit_summary.tex` |
| Table 9 | `tables/best_parameter_combinations_npc_comparison.tex` |
| Table 10 | `tables/best_parameter_combinations_chi_square_comparison.tex` |
| Figures 3–5 | `figures/heatmap_combined_{first,second,joint}_digit.tex` |
| Figures 6–8 | `figures/heatmap_combined_{first,second,joint}_digit_positive.tex` |
| Figures 9–11 | `figures/heatmap_combined_{first,second,joint}_digit_negative.tex` |

## Seeds and random-number generation

Each replication has its own seed, derived from the master seed and a stream ID:

```
stream_id = (grid_index - 1) * repetitions + replication
rep_seed  = ((seed + stream_id * 10007) mod 2147483646) + 1
```

Grid cells are ordered by ξ and then by ν, so `grid_index` runs from 1 for (0.25, 0.25) to 400
for (5.00, 5.00).

The generator kind used by `set.seed(rep_seed)` depends on how the script runs:

- `rng_kind=auto` (default): L'Ecuyer-CMRG when the script runs on one core or with forked
  workers (Linux, macOS), but R's default Mersenne-Twister on Windows with more than one core,
  because the PSOCK worker processes do not inherit the `RNGkind()` call made in the main session.
- `rng_kind=lecuyer` or `rng_kind=mt`: forces that generator on every platform.

To reproduce the archived numbers exactly on any operating system, use the `rng_kind` value
reported by `check_replication.R`. With the other setting you obtain an independent Monte Carlo
replication of the same design, which agrees with the article up to Monte Carlo error.

## Implementation notes

- **Benford null resampling.** For the NPC test, each null replicate draws one joint
  first-two-digit count table (90 cells) from the Benford multinomial distribution, using the
  sample size of the context being tested (all, positive or negative observations). The first-
  and second-digit counts are derived from that same table, which preserves the dependence
  between the three digit rules. The per-rule p-values in Tables 6–8 come from separate
  multinomial draws for each rule.
- **NPC p-values.** The observed partial p-values are (#{T*_b ≥ T_obs} + 1)/(B + 1). The partial
  p-values of each simulated replicate b are (#{b′: T*_b′ ≥ T*_b} + 1)/(B + 1), where the count
  over b′ includes b itself. The global p-value is (#{T_NPC*_b ≥ T_NPC,obs} + 1)/(B + 1), so its
  smallest possible value is 1/501.
- **Ties in the NPC rankings.** In the combined sample, 397 of the 400 cells have a median global
  p-value equal to the Monte Carlo floor 1/501. Below rank 3, the order of rows in Tables 5 and 9
  is the order in which tied cells were stored, not a ranking.

## How to cite

Click the **Cite (BibTeX)** badge above to download [`citation.bib`](citation.bib), or copy the entry below:

```bibtex
@article{Piscopo2026Benford,
  author  = {Piscopo, Gianfranco and Ficcadenti, Valerio and Giacalone, Massimiliano and Longobardi, Maria},
  title   = {Permutation-Based Inference for {Benford's} Law under Skewed Generalized Error Distributions},
  journal = {Statistical Papers},
  year    = {2026},
  doi     = {10.1007/s00362-026-01970-4},
  url     = {https://doi.org/10.1007/s00362-026-01970-4}
}
```

GitHub also offers a "Cite this repository" button, based on `CITATION.cff`.

## Contact

Valerio Ficcadenti, London South Bank University (ficcadv2@lsbu.ac.uk).

# CS 466 Final Project: Global Sequence Alignment

This project turns the proposal into an executable benchmark suite for three workstreams:

1. Algorithm reproduction
2. Algorithm optimization
3. Comparative analysis

The initial implementation focuses on exact global alignment methods that are realistic to complete and analyze well:

- `Needleman-Wunsch`: full dynamic programming with traceback
- `Hirschberg`: exact global alignment with linear-space reconstruction
- `Banded Needleman-Wunsch`: a practical optimization for similar sequences

## Why these datasets

The project uses three complementary dataset families:

- `Synthetic DNA/protein pairs`
  - Best for controlled scaling studies
  - Lets us vary sequence length, substitution rate, and indel rate
  - Useful for runtime and memory curves
- `HOMSTRAD`
  - Structure-derived protein family alignments
  - Good primary benchmark for biologically meaningful global alignment
  - Suitable for extracting pairwise sequence pairs from trusted family alignments
- `SABmark`
  - Harder benchmark with low-similarity examples
  - Useful for testing where practical optimizations begin to fail or degrade

`BAliBASE` is kept as an optional extension. It is strong for reference alignments, but HOMSTRAD and SABmark are a cleaner fit for the first pass of pairwise global-alignment benchmarking.

## Project layout

- `src/cs466_alignment/algorithms.py`: alignment algorithms
- `src/cs466_alignment/datasets.py`: synthetic data generation and FASTA parsing
- `scripts/run_benchmarks.py`: synthetic benchmark runner
- `scripts/project_pair_from_alignment.py`: convert one aligned family into a pairwise FASTA
- `scripts/benchmark_pair.py`: benchmark one real sequence pair
- `scripts/prepare_homstrad_subset.py`: summarize HOMSTRAD and generate a benchmark subset
- `scripts/prepare_sabmark_subset.py`: download and prepare a SABmark subset
- `scripts/benchmark_pair_manifest.py`: benchmark a CSV manifest of real sequence pairs
- `data/README.md`: dataset selection and download notes
- `results/`: benchmark outputs

## Part 1: Algorithm reproduction

The reproduction section verifies that:

- `Needleman-Wunsch` and `Hirschberg` return the same optimal score
- alignments are valid for the same scoring model
- runtime and memory match the expected asymptotic trends

## Part 2: Algorithm optimization

The first optimization track includes:

- `Hirschberg` as an exact linear-space improvement over full-matrix traceback
- `Banded Needleman-Wunsch` as a practical speed optimization when two sequences are similar

This gives one exact optimization and one heuristic optimization, which makes the final analysis more interesting.

## Part 3: Comparative analysis

The benchmark scripts are designed to compare:

- correctness agreement
- runtime
- peak memory
- sensitivity to sequence length
- sensitivity to mutation and indel rates

## Quick start

From this directory:

```bash
python3 scripts/run_benchmarks.py --lengths 100 300 600 --pairs-per-setting 3
```

The script writes CSV results to `results/`.

## HOMSTRAD workflow

Prepare a real-data subset:

```bash
python3 scripts/prepare_homstrad_subset.py --max-families 10
```

This writes:

- `data/homstrad/homstrad_summary.csv`
- `data/homstrad/selected_pairs.csv`
- projected pair FASTA files under `data/homstrad/pairs/`

Benchmark the selected real pairs:

```bash
python3 scripts/benchmark_pair_manifest.py \
  --manifest data/homstrad/selected_pairs.csv \
  --output results/homstrad_benchmark.csv
```

## SABmark workflow

Prepare a harder benchmark subset:

```bash
python3 scripts/prepare_sabmark_subset.py
```

This writes:

- `data/sabmark/sabmark_summary.csv`
- `data/sabmark/selected_pairs.csv`
- projected pair FASTA files under `data/sabmark/pairs/`

Benchmark the selected SABmark pairs:

```bash
python3 scripts/benchmark_pair_manifest.py \
  --manifest data/sabmark/selected_pairs.csv \
  --output results/sabmark_benchmark.csv
```

## Bandwidth sweep

Evaluate the speed and accuracy trade-off for banded dynamic programming:

```bash
python3 scripts/bandwidth_sweep.py \
  --manifest data/homstrad/selected_pairs.csv \
  --output results/homstrad_bandwidth_sweep.csv
```

You can run the same script on `data/sabmark/selected_pairs.csv` to compare how the heuristic behaves on a harder benchmark set.

## Report figures

Generate the figures used in the LaTeX report:

```bash
python3 scripts/generate_report_figures.py
```

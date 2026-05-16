# Dataset plan

## Selected datasets

### 1. Synthetic benchmark pairs

Use synthetic data as the main controlled benchmark source.

Recommended settings:

- Sequence lengths: `100, 300, 600, 1000, 2000`
- Alphabets:
  - DNA: `ACGT`
  - Protein: 20 amino acids
- Substitution rates: `0.02, 0.05, 0.10, 0.20`
- Indel rates: `0.00, 0.02, 0.05, 0.10`

Why this matters:

- isolates scaling behavior
- makes the banded heuristic easy to stress-test
- gives enough diversity for reproducible plots

### 2. HOMSTRAD

Use HOMSTRAD as the primary real benchmark.

Why:

- structure-derived reference alignments
- homologous protein families are a natural fit for global alignment
- easier to explain in the report than using raw PDB alone

Suggested use:

- pick `20-40` families
- extract `2-5` pairwise sequence pairs per family
- cover short, medium, and longer proteins

### 3. SABmark

Use SABmark as the hard benchmark.

Why:

- includes difficult low-similarity cases
- makes the comparison more interesting than only using easy homologs
- useful for showing where heuristics become less reliable

Suggested use:

- sample from both `superfamily` and `twilight` subsets
- derive pairwise benchmarks from the same reference sets

Practical note:

- some SABmark-style aligned FASTA files use `.` as the gap character instead of `-`
- the project loader normalizes `.` to `-` automatically during parsing

## Optional extension

### BAliBASE

Good optional extension if you want one more benchmark family with curated reference alignments, especially for challenging alignment artifacts such as terminal extensions.

## Recommended experiment split

- `Reproduction`: synthetic + a small HOMSTRAD subset
- `Optimization`: synthetic data with varying similarity, where banded DP can help
- `Comparative analysis`: synthetic + HOMSTRAD + SABmark

## Notes on real-data preprocessing

For pairwise global alignment benchmarking:

1. Load reference alignment families
2. Remove all-gap columns for the chosen sequence pair
3. Recover each unaligned sequence
4. Run the alignment algorithm on the unaligned sequences
5. Compare score, runtime, memory, and optionally alignment agreement to the reference pairwise projection

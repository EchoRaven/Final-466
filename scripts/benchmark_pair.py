from __future__ import annotations

import argparse
import csv
import math
import sys
import tracemalloc
from pathlib import Path
from time import perf_counter

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = PROJECT_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from cs466_alignment.algorithms import (  # noqa: E402
    SimpleScoring,
    hirschberg,
    needleman_wunsch,
    needleman_wunsch_banded,
)
from cs466_alignment.datasets import read_fasta  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Benchmark one sequence pair from a FASTA file.")
    parser.add_argument("pair_fasta", type=Path)
    parser.add_argument("--match", type=int, default=1)
    parser.add_argument("--mismatch", type=int, default=-1)
    parser.add_argument("--gap", type=int, default=-2)
    parser.add_argument("--band-fraction", type=float, default=0.15)
    parser.add_argument(
        "--output",
        type=Path,
        default=PROJECT_ROOT / "results" / "pair_benchmark.csv",
    )
    return parser.parse_args()


def run_timed(callable_obj, *args, **kwargs):
    tracemalloc.start()
    start = perf_counter()
    result = callable_obj(*args, **kwargs)
    elapsed = perf_counter() - start
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return result, elapsed, peak_bytes


def main() -> None:
    args = parse_args()
    records = read_fasta(args.pair_fasta)
    if len(records) != 2:
        raise ValueError("pair_fasta must contain exactly two sequences")

    (_, seq1), (_, seq2) = records
    scoring = SimpleScoring(match=args.match, mismatch=args.mismatch, gap=args.gap)
    args.output.parent.mkdir(parents=True, exist_ok=True)

    base_result, elapsed, peak_bytes = run_timed(needleman_wunsch, seq1, seq2, scoring)
    rows = [
        {
            "algorithm": base_result.algorithm,
            "score": base_result.score,
            "identity": round(base_result.identity, 4),
            "runtime_seconds": elapsed,
            "peak_memory_bytes": peak_bytes,
            "exact": base_result.exact,
            "agrees_with_baseline": True,
        }
    ]

    h_result, elapsed, peak_bytes = run_timed(hirschberg, seq1, seq2, scoring)
    rows.append(
        {
            "algorithm": h_result.algorithm,
            "score": h_result.score,
            "identity": round(h_result.identity, 4),
            "runtime_seconds": elapsed,
            "peak_memory_bytes": peak_bytes,
            "exact": h_result.exact,
            "agrees_with_baseline": h_result.score == base_result.score,
        }
    )

    bandwidth = max(abs(len(seq1) - len(seq2)), math.ceil(max(len(seq1), len(seq2)) * args.band_fraction))
    b_result, elapsed, peak_bytes = run_timed(needleman_wunsch_banded, seq1, seq2, bandwidth, scoring)
    rows.append(
        {
            "algorithm": b_result.algorithm,
            "score": b_result.score,
            "identity": round(b_result.identity, 4),
            "runtime_seconds": elapsed,
            "peak_memory_bytes": peak_bytes,
            "exact": b_result.exact,
            "agrees_with_baseline": b_result.score == base_result.score,
        }
    )

    with open(args.output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote pair benchmark to {args.output}")


if __name__ == "__main__":
    main()

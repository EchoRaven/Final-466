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
    parser = argparse.ArgumentParser(description="Benchmark a CSV manifest of pair FASTA files.")
    parser.add_argument(
        "--manifest",
        type=Path,
        default=PROJECT_ROOT / "data" / "homstrad" / "selected_pairs.csv",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=PROJECT_ROOT / "results" / "homstrad_benchmark.csv",
    )
    parser.add_argument("--match", type=int, default=1)
    parser.add_argument("--mismatch", type=int, default=-1)
    parser.add_argument("--gap", type=int, default=-2)
    parser.add_argument("--band-fraction", type=float, default=0.15)
    return parser.parse_args()


def run_timed(callable_obj, *args, **kwargs):
    tracemalloc.start()
    start = perf_counter()
    result = callable_obj(*args, **kwargs)
    elapsed = perf_counter() - start
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return result, elapsed, peak_bytes


def load_pair(path: Path) -> tuple[str, str]:
    records = read_fasta(path)
    if len(records) != 2:
        raise ValueError(f"Expected 2 sequences in {path}, got {len(records)}")
    return records[0][1], records[1][1]


def main() -> None:
    args = parse_args()
    scoring = SimpleScoring(match=args.match, mismatch=args.mismatch, gap=args.gap)
    args.output.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, object]] = []
    with open(args.manifest, "r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        manifest_rows = list(reader)

    for manifest_row in manifest_rows:
        pair_path = Path(manifest_row["pair_fasta"])
        seq1, seq2 = load_pair(pair_path)

        base_result, elapsed, peak_bytes = run_timed(needleman_wunsch, seq1, seq2, scoring)
        rows.append(
            {
                "family": manifest_row["family"],
                "pair_id": manifest_row["pair_id"],
                "reference_identity": manifest_row["reference_identity"],
                "algorithm": base_result.algorithm,
                "length_seq1": len(seq1),
                "length_seq2": len(seq2),
                "score": base_result.score,
                "identity": round(base_result.identity, 4),
                "runtime_seconds": elapsed,
                "peak_memory_bytes": peak_bytes,
                "exact": base_result.exact,
                "agrees_with_baseline": True,
            }
        )

        h_result, elapsed, peak_bytes = run_timed(hirschberg, seq1, seq2, scoring)
        rows.append(
            {
                "family": manifest_row["family"],
                "pair_id": manifest_row["pair_id"],
                "reference_identity": manifest_row["reference_identity"],
                "algorithm": h_result.algorithm,
                "length_seq1": len(seq1),
                "length_seq2": len(seq2),
                "score": h_result.score,
                "identity": round(h_result.identity, 4),
                "runtime_seconds": elapsed,
                "peak_memory_bytes": peak_bytes,
                "exact": h_result.exact,
                "agrees_with_baseline": h_result.score == base_result.score,
            }
        )

        bandwidth = max(
            abs(len(seq1) - len(seq2)),
            math.ceil(max(len(seq1), len(seq2)) * args.band_fraction),
        )
        b_result, elapsed, peak_bytes = run_timed(
            needleman_wunsch_banded,
            seq1,
            seq2,
            bandwidth,
            scoring,
        )
        rows.append(
            {
                "family": manifest_row["family"],
                "pair_id": manifest_row["pair_id"],
                "reference_identity": manifest_row["reference_identity"],
                "algorithm": b_result.algorithm,
                "length_seq1": len(seq1),
                "length_seq2": len(seq2),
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

    print(f"Wrote {len(rows)} benchmark rows to {args.output}")


if __name__ == "__main__":
    main()

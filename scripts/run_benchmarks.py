from __future__ import annotations

import argparse
import csv
import math
import sys
import tracemalloc
from pathlib import Path
from statistics import mean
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
from cs466_alignment.datasets import generate_synthetic_pairs  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run synthetic global-alignment benchmarks.")
    parser.add_argument("--lengths", nargs="+", type=int, default=[100, 300, 600])
    parser.add_argument("--substitution-rates", nargs="+", type=float, default=[0.02, 0.10])
    parser.add_argument("--indel-rates", nargs="+", type=float, default=[0.00, 0.05])
    parser.add_argument("--pairs-per-setting", type=int, default=3)
    parser.add_argument("--alphabet", choices=["dna", "protein"], default="dna")
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--match", type=int, default=1)
    parser.add_argument("--mismatch", type=int, default=-1)
    parser.add_argument("--gap", type=int, default=-2)
    parser.add_argument("--band-fraction", type=float, default=0.15)
    parser.add_argument(
        "--output",
        type=Path,
        default=PROJECT_ROOT / "results" / "synthetic_benchmark.csv",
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
    args.output.parent.mkdir(parents=True, exist_ok=True)

    scoring = SimpleScoring(match=args.match, mismatch=args.mismatch, gap=args.gap)
    pairs = generate_synthetic_pairs(
        lengths=args.lengths,
        substitution_rates=args.substitution_rates,
        indel_rates=args.indel_rates,
        pairs_per_setting=args.pairs_per_setting,
        alphabet_name=args.alphabet,
        seed=args.seed,
    )

    rows: list[dict[str, object]] = []

    for pair in pairs:
        base_result, elapsed, peak_bytes = run_timed(needleman_wunsch, pair.seq1, pair.seq2, scoring)
        rows.append(
            {
                "pair_id": pair.pair_id,
                "algorithm": base_result.algorithm,
                "source": pair.source,
                "length_seq1": len(pair.seq1),
                "length_seq2": len(pair.seq2),
                "substitution_rate": pair.metadata["substitution_rate"],
                "indel_rate": pair.metadata["indel_rate"],
                "score": base_result.score,
                "identity": round(base_result.identity, 4),
                "runtime_seconds": elapsed,
                "peak_memory_bytes": peak_bytes,
                "exact": base_result.exact,
                "agrees_with_baseline": True,
                "status": "ok",
            }
        )

        hirschberg_result, elapsed, peak_bytes = run_timed(hirschberg, pair.seq1, pair.seq2, scoring)
        rows.append(
            {
                "pair_id": pair.pair_id,
                "algorithm": hirschberg_result.algorithm,
                "source": pair.source,
                "length_seq1": len(pair.seq1),
                "length_seq2": len(pair.seq2),
                "substitution_rate": pair.metadata["substitution_rate"],
                "indel_rate": pair.metadata["indel_rate"],
                "score": hirschberg_result.score,
                "identity": round(hirschberg_result.identity, 4),
                "runtime_seconds": elapsed,
                "peak_memory_bytes": peak_bytes,
                "exact": hirschberg_result.exact,
                "agrees_with_baseline": hirschberg_result.score == base_result.score,
                "status": "ok",
            }
        )

        bandwidth = max(abs(len(pair.seq1) - len(pair.seq2)), math.ceil(max(len(pair.seq1), len(pair.seq2)) * args.band_fraction))
        try:
            banded_result, elapsed, peak_bytes = run_timed(
                needleman_wunsch_banded,
                pair.seq1,
                pair.seq2,
                bandwidth,
                scoring,
            )
            rows.append(
                {
                    "pair_id": pair.pair_id,
                    "algorithm": banded_result.algorithm,
                    "source": pair.source,
                    "length_seq1": len(pair.seq1),
                    "length_seq2": len(pair.seq2),
                    "substitution_rate": pair.metadata["substitution_rate"],
                    "indel_rate": pair.metadata["indel_rate"],
                    "score": banded_result.score,
                    "identity": round(banded_result.identity, 4),
                    "runtime_seconds": elapsed,
                    "peak_memory_bytes": peak_bytes,
                    "exact": banded_result.exact,
                    "agrees_with_baseline": banded_result.score == base_result.score,
                    "status": "ok",
                }
            )
        except ValueError as error:
            rows.append(
                {
                    "pair_id": pair.pair_id,
                    "algorithm": "needleman_wunsch_banded",
                    "source": pair.source,
                    "length_seq1": len(pair.seq1),
                    "length_seq2": len(pair.seq2),
                    "substitution_rate": pair.metadata["substitution_rate"],
                    "indel_rate": pair.metadata["indel_rate"],
                    "score": "",
                    "identity": "",
                    "runtime_seconds": "",
                    "peak_memory_bytes": "",
                    "exact": False,
                    "agrees_with_baseline": False,
                    "status": f"failed: {error}",
                }
            )

    fieldnames = list(rows[0].keys())
    with open(args.output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} benchmark rows to {args.output}")

    for algorithm in sorted({row["algorithm"] for row in rows if row["status"] == "ok"}):
        matching_rows = [row for row in rows if row["algorithm"] == algorithm and row["status"] == "ok"]
        avg_runtime = mean(float(row["runtime_seconds"]) for row in matching_rows)
        avg_memory_mb = mean(float(row["peak_memory_bytes"]) for row in matching_rows) / (1024 * 1024)
        agreement_rate = mean(1.0 if row["agrees_with_baseline"] else 0.0 for row in matching_rows)
        print(
            f"{algorithm:26s} "
            f"avg_runtime={avg_runtime:.4f}s "
            f"avg_peak_memory={avg_memory_mb:.2f}MB "
            f"agreement={agreement_rate:.2%}"
        )


if __name__ == "__main__":
    main()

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
    needleman_wunsch,
    needleman_wunsch_banded,
)
from cs466_alignment.datasets import read_fasta  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Sweep band widths for banded Needleman-Wunsch on a manifest of pairs."
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        required=True,
        help="CSV manifest with pair_fasta and metadata columns.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Output CSV path for sweep results.",
    )
    parser.add_argument(
        "--band-fractions",
        nargs="+",
        type=float,
        default=[0.02, 0.05, 0.10, 0.15, 0.25, 0.50, 1.00],
    )
    parser.add_argument("--match", type=int, default=1)
    parser.add_argument("--mismatch", type=int, default=-1)
    parser.add_argument("--gap", type=int, default=-2)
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
        raise ValueError(f"Expected exactly 2 sequences in {path}, got {len(records)}")
    return records[0][1], records[1][1]


def main() -> None:
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    scoring = SimpleScoring(match=args.match, mismatch=args.mismatch, gap=args.gap)

    with open(args.manifest, "r", encoding="utf-8") as handle:
        manifest_rows = list(csv.DictReader(handle))

    rows: list[dict[str, object]] = []
    for manifest_row in manifest_rows:
        pair_path = Path(manifest_row["pair_fasta"])
        seq1, seq2 = load_pair(pair_path)
        baseline, baseline_time, baseline_memory = run_timed(needleman_wunsch, seq1, seq2, scoring)
        total_length = len(seq1) + len(seq2)

        rows.append(
            {
                "family": manifest_row["family"],
                "pair_id": manifest_row["pair_id"],
                "reference_identity": manifest_row["reference_identity"],
                "algorithm": "needleman_wunsch",
                "band_fraction": "",
                "bandwidth": "",
                "length_seq1": len(seq1),
                "length_seq2": len(seq2),
                "total_length": total_length,
                "score": baseline.score,
                "score_delta_vs_baseline": 0,
                "identity": round(baseline.identity, 4),
                "runtime_seconds": baseline_time,
                "peak_memory_bytes": baseline_memory,
                "agrees_with_baseline": True,
                "status": "ok",
            }
        )

        for band_fraction in args.band_fractions:
            bandwidth = max(
                abs(len(seq1) - len(seq2)),
                math.ceil(max(len(seq1), len(seq2)) * band_fraction),
            )
            try:
                result, elapsed, peak_bytes = run_timed(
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
                        "algorithm": "needleman_wunsch_banded",
                        "band_fraction": band_fraction,
                        "bandwidth": bandwidth,
                        "length_seq1": len(seq1),
                        "length_seq2": len(seq2),
                        "total_length": total_length,
                        "score": result.score,
                        "score_delta_vs_baseline": result.score - baseline.score,
                        "identity": round(result.identity, 4),
                        "runtime_seconds": elapsed,
                        "peak_memory_bytes": peak_bytes,
                        "agrees_with_baseline": result.score == baseline.score,
                        "status": "ok",
                    }
                )
            except ValueError as error:
                rows.append(
                    {
                        "family": manifest_row["family"],
                        "pair_id": manifest_row["pair_id"],
                        "reference_identity": manifest_row["reference_identity"],
                        "algorithm": "needleman_wunsch_banded",
                        "band_fraction": band_fraction,
                        "bandwidth": bandwidth,
                        "length_seq1": len(seq1),
                        "length_seq2": len(seq2),
                        "total_length": total_length,
                        "score": "",
                        "score_delta_vs_baseline": "",
                        "identity": "",
                        "runtime_seconds": "",
                        "peak_memory_bytes": "",
                        "agrees_with_baseline": False,
                        "status": f"failed: {error}",
                    }
                )

    with open(args.output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} sweep rows to {args.output}")


if __name__ == "__main__":
    main()

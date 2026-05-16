from __future__ import annotations

import argparse
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = PROJECT_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from cs466_alignment.datasets import pairwise_projection_from_aligned_fasta  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Project a pair of sequences out of an aligned FASTA family."
    )
    parser.add_argument("alignment_fasta", type=Path)
    parser.add_argument("first_index", type=int)
    parser.add_argument("second_index", type=int)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    pair = pairwise_projection_from_aligned_fasta(
        args.alignment_fasta,
        args.first_index,
        args.second_index,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)

    with open(args.output, "w", encoding="utf-8") as handle:
        handle.write(f">{pair.pair_id}_seq1\n{pair.seq1}\n")
        handle.write(f">{pair.pair_id}_seq2\n{pair.seq2}\n")

    print(f"Wrote pairwise FASTA to {args.output}")
    print(f"Lengths: {len(pair.seq1)} vs {len(pair.seq2)}")


if __name__ == "__main__":
    main()

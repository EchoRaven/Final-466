from __future__ import annotations

import argparse
import csv
import statistics
import sys
import urllib.request
from dataclasses import dataclass
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = PROJECT_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from cs466_alignment.datasets import pairwise_projection_from_aligned_fasta, read_fasta  # noqa: E402


DEFAULT_GROUP_IDS = [10, 18, 29, 33, 37, 49, 60, 74, 88, 100, 113, 124, 132]


@dataclass
class SabmarkSummary:
    group_id: int
    path: Path
    num_sequences: int
    aligned_length: int
    min_ungapped_length: int
    max_ungapped_length: int
    median_ungapped_length: int


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download and prepare a SABmark superfamily subset."
    )
    parser.add_argument(
        "--group-ids",
        nargs="+",
        type=int,
        default=DEFAULT_GROUP_IDS,
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=PROJECT_ROOT / "data" / "sabmark" / "raw",
    )
    parser.add_argument(
        "--pairs-dir",
        type=Path,
        default=PROJECT_ROOT / "data" / "sabmark" / "pairs",
    )
    parser.add_argument(
        "--summary-output",
        type=Path,
        default=PROJECT_ROOT / "data" / "sabmark" / "sabmark_summary.csv",
    )
    parser.add_argument(
        "--pairs-output",
        type=Path,
        default=PROJECT_ROOT / "data" / "sabmark" / "selected_pairs.csv",
    )
    parser.add_argument(
        "--base-url",
        type=str,
        default="https://cb.csail.mit.edu/matt/sabmark/group{group_id}.fasta",
    )
    return parser.parse_args()


def download_group(group_id: int, base_url: str, output_dir: Path) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / f"group{group_id}.fasta"
    if output_path.exists():
        return output_path

    url = base_url.format(group_id=group_id)
    with urllib.request.urlopen(url) as response, open(output_path, "wb") as handle:
        handle.write(response.read())
    return output_path


def summarize_group(group_id: int, path: Path) -> SabmarkSummary:
    records = read_fasta(path)
    aligned_lengths = {len(seq) for _, seq in records}
    if len(aligned_lengths) != 1:
        raise ValueError(f"Inconsistent alignment lengths in {path}")

    ungapped_lengths = [len(seq.replace("-", "")) for _, seq in records]
    return SabmarkSummary(
        group_id=group_id,
        path=path,
        num_sequences=len(records),
        aligned_length=aligned_lengths.pop(),
        min_ungapped_length=min(ungapped_lengths),
        max_ungapped_length=max(ungapped_lengths),
        median_ungapped_length=int(statistics.median(ungapped_lengths)),
    )


def pair_identity_from_reference(seq1: str, seq2: str) -> float:
    comparable = 0
    matches = 0
    for a, b in zip(seq1, seq2):
        if a == "-" and b == "-":
            continue
        comparable += 1
        if a == b and a != "-":
            matches += 1
    return 0.0 if comparable == 0 else matches / comparable


def write_pair_fasta(output_path: Path, seq1_header: str, seq1: str, seq2_header: str, seq2: str) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as handle:
        handle.write(f">{seq1_header}\n{seq1}\n")
        handle.write(f">{seq2_header}\n{seq2}\n")


def main() -> None:
    args = parse_args()
    args.summary_output.parent.mkdir(parents=True, exist_ok=True)
    args.pairs_dir.mkdir(parents=True, exist_ok=True)

    summaries: list[SabmarkSummary] = []
    for group_id in args.group_ids:
        path = download_group(group_id, args.base_url, args.raw_dir)
        summaries.append(summarize_group(group_id, path))

    with open(args.summary_output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "group_id",
                "num_sequences",
                "aligned_length",
                "min_ungapped_length",
                "max_ungapped_length",
                "median_ungapped_length",
                "path",
            ],
        )
        writer.writeheader()
        for item in summaries:
            writer.writerow(
                {
                    "group_id": item.group_id,
                    "num_sequences": item.num_sequences,
                    "aligned_length": item.aligned_length,
                    "min_ungapped_length": item.min_ungapped_length,
                    "max_ungapped_length": item.max_ungapped_length,
                    "median_ungapped_length": item.median_ungapped_length,
                    "path": item.path,
                }
            )

    with open(args.pairs_output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "family",
                "pair_id",
                "first_index",
                "second_index",
                "length_seq1",
                "length_seq2",
                "reference_identity",
                "pair_fasta",
            ],
        )
        writer.writeheader()

        for item in summaries:
            records = read_fasta(item.path)
            candidate_pairs = [(0, 1)]
            if len(records) >= 3:
                candidate_pairs.append((0, 2))

            family_name = f"group{item.group_id}"
            for first_index, second_index in candidate_pairs:
                (_, aligned1) = records[first_index]
                (_, aligned2) = records[second_index]
                projected = pairwise_projection_from_aligned_fasta(item.path, first_index, second_index)
                pair_path = args.pairs_dir / f"{family_name}_{first_index}_{second_index}.fasta"
                write_pair_fasta(
                    pair_path,
                    projected.pair_id + "_seq1",
                    projected.seq1,
                    projected.pair_id + "_seq2",
                    projected.seq2,
                )
                writer.writerow(
                    {
                        "family": family_name,
                        "pair_id": projected.pair_id,
                        "first_index": first_index,
                        "second_index": second_index,
                        "length_seq1": len(projected.seq1),
                        "length_seq2": len(projected.seq2),
                        "reference_identity": round(pair_identity_from_reference(aligned1, aligned2), 4),
                        "pair_fasta": pair_path,
                    }
                )

    print(
        f"Wrote {len(summaries)} SABmark group summaries to {args.summary_output} and "
        f"{len(summaries) * 2} pair entries to {args.pairs_output}"
    )


if __name__ == "__main__":
    main()

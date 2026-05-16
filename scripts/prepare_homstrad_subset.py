from __future__ import annotations

import argparse
import csv
import math
import statistics
import sys
from dataclasses import dataclass
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SRC_ROOT = PROJECT_ROOT / "src"
if str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from cs466_alignment.datasets import (  # noqa: E402
    pairwise_projection_from_aligned_fasta,
    read_fasta,
)


@dataclass
class FamilySummary:
    family: str
    path: Path
    num_sequences: int
    aligned_length: int
    min_ungapped_length: int
    max_ungapped_length: int
    median_ungapped_length: int


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Summarize HOMSTRAD alignments and prepare a pairwise subset."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=PROJECT_ROOT / "data" / "homstrad" / "Homstrad",
    )
    parser.add_argument(
        "--summary-output",
        type=Path,
        default=PROJECT_ROOT / "data" / "homstrad" / "homstrad_summary.csv",
    )
    parser.add_argument(
        "--pairs-output",
        type=Path,
        default=PROJECT_ROOT / "data" / "homstrad" / "selected_pairs.csv",
    )
    parser.add_argument(
        "--pair-dir",
        type=Path,
        default=PROJECT_ROOT / "data" / "homstrad" / "pairs",
    )
    parser.add_argument("--max-families", type=int, default=12)
    parser.add_argument("--min-sequences", type=int, default=4)
    parser.add_argument("--min-median-length", type=int, default=80)
    parser.add_argument("--max-median-length", type=int, default=400)
    parser.add_argument("--max-aligned-length", type=int, default=800)
    return parser.parse_args()


def summarize_family(path: Path) -> FamilySummary:
    records = read_fasta(path)
    aligned_lengths = {len(seq) for _, seq in records}
    if len(aligned_lengths) != 1:
        raise ValueError(f"Alignment has inconsistent sequence lengths: {path}")

    ungapped_lengths = [len(seq.replace("-", "")) for _, seq in records]
    return FamilySummary(
        family=path.stem,
        path=path,
        num_sequences=len(records),
        aligned_length=aligned_lengths.pop(),
        min_ungapped_length=min(ungapped_lengths),
        max_ungapped_length=max(ungapped_lengths),
        median_ungapped_length=int(statistics.median(ungapped_lengths)),
    )


def choose_evenly_spaced(summaries: list[FamilySummary], max_families: int) -> list[FamilySummary]:
    if len(summaries) <= max_families:
        return summaries

    summaries = sorted(summaries, key=lambda item: (item.median_ungapped_length, item.family))
    chosen: list[FamilySummary] = []
    for idx in range(max_families):
        position = round(idx * (len(summaries) - 1) / (max_families - 1))
        chosen.append(summaries[position])

    deduped: dict[str, FamilySummary] = {item.family: item for item in chosen}
    if len(deduped) < max_families:
        for item in summaries:
            if item.family not in deduped:
                deduped[item.family] = item
            if len(deduped) == max_families:
                break
    return list(deduped.values())


def pair_identity_from_reference(seq1: str, seq2: str) -> float:
    if len(seq1) != len(seq2):
        raise ValueError("Aligned sequences must have the same length")

    comparable = 0
    matches = 0
    for a, b in zip(seq1, seq2):
        if a == "-" and b == "-":
            continue
        comparable += 1
        if a == b and a != "-":
            matches += 1
    return 0.0 if comparable == 0 else matches / comparable


def write_pair_fasta(output_path: Path, header1: str, seq1: str, header2: str, seq2: str) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8") as handle:
        handle.write(f">{header1}\n{seq1}\n")
        handle.write(f">{header2}\n{seq2}\n")


def main() -> None:
    args = parse_args()
    args.summary_output.parent.mkdir(parents=True, exist_ok=True)
    args.pair_dir.mkdir(parents=True, exist_ok=True)

    fasta_paths = sorted(args.input_dir.glob("*.faa"))
    summaries = [summarize_family(path) for path in fasta_paths]

    with open(args.summary_output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "family",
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
                    "family": item.family,
                    "num_sequences": item.num_sequences,
                    "aligned_length": item.aligned_length,
                    "min_ungapped_length": item.min_ungapped_length,
                    "max_ungapped_length": item.max_ungapped_length,
                    "median_ungapped_length": item.median_ungapped_length,
                    "path": item.path,
                }
            )

    filtered = [
        item
        for item in summaries
        if item.num_sequences >= args.min_sequences
        and args.min_median_length <= item.median_ungapped_length <= args.max_median_length
        and item.aligned_length <= args.max_aligned_length
    ]
    selected = choose_evenly_spaced(filtered, args.max_families)
    selected = sorted(selected, key=lambda item: (item.median_ungapped_length, item.family))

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

        for family in selected:
            records = read_fasta(family.path)
            candidate_pairs = [(0, 1)]
            if len(records) >= 3:
                candidate_pairs.append((0, 2))

            for first_index, second_index in candidate_pairs:
                (header1, aligned1) = records[first_index]
                (header2, aligned2) = records[second_index]
                projected = pairwise_projection_from_aligned_fasta(
                    family.path,
                    first_index,
                    second_index,
                )
                pair_filename = f"{family.family}_{first_index}_{second_index}.fasta"
                pair_path = args.pair_dir / pair_filename
                write_pair_fasta(
                    pair_path,
                    projected.pair_id + "_seq1",
                    projected.seq1,
                    projected.pair_id + "_seq2",
                    projected.seq2,
                )
                writer.writerow(
                    {
                        "family": family.family,
                        "pair_id": projected.pair_id,
                        "first_index": first_index,
                        "second_index": second_index,
                        "length_seq1": len(projected.seq1),
                        "length_seq2": len(projected.seq2),
                        "reference_identity": round(
                            pair_identity_from_reference(aligned1, aligned2),
                            4,
                        ),
                        "pair_fasta": pair_path,
                    }
                )

    print(
        f"Wrote {len(summaries)} family summaries to {args.summary_output} and "
        f"{len(selected)} selected families to {args.pairs_output}"
    )


if __name__ == "__main__":
    main()

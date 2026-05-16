from __future__ import annotations

import random
from dataclasses import dataclass
from pathlib import Path


DNA_ALPHABET = "ACGT"
PROTEIN_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"


@dataclass(frozen=True)
class SequencePair:
    pair_id: str
    seq1: str
    seq2: str
    source: str
    metadata: dict[str, int | float | str]


def random_sequence(length: int, alphabet: str, rng: random.Random) -> str:
    return "".join(rng.choice(alphabet) for _ in range(length))


def mutate_sequence(
    sequence: str,
    alphabet: str,
    substitution_rate: float,
    indel_rate: float,
    rng: random.Random,
) -> str:
    output: list[str] = []
    for char in sequence:
        if rng.random() < indel_rate / 2:
            continue

        new_char = char
        if rng.random() < substitution_rate:
            alternatives = [candidate for candidate in alphabet if candidate != char]
            new_char = rng.choice(alternatives)
        output.append(new_char)

        if rng.random() < indel_rate / 2:
            output.append(rng.choice(alphabet))

    if not output:
        output.append(rng.choice(alphabet))
    return "".join(output)


def generate_synthetic_pairs(
    lengths: list[int],
    substitution_rates: list[float],
    indel_rates: list[float],
    *,
    pairs_per_setting: int = 3,
    alphabet_name: str = "dna",
    seed: int = 7,
) -> list[SequencePair]:
    alphabet = DNA_ALPHABET if alphabet_name == "dna" else PROTEIN_ALPHABET
    rng = random.Random(seed)
    pairs: list[SequencePair] = []

    for length in lengths:
        for substitution_rate in substitution_rates:
            for indel_rate in indel_rates:
                for replicate in range(pairs_per_setting):
                    base = random_sequence(length, alphabet, rng)
                    mutated = mutate_sequence(base, alphabet, substitution_rate, indel_rate, rng)
                    pair_id = (
                        f"{alphabet_name}_L{length}_S{substitution_rate:.2f}_"
                        f"I{indel_rate:.2f}_R{replicate}"
                    )
                    pairs.append(
                        SequencePair(
                            pair_id=pair_id,
                            seq1=base,
                            seq2=mutated,
                            source="synthetic",
                            metadata={
                                "alphabet": alphabet_name,
                                "length": length,
                                "substitution_rate": substitution_rate,
                                "indel_rate": indel_rate,
                                "replicate": replicate,
                            },
                        )
                    )
    return pairs


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = None
    chunks: list[str] = []

    with open(path, "r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header = line[1:].strip()
                chunks = []
            else:
                # Some benchmark alignments use "." instead of "-" for gap columns.
                chunks.append(line.replace(".", "-"))

    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def pairwise_projection_from_aligned_fasta(
    path: str | Path,
    first_index: int,
    second_index: int,
) -> SequencePair:
    records = read_fasta(path)
    first_header, first_aligned = records[first_index]
    second_header, second_aligned = records[second_index]

    ungapped_1: list[str] = []
    ungapped_2: list[str] = []
    for a, b in zip(first_aligned, second_aligned):
        if a == "-" and b == "-":
            continue
        if a != "-":
            ungapped_1.append(a)
        if b != "-":
            ungapped_2.append(b)

    return SequencePair(
        pair_id=f"{Path(path).stem}_{first_index}_{second_index}",
        seq1="".join(ungapped_1),
        seq2="".join(ungapped_2),
        source="reference_alignment_projection",
        metadata={
            "path": str(path),
            "first_header": first_header,
            "second_header": second_header,
        },
    )

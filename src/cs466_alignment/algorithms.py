from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict


NEG_INF = -10**15


@dataclass(frozen=True)
class SimpleScoring:
    match: int = 1
    mismatch: int = -1
    gap: int = -2

    def substitute(self, a: str, b: str) -> int:
        return self.match if a == b else self.mismatch


@dataclass
class AlignmentResult:
    algorithm: str
    score: int
    aligned_seq1: str
    aligned_seq2: str
    matches: int
    alignment_length: int
    exact: bool = True
    metadata: Dict[str, int | str | bool] = field(default_factory=dict)

    @property
    def identity(self) -> float:
        if self.alignment_length == 0:
            return 0.0
        return self.matches / self.alignment_length


def _alignment_score(aligned_seq1: str, aligned_seq2: str, scoring: SimpleScoring) -> int:
    score = 0
    for a, b in zip(aligned_seq1, aligned_seq2):
        if a == "-" or b == "-":
            score += scoring.gap
        else:
            score += scoring.substitute(a, b)
    return score


def _build_result(
    algorithm: str,
    aligned_seq1: str,
    aligned_seq2: str,
    scoring: SimpleScoring,
    *,
    exact: bool = True,
    metadata: Dict[str, int | str | bool] | None = None,
) -> AlignmentResult:
    matches = sum(1 for a, b in zip(aligned_seq1, aligned_seq2) if a == b and a != "-")
    return AlignmentResult(
        algorithm=algorithm,
        score=_alignment_score(aligned_seq1, aligned_seq2, scoring),
        aligned_seq1=aligned_seq1,
        aligned_seq2=aligned_seq2,
        matches=matches,
        alignment_length=len(aligned_seq1),
        exact=exact,
        metadata=metadata or {},
    )


def needleman_wunsch(seq1: str, seq2: str, scoring: SimpleScoring | None = None) -> AlignmentResult:
    scoring = scoring or SimpleScoring()
    m, n = len(seq1), len(seq2)

    scores = [[0] * (n + 1) for _ in range(m + 1)]
    trace = [[""] * (n + 1) for _ in range(m + 1)]

    for i in range(1, m + 1):
        scores[i][0] = i * scoring.gap
        trace[i][0] = "U"
    for j in range(1, n + 1):
        scores[0][j] = j * scoring.gap
        trace[0][j] = "L"

    for i in range(1, m + 1):
        a = seq1[i - 1]
        for j in range(1, n + 1):
            b = seq2[j - 1]
            diag = scores[i - 1][j - 1] + scoring.substitute(a, b)
            up = scores[i - 1][j] + scoring.gap
            left = scores[i][j - 1] + scoring.gap

            best = diag
            direction = "D"
            if up > best:
                best = up
                direction = "U"
            if left > best:
                best = left
                direction = "L"

            scores[i][j] = best
            trace[i][j] = direction

    aligned1 = []
    aligned2 = []
    i, j = m, n
    while i > 0 or j > 0:
        direction = trace[i][j]
        if direction == "D":
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif direction == "U":
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    return _build_result(
        "needleman_wunsch",
        "".join(reversed(aligned1)),
        "".join(reversed(aligned2)),
        scoring,
    )


def needleman_wunsch_score_only(
    seq1: str,
    seq2: str,
    scoring: SimpleScoring | None = None,
) -> int:
    scoring = scoring or SimpleScoring()
    n = len(seq2)
    previous = [j * scoring.gap for j in range(n + 1)]

    for i, a in enumerate(seq1, start=1):
        current = [i * scoring.gap] + [0] * n
        for j, b in enumerate(seq2, start=1):
            diag = previous[j - 1] + scoring.substitute(a, b)
            up = previous[j] + scoring.gap
            left = current[j - 1] + scoring.gap
            current[j] = max(diag, up, left)
        previous = current
    return previous[n]


def _nw_last_row(seq1: str, seq2: str, scoring: SimpleScoring) -> list[int]:
    n = len(seq2)
    previous = [j * scoring.gap for j in range(n + 1)]
    for i, a in enumerate(seq1, start=1):
        current = [i * scoring.gap] + [0] * n
        for j, b in enumerate(seq2, start=1):
            current[j] = max(
                previous[j - 1] + scoring.substitute(a, b),
                previous[j] + scoring.gap,
                current[j - 1] + scoring.gap,
            )
        previous = current
    return previous


def hirschberg(seq1: str, seq2: str, scoring: SimpleScoring | None = None) -> AlignmentResult:
    scoring = scoring or SimpleScoring()

    def solve(left: str, right: str) -> tuple[str, str]:
        if not left:
            return "-" * len(right), right
        if not right:
            return left, "-" * len(left)
        if len(left) == 1 or len(right) == 1:
            base = needleman_wunsch(left, right, scoring)
            return base.aligned_seq1, base.aligned_seq2

        midpoint = len(left) // 2
        left_scores = _nw_last_row(left[:midpoint], right, scoring)
        right_scores = _nw_last_row(left[midpoint:][::-1], right[::-1], scoring)

        split = 0
        best = NEG_INF
        for j in range(len(right) + 1):
            candidate = left_scores[j] + right_scores[len(right) - j]
            if candidate > best:
                best = candidate
                split = j

        left_a1, left_a2 = solve(left[:midpoint], right[:split])
        right_a1, right_a2 = solve(left[midpoint:], right[split:])
        return left_a1 + right_a1, left_a2 + right_a2

    aligned1, aligned2 = solve(seq1, seq2)
    return _build_result("hirschberg", aligned1, aligned2, scoring)


def needleman_wunsch_banded(
    seq1: str,
    seq2: str,
    bandwidth: int,
    scoring: SimpleScoring | None = None,
) -> AlignmentResult:
    if bandwidth < 0:
        raise ValueError("bandwidth must be non-negative")

    scoring = scoring or SimpleScoring()
    m, n = len(seq1), len(seq2)
    bandwidth = max(bandwidth, abs(m - n))

    scores = [[NEG_INF] * (n + 1) for _ in range(m + 1)]
    trace = [[""] * (n + 1) for _ in range(m + 1)]
    scores[0][0] = 0

    for i in range(1, m + 1):
        if i <= bandwidth:
            scores[i][0] = i * scoring.gap
            trace[i][0] = "U"
    for j in range(1, n + 1):
        if j <= bandwidth:
            scores[0][j] = j * scoring.gap
            trace[0][j] = "L"

    for i in range(1, m + 1):
        start = max(1, i - bandwidth)
        end = min(n, i + bandwidth)
        for j in range(start, end + 1):
            best = NEG_INF
            direction = ""
            if scores[i - 1][j - 1] != NEG_INF:
                diag = scores[i - 1][j - 1] + scoring.substitute(seq1[i - 1], seq2[j - 1])
                if diag > best:
                    best = diag
                    direction = "D"
            if scores[i - 1][j] != NEG_INF:
                up = scores[i - 1][j] + scoring.gap
                if up > best:
                    best = up
                    direction = "U"
            if scores[i][j - 1] != NEG_INF:
                left = scores[i][j - 1] + scoring.gap
                if left > best:
                    best = left
                    direction = "L"
            scores[i][j] = best
            trace[i][j] = direction

    if scores[m][n] == NEG_INF:
        raise ValueError("bandwidth too small to produce a valid global alignment")

    aligned1 = []
    aligned2 = []
    i, j = m, n
    while i > 0 or j > 0:
        direction = trace[i][j]
        if direction == "D":
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif direction == "U":
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        elif direction == "L":
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1
        else:
            raise ValueError("traceback left the computed band")

    return _build_result(
        "needleman_wunsch_banded",
        "".join(reversed(aligned1)),
        "".join(reversed(aligned2)),
        scoring,
        exact=False,
        metadata={"bandwidth": bandwidth},
    )

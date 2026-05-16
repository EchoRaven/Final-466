from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean

import matplotlib.pyplot as plt


PROJECT_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = PROJECT_ROOT / "results"
FIGURES_DIR = PROJECT_ROOT / "report" / "figures"


def read_csv(path: Path) -> list[dict[str, str]]:
    with open(path, "r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def aggregate_benchmark(path: Path) -> dict[str, dict[str, float]]:
    rows = read_csv(path)
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[row["algorithm"]].append(row)

    summary: dict[str, dict[str, float]] = {}
    for algorithm, items in grouped.items():
        summary[algorithm] = {
            "runtime": mean(float(item["runtime_seconds"]) for item in items),
            "memory_mb": mean(float(item["peak_memory_bytes"]) for item in items) / (1024 * 1024),
        }
    return summary


def aggregate_sweep(path: Path) -> dict[float, dict[str, float]]:
    rows = read_csv(path)
    grouped: dict[float, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        if row["algorithm"] != "needleman_wunsch_banded" or row["status"] != "ok":
            continue
        grouped[float(row["band_fraction"])].append(row)

    summary: dict[float, dict[str, float]] = {}
    for band_fraction, items in grouped.items():
        summary[band_fraction] = {
            "agreement": mean(1.0 if item["agrees_with_baseline"] == "True" else 0.0 for item in items),
            "runtime": mean(float(item["runtime_seconds"]) for item in items),
        }
    return summary


def make_benchmark_summary_figure() -> None:
    homstrad = aggregate_benchmark(RESULTS_DIR / "homstrad_benchmark.csv")
    sabmark = aggregate_benchmark(RESULTS_DIR / "sabmark_benchmark.csv")

    algorithms = [
        "needleman_wunsch",
        "hirschberg",
        "needleman_wunsch_banded",
    ]
    labels = ["NW", "Hirschberg", "Banded NW"]
    x = list(range(len(algorithms)))
    width = 0.35

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    hom_runtime = [homstrad[alg]["runtime"] for alg in algorithms]
    sab_runtime = [sabmark[alg]["runtime"] for alg in algorithms]
    axes[0].bar([i - width / 2 for i in x], hom_runtime, width=width, label="HOMSTRAD")
    axes[0].bar([i + width / 2 for i in x], sab_runtime, width=width, label="SABmark")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, rotation=15)
    axes[0].set_ylabel("Average runtime (s)")
    axes[0].set_title("Runtime comparison")
    axes[0].legend()

    hom_memory = [homstrad[alg]["memory_mb"] for alg in algorithms]
    sab_memory = [sabmark[alg]["memory_mb"] for alg in algorithms]
    axes[1].bar([i - width / 2 for i in x], hom_memory, width=width, label="HOMSTRAD")
    axes[1].bar([i + width / 2 for i in x], sab_memory, width=width, label="SABmark")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels, rotation=15)
    axes[1].set_ylabel("Average peak memory (MB)")
    axes[1].set_title("Memory comparison")

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "benchmark_summary.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def make_bandwidth_sweep_figure() -> None:
    homstrad = aggregate_sweep(RESULTS_DIR / "homstrad_bandwidth_sweep.csv")
    sabmark = aggregate_sweep(RESULTS_DIR / "sabmark_bandwidth_sweep.csv")

    hom_x = sorted(homstrad)
    sab_x = sorted(sabmark)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    axes[0].plot(hom_x, [homstrad[x]["agreement"] for x in hom_x], marker="o", label="HOMSTRAD")
    axes[0].plot(sab_x, [sabmark[x]["agreement"] for x in sab_x], marker="o", label="SABmark")
    axes[0].set_xlabel("Band fraction")
    axes[0].set_ylabel("Agreement with baseline")
    axes[0].set_ylim(0.0, 1.05)
    axes[0].set_title("Accuracy vs. band width")
    axes[0].legend()

    axes[1].plot(hom_x, [homstrad[x]["runtime"] for x in hom_x], marker="o", label="HOMSTRAD")
    axes[1].plot(sab_x, [sabmark[x]["runtime"] for x in sab_x], marker="o", label="SABmark")
    axes[1].set_xlabel("Band fraction")
    axes[1].set_ylabel("Average runtime (s)")
    axes[1].set_title("Runtime vs. band width")
    axes[1].legend()

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "bandwidth_sweep.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    make_benchmark_summary_figure()
    make_bandwidth_sweep_figure()
    print(f"Wrote figures to {FIGURES_DIR}")


if __name__ == "__main__":
    main()

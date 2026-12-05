#!/usr/bin/env python3
"""Run the CodonForge benchmark and write tables plus figures.

The benchmark uses ten human RefSeq CDS sequences (see ``fetch_data.py``) and
the three bundled codon usage tables.  For every gene it compares:

* ``native``      - the original human CDS;
* ``greedy_max``  - the most frequent codon for every amino acid (no constraints);
* ``beam1``       - the same scoring function as CodonForge with beam width 1;
* ``beam128``     - CodonForge with the default beam width.

Outputs (under ``benchmarks/results``)::

    benchmark.csv
    summary.json
    ablation.json
    fig_cai_ecoli.png
    fig_cai_hosts.png
    fig_constraints.png
    fig_beam.png
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
import sys
import time
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from codonforge.constraints import ConstraintConfig, scan  # noqa: E402
from codonforge.genetic_code import translate  # noqa: E402
from codonforge.optimize import OptimizeConfig, greedy_optimize, optimize  # noqa: E402
from codonforge.seqio import read_fasta  # noqa: E402
from codonforge.tables import load_table  # noqa: E402

from fetch_data import GENES  # noqa: E402

HOSTS = ["ecoli", "human", "yeast"]
HOST_LABELS = {"ecoli": "E. coli", "human": "Human", "yeast": "Yeast"}
# Host-specific GC targets: bacterial genomes are GC-balanced, human CDS are
# slightly GC-rich and S. cerevisiae is AT-rich.  Shine-Dalgarno avoidance only
# applies to the bacterial host.
HOST_GC_TARGET = {"ecoli": 0.50, "human": 0.55, "yeast": 0.38}
HOST_AVOID_SD = {"ecoli": True, "human": False, "yeast": False}
METHODS = ["native", "greedy_max", "beam1", "beam128"]
DATA_DIR = ROOT / "benchmarks" / "data" / "cds"
RESULT_DIR = ROOT / "benchmarks" / "results"


def host_constraints(host: str) -> ConstraintConfig:
    return ConstraintConfig(
        gc_target=HOST_GC_TARGET[host],
        avoid_shine_dalgarno=HOST_AVOID_SD[host],
    )


def host_optimizer(host: str, width: int) -> OptimizeConfig:
    return OptimizeConfig(
        gc_target=HOST_GC_TARGET[host],
        avoid_shine_dalgarno=HOST_AVOID_SD[host],
        beam_width=width,
    )


def measure(dna: str, table, config: ConstraintConfig) -> Dict[str, object]:
    metrics = scan(dna, config)
    metrics["cai"] = table.cai(dna)
    metrics["gc3s"] = table.gc3s(dna)
    metrics["enc"] = table.enc(dna)
    return metrics


def protein_of(dna: str) -> str:
    return translate(dna).rstrip("*")


def run_gene(gene: str, accession: str, description: str) -> List[Dict[str, object]]:
    record = read_fasta(DATA_DIR / f"{gene}.fasta")[0]
    protein = protein_of(record.sequence)
    rows: List[Dict[str, object]] = []

    for host in HOSTS:
        table = load_table(host)
        config = host_constraints(host)

        native = measure(record.sequence, table, config)
        rows.append(
            {
                "gene": gene,
                "accession": accession,
                "cds_bp": len(record.sequence),
                "aa": len(protein),
                "host": host,
                "method": "native",
                "cai": round(native["cai"], 6),
                "gc": round(native["gc"], 6),
                "gc_window_outside": native["gc_windows"]["outside"],
                "sites": native["restriction_site_count"],
                "max_run": native["max_homopolymer"],
                "sd": native["shine_dalgarno_count"],
                "violations": len(native["violations"]),
                "protein_ok": True,
                "runtime_ms": 0.0,
            }
        )

        greedy_dna = greedy_optimize(record.sequence, table)
        greedy = measure(greedy_dna, table, config)
        rows.append(
            {
                "gene": gene,
                "accession": accession,
                "cds_bp": len(record.sequence),
                "aa": len(protein),
                "host": host,
                "method": "greedy_max",
                "cai": round(greedy["cai"], 6),
                "gc": round(greedy["gc"], 6),
                "gc_window_outside": greedy["gc_windows"]["outside"],
                "sites": greedy["restriction_site_count"],
                "max_run": greedy["max_homopolymer"],
                "sd": greedy["shine_dalgarno_count"],
                "violations": len(greedy["violations"]),
                "protein_ok": protein_of(greedy_dna) == protein,
                "runtime_ms": 0.0,
            }
        )

        for method, width in (("beam1", 1), ("beam128", 128)):
            started = time.perf_counter()
            result = optimize(record.sequence, table, host_optimizer(host, width))
            elapsed = (time.perf_counter() - started) * 1000.0
            rows.append(
                {
                    "gene": gene,
                    "accession": accession,
                    "cds_bp": len(record.sequence),
                    "aa": len(protein),
                    "host": host,
                    "method": method,
                    "cai": round(result.cai, 6),
                    "gc": round(result.gc, 6),
                    "gc_window_outside": result.metrics["gc_windows"]["outside"],
                    "sites": result.metrics["restriction_site_count"],
                    "max_run": result.metrics["max_homopolymer"],
                    "sd": result.metrics["shine_dalgarno_count"],
                    "violations": len(result.violations),
                    "protein_ok": protein_of(result.dna) == protein,
                    "runtime_ms": round(elapsed, 3),
                }
            )
    return rows


def aggregate(rows: List[Dict[str, object]]) -> Dict[str, object]:
    summary: Dict[str, object] = {
        "dataset": {
            "genes": len({row["gene"] for row in rows}),
            "hosts": HOSTS,
            "constraints": {
                "gc_target": dict(HOST_GC_TARGET),
                "gc_tolerance": 0.05,
                "window": 60,
                "window_tolerance": 0.20,
                "max_homopolymer": 6,
                "enzymes": 16,
                "avoid_shine_dalgarno": dict(HOST_AVOID_SD),
                "beam_width": 128,
            },
        },
        "hosts": {},
    }
    for host in HOSTS:
        host_summary: Dict[str, object] = {}
        for method in METHODS:
            subset = [row for row in rows if row["host"] == host and row["method"] == method]
            if not subset:
                continue
            host_summary[method] = {
                "mean_cai": round(statistics.mean(float(row["cai"]) for row in subset), 6),
                "mean_gc": round(statistics.mean(float(row["gc"]) for row in subset), 6),
                "mean_gc_window_outside": round(
                    statistics.mean(float(row["gc_window_outside"]) for row in subset), 3
                ),
                "total_sites": sum(int(row["sites"]) for row in subset),
                "total_violations": sum(int(row["violations"]) for row in subset),
                "genes_with_violations": sum(1 for row in subset if int(row["violations"]) > 0),
                "all_proteins_ok": all(bool(row["protein_ok"]) for row in subset),
                "total_runtime_ms": round(
                    sum(float(row["runtime_ms"]) for row in subset), 3
                ),
            }
        summary["hosts"][host] = host_summary
    return summary


def run_ablation(widths: List[int]) -> Dict[str, object]:
    record = read_fasta(DATA_DIR / "F8.fasta")[0]
    protein = protein_of(record.sequence)
    table = load_table("ecoli")
    results = []
    for width in widths:
        started = time.perf_counter()
        result = optimize(record.sequence, table, host_optimizer("ecoli", width))
        elapsed = (time.perf_counter() - started) * 1000.0
        results.append(
            {
                "beam_width": width,
                "cai": round(result.cai, 6),
                "gc": round(result.gc, 6),
                "gc_window_outside": result.metrics["gc_windows"]["outside"],
                "sites": result.metrics["restriction_site_count"],
                "max_run": result.metrics["max_homopolymer"],
                "violations": len(result.violations),
                "protein_ok": protein_of(result.dna) == protein,
                "runtime_ms": round(elapsed, 3),
            }
        )
    return {"gene": "F8", "cds_bp": len(record.sequence), "aa": len(protein), "results": results}


def configure_matplotlib() -> None:
    plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 9
    plt.rcParams["axes.labelsize"] = 9
    plt.rcParams["axes.titlesize"] = 10
    plt.rcParams["figure.dpi"] = 300


def plot_cai_ecoli(rows: List[Dict[str, object]]) -> None:
    genes = [gene for gene, _, _ in GENES]
    native = {
        row["gene"]: float(row["cai"])
        for row in rows
        if row["host"] == "ecoli" and row["method"] == "native"
    }
    optimized = {
        row["gene"]: float(row["cai"])
        for row in rows
        if row["host"] == "ecoli" and row["method"] == "beam128"
    }
    x = range(len(genes))
    fig, ax = plt.subplots(figsize=(16 / 2.54, 7.5 / 2.54))
    ax.bar([i - 0.2 for i in x], [native[g] for g in genes], width=0.4, label="原始序列")
    ax.bar([i + 0.2 for i in x], [optimized[g] for g in genes], width=0.4, label="CodonForge")
    ax.set_xticks(list(x))
    ax.set_xticklabels(genes, rotation=45, ha="right")
    ax.set_ylabel("CAI（E. coli）")
    ax.set_ylim(0, 1.12)
    ax.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULT_DIR / "fig_cai_ecoli.png", bbox_inches="tight")
    plt.close(fig)


def plot_cai_hosts(rows: List[Dict[str, object]]) -> None:
    fig, ax = plt.subplots(figsize=(8.5 / 2.54, 6.5 / 2.54))
    width = 0.36
    positions = range(len(HOSTS))
    native_means = []
    optimized_means = []
    for host in HOSTS:
        subset_native = [
            float(row["cai"])
            for row in rows
            if row["host"] == host and row["method"] == "native"
        ]
        subset_opt = [
            float(row["cai"])
            for row in rows
            if row["host"] == host and row["method"] == "beam128"
        ]
        native_means.append(statistics.mean(subset_native))
        optimized_means.append(statistics.mean(subset_opt))
    ax.bar([i - width / 2 for i in positions], native_means, width=width, label="原始序列")
    ax.bar([i + width / 2 for i in positions], optimized_means, width=width, label="CodonForge")
    ax.set_xticks(list(positions))
    ax.set_xticklabels([HOST_LABELS[h] for h in HOSTS])
    ax.set_ylabel("平均 CAI")
    ax.set_ylim(0, 1.12)
    ax.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0),
              fontsize=7.5)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULT_DIR / "fig_cai_hosts.png", bbox_inches="tight")
    plt.close(fig)


def plot_constraints(rows: List[Dict[str, object]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(16 / 2.54, 6.2 / 2.54))
    methods = ["native", "greedy_max", "beam128"]
    labels = ["原始", "贪心", "CodonForge"]
    colors = ["#8c8c8c", "#f0a35e", "#3b7ea1"]

    sites = [
        sum(int(row["sites"]) for row in rows if row["host"] == "ecoli" and row["method"] == m)
        for m in methods
    ]
    axes[0].bar(labels, sites, color=colors)
    axes[0].set_ylabel("限制性酶切位点总数")
    axes[0].set_title("(a) 16 种酶切位点")

    windows = [
        sum(
            float(row["gc_window_outside"])
            for row in rows
            if row["host"] == "ecoli" and row["method"] == m
        )
        for m in methods
    ]
    axes[1].bar(labels, windows, color=colors)
    axes[1].set_ylabel("越界窗口数")
    axes[1].set_title("(b) 60 nt 滑动窗口 GC")

    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULT_DIR / "fig_constraints.png", bbox_inches="tight")
    plt.close(fig)


def plot_ablation(ablation: Dict[str, object]) -> None:
    results = ablation["results"]
    widths = [int(item["beam_width"]) for item in results]
    cai = [float(item["cai"]) for item in results]
    runtime = [float(item["runtime_ms"]) / 1000.0 for item in results]

    fig, ax1 = plt.subplots(figsize=(8.5 / 2.54, 6.5 / 2.54))
    ax1.plot(widths, cai, marker="o", color="#3b7ea1", label="CAI")
    ax1.set_xscale("log", base=2)
    ax1.set_xlabel("束宽")
    ax1.set_ylabel("CAI", color="#3b7ea1")
    ax1.tick_params(axis="y", labelcolor="#3b7ea1")
    ax1.set_ylim(0.8, 1.0)

    ax2 = ax1.twinx()
    ax2.plot(widths, runtime, marker="s", color="#c0504d", label="运行时间")
    ax2.set_ylabel("运行时间 / s", color="#c0504d")
    ax2.tick_params(axis="y", labelcolor="#c0504d")

    ax1.spines[["top"]].set_visible(False)
    ax2.spines[["top"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULT_DIR / "fig_beam.png", bbox_inches="tight")
    plt.close(fig)


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--widths", default="1,4,16,64,128,256", help="beam widths for the F8 ablation"
    )
    args = parser.parse_args(argv)

    RESULT_DIR.mkdir(parents=True, exist_ok=True)
    rows: List[Dict[str, object]] = []
    for index, (gene, accession, description) in enumerate(GENES, start=1):
        print(f"[{index}/{len(GENES)}] {gene} ({accession}) ...", flush=True)
        rows.extend(run_gene(gene, accession, description))

    fieldnames = [
        "gene",
        "accession",
        "cds_bp",
        "aa",
        "host",
        "method",
        "cai",
        "gc",
        "gc_window_outside",
        "sites",
        "max_run",
        "sd",
        "violations",
        "protein_ok",
        "runtime_ms",
    ]
    with (RESULT_DIR / "benchmark.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    summary = aggregate(rows)
    (RESULT_DIR / "summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    widths = [int(value) for value in args.widths.split(",") if value.strip()]
    print(f"Running beam-width ablation on F8: {widths}")
    ablation = run_ablation(widths)
    (RESULT_DIR / "ablation.json").write_text(
        json.dumps(ablation, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    configure_matplotlib()
    plot_cai_ecoli(rows)
    plot_cai_hosts(rows)
    plot_constraints(rows)
    plot_ablation(ablation)
    print(f"Wrote results to {RESULT_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

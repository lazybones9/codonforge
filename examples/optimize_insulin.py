"""Optimise the human insulin CDS for E. coli and show the audit report.

Run from the repository root::

    python examples/optimize_insulin.py
"""

from __future__ import annotations

from pathlib import Path

from codonforge import OptimizeConfig, load_table, optimize, scan, translate

ROOT = Path(__file__).resolve().parents[1]
CDS = (ROOT / "benchmarks" / "data" / "cds" / "INS.fasta").read_text(encoding="utf-8")
sequence = "".join(CDS.splitlines()[1:])

table = load_table("ecoli")
config = OptimizeConfig(gc_target=0.50, window=60, max_homopolymer=6, beam_width=128)
result = optimize(sequence, table, config)

print(f"native CAI      : {table.cai(sequence):.4f}")
print(f"optimised CAI   : {result.cai:.4f}")
print(f"GC              : {result.gc:.4f}")
print(f"window outliers : {result.metrics['gc_windows']['outside']}")
print(f"restriction sites: {result.metrics['restriction_site_count']}")
print(f"longest run     : {result.metrics['max_homopolymer']}")
print(f"violations      : {len(result.violations)}")
print(f"protein intact  : {translate(result.dna) == translate(sequence)}")
print(f"runtime         : {result.runtime_ms:.1f} ms")
print()
print(result.dna[:120], "...")

# The optimised sequence can be re-checked independently.
assert scan(result.dna, config.constraint_config())["ok"]

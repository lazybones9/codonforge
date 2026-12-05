"""Command-line interface for CodonForge."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import List, Optional

from . import __version__
from .constraints import ConstraintConfig, scan
from .optimize import OptimizeConfig, optimize
from .seqio import SeqRecord, read_fasta, write_fasta
from .tables import BUILTIN_TABLES, list_tables, load_table
from .usage import CodonUsage


def _parse_gc(value: str) -> Optional[float]:
    if value.strip().lower() in {"none", "off", "no"}:
        return None
    try:
        number = float(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("GC target must be a number or 'none'") from exc
    if not 0.0 <= number <= 1.0:
        raise argparse.ArgumentTypeError("GC target must be between 0 and 1")
    return number


def _parse_enzymes(value: str) -> tuple[str, ...]:
    text = value.strip()
    if text.lower() in {"none", "off", "no"}:
        return ()
    if text.lower() == "common":
        from .constraints import DEFAULT_ENZYME_NAMES

        return DEFAULT_ENZYME_NAMES
    return tuple(part.strip() for part in text.split(",") if part.strip())


def _load_table(args: argparse.Namespace) -> CodonUsage:
    if getattr(args, "table", None):
        return load_table(args.table)
    return load_table(args.host)


def _add_table_arguments(parser: argparse.ArgumentParser) -> None:
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--host",
        choices=sorted(BUILTIN_TABLES),
        default="ecoli",
        help="bundled host codon usage table (default: ecoli)",
    )
    group.add_argument("--table", help="path to a custom codon usage JSON file")


def _add_constraint_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--gc", type=_parse_gc, default=0.50, help="overall GC target or 'none'")
    parser.add_argument("--gc-tolerance", type=float, default=0.05, help="overall GC tolerance")
    parser.add_argument("--window", type=int, default=60, help="sliding GC window length")
    parser.add_argument(
        "--window-tolerance", type=float, default=0.20, help="per-window GC tolerance"
    )
    parser.add_argument("--max-run", type=int, default=6, help="maximum homopolymer length")
    parser.add_argument(
        "--avoid",
        type=_parse_enzymes,
        default="common",
        help="comma-separated enzyme names, 'common' or 'none'",
    )
    parser.add_argument("--no-sd", action="store_true", help="do not avoid Shine-Dalgarno motifs")


def _summary_row(record: SeqRecord, table: CodonUsage) -> dict:
    summary = table.summary(record.sequence)
    summary["id"] = record.id
    return summary


def _print_usage_table(rows: List[dict]) -> None:
    header = f"{'ID':<18} {'nt':>7} {'aa':>6} {'CAI':>8} {'GC':>7} {'GC3s':>7} {'ENC':>7}"
    print(header)
    print("-" * len(header))
    for row in rows:
        enc = "n/a" if row["enc"] is None else f"{float(row['enc']):.2f}"
        print(
            f"{str(row['id'])[:18]:<18} {int(row['length_nt']):>7} "
            f"{int(row['length_aa']):>6} {float(row['cai']):>8.4f} "
            f"{float(row['gc']):>7.4f} {float(row['gc3s']):>7.4f} {enc:>7}"
        )


def command_usage(args: argparse.Namespace) -> int:
    table = _load_table(args)
    records = read_fasta(args.fasta)
    rows = [_summary_row(record, table) for record in records]
    _print_usage_table(rows)
    if args.json:
        payload = {"host": table.name, "records": rows}
        Path(args.json).write_text(
            json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
    return 0


def command_build_table(args: argparse.Namespace) -> int:
    records = read_fasta(args.fasta)
    table = CodonUsage.from_records(records, name=args.name)
    table.to_json(args.out)
    print(f"Wrote {args.out}: {table.total_codons} codons from {len(records)} record(s)")
    return 0


def command_optimize(args: argparse.Namespace) -> int:
    table = _load_table(args)
    records = read_fasta(args.fasta)
    config = OptimizeConfig(
        gc_target=args.gc,
        gc_tolerance=args.gc_tolerance,
        window=args.window,
        window_tolerance=args.window_tolerance,
        max_homopolymer=args.max_run,
        enzymes=args.avoid,
        avoid_shine_dalgarno=not args.no_sd,
        beam_width=args.beam,
        add_stop=not args.no_stop,
    )

    results = []
    output_records: List[SeqRecord] = []
    for record in records:
        result = optimize(
            record.sequence,
            table,
            config,
            is_protein=True if args.protein else (False if args.dna else None),
        )
        results.append({"id": record.id, **result.to_dict()})
        output_records.append(
            SeqRecord(
                id=f"{record.id}_codonforge",
                description=(
                    f"host={table.name} cai={result.cai:.4f} gc={result.gc:.4f} "
                    f"violations={len(result.violations)}"
                ),
                sequence=result.dna,
            )
        )

    write_fasta(output_records, args.out)
    print(f"Wrote {len(output_records)} optimised sequence(s) to {args.out}")
    for row in results:
        print(
            f"  {row['id']}: CAI={row['cai']:.4f} GC={row['gc']:.4f} "
            f"sites={row['restriction_site_count']} "
            f"max_run={row['max_homopolymer']} "
            f"violations={len(row['violations'])} "
            f"time={row['runtime_ms']:.1f} ms"
        )

    if args.report:
        payload = {
            "tool": "codonforge",
            "version": __version__,
            "host": table.name,
            "results": results,
        }
        Path(args.report).write_text(
            json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
        print(f"Wrote report to {args.report}")
    return 0


def command_check(args: argparse.Namespace) -> int:
    config = ConstraintConfig(
        gc_target=args.gc,
        gc_tolerance=args.gc_tolerance,
        window=args.window,
        window_tolerance=args.window_tolerance,
        max_homopolymer=args.max_run,
        enzymes=args.avoid,
        avoid_shine_dalgarno=not args.no_sd,
    )
    records = read_fasta(args.fasta)
    rows = []
    for record in records:
        metrics = scan(record.sequence, config)
        metrics["id"] = record.id
        rows.append(metrics)
        print(
            f"{record.id}: GC={metrics['gc']:.4f} "
            f"windows_out={metrics['gc_windows']['outside']} "
            f"max_run={metrics['max_homopolymer']} "
            f"sites={metrics['restriction_site_count']} "
            f"SD={metrics['shine_dalgarno_count']} "
            f"violations={len(metrics['violations'])}"
        )
        for violation in metrics["violations"]:
            print(f"  - {violation['type']}: {violation['message']}")

    if args.json:
        Path(args.json).write_text(
            json.dumps({"records": rows}, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
        print(f"Wrote report to {args.json}")

    if args.strict and any(row["violations"] for row in rows):
        return 1
    return 0


def command_tables(_: argparse.Namespace) -> int:
    rows = list_tables()
    for row in rows:
        print(
            f"{row['key']:<8} {row['name']:<28} "
            f"CDS={row['cds_count']} codons={row['codon_count']} "
            f"source={row['source']} ({row['retrieved']})"
        )
    return 0


def command_ui(args: argparse.Namespace) -> int:
    from .webui import serve

    return serve(args.host, args.port, open_browser=not args.no_browser)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="codonforge",
        description="Constraint-aware codon optimisation and sequence analysis.",
    )
    parser.add_argument("--version", action="version", version=f"codonforge {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    usage = subparsers.add_parser("usage", help="compute CAI, GC, GC3s and ENC")
    usage.add_argument("fasta", help="input CDS FASTA file")
    _add_table_arguments(usage)
    usage.add_argument("--json", help="write results as JSON")
    usage.set_defaults(func=command_usage)

    build = subparsers.add_parser("build-table", help="build a codon usage table from CDS")
    build.add_argument("fasta", help="input CDS FASTA file")
    build.add_argument("--name", default="custom", help="table name")
    build.add_argument("--out", required=True, help="output JSON file")
    build.set_defaults(func=command_build_table)

    opt = subparsers.add_parser("optimize", help="optimise a CDS or protein sequence")
    opt.add_argument("fasta", help="input FASTA file (DNA CDS or protein)")
    _add_table_arguments(opt)
    _add_constraint_arguments(opt)
    opt.add_argument("--beam", type=int, default=128, help="beam width (default: 128)")
    opt.add_argument("--out", required=True, help="output FASTA file")
    opt.add_argument("--report", help="write a JSON report")
    opt.add_argument("--no-stop", action="store_true", help="do not append a stop codon")
    input_group = opt.add_mutually_exclusive_group()
    input_group.add_argument("--protein", action="store_true", help="force protein input")
    input_group.add_argument("--dna", action="store_true", help="force DNA input")
    opt.set_defaults(func=command_optimize)

    check = subparsers.add_parser("check", help="scan a DNA sequence for constraint violations")
    check.add_argument("fasta", help="input DNA FASTA file")
    _add_constraint_arguments(check)
    check.add_argument("--json", help="write results as JSON")
    check.add_argument("--strict", action="store_true", help="exit with status 1 on violations")
    check.set_defaults(func=command_check)

    tables = subparsers.add_parser("tables", help="list bundled codon usage tables")
    tables.set_defaults(func=command_tables)

    ui = subparsers.add_parser("ui", help="launch the local web interface")
    ui.add_argument("--host", default="127.0.0.1", help="interface to bind (default: 127.0.0.1)")
    ui.add_argument("--port", type=int, default=8000, help="port to listen on (default: 8000)")
    ui.add_argument(
        "--no-browser",
        action="store_true",
        help="do not open the browser automatically",
    )
    ui.set_defaults(func=command_ui)
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

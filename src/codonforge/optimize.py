"""Constraint-aware codon optimisation with a deterministic beam search."""

from __future__ import annotations

import math
import time
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from .constraints import (
    DEFAULT_ENZYME_NAMES,
    SHINE_DALGARNO_MOTIFS,
    ConstraintConfig,
    count_new_motifs,
    count_new_sites,
    extend_run,
    find_homopolymers,
    find_motifs,
    find_restriction_sites,
    resolve_enzymes,
    scan,
)
from .genetic_code import (
    AA_TO_CODONS,
    GENETIC_CODE,
    STOP_CODONS,
    normalize_dna,
    translate,
    validate_dna,
    validate_protein,
)
from .usage import CodonUsage


@dataclass
class PenaltyWeights:
    """Penalty weights for the multi-objective scoring function."""

    gc_window: float = 20.0
    overall_gc: float = 80.0
    homopolymer: float = 8.0
    restriction_site: float = 25.0
    shine_dalgarno: float = 10.0


@dataclass
class OptimizeConfig:
    """Configuration of a codon optimisation run."""

    gc_target: Optional[float] = 0.50
    gc_tolerance: float = 0.05
    window: int = 60
    window_tolerance: float = 0.20
    max_homopolymer: int = 6
    enzymes: Tuple[str, ...] = DEFAULT_ENZYME_NAMES
    avoid_shine_dalgarno: bool = True
    beam_width: int = 128
    add_stop: bool = True
    repair: bool = True
    repair_rounds: int = 12
    repair_positions: int = 8
    weights: PenaltyWeights = field(default_factory=PenaltyWeights)

    def __post_init__(self) -> None:
        # Reuse ConstraintConfig validation for the constraint-related fields.
        ConstraintConfig(
            gc_target=self.gc_target,
            gc_tolerance=self.gc_tolerance,
            window=self.window,
            window_tolerance=self.window_tolerance,
            max_homopolymer=self.max_homopolymer,
            enzymes=self.enzymes,
            avoid_shine_dalgarno=self.avoid_shine_dalgarno,
        )
        if self.beam_width < 1:
            raise ValueError("beam_width must be at least 1")
        if self.repair_rounds < 0:
            raise ValueError("repair_rounds must be non-negative")
        if self.repair_positions < 1:
            raise ValueError("repair_positions must be positive")

    def constraint_config(self) -> ConstraintConfig:
        return ConstraintConfig(
            gc_target=self.gc_target,
            gc_tolerance=self.gc_tolerance,
            window=self.window,
            window_tolerance=self.window_tolerance,
            max_homopolymer=self.max_homopolymer,
            enzymes=self.enzymes,
            avoid_shine_dalgarno=self.avoid_shine_dalgarno,
        )


@dataclass
class OptimizationResult:
    dna: str
    protein: str
    host: str
    metrics: Dict[str, object]
    violations: List[Dict[str, object]]
    runtime_ms: float
    beam_width: int
    config: Dict[str, object]

    @property
    def cai(self) -> float:
        return float(self.metrics["cai"])

    @property
    def gc(self) -> float:
        return float(self.metrics["gc"])

    def to_dict(self, *, include_sequence: bool = False) -> Dict[str, object]:
        payload: Dict[str, object] = {
            "host": self.host,
            "dna_length": len(self.dna),
            "protein_length": len(self.protein),
            "cai": self.metrics["cai"],
            "gc": self.metrics["gc"],
            "gc_windows": self.metrics["gc_windows"],
            "max_homopolymer": self.metrics["max_homopolymer"],
            "restriction_site_count": self.metrics["restriction_site_count"],
            "shine_dalgarno_count": self.metrics["shine_dalgarno_count"],
            "protein_ok": self.metrics.get("protein_ok", True),
            "violations": self.violations,
            "ok": not self.violations,
            "runtime_ms": round(self.runtime_ms, 3),
            "beam_width": self.beam_width,
            "config": self.config,
        }
        if include_sequence:
            payload["dna"] = self.dna
            payload["protein"] = self.protein
        return payload


def prepare_protein(sequence: str, *, is_protein: Optional[bool] = None) -> Tuple[str, str]:
    """Return ``(protein, input_kind)`` for a DNA CDS or a protein sequence."""
    text = sequence.strip().upper()
    if not text:
        raise ValueError("input sequence is empty")

    def _as_protein(raw: str) -> str:
        protein = validate_protein(raw)
        if "*" in protein[:-1]:
            raise ValueError("internal stop codon in protein sequence")
        protein = protein.rstrip("*")
        if not protein:
            raise ValueError("protein sequence is empty after removing the stop")
        if protein[0] != "M":
            raise ValueError("protein must start with methionine (M)")
        return protein

    if is_protein is True:
        return _as_protein(text), "protein"
    if is_protein is False:
        return _as_protein(translate(text).rstrip("*")), "dna"

    dna_like = all(base in "ACGTU" for base in text)
    if dna_like:
        if len(text) % 3:
            raise ValueError(
                f"DNA sequence length {len(text)} is not a multiple of three"
            )
        translated = translate(text)
        if "*" in translated[:-1]:
            raise ValueError("internal stop codon in DNA sequence")
        return _as_protein(translated.rstrip("*")), "dna"
    return _as_protein(text), "protein"


def preferred_stop_codon(table: CodonUsage) -> str:
    """Stop codon with the highest usage in the host table."""
    return sorted(STOP_CODONS, key=lambda codon: (-table.counts[codon], codon))[0]


def _candidate_table(table: CodonUsage) -> Dict[str, List[Tuple[str, float, int]]]:
    candidates: Dict[str, List[Tuple[str, float, int]]] = {}
    for amino_acid, codons in AA_TO_CODONS.items():
        ordered = sorted(codons, key=lambda codon: (-table.counts[codon], codon))
        candidates[amino_acid] = [
            (codon, math.log(table.relative_adaptiveness(codon)), codon.count("G") + codon.count("C"))
            for codon in ordered
        ]
    return candidates


def greedy_optimize(
    sequence: str,
    table: CodonUsage,
    *,
    is_protein: Optional[bool] = None,
    add_stop: bool = True,
) -> str:
    """Naive baseline: use the most frequent codon for every amino acid."""
    protein, _ = prepare_protein(sequence, is_protein=is_protein)
    codons = [
        sorted(AA_TO_CODONS[amino_acid], key=lambda codon: (-table.counts[codon], codon))[0]
        for amino_acid in protein
    ]
    if add_stop:
        codons.append(preferred_stop_codon(table))
    return "".join(codons)


def _gc_count(sequence: str) -> int:
    return sequence.count("G") + sequence.count("C")


def _violation_score(metrics: Dict[str, object], config: OptimizeConfig) -> float:
    """Continuous violation score used by the local repair stage.

    Magnitudes matter: once a GC constraint is violated, a repair step must not
    drift further away just because the boolean violation flag is unchanged.
    """
    score = 0.0
    scan_config = config.constraint_config()
    overall_bounds = scan_config.gc_bounds
    if overall_bounds is not None:
        overall = float(metrics["gc"])  # type: ignore[arg-type]
        deviation = max(
            0.0, overall_bounds[0] - overall, overall - overall_bounds[1]
        )
        score += 10000.0 * deviation + (1000.0 if deviation > 0 else 0.0)

    window_bounds = scan_config.window_bounds
    if window_bounds is not None:
        for window in metrics["gc_windows"]["violating"]:  # type: ignore[index]
            fraction = float(window["gc"])
            deviation = max(
                0.0, window_bounds[0] - fraction, fraction - window_bounds[1]
            )
            score += 10000.0 * deviation + 100.0

    score += int(metrics["restriction_site_count"]) * 100.0
    score += len(metrics["homopolymers"]) * 100.0  # type: ignore[arg-type]
    score += int(metrics["shine_dalgarno_count"]) * 3.0
    return score


def _local_conflict_count(
    codons: Sequence[str],
    first: int,
    last: int,
    enzymes: Sequence[object],
    motifs: Sequence[str],
    max_homopolymer: int,
) -> int:
    """Count site/motif/homopolymer conflicts inside a small codon window."""
    segment = "".join(codons[first:last])
    conflicts = len(find_restriction_sites(segment, enzymes))
    conflicts += len(find_motifs(segment, motifs))
    conflicts += len(find_homopolymers(segment, max_homopolymer + 1))
    return conflicts


def _adjust_overall_gc(
    codons: List[str],
    table: CodonUsage,
    config: OptimizeConfig,
) -> List[str]:
    """Greedily shift the overall GC content into the requested interval.

    Only synonymous substitutions are used, so the protein is unchanged.  The
    greedy criterion is CAI loss per GC base gained or lost.  Alternatives that
    would create a new local restriction site, homopolymer run or Shine-Dalgarno
    motif are skipped: otherwise this stage silently introduces violations that
    the local repair stage then has to clean up again.
    """
    bounds = config.constraint_config().gc_bounds
    if bounds is None:
        return codons
    total_nt = len(codons) * 3
    current_gc = sum(_gc_count(codon) for codon in codons)
    fraction = current_gc / total_nt if total_nt else 0.0
    lower, upper = bounds
    if lower <= fraction <= upper:
        return codons

    need = lower * total_nt - current_gc if fraction < lower else upper * total_nt - current_gc
    options = []
    for index, codon in enumerate(codons):
        amino_acid = GENETIC_CODE[codon]
        if amino_acid == "*":
            continue
        base_weight = table.relative_adaptiveness(codon)
        for alternative in AA_TO_CODONS[amino_acid]:
            if alternative == codon:
                continue
            delta = _gc_count(alternative) - _gc_count(codon)
            if (need > 0 and delta <= 0) or (need < 0 and delta >= 0):
                continue
            loss = math.log(base_weight) - math.log(
                table.relative_adaptiveness(alternative)
            )
            options.append((loss / abs(delta), index, alternative, delta))
    options.sort(key=lambda item: (item[0], item[1], item[2]))

    enzymes = resolve_enzymes(config.enzymes)
    motifs = SHINE_DALGARNO_MOTIFS if config.avoid_shine_dalgarno else ()
    pad = max(
        max((len(enzyme.site) for enzyme in enzymes), default=0),
        max((len(motif) for motif in motifs), default=0),
        config.max_homopolymer + 2,
    )
    pad_codons = (pad + 2) // 3

    result = list(codons)
    used = set()
    direction = 1 if need > 0 else -1
    for _, index, alternative, delta in options:
        if direction * need <= 0:
            break
        if index in used:
            continue
        first = max(0, index - pad_codons)
        last = min(len(result), index + pad_codons + 1)
        before = _local_conflict_count(
            result, first, last, enzymes, motifs, config.max_homopolymer
        )
        result[index] = alternative
        after = _local_conflict_count(
            result, first, last, enzymes, motifs, config.max_homopolymer
        )
        if after > before:
            result[index] = codons[index]
            continue
        used.add(index)
        need -= delta
    return result


def _candidate_positions(
    codons: List[str],
    metrics: Dict[str, object],
    config: OptimizeConfig,
    offset: int = 0,
) -> List[int]:
    """Choose a small set of codon positions that may repair violations.

    Positions are collected per violation and then interleaved, so a single
    short window of positions near the start of a long CDS cannot starve later
    violations of attention.  ``offset`` rotates the list between repair rounds.
    """
    groups: List[List[int]] = []

    for site in metrics["restriction_sites"]:  # type: ignore[union-attr]
        start = int(site["position"])
        length = len(str(site["site"]))
        groups.append(list(range(start // 3, min(len(codons), (start + length + 2) // 3))))
    for run in metrics["homopolymers"]:  # type: ignore[union-attr]
        start = int(run["start"])
        length = int(run["length"])
        groups.append(list(range(start // 3, min(len(codons), (start + length + 2) // 3))))
    for hit in metrics["shine_dalgarno"]:  # type: ignore[union-attr]
        start = int(hit["position"])
        length = len(str(hit["motif"]))
        groups.append(list(range(start // 3, min(len(codons), (start + length + 2) // 3))))

    bounds = config.constraint_config().window_bounds
    if bounds is not None:
        for window in metrics["gc_windows"]["violating"][:48]:  # type: ignore[index]
            start = int(window["start"])
            fraction = float(window["gc"])
            indices = list(
                range(start // 3, min(len(codons), (start + config.window + 2) // 3))
            )
            reverse = fraction > bounds[1]
            indices.sort(
                key=lambda index: _gc_count(codons[index]), reverse=reverse
            )
            groups.append(indices[:3])

    types = {violation["type"] for violation in metrics["violations"]}  # type: ignore[index]
    if "overall_gc" in types:
        overall = float(metrics["gc"])  # type: ignore[arg-type]
        target = config.gc_target or 0.5
        reverse = overall > target
        ordered = sorted(
            range(len(codons)), key=lambda index: _gc_count(codons[index]), reverse=reverse
        )
        groups.append(ordered[:6])

    merged: List[int] = []
    seen = set()
    depth = 0
    while len(merged) < config.repair_positions and groups:
        progressed = False
        for group in groups:
            if depth >= len(group):
                continue
            index = group[depth]
            if index in seen:
                continue
            seen.add(index)
            merged.append(index)
            progressed = True
            if len(merged) >= config.repair_positions:
                break
        if not progressed and all(depth >= len(group) for group in groups):
            break
        depth += 1
    if offset and merged:
        cut = offset % len(merged)
        merged = merged[cut:] + merged[:cut]
    return merged


def _repair_rounds(metrics: Dict[str, object], config: OptimizeConfig) -> int:
    """Enough rounds for every known violation to be addressed once."""
    outstanding = (
        int(metrics["restriction_site_count"])
        + len(metrics["homopolymers"])  # type: ignore[arg-type]
        + int(metrics["shine_dalgarno_count"])
        + len(metrics["gc_windows"]["violating"])  # type: ignore[index]
    )
    return max(config.repair_rounds, min(outstanding, 96))


def _repair(
    dna: str,
    table: CodonUsage,
    config: OptimizeConfig,
    metrics: Dict[str, object],
) -> tuple[str, Dict[str, object]]:
    """Local search that trades a little CAI for constraint compliance."""
    if not config.repair or _violation_score(metrics, config) == 0:
        return dna, metrics

    codons = [dna[index : index + 3] for index in range(0, len(dna), 3)]
    current_score = _violation_score(metrics, config)
    scan_config = config.constraint_config()
    offset = 0
    failures = 0

    for _ in range(_repair_rounds(metrics, config)):
        if current_score == 0:
            break
        best = None
        positions = _candidate_positions(codons, metrics, config, offset)
        offset += config.repair_positions
        for position in positions:
            amino_acid = GENETIC_CODE[codons[position]]
            if amino_acid == "*":
                continue
            for alternative in AA_TO_CODONS[amino_acid]:
                if alternative == codons[position]:
                    continue
                trial = list(codons)
                trial[position] = alternative
                trial_dna = "".join(trial)
                trial_metrics = scan(trial_dna, scan_config)
                trial_score = _violation_score(trial_metrics, config)
                if trial_score >= current_score:
                    continue
                trial_cai = table.cai(trial_dna)
                key = (trial_score, -trial_cai)
                if best is None or key < best[0]:
                    best = (key, position, alternative, trial_dna, trial_metrics)
        if best is None:
            # Rotate the candidate pool a few times before giving up: local
            # minima are common when several windows are close to the bound.
            failures += 1
            if failures >= 4:
                break
            continue
        failures = 0
        _, position, alternative, dna, metrics = best
        codons[position] = alternative
        current_score = _violation_score(metrics, config)

    return dna, metrics


def optimize(
    sequence: str,
    table: CodonUsage,
    config: Optional[OptimizeConfig] = None,
    *,
    is_protein: Optional[bool] = None,
) -> OptimizationResult:
    """Optimise a CDS (or a protein sequence) for the given host table."""
    cfg = config or OptimizeConfig()
    protein, input_kind = prepare_protein(sequence, is_protein=is_protein)
    started = time.perf_counter()

    enzymes = resolve_enzymes(cfg.enzymes)
    motifs = SHINE_DALGARNO_MOTIFS if cfg.avoid_shine_dalgarno else ()
    max_site_length = max((len(enzyme.site) for enzyme in enzymes), default=0)
    max_motif_length = max((len(motif) for motif in motifs), default=0)
    keep = max(cfg.window - 3, max_site_length - 1, max_motif_length - 1, cfg.max_homopolymer + 2, 3)

    window_bounds = cfg.constraint_config().window_bounds
    overall_bounds = cfg.constraint_config().gc_bounds
    candidates = _candidate_table(table)
    weights = cfg.weights

    # Each beam entry is:
    # (score, suffix, gc_total, hard_violations, parent_index, codon, trailing_run)
    BeamEntry = Tuple[float, str, int, int, int, str, int]
    beam: List[BeamEntry] = [(0.0, "", 0, 0, -1, "", 0)]
    history: List[List[BeamEntry]] = []
    total_nt = len(protein) * 3 + (3 if cfg.add_stop else 0)

    for position, amino_acid in enumerate(protein):
        current_nt = (position + 1) * 3
        hard_pool: List[BeamEntry] = []
        soft_pool: List[BeamEntry] = []
        for parent_index, (score, suffix, gc_total, hard_count, _, _, parent_run) in enumerate(beam):
            for codon, log_weight, codon_gc in candidates[amino_acid]:
                new_score = score + log_weight
                tail = suffix + codon
                new_hard = hard_count

                run = extend_run(suffix, parent_run, codon)
                if run > cfg.max_homopolymer:
                    new_score -= weights.homopolymer * (run - cfg.max_homopolymer)
                    new_hard += 1
                elif run >= cfg.max_homopolymer - 1:
                    # Staying one base below the limit is fragile: a slightly
                    # worse codon now may avoid a dead end at the next step.
                    new_score -= 0.25 * weights.homopolymer * (
                        run - (cfg.max_homopolymer - 2)
                    )

                # Project the current window to its final length with the GC
                # target.  Without this look-ahead a path that is already too
                # GC-rich is committed before the full window is visible.
                if window_bounds is not None and cfg.gc_target is not None:
                    span = min(len(tail), cfg.window)
                    span_gc = tail[-span:].count("G") + tail[-span:].count("C")
                    if len(tail) >= cfg.window:
                        actual = span_gc / cfg.window
                        if actual < window_bounds[0] - 1e-9 or actual > window_bounds[1] + 1e-9:
                            # A completed window cannot be repaired later, so
                            # treat it as a persistent hard violation.
                            new_score -= 50.0
                            new_hard += 1
                    else:
                        projected = (
                            span_gc + cfg.gc_target * (cfg.window - span)
                        ) / cfg.window
                        if projected < window_bounds[0]:
                            new_score -= weights.gc_window * (
                                window_bounds[0] - projected
                            )
                        elif projected > window_bounds[1]:
                            new_score -= weights.gc_window * (
                                projected - window_bounds[1]
                            )

                if overall_bounds is not None and cfg.gc_target is not None:
                    projected_total = (
                        gc_total
                        + codon_gc
                        + cfg.gc_target * (total_nt - current_nt)
                    ) / total_nt
                    if projected_total < overall_bounds[0]:
                        new_score -= weights.overall_gc * (
                            overall_bounds[0] - projected_total
                        )
                    elif projected_total > overall_bounds[1]:
                        new_score -= weights.overall_gc * (
                            projected_total - overall_bounds[1]
                        )

                sites = count_new_sites(suffix, codon, enzymes)
                if sites:
                    new_score -= weights.restriction_site * sites
                    new_hard += sites

                if motifs:
                    motif_hits = count_new_motifs(suffix, codon, motifs)
                    if motif_hits:
                        new_score -= weights.shine_dalgarno * motif_hits

                entry: BeamEntry = (
                    new_score,
                    tail[-keep:],
                    gc_total + codon_gc,
                    new_hard,
                    parent_index,
                    codon,
                    run,
                )
                (hard_pool if new_hard == 0 else soft_pool).append(entry)

        pool = hard_pool if hard_pool else soft_pool
        if not pool:
            raise RuntimeError("no candidate codons available for the given constraints")
        pool.sort(key=lambda item: (-item[0], item[1], item[5]))
        beam = pool[: cfg.beam_width]
        if cfg.beam_width > 1 and not any(entry[3] == 0 for entry in beam):
            clean = next((entry for entry in pool if entry[3] == 0), None)
            if clean is not None:
                beam[-1] = clean
        history.append(beam)

    stop_codon = preferred_stop_codon(table) if cfg.add_stop else ""
    best: Optional[Tuple[float, int]] = None
    for index, (score, suffix, gc_total, hard_count, _, _, run) in enumerate(beam):
        final_score = score
        final_hard = hard_count
        tail = suffix
        if stop_codon:
            tail = suffix + stop_codon
            stop_run = extend_run(suffix, run, stop_codon)
            if stop_run > cfg.max_homopolymer:
                final_score -= weights.homopolymer * (stop_run - cfg.max_homopolymer)
                final_hard += 1
            sites = count_new_sites(suffix, stop_codon, enzymes)
            if sites:
                final_score -= weights.restriction_site * sites
                final_hard += sites
            if motifs:
                final_score -= weights.shine_dalgarno * count_new_motifs(
                    suffix, stop_codon, motifs
                )
            codon_gc = stop_codon.count("G") + stop_codon.count("C")
            total_gc = gc_total + codon_gc
        else:
            total_gc = gc_total

        if overall_bounds is not None:
            total_length = len(protein) * 3 + len(stop_codon)
            fraction = total_gc / total_length
            if fraction < overall_bounds[0]:
                final_score -= weights.overall_gc * (overall_bounds[0] - fraction)
            elif fraction > overall_bounds[1]:
                final_score -= weights.overall_gc * (fraction - overall_bounds[1])

        # Strongly prefer sequences that satisfy all hard constraints.
        final_score -= 1000.0 * final_hard
        if best is None or final_score > best[0]:
            best = (final_score, index)

    if best is None:
        raise RuntimeError("codon optimisation failed to produce a sequence")

    chosen = best[1]
    codons: List[str] = []
    index = chosen
    for step in range(len(history) - 1, -1, -1):
        entry = history[step][index]
        codons.append(entry[5])
        index = entry[4]
    codons.reverse()
    if stop_codon:
        codons.append(stop_codon)

    scan_config = cfg.constraint_config()
    if cfg.repair:
        codons = _adjust_overall_gc(codons, table, cfg)
        dna = "".join(codons)
        metrics = scan(dna, scan_config)
        dna, metrics = _repair(dna, table, cfg, metrics)
    else:
        dna = "".join(codons)
        metrics = scan(dna, scan_config)

    translated = translate(dna)
    expected = protein + ("*" if cfg.add_stop else "")
    if translated != expected:
        raise RuntimeError("internal error: optimised sequence does not translate correctly")

    metrics.update(
        {
            "cai": round(table.cai(dna), 6),
            "gc3s": round(table.gc3s(dna), 6),
            "enc": table.enc(dna),
            "input_kind": input_kind,
            "host_table": table.name,
            "protein_ok": True,
        }
    )
    runtime_ms = (time.perf_counter() - started) * 1000.0
    config_payload = asdict(cfg)
    config_payload["weights"] = asdict(cfg.weights)

    return OptimizationResult(
        dna=dna,
        protein=protein,
        host=table.name,
        metrics=metrics,
        violations=list(metrics["violations"]),  # type: ignore[arg-type]
        runtime_ms=runtime_ms,
        beam_width=cfg.beam_width,
        config=config_payload,
    )

"""Sequence constraints used by the optimiser and the ``check`` command."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .genetic_code import normalize_dna, reverse_complement, validate_dna


@dataclass(frozen=True)
class Enzyme:
    name: str
    site: str


# Common cloning and type-IIS sites.  Avoiding them in a synthetic gene makes
# the sequence easier to assemble and to move between vectors.
COMMON_ENZYMES: Tuple[Enzyme, ...] = (
    Enzyme("EcoRI", "GAATTC"),
    Enzyme("BamHI", "GGATCC"),
    Enzyme("HindIII", "AAGCTT"),
    Enzyme("XhoI", "CTCGAG"),
    Enzyme("NotI", "GCGGCCGC"),
    Enzyme("NdeI", "CATATG"),
    Enzyme("XbaI", "TCTAGA"),
    Enzyme("SacI", "GAGCTC"),
    Enzyme("KpnI", "GGTACC"),
    Enzyme("SalI", "GTCGAC"),
    Enzyme("PstI", "CTGCAG"),
    Enzyme("SpeI", "ACTAGT"),
    Enzyme("NcoI", "CCATGG"),
    Enzyme("SmaI", "CCCGGG"),
    Enzyme("BsaI", "GGTCTC"),
    Enzyme("BsmBI", "CGTCTC"),
)

ENZYME_BY_NAME: Dict[str, Enzyme] = {enzyme.name.lower(): enzyme for enzyme in COMMON_ENZYMES}
DEFAULT_ENZYME_NAMES: Tuple[str, ...] = tuple(enzyme.name for enzyme in COMMON_ENZYMES)
SHINE_DALGARNO_MOTIFS: Tuple[str, ...] = ("AGGAGG", "GGAGG")


def resolve_enzymes(names: Optional[Iterable[str]]) -> Tuple[Enzyme, ...]:
    """Resolve enzyme names; ``None`` or ``"none"`` disables site avoidance."""
    if names is None:
        return COMMON_ENZYMES
    values = [str(name).strip() for name in names if str(name).strip()]
    if not values or any(value.lower() == "none" for value in values):
        return ()
    if len(values) == 1 and values[0].lower() == "common":
        return COMMON_ENZYMES
    resolved: List[Enzyme] = []
    for value in values:
        enzyme = ENZYME_BY_NAME.get(value.lower())
        if enzyme is None:
            known = ", ".join(enzyme.name for enzyme in COMMON_ENZYMES)
            raise ValueError(f"unknown enzyme '{value}' (known: {known})")
        if enzyme not in resolved:
            resolved.append(enzyme)
    return tuple(resolved)


@dataclass
class ConstraintConfig:
    """Constraints applied to a coding sequence.

    ``gc_target`` is checked over the whole sequence with ``gc_tolerance`` and
    over sliding windows with the wider ``window_tolerance``.  Restriction
    sites, homopolymer runs and Shine-Dalgarno-like motifs are checked on both
    strands where relevant.
    """

    gc_target: Optional[float] = 0.50
    gc_tolerance: float = 0.05
    window: int = 60
    window_tolerance: float = 0.20
    max_homopolymer: int = 6
    enzymes: Tuple[str, ...] = DEFAULT_ENZYME_NAMES
    avoid_shine_dalgarno: bool = True

    def __post_init__(self) -> None:
        if self.gc_target is not None and not 0.0 <= self.gc_target <= 1.0:
            raise ValueError("gc_target must be between 0 and 1")
        if not 0.0 <= self.gc_tolerance <= 0.5:
            raise ValueError("gc_tolerance must be between 0 and 0.5")
        if self.window < 3:
            raise ValueError("window must be at least 3")
        if not 0.0 <= self.window_tolerance <= 0.5:
            raise ValueError("window_tolerance must be between 0 and 0.5")
        if self.max_homopolymer < 2:
            raise ValueError("max_homopolymer must be at least 2")

    @property
    def gc_bounds(self) -> Optional[Tuple[float, float]]:
        if self.gc_target is None:
            return None
        return (
            max(0.0, self.gc_target - self.gc_tolerance),
            min(1.0, self.gc_target + self.gc_tolerance),
        )

    @property
    def window_bounds(self) -> Optional[Tuple[float, float]]:
        if self.gc_target is None:
            return None
        return (
            max(0.0, self.gc_target - self.window_tolerance),
            min(1.0, self.gc_target + self.window_tolerance),
        )

    @property
    def enzyme_objects(self) -> Tuple[Enzyme, ...]:
        return resolve_enzymes(self.enzymes)


def gc_fraction(sequence: str) -> float:
    dna = normalize_dna(sequence)
    if not dna:
        raise ValueError("sequence is empty")
    return sum(base in "GC" for base in dna) / len(dna)


def gc_windows(sequence: str, window: int) -> List[Dict[str, float]]:
    """Sliding-window GC fractions (window is clipped to the sequence length)."""
    dna = normalize_dna(sequence)
    if not dna:
        raise ValueError("sequence is empty")
    if window < 3:
        raise ValueError("window must be at least 3")
    size = min(window, len(dna))
    flags = [1 if base in "GC" else 0 for base in dna]
    total = sum(flags[:size])
    windows: List[Dict[str, float]] = [{"start": 0, "gc": total / size}]
    for start in range(1, len(dna) - size + 1):
        total += flags[start + size - 1] - flags[start - 1]
        windows.append({"start": start, "gc": total / size})
    return windows


def longest_homopolymer(sequence: str) -> int:
    """Length of the longest run of a single base."""
    dna = normalize_dna(sequence)
    if not dna:
        return 0
    longest = current = 1
    for previous, base in zip(dna, dna[1:]):
        current = current + 1 if base == previous else 1
        longest = max(longest, current)
    return longest


def find_homopolymers(sequence: str, minimum: int) -> List[Dict[str, object]]:
    """Return runs of at least *minimum* identical bases."""
    dna = normalize_dna(sequence)
    runs: List[Dict[str, object]] = []
    start = 0
    for index in range(1, len(dna) + 1):
        if index == len(dna) or dna[index] != dna[start]:
            length = index - start
            if length >= minimum:
                runs.append({"base": dna[start], "start": start, "length": length})
            start = index
    return runs


def find_restriction_sites(
    sequence: str,
    enzymes: Sequence[Enzyme] = COMMON_ENZYMES,
) -> List[Dict[str, object]]:
    """Find enzyme recognition sites on both strands."""
    dna = validate_dna(sequence)
    hits: List[Dict[str, object]] = []
    seen = set()
    for enzyme in enzymes:
        site = enzyme.site
        for start in _find_all(dna, site):
            key = (enzyme.name, start, "+")
            if key not in seen:
                seen.add(key)
                hits.append(
                    {"enzyme": enzyme.name, "site": site, "position": start, "strand": "+"}
                )
        reverse_site = reverse_complement(site)
        if reverse_site != site:
            for start in _find_all(dna, reverse_site):
                key = (enzyme.name, start, "-")
                if key not in seen:
                    seen.add(key)
                    hits.append(
                        {
                            "enzyme": enzyme.name,
                            "site": reverse_site,
                            "position": start,
                            "strand": "-",
                        }
                    )
    hits.sort(key=lambda hit: (int(hit["position"]), str(hit["enzyme"]), str(hit["strand"])))
    return hits


def find_motifs(sequence: str, motifs: Sequence[str]) -> List[Dict[str, object]]:
    """Find the given motifs on the plus strand, de-duplicated by position."""
    dna = normalize_dna(sequence)
    hits: List[Dict[str, object]] = []
    seen = set()
    for motif in motifs:
        motif = motif.upper().replace("U", "T")
        for start in _find_all(dna, motif):
            key = (start, motif)
            if key not in seen:
                seen.add(key)
                hits.append({"motif": motif, "position": start})
    hits.sort(key=lambda hit: (int(hit["position"]), str(hit["motif"])))
    return hits


def _find_all(sequence: str, motif: str) -> List[int]:
    positions: List[int] = []
    start = sequence.find(motif)
    while start != -1:
        positions.append(start)
        start = sequence.find(motif, start + 1)
    return positions


def count_new_sites(prefix: str, codon: str, enzymes: Sequence[Enzyme]) -> int:
    """Count sites that overlap *codon* when appended to *prefix*.

    ``prefix`` may be a suffix of the full sequence; sites entirely inside it
    were already counted in an earlier step.
    """
    tail = prefix + codon
    boundary = len(prefix)
    count = 0
    for enzyme in enzymes:
        site = enzyme.site
        for start in _find_all(tail, site):
            if start + len(site) > boundary:
                count += 1
        reverse_site = reverse_complement(site)
        if reverse_site != site:
            for start in _find_all(tail, reverse_site):
                if start + len(reverse_site) > boundary:
                    count += 1
    return count


def count_new_motifs(prefix: str, codon: str, motifs: Sequence[str]) -> int:
    """Count motif occurrences that overlap the newly appended codon."""
    tail = prefix + codon
    boundary = len(prefix)
    count = 0
    for motif in motifs:
        for start in _find_all(tail, motif):
            if start + len(motif) > boundary:
                count += 1
    return count


def trailing_run(sequence: str) -> int:
    """Length of the homopolymer run at the 3' end."""
    if not sequence:
        return 0
    last = sequence[-1]
    length = 0
    for base in reversed(sequence):
        if base != last:
            break
        length += 1
    return length


def extend_run(sequence: str, run: int, codon: str) -> int:
    """Length of the trailing run after appending *codon* to *sequence*.

    ``run`` must be the trailing-run length of ``sequence``; passing it avoids
    rescanning the whole prefix for every candidate codon.
    """
    if not sequence:
        run = 0
    last = sequence[-1] if sequence else ""
    for base in codon:
        if base == last:
            run += 1
        else:
            last = base
            run = 1
    return run


def scan(sequence: str, config: Optional[ConstraintConfig] = None) -> Dict[str, object]:
    """Scan a DNA sequence and return metrics plus a list of violations."""
    cfg = config or ConstraintConfig()
    dna = validate_dna(sequence)
    enzymes = cfg.enzyme_objects

    sites = find_restriction_sites(dna, enzymes)
    sd_hits = find_motifs(dna, SHINE_DALGARNO_MOTIFS) if cfg.avoid_shine_dalgarno else []
    homopolymers = find_homopolymers(dna, cfg.max_homopolymer + 1)
    windows = gc_windows(dna, cfg.window)
    overall_gc = gc_fraction(dna)
    longest_run = longest_homopolymer(dna)

    violations: List[Dict[str, object]] = []
    bounds = cfg.gc_bounds
    if bounds is not None and not bounds[0] - 1e-9 <= overall_gc <= bounds[1] + 1e-9:
        violations.append(
            {
                "type": "overall_gc",
                "position": 0,
                "message": (
                    f"overall GC {overall_gc:.4f} outside "
                    f"[{bounds[0]:.4f}, {bounds[1]:.4f}]"
                ),
            }
        )

    window_bounds = cfg.window_bounds
    outside_windows = 0
    violating_windows: List[Dict[str, object]] = []
    if window_bounds is not None:
        for window in windows:
            fraction = float(window["gc"])
            if not window_bounds[0] - 1e-9 <= fraction <= window_bounds[1] + 1e-9:
                outside_windows += 1
                violating_windows.append(window)
        if outside_windows:
            violations.append(
                {
                    "type": "gc_window",
                    "position": 0,
                    "message": (
                        f"{outside_windows} window(s) outside "
                        f"[{window_bounds[0]:.4f}, {window_bounds[1]:.4f}]"
                    ),
                }
            )

    for run in homopolymers:
        violations.append(
            {
                "type": "homopolymer",
                "position": run["start"],
                "message": f"{run['base']} x {run['length']} at {run['start']}",
            }
        )

    for site in sites:
        violations.append(
            {
                "type": "restriction_site",
                "position": site["position"],
                "message": (
                    f"{site['enzyme']} ({site['site']}) at {site['position']} "
                    f"on the {site['strand']} strand"
                ),
            }
        )

    for hit in sd_hits:
        violations.append(
            {
                "type": "shine_dalgarno",
                "position": hit["position"],
                "message": f"{hit['motif']} at {hit['position']}",
            }
        )

    return {
        "length": len(dna),
        "gc": round(overall_gc, 6),
        "gc_target": cfg.gc_target,
        "gc_tolerance": cfg.gc_tolerance,
        "gc_windows": {
            "count": len(windows),
            "min": round(min(float(w["gc"]) for w in windows), 6),
            "max": round(max(float(w["gc"]) for w in windows), 6),
            "outside": outside_windows,
            "violating": violating_windows,
        },
        "max_homopolymer": longest_run,
        "homopolymers": homopolymers,
        "restriction_site_count": len(sites),
        "restriction_sites": sites,
        "shine_dalgarno_count": len(sd_hits),
        "shine_dalgarno": sd_hits,
        "violations": violations,
        "ok": not violations,
    }

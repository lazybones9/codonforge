"""Codon usage statistics: RSCU, relative adaptiveness, CAI, ENC and GC3s."""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from statistics import mean
from typing import Dict, Iterable, Mapping, Optional, Sequence, Union

from .genetic_code import (
    AA_TO_CODONS,
    CODONS,
    GENETIC_CODE,
    SENSE_CODONS,
    normalize_dna,
    validate_dna,
)
from .seqio import SeqRecord

# A small floor avoids log(0) for codons that are absent from a custom table.
# It only affects tables built from small, incomplete CDS sets; the bundled
# tables contain every codon.
ADAPTIVENESS_FLOOR = 0.01


def _as_count(value: object, codon: str) -> int:
    try:
        count = int(value)  # type: ignore[arg-type]
    except (TypeError, ValueError) as exc:
        raise ValueError(f"count for codon {codon} is not an integer: {value!r}") from exc
    if count < 0:
        raise ValueError(f"count for codon {codon} is negative")
    return count


@dataclass
class CodonUsage:
    """A codon usage table.

    Counts are stored for all 64 codons (stop codons included) so that the
    table can be written back without losing information.  All derived
    statistics except the raw frequency ignore stop codons.
    """

    counts: Dict[str, int]
    name: str = "custom"
    metadata: Dict[str, object] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.counts = {codon: _as_count(self.counts.get(codon, 0), codon) for codon in CODONS}

    # ------------------------------------------------------------------
    # Construction
    # ------------------------------------------------------------------
    @classmethod
    def from_counts(
        cls,
        counts: Mapping[str, int],
        *,
        name: str = "custom",
        metadata: Optional[Mapping[str, object]] = None,
    ) -> "CodonUsage":
        return cls(dict(counts), name=name, metadata=dict(metadata or {}))

    @classmethod
    def from_records(
        cls,
        records: Sequence[SeqRecord],
        *,
        name: str = "custom",
        metadata: Optional[Mapping[str, object]] = None,
    ) -> "CodonUsage":
        counts = {codon: 0 for codon in CODONS}
        total_codons = 0
        for record in records:
            dna = validate_dna(record.sequence)
            if len(dna) % 3:
                raise ValueError(
                    f"record '{record.id}' length {len(dna)} is not a multiple of three"
                )
            for index in range(0, len(dna), 3):
                counts[dna[index : index + 3]] += 1
            total_codons += len(dna) // 3
        if not total_codons:
            raise ValueError("no codons found in the input records")
        meta = dict(metadata or {})
        meta.setdefault("cds_count", len(records))
        meta.setdefault("codon_count", total_codons)
        return cls(counts, name=name, metadata=meta)

    @classmethod
    def from_fasta(cls, path: Union[str, Path], **kwargs: object) -> "CodonUsage":
        from .seqio import read_fasta

        return cls.from_records(read_fasta(path), **kwargs)  # type: ignore[arg-type]

    @classmethod
    def from_dict(cls, payload: Mapping[str, object]) -> "CodonUsage":
        counts = payload.get("counts")
        if not isinstance(counts, Mapping):
            raise ValueError("codon usage JSON must contain a 'counts' object")
        metadata = {key: value for key, value in payload.items() if key != "counts"}
        return cls(
            {str(codon): _as_count(value, str(codon)) for codon, value in counts.items()},
            name=str(payload.get("name", "custom")),
            metadata=metadata,
        )

    @classmethod
    def from_json(cls, path: Union[str, Path]) -> "CodonUsage":
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))

    # ------------------------------------------------------------------
    # Serialisation
    # ------------------------------------------------------------------
    def to_dict(self) -> Dict[str, object]:
        payload: Dict[str, object] = {
            "schema_version": 1,
            "name": self.name,
            **self.metadata,
            "counts": dict(sorted(self.counts.items())),
        }
        return payload

    def to_json(
        self,
        path: Union[str, Path],
        *,
        per_thousand: bool = True,
    ) -> None:
        payload = self.to_dict()
        if per_thousand:
            payload["per_thousand"] = {
                codon: round(self.per_thousand(codon), 4) for codon in CODONS
            }
        Path(path).write_text(
            json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
            newline="\n",
        )

    # ------------------------------------------------------------------
    # Basic statistics
    # ------------------------------------------------------------------
    @property
    def total_codons(self) -> int:
        return sum(self.counts.values())

    @property
    def total_sense_codons(self) -> int:
        return sum(self.counts[codon] for codon in SENSE_CODONS)

    def frequency(self, codon: str) -> float:
        codon = codon.upper().replace("U", "T")
        total = self.total_codons
        return self.counts.get(codon, 0) / total if total else 0.0

    def per_thousand(self, codon: str) -> float:
        return self.frequency(codon) * 1000.0

    def rscu(self, codon: str) -> float:
        """Relative synonymous codon usage (RSCU)."""
        codon = codon.upper().replace("U", "T")
        amino_acid = GENETIC_CODE.get(codon)
        if amino_acid is None or amino_acid == "*":
            return 0.0
        synonyms = AA_TO_CODONS[amino_acid]
        total = sum(self.counts[c] for c in synonyms)
        if total == 0:
            return 0.0
        return self.counts[codon] * len(synonyms) / total

    def relative_adaptiveness(self, codon: str) -> float:
        """Relative adaptiveness ``w`` used by CAI.

        ``w`` is the codon count divided by the count of the most frequent
        synonymous codon.  A floor of :data:`ADAPTIVENESS_FLOOR` is applied so
        that a codon absent from a custom table still yields a finite CAI.
        """
        codon = codon.upper().replace("U", "T")
        amino_acid = GENETIC_CODE.get(codon)
        if amino_acid is None or amino_acid == "*":
            return 0.0
        synonyms = AA_TO_CODONS[amino_acid]
        maximum = max(self.counts[c] for c in synonyms)
        if maximum == 0:
            return ADAPTIVENESS_FLOOR
        value = self.counts[codon] / maximum
        return max(value, ADAPTIVENESS_FLOOR)

    def _sense_codons(self, sequence: str) -> list[str]:
        dna = normalize_dna(sequence)
        validate_dna(dna)
        if len(dna) % 3:
            raise ValueError("DNA length is not a multiple of three")
        codons = [dna[i : i + 3] for i in range(0, len(dna), 3)]
        return [codon for codon in codons if GENETIC_CODE[codon] != "*"]

    # ------------------------------------------------------------------
    # Gene-level indices
    # ------------------------------------------------------------------
    def cai(self, sequence: str) -> float:
        """Codon adaptation index (0 < CAI <= 1)."""
        codons = self._sense_codons(sequence)
        if not codons:
            raise ValueError("cannot compute CAI without sense codons")
        logs = [math.log(self.relative_adaptiveness(codon)) for codon in codons]
        return math.exp(sum(logs) / len(logs))

    def gc(self, sequence: str) -> float:
        dna = normalize_dna(sequence)
        validate_dna(dna)
        return sum(base in "GC" for base in dna) / len(dna)

    def gc3s(self, sequence: str) -> float:
        """GC content at the third position of sense codons."""
        codons = self._sense_codons(sequence)
        if not codons:
            raise ValueError("cannot compute GC3s without sense codons")
        return sum(codon[2] in "GC" for codon in codons) / len(codons)

    def enc(self, sequence: str) -> Optional[float]:
        """Effective number of codons (Wright, 1990).

        ``F_k`` is the average homozygosity of codon families with *k*
        synonymous codons.  ``None`` is returned when any degenerate family
        class is absent, because the index is then not comparable.
        """
        codons = self._sense_codons(sequence)
        if len(codons) < 20:
            return None
        counts = {codon: 0 for codon in SENSE_CODONS}
        for codon in codons:
            counts[codon] += 1

        families: Dict[int, list[float]] = {2: [], 3: [], 4: [], 6: []}
        for amino_acid, synonyms in AA_TO_CODONS.items():
            size = len(synonyms)
            if size not in families:
                continue
            total = sum(counts[codon] for codon in synonyms)
            if total == 0:
                continue
            homozygosity = sum((counts[codon] / total) ** 2 for codon in synonyms)
            families[size].append(homozygosity)

        if any(not values for values in families.values()):
            return None
        f2, f3, f4, f6 = (mean(values) for values in families.values())
        return 2.0 + 9.0 / f2 + 1.0 / f3 + 5.0 / f4 + 3.0 / f6

    def summary(self, sequence: str) -> Dict[str, object]:
        """Return a JSON-serialisable summary for one sequence."""
        return {
            "length_nt": len(normalize_dna(sequence)),
            "length_aa": len(self._sense_codons(sequence)),
            "cai": round(self.cai(sequence), 6),
            "gc": round(self.gc(sequence), 6),
            "gc3s": round(self.gc3s(sequence), 6),
            "enc": None if self.enc(sequence) is None else round(self.enc(sequence), 4),  # type: ignore[arg-type]
        }


def build_usage_table(
    records: Iterable[SeqRecord],
    *,
    name: str = "custom",
) -> CodonUsage:
    """Convenience wrapper around :meth:`CodonUsage.from_records`."""
    return CodonUsage.from_records(list(records), name=name)

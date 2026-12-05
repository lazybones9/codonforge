"""Minimal, dependency-free FASTA reading and writing."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Sequence, Union


@dataclass(frozen=True)
class SeqRecord:
    """A single FASTA record."""

    id: str
    description: str
    sequence: str

    @property
    def header(self) -> str:
        return f"{self.id} {self.description}".strip()


def parse_fasta(text: str) -> List[SeqRecord]:
    """Parse FASTA text into records.

    Sequence lines are concatenated after removing whitespace; the sequence is
    upper-cased.  Empty records are rejected.
    """
    records: List[SeqRecord] = []
    header: str | None = None
    chunks: List[str] = []

    def flush() -> None:
        nonlocal header, chunks
        if header is None:
            return
        sequence = "".join(chunks).upper()
        if not sequence:
            raise ValueError(f"FASTA record '{header}' has an empty sequence")
        parts = header.split(maxsplit=1)
        records.append(
            SeqRecord(
                id=parts[0],
                description=parts[1] if len(parts) > 1 else "",
                sequence=sequence,
            )
        )
        header, chunks = None, []

    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            if not header:
                raise ValueError(f"empty FASTA header at line {line_number}")
        else:
            if header is None:
                raise ValueError(f"sequence data before the first header at line {line_number}")
            chunks.append("".join(line.split()))
    flush()

    if not records:
        raise ValueError("no FASTA records found")
    return records


def read_fasta(path: Union[str, Path]) -> List[SeqRecord]:
    """Read records from a FASTA file."""
    return parse_fasta(Path(path).read_text(encoding="utf-8"))


def write_fasta(
    records: Iterable[SeqRecord],
    path: Union[str, Path],
    *,
    width: int = 70,
) -> None:
    """Write records to a FASTA file with fixed line width."""
    if width < 1:
        raise ValueError("width must be positive")
    lines: List[str] = []
    for record in records:
        lines.append(f">{record.header}")
        sequence = record.sequence
        lines.extend(sequence[i : i + width] for i in range(0, len(sequence), width))
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii", newline="\n")


def format_fasta(records: Iterable[SeqRecord], *, width: int = 70) -> str:
    """Return FASTA text without touching the filesystem."""
    lines: List[str] = []
    for record in records:
        lines.append(f">{record.header}")
        sequence = record.sequence
        lines.extend(sequence[i : i + width] for i in range(0, len(sequence), width))
    return "\n".join(lines) + "\n"


def combined_sequence(records: Sequence[SeqRecord]) -> str:
    """Concatenate all records, useful for building a codon usage table."""
    return "".join(record.sequence for record in records)

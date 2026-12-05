"""Loading of the bundled codon usage tables."""

from __future__ import annotations

import json
from importlib import resources
from pathlib import Path
from typing import Dict, List, Union

from .usage import CodonUsage

BUILTIN_TABLES = {
    "ecoli": "Escherichia coli",
    "human": "Homo sapiens",
    "yeast": "Saccharomyces cerevisiae",
}

_ALIASES = {
    "e_coli": "ecoli",
    "e. coli": "ecoli",
    "ecoli_k12": "ecoli",
    "s. cerevisiae": "yeast",
    "scerevisiae": "yeast",
    "h. sapiens": "human",
    "hsapiens": "human",
}


def normalize_table_name(name: str) -> str:
    key = name.strip().lower()
    return _ALIASES.get(key, key)


def load_table(name_or_path: Union[str, Path]) -> CodonUsage:
    """Load a bundled table by key or a custom table from a JSON file."""
    candidate = Path(str(name_or_path))
    if candidate.exists():
        return CodonUsage.from_json(candidate)

    key = normalize_table_name(str(name_or_path))
    if key not in BUILTIN_TABLES:
        choices = ", ".join(sorted(BUILTIN_TABLES))
        raise ValueError(f"unknown codon usage table '{name_or_path}' (choose from {choices})")

    resource = resources.files("codonforge.data").joinpath(f"{key}.json")
    payload = json.loads(resource.read_text(encoding="utf-8"))
    return CodonUsage.from_dict(payload)


def list_tables() -> List[Dict[str, object]]:
    """Return metadata for all bundled tables."""
    result: List[Dict[str, object]] = []
    for key, label in BUILTIN_TABLES.items():
        table = load_table(key)
        result.append(
            {
                "key": key,
                "name": label,
                "cds_count": table.metadata.get("cds_count"),
                "codon_count": table.metadata.get("codon_count"),
                "source": table.metadata.get("source"),
                "retrieved": table.metadata.get("retrieved"),
            }
        )
    return result

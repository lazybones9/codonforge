#!/usr/bin/env python3
"""Fetch the public data used by CodonForge benchmarks.

Two kinds of data are retrieved:

1. Human RefSeq CDS sequences (mRNA records, CDS-only FASTA) from NCBI.
2. Codon usage tables from the Kazusa Codon Usage Database.

Every generated file records its source URL and retrieval date so that the
benchmark is reproducible and the provenance is auditable.  The script is
intentionally dependency-free.

Usage::

    python benchmarks/fetch_data.py
    python benchmarks/fetch_data.py --offline     # use the cached files only
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CDS_DIR = ROOT / "benchmarks" / "data" / "cds"
TABLE_DIR = ROOT / "src" / "codonforge" / "data"

# Gene symbol, RefSeq mRNA accession, short description.
GENES = [
    ("INS", "NM_000207.3", "insulin"),
    ("EPO", "NM_000799.4", "erythropoietin"),
    ("ALB", "NM_000477.7", "serum albumin"),
    ("ACTB", "NM_001101.5", "beta-actin"),
    ("GAPDH", "NM_002046.7", "glyceraldehyde-3-phosphate dehydrogenase"),
    ("TP53", "NM_000546.6", "tumor protein p53"),
    ("IL2", "NM_000586.4", "interleukin 2"),
    ("CSF2", "NM_000758.4", "colony stimulating factor 2"),
    ("HBA1", "NM_000558.5", "hemoglobin subunit alpha 1"),
    ("F8", "NM_000132.4", "coagulation factor VIII"),
]

# Host key, Kazusa species id, display name.
HOSTS = [
    ("ecoli", "37762", "Escherichia coli"),
    ("human", "9606", "Homo sapiens"),
    ("yeast", "4932", "Saccharomyces cerevisiae"),
]

USER_AGENT = "CodonForge/0.1 (academic course project)"
RETRIEVED = date.today().isoformat()


def fetch(url: str, *, retries: int = 3, pause: float = 0.4) -> str:
    """Fetch a URL as UTF-8 text with a small retry loop."""
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=60) as response:
                text = response.read().decode("utf-8", "replace")
            time.sleep(pause)
            return text
        except Exception as exc:  # pragma: no cover - network dependent
            last_error = exc
            print(f"  attempt {attempt}/{retries} failed: {exc}", file=sys.stderr)
            time.sleep(2 * attempt)
    raise RuntimeError(f"could not fetch {url}: {last_error}")


def wrap(sequence: str, width: int = 70) -> str:
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


def fetch_cds(gene: str, accession: str, description: str, *, force: bool) -> Path:
    """Download the CDS part of a RefSeq mRNA record."""
    CDS_DIR.mkdir(parents=True, exist_ok=True)
    path = CDS_DIR / f"{gene}.fasta"
    if path.exists() and not force:
        print(f"[cds] {gene}: cached")
        return path

    query = urllib.parse.urlencode(
        {
            "db": "nuccore",
            "id": accession,
            "rettype": "fasta_cds_na",
            "retmode": "text",
            "tool": "codonforge",
        }
    )
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{query}"
    text = fetch(url).strip()
    lines = text.splitlines()
    if len(lines) < 2 or not lines[0].startswith(">"):
        raise RuntimeError(f"unexpected NCBI response for {accession}: {text[:200]!r}")

    header, sequence = lines[0], "".join(line.strip() for line in lines[1:]).upper()
    if len(sequence) % 3:
        raise RuntimeError(f"{accession}: CDS length {len(sequence)} is not a multiple of 3")
    if not sequence.startswith("ATG"):
        raise RuntimeError(f"{accession}: CDS does not start with ATG")
    if sequence[-3:] not in {"TAA", "TAG", "TGA"}:
        raise RuntimeError(f"{accession}: CDS does not end with a stop codon")

    provenance = (
        f">{gene}|{accession} {description} | NCBI RefSeq CDS | retrieved {RETRIEVED}\n"
    )
    path.write_text(provenance + wrap(sequence) + "\n", encoding="ascii", newline="\n")
    print(f"[cds] {gene}: {len(sequence)} bp -> {path.name}")
    return path


def parse_kazusa(html: str, host: str, url: str) -> dict:
    """Parse a Kazusa ``showcodon.cgi`` page into a JSON-serialisable table."""
    plain = re.sub(r"<[^>]+>", " ", html)
    plain = re.sub(r"\s+", " ", plain)

    title = re.search(r"Codon usage table\s+(.+?)\s*\[", plain)
    name = title.group(1).strip() if title else host
    summary = re.search(r"(\d+)\s+CDS's\s*\(\s*(\d+)\s+codons\s*\)", plain)
    if not summary:
        raise RuntimeError(f"could not parse CDS/codon counts for {host}")
    cds_count, codon_count = int(summary.group(1)), int(summary.group(2))

    counts: dict[str, int] = {}
    per_thousand: dict[str, float] = {}
    for codon, freq, count in re.findall(r"([ACGTU]{3})\s+([0-9.]+)\(\s*([0-9]+)\)", plain):
        codon = codon.replace("U", "T")
        counts[codon] = int(count)
        per_thousand[codon] = float(freq)

    if len(counts) != 64:
        raise RuntimeError(f"{host}: parsed {len(counts)} codons, expected 64")
    if sum(counts.values()) != codon_count:
        raise RuntimeError(
            f"{host}: codon counts sum to {sum(counts.values())}, expected {codon_count}"
        )

    return {
        "schema_version": 1,
        "name": name,
        "host_key": host,
        "source": "Kazusa Codon Usage Database",
        "source_url": url,
        "citation": (
            "Nakamura Y, Gojobori T, Ikemura T. Codon usage tabulated from "
            "international DNA sequence databases: status for the year 2000. "
            "Nucleic Acids Research, 2000, 28(1): 292."
        ),
        "retrieved": RETRIEVED,
        "cds_count": cds_count,
        "codon_count": codon_count,
        "counts": dict(sorted(counts.items())),
        "per_thousand": dict(sorted(per_thousand.items())),
    }


def fetch_table(host: str, species_id: str, display_name: str, *, force: bool) -> Path:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    path = TABLE_DIR / f"{host}.json"
    if path.exists() and not force:
        print(f"[table] {host}: cached")
        return path

    url = f"https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species={species_id}"
    html = fetch(url)
    table = parse_kazusa(html, host, url)
    table["name"] = display_name
    path.write_text(
        json.dumps(table, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(
        f"[table] {host}: {table['cds_count']} CDS, "
        f"{table['codon_count']} codons -> {path.name}"
    )
    return path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="only use cached files")
    parser.add_argument("--force", action="store_true", help="re-download existing files")
    parser.add_argument("--skip-cds", action="store_true")
    parser.add_argument("--skip-tables", action="store_true")
    args = parser.parse_args(argv)

    if args.offline and args.force:
        parser.error("--offline and --force are mutually exclusive")

    if not args.skip_cds:
        print("Fetching human RefSeq CDS sequences from NCBI ...")
        for gene, accession, description in GENES:
            fetch_cds(gene, accession, description, force=args.force and not args.offline)

    if not args.skip_tables:
        print("Fetching codon usage tables from Kazusa ...")
        for host, species_id, display_name in HOSTS:
            fetch_table(
                host, species_id, display_name, force=args.force and not args.offline
            )

    print("Done.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

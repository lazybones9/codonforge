"""The standard genetic code (NCBI translation table 1).

The module deliberately contains no third-party dependencies.  Codons are
represented as DNA triplets (``T`` instead of ``U``) and amino acids as
one-letter IUPAC codes; ``*`` marks a stop codon.
"""

from __future__ import annotations

from functools import lru_cache
from typing import Dict, List, Tuple

BASES = "TCAG"
CODONS: Tuple[str, ...] = tuple(a + b + c for a in BASES for b in BASES for c in BASES)

# Standard genetic code (translation table 1).
GENETIC_CODE: Dict[str, str] = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}

STOP_CODONS: Tuple[str, ...] = ("TAA", "TAG", "TGA")
START_CODON = "ATG"
SENSE_CODONS: Tuple[str, ...] = tuple(c for c in CODONS if GENETIC_CODE[c] != "*")

AA_TO_CODONS: Dict[str, Tuple[str, ...]] = {}
for _codon in CODONS:
    _aa = GENETIC_CODE[_codon]
    if _aa != "*":
        AA_TO_CODONS.setdefault(_aa, []).append(_codon)
AA_TO_CODONS = {aa: tuple(sorted(codons)) for aa, codons in sorted(AA_TO_CODONS.items())}

AA_NAMES: Dict[str, str] = {
    "A": "Ala",
    "C": "Cys",
    "D": "Asp",
    "E": "Glu",
    "F": "Phe",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "K": "Lys",
    "L": "Leu",
    "M": "Met",
    "N": "Asn",
    "P": "Pro",
    "Q": "Gln",
    "R": "Arg",
    "S": "Ser",
    "T": "Thr",
    "V": "Val",
    "W": "Trp",
    "Y": "Tyr",
}

VALID_BASES = frozenset("ACGT")
VALID_PROTEIN = frozenset(AA_NAMES) | {"*"}


def normalize_dna(sequence: str) -> str:
    """Upper-case a DNA sequence and convert uracil to thymine."""
    return sequence.strip().upper().replace("U", "T")


def validate_dna(sequence: str, *, allow_ambiguous: bool = False) -> str:
    """Validate and normalise a DNA sequence.

    Parameters
    ----------
    sequence:
        Input sequence; case-insensitive, ``U`` is converted to ``T``.
    allow_ambiguous:
        When true, IUPAC ambiguity codes (``N``, ``R``, ``Y`` ...) are allowed.
        Translation and optimisation always require unambiguous bases.
    """
    dna = normalize_dna(sequence)
    if not dna:
        raise ValueError("DNA sequence is empty")
    allowed = VALID_BASES if not allow_ambiguous else frozenset("ACGTRYSWKMBDHVN")
    invalid = sorted(set(dna) - allowed)
    if invalid:
        raise ValueError(f"invalid DNA characters: {''.join(invalid)}")
    return dna


def validate_protein(sequence: str) -> str:
    """Validate a one-letter protein sequence (a trailing ``*`` is allowed)."""
    protein = sequence.strip().upper()
    if not protein:
        raise ValueError("protein sequence is empty")
    invalid = sorted(set(protein) - VALID_PROTEIN)
    if invalid:
        raise ValueError(f"invalid amino-acid characters: {''.join(invalid)}")
    return protein


def translate(sequence: str, *, to_stop: bool = False) -> str:
    """Translate a DNA sequence with the standard genetic code.

    ``to_stop=True`` stops at the first stop codon and does not include it.
    """
    dna = validate_dna(sequence)
    if len(dna) % 3:
        raise ValueError("DNA length is not a multiple of three")
    amino_acids: List[str] = []
    for index in range(0, len(dna), 3):
        amino_acid = GENETIC_CODE[dna[index : index + 3]]
        if amino_acid == "*" and to_stop:
            break
        amino_acids.append(amino_acid)
    return "".join(amino_acids)


@lru_cache(maxsize=512)
def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA sequence (memoised)."""
    dna = validate_dna(sequence, allow_ambiguous=True)
    table = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
    return dna.translate(table)[::-1]


def is_complete_cds(sequence: str) -> bool:
    """Return true when *sequence* is a complete, unambiguous CDS."""
    try:
        dna = validate_dna(sequence)
    except ValueError:
        return False
    if len(dna) % 3 or len(dna) < 6:
        return False
    if not dna.startswith(START_CODON) or dna[-3:] not in STOP_CODONS:
        return False
    return "*" not in translate(dna)[:-1]


def protein_length(sequence: str) -> int:
    """Number of amino acids encoded by a CDS, excluding the stop codon."""
    dna = validate_dna(sequence)
    if len(dna) % 3:
        raise ValueError("DNA length is not a multiple of three")
    return len(dna) // 3 - (1 if dna[-3:] in STOP_CODONS else 0)

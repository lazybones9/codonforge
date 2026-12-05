"""CodonForge: constraint-aware codon optimisation and sequence analysis."""

from .constraints import ConstraintConfig, scan
from .genetic_code import GENETIC_CODE, translate
from .optimize import OptimizeConfig, OptimizationResult, greedy_optimize, optimize
from .seqio import SeqRecord, read_fasta, write_fasta
from .tables import list_tables, load_table
from .usage import CodonUsage

__version__ = "0.1.0"

__all__ = [
    "CodonUsage",
    "ConstraintConfig",
    "GENETIC_CODE",
    "OptimizationResult",
    "OptimizeConfig",
    "SeqRecord",
    "greedy_optimize",
    "list_tables",
    "load_table",
    "optimize",
    "read_fasta",
    "scan",
    "translate",
    "write_fasta",
    "__version__",
]

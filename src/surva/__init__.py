"""Native surrogate variable analysis, adapted from Bioconductor sva."""

from ._combat import ComBatFit, combat
from ._combat_seq import ComBatSeqFit, combat_seq
from ._fsva import FSVAResult, fsva
from .core import DimensionEstimate, SVAResult, estimate_n_sv, f_pvalues, sva, svaseq

__version__ = "0.1.0rc2"
__all__ = [
    "ComBatFit",
    "ComBatSeqFit",
    "DimensionEstimate",
    "FSVAResult",
    "SVAResult",
    "combat",
    "combat_seq",
    "estimate_n_sv",
    "f_pvalues",
    "fsva",
    "sva",
    "svaseq",
]

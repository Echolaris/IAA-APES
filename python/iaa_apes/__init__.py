"""IAA-APES 公式级复现（Yardibi, Li, Stoica, Xue, Baggeroer, IEEE TAES 2010）。"""

from .algorithm import bic_score, find_peaks, iaa_apes, iaa_apes_bic, relax_refine
from .array import generate_data, steering_vector, uniform_grid

__all__ = [
    "steering_vector",
    "uniform_grid",
    "generate_data",
    "iaa_apes",
    "iaa_apes_bic",
    "relax_refine",
    "find_peaks",
    "bic_score",
]

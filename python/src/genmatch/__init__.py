"""Genetic matching in Python, after Sekhon's Matching::GenMatch.

Runs on NumPy and SciPy alone; neither Stata nor R is needed. GPL-3.0-only.
"""
from .api import GenMatch, GenMatchResult, gm_balance, gm_match
from .engine import BALANCE_COLUMNS

__version__ = "0.6.1"
__all__ = ["GenMatch", "GenMatchResult", "gm_match", "gm_balance", "BALANCE_COLUMNS"]

"""Guard the existing raw-PAE scorer with an observable chain and dimensional contract."""
import sys
from numbers import Integral
from pathlib import Path

import numpy as np

PROJECT = Path(__file__).resolve().parents[3]
BRIDGE = PROJECT / "evaluations/two-track-calibration-20261125/bridge"
sys.path.insert(0, str(BRIDGE))

from review import scores as legacy_scores

TARGET_CHAINS = {"TL1A": (("A", 180), ("B", 180), ("C", 180)), "IL7RA": (("A", 219),)}

def score_pae(pae, track, ordered_chains, token_chains=None):
    """Score native PAE using observed coordinate order and optional predictor token order.

    A PAE tensor without embedded token labels cannot independently certify its order.
    Pass the recorded predictor token-chain metadata when available.
    """
    if track not in TARGET_CHAINS:
        raise ValueError("unknown_track")
    chains = tuple(tuple(pair) for pair in ordered_chains)
    target = TARGET_CHAINS[track]
    if len(chains) != len(target) + 1 or chains[:-1] != target:
        raise ValueError("unexpected_target_chain_order_or_length")
    if not isinstance(chains[-1], (tuple, list)) or len(chains[-1]) != 2:
        raise ValueError("unexpected_binder_chain_or_length")
    chain, length = chains[-1]
    if chain != "D" or isinstance(length, bool) or not isinstance(length, Integral) or not 40 <= length <= 100:
        raise ValueError("unexpected_binder_chain_or_length")

    if token_chains is not None and tuple(tuple(pair) for pair in token_chains) != tuple(tuple(pair) for pair in chains):
        raise ValueError("predictor_token_chain_order_mismatch")
    n = sum(chain_length for _, chain_length in chains)
    if not isinstance(pae, np.ndarray) or pae.ndim != 2 or pae.shape != (n, n):
        raise ValueError("pae_dimensions_do_not_match_coordinate_chains")
    if pae.dtype.kind not in "fiu" or not np.isfinite(pae).all() or (pae < 0).any():
        raise ValueError("pae_must_be_finite_nonnegative_numeric")
    return legacy_scores(pae, track)

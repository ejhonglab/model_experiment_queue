#!/usr/bin/env python3
"""E185, APL as glomerulus channels mixed by a measured pair matrix (experiment_priorities.md E185; the shared
directory's notes/new_directions_2026-12-14.md, entry E185, planned by a Fable subagent, claude-fable-5-2, spawned from
atlas 2026-12-14 11:28; approved by Tom 2026-12-14 about 11:20). One APL unit per glomerulus with boutons in the
hemibrain's calyx: each bouton and claw is inhibited by its own glomerulus's unit, and its drive to APL is spread over
the units by (1 - beta) x equal shares + beta x a row-normalized pair matrix. Reads at fixed values named beforehand;
no fit, no search, no olfsysm change.

STUB (interface first): the bodies raising NotImplementedError are being written.
"""
from __future__ import annotations

from typing import Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

EXPERIMENT = 'E185_glomerulus_apl_channels'
SCRIPT = 'experiments/E185_glomerulus_apl_channels.py'
PANEL = 'megamat'
IDENTITY_WIRING = 'P3'
BETAS: Tuple[float, ...] = (0.25, 0.5, 1.0)
MATRICES: Tuple[str, ...] = ('own', 'coact', 'prox')


def pair_matrix(kind: str, units: Sequence[str], coact: Optional[pd.DataFrame] = None,
                prox: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """The pair matrix `kind` ('own', 'coact', 'prox') over `units`, before row normalization."""
    raise NotImplementedError


def mixing(pair: pd.DataFrame, beta: float) -> pd.DataFrame:
    """(1 - beta) x equal shares + beta x `pair` row-normalized: units x units, each row summing to 1."""
    raise NotImplementedError


def channel_tables(W: pd.DataFrame, units: Sequence[str], mix: pd.DataFrame, name: str):
    """kcq.apl_units.UnitTables for a claw x bouton wiring: to the units each claw's and bouton's row of `mix` by its
    glomerulus; from the units its own glomerulus's unit."""
    raise NotImplementedError


def run_read(arm: str, wiring: str, lock: Optional[Mapping] = None) -> dict:
    """One read: the family's weights (E183's base F), the arm's unit tables set on the built model, both rates held
    (E161's hold), both conditions run with the claws read with their own unit's inhibition."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()

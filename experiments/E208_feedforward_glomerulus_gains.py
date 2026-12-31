#!/usr/bin/env python3
"""E208, feedforward gains by glomerulus, on the PN->KC weights and at the ORN->PN step, fitted on megamat's stages at
the fitted model (stub: signatures and docstrings; the bodies follow).

The design is the entry's (planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-31 10:42, from Tom's
question of 2026-12-31 in hal's terminal; the shared directory's notes/dec31_feedforward_entries.txt, "E208 —"). Not in
the priority list yet: the lock is a draft and every read is refused until it is final.
"""
from __future__ import annotations

from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

EXPERIMENT = 'E208_feedforward_glomerulus_gains'
FF_SITES: Tuple[str, ...] = ('pnkc', 'ornpn')       # K, the PN->KC weights; P, the ORN->PN step
CELLS: Dict[str, Tuple[str, ...]] = {'K': ('pnkc',), 'P': ('ornpn',), 'KP': ('pnkc', 'ornpn')}


def scale_wiring(W: pd.DataFrame, gains: Mapping[str, float]) -> pd.DataFrame:
    """Site K: the claw x bouton matrix with every claw's weight times the factor of its bouton's glomerulus (E163's
    `scale_columns`; a glomerulus without a gain keeps 1)."""
    raise NotImplementedError


def pn_table(stage, gains: Mapping[str, float]) -> Tuple[pd.DataFrame, dict]:
    """Site P: the fitted model's PN rates (glomeruli x odors, Hz) with one factor per glomerulus on the drive that its
    PN reads from its own ORN terminals, the normalization reading the recorded input (E135's `Terms` gains, reading
    'preset'), for olfsysm's `pn_rates` option; with the record of what was clipped to the PN's reachable rates."""
    raise NotImplementedError


def run_read(row: Mapping) -> dict:
    """One listed read without claiming or saving: the fitted model with the row's gains, both response rates held."""
    raise NotImplementedError


def part_identity(log=print) -> dict:
    """Step 0's six reads: every gain at 1 at K and at P, and the fitted model's own table through the option, on the
    hemibrain's wiring and one re-draw, against the fitted model's saved megamat runs."""
    raise NotImplementedError


def part_advance(log=print) -> dict:
    """Lists the next reads of the maps, fits, tests, the gated steps 4 to 6, by the lock's stop rules, gates and cap."""
    raise NotImplementedError


def part_read(lane: str, reverse: bool = False, reclaim: bool = False, max_rss_gb: Optional[float] = None,
              log=print) -> int:
    """A lane of the read list, by claims, resumable (E190's protocol)."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The classes, the outcome's letters and the readings beside (no simulation)."""
    raise NotImplementedError


def outcome_of(state: Mapping) -> dict:
    """The first of (z), (d), (c), (b), (a) that applies, with (e) and (f) beside (pure)."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> int:
    raise NotImplementedError


if __name__ == '__main__':
    raise SystemExit(main())

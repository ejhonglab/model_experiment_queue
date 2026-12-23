#!/usr/bin/env python3
"""E204, the PN dendrites' fall over the pulse given to the saved models' PN stage as levels (experiment_priorities.md
E204; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43; moved in by viki 2026-12-22
18:08 under the idle-host rule; claimed by hal 2026-12-22 18:10; the planner's text in the shared directory's
notes/idle_host_planner_after_E196.md). Code by hal's Opus code subagent.

Reads at fixed values with no new hold, at the half-second pulse; no fit and no search; no input factor; no olfsysm
change (olfsysm's committed `pn_rates`, as E135, E142 and E196's imposed arm ran). Megamat only, at 10^-3.

STUB: the interface first (signatures and docstrings); the bodies follow.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E204_dendrite_fall_levels'
SCRIPT = 'experiments/E204_dendrite_fall_levels.py'
LOCK_COPY = H.HERE / 'experiments' / 'E204_lock.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E204_rulings.json'
LOCK_NAME = 'lock.json'
DRAFT_NAME = 'lock_draft.json'
PANEL = 'megamat'
WIRINGS: Tuple[str, ...] = ('real', 'M1')
BASES: Tuple[str, ...] = ('A1', 'F')
WINDOWS: Tuple[str, ...] = ('record', 'early', 'late')
SHAPES: Tuple[str, ...] = ('scaling', 'subtraction', 'dose')
DIRS: Dict[str, Path] = {}


# ---------------------------------------------------------------------------
# step 0: the windows, the line, the record against the windows' mean (no model)

def window_tables() -> pd.DataFrame:
    """E196's window tables (the shared directory's data/megamat_orn_pn_windows/window_tables.csv)."""
    raise NotImplementedError


def dendrite_flies() -> dict:
    """The dendrite flies read under E196's amendment a1 and E136's halves of them, from E196's committed lock."""
    raise NotImplementedError


def read_pairs(wt: pd.DataFrame, flies: Optional[Sequence[str]] = None, unit: str = 'noise') -> pd.DataFrame:
    """The dendrites' read pairs (fly, unit, odor) with their early, late and lab values in `unit`."""
    raise NotImplementedError


def thirds_line(early: np.ndarray, late: np.ndarray) -> dict:
    """The line late = a x early - b through the bottom and top thirds of pairs sorted by their two windows' mean."""
    raise NotImplementedError


def lab_vs_mean_r(pairs: pd.DataFrame) -> float:
    """Pearson's r of the lab's value against the mean of the two windows over the pairs."""
    raise NotImplementedError


def stop_rule(r: float, lines: Mapping[str, Mapping[str, float]]) -> dict:
    """Step 0's stop rule: r under 0.95, or the halves' lines differing in the sign of b, stops arm L."""
    raise NotImplementedError


def shape_lines(line: Mapping[str, float], mean_early: float) -> Dict[str, Dict[str, float]]:
    """(a, b) of the neutral line, the line, the scaling, the subtraction and the dose."""
    raise NotImplementedError


def record_table(wt: pd.DataFrame, glomeruli: Sequence[str], odors: Sequence[str]) -> pd.DataFrame:
    """The record's dendrite table in the windows' unit on E135's glomeruli and the odors."""
    raise NotImplementedError


def window_table(wt: pd.DataFrame, window: str, glomeruli: Sequence[str], odors: Sequence[str]) -> pd.DataFrame:
    """A window's dendrite table (E196's rule) on E135's glomeruli and the odors."""
    raise NotImplementedError


def part_step0(log=print) -> dict:
    """Step 0's numbers (step0.json): the line on each half, r, the stop rule, the curve's ends."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the one curve and the arms' tables

class Curve:
    """The one curve of a base: the record's dendrite table ranked onto the base's own PN rates, monotone."""

    def __init__(self, x: np.ndarray, y: np.ndarray):
        raise NotImplementedError

    def __call__(self, v):
        raise NotImplementedError

    def inverse(self, r):
        raise NotImplementedError


def curve_from(record: pd.DataFrame, own: pd.DataFrame, glomeruli: Sequence[str]) -> Curve:
    """The one curve from the record's table and the base's own PN rates on E135's glomeruli (E135's rank rule)."""
    raise NotImplementedError


def arm_t_table(curve: Curve, table: pd.DataFrame, own: pd.DataFrame, glomeruli: Sequence[str],
                bounds: Tuple[pd.DataFrame, pd.DataFrame]) -> Tuple[pd.DataFrame, dict]:
    """Arm T's table: a window's dendrite table through the curve on the glomeruli, the others the base's own."""
    raise NotImplementedError


def line_levels(m: np.ndarray, a: float, b: float) -> Tuple[np.ndarray, np.ndarray]:
    """Early and late levels whose mean is `m`, with late = a x early - b."""
    raise NotImplementedError


def arm_l_table(curve: Curve, own: pd.DataFrame, a: float, b: float, window: str,
                bounds: Tuple[pd.DataFrame, pd.DataFrame]) -> Tuple[pd.DataFrame, dict]:
    """Arm L's table of a window: every glomerulus's own rate as the windows' mean, the line's levels."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the reads

def read_tag(arm: str, base: str, window: str, wiring: str) -> str:
    """'<arm>_<base>_<window>_megamat_<wiring>'."""
    raise NotImplementedError


def planned_rows(stop: bool = False) -> List[dict]:
    """The read list: Part I's identities, step 1's arms, step 2's shapes (32 at most)."""
    raise NotImplementedError


def require_lock_final(lock: Optional[Mapping] = None) -> dict:
    """The committed final lock, or LockNotFinal: every model read is refused under a draft."""
    raise NotImplementedError


def run_t(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """A read of arm T (E142's route on A1's own PN stage at E142's saved parameters)."""
    raise NotImplementedError


def run_l(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """A read of arm L or a shape (E196 step 2's read path with olfsysm's pn_rates)."""
    raise NotImplementedError


def save_read(row: Mapping, rr: Mapping, lane: str) -> dict:
    """A read's run, its row in reads_<host>_<lane>.csv and its provenance (H.model_provenance)."""
    raise NotImplementedError


def part_plan(log=print) -> pd.DataFrame:
    """read_list.csv from the final lock."""
    raise NotImplementedError


def part_read(lane: str, reverse: bool = False, reclaim: bool = False, max_rss_gb: Optional[float] = 16.0,
              log=print) -> int:
    """A lane of the read list (claims by mkdir, EXIT_RESTART on memory, `reverse`)."""
    raise NotImplementedError


def part_identity(log=print) -> dict:
    """Part I's verdict (identity.json) from its six reads."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The arms' readings, classes and the letter (score.csv, classes.json)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock

def lock_draft() -> dict:
    """The lock's draft: definitions, step 0's numbers, the read list, classes, outcomes and the open points."""
    raise NotImplementedError


def lock_final() -> dict:
    """The final lock: the draft with the rulings on its open points (experiments/E204_rulings.json)."""
    raise NotImplementedError


def part_lock(log=print, final: bool = False) -> dict:
    """Writes the draft (experiments/E204_lock.json and results/.../lock_draft.json) or the final lock."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()

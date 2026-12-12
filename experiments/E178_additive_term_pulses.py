#!/usr/bin/env python3
"""E178, the antennal lobe's additive term read again at the flies' pulse: the ladder's cells past 1000 at megamat's
3 s pulse, beside their half-second values (experiment_priorities.md, E178; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-12 03:48; moved by hal on Tom's words of 2026-12-10 11:20; claimed by hal
2026-12-12 04:12; code by hal's Opus code subagent). Reads at fixed values named beforehand: no fit, no search, no
olfsysm change (pn_inhadd and pn_inhsc are options).

STUB: the interface; the bodies follow.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

from kcq import harness as H

EXPERIMENT = 'E178_additive_term_pulses'
SCRIPT = 'experiments/E178_additive_term_pulses.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E178_lock.json'
LABEL = 'E178'
CANONICAL_NAME = "the antennal lobe's additive term read again at the flies' pulse"

# the six cells of E174 (its names), read at the flies' pulse through E175's runner
CELLS: Tuple[str, ...] = ('F_a3141_g1', 'F_a10000_g1', 'BK_a3141_g0p36', 'BK_a3141_g1', 'BK_a10000_g0p36',
                          'BK_a10000_g1')
# per calyx, E175's base of the same calyx (its E136 arm, A1, its claw reader, and the reference of "the pulse's cost
# shrinks with the term")
CALYX_BASE: Dict[str, str] = {'F': 'calyx1000', 'BK': 'fitted'}
PART_PANELS: Dict[str, Tuple[str, ...]] = {'M': ('megamat',), 'P': ('validation2', 'mixtures', 'apl16')}
P_MAX_CELLS = 2


def arm_name(cell: str) -> str:
    """A cell's arm name on E175's runner (no '_': tags are '<arm>_<panel>_<wiring>'), e.g. 'F-a3141-g1'."""
    raise NotImplementedError


def cell_of_arm(arm: str) -> str:
    """The E174 cell of an arm name (`arm_name`'s inverse)."""
    raise NotImplementedError


def lock_contents(log=print) -> dict:
    """The lock: the cells with their coordinates from E174's lock, E175's pulses, windows, hold and readings, the
    half-second values and the references at the pulse from the tables of record, the classes, the outcomes and
    OPEN_POINTS."""
    raise NotImplementedError


def make_lock(log=print) -> dict:
    """Writes experiments/E178_lock.json and results/.../lock.json, the same bytes; commit the copy before any read."""
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    """The committed lock (PermissionError before; ValueError for a changed constant)."""
    raise NotImplementedError


def part_step0(log=print) -> dict:
    """Step 0, no mushroom-body simulation: the PN stage alone at the 3 s pulse (E135's `PNStage`), the terms of STEP0
    at x0.36 and x1, the PN dendrites over 0 to 0.5, 0 to 2 and 0 to 3 s scored as E175 scores them; the three bases'
    saved PN windows returned."""
    raise NotImplementedError


def part_identity(log=print) -> dict:
    """Part I for the code as it stands: at 0.5 s the new path returns E174's megamat runs of F_a3141_g1 and
    BK_a3141_g1 on P3; at 3 s E175's megamat reads of calyx1000 and fitted on P3; 0 differing counts each."""
    raise NotImplementedError


def make_rulings_record(source: Path, log=print) -> dict:
    """The planner's rulings on OPEN_POINTS (`source`, its JSON) to experiments/E178_rulings.json and
    results/.../rulings.json, the same bytes; commit the copy before the score."""
    raise NotImplementedError


def part_lane(part: str, lane: str, reverse: bool = False, reclaim: bool = False, max_rss_gb: Optional[float] = 20.0,
              log=print) -> int:
    """A lane of part M (or P, from the score's cells), exiting 75 once its memory passes `max_rss_gb` after a read."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The classes, part P's cells and the letter (classes.json, score_*.csv)."""
    raise NotImplementedError


def write_variants(arch: Optional[Path] = None):
    """variants.csv for the model-output archive's params.csv."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()

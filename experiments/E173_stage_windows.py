#!/usr/bin/env python3
"""E173, the megamat stages in the flies by response window: the boutons and claws early, mid and late in the 3 s
pulse, the step from the dendrites in each window, and the saved models against each (experiment_priorities.md, E173;
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-10 11:22; moved by hal on Tom's words of
2026-12-10 11:20; claimed by atlas 2026-12-10 11:59).

No simulation, no fit and no search: Remy's per-ROI recordings (data/remy_per_roi/, E119 part 0, and the per-frame
files its source/ names, for the onset window), E134's populations and its lock, E142's step functions and step
table, and the saved runs of E134, E135, E136, E139 and E142. Remy's bouton fly 2022-10-21 fly02 stays out, and no
region is given an identity. No reading of record changes: every window is read beside the window of record.

STUB (interface first): the parts' signatures and docstrings; the bodies follow.

Parts (CLI `--part`):
- lock: experiments/E173_lock.json and results/E173_stage_windows/lock.json, byte-identical, with the sha256 of its
  contents inside ('sha256': of the JSON without 'sha256', 'time' and 'host', E161's and E168's rule): the windows, the
  response criterion, the step and its yardstick, the classes and outcomes, the sha256 of every input and OPEN_POINTS.
  No statistic by window is read before it;
- identities: after the committed lock; outcome (z) if any fails;
- rulings: the planner's rulings on OPEN_POINTS; every later part refuses without them;
- flies, steps, change, models, beside, score: the entry's design items 2 to 6 and the classes.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E173_stage_windows'
SCRIPT = 'experiments/E173_stage_windows.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E173_lock.json'

# the windows (s after odor onset, closed, as data_prep/remy_per_roi_data.py's), the entry's order
WINDOWS: Dict[str, Tuple[float, float]] = {
    'onset': (0.0, 0.5), 'early': (0.5, 1.0), 'mid': (1.0, 2.0), 'late': (2.0, 3.0), 'remy': (0.5, 2.5),
    'record': (0.5, 3.0)}
RECORD = 'record'
WINDOW_STAGES: Tuple[str, ...] = ('pn_bouton', 'kc_claw')


def frame_window_means(stage: str, acq: str, path: Path) -> pd.DataFrame:
    """One acquisition's per-trial ROI window means of its noise variable (F for the boutons, Fc for the claws) over
    every window of WINDOWS and the pre-odor window, read from its per-frame file (xrds_bc_trials.nc); the onset window
    is new, the others are checked against window_means.parquet."""
    raise NotImplementedError


def window_long(stage: str, window: str) -> pd.DataFrame:
    """The boutons or claws in baseline-noise units over one window (window mean minus the pre-odor mean, over the
    ROI's pre-odor noise SD), as data_prep.stage_population_data.per_roi_long reads the window of record: long rows
    fly, unit, odor, repeat, value."""
    raise NotImplementedError


def window_population(stage: str, window: str, trials: bool = True):
    """The recorded population of a stage over one window (data_prep's `Population`, the lock's criterion and units,
    its window the window's)."""
    raise NotImplementedError


def window_full(window: str, stages: Sequence[str]) -> Dict[str, object]:
    """Per stage, the population E136's `Flies` reads: the window's for the boutons and claws, the recorded one
    (the lab's window, as the loader takes it) for the PN dendrites and KC somata."""
    raise NotImplementedError


def matched_criterion(window: str, stage: str) -> float:
    """The criterion at which the window's flies have the window of record's response rate at the stage's criterion
    (the mean over flies of each fly's rate; data_prep's `criterion_at_rate`)."""
    raise NotImplementedError


def probe2_rows(windows: Sequence[str] = ('early', 'mid', 'late', RECORD)) -> pd.DataFrame:
    """The planner's probe 2 by committed code: per window the response rate, the spread across odors, the step of
    the seven odors, the correlation with the dendrites and the fitted model's entries in the window's crude unit."""
    raise NotImplementedError


def make_lock(log=print) -> dict:
    """Writes the lock (both copies, the same bytes); refuses a different existing lock or any statistic written
    before it."""
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    """The committed lock, the same bytes as the shared copy, its sha256 its contents' (PermissionError before;
    ValueError for a changed input, constant or sha256)."""
    raise NotImplementedError


def identities(log=print) -> dict:
    """The identities (design item 1): the windows of the per-frame files return window_means.parquet; the window of
    record returns E134's bouton and claw populations and references and E142's step table; probe 2 is reproduced.
    identity.csv and identity.json; outcome (z) if any fails."""
    raise NotImplementedError


def part_flies(log=print) -> pd.DataFrame:
    """Design item 2: per window and stage each odor's entry in both strength parts, the floor, the one-fly unit and
    the most atypical fly, with sharing and breadth beside, at the stage's criterion and at the matched rate."""
    raise NotImplementedError


def part_steps(log=print) -> pd.DataFrame:
    """Design item 3: the steps by window, dendrites to boutons and boutons to claws, on all flies and the halves,
    with the no-step yardstick in each window."""
    raise NotImplementedError


def part_change(log=print) -> pd.DataFrame:
    """Design item 4: late minus early by odor at each stage, with intervals over resampled flies, and whether the
    boutons' and the claws' changes agree over the odors."""
    raise NotImplementedError


def part_models(log=print) -> pd.DataFrame:
    """Design item 5: the saved models against each window: bouton and claw errors in each window's own units,
    megamat's stage error with both stages read per window, and the classes of E136, E139 and E142 per window."""
    raise NotImplementedError


def part_beside(log=print) -> pd.DataFrame:
    """Design item 6: the same fly's somata over 0.5 to 3 s against 2 to 8 s."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The classes and the outcome: the first of (z), (a), (b), (c) that applies; (d) beside."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()

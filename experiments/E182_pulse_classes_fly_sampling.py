#!/usr/bin/env python3
"""E182, the classes at the flies' pulses through the flies' sampling: every setting read at the flies' pulses on the
resamples of the megamat stage error through the flies' sampling, beside its half-second twin (experiment_priorities.md,
E182; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44; notes/new_directions_2026-12-13.md;
claimed by atlas 2026-12-13 13:07; code by atlas's Opus code subagent).

No simulation, no fit and no search: the recordings and the saved runs only, and no class of record changes. Every saved
read of the settings (SETTINGS) is read once against all the flies (E143's reading), and E143's 1000 resamples of the
flies change only the reference.

STUB (interface first): the bodies raise NotImplementedError until the code is committed.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E182_pulse_classes_fly_sampling'
SCRIPT = 'experiments/E182_pulse_classes_fly_sampling.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E182_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E182_rulings.json'
CANONICAL_NAME = "the classes at the flies' pulses through the flies' sampling"
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44'
NOTE = 'notes/new_directions_2026-12-13.md'
# test hooks: {'results': ..., 'local': ...} replace the folders
DIRS: Dict[str, Path] = {}

PULSES: Tuple[str, ...] = ('flies', 'half')


@dataclass(frozen=True)
class Setting:
    """One setting read at one pulse.

    Attributes:
        name: '<arm>@flies' or '<arm>@0.5s' (the twin of 'X@flies' is 'X@0.5s').
        pulse: 'flies' or 'half'.
        source: the experiment whose reads these are.
        arm: its name in that experiment.
        registered: the name its reads are registered under with E136's score functions.
        base: the setting's own base at the same pulse (a name of SETTINGS), or ''.
        inputs: the inputs it is read on.
        label: in words.
        pending: why it waits (an input not of record yet), or ''.
    """
    name: str
    pulse: str
    source: str
    arm: str
    registered: str
    base: str
    inputs: Tuple[str, ...]
    label: str
    pending: str = ''


SETTINGS: Tuple[Setting, ...] = ()


def lock_contents(log=print) -> dict:
    """The lock: definitions, read list with every input file's sha256, seeds, resamples, OPEN_POINTS, holds."""
    raise NotImplementedError


def make_lock(log=print) -> dict:
    """Writes experiments/E182_lock.json and results/.../lock.json, the same bytes; commit the copy."""
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    """The committed lock (PermissionError before)."""
    raise NotImplementedError


def code_state(files: Optional[Sequence[str]] = None, root: Optional[Path] = None) -> dict:
    """The sha256 of CODE_FILES and their digest."""
    raise NotImplementedError


def part_read(log=print) -> pd.DataFrame:
    """Design item 2: each saved read's views read once against all the flies (E143's `read_runs`)."""
    raise NotImplementedError


def part_identities(log=print) -> dict:
    """Design item 1, by code state: megamat's values and the scored classes on the split of record, and E143's shares
    for the fitted model at 0.5 s."""
    raise NotImplementedError


def make_rulings_record(source: Path, log=print) -> dict:
    """The planner's rulings on OPEN_POINTS to experiments/E182_rulings.json and results/.../rulings.json."""
    raise NotImplementedError


def require_rulings(lock: Mapping) -> dict:
    """The committed rulings naming the lock's sha256, the planner and a ruling for every open point."""
    raise NotImplementedError


def part_pulses(log=print) -> dict:
    """Design items 3 and 4: changes with intervals and class shares at the flies' pulses and at 0.5 s."""
    raise NotImplementedError


def part_own(log=print) -> dict:
    """Design item 5: the own changes of the arm that holds against the fitted model at each held-out panel."""
    raise NotImplementedError


def part_beside(log=print) -> dict:
    """Design item 6: megamat's changes on E143's joint splits, and every share without aa's entry at the somata."""
    raise NotImplementedError


def part_classes(log=print) -> dict:
    """The outcome letters (z), (a) to (f) and the near-ties from the parts' tables."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()

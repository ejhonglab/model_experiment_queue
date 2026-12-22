#!/usr/bin/env python3
"""E201, the falls at the flies' pulses through the flies' sampling: every setting read there since the first such read
(E181's ten arms at both pulses and E198's accommodation at the additive term 3141), on E143's resamples of megamat's
flies and of each held-out panel's own flies, at megamat's bar of record and at its reading at 3 s
(experiment_priorities.md, E201; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31;
the planner's text in notes/E200_to_E202_entries_planner.md; moved in by hal 2026-12-21 19:50; claimed by atlas
2026-12-21 19:52; code by atlas's Opus code subagent).

STUB (interface first): the signatures and docstrings of the parts; the bodies follow before any read.

No simulation, no fit and no search: the recordings and the saved runs only, and no class of record changes. E182's
reader and rulings are reused unchanged (`experiments.E182_pulse_classes_fly_sampling`): each saved run is read once
against all the flies (E143's `read_runs`), and E143's 1000 resamples change only the reference.

Parts (CLI `--part`): lock, read, step0, a, b, c, score, writeup.
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

from kcq import harness as H

EXPERIMENT = 'E201_pulse_falls_fly_sampling'
SCRIPT = 'experiments/E201_pulse_falls_fly_sampling.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E201_lock.json'
CANONICAL_NAME = "the falls at the flies' pulses through the flies' sampling"
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31'
PLAN_NOTE = 'notes/E200_to_E202_entries_planner.md'


def load_setting_run(s, inp: str, wiring: str, F=None):
    """A setting's saved run on one input and wiring (None if absent)."""
    raise NotImplementedError


def read_list(settings: Optional[Sequence[str]] = None, log=print) -> Dict[str, Dict[str, Dict[str, dict]]]:
    """Per setting, input and T wiring, its run's entry (E182's `run_entry`)."""
    raise NotImplementedError


def lock_contents(log=print) -> dict:
    """The lock: definitions, settings, read list, inputs' sha256, resamples, classes of record, outcomes, open
    points."""
    raise NotImplementedError


def make_lock(log=print) -> dict:
    """Writes experiments/E201_lock.json and results/.../lock.json, the same bytes; commit the copy first."""
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    """The committed lock (PermissionError before it is committed)."""
    raise NotImplementedError


def part_read(log=print):
    """Every setting's saved runs read once against all the flies (E143's views), checked against the lock."""
    raise NotImplementedError


def part_step0(log=print) -> dict:
    """Step 0, the identity: E182's three shares of record (0.513, 0.463, 0.535) returned within the lock's tolerance;
    (z) and a stop otherwise."""
    raise NotImplementedError


def part_a(log=print):
    """Step A: megamat's falls from the family and from the fitted model on the resamples, at the three bars."""
    raise NotImplementedError


def part_b(log=print):
    """Step B: each held-out panel's cost on resamples of its own flies."""
    raise NotImplementedError


def part_c(log=print):
    """Step C: each class's share, at both pulses where both were read."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The letters (classes.json): the first of (z), (a), (b) that applies, (c) and (d) beside."""
    raise NotImplementedError


def part_writeup(log=print) -> dict:
    """The note's tables from the score (writeup.json, results_tables.md)."""
    raise NotImplementedError


PARTS = {'lock': make_lock, 'read': part_read, 'step0': part_step0, 'a': part_a, 'b': part_b, 'c': part_c,
         'score': part_score, 'writeup': part_writeup}


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=list(PARTS))
    a = ap.parse_args(argv)
    PARTS[a.part]()


if __name__ == '__main__':
    main()

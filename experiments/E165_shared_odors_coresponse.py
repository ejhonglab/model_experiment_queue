#!/usr/bin/env python3
"""E165, the co-response on the odors that megamat and the APL16 panel share: the best family and the arms that moved
the co-response against two sets of flies at one response rate (experiment_priorities.md, E165; planned by a Fable
subagent, claude-fable-5-2, spawned from viki 2026-12-04 21:08; moved by viki under the idle-host rule 2026-12-04 21:30,
claimed 21:31).

Nothing is run, fitted, searched or chosen: recordings and saved runs only. Megamat's four soma flies and the APL16
panel's 11 control recordings are read on their 12 shared odors; the family's saved megamat run (held at megamat's
response rate) and its APL16 run on its eight wirings, each read through its own panel's curve and its own flies'
noise, set on the whole panel, then on the shared odors only; the saved runs of D1, K0 (E161), D1L, Q2 (E164), C1 at
the family (E163) and A1 (E136, on its four wirings) beside.

STUB (interface first): the signatures and docstrings of every part; bodies raise NotImplementedError until written.

The interface:
- The shared odors, the sets and the runs: SHARED_ODORS, SETS, RUNS, ARMS; `shared_odors()`, `set_tables(name)`,
  `record_criterion(name)`, `family_runs(input, wirings)`, `arm_runs(arm, input, wirings)`, `panel_values(run,
  reading, wiring)` (a run read on its own panel's odors) and `shared_values(...)` (then on the shared odors; refuses
  before the planner's rulings on the lock's open points are committed).
- The footings: `reach(values, rate)` (the criterion at which a table responds at a rate, and whether it reaches it),
  `footing_criteria(tables, footing, ...)`, `rungs(...)`.
- The statistics (E160's): `table_stats`, `set_stats`, `set_summary`; the joint resamples `joint_draws`; the gap
  `gap`, the excess and its companions `excess_rows`, `exceeds_gap`, `above_class`, `no_room`, `between_sets`; the
  outcome `outcome`.
- The lock: `lock_contents()`, `make_lock()`, `require_lock()`, OPEN_POINTS.
- Part L's identities: `identity_flies()`, `identity_runs()`, `identity_arms()`, `part_identity()`.
- Parts F, M, T and the score: `part_f()`, `part_m()`, `part_t()`, `score()` (phase 2, after the planner's rulings).

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E165_shared_odors_coresponse --part lock      # then commit experiments/E165_lock.json
    ./venv/bin/python -u -m experiments.E165_shared_odors_coresponse --part identity  # part L's identities
    ./venv/bin/python -u -m experiments.E165_shared_odors_coresponse --part flies|model|arms|score
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E165_shared_odors_coresponse'
SCRIPT = 'experiments/E165_shared_odors_coresponse.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E165_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-04 21:08'
SHARED_ODORS: Tuple[str, ...] = ('2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol', '1-6ol', 'ms')
SETS: Dict[str, str] = {'megamat': 'megamat/kc_soma', 'control': 'apl16/on'}
RUNS: Dict[str, Tuple[str, str]] = {'megamat': ('megamat', 'megamat/kc_soma'), 'apl16': ('apl16', 'apl16/on')}
ARMS: Tuple[str, ...] = ('D1', 'K0', 'D1L', 'Q2', 'C1', 'A1')
MAIN_RUNGS: Tuple[str, ...] = ('control', 'megamat')
BESIDE_RUNGS: Tuple[float, ...] = (0.05, 0.125)
N_RESAMPLES = 1000
SEED = 0
CI = 0.9
IDENTITY_TOL = 1e-9
DIRS: Dict[str, Path] = {}


def results_dir() -> Path:
    """results/E165_shared_odors_coresponse/ in the shared directory (DIRS['results'] in tests)."""
    raise NotImplementedError


def shared_odors() -> List[str]:
    """The 12 shared odors in the APL16 panel's order, checked against data_prep's APL16_ODORS[:12] and megamat's
    odors (ValueError otherwise)."""
    raise NotImplementedError


def set_tables(name: str, odors: Optional[Sequence[str]] = None) -> Dict[str, pd.DataFrame]:
    """A set's flies (E160's `flies_of` on the set's reading): each fly's KCs x odors trial means in its stage's units,
    on `odors` (default the shared odors)."""
    raise NotImplementedError


def record_criterion(name: str) -> float:
    """A set's (or a run's panel's) criterion of record (E160's `criterion_of`)."""
    raise NotImplementedError


def reach(values, rate: float) -> dict:
    """The criterion at which `values` respond at the response rate nearest `rate` (E160's `matched_criterion`), the
    rate attained and whether the rate is reached (within one entry)."""
    raise NotImplementedError


def footing_criteria(tables: Mapping[str, pd.DataFrame], footing: str, record: float,
                     rate: Optional[float] = None) -> Dict[str, dict]:
    """Each table's criterion at a footing: 'A' its criterion of record; 'B' moved until its response rate over the
    table's odors is `rate` (`reach`)."""
    raise NotImplementedError


def table_stats(table: pd.DataFrame, criterion: float) -> dict:
    """E160's `table_stats` with the bins of the table's number of odors: rate, co-response, breadth shares."""
    raise NotImplementedError


def set_stats(tables: Mapping[str, pd.DataFrame], criteria: Mapping[str, dict]) -> pd.DataFrame:
    """Per fly, its statistics at its criterion (`table_stats`), with the criterion, the rate attained and reached."""
    raise NotImplementedError


def set_summary(values: Sequence[float], names: Sequence[str]) -> dict:
    """E160's `fly_summary` of a set's values: mean, one-fly unit, floor, each fly against the others, the most
    atypical fly."""
    raise NotImplementedError


def joint_draws(n_megamat: int, n_control: int, n: int = N_RESAMPLES, seed: int = SEED) -> Tuple[np.ndarray, np.ndarray]:
    """The joint resamples of the two sets' flies: one generator (seed), megamat's draws first, then the control
    flies'."""
    raise NotImplementedError


def gap(megamat: Sequence[float], control: Sequence[float], draws) -> dict:
    """G, the control flies' mean minus megamat's flies', with its 5th to 95th percentile over the joint resamples, and
    "the sets differ" (the interval excludes zero)."""
    raise NotImplementedError


def excess_rows(megamat_run: Mapping[str, float], apl16_run: Mapping[str, float], megamat: Sequence[float],
                control: Sequence[float], draws) -> pd.DataFrame:
    """Per wiring X (the megamat run minus megamat's flies' mean), Y (the APL16 run minus the control flies' mean), H
    (the megamat run minus the APL16 run) and X minus G, with their intervals over the joint resamples."""
    raise NotImplementedError


def exceeds_gap(rows: pd.DataFrame) -> dict:
    """"The excess exceeds the gap": the interval of X minus G above zero on six of the eight wirings."""
    raise NotImplementedError


def above_class(model: Sequence[float], flies: Sequence[float]) -> dict:
    """E160's "above the flies'" class on the shared odors (`E160.above_class`)."""
    raise NotImplementedError


def no_room(megamat: Sequence[float], control: Sequence[float]) -> dict:
    """"No room": megamat's flies' mean plus their most atypical fly's distance lies below the control flies' mean
    minus theirs; the room (whether the two spreads overlap) beside."""
    raise NotImplementedError


def between_sets(arm_megamat: Mapping[str, float], arm_apl16: Mapping[str, float], megamat: Sequence[float],
                 control: Sequence[float]) -> dict:
    """"Between the sets" (an arm): on six of eight wirings its megamat run lies above megamat's flies' mean and its
    APL16 run below the control flies' mean, each by more than that set's floor."""
    raise NotImplementedError


def outcome(classes: Mapping[str, str], sets_differ: bool, exceeds: bool, identity_passed: bool) -> dict:
    """The first of (z), (e), (d), (b), (a), (c) that applies, read at footing B."""
    raise NotImplementedError


def family_runs(inp: str, wirings: Sequence[str]) -> Dict[str, object]:
    """The family's saved runs on an input (E160's part M 'saved' 'family'): megamat E134's megamat_held runs, the
    APL16 input E90's part B."""
    raise NotImplementedError


def arm_runs(arm: str, inp: str, wirings: Sequence[str]) -> Dict[str, object]:
    """An arm's saved runs on an input from its own experiment's archive loader."""
    raise NotImplementedError


def panel_values(run, reading: str, wiring: str) -> pd.DataFrame:
    """A saved run read at a soma reading on its own panel's odors by the reading of record (E160's `model_values`)."""
    raise NotImplementedError


def shared_values(run, reading: str, wiring: str) -> pd.DataFrame:
    """`panel_values` on the shared odors only; refuses before the planner's rulings on the lock's open points."""
    raise NotImplementedError


def lock_contents() -> dict:
    """The lock: every definition of the entry, each tied to the code that computes it, and the open points."""
    raise NotImplementedError


def make_lock() -> dict:
    """Writes results/.../lock.json and experiments/E165_lock.json (the same bytes) and the lock's sha256."""
    raise NotImplementedError


def require_lock() -> dict:
    """The committed lock with its sha256; PermissionError otherwise."""
    raise NotImplementedError


def identity_flies() -> pd.DataFrame:
    """Identity (a): E160's part F values for the two sets on the shared odors through this code."""
    raise NotImplementedError


def identity_runs() -> pd.DataFrame:
    """Identity (b): the two runs on all of each panel's odors return E160's part M values on every wiring."""
    raise NotImplementedError


def identity_arms() -> pd.DataFrame:
    """Identity (c): each arm's runs return its own experiment's co-response on each panel's own odors."""
    raise NotImplementedError


def part_identity() -> dict:
    """Part L's identities: identity.json."""
    raise NotImplementedError


def part_f() -> dict:
    """Part F, the flies alone (phase 2)."""
    raise NotImplementedError


def part_m() -> dict:
    """Part M, the family (phase 2)."""
    raise NotImplementedError


def part_t() -> dict:
    """Part T, the arms (phase 2)."""
    raise NotImplementedError


def score() -> dict:
    """Part S, the score (phase 2)."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'flies', 'model', 'arms', 'score'))
    args = ap.parse_args(argv)
    {'lock': make_lock, 'identity': part_identity, 'flies': part_f, 'model': part_m, 'arms': part_t,
     'score': score}[args.part]()


if __name__ == '__main__':
    main()

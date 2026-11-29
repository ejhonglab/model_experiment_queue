#!/usr/bin/env python3
"""E151, validation2's reading of the calyx on its other flies and odors and with each ORN fly's own input
(experiment_priorities.md, E151; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-28 20:07;
disco's parts claimed 2026-11-28 20:25: the lock, the points' interface, part A, the score and the write-up; hal's: the
runner, experiments/E151_reads.py, its identity runs and a lane; atlas's: part B's score, experiments/E151_part_b_score.py).

Part A (no simulation) reads E150's 27 saved settings at the somata of validation2's two sets of flies that no score has
used (sets i and j), each set by its own reading, against both halves of every split of its flies, the sets against the
six that every score uses (set k) and each other, on all their odors and on the odors two sets share, and the ladders.
Part B reads the six calyx settings at pn_inhadd 1000 that have no model fly (B, D1.8, D5.8, S, N, G) with validation2's
six ORN flies' own inputs (E150's frozen frames). Nothing is fitted.

The interface for hal's and atlas's parts (every name below is in this module):
- Part B's settings (PART_B_SETTINGS, in a forward lane's order): 'B', 'D1.8', 'D5.8', 'S', 'N', 'G', each at pn_inhadd
  1000, with `setting_source(setting)` -> (the experiment whose saved point it is, its variant name there): B is E139's
  'B_inhadd1000' (A1's model at E139's `point_z`); D1.8, D5.8, S, N and G are E141's '<name>_inhadd1000', built as E141's
  runner builds them. The other three of the nine (F, K and A1) have model flies already (E150's part B).
- Part B's input: validation2 only (PART_B_INPUT), with E150's frozen frames of validation2's six ORN flies
  (results/E150_heldout_panels_calyx/input_flies/validation2/, read by E150's `E150_input_flies.input_fly(fly,
  'validation2')`); `input_fly_labels()` is E150's ('f0'..'f5'); IDENTITY_FLY 'zero' is the lab's input bitwise
  (`E150_input_flies.zero_deviation_input('validation2')`), read on IDENTITY_WIRING P3.
- `Point(step, setting, input, fly, wiring)` (E150's namedtuple); `point_tag(setting, fly, wiring)` =
  '<setting>_validation2_<fly>_<wiring>', e.g. 'D1.8_validation2_f3_P3'; `parse_tag(tag)` -> (setting, input, fly, wiring).
- `planned_points(step)` in a forward lane's order: step 6 (the identity runs, 6): each setting with IDENTITY_FLY on P3,
  in PART_B_SETTINGS order; step 7 (144): setting by setting in PART_B_SETTINGS order (B, D1.8 and D5.8 first), then
  wiring by wiring on T, then fly by fly.
- `read_extra(pt)`: the fields of a read's row beside E136's own (step, setting, input, fly, input_variant), E150's.
- Folders: `results_dir()` (<shared>/results/E151_validation2_other_flies/: the rows reads_<host>_<lane>.csv, claims/,
  identity/), `local_dir(part='')` (outputs/E151_validation2_other_flies/), `archive_dir()`
  (<shared>/data/model_outputs/E151_validation2_other_flies/), `run_dirs(step, setting, input, wiring, fly)`
  (outputs/.../step<k>/<setting>/<input>/<wiring>/<fly>/ and its archive twin, E150's layout).
- READ_COLUMNS (E150's), `reads_table()`, `is_held(row)` (E150's), `require_lock(part='A'|'B')`: the lock fixes part
  B's settings, points and input frames' sha256 (E150's lock section for validation2) from the start, so part 'B' needs
  no appended section; both parts require the committed lock.
- A set's reading (for part A and for atlas's populations against sets i and j): SETS_OF_FLIES (set -> its flies and
  its odors), SHARED_ODORS (a pair of sets -> the odors all flies of both were given), and
  `set_reading(set_name, odors=None, half=None) -> SetReading` (the fly side and the reference of a set's own reading:
  the set's flies, or one half of them by index, on the set's odors or on `odors`, E134's reading given the set; its
  `cache` is the FlyCache that kcq.stage_readings' `read_run` takes, its `ref` the reference PF.reference_views and
  PF.score_views take); `read_run_at_set(run, wiring, reading) -> (views, scores)`, a run's KC somata read through it
  (`scores.views` per view, `scores.error` all views). A population of model flies is read by averaging the runs' views
  and scoring the mean with the same reference.
- Part B's score: atlas's `experiments/E151_part_b_score.py`, `score_part_b(lock) -> dict` (with its tables), called by
  this module's `--part score` beside part A's classes.

Design (the entry's): step 0 (`--part step0`, no simulation: the identities, the sets' floors and one fly against the
others, the prediction per class); part A (`--part views` reads every setting's somata at sets i, j and k and their
shared odors, by each set's and each half's own reading; `--part part_a` its steps 1 to 5); part B (hal's runner,
atlas's score); the score (`--part score`); variants (`--part variants`, later).

Outputs: <shared>/results/E151_validation2_other_flies/ (lock.json, step0.json, prediction.json, views/, part_a_*.csv,
reads_<host>_<lane>.csv, claims/, identity/, score_*.csv, classes.json, provenance_<part>.json);
outputs/E151_validation2_other_flies/ (the runs, chunks); data/model_outputs/E151_validation2_other_flies/ (the runs'
twin).

Holds (CLAUDE.md, the entry): no olfsysm change; nothing fitted, searched or weighted; no setting chosen by a held-out
panel or a part of one; no set of flies leaves the held-out set; no measure, class or yardstick changed; validation2
read as a held-out panel, nothing chosen from E138's readings of it; Pratyush's hemibrain only; Remy's processed data
without the bouton fly 2022-10-21 fly02 and her older megamat flies; Yang's processed products only.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E151_validation2_other_flies --part lock     # then commit experiments/E151_lock.json
    ./venv/bin/python -u -m experiments.E151_validation2_other_flies --part step0
    OMP_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E151_validation2_other_flies --part views
    ./venv/bin/python -u -m experiments.E151_validation2_other_flies --part part_a
    ./venv/bin/python -u -m experiments.E151_validation2_other_flies --part score
"""
from __future__ import annotations

import argparse
import json
import os
import re
import socket
import time
from collections import namedtuple
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from experiments import E150_heldout_panels_calyx as E150
from kcq import harness as H

EXPERIMENT = 'E151_validation2_other_flies'
SCRIPT = 'experiments/E151_validation2_other_flies.py'
RUNNER = 'experiments/E151_reads.py'
PART_B_SCORE_MODULE = 'experiments/E151_part_b_score.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E151_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-28 20:07'
S_WIRINGS, T_WIRINGS, WIRINGS = E150.S_WIRINGS, E150.T_WIRINGS, E150.WIRINGS
VIEWS = E150.VIEWS

# ---------------------------------------------------------------------------
# part A: validation2's three sets of flies (Remy's odor sets k, i and j) and their odors

# the key of validation2's somata as E143 and E150 key it
KEY = 'kc_soma/validation2/on'
SETS_OF_FLIES: Dict[str, Dict[str, Tuple[str, ...]]] = {
    # the six that every score uses (E134's lock), on their 15 odors (the odors of E134's reading, read from the
    # population at the lock)
    'k': dict(flies=('2023-10-19/1', '2023-10-25/1', '2023-10-25/2', '2023-12-13/1', '2023-12-19/1', '2023-12-19/2'),
              odors=()),
    'i': dict(flies=('2023-10-16/2', '2023-10-16/3', '2023-11-03/1', '2023-11-03/3', '2023-11-07/2', '2023-11-21/1',
                     '2023-11-29/3', '2023-11-29/4'),
              odors=('+pul', '1-3ol', '1o3one', '2-mba', 'EtOct', 'PEA', 'guai', 'menth', 'paa', 'sab')),
    'j': dict(flies=('2023-10-17/1', '2023-10-17/2', '2023-11-02/1', '2023-11-02/2', '2023-12-06/1', '2023-12-06/2'),
              odors=('-bCar', '1p3one', '2-mba', 'PEA', 'guai', 'long', 'mchav', 'menth', 'paa', 'sab')),
}
SHARED_ODORS: Dict[Tuple[str, str], Tuple[str, ...]] = {
    ('k', 'i'): ('1-3ol', '1o3one', 'EtOct', 'PEA', 'guai', 'paa'),
    ('k', 'j'): ('-bCar', '1p3one', 'PEA', 'guai', 'long', 'mchav', 'paa'),
    ('i', 'j'): ('2-mba', 'PEA', 'guai', 'menth', 'paa', 'sab'),
}
# all 20 flies on 22 odors under E137's two rules for partial panels (beside): 200 seeded halves of 10 against 10
ALL20_RULES: Tuple[str, ...] = ('anchor', 'scale_per_fly')
N_SEEDED_ALL20, SPLIT_SEED = 200, 0
# the draws for an agreement: every combination of one half of each set, up to MAX_DRAWS (BOOT_SEED where they are more)
MAX_DRAWS, BOOT_SEED = 1000, 0
# the classes' thresholds (E150's)
DECIDED_MEDIAN, DECIDED_MIN, LEAST_PERCENTILE = E150.DECIDED_MEDIAN, E150.DECIDED_MIN, E150.LEAST_PERCENTILE
AGREE_MEDIAN, AGREE_SHARE = E150.AGREE_MEDIAN, E150.AGREE_SHARE
PLACES_SHARE = E150.PLACES_SHARE
ORDER_STANDS_RHO = 0.8              # "the order stands through the input flies"
# the saved settings and their sets, and the ladders: E150's
SETTINGS, SETTING_SETS, LADDERS = E150.SETTINGS, E150.SETS, E150.LADDERS

SetReading = namedtuple('SetReading', 'set_name flies odors half cache ref')

# ---------------------------------------------------------------------------
# part B: settings, input, points

PART_B_SETTINGS: Tuple[str, ...] = ('B', 'D1.8', 'D5.8', 'S', 'N', 'G')
SETTING_SOURCE: Dict[str, Tuple[str, str]] = {
    'B': ('E139', 'B_inhadd1000'), 'D1.8': ('E141', 'D1.8_inhadd1000'), 'D5.8': ('E141', 'D5.8_inhadd1000'),
    'S': ('E141', 'S_inhadd1000'), 'N': ('E141', 'N_inhadd1000'), 'G': ('E141', 'G_inhadd1000'),
}
# the nine at pn_inhadd 1000 by their part-B names: these six and E150's three (its part-B settings and step 7's)
NINE_PART_B: Dict[str, Tuple[str, str]] = {
    **{s: (EXPERIMENT, s) for s in PART_B_SETTINGS},
    'F': (E150.EXPERIMENT, 'F1000'), 'K': (E150.EXPERIMENT, 'K1000'), 'A1': (E150.EXPERIMENT, 'A1'),
}
PART_B_INPUT = 'validation2'
IDENTITY_FLY = E150.IDENTITY_FLY
IDENTITY_WIRING = E150.IDENTITY_WIRING
INPUT_VARIANT = E150.INPUT_VARIANT
HOLD_TOL = E150.HOLD_TOL
PARAM_KEYS = E150.PARAM_KEYS
READ_COLUMNS = E150.READ_COLUMNS
Point = E150.Point


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


def setting_source(setting: str) -> Tuple[str, str]:
    """(the experiment whose saved point a part-B setting is, its variant name there)."""
    if setting not in PART_B_SETTINGS:
        raise ValueError(f'{setting=} not in {PART_B_SETTINGS}')
    return SETTING_SOURCE[setting]


def input_fly_labels() -> Tuple[str, ...]:
    """Validation2's six input flies' labels ('f0'..'f5'), E150's order."""
    return E150.input_fly_labels(PART_B_INPUT)


def point_tag(setting: str, fly: str, wiring: str) -> str:
    """'<setting>_validation2_<fly>_<wiring>' (ValueError for an unknown part)."""
    if setting not in PART_B_SETTINGS or wiring not in WIRINGS or fly not in input_fly_labels() + (IDENTITY_FLY,):
        raise ValueError(f'{setting=} {fly=} {wiring=}')
    return f'{setting}_{PART_B_INPUT}_{fly}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str, str]:
    """(setting, input, fly, wiring) of a tag (`point_tag`'s inverse)."""
    m = re.fullmatch(r'(' + '|'.join(re.escape(s) for s in PART_B_SETTINGS) + r')_(' + PART_B_INPUT + r')_(f\d+|'
                     + IDENTITY_FLY + r')_([A-Za-z0-9]+)', str(tag))
    if not m:
        raise ValueError(f'{tag!r} is not a tag of {EXPERIMENT}')
    setting, inp, fly, wiring = m.groups()
    point_tag(setting, fly, wiring)
    return setting, inp, fly, wiring


def planned_points(step: int) -> List[Point]:
    """A step's points in a forward lane's order: step 6 the identity runs (6), step 7 the 144 reads (B, D1.8 and D5.8
    first, then S, N and G; wiring by wiring on T, then fly by fly)."""
    step = int(step)
    if step == 6:
        return [Point(6, s, PART_B_INPUT, IDENTITY_FLY, IDENTITY_WIRING) for s in PART_B_SETTINGS]
    if step == 7:
        return [Point(7, s, PART_B_INPUT, f, w) for s in PART_B_SETTINGS for w in T_WIRINGS for f in input_fly_labels()]
    raise ValueError(f'{step=}: 6 or 7')


def read_extra(pt: Point) -> dict:
    """The fields of a read's row beside E136's own: step, setting, input, fly, input_variant."""
    return dict(step=int(pt.step), setting=pt.setting, input=pt.input, fly=pt.fly,
                input_variant='zero' if pt.fly == IDENTITY_FLY else INPUT_VARIANT)


# ---------------------------------------------------------------------------
# folders

DIRS: Dict[str, Path] = {}


def results_dir() -> Path:
    """<shared>/results/E151_validation2_other_flies/ (created); DIRS['results'] in tests."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E151_validation2_other_flies/[<part>/] in this checkout (created)."""
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E151_validation2_other_flies/ (not created)."""
    return Path(DIRS['archive']) if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def run_dirs(step: int, setting: str, inp: str, wiring: str, fly: str) -> List[Path]:
    """Where a read's runs are written and found: outputs/E151_validation2_other_flies/step<k>/<setting>/<input>/
    <wiring>/<fly>/ (created) and its archive twin (not created)."""
    rel = Path(f'step{int(step)}') / setting / inp / wiring / fly
    return [local_dir(str(rel)), archive_dir() / rel]


def reads_table() -> pd.DataFrame:
    """Every lane's rows (results/.../reads_*.csv), the last per tag."""
    fs = [pd.read_csv(f) for f in sorted(results_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=list(READ_COLUMNS))
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def is_held(row: Mapping) -> bool:
    """E150's: both counts within HOLD_TOL of their targets and neither factor at a bound."""
    return E150.is_held(row)


# ---------------------------------------------------------------------------
# the lock

def lock_contents() -> dict:
    """The lock's contents (the entry's definitions, before any statistic on sets i or j): the sets of flies with their
    odors (set k's read from E134's reading), the shared odors, the splits and the draws, a set's own reading, E137's
    two rules for all 20 flies, the settings and their sets and ladders, the classes' thresholds and outcomes, part B's
    settings, points and tags, and E150's frozen input frames' sha256 for validation2; the input files' sha256."""
    raise NotImplementedError


def part_lock() -> dict:
    """Writes the lock (results/.../lock.json and experiments/E151_lock.json, the same bytes), refusing if one exists
    or any statistic on sets i or j has been written; then commit experiments/E151_lock.json."""
    raise NotImplementedError


def require_lock(part: str = 'A', copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy), its files
    checked; part 'B' also requires its part-B section (the settings, points and input frames). PermissionError
    otherwise."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# a set's reading

def set_reading(set_name: str, odors: Optional[Sequence[str]] = None, half: Optional[Sequence[int]] = None
                ) -> SetReading:
    """A set's own reading (E134's reading of validation2's somata given the set): its flies (or the half of them at
    the indices `half`, in SETS_OF_FLIES order) on its odors (or `odors`, e.g. SHARED_ODORS[(a, b)]) set the curve and
    the noise, the criterion is E134's lock's, and strength is a multiple of the mean over those odors. `cache` is the
    kcq.stage_readings FlyCache for `read_run`, `ref` the reference for PF.reference_views and PF.score_views."""
    raise NotImplementedError


def read_run_at_set(run, wiring: str, reading: SetReading):
    """A run's KC somata at validation2 read through a set's reading: (views, scores), PF.reference_views(population,
    reading.ref) restricted to the reading's odors and PF.score_views(views, reading.ref); E136's seed index of
    `wiring`."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# step 0, part A, the score

def part_step0() -> dict:
    raise NotImplementedError


def part_views(jobs: int = 1) -> dict:
    raise NotImplementedError


def part_part_a() -> dict:
    raise NotImplementedError


def part_score() -> dict:
    raise NotImplementedError


PARTS: Tuple[str, ...] = ('lock', 'step0', 'views', 'part_a', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--jobs', type=int, default=1, help='--part views: processes')
    a = ap.parse_args(argv)
    fn = globals()[f'part_{a.part}']
    print(json.dumps(fn(a.jobs) if a.part == 'views' else fn(), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

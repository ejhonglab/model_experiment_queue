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

import numpy as np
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
STAGE, PANEL, COND = KEY.split('/')
POP_KEY = (STAGE, PANEL, 'wild_type')       # viki's population key of the recorded somata
SETS_OF_FLIES: Dict[str, Dict[str, Tuple[str, ...]]] = {
    # the six that every score uses (E134's lock), on their 15 odors: the odors of E134's reading (`fly_side_read`, in
    # its order), read from the population at the lock and checked against it there and by `require_lock`
    'k': dict(flies=('2023-10-19/1', '2023-10-25/1', '2023-10-25/2', '2023-12-13/1', '2023-12-19/1', '2023-12-19/2'),
              odors=('paa', 'B-myr', '-bCar', '1-3ol', '1o3one', '1p3one', '2-mib', 'EtOct', 'PEA', 'Z4-7al', 'bbenz',
                     'ger', 'guai', 'long', 'mchav')),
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
PRIMARY_SETS: Tuple[str, ...] = ('k', 'i', 'j')
SET_PAIRS: Tuple[Tuple[str, str], ...] = tuple(SHARED_ODORS)
OWN = 'own'                          # a reading on the set's own odors (the other odors labels: 'k|i', 'k|j', 'i|j')
# all 20 flies on 22 odors under E137's two rules for partial panels (beside): 200 seeded halves of 10 against 10
ALL20 = 'all20'
ALL20_RULES: Tuple[str, ...] = ('anchor', 'scale_per_fly')
ALL20_E137_RULE: Dict[str, str] = {'anchor': 'common_mean', 'scale_per_fly': 'fly_scale'}   # E137's V2_RULES
ALL20_ANCHOR: Tuple[str, ...] = ('paa', 'PEA', 'guai')                                       # E137's V2_COMMON_ODORS
N_SEEDED_ALL20, SPLIT_SEED = 200, 0
# the draws for an agreement: every combination of one half of each set, up to MAX_DRAWS (BOOT_SEED where they are more)
MAX_DRAWS, BOOT_SEED = 1000, 0
# each set by its two groups of recordings (data_prep's `v2_groups`: the ThorImage name ends in _tsub03, or not)
GROUPS: Tuple[str, ...] = ('tsub03', 'other')
# the halves' labels beside E150's 'sub:<indices>': a set against all its flies by its own reading, set k as scored
# (E134's reading: all 20 flies set the curve and the noise; E150's 'all' row), a group
HALF_ALL, HALF_AS_SCORED, GROUP_PREFIX = 'all', 'as_scored', 'group:'
# the classes' thresholds (E150's)
DECIDED_MEDIAN, DECIDED_MIN, LEAST_PERCENTILE = E150.DECIDED_MEDIAN, E150.DECIDED_MIN, E150.LEAST_PERCENTILE
SPLITS_ALL_MAX = E150.SPLITS_ALL_MAX
AGREE_MEDIAN, AGREE_SHARE = E150.AGREE_MEDIAN, E150.AGREE_SHARE
PLACES_SHARE = E150.PLACES_SHARE
ORDER_STANDS_RHO = 0.8              # "the order stands through the input flies"
STANDS_SE = 2.0                     # "stands through the input flies": beyond twice its standard error (E147's)
IDENTITY_TOL = 1e-12                # step 0's identity with E150's validation2 rows
# the saved settings and their sets, and the ladders: E150's
SETTINGS, SETTING_SETS, LADDERS = E150.SETTINGS, E150.SETS, E150.LADDERS
NINE = 'inhadd1000'
# the control mixtures' readings that read the calyx in E150's part A (step 5's comparison; checked at step 0)
CMIX_KEY = 'kc_soma/cmix/on'
CMIX_CALYX_VIEWS: Tuple[str, ...] = ('sharing', 'breadth', 'all')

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

ENTRY = 'experiment_priorities.md item E151 (proposed and moved by viki 2026-11-28 20:23)'
READING: Dict[str, str] = {
    'set': "a set's own reading is E134's reading of validation2's KC somata given the set: kcq.stage_readings' "
           "read_run with the set's flies (or a half's, or a group's) as the only flies of validation2's somata (a "
           "FlyCache fixed to subset_flies of the locked population, no fallback); the curve is set on the model's "
           "pooled values over the run's 22 validation2 odors against those flies' trial means on the odors each was "
           "given (of the panel's 22), the noise is those flies' trial noise, the criterion E134's lock's (the "
           "population's, 5.9486 baseline-noise SDs), the noise seed E136's seed index of the wiring",
    'odors': "on a set's odors (or the shared odors of two sets): the reference is the set's flies' P.fly_reference on "
             "those odors (in the panel's order), with E134's breadth_edges for their number, so that strength is a "
             "multiple of the mean over those odors and the one-fly units are the set's on those odors",
    'half': "a half (or a group) is read by its own flies (the curve and the noise) and scored against its part of "
            "the set's reference in the set's one-fly units (P.subset_reference, keep_units), E150's rule",
    'as_scored': "set k as scored (half label 'as_scored'): E134's reading proper, all 20 flies setting the curve and "
                 "the noise (the default FlyCache), against the six's reference; E150's 'all' row. The statistics "
                 "read set k by its own reading (the six set the curve and the noise, 'all'); the as-scored reading "
                 "is the identity's and is reported beside",
    'all20': "all 20 flies on 22 odors under E137's two rules (E137's v2_reference: P.partial_reference with "
             "'anchor' on paa, PEA and guai, or 'fly_scale', a scale per fly; data_prep's breadth_bins per fly), read "
             "as E137 reads them (all 20 set the curve and the noise); a half of 10 read by its own flies, the "
             "model's views and its error against the half's part of the full reference (P.subset_reference, "
             "keep_units: E137's scales and units kept), so that the breadth view averages over the half's flies "
             "and the scale per fly is fitted to the half's mean; on the T wirings only",
    'values': "a setting's value for a reading and a half is the mean over T of each wiring's error (E150's), NaN "
              "unless all four are read; the mean over all eight wirings beside (the *_all8 tables), where all "
              "eight are saved",
}
SPREAD_RULE = ("'moves less than its spread as scored' along a ladder (E150's ladder class): for set k E136's spread as "
               "scored (classes.json spreads 'validation2/validation2/on' on strength, beside.spreads_all_views on all "
               "views; E150's); for sets i and j, which no score has read, the same statistic read by the set's own "
               "reading: the SD (ddof 1) over the family's eight wirings of its error on strength (on all views for "
               "all views); none on sharing and breadth (E150's)")
DRAWS_RULE = (f"the draws of a reading are every half of every split of its flies, each half read by its own flies "
              f"(k 20, i 70, j 20; all 20: the 400 halves of the {N_SEEDED_ALL20} seeded splits); two readings' joint "
              f"draws are every combination of one half of each where there are at most {MAX_DRAWS}, else {MAX_DRAWS} "
              f"combinations drawn without replacement from all of them (numpy default_rng({BOOT_SEED}).choice); the "
              "control mixtures' draws are E150's six halves of its four flies (its views/errors.parquet); no "
              "interval is from resamples read once")
CHANCES: Dict[str, str] = {
    'found_again_i': 'about 2 in 5', 'found_again_j': 'about 2 in 5', 'found_again_both': 'about 1 in 4',
    'i_reads_calyx_strength': 'about 1 in 2', 'j_reads_calyx_strength': 'about 2 in 5',
    'order_stands_through_input_flies': 'about 3 in 5',
    'a': 'about 1 in 4', 'b': 'about 1 in 3', 'c': 'about 3 in 10', 'd': 'about 1 in 10', 'e': 'about 1 in 2',
    'f': 'about 2 in 5', 'g': 'about 1 in 3', 'h': 'about 2 in 5', 'i': 'about 1 in 5', 'j': 'about 1 in 6',
    'source': "the planner's chances (the entry's)"}
CLASSES: Dict[str, str] = {
    'reads_calyx': "E150's, for a set: its reading (on its own odors) is decided over the nine settings at pn_inhadd "
                   f"1000: a consistency of {DECIDED_MEDIAN:g} or more at the median split and {DECIDED_MIN:g} or more "
                   f"at the least (the {LEAST_PERCENTILE:g}th percentile with more than {SPLITS_ALL_MAX} splits)",
    'found_again': f"the six's strength reading and that set's agree over the nine, by E150's rule: {AGREE_MEDIAN:g} or "
                   f"more at the median draw and above 0 on {AGREE_SHARE:.0%} of the draws (each set on its own odors)",
    'opposed': f"E150's 'oppose' between the six and that set: -{AGREE_MEDIAN:g} or less at the median draw and below 0 "
               f"on {AGREE_SHARE:.0%} of the draws",
    'places_pushes_silent': f"E150's along a ladder, over the set's halves: places if its lowest level is an interior one "
                            f"on {PLACES_SHARE:.0%} or more of the halves, pushes if the lowest is one end on "
                            f"{PLACES_SHARE:.0%} or more ('down' the low end, 'up' the high end), silent otherwise, or "
                            "if the ladder moves it by less than its spread (SPREAD_RULE)",
    'order_stands': f"over the nine on T, at the six's strength, a rho of {ORDER_STANDS_RHO:g} or more between the "
                    "errors of the populations of model flies and of the wirings' mean views at the lab's input",
    'stands_through_input_flies': f"E147's, for a contrast paired by model fly: the sign as scored, beyond "
                                  f"{STANDS_SE:g} times its standard error",
    'no_class': "for a reading whose identity fails (a setting whose step-0 identity fails is left out of part A's "
                "statistics and counted), or for a population missing any planned read; an unheld read is left out "
                "and counted",
}
OUTCOMES: Dict[str, str] = {
    'a': 'Found again in both other sets (about 1 in 4).',
    'b': 'Found again in one set only (about 1 in 3).',
    'c': 'Found again in neither (about 3 in 10).',
    'd': 'A set opposes the six (about 1 in 10).',
    'e': 'The other views are found again (sharing in both sets: about 1 in 2, beside).',
    'f': 'Sets i and j push the dose up and the additive term down on strength, as the six do (about 2 in 5, beside).',
    'g': 'All 20 flies under the two rules for partial panels give different classes (about 1 in 3, beside).',
    'h': 'The order of the nine turns on the reading of the model (about 2 in 5, beside).',
    'i': 'The dose does not stand through the input flies (D5.8 minus B; about 1 in 5, beside).',
    'j': 'An identity fails (about 1 in 6, beside).',
}
OUTCOME_RULE = "the first of (a) to (d) that applies is the outcome; (e) to (j) beside ((h) to (j) with part B)"
JUDGMENTS: Tuple[str, ...] = (
    "Readings where the entry is silent, fixed here before any statistic on sets i or j:",
    "1. The curve and the noise of a set's own reading are E134's (READING['set']): the model's pooled values over the "
    "run's 22 validation2 odors against the set's flies' trial means on the odors each was given. 'On its odors' "
    "restricts the reference, the views, the one-fly units and the mean that strength is a multiple of. It is the only "
    "reading under which set k's halves are E150's half rows (E150's path), which step 0's identity requires.",
    "2. Set k against all six is read by its own reading (the six set the curve and the noise). E150's 'all' row is "
    "E134's reading proper (all 20 flies set them); it is set k's 'as_scored' row, the identity's, beside.",
    "3. Halves and groups are scored against their part of the set's reference in the set's one-fly units "
    "(E150's keep_units), on the set's odors and on each shared-odor reading alike.",
    "4. All 20 flies (READING['all20']): a half's views and error against the half's part of E137's full reference, "
    "on the T wirings only (400 halves a run); the S wirings are read for the sets only.",
    "5. The draws (DRAWS_RULE): every combination up to 1,000, else 1,000 drawn without replacement, seeded.",
    "6. Outcomes (b) and (c) are read as excluding a set that opposes the six, so that (d) can apply: (a) to (d) are "
    "then exclusive, as the planner's chances (1/4, 1/3, 3/10, 1/10) imply, and E150's rule also put opposition before "
    "'one panel only'. Each letter's literal condition is recorded beside.",
    "7. (e) is read as sharing found again in both sets i and j (the entry's parenthesis), over the nine on the sets' "
    "own odors; breadth and all views are given beside.",
    "8. (f): on strength, each of sets i and j pushes the dose up and the additive term down (E150's ladder classes "
    "over the set's halves, each read by its own flies); the six's classes beside.",
    "9. (g): the two rules give a different 'reads the calyx' on strength, or a different class of agreement with the "
    "six on strength, over the nine; the other views beside.",
    "10. The ladders' spread (SPREAD_RULE): E136's as scored for set k; for sets i and j the SD over the family's "
    "eight wirings read by the set's own reading.",
    "11. Values are means over T (READING['values']); all eight wirings beside.",
    "12. Step 4's regret is E150's: (the pick's value - the nine's lowest) / (the family's - the nine's lowest) at the "
    "other set's own reading on the same view. The class as scored is E139's or E141's classes.json (E150's write-up "
    "tables) and E136's measure_strength classes.json for E136:A1.",
    "13. Each set by its two groups of recordings (data_prep's v2_groups): each group read by its own flies against "
    "its part of the set's reference; the group split's consistency is rho over a set of settings between the values "
    "against the two groups, beside the median over the set's splits.",
    "14. Step 0's identity: E150's validation2 rows (views/errors.parquet), every setting, T wiring, view and half "
    f"('all' against 'as_scored', every 'sub:' half against the own reading), passed at a largest absolute difference "
    f"of {IDENTITY_TOL:g} or less; a setting whose rows fail gets no class.",
    "15. Sets i and j (and k beside) against the control mixtures: each of the set's four views against each of the "
    "control mixtures' readings that read the calyx in E150's part A (sharing, breadth, all views), over the nine and "
    "over all 27.",
    "16. The prediction per class (in this lock, before any statistic) is mechanical: a class is predicted to hold "
    "where its stated chance is above 1 in 2, not to hold below 1 in 2, and is even at 1 in 2; the predicted outcome is "
    "the most likely of (a) to (d).",
)
HOLDS: Tuple[str, ...] = (
    'no olfsysm change; nothing fitted, searched or weighted; no setting chosen by a held-out panel or by a part of one',
    'no measure, class or yardstick changed: strength by odor alone chooses and gates; no set of flies leaves the '
    'held-out set',
    "validation2 read as a held-out panel; nothing chosen from E138's readings of it",
    "Pratyush's hemibrain only; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat "
    "flies; Yang's processed products only; no bouton region given an identity",
)
PART_B_READ = ("E136's read at fixed parameters with both response rates re-held at validation2's operating point (E150's "
               "runner), the input an input fly of validation2 (E150's frozen frame); the identity run an input fly with "
               "no deviation on P3, which reproduces the saved held validation2 run with 0 differing counts")
REVISIONS: Tuple[dict, ...] = (
    dict(time='2026-11-28 20:46', host='disco',
         what="the lock rewritten before any statistic and before either copy was pushed or read: the first write "
              "(2026-11-28 20:44, queue 3150e22, which a rebase onto hal's runner ec742ea made 7f61635 with the same "
              "E151 files) had part_b.input_flies as the input flies' labels; at hal's runner's request it is now E150's "
              "lock section of validation2 as it is (inputs_sha256, lab_input_sha256, zero_deviation_sha256, ...), and "
              "the labels are part_b.input_fly_labels; nothing else changed"),
)


def _frac(chance: str) -> float:
    m = re.fullmatch(r'about (\d+) in (\d+)', chance)
    return float(m.group(1)) / float(m.group(2)) if m else float('nan')


def prediction() -> dict:
    """The prediction per class from the entry's stated chances (JUDGMENTS 16): 'holds' above 1 in 2, 'does not hold'
    below, 'even' at 1 in 2; the predicted outcome the most likely of (a) to (d)."""
    per = {}
    for k, c in CHANCES.items():
        if k == 'source':
            continue
        p = _frac(c)
        per[k] = dict(chance=c, p=p, predicted='holds' if p > 0.5 else 'even' if p == 0.5 else 'does not hold')
    first = max('abcd', key=lambda x: per[x]['p'])
    return dict(per_class=per, predicted_outcome=first, rule=JUDGMENTS[16], source=CHANCES['source'])


def population():
    """The locked population of validation2's KC somata (all 20 flies, with trials; kcq.stage_readings' fly_side),
    cached."""
    from kcq import stage_readings as R
    if 'pop' not in _CACHE:
        fl = R.fly_side(STAGE, PANEL, COND)
        if fl is None:
            raise RuntimeError(f'no recorded {KEY}')
        _CACHE['pop'] = fl
    return _CACHE['pop']


_CACHE: Dict[object, object] = {}


def all20_flies() -> Tuple[str, ...]:
    """The 20 flies in the population's order."""
    return tuple(str(f) for f in population().flies)


def recorded_counts(pop=None) -> dict:
    """What the lock may read of the recorded population before any statistic: per set its flies (in the population's
    order), KCs, the odors all its flies were given and each fly's own; the odors two sets' flies were all given; the
    groups; E134's reading of the six (`fly_side_read`: its flies and odors, in its order)."""
    from data_prep import stage_population_data as D
    from experiments import E134_population_baseline as B
    from kcq import population_fit as PF
    pop = population() if pop is None else pop
    fps = {f.name: f for f in PF.fly_populations(pop)}
    order = [str(f) for f in pop.flies]
    given = {n: set(fps[n].odors) for n in order}
    panel = list(D.panel_odors(PANEL))
    sets = {}
    for s in PRIMARY_SETS:
        fl = [n for n in order if n in set(SETS_OF_FLIES[s]['flies'])]
        common = set.intersection(*(given[n] for n in fl))
        sets[s] = dict(flies=fl, n_flies=len(fl), n_kcs=int(sum(fps[n].values.shape[0] for n in fl)),
                       odors_all_given=[o for o in panel if o in common],
                       fly_odors={n: [o for o in panel if o in given[n]] for n in fl})
    shared = {f'{a}|{b}': [o for o in panel if all(o in given[n] for n in sets[a]['flies'] + sets[b]['flies'])]
              for a, b in SET_PAIRS}
    six, od = B.fly_side_read(pop)
    grp = D.v2_groups()
    groups = {s: {g: [n for n in sets[s]['flies'] if grp.get(n) == g] for g in GROUPS} for s in PRIMARY_SETS}
    return dict(sets=sets, shared=shared, all20=order, panel_odors=panel, n_kcs_all20=int(
        sum(fps[n].values.shape[0] for n in order)), e134_six=[f.name for f in six], e134_odors=list(od),
        groups=groups, criterion=float(pop.criterion))


def check_constants(counts: Mapping) -> None:
    """The code's sets of flies, their odors and the shared odors are the recorded population's (ValueError otherwise):
    set k is E134's six on E134's odors in its order, each other set's odors are those all its flies were given, the
    shared odors those all flies of both were given, and the 20 flies are the three sets'."""
    bad = []
    if list(SETS_OF_FLIES['k']['flies']) != counts['e134_six'] or list(SETS_OF_FLIES['k']['odors']) != \
            counts['e134_odors']:
        bad.append("set k is not E134's reading of the six")
    for s in PRIMARY_SETS:
        c = counts['sets'][s]
        if c['flies'] != list(SETS_OF_FLIES[s]['flies']):
            bad.append(f'set {s}: flies {c["flies"]}')
        if set(c['odors_all_given']) != set(SETS_OF_FLIES[s]['odors']):
            bad.append(f'set {s}: odors all given {c["odors_all_given"]}')
    for (a, b), od in SHARED_ODORS.items():
        if set(counts['shared'][f'{a}|{b}']) != set(od):
            bad.append(f'{a}|{b}: shared {counts["shared"][f"{a}|{b}"]}')
    if sorted(counts['all20']) != sorted(f for s in PRIMARY_SETS for f in SETS_OF_FLIES[s]['flies']):
        bad.append('the 20 flies are not the three sets')
    if bad:
        raise ValueError('; '.join(bad))


def set_splits(set_name: str) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """A set's splits as index tuples into its flies (SETS_OF_FLIES order; all20: the population's): every split for
    k, i and j (E143's `stage_splits`: 10, 35, 10), N_SEEDED_ALL20 seeded halves of 10 against 10 for all 20
    (kcq.population_fit's split_halves at SPLIT_SEED)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from kcq import population_fit as PF
    if set_name == ALL20:
        return [(tuple(sorted(int(i) for i in a)), tuple(sorted(int(i) for i in b)))
                for a, b in PF.split_halves(20, N_SEEDED_ALL20, SPLIT_SEED)]
    return E143m.stage_splits(len(SETS_OF_FLIES[set_name]['flies']))


def set_halves(set_name: str) -> List[Tuple[int, ...]]:
    """Every half of every split of a set, once each, in order."""
    out: List[Tuple[int, ...]] = []
    seen = set()
    for a, b in set_splits(set_name):
        for h in (a, b):
            if h not in seen:
                seen.add(h)
                out.append(h)
    return out


def set_flies(set_name: str) -> Tuple[str, ...]:
    return all20_flies() if set_name == ALL20 else tuple(SETS_OF_FLIES[set_name]['flies'])


def sub_name(idx: Sequence[int]) -> str:
    return E150.sub_name(idx)


def lock_files() -> Dict[str, Path]:
    """The input files the statistics rest on (their sha256 in the lock, checked by `require_lock`)."""
    from data_prep import stage_population_data as D
    r = H.shared_dir() / 'results'
    e150 = r / E150.EXPERIMENT
    fr = e150 / 'input_flies' / PART_B_INPUT
    out = {'e134_lock': H.HERE / 'experiments' / 'E134_lock.json', 'e137_lock': H.HERE / 'experiments' / 'E137_lock.json',
           'e150_lock': E150.LOCK_COPY, 'e150_errors': e150 / 'views' / 'errors.parquet',
           'e150_part_a_classes': e150 / 'part_a_classes.json', 'e136_classes': r / E150.E136 / 'measure_strength' /
           'classes.json', 'e139_classes': r / E150.E139 / 'classes.json', 'e141_classes': r / E150.E141 /
           'classes.json', 'e137_v2_flies': r / 'E137_heldout_readings' / 'validation2_flies.csv',
           'population': D.pop_path(POP_KEY), 'input_frames_manifest': fr / 'manifest.json'}
    for f in tuple(input_fly_labels()) + (IDENTITY_FLY, 'lab'):
        out[f'input_frame_{f}'] = fr / f'{f}.parquet'
    return out


def part_b_section(e150_lock: Mapping, manifest: Optional[Mapping] = None) -> dict:
    """Part B's settings, points, tags and input frames (E150's lock section for validation2 and its frames' files;
    `manifest` the frames' manifest.json, read from E150's results by default)."""
    v2 = e150_lock['input_flies'][PART_B_INPUT]
    man = manifest if manifest is not None else json.loads(
        (H.shared_dir() / 'results' / E150.EXPERIMENT / 'input_flies' / PART_B_INPUT / 'manifest.json').read_text())
    if list(man['labels']) != list(input_fly_labels()):
        raise ValueError(f"E150's frames {man['labels']} are not {input_fly_labels()}")
    if dict(man['sha256']) != dict(v2['inputs_sha256']) or man['zero_sha256'] != v2['zero_deviation_sha256']:
        raise ValueError("E150's frames' manifest differs from E150's lock section")
    # input_flies: E150's lock section of validation2 as it is (hal's runner, E151_reads.lock_input_section, reads
    # its inputs_sha256, lab_input_sha256 and zero_deviation_sha256 there)
    return dict(settings=list(PART_B_SETTINGS), sources={s: list(v) for s, v in SETTING_SOURCE.items()},
                nine={s: list(v) for s, v in NINE_PART_B.items()}, input=PART_B_INPUT,
                input_flies=json.loads(json.dumps(v2)), input_fly_labels=list(input_fly_labels()),
                input_fly_keys=dict(v2['flies']),
                identity=dict(fly=IDENTITY_FLY, wiring=IDENTITY_WIRING), input_variant=INPUT_VARIANT,
                hold_tol=HOLD_TOL, read=PART_B_READ,
                points={str(s): [point_tag(p.setting, p.fly, p.wiring) for p in planned_points(s)] for s in (6, 7)},
                input_frames=dict(source="E150's lock section 'input_flies'.validation2 and its frozen frames "
                                         "(results/E150_heldout_panels_calyx/input_flies/validation2/)",
                                  inputs_sha256=dict(v2['inputs_sha256']), lab_input_sha256=v2['lab_input_sha256'],
                                  zero_deviation_sha256=v2['zero_deviation_sha256'],
                                  source_sha256=v2['source_sha256'], slope=v2['slope'],
                                  file_sha256=dict(man['file_sha256'])))


def lock_contents() -> dict:
    """The lock's contents (the entry's definitions, before any statistic on sets i or j): the sets of flies with their
    odors (set k's read from E134's reading), the shared odors, the splits and the draws, a set's own reading, E137's
    two rules for all 20 flies, the settings and their sets and ladders, the classes' thresholds and outcomes, part B's
    settings, points and tags, and E150's frozen input frames' sha256 for validation2; the input files' sha256."""
    counts = recorded_counts()
    check_constants(counts)
    e150l = json.loads(E150.LOCK_COPY.read_text())
    sets = {s: dict(flies=list(SETS_OF_FLIES[s]['flies']), odors=list(SETS_OF_FLIES[s]['odors']),
                    n_kcs=counts['sets'][s]['n_kcs'], splits=[[list(a), list(b)] for a, b in set_splits(s)],
                    n_halves=len(set_halves(s)), groups=counts['groups'][s],
                    fly_odors=counts['sets'][s]['fly_odors']) for s in PRIMARY_SETS}
    all20 = dict(flies=list(counts['all20']), odors=counts['panel_odors'], n_kcs=counts['n_kcs_all20'],
                 rules=list(ALL20_RULES), e137_rules=ALL20_E137_RULE, anchor=list(ALL20_ANCHOR),
                 splits=[[list(a), list(b)] for a, b in set_splits(ALL20)], n_halves=len(set_halves(ALL20)),
                 wirings=list(T_WIRINGS))
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, runner=RUNNER, part_b_score_module=PART_B_SCORE_MODULE,
        planner=PLANNER, host=_host(), time=_now(), commits=H.code_commits(), entry=ENTRY,
        part_a=dict(key=KEY, population_key=list(POP_KEY), criterion=counts['criterion'], sets=sets,
                    shared_odors={f'{a}|{b}': list(v) for (a, b), v in SHARED_ODORS.items()}, all20=all20,
                    reading=READING, draws=DRAWS_RULE, max_draws=MAX_DRAWS, boot_seed=BOOT_SEED,
                    views=list(VIEWS), settings=list(SETTINGS), setting_sets={k: list(v) for k, v in
                                                                              SETTING_SETS.items()},
                    nine=NINE, ladders={k: [list(x) for x in v] for k, v in LADDERS.items()},
                    wirings=dict(T=list(T_WIRINGS), S=list(S_WIRINGS)), spread_rule=SPREAD_RULE,
                    cmix=dict(key=CMIX_KEY, calyx_views=list(CMIX_CALYX_VIEWS)),
                    half_labels=dict(all=HALF_ALL, as_scored=HALF_AS_SCORED, group_prefix=GROUP_PREFIX,
                                     half="E150's 'sub:<indices>'"),
                    thresholds=dict(decided_median=DECIDED_MEDIAN, decided_min=DECIDED_MIN,
                                    least_percentile=LEAST_PERCENTILE, splits_all_max=SPLITS_ALL_MAX,
                                    agree_median=AGREE_MEDIAN, agree_share=AGREE_SHARE, places_share=PLACES_SHARE,
                                    order_stands_rho=ORDER_STANDS_RHO, stands_se=STANDS_SE,
                                    identity_tol=IDENTITY_TOL)),
        part_b=part_b_section(e150l),
        classes=CLASSES, outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE, chances=CHANCES, prediction=prediction(),
        judgments=list(JUDGMENTS), holds=list(HOLDS), revisions=list(REVISIONS),
        e150_lock_sha256=E150._sha256(E150.LOCK_COPY),
        files={k: E150.file_record(v) for k, v in lock_files().items()}), default=str))


def check_lock_constants(lock: Mapping) -> None:
    """The code's constants are the lock's (ValueError otherwise): the sets, their odors, the shared odors, the
    thresholds, the settings and part B's settings and points."""
    pa, bad = lock['part_a'], []
    for s in PRIMARY_SETS:
        if pa['sets'][s]['flies'] != list(SETS_OF_FLIES[s]['flies']) or pa['sets'][s]['odors'] != list(
                SETS_OF_FLIES[s]['odors']):
            bad.append(f'set {s}')
        if pa['sets'][s]['splits'] != [[list(a), list(b)] for a, b in set_splits(s)]:
            bad.append(f'set {s} splits')
    if pa['shared_odors'] != {f'{a}|{b}': list(v) for (a, b), v in SHARED_ODORS.items()}:
        bad.append('shared odors')
    if pa['settings'] != list(SETTINGS) or pa['nine'] != NINE or list(pa['setting_sets'][NINE]) != list(
            SETTING_SETS[NINE]):
        bad.append('settings')
    th = pa['thresholds']
    for k, v in dict(decided_median=DECIDED_MEDIAN, decided_min=DECIDED_MIN, agree_median=AGREE_MEDIAN,
                     agree_share=AGREE_SHARE, places_share=PLACES_SHARE, order_stands_rho=ORDER_STANDS_RHO,
                     identity_tol=IDENTITY_TOL).items():
        if float(th[k]) != float(v):
            bad.append(k)
    if (pa['max_draws'], pa['boot_seed']) != (MAX_DRAWS, BOOT_SEED):
        bad.append('draws')
    pb = lock['part_b']
    if pb['settings'] != list(PART_B_SETTINGS) or pb['points'] != {
            str(s): [point_tag(p.setting, p.fly, p.wiring) for p in planned_points(s)] for s in (6, 7)}:
        bad.append("part B's settings or points")
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def _strip(d: Mapping) -> dict:
    return {k: v for k, v in d.items() if k not in ('time', 'host', 'commits', 'revisions')}


def stats_written() -> List[str]:
    """Any statistic of this experiment already written (results/: step 0, the views, part A, the score; the local
    views' chunks)."""
    rd = results_dir()
    found = []
    for pat in ('step0*', 'prediction.json', 'views', 'part_a_*', 'classes.json', 'score_*', 'provenance_*'):
        found += [str(p) for p in rd.glob(pat)]
    found += [str(p) for p in local_dir().glob('views_chunks/*')]
    return sorted(found)


def part_lock() -> dict:
    """Writes the lock (results/.../lock.json and experiments/E151_lock.json, the same bytes), refusing if one exists
    or any statistic on sets i or j has been written; then commit experiments/E151_lock.json. A lock that exists is
    never rewritten: it is returned if its contents are these (time, host and commits aside), else RuntimeError."""
    lock = lock_contents()
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if _strip(old) == _strip(lock):
            print(f'{old_p} exists with these contents: not rewritten', flush=True)
            return old
        raise RuntimeError(f'{old_p} exists and differs: the lock is not rewritten')
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(lock, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    print(f'wrote {LOCK_COPY} and {lock_path()}; commit {LOCK_COPY.name} before any other part', flush=True)
    return lock


def require_lock(part: str = 'A', copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy), its files
    checked; part 'B' also requires its part-B section (the settings, points and input frames). PermissionError
    otherwise."""
    from kcq import stage_readings as R
    copy = LOCK_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no lock yet (--part lock, then commit it)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = lock_path() if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    lock = json.loads(copy.read_text())
    pb = lock.get('part_b') or {}
    if part == 'B' and not (pb.get('input_frames') and pb.get('points') and isinstance(pb.get('input_flies'), Mapping)
                            and 'inputs_sha256' in pb['input_flies']):
        raise PermissionError(f"{copy.name} has no part-B section (settings, points and input frames)")
    check_lock_constants(lock)
    E150.check_files(lock)
    lock['sha256'] = E150._sha256(copy)
    return lock


# ---------------------------------------------------------------------------
# a set's reading

def _e134_lock() -> dict:
    """E134's committed lock (kcq.stage_readings' require_lock), cached: read_run's provenance."""
    from kcq import stage_readings as R
    if 'e134_lock' not in _CACHE:
        _CACHE['e134_lock'] = R.require_lock()
    return _CACHE['e134_lock']


def _fly_pops() -> Dict[str, object]:
    """Each recorded fly's population (kcq.population_fit's fly_populations of the locked population), by name."""
    from kcq import population_fit as PF
    if 'fly_pops' not in _CACHE:
        _CACHE['fly_pops'] = {str(f.name): f for f in PF.fly_populations(population())}
    return _CACHE['fly_pops']


def _subset_population(names: Tuple[str, ...]):
    """The locked population restricted to `names` (kcq.stage_readings' subset_flies), cached per set of flies so
    that the noise model cached on it is computed once; all 20 flies are the population itself."""
    from kcq import stage_readings as R
    names = tuple(names)
    if names == all20_flies():
        return population()
    key = ('sub', names)
    if key not in _CACHE:
        _CACHE[key] = R.subset_flies(population(), list(names))
    return _CACHE[key]


def _fly_cache(names: Optional[Tuple[str, ...]]):
    """The FlyCache of a reading: `names` the only flies of validation2's somata (no fallback), or None for E134's
    reading as scored (all 20 flies, the population as kcq.stage_readings' fly_side loads it)."""
    from kcq import stage_readings as R
    key = ('cache', None if names is None else tuple(names))
    if key not in _CACHE:
        fixed = {(STAGE, PANEL, c): None for c in R.CONDITIONS}
        fixed[(STAGE, PANEL, COND)] = population() if names is None else _subset_population(tuple(names))
        _CACHE[key] = R.FlyCache(fixed=fixed, fallback=False)
    return _CACHE[key]


def reading_odors(set_name: str, odors: Optional[Sequence[str]] = None) -> List[str]:
    """A reading's odors in the panel's order: the set's (SETS_OF_FLIES) or `odors`; all 22 for all 20 flies."""
    from data_prep import stage_population_data as D
    panel = list(D.panel_odors(PANEL))
    if set_name == ALL20:
        return panel
    od = set(SETS_OF_FLIES[set_name]['odors'] if odors is None else odors)
    return [o for o in panel if o in od]


def odors_label(set_name: str, odors: Optional[Sequence[str]] = None, rule: Optional[str] = None) -> str:
    """'own', a pair's 'a|b' (its shared odors), or all 20's rule."""
    if set_name == ALL20:
        return str(rule)
    if odors is None or set(odors) == set(SETS_OF_FLIES[set_name]['odors']):
        return OWN
    for (a, b), od in SHARED_ODORS.items():
        if set_name in (a, b) and set(od) == set(odors):
            return f'{a}|{b}'
    return 'odors:' + '-'.join(reading_odors(set_name, odors))


def set_reference(set_name: str, odors: Optional[Sequence[str]] = None, rule: Optional[str] = None):
    """The reference of a set's flies on its odors (or `odors`): kcq.population_fit's fly_reference with E134's breadth
    edges for their number (E143's `_reference` for set k on its 15 odors); for all 20 E137's `v2_reference` under
    `rule` ('anchor' or 'scale_per_fly'). Cached."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as PF
    od = reading_odors(set_name, odors)
    key = ('ref', set_name, tuple(od), rule)
    if key not in _CACHE:
        fps = [_fly_pops()[n] for n in set_flies(set_name)]
        if set_name == ALL20:
            from experiments import E137_heldout_readings as E137
            if rule not in ALL20_RULES:
                raise ValueError(f'all 20 flies need a rule of {ALL20_RULES}, not {rule!r}')
            _CACHE[key] = E137.v2_reference(fps, od, ALL20_E137_RULE[rule])
        else:
            _CACHE[key] = PF.fly_reference(fps, od, B.breadth_edges(len(od)))
    return _CACHE[key]


def set_reading(set_name: str, odors: Optional[Sequence[str]] = None, half: Optional[Sequence[int]] = None,
                rule: Optional[str] = None, curve: str = 'own') -> SetReading:
    """A set's own reading (E134's reading of validation2's somata given the set): its flies (or the half of them at
    the indices `half`, in SETS_OF_FLIES order) on its odors (or `odors`, e.g. SHARED_ODORS[(a, b)]) set the curve and
    the noise, the criterion is E134's lock's, and strength is a multiple of the mean over those odors. `cache` is the
    kcq.stage_readings FlyCache for `read_run`, `ref` the reference for PF.reference_views and PF.score_views.

    The lock's READING: the curve is set on the model's 22 validation2 odors against the flies' trial means on the
    odors each was given (E134's), and `odors` restricts the reference; a half (or a group: any indices) is scored
    against its part of the set's reference in the set's units. `set_name` ALL20 reads all 20 flies under E137's
    `rule`; `curve` 'as_scored' is E134's reading as scored (all 20 flies set the curve and the noise; E150's 'all'
    row for set k)."""
    from kcq import population_fit as PF
    flies = set_flies(set_name)
    names = flies if half is None else tuple(flies[int(i)] for i in half)
    full = set_reference(set_name, odors, rule)
    ref = full if half is None else PF.subset_reference(full, list(names), keep_units=True)
    if curve not in ('own', 'as_scored'):
        raise ValueError(f'{curve=}')
    cache = _fly_cache(None if curve == 'as_scored' else names)
    return SetReading(set_name=set_name, flies=names, odors=tuple(full.odors),
                      half=None if half is None else tuple(int(i) for i in half), cache=cache, ref=ref)


def read_population(run, wiring: str, cache):
    """A run's KC somata at validation2 read as kcq.stage_readings' read_run reads them with `cache`'s flies (E134's
    lock, E136's seed index of `wiring`): the population (hal's Population)."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    rd = R.read_run(run, stages=[STAGE], lock=_e134_lock(), flies=cache, seed_index=F.seed_index(wiring))
    pop = rd.populations.get((STAGE, PANEL, COND))
    if pop is None:
        raise RuntimeError(f'{getattr(run, "tag", run)}: no {KEY} read ({rd.skipped})')
    return pop


def score_population(pop, ref):
    """(views, scores) of a population against a reference (PF.reference_views restricted to its odors,
    PF.score_views); a reference odor the population lacks is an error."""
    from kcq import population_fit as PF
    lack = [o for o in ref.odors if o not in pop.values.columns]
    if lack:
        raise ValueError(f'the model lacks {lack}')
    views = PF.reference_views(pop, ref)
    return views, PF.score_views(views, ref)


def read_run_at_set(run, wiring: str, reading: SetReading):
    """A run's KC somata at validation2 read through a set's reading: (views, scores), PF.reference_views(population,
    reading.ref) restricted to the reading's odors and PF.score_views(views, reading.ref); E136's seed index of
    `wiring`."""
    return score_population(read_population(run, wiring, reading.cache), reading.ref)


# ---------------------------------------------------------------------------
# the saved runs and the read of every setting

def setting_runs(name: str, wirings: Sequence[str] = WIRINGS) -> Dict[str, object]:
    """A saved setting's validation2 runs per wiring of `wirings` (missing ones left out): E150's `setting_runs` given
    the wirings (E143's settings by E143's `setting_runs`, E145's classed points by E145's `cell_loader`, E149's picks
    by E149's `load_read`)."""
    from types import SimpleNamespace
    if name.startswith('E145_'):
        from experiments import E145_score as S
        load = S.cell_loader(name.split('_', 1)[1])
        return {w: r for w in wirings for r in [load(SimpleNamespace(panel=PANEL, wiring=w, half=None))]
                if r is not None}
    if name.startswith('E149_'):
        from experiments import E149_two_view_picks as E149m
        p = E149m.picks()[name.split('_', 1)[1]]
        return {w: r for w in wirings for r in [E149m.load_read(E149m.Point(E149m.pick_step(p), p.name, PANEL, w))]
                if r is not None}
    from experiments import E143_megamat_fly_sampling as E143m
    return E143m.setting_runs(E143m.SETTING_BY_NAME[name], PANEL, wirings)


Target = namedtuple('Target', 'set odors half ref')


def group_indices(set_name: str, group: str) -> Tuple[int, ...]:
    """A group's flies of a set (data_prep's v2_groups, as the lock records them) as indices into the set's flies."""
    from data_prep import stage_population_data as D
    g = D.v2_groups()
    fl = set_flies(set_name)
    return tuple(i for i, f in enumerate(fl) if g.get(f) == group)


def read_plan(on_t: bool = True, sets: Sequence[str] = PRIMARY_SETS + (ALL20,),
              as_scored: bool = True) -> List[Tuple[Optional[Tuple[str, ...]], List[Target]]]:
    """The reads of one run: (the flies that set the curve and the noise, None for E134's reading as scored; the
    references each read is scored against). Set k as scored (on its odors and on its shared odors) and all 20 under
    both rules share E134's read; each set's own read, every half of every split and its two groups, on its odors and
    on each pair's shared odors (the groups on its own odors); all 20's 400 halves only `on_t` (READING['all20'])."""
    plan: Dict[Optional[Tuple[str, ...]], List[Target]] = {}

    def add(names, tg):
        plan.setdefault(None if names is None else tuple(names), []).append(tg)

    if as_scored and 'k' in sets:
        add(None, Target('k', OWN, HALF_AS_SCORED, set_reading('k').ref))
        for (a, b), od in SHARED_ODORS.items():
            if 'k' in (a, b):
                add(None, Target('k', f'{a}|{b}', HALF_AS_SCORED, set_reading('k', od).ref))
    if ALL20 in sets:
        for rule in ALL20_RULES:
            add(None, Target(ALL20, rule, HALF_ALL, set_reading(ALL20, rule=rule).ref))
            if on_t:
                for h in set_halves(ALL20):
                    rd = set_reading(ALL20, half=h, rule=rule)
                    add(rd.flies, Target(ALL20, rule, sub_name(h), rd.ref))
    for s in [x for x in sets if x in PRIMARY_SETS]:
        odl = [(OWN, None)] + [(f'{a}|{b}', od) for (a, b), od in SHARED_ODORS.items() if s in (a, b)]
        for lab, od in odl:
            rd = set_reading(s, od)
            add(rd.flies, Target(s, lab, HALF_ALL, rd.ref))
            for h in set_halves(s):
                rd = set_reading(s, od, half=h)
                add(rd.flies, Target(s, lab, sub_name(h), rd.ref))
        for g in GROUPS:
            idx = group_indices(s, g)
            if idx:
                rd = set_reading(s, half=idx)
                add(rd.flies, Target(s, OWN, f'{GROUP_PREFIX}{g}', rd.ref))
    return list(plan.items())


def read_runs(name: str, runs: Mapping[str, object], plan_t, plan_s=None) -> pd.DataFrame:
    """One setting's runs read by a plan (`read_plan`; `plan_s` on the S wirings, default `plan_t`): rows name,
    wiring, set, odors, half and one column per view ('all' the error over the three)."""
    rows = []
    for w, run in runs.items():
        for names, targets in (plan_t if w in T_WIRINGS or plan_s is None else plan_s):
            pop = read_population(run, w, _fly_cache(names))
            for tg in targets:
                _, sc = score_population(pop, tg.ref)
                rows.append(dict(name=name, wiring=w, set=tg.set, odors=tg.odors, half=tg.half,
                                 strength=sc.views.get('strength'), sharing=sc.views.get('sharing'),
                                 breadth=sc.views.get('breadth'), all=sc.error))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# writing

def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n')
    os.replace(tmp, path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def provenance(part: str, lock: Mapping, **extra) -> None:
    _write_json(results_dir() / f'provenance_{part}.json',
                dict(part=part, script=SCRIPT, **H.code_commits(), host=_host(), time=_now(),
                     lock_sha256=lock.get('sha256'), **extra))


def views_dir() -> Path:
    d = results_dir() / 'views'
    d.mkdir(parents=True, exist_ok=True)
    return d


# ---------------------------------------------------------------------------
# step 0

def e150_errors() -> pd.DataFrame:
    """E150's part A views (results/E150_heldout_panels_calyx/views/errors.parquet), cached."""
    if 'e150_err' not in _CACHE:
        e = pd.read_parquet(H.results_dir(E150.EXPERIMENT) / 'views' / 'errors.parquet')
        for c in ('name', 'wiring', 'key', 'reading'):
            e[c] = e[c].astype(str)
        _CACHE['e150_err'] = e
    return _CACHE['e150_err']


def identity_rows(name: str, mine: pd.DataFrame) -> pd.DataFrame:
    """Step 0's identity for one setting: E150's validation2 rows (every T wiring, its 'all' and every half) against
    this path's set k on its odors ('as_scored' for 'all', the own reading for each half), per view; and beside, set
    k's own reading against all six (the six set the curve) against E150's 'all'."""
    e = e150_errors()
    e = e[(e['key'] == KEY) & (e['name'] == name) & e['wiring'].isin(list(T_WIRINGS))]
    m = mine[(mine['set'] == 'k') & (mine['odors'] == OWN)]
    rows = []
    for r in e.itertuples():
        for half, kind in ([(HALF_AS_SCORED, 'identity'), (HALF_ALL, 'beside: own reading of all six')]
                           if r.reading == 'all' else [(r.reading, 'identity')]):
            x = m[(m['wiring'] == r.wiring) & (m['half'] == half)]
            rec = dict(name=name, wiring=r.wiring, e150_reading=r.reading, half=half, kind=kind, found=len(x) == 1)
            for v in VIEWS:
                ours = float(x[v].iloc[0]) if len(x) == 1 else np.nan
                rec[f'e150_{v}'], rec[v] = float(getattr(r, v)), ours
                rec[f'diff_{v}'] = abs(ours - float(getattr(r, v)))
            rec['max_abs_diff'] = max(rec[f'diff_{v}'] for v in VIEWS)
            rows.append(rec)
    out = pd.DataFrame(rows)
    n_halves = len(set_halves('k')) + 1
    if len(out[out.kind == 'identity']) != len(T_WIRINGS) * n_halves:
        raise RuntimeError(f"{name}: E150 holds {len(out[out.kind == 'identity'])} validation2 rows on T, not "
                           f"{len(T_WIRINGS) * n_halves}")
    return out


def _class_as_scored() -> Dict[str, dict]:
    """The saved settings' classes as their own experiments scored them (E139's and E141's classes.json, E136's
    measure_strength classes.json for E136:A1), by setting name."""
    r = H.shared_dir() / 'results'
    out = {}
    for prefix, path in (('E139:', r / E150.E139 / 'classes.json'), ('E141:', r / E150.E141 / 'classes.json'),
                         ('E136:', r / E150.E136 / 'measure_strength' / 'classes.json')):
        cl = (json.loads(path.read_text()).get('classes') or {}) if path.exists() else {}
        for arm, c in cl.items():
            out.setdefault(f'{prefix}{arm}', c)
    return out


def class_as_scored(setting: str, classes: Optional[Mapping[str, dict]] = None) -> str:
    """A setting's class as scored, with its reasons and the panels it is worse at (E150's write-up tables' form)."""
    c = (classes if classes is not None else _class_as_scored()).get(setting)
    if not c:
        return '–'
    extra = [', '.join(c['reasons'])] if c.get('reasons') else []
    if c.get('panel_worse'):
        extra.append('worse at ' + ', '.join(c['panel_worse']))
    return str(c.get('cls')) + (f" ({'; '.join(extra)})" if extra else '')


def flies_rows() -> pd.DataFrame:
    """Each reading's flies (no model): the floor and one fly against the others (E137's `flies_summary`), for each
    set on its odors and its shared odors, each set's two groups (on the set's odors, their own units) and all 20 under
    both rules."""
    from experiments import E137_heldout_readings as E137
    from kcq import population_fit as PF
    rows = []
    specs = [(s, lab, od, None) for s in PRIMARY_SETS for lab, od in
             [(OWN, None)] + [(f'{a}|{b}', v) for (a, b), v in SHARED_ODORS.items() if s in (a, b)]]
    specs += [(ALL20, r, None, r) for r in ALL20_RULES]
    for s, lab, od, rule in specs:
        ref = set_reference(s, od, rule)
        fps = [_fly_pops()[n] for n in set_flies(s)]
        rows.append(dict(set=s, odors=lab, half=HALF_ALL, n_flies=len(fps), n_odors=len(ref.odors),
                         **E137.flies_summary(fps, ref)))
    for s in PRIMARY_SETS:
        for g in GROUPS:
            idx = group_indices(s, g)
            if len(idx) < 2:
                rows.append(dict(set=s, odors=OWN, half=f'{GROUP_PREFIX}{g}', n_flies=len(idx)))
                continue
            sub = PF.subset_reference(set_reference(s), [set_flies(s)[i] for i in idx], keep_units=False)
            fps = [_fly_pops()[set_flies(s)[i]] for i in idx]
            rows.append(dict(set=s, odors=OWN, half=f'{GROUP_PREFIX}{g}', n_flies=len(idx), n_odors=len(sub.odors),
                             **E137.flies_summary(fps, sub)))
    return pd.DataFrame(rows)


def e137_identity(fl: pd.DataFrame) -> pd.DataFrame:
    """E137's floors and one fly against the others on all 20 flies under both rules (validation2_flies.csv, rows
    'all'), against this path's."""
    t = pd.read_csv(H.shared_dir() / 'results' / 'E137_heldout_readings' / 'validation2_flies.csv')
    rows = []
    for rule in ALL20_RULES:
        e = t[(t['flies'] == 'all') & (t['rule'] == ALL20_E137_RULE[rule])].iloc[0]
        m = fl[(fl['set'] == ALL20) & (fl['odors'] == rule)].iloc[0]
        cols = [c for c in t.columns if c.startswith(('floor_', 'loo_mean_', 'loo_max_')) and c != 'loo_max_fly']
        d = max(abs(float(e[c]) - float(m[c])) for c in cols)
        rows.append(dict(rule=rule, e137_rule=ALL20_E137_RULE[rule], n_columns=len(cols), max_abs_diff=d,
                         loo_max_fly=m['loo_max_fly'], e137_loo_max_fly=e['loo_max_fly'],
                         passed=bool(d <= 1e-9 and m['loo_max_fly'] == e['loo_max_fly'])))
    return pd.DataFrame(rows)


def part_step0() -> dict:
    """Step 0 (no simulation; before part A's statistics): the prediction per class (prediction.json, the lock's); the
    identity of this path with E150's validation2 rows for the 27 settings on T, set k against all six and both halves
    of every split (step0_identity.csv; E151's set k as scored against E150's 'all', its own reading of each half
    against E150's halves; its own reading of all six beside); E136's spreads of validation2 from the family's eight
    wirings read as scored (step0_spreads.csv); E137's floors and most atypical flies on the 20 (step0_e137.csv); each
    reading's floor and one fly against the others (step0_flies.csv); the control mixtures' readings that read the
    calyx in E150 (CMIX_CALYX_VIEWS, checked)."""
    lock = require_lock()
    t0 = time.time()
    pp = results_dir() / 'prediction.json'
    if not pp.exists():
        _write_json(pp, dict(lock['prediction'], chances=lock['chances'], written=_now(), host=_host(),
                             from_lock=lock.get('sha256')))
    plan_k = read_plan(sets=('k',))
    plan_k = [(n, [t for t in tg if t.odors == OWN]) for n, tg in plan_k]
    plan_k = [(n, tg) for n, tg in plan_k if tg]
    idn, spread_rows = [], []
    for name in SETTINGS:
        runs = setting_runs(name, T_WIRINGS)
        mine = read_runs(name, runs, plan_k)
        idn.append(identity_rows(name, mine))
        print(f'step 0: {name} read, {time.time() - t0:.0f} s', flush=True)
    idt = pd.concat(idn, ignore_index=True)
    _write_csv(idt, 'step0_identity.csv')
    core = idt[idt['kind'] == 'identity']
    by = core.groupby('name')['max_abs_diff'].max()
    failed = sorted(by[~(by <= IDENTITY_TOL)].index)
    # E136's spreads from the family's eight wirings, read as scored (set k, 'as_scored')
    fam = read_runs('family', setting_runs('family', WIRINGS),
                    [(None, [Target('k', OWN, HALF_AS_SCORED, set_reading('k').ref)])])
    cl136 = json.loads((H.results_dir(E150.E136) / 'measure_strength' / 'classes.json').read_text())
    for view, scored in (('strength', cl136['spreads']['validation2/validation2/on']),
                         ('all', cl136['beside']['spreads_all_views']['validation2/validation2/on'])):
        got = float(np.std(fam[view].to_numpy(dtype=float), ddof=1))
        spread_rows.append(dict(view=view, n_wirings=int(fam['wiring'].nunique()), sd_as_scored_here=got,
                                e136=float(scored), abs_diff=abs(got - float(scored))))
    sp = pd.DataFrame(spread_rows)
    _write_csv(sp, 'step0_spreads.csv')
    fl = flies_rows()
    _write_csv(fl, 'step0_flies.csv')
    e137 = e137_identity(fl)
    _write_csv(e137, 'step0_e137.csv')
    pa150 = json.loads((H.results_dir(E150.EXPERIMENT) / 'part_a_classes.json').read_text())
    cmix_calyx = [v for v, ok in pa150['reads_calyx'][CMIX_KEY].items() if ok]
    beside = idt[idt['kind'] != 'identity']
    rec = dict(part='step0', host=_host(), time=_now(), lock_sha256=lock.get('sha256'),
               identity_max_abs_diff=float(core['max_abs_diff'].max()), identity_tol=IDENTITY_TOL,
               identity_passed=not failed and bool(core['found'].all()), identity_failed_settings=failed,
               identity_rows=int(len(core)), identity_settings=int(core['name'].nunique()),
               own_all_six_vs_e150_all_max_abs_diff=float(beside['max_abs_diff'].max()),
               own_all_six_vs_e150_all_median_abs_diff_strength=float(beside['diff_strength'].median()),
               spreads_e136_max_abs_diff=float(sp['abs_diff'].max()),
               e137_passed=bool(e137['passed'].all()), e137_max_abs_diff=float(e137['max_abs_diff'].max()),
               cmix_calyx_views=cmix_calyx, cmix_calyx_as_locked=sorted(cmix_calyx) == sorted(CMIX_CALYX_VIEWS),
               floors={f"{r.set}/{r.odors}/{r.half}": dict(n_flies=r.n_flies, floor=getattr(r, 'floor_error', None),
                                                         floor_strength=getattr(r, 'floor_view_strength', None),
                                                         loo_mean_strength=getattr(r, 'loo_mean_view_strength', None),
                                                         loo_max_strength=getattr(r, 'loo_max_view_strength', None))
                       for r in fl.itertuples()},
               seconds=round(time.time() - t0, 1))
    _write_json(results_dir() / 'step0.json', rec)
    provenance('step0', lock)
    return rec


def require_step0() -> dict:
    """step0.json (`part_step0`), with the identity found for every setting; RuntimeError before it or where the
    identity fails for every setting (the path is then not E150's: find why first)."""
    p = results_dir() / 'step0.json'
    if not p.exists():
        raise RuntimeError('step 0 first (--part step0): the identity comes before part A')
    s0 = json.loads(p.read_text())
    if len(s0.get('identity_failed_settings') or []) >= len(SETTINGS):
        raise RuntimeError("step 0's identity failed for every setting: this path is not E150's")
    return s0


# ---------------------------------------------------------------------------
# part A's read

def _views_job(name: str) -> dict:
    out = local_dir('views_chunks')
    ep = out / f'{name.replace(":", "__")}__errors.parquet'
    if ep.exists():
        return dict(name=name, status='saved before')
    t0 = time.time()
    runs = setting_runs(name, WIRINGS)
    if not all(w in runs for w in T_WIRINGS):
        return dict(name=name, status=f'only {sorted(runs)}')
    df = read_runs(name, runs, _CACHE['plan_t'], _CACHE['plan_s'])
    tmp = ep.with_name(f'.{ep.name}.{os.getpid()}.tmp')
    df.to_parquet(tmp, index=False)
    os.replace(tmp, ep)
    return dict(name=name, status='read', wirings=sorted(runs), rows=int(len(df)), seconds=round(time.time() - t0, 1))


def part_views(jobs: int = 1) -> dict:
    """Part A's read: every saved setting's validation2 runs (all eight wirings where saved) read at sets k, i and j by
    each set's own reading and by each half of every split and each group, on its odors and on each pair's shared
    odors, set k as scored beside, and all 20 under E137's two rules (on T with its 400 halves); resumable per setting
    in outputs/.../views_chunks/, `jobs` processes (fork; OMP_NUM_THREADS=1 each); results/.../views/errors.parquet
    and summary.json."""
    lock = require_lock()
    s0 = require_step0()
    commits = {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}
    t0 = time.time()
    _CACHE['plan_t'] = read_plan(on_t=True)
    _CACHE['plan_s'] = read_plan(on_t=False)
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(jobs) as pool:
            rows = []
            for r in pool.imap_unordered(_views_job, list(SETTINGS)):
                print(json.dumps(r), flush=True)
                rows.append(r)
    else:
        rows = []
        for n in SETTINGS:
            rows.append(_views_job(n))
            print(json.dumps(rows[-1]), flush=True)
    fs = sorted(local_dir('views_chunks').glob('*__errors.parquet'))
    df = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
    for c in ('name', 'wiring', 'set', 'odors', 'half'):
        df[c] = df[c].astype(str).astype('category')
    df.to_parquet(views_dir() / 'errors.parquet', index=False, compression='zstd')
    rec = dict(part='views', jobs=rows, n=len(rows), n_rows=int(len(df)),
               missing=[r for r in rows if not str(r['status']).startswith(('read', 'saved'))],
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), lock_sha256=lock.get('sha256'),
               step0_identity_passed=s0.get('identity_passed'), **commits)
    _write_json(views_dir() / 'summary.json', rec)
    provenance('views', lock)
    return dict(n=rec['n'], n_rows=rec['n_rows'], missing=rec['missing'], seconds=rec['seconds'])


# ---------------------------------------------------------------------------
# part A's values and steps

def errors_table(drop: Sequence[str] = ()) -> pd.DataFrame:
    """Part A's views (results/.../views/errors.parquet), the settings of `drop` (no class: their identity failed)
    left out."""
    e = pd.read_parquet(views_dir() / 'errors.parquet')
    for c in ('name', 'wiring', 'set', 'odors', 'half'):
        e[c] = e[c].astype(str)
    return e[~e['name'].isin(list(drop))].reset_index(drop=True)


def value_tables(err: pd.DataFrame, wirings: Sequence[str] = T_WIRINGS) -> Dict[Tuple[str, str, str], pd.DataFrame]:
    """(set, odors, view) -> halves x settings: each setting's value (the mean over `wirings` of each wiring's error,
    NaN unless all are read)."""
    x = err[err['wiring'].isin(list(wirings))]
    out = {}
    for view in VIEWS:
        g = x.groupby(['set', 'odors', 'half', 'name'], observed=True, sort=False)[view].agg(['mean', 'count'])
        m = g['mean'].where(g['count'] == len(wirings))
        for (s, o), sub in m.groupby(level=[0, 1], sort=False):
            out[(s, o, view)] = sub.droplevel([0, 1]).unstack('name')
    return out


def values(tabs: Mapping, set_name: str, odors: str, view: str, half: str, names: Sequence[str]) -> pd.Series:
    """One reading's values for `names` against a half ('all', 'as_scored', 'sub:...', 'group:...'), NaN where absent."""
    t = tabs.get((set_name, odors, view))
    if t is None or half not in t.index:
        return pd.Series(np.nan, index=list(names))
    return t.loc[half].reindex(list(names)).astype(float)


def halves_matrix(tabs: Mapping, set_name: str, odors: str, view: str, names: Sequence[str]) -> np.ndarray:
    """Halves x names: the values against every half of every split of the set (`set_halves` order)."""
    return np.vstack([values(tabs, set_name, odors, view, sub_name(h), names).to_numpy() for h in
                      set_halves(set_name)])


def readings_step1() -> List[Tuple[str, str]]:
    """The readings whose consistency step 1 reads: each set on its odors, each set on each pair's shared odors, and
    all 20 under both rules (step 5, beside)."""
    out = [(s, OWN) for s in PRIMARY_SETS]
    out += [(s, f'{a}|{b}') for (a, b) in SHARED_ODORS for s in (a, b)]
    return out + [(ALL20, r) for r in ALL20_RULES]


def consistency_table(tabs: Mapping, readings: Sequence[Tuple[str, str]] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 1: per reading, view, set of settings and split, the consistency (rho over the set's settings between
    their values against half a and against half b, each half read by its own flies); the summary with "decided"
    (E150's: median 0.8 or more, the least 0.5 or more, the least the 5th percentile with more than 35 splits)."""
    rows = []
    for s, o in (readings or readings_step1()):
        for view in VIEWS:
            for i, (a, b) in enumerate(set_splits(s)):
                va = values(tabs, s, o, view, sub_name(a), SETTINGS)
                vb = values(tabs, s, o, view, sub_name(b), SETTINGS)
                for sn, names in SETTING_SETS.items():
                    rows.append(dict(set=s, odors=o, view=view, settings=sn, split=i,
                                     rho=E150._rho(va[list(names)], vb[list(names)])))
    df = pd.DataFrame(rows)
    summ = []
    for (s, o, view, sn), g in df.groupby(['set', 'odors', 'view', 'settings'], sort=False):
        r = g['rho'].to_numpy(dtype=float)
        fin = r[np.isfinite(r)]
        summ.append(dict(set=s, odors=o, view=view, settings=sn, n_splits=int(len(fin)),
                         median=float(np.median(fin)) if len(fin) else np.nan, least=E150.least(r),
                         decided=E150.decided(r)))
    return df, pd.DataFrame(summ)


def draw_pairs(na: int, nb: int) -> List[Tuple[int, int]]:
    """Two readings' joint draws (DRAWS_RULE): every combination of one half of each where there are at most
    MAX_DRAWS, else MAX_DRAWS of them drawn without replacement (numpy default_rng(BOOT_SEED))."""
    if na * nb <= MAX_DRAWS:
        return [(i, j) for i in range(na) for j in range(nb)]
    pick = np.random.default_rng(BOOT_SEED).choice(na * nb, size=MAX_DRAWS, replace=False)
    return [(int(p // nb), int(p % nb)) for p in pick]


def agreement_row(full_a: pd.Series, full_b: pd.Series, da: np.ndarray, db: np.ndarray) -> dict:
    """The agreement of two readings over a set of settings: rho of their values against all their flies, and over
    their joint draws (`draw_pairs` of their halves, each read by its own flies) the median and the shares above and
    below 0, with E150's class."""
    rb = np.asarray([E150._rho(da[i], db[j]) for i, j in draw_pairs(len(da), len(db))], dtype=float)
    fin = rb[np.isfinite(rb)]
    rec = dict(rho=E150._rho(full_a, full_b), n_draws=int(len(rb)),
               median=float(np.median(fin)) if len(fin) else np.nan,
               share_above=float(np.mean(fin > 0)) if len(fin) else np.nan,
               share_below=float(np.mean(fin < 0)) if len(fin) else np.nan,
               n=int((full_a.notna() & full_b.notna()).sum()))
    rec['cls'] = E150.agreement_class(rec)
    return rec


def agreement_pairs() -> List[Tuple[str, Tuple[str, str], Tuple[str, str]]]:
    """Step 2's pairs of readings (kind, (set, odors), (set, odors)): the three sets on their own odors, each pair on
    its shared odors, and all 20 under each rule against each set (step 5, beside)."""
    out = [('own', (a, OWN), (b, OWN)) for a, b in SET_PAIRS]
    out += [('shared', (a, f'{a}|{b}'), (b, f'{a}|{b}')) for a, b in SET_PAIRS]
    return out + [('all20', (ALL20, r), (s, OWN)) for r in ALL20_RULES for s in PRIMARY_SETS]


def agreement_table(tabs: Mapping, wirings_label: str = 'T') -> pd.DataFrame:
    """Step 2: the agreement of each pair of readings (`agreement_pairs`) per view, over the nine and over all 27; for
    pairs with set k, rho with set k as scored beside."""
    rows = []
    for sn in (NINE, 'all'):
        names = list(SETTING_SETS[sn])
        for kind, (sa, oa), (sb, ob) in agreement_pairs():
            for view in VIEWS:
                fa, fb = values(tabs, sa, oa, view, HALF_ALL, names), values(tabs, sb, ob, view, HALF_ALL, names)
                rec = agreement_row(fa, fb, halves_matrix(tabs, sa, oa, view, names),
                                    halves_matrix(tabs, sb, ob, view, names))
                ks = [(x, o) for x, o in ((sa, oa), (sb, ob)) if x == 'k']
                if ks:
                    other = fb if sa == 'k' else fa
                    rec['rho_k_as_scored'] = E150._rho(values(tabs, 'k', ks[0][1], view, HALF_AS_SCORED, names),
                                                       other)
                rows.append(dict(settings=sn, kind=kind, a=f'{sa}/{oa}', b=f'{sb}/{ob}', view=view,
                                 wirings=wirings_label, **rec))
    return pd.DataFrame(rows)


def cmix_values(view: str, reading: str, names: Sequence[str]) -> pd.Series:
    """The control mixtures' values in E150's part A (the mean over T), against all its flies ('all') or a half."""
    return E150.setting_values(e150_errors(), CMIX_KEY, reading, view, names)


def cmix_table(tabs: Mapping) -> pd.DataFrame:
    """Step 5: each set's four views (on its odors) against each of the control mixtures' readings that read the
    calyx in E150, over the nine and all 27; the draws every combination of the set's halves and E150's six halves of
    the mixtures' four flies."""
    e = e150_errors()
    halves = [r for r in dict.fromkeys(e.loc[e['key'] == CMIX_KEY, 'reading']) if str(r).startswith('sub:')]
    rows = []
    for sn in (NINE, 'all'):
        names = list(SETTING_SETS[sn])
        for cv in CMIX_CALYX_VIEWS:
            fc = cmix_values(cv, 'all', names)
            dc = np.vstack([cmix_values(cv, h, names).to_numpy() for h in halves])
            for s in PRIMARY_SETS:
                for view in VIEWS:
                    rec = agreement_row(values(tabs, s, OWN, view, HALF_ALL, names), fc,
                                        halves_matrix(tabs, s, OWN, view, names), dc)
                    rows.append(dict(settings=sn, a=f'{s}/{OWN}', view=view, b=f'cmix/{cv}', n_cmix_halves=len(halves),
                                     **rec))
    return pd.DataFrame(rows)


def set_spread(tabs_all8: Mapping, err: pd.DataFrame, set_name: str, view: str) -> Optional[float]:
    """A ladder's spread (SPREAD_RULE): set k's as scored (E150's `spread_as_scored`); sets i and j the SD (ddof 1)
    over the family's eight wirings of its error by the set's own reading (strength, all); None otherwise."""
    if view not in ('strength', 'all'):
        return None
    if set_name == 'k':
        return E150.spread_as_scored(f'{KEY}|{view}')
    x = err[(err['name'] == 'family') & (err['set'] == set_name) & (err['odors'] == OWN) & (err['half'] == HALF_ALL)]
    x = x[x['wiring'].isin(list(WIRINGS))].drop_duplicates('wiring')
    return float(np.std(x[view].to_numpy(dtype=float), ddof=1)) if len(x) == len(WIRINGS) else None


def ladders_table(tabs: Mapping, err: pd.DataFrame) -> pd.DataFrame:
    """Step 3: each set on its odors, every view, along the additive term (at the family's calyx) and the dose (at
    pn_inhadd 1000): E150's `ladder_class` over the set's halves, each read by its own flies, with the set's spread;
    set k as scored beside (its values against all six as scored)."""
    rows = []
    for lad, steps in LADDERS.items():
        names = [s for s, _ in steps]
        for s, half in [(x, HALF_ALL) for x in PRIMARY_SETS] + [('k', HALF_AS_SCORED)]:
            for view in VIEWS:
                boot = halves_matrix(tabs, s, OWN, view, names)
                full = values(tabs, s, OWN, view, half, names).to_numpy()
                sp = set_spread(tabs, err, s, view)
                c = E150.ladder_class(boot, full, sp)
                rows.append(dict(ladder=lad, set=s, full=half, view=view, n_draws=int(len(boot)),
                                 levels=json.dumps([lv for _, lv in steps]), values=json.dumps([float(x) for x in full]),
                                 **c))
    return pd.DataFrame(rows)


def picks_table(tabs: Mapping) -> pd.DataFrame:
    """Step 4 (a description): over the nine, the setting each set puts lowest on each view (against all its flies,
    its own reading; set k as scored beside), its regret at each other set (E150's: (the pick's value - the nine's
    lowest) / (the family's - the nine's lowest), the other set's own reading, the same view), and its class as
    scored."""
    nine = list(SETTING_SETS[NINE])
    cls = _class_as_scored()
    rows = []
    for s, half in [(x, HALF_ALL) for x in PRIMARY_SETS] + [('k', HALF_AS_SCORED)]:
        for view in VIEWS:
            v = values(tabs, s, OWN, view, half, nine + ['family'])
            if v[nine].isna().all():
                continue
            pick = str(v[nine].idxmin())
            for t in PRIMARY_SETS:
                if t == s:
                    continue
                x = values(tabs, t, OWN, view, HALF_ALL, nine + ['family'])
                lo = float(x[nine].min())
                den = float(x['family'] - lo)
                rows.append(dict(set=s, full=half, view=view, pick=pick, pick_value=float(v[pick]),
                                 family=float(v['family']), at=t, value_at=float(x[pick]), lowest_at=lo,
                                 lowest_setting_at=str(x[nine].idxmin()), family_at=float(x['family']),
                                 regret=float((x[pick] - lo) / den) if den > 0 else np.nan,
                                 class_as_scored=class_as_scored(pick, cls)))
    return pd.DataFrame(rows)


def groups_table(tabs: Mapping, summ: pd.DataFrame) -> pd.DataFrame:
    """Step 5: each set by its two groups of recordings: the rho over a set of settings between the values against
    the tsub03 group and against the others (each read by its own flies, in the set's units), beside the median
    consistency over the set's splits; for set k the split the groups make."""
    rows = []
    for s in PRIMARY_SETS:
        idx = {g: group_indices(s, g) for g in GROUPS}
        sp = [i for i, (a, b) in enumerate(set_splits(s)) if {a, b} == {idx[GROUPS[0]], idx[GROUPS[1]]}]
        for view in VIEWS:
            for sn, names in SETTING_SETS.items():
                va = values(tabs, s, OWN, view, f'{GROUP_PREFIX}{GROUPS[0]}', names)
                vb = values(tabs, s, OWN, view, f'{GROUP_PREFIX}{GROUPS[1]}', names)
                m = summ[(summ['set'] == s) & (summ['odors'] == OWN) & (summ['view'] == view) &
                         (summ['settings'] == sn)]
                rows.append(dict(set=s, view=view, settings=sn, n_tsub03=len(idx['tsub03']),
                                 n_other=len(idx['other']), rho_groups=E150._rho(va, vb),
                                 median_splits=float(m['median'].iloc[0]) if len(m) else np.nan,
                                 group_split=sp[0] if sp else None))
    return pd.DataFrame(rows)


def _cls(agree: pd.DataFrame, a: str, b: str, view: str, kind: str = 'own', settings: str = NINE) -> str:
    x = agree[(agree['settings'] == settings) & (agree['kind'] == kind) & (agree['a'] == a) & (agree['b'] == b) &
              (agree['view'] == view)]
    return str(x['cls'].iloc[0]) if len(x) else 'unrelated'


def part_a_classes(summ: pd.DataFrame, agree: pd.DataFrame, ladders: pd.DataFrame, step0: Optional[Mapping] = None
                   ) -> dict:
    """Part A's classes and outcome letters (the lock's CLASSES, OUTCOMES and JUDGMENTS 6 to 9): "reads the calyx" per
    set and view (and all 20 under each rule); "found again" and "opposed" in sets i and j (the six's strength over the
    nine on the sets' own odors); the first of (a) to (d) (b and c read as excluding a set that opposes, so that d can
    apply; each letter's literal condition beside); (e) sharing found again in both; (f) i and j push the dose up and
    the additive term down on strength; (g) the two rules differ on strength; (j) step 0's identity fails."""
    s9 = summ[(summ['settings'] == NINE)]

    def dec(s, o, v):
        x = s9[(s9['set'] == s) & (s9['odors'] == o) & (s9['view'] == v)]
        return bool(x['decided'].any())

    rc = {s: {v: dec(s, OWN, v) for v in VIEWS} for s in PRIMARY_SETS}
    rc_shared = {f'{s}/{a}|{b}': {v: dec(s, f'{a}|{b}', v) for v in VIEWS} for (a, b) in SHARED_ODORS for s in (a, b)}
    rc20 = {r: {v: dec(ALL20, r, v) for v in VIEWS} for r in ALL20_RULES}
    k = f'k/{OWN}'
    by_view = {v: {s: _cls(agree, k, f'{s}/{OWN}', v) for s in ('i', 'j')} for v in VIEWS}
    shared_view = {v: {s: _cls(agree, f'k/k|{s}', f'{s}/k|{s}', v, 'shared') for s in ('i', 'j')} for v in VIEWS}
    found = {s: by_view['strength'][s] == 'agree' for s in ('i', 'j')}
    opposed = {s: by_view['strength'][s] == 'oppose' for s in ('i', 'j')}
    n_found, opp = sum(found.values()), any(opposed.values())
    literal = dict(a=n_found == 2, b=n_found == 1, c=n_found == 0, d=opp)
    first = 'a' if n_found == 2 else 'd' if opp else 'b' if n_found == 1 else 'c'
    letters = [first]
    e_holds = all(by_view['sharing'][s] == 'agree' for s in ('i', 'j'))
    lad = {(r.ladder, r.set, r.full, r.view): (r.cls, getattr(r, 'direction', None)) for r in ladders.itertuples()}

    def pushes(lad_name, s, d, full=HALF_ALL):
        c = lad.get((lad_name, s, full, 'strength'))
        return bool(c and c[0] == 'pushes' and c[1] == d)

    f_sets = {s: dict(dose_up=pushes('dose', s, 'up'), additive_down=pushes('additive_term', s, 'down'))
              for s in PRIMARY_SETS}
    f_holds = all(f_sets[s]['dose_up'] and f_sets[s]['additive_down'] for s in ('i', 'j'))
    g20 = {r: dict(reads_calyx_strength=rc20[r]['strength'],
                   agreement_with_k_strength=_cls(agree, f'{ALL20}/{r}', k, 'strength', 'all20'))
           for r in ALL20_RULES}
    g_holds = g20[ALL20_RULES[0]] != g20[ALL20_RULES[1]]
    g_other = {v: [rc20[r][v] for r in ALL20_RULES] + [_cls(agree, f'{ALL20}/{r}', k, v, 'all20') for r in ALL20_RULES]
               for v in VIEWS if v != 'strength'}
    j_holds = bool(step0 and (not step0.get('identity_passed', True) or not step0.get('e137_passed', True)))
    for letter, ok in (('e', e_holds), ('f', f_holds), ('g', g_holds), ('j', j_holds)):
        if ok:
            letters.append(letter)
    return dict(reads_calyx=rc, reads_calyx_shared_odors=rc_shared, reads_calyx_all20=rc20,
                agreement_with_k=by_view, agreement_with_k_shared_odors=shared_view, found_again=found,
                opposed=opposed, literal_conditions=literal, first_of_a_to_d=first,
                e=dict(holds=e_holds, by_view={v: by_view[v] for v in VIEWS if v != 'strength'}),
                f=dict(holds=f_holds, sets=f_sets),
                g=dict(holds=g_holds, strength=g20, other_views_rules_and_agreement=g_other),
                j=dict(holds=j_holds, step0_identity_passed=(step0 or {}).get('identity_passed'),
                       e137_passed=(step0 or {}).get('e137_passed'),
                       failed_settings=(step0 or {}).get('identity_failed_settings')),
                outcomes=letters, outcome_text={x: OUTCOMES[x] for x in letters},
                note="part B gives (h), (i) and (j)'s part-B identities; (a) to (d): the first that applies, (b) and (c) "
                     "read as excluding a set that opposes the six (the lock's JUDGMENTS 6)")


def part_part_a() -> dict:
    """Part A's steps 1 to 5 on the saved views (part_a_*.csv; the *_all8 tables on all eight wirings beside) and the
    classes (part_a_classes.json)."""
    lock = require_lock()
    s0 = require_step0()
    t0 = time.time()
    failed = list(s0.get('identity_failed_settings') or [])
    err = errors_table(drop=failed)
    tabs = value_tables(err, T_WIRINGS)
    cons, summ = consistency_table(tabs)
    _write_csv(cons, 'part_a_consistency.csv')
    _write_csv(summ, 'part_a_consistency_summary.csv')
    agree = agreement_table(tabs)
    _write_csv(agree, 'part_a_agreement.csv')
    lad = ladders_table(tabs, err)
    _write_csv(lad, 'part_a_ladders.csv')
    picks = picks_table(tabs)
    _write_csv(picks, 'part_a_picks.csv')
    _write_csv(cmix_table(tabs), 'part_a_cmix.csv')
    _write_csv(groups_table(tabs, summ), 'part_a_groups.csv')
    # beside: all eight wirings (the sets only; all 20's halves are read on T)
    tabs8 = value_tables(err, WIRINGS)
    _, summ8 = consistency_table(tabs8, [(s, OWN) for s in PRIMARY_SETS])
    _write_csv(summ8, 'part_a_consistency_summary_all8.csv')
    a8 = agreement_table(tabs8, 'all8')
    _write_csv(a8[a8['kind'] == 'own'], 'part_a_agreement_all8.csv')
    cl = part_a_classes(summ, agree, lad, s0)
    cl.update(no_class_settings=failed, time=_now(), host=_host(), lock_sha256=lock.get('sha256'),
              seconds=round(time.time() - t0, 1))
    _write_json(results_dir() / 'part_a_classes.json', cl)
    provenance('part_a', lock)
    return cl


def part_score() -> dict:
    """The score: part A's classes (part_a_classes.json, `--part part_a`) and, once part B's reads are in, atlas's
    `experiments/E151_part_b_score.py` `score_part_b(lock)` ((h), (i) and part B's identities for (j), and its
    tables); classes.json with the outcome letters (part A's first letter, then (e) to (j) beside). Where part B's score
    cannot run, why is recorded and part A's classes stand."""
    lock = require_lock()
    p = results_dir() / 'part_a_classes.json'
    if not p.exists():
        raise RuntimeError('part A is not scored yet (--part part_a)')
    pa = json.loads(p.read_text())
    pb, why = None, ''
    if not (H.HERE / PART_B_SCORE_MODULE).exists():
        why = f'{PART_B_SCORE_MODULE} is not in this checkout yet'
    elif not len(reads_table()):
        why = 'no part-B read yet'
    else:
        try:
            from experiments import E151_part_b_score as PB
            pb = PB.score_part_b(require_lock('B'))
        except Exception as e:          # part B's score is atlas's; recorded, part A's classes stand
            why = f'{type(e).__name__}: {e}'
    letters = list(pa.get('outcomes') or [])
    if pb:
        letters += [x for x in (pb.get('outcomes') or []) if x in ('h', 'i', 'j') and x not in letters]
    order = 'abcdefghij'
    letters = letters[:1] + sorted(letters[1:], key=order.index)
    rec = dict(part_a=pa, part_b=pb, part_b_waits=None if pb else why, outcomes=letters,
               outcome_text={x: OUTCOMES[x] for x in letters}, time=_now(), host=_host(),
               lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'classes.json', rec)
    provenance('score', lock)
    return dict(outcomes=letters, part_b=bool(pb), part_b_waits=rec['part_b_waits'])


def run_kind(step: int, setting: str, fly: str, wiring: str) -> str:
    """A part-B run's description for variants.csv."""
    src, var = setting_source(setting)
    what = f"{setting} at pn_inhadd 1000 ({src}'s {var})"
    if fly == IDENTITY_FLY:
        return (f"the identity run (step {step}): {what} on the lab's validation2 input (an input fly with no deviation), "
                f'wiring {wiring}, both response rates re-held')
    return (f"{what} read at fixed parameters on validation2's ORN input fly {fly} (the lab's input plus the fly's "
            f"reproducible deviation, E85's rule; E150's frozen frame), wiring {wiring}, both response rates re-held "
            f"(step {step})")


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in results_dir(), for the model-output archive's params.csv: one row per run the archive holds
    (`arch`, default archive_dir(); <tag>_run.json in step<k>/<setting>/<input>/<wiring>/<fly>/, written there by hal's
    runner from every host that ran it), as E150's `write_variants`: the tag, step, setting, its source, its E136 arm,
    input, fly, wiring, folder (subdir; part, its top folder), reading (identity or read), a description (`run_kind`), the
    model, the coordinates (z_<name>), and from the reads' row of the tag (`reads_table`) both conditions' absolute
    parameters, the hold, the PN terms, the input's hash and the response rates (E150's VARIANT_READ_COLUMNS; the run's
    own record where the row lacks one), and where and when it ran. A run with no row in the reads is refused."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rows, unread = [], []
    for q in sorted(arch.glob('step*/*/*/*/*/*_run.json')):
        d = json.loads(q.read_text())
        tag = d['tag']
        setting, inp, fly, wiring = parse_tag(tag)
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        row = reads.loc[tag]
        sub = q.parent.relative_to(arch).as_posix()
        step = int(row.get('step', d.get('step')))
        src, var = setting_source(setting)
        r = dict(tag=tag, variant=tag, step=step, setting=setting, source=f'{src}:{var}', arm=d.get('arm'), input=inp,
                 panel=inp, fly=fly, wiring=wiring, subdir=sub, part=sub.split('/')[0],
                 reading='identity' if fly == IDENTITY_FLY else 'read', kind=run_kind(step, setting, fly, wiring),
                 model=d.get('model'))
        r.update({f'z_{k}': v for k, v in (d.get('z') or {}).items()})
        for c in E150.VARIANT_READ_COLUMNS:
            v = row.get(c) if c in row.index else None
            if v is None or (isinstance(v, float) and np.isnan(v)):
                v = (d.get('params') or {}).get(c) if c in PARAM_KEYS else (
                    (d.get('params_off') or {}).get(c[len('off_'):]) if c.startswith('off_') else d.get(c))
            r[c] = v
        r.update(host=row.get('host', d.get('host')), lane=row.get('lane', d.get('lane')),
                 time=row.get('time', d.get('time')))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no <tag>_run.json under {arch}/step<k>/<setting>/<input>/<wiring>/<fly>/')
    if df.tag.duplicated().any():
        raise ValueError(f'runs named twice: {sorted(df.loc[df.tag.duplicated(), "tag"])}')
    _write_csv(df, 'variants.csv')
    return df


def part_variants() -> dict:
    """variants.csv for the model-output archive's params.csv (`write_variants`): counts by step and setting."""
    df = write_variants()
    return dict(n=int(len(df)), by_step=df.groupby(df['step'].astype(str)).size().to_dict(),
                by_setting=df.groupby('setting').size().to_dict())


PARTS: Tuple[str, ...] = ('lock', 'step0', 'views', 'part_a', 'score', 'variants')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--jobs', type=int, default=1, help='--part views: processes')
    a = ap.parse_args(argv)
    fn = globals()[f'part_{a.part}']
    print(json.dumps(fn(a.jobs) if a.part == 'views' else fn(), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

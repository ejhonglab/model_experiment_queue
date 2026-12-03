#!/usr/bin/env python3
"""E160, what the model's co-responders are and how far they lie from the flies': the co-response and the number of
odors per KC read at matched response rates at every soma reading, what the model's co-responders are made of, the
calyx's zones in Pratyush's tables, and what a filter by rule could reach (experiment_priorities.md, E160; planned by a
Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37; moved on Tom's request of 2026-12-03 about 11:33,
relayed by hal at 11:35; disco's parts claimed 2026-12-03 12:01: L, F, M, W, O, R, C and the note; atlas's part Z, the
calyx's zones, is experiments/E160_calyx_zones.py).

Nothing is fitted, searched, chosen or gated. Every model value is a saved run read again (E134's step-3 runs through
`kcq.stage_readings`, the settings of E143, E145, E158 and the male calyces of E144), and part W's replays, if any,
reproduce saved megamat runs with the family's committed builder.

The interface (every name below is in this module):
- The statistics: `co_response(resp)` (over a panel's pairs of odors, the summed number of units responding to both
  over the summed number expected if each odor's responders were independent; 1 at chance), `breadth_shares(resp,
  edges)` (E134's breadth bins, with none / one to three / four or more beside), `responses(values, criterion)`.
- The readings: EXPLORING ('megamat/kc_soma', 'apl16/on', 'apl16/off', 'validation2/k'), CONFIRMING ('validation2/i',
  'validation2/j', 'cmix'), BESIDE ('kmix'); `flies_of(reading)` (E134's locked populations), `model_values(run,
  reading)` (the reading of record: one monotone curve on the pooled values, the flies' trial noise and criterion),
  `matched_criterion(model, fly_rate)` (the model's criterion moved until its response rate is the fly's), LADDER.
- The error: `one_fly_error(model_value, fly_values)` (the model minus the flies' mean over one fly's mean distance
  from the other flies).
- The classes of KCs: KC_CLASSES ('kc_type', 'n_claws', 'lead_glomerulus', 'claws_for_half_drive', 'apl_weight',
  'zone'); `kc_classes(run)`; `class_shares(run, resp)`; `variance_explained(feature, n_odors, n_perm)`.
- The zones, for atlas's part Z: ZONES (the lock's definitions: the calyx's frame from the principal axes of its
  PN->KC synapses; core, middle and shell thirds of a radial index; halves along each axis; four sectors about the
  long axis; the male CNS's own calyx modules beside). Part Z writes results/E160_coresponders/zones_<calyx>.parquet
  (one row per KC: kc_id and its zone labels), which part W reads.
- Parts: `part_f()` (the flies alone), `part_m()` (the models against the flies), `part_w()` (what the co-responders
  are made of), `part_o()` (the bound), `part_r()` (rule 2 for the statistic), `part_c()` (the confirming read, after
  the lock's addendum), `score()`.
- `make_lock()`, `require_lock()`, `results_dir()`.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E160_coresponders --part lock    # then commit experiments/E160_lock.json
    ./venv/bin/python -u -m experiments.E160_coresponders --part f|m|w|o|r
    ./venv/bin/python -u -m experiments.E160_coresponders --part addendum   # the claims of M and W, before C
    ./venv/bin/python -u -m experiments.E160_coresponders --part c|score
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E160_coresponders'
SCRIPT = 'experiments/E160_coresponders.py'
ZONES_SCRIPT = 'experiments/E160_calyx_zones.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E160_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37'
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS

EXPLORING: Tuple[str, ...] = ('megamat/kc_soma', 'apl16/on', 'apl16/off', 'validation2/k')
CONFIRMING: Tuple[str, ...] = ('validation2/i', 'validation2/j', 'cmix')
BESIDE: Tuple[str, ...] = ('kmix',)
# the criterion ladder, in noise SDs, beside the criterion of record
LADDER: Dict[str, Tuple[float, ...]] = {'megamat': (2.0, 3.0, 4.0, 8.0), 'validation2': (2.0, 3.0, 4.0, 8.0),
                                         'apl16': (1.0, 3.0, 4.0), 'cmix': (1.0, 3.0, 4.0), 'kmix': (1.0, 3.0, 4.0)}
KC_CLASSES: Tuple[str, ...] = ('kc_type', 'n_claws', 'lead_glomerulus', 'claws_for_half_drive', 'apl_weight', 'zone')
N_SPLITS = 20
N_SPLITS_BESIDE = 200
N_RESAMPLES = 1000
N_PERMUTATIONS = 200
SEED = 0


def results_dir() -> Path:
    """results/E160_coresponders/ in the shared directory (created on first use)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def responses(values: pd.DataFrame, criterion: float) -> pd.DataFrame:
    """Units x odors, True where a unit's value lies above `criterion`."""
    raise NotImplementedError


def co_response(resp: pd.DataFrame) -> float:
    """Over the panel's pairs of odors, the summed number of units responding to both, over the summed number expected
    if each odor's responders were independent (n_units * p_a * p_b per pair). 1 at chance."""
    raise NotImplementedError


def breadth_shares(resp: pd.DataFrame, edges: Sequence[int]) -> pd.Series:
    """The shares of units in E134's breadth bins for the panel, with 'none', 'one_to_three' and 'four_or_more'."""
    raise NotImplementedError


def flies_of(reading: str):
    """A reading's flies (E134's locked populations), each its units x odors in baseline-noise units."""
    raise NotImplementedError


def model_values(run, reading: str) -> pd.DataFrame:
    """A saved run read at a soma reading by the reading of record: KCs x odors through the stage's monotone curve,
    with the flies' trial noise."""
    raise NotImplementedError


def matched_criterion(values: pd.DataFrame, rate: float) -> float:
    """The criterion at which `values` respond at `rate` (the mean over odors of the share of units responding)."""
    raise NotImplementedError


def one_fly_error(model_value: float, fly_values: Sequence[float]) -> float:
    """The model's value minus the flies' mean, over the mean distance of one fly from the other flies' mean."""
    raise NotImplementedError


ZONES: Dict[str, object] = {}       # the lock's zone definitions, filled in `make_lock`


def kc_classes(run) -> pd.DataFrame:
    """Per model KC (index kc_id): its type, claws, lead glomerulus (the claw with the largest drive), the claws that
    carry half of a response's drive, its weight from APL, and its zones (from part Z's tables)."""
    raise NotImplementedError


def variance_explained(feature: pd.Series, n_odors: pd.Series, n_perm: int = N_PERMUTATIONS, seed: int = SEED) -> dict:
    """The share of the variance of a KC's number of odors that a class explains (between-group sum of squares over
    the total), with the 95th percentile over `n_perm` permutations of the class among KCs."""
    raise NotImplementedError


def part_f() -> dict:
    raise NotImplementedError


def part_m() -> dict:
    raise NotImplementedError


def part_w() -> dict:
    raise NotImplementedError


def part_o() -> dict:
    raise NotImplementedError


def part_r() -> dict:
    raise NotImplementedError


def part_c() -> dict:
    raise NotImplementedError


def make_lock() -> dict:
    raise NotImplementedError


def require_lock() -> dict:
    raise NotImplementedError


def score() -> dict:
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'f', 'm', 'w', 'o', 'r', 'addendum', 'c', 'score'))
    args = ap.parse_args(argv)
    raise NotImplementedError(args.part)


if __name__ == '__main__':
    main()

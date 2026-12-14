#!/usr/bin/env python3
"""E184, a confirming fit of the per-glomerulus gains to and from APL on megamat's stages: a sensitivity map and ridge
solutions at the sites the screen (E183) names, under strength alone and with the co-response as a constraint, with
controls fitted to odor-permuted flies (a fit; no olfsysm change).

The entry: notes/new_directions_2026-12-14.md in the shared directory, entry 2 (E184), with the Addendum's section C
(the title, design item 0, the launch rule; the free gains; "Requires") and the Second addendum's section C (E's
indicator as a fourth scalar of the structured solution; the sparse solution beside E's eight; a set's move counts
as a site's only where the set is specific and the panel clean for it, or where C or R moves as well). Planned by a
Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 11:28; code by atlas's Opus code subagent.

STUB (interface first): signatures and docstrings; bodies raise NotImplementedError until implemented.

The map is E183's runner (experiments/E183_glomerulus_apl_screen.py) reading one-glomerulus profile files that this
module writes; this module simulates nothing itself. Its parts:
- lock (no read): experiments/E184_lock.json and results/E184_glomerulus_apl_fit/lock.json, byte-identical, written
  and committed before any read: the free glomeruli per site (36 with 20 or more claws and ORN data, ±ln 4), the map's
  doses and wirings, the solutions, the controls, the budgets, E's eight and OPEN_POINTS;
- launch: design item 0 applied to E183's wave-1 score ('move' at up to two sites, or 'null' at one), launch.json;
- map (`--stage x2`, then `--stage half` once the x2 reads are in): one-glomerulus profile files at x2 (and x1/2 for a
  site's eight largest) and the read list E183's runner reads by claims;
- solve (no simulation): from the map's saved reads, the linear sensitivity of the loss (and of each stage and the
  co-response) to each log-gain; the four solutions (the ridge over the 36 with its strength by leave-one-odor-out; four
  scalars on the fixed profiles C, R, the drive and E's indicator; a sparse one of at most eight glomeruli; the ridge's
  constrained twin); the controls (two solutions to odor-permuted flies, the ridge's profile with glomerulus labels
  permuted in two draws, four odor folds); the null round's stop (the ridge's predicted fall on odors left out under
  0.010: nothing is simulated);
- points: each solution's profile at 0.5, 1, 1.5 and 2 times, and the controls', as profile files and read list rows
  for E183's runner on S; then the point of record on T and the panels;
- score (no simulation): E184's classes and outcomes from the reads.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E184_glomerulus_apl_fit --part lock
    ./venv/bin/python -u -m experiments.E184_glomerulus_apl_fit --part solve --site <site>
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E184_glomerulus_apl_fit'
SCRIPT = 'experiments/E184_glomerulus_apl_fit.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E184_lock.json'

# E14's eight (E75's E15_EIGHT): the Second addendum's set E
E_EIGHT: Tuple[str, ...] = ('DM2', 'VM2', 'DM1', 'DM6', 'VM7d', 'DM4', 'VM3', 'VA2')
MAP_WIRINGS: Tuple[str, ...] = ('real', 'M1')
MAP_DOSE = 2.0
NEG_DOSE = 0.5
N_NEG = 8
MIN_CLAWS = 20
S_MAX = float(np.log(4.0))
MULTIPLES: Tuple[float, ...] = (0.5, 1.0, 1.5, 2.0)
BAR = 0.020
NULL_STOP = 0.010
MAX_SITES = 2
SPARSE_MAX = 8
N_FOLDS = 4


def free_glomeruli(wiring: str = 'real') -> List[str]:
    """The free gains' glomeruli: those with MIN_CLAWS or more claws on the hemibrain wiring and ORN data in the lab's
    input (36), sorted."""
    raise NotImplementedError


def entries_of(runs: Mapping[str, object], half: str = 'fit') -> pd.DataFrame:
    """The loss's entries of a set of megamat runs (one per wiring): per (stage, part, entry) each wiring's view
    value as E136's StageLoss reads it against `half`'s references, with the reference mean and the entry's weight
    (so that the root of the weighted sum of squares over the entries of the wirings' mean views is E136's stage
    error)."""
    raise NotImplementedError


def build_map(site: str) -> dict:
    """A site's linear map from its saved reads: the entries' Jacobian per unit log-gain (entries x glomeruli, the mean
    over MAP_WIRINGS), the co-response's gradient, the base's residuals on S's mean views against half a."""
    raise NotImplementedError


def solve(site: str) -> dict:
    """The four solutions and the controls of a site from its map (no simulation); solutions.json, solutions.csv."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=['lock', 'launch', 'map', 'solve', 'points', 'score'])
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()

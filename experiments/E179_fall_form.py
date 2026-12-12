#!/usr/bin/env python3
"""E179, the form of the flies' fall over the pulse: whether the boutons' and the claws' responses fall by a common
factor, most where they are strongest or most where they are weakest, in the flies and in the models read at the flies'
pulse (experiment_priorities.md, E179; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-12
03:48; moved by hal 2026-12-12 04:11 on Tom's words of 2026-12-10 11:20; claimed by atlas 2026-12-12 04:12; code by
atlas's Opus code subagent). No simulation, no fit and no search: Remy's per-ROI recordings and the queue's saved runs.

STUB (interface first): signatures and docstrings; bodies raise NotImplementedError until the script lands.

Definitions (the lock, experiments/E179_lock.json, committed before any statistic of the flies is read):
- a pair: a region and an odor, at the PN boutons (5 flies) or the KC claws (4 flies);
- its strength: its early response (0.5 to 1 s) in baseline-noise units on one repeat; its fall is read on the mean of
  the other two repeats, early and late (2 to 3 s), and each repeat serves once as the strength repeat;
- the thirds: among the pairs above 2 SDs on the strength repeat, thirds of strength within each fly;
- a third's fall: late over early of its pairs' mean response;
- the form index: the top third's fall over the bottom third's (1 for a scaling, under 1 where the strongest fall
  most, over 1 where the weakest do);
- the models: E175's nine arms at the flies' pulse, through the stage's reading, three draws of the measurement noise
  as the repeats; E176's and E177's arms as their reads come in.

Parts (CLI `--part`): lock; identities (design item 1); rulings (`--record <json>`); flies, models, planted, decay,
score (each refuses until a committed experiments/E179_rulings.json rules on every open point of the lock).
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E179_fall_form'
SCRIPT = 'experiments/E179_fall_form.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E179_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E179_rulings.json'
CANONICAL_NAME = "the form of the flies' fall over the pulse"

STAGES: Tuple[str, ...] = ('pn_bouton', 'kc_claw')
EARLY, LATE, RECORD = 'early', 'late', 'record'
CRITERION = 2.0
N_REPEATS = 3
SCALING_BOUNDS: Tuple[float, float] = (0.8, 1.25)
MIN_WIRINGS = 6


# ---------------------------------------------------------------------------
# the definitions (pure functions, tested on planted values)

def fold_pairs(early: np.ndarray, late: np.ndarray, criterion: float = CRITERION) -> pd.DataFrame:
    """One fly's pairs fold by fold: for each repeat r as the strength repeat, the pairs (unit, odor) whose early
    response on r is above `criterion`, with their strength and their early and late responses read as the means over
    the other repeats. `early`, `late`: repeats x units x odors. Rows: fold, unit, odor, strength, early, late."""
    raise NotImplementedError


def assign_thirds(pairs: pd.DataFrame) -> pd.Series:
    """The third (0 bottom, 1 middle, 2 top) of each pair within its fold, by rank of strength."""
    raise NotImplementedError


def fly_thirds(pairs: pd.DataFrame) -> pd.DataFrame:
    """Per third, the fly's mean early and mean late response over its (fold, pair) entries and their number."""
    raise NotImplementedError


def thirds_fall(per_fly: Mapping[str, pd.DataFrame], flies: Optional[Sequence[str]] = None) -> Dict[int, float]:
    """Each third's fall over a set of flies (with repeats, for resampling): the mean over flies of the late means over
    the mean over flies of the early means."""
    raise NotImplementedError


def form_index(falls: Mapping[int, float]) -> float:
    """The top third's fall over the bottom third's."""
    raise NotImplementedError


def resampled_index(per_fly: Mapping[str, pd.DataFrame], flies: Sequence[str], draws: np.ndarray,
                    ci: float = 0.9) -> dict:
    """The index over resampled flies (`draws`: n_draws x n_flies indices into `flies`): its interval."""
    raise NotImplementedError


def form_class(lo: float, hi: float, halves: Sequence[float], bounds: Tuple[float, float] = SCALING_BOUNDS) -> dict:
    """The stage's class from the index's interval and its value on each half of the flies: 'a scaling', 'a
    compression', 'a subtraction' or 'not told apart' (the first that applies), with every class that holds."""
    raise NotImplementedError


def has_flies_form(indices: Mapping[str, float], lo: float, hi: float, min_wirings: int = MIN_WIRINGS) -> dict:
    """"An arm has the flies' form": its index inside the flies' interval at the stage on `min_wirings` wirings."""
    raise NotImplementedError


def outcome(identities_exact: bool, classes: Mapping[str, Mapping], planted_named: Optional[bool]) -> dict:
    """The letter: (z) an identity fails; else the boutons' class gives (a) to (d); (e) and (f) beside."""
    raise NotImplementedError


def plant(early_truth: np.ndarray, form: str, size: float) -> np.ndarray:
    """The planted late truth of a form ('scaling', 'compression', 'subtraction') at its size."""
    raise NotImplementedError


def saturate(x: np.ndarray, K: float) -> np.ndarray:
    """The saturating curve x / (1 + |x| / K)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the data

def fly_windows(stage: str) -> Dict[str, Dict[str, np.ndarray]]:
    """Per fly of a stage, its early and late responses (repeats x units x odors, baseline-noise units) from the
    per-ROI table (data/remy_per_roi/), the excluded bouton fly left out."""
    raise NotImplementedError


def model_windows(tag: str, stage: str, wiring_index: int, flies) -> dict:
    """One saved read at the flies' pulse at one stage, read as E175's `model_fall` reads its fall, with the three noise
    trials of the early and late windows (repeats x regions x odors)."""
    raise NotImplementedError


def external_arm_reads(experiment: str) -> pd.DataFrame:
    """Hook for E176's and E177's arms: their megamat reads at the flies' pulse, once their reads come in."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the parts

def make_lock(log=print) -> dict:
    """experiments/E179_lock.json and results/E179_fall_form/lock.json, the same bytes, before any statistic."""
    raise NotImplementedError


def part_identities(log=print) -> dict:
    """Design item 1: E173's responders late over early and E175's rows of the fall, by code state."""
    raise NotImplementedError


def require_rulings(lock: Mapping) -> dict:
    """The committed rulings record on every open point of the lock; PermissionError before."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True)
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()

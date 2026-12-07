#!/usr/bin/env python3
"""E170, the calyx's gains fitted in combination, with megamat's co-response held inside the flies' range and the same
fit under strength alone beside (experiment_priorities.md, E170; option B of notes/fitted_combination_proposal_2026-12-07.md,
planned by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 about 10:10; moved by atlas on Tom's words of
2026-12-07 11:03 and 11:09).

STUB (interface first): the parts' signatures and docstrings; the bodies are written next.

The model is E136's family on S with the antennal lobe's additive term fixed at 1000 (E139's step-3 arm at that rung,
`fit_arm_def(1000)`), and five free factors (`COORDS`): APL->bouton and KC-KC (E136's shared log factors on each
wiring's own scales), the power of a KC's drive on its threshold (E161's D arms, the drive at the fit's own antennal
lobe with megamat's stimuli left out, E164's form), the per-claw threshold (E136's A3, E163's C arms) and the exponent of
APL's breadth weighting (E161's K0 at 0; the family's 2). The somatic threshold and the APL->KC scale with its two tied
scales are held at every evaluation by E136's hold of megamat's two response rates.

Three fits (`FITS`), one lane each:
- 'con', the constrained fit: E136's loss (the megamat stage error on strength by odor, S's mean views, against half a)
  plus the excess of the co-response at megamat's somata at matched response rates over the ceiling, as a wall: the
  fitted point only among evaluations with no excess;
- 'twin', the same five factors under E136's loss alone;
- 'perm', the control: the twin's form and loss against half a's flies with odor labels permuted (E136's 20).

The parts (CLI `--part`): lock, identity, step0, fit, determined, rescore, archive, read, score, variants.
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E170_calyx_gains_fit'
SCRIPT = 'experiments/E170_calyx_gains_fit.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E170_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 about 10:10 (addendum 11:05, 11:20)'
MEASURE = 'strength'
RUNG = 1000.0

# the fits: name -> (E136-style arm name, constrained, control)
FITS: Dict[str, Tuple[str, bool, bool]] = {
    'con': ('E170con', True, False),
    'twin': ('E170twin', False, False),
    'perm': ('E170perm', False, True),
}
# the searched coordinates (0 is the start, the family's value): ln factors for aplpn and kckc, the power p itself, the
# per-claw threshold in units of E136's CLAW_THR_UNIT (50 Hz), the breadth exponent minus the family's 2
COORDS: Tuple[str, ...] = ('aplpn', 'kckc', 'power', 'claw_thr', 'bexp')
FAMILY_EXP = 2.0
BOUNDS: Dict[str, Tuple[float, float]] = {
    'aplpn': (float(np.log(1.0 / 30.0)), float(np.log(1.07))),
    'kckc': (float(np.log(0.1)), float(np.log(5.83))),
    'power': (0.0, 1.0),
    'claw_thr': (0.0, 1.0),
    'bexp': (-FAMILY_EXP, 3.0 - FAMILY_EXP),
}
# the first steps: E139's settings B and K at 1000, then power 0.5, 40 Hz and exponent 1
FIRST_STEP: Dict[str, float] = {'aplpn': float(np.log(0.155)), 'kckc': float(np.log(3.24)), 'power': 0.5,
                                'claw_thr': 40.0 / 50.0, 'bexp': 1.0 - FAMILY_EXP}
MAXFEV = 170


# ---------------------------------------------------------------------------
# pure pieces (no simulation; the tests plant values)

def matched_coresponse(values: pd.DataFrame, fly_rates: Mapping[str, float]) -> Dict[str, dict]:
    """The model's co-response at each fly's response rate (E160's `matched_criterion`, `co_response`): per fly, the
    matched criterion, the rate attained and the model's co-response."""
    raise NotImplementedError


def ceiling_of(fly_co: Mapping[str, float], half: Sequence[str]) -> dict:
    """The ceiling of one half: the half's flies' mean co-response plus the most atypical fly's distance among all the
    flies (in one-fly units of all the flies, E160's `one_fly_unit` and `_loo_diffs`), with the unit, the atypical
    distance and the bare range beside."""
    raise NotImplementedError


def excess_of(reading: float, ceiling: float, unit: float) -> float:
    """The constraint's excess: (reading - ceiling) / unit where positive, else 0."""
    raise NotImplementedError


def constrained_loss(strength_loss: float, excess: float) -> float:
    """The constrained loss: the twin's loss plus the excess (a wall: it steers only while outside)."""
    raise NotImplementedError


def fitted_point(hist: pd.DataFrame, constrained: bool) -> Optional[dict]:
    """A fit's best evaluation: the twin's (and the control's) the lowest loss; the constrained fit's the lowest
    strength loss among the evaluations with no excess (None where none meets the ceiling)."""
    raise NotImplementedError


def liveness_line(fit: str, i: int, seconds: float, holds_met: int, n_holds: int, rss_gb: float) -> str:
    """One evaluation's liveness line: the count, the seconds, the holds met and the memory; no value."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the model

def arm_def(name: str):
    """A fit's arm as an E136 `Arm`: E139's step-3 arm at RUNG with COORDS searched."""
    raise NotImplementedError


def drive_at_rung(wiring: str) -> pd.Series:
    """A KC's drive (E161's `kc_drive`) at the fit's own antennal lobe (RUNG), megamat's stimuli left out (E164's
    form)."""
    raise NotImplementedError


def kc_factors(wiring: str, power: float, bexp: float) -> dict:
    """The per-KC threshold factor (drive / mean) ** power and the APL->KC weights at exponent FAMILY_EXP + bexp on the
    family's breadth taken again under that factor (E161's `prepass_breadth`; the family's own at power 0)."""
    raise NotImplementedError


class FitModel:
    """E136's ArmModel with the power and the exponent set at every evaluation (the weights in place, the threshold
    factor on the simulator), before the hold."""

    def __init__(self, fit: str, wirings: Optional[Sequence[str]] = None):
        raise NotImplementedError

    def run(self, z: Mapping[str, float], tag_prefix: str = '') -> Dict[str, object]:
        raise NotImplementedError


# ---------------------------------------------------------------------------
# the loss

class ConstraintReading:
    """The constraint's reading on a set of S runs: per wiring, E160's megamat soma reading of record, the model's
    co-response at each half-a fly's response rate, their mean; the mean over S; the excess over the ceiling; the
    reading at the criterion of record beside."""

    def __init__(self, half: str = 'fit'):
        raise NotImplementedError

    def __call__(self, runs: Mapping[str, object]) -> Dict[str, float]:
        raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock and the parts

def lock_contents() -> dict:
    """The definitions, the ceilings of both halves, the first steps, the budgets, the saved runs with digests and the
    open points."""
    raise NotImplementedError


def write_lock() -> dict:
    """experiments/E170_lock.json and results/.../lock.json with the same bytes."""
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    """The committed lock (PermissionError before)."""
    raise NotImplementedError


def part_identity(log=print) -> dict:
    """The identities: the start through the fit's path against E139's saved megamat reads on S; the builder against
    E164's power-0.5, E163's 40 Hz and E161's exponent-0 runs; the constraint's reading against E160's matched
    values."""
    raise NotImplementedError


def part_step0(log=print) -> dict:
    """Step 0's tables (no simulation): both losses on the saved runs against both halves, on S and on T."""
    raise NotImplementedError


def part_fit(fit: str, lane: str) -> dict:
    """One fit, resumable from its history, liveness lines only in the log."""
    raise NotImplementedError


def part_determined(fit: str) -> dict:
    """The single-factor returns of a fitted point."""
    raise NotImplementedError


def part_rescore(fit: str) -> pd.DataFrame:
    """Every evaluation scored against both halves on strength, the constraint's two readings and every view."""
    raise NotImplementedError


def part_archive(fit: str, evals: Optional[Sequence[int]] = None) -> List[int]:
    """The handover: this host's evaluations copied to the model-output archive."""
    raise NotImplementedError


def part_read(lane: str, reverse: bool = False, reclaim: bool = False) -> None:
    """The 68 reads."""
    raise NotImplementedError


def part_score() -> dict:
    """The classes, the price and the outcome letter."""
    raise NotImplementedError


def write_variants() -> pd.DataFrame:
    """variants.csv for the model-output archive's params.csv."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'step0', 'fit', 'determined', 'rescore',
                                                      'archive', 'read', 'score', 'variants'))
    ap.add_argument('--fit', choices=tuple(FITS))
    ap.add_argument('--lane', default='1')
    a = ap.parse_args(argv)
    raise NotImplementedError(f'--part {a.part}: not written yet (stub)')


if __name__ == '__main__':
    main()

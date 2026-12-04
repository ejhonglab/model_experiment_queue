#!/usr/bin/env python3
"""E164, whether the model's co-responders are the KCs that APL's counted claw synapses leave under-inhibited: APL's
weights evened among KCs and over a KC's claws in the best family, as rearrangements of the counted synapses and as all
of APL's counted synapses on a KC, with the two leads of the KC-specific gains checked (experiment_priorities.md, E164;
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-04 08:55). Fixed scales with both response
rates held again; no fit, no search, no gate adopted, no setting chosen.

STUB (interface first): the signatures and docstrings of the parts; bodies raise NotImplementedError until implemented.

"The family", the classes as scored, the bar and the wirings S = real, P1, P2, M1 and T = P3, P4, M2, M3 as in E136 and
E139; the readings as in E134; the hold, a read's start and targets, the failed-hold rule, the co-response's reading
and the letter's rule are E161's as ruled (notes/E161_rulings.md); a variant outside a realism band keeps no class (as
E163).

The counts (Pratyush's hemibrain as the model's loader reads them, pyolfsysm's `connectome_APL_KC_synapse_counts`, E96
and E99's `count_tables`): for KC k with n_k claws, c_kj APL's counted synapses on its claw j (the counts' kept) and c_k
their sum, a_k its calyx synapses on no claw (no_claw), p_k the peduncle's (peduncle). A claw-count group is E99's
(`claw_groups`: the KCs with the same number of claws, a group under 20 KCs pooled with the next lower count); m_G the
group's mean count per claw (the sum of c_k over G over the sum of n_k).

The arms (ARMS): a shape per claw, scaled to a mean of 1 over the claws, in place of the counted APL->KC weights, then
the family's breadth factor at its exponent of 2; the KC->APL weights the family's except in R3:
- Q1, the placement evened: c_k / n_k on each claw; Q2, the amounts evened: c_kj * m_G / (c_k / n_k) (each KC's amount
  its group's mean, placed as its counted synapses lie; a KC with none m_G on each claw); Q3, both: m_G on each claw;
- X1: (c_k + a_k) / n_k on each claw; X2: (c_k + a_k + p_k) / n_k (E99's T2 and T1);
- R3: the KC->APL weights in Q3's form from their own counts, the APL->KC weights the family's;
- QP1, QP2 (controls): each KC's counted claw weights exchanged, as a whole, with those of a KC of the same type and
  claw number (two draws);
- D1L (part L): E161's D1 (each KC's threshold times (drive / mean drive) ** 0.5, the breadth taken again under it),
  the drive without the read panel's odors, as E161's DL;
- F (part I): the family through the arms' path (the counted shape).

Parts (CLI `--part`):
- lock: experiments/E164_lock.json and results/.../lock.json, byte-identical, with OPEN_POINTS (commit it before any
  read);
- a (part A, no simulation): the shapes, the shares of responses and co-responses by fifth of the counted amount for
  the claw number, the most strongly driven claw's count; the predictions (experiments/E164_predictions.json, committed
  before any read);
- identity (part I): the family through the arms' path against its saved runs, and Q1 x Q2 / Q3 = the counted weights;
- read (parts E, L, S): `--arms ... --wirings T|S|all [--reverse]`;
- score (part S): E161's score with this experiment's classes; part V (atlas, experiments/E164_part_v.py) where it
  exists, else 'waiting on part V';
- variants (no simulation): variants.csv for the archive's params.csv.

Usage (from the repository root):
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E164_apl_evenness_stages --part read --lane <host> --arms E --wirings T [--reverse]
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E164_apl_evenness_stages'
SCRIPT = 'experiments/E164_apl_evenness_stages.py'
LOCK_COPY = H.HERE / 'experiments' / 'E164_lock.json'
LOCK_NAME = 'lock.json'
PREDICTIONS_COPY = H.HERE / 'experiments' / 'E164_predictions.json'
PREDICTIONS_NAME = 'predictions.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-04 08:55'
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
FAMILY_EXP = 2.0
QP_SEED = 164
QP_DRAWS: Dict[str, int] = {'QP1': 1, 'QP2': 2}
PART_ARMS: Dict[str, Tuple[str, ...]] = {
    'I': ('F',),
    'E': ('Q1', 'Q2', 'Q3', 'X1', 'X2', 'R3', 'QP1', 'QP2'),
    'L': ('D1L',),
}


@dataclass(frozen=True)
class ArmSpec:
    """One arm.

    Attributes:
        name: the arm's name.
        part: the part that reads it ('I' for F, 'E', 'L').
        aplkc: the shape behind its APL->KC weights: 'counted' (the family's), 'Q1', 'Q2', 'Q3', 'X1', 'X2' or 'QP'.
        kcapl: the shape behind its KC->APL weights: 'family' or 'Q3' (R3, from the KC->APL counts).
        thr_power: D1L's threshold factor's power on the drive (0: none).
        description: in plain words.
    """
    name: str
    part: str
    aplkc: str = 'counted'
    kcapl: str = 'family'
    thr_power: float = 0.0
    description: str = ''


ARMS: Dict[str, ArmSpec] = {a.name: a for a in (
    ArmSpec('F', 'I', description="the family through the arms' path"),
    ArmSpec('Q1', 'E', 'Q1', description='the placement evened: c_k / n_k on each claw'),
    ArmSpec('Q2', 'E', 'Q2', description="the amounts evened: each KC's amount its group's mean, placed as counted"),
    ArmSpec('Q3', 'E', 'Q3', description="both evened: the group's mean count per claw on each claw"),
    ArmSpec('X1', 'E', 'X1', description="all counted synapses of the calyx: (c_k + a_k) / n_k on each claw"),
    ArmSpec('X2', 'E', 'X2', description="with the peduncle's: (c_k + a_k + p_k) / n_k on each claw"),
    ArmSpec('R3', 'E', 'counted', 'Q3', description="the KC->APL weights in Q3's form from their own counts"),
    ArmSpec('QP1', 'E', 'QP', description='counted claw weights exchanged within type and claw number, draw 1'),
    ArmSpec('QP2', 'E', 'QP', description='counted claw weights exchanged within type and claw number, draw 2'),
    ArmSpec('D1L', 'L', thr_power=0.5,
            description="E161's D1 with the drive leaving the read panel's odors out"),
)}

OPEN_POINTS: Tuple[str, ...] = ()


def out_dir() -> Path:
    """<shared>/results/E164_apl_evenness_stages/ (created)."""
    raise NotImplementedError


def count_tables(wiring: str, direction: str = 'APL>KC') -> Tuple[pd.DataFrame, pd.DataFrame]:
    """(per KC, per claw) of a wiring's counts in one direction ('APL>KC' or 'KC>APL'), the claws in the model's
    order: per KC kc_id, kc_type, n_claws, kept (c_k), no_claw (a_k), peduncle (p_k), group (E99's claw-count group);
    per claw kc_id, claw_id, kept (c_kj)."""
    raise NotImplementedError


def evened_shape(name: str, kc: pd.DataFrame, claws: pd.DataFrame) -> np.ndarray:
    """The per-claw shape (the claws' order, mean 1 over the claws) of `name`: 'counted', 'Q1', 'Q2', 'Q3', 'X1', 'X2'."""
    raise NotImplementedError


def exchanged_shape(kc: pd.DataFrame, claws: pd.DataFrame, seed) -> np.ndarray:
    """QP: each KC's counted claw weights (the claws' order within the KC) exchanged as a whole with those of a KC of
    the same type and claw number, by a permutation within each (type, claw number) group (numpy's default_rng(seed));
    mean 1 over the claws."""
    raise NotImplementedError


def arm_weights(arm: str, wiring: str) -> Tuple[pd.Series, pd.Series]:
    """An arm's unscaled per-claw APL->KC and KC->APL weights before the breadth factor's place: the shape times the
    counted weights' mean (so that the family's scales apply), then the family's breadth factor at exponent 2 on
    APL->KC; KC->APL the family's, or R3's."""
    raise NotImplementedError


def build_arm(arm: str, wiring: str, panel: str, params: Mapping[str, float]):
    """An arm's model on a wiring and a panel's input at `params` (E134's `build_family`), its unscaled weights set in
    place (as E161's `build_arm`), D1L's threshold factor through `kc_thr_factor`. Returns (Built, factors)."""
    raise NotImplementedError


def run_read(arm: str, wiring: str, panel: str, label: str = 'E164') -> dict:
    """One read without claiming or saving, as E161's `run_read`: the arm built from the family's saved run on the
    panel (E161's `start_point`), both rates held at that run's own counts (E161's `hold_arm`), both conditions run
    with every stage saved."""
    raise NotImplementedError


def read(arm: str, wiring: str, panel: str, lane: str, reclaim: bool = False, done: Optional[set] = None
         ) -> Optional[dict]:
    """One read claimed by file under results/.../claims/<tag>/, saved and recorded as E161's `read`."""
    raise NotImplementedError


def part_read(lane: str, arms: Sequence[str], wirings: Sequence[str], reverse: bool = False,
              reclaim: bool = False) -> None:
    """A lane of reads; a wiring's reads wait for its exact identity (part I) and for the committed predictions."""
    raise NotImplementedError


def part_a(wirings: Optional[Sequence[str]] = None) -> dict:
    """Part A, no simulation: the arms' shapes, the shares of responses and co-responses by fifth of the counted amount
    for the claw number, the most strongly driven claw's count; the predictions written to
    experiments/E164_predictions.json and results/.../predictions.json (commit before any read)."""
    raise NotImplementedError


def part_identity(wiring: str = 'real', panels: Sequence[str] = PANELS) -> dict:
    """Part I: the family through the arms' path against its saved runs (0 differing counts, both holds at factor 1)
    and Q1 x Q2 / Q3 = the counted weights claw by claw; results/.../identity_<wiring>.json."""
    raise NotImplementedError


def write_lock() -> dict:
    """The definitions, written to experiments/E164_lock.json and results/.../lock.json with the same bytes."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (as E163's `require_lock`)."""
    raise NotImplementedError


def part_v_status() -> dict:
    """Part V's record from atlas's experiments/E164_part_v.py where it exists, else {'status': 'waiting on part V'}."""
    raise NotImplementedError


def part_score(arms: Optional[Sequence[str]] = None) -> dict:
    """Part S's score: E161's with this experiment's classes."""
    raise NotImplementedError


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv, one row per archived read, for the archive's params.csv."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'a', 'identity', 'read', 'score', 'variants'))
    ap.parse_args(argv)
    raise NotImplementedError('E164 is a stub')


if __name__ == '__main__':
    main()

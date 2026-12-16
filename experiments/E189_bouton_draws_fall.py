#!/usr/bin/env python3
"""E189, the permuted draws' fall at APL->bouton read on the other flies, wirings and panels (experiment_priorities.md
E189, planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-15 18:49; moved in by viki 2026-12-15
19:09 under the idle-host rule, placed first). The two draws of the permuted control drawn again (E188's P1 and P2) that
lowered megamat's stage error at APL->bouton, three more draws and the five reverses, the same two draws held at the
boutons, the counted APL->bouton weights evened, sharpened and dealt again, and two directed profiles. Reads at fixed
values named beforehand; no fit, no search, no input factor, no olfsysm change. Only Pratyush's hemibrain.

STUB (interface first): the signatures and docstrings; the bodies follow.

Parts (CLI `--part`): step0 (no simulation); lock; identity (part I); read --lane <host>-<n> [--step 1|1b|2]
[--reverse] [--max-rss-gb G]; score; list; variants.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E189_bouton_draws_fall'
SCRIPT = 'experiments/E189_bouton_draws_fall.py'
LOCK_COPY = H.HERE / 'experiments' / 'E189_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-15 18:49'
CANONICAL_NAME = "the permuted draws' fall at APL->bouton read on the other flies, wirings and panels"
PANEL = 'megamat'
BASE = 'F'
FITTED_BASE = 'A1'
SITE = 'aplbouton'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0
DRAWS: Tuple[str, ...] = ('P1', 'P2', 'P3', 'P4', 'P5')
K_SEEDS: Dict[str, int] = {'K1': 2026121601, 'K2': 2026121602}
COUNTED: Tuple[str, ...] = ('Ev', 'Sh', 'K1', 'K2')
HOLDS: Tuple[str, ...] = ('family', 'bouton')


@dataclass(frozen=True)
class Arm:
    """One arm of E189 (or an arm of record read before, scored here).

    Attributes:
        name: '<prefix>-<profile>[r]-<site>-<dose>'; the prefix is the base and the hold: 'F' (the family, E139's
            hold), 'Fb' (the family, held at the boutons), 'A1' / 'A1b' (the fitted model, step 2).
        base: 'F' or 'A1'.
        hold: 'family' (E139's hold of record) or 'bouton' (one factor on APL->bouton alone).
        profile: 'C', 'D', a draw 'P1'..'P5', 'Ev', 'Sh', 'K1', 'K2', or an arm of record's profile.
        site: an E183 SITES key ('aplbouton' for every arm read here).
        dose: an E183 DOSES key ('d1', 'd2', 'raw', 'x2', 'x4').
        sign: +1, or -1 for the profile reversed.
        step: '1', '2' (the fitted model's twins) or 'record'.
        wirings: the wirings of its own reads in its step ('S' or 'T'; '' for an arm of record).
        role: 'draw', 'reverse', 'held', 'directed', 'counted', 'dose2', 'fitted twin', 'record' or 'random of record'.
        source: where its megamat reads on T are ('E189', 'E188', 'E183', 'E187' or 'E184').
        description: in plain words.
    """
    name: str
    base: str
    hold: str
    profile: str
    site: str
    dose: str
    sign: int
    step: str
    wirings: str
    role: str
    source: str = 'E189'
    description: str = ''


ARMS: Dict[str, Arm] = {}
STEP1: Tuple[str, ...] = ()


def planned_reads(step: str = '1', arms: Optional[Sequence[str]] = None,
                  gates: Optional[Mapping] = None) -> List[Tuple[str, str, str]]:
    """(arm, panel, wiring) of a step's reads in a forward lane's order: step 1's 80 in the entry's order; steps 1b and
    2 as gates.json lists them."""
    raise NotImplementedError


# the profiles (pure where they take their inputs)

def counted_means(w_aplpn: pd.Series, driven: Sequence[str]) -> pd.Series:
    """The mean counted APL->bouton weight per bouton of each driven glomerulus (the family's unscaled wAPLPN)."""
    raise NotImplementedError


def evened_profile(means: pd.Series) -> pd.Series:
    """Ev: each glomerulus's score -ln(its mean), so that the means are equal after the factor; 0 where the mean is 0
    (DC4)."""
    raise NotImplementedError


def sharpened_profile(means: pd.Series) -> pd.Series:
    """Sh: each glomerulus's score ln(its mean), so that the counted profile is squared; 0 where the mean is 0."""
    raise NotImplementedError


def dealt_profile(means: pd.Series, driven: Sequence[str], seed: int) -> pd.Series:
    """K: the 36 means dealt to other glomeruli by E183 step 0's `permuted_profile` (seed); the score ln(dealt mean /
    own mean), so that the glomeruli's means become the dealt ones; 0 where either is 0."""
    raise NotImplementedError


def drive_profile(drive: pd.Series, driven: Sequence[str]) -> pd.Series:
    """D: E184's drive profile (each glomerulus's mean ORN response over the 27 stimuli megamat's read leaves out),
    z-scored over the driven glomeruli as E184's structured solution takes it."""
    raise NotImplementedError


# the weights, the holds and a read

def arm_weights(arm: str, wiring: str, profiles: Optional[Mapping[str, pd.Series]] = None,
                lock: Optional[Mapping] = None):
    """An arm's four unscaled APL weights: E183's `arm_weights` of its one part on E183's `base_weights`."""
    raise NotImplementedError


def hold_boutons(built, params: Mapping[str, float], targets: Tuple[int, int], size: int, label: str = '') -> dict:
    """'Held at the boutons': pyolfsysm.tuning's `hold_rates` with E139's brackets and steps and `tied_on` the
    APL->bouton scale alone."""
    raise NotImplementedError


def hold_and_run_arm(arm: str, wiring: str, panel: str, weights: Mapping[str, pd.Series], W: pd.DataFrame,
                     label: str) -> dict:
    """An arm's model held and run: the family's hold through E183's `hold_and_run` / E184's `hold_and_run_panel`;
    held at the boutons through `hold_boutons` on the same model."""
    raise NotImplementedError


def run_read(arm: str, wiring: str, panel: str = PANEL, lock: Optional[Mapping] = None, label: str = 'E189') -> dict:
    """One read without claiming or saving."""
    raise NotImplementedError


# the lock, part I, the reads, the score, step 0

def lock_contents() -> dict:
    raise NotImplementedError


def write_lock() -> dict:
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock, byte-equal to results/E189_bouton_draws_fall/lock.json; PermissionError otherwise."""
    raise NotImplementedError


def part_identity(write: bool = True) -> dict:
    """Part I's two identities."""
    raise NotImplementedError


def part_read(lane: str, step: str = '1', arms: Optional[Sequence[str]] = None, reverse: bool = False,
              reclaim: bool = False, max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> int:
    raise NotImplementedError


def part_list(log=print) -> pd.DataFrame:
    raise NotImplementedError


def part_score(log=print) -> dict:
    raise NotImplementedError


def part_step0(log=print) -> dict:
    raise NotImplementedError


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('step0', 'lock', 'identity', 'read', 'score', 'list', 'variants'))
    ap.add_argument('--step', default='1', choices=('1', '1b', '2'), help='--part read: the step')
    ap.add_argument('--arms', nargs='*', default=None, help="--part read: a subset of the step's arms")
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'step0':
        part_step0()
    elif a.part == 'lock':
        write_lock()
    elif a.part == 'identity':
        part_identity()
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.step, a.arms or None, a.reverse, a.reclaim, a.max_rss_gb or None)
    elif a.part == 'list':
        part_list()
    elif a.part == 'variants':
        write_variants()
    else:
        part_score()


if __name__ == '__main__':
    main()

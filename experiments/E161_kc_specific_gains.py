#!/usr/bin/env python3
"""E161, the KC-specific gains under the stage target: the breadth that weights APL taken over more odors and on both
directions of the KC-APL loop, and a KC's threshold scaled to its input, at fixed scales on the family, both response
rates held again (experiment_priorities.md, E161; planned by a Fable subagent, claude-fable-5-2, spawned from viki
2026-12-03 11:37). No fit, no search, no gate adopted, no setting chosen.

STUB (interface first): signatures and docstrings; the bodies raise NotImplementedError until implemented.

Parts (CLI `--part`): I the identity; B the breadth arms (K0, KP1, KP2, B1, B2); T the arms to APL (T1, T2, T3); H the
threshold arms (H1, H2, D1, D2 and the leave-out reading DL); S the other wirings; score.

Usage (from the repository root):
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E161_kc_specific_gains --part read --lane <host> --arms K0 KP1 ... --wirings T [--reverse]
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

EXPERIMENT = 'E161_kc_specific_gains'
SCRIPT = 'experiments/E161_kc_specific_gains.py'
# the panels a read covers (E136's READ_PANELS) and the inputs whose odors are "the odors on hand"
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
# the family's breadth exponent (E83's BREADTH_K)
FAMILY_EXP = 2.0


@dataclass(frozen=True)
class ArmSpec:
    """One arm: where its breadth comes from ('family' the lab input's, 'none' exponent 0, 'perm' the family's
    permuted, 'on_hand' all odors on hand, 'leave_out' those without the read panel's odors, 'h' / 'd' the family's
    taken again under the threshold factor), the APL->KC exponent, the KC->APL exponent (0: unweighted), the threshold
    form (None, 'claws' E71's summed PN->claw weight, 'drive' the mean summed claw input) and its power, and the
    permutation seed."""
    name: str
    breadth: str
    apl_exp: float
    kcapl_exp: float = 0.0
    thr_form: Optional[str] = None
    thr_power: float = 0.0
    seed: Optional[int] = None
    description: str = ''


ARMS: Dict[str, ArmSpec] = {}
PART_ARMS: Dict[str, Tuple[str, ...]] = {
    'B': ('K0', 'KP1', 'KP2', 'B1', 'B2'),
    'T': ('T1', 'T2', 'T3'),
    'H': ('H1', 'H2', 'D1', 'D2', 'DL'),
}


def out_dir() -> Path:
    """<shared>/results/E161_kc_specific_gains/ (created)."""
    raise NotImplementedError


def local_dir(part: str = '') -> Path:
    """outputs/E161_kc_specific_gains/[<part>/] (created)."""
    raise NotImplementedError


def read_dirs() -> List[Path]:
    """Where the reads' runs are: outputs/.../read/, then the archive's read/."""
    raise NotImplementedError


def write_lock() -> dict:
    """The definitions, written to experiments/E161_lock.json before any arm is read."""
    raise NotImplementedError


def require_lock() -> dict:
    """The committed lock; RuntimeError if absent or changed."""
    raise NotImplementedError


def on_hand_input(exclude_odors: Sequence[str] = ()) -> pd.DataFrame:
    """The odors on hand: the four panels' model inputs side by side (glomeruli x stimuli), without the stimuli of
    `exclude_odors` (abbreviations, any concentration)."""
    raise NotImplementedError


def base_off_counts(wiring: str) -> pd.DataFrame:
    """The family's tuned base (E10's bouton base) with APL off on the odors on hand, on one wiring: KCs x stimuli."""
    raise NotImplementedError


def breadth_over(counts: pd.DataFrame, exclude_odors: Sequence[str] = ()) -> pd.Series:
    """A breadth: each KC's summed APL-off spike count over the stimuli of `counts` not among `exclude_odors`."""
    raise NotImplementedError


def permuted_breadth(breadth: pd.Series, kc_type: pd.Series, n_claws: pd.Series, seed: int) -> pd.Series:
    """The breadth permuted among KCs of the same type and claw number (KP)."""
    raise NotImplementedError


def breadth_factor(breadth: pd.Series, k: float) -> pd.Series:
    """((breadth + 1) / mean(breadth + 1)) ** k per KC (pyolfsysm.rebuild.breadth_weights' factor)."""
    raise NotImplementedError


def kc_drive(wiring: str, exclude_odors: Sequence[str] = ()) -> pd.Series:
    """A KC's drive: its mean summed claw input with APL off over the odors on hand (without `exclude_odors`)."""
    raise NotImplementedError


def thr_factor(form: str, power: float, wiring: str, kc_ids, exclude_odors: Sequence[str] = ()) -> np.ndarray:
    """A threshold arm's per-KC factor: (x / mean x) ** power, x the summed PN->claw weight ('claws') or the drive
    ('drive')."""
    raise NotImplementedError


def arm_factors(arm: str, wiring: str, panel: str) -> dict:
    """An arm's per-KC factors on a wiring for a read panel: the breadth, the APL->KC and KC->APL factors, the
    threshold factor (saved with every read)."""
    raise NotImplementedError


def hold_arm(arm: str, wiring: str, panel: str) -> dict:
    """The arm on a wiring and panel with both response rates held at the family's targets."""
    raise NotImplementedError


def read(arm: str, wiring: str, panel: str, lane: str, reclaim: bool = False, done: Optional[set] = None
         ) -> Optional[dict]:
    """One read of one arm on one wiring and panel, claimed by file."""
    raise NotImplementedError


def planned_reads(arms: Sequence[str], wirings: Sequence[str]) -> List[Tuple[str, str, str]]:
    """(arm, panel, wiring) in a forward lane's order."""
    raise NotImplementedError


def part_read(lane: str, arms: Sequence[str], wirings: Sequence[str], reverse: bool = False,
              reclaim: bool = False) -> None:
    """A lane of reads."""
    raise NotImplementedError


def part_identity(wiring: str = 'real') -> dict:
    """Part I: the family through the arms' path returns its saved megamat and APL16 runs with 0 differing counts."""
    raise NotImplementedError


def require_e160_lock() -> dict:
    """E160's lock (the co-response and its error); the score's co-response waits on it."""
    raise NotImplementedError


def part_score(arms: Optional[Sequence[str]] = None) -> dict:
    """The score: the classes as scored in E139, the co-response classes, the bands and the APL effect."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'read', 'score'))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--arms', nargs='+')
    ap.add_argument('--wirings', default='T', choices=('T', 'S', 'all'))
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()

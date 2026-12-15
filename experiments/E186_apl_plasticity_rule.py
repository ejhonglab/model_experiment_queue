#!/usr/bin/env python3
"""E186, a plasticity rule for APL's weights onto the KCs: whether a KC's own activity, run to a steady state, makes the
family's breadth weighting (experiment_priorities.md E186; the shared directory's notes/E186_entry_planner.md, planned by
a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-14 11:09; approved by Tom 2026-12-14 in hal's terminal).
Rules and values fixed beforehand; no fit, no search, no input factor, no olfsysm change.

STUB (interface first): signatures and docstrings; the bodies follow.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E186_apl_plasticity_rule'
SCRIPT = 'experiments/E186_apl_plasticity_rule.py'
LOCK_COPY = H.HERE / 'experiments' / 'E186_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-14 11:09'
SPEC_NOTE = 'notes/E186_entry_planner.md'
CANONICAL_NAME = ("a plasticity rule for APL's weights onto the KCs: whether a KC's own activity, run to a steady "
                  "state, makes the family's breadth weighting")

FAMILY_EXP = 2.0
RULE_STEP = 0.2
SETTLED_SHARE = 0.01
SETTLED_RUN = 10
MAX_PASSES = 300
PART_U_TOL = 0.02
CEILINGS: Dict[str, float] = {'C100': 100.0, 'C10': 10.0}
EXPERIENCES: Tuple[str, ...] = ('A', 'B')
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
STEP1_PANELS: Tuple[str, ...] = ('megamat', 'apl16')


@dataclass(frozen=True)
class ArmSpec:
    """One arm: its kind ('rule', 'form', 'control', 'identity'), experience, rule ('G', 'V'), exponent, ceiling ratio
    and description."""
    name: str
    kind: str
    experience: Optional[str] = None
    rule: Optional[str] = None
    exponent: Optional[float] = None
    ceiling: Optional[float] = None
    leave_out: bool = False
    description: str = ''


ARMS: Dict[str, ArmSpec] = {}


def g_target(a: pd.Series, k: float = FAMILY_EXP) -> pd.Series:
    """Rule G's target: ((a + 1) / mean(a + 1)) ** k per KC."""
    raise NotImplementedError


def g_step(f: pd.Series, a: pd.Series, step: float = RULE_STEP, k: float = FAMILY_EXP) -> pd.Series:
    """One damped step of rule G in log factor."""
    raise NotImplementedError


def v_step(f: pd.Series, a: pd.Series, c: float, step: float, ceiling: float) -> pd.Series:
    """One step of rule V: clip(c * f * (a + 1) ** step, 0, ceiling)."""
    raise NotImplementedError


def form_n(d: pd.Series, p: float) -> pd.Series:
    """Form N: (d / mean d) ** p."""
    raise NotImplementedError


def ceiling_factor(f: pd.Series, ratio: float) -> pd.Series:
    """The range control: f with its largest held to `ratio` times its smallest."""
    raise NotImplementedError


def weight_shares(w_counted: pd.Series, f: pd.Series) -> pd.Series:
    """Each KC's share of APL's weight onto KCs (counted weight times factor, over the total)."""
    raise NotImplementedError


def changes_hands(s0: pd.Series, s1: pd.Series) -> float:
    """The share of APL's weight that changes hands between two states (half the summed absolute change of shares)."""
    raise NotImplementedError


def settled_at(shares_moved: Sequence[float], held: Sequence[bool], tol: float = SETTLED_SHARE,
               run: int = SETTLED_RUN) -> Optional[int]:
    """The pass at which a trace is settled, or None."""
    raise NotImplementedError


def iterate(rule: str, run_pass: Callable, f0: pd.Series, w_counted: pd.Series, n_target: int, size: int,
            ceiling: float, step: float = RULE_STEP, max_passes: int = MAX_PASSES, label: str = 'E186',
            resume: Optional[dict] = None, checkpoint: Optional[Callable] = None) -> dict:
    """A rule run to its steady state with the count held at every pass."""
    raise NotImplementedError


def write_lock() -> dict:
    """The lock (experiments/E186_lock.json and results/.../lock.json, byte-identical)."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock, or RuntimeError."""
    raise NotImplementedError


def steady_state(rule: str, experience: str, wiring: str, lane: str, start: str = 'counted', step: float = RULE_STEP,
                 leave_out: Optional[str] = None) -> Optional[dict]:
    """One steady state, claimed and saved."""
    raise NotImplementedError


def arm_factors(arm: str, wiring: str, panel: str) -> Tuple[pd.Series, dict]:
    """An arm's per-KC factor on a wiring for a read panel."""
    raise NotImplementedError


def read(arm: str, wiring: str, panel: str, lane: str, reclaim: bool = False, done: Optional[set] = None
         ) -> Optional[dict]:
    """One read, claimed and saved."""
    raise NotImplementedError


def part_identity(wiring: str = 'P3') -> dict:
    """Part I."""
    raise NotImplementedError


def part_step0() -> dict:
    """Step 0, no simulation."""
    raise NotImplementedError


def part_u(lane: str) -> dict:
    """Part U."""
    raise NotImplementedError


def part_score() -> dict:
    """The score."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()

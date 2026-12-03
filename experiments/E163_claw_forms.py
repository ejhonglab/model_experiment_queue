#!/usr/bin/env python3
"""E163, whether a filter at the claw removes the model's co-responders at an acceptable cost on strength by odor: the
per-claw threshold, the claw coincidence rule and two glomerulus gains given by the connectome and the ORN recordings,
at the family's antennal lobe and at the weaker normalization (experiment_priorities.md, E163; planned by a Fable
subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37). Fixed scales with both response rates held again; no
fit, no search, no gate adopted, no setting chosen.

STUB (interface first): signatures and docstrings; the bodies follow in the next commit.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E163_claw_forms'
SCRIPT = 'experiments/E163_claw_forms.py'
LOCK_COPY = H.HERE / 'experiments' / 'E163_lock.json'
LOCK_NAME = 'lock.json'
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')


@dataclass(frozen=True)
class BaseSpec:
    """One of the two bases: 'fam' (the unrefitted family) and 'inhadd314' (the family's calyx at the additive term
    314 of the antennal lobe's normalization, E139's saved setting F_inhadd314)."""
    name: str
    description: str


@dataclass(frozen=True)
class ArmSpec:
    """One arm: 'B' (the base itself through the arms' path, part I), C1 / C2 (the per-claw threshold), N2 (the claw
    coincidence rule), G1 (synapse-count claw weights), G2a / G2b (the drive normalization)."""
    name: str
    part: str
    form: str
    description: str = ''


def out_dir() -> Path:
    """<shared>/results/E163_claw_forms/ (created)."""
    raise NotImplementedError


def read_dirs() -> List[Path]:
    """Where the reads' runs are: outputs/E163_claw_forms/read/, then the archive's read/."""
    raise NotImplementedError


def base_start(base: str, wiring: str, panel: str) -> dict:
    """A read's start at a base: the base's saved run on the panel and wiring, its APL-on parameters, its model kwargs
    beside the family's and the breadth behind its APL->KC weights."""
    raise NotImplementedError


def claw_drive_quantiles(wirings: Sequence[str]) -> dict:
    """The quantile rule: the share of the family's claws' drive (megamat, APL off) at or below each of the family's
    levels (40 and 70 Hz), and the weaker normalization's drive at those shares (Hz)."""
    raise NotImplementedError


def synapse_claw_weights(wiring: str) -> pd.Series:
    """G1: each claw's PN->KC synapse count over the mean (Pratyush's hemibrain, claw_weight='synapses')."""
    raise NotImplementedError


def drive_norm_gains(power: float) -> pd.Series:
    """G2: each glomerulus's gain (typical peak / its peak) ** power, the peaks over the odors on hand."""
    raise NotImplementedError


def arm_wiring(arm: str, wiring: str) -> pd.DataFrame:
    """An arm's claw x bouton matrix on a wiring (the wiring's own for every arm but G1 and G2)."""
    raise NotImplementedError


def build_arm(arm: str, base: str, wiring: str, panel: str, params: Mapping[str, float], orn=None):
    """An arm's model at a base on a wiring and a panel's input at `params` (E134's Built)."""
    raise NotImplementedError


def run_read(arm: str, base: str, wiring: str, panel: str) -> dict:
    """One read without claiming or saving: the arm built from the base's saved run, both rates held again at that
    run's own response counts (E161's hold), every stage saved."""
    raise NotImplementedError


def read(arm: str, base: str, wiring: str, panel: str, lane: str, reclaim: bool = False,
         done: Optional[set] = None) -> Optional[dict]:
    """One read, claimed by mkdir under results/.../claims/<tag>/, saved, its row and provenance written."""
    raise NotImplementedError


def part_read(lane: str, arms: Sequence[str], bases: Sequence[str], wirings: Sequence[str],
              reverse: bool = False, reclaim: bool = False) -> None:
    """A lane of reads: every (arm, base, wiring, panel) not done or claimed elsewhere."""
    raise NotImplementedError


def single_claw_share(run, wiring: str) -> dict:
    """Of a run's responses at megamat's somata, the share whose drive is carried by one claw by half or more."""
    raise NotImplementedError


def write_lock() -> dict:
    """The definitions, written to experiments/E163_lock.json and results/.../lock.json (byte-identical)."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (PermissionError before it)."""
    raise NotImplementedError


def part_identity(wiring: str = 'real', bases: Sequence[str] = ('fam', 'inhadd314'),
                  panels: Sequence[str] = ('megamat', 'apl16')) -> dict:
    """Part I on one wiring: each base through the arms' path returns its saved runs with 0 differing counts; a
    threshold of 0 and a power of 0 return the base. results/.../identity_<wiring>.json."""
    raise NotImplementedError


def part_score(arms: Optional[Sequence[str]] = None) -> dict:
    """The score: E139's classes of each arm against its own base, the co-response, the single-claw share, the KCs at a
    low concentration, the bands and the APL-effect statistics."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()

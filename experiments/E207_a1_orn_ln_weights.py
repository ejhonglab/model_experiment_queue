#!/usr/bin/env python3
"""E207's amendment a1 (step 1b): which glomeruli drive the LN pool, at the PN stage alone (Tom's question of 2026-12-31
about 14:50; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-31 14:54; the specification is the
shared directory's notes/dec31_E207_a1_orn_ln_spec.txt, by its sha256 in the lock; code by hal's Opus code subagent).

Glomerulus g's weight w_g in the LN pool's drive: the weighted mean of the ORN rates (E208's `weighted_mean`), fed to
E135's `ln_layer_mean` and E207's `pn_layer_sens` with s = 1 and q = 0. The model has w_g = 1. Megamat's recorded PN
dendrites only.

The rungs, on E207's 28 glomeruli, at its two normalizations, the gains G's in every one:
- G: E207's, as saved;
- G1: G with olfsysm's ln_inhsc times one fitted factor, 1/20 to 20 (E208's `lnsc`);
- Wa: G1 with w = E208's power_weights of the counted ORN->LN synapses to a power a, 0 to 2;
- Wb: G1 with w_g = exp(u_g) for the glomeruli with megamat input, |u_g| <= ln 4, under a ridge whose strength lam is
  chosen inside each fit (`choose_lam`);
- C: the yardstick, never a model: G1 with the evoked part of the pool's mean times c_o per odor, 0.25 to 4.

This is a stub: the signatures and what they return; the bodies follow.
"""
from __future__ import annotations

from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E207_antennal_lobe_sensitivity as E207

LABEL = 'E207 a1'
SCRIPT = 'experiments/E207_a1_orn_ln_weights.py'
RUNGS: Tuple[str, ...] = ('G1', 'Wa', 'Wb', 'C')


def run_pool(stage, norm: str, gains: Mapping[str, float], factor: float = 1.0, w: Optional[np.ndarray] = None,
             c: Optional[np.ndarray] = None, reading: str = 'stage') -> pd.DataFrame:
    """The PNs' evoked rates (glomeruli x odors, Hz), run exactly, with a factor on ln_inhsc, the glomeruli's weights `w`
    in the pool's mean and the odors' factors `c` on its evoked part."""
    raise NotImplementedError


def tabulate(stage, norm: str, gains: Mapping[str, float], glomeruli: Sequence[str]) -> 'PoolTable':
    """The shared PNs' rates on a grid of the pool's mean before the odor and of its rise with the odor, which is all that
    they depend on: every rung's fit reads this one table."""
    raise NotImplementedError


class PoolTable:
    """`tabulate`'s rates with their interpolation and its slopes."""

    def rates(self, p: float, v: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(rates, slope along p, slope along v), glomeruli x odors."""
        raise NotImplementedError


class Fits:
    """The rungs' fits on E135's `Step1` context, each reading only its target's flies and odors."""

    def fit(self, norm: str, rung: str, t, control: bool = False) -> dict:
        """One fit of a rung on a target, run exactly at the end; with `control` the target's odor labels are permuted, and
        the gains and G1's factor stay those of the real labels."""
        raise NotImplementedError

    def choose_lam(self, norm: str, t, control: bool = False) -> Tuple[Optional[float], List[dict]]:
        """(Wb's lam, None for no weights; the left-out losses by value), leaving out the target's own folds one at a
        time."""
        raise NotImplementedError


def identities(fits: Fits) -> dict:
    """The stop rule (outcome z): factor 1, a = 0, u = 0 and c = 1 return E207's saved G, and Wa is E208's `run_lobe`."""
    raise NotImplementedError


def kept(rung: Mapping, base: Mapping, permuted: Sequence[Mapping], deals: Optional[Sequence[Mapping]],
         reading: str = E207.READINGS[0]) -> dict:
    """E207's `kept_rule` against this step's baselines; `deals` None for a rung that takes the permuted control alone."""
    raise NotImplementedError


def part_fit(lane: str, only: Optional[Sequence[str]] = None, reclaim: bool = False) -> int:
    """A lane of the fits: takes by claim the pieces no other lane has; resumable."""
    raise NotImplementedError


def part_score() -> Dict[str, object]:
    """The score, once every piece is done."""
    raise NotImplementedError

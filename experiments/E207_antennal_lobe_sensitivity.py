#!/usr/bin/env python3
"""E207, a sensitivity to lateral inhibition per glomerulus at the antennal lobe's stage, at the ORN terminals and at
the PN dendrites, fitted and set from the published values, held to the recorded PN dendrites (experiment_priorities.md
E207; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-31 10:42; the planner's text in the
shared directory's notes/dec31_feedforward_planner.md). STUB: the interface first; every body raises
NotImplementedError until the implementation lands, and the lock (experiments/E207_lock.json) is a stub that no part
runs under.

The two forms, on E135's port of olfsysm's ORN, LN and PN layers (L(t) the lateral signal, olfsysm's 0.25 inhA + 0.75
inhB from the summed recorded input):
- presynaptic: PN g's drive is multiplied by pn_inhsc / (pn_inhadd + s_g L); s_g = 1 is the model, 0 <= s_g <= 4;
- postsynaptic: q_g L is subtracted from PN g's rate after its curve; q_g = 0 is the model, 0 <= q_g <= the lock's.

Rungs, on E135's 28 shared glomeruli, each at the family's and at the fitted model's normalization: G (E135's measured
gains), S (G with s_g fitted), Q (G with q_g fitted), H (G with the published values as s_g and one scale fitted; off
until the lab's table of Hong and Wilson 2015's values is supplied).

Steps: 0, the identities and the terminals against Hallem's rates; 1, the rungs with E135's halves, folds and controls;
2, only for a kept rung, its table at the fitted model's calyx on megamat (6 reads); 3, only for a candidate, T's four
wirings and the held-out panels (60 reads at most). The control / kiwi mixture panel is behind the lock's
'mixtures_panel' setting, off by default: no part reads its ORN table while it is off.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E207_antennal_lobe_sensitivity'
SCRIPT = 'experiments/E207_antennal_lobe_sensitivity.py'
LOCK_COPY = H.HERE / 'experiments' / 'E207_lock.json'
IMPLEMENTED = False
STAGES: Tuple[str, ...] = ('family', 'fitted')
RUNGS: Tuple[str, ...] = ('G', 'S', 'Q', 'H')
S_BOUNDS: Tuple[float, float] = (0.0, 4.0)
BAR = 0.063


@dataclass
class SensTerms:
    """A rung's terms per shared glomerulus: E135's gains (1 where absent), the presynaptic sensitivities s (1 where
    absent) and the postsynaptic ones q (0 where absent)."""
    gains: Dict[str, float] = field(default_factory=dict)
    s: Dict[str, float] = field(default_factory=dict)
    q: Dict[str, float] = field(default_factory=dict)


def pn_layer_sens(sp, spont: np.ndarray, orn: np.ndarray, inhA: np.ndarray, inhB: np.ndarray, M: np.ndarray,
                  home: np.ndarray, s: np.ndarray, q: np.ndarray, full: bool = False, reading: str = 'stage'):
    """E135's `pn_layer` on virtual PNs with a sensitivity s and a subtraction q per PN; at s = 1 and q = 0 it is
    E135's, bit for bit."""
    raise NotImplementedError


def run_sens(stage, params: Optional[Mapping[str, float]], terms: Optional[SensTerms], reading: str = 'stage'
             ) -> pd.DataFrame:
    """The PNs' odor-evoked rates (glomeruli x odors, Hz) of E135's `PNStage` with a rung's terms."""
    raise NotImplementedError


def fit_values(stage, target, params: Mapping[str, float], terms: SensTerms, which: str) -> dict:
    """The 28 values of `which` ('s' or 'q') fitted to a target (E135's `matrix_loss`), the gains held."""
    raise NotImplementedError


def published_values(path=None) -> Optional[pd.DataFrame]:
    """Rung H's table (glomerulus, sensitivity, source_figure), or None where it has not been supplied."""
    raise NotImplementedError


def terminals_against_hallem(orn: pd.DataFrame, hallem: pd.DataFrame) -> dict:
    """Step 0's read from recordings alone: per glomerulus with a receptor in Hallem's table, the terminals' response
    per Hallem's rate along the odor's summed input, and whether that slope differs by glomerulus."""
    raise NotImplementedError


def kept_rule(real: Mapping, base: Mapping, permuted: Sequence[float], dealt: Sequence[float]) -> dict:
    """"Kept": E135's rule against G, beyond 19 of 20 permuted-label fits and 19 of 20 deals."""
    raise NotImplementedError


def outcome_letters(state: Mapping) -> dict:
    """The first of (z), (d), (c), (b), (a) that applies, with (e) beside."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    """CLI `--part`: lock, copy-lock, step0, step1, controls, step1-score, diagnostics, step2, step3, score,
    variants."""
    raise NotImplementedError


if __name__ == '__main__':
    main()

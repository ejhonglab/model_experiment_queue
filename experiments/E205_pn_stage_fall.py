#!/usr/bin/env python3
"""E205, a fall made at the PN stage over the pulse, held to the flies' own dendrites (experiment_priorities.md E205;
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43; moved in and claimed by viki
2026-12-22 18:08 under the idle-host rule; the planner's full text in the shared directory's
notes/idle_host_planner_after_E196.md, section 4). Code by viki's Opus code subagent.

STUB (interface first): the entry's definitions as constants and the functions' signatures; the bodies raise
NotImplementedError until the code for steps 0 and 1 is pushed. Steps 2 and 3 (an olfsysm option, off by default, and
the mushroom-body reads) are gated and not written here.

Steps (the entry's Design):
0. the lock and the identities (no mushroom-body run): (i) the PN stage alone, the numpy port of olfsysm's ORN, LN and
   PN layers at megamat's 3 s pulse (E180's step 0, `experiments/E180_step0.py`), returns that step's saved values
   exactly; (ii) the model read as the dendrites were (`dendrite_reader`), read on the flies, returns E196's 0.774 and
   1.526 (halves 0.791 / 0.761 and 1.621 / 1.465); (iii) the time constant from the boutons' frames (Remy's, 0.2 s
   apart; E173's files), by a rule in the lock (an open point of the draft lock; not read in phase 1).
1. the terms at the PN stage alone: five terms at two time constants and two antennal lobes (20 cells) and the cells
   without a term; per cell the sizes solved on the fit half of the dendrite flies; the four-part "passes" test; the
   stop rule (d) and the letter.

Parts (CLI `--part`): lock (the draft, with OPEN_POINTS); identity (step 0's identities (i) and (ii)); step1 (refused
until the lock is final).

Outputs: results/E205_pn_stage_fall/ (lock_draft.json, identity_port.json/.csv, identity_reader.json, ...).

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E205_pn_stage_fall --part lock
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E205_pn_stage_fall \
        --part identity
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E205_pn_stage_fall'
SCRIPT = 'experiments/E205_pn_stage_fall.py'
LOCK_COPY = H.HERE / 'experiments' / 'E205_lock.json'
LOCK_NAME = 'lock.json'
LOCK_DRAFT_NAME = 'lock_draft.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43'
CANONICAL_NAME = "a fall made at the PN stage over the pulse, held to the flies' dendrites"
ENTRY = ("experiment_priorities.md item E205 (planned by " + PLANNER + "; moved in and claimed by viki 2026-12-22 "
         "18:08 under the idle-host rule; notes/idle_host_planner_after_E196.md, section 4)")
SPEC_NOTE = 'notes/idle_host_planner_after_E196.md'
PANEL = 'megamat'
IMPLEMENTED = False

# test hooks: {'results': ...} replaces the results folder
DIRS: Dict[str, Path] = {}

# ---------------------------------------------------------------------------
# the entry's definitions

PULSE_S = 3.0                                   # megamat's 3 s pulse (E180's step 0)
# the terms: each zero at the onset, following its drive through one time constant, on the PN's side of the lateral
# term
TERM_KINDS: Dict[str, str] = {
    'build': "a subtraction from each PN's rate that follows the antennal lobe's summed input (an inhibition that "
             "builds)",
    'rise': 'the same subtraction, equal for every odor (a threshold that rises)',
    'adapt': "a gain on each glomerulus's drive that falls with that PN's own rate (an adaptation)",
    'adapt_build': 'the gain with the subtraction that builds',
    'adapt_rise': 'the gain with the threshold that rises',
}
TERMS: Tuple[str, ...] = tuple(TERM_KINDS)
PAIRS: Tuple[str, ...] = ('adapt_build', 'adapt_rise')   # two sizes, solved to kept and to the index
TAUS_S: Tuple[float, ...] = (1.0, 3.0)                    # named; the boutons' frames' tau beside (a rule in the lock)
# the antennal lobes: the fitted model's (additive term 1017, PN gain x1.09) and the cell at 3141; the family's 31.4
# beside
AL_OF_RECORD: Tuple[str, ...] = ('fitted', 'a3141')
AL_BESIDE: Tuple[str, ...] = ('family',)
# the dendrite flies' targets and intervals under amendment a1 (E196's windows.json, pn_dendrite)
FIT_HALF_KEPT = 0.791
FIT_HALF_INDEX = 1.621
FLIES_KEPT = 0.774
FLIES_INDEX = 1.526
HALVES_KEPT: Dict[str, float] = {'fit': 0.791, 'held': 0.761}
HALVES_INDEX: Dict[str, float] = {'fit': 1.621, 'held': 1.465}
KEPT_INTERVAL: Tuple[float, float] = (0.725, 0.827)
INDEX_INTERVAL: Tuple[float, float] = (1.343, 1.741)
# "passes": the PN stage read as boutons half of the way or more to the flies' 0.68, index over 1, on 6 of 8
BOUTON_TARGET = 0.68
BOUTON_SHARE = 0.5
MIN_SEED_INDICES = 6
N_SEED_INDICES = 8
PN_DENDRITE_SPREAD = 0.098
# step 2's gate and the budget
E204_BLOCKING: Tuple[str, ...] = ('z', 'c')
STEP2_MAX_CELLS = 2
BUDGET_MB_READS = 64
MEGAMAT_BAR = 0.063
MEGAMAT_BAR_BESIDE = 0.074

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails. It stops.',
    'd': 'No term passes at the PN stage.',
    'e': 'A term passes, and step 2 is not run: by E204\'s letter, or stopped by Yang or Tom.',
    'c': "Megamat's stage error does not fall beyond the bar at the flies' pulses.",
    'b': 'It falls and is megamat only.',
    'a': 'It falls and holds.',
    'f': 'The term moves megamat at the half-second pulse beyond the bar, either way.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'd', 'e', 'c', 'b', 'a')
CHANCES: Dict[str, str] = {'z': '1 in 10', 'd': '1 in 2', 'e': '1 in 15', 'c': '1 in 5', 'b': '1 in 10',
                           'a': '1 in 25', 'f': '1 in 20'}

OPEN_POINTS: Tuple[dict, ...] = ()               # the draft lock's open points (filled with the code)


@dataclass(frozen=True)
class Term:
    """One term at one time constant, with its sizes.

    Attributes:
        kind: one of TERMS, or '' (no term).
        tau: the time constant (s).
        sub: the subtraction's size (Hz per unit of its drive), 0 for none.
        gain: the adaptation's size (per Hz of the PN's own rate), 0 for none.
    """
    kind: str
    tau: float
    sub: float = 0.0
    gain: float = 0.0


# ---------------------------------------------------------------------------
# the PN stage alone (E180's step-0 port) with a term

def al_cells() -> Dict[str, dict]:
    """The antennal lobes (AL_OF_RECORD and AL_BESIDE): per cell its additive term, gain and E180's step-0 point."""
    raise NotImplementedError


def low_pass(drive: np.ndarray, dt: float, tau: float) -> np.ndarray:
    """A drive (... x steps) through one time constant from zero at the onset (the terms' state)."""
    raise NotImplementedError


def term_traces(stage, al: Mapping, term: Term) -> Tuple[np.ndarray, np.ndarray]:
    """The PN rates over time (odors x glomeruli x steps) and the steps' times of an antennal lobe with a term."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the model read as the dendrites were (E196's reader)

def flies_windows(path: Optional[Path] = None) -> dict:
    """The dendrite flies' window tables (data/megamat_orn_pn_windows/window_tables.csv, pn_dendrite, read pairs):
    per fly the early and late trial means in noise units and the pairs' times, as E196's reader takes them."""
    raise NotImplementedError


def dendrite_reader(wins: Mapping[str, Mapping[str, np.ndarray]], flies: Sequence[str]) -> dict:
    """E196's reader (`kept`, `form_reading`) on per-fly windows: responders kept and the form index, all and halves."""
    raise NotImplementedError


def model_as_dendrites(full: np.ndarray, t: np.ndarray, stage, fw: Mapping) -> Dict[str, dict]:
    """The model's PN rates of the 28 shared glomeruli at each fly's own sample times, pair by pair, through the
    dendrite stage's reading of record: per fly windows in the flies' units, for `dendrite_reader`."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# step 1: sizes, "passes", the letter

def solve_sizes(read, term: Term, targets: Mapping[str, float]) -> Dict[str, float]:
    """A term's one or two sizes solved on the fit half: a single term to that half's responders kept, a pair also to
    its index (`read(term) -> dict(kept=..., index=...)`)."""
    raise NotImplementedError


def passes(held: Mapping, odor_halves: Mapping, boutons: Mapping, dendrite_error: Mapping) -> dict:
    """The four-part test "a term passes at the PN stage"."""
    raise NotImplementedError


def step1_letter(identity_ok: bool, passing: Mapping[str, bool]) -> dict:
    """Step 1's letter: (z) if an identity fails, (d) if no term passes, else none yet (step 2's gate)."""
    raise NotImplementedError


def step2_gate(passing_fitted: Sequence[str], e204_letter: Optional[str], dendrite_errors: Mapping[str, float],
               stopped: bool = False) -> dict:
    """The gate of step 2: a term passes at the fitted model's antennal lobe and E204 gives neither (z) nor (c); at
    most two cells, those with the lowest PN dendrites' error; (e) where it is not run."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock and the parts

def lock_draft() -> dict:
    """The draft lock: every definition the entry gives and the OPEN_POINTS."""
    raise NotImplementedError


def part_lock(log=print) -> dict:
    raise NotImplementedError


def part_identity(log=print) -> dict:
    """Step 0's identities (i), the port against E180's step-0 saved values, and (ii), the reader on the flies."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'step1'))
    a = ap.parse_args(argv)
    {'lock': part_lock, 'identity': part_identity}[a.part]()


if __name__ == '__main__':
    main()

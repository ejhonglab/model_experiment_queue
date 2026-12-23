#!/usr/bin/env python3
"""E206, the PN dendrites' fall over the pulse by glomerulus, and a term with sizes per glomerulus at the PN stage
(experiment_priorities.md E206; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 21:29; moved
in and claimed by hal 2026-12-22 22:03 under the idle-host rule; the planner's full text in the shared directory's
notes/idle_host_planner_after_E204_E205.md). Code by hal's Opus code subagent.

STUB (interface first): the entry's definitions as constants and the functions' signatures; the bodies raise
NotImplementedError until step 0's code and step 1's code are pushed. No mushroom-body run, no lane, no olfsysm change.

Steps (the entry's Design):
0. the recordings only (no term read, no model run but the identities'): the read pairs of the window tables on the 28
   glomeruli the model has, at the PN dendrites (of record) and at the ORN terminals; the common rule (late = a x
   early - b), the profile (each glomerulus's mean residual, shrunk by n / (n + 5)); "the glomerulus part returns"
   four ways (the flies' halves both ways, the odors' halves both ways), each against 2,000 seeded deals of the
   profile to other glomeruli; the stages' agreement over 1,000 resamples of the flies; three controls (sample-time
   terms, a curved rule, a planted profile of the size found); the identities: E196's reader returns E205's numbers on
   the 28 exactly, and a vector of equal sizes through this script's wrapper of E205's `pn_layer_term` returns E205's
   saved one-size cell exactly, under E205's kernel rule. Stop rules: an identity fails, (z); the part does not return
   in all four ways, (d).
1. (refused until the lock is final) the eight cells (E205's subtractions 'rise' and 'build' at 1 s and 3 s, at the
   fitted antennal lobe and the cell at 3141), each with one size, the dendrites' profile, the terminals' profile and 20
   deals; per glomerulus g the size s + beta x profile_g, not under 0, s E205's size, beta solved on the training pairs;
   "a cell passes" by E205's four tests, unchanged; "the profile adds"; the letter (z), (d), (c), (b), (a), (e) beside.

Parts (CLI `--part`): lock (the draft lock, experiments/E206_lock.json and results/E206_fall_by_glomerulus/
lock_draft.json, the same bytes); step0; step1 (refused on a draft).

Usage (from the repository root, with -m; under E205's kernel rule):
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' ./venv/bin/python -u -m experiments.E206_fall_by_glomerulus --part step0
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' ./venv/bin/python -u -m experiments.E206_fall_by_glomerulus --part lock
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E206_fall_by_glomerulus'
SCRIPT = 'experiments/E206_fall_by_glomerulus.py'
LOCK_COPY = H.HERE / 'experiments' / 'E206_lock.json'
LOCK_NAME = 'lock.json'
LOCK_DRAFT_NAME = 'lock_draft.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 21:29'
CANONICAL_NAME = "the PN dendrites' fall over the pulse by glomerulus, and a term with sizes per glomerulus at the PN stage"
ENTRY = ("experiment_priorities.md item E206 (planned by " + PLANNER + "; moved in and claimed by hal 2026-12-22 "
         "22:03 under the idle-host rule; notes/idle_host_planner_after_E204_E205.md, section 2)")
SPEC_NOTE = 'notes/idle_host_planner_after_E204_E205.md'
PANEL = 'megamat'
IMPLEMENTED = False

# test hooks: {'results': ...} replaces the results folder, {'windows': ...} the window tables, {'e205': ...} E205's
# results folder
DIRS: Dict[str, Path] = {}

# ---------------------------------------------------------------------------
# the entry's definitions

WINDOW_TABLES_SHA256 = '5f530435c480701067be13ed657c78723da6aa493ddafcaaf848f331e522f6b3'
STAGE = 'pn_dendrite'                # of record
STAGE_BESIDE = 'orn'                 # the ORN terminals, (e)
STAGES: Tuple[str, ...] = (STAGE, STAGE_BESIDE)
SHRINK_K = 5.0                       # the profile's n / (n + 5)
N_DEALS = 2000                       # "returns": 2,000 deals of the profile to other glomeruli
DEAL_PERCENTILE = 5.0                # under the deals' 5th percentile
N_RESAMPLES = 1000                   # the stages' agreement over 1,000 resamples of the flies
WAYS: Tuple[str, ...] = ('fit_to_held', 'held_to_fit', 'A_to_B', 'B_to_A')
WAYS_BESIDE: Tuple[str, ...] = ('fit_A_to_held_B', 'fit_B_to_held_A', 'held_A_to_fit_B', 'held_B_to_fit_A')
AL_OF_RECORD: Tuple[str, ...] = ('fitted', 'a3141')
KINDS: Tuple[str, ...] = ('rise', 'build')
TAUS_S: Tuple[float, ...] = (1.0, 3.0)
N_CELL_DEALS = 20                    # step 1: 20 permutations of the dendrites' profile, each with its own beta
MIN_DEALS_BEATEN = 19                # "the profile adds": under 19 or more of the 20 deals'

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails.',
    'd': 'The glomerulus part does not return in the flies.',
    'c': "No cell with the dendrites' profile passes.",
    'b': 'A cell passes and its profile does not add beyond its deals.',
    'a': 'A cell passes and its profile adds.',
    'e': ("Beside: how much of the dendrites' glomerulus part the ORN terminals show, and whether their profile does "
          "as well as the dendrites' own."),
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'd', 'c', 'b', 'a')
OUTCOMES_BESIDE: Tuple[str, ...] = ('e',)
CHANCES: Dict[str, str] = {'z': '1 in 20', 'd': '1 in 10', 'c': '7 in 10', 'b': '1 in 20', 'a': '1 in 10'}


@dataclass(frozen=True)
class SizedTerm:
    """E205's subtraction with a size per model glomerulus (hashable, so E205's `DendriteRead` caches it).

    Attributes:
        kind: 'rise' or 'build' (E205's TERM_KINDS).
        tau: the time constant (s).
        sizes: the size per model glomerulus, in the port's order (E205's units: Hz for 'rise', Hz per Hz for
            'build').
        label: what the sizes follow (e.g. 'one_size', 'dendrites', 'terminals', 'deal_<k>'), for the records.
    """
    kind: str
    tau: float
    sizes: Tuple[float, ...]
    label: str = ''


# ---------------------------------------------------------------------------
# step 0: the pairs, the rule, the profile, "returns"

def out_dir() -> Path:
    """<shared>/results/E206_fall_by_glomerulus/ (created)."""
    raise NotImplementedError


def check_tables(path: Optional[Path] = None) -> str:
    """The window tables' sha256, refused (ValueError) unless it is WINDOW_TABLES_SHA256."""
    raise NotImplementedError


def read_pairs(stage: str, glomeruli: Optional[Sequence[str]] = None, table: Optional[pd.DataFrame] = None
               ) -> pd.DataFrame:
    """E196's read pairs of a stage on `glomeruli` (default E135's 28 shared), from E205's `flies_windows` on the
    window tables: one row per fly, unit, odor with early, late (trial means, noise units), t_early, t_late, n_read."""
    raise NotImplementedError


def fit_rule(train: pd.DataFrame, rule: str = 'line') -> Callable[[pd.DataFrame], np.ndarray]:
    """The common rule fitted on the training pairs by least squares: 'line' (late = a x early - b), 'cubic' (the curved
    rule) or 'time' (the line with sample-time terms); returns the prediction of late for any pairs."""
    raise NotImplementedError


def profile(train: pd.DataFrame, glomeruli: Sequence[str], rule: str = 'line', k: float = SHRINK_K) -> pd.Series:
    """Each glomerulus's mean residual from the rule on the training pairs, shrunk by n / (n + k); 0 where none."""
    raise NotImplementedError


def deals(n_glomeruli: int, n: int, seed: int) -> np.ndarray:
    """n seeded deals of a profile to other glomeruli (permutations of the 28), n x n_glomeruli indices."""
    raise NotImplementedError


def returns_way(train: pd.DataFrame, test: pd.DataFrame, glomeruli: Sequence[str], seed: int, rule: str = 'line',
                n_deals: int = N_DEALS) -> dict:
    """One way of "the glomerulus part returns": on the pairs left out, the RMS error of late with the profile added
    under the rule's alone and under the 5th percentile of `n_deals` deals."""
    raise NotImplementedError


def way_masks(pairs: pd.DataFrame, fly_halves: Mapping[str, Sequence[str]], odor_halves: Mapping[str, Sequence[str]]
              ) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """The four ways (WAYS) and the four both-left-out ways beside (WAYS_BESIDE): way -> (train mask, test mask)."""
    raise NotImplementedError


def glomerulus_share(pairs: pd.DataFrame, rule: str = 'line') -> float:
    """The glomeruli's share of the residual of late on early, in sample: sum of the glomerulus means squared over
    the sum of the residuals squared."""
    raise NotImplementedError


def share_null(pairs: pd.DataFrame, n: int, seed: int, rule: str = 'line') -> np.ndarray:
    """The share with the glomeruli's labels permuted within each fly, n seeded times."""
    raise NotImplementedError


def split_rho(pairs: pd.DataFrame) -> dict:
    """Spearman's rho between halves of the flies on the glomeruli's mean residuals (each half its own rule), over
    every split into halves."""
    raise NotImplementedError


def stage_agreement(dend: pd.DataFrame, orn: pd.DataFrame, glomeruli: Sequence[str], n: int = N_RESAMPLES,
                    seed: int = 0) -> dict:
    """The two stages' glomerulus parts against each other: r on all flies, its interval over `n` resamples of the
    flies at both stages, and the share of the dendrites' variance the terminals' account for."""
    raise NotImplementedError


def planted_control(pairs: pd.DataFrame, fly_halves: Mapping[str, Sequence[str]],
                    odor_halves: Mapping[str, Sequence[str]], glomeruli: Sequence[str], n_plants: int, seed: int
                    ) -> dict:
    """The planted control: the glomerulus part taken out, then a profile of the size found dealt in; how often the
    four ways return it, and how often they return with nothing planted."""
    raise NotImplementedError


def stage_part(stage: str, log=print) -> dict:
    """Step 0 at one stage: the pairs, the share and its null, the four ways and the four beside, the split-half rho,
    the controls."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the port with sizes per glomerulus (E205's `pn_layer_term`, wrapped)

def sized_traces(stage, al: Mapping, term: SizedTerm) -> Tuple[np.ndarray, np.ndarray]:
    """The PN rates over time with a subtraction sized per glomerulus: E205's `pn_layer_term`, unchanged, given the
    sized drive through its `sub_x`; a vector of equal sizes returns E205's `term_traces` bit for bit."""
    raise NotImplementedError


def sizes_vector(s: float, beta: float, prof: Mapping[str, float], model_glomeruli: Sequence[str]) -> Tuple[float, ...]:
    """Glomerulus g's size s + beta x profile_g, not under 0; model glomeruli outside the profile take s."""
    raise NotImplementedError


def identity_reader(log=print) -> dict:
    """Identity: E196's reader (through E205's `flies_block`) returns E205's numbers on the 28 exactly."""
    raise NotImplementedError


def identity_cell(cell: str = 'fitted_rise_tau1', log=print) -> dict:
    """Identity: a vector of equal sizes through `sized_traces` returns E205's saved one-size cell exactly (the held-
    out half's draws, the odor ways', the dendrites' error, the boutons), under E205's kernel rule."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# step 1 (written and tested; refused until the lock is final)

def change_error(samples: Mapping[str, Mapping], fw: Mapping[str, Mapping], flies: Sequence[str],
                 odors: Optional[Sequence[str]] = None) -> float:
    """The RMS error of the model's change from early to late, read as the dendrites were (E205's noise-free
    samples), against the flies' on their read pairs."""
    raise NotImplementedError


def solve_beta(err: Callable[[float], float], bounds: Tuple[float, float]) -> dict:
    """beta, one number, by the lock's rule (an open point): the value in `bounds` of least `err`."""
    raise NotImplementedError


def profile_adds(err_profile: float, err_one_size: float, err_deals: Sequence[float],
                 min_beaten: int = MIN_DEALS_BEATEN) -> dict:
    """"The profile adds": its error under the one-size cell's and under `min_beaten` or more of the deals'."""
    raise NotImplementedError


def step1_letter(identity_ok: bool, returns_ok: bool, cells: Mapping[str, Mapping]) -> dict:
    """The letter: the first of (z), (d), (c), (b), (a) that applies, (e) beside."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock and the parts

def lock_record(log=print, status: str = 'draft') -> dict:
    """The lock: the definitions, seeds, outcomes, the planner's chances, step 0's record and every open point."""
    raise NotImplementedError


def part_lock(log=print) -> dict:
    """Writes the draft lock to experiments/E206_lock.json and results/E206_fall_by_glomerulus/lock_draft.json, the
    same bytes."""
    raise NotImplementedError


def part_step0(log=print) -> dict:
    """Step 0: both stages, their agreement, the controls and the identities; step0.json."""
    raise NotImplementedError


def require_lock_final() -> dict:
    """The committed final lock: PermissionError on a draft."""
    raise NotImplementedError


def part_step1(log=print, cell: Optional[str] = None) -> dict:
    """Step 1 under the final lock (refused on a draft)."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'step0', 'step1'))
    ap.add_argument('--cell', default=None, help='with --part step1, one cell')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        part_lock()
    elif a.part == 'step0':
        part_step0()
    else:
        part_step1(cell=a.cell)


if __name__ == '__main__':
    main()

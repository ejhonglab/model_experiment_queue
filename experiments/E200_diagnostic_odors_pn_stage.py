#!/usr/bin/env python3
"""E200, the antennal lobe's stage on the diagnostic odors, at the ORN terminals and the PN dendrites: the lab's
diagnostic odors, recorded in megamat's own flies at both stages and never read at the dendrites, read as a panel, and
the PN stage alone at saved values against them (experiment_priorities.md E200; planned by a Fable subagent,
claude-fable-5-2, spawned from hal 2026-12-21 19:31; moved in and claimed by hal 2026-12-21 19:50; the planner's full
text in the shared directory's notes/E200_to_E202_entries_planner.md). No mushroom-body run, no fit, no search, no input
factor, no olfsysm change.

STUB (interface first): the parts' signatures and docstrings; bodies raise NotImplementedError until implemented.

The design (the entry's; the lock, experiments/E200_lock.json, fixes every definition before any response value of the
diagnostic rows is read):
- step 0, the inventory (labels only): the `glomeruli_diagnostics` and `megamat` rows of al_analysis's
  sent_to_remy/2023-10-29 tables (GH146: the PN dendrites; pebbled: the ORN terminals), read through E134's copies
  (data_prep/stage_population_data.py's `gh146_copy`); the flies at each stage, the odors and concentrations of each
  panel, the glomeruli both stages share with the model's input, the odors given in both panels and at which
  concentrations, the order of the two panels in each fly where the tables tell it, and which odors E98's input path
  gives a model input for. No response value is read (`labels_only` guards it).
- step R, readability (no model): the floor and the halves of the diagnostics at both stages, by the entry's
  "readable" (`readable`): one half of the dendrite flies as the prediction for the other reads under 1 (one-fly
  units); 12 or more odors have a response by the stage's criterion in 5 of 7 flies; the two halves order the settings
  alike at 0.8 or more (rule 2; read at step 1, once the settings are run). Stop rule: not readable at the dendrites
  gives outcome (z).
- Part I, the identity: megamat's rows through this path return megamat's PN-dendrite values of record (E135's step 1,
  the family's and the fitted model's) within the lock's tolerance; otherwise outcome (z).
- step 1: each saved setting's PN stage alone (E135's `PNStage`, olfsysm's ORN, LN and PN layers, no KC) at the
  half-second pulse and at 3 s with E175's reading of the dendrites, on readings (i) the diagnostics alone, (ii)
  megamat and the diagnostics as one panel in the same flies, (iii) the concentration pairs, low over high per
  responding glomerulus, at the dendrites against the ORN terminals; the ORN terminals as the no-step yardstick; the
  spread the SD over the nine model flies with each ORN fly's own input (E147's inputs).
- step 2, beside: E135's rungs R1 and R3 on the diagnostics; the diagnostics' dendrite responses as a multiple of
  megamat's in the same flies, at each setting against the flies' interval.

Parts (CLI `--part`):
- inventory: step 0 (labels and counts only), its tables in results/E200_diagnostic_odors_pn_stage/ and the lock's
  draft;
- lock: the lock (draft while OPEN_POINTS is not empty; final otherwise) to experiments/E200_lock.json and
  results/.../lock.json, the same bytes; commit the copy;
- readability: step R (needs the final, committed lock);
- identity: Part I (needs the final lock and a readable step R);
- step1, step2: the settings' reads (need Part I passed);
- score: the outcome letters from what exists.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part inventory
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part lock     # then commit the lock
    ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part readability
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E200_diagnostic_odors_pn_stage --part identity
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E200_diagnostic_odors_pn_stage'
SCRIPT = 'experiments/E200_diagnostic_odors_pn_stage.py'
LOCK_COPY = H.HERE / 'experiments' / 'E200_lock.json'
LOCK_NAME = 'lock.json'
LABEL = 'E200'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31'
CANONICAL_NAME = "the antennal lobe's stage on the diagnostic odors, at the ORN terminals and the PN dendrites"
SPEC_NOTE = 'notes/E200_to_E202_entries_planner.md'

DIAG = 'glomeruli_diagnostics'
MEGAMAT = 'megamat'
KINDS: Dict[str, str] = {'pn_dendrite': 'GH146', 'orn': 'pebbled'}

# the entry's settings (saved values): the additive terms with the fitted PN gain, E174's gains, E135's rungs
TERMS: Tuple[float, ...] = (31.4, 100.0, 314.0, 1000.0, 1017.0, 3141.0, 10000.0)
E174_GAINS: Tuple[float, ...] = (0.36, 2.4, 6.0)
E174_GAIN_TERMS: Tuple[float, ...] = (1000.0, 3141.0)
RUNGS: Tuple[str, ...] = ('R1', 'R3')
PULSES: Tuple[str, ...] = ('half_second', 'flies')

# "readable" (the entry's)
READABLE_HALF_MAX = 1.0
READABLE_MIN_ODORS = 12
READABLE_MIN_FLIES = 5
READABLE_ORDER_MIN = 0.8

OPEN_POINTS: List[dict] = []


# ---------------------------------------------------------------------------
# step 0: labels only

def labels_only(kind: str, panel: str) -> pd.DataFrame:
    """The index of the sent_to_remy table `kind` ('GH146' / 'pebbled') restricted to `panel`, with the columns'
    labels (date, fly_num, roi) as a separate frame: no response value is returned. Rows: one per (odor1, odor2,
    repeat, ...) as the table's index holds them."""
    raise NotImplementedError


def inventory() -> Dict[str, pd.DataFrame]:
    """Step 0's tables (labels and counts only): 'flies' (per stage, the flies and which panels each has), 'odors'
    (per panel and stage, odor, log10 concentration, number of flies given it and of trials), 'glomeruli' (per stage,
    the glomeruli and in how many flies; the shared set with the model's input), 'pairs' (odors in both panels, their
    concentrations), 'order' (the order of the two panels in each fly, where the tables tell it), 'input' (E98's
    input path's coverage per diagnostic odor)."""
    raise NotImplementedError


def part_inventory() -> dict:
    """Step 0: `inventory`'s tables to results/E200_diagnostic_odors_pn_stage/inventory_*.csv and inventory.json, and
    the open points it finds (OPEN_POINTS, the lock's draft)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock

def lock_contents(inv: Optional[Mapping] = None) -> dict:
    """Every definition the entry fixes, step 0's inventory, the open points and the settings, the readings, the
    tolerance of Part I, the outcomes and the stop rules."""
    raise NotImplementedError


def write_lock() -> dict:
    """The lock to experiments/E200_lock.json and results/.../lock.json, the same bytes; 'status' is 'draft' while
    open points remain, 'final' otherwise."""
    raise NotImplementedError


def require_lock(final: bool = True) -> dict:
    """The committed lock (PermissionError unless committed, unchanged and, if `final`, final)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the recordings (after the lock)

def recorded_panel(stage: str, panel: str, units: str = 'noise') -> Dict[str, pd.DataFrame]:
    """Per fly, glomeruli x the panel's odors (with concentrations) of trial means, in the lock's units ('noise':
    E134's trial-noise SD, over the fly's trials of both panels as the lock fixes; 'dff'). Refuses before the final
    lock."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# step R: readability

def half_error(pred: Sequence[pd.DataFrame], target: Sequence[pd.DataFrame], **kw) -> float:
    """One half of the flies' mean view as the prediction for the other half, in the other half's one-fly units
    (strength by odor; kcq.population_fit's views)."""
    raise NotImplementedError


def responding_odors(tables: Mapping[str, pd.DataFrame], criterion: float, min_flies: int = READABLE_MIN_FLIES) -> List[str]:
    """The odors with a response (any glomerulus at or above `criterion`) in at least `min_flies` flies."""
    raise NotImplementedError


def readable(half_errors: Sequence[float], n_responding: int, order_agreement: Optional[float] = None) -> dict:
    """The entry's "readable": every half-as-prediction error under READABLE_HALF_MAX, at least READABLE_MIN_ODORS
    responding odors, and (once step 1 is run) the halves' order of the settings agreeing at READABLE_ORDER_MIN or
    more; returns each test and the verdict."""
    raise NotImplementedError


def part_readability() -> dict:
    """Step R on the diagnostics at both stages (no model): readability.json and readability_*.csv."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# Part I: the identity on megamat's rows

def identity_check(values: Mapping[str, float], record: Mapping[str, float], tol: float) -> dict:
    """Each value against its record: the absolute difference, within `tol` or not, and 'passed' for all."""
    raise NotImplementedError


def part_identity() -> dict:
    """Part I: megamat's rows through this path against E135's step 1 and the family's and fitted model's PN-dendrite
    values of record (identity.json)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the model's input and the settings

def diagnostic_input() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """The model's input for the diagnostics by E98's path (the megamat session's diagnostics columns of olfsysm's
    megamat_mean_est_spike_deltas.csv, on the input's glomeruli), and a table of which odors it covers."""
    raise NotImplementedError


def settings() -> List[dict]:
    """The entry's settings: name, pn_inhadd, pn_inhsc (or the rung), and their sources."""
    raise NotImplementedError


def pn_stage(setting: Mapping, orn: pd.DataFrame, pulse: str):
    """The PN stage alone (E135's `PNStage`) at `setting` on `orn` at `pulse`; returns PN rates, glomeruli x odors, in
    the dendrites' reading of record."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# steps 1 and 2, and the outcomes

def nearer(err_a: Mapping[str, float], err_b: Mapping[str, float], spread: float) -> str:
    """The entry's "nearer": 'a' if a is lower than b by more than `spread` against both halves, 'b' likewise, else
    'near_tie' (halves that disagree, or within the spread)."""
    raise NotImplementedError


def part_step1() -> dict:
    raise NotImplementedError


def part_step2() -> dict:
    raise NotImplementedError


def outcome_letters(rec: Mapping) -> dict:
    """(z), (a), (b), (c): the first that applies; (d) and (e) beside."""
    raise NotImplementedError


def part_score() -> dict:
    raise NotImplementedError


PARTS: Tuple[str, ...] = ('inventory', 'lock', 'readability', 'identity', 'step1', 'step2', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    a = ap.parse_args(argv)
    {'inventory': part_inventory, 'lock': write_lock, 'readability': part_readability, 'identity': part_identity,
     'step1': part_step1, 'step2': part_step2, 'score': part_score}[a.part]()


if __name__ == '__main__':
    main()

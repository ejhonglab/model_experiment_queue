#!/usr/bin/env python3
"""E203, what the held-out panels' costs at megamat's falls rest on: the control mixtures read in megamat's units and by
the session's order, at every setting since the stage fit whose class they decide (experiment_priorities.md, E203;
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 20:56; the planner's text in
notes/E203_entry_planner.md; moved in and claimed by viki 2026-12-21 21:17; code by viki's Opus code subagent).

STUB (interface first): signatures, docstrings and the entry's definitions as constants; bodies raise
NotImplementedError until the code lands in the following commits.

No simulation, no fit and no search: the recordings and the saved runs only; no class, reading, bar or yardstick of
record changes. Reused unchanged: E137's readings, units, trial noise and model reader (`experiments.E137_heldout_readings`),
E175's reading of the somata at the flies' pulses, E201's loader and resamples, E168's allowance, E197's entry
arithmetic, E181's and E198's registrations and classes of record.

Definitions (the entry's; fixed in experiments/E203_lock.json before any error under a reading other than the one of
record is read; OPEN_POINTS list what the entry leaves open):
- the settings: every setting since the stage fit with saved control-mixture runs on all eight wirings whose class of
  record names the control mixtures as paying, as a near-tie or as kept by a setting that holds, with the family and
  the fitted model at each pulse (MAX_SETTINGS at most; step 0 lists them);
- the readings (READINGS): of record 'as_uploaded' (each stimulus's first block, Remy's session z); "in megamat's
  units" 'components_first_block' in 'noise' (E137's); beside 'first_presentations', 'components_second_block',
  'components_both_blocks' (E137's, in 'noise');
- the model's side: as E137 reads a model under each reading (that reading's curve, criterion and trial noise); at the
  flies' pulses the somata as spike counts (E175's reading);
- the spread: per reading and pulse, the SD of the family's error over its eight wirings;
- "worse": above the family's by more than the spread, on T and on the eight wirings; "returns": worse under both
  readings; "turns": worse as uploaded and not above the family's in megamat's units, on T and on the eight wirings;
  anything between a near-tie; "firmly": on CLASS_SHARE (0.8) or more of E201's resamples of the panel's four flies;
- "the two units order the settings alike": Spearman's ρ of the settings' changes from the family between the two
  readings at ORDER_LEVEL (0.8) or more (rule 2's statistic and level);
- leads, named as such (rule 4): one stimulus's two strength entries put at the family's values (E197's arithmetic);
  the five components alone and the three dilutions alone; the mixtures over the components; the rise with E168's
  allowance.

Design (CLI `--part`):
- step0: the inventory of saved runs and the settings list; no error read (inventory.csv, settings.csv);
- lock: experiments/E203_lock.json and results/E203_guard_readings/lock.json, the same bytes; commit the copy first;
- stepI: the identities and the stop rule (step_i.json): as uploaded E181's and E198's control-mixture errors on every
  wiring within IDENTITY_TOL, E201's three shares within E201_SHARE_TOL; in megamat's units E137's family values from the
  same saved runs (E137_FAMILY); if either fails, outcome (z) and it stops;
- m: per setting, wiring and reading the error, its change from the family's, its class and its share over the
  resamples; the order of the settings under the two readings (part_m.csv, part_m_order.json);
- e: the leads (part_e_entries.csv, part_e_subpanels.csv, part_e_rise.csv);
- score: the letters (score.json): the first of (z), (a), (b), (c) that applies; (d) to (h) beside.

Parts A and V (experiments/E203_other_panels.py; disco's Opus, from this stub and the lock). That module provides
`part_a(lock, log=print) -> pd.DataFrame` and `part_v(lock, log=print) -> pd.DataFrame`, writing
results/E203_guard_readings/part_a.csv and part_v.csv through this module's `write_csv`, one row per (setting, panel,
condition, wiring) with the columns OTHER_PANEL_COLUMNS: the APL16 somata on the 13 odors at matched concentrations
(APL16_MATCHED_ODORS; with APL on and off) and validation2's sets i and j on their own odors, a scale per fly (E199's
reader), for SETTINGS_3141 against the family at the flies' pulses, each panel with its own spread (`spread_of` over the
family's eight wirings). It uses from here: `require_lock`, `settings_at_3141`, `setting_by_name`, `spread_of`,
`compare`, `is_worse`, `firmly`, `results_dir`, `write_csv`, T_WIRINGS, ALL_WIRINGS. The score reads both files through
`other_panels_rows` and `other_panel_letters`: (f) the APL16 somata's cost does not return on the 13 matched odors
(a setting worse as uploaded on 'apl16/apl16/on' or '/off' of record and not `is_worse` on the matched odors), (g)
validation2's cost does not return on sets i and j (worse of record and not `is_worse` on either set).

Holds (CLAUDE.md, the entry): no simulation, no model run, no olfsysm change; nothing fitted, searched or chosen; no
class of record changes; only Pratyush's hemibrain (the family's eight wirings); Remy's processed data without the
bouton fly 2022-10-21 fly02 (E134's lock); Remy's per-trial mixture files as E137's lock holds them; only Yang's
processed products; the mixtures read, never in a loss.

Concentrations: megamat at 10^-3; the control mixtures' components as uploaded (2h at 10^-5, fur at 10^-4 among them).
Part A reads the APL16 somata without paa, euc and -aPine, whose model input is the ORN data within 1 log10 unit of the
flies' concentrations (H.APPROX_CONC_NOTE); every other APL16 number involves them.

Usage (from the repository root, with -m; a few threads, under nice):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E203_guard_readings --part step0
    ./venv/bin/python -u -m experiments.E203_guard_readings --part lock     # then commit the copy
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E203_guard_readings \\
        --part stepI|m|e|score
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E203_guard_readings'
SCRIPT = 'experiments/E203_guard_readings.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E203_lock.json'
CANONICAL_NAME = "what the held-out panels' costs at megamat's falls rest on"
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 20:56'
PLAN_NOTE = 'notes/E203_entry_planner.md'
ENTRY = ("experiment_priorities.md item E203 (" + PLAN_NOTE + "; planned by " + PLANNER + "; moved in by viki "
         "2026-12-21 21:17 as last, under the idle-host rule; claimed by viki 2026-12-21 21:17)")
# test hooks: {'results': ..., 'local': ...} replace the folders
DIRS: Dict[str, Path] = {}

E137 = 'E137_heldout_readings'
E168 = 'E168_mixture_dilution_rise'
E175 = 'E175_flies_pulse_stages'
E181 = 'E181_bound_and_depletion_terms'
E197 = 'E197_gate_room'
E198 = 'E198_pulse_bar_panels'
E199 = 'E199_spike_drive_refit'
E201 = 'E201_pulse_falls_fly_sampling'

FLIES, HALF = 'flies', 'half'
PULSES: Tuple[str, ...] = (FLIES, HALF)
SUFFIX: Dict[str, str] = {FLIES: 'flies', HALF: '0.5s'}
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
ALL_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')
CMIX = 'cmix'
CMIX_KEY = 'mixtures/cmix/on'
CMIX_COMPONENTS: Tuple[str, ...] = ('ms', 'va', 'fur', '2h', '1o3ol')
CMIX_DILUTIONS: Tuple[str, ...] = ('cmix-2', 'cmix-1', 'cmix0')

# the readings (E137's names): of record, in megamat's units, and beside
READING_OF_RECORD = 'as_uploaded'
READING_MEGAMAT = 'components_first_block'
READINGS_BESIDE: Tuple[str, ...] = ('first_presentations', 'components_second_block', 'components_both_blocks')
READINGS: Tuple[str, ...] = (READING_OF_RECORD, READING_MEGAMAT) + READINGS_BESIDE
# each reading's units (E137's PRIMARY_UNITS)
READING_UNITS: Dict[str, str] = {READING_OF_RECORD: 'z', READING_MEGAMAT: 'noise',
                                 **{r: 'noise' for r in READINGS_BESIDE}}

MAX_SETTINGS = 30
CLASS_SHARE = 0.8          # "firmly": on 0.8 or more of E201's resamples of the panel's four flies
ORDER_LEVEL = 0.8          # "the two units order the settings alike": Spearman's rho at 0.8 or more (rule 2)
IDENTITY_TOL = 0.0005      # step I: E181's and E198's control-mixture errors on every wiring
E201_SHARE_TOL = 0.005     # step I: E201's shares (E201's STEP0_TOL, E182's SHARE_TOL)

CELL = 'BK-a3141-g1'
# step I: E201's three shares of the control mixtures worse than the family's (panel_costs.csv, strength)
E201_SHARES: Dict[str, float] = {f'{CELL}-dep0.01@flies': 0.945, f'{CELL}-dep0.03@flies': 0.872,
                                 f'{CELL}-a500t@flies': 1.000}
# step I: E137's family values in megamat's units (the planner's quotes; the lock records the exact source values)
E137_FAMILY: Dict[str, float] = {'components_first_block': 0.45, 'components_second_block': 0.32}
# parts A and V: the four settings at 3141
SETTINGS_3141: Tuple[str, ...] = (f'{CELL}@flies', f'{CELL}-dep0.01@flies', f'{CELL}-dep0.03@flies',
                                  f'{CELL}-a500t@flies')
DEPLETION_003 = f'{CELL}-dep0.03@flies'
APL16_UNMATCHED: Tuple[str, ...] = ('paa', 'euc', '-aPine')
APL16_MATCHED_ODORS: Tuple[str, ...] = ('2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol', '1-6ol',
                                        'ms', 'B-myr')
OTHER_PANEL_COLUMNS: Tuple[str, ...] = ('part', 'setting', 'pulse', 'panel', 'condition', 'odors', 'wiring', 'error',
                                        'family_error', 'change', 'spread', 'of_record_worse')

# the classes (the entry's words)
WORSE, NOT_WORSE = 'worse', 'not worse'
RETURNS, TURNS, NEAR_TIE = 'returns', 'turns', 'near-tie'
NOT_PAYING = 'not worse as uploaded'

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 12). It stops.',
    'a': ("The guard returns: every class the control mixtures decide returns in megamat's units, and the two units "
          'order the settings alike (1 in 2).'),
    'b': ("The largest fall's class turns: in megamat's units the control mixtures do not pay at the depletion at 0.03 "
          'at the cell (1 in 6).'),
    'c': 'Neither: near-ties, or the units order the settings differently (1 in 4).',
    'd': "One stimulus's entries carry the depletion at 0.03's cost (1 in 2).",
    'e': "At the depletion at 0.01 or at accommodation the control mixtures' cost turns (1 in 3).",
    'f': 'Their cost at the APL16 somata does not return on the 13 matched odors (1 in 5).',
    'g': 'Their cost at validation2 does not return on sets i and j (1 in 3).',
    'h': 'Another class of record since the stage fit turns (1 in 3).',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
BESIDE_OUTCOMES: Tuple[str, ...] = ('d', 'e', 'f', 'g', 'h')
STOP_RULE = ("step I: if E181's and E198's control-mixture errors do not return within IDENTITY_TOL on every wiring, or "
             "E201's three shares within E201_SHARE_TOL, or E137's family values in megamat's units, outcome (z), and it "
             "stops")
# filled with the draft lock (step 0)
OPEN_POINTS: Tuple[dict, ...] = ()


@dataclass(frozen=True)
class Setting:
    """One setting read on the control mixtures.

    Attributes:
        name: '<arm>@flies' or '<arm>@0.5s'.
        pulse: FLIES or HALF.
        source: the experiment whose class of record (or registration) the setting has.
        arm: its name in the source's runs.
        loader: how its saved runs are found ('e175' E175's runner's layout; 'e136' E136's / E134's registered reads;
            other loaders as step 0 finds them).
        role: 'reference' (the family or the fitted model at the pulse), or how the class of record names the control
            mixtures ('pays', 'near-tie', 'kept by a hold').
        cls: the class of record, in words.
        source_file: the file the class of record is read from.
    """
    name: str
    pulse: str
    source: str
    arm: str
    loader: str
    role: str
    cls: str = ''
    source_file: str = ''
    extra: Tuple[Tuple[str, str], ...] = field(default=())


# ---------------------------------------------------------------------------
# folders and files

def results_dir() -> Path:
    """<shared>/results/E203_guard_readings/ (created)."""
    raise NotImplementedError


def local_dir(part: str = '') -> Path:
    """outputs/E203_guard_readings/[<part>/] (created)."""
    raise NotImplementedError


def lock_path() -> Path:
    """results/E203_guard_readings/lock.json."""
    raise NotImplementedError


def write_csv(df: pd.DataFrame, name: str) -> Path:
    """A table to results/E203_guard_readings/<name>, written atomically."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# step 0: the settings and the inventory (no error read)

def candidate_settings() -> List[Setting]:
    """Every setting since the stage fit whose class of record reads the control mixtures (E176, E177, E178, E181,
    E192, E193, E195, E198 and the references), before the filter."""
    raise NotImplementedError


def cmix_role(record: Mapping) -> Optional[str]:
    """How one class record names the control mixtures (pure): 'pays' (worse beyond the spread), 'near-tie', 'kept by
    a hold' (the setting holds with them read), or None (not read, or not deciding)."""
    raise NotImplementedError


def select_settings(candidates: Sequence[Setting], inventory: pd.DataFrame) -> List[Setting]:
    """The entry's filter (pure): the candidates with a role, with saved control-mixture runs on all eight wirings, plus
    the references at each pulse; MAX_SETTINGS at most (ValueError above)."""
    raise NotImplementedError


def load_setting_run(s: Setting, wiring: str):
    """A setting's saved control-mixture run on one wiring (None if absent)."""
    raise NotImplementedError


def inventory(log=print) -> pd.DataFrame:
    """Step 0: per candidate setting and wiring, whether its saved mixture run exists and is complete, its files and
    their digest. No error is read."""
    raise NotImplementedError


def settings_from_lock(lock: Mapping) -> List[Setting]:
    """The lock's settings, in its order."""
    raise NotImplementedError


def setting_names(lock: Optional[Mapping] = None, pulse: Optional[str] = None) -> List[str]:
    """The settings' names (of one pulse), in the lock's order."""
    raise NotImplementedError


def setting_by_name(name: str, lock: Optional[Mapping] = None) -> Setting:
    raise NotImplementedError


def settings_at_3141(lock: Optional[Mapping] = None) -> List[Setting]:
    """Parts A and V: the four settings at 3141 (SETTINGS_3141), as the lock holds them."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock

def lock_contents(log=print) -> dict:
    """The draft lock: the definitions, the settings, readings, wirings, tolerances, step I's targets, the outcomes,
    the open points, the inventory and every input's sha256. No error under a reading other than the one of record is
    read."""
    raise NotImplementedError


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E203_lock.json, the same bytes)."""
    raise NotImplementedError


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock, its sha256 its contents', its inputs unchanged and the code's constants the lock's."""
    raise NotImplementedError


def check_lock_constants(lock: Mapping) -> None:
    """The code's readings, wirings, tolerances, thresholds and step I's targets are the lock's (ValueError)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the classes (pure; planted numbers in the tests)

def spread_of(family: Mapping[str, float], wirings: Sequence[str] = ALL_WIRINGS) -> float:
    """The spread: the SD of the family's error over its eight wirings."""
    raise NotImplementedError


def compare(arm: Mapping[str, float], family: Mapping[str, float], wirings: Sequence[str]) -> Optional[dict]:
    """The per-wiring changes from the family over `wirings`, their mean (None when a wiring is missing)."""
    raise NotImplementedError


def is_worse(arm: Mapping[str, float], family: Mapping[str, float], spread: float) -> bool:
    """"Worse": the mean change from the family above the spread on T and on the eight wirings."""
    raise NotImplementedError


def is_above(arm: Mapping[str, float], family: Mapping[str, float]) -> bool:
    """Above the family's (any amount) on T and on the eight wirings."""
    raise NotImplementedError


def class_pair(uploaded_worse: bool, megamat_worse: bool, megamat_above: bool) -> str:
    """'returns' (worse under both), 'turns' (worse as uploaded, not above in megamat's units), 'near-tie' (anything
    between), or NOT_PAYING (not worse as uploaded)."""
    raise NotImplementedError


def firmly(share: float) -> bool:
    """On CLASS_SHARE or more of the resamples."""
    raise NotImplementedError


def order_alike(a: Mapping[str, float], b: Mapping[str, float]) -> Tuple[float, bool]:
    """Spearman's rho of the settings' changes under two readings, and whether it is at ORDER_LEVEL or more."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the flies and the model under a reading

def flies_reading(reading: str, units: Optional[str] = None, odors: Optional[Sequence[str]] = None):
    """The control mixtures' flies under a reading (E137's `fly_reference`): (Population, TrialNoise, flies'
    populations, FlyReference)."""
    raise NotImplementedError


def read_model(runs: Sequence, pulse: str, flies, noise) -> list:
    """The KC somata of saved runs on the control mixtures under a reading: E137's model reader (curve on the reading's
    flies, its criterion, its trial noise), with E175's reading at the flies' pulses."""
    raise NotImplementedError


def setting_errors(s: Setting, reading: str, lock: Mapping, odors: Optional[Sequence[str]] = None) -> Dict[str, float]:
    """Per wiring, a setting's control-mixture error on strength by odor under a reading."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the parts

def part_step0(log=print) -> dict:
    """Step 0: the inventory and the settings list (inventory.csv, settings.csv, step0.json). No error read."""
    raise NotImplementedError


def part_step_i(log=print) -> dict:
    """Step I: the identities and the stop rule (step_i.json, step_i.csv)."""
    raise NotImplementedError


def part_m(log=print) -> pd.DataFrame:
    """Part M: per setting, wiring and reading the error, its change, its class and its share over the resamples; the
    order of the settings under the two readings."""
    raise NotImplementedError


def part_e(log=print) -> dict:
    """Part E, leads only: entries at the family's values, the two sub-panels, the ratio and the rise."""
    raise NotImplementedError


def other_panels_rows() -> Optional[pd.DataFrame]:
    """Parts A and V's rows (part_a.csv, part_v.csv) where written, else None."""
    raise NotImplementedError


def other_panel_letters(rows: Optional[pd.DataFrame]) -> Dict[str, Optional[bool]]:
    """(f) and (g) from parts A and V's rows (None where not read)."""
    raise NotImplementedError


def outcome_letters(identity_ok: bool, m: Optional[pd.DataFrame], order: Optional[Mapping],
                    e: Optional[Mapping] = None, other: Optional[Mapping] = None) -> dict:
    """The letters: the first of (z), (a), (b), (c) that applies; (d) to (h) beside."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The score (score.json)."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=['step0', 'lock', 'stepI', 'm', 'e', 'score'])
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()

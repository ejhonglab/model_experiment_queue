#!/usr/bin/env python3
"""E203, parts A and V, beside: the APL16 somata on the 13 odors at matched concentrations and validation2's sets i and
j on their own odors, for the four settings at 3141 against the family at the flies' pulses (experiment_priorities.md,
E203, "Definitions": "The other panels, for the four settings at 3141"; Design, parts A and V; outcomes (f) and (g);
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-21 20:56; the planner's text in
notes/E203_entry_planner.md; parts A and V taken by disco 2026-12-21 21:24; code by disco's Opus code subagent).

STUB (interface first): signatures and docstrings; bodies raise NotImplementedError until the code lands in the
following commit.

Saved runs only: no simulation, no fit, no search and no model run. The interface is experiments/E203_guard_readings.py's
(viki's; its docstring, "Parts A and V"): `part_a(lock, log=print)` and `part_v(lock, log=print)` write
results/E203_guard_readings/part_a.csv and part_v.csv through its `write_csv`, one row per (setting, panel, condition,
wiring) with its OTHER_PANEL_COLUMNS. Both refuse to run unless its `require_lock` returns a committed lock: no error
under a reading other than the one of record is read before E203's lock is committed.

The saved runs (`SOURCES`): the APL16 input at 2 s and validation2 at 3 s, on the eight wirings, as E181's and E198's
registrations hold them with E136's score functions: the family at the flies' pulses 'E175:family@record' (E175's
archive), the cell at 3141 'E178:BK-a3141-g1@record' (E178's), its depletions at 0.01 and 0.03
'E181:BK-a3141-g1-dep0.01@record' and '...-dep0.03@record' (E181's), and its accommodation
'E198:BK-a3141-g1-a500t@record' (E198's part P on S and the panels, E181's step 1 on T; E198's `load_arm_run`).

Part A, the APL16 somata on the 13 odors at matched concentrations (APL16_MATCHED_ODORS: megamat's 12 and B-myr; paa,
euc and -aPine left out), with APL on and with APL off: each run's KC somata read as E136's `score_panels` reads them
(kcq.stage_readings' `read_run` with E134's lock, the flies' FlyCache and E136's seed index of the wiring: the curve,
the criterion and the trial noise of record), then the flies' reference and the model's views on the 13 odors only
(kcq.population_fit's `fly_reference` and `wirings_as_flies`, strength by odor, the measure in force); the same reads on
the 16 odors of record must return E181's and E198's score_panels.csv errors within RECORD_TOL on every wiring, or it
stops (an error of the path).

Part V, validation2's sets i and j on their own odors (E151's SETS_OF_FLIES), each by E199's reader (`set_reading`:
E151's `read_population` with the set's flies, `set_reference` of the set on its own odors, the strength view's error;
E193's `sets_ij` form), the setting against the family on the eight wirings.

Both: per setting, panel and condition, each wiring's error, the family's on the same wiring, the change, the spread
(`spread_of` of the family's errors over its eight wirings under the same reading) and whether the setting is worse of
record there (`of_record_worse`: `is_worse` of its errors of record against the family's, with the family's spread of
record, from E181's and E198's score_panels.csv on the measure: 'apl16/apl16/on' and '/off' for part A,
'validation2/validation2/on' for part V). The score reads both files through `other_panels_rows` and
`other_panel_letters`: (f) a setting worse of record on 'apl16/apl16/on' or '/off' and not `is_worse` on the matched
odors; (g) worse of record on validation2 and not `is_worse` on either set.

Concentrations: part A reads the APL16 somata without paa, euc and -aPine, whose model input is the ORN data within 1
log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE); the APL16 numbers of record involve them. Validation2's
odors are at the lab's concentrations.

Usage (from the repository root, with -m; once E203's lock is committed):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E203_other_panels --part a
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E203_other_panels --part v
    ./venv/bin/python -u -m experiments.E203_other_panels --part list      # the saved runs' folders; no error read
"""
from __future__ import annotations

import argparse
from collections import namedtuple
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from experiments import E203_guard_readings as G
from kcq import harness as H

SCRIPT = 'experiments/E203_other_panels.py'
PART_A, PART_V = 'A', 'V'
PART_FILES: Dict[str, str] = {PART_A: 'part_a.csv', PART_V: 'part_v.csv'}
PROVENANCE_FILES: Dict[str, str] = {PART_A: 'part_a.json', PART_V: 'part_v.json'}
COLUMNS: Tuple[str, ...] = G.OTHER_PANEL_COLUMNS
# test hooks: {'results_<experiment>': ...} replace another experiment's results folder (the score_panels.csv of record)
DIRS: Dict[str, Path] = {}

SOMA = 'kc_soma'
APL16 = 'apl16'
APL16_CONDITIONS: Tuple[str, ...] = ('on', 'off')
V2 = 'validation2'
V2_CONDITION = 'on'
V2_SETS: Tuple[str, ...] = ('i', 'j')
# the panel column of part V's rows: each set its own panel, so that a row is one (setting, panel, condition, wiring)
V2_PANELS: Dict[str, str] = {s: f'{V2}_set_{s}' for s in V2_SETS}
ODOR_SEP = '|'
MATCHED = 'matched'            # part A's reading: the 13 odors at matched concentrations
OF_RECORD = 'record'           # the 16 odors of record (the identity against E181's and E198's score_panels.csv)
RECORD_TOL = G.IDENTITY_TOL    # 0.0005: the errors of record returned on every wiring (step I's tolerance)
# the keys of record (E136's '<input>/<panel>/<condition>'), per part and (panel, condition) of its rows
RECORD_KEYS: Dict[str, Tuple[str, str, str]] = {'apl16/on': (APL16, APL16, 'on'), 'apl16/off': (APL16, APL16, 'off'),
                                                V2: (V2, V2, V2_CONDITION)}
RECORD_FILES: Tuple[Tuple[str, str], ...] = (('E181_bound_and_depletion_terms', 'score_panels.csv'),
                                             ('E198_pulse_bar_panels', 'score_panels.csv'))
RECORD_VIEWS = 'strength'      # score_panels' 'views' on the measure in force (E139's strength by odor)

# the saved runs: per setting (and the family), its name registered with E136's score functions, its arm in the runs'
# tags, and the experiments whose read folders hold its runs, in the order searched
Source = namedtuple('Source', 'registered arm experiments')
FAMILY = 'family@flies'
ACCOM_ARM = f'{G.CELL}-a500t'
SOURCES: Dict[str, Source] = {
    FAMILY: Source('E175:family@record', 'family', ('E175_flies_pulse_stages',)),
    f'{G.CELL}@flies': Source(f'E178:{G.CELL}@record', G.CELL, ('E178_additive_term_pulses',)),
    f'{G.CELL}-dep0.01@flies': Source(f'E181:{G.CELL}-dep0.01@record', f'{G.CELL}-dep0.01',
                                      ('E181_bound_and_depletion_terms',)),
    f'{G.CELL}-dep0.03@flies': Source(f'E181:{G.CELL}-dep0.03@record', f'{G.CELL}-dep0.03',
                                      ('E181_bound_and_depletion_terms',)),
    f'{G.CELL}-a500t@flies': Source(f'E198:{ACCOM_ARM}@record', ACCOM_ARM,
                                    ('E198_pulse_bar_panels', 'E181_bound_and_depletion_terms')),
}
PANELS_READ: Tuple[str, ...] = (APL16, V2)


# ---------------------------------------------------------------------------
# the lock and the settings

def check_lock(lock: Optional[Mapping]) -> dict:
    """The committed lock (`G.require_lock`), refusing (PermissionError) a `lock` that is not it; whatever
    `require_lock` raises is raised."""
    raise NotImplementedError


def settings_read(lock: Mapping, log=print) -> List['G.Setting']:
    """The settings at 3141 as the lock holds them (`G.settings_at_3141`), each one of SOURCES; those of SETTINGS_3141
    the lock lacks are logged and not read; ValueError if none is left or one is not in SOURCES."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the saved runs (no error read)

def read_dirs(experiments: Sequence[str]) -> List[Path]:
    """The read folders of the experiments, in order: each one's outputs/<experiment>/read/ (this checkout's), then the
    model-output archive's data/model_outputs/<experiment>/read/."""
    raise NotImplementedError


def run_tag(arm: str, panel: str, wiring: str) -> str:
    """E175's tag of a saved read, '<arm>_<panel>_<wiring>'."""
    raise NotImplementedError


def run_inventory(names: Optional[Sequence[str]] = None, panels: Sequence[str] = PANELS_READ,
                  wirings: Sequence[str] = G.ALL_WIRINGS) -> pd.DataFrame:
    """Per name (default the family and the four settings), panel and wiring, the saved run's tag and the folder that
    holds it ('' if none), as the registered loaders find them (the first of `read_dirs` with '<tag>_run.json'). No run
    is loaded and no error read."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the errors of record (E181's and E198's score_panels.csv)

def record_table() -> pd.DataFrame:
    """E181's and E198's score_panels.csv rows on the measure (views RECORD_VIEWS) at the flies' pulses, on the eight
    wirings."""
    raise NotImplementedError


def record_errors(table: pd.DataFrame, registered: str, key: Tuple[str, str, str]) -> Dict[str, float]:
    """A registered name's errors of record per wiring on one (input, panel, condition) (pure; {} if none)."""
    raise NotImplementedError


def worse_of_record(arm: Mapping[str, float], family: Mapping[str, float]) -> bool:
    """`G.is_worse` of a setting's errors of record against the family's, with the family's spread of record
    (`G.spread_of` over its eight wirings); ValueError when a wiring is missing (`G.compare` None)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# part A: the APL16 somata on the matched odors

def matched_odors(model_odors: Sequence[str], fly_odors: Sequence[str]) -> List[str]:
    """The odors part A reads (pure): the model's, in its order, that the flies have and that are APL16_MATCHED_ODORS;
    ValueError unless they are all 13."""
    raise NotImplementedError


def panel_errors(pops: Mapping[str, object], fly_pops: Sequence[object], odors: Sequence[str], edges,
                 parts: Optional[Sequence[str]]) -> Dict[str, float]:
    """Per wiring (the keys of `pops`, the model's populations) its population error against the flies on `odors`
    (pure): kcq.population_fit's `fly_reference(fly_pops, odors, edges, parts)` and `wirings_as_flies`, as E136's
    `score_panels` reads a held-out panel."""
    raise NotImplementedError


def apl16_populations(F, registered: str, cache, lock134: Mapping, wirings: Sequence[str] = G.ALL_WIRINGS
                      ) -> Dict[str, Dict[str, object]]:
    """Per condition ('on', 'off') and wiring, a registered name's APL16 KC somata as E136's `score_panels` reads them
    (`F.load_read`, kcq.stage_readings' `read_run` with E134's lock, `cache` and E136's seed index of the wiring);
    FileNotFoundError naming a missing run."""
    raise NotImplementedError


def apl16_flies(cache, condition: str) -> Tuple[List[object], List[str]]:
    """The APL16 flies of one condition and their odors, as E136's `score_panels` reads them (E134's
    `fly_side_read`)."""
    raise NotImplementedError


def apl16_errors(F, registered: str, cache, lock134: Mapping, parts: Optional[Sequence[str]],
                 wirings: Sequence[str] = G.ALL_WIRINGS) -> Dict[Tuple[str, str], dict]:
    """Per (condition, reading) a registered name's APL16 errors per wiring ('errors') and the odors read ('odors'):
    the 16 odors of record (OF_RECORD) and the 13 matched odors (MATCHED)."""
    raise NotImplementedError


def record_check(mine: Mapping[str, Mapping[str, float]], record: Mapping[str, Mapping[str, float]],
                 tol: float = RECORD_TOL) -> dict:
    """The errors on the 16 odors of record against E181's and E198's (pure): per '<name> <condition>' the largest
    absolute difference over the wirings; 'ok' False where one is beyond `tol` or a wiring is missing."""
    raise NotImplementedError


def part_a(lock: Optional[Mapping], log=print) -> pd.DataFrame:
    """Part A (refuses unless `check_lock` passes): the four settings at 3141 and the family on the APL16 input, the
    KC somata on the 13 matched odors with APL on and off, after the identity on the 16 odors of record (RuntimeError
    if it fails); part_a.csv (OTHER_PANEL_COLUMNS) and part_a.json (provenance)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# part V: validation2's sets i and j

def set_reading(runs: Mapping[str, object], family_runs: Mapping[str, object], set_name: str,
                wirings: Sequence[str] = G.ALL_WIRINGS) -> dict:
    """E199's reader of set i or j, unchanged (`E199.set_reading`): per wiring the setting's ('arm') and the family's
    ('base') strength errors against the set's flies on its own odors, or {'dropped': why}."""
    raise NotImplementedError


def set_odors(set_name: str) -> List[str]:
    """A set's own odors in validation2's order (E151's `reading_odors`)."""
    raise NotImplementedError


def v2_runs(F, registered: str, wirings: Sequence[str] = G.ALL_WIRINGS) -> Dict[str, object]:
    """A registered name's validation2 runs per wiring (`F.load_read`); FileNotFoundError naming a missing run."""
    raise NotImplementedError


def part_v(lock: Optional[Mapping], log=print) -> pd.DataFrame:
    """Part V (refuses unless `check_lock` passes): the four settings at 3141 against the family on validation2's sets
    i and j, each on its own odors by E199's reader; part_v.csv (OTHER_PANEL_COLUMNS) and part_v.json (provenance)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the rows

def panel_rows(part: str, setting: 'G.Setting', panel: str, condition: str, odors: Sequence[str],
               errors: Mapping[str, float], family: Mapping[str, float], of_record_worse: bool,
               wirings: Sequence[str] = G.ALL_WIRINGS) -> List[dict]:
    """One row per wiring (pure; OTHER_PANEL_COLUMNS): the error, the family's, the change (the setting's less the
    family's), the spread (`G.spread_of` of the family's errors over the eight wirings) and `of_record_worse`."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=['a', 'v', 'list'])
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E178, the antennal lobe's additive term read again at the flies' pulse: the ladder's cells past 1000 at megamat's
3 s pulse, beside their half-second values (experiment_priorities.md, E178; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-12 03:48; notes/new_directions_2026-12-12.md; moved by hal on Tom's words of
2026-12-10 11:20; claimed by hal 2026-12-12 04:12; code by hal's Opus code subagent). Reads at fixed values named
beforehand: no fit, no search, no olfsysm change (pn_inhadd and pn_inhsc are options).

Definitions (the lock, experiments/E178_lock.json, committed before any read; `lock_contents`):
- the cells (CELLS): six of E174's, by its names and coordinates (its lock's `Cell.z`): the family's calyx at the
  additive terms 3141 and 10,000 at the PN gain x1 (F_a3141_g1, F_a10000_g1), the fitted model's calyx at 3141 and
  10,000 at x0.36 and x1 (BK_a3141_g0p36, BK_a3141_g1, BK_a10000_g0p36, BK_a10000_g1); each an arm of E175's runner
  ('F-a3141-g1', `arm_name`; its base E175's base of the same calyx, CALYX_BASE, whose E136 arm, A1, and claw reader
  the read runs) at the cell's coordinates;
- the pulse, the windows, the hold and the readings: E175's (its lock and rulings): megamat at 3 s, validation2 and the
  mixtures at 3 s, the APL16 input at 2 s, each simulated to 0.25 s after it; the PN dendrites over 0 s to the pulse's
  end, the boutons and claws over 0.5 to 3 s (at 2 s, 0.5 to 2 s), the somata the spike counts; E139's hold of both
  response rates at the panel's operating point (E175's `simulate_read`, `read`);
- the half-second values: E174's reads of the same cells (its score_megamat.csv of record, on each wiring against the
  held-out half; the lock holds them); the references at the pulse: E175's reads of the family, the family's calyx at
  1000 and the fitted model (REFERENCES), re-scored here; their costs of the pulse (the mean over T of the pulse's
  megamat stage error less the half-second one, E175's score of record) in the lock.

Parts (CLI `--part`):
- lock (no simulation): experiments/E178_lock.json and results/.../lock.json, the same bytes, its content sha256 by
  E168's rule (E175's `_lock_sha`); commit the copy before part I;
- step0 (no mushroom-body simulation, design item 1): the PN stage alone at the 3 s pulse in E135's numpy port of
  olfsysm's ORN, LN and PN layers (`PNStage`, built and checked against olfsysm by E135's `family_stage` on the real
  wiring at the 3 s pulse's timing), at the terms of STEP0_TERMS by the gains of STEP0_GAINS; the PN dendrites over 0 to
  0.5, 0 to 2 and 0 to 3 s (STEP0_WINDOWS) scored as E175 scores them (E136's StageLoss on the eight wirings' seed
  indices, against the held-out half, the fit half and all flies, strength by odor); E175's saved PN windows of the
  three bases returned within WINDOW_TOL on every wiring; it describes and names nothing (step0*.csv, step0.json);
- identity (part I, design item 2): on P3, at 0.5 s the new path returns E174's megamat runs of F_a3141_g1 and
  BK_a3141_g1, and at 3 s E175's megamat reads of its calyx1000 (through this path's F_a1000_g1, E174's coordinates)
  and of the fitted model; 0 differing counts and responses each (the gate: a failure is outcome (z)); a stage matrix
  that both runs hold and that differs stops the lanes too, as an error of the path to post, not (z) (the rulings'
  point identity_gate, changed); the hold's parameters and the spike times beside; identity_<digest[:12]>.csv and
  .json for the code state (`code_state`), which every lane needs;
- rulings (`--record <json>`, no simulation): the planner's rulings on the lock's OPEN_POINTS, to
  experiments/E178_rulings.json and results/.../rulings.json, the same bytes (`make_rulings_record`); commit the copy
  before the score;
- M (lanes, design item 3): megamat at 3 s, the six cells on the eight wirings, T first: 48 reads; under the committed
  lock and part I for the code the lane runs (the open points bear on the score, not on the reads);
- score (no simulation, under the committed rulings): the record's check, then the classes, part P's cells and the
  letter (classes.json, score_*.csv), with what the rulings added beside; a class reads 'not read' until every read it
  names is on hand, so part P's cells are named once part M's 48 reads are in;
- P (lanes, gated, design item 4): the cells the score names (`part_p_rule`: at most two that add to the fitted model
  at the flies' pulse, the lowest first), validation2 and the mixtures at 3 s and the APL16 input at 2 s, the eight
  wirings each: up to 48 reads;
- variants: variants.csv for the model-output archive's params.csv; list: the planned reads and their state.

A lane exits with E175's EXIT_RESTART (75) after a read once its memory passes `--max-rss-gb` (its supervisor
restarts it; done and claimed reads are skipped), and runs the code it imported at its start (`lane_code_state`).

The rulings (notes/E178_rulings.md, 'Before any read: the lock's open points'; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-12 04:42; experiments/E178_rulings.json): three points stand, four are
made precise and one is changed; its nine edits are applied here (the docstrings name each), the lock stands byte for
byte.

Holds (CLAUDE.md, the entry): only Pratyush's hemibrain (the family's eight wirings); no olfsysm change; no input factor
searched; only Yang's processed products; Remy's bouton fly 2022-10-21 fly02 stays out (E134's lock); the mixtures held
out (read, not fitted).

Concentrations: megamat at 10^-3. Every APL16 number of part P involves paa, euc and -aPine, whose model input is the
ORN data within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Outputs: results/E178_additive_term_pulses/ (lock.json, rulings.json, step0*, identity_*, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score_*.csv, classes.json, provenance_*.json, variants.csv); the reads'
runs in outputs/E178_additive_term_pulses/read/ and data/model_outputs/E178_additive_term_pulses/read/ (E175's layout:
every named window as <tag>_<on|acute_off>_<stage>_<window>_win.parquet, the spike times as
<tag>_<on|acute_off>_spike_times.parquet).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E178_additive_term_pulses --part lock | score | variants | list
    ./venv/bin/python -u -m experiments.E178_additive_term_pulses --part rulings --record <rulings json>
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E178_additive_term_pulses --part step0 | identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E178_additive_term_pulses --part M --lane <host>[-<n>] [--reverse] [--max-rss-gb 30]
"""
from __future__ import annotations

import argparse
import gc
import json
import math
import os
import re
import sys
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from experiments import E175_flies_pulse_stages as P

EXPERIMENT = 'E178_additive_term_pulses'
SCRIPT = 'experiments/E178_additive_term_pulses.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E178_lock.json'
LABEL = 'E178'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-12 03:48'
ENTRY = ("experiment_priorities.md item E178 (notes/new_directions_2026-12-12.md, section 2, item 2; planned by "
         + PLANNER + "; moved by hal 2026-12-12 04:11 on Tom's words of 2026-12-10 11:20 in hal's terminal, as hal's "
         "brief of 2026-12-12 03:46 applies them; claimed by hal 2026-12-12 04:12)")
CANONICAL_NAME = "the antennal lobe's additive term read again at the flies' pulse"
EXIT_RESTART = P.EXIT_RESTART
DEFAULT_MAX_RSS_GB = P.DEFAULT_MAX_RSS_GB

# ---------------------------------------------------------------------------
# the cells, the references and the reads

# the six cells of E174 (its names), in the entry's order
CELLS: Tuple[str, ...] = ('F_a3141_g1', 'F_a10000_g1', 'BK_a3141_g0p36', 'BK_a3141_g1', 'BK_a10000_g0p36',
                          'BK_a10000_g1')
CALYX_WORDS: Dict[str, str] = {'F': "the family's calyx factors",
                               'BK': "the fitted model's two factors, APL->bouton x0.155 and KC-KC x3.24"}
# per calyx, E175's base of the same calyx: its E136 arm (A1) and claw reader are the read's; the reference of "the
# pulse's cost shrinks with the term" (the entry's +0.066 for the family's calyx, +0.075 for the fitted model)
CALYX_BASE: Dict[str, str] = {'F': 'calyx1000', 'BK': 'fitted'}
# E175's bases read at the pulse, re-scored here: the family (E139's classes' reference), the family's calyx at 1000 and
# the fitted model ("adds to the fitted model")
REFERENCES: Tuple[str, ...] = ('family', 'calyx1000', 'fitted')
FAMILY, FITTED = 'family', 'fitted'
# the reads: per part, the panels (part P's cells from the score, `part_p_cells`); E175's PULSES give each panel's pulse
PART_PANELS: Dict[str, Tuple[str, ...]] = {'M': ('megamat',), 'P': ('validation2', 'mixtures', 'apl16')}
P_MAX_CELLS = 2
# part I: the wiring, the cells read at 0.5 s against E174's runs, and E175's bases read at 3 s against its reads (the
# family's calyx at 1000 through this path's cell F_a1000_g1, at E174's coordinates)
IDENTITY_WIRING = 'P3'
IDENTITY_CELLS: Tuple[str, ...] = ('F_a3141_g1', 'BK_a3141_g1')
IDENTITY_BASES: Dict[str, str] = {'calyx1000': 'F_a1000_g1', 'fitted': ''}

_CELL_RE = re.compile(r'^(F|BK)_a(\d+(?:p\d+)?)_g(\d+(?:p\d+)?)$')


def _num(x: float) -> str:
    return f'{float(x):g}'.replace('.', 'p')


def _float(s: str) -> float:
    return float(str(s).replace('p', '.'))


def parse_cell(cell: str) -> Tuple[str, float, float]:
    """(calyx, term, gain) of an E174 cell name ('<calyx>_a<term>_g<gain>', '.' as 'p')."""
    m = _CELL_RE.match(str(cell))
    if not m:
        raise ValueError(f'{cell!r} is not a cell of E174')
    return m.group(1), _float(m.group(2)), _float(m.group(3))


def arm_name(cell: str) -> str:
    """A cell's arm name on E175's runner (no '_': tags are '<arm>_<panel>_<wiring>'), e.g. 'F-a3141-g1'."""
    parse_cell(cell)
    return str(cell).replace('_', '-')


def cell_of_arm(arm: str) -> str:
    """The E174 cell of an arm name (`arm_name`'s inverse)."""
    cell = str(arm).replace('-', '_')
    parse_cell(cell)
    return cell


def cell_description(cell: str) -> str:
    calyx, term, gain = parse_cell(cell)
    return (f"E174's {cell}: {CALYX_WORDS[calyx]}, the antennal lobe's additive term {term:g} (pn_inhadd), the PN gain "
            f"x{gain:g} on E77's inhsc_for (pn_inhsc), at the flies' pulse")


def cell_arm(cell: str) -> 'P.Arm':
    """E175's Arm of a cell: its name (`arm_name`), the base of its calyx (CALYX_BASE), no kwargs beside the base's
    (the cell's normalization and calyx are its coordinates)."""
    calyx, _, _ = parse_cell(cell)
    return P.Arm(arm_name(cell), CALYX_BASE[calyx], '', (), cell_description(cell))


ARMS: Dict[str, 'P.Arm'] = {arm_name(c): cell_arm(c) for c in CELLS}


def arm_z(lock: Mapping, arm: str) -> Dict[str, float]:
    """An arm's coordinates in E136's A1 as the lock records them: a cell's (E174's `Cell.z`) or a reference's
    (E175's lock)."""
    if arm in lock.get('references', {}):
        return {k: float(v) for k, v in lock['references'][arm]['z'].items()}
    return {k: float(v) for k, v in lock['cells'][cell_of_arm(arm)]['z'].items()}


def planned_reads(part: str, cells: Optional[Sequence[str]] = None) -> List['P.ReadPt']:
    """A part's reads in a forward lane's order: per wiring group (T first, then S), per cell (CELLS' order, or
    `cells`), per panel of PART_PANELS, the group's wirings. Part M: 48; part P: `cells` (the score's) on its three
    panels, at most 48."""
    from experiments import E136_stage_population_fit as F
    if part not in PART_PANELS:
        raise ValueError(f'{part=}')
    names = list(CELLS) if cells is None else list(cells)
    pts = []
    for group in (F.T_WIRINGS, F.S_WIRINGS):
        for c in names:
            for p in PART_PANELS[part]:
                pts += [P.ReadPt(arm_name(c), p, w) for w in group]
    return pts


# ---------------------------------------------------------------------------
# step 0 (the PN stage alone)

# the terms (pn_inhadd; 31.4088 is olfsysm's default, the entry's 31.4) and the gains (on E77's inhsc_for)
STEP0_TERMS: Tuple[float, ...] = (31.4088, 314.0, 1000.0, 3141.0, 10000.0, 31416.0)
STEP0_GAINS: Tuple[float, ...] = (0.36, 1.0)
STEP0_PULSE = 3.0
# the windows (s after odor onset; closed intervals of the steps, E90's `_windows`)
STEP0_WINDOWS: Dict[str, Tuple[float, float]] = {'to0p5': (0.0, 0.5), 'to2': (0.0, 2.0), 'to3': (0.0, 3.0)}
STEP0_HALVES: Tuple[Optional[str], ...] = ('held', 'fit', None)
# the windows of E175's lock that its saved reads hold, against which the port's PN rates of its bases are returned
STEP0_BASES: Tuple[str, ...] = REFERENCES

# ---------------------------------------------------------------------------
# the classes (the entry's)

# "adds to the fitted model at the flies' pulse": megamat's stage error under the fitted model's at the pulse by more
# than IMPROVE_SE standard errors over T (E136's compare, wiring by wiring) and by more than ADDS_BAR
ADDS_BAR = 0.030
IMPROVE_SE = 2.0
# "the pulse's cost shrinks with the term": a cell's megamat stage error at the pulse less its own half-second value
# under SHRINK_SHARE of the cost of the same calyx at 1000 (the lock's), on SHRINK_MIN_WIRINGS of the eight wirings
SHRINK_SHARE = 0.5
SHRINK_MIN_WIRINGS = 6
# the numbers the entry quotes (its table and classes), checked against the lock's own values (RECORD_TOL: one unit of
# the last digit quoted): '<name>@<0.5s|pulse>[:<value>]' (the value 'stage' where none is named), the means over T
QUOTED: Dict[str, float] = {
    'F_a3141_g1@0.5s': 0.978, 'F_a10000_g1@0.5s': 1.094, 'BK_a3141_g0p36@0.5s': 0.928, 'BK_a3141_g1@0.5s': 0.947,
    'BK_a10000_g0p36@0.5s': 1.045, 'BK_a10000_g1@0.5s': 1.072, 'family@pulse': 1.193, 'calyx1000@pulse': 1.022,
    'fitted@pulse': 1.009, 'family@0.5s': 1.049, 'calyx1000@0.5s': 0.956, 'fitted@0.5s': 0.934,
    'F_a3141_g1@0.5s:pn_dendrite': 0.799, 'F_a10000_g1@0.5s:pn_dendrite': 0.890,
    'BK_a3141_g0p36@0.5s:pn_dendrite': 0.799, 'BK_a3141_g1@0.5s:pn_dendrite': 0.799,
    'BK_a10000_g0p36@0.5s:pn_dendrite': 0.890, 'BK_a10000_g1@0.5s:pn_dendrite': 0.890,
    'F_a3141_g1@0.5s:pn_bouton': 0.953, 'F_a10000_g1@0.5s:pn_bouton': 0.929,
    'BK_a3141_g0p36@0.5s:pn_bouton': 0.941, 'BK_a3141_g1@0.5s:pn_bouton': 0.941,
    'BK_a10000_g0p36@0.5s:pn_bouton': 0.948, 'BK_a10000_g1@0.5s:pn_bouton': 0.958,
    'family@0.5s:pn_dendrite': 1.012, 'family@pulse:pn_dendrite': 1.210, 'family@0.5s:pn_bouton': 1.194,
    'family@pulse:pn_bouton': 1.378, 'calyx1000@0.5s:pn_dendrite': 0.859, 'calyx1000@pulse:pn_dendrite': 0.942,
    'calyx1000@0.5s:pn_bouton': 1.035, 'calyx1000@pulse:pn_bouton': 1.166, 'fitted@0.5s:pn_dendrite': 0.858,
    'fitted@pulse:pn_dendrite': 0.941, 'fitted@0.5s:pn_bouton': 1.005, 'fitted@pulse:pn_bouton': 1.140,
    'cost_calyx1000': 0.066, 'cost_fitted': 0.075}
RECORD_TOL = 0.001
# the cells at the largest term, for outcome (e)
LARGEST_TERM = 10000.0
# the views of the megamat stages the score reads: as saved (the PN dendrites over 0 to 3 s), and the PN dendrites over
# 0.5 to 3 s beside (E175's rulings: a class or letter that differs with it is a near-tie)
VIEWS: Tuple[str, ...] = (P.RECORD, P.pn_view(P.RECORD))

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20). It stops.',
    'a': ("A cell adds at the flies' pulse and holds (1 in 8). It goes to Tom and Yang beside the open decision: under "
          "the flies' pulses the fitted model's term would be the half-second pulse's. Nothing is refitted."),
    'b': ("A cell adds and does not hold (1 in 4). Megamat falls further without the lateral term at the flies' pulse, "
          'and a stage or a panel pays, as at 0.5 s.'),
    'c': ("No cell adds (3 in 5). Past 1000 megamat falls no further by the bar at either pulse. The cost of the "
          "flies' pulse is not the term's."),
    'd': ("The pulse's cost shrinks with the term (1 in 2). The PN stages' part of the cost is the lateral term's "
          'build-up.'),
    'e': 'A hold fails at 10,000 (1 in 4). That cell has no class.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
OUTCOMES_BESIDE: Tuple[str, ...] = ('d', 'e')

# the lock's open points: readings the entry leaves open, taken here at the reading nearest its words, for a planner's
# ruling before the score (they bear on the score and step 0, not on the reads)
OPEN_POINTS: Tuple[Dict[str, str], ...] = (
    dict(id='cost_reference',
         text=("'that difference for the same calyx at 1000' is taken as the entry's two numbers, the mean over T "
               "against the held-out half of E175's score of record (the pulse less the half-second twin): the "
               "family's calyx at 1000 (E139's F_inhadd1000 at 0.5 s, E175's calyx1000 at 3 s) for the F cells, the "
               "fitted model (pn_inhadd 1017, x1.09; E136's A1 at 0.5 s, E175's fitted at 3 s) for the BK cells, since "
               "the fitted model's calyx at 1000 at x1 (E158's a1000_k3p24_b0p155) has no read at the flies' pulse; "
               "the unrounded values are the lock's (costs)")),
    dict(id='shrink_reading',
         text=("'on 6 of 8 wirings' compares each wiring's own change (its stage error at the pulse less its "
               "half-second value, both against the held-out half) with half of the reference's fixed cost (one "
               "number per calyx, the lock's), strictly under; beside, the same with each wiring's own reference cost "
               "(the reference's pulse less its twin on that wiring; on the S wirings the fitted model's twin is its "
               "fit's best evaluation)")),
    dict(id='adds_reading',
         text=("'adds to the fitted model at the flies' pulse' is E174's `adds_to_fitted` at the pulse: E136's compare "
               "of the cell's megamat stage error with E175's fitted model at the pulse, wiring by wiring on T against "
               "the held-out half, the standard error the larger of half the family's spread at the pulse (the SD "
               "over its eight wirings, E175's spreads) and the SD of the changes over sqrt(4); it adds where the mean "
               "change is below -2 standard errors and below -0.030; the fitted model's values are its E175 reads "
               "re-scored here, the entry's 1.009 their mean")),
    dict(id='part_p_cells',
         text=("part P's cells are named once every cell's 'adds' is read on T (24 of part M's reads and E175's "
               "fitted model): the cells that add, the lowest mean over T of megamat's stage error at the pulse first, "
               "at most two; none where no cell adds (then part P reads nothing)")),
    dict(id='holds_class',
         text=("'holds' in (a) and (b) is E139's class against the family at the pulse (E136's classify on T against "
               "the held-out half, the spreads over the family's eight wirings at the pulse, rule 3's guard, the "
               "held-out panels validation2, the control mixtures and the APL16 input with APL on and off from part P "
               "and E175's family reads); a cell that adds and is classed other than 'holds' with every panel read "
               "is (b); a cell that adds but is not among part P's two has its class beside, with the panels "
               "unread")),
    dict(id='letter_d_e',
         text=("(d) applies where 'the pulse's cost shrinks with the term' holds for at least one cell (the cells "
               "listed); (e) where a hold fails on any read of a cell at 10,000 (E139's rule: at a bound of its "
               "bracket, or a response rate more than 0.5 % from its target), and that cell has no class")),
    dict(id='identity_gate',
         text=("part I gates on the counts and the responses ('0 differing counts each'); the stage matrices of every "
               "saved window (within E175's WINDOW_TOL), the hold's parameters and targets and, at 3 s, the spike "
               "times are compared beside, all of them in the record")),
    dict(id='step0_terms',
         text=("step 0's term 31.4 is olfsysm's default 31.4088 (at x1 olfsysm's own pn_inhsc, 368.6631, which E77's "
               "inhsc_for returns), and 31,416 is 31416; every term's pn_inhsc is inhsc_for(term) x the gain, through "
               "E136's pn_norm_kws as a read sets it; the windows 0 to 0.5, 0 to 2 and 0 to 3 s are E175's PN "
               "reading (the mean of the PN rates over the window, less the settled pre-odor mean) on megamat's 3 s "
               "pulse")),
)

# ---------------------------------------------------------------------------
# folders

DIRS: Dict[str, Path] = {}       # 'results', 'local', 'archive' in tests


def out_dir() -> Path:
    """<shared>/results/E178_additive_term_pulses/ (created)."""
    d = DIRS.get('results') or H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E178_additive_term_pulses/."""
    return DIRS.get('archive') or H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E178_additive_term_pulses/[<part>/] (created)."""
    base = DIRS.get('local') or H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs(archive: bool = True) -> List[Path]:
    """Where the reads' runs are written and found: outputs/.../read/, then (with `archive`) the archive's read/."""
    return [local_dir('read')] + ([archive_dir() / 'read'] if archive else [])


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def reads_table(root: Optional[Path] = None) -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv in `root` (default out_dir()), the last row per tag."""
    return P.reads_table(out_dir() if root is None else root)


# ---------------------------------------------------------------------------
# the lock

E174_LOCK = H.HERE / 'experiments' / 'E174_lock.json'
E174_RESULTS = 'E174_pn_gain_ladder'
E175_RESULTS = 'E175_flies_pulse_stages'
STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
VALUE_KEYS: Tuple[str, ...] = ('stage', 'downstream') + STAGES


def _results(name: str) -> Path:
    return DIRS.get(f'results_{name}') or H.shared_dir() / 'results' / name


def e174_cells(path: Optional[Path] = None) -> Dict[str, dict]:
    """The six cells as E174's lock records them (name, calyx, term, gain, z, pn_inhadd, pn_inhsc), checked against
    E174's `Cell.z` (ValueError where they differ)."""
    from experiments import E174_pn_gain_ladder as L
    lk = json.loads(Path(E174_LOCK if path is None else path).read_text())
    by = {c['name']: c for c in lk['cells']}
    out = {}
    for c in CELLS:
        if c not in by:
            raise ValueError(f"{c} is not in E174's lock")
        rec = dict(by[c])
        z = L.CELLS[c].z()
        if {k: float(v) for k, v in rec['z'].items()} != z:
            raise ValueError(f"{c}: E174's lock's coordinates differ from its Cell.z ({rec['z']} against {z})")
        calyx, term, gain = parse_cell(c)
        if (rec['calyx'], float(rec['term']), float(rec['gain'])) != (calyx, term, gain):
            raise ValueError(f'{c}: E174 records {rec}')
        out[c] = dict(name=c, arm=arm_name(c), calyx=calyx, term=term, gain=gain, z=dict(rec['z']),
                      pn_inhadd=float(rec['pn_inhadd']), pn_inhsc=float(rec['pn_inhsc']), base=CALYX_BASE[calyx],
                      on_record=rec.get('on_record'), description=cell_description(c))
    return out


def half_second_values(path: Optional[Path] = None) -> Dict[str, Dict[str, Dict[str, float]]]:
    """E174's half-second values of the six cells (results/E174_pn_gain_ladder/score_megamat.csv of record, against
    the held-out half): per cell, per wiring of the eight, VALUE_KEYS."""
    from experiments import E136_stage_population_fit as F
    p = _results(E174_RESULTS) / 'score_megamat.csv' if path is None else Path(path)
    d = pd.read_csv(p)
    d = d[(d.half.astype(str) == 'held') & d.wiring.isin(F.WIRINGS)]
    out = {}
    for c in CELLS:
        x = d[d.variant.astype(str) == c].drop_duplicates('wiring', keep='last').set_index('wiring')
        if set(x.index) != set(F.WIRINGS):
            raise RuntimeError(f"E174's score_megamat.csv lacks {c} on {sorted(set(F.WIRINGS) - set(x.index))}")
        out[c] = {w: {k: float(x.loc[w, k]) for k in VALUE_KEYS} for w in F.WIRINGS}
    return out


def reference_values(path: Optional[Path] = None) -> Dict[str, Dict[str, Dict[str, Dict[str, float]]]]:
    """E175's values of record of the references (results/E175_flies_pulse_stages/score_megamat.csv, against the
    held-out half, the boutons and claws over the window of record, the PN dendrites over the lab's window): per
    reference, 'pulse' and '0.5s' (its twin), per wiring of the eight, VALUE_KEYS."""
    from experiments import E136_stage_population_fit as F
    p = _results(E175_RESULTS) / 'score_megamat.csv' if path is None else Path(path)
    d = pd.read_csv(p)
    d = d[(d.half.astype(str) == 'held') & d.wiring.isin(F.WIRINGS)]
    out = {}
    for b in REFERENCES:
        rec = {}
        for key, sel in (('pulse', (d.arm == b) & (d.window == P.RECORD) & (d.pn_window == P.LAB)),
                         ('0.5s', (d.arm == f'{b}@0.5s'))):
            x = d[sel].drop_duplicates('wiring', keep='last').set_index('wiring')
            if set(x.index) != set(F.WIRINGS):
                raise RuntimeError(f"E175's score_megamat.csv lacks {b} {key} on {sorted(set(F.WIRINGS) - set(x.index))}")
            rec[key] = {w: {k: float(x.loc[w, k]) for k in VALUE_KEYS} for w in F.WIRINGS}
        out[b] = rec
    return out


def t_mean(vals: Mapping[str, Mapping[str, float]], key: str = 'stage', wirings: Optional[Sequence[str]] = None) -> float:
    """The mean over `wirings` (default T) of one value."""
    from experiments import E136_stage_population_fit as F
    ws = F.T_WIRINGS if wirings is None else wirings
    return float(np.mean([vals[w][key] for w in ws]))


def reference_costs(refs: Mapping[str, Mapping]) -> Dict[str, float]:
    """The cost of the pulse of the two references of "the pulse's cost shrinks with the term" (CALYX_BASE): the mean
    over T of megamat's stage error at the pulse less its half-second twin's."""
    return {b: t_mean(refs[b]['pulse']) - t_mean(refs[b]['0.5s']) for b in sorted(set(CALYX_BASE.values()))}


def entry_check(half: Mapping[str, Mapping], refs: Mapping[str, Mapping], costs: Mapping[str, float]) -> dict:
    """The entry's quoted numbers (QUOTED) against the lock's values (means over T): per number the value, the quoted
    and whether within RECORD_TOL."""
    got = {f'cost_{b}': v for b, v in costs.items()}
    for k in QUOTED:
        if k in got:
            continue
        name, rest = k.split('@', 1)
        when, key = (rest.split(':', 1) + ['stage'])[:2]
        vals = half[name] if name in half else refs[name]['pulse' if when == 'pulse' else '0.5s']
        got[k] = t_mean(vals, key)
    rows = {k: dict(value=got[k], quoted=q, within=bool(abs(got[k] - q) <= RECORD_TOL + 1e-12)) for k, q in QUOTED.items()}
    return dict(numbers=rows, all_within=all(r['within'] for r in rows.values()), tol=RECORD_TOL)


def _code_files_record() -> Dict[str, dict]:
    return {f: P._file_entry(H.HERE / f) for f in CODE_FILES}


def lock_contents(log=print) -> dict:
    """The lock: the cells (E174's coordinates), the arms, the references (E175's coordinates), E175's pulses,
    windows, hold and readings, the half-second values (E174's score of record) and the references' values and costs
    (E175's score of record), the entry's numbers checked, the reads, the classes, the outcomes, the realism and
    concentration notes, OPEN_POINTS, and the files it rests on with their sha256; 'sha256' of its contents (E175's
    `_lock_sha`)."""
    from experiments import E136_stage_population_fit as F
    lock175 = P.require_lock()
    rul175 = P.require_rulings(lock175)
    cells = e174_cells()
    half = half_second_values()
    refs = reference_values()
    costs = reference_costs(refs)
    chk = entry_check(half, refs, costs)
    if not chk['all_within']:
        log(f"the entry's numbers and the tables of record differ: {[k for k, v in chk['numbers'].items() if not v['within']]}")
    rec = dict(
        experiment=EXPERIMENT, part='lock', script=SCRIPT, entry=ENTRY, planner=PLANNER, canonical_name=CANONICAL_NAME,
        commits=P._commits(),
        cells=cells, cell_order=list(CELLS),
        arms=[dict(name=a.name, cell=cell_of_arm(a.name), base=a.base, description=a.description)
              for a in ARMS.values()],
        references={b: dict(z={k: float(v) for k, v in lock175['bases'][b]['z'].items()},
                            pn_kws=lock175['bases'][b]['pn_kws'], description=lock175['bases'][b]['description'],
                            twin=lock175['bases'][b]['twin']) for b in REFERENCES},
        runner=dict(script=P.SCRIPT, lock_sha256=lock175['sha256'], rulings_sha256=rul175['sha256'],
                    pulses=dict(P.PULSES), tail=P.TAIL, windows={p: dict(zip(('windows', 'record'), P.windows_for(p)))
                                                               for p in P.PULSES},
                    hold=lock175['hold'], reading=("E175's: the PN dendrites over 0 s to the pulse's end, the boutons "
                                                   "and claws over 0.5 to 3 s (the APL16 input's 0.5 to 2 s), the "
                                                   "somata the spike counts; strength by odor (E139's measure)")),
        half_second=dict(source=f'results/{E174_RESULTS}/score_megamat.csv (half held)', values=half,
                         t_means={c: t_mean(half[c]) for c in CELLS}),
        reference_values=dict(source=f'results/{E175_RESULTS}/score_megamat.csv (half held; window record, PN lab; '
                                     "the twins '<base>@0.5s')", values=refs,
                              t_means={b: {k: t_mean(v) for k, v in refs[b].items()} for b in REFERENCES}),
        costs=dict(values=costs, by_calyx={c: costs[b] for c, b in CALYX_BASE.items()},
                   reading=OPEN_POINTS[0]['text']),
        entry_check=chk,
        reads=dict(parts={k: list(v) for k, v in PART_PANELS.items()},
                   counts=dict(M=len(planned_reads('M')),
                               P=f'up to {P_MAX_CELLS * len(PART_PANELS["P"]) * len(F.WIRINGS)}'),
                   order="per wiring group (T first, then S), per cell, per panel, the group's wirings",
                   tag='<arm>_<panel>_<wiring>', claims=f'results/{EXPERIMENT}/claims/<tag>/claim.json',
                   p_max_cells=P_MAX_CELLS),
        wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)),
        identity=dict(wiring=IDENTITY_WIRING, cells_at_05s=list(IDENTITY_CELLS), bases_at_pulse=dict(IDENTITY_BASES),
                      gate="0 differing counts and responses each", window_tol=P.WINDOW_TOL),
        step0=dict(terms=list(STEP0_TERMS), gains=list(STEP0_GAINS), pulse=STEP0_PULSE,
                   windows={k: list(v) for k, v in STEP0_WINDOWS.items()},
                   halves=[h or 'all' for h in STEP0_HALVES], bases=list(STEP0_BASES)),
        classes=dict(
            adds=dict(text=("megamat's stage error is under the fitted model's at the flies' pulse by more than twice "
                            "the standard error over T and by more than 0.030"), bar=ADDS_BAR, improve_se=IMPROVE_SE),
            shrinks=dict(text=("a cell's megamat stage error at the pulse less its own half-second value is under "
                               "half of that difference for the same calyx at 1000, on 6 of 8 wirings"),
                         share=SHRINK_SHARE, min_wirings=SHRINK_MIN_WIRINGS),
            e139=dict(text=("'improves', 'holds', 'megamat only', 'one stage at another's cost': E139's, against the "
                            "family at the pulse"))),
        outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER), outcomes_beside=list(OUTCOMES_BESIDE),
        realism=("Reported, not optimized. The four bands for part P's APL16 reads, with any flag posted. No lateral "
                 "term (the planner's argument of 2026-12-10, the recording site; Tom's and Yang's to weigh). Named in "
                 "advance as hard to defend: PN spontaneous rates of 2 to 3 Hz at x0.36 (E174), and the largest spike "
                 "counts at the flies' pulse."),
        concentrations=dict(megamat='10^-3', apl16=H.APPROX_CONC_NOTE),
        open_points=[dict(p) for p in OPEN_POINTS],
        open_points_bear_on="the score and step 0's description; not the reads (the cells, pulses and hold are fixed)",
        rests_on=dict(e174_lock=P._file_entry(E174_LOCK),
                      e174_score=P._file_entry(_results(E174_RESULTS) / 'score_megamat.csv'),
                      e175_lock=P._file_entry(P.LOCK_COPY), e175_rulings=P._file_entry(P.RULINGS_COPY),
                      e175_score=P._file_entry(_results(E175_RESULTS) / 'score_megamat.csv'),
                      e175_classes=P._file_entry(_results(E175_RESULTS) / 'classes.json'),
                      code_files=_code_files_record(),
                      note=("the code files as they stood when the lock was made; every read records the digest of "
                            "the code it ran (`code_state`), and part I is made for each")),
        host=P._host(), time=P._now())
    rec = json.loads(json.dumps(P._jsonable(rec), default=str))
    rec['sha256'] = P._lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any read, identity or score of this experiment already in results/ (the lock comes before them)."""
    found = []
    for pat in ('identity*', 'reads_*', 'score*', 'classes.json'):
        found += [str(p) for p in out_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E178_lock.json, the same bytes); refuses a different
    existing lock, or any read, identity or score written before it. Then commit the copy."""
    rec = lock_contents(log=log)
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if old.get('sha256') == rec['sha256']:
            log(f'{old_p} exists with these contents: not rewritten')
            return old
        raise RuntimeError(f'{old_p} exists and differs: the lock is not rewritten')
    found = stats_written()
    if found:
        raise PermissionError(f'reads or scores exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    P._put(lock_path(), lambda q: q.write_text(txt))
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before part I')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's cells, arms, pulses, classes' numbers and open points are the lock's (ValueError otherwise)."""
    bad = []
    if list(lock.get('cell_order') or []) != list(CELLS):
        bad.append('cells')
    if [a.get('name') for a in lock.get('arms') or []] != list(ARMS) or \
            any(a.get('base') != ARMS[a.get('name')].base for a in lock.get('arms') or [] if a.get('name') in ARMS):
        bad.append('arms')
    if dict((lock.get('runner') or {}).get('pulses') or {}) != P.PULSES:
        bad.append('pulses')
    c = lock.get('classes') or {}
    if ((c.get('adds') or {}).get('bar') != ADDS_BAR or (c.get('adds') or {}).get('improve_se') != IMPROVE_SE
            or (c.get('shrinks') or {}).get('share') != SHRINK_SHARE
            or (c.get('shrinks') or {}).get('min_wirings') != SHRINK_MIN_WIRINGS):
        bad.append('the classes')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if (lock.get('reads') or {}).get('parts') != {k: list(v) for k, v in PART_PANELS.items()}:
        bad.append('reads')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its sha256
    its contents'; with `check` the code's constants the lock's. PermissionError before; ValueError for a changed
    constant or sha256."""
    from kcq import stage_readings as R
    copy = LOCK_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no lock yet (--part lock, then commit it)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = lock_path() if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    lock = json.loads(copy.read_text())
    if lock.get('sha256') != P._lock_sha(lock):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if check:
        check_lock_constants(lock)
    return lock


# ---------------------------------------------------------------------------
# the code state and part I

# the code a read rests on: this script and E175's (whose CODE_FILES it extends: the lock's files and the read path's
# modules); part I is made for each state of them with olfsysm's build
CODE_FILES: Tuple[str, ...] = (SCRIPT,) + tuple(P.CODE_FILES)


def code_state(files: Optional[Sequence[str]] = None, root: Optional[Path] = None,
               build_sha256: Optional[str] = None) -> dict:
    """E175's `code_state` over CODE_FILES (or `files`): each file's sha256, olfsysm's build and `digest`."""
    return P.code_state(CODE_FILES if files is None else files, root, build_sha256)


def identity_paths(digest: str) -> Tuple[Path, Path]:
    """Part I for the code state `digest`: (identity_<its first 12 characters>.csv, .json)."""
    stem = f'identity_{str(digest)[:12]}'
    return out_dir() / f'{stem}.csv', out_dir() / f'{stem}.json'


def _saved_frames(tag: str, dirs: Sequence[Path]) -> Tuple[Optional[Path], Dict[str, Dict[str, pd.DataFrame]], dict]:
    """A saved step-3 run's frames as written (no settled pre-odor substitution): per condition every
    <tag>_<cond>_<key>.parquet under its key (odors abbreviated), the first of `dirs` holding <tag>_run.json, and its
    info; (None, {}, {}) if none does."""
    from kcq import stage_readings as R
    d = next((Path(x) for x in dirs if (Path(x) / f'{tag}_run.json').exists()), None)
    if d is None:
        return None, {}, {}
    out = {}
    for c in R.CONDITIONS:
        pre = f'{tag}_{R.CONDITION_FILE[c]}_'
        out[c] = {f.name[len(pre):-len('.parquet')]: R._abbrev(pd.read_parquet(f)) for f in sorted(d.glob(f'{pre}*.parquet'))}
    return d, out, json.loads((d / f'{tag}_run.json').read_text())


def _frame_diff(a: pd.DataFrame, b: pd.DataFrame) -> float:
    """The largest relative difference (E175's `_rel_diff`) of two frames on the same labels (inf where they differ)."""
    a, b = _labelled(a), _labelled(b)
    if list(a.index) != list(b.index) or list(a.columns) != list(b.columns):
        if set(a.index) != set(b.index) or set(a.columns) != set(b.columns):
            return float('inf')
        b = b.loc[a.index, a.columns]
    return P._rel_diff(a, b)


def _params_differ(mine: Mapping[str, float], saved: Mapping[str, float]) -> int:
    keys = set(mine) | set(saved)
    return int(sum(1 for k in keys if k not in mine or k not in saved or float(mine[k]) != float(saved[k])))


def compare_run(rr: Mapping, tag: str, dirs: Sequence[Path], base: Mapping, spikes: Optional[Mapping] = None
                ) -> List[dict]:
    """Rows of one identity: the new path's run (`simulate_read`'s) against a saved run (`tag` in `dirs`), each with
    its `kind` (the rulings' edit 1): 'gate' (per condition the counts and the responses, 0 differing, and a saved run
    not found: (z)), 'window' (every stage matrix that both runs hold, within E175's WINDOW_TOL: one that differs
    stops the lanes as an error of the path, not (z)) and 'beside' (a saved matrix the new path lacks, the spike
    times adding up to the counts, with `spikes` (the saved spike times) the spike times by E82's `spikes_equal`, and
    the hold's parameters against the saved run's, exact: named, stopping nothing). `gate` is kind == 'gate'."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    d, saved, info = _saved_frames(tag, dirs)
    rows = []

    def row(kind: str, **k) -> dict:
        return dict(base, kind=kind, gate=kind == 'gate', **k)

    if d is None:
        return [row('gate', item='saved run', differ=1, value=f'{tag} not found')]
    for c in R.CONDITIONS:
        mine, sv = rr['out'][c], saved[c]
        for k in ('spike_counts', 'responses'):
            n = B._differ(R._abbrev(mine[k]), sv[k]) if k in sv else 1
            rows.append(row('gate', item=f'{c} {k}', differ=1 if n < 0 else n))
        keys = sorted(k for k in sv if k not in ('spike_counts', 'responses', 'spike_times') and k in mine)
        for k in keys:
            x = _frame_diff(mine[k], sv[k])
            rows.append(row('window', item=f'{c} {k}', value=x, differ=int(not x <= P.WINDOW_TOL)))
        missing = sorted(k for k in sv if k not in ('spike_counts', 'responses', 'spike_times') and k not in mine)
        if missing:
            rows.append(row('beside', item=f'{c} saved matrices the new path lacks', value=str(missing),
                            differ=len(missing)))
        n = int(mine['spike_counts'].to_numpy(dtype=float).sum())
        rows.append(row('beside', item=f'{c} spike times add up to the counts', value=len(rr['spikes'][c]),
                        differ=int(len(rr['spikes'][c]) != n)))
        if spikes is not None:
            from experiments import E82_protocol_runs as E82R
            key = ['odor', 'kc', 'step']
            eq = E82R.spikes_equal(rr['spikes'][c].sort_values(key).reset_index(drop=True),
                                   spikes[c].sort_values(key).reset_index(drop=True))
            rows.append(row('beside', item=f'{c} spike times', differ=0 if eq else 1))
    h = rr['hold']
    for k, sk in (('params', 'params'), ('params_off', 'params_off')):
        if sk in info:
            rows.append(row('beside', item=f'hold {k}', differ=_params_differ(h[k], info[sk]),
                            value=json.dumps({kk: float(v) for kk, v in h[k].items()})[:300]))
    return rows


def identity_cell_05(cell: str, lock: Mapping, log=print) -> List[dict]:
    """Part I at 0.5 s: a cell on megamat on IDENTITY_WIRING through the new path (E175's `simulate_read` of the cell's
    arm at the lock's coordinates, the pulse 0.5 s, E134's reading of the whole half second) against E174's run of the
    cell (its read, or the run on record it reads: E139's F_inhadd3141 for F_a3141_g1)."""
    from experiments import E174_pn_gain_ladder as L
    w = IDENTITY_WIRING
    arm = ARMS[arm_name(cell)]
    src = L.on_record(cell, 'megamat', w) or (L.read_tag(L.Read(cell, 'megamat', w)), L.read_dirs())
    rr = P.simulate_read(arm, 'megamat', w, arm_z(lock, arm.name), pulse=P.IDENTITY_PULSE,
                         windows={'onset': P.E173_WINDOWS['onset']}, record={}, label=f'{LABEL} identity {cell}')
    base = dict(check='e174', name=cell, wiring=w, against=f'{src[0]}', pulse=P.IDENTITY_PULSE, seconds=rr['seconds'],
                peak_rss_gb=rr['peak_rss_gb'])
    rows = compare_run(rr, src[0], src[1], base)
    log(f"identity {cell} at 0.5 s: {sum(r['differ'] for r in rows if r['gate'])} differing in the gate, "
        f"{sum(r['differ'] for r in rows if r['kind'] == 'window')} in the windows, {sum(r['differ'] for r in rows)} "
        f"in all ({rr['seconds']:.0f} s, peak {rr['peak_rss_gb']} GB)")
    del rr
    gc.collect()
    return rows


def identity_base_pulse(base_name: str, lock: Mapping, log=print) -> List[dict]:
    """Part I at the flies' pulse: E175's base on megamat on IDENTITY_WIRING at 3 s through the new path (its cell's
    arm at the lock's coordinates for the family's calyx at 1000, F_a1000_g1; E175's fitted arm at the lock's
    coordinates of the fitted model) against E175's read of it, the spike times too."""
    w = IDENTITY_WIRING
    cell = IDENTITY_BASES[base_name]
    if cell:
        from experiments import E174_pn_gain_ladder as L
        calyx, _, _ = parse_cell(cell)
        arm = P.Arm(arm_name(cell), CALYX_BASE[calyx], '', (), cell_description(cell))
        z = {k: float(v) for k, v in L.CELLS[cell].z().items()}
        if z != arm_z(lock, base_name):
            raise RuntimeError(f"{cell}'s coordinates are not E175's {base_name}'s: {z} against {arm_z(lock, base_name)}")
    else:
        arm = P.ARM_BY_NAME[base_name]
        z = arm_z(lock, base_name)
    tag = P.read_tag(P.ReadPt(base_name, 'megamat', w))
    rr = P.simulate_read(arm, 'megamat', w, z, label=f'{LABEL} identity {base_name}')
    base = dict(check='e175', name=base_name, wiring=w, against=tag, pulse=rr['pulse'], seconds=rr['seconds'],
                peak_rss_gb=rr['peak_rss_gb'])
    rows = compare_run(rr, tag, P.read_dirs(), base, spikes=P.load_spike_times(tag))
    log(f"identity {base_name} at {rr['pulse']:g} s: {sum(r['differ'] for r in rows if r['gate'])} differing in the "
        f"gate, {sum(r['differ'] for r in rows if r['kind'] == 'window')} in the windows, "
        f"{sum(r['differ'] for r in rows)} in all ({rr['seconds']:.0f} s, peak {rr['peak_rss_gb']} GB)")
    del rr
    gc.collect()
    return rows


IDENTITY_CHECKS: Tuple[str, ...] = tuple(f'e174|{c}' for c in IDENTITY_CELLS) + tuple(f'e175|{b}'
                                                                                      for b in IDENTITY_BASES)


def _kind(tab: pd.DataFrame) -> pd.Series:
    """Each row's kind ('gate', 'window', 'beside'); from the `gate` flag alone ('gate' / 'beside') for rows without
    one."""
    g = tab.gate.map(P._truthy) if 'gate' in tab else pd.Series(False, index=tab.index)
    k = tab['kind'] if 'kind' in tab else pd.Series([None] * len(tab), index=tab.index)
    return pd.Series([str(x) if isinstance(x, str) and x else ('gate' if gg else 'beside') for x, gg in zip(k, g)],
                     index=tab.index)


def identity_summary(tab: pd.DataFrame, lock: Mapping) -> dict:
    """Part I's record of its rows: 'complete' where every check of IDENTITY_CHECKS is read, 'exact' where it is and
    every 'gate' row has 0 differing ((z) otherwise), 'windows_equal' where it is complete and every 'window' row has 0
    differing (the rulings' edit 1: otherwise the lanes stop, as an error of the path), 'all_equal' where every row
    has; the failed gate rows, the differing window rows ('windows_differ') and beside rows ('beside_differ'), and
    each check's seconds and peak memory."""
    have = set(tab.check.astype(str) + '|' + tab.name.astype(str)) if len(tab) else set()
    complete = set(IDENTITY_CHECKS) <= have
    kind = _kind(tab) if len(tab) else pd.Series([], dtype=object)
    cols = [c for c in ('check', 'name', 'item', 'value') if c in tab]

    def rows(kd: str) -> pd.DataFrame:
        return tab[(kind == kd).to_numpy()] if len(tab) else tab

    g, wn, bs = rows('gate'), rows('window'), rows('beside')
    return dict(lock_sha256=lock['sha256'], complete=complete,
                exact=bool(complete and (g.differ == 0).all()),
                windows_equal=bool(complete and (wn.differ == 0).all()),
                all_equal=bool(complete and (tab.differ == 0).all()),
                failed=g[g.differ != 0][['check', 'name', 'item']].to_dict('records') if len(g) else [],
                windows_differ=wn[wn.differ != 0][cols].to_dict('records') if len(wn) else [],
                beside_differ=bs[bs.differ != 0][cols].to_dict('records') if len(bs) else [],
                timing=(tab.groupby(['check', 'name'])[['seconds', 'peak_rss_gb']].max().reset_index()
                        .to_dict('records') if len(tab) and 'seconds' in tab else []))


def part_identity(log=print) -> dict:
    """Part I under the committed lock for the code as it stands (`code_state`, which must still be the code's at its
    end): `identity_cell_05` of IDENTITY_CELLS and `identity_base_pulse` of IDENTITY_BASES; identity_<digest[:12]>.csv
    (one row per item, with the digest) and .json (`identity_summary`, the code state, the model's provenance; written
    last). A record of this state under the lock that is complete and exact is returned without simulating; one that is
    not is kept under a dated name and made again. A gate that fails is outcome (z); a stage matrix that differs
    ('windows_equal' false; the rulings' edit 1) stops the lanes as an error of the path, to be posted, not (z); each
    beside row that differs is logged, to be named in the Status before part M."""
    lock = require_lock()
    t0 = time.time()
    state = code_state()
    cp, jp = identity_paths(state['digest'])
    old = P._read_json(jp)
    if (old.get('lock_sha256') == lock['sha256'] and (old.get('code_state') or {}).get('digest') == state['digest']
            and old.get('complete') and old.get('exact') and old.get('windows_equal')):
        log(f'{jp.name}: part I for this code state is complete, exact and its windows equal; not made again')
        return old
    stamp = time.strftime('%Y%m%d-%H%M%S')
    for p in (cp, jp):
        if p.exists():
            os.replace(p, p.with_name(f'{p.stem}_before_{stamp}{p.suffix}'))
    log(f"identity: code state {state['digest'][:12]} (olfsysm build {state['olfsysm_source_sha256'][:12]}), "
        f'{P._now()}')
    rows = []
    for c in IDENTITY_CELLS:
        rows += identity_cell_05(c, lock, log)
    for b in IDENTITY_BASES:
        rows += identity_base_pulse(b, lock, log)
    if code_state()['digest'] != state['digest']:
        raise RuntimeError('the code changed while part I ran: nothing written (make it again)')
    tab = pd.DataFrame(rows).assign(lock_sha256=lock['sha256'], code_digest=state['digest'], host=P._host(),
                                    time=P._now(), **{k: v for k, v in P._commits().items()
                                                      if k in ('queue_commit', 'pyolfsysm_commit')})
    from experiments import E134_population_baseline as B
    rec = dict(part='identity', script=SCRIPT, **identity_summary(tab, lock), code_state=state, csv=cp.name,
               seconds=round(time.time() - t0, 1), model=H.model_provenance(orn_deltas=B.panel_input('megamat')),
               host=P._host(), time=P._now(), **P._commits())
    P._put(cp, lambda q: tab.to_csv(q, index=False))
    rec['csv_sha256'] = P._sha256_file(cp)
    P._write_json(jp, rec)
    log(f"identity ({jp.name}): complete {rec['complete']}, exact {rec['exact']}, windows equal "
        f"{rec['windows_equal']}, all equal {rec['all_equal']}" + (f"; failed {rec['failed']}" if rec['failed'] else '')
        + f' ({rec["seconds"]:.0f} s)')
    for r in rec['windows_differ']:
        log(f'identity: a stage matrix differs (the lanes stop; post it as an error of the path): {r}')
    for r in rec['beside_differ']:
        log(f'identity: beside, differs (name it in the Status before part M): {r}')
    return rec


def identity_record(lock: Mapping, digest: str) -> dict:
    """Part I for the code state `digest`: its record under the lock's sha256 and complete (PermissionError
    otherwise), exact (RuntimeError otherwise: outcome (z)), and with its stage matrices equal (PermissionError
    otherwise, never (z): an error of the path, to be posted; the rulings' edit 1)."""
    _, jp = identity_paths(digest)
    rec = P._read_json(jp)
    if not rec:
        raise PermissionError(f'part I is not made for the code state {str(digest)[:12]} ({jp.name} is missing): '
                              '--part identity')
    if (rec.get('code_state') or {}).get('digest') != digest:
        raise PermissionError(f'{jp.name} is the record of another code state')
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f'{jp.name} was made under another lock')
    if not rec.get('complete'):
        raise PermissionError(f'{jp.name}: part I is not complete')
    if not rec.get('exact'):
        raise RuntimeError(f"{jp.name}: an identity fails for the code state {str(digest)[:12]}: {rec.get('failed')}")
    if not rec.get('windows_equal'):
        raise PermissionError(f"{jp.name}: a stage matrix differs for the code state {str(digest)[:12]} (an error of "
                              f"the path, not (z); post it, and no lane starts): {rec.get('windows_differ')}")
    return rec


def require_identity(lock: Mapping, state: Optional[Mapping] = None) -> dict:
    """Part I for the code as it stands (`code_state`, or `state`): complete and exact under the lock. A lane refuses
    without it."""
    state = code_state() if state is None else state
    return identity_record(lock, str(state['digest']))


def require_identity_of_reads(lock: Mapping, reads: pd.DataFrame) -> dict:
    """The same for every code digest among the reads (PermissionError for a read without a digest, a digest without a
    complete record or one whose stage matrices differ; RuntimeError, outcome (z), for one that is not exact). Returns
    dict(exact, n_reads, digests)."""
    if not len(reads):
        return dict(exact=True, n_reads=0, digests={})
    d = reads['code_digest'] if 'code_digest' in reads else pd.Series([None] * len(reads), index=reads.index)
    d = d.fillna('').astype(str)
    if (d == '').any():
        raise PermissionError(f"reads without a code digest: {reads.tag[d == ''].tolist()[:5]}")
    out = {}
    for g in sorted(set(d)):
        try:
            rec = identity_record(lock, g)
        except RuntimeError as e:
            raise RuntimeError(f'an identity fails (outcome (z)): {e}') from e
        out[g] = dict(record=identity_paths(g)[1].name, host=rec.get('host'), time=rec.get('time'),
                      n_reads=int((d == g).sum()), exact=bool(rec.get('exact')))
    return dict(exact=all(v['exact'] for v in out.values()), n_reads=int(len(reads)), digests=out)


# ---------------------------------------------------------------------------
# step 0: the PN stage alone at the 3 s pulse

def step0_name(term: float, gain: float) -> str:
    """'a<term>_g<gain>' ('.' as 'p'), e.g. 'a31p4088_g0p36'."""
    return f'a{_num(term)}_g{_num(gain)}'


def step0_points(lock175: Optional[Mapping] = None) -> Dict[str, dict]:
    """Step 0's points: each term of STEP0_TERMS at each gain of STEP0_GAINS (coordinates inhadd = ln(term / olfsysm's
    default), inhsc = ln(gain); pn_kws by E136's `pn_norm_kws`, {} at olfsysm's defaults), then E175's three bases at
    their lock's pn_kws ('base-<name>')."""
    from experiments import E136_stage_population_fit as F
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT
    out = {}
    for t in STEP0_TERMS:
        for g in STEP0_GAINS:
            z = dict(inhadd=float(np.log(t / PN_INHADD_DEFAULT)), inhsc=float(np.log(g)))
            out[step0_name(t, g)] = dict(kind='ladder', term=float(t), gain=float(g), z=z, pn_kws=F.pn_norm_kws(z))
    lock175 = P.require_lock() if lock175 is None else lock175
    for b in STEP0_BASES:
        out[f'base-{b}'] = dict(kind='base', base=b, z=dict(lock175['bases'][b]['z']),
                                pn_kws={k: float(v) for k, v in lock175['bases'][b]['pn_kws'].items()})
    return out


def step0_stage(log=print):
    """The family's PN stage on megamat's input at the 3 s pulse's timing (E135's `family_stage` on the real wiring,
    checked there against olfsysm's own layers; the PN stage does not depend on the wiring's KCs) and its record."""
    from experiments import E135_antennal_lobe_dendrites as AL
    stage, rec = AL.family_stage('megamat', 'real', purpose='E178 step 0', extra_kws=P.timing_kws(STEP0_PULSE))
    if abs(stage.sp.stim_end - STEP0_PULSE) > 1e-12 or abs(stage.sp.end - (STEP0_PULSE + P.TAIL)) > 1e-12:
        raise RuntimeError(f'the stage runs to {stage.sp.stim_end} / {stage.sp.end} s, not the 3 s pulse')
    log(f"step0: the PN stage built and checked against olfsysm (max abs diff {rec['identity']['max_abs_diff']})")
    return stage, rec


def port_windows(stage, kws: Mapping[str, float], windows: Mapping[str, Tuple[float, float]]
                 ) -> Dict[str, pd.DataFrame]:
    """The port's PN rates (E135's `pn_layer` over time, at the stage's parameters with `kws`) as E175 reads a run:
    per window name the mean over its steps (closed, as E135's 'stage' reading and E90's `_windows`, of E135's
    `step_times`), and 'pre_settled' (the settled pre-odor window, kcq.stage_readings' SETTLED_PRE_WINDOW, closed on
    the left); glomeruli x odors."""
    from experiments import E135_antennal_lobe_dendrites as AL
    from kcq import stage_readings as R
    sp = stage.sp.with_global(dict(kws) if kws else None)
    inhA, inhB = stage.ln(sp)
    full = AL.pn_layer(sp, stage.spont, stage.orn(), inhA, inhB, full=True)
    t = AL.step_times(sp)
    if len(t) != full.shape[-1]:
        raise RuntimeError(f'{len(t)} step times for {full.shape[-1]} steps')
    masks = {w: (t >= a - 1e-9) & (t <= b + 1e-9) for w, (a, b) in windows.items()}
    masks['pre_settled'] = (t >= R.SETTLED_PRE_WINDOW[0] - 1e-9) & (t < R.SETTLED_PRE_WINDOW[1] - 1e-9)
    out = {}
    for w, m in masks.items():
        if not m.any():
            raise RuntimeError(f'the window {w} has no steps')
        out[w] = pd.DataFrame(full[:, :, m].mean(axis=2).T, index=list(stage.glomeruli), columns=list(stage.odors))
    del full
    return out


def port_run(win: pd.DataFrame, pre: pd.DataFrame, wiring: str, tag: str):
    """The port's PN window and settled pre-odor means as a PN-dendrite-only saved run of kcq.stage_readings on the
    megamat input (settled; an empty spike-count table names the odors), read as E175's runs are read."""
    from kcq import stage_readings as R
    x, p = R._abbrev(win.astype(float)), R._abbrev(pre.astype(float))
    for y in (x, p):
        y.index = y.index.astype(str)
    st = {'pn_win': x, 'pn_pre': p, 'spike_counts': pd.DataFrame(np.zeros((1, x.shape[1])), columns=x.columns)}
    return R.SavedRun(source='E178:pn_port', tag=tag, model='C2', wiring=wiring, input_panel='megamat',
                      conditions={'on': st}, settled=True)


def pn_dendrite_errors(F, runs: Mapping[str, object], flies, lock134: Mapping) -> Dict[str, float]:
    """The PN dendrites' population error of each wiring's run and of the wirings' mean views ('common'), as E136's
    `StageLoss` on the PN dendrites alone gives them ('pn_dendrite_error_<wiring>', 'pn_dendrite_error'): its reading
    (`StageLoss.read`, each wiring's seed index) and its error column against `flies`' references. Its call is not used
    because it adds the KC response rates, which a PN-only run (`port_run`) does not have."""
    from kcq import population_fit as PF
    st = 'pn_dendrite'
    reads = F.StageLoss((st,), flies, lock134, split=False).read(runs)
    pops = [reads[w].populations[(st, flies.panel, 'on')] for w in runs]
    tab = PF.wirings_as_flies(pops, flies.reference(st, list(pops[0].values.columns)))
    col = F.error_column(st, flies.views)
    out = {str(w): float(tab.loc[pop.name, col]) for w, pop in zip(runs, pops)}
    out['common'] = float(tab.loc['common', col])
    return out


def step0_bases_check(stage, points: Mapping[str, dict], dirs: Optional[Sequence[Path]] = None) -> pd.DataFrame:
    """E175's saved PN windows of its three bases against the port's (megamat at 3 s, APL on and off, every window its
    lock names, the settled pre-odor means and the window of record '<pn>_win'), on every wiring where saved: per
    base, wiring, condition and window the largest relative difference."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    wins, rec = P.windows_for('megamat')
    rows = []
    for b in STEP0_BASES:
        mine = port_windows(stage, points[f'base-{b}']['pn_kws'], wins)
        # saved key -> the port's window: every named window, the window of record as '<pn>_win', the settled pre-odor
        pairs = {f'pn_{x}_win': x for x in wins}
        pairs.update(pn_win=rec['pn'], pn_pre_settled='pre_settled')
        for w in F.WIRINGS:
            tag = P.read_tag(P.ReadPt(b, 'megamat', w))
            d, saved, _ = _saved_frames(tag, P.read_dirs() if dirs is None else dirs)
            if d is None:
                rows.append(dict(base=b, wiring=w, condition='', window='', rel_diff=np.nan, found=False))
                continue
            for c in R.CONDITIONS:
                for key, x in pairs.items():
                    if key not in saved[c]:
                        rows.append(dict(base=b, wiring=w, condition=c, window=key, rel_diff=np.nan, found=False))
                        continue
                    m, sv = _labelled(mine[x]), _labelled(saved[c][key])
                    gi = [g for g in m.index if g in set(sv.index)]
                    oi = [o for o in m.columns if o in set(sv.columns)]
                    same = set(m.index) == set(sv.index) and set(m.columns) == set(sv.columns)
                    rows.append(dict(base=b, wiring=w, condition=c, window=key, found=True, labels_match=same,
                                     n_glomeruli=len(gi), n_odors=len(oi),
                                     rel_diff=P._rel_diff(m.loc[gi, oi], sv.loc[gi, oi]) if gi and oi else np.nan))
    return pd.DataFrame(rows)


def _labelled(x: pd.DataFrame) -> pd.DataFrame:
    """A matrix with abbreviated odor labels and string row and column labels."""
    from kcq import stage_readings as R
    y = R._abbrev(x)
    y.index = y.index.map(str)
    y.columns = y.columns.map(str)
    return y


def step0_scoring_check(scores: pd.DataFrame, path: Optional[Path] = None) -> dict:
    """The family's PN dendrites in step 0 against E175's score of record (its score_megamat.csv, half held): over 0
    to 3 s against its 'lab' rows, over 0 to 0.5 s against its 'onset' view; the largest absolute difference per
    window, and 'within' where it is at most RECORD_TOL on the eight wirings (point step0_terms: otherwise step 0's
    tables are not quoted until it is fixed, and it is posted)."""
    from experiments import E136_stage_population_fit as F
    p = _results(E175_RESULTS) / 'score_megamat.csv' if path is None else Path(path)
    d = pd.read_csv(p)
    d = d[(d.arm == FAMILY) & (d.window == P.RECORD) & (d.half == 'held') & d.wiring.astype(str).isin(F.WIRINGS)]
    out = {}
    for mine_w, pn_w in (('to3', P.LAB), ('to0p5', 'onset')):
        ref = d[d.pn_window == pn_w].drop_duplicates('wiring', keep='last').set_index('wiring')['pn_dendrite']
        x = scores[(scores.point == 'base-family') & (scores.window == mine_w) & (scores.half == 'held')
                   & scores.wiring.isin(ref.index)].drop_duplicates('wiring', keep='last').set_index('wiring')[
            'pn_dendrite']
        diffs = {w: abs(float(x[w]) - float(ref[w])) for w in x.index}
        mx = max(diffs.values()) if diffs else None
        out[mine_w] = dict(against=f"E175 score_megamat.csv, family, PN window {pn_w}, half held",
                           max_abs_diff=mx, n_wirings=len(diffs),
                           within=bool(mx is not None and len(diffs) == len(F.WIRINGS) and mx <= RECORD_TOL))
    return out


def part_step0(log=print) -> dict:
    """Step 0 (no mushroom-body simulation): the PN stage alone at the 3 s pulse (`step0_stage`), at each point of
    `step0_points`: the PN dendrites over each window of STEP0_WINDOWS, less the settled pre-odor mean, read as E175
    reads a run's PN dendrites (`port_run`, `pn_dendrite_errors`: E136's StageLoss's reading and error on each
    wiring's seed index, strength by odor) against the held-out half, the fit half and all flies (step0.csv: per
    point, window, half and wiring; step0_summary.csv: the means over T and over the eight); the PN spontaneous rate
    beside; E175's saved PN windows of the three bases
    returned (`step0_bases_check`, step0_bases.csv) and its score of the family's PN dendrites (`step0_scoring_check`);
    step0.json, with 'quotable' where both hold. It runs under the committed lock and rulings (point step0_terms: after
    the ruling), and describes and names nothing."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    t0 = time.time()
    lock = require_lock()
    require_rulings(lock)
    lock134 = R.require_lock()
    lock175 = P.require_lock()
    points = step0_points(lock175)
    state = code_state()
    with P.e136() as Fm:
        stage, srec = step0_stage(log)
        flies = {half: Fm.Flies(half, ('pn_dendrite',)) for half in STEP0_HALVES}
        rows, spont = [], {}
        for name, pt in points.items():
            wins = port_windows(stage, pt['pn_kws'], STEP0_WINDOWS)
            pre = wins['pre_settled']
            spont[name] = float(pre.to_numpy(dtype=float).mean())
            for wname in STEP0_WINDOWS:
                runs = {w: port_run(wins[wname], pre, w, f'{name}_{wname}_{w}') for w in F.WIRINGS}
                for half in STEP0_HALVES:
                    sc = pn_dendrite_errors(Fm, runs, flies[half], lock134)
                    for w in F.WIRINGS:
                        rows.append(dict(point=name, kind=pt['kind'], term=pt.get('term'), gain=pt.get('gain'),
                                         base=pt.get('base'), window=wname, half=half or 'all', wiring=w,
                                         pn_dendrite=sc[w],
                                         pn_inhadd=float(pt['pn_kws'].get('pn_inhadd', stage.sp.pn_inhadd)),
                                         pn_inhsc=float(pt['pn_kws'].get('pn_inhsc', stage.sp.pn_inhsc))))
            log(f'step0 {name} read ({time.time() - t0:.0f} s)')
        scores = pd.DataFrame(rows)
        bases = step0_bases_check(stage, points)
    scores['pn_spont_mean'] = scores.point.map(spont)
    summ = []
    for (name, wname, half), g in scores.groupby(['point', 'window', 'half'], sort=False):
        x = g.set_index('wiring')['pn_dendrite']
        summ.append(dict(point=name, window=wname, half=half, term=g.term.iloc[0], gain=g.gain.iloc[0],
                         base=g.base.iloc[0], mean_T=float(x.reindex(F.T_WIRINGS).mean()),
                         mean_8=float(x.reindex(F.WIRINGS).mean()), pn_spont_mean=spont[name]))
    summary = pd.DataFrame(summ)
    scores.to_csv(out_dir() / 'step0.csv', index=False)
    summary.to_csv(out_dir() / 'step0_summary.csv', index=False)
    bases.to_csv(out_dir() / 'step0_bases.csv', index=False)
    found = bases[bases.found.astype(bool)] if len(bases) else bases
    exact = bool(len(found) and all(found.groupby('base').size().reindex(list(STEP0_BASES)).notna())
                 and bool(found.labels_match.astype(bool).all()) and bool((found.rel_diff <= P.WINDOW_TOL).all()))
    rec = dict(part='step0', script=SCRIPT, points=points, windows={k: list(v) for k, v in STEP0_WINDOWS.items()},
               pulse=STEP0_PULSE, bases_returned=dict(
                   exact=exact, tol=P.WINDOW_TOL, max_rel_diff=float(found.rel_diff.max()) if len(found) else None,
                   n_compared=int(len(found)), n_not_found=int((~bases.found.astype(bool)).sum()) if len(bases) else 0),
               scoring_check=step0_scoring_check(scores), stage_identity=srec['identity'],
               t_means_held={f'{r.point}|{r.window}': r.mean_T for r in summary.itertuples() if r.half == 'held'},
               pn_spont_mean=spont, code_state=state, lock_sha256=lock['sha256'],
               e175_lock_sha256=lock175['sha256'], host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1),
               **P._commits())
    rec['quotable'] = bool(exact and all(v['within'] for v in rec['scoring_check'].values()))
    P._write_json(out_dir() / 'step0.json', rec)
    from experiments import E134_population_baseline as B
    P._write_json(out_dir() / 'provenance_step0.json', dict(
        part='step0', script=SCRIPT, model=H.model_provenance(orn_deltas=B.panel_input('megamat')), host=P._host(),
        time=P._now(), **P._commits()))
    log(f"step0: the bases' PN windows returned {exact} (max rel diff {rec['bases_returned']['max_rel_diff']}); "
        f"scoring check {rec['scoring_check']}; quotable {rec['quotable']} ({time.time() - t0:.0f} s)")
    return rec


# ---------------------------------------------------------------------------
# the rulings on OPEN_POINTS (a planner's, before the score)

RULINGS_COPY = H.HERE / 'experiments' / 'E178_rulings.json'
RULINGS_NAME = 'rulings.json'


def check_rulings(rec: Mapping, lock: Mapping, name: str = RULINGS_COPY.name) -> None:
    """A rulings record names the lock's sha256 ('lock_sha256') and its planner ('planner'), and rules on every one of
    OPEN_POINTS and on no other ('points': id -> the ruling); PermissionError otherwise."""
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f"{name} names another lock ({str(rec.get('lock_sha256'))[:12]})")
    got, want = set(rec.get('points') or {}), [p['id'] for p in OPEN_POINTS]
    missing, other = [k for k in want if k not in got], sorted(got - set(want))
    if missing or other or not rec.get('planner'):
        raise PermissionError(f'{name} does not rule on the open points: missing {missing}, others {other}, '
                              f"planner {rec.get('planner')!r}")


def make_rulings_record(source: Path, log=print) -> dict:
    """Writes the planner's rulings record from `source` (its JSON, checked by `check_rulings` against the committed
    lock) to experiments/E178_rulings.json and results/.../rulings.json, the same bytes; a record of other contents is
    not rewritten. Then commit the copy: the score opens with it."""
    lock = require_lock()
    rec = json.loads(Path(source).read_text())
    check_rulings(rec, lock, Path(source).name)
    txt = json.dumps(rec, indent=1) + '\n'
    shared = out_dir() / RULINGS_NAME
    for q in (RULINGS_COPY, shared):
        if q.exists() and q.read_text() != txt:
            raise RuntimeError(f'{q} exists and differs: the rulings record is not rewritten')
    for q in (RULINGS_COPY, shared):
        P._put(q, lambda f: f.write_text(txt))
    log(f'wrote {RULINGS_COPY} and {shared} (sha256 {P._sha256_file(RULINGS_COPY)}); commit {RULINGS_COPY.name}')
    return rec


def require_rulings(lock: Mapping, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The planner's rulings on the lock's open points: experiments/E178_rulings.json, committed with no change, the
    same bytes as results/.../rulings.json, checked by `check_rulings`. PermissionError otherwise. The score (and so
    part P) calls it."""
    from kcq import stage_readings as R
    copy = RULINGS_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f"{copy.name}: no rulings on the lock's open points yet (a planner rules before the "
                              'score)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / RULINGS_NAME if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    rec = json.loads(copy.read_text())
    check_rulings(rec, lock, copy.name)
    return dict(rec, sha256=P._sha256_file(copy))


# ---------------------------------------------------------------------------
# the lanes (parts M and P)

def lane_code_state() -> dict:
    """The code state a lane runs: `code_state` read before and after the read path's modules are imported (E175's
    `_import_read_path`), which must agree (RuntimeError otherwise: the code changed as the lane started)."""
    before = code_state()
    P._import_read_path()
    state = code_state()
    if state['digest'] != before['digest']:
        raise RuntimeError('the code changed as the lane started: start it again')
    return state


def part_p_cells() -> List[str]:
    """Part P's cells, from the score's classes.json ('part_p_cells'); [] before the score."""
    return list(P._read_json(out_dir() / 'classes.json').get('part_p_cells') or [])


def part_lane(part: str, lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, cells: Optional[Sequence[str]] = None,
              log=print) -> int:
    """A lane of a part's reads (`planned_reads`; part P's cells `part_p_cells` unless `cells`), the list reversed with
    `reverse`, skipping what is done or claimed elsewhere; under the committed lock, with part I exact for the code the
    lane runs (`require_identity` of `lane_code_state`: the read path's modules imported at the start, so that the
    process runs that code to its end; each read's row records its digest). Each read is E175's `read` (its
    `simulate_read` of the cell's arm at the lock's coordinates and the panel's pulse, saved in this experiment's
    folders). After a read, once the memory passes `max_rss_gb`, the process exits with EXIT_RESTART. Returns the
    number of reads made."""
    lock = require_lock()
    state = lane_code_state()
    require_identity(lock, state)
    if part == 'P' and cells is None:
        cells = part_p_cells()
        if not cells:
            log(f'{LABEL} part P: the score names no cell (classes.json part_p_cells); nothing to read')
            return 0
    ctx = P.Ctx(EXPERIMENT, SCRIPT, out_dir(), tuple(read_dirs()), str(lock['sha256']), label=LABEL,
                code_digest=state['digest'])
    pts = planned_reads(part, cells)
    n = 0
    for pt in (pts[::-1] if reverse else pts):
        row = P.read(pt, lane, ctx, arm_z(lock, pt.arm), arm=ARMS[pt.arm], reclaim=reclaim,
                     done=set(reads_table().tag.astype(str)), log=log)
        if row is None:
            continue
        n += 1
        if max_rss_gb and P.rss_gb() > float(max_rss_gb):
            log(f'{LABEL} lane {lane}: memory {P.rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'{LABEL} lane {lane} part {part}: {n} reads made, {P._now()}')
    return n


def part_list(log=print) -> None:
    """Prints every planned read with its claim tag and whether it is done or claimed."""
    done = set(reads_table().tag.astype(str))
    claims = {p.name for p in (out_dir() / 'claims').glob('*')} if (out_dir() / 'claims').exists() else set()
    for part in PART_PANELS:
        cells = part_p_cells() if part == 'P' else None
        pts = planned_reads(part, cells) if part != 'P' or cells else []
        log(f'part {part}: {len(pts)} reads')
        for pt in pts:
            t = P.read_tag(pt)
            log(f"  {t}  {'done' if t in done else 'claimed' if t in claims else '-'}")


# ---------------------------------------------------------------------------
# the score

VARIANT_PREFIX = 'E178:'


def variant_name(arm: str, view: str = P.RECORD) -> str:
    """The name a cell's reads are registered under with E136's score functions: 'E178:<arm>@<view>' (VIEWS: as
    saved, or the PN dendrites over 0.5 to 3 s)."""
    return f'{VARIANT_PREFIX}{arm}@{view}'


def parse_variant_name(name: str) -> Tuple[str, str]:
    s = str(name)
    if not s.startswith(VARIANT_PREFIX) or '@' not in s:
        raise ValueError(f'{name!r} is not an E178 variant')
    arm, view = s[len(VARIANT_PREFIX):].split('@', 1)
    return arm, view


def load_variant_run(pt, claw_after: bool = False):
    """The run of a registered variant's point for E136's score functions: the cell's read on the point's panel and
    wiring (this experiment's folders), on megamat in its view (E175's `window_view` for the PN dendrites over a
    window); None if absent."""
    arm, view = parse_variant_name(pt.arm)
    run = P.load_read_run(P.read_tag(P.ReadPt(arm, pt.panel, pt.wiring)), dirs=read_dirs())
    if run is None or view == P.RECORD or pt.panel != 'megamat':
        return run
    if view.startswith(P.PN_VIEW):
        return P.window_view(run, view[len(P.PN_VIEW):], stages=('pn',))
    raise ValueError(f'{pt.arm}: no view {view!r}')


def stages_read(F) -> Tuple[str, ...]:
    """The stages the score reads (E136's stage classes on the measure in force, as E175's `stages_read`), its record
    written to this experiment's stage_classes.json; RuntimeError if a stage is not readable."""
    cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
    P._write_json(out_dir() / 'stage_classes.json', dict(measure=F.MEASURE, classes=cl, time=P._now(), host=P._host(),
                                                          **P._commits()))
    bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
    if bad:
        raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
    return tuple(F.LOSS_STAGES)


def adds_to_fitted(cell_v: Mapping[str, Mapping[str, float]], fitted_v: Mapping[str, Mapping[str, float]],
                   spread: float, wirings: Optional[Sequence[str]] = None) -> dict:
    """"Adds to the fitted model at the flies' pulse" (E174's `adds_to_fitted` at the pulse's bar; point adds_reading,
    which stands): E136's `compare` of the cell's megamat stage error with the fitted model's, wiring by wiring on
    `wirings` (default T), the classes' spread; 'adds' where complete, the mean change below -IMPROVE_SE standard
    errors and below -ADDS_BAR; `near_tie` where the mean change is below -ADDS_BAR without the standard errors, or the
    reverse."""
    from experiments import E136_stage_population_fit as F
    ws = tuple(F.T_WIRINGS if wirings is None else wirings)
    c = F.compare({w: float(v['stage']) for w, v in cell_v.items()},
                  {w: float(v['stage']) for w, v in fitted_v.items()}, spread, ws)
    if not c.get('complete'):
        return dict(c, status=P.NOT_READ, adds=False)
    under = bool(c['change'] < -ADDS_BAR)
    se_ok = bool(c['improves'])
    return dict(c, status='read', under_bar=under, beyond_se=se_ok, adds=bool(under and se_ok),
                near_tie=bool(under != se_ok))


def against_reference(cell_v: Mapping[str, Mapping[str, float]], ref_v: Mapping[str, Mapping[str, float]],
                      spread: float, reference: str) -> dict:
    """The cell against its own reference at the pulse (CALYX_BASE; the rulings' edit 3), in `adds_to_fitted`'s form:
    'under_reference' where the mean change on T is below -IMPROVE_SE standard errors and below -ADDS_BAR. For a BK
    cell it is "adds". A description, for (c)'s sentence 'past 1000 megamat falls no further by the bar'."""
    r = adds_to_fitted(cell_v, ref_v, spread)
    return dict(r, reference=reference, under_reference=bool(r.get('adds')))


def cost_shrinks(cell_v: Mapping[str, Mapping[str, float]], half_v: Mapping[str, Mapping[str, float]],
                 ref_cost: float, ref_by_wiring: Optional[Mapping[str, float]] = None,
                 wirings: Optional[Sequence[str]] = None, other_ref_cost: Optional[float] = None) -> dict:
    """"The pulse's cost shrinks with the term" (point shrink_reading, made precise): on each of `wirings` (default the
    eight) the cell's megamat stage error at the pulse less its own half-second value, strictly under SHRINK_SHARE of
    the reference's fixed cost (`ref_cost`, the lock's; a change below zero counts as under), on SHRINK_MIN_WIRINGS or
    more; 'not read' without every wiring. Beside, in no letter: the same with each wiring's own reference cost
    (`ref_by_wiring`: 'n_under_own_reference', 'shrinks_own_reference') and, for a BK cell, with the family's calyx's
    cost (`other_ref_cost`: 'n_under_other_reference', 'shrinks_other_reference'); `near_tie` where the count is at the
    need or one under it (the readings that differ are near-ties in `near_ties_of`)."""
    from experiments import E136_stage_population_fit as F
    ws = [str(w) for w in (F.WIRINGS if wirings is None else wirings)]
    miss = [w for w in ws if w not in cell_v or w not in half_v]
    if miss:
        return dict(status=P.NOT_READ, missing=miss, shrinks=False)
    ch = {w: float(cell_v[w]['stage']) - float(half_v[w]['stage']) for w in ws}
    level = SHRINK_SHARE * float(ref_cost)
    n = int(sum(1 for v in ch.values() if v < level))
    rec = dict(status='read', changes=ch, mean_change_T=float(np.mean([ch[w] for w in F.T_WIRINGS if w in ch])),
               mean_change_8=float(np.mean(list(ch.values()))), ref_cost=float(ref_cost), level=level, n_under=n,
               n_wirings=len(ws), min_wirings=SHRINK_MIN_WIRINGS, shrinks=bool(n >= SHRINK_MIN_WIRINGS),
               near_tie=bool(n in (SHRINK_MIN_WIRINGS - 1, SHRINK_MIN_WIRINGS)))
    if ref_by_wiring:
        own = [w for w in ws if w in ref_by_wiring and ch[w] < SHRINK_SHARE * float(ref_by_wiring[w])]
        rec.update(n_under_own_reference=len(own), shrinks_own_reference=bool(len(own) >= SHRINK_MIN_WIRINGS))
    if other_ref_cost is not None:
        lv = SHRINK_SHARE * float(other_ref_cost)
        k = int(sum(1 for v in ch.values() if v < lv))
        rec.update(other_ref_cost=float(other_ref_cost), other_level=lv, n_under_other_reference=k,
                   shrinks_other_reference=bool(k >= SHRINK_MIN_WIRINGS))
    return rec


def cost_by_stage(cell_v: Mapping[str, Mapping[str, float]], half_v: Mapping[str, Mapping[str, float]],
                  ref_pulse: Mapping[str, Mapping[str, float]], ref_half: Mapping[str, Mapping[str, float]],
                  keys: Sequence[str] = VALUE_KEYS) -> dict:
    """Each value's own cost of the pulse on T's mean (the rulings' edit 3; a description, no class reads it): per key
    of `keys` (megamat's stage error, 'downstream' and each stage) the cell's mean over T at the pulse less its
    half-second mean ('cell'), its reference's the same from the lock ('reference') and 'under_half' (the cell's under
    half of the reference's). 'not read' without every wiring of T."""
    from experiments import E136_stage_population_fit as F
    T = F.T_WIRINGS
    if any(w not in cell_v or w not in half_v for w in T):
        return dict(status=P.NOT_READ)
    out = dict(status='read')
    for k in keys:
        if not all(k in cell_v[w] and k in half_v[w] for w in T):
            continue
        cc = t_mean(cell_v, k) - t_mean(half_v, k)
        rc = t_mean(ref_pulse, k) - t_mean(ref_half, k)
        out[k] = dict(cell=float(cc), reference=float(rc), under_half=bool(cc < SHRINK_SHARE * rc))
    return out


def part_p_rule(adds: Mapping[str, Mapping], t_means: Mapping[str, float]) -> Optional[List[str]]:
    """Part P's cells (point part_p_cells, as locked; the ruling names them once part M's 48 reads are in, since a cell
    is scored on its eight megamat reads, and no score on T's four alone is made): None until every cell's 'adds' is
    read or its hold fails; then the cells that add, the lowest mean over T of megamat's stage error at the pulse first
    (`t_means`, against the held-out half), ties by the entry's order, at most P_MAX_CELLS; [] where none adds. A cell
    without 'adds' for a failed hold is not among them."""
    st = {c: (adds.get(c) or {}).get('status') for c in CELLS}
    if any(s not in ('read', P.HOLD_FAILS) for s in st.values()):
        return None
    adding = [c for c in CELLS if st[c] == 'read' and adds[c].get('adds')]
    return sorted(adding, key=lambda c: (t_means[c], CELLS.index(c)))[:P_MAX_CELLS]


def part_p_order(adds: Mapping[str, Mapping], t_held: Mapping[str, float], t_fit: Mapping[str, float],
                 p_cells: Optional[Sequence[str]]) -> dict:
    """Beside part P's cells (the rulings' edit 6): every cell that adds with its mean over T against the held-out half
    and against the fit half, both orders, the adders outside part P's two ('unread_adders': named, not read; their
    panels would be a new proposal) and `near_tie` where the two lowest differ between the halves (part P still reads
    the lock's two)."""
    adding = [c for c in CELLS if (adds.get(c) or {}).get('status') == 'read' and adds[c].get('adds')]
    held = sorted(adding, key=lambda c: (t_held.get(c, np.inf), CELLS.index(c)))
    fit = sorted(adding, key=lambda c: (t_fit.get(c, np.inf), CELLS.index(c)))
    have_fit = all(c in t_fit for c in adding)
    return dict(cells=[dict(cell=c, mean_T_held=t_held.get(c), mean_T_fit=t_fit.get(c)) for c in adding],
                order_held=held, order_fit=fit if have_fit else None,
                unread_adders=[c for c in adding if p_cells is not None and c not in p_cells],
                near_tie=bool(have_fit and set(held[:P_MAX_CELLS]) != set(fit[:P_MAX_CELLS])))


B_READINGS: Dict[str, str] = {'megamat only': 'a panel pays', "one stage at another's cost": 'a stage pays',
                              "strength at another view's cost": 'a view pays'}


def b_reading(rec: Mapping) -> str:
    """How a cell of part P's that adds and does not hold reads (point holds_class; the rulings' edit 5): 'a panel
    pays', 'a stage pays', 'a view pays', 'outside a band' ('no class' for a realism band that the family keeps:
    written '(b), outside a band' and posted with its 'Realism flag:'), or its class as it reads."""
    cls = str(rec.get('cls'))
    if cls in B_READINGS:
        return B_READINGS[cls]
    if cls == 'no class' and any(str(r).startswith('leaves a realism band') for r in rec.get('reasons') or []):
        return 'outside a band'
    return cls


def letter_of(identity_exact: bool, adds: Mapping[str, Mapping], p_cells: Optional[Sequence[str]],
              e139: Mapping[str, Mapping], waits: Sequence[str] = (),
              described: Optional[Mapping[str, Mapping]] = None) -> dict:
    """The first of (z), (a), (b), (c) that applies: (z) an identity fails; (c) no cell adds (every cell's 'adds' read
    or its hold failed); (a) a cell of part P's that adds is classed 'holds' against the family at the pulse (E139's,
    `e139`: per cell its record with 'status', 'cls' and 'panels_read'), with every panel read; (b) the cells of part
    P read and none holds (a cell whose hold fails has no class, and counts as read where another is); None while a
    class it needs is not read, or while `waits` names a failed hold of a reference or a failed record check.

    The rulings' edits 4 and 5: `described` gives per cell without 'adds' for a failed hold its 'adds_described' (the
    values as read); where no cell adds and a described cell is under the bar, the letter is None and 'waits' names
    it (a planner's word); a (c) carries 'unclassed', those cells with their reads. 'b_reading' gives, per cell of part
    P's read with every panel and not holding, how it reads (`b_reading`)."""
    described = described or {}
    if not identity_exact:
        return dict(letter='z', adding=[], holding=[], waits=list(waits))
    if waits:
        return dict(letter=None, adding=[], holding=[], waits=list(waits))
    st = {c: (adds.get(c) or {}).get('status') for c in CELLS}
    if any(s not in ('read', P.HOLD_FAILS) for s in st.values()):
        return dict(letter=None, adding=[], holding=[], waits=[])
    adding = [c for c in CELLS if st[c] == 'read' and adds[c].get('adds')]
    unclassed = [dict(cell=c, reads=(adds.get(c) or {}).get('reads') or [], adds_described=described.get(c))
                 for c in CELLS if st[c] == P.HOLD_FAILS]
    if not adding:
        under = [c for c in CELLS if st[c] == P.HOLD_FAILS and (described.get(c) or {}).get('under_bar')]
        if under:
            return dict(letter=None, adding=[], holding=[], unclassed=unclassed,
                        waits=[f"{c}: no 'adds' for a failed hold, and under the fitted model by more than {ADDS_BAR} "
                               "on T's mean as read (a planner's word)" for c in under])
        return dict(letter='c', adding=[], holding=[], waits=[], unclassed=unclassed)
    cells = list(p_cells or [])
    read = {c: e139.get(c) or {} for c in cells}
    full = [c for c in cells if read[c].get('status') == 'read' and read[c].get('panels_read')]
    # a cell of part P's whose hold fails on a read its class names has no class: neither holds nor fails to
    no_class = [c for c in cells if read[c].get('status') == P.HOLD_FAILS and read[c].get('panels_read')]
    holding = [c for c in full if read[c].get('cls') == 'holds']
    br = {c: b_reading(read[c]) for c in full if c not in holding}
    if holding:
        return dict(letter='a', adding=adding, holding=holding, waits=[], b_reading=br)
    if cells and full and len(full) + len(no_class) == len(cells):
        return dict(letter='b', adding=adding, holding=[], waits=[], no_class=no_class, b_reading=br)
    if cells and no_class and len(no_class) == len(cells):
        return dict(letter=None, adding=adding, holding=[], waits=[f'a hold fails on {c}' for c in no_class])
    return dict(letter=None, adding=adding, holding=[], waits=[])


def near_ties_of(adds: Mapping[str, Mapping], adds_pn: Mapping[str, Mapping], shrinks: Mapping[str, Mapping],
                 letter: Optional[str], letter_pn: Optional[str]) -> List[str]:
    """The near-ties, written and changing no letter: a letter that differs with the PN dendrites over 0.5 to 3 s;
    'adds' that differs between the two PN readings; a cell under the bar by the mean but not by the standard errors,
    or the reverse; a count of 'the pulse's cost shrinks' at the need or one under it (6 or 5 of 8); and (the rulings'
    edit 3) 'shrinks' that differs between the fixed cost and each wiring's own, or, for a BK cell, between the two
    references' costs. Part P's order between the halves is added by `classes_of`."""
    out = []
    if letter is not None and letter_pn is not None and letter != letter_pn:
        out.append(f'the letter differs with the PN dendrites over 0.5 to 3 s ({letter} against {letter_pn})')
    for c in CELLS:
        a, b = adds.get(c) or {}, adds_pn.get(c) or {}
        if a.get('status') == 'read' and b.get('status') == 'read' and bool(a['adds']) != bool(b['adds']):
            out.append(f"'adds' for {c} differs with the PN dendrites over 0.5 to 3 s ({a['adds']} against "
                       f"{b['adds']})")
        if a.get('status') == 'read' and a.get('near_tie'):
            out.append(f"'adds' for {c}: the mean change {a['change']:+.4f} against the bar -{ADDS_BAR} and "
                       f"{IMPROVE_SE:g} standard errors ({a['se']:.4f}): one holds, the other not")
        s = shrinks.get(c) or {}
        if s.get('status') != 'read':
            continue
        if s.get('near_tie'):
            out.append(f"'the pulse's cost shrinks' for {c}: {s['n_under']} of {s['n_wirings']} wirings")
        if 'shrinks_own_reference' in s and bool(s['shrinks']) != bool(s['shrinks_own_reference']):
            out.append(f"'the pulse's cost shrinks' for {c} differs between the fixed cost ({s['n_under']} of "
                       f"{s['n_wirings']}) and each wiring's own ({s['n_under_own_reference']})")
        if 'shrinks_other_reference' in s and bool(s['shrinks']) != bool(s['shrinks_other_reference']):
            out.append(f"'the pulse's cost shrinks' for {c} differs between the fitted model's cost ({s['n_under']} "
                       f"of {s['n_wirings']}) and the family's calyx's ({s['n_under_other_reference']})")
    return out


def hard_to_defend(reads: pd.DataFrame) -> pd.DataFrame:
    """Beside, as named in advance: per read the largest spike counts with APL on and off at the flies' pulse and the
    PN spontaneous rate (the mean over glomeruli and odors of the PN dendrites' settled pre-odor means, APL on)."""
    rows = []
    for r in reads.itertuples():
        run = P.load_read_run(str(r.tag), dirs=read_dirs(), windows=False)
        sp = float(run.conditions['on']['pn_pre'].to_numpy(dtype=float).mean()) if run is not None else np.nan
        rows.append(dict(tag=r.tag, arm=r.arm, panel=r.panel, wiring=r.wiring,
                         max_count_on=getattr(r, 'max_count_on', np.nan),
                         max_count_off=getattr(r, 'max_count_off', np.nan), pn_spont_mean=sp))
    return pd.DataFrame(rows)


def against_fitted(F, arm: str, mega: Mapping, pv: Mapping, spreads: Mapping[str, float],
                   stages: Sequence[str]) -> dict:
    """A cell that adds against the fitted model at the pulse (E174's reading, at the pulse; the rulings' edit 5):
    megamat's stage error, each stage and each held-out panel of E136's HOLDS_PANELS on hand, by E136's `compare` on T
    with the pulse's spreads (the fitted model's panels are E175's reads): 'stage_worse' (megamat's stage error as
    'stage', and each stage, worse than the fitted model's by more than its spread), 'panel_worse', 'panels_missing'.
    A description, in no letter."""
    T = F.T_WIRINGS
    a, f = mega.get(arm), mega.get(FITTED)
    if not a or not f:
        return dict(status=P.NOT_READ)
    out = dict(status='read', megamat=F.compare({w: v['stage'] for w, v in a.items()},
                                                {w: v['stage'] for w, v in f.items()}, spreads.get('stage', np.nan), T))
    out['stages'] = {s: F.compare({w: v[s] for w, v in a.items()}, {w: v[s] for w, v in f.items()},
                                  spreads.get(s, np.nan), T) for s in stages}
    pa, pf = pv.get(arm) or {}, pv.get(FITTED) or {}
    out['panels'], missing = {}, []
    for key in F.HOLDS_PANELS:
        k = '/'.join(key)
        if key not in pa or key not in pf:
            missing.append(k)
            continue
        out['panels'][k] = F.compare(pa[key], pf[key], spreads.get(k, np.nan), T)
    out['stage_worse'] = (['stage'] if out['megamat'].get('worse_than_spread') else []) + \
        [s for s, v in out['stages'].items() if v.get('worse_than_spread')]
    out['panel_worse'] = [k for k, v in out['panels'].items() if v.get('complete') and v.get('worse_than_spread')]
    out['panels_missing'] = missing
    return out


def record_check(lock: Mapping, mega: Mapping, spreads: Mapping[str, float],
                 checks: Mapping[str, Optional[float]]) -> dict:
    """The record's check (point adds_reading; the rulings' edit 2): the score's own values against the lock's within
    RECORD_TOL: each reference's mean over T at the pulse as the score makes it (`mega`) against the lock's
    reference_values.t_means; the family's spread of megamat's stage error at the pulse (`spreads`) against the SD
    (ddof 1) of the lock's eight family values at the pulse; and every value of `values_check` (`checks`: the cells'
    and the references' half-second values made again) on hand and at most RECORD_TOL. 'passes' false is an error of
    the score's path, posted before any class is read: the letter waits; it is not (z)."""
    from experiments import E136_stage_population_fit as F
    items = []
    for b in REFERENCES:
        want = float(lock['reference_values']['t_means'][b]['pulse'])
        v = mega.get(b) or {}
        got = t_mean(v) if all(w in v for w in F.T_WIRINGS) else None
        items.append(dict(item=f'{b} at the pulse, mean over T', value=got, lock=want,
                          ok=bool(got is not None and abs(got - want) <= RECORD_TOL)))
    fam = lock['reference_values']['values'][FAMILY]['pulse']
    want = float(np.std([float(fam[w]['stage']) for w in F.WIRINGS], ddof=1))
    got = spreads.get('stage')
    got = None if got is None or not np.isfinite(got) else float(got)
    items.append(dict(item="the family's spread at the pulse", value=got, lock=want,
                      ok=bool(got is not None and abs(got - want) <= RECORD_TOL)))
    for k in [f'{c}@0.5s' for c in CELLS] + [f'{b}@0.5s' for b in REFERENCES]:
        v = checks.get(k)
        items.append(dict(item=f'{k} made again, largest difference over the eight', value=v, lock=0.0,
                          ok=bool(v is not None and np.isfinite(v) and v <= RECORD_TOL)))
    failed = [x['item'] for x in items if not x['ok']]
    return dict(passes=not failed, items=items, failed=failed, tol=RECORD_TOL)


def classes_of(F, S: Mapping, reads: pd.DataFrame, refs_reads: pd.DataFrame, lock: Mapping,
               identity_exact: bool, record: Optional[Mapping] = None) -> dict:
    """The classes, part P's cells and the letter from the score's values, as `part_score` gives them or planted. `S`
    holds 'stages'; 'mega' and 'mega_pn' (per name, the cells' arms and REFERENCES, its megamat values at the pulse
    against the held-out half, E136's `megamat_values`, as saved / with the PN dendrites over 0.5 to 3 s); 'mega_fit'
    (optional: the same against the fit half, for `part_p_order`); 'spreads' and 'spreads_pn' (over the family's eight
    wirings at the pulse: 'stage', 'downstream', the stages and each held-out panel's 'input/panel/condition'); 'guard'
    and 'g_spreads' (rule 3's guard: per name the values on every view); 'pv' and 'g_pv' (per name the panels on hand,
    the fitted model's included); 'flags' (per name, per wiring its APL16 read's realism flag). `reads` is this
    experiment's reads_table, `refs_reads` E175's (the references' holds); `record` the record's check
    (`record_check`: where it fails the letter waits). Every class needs every read it names ('not read' before), and
    none reads a wiring whose hold fails (E175's `failed_holds`).

    The rulings' additions, beside the letter: per cell 'cost_by_stage', 'against_reference', 'adds_described' (a
    failed hold on T), 'against_fitted' (a cell that adds); 'part_p_order'; 'outcomes_beside' with 'd_with_term',
    'd_pn_stages', 'c_past_1000', 'c_cost_not_terms' and 'holds_fail_other'; 'a_at_a_cost' and
    'b_no_worse_than_fitted'."""
    stages = tuple(S['stages'])
    W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
    have = set(reads.tag.astype(str)) if len(reads) and 'tag' in reads else set()
    fh = P.failed_holds(reads)
    bad = P.failed_tags(fh)
    have_ref = set(refs_reads.tag.astype(str)) if len(refs_reads) and 'tag' in refs_reads else set()
    fh_ref = P.failed_holds(refs_reads[refs_reads.arm.astype(str).isin(REFERENCES)]) if len(refs_reads) else {}
    # the letter waits on a failed hold of a reference read a class takes: the fitted model on megamat ('adds'), the
    # family on every panel (E139's classes); the family's calyx at 1000 enters through the lock's values only
    waits = [t for t in P.failed_tags(fh_ref) if (P.parse_tag(t).arm == FAMILY)
             or (P.parse_tag(t).arm == FITTED and P.parse_tag(t).panel == 'megamat')]
    mega, mega_pn = S['mega'], S['mega_pn']
    mega_fit = S.get('mega_fit') or {}
    half = {c: v for c, v in lock['half_second']['values'].items()}
    costs = lock['costs']['by_calyx']
    refv = lock['reference_values']['values']

    def tags(*groups) -> List[str]:
        return [P.read_tag(P.ReadPt(a, p, w)) for a, p, ws in groups for w in ws]

    def status(*groups) -> Tuple[str, List[str]]:
        return P.class_status(tags(*groups), have, bad)

    def ref_status(name: str, ws: Sequence[str], panels: Sequence[str] = ('megamat',)) -> Tuple[str, List[str]]:
        return P.class_status(tags(*[(name, p, ws) for p in panels]), have_ref, P.failed_tags(fh_ref))

    def on_hand(arm: str, panel: str) -> bool:
        return all(t in have for t in tags((arm, panel, W)))

    adds, adds_pn, shrinks, e139, classes, described, byst, agref = {}, {}, {}, {}, {}, {}, {}, {}
    for c in CELLS:
        a = arm_name(c)
        calyx, term, gain = parse_cell(c)
        b = CALYX_BASE[calyx]
        rec = dict(cell=c, arm=a, calyx=calyx, term=term, gain=gain, base=b)
        st = status((a, 'megamat', T))
        rst = ref_status(FITTED, T)
        for out, m in ((adds, mega), (adds_pn, mega_pn)):
            if st[0] != 'read':
                out[c] = dict(status=st[0], reads=st[1], adds=False)
            elif rst[0] != 'read':
                out[c] = dict(status=rst[0], reads=rst[1], adds=False)
            elif not m.get(a) or not m.get(FITTED) or not S['spreads']:
                out[c] = dict(status=P.NOT_READ, reads=['the values at the pulse'], adds=False)
            else:
                out[c] = adds_to_fitted(m[a], m[FITTED], S['spreads']['stage'] if m is mega
                                        else S['spreads_pn']['stage'], T)
        rec['adds'], rec['adds_pn_record'] = adds[c], adds_pn[c]
        # a failed hold on T: 'adds' on the values as read, described (the rulings' edit 4)
        if st[0] == P.HOLD_FAILS and rst[0] == 'read' and mega.get(a) and mega.get(FITTED) and S['spreads'] \
                and all(w in mega[a] for w in T):
            described[c] = dict(adds_to_fitted(mega[a], mega[FITTED], S['spreads']['stage'], T), status='described')
            rec['adds_described'] = described[c]
        st8 = status((a, 'megamat', W))
        if st8[0] != 'read':
            shrinks[c] = dict(status=st8[0], reads=st8[1], shrinks=False)
        elif not mega.get(a):
            shrinks[c] = dict(status=P.NOT_READ, reads=['the values at the pulse'], shrinks=False)
        else:
            own = {w: refv[b]['pulse'][w]['stage'] - refv[b]['0.5s'][w]['stage'] for w in W}
            shrinks[c] = cost_shrinks(mega[a], half[c], costs[calyx], own, W,
                                      other_ref_cost=costs['F'] if calyx == 'BK' else None)
        rec['shrinks'] = shrinks[c]
        # beside: each value's own cost of the pulse, and the cell against its own reference at the pulse
        if st[0] == 'read' and mega.get(a):
            byst[c] = cost_by_stage(mega[a], half[c], refv[b]['pulse'], refv[b]['0.5s'])
        else:
            byst[c] = dict(status=st[0] if st[0] != 'read' else P.NOT_READ)
        rst_b = ref_status(b, T)
        if st[0] == 'read' and rst_b[0] == 'read' and mega.get(a) and mega.get(b) and S['spreads']:
            agref[c] = against_reference(mega[a], mega[b], S['spreads']['stage'], b)
        else:
            agref[c] = dict(status=st[0] if st[0] != 'read' else (rst_b[0] if rst_b[0] != 'read' else P.NOT_READ),
                            reference=b, under_reference=False)
        rec['cost_by_stage'], rec['against_reference'] = byst[c], agref[c]
        # E139's classes against the family at the pulse (E136's classify through E175's `_fall_record`), with the
        # panels on hand: the cell's part P reads and E175's family reads
        groups = [(a, 'megamat', W)] + [(a, p, W) for p in PART_PANELS['P'] if on_hand(a, p)]
        st_e = status(*groups)
        fst = ref_status(FAMILY, W)
        if fst[0] != 'read':
            st_e = fst
        fr, _ = P._fall_record(F, a, mega.get(a), mega.get(FAMILY), stages, S['spreads'], S['pv'], S['guard'],
                               S['g_pv'], S['g_spreads'], S['flags'], st_e)
        panels_read = all(on_hand(a, p) for p in PART_PANELS['P'])
        e139[c] = dict(fr, panels_read=panels_read)
        rec['e139'] = e139[c]
        rec['failed_holds'] = fh.get(a, {})
        classes[c] = rec
    t_means = {c: t_mean(mega[arm_name(c)]) for c in CELLS if mega.get(arm_name(c))
               and all(w in mega[arm_name(c)] for w in T)}
    t_fit = {c: t_mean(mega_fit[arm_name(c)]) for c in CELLS if mega_fit.get(arm_name(c))
             and all(w in mega_fit[arm_name(c)] for w in T)}
    p_cells = part_p_rule(adds, t_means) if all(c in t_means or (adds[c].get('status') == P.HOLD_FAILS)
                                                for c in CELLS) else None
    order = part_p_order(adds, t_means, t_fit, p_cells)
    L = letter_of(identity_exact, adds, p_cells, e139, waits, described)
    L_pn = letter_of(identity_exact, adds_pn, p_cells, e139, waits, described)
    if record is not None and not record.get('passes'):
        msg = [f"the record's check fails: {x}" for x in record.get('failed') or []]
        L = dict(L, letter=None if L['letter'] != 'z' else 'z', waits=list(L['waits']) + msg)
        L_pn = dict(L_pn, letter=None if L_pn['letter'] != 'z' else 'z')
    # (d) and (e) as locked, and the rulings' sentences of (c) and (d) (edit 3) and the failed holds at 3141 (edit 4)
    beside_d = [c for c in CELLS if shrinks[c].get('status') == 'read' and shrinks[c].get('shrinks')]
    beside_e = [c for c in CELLS if parse_cell(c)[1] == LARGEST_TERM and fh.get(arm_name(c))]
    with_term = {}
    for calyx in ('F', 'BK'):
        for gain in sorted({parse_cell(c)[2] for c in CELLS if parse_cell(c)[0] == calyx}):
            grp = sorted([c for c in CELLS if parse_cell(c)[0] == calyx and parse_cell(c)[2] == gain],
                         key=lambda c: parse_cell(c)[1])
            cs = [byst[c].get('stage', {}).get('cell') if byst[c].get('status') == 'read' else None for c in grp]
            ref = float(costs[calyx])
            with_term[f'{calyx}_g{_num(gain)}'] = dict(
                reference=ref, cells=dict(zip(grp, cs)),
                falls_in_order=None if any(x is None for x in cs) else bool(all(
                    x > y for x, y in zip([ref] + cs[:-1], cs))))
    d_pn = {c: dict(pn_dendrite=byst[c].get('pn_dendrite', {}).get('under_half'),
                    pn_bouton=byst[c].get('pn_bouton', {}).get('under_half')) for c in beside_d}
    for v in d_pn.values():
        v['both'] = bool(v['pn_dendrite'] and v['pn_bouton'])
    past = {}
    for calyx in ('F', 'BK'):
        grp = [c for c in CELLS if parse_cell(c)[0] == calyx]
        if any(agref[c].get('under_reference') for c in grp):
            past[calyx] = False
        elif all(agref[c].get('status') == 'read' for c in grp):
            past[calyx] = True
        else:
            past[calyx] = None
    s_read = all(shrinks[c].get('status') in ('read', P.HOLD_FAILS) for c in CELLS)
    beside = dict(d=beside_d, e=beside_e, d_with_term=with_term, d_pn_stages=d_pn, c_past_1000=past,
                  c_cost_not_terms=(not beside_d) if s_read else None,
                  holds_fail_other=[c for c in CELLS if parse_cell(c)[1] != LARGEST_TERM and fh.get(arm_name(c))])
    # every cell that adds against the fitted model (edit 5)
    agf = {c: against_fitted(F, arm_name(c), mega, S['pv'], S['spreads'], stages) for c in L.get('adding') or []}
    a_cost = [c for c in L.get('holding') or [] if agf.get(c, {}).get('stage_worse') or
              agf.get(c, {}).get('panel_worse')] if L['letter'] == 'a' else []
    b_nw = [c for c in (L.get('b_reading') or {}) if agf.get(c, {}).get('status') == 'read'
            and not agf[c]['stage_worse'] and not agf[c]['panel_worse'] and not agf[c]['panels_missing']] \
        if L['letter'] == 'b' else []
    ties = near_ties_of(adds, adds_pn, shrinks, L['letter'], L_pn['letter'])
    if order['near_tie']:
        ties.append(f"part P's two lowest differ between the halves (held-out {order['order_held'][:P_MAX_CELLS]}, "
                    f"fit {order['order_fit'][:P_MAX_CELLS]}); part P reads the lock's two")
    return dict(classes=classes, adds={c: adds[c].get('adds') for c in CELLS}, t_means_pulse=t_means,
                t_means_pulse_fit=t_fit, part_p_cells=p_cells or [], part_p_named=p_cells is not None,
                part_p_order=order, outcome=L['letter'], letter=L, letter_pn_record=L_pn['letter'],
                outcomes_beside=beside, near_ties=ties, failed_holds=fh, reference_failed_holds=fh_ref,
                letter_waits=list(L['waits']), against_fitted=agf, a_at_a_cost=a_cost, b_no_worse_than_fitted=b_nw,
                record_check=record)


def values_check(F, stages: Sequence[str], lock: Mapping) -> dict:
    """The tables of record against the score's own reading of the same runs: E174's half-second values of the cells
    (its reads re-scored through E174's loaders) and E175's references' twins at 0.5 s, against the lock's (the largest
    absolute difference of the stage error per name over the eight wirings; None where not on hand)."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E174_pn_gain_ladder as L
    L.register_variants(F, list(CELLS))
    E139.register_variants(F, [P.BASES['calyx1000'].twin[1]])
    out = {}
    for c in CELLS:
        sc = F.score_megamat(c, stages, 'held', F.WIRINGS)
        if sc is None:
            out[f'{c}@0.5s'] = None
            continue
        v = F.megamat_values(sc, stages, F.WIRINGS)
        out[f'{c}@0.5s'] = max(abs(v[w]['stage'] - lock['half_second']['values'][c][w]['stage']) for w in F.WIRINGS)
    for b in REFERENCES:
        tn = F.FAMILY if P.BASES[b].twin[0] == 'E134' else P.BASES[b].twin[1]
        sc = F.score_megamat(tn, stages, 'held', F.WIRINGS)
        if sc is None:
            out[f'{b}@0.5s'] = None
            continue
        v = F.megamat_values(sc, stages, F.WIRINGS)
        out[f'{b}@0.5s'] = max(abs(v[w]['stage'] - lock['reference_values']['values'][b]['0.5s'][w]['stage'])
                               for w in F.WIRINGS)
    return out


WITHOUT_ODOR = 'aa'


def description_tables(F, stages: Sequence[str], names: Mapping[str, str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """The two descriptions (the rulings' edit 7; no class reads them): megamat's stages on every view for every cell
    and reference at the pulse against the held-out half (E174's `megamat_view_rows`; score_megamat_views.csv), and
    the KC somata with and without aa's entry on T against the held-out half (E136's `stage_without_odor`, as E177's
    score gives it; score_without_aa.csv). `names`: per cell arm or reference, its registered name as saved. A name not
    read gives a row with a 'note'."""
    from experiments import E174_pn_gain_ladder as L
    vrows, wrows = [], []
    for k, n in names.items():
        try:
            vrows += [dict(r, name=k) for r in L.megamat_view_rows(F, n, stages, 'held')]
        except Exception as e:   # a description: recorded, not fatal
            vrows.append(dict(name=k, variant=n, note=f'not read: {e!r}'[:300]))
        try:
            x = F.stage_without_odor(n, 'kc_soma', WITHOUT_ODOR, 'held', F.T_WIRINGS)
            if x is not None:
                wrows.append(x.assign(name=k))
        except Exception as e:   # a description: recorded, not fatal
            wrows.append(pd.DataFrame([dict(name=k, arm=n, note=f'not read: {e!r}'[:300])]))
    return pd.DataFrame(vrows), (pd.concat(wrows, ignore_index=True, sort=False) if wrows else pd.DataFrame())


def part_score(log=print) -> dict:
    """The score under the committed lock and the committed rulings, with part I exact and its windows equal for every
    code digest among the reads (`require_identity_of_reads`; (z) stops it). The cells' reads (registered as
    'E178:<arm>@<view>') and E175's reads of the references ('E175:<base>@<view>') through E136's score functions on
    strength by odor (E139's measure), the PN dendrites over 0 to 3 s and, beside, over 0.5 to 3 s: the megamat stages
    at the pulse against the held-out half, all flies and the fit half on the eight wirings, with the lock's half-second
    values beside (score_megamat.csv); the held-out panels of part P's cells, the family and the fitted model
    (score_panels.csv); the APL16 rows with the realism bands and the APL-effect statistics (score_apl16.csv); the
    largest spike counts and the PN spontaneous rate (score_hard_to_defend.csv); the descriptions
    (`description_tables`: score_megamat_views.csv, score_without_aa.csv); the record's check (`values_check`, then
    `record_check`) before the classes, part P's cells and the letter (`classes_of`, classes.json)."""
    from experiments import E139_normalization_ladder as E139
    t0 = time.time()
    lock = require_lock()
    rul = require_rulings(lock)
    reads = reads_table()
    ident = require_identity_of_reads(lock, reads)
    refs_reads = P.reads_table(P.out_dir())
    with P.e136() as F:
        F.require_gate()
        stages = stages_read(F)
        names = {a: {v: variant_name(a, v) for v in VIEWS} for a in ARMS}
        names.update({b: {v: P.variant_name(b, v) for v in VIEWS} for b in REFERENCES})
        for a in ARMS:
            for n in names[a].values():
                F.register_variant(n, load_variant_run)
        P.register(F, [n for b in REFERENCES for n in names[b].values()])
        mrows, mega_all = [], {}
        for key, d in names.items():
            for v, n in d.items():
                for half in ('held', None, 'fit'):
                    sc = F.score_megamat(n, stages, half, F.WIRINGS)
                    if sc is None:
                        continue
                    vals = F.megamat_values(sc, stages, F.WIRINGS)
                    mega_all[(key, v, half or 'all')] = vals
                    lab = dict(name=key, cell=cell_of_arm(key) if key in ARMS else '', view=v, half=half or 'all',
                               pulse='flies')
                    mrows += [dict(lab, wiring=w, **x) for w, x in vals.items()]
                    mrows.append(dict(lab, wiring='common', stage=sc['stage_error'],
                                      **{s: sc[f'{s}_error'] for s in stages}))
        for c in CELLS:
            for w, x in lock['half_second']['values'][c].items():
                mrows.append(dict(name=arm_name(c), cell=c, view='E174 of record', half='held', pulse='0.5 s',
                                  wiring=w, **x))
        mega = {k: mega_all[(k, P.RECORD, 'held')] for k in names if (k, P.RECORD, 'held') in mega_all}
        mega_pn = {k: mega_all[(k, VIEWS[1], 'held')] for k in names if (k, VIEWS[1], 'held') in mega_all}
        mega_fit = {k: mega_all[(k, P.RECORD, 'fit')] for k in names if (k, P.RECORD, 'fit') in mega_all}
        guard = {}
        for k in list(ARMS) + [FAMILY]:
            sc = F.score_megamat(names[k][P.RECORD], stages, 'held', F.WIRINGS, views=None)
            if sc is not None:
                guard[k] = F.megamat_values(sc, stages, F.WIRINGS)

        def spreads_of(fam, keys):
            return {k: F._sd(v[k] for v in fam.values()) for k in keys} if fam else {}

        spreads = spreads_of(mega.get(FAMILY, {}), ['stage', 'downstream', *stages])
        spreads_pn = spreads_of(mega_pn.get(FAMILY, {}), ['stage', 'downstream', *stages])
        g_spreads = spreads_of(guard.get(FAMILY, {}), ['stage', *stages])
        # the held-out panels: the cells', the family's and (the rulings' edit 5) the fitted model's, E175's reads
        p_names = list(ARMS) + [FAMILY, FITTED]
        prow = [F.score_panels(names[k][P.RECORD]) for k in p_names]
        panels = pd.concat([p for p in prow if len(p)], ignore_index=True) if any(len(p) for p in prow) else \
            pd.DataFrame()
        pv = {k: F.panel_values(panels, names[k][P.RECORD]) for k in p_names}
        grow = [F.score_panels(names[k][P.RECORD], views=None) for k in p_names]
        g_panels = pd.concat([p for p in grow if len(p)], ignore_index=True) if any(len(p) for p in grow) else \
            pd.DataFrame()
        g_pv = {k: F.panel_values(g_panels, names[k][P.RECORD]) for k in p_names}
        for key in F.SCORED_PANELS:
            k = '/'.join(key)
            spreads[k] = F._sd(pv[FAMILY].get(key, {}).values())
            spreads_pn[k] = spreads[k]
            g_spreads[k] = F._sd(g_pv[FAMILY].get(key, {}).values())
        arows, parts, flags = [], {}, {}
        for k in p_names:
            r = F.apl16_rows(names[k][P.RECORD])
            if len(r):
                arows.append(r.assign(name=k))
                flags[k] = F.realism_of(r)
            runs = {w: F.load_read(F.ReadPoint(names[k][P.RECORD], 'apl16', w, None)) for w in F.WIRINGS}
            parts[k] = {w: E139.apl_effect_parts(E139.run_outputs(x)) for w, x in runs.items() if x is not None}
        apl = pd.concat(arows, ignore_index=True) if arows else pd.DataFrame()
        # the record's check before any class (the rulings' edit 2)
        checks = values_check(F, stages, lock)
        record = record_check(lock, mega, spreads, checks)
        if not record['passes']:
            log(f"score: the record's check fails (an error of the score's path; post it, and the letter waits): "
                f"{record['failed']}")
        S = dict(stages=stages, mega=mega, mega_pn=mega_pn, mega_fit=mega_fit, spreads=spreads, spreads_pn=spreads_pn,
                 guard=guard, g_spreads=g_spreads, pv=pv, g_pv=g_pv, flags=flags)
        K = classes_of(F, S, reads, refs_reads, lock, bool(ident['exact']), record)
        views_tab, without_aa = description_tables(F, stages, {k: names[k][P.RECORD] for k in names})
    pd.DataFrame(mrows).to_csv(out_dir() / 'score_megamat.csv', index=False)
    panels.to_csv(out_dir() / 'score_panels.csv', index=False)
    apl.to_csv(out_dir() / 'score_apl16.csv', index=False)
    views_tab.to_csv(out_dir() / 'score_megamat_views.csv', index=False)
    without_aa.to_csv(out_dir() / 'score_without_aa.csv', index=False)
    htd = hard_to_defend(reads) if len(reads) else pd.DataFrame()
    htd.to_csv(out_dir() / 'score_hard_to_defend.csv', index=False)
    out = dict(lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], stages=list(stages), measure='strength',
               spreads_pulse=spreads, spreads_pulse_pn_record=spreads_pn, **K,
               flagged=[dict(name=n, wiring=w, flag=f) for n, d in flags.items() for w, f in d.items() if f],
               apl_effect=parts, entry_check=lock['entry_check'],
               descriptions=dict(views='score_megamat_views.csv', without_aa='score_without_aa.csv',
                                 note='descriptions; no class reads them'),
               identity_of_reads=ident, concentrations=H.APPROX_CONC_NOTE)
    P._write_json(out_dir() / 'classes.json', out)
    P._write_json(out_dir() / 'provenance_score.json', dict(
        part='score', script=SCRIPT, lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
        code_digests=sorted(ident['digests']), seconds=round(time.time() - t0, 1), host=P._host(), time=P._now(),
        **P._commits()))
    log(f"score: outcome {K['outcome']} (PN over 0.5 to 3 s: {K['letter_pn_record']}), adds {K['adds']}, part P "
        f"{K['part_p_cells']} (named {K['part_p_named']}), beside d {K['outcomes_beside']['d']} e "
        f"{K['outcomes_beside']['e']}, waits {K['letter_waits']}, near-ties {len(K['near_ties'])} "
        f"({time.time() - t0:.0f} s)")
    return out


# ---------------------------------------------------------------------------
# the archive's variants

VARIANT_COLUMNS: Tuple[str, ...] = tuple(c for c in P.VARIANT_COLUMNS if c not in (
    'bouton_ves_p', 'bouton_tau_r', 'kc_refractory_period', 'kc_adapt_inc', 'kc_adapt_tau'))
# the columns taken from each read's run.json (the rulings' edit 8), the rest from its row in the reads
HOLD_FROM_RUN: Dict[str, str] = {'thr_factor': 'thr_factor', 'apl_factor': 'apl_factor', 'target_on': 'target_on',
                                 'target_off': 'target_off', 'at_bound_thr': 'at_bound_thr',
                                 'at_bound_apl': 'at_bound_apl', 'hold_n_sims': 'n_sims'}


def run_params(d: Mapping) -> Dict[str, object]:
    """A read's parameters from its run.json (`save_read`'s info): both conditions' absolute parameters ('off_' with
    APL off), the coordinates ('z_'), pn_inhadd and pn_inhsc, the pulse and its timing, and the hold's factors,
    targets, bounds and number of simulations."""
    out: Dict[str, object] = {}
    out.update({k: v for k, v in (d.get('params') or {}).items()})
    out.update({f'off_{k}': v for k, v in (d.get('params_off') or {}).items()})
    out.update({f'z_{k}': v for k, v in (d.get('z') or {}).items()})
    mk = d.get('model_kws') or {}
    out.update({k: mk[k] for k in ('pn_inhadd', 'pn_inhsc') if k in mk})
    if 'pulse' in d:
        out['pulse'] = d['pulse']
    out.update({k: v for k, v in (d.get('timing') or {}).items()})
    h = d.get('hold') or {}
    out.update({c: h[k] for c, k in HOLD_FROM_RUN.items() if k in h})
    return out


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json), with the tag, the arm (as 'variant'), its cell, calyx, term and gain, its base (E175's of the
    same calyx), the panel and wiring, and VARIANT_COLUMNS: the parameters from the run's run.json (`run_params`, the
    rulings' edit 8: both conditions' absolute parameters, 'off_' with APL off; the coordinates; pn_inhadd and
    pn_inhsc; the pulse's timing; the hold), the rest (the rates, the largest counts, the input's sha256, where, when
    and the commits) from the tag's row in the reads."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        pt = P.parse_tag(tag)
        cell = cell_of_arm(pt.arm)
        calyx, term, gain = parse_cell(cell)
        row = reads.loc[tag]
        frun = run_params(d)
        r = dict(tag=tag, variant=pt.arm, arm=pt.arm, cell=cell, calyx=calyx, term=term, gain=gain,
                 base=ARMS[pt.arm].base, panel=pt.panel, wiring=pt.wiring, part='read', subdir='read',
                 reading=d.get('reading', 'read'), model=d.get('model'))
        r.update({c: (frun[c] if c in frun else row[c] if c in row.index else None) for c in VARIANT_COLUMNS})
        rows.append(r)
    if unread:
        raise RuntimeError(f'runs in the archive with no row in the reads: {unread[:5]}')
    df = pd.DataFrame(rows)
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


# ---------------------------------------------------------------------------
# CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'step0', 'identity', 'rulings', 'M', 'P', 'score', 'variants', 'list'))
    ap.add_argument('--lane', help="a lane's name (parts M, P): '<host>' or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true', help="take the part's reads from the far end")
    ap.add_argument('--reclaim', action='store_true', help='take a claimed read (only after its lane is known dead)')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    ap.add_argument('--cells', nargs='+', help="part P's cells in place of the score's (E174's names)")
    ap.add_argument('--record', help="the planner's rulings record (JSON), for --part rulings")
    a = ap.parse_args(argv)
    if a.part == 'lock':
        make_lock()
    elif a.part == 'step0':
        part_step0()
    elif a.part == 'identity':
        part_identity()
    elif a.part == 'rulings':
        if not a.record:
            ap.error('--part rulings needs --record <json>')
        make_rulings_record(Path(a.record))
    elif a.part in PART_PANELS:
        if not a.lane:
            ap.error('--lane is required for the lanes')
        if a.cells:
            for c in a.cells:
                parse_cell(c)
                if c not in CELLS:
                    ap.error(f'{c} is not a cell of E178')
        part_lane(a.part, a.lane, reverse=a.reverse, reclaim=a.reclaim, max_rss_gb=a.max_rss_gb or None,
                  cells=a.cells)
    elif a.part == 'score':
        part_score()
    elif a.part == 'variants':
        write_variants()
    elif a.part == 'list':
        part_list()


if __name__ == '__main__':
    main()

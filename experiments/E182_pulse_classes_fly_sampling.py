#!/usr/bin/env python3
"""E182, the classes at the flies' pulses through the flies' sampling: every setting read at the flies' pulses on the
resamples of the megamat stage error through the flies' sampling, beside its half-second twin (experiment_priorities.md,
E182; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44; notes/new_directions_2026-12-13.md;
claimed by atlas 2026-12-13 13:07; code by atlas's Opus code subagent).

No simulation, no fit and no search: the recordings and the saved runs only, and no class of record changes. Every saved
read of the settings (SETTINGS) is read once against all the flies (E143's reading: `E143.read_runs`), and E143's 1000
resamples of its lock's flies change only the reference (E143's `resamples`, `weighted_values`): a resample's reference
is the drawn flies' mean view, in all the flies' one-fly units, never the model's reading or the unit.

Definitions (the entry's; fixed in experiments/E182_lock.json before any resampled number of E182's own is read;
OPEN_POINTS say where the code chose a reading the entry does not give):
- the settings (SETTINGS): every arm read at a flies' pulse with megamat on T (E175's nine, E176's step 2's two, E177's
  arms at the fitted model and its slowed arms, E178's six cells), each once, and their half-second twins on record
  (E134's family, E139's F_inhadd1000, E136's A1, E177's and E176's '-p05' reads, E174's cells);
- the wirings: T (P3, P4, M2, M3); a setting's value the mean over T of each wiring's error (E143's);
- the references: at each pulse the unrefitted family (E139's classes) and the fitted model ("adds", "stands in"), and
  each arm's own base (the own change);
- the records (`build_record`, OPEN_POINTS class_record): E136's `classify` on this code's values against E136's
  held-out half (the split of record), with the spreads of record at the pulse and the failed holds of record as fixed
  reasons; each class is recomputed on every resample by E143's `reclass` (E139's classes) or by the vectorized compare
  of the same record (`adds_classes`, `stands_in_classes`, `own_classes`);
- "a class stands through the flies": the scored class on 80 % or more of the resamples (E143's CLASS_SHARE); "a change
  stands": its 5 % to 95 % interval over the resamples excludes zero; a class that changes on more than a fifth of the
  resamples is a near-tie.

Design (CLI `--part`):
- lock (no statistic): the lock (definitions, the read list with every input file's sha256, seeds, OPEN_POINTS) to
  experiments/E182_lock.json and results/.../lock.json, the same bytes; commit the copy first;
- read (design item 2, under the committed lock): each saved read's views read once against all the flies, one file per
  setting and input in outputs/E182_pulse_classes_fly_sampling/views/ (E143's layout), each run's files checked against
  the lock's read list first;
- identities (design item 1, by code state; the gate as ruled, GATE_AS_RULED): identity_<digest[:12]>.csv and .json,
  with _records.csv and _shortcut.csv beside: against all the flies megamat's values return from every score table
  within EXACT_TOL; on E136's held-out half E143's check at the references (CHECK_REFERENCES) within CHECK_TOL; the four
  classes the letters read (LETTER_CLASSES) return on the split of record; E143's shares for the fitted model at 0.5 s
  return; every other held-half value and class of record is beside (the shortcut's check);
- rulings (`--record <json>`): the planner's rulings on OPEN_POINTS to experiments/E182_rulings.json and
  results/.../rulings.json, the same bytes; commit the copy;
- pulses, own, beside, classes (design items 3 to 6 and the outcomes): each refuses until the committed rulings record
  names the lock's sha256, the planner and a ruling for every open point (`require_rulings`), and until the identities
  of the code as it stands are complete and exact (`require_identity`).

The rulings (notes/E182_rulings.md; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 13:45;
experiments/E182_rulings.json), before any class of E182's own: the lock stands byte for byte, and where a ruling differs
from it the ruling is of record. Its six edits (notes/E182_rulings_draft.md, section 2):
1. identity 1's gate (`identity_values`), and a table's doubled wirings read once (`t_means`);
2. identity 2's gate (LETTER_CLASSES), and step 0's three classes as descriptions (`classes_of_record`);
3. the shortcut's check beside (`shortcut_table`), step 0's rows in the records table, the gate named in the record;
4. the class rows (`share_row`): how each is read (READ_AS), 'at the threshold', 'less exact', the panels, the bar;
5. the outcomes (`outcome_letters`, `f_reading`): (f)'s bound at 0.5 s and its margin, the threshold's marks, the
   limits in classes.json;
6. the tables (`write_tables`).

Outputs: <shared>/results/E182_pulse_classes_fly_sampling/ (lock.json, rulings.json, identity_*, read_summary.csv,
records*.json, changes*.csv, class_shares*.csv, own.csv, joint_splits.csv, classes.json, results_tables.md,
provenance_<part>.json); outputs/E182_pulse_classes_fly_sampling/views/ (each setting's parts per input, the flies').

Holds (CLAUDE.md, the entry): no simulation, no model run, no olfsysm change; nothing fitted, searched or chosen; no class
of record changes; only Pratyush's hemibrain (the family's wirings); Remy's processed data without the bouton fly
2022-10-21 fly02 (E134's lock); only Yang's processed products; the mixtures held out (read, not fitted).

Concentrations: megamat at 10^-3. Every share that reads the APL16 somata involves paa, euc and -aPine, whose model input
is the ORN data within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Usage (from the repository root, with -m; a few threads, under nice):
    ./venv/bin/python -u -m experiments.E182_pulse_classes_fly_sampling --part lock     # then commit the copy
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E182_pulse_classes_fly_sampling \\
        --part read|identities
    ./venv/bin/python -u -m experiments.E182_pulse_classes_fly_sampling --part rulings --record <json>  # commit it
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E182_pulse_classes_fly_sampling \\
        --part pulses|own|beside|classes|all
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import socket
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E182_pulse_classes_fly_sampling'
SCRIPT = 'experiments/E182_pulse_classes_fly_sampling.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E182_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E182_rulings.json'
CANONICAL_NAME = "the classes at the flies' pulses through the flies' sampling"
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44'
ENTRY = ("experiment_priorities.md item E182 (planned by a Fable subagent, claude-fable-5-2, spawned from viki "
         "2026-12-13 12:44; moved by viki 2026-12-13 13:06 under the idle-host rule; claimed by atlas 2026-12-13 13:07)")
NOTE = 'notes/new_directions_2026-12-13.md'
# test hooks: {'results': ..., 'local': ...} replace the folders
DIRS: Dict[str, Path] = {}

E134 = 'E134_population_baseline'
E136 = 'E136_stage_population_fit'
E139 = 'E139_normalization_ladder'
E143 = 'E143_megamat_fly_sampling'
E174 = 'E174_pn_gain_ladder'
E175 = 'E175_flies_pulse_stages'
E176 = 'E176_threshold_accommodation'
E177 = 'E177_bouton_depletion_pulses'
E178 = 'E178_additive_term_pulses'

PANEL = 'megamat'
FLIES, HALF = 'flies', 'half'
PULSES: Tuple[str, ...] = (FLIES, HALF)
SUFFIX: Dict[str, str] = {FLIES: 'flies', HALF: '0.5s'}
PULSE_WORDS: Dict[str, str] = {FLIES: "the flies' pulses", HALF: 'the half-second pulse'}
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
LOSS_STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
INPUTS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
ALL_INPUTS = INPUTS
MA = ('megamat', 'apl16')
MEGAMAT_ONLY = ('megamat',)
# the held-out panels of the classes (E136's HOLDS_PANELS) and the one beside (BESIDE_PANELS), as 'input/panel/condition'
HOLDS_KEYS: Tuple[str, ...] = ('validation2/validation2/on', 'mixtures/cmix/on', 'apl16/apl16/on', 'apl16/apl16/off')
BESIDE_KEYS: Tuple[str, ...] = ('mixtures/kmix/on',)
PANEL_KEYS = HOLDS_KEYS + BESIDE_KEYS

# E143's: the resamples (N_BOOT, BOOT_SEED, checked against E143's lock), the interval, the tolerance and the share
N_BOOT, BOOT_SEED = 1000, 0
CI: Tuple[float, float] = (0.05, 0.95)
CHECK_TOL = 0.02
CLASS_SHARE = 0.8          # "a class stands through the flies": the scored class on 80 % or more of the resamples
NEAR_TIE_SHARE = 0.8       # a class that changes on more than a fifth of the resamples is a near-tie
IMPROVE_SE = 2.0           # E136's
# "adds to the fitted model": under its megamat stage error by more than IMPROVE_SE standard errors and by the bar
# (E178's 0.030 at the flies' pulses, E174's 0.020 at 0.5 s)
ADDS_BAR: Dict[str, float] = {FLIES: 0.030, HALF: 0.020}
# "stands in for the rise" (E176's STANDS_IN_BAR): megamat's stage error not above the fitted model's by more than this
STANDS_IN_BAR = 0.020
WITHOUT_ODOR = 'aa'
# identity 3's tolerance on a share (the entry quotes E143's shares to whole percents)
SHARE_TOL = 0.005
HOLD_FAILS = 'no class: a hold fails'
NOT_READ = 'not read'
# the gate as ruled (notes/E182_rulings.md; experiments/E182_rulings.json, points identity_values, identity_classes):
# against all the flies every value returns within EXACT_TOL; on E136's held-out half E143's check at the references
# (CHECK_REFERENCES) within CHECK_TOL; the four classes the letters read (LETTER_CLASSES) return on the split of record
EXACT_TOL = 1e-9
DUPLICATE_TOL = 1e-12
CHECK_REFERENCES: Tuple[str, ...] = ('family@flies', 'fitted@flies', 'family@0.5s', 'fitted@0.5s')
LETTER_CLASSES: Tuple[Tuple[str, str], ...] = (('fitted@flies', 'e139'), ('fitted-dep0.01@flies', 'e139'),
                                               ('fitted@0.5s', 'e139'), ('fitted-dep0.01@0.5s', 'e139'))
GATE_AS_RULED = ("(z) is any of: (1) against all the flies, megamat's stage error or a stage's value differs from a "
                 'score table that holds it (E178\'s and E174\'s too) by more than EXACT_TOL (1e-9); (2) the family\'s '
                 "or the fitted model's megamat stage error on E136's held-out half differs from the scores' by more "
                 "than CHECK_TOL (0.02), at either pulse (E143's check); (3) one of the four classes the letters read "
                 '(LETTER_CLASSES: E139\'s of the fitted model and of the fitted model with depletion at 0.01, at each '
                 "pulse) does not return on the split of record; (4) E143's shares for the fitted model at 0.5 s do not "
                 'return (as locked). Every other held-half value and class of record is beside (the rulings, '
                 'identity_values and identity_classes)')
STEP0_DESCRIPTIONS: Tuple[str, ...] = ('family-dep0.01', 'family-ceil3', 'calyx1000-ceil3')
STEP0_SOURCE = 'E177 step 0 (without the guard; a description)'
# the class rows (the rulings, point shares): a share within AT_THRESHOLD of CLASS_SHARE is 'at the threshold' (two
# Monte-Carlo standard errors of a share of 0.8 over 1000 resamples)
AT_THRESHOLD = 0.025
READ_AS: Tuple[str, ...] = ('of record', 'of record, not returned on the split', 'fixed', 'step 0, a description',
                            'not of record', 'not read: keeps the rise')
# (f): a difference under F_MARGIN between the two settings' shares at either pulse is a near-tie
F_MARGIN = 0.05
IMPROVES_UNREAD = 'improves (held-out panels not all read)'
SHARE_LINE = ("A share is the fraction of E143's 1000 resamples of the flies on which the class by the shortcut is the "
              "class as scored by E136's reading of the held-out half.")
# the indices of the references after the resamples: all the flies, then the split of record (E136's held-out half;
# the held-out panels against all their flies, as scored)
CLASS_KINDS: Tuple[str, ...] = ('e139', 'adds', 'stands_in', 'own')
CLASS_WORDS: Dict[str, str] = {'e139': "E139's class against the family at the same pulse",
                               'adds': "\"adds to the fitted model\" (E178's at the flies' pulses, E174's at 0.5 s)",
                               'stands_in': "\"stands in for the rise\" (E176's)",
                               'own': "the own change at a held-out panel (E177's: nearer, further, within)"}


# ---------------------------------------------------------------------------
# the settings

@dataclass(frozen=True)
class Setting:
    """One setting read at one pulse.

    Attributes:
        name: '<arm>@flies' or '<arm>@0.5s' (the twin of 'X@flies' is 'X@0.5s').
        pulse: FLIES or HALF.
        source: the experiment whose class of record the setting has (E175, E176, E177, E178; E134, E136, E139, E174
            at 0.5 s).
        arm: its name there (the read tags' arm for a read of E175's runner; the registered name otherwise).
        loader: 'runner' (E175's runner's layout, `E175.load_read_run` from the source's folders) or 'e136' (E136's
            `load_read` of the registered name `arm`).
        base: its own base at the same pulse (a name of SETTINGS), or ''.
        inputs: the inputs read.
        group: what it belongs to, in words.
    """
    name: str
    pulse: str
    source: str
    arm: str
    loader: str
    base: str
    inputs: Tuple[str, ...]
    group: str


def _fl(arm: str, source: str, base: str, inputs: Tuple[str, ...], group: str) -> Setting:
    return Setting(f'{arm}@flies', FLIES, source, arm, 'runner', f'{base}@flies' if base else '', inputs, group)


def _hf(arm: str, source: str, src_arm: str, loader: str, base: str, inputs: Tuple[str, ...], group: str) -> Setting:
    return Setting(f'{arm}@0.5s', HALF, source, src_arm, loader, f'{base}@0.5s' if base else '', inputs, group)


SETTINGS: Tuple[Setting, ...] = (
    # E175's nine (its calyx at 1000's two depletions are E177's arms at the flies' pulses too: their megamat and APL16
    # reads E175's, their held-out panels E177's part A, read through E177's folders)
    _fl('family', 'E175', '', ALL_INPUTS, "E175's bases"),
    _fl('calyx1000', 'E175', '', ALL_INPUTS, "E175's bases"),
    _fl('fitted', 'E175', '', ALL_INPUTS, "E175's bases"),
    _fl('family-dep0.01', 'E175', 'family', MA, "E175's adaptations"),
    _fl('family-dep0.03', 'E175', 'family', MA, "E175's adaptations"),
    _fl('family-ceil3', 'E175', 'family', MA, "E175's adaptations"),
    _fl('calyx1000-dep0.01', 'E177', 'calyx1000', ALL_INPUTS, "E175's adaptations (panels E177's part A)"),
    _fl('calyx1000-dep0.03', 'E177', 'calyx1000', ALL_INPUTS, "E175's adaptations (panels E177's part A)"),
    _fl('calyx1000-ceil3', 'E175', 'calyx1000', MA, "E175's adaptations"),
    # E176's step 2
    _fl('calyx1000-a500t', 'E176', 'calyx1000', ALL_INPUTS, "E176's step 2"),
    _fl('calyx1000-kk0-a500t', 'E176', 'calyx1000', ALL_INPUTS, "E176's step 2"),
    # E177's at the fitted model (part A) and slowed (part C)
    _fl('fitted-dep0.01', 'E177', 'fitted', ALL_INPUTS, "E177's at the fitted model"),
    _fl('fitted-dep0.03', 'E177', 'fitted', MA, "E177's at the fitted model"),
    _fl('calyx1000-dep0.01-r3', 'E177', 'calyx1000', MA, "E177's slowed"),
    _fl('calyx1000-dep0.03-r3', 'E177', 'calyx1000', MA, "E177's slowed"),
    # E178's six cells (part M; part P's two on the held-out panels)
    _fl('F-a3141-g1', 'E178', 'calyx1000', MEGAMAT_ONLY, "E178's cells"),
    _fl('F-a10000-g1', 'E178', 'calyx1000', MEGAMAT_ONLY, "E178's cells"),
    _fl('BK-a3141-g0p36', 'E178', 'fitted', ALL_INPUTS, "E178's cells"),
    _fl('BK-a3141-g1', 'E178', 'fitted', ALL_INPUTS, "E178's cells"),
    _fl('BK-a10000-g0p36', 'E178', 'fitted', MEGAMAT_ONLY, "E178's cells"),
    _fl('BK-a10000-g1', 'E178', 'fitted', MEGAMAT_ONLY, "E178's cells"),
    # the half-second twins on record
    _hf('family', 'E134', 'family', 'e136', '', ALL_INPUTS, 'the references at 0.5 s'),
    _hf('calyx1000', 'E139', 'F_inhadd1000', 'e136', '', ALL_INPUTS, 'the references at 0.5 s'),
    _hf('fitted', 'E136', 'A1', 'e136', '', ALL_INPUTS, 'the references at 0.5 s'),
    _hf('calyx1000-dep0.01', 'E177', 'calyx1000-dep0.01-p05', 'runner', 'calyx1000', ALL_INPUTS, "E177's part B"),
    _hf('calyx1000-dep0.03', 'E177', 'calyx1000-dep0.03-p05', 'runner', 'calyx1000', ALL_INPUTS, "E177's part B"),
    _hf('fitted-dep0.01', 'E177', 'fitted-dep0.01-p05', 'runner', 'fitted', MEGAMAT_ONLY, "E177's part B"),
    _hf('fitted-dep0.03', 'E177', 'fitted-dep0.03-p05', 'runner', 'fitted', MEGAMAT_ONLY, "E177's part B"),
    _hf('calyx1000-a500t', 'E176', 'calyx1000-a500t-p05', 'runner', 'calyx1000', MEGAMAT_ONLY, "E176's twins"),
    _hf('calyx1000-kk0-a500t', 'E176', 'calyx1000-kk0-a500t-p05', 'runner', 'calyx1000', MEGAMAT_ONLY,
        "E176's twins"),
    _hf('F-a3141-g1', 'E174', 'F_a3141_g1', 'e136', 'calyx1000', MEGAMAT_ONLY, "E174's cells"),
    _hf('F-a10000-g1', 'E174', 'F_a10000_g1', 'e136', 'calyx1000', MEGAMAT_ONLY, "E174's cells"),
    _hf('BK-a3141-g0p36', 'E174', 'BK_a3141_g0p36', 'e136', 'fitted', MEGAMAT_ONLY, "E174's cells"),
    _hf('BK-a3141-g1', 'E174', 'BK_a3141_g1', 'e136', 'fitted', MEGAMAT_ONLY, "E174's cells"),
    _hf('BK-a10000-g0p36', 'E174', 'BK_a10000_g0p36', 'e136', 'fitted', MEGAMAT_ONLY, "E174's cells"),
    _hf('BK-a10000-g1', 'E174', 'BK_a10000_g1', 'e136', 'fitted', MEGAMAT_ONLY, "E174's cells"),
)
SETTING_BY_NAME: Dict[str, Setting] = {s.name: s for s in SETTINGS}
# the references at each pulse: (the family, the fitted model)
FAMILY_AT: Dict[str, str] = {FLIES: 'family@flies', HALF: 'family@0.5s'}
FITTED_AT: Dict[str, str] = {FLIES: 'fitted@flies', HALF: 'fitted@0.5s'}
# the arm whose hold the outcomes read, and the two settings of outcome (f)
HOLDING_ARM = 'fitted-dep0.01'
F_PAIR: Tuple[str, str] = ('fitted', 'fitted-dep0.01')
# E178's cells by E174's names (their half-second twins)
E178_CELL: Dict[str, str] = {'F-a3141-g1': 'F_a3141_g1', 'F-a10000-g1': 'F_a10000_g1',
                             'BK-a3141-g0p36': 'BK_a3141_g0p36', 'BK-a3141-g1': 'BK_a3141_g1',
                             'BK-a10000-g0p36': 'BK_a10000_g0p36', 'BK-a10000-g1': 'BK_a10000_g1'}


def setting_names(pulse: Optional[str] = None) -> List[str]:
    """The settings' names (of one pulse), in SETTINGS' order."""
    return [s.name for s in SETTINGS if pulse is None or s.pulse == pulse]


def arm_of(name: str) -> str:
    """'<arm>' of '<arm>@flies' or '<arm>@0.5s'."""
    return str(name).rsplit('@', 1)[0]


def twin_of(name: str) -> Optional[str]:
    """The half-second twin of a setting at the flies' pulses ('X@0.5s'), or None where none is on record."""
    s = SETTING_BY_NAME[name]
    if s.pulse != FLIES:
        return None
    t = f'{arm_of(name)}@{SUFFIX[HALF]}'
    return t if t in SETTING_BY_NAME else None


def kinds_of(name: str) -> List[str]:
    """The class kinds recomputed for a setting (OPEN_POINTS which_classes): E139's for every setting but the family at
    its pulse; "adds" and "stands in" for every setting but the two references; the own change where it has a base."""
    s = SETTING_BY_NAME[name]
    out = []
    if name != FAMILY_AT[s.pulse]:
        out.append('e139')
    if name not in (FAMILY_AT[s.pulse], FITTED_AT[s.pulse]):
        out += ['adds', 'stands_in']
    if s.base:
        out.append('own')
    return out


# ---------------------------------------------------------------------------
# the open points, the identities, the outcomes and the holds

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='names',
         point="the script's name: the entry's Names line gives experiments/E182_pulse_classes_fly_sampling.py, its "
               "Status line experiments/E182_flies_sampling_pulses.py",
         chosen="the Names line's (script, results/E182_pulse_classes_fly_sampling/ and the note on one stem), with "
                "experiments/E182_lock.json and experiments/E182_rulings.json beside it",
         why="the Names line is the entry's definition; the Status line was written at the claim"),
    dict(id='settings',
         point=("'E175's nine, the two of E176's step 2, E177's eight and E178's six cells' (25): the reads give 21 "
                "distinct arms at the flies' pulses with megamat on T"),
         chosen=("21 settings, each arm once: E175's nine (its calyx at 1000's two depletions are also E177's arms at "
                 "the flies' pulses: their megamat and APL16 reads E175's, their validation2 and mixture reads E177's "
                 "part A, read through E177's folders as E177's score reads them); E176's step 2's two "
                 "(calyx1000-a500t, calyx1000-kk0-a500t); E177's own: the two depletions at the fitted model (part A) "
                 "and the two slowed at the calyx at 1000 (part C); E178's six cells. E176's twelve step-1 arms, read "
                 "on T at the flies' pulses, are not named by the entry and are not read"),
         why=("E177's classes at the flies' pulses are of six arms, two of them E175's reads; 'eight' counts E177's "
              "part A's eight read groups or its four arms at each pulse; no arm is read twice")),
    dict(id='twins',
         point="'their half-second twins on record go beside'",
         chosen=("the family: E134's held runs (E136's family; E90's part B on the APL16 input); the calyx at 1000: "
                 "E139's F_inhadd1000 (E102's APL16 runs, as E139 and E143 read them); the fitted model: E136's A1 "
                 "(its T reads); E177's four '-p05' arms (part B; the fitted model's two on megamat only); E176's two "
                 "'-p05' (megamat only); E178's six cells: E174's runs of the same cells (E178's lock's half-second "
                 "values; F_a3141_g1 is E139's F_inhadd3141, E174's on_record). No twin on record for E175's "
                 "family-dep0.01, family-dep0.03, family-ceil3 and calyx1000-ceil3, nor for E177's slowed arms. "
                 "E177's calyx1000-p05 (the calyx at 1000 on the APL16 input at 0.5 s on E177's path) is not a "
                 "setting"),
         why="the reads of record at 0.5 s that the scores of E175 to E178 name as each setting's twin"),
    dict(id='wirings',
         point="the wirings read",
         chosen=("T (P3, P4, M2, M3) only; a setting's value the mean over T of each wiring's error, as E143 reads; "
                 "the eight-wiring readings (E175's 'the pulse moves a stage', the own change's count of wirings under "
                 "the base) are not read"),
         why="every class of record is on T against the held-out half; E143's resamples read T"),
    dict(id='reading',
         point="'At the flies' pulses the model's reading is E175's'",
         chosen=("each run as saved (E175's view of record: the PN dendrites over the lab's window, 0 s to the pulse's "
                 "end; the boutons and claws over 0.5 to 3.0 s, at the APL16 input's 2 s pulse E90's 0.5 to 2.0 s; "
                 "the somata the spike counts), read once by E143's read_runs against all the stage's or panel's flies "
                 "(E134's default readings, E136's seed index); loaded by E175's load_read_run without the other "
                 "windows' files (windows=False, as E176's and E177's loaders), which the view of record does not read; "
                 "the PN dendrites over 0.5 to 3 s, the other windows and the somata through E82's kernel not read"),
         why="the readings of record at the flies' pulses; one reading, so that a resample changes the reference only"),
    dict(id='class_record',
         point=("the record a class is recomputed from: E143's reclass reads each comparison's standard error and "
                "spread 'as scored', but the class tables at the flies' pulses keep no guard comparison (E175's 'fall' "
                "keeps megamat and the panels; E177's and E178's e139 megamat, the stages and the panels; E176's step "
                "2 no E139 class)"),
         chosen=("every record built alike (`build_record`): E136's classify on this code's values against E136's "
                 "held-out half (the split of record), with the spreads of record at the pulse (OPEN_POINTS spreads) "
                 "and the failed holds and realism flags of record as fixed reasons; its standard errors are this "
                 "code's (the larger of half the spread and the SD of the four wirings' changes over 2), and every "
                 "resample keeps them (E143's reclass); identity 2 checks that each class of record returns on the "
                 "split of record; the largest differences of the built records' changes and standard errors from the "
                 "scores' (where a score keeps them) are given beside"),
         why=("one rule for both pulses and every source; E143's own records were E136's class tables, which kept "
              "every comparison; the alternative is the scored record where it keeps every comparison and the built "
              "one elsewhere")),
    dict(id='spreads',
         point="the spreads 'as scored'",
         chosen=("at the flies' pulses the SD over E175's family's eight wirings at the pulse (E177's classes.json "
                 "'spreads' and 'g_spreads' 'flies', equal to E175's spreads_pulse and E178's); at 0.5 s E139's "
                 "classes.json 'spreads' and 'beside' 'spreads_all_views' (E136's 'spreads' are the same)"),
         why="the spreads every class of record at the pulse was read with"),
    dict(id='classes_of_record',
         point="which class a share counts ('the scored class')",
         chosen=("E139's class of record where a score gives one: E175's fall_class (the calyx at 1000, the fitted "
                 "model), E177's step 0 classes of E175's four other adaptations (with megamat and the APL16 input "
                 "only; family-dep0.03's 'no class: a hold fails'), E177's e139 of its arms at both pulses, E136's A1 "
                 "and E139's F_inhadd1000 at 0.5 s, E174's classes of the six cells at 0.5 s, E178's e139 of its six "
                 "cells; 'adds' where E178 (the flies' pulses) or E174 (0.5 s) scored it; 'stands in' where E176 (step "
                 "2) or E177 (the calyx at 1000's depletions, both pulses) scored it; the own change where E177 scored "
                 "it. A kind a score does not give a setting counts the class on the split of record by this code, "
                 "marked 'not of record': a description, in no outcome"),
         why="'no class of record changes': the shares say how firmly each class of record stands"),
    dict(id='which_classes',
         point="'the classes recomputed' for which settings",
         chosen=("E139's against the family at the same pulse for every setting but that family; 'adds to the fitted "
                 "model' and 'stands in for the rise' against the fitted model at the same pulse for every setting but "
                 "the family and the fitted model; the own change at each held-out panel (E136's HOLDS_PANELS) against "
                 "the setting's own base at the same pulse, where it has one; the kiwi mixtures beside, in no class"),
         why="the entry names the four kinds; each is read where its reference exists"),
    dict(id='adds_bar',
         point="'adds to the fitted model' at 0.5 s",
         chosen=("E174's bar at 0.5 s (0.020) and E178's at the flies' pulses (0.030), each with E136's IMPROVE_SE "
                 "standard errors on T (E178's `adds_to_fitted`)"),
         why="the bars of record at each pulse"),
    dict(id='stands_in',
         point="'stands in for the rise' through the resamples",
         chosen=("E176's stands_in on each resample: megamat's stage error minus the fitted model's at the same pulse "
                 "(mean over T) not above 0.020, and no held-out panel of HOLDS_PANELS worse than the fitted model's "
                 "by more than its spread of record; a setting without all four panels 'not read'"),
         why="E176's definition, with E177's reading of it at both pulses"),
    dict(id='own_change',
         point="'each arm's own change at each held-out panel', and design item 5's intervals",
         chosen=("E177's own_change on T with the pulse's spreads: 'nearer' (under the base's by more than two "
                 "standard errors), 'further' (worse than the spread), else 'within'; item 5 is the change of "
                 "fitted-dep0.01@flies from fitted@flies at each held-out panel with its 5 % to 95 % interval over the "
                 "resamples, and its reading's share"),
         why="E177's own change, the description the entry's +0.050, -0.064 and -0.144 come from"),
    dict(id='shares',
         point="'the share of resamples on each class' and 'a class stands'",
         chosen=("each class kind recomputed on the 1000 resamples; the share of each class, and the share giving the "
                 "scored class; 'stands' where that share is 0.8 or more; a near-tie where it is under 0.8 (more than a "
                 "fifth of the resamples give another class); a class of record that is a failed hold is fixed (its "
                 "share 1); 'stands in' read as 'stands in' / 'does not stand in', 'adds' as 'adds' / 'does not add'"),
         why="E143's CLASS_SHARE and NEAR_TIE_SHARE"),
    dict(id='change_stands',
         point="'A change stands: its 5 % to 95 % interval excludes zero'",
         chosen=("the 5th and 95th percentiles (numpy's linear quantile) over the 1000 resamples of the mean over T of "
                 "the per-wiring changes; E143's further need on megamat (beyond the bar against both halves on 80 % "
                 "of its joint splits) is not part of it, and is given beside (item 6)"),
         why="the entry's definition"),
    dict(id='split_of_record',
         point="'the split of record' and 'against all the flies'",
         chosen=("E136's held-out half of each megamat stage (E143's e136_split) with the held-out panels against all "
                 "their flies, as scored; and every stage and panel against all its flies; both in all the flies' "
                 "one-fly units"),
         why="the classes of record are against the held-out half; E143's check reads it so"),
    dict(id='outcomes',
         point="the outcomes' readings",
         chosen=("(a) fitted-dep0.01@flies' E139 class 'holds' on 80 % or more of the resamples; (b) its megamat change "
                 "from family@flies stands (interval wholly under zero) and (a) does not apply; (c) that interval does "
                 "not lie wholly under zero; (d) fitted@flies' 'megamat only' on 80 % or more; (e) fitted-dep0.01@flies' "
                 "change from fitted@flies at the control mixtures stands above zero; (f) of the fitted model and the "
                 "fitted model with depletion at 0.01 the one with the larger share of 'holds' is the same at the "
                 "flies' pulses and at 0.5 s (a tie is neither, and is named); the first of (z), (a), (b), (c), the "
                 "others beside"),
         why="the entry's outcomes, each on the classes and changes it names"),
    dict(id='joint_splits',
         point="'Megamat's changes on E143's joint splits of the flies'",
         chosen=("E143's lock's 200 drawn joint splits and E136's own; per setting its megamat stage error's change "
                 "from the family and from the fitted model at the same pulse against each half: the median over the "
                 "200 and the share on which it is beyond E136's bar against both halves in the direction of the "
                 "change on the split of record (E143's beyond_bar, the stage error's spread of record at the pulse)"),
         why="E143's splits_beyond_bar, at both pulses"),
    dict(id='without_aa',
         point="'every share without aa's entry at the somata'",
         chosen=("the megamat somata's strength error with aa's term out of the squared error and the number of odors "
                 "kept (E138's rule, E143's drop_soma) in the values of the split of record and of every resample; the "
                 "records built again on those values and every share and interval again ('_no_aa'); the guard and the "
                 "held-out panels unchanged (E143's)"),
         why="E143's item 7 at both pulses"),
    dict(id='identity_values',
         point="identity 1: 'megamat's values ... within E143's tolerance'",
         chosen=("each setting's megamat stage error (mean over T) by this code against all the flies and against "
                 "E136's held-out half, within CHECK_TOL (0.02) of every score table of E175, E176 and E177 that holds "
                 "it (E175's window 'record' with the PN dendrites over the lab's window; E177's views 'measure'); each "
                 "stage's value beside, not gating (E143's check gated the stage error); E178's and E174's tables "
                 "beside, not gating"),
         why="E143's check, on every setting the three scores hold"),
    dict(id='identity_classes',
         point="identity 2: 'the classes of E175's, E176's and E177's scores'",
         chosen=("each class of record of the three scores (E139's, 'stands in', the own change) returns on the split "
                 "of record by this code; one that does not fails the identity, (z); E136's, E139's, E174's and "
                 "E178's classes beside, not gating"),
         why=("the entry names the classes; E143's own check gave its reclassing beside its values, which is the "
              "alternative")),
    dict(id='identity_e143',
         point="identity 3: 'E143's shares for the fitted model at 0.5 s return'",
         chosen=("through this code's views and E143's resamples (its lock's flies, seed 0, 1000), E143's reclass of "
                 "E136's classes.json record for A1: each class's share within 0.005 of E143's class_shares.csv (the "
                 "entry's whole percents: holds 54 %, megamat only 32 %, one stage at another's cost 14 %), the class "
                 "against all flies the same, and the megamat change's interval and all-flies value within CHECK_TOL "
                 "of E143's intervals_changes.csv; the exact differences beside"),
         why="E143's reading, which E182 extends to the flies' pulses"),
    dict(id='e178_of_record',
         point="'E178's cells enter with whatever class its score of record gives them'",
         chosen=("E178's classes.json scored on hal 2026-12-13 13:15 (outcome (b); hal's chat post of 13:15), with "
                 "its sha256 in the lock; if it is written again, the parts refuse until a ruling"),
         why="the score was in before the lock; the lock records what it read"),
    dict(id='failed_holds',
         point="a setting whose hold fails",
         chosen=("the failed holds of record (E175's family-dep0.03 on megamat P1, P2, P3, P4, M1 and real): a setting "
                 "with a failed hold on a T wiring of a read its class names has 'no class: a hold fails' whatever the "
                 "flies, a fixed reason (E175's HOLD_FAILS); its changes are still given"),
         why="E175's rulings' edit 4"),
    dict(id='later_arms',
         point="'E180's and E181's arms enter as their reads come in'",
         chosen=("not in this lock: neither has a read or a score of record at the lock (PENDING names them); each "
                 "enters by an amendment of the lock once its reads and its score of record are in (its settings, its "
                 "read list with every file's sha256, its classes of record and its twins), as E144's amendment "
                 "'e143_resampled', with the identities made again for the code state that reads it"),
         why="the lock records only what is on hand; a later setting changes no share of the settings here"),
    dict(id='realism',
         point="the realism flags in the classes",
         chosen=("each source's score_apl16.csv flag per wiring (E175, E176, E177, E178 at the flies' pulses; E139, "
                 "E177, E174 at 0.5 s), 'leaves a realism band' a fixed reason as E136's classify reads it; none is "
                 "flagged on T among the settings at the lock"),
         why="E136's classify"),
)

IDENTITIES: Dict[str, str] = {
    '1_values': ("megamat's stage error by this code, mean over T, against all the flies and against E136's held-out "
                 "half, within CHECK_TOL of E175's, E176's and E177's score tables (each stage beside)"),
    '2_classes': ("the classes of record of E175's, E176's and E177's scores return on the split of record "
                  "(E136's, E139's, E174's and E178's beside)"),
    '3_e143': ("E143's shares for the fitted model at 0.5 s return through this code's views and E143's resamples, "
               "each within SHARE_TOL, the class against all flies the same, the megamat change within CHECK_TOL"),
}

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20). It stops.',
    'a': ("The hold of the fitted model with the depletion stands through the flies at the flies' pulses (1 in 8). It "
          'goes to Tom and Yang as a class that stands.'),
    'b': ('Its megamat fall stands and its hold does not (3 in 4). The hold is read as a near-tie, as the fitted '
          "model's is at 0.5 s. The note gives the shares and the readings they turn on."),
    'c': 'Its megamat fall from the family does not stand (1 in 20). It goes to Tom and Yang at once.',
    'd': "The fitted model's \"megamat only\" at the flies' pulses stands (1 in 3).",
    'e': "The control mixtures' cost against the fitted model stands (1 in 2).",
    'f': ('The same one of the two settings holds on the larger share under both pulses (1 in 4). The two readings '
          'would then not differ in which setting they favour.'),
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
BESIDE_OUTCOMES: Tuple[str, ...] = ('d', 'e', 'f')

# inputs the entry names that are not on hand at the lock (OPEN_POINTS later_arms)
PENDING: Dict[str, str] = {
    'E180_building_inhibition': ("E180's arms at the flies' pulses (an inhibition that builds during the pulse): no "
                                 'read or score of record at the lock; they enter by an amendment'),
    'E181_bound_and_depletion_terms': ("E181's arms (a bound on the late firing and the depletion at the fitted "
                                       "model's calyx): no read or score of record at the lock; they enter by an "
                                       'amendment'),
}

HOLDS: Tuple[str, ...] = (
    'no simulation, no model run, no olfsysm change; nothing fitted, searched or chosen; no class of record changes',
    'no held-out panel enters a fit; the mixtures are read, not fitted',
    "Remy's processed data only, without the bouton fly 2022-10-21 fly02 (E134's lock) and without her older megamat "
    'flies; only Yang\'s processed products; only Pratyush\'s hemibrain (the family\'s eight wirings); no connectome table',
)

# the code the identities and the parts rest on; `code_state` hashes them, and the identities are made for each state
CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E143_megamat_fly_sampling.py', 'experiments/E143_lock.json', 'experiments/E134_lock.json',
    'experiments/E134_population_baseline.py', 'experiments/E136_stage_population_fit.py',
    'experiments/E139_normalization_ladder.py', 'experiments/E174_pn_gain_ladder.py',
    'experiments/E175_flies_pulse_stages.py', 'experiments/E176_threshold_accommodation.py',
    'experiments/E177_bouton_depletion_pulses.py', 'experiments/E178_additive_term_pulses.py',
    'kcq/stage_readings.py', 'kcq/population_fit.py', 'data_prep/stage_population_data.py')


# ---------------------------------------------------------------------------
# paths and small helpers

def _P():
    from experiments import E175_flies_pulse_stages as P
    return P


def _E143():
    from experiments import E143_megamat_fly_sampling as M
    return M


def _F():
    from experiments import E136_stage_population_fit as F
    return F


def results_dir() -> Path:
    """<shared>/results/E182_pulse_classes_fly_sampling/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E182_pulse_classes_fly_sampling/[<part>/] (created)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def views_dir() -> Path:
    return local_dir('views')


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def _shared(*parts: str) -> Path:
    return H.shared_dir() / Path(*parts)


def _res(experiment: str, *parts: str) -> Path:
    return H.shared_dir() / 'results' / experiment / Path(*parts)


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _sha256_file(path: Path) -> str:
    return _P()._sha256_file(Path(path))


def _jsonable(x):
    return _P()._jsonable(x)


def _write_json(path: Path, obj) -> None:
    _P()._write_json(Path(path), obj)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _rel(p: Path) -> str:
    p = Path(p)
    for root, lab in ((H.HERE, ''), (H.shared_dir(), '<shared>/')):
        try:
            return lab + str(p.relative_to(root))
        except ValueError:
            continue
    return str(p)


def _abs(s: str) -> Path:
    s = str(s)
    return H.shared_dir() / s[len('<shared>/'):] if s.startswith('<shared>/') else (H.HERE / s if not
                                                                                       s.startswith('/') else Path(s))


def _file_record(files: Mapping[str, Path]) -> dict:
    return {k: dict(path=_rel(p), sha256=_sha256_file(p) if Path(p).exists() else None) for k, p in files.items()}


def _lock_sha(rec: Mapping) -> str:
    return _P()._lock_sha(rec)


def _commits() -> dict:
    return _P()._commits()


def open_point(pid: str) -> str:
    """An open point's chosen reading."""
    for p in OPEN_POINTS:
        if p['id'] == pid:
            return p['chosen']
    raise KeyError(pid)


# ---------------------------------------------------------------------------
# loading a setting's saved runs

@contextlib.contextmanager
def e136() -> Iterator[object]:
    """E136's module on E139's measure (strength by odor) with the names this experiment reads at 0.5 s registered
    (E139's F_inhadd1000, E174's cells; E136's family and A1 are its own), for the block."""
    from experiments import E139_normalization_ladder as E139m
    from experiments import E174_pn_gain_ladder as L
    with E139m.e136() as F:
        for s in SETTINGS:
            if s.loader != 'e136':
                continue
            if s.source == 'E139':
                if E139m.fit_rung(s.arm) is not None:
                    F.register_variant(s.arm, E139m.load_fit_run)
                else:
                    E139m.register_variants(F, [s.arm])
            elif s.source == 'E174':
                L.register_variants(F, [s.arm])
        yield F


def runner_dirs(s: Setting, inp: str) -> List[Path]:
    """Where a setting of E175's runner is saved: its source's read folders (E177's `dirs_of`: E175's folders for the
    calyx at 1000's depletions on megamat and the APL16 input)."""
    if s.source == 'E175':
        return _P().read_dirs()
    if s.source == 'E176':
        from experiments import E176_threshold_accommodation as A
        return A.read_dirs()
    if s.source == 'E177':
        from experiments import E177_bouton_depletion_pulses as D
        return D.dirs_of(s.arm, inp)
    if s.source == 'E178':
        from experiments import E178_additive_term_pulses as T
        return T.read_dirs()
    raise ValueError(f'{s.name}: no runner folders for {s.source}')


def load_setting_run(s: Setting, inp: str, wiring: str, F=None):
    """A setting's saved run on one input and wiring (None if absent): a read of E175's runner as saved
    (`E175.load_read_run` without the other windows' files, OPEN_POINTS reading); else E136's `load_read` of the
    registered name (the held half on megamat, as E143's `setting_runs`)."""
    if s.loader == 'runner':
        P = _P()
        return P.load_read_run(P.read_tag(P.ReadPt(s.arm, inp, wiring)), dirs=runner_dirs(s, inp), windows=False)
    if F is None:
        with e136() as F2:
            return load_setting_run(s, inp, wiring, F2)
    return F.load_read(F.ReadPoint(s.arm, inp, wiring, 'held' if inp == PANEL else None))


def run_entry(run) -> dict:
    """A run's entry in the read list: its tag, source, folder, every file it read with its sha256 (by name, the tag's
    prefix kept) and a digest (the sha256 of the sorted [name, sha256] pairs)."""
    files = {}
    dirs = set()
    for f in run.files:
        p = Path(f['path'])
        dirs.add(_rel(p.parent))
        files[p.name] = f['sha256']
    pairs = sorted([k, v] for k, v in files.items())
    return dict(tag=str(run.tag), source=str(run.source), dirs=sorted(dirs), files=files,
                digest=hashlib.sha256(json.dumps(pairs).encode()).hexdigest())


def read_list(settings: Optional[Sequence[str]] = None, log=print) -> Dict[str, Dict[str, Dict[str, dict]]]:
    """Per setting, input and T wiring, its run's entry (`run_entry`), or {'missing': True} where it is not saved."""
    out: Dict[str, Dict[str, Dict[str, dict]]] = {}
    with e136() as F:
        for s in SETTINGS:
            if settings is not None and s.name not in settings:
                continue
            t0 = time.time()
            for inp in s.inputs:
                for w in T_WIRINGS:
                    r = load_setting_run(s, inp, w, F)
                    out.setdefault(s.name, {}).setdefault(inp, {})[w] = (dict(missing=True) if r is None
                                                                        else run_entry(r))
                    del r
            log(f'read list: {s.name} ({time.time() - t0:.0f} s)')
    return out


# ---------------------------------------------------------------------------
# the scores of record: tables, classes, spreads, flags and failed holds

def score_files() -> Dict[str, Path]:
    """The score files of record this experiment reads (the lock records their sha256)."""
    out = {}
    for e in (E175, E176, E177, E178):
        out[f'{e}_classes'] = _res(e, 'classes.json')
        out[f'{e}_score_megamat'] = _res(e, 'score_megamat.csv')
        out[f'{e}_score_apl16'] = _res(e, 'score_apl16.csv')
        out[f'{e}_rulings'] = _res(e, 'rulings.json')
        out[f'{e}_lock'] = _res(e, 'lock.json')
    out[f'{E177}_step0_classes'] = _res(E177, 'step0_classes.csv')
    out[f'{E136}_classes'] = _res(E136, 'measure_strength', 'classes.json')
    out[f'{E136}_score_megamat'] = _res(E136, 'measure_strength', 'score_megamat.csv')
    for e in (E139, E174):
        out[f'{e}_classes'] = _res(e, 'classes.json')
        out[f'{e}_score_megamat'] = _res(e, 'score_megamat.csv')
        out[f'{e}_score_apl16'] = _res(e, 'score_apl16.csv')
    out[f'{E143}_lock'] = _res(E143, 'lock.json')
    out[f'{E143}_class_shares'] = _res(E143, 'class_shares.csv')
    out[f'{E143}_intervals_changes'] = _res(E143, 'intervals_changes.csv')
    return out


def lock_inputs() -> Dict[str, Path]:
    """Every input file the lock records with its sha256 (the runs apart: `read_list`)."""
    f = dict(score_files())
    for c in ('E134_lock.json', 'E143_lock.json', 'E174_lock.json', 'E175_lock.json', 'E176_lock.json',
              'E177_lock.json', 'E178_lock.json', 'E175_rulings.json', 'E176_rulings.json', 'E177_rulings.json',
              'E178_rulings.json'):
        f[f'committed_{c}'] = H.HERE / 'experiments' / c
    from data_prep import stage_population_data as D
    for st in LOSS_STAGES:
        f[f'population_{st}'] = D.pop_path((st, PANEL, 'wild_type'))
    f['note'] = _shared(NOTE)
    return f


def spreads_of_record() -> Dict[str, Dict[str, Dict[str, float]]]:
    """Per pulse the spreads of record (OPEN_POINTS spreads): 'measure' (megamat's stage error, 'downstream', each stage
    and each held-out panel's key) and 'guard' (every view): at the flies' pulses E177's classes.json 'spreads' and
    'g_spreads' 'flies' (E175's family's eight wirings at the pulse); at 0.5 s E139's 'spreads' and 'beside'
    'spreads_all_views'."""
    e177 = _read_json(_res(E177, 'classes.json'))
    e139 = _read_json(_res(E139, 'classes.json'))
    fl = {k: float(v) for k, v in e177['spreads']['flies'].items()}
    gf = {k: float(v) for k, v in e177['g_spreads']['flies'].items()}
    hm = {k: float(v) for k, v in e139['spreads'].items()}
    hg = {k: float(v) for k, v in e139['beside']['spreads_all_views'].items()}
    return {FLIES: dict(measure=fl, guard=gf), HALF: dict(measure=hm, guard=hg)}


def _tag_setting(tag: str, pulse: str) -> Optional[Tuple[str, str, str]]:
    """(setting, input, wiring) of a runner read's tag '<arm>_<input>_<wiring>' at a pulse, or None."""
    arm, _, rest = str(tag).partition('_')
    inp, _, w = rest.partition('_')
    for s in SETTINGS:
        if s.pulse == pulse and s.loader == 'runner' and s.arm == arm:
            return s.name, inp, w
    return None


def failed_holds_of_record() -> Dict[str, List[str]]:
    """Per setting the reads of record whose hold fails on a T wiring of an input it reads ('<input>/<wiring>'): E175's,
    E176's, E177's and E178's classes.json 'failed_holds' at the flies' pulses (a dict arm -> input -> wirings, or a
    list of tags), E177's at 0.5 s, E174's 'left_out_for_holds' and E139's 'holds_failed'."""
    out: Dict[str, set] = {}

    def add(name, inp, w):
        s = SETTING_BY_NAME.get(name)
        if s is not None and inp in s.inputs and w in T_WIRINGS:
            out.setdefault(name, set()).add(f'{inp}/{w}')

    for e in (E175, E176, E177, E178):
        fh = _read_json(_res(e, 'classes.json')).get('failed_holds') or {}
        if isinstance(fh, dict):
            for arm, d in fh.items():
                for inp, ws in (d or {}).items():
                    for w in ws:
                        add(f'{arm}@flies', inp, w)
        else:
            for tag in fh:
                for pulse in PULSES:
                    x = _tag_setting(tag, pulse)
                    if x:
                        add(*x)
    lo = (_read_json(_res(E174, 'classes.json')).get('left_out_for_holds') or {}).get('failed') or {}
    for cell, tags in lo.items():
        for s in SETTINGS:
            if s.source == 'E174' and s.arm == cell:
                for tag in tags:
                    w = str(tag).rsplit('_', 1)[-1]
                    add(s.name, PANEL, w)
    cl = _read_json(_res(E139, 'classes.json')).get('classes') or {}
    for s in SETTINGS:
        if s.source == 'E139':
            for tag in (cl.get(s.arm) or {}).get('holds_failed') or []:
                add(s.name, PANEL, str(tag).rsplit('_', 1)[-1])
    return {k: sorted(v) for k, v in out.items()}


def realism_flags_of_record() -> Dict[str, Dict[str, str]]:
    """Per setting, per T wiring its APL16 read's realism flag ('' inside every band) from its source's score_apl16.csv
    (OPEN_POINTS realism); settings not read on the APL16 input are left out."""
    out: Dict[str, Dict[str, str]] = {}

    def rows(e: str) -> pd.DataFrame:
        p = _res(e, 'score_apl16.csv')
        return pd.read_csv(p) if p.exists() else pd.DataFrame()

    tabs = {e: rows(e) for e in (E175, E176, E177, E178, E139, E174)}
    for s in SETTINGS:
        if 'apl16' not in s.inputs:
            continue
        if s.pulse == FLIES:
            cands = [(e, s.arm) for e in (E175, E176)] + [(E177, f'E177:{s.arm}@record'),
                                                         (E178, f'E178:{s.arm}@record')]
        else:
            cands = [(E139, s.arm), (E177, s.arm), (E177, f'E177:{s.arm}@record'), (E174, s.arm)]
        for e, nm in cands:
            d = tabs[e]
            if not len(d) or 'arm' not in d:
                continue
            x = d[(d['arm'].astype(str) == nm) & d['wiring'].astype(str).isin(T_WIRINGS)]
            if 'pulse' in x and s.pulse == HALF:
                x = x[x['pulse'].astype(str) == 'half'] if (x['pulse'].astype(str) == 'half').any() else x
            if len(x):
                out[s.name] = {str(r.wiring): (r.realism_flag if isinstance(r.realism_flag, str) else '')
                               for r in x.itertuples()}
                break
    return out


def _bool_class(v, yes: str, no: str) -> Optional[str]:
    return None if v is None else (yes if bool(v) else no)


def classes_of_record() -> Dict[Tuple[str, str], dict]:
    """The classes of record (OPEN_POINTS classes_of_record): per (setting, kind) its class and source ('own' kinds as
    'own:<input/panel/condition>'). Kinds: 'e139', 'adds' ('adds' / 'does not add'), 'stands_in' ('stands in' / 'does
    not stand in'), 'own:<key>' ('nearer', 'further', 'within')."""
    out: Dict[Tuple[str, str], dict] = {}

    def put(name, kind, cls, src, gates, description=False):
        # the gate as ruled (identity_classes): only the classes the letters read gate
        if cls is not None and name in SETTING_BY_NAME:
            out[(name, kind)] = dict(cls=str(cls), source=src, gates=(name, kind) in LETTER_CLASSES,
                                     description=bool(description))

    e175 = _read_json(_res(E175, 'classes.json')).get('classes') or {}
    for a in ('calyx1000', 'fitted'):
        fc = (e175.get(a) or {}).get('fall_class')
        put(f'{a}@flies', 'e139', fc, f"{E175} classes.json classes.{a}.fall_class", True)
    p = _res(E177, 'step0_classes.csv')
    if p.exists():
        st0 = pd.read_csv(p)
        for r in st0.itertuples():
            if r.arm in STEP0_DESCRIPTIONS:
                # step 0's classes are without the guard: descriptions, not classes of record (the rulings,
                # classes_of_record; E177's ruling step0_guard)
                put(f'{r.arm}@flies', 'e139', r.cls, STEP0_SOURCE, False, description=True)
            elif r.arm == 'family-dep0.03':
                put(f'{r.arm}@flies', 'e139', HOLD_FAILS, f"{E175} failed holds (classes.json 'failed_holds')", False)
    e177 = _read_json(_res(E177, 'classes.json'))
    groups = [(FLIES, (e177.get('classes') or {}).get('flies') or {}), (FLIES, e177.get('slowed') or {}),
              (HALF, (e177.get('classes') or {}).get('half') or {})]
    for pulse, g in groups:
        for arm, rec in g.items():
            a = arm[:-len('-p05')] if pulse == HALF and arm.endswith('-p05') else arm
            name = f'{a}@{SUFFIX[pulse]}'
            e = rec.get('e139') or {}
            put(name, 'e139', e.get('cls') if e.get('status') == 'read' else e.get('status'), f'{E177} e139', True)
            si = rec.get('stands_in') or {}
            if si.get('status') == 'read':
                put(name, 'stands_in', _bool_class(si.get('stands'), 'stands in', 'does not stand in'),
                    f'{E177} stands_in', True)
            for k, v in (rec.get('own_change') or {}).items():
                if (v or {}).get('status') == 'read':
                    put(name, f'own:{k}', v.get('reading'), f'{E177} own_change', True)
    e176 = _read_json(_res(E176, 'classes.json')).get('step2') or {}
    for arm, rec in e176.items():
        if rec.get('status') == 'read':
            put(f'{arm}@flies', 'stands_in', _bool_class(rec.get('stands'), 'stands in', 'does not stand in'),
                f'{E176} step2', True)
    a1 = ((_read_json(_res(E136, 'measure_strength', 'classes.json')).get('classes') or {}).get('A1') or {})
    put('fitted@0.5s', 'e139', a1.get('cls'), f'{E136} classes.json A1', False)
    e139 = (_read_json(_res(E139, 'classes.json')).get('classes') or {})
    put('calyx1000@0.5s', 'e139', (e139.get('F_inhadd1000') or {}).get('cls'), f'{E139} classes.json', False)
    e174 = _read_json(_res(E174, 'classes.json'))
    for arm, cell in E178_CELL.items():
        put(f'{arm}@0.5s', 'e139', ((e174.get('classes') or {}).get(cell) or {}).get('cls'), f'{E174} classes.json',
            False)
        ad = (e174.get('adds_to_fitted') or {}).get(cell)
        if ad and ad.get('complete'):
            put(f'{arm}@0.5s', 'adds', _bool_class(ad.get('adds'), 'adds', 'does not add'), f'{E174} adds_to_fitted',
                False)
    e178 = _read_json(_res(E178, 'classes.json')).get('classes') or {}
    for arm, cell in E178_CELL.items():
        rec = e178.get(cell) or {}
        e = rec.get('e139') or {}
        put(f'{arm}@flies', 'e139', e.get('cls') if e.get('status') == 'read' else e.get('status'),
            f'{E178} classes.json e139', False)
        ad = rec.get('adds') or {}
        if ad.get('status') == 'read':
            put(f'{arm}@flies', 'adds', _bool_class(ad.get('adds'), 'adds', 'does not add'), f'{E178} adds', False)
    return out


def t_means(x: pd.DataFrame, cols: Sequence[str], what: str = '') -> Optional[Dict[str, float]]:
    """The means over T of `cols` in a score table's rows of one setting and half (None unless every T wiring is
    there); a wiring held more than once (E176's step 1 and step 2 rows of the same arm) is read once where its rows
    agree within DUPLICATE_TOL on every column, else RuntimeError naming `what` (the rulings, identity_values)."""
    x = x[x['wiring'].astype(str).isin(T_WIRINGS)]
    vals = {}
    for w, g in x.groupby(x['wiring'].astype(str)):
        v = g[list(cols)].apply(pd.to_numeric).to_numpy(dtype=float)
        if len(v) > 1 and not np.all(np.abs(v - v[0]) <= DUPLICATE_TOL):
            raise RuntimeError(f'{what}: the rows of wiring {w} differ')
        vals[w] = v[0]
    if set(vals) != set(T_WIRINGS):
        return None
    arr = np.array([vals[w] for w in T_WIRINGS])
    return {c: float(arr[:, j].mean()) for j, c in enumerate(cols)}


def scored_values() -> pd.DataFrame:
    """The megamat values of record, per (table, setting, half), the mean over T of the stage error and each stage
    (identity 1): E175's (window 'record', PN window 'lab'), E176's, E177's (views 'measure') and, beside, E178's (view
    'record') and E174's."""
    rows = []
    cols = ['stage', *LOSS_STAGES]

    def add(table, name, half, x, gates):
        if name not in SETTING_BY_NAME:
            return
        m = t_means(x, cols, f'{table} {name} {half}')
        if m is not None:
            rows.append(dict(table=table, setting=name, half=half, gates=gates, **m))

    m = pd.read_csv(_res(E175, 'score_megamat.csv'))
    m = m[(m.window == 'record') & (m.pn_window == 'lab')]
    for (arm, half), x in m.groupby(['arm', 'half']):
        add(E175, f'{arm}@flies', half, x, True)
    m = pd.read_csv(_res(E176, 'score_megamat.csv'))
    for (arm, pulse, half), x in m.groupby(['arm', 'pulse', 'half']):
        a = str(arm)
        if a.startswith('E175:'):
            name = f'{a[5:]}@flies'
        elif a == 'E139:F_inhadd1000':
            name = 'calyx1000@0.5s'
        elif str(pulse) == '0.5 s' and a.endswith('-p05'):
            name = f'{a[:-4]}@0.5s'
        else:
            name = f'{a}@flies'
        add(E176, name, half, x, True)
    m = pd.read_csv(_res(E177, 'score_megamat.csv'))
    m = m[m.views == 'measure']
    ref_half = {'family': 'family@0.5s', 'F_inhadd1000': 'calyx1000@0.5s', 'A1': 'fitted@0.5s'}
    for (nm, pulse, half), x in m.groupby(['name', 'pulse', 'half']):
        n = str(nm)
        if n in ref_half:
            name = ref_half[n]
        else:
            a = n[len('E177:'):-len('@record')]
            name = f'{a[:-4]}@0.5s' if str(pulse) == 'half' and a.endswith('-p05') else f'{a}@flies'
        add(E177, name, half, x, True)
    m = pd.read_csv(_res(E178, 'score_megamat.csv'))
    if 'view' in m:
        m = m[m['view'].astype(str) == 'record']
    for (nm, pulse, half), x in m.groupby(['name', 'pulse', 'half']):
        add(E178, f'{nm}@{SUFFIX[FLIES] if str(pulse) == "flies" else SUFFIX[HALF]}', half, x, False)
    m = pd.read_csv(_res(E174, 'score_megamat.csv'))
    for arm, cell in E178_CELL.items():
        for half, x in m[m.variant == cell].groupby('half'):
            add(E174, f'{arm}@0.5s', half, x, False)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the lock

def lock_contents(log=print) -> dict:
    """The lock: the definitions, the settings, the classes, the outcomes, the read list with every run's files and
    their sha256 (`read_list`), every other input's sha256 (`lock_inputs`), the resamples (E143's lock, seed and count),
    the spreads, failed holds, realism flags and classes of record, the identities, OPEN_POINTS and the holds. No
    statistic is read."""
    M = _E143()
    lk143 = M.require_lock()
    if (M.N_BOOT, M.BOOT_SEED, tuple(M.CI), M.CHECK_TOL, M.CLASS_SHARE) != (N_BOOT, BOOT_SEED, CI, CHECK_TOL,
                                                                             CLASS_SHARE):
        raise RuntimeError("E143's resamples, interval, tolerance or share differ from E182's")
    if (lk143.get('seeds') or {}).get('boot') != BOOT_SEED or (lk143.get('seeds') or {}).get('n_boot') != N_BOOT:
        raise RuntimeError("E143's lock's resamples are not N_BOOT draws of seed BOOT_SEED")
    F = _F()
    if tuple(F.T_WIRINGS) != T_WIRINGS or tuple(F.LOSS_STAGES) != LOSS_STAGES:
        raise RuntimeError("E136's wirings or stages are not E182's")
    if tuple('/'.join(k) for k in F.HOLDS_PANELS) != HOLDS_KEYS or \
            tuple('/'.join(k) for k in F.BESIDE_PANELS) != BESIDE_KEYS:
        raise RuntimeError("E136's held-out panels are not E182's")
    log('lock: the read list (every run loaded once for its files)')
    rl = read_list(log=log)
    missing = [f'{s}/{i}/{w}' for s, d in rl.items() for i, x in d.items() for w, e in x.items() if e.get('missing')]
    if missing:
        raise RuntimeError(f'runs not saved: {missing[:6]}')
    log('lock: the inputs')
    keys = [M.megamat_key(s) for s in LOSS_STAGES] + list(PANEL_KEYS)
    flies = {k: list(M.lock_flies(lk143, k)) for k in keys}
    rec = dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, canonical_name=CANONICAL_NAME, planner=PLANNER,
        entry=ENTRY, note=NOTE, commits=_commits(),
        definitions=dict(
            resamples=("E143's 1000 resamples of its lock's flies (numpy default_rng(0); megamat's four stages in "
                       "LOSS_STAGES order, then the held-out panels in HOLDS_PANELS + BESIDE_PANELS order, each drawn "
                       "with replacement, as many as the stage or panel has; E143's `resamples`)"),
            reading=open_point('reading'), wirings=open_point('wirings'),
            reference=("a resample's reference is the drawn flies' mean view (E143's boot_weights), in all the flies' "
                       "one-fly units; the model is read once"),
            split_of_record=open_point('split_of_record'),
            value="the mean over T of each wiring's error; the megamat stage error per wiring the RMS of its four "
                  "stages' errors (E143's)",
            measure="strength by odor (E136's adopted measure; its guard every view, the PN dendrites with the matrix)",
            record=open_point('class_record'),
            classes={k: CLASS_WORDS[k] for k in CLASS_KINDS},
            class_stands=f'the scored class on {CLASS_SHARE:.0%} or more of the resamples (E143\'s CLASS_SHARE)',
            change_stands=open_point('change_stands'),
            near_tie='a class that changes on more than a fifth of the resamples',
            bars=dict(improve_se=IMPROVE_SE, adds=ADDS_BAR, stands_in=STANDS_IN_BAR),
            readings={p['id']: p['chosen'] for p in OPEN_POINTS}),
        settings=[dict(name=s.name, pulse=s.pulse, source=s.source, arm=s.arm, loader=s.loader, base=s.base,
                       inputs=list(s.inputs), group=s.group, twin=twin_of(s.name), kinds=kinds_of(s.name))
                  for s in SETTINGS],
        references=dict(family=FAMILY_AT, fitted=FITTED_AT), holding_arm=HOLDING_ARM, f_pair=list(F_PAIR),
        t_wirings=list(T_WIRINGS), stages=list(LOSS_STAGES), panels=dict(holds=list(HOLDS_KEYS),
                                                                         beside=list(BESIDE_KEYS)),
        e143=dict(lock_sha256=lk143.get('sha256'), n_boot=N_BOOT, boot_seed=BOOT_SEED, ci=list(CI),
                  check_tol=CHECK_TOL, flies=flies, n_flies={k: len(v) for k, v in flies.items()},
                  joint_splits=dict(n=int(lk143['splits']['joint']['n']), seed=int(lk143['splits']['joint']['seed']))),
        seeds=dict(boot=BOOT_SEED, n_boot=N_BOOT),
        thresholds=dict(class_share=CLASS_SHARE, near_tie_share=NEAR_TIE_SHARE, check_tol=CHECK_TOL,
                        share_tol=SHARE_TOL, ci=list(CI)),
        spreads=spreads_of_record(), failed_holds=failed_holds_of_record(), realism_flags=realism_flags_of_record(),
        classes_of_record=[dict(setting=k[0], kind=k[1], **v) for k, v in classes_of_record().items()],
        outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER), beside=list(BESIDE_OUTCOMES),
        identities=IDENTITIES, open_points=[dict(p) for p in OPEN_POINTS], holds=list(HOLDS),
        concentrations=H.APPROX_CONC_NOTE,
        pending=dict(PENDING), files=_file_record(lock_inputs()), reads=rl,
        code_files=_file_record({c: H.HERE / c for c in CODE_FILES}),
        host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = _lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any statistic of this experiment already in results/ (the lock comes first)."""
    found = []
    for pat in ('identity*', 'read_summary*', 'records*', 'changes*', 'class_shares*', 'own*', 'joint_splits*',
                'classes.json', 'provenance_*', RULINGS_NAME):
        found += [str(p) for p in results_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E182_lock.json, the same bytes, with 'sha256' of its
    contents); refuses a different existing lock or any statistic written before it. Then commit the copy."""
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    rec = lock_contents(log=log)
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if old.get('sha256') == rec['sha256']:
            log(f'{old_p} exists with these contents: not rewritten')
            return old
        raise RuntimeError(f'{old_p} exists and differs: the lock is not rewritten')
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, lock_path())
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} first')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's settings, wirings, resamples, thresholds, bars and open points are the lock's (ValueError
    otherwise)."""
    bad = []
    if [s['name'] for s in lock.get('settings') or []] != setting_names():
        bad.append('settings')
    if lock.get('t_wirings') != list(T_WIRINGS):
        bad.append('wirings')
    s = lock.get('seeds') or {}
    if (s.get('boot'), s.get('n_boot')) != (BOOT_SEED, N_BOOT):
        bad.append('seeds')
    th = lock.get('thresholds') or {}
    if (th.get('class_share'), th.get('near_tie_share'), th.get('check_tol'), th.get('share_tol'), th.get('ci')) != \
            (CLASS_SHARE, NEAR_TIE_SHARE, CHECK_TOL, SHARE_TOL, list(CI)):
        bad.append('thresholds')
    b = (lock.get('definitions') or {}).get('bars') or {}
    if (b.get('improve_se'), b.get('adds'), b.get('stands_in')) != (IMPROVE_SE, ADDS_BAR, STANDS_IN_BAR):
        bad.append('bars')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def changed_inputs(lock: Mapping) -> List[str]:
    """The lock's input files whose sha256 has changed since (the note aside)."""
    out = []
    for name, e in (lock.get('files') or {}).items():
        if name == 'note' or e.get('sha256') is None:
            continue
        p = _abs(e['path'])
        if not p.exists() or _sha256_file(p) != e['sha256']:
            out.append(name)
    return out


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its sha256
    its contents'; with `check` its input files unchanged and the code's constants the lock's (a changed code file is
    printed, not refused: the identities are made for each code state). PermissionError before; ValueError for a
    changed input, constant or sha256."""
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
    if lock.get('sha256') != _lock_sha(lock):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if check:
        ch = changed_inputs(lock)
        if ch:
            raise ValueError(f"inputs changed since the lock: {ch} (OPEN_POINTS e178_of_record: the parts refuse until "
                             'a ruling)')
        for name, e in (lock.get('code_files') or {}).items():
            if _sha256_file(_abs(e['path'])) != e['sha256']:
                print(f"note: {name} changed since the lock (its sha256 {e['sha256'][:12]}); the identities are made "
                      'for the code as it stands', flush=True)
        check_lock_constants(lock)
    return lock


# ---------------------------------------------------------------------------
# the read (design item 2): each saved read's views once

def _read_one(lock: Mapping, s: Setting, inp: str, F, log=print) -> dict:
    """One setting's T runs on one input read once (E143's `read_runs`), after checking each run's files against the
    lock's read list; saved to E143's `views_path`; a view whose runs' digests are those recorded beside it is kept."""
    M = _E143()
    path = M.views_path(s.name, inp)
    side = path.with_suffix('.json')
    want = {w: lock['reads'][s.name][inp][w]['digest'] for w in T_WIRINGS}
    if path.exists() and _read_json(side).get('digests') == want:
        return dict(setting=s.name, input=inp, status='saved before', seconds=0.0)
    t0 = time.time()
    runs = {}
    for w in T_WIRINGS:
        r = load_setting_run(s, inp, w, F)
        if r is None:
            raise RuntimeError(f'{s.name} {inp} {w}: the run is not saved')
        got = run_entry(r)['digest']
        if got != want[w]:
            raise ValueError(f"{s.name} {inp} {w}: the run's files differ from the lock's read list")
        runs[w] = r
    df = M.read_runs(s.name, inp, runs)
    df['n_wirings'] = len(runs)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)
    _write_json(side, dict(setting=s.name, input=inp, digests=want, time=_now(), host=_host()))
    log(f'E182 read {s.name} {inp}: {len(runs)} wirings, {time.time() - t0:.0f} s')
    return dict(setting=s.name, input=inp, status=f'read {len(runs)} wirings', seconds=round(time.time() - t0, 1))


@contextlib.contextmanager
def views() -> Iterator[Path]:
    """E143's views redirected to this experiment's folder (E143's `views_at`), with this module's sides cleared, for
    the block: every read and every side is this experiment's."""
    with _E143().views_at(views_dir()) as d:
        _SIDES.clear()
        try:
            yield d
        finally:
            _SIDES.clear()


def part_read(settings: Optional[Sequence[str]] = None, log=print) -> pd.DataFrame:
    """Design item 2 under the committed lock: every setting on every input it reads (`_read_one`); a summary per file
    (read_summary.csv) and provenance_read.json."""
    lock = require_lock()
    t0 = time.time()
    rows = []
    with views(), e136() as F:
        for s in SETTINGS:
            if settings is not None and s.name not in settings:
                continue
            for inp in s.inputs:
                rows.append(_read_one(lock, s, inp, F, log))
    out = pd.DataFrame(rows)
    _write_csv(out, 'read_summary.csv')
    _write_json(results_dir() / 'provenance_read.json', dict(
        part='read', script=SCRIPT, lock_sha256=lock['sha256'], code_state=code_state(), views=str(views_dir()),
        threads=os.environ.get('OMP_NUM_THREADS'), seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
        **_commits()))
    return out


# ---------------------------------------------------------------------------
# the sides and the values against many references

_SIDES: Dict[Tuple[str, Tuple[str, ...]], object] = {}


def side_of(key: str, names: Optional[Sequence[str]] = None):
    """E143's side of a stage or panel key from this experiment's views (the settings of `names`, default every one),
    cached inside `views`."""
    names = tuple(setting_names() if names is None else names)
    if (key, names) not in _SIDES:
        M = _E143()
        if not M.flies_path(key).exists():
            raise RuntimeError(f'{M.flies_path(key)}: no flies read for {key} (--part read first)')
        _SIDES[(key, names)] = M.load_side(key, list(names))
    return _SIDES[(key, names)]


def sides_of(names: Sequence[str]) -> Callable[[str], object]:
    """`side_of` kept to the settings of `names` (E143's `side_of` argument)."""
    return lambda key: side_of(key, names)


def reference_weights(lock143: Mapping, draws: Optional[Mapping[str, np.ndarray]]) -> Tuple[Dict[str, np.ndarray],
                                                                                             int, int]:
    """Per megamat stage ('stage/megamat/on') and held-out panel key, references x flies weights: the resamples of
    `draws` (none for None), then all the flies, then the split of record (E136's held-out half at megamat; all the
    panel's flies at a held-out panel). Returns (weights, index of all the flies, index of the split of record)."""
    M = _E143()
    mkeys = [M.megamat_key(s) for s in LOSS_STAGES]
    W = {}
    nb = 0
    for key in mkeys + list(PANEL_KEYS):
        n = len(M.lock_flies(lock143, key))
        rows = []
        if draws is not None:
            d = np.asarray(draws[key])
            nb = int(d.shape[0])
            rows.append(M.boot_weights(n, d))
        rows.append(np.full((1, n), 1.0 / n))
        rows.append(M.half_weights(n, [M.e136_split(n)[1]]) if key in mkeys else np.full((1, n), 1.0 / n))
        W[key] = np.vstack(rows)
    return W, nb, nb + 1


def values_against(lock143: Mapping, W: Mapping[str, np.ndarray], drop_soma: Sequence[str] = ()):
    """E143's `weighted_values` on this experiment's sides (inside `views`), every megamat side's flies checked
    against E143's lock (the panels' are checked by E143)."""
    M = _E143()
    for st in LOSS_STAGES:
        M.check_side_flies(side_of(M.megamat_key(st)), M.lock_flies(lock143, M.megamat_key(st)))
    return M.weighted_values(lock143, W, drop_soma, side_of=side_of, wirings=T_WIRINGS)


def as_family(rv, name: str, ref: str):
    """E143's `Resampled` kept to one comparison as E143's `reclass` reads it: `name` under its own name and `ref` as
    'family' (E144's `restrict` without the wirings); a value either lacks is left out."""
    M = _E143()

    def pick(d: Mapping[str, np.ndarray]) -> Dict[str, np.ndarray]:
        return {name: d[name], 'family': d[ref]} if name in d and ref in d else {}
    return M.Resampled(mega={k: pick(d) for k, d in rv.mega.items()}, guard={k: pick(d) for k, d in rv.guard.items()},
                       panels={k: pick(d) for k, d in rv.panels.items()},
                       guard_panels={k: pick(d) for k, d in rv.guard_panels.items()})


def _at(arr: Optional[np.ndarray], i: int) -> Dict[str, float]:
    """A references x T-wirings array's row i as {wiring: value}, the finite values only ({} for None)."""
    if arr is None:
        return {}
    return {w: float(arr[i, j]) for j, w in enumerate(T_WIRINGS) if np.isfinite(arr[i, j])}


def mega_at(rv, name: str, i: int) -> Dict[str, Dict[str, float]]:
    """A setting's megamat values at reference i as E136's `megamat_values` gives them (per wiring 'stage',
    'downstream' and each stage); a wiring missing any of them is left out."""
    keys = ['stage', 'downstream', *LOSS_STAGES]
    by = {k: _at(rv.mega[k].get(name), i) for k in keys}
    return {w: {k: by[k][w] for k in keys} for w in T_WIRINGS if all(w in by[k] for k in keys)}


def panels_at(d: Mapping[str, Mapping[str, np.ndarray]], name: str, i: int) -> Dict[Tuple[str, str, str],
                                                                                     Dict[str, float]]:
    """A setting's held-out panels at reference i as E136's `panel_values` gives them."""
    return {tuple(k.split('/')): _at(v.get(name), i) for k, v in d.items() if v.get(name) is not None}


def guard_at(rv, name: str, i: int) -> Dict[str, Dict[str, float]]:
    """A setting's every-view stage values at reference i, per wiring."""
    by = {s: _at(rv.guard[s].get(name), i) for s in LOSS_STAGES}
    return {w: {s: by[s][w] for s in LOSS_STAGES} for w in T_WIRINGS if all(w in by[s] for s in LOSS_STAGES)}


# ---------------------------------------------------------------------------
# the records and the classes on every reference

def build_record(rv, name: str, ref: str, split: int, spreads: Mapping[str, Mapping[str, float]],
                 flags: Mapping[str, Mapping[str, str]], failed: Sequence[str] = ()) -> dict:
    """E139's class record of `name` against `ref` (the family at the same pulse) on the split of record (index
    `split`; OPEN_POINTS class_record): E136's `classify` on T with the pulse's spreads ('measure', 'guard'), the
    realism flags (`flags`, per setting per wiring) and, where `failed` names failed holds of record, the fixed reason
    'a hold fails' with the class HOLD_FAILS."""
    F = _F()
    fam = F.FAMILY
    mega = {name: mega_at(rv, name, split), fam: mega_at(rv, ref, split)}
    panels = {name: panels_at(rv.panels, name, split), fam: panels_at(rv.panels, ref, split)}
    guard = dict(mega={name: guard_at(rv, name, split), fam: guard_at(rv, ref, split)},
                 panels={name: panels_at(rv.guard_panels, name, split), fam: panels_at(rv.guard_panels, ref, split)},
                 spreads=dict(spreads['guard']))
    realism = {name: dict(flags.get(name) or {}), fam: dict(flags.get(ref) or {})}
    rec = F.classify(name, LOSS_STAGES, mega, panels, dict(spreads['measure']), realism, {}, None, guard,
                     wirings=T_WIRINGS)
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['reference'] = ref
    if failed:
        rec['reasons'] = list(rec.get('reasons') or []) + ['a hold fails: ' + ', '.join(failed)]
        rec['cls'] = HOLD_FAILS
    return rec


def e139_classes(rec: Mapping, rv, name: str, ref: str) -> Tuple[np.ndarray, Dict[str, dict]]:
    """E139's class on every reference of `rv` (E143's `reclass` of the record against `ref` as the family); a record
    whose class is HOLD_FAILS keeps it on every reference."""
    M = _E143()
    cls, comps = M.reclass(rec, name, as_family(rv, name, ref), EXPERIMENT)
    if rec.get('cls') == HOLD_FAILS:
        cls = np.array([HOLD_FAILS] * len(cls), dtype=object)
    return cls, comps


def _compare_at(a: Optional[np.ndarray], b: Optional[np.ndarray], spread: float, split: int) -> dict:
    """E136's `compare` of two references x T-wirings arrays at the split of record (its standard error and spread are
    the record every reference keeps)."""
    return _F().compare(_at(a, split), _at(b, split), float(spread), T_WIRINGS)


def adds_classes(rv, name: str, fitted: str, split: int, spread: float, bar: float) -> Tuple[np.ndarray, dict]:
    """"Adds to the fitted model" on every reference: megamat's stage error under the fitted model's at the same
    pulse by more than IMPROVE_SE standard errors (the record's, at the split of record) and by more than `bar`
    (OPEN_POINTS adds_bar); 'not read' where a value is missing. Returns (classes, the comparison)."""
    a, f = rv.mega['stage'].get(name), rv.mega['stage'].get(fitted)
    rec = _compare_at(a, f, spread, split)
    c = _E143()._cmp(a, f, rec)
    if c is None:
        K = len(next(iter(rv.mega['stage'].values())))
        return np.array([NOT_READ] * K, dtype=object), dict(record=rec)
    adds = c['improves'] & (c['change'] < -bar)
    return np.where(adds, 'adds', 'does not add').astype(object), dict(record=rec, change=c['change'])


def stands_in_classes(rv, name: str, fitted: str, split: int, spreads: Mapping[str, float]) -> Tuple[np.ndarray,
                                                                                                         dict]:
    """"Stands in for the rise" (E176's `stands_in`) on every reference: megamat's stage error minus the fitted
    model's (mean over T) not above STANDS_IN_BAR, and no held-out panel of HOLDS_PANELS worse than the fitted model's
    by more than its spread (the record's at the split of record); 'not read' where a panel or a value is missing."""
    M = _E143()
    a, f = rv.mega['stage'].get(name), rv.mega['stage'].get(fitted)
    K = len(next(iter(rv.mega['stage'].values())))
    if a is None or f is None:
        return np.array([NOT_READ] * K, dtype=object), {}
    change = (a - f).mean(axis=1)
    worse = np.zeros(K, bool)
    recs = {}
    for k in HOLDS_KEYS:
        pa, pf = rv.panels.get(k, {}).get(name), rv.panels.get(k, {}).get(fitted)
        rec = _compare_at(pa, pf, spreads.get(k, np.nan), split)
        recs[k] = rec
        c = M._cmp(pa, pf, rec)
        if c is None or not np.isfinite(float(spreads.get(k, np.nan))):
            return np.array([NOT_READ] * K, dtype=object), dict(panels=recs)
        worse |= c['worse']
    ok = np.isfinite(change) & (change <= STANDS_IN_BAR) & ~worse
    cls = np.where(ok, 'stands in', 'does not stand in').astype(object)
    cls[~np.isfinite(change)] = NOT_READ
    return cls, dict(change=change, panels=recs)


def own_classes(rv, name: str, base: str, split: int, spreads: Mapping[str, float]) -> Dict[str, Tuple[np.ndarray,
                                                                                                       dict]]:
    """The own change (E177's `own_change`) at each held-out panel on every reference: 'nearer' (under the base's by
    more than IMPROVE_SE standard errors of the record), 'further' (worse than the spread), else 'within'; a panel
    either lacks is left out. Returns per key (classes, the comparison)."""
    M = _E143()
    out = {}
    for k in HOLDS_KEYS:
        pa, pb = rv.panels.get(k, {}).get(name), rv.panels.get(k, {}).get(base)
        rec = _compare_at(pa, pb, spreads.get(k, np.nan), split)
        c = M._cmp(pa, pb, rec)
        if c is None:
            continue
        cls = np.where(c['improves'], 'nearer', np.where(c['worse'], 'further', 'within')).astype(object)
        out[k] = (cls, dict(record=rec, change=c['change']))
    return out


def class_arrays(rv, split: int, spreads_all: Mapping[str, Mapping[str, Mapping[str, float]]],
                 flags: Mapping[str, Mapping[str, str]], failed: Mapping[str, Sequence[str]],
                 names: Optional[Sequence[str]] = None, with_bars: bool = False):
    """Every class kind of every setting (of `names`) on every reference of `rv` (`kinds_of`), with E139's records.
    Returns ({(setting, kind): classes}, {setting: record}) and, with `with_bars`, a third dict: per (setting, kind) of
    kinds 'e139' and 'adds' its megamat comparison's record (its standard error and spread: the bar); the own change's
    kinds 'own:<key>'."""
    out: Dict[Tuple[str, str], np.ndarray] = {}
    recs: Dict[str, dict] = {}
    bars: Dict[Tuple[str, str], dict] = {}
    for nm in (setting_names() if names is None else names):
        s = SETTING_BY_NAME[nm]
        if nm not in rv.mega['stage']:
            continue
        sp = spreads_all[s.pulse]
        fam, fit = FAMILY_AT[s.pulse], FITTED_AT[s.pulse]
        kinds = kinds_of(nm)
        if 'e139' in kinds:
            rec = build_record(rv, nm, fam, split, sp, flags, failed.get(nm) or ())
            recs[nm] = rec
            out[(nm, 'e139')] = e139_classes(rec, rv, nm, fam)[0]
            bars[(nm, 'e139')] = dict(rec.get('megamat') or {})
        if 'adds' in kinds:
            out[(nm, 'adds')], info = adds_classes(rv, nm, fit, split, sp['measure']['stage'], ADDS_BAR[s.pulse])
            bars[(nm, 'adds')] = dict(info.get('record') or {})
        if 'stands_in' in kinds:
            out[(nm, 'stands_in')] = stands_in_classes(rv, nm, fit, split, sp['measure'])[0]
        if 'own' in kinds and s.base in rv.mega['stage']:
            for k, (cls, _) in own_classes(rv, nm, s.base, split, sp['measure']).items():
                out[(nm, f'own:{k}')] = cls
    return (out, recs, bars) if with_bars else (out, recs)


def panels_read(name: str) -> int:
    """The number of E136's held-out panels (HOLDS_KEYS) a setting was read on."""
    ins = set(SETTING_BY_NAME[name].inputs)
    return sum(k.split('/')[0] in ins for k in HOLDS_KEYS)


def keeps_the_rise(name: str) -> bool:
    """A setting whose base is the fitted model at its pulse keeps the rise of the inhibition among KCs: 'stands in
    for the rise' is not read for it (the rulings, stands_in; E177's ruling stands_in_arms)."""
    s = SETTING_BY_NAME[name]
    return s.base == FITTED_AT[s.pulse]


# ---------------------------------------------------------------------------
# the shares and the changes

def read_as_of(name: str, kind: str, of_record: Optional[Mapping], returns: bool) -> str:
    """How a class row is read (the rulings, point shares; READ_AS): 'not read: keeps the rise' for 'stands in' of
    a setting whose base is the fitted model; 'fixed' for a failed hold of record; 'step 0, a description' for step 0's
    classes; 'of record' where a class of record returns on the split of record by this code, 'of record, not returned
    on the split' where it does not; else 'not of record'."""
    if kind == 'stands_in' and keeps_the_rise(name):
        return 'not read: keeps the rise'
    if not of_record:
        return 'not of record'
    if str(of_record.get('cls')) == HOLD_FAILS:
        return 'fixed'
    if of_record.get('description'):
        return 'step 0, a description'
    return 'of record' if returns else 'of record, not returned on the split'


def share_row(name: str, kind: str, cls: np.ndarray, n_boot: int, all_i: int, split: int,
              of_record: Optional[Mapping] = None, bar: Optional[Mapping] = None,
              less_exact: Sequence[str] = ()) -> dict:
    """One class through the resamples: the class of record (or, where none, the class on the split of record, marked
    'not of record'), the class against all the flies and on the split of record, each class's share of the resamples
    and the share giving the scored class; how the row is read (`read_as_of`); 'stands' (CLASS_SHARE or more) and
    'near_tie' (more than a fifth of the resamples give another class) only for a row read 'of record'; 'at_threshold'
    (the share within AT_THRESHOLD of CLASS_SHARE); 'less_exact' (kinds e139, adds and stands_in of a setting of
    `less_exact`, whose change drifts beyond CHECK_TOL through the shortcut); the panels read; and for kinds e139 and
    adds the bar's standard error and whether the split of record sets it ('bar_from_split': the SD term is the
    larger, the row's bar resting on the shortcut's held-out half)."""
    boot = np.asarray(cls[:n_boot], dtype=object)
    scored = str(of_record['cls']) if of_record else str(cls[split])
    sh = float(np.mean(boot == scored)) if len(boot) else np.nan
    returns = bool(str(cls[split]) == scored)
    read_as = read_as_of(name, kind, of_record, returns)
    rec = read_as == 'of record'
    se = spread = np.nan
    if kind in ('e139', 'adds') and bar and bar.get('complete'):
        se, spread = float(bar['se']), float(bar['spread'])
    return dict(setting=name, pulse=SETTING_BY_NAME[name].pulse, kind=kind, cls_scored=scored,
                of_record=bool(of_record), record_source=(of_record or {}).get('source', ''), read_as=read_as,
                returns_on_split=returns, cls_split=str(cls[split]), cls_all_flies=str(cls[all_i]), share_scored=sh,
                stands=bool(rec and np.isfinite(sh) and sh >= CLASS_SHARE),
                near_tie=bool(rec and np.isfinite(sh) and sh < NEAR_TIE_SHARE),
                at_threshold=bool(np.isfinite(sh) and abs(sh - CLASS_SHARE) <= AT_THRESHOLD + 1e-12),
                less_exact=bool(kind in ('e139', 'adds', 'stands_in') and name in set(less_exact)),
                panels_read=panels_read(name), bar_se=se,
                bar_from_split=bool(np.isfinite(se) and np.isfinite(spread) and se > spread / 2.0 + 1e-12),
                shares=json.dumps({c: float(np.mean(boot == c)) for c in sorted(set(map(str, boot)))}))


def change_row(name: str, against: str, other: str, statistic: str, a: Optional[np.ndarray], b: Optional[np.ndarray],
               n_boot: int, all_i: int, split: int) -> Optional[dict]:
    """One change (the mean over T of `name`'s per-wiring values minus `other`'s) with its 5 % to 95 % interval over the
    resamples; None where either is missing."""
    if a is None or b is None:
        return None
    d = (np.asarray(a) - np.asarray(b)).mean(axis=1)
    boot = d[:n_boot]
    lo, hi = (np.quantile(boot, CI) if len(boot) and np.isfinite(boot).all() else (np.nan, np.nan))
    return dict(setting=name, pulse=SETTING_BY_NAME[name].pulse, against=against, other=other, statistic=statistic,
                split=float(d[split]), all_flies=float(d[all_i]), lo=float(lo), hi=float(hi),
                excludes_zero=bool(lo > 0 or hi < 0), share_below_zero=float(np.mean(boot < 0)) if len(boot) else np.nan)


def change_rows(rv, n_boot: int, all_i: int, split: int, names: Optional[Sequence[str]] = None) -> List[dict]:
    """Every setting's changes from the family, the fitted model and its own base at the same pulse: megamat's stage
    error, each stage, each held-out panel (and the kiwi mixtures) on strength, and the guard (every view) at each stage
    and panel."""
    rows = []
    for nm in (setting_names() if names is None else names):
        s = SETTING_BY_NAME[nm]
        if nm not in rv.mega['stage']:
            continue
        others = [('family', FAMILY_AT[s.pulse]), ('fitted', FITTED_AT[s.pulse])] + \
            ([('base', s.base)] if s.base and s.base not in (FAMILY_AT[s.pulse], FITTED_AT[s.pulse]) else [])
        for against, o in others:
            if o == nm:
                continue
            stats = [('megamat', rv.mega['stage']), ('downstream', rv.mega['downstream'])] + \
                [(f'stage/{st}', rv.mega[st]) for st in LOSS_STAGES] + \
                [(f'panel/{k}', rv.panels.get(k, {})) for k in PANEL_KEYS] + \
                [(f'guard/{st}', rv.guard[st]) for st in LOSS_STAGES] + \
                [(f'guard/{k}', rv.guard_panels.get(k, {})) for k in PANEL_KEYS]
            for stat, d in stats:
                r = change_row(nm, against, o, stat, d.get(nm), d.get(o), n_boot, all_i, split)
                if r is not None:
                    rows.append(r)
    return rows


def share_rows(arrays: Mapping[Tuple[str, str], np.ndarray], n_boot: int, all_i: int, split: int,
               of_record: Optional[Mapping[Tuple[str, str], dict]] = None,
               bars: Optional[Mapping[Tuple[str, str], dict]] = None, less_exact: Sequence[str] = ()) -> List[dict]:
    """`share_row` of every class array, with its class of record where one exists, its bar and the settings less
    exact through the shortcut."""
    rec, bars = of_record or {}, bars or {}
    return [share_row(nm, kind, cls, n_boot, all_i, split, rec.get((nm, kind)), bars.get((nm, kind)), less_exact)
            for (nm, kind), cls in arrays.items()]


# ---------------------------------------------------------------------------
# the outcomes

def _share(rows: pd.DataFrame, name: str, kind: str, cls: str) -> float:
    """The share of the resamples on which `name`'s class of `kind` is `cls` (NaN where not read)."""
    x = rows[(rows.setting == name) & (rows.kind == kind)]
    if not len(x):
        return np.nan
    return float(json.loads(x.shares.iloc[0]).get(cls, 0.0))


def _interval(changes: pd.DataFrame, name: str, against: str, statistic: str) -> Optional[Tuple[float, float]]:
    x = changes[(changes.setting == name) & (changes.against == against) & (changes.statistic == statistic)]
    return None if not len(x) else (float(x.lo.iloc[0]), float(x.hi.iloc[0]))


def all_panels(name: str) -> bool:
    """Whether a setting was read on all four of E136's held-out panels (it can read 'holds')."""
    return panels_read(name) == len(HOLDS_KEYS)


def f_reading(shares: pd.DataFrame) -> dict:
    """(f) as ruled (the rulings, outcomes): at each pulse the two settings' shares of 'holds' (F_PAIR); a setting not
    read on all four held-out panels there has only a bound, its share of 'holds' plus its share of IMPROVES_UNREAD (the
    share on which megamat improves with no stage and no view worse), and the other is 'the larger' only where its share
    exceeds that bound, else the pulse reads 'not read'; with both read, the larger share, or 'tie'. (f) is given where
    both pulses name the same setting; a difference under F_MARGIN at either pulse makes it a near-tie."""
    out: Dict[str, object] = {}
    diffs = []
    for p in PULSES:
        names = {x: f'{x}@{SUFFIX[p]}' for x in F_PAIR}
        val, bound = {}, {}
        for x, nm in names.items():
            h = _share(shares, nm, 'e139', 'holds')
            if all_panels(nm):
                val[x] = h
            else:
                bound[x] = h + _share(shares, nm, 'e139', IMPROVES_UNREAD) if np.isfinite(h) else np.nan
        rec = dict(shares=val, bounds=bound)
        if len(val) == 2 and all(np.isfinite(v) for v in val.values()):
            a, b = val[F_PAIR[0]], val[F_PAIR[1]]
            rec['larger'] = F_PAIR[0] if a > b else F_PAIR[1] if b > a else 'tie'
            diffs.append(abs(a - b))
        elif len(val) == 1 and len(bound) == 1:
            (x, v), (y, bd) = next(iter(val.items())), next(iter(bound.items()))
            if np.isfinite(v) and np.isfinite(bd) and v > bd:
                rec['larger'] = x
                diffs.append(v - bd)
            else:
                rec['larger'] = 'not read'
        else:
            rec['larger'] = 'not read'
        out[p] = rec
    la, lb = out[FLIES]['larger'], out[HALF]['larger']
    given = bool(la == lb and la in F_PAIR)
    out.update(given=given, near_tie=bool(any(d < F_MARGIN for d in diffs)), margin=F_MARGIN)
    return out


def outcome_letters(identities_exact: bool, shares: pd.DataFrame, changes: pd.DataFrame) -> dict:
    """The outcomes (OPEN_POINTS outcomes, as ruled): the first of (z), (a), (b), (c) that applies ('letter'), and
    (d), (e), (f) beside, with the numbers each reads; 'a_at_threshold' and 'd_at_threshold' where the share lies within
    AT_THRESHOLD of CLASS_SHARE (the letter as coded; (a) then goes to Tom and Yang worded so); (f) by `f_reading`.
    RuntimeError where a class the letters read (LETTER_CLASSES) is not read 'of record' (it cannot be under an exact
    identity record)."""
    if 'read_as' in shares:
        for nm, kind in LETTER_CLASSES:
            x = shares[(shares.setting == nm) & (shares.kind == kind)]
            if len(x) and str(x.read_as.iloc[0]) != 'of record':
                raise RuntimeError(f"{nm} {kind}: a class the letters read is read {x.read_as.iloc[0]!r}")
    hold = f'{HOLDING_ARM}@{SUFFIX[FLIES]}'
    a_share = _share(shares, hold, 'e139', 'holds')
    fall = _interval(changes, hold, 'family', 'megamat')
    fall_stands = bool(fall is not None and fall[1] < 0)
    a = bool(np.isfinite(a_share) and a_share >= CLASS_SHARE)
    if not identities_exact:
        letter = 'z'
    elif a:
        letter = 'a'
    elif fall is not None and fall_stands:
        letter = 'b'
    elif fall is not None:
        letter = 'c'
    else:
        letter = None
    d_share = _share(shares, FITTED_AT[FLIES], 'e139', 'megamat only')
    e_iv = _interval(changes, hold, 'fitted', 'panel/mixtures/cmix/on')
    f = f_reading(shares)
    near = lambda v: bool(np.isfinite(v) and abs(v - CLASS_SHARE) <= AT_THRESHOLD + 1e-12)
    beside = [k for k, v in (('d', np.isfinite(d_share) and d_share >= CLASS_SHARE),
                             ('e', e_iv is not None and e_iv[0] > 0), ('f', f['given'])) if v]
    return dict(letter=letter, beside=beside, a_share_holds=a_share, a_at_threshold=near(a_share),
                fall_interval=fall, fall_stands=fall_stands, d_share_megamat_only=d_share,
                d_at_threshold=near(d_share), e_cmix_interval=e_iv, f=f, f_near_tie=f['near_tie'],
                texts={k: OUTCOMES[k] for k in ([letter] if letter else []) + beside})


# ---------------------------------------------------------------------------
# the code state and the identities (design item 1)

def code_state(files: Optional[Sequence[str]] = None, root: Optional[Path] = None) -> dict:
    """The state of the code the identities and parts run: the sha256 of each of `files` (default CODE_FILES, relative
    to `root`, default the repository) and `digest`, the sha256 of the [file, sha256] pairs in that order. No olfsysm
    build enters: nothing is simulated."""
    root = H.HERE if root is None else Path(root)
    files = tuple(CODE_FILES if files is None else files)
    sha = {f: _sha256_file(root / f) for f in files}
    return dict(files=sha, digest=hashlib.sha256(json.dumps([[f, sha[f]] for f in files]).encode()).hexdigest())


def identity_paths(digest: str) -> Tuple[Path, Path]:
    stem = f'identity_{str(digest)[:12]}'
    return results_dir() / f'{stem}.csv', results_dir() / f'{stem}.json'


def _row(identity: str, item: str, ours, theirs, tol: float, gates: bool = True, **extra) -> dict:
    """An identity's row: numbers within `tol`, or strings equal."""
    if isinstance(theirs, str) or isinstance(ours, str):
        differ = int(str(ours) != str(theirs))
        return dict(identity=identity, item=item, ours=str(ours), theirs=str(theirs), diff=np.nan, tol=np.nan,
                    differ=differ, gates=bool(gates), **extra)
    o, t = float(ours), float(theirs)
    d = abs(o - t) if (np.isfinite(o) and np.isfinite(t)) else (0.0 if (np.isnan(o) and np.isnan(t)) else np.inf)
    return dict(identity=identity, item=item, ours=o, theirs=t, diff=d, tol=float(tol), differ=int(not d <= tol),
                gates=bool(gates), **extra)


def identity_values(rv2, all_i: int, split: int, tab: Optional[pd.DataFrame] = None) -> List[dict]:
    """Identity 1 under the gate as ruled (the rulings, identity_values): against all the flies, megamat's stage
    error and each stage by this code against every score table that holds them (`scored_values`, E178's and E174's
    too), gating at EXACT_TOL; on E136's held-out half, the stage error of the references (CHECK_REFERENCES) gating at
    CHECK_TOL (E143's check); every other held-half value beside, its `differ` at CHECK_TOL."""
    tab = scored_values() if tab is None else tab
    rows = []
    for r in tab.itertuples():
        name = r.setting
        i = {'all': all_i, 'held': split}.get(r.half)
        if i is None:
            continue
        exact = r.half == 'all'
        gate_stage = exact or name in CHECK_REFERENCES
        tol = EXACT_TOL if exact else CHECK_TOL
        if name not in rv2.mega['stage']:
            rows.append(_row('1_values', f'{r.table}|{name}|{r.half}|stage', np.nan, r.stage, tol, gate_stage,
                             note='not read by this code'))
            continue
        ours = {k: float(np.mean(rv2.mega[k][name][i])) for k in ['stage', *LOSS_STAGES]}
        rows.append(_row('1_values', f'{r.table}|{name}|{r.half}|stage', ours['stage'], r.stage, tol, gate_stage,
                         note='gates' if gate_stage else 'beside: the shortcut\'s check'))
        for st in LOSS_STAGES:
            rows.append(_row('1_values', f'{r.table}|{name}|{r.half}|{st}', ours[st], getattr(r, st), tol, exact,
                             note='gates' if exact else 'beside: the shortcut\'s check'))
    return rows


def identity_classes(rv2, all_i: int, split: int, spreads_all, flags, failed) -> Tuple[List[dict], Dict[str, dict]]:
    """Identity 2: every class of record (`classes_of_record`) against the class by this code on the split of record
    (`class_arrays` on the two references); those of E175's, E176's and E177's scores gate. Returns (rows, the built
    records)."""
    arrays, recs = class_arrays(rv2, split, spreads_all, flags, failed)
    rows = []
    for (nm, kind), v in classes_of_record().items():
        cls = arrays.get((nm, kind))
        ours = NOT_READ if cls is None else str(cls[split])
        rows.append(_row('2_classes', f"{v['source']}|{nm}|{kind}", ours, v['cls'], 0.0, v['gates'],
                         all_flies=None if cls is None else str(cls[all_i]), description=bool(v.get('description'))))
    return rows, recs


def record_differences(recs: Mapping[str, dict]) -> pd.DataFrame:
    """Beside identity 2 (OPEN_POINTS class_record): per built E139 record and comparison its change and standard error
    against the score's record of the same comparison, where a score keeps it."""
    e175 = _read_json(_res(E175, 'classes.json')).get('classes') or {}
    e177 = _read_json(_res(E177, 'classes.json'))
    e178 = _read_json(_res(E178, 'classes.json')).get('classes') or {}
    scored: Dict[str, dict] = {}
    for a in ('calyx1000', 'fitted'):
        scored[f'{a}@flies'] = (e175.get(a) or {}).get('fall') or {}
    for pulse, g in ((FLIES, (e177.get('classes') or {}).get('flies') or {}), (FLIES, e177.get('slowed') or {}),
                     (HALF, (e177.get('classes') or {}).get('half') or {})):
        for arm, rec in g.items():
            a = arm[:-4] if pulse == HALF and arm.endswith('-p05') else arm
            scored[f'{a}@{SUFFIX[pulse]}'] = rec.get('e139') or {}
    for arm, cell in E178_CELL.items():
        scored[f'{arm}@flies'] = (e178.get(cell) or {}).get('e139') or {}
    st0p = _res(E177, 'step0_classes.csv')
    st0 = pd.read_csv(st0p) if st0p.exists() else pd.DataFrame(columns=['arm'])
    rows = []
    for r in st0.itertuples():
        nm = f'{r.arm}@flies'
        if r.arm not in (*STEP0_DESCRIPTIONS, 'family-dep0.03') or nm not in recs:
            continue
        a = recs[nm].get('megamat') or {}
        if a.get('complete'):
            rows.append(dict(setting=nm, comparison='megamat', source='E177 step 0', change_built=a['change'],
                             change_scored=float(r.change_T), se_built=a['se'], se_scored=float(r.se),
                             d_change=a['change'] - float(r.change_T), d_se=a['se'] - float(r.se)))
    for nm, rec in recs.items():
        sc = scored.get(nm) or {}
        comps = [('megamat', rec.get('megamat'), sc.get('megamat'))]
        comps += [(f'stage/{s}', (rec.get('stages') or {}).get(s), (sc.get('stages') or {}).get(s)) for s in LOSS_STAGES]
        comps += [(f'panel/{k}', (rec.get('panels') or {}).get(k), (sc.get('panels') or {}).get(k)) for k in HOLDS_KEYS]
        for what, a, b in comps:
            if not a or not b or not a.get('complete') or not b.get('complete'):
                continue
            rows.append(dict(setting=nm, comparison=what, source='the score', change_built=a['change'],
                             change_scored=b['change'], se_built=a['se'], se_scored=b['se'],
                             d_change=a['change'] - b['change'], d_se=a['se'] - b['se']))
    return pd.DataFrame(rows)


SHORTCUT_TABLES: Tuple[str, ...] = (E175, E176, E177, E178, E174)


def shortcut_table(ours_held: Mapping[str, Mapping[str, float]], scored: pd.DataFrame) -> pd.DataFrame:
    """The shortcut's check, beside (the rulings' departure shortcut_table): per setting with a held-half value in a
    score table, megamat's stage error on E136's held-out half by this code (`ours_held`: per setting 'stage' and each
    stage) and by its score (the first of SHORTCUT_TABLES that holds it), the difference, that difference less the
    family's and less the fitted model's at its pulse (the drift of its two changes), each flagged beyond CHECK_TOL, the
    stage with the largest difference and its size, and whether a score holds the setting against all the flies."""
    held = scored[scored.half == 'held']
    first = {}
    for t in SHORTCUT_TABLES:
        for r in held[held.table == t].itertuples():
            first.setdefault(r.setting, r)
    diff = {nm: float(ours_held[nm]['stage']) - float(r.stage) for nm, r in first.items() if nm in ours_held}
    with_all = set(scored[scored.half == 'all'].setting)
    rows = []
    for nm in setting_names():
        if nm not in diff:
            continue
        s, r = SETTING_BY_NAME[nm], first[nm]
        st = {x: float(ours_held[nm][x]) - float(getattr(r, x)) for x in LOSS_STAGES}
        big = max(st, key=lambda x: abs(st[x]))
        df_, dt_ = diff.get(FAMILY_AT[s.pulse], np.nan), diff.get(FITTED_AT[s.pulse], np.nan)
        cf, ct = diff[nm] - df_, diff[nm] - dt_
        rows.append(dict(setting=nm, pulse=s.pulse, table=r.table, ours=float(ours_held[nm]['stage']),
                         theirs=float(r.stage), diff=diff[nm], beyond_value=bool(abs(diff[nm]) > CHECK_TOL),
                         change_drift_family=cf, change_drift_fitted=ct,
                         beyond_change=bool(abs(cf) > CHECK_TOL or abs(ct) > CHECK_TOL),
                         stage_largest=big, stage_largest_diff=st[big], all_flies_held=nm in with_all))
    return pd.DataFrame(rows)


def shortcut_rows(rv2, split: int) -> pd.DataFrame:
    """`shortcut_table` of this code's held-half values (reference `split` of `rv2`) against `scored_values`."""
    ours = {nm: {k: float(np.mean(rv2.mega[k][nm][split])) for k in ['stage', *LOSS_STAGES]}
            for nm in setting_names() if nm in rv2.mega['stage']}
    return shortcut_table(ours, scored_values())


def shortcut_of(ident: Mapping) -> pd.DataFrame:
    """The shortcut table written with an identity record ('shortcut' 'file'), empty where it holds none."""
    f = (ident.get('shortcut') or {}).get('file')
    p = results_dir() / f if f else None
    return pd.read_csv(p) if p is not None and p.exists() else pd.DataFrame(columns=['setting', 'beyond_change'])


def less_exact_settings(ident: Mapping) -> List[str]:
    """The settings whose change from the family or the fitted model drifts beyond CHECK_TOL through the shortcut
    (the identity record's shortcut table)."""
    t = shortcut_of(ident)
    return sorted(t[t.beyond_change.astype(bool)].setting) if len(t) else []


def identity_e143(lock143: Mapping) -> List[dict]:
    """Identity 3: E143's shares for the fitted model at 0.5 s through this code's views (fitted@0.5s and family@0.5s)
    and E143's resamples (its `resamples`, `resampled_values`, `class_interval_rows` with E136's classes.json record of
    A1): each class's share within SHARE_TOL of E143's class_shares.csv, the class against all flies the same, the
    megamat change's interval and all-flies value within CHECK_TOL of its intervals_changes.csv."""
    M = _E143()
    draws = M.resamples(lock143)
    # the two settings E143's reading of A1 reads, and no other: no resampled value of E182's own is computed
    rv = M.resampled_values(lock143, draws, side_of=sides_of([FAMILY_AT[HALF], FITTED_AT[HALF]]),
                            wirings=T_WIRINGS)
    rec = (_read_json(_res(E136, 'measure_strength', 'classes.json'))['classes'])['A1']
    sub = as_family(rv, FITTED_AT[HALF], FAMILY_AT[HALF])
    krow, crows = M.class_interval_rows(E136, 'A1', FITTED_AT[HALF], rec, sub, None)
    cs = pd.read_csv(_res(E143, 'class_shares.csv'))
    theirs = cs[(cs.table == E136) & (cs.arm == 'A1')].iloc[0]
    tsh = json.loads(theirs.shares)
    rows = []
    for c in sorted(set(tsh) | set(krow['shares'])):
        o, t = float(krow['shares'].get(c, 0.0)), float(tsh.get(c, 0.0))
        rows.append(_row('3_e143', f'A1|share|{c}', o, t, SHARE_TOL, True, exact_resamples=int(round(abs(o - t) * N_BOOT))))
    rows.append(_row('3_e143', 'A1|class against all flies', krow['cls_all_flies'], theirs.cls_all_flies, 0.0, True))
    rows.append(_row('3_e143', 'A1|share giving the scored class', krow['share_scored'], float(theirs.share_scored),
                     SHARE_TOL, True))
    ic = pd.read_csv(_res(E143, 'intervals_changes.csv'))
    ic = ic[(ic.table == E136) & (ic.arm == 'A1')].set_index('statistic')
    for r in crows:
        st = r['statistic']
        if st not in ic.index:
            continue
        for col in ('all_flies', 'lo', 'hi'):
            rows.append(_row('3_e143', f'A1|{st}|{col}', r[col], float(ic.loc[st, col]), CHECK_TOL,
                             gates=(st == 'megamat')))
    return rows


def identity_summary(tab: pd.DataFrame, lock: Mapping) -> dict:
    """The record of the identities' rows: 'complete' where every identity has rows, 'exact' where complete and no
    gating row differs; the failed gating rows and the differing rows beside."""
    have = set(tab.identity.astype(str)) if len(tab) else set()
    complete = bool(set(IDENTITIES) <= have)
    g = tab[(tab['differ'] != 0) & tab['gates'].astype(bool)] if len(tab) else tab
    b = tab[(tab['differ'] != 0) & ~tab['gates'].astype(bool)] if len(tab) else tab
    return dict(lock_sha256=lock['sha256'], complete=complete, exact=bool(complete and not len(g)),
                n_rows=int(len(tab)), failed=g[['identity', 'item', 'ours', 'theirs']].to_dict('records'),
                differ_beside=b[['identity', 'item', 'ours', 'theirs']].to_dict('records'),
                by_identity={k: dict(rows=int((tab.identity == k).sum()),
                                     gating=int(((tab.identity == k) & tab.gates.astype(bool)).sum()),
                                     differ_gating=int(((tab.identity == k) & tab.gates.astype(bool)
                                                        & (tab.differ != 0)).sum()))
                             for k in IDENTITIES} if len(tab) else {})


def part_identities(log=print) -> dict:
    """Design item 1 under the committed lock, for the code as it stands (`code_state`): identities 1 to 3 on this
    experiment's views (`part_read` first); identity_<digest[:12]>.csv and .json, with the built records' differences
    from the scores' beside (identity_<digest[:12]>_records.csv). A record of this state under the lock that is complete
    and exact is returned without reading again. No resampled class of E182's own is read: identity 3 is E143's."""
    lock = require_lock()
    t0 = time.time()
    state = code_state()
    cp, jp = identity_paths(state['digest'])
    old = _read_json(jp)
    if (old.get('lock_sha256') == lock['sha256'] and (old.get('code_state') or {}).get('digest') == state['digest']
            and old.get('complete') and old.get('exact')):
        log(f'{jp.name}: the identities of this code state are complete and exact; not made again')
        return old
    stamp = time.strftime('%Y%m%d-%H%M%S')
    for p in (cp, jp):
        if p.exists():
            os.replace(p, p.with_name(f'{p.stem}_before_{stamp}{p.suffix}'))
    M = _E143()
    lock143 = M.require_lock()
    spreads_all = lock['spreads']
    flags = lock['realism_flags']
    failed = lock['failed_holds']
    log(f"E182 identities: code state {state['digest'][:12]}, {_now()}")
    with views():
        W, nb, sp = reference_weights(lock143, None)
        rv2 = values_against(lock143, W)
        rows = identity_values(rv2, nb, sp)
        sct = shortcut_rows(rv2, sp)
        log(f"identity 1: {sum(r['differ'] for r in rows if r['gates'])} of {sum(r['gates'] for r in rows)} gating "
            f"rows differ ({time.time() - t0:.0f} s)")
        r2, recs = identity_classes(rv2, nb, sp, spreads_all, flags, failed)
        rows += r2
        log(f"identity 2: {sum(r['differ'] for r in r2 if r['gates'])} of {sum(r['gates'] for r in r2)} gating "
            f"classes differ ({time.time() - t0:.0f} s)")
        r3 = identity_e143(lock143)
        rows += r3
        log(f"identity 3: {sum(r['differ'] for r in r3 if r['gates'])} of {sum(r['gates'] for r in r3)} gating "
            f"rows differ ({time.time() - t0:.0f} s)")
    if code_state()['digest'] != state['digest']:
        raise RuntimeError('the code changed while the identities were made: no record written (make them again)')
    tab = pd.DataFrame(rows)
    _write_csv(tab, cp.name)
    rd = record_differences(recs)
    _write_csv(rd, f'{cp.stem}_records.csv')
    _write_csv(sct, f'{cp.stem}_shortcut.csv')
    mse = rd[(rd.comparison == 'megamat') & (rd.d_se.abs() > EXACT_TOL)] if len(rd) else rd
    rec = dict(part='identities', script=SCRIPT, gate=GATE_AS_RULED, **identity_summary(tab, lock), code_state=state,
               csv=cp.name, csv_sha256=_sha256_file(cp),
               records_beside=dict(file=f'{cp.stem}_records.csv',
                                   max_abs_d_change=float(rd.d_change.abs().max()) if len(rd) else None,
                                   max_abs_d_se=float(rd.d_se.abs().max()) if len(rd) else None,
                                   megamat_se_differ=mse[['setting', 'source', 'se_built', 'se_scored']
                                                         ].to_dict('records') if len(mse) else []),
               shortcut=dict(file=f'{cp.stem}_shortcut.csv',
                             beyond_value=sorted(sct[sct.beyond_value].setting) if len(sct) else [],
                             beyond_change=sorted(sct[sct.beyond_change].setting) if len(sct) else [],
                             without_all_flies=[n for n in setting_names()
                                                if not len(sct) or n not in set(sct[sct.all_flies_held].setting)]),
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), **_commits())
    _write_json(jp, rec)
    log(f"E182 identities ({jp.name}): complete {rec['complete']}, exact {rec['exact']}"
        + (f"; failed {rec['failed'][:6]}" if rec['failed'] else '') + f" ({rec['seconds']:.0f} s)")
    return rec


def identity_record(lock: Mapping, digest: str) -> dict:
    """The identities of the code state `digest`: that digest's record, under the lock's sha256 and complete
    (PermissionError otherwise)."""
    _, jp = identity_paths(digest)
    rec = _read_json(jp)
    if not rec:
        raise PermissionError(f'the identities are not made for the code state {str(digest)[:12]} ({jp.name} is '
                              'missing): --part identities')
    if (rec.get('code_state') or {}).get('digest') != digest:
        raise PermissionError(f'{jp.name} is the record of another code state')
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f'{jp.name} was made under another lock')
    if not rec.get('complete'):
        raise PermissionError(f'{jp.name}: the identities are not complete')
    return rec


def require_identity(lock: Mapping, state: Optional[Mapping] = None, exact: bool = True) -> dict:
    """The identity record of the code as it stands, complete under the lock; with `exact` also exact (RuntimeError
    otherwise: outcome (z), it stops)."""
    state = code_state() if state is None else state
    rec = identity_record(lock, str(state['digest']))
    if exact and not rec.get('exact'):
        raise RuntimeError(f"an identity fails for the code state {str(state['digest'])[:12]} (outcome (z)): "
                           f"{rec.get('failed')}")
    return rec


# ---------------------------------------------------------------------------
# the rulings on OPEN_POINTS (a planner's, before any class of E182's own is read)

def check_rulings(rec: Mapping, lock: Mapping, name: str = RULINGS_COPY.name) -> None:
    """A rulings record names the lock's sha256 ('lock_sha256') and its planner ('planner'), and rules on every one of
    OPEN_POINTS and on no other ('points': id -> the ruling, not empty); PermissionError otherwise."""
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f"{name} names another lock ({str(rec.get('lock_sha256'))[:12]})")
    pts = rec.get('points') or {}
    want = [p['id'] for p in OPEN_POINTS]
    missing = [k for k in want if not str(pts.get(k) or '').strip()]
    other = sorted(set(pts) - set(want))
    if missing or other or not str(rec.get('planner') or '').strip():
        raise PermissionError(f'{name} does not rule on the open points: missing {missing}, others {other}, '
                              f"planner {rec.get('planner')!r}")


def make_rulings_record(source: Path, log=print) -> dict:
    """Writes the planner's rulings record from `source` (its JSON, checked by `check_rulings` against the committed
    lock) to experiments/E182_rulings.json and results/.../rulings.json, the same bytes; a record of other contents is
    not rewritten. Then commit the copy: the parts that read classes open with it."""
    lock = require_lock()
    rec = json.loads(Path(source).read_text())
    check_rulings(rec, lock, Path(source).name)
    txt = json.dumps(rec, indent=1) + '\n'
    shared = results_dir() / RULINGS_NAME
    for q in (RULINGS_COPY, shared):
        if q.exists() and q.read_text() != txt:
            raise RuntimeError(f'{q} exists and differs: the rulings record is not rewritten')
    for q in (RULINGS_COPY, shared):
        tmp = q.with_name(f'.{q.name}.{os.getpid()}.tmp')
        tmp.write_text(txt)
        os.replace(tmp, q)
    log(f'wrote {RULINGS_COPY} and {shared} (sha256 {_sha256_file(RULINGS_COPY)}); commit {RULINGS_COPY.name}')
    return rec


def require_rulings(lock: Mapping, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The planner's rulings on the lock's open points, which come before any class of E182's own: experiments/
    E182_rulings.json, committed with no change, the same bytes as results/.../rulings.json, naming the lock's sha256
    and the planner and ruling on every one of OPEN_POINTS (`check_rulings`). PermissionError otherwise."""
    from kcq import stage_readings as R
    copy = RULINGS_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f"{copy.name}: no rulings on the lock's open points yet (a planner rules before any class "
                              'of E182 is read)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = results_dir() / RULINGS_NAME if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    rec = json.loads(copy.read_text())
    check_rulings(rec, lock, copy.name)
    return dict(rec, sha256=_sha256_file(copy))


def _gate(exact: bool = True) -> Tuple[dict, dict, dict]:
    """The committed lock, the committed rulings and the identity record of the code as it stands (exact unless
    `exact` is False), in that order; every part that reads a class of E182's own calls it first."""
    lock = require_lock()
    rul = require_rulings(lock)
    ident = require_identity(lock, exact=exact)
    return lock, rul, ident


def provenance(part: str, lock: Mapping, rul: Mapping, ident: Mapping, t0: float, **extra) -> None:
    _write_json(results_dir() / f'provenance_{part}.json', dict(
        part=part, script=SCRIPT, lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
        identity=dict(record=identity_paths(ident['code_state']['digest'])[1].name, exact=ident.get('exact')),
        code_state=code_state(), seconds=round(time.time() - t0, 1), host=_host(), time=_now(), **_commits(),
        **extra))


# ---------------------------------------------------------------------------
# the parts behind the rulings (design items 3 to 6 and the outcomes)

def _resampled(lock: Mapping, drop_soma: Sequence[str] = ()) -> Tuple[object, int, int, int]:
    """E143's resamples of its lock's flies with all the flies and the split of record after them, on this
    experiment's views (inside `views`). Returns (values, number of resamples, index of all the flies, of the split)."""
    M = _E143()
    lock143 = M.require_lock()
    if lock143.get('sha256') != lock['e143']['lock_sha256']:
        raise ValueError("E143's lock is not the one E182's lock records")
    draws = M.resamples(lock143, N_BOOT, BOOT_SEED)
    W, nb, sp = reference_weights(lock143, draws)
    return values_against(lock143, W, drop_soma), nb, nb, sp


def part_pulses(drop_soma: Sequence[str] = (), suffix: str = '', log=print) -> dict:
    """Design items 3 and 4 (and item 6's somata without aa's entry, with `drop_soma`): every setting's changes from the
    family, the fitted model and its own base at the same pulse with their intervals (changes<suffix>.csv), and every
    class kind through the resamples with its share and its class of record (class_shares<suffix>.csv); the built
    records (records<suffix>.json)."""
    lock, rul, ident = _gate()
    t0 = time.time()
    with views():
        rv, nb, all_i, sp = _resampled(lock, drop_soma)
        arrays, recs, bars = class_arrays(rv, sp, lock['spreads'], lock['realism_flags'], lock['failed_holds'],
                                          with_bars=True)
        ch = pd.DataFrame(change_rows(rv, nb, all_i, sp))
    sh = pd.DataFrame(share_rows(arrays, nb, all_i, sp, classes_of_record(), bars, less_exact_settings(ident)))
    _write_csv(ch, f'changes{suffix}.csv')
    _write_csv(sh, f'class_shares{suffix}.csv')
    _write_json(results_dir() / f'records{suffix}.json', recs)
    out = dict(n_boot=nb, suffix=suffix, drop_soma=list(drop_soma), n_changes=int(len(ch)), n_classes=int(len(sh)),
               n_stand=int(sh.stands.sum()) if len(sh) else 0, n_near_ties=int(sh.near_tie.sum()) if len(sh) else 0)
    provenance(f'pulses{suffix}', lock, rul, ident, t0, **out)
    log(f"pulses{suffix}: {out['n_classes']} classes, {out['n_stand']} stand ({time.time() - t0:.0f} s)")
    return out


def part_own(log=print) -> pd.DataFrame:
    """Design item 5: the own changes of the arm that holds (fitted-dep0.01@flies) from the fitted model at the flies'
    pulses at each held-out panel, with their intervals and readings' shares (own.csv), from part pulses' tables."""
    lock, rul, ident = _gate()
    t0 = time.time()
    ch, sh = pd.read_csv(results_dir() / 'changes.csv'), pd.read_csv(results_dir() / 'class_shares.csv')
    hold = f'{HOLDING_ARM}@{SUFFIX[FLIES]}'
    rows = []
    for k in HOLDS_KEYS:
        x = ch[(ch.setting == hold) & (ch.against == 'fitted') & (ch.statistic == f'panel/{k}')]
        y = sh[(sh.setting == hold) & (sh.kind == f'own:{k}')]
        if not len(x):
            continue
        r = x.iloc[0].to_dict()
        if len(y):
            r.update(reading_scored=y.cls_scored.iloc[0], reading_share=float(y.share_scored.iloc[0]),
                     reading_shares=y.shares.iloc[0], reading_stands=bool(y.stands.iloc[0]))
        rows.append(r)
    out = pd.DataFrame(rows)
    _write_csv(out, 'own.csv')
    provenance('own', lock, rul, ident, t0, n_rows=int(len(out)))
    return out


def part_beside(log=print) -> dict:
    """Design item 6: megamat's changes on E143's joint splits (joint_splits.csv; OPEN_POINTS joint_splits) and every
    share without aa's entry at the somata (`part_pulses` with drop_soma, suffix '_no_aa')."""
    lock, rul, ident = _gate()
    t0 = time.time()
    M = _E143()
    lock143 = M.require_lock()
    with views():
        wa, wb, js = M.joint_weights(lock143)
        sa = M.stage_errors(wa, side_of=side_of)
        sb = M.stage_errors(wb, side_of=side_of)
        ea, eb = M.rms_stages(sa), M.rms_stages(sb)
        W, nb, sp = reference_weights(lock143, None)
        rv2 = values_against(lock143, W)
    drawn = ~js['e136'].to_numpy()
    e136_row = int(np.flatnonzero(js['e136'].to_numpy())[0])
    rows = []
    for nm in setting_names():
        s = SETTING_BY_NAME[nm]
        if nm not in rv2.mega['stage']:
            continue
        spread = float(lock['spreads'][s.pulse]['measure']['stage'])
        for against, o in (('family', FAMILY_AT[s.pulse]), ('fitted', FITTED_AT[s.pulse])):
            if o == nm or o not in rv2.mega['stage']:
                continue
            split_change = float((rv2.mega['stage'][nm][sp] - rv2.mega['stage'][o][sp]).mean())
            sign = float(np.sign(split_change))
            ca = M.per_wiring(ea, sa.rows, nm, T_WIRINGS) - M.per_wiring(ea, sa.rows, o, T_WIRINGS)
            cb = M.per_wiring(eb, sb.rows, nm, T_WIRINGS) - M.per_wiring(eb, sb.rows, o, T_WIRINGS)
            both = M.beyond_bar(ca, sign, spread) & M.beyond_bar(cb, sign, spread)
            rows.append(dict(setting=nm, pulse=s.pulse, against=against, other=o, split_change=split_change,
                             sign=sign, spread=spread, share_beyond_bar_both=float(both[drawn].mean()),
                             e136_both=bool(both[e136_row]),
                             change_a_median=float(np.median(ca.mean(axis=1)[drawn])),
                             change_b_median=float(np.median(cb.mean(axis=1)[drawn]))))
    jdf = pd.DataFrame(rows)
    _write_csv(jdf, 'joint_splits.csv')
    no_aa = part_pulses((WITHOUT_ODOR,), '_no_aa', log)
    out = dict(n_joint=int(drawn.sum()), joint_rows=int(len(jdf)), no_aa=no_aa)
    provenance('beside', lock, rul, ident, t0, **out)
    return out


def part_classes(log=print) -> dict:
    """The outcomes from the parts' tables (`outcome_letters`), the near-ties, and the same without aa's entry beside:
    classes.json and results_tables.md."""
    lock, rul, ident = _gate(exact=False)
    t0 = time.time()
    exact = bool(ident.get('exact'))
    if not exact:
        out = dict(identities_exact=False, failed=ident.get('failed'),
                   outcome=dict(letter='z', beside=[], texts={'z': OUTCOMES['z']}))
        _write_json(results_dir() / 'classes.json', out)
        provenance('classes', lock, rul, ident, t0, outcome='z', beside=[])
        log('classes: outcome z (an identity fails); it stops')
        return out
    sh, ch = pd.read_csv(results_dir() / 'class_shares.csv'), pd.read_csv(results_dir() / 'changes.csv')
    oc = outcome_letters(exact, sh, ch)
    rec = sh[sh.read_as == 'of record']
    cols = ['setting', 'kind', 'cls_scored', 'share_scored', 'at_threshold', 'less_exact']
    sc = shortcut_of(ident)
    out = dict(identities_exact=exact, gate=GATE_AS_RULED, outcome=oc, share_line=SHARE_LINE,
               stands=rec[rec.stands.astype(bool)][cols].to_dict('records'),
               near_ties=rec[rec.near_tie.astype(bool)][cols].to_dict('records'),
               limits=dict(
                   not_returned_on_split=sh[sh.read_as == 'of record, not returned on the split'][
                       ['setting', 'kind', 'cls_scored', 'cls_split']].to_dict('records'),
                   less_exact=sorted(set(sh[sh.less_exact.astype(bool)].setting)),
                   bar_from_split=sh[sh.bar_from_split.astype(bool)][['setting', 'kind', 'bar_se']].to_dict('records'),
                   step0_descriptions=sh[sh.read_as == 'step 0, a description'][
                       ['setting', 'kind', 'cls_scored', 'share_scored']].to_dict('records'),
                   without_all_flies_identity=list((ident.get('shortcut') or {}).get('without_all_flies') or [])))
    p0 = results_dir() / 'class_shares_no_aa.csv'
    if p0.exists():
        out['beside_no_aa'] = dict(note='the megamat somata without aa\'s entry: no letter of record is read from it',
                                   outcome=outcome_letters(exact, pd.read_csv(p0),
                                                           pd.read_csv(results_dir() / 'changes_no_aa.csv')))
    out['concentrations'] = H.APPROX_CONC_NOTE
    _write_json(results_dir() / 'classes.json', out)
    write_tables(out, sh, ch, sc)
    provenance('classes', lock, rul, ident, t0, outcome=oc['letter'], beside=oc['beside'])
    log(f"classes: outcome {oc['letter']}, beside {oc['beside']}")
    return out


def _md(df: pd.DataFrame, digits: int = 3) -> str:
    return _E143()._md(df, digits)


def write_tables(cls: Mapping, sh: pd.DataFrame, ch: pd.DataFrame, sc: Optional[pd.DataFrame] = None) -> Path:
    """results_tables.md: the outcome; the classes of record with how each is read, the threshold, the marks and the
    bar; step 0's descriptions and the classes not of record in tables of their own; the settings the shortcut table
    marks; the megamat changes with their intervals. Every number from the parts' files."""
    o = cls['outcome']
    out = ['# E182 results tables', '',
           f"From the parts of {_now()} ({_host()}). Strength by odor in one-fly units (lower is better), megamat on T, "
           "each model read once against all the flies; a resample changes only the flies' mean view.", '',
           SHARE_LINE, '',
           f"Outcome: {o['letter']} (beside: {', '.join(o['beside']) or 'none'}).", '']
    cols = ['setting', 'kind', 'cls_scored', 'read_as', 'cls_split', 'cls_all_flies', 'share_scored', 'stands',
            'near_tie', 'at_threshold', 'less_exact', 'panels_read', 'bar_se', 'bar_from_split']
    cols = [c for c in cols if c in sh.columns]
    rec = sh[sh['read_as'].astype(str).str.startswith('of record') | (sh['read_as'] == 'fixed')]
    out += ['## The classes of record through the flies', '', _md(rec[cols]), '']
    st0 = sh[sh['read_as'] == 'step 0, a description']
    out += ["## Step 0's classes (descriptions, without the guard)", '', _md(st0[cols]) if len(st0) else 'none', '']
    nr = sh[sh['read_as'].isin(['not of record', 'not read: keeps the rise'])]
    out += ['## The classes not of record (descriptions)', '', _md(nr[cols]) if len(nr) else 'none', '']
    if sc is not None and len(sc):
        m = sc[sc.beyond_value.astype(bool) | sc.beyond_change.astype(bool)]
        out += ["## The shortcut's check: the settings it marks", '',
                _md(m[['setting', 'table', 'ours', 'theirs', 'diff', 'change_drift_family', 'change_drift_fitted',
                       'stage_largest', 'stage_largest_diff', 'all_flies_held']]) if len(m) else 'none', '']
    m = ch[ch.statistic == 'megamat'][['setting', 'against', 'split', 'all_flies', 'lo', 'hi', 'excludes_zero']]
    out += ["## Megamat's stage error: the changes with their intervals", '', _md(m), '']
    path = results_dir() / 'results_tables.md'
    path.write_text('\n'.join(out) + '\n')
    return path


# ---------------------------------------------------------------------------
# CLI

PARTS: Dict[str, Callable] = {'pulses': part_pulses, 'own': part_own, 'beside': part_beside, 'classes': part_classes}


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'read', 'identities', 'rulings', *PARTS, 'all'))
    ap.add_argument('--record', type=Path, help="--part rulings: the planner's rulings record (JSON)")
    ap.add_argument('--settings', nargs='+', help='--part read: only these settings')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        make_lock()
    elif a.part == 'read':
        print(part_read(a.settings).to_string(), flush=True)
    elif a.part == 'identities':
        rec = part_identities()
        print(json.dumps({k: rec[k] for k in ('complete', 'exact', 'failed', 'by_identity')}, indent=1, default=str))
    elif a.part == 'rulings':
        if a.record is None:
            ap.error('--part rulings needs --record')
        make_rulings_record(a.record)
    else:
        for p in (tuple(PARTS) if a.part == 'all' else (a.part,)):
            print(json.dumps(PARTS[p](), indent=1, default=str)[:4000], flush=True)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E201, the falls at the flies' pulses through the flies' sampling: every setting read there since the first such read
(E181's ten arms at both pulses and E198's accommodation at the additive term 3141), on E143's resamples of megamat's
flies and of each held-out panel's own flies, at megamat's bar of record and at its reading at 3 s
(experiment_priorities.md, E201; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31; the
planner's text in notes/E200_to_E202_entries_planner.md; moved in by hal 2026-12-21 19:50 under the idle-host rule;
claimed by atlas 2026-12-21 19:52; code by atlas's Opus code subagent).

No simulation, no fit and no search: the recordings and the saved runs only, and no class of record changes. E182's
reader and rulings are reused unchanged (`experiments.E182_pulse_classes_fly_sampling`, here `X`): each saved run is read
once against all the flies (E143's `read_runs`), every class is recomputed from a record built alike (E182's
`build_record`, E143's `reclass`), and E143's 1000 resamples change only the reference (OPEN_POINTS resamples).

Definitions (the entry's; fixed in experiments/E201_lock.json before any share is read; OPEN_POINTS say where the code
chose a reading the entry does not give):
- the settings (OWN): E181's ten arms at the flies' pulses and the five of its step 3 at 0.5 s, E198's accommodation at
  3141 among the ten (its held-out panels E198's reads, its class E198's score); the references (REFERENCE_NAMES): E182's
  settings of the family and the fitted model at each pulse, and the arms' own bases (E177's fitted model with
  depletion at 0.01, E178's and E174's cell at 3141) for the changes beside;
- the bars (BARS): at the flies' pulses 0.030 (of record for these classes), 0.063 (megamat's bar of record) and 0.0742
  (its reading at 3 s, E198's score); at 0.5 s 0.020 (of record there) and 0.063;
- "stands firmly": a class as scored returns on CLASS_SHARE (0.8) or more of the resamples; under that it is a near-tie.

Design (CLI `--part`):
- lock (no statistic): experiments/E201_lock.json and results/.../lock.json, the same bytes; commit the copy first;
- read: each setting's T runs read once into outputs/E201_pulse_falls_fly_sampling/views/, checked against the lock;
- step0 (the identity; its stop rule): E182's three shares of record (0.513, 0.463, 0.535) returned within STEP0_TOL
  through this code's views; (z) and a stop otherwise. Beside, the read path: megamat's values against all the flies
  from E181's and E198's score tables within EXACT_TOL (an error of the path, not (z), stops the parts);
- a: megamat's falls from the family, the fitted model and the own base, with their intervals and their shares beyond
  each bar (falls.csv); E143's joint splits beside (falls_joint.csv);
- b: each held-out panel's cost on resamples of its own flies, on strength and every view (panel_costs.csv);
- c: each class's share at each bar (class_shares.csv), the twins at both pulses (twins.csv), the records
  (records.json);
- score: the letters (classes.json): the first of (z), (a), (b) that applies, (c) and (d) beside;
- writeup: the note's tables (writeup.json, results_tables.md).

Holds (CLAUDE.md, the entry): no simulation, no model run, no olfsysm change; nothing fitted, searched or chosen; no
class of record changes; only Pratyush's hemibrain (the family's wirings); Remy's processed data without the bouton fly
2022-10-21 fly02 (E134's lock); only Yang's processed products; the mixtures read, not fitted.

Concentrations: megamat at 10^-3. Every share that reads the APL16 somata involves paa, euc and -aPine, whose model input
is the ORN data within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Usage (from the repository root, with -m; a few threads, under nice):
    ./venv/bin/python -u -m experiments.E201_pulse_falls_fly_sampling --part lock     # then commit the copy
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 nice -n 10 ./venv/bin/python -u -m experiments.E201_pulse_falls_fly_sampling \\
        --part read|step0|a|b|c|score|writeup|all
"""
from __future__ import annotations

import argparse
import contextlib
import json
import os
import time
from pathlib import Path
from typing import Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from experiments import E182_pulse_classes_fly_sampling as X

EXPERIMENT = 'E201_pulse_falls_fly_sampling'
SCRIPT = 'experiments/E201_pulse_falls_fly_sampling.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E201_lock.json'
CANONICAL_NAME = "the falls at the flies' pulses through the flies' sampling"
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31'
PLAN_NOTE = 'notes/E200_to_E202_entries_planner.md'
ENTRY = ("experiment_priorities.md item E201 (" + PLAN_NOTE + "; planned by " + PLANNER + "; moved in by hal "
         "2026-12-21 19:50 as fourth, under the idle-host rule; claimed by atlas 2026-12-21 19:52)")
# test hooks: {'results': ..., 'local': ...} replace the folders
DIRS: Dict[str, Path] = {}

E143 = 'E143_megamat_fly_sampling'
E181 = 'E181_bound_and_depletion_terms'
E182 = 'E182_pulse_classes_fly_sampling'
E198 = 'E198_pulse_bar_panels'

FLIES, HALF = X.FLIES, X.HALF
PULSES = X.PULSES
SUFFIX = X.SUFFIX
T_WIRINGS = X.T_WIRINGS
LOSS_STAGES = X.LOSS_STAGES
INPUTS = X.INPUTS
MA = ('megamat', 'apl16')
MEGAMAT_ONLY = ('megamat',)
HOLDS_KEYS = X.HOLDS_KEYS
BESIDE_KEYS = X.BESIDE_KEYS
PANEL_KEYS = X.PANEL_KEYS
PANEL_INPUT = {k: k.split('/')[0] for k in PANEL_KEYS}

# E143's and E182's: the resamples, the interval, the share, the threshold's marks, the standard errors
N_BOOT, BOOT_SEED = X.N_BOOT, X.BOOT_SEED
CI = X.CI
CLASS_SHARE = X.CLASS_SHARE          # "stands firmly": the class as scored on 80 % or more of the resamples
AT_THRESHOLD = X.AT_THRESHOLD        # a share within 0.025 of 0.8 is written 'at the threshold'
IMPROVE_SE = X.IMPROVE_SE
CHECK_TOL = X.CHECK_TOL              # 'less exact through the shortcut' (E182's rulings, shares (4))
EXACT_TOL = X.EXACT_TOL              # the read path against all the flies (E182's rulings, identity_values (1))
HOLD_FAILS = X.HOLD_FAILS
NOT_READ = X.NOT_READ
# step 0: E182's three shares of record and the tolerance (E182's SHARE_TOL, its identity 3's)
STEP0_TOL = X.SHARE_TOL
STEP0_TARGETS: Tuple[dict, ...] = (
    dict(id='holds_flies', setting='fitted-dep0.01@flies', reference='family@flies', what='e139', cls='holds',
         quoted=0.513, source=f'{E182} class_shares.csv (fitted-dep0.01@flies, e139, share of holds)'),
    dict(id='cmix_worse', setting='fitted-dep0.01@flies', reference='family@flies', what='panel/mixtures/cmix/on',
         cls='worse beyond the spread', quoted=0.463,
         source=(f"{E182}'s note, 'What the hold turns on' (the control mixtures worse than the family's beyond their "
                 "spread of record; E143's reclass comparison of the record)")),
    dict(id='holds_half', setting='fitted@0.5s', reference='family@0.5s', what='e139', cls='holds', quoted=0.535,
         source=f'{E182} class_shares.csv (fitted@0.5s, e139, share of holds; E143\'s)'),
)

# the bars: at the flies' pulses 0.030 (of record for these classes; E181's BARS), 0.063 (megamat's bar of record,
# Tom 2026-12-20 10:40) and 0.0742 (its reading at 3 s, E198's score.json bars 'at 3 s'); at 0.5 s 0.020 (E181's
# BARS['half']) and 0.063
BAR_AT_3S = 0.07418040891615504
BARS: Dict[str, Tuple[float, ...]] = {FLIES: (0.030, 0.063, BAR_AT_3S), HALF: (0.020, 0.063)}
BAR_OF_RECORD: Dict[str, float] = {FLIES: 0.030, HALF: 0.020}
BAR_LABEL: Dict[float, str] = {0.030: '0.030', 0.063: '0.063', BAR_AT_3S: '0.074', 0.020: '0.020'}
BAR_WORDS: Dict[float, str] = {0.030: 'of record for these classes (0.030)', 0.063: "megamat's bar of record (0.063)",
                               BAR_AT_3S: 'its reading at 3 s (0.0742, E198)', 0.020: 'of record at 0.5 s (0.020)'}
# E181's apply_bar: the classes that need megamat to improve
NEEDS_IMPROVE: Tuple[str, ...] = ('holds', 'megamat only', 'improves (held-out panels not all read)',
                                  "one stage at another's cost", "strength at another view's cost")


def kind_name(what: str, bar: float) -> str:
    """'e139@0.030', 'adds@0.074', ..."""
    return f'{what}@{BAR_LABEL[bar]}'


# ---------------------------------------------------------------------------
# the settings

def _fl(arm: str, base: str, inputs: Tuple[str, ...], group: str, loader: str = 'e181',
        source: str = 'E181') -> X.Setting:
    return X.Setting(f'{arm}@flies', FLIES, source, arm, loader, f'{base}@flies', inputs, group)


def _hf(arm: str, base: str, inputs: Tuple[str, ...], group: str) -> X.Setting:
    return X.Setting(f'{arm}@0.5s', HALF, 'E181', f'{arm}-p05', 'e181', f'{base}@0.5s', inputs, group)


CELL = 'BK-a3141-g1'
OWN: Tuple[X.Setting, ...] = (
    # E181's step 1 (megamat and the APL16 input on T) and step 2 (validation2 and the mixtures, read on T among eight)
    _fl('fitted-dep0.01-r0.2', 'fitted', MA, "E181's arms at the fitted model"),
    _fl('fitted-dep0.02', 'fitted', INPUTS, "E181's arms at the fitted model"),
    _fl('fitted-ceil3', 'fitted', MA, "E181's arms at the fitted model"),
    _fl('fitted-a500t', 'fitted', MA, "E181's arms at the fitted model"),
    _fl('fitted-dep0.01-ceil3', 'fitted-dep0.01', INPUTS, "E181's arms at the fitted model"),
    _fl('fitted-dep0.01-a500t', 'fitted-dep0.01', INPUTS, "E181's arms at the fitted model"),
    _fl(f'{CELL}-dep0.01', CELL, INPUTS, "E181's arms at 3141"),
    _fl(f'{CELL}-dep0.03', CELL, INPUTS, "E181's arms at 3141"),
    _fl(f'{CELL}-ceil3', CELL, MA, "E181's arms at 3141"),
    # megamat and the APL16 input E181's step 1, validation2 and the mixtures E198's part P; its class E198's
    _fl(f'{CELL}-a500t', CELL, INPUTS, "E181's arms at 3141 (held-out panels E198's part P)", loader='e181+e198',
        source='E198'),
    # E181's step 3 (megamat at 0.5 s) and step 3p (the held-out panels at 0.5 s, one arm)
    _hf(f'{CELL}-dep0.03', CELL, MEGAMAT_ONLY, "E181's step 3"),
    _hf(f'{CELL}-dep0.01', CELL, MEGAMAT_ONLY, "E181's step 3"),
    _hf('fitted-dep0.01-a500t', 'fitted-dep0.01', MEGAMAT_ONLY, "E181's step 3"),
    _hf('fitted-dep0.01-ceil3', 'fitted-dep0.01', INPUTS, "E181's step 3 and 3p"),
    _hf('fitted-dep0.02', 'fitted', MEGAMAT_ONLY, "E181's step 3"),
)
# E182's settings read as references (its loader, unchanged): the family and the fitted model at each pulse, and the
# arms' own bases
REFERENCE_NAMES: Tuple[str, ...] = ('family@flies', 'fitted@flies', 'fitted-dep0.01@flies', f'{CELL}@flies',
                                    'family@0.5s', 'fitted@0.5s', 'fitted-dep0.01@0.5s', f'{CELL}@0.5s')
SETTINGS: Tuple[X.Setting, ...] = OWN + tuple(X.SETTING_BY_NAME[n] for n in REFERENCE_NAMES)
SETTING_BY_NAME: Dict[str, X.Setting] = {s.name: s for s in SETTINGS}
OWN_NAMES: Tuple[str, ...] = tuple(s.name for s in OWN)
FAMILY_AT, FITTED_AT = X.FAMILY_AT, X.FITTED_AT
# the three "megamat only" at 3141 that outcomes (a) and (b) read; the setting that holds under both pulses ((c)); the
# depletion at 0.03 ((d))
MEGAMAT_ONLY_3141: Tuple[str, ...] = (f'{CELL}-dep0.01@flies', f'{CELL}-dep0.03@flies', f'{CELL}-a500t@flies')
BOTH_PULSES_ARM = 'fitted-dep0.01-ceil3'
DEPLETION_003 = f'{CELL}-dep0.03@flies'
# E181's failed hold of record (an S wiring; the class kept fixed: OPEN_POINTS failed_hold)
FAILED_HOLDS: Dict[str, List[str]] = {'fitted-dep0.01-a500t@0.5s': ['megamat/P2']}


def setting_names(pulse: Optional[str] = None, own: bool = False) -> List[str]:
    """The settings' names (of one pulse; only OWN with `own`), in SETTINGS' order."""
    src = OWN if own else SETTINGS
    return [s.name for s in src if pulse is None or s.pulse == pulse]


def arm_of(name: str) -> str:
    return X.arm_of(name)


def twin_of(name: str) -> Optional[str]:
    """The other pulse's reading of an own setting ('X@0.5s' for 'X@flies' and back), where both were read."""
    s = SETTING_BY_NAME[name]
    other = f'{arm_of(name)}@{SUFFIX[HALF if s.pulse == FLIES else FLIES]}'
    return other if other in OWN_NAMES and name in OWN_NAMES else None


def kinds_of(name: str) -> List[str]:
    """The class kinds of an own setting: E139's against the family and "adds to the fitted model", at each bar of
    its pulse."""
    if name not in OWN_NAMES:
        return []
    p = SETTING_BY_NAME[name].pulse
    return [kind_name('e139', b) for b in BARS[p]] + [kind_name('adds', b) for b in BARS[p]]


def panels_read(name: str) -> int:
    """The number of E136's held-out panels (HOLDS_KEYS) a setting was read on."""
    ins = set(SETTING_BY_NAME[name].inputs)
    return sum(k.split('/')[0] in ins for k in HOLDS_KEYS)


# ---------------------------------------------------------------------------
# the open points, the outcomes and the holds

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='resamples',
         point="how each resample is drawn: which half is redrawn, and whether a fly can fall in both halves (E197's "
               "rulings, 2.2)",
         chosen=("E143's rule, as E182 read it: a resample redraws, with replacement and as many as there are, all the "
                 "flies of each megamat stage and of each held-out panel (E143's `resamples`: numpy default_rng(0), "
                 "1000; megamat's four stages in LOSS_STAGES order, then the held-out panels in HOLDS_PANELS + "
                 "BESIDE_PANELS order), and that draw is the one reference that the setting and its comparison (the "
                 "family, the fitted model, the own base) are both read against; the model is read once and never "
                 "redrawn. No half is drawn, so no half is redrawn within itself and no fly can fall in two halves of "
                 "a resample. E136's held-out half (the split of record) enters a share only through the record's "
                 "standard error and the spreads of record (E182's rulings, class_record); the panels' split of "
                 "record is all their flies, as scored"),
         why=("the entry: 'E143's 1000 of megamat's flies, by E182's rulings, and each held-out panel's own flies drawn "
              "the same way'; step 0 returns E182's shares only on E182's draw; E197's rulings rejected a two-fly half "
              "redrawn within itself and draws that put one fly in both halves, neither of which this draw makes")),
    dict(id='near_ties',
         point="whether a class needs both directions (the halves exchanged; E197's rulings, 2.1)",
         chosen=("no: a resample has one reference and no halves, so there is no exchanged direction to read; a class "
                 "stands firmly on its share of the 1000 resamples alone (0.8 or more), and is a near-tie under it. "
                 "E143's joint splits (its lock's 200 drawn and E136's own), which read both halves, go beside for "
                 "megamat's falls (falls_joint.csv: the share of joint splits on which the fall is beyond each bar "
                 "against both halves), a description in no letter, as E182's item 6"),
         why="E182's rulings, shares and joint_splits; the letters of E182 were read on its resamples alone"),
    dict(id='panels',
         point="each panel's cost read like for like (E197's rulings, 2.3 and 2.4)",
         chosen=("a panel's cost is the setting's error against a resample of that panel's own flies less the "
                 "family's (or the fitted model's, or the own base's) against the same resample, on the same odors; "
                 "its spread is the family's over its eight wirings at the same pulse (E181's spreads of record). "
                 "Validation2 is E136's held-out panel (its six flies, 2023-10-19/1 to 2023-12-19/2, on the odors they "
                 "share with the model), as every class of record read it; validation2's sets i and j (E197's part C) "
                 "are not read. The kiwi mixtures go beside, in no class"),
         why="E197's rulings 2.3 (like for like) and 2.4 (sets i and j on other odors); E136's HOLDS_PANELS"),
    dict(id='settings',
         point="'E181's ten arms at both pulses and E198's accommodation at 3141'",
         chosen=("15 settings: E181's ten arms at the flies' pulses (step 1's megamat and APL16 reads on T; step 2's "
                 "validation2 and mixtures reads on T for its five arms), the accommodation at 3141 among them with "
                 "its held-out panels E198's part P reads on T and its class E198's score; at 0.5 s E181's step 3's "
                 "five arms (megamat on T) and step 3p's panels for the one arm read there. References: E182's "
                 "settings of the family and the fitted model at each pulse; the own bases (E177's fitted model with "
                 "depletion at 0.01, E178's and E174's cell at 3141) for the changes beside"),
         why="the reads of record: E181 read ten arms at the flies' pulses and five at 0.5 s; E198 read the "
             "accommodation's panels; the entry names the family and the fitted model as references"),
    dict(id='classes',
         point="which classes are read",
         chosen=("E139's class against the family at the same pulse and \"adds to the fitted model\", each at every bar "
                 "of its pulse. E181's \"free\", \"bounds the late firing\" and \"takes back the somata's cost\" and the "
                 "own changes are not read (against the own base, or the model alone); the changes from the own base "
                 "are given beside (falls.csv, panel_costs.csv)"),
         why="the entry: 'with the family and the fitted model as references'; its outcomes read E139's class and "
             "the fall beyond a bar"),
    dict(id='bars',
         point="the bars at each pulse",
         chosen=("at the flies' pulses 0.030 (of record for these classes), 0.063 (megamat's bar of record) and "
                 "0.0742 (its reading at 3 s, E198's score.json, 0.07418...); at 0.5 s 0.020 (of record for E181's "
                 "classes there) and 0.063; 0.0742 is a reading at 3 s and is not applied at 0.5 s. A class at a bar "
                 "is E181's apply_bar of E139's class (a class that needs megamat to improve, with megamat not under "
                 "the family by more than the bar, is 'does not improve'), and \"adds\" at a bar is megamat under the "
                 "fitted model by more than two standard errors of the record and by more than the bar"),
         why="the entry's bars; E198 read its classes at 0.063 and 0.0742 by E181's apply_bar"),
    dict(id='classes_at_bars',
         point="the class as scored at 0.063 and 0.0742",
         chosen=("for E181's arms, E181's record with the bar applied (E181's apply_bar of the record's class without "
                 "the bar, its megamat change; \"adds\" from its record's change and standard error), as E198 read "
                 "its arm's; for the accommodation at 3141, E198's score_classes.csv at each bar. Written 'of record "
                 "at the bar'; no class of record changes"),
         why="E198's reading of the bars beside its class of record"),
    dict(id='adds_half',
         point="\"adds\" at 0.5 s",
         chosen=("E181 scored no \"adds\" at 0.5 s: it is counted on the split of record by this code, 'not of "
                 "record', a description in no letter"),
         why="E182's rulings, classes_of_record ('a kind no score gives a setting ... not of record')"),
    dict(id='failed_hold',
         point="the depletion at 0.01 with accommodation at 0.5 s: E181's hold failed on P2, an S wiring",
         chosen=("its class of record, 'no class: a hold fails', is kept fixed on every resample and written 'fixed', "
                 "as E181 scored it; T does not hold P2"),
         why="E182's rulings, failed_holds (a failed hold of record is fixed)"),
    dict(id='step0',
         point="the identity: E182's three shares of record and their tolerance",
         chosen=("0.513: the fitted model with depletion at 0.01 at the flies' pulses, E139's 'holds' (E182's "
                 "class_shares.csv); 0.463: the same against the family at the control mixtures, worse beyond their "
                 "spread of record (E143's reclass comparison of the record; quoted in E182's note, 'What the hold "
                 "turns on', which no table of E182's holds); 0.535: the fitted model at 0.5 s, E139's 'holds' "
                 "(E182's class_shares.csv). Each through this code's views and E182's records (E182's lock's spreads, "
                 "flags and failed holds), within STEP0_TOL (0.005, E182's SHARE_TOL) of the quoted share and of E182's "
                 "file's where one holds it"),
         why="the entry's step 0; E182's identity 3 tolerance"),
    dict(id='path',
         point="the read path for E181's and E198's runs",
         chosen=("beside step 0: megamat's stage error and each stage against all the flies return from E181's and "
                 "E198's score tables within EXACT_TOL (1e-9; E182's rulings, identity_values (1)) for every own "
                 "setting and reference those tables hold; a difference stops parts a to c as an error of the path, "
                 "not (z). The held-out half's values by this code beside the scores' (the shortcut's check)"),
         why="E182's rulings; E181's rulings (an error of the path is not (z))"),
    dict(id='letters_returned',
         point="a class the letters read that does not return on the split of record",
         chosen=("it is written 'not read through the flies' (E182's rulings, shares (1)) with both classes; for (a) "
                 "it does not stand firmly, so it gives (b): the statement holds as scored only"),
         why="E182's rulings; (a) asks that each stands"),
    dict(id='outcome_d',
         point="'the depletion at 0.03 falls beyond 0.074 firmly'",
         chosen=("\"adds to the fitted model\" at 0.0742 (megamat under the fitted model by more than two standard "
                 "errors and by more than 0.0742) on 0.8 or more of the resamples, for the cell at 3141 with the "
                 "depletion at 0.03 at the flies' pulses"),
         why="the entry's bars for 'adds to the fitted model'; its table's 'change from the fitted model'"),
    dict(id='outcome_c',
         point="'the setting that holds under both pulses holds firmly at both'",
         chosen=("the fitted model with depletion at 0.01 and the firing ceiling (E181's (h)): E139's 'holds' at the "
                 "bar of record on 0.8 or more of the resamples at the flies' pulses (0.030) and at 0.5 s (0.020)"),
         why="E181's (h): the first setting read that holds under both readings"),
    dict(id='at_threshold',
         point="a share near 0.8",
         chosen="a share within 0.025 of 0.8 is written 'at the threshold', whichever side (E182's rulings, shares (2))",
         why="two Monte-Carlo standard errors of a share of 0.8 over 1000 resamples"),
    dict(id='less_exact',
         point="settings whose changes drift through the shortcut",
         chosen=("a setting whose megamat change from the family or the fitted model on the held-out half differs "
                 "between this code and its score by more than 0.02 is marked 'less exact through the shortcut' on its "
                 "classes (E182's rulings, shares (4))"),
         why="E182's rulings"),
    dict(id='without_aa',
         point="the somata without aa's entry",
         chosen="not read: the entry does not ask it, and aa's place in strength by odor is Tom's and Yang's",
         why="the entry"),
)
OUTCOMES: Dict[str, str] = {
    'z': 'The identity fails (1 in 20). It stops.',
    'a': ("All three \"megamat only\" at 3141 stand firmly (2 in 5). E198's statement stands through the flies' "
          "sampling, and megamat's fit at the flies' pulses (E202) ends at its step 0."),
    'b': ("At least one is a near-tie (3 in 5), most likely the depletion at 0.03. The statement holds as scored "
          "only; that goes beside the pulse decision, and E202's fit is made."),
    'c': ("The setting that holds under both pulses holds firmly at both (1 in 8). It goes to Tom and Yang beside the "
          "pulse decision, as shares."),
    'd': ("The depletion at 0.03 falls beyond 0.074 firmly (1 in 4). It goes to Tom and Yang beside the pulse "
          "decision, as shares."),
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b')
BESIDE_OUTCOMES: Tuple[str, ...] = ('c', 'd')
HOLDS: Tuple[str, ...] = (
    'no simulation, no model run, no olfsysm change; nothing fitted, searched or chosen; no class of record changes; '
    'no bar and no base changes',
    'no held-out panel enters a fit; the mixtures are read, not fitted',
    "Remy's processed data only, without the bouton fly 2022-10-21 fly02 (E134's lock); only Yang's processed products; "
    "only Pratyush's hemibrain (the family's eight wirings); no connectome table",
)


def open_point(pid: str) -> str:
    """An open point's chosen reading."""
    for p in OPEN_POINTS:
        if p['id'] == pid:
            return p['chosen']
    raise KeyError(pid)


STOP_RULE = "step 0: if E182's three shares do not return within STEP0_TOL, outcome (z), and it stops"
CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E182_pulse_classes_fly_sampling.py', 'experiments/E143_megamat_fly_sampling.py',
    'experiments/E134_population_baseline.py', 'experiments/E136_stage_population_fit.py',
    'experiments/E175_flies_pulse_stages.py', 'experiments/E181_bound_and_depletion_terms.py',
    'kcq/stage_readings.py', 'kcq/population_fit.py', 'data_prep/stage_population_data.py')


# ---------------------------------------------------------------------------
# paths and small helpers

def _P():
    from experiments import E175_flies_pulse_stages as P
    return P


def _M():
    from experiments import E143_megamat_fly_sampling as M
    return M


def _E181():
    from experiments import E181_bound_and_depletion_terms as E
    return E


def results_dir() -> Path:
    """<shared>/results/E201_pulse_falls_fly_sampling/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E201_pulse_falls_fly_sampling/[<part>/] (created)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def views_dir() -> Path:
    return local_dir('views')


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def _res(experiment: str, *parts: str) -> Path:
    return H.shared_dir() / 'results' / experiment / Path(*parts)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{X._host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def e198_read_dirs() -> List[Path]:
    """E198's read folders (its `read_dirs`: outputs/.../read/, then the archive's read/), without creating either."""
    return [H.HERE / 'outputs' / E198 / 'read', H.shared_dir() / 'data' / 'model_outputs' / E198 / 'read']


# ---------------------------------------------------------------------------
# loading a setting's saved runs

def own_dirs(s: X.Setting, inp: str) -> List[Path]:
    """Where an own setting's run on an input is saved: E181's read folders, but E198's for the accommodation at 3141's
    validation2 and mixtures (E198's part P)."""
    if s.loader == 'e181+e198' and inp in ('validation2', 'mixtures'):
        return e198_read_dirs()
    return _E181().read_dirs()


def load_setting_run(s: X.Setting, inp: str, wiring: str, F=None):
    """A setting's saved run on one input and wiring (None if absent): an own setting's read of E175's runner as saved
    (`E175.load_read_run` without the other windows' files, E182's reading); a reference by E182's loader."""
    if s.loader in ('e181', 'e181+e198'):
        P = _P()
        return P.load_read_run(P.read_tag(P.ReadPt(s.arm, inp, wiring)), dirs=own_dirs(s, inp), windows=False)
    return X.load_setting_run(s, inp, wiring, F)


def read_list(settings: Optional[Sequence[str]] = None, log=print) -> Dict[str, Dict[str, Dict[str, dict]]]:
    """Per setting, input and T wiring, its run's entry (E182's `run_entry`), or {'missing': True}."""
    out: Dict[str, Dict[str, Dict[str, dict]]] = {}
    with X.e136() as F:
        for s in SETTINGS:
            if settings is not None and s.name not in settings:
                continue
            t0 = time.time()
            for inp in s.inputs:
                for w in T_WIRINGS:
                    r = load_setting_run(s, inp, w, F)
                    out.setdefault(s.name, {}).setdefault(inp, {})[w] = (dict(missing=True) if r is None
                                                                        else X.run_entry(r))
                    del r
            log(f'read list: {s.name} ({time.time() - t0:.0f} s)')
    return out


# ---------------------------------------------------------------------------
# the scores of record: classes, spreads, flags

def score_files() -> Dict[str, Path]:
    """The score files of record this experiment reads (the lock records their sha256)."""
    out = {}
    for f in ('classes.json', 'score_megamat.csv', 'score_panels.csv', 'score_apl16.csv', 'rulings.json', 'lock.json'):
        out[f'{E181}_{f}'] = _res(E181, f)
    for f in ('score.json', 'score_classes.csv', 'score_megamat.csv', 'score_panels.csv', 'score_apl16.csv',
              'lock.json'):
        out[f'{E198}_{f}'] = _res(E198, f)
    for f in ('lock.json', 'rulings.json', 'class_shares.csv', 'classes.json'):
        out[f'{E182}_{f}'] = _res(E182, f)
    out[f'{E182}_note'] = H.shared_dir() / f'{E182}.md'
    out[f'{E143}_lock.json'] = _res(E143, 'lock.json')
    return out


def lock_inputs() -> Dict[str, Path]:
    """Every input file the lock records with its sha256 (the runs apart: `read_list`)."""
    f = dict(score_files())
    for c in ('E134_lock.json', 'E143_lock.json', 'E181_lock.json', 'E181_rulings.json', 'E182_lock.json',
              'E182_rulings.json', 'E198_lock.json'):
        f[f'committed_{c}'] = H.HERE / 'experiments' / c
    from data_prep import stage_population_data as D
    for st in LOSS_STAGES:
        f[f'population_{st}'] = D.pop_path((st, X.PANEL, 'wild_type'))
    f['note'] = H.shared_dir() / PLAN_NOTE
    return f


def spreads_of_record() -> Dict[str, Dict[str, Dict[str, float]]]:
    """Per pulse the spreads of record of E181's classes ('measure': its classes.json 'spreads'; 'guard': its
    'g_spreads'): at the flies' pulses E175's family's eight wirings, at 0.5 s E139's (E182's, the same)."""
    c = _read_json(_res(E181, 'classes.json'))
    return {p: dict(measure={k: float(v) for k, v in c['spreads'][p].items()},
                    guard={k: float(v) for k, v in c['g_spreads'][p].items()}) for p in PULSES}


def spreads_diff_from_e182(sp: Mapping, e182: Mapping) -> float:
    """The largest difference between two spreads records on the keys both hold."""
    d = 0.0
    for p in PULSES:
        for g in ('measure', 'guard'):
            a, b = sp[p][g], e182[p][g]
            for k in set(a) & set(b):
                d = max(d, abs(float(a[k]) - float(b[k])))
    return d


def realism_flags_of_record() -> Dict[str, Dict[str, str]]:
    """Per own setting read on the APL16 input, per T wiring its realism flag ('' inside every band) from E181's or
    E198's score_apl16.csv; the references' from E182's lock."""
    out: Dict[str, Dict[str, str]] = {}
    t181 = pd.read_csv(_res(E181, 'score_apl16.csv'))
    t198 = pd.read_csv(_res(E198, 'score_apl16.csv'))
    for s in OWN:
        if 'apl16' not in s.inputs:
            continue
        for t, nm in ((t181, f'E181:{s.arm}@record'), (t198, f'E198:{s.arm}@record')):
            x = t[(t['arm'].astype(str) == nm) & t['wiring'].astype(str).isin(T_WIRINGS)]
            if len(x):
                out[s.name] = {str(r.wiring): (r.realism_flag if isinstance(r.realism_flag, str) else '')
                               for r in x.itertuples()}
                break
    e182 = _read_json(X.LOCK_COPY).get('realism_flags') or {}
    for n in REFERENCE_NAMES:
        if n in e182:
            out[n] = dict(e182[n])
    return out


def bar_class(cls: str, change: Optional[float], bar: float) -> str:
    """E181's `apply_bar` on one class: a class that needs megamat to improve becomes 'does not improve' unless
    megamat's change from the family is under -`bar`."""
    under = change is not None and np.isfinite(float(change)) and float(change) < -float(bar)
    return 'does not improve' if cls in NEEDS_IMPROVE and not under else cls


def adds_class(improves: bool, change: Optional[float], bar: float) -> str:
    """"Adds to the fitted model" at a bar from a record: under it by more than two standard errors ('improves') and
    by more than `bar`."""
    ok = bool(improves) and change is not None and np.isfinite(float(change)) and float(change) < -float(bar)
    return 'adds' if ok else 'does not add'


def records_of_e181(classes: Mapping) -> Dict[Tuple[str, str], dict]:
    """The classes of record of E181's arms from its classes.json (pure): per (setting, kind) at each bar of the pulse.
    E139's at the bar of record is E181's class; at the other bars E181's `apply_bar` of its class without the bar; a
    class with no E139's record ('no class: a hold fails') is fixed at every bar; "adds" from E181's 'adds' record at
    the flies' pulses (none at 0.5 s)."""
    out: Dict[Tuple[str, str], dict] = {}
    for p in PULSES:
        g = (classes.get('classes') or {}).get(p) or {}
        for s in OWN:
            if s.pulse != p or s.source != 'E181':
                continue
            rec = g.get(s.arm)
            if rec is None:
                continue
            e = rec.get('e139') or {}
            if e.get('status') != 'read':
                for b in BARS[p]:
                    out[(s.name, kind_name('e139', b))] = dict(
                        cls=HOLD_FAILS if rec.get('status') == HOLD_FAILS else str(rec.get('status')),
                        source=f'{E181} classes.json ({rec.get("status")})', at_bar='fixed')
            else:
                raw = e.get('cls_without_bar', e.get('cls'))
                change = (e.get('megamat') or {}).get('change')
                for b in BARS[p]:
                    if b == BAR_OF_RECORD[p]:
                        out[(s.name, kind_name('e139', b))] = dict(cls=str(e['cls']), source=f'{E181} classes.json e139',
                                                                   at_bar='of record')
                    else:
                        out[(s.name, kind_name('e139', b))] = dict(
                            cls=bar_class(str(raw), change, b), source=f"{E181} classes.json e139, its apply_bar at {b:g}",
                            at_bar='of record at the bar')
            ad = rec.get('adds') or {}
            if ad.get('status') == 'read':
                for b in BARS[p]:
                    if b == BAR_OF_RECORD[p]:
                        out[(s.name, kind_name('adds', b))] = dict(
                            cls='adds' if ad.get('adds') else 'does not add', source=f'{E181} classes.json adds',
                            at_bar='of record')
                    else:
                        out[(s.name, kind_name('adds', b))] = dict(
                            cls=adds_class(ad.get('improves'), ad.get('change'), b),
                            source=f'{E181} classes.json adds, at the bar {b:g}', at_bar='of record at the bar')
    return out


def records_of_e198(score_classes: pd.DataFrame) -> Dict[Tuple[str, str], dict]:
    """The accommodation at 3141's classes of record from E198's score_classes.csv (pure): E139's and "adds" at each
    of the three bars."""
    out: Dict[Tuple[str, str], dict] = {}
    name = f'{CELL}-a500t@flies'
    for r in score_classes.itertuples():
        b = min(BARS[FLIES], key=lambda x: abs(x - float(r.bar_value)))
        if abs(b - float(r.bar_value)) > 1e-4:
            continue
        lab = 'of record' if b == BAR_OF_RECORD[FLIES] else 'of record at the bar'
        out[(name, kind_name('e139', b))] = dict(cls=str(r.cls), source=f'{E198} score_classes.csv ({r.bar})',
                                                 at_bar=lab)
        out[(name, kind_name('adds', b))] = dict(cls='adds' if bool(r.adds) else 'does not add',
                                                 source=f'{E198} score_classes.csv ({r.bar})', at_bar=lab)
    return out


def classes_of_record() -> Dict[Tuple[str, str], dict]:
    """The classes of record of the own settings (OPEN_POINTS classes_at_bars): E181's (`records_of_e181`) and the
    accommodation at 3141's E198's (`records_of_e198`)."""
    out = records_of_e181(_read_json(_res(E181, 'classes.json')))
    out.update(records_of_e198(pd.read_csv(_res(E198, 'score_classes.csv'))))
    return out


def check_bar_of_record(classes: Mapping) -> List[str]:
    """E181's classes at the bar of record against its `apply_bar` of the class without the bar (they must agree;
    pure). Returns the settings that differ."""
    bad = []
    for p in PULSES:
        for s in OWN:
            if s.pulse != p or s.source != 'E181':
                continue
            e = (((classes.get('classes') or {}).get(p) or {}).get(s.arm) or {}).get('e139') or {}
            if e.get('status') == 'read' and bar_class(str(e.get('cls_without_bar', e['cls'])),
                                                       (e.get('megamat') or {}).get('change'),
                                                       BAR_OF_RECORD[p]) != str(e['cls']):
                bad.append(s.name)
    return bad


def distinct_resamples(draws: Mapping[str, np.ndarray]) -> Dict[str, int]:
    """Per key the number of distinct resamples (multisets of flies) among the draws."""
    return {k: int(len({tuple(sorted(r)) for r in np.asarray(d)})) for k, d in draws.items()}


# ---------------------------------------------------------------------------
# the lock

def lock_contents(log=print) -> dict:
    """The lock: definitions, settings, bars, resamples, classes of record, step 0's targets, outcomes, open points,
    holds, the read list with every run's files and their sha256, every other input's sha256 and the code files'. No
    share is read."""
    M = _M()
    lk143 = M.require_lock()
    if (M.N_BOOT, M.BOOT_SEED, tuple(M.CI), M.CLASS_SHARE) != (N_BOOT, BOOT_SEED, CI, CLASS_SHARE):
        raise RuntimeError("E143's resamples, interval or share differ from E201's")
    lk182 = json.loads(X.LOCK_COPY.read_text())
    if (lk182.get('e143') or {}).get('lock_sha256') != lk143.get('sha256'):
        raise RuntimeError("E143's lock is not the one E182's lock records")
    sc = _read_json(_res(E198, 'score.json'))
    if abs(float(sc['bars']['at 3 s']) - BAR_AT_3S) > 1e-15:
        raise RuntimeError("E198's bar at 3 s is not BAR_AT_3S")
    c181 = _read_json(_res(E181, 'classes.json'))
    bad = check_bar_of_record(c181)
    if bad:
        raise RuntimeError(f"E181's classes at the bar of record are not its apply_bar's: {bad}")
    sp = spreads_of_record()
    log('lock: the read list (every run loaded once for its files)')
    rl = read_list(log=log)
    missing = [f'{s}/{i}/{w}' for s, d in rl.items() for i, x in d.items() for w, e in x.items() if e.get('missing')]
    if missing:
        raise RuntimeError(f'runs not saved: {missing[:6]}')
    keys = [M.megamat_key(s) for s in LOSS_STAGES] + list(PANEL_KEYS)
    flies = {k: list(M.lock_flies(lk143, k)) for k in keys}
    draws = M.resamples(lk143, N_BOOT, BOOT_SEED)
    rec = dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, canonical_name=CANONICAL_NAME, planner=PLANNER,
        entry=ENTRY, note=PLAN_NOTE, commits=X._commits(),
        definitions=dict(
            settings=open_point('settings'), resamples=open_point('resamples'), near_ties=open_point('near_ties'),
            panels=open_point('panels'),
            reading=X.open_point('reading'), wirings=X.open_point('wirings'),
            record=("every record built alike (E182's `build_record`): E136's classify on this code's values against "
                    "E136's held-out half (the split of record), with E181's spreads of record at the pulse and the "
                    "failed holds of record as fixed reasons; each resample keeps the record's standard errors and "
                    "spreads (E143's reclass); E139's class at a bar by E181's apply_bar on each resample"),
            stands_firmly=f'a class as scored returns on {CLASS_SHARE:.0%} or more of the resamples; under that a '
                          'near-tie',
            bars={p: [dict(bar=b, label=BAR_LABEL[b], words=BAR_WORDS[b]) for b in BARS[p]] for p in PULSES},
            change_interval="the 5th and 95th percentiles (numpy's linear quantile) over the 1000 resamples of the "
                            "mean over T of the per-wiring changes",
            falls=("step A: per setting its megamat change from the family, the fitted model and its own base at the "
                   "same pulse, on the split of record, against all the flies and through the resamples (interval, "
                   "median); per bar of the pulse the share of resamples on which it is under the other by more than "
                   "two standard errors of the record and by more than the bar; E143's joint splits beside"),
            panel_costs=("step B: per setting and held-out panel (and the kiwi mixtures beside), its change from the "
                         "family, the fitted model and its own base, on strength by odor and on every view, on the "
                         "split of record (all the panel's flies), against all the flies and through the resamples of "
                         "the panel's own flies; the shares worse beyond the spread of record and nearer by more than "
                         "two standard errors"),
            class_shares=("step C: each class kind of each own setting recomputed on the 1000 resamples; the share "
                          "of each class and of the class as scored; 'stands' at 0.8 or more for a class read 'of "
                          "record' or 'of record at the bar'; a near-tie under it; a failed hold fixed"),
            outcomes_read=dict(a_b=list(MEGAMAT_ONLY_3141), c=[f'{BOTH_PULSES_ARM}@flies', f'{BOTH_PULSES_ARM}@0.5s'],
                               d=DEPLETION_003)),
        settings=[dict(name=s.name, pulse=s.pulse, source=s.source, arm=s.arm, loader=s.loader, base=s.base,
                       inputs=list(s.inputs), group=s.group, own=s.name in OWN_NAMES, twin=twin_of(s.name),
                       kinds=kinds_of(s.name)) for s in SETTINGS],
        references=dict(family=FAMILY_AT, fitted=FITTED_AT), bars={p: list(BARS[p]) for p in PULSES},
        bar_of_record=BAR_OF_RECORD, t_wirings=list(T_WIRINGS), stages=list(LOSS_STAGES),
        panels=dict(holds=list(HOLDS_KEYS), beside=list(BESIDE_KEYS)),
        e143=dict(lock_sha256=lk143.get('sha256'), n_boot=N_BOOT, boot_seed=BOOT_SEED, ci=list(CI), flies=flies,
                  n_flies={k: len(v) for k, v in flies.items()}, distinct_resamples=distinct_resamples(draws),
                  joint_splits=dict(n=int(lk143['splits']['joint']['n']), seed=int(lk143['splits']['joint']['seed']))),
        e182=dict(lock_sha256=lk182.get('sha256'), rulings=X.RULINGS_COPY.name),
        seeds=dict(boot=BOOT_SEED, n_boot=N_BOOT),
        thresholds=dict(class_share=CLASS_SHARE, at_threshold=AT_THRESHOLD, check_tol=CHECK_TOL, exact_tol=EXACT_TOL,
                        step0_tol=STEP0_TOL, ci=list(CI)),
        step0=dict(targets=[dict(t) for t in STEP0_TARGETS], tol=STEP0_TOL, stop_rule=STOP_RULE),
        spreads=sp, spreads_max_abs_diff_from_e182=spreads_diff_from_e182(sp, lk182['spreads']),
        failed_holds=FAILED_HOLDS, realism_flags=realism_flags_of_record(),
        classes_of_record=[dict(setting=k[0], kind=k[1], **v) for k, v in classes_of_record().items()],
        outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER), beside=list(BESIDE_OUTCOMES),
        open_points=[dict(p) for p in OPEN_POINTS], holds=list(HOLDS), concentrations=H.APPROX_CONC_NOTE,
        files=X._file_record(lock_inputs()), reads=rl,
        code_files=X._file_record({c: H.HERE / c for c in CODE_FILES}), host=X._host(), time=X._now())
    rec = json.loads(json.dumps(X._jsonable(rec)))
    rec['sha256'] = X._lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any statistic of this experiment already in results/ (the lock comes first)."""
    found = []
    for pat in ('step0*', 'falls*', 'panel_costs*', 'class_shares*', 'twins*', 'records*', 'classes.json',
                'writeup*', 'results_tables*', 'provenance_*'):
        found += [str(p) for p in results_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E201_lock.json, the same bytes, with 'sha256' of its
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
    """The code's settings, wirings, resamples, thresholds, bars, step 0's targets and open points are the lock's
    (ValueError otherwise)."""
    bad = []
    if [s['name'] for s in lock.get('settings') or []] != setting_names():
        bad.append('settings')
    if lock.get('t_wirings') != list(T_WIRINGS):
        bad.append('wirings')
    s = lock.get('seeds') or {}
    if (s.get('boot'), s.get('n_boot')) != (BOOT_SEED, N_BOOT):
        bad.append('seeds')
    th = lock.get('thresholds') or {}
    if (th.get('class_share'), th.get('at_threshold'), th.get('check_tol'), th.get('exact_tol'), th.get('step0_tol'),
            th.get('ci')) != (CLASS_SHARE, AT_THRESHOLD, CHECK_TOL, EXACT_TOL, STEP0_TOL, list(CI)):
        bad.append('thresholds')
    if {p: [float(b) for b in v] for p, v in (lock.get('bars') or {}).items()} != {p: list(BARS[p]) for p in PULSES}:
        bad.append('bars')
    if [dict(t) for t in (lock.get('step0') or {}).get('targets') or []] != [dict(t) for t in STEP0_TARGETS]:
        bad.append('step 0')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def changed_inputs(lock: Mapping) -> List[str]:
    """The lock's input files whose sha256 has changed since (the planner's note aside)."""
    out = []
    for name, e in (lock.get('files') or {}).items():
        if name == 'note' or e.get('sha256') is None:
            continue
        p = X._abs(e['path'])
        if not p.exists() or X._sha256_file(p) != e['sha256']:
            out.append(name)
    return out


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its sha256
    its contents'; with `check` its input files unchanged and the code's constants the lock's (a changed code file is
    printed, not refused). PermissionError before; ValueError for a changed input, constant or sha256."""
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
    if lock.get('sha256') != X._lock_sha(lock):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if check:
        ch = changed_inputs(lock)
        if ch:
            raise ValueError(f'inputs changed since the lock: {ch}')
        for name, e in (lock.get('code_files') or {}).items():
            if X._sha256_file(X._abs(e['path'])) != e['sha256']:
                print(f"note: {name} changed since the lock (its sha256 {e['sha256'][:12]})", flush=True)
        check_lock_constants(lock)
    return lock


def provenance(part: str, lock: Mapping, t0: float, **extra) -> None:
    X._write_json(results_dir() / f'provenance_{part}.json', dict(
        part=part, script=SCRIPT, lock_sha256=lock['sha256'],
        code_files={c: X._sha256_file(H.HERE / c) for c in CODE_FILES}, seconds=round(time.time() - t0, 1),
        threads=os.environ.get('OMP_NUM_THREADS'), host=X._host(), time=X._now(), **X._commits(), **extra))


# ---------------------------------------------------------------------------
# the read: each saved read's views once (E143's layout, this experiment's folder)

_SIDES: Dict[str, object] = {}


@contextlib.contextmanager
def views() -> Iterator[Path]:
    """E143's views redirected to this experiment's folder (E143's `views_at`), with this module's sides cleared."""
    with _M().views_at(views_dir()) as d:
        _SIDES.clear()
        try:
            yield d
        finally:
            _SIDES.clear()


def side_of(key: str):
    """E143's side of a stage or panel key from this experiment's views (every setting), cached inside `views`."""
    if key not in _SIDES:
        M = _M()
        if not M.flies_path(key).exists():
            raise RuntimeError(f'{M.flies_path(key)}: no flies read for {key} (--part read first)')
        _SIDES[key] = M.load_side(key, setting_names())
    return _SIDES[key]


def _read_one(lock: Mapping, s: X.Setting, inp: str, F, log=print) -> dict:
    """One setting's T runs on one input read once (E143's `read_runs`), after checking each run's files against the
    lock's read list; saved to E143's `views_path`; a view whose runs' digests are those recorded beside it is kept."""
    M = _M()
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
        if X.run_entry(r)['digest'] != want[w]:
            raise ValueError(f"{s.name} {inp} {w}: the run's files differ from the lock's read list")
        runs[w] = r
    df = M.read_runs(s.name, inp, runs)
    df['n_wirings'] = len(runs)
    tmp = path.with_name(f'.{path.name}.{X._host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp, index=False)
    os.replace(tmp, path)
    X._write_json(side, dict(setting=s.name, input=inp, digests=want, time=X._now(), host=X._host()))
    log(f'E201 read {s.name} {inp}: {len(runs)} wirings, {time.time() - t0:.0f} s')
    return dict(setting=s.name, input=inp, status=f'read {len(runs)} wirings', seconds=round(time.time() - t0, 1))


def part_read(log=print) -> pd.DataFrame:
    """Every setting on every input it reads (`_read_one`) under the committed lock; read_summary.csv and
    provenance_read.json."""
    lock = require_lock()
    t0 = time.time()
    rows = []
    with views(), X.e136() as F:
        for s in SETTINGS:
            for inp in s.inputs:
                rows.append(_read_one(lock, s, inp, F, log))
    out = pd.DataFrame(rows)
    _write_csv(out, 'read_summary.csv')
    provenance('read', lock, t0, views=str(views_dir()))
    return out


# ---------------------------------------------------------------------------
# the values against the references, the records and the classes

def values_against(lock143: Mapping, W: Mapping[str, np.ndarray]):
    """E143's `weighted_values` on this experiment's sides (inside `views`), every megamat side's flies checked
    against E143's lock."""
    M = _M()
    for st in LOSS_STAGES:
        M.check_side_flies(side_of(M.megamat_key(st)), M.lock_flies(lock143, M.megamat_key(st)))
    return M.weighted_values(lock143, W, (), side_of=side_of, wirings=T_WIRINGS)


def resampled(lock: Mapping) -> Tuple[object, int, int, int]:
    """E143's resamples of its lock's flies with all the flies and the split of record after them (E182's
    `reference_weights`), on this experiment's views (inside `views`). Returns (values, number of resamples, index of
    all the flies, of the split)."""
    M = _M()
    lock143 = M.require_lock()
    if lock143.get('sha256') != lock['e143']['lock_sha256']:
        raise ValueError("E143's lock is not the one E201's lock records")
    draws = M.resamples(lock143, N_BOOT, BOOT_SEED)
    W, nb, sp = X.reference_weights(lock143, draws)
    return values_against(lock143, W), nb, nb, sp


def bar_classes(cls: np.ndarray, change: Optional[np.ndarray], bar: float) -> np.ndarray:
    """E181's `apply_bar` on every reference: a class that needs megamat to improve becomes 'does not improve' where
    megamat's change from the family is not under -`bar` (a fixed class is kept)."""
    cls = np.asarray(cls, dtype=object).copy()
    if change is None:
        change = np.full(len(cls), np.nan)
    ch = np.asarray(change, dtype=float)
    under = np.isfinite(ch) & (ch < -float(bar))
    mask = np.isin(cls.astype(str), NEEDS_IMPROVE) & ~under
    cls[mask] = 'does not improve'
    return cls


def e139_at_bars(rec: Mapping, rv, name: str, ref: str, bars: Sequence[float]) -> Tuple[Dict[float, np.ndarray],
                                                                                          Dict[str, dict]]:
    """E139's class of `name` against `ref` on every reference (E182's `e139_classes`), at each bar. Returns
    ({bar: classes}, the comparisons)."""
    cls, comps = X.e139_classes(rec, rv, name, ref)
    change = (comps.get('megamat') or {}).get('change') if comps.get('megamat') else None
    return {b: bar_classes(cls, change, b) for b in bars}, comps


def class_arrays(rv, split: int, spreads: Mapping, flags: Mapping, failed: Mapping,
                 names: Optional[Sequence[str]] = None):
    """Every class kind of every own setting (of `names`) on every reference of `rv` (`kinds_of`), with E139's
    records. Returns ({(setting, kind): classes}, {setting: record}, {(setting, kind): the megamat comparison's record},
    {setting: E139's comparisons})."""
    out: Dict[Tuple[str, str], np.ndarray] = {}
    recs: Dict[str, dict] = {}
    bars: Dict[Tuple[str, str], dict] = {}
    comps_of: Dict[str, dict] = {}
    for nm in (setting_names(own=True) if names is None else names):
        s = SETTING_BY_NAME[nm]
        if nm not in rv.mega['stage']:
            continue
        sp = spreads[s.pulse]
        fam, fit = FAMILY_AT[s.pulse], FITTED_AT[s.pulse]
        rec = X.build_record(rv, nm, fam, split, sp, flags, failed.get(nm) or ())
        recs[nm] = rec
        by_bar, comps = e139_at_bars(rec, rv, nm, fam, BARS[s.pulse])
        comps_of[nm] = comps
        for b, cls in by_bar.items():
            out[(nm, kind_name('e139', b))] = cls
            bars[(nm, kind_name('e139', b))] = dict(rec.get('megamat') or {})
        for b in BARS[s.pulse]:
            cls, info = X.adds_classes(rv, nm, fit, split, sp['measure']['stage'], b)
            out[(nm, kind_name('adds', b))] = cls
            bars[(nm, kind_name('adds', b))] = dict(info.get('record') or {})
    return out, recs, bars, comps_of


def read_as_of(of_record: Optional[Mapping], returns: bool) -> str:
    """How a class row is read: 'fixed' for a failed hold of record; 'of record' (or 'of record at the bar') where the
    class as scored returns on the split of record by this code, 'not read through the flies' where it does not (E182's
    rulings, shares (1)); else 'not of record'."""
    if not of_record:
        return 'not of record'
    if str(of_record.get('cls')) == HOLD_FAILS:
        return 'fixed'
    if not returns:
        return 'not read through the flies'
    return 'of record at the bar' if of_record.get('at_bar') == 'of record at the bar' else 'of record'


READ_STANDS: Tuple[str, ...] = ('of record', 'of record at the bar')


def share_row(name: str, kind: str, cls: np.ndarray, n_boot: int, all_i: int, split: int,
              of_record: Optional[Mapping] = None, bar: Optional[Mapping] = None,
              less_exact: Sequence[str] = ()) -> dict:
    """One class through the resamples (E182's `share_row` for this experiment's settings): the class as scored (or,
    where none, the class on the split of record), the class against all the flies and on the split, each class's share
    and the share giving the class as scored; how the row is read (`read_as_of`); 'stands' (CLASS_SHARE or more) and
    'near_tie' only for a row read 'of record' or 'of record at the bar'; 'at_threshold'; 'less_exact'; the panels
    read; the bar's standard error and whether the split of record sets it."""
    boot = np.asarray(cls[:n_boot], dtype=object)
    scored = str(of_record['cls']) if of_record else str(cls[split])
    sh = float(np.mean(boot == scored)) if len(boot) else np.nan
    returns = bool(str(cls[split]) == scored)
    read_as = read_as_of(of_record, returns)
    rec = read_as in READ_STANDS
    se = spread = np.nan
    if bar and bar.get('complete'):
        se, spread = float(bar['se']), float(bar['spread'])
    what, _, lab = kind.partition('@')
    return dict(setting=name, pulse=SETTING_BY_NAME[name].pulse, kind=kind, what=what, bar=lab,
                cls_scored=scored, of_record=bool(of_record), record_source=(of_record or {}).get('source', ''),
                read_as=read_as, returns_on_split=returns, cls_split=str(cls[split]), cls_all_flies=str(cls[all_i]),
                share_scored=sh, stands=bool(rec and np.isfinite(sh) and sh >= CLASS_SHARE),
                near_tie=bool(rec and np.isfinite(sh) and sh < CLASS_SHARE),
                at_threshold=bool(np.isfinite(sh) and abs(sh - CLASS_SHARE) <= AT_THRESHOLD + 1e-12),
                less_exact=bool(name in set(less_exact)), panels_read=panels_read(name), bar_se=se,
                bar_from_split=bool(np.isfinite(se) and np.isfinite(spread) and se > spread / 2.0 + 1e-12),
                shares=json.dumps({c: float(np.mean(boot == c)) for c in sorted(set(map(str, boot)))}))


def turn_rows(comps_of: Mapping[str, Mapping[str, Optional[dict]]], n_boot: int, all_i: int,
              split: int) -> List[dict]:
    """What each own setting's E139 class turns on (a description, in no letter; E182's note's table 'What the hold
    turns on'): per comparison of its record with the family (megamat, each stage, each held-out panel, the guard on
    every view), the change on the split and against all the flies, the share of resamples on which it is worse than
    the spread of record and the share on which it improves (under by more than two standard errors)."""
    rows = []
    for nm, comps in comps_of.items():
        for stat, c in comps.items():
            if c is None:
                continue
            rows.append(dict(setting=nm, pulse=SETTING_BY_NAME[nm].pulse, statistic=stat,
                             split=float(c['change'][split]), all_flies=float(c['change'][all_i]),
                             worse_on_split=bool(c['worse'][split]), share_worse=float(np.mean(c['worse'][:n_boot])),
                             share_improves=float(np.mean(c['improves'][:n_boot]))))
    return rows


def interval_of(d: np.ndarray, n_boot: int) -> Tuple[float, float, float]:
    """(lo, hi, median) of the resamples' values (the first `n_boot`), NaN where any is not finite."""
    boot = np.asarray(d, dtype=float)[:n_boot]
    if not len(boot) or not np.isfinite(boot).all():
        return np.nan, np.nan, np.nan
    lo, hi = np.quantile(boot, CI)
    return float(lo), float(hi), float(np.median(boot))


def others_of(name: str) -> List[Tuple[str, str]]:
    """The comparisons of a setting at its pulse: ('family', ...), ('fitted', ...) and ('base', its own base) where the
    base is neither."""
    s = SETTING_BY_NAME[name]
    out = [('family', FAMILY_AT[s.pulse]), ('fitted', FITTED_AT[s.pulse])]
    if s.base and s.base not in (FAMILY_AT[s.pulse], FITTED_AT[s.pulse]):
        out.append(('base', s.base))
    return [(a, o) for a, o in out if o != name]


def fall_rows(rv, n_boot: int, all_i: int, split: int, spreads: Mapping,
              names: Optional[Sequence[str]] = None) -> List[dict]:
    """Step A: per setting (default the own settings, then the references but the family) and comparison, megamat's
    change on the split of record, against all the flies and through the resamples (interval, median), the record's
    standard error (E136's compare at the split, the stage error's spread of record), the share improving (under by more
    than two standard errors) and, per bar of the pulse, the share under by more than two standard errors and by more
    than the bar ('beyond_<bar>')."""
    M = _M()
    rows = []
    if names is None:
        names = setting_names(own=True) + [n for n in REFERENCE_NAMES if n not in FAMILY_AT.values()]
    for nm in names:
        s = SETTING_BY_NAME[nm]
        a = rv.mega['stage'].get(nm)
        if a is None:
            continue
        spread = float(spreads[s.pulse]['measure']['stage'])
        for against, o in others_of(nm):
            b = rv.mega['stage'].get(o)
            rec = X._compare_at(a, b, spread, split)
            c = M._cmp(a, b, rec)
            if c is None:
                continue
            ch = c['change']
            lo, hi, med = interval_of(ch, n_boot)
            r = dict(setting=nm, pulse=s.pulse, own=nm in OWN_NAMES, against=against, other=o,
                     split=float(ch[split]), all_flies=float(ch[all_i]), lo=lo, hi=hi, median=med,
                     se=float(rec['se']), spread=spread, share_improves=float(np.mean(c['improves'][:n_boot])))
            for bar in BARS[s.pulse]:
                beyond = c['improves'] & (ch < -bar)
                r[f'beyond_{BAR_LABEL[bar]}'] = float(np.mean(beyond[:n_boot]))
                r[f'beyond_{BAR_LABEL[bar]}_split'] = bool(beyond[split])
            rows.append(r)
    return rows


def panel_cost_rows(rv, n_boot: int, all_i: int, split: int, spreads: Mapping,
                    names: Optional[Sequence[str]] = None) -> List[dict]:
    """Step B: per setting (default the own settings, then the references but the family), comparison, panel and view
    (strength by odor; every view, the guard), the change on the split of record (all the panel's flies), against all
    the flies and through the resamples of the panel's own flies (interval, median), the spread of record, the share
    worse than the spread and the share nearer by more than two standard errors (E136's compare at the split)."""
    M = _M()
    rows = []
    if names is None:
        names = setting_names(own=True) + [n for n in REFERENCE_NAMES if n not in FAMILY_AT.values()]
    for nm in names:
        s = SETTING_BY_NAME[nm]
        for against, o in others_of(nm):
            for view, src, g in (('strength', rv.panels, 'measure'), ('every view', rv.guard_panels, 'guard')):
                for k in PANEL_KEYS:
                    a, b = src.get(k, {}).get(nm), src.get(k, {}).get(o)
                    spread = float(spreads[s.pulse][g].get(k, np.nan))
                    if a is None or b is None or not np.isfinite(spread):
                        continue
                    rec = X._compare_at(a, b, spread, split)
                    c = M._cmp(a, b, rec)
                    if c is None:
                        continue
                    ch = c['change']
                    lo, hi, med = interval_of(ch, n_boot)
                    rows.append(dict(setting=nm, pulse=s.pulse, own=nm in OWN_NAMES, against=against, other=o,
                                     panel=k, view=view, beside=k in BESIDE_KEYS, split=float(ch[split]),
                                     all_flies=float(ch[all_i]), lo=lo, hi=hi, median=med, spread=spread,
                                     se=float(rec['se']), worse_on_split=bool(c['worse'][split]),
                                     share_worse=float(np.mean(c['worse'][:n_boot])),
                                     share_nearer=float(np.mean(c['improves'][:n_boot]))))
    return rows


# ---------------------------------------------------------------------------
# the outcomes

def _share(rows: pd.DataFrame, name: str, kind: str, cls: str) -> float:
    x = rows[(rows.setting == name) & (rows.kind == kind)]
    if not len(x):
        return np.nan
    return float(json.loads(x.shares.iloc[0]).get(cls, 0.0))


def _row(rows: pd.DataFrame, name: str, kind: str) -> Optional[dict]:
    x = rows[(rows.setting == name) & (rows.kind == kind)]
    return None if not len(x) else x.iloc[0].to_dict()


def near(v: float) -> bool:
    return bool(np.isfinite(v) and abs(v - CLASS_SHARE) <= AT_THRESHOLD + 1e-12)


def outcome_letters(identity_ok: bool, shares: Optional[pd.DataFrame]) -> dict:
    """The outcomes (pure): the first of (z), (a), (b) that applies ('letter'), (c) and (d) beside, with the numbers
    each reads. (a): each of MEGAMAT_ONLY_3141's E139 class at the bar of record is read 'of record' and stands (its
    share of the class as scored 0.8 or more); (b) otherwise, naming each that is a near-tie or 'not read through the
    flies'; (c): BOTH_PULSES_ARM's 'holds' at the bar of record on 0.8 or more at both pulses; (d): DEPLETION_003's
    "adds" at 0.0742 on 0.8 or more. Shares within AT_THRESHOLD of 0.8 are marked."""
    if not identity_ok:
        return dict(letter='z', beside=[], texts={'z': OUTCOMES['z']})
    kb = kind_name('e139', BAR_OF_RECORD[FLIES])
    three = {}
    for nm in MEGAMAT_ONLY_3141:
        r = _row(shares, nm, kb) or {}
        three[nm] = dict(cls_scored=r.get('cls_scored'), read_as=r.get('read_as'),
                         share=float(r['share_scored']) if r else np.nan, stands=bool(r.get('stands')),
                         near_tie=bool(r.get('near_tie')), at_threshold=near(float(r['share_scored'])) if r else False,
                         cls_split=r.get('cls_split'))
    a = all(v['stands'] and v['cls_scored'] == 'megamat only' for v in three.values())
    letter = 'a' if a else 'b'
    not_firm = [nm for nm, v in three.items() if not (v['stands'] and v['cls_scored'] == 'megamat only')]
    c_sh = {p: _share(shares, f'{BOTH_PULSES_ARM}@{SUFFIX[p]}', kind_name('e139', BAR_OF_RECORD[p]), 'holds')
            for p in PULSES}
    c_read = {p: (_row(shares, f'{BOTH_PULSES_ARM}@{SUFFIX[p]}', kind_name('e139', BAR_OF_RECORD[p])) or {}).get(
        'read_as') for p in PULSES}
    c = all(np.isfinite(v) and v >= CLASS_SHARE for v in c_sh.values()) and all(
        r in READ_STANDS for r in c_read.values())
    kd = kind_name('adds', BAR_AT_3S)
    dr = _row(shares, DEPLETION_003, kd) or {}
    d_sh = _share(shares, DEPLETION_003, kd, 'adds')
    d = bool(np.isfinite(d_sh) and d_sh >= CLASS_SHARE and dr.get('cls_scored') == 'adds'
             and dr.get('read_as') in READ_STANDS)
    beside = [k for k, v in (('c', c), ('d', d)) if v]
    return dict(letter=letter, beside=beside, three=three, not_firm=not_firm,
                c_shares=c_sh, c_read_as=c_read, c_at_threshold={p: near(v) for p, v in c_sh.items()},
                d_share=d_sh, d_cls_scored=dr.get('cls_scored'), d_read_as=dr.get('read_as'),
                d_at_threshold=near(d_sh),
                e202_step0=('the fit is not made: E202 ends at its step 0' if letter == 'a' else
                            "the fit is made: at least one of the three keeps 'megamat only' on fewer than 0.8 of "
                            'the resamples'),
                texts={k: OUTCOMES[k] for k in [letter] + beside})


# ---------------------------------------------------------------------------
# step 0: the identity

def step0_rows(ours: Mapping[str, float], e182_files: Mapping[str, Optional[float]]) -> Tuple[List[dict], bool]:
    """Step 0's rows (pure): per target its share by this code against the quoted share and, where E182's file holds
    it, the file's; each within STEP0_TOL; the identity holds where every row does."""
    rows = []
    for t in STEP0_TARGETS:
        o = float(ours.get(t['id'], np.nan))
        for against, v in (('quoted', t['quoted']), ('E182 file', e182_files.get(t['id']))):
            if v is None:
                continue
            d = o - float(v)
            rows.append(dict(id=t['id'], setting=t['setting'], what=t['what'], cls=t['cls'], against=against,
                             ours=o, theirs=float(v), diff=d, resamples_apart=int(round(abs(d) * N_BOOT))
                             if np.isfinite(d) else None,
                             ok=bool(np.isfinite(d) and abs(d) <= STEP0_TOL + 1e-12)))
    return rows, bool(rows and all(r['ok'] for r in rows) and len({r['id'] for r in rows}) == len(STEP0_TARGETS))


def e182_file_shares() -> Dict[str, Optional[float]]:
    """E182's class_shares.csv shares of the step 0 targets a file holds (the share of the named class)."""
    cs = pd.read_csv(_res(E182, 'class_shares.csv'))
    out: Dict[str, Optional[float]] = {}
    for t in STEP0_TARGETS:
        if t['what'] != 'e139':
            out[t['id']] = None
            continue
        x = cs[(cs.setting == t['setting']) & (cs.kind == 'e139')]
        out[t['id']] = float(json.loads(x.shares.iloc[0]).get(t['cls'], 0.0)) if len(x) else None
    return out


def score_rows_all_flies() -> pd.DataFrame:
    """The score tables' megamat values against all the flies on T (E181's views 'measure', E198's), per (table,
    setting, wiring): the stage error and each stage."""
    rows = []
    name_of = {f'E175:family@record': ('family@flies', 'flies'), f'E175:fitted@record': ('fitted@flies', 'flies'),
               'E177:fitted-dep0.01@record': ('fitted-dep0.01@flies', 'flies'),
               f'E178:{CELL}@record': (f'{CELL}@flies', 'flies'), 'family': ('family@0.5s', 'half'),
               'A1': ('fitted@0.5s', 'half'), 'E177:fitted-dep0.01-p05@record': ('fitted-dep0.01@0.5s', 'half'),
               'BK_a3141_g1': (f'{CELL}@0.5s', 'half')}
    for s in OWN:
        name_of[f'E181:{s.arm}@record'] = (s.name, 'flies' if s.pulse == FLIES else 'half')
    name_of[f'E198:{CELL}-a500t@record'] = (f'{CELL}-a500t@flies', 'flies')
    for e in (E181, E198):
        m = pd.read_csv(_res(e, 'score_megamat.csv'))
        m = m[(m.views == 'measure') & (m.half.astype(str) == 'all') & m.wiring.astype(str).isin(T_WIRINGS)]
        for r in m.itertuples():
            k = name_of.get(str(r.name))
            if k is None or str(r.pulse) != k[1]:
                continue
            rows.append(dict(table=e, setting=k[0], scored_on=str(r.scored_on), wiring=str(r.wiring),
                             stage=float(r.stage), **{st: float(getattr(r, st)) for st in LOSS_STAGES}))
    return pd.DataFrame(rows)


def score_rows_held() -> pd.DataFrame:
    """The score tables' megamat stage error against E136's held-out half on T, per (table, setting): the mean over T
    (for the shortcut's check)."""
    df = []
    name_of = {f'E175:family@record': 'family@flies', f'E175:fitted@record': 'fitted@flies', 'family': 'family@0.5s',
               'A1': 'fitted@0.5s'}
    for s in OWN:
        name_of[f'E181:{s.arm}@record'] = s.name
    name_of[f'E198:{CELL}-a500t@record'] = f'{CELL}-a500t@flies'
    for e in (E181, E198):
        m = pd.read_csv(_res(e, 'score_megamat.csv'))
        m = m[(m.views == 'measure') & (m.half.astype(str) == 'held') & m.wiring.astype(str).isin(T_WIRINGS)]
        for nm, x in m.groupby('name'):
            k = name_of.get(str(nm))
            if k is None:
                continue
            x = x.drop_duplicates(subset=['wiring'])
            if set(x.wiring.astype(str)) != set(T_WIRINGS):
                continue
            df.append(dict(table=e, setting=k, stage=float(x.stage.mean())))
    return pd.DataFrame(df).drop_duplicates(subset=['table', 'setting'])


def path_rows(rv2, all_i: int, split: int) -> Tuple[List[dict], List[dict]]:
    """The read path beside step 0: (1) per score row against all the flies, this code's value of the stage error and
    each stage on that wiring, the difference (EXACT_TOL); (2) per setting the held-out half's megamat stage error by
    this code and by its score, and the drift of its change from the family and the fitted model (the shortcut's
    check)."""
    exact = []
    t = score_rows_all_flies()
    for r in t.itertuples():
        j = list(T_WIRINGS).index(r.wiring)
        for st in ('stage', *LOSS_STAGES):
            arr = rv2.mega[st].get(r.setting)
            if arr is None:
                continue
            o = float(arr[all_i, j])
            exact.append(dict(table=r.table, setting=r.setting, wiring=r.wiring, statistic=st, ours=o,
                              theirs=float(getattr(r, st)), diff=o - float(getattr(r, st)),
                              ok=bool(abs(o - float(getattr(r, st))) <= EXACT_TOL)))
    held = []
    h = score_rows_held()
    hv = {(r.table, r.setting): r.stage for r in h.itertuples()}
    for r in h.itertuples():
        arr = rv2.mega['stage'].get(r.setting)
        if arr is None:
            continue
        s = SETTING_BY_NAME[r.setting]
        o = float(arr[split].mean())
        row = dict(table=r.table, setting=r.setting, ours=o, theirs=float(r.stage), diff=o - float(r.stage))
        for against, ref in (('family', FAMILY_AT[s.pulse]), ('fitted', FITTED_AT[s.pulse])):
            if ref == r.setting or (r.table, ref) not in hv or ref not in rv2.mega['stage']:
                row[f'drift_{against}'] = np.nan
                continue
            ours_c = o - float(rv2.mega['stage'][ref][split].mean())
            row[f'drift_{against}'] = ours_c - (float(r.stage) - float(hv[(r.table, ref)]))
        row['beyond_value'] = bool(abs(row['diff']) > CHECK_TOL)
        row['beyond_change'] = bool(any(np.isfinite(row[f'drift_{a}']) and abs(row[f'drift_{a}']) > CHECK_TOL
                                        for a in ('family', 'fitted')))
        held.append(row)
    return exact, held


def step0_shares(rv, n_boot: int, split: int, lk182: Mapping) -> Dict[str, float]:
    """E182's three shares through this code's views: E182's records (its lock's spreads, realism flags and failed
    holds) of the fitted model with depletion at 0.01 at the flies' pulses and the fitted model at 0.5 s against the
    family, reclassed on every resample (E182's `build_record`, `e139_classes`)."""
    out = {}
    for t in STEP0_TARGETS:
        s = X.SETTING_BY_NAME[t['setting']]
        rec = X.build_record(rv, t['setting'], t['reference'], split, lk182['spreads'][s.pulse],
                             lk182['realism_flags'], (lk182['failed_holds'] or {}).get(t['setting']) or ())
        cls, comps = X.e139_classes(rec, rv, t['setting'], t['reference'])
        if t['what'] == 'e139':
            out[t['id']] = float(np.mean(np.asarray(cls[:n_boot]) == t['cls']))
        else:
            c = comps.get(t['what'])
            out[t['id']] = float(np.mean(c['worse'][:n_boot])) if c is not None else np.nan
    return out


def part_step0(log=print) -> dict:
    """Step 0 under the committed lock: E182's three shares (STEP0_TARGETS) through this code's views (`step0_shares`),
    each within STEP0_TOL of the quoted share and E182's file's (`step0_rows`); the read path beside (`path_rows`).
    step0.json, step0_shares.csv, step0_path.csv, step0_shortcut.csv. With the identity failing: (z), it stops."""
    lock = require_lock()
    t0 = time.time()
    M = _M()
    lk182 = json.loads(X.LOCK_COPY.read_text())
    if lk182.get('sha256') != lock['e182']['lock_sha256']:
        raise ValueError("E182's lock is not the one E201's lock records")
    with views():
        rv, nb, all_i, sp = resampled(lock)
        ours = step0_shares(rv, nb, sp, lk182)
        W, nb2, sp2 = X.reference_weights(M.require_lock(), None)
        rv2 = values_against(M.require_lock(), W)
        exact, held = path_rows(rv2, nb2, sp2)
    rows, ok = step0_rows(ours, e182_file_shares())
    _write_csv(pd.DataFrame(rows), 'step0_shares.csv')
    _write_csv(pd.DataFrame(exact), 'step0_path.csv')
    _write_csv(pd.DataFrame(held), 'step0_shortcut.csv')
    path_ok = bool(exact and all(r['ok'] for r in exact))
    covered = sorted({r['setting'] for r in exact})
    rec = dict(identity=ok, letter=None if ok else 'z', stop_rule=STOP_RULE, shares=ours, rows=rows,
               path_exact=path_ok, path_rows=len(exact), path_max_abs_diff=float(max(abs(r['diff']) for r in exact))
               if exact else None, path_settings=covered,
               path_missing=[n for n in setting_names() if n not in covered],
               less_exact=sorted({r['setting'] for r in held if r['beyond_change']}),
               shortcut_max_abs_diff=float(max(abs(r['diff']) for r in held)) if held else None,
               lock_sha256=lock['sha256'], host=X._host(), time=X._now(), **X._commits())
    X._write_json(results_dir() / 'step0.json', rec)
    provenance('step0', lock, t0, identity=ok, path_exact=path_ok)
    log(f"E201 step 0: identity {'holds' if ok else 'FAILS (z): it stops'} {ours}; path exact {path_ok} "
        f"(max {rec['path_max_abs_diff']}); less exact {rec['less_exact']} ({time.time() - t0:.0f} s)")
    return rec


def require_step0(path: bool = True) -> dict:
    """Step 0's record: the identity holds (RuntimeError: (z), it stops) and, with `path`, the read path is exact
    (RuntimeError: an error of the path, not (z))."""
    rec = _read_json(results_dir() / 'step0.json')
    if not rec:
        raise PermissionError('step 0 is not made (--part step0)')
    if not rec.get('identity'):
        raise RuntimeError(f"step 0's identity fails (outcome (z)): it stops ({rec.get('rows')})")
    if path and not rec.get('path_exact'):
        raise RuntimeError(f"the read path does not return the scores' values against all the flies (max "
                           f"{rec.get('path_max_abs_diff')}): an error of the path, not (z)")
    return rec


# ---------------------------------------------------------------------------
# steps A to C

def part_a(log=print) -> pd.DataFrame:
    """Step A: megamat's falls (falls.csv, `fall_rows`) and, beside, E143's joint splits (falls_joint.csv): per own
    setting and comparison, the share of the drawn joint splits on which the fall is beyond each bar of the pulse
    against both halves (under by more than the bar, and beyond E136's bar in E143's `beyond_bar`), and E136's own."""
    lock = require_lock()
    require_step0()
    t0 = time.time()
    M = _M()
    lock143 = M.require_lock()
    with views():
        rv, nb, all_i, sp = resampled(lock)
        fr = pd.DataFrame(fall_rows(rv, nb, all_i, sp, lock['spreads']))
        wa, wb, js = M.joint_weights(lock143)
        sa = M.stage_errors(wa, side_of=side_of)
        sb = M.stage_errors(wb, side_of=side_of)
        ea, eb = M.rms_stages(sa), M.rms_stages(sb)
    drawn = ~js['e136'].to_numpy()
    e136_row = int(np.flatnonzero(js['e136'].to_numpy())[0])
    jrows = []
    for nm in setting_names(own=True):
        s = SETTING_BY_NAME[nm]
        spread = float(lock['spreads'][s.pulse]['measure']['stage'])
        for against, o in others_of(nm):
            ca = M.per_wiring(ea, sa.rows, nm, T_WIRINGS) - M.per_wiring(ea, sa.rows, o, T_WIRINGS)
            cb = M.per_wiring(eb, sb.rows, nm, T_WIRINGS) - M.per_wiring(eb, sb.rows, o, T_WIRINGS)
            r = dict(setting=nm, pulse=s.pulse, against=against, other=o, spread=spread,
                     change_a_median=float(np.median(ca.mean(axis=1)[drawn])),
                     change_b_median=float(np.median(cb.mean(axis=1)[drawn])))
            for bar in BARS[s.pulse]:
                both = (M.beyond_bar(ca, -1.0, spread) & (ca.mean(axis=1) < -bar)
                        & M.beyond_bar(cb, -1.0, spread) & (cb.mean(axis=1) < -bar))
                r[f'both_{BAR_LABEL[bar]}'] = float(both[drawn].mean())
                r[f'e136_{BAR_LABEL[bar]}'] = bool(both[e136_row])
            jrows.append(r)
    _write_csv(fr, 'falls.csv')
    jdf = pd.DataFrame(jrows)
    _write_csv(jdf, 'falls_joint.csv')
    provenance('a', lock, t0, n_rows=int(len(fr)), n_joint=int(drawn.sum()))
    log(f'E201 step A: {len(fr)} falls, {len(jdf)} joint-split rows ({time.time() - t0:.0f} s)')
    return fr


def part_b(log=print) -> pd.DataFrame:
    """Step B: each held-out panel's cost on resamples of its own flies (panel_costs.csv, `panel_cost_rows`)."""
    lock = require_lock()
    require_step0()
    t0 = time.time()
    with views():
        rv, nb, all_i, sp = resampled(lock)
        pc = pd.DataFrame(panel_cost_rows(rv, nb, all_i, sp, lock['spreads']))
    pc['n_flies'] = pc.panel.map(lambda k: lock['e143']['n_flies'].get(k))
    pc['distinct_resamples'] = pc.panel.map(lambda k: lock['e143']['distinct_resamples'].get(k))
    _write_csv(pc, 'panel_costs.csv')
    provenance('b', lock, t0, n_rows=int(len(pc)))
    log(f'E201 step B: {len(pc)} panel rows ({time.time() - t0:.0f} s)')
    return pc


def part_c(log=print) -> pd.DataFrame:
    """Step C: every class kind of every own setting through the resamples (class_shares.csv), with its class of
    record; the twins at both pulses (twins.csv); the built records (records.json); what each E139 class turns on
    (turns_on.csv, `turn_rows`, a description)."""
    lock = require_lock()
    s0 = require_step0()
    t0 = time.time()
    with views():
        rv, nb, all_i, sp = resampled(lock)
        arrays, recs, bars, comps_of = class_arrays(rv, sp, lock['spreads'], lock['realism_flags'],
                                                    lock['failed_holds'])
    _write_csv(pd.DataFrame(turn_rows(comps_of, nb, all_i, sp)), 'turns_on.csv')
    of_rec = {(r['setting'], r['kind']): r for r in lock['classes_of_record']}
    sh = pd.DataFrame([share_row(nm, kind, cls, nb, all_i, sp, of_rec.get((nm, kind)), bars.get((nm, kind)),
                                 s0.get('less_exact') or ()) for (nm, kind), cls in arrays.items()])
    _write_csv(sh, 'class_shares.csv')
    tw = []
    for nm in setting_names(FLIES, own=True):
        t = twin_of(nm)
        if t is None:
            continue
        for what in ('e139',):
            a = sh[(sh.setting == nm) & (sh.kind == kind_name(what, BAR_OF_RECORD[FLIES]))]
            b = sh[(sh.setting == t) & (sh.kind == kind_name(what, BAR_OF_RECORD[HALF]))]
            if len(a) and len(b):
                tw.append(dict(arm=arm_of(nm), kind=what, flies_cls=a.cls_scored.iloc[0],
                               flies_share=float(a.share_scored.iloc[0]), flies_read_as=a.read_as.iloc[0],
                               half_cls=b.cls_scored.iloc[0], half_share=float(b.share_scored.iloc[0]),
                               half_read_as=b.read_as.iloc[0], panels_flies=panels_read(nm), panels_half=panels_read(t)))
    _write_csv(pd.DataFrame(tw), 'twins.csv')
    X._write_json(results_dir() / 'records.json', recs)
    provenance('c', lock, t0, n_classes=int(len(sh)), n_stand=int(sh.stands.sum()), n_near=int(sh.near_tie.sum()))
    log(f'E201 step C: {len(sh)} classes, {int(sh.stands.sum())} stand, {int(sh.near_tie.sum())} near-ties '
        f'({time.time() - t0:.0f} s)')
    return sh


def part_score(log=print) -> dict:
    """The letters (classes.json, `outcome_letters`): (z) alone where step 0 fails; else from class_shares.csv, with
    the near-ties, the classes not read through the flies and the less exact settings beside."""
    lock = require_lock()
    t0 = time.time()
    s0 = _read_json(results_dir() / 'step0.json')
    base = dict(lock_sha256=lock['sha256'], time=X._now(), host=X._host(), **X._commits())
    if not s0.get('identity'):
        rec = dict(base, outcome=outcome_letters(False, None), step0=s0)
        X._write_json(results_dir() / 'classes.json', rec)
        provenance('score', lock, t0, outcome='z')
        log('E201 score: (z), the identity fails; it stops')
        return rec
    require_step0()
    sh = pd.read_csv(results_dir() / 'class_shares.csv')
    oc = outcome_letters(True, sh)
    cols = ['setting', 'kind', 'cls_scored', 'read_as', 'share_scored', 'at_threshold', 'less_exact']
    st = sh[sh.read_as.isin(READ_STANDS)]
    rec = dict(base, outcome=oc, step0=dict(identity=True, shares=s0['shares'], path_exact=s0['path_exact'],
                                            less_exact=s0.get('less_exact')),
               stands=st[st.stands.astype(bool)][cols].to_dict('records'),
               near_ties=st[st.near_tie.astype(bool)][cols].to_dict('records'),
               not_read_through=sh[sh.read_as == 'not read through the flies'][
                   ['setting', 'kind', 'cls_scored', 'cls_split', 'share_scored']].to_dict('records'),
               fixed=sh[sh.read_as == 'fixed'][['setting', 'kind', 'cls_scored']].to_dict('records'),
               share_line=("A share is the fraction of E143's 1000 resamples of the flies on which the class by E182's "
                           "shortcut (every model read once against the drawn flies) is the class as scored."),
               concentrations=H.APPROX_CONC_NOTE)
    X._write_json(results_dir() / 'classes.json', rec)
    provenance('score', lock, t0, outcome=oc['letter'], beside=oc['beside'])
    log(f"E201 score: outcome ({oc['letter']}), beside {oc['beside']}; {oc['e202_step0']}")
    return rec


def _md(df: pd.DataFrame, digits: int = 3) -> str:
    return _M()._md(df, digits)


def part_writeup(log=print) -> dict:
    """The note's tables from the parts' files (writeup.json, results_tables.md): the letters; the three "megamat only"
    at 3141 with their shares at each bar; the falls; the panel costs of the settings at 3141 and of the setting that
    holds under both pulses; the twins; the near-ties."""
    lock = require_lock()
    t0 = time.time()
    cl = _read_json(results_dir() / 'classes.json')
    s0 = _read_json(results_dir() / 'step0.json')
    o = cl['outcome']
    out = ['# E201 results tables', '',
           f"From the parts of {X._now()} ({X._host()}). Strength by odor in one-fly units (lower is better), megamat on "
           "T, each model read once against all the flies (E182's reading); a resample changes only the flies' mean "
           'view.', '', cl.get('share_line', ''), '',
           f"Outcome: ({o['letter']}); beside: {', '.join(o['beside']) or 'none'}.", '']
    s0t = pd.read_csv(results_dir() / 'step0_shares.csv')
    out += ['## Step 0, the identity', '', _md(s0t), '',
            f"The read path against all the flies: {s0.get('path_rows')} values, largest difference "
            f"{s0.get('path_max_abs_diff')}; exact: {s0.get('path_exact')}.", '']
    rec = dict(lock_sha256=lock['sha256'], time=X._now(), host=X._host(), **X._commits(), outcome=o,
               step0=dict(identity=s0.get('identity'), shares=s0.get('shares'), rows=s0.get('rows'),
                          path_exact=s0.get('path_exact'), path_max_abs_diff=s0.get('path_max_abs_diff'),
                          less_exact=s0.get('less_exact'), shortcut_max_abs_diff=s0.get('shortcut_max_abs_diff')))
    if o['letter'] != 'z':
        sh = pd.read_csv(results_dir() / 'class_shares.csv')
        fr = pd.read_csv(results_dir() / 'falls.csv')
        fj = pd.read_csv(results_dir() / 'falls_joint.csv')
        pc = pd.read_csv(results_dir() / 'panel_costs.csv')
        tw = pd.read_csv(results_dir() / 'twins.csv')
        to = pd.read_csv(results_dir() / 'turns_on.csv')
        cols = ['setting', 'kind', 'cls_scored', 'read_as', 'cls_split', 'cls_all_flies', 'share_scored', 'stands',
                'near_tie', 'at_threshold', 'less_exact', 'panels_read', 'bar_se', 'shares']
        out += ['## The classes through the flies', '', _md(sh[cols]), '']
        m = fr[fr.own.astype(bool) | fr.setting.isin(REFERENCE_NAMES)]
        fcols = [c for c in fr.columns if c not in ('own', 'spread')]
        out += ["## Step A: megamat's falls", '', _md(m[fcols]), '', "## Step A beside: E143's joint splits", '',
                _md(fj), '']
        pk = pc[(pc.view == 'strength') & pc.against.isin(['family', 'fitted'])]
        out += ['## Step B: the held-out panels on strength by odor', '',
                _md(pk[['setting', 'against', 'panel', 'split', 'all_flies', 'lo', 'hi', 'spread', 'share_worse',
                        'share_nearer', 'n_flies', 'distinct_resamples']]), '']
        out += ['## Step C: the twins', '', _md(tw) if len(tw) else 'none', '']
        tt = to[(to.share_worse > 0) | to.worse_on_split.astype(bool)]
        out += ["## Step C beside: what each E139 class turns on (comparisons with the family worse on some resample)",
                '', _md(tt) if len(tt) else 'none', '']
        rec.update(classes=sh.to_dict('records'), falls=fr.to_dict('records'), falls_joint=fj.to_dict('records'),
                   panel_costs=pc[pc.against.isin(['family', 'fitted'])].to_dict('records'),
                   twins=tw.to_dict('records'), turns_on=to.to_dict('records'), near_ties=cl.get('near_ties'),
                   stands=cl.get('stands'),
                   not_read_through=cl.get('not_read_through'), fixed=cl.get('fixed'))
    (results_dir() / 'results_tables.md').write_text('\n'.join(out) + '\n')
    X._write_json(results_dir() / 'writeup.json', rec)
    provenance('writeup', lock, t0)
    log(f"E201 write-up tables written (outcome ({o['letter']}))")
    return rec


# ---------------------------------------------------------------------------
# CLI

PARTS = {'lock': make_lock, 'read': part_read, 'step0': part_step0, 'a': part_a, 'b': part_b, 'c': part_c,
         'score': part_score, 'writeup': part_writeup}


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=list(PARTS) + ['all'])
    a = ap.parse_args(argv)
    if a.part == 'all':
        for p in ('read', 'step0'):
            PARTS[p]()
        s0 = _read_json(results_dir() / 'step0.json')
        if not s0.get('identity'):
            part_score()
            part_writeup()
            return
        for p in ('a', 'b', 'c', 'score', 'writeup'):
            PARTS[p]()
        return
    r = PARTS[a.part]()
    if isinstance(r, pd.DataFrame):
        print(r.head(40).to_string(), flush=True)


if __name__ == '__main__':
    main()

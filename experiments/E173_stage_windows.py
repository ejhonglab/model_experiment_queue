#!/usr/bin/env python3
"""E173, the megamat stages in the flies by response window: the boutons and claws early, mid and late in the 3 s
pulse, the step from the dendrites in each window, and the saved models against each (experiment_priorities.md, E173;
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-10 11:22; moved by hal on Tom's words of
2026-12-10 11:20; claimed by atlas 2026-12-10 11:59; notes/new_directions_2026-12-10.md, with the planner's probes 1
and 2, which this replaces with committed code).

No simulation, no fit and no search: Remy's per-ROI recordings (data/remy_per_roi/, E119 part 0, and, for the onset
window, the per-frame files its source/ names), E134's populations and lock, E142's step functions and step table, and
the saved runs of E134, E135, E136, E139 and E142. Remy's bouton fly 2022-10-21 fly02 stays out, and no region is given
an identity. No reading of record changes: every window is read beside the window of record, and nothing here chooses,
gates or moves a class of record.

Definitions (the entry's; fixed in experiments/E173_lock.json before any statistic by window is read; OPEN_POINTS say
where the code chose a reading):
- the windows (`WINDOWS`, s after odor onset, closed as data_prep/remy_per_roi_data.py's): onset 0 to 0.5 (new, from
  the per-frame files), early 0.5 to 1, mid 1 to 2, late 2 to 3, Remy's 0.5 to 2.5, and of record 0.5 to 3.0 (E90's
  and the stage lock's); every window's response is its mean minus the pre-odor mean (-5 to -0.2 s) over the ROI's
  pre-odor noise SD, as the stage lock reads the window of record (`window_trials`);
- a response: above the stage's criterion of the stage lock (2 baseline-noise SDs) in every window; beside, the same
  at each window's matched response rate (`matched_criterion`);
- the step by odor and the no-step yardstick: E142's (`step_rows`, `no_step_rows`), on all flies and E136's halves;
- the PN dendrites (and the KC somata, in the models' stage error): the lab's window as the loader takes it, the same
  population in every window;
- the seven odors (`SEVEN_ODORS`): those of E142's step table, whose rate-part step from the dendrites to the boutons is
  outside zero on both halves on the window of record;
- the change over the pulse: late minus early by odor at each windowed stage, over flies resampled in pairs
  (`change_rows`);
- the saved models (`MODEL_VARIANTS`): read against each window's flies as E136 reads a half (curve, noise and
  criterion from the window's flies, references in the window's one-fly units).

Parts (CLI `--part`):
- lock: experiments/E173_lock.json and results/E173_stage_windows/lock.json, byte-identical, with the sha256 of its
  contents inside ('sha256': of the JSON without 'sha256', 'time' and 'host', E161's and E168's rule): the windows, the
  criterion, the step and its yardstick, the classes and outcomes, the sha256 of every input and OPEN_POINTS; refuses
  if any statistic of this experiment exists. Commit it first;
- identities (design item 1; after the committed lock): IDENTITIES; identity.csv, identity.json and the frames' window
  means (frames_window_means.parquet, the onset window's source). Outcome (z) if any fails;
- rulings: the planner's rulings on OPEN_POINTS (RULINGS, None until ruled), experiments/E173_rulings.json and
  results/.../rulings.json; every later part refuses without them;
- flies (design item 2), steps (3), change (4), models (5), beside (6), score (the classes and the outcome).

Outputs: <shared>/results/E173_stage_windows/ (lock.json, identity.csv, identity.json, frames_window_means.parquet,
rulings.json, part_*.csv, part_models_classes.json, classes.json, tables.md, provenance_<part>.json).

Holds (CLAUDE.md, the entry): no model is run; no olfsysm change; no input factor changed or searched; only processed
data; Remy's processed data without the bouton fly 2022-10-21 fly02; no region given a glomerulus or an identity; no
measure, yardstick, gate, class of record or reading of record changes; nothing is published.

Concentrations: megamat at 10^-3 in every recording and input used.

Usage (from the repository root, with -m; one thread or a few, under nice):
    ./venv/bin/python -u -m experiments.E173_stage_windows --part lock      # then commit experiments/E173_lock.json
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E173_stage_windows \\
        --part identities
    ./venv/bin/python -u -m experiments.E173_stage_windows --part rulings   # once ruled; then commit
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E173_stage_windows \\
        --part flies|steps|change|models|beside|score
"""
from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import socket
import time
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E173_stage_windows'
SCRIPT = 'experiments/E173_stage_windows.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E173_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E173_rulings.json'
IDENTITY_JSON = 'identity.json'
FRAMES_TABLE = 'frames_window_means.parquet'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-10 11:22'
ENTRY = ("experiment_priorities.md item E173 (planned by a Fable subagent, claude-fable-5-2, spawned from viki "
         "2026-12-10 11:22; moved by hal on Tom's words of 2026-12-10 11:20; claimed by atlas 2026-12-10 11:59)")
NOTE = 'notes/new_directions_2026-12-10.md'
PANEL = 'megamat'
COHORT = 'wild_type'
# test hooks: {'results': ..., 'local': ...} replace the folders
DIRS: Dict[str, Path] = {}

# ---------------------------------------------------------------------------
# the definitions

# the windows (s after odor onset, closed, as data_prep/remy_per_roi_data.py's), in the entry's order
WINDOWS: Dict[str, Tuple[float, float]] = {
    'onset': (0.0, 0.5), 'early': (0.5, 1.0), 'mid': (1.0, 2.0), 'late': (2.0, 3.0), 'remy': (0.5, 2.5),
    'record': (0.5, 3.0)}
RECORD = 'record'
EARLY, LATE = 'early', 'late'
# the windows' columns in data/remy_per_roi/window_means.parquet ('onset' is not there: the per-frame files)
PARQUET_WINDOW: Dict[str, str] = {'early': 'early', 'mid': 'mid', 'late': 'late', 'remy': 'remy', 'record': 'e90'}
FRAME_WINDOWS: Tuple[str, ...] = ('onset',)
PRE = 'pre'
PRE_WINDOW: Tuple[float, float] = (-5.0, -0.2)
FRAME_GRID: Tuple[float, float, float] = (-5.0, 19.8, 0.2)
WINDOW_STAGES: Tuple[str, ...] = ('pn_bouton', 'kc_claw')
ROI_STAGE: Dict[str, str] = {'pn_bouton': 'bouton', 'kc_claw': 'claw'}
NOISE_VAR: Dict[str, str] = {'bouton': 'F', 'claw': 'Fc'}
LOSS_STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
STEP_STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw')
CRITERION = 2.0                      # the stage lock's criterion of the boutons and claws (checked against it)
CRITERIA: Tuple[str, ...] = ('stage', 'matched')
CRITERION_DECIMALS = 4               # the matched criterion rounded as data_prep's CRITERION_SEARCH
STEP_PARTS: Tuple[str, ...] = ('strength/rate', 'strength/mean')
PART_KEY: Dict[str, str] = {'strength/rate': 'rate', 'strength/mean': 'mean'}
FLY_SETS: Tuple[str, ...] = ('all', 'fit', 'held')
HALVES: Tuple[str, ...] = ('fit', 'held')
STEPS: Tuple[Tuple[str, str], ...] = (('pn_dendrite', 'pn_bouton'), ('pn_bouton', 'kc_claw'))
# the seven odors of E142's step table (rate part, the step from the dendrites to the boutons outside zero on both
# halves on the window of record; checked against flies_steps_summary.csv)
SEVEN_ODORS: Tuple[str, ...] = ('IaA', 'pa', 'ep', 't2h', '1-6ol', 'benz', 'va')
CLASS_PART = 'strength/rate'
STEP_GROWS_FACTOR = 1.5              # late >= early + half the early value
NEARER_MARGIN = 0.030                # "twice the stage's spread" (the family's bouton spread, 0.015, doubled)
CHANGE_N_BOOT = 1000
CHANGE_CI = 0.9
CHANGE_SEED = 0
FLOOR_N_BOOT = 1000                  # E134's flies_views
FLOOR_SEED = 0
FLOOR_CI = 0.9
IDENTITY_TOL = 1e-9
PROBE_TOL = 0.005                    # probe 2's numbers are given to two decimals
SAME_FLY_WINDOWS: Dict[str, Tuple[float, float]] = {'record': (0.5, 3.0), 'soma_window': (2.0, 8.0)}
SAME_FLY_KEY = ('kc_soma', 'megamat', 'same_fly')

# probe 2 (notes/new_directions_2026-12-10.md), as quoted: row -> {window: value}
PROBE2: Dict[str, Dict[str, float]] = {
    'pn_bouton/response_rate': {'early': 0.40, 'mid': 0.34, 'late': 0.27, 'record': 0.32},
    'pn_bouton/spread': {'early': 0.29, 'mid': 0.34, 'late': 0.40, 'record': 0.36},
    'pn_bouton/step7': {'early': 0.30, 'mid': 0.38, 'late': 0.47, 'record': 0.40},
    'pn_bouton/r_dendrites': {'early': 0.74, 'mid': 0.66, 'late': 0.57, 'record': 0.64},
    'pn_bouton/a1_crude': {'early': 1.12, 'mid': 1.04, 'late': 1.12, 'record': 1.08},
    'kc_claw/response_rate': {'early': 0.40, 'mid': 0.30, 'late': 0.20, 'record': 0.27},
    'kc_claw/spread': {'early': 0.12, 'mid': 0.14, 'late': 0.23, 'record': 0.17},
    'kc_claw/a1_crude': {'early': 0.75, 'mid': 0.78, 'late': 0.92, 'record': 0.78},
}
PROBE2_WINDOWS: Tuple[str, ...] = ('early', 'mid', 'late', 'record')
# the entries of record the probe returned on the window of record: (stage, odor) -> value
PROBE2_RECORD_ENTRIES: Dict[Tuple[str, str], float] = {
    ('pn_bouton', 'IaA'): 1.48, ('pn_bouton', 'va'): 0.39, ('kc_claw', '2h'): 1.45, ('kc_claw', 'benz'): 0.74}
PROBE2_DEFINITIONS: Dict[str, str] = {
    'response_rate': "the mean over the stage's flies of each fly's response rate over all its units and the 17 odors "
                     "(data_prep's fly_rate) at the stage's criterion",
    'spread': "the SD over the 17 odors (ddof 0) of the flies' mean strength/rate entries (population_fit's mean view)",
    'step7': "the root mean square over SEVEN_ODORS of the boutons' mean strength/rate entry minus the dendrites', all "
             "flies",
    'r_dendrites': "Pearson r over the 17 odors between the flies' mean response rates per odor (each odor's fraction "
                   "of units responding, averaged over flies) at the boutons and at the dendrites; beside, the same on "
                   "the strength/rate entries ('r_dendrites_entries')",
    'a1_crude': "the root mean square over the 17 odors of the fitted model's saved strength/rate entries (E142's "
                "models_entries.csv: group A1, fly set 'all', row 'common', read against the record's flies) minus "
                "the window's flies' mean entries, over the window's one-fly unit of that part (population_fit's: the "
                "root mean square of one fly against the mean of the others)",
}

# the saved models of design item 5: group -> (E136's scorer name, wirings, source, what); the second list is read for
# E142 step 1's class "APL at the boutons hides the step" only
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
FAMILY = 'family'
A1 = 'A1'
F1000 = 'F_inhadd1000'
MODEL_VARIANTS: Dict[str, Tuple[str, Tuple[str, ...], str, str]] = {
    'family_held': (FAMILY, WIRINGS, 'E134', "the family held at the megamat flies' 0.0915 (E134's step 3)"),
    'F_inhadd1000': (F1000, WIRINGS, 'E139', "the family's calyx at the additive term 1000 (E139)"),
    'A1': (A1, T_WIRINGS, 'E136', "the fitted model (E136's A1, its megamat reads on T)"),
    'e135_imposed': ('E135_imposed', WIRINGS, 'E135', "E135's recorded dendrites imposed at the family's calyx"),
    'e135_imposed_glom_perm': ('E135_imposed_glom_perm', WIRINGS, 'E135', 'its glomeruli permuted'),
    'e135_imposed_odor_perm': ('E135_imposed_odor_perm', WIRINGS, 'E135', 'its odors permuted'),
    'a1stage_imposed': ('E142_a1stage_imposed', WIRINGS, 'E142',
                        "E142 step 1's recorded dendrites imposed on A1's own PN stage, A1's calyx"),
    'a1stage_imposed_glom_perm': ('E142_a1stage_imposed_glom_perm', WIRINGS, 'E142', 'its glomeruli permuted'),
    'a1stage_imposed_odor_perm': ('E142_a1stage_imposed_odor_perm', WIRINGS, 'E142', 'its odors permuted'),
}
CLASS_ONLY_VARIANTS: Dict[str, Tuple[str, Tuple[str, ...], str, str]] = {
    'imposed_aplpn': ('E142_imposed_aplpn', WIRINGS, 'E142', "E142 step 1's APL->bouton at x0.155 (its class only)"),
    'imposed_aplpn_none': ('E142_imposed_aplpn_none', WIRINGS, 'E142', "E142 step 1's APL->bouton at none"),
}
MODEL_HALVES: Tuple[str, ...] = ('held', 'fit', 'all')
# the classes read again per window: name -> (source, the record's name of the class)
CLASS_READS: Dict[str, Tuple[str, str]] = {
    'E136:A1': ('E136', A1), 'E139:F_inhadd1000': ('E139', F1000),
    'E142:dendrites_carry': ('E142', 'dendrites_carry'), 'E142:apl_hides_step': ('E142', 'apl_hides_step')}

CLASSES: Dict[str, dict] = {
    'step_grows': dict(
        name='the step grows within the pulse',
        rule="the root mean square over the seven odors of the step from the PN dendrites to the PN boutons (the "
             "rate part, the flies' mean entries; E142's step table) is larger late than early by half the early "
             "value or more (late >= 1.5 x early), on both halves of the bouton flies (E136's halves; each half's "
             "step pairs the dendrites' half of the same name, as E142's step table does)",
        odors=list(SEVEN_ODORS), part=CLASS_PART, factor=STEP_GROWS_FACTOR, sets=list(HALVES),
        beside=["the same on all flies", "both parts' root mean square",
                "all seven dendrite flies against each bouton half"]),
    'window_nearer': dict(
        name='a window brings the models nearer',
        rule="the fitted model's (E136's A1, its four T wirings) bouton error (the strength view, the mean over T of "
             "each wiring's error against the half's mean views in all the window's flies' one-fly units) is lower in "
             "a window than on the window of record by more than NEARER_MARGIN (0.030, twice the stage's spread), "
             "against both halves; any window other than the record",
        margin=NEARER_MARGIN, model=A1, wirings=list(T_WIRINGS), halves=list(HALVES),
        beside=["the wirings' mean views ('common')", "twice the family's bouton spread in the window"]),
    'dendrites_carry_in_window': dict(
        name='the dendrites carry in a window',
        rule="E142 step 1's class 'the dendrites carry under the calyx that holds' (as amended; classify_step1) read "
             "against a window's flies: the boutons' and claws' errors of the window, the dendrites and somata as "
             "recorded, the holds and realism flags of record"),
    'class_turns': dict(
        name='a class turns with the window',
        rule="any of CLASS_READS (E136's class of A1, E139's of F_inhadd1000, E142 step 1's two classes) read with the "
             "window's bouton and claw errors differs from the same class read on the window of record (which must "
             "be the class of record)",
        classes=list(CLASS_READS)),
}
OUTCOMES: Dict[str, str] = {
    'z': 'an identity fails: it stops',
    'a': "the step grows, and a window brings the models nearer: the bouton stage's reading goes to Tom and Yang, with "
         "megamat's stage error under each window; the reading of record stays until their word",
    'b': "the step grows, and no window does: the flies' re-ordering is partly made during the pulse, and the boutons' "
         "error stays; E175 reads the model's own change over the pulse against design item 4",
    'c': 'the step does not grow on both halves: time is closed for the bouton step, and E175 keeps the window of '
         'record only',
    'd': 'a class turns with the window: it is reported, and nothing changes',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
BESIDE: Tuple[str, ...] = ('d',)
CHANCES: Dict[str, str] = {'z': '1 in 20', 'a': '1 in 6', 'b': '1 in 2', 'c': '1 in 4', 'd': '1 in 5'}

IDENTITIES: Dict[str, str] = {
    '1_frames': "every window but onset, and the pre-odor window, from the per-frame files returns "
                "window_means.parquet's ('e90' the window of record), and their noise SDs noise_sd.parquet's, for "
                "every analyzed fly",
    '2_populations': "the boutons and claws on the window of record return E134's populations (the locked parquet "
                     "files: flies, units, trial means and single trials)",
    '3_references': "the bouton and claw references on the window of record return E134's flies_views.csv (one-fly "
                    "units, floors with their 90 % range, each fly against the others) and E136's half references "
                    "(mean views and one-fly units, both halves)",
    '4_step_table': "E142's step table returns from the window of record: flies_steps.csv, flies_steps_summary.csv and "
                    "no_step_entries.csv, and the seven odors are its rate part's outside zero on both halves",
    '5_models': "the saved models on the window of record return their saved scores (E136's and E139's "
                "score_megamat.csv, E142's score_step1_megamat.csv; each wiring's four stage errors against the "
                "held-out half), and CLASS_READS read on it return the classes of record",
    '6_same_fly': "the same fly's somata over 0.5 to 3 s from its suite2p frames, on megamat's footing, return E134's "
                  "same-fly soma population",
    '7_probe2': "probe 2's numbers (PROBE2) and the entries of record it quotes are reproduced to two decimals",
}

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='P1', point='the onset window\'s frames',
         chosen='closed, 0 to 0.5 s: the frames at 0.0, 0.2 and 0.4 s',
         why="every window of data_prep/remy_per_roi_data.py is closed; the 0.0 s frame is the last of Remy's "
             "baseline median (-5 to 0 s) and is left out of the pre-odor window; (0, 0.5] (0.2 and 0.4 s) is the "
             "other reading"),
    dict(id='P2', point='frames shared by neighbouring windows',
         chosen='kept: 1.0 s is in early and mid, 2.0 s in mid and late, as window_means.parquet holds them',
         why='the windows of record are the parquet\'s closed windows; half-open windows would re-reduce them'),
    dict(id='P3', point='the pre-odor level and the noise unit',
         chosen='the same in every window: the mean over -5 to -0.2 s and the SD of those frames (each trial\'s mean '
                'removed), the stage lock\'s',
         why='the unit of a response does not change with the window read'),
    dict(id='P4', point='the matched response rate (beside)',
         chosen="per window and stage, the criterion at which the mean over flies of each fly's response rate (all "
                "units, 17 odors) equals the window of record's at 2.0 (data_prep's criterion_at_rate: geometric "
                "bisection on [0.1, 100], 60 steps), rounded to 4 decimals; the window of record keeps 2.0",
         why="the rule that set the megamat somata's level; per odor or pooled over units would be other readings"),
    dict(id='P5', point='the PN dendrites and KC somata',
         chosen="not windowed: the lab's window as the loader takes it (dendrites) and the stage lock's (somata), the "
                "same population in every window",
         why='the entry: "the lab\'s window ... as the loader takes it, recorded and not changed"'),
    dict(id='P6', point='the step on halves',
         chosen="E142's pairing: each stage split alone by E136's split_names, a half's step pairing the dendrites' "
                "half with the boutons' half of the same name (fit with fit, held with held)",
         why="design item 3 reads the steps on E136's halves as E142's step table does; all seven dendrite flies "
             "against each bouton half is given beside"),
    dict(id='P7', point="the class's step",
         chosen="the rate part (probe 2's) over SEVEN_ODORS, fixed from the window of record and not re-chosen per "
                "window; late >= 1.5 x early on each half ('by half the early value or more' read as or more)",
         why="the entry names the seven odors of E142's step table; both parts' root mean square are given beside"),
    dict(id='P8', point="'a window brings the models nearer'",
         chosen="A1 on T; the mean over T of each wiring's bouton error against the half (E136's compare 'arm' value); "
                "lower than on the record by more than 0.030 against 'fit' and 'held'; any window but the record, "
                "onset and Remy's included; the model read again against each window's flies (curve, noise, "
                "criterion), not probe 2's crude reading of saved entries",
         why="the error of E136's classes; the probe's crude reading is reproduced in identity 7 only"),
    dict(id='P9', point="probe 2's correlation with the dendrites",
         chosen="Pearson r over the 17 odors of the flies' mean response rates per odor (the fraction of units, "
                "averaged over flies): 0.645 on the window of record, quoted 0.64; on the strength/rate entries it "
                "is 0.646 (0.65), given beside",
         why='the reading that returns the quoted record value; the identity reads it'),
    dict(id='P10', point="probe 2's crude one-fly unit",
         chosen="the window's flies' one-fly unit of the rate part (population_fit's), A1's saved entries (E142's "
                "models_entries.csv, 'common', against all flies) not read again per window",
         why="returns the quoted 1.08 and 0.78 on the record ('common' and the mean over wirings agree to two "
             "decimals)"),
    dict(id='P11', point='the classes read per window',
         chosen="E136's class of A1, E139's of F_inhadd1000 (E142 step 0's reclass) and E142 step 1's two classes "
                "(classify_step1, as amended), with the boutons' and claws' errors of the window and the dendrites and "
                "somata as recorded; held-out panels, guard, realism, holds and bounds kept from the records; spreads "
                "the family's eight wirings in the window; E136's other arms and E139's other variants not read",
         why="the classes of the groups the entry names; the other arms' classes are not in its design"),
    dict(id='P12', point="the models at the matched rate",
         chosen="read beside the stage's criterion: the flies' criterion and the noise from the window's flies at "
                "the matched level, the curve set on the pooled values as always",
         why='the entry puts the matched rate beside every reading'),
    dict(id='P13', point='the change over the pulse',
         chosen="late minus early of the flies' mean entries (both parts) and of the mean response rate (late over "
                "early beside); 1000 draws of flies with replacement, the same flies in both windows, seed 0, 90 %; "
                "the bouton and claw draws independent; agreement as Pearson r over the 17 odors with its interval, "
                "the odors with the same sign, and those outside zero at both stages",
         why='a description; no class rests on it'),
    dict(id='P14', point="the same fly's somata over 2 to 8 s",
         chosen="the suite2p frames cut as part 0b cuts them, the pre-odor window -5 to -0.2 s (the cut trials start "
                "at -5 s; Remy's megamat soma flies use -10 to -0.5 s), its footing factor and megamat's soma "
                "criterion of the stage lock",
         why="the frames on hand; the 0.5 to 3 s reading must return the stage lock's same-fly population"),
    dict(id='P15', point="'the two imposed-dendrite arms'",
         chosen="E135's imposed arm (the family's calyx) and E142 step 1's a1stage_imposed (A1's calyx), each with its "
                "two permuted controls, on all eight wirings; E142's imposed_aplpn and imposed_aplpn_none read for "
                "E142's class only",
         why="the two arms with permuted controls in E142's step table and step 1"),
)

HOLDS: Tuple[str, ...] = (
    'no model is run and no olfsysm change; no input factor changed or searched; no connectome table read',
    "Remy's processed data without the bouton fly 2022-10-21 fly02; no region given a glomerulus or an identity",
    'no measure, yardstick, gate, class of record or reading of record changes; every window is read beside the record',
    'megamat at 10^-3 in every recording and input used',
)

# code files whose sha256 the lock records (a change is printed, not refused)
CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E142_step0.py', 'experiments/E142_dendrite_bouton_step.py',
    'experiments/E142_imposed_calyx_runs.py', 'experiments/E136_stage_population_fit.py',
    'experiments/E134_population_baseline.py', 'experiments/E119_stages_per_roi.py',
    'data_prep/remy_per_roi_data.py', 'data_prep/stage_population_data.py', 'kcq/population_fit.py',
    'kcq/stage_readings.py')

# ---------------------------------------------------------------------------
# rulings on OPEN_POINTS (the planner's; None until ruled)

RULINGS: Optional[dict] = None
RULINGS_PLANNER: Optional[str] = None
RULINGS_NOTES: Tuple[str, ...] = ()


# ---------------------------------------------------------------------------
# paths and small helpers

def results_dir() -> Path:
    """<shared>/results/E173_stage_windows/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E173_stage_windows/[<part>/] (created)."""
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    """The lock's shared copy, results/.../lock.json."""
    return results_dir() / LOCK_NAME


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _shared(*parts: str) -> Path:
    return H.shared_dir().joinpath(*parts)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, Path):
        return str(x)
    return x


def _write_json(path: Path, obj) -> None:
    tmp = path.with_name(f'.{path.name}.{_host()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1) + '\n')
    tmp.replace(path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = results_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.tmp')
    df.to_csv(tmp, index=False)
    tmp.replace(p)
    return p


def _rel(p: Path) -> str:
    return str(p).replace(str(H.shared_dir()), '<shared>').replace(str(H.HERE), '<repo>')


def _abs(s: str) -> Path:
    return Path(s.replace('<shared>', str(H.shared_dir())).replace('<repo>', str(H.HERE)))


def _file_record(files: Mapping[str, Path]) -> dict:
    return {k: dict(path=_rel(Path(v)), bytes=Path(v).stat().st_size, sha256=_sha256_file(Path(v)))
            for k, v in files.items()}


def _rms(xs) -> float:
    xs = np.asarray(list(xs), dtype=float)
    return float(np.sqrt(np.mean(xs ** 2))) if len(xs) else np.nan


def _sd(xs) -> float:
    xs = np.asarray(list(xs), dtype=float)
    return float(np.std(xs, ddof=1)) if len(xs) > 1 else np.nan


def _D():
    from data_prep import stage_population_data as D
    return D


def _RR():
    from data_prep import remy_per_roi_data as RR
    return RR


def _P():
    from kcq import population_fit as P
    return P


def _B():
    from experiments import E134_population_baseline as B
    return B


def _E136():
    """E136's module under the adopted measure (strength by odor; E142's E136_MEASURE)."""
    from experiments import E136_stage_population_fit as E136
    E136.set_measure('strength')
    return E136


def _E142():
    from experiments import E142_dendrite_bouton_step as E142
    return E142


def _S0():
    from experiments import E142_step0 as S0
    return S0


def _S1():
    from experiments import E142_imposed_calyx_runs as S1
    return S1


def odors() -> List[str]:
    """The megamat panel's 17 odors, in panel order."""
    return list(_D().MEGAMAT_ODORS)


def frame_times() -> np.ndarray:
    """The per-frame files' frame grid (-5 to 19.8 s at 0.2 s)."""
    a, b, d = FRAME_GRID
    return np.round(np.arange(a, b + d / 2, d), 6)


def window_frames(window: Tuple[float, float], t: Optional[np.ndarray] = None) -> List[float]:
    """The frame times a closed window takes (remy_per_roi_data's `frame_mask`)."""
    t = frame_times() if t is None else np.asarray(t, dtype=float)
    return [float(x) for x in t[_RR().frame_mask(t, window)]]


# ---------------------------------------------------------------------------
# the windows: the per-frame files (the onset window) and the per-ROI table

def roi_dir() -> Path:
    return _shared('data', 'remy_per_roi')


def frame_sources() -> List[Tuple[str, str, Path]]:
    """(stage, acq, path) of every analyzed fly's per-frame file in data/remy_per_roi/source/ (the excluded bouton fly
    left out), in stage then acquisition order."""
    RR = _RR()
    acqs = RR.acquisitions(RR.source_copy_dir(roi_dir()))
    out = []
    for r in acqs.itertuples():
        if (r.stage, r.acq) in RR.EXCLUDED:
            continue
        out.append((str(r.stage), str(r.acq), Path(r.path)))
    return out


def window_table(x: np.ndarray, t: np.ndarray, windows: Mapping[str, Tuple[float, float]]) -> Dict[str, np.ndarray]:
    """{window: trials x ROIs} means of x (trials x ROIs x frames) over each closed window's frames
    (remy_per_roi_data's `window_means`)."""
    return _RR().window_means(x, t, dict(windows))


def frame_window_means(stage: str, acq: str, path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """One acquisition's per-trial ROI window means of its noise variable (F for the boutons, Fc for the claws) over
    every window of WINDOWS and the pre-odor window, from its per-frame file (xrds_bc_trials.nc), in the layout of
    window_means.parquet (stage, acq, trial, roi, odor, repeat, '<var>__<window>'); and its ROIs' pre-odor noise SDs
    (stage, acq, roi, '<var>')."""
    import xarray as xr
    RR = _RR()
    v = NOISE_VAR[stage]
    ds = xr.open_dataset(path)
    try:
        t = np.round(ds['time'].to_numpy().astype(float), 6)
        stims = [str(s) for s in ds['stim'].to_numpy()]
        rois = ds['cells'].to_numpy().astype(int)
        x = ds[v].to_numpy().astype(float)
    finally:
        ds.close()
    odors_t = [RR.odor_of_stim(s) for s in stims]
    rep = RR.trial_repeats(stims)
    wm = window_table(x, t, {**WINDOWS, PRE: PRE_WINDOW})
    noise = RR.noise_sd(x, t, PRE_WINDOW)
    n_tr = len(stims)
    idx = pd.MultiIndex.from_product([[stage], [acq], range(n_tr), rois], names=['stage', 'acq', 'trial', 'roi'])
    df = pd.DataFrame({f'{v}__{w}': a.ravel() for w, a in wm.items()}, index=idx).reset_index()
    df.insert(4, 'odor', np.repeat(odors_t, len(rois)))
    df.insert(5, 'repeat', np.repeat(rep, len(rois)))
    ns = pd.DataFrame({'stage': stage, 'acq': acq, 'roi': rois, v: noise})
    return df, ns


_PARQUET: Dict[str, pd.DataFrame] = {}


def per_roi_tables() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """window_means.parquet (the noise variables' columns of the windows and the pre-odor window only) and
    noise_sd.parquet, read once (E119's `_part0`, its checks passed)."""
    if 'wm' not in _PARQUET:
        RR = _RR()
        d = roi_dir()
        lk = json.loads((d / 'lock.json').read_text())
        if not lk['checks']['passed']:
            raise RuntimeError("data/remy_per_roi: part 0's checks did not pass")
        cols = ['stage', 'acq', 'trial', 'roi', 'odor', 'repeat']
        cols += [f'{v}__{w}' for v in sorted(set(NOISE_VAR.values())) for w in (*PARQUET_WINDOW.values(), PRE)]
        _PARQUET['wm'] = pd.read_parquet(d / 'window_means.parquet', columns=cols)
        _PARQUET['ns'] = pd.read_parquet(d / 'noise_sd.parquet')
        del RR
    return _PARQUET['wm'], _PARQUET['ns']


def frames_table_path() -> Path:
    return results_dir() / FRAMES_TABLE


def frames_table(check: bool = True) -> pd.DataFrame:
    """The frames' window means written by the identities (frames_window_means.parquet), checked against the sha256
    identity.json records for it."""
    p = frames_table_path()
    if not p.exists():
        raise RuntimeError(f'{p.name}: run --part identities first')
    if check:
        ip = results_dir() / IDENTITY_JSON
        rec = json.loads(ip.read_text()) if ip.exists() else {}
        if rec.get('frames_table_sha256') != _sha256_file(p):
            raise ValueError(f"{p.name} differs from identity.json's sha256")
    if 'frames' not in _PARQUET:
        _PARQUET['frames'] = pd.read_parquet(p)
    return _PARQUET['frames']


def window_trials(wm: pd.DataFrame, ns: pd.DataFrame, stage: str, window_col: str, pre_col: str = PRE,
                  odor_list: Optional[Sequence[str]] = None) -> Dict[str, Dict[str, np.ndarray]]:
    """Per fly (acq) of a ROI stage ('bouton' or 'claw'): 'noise' (repeats x ROIs x odors: the window mean minus the
    pre-odor mean of the stage's noise variable, over the ROI's pre-odor noise SD) and 'rois', ROIs with a zero or
    missing noise SD left out (E119's `fly_trials`, any window column)."""
    from experiments import E119_stages_per_roi as E119
    odor_list = odors() if odor_list is None else list(odor_list)
    v = NOISE_VAR[stage]
    out = {}
    for acq, sub in wm[wm.stage == stage].groupby('acq'):
        Xw, rois = E119.trials_array(sub, f'{v}__{window_col}', odor_list)
        Xp, _ = E119.trials_array(sub, f'{v}__{pre_col}', odor_list)
        sd = ns[(ns.stage == stage) & (ns.acq == acq)].set_index('roi')[v].reindex(rois).to_numpy(dtype=float)
        keep = np.isfinite(sd) & (sd > 0)
        with np.errstate(divide='ignore', invalid='ignore'):
            out[str(acq)] = dict(noise=((Xw - Xp) / sd[None, :, None])[:, keep], rois=rois[keep])
    return out


def window_long(stage: str, window: str) -> pd.DataFrame:
    """The boutons ('pn_bouton') or claws ('kc_claw') in baseline-noise units over one window, as data_prep's
    `per_roi_long` reads the window of record: long rows fly, unit (ROI), odor, repeat, value; the excluded fly out.
    The onset window's means come from the frames' table, its pre-odor mean and noise SD from the per-ROI tables."""
    D = _D()
    if window not in WINDOWS:
        raise ValueError(f'{window=}')
    st = ROI_STAGE[stage]
    wm, ns = per_roi_tables()
    if window in FRAME_WINDOWS:
        v = NOISE_VAR[st]
        fr = frames_table()
        fr = fr[fr.stage == st][['stage', 'acq', 'trial', 'roi', f'{v}__{window}']]
        wm = wm[wm.stage == st].merge(fr, on=['stage', 'acq', 'trial', 'roi'], how='left', validate='one_to_one')
        col = window
    else:
        col = PARQUET_WINDOW[window]
    rows = []
    for acq, d in window_trials(wm, ns, st, col).items():
        if any(acq == x['fly'] or x['fly'].startswith(acq) for x in D.EXCLUDED_FLIES):
            continue
        rows.append(D.long_from_trials(acq, d['rois'].astype(str), odors(), d['noise']))
    return pd.concat(rows, ignore_index=True)


_POPS: Dict[Tuple[str, str, Optional[float]], object] = {}


def stage_spec(stage: str) -> dict:
    """The stage lock's entry of a megamat wild-type population (E134's committed lock)."""
    D = _D()
    return D.read_lock()['populations'][D.pop_name((stage, PANEL, COHORT))]


def window_population(stage: str, window: str, criterion: Optional[float] = None):
    """The recorded population of a windowed stage over one window (data_prep's `Population`, with single trials):
    the stage lock's units, criterion (or `criterion`), recording site, exclusions and notes, its window the window's.
    Cached."""
    key = (stage, window, None if criterion is None else float(criterion))
    if key not in _POPS:
        D = _D()
        L = stage_spec(stage)
        crit = float(L['criterion']) if criterion is None else float(criterion)
        spec = dict(units=L['units'], criterion=crit, window={'response': WINDOWS[window], 'pre': PRE_WINDOW},
                    notes=list(L['notes']) + [f"E173: the window '{window}' {WINDOWS[window]} s"],
                    recording_site=L['recording_site'])
        _POPS[key] = D.population_from_long((stage, PANEL, COHORT), window_long(stage, window), trials=True,
                                            spec=spec, exclusions=L['exclusions'])
    return _POPS[key]


def recorded_population(stage: str):
    """A stage that is not windowed (the PN dendrites, the KC somata): the stage lock's population with its trials
    (atlas's `fly_side`, as E136's Flies loads it)."""
    from kcq import stage_readings as R
    key = (stage, 'record', None)
    if key not in _POPS:
        _POPS[key] = R.fly_side(stage, PANEL, 'on')
    return _POPS[key]


def window_full(window: str, stages: Sequence[str] = LOSS_STAGES, criterion: str = 'stage') -> Dict[str, object]:
    """Per stage, the population E136's `Flies` reads (its `full`): the window's for the boutons and claws (at the
    stage's criterion or the window's matched one), the recorded one for the PN dendrites and KC somata."""
    out = {}
    for st in stages:
        if st in WINDOW_STAGES:
            c = None if criterion == 'stage' else matched_criterion(window, st)
            out[st] = window_population(st, window, c)
        else:
            out[st] = recorded_population(st)
    return out


def fly_pops(pop) -> List:
    """hal's per-fly populations of a recorded population (E134's `fly_side_read`)."""
    return _B().fly_side_read(pop)[0]


def edges():
    return _B().breadth_edges(len(odors()))


def criterion_at_rate(tables: Sequence[pd.DataFrame], target: float) -> float:
    """data_prep's `criterion_at_rate`, rounded to CRITERION_DECIMALS."""
    return round(float(_D().criterion_at_rate(tables, target)), CRITERION_DECIMALS)


def mean_fly_rate(pop, criterion: Optional[float] = None) -> float:
    """The mean over a population's flies of each fly's response rate (data_prep's `fly_rate`)."""
    D = _D()
    c = pop.criterion if criterion is None else criterion
    return float(np.mean([D.fly_rate(pop.tables[f], c) for f in pop.flies]))


_MATCHED: Dict[Tuple[str, str], float] = {}


def matched_criterion(window: str, stage: str) -> float:
    """The criterion at which the window's flies have the window of record's response rate at the stage's criterion
    (OPEN_POINTS P4); the window of record keeps the stage's criterion."""
    if window == RECORD:
        return float(stage_spec(stage)['criterion'])
    key = (window, stage)
    if key not in _MATCHED:
        target = mean_fly_rate(window_population(stage, RECORD))
        p = window_population(stage, window)
        _MATCHED[key] = criterion_at_rate([p.tables[f] for f in p.flies], target)
    return _MATCHED[key]


def flies_for(window: str, half: Optional[str], stages: Sequence[str], views='measure', criterion: str = 'stage'):
    """E136's `Flies` of a half (None: all flies) over a window's populations (`window_full`)."""
    E136 = _E136()
    return E136.Flies(half, stages, views=views, full=window_full(window, stages, criterion))


# ---------------------------------------------------------------------------
# pure functions (tested on planted values)

def fly_rates_by_odor(pop, odor_list: Sequence[str], criterion: Optional[float] = None) -> pd.DataFrame:
    """Flies x odors: each fly's fraction of units responding to each odor (above the criterion; NaN not counted)."""
    c = pop.criterion if criterion is None else criterion
    rows = {}
    for f in pop.flies:
        t = pop.tables[f].reindex(columns=list(odor_list)).astype(float)
        rows[f] = (t > c).astype(float).where(t.notna()).mean(axis=0)
    return pd.DataFrame(rows).T


def step7_rms(down: pd.Series, up: pd.Series, odor_list: Sequence[str] = SEVEN_ODORS) -> float:
    """The root mean square over `odor_list` of the downstream entries minus the upstream ones."""
    o = list(odor_list)
    return _rms((down.reindex(o) - up.reindex(o)).to_numpy(dtype=float))


def spread(entries: pd.Series) -> float:
    """The SD over the odors (ddof 0) of a set of entries."""
    return float(np.std(entries.to_numpy(dtype=float), ddof=0))


def pearson(a: pd.Series, b: pd.Series) -> float:
    """Pearson r over the entries both have."""
    idx = [i for i in a.index if i in set(b.index)]
    x, y = a.reindex(idx).to_numpy(dtype=float), b.reindex(idx).to_numpy(dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    return float(np.corrcoef(x[ok], y[ok])[0, 1]) if ok.sum() > 2 else np.nan


def crude_error(model: pd.Series, flies_mean: pd.Series, unit: float) -> float:
    """The root mean square over the odors of the model's entries minus the flies' mean entries, over a one-fly unit
    (probe 2's crude reading)."""
    o = list(flies_mean.index)
    d = model.reindex(o).to_numpy(dtype=float) - flies_mean.to_numpy(dtype=float)
    return float(np.sqrt(np.nanmean(d ** 2)) / unit)


def probe_ok(quoted: float, got: float, tol: float = PROBE_TOL) -> bool:
    """A probe number reproduced: `got` rounded to two decimals within `tol` of `quoted`."""
    return bool(np.isfinite(got) and abs(round(float(got), 2) - float(quoted)) <= tol + 1e-12)


def step_grows(early: float, late: float, factor: float = STEP_GROWS_FACTOR) -> bool:
    """'The step grows' on one set: late >= factor x early (both finite)."""
    return bool(np.isfinite(early) and np.isfinite(late) and late >= factor * early)


def step_grows_class(step7: pd.DataFrame, part: str = 'rate', sets: Sequence[str] = HALVES) -> dict:
    """The class on step7 rows (window, fly_set, part, rms; criterion 'stage'): per set early, late, their ratio and
    whether it grows; holds when it grows on every set of `sets`."""
    x = step7[(step7.part == part)]
    per = {}
    for s in sets:
        y = x[x.fly_set == s].set_index('window').rms
        e, l = float(y.get(EARLY, np.nan)), float(y.get(LATE, np.nan))
        per[s] = dict(early=e, late=l, ratio=(l / e if e else np.nan), grows=step_grows(e, l))
    return dict(holds=bool(per and all(v['grows'] for v in per.values())), sets=per, part=part,
                factor=STEP_GROWS_FACTOR)


def window_nearer_class(a1: Mapping[str, Mapping[str, float]], margin: float = NEARER_MARGIN,
                        halves: Sequence[str] = HALVES) -> dict:
    """'A window brings the models nearer' from A1's bouton errors (`a1[window][half]`, the mean over T): per window
    other than the record, the fall from the record on each half and whether it exceeds `margin` on all of them."""
    rec = a1[RECORD]
    per = {}
    for w, v in a1.items():
        if w == RECORD:
            continue
        falls = {h: float(rec[h] - v[h]) for h in halves}
        per[w] = dict(falls=falls, nearer=bool(all(np.isfinite(f) and f > margin for f in falls.values())))
    nearer = [w for w, v in per.items() if v['nearer']]
    return dict(holds=bool(nearer), windows=nearer, per_window=per, margin=margin)


def class_turns(classes: Mapping[str, Mapping[str, str]]) -> dict:
    """'A class turns with the window' from each window's class names (`classes[window][class]`): the classes whose
    name differs from the record's, per window."""
    rec = classes[RECORD]
    turns = {w: [k for k, c in v.items() if c != rec.get(k)] for w, v in classes.items() if w != RECORD}
    turns = {w: v for w, v in turns.items() if v}
    return dict(holds=bool(turns), turns=turns)


def outcome(identities_passed: bool, grows: bool, nearer: bool, turns: bool) -> dict:
    """The first of (z), (a), (b), (c) that applies; (d) beside."""
    if not identities_passed:
        first = 'z'
    elif grows and nearer:
        first = 'a'
    elif grows:
        first = 'b'
    else:
        first = 'c'
    beside = ['d'] if (identities_passed and turns) else []
    return dict(outcome=first, text=OUTCOMES[first], beside=beside, beside_text=[OUTCOMES[b] for b in beside])


def paired_change(early: np.ndarray, late: np.ndarray, n_boot: int = CHANGE_N_BOOT, ci: float = CHANGE_CI,
                  seed: int = CHANGE_SEED, draws: Optional[np.ndarray] = None) -> Dict[str, np.ndarray]:
    """The change late minus early of the flies' mean entries (flies x entries, the same flies in both), with a `ci`
    interval over `n_boot` draws of flies with replacement (the same draw in both windows): 'change', 'lo', 'hi',
    'draws' (n_boot x entries)."""
    E, L = np.asarray(early, dtype=float), np.asarray(late, dtype=float)
    n = E.shape[0]
    if draws is None:
        draws = np.random.default_rng(seed).integers(0, n, size=(n_boot, n))
    P = _P()
    ch = P._nanmean_rows(L) - P._nanmean_rows(E)
    B = P._nanmean_rows(L[draws]) - P._nanmean_rows(E[draws])
    q = ((1 - ci) / 2, 1 - (1 - ci) / 2)
    return dict(change=ch, lo=np.nanquantile(B, q[0], axis=0), hi=np.nanquantile(B, q[1], axis=0), draws=B)


def outside_zero(lo: float, hi: float) -> int:
    """1 above zero, -1 below, 0 where the interval holds zero."""
    return 1 if lo > 0 else (-1 if hi < 0 else 0)


# ---------------------------------------------------------------------------
# readings on the flies

def reference(pops: Sequence, parts: Optional[Sequence[str]] = None):
    """hal's FlyReference of flies on the 17 odors and the stage lock's breadth bins."""
    return _P().fly_reference(list(pops), odors(), edges(), parts)


def view_rows(pops: Sequence, n_boot: int = FLOOR_N_BOOT, seed: int = FLOOR_SEED) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """One population's views as E134's flies_views.csv reads them (`E134_flies.population_rows`): per part, view and
    population error the one-fly unit (parts), the floor's mean and 90 % range, the flies against the others (mean,
    min, max, and the most atypical fly); and the leave-one-out rows."""
    P = _P()
    ref = reference(pops)
    fl = P.floor(ref, n_boot=n_boot, seed=seed)
    loo = P.leave_one_out(None, ref=ref)
    rows = []
    q = ((1 - FLOOR_CI) / 2, 1 - (1 - FLOOR_CI) / 2)
    for col in fl.columns:
        if col == 'n_missing':
            continue
        level = 'part' if col.startswith('part_') else ('view' if col.startswith('view_') else 'population')
        name = col[5:] if level in ('part', 'view') else col
        unit = ref.one_fly.get(name.replace('_', '/', 1), np.nan) if level == 'part' else np.nan
        lo, hi = (float(np.nanquantile(fl[col], q[0])), float(np.nanquantile(fl[col], q[1]))) \
            if fl[col].notna().any() else (np.nan, np.nan)
        x = loo[col]
        rows.append(dict(level=level, name=name, one_fly_unit=unit, floor=float(fl[col].mean()), floor_lo=lo,
                         floor_hi=hi, loo_mean=float(x.mean()), loo_min=float(x.min()), loo_max=float(x.max()),
                         most_atypical=(str(x.idxmax()) if x.notna().any() else ''), n_flies=len(pops)))
    return pd.DataFrame(rows), loo.rename_axis('fly').reset_index()


def entry_rows(pops: Sequence) -> pd.DataFrame:
    """Per odor and strength part, the flies' mean entry, its range over flies and the number of flies."""
    ref = reference(pops, STEP_PARTS)
    rows = []
    for p in STEP_PARTS:
        df = ref.parts[p]
        for o in odors():
            rows.append(dict(part=PART_KEY[p], odor=o, mean=float(ref.mean[p][o]), min=float(df[o].min()),
                             max=float(df[o].max()), n_flies=int(df[o].notna().sum())))
    return pd.DataFrame(rows)


def set_pops(window: str, stage: str, fly_set: str, criterion: str = 'stage') -> List:
    """The flies of one stage in one fly set ('all', or E136's half of that stage's flies) over a window."""
    pop = window_full(window, [stage], criterion)[stage]
    fp = fly_pops(pop)
    if fly_set == 'all':
        return fp
    keep = set(_E136().split_names(pop)[fly_set])
    return [p for p in fp if p.name in keep]


def step_rows(window: str, criterion: str = 'stage') -> pd.DataFrame:
    """E142's step table (`E142_step0.flies_steps`) over a window: per step, fly set, part and odor the flies' mean
    entries up and down, the change and its interval (hal's `step_interval`, E142's resamples, seed and interval) and
    whether it is outside zero."""
    P = _P()
    E142 = _E142()
    od, ed = odors(), edges()
    rows = []
    for up, down in STEPS:
        for s in FLY_SETS:
            U, D_ = set_pops(window, up, s, criterion), set_pops(window, down, s, criterion)
            iv = P.step_interval(U, D_, od, ed, E142.STEP_N_BOOT, E142.STEP_CI, E142.STEP_SEED, parts=list(STEP_PARTS))
            mu = P.fly_reference(U, od, ed, list(STEP_PARTS)).mean
            md = P.fly_reference(D_, od, ed, list(STEP_PARTS)).mean
            for p, df in iv.items():
                for o, r in df.iterrows():
                    rows.append(dict(step=f'{up}->{down}', upstream=up, downstream=down, fly_set=s, n_up=len(U),
                                     n_down=len(D_), part=PART_KEY[p], odor=o, up=float(mu[p][o]),
                                     down=float(md[p][o]), change=float(r.change), lo=float(r.lo), hi=float(r.hi),
                                     outside=outside_zero(float(r.lo), float(r.hi))))
    return pd.DataFrame(rows)


def step_summary(steps: pd.DataFrame) -> pd.DataFrame:
    """Per step, part and odor: outside zero on all flies, on each half and on both halves (E142's
    flies_steps_summary.csv)."""
    summ = []
    for (step, part, odor), x in steps.groupby(['step', 'part', 'odor'], sort=False):
        o = x.set_index('fly_set')
        a, f, h = (int(o.loc[k, 'outside']) for k in ('all', 'fit', 'held'))
        summ.append(dict(step=step, part=part, odor=odor, change_all=float(o.loc['all', 'change']),
                         lo_all=float(o.loc['all', 'lo']), hi_all=float(o.loc['all', 'hi']),
                         change_fit=float(o.loc['fit', 'change']), change_held=float(o.loc['held', 'change']),
                         outside_all=a, outside_fit=f, outside_held=h,
                         outside_both_halves=int(f if (f != 0 and f == h) else 0)))
    return pd.DataFrame(summ)


def no_step_entries(window: str, criterion: str = 'stage') -> pd.DataFrame:
    """E142's no-step entries by odor (`E142_step0.flies_steps`'s no_step_entries.csv) over a window: the upstream
    flies' mean views as the prediction for the downstream reference of each fly set (E138's `odor_entries`, row
    'common')."""
    from experiments import E138_strength_by_odor_entries as E138
    od = odors()
    ent = []
    for up, down in (('pn_dendrite', 'pn_bouton'), ('pn_dendrite', 'kc_claw'), ('pn_bouton', 'kc_claw')):
        pu = fly_pops(window_full(window, [up], criterion)[up])
        for s in FLY_SETS:
            ref = flies_for(window, None if s == 'all' else s, STEP_STAGES, ('strength',), criterion).reference(
                down, od)
            e = E138.odor_entries(pu, ref, names=[p.name for p in pu])
            e = e[e.row == 'common'].copy()
            for i, (k, v) in enumerate((('upstream', up), ('downstream', down), ('fly_set', s))):
                e.insert(i, k, v)
            ent.append(e)
    return pd.concat(ent, ignore_index=True)


def no_step_rows(window: str, criterion: str = 'stage') -> pd.DataFrame:
    """The no-step yardstick in a window: per step and fly set, the strength error (and its parts) of all the upstream
    flies' mean views as the prediction for the downstream half's mean views in all the downstream flies' one-fly units
    (hal's `no_step_score`, as E142 step 1's `no_step_yardstick`)."""
    P = _P()
    od = odors()
    rows = []
    for up, down in STEPS:
        pu = fly_pops(window_full(window, [up], criterion)[up])
        for s in FLY_SETS:
            ref = flies_for(window, None if s == 'all' else s, STEP_STAGES, ('strength',), criterion).reference(
                down, od)
            sc = P.no_step_score(pu, ref)
            rows.append(dict(window=window, criterion=criterion, step=f'{up}->{down}', fly_set=s,
                             view_strength=float(sc.views['strength']), part_rate=float(sc.parts['strength/rate']),
                             part_mean=float(sc.parts['strength/mean'])))
    return pd.DataFrame(rows)


def step7_rows(steps: pd.DataFrame, window: str, criterion: str = 'stage') -> pd.DataFrame:
    """The root mean square over SEVEN_ODORS of the dendrites-to-boutons step per fly set and part (and both parts'
    root mean square, 'strength'); beside, all the dendrite flies against each bouton half ('<half>_all_dendrites')."""
    P = _P()
    x = steps[steps.step == 'pn_dendrite->pn_bouton']
    rows = []
    for s in FLY_SETS:
        per = {}
        for part in ('rate', 'mean'):
            y = x[(x.fly_set == s) & (x.part == part)].set_index('odor')
            per[part] = step7_rms(y['down'], y['up'])
            rows.append(dict(window=window, criterion=criterion, fly_set=s, part=part, rms=per[part]))
        rows.append(dict(window=window, criterion=criterion, fly_set=s, part='strength', rms=_rms(per.values())))
    dend = P.fly_reference(set_pops(window, 'pn_dendrite', 'all', criterion), odors(), edges(), list(STEP_PARTS)).mean
    for h in HALVES:
        b = P.fly_reference(set_pops(window, 'pn_bouton', h, criterion), odors(), edges(), list(STEP_PARTS)).mean
        for p in STEP_PARTS:
            rows.append(dict(window=window, criterion=criterion, fly_set=f'{h}_all_dendrites', part=PART_KEY[p],
                             rms=step7_rms(b[p], dend[p])))
    return pd.DataFrame(rows)


def probe2_rows(windows: Sequence[str] = PROBE2_WINDOWS) -> pd.DataFrame:
    """The planner's probe 2 by committed code (PROBE2_DEFINITIONS), each number beside its quoted value: per window
    the boutons' and claws' response rate and spread, the boutons' step of the seven odors and correlation with the
    dendrites (both readings), and the fitted model's entries in the window's crude one-fly unit."""
    E142 = _E142()
    od = odors()
    dend_pop = recorded_population('pn_dendrite')
    dend = reference(fly_pops(dend_pop), STEP_PARTS)
    dend_rates = fly_rates_by_odor(dend_pop, od).mean(axis=0)
    me = pd.read_csv(E142.out_dir() / 'models_entries.csv')
    rows = []
    for w in windows:
        for st in WINDOW_STAGES:
            pop = window_population(st, w)
            ref = reference(fly_pops(pop), STEP_PARTS)
            m = ref.mean['strength/rate']
            got = {'response_rate': mean_fly_rate(pop), 'spread': spread(m)}
            a1 = me[(me.group == 'A1') & (me.stage == st) & (me.fly_set == 'all') & (me.row == 'common')]
            got['a1_crude'] = crude_error(a1.set_index('odor').rate_model.reindex(od), m.reindex(od),
                                          float(ref.one_fly['strength/rate']))
            if st == 'pn_bouton':
                got['step7'] = step7_rms(m, dend.mean['strength/rate'])
                got['r_dendrites'] = pearson(fly_rates_by_odor(pop, od).mean(axis=0), dend_rates)
                got['r_dendrites_entries'] = pearson(m, dend.mean['strength/rate'])
            for k, v in got.items():
                q = PROBE2.get(f'{st}/{k}', {}).get(w)
                rows.append(dict(window=w, stage=st, row=k, quoted=q, got=float(v),
                                 ok=(probe_ok(q, v) if q is not None else None)))
            if w == RECORD:
                for (s2, o), q in PROBE2_RECORD_ENTRIES.items():
                    if s2 == st:
                        rows.append(dict(window=w, stage=st, row=f'entry_{o}', quoted=q, got=float(m[o]),
                                         ok=probe_ok(q, float(m[o]))))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the saved models

def register_variants() -> None:
    """Registers E139's, E135's and E142 step 1's variants with E136's score functions (their loaders)."""
    from experiments import E139_normalization_ladder as L
    E136, S1 = _E136(), _S1()
    L.register_variants(E136, [F1000])
    for v in (*S1.E135_VARIANTS, *S1.step1_variants()):
        E136.register_variant(v, S1.load_variant_run)


def all_variants() -> Dict[str, Tuple[str, Tuple[str, ...], str, str]]:
    return {**MODEL_VARIANTS, **CLASS_ONLY_VARIANTS}


def model_runs(variant: str, wirings: Sequence[str], half: Optional[str], keep_partial: bool = False
               ) -> Dict[str, object]:
    """A variant's saved megamat runs, per wiring (E136's `megamat_runs` one wiring at a time: a read on every wiring;
    A1's on T). A run missing from a variant of MODEL_VARIANTS raises RuntimeError; a class-only variant with a run
    missing reads none ({}), as E142 step 1's score read it (E136's `score_megamat` None: 'runs missing'). With
    `keep_partial` the runs on hand are returned all the same (the inventory)."""
    E136 = _E136()
    runs, missing = {}, []
    for w in wirings:
        r = E136.megamat_runs(variant, [w], half)
        if r is None:
            missing.append(w)
        else:
            runs[w] = r[w]
    class_only = {v for v, _, _, _ in CLASS_ONLY_VARIANTS.values()}
    if missing and variant not in class_only:
        raise RuntimeError(f'{variant}: a saved run is missing on {missing}')
    return runs if (keep_partial or not missing) else {}


def run_inventory() -> List[dict]:
    """Every saved run design item 5 reads: group, variant, wiring, source, its files' number and digest (sha256 over
    the names and sha256 of every file the loader read); a class-only variant's missing run with 'missing' True."""
    register_variants()
    inv = []
    for g, (v, ws, src, _) in all_variants().items():
        runs = model_runs(v, ws, 'held', keep_partial=True)
        for w in ws:
            if w not in runs:
                inv.append(dict(group=g, variant=v, wiring=w, source=src, n_files=0, digest=None, missing=True))
                continue
            files = list(getattr(runs[w], 'files', []) or [])
            dig = hashlib.sha256('\n'.join(f"{Path(f['path']).name} {f['sha256']}" for f in files).encode()).hexdigest()
            inv.append(dict(group=g, variant=v, wiring=w, source=src, n_files=len(files), digest=dig, missing=False))
    return inv


def score_window(variant: str, wirings: Sequence[str], window: str, half: Optional[str], stages: Sequence[str],
                 criterion: str = 'stage') -> Optional[Tuple[Dict[str, float], List[str]]]:
    """A variant's runs read against a window's flies of a half (None: all) at `stages` (E136's `StageLoss`, the
    reading of E136's score_megamat: curve, noise and criterion from the half's flies of the window, references in all
    the window's flies' one-fly units); and the wirings read. None where `model_runs` reads none."""
    from kcq import stage_readings as R
    E136 = _E136()
    runs = model_runs(variant, wirings, half)
    if not runs:
        return None
    fl = flies_for(window, half, stages, 'measure', criterion)
    return E136.StageLoss(tuple(stages), fl, R.require_lock(), split=False)(runs), list(runs)


def stage_values(scored: Tuple[Mapping[str, float], Sequence[str]], stages: Sequence[str]
                 ) -> Dict[str, Dict[str, float]]:
    """Per wiring read and 'common', each stage's error from `score_window`'s result."""
    sc, wirings = scored
    out = {w: {st: float(sc[f'{st}_error_{w}']) for st in stages} for w in wirings}
    out['common'] = {st: float(sc[f'{st}_error']) for st in stages}
    return out


def with_stage_error(vals: Mapping[str, Mapping[str, float]]) -> Dict[str, Dict[str, float]]:
    """Each row's values with 'stage' (the root mean square over LOSS_STAGES) and 'downstream' (over the three after
    the dendrites)."""
    return {w: dict(v, stage=_rms([v[s] for s in LOSS_STAGES]),
                    downstream=_rms([v[s] for s in LOSS_STAGES if s != 'pn_dendrite'])) for w, v in vals.items()}


NOT_WINDOWED: Tuple[str, ...] = ('pn_dendrite', 'kc_soma')


def models_values(window: str, half: Optional[str], criterion: str = 'stage',
                  recorded: Optional[Mapping[str, Mapping[str, Dict[str, float]]]] = None,
                  variants: Optional[Mapping[str, tuple]] = None) -> Dict[str, Dict[str, Dict[str, float]]]:
    """Per variant, per wiring and 'common', the four stage errors with the boutons and claws read against the window
    and the dendrites and somata as recorded (`recorded`: the same from the window of record, else read here), with
    the stage error and its downstream part."""
    variants = all_variants() if variants is None else variants
    out = {}
    for g, (v, ws, _, _) in variants.items():
        sc = score_window(v, ws, window, half, WINDOW_STAGES, criterion)
        if sc is None:
            continue
        vals = stage_values(sc, WINDOW_STAGES)
        rec = stage_values(score_window(v, ws, RECORD, half, NOT_WINDOWED), NOT_WINDOWED) if recorded is None \
            else recorded[v]
        out[v] = with_stage_error({w: {**rec[w], **vals[w]} for w in vals})
    return out


def recorded_values(half: Optional[str], variants: Optional[Mapping[str, tuple]] = None
                    ) -> Dict[str, Dict[str, Dict[str, float]]]:
    """Per variant the dendrites' and somata's errors against a half on the window of record (window-independent)."""
    variants = all_variants() if variants is None else variants
    out = {}
    for g, (v, ws, _, _) in variants.items():
        sc = score_window(v, ws, RECORD, half, NOT_WINDOWED)
        if sc is not None:
            out[v] = stage_values(sc, NOT_WINDOWED)
    return out


def family_spreads(mega: Mapping[str, Mapping[str, Dict[str, float]]]) -> Dict[str, float]:
    """The SD over the family's eight wirings of its stage error, downstream error and each stage's error."""
    fam = {w: v for w, v in mega[FAMILY].items() if w in WIRINGS}
    return dict(stage=_sd(x['stage'] for x in fam.values()), downstream=_sd(x['downstream'] for x in fam.values()),
                **{s: _sd(x[s] for x in fam.values()) for s in LOSS_STAGES})


def class_records() -> dict:
    """The classes of record read again per window: E136's classes.json (measure strength), E139's classes.json and E142
    step 1's step1_classes.json."""
    E136 = _E136()
    e136 = json.loads((E136.out_dir() / 'classes.json').read_text())
    e139 = json.loads((_shared('results', 'E139_normalization_ladder', 'classes.json')).read_text())
    s1 = json.loads((_E142().out_dir() / 'step1_classes.json').read_text())
    return dict(E136=e136, E139=e139, E142=s1)


def no_step_held(window: str, criterion: str = 'stage') -> float:
    """The no-step yardstick of the boutons against the held-out half in a window (E142 step 1's
    `no_step_yardstick`)."""
    P = _P()
    pu = fly_pops(window_full(window, ['pn_dendrite'], criterion)['pn_dendrite'])
    ref = flies_for(window, 'held', ('pn_dendrite', 'pn_bouton'), ('strength',), criterion).reference('pn_bouton',
                                                                                                       odors())
    return float(P.no_step_score(pu, ref).views['strength'])


def read_classes(mega: Mapping[str, Mapping[str, Dict[str, float]]], no_step: float, rec: Mapping) -> dict:
    """CLASS_READS on one window's values against the held-out half (`mega`: per variant, per wiring): E136's and
    E139's classes by E142 step 0's `reclass` (the records' panels, guard and reasons kept), E142 step 1's by
    `classify_step1` (the record's holds and flags)."""
    S0, S1, E136 = _S0(), _S1(), _E136()
    spreads = family_spreads(mega)
    fam = {w: v for w, v in mega[FAMILY].items() if w in WIRINGS}
    out = {}
    for name, (src, key) in CLASS_READS.items():
        if src in ('E136', 'E139'):
            orig = rec[src]['classes'][key]
            arm = {w: v for w, v in mega[key].items() if w in T_WIRINGS}
            r = S0.reclass(orig, arm, fam, spreads, list(LOSS_STAGES), rec[src].get('control_fall'))
            out[name] = dict(cls=r['cls'], record=orig.get('cls'), detail=r)
    s1 = rec['E142']
    m = {v: {w: x for w, x in vals.items() if w in WIRINGS} for v, vals in mega.items()}
    cl = S1.classify_step1(m, spreads, no_step, s1['holds_failed'], s1['flagged'], E136)
    for k in ('dendrites_carry', 'apl_hides_step'):
        out[f'E142:{k}'] = dict(cls=cl[k]['cls'], record=s1['classes'][k]['cls'], detail=cl[k])
    out['_spreads'] = spreads
    out['_no_step'] = no_step
    return out


# ---------------------------------------------------------------------------
# the same fly (design item 6)

def same_fly_soma(window: Tuple[float, float]) -> Tuple[np.ndarray, np.ndarray, List[str]]:
    """The same fly's somata over a window, as part 0b cuts them (data_prep/remy_per_roi_data.py's `part_0b`): trials
    (repeats x cells x 17 odors) of the window's change over the pre-odor frame SD of Fc, cells with a zero SD left
    out, times the fly's footing factor (the stage lock's); the cells and odors."""
    RR = _RR()
    src = RR.source_copy_dir(roi_dir()) / 'same_fly' / RR.SAME_FLY_NAME
    S = RR.same_fly_sessions(src)
    o_t = S['odors_of_trials']
    od = sorted(set(o_t))
    rep = RR.trial_repeats(o_t)
    t = frame_times()
    tr = RR.cut_trials(S['soma_Fc'], S['t'], S['onsets'], t)
    sd = RR.noise_sd(tr, t, PRE_WINDOW)
    keep = sd > 0
    w = RR.window_means(tr, t, {'w': tuple(window), 'p': PRE_WINDOW})
    ch = (w['w'] - w['p']) / np.where(sd > 0, sd, np.nan)[None]
    ch = ch[:, keep]
    arr = np.stack([np.stack([ch[(np.asarray(o_t) == o) & (rep == r)][0] for o in od], axis=-1)
                    for r in range(rep.max() + 1)])
    L = _D().read_lock()['populations'][_D().pop_name(SAME_FLY_KEY)]
    fac = float(list(L['footing']['factor_per_fly'].values())[0])
    return arr * fac, S['soma_cells'][keep], od


# ---------------------------------------------------------------------------
# the lock

def _files() -> Dict[str, Path]:
    """The inputs whose sha256 the lock records and `require_lock` checks (the per-frame files are recorded apart,
    `frame_files`, and checked where they are read)."""
    D, E142 = _D(), _E142()
    sh = H.shared_dir()
    f = {
        'per_roi_window_means': roi_dir() / 'window_means.parquet',
        'per_roi_noise_sd': roi_dir() / 'noise_sd.parquet',
        'per_roi_lock': roi_dir() / 'lock.json',
        'per_roi_source_files': roi_dir() / 'source' / 'files.csv',
        'same_fly_trials': roi_dir() / 'same_fly_trials.npz',
        'e134_lock': H.HERE / 'experiments' / 'E134_lock.json',
        'e142_lock': H.HERE / 'experiments' / 'E142_lock.json',
        'e134_flies_views': sh / 'results' / 'E134_population_baseline' / 'flies_views.csv',
        'e142_flies_steps': E142.out_dir() / 'flies_steps.csv',
        'e142_flies_steps_summary': E142.out_dir() / 'flies_steps_summary.csv',
        'e142_no_step_entries': E142.out_dir() / 'no_step_entries.csv',
        'e142_models_entries': E142.out_dir() / 'models_entries.csv',
        'e142_step1_classes': E142.out_dir() / 'step1_classes.json',
        'e142_score_step1_megamat': E142.out_dir() / 'score_step1_megamat.csv',
        'e136_classes': sh / 'results' / 'E136_stage_population_fit' / 'measure_strength' / 'classes.json',
        'e136_score_megamat': sh / 'results' / 'E136_stage_population_fit' / 'measure_strength' / 'score_megamat.csv',
        'e139_classes': sh / 'results' / 'E139_normalization_ladder' / 'classes.json',
        'e139_score_megamat': sh / 'results' / 'E139_normalization_ladder' / 'score_megamat.csv',
    }
    for st in ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma'):
        f[f'population_{st}'] = D.pop_path((st, PANEL, COHORT))
    f['population_kc_soma_same_fly'] = D.pop_path(SAME_FLY_KEY)
    return f


def frame_files() -> Dict[str, Path]:
    """The per-frame files read: every analyzed fly's xrds_bc_trials.nc and the same fly's suite2p files."""
    RR = _RR()
    out = {f'frames_{st}_{acq}': p for st, acq, p in frame_sources()}
    src = RR.source_copy_dir(roi_dir()) / 'same_fly' / RR.SAME_FLY_NAME
    for n in ('suite2p_combined/F.npy', 'suite2p_combined/Fneu.npy', 'suite2p_combined/iscell_soma.npy',
              'suite2p_combined/iscell_calyx.npy', 'timestamps.npy', 'stim_list.json'):
        out[f'same_fly_{Path(n).name}'] = src / n
    return out


def _lock_sha(rec: Mapping) -> str:
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(_jsonable(body), sort_keys=True).encode()).hexdigest()


def windows_record() -> dict:
    """The windows with their frames, their columns in window_means.parquet and their source."""
    return {w: dict(seconds=list(WINDOWS[w]), frames=window_frames(WINDOWS[w]),
                    parquet_column=PARQUET_WINDOW.get(w), source=('the per-frame files (identity 1 writes '
                                                                  f'{FRAMES_TABLE})' if w in FRAME_WINDOWS
                                                                  else 'data/remy_per_roi/window_means.parquet'))
            for w in WINDOWS}


def open_point(pid: str) -> str:
    """The reading OPEN_POINTS chose for a point."""
    return next(p['chosen'] for p in OPEN_POINTS if p['id'] == pid)


def criterion_record() -> dict:
    """The response criterion of each windowed stage (the stage lock's) and the matched-rate rule."""
    out = {}
    for st in WINDOW_STAGES:
        L = stage_spec(st)
        if float(L['criterion']) != CRITERION:
            raise RuntimeError(f"{st}: the stage lock's criterion {L['criterion']} is not {CRITERION}")
        out[st] = dict(criterion=float(L['criterion']), units=L['units'], rule=L['criterion_rule'],
                       window_of_record=L['window'])
    return dict(stages=out, readings=list(CRITERIA), matched=open_point('P4'))


def lock_contents(inv: Optional[List[dict]] = None, log=print) -> dict:
    """The lock: the windows, the criterion, the not-windowed stages, the step and its yardstick, the seven odors, the
    change, the models with their run inventory, the classes, outcomes, chances, probe 2 with its definitions, the
    identities, OPEN_POINTS, the holds, every input's sha256 (the per-frame files apart) and the code files'."""
    E142 = _E142()
    inv = run_inventory() if inv is None else inv
    log(f'lock: {len(inv)} saved runs inventoried')
    D = _D()
    dend = stage_spec('pn_dendrite')
    soma = stage_spec('kc_soma')
    rec = dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, planner=PLANNER, entry=ENTRY, note=NOTE,
        note_sha256_at_lock=_sha256_file(_shared(NOTE)),
        commits={k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))},
        windows=windows_record(), record=RECORD, pre_window=list(PRE_WINDOW), frame_grid=list(FRAME_GRID),
        noise_var=dict(NOISE_VAR), window_stages=list(WINDOW_STAGES), criterion=criterion_record(),
        not_windowed=dict(pn_dendrite=dict(units=dend['units'], criterion=dend['criterion'], window=dend['window'],
                                           rule="the lab's window as the loader takes it (one dF/F per trial)"),
                          kc_soma=dict(units=soma['units'], criterion=soma['criterion'], window=soma['window'])),
        the_step=dict(steps=[list(s) for s in STEPS], parts=list(STEP_PARTS), fly_sets=list(FLY_SETS),
                  n_boot=E142.STEP_N_BOOT, ci=E142.STEP_CI, seed=E142.STEP_SEED, halves_rule=open_point('P6'),
                  source="E142_step0.flies_steps (hal's step_interval)"),
        no_step=dict(rule="all the upstream flies' mean views as the prediction for the downstream half's mean views "
                          "in all the downstream flies' one-fly units (hal's no_step_score; E142 step 1's "
                          "no_step_yardstick); entries by odor as E142's no_step_entries.csv"),
        seven_odors=list(SEVEN_ODORS), class_part=CLASS_PART,
        change=dict(windows=[EARLY, LATE], n_boot=CHANGE_N_BOOT, ci=CHANGE_CI, seed=CHANGE_SEED,
                    rule=open_point('P13')),
        flies=dict(floor_n_boot=FLOOR_N_BOOT, floor_seed=FLOOR_SEED, floor_ci=FLOOR_CI, odors=odors(),
                   breadth_bins=[list(b) for b in D.breadth_bins(len(odors()))]),
        models=dict(variants={g: dict(variant=v, wirings=list(ws), source=s, what=t)
                              for g, (v, ws, s, t) in MODEL_VARIANTS.items()},
                    class_only={g: dict(variant=v, wirings=list(ws), source=s, what=t)
                                for g, (v, ws, s, t) in CLASS_ONLY_VARIANTS.items()},
                    halves=list(MODEL_HALVES), measure='strength', class_reads={k: list(v) for k, v in
                                                                               CLASS_READS.items()},
                    criteria=list(CRITERIA)),
        inventory=inv, classes=CLASSES, step_grows_factor=STEP_GROWS_FACTOR, nearer_margin=NEARER_MARGIN,
        outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER), beside=list(BESIDE), chances=CHANCES,
        probe2=dict(quoted=PROBE2, windows=list(PROBE2_WINDOWS),
                    record_entries={f'{s}|{o}': v for (s, o), v in PROBE2_RECORD_ENTRIES.items()},
                    definitions=PROBE2_DEFINITIONS, tolerance=PROBE_TOL),
        same_fly=dict(windows={k: list(v) for k, v in SAME_FLY_WINDOWS.items()}, key=list(SAME_FLY_KEY)),
        identities=IDENTITIES, identity_tolerance=IDENTITY_TOL,
        open_points=[dict(p) for p in OPEN_POINTS], holds=list(HOLDS),
        files=_file_record(_files()), frame_files=_file_record(frame_files()),
        code_files=_file_record({c: H.HERE / c for c in CODE_FILES}),
        host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = _lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any statistic of this experiment already written in results/ (the lock comes first)."""
    found = []
    for pat in ('identity*', 'part_*', 'score*', 'classes.json', 'tables.md', 'provenance_*', FRAMES_TABLE,
                RULINGS_NAME):
        found += [str(p) for p in results_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E173_lock.json, the same bytes, with 'sha256' of its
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
    lock_path().write_text(txt)
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before any other part')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's windows, criterion, seven odors, thresholds, models, classes and open points are the lock's
    (ValueError otherwise)."""
    bad = []
    if {w: v['seconds'] for w, v in (lock.get('windows') or {}).items()} != {w: list(v) for w, v in WINDOWS.items()}:
        bad.append('windows')
    if lock.get('seven_odors') != list(SEVEN_ODORS):
        bad.append('seven odors')
    if (lock.get('step_grows_factor'), lock.get('nearer_margin')) != (STEP_GROWS_FACTOR, NEARER_MARGIN):
        bad.append('thresholds')
    if sorted((lock.get('models') or {}).get('variants', {})) != sorted(MODEL_VARIANTS):
        bad.append('models')
    if sorted(lock.get('classes') or {}) != sorted(CLASSES):
        bad.append('classes')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its
    sha256 its contents'; with `check` its input files unchanged (the per-frame files where they are read) and the
    code's constants the lock's (a changed code file is printed, not refused). PermissionError before; ValueError for a
    changed file, constant or sha256."""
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
        for name, e in (lock.get('files') or {}).items():
            if _sha256_file(_abs(e['path'])) != e['sha256']:
                raise ValueError(f"{name} ({e['path']}) differs from the lock's sha256")
        for name, e in (lock.get('code_files') or {}).items():
            if _sha256_file(_abs(e['path'])) != e['sha256']:
                print(f"note: {name} changed since the lock (its sha256 {e['sha256'][:12]}); recorded in provenance",
                      flush=True)
        check_lock_constants(lock)
    return lock


def check_inventory(lock: Mapping) -> List[str]:
    """The saved runs as they stand against the lock's inventory: the (group, wiring) whose digest differs."""
    now = {(e['group'], e['wiring']): e['digest'] for e in run_inventory()}
    return [f"{e['group']}|{e['wiring']}" for e in lock['inventory']
            if now.get((e['group'], e['wiring'])) != e['digest']]


# ---------------------------------------------------------------------------
# the identities (design item 1)

def _max_abs(a, b) -> float:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if a.shape != b.shape:
        return np.inf
    both_nan = np.isnan(a) & np.isnan(b)
    d = np.abs(np.where(both_nan, 0.0, a - b))
    return float(np.nanmax(np.where(np.isnan(d), np.inf, d))) if d.size else 0.0


def _row(identity: str, item: str, diff: float, tol: float = IDENTITY_TOL, **extra) -> dict:
    return dict(identity=identity, item=item, max_abs_diff=float(diff), tol=tol, passed=bool(diff <= tol), **extra)


def identity_frames(lock: Mapping, log=print) -> Tuple[List[dict], pd.DataFrame]:
    """Identity 1: every analyzed fly's per-frame file (its sha256 the lock's) gives the parquet's windows and noise
    SDs; returns the rows and the frames' table (every window, for the onset window's reads)."""
    wm, ns = per_roi_tables()
    rows, tabs = [], []
    ff = lock['frame_files']
    for st, acq, path in frame_sources():
        e = ff[f'frames_{st}_{acq}']
        if _sha256_file(path) != e['sha256']:
            raise ValueError(f"{path} differs from the lock's sha256")
        t0 = time.time()
        df, nsd = frame_window_means(st, acq, path)
        v = NOISE_VAR[st]
        ref = wm[(wm.stage == st) & (wm.acq == acq)].set_index(['trial', 'roi'])
        mine = df.set_index(['trial', 'roi']).reindex(ref.index)
        for w in (*PARQUET_WINDOW, PRE):
            col = PARQUET_WINDOW.get(w, w)
            rows.append(_row('1_frames', f'{st}|{acq}|{w}', _max_abs(mine[f'{v}__{w}'], ref[f'{v}__{col}']),
                             n=int(len(ref))))
        okeys = (mine['odor'].astype(str).to_numpy() == ref['odor'].astype(str).to_numpy()).all() and \
            (mine['repeat'].to_numpy() == ref['repeat'].to_numpy()).all()
        rows.append(_row('1_frames', f'{st}|{acq}|odor_repeat', 0.0 if okeys else np.inf))
        nref = ns[(ns.stage == st) & (ns.acq == acq)].set_index('roi')[v]
        rows.append(_row('1_frames', f'{st}|{acq}|noise_sd', _max_abs(nsd.set_index('roi')[v].reindex(nref.index),
                                                                      nref), n=int(len(nref))))
        tabs.append(df)
        log(f'identity 1: {st} {acq} ({time.time() - t0:.0f} s)')
    # the boutons' columns are F's and the claws' Fc's (NaN on the other stage's rows), as window_long reads them
    return rows, pd.concat(tabs, ignore_index=True, sort=False)


def identity_populations() -> List[dict]:
    """Identity 2: the window of record's boutons and claws return E134's populations."""
    D = _D()
    rows = []
    for st in WINDOW_STAGES:
        mine = window_population(st, RECORD)
        ref = D.load_population(st, PANEL, COHORT, trials=True)
        same_flies = list(mine.flies) == list(ref.flies)
        rows.append(_row('2_populations', f'{st}|flies', 0.0 if same_flies else np.inf, n=len(ref.flies)))
        for f in ref.flies:
            a, b = mine.tables.get(f), ref.tables[f]
            ok = a is not None and list(a.index) == list(b.index) and list(a.columns) == list(b.columns)
            rows.append(_row('2_populations', f'{st}|{f}|trial_means', _max_abs(a, b) if ok else np.inf,
                             n=int(b.size)))
            ta, tb = (mine.trials or {}).get(f), ref.trials[f]
            ok = ta is not None and list(ta.index) == list(tb.index) and list(ta.columns) == list(tb.columns)
            rows.append(_row('2_populations', f'{st}|{f}|trials', _max_abs(ta, tb) if ok else np.inf, n=int(tb.size)))
        rows.append(_row('2_populations', f'{st}|criterion_units',
                         0.0 if (mine.criterion, mine.units) == (ref.criterion, ref.units) else np.inf))
    return rows


def identity_references(log=print) -> List[dict]:
    """Identity 3: E134's flies_views.csv rows of the boutons and claws, and E136's half references, return from the
    window of record."""
    D = _D()
    fv = pd.read_csv(_shared('results', 'E134_population_baseline', 'flies_views.csv'))
    cols = ['one_fly_unit', 'floor', 'floor_lo', 'floor_hi', 'loo_mean', 'loo_min', 'loo_max']
    rows = []
    E136 = _E136()
    for st in WINDOW_STAGES:
        t0 = time.time()
        mine, _ = view_rows(fly_pops(window_population(st, RECORD)))
        ref = fv[fv.population == D.pop_name((st, PANEL, COHORT))]
        m = mine.set_index(['level', 'name'])
        for r in ref.itertuples():
            k = (r.level, r.name)
            if k not in m.index:
                rows.append(_row('3_references', f'{st}|{r.level}|{r.name}', np.inf))
                continue
            d = _max_abs([m.loc[k, c] for c in cols], [getattr(r, c) for c in cols])
            rows.append(_row('3_references', f'{st}|{r.level}|{r.name}', d))
        for half in HALVES:
            a = flies_for(RECORD, half, [st], 'measure').reference(st, odors())
            b = E136.Flies(half, [st]).reference(st, odors())
            d = max([_max_abs(a.mean[p], b.mean[p]) for p in b.mean] +
                    [abs(a.one_fly[p] - b.one_fly[p]) for p in b.one_fly])
            same = a.flies == b.flies
            rows.append(_row('3_references', f'{st}|E136_half_{half}', d if same else np.inf))
        log(f'identity 3: {st} ({time.time() - t0:.0f} s)')
    return rows


def identity_step_table(log=print) -> List[dict]:
    """Identity 4: E142's flies_steps.csv, flies_steps_summary.csv and no_step_entries.csv from the window of record,
    and the seven odors from its summary."""
    E142 = _E142()
    t0 = time.time()
    rows = []
    mine = step_rows(RECORD)
    ref = pd.read_csv(E142.out_dir() / 'flies_steps.csv')
    key = ['step', 'fly_set', 'part', 'odor']
    a, b = mine.set_index(key), ref.set_index(key)
    num = ['up', 'down', 'change', 'lo', 'hi', 'outside', 'n_up', 'n_down']
    same = sorted(a.index) == sorted(b.index)
    rows.append(_row('4_step_table', 'flies_steps.csv', _max_abs(a.loc[b.index, num], b[num]) if same else np.inf,
                     n=int(len(b))))
    sm, sr = step_summary(mine), pd.read_csv(E142.out_dir() / 'flies_steps_summary.csv')
    k2 = ['step', 'part', 'odor']
    num2 = [c for c in sr.columns if c not in k2]
    a2, b2 = sm.set_index(k2), sr.set_index(k2)
    same = sorted(a2.index) == sorted(b2.index)
    rows.append(_row('4_step_table', 'flies_steps_summary.csv',
                     _max_abs(a2.loc[b2.index, num2], b2[num2]) if same else np.inf, n=int(len(b2))))
    seven = sr[(sr.step == 'pn_dendrite->pn_bouton') & (sr.part == 'rate') & (sr.outside_both_halves != 0)].odor
    rows.append(_row('4_step_table', 'seven_odors', 0.0 if tuple(seven) == SEVEN_ODORS else np.inf,
                     note=' '.join(seven)))
    ne, nr = no_step_entries(RECORD), pd.read_csv(E142.out_dir() / 'no_step_entries.csv')
    k3 = ['upstream', 'downstream', 'fly_set', 'row', 'odor']
    num3 = [c for c in nr.columns if c not in k3 and pd.api.types.is_numeric_dtype(nr[c])]
    a3, b3 = ne.set_index(k3), nr.set_index(k3)
    same = sorted(a3.index) == sorted(b3.index)
    rows.append(_row('4_step_table', 'no_step_entries.csv',
                     _max_abs(a3.loc[b3.index, num3], b3[num3]) if same else np.inf, n=int(len(b3))))
    log(f'identity 4: ({time.time() - t0:.0f} s)')
    return rows


def saved_scores() -> Dict[str, Dict[str, Dict[str, float]]]:
    """The saved scores against the held-out half: per variant, per wiring, each stage's error (E136's and E139's
    score_megamat.csv, E142's score_step1_megamat.csv)."""
    E136, E142 = _E136(), _E142()
    out: Dict[str, Dict[str, Dict[str, float]]] = {}
    srcs = ((E136.out_dir() / 'score_megamat.csv', 'arm'),
            (_shared('results', 'E139_normalization_ladder', 'score_megamat.csv'), 'variant'),
            (E142.out_dir() / 'score_step1_megamat.csv', 'variant'))
    for path, col in srcs:
        df = pd.read_csv(path)
        df = df[(df.half == 'held') & df.wiring.isin(WIRINGS)]
        for r in df.itertuples():
            v = str(getattr(r, col))
            if v in out and str(r.wiring) in out[v]:
                continue
            out.setdefault(v, {})[str(r.wiring)] = {s: float(getattr(r, s)) for s in LOSS_STAGES}
    return out


def identity_models(log=print) -> Tuple[List[dict], dict]:
    """Identity 5: the saved models on the window of record, against the held-out half, return their saved scores (each
    wiring's four stage errors), and CLASS_READS read on them return the classes of record. Returns the rows and the
    record's values and classes."""
    t0 = time.time()
    register_variants()
    saved = saved_scores()
    rec_dsoma = recorded_values('held')
    mega = models_values(RECORD, 'held', recorded=rec_dsoma)
    rows = []
    for g, (v, ws, _, _) in all_variants().items():
        for w in ws:
            s = saved.get(v, {}).get(w)
            if w not in mega.get(v, {}):
                # a class-only variant with a run missing is not read, and E142's score has none of its wirings
                rows.append(_row('5_models', f'{v}|{w}', 0.0 if s is None else np.inf, note='not read: a run missing'))
                continue
            if s is None:
                rows.append(_row('5_models', f'{v}|{w}', np.inf, note='no saved score'))
                continue
            rows.append(_row('5_models', f'{v}|{w}', _max_abs([mega[v][w][st] for st in LOSS_STAGES],
                                                               [s[st] for st in LOSS_STAGES])))
    cls = read_classes(mega, no_step_held(RECORD), class_records())
    for k in CLASS_READS:
        rows.append(_row('5_models', f'class|{k}', 0.0 if cls[k]['cls'] == cls[k]['record'] else np.inf,
                         note=f"{cls[k]['cls']} (record {cls[k]['record']})"))
    s1 = class_records()['E142']
    rows.append(_row('5_models', 'no_step_held', abs(cls['_no_step'] - float(s1['no_step']))))
    log(f'identity 5: ({time.time() - t0:.0f} s)')
    return rows, dict(values=mega, classes={k: v['cls'] for k, v in cls.items() if not k.startswith('_')})


def identity_same_fly() -> List[dict]:
    """Identity 6: the same fly's somata over 0.5 to 3 s from its frames return E134's same-fly soma population."""
    D = _D()
    arr, cells, od = same_fly_soma(SAME_FLY_WINDOWS['record'])
    ref = D.load_population(*SAME_FLY_KEY, trials=True)
    f = ref.flies[0]
    mine = pd.DataFrame(np.nanmean(arr, axis=0), index=cells.astype(str), columns=od).reindex(columns=list(ref.odors))
    b = ref.tables[f]
    ok = list(mine.index) == list(b.index)
    return [_row('6_same_fly', f'{f}|trial_means', _max_abs(mine, b) if ok else np.inf, n=int(b.size))]


IDENTITY_PARTS: Tuple[str, ...] = ('1_frames', '2_populations', '3_references', '4_step_table', '5_models',
                                   '6_same_fly', '7_probe2')


def identities(log=print) -> dict:
    """The identities (IDENTITIES) under the committed lock: identity.csv (one row per item), identity.json (passed,
    by identity, the lock's sha256, the frames' table's sha256, the record's classes) and frames_window_means.parquet;
    outcome (z) if any fails."""
    lock = require_lock()
    bad = check_inventory(lock)
    if bad:
        raise ValueError(f"saved runs differ from the lock's inventory: {bad[:5]}")
    t0 = time.time()
    rows, frames = identity_frames(lock, log)
    p = frames_table_path()
    tmp = p.with_name(f'.{p.name}.{_host()}.tmp')
    frames.to_parquet(tmp, index=False)
    tmp.replace(p)
    rows += identity_populations()
    rows += identity_references(log)
    rows += identity_step_table(log)
    mrows, mrec = identity_models(log)
    rows += mrows
    rows += identity_same_fly()
    pr = probe2_rows()
    for r in pr.itertuples():
        if r.ok is None:
            continue
        rows.append(dict(identity='7_probe2', item=f'{r.stage}|{r.row}|{r.window}', max_abs_diff=abs(
            round(float(r.got), 2) - float(r.quoted)), tol=PROBE_TOL, passed=bool(r.ok), got=float(r.got),
            quoted=float(r.quoted)))
    tab = pd.DataFrame(rows)
    _write_csv(tab, 'identity.csv')
    _write_csv(pr, 'identity_probe2.csv')
    by = {k: dict(n=int((tab.identity == k).sum()), passed=bool(tab[tab.identity == k].passed.all()),
                  max_abs_diff=float(tab[tab.identity == k].max_abs_diff.max()))
          for k in IDENTITY_PARTS}
    rec = dict(experiment=EXPERIMENT, part='identities', passed=bool(all(v['passed'] for v in by.values())),
               by_identity=by, failed=tab[~tab.passed].item.tolist(), lock_sha256=lock['sha256'],
               frames_table=FRAMES_TABLE, frames_table_sha256=_sha256_file(p), record_classes=mrec['classes'],
               probe2_table='identity_probe2.csv', seconds=round(time.time() - t0, 1),
               commits=H.code_commits(), host=_host(), time=_now())
    _write_json(results_dir() / IDENTITY_JSON, rec)
    log(f"identities: passed {rec['passed']}; " + ', '.join(f"{k} {v['n']} max {v['max_abs_diff']:.2e}"
                                                            for k, v in by.items()))
    return rec


# ---------------------------------------------------------------------------
# the rulings on OPEN_POINTS (recorded before every later part)

def rulings_contents() -> dict:
    """The rulings' record: RULINGS, the planner, the notes with their sha256, the lock's sha256 and identity.json's."""
    lock = require_lock(check=False)
    ip = results_dir() / IDENTITY_JSON
    notes = {n: _sha256_file(_shared(n)) for n in RULINGS_NOTES}
    return json.loads(json.dumps(_jsonable(dict(
        experiment=EXPERIMENT, record="the planner's rulings on the lock's open points (not the lock)",
        planner=RULINGS_PLANNER, rulings=RULINGS, notes=list(RULINGS_NOTES), notes_sha256=notes,
        lock_sha256=lock['sha256'], identity_json_sha256=_sha256_file(ip) if ip.exists() else None, host=_host(),
        time=_now()))))


def _strip(d: Mapping) -> dict:
    return {k: v for k, v in d.items() if k not in ('time', 'host')}


def make_rulings_record() -> dict:
    """Writes the planner's rulings on OPEN_POINTS to experiments/E173_rulings.json and results/.../rulings.json (the
    same bytes), after the committed lock and passed identities; refuses while RULINGS is None or to rewrite one that
    differs. Then commit the copy."""
    if RULINGS is None:
        raise PermissionError("no rulings yet: the planner rules on the lock's OPEN_POINTS first")
    lock = require_lock()
    ip = results_dir() / IDENTITY_JSON
    if not ip.exists() or not json.loads(ip.read_text()).get('passed'):
        raise RuntimeError('identity.json is missing or an identity failed: outcome (z), it stops at the lock')
    if json.loads(ip.read_text()).get('lock_sha256') != lock['sha256']:
        raise RuntimeError('identity.json was not read under the committed lock')
    rec = rulings_contents()
    shared = results_dir() / RULINGS_NAME
    old_p = RULINGS_COPY if RULINGS_COPY.exists() else (shared if shared.exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if _strip(old) == _strip(rec):
            print(f'{old_p} exists with these contents: not rewritten', flush=True)
            return old
        raise RuntimeError(f'{old_p} exists and differs: the rulings record is not rewritten')
    txt = json.dumps(rec, indent=1) + '\n'
    RULINGS_COPY.write_text(txt)
    shared.write_text(txt)
    print(f'wrote {RULINGS_COPY} and {shared}; commit {RULINGS_COPY.name} before part flies', flush=True)
    return rec


def require_rulings(check: bool = True) -> dict:
    """The committed rulings record, the same bytes as results/.../rulings.json, with the code's RULINGS and the
    committed lock's sha256 (PermissionError before; ValueError for a record that differs)."""
    from kcq import stage_readings as R
    if RULINGS is None or not RULINGS_COPY.exists():
        raise PermissionError("no rulings on the lock's open points yet: no statistic by window is read before them")
    if not R._committed(RULINGS_COPY):
        raise PermissionError(f'{RULINGS_COPY.name} is not committed (or has uncommitted changes)')
    shared = results_dir() / RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != RULINGS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {RULINGS_COPY.name}')
    rec = json.loads(RULINGS_COPY.read_text())
    if check:
        if rec.get('rulings') != json.loads(json.dumps(_jsonable(RULINGS))):
            raise ValueError("the code's RULINGS differ from the committed record")
        if rec.get('lock_sha256') != require_lock()['sha256']:
            raise ValueError('the rulings record names another lock')
    rec['sha256'] = _sha256_file(RULINGS_COPY)
    return rec


def _gate() -> Tuple[dict, dict]:
    lock = require_lock()
    rul = require_rulings()
    ip = results_dir() / IDENTITY_JSON
    if not ip.exists() or not json.loads(ip.read_text()).get('passed'):
        raise RuntimeError('an identity failed or is missing: outcome (z), it stops at the lock')
    return lock, rul


def provenance(part: str, lock: Mapping, rul: Mapping, **extra) -> None:
    rec = dict(experiment=EXPERIMENT, part=part, script=SCRIPT, host=_host(), time=_now(), lock_sha256=lock['sha256'],
               rulings_sha256=rul.get('sha256'), commits=H.code_commits(),
               code_files_now={c: _sha256_file(H.HERE / c) for c in CODE_FILES}, **extra)
    _write_json(results_dir() / f'provenance_{part}.json', rec)


# ---------------------------------------------------------------------------
# design item 2: the flies by window

def part_flies(log=print) -> pd.DataFrame:
    """Design item 2: per window, stage and criterion reading, each odor's entry in both strength parts
    (part_flies_entries.csv), every view's one-fly unit, floor and the flies against the others with the most
    atypical fly (part_flies_views.csv), the leave-one-out rows (part_flies_loo.csv) and the response rates with the
    criterion (part_flies_rates.csv)."""
    lock, rul = _gate()
    t0 = time.time()
    ent, views, loos, rates = [], [], [], []
    for w in WINDOWS:
        for st in WINDOW_STAGES:
            for c in CRITERIA:
                pop = window_full(w, [st], c)[st]
                fp = fly_pops(pop)
                tag = dict(window=w, stage=st, criterion=c, criterion_value=float(pop.criterion))
                e = entry_rows(fp)
                ent.append(e.assign(**tag))
                v, l = view_rows(fp)
                views.append(v.assign(**tag))
                loos.append(l.assign(**tag))
                D = _D()
                for f in pop.flies:
                    rates.append(dict(tag, fly=f, response_rate=D.fly_rate(pop.tables[f], pop.criterion),
                                      n_units=int(len(pop.tables[f]))))
                rates.append(dict(tag, fly='mean', response_rate=mean_fly_rate(pop)))
        log(f'flies: {w} ({time.time() - t0:.0f} s)')
    out = pd.concat(ent, ignore_index=True)
    _write_csv(out, 'part_flies_entries.csv')
    _write_csv(pd.concat(views, ignore_index=True), 'part_flies_views.csv')
    _write_csv(pd.concat(loos, ignore_index=True), 'part_flies_loo.csv')
    _write_csv(pd.DataFrame(rates), 'part_flies_rates.csv')
    provenance('part_flies', lock, rul, seconds=round(time.time() - t0, 1))
    return out


# ---------------------------------------------------------------------------
# design item 3: the steps by window

def part_steps(log=print) -> pd.DataFrame:
    """Design item 3: per window and criterion reading, the steps (part_steps.csv), their summary
    (part_steps_summary.csv), the no-step entries (part_no_step_entries.csv) and yardstick errors (part_no_step.csv),
    and the seven odors' root mean square step (part_step7.csv)."""
    lock, rul = _gate()
    t0 = time.time()
    steps, summ, ent, ns, s7 = [], [], [], [], []
    for w in WINDOWS:
        for c in CRITERIA:
            s = step_rows(w, c)
            steps.append(s.assign(window=w, criterion=c))
            summ.append(step_summary(s).assign(window=w, criterion=c))
            ent.append(no_step_entries(w, c).assign(window=w, criterion=c))
            ns.append(no_step_rows(w, c))
            s7.append(step7_rows(s, w, c))
        log(f'steps: {w} ({time.time() - t0:.0f} s)')
    _write_csv(pd.concat(steps, ignore_index=True), 'part_steps.csv')
    _write_csv(pd.concat(summ, ignore_index=True), 'part_steps_summary.csv')
    _write_csv(pd.concat(ent, ignore_index=True), 'part_no_step_entries.csv')
    _write_csv(pd.concat(ns, ignore_index=True), 'part_no_step.csv')
    out = pd.concat(s7, ignore_index=True)
    _write_csv(out, 'part_step7.csv')
    provenance('part_steps', lock, rul, seconds=round(time.time() - t0, 1))
    return out


# ---------------------------------------------------------------------------
# design item 4: the change over the pulse

def change_rows(criterion: str = 'stage') -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Late minus early by odor at each windowed stage and part (the flies' mean entries; `paired_change`), the
    response rate's late over early with its interval, and the agreement of the boutons' and the claws' changes over
    the odors (Pearson r with its interval, the odors with the same sign, those outside zero at both)."""
    od = odors()
    rng = np.random.default_rng(CHANGE_SEED)
    per, draws_of, rate_rows = [], {}, []
    for st in WINDOW_STAGES:
        e = reference(fly_pops(window_full(EARLY, [st], criterion)[st]), STEP_PARTS)
        l = reference(fly_pops(window_full(LATE, [st], criterion)[st]), STEP_PARTS)
        if e.flies != l.flies:
            raise RuntimeError(f'{st}: the early and late flies differ')
        n = len(e.flies)
        draws = rng.integers(0, n, size=(CHANGE_N_BOOT, n))
        for p in STEP_PARTS:
            r = paired_change(e.parts[p].reindex(columns=od).to_numpy(), l.parts[p].reindex(columns=od).to_numpy(),
                              draws=draws)
            draws_of[(st, PART_KEY[p])] = r['draws']
            for i, o in enumerate(od):
                per.append(dict(criterion=criterion, stage=st, part=PART_KEY[p], odor=o,
                                early=float(e.mean[p][o]), late=float(l.mean[p][o]), change=float(r['change'][i]),
                                lo=float(r['lo'][i]), hi=float(r['hi'][i]),
                                outside=outside_zero(float(r['lo'][i]), float(r['hi'][i]))))
        pe, pl = window_full(EARLY, [st], criterion)[st], window_full(LATE, [st], criterion)[st]
        D = _D()
        re = np.array([D.fly_rate(pe.tables[f], pe.criterion) for f in pe.flies])
        rl = np.array([D.fly_rate(pl.tables[f], pl.criterion) for f in pl.flies])
        ratios = re[draws].mean(axis=1), rl[draws].mean(axis=1)
        q = ((1 - CHANGE_CI) / 2, 1 - (1 - CHANGE_CI) / 2)
        b = ratios[1] / ratios[0]
        rate_rows.append(dict(criterion=criterion, stage=st, rate_early=float(re.mean()), rate_late=float(rl.mean()),
                              late_over_early=float(rl.mean() / re.mean()), lo=float(np.quantile(b, q[0])),
                              hi=float(np.quantile(b, q[1]))))
    tab = pd.DataFrame(per)
    agree = []
    q = ((1 - CHANGE_CI) / 2, 1 - (1 - CHANGE_CI) / 2)
    for part in ('rate', 'mean'):
        b = tab[(tab.stage == 'pn_bouton') & (tab.part == part)].set_index('odor')
        c = tab[(tab.stage == 'kc_claw') & (tab.part == part)].set_index('odor')
        Bd, Cd = draws_of[('pn_bouton', part)], draws_of[('kc_claw', part)]
        rs = np.array([np.corrcoef(Bd[k], Cd[k])[0, 1] for k in range(len(Bd))])
        both = [o for o in od if b.outside[o] != 0 and c.outside[o] != 0]
        agree.append(dict(criterion=criterion, part=part, r=pearson(b.change, c.change),
                          r_lo=float(np.nanquantile(rs, q[0])), r_hi=float(np.nanquantile(rs, q[1])),
                          n_same_sign=int((np.sign(b.change.reindex(od)) == np.sign(c.change.reindex(od))).sum()),
                          n_odors=len(od), outside_both_same=' '.join(o for o in both if b.outside[o] == c.outside[o]),
                          outside_both_opposite=' '.join(o for o in both if b.outside[o] != c.outside[o])))
    return tab, pd.concat([pd.DataFrame(agree), pd.DataFrame(rate_rows)], ignore_index=True, sort=False)


def part_change(log=print) -> pd.DataFrame:
    """Design item 4: part_change.csv (late minus early by odor) and part_change_summary.csv (the agreement and the
    response rates' late over early), at both criterion readings."""
    lock, rul = _gate()
    t0 = time.time()
    tabs, sums = [], []
    for c in CRITERIA:
        t, s = change_rows(c)
        tabs.append(t)
        sums.append(s)
    out = pd.concat(tabs, ignore_index=True)
    _write_csv(out, 'part_change.csv')
    _write_csv(pd.concat(sums, ignore_index=True), 'part_change_summary.csv')
    provenance('part_change', lock, rul, seconds=round(time.time() - t0, 1))
    log(f'change: ({time.time() - t0:.0f} s)')
    return out


# ---------------------------------------------------------------------------
# design item 5: the saved models against each window

def part_models(log=print) -> pd.DataFrame:
    """Design item 5: every variant's stage errors per window, half and criterion reading (part_models.csv: per wiring
    and 'common', the four stages with the boutons and claws read against the window, the stage error and its
    downstream part), and CLASS_READS per window against the held-out half with the classes' rows
    (part_models_classes.json; at both criterion readings)."""
    lock, rul = _gate()
    bad = check_inventory(lock)
    if bad:
        raise ValueError(f"saved runs differ from the lock's inventory: {bad[:5]}")
    register_variants()
    t0 = time.time()
    rec = class_records()
    rows, classes = [], {}
    for half in MODEL_HALVES:
        h = None if half == 'all' else half
        rd = recorded_values(h)
        for c in CRITERIA:
            for w in WINDOWS:
                mega = models_values(w, h, c, recorded=rd)
                for v, vals in mega.items():
                    for wi, x in vals.items():
                        rows.append(dict(window=w, criterion=c, half=half, variant=v, wiring=wi, **x))
                if half == 'held':
                    cl = read_classes(mega, no_step_held(w, c), rec)
                    classes.setdefault(c, {})[w] = {k: (v['cls'] if not k.startswith('_') else v)
                                                    for k, v in cl.items()}
                    classes[c][w]['_detail'] = {k: v['detail'] for k, v in cl.items() if not k.startswith('_')}
            log(f'models: half {half} ({time.time() - t0:.0f} s)')
    out = pd.DataFrame(rows)
    _write_csv(out, 'part_models.csv')
    _write_json(results_dir() / 'part_models_classes.json', classes)
    provenance('part_models', lock, rul, seconds=round(time.time() - t0, 1))
    return out


# ---------------------------------------------------------------------------
# design item 6: beside

def part_beside(log=print) -> pd.DataFrame:
    """Design item 6: the same fly's somata over 0.5 to 3 s against 2 to 8 s: each odor's entries in both strength
    parts and response rate per window at megamat's soma criterion (part_beside.csv), with their correlation and root
    mean square difference (part_beside_summary.csv)."""
    lock, rul = _gate()
    P, D = _P(), _D()
    crit = float(stage_spec('kc_soma')['criterion'])
    per = {}
    rows = []
    for name, win in SAME_FLY_WINDOWS.items():
        arr, cells, od = same_fly_soma(win)
        t = pd.DataFrame(np.nanmean(arr, axis=0), index=cells.astype(str), columns=od).reindex(columns=odors())
        pop = P.Population.from_criterion(t, crit, name=name)
        v = P.population_views(pop, odors(), edges(), list(STEP_PARTS))
        per[name] = v
        for p in STEP_PARTS:
            for o in odors():
                rows.append(dict(window=name, seconds=f'{win[0]:g}-{win[1]:g}', part=PART_KEY[p], odor=o,
                                 entry=float(v[p][o])))
        rows.append(dict(window=name, seconds=f'{win[0]:g}-{win[1]:g}', part='response_rate', odor='all',
                         entry=D.fly_rate(t, crit)))
    out = pd.DataFrame(rows)
    _write_csv(out, 'part_beside.csv')
    a, b = per['record'], per['soma_window']
    summ = [dict(part=PART_KEY[p], r=pearson(a[p], b[p]), rms_difference=_rms((a[p] - b[p]).to_numpy(dtype=float)),
                 criterion=crit) for p in STEP_PARTS]
    _write_csv(pd.DataFrame(summ), 'part_beside_summary.csv')
    provenance('part_beside', lock, rul)
    return out


# ---------------------------------------------------------------------------
# the score

def part_score(log=print) -> dict:
    """The classes (CLASSES) on the stage's criterion, with the matched rate beside, and the outcome (the first of (z),
    (a), (b), (c) that applies; (d) beside): classes.json and tables.md."""
    lock, rul = _gate()
    ip = json.loads((results_dir() / IDENTITY_JSON).read_text())
    s7 = pd.read_csv(results_dir() / 'part_step7.csv')
    mod = pd.read_csv(results_dir() / 'part_models.csv')
    mcl = json.loads((results_dir() / 'part_models_classes.json').read_text())
    res = {}
    for c in CRITERIA:
        grows = step_grows_class(s7[s7.criterion == c])
        beside_all = step_grows_class(s7[s7.criterion == c], sets=('all',))
        a1 = {}
        a1_common = {}
        for w in WINDOWS:
            x = mod[(mod.criterion == c) & (mod.window == w) & (mod.variant == A1)]
            a1[w] = {h: float(x[(x.half == h) & x.wiring.isin(T_WIRINGS)].pn_bouton.mean()) for h in HALVES}
            a1_common[w] = {h: float(x[(x.half == h) & (x.wiring == 'common')].pn_bouton.iloc[0]) for h in HALVES}
        nearer = window_nearer_class(a1)
        carry = {w: v['E142:dendrites_carry'] for w, v in mcl[c].items()}
        turns = class_turns({w: {k: v[k] for k in CLASS_READS} for w, v in mcl[c].items()})
        res[c] = dict(step_grows=grows, step_grows_all_flies=beside_all, window_nearer=nearer,
                      window_nearer_common=window_nearer_class(a1_common), a1_bouton=a1,
                      dendrites_carry_in_window=carry, class_turns=turns,
                      outcome=outcome(bool(ip.get('passed')), grows['holds'], nearer['holds'], turns['holds']))
    rec = dict(experiment=EXPERIMENT, lock_sha256=lock['sha256'], rulings_sha256=rul.get('sha256'),
               reading_of_record='stage', by_criterion=res, outcome=res['stage']['outcome'], host=_host(), time=_now())
    _write_json(results_dir() / 'classes.json', rec)
    o = res['stage']['outcome']
    lines = [f'# E173: the megamat stages in the flies by response window', '',
             f"Outcome ({o['outcome']}): {o['text']}" + (f"; beside ({', '.join(o['beside'])})" if o['beside'] else ''),
             '', '| window | A1 boutons, fit half | A1 boutons, held-out half |', '|---|---:|---:|']
    for w, v in res['stage']['a1_bouton'].items():
        lines.append(f"| {w} | {v['fit']:.3f} | {v['held']:.3f} |")
    (results_dir() / 'tables.md').write_text('\n'.join(lines) + '\n')
    provenance('score', lock, rul)
    log(json.dumps(_jsonable(o)))
    return rec


# ---------------------------------------------------------------------------

PARTS: Dict[str, Callable] = {
    'lock': make_lock, 'identities': identities, 'rulings': lambda log=print: make_rulings_record(),
    'flies': part_flies, 'steps': part_steps, 'change': part_change, 'models': part_models, 'beside': part_beside,
    'score': part_score}


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=list(PARTS))
    a = ap.parse_args(argv)

    def log(msg: str) -> None:
        print(msg, flush=True)
    PARTS[a.part](log=log)


if __name__ == '__main__':
    main()

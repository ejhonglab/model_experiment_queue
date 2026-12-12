#!/usr/bin/env python3
"""E179, the form of the flies' fall over the pulse: whether the boutons' and the claws' responses fall by a common
factor, most where they are strongest or most where they are weakest, in the flies and in the models read at the flies'
pulse (experiment_priorities.md, E179; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-12
03:48; moved by hal 2026-12-12 04:11 on Tom's words of 2026-12-10 11:20; claimed by atlas 2026-12-12 04:12; code by
atlas's Opus code subagent; notes/new_directions_2026-12-12.md).

No simulation, no fit and no search: Remy's per-ROI recordings (data/remy_per_roi/: the per-trial window means, the
noise SDs and, for the indicator's decay, the per-frame files that its source/ holds) and the queue's saved runs (E175's
megamat reads at the flies' 3 s pulse; E176's and E177's as their reads come in). Remy's bouton fly 2022-10-21 fly02
stays out, and no region is given an identity. No reading of record changes, and no model is classed on the megamat
stage error: the classes are of the flies' recordings, and a model's form beside them is a description.

Definitions (the entry's; fixed in experiments/E179_lock.json before any statistic of the flies is read; OPEN_POINTS
say where the code chose a reading the entry does not give):
- a pair: a region and an odor, at the PN boutons (5 flies) or the KC claws (4 flies);
- its strength: its early response (0.5 to 1 s) in baseline-noise units on one repeat; its fall is read on the mean of
  the other two repeats, early and late (2 to 3 s), and each repeat serves once as the strength repeat (`fold_pairs`);
- the thirds: among the pairs above 2 SDs on the strength repeat, thirds of strength within each fly
  (`assign_thirds`);
- a third's fall: late over early of its pairs' mean response (`fly_thirds`, `thirds_fall`);
- the form index: the top third's fall over the bottom third's (`form_index`); 1 for a scaling, under 1 where the
  strongest fall most, over 1 where the weakest do;
- the models: E175's nine arms at the flies' pulse on the eight wirings, each wiring one fly, through the stage's
  reading as E175's `model_fall` reads its fall, the three draws of the measurement noise as the repeats
  (`model_windows`).

Design (the entry's items):
1. identities (`part_identities`, by code state as E176 records them): E173's responders late over early with their
   90 % intervals return from the per-ROI table by this code; E175's saved windows return its rows of the fall;
2. the planted check (`part_planted`): the three forms planted on the flies' own early responses, through the flies'
   noise and a saturating curve; the index must name each;
3. the flies (`part_flies`): the index at the boutons and the claws, with its interval over resampled flies and on the
   halves of the flies; each odor's fall against its early strength beside;
4. the models (`part_models`): the same for E175's nine arms, and E176's and E177's arms as their reads come in
   (`external_arm_reads`);
5. beside (`part_decay`): the indicator's decay after the odor's end, per stage, from the frames: how much of a late
   window the decay of earlier activity could carry.

Parts (CLI `--part`):
- lock: experiments/E179_lock.json and results/E179_fall_form/lock.json, the same bytes, with the sha256 of its
  contents inside (E168's rule: the JSON without 'sha256', 'time' and 'host'); refuses if any statistic of this
  experiment exists. Commit it first;
- identities (after the committed lock): identity_<digest[:12]>.csv and .json for the code state (`code_state`);
- rulings (`--record <json>`): the planner's rulings record, experiments/E179_rulings.json and results/.../rulings.json,
  the same bytes; commit the copy;
- planted, flies, planted_own, models, decay, score (in that order, the rulings'): each refuses until the committed
  rulings record names the lock's sha256, the planner and a ruling for every one of OPEN_POINTS (`require_rulings`),
  and until the identities of the code as it stands are complete and exact (`require_identity`).

The rulings (notes/E179_rulings.md; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-12 04:41;
experiments/E179_rulings.json), before any statistic of the form; the lock stands byte for byte and, where a ruling
differs from it, the ruling is of record. Their eight edits (notes/E179_rulings_draft.md, section 3):
1. a third whose response is gone: a third's fall is read only where its mean early response is above 0, and a bottom
   third's fall at or below 0 under a top third's above 0 gives the index INDEX_OVER, "over every bound" (`index_of`);
2. the flies' readings beside: thirds within each odor, the unresponsive pairs' levels, the index with those levels
   taken out, and the size of the fall (`unresponsive_levels`, `flies_stage`);
3. the planted check curve by curve: (f) reads it with no curve (PLANT_CURVE_F), the two K's a ladder beside it, the
   draws counted by the class read (`planted_confusion`), and the check again at the flies' own size (part
   planted_own);
4. the models' readings: the index in the model's own units before the curve (`own_units_index`), and each window at
   the flies' own single-trial noise (`model_windows`' `window_sd`), each wiring's thirds saved;
5. the models' classes: the arm's index with its wirings as flies (`arm_index`), failed holds
   (`megamat_failed_holds`), the fall beside (`model_classes`);
6. external arms: their rows of the fall, and a read that cannot be read is "not read" with its reason;
7. the letter and the score: (f) stage by stage, (e) only where (f) is at neither stage, (d) worded by planted_own,
   the qualifiers (`outcome`, `qualifiers`, `part_score`);
8. their tests.

Outputs: <shared>/results/E179_fall_form/ (lock.json, identity_*, rulings.json, flies_*, models_*, planted_*,
planted_own*, decay_*, classes.json, provenance_<part>.json).

Holds (CLAUDE.md, the entry): no model is run and no olfsysm change; no input factor changed or searched; only Remy's
processed data, without the bouton fly 2022-10-21 fly02; no region given a glomerulus or an identity; no measure, gate,
class of record or reading of record changes. Concentrations: megamat at 10^-3 in every recording and input used; the
APL16 panel is not read.

Usage (from the repository root, with -m; a few threads, under nice):
    ./venv/bin/python -u -m experiments.E179_fall_form --part lock      # then commit experiments/E179_lock.json
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E179_fall_form \\
        --part identities
    ./venv/bin/python -u -m experiments.E179_fall_form --part rulings --record <json>   # then commit the copy
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E179_fall_form \\
        --part planted|flies|planted_own|models|decay|score [--external E176_threshold_accommodation]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import socket
import time
import warnings
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E179_fall_form'
SCRIPT = 'experiments/E179_fall_form.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E179_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E179_rulings.json'
CANONICAL_NAME = "the form of the flies' fall over the pulse"
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-12 03:48'
ENTRY = ("experiment_priorities.md item E179 (planned by a Fable subagent, claude-fable-5-2, spawned from viki "
         "2026-12-12 03:48; moved by hal 2026-12-12 04:11 on Tom's words of 2026-12-10 11:20; claimed by atlas "
         "2026-12-12 04:12)")
NOTE = 'notes/new_directions_2026-12-12.md'
ANSWER = 'notes/new_directions_2026-12-12_answer.md'
PANEL = 'megamat'
COHORT = 'wild_type'
# test hooks: {'results': ..., 'local': ...} replace the folders
DIRS: Dict[str, Path] = {}

# ---------------------------------------------------------------------------
# the definitions

STAGES: Tuple[str, ...] = ('pn_bouton', 'kc_claw')
ROI_STAGE: Dict[str, str] = {'pn_bouton': 'bouton', 'kc_claw': 'claw'}
NOISE_VAR: Dict[str, str] = {'bouton': 'F', 'claw': 'Fc'}
EARLY, LATE, RECORD = 'early', 'late', 'record'
# the windows (s after odor onset, closed, as data_prep/remy_per_roi_data.py's and E173's) and their columns in
# data/remy_per_roi/window_means.parquet; the pre-odor window and the noise unit are E173's (its P3)
WINDOWS: Dict[str, Tuple[float, float]] = {EARLY: (0.5, 1.0), LATE: (2.0, 3.0), RECORD: (0.5, 3.0)}
PARQUET_WINDOW: Dict[str, str] = {EARLY: 'early', LATE: 'late', RECORD: 'e90'}
PRE = 'pre'
PRE_WINDOW: Tuple[float, float] = (-5.0, -0.2)
CRITERION = 2.0                      # "above 2 SDs": the stage lock's criterion of the boutons and claws, strictly above
N_REPEATS = 3
THIRDS: Tuple[int, ...] = (0, 1, 2)
THIRD_NAMES: Dict[int, str] = {0: 'bottom', 1: 'middle', 2: 'top'}
MIN_PAIRS_FOR_THIRDS = 3             # a fly's fold with fewer pairs above the criterion gives no thirds
# the rulings' edit 1: the index where the bottom third's response is gone, "over every bound" (finite, so quantiles,
# classes and JSON need no special case); tables and logs write any index at or above INDEX_OVER_SHOWN so
INDEX_OVER = 1e9
INDEX_OVER_SHOWN = 1e6
INDEX_OVER_WORDS = 'over every bound'
# the readings of the flies' thirds (the rulings' edit 2): of record, within each odor, the unresponsive levels out
THIRD_READINGS: Tuple[str, ...] = ('record', 'within_odor', 'shift_out')
SCALING_BOUNDS: Tuple[float, float] = (0.8, 1.25)
CI = 0.9
N_BOOT = 1000                        # E173's CHANGE_N_BOOT
BOOT_SEED = 0                        # E173's CHANGE_SEED: the same 1000 resamples of flies as E173's intervals
HALF_SEED = 0                        # E136's HALF_SEED (split_names, FIT_PART 0)
HALVES: Tuple[str, ...] = ('fit', 'held')
MIN_WIRINGS = 6                      # "an arm has the flies' form": on 6 of 8 wirings
MIN_WIRINGS_T = 3                    # for an arm read on T's four wirings only (OPEN_POINTS 'model_class')

CLASS_ORDER: Tuple[str, ...] = ('scaling', 'compression', 'subtraction')
NOT_TOLD = 'not_told_apart'
CLASS_NAMES: Dict[str, str] = {'scaling': 'a scaling', 'compression': 'a compression', 'subtraction': 'a subtraction',
                               NOT_TOLD: 'not told apart'}
CLASSES: Dict[str, dict] = {
    'scaling': dict(name='a scaling', rule="the index's 90 % interval lies within 0.8 to 1.25, and the index does on "
                                           "both halves of the flies", bounds=list(SCALING_BOUNDS)),
    'compression': dict(name='a compression', rule='the interval lies under 1, and the index does on both halves'),
    'subtraction': dict(name='a subtraction', rule='the interval lies over 1, and the index does on both halves'),
    NOT_TOLD: dict(name='not told apart', rule='otherwise'),
    'has_flies_form': dict(name="an arm has the flies' form",
                           rule="its index lies inside the flies' interval at that stage on 6 of 8 wirings",
                           min_wirings=MIN_WIRINGS, n_wirings=8),
}
LETTER_OF_CLASS: Dict[str, str] = {'scaling': 'a', 'compression': 'b', 'subtraction': 'c', NOT_TOLD: 'd'}
OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails. It stops.',
    'a': ('A scaling. An adaptation of the input is the form that the flies show. An olfsysm option for it, off by '
          'default, would be a new proposal.'),
    'b': "A compression. The depletion's form. E177's slowed arms are then its test.",
    'c': ("A subtraction. An inhibition that builds or a threshold. At the KC that is E176's; before the claws it would "
          'be a new proposal.'),
    'd': ("Not told apart. Five and four flies do not decide the form, and the choice of a mechanism rests on E177's "
          'reads.'),
    'e': "The boutons and the claws differ in form. The claws' larger fall is then made after the boutons.",
    'f': 'The planted check fails. The index cannot be read through the indicator, and every class is a description.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c', 'd')
BESIDE: Tuple[str, ...] = ('e', 'f')
CHANCES: Dict[str, str] = {'z': '1 in 20', 'a': '3 in 10', 'b': '1 in 6', 'c': '1 in 4', 'd': '1 in 4',
                           'e': '1 in 3', 'f': '1 in 5'}

# the models: E175's nine arms (its ARMS, checked against it) on E136's eight wirings, megamat at the flies' 3 s pulse
E175 = 'E175_flies_pulse_stages'
E175_ARMS: Tuple[str, ...] = ('family', 'calyx1000', 'fitted', 'family-dep0.01', 'family-dep0.03', 'family-ceil3',
                              'calyx1000-dep0.01', 'calyx1000-dep0.03', 'calyx1000-ceil3')
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
MODEL_PULSE = 3.0
# the files of a saved read that the models' reader loads (E175's layout, APL on only)
MODEL_STAGE_FILES: Tuple[str, ...] = ('bouton', 'claw')
MODEL_WINDOW_FILES: Tuple[str, ...] = ('win', 'pre', 'pre_settled', 'early_win', 'late_win')
# the beside reading of the models' noise: the late window's draws from another generator (OPEN_POINTS 'model_noise')
LATE_NOISE_OFFSET = 1000
# E176's and E177's arms, as their reads come in (OPEN_POINTS 'external_arms')
EXTERNAL: Dict[str, str] = {'E176': 'E176_threshold_accommodation', 'E177': 'E177_bouton_depletion_pulses'}

# the planted check
PLANT_FORMS: Tuple[str, ...] = ('scaling', 'compression', 'subtraction')
PLANT_CURVES: Dict[str, Optional[float]] = {'q90': 0.90, 'none': None, 'q99': 0.99}
PLANT_CURVE = 'q90'                  # the lock's curve of record (kept as the lock's constant)
N_PLANT_DRAWS = 20
PLANT_SEED = 0
PLANT_NAMED_MIN = 18                 # a form is named where its class is the form on 18 of the 20 draws
N_SIZE_BISECT = 200
# the rulings' edit 3: (f) reads the check with no curve; the two K's are a ladder beside it, in no letter; a stage's
# class is qualified where another planted form reads as it on PLANT_CONFUSED_MIN draws or more
PLANT_CURVE_F = 'none'
PLANT_LADDER: Tuple[str, ...] = ('q99', 'q90')
PLANT_CONFUSED_MIN = N_PLANT_DRAWS - PLANT_NAMED_MIN + 1
NO_FALL_TO_PLANT = 'no fall to plant'

# the indicator's decay (beside)
ODOR_END = 3.0
EARLY_END = WINDOWS[EARLY][1]
DECAY_FIT: Tuple[float, float] = (3.2, 6.0)
FRAME_GRID: Tuple[float, float, float] = (-5.0, 19.8, 0.2)

# the identities
E173 = 'E173_stage_windows'
E173_SUMMARY = 'part_change_summary.csv'
E175_FALL = 'score_fall.csv'
IDENTITY_TOL = 1e-12
QUOTED_TOL = 0.005                   # the entry's numbers are given to two decimals
# the entry's table, as quoted
QUOTED_E173: Dict[str, Dict[str, float]] = {'pn_bouton': dict(late_over_early=0.68, lo=0.62, hi=0.73),
                                            'kc_claw': dict(late_over_early=0.50, lo=0.46, hi=0.58)}
QUOTED_E175: Dict[str, Tuple[float, float]] = {'pn_bouton': (0.86, 0.96), 'kc_claw': (0.88, 0.96)}
E173_COLUMNS: Tuple[str, ...] = ('rate_early', 'rate_late', 'late_over_early', 'lo', 'hi', 'fly_min', 'fly_max')
E175_COLUMNS: Tuple[str, ...] = ('early', 'late', 'ratio', 'n_regions_record', 'n_regions_early', 'n_regions_late')
IDENTITIES: Dict[str, str] = {
    '1_e173': ("E173's responders late over early at the boutons and the claws, with their 90 % intervals over "
               "resampled flies and the range of the flies' own, return from the per-ROI table by this code "
               "(`fly_windows`, `rate_fall`, `boot_draws`) to IDENTITY_TOL against E173's part_change_summary.csv "
               "(criterion 'stage'), and to the entry's two decimals"),
    '2_e175': ("E175's rows of the fall (score_fall.csv: per arm, wiring and stage the response rate early and late, "
               "their ratio and the regions each window keeps) return from its saved windows by this code "
               "(`load_on_run`, `model_windows`) to IDENTITY_TOL; the mean of the three noise trials is the "
               "population E175's reading gives, exactly; the early, late and record windows keep the same regions; "
               "the range over the arms and wirings is the entry's 0.86 to 0.96 / 0.88 to 0.96 at two decimals"),
}

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='windows',
         point="the strength's 'early response' and the fall's 'late'",
         chosen=("E173's windows: early 0.5 to 1.0 s (the frames at 0.6, 0.8 and 1.0 s), late 2.0 to 3.0 s (the six "
                 "frames 2.0 to 3.0 s), closed, as data/remy_per_roi/window_means.parquet holds them ('early', 'late'); "
                 "each the window mean minus the pre-odor mean (-5 to -0.2 s) over the ROI's pre-odor noise SD (F at "
                 "the boutons, Fc at the claws), E173's window_trials"),
         why=("the entry's table is E173's responders late (2 to 3 s) over early (0.5 to 1 s); E173's ruling on its P3 "
              "kept one pre-odor level and one noise unit in every window, so the early window's three frames are "
              "noisier in that unit than the late window's six")),
    dict(id='above_2sd',
         point="'the pairs above 2 SDs on the strength repeat'",
         chosen="the strength repeat's early response strictly above 2.0, the stage lock's criterion, as the flies' "
                "responses are read (above, not at)",
         why="the stage's criterion of record for the boutons and claws is 2.0 baseline-noise SDs, read strictly"),
    dict(id='folds',
         point="'each repeat serves once' and how the three folds are combined",
         chosen=("three folds: fold r takes repeat r as the strength repeat and reads a pair's early and late "
                 "responses as their means over the other two repeats (NaN-aware; a pair whose strength repeat or "
                 "whose other repeats are missing is out of that fold); a pair enters every fold in which it is above "
                 "the criterion, so it can be counted up to three times, possibly in different thirds; the folds' "
                 "entries are pooled within each fly"),
         why=("no pair is chosen on what is read: within a fold the strength and the reads are of different trials; "
              "pooling the folds uses every repeat once as the strength repeat, as the entry says; the index per "
              "fold goes beside")),
    dict(id='thirds',
         point="'thirds of strength within each fly'",
         chosen=("within each fly and fold, the pairs above the criterion ranked by strength (a stable sort: ties keep "
                 "the region-then-odor order of the per-ROI table), third k = floor(3 rank / n) for ranks 0 to n - 1 "
                 "from the weakest (with n not a multiple of three the bottom third takes the extra pair, then the "
                 "middle); a fold with fewer than 3 such pairs gives no thirds"),
         why="each fold's strength repeat differs, so the thirds are made where the strength is read"),
    dict(id='pooling',
         point="'a third's fall: late over early of its pairs' mean response' over the flies",
         chosen=("per fly, a third's mean early and mean late response over its (fold, pair) entries; the stage's "
                 "fall of a third the mean over flies of the late means over the mean over flies of the early means "
                 "(each fly counted equally; a fly without an entry in a third is left out of that third); the index "
                 "the top third's fall over the bottom third's. Beside: each fly's own index, the index with every "
                 "(fly, fold, pair) entry weighted equally, and the index of each fold alone"),
         why=("a ratio of mean responses, as the entry writes it, not a mean of ratios; flies weighted equally, the "
              "convention of the stage readings (fly_weighting 'fly') and of E173's response rates")),
    dict(id='resampling',
         point="'intervals over resampled flies'",
         chosen=("E173's own 1000 resamples of flies (numpy default_rng(0): the boutons' 1000 x 5 draws, then the "
                 "claws' 1000 x 4, as E173's change_rows draws them), the same flies for both windows and every "
                 "third; the 90 % interval the 5th and 95th percentiles (numpy's linear quantile); a draw whose bottom "
                 "or top third is empty is dropped and counted"),
         why=("the draws whose response-rate interval identity 1 returns; five bouton flies give 126 distinct "
              "resamples and four claw flies 35 (E173's ruling on its P13), so an interval is coarse, and the "
              "halves of two and three flies coarser still")),
    dict(id='halves',
         point="'the index does on both halves of the flies'",
         chosen=("E136's halves (split_names: kcq.population_fit.split_halves(n, 1, 0), FIT_PART 0) of each stage's "
                 "flies in the population's order (sorted): the boutons' fit half 2 flies and held half 3, the claws' "
                 "2 and 2 (named in the lock); the index on each half as on all flies"),
         why="E173 read its classes on E136's halves; the halves are of the flies, not of the pairs"),
    dict(id='class_order',
         point=("the classes can overlap: an interval within 0.8 to 1.25 can also lie wholly under or over 1; and the "
                "bounds' ends"),
         chosen=("the first in the entry's order (a scaling, a compression, a subtraction, then not told apart), every "
                 "class whose condition holds listed beside, and an overlap written '<class>, also <other>' and "
                 "counted a near-tie; 'within 0.8 to 1.25' inclusive (0.8 <= the 5th percentile and the 95th <= "
                 "1.25, each half's index in [0.8, 1.25]); 'under 1' and 'over 1' strict (the 95th percentile < 1, "
                 "each half's index < 1; the 5th > 1, each half's > 1); an index that is not finite gives 'not told "
                 "apart'"),
         why="the outcomes read 'the first that applies' in the same order; an interval within the scaling's bounds "
             "and under 1 is a mild compression that the entry calls a scaling"),
    dict(id='letter',
         point="'per stage, the boutons' giving the letter', and (e) and (f) beside",
         chosen=("(z) where an identity record of the code that reads is not exact; else the boutons' class gives "
                 "(a) a scaling, (b) a compression, (c) a subtraction or (d) not told apart; (e) beside where both "
                 "stages are told apart and their classes differ (where one is told apart and the other not, that is "
                 "named beside and is not (e)); (f) beside where the planted check fails at either stage, and every "
                 "class is then written as a description; the letter is not given while the planted check is unread"),
         why="the entry's 'the first that applies; (e) and (f) beside'"),
    dict(id='models_reading',
         point="'each saved arm at the flies' pulse, through the stage's reading as E173 reads it'",
         chosen=("E175's nine arms on the eight wirings, megamat at 3 s, read as E175's model_fall reads its fall "
                 "(identity 2 returns its rows): the stage's reading of record (kcq.stage_readings DEFAULT_READINGS: "
                 "the boutons of the 28 shared glomeruli unpooled, the claws pooled in regions of 14 within a "
                 "glomerulus), the curve set once on the window of record against all the stage's flies (APL on) and "
                 "applied unchanged to the early and late windows, the flies' residual noise of the window of record "
                 "(three trials, kcq.stage_readings' NOISE_SEED + the wiring's index), the criterion 2.0; the three "
                 "noise trials are the three repeats; each wiring is one fly; a wiring whose early, late and record "
                 "windows keep different regions is 'not read'"),
         why=("E173 sets the curve again in each window against that window's flies, which maps each window onto the "
              "flies' distribution and removes the model's own fall (E175's ruling on windows_against_windows: "
              "'with the curve set again in each window ... it holds no level'); one curve keeps it, and the mean of "
              "the three trials is E175's reading of record")),
    dict(id='model_noise',
         point="'three draws of the measurement noise as the repeats': the early and late windows' draws",
         chosen=("as the reading draws them: one generator per window seeded alike and of the same shape, so a "
                 "repeat's standard-normal draws are the same in the early and the late window (the SD the window of "
                 "record's); beside, the late window's draws from another generator (seed + 1000), and the model "
                 "without noise (the strength and the fall both on the curve's values)"),
         why=("the reading of record, whose trial means identity 2 returns; the flies' early and late windows of one "
              "trial share slow noise, which shared draws take as whole and independent draws as none; the early "
              "window's own noise (three frames) is larger than the record's (thirteen), which neither reading "
              "adds")),
    dict(id='model_class',
         point="'an arm has the flies' form: its index lies inside the flies' interval at that stage on 6 of 8 "
               "wirings'",
         chosen=("each wiring's index (its three trials, its own thirds) inside the flies' 90 % interval at the stage, "
                 "inclusive, counted over the eight wirings; a wiring 'not read' (regions differ, an empty bottom or "
                 "top third) counts as neither; a count of 5 or 6 of 8 is a near-tie; beside, the count inside the "
                 "range of the flies' own indices, and the arm's index with its eight wirings as flies; an arm read "
                 "on T's four wirings only (E176's step 1) needs 3 of 4, written 'on T's four'; a description, in no "
                 "letter"),
         why="the entry's class; E176's step 1 reads T only"),
    dict(id='external_arms',
         point="'E176's and E177's arms as their reads come in'",
         chosen=("their megamat reads at 3 s (their reads tables' rows with panel 'megamat' and pulse 3.0, the last "
                 "row per tag) in E175's layout (outputs/<exp>/read/, then the archive's read/), read as "
                 "'models_reading' says, once their lock and rulings are committed and every wiring an arm is read on "
                 "is in; each arm's class as 'model_class' says; no arm of theirs is named by this lock, and their "
                 "files' sha256 go into the part's provenance"),
         why="the entry adds them as their reads come in; E177's script is a stub at this lock"),
    dict(id='planted_base',
         point="'the three forms planted on the flies' own early responses'",
         chosen=("per fly, the flies' trial-mean early responses (the mean of the three repeats, every region and "
                 "odor, baseline-noise units) as the planted early truth; the planted late truth the form of it; "
                 "both through the saturating curve, then three trials of each window with the flies' noise; then "
                 "the pairs, thirds, index, interval (E173's resamples), halves and class exactly as on the flies"),
         why="the flies' own distribution of strengths, regions and odors; no late window of the flies is read"),
    dict(id='planted_forms',
         point='the planted forms and their sizes',
         chosen=("a scaling, late = a x; a compression (most from the strongest: a depletion's or a saturation's), "
                 "late = x / (1 + max(x, 0) / K); a subtraction (most from the weakest: a threshold's or an "
                 "inhibition that builds), late = max(x - d, 0) where x > 0 and x elsewhere; each form's size solved "
                 "(bisection, 200 steps; a = the target) so that its overall fall, the mean over flies of the late "
                 "truth over the mean over flies of the early truth over the pairs whose early truth is above 2 SDs, "
                 "is the stage's responders' fall of record (E173's late over early at the stage's criterion, which "
                 "identity 1 returns: 0.678 at the boutons, 0.505 at the claws)"),
         why="one size per stage, of the flies' magnitude and of record, so that the forms differ in shape only"),
    dict(id='saturating_curve',
         point="'a saturating curve'",
         chosen=("s(x) = x / (1 + |x| / K): slope 1 at 0, half its linear value at x = K; K the 90th percentile of the "
                 "stage's planted early truths above 2 SDs (pooled over its flies); applied alike to the early and "
                 "late truths before the noise; beside, no curve and K at the 99th percentile"),
         why=("no measurement on hand fixes the indicator's saturation in baseline-noise units; at the 90th "
              "percentile the strongest tenth are compressed by half or more, a strong curve, which a scaling of the "
              "truth turns into an index above 1; the two beside say how much of a failure is the curve's")),
    dict(id='planted_noise',
         point="'through the flies' noise', and what 'the index must name each' takes",
         chosen=("independent Gaussian noise on each of three trials per window, the SD the flies' single-trial "
                 "residual in that window (each trial's residual from its region's and odor's trial mean, pooled over "
                 "the stage's flies, regions and odors with the n / (n - 1) correction, kcq.stage_readings' "
                 "'residual'); the early and late noises independent; the same standard-normal draws for the three "
                 "forms and the three curves; 20 draws (default_rng([0, stage, draw])); a form is named at a stage "
                 "where its class is that form on at least 18 of the 20 draws; the planted check fails where a form "
                 "is not named at either stage under the curve of record"),
         why="a planted form is named by the same classes as the flies', over noise draws, not by one draw"),
    dict(id='decay',
         point="'the indicator's decay after the odor's end, per stage, from the frames'",
         chosen=("per fly, from its per-frame file (F at the boutons, Fc at the claws, minus each trial's pre-odor "
                 "mean, over the ROI's noise SD), the mean trace over the pairs whose trial-mean response over the "
                 "window of record (0.5 to 3 s) is above 2 SDs; tau from a least-squares fit through the origin of "
                 "log(trace / trace at 3.0 s) on t - 3.0 over the frames 3.2 to 6.0 s where the trace is positive; "
                 "the share of the late window that the decay alone could carry, the early window's level times the "
                 "mean over the late window's frames of exp(-(t - 1.0) / tau) over the late window's level; per fly, "
                 "and by thirds of the window-of-record strength beside; the stage's mean and range over flies"),
         why=("'how much of a late window is the decay of earlier activity': the activity of the early window, were it "
              "to stop at its end, carried into the late window by the decay seen after the odor; the decay after "
              "the odor's end holds the cells' own offset too, so tau describes the signal's decay and bounds the "
              "indicator's from above; a description, in no class")),
    dict(id='odors_beside',
         point="'each odor's fall against its early strength, beside'",
         chosen=("per stage and odor, over the (fly, fold, pair) entries of the odor above the criterion: the mean "
                 "strength, the fall (the mean over flies of the late means over that of the early means, as "
                 "'pooling'), the entries and the flies; a table, no correlation and no class"),
         why='a description, as the entry places it'),
    dict(id='identity_tolerance',
         point="'to E173's recorded precision or exactly'",
         chosen=("exactly: every value within 1e-12 of E173's part_change_summary.csv (criterion 'stage') and of "
                 "E175's score_fall.csv, and the entry's two-decimal numbers as their rounding (within 0.005); a "
                 "failure of either is (z)"),
         why="the files of record hold the unrounded values"),
)

HOLDS: Tuple[str, ...] = (
    'no model is run and no olfsysm change; no input factor changed or searched; no connectome table read',
    "Remy's processed data without the bouton fly 2022-10-21 fly02; no region given a glomerulus or an identity",
    'no measure, gate, class of record or reading of record changes; no model is classed on the megamat stage error',
    'megamat at 10^-3 in every recording and input used; the APL16 panel is not read',
)

# the code the identities and the parts rest on; `code_state` hashes them, and the identities are made for each state
CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E173_stage_windows.py', 'experiments/E175_flies_pulse_stages.py',
    'experiments/E119_stages_per_roi.py', 'experiments/E90_model_stages.py', 'data_prep/remy_per_roi_data.py',
    'data_prep/stage_population_data.py', 'kcq/stage_readings.py', 'kcq/population_fit.py',
    'experiments/E134_lock.json')


# ---------------------------------------------------------------------------
# paths and small helpers

def results_dir() -> Path:
    """<shared>/results/E179_fall_form/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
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
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = results_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


def _rel(p: Path) -> str:
    return str(p).replace(str(H.shared_dir()), '<shared>').replace(str(H.HERE), '<repo>')


def _abs(s: str) -> Path:
    return Path(s.replace('<shared>', str(H.shared_dir())).replace('<repo>', str(H.HERE)))


def _file_record(files: Mapping[str, Path]) -> dict:
    return {k: dict(path=_rel(Path(v)), bytes=Path(v).stat().st_size, sha256=_sha256_file(Path(v)))
            for k, v in files.items()}


def _lock_sha(rec: Mapping) -> str:
    """E168's rule: the sha256 of the JSON (sorted keys) without 'sha256', 'time' and 'host'."""
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(_jsonable(body), sort_keys=True).encode()).hexdigest()


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def _nanmean(a: np.ndarray, axis: int) -> np.ndarray:
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmean(a, axis=axis)


def _D():
    from data_prep import stage_population_data as D
    return D


def _E173():
    from experiments import E173_stage_windows as E173M
    return E173M


def _P():
    from experiments import E175_flies_pulse_stages as P
    return P


def _R():
    from kcq import stage_readings as R
    return R


def odors() -> List[str]:
    """The megamat panel's 17 odors, in panel order."""
    return list(_D().MEGAMAT_ODORS)


def open_point(pid: str) -> str:
    """The reading OPEN_POINTS chose for a point."""
    return next(p['chosen'] for p in OPEN_POINTS if p['id'] == pid)


# ---------------------------------------------------------------------------
# the definitions (pure functions, tested on planted values)

def fold_pairs(early: np.ndarray, late: np.ndarray, criterion: float = CRITERION) -> pd.DataFrame:
    """One fly's pairs fold by fold (OPEN_POINTS 'folds'): for each repeat r as the strength repeat, the pairs (unit,
    odor) whose early response on r is above `criterion` (strictly), with their strength and their early and late
    responses read as the means over the other repeats (NaN-aware; a pair missing its strength or its reads is out).

    Args:
        early, late: repeats x units x odors, in baseline-noise units.
        criterion: the response criterion.

    Returns:
        Rows fold, unit, odor (indices), strength, early, late, in fold, then unit, then odor order.
    """
    E, L = np.asarray(early, dtype=float), np.asarray(late, dtype=float)
    if E.shape != L.shape or E.ndim != 3:
        raise ValueError(f'early {E.shape} and late {L.shape} must be the same repeats x units x odors')
    n_rep = E.shape[0]
    if n_rep < 2:
        raise ValueError('the folds need two repeats or more')
    rows = []
    for r in range(n_rep):
        others = [j for j in range(n_rep) if j != r]
        s = E[r]
        e = _nanmean(E[others], axis=0)
        l_ = _nanmean(L[others], axis=0)
        with np.errstate(invalid='ignore'):
            ok = np.isfinite(s) & (s > criterion) & np.isfinite(e) & np.isfinite(l_)
        u, o = np.nonzero(ok)
        rows.append(pd.DataFrame(dict(fold=r, unit=u, odor=o, strength=s[u, o], early=e[u, o], late=l_[u, o])))
    return pd.concat(rows, ignore_index=True)


def assign_thirds(pairs: pd.DataFrame, min_pairs: int = MIN_PAIRS_FOR_THIRDS,
                  by: Sequence[str] = ('fold',)) -> pd.Series:
    """The third of each pair within its fold (OPEN_POINTS 'thirds'): 0 bottom, 1 middle, 2 top, by rank of strength
    from the weakest (a stable sort, ties in the pairs' order), third = floor(3 rank / n); -1 for every pair of a group
    with fewer than `min_pairs` pairs. `by` ('fold', 'odor') ranks within each odor of a fold (the rulings' edit 2,
    thirds within each odor)."""
    out = pd.Series(-1, index=pairs.index, dtype=int)
    if not len(pairs):
        return out
    for _, g in pairs.groupby(list(by), sort=False):
        n = len(g)
        if n < min_pairs:
            continue
        order = np.argsort(g['strength'].to_numpy(dtype=float), kind='stable')
        rank = np.empty(n, dtype=int)
        rank[order] = np.arange(n)
        out.loc[g.index] = (3 * rank) // n
    return out


def fly_thirds(pairs: pd.DataFrame, thirds: Optional[pd.Series] = None) -> pd.DataFrame:
    """Per third (index 0, 1, 2), the fly's mean early and mean late response over its (fold, pair) entries ('early',
    'late', NaN where empty) and their number ('n'). `thirds` defaults to `assign_thirds(pairs)`."""
    th = assign_thirds(pairs) if thirds is None else thirds
    rows = []
    for k in THIRDS:
        m = (th == k).to_numpy()
        n = int(m.sum())
        rows.append(dict(third=k, early=float(pairs['early'].to_numpy()[m].mean()) if n else np.nan,
                         late=float(pairs['late'].to_numpy()[m].mean()) if n else np.nan, n=n))
    return pd.DataFrame(rows).set_index('third')


def thirds_arrays(per_fly: Mapping[str, pd.DataFrame], flies: Sequence[str]
                  ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The flies' thirds as arrays (flies x thirds): the early means, the late means and whether the fly has an entry
    in the third."""
    E = np.full((len(flies), len(THIRDS)), np.nan)
    L = np.full_like(E, np.nan)
    for i, f in enumerate(flies):
        t = per_fly[f]
        for k in THIRDS:
            if k in t.index and t.loc[k, 'n'] > 0:
                E[i, k], L[i, k] = float(t.loc[k, 'early']), float(t.loc[k, 'late'])
    return E, L, np.isfinite(E) & np.isfinite(L)


def falls_from_arrays(E: np.ndarray, L: np.ndarray, M: np.ndarray) -> np.ndarray:
    """Each third's fall from flies x thirds arrays (or draws x flies x thirds): the mean over the flies that have the
    third of the late means over the same of the early means; NaN where none has it or the early mean is not above 0
    (the rulings' edit 1)."""
    cnt = M.sum(axis=-2)
    with np.errstate(invalid='ignore', divide='ignore'):
        me = np.where(M, E, 0.0).sum(axis=-2) / cnt
        ml = np.where(M, L, 0.0).sum(axis=-2) / cnt
        out = ml / me
    return np.where((cnt > 0) & (me > 0), out, np.nan)


def index_of(top, bottom):
    """The index from the top and bottom thirds' falls (the rulings' edit 1), on floats or arrays: NaN where either is
    not finite; top / bottom where bottom > 0; INDEX_OVER ("over every bound") where bottom <= 0 < top; NaN where both
    are at or below 0."""
    t, b = np.asarray(top, dtype=float), np.asarray(bottom, dtype=float)
    fin = np.isfinite(t) & np.isfinite(b)
    with np.errstate(invalid='ignore', divide='ignore'):
        r = t / b
    out = np.where(fin & (b > 0), r, np.where(fin & (b <= 0) & (t > 0), INDEX_OVER, np.nan))
    return float(out) if out.ndim == 0 else out


def fmt_index(x, spec: str = '.3f') -> str:
    """An index as tables and logs write it: INDEX_OVER_WORDS at or above INDEX_OVER_SHOWN."""
    x = float(x)
    if not np.isfinite(x):
        return 'not read'
    return INDEX_OVER_WORDS if x >= INDEX_OVER_SHOWN else format(x, spec)


def thirds_fall(per_fly: Mapping[str, pd.DataFrame], flies: Optional[Sequence[str]] = None) -> Dict[int, float]:
    """Each third's fall over a set of flies (OPEN_POINTS 'pooling'): the mean over flies of the late means over the mean
    over flies of the early means, a fly without an entry in a third left out of it. `flies` may repeat a fly (a
    resample); default every fly of `per_fly`. NaN for a third no fly has."""
    flies = list(per_fly) if flies is None else list(flies)
    f = falls_from_arrays(*thirds_arrays(per_fly, flies))
    return {k: float(f[k]) for k in THIRDS}


def form_index(falls: Mapping[int, float]) -> float:
    """The top third's fall over the bottom third's, by `index_of` (INDEX_OVER where the bottom third's fall is at or
    below 0 under a top third's above 0; NaN where either is not read or both are at or below 0)."""
    return index_of(float(falls.get(2, np.nan)), float(falls.get(0, np.nan)))


def stage_index(per_fly: Mapping[str, pd.DataFrame], flies: Optional[Sequence[str]] = None) -> float:
    """The form index over a set of flies (`thirds_fall`, `form_index`)."""
    return form_index(thirds_fall(per_fly, flies))


def resampled_index(per_fly: Mapping[str, pd.DataFrame], flies: Sequence[str], draws: np.ndarray,
                    ci: float = CI) -> dict:
    """The index over resampled flies (OPEN_POINTS 'resampling'): `draws` (n_draws x n_flies) indexes into `flies`
    (the population's order). Returns 'lo' and 'hi' (the `ci` interval, numpy's linear quantiles over the draws whose
    index is finite), 'n_draws', 'n_dropped' (draws whose index is not read: an empty or unread bottom or top third)
    and 'values' (INDEX_OVER where a draw's bottom third's response is gone, `index_of`)."""
    flies = list(flies)
    E, L, M = thirds_arrays(per_fly, flies)
    d = np.asarray(draws)
    f = falls_from_arrays(E[d], L[d], M[d])                                   # draws x thirds
    vals = np.atleast_1d(index_of(f[:, 2], f[:, 0]))
    ok = np.isfinite(vals)
    q = ((1 - ci) / 2, 1 - (1 - ci) / 2)
    lo, hi = (float(np.quantile(vals[ok], q[0])), float(np.quantile(vals[ok], q[1]))) if ok.any() else (np.nan, np.nan)
    return dict(lo=lo, hi=hi, n_draws=int(len(vals)), n_dropped=int((~ok).sum()), values=vals)


def form_class(lo: float, hi: float, halves: Sequence[float], bounds: Tuple[float, float] = SCALING_BOUNDS) -> dict:
    """The stage's class (OPEN_POINTS 'class_order') from the index's interval (lo, hi) and its value on each half of
    the flies: the first of 'scaling', 'compression', 'subtraction' whose condition holds, else NOT_TOLD.

    Returns:
        'cls', 'name', 'holds' (every class whose condition holds, in order), 'overlap' (more than one holds) and
        'written' (the class, with 'also <other>' for an overlap).
    """
    hv = [float(h) for h in halves]
    vals = [float(lo), float(hi)] + hv
    holds = []
    if all(np.isfinite(vals)) and hv:
        if bounds[0] <= lo and hi <= bounds[1] and all(bounds[0] <= h <= bounds[1] for h in hv):
            holds.append('scaling')
        if hi < 1 and all(h < 1 for h in hv):
            holds.append('compression')
        if lo > 1 and all(h > 1 for h in hv):
            holds.append('subtraction')
    cls = holds[0] if holds else NOT_TOLD
    written = CLASS_NAMES[cls] + ''.join(f', also {CLASS_NAMES[h]}' for h in holds[1:])
    return dict(cls=cls, name=CLASS_NAMES[cls], holds=holds, overlap=len(holds) > 1, written=written)


def has_flies_form(indices: Mapping[str, float], lo: float, hi: float, min_wirings: int = MIN_WIRINGS,
                   wirings: Optional[Sequence[str]] = None, fly_range: Optional[Tuple[float, float]] = None) -> dict:
    """"An arm has the flies' form" (OPEN_POINTS 'model_class'): its index (per wiring, NaN where not read) inside the
    flies' interval [lo, hi] (inclusive) on `min_wirings` of `wirings` (default the keys of `indices`). Beside: the
    count inside the range of the flies' own indices (`fly_range`) and `near_tie` where the count is at the need or one
    under it."""
    ws = list(indices) if wirings is None else list(wirings)
    v = {w: float(indices.get(w, np.nan)) for w in ws}
    read = [w for w in ws if np.isfinite(v[w])]
    inside = sum(1 for w in read if lo <= v[w] <= hi)
    out = dict(wirings=ws, inside=int(inside), not_read=[w for w in ws if w not in read], min_wirings=int(min_wirings),
               has=bool(inside >= min_wirings), near_tie=bool(inside in (min_wirings - 1, min_wirings)))
    if fly_range is not None:
        out['inside_range'] = int(sum(1 for w in read if fly_range[0] <= v[w] <= fly_range[1]))
    return out


D_READINGS: Dict[bool, str] = {False: 'not decided by five and four flies', True: 'between the planted forms'}
A_OVERLAP_TEXT: Dict[str, str] = {
    'compression': 'A fall by nearly a common factor, with the strongest falling somewhat more.',
    'subtraction': 'A fall by nearly a common factor, with the weakest falling somewhat more.'}


def outcome(identities_exact: bool, classes: Mapping[str, Mapping], planted_by_stage: Optional[Mapping[str, bool]],
            own_by_stage: Optional[Mapping[str, Optional[bool]]] = None) -> dict:
    """The letter (OPEN_POINTS 'letter' as ruled, the rulings' edit 7).

    Args:
        identities_exact: the identity record of the code state that reads is exact; (z) otherwise.
        classes: per stage its class (`form_class`'s dict: 'cls', 'holds').
        planted_by_stage: per stage whether every planted form is named there with no curve (PLANT_CURVE_F; the
            summary's `passes_by_stage`); None while the check is unread (no letter then).
        own_by_stage: the same at the flies' own size (part planted_own; a stage with no fall to plant None); words
            (d) ('d_reading'); None while unread.

    Returns:
        'letter' (the boutons' class: (a) to (d)), 'text' (under (a) with an overlap, the overlap's wording), 'beside'
        ('e', 'f'), 'f_stages' (the stages where a planted form is not named with no curve), 'descriptions' (the
        stages whose class is then a description; 'letter_is_description' where the boutons' is), 'e_not_given' (the
        stages where (f) blocks an (e) the classes would give), 'e_near_tie' (the two stages' classes that hold share
        one), 'd_reading', 'one_stage_told_apart'.
    """
    if not identities_exact:
        return dict(letter='z', text=OUTCOMES['z'], beside=[], f_stages=[], descriptions=[])
    if planted_by_stage is None or any(s not in classes for s in STAGES) or \
            any(s not in planted_by_stage for s in STAGES):
        return dict(letter=None, text='not read: the planted check with no curve, or a stage, is unread', beside=[],
                    f_stages=[], descriptions=[])
    cb, cc = classes['pn_bouton']['cls'], classes['kc_claw']['cls']
    letter = LETTER_OF_CLASS[cb]
    f_stages = [s for s in STAGES if not planted_by_stage[s]]
    told = [s for s in STAGES if classes[s]['cls'] != NOT_TOLD]
    differ = len(told) == 2 and cb != cc
    beside = []
    if differ and not f_stages:
        beside.append('e')
    if f_stages:
        beside.append('f')
    hb, hc = set(classes['pn_bouton'].get('holds') or []), set(classes['kc_claw'].get('holds') or [])
    text = OUTCOMES[letter]
    other = [h for h in (classes['pn_bouton'].get('holds') or [])[1:] if h in A_OVERLAP_TEXT]
    if letter == 'a' and other:
        text = A_OVERLAP_TEXT[other[0]]
    d_reading = None
    if letter == 'd' and own_by_stage is not None and own_by_stage.get('pn_bouton') is not None:
        d_reading = D_READINGS[bool(own_by_stage['pn_bouton'])]
    return dict(letter=letter, text=text, beside=beside, beside_text=[OUTCOMES[b] for b in beside],
                f_stages=f_stages, descriptions=list(f_stages), letter_is_description='pn_bouton' in f_stages,
                e_not_given=(list(f_stages) if differ and f_stages else []),
                e_near_tie=bool(differ and (hb & hc)), d_reading=d_reading,
                one_stage_told_apart=(told[0] if len(told) == 1 else None))


def qualifiers(cls: str, confusion: Mapping[str, Mapping[str, Mapping[str, int]]],
               confusion_own: Optional[Mapping[str, Mapping[str, Mapping[str, int]]]] = None,
               min_draws: int = PLANT_CONFUSED_MIN) -> List[dict]:
    """A stage's qualifiers (the rulings' points planted_noise and planted_forms; edit 7), for a class other than not
    told apart: under each curve of PLANT_LADDER at the size of record (`confusion`: curve -> planted form -> class ->
    draws), and with no curve at the flies' own size (`confusion_own`), each planted form other than the class that
    reads as the class on `min_draws` draws or more, with its count and its words. A qualifier changes no class and no
    letter."""
    if cls == NOT_TOLD:
        return []
    out = []
    pct = {'q99': '99th', 'q90': '90th'}
    for curve in PLANT_LADDER:
        for form, by in (confusion.get(curve) or {}).items():
            n = int(by.get(cls, 0))
            if form != cls and n >= min_draws:
                out.append(dict(curve=curve, size='record', form=form, draws=n,
                                written=(f"of the indicator's signal: under a saturation of K at the {pct[curve]} "
                                         f"percentile a planted {form} reads as {CLASS_NAMES[cls]} on {n} of "
                                         f"{N_PLANT_DRAWS} draws")))
    for form, by in ((confusion_own or {}).get(PLANT_CURVE_F) or {}).items():
        n = int(by.get(cls, 0))
        if form != cls and n >= min_draws:
            out.append(dict(curve=PLANT_CURVE_F, size='own', form=form, draws=n,
                            written=f"not told from a {form} at the flies' own size ({n} of {N_PLANT_DRAWS} draws)"))
    return out


def plant(early_truth: np.ndarray, form: str, size: float) -> np.ndarray:
    """The planted late truth of a form at its size (OPEN_POINTS 'planted_forms'): 'scaling' a x; 'compression'
    x / (1 + max(x, 0) / K); 'subtraction' max(x - d, 0) where x > 0, x elsewhere."""
    x = np.asarray(early_truth, dtype=float)
    if form == 'scaling':
        return float(size) * x
    if form == 'compression':
        return x / (1.0 + np.maximum(x, 0.0) / float(size))
    if form == 'subtraction':
        return np.where(x > 0, np.maximum(x - float(size), 0.0), x)
    raise ValueError(f'{form=}')


def saturate(x: np.ndarray, K: Optional[float]) -> np.ndarray:
    """The saturating curve x / (1 + |x| / K) (slope 1 at 0); None leaves x unchanged."""
    x = np.asarray(x, dtype=float)
    return x.copy() if K is None else x / (1.0 + np.abs(x) / float(K))


def planted_fall(truths: Sequence[np.ndarray], form: str, size: float, criterion: float = CRITERION) -> float:
    """The overall fall of a planted form over flies (`truths`: per fly its early truth, units x odors): the mean over
    flies of the late truth's mean over the pairs whose early truth is above the criterion, over the same of the early
    truth."""
    e, l_ = [], []
    for x in truths:
        x = np.asarray(x, dtype=float)
        m = np.isfinite(x) & (x > criterion)
        if m.any():
            e.append(float(x[m].mean()))
            l_.append(float(plant(x[m], form, size).mean()))
    return float(np.mean(l_) / np.mean(e))


def solve_size(truths: Sequence[np.ndarray], form: str, target: float, criterion: float = CRITERION,
               steps: int = N_SIZE_BISECT) -> float:
    """The size at which a form's overall fall (`planted_fall`) is `target` (0 < target < 1): a scaling's is the target;
    a compression's K by geometric bisection (its fall rises with K); a subtraction's d by bisection on [0, the largest
    truth] (its fall falls with d)."""
    if not 0 < target < 1:
        raise ValueError(f'{target=}')
    if form == 'scaling':
        return float(target)
    if form == 'compression':
        lo, hi = 1e-9, 1e12
        for _ in range(steps):
            mid = np.sqrt(lo * hi)
            lo, hi = (mid, hi) if planted_fall(truths, form, mid, criterion) < target else (lo, mid)
        return float(np.sqrt(lo * hi))
    if form == 'subtraction':
        lo, hi = 0.0, float(max(np.nanmax(np.asarray(x, dtype=float)) for x in truths))
        for _ in range(steps):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if planted_fall(truths, form, mid, criterion) > target else (lo, mid)
        return float((lo + hi) / 2)
    raise ValueError(f'{form=}')


def residual_sd(trials: Sequence[np.ndarray]) -> float:
    """The single-trial residual SD pooled over flies (each repeats x units x odors): each trial's residual from its
    unit's and odor's trial mean, squared and summed over the entries with two or more trials, over the summed n - 1
    (kcq.stage_readings' 'residual')."""
    ss, dof = 0.0, 0
    for A in trials:
        A = np.asarray(A, dtype=float)
        n = np.isfinite(A).sum(axis=0)
        mu = _nanmean(A, axis=0)
        r2 = np.nansum((A - mu[None]) ** 2, axis=0)
        m = n >= 2
        ss += float(r2[m].sum())
        dof += int((n[m] - 1).sum())
    return float(np.sqrt(ss / dof)) if dof else np.nan


def curve_K(truths: Sequence[np.ndarray], q: Optional[float], criterion: float = CRITERION) -> Optional[float]:
    """The saturating curve's K (OPEN_POINTS 'saturating_curve'): the q quantile of the early truths above the
    criterion, pooled over flies; None for no curve."""
    if q is None:
        return None
    v = np.concatenate([np.asarray(x, dtype=float)[np.asarray(x, dtype=float) > criterion] for x in truths])
    return float(np.quantile(v, q))


def planted_trials(early_truth: np.ndarray, late_truth: np.ndarray, sd_early: float, sd_late: float,
                   z_early: np.ndarray, z_late: np.ndarray, K: Optional[float]) -> Tuple[np.ndarray, np.ndarray]:
    """One fly's planted trials (repeats x units x odors): each truth through the curve, then each repeat's noise
    (`z_*`: standard normals, repeats x units x odors) at the window's SD."""
    se, sl = saturate(early_truth, K), saturate(late_truth, K)
    return se[None] + float(sd_early) * np.asarray(z_early), sl[None] + float(sd_late) * np.asarray(z_late)


def stage_reading(per_fly: Mapping[str, pd.DataFrame], flies: Sequence[str], draws: Optional[np.ndarray],
                  halves: Mapping[str, Sequence[str]]) -> dict:
    """The index of a stage over its flies, its interval over `draws` and its value on each half, with the class; the
    three thirds' falls beside, and 'ordered' False where the middle third's fall lies outside the other two's
    (written 'not ordered by strength'; the rulings' point class_order)."""
    falls = thirds_fall(per_fly, flies)
    idx = form_index(falls)
    rs = resampled_index(per_fly, flies, draws) if draws is not None else dict(lo=np.nan, hi=np.nan, n_draws=0,
                                                                               n_dropped=0)
    hv = {h: stage_index(per_fly, halves[h]) for h in HALVES}
    cls = form_class(rs['lo'], rs['hi'], [hv[h] for h in HALVES])
    b, m, t = falls[0], falls[1], falls[2]
    ordered = bool(min(b, t) <= m <= max(b, t)) if all(np.isfinite([b, m, t])) else None
    return dict(index=idx, index_written=fmt_index(idx), falls={THIRD_NAMES[k]: v for k, v in falls.items()},
                ordered=ordered, lo=rs['lo'], hi=rs['hi'], n_draws=rs['n_draws'], n_dropped=rs['n_dropped'],
                halves=hv, cls=cls)


def noise_free_index(V_early: np.ndarray, V_late: np.ndarray, criterion: float = CRITERION) -> float:
    """A model's index without noise (OPEN_POINTS 'model_noise', beside): the pairs whose early value is above the
    criterion, thirds of the early value, each third's mean late over mean early, the top's over the bottom's."""
    e, l_ = np.asarray(V_early, dtype=float), np.asarray(V_late, dtype=float)
    m = np.isfinite(e) & np.isfinite(l_) & (e > criterion)
    pairs = pd.DataFrame(dict(fold=0, strength=e[m], early=e[m], late=l_[m]))
    return form_index(thirds_fall({'w': fly_thirds(pairs)}))


def own_units_index(own_early: np.ndarray, own_late: np.ndarray, value_early: np.ndarray,
                    criterion: float = CRITERION) -> float:
    """A model's index in its own units, before the curve and without noise (the rulings' edit 4, beside, in no
    class): the pairs whose early value through the curve (`value_early`) is above the criterion; thirds of the own
    early value; each third's mean own late over its mean own early; the top's over the bottom's (`index_of`)."""
    oe, ol, v = (np.asarray(x, dtype=float) for x in (own_early, own_late, value_early))
    m = np.isfinite(oe) & np.isfinite(ol) & np.isfinite(v) & (v > criterion)
    pairs = pd.DataFrame(dict(fold=0, strength=oe[m], early=oe[m], late=ol[m]))
    return form_index(thirds_fall({'w': fly_thirds(pairs)}))


def unresponsive_levels(early: np.ndarray, late: np.ndarray) -> dict:
    """The unresponsive pairs' levels (the rulings' edit 2, point pooling): over the three folds, the entries whose
    strength repeat's early response is finite and at or below 0 and whose reads (the other repeats' NaN-aware means)
    are finite; their mean early and late responses on the other repeats ('early', 'late', NaN where none) and their
    number ('n'). What a common shift of a window's level would be."""
    E, L = np.asarray(early, dtype=float), np.asarray(late, dtype=float)
    es, ls = [], []
    for r in range(E.shape[0]):
        others = [j for j in range(E.shape[0]) if j != r]
        s = E[r]
        e, l_ = _nanmean(E[others], axis=0), _nanmean(L[others], axis=0)
        with np.errstate(invalid='ignore'):
            ok = np.isfinite(s) & (s <= 0) & np.isfinite(e) & np.isfinite(l_)
        es.append(e[ok])
        ls.append(l_[ok])
    e, l_ = np.concatenate(es), np.concatenate(ls)
    n = int(len(e))
    return dict(early=float(e.mean()) if n else np.nan, late=float(l_.mean()) if n else np.nan, n=n)


def shifted_thirds(thirds: pd.DataFrame, levels: Mapping[str, float]) -> pd.DataFrame:
    """A fly's thirds with its unresponsive levels taken out of its early and late means (the rulings' edit 2,
    'shift_out'); unchanged where the fly has no such pairs (levels not finite)."""
    t = thirds.copy()
    if np.isfinite(levels.get('early', np.nan)) and np.isfinite(levels.get('late', np.nan)):
        t['early'] = t['early'] - float(levels['early'])
        t['late'] = t['late'] - float(levels['late'])
    return t


def overall_fall(pairs: Mapping[str, pd.DataFrame]) -> float:
    """The size of the fall (the rulings' edit 2, the flies' own size): per fly the mean early and late response over all
    its entries that have a third; the mean over flies of the late means over that of the early means."""
    e, l_ = [], []
    for p in pairs.values():
        x = p[p['third'] >= 0]
        if len(x):
            e.append(float(x.early.mean()))
            l_.append(float(x.late.mean()))
    return float(np.mean(l_) / np.mean(e)) if e and np.mean(e) != 0 else np.nan


def thirds_frame(row: Mapping) -> pd.DataFrame:
    """A wiring's saved thirds ('early_<third>', 'late_<third>', 'n_<third>' of a models_index row) as `fly_thirds`'
    frame."""
    out = []
    for k in THIRDS:
        nm = THIRD_NAMES[k]
        n = row.get(f'n_{nm}', 0)
        n = int(n) if (n is not None and np.isfinite(float(n))) else 0
        out.append(dict(third=k, early=float(row.get(f'early_{nm}', np.nan)), late=float(row.get(f'late_{nm}', np.nan)),
                        n=n))
    return pd.DataFrame(out).set_index('third')


def arm_index(rows: pd.DataFrame) -> float:
    """An arm's index with its wirings as flies (the rulings' edit 5): `thirds_fall` over the wirings' saved thirds
    (one stage and reading; a row per wiring) and `index_of`."""
    per = {str(r['wiring']): thirds_frame(r) for _, r in rows.iterrows()}
    return stage_index(per) if per else np.nan


# ---------------------------------------------------------------------------
# E173's response rates (identity 1)

def boot_draws(n_by_stage: Mapping[str, int], n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> Dict[str, np.ndarray]:
    """E173's resamples of flies (its change_rows): one generator, default_rng(seed), drawing n_boot x n indices for
    each stage in STAGES' order."""
    rng = np.random.default_rng(seed)
    return {s: rng.integers(0, int(n_by_stage[s]), size=(n_boot, int(n_by_stage[s]))) for s in STAGES}


def fly_rate(trials: np.ndarray, criterion: float = CRITERION) -> float:
    """A fly's response rate (data_prep's fly_rate on its trial means): the share of unit x odor trial means above the
    criterion, over the finite entries (trials: repeats x units x odors)."""
    a = _nanmean(np.asarray(trials, dtype=float), axis=0)
    ok = np.isfinite(a)
    return float((a[ok] > criterion).mean()) if ok.any() else np.nan


def rate_fall(rate_early: Sequence[float], rate_late: Sequence[float], draws: np.ndarray, ci: float = CI) -> dict:
    """E173's responders late over early (its change_rows' rate rows): the mean over flies of the late rates over that
    of the early rates, its interval over `draws` (the same draw in both windows) and the range of the flies' own."""
    re, rl = np.asarray(rate_early, dtype=float), np.asarray(rate_late, dtype=float)
    q = ((1 - ci) / 2, 1 - (1 - ci) / 2)
    b = rl[draws].mean(axis=1) / re[draws].mean(axis=1)
    own = rl / re
    return dict(rate_early=float(re.mean()), rate_late=float(rl.mean()), late_over_early=float(rl.mean() / re.mean()),
                lo=float(np.quantile(b, q[0])), hi=float(np.quantile(b, q[1])), fly_min=float(np.min(own)),
                fly_max=float(np.max(own)))


# ---------------------------------------------------------------------------
# the flies

def roi_dir() -> Path:
    return _shared('data', 'remy_per_roi')


_FLY_CACHE: Dict[str, Dict[str, Dict[str, np.ndarray]]] = {}


def fly_windows(stage: str) -> Dict[str, Dict[str, np.ndarray]]:
    """Per fly (acq, sorted) of a stage, its early and late responses (repeats x units x odors, baseline-noise units,
    E173's `window_trials` on data/remy_per_roi's table) and its ROIs; the excluded bouton fly left out. Cached."""
    if stage not in _FLY_CACHE:
        E173M, D = _E173(), _D()
        wm, ns = E173M.per_roi_tables()
        st = ROI_STAGE[stage]
        per = {w: E173M.window_trials(wm, ns, st, PARQUET_WINDOW[w], odor_list=odors()) for w in (EARLY, LATE)}
        out = {}
        for acq in sorted(per[EARLY]):
            if any(acq == x['fly'] or x['fly'].startswith(acq) for x in D.EXCLUDED_FLIES):
                continue
            if not np.array_equal(per[EARLY][acq]['rois'], per[LATE][acq]['rois']):
                raise RuntimeError(f'{acq}: the early and late windows keep different ROIs')
            out[acq] = dict(early=per[EARLY][acq]['noise'], late=per[LATE][acq]['noise'], rois=per[EARLY][acq]['rois'])
        _FLY_CACHE[stage] = out
    return _FLY_CACHE[stage]


def fly_names(stage: str) -> List[str]:
    """The stage's analyzed flies (acq names) from the per-ROI table, sorted, the excluded fly left out; no value
    read."""
    D = _D()
    p = roi_dir() / 'window_means.parquet'
    acq = pd.read_parquet(p, columns=['stage', 'acq'])
    names = sorted(set(acq[acq.stage == ROI_STAGE[stage]].acq.astype(str)))
    return [a for a in names if not any(a == x['fly'] or x['fly'].startswith(a) for x in D.EXCLUDED_FLIES)]


def stage_halves(flies: Sequence[str], seed: int = HALF_SEED) -> Dict[str, List[str]]:
    """E136's halves of a stage's flies (its split_names with FIT_PART 0): kcq.population_fit.split_halves(n, 1,
    seed), the first part the fit half (floor(n / 2) flies), in the flies' order."""
    from kcq import population_fit as PF
    names = [str(f) for f in flies]
    a, b = PF.split_halves(len(names), 1, seed)[0]
    return dict(fit=[names[i] for i in a], held=[names[i] for i in b])


def per_fly_thirds(windows: Mapping[str, Mapping[str, np.ndarray]], criterion: float = CRITERION
                   ) -> Tuple[Dict[str, pd.DataFrame], Dict[str, pd.DataFrame]]:
    """Per fly its pairs (`fold_pairs`, with 'third') and its thirds (`fly_thirds`)."""
    pairs, thirds = {}, {}
    for f, d in windows.items():
        p = fold_pairs(d['early'], d['late'], criterion)
        p['third'] = assign_thirds(p).to_numpy()
        pairs[f] = p
        thirds[f] = fly_thirds(p, p['third'])
    return pairs, thirds


def beside_indices(pairs: Mapping[str, pd.DataFrame]) -> dict:
    """OPEN_POINTS 'pooling', beside: each fly's own index, the index with every entry weighted equally, and the index
    of each fold alone (its thirds per fly, pooled over flies as the stage's)."""
    own = {f: stage_index({f: fly_thirds(p, p['third'])}) for f, p in pairs.items()}
    allp = pd.concat([p.assign(fly=f) for f, p in pairs.items()], ignore_index=True)
    ent = {}
    for k in THIRDS:
        m = allp['third'] == k
        ent[k] = float(allp.late[m].sum() / allp.early[m].sum()) if m.any() else np.nan
    folds = {}
    for r in range(N_REPEATS):
        pf = {f: fly_thirds(p[p.fold == r], p.loc[p.fold == r, 'third']) for f, p in pairs.items()}
        folds[r] = stage_index(pf)
    return dict(per_fly=own, entries=form_index(ent), per_fold=folds)


def odor_rows(stage: str, pairs: Mapping[str, pd.DataFrame], odor_list: Sequence[str]) -> List[dict]:
    """OPEN_POINTS 'odors_beside': per odor, over its entries above the criterion, the mean strength and the fall (the
    mean over flies of the late means over that of the early means), the entries and the flies."""
    rows = []
    for j, o in enumerate(odor_list):
        e, l_, s, n, nf = [], [], [], 0, 0
        for f, p in pairs.items():
            x = p[p.odor == j]
            if len(x):
                e.append(float(x.early.mean()))
                l_.append(float(x.late.mean()))
                s.append(x.strength.to_numpy())
                n += len(x)
                nf += 1
        rows.append(dict(stage=stage, odor=o, strength=float(np.concatenate(s).mean()) if s else np.nan,
                         fall=float(np.mean(l_) / np.mean(e)) if e else np.nan, n_entries=n, n_flies=nf))
    return rows


# ---------------------------------------------------------------------------
# the models

def e175_read_dirs() -> List[Path]:
    """Where E175's reads are read from: its archive's read/ only (the shared record; a host's local copy is not
    read)."""
    return [_shared('data', 'model_outputs', E175, 'read')]


def model_tag(arm: str, wiring: str, panel: str = PANEL) -> str:
    """'<arm>_<panel>_<wiring>' (E175's read_tag)."""
    return f'{arm}_{panel}_{wiring}'


def model_tags(arms: Sequence[str] = E175_ARMS, wirings: Sequence[str] = WIRINGS) -> List[str]:
    return [model_tag(a, w) for a in arms for w in wirings]


def model_files(tag: str) -> List[str]:
    """The files of a saved read that `load_on_run` reads (E175's layout, APL on)."""
    fs = [f'{tag}_run.json', f'{tag}_units.json', f'{tag}_on_spike_counts.parquet']
    fs += [f'{tag}_on_{s}_{w}.parquet' for s in MODEL_STAGE_FILES for w in MODEL_WINDOW_FILES]
    return fs


def _find_run_dir(tag: str, dirs: Sequence[Path]) -> Optional[Path]:
    for d in dirs:
        if (Path(d) / f'{tag}_run.json').exists():
            return Path(d)
    return None


def run_inventory(tags: Sequence[str], dirs: Optional[Sequence[Path]] = None) -> List[dict]:
    """Per saved read, its folder and the sha256 of every file `load_on_run` reads, with a digest over them (the
    sha256 of the JSON list of [file, sha256] in `model_files`' order); 'missing' lists any file not on hand."""
    dirs = e175_read_dirs() if dirs is None else list(dirs)
    out = []
    for tag in tags:
        d = _find_run_dir(tag, dirs)
        if d is None:
            out.append(dict(tag=tag, dir=None, missing=['run.json'], digest=None))
            continue
        pairs, missing = [], []
        for f in model_files(tag):
            p = d / f
            if p.exists():
                pairs.append([f, _sha256_file(p)])
            else:
                missing.append(f)
        out.append(dict(tag=tag, dir=_rel(d), missing=missing,
                        digest=hashlib.sha256(json.dumps(pairs).encode()).hexdigest()))
    return out


def load_on_run(tag: str, dirs: Optional[Sequence[Path]] = None):
    """A saved read at the flies' pulse with its APL-on condition only, as E175's `load_read_run` would give it for
    the boutons and claws (kcq.stage_readings' SavedRun: '<stage>_win' the window of record, '<stage>_pre' the settled
    pre-odor means, E90's kept as '<stage>_pre_e90', '<stage>_early_win' and '<stage>_late_win', the spike counts for
    the run's odors, the units' metadata). FileNotFoundError if not saved."""
    R = _R()
    dirs = e175_read_dirs() if dirs is None else list(dirs)
    d = _find_run_dir(tag, dirs)
    if d is None:
        raise FileNotFoundError(f'{tag}_run.json not in {[str(x) for x in dirs]}')
    info = json.loads((d / f'{tag}_run.json').read_text())
    st: Dict[str, pd.DataFrame] = {}
    files = [R.file_record(d / f'{tag}_run.json')]
    for s in MODEL_STAGE_FILES:
        for w in MODEL_WINDOW_FILES:
            f = d / f'{tag}_on_{s}_{w}.parquet'
            st[f'{s}_{w}'] = R._abbrev(pd.read_parquet(f))
            files.append(R.file_record(f))
        st[f'{s}_pre_e90'] = st[f'{s}_pre']
        st[f'{s}_pre'] = st.pop(f'{s}_pre_settled')
    f = d / f'{tag}_on_spike_counts.parquet'
    st['spike_counts'] = pd.read_parquet(f)
    files.append(R.file_record(f))
    meta = {k: np.asarray(v) for k, v in json.loads((d / f'{tag}_units.json').read_text()).items()}
    files.append(R.file_record(d / f'{tag}_units.json'))
    run = R.SavedRun(source='E134:step3', tag=tag, model=str(info['model']), wiring=str(info['wiring']),
                     input_panel=str(info['panel']), conditions={'on': st}, meta=meta, orn=None, files=files,
                     settled=True, info=info)
    R.check_meta(run)
    return run


def window_view(run, window: str):
    """The run with its `window` as the boutons' and claws' '<stage>_win' (E175's `window_view`)."""
    return _P().window_view(run, window)


_SHARED_GLOMERULI: List[str] = []


def kept_regions(run, stage: str, odor_list: Sequence[str], seed_index: int) -> np.ndarray:
    """The regions the stage's reading of record keeps in a run (kcq.stage_readings' sample_units before its silent
    regions are dropped: the boutons of the shared glomeruli unpooled, the claws in regions of 14 within a glomerulus,
    the same seed), as a boolean mask over the pooled regions: a region is kept where it is not 0 for every odor."""
    R = _R()
    from experiments import E119_stages_per_roi as E119
    rd = R.DEFAULT_READINGS[stage]
    X = R.stage_changes(run, stage, 'on', odor_list, rd)
    seed = R.POOL_SEED + int(seed_index)
    if stage == 'pn_bouton':
        if (rd.pool, rd.subset) != ('1', 'shared'):
            raise RuntimeError(f'{stage}: the reading of record is not the one this check mirrors')
        if not _SHARED_GLOMERULI:
            from experiments import E90_model_stages as E90
            _SHARED_GLOMERULI.extend(E90.shared_glomeruli())
        g = np.asarray(run.meta['bouton_glomerulus']).astype(str)
        m = np.isin(g, _SHARED_GLOMERULI)
        pooled = E119.pool_units(X.iloc[np.flatnonzero(m)], '1', seed, None)
    elif stage == 'kc_claw':
        if (rd.pool, rd.subset) != ('g14', 'all'):
            raise RuntimeError(f'{stage}: the reading of record is not the one this check mirrors')
        cg = np.asarray(run.meta['claw_glomerulus']).astype(str)
        pooled = E119.pool_units(X, 'g14', seed, cg)
    else:
        raise ValueError(stage)
    return (pooled.abs() > 1e-12).any(axis=1).to_numpy()


def window_noise_trials(values: np.ndarray, sd: float, seed: int, n: int) -> np.ndarray:
    """`n` trials of `values` (regions x odors) through Gaussian noise of SD `sd`, the standard normals of
    default_rng(seed) drawn in one call first, as kcq.stage_readings' add_measurement_noise draws a 'residual' noise (the
    rulings' edit 4: the windows' own noise on the record's draws)."""
    v = np.asarray(values, dtype=float)
    return v[None] + float(sd) * np.random.default_rng(seed).standard_normal((int(n),) + v.shape)


def model_windows(run, stage: str, wiring_index: int, flies, windows: Sequence[str] = (EARLY, LATE),
                  beside_late: bool = False, window_sd: Optional[Mapping[str, float]] = None) -> dict:
    """One saved read at one stage, read as E175's `model_fall` reads its fall (OPEN_POINTS 'models_reading'), with the
    three noise trials of each window.

    The curve is set on the window of record against the stage's flies (APL on) and applied to each window; each
    window's values then go through the flies' noise as kcq.stage_readings' finish_population draws it
    (add_measurement_noise, generator NOISE_SEED + `wiring_index`), here with its trials kept. With `beside_late` the
    late window is also drawn from another generator (+ LATE_NOISE_OFFSET; OPEN_POINTS 'model_noise', beside), as
    trials['late_beside']. With `window_sd` ({'early', 'late'}: the flies' single-trial residual SD of each window; the
    rulings' edit 4) also trials['early_own'] (the early values plus window_sd['early'] times the standard normals of
    default_rng(NOISE_SEED + wiring), the record's draws: add_measurement_noise draws them first, in one call) and
    trials['late_own'] (window_sd['late'], the generator at + LATE_NOISE_OFFSET).

    Returns:
        'n_regions_<record|early|late>', 'regions_same' (the windows keep the same regions: `kept_regions`; the units
        are in the same order in every window and the pooling's partition depends on its seed and the glomeruli only,
        so the regions are then the same row for row), 'values' ({window: the curve's values, regions x odors}), 'own'
        ({window: the values before the curve}), 'trials' ({window: repeats x regions x odors}), 'rate' ({window: the
        response rate of the trial means}), 'ratio' (late over early), 'mean_vs_reading' (the largest |trial mean -
        the reading's population value| per window; 0 where the trials are the reading's).
    """
    R = _R()
    rd = R.DEFAULT_READINGS[stage]
    odor_list = list(R.run_panels(run, stage)[0][1])
    fl = {c: flies.get((stage, PANEL, c)) for c in R.CONDITIONS}
    _, curves, _, U = R.read_stage(run, stage, PANEL, odor_list, rd, fl, wiring_index)
    out: dict = {'n_regions_record': int(U['on'].shape[0])}
    masks = {RECORD: kept_regions(run, stage, odor_list, wiring_index)}
    values, own, trials, rate, check = {}, {}, {}, {}, {}
    fl_on = fl['on']
    for w in windows:
        view = window_view(run, w)
        pops, _, _, Uw = R.read_stage(view, stage, PANEL, odor_list, rd, fl, wiring_index, curve=curves['on'])
        out[f'n_regions_{w}'] = int(Uw['on'].shape[0])
        masks[w] = kept_regions(view, stage, odor_list, wiring_index)
        V = R.apply_curve(Uw['on'], curves['on'])
        nm = R._fly_noise_cached(fl_on, rd.noise, [o for o in odor_list if o in Uw['on'].columns])
        mean, tr = R.add_measurement_noise(V, nm, np.random.default_rng(R.NOISE_SEED + int(wiring_index)),
                                           return_trials=True)
        values[w] = V.to_numpy(dtype=float)
        own[w] = Uw['on'].to_numpy(dtype=float)
        trials[w] = np.asarray(tr, dtype=float)
        if beside_late and w == LATE:
            _, tb = R.add_measurement_noise(
                V, nm, np.random.default_rng(R.NOISE_SEED + int(wiring_index) + LATE_NOISE_OFFSET), return_trials=True)
            trials['late_beside'] = np.asarray(tb, dtype=float)
        if window_sd is not None and w in window_sd:
            off = LATE_NOISE_OFFSET if w == LATE else 0
            trials[f'{w}_own'] = window_noise_trials(values[w], float(window_sd[w]),
                                                     R.NOISE_SEED + int(wiring_index) + off, trials[w].shape[0])
        m = mean.to_numpy(dtype=float)
        ok = np.isfinite(m)
        rate[w] = float((m[ok] > float(fl_on.criterion)).mean())
        check[w] = float(np.nanmax(np.abs(m - pops['on'].values.to_numpy(dtype=float))))
    out['regions_same'] = bool(all(np.array_equal(masks[RECORD], masks[w]) for w in windows))
    out.update(values=values, own=own, trials=trials, rate=rate, mean_vs_reading=check,
               ratio=(rate[LATE] / rate[EARLY]) if rate.get(EARLY) else np.nan, criterion=float(fl_on.criterion),
               odors=odor_list)
    return out


def model_index(mw: Mapping, late_key: str = LATE, early_key: str = EARLY) -> dict:
    """A wiring's index from `model_windows`' trials (the wiring one fly; 'not read' where its windows keep different
    regions or a bottom or top third is empty or not read), with its thirds (saved: the arm's index with its wirings
    as flies), their falls, the noise-free index and the index in the model's own units (`own_units_index`) beside.
    `late_key` 'late_beside' reads the late window's beside draws; `early_key` 'early_own' with `late_key` 'late_own'
    the windows' own noise."""
    if not mw['regions_same']:
        return dict(index=np.nan, status='not read: the windows keep different regions')
    p = fold_pairs(mw['trials'][early_key], mw['trials'][late_key], mw['criterion'])
    p['third'] = assign_thirds(p).to_numpy()
    t = fly_thirds(p, p['third'])
    falls = thirds_fall({'w': t})
    idx = form_index(falls)
    return dict(index=idx, status='read' if np.isfinite(idx) else 'not read: a bottom or top third empty or not read',
                falls={THIRD_NAMES[k]: v for k, v in falls.items()}, n_entries=int((p['third'] >= 0).sum()),
                noise_free=noise_free_index(mw['values'][EARLY], mw['values'][LATE], mw['criterion']),
                own_units=own_units_index(mw['own'][EARLY], mw['own'][LATE], mw['values'][EARLY], mw['criterion'])
                if 'own' in mw else np.nan,
                thirds=t)


def thirds_columns(t: Optional[pd.DataFrame]) -> dict:
    """A wiring's thirds as row columns 'early_<third>', 'late_<third>', 'n_<third>' (NaN and 0 where not read)."""
    out = {}
    for k in THIRDS:
        nm = THIRD_NAMES[k]
        has = t is not None and k in t.index
        out[f'early_{nm}'] = float(t.loc[k, 'early']) if has else np.nan
        out[f'late_{nm}'] = float(t.loc[k, 'late']) if has else np.nan
        out[f'n_{nm}'] = int(t.loc[k, 'n']) if has else 0
    return out


def external_read_dirs(experiment: str) -> List[Path]:
    """An external experiment's read folders, E175's layout: outputs/<exp>/read/, then the archive's read/."""
    return [H.HERE / 'outputs' / experiment / 'read', _shared('data', 'model_outputs', experiment, 'read')]


def external_arm_reads(experiment: str) -> pd.DataFrame:
    """Hook for E176's and E177's arms (OPEN_POINTS 'external_arms'): their megamat reads at the flies' 3 s pulse
    (their results/<exp>/reads_*.csv, the last row per tag, panel 'megamat' and pulse 3.0), as rows tag, arm, wiring;
    empty where none is on hand. Refuses (PermissionError) before the experiment's lock and rulings are committed
    (experiments/<E-number>_lock.json and _rulings.json): what it needs is named in the message."""
    R = _R()
    short = experiment.split('_')[0]
    lock_c, rul_c = H.HERE / 'experiments' / f'{short}_lock.json', H.HERE / 'experiments' / f'{short}_rulings.json'
    need = [str(p.relative_to(H.HERE)) for p in (lock_c, rul_c) if not (p.exists() and R._committed(p))]
    if need:
        raise PermissionError(f"{experiment}: its reads are read once {', '.join(need)} are committed, its reads "
                              f"tables (results/{experiment}/reads_*.csv: tag, arm, panel, wiring, pulse) are written "
                              f"and its runs are saved in E175's layout ({', '.join(_rel(d) for d in external_read_dirs(experiment))})")
    fs = sorted(_shared('results', experiment).glob('reads_*.csv'))
    if not fs:
        return pd.DataFrame(columns=['tag', 'arm', 'wiring'])
    d = pd.concat([pd.read_csv(f, dtype={'code_digest': str}) for f in fs], ignore_index=True, sort=False)
    d = d.drop_duplicates('tag', keep='last')
    d = d[(d.panel.astype(str) == PANEL) & (pd.to_numeric(d.pulse, errors='coerce') == MODEL_PULSE)]
    return d[['tag', 'arm', 'wiring']].reset_index(drop=True)


# ---------------------------------------------------------------------------
# the lock

def lock_inputs() -> Dict[str, Path]:
    """The inputs whose sha256 the lock records and `require_lock` checks (the model reads and the per-frame files
    are recorded apart: `run_inventory`, `frame_files`)."""
    D = _D()
    f = {
        'per_roi_window_means': roi_dir() / 'window_means.parquet',
        'per_roi_noise_sd': roi_dir() / 'noise_sd.parquet',
        'per_roi_lock': roi_dir() / 'lock.json',
        'per_roi_source_files': roi_dir() / 'source' / 'files.csv',
        'e134_lock': H.HERE / 'experiments' / 'E134_lock.json',
        'e173_lock': H.HERE / 'experiments' / 'E173_lock.json',
        'e173_rulings': H.HERE / 'experiments' / 'E173_rulings.json',
        'e173_part_change_summary': _shared('results', E173, E173_SUMMARY),
        'e175_lock': H.HERE / 'experiments' / 'E175_lock.json',
        'e175_rulings': H.HERE / 'experiments' / 'E175_rulings.json',
        'e175_score_fall': _shared('results', E175, E175_FALL),
        'note': _shared(NOTE),
        'planner_answer': _shared(ANSWER),
    }
    for st in STAGES:
        f[f'population_{st}'] = D.pop_path((st, PANEL, COHORT))
    return f


def frame_files() -> Dict[str, Path]:
    """The per-frame files the decay reads: every analyzed fly's xrds_bc_trials.nc in data/remy_per_roi/source/
    (E173's frame_sources, the excluded fly left out)."""
    return {f'frames_{st}_{acq}': p for st, acq, p in _E173().frame_sources()}


def lock_contents(log=print) -> dict:
    """The lock: the definitions, the classes with their bounds, the outcomes, the read list (the flies with their
    halves, the model reads with their inventory, the planted draws, the per-frame files), the seeds, the resamples,
    every input's sha256, the code files' sha256, OPEN_POINTS and the holds."""
    P = _P()
    if tuple(a.name for a in P.ARMS) != E175_ARMS:
        raise RuntimeError(f"E175's arms {[a.name for a in P.ARMS]} are not E179's {list(E175_ARMS)}")
    from experiments import E136_stage_population_fit as F
    if (tuple(F.WIRINGS), tuple(F.T_WIRINGS)) != (WIRINGS, T_WIRINGS):
        raise RuntimeError("E136's wirings are not E179's")
    flies = {s: fly_names(s) for s in STAGES}
    halves = {s: stage_halves(flies[s]) for s in STAGES}
    for s in STAGES:
        e136 = F.split_names(type('Flies', (), dict(flies=tuple(flies[s])))(), HALF_SEED)
        if {h: list(v) for h, v in e136.items()} != halves[s]:
            raise RuntimeError(f"{s}: the halves are not E136's split_names")
    D = _D()
    crit = {}
    for s in STAGES:
        L = D.read_lock()['populations'][D.pop_name((s, PANEL, COHORT))]
        if float(L['criterion']) != CRITERION:
            raise RuntimeError(f"{s}: the stage lock's criterion {L['criterion']} is not {CRITERION}")
        crit[s] = dict(criterion=float(L['criterion']), units=L['units'], window_of_record=L['window'])
    tags = model_tags()
    log(f'lock: inventory of {len(tags)} saved reads')
    inv = run_inventory(tags)
    missing = [e['tag'] for e in inv if e['missing']]
    if missing:
        raise RuntimeError(f'saved reads missing files: {missing[:5]}')
    log('lock: sha256 of the inputs and the per-frame files')
    rec = dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, canonical_name=CANONICAL_NAME, planner=PLANNER,
        entry=ENTRY, note=NOTE, planner_answer=ANSWER, commits=_commits(),
        definitions=dict(
            pair="a region and an odor, at the PN boutons (5 flies) or the KC claws (4 flies)",
            strength=("its early response (0.5 to 1 s) in baseline-noise units on one repeat; its fall is read on the "
                      "mean of the other two repeats, so no pair is chosen on what is read; each repeat serves once"),
            thirds="among the pairs above 2 SDs on the strength repeat, thirds of strength within each fly",
            third_fall="late over early of its pairs' mean response",
            form_index=("the top third's fall over the bottom third's: 1 for a scaling, under 1 where the strongest "
                        "fall most, over 1 where the weakest do"),
            models=("each saved arm at the flies' pulse, through the stage's reading, with three draws of the "
                    "measurement noise as the repeats"),
            readings={p['id']: p['chosen'] for p in OPEN_POINTS}),
        windows={w: dict(seconds=list(v), parquet_column=PARQUET_WINDOW[w]) for w, v in WINDOWS.items()},
        pre_window=list(PRE_WINDOW), noise_var=dict(NOISE_VAR), stages=list(STAGES), criterion=crit,
        n_repeats=N_REPEATS, min_pairs_for_thirds=MIN_PAIRS_FOR_THIRDS,
        classes=CLASSES, class_order=list(CLASS_ORDER), scaling_bounds=list(SCALING_BOUNDS), ci=CI,
        min_wirings=MIN_WIRINGS, min_wirings_t=MIN_WIRINGS_T, letter_of_class=LETTER_OF_CLASS,
        outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER), beside=list(BESIDE), chances=CHANCES,
        seeds=dict(boot=BOOT_SEED, half=HALF_SEED, planted=PLANT_SEED,
                   model_noise="kcq.stage_readings NOISE_SEED + the wiring's index in E136's WIRINGS",
                   model_pool="kcq.stage_readings POOL_SEED + the wiring's index", late_noise_offset=LATE_NOISE_OFFSET),
        resamples=dict(n_boot=N_BOOT, ci=CI, rule=open_point('resampling'),
                       distinct={s: int(_n_multisets(len(flies[s]))) for s in STAGES}),
        reads=dict(
            flies=dict(stages={s: dict(flies=flies[s], halves=halves[s]) for s in STAGES},
                       source='data/remy_per_roi/window_means.parquet and noise_sd.parquet (E119 part 0)'),
            models=dict(experiment=E175, arms=list(E175_ARMS), wirings=list(WIRINGS), panel=PANEL, pulse=MODEL_PULSE,
                        tags=tags, files=('<tag>_run.json, <tag>_units.json, <tag>_on_spike_counts.parquet and '
                                          '<tag>_on_<bouton|claw>_<win|pre|pre_settled|early_win|late_win>.parquet'),
                        inventory=inv),
            external=dict(experiments=dict(EXTERNAL), rule=open_point('external_arms')),
            planted=dict(forms=list(PLANT_FORMS), curves={k: v for k, v in PLANT_CURVES.items()}, curve=PLANT_CURVE,
                         n_draws=N_PLANT_DRAWS, named_min=PLANT_NAMED_MIN, n_size_bisect=N_SIZE_BISECT,
                         target_source=f'results/{E173}/{E173_SUMMARY} (criterion stage, late_over_early)'),
            decay=dict(odor_end=ODOR_END, early_end=EARLY_END, fit=list(DECAY_FIT), frame_grid=list(FRAME_GRID))),
        identities=IDENTITIES, identity_tolerance=IDENTITY_TOL, quoted_tolerance=QUOTED_TOL,
        quoted=dict(e173=QUOTED_E173, e175={s: list(v) for s, v in QUOTED_E175.items()}),
        open_points=[dict(p) for p in OPEN_POINTS], holds=list(HOLDS),
        files=_file_record(lock_inputs()), frame_files=_file_record(frame_files()),
        code_files=_file_record({c: H.HERE / c for c in CODE_FILES}),
        host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = _lock_sha(rec)
    return rec


def _n_multisets(n: int) -> int:
    """The number of distinct resamples of n flies with replacement (multisets of size n)."""
    from math import comb
    return comb(2 * n - 1, n)


def stats_written() -> List[str]:
    """Any statistic of this experiment already in results/ (the lock comes first)."""
    found = []
    for pat in ('identity*', 'flies*', 'models*', 'planted*', 'decay*', 'classes.json', 'provenance_*', RULINGS_NAME):
        found += [str(p) for p in results_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E179_lock.json, the same bytes, with 'sha256' of its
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
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before the identities')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's windows, criterion, bounds, classes, arms, seeds and open points are the lock's (ValueError
    otherwise)."""
    bad = []
    if {w: v['seconds'] for w, v in (lock.get('windows') or {}).items()} != {w: list(v) for w, v in WINDOWS.items()}:
        bad.append('windows')
    if lock.get('scaling_bounds') != list(SCALING_BOUNDS) or lock.get('ci') != CI:
        bad.append('bounds')
    if (lock.get('min_wirings'), lock.get('min_wirings_t')) != (MIN_WIRINGS, MIN_WIRINGS_T):
        bad.append('wirings')
    if sorted(lock.get('classes') or {}) != sorted(CLASSES) or lock.get('class_order') != list(CLASS_ORDER):
        bad.append('classes')
    m = ((lock.get('reads') or {}).get('models') or {})
    if m.get('arms') != list(E175_ARMS) or m.get('wirings') != list(WIRINGS):
        bad.append('models')
    s = lock.get('seeds') or {}
    if (s.get('boot'), s.get('half'), s.get('planted')) != (BOOT_SEED, HALF_SEED, PLANT_SEED) or \
            (lock.get('resamples') or {}).get('n_boot') != N_BOOT:
        bad.append('seeds')
    pl = ((lock.get('reads') or {}).get('planted') or {})
    if (pl.get('n_draws'), pl.get('named_min'), pl.get('curve')) != (N_PLANT_DRAWS, PLANT_NAMED_MIN, PLANT_CURVE):
        bad.append('planted')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its
    sha256 its contents'; with `check` its input files unchanged and the code's constants the lock's (a changed code
    file is printed, not refused: the identities are made for each code state). PermissionError before; ValueError for
    a changed input, constant or sha256."""
    R = _R()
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
            if name in ('note', 'planner_answer'):
                continue
            if _sha256_file(_abs(e['path'])) != e['sha256']:
                raise ValueError(f"{name} ({e['path']}) differs from the lock's sha256")
        for name, e in (lock.get('code_files') or {}).items():
            if _sha256_file(_abs(e['path'])) != e['sha256']:
                print(f"note: {name} changed since the lock (its sha256 {e['sha256'][:12]}); the identities are made "
                      'for the code as it stands', flush=True)
        check_lock_constants(lock)
    return lock


def check_inventory(lock: Mapping, tags: Optional[Sequence[str]] = None) -> List[str]:
    """The saved reads as they stand against the lock's inventory: the tags whose digest differs."""
    want = {e['tag']: e['digest'] for e in lock['reads']['models']['inventory']}
    tags = list(want) if tags is None else list(tags)
    now = {e['tag']: e['digest'] for e in run_inventory(tags)}
    return [t for t in tags if now.get(t) != want.get(t)]


def check_frame_files(lock: Mapping) -> List[str]:
    """The per-frame files as they stand against the lock's sha256: the names that differ."""
    return [n for n, e in (lock.get('frame_files') or {}).items() if _sha256_file(_abs(e['path'])) != e['sha256']]


# ---------------------------------------------------------------------------
# the identities (design item 1), by code state

def code_state(files: Optional[Sequence[str]] = None, root: Optional[Path] = None) -> dict:
    """The state of the code the identities and parts run: the sha256 of each of `files` (default CODE_FILES, relative
    to `root`, default the repository) and `digest`, the sha256 of the [file, sha256] pairs in that order. No olfsysm
    build enters: nothing is simulated."""
    root = H.HERE if root is None else Path(root)
    files = tuple(CODE_FILES if files is None else files)
    sha = {f: _sha256_file(root / f) for f in files}
    return dict(files=sha, digest=hashlib.sha256(json.dumps([[f, sha[f]] for f in files]).encode()).hexdigest())


def identity_paths(digest: str) -> Tuple[Path, Path]:
    """The identities of the code state `digest`: (identity_<its first 12 characters>.csv, .json)."""
    stem = f'identity_{str(digest)[:12]}'
    return results_dir() / f'{stem}.csv', results_dir() / f'{stem}.json'


def _row(identity: str, stage: str, item: str, ours: float, theirs: float, tol: float = IDENTITY_TOL,
         **extra) -> dict:
    o, t = float(ours), float(theirs)
    d = abs(o - t) if (np.isfinite(o) and np.isfinite(t)) else (0.0 if (np.isnan(o) and np.isnan(t)) else np.inf)
    return dict(identity=identity, stage=stage, item=item, ours=o, theirs=t, diff=d, tol=tol,
                differ=int(not d <= tol), **extra)


def e173_values() -> Dict[str, Dict[str, float]]:
    """E173's rows of the responders late over early (its part_change_summary.csv, criterion 'stage')."""
    d = pd.read_csv(_shared('results', E173, E173_SUMMARY))
    d = d[d.late_over_early.notna() & (d.criterion == 'stage')]
    out = {}
    for s in STAGES:
        x = d[d.stage == s]
        if len(x) != 1:
            raise RuntimeError(f'{E173_SUMMARY}: {len(x)} rows for {s}')
        out[s] = {c: float(x[c].iloc[0]) for c in E173_COLUMNS}
    return out


def flies_rate_fall() -> Dict[str, dict]:
    """The responders late over early per stage from the per-ROI table by this code (`fly_windows`, `fly_rate`,
    `rate_fall` over E173's draws, `boot_draws`)."""
    wins = {s: fly_windows(s) for s in STAGES}
    draws = boot_draws({s: len(wins[s]) for s in STAGES})
    out = {}
    for s in STAGES:
        fl = list(wins[s])
        re = [fly_rate(wins[s][f]['early']) for f in fl]
        rl = [fly_rate(wins[s][f]['late']) for f in fl]
        out[s] = dict(rate_fall(re, rl, draws[s]), flies=fl)
    return out


def identity_e173(log=print) -> List[dict]:
    """Identity 1: E173's responders late over early, its intervals and its flies' range, from the per-ROI table by this
    code, against E173's outputs (IDENTITY_TOL) and against the entry's two decimals (QUOTED_TOL)."""
    t0 = time.time()
    ours, theirs = flies_rate_fall(), e173_values()
    rows = []
    for s in STAGES:
        for c in E173_COLUMNS:
            rows.append(_row('1_e173', s, c, ours[s][c], theirs[s][c], source=f'{E173}/{E173_SUMMARY}'))
        for c, q in QUOTED_E173[s].items():
            rows.append(_row('1_e173', s, f'{c} (the entry, two decimals)', round(ours[s][c], 2), q, QUOTED_TOL,
                             source='the entry'))
    log(f"identity 1 (E173): {sum(r['differ'] for r in rows)} of {len(rows)} differ ({time.time() - t0:.0f} s)")
    return rows


def e175_fall_rows() -> pd.DataFrame:
    return pd.read_csv(_shared('results', E175, E175_FALL))


MODEL_READINGS: Dict[str, Tuple[str, str]] = {
    'record': (EARLY, LATE), 'independent_late_noise': (EARLY, 'late_beside'),
    'windows_own_noise': ('early_own', 'late_own')}


def model_reads(tags_rows: Sequence[Tuple[str, str, str]], dirs: Optional[Sequence[Path]], flies,
                log=print, with_beside: bool = False, window_sd: Optional[Mapping[str, Mapping[str, float]]] = None,
                experiment: str = E175) -> Tuple[List[dict], List[dict]]:
    """Every (arm, wiring, tag) at both stages through `model_windows`: rows of the fall (as E175's score_fall.csv) and,
    with `with_beside`, rows of the index per reading (MODEL_READINGS: 'record', 'independent_late_noise' and, with
    `window_sd` (per stage {'early', 'late'}), 'windows_own_noise'), each with its thirds ('early_<third>',
    'late_<third>', 'n_<third>'); the 'record' row with 'noise_free' and 'own_units'. A read whose file is missing,
    whose trial mean is not the reading's population (above IDENTITY_TOL) or whose windows keep different regions gets
    rows with status "not read: <reason>" and no index (the rulings' edit 6); the reads go on."""
    fall_rows, idx_rows = [], []
    readings = [r for r in MODEL_READINGS if r != 'windows_own_noise' or window_sd is not None]
    for arm, w, tag in tags_rows:
        t0 = time.time()
        lab = dict(experiment=experiment, arm=arm, wiring=w, tag=tag)
        try:
            run = load_on_run(tag, dirs)
        except (FileNotFoundError, OSError) as e:
            why = f'not read: a file of the read is missing ({e!r})'[:300]
            for s in STAGES:
                fall_rows.append(dict(lab, stage=s, status=why))
                if with_beside:
                    idx_rows += [dict(lab, stage=s, reading=r, index=np.nan, status=why) for r in readings]
            log(f'{tag}: {why}')
            continue
        wi = WIRINGS.index(w)
        for s in STAGES:
            mw = model_windows(run, s, wi, flies, beside_late=with_beside,
                               window_sd=(window_sd or {}).get(s) if with_beside else None)
            mvr = max(mw['mean_vs_reading'].values())
            why = ('not read: the windows keep different regions' if not mw['regions_same'] else
                   "not read: the trial mean is not the reading's population" if not mvr <= IDENTITY_TOL else 'read')
            fall_rows.append(dict(lab, stage=s, n_regions_record=mw['n_regions_record'],
                                  early=mw['rate'][EARLY], n_regions_early=mw['n_regions_early'],
                                  late=mw['rate'][LATE], n_regions_late=mw['n_regions_late'], ratio=mw['ratio'],
                                  regions_same=mw['regions_same'], mean_vs_reading=mvr, status=why))
            if with_beside:
                for reading in readings:
                    ek, lk = MODEL_READINGS[reading]
                    if why != 'read':
                        idx_rows.append(dict(lab, stage=s, reading=reading, index=np.nan, status=why))
                        continue
                    mi = model_index(mw, lk, ek)
                    row = dict(lab, stage=s, reading=reading, index=mi['index'], status=mi['status'],
                               n_entries=mi.get('n_entries', 0),
                               **{f'fall_{k}': v for k, v in (mi.get('falls') or {}).items()},
                               **thirds_columns(mi.get('thirds')))
                    if reading == 'record':
                        row.update(noise_free=mi.get('noise_free', np.nan), own_units=mi.get('own_units', np.nan))
                    idx_rows.append(row)
        del run
        log(f'{tag}: {time.time() - t0:.0f} s')
    return fall_rows, idx_rows


def identity_e175(log=print, tags_rows: Optional[Sequence[Tuple[str, str, str]]] = None) -> List[dict]:
    """Identity 2: E175's rows of the fall from its saved windows by this code (`load_on_run`, `model_windows`), per
    arm, wiring and stage against score_fall.csv (IDENTITY_TOL), with the trial means the reading's population exactly
    and the windows' regions the same; then each stage's range over the arms and wirings against the entry's two
    decimals."""
    R = _R()
    t0 = time.time()
    ref = e175_fall_rows()
    if tags_rows is None:
        tags_rows = [(a, w, model_tag(a, w)) for a in E175_ARMS for w in WIRINGS]
    fall, _ = model_reads(tags_rows, e175_read_dirs(), R.FlyCache(), log=log)
    ours = pd.DataFrame(fall)
    rows = []
    for r in ours.itertuples():
        x = ref[(ref.arm == r.arm) & (ref.wiring == r.wiring) & (ref.stage == r.stage)]
        key = f'{r.arm}|{r.wiring}'
        if len(x) != 1:
            rows.append(_row('2_e175', r.stage, f'{key}|row', np.nan, 1.0, source=f'{E175}/{E175_FALL}'))
            continue
        for c in E175_COLUMNS:
            rows.append(_row('2_e175', r.stage, f'{key}|{c}', getattr(r, c), float(x[c].iloc[0]),
                             source=f'{E175}/{E175_FALL}'))
        rows.append(_row('2_e175', r.stage, f'{key}|trial mean vs the reading', r.mean_vs_reading, 0.0,
                         source="kcq.stage_readings' read_stage"))
        rows.append(_row('2_e175', r.stage, f'{key}|regions the same in early, late and record',
                         float(bool(r.regions_same)), 1.0, 0.0, source='kept_regions'))
    for s in STAGES:
        x = ours[ours.stage == s].ratio
        lo, hi = QUOTED_E175[s]
        rows.append(_row('2_e175', s, 'range low (the entry, two decimals)', round(float(x.min()), 2), lo, QUOTED_TOL,
                         source='the entry'))
        rows.append(_row('2_e175', s, 'range high (the entry, two decimals)', round(float(x.max()), 2), hi, QUOTED_TOL,
                         source='the entry'))
    n_ref = len(ref[ref.arm.isin(E175_ARMS)])
    rows.append(_row('2_e175', 'all', 'rows read against the rows of record', float(len(ours)), float(n_ref), 0.0,
                     source=f'{E175}/{E175_FALL}'))
    log(f"identity 2 (E175): {sum(r['differ'] for r in rows)} of {len(rows)} differ ({time.time() - t0:.0f} s)")
    return rows


def identity_summary(tab: pd.DataFrame, lock: Mapping) -> dict:
    """The record of the identities' rows: 'complete' where both identities have rows, 'exact' where complete and no
    row differs, the failed rows."""
    have = set(tab.identity.astype(str)) if len(tab) else set()
    complete = bool(set(IDENTITIES) <= have)
    failed = tab[tab['differ'] != 0][['identity', 'stage', 'item', 'ours', 'theirs']].to_dict('records') \
        if len(tab) else []
    return dict(lock_sha256=lock['sha256'], complete=complete, exact=bool(complete and not failed),
                n_rows=int(len(tab)), failed=failed,
                by_identity={k: dict(rows=int((tab.identity == k).sum()), differ=int(tab[tab.identity == k].differ.sum()))
                             for k in IDENTITIES} if len(tab) else {})


def part_identities(log=print) -> dict:
    """Design item 1 under the committed lock, for the code as it stands (`code_state`): identity 1 (`identity_e173`)
    and identity 2 (`identity_e175`); identity_<digest[:12]>.csv and .json. A record of this state under the lock that
    is complete and exact is returned without reading again; one that is not is kept under a dated name. Reads only
    quantities of record: no form index, third or class."""
    lock = require_lock()
    bad = check_inventory(lock)
    if bad:
        raise ValueError(f"saved reads differ from the lock's inventory: {bad[:5]}")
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
    log(f"E179 identities: code state {state['digest'][:12]}, {_now()}")
    rows = identity_e173(log)
    _write_csv(pd.DataFrame(rows), cp.name)
    rows += identity_e175(log)
    if code_state()['digest'] != state['digest']:
        raise RuntimeError('the code changed while the identities were made: no record written (make them again)')
    tab = pd.DataFrame(rows)
    _write_csv(tab, cp.name)
    rec = dict(part='identities', script=SCRIPT, **identity_summary(tab, lock), code_state=state, csv=cp.name,
               csv_sha256=_sha256_file(cp), seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
               **_commits())
    _write_json(jp, rec)
    log(f"E179 identities ({jp.name}): complete {rec['complete']}, exact {rec['exact']}"
        + (f"; failed {rec['failed'][:5]}" if rec['failed'] else '') + f" ({rec['seconds']:.0f} s)")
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
    """The identity record of the code as it stands, complete under the lock (`identity_record`); with `exact` also
    exact (RuntimeError otherwise: outcome (z), it stops)."""
    state = code_state() if state is None else state
    rec = identity_record(lock, str(state['digest']))
    if exact and not rec.get('exact'):
        raise RuntimeError(f"an identity fails for the code state {str(state['digest'])[:12]} (outcome (z)): "
                           f"{rec.get('failed')}")
    return rec


# ---------------------------------------------------------------------------
# the rulings on OPEN_POINTS (a planner's, before any statistic of the form is read)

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
    lock) to experiments/E179_rulings.json and results/.../rulings.json, the same bytes; a record of other contents is
    not rewritten. Then commit the copy: the parts that read the form open with it."""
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
    """The planner's rulings on the lock's open points, which come before any statistic of the form: experiments/
    E179_rulings.json, committed with no change, the same bytes as results/.../rulings.json, naming the lock's sha256
    and the planner and ruling on every one of OPEN_POINTS (`check_rulings`). PermissionError otherwise."""
    R = _R()
    copy = RULINGS_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f"{copy.name}: no rulings on the lock's open points yet (a planner rules before any "
                              'statistic of the form is read)')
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
    `exact` is False), in that order; every part that reads the form calls it first."""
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
# the parts that read the form (each behind `_gate`)

def flies_stage(stage: str, draws: np.ndarray, halves: Mapping[str, Sequence[str]],
                wins: Optional[Mapping[str, Mapping[str, np.ndarray]]] = None) -> dict:
    """One stage's flies: their pairs and thirds, the index with its interval, halves and class, the beside
    indices and the odors' rows; and the rulings' edit 2 beside: 'overall_fall' (the size of the fall), 'within_odor'
    (the same reading with the thirds made within each odor of a fold), 'unresponsive' (each fly's levels of the pairs
    at or below 0 on the strength repeat, and their means over flies) and 'shift_out' (the reading with each fly's two
    levels taken out of its thirds' means; a fly without such pairs left as it is, and named). `wins` defaults to
    `fly_windows(stage)`."""
    wins = fly_windows(stage) if wins is None else wins
    flies = list(wins)
    pairs, thirds = per_fly_thirds(wins)
    rd = stage_reading(thirds, flies, draws, halves)
    own = beside_indices(pairs)
    pv = [v for v in own['per_fly'].values() if np.isfinite(v)]
    rd.update(flies=flies, beside=dict(per_fly=own['per_fly'], entries=own['entries'], per_fold=own['per_fold']),
              fly_range=[float(min(pv)), float(max(pv))] if pv else [np.nan, np.nan])
    rd['overall_fall'] = overall_fall(pairs)
    th_odor = {}
    for f, p in pairs.items():
        t = assign_thirds(p, by=('fold', 'odor'))
        th_odor[f] = fly_thirds(p, t)
    rd['within_odor'] = stage_reading(th_odor, flies, draws, halves)
    lv = {f: unresponsive_levels(wins[f]['early'], wins[f]['late']) for f in flies}
    fin = [f for f in flies if np.isfinite(lv[f]['early']) and np.isfinite(lv[f]['late'])]
    rd['unresponsive'] = dict(per_fly=lv, mean_early=float(np.mean([lv[f]['early'] for f in fin])) if fin else np.nan,
                              mean_late=float(np.mean([lv[f]['late'] for f in fin])) if fin else np.nan,
                              flies_without=[f for f in flies if f not in fin])
    th_shift = {f: shifted_thirds(thirds[f], lv[f]) for f in flies}
    rd['shift_out'] = stage_reading(th_shift, flies, draws, halves)
    return dict(reading=rd, pairs=pairs, thirds=thirds, within_odor=th_odor, shift_out=th_shift,
                odors=odor_rows(stage, pairs, odors()))


def part_flies(log=print) -> dict:
    """Design item 3: the index at the boutons and at the claws, its interval over E173's resamples of flies, its value
    on each half, the class; each fly's own index, the entries' and each fold's beside; each odor's fall against its
    strength. flies_index.json, flies_thirds.csv, flies_odors.csv."""
    lock, rul, ident = _gate()
    t0 = time.time()
    halves = {s: lock['reads']['flies']['stages'][s]['halves'] for s in STAGES}
    wins = {s: fly_windows(s) for s in STAGES}
    for s in STAGES:
        if list(wins[s]) != lock['reads']['flies']['stages'][s]['flies']:
            raise RuntimeError(f"{s}: the flies are not the lock's")
    draws = boot_draws({s: len(wins[s]) for s in STAGES})
    out, trows, orows = {}, [], []
    for s in STAGES:
        r = flies_stage(s, draws[s], halves[s], wins[s])
        out[s] = r['reading']
        for reading, th in (('record', r['thirds']), ('within_odor', r['within_odor']), ('shift_out', r['shift_out'])):
            for f, t in th.items():
                trows += [dict(stage=s, reading=reading, fly=f, third=THIRD_NAMES[k], early=t.loc[k, 'early'],
                               late=t.loc[k, 'late'], n=int(t.loc[k, 'n'])) for k in THIRDS]
        orows += r['odors']
        rd = r['reading']
        log(f"flies {s}: index {fmt_index(rd['index'])} [{fmt_index(rd['lo'])}, {fmt_index(rd['hi'])}], halves "
            f"{', '.join(fmt_index(v) for v in rd['halves'].values())}: {rd['cls']['written']}; within odor "
            f"{rd['within_odor']['cls']['written']}; levels out {rd['shift_out']['cls']['written']}; size of the fall "
            f"{rd['overall_fall']:.3f}")
    _write_json(results_dir() / 'flies_index.json', dict(lock_sha256=lock['sha256'], stages=out))
    _write_csv(pd.DataFrame(trows), 'flies_thirds.csv')
    _write_csv(pd.DataFrame(orows), 'flies_odors.csv')
    provenance('flies', lock, rul, ident, t0)
    return out


def window_sds(wins: Optional[Mapping[str, Mapping[str, Mapping[str, np.ndarray]]]] = None
               ) -> Dict[str, Dict[str, float]]:
    """Per stage the flies' single-trial residual SD of the early and the late window (`residual_sd` over
    `fly_windows`), as the planted check makes them: the models' 'windows_own_noise' reading (the rulings' edit 4)."""
    out = {}
    for s in STAGES:
        w = fly_windows(s) if wins is None else wins[s]
        out[s] = {EARLY: residual_sd([d['early'] for d in w.values()]), LATE: residual_sd([d['late'] for d in w.values()])}
    return out


def part_models(log=print, external: Sequence[str] = (), external_only: bool = False) -> pd.DataFrame:
    """Design item 4: every arm's index per wiring and stage (the reading of record and, beside, independent late noise,
    the windows' own noise, no noise and the model's own units; each wiring's thirds), models_index.csv and
    models_fall.csv; with `external`, E176's and E177's megamat reads at 3 s as their reads come in
    (`external_arm_reads`), models_index_<exp>.csv and models_fall_<exp>.csv (the rulings' edit 6); `external_only`
    reads those alone, so that E175's tables are not written again."""
    R = _R()
    lock, rul, ident = _gate()
    if not external_only:
        bad = check_inventory(lock)
        if bad:
            raise ValueError(f"saved reads differ from the lock's inventory: {bad[:5]}")
    t0 = time.time()
    flies = R.FlyCache()
    sds = window_sds()
    log(f'the windows\' own single-trial noise SDs: {sds}')
    tab = pd.DataFrame()
    if not external_only:
        tags_rows = [(a, w, model_tag(a, w)) for a in E175_ARMS for w in WIRINGS]
        fall, idx = model_reads(tags_rows, e175_read_dirs(), flies, log=log, with_beside=True, window_sd=sds)
        tab = pd.DataFrame(idx)
        _write_csv(tab, 'models_index.csv')
        _write_csv(pd.DataFrame(fall), 'models_fall.csv')
    ext_files = {}
    for exp in external:
        rows = external_arm_reads(exp)
        if not len(rows):
            log(f'{exp}: no megamat reads at 3 s on hand')
            continue
        dirs = external_read_dirs(exp)
        trs = [(str(r.arm), str(r.wiring), str(r.tag)) for r in rows.itertuples()]
        ext_files[exp] = run_inventory([t for _, _, t in trs], dirs)
        f2, i2 = model_reads(trs, dirs, flies, log=log, with_beside=True, window_sd=sds, experiment=exp)
        _write_csv(pd.DataFrame(i2), f'models_index_{exp}.csv')
        _write_csv(pd.DataFrame(f2), f'models_fall_{exp}.csv')
    provenance('models' if not external_only else 'models_external', lock, rul, ident, t0, window_sd=sds,
               external={k: v for k, v in ext_files.items()})
    return tab


def planted_stage(stage: str, target: float, draws: np.ndarray, halves: Mapping[str, Sequence[str]],
                  wins: Mapping[str, Mapping[str, np.ndarray]], n_draws: int = N_PLANT_DRAWS,
                  seed: int = PLANT_SEED) -> Tuple[List[dict], dict]:
    """The planted check at one stage (OPEN_POINTS 'planted_*'): per form, curve and draw the index, its interval, its
    halves and its class; and the forms' sizes and the curves' K."""
    flies = list(wins)
    truth = {f: _nanmean(np.asarray(wins[f]['early'], dtype=float), axis=0) for f in flies}
    tl = [truth[f] for f in flies]
    sd = {EARLY: residual_sd([wins[f]['early'] for f in flies]), LATE: residual_sd([wins[f]['late'] for f in flies])}
    sizes = {form: solve_size(tl, form, target) for form in PLANT_FORMS}
    Ks = {c: curve_K(tl, q) for c, q in PLANT_CURVES.items()}
    rows = []
    for d in range(n_draws):
        rng = np.random.default_rng([seed, STAGES.index(stage), d])
        Z = {f: (rng.standard_normal((N_REPEATS,) + truth[f].shape), rng.standard_normal((N_REPEATS,) + truth[f].shape))
             for f in flies}
        for form in PLANT_FORMS:
            late_truth = {f: plant(truth[f], form, sizes[form]) for f in flies}
            for c, K in Ks.items():
                w = {f: dict(zip((EARLY, LATE), planted_trials(truth[f], late_truth[f], sd[EARLY], sd[LATE],
                                                               Z[f][0], Z[f][1], K))) for f in flies}
                _, th = per_fly_thirds(w)
                rd = stage_reading(th, flies, draws, halves)
                rows.append(dict(stage=stage, form=form, curve=c, draw=d, index=rd['index'], lo=rd['lo'], hi=rd['hi'],
                                 n_dropped=rd['n_dropped'], **{f'half_{h}': v for h, v in rd['halves'].items()},
                                 cls=rd['cls']['cls'], written=rd['cls']['written'], named=rd['cls']['cls'] == form))
    return rows, dict(target=target, sizes=sizes, K=Ks, sd=sd)


def planted_named(rows: pd.DataFrame, curve: str = PLANT_CURVE, named_min: int = PLANT_NAMED_MIN) -> dict:
    """Per stage and form, the draws on which the class names the form under `curve`; 'passes_by_stage' (every form
    named at that stage; None for a stage with no rows, as planted_own's where there is no fall to plant) and 'passes'
    (at every stage read)."""
    out, by = {}, {}
    for s in STAGES:
        xs = rows[(rows.stage == s) & (rows.curve == curve)] if len(rows) else rows
        if not len(xs):
            out[s], by[s] = {}, None
            continue
        out[s] = {}
        for form in PLANT_FORMS:
            x = xs[xs.form == form]
            n = int(x.named.sum())
            out[s][form] = dict(named_draws=n, draws=int(len(x)), named=bool(n >= named_min))
        by[s] = bool(all(v['named'] for v in out[s].values()))
    read = [v for v in by.values() if v is not None]
    return dict(curve=curve, named_min=named_min, by_stage=out, passes_by_stage=by,
                passes=bool(read and all(read)))


def planted_confusion(rows: pd.DataFrame) -> Dict[str, Dict[str, Dict[str, Dict[str, int]]]]:
    """Per stage, curve and planted form, the number of draws by the class read (the rulings' edit 3)."""
    out: Dict[str, Dict[str, Dict[str, Dict[str, int]]]] = {}
    if not len(rows):
        return out
    for (s, c, form), g in rows.groupby(['stage', 'curve', 'form'], sort=False):
        out.setdefault(str(s), {}).setdefault(str(c), {})[str(form)] = {str(k): int(v) for k, v in
                                                                       g['cls'].value_counts().items()}
    return out


def _planted_log(summ: Mapping, label: str, log) -> None:
    for c in (PLANT_CURVE_F,) + PLANT_LADDER:
        n = summ['named'][c]
        parts = []
        for s in STAGES:
            if n['passes_by_stage'].get(s) is None:
                parts.append(f'{s} not read')
                continue
            parts.append(f"{s} " + ', '.join(f"{f} {v['named_draws']}/{v['draws']}" for f, v in n['by_stage'][s].items()))
        log(f"{label} under '{c}'{' (the curve (f) reads)' if c == PLANT_CURVE_F else ''}: " + '; '.join(parts))


def part_planted(log=print) -> dict:
    """Design item 2: the planted check, planted.csv and planted_summary.json (the forms' sizes and the curves' K per
    stage, the named counts under each curve with each stage's pass, 'curve_f' (the curve (f) reads, PLANT_CURVE_F)
    and 'confusion' (the draws by the class read))."""
    lock, rul, ident = _gate()
    t0 = time.time()
    halves = {s: lock['reads']['flies']['stages'][s]['halves'] for s in STAGES}
    wins = {s: fly_windows(s) for s in STAGES}
    draws = boot_draws({s: len(wins[s]) for s in STAGES})
    targets = {s: v['late_over_early'] for s, v in e173_values().items()}
    rows, meta = [], {}
    for s in STAGES:
        r, m = planted_stage(s, targets[s], draws[s], halves[s], wins[s])
        rows += r
        meta[s] = m
        log(f'planted {s}: target {targets[s]:.4f}, sizes {m["sizes"]}, K {m["K"]}, noise SD {m["sd"]}')
    tab = pd.DataFrame(rows)
    _write_csv(tab, 'planted.csv')
    summ = dict(lock_sha256=lock['sha256'], stages=meta, curve_f=PLANT_CURVE_F, ladder=list(PLANT_LADDER),
                named={c: planted_named(tab, c) for c in PLANT_CURVES}, confusion=planted_confusion(tab))
    _write_json(results_dir() / 'planted_summary.json', summ)
    provenance('planted', lock, rul, ident, t0)
    _planted_log(summ, 'planted check at the size of record', log)
    return summ


def own_target(fall: float) -> Optional[float]:
    """The planted_own target of a stage: its overall fall where it lies between 0 and 1, else None (no fall to
    plant)."""
    fall = float(fall)
    return fall if (np.isfinite(fall) and 0 < fall < 1) else None


def part_planted_own(log=print, wins: Optional[Mapping[str, Mapping]] = None) -> dict:
    """The rulings' edit 3: the planted check again at the flies' own size (each stage's 'overall_fall' from part
    flies, where it lies between 0 and 1; "no fall to plant" otherwise), with the same draws, every curve. Needs
    flies_index.json under this lock (PermissionError before). planted_own.csv, planted_own_summary.json (targets,
    sizes, K, named, confusion) and its provenance. `wins` (per stage, the flies' windows) defaults to
    `fly_windows`."""
    lock, rul, ident = _gate()
    t0 = time.time()
    fj = _read_json(results_dir() / 'flies_index.json')
    if fj.get('lock_sha256') != lock['sha256']:
        raise PermissionError('planted_own needs part flies under this lock (flies_index.json)')
    halves = {s: lock['reads']['flies']['stages'][s]['halves'] for s in STAGES}
    wins = {s: fly_windows(s) for s in STAGES} if wins is None else wins
    draws = boot_draws({s: len(wins[s]) for s in STAGES})
    targets, rows, meta = {}, [], {}
    for s in STAGES:
        fall = float(fj['stages'][s].get('overall_fall', np.nan))
        t = own_target(fall)
        targets[s] = dict(overall_fall=fall, target=t, status='read' if t is not None else NO_FALL_TO_PLANT)
        if t is None:
            log(f'planted_own {s}: overall fall {fall}: {NO_FALL_TO_PLANT}')
            continue
        r, m = planted_stage(s, t, draws[s], halves[s], wins[s])
        rows += r
        meta[s] = m
        log(f'planted_own {s}: target {t:.4f}, sizes {m["sizes"]}, K {m["K"]}')
    tab = pd.DataFrame(rows)
    _write_csv(tab, 'planted_own.csv')
    summ = dict(lock_sha256=lock['sha256'], targets=targets, stages=meta, curve_f=PLANT_CURVE_F,
                named={c: planted_named(tab, c) for c in PLANT_CURVES}, confusion=planted_confusion(tab))
    _write_json(results_dir() / 'planted_own_summary.json', summ)
    provenance('planted_own', lock, rul, ident, t0)
    if len(tab):
        _planted_log(summ, "planted check at the flies' own size", log)
    return summ


def frame_times() -> np.ndarray:
    a, b, d = FRAME_GRID
    return np.round(np.arange(a, b + d / 2, d), 6)


def decay_fit(t: np.ndarray, trace: np.ndarray, fit: Tuple[float, float] = DECAY_FIT,
              end: float = ODOR_END) -> float:
    """tau (s) from a least-squares fit through the origin of log(trace / trace at `end`) on t - end over the frames of
    `fit` where the trace is positive; NaN where none is or the slope is not negative."""
    t, y = np.asarray(t, dtype=float), np.asarray(trace, dtype=float)
    j = np.flatnonzero(np.abs(t - end) < 1e-6)
    if not len(j) or not y[j[0]] > 0:
        return np.nan
    m = (t >= fit[0] - 1e-6) & (t <= fit[1] + 1e-6) & (y > 0)
    if m.sum() < 2:
        return np.nan
    x, z = t[m] - end, np.log(y[m] / y[j[0]])
    slope = float((x * z).sum() / (x * x).sum())
    return -1.0 / slope if slope < 0 else np.nan


def carry_share(t: np.ndarray, trace: np.ndarray, tau: float) -> dict:
    """The early and late windows' levels of a trace and the share of the late level that the early level, decaying
    with tau from the early window's end, would carry: early x mean over the late frames of exp(-(t - 1.0) / tau) over
    late."""
    t, y = np.asarray(t, dtype=float), np.asarray(trace, dtype=float)
    me = (t >= WINDOWS[EARLY][0] - 1e-6) & (t <= WINDOWS[EARLY][1] + 1e-6)
    ml = (t >= WINDOWS[LATE][0] - 1e-6) & (t <= WINDOWS[LATE][1] + 1e-6)
    e, l_ = float(y[me].mean()), float(y[ml].mean())
    carried = e * float(np.exp(-(t[ml] - EARLY_END) / tau).mean()) if np.isfinite(tau) else np.nan
    return dict(early_level=e, late_level=l_, carried=carried, share=carried / l_ if l_ else np.nan)


def decay_fly(stage: str, acq: str, path: Path) -> List[dict]:
    """One fly's decay rows (OPEN_POINTS 'decay'): all its pairs above 2 SDs on the window of record's trial mean, and
    by thirds of that strength."""
    import xarray as xr
    from data_prep import remy_per_roi_data as RR
    v = NOISE_VAR[ROI_STAGE[stage]]
    ds = xr.open_dataset(path)
    try:
        t = np.round(ds['time'].to_numpy().astype(float), 6)
        stims = [str(s) for s in ds['stim'].to_numpy()]
        x = ds[v].to_numpy().astype(float)
    finally:
        ds.close()
    sd = RR.noise_sd(x, t, PRE_WINDOW)
    keep = np.isfinite(sd) & (sd > 0)
    pre = x[..., RR.frame_mask(t, PRE_WINDOW)].mean(axis=-1)
    Y = ((x - pre[..., None]) / np.where(keep, sd, np.nan)[None, :, None])[:, keep]
    del x
    o_t = np.asarray([RR.odor_of_stim(s) for s in stims])
    M = np.stack([Y[o_t == o].mean(axis=0) for o in odors()], axis=1)          # ROIs x odors x frames
    rec = M[..., RR.frame_mask(t, WINDOWS[RECORD])].mean(axis=-1)
    sel = np.isfinite(rec) & (rec > CRITERION)
    traces = M[sel]                                                            # pairs x frames
    strength = rec[sel]
    rows = []
    groups = {'all': np.ones(len(strength), dtype=bool)}
    if len(strength) >= MIN_PAIRS_FOR_THIRDS:
        order = np.argsort(strength, kind='stable')
        rank = np.empty(len(strength), dtype=int)
        rank[order] = np.arange(len(strength))
        for k in THIRDS:
            groups[THIRD_NAMES[k]] = (3 * rank) // len(strength) == k
    for g, m in groups.items():
        tr = traces[m].mean(axis=0) if m.any() else np.full(len(t), np.nan)
        tau = decay_fit(t, tr)
        rows.append(dict(stage=stage, fly=acq, group=g, n_pairs=int(m.sum()), tau=tau, **carry_share(t, tr, tau)))
    return rows


def part_decay(log=print) -> pd.DataFrame:
    """Design item 5 (beside): the indicator's decay after the odor's end per stage and fly, from the per-frame files
    the lock names (their sha256 checked), decay.csv and decay_summary.csv (the stage's mean and range over flies)."""
    lock, rul, ident = _gate()
    bad = check_frame_files(lock)
    if bad:
        raise ValueError(f"per-frame files differ from the lock's sha256: {bad}")
    t0 = time.time()
    rows = []
    for st, acq, p in _E173().frame_sources():
        stage = {v: k for k, v in ROI_STAGE.items()}[st]
        rows += decay_fly(stage, acq, p)
        log(f'decay {stage} {acq}')
    tab = pd.DataFrame(rows)
    _write_csv(tab, 'decay.csv')
    summ = tab.groupby(['stage', 'group'])[['tau', 'share']].agg(['mean', 'min', 'max']).reset_index()
    summ.columns = ['_'.join(c).strip('_') for c in summ.columns]
    _write_csv(summ, 'decay_summary.csv')
    provenance('decay', lock, rul, ident, t0)
    return tab


def megamat_failed_holds(experiment: str, reads: Optional[pd.DataFrame] = None) -> Optional[Dict[str, List[str]]]:
    """The failed megamat holds at 3 s of an experiment's reads (the rulings' edit 5): E175's `failed_holds` on its
    reads table (results/<experiment>/reads_*.csv, the last row per tag; or `reads`), the rows with panel 'megamat' and
    pulse 3.0, as {arm: wirings}; None where the table lacks the hold's columns."""
    P = _P()
    need = {'arm', 'panel', 'wiring', 'pulse', 'at_bound_thr', 'at_bound_apl', 'rate_on', 'rate_off', 'frac_on_target',
            'frac_off_target'}
    if reads is None:
        fs = sorted(_shared('results', experiment).glob('reads_*.csv'))
        if not fs:
            return None
        reads = pd.concat([pd.read_csv(f, dtype={'code_digest': str}) for f in fs], ignore_index=True, sort=False)
        reads = reads.drop_duplicates('tag', keep='last')
    if not need <= set(reads.columns):
        return None
    m = reads[(reads.panel.astype(str) == PANEL) & (pd.to_numeric(reads.pulse, errors='coerce') == MODEL_PULSE)]
    return {a: list(d.get(PANEL, [])) for a, d in P.failed_holds(m).items() if d.get(PANEL)}


WRITTEN: Dict[str, str] = {'has': "has the flies' form", 'no_fall': "the flies' index without the flies' fall",
                           'not': "does not have the flies' form"}


def model_classes(models: pd.DataFrame, flies_idx: Mapping[str, Mapping], reading: str = 'record',
                  falls: Optional[pd.DataFrame] = None, failed: Optional[Mapping[str, Optional[Mapping]]] = None,
                  fall_interval: Optional[Mapping[str, Mapping[str, float]]] = None) -> dict:
    """Per experiment, arm and stage "an arm has the flies' form" (`has_flies_form`) from the models' index rows
    (`reading`), against the flies' interval and the range of the flies' own indices; 6 of 8, or 3 of 4 for an arm
    read on T's four only (OPEN_POINTS 'model_class'). With the rulings' edit 5: 'arm_index' (the wirings as flies,
    `arm_index`) with 'arm_falls' and 'pooled_inside'; 'fall_inside' and 'gives_fall' (the wirings whose response rate
    late over early, `falls`' 'ratio', lies inside E173's interval, `fall_interval`, at the same need); 'hold_failed'
    (the wirings read whose megamat hold fails, `failed`: experiment -> {arm: wirings}, or None where its table lacks
    the hold's columns), with any of which the status is E175's HOLD_FAILS, 'has' None and 'inside_held' the count over
    the others; 'written'; and 'near_tie' also where 'has' differs from 'pooled_inside'."""
    P = _P()
    out: Dict[str, dict] = {}
    if not len(models):
        return out
    for (exp, arm), g in models[models.reading == reading].groupby(['experiment', 'arm'], sort=False):
        rec = {}
        fexp = (failed or {}).get(exp, {}) if failed is not None else {}
        for s in STAGES:
            x = g[g.stage == s].drop_duplicates('wiring', keep='last').set_index('wiring')
            ws = [w for w in WIRINGS if w in x.index]
            need = MIN_WIRINGS if len(ws) == len(WIRINGS) else (MIN_WIRINGS_T if set(ws) == set(T_WIRINGS) else None)
            fr = flies_idx[s]
            if need is None:
                rec[s] = dict(status="not read: the wirings read are neither the eight nor T's four", wirings=ws)
                continue
            idx = {w: float(x.loc[w, 'index']) for w in ws}
            h = has_flies_form(idx, fr['lo'], fr['hi'], need, ws, tuple(fr['fly_range']))
            ok = x[pd.to_numeric(x['index'], errors='coerce').notna()].reset_index()
            ai = arm_index(ok) if len(ok) else np.nan
            per = {str(r['wiring']): thirds_frame(r) for _, r in ok.iterrows()}
            af = thirds_fall(per) if per else {k: np.nan for k in THIRDS}
            pooled = bool(np.isfinite(ai) and fr['lo'] <= ai <= fr['hi'])
            h.update(status='read', on="T's four" if need == MIN_WIRINGS_T else 'the eight wirings', indices=idx,
                     indices_written={w: fmt_index(v) for w, v in idx.items()},
                     wiring_falls={w: {THIRD_NAMES[k]: float(x.loc[w, f'fall_{THIRD_NAMES[k]}'])
                                       if f'fall_{THIRD_NAMES[k]}' in x else np.nan for k in THIRDS} for w in ws},
                     arm_index=ai, arm_index_written=fmt_index(ai), arm_falls={THIRD_NAMES[k]: v for k, v in af.items()},
                     pooled_inside=pooled)
            for c in ('noise_free', 'own_units'):
                if c in x:
                    h[c] = {w: float(x.loc[w, c]) for w in ws}
            gives = None
            if falls is not None and fall_interval is not None and len(falls):
                fx = falls[(falls.experiment == exp) & (falls.arm == arm) & (falls.stage == s)]
                fx = fx.drop_duplicates('wiring', keep='last').set_index('wiring')
                iv = fall_interval[s]
                r = pd.to_numeric(fx['ratio'], errors='coerce') if 'ratio' in fx else pd.Series(dtype=float)
                fin = [w for w in ws if w in r.index and np.isfinite(r[w])]
                h['fall_inside'] = int(sum(1 for w in fin if iv['lo'] <= r[w] <= iv['hi']))
                h['fall_ratios'] = {w: float(r[w]) for w in fin}
                gives = bool(h['fall_inside'] >= need)
            h['gives_fall'] = gives
            hf = None if (failed is not None and (failed or {}).get(exp) is None) else \
                sorted(w for w in (fexp or {}).get(arm, []) if w in ws)
            h['hold_failed'] = hf
            if hf:
                held = [w for w in ws if w not in hf and np.isfinite(idx[w])]
                h.update(status=P.HOLD_FAILS, has=None, written=P.HOLD_FAILS,
                         inside_held=int(sum(1 for w in held if fr['lo'] <= idx[w] <= fr['hi'])))
            else:
                h['written'] = (WRITTEN['has'] if (h['has'] and gives) else WRITTEN['no_fall'] if h['has']
                                else WRITTEN['not'])
                h['near_tie'] = bool(h['near_tie'] or (h['has'] != pooled))
            rec[s] = h
        out[f'{exp}|{arm}'] = rec
    return out


def _under(pj: Mapping, lock: Mapping) -> bool:
    return bool(pj) and pj.get('lock_sha256') == lock['sha256']


def part_score(log=print) -> dict:
    """The classes and the letter (classes.json; the rulings' edit 7): each stage's class from part flies with its
    readings within each odor and with the unresponsive levels out; the planted check with no curve, stage by stage
    ((f)), and at the flies' own size ((d)'s words); the qualifiers; "an arm has the flies' form" from part models
    (the reading of record and the windows' own noise; E176's and E177's where read); the letter by `outcome`; the
    near-ties as the rulings list them. (z) where the identities of the code as it stands are not exact."""
    lock = require_lock()
    rul = require_rulings(lock)
    ident = require_identity(lock, exact=False)
    t0 = time.time()
    if not ident.get('exact'):
        res = dict(lock_sha256=lock['sha256'], outcome=outcome(False, {}, None), identities=ident.get('failed'))
        _write_json(results_dir() / 'classes.json', res)
        return res
    fj = _read_json(results_dir() / 'flies_index.json')
    if not _under(fj, lock):
        raise PermissionError('part flies has not run under this lock')
    pj = _read_json(results_dir() / 'planted_summary.json')
    po = _read_json(results_dir() / 'planted_own_summary.json')
    flies_idx = fj['stages']
    classes = {s: flies_idx[s]['cls'] for s in STAGES}
    planted_by = pj['named'][PLANT_CURVE_F]['passes_by_stage'] if _under(pj, lock) else None
    own_by = po['named'][PLANT_CURVE_F]['passes_by_stage'] if _under(po, lock) else None
    out = outcome(True, classes, planted_by, own_by)
    quals = {s: qualifiers(classes[s]['cls'], (pj.get('confusion') or {}).get(s, {}) if _under(pj, lock) else {},
                           (po.get('confusion') or {}).get(s) if _under(po, lock) else None) for s in STAGES}
    mfs = sorted(results_dir().glob('models_index*.csv'))
    ffs = sorted(results_dir().glob('models_fall*.csv'))
    models = pd.concat([pd.read_csv(f) for f in mfs], ignore_index=True) if mfs else pd.DataFrame()
    falls = pd.concat([pd.read_csv(f) for f in ffs], ignore_index=True) if ffs else pd.DataFrame()
    exps = sorted(set(models.experiment)) if len(models) else []
    failed = {e: megamat_failed_holds(e) for e in exps}
    e173 = e173_values()
    mc, mc_own = {}, {}
    if len(models):
        mc = model_classes(models, flies_idx, 'record', falls, failed, e173)
        mc_own = model_classes(models, flies_idx, 'windows_own_noise', falls, failed, e173)
    near = []
    for s in STAGES:
        if classes[s].get('overlap'):
            near.append(f"{s}: {classes[s]['written']} (an overlap)")
        for rd, label in (('within_odor', 'with the thirds within each odor'),
                          ('shift_out', 'with the unresponsive levels out')):
            c2 = flies_idx[s][rd]['cls']
            if c2['cls'] != classes[s]['cls']:
                extra = '; not told from a common shift of the late window' if rd == 'shift_out' else ''
                near.append(f"{s}: {classes[s]['written']} of record, {c2['written']} {label}{extra}")
    if out.get('e_near_tie'):
        near.append('(e): the two stages share a class that holds')
    for k, rec in mc.items():
        for s, v in rec.items():
            if v.get('status') not in ('read', _P().HOLD_FAILS):
                continue
            o = (mc_own.get(k) or {}).get(s) or {}
            if v.get('status') == 'read' and v.get('near_tie'):
                near.append(f"{k} {s}: {v['inside']} of {len(v['wirings'])} inside, the arm's index "
                            f"{'inside' if v['pooled_inside'] else 'outside'}")
            if v.get('has') is not None and o.get('has') is not None and v['has'] != o['has']:
                near.append(f"{k} {s}: has the flies' form {v['has']} of record, {o['has']} under the windows' own "
                            'noise')
    res = dict(lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], stages=flies_idx,
               classes={s: dict(record=classes[s], within_odor=flies_idx[s]['within_odor']['cls'],
                                shift_out=flies_idx[s]['shift_out']['cls']) for s in STAGES},
               planted=pj.get('named') if _under(pj, lock) else None,
               planted_own=dict(targets=po.get('targets'), named=po.get('named')) if _under(po, lock) else None,
               qualifiers=quals, models=mc, models_windows_own_noise=mc_own, failed_holds=failed,
               f_stages=out.get('f_stages'), descriptions=out.get('descriptions'), e_near_tie=out.get('e_near_tie'),
               e_not_given=out.get('e_not_given'), d_reading=out.get('d_reading'), near_ties=near, outcome=out)
    _write_json(results_dir() / 'classes.json', res)
    provenance('score', lock, rul, ident, t0)
    log(f"score: letter {out['letter']} beside {out.get('beside')} (f at {out.get('f_stages')}); near-ties {len(near)}")
    return res


# ---------------------------------------------------------------------------

PARTS: Dict[str, Callable] = {'planted': part_planted, 'flies': part_flies, 'planted_own': part_planted_own,
                              'decay': part_decay, 'score': part_score}


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=['lock', 'identities', 'rulings', 'planted', 'flies', 'planted_own', 'models', 'decay',
                             'score'])
    ap.add_argument('--record', type=Path, default=None, help="--part rulings: the planner's rulings record (JSON)")
    ap.add_argument('--external', action='append', default=[],
                    help='--part models: also read this experiment\'s arms (E176_threshold_accommodation, '
                         'E177_bouton_depletion_pulses)')
    ap.add_argument('--external-only', action='store_true',
                    help="--part models: read the --external experiments' arms alone (E175's tables not written again)")
    a = ap.parse_args(argv)
    if a.part == 'lock':
        make_lock()
    elif a.part == 'identities':
        part_identities()
    elif a.part == 'rulings':
        if a.record is None:
            ap.error('--part rulings needs --record <json>')
        make_rulings_record(a.record)
    elif a.part == 'models':
        part_models(external=a.external, external_only=a.external_only)
    else:
        PARTS[a.part]()


if __name__ == '__main__':
    main()

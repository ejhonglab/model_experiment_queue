"""E167's score, its rulings' record, the score identity, E143's resampled reading and step 0's side table, all without
a simulation (experiment_priorities.md, E167; experiments/E167_calyx_neighbourhood_kckc.py, whose `part_score` this is).
Kept out of the read module, which the read lanes load, so that this file can change while the lanes run (E108's
`_still_clean` checks only the files a lane has loaded), as experiments/E144_score.py is kept out of E144's.

The rulings: notes/E167_rulings.md (the planner's, before the lock, recorded in it) and notes/E167_rulings_edits.md (the
planner's rulings on the code's eight points, planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07
10:13, given at 10:30 from step 0's tables, the lock and the module, and from no read; and its "Second rulings" on the
score code's four points, appended by a second Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07, given at
12:10 from the score identity and before any E167 read was scored). The edits are held verbatim in the rulings' record
(`--part rulings`), never in the lock, and the score refuses without it; the text above the second rulings' heading is
checked against its sha256 of 10:31 (EDITS_FIRST_SHA256), so the first rulings are shown unchanged. How the code reads
the edits is in APPLIED, which the record holds too.

The score (`--part score`), on the measure in force (strength by odor; E139's `e136`), its stages E136's readable ones:
- the hemibrain (step 1): each form at each dose and draw (an E167 arm, 'DA0-D5.8', ...) against the unrefitted family
  on T (P3, P4, M2, M3) against the held-out half of the flies, by E136's classes (`classify`; E141's score: the spreads
  the family's over its eight wirings, E141's classes.json; rule 3's guard on every view; no class for a failed hold or
  a wiring outside a realism band); the counted matrix at each dose (E139's B at x1, E141's D1.8 and D5.8) and E141's
  saved shuffle (S, x3.24) read through the same path beside;
- the male calyces (step 2): each feature at each dose against the calyx's own family on its four wirings, by E144's
  classes (`E144_score.classify_on`, the hemibrain family's spreads), the calyx's own matrix at the same dose (E144's
  D1.8 and D5.8) through the same path beside;
- the rulings' reading: near-ties (`near_tie_of`), a form's class at a dose from its two draws (`form_class`), the
  difference between the draws on each panel, the forms against the counted matrix and against each other ("told
  apart", `versus`, `told_apart`), the step-1 pattern table (`pattern_row`: the letter at x5.83, a description at x1.8;
  `pattern_firmness`: whether its reading is "as a near-tie"), "carries a hold" on a male calyx (`carries`) with the KD
  note's text, and the outcomes (a) to (d) (`outcomes`; (d) of record with the references counted);
- beside: all flies and the fit half, the held-out panels on every view, the APL16 reads with the realism bands and
  E67's APL-effect statistics, and the price on the APL effect (E139's calibrated pattern part) against the family and
  against the counted matrix (`E144_score.price_on`).
It runs on partial reads: every value it can read is tabulated, and a class waits on every planned read of its arm and
of its reference (the lock's read list), its missing reads named. The score identity (`score_identity_of`) is checked
on every score: the saved reads of the counted matrices, the saved shuffle and the male calyces' own matrices return
their classes of record through this path, or the score stops.

Outputs: <shared>/results/E167_calyx_neighbourhood_kckc/ (rulings.json, score_identity.json, score_identity_values.csv,
score.json, tables.md, score_megamat.csv, score_panels.csv, score_panels_all_views.csv, score_apl16.csv,
score_realism.csv, stage_classes.json, provenance_score.json; after `--part resampled` e143_*.csv, e143_intervals.json and
provenance_resampled.json; after `--part resampled --references` (a check of the path only, before the reads are in)
e143_references_check.csv and e143_references_check.json; after
`--part step0_side` step0_side_kcs.csv, step0_side_kcs.md and step0_side.json; after `--part coinput`
coinput_by_wiring.csv and coinput_by_wiring.md, a note's table).

Usage (from the repository root, with -m, so that a worktree's own experiments/ package is the one imported):
    ./venv/bin/python -u -m experiments.E167_score --part rulings    # then commit experiments/E167_rulings.json
    ./venv/bin/python -u -m experiments.E167_score --part score_identity
    ./venv/bin/python -u -m experiments.E167_score --part score
    ./venv/bin/python -u -m experiments.E167_score --part resampled  # after the score
    ./venv/bin/python -u -m experiments.E167_score --part resampled --references  # the path's check on the references
    ./venv/bin/python -u -m experiments.E167_score --part step0_side
    ./venv/bin/python -u -m experiments.E167_score --part coinput
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import time
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from experiments import E167_calyx_neighbourhood_kckc as M

EXPERIMENT = M.EXPERIMENT
SCRIPT = 'experiments/E167_score.py'
RULINGS_NAME = 'rulings.json'
EDITS_NOTE = 'notes/E167_rulings_edits.md'
# the edits' note as ruled, with its second rulings appended (given at 12:10; the record holds its text verbatim)
EDITS_SHA256 = '0d3c9b6c11c787ce0c70f895634e497d8c720dcb112f4fd4ebf2f681d06d959a'
# the text above the second rulings' heading: the note as hal posted it, 2026-12-07 10:31 (the first rulings)
EDITS_FIRST_SHA256 = 'a0f4187a7f9f31990209c67467859ce437f8fba1ddc7c34f152152f2cbabc112'
SECOND_HEADING = '## Second rulings: the score code\'s four points, before any E167 read is scored'
EDITS_PLANNER = ('a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 10:13 (the rulings given at 10:30), '
                 'and a second, claude-fable-5-2, spawned from hal 2026-12-07 (the second rulings given at 12:10)')
# paths in place of the defaults (tests): 'rulings_copy', 'edits'
PATHS: Dict[str, Path] = {}

HEMI = 'H'
PANEL = 'megamat'
PANEL_INPUTS: Tuple[str, ...] = ('validation2', 'mixtures', 'apl16')
# the counted matrix at each dose on the hemibrain (the lock's base_points' counted_reads) and the saved shuffle
COUNTED: Dict[str, str] = {'D1': 'B_inhadd1000', 'D1.8': 'D1.8_inhadd1000', 'D5.8': 'D5.8_inhadd1000'}
SHUFFLE = 'S_inhadd1000'
E141_NAMES: Tuple[str, ...] = ('D1.8_inhadd1000', 'D5.8_inhadd1000', SHUFFLE)
E139_NAMES: Tuple[str, ...] = ('B_inhadd1000',)
MALE_DOSES: Tuple[str, ...] = ('D1.8', 'D5.8')
DECIDES = 'D5.8'        # ruling 7: x5.83 decides (a) and (b); x1.8 a description; x1 decides nothing
DESCRIBES = 'D1.8'
# the classes of record the score identity returns (ruling 8 of the edits): the hemibrain's in E141's classes.json,
# the male calyces' own matrices' in E144's
RECORD_CLASSES: Dict[str, Tuple[str, str]] = {
    'B_inhadd1000': ('E141_kckc_rise_forms', 'megamat only'),
    'D1.8_inhadd1000': ('E141_kckc_rise_forms', 'holds'),
    'D5.8_inhadd1000': ('E141_kckc_rise_forms', 'holds'),
    SHUFFLE: ('E141_kckc_rise_forms', 'no class'),
    'L_D1.8': ('E144_a1_malecns_calyces', "strength at another view's cost"),
    'L_D5.8': ('E144_a1_malecns_calyces', 'no class'),
    'R_D1.8': ('E144_a1_malecns_calyces', 'megamat only'),
    'R_D5.8': ('E144_a1_malecns_calyces', 'holds'),
}
# the second rulings' point 1: every reference whose class is 'holds' holds as a near-tie through this path (the counted
# matrix at x1.8 and x5.83, the right calyx's own matrix at x5.83); the score identity checks it, since (d) of record
# rests on it (the second rulings' point 2)
RECORD_NEAR_TIES: Dict[str, bool] = {'D1.8_inhadd1000': True, 'D5.8_inhadd1000': True, 'R_D5.8': True}
# the second rulings' point 4: E143's shares of resamples giving each reference's class (E143's class_shares.csv for the
# counted matrix, E144's e143_class_shares.csv for the male calyces' own matrices); `--part resampled --references`
# checks this path against them
RECORD_SHARES: Dict[str, Tuple[str, float]] = {
    'B_inhadd1000': ('E143_megamat_fly_sampling', 0.836),
    'D1.8_inhadd1000': ('E143_megamat_fly_sampling', 0.380),
    'D5.8_inhadd1000': ('E143_megamat_fly_sampling', 0.260),
    'L_D1.8': ('E144_a1_malecns_calyces', 0.857),
    'R_D1.8': ('E144_a1_malecns_calyces', 0.285),
    'R_D5.8': ('E144_a1_malecns_calyces', 0.189),
}
SHARE_TOL = 0.0005        # the shares of record are given to three decimals
# a per-wiring value of this path against its table of record: equal within this (the same runs, the same reading)
VALUE_TOL = 1e-9
NO_CLASS = ('no class', 'reads missing')
# a form's states (`form_class`): a hold shared by every draw is one of the first two; the pattern table reads both as
# "holds", (c) and (d) count only the first (the second rulings' point 1)
HOLDS_BEYOND = 'holds beyond a near-tie'
HOLDS_NEAR = 'holds as a near-tie'
HOLDING: Tuple[str, ...] = (HOLDS_BEYOND, HOLDS_NEAR)

# the edits' point 1: the step-1 pattern table (its rows' texts verbatim), with the second rulings' point 5's row added
# after the second
PATTERNS: Tuple[Tuple[str, str, str, str], ...] = (
    ('holds', 'does not hold, and is told apart from DA', 'a',
     'Proximity within a few um is enough, without the type structure, reciprocity or the partners themselves. Each '
     "KC's amount with the types and the zones is not enough. Place is separated from amount."),
    ('holds', 'holds', 'a',
     "Both keep each KC's own amount whole and little else in common. Place is not shown. Ruling 9's follow-up applies "
     'here, and only here.'),
    ('holds', 'anything else', 'a',
     'Distance alone holds where the matrix holds. ZP is neither read as holding nor shown to fall short of DA, so place '
     'is not separated from amount.'),
    ('does not hold', 'holds', 'neither',
     "The type structure, each sender's column or the question's zones, with each KC's amount. Fine proximity is "
     'neither needed nor enough.'),
    ('does not hold, and is told apart from the counted matrix', 'the same', 'b',
     'Something no built form keeps: the reciprocated pairs, the fine proximity with the type structure, or the '
     'partners themselves. The three are not told apart.'),
    ('anything else', '', 'neither, or (d)',
     'Draws that differ, a form with no class, or a form not told apart from the counted matrix.'),
)
# the rows (0-based) that read a form as holding, and which forms
ROWS_HOLDING: Dict[int, Tuple[str, ...]] = {0: ('DA',), 1: ('DA', 'ZP'), 2: ('DA',), 3: ('ZP',)}
ROW_B = 4
# the second rulings' point 1: a row's reading "as a near-tie" (texts verbatim): for a row that reads a form as holding,
# and for (b)
FIRMNESS_TEXTS: Dict[str, str] = {
    'holding': ("As a near-tie: the counted matrix's own hold at this dose is a near-tie, so a form that holds where the "
                'matrix holds does so no more firmly than the matrix. A lead, to be confirmed on held-out flies, wirings '
                'or panels.'),
    'b': ("The counted matrix's own hold at this dose is a near-tie. What stands is that both forms fall short beyond a "
          'near-tie in both draws and are told apart from the counted matrix.'),
}
# the second rulings' point 1: (d) beside a letter (verbatim)
D_BESIDE_LETTER = ('Where (d) applies beside a letter, no claim that rests on a hold is carried forward: the lead closes '
                   "as megamat's flies can read it. A difference that is told apart in both draws is kept, as a "
                   'description of the model.')
NOT_THEREBY_BETTER = ('A form that holds beyond a near-tie where the counted matrix does not is not thereby better than '
                      'it. Only a told-apart difference says that.')
# the edits' point 2: what (c) means through KD and KS (the note's text, verbatim)
KD_TEXT: Tuple[str, ...] = (
    "KD gives each KC the hemibrain's number of KC-KC inputs at its rank within type, each contact weaker (block "
    "factors 0.67 to 0.81). The share of pairs stays below the hemibrain's (0.0087 and 0.0085 against 0.0093), since "
    'the male calyces have more KCs.',
    "Moved with it, toward the hemibrain's values: the share of reciprocated contacts and, on the right calyx, six KCs' "
    'summed input. Kept: the shares by pair of KC types, the summed weight and the weight by distance.',
    '(c) through KD says: more KC-KC inputs per KC, each weaker, as the hemibrain has them, or the lower share of '
    'reciprocated contacts that comes with them. The two are not told apart, and it rests on one draw.',
    'If (c) comes out through KD, hal raises with Tom a second draw and a density builder whose added contacts are '
    "reciprocated at the calyx's own share. If it comes out on the right calyx alone, the six KCs are named beside it.",
    '(c) through KS says the shares by pair of KC types. KS moves little else (CV 0.430 to 0.447 on the left and 0.995 '
    'to 0.993 on the right).',
)
# the panels whose differences "told apart" reads (E141's table of each arm against A1: the megamat stage error and the
# held-out panels of the class); each megamat stage and the kiwi mixtures beside
TOLD_PANELS: Tuple[str, ...] = ('megamat', 'validation2/validation2/on', 'mixtures/cmix/on', 'apl16/apl16/on',
                                'apl16/apl16/off')

# how the code reads the rulings' edits (in the record; `require_rulings` compares it)
APPLIED: Dict[str, str] = {
    'lock': ('the lock stands byte for byte (experiments/E167_lock.json); no builder, matrix, arm, dose or read '
             'changes (points 1 to 7 accepted as built)'),
    'point_1': ("the step-1 pattern table (PATTERNS: the edits' point 1 rows with their texts verbatim, and the second "
                "rulings' point 5 row after the second) at x5.83 gives the letter and is filled at x1.8 as a description "
                "(`pattern_row`, its rows checked in order); 'holds' (the second rulings' point 1, in place of the "
                "first rulings' sentence) is the class 'holds' in both draws, whether or not a draw's hold is a "
                "near-tie (`form_class`'s two hold states, 'holds beyond a near-tie' in every draw and 'holds as a "
                "near-tie', both read as holding); 'does not hold' (the narrowest reading, accepted as built) is one "
                "class other than 'holds' that both draws share, not 'no class' and beyond a near-tie in both; "
                "anything else (draws that differ, a class other than 'holds' as a near-tie, no class, reads missing) "
                "is the last row; 'told apart' as built; each row's reading is 'as a near-tie' where the counted "
                "matrix's hold at that dose is a near-tie or a form the row reads as holding holds as a near-tie "
                "(`pattern_firmness`), with the second rulings' texts (FIRMNESS_TEXTS, verbatim) for a row that reads "
                'a form as holding and for (b)'),
    'told_apart': ("ruling 7's test: a panel's difference (the mean over the four wirings of the per-wiring "
                   "difference) beyond that panel's spread (the family's, as the classes read it), on the same panel "
                   "and in the same direction in both draws, on the panels of E141's table against A1 (the megamat "
                   "stage error and the four held-out panels of the class; each megamat stage and the kiwi mixtures "
                   "beside); between a form and the counted matrix at the same dose, or between the two forms (draw 0 "
                   "with draw 0, draw 1 with draw 1); at x1 (one draw) on the one draw. 'Not told apart' (ruling 7) is "
                   'a form whose class differs from the counted matrix\'s while it is not told apart from it'),
    'near_tie': ("ruling 7: the comparisons that decide a class are those whose outcome, flipped alone, changes it "
                 "(the megamat improvement against its bar of twice E136's standard error; a stage, a guard view or a "
                 "held-out panel worse than its spread); each one's margin is its distance from its threshold; a "
                 "class is a near-tie when a deciding margin is under the standard error of that change over the four "
                 "wirings (the SD of the per-wiring changes over sqrt(4)); the same with E136's standard error (the "
                 "larger of that and half the spread) beside; E143's share of resamples giving the class beside "
                 "(`--part resampled`), never in its place; the rule kept by the second rulings' point 1, with the "
                 "record's correction that the counted matrix's hold at x5.83 is a near-tie, as at x1.8 and as the "
                 "right calyx's own matrix's at x5.83, so that no reference holds beyond a near-tie; the score identity "
                 'checks these near-ties (RECORD_NEAR_TIES) beside the classes of record'),
    'point_2': ("KD as built, no rebuild; (c) through KD and KS (`carries`) with the note's text (KD_TEXT, verbatim); "
                'the six KCs (step0_side_kcs.csv) named beside a (c) through KD on the right calyx alone'),
    'point_8': ("this record; each draw classed by itself; a form's class at a dose the class both draws share, else "
                'no single class, counted as a near-tie; the difference between the two draws on each panel beside, '
                "as a yardstick; a form with no class gives no (a), its class as scored (the classes' ladder without "
                "the reasons for no class) beside, its panels still compared with the counted matrix's; the score "
                'identity on every score (`score_identity_of`); the added prediction beside the committed one'),
    'point_8_carries': ("ruling 8: a male feature carries a hold where it holds beyond a near-tie against its calyx's "
                        "family at a dose where the calyx's own matrix does not hold (as the score reads the own "
                        "matrix); where the own matrix holds (the right's x5.83) only the difference from it is read; "
                        "a feature that holds as a near-tie does not carry (the second rulings' point 1), and where "
                        "the own matrix's class is itself a near-tie or the feature is not told apart from the own "
                        "matrix, (c) says so beside it"),
    'outcomes': ("(a) or (b) from the pattern at x5.83 only, with every read of its two forms in, said 'as a near-tie' "
                 "where its row's reading is, with the second rulings' text; (c) where any male feature carries a "
                 "hold; (d) of record (the second rulings' point 2) is 'd_with_references': no hold beyond a near-tie "
                 "in either step, counting E167's arms (a form's class at a dose from both draws on the hemibrain, a "
                 "feature's one class on a male calyx) and the references the steps read them against (the counted "
                 "matrix at each dose, each male calyx's own matrix), given once every read is in or, while reads "
                 "are missing, None unless a hold beyond a near-tie is already read; beside it the value over E167's "
                 "arms alone ('d_arms_only'); where (d) applies beside a letter, the second rulings' text for it "
                 "(D_BESIDE_LETTER), and where a form holds beyond a near-tie, that it is not thereby better than "
                 "the counted matrix (NOT_THEREBY_BETTER); ruling 9's follow-up named for the second row and for the "
                 "added row (that ZP, the form nearest that shuffle, gave no reading), with (d) said beside it where "
                 '(d) applies'),
    'second_point_3': ("'does not hold' accepted as built (the second rulings' point 3): both draws share one class "
                       "other than 'holds', not 'no class', beyond a near-tie in both; draws with two different "
                       "classes other than 'holds', and a form with no class, stay in the last row and give neither "
                       "(a) nor (b), each draw's class, its class as scored and the told-apart tests beside"),
    'second_point_4': ("E143's resampled part (`--part resampled`) runs once, after all 288 points are in and the "
                       "final score is written, and decides nothing (no class, no letter, not (c), not (d)); each "
                       "class is quoted with its share and each form's class at a dose with the share of resamples on "
                       "which both draws give it (`resampled_form_shares`), E143's 0.8 beside as a description; "
                       "before then only as a check of the path on the references (`--part resampled --references`: "
                       "their classes through this path, with no score.json, against the shares of record, "
                       "RECORD_SHARES); on the male calyces the shares are approximate (E143's read-once shortcut is "
                       'loose there)'),
    'second_point_5': ("the added row (the pattern table's third, checked after the first two): DA holds (either hold "
                       "state) and ZP anything else gives (a), with its text verbatim; ruling 9's follow-up raised "
                       "with Tom there too, said with it that ZP, the form nearest that shuffle, gave no reading; with "
                       'DA not read as holding, the last row stands'),
    'second_prediction': ("the committed prediction read on this reading: 'a form by place stands in there' is (a), "
                          "as a near-tie or not; 'only the counted matrix holds' is (b); 'no form is told apart from "
                          "the counted matrix at x5.83' is the told-apart test as built; the second rulings' added "
                          'prediction beside the first (ADDED_PREDICTIONS)'),
    'not_asked': ("the six right-calyx KCs with the largest summed input before and after KD and each calyx's largest-"
                  'input KC (step0_side_kcs.csv, `part_step0_side`, from the saved matrices; no existing step-0 file '
                  'changes)'),
}
ADDED_PREDICTION = ('If one form is told apart from the counted matrix at x5.83, it is DA and not ZP, about 2 to 1. If '
                    '(c) comes out, it is through KD and not KS, about 2 to 1.')
# the second rulings' added prediction (judgment, from the references and before any read)
ADDED_PREDICTION_SECOND = '(d) applies, about 2 in 3.'
ADDED_PREDICTIONS: Tuple[str, ...] = (ADDED_PREDICTION, ADDED_PREDICTION_SECOND)


# ---------------------------------------------------------------------------
# small helpers

def results_dir() -> Path:
    return M.results_dir()


def rulings_copy() -> Path:
    return Path(PATHS['rulings_copy']) if 'rulings_copy' in PATHS else H.HERE / 'experiments' / 'E167_rulings.json'


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _sd(x) -> float:
    x = np.asarray(list(x), dtype=float)
    return float(np.std(x, ddof=1)) if len(x) > 1 else np.nan


def _mean(x) -> float:
    x = [float(v) for v in x if v is not None and np.isfinite(v)]
    return float(np.mean(x)) if x else np.nan


def _f(x, sp: str = '.3f') -> str:
    return M._f(x, sp)


# ---------------------------------------------------------------------------
# the rulings' record

def edits_path() -> Path:
    """notes/E167_rulings_edits.md in the shared directory."""
    return Path(PATHS['edits']) if 'edits' in PATHS else H.shared_dir() / EDITS_NOTE


def edits_text() -> str:
    """The rulings' edits, verbatim."""
    return edits_path().read_text()


def first_part(text: str) -> str:
    """The edits' text above the second rulings' heading (SECOND_HEADING, and the blank line before it): the note as
    ruled at 10:30. ValueError if the heading is not in the text once."""
    if text.count('\n' + SECOND_HEADING + '\n') != 1:
        raise ValueError(f'{EDITS_NOTE}: its heading {SECOND_HEADING!r} is not in it once')
    return text[:text.index('\n' + SECOND_HEADING + '\n')]


def rulings_contents(text: Optional[str] = None, lock_sha256: Optional[str] = None) -> dict:
    """The rulings' record, in E164's and E166's form (experiment, rulings, lock_sha256, host, time, commits): its
    'rulings' the edits' note verbatim ('text') with its path and sha256 (which must be EDITS_SHA256), the sha256 of
    its first part (`first_part`, which must be EDITS_FIRST_SHA256: the first rulings unchanged), the planners, how the
    code reads it (APPLIED) and the added predictions."""
    text = edits_text() if text is None else text
    sha = sha256_text(text)
    if sha != EDITS_SHA256:
        raise ValueError(f'{EDITS_NOTE} has sha256 {sha[:16]}, not the one ruled ({EDITS_SHA256[:16]})')
    first = sha256_text(first_part(text))
    if first != EDITS_FIRST_SHA256:
        raise ValueError(f'{EDITS_NOTE}: the text above its second rulings has sha256 {first[:16]}, not the first '
                         f'rulings\' ({EDITS_FIRST_SHA256[:16]})')
    lock_sha256 = M.sha256_file(M.LOCK_COPY) if lock_sha256 is None else lock_sha256
    rulings = dict(source=(f"{EDITS_NOTE} ('E167: rulings on the code's eight points, before any read', with its "
                           f"'{SECOND_HEADING[3:]}'), verbatim, planned by {EDITS_PLANNER}; applied by hal's Opus code "
                           'subagents, never in the lock'),
                   path=EDITS_NOTE, sha256=sha, text=text,
                   first_part=dict(sha256=first, ends_before=SECOND_HEADING,
                                   what='the first rulings (10:30), unchanged: the text above the second heading'),
                   applied=APPLIED, added_prediction=ADDED_PREDICTION, added_predictions=list(ADDED_PREDICTIONS),
                   rulings_note=dict(path=M.RULINGS_NOTE, recorded='in the lock (its rulings)'))
    return json.loads(json.dumps(dict(experiment=EXPERIMENT, rulings=rulings, lock_sha256=lock_sha256, host=M._host(),
                                      time=M._now(), commits=M.commits(), script=SCRIPT), default=M._json_default))


def write_rulings(text: Optional[str] = None, lock_sha256: Optional[str] = None) -> dict:
    """The rulings' record (`rulings_contents`), written to experiments/E167_rulings.json and results/.../rulings.json
    with the same bytes (never the lock); commit the first before the first score."""
    rec = rulings_contents(text, lock_sha256)
    txt = json.dumps(rec, indent=1, default=M._json_default) + '\n'
    rulings_copy().write_text(txt)
    tmp = (results_dir() / RULINGS_NAME).with_name(f'.{RULINGS_NAME}.{M._host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, results_dir() / RULINGS_NAME)
    return rec


def require_rulings(check_git: bool = True, lock: Optional[Mapping] = None) -> dict:
    """The committed rulings' record: experiments/E167_rulings.json committed with no uncommitted change (unless not
    `check_git`), the same bytes as results/.../rulings.json, its note's text hashing to its sha256 and to EDITS_SHA256,
    the note in the shared directory unchanged since, its APPLIED the code's and its lock the committed one;
    PermissionError otherwise (ValueError for another reading of the edits). Its sha256 (of the file) in 'sha256'. The
    score refuses without it."""
    from kcq import stage_readings as R
    copy = rulings_copy()
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no rulings record yet (--part rulings, then commit it)')
    if check_git and not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = results_dir() / RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from {copy.name}')
    rec = json.loads(copy.read_text())
    ed = rec.get('rulings') or {}
    if sha256_text(ed.get('text', '')) != ed.get('sha256') or ed.get('sha256') != EDITS_SHA256:
        raise PermissionError("the record's note is not the edits as ruled")
    try:
        first = sha256_text(first_part(ed['text']))
    except ValueError as e:
        raise PermissionError(str(e))
    if first != EDITS_FIRST_SHA256 or (ed.get('first_part') or {}).get('sha256') != first:
        raise PermissionError("the record's first rulings are not those of 10:30")
    on_share = edits_path()
    if on_share.exists() and sha256_text(on_share.read_text()) != EDITS_SHA256:
        raise PermissionError(f'{EDITS_NOTE} has changed since the record was written: a new record is needed')
    if ed.get('applied') != json.loads(json.dumps(APPLIED)):
        raise ValueError("the code's APPLIED differs from the committed record")
    lock = M.require_lock(check_git) if lock is None else lock
    if rec.get('lock_sha256') != lock.get('sha256'):
        raise PermissionError('the rulings are of another lock')
    rec['sha256'] = M.sha256_file(copy)
    return rec


def texts_in(text: str) -> bool:
    """Whether every copy of the edits' texts is in the note verbatim (a check of the copies): KD_TEXT, every row of
    PATTERNS, FIRMNESS_TEXTS, D_BESIDE_LETTER, NOT_THEREBY_BETTER and ADDED_PREDICTION_SECOND."""
    t = ' '.join(text.split())
    copies = [*KD_TEXT, *(p[3] for p in PATTERNS), *FIRMNESS_TEXTS.values(), D_BESIDE_LETTER, NOT_THEREBY_BETTER,
              ADDED_PREDICTION_SECOND]
    return all(' '.join(s.split()) in t for s in copies)


# ---------------------------------------------------------------------------
# the classes' ladder, near-ties, two draws and "told apart" (no simulation; planted values in the tests)

def ladder(no_class: bool, m_improves: bool, stage_worse: bool, guard_worse: bool, panel_worse: bool,
           panel_missing: bool) -> str:
    """E136's (and E144's) class from its flags: 'no class' with any reason; 'holds', 'megamat only', 'improves
    (held-out panels not all read)', "one stage at another's cost", "strength at another view's cost" or 'does not
    improve'."""
    if no_class:
        return 'no class'
    improves = m_improves and not stage_worse and not guard_worse
    if improves and not panel_worse and not panel_missing:
        return 'holds'
    if improves and panel_worse:
        return 'megamat only'
    if improves:
        return 'improves (held-out panels not all read)'
    if m_improves and stage_worse:
        return "one stage at another's cost"
    if m_improves and guard_worse:
        return "strength at another view's cost"
    return 'does not improve'


def class_comparisons(rec: Mapping, stages: Sequence[str]) -> List[dict]:
    """The comparisons of a class record (E136's `classify` or E144's `classify_on`) that its ladder reads, each with
    its role ('megamat', 'stage', 'guard_stage', 'panel', 'guard_panel'), its outcome, its threshold and its margin
    (the distance of its change from the threshold), the standard error over the wirings (the SD of the per-wiring
    changes over sqrt(n)) and E136's (the comparison's 'se')."""
    from experiments import E136_stage_population_fit as F
    out = []

    def add(name, role, c, outcome, thr):
        ch = np.asarray(c.get('changes') or [], dtype=float)
        se_w = float(np.std(ch, ddof=1) / math.sqrt(len(ch))) if len(ch) > 1 else np.nan
        out.append(dict(name=name, role=role, outcome=bool(outcome), change=float(c['change']), threshold=float(thr),
                        margin=float(abs(c['change'] - thr)), se_wirings=se_w, se_class=float(c.get('se', np.nan)),
                        n=int(c.get('n', len(ch)))))

    m = rec.get('megamat') or {}
    if m.get('complete'):
        add('megamat', 'megamat', m, m.get('improves'), -F.IMPROVE_SE * float(m['se']))
    for s in stages:
        c = (rec.get('stages') or {}).get(s) or {}
        if c.get('complete') and np.isfinite(c.get('spread', np.nan)):
            add(f'stage/{s}', 'stage', c, c.get('worse_than_spread'), c['spread'])
    gd = rec.get('guard') or {}
    for s in stages:
        c = gd.get(s) or {}
        if c.get('complete') and np.isfinite(c.get('spread', np.nan)):
            add(f'guard/{s}', 'guard_stage', c, c.get('worse_than_spread'), c['spread'])
    for key in F.HOLDS_PANELS:
        k = '/'.join(key)
        c = (rec.get('panels') or {}).get(k) or {}
        if c.get('complete') and np.isfinite(c.get('spread', np.nan)):
            add(f'panel/{k}', 'panel', c, c.get('worse_than_spread'), c['spread'])
        c = gd.get(k) or {}
        if c.get('complete') and np.isfinite(c.get('spread', np.nan)):
            add(f'guard/{k}', 'guard_panel', c, c.get('worse_than_spread'), c['spread'])
    return out


def _flags(comps: Sequence[Mapping], flip: Optional[int] = None) -> dict:
    o = [bool(c['outcome']) != (i == flip) for i, c in enumerate(comps)]
    by = lambda role: any(x for x, c in zip(o, comps) if c['role'] == role)
    return dict(m_improves=by('megamat'), stage_worse=by('stage'), guard_worse=by('guard_stage'),
                panel_worse=by('panel') or by('guard_panel'))


def as_scored(rec: Mapping, stages: Sequence[str]) -> Optional[str]:
    """A class record's class as it would be scored without its reasons for no class (a failed hold, a realism band;
    the edits' point 8: beside a form with no class); None where its comparisons are not complete."""
    if not (rec.get('megamat') or {}).get('complete'):
        return None
    comps = class_comparisons(rec, stages)
    return ladder(False, panel_missing=bool(rec.get('panel_missing')), **_flags(comps))


def near_tie_of(rec: Mapping, stages: Sequence[str]) -> dict:
    """Ruling 7's near-tie of a class (APPLIED['near_tie']): the comparisons that decide it (flipped alone, the class
    changes), their margins and standard errors; 'near_tie' where a deciding margin is under the standard error of that
    change over the wirings, 'near_tie_class_se' the same with E136's standard error; None for a record with no class
    or with reads missing. 'ladder_agrees': the ladder on the record's outcomes gives its class."""
    cls = rec.get('cls')
    if cls in NO_CLASS or cls is None or not (rec.get('megamat') or {}).get('complete'):
        return dict(near_tie=None, near_tie_class_se=None, deciding=[], ladder_agrees=None)
    comps = class_comparisons(rec, stages)
    pm = bool(rec.get('panel_missing'))
    base = ladder(False, panel_missing=pm, **_flags(comps))
    deciding = []
    for i, c in enumerate(comps):
        alt = ladder(False, panel_missing=pm, **_flags(comps, flip=i))
        if alt != base:
            deciding.append(dict(c, flipped_class=alt,
                                 near_tie=bool(np.isfinite(c['se_wirings']) and c['margin'] < c['se_wirings']),
                                 near_tie_class_se=bool(np.isfinite(c['se_class']) and c['margin'] < c['se_class'])))
    nt = any(d['near_tie'] for d in deciding)
    nt_c = any(d['near_tie_class_se'] for d in deciding)
    smallest = min(deciding, key=lambda d: d['margin'] - (d['se_wirings'] if np.isfinite(d['se_wirings']) else 0.0)) \
        if deciding else None
    return dict(near_tie=bool(nt), near_tie_class_se=bool(nt_c), deciding=deciding, ladder_agrees=bool(base == cls),
                closest=None if smallest is None else dict(name=smallest['name'], margin=smallest['margin'],
                                                           se_wirings=smallest['se_wirings']))


def form_class(recs: Sequence[Optional[Mapping]]) -> dict:
    """A form's class at a dose from its draws' records (the edits' point 8): each draw classed by itself; the class
    both share, else none ('draws differ', counted as a near-tie); with one draw (x1, a male feature) its class. The
    state the pattern table reads: a hold shared by every draw is HOLDS_BEYOND ('holds beyond a near-tie': in every
    draw) or HOLDS_NEAR ('holds as a near-tie': in a draw), both read as holding (HOLDING; the second rulings' point
    1), of which (c) and (d) count only the first; 'does not hold' (one class other than 'holds' and 'no class', beyond
    a near-tie in every draw); 'no class' (a draw with no class: no (a); its class as scored beside); 'reads missing';
    or 'undetermined' (draws that differ, another class as a near-tie, held-out panels not all read)."""
    if not recs or any(r is None or r.get('cls') in (None, 'reads missing') for r in recs):
        return dict(cls=None, state='reads missing', near_tie=None, draws=[None if r is None else r.get('cls')
                                                                           for r in recs], n_draws=len(recs))
    cls = [r['cls'] for r in recs]
    nts = [r.get('near_tie') for r in recs]
    rec = dict(draws=cls, n_draws=len(recs), draw_near_ties=nts,
               as_scored=[r.get('as_scored') for r in recs])
    if 'no class' in cls:
        return dict(rec, cls='no class' if len(set(cls)) == 1 else None, state='no class',
                    near_tie=None if len(set(cls)) == 1 else True,
                    why='a draw with no class' + ('' if len(set(cls)) == 1 else ', the draws differ'))
    if len(set(cls)) > 1:
        return dict(rec, cls=None, state='undetermined', near_tie=True, why='the draws differ')
    near = any(bool(x) for x in nts)
    c = cls[0]
    both = ' in both draws' if len(recs) > 1 else ''
    if c == 'holds':
        state = HOLDS_NEAR if near else HOLDS_BEYOND
        why = (('holds' + both + ', as a near-tie in ' + ('a draw' if len(recs) > 1 else 'its draw')) if near
               else 'holds beyond a near-tie' + both)
    elif near:
        state, why = 'undetermined', f'{c} as a near-tie in ' + ('a draw' if len(recs) > 1 else 'its draw')
    elif c == 'improves (held-out panels not all read)':
        state, why = 'undetermined', 'held-out panels not all read'
    else:
        state, why = 'does not hold', f'{c} beyond a near-tie' + both
    return dict(rec, cls=c, state=state, near_tie=near, why=why)


def panel_values_of(vals: Mapping, name: str, panel: str) -> Dict[str, float]:
    """One name's per-wiring values of a panel of TOLD_PANELS (and the stages): 'megamat' its megamat stage error,
    'stage/<stage>' a megamat stage, else a held-out panel's KC population error ('input/panel/condition')."""
    if panel == 'megamat':
        return {w: float(x['stage']) for w, x in (vals['mega'].get(name) or {}).items()}
    if panel.startswith('stage/'):
        s = panel.split('/', 1)[1]
        return {w: float(x[s]) for w, x in (vals['mega'].get(name) or {}).items()}
    key = tuple(panel.split('/'))
    return dict((vals['pv'].get(name) or {}).get(key, {}))


def versus(vals: Mapping, a: str, b: str, ws: Sequence[str], spreads: Mapping[str, float],
           panels: Sequence[str]) -> Dict[str, dict]:
    """`a` against `b` on each panel: the per-wiring differences on the wirings `ws` both have, their mean, the
    spread (the family's: 'stage' for the megamat stage error), 'beyond' (|difference| > spread), its direction, and
    'complete' (all of `ws` read on both sides)."""
    out = {}
    for p in panels:
        va, vb = panel_values_of(vals, a, p), panel_values_of(vals, b, p)
        common = [w for w in ws if w in va and w in vb]
        sk = 'stage' if p == 'megamat' else p.split('/', 1)[1] if p.startswith('stage/') else p
        sp = float(spreads.get(sk, np.nan))
        if not common:
            out[p] = dict(complete=False, n=0, spread=sp)
            continue
        ch = [va[w] - vb[w] for w in common]
        d = float(np.mean(ch))
        out[p] = dict(complete=len(common) == len(ws), n=len(common), changes=ch, diff=d, spread=sp,
                      beyond=bool(np.isfinite(sp) and abs(d) > sp), direction=int(np.sign(d)),
                      a=float(np.mean([va[w] for w in common])), b=float(np.mean([vb[w] for w in common])))
    return out


def against(F, v: str, ref: str, ws: Sequence[str], vals: Mapping, spreads: Mapping[str, float]) -> dict:
    """CLASSES['against_counted'] (E141's `against_a1` with `ref` in A1's place, on the wirings `ws`): the megamat stage
    error (E136's `compare`: 'improves' below `ref`'s by more than the bar, 'worse_than_spread'); each held-out panel of
    the class ('better' below `ref`'s by more than the family's spread, 'worse' above by more); the price on the APL
    effect against `ref` (E144's `price_on`)."""
    from experiments import E144_score as S
    mega = vals['mega']
    rec: dict = dict(reference=ref, wirings=list(ws))
    if v in mega and ref in mega:
        rec['megamat'] = F.compare({w: x['stage'] for w, x in mega[v].items()},
                                   {w: x['stage'] for w, x in mega[ref].items()}, spreads['stage'], ws)
    pn = {}
    for key in F.HOLDS_PANELS:
        k = '/'.join(key)
        c = F.compare(vals['pv'].get(v, {}).get(key, {}), vals['pv'].get(ref, {}).get(key, {}), spreads.get(k, np.nan),
                      ws)
        if c.get('complete'):
            c['better'] = bool(np.isfinite(c['spread']) and c['change'] < -c['spread'])
            c['worse'] = bool(c['worse_than_spread'])
        pn[k] = c
    rec['panels'] = pn
    rec['price'] = S.price_on(vals['parts'], v, ref, ws)
    return rec


def told_apart(pairs: Sequence[Mapping[str, dict]], panels: Sequence[str] = TOLD_PANELS) -> dict:
    """Ruling 7's "told apart" over the draws' comparisons (`versus` records, one per draw): a panel of `panels` whose
    difference is beyond its spread in every draw, in the same direction; None while a comparison is not complete."""
    if not pairs or any(not all((v.get(p) or {}).get('complete') for p in panels) for v in pairs):
        return dict(told_apart=None, panels=[], complete=False)
    hit = [p for p in panels if all(v[p]['beyond'] for v in pairs) and len({v[p]['direction'] for v in pairs}) == 1]
    return dict(told_apart=bool(hit), panels=hit, complete=True)


def draws_difference(vals: Mapping, d0: str, d1: str, ws: Sequence[str], spreads: Mapping[str, float],
                     stages: Sequence[str]) -> Dict[str, dict]:
    """The difference between a form's two draws on each panel (draw 1 minus draw 0, the edits' point 8: a yardstick
    beside): `versus` on TOLD_PANELS, each megamat stage and the kiwi mixtures."""
    return versus(vals, d1, d0, ws, spreads, list(TOLD_PANELS) + [f'stage/{s}' for s in stages] + ['mixtures/kmix/on'])


def pattern_row(da: Mapping, zp: Mapping, zp_vs_da: Mapping, da_vs_c: Mapping, zp_vs_c: Mapping) -> Tuple[int, str]:
    """The row of PATTERNS (0-based) and its letter from DA's and ZP's form classes (`form_class`) and the told-apart
    tests (`told_apart`): ZP against DA, DA against the counted matrix and ZP against the counted matrix. Either hold
    state reads as "holds"; the second rulings' added row (DA holds, ZP anything else) is checked after the first two."""
    a, z = da.get('state'), zp.get('state')
    if a in HOLDING and z == 'does not hold' and zp_vs_da.get('told_apart'):
        i = 0
    elif a in HOLDING and z in HOLDING:
        i = 1
    elif a in HOLDING:
        i = 2
    elif a == 'does not hold' and z in HOLDING:
        i = 3
    elif a == 'does not hold' and z == 'does not hold' and da_vs_c.get('told_apart') and zp_vs_c.get('told_apart'):
        i = ROW_B
    else:
        i = 5
    return i, PATTERNS[i][2]


def pattern_firmness(i: int, da: Mapping, zp: Mapping, counted: Mapping) -> dict:
    """Whether row `i`'s reading (`pattern_row`) is "as a near-tie" (the second rulings' point 1): where the counted
    matrix's hold at the dose is a near-tie (`counted`: its class and near-tie), or where a form the row reads as
    holding (ROWS_HOLDING) holds as a near-tie; with the second rulings' text for a row that reads a form as holding
    and for (b) ('text'; None for the other rows, or where only a form's near-tie makes it so)."""
    counted_near = bool(counted.get('cls') == 'holds' and counted.get('near_tie'))
    forms = dict(DA=da, ZP=zp)
    near_forms = [f for f in ROWS_HOLDING.get(i, ()) if forms[f].get('state') == HOLDS_NEAR]
    why = (["the counted matrix's hold at this dose is a near-tie"] if counted_near else []) \
        + [f'{f} holds as a near-tie' for f in near_forms]
    text = None
    if counted_near and i in ROWS_HOLDING:
        text = FIRMNESS_TEXTS['holding']
    elif counted_near and i == ROW_B:
        text = FIRMNESS_TEXTS['b']
    return dict(as_near_tie=bool(why), why=why, text=text)


# ---------------------------------------------------------------------------
# loading the reads (no simulation)

def e167_tag(arm: str, panel: str, wiring: str) -> str:
    return M.point_tag(M.Point(arm, panel, wiring))


def has_e167_run(arm: str, panel: str, wiring: str) -> bool:
    t = e167_tag(arm, panel, wiring)
    return any((Path(d) / f'{t}_run.json').exists() for d in M.read_dirs())


def load_e167(arm: str, panel: str, wiring: str):
    """An E167 read's saved run (`M.read_dirs`), or None."""
    from kcq import stage_readings as R
    if not has_e167_run(arm, panel, wiring):
        return None
    try:
        return R.load_step3_run(e167_tag(arm, panel, wiring), dirs=M.read_dirs())
    except FileNotFoundError:
        return None


def e167_loader(pt, claw_after: bool = False):
    """E136's registered-variant loader of an E167 hemibrain arm (`F.register_variant`)."""
    return load_e167(pt.arm, pt.panel, pt.wiring)


def lock_reads(lock: Mapping) -> pd.DataFrame:
    """E167's reads table (every lane's rows, the last per tag) kept to the rows read under the committed lock."""
    rt = M.reads_table()
    if not len(rt) or 'lock_sha256' not in rt.columns:
        return rt.iloc[:0]
    return rt[rt.lock_sha256.astype(str) == str(lock['sha256'])].reset_index(drop=True)


def read_status(arm: str, rows: pd.DataFrame) -> dict:
    """An E167 arm's planned points (the lock's read list) with a row under the lock and a saved run ('done'), and those
    missing."""
    tags = set(rows['tag']) if len(rows) else set()
    done, missing = [], []
    for w in M.wirings_of(arm):
        for p in M.PANELS:
            t = e167_tag(arm, p, w)
            (done if t in tags and has_e167_run(arm, p, w) else missing).append(t)
    return dict(done=done, missing=missing, n_done=len(done), n_planned=len(done) + len(missing))


def failed_holds(name: str, reads: pd.DataFrame, tol: float) -> List[str]:
    """E139's `holds_failed` of a name's reads (a read at a bracket's bound, or a rate more than `tol` from its target),
    over every read of the name in `reads`, as E141's and E144's scores apply it."""
    from experiments import E139_normalization_ladder as E139
    if not len(reads) or 'variant' not in reads.columns:
        return []
    return E139.holds_failed(name, reads, {}, tol)


def wirings_held(ws: Sequence[str], failed: Sequence[str]) -> List[str]:
    """The wirings of `ws` on which none of a name's reads failed its hold (`failed`: tags '<name>_<panel>_<wiring>',
    E144's and E167's alike)."""
    bad = {str(t).rsplit('_', 1)[-1] for t in failed}
    return [w for w in ws if w not in bad]


# ---------------------------------------------------------------------------
# reading the values (no simulation)

def stages_read(F) -> Tuple[str, ...]:
    """The stages the score reads (E136's `stage_classes_on_measure` on the measure in force, written to this
    experiment's stage_classes.json); RuntimeError if a stage is not readable."""
    cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
    M._write_json(results_dir() / 'stage_classes.json', dict(measure=F.MEASURE, classes=cl, time=M._now(),
                                                             host=M._host(), **F._commits()))
    bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
    if bad:
        raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
    return tuple(F.LOSS_STAGES)


class Reader:
    """Reads names' saved runs on their wirings through one E136 context (`F`, its measure and seed index set):
    per name the megamat stages against the held-out half (deciding), all flies and the fit half, and on every view
    against the held-out half (rule 3's guard); each held-out panel's KC population error on the measure and on every
    view; the APL16 reads with E67's statistics, the realism bands and E139's price statistics. `loader(name, panel,
    wiring)` gives a run or None; `seed_of(wiring)` its seed index. Every value is per wiring; a wiring's value does not
    depend on the wirings read with it (E144's `check_against_first`)."""

    def __init__(self, F, stages: Sequence[str], loader: Callable, seed_of: Callable[[str], int], calyx: str):
        from kcq import stage_readings as R
        self.F, self.stages, self.loader, self.seed_of, self.calyx = F, tuple(stages), loader, seed_of, calyx
        self.lock = R.require_lock()
        self.flies = {h: F.Flies(h, stages) for h in ('held', None, 'fit')}
        self.flies_guard = F.Flies('held', stages, views=None)
        self.fly_cache = R.FlyCache()
        self.vals = dict(mega={}, mega_all={}, mega_fit={}, guard={}, pv={}, g_pv={}, parts={}, flags={})
        self.rows = dict(megamat=[], panels=[], panels_all_views=[], apl16=[])

    def read(self, name: str, ws: Sequence[str], label: Mapping) -> List[str]:
        """Reads one name on `ws`; returns the wirings whose megamat run is saved."""
        F = self.F
        runs = {w: self.loader(name, PANEL, w) for w in ws}
        have = [w for w in ws if runs[w] is not None]
        runs = {w: runs[w] for w in have}
        if have:
            for half, store in (('held', 'mega'), (None, 'mega_all'), ('fit', 'mega_fit')):
                sc = F.StageLoss(self.stages, self.flies[half], self.lock, split=True)(runs)
                vals = F.megamat_values(sc, self.stages, have)
                self.vals[store][name] = vals
                base = dict(label, variant=name, calyx=self.calyx, half=half or 'all')
                self.rows['megamat'] += [dict(base, wiring=w, **x) for w, x in vals.items()]
                self.rows['megamat'].append(dict(base, wiring='mean', n_wirings=len(have),
                                                 **pd.DataFrame([vals[w] for w in have]).mean().to_dict()))
            sc = F.StageLoss(self.stages, self.flies_guard, self.lock, split=True)(runs)
            self.vals['guard'][name] = F.megamat_values(sc, self.stages, have)
        del runs
        for views, store, rkey in (('measure', 'pv', 'panels'), (None, 'g_pv', 'panels_all_views')):
            rows = self.panel_rows(name, ws, views, label)
            self.rows[rkey] += rows
            self.vals[store][name] = self.panel_values(rows)
        self.apl16(name, ws, label)
        return have

    def panel_rows(self, name: str, ws: Sequence[str], views, label: Mapping) -> List[dict]:
        """E136's `score_panels` (E144's `panels_of`) on the wirings of `ws` on which each held-out input is saved."""
        from experiments import E134_population_baseline as B
        from kcq import population_fit as P
        from kcq import stage_readings as R
        F = self.F
        vw = F.MEASURES[F.MEASURE] if views == 'measure' else views
        rows = []
        for panel in PANEL_INPUTS:
            runs = {w: self.loader(name, panel, w) for w in ws}
            pws = [w for w in ws if runs[w] is not None]
            if not pws:
                continue
            reads = {w: R.read_run(runs[w], stages=['kc_soma'], lock=self.lock, flies=self.fly_cache,
                                   seed_index=self.seed_of(w)) for w in pws}
            del runs
            for key in sorted({k for rd in reads.values() for k in rd.populations}):
                st, pan, cond = key
                fl = self.fly_cache.get(key)
                if fl is None:
                    continue
                pops = [reads[w].populations[key] for w in pws]
                fp, have = B.fly_side_read(fl)
                od = [o for o in pops[0].values.columns if o in set(have)]
                ref = P.fly_reference(fp, od, B.breadth_edges(len(od)), parts=F.measure_parts(vw))
                tab = P.wirings_as_flies(pops, ref)
                names = {p_.name: w for p_, w in zip(pops, pws)}
                sp = F.strength_split(pops, ref).add_prefix('split_')
                for nm, row in tab.iterrows():
                    rows.append(dict(label, variant=name, calyx=self.calyx, input=panel, stage=st, panel=pan,
                                     condition=cond, wiring=names.get(nm, str(nm).partition('/')[2] or str(nm)),
                                     views='all' if vw is None else '+'.join(vw), n_odors=len(od), n_flies=len(fp),
                                     n_wirings=len(pws), **{k: float(v) for k, v in row.items()},
                                     **({k: float(v) for k, v in sp.loc[nm].items()} if nm in sp.index else {})))
        return rows

    def panel_values(self, rows: Sequence[Mapping]) -> Dict[Tuple[str, str, str], Dict[str, float]]:
        out = {}
        for key in self.F.SCORED_PANELS:
            inp, pan, cond = key
            out[key] = {str(r['wiring']): float(r['error']) for r in rows
                        if r['input'] == inp and r['panel'] == pan and r['condition'] == cond
                        and str(r['wiring']) not in ('mean', 'common')}
        return out

    def apl16(self, name: str, ws: Sequence[str], label: Mapping) -> None:
        """The APL16 reads on `ws`: E67's `full_row`, E136's `apl16_realism` and the largest counts per wiring, and
        E139's `apl_effect_parts` (the price's statistics, under the calibrated readout)."""
        from experiments import E139_normalization_ladder as E139
        from experiments.E67_apl_effect_fits import full_row
        parts, flags = {}, {}
        for w in ws:
            r = self.loader(name, 'apl16', w)
            if r is None:
                continue
            o = E139.run_outputs(r)
            row = dict(label, variant=name, calyx=self.calyx, wiring=w, **full_row(o))
            row.update(self.F.apl16_realism(o['on'][0], o['off'][0]))
            for c in ('on', 'off'):
                row[f'max_count_{c}'] = float(o[c][1].to_numpy(dtype=float).max())
            parts[w] = E139.apl_effect_parts(o)
            row.update({f'price_{k}': x for k, x in parts[w].items()})
            flags[w] = row['realism_flag'] if isinstance(row['realism_flag'], str) else ''
            self.rows['apl16'].append(row)
        self.vals['parts'][name] = parts
        self.vals['flags'][name] = flags


def _guard(vals: Mapping, g_spreads: Mapping[str, float]) -> dict:
    return dict(mega=vals['guard'], panels=vals['g_pv'], spreads=g_spreads)


def _label_of(name: str) -> dict:
    if name in M.ARMS:
        a = M.ARMS[name]
        return dict(source='E167', form=a.form, draw=a.seed, dose=a.dose)
    for d, c in COUNTED.items():
        if name == c:
            return dict(source='E139' if name in E139_NAMES else 'E141', form='counted', draw=None, dose=d)
    if name == SHUFFLE:
        return dict(source='E141', form='saved shuffle', draw=None, dose='x3.24')
    if name in ('family',) or name.endswith('_family'):
        return dict(source='E134' if name == 'family' else 'E144', form='family', draw=None, dose=None)
    c, _, s = name.partition('_')
    return dict(source='E144', form='counted', draw=None, dose=s)


def score_hemibrain(stages: Sequence[str], spreads: Mapping[str, float], g_spreads: Mapping[str, float],
                    rows: pd.DataFrame, arms: Optional[Sequence[str]] = None) -> dict:
    """Step 1's values and classes (`Reader` inside E139's `e136`): the family, the counted matrix at each dose, the
    saved shuffle and every E167 hemibrain arm (or `arms`) on T against the held-out half; E136's `classify` of each
    against the family with E141's spreads, no class for a failed hold (on T), E144's `price_on` against the family
    and against the counted matrix at the same dose. An arm whose planned reads (the lock's) are not all in is 'reads
    missing', its values tabulated on what is in."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E141_kckc_rise_forms as E141
    from experiments import E144_score as S
    arms = [a for a in M.ARMS if M.ARMS[a].calyx == HEMI] if arms is None else list(arms)
    T = list(M.HEMI_WIRINGS)
    with E139.e136() as F:
        E141.register_variants(F, list(E141_NAMES))
        E139.register_variants(F, list(E139_NAMES))
        for a in arms:
            F.register_variant(a, e167_loader)
        loader = lambda v, p, w: F.load_read(F.ReadPoint(v, p, w, 'held' if p == PANEL else None))
        rd = Reader(F, stages, loader, F.seed_index, HEMI)
        refs = [F.FAMILY, *COUNTED.values(), SHUFFLE]
        for v in refs + arms:
            t0 = time.time()
            have = rd.read(v, T, _label_of(v))
            print(f'E167 score H {v}: megamat on {len(have)} of {len(T)} wirings, {time.time() - t0:.0f} s', flush=True)
        vals = rd.vals
        reads = pd.concat([rows, E141.reads_table(), E139.reads_table()], ignore_index=True, sort=False)
        status = {a: read_status(a, rows) for a in arms}
        classes = {}
        for v in refs[1:] + arms:
            if v in M.ARMS and status[v]['missing']:
                classes[v] = dict(cls='reads missing', n_done=status[v]['n_done'], n_planned=status[v]['n_planned'],
                                  missing=status[v]['missing'], **_label_of(v))
                continue
            if v not in vals['mega'] or len(vals['mega'][v]) < len(T):
                classes[v] = dict(cls='reads missing', missing=[f'{v} megamat {w}' for w in T
                                                                if w not in (vals['mega'].get(v) or {})],
                                  **_label_of(v))
                continue
            realism = {v: vals['flags'].get(v, {}), F.FAMILY: vals['flags'].get(F.FAMILY, {})}
            rec = F.classify(v, stages, vals['mega'], vals['pv'], spreads, realism, {}, None, _guard(vals, g_spreads),
                             wirings=T)
            failed = failed_holds(v, reads, F.HOLD_TOL)
            if failed:
                rec['reasons'].append('a hold fails: ' + ', '.join(failed))
                rec['cls'] = 'no class'
            rec.update(holds_failed=failed, flagged_wirings={w: f for w, f in vals['flags'].get(v, {}).items()
                                                             if f and w in T},
                       price_vs_family=S.price_on(vals['parts'], v, F.FAMILY, T), **_label_of(v))
            dose = (M.ARMS[v].dose if v in M.ARMS else None)
            if dose in COUNTED:
                rec['price_vs_counted'] = S.price_on(vals['parts'], v, COUNTED[dose], T)
            rec['as_scored'] = as_scored(rec, stages)
            rec.update(near_tie_of(rec, stages))
            classes[v] = rec
    return dict(vals=vals, rows=rd.rows, classes=classes, status=status, wirings=T, refs=refs, arms=arms)


def score_male(stages: Sequence[str], spreads: Mapping[str, float], g_spreads: Mapping[str, float],
               rows: pd.DataFrame, arms: Optional[Sequence[str]] = None) -> Dict[str, dict]:
    """Step 2's values and classes per male calyx (`Reader` inside E144's `e136_for`): the calyx's family and own
    matrix at D1.8 and D5.8 (E144's reads) and every E167 arm of the calyx (or `arms`) on its four wirings; E144's
    `classify_on` of each against the calyx's family with the hemibrain family's spreads, no class for a failed hold,
    the class on the wirings whose holds held beside (E144's `beside_on_wirings_held`), E144's `price_on` against the
    family and the own matrix."""
    from experiments import E144_a1_malecns_calyces as E144
    from experiments import E144_score as S
    arms_all = [a for a in M.ARMS if M.ARMS[a].calyx != HEMI] if arms is None else list(arms)
    reads144 = E144.reads_table()
    out = {}
    for c in M.MALE:
        ws = list(M.MALE_WIRINGS)
        arms_c = [a for a in arms_all if M.ARMS[a].calyx == c]
        refs = [E144.variant(c, 'family')] + [E144.variant(c, d) for d in MALE_DOSES]

        def loader(v, p, w, c=c):
            if v in M.ARMS:
                return load_e167(v, p, w)
            return S.load_run(E144.Point(c, v.split('_', 1)[1], w, p))
        with S.e136_for(c) as F:
            rd = Reader(F, stages, loader, lambda w, c=c: E144.seed_index(c, w), c)
            for v in refs + arms_c:
                t0 = time.time()
                have = rd.read(v, ws, _label_of(v))
                print(f'E167 score {c} {v}: megamat on {len(have)} of {len(ws)} wirings, {time.time() - t0:.0f} s',
                      flush=True)
            vals = rd.vals
            status = {a: read_status(a, rows) for a in arms_c}
            ref = refs[0]
            classes = {}
            reads = pd.concat([rows, reads144], ignore_index=True, sort=False)
            for v in refs[1:] + arms_c:
                if v in M.ARMS and status[v]['missing']:
                    classes[v] = dict(cls='reads missing', n_done=status[v]['n_done'],
                                      n_planned=status[v]['n_planned'], missing=status[v]['missing'], **_label_of(v))
                    continue
                if v not in vals['mega'] or len(vals['mega'][v]) < len(ws) or len(vals['mega'].get(ref, {})) < len(ws):
                    classes[v] = dict(cls='reads missing', **_label_of(v))
                    continue
                rec = S.classify_on(F, v, ref, ws, stages, vals['mega'], vals['pv'], spreads, vals['flags'],
                                    _guard(vals, g_spreads))
                failed = failed_holds(v, reads, F.HOLD_TOL)
                if failed:
                    rec['reasons'].append('a hold fails: ' + ', '.join(failed))
                    rec['cls'] = 'no class'
                    held = wirings_held(ws, failed)
                    if held:
                        b = S.classify_on(F, v, ref, held, stages, vals['mega'], vals['pv'], spreads, vals['flags'],
                                          _guard(vals, g_spreads))
                        b['note'] = S.HELD_NOTE
                        rec['on_wirings_held'] = b
                rec.update(holds_failed=failed, flagged_wirings={w: f for w, f in vals['flags'].get(v, {}).items()
                                                                 if f},
                           price_vs_family=S.price_on(vals['parts'], v, ref, ws), **_label_of(v))
                if v in M.ARMS:
                    rec['price_vs_own'] = S.price_on(vals['parts'], v, E144.variant(c, M.ARMS[v].dose), ws)
                rec['as_scored'] = as_scored(rec, stages)
                rec.update(near_tie_of(rec, stages))
                classes[v] = rec
        out[c] = dict(vals=vals, rows=rd.rows, classes=classes, status=status, wirings=ws, refs=refs, arms=arms_c,
                      reference=ref)
    return out


# ---------------------------------------------------------------------------
# the score identity

def record_classes() -> Dict[str, dict]:
    """The classes of record (RECORD_CLASSES) beside their experiments' classes.json."""
    out = {}
    for v, (exp, want) in RECORD_CLASSES.items():
        p = H.results_dir(exp) / 'classes.json'
        got = ((M._read_json(p).get('classes') or {}).get(v) or {}).get('cls')
        out[v] = dict(experiment=exp, ruled=want, classes_json=got, agree=bool(got == want))
    return out


def value_checks(hemi: Mapping, male: Mapping[str, dict]) -> pd.DataFrame:
    """Each reference's per-wiring values through this path against its table of record (E141's score_megamat.csv and
    score_panels.csv for the hemibrain's, E144's for the male calyces'): the megamat stage error and each stage against
    the held-out half, and each held-out panel's KC population error; the difference should be 0."""
    rows = []

    def add(v, what, w, got, want, exp):
        rows.append(dict(variant=v, statistic=what, wiring=w, score_path=got, table_value=want,
                         diff=(got - want) if np.isfinite(got) and np.isfinite(want) else np.nan, table=exp))
    groups = [('E141_kckc_rise_forms', hemi, 'arm')] + [('E144_a1_malecns_calyces', male[c], 'variant') for c in male]
    for exp, g, pcol in groups:
        d = H.results_dir(exp)
        mt = pd.read_csv(d / 'score_megamat.csv')
        pt = pd.read_csv(d / 'score_panels.csv')
        for v in g['refs']:
            for w, x in (g['vals']['mega'].get(v) or {}).items():
                m = mt[(mt.variant == v) & (mt.half == 'held') & (mt.wiring.astype(str) == w)]
                for k, got in x.items():
                    if k == 'downstream' or '_split_' in k:
                        continue
                    want = float(m.iloc[-1][k]) if len(m) and k in m.columns else np.nan
                    add(v, f'megamat/{k}', w, float(got), want, exp)
            for key, per in (g['vals']['pv'].get(v) or {}).items():
                inp, pan, cond = key
                for w, got in per.items():
                    p = pt[(pt[pcol] == v) & (pt.input == inp) & (pt.panel == pan) & (pt.condition == cond)
                           & (pt.wiring.astype(str) == w)]
                    want = float(p.iloc[-1]['error']) if len(p) else np.nan
                    add(v, '/'.join(key), w, float(got), want, exp)
    return pd.DataFrame(rows)


def score_identity_of(hemi: Mapping, male: Mapping[str, dict]) -> dict:
    """The score identity (the edits' point 8): the references' classes through this path (the counted matrix at x1,
    x1.8 and x5.83 and the saved shuffle on the hemibrain's T, each male calyx's own matrix at x1.8 and x5.83) against
    their classes of record, and their per-wiring values against their tables (`value_checks`). 'passes' where every
    class is its record's and every near-tie of record (RECORD_NEAR_TIES, the second rulings' point 1) is this path's;
    each reference's deciding comparisons (margin, standard error over the wirings, near-tie) and the values' largest
    difference beside."""
    rec = record_classes()
    got = dict(hemi['classes'])
    for c in male:
        got.update(male[c]['classes'])
    classes = {}
    for v, r in rec.items():
        g = got.get(v) or {}
        nt_ruled = RECORD_NEAR_TIES.get(v)
        nt_ok = nt_ruled is None or g.get('near_tie') is nt_ruled
        classes[v] = dict(r, score_path=g.get('cls'), reasons=g.get('reasons'), near_tie=g.get('near_tie'),
                          near_tie_class_se=g.get('near_tie_class_se'), near_tie_ruled=nt_ruled,
                          near_tie_passes=bool(nt_ok), closest=g.get('closest'),
                          deciding=[{k: x.get(k) for k in ('name', 'change', 'threshold', 'margin', 'se_wirings',
                                                           'se_class', 'near_tie', 'flipped_class')}
                                    for x in g.get('deciding') or []],
                          passes=bool(g.get('cls') == r['ruled'] == r['classes_json'] and nt_ok))
    vc = value_checks(hemi, male)
    d = vc['diff'].abs() if len(vc) else pd.Series(dtype=float)
    return dict(passes=all(x['passes'] for x in classes.values()), classes=classes,
                values=dict(n=int(len(vc)), n_compared=int(d.notna().sum()),
                            max_abs_diff=float(d.max()) if d.notna().any() else None,
                            within_tol=bool((d.dropna() <= VALUE_TOL).all()) if d.notna().any() else None,
                            tol=VALUE_TOL), value_rows=vc)


def reference_scores() -> Tuple[dict, Tuple[str, ...], dict, dict, Dict[str, dict]]:
    """The references read and classed through this path with no E167 arm (`score_hemibrain` and `score_male` with no
    arms; no simulation): (the committed lock, the stages read, the hemibrain family's spreads, the hemibrain's and the
    male calyces' scores)."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E144_score as S
    lock = M.require_lock()
    with E139.e136() as F:
        F.require_gate()
        stages = stages_read(F)
    sp = S.hemibrain_spreads()
    rows = lock_reads(lock)
    hemi = score_hemibrain(stages, sp['spreads'], sp['spreads_all_views'], rows, arms=[])
    male = score_male(stages, sp['spreads'], sp['spreads_all_views'], rows, arms=[])
    return lock, stages, sp, hemi, male


def part_score_identity() -> dict:
    """The score identity alone (no E167 read is scored; no simulation): the references read through this path
    (`score_hemibrain` and `score_male` with no arms), their classes against the classes of record and their values
    against their tables; score_identity.json and score_identity_values.csv. Needs the committed lock."""
    t0 = time.time()
    lock, stages, sp, hemi, male = reference_scores()
    ident = score_identity_of(hemi, male)
    vc = ident.pop('value_rows')
    vc.to_csv(results_dir() / 'score_identity_values.csv', index=False)
    out = dict(ident, stages=list(stages), lock_sha256=lock['sha256'], spreads_source=sp['source'],
               seconds=round(time.time() - t0, 1), host=M._host(), time=M._now(), commits=M.commits(), script=SCRIPT,
               rule=("the saved reads of the counted matrix (E139's B at x1, E141's D1.8 and D5.8), E141's saved "
                     "shuffle and each male calyx's own matrix (E144's D1.8 and D5.8) through E167's score path "
                     "return their classes of record (the edits' point 8), and the references that hold do so as a "
                     "near-tie (the second rulings' point 1)"))
    M._write_json(results_dir() / 'score_identity.json', out)
    return out


# ---------------------------------------------------------------------------
# the rulings' reading of the classes

def hemibrain_reading(hemi: Mapping, spreads: Mapping[str, float], stages: Sequence[str]) -> dict:
    """Step 1 by the rulings: each form's class at each dose from its draws (`form_class`), the difference between
    the draws, each draw against the counted matrix at the same dose and the forms against each other (`versus`,
    `told_apart`; 'not told apart' where the classes differ), and the pattern table at x1.8 and x5.83 (`pattern_row`)."""
    from experiments import E136_stage_population_fit as F
    cl, vals, T = hemi['classes'], hemi['vals'], hemi['wirings']
    beside = list(TOLD_PANELS) + [f'stage/{s}' for s in stages] + ['mixtures/kmix/on']
    forms, vs_counted, vs_forms, draws_diff = {}, {}, {}, {}
    counted = {d: dict(name=c, cls=(cl.get(c) or {}).get('cls'), near_tie=(cl.get(c) or {}).get('near_tie'),
                       closest=(cl.get(c) or {}).get('closest')) for d, c in COUNTED.items()}
    for d in M.DOSES:
        seeds = (0, 1) if d != 'D1' else (0,)
        for f in ('DA', 'ZP'):
            names = [f'{f}{s}-{d}' for s in seeds]
            fc = form_class([cl.get(n) for n in names])
            vc = [versus(vals, n, COUNTED[d], T, spreads, beside) for n in names]
            ta = told_apart(vc)
            fc['counted_cls'] = counted[d]['cls']
            fc['not_told_apart_from_counted'] = (None if ta['told_apart'] is None or fc['cls'] is None
                                                 or counted[d]['cls'] is None else
                                                 bool(fc['cls'] != counted[d]['cls'] and not ta['told_apart']))
            forms[f'{f}-{d}'] = fc
            vs_counted[f'{f}-{d}'] = dict(draws=dict(zip(names, vc)), **ta,
                                          against={n: against(F, n, COUNTED[d], T, vals, spreads) for n in names})
            if len(names) == 2:
                draws_diff[f'{f}-{d}'] = draws_difference(vals, names[0], names[1], T, spreads, stages)
        pairs = [versus(vals, f'ZP{s}-{d}', f'DA{s}-{d}', T, spreads, beside) for s in seeds]
        vs_forms[d] = dict(draws={f'ZP{s}-{d} vs DA{s}-{d}': v for s, v in zip(seeds, pairs)}, **told_apart(pairs))
    patterns = {}
    for d in (DESCRIBES, DECIDES):
        da, zp = forms[f'DA-{d}'], forms[f'ZP-{d}']
        i, letter = pattern_row(da, zp, vs_forms[d], vs_counted[f'DA-{d}'], vs_counted[f'ZP-{d}'])
        firm = pattern_firmness(i, da, zp, counted[d])
        complete = all(x['state'] != 'reads missing' for x in (da, zp)) and all(
            x['complete'] for x in (vs_forms[d], vs_counted[f'DA-{d}'], vs_counted[f'ZP-{d}']))
        patterns[d] = dict(DA=da['state'], ZP=zp['state'], zp_told_apart_from_da=vs_forms[d]['told_apart'],
                           da_told_apart_from_counted=vs_counted[f'DA-{d}']['told_apart'],
                           zp_told_apart_from_counted=vs_counted[f'ZP-{d}']['told_apart'],
                           counted=counted[d], row=i + 1, letter=letter if complete else None,
                           letter_if_complete=letter, complete=complete, says=PATTERNS[i][3],
                           as_near_tie=firm['as_near_tie'], as_near_tie_why=firm['why'], firmness_text=firm['text'],
                           role='decides (a) and (b)' if d == DECIDES else 'a description (x1.8 decides nothing)')
    return dict(forms=forms, versus_counted=vs_counted, versus_forms=vs_forms, draws_difference=draws_diff,
                counted=counted, patterns=patterns)


def carries(male: Mapping[str, dict], spreads: Mapping[str, float], stages: Sequence[str]) -> dict:
    """Step 2 by ruling 8 (APPLIED['point_8_carries']): per calyx, feature and dose the feature's class against the
    calyx's family (`form_class`, one draw), the own matrix's class at the dose through the same path, the feature
    against the own matrix (`versus`, `told_apart` on its one draw), and 'carries' (the feature holds beyond a near-tie
    where the own matrix does not hold; 'difference only' where the own matrix holds; a hold as a near-tie does not
    carry), with 'beside' what (c) says beside a carry (the own matrix's class a near-tie, the feature not told apart
    from the own matrix)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E144_a1_malecns_calyces as E144
    out = {}
    # the panels compared with the own matrix; not `beside` below, which is each arm's own list of what (c) says (until
    # 2026-12-09 one name served both, so every arm after the first was compared on no panel)
    compared = list(TOLD_PANELS) + [f'stage/{s}' for s in stages] + ['mixtures/kmix/on']
    for c, g in male.items():
        for f in ('KD', 'KS'):
            for d in MALE_DOSES:
                arm = f'{c}-{f}-{d}'
                own = E144.variant(c, d)
                fc = form_class([g['classes'].get(arm)])
                oc = (g['classes'].get(own) or {})
                v = versus(g['vals'], arm, own, g['wirings'], spreads, compared)
                ta = told_apart([v])
                if fc['state'] == 'reads missing' or oc.get('cls') in (None, 'reads missing'):
                    cr, why = None, 'reads missing'
                elif oc.get('cls') == 'holds':
                    cr, why = False, "difference only: the calyx's own matrix holds at this dose"
                else:
                    cr = fc['state'] == HOLDS_BEYOND
                    why = ('holds beyond a near-tie where the own matrix does not' if cr else
                           'holds as a near-tie: does not carry' if fc['state'] == HOLDS_NEAR else
                           f"the feature's state is {fc['state']!r}" + (f" ({fc.get('why')})" if fc.get('why') else ''))
                beside = []
                if cr and oc.get('near_tie'):
                    beside.append(f"the own matrix's class ({oc.get('cls')}) is itself a near-tie")
                if cr and ta['told_apart'] is False:
                    beside.append('the feature is not told apart from the own matrix')
                out[arm] = dict(calyx=c, feature=f, dose=d, form=fc, own=dict(name=own, cls=oc.get('cls'),
                                                                               near_tie=oc.get('near_tie')),
                                versus_own=dict(by_panel=v, **ta),
                                against_own=against(F, arm, own, g['wirings'], g['vals'], spreads), carries=cr,
                                why=why, beside=beside,
                                read='difference only' if oc.get('cls') == 'holds' else 'carries a hold')
    return out


def outcomes(reading: Mapping, carry: Mapping, hemi: Mapping, male: Mapping) -> dict:
    """The outcomes (APPLIED['outcomes']): step 1's letter from the pattern at x5.83 ('a', 'b' or 'neither'; None while
    its reads are not in), whether it is given as a near-tie and the second rulings' text; (c) from the carries, with
    what is said beside each; (d) of record ('d', the same as 'd_with_references'): no hold beyond a near-tie in either
    step, E167's arms and the references the steps read them against counted, with the value over the arms alone
    beside ('d_arms_only'); the texts of the lock's OUTCOMES, the KD note's text where (c) comes out through KD, the
    second rulings' text where (d) applies beside a letter, and ruling 9's follow-up where its rows apply."""
    p = reading['patterns'][DECIDES]
    step1 = None if p['letter'] is None else ('neither' if p['letter'] == 'neither, or (d)' else p['letter'])
    holds = [k for k, x in reading['forms'].items() if x['state'] == HOLDS_BEYOND]
    holds += [k for k, x in carry.items() if x['form']['state'] == HOLDS_BEYOND]
    near = [k for k, x in reading['forms'].items() if x['state'] == HOLDS_NEAR]
    near += [k for k, x in carry.items() if x['form']['state'] == HOLDS_NEAR]
    missing = [k for k, x in reading['forms'].items() if x['state'] == 'reads missing']
    missing += [k for k, x in carry.items() if x['form']['state'] == 'reads missing']
    d_arms = False if holds else (None if missing else True)
    refs = {**{f'H/{c}': x for c, x in ((v['name'], v) for v in reading['counted'].values())},
            **{f"{x['calyx']}/{x['own']['name']}": x['own'] for x in carry.values()}}
    ref_holds = sorted(k for k, x in refs.items() if x.get('cls') == 'holds' and x.get('near_tie') is False)
    ref_near = sorted(k for k, x in refs.items() if x.get('cls') == 'holds' and x.get('near_tie'))
    d = False if holds or ref_holds else d_arms
    cs = [k for k, x in carry.items() if x['carries']]
    c_missing = [k for k, x in carry.items() if x['carries'] is None]
    c = True if cs else (None if c_missing else False)
    rec = dict(step1=step1, step1_as_near_tie=bool(p.get('as_near_tie')) if step1 in ('a', 'b') else None,
               step1_text=p.get('firmness_text') if step1 in ('a', 'b') else None,
               c=c, d=d, d_of_record='d_with_references', d_with_references=d, d_arms_only=d_arms,
               holds_beyond_near_tie=holds, holds_as_near_tie=near, carries=cs,
               c_beside={k: carry[k].get('beside') or [] for k in cs}, missing_forms=missing,
               references_holding_beyond_near_tie=ref_holds, references_holding_as_near_tie=ref_near,
               texts={k: v for k, v in M.OUTCOMES.items()}, pattern=p)
    through = sorted({carry[k]['feature'] for k in cs})
    rec['c_through'] = through
    if 'KD' in through:
        rec['kd_text'] = list(KD_TEXT)
        rec['kd_right_alone'] = bool({carry[k]['calyx'] for k in cs if carry[k]['feature'] == 'KD'} == {'R'})
    if step1 in ('a', 'b') and d:
        rec['d_beside_letter'] = D_BESIDE_LETTER
    if holds:
        rec['not_thereby_better'] = NOT_THEREBY_BETTER
    follow = None
    if step1 == 'a' and p['row'] == 2:
        follow = ("both forms hold: ruling 9's follow-up applies (hal raises the amount-kept shuffle, E123's form, with "
                  'Tom)')
    elif step1 == 'a' and p['row'] == 3:
        follow = ("DA holds and ZP gives no reading: ruling 9's follow-up is raised with Tom here too (the amount-kept "
                  "shuffle, E123's form), with it said that ZP, the form nearest that shuffle, gave no reading")
    if follow:
        rec['ruling_9_follow_up'] = follow + ('; (d) applies, and is said beside it' if d else '')
    return rec


def realism_rows(hemi: Mapping, male: Mapping) -> pd.DataFrame:
    """Per E167 arm and reference, the APL16 reads' realism and APL-effect statistics averaged over the wirings read,
    with the flagged wirings."""
    return realism_table(pd.DataFrame(hemi['rows']['apl16'] + [r for g in male.values() for r in g['rows']['apl16']]))


def realism_table(df: pd.DataFrame) -> pd.DataFrame:
    """score_apl16.csv's rows averaged per calyx and name (`realism_rows`), with the flagged wirings."""
    if not len(df):
        return df
    cols = [c for c in ('rate_on', 'rate_off', 'rate_ratio', 'rate_rho_on', 'rate_rho_off', 'opk_on_tv', 'opk_off_tv',
                        'max_count_on', 'max_count_off', 'raw_loss', 'raw_mean', 'raw_pattern', 'raw_rho', 'cal_loss',
                        'cal_mean', 'cal_pattern', 'cal_rho', 'price_mean_effect', 'price_z8_loss', 'price_z8_pattern',
                        'price_z8_amplitude', 'price_z8_shape', 'price_z8_sd_ratio', 'price_z8_rho', 'price_z8_pearson')
            if c in df.columns]
    rows = []
    for (c, v), x in df.groupby(['calyx', 'variant'], sort=False):
        rows.append(dict(calyx=c, variant=v, n_wirings=len(x), **x[cols].mean().to_dict(),
                         flagged='; '.join(f'{w}: {f}' for w, f in zip(x.wiring, x.realism_flag)
                                           if isinstance(f, str) and f)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the score

def part_score(arms: Optional[Sequence[str]] = None) -> dict:
    """The score (no simulation): refused without the committed lock and rulings' record; the references and every
    E167 arm read (`score_hemibrain`, `score_male`), the score identity checked (RuntimeError, nothing written, if a
    reference's class is not its record's), the rulings' reading (`hemibrain_reading`, `carries`, `outcomes`) and the
    tables: score.json, tables.md, score_megamat.csv, score_panels.csv, score_panels_all_views.csv, score_apl16.csv,
    score_realism.csv, score_identity_values.csv, provenance_score.json. Runs on partial reads."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E144_score as S
    t0 = time.time()
    lock = M.require_lock()
    rul = require_rulings(lock=lock)
    with E139.e136() as F:
        gate = F.require_gate()
        stages = stages_read(F)
    sp = S.hemibrain_spreads()
    spreads, g_spreads = sp['spreads'], sp['spreads_all_views']
    rows = lock_reads(lock)
    harms = None if arms is None else [a for a in arms if M.ARMS[a].calyx == HEMI]
    marms = None if arms is None else [a for a in arms if M.ARMS[a].calyx != HEMI]
    hemi = score_hemibrain(stages, spreads, g_spreads, rows, harms)
    male = score_male(stages, spreads, g_spreads, rows, marms)
    ident = score_identity_of(hemi, male)
    vc = ident.pop('value_rows')
    vc.to_csv(results_dir() / 'score_identity_values.csv', index=False)
    if not ident['passes']:
        M._write_json(results_dir() / 'score_identity.json', dict(ident, time=M._now(), host=M._host()))
        fails = [(v, x['score_path'], x['ruled'], x['near_tie'], x['near_tie_ruled'])
                 for v, x in ident['classes'].items() if not x['passes']]
        raise RuntimeError(f'the score identity fails (name, class, class of record, near-tie, near-tie of record): '
                           f'{fails}')
    reading = hemibrain_reading(hemi, spreads, stages)
    carry = carries(male, spreads, stages)
    oc = outcomes(reading, carry, hemi, male)
    real = realism_rows(hemi, male)
    classes = dict(hemi['classes'])
    for c in male:
        classes.update(male[c]['classes'])
    status = dict(hemi['status'])
    for c in male:
        status.update(male[c]['status'])
    n_done = sum(s['n_done'] for s in status.values())
    n_planned = sum(s['n_planned'] for s in status.values())
    out = dict(
        experiment=EXPERIMENT, script=SCRIPT, stages=list(stages), measure=E139.MEASURE,
        lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], edits_sha256=rul['rulings']['sha256'],
        spreads=spreads, spreads_all_views=g_spreads, spreads_source=sp['source'],
        reference=dict(H="the unrefitted family on T (P3, P4, M2, M3), against the held-out half",
                       male="each calyx's family (E130's fit) on its real wiring and P1 to P3"),
        points=dict(done=n_done, planned=n_planned, complete=n_done == n_planned,
                    arms={a: dict(done=s['n_done'], planned=s['n_planned']) for a, s in status.items()}),
        identity=ident, classes=classes, reading=reading, male=carry, outcomes=oc,
        prediction=dict(committed=lock.get('prediction'), added=ADDED_PREDICTION, added_second=ADDED_PREDICTION_SECOND,
                        reading=APPLIED['second_prediction']),
        realism_flags={f"{r['calyx']}/{r['variant']}": r['flagged'] for r in real.to_dict('records') if r['flagged']}
        if len(real) else {},
        host=M._host(), time=M._now(), seconds=round(time.time() - t0, 1))
    M._write_json(results_dir() / 'score.json', out)
    cat = lambda xs: pd.DataFrame(xs)
    cat(hemi['rows']['megamat'] + [r for g in male.values() for r in g['rows']['megamat']]).to_csv(
        results_dir() / 'score_megamat.csv', index=False)
    cat(hemi['rows']['panels'] + [r for g in male.values() for r in g['rows']['panels']]).to_csv(
        results_dir() / 'score_panels.csv', index=False)
    cat(hemi['rows']['panels_all_views'] + [r for g in male.values() for r in g['rows']['panels_all_views']]).to_csv(
        results_dir() / 'score_panels_all_views.csv', index=False)
    cat(hemi['rows']['apl16'] + [r for g in male.values() for r in g['rows']['apl16']]).to_csv(
        results_dir() / 'score_apl16.csv', index=False)
    real.to_csv(results_dir() / 'score_realism.csv', index=False)
    write_tables(out)
    M._write_json(results_dir() / 'provenance_score.json', dict(
        part='score', script=SCRIPT, lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
        gate_measure=(gate.get('gate') or {}).get('measure'), seconds=round(time.time() - t0, 1), host=M._host(),
        time=M._now(), points=out['points'], **H.code_commits()))
    return dict(points=out['points'], outcomes={k: oc[k] for k in ('step1', 'c', 'd')}, identity=ident['passes'])


# ---------------------------------------------------------------------------
# tables.md

def _cls_cell(rec: Optional[Mapping]) -> str:
    if not rec:
        return ''
    c = rec.get('cls') or ''
    if c == 'reads missing' and rec.get('n_planned'):
        return f"reads missing ({rec.get('n_done')} of {rec.get('n_planned')})"
    nt = rec.get('near_tie')
    return c + (' (near-tie)' if nt else '')


def partial_rows(out: Mapping) -> List[str]:
    """tables.md's lines for the E167 arms whose reads are not all in: per arm and wiring read, the megamat stage error
    against the held-out half, its change from the calyx's family and from the counted (own) matrix at the same dose on
    the same wiring, and each held-out panel's change from the family (score_megamat.csv, score_panels.csv); the
    missing reads' count. Empty where every arm is complete."""
    st = out['points']['arms']
    part = [a for a, x in st.items() if x['done'] < x['planned'] and x['done'] > 0]
    if not part:
        return []
    mp, pp = results_dir() / 'score_megamat.csv', results_dir() / 'score_panels.csv'
    m = pd.read_csv(mp) if mp.exists() else pd.DataFrame(columns=['variant'])
    m = m[m.half.eq('held')] if 'half' in m.columns else m
    pn = pd.read_csv(pp) if pp.exists() and pp.stat().st_size > 1 else pd.DataFrame(columns=['variant'])

    def mval(v, w):
        x = m[(m.variant == v) & (m.wiring.astype(str) == w)]
        return float(x.iloc[-1]['stage']) if len(x) else np.nan

    def pval(v, key, w):
        if not len(pn):
            return np.nan
        inp, pan, cond = key.split('/')
        x = pn[(pn.variant == v) & (pn.input == inp) & (pn.panel == pan) & (pn.condition == cond)
               & (pn.wiring.astype(str) == w)]
        return float(x.iloc[-1]['error']) if len(x) else np.nan
    L = ['', '## Reads in so far (arms not complete; no class until every read is in)', '',
         'Per wiring read: the megamat stage error against the held-out half and its change from the family and from '
         'the counted (or own) matrix at the same dose on the same wiring; each held-out panel\'s change from the '
         'family. A description, not a class.', '',
         '| arm | wiring | megamat | minus the family | minus the counted | validation2 | control mixtures | APL16 on | '
         'APL16 off | reads |', '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for a in part:
        arm = M.ARMS[a]
        fam = 'family' if arm.calyx == HEMI else f'{arm.calyx}_family'
        ref = COUNTED[arm.dose] if arm.calyx == HEMI else f'{arm.calyx}_{arm.dose}'
        for w in M.wirings_of(a):
            x = mval(a, w)
            ps = [pval(a, k, w) - pval(fam, k, w) for k in TOLD_PANELS[1:]]
            if not np.isfinite(x) and not any(np.isfinite(ps)):
                continue
            L.append(f"| {a} | {w} | {_f(x)} | {_f(x - mval(fam, w), '+.3f')} | {_f(x - mval(ref, w), '+.3f')} | "
                     + ' | '.join(_f(v, '+.3f') for v in ps) + f" | {st[a]['done']} of {st[a]['planned']} |")
    return L


def write_tables(out: Mapping) -> Path:
    """tables.md from a score's record (score.json's contents), with E143's shares where `--part resampled` wrote
    them (e143_class_shares.csv)."""
    L: List[str] = ['# E167 score: the inhibition among KCs by calyx neighbourhood', '']
    pts = out['points']
    L += [f"Scored {out['time']} on {out['host']}; lock sha256 {out['lock_sha256'][:12]}..., rulings' record sha256 "
          f"{out['rulings_sha256'][:12]}...; points read {pts['done']} of {pts['planned']}"
          + ('' if pts['complete'] else ' (partial: classes wait on every planned read of an arm)') + '.', '',
          'Strength by odor in one-fly units, lower is better; each form against its calyx\'s family on its four '
          'wirings, against the held-out half of the megamat flies; "change" is the mean over the wirings of the '
          'form minus the family on the same wiring.', '']
    shares = {}
    sp = results_dir() / 'e143_class_shares.csv'
    if sp.exists():
        s = pd.read_csv(sp)
        shares = {str(r.setting): float(r.share_scored) for r in s.itertuples()}
    ident = out['identity']
    L += ['## The score identity (the references through this path)', '',
          '| reference | class of record | class through this path | near-tie of record | near-tie through this '
          'path | closest deciding margin / SE | passes |', '|---|---|---|---|---|---|---|']
    for v, x in ident['classes'].items():
        cz = x.get('closest') or {}
        nr = x.get('near_tie_ruled')
        L.append(f"| {v} | {x['ruled']} | {x['score_path']} | {'' if nr is None else nr} | {x.get('near_tie')} | "
                 f"{cz.get('name', '')} {_f(cz.get('margin'))} / {_f(cz.get('se_wirings'))} | "
                 f"{'yes' if x['passes'] else 'NO'} |")
    vv = ident['values']
    L += ['', f"Per-wiring values against the tables of record: {vv['n_compared']} compared, largest difference "
              f"{_f(vv['max_abs_diff'], '.2e')}.", '']
    cl = out['classes']
    L += ['## Step 1: each draw against the family (the hemibrain, T)', '',
          '| arm | class | megamat change | validation2 | control mixtures | APL16 on | APL16 off | closest deciding '
          'margin / SE | E143 share |', '|---|---|---:|---:|---:|---:|---:|---|---:|']
    hemi_names = [*COUNTED.values(), SHUFFLE] + [a for a in M.ARMS if M.ARMS[a].calyx == HEMI]
    for v in hemi_names:
        r = cl.get(v) or {}
        pn = r.get('panels') or {}
        cells = [_f((r.get('megamat') or {}).get('change'))] + [_f((pn.get(k) or {}).get('change'))
                                                                for k in TOLD_PANELS[1:]]
        cz = r.get('closest') or {}
        asc = f" (as scored: {r.get('as_scored')})" if r.get('cls') == 'no class' and r.get('as_scored') else ''
        L.append(f"| {v} | {_cls_cell(r)}{asc} | " + ' | '.join(cells)
                 + f" | {cz.get('name', '')} {_f(cz.get('margin'))} / {_f(cz.get('se_wirings'))} | "
                 + f"{_f(shares.get(v))} |")
    L += partial_rows(out)
    rd = out['reading']
    L += ['', '## Step 1: each form at each dose (two draws; x1 one draw)', '',
          '| form, dose | class | state | draws | the counted matrix | told apart from it (panels) | not told apart |',
          '|---|---|---|---|---|---|---|']
    for k, x in rd['forms'].items():
        vc = rd['versus_counted'][k]
        L.append(f"| {k} | {x.get('cls') or ''} | {x['state']}{' (' + x['why'] + ')' if x.get('why') else ''} | "
                 f"{', '.join(str(c) for c in x.get('draws') or [])} | {x.get('counted_cls') or ''} | "
                 f"{vc['told_apart']} ({', '.join(vc['panels'])}) | {x.get('not_told_apart_from_counted')} |")
    L += ['', '### Each form against the counted matrix at the same dose, and draw against draw', '',
          '| form, dose | panel | draw 0 minus counted | draw 1 minus counted | draw 1 minus draw 0 | spread |',
          '|---|---|---:|---:|---:|---:|']
    for k, vc in rd['versus_counted'].items():
        ds = list(vc['draws'].values())
        dd = rd['draws_difference'].get(k, {})
        for p in TOLD_PANELS:
            a = ds[0].get(p) or {}
            b = ds[1].get(p) or {} if len(ds) > 1 else {}
            L.append(f"| {k} | {p} | {_f(a.get('diff'))} | {_f(b.get('diff'))} | {_f((dd.get(p) or {}).get('diff'))} "
                     f"| {_f(a.get('spread'))} |")
    L += ['', '### ZP against DA (draw with draw)', '', '| dose | told apart | panels |', '|---|---|---|']
    for d, x in rd['versus_forms'].items():
        L.append(f"| {d} | {x['told_apart']} | {', '.join(x['panels'])} |")
    L += ['', '## Step 1: the pattern table (the edits\' point 1)', '',
          '| dose | role | DA | ZP | ZP told apart from DA | DA / ZP told apart from the counted | the counted matrix '
          '| row | letter | as a near-tie |', '|---|---|---|---|---|---|---|---:|---|---|']
    for d, p in rd['patterns'].items():
        letter = p['letter'] or 'not yet (reads missing): ' + str(p['letter_if_complete'])
        L.append(f"| {d} | {p['role']} | {p['DA']} | {p['ZP']} | {p['zp_told_apart_from_da']} | "
                 f"{p['da_told_apart_from_counted']} / {p['zp_told_apart_from_counted']} | "
                 f"{_cls_cell(p['counted'])} | {p['row']} | {letter} | "
                 f"{'yes (' + '; '.join(p['as_near_tie_why']) + ')' if p.get('as_near_tie') else 'no'} |")
    L += ['']
    for d, p in rd['patterns'].items():
        L.append(f"- {d}: row {p['row']}: {p['says']}" + (f" {p['firmness_text']}" if p.get('firmness_text') else ''))
    L += ['', '## Step 2: the male calyces (ruling 8)', '',
          '| arm | class against the family | state | own matrix | read | told apart from the own matrix | carries |',
          '|---|---|---|---|---|---|---|']
    for k, x in out['male'].items():
        r = cl.get(k) or {}
        asc = f" (as scored: {r.get('as_scored')})" if r.get('cls') == 'no class' else ''
        car = str(x['carries']) + (f" ({'; '.join(x['beside'])})" if x.get('beside') else '')
        L.append(f"| {k} | {_cls_cell(r)}{asc} | {x['form']['state']} | {_cls_cell(x['own'])} | {x['read']} | "
                 f"{x['versus_own']['told_apart']} ({', '.join(x['versus_own']['panels'])}) | {car} |")
    oc = out['outcomes']
    ny = 'not yet (reads missing)'
    L += ['', '## Outcomes', '',
          f"- Step 1 (x5.83): {oc['step1'] if oc['step1'] is not None else ny}"
          + (' (as a near-tie)' if oc.get('step1_as_near_tie') else '') + '.'
          + (f" {oc['step1_text']}" if oc.get('step1_text') else ''),
          f"- (c): {oc['c'] if oc['c'] is not None else ny}"
          + (f" (through {', '.join(oc['c_through'])}: {', '.join(oc['carries'])})" if oc.get('carries') else '') + '.'
          + ''.join(f" {k}: {'; '.join(b)}." for k, b in (oc.get('c_beside') or {}).items() if b),
          f"- (d) of record (the references counted, the second rulings' point 2): "
          f"{oc['d'] if oc['d'] is not None else ny}; references holding beyond a near-tie: "
          f"{', '.join(oc['references_holding_beyond_near_tie']) or 'none'}; holding as a near-tie: "
          f"{', '.join(oc['references_holding_as_near_tie']) or 'none'}.",
          f"- (d) over E167's arms alone (beside): {oc['d_arms_only'] if oc['d_arms_only'] is not None else ny}"
          + (f" (holds beyond a near-tie: {', '.join(oc['holds_beyond_near_tie'])})"
             if oc['holds_beyond_near_tie'] else '')
          + (f"; holding as a near-tie: {', '.join(oc['holds_as_near_tie'])}" if oc.get('holds_as_near_tie') else '')
          + '.']
    for k in ('d_beside_letter', 'not_thereby_better', 'ruling_9_follow_up'):
        if oc.get(k):
            L.append(f'- {oc[k]}')
    if oc.get('kd_text'):
        L += ['', 'What (c) means through KD (the edits\' point 2):', ''] + [f'- {t}' for t in oc['kd_text']]
    L += ['', '## Realism and the APL effect (APL16 reads; reported, not optimized)', '']
    flags = out.get('realism_flags') or {}
    L += ['Flagged: ' + ('; '.join(f'{k}: {v}' for k, v in flags.items()) if flags else 'none') + '.', '']
    rp = results_dir() / 'score_realism.csv'
    if rp.exists():
        r = pd.read_csv(rp)
        if len(r):
            L += ['Means over the wirings read. The APL-effect statistics are under the calibrated readout against the '
                  "flies' per-pair APL effect (E139's price statistics, target z8).", '',
                  '| calyx | variant | wirings | response rate, APL on | APL off | ratio | response rate ρ, APL on | '
                  'odors per KC (TV), APL on / off | APL-effect loss | mean APL effect | pattern part | amplitude / '
                  'shape |', '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
            for x in r.itertuples():
                g = lambda c: getattr(x, c, np.nan)
                L.append(f"| {x.calyx} | {x.variant} | {x.n_wirings} | {_f(g('rate_on'), '.4f')} | "
                         f"{_f(g('rate_off'), '.4f')} | {_f(g('rate_ratio'), '.2f')} | {_f(g('rate_rho_on'), '.2f')} | "
                         f"{_f(g('opk_on_tv'), '.3f')} / {_f(g('opk_off_tv'), '.3f')} | {_f(g('price_z8_loss'))} | "
                         f"{_f(g('price_mean_effect'), '+.3f')} | {_f(g('price_z8_pattern'))} | "
                         f"{_f(g('price_z8_amplitude'))} / {_f(g('price_z8_shape'))} |")
    path = results_dir() / 'tables.md'
    path.write_text('\n'.join(L) + '\n')
    return path


# ---------------------------------------------------------------------------
# step 0's side table (the edits' "Not asked"; no simulation)

def kc_row(X: pd.DataFrame, types: pd.Series, kc) -> dict:
    """One KC of a KC x KC matrix (post x pre: a row is a KC's inputs): its KC-KC partners in (inputs) and out
    (outputs), its summed input, that over the mean KC's and its share of the calyx's total."""
    A = X.to_numpy(dtype=float)
    i = list(X.index).index(kc)
    off = np.arange(len(A)) != i
    rs = A.sum(axis=1)
    return dict(kc_id=int(kc), kc_type=str(types.get(kc)), inputs=int(((A[i] > 0) & off).sum()),
                outputs=int(((A[:, i] > 0) & off).sum()), summed_input=float(rs[i]),
                times_mean=float(rs[i] / rs.mean()), share_of_total=float(rs[i] / rs.sum()))


def _partners(X: pd.DataFrame) -> np.ndarray:
    A = X.to_numpy(dtype=float) > 0
    np.fill_diagonal(A, False)
    return A.sum(axis=1)


def _cv(r: np.ndarray) -> float:
    return float(np.std(r) / np.mean(r))


def built_matrix(key: str, like: pd.DataFrame) -> pd.DataFrame:
    """A saved built matrix (outputs/.../matrices/<key>.parquet, columns saved as strings) indexed as `like` (its
    calyx's counted matrix); RuntimeError if its KCs are not `like`'s."""
    X = pd.read_parquet(M.local_dir('matrices') / f'{key}.parquet')
    if list(map(str, X.index)) != list(map(str, like.index)) or list(map(str, X.columns)) != list(map(str, like.columns)):
        raise RuntimeError(f"{key}.parquet is not indexed as its calyx's counted matrix")
    return pd.DataFrame(X.to_numpy(dtype=float), index=like.index, columns=like.columns)


N_SIDE = 6


def step0_side() -> Tuple[pd.DataFrame, dict]:
    """The edits' "Not asked" side table (no simulation): the right calyx's six KCs with the largest summed input in
    its counted matrix, before and after KD (the saved R-KD.parquet, checked against the lock's sha256), with the KCs
    that lose partners under KD beside; and each calyx's single largest-input KC in its counted matrix. Per calyx and
    matrix (counted, and KD on the male calyces) the six's share of the summed input and the CV of the KCs' summed
    input with and without them."""
    lock = M.require_lock(check_git=False)
    rows, summary, checks = [], {}, {}
    for c in M.CALYCES:
        X, t = M.counted_matrix(c)
        mats = {'counted': X}
        if c != HEMI:
            key = f'{c}-KD'
            KD = built_matrix(key, X)
            want = (lock.get('matrices') or {}).get(key) or {}
            checks[key] = dict(sha256=M.matrix_sha256(KD), lock=want.get('sha256'),
                               counted_sha256=M.matrix_sha256(X), lock_counted=want.get('counted_sha256'))
            checks[key]['matches_lock'] = bool(checks[key]['sha256'] == want.get('sha256')
                                               and checks[key]['counted_sha256'] == want.get('counted_sha256'))
            mats['kd'] = KD
        rs = X.to_numpy(dtype=float).sum(axis=1)
        top = [X.index[i] for i in np.argsort(-rs, kind='stable')[:N_SIDE]]
        for nm, Y in mats.items():
            r = Y.to_numpy(dtype=float).sum(axis=1)
            keep = ~Y.index.isin(top)
            summary[f'{c}/{nm}'] = dict(calyx=c, matrix=nm, n_kcs=int(len(Y)), six_share=float(r[~keep].sum() / r.sum()),
                                        cv=_cv(r), cv_without_six=_cv(r[keep]),
                                        inputs_per_kc=float(_partners(Y).mean()))
        if 'kd' in mats:
            lost = _partners(X) - _partners(mats['kd'])
            lose = list(X.index[lost > 0])
            share = {}
            for nm, Y in mats.items():
                r = Y.to_numpy(dtype=float).sum(axis=1)
                keep = ~Y.index.isin(lose)
                share[nm] = dict(share=float(r[~keep].sum() / r.sum()), cv_without=_cv(r[keep]))
            summary[f'{c}/kd'].update(kcs_losing=[int(k) for k in lose], kcs_losing_are_the_six=bool(set(lose) == set(top)),
                                      partners_lost=int(lost[lost > 0].sum()), losing=share)
        if c == 'R':
            loses = set(summary['R/kd']['kcs_losing'])
            for kc in sorted(loses - {int(k) for k in top}):
                b, a = kc_row(X, t, kc), kc_row(mats['kd'], t, kc)
                rows.append(dict(table='losing, not in the six', calyx=c, rank=int(1 + np.sum(rs > rs[list(X.index).index(kc)])),
                                 kc_id=b['kc_id'], kc_type=b['kc_type'], inputs_counted=b['inputs'],
                                 inputs_kd=a['inputs'], outputs_counted=b['outputs'], outputs_kd=a['outputs'],
                                 times_mean_counted=b['times_mean'], times_mean_kd=a['times_mean'],
                                 share_counted=b['share_of_total'], share_kd=a['share_of_total'], loses_partners_kd=True))
            for rank, kc in enumerate(top, 1):
                b, a = kc_row(X, t, kc), kc_row(mats['kd'], t, kc)
                rows.append(dict(table='six', calyx=c, rank=rank, kc_id=b['kc_id'], kc_type=b['kc_type'],
                                 inputs_counted=b['inputs'], inputs_kd=a['inputs'], outputs_counted=b['outputs'],
                                 outputs_kd=a['outputs'], times_mean_counted=b['times_mean'],
                                 times_mean_kd=a['times_mean'], share_counted=b['share_of_total'],
                                 share_kd=a['share_of_total'], loses_partners_kd=bool(int(kc) in loses)))
        b = kc_row(X, t, top[0])
        rows.append(dict(table='largest', calyx=c, rank=1, kc_id=b['kc_id'], kc_type=b['kc_type'],
                         inputs_counted=b['inputs'], outputs_counted=b['outputs'], times_mean_counted=b['times_mean'],
                         share_counted=b['share_of_total'], inputs_mean_counted=float(_partners(X).mean()),
                         **({} if 'kd' not in mats else
                            {k + '_kd': v for k, v in kc_row(mats['kd'], t, top[0]).items()
                             if k in ('inputs', 'outputs', 'times_mean')})))
    return pd.DataFrame(rows), dict(summary=summary, checks=checks)


def part_step0_side() -> dict:
    """step0_side_kcs.csv, step0_side_kcs.md and step0_side.json in the results folder (new files; no existing step-0
    file changes)."""
    df, rec = step0_side()
    M._write_csv(df, 'step0_side_kcs.csv')
    L = ["# E167 step 0, side table: the KCs of the largest summed KC-KC input (the rulings' edits, \"Not asked\")", '',
         "From the counted matrices and the saved R-KD.parquet (no simulation). Summed input is a KC's row sum (its "
         "KC-KC input), in multiples of the calyx's mean KC; inputs and outputs count KC-KC partners. The rows below "
         "the six (rank by summed input) are KCs that lose partners under KD without being among the six.", '',
         "## The right calyx's six largest summed inputs, counted and after KD", '',
         '| rank | KC | type | inputs, counted / KD | outputs, counted / KD | x mean, counted / KD | share of the total, '
         'counted / KD | loses partners under KD |', '|---:|---|---|---:|---:|---:|---:|---|']
    for r in pd.concat([df[df.table.eq('six')], df[df.table.eq('losing, not in the six')]]).itertuples():
        L.append(f'| {r.rank} | {r.kc_id} | {r.kc_type} | {int(r.inputs_counted)} / {int(r.inputs_kd)} | '
                 f'{int(r.outputs_counted)} / {int(r.outputs_kd)} | {r.times_mean_counted:.2f} / {r.times_mean_kd:.2f} | '
                 f'{100 * r.share_counted:.2f} % / {100 * r.share_kd:.2f} % | {"yes" if r.loses_partners_kd else "no"} |')
    L += ['', '## The six beside each calyx', '',
          '| calyx | matrix | KCs | inputs per KC | the six\'s share of the summed input | CV of the summed input | '
          'CV without the six |', '|---|---|---:|---:|---:|---:|---:|']
    for x in rec['summary'].values():
        L.append(f"| {x['calyx']} | {x['matrix']} | {x['n_kcs']} | {x['inputs_per_kc']:.2f} | "
                 f"{100 * x['six_share']:.2f} % | {x['cv']:.3f} | {x['cv_without_six']:.3f} |")
    for k in ('L/kd', 'R/kd'):
        x = rec['summary'][k]
        L.append('')
        L.append(f"- {k.split('/')[0]}: under KD {len(x['kcs_losing'])} KCs lose partners ({x['partners_lost']} in "
                 f"all): {', '.join(map(str, x['kcs_losing']))}; they are the six largest: "
                 f"{'yes' if x['kcs_losing_are_the_six'] else 'no'}. They hold {100 * x['losing']['counted']['share']:.2f} % "
                 f"of the summed input counted and {100 * x['losing']['kd']['share']:.2f} % after KD; the CV without them "
                 f"{x['losing']['counted']['cv_without']:.3f} counted and {x['losing']['kd']['cv_without']:.3f} after KD.")
    for k, x in rec['checks'].items():
        L.append(f"- {k}.parquet: its sha256 and its calyx's counted matrix's are the lock's: "
                 f"{'yes' if x['matches_lock'] else 'NO'}.")
    L += ['', "## Each calyx's largest summed input (counted)", '',
          '| calyx | KC | type | inputs | outputs | x mean | mean inputs per KC | after KD: inputs / outputs / x mean |',
          '|---|---|---|---:|---:|---:|---:|---|']
    for r in df[df.table.eq('largest')].itertuples():
        kd = (f'{int(r.inputs_kd)} / {int(r.outputs_kd)} / {r.times_mean_kd:.2f}'
              if 'inputs_kd' in df.columns and pd.notna(getattr(r, 'times_mean_kd', np.nan)) else '')
        L.append(f'| {r.calyx} | {r.kc_id} | {r.kc_type} | {int(r.inputs_counted)} | {int(r.outputs_counted)} | '
                 f'{r.times_mean_counted:.2f} | {r.inputs_mean_counted:.2f} | {kd} |')
    (results_dir() / 'step0_side_kcs.md').write_text('\n'.join(L) + '\n')
    M._write_json(results_dir() / 'step0_side.json', dict(rec, time=M._now(), host=M._host(), commits=M.commits(),
                                                          script=SCRIPT, tables=['step0_side_kcs.csv',
                                                                                 'step0_side_kcs.md']))
    print('\n'.join(L), flush=True)
    return rec


# ---------------------------------------------------------------------------
# the co-input preference on the hemibrain's read wirings (a note's table; no simulation)

COINPUT_WIRINGS: Tuple[str, ...] = ('real', *M.HEMI_WIRINGS)
COINPUT_MATRICES: Tuple[str, ...] = ('H', 'H-SH', 'H-DA0', 'H-DA1', 'H-ZP0', 'H-ZP1')


def hemibrain_wiring(label: str) -> pd.DataFrame:
    """The hemibrain family's claw x bouton wiring of a wiring label without a simulation: 'real' the 'first' claws
    (`M.model_kcs`), Pn the claw permutation within KC type at its seed (E70's `shuffled_wiring`, the shuffle that
    E10's `bouton_base` applies, on the same base, checked equal to the family's), Mn E59's matched curveball matrix
    (E83's `wiring_kws`)."""
    from experiments import E70_high_firing_kcs as E70
    from experiments import E83_cross_wiring_fit as E83
    W = M.model_kcs(HEMI)[1]
    if label == 'real':
        return W
    kw = E83.wiring_kws(label)
    if 'wiring_matrix' in kw:
        X = kw['wiring_matrix']
    else:
        B = E70.real_wiring()
        if not (B.index.equals(W.index) and B.columns.equals(W.columns) and np.array_equal(B.to_numpy(), W.to_numpy())):
            raise RuntimeError("E70's base wiring is not the family's 'first' wiring")
        X = E70.shuffled_wiring(kw['wiring'], kw['wiring_seed'])
    if not (X.index.equals(W.index) and X.columns.equals(W.columns)):
        raise RuntimeError(f"{label}: the wiring's claws and boutons are not the family's")
    return X


def coinput(Mx: pd.DataFrame, W: pd.DataFrame) -> dict:
    """E144's co-input preference of a KC x KC matrix on a wiring: the share of KC pairs that share an input glomerulus,
    the share of the matrix's weight on them, and their ratio (1 is no preference)."""
    from experiments import E144_a1_malecns_calyces as E144
    ids, G = E144._kc_glomeruli(W)
    order = ids.get_indexer(Mx.index)
    if (order < 0).any():
        raise RuntimeError("the matrix's KCs are not the wiring's")
    G = G[order].astype(float)
    A = Mx.to_numpy(dtype=float)
    Sh = (G @ G.T) > 0
    off = ~np.eye(len(A), dtype=bool)
    pair, weight = float(Sh[off].mean()), float(A[Sh & off].sum() / A[off].sum())
    return dict(shared_glomerulus_pair_share=pair, shared_glomerulus_weight_share=weight,
                shared_glomerulus_ratio=weight / pair)


def part_coinput() -> pd.DataFrame:
    """The co-input preference of the hemibrain's matrices (counted, E141's saved shuffle and the four built) on the
    real wiring and on T (P3, P4, M2, M3): coinput_by_wiring.csv and coinput_by_wiring.md, a note's table (the read
    wirings are permuted, so the KC-KC matrix keeps its KCs and loses its relation to their inputs). The real wiring's
    values are checked against step 0's (step0_matrices_built.csv)."""
    from experiments import E122_feedback_neuron as E122
    X, types = M.counted_matrix(HEMI)
    lock = M.require_lock(check_git=False)
    mats = {'H': X, 'H-SH': E122.arm_matrix('SH', X, types.to_numpy(dtype=object))}
    for k in COINPUT_MATRICES[2:]:
        B = built_matrix(k, X)
        if M.matrix_sha256(B) != ((lock.get('matrices') or {}).get(k) or {}).get('sha256'):
            raise RuntimeError(f"{k}.parquet is not the lock's matrix")
        mats[k] = B
    rows = []
    for w in COINPUT_WIRINGS:
        W = hemibrain_wiring(w)
        for k, Mx in mats.items():
            rows.append(dict(wiring=w, matrix=k, **coinput(Mx, W)))
    df = pd.DataFrame(rows)
    s0 = pd.read_csv(results_dir() / 'step0_matrices_built.csv').set_index('matrix')
    real = df[df.wiring.eq('real')].set_index('matrix')['shared_glomerulus_ratio']
    diff = float((real - s0['shared_glomerulus_ratio'].reindex(real.index)).abs().max())
    if not diff < 1e-12:
        raise RuntimeError(f"the real wiring's co-input preference differs from step 0's by {diff}")
    M._write_csv(df, 'coinput_by_wiring.csv')
    piv = df.pivot(index='matrix', columns='wiring', values='shared_glomerulus_ratio').reindex(
        index=list(COINPUT_MATRICES), columns=list(COINPUT_WIRINGS))
    L = ["# E167: the co-input preference on the hemibrain's read wirings (a note's table; no simulation)", '',
         "The share of a matrix's KC-KC weight on pairs of KCs that share an input glomerulus, over the share of pairs "
         "that do (1 is no preference). The matrices are the same on every wiring; T's wirings permute the claws "
         "(P3, P4) or the KCs' glomeruli (M2, M3). The real wiring's values are step 0's.", '',
         '| matrix | ' + ' | '.join(COINPUT_WIRINGS) + ' |', '|---|' + '---:|' * len(COINPUT_WIRINGS)]
    for k, r in piv.iterrows():
        L.append(f'| {k} | ' + ' | '.join(f'{x:.3f}' for x in r) + ' |')
    pr = df.pivot(index='matrix', columns='wiring', values='shared_glomerulus_pair_share').iloc[0]
    L += ['', 'Share of KC pairs sharing a glomerulus: ' + ', '.join(f'{w} {pr[w]:.3f}' for w in COINPUT_WIRINGS) + '.']
    (results_dir() / 'coinput_by_wiring.md').write_text('\n'.join(L) + '\n')
    print('\n'.join(L), flush=True)
    return df


# ---------------------------------------------------------------------------
# E143's resampled reading (beside; gates nothing)

def resampled_groups() -> Dict[str, Tuple[List[str], List[str], str]]:
    """The names E143's resampled reading reads, per calyx: (names, wirings, the calyx's family). The hemibrain's
    family, counted matrices, saved shuffle and arms on T; a male calyx's family, own matrices and arms on its four."""
    from experiments import E144_a1_malecns_calyces as E144
    out = {HEMI: (['family', *COUNTED.values(), SHUFFLE] + [a for a in M.ARMS if M.ARMS[a].calyx == HEMI],
                  list(M.HEMI_WIRINGS), 'family')}
    for c in M.MALE:
        out[c] = ([E144.variant(c, 'family')] + [E144.variant(c, d) for d in MALE_DOSES]
                  + [a for a in M.ARMS if M.ARMS[a].calyx == c], list(M.MALE_WIRINGS), E144.variant(c, 'family'))
    return out


def group_of(v: str) -> str:
    """The calyx a scored name belongs to."""
    if v in M.ARMS:
        return M.ARMS[v].calyx
    return v.split('_', 1)[0] if v.split('_', 1)[0] in M.MALE else HEMI


def read_views(names: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Every name of `resampled_groups` (or of `names`) read once against all the flies on each input it has runs for,
    into outputs/E167_calyx_neighbourhood_kckc/views/ (E143's `read_runs` inside its `views_at`, through E139's `e136`
    on the hemibrain and E144's `e136_for` on a male calyx, so each run is read at its own seed index), read again
    only where its wirings changed. A summary row per name and input."""
    from experiments import E139_normalization_ladder as E139
    from experiments import E141_kckc_rise_forms as E141
    from experiments import E143_megamat_fly_sampling as E143
    from experiments import E144_a1_malecns_calyces as E144
    from experiments import E144_score as S
    want = set(names) if names is not None else None
    out = []
    with E143.views_at(M.local_dir('views')):
        for g, (vs, ws, _) in resampled_groups().items():
            vs = [v for v in vs if want is None or v in want]
            if not vs:
                continue
            with (E139.e136() if g == HEMI else S.e136_for(g)) as F:
                if g == HEMI:
                    E141.register_variants(F, list(E141_NAMES))
                    E139.register_variants(F, list(E139_NAMES))
                    for v in vs:
                        if v in M.ARMS:
                            F.register_variant(v, e167_loader)
                    loader = lambda v, p, w: F.load_read(F.ReadPoint(v, p, w, 'held' if p == PANEL else None))
                else:
                    loader = lambda v, p, w, c=g: (load_e167(v, p, w) if v in M.ARMS
                                                   else S.load_run(E144.Point(c, v.split('_', 1)[1], w, p)))
                for v in vs:
                    for panel in M.PANELS:
                        runs = {w: loader(v, panel, w) for w in ws}
                        runs = {w: r for w, r in runs.items() if r is not None}
                        if not runs:
                            continue
                        path = E143.views_path(v, panel)
                        if path.exists() and sorted(set(pd.read_parquet(path, columns=['wiring'])['wiring'])) \
                                == sorted(runs):
                            out.append(dict(variant=v, calyx=g, input=panel, wirings=','.join(runs),
                                            status='saved before'))
                            continue
                        t0 = time.time()
                        df = E143.read_runs(v, panel, runs)
                        df['n_wirings'] = len(runs)
                        tmp = path.with_name(f'.{path.name}.{M._host()}.{os.getpid()}.tmp')
                        df.to_parquet(tmp, index=False)
                        os.replace(tmp, path)
                        out.append(dict(variant=v, calyx=g, input=panel, wirings=','.join(runs), status='read',
                                        seconds=round(time.time() - t0, 1)))
                        print(f'E167 views {v} {panel}: {len(runs)} wirings, {time.time() - t0:.0f} s', flush=True)
    return pd.DataFrame(out)


def restrict(rv, v: str, ref: str):
    """E143's `Resampled` of one calyx kept to one comparison, as E143's `reclass` reads it: `v` under its own name
    and the calyx's family `ref` as 'family' (reclass's reference); a value either lacks is left out."""
    from experiments import E143_megamat_fly_sampling as E143

    def pick(d: Mapping[str, np.ndarray]) -> Dict[str, np.ndarray]:
        return {v: d[v], 'family': d[ref]} if v in d and ref in d else {}
    return E143.Resampled(mega={k: pick(d) for k, d in rv.mega.items()}, guard={k: pick(d) for k, d in rv.guard.items()},
                          panels={k: pick(d) for k, d in rv.panels.items()},
                          guard_panels={k: pick(d) for k, d in rv.guard_panels.items()})


def resampled_form_shares(forms: Mapping[str, Mapping], cls_of: Mapping[str, np.ndarray]) -> List[dict]:
    """Per form and dose of the score's reading, the share of resamples on which every draw gives the form's scored
    class (the class both draws share), and the class on all the flies where the draws agree there."""
    rows = []
    for k, x in forms.items():
        f, d = k.split('-', 1)
        names = [f'{f}{s}-{d}' for s in ((0, 1) if d != 'D1' else (0,))]
        if x.get('cls') is None or not all(n in cls_of for n in names):
            rows.append(dict(form=k, cls_scored=x.get('cls'), state=x.get('state'), share_shared=None))
            continue
        both = np.all([cls_of[n][:-1] == x['cls'] for n in names], axis=0)
        allf = {str(cls_of[n][-1]) for n in names}
        rows.append(dict(form=k, cls_scored=x['cls'], state=x.get('state'), share_shared=float(np.mean(both)),
                         cls_all_flies=allf.pop() if len(allf) == 1 else None))
    return rows


def resampled_rows(classes: Mapping[str, Mapping], e143_lock: Mapping, names: Optional[Sequence[str]] = None
                   ) -> Tuple[List[dict], List[dict], Dict[str, np.ndarray], Optional[int]]:
    """E143's resamples of its lock's flies as references (all the flies last) per calyx on the calyx's wirings, from
    the views `read_views` saved, and each class of `classes` (of the names `names`, or all) recomputed on each (E143's
    `class_interval_rows` and `reclass` on the comparison with the calyx's family, `restrict`). Returns (the class
    rows, the change rows, each name's class per reference, the number of references)."""
    from experiments import E143_megamat_fly_sampling as E143
    draws = E143.resamples(e143_lock)
    keys = {E143.megamat_key(s): E143.megamat_key(s) for s in E143.LOSS_STAGES}
    keys.update({E143.side_key(k): k for k in E143.HOLDS_PANELS + E143.BESIDE_PANELS})
    krows, crows, cls_of = [], [], {}
    K = None
    with E143.views_at(M.local_dir('views')):
        for g, (vs, ws, ref) in resampled_groups().items():
            scored = [v for v in vs if v in classes and 'megamat' in classes[v] and (names is None or v in names)]
            if not scored:
                continue
            sides = {}
            for key, lk in keys.items():
                sides[key] = E143.load_side(key, [ref, *scored])
                E143.check_side_flies(sides[key], E143.lock_flies(e143_lock, lk))
            rv = E143.resampled_values(e143_lock, draws, side_of=sides.__getitem__, wirings=ws)
            K = int(next(iter(rv.mega['stage'].values())).shape[0])
            for v in scored:
                rec = classes[v]
                sub = restrict(rv, v, ref)
                krow, rows = E143.class_interval_rows(EXPERIMENT, v, v, rec, sub, None)
                cls_of[v], _ = E143.reclass(rec, v, sub, EXPERIMENT)
                label = dict(calyx=g, reference=ref, wirings=','.join(ws))
                krows.append(dict(label, **krow))
                crows += [dict(label, **r) for r in rows]
    return krows, crows, cls_of, K


def share_check(krows: Sequence[Mapping]) -> pd.DataFrame:
    """The references' shares of resamples giving their class (`resampled_rows`' class rows) against the shares of
    record (RECORD_SHARES, the second rulings' point 4): per reference its class through this path, its share, the
    share of record, the difference and whether it is within SHARE_TOL."""
    got = {str(r['setting']): r for r in krows}
    rows = []
    for v, (src, want) in RECORD_SHARES.items():
        r = got.get(v) or {}
        share = r.get('share_scored')
        diff = None if share is None else float(share) - want
        rows.append(dict(reference=v, calyx=r.get('calyx'), wirings=r.get('wirings'), cls_scored=r.get('cls_scored'),
                         cls_all_flies=r.get('cls_all_flies'), share_scored=share, share_of_record=want,
                         record_source=src, diff=diff, within_tol=None if diff is None else bool(abs(diff) <= SHARE_TOL),
                         shares=json.dumps(r.get('shares')) if r.get('shares') is not None else None))
    return pd.DataFrame(rows)


def part_resampled_references() -> dict:
    """E143's resampled part as a check of the path only (the second rulings' point 4; gates nothing; no simulation):
    the references read and classed through this path with no E167 arm (`reference_scores`, not score.json), their
    views read (`read_views`, the families and the references only), their classes recomputed on E143's resamples
    (`resampled_rows`) and their shares against the shares of record (`share_check`). Writes
    e143_references_check.csv and e143_references_check.json only (no score's file and not tables.md)."""
    from experiments import E143_megamat_fly_sampling as E143
    t0 = time.time()
    lock, stages, sp, hemi, male = reference_scores()
    classes = dict(hemi['classes'])
    for c in male:
        classes.update(male[c]['classes'])
    refs = list(hemi['refs']) + [v for c in male for v in male[c]['refs']]
    e143_lock = E143.require_lock()
    views = read_views(refs)
    krows, crows, cls_of, K = resampled_rows(classes, e143_lock, refs)
    chk = share_check(krows)
    M._write_csv(chk, 'e143_references_check.csv')
    d = chk['diff'].dropna().abs()
    out = dict(part='resampled --references', gates='nothing', what=APPLIED['second_point_4'],
               passes=bool(len(d) == len(chk) and (d <= SHARE_TOL).all()), tol=SHARE_TOL,
               max_abs_diff=float(d.max()) if len(d) else None,
               shares={r['reference']: dict(share=r['share_scored'], of_record=r['share_of_record'],
                                             cls=r['cls_scored']) for r in chk.to_dict('records')},
               other_references={str(r['setting']): dict(cls=r['cls_scored'], share=r['share_scored'])
                                 for r in krows if str(r['setting']) not in RECORD_SHARES},
               n_boot=None if K is None else int(K - 1), boot_seed=E143.BOOT_SEED,
               e143_lock_sha256=e143_lock.get('sha256'), lock_sha256=lock['sha256'], stages=list(stages),
               views=str(M.local_dir('views')), views_summary=json.loads(views.to_json(orient='records'))
               if len(views) else [], seconds=round(time.time() - t0, 1), host=M._host(), time=M._now(),
               commits=M.commits(), script=SCRIPT)
    M._write_json(results_dir() / 'e143_references_check.json', out)
    return {k: out[k] for k in ('passes', 'max_abs_diff', 'shares', 'other_references', 'seconds')}


def part_resampled(names: Optional[Sequence[str]] = None, references: bool = False) -> dict:
    """E143's resamples of the flies beside every class of the score (as E144's `part_resampled`; gates nothing):
    `read_views`, E143's resamples of its lock's flies as references (all the flies last) per calyx on the calyx's
    wirings, each class of score.json recomputed on each (`resampled_rows`), and per form and dose the share of
    resamples on which its draws share the scored class (`resampled_form_shares`). Writes e143_class_shares.csv,
    e143_intervals_changes.csv, e143_forms.csv, e143_views.csv, e143_intervals.json and provenance_resampled.json, and
    rewrites tables.md with the shares. Run once, after all the reads are in and the final score is written (the
    second rulings' point 4); with `references`, the check of the path on the references alone
    (`part_resampled_references`)."""
    from experiments import E143_megamat_fly_sampling as E143
    if references:
        return part_resampled_references()
    t0 = time.time()
    sc = M._read_json(results_dir() / 'score.json')
    if not sc.get('classes'):
        raise RuntimeError('no score yet (score.json): run --part score first')
    e143_lock = E143.require_lock()
    views = read_views(names)
    views.to_csv(results_dir() / 'e143_views.csv', index=False)
    krows, crows, cls_of, K = resampled_rows(sc['classes'], e143_lock, names)
    frows = resampled_form_shares((sc.get('reading') or {}).get('forms', {}), cls_of)
    kdf = pd.DataFrame(krows)
    if len(kdf):
        kdf['shares'] = kdf['shares'].map(json.dumps)
    M._write_csv(kdf, 'e143_class_shares.csv')
    M._write_csv(pd.DataFrame(crows), 'e143_intervals_changes.csv')
    M._write_csv(pd.DataFrame(frows), 'e143_forms.csv')
    out = dict(gates='nothing', n_boot=None if K is None else int(K - 1), boot_seed=E143.BOOT_SEED, ci=list(E143.CI),
               class_stands_share=E143.CLASS_SHARE, e143_lock_sha256=e143_lock.get('sha256'),
               scored_against='the held-out half (score.json), as scored', views=str(M.local_dir('views')),
               forms=frows, score_time=sc.get('time'))
    M._write_json(results_dir() / 'e143_intervals.json', out)
    M._write_json(results_dir() / 'provenance_resampled.json', dict(
        part='resampled', script=SCRIPT, e143_lock_sha256=e143_lock.get('sha256'), seconds=round(time.time() - t0, 1),
        host=M._host(), time=M._now(), **H.code_commits()))
    write_tables(sc)
    return dict(n_classes=len(kdf), forms={r['form']: r['share_shared'] for r in frows})


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('rulings', 'score_identity', 'score', 'resampled', 'step0_side', 'coinput'))
    ap.add_argument('--arms', nargs='+', choices=tuple(M.ARMS), help='--part score: only these arms')
    ap.add_argument('--references', action='store_true',
                    help="--part resampled: the check of the path on the references alone (no score.json needed)")
    a = ap.parse_args(argv)
    if a.part == 'rulings':
        rec = write_rulings()
        print(f"E167 rulings: {rulings_copy()} and {results_dir() / RULINGS_NAME} (edits sha256 "
              f"{rec['rulings']['sha256'][:16]}, lock {rec['lock_sha256'][:16]}); commit it", flush=True)
    elif a.part == 'score_identity':
        out = part_score_identity()
        print(json.dumps({k: out[k] for k in ('passes', 'classes', 'values')}, indent=1, default=M._json_default))
    elif a.part == 'score':
        print(json.dumps(part_score(a.arms), indent=1, default=M._json_default))
    elif a.part == 'resampled':
        print(json.dumps(part_resampled(references=a.references), indent=1, default=M._json_default))
    elif a.part == 'step0_side':
        part_step0_side()
    elif a.part == 'coinput':
        part_coinput()


if __name__ == '__main__':
    main()

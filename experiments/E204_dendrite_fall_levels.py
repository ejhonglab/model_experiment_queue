#!/usr/bin/env python3
"""E204, the PN dendrites' fall over the pulse given to the saved models' PN stage as levels (experiment_priorities.md
E204; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43; moved in by viki 2026-12-22
18:08 under the idle-host rule; claimed by hal 2026-12-22 18:10; the planner's text in the shared directory's
notes/idle_host_planner_after_E196.md). Code by hal's Opus code subagent.

Whether the calyx, on a PN stage that falls over the pulse as the flies' dendrites do, makes the flies' fall at the PN
boutons and the KC claws, and what megamat's boutons and claws then read in each window. Reads at fixed values with no
new hold, at the half-second pulse; no fit and no search; no input factor; no olfsysm change (olfsysm's committed
`pn_rates`, as E135, E142 and E196's imposed arm ran). Megamat only, at 10^-3: no number involves paa, euc or -aPine.

The rulings (a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 18:50; notes/E204_rulings.md, applied by
hal 2026-12-22 19:13; experiments/E204_rulings.json) are coded here: step 0's line, r, stop rule and shapes on the read
pairs of E135's 28 glomeruli, every loader glomerulus beside (ruling 7); ruling 2's table of the windows' sampling in
step 0's levels; "the boutons' fall alone" as the boutons a third of the way or more without the claws (ruling 15);
the letter of ruling 16 and E205's gate; Part I through the saved imposed read's curve (ruling 12); a wiring whose
reads keep different regions not read (ruling 13); the curve checks (ruling 4), the placement table (ruling 14) and
the clip counts (ruling 6) in the score; the curve's points saved with each record read. OPEN_POINTS' 'reading' gives
each changed reading as coded.

Definitions (the entry's; fixed in experiments/E204_lock.json before any read; OPEN_POINTS say where the code proposes a
reading, each marked "proposed" until a planner rules on it):
- the windows: E196's under amendment a1, from the shared directory's data/megamat_orn_pn_windows/window_tables.csv,
  the seven dendrite flies' read pairs with E136's halves (E196's lock); no trace is read anew;
- the one curve (`Curve`, `curve_from`): the record's dendrite table in the windows' unit (`record_table`), ranked onto
  the base's own PN rates on E135's 28 glomeruli (E135's `rank_assign`), interpolated between its points and flat past
  its ends; the same curve reads every window and arm of a base;
- arm T (`arm_t_table`, `run_t`): each window's dendrite table (`window_table`, E196's rule) through the curve, given to
  the fitted model's PN stage on the 28 glomeruli by `pn_rates` on E142's route, the other glomeruli the fitted model's
  own rates;
- arm L (`arm_l_table`, `run_l`): the fall as late = a x early - b, the line through the bottom and top thirds of the
  fit half's pairs sorted by the mean of their two windows (`thirds_line`); the base's own PN rates taken as the mean of
  the two windows, every glomerulus's early and late rates through the curve (`line_levels`); bases the fitted model
  and the unrefitted family, on E196 step 2's read path;
- the shapes and the dose (`shape_lines`), at the fitted model on arm L's route: the same mean fall as a pure scaling
  and as a pure subtraction, and the line at 1.5 times its fall;
- the reads: megamat at the half-second pulse at the saved megamat factors with no new hold, on the hemibrain's wiring
  and M1; each arm's own record read;
- the measures (`arm_reading`): E196 step 2's reader (`combined_run`, E179's `model_windows` and `model_index`):
  responders kept late over early and the form index at the boutons and the claws; beside, the KC somata's responders
  and the boutons' and claws' error in each window against that window's flies (E173's reader, `window_errors`), as
  the change from the arm's record read;
- the classes (`arm_class`), "nearer late" (`nearer_late`), the letter and E205's gate (`outcome`).

Steps (the entry's Design): 0 the lock (`part_step0`, `part_lock`; no model); I the identities (each arm's record read;
`part_identity`); 1 arms T and L, early and late; 2 the shapes and the dose. The read list (`planned_rows`, 30 reads,
32 at most) is in the lock; every read is refused (`require_lock_final`) until the lock is final and committed.

Amendment a1 (ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 19:58; the shared directory's
notes/E204_partI_rulings.md, P1 to P9 in experiments/E204_rulings.json's 'part_I_rulings'): Part I failed as locked at
19:46 on ruling 12's tolerance, and (z) as locked stays on record. a1 puts an exact identity of arm T's route in that
tolerance's place (P3): two route reads (`a1_rows`, window 'route'; 32 listed, `listed_reads`), arm T's route given
E135's record (E196's `imposed_dendrites('record')`), whose table must equal E135's rank-for-rank table exactly and
E142's saved table within 1e-9 Hz before any simulation, and whose run must return E142's saved run (E196's saved
imposed record read) with 0 entries differing. No read, table, unit, curve, line, shape, class or letter rule of
either arm changes. `part_amend_a1` appends the block (AMENDMENT_A1) to the final lock, every earlier entry byte for
byte, and keeps Part I's record as locked as identity_as_locked.json; `part_identity` under a1 makes Part I again
(arm T's record table identity as locked and the route reads; the as-locked comparison made again beside, which must
equal the kept record's within 1e-9); steps 1 and 2 open only on a record made under the amended lock with
'amendment' 'a1'; every letter is marked "(x) under amendment a1" (`outcome`'s `marking`), and E205's gate reads "met
under amendment a1" where it is met, "not met" as locked (P7). A failure under a1 is (z), with no second amendment.

Parts (CLI `--part`): step0; lock (the draft; --final the final lock from experiments/E204_rulings.json); amend_a1;
plan; list; read --lane <host>-<n> [--reverse]; identity; score; writeup and variants (the write-up's tables and the
archive's parameters, from saved results and runs: no simulation).

Outputs: results/E204_dendrite_fall_levels/ (step0.json, lock_draft.json, lock.json, read_list.csv,
reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, identity.json, identity_as_locked.json, score.csv,
window_errors.csv, placement.csv, classes.json, writeup_kept.csv, writeup_realism.csv, writeup_errors.csv,
writeup.json, variants.csv, provenance.json); the model runs in outputs/E204_dendrite_fall_levels/read/ (archived to
data/model_outputs/).

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E204_dendrite_fall_levels --part lock          # the draft; commit it
    ./venv/bin/python -u -m experiments.E204_dendrite_fall_levels --part lock --final  # once ruled; commit it
    ./venv/bin/python -u -m experiments.E204_dendrite_fall_levels --part amend_a1      # on a clean checkout; commit it
    ./venv/bin/python -u -m experiments.E204_dendrite_fall_levels --part plan
    OMP_NUM_THREADS=17 OMP_THREAD_LIMIT=17 nice -n 10 ./venv/bin/python -u -m experiments.E204_dendrite_fall_levels \\
        --part read --lane hal-1
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import socket
import sys
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E204_dendrite_fall_levels'
SCRIPT = 'experiments/E204_dendrite_fall_levels.py'
LOCK_COPY = H.HERE / 'experiments' / 'E204_lock.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E204_rulings.json'
LOCK_NAME = 'lock.json'
DRAFT_NAME = 'lock_draft.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43'
CANONICAL_NAME = "the PN dendrites' fall over the pulse given to the saved models as levels"
ENTRY = ("experiment_priorities.md item E204 (planned by " + PLANNER + "; moved in by viki 2026-12-22 18:08 under the "
         "idle-host rule with Tom's word of 2026-12-21 about 10:33, \"plan some new experiments and get all the hosts "
         "going please\"; claimed by hal 2026-12-22 18:10)")
SPEC_NOTE = 'notes/idle_host_planner_after_E196.md'
PANEL = 'megamat'
WIRINGS: Tuple[str, ...] = ('real', 'M1')       # the hemibrain's wiring and M1 (Tom, 2026-12-20 10:11)
BASES: Tuple[str, ...] = ('A1', 'F')
BASE_WORDS: Dict[str, str] = {'A1': "the fitted model (E136's A1 at its fitted point, E171's base A1)",
                              'F': "the unrefitted family (E171's base F)"}
WINDOWS: Tuple[str, ...] = ('record', 'early', 'late')
SHAPES: Tuple[str, ...] = ('scaling', 'subtraction', 'dose')
STAGES: Tuple[str, ...] = ('pn_bouton', 'kc_claw')
HALVES: Tuple[str, ...] = ('fit', 'held')
# the windows' unit (OPEN_POINTS 'unit'): E196's window tables' single-sample noise units, the unit E196's imposed arm
# read the windows' dendrite tables in; dF/F beside
UNIT = 'noise'
UNIT_COLUMNS: Dict[str, Tuple[str, str, str]] = {'noise': ('early', 'late', 'lab'),
                                                 'dff': ('early_dff', 'late_dff', 'lab_dff')}
WINDOWS_DATA = 'megamat_orn_pn_windows'
E196_LOCK = H.HERE / 'experiments' / 'E196_lock.json'
E196_IMPOSED_RECORD = 'A1_imposed_record_megamat_{wiring}'     # E196's imposed arm's identity read (E142's saved run)
STOP_R = 0.95                                   # "r under 0.95 over the read pairs" stops arm L
DOSE = 1.5                                      # "the line at 1.5 times its fall"
KEPT_NOT_CARRY = 0.90                           # "the boutons keep 0.90 or more on both wirings"
PART_SHARE = 1.0 / 3.0                          # "a third of the way or more from the arm's record to the flies'"
BASE_VALUE = 1.0                                # the arm's record read in both windows keeps every responder
# "the stage's spread (0.015 at the boutons, 0.017 at the claws)": "nearer late" and Part I's tolerance (proposed)
SPREADS: Dict[str, float] = {'pn_bouton': 0.015, 'kc_claw': 0.017}
# the flies' late over early and its 90 % interval (E173's part_change_summary.csv, criterion 'stage'; E196's
# DOWNSTREAM, which the entry quotes rounded as 0.62 to 0.73 and 0.456 to 0.578)
DOWNSTREAM: Dict[str, Dict[str, float]] = {
    'pn_bouton': dict(late_over_early=0.6782519427728274, lo=0.6249540530143217, hi=0.7319847573071634),
    'kc_claw': dict(late_over_early=0.5048988170272599, lo=0.45636379276248984, hi=0.5780048788396354)}
OWN_TOL_HZ = 1e-9                               # arm L: an entry this near its own rate is set to it, and not clipped
READ_CAP = 32
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0
WAIT_S = 60.0                                   # a lane's poll while Part I runs on another lane
WAIT_MAX_S = 4 * 3600.0
# test hooks: {'results': ..., 'local': ..., 'windows': <window_tables.csv>} replace the folders and the file
DIRS: Dict[str, Path] = {}

CLASS_WORDS: Dict[str, str] = {
    'makes': ("makes the fall: inside the flies' intervals at both stages on both wirings (0.62 to 0.73 at the "
              "boutons, 0.456 to 0.578 at the claws), with the index over 1"),
    'part': "a part: a third of the way or more from the arm's record to the flies' at both stages on both wirings",
    'boutons_alone': ("the boutons' fall alone: the boutons a third of the way or more from the arm's record to the "
                      "flies' on both wirings (0.893 or less kept), where 'a part' fails at the claws (over 0.835 on a "
                      "wiring) (ruling 15)"),
    'not_carry': 'does not carry: the boutons keep 0.90 or more on both wirings',
    'near_tie': ("a near-tie: the wirings disagree on the boutons' third of the way or on 'does not carry'; it is "
                 "named and turns no letter (ruling 15)"),
    'none': ("no class: the wirings agree and none of the classes holds on both, as with the boutons between 0.893 and "
             "0.90 kept on both wirings (ruling 15)"),
    'not_read': ("not read: a wiring whose record, early and late reads do not keep the same regions at a stage has no "
                 "kept, no index and no class there, and is named (ruling 13)"),
    'not_scored': ("not scored: the curves of the arm's record, early and late reads differ on a wiring (ruling 4); "
                   "named"),
}
LETTER_OF_CLASS: Dict[str, Optional[str]] = {'makes': 'a', 'part': 'b', 'boutons_alone': 'b', 'not_carry': 'c',
                                             'near_tie': None, 'none': None, 'not_read': None, 'not_scored': None}
# the classes that carry "a part or more" (ruling 16's (b))
CARRIES: Tuple[str, ...] = ('makes', 'part', 'boutons_alone')
# the outcomes and chances under the rulings (the entry's "Outcomes under the rulings", hal 2026-12-22 19:13); the
# entry's first ones beside (OUTCOMES_ENTRY, CHANCES_ENTRY)
OUTCOMES: Dict[str, str] = {
    'z': 'Part I fails. It stops.',
    'a': "Both arms make the flies' fall at both stages.",
    'b': "Both arms carry a part or more: a part at both stages, or the boutons' fall alone.",
    'c': 'In both arms the calyx does not carry it: the boutons keep 0.90 or more on both wirings.',
    'near_tie': ("No letter, a near-tie: the arms or the wirings fall on both sides of an edge. Named with each arm's "
                 "class."),
    'd': 'The shape matters: the line or the subtraction gives an index over 1 where the scaling does not.',
    'e': "Nearer the late window's flies: megamat's boutons and claws read nearer the late window's flies.",
}
CHANCES: Dict[str, str] = {'z': '1 in 12', 'a': '1 in 15', 'b': '3 in 5', 'c': '1 in 10', 'near_tie': '3 in 20',
                           'd': '1 in 5', 'e': '1 in 6'}
OUTCOMES_ENTRY: Dict[str, str] = {
    'z': 'An identity fails. It stops.',
    'a': "The calyx makes the flies' fall at both stages from the dendrites' levels.",
    'b': "A part of it at both stages, or the boutons' fall alone.",
    'c': 'The calyx does not carry it.',
    'd': 'The shape matters: the line or the subtraction gives an index over 1 where the scaling does not.',
    'e': "Megamat's boutons and claws read nearer the late window's flies.",
}
CHANCES_ENTRY: Dict[str, str] = {'z': '1 in 10', 'a': '1 in 4', 'b': '2 in 5', 'c': '1 in 6', 'd': '1 in 3',
                                 'e': '1 in 4'}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
BESIDE: Tuple[str, ...] = ('d', 'e')
FOLLOWS: Dict[str, str] = {
    'a': ("the fall asked of the calyx since E175 is, in whole or in part, the antennal lobe's. E205's gate is met on "
          "this side."),
    'b': ("the fall asked of the calyx since E175 is, in whole or in part, the antennal lobe's. E205's gate is met on "
          "this side."),
    'c': "the calyx takes back a fall made before it. E205's gated step is not run. Stated as it stands.",
    'near_tie': "a near-tie meets E205's gate, 'neither (z) nor (c)' (ruling 16).",
    'e': "a lead for megamat's stage error at the flies' pulses. It classes nothing.",
    'either': "no fit is made here, and the window of record stays every stage's reading.",
}
NEAR_TIE_WORDS = 'A near-tie: the wirings, or arms T and L, disagree. It is named and turns no letter.'
# E205's gate on this side (E205's entry: "E204 gives neither (z) nor (c)"; ruling 16)
E205_GATE_WORDS = ("E205's gate on this side: 'met' where the letter is neither (z) nor (c) ((a), (b) or a near-tie, "
                   "ruling 16), 'not met' with (z) or (c), 'pending' until every listed read is done or Part I fails")
ARM_L_FLAG_WORDS = ("a near-tie in which arm L does not carry on both wirings: said so in the Status and in chat, "
                    "since arm L is the arm nearest E205's term (ruling 16)")
# ruling 11: every table that sets the arms side by side says at which parameters each runs
ROUTE_WORDS: Dict[str, str] = {
    'e142': ("the saved parameters of E142's step from the PN dendrites to the PN boutons (E142's saved run; arm T)"),
    'read': "the base's own saved megamat parameters (E195's start_of; arm L and the shapes)"}
# ruling 2 (D3), stated wherever arm T's early read is set against its record read
D3_WORDS = ("arm T's windows sit above its record table because the flies that do not read a pair take their first "
            "sample on the rise (ruling 2; step 0's levels['sampling']): arm T's late against early is a fall within "
            "the arm, placed above arm L's")
LEAD_WORDS = ("the stop rule holds: arm L is not run and arm T alone is read, as a lead (proposed: its class is given, "
              "and no letter of record)")

# an arm of the read list: the arm's key, its base, its route ('e142': E142's main arm on A1's own PN stage at E142's
# saved run's parameters, E196's imposed arm; 'read': E196 step 2's read path at the base's saved megamat parameters),
# the line it reads (a key of step 0's shapes) and the step its early and late reads belong to
ARMS: Tuple[dict, ...] = (
    dict(arm='T', base='A1', route='e142', line=None, step='1'),
    dict(arm='L', base='A1', route='read', line='line', step='1'),
    dict(arm='L', base='F', route='read', line='line', step='1'),
    dict(arm='scaling', base='A1', route='read', line='scaling', step='2'),
    dict(arm='subtraction', base='A1', route='read', line='subtraction', step='2'),
    dict(arm='dose', base='A1', route='read', line='dose', step='2'),
)
ARM_WORDS: Dict[str, str] = {
    'T': ("arm T, the tables: each window's dendrite table through the one curve on E135's 28 glomeruli, the fitted "
          "model's PN stage by pn_rates on E142's route"),
    'L': ("arm L, the line: late = a x early - b through the thirds of the fit half's pairs, the base's own PN rates "
          "as the windows' mean, every glomerulus through the one curve"),
    'scaling': "the same mean fall as a pure scaling (late = s x early), at the fitted model on arm L's route",
    'subtraction': "the same mean fall as a pure subtraction (late = early - c), at the fitted model on arm L's route",
    'dose': "the line at 1.5 times its fall, at the fitted model on arm L's route",
}
STEP1_KEYS: Tuple[str, ...] = ('T_A1', 'L_A1', 'L_F')
STEP2_KEYS: Tuple[str, ...] = tuple(f'{s}_A1' for s in SHAPES)


# ---------------------------------------------------------------------------
# amendment a1 (ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 19:58; saved by hal 2026-12-22
# 20:11 as the shared directory's notes/E204_partI_rulings.md: P1 to P9 in its section 1, this code's spec and the
# lock's block in its section 3). Part I's check of arm T's record read against E196's saved imposed read (ruling 12)
# is replaced by an exact identity of arm T's route (P3), and nothing else. The constants the lock holds (OPEN_POINTS,
# OUTCOMES, CLASS_WORDS, SPREADS, ...) are not edited. A1_RECORD_TEXT is the note's block word for word, its two marked
# fields unfilled: the note's sha256 is filled below (A1_NOTE_SHA256), the time when the lock is amended by
# `a1_record` (the amending process's clock, `date '+%Y-%m-%d %H:%M'`'s format).

A1_ID = 'a1'
AMENDMENT_PREFIX = 'amendment_'
A1_KEY = f'{AMENDMENT_PREFIX}{A1_ID}'
A1_MARK = 'under amendment a1'
A1_PROVENANCE = '(ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 19:58)'
A1_NOTE = 'notes/E204_partI_rulings.md'
A1_NOTE_SHA256 = 'eb7664ff456d2d3279587a402c7eb832e4ad39ca6d892568d8bdcaa24da501ef'
# the final lock a1 amends (2fb4ee2): its own sha256 (lock_sha), which identity.json as locked carries
A1_PREVIOUS_LOCK_SHA256 = '873e3a4404c36a17d73ba2e7ccaec94a88c99a09f5c0d6d2904af264611bf49e'
A1_TIME_FIELD = '2026-12-22 <TIME>'
A1_SHA_FIELD = '<sha256 of the saved text>'
A1_RECORD_TEXT = r'''"amendment_a1": {
 "id": "a1",
 "provenance": "(ruled by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-22 19:58)",
 "applied": "by hal 2026-12-22 <TIME>, as returned",
 "note": {"path": "notes/E204_partI_rulings.md", "sha256": "<sha256 of the saved text>"},
 "amends": "Part I's check of arm T's record read against E196's saved imposed record read (open point 'part_I', ruling 12) and nothing else. Every read, table, unit, curve, route, line, shape, class, edge and the letter rule stand as locked; SPREADS stay the spreads of 'nearer late'",
 "written": "after Part I failed as locked (2026-12-22 19:46), before any early or late read of any arm",
 "in_view": "Part I's record of 19:46 (identity.json) and the six record reads' rows; notes/E204_partI_diagnosis.md; E196's step2.csv and its imposed reads' rows; step 0's numbers. No early or late read of E204, no score.csv and no classes.json existed",
 "sequence": {
  "Part I's tolerance ruled": "ruling 12, hal's planner spawned 2026-12-22 18:50, saved 19:13",
  "the lock final": "2fb4ee2, 2026-12-22 19:36, sha256 873e3a4404c36a17d73ba2e7ccaec94a88c99a09f5c0d6d2904af264611bf49e",
  "Part I's six record reads": "2026-12-22 19:38 to 19:46, queue f6ce6b8",
  "Part I as locked": "2026-12-22 19:46, failed on arm T's record read at the boutons, both wirings",
  "the diagnosis": "an Opus subagent, read-only, spawned 19:47, saved 19:55",
  "this ruling": "planner spawned 2026-12-22 19:58"
 },
 "verdict_as_locked": {"ok": false, "letter": "z", "words": "arm T's record read through E196's saved imposed record read's curve: the boutons' response rate 0.3492 against 0.3235 (hemibrain) and 0.3529 against 0.3230 (M1), tolerance 0.015; the claws within 0.017; arm T's table identity and arm L's part pass"},
 "values_as_locked": {
  "pn_bouton": {"real": {"ours": 0.3491704374057315, "theirs": 0.3235294117647059, "own_curve": 0.3237807943690297}, "M1": {"ours": 0.35294117647058826, "theirs": 0.32302664655605834, "own_curve": 0.32805429864253394}, "tol": 0.015},
  "kc_claw": {"real": {"ours": 0.2920950615203101, "theirs": 0.2849317377380752}, "M1": {"ours": 0.29622149288900107, "theirs": 0.2867121097365985}, "tol": 0.017},
  "e196_windows_pn_bouton": {"real": {"early": 0.341880, "late": 0.344143}, "M1": {"early": 0.350427, "late": 0.345400}, "from": "E196's step2.csv, A1_imposed"}
 },
 "checks": {
  "table_rank_identity": "as locked: arm T's record table equals E135's rank-for-rank table of its own record, entry for entry",
  "route_read": {"record": "E196's imposed_dendrites('record'): E135's dendrite_means in its fit units", "table": "E135's rank-for-rank table exactly, and E142's saved table within 1e-9 Hz (E196's IMPOSED_TABLE_TOL_HZ, 50a3e7b), before any simulation", "run": "0 entries of the spike counts and responses differ from E142's saved run megamat_a1stage_imposed_<wiring> (E196's A1_imposed_record_megamat_<wiring>), APL on and off", "wirings": ["real", "M1"]},
  "arm_L": "as locked",
  "as_locked_again": "the as-locked comparison computed again from the six reads equals identity_as_locked.json's within 1e-9, else Part I waits for a planner"
 },
 "reads": ["T_A1_route_megamat_real", "T_A1_route_megamat_M1"],
 "budget": "32 listed of 32",
 "reference": "arm T's reference is its own record read, named so (P4); the six record reads of f6ce6b8 stand",
 "reason": "ruling 12's 0.015 was three times E196's late-against-early movement (at most 0.005); a record against a record in another noise unit is another arrangement of the same PN rates, and E196's own windows moved the boutons 0.018 to 0.027 from its record read",
 "if_it_fails": "a route read whose table or run differs on either wiring is outcome (z); no second amendment; a read that does not complete for another cause is no verdict and goes to a planner",
 "marking": "every letter is written '(x) under amendment a1', with 'as locked, Part I failed on arm T's record read and the entry ended at (z)' beside; also the Status, the index row, the note's title and In brief, its page, the Summary and the Calyx page",
 "may_not": "say that Part I passed as locked, or that arm T's record read returns E196's saved imposed read",
 "e205_gate": "'pending'; 'not met' with (z) or (c); 'met under amendment a1' with (a), (b) or a near-tie; as locked 'not met'. Whether 'met under amendment a1' opens E205's olfsysm option is Tom's or Yang's (P7)",
 "chances": {"z": "1 in 25", "others": "as ruled 2026-12-22 19:13"}
}'''
AMENDMENT_A1: Dict[str, object] = json.loads(
    '{' + A1_RECORD_TEXT.replace(A1_SHA_FIELD, A1_NOTE_SHA256) + '}')['amendment_a1']
# a letter's as-locked verdict, and the words beside every letter under a1 (P8)
A1_AS_LOCKED: Dict[str, str] = dict(
    letter='z', why=("Part I failed on arm T's record read at the boutons, both wirings: through E196's saved imposed "
                     "record read's curve 0.349 against 0.324 (hemibrain) and 0.353 against 0.323 (M1), tolerance "
                     "0.015 (ruling 12)"))
A1_AS_LOCKED_WORDS = "as locked, Part I failed on arm T's record read and the entry ended at (z)"
# E205's gate under a1 (P7); E205_GATE_WORDS, the lock's, beside
A1_GATE_MET = 'met under amendment a1'
E205_GATE_AS_LOCKED = 'not met'
E205_GATE_A1_WORDS = ("E205's gate on this side under amendment a1 (P7): 'pending' until every listed read is done or "
                      "Part I fails, then 'not met' with (z) or (c) and 'met under amendment a1' with (a), (b) or a "
                      "near-tie; as locked ('e205_gate_as_locked') 'not met'. Whether 'met under amendment a1' opens "
                      "E205's olfsysm option is Tom's or Yang's, not this entry's")
# arm T's reference under a1 (P4)
A1_REFERENCE_WORDS = ("arm T's own record read, named so (P4): it is not E196's saved imposed record read nor E142's "
                      "run; the six record reads of f6ce6b8 stand")
ROUTE_WINDOW = 'route'
ROUTE_DENDRITES = "E196's imposed_dendrites('record'): E135's dendrite_means in its fit units"
IDENTITY_AS_LOCKED = 'identity_as_locked.json'
A1_VALUES_TOL = 1e-9                  # a1's 'as_locked_again': the as-locked comparison made again
WAITS = 'waits'                       # `identity_state`: a record that opens nothing and is no failure


# ---------------------------------------------------------------------------
# paths and small helpers

def results_dir() -> Path:
    """<shared>/results/E204_dendrite_fall_levels/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """<repository>/outputs/E204_dendrite_fall_levels/[part] (created)."""
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads are written and read: outputs/E204_dendrite_fall_levels/read/, then the archive's."""
    if 'local' in DIRS:
        return [local_dir('read')]
    return [local_dir('read'), H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT / 'read']


def windows_path() -> Path:
    return Path(DIRS['windows']) if 'windows' in DIRS else H.shared_dir() / 'data' / WINDOWS_DATA / 'window_tables.csv'


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def _E196():
    from experiments import E196_input_pulse_windows as E196
    return E196


def _E135():
    from experiments import E135_antennal_lobe_dendrites as E135
    return E135


def _E179():
    from experiments import E179_fall_form as E179
    return E179


def _E173():
    from experiments import E173_stage_windows as E173
    return E173


def _E190():
    from experiments import E190_glomerulus_apl_site_fits as E190
    return E190


def _jsonable(x):
    return _E196()._jsonable(x)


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


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def _frame_sha(df: pd.DataFrame) -> str:
    from experiments.E77_input_screen import frame_sha256
    return frame_sha256(df)


def lock_sha(rec: Mapping) -> str:
    """E168's rule (E196's `lock_sha`): the sha256 of the JSON (sorted keys) without 'sha256', 'time' and 'host'."""
    return _E196().lock_sha(rec)


def e135_glomeruli() -> List[str]:
    """E135's 28 shared glomeruli (its lock's)."""
    return [str(g) for g in _E135().read_lock()['glomeruli']]


def e135_odors() -> List[str]:
    """Megamat's 17 odors in E135's order."""
    return list(_E135().MEGAMAT_ODORS)


# ---------------------------------------------------------------------------
# step 0: the windows, the line, the record against the windows' mean (no model)

def window_tables() -> pd.DataFrame:
    """E196's window tables (the shared directory's data/megamat_orn_pn_windows/window_tables.csv: per stage, fly,
    glomerulus ('unit') and odor the a1 windows' trial means over read repeats, the lab window's, in dF/F and in
    single-sample noise units, and whether the pair is read)."""
    wt = pd.read_csv(windows_path())
    wt['fly'] = wt.fly.astype(str)
    wt['unit'] = wt.unit.astype(str)
    wt['odor'] = wt.odor.astype(str)
    wt['pair_read'] = wt.pair_read.astype(str).str.lower().isin(['true', '1'])
    return wt


def dendrite_flies(lock196: Optional[Mapping] = None) -> dict:
    """The dendrite flies read under E196's amendment a1 and E136's halves of them ('flies', 'halves': 'fit' and
    'held'), from E196's committed final lock (its 'flies_read_a1'). RuntimeError if that lock is not final."""
    lk = _read_json(E196_LOCK) if lock196 is None else dict(lock196)
    if lk.get('status') != 'locked':
        raise RuntimeError(f"E196's lock is not final ({lk.get('status')!r})")
    d = lk['flies_read_a1']['pn_dendrite']
    return dict(flies=[str(f) for f in d['flies']], halves={h: [str(f) for f in d['halves'][h]] for h in HALVES},
                e196_lock_sha256=lk.get('sha256'))


def read_pairs(wt: pd.DataFrame, flies: Optional[Sequence[str]] = None, units: str = UNIT,
               glomeruli: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """The dendrites' read pairs (`pair_read`) of `flies` (default all) on `glomeruli` (default every loader glomerulus;
    step 0 reads E135's 28, ruling 7): rows fly, glomerulus, odor and their early, late and lab values (each fly's mean
    over the pair's read repeats; the lab window's trial mean) in `units` ('noise' or 'dff'), rows with a value missing
    dropped."""
    e, l, lab = UNIT_COLUMNS[units]
    x = wt[(wt.stage == 'pn_dendrite') & wt.pair_read]
    if flies is not None:
        x = x[x.fly.isin([str(f) for f in flies])]
    if glomeruli is not None:
        x = x[x.unit.isin([str(g) for g in glomeruli])]
    out = pd.DataFrame(dict(fly=x.fly.to_numpy(), glomerulus=x.unit.to_numpy(), odor=x.odor.to_numpy(),
                            early=x[e].to_numpy(dtype=float), late=x[l].to_numpy(dtype=float),
                            lab=x[lab].to_numpy(dtype=float)))
    return out.dropna(subset=['early', 'late', 'lab']).reset_index(drop=True)


def thirds_line(early: np.ndarray, late: np.ndarray) -> dict:
    """The line late = a x early - b through the bottom and top thirds of pairs sorted by the mean of their two windows
    (OPEN_POINTS 'line_pairs'): the order sorted stably, split by np.array_split into three (sizes within one, the
    larger first), the line through the bottom third's (mean early, mean late) and the top third's. Returns a, b, the
    two points, n, and beside the pairs' mean early, late and fall (early - late)."""
    e, l = np.asarray(early, dtype=float), np.asarray(late, dtype=float)
    ok = np.isfinite(e) & np.isfinite(l)
    e, l = e[ok], l[ok]
    if len(e) < 3:
        raise ValueError(f'{len(e)} pairs: the thirds need 3')
    order = np.argsort((e + l) / 2, kind='stable')
    parts = np.array_split(order, 3)
    eb, lb = float(e[parts[0]].mean()), float(l[parts[0]].mean())
    et, lt = float(e[parts[2]].mean()), float(l[parts[2]].mean())
    if et == eb:
        raise ValueError('the thirds have the same mean early value')
    a = (lt - lb) / (et - eb)
    b = a * eb - lb
    return dict(a=float(a), b=float(b), n=int(len(e)), n_bottom=int(len(parts[0])), n_top=int(len(parts[2])),
                early_bottom=eb, late_bottom=lb, early_top=et, late_top=lt, mean_early=float(e.mean()),
                mean_late=float(l.mean()), mean_fall=float((e - l).mean()))


def lab_vs_mean_r(pairs: pd.DataFrame) -> float:
    """Pearson's r of the lab's value against the mean of the two windows over `pairs` (`read_pairs`' rows)."""
    m = (pairs.early.to_numpy(dtype=float) + pairs.late.to_numpy(dtype=float)) / 2
    lab = pairs.lab.to_numpy(dtype=float)
    ok = np.isfinite(m) & np.isfinite(lab)
    if ok.sum() < 3:
        return float('nan')
    return float(np.corrcoef(lab[ok], m[ok])[0, 1])


def stop_rule(r: float, lines: Mapping[str, Mapping[str, float]], r_min: float = STOP_R) -> dict:
    """Step 0's stop rule: arm L is not run (and arm T alone is read, as a lead) where the lab's value does not follow
    the mean of the two windows (r under `r_min`, or not finite) or the halves' lines ('fit', 'held') differ in the sign
    of b (np.sign: a b of exactly 0 has its own sign)."""
    signs = {h: float(np.sign(float(lines[h]['b']))) for h in HALVES}
    r_low = (not np.isfinite(r)) or r < r_min
    differ = len(set(signs.values())) > 1
    why = []
    if r_low:
        why.append(f'r {r:.4f} under {r_min}')
    if differ:
        why.append(f"the halves' b differ in sign {signs}")
    return dict(stop=bool(r_low or differ), r=float(r), r_min=float(r_min), b_signs=signs, r_low=bool(r_low),
                signs_differ=bool(differ), why='; '.join(why) or 'neither: arm L runs')


def shape_lines(line: Mapping[str, float], mean_early: float, dose: float = DOSE) -> Dict[str, Dict[str, float]]:
    """(a, b) of each line arm L's route reads (OPEN_POINTS 'shapes'), with its mean fall at `mean_early` (the fit
    half's pairs' mean early value): 'neutral' (1, 0: the arm's record); 'line' (the line's own); 'scaling' (late = s x
    early, s set so that its mean fall (1 - s) x mean_early is the line's, (1 - a) x mean_early + b); 'subtraction'
    (late = early - c, c the line's mean fall); 'dose' (the line at `dose` times its fall: a' = 1 - dose (1 - a),
    b' = dose b)."""
    a, b, e = float(line['a']), float(line['b']), float(mean_early)
    if not e > 0:
        raise ValueError(f'mean early {e}: the scaling needs a positive mean')
    fall = (1 - a) * e + b
    out = dict(neutral=dict(a=1.0, b=0.0), line=dict(a=a, b=b), scaling=dict(a=1 - fall / e, b=0.0),
               subtraction=dict(a=1.0, b=fall), dose=dict(a=1 - dose * (1 - a), b=dose * b))
    for k, v in out.items():
        v['mean_fall'] = float((1 - v['a']) * e + v['b'])
    return out


def record_table(wt: pd.DataFrame, glomeruli: Sequence[str], odors: Sequence[str], units: str = UNIT) -> pd.DataFrame:
    """The record's dendrite table in the windows' unit (OPEN_POINTS 'record_table'): per glomerulus and odor the mean
    over every dendrite fly with the pair of its lab-window trial mean (E196's `dendrite_table`'s value where no fly
    reads a pair), on `glomeruli` x `odors`. RuntimeError where an entry is missing (the rank rule needs every one)."""
    lab = UNIT_COLUMNS[units][2]
    d = wt[wt.stage == 'pn_dendrite']
    rec = d.groupby(['unit', 'odor'])[lab].mean().unstack('odor')
    rec.index = [str(i) for i in rec.index]
    rec.columns = [str(c) for c in rec.columns]
    out = rec.reindex(index=list(glomeruli), columns=list(odors)).astype(float)
    miss = int((~np.isfinite(out.to_numpy())).sum())
    if miss:
        raise RuntimeError(f"the record's dendrite table lacks {miss} entries on {len(glomeruli)} x {len(odors)}")
    return out


def window_table(wt: pd.DataFrame, window: str, glomeruli: Sequence[str], odors: Sequence[str],
                 units: str = UNIT) -> pd.DataFrame:
    """A window's dendrite table (E196's rule, its `dendrite_table` in noise units): per glomerulus and odor the mean
    over the flies that read the pair of each fly's mean over its read repeats, the record's value (`record_table`)
    where no fly reads it; on `glomeruli` x `odors`."""
    if window not in ('early', 'late'):
        raise ValueError(f'{window=}')
    col = UNIT_COLUMNS[units][0 if window == 'early' else 1]
    out = record_table(wt, glomeruli, odors, units).copy()
    x = wt[(wt.stage == 'pn_dendrite') & wt.pair_read]
    win = x.groupby(['unit', 'odor'])[col].mean()
    for (g, o), v in win.items():
        if str(g) in out.index and str(o) in out.columns and np.isfinite(v):
            out.loc[str(g), str(o)] = float(v)
    return out


def sampling_table(wt: pd.DataFrame, flies: Sequence[str], glomeruli: Sequence[str], odors: Sequence[str]) -> dict:
    """Ruling 2's table, of record: why the windows sit above the record table. On the `glomeruli` x `odors` entries
    held by both kinds of fly (the rows of the dendrite `flies` with both of the entry's in-pulse samples, entry_early
    and entry_late, in noise units: an entry held by a fly that reads the pair, `pair_read`, and by one that does not),
    per kind of fly ('read', 'not_read') the mean over those entries of each entry's mean over its flies of the lab
    window ('lab'), the first and second in-pulse samples ('entry_early', 'entry_late') and the larger of the two
    ('larger', per fly). NaN where no entry is held by both."""
    d = wt[(wt.stage == 'pn_dendrite') & wt.fly.isin([str(f) for f in flies]) &
           wt.unit.isin([str(g) for g in glomeruli]) & wt.odor.isin([str(o) for o in odors])]
    d = d.dropna(subset=['entry_early', 'entry_late', 'lab']).assign(
        larger=lambda x: np.maximum(x.entry_early.to_numpy(dtype=float), x.entry_late.to_numpy(dtype=float)))
    kinds = d.groupby(['unit', 'odor']).pair_read.agg(n_read='sum', n='size')
    both = kinds[(kinds.n_read > 0) & (kinds.n_read < kinds.n)].index
    d = d.set_index(['unit', 'odor'])
    d = d[d.index.isin(both)].reset_index()
    cols = ('lab', 'entry_early', 'entry_late', 'larger')
    out = dict(n_entries=int(len(both)), units='noise',
               note=("on the entries held by both kinds of fly (rows with both of the entry's in-pulse samples): per "
                     "kind the mean over the entries of each entry's mean over its flies (ruling 2)"))
    for k, flag in (('read', True), ('not_read', False)):
        g = d[d.pair_read == flag]
        m = g.groupby(['unit', 'odor'])[list(cols)].mean()
        out[k] = {c: (float(m[c].mean()) if len(m) else float('nan')) for c in cols}
        out[k]['n_rows'] = int(len(g))
    return out


def ends_counts(x_lo: float, x_hi: float, levels: np.ndarray) -> dict:
    """How many `levels` lie below the curve's first point and above its last (the curve is flat there)."""
    v = np.asarray(levels, dtype=float).ravel()
    return dict(below=int((v < x_lo).sum()), above=int((v > x_hi).sum()), n=int(np.isfinite(v).sum()))


def e142_preview(glomeruli: Sequence[str]) -> Optional[dict]:
    """Information for OPEN_POINTS 'outside': on E142's saved tables of A1's PN rates (megamat_a1stage_imposed_<wiring>:
    the 28 glomeruli rank for rank, clipped, the others A1's own rates), how many of the other glomeruli's entries lie
    outside the 28's range. None where a table is not on hand. No model is run."""
    E196 = _E196()
    out = {}
    for w in WIRINGS:
        try:
            t = E196.e142_saved_table(f'megamat_a1stage_imposed_{w}')
        except (FileNotFoundError, OSError):
            return None
        t = t.copy()
        t.index = [str(i) for i in t.index]
        gl = [g for g in glomeruli if g in t.index]
        a, o = t.loc[gl].to_numpy(dtype=float), t.drop(index=gl).to_numpy(dtype=float)
        out[w] = dict(range_28=[float(np.nanmin(a)), float(np.nanmax(a))], n_other=int(o.size),
                      other_above=int((o > np.nanmax(a)).sum()), other_below=int((o < np.nanmin(a)).sum()),
                      rows_above=[g for g in t.drop(index=gl).index if (t.loc[g] > np.nanmax(a)).any()])
    return out


def step0(wt: Optional[pd.DataFrame] = None, flies: Optional[Mapping] = None,
          glomeruli: Optional[Sequence[str]] = None, odors: Optional[Sequence[str]] = None,
          preview: bool = True) -> dict:
    """Step 0's numbers from the window tables alone (no model): in the windows' unit (UNIT) and in dF/F beside, on
    the read pairs of E135's 28 glomeruli (ruling 7; `by_unit`), the line on the fit half, on the held-out half and on
    all flies, each fly's line, r of the lab's value against the windows' mean over every read pair; the stop rule (in
    UNIT; ruling 8); the shapes' lines (ruling 10); the same on every loader glomerulus beside (`all_glomeruli`, the
    draft's numbers, turning nothing); the record's table on the 28 and its range (the curve's points), the entries arm
    L's levels and arm T's windows put past its ends, and the windows' levels against the record's, with ruling 2's
    table of their sampling (`sampling_table`); the read list."""
    wt = window_tables() if wt is None else wt
    fl = dendrite_flies() if flies is None else dict(flies)
    gl = e135_glomeruli() if glomeruli is None else list(glomeruli)
    od = e135_odors() if odors is None else list(odors)

    def lines_on(glom: Optional[Sequence[str]]) -> dict:
        by = {}
        for u in UNIT_COLUMNS:
            allp = read_pairs(wt, fl['flies'], u, glom)
            lines = {}
            for h in HALVES:
                hp = read_pairs(wt, fl['halves'][h], u, glom)
                lines[h] = thirds_line(hp.early, hp.late)
            lines['all'] = thirds_line(allp.early, allp.late)
            per_fly = {f: thirds_line(g.early, g.late) for f, g in allp.groupby('fly') if len(g) >= 3}
            r = lab_vs_mean_r(allp)
            by[u] = dict(lines=lines, per_fly={f: dict(a=v['a'], b=v['b'], n=v['n']) for f, v in per_fly.items()},
                         slope_range=[min(v['a'] for v in per_fly.values()), max(v['a'] for v in per_fly.values())],
                         r=r, n_pairs=int(len(allp)), stop=stop_rule(r, lines))
        return by

    by_unit = lines_on(gl)
    by_all = lines_on(None)
    loader_gl = sorted(set(read_pairs(wt, fl['flies'])['glomerulus']))
    main = by_unit[UNIT]
    stop = main['stop']
    shapes = shape_lines(main['lines']['fit'], main['lines']['fit']['mean_early'])
    rec = record_table(wt, gl, od)
    x = rec.to_numpy(dtype=float).ravel()
    lo, hi = float(x.min()), float(x.max())
    ends_l = {}
    for k, v in shapes.items():
        e, l = line_levels(x, v['a'], v['b'])
        ends_l[k] = dict(early=ends_counts(lo, hi, e), late=ends_counts(lo, hi, l))
    ends_t, levels, tabs = {}, dict(record=float(x.mean())), {}
    for w in ('early', 'late'):
        tabs[w] = window_table(wt, w, gl, od)
        t = tabs[w].to_numpy(dtype=float).ravel()
        ends_t[w] = ends_counts(lo, hi, t)
        levels[w] = float(t.mean())
    repl = (tabs['early'] != rec).to_numpy() | (tabs['late'] != rec).to_numpy()
    rd_all = wt[(wt.stage == 'pn_dendrite') & wt.pair_read].groupby(['unit', 'odor'])[UNIT_COLUMNS[UNIT][2]].mean()
    rd = rd_all[rd_all.index.get_level_values('unit').isin(gl) & rd_all.index.get_level_values('odor').isin(od)]

    def pair_means(rp: pd.DataFrame) -> dict:
        return dict(lab=float(rp.lab.mean()), early=float(rp.early.mean()), late=float(rp.late.mean()),
                    windows_mean=float(((rp.early + rp.late) / 2).mean()), n=int(len(rp)))

    levels.update(
        n_replaced=int(repl.sum()),
        on_replaced={k: float(v.to_numpy(dtype=float)[repl].mean()) for k, v in dict(record=rec, **tabs).items()},
        read_pairs=pair_means(read_pairs(wt, fl['flies'], glomeruli=gl)),
        read_pairs_all_glomeruli=pair_means(read_pairs(wt, fl['flies'])),
        record_reading_flies_only=float(rd.mean()),
        record_reading_flies_only_all_glomeruli=float(rd_all.mean()),
        sampling=sampling_table(wt, fl['flies'], gl, od))
    rec_out = dict(
        units=UNIT, flies=fl, glomeruli=gl, odors=od, by_unit=by_unit,
        all_glomeruli=dict(glomeruli=loader_gl, by_unit=by_all,
                           note=("every loader glomerulus's read pairs (VA4 with E135's 28): the draft's numbers, "
                                 "beside, turning nothing (ruling 7)")),
        stop=stop, shapes=shapes,
        record_table=dict(sha256=_frame_sha(rec), range=[lo, hi], n=int(x.size), mean=float(x.mean())),
        ends=dict(arm_L_on_the_28=ends_l, arm_T_windows=ends_t,
                  note=("arm L's levels on E135's 28 glomeruli, whose own rates map back to the record's values rank "
                        "for rank (the same values, in the model's arrangement), and arm T's window tables, against "
                        "the record's range; past it the curve is flat")),
        levels=dict(levels, note=("each table's mean over E135's 28 x 17 entries, in the windows' unit; on the entries "
                                  "a window replaces; over the read pairs on the 28 (each fly's; every loader "
                                  "glomerulus beside); the mean over the 28 x 17 pairs of the reading flies' lab "
                                  "values (information); and ruling 2's table of the windows' sampling, of record")),
        windows_file=dict(path=str(windows_path()).replace(str(H.shared_dir()), '<shared>'),
                          sha256=_sha256_file(windows_path())),
        reads=planned_rows(stop=bool(stop['stop'])))
    if preview:
        rec_out['e142_preview'] = e142_preview(gl)
    return json.loads(json.dumps(_jsonable(rec_out)))


def part_step0(log=print) -> dict:
    """Step 0's numbers (`step0`) to results/.../step0.json. Reads the window tables and saved tables only."""
    rec = dict(step0(), host=_host(), time=_now(), commits=_commits())
    _write_json(results_dir() / 'step0.json', rec)
    m = rec['by_unit'][UNIT]
    log(f"E204 step 0 ({UNIT}, E135's 28): fit half a {m['lines']['fit']['a']:.4f} b {m['lines']['fit']['b']:.4f} "
        f"({m['lines']['fit']['n']} pairs); held a {m['lines']['held']['a']:.4f} b {m['lines']['held']['b']:.4f} "
        f"({m['lines']['held']['n']}); r {m['r']:.4f}; stop {rec['stop']['stop']} ({rec['stop']['why']}); "
        f"{len(rec['reads'])} reads")
    return rec


# ---------------------------------------------------------------------------
# the one curve and the arms' tables

def _tied_means(x: np.ndarray, y: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """(the unique values of sorted `x`, each one's `y`): the y they share where they are equal (exactly, as E135's
    rank_assign gives tied values one rate), else their mean."""
    starts = np.r_[0, np.nonzero(np.diff(x))[0] + 1]
    lo, hi = np.minimum.reduceat(y, starts), np.maximum.reduceat(y, starts)
    mean = np.add.reduceat(y, starts) / np.diff(np.r_[starts, len(x)])
    return x[starts], np.where(lo == hi, lo, mean)


class Curve:
    """The one curve of a base (OPEN_POINTS 'curve'): points (x, y), x the record's dendrite values in the windows'
    unit and y the base's own PN rates they were ranked onto; tied x share their y's mean (E135's `rank_assign` gives
    them one value); interpolated linearly between points (np.interp) and flat past the ends. `inverse` maps a rate
    inside [y first, y last] back to a dendrite value (tied y take their x's mean) and gives NaN outside."""

    def __init__(self, x: np.ndarray, y: np.ndarray):
        x, y = np.asarray(x, dtype=float).ravel(), np.asarray(y, dtype=float).ravel()
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok], y[ok]
        if len(x) < 2:
            raise ValueError('a curve needs two points')
        o = np.argsort(x, kind='stable')
        x, y = x[o], y[o]
        self.x, self.y = _tied_means(x, y)
        if np.any(np.diff(self.y) < 0):
            raise ValueError('the curve is not monotone: its rates fall where the dendrites rise')
        self._iy, self._ix = _tied_means(self.y, self.x)

    def __call__(self, v):
        a = np.asarray(v, dtype=float)
        out = np.interp(a, self.x, self.y)
        return np.where(np.isfinite(a), out, np.nan)

    def inverse(self, r):
        a = np.asarray(r, dtype=float)
        inside = np.isfinite(a) & (a >= self._iy[0]) & (a <= self._iy[-1])
        out = np.interp(a, self._iy, self._ix) if len(self._iy) > 1 else np.full(a.shape, self._ix[0])
        return np.where(inside, out, np.nan)

    @property
    def x_range(self) -> Tuple[float, float]:
        return float(self.x[0]), float(self.x[-1])

    @property
    def y_range(self) -> Tuple[float, float]:
        return float(self.y[0]), float(self.y[-1])

    def sha256(self) -> str:
        h = hashlib.sha256(np.ascontiguousarray(self.x, dtype='<f8').tobytes())
        h.update(np.ascontiguousarray(self.y, dtype='<f8').tobytes())
        return h.hexdigest()

    def record(self, points: bool = False) -> dict:
        """The curve's record; with `points` its points too ('x', 'y': saved with each record read, so that the score
        can compare the curves of arms T and L, ruling 4)."""
        rec = dict(n_points=int(len(self.x)), x_range=list(self.x_range), y_range=list(self.y_range),
                   sha256=self.sha256(), glomeruli=list(getattr(self, 'glomeruli', [])),
                   odors=list(getattr(self, 'odors', [])))
        if points:
            rec.update(x=[float(v) for v in self.x], y=[float(v) for v in self.y])
        return rec

    @classmethod
    def from_record(cls, rec: Mapping) -> 'Curve':
        """The curve from a record with its points (`record(points=True)`). KeyError where they were not saved."""
        return cls(np.asarray(rec['x'], dtype=float), np.asarray(rec['y'], dtype=float))


def curve_difference(a: Curve, b: Curve) -> float:
    """The largest |a - b| (Hz) over both curves' points (each curve flat past its ends)."""
    xs = np.union1d(a.x, b.x)
    return float(np.max(np.abs(a(xs) - b(xs))))


def curve_from(record: pd.DataFrame, own: pd.DataFrame, glomeruli: Sequence[str]) -> Curve:
    """The one curve from the record's table (`record_table`) and the base's own PN rates (glomeruli x odors, 'preset'
    reading) on `glomeruli` (those in both) and the record's odors the rates have: E135's `rank_assign` of the record
    onto the own rates there (exactly the own rates in the record's arrangement), kept as a `Curve`. RuntimeError where
    the two hold different numbers of finite entries (the rank rule needs them equal)."""
    E135 = _E135()
    gl = [g for g in glomeruli if g in record.index and g in own.index]
    od = [o for o in record.columns if o in own.columns]
    den = record.loc[gl, od].astype(float)
    ref = own.loc[gl, od].to_numpy(dtype=float).ravel()
    if int(np.isfinite(den.to_numpy()).sum()) != int(np.isfinite(ref).sum()):
        raise RuntimeError('the record and the own rates hold different numbers of entries')
    mapped = E135.rank_assign(den, ref)
    c = Curve(den.to_numpy().ravel(), mapped.to_numpy().ravel())
    c.glomeruli, c.odors = gl, od
    return c


def arm_t_table(curve: Curve, table: pd.DataFrame, own: pd.DataFrame, glomeruli: Sequence[str],
                bounds: Tuple[pd.DataFrame, pd.DataFrame]) -> Tuple[pd.DataFrame, dict]:
    """Arm T's table of PN rates ('preset' reading): on `glomeruli` and the curve's odors a dendrite table (the
    record's or a window's) through the curve, every other entry the base's own rate; then held inside each PN's
    reachable rates as E135's arms are (`clip_table` at E135's CLIP_POLICY and margin, ruling 7), so the record's table
    is E135's rank-for-rank table entry for entry. Returns (the table, its record: the entries past the curve's ends,
    the clip's record, the set glomeruli and odors)."""
    E135 = _E135()
    gl = [g for g in glomeruli if g in own.index and g in table.index]
    od = [o for o in curve.odors if o in table.columns and o in own.columns]
    v = table.loc[gl, od].to_numpy(dtype=float)
    if not np.isfinite(v).all():
        raise RuntimeError('the dendrite table lacks entries on the set glomeruli and odors')
    out = own.copy().astype(float)
    out.loc[gl, od] = curve(v)
    out, crec = E135.clip_table(out, bounds, gl, od, E135.CLIP_POLICY)
    lo, hi = curve.x_range
    return out, dict(set_glomeruli=gl, set_odors=od, past_ends=ends_counts(lo, hi, v), clip=crec)


def line_levels(m: np.ndarray, a: float, b: float) -> Tuple[np.ndarray, np.ndarray]:
    """Early and late levels whose mean is `m`, with late = a x early - b (OPEN_POINTS 'levels'): early = (2 m + b) /
    (1 + a), late = a x early - b. The neutral line (1, 0) returns `m` in both."""
    m = np.asarray(m, dtype=float)
    e = (2 * m + float(b)) / (1 + float(a))
    return e, float(a) * e - float(b)


def arm_l_table(curve: Curve, own: pd.DataFrame, a: float, b: float, window: str,
                bounds: Tuple[pd.DataFrame, pd.DataFrame]) -> Tuple[pd.DataFrame, dict]:
    """Arm L's table of a window ('record', 'early' or 'late'; 'preset' reading) on every glomerulus and odor of the
    base's own rates `own`: each own rate mapped back through the curve (`Curve.inverse`) as the windows' mean m, the
    window's level of the line (a, b) (`line_levels`; 'record' m itself) through the curve; an own rate outside the
    curve's range keeps the base's own rate in both windows (OPEN_POINTS 'outside'); an entry within OWN_TOL_HZ of its
    own rate is set to it and is not clipped, every other entry is held inside the PN's reachable rates by E135's
    `clip_table` (OPEN_POINTS 'clip'). Returns (the table, its record)."""
    E135 = _E135()
    if window not in WINDOWS:
        raise ValueError(f'{window=}')
    R = own.to_numpy(dtype=float)
    m = curve.inverse(R)
    inside = np.isfinite(m)
    e, l = line_levels(m, a, b)
    lv = m if window == 'record' else (e if window == 'early' else l)
    T = np.where(inside, curve(np.where(inside, lv, 0.0)), R)
    same = np.abs(T - R) <= OWN_TOL_HZ
    T = np.where(same, R, T)
    out = pd.DataFrame(T, index=own.index, columns=own.columns)
    moved = pd.DataFrame(np.where(same, np.nan, T), index=own.index, columns=own.columns)
    gl, od = [str(g) for g in own.index], [str(o) for o in own.columns]
    mv, crec = E135.clip_table(moved, bounds, gl, od, E135.CLIP_POLICY)
    out = out.where(~np.isfinite(mv.to_numpy()), mv)
    lo, hi = curve.x_range
    rt = np.where(inside, curve(np.where(inside, m, 0.0)), R)
    return out, dict(window=window, a=float(a), b=float(b), n=int(R.size), n_outside=int((~inside).sum()),
                     outside=[dict(glomerulus=gl[i], odor=od[j], rate=float(R[i, j]))
                              for i, j in zip(*np.nonzero(~inside))],
                     n_at_own=int(same.sum()), past_ends=ends_counts(lo, hi, lv[inside]), clip=crec,
                     roundtrip_max_abs_hz=float(np.max(np.abs(rt - R))) if R.size else 0.0)


# ---------------------------------------------------------------------------
# the read list and the lock's gate

def read_tag(arm: str, base: str, window: str, wiring: str) -> str:
    """'<arm>_<base>_<window>_megamat_<wiring>'."""
    return f'{arm}_{base}_{window}_megamat_{wiring}'


def record_arm(arm: str) -> str:
    """The arm whose record read an arm's windows are read against: arm L's for the shapes, else its own."""
    return 'L' if arm in SHAPES else arm


def planned_rows(stop: bool = False) -> List[dict]:
    """The read list in order (the entry's Design): Part I's identities, per wiring arm T's record read and arm L's
    neutral line at each base (6); step 1's arms, per wiring arm T at the fitted model and arm L at both bases, early
    and late (12); step 2's shapes at the fitted model, per wiring the scaling, the subtraction and the dose, early and
    late (12). With `stop` (step 0's stop rule) arm L and the shapes are not run: arm T's 6 reads alone, as a lead."""
    rows = []
    for w in WIRINGS:
        for a in ARMS:
            if a['step'] != '1' or (stop and a['arm'] != 'T'):
                continue
            rows.append(dict(part='I', arm=a['arm'], base=a['base'], route=a['route'],
                             line=None if a['route'] == 'e142' else 'neutral', window='record', wiring=w,
                             kind='identity'))
    for step in ('1', '2'):
        for w in WIRINGS:
            for a in ARMS:
                if a['step'] != step or (stop and a['arm'] != 'T'):
                    continue
                for win in ('early', 'late'):
                    rows.append(dict(part=step, arm=a['arm'], base=a['base'], route=a['route'], line=a['line'],
                                     window=win, wiring=w, kind='read'))
    for i, r in enumerate(rows):
        r['tag'] = read_tag(r['arm'], r['base'], r['window'], r['wiring'])
        r['record_tag'] = read_tag(record_arm(r['arm']), r['base'], 'record', r['wiring'])
        r['panel'] = PANEL
        r['order'] = i
    if len(rows) > READ_CAP:
        raise RuntimeError(f'{len(rows)} reads planned, the budget is {READ_CAP}')
    return rows


def a1_rows() -> List[dict]:
    """Amendment a1's two route reads (P3 (ii); its spec's item 4), after the lock's 30: part 'I', arm 'T', base 'A1',
    route 'e142', window 'route', kind 'identity', on the hemibrain's wiring and M1, tags T_A1_route_megamat_<wiring>,
    each its own record_tag, orders 30 and 31; the keys in the lock's rows' order (read_list.csv's columns)."""
    rows = []
    for i, w in enumerate(WIRINGS):
        tag = read_tag('T', 'A1', ROUTE_WINDOW, w)
        rows.append(dict(part='I', arm='T', base='A1', route='e142', line=None, window=ROUTE_WINDOW, wiring=w,
                         kind='identity', tag=tag, record_tag=tag, panel=PANEL, order=30 + i))
    return rows


def listed_reads(lock: Mapping) -> List[dict]:
    """The reads a lock lists: its own (`planned_rows`' as locked), and under amendment a1 a1's two route reads
    (`a1_rows`) after them. RuntimeError past the budget (READ_CAP), or where a tag or an order repeats."""
    rows = [dict(r) for r in lock['reads']]
    if A1_KEY in lock:
        rows += a1_rows()
    if len(rows) > READ_CAP:
        raise RuntimeError(f'{len(rows)} reads listed, the budget is {READ_CAP}')
    if len({str(r['tag']) for r in rows}) != len(rows) or len({int(r['order']) for r in rows}) != len(rows):
        raise RuntimeError('a listed tag or order repeats')
    return rows


class LockNotFinal(PermissionError):
    """A model read ran before the committed lock is final."""


def amendments_of(lock: Mapping) -> List[str]:
    """The lock's amendments' keys in their order ('amendment_<id>')."""
    return [str(k) for k in lock if str(k).startswith(AMENDMENT_PREFIX)]


def as_locked_body(lock: Mapping) -> dict:
    """The lock as locked: every entry but its amendments, in its order."""
    return {k: v for k, v in lock.items() if not str(k).startswith(AMENDMENT_PREFIX)}


def lock_text(lock: Mapping) -> str:
    """A lock's text as written (`part_lock`'s and E190's `_lock_text`: JSON, indent 1, ASCII, a closing newline)."""
    return json.dumps(lock, indent=1) + '\n'


def lock_id(lock: Mapping) -> str:
    """The sha256 a record made under a lock carries (identity.json's and classes.json's 'lock_sha256', the reads'
    rows under an amendment): as locked the lock's own 'sha256' (`lock_sha`); amended, the amended file's sha256 (its
    text, `lock_text`, which `require_lock_final` holds to be the committed file's bytes). The lock's own 'sha256' stays
    the as-locked lock's under an amendment, so it cannot tell the two apart."""
    if not amendments_of(lock):
        return str(lock.get('sha256'))
    return hashlib.sha256(lock_text(lock).encode()).hexdigest()


def require_lock_final(lock: Optional[Mapping] = None) -> dict:
    """The committed lock, final ('status' 'locked', its sha256 its contents', committed with no uncommitted change and
    the same bytes as the shared copy results/.../lock.json). LockNotFinal otherwise: every model read is refused under
    a draft. A lock given as a mapping is checked for its status and sha256 only (and its amendments' previous lock).

    An amended lock (amendment a1's spec, item 3) is accepted: its entries without the amendments ('amendment_<id>')
    must still hash to the lock's own sha256, each amendment's writing must name that sha256 as its previous lock, and
    the committed file must be the as-locked lock's text with the amendments appended, every earlier entry byte for
    byte (E190's `amended_from`), and its canonical text (`lock_text`), so that its sha256 is `lock_id`'s."""
    given = lock is not None
    text = None
    if given:
        lock = dict(lock)
    else:
        text = LOCK_COPY.read_text() if LOCK_COPY.exists() else ''
        lock = json.loads(text) if text else {}
    if lock.get('status') != 'locked':
        raise LockNotFinal(f"{LOCK_COPY.name} is not final (status {lock.get('status')!r}): its open points await a "
                           "planner's ruling, and no model read is made before the lock")
    body = as_locked_body(lock)
    if lock.get('sha256') != lock_sha(body):
        raise LockNotFinal("the lock's sha256 does not match its contents")
    amended = amendments_of(lock)
    for k in amended:
        prev = ((lock[k] or {}).get('writing') or {}).get('previous_lock_sha256')
        if prev != lock.get('sha256'):
            raise LockNotFinal(f"{k} was not written over this lock (its previous lock {prev}, the lock "
                               f"{lock.get('sha256')})")
    if not given:
        if amended and (text != lock_text(lock) or not _E190().amended_from(text, lock_text(body))):
            raise LockNotFinal(f'{LOCK_COPY.name} is not the lock as locked with its amendments appended, every '
                               'earlier entry byte for byte')
        if not _E196()._committed(LOCK_COPY):
            raise LockNotFinal(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
        shared = results_dir() / LOCK_NAME
        if not shared.exists() or shared.read_bytes() != LOCK_COPY.read_bytes():
            raise LockNotFinal(f'{shared} differs from the committed {LOCK_COPY.name}')
    return lock


def lock_line(lock: Mapping, line: str) -> Tuple[float, float]:
    """(a, b) of a line in the lock's step 0 ('neutral', 'line' or a shape)."""
    v = lock['step0']['shapes'][line]
    return float(v['a']), float(v['b'])


# ---------------------------------------------------------------------------
# the reads

def base_stage(built) -> Tuple[object, dict]:
    """A built model's PN stage as E135's port reads it (E135's `family_stage` on a Built: `PNStage.from_mp` with the
    build's glomeruli and odor labels in olfsysm's order), its input checked against the build's and the port against
    olfsysm's own layers (`check_identity`, on the build's variables). Returns (the stage, its record)."""
    E135 = _E135()
    mp, rv, _ = built.vars()
    names = E135.olfsysm_odor_names(built)
    gl = [str(g) for g in built.glomeruli]
    stage = E135.PNStage.from_mp(mp, gl, names)
    want = built.orn.copy()
    want.columns = E135.odor_labels(built.orn.columns)
    want.index = [str(i) for i in want.index]
    want = want.reindex(index=gl, columns=names).fillna(0.0)
    if not np.allclose(stage.delta.to_numpy(), want.to_numpy(dtype=float), atol=1e-12):
        raise RuntimeError("olfsysm's delta is not the build's input on its glomeruli")
    ident = stage.check_identity(mp, rv)
    return stage, dict(port=ident, pn_inhadd=float(stage.sp.pn_inhadd), pn_inhsc=float(stage.sp.pn_inhsc))


class _PatchedPN:
    """A context in which E134's `build_family` builds megamat with olfsysm's `pn_rates` beside the base's own kwargs
    (as E196's `_PatchedInput` gives an input), so that E196 step 2's read path builds the base's model with the arm's
    table and every other part as it is."""

    def __init__(self, pn_rates: pd.DataFrame):
        self.pn_rates = pn_rates

    def __enter__(self):
        from experiments import E134_population_baseline as B
        self.B, self.orig = B, B.build_family
        orig, rates = self.orig, self.pn_rates

        def build_family(label, panel, params=None, orn=None, extra_kws=None):
            if panel == PANEL:
                extra_kws = dict(extra_kws or {}, pn_rates=rates)
            return orig(label, panel, params, orn=orn, extra_kws=extra_kws)

        B.build_family = build_family
        return self

    def __exit__(self, *exc):
        self.B.build_family = self.orig
        return False


def route_record(glomeruli: Sequence[str], odors: Sequence[str]) -> pd.DataFrame:
    """The route read's record (amendment a1, P3 (ii)): E196's `imposed_dendrites('record')`, E135's dendrite_means in
    its fit units (the flies' mean of the loader's dendrite table in trial-noise units: E142's own record, the one
    E196's imposed identity read was given), on `glomeruli` x `odors` (the stage's). RuntimeError where an entry is
    missing."""
    t = _E196().imposed_dendrites('record').copy()
    t.index = [str(i) for i in t.index]
    t.columns = [str(c) for c in t.columns]
    out = t.reindex(index=[str(g) for g in glomeruli], columns=[str(o) for o in odors]).astype(float)
    miss = int((~np.isfinite(out.to_numpy())).sum())
    if miss:
        raise RuntimeError(f"E135's record lacks {miss} entries on {len(glomeruli)} x {len(odors)}")
    return out


def run_t(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """A read of arm T (E196's imposed arm's route, `run_imposed`, with the one curve in place of its rank for rank):
    E142's main arm on A1's own PN stage on the row's wiring at the parameters of E142's saved run there (E196's
    `e142_saved`: params and params_off, no new hold), on the megamat input of record, its PN stage given the row's
    dendrite table (the record's, `record_table`, or a window's, `window_table`) through the curve (`curve_from` on the
    stage's own rates, `arm_t_table`) by route 1's pn_rates on E135's 28 glomeruli, A1's normalization (E196's
    `imposed_kws`); built and run with every stage (E135's `_build` and `_run`), its PN rates checked against the table
    (E135's `run_pn_check`, strict, and `imposed_run_check`). A1's point must still be E142's saved run's. The record
    row is Part I's first identity: its table must equal E135's rank-for-rank table (`arm_table` 'imposed') of the
    record's table entry for entry (RuntimeError otherwise, before any simulation); its record carries the curve's
    points (`Curve.record(points=True)`, in the run's info). Refused before the lock is final.

    The route row (window 'route', amendment a1's route read, P3 (ii); its spec's item 5; refused unless the lock holds
    a1): the record is E196's `imposed_dendrites('record')` (E135's dendrite_means in its fit units, the record E142's
    and E196's runs were given) on the stage's glomeruli and odors, the curve and the table by `curve_from` and
    `arm_t_table` as for the other rows. Before any simulation its table is checked against E135's rank-for-rank table
    of that record (`arm_table` 'imposed', exact) and against E142's saved table of the wiring's run
    (`E196.e142_saved_table`, within E196's IMPOSED_TABLE_TOL_HZ, 1e-9 Hz); a table that fails either is a verdict,
    returned without a simulation ('simulated' False, no run, no build). Otherwise it is run as the other rows are, and
    its spike counts and responses are compared with E142's saved run ('differ_from_e142', as for every row); a run
    that differs is not refused here, since Part I under a1 reads it (`part_identity`). E142's saved table (parquet) is
    read before E135's dendrite means, in E196's `run_imposed`'s order. The rows 'record', 'early' and 'late' are built
    as before a1, byte for byte (their tables, curves and records)."""
    from experiments import E195_apl_drive_stages as E195
    lock = require_lock_final(lock)
    E196 = _E196()
    E142 = E196._E142()
    E135 = E142._e135()
    t0 = time.time()
    base, wiring, window = str(row['base']), str(row['wiring']), str(row['window'])
    if str(row['arm']) != 'T' or base != 'A1':
        raise ValueError(f"arm T is A1's, not {row['arm']} at {base}")
    route = window == ROUTE_WINDOW
    if route and A1_KEY not in lock:
        raise LockNotFinal(f"{row['tag']}: the route read is amendment a1's, and the lock does not hold a1")
    arm = E196.e142_arm()
    saved = E196.e142_saved(wiring)
    info = dict(saved.info or {})
    pt = dict(info['a1_point'])
    if not E196._same_point(pt, E142.a1_point()):
        raise RuntimeError(f"A1's classed point is no longer the one of E142's {saved.tag}: {pt['z']}")
    saved_table = E196.e142_saved_table(saved.tag) if route else None
    ctx = E142.Step1(f'E204-{_host()}', a1=dict(info['a1']), identity=False, a1pt=pt)
    stage, srec = ctx.stage(arm.panel, wiring, arm.pn_stage)
    gl = [g for g in ctx.glomeruli if g in stage.glomeruli]
    od = [o for o in e135_odors() if o in stage.odors]
    if route:
        rec_tab = route_record(gl, od)
    else:
        wt = window_tables()
        rec_tab = record_table(wt, gl, od)
    own = stage.run(reading='preset')
    bounds = stage.rate_bounds()
    curve = curve_from(rec_tab, own, gl)
    den = rec_tab if window in ('record', ROUTE_WINDOW) else window_table(wt, window, gl, od)
    table, trec = arm_t_table(curve, den, own, gl, bounds)
    ident = None
    if window in ('record', ROUTE_WINDOW):
        ref, _, _ = E135.arm_table(E135.Arm(arm.panel, arm.table), stage, rec_tab, ctx.glomeruli,
                                   seed=E135.arm_seed(wiring), bounds=bounds)
        n = E196.table_differ(table, ref)
        ident = dict(table_differ_from_rank=n, table_max_abs_diff_from_rank=E196.table_max_abs_diff(table, ref))
        if n != 0 and not route:
            raise RuntimeError(f"{row['tag']}: the record's table through the curve is not E135's rank-for-rank table "
                               f"({n} entries differ)")
    if route:
        n142 = E196.table_differ(table, saved_table, tol=E196.IMPOSED_TABLE_TOL_HZ)
        ident.update(table_differ_from_e142=n142,
                     table_max_abs_diff_from_e142=E196.table_max_abs_diff(table, saved_table),
                     table_tol_hz=E196.IMPOSED_TABLE_TOL_HZ, e142_table=f'{saved.tag}_pn_table.parquet')
        if ident['table_differ_from_rank'] != 0 or n142 != 0:
            rec = dict(arm='T', route="E142's main arm on A1's own PN stage at its saved run's parameters (E196's "
                       "imposed arm)", e142_run=saved.tag, window=window, units='trial-noise (E135 FIT_UNITS)',
                       dendrites=ROUTE_DENDRITES, dendrites_sha256=_frame_sha(den), table_sha256=_frame_sha(table),
                       curve=curve.record(points=True), record_sha256=_frame_sha(rec_tab), identity=ident,
                       set_glomeruli=gl, set_odors=list(trec['set_odors']), past_ends=trec['past_ends'],
                       clip=trec['clip'], a1_point=pt, pn_inhadd=srec.get('pn_inhadd'),
                       pn_inhsc=srec.get('pn_inhsc'), port_identity=srec.get('port'), simulated=False,
                       verdict=("the route's table is not E135's rank-for-rank table of E135's record, or not E142's "
                                "saved table within 1e-9 Hz: a verdict, made without a simulation (P3, P6)"),
                       differ_from_e142=dict(on=None, off=None))
            return dict(out=None, built=None, params={k: float(v) for k, v in info['params'].items()},
                        params_off={k: float(v) for k, v in info['params_off'].items()}, start_run=saved,
                        differ_from_start=dict(on=None, off=None), table=table, arm=rec,
                        seconds=round(time.time() - t0, 1), peak_rss_gb=E195.M._e187()._peak_rss_gb())
    set_od = list(trec['set_odors'])
    kw, _ = E135.arm_input(stage, table, gl, 1, set_odors=set_od)
    orn = E135.panel_orn(arm.panel)
    kws = E196.imposed_kws(wiring, pt, dict(pn_rates=E135.input_columns(kw['extra_kws']['pn_rates'], orn)))
    params = {k: float(v) for k, v in info['params'].items()}
    params_off = {k: float(v) for k, v in info['params_off'].items()}
    built = E135._build(arm.panel, wiring, params, None, kws)
    out = E135._run(arm.panel, wiring, built, params, params_off)
    pn = E135.run_pn_check(built, stage, table, gl, set_od, tol=E135.ROUTE1_TOL_HZ, strict=True)
    imp = E135.imposed_run_check(table, E135.e134_pn_rates(out['on']), gl, set_od)
    differ = {}
    for c in ('on', 'off'):
        d = [E142._n_differ(out[c][k], saved.conditions[c][k]) for k in ('spike_counts', 'responses')]
        differ[c] = -1 if min(d) < 0 else int(sum(d))
    rec = dict(arm='T', route="E142's main arm on A1's own PN stage at its saved run's parameters (E196's imposed arm)",
               e142_run=saved.tag, window=window, units=UNIT,
               dendrites=("the record's table (record_table)" if window == 'record' else f"window_table('{window}')"),
               dendrites_sha256=_frame_sha(den), table_sha256=_frame_sha(table),
               curve=curve.record(points=window == 'record'),
               record_sha256=_frame_sha(rec_tab), identity=ident, set_glomeruli=gl, set_odors=set_od,
               past_ends=trec['past_ends'], clip=trec['clip'], pn_check=pn, imposed_check=imp, a1_point=pt,
               pn_inhadd=srec.get('pn_inhadd'), pn_inhsc=srec.get('pn_inhsc'), port_identity=srec.get('port'),
               differ_from_e142=differ)
    if route:
        rec.update(units='trial-noise (E135 FIT_UNITS)', dendrites=ROUTE_DENDRITES, curve=curve.record(points=True),
                   simulated=True)
    return dict(out=out, built=built, params=params, params_off=params_off, start_run=saved, differ_from_start=differ,
                table=table, arm=rec, seconds=round(time.time() - t0, 1), peak_rss_gb=E195.M._e187()._peak_rss_gb())


def run_l(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """A read of arm L or a shape (E196 step 2's read path, its `run_read`, with olfsysm's pn_rates): the base's start
    on megamat and the wiring (E195's `start_of`: its saved megamat parameters, no new hold), E191's `build_context`
    under one APL with the base's four unscaled APL weights (E183's `base_weights`), built once for its PN stage
    (`base_stage`: the base's own PN rates and reachable rates) and once more with the arm's table (`arm_l_table` on
    the one curve, `curve_from`, at the lock's line for the row, `lock_line`) as pn_rates on every glomerulus and odor
    (`_PatchedPN`), both conditions run at the start's APL-on and APL-off parameters with every stage saved (E134's
    `run_stages`), its PN rates checked against the table (E135's `run_pn_check`, strict). The neutral line's read is
    compared with the base's saved run ('differ_from_start'; where it differs, the record read is the arm's reference,
    named in Part I); its record carries the curve's points (`Curve.record(points=True)`, in the run's info). Refused
    before the lock is final."""
    from experiments import E134_population_baseline as B
    from experiments import E195_apl_drive_stages as E195
    lock = require_lock_final(lock)
    E135 = _E135()
    M_ = E195.M
    t0 = time.time()
    base, wiring, window, line = str(row['base']), str(row['wiring']), str(row['window']), str(row['line'])
    if (window == 'record') != (line == 'neutral'):
        raise ValueError(f"{row['tag']}: the record read is the neutral line's, and only it")
    a, b = lock_line(lock, line)
    with M_._family_module():
        p_base, start = E195.start_of(base, wiring, PANEL)
    poff = dict((start.info or {}).get('params_off') or dict(p_base, **M_._e161().APL_OFF))
    bw, W = M_._e183().base_weights(base, wiring)
    built0, _, _ = E195.N.build_context(base, wiring, PANEL, p_base, bw, W)
    stage, srec = base_stage(built0)
    del built0
    gc.collect()
    own = stage.run(reading='preset')
    bounds = stage.rate_bounds()
    gl = [g for g in e135_glomeruli() if g in stage.glomeruli]
    od = [o for o in e135_odors() if o in stage.odors]
    wt = window_tables()
    rec_tab = record_table(wt, gl, od)
    curve = curve_from(rec_tab, own, gl)
    table, trec = arm_l_table(curve, own, a, b, window, bounds)
    orn = B.panel_input(PANEL)
    pn_rates = E135.input_columns(E135.route1_pn_rates(table, stage.glomeruli), orn)
    with _PatchedPN(pn_rates):
        built, _, _ = E195.N.build_context(base, wiring, PANEL, p_base, bw, W)
    out = B.run_stages(B.Point(PANEL, 'held', wiring), built, p_base, poff)
    pn = E135.run_pn_check(built, stage, table, stage.glomeruli, None, tol=E135.ROUTE1_TOL_HZ, strict=True)
    differ = {c: int(B._differ(out[c]['spike_counts'], start.conditions[c]['spike_counts']) +
                     B._differ(out[c]['responses'], start.conditions[c]['responses'])) for c in ('on', 'off')}
    rec = dict(arm=str(row['arm']), route="E196 step 2's read path at the base's saved megamat parameters, pn_rates "
               "on every glomerulus", base=base, line=line, a=a, b=b, window=window, units=UNIT,
               start_run=start.tag, table_sha256=_frame_sha(table), own_sha256=_frame_sha(own),
               curve=curve.record(points=window == 'record'),
               record_sha256=_frame_sha(rec_tab), n_outside=trec['n_outside'], outside=trec['outside'],
               n_at_own=trec['n_at_own'], past_ends=trec['past_ends'], clip=trec['clip'],
               roundtrip_max_abs_hz=trec['roundtrip_max_abs_hz'], pn_check=pn, stage=srec, differ_from_start=differ)
    return dict(out=out, built=built, params=p_base, params_off=poff, start_run=start, differ_from_start=differ,
                table=table, arm=rec, seconds=round(time.time() - t0, 1), peak_rss_gb=M_._e187()._peak_rss_gb())


def run_row(row: Mapping, lock: Optional[Mapping] = None) -> dict:
    """A read by its route: arm T's (`run_t`) or arm L's and the shapes' (`run_l`)."""
    return run_t(row, lock) if str(row['route']) == 'e142' else run_l(row, lock)


def reads_table() -> pd.DataFrame:
    fs = sorted(results_dir().glob('reads_*.csv'))
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat([pd.read_csv(f, float_precision='round_trip') for f in fs], ignore_index=True)


def read_list() -> pd.DataFrame:
    p = results_dir() / 'read_list.csv'
    return pd.read_csv(p) if p.exists() else pd.DataFrame(columns=['tag', 'order'])


def save_read(row: Mapping, rr: Mapping, lane: str, lock: Optional[Mapping] = None) -> dict:
    """A read's run in read_dirs with its table of PN rates (E135's `save_point`: <tag>_pn_table.parquet and
    stage_readings' step-3 layout), its row in reads_<host>_<lane>.csv and its provenance (H.model_provenance and the
    arm's record) in provenance_read_<host>_<lane>.json.

    Under amendment a1: a route row (window 'route') also carries its table's checks ('table_differ_from_e142',
    'table_max_abs_diff_from_e142') and 'simulated'; a route read whose table failed (no run, `run_t`) saves its table
    (<tag>_pn_table.parquet) and its record (<tag>_verdict.json) in the first read folder, with no response rate and
    no entries differing. Every row read under an amended lock (`lock`) carries the amended file's sha256
    ('lock_sha256', `lock_id`), in its provenance too. Rows read under the lock as locked are written as before."""
    from experiments import E136_stage_population_fit as F
    tag = str(row['tag'])
    built = rr['built']
    arm = rr['arm']
    simulated = rr.get('out') is not None
    hold = (f"none: the parameters of E142's saved run {rr['start_run'].tag}" if row['route'] == 'e142' else
            "none: the base's saved megamat parameters")
    info = _jsonable(dict(model=str(row['base']), reading='read', experiment=EXPERIMENT, tag=tag, arm=row['arm'],
                          part=str(row['part']), line=row.get('line'), wiring=row['wiring'], panel=PANEL,
                          window=row['window'], route=row['route'], params=rr['params'], params_off=rr['params_off'],
                          start_run=rr['start_run'].tag, host=_host(), lane=lane, time=_now(), hold=hold,
                          arm_record=arm))
    amended = lock is not None and bool(amendments_of(lock))
    if amended:
        info['lock_sha256'] = lock_id(lock)
    if simulated:
        _E135().save_point(tag, rr['out'], built, info, rr['table'], dirs=read_dirs())
    else:
        d = read_dirs()[0]
        rr['table'].to_parquet(d / f'{tag}_pn_table.parquet')
        _write_json(d / f'{tag}_verdict.json', info)
    clip = arm.get('clip') or {}
    ends = arm.get('past_ends') or {}
    rec = dict(tag=tag, part=str(row['part']), arm=row['arm'], base=row['base'], line=row.get('line'),
               window=row['window'], wiring=row['wiring'], kind=row['kind'], route=row['route'],
               **{f'differ_{c}': v for c, v in rr['differ_from_start'].items()},
               **{f'rate_{c}': (float((rr['out'][c]['responses'].to_numpy(dtype=float) > 0.5).mean()) if simulated
                                else float('nan'))
                  for c in ('on', 'off')},
               curve_sha256=arm['curve']['sha256'], curve_points_saved='x' in arm['curve'],
               table_sha256=arm['table_sha256'], clip_n_clipped=clip.get('n_clipped'), n_outside=arm.get('n_outside'),
               past_ends_below=ends.get('below'), past_ends_above=ends.get('above'), past_ends_n=ends.get('n'),
               n_at_own=arm.get('n_at_own'),
               table_differ_from_rank=(arm.get('identity') or {}).get('table_differ_from_rank'),
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               **_commits())
    if str(row['window']) == ROUTE_WINDOW:
        ident = arm.get('identity') or {}
        rec.update(table_differ_from_e142=ident.get('table_differ_from_e142'),
                   table_max_abs_diff_from_e142=ident.get('table_max_abs_diff_from_e142'), simulated=simulated)
    if amended:
        rec['lock_sha256'] = lock_id(lock)
    F._append_row(results_dir() / f'reads_{_host()}_{lane}.csv', rec)
    pp = results_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(pp) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(params=rr['params'], params_off=rr['params_off'],
                               model=H.model_provenance(**({'orn_deltas': built.orn} if built is not None else {})),
                               arm=_jsonable(arm))
    if amended:
        prov['points'][tag]['lock_sha256'] = lock_id(lock)
    _write_json(pp, prov)
    return rec


def part_plan(log=print) -> pd.DataFrame:
    """Writes read_list.csv from the final lock's read list (`listed_reads`: under amendment a1 its two route reads
    after the lock's 30; no simulation). Refused before the lock is final."""
    lock = require_lock_final()
    rl = pd.DataFrame(listed_reads(lock))
    _write_csv(rl, 'read_list.csv')
    log(f'E204 read list: {len(rl)} reads (stop rule {lock["step0"]["stop"]["stop"]}'
        f'{"; amendment a1" if A1_KEY in lock else ""})')
    return rl


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open)."""
    rl = read_list()
    done = set(reads_table()['tag'].astype(str))
    cl = results_dir() / 'claims'
    rl['state'] = ['done' if t in done else 'claimed' if (cl / str(t)).exists() else 'open' for t in rl.tag]
    log(rl[['order', 'tag', 'kind', 'state']].to_string(index=False))
    return rl


def identity_state(lock: Optional[Mapping] = None, rec: Optional[Mapping] = None):
    """Part I's verdict as identity.json (or `rec`) holds it: True (passed), False (failed: (z)) or None (not yet
    written). Under amendment a1 (`lock` holding it; its spec's item 8) only a record made under the amended lock
    (its 'lock_sha256' the amended lock's, `lock_id`) with 'amendment' 'a1' is a verdict; any other record (the
    as-locked one among them) and one that waits for a planner ('ok' None) give WAITS, and open nothing."""
    if rec is None:
        p = results_dir() / 'identity.json'
        if not p.exists():
            return None
        rec = _read_json(p)
    if lock is None or A1_KEY not in lock:
        return bool(rec.get('ok'))
    if rec.get('amendment') != A1_ID or rec.get('lock_sha256') != lock_id(lock) or rec.get('ok') is None:
        return WAITS
    return bool(rec['ok'])


def part_read(lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print, wait_s: float = WAIT_S,
              wait_max_s: float = WAIT_MAX_S) -> int:
    """A lane of the read list in its order (E196's `part_read`: claims by mkdir of results/.../claims/<tag>/, skipping
    what is done or claimed elsewhere; `reverse` from the other end; exit EXIT_RESTART once the memory passes
    `max_rss_gb` after a read). Part I's identities run first; steps 1 and 2 wait for Part I's verdict (identity.json,
    written by the lane that finds Part I done, `part_identity`): a failed identity stops every lane (outcome (z)),
    and a lane whose only open rows wait on Part I running elsewhere polls every `wait_s` seconds (up to `wait_max_s`).
    A failed read releases its claim and stops the lane. Refused before the lock is final.

    Under amendment a1 the two route reads are Part I's open rows (the six record reads are done), so a lane runs them
    first, then Part I under a1 (`part_identity`), then steps 1 and 2, which open only on a record made under the
    amended lock with 'amendment' 'a1' (`identity_state`): the as-locked record, or one that waits for a planner,
    stops the lane with nothing run past Part I."""
    from experiments import E134_population_baseline as B
    from experiments import E195_apl_drive_stages as E195
    lock = require_lock_final()
    n, tried, wait_from = 0, set(), None
    while True:
        rl = read_list().sort_values('order')
        done = set(reads_table()['tag'].astype(str))
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done]
        if not rows:
            break
        part1_open = [r for r in rows if str(r['part']) == 'I']
        state = identity_state(lock)
        if not part1_open and state is None:
            state = identity_state(lock, part_identity(log=log))
        if state == WAITS:
            log(f"E204 lane {lane}: identity.json is not Part I's verdict under amendment a1, or it waits for a "
                'planner: steps 1 and 2 are not run')
            break
        if state is False:
            log(f"E204 lane {lane}: Part I failed (outcome (z){' ' + A1_MARK if A1_KEY in lock else ''}): steps 1 "
                'and 2 are not run')
            break
        if reverse:
            rows = rows[::-1]
        ready = [r for r in rows if str(r['tag']) not in tried and
                 (str(r['part']) == 'I' or (state is True and str(r['record_tag']) in done))]
        if not ready:
            wait_from = time.monotonic() if wait_from is None else wait_from
            if part1_open and time.monotonic() - wait_from < wait_max_s:
                time.sleep(max(float(wait_s), 0.01))
                tried.clear()
                continue
            break
        row = ready[0]
        tried.add(str(row['tag']))
        if not B.claim(str(row['tag']), lane, reclaim, root=results_dir()):
            log(f"E204 {row['tag']}: claimed by another process, skipped")
            continue
        try:
            rr = run_row(row, lock)
            out = save_read(row, rr, lane, lock)
            if str(row['window']) == ROUTE_WINDOW and rr.get('out') is None:
                log(f"E204 {row['tag']}: {out['seconds']:.0f} s, no simulation: its table fails the route's check "
                    f"(E135's rank for rank {out.get('table_differ_from_rank')}, E142's saved table "
                    f"{out.get('table_differ_from_e142')} entries beyond 1e-9 Hz), a verdict")
            else:
                log(f"E204 {row['tag']}: {out['seconds']:.0f} s, rate on {out['rate_on']:.4f} / off "
                    f"{out['rate_off']:.4f}, differ from its start {rr['differ_from_start']}")
            del rr
            gc.collect()
            n += 1
            wait_from = None
        except BaseException:
            B.release(str(row['tag']), root=results_dir())
            raise
        if max_rss_gb and E195.M.rss_gb() > float(max_rss_gb):
            log(f'E204 lane {lane}: memory above {max_rss_gb} GB: exit {EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E204 lane {lane}: {n} reads made, {_now()}')
    return n


# ---------------------------------------------------------------------------
# the readers, the classes and the letter

def load_run(tag: str):
    from kcq import stage_readings as R
    return R.load_step3_run(tag, dirs=read_dirs())


def windows_reading(run, wiring: str, flies) -> Dict[str, dict]:
    """A combined run's boutons and claws by E196 step 2's reader: per stage E179's `model_windows` (the curve set on
    the record read's window against the flies) and `model_index`: responders kept late over early ('kept'), the form
    index ('index'), the windows' response rates ('early', 'late') and whether they keep the same regions. Where they
    do not ('regions_same' False), neither kept nor the index is read (NaN; ruling 13); the rates stay beside."""
    E179 = _E179()
    wi = E179.WIRINGS.index(wiring)
    out = {}
    for st in STAGES:
        mw = E179.model_windows(run, st, wi, flies)
        same = bool(mw['regions_same'])
        mi = E179.model_index(mw) if same else dict(index=np.nan, status='not read: the windows keep different regions')
        out[st] = dict(kept=float(mw['ratio']) if same else float('nan'), index=float(mi['index']),
                       status=mi.get('status'), early=float(mw['rate'][E179.EARLY]),
                       late=float(mw['rate'][E179.LATE]), regions_same=same)
    return out


def arm_reading(key: str, flies) -> Dict[str, Dict[str, dict]]:
    """An arm's reading on each wiring: its record, early and late reads as one run (E196's `combined_run`) read by
    `windows_reading`, and beside ('record') the record read's own response rate through its own curve (the record
    read in all three places: the placement table's denominator, ruling 14). `key` '<arm>_<base>'."""
    arm, base = key.split('_', 1)
    E196 = _E196()
    out = {}
    for w in WIRINGS:
        rec = load_run(read_tag(record_arm(arm), base, 'record', w))
        early, late = (load_run(read_tag(arm, base, win, w)) for win in ('early', 'late'))
        out[w] = windows_reading(E196.combined_run(rec, early, late), w, flies)
        own = windows_reading(E196.combined_run(rec, rec, rec), w, flies)
        for st in STAGES:
            out[w][st]['record'] = own[st]['early']
    return out


def arm_class(model: Mapping[str, Mapping[str, Mapping[str, float]]],
              flies: Mapping[str, Mapping[str, float]] = DOWNSTREAM, base_value: float = BASE_VALUE) -> dict:
    """An arm's class (OPEN_POINTS 'classes', ruling 15): `model` per wiring and stage the responders kept ('kept'),
    the index ('index') and whether the windows keep the same regions ('regions_same', default True). Per wiring:
    'read' (the same regions at both stages; ruling 13: a wiring that is not read has no flags, and the arm's class is
    'not_read', the wiring named); 'makes' (kept inside the flies' interval at both stages with the index over 1);
    'part' (kept a third of the way or more from `base_value` to the flies' at both stages); 'boutons_third' and
    'claws_third' (a third of the way or more at that stage: kept 0.893 or less at the boutons, 0.835 or less at the
    claws); 'boutons' and 'claws' (inside the interval with the index over 1, information); 'not_carry' (the boutons
    keep KEPT_NOT_CARRY or more). The class, the first that holds: 'not_read'; 'makes' on every wiring; 'part' on every
    wiring; 'boutons_alone' (the boutons a third of the way or more on every wiring, where 'a part' fails at the claws,
    over 0.835 on a wiring); 'not_carry' on every wiring; 'near_tie' where the wirings differ on the boutons' third or
    on 'not_carry' (ruling 15's near-tie test: by then the boutons are not a third of the way on both); else 'none'
    (the boutons between 0.893 and 0.90 on both wirings: no class)."""
    per = {}
    for w, by in model.items():
        read = all(bool(by[st].get('regions_same', True)) for st in flies)
        f = {}
        for st, fl in flies.items():
            k, ix = float(by[st]['kept']), float(by[st].get('index', np.nan))
            gap = base_value - fl['late_over_early']
            f[st] = dict(inside=bool(read and np.isfinite(k) and fl['lo'] <= k <= fl['hi'] and np.isfinite(ix)
                                     and ix > 1),
                         third=bool(read and np.isfinite(k) and gap != 0 and (base_value - k) / gap >= PART_SHARE))
        kb = float(by['pn_bouton']['kept'])
        per[w] = dict(read=read, makes=all(f[s]['inside'] for s in flies), part=all(f[s]['third'] for s in flies),
                      boutons_third=f['pn_bouton']['third'], claws_third=f['kc_claw']['third'],
                      boutons=f['pn_bouton']['inside'], claws=f['kc_claw']['inside'],
                      not_carry=bool(read and np.isfinite(kb) and kb >= KEPT_NOT_CARRY))
    ws = list(per)
    every = lambda k: bool(ws) and all(per[w][k] for w in ws)
    not_read = [w for w in ws if not per[w]['read']]
    if not_read:
        cls = 'not_read'
    elif every('makes'):
        cls = 'makes'
    elif every('part'):
        cls = 'part'
    elif every('boutons_third') and not every('claws_third'):
        cls = 'boutons_alone'
    elif every('not_carry'):
        cls = 'not_carry'
    elif any(len({per[w][k] for w in ws}) > 1 for k in ('boutons_third', 'not_carry')):
        cls = 'near_tie'
    else:
        cls = 'none'
    return dict(cls=cls, letter=LETTER_OF_CLASS[cls], words=CLASS_WORDS[cls], per_wiring=per, base_value=base_value,
                not_read=not_read)


def index_over_1(model: Mapping[str, Mapping[str, Mapping[str, float]]]) -> bool:
    """Whether the index is over 1 at both stages on every wiring (OPEN_POINTS 'shape_matters')."""
    return bool(model) and all(np.isfinite(float(by[st]['index'])) and float(by[st]['index']) > 1
                               for by in model.values() for st in STAGES)


def shape_matters(models: Mapping[str, Mapping]) -> dict:
    """(d) beside: the line (arm L at the fitted model) or the subtraction gives an index over 1 at both stages on both
    wirings where the scaling does not (`index_over_1`); not given where the scaling or both others are not read."""
    have = {k: index_over_1(models[k]) for k in ('L_A1', 'subtraction_A1', 'scaling_A1') if k in models}
    if 'scaling_A1' not in have or not ({'L_A1', 'subtraction_A1'} & set(have)):
        return dict(d=False, read=False, index_over_1=have)
    d = (have.get('L_A1', False) or have.get('subtraction_A1', False)) and not have['scaling_A1']
    return dict(d=bool(d), read=True, index_over_1=have)


def nearer_late(errors: Mapping[str, Mapping[str, Mapping[str, Mapping[str, float]]]],
                spreads: Mapping[str, float] = SPREADS) -> dict:
    """"Nearer late" for one arm (OPEN_POINTS 'nearer_late'): `errors` per half, wiring and stage {'record', 'late'}:
    the record read's and the late read's error against the late window's flies of the half. True where the late read's
    error lies under the record read's by more than the stage's spread at both stages, on both wirings, against both
    halves."""
    cells = {}
    for h, by_w in errors.items():
        for w, by_st in by_w.items():
            for st, v in by_st.items():
                cells[f'{h}/{w}/{st}'] = float(v['record']) - float(v['late']) > float(spreads[st])
    return dict(nearer=bool(cells) and all(cells.values()), cells=cells)


def window_errors(key: str, half: Optional[str], window: str,
                  reads: Mapping[str, object]) -> Dict[str, Dict[str, float]]:
    """The boutons' and claws' error of `reads` ({wiring: run}) against a window's flies of a half (E173's reader: its
    `flies_for` and E136's `StageLoss` under strength by odor, curve, noise and criterion from the half's flies of the
    window); per wiring and stage."""
    from kcq import stage_readings as R
    E173 = _E173()
    fl = E173.flies_for(window, half, STAGES, 'measure', 'stage')
    sc = E173._E136().StageLoss(tuple(STAGES), fl, R.require_lock(), split=False)(dict(reads))
    return {w: {st: float(sc[f'{st}_error_{w}']) for st in STAGES} for w in reads}


def arm_window_errors(key: str) -> Tuple[pd.DataFrame, dict]:
    """An arm's boutons and claws in the early and the late window against that window's flies, on each half and all
    flies (`window_errors`), the arm's record read beside, and the change from it; and "nearer late" (`nearer_late`).
    Returns (rows, the nearer-late record)."""
    arm, base = key.split('_', 1)
    rows, late_err = [], {}
    rec = {w: load_run(read_tag(record_arm(arm), base, 'record', w)) for w in WIRINGS}
    for window in ('early', 'late'):
        reads = {w: load_run(read_tag(arm, base, window, w)) for w in WIRINGS}
        for half in (None, *HALVES):
            er = window_errors(key, half, window, rec)
            ew = window_errors(key, half, window, reads)
            for w in WIRINGS:
                for st in STAGES:
                    rows.append(dict(key=key, window=window, half='all' if half is None else half, wiring=w, stage=st,
                                     record=er[w][st], read=ew[w][st], change=ew[w][st] - er[w][st]))
                    if window == 'late' and half is not None:
                        late_err.setdefault(half, {}).setdefault(w, {})[st] = dict(record=er[w][st], late=ew[w][st])
    return pd.DataFrame(rows), nearer_late(late_err)


def e205_gate(letter: Optional[str], complete: bool, amended: bool = False) -> str:
    """E205's gate on this side (E205_GATE_WORDS; ruling 16): 'pending' until `complete` (every listed read done, or
    Part I failed), then 'not met' with (z) or (c) and 'met' otherwise ((a), (b) or a near-tie with no letter); under
    amendment a1 (`amended`, P7) 'met under amendment a1' in place of 'met' (as locked, E205_GATE_AS_LOCKED)."""
    if not complete:
        return 'pending'
    if letter in ('z', 'c'):
        return 'not met'
    return A1_GATE_MET if amended else 'met'


def a1_marking(identity: Mapping) -> Optional[dict]:
    """The marking every letter carries where Part I's record is amendment a1's and Part I did not pass as locked (P8):
    {'amendment': 'a1', 'as_locked': A1_AS_LOCKED}; None otherwise (a record as locked)."""
    if identity.get('amendment') == A1_ID and identity.get('ok_as_locked') is False:
        return dict(amendment=A1_ID, as_locked=dict(A1_AS_LOCKED))
    return None


def marked(out: Mapping, marking: Optional[Mapping], complete: bool) -> dict:
    """An outcome with amendment a1's marking (P7, P8; its spec's item 9), or as it is where `marking` is None:
    'amendment' 'a1', 'as_locked' ({letter 'z', why}), 'as_locked_words' (said beside every letter), 'letter_text'
    ("(x) under amendment a1"; with no letter, the near-tie's or the lead's words, under amendment a1), 'e205_gate'
    under a1 (`e205_gate` amended) and 'e205_gate_as_locked' ('not met')."""
    if not marking:
        return dict(out)
    let = out.get('letter')
    if let:
        txt = f'({let}) {A1_MARK}'
    else:
        txt = f"no letter, {'a lead' if out.get('lead') else 'a near-tie'}, {A1_MARK}"
    return dict(out, amendment=marking['amendment'], as_locked=dict(marking['as_locked']),
                as_locked_words=A1_AS_LOCKED_WORDS, letter_text=txt, e205_gate=e205_gate(let, complete, amended=True),
                e205_gate_as_locked=E205_GATE_AS_LOCKED)


def outcome(identity_ok: bool, stop: bool, classes: Mapping[str, Mapping], d: Optional[Mapping] = None,
            e: Optional[Mapping[str, bool]] = None, complete: bool = True,
            named: Optional[Sequence[str]] = None, marking: Optional[Mapping] = None) -> dict:
    """The letter (OPEN_POINTS 'letter', ruling 16), at the fitted model, each arm on both wirings: (z) where Part I
    fails; with the stop rule, arm T's class alone, as a lead, and no letter; else (a) where both arms make the fall
    (arms T and L at A1 both 'makes'); (b) where both carry a part or more (each 'makes', 'part' or 'boutons_alone',
    CARRIES) and are not both 'makes'; (c) where both do not carry; else no letter, a near-tie named with each arm's
    class. Beside: the family's arm L named where its class differs from arm L's at A1 (turning nothing); `named` (the
    score's other differences, e.g. the curves of ruling 4); 'arm_L_not_carry' (ARM_L_FLAG_WORDS: a near-tie in which
    arm L at A1 does not carry on both wirings, said so in the Status and in chat); (d) and (e) ((e) from step 1's
    arms, the shapes named); 'e205_gate' (`e205_gate`, with `complete`). With `marking` (`a1_marking`: Part I's
    verdict under amendment a1) the outcome carries a1's marking (`marked`); the letter's rule is unchanged."""
    if not identity_ok:
        return marked(dict(letter='z', text=OUTCOMES['z'], beside=[], lead=False, named=list(named or []),
                           arm_L_not_carry=False, e205_gate=e205_gate('z', complete)), marking, complete)
    beside, named = [], list(named or [])
    if d and d.get('d'):
        beside.append('d')
    if e and any(e.get(k) for k in STEP1_KEYS):
        beside.append('e')
    e_named = sorted(k for k, v in (e or {}).items() if v)
    t = classes.get('T_A1') or {}
    l_ = classes.get('L_A1') or {}
    if stop:
        return marked(dict(letter=None, lead=True, text=LEAD_WORDS, lead_class=t.get('cls'), beside=beside,
                           beside_text=[OUTCOMES[b] for b in beside], e_named=e_named, named=named,
                           arm_L_not_carry=False, e205_gate=e205_gate(None, complete)), marking, complete)
    ct, cl = t.get('cls'), l_.get('cls')
    if ct == cl == 'makes':
        letter = 'a'
    elif ct in CARRIES and cl in CARRIES:
        letter = 'b'
    elif ct == cl == 'not_carry':
        letter = 'c'
    else:
        letter = None
    if letter:
        text = OUTCOMES[letter]
    else:
        text = f"no letter, a near-tie: arm T {ct}, arm L {cl} (ruling 16: named with each arm's class)"
        named.insert(0, f'a near-tie: arm T {ct}, arm L {cl}')
    l_flag = bool(letter is None and cl == 'not_carry')
    fam = (classes.get('L_F') or {}).get('cls')
    if fam is not None and fam != cl:
        named.append(f"the family's arm L is {fam} (beside, turning nothing)")
    follows = [FOLLOWS[letter if letter in FOLLOWS else 'near_tie']] + ([FOLLOWS['e']] if 'e' in beside else [])
    follows.append(FOLLOWS['either'])
    return marked(dict(letter=letter, lead=False, text=text, named=named, beside=beside,
                       beside_text=[OUTCOMES[b] for b in beside], e_named=e_named, arm_classes=dict(T=ct, L=cl),
                       arm_L_not_carry=l_flag, arm_L_not_carry_words=ARM_L_FLAG_WORDS if l_flag else None,
                       follows=follows, e205_gate=e205_gate(letter, complete)), marking, complete)


def part_i_as_locked(rows: Sequence[Mapping], reads: pd.DataFrame, flies) -> Tuple[dict, dict, dict]:
    """Part I's comparison as locked (OPEN_POINTS 'part_I', ruling 12) on its record rows (`rows`, window 'record';
    `reads` the reads' rows indexed by tag): per wiring, arm T's record read (its table was checked against E135's
    rank-for-rank table before it ran, `run_t`) read as a window of E196's imposed arm's record read (E142's saved run):
    `windows_reading` of E196's `combined_run(saved, ours, ours)`, so that arm T's record read goes through the curve,
    noise and criterion set on the saved read, with the regions the same; its boutons' and claws' response rate within
    the stage's spread (0.015, 0.017, as response rates) of the saved read's own (`combined_run(saved, saved, saved)`);
    beside, its value through its own curve (`combined_run(ours, ours, ours)`, the draft's reading) and the KC somata's
    response rates. Per base and wiring, arm L's neutral line against the base's saved run (exact: 0 entries of spike
    counts and responses differ in either condition), else the record read is the arm's reference and is named so.
    Returns (arm T's record, arm L's, the saved imposed record read per wiring)."""
    from kcq import stage_readings as R
    E196 = _E196()
    t_rec, l_rec, refs = {}, {}, {}
    for r in rows:
        tag, w = r['tag'], r['wiring']
        if r['arm'] == 'T':
            run = load_run(tag)
            ref = R.load_step3_run(E196_IMPOSED_RECORD.format(wiring=w), dirs=E196.read_dirs())
            refs[w] = ref
            ours = windows_reading(E196.combined_run(ref, run, run), w, flies)
            theirs = windows_reading(E196.combined_run(ref, ref, ref), w, flies)
            own = windows_reading(E196.combined_run(run, run, run), w, flies)
            st = {s: dict(ours=ours[s]['early'], theirs=theirs[s]['early'], own_curve=own[s]['early'],
                          regions_same=bool(ours[s]['regions_same']), diff=abs(ours[s]['early'] - theirs[s]['early']),
                          tol=SPREADS[s]) for s in STAGES}
            for v in st.values():
                v['ok'] = bool(v['regions_same'] and v['diff'] <= v['tol'])
            rr = reads.loc[tag]
            td = rr.get('table_differ_from_rank', np.nan)
            table_ok = bool(pd.notna(td) and int(td) == 0)
            somata = {c: dict(ours=float(rr[f'rate_{c}']),
                              theirs=float((ref.conditions[c]['responses'].to_numpy(dtype=float) > 0.5).mean()))
                      for c in ('on', 'off')}
            t_rec[w] = dict(tag=tag, reference=ref.tag, table_rank_identity=table_ok, stages=st, somata=somata,
                            curve=("the saved imposed read's (ruling 12): arm T's record read read as a window of "
                                   "it; 'own_curve' beside, through arm T's own curve"),
                            ok=bool(table_ok and all(v['ok'] for v in st.values())))
        else:
            rr = reads.loc[tag]
            d = {c: int(rr[f'differ_{c}']) for c in ('on', 'off')}
            exact = all(v == 0 for v in d.values())
            l_rec.setdefault(r['base'], {})[w] = dict(
                tag=tag, differ=d, returns_saved_run=exact,
                reference=('the base\'s saved run' if exact else f'{tag} (route 1 does not return the base\'s saved '
                                                                  'run: the arm\'s record read is its reference)'))
    return t_rec, l_rec, refs


def part_identity(log=print) -> dict:
    """Part I's verdict (identity.json). As locked (OPEN_POINTS 'part_I', ruling 12): `part_i_as_locked`'s comparison;
    'ok' (no (z)) where arm T's identity holds on both wirings.

    Under amendment a1 (the lock holding it; P3, its spec's item 7): Part I's record as locked is kept first
    (`keep_as_locked`, identity_as_locked.json), and the verdict is a1's (`a1_identity`): arm T passes on a wiring
    where its record read's table identity holds (as locked) and its route read's table differs from neither E135's
    rank-for-rank table nor E142's saved table beyond 1e-9 Hz, with 0 entries of its spike counts and responses
    differing from E142's saved run, APL on and off; arm L's part as locked. The as-locked comparison is made again from
    the six record reads, kept under 'as_locked', and must equal the kept record's within 1e-9, else Part I waits for a
    planner ('ok' None, 'waits'). Beside: E196's imposed early and late reads through the saved imposed record read's
    curve, and the route runs against E196's saved imposed record read (`a1_beside`). The record carries the amended
    lock's sha256 (`lock_id`) and 'amendment' 'a1'."""
    from kcq import stage_readings as R
    lock = require_lock_final()
    a1 = lock.get(A1_KEY)
    kept = keep_as_locked(lock['sha256']) if a1 is not None else None
    flies = R.FlyCache()
    reads = reads_table().drop_duplicates('tag', keep='last')
    reads = reads.assign(tag=reads['tag'].astype(str)).set_index('tag')
    rows = [r for r in listed_reads(lock) if str(r['part']) == 'I']
    t_rec, l_rec, refs = part_i_as_locked([r for r in rows if str(r['window']) == 'record'], reads, flies)
    ok = bool(t_rec) and all(v['ok'] for v in t_rec.values())
    if a1 is None:
        rec = dict(lock_sha256=lock.get('sha256'), ok=ok, letter=None if ok else 'z', T=t_rec, L=l_rec, host=_host(),
                   time=_now(), commits=_commits())
        _write_json(results_dir() / 'identity.json', rec)
        log(f"E204 Part I: {'passed' if ok else 'failed (z)'}; arm L's neutral line returns the saved run: "
            f"{ {b: {w: v['returns_saved_run'] for w, v in x.items()} for b, x in l_rec.items()} }")
        return rec
    route = {}
    for r in rows:
        if str(r['window']) != ROUTE_WINDOW:
            continue
        if str(r['tag']) not in reads.index:
            raise RuntimeError(f"Part I under amendment a1: the route read {r['tag']} is not done")
        route[str(r['wiring'])] = dict(reads.loc[str(r['tag'])], tag=str(r['tag']))
    beside = a1_beside(refs, flies)
    rec = a1_identity(t_rec, l_rec, ok, route, kept, beside,
                      record_rows={w: dict(reads.loc[str(v['tag'])]) for w, v in t_rec.items()})
    rec.update(lock_sha256=lock_id(lock), lock_sha256_as_locked=lock.get('sha256'), host=_host(), time=_now(),
               commits=_commits())
    _write_json(results_dir() / 'identity.json', rec)
    words = {True: 'passed', False: 'failed (z)', None: f"waits for {rec.get('waits')}"}[rec['ok']]
    log(f"E204 Part I {A1_MARK}: {words}; as locked: {'passed' if rec['ok_as_locked'] else 'failed'}; the route reads "
        + '; '.join(f"{w}: table {v['route']['table_differ_from_rank']} / {v['route']['table_differ_from_e142']} "
                    f"entries off (E135's rank for rank / E142's saved table beyond 1e-9 Hz), run "
                    f"{v['route']['differ']} entries differing from E142's saved run" for w, v in rec['T'].items())
        + f"; {len(rec['as_locked']['if_values_differ']['differ'])} of "
          f"{rec['as_locked']['if_values_differ']['n_compared']} as-locked values differ from the kept record")
    return rec


def keep_as_locked(previous_sha256: str) -> dict:
    """Part I's record as locked (identity.json made under the lock before amendment a1: its 'lock_sha256'
    `previous_sha256`) kept byte for byte as identity_as_locked.json (P8), never overwritten; the kept record, with its
    file's sha256 in 'sha256'. PermissionError where there is none to keep, or the record is not the lock's before
    a1."""
    dst = results_dir() / IDENTITY_AS_LOCKED
    if not dst.exists():
        src = results_dir() / 'identity.json'
        if not src.exists():
            raise PermissionError('no record of Part I as locked to keep (identity.json)')
        data = src.read_bytes()
        if json.loads(data).get('lock_sha256') != previous_sha256:
            raise PermissionError(f'identity.json was not made under the lock before a1 ({previous_sha256}): not kept '
                                  'as locked')
        with open(dst, 'xb') as fh:
            fh.write(data)
    rec = json.loads(dst.read_text())
    if rec.get('lock_sha256') != previous_sha256:
        raise PermissionError(f'{IDENTITY_AS_LOCKED} was not made under the lock before a1 ({previous_sha256})')
    return dict(rec, sha256=_sha256_file(dst))


def _leaves(x, path: Tuple[str, ...] = ()):
    if isinstance(x, Mapping):
        for k, v in x.items():
            yield from _leaves(v, path + (str(k),))
    elif isinstance(x, (list, tuple)):
        for i, v in enumerate(x):
            yield from _leaves(v, path + (str(i),))
    else:
        yield path, x


def as_locked_differences(kept: Mapping, again: Mapping, tol: float = A1_VALUES_TOL) -> dict:
    """a1's 'as_locked_again' (pure): every value of Part I's record as locked (`kept`: its 'ok', 'letter', 'T' and
    'L') against the same value made again (`again`): numbers within `tol`, every other value (booleans, words, None)
    equal, and no value missing on either side; 'differ' lists those that are not, with both values."""
    a = dict(_leaves(json.loads(json.dumps(_jsonable({k: kept.get(k) for k in ('ok', 'letter', 'T', 'L')})))))
    b = dict(_leaves(json.loads(json.dumps(_jsonable({k: again.get(k) for k in ('ok', 'letter', 'T', 'L')})))))
    differ = []
    for p in sorted(set(a) | set(b)):
        u, v = a.get(p, 'missing'), b.get(p, 'missing')
        num = all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in (u, v))
        if num:
            same = (np.isnan(u) and np.isnan(v)) or abs(float(u) - float(v)) <= tol
        else:
            same = (p in a and p in b) and type(u) is type(v) and u == v
        if not same:
            differ.append(dict(path='.'.join(p), as_locked=u, now=v))
    return dict(tol=tol, n_compared=len(a), differ=differ)


def _int_or_none(v) -> Optional[int]:
    try:
        return None if v is None or pd.isna(v) else int(v)
    except (TypeError, ValueError):
        return None


def _float_or_none(v) -> Optional[float]:
    try:
        return None if v is None or pd.isna(v) else float(v)
    except (TypeError, ValueError):
        return None


def a1_identity(t_rec: Mapping, l_rec: Mapping, ok_as_locked: bool, route: Mapping[str, Mapping],
                kept: Mapping, beside: Optional[Mapping] = None,
                record_rows: Optional[Mapping[str, Mapping]] = None) -> dict:
    """Part I's verdict under amendment a1 (pure; P3, its spec's item 7).

    Args:
        t_rec: arm T's record as locked, made again (`part_i_as_locked`), per wiring.
        l_rec: arm L's, per base and wiring (its part as locked).
        ok_as_locked: Part I's verdict as locked, made again.
        route: per wiring the route read's row (the reads' row: 'table_differ_from_rank', 'table_differ_from_e142',
            'table_max_abs_diff_from_e142', 'differ_on', 'differ_off', 'simulated', 'tag').
        kept: Part I's record as locked (`keep_as_locked`).
        beside: `a1_beside`'s record, or None.
        record_rows: per wiring arm T's record read's row (its 'differ_on' and 'differ_off' from E142's saved run,
            beside), or None.

    Returns:
        The record: 'amendment' 'a1'; 'ok' (arm T's record table identity as locked and the route read's table checks
        and run exact on both wirings), None where the as-locked comparison made again differs from the kept record
        ('waits'); 'ok_as_locked'; 'letter' (None, or 'z' where 'ok' is False); 'T' per wiring (its record read's table
        identity, the route read's checks, 'ok', 'reference' its own record read, P4); 'L'; 'as_locked' (the comparison
        made again, the kept record's file, sha256, time and lock, and `as_locked_differences`); 'beside'.
    """
    again = dict(ok=bool(ok_as_locked), letter=None if ok_as_locked else 'z', T=dict(t_rec), L=dict(l_rec))
    diffs = as_locked_differences(kept, again)
    T = {}
    for w in WIRINGS:
        if w not in t_rec:
            raise RuntimeError(f"Part I under amendment a1: arm T's record read on {w} is not read")
        if w not in route:
            raise RuntimeError(f'Part I under amendment a1: the route read on {w} is not done')
        rr = route[w]
        rt = dict(tag=rr.get('tag'), simulated=bool(rr.get('simulated')) if pd.notna(rr.get('simulated')) else None,
                  table_differ_from_rank=_int_or_none(rr.get('table_differ_from_rank')),
                  table_differ_from_e142=_int_or_none(rr.get('table_differ_from_e142')),
                  table_max_abs_diff_from_e142=_float_or_none(rr.get('table_max_abs_diff_from_e142')),
                  table_tol_hz=_E196().IMPOSED_TABLE_TOL_HZ,
                  differ=dict(on=_int_or_none(rr.get('differ_on')), off=_int_or_none(rr.get('differ_off'))),
                  run=E196_IMPOSED_RECORD.format(wiring=w) + " (E142's saved run, megamat_a1stage_imposed_" + w + ')')
        route_ok = all(v == 0 for v in (rt['table_differ_from_rank'], rt['table_differ_from_e142'],
                                        rt['differ']['on'], rt['differ']['off']))
        rec_ok = bool(t_rec[w]['table_rank_identity'])
        rw = (record_rows or {}).get(w) or {}
        T[w] = dict(record=dict(tag=t_rec[w]['tag'], table_rank_identity=rec_ok,
                                differ=dict(on=_int_or_none(rw.get('differ_on')),
                                            off=_int_or_none(rw.get('differ_off')))),
                    route=rt, route_ok=bool(route_ok), ok=bool(rec_ok and route_ok), reference=A1_REFERENCE_WORDS)
    ok = all(v['ok'] for v in T.values())
    rec = dict(amendment=A1_ID, ok=ok, ok_as_locked=bool(ok_as_locked), letter=None if ok else 'z', T=T, L=dict(l_rec),
               as_locked=dict(again, kept=dict(file=IDENTITY_AS_LOCKED, sha256=kept.get('sha256'),
                                               time=kept.get('time'), lock_sha256=kept.get('lock_sha256'),
                                               ok=kept.get('ok')),
                              if_values_differ=diffs),
               beside=dict(beside or {}), marking=A1_AS_LOCKED_WORDS if not ok_as_locked else None,
               provenance=A1_PROVENANCE)
    if diffs['differ']:
        rec.update(ok=None, letter=None,
                   waits=('a planner: the as-locked comparison made again from the six record reads differs from '
                          f"{IDENTITY_AS_LOCKED}'s by more than {A1_VALUES_TOL:g} (a1's 'as_locked_again')"))
    return rec


def _n_differ_runs(a, b, cond: str) -> int:
    """Entries of two runs' spike counts and responses in a condition that differ (E142's `_n_differ`, -1 where their
    shapes or odors differ)."""
    E142 = _E196()._E142()
    d = [E142._n_differ(a.conditions[cond][k], b.conditions[cond][k]) for k in ('spike_counts', 'responses')]
    return -1 if min(d) < 0 else int(sum(d))


def a1_beside(refs: Mapping[str, object], flies) -> dict:
    """Beside Part I under amendment a1 (its spec's item 7), per wiring with E196's saved imposed record read (`refs`):
    E196's imposed early and late reads (A1_imposed_<window>_megamat_<wiring>) through the saved read's curve
    (`windows_reading` of E196's `combined_run(saved, early, late)`, E196 step 2's reading: the boutons' and claws'
    response rates), their somata's response rates and their entries differing from the saved read; and the route
    run's entries differing from E196's saved imposed record read itself (P3's words; the verdict reads E142's saved
    run, the same run). A read not on hand is named, turning nothing."""
    from kcq import stage_readings as R
    E196 = _E196()
    out = {}
    for w, ref in refs.items():
        o: dict = dict(reference=ref.tag, curve="E196's saved imposed record read's")
        tags = {win: E196.read_tag('A1', win, w, True) for win in ('early', 'late')}
        try:
            runs = {win: R.load_step3_run(t, dirs=E196.read_dirs()) for win, t in tags.items()}
        except (FileNotFoundError, OSError, ValueError) as ex:
            o.update(tags=tags, why=f'not on hand: {ex!r}')
        else:
            rd = windows_reading(E196.combined_run(ref, runs['early'], runs['late']), w, flies)
            o.update(tags=tags, stages={st: dict(early=rd[st]['early'], late=rd[st]['late'],
                                                 regions_same=bool(rd[st]['regions_same'])) for st in STAGES},
                     somata={win: {c: float((r.conditions[c]['responses'].to_numpy(dtype=float) > 0.5).mean())
                                   for c in ('on', 'off')} for win, r in runs.items()},
                     differ_from_saved={win: {c: _n_differ_runs(r, ref, c) for c in ('on', 'off')}
                                        for win, r in runs.items()})
        rt = read_tag('T', 'A1', ROUTE_WINDOW, w)
        try:
            run = load_run(rt)
        except (FileNotFoundError, OSError, ValueError) as ex:
            o['route_differ_from_e196'] = dict(tag=rt, why=f'not on hand: {ex!r}')
        else:
            o['route_differ_from_e196'] = dict(tag=rt, **{c: _n_differ_runs(run, ref, c) for c in ('on', 'off')})
        out[w] = o
    return out


ARM_ROUTE: Dict[str, str] = {f"{a['arm']}_{a['base']}": a['route'] for a in ARMS}


def key_tags(key: str, wiring: str) -> Dict[str, str]:
    """An arm's three reads on a wiring ({'record', 'early', 'late'}: tag), its record read arm L's for the shapes."""
    arm, base = key.split('_', 1)
    return {win: read_tag(record_arm(arm) if win == 'record' else arm, base, win, wiring) for win in WINDOWS}


def curve_checks(reads: pd.DataFrame, keys: Sequence[str]) -> Dict[str, dict]:
    """Ruling 4 within an arm: per key and wiring whether the curves of its record, early and late reads are equal
    (their 'curve_sha256' in the reads' rows, `reads` indexed by tag); 'equal' where they are on every wiring, else the
    arm is not scored."""
    out = {}
    for k in keys:
        by = {}
        for w in WIRINGS:
            sh = {win: (str(reads.loc[t, 'curve_sha256']) if t in reads.index and 'curve_sha256' in reads.columns
                        and pd.notna(reads.loc[t, 'curve_sha256']) else None)
                  for win, t in key_tags(k, w).items()}
            by[w] = dict(sha256=sh, equal=bool(None not in sh.values() and len(set(sh.values())) == 1))
        out[k] = dict(per_wiring=by, equal=all(v['equal'] for v in by.values()))
    return out


def curves_t_vs_l() -> Dict[str, dict]:
    """Ruling 4 between the arms: per wiring arm T's curve against arm L's at the fitted model (the points saved with
    their record reads, in each run's info 'arm_record'): the largest difference over both curves' points
    (`curve_difference`), 'same' where it is within OWN_TOL_HZ, else named as one more difference between the arms,
    turning nothing; 'same' None where a record read or its points are not on hand."""
    out = {}
    for w in WIRINGS:
        try:
            cs = [Curve.from_record(load_run(read_tag(a, 'A1', 'record', w)).info['arm_record']['curve'])
                  for a in ('T', 'L')]
        except (FileNotFoundError, KeyError, TypeError) as ex:
            out[w] = dict(max_abs_hz=None, same=None, why=f'not on hand: {ex!r}')
            continue
        dmax = curve_difference(*cs)
        out[w] = dict(max_abs_hz=dmax, same=bool(dmax <= OWN_TOL_HZ), tol_hz=OWN_TOL_HZ,
                      n_points=dict(T=int(len(cs[0].x)), L=int(len(cs[1].x))))
    return out


def pn_mean_28(tag: str) -> float:
    """A read's mean PN rate (Hz) on E135's 28 glomeruli and megamat's 17 odors, from its table of PN rates
    (<tag>_pn_table.parquet in read_dirs: the rates given by pn_rates, which its run returns within E135's
    ROUTE1_TOL_HZ, checked by run_pn_check)."""
    d = next((Path(x) for x in read_dirs() if (Path(x) / f'{tag}_pn_table.parquet').exists()), None)
    if d is None:
        raise FileNotFoundError(f'{tag}_pn_table.parquet not in {[str(x) for x in read_dirs()]}')
    t = pd.read_parquet(d / f'{tag}_pn_table.parquet')
    t.index = [str(i) for i in t.index]
    t.columns = [str(c) for c in t.columns]
    gl = [g for g in e135_glomeruli() if g in t.index]
    od = [o for o in e135_odors() if o in t.columns]
    return float(t.loc[gl, od].to_numpy(dtype=float).mean())


def placement_rows(key: str, model: Mapping[str, Mapping[str, Mapping[str, float]]], reads: pd.DataFrame,
                   pn_mean=None) -> List[dict]:
    """Ruling 14's placement table for one arm, at no extra read: per wiring and measure its record, early and late
    values and each window over the arm's record read ('early_over_record', 'late_over_record'; 'late_over_early'
    beside). The measures: the mean PN rate on E135's 28 glomeruli (`pn_mean`, default `pn_mean_28`); the response
    rates at the boutons and the claws (`arm_reading`'s: the record read's through its own curve, the windows' through
    the record read's); the somata's response rate with APL on (the reads' 'rate_on', `reads` indexed by tag). Each row
    names the arm's route (ruling 11), and arm T's states ruling 2's cause (D3_WORDS)."""
    pn_mean = pn_mean_28 if pn_mean is None else pn_mean
    arm, base = key.split('_', 1)
    rows = []
    for w in WIRINGS:
        tags = key_tags(key, w)
        vals = {'pn_rate_28': {win: pn_mean(t) for win, t in tags.items()}}
        for st in STAGES:
            vals[st] = {win: float(model[w][st][win]) for win in WINDOWS}
        vals['kc_soma'] = {win: float(reads.loc[t, 'rate_on']) for win, t in tags.items()}
        for meas, v in vals.items():
            r, e, l = v['record'], v['early'], v['late']
            rows.append(dict(key=key, arm=arm, base=base, route=ROUTE_WORDS[ARM_ROUTE[key]], wiring=w, measure=meas,
                             record=r, early=e, late=l, early_over_record=e / r if r else float('nan'),
                             late_over_record=l / r if r else float('nan'),
                             late_over_early=l / e if e else float('nan'), note=D3_WORDS if arm == 'T' else ''))
    return rows


def read_counts(key: str, reads: pd.DataFrame) -> Dict[str, Dict[str, dict]]:
    """Ruling 6: the clip and past-ends counts of an arm's reads (the reads' rows, `reads` indexed by tag), per wiring
    and window, beside its class (None where a read or a column is not on hand)."""
    cols = ('clip_n_clipped', 'past_ends_below', 'past_ends_above', 'n_outside')
    out = {}
    for w in WIRINGS:
        out[w] = {}
        for win, t in key_tags(key, w).items():
            r = reads.loc[t] if t in reads.index else None
            out[w][win] = {c: (None if r is None or c not in r.index or pd.isna(r[c]) else int(r[c])) for c in cols}
    return out


def as_locked_placement_rows(identity: Mapping) -> List[dict]:
    """The as-locked rows of the placement table (amendment a1's spec, item 9; the rulings note's numbers table), from
    Part I's record under a1 (`a1_identity`): per wiring and measure (the boutons' and claws' response rates, the KC
    somata's with APL on, and the entries of the spike counts and responses differing from E142's saved run with APL
    on), E196's saved imposed record read, its imposed early and late reads and arm T's record read, each through the
    saved imposed record read's curve, arm T's record read through its own curve, and ruling 12's tolerance. Arm T's
    record read is its own reference (P4), not E196's read; the rows say so."""
    rows = []
    al = (identity.get('as_locked') or {}).get('T') or {}
    bes = (identity.get('beside') or {})
    note = (f"{A1_AS_LOCKED_WORDS}; through E196's saved imposed record read's curve, arm_T_record_own_curve through "
            "arm T's own; arm T's record read is its own reference (P4), not E196's saved imposed read nor E142's run")
    for w in WIRINGS:
        t = al.get(w)
        if not t:
            continue
        b = bes.get(w) or {}
        bst, bso, bdf = b.get('stages') or {}, b.get('somata') or {}, b.get('differ_from_saved') or {}
        rt = ((identity.get('T') or {}).get(w) or {}).get('record') or {}
        vals = {}
        for st in STAGES:
            v = t['stages'][st]
            vals[st] = dict(e196_record=v['theirs'], e196_early=(bst.get(st) or {}).get('early'),
                            e196_late=(bst.get(st) or {}).get('late'), arm_T_record=v['ours'],
                            arm_T_record_own_curve=v['own_curve'], tolerance=v['tol'])
        vals['kc_soma'] = dict(e196_record=t['somata']['on']['theirs'], e196_early=(bso.get('early') or {}).get('on'),
                               e196_late=(bso.get('late') or {}).get('on'), arm_T_record=t['somata']['on']['ours'],
                               arm_T_record_own_curve=None, tolerance=None)
        vals['differ_on'] = dict(e196_record=0, e196_early=(bdf.get('early') or {}).get('on'),
                                 e196_late=(bdf.get('late') or {}).get('on'),
                                 arm_T_record=(rt.get('differ') or {}).get('on'), arm_T_record_own_curve=None,
                                 tolerance=None)
        for meas, v in vals.items():
            rows.append(dict(key='as_locked', arm='T', base='A1', route=ROUTE_WORDS['e142'], wiring=w, measure=meas,
                             **v, note=note))
    return rows


def part_score(log=print) -> dict:
    """The arms' readings (score.csv), their windows' errors (window_errors.csv), the placement table (placement.csv,
    ruling 14), classes with the clip and past-ends counts beside (ruling 6), the curve checks (ruling 4), (d), (e),
    the letter (ruling 16) and E205's gate (classes.json: 'outcome' 'letter', 'e205_gate' 'met', 'not met' or 'pending'
    until every listed read is done or Part I failed, and 'arm_L_not_carry'), from the reads listed and done. An arm
    whose three reads' curves differ on a wiring is not scored (named); arm T's curve against arm L's at the fitted
    model is named where it differs by more than OWN_TOL_HZ, turning nothing. Every table that sets the arms side by
    side names each arm's route (ruling 11). Refused before the lock is final or Part I's verdict.

    Under amendment a1 (its spec's items 8 to 10): the steps are scored only on Part I's record made under the amended
    lock with 'amendment' 'a1' (`identity_state`; RuntimeError on the as-locked record or one that waits for a
    planner); the outcome and classes.json carry a1's marking (`a1_marking`, `marked`: 'amendment', 'as_locked',
    'letter_text' "(x) under amendment a1", 'e205_gate' "met under amendment a1" where met, 'e205_gate_as_locked' "not
    met"); placement.csv gains the as-locked rows (`as_locked_placement_rows`); the listed reads are the 32
    (`listed_reads`), and the route reads enter no arm's reading (`key_tags`, the curve checks, the placement table and
    the counts read 'record', 'early' and 'late' only)."""
    from kcq import stage_readings as R
    lock = require_lock_final()
    ident = _read_json(results_dir() / 'identity.json')
    if not ident:
        raise RuntimeError('Part I has no verdict yet (identity.json)')
    marking = None
    if A1_KEY in lock:
        if identity_state(lock, ident) == WAITS:
            raise RuntimeError("identity.json is not Part I's verdict under amendment a1 (made under the amended lock, "
                               "with 'amendment' 'a1'), or it waits for a planner: nothing is scored")
        marking = a1_marking(ident)
    stop = bool(lock['step0']['stop']['stop'])
    flies = R.FlyCache()
    reads = reads_table().drop_duplicates('tag', keep='last')
    reads = reads.assign(tag=reads['tag'].astype(str)).set_index('tag')
    done = set(reads.index)
    keys = [k for k in (*STEP1_KEYS, *STEP2_KEYS) if all(t in done for w in WIRINGS for t in key_tags(k, w).values())]
    checks = curve_checks(reads, keys)
    models, classes, rows, errs, near, place, named = {}, {}, [], [], {}, [], []
    tl: Dict[str, dict] = {}
    if ident.get('ok'):
        for k in keys:
            route = ROUTE_WORDS[ARM_ROUTE[k]]
            if not checks[k]['equal']:
                classes[k] = dict(cls='not_scored', letter=None, words=CLASS_WORDS['not_scored'], curves=checks[k],
                                  route=route)
                named.append(f"{k} not scored: the curves of its reads differ (ruling 4)")
                continue
            models[k] = arm_reading(k, flies)
            classes[k] = dict(arm_class(models[k]), counts=read_counts(k, reads), route=route)
            if classes[k]['not_read']:
                named.append(f"{k} not read on {', '.join(classes[k]['not_read'])}: its reads keep different regions "
                             "(ruling 13)")
            for w, by in models[k].items():
                for st, v in by.items():
                    rows.append(dict(key=k, route=route, wiring=w, stage=st, **v))
            place.extend(placement_rows(k, models[k], reads))
            t, nl = arm_window_errors(k)
            errs.append(t.assign(route=route))
            near[k] = nl
        tl = curves_t_vs_l()
        for w, v in tl.items():
            if v.get('same') is False:
                named.append(f"arm T's and arm L's curves at the fitted model differ by up to {v['max_abs_hz']:.3g} Hz "
                             f"on {w} (ruling 4: one more difference between the arms, turning nothing)")
    listed = {str(r['tag']) for r in listed_reads(lock)}
    complete = bool((not ident.get('ok')) or listed <= done)
    d = shape_matters(models)
    oc = outcome(bool(ident.get('ok')), stop, classes, d, {k: v['nearer'] for k, v in near.items()},
                 complete=complete, named=named, marking=marking)
    if marking:
        place.extend(as_locked_placement_rows(ident))
    _write_csv(pd.DataFrame(rows), 'score.csv')
    if errs:
        _write_csv(pd.concat(errs, ignore_index=True), 'window_errors.csv')
    if place:
        _write_csv(pd.DataFrame(place), 'placement.csv')
    rec = dict(lock_sha256=lock.get('sha256'), stop=stop, keys=keys, classes=classes, shape_matters=d,
               nearer_late=near, outcome=oc, e205_gate=oc['e205_gate'], e205_gate_words=E205_GATE_WORDS,
               arm_L_not_carry=oc['arm_L_not_carry'], curves=dict(within=checks, T_vs_L_A1=tl), placement=place,
               routes=ROUTE_WORDS, d3=D3_WORDS, identity_ok=bool(ident.get('ok')), complete=complete,
               n_listed=len(listed), n_done=len(listed & done), host=_host(), time=_now(), commits=_commits())
    if marking:
        rec.update(amendment=oc['amendment'], as_locked=oc['as_locked'], as_locked_words=oc['as_locked_words'],
                   letter_text=oc['letter_text'], e205_gate_as_locked=oc['e205_gate_as_locked'],
                   e205_gate_a1_words=E205_GATE_A1_WORDS, lock_file_sha256=lock_id(lock),
                   identity_lock_sha256=ident.get('lock_sha256'), provenance_a1=A1_PROVENANCE)
    _write_json(results_dir() / 'classes.json', rec)
    lt = f" ({oc['letter_text']}; {oc['as_locked_words']})" if marking else ''
    log(f"E204 letter {oc.get('letter')}{lt} {oc.get('beside')}, E205's gate {oc['e205_gate']}: {oc['text']}")
    return rec


# ---------------------------------------------------------------------------
# the lock: a draft until a planner rules on its open points

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='unit',
         point="'the record's dendrite table in the windows' unit'; 'late = a x early - b' (the planner's probe gave "
               "the line in dF/F)",
         proposed=("the windows' unit is E196's window tables' single-sample noise unit (the columns early, late and "
                   "lab: each ROI's single-volume pre-odor SD), the unit E196's imposed arm read the windows' dendrite "
                   "tables in; the line, r and the stop rule are read in that unit, so that the line acts on the "
                   "curve's own values; in dF/F beside (step 0's by_unit)"),
         why=("the curve maps the windows' unit to rates, so a line in another unit would not act on its values; a "
              "per-ROI noise unit and dF/F give the same a to within about 0.02 and a different b")),
    dict(id='record_table',
         point="'the record's dendrite table in the windows' unit'",
         proposed=("per glomerulus and odor the mean over every dendrite fly with the pair (read or not) of its "
                   "lab-window trial mean in that unit (window_tables.csv's lab), on E135's 28 glomeruli x megamat's "
                   "17 odors (all 476 entries present): the value E196's dendrite_table gives a pair no fly reads"),
         why=("the windows' tables keep the record's value where no fly reads a pair (E196's rule), so the record "
              "and both windows are one table in one unit. The alternative: a read pair's record value the mean of "
              "the reading flies' lab values, as the windows take theirs (DISAGREEMENTS, the levels)"),
         reading=("stands (ruling 2). Beside, of record, step 0's levels['sampling'] (`sampling_table`): on the 28 x 17"
                  " entries held by both kinds of fly (the seven dendrite flies' rows with both of the entry's in-pulse"
                  " samples, entry_early and entry_late), per kind (the flies that read the pair, the flies that do "
                  "not) the mean over the entries of each entry's mean over its flies of the lab window, the first and "
                  "the second in-pulse sample and the larger of the two (per fly); step 0's read-pair means on the 28 "
                  "(every loader glomerulus beside)")),
    dict(id='curve',
         point="'kept as a monotone curve: interpolated between its points and flat past its ends'",
         proposed=("the points are the record's 476 values and the base's own rates they are ranked onto (E135's "
                   "rank_assign: tied values share their rates' mean); linear interpolation between points "
                   "(np.interp), flat past the first and last; the inverse (arm L) linear between the same points, "
                   "tied rates taking their values' mean"),
         why="the entry's words; linear is the least that interpolates"),
    dict(id='own_rates',
         point="'ranked onto the base's own PN rates on E135's 28 glomeruli'",
         proposed=("the base's own PN rates in olfsysm's 'preset' reading (the reading of pn_rates) by E135's port on "
                   "the read's own build of the base, checked against olfsysm's layers (check_identity): arm T's on "
                   "E142's A1 stage (E196's imposed arm's route), arm L's on E196 step 2's build of the base; computed "
                   "in each read, the curve's sha256 recorded in each read's row and provenance, and the curves of a "
                   "base compared across its reads in the score"),
         why=("no saved run holds the own rates in the preset reading (E142's saved table holds them rank for rank and "
              "clipped), so step 0 has the curve's values and not its rates"),
         reading=("stands, with ruling 4's addition: within an arm and wiring the curves of its record, early and late "
                  "reads (their sha256 in the reads' rows) must be equal, else the arm is not scored (class "
                  "'not_scored', named); arm T's curve against arm L's at the fitted model on each wiring (the points "
                  "saved with their record reads, in each run's info 'arm_record' 'curve'; the largest difference over "
                  "both curves' points): the same within 1e-9 Hz, else named as one more difference between the arms, "
                  "turning nothing")),
    dict(id='outside',
         point="arm L: 'every glomerulus's early and late rates follow through the one curve'",
         proposed=("a glomerulus-odor rate outside the curve's range of rates (the 28's own rates: the inverse is not "
                   "defined there) keeps the base's own rate in both windows, counted and listed in the read's record "
                   "(E142's saved A1 tables show 1 such entry of the 26 other glomeruli's 442 on each wiring, DC4)"),
         why="'flat past its ends' gives no inverse past them; the alternative is to extend the end segments"),
    dict(id='clip',
         point="the tables' rates against what each PN can reach",
         proposed=("arm T: E135's rule unchanged (clip_table at its policy 'clip' and 0.1 Hz margin on the 28 "
                   "glomeruli's set entries), so that its record table is E135's rank-for-rank table; arm L and the "
                   "shapes: an entry within 1e-9 Hz of the base's own rate is set to it and not clipped (own rates are "
                   "reachable), every other entry clipped by the same rule; the counts in each read's record"),
         why=("E135's ruling 7; clipping the own rates of arm L's neutral line would move it away from the base's "
              "saved run for no reason"),
         reading=("stands (ruling 6); the clip and past-ends counts of each read go beside each arm's class "
                  "(classes.json, 'counts': per wiring and window n_clipped, past_ends_below, past_ends_above, "
                  "n_outside)")),
    dict(id='line_pairs',
         point="'the line through the bottom and top thirds of the fit half's pairs, sorted by the mean of their two "
               "windows'",
         proposed=("the fit half is E136's of the dendrite flies read under a1 (E196's lock: 2023-06-24/1, "
                   "2023-07-19/1, 2023-07-19/2); its pairs every read pair (pair_read) of those flies on every loader "
                   "glomerulus, each fly's mean over its read repeats in each window; the order sorted stably by the "
                   "two windows' mean, split in three by np.array_split (sizes within one, the larger first); the line "
                   "through the bottom third's and the top third's (mean early, mean late)"),
         why="the entry's words; the planner's probe is reproduced in dF/F (0.845 and 0.035; 0.83 and 0.043)",
         reading=("replaced (ruling 7): the fit half's read pairs on E135's 28 glomeruli, the ones the curve, arm T and"
                  " the model's input have (step 0's by_unit; 484 pairs), otherwise as proposed; every loader "
                  "glomerulus beside (step 0's all_glomeruli, the draft's 519 pairs with VA4), turning nothing")),
    dict(id='stop',
         point="'r under 0.95 over the read pairs, or the halves' lines differ in the sign of b'",
         proposed=("r is Pearson's over every read pair of the seven dendrite flies of the lab's value against the "
                   "mean of the two windows, in the windows' unit; the halves are E136's fit and held-out halves; b's "
                   "sign by np.sign (a b of 0 its own); with the stop, the read list is arm T's 6 reads (Part I's 2, "
                   "step 1's 4) and the shapes are not run either (they are the line's)"),
         why="the entry's words",
         reading=("stands, read on the 28 (ruling 8): r over the read pairs of the seven dendrite flies on E135's 28 "
                  "glomeruli, the halves' lines on the 28; every loader glomerulus beside")),
    dict(id='levels',
         point="arm L: 'the base's own PN rates are taken as the mean of the two windows'",
         proposed=("m = the curve's inverse of each own rate; early (2 m + b) / (1 + a) and late a x early - b, so "
                   "that their mean is m; on E135's 28 glomeruli the m are the record's values rank for rank, in the "
                   "model's own arrangement (not the record's: arm L carries the fall onto the base's own rates, arm T "
                   "the flies' tables); the rates the curve of each level; every glomerulus (all the stage's) and "
                   "every odor set by pn_rates; the record read the neutral line (a 1, b 0: m in both)"),
         why="the only levels with mean m on the line"),
    dict(id='shapes',
         point="'the same mean fall as a pure scaling and as a pure subtraction, and the line at 1.5 times its fall'",
         proposed=("the line's mean fall at the fit half's pairs, (1 - a) e + b with e their mean early value; the "
                   "scaling late = s x early with (1 - s) e that fall; the subtraction late = early - c with c that "
                   "fall; the dose a' = 1 - 1.5 (1 - a), b' = 1.5 b; each placed about m as the line is; all read on "
                   "arm L's route at the fitted model, against arm L's record read there"),
         why="the entry names the mean fall, not the pairs it is taken over; the line's own pairs are its",
         reading=("stands, on ruling 7's pairs (ruling 10): the mean fall and the mean early value of the fit half's "
                  "read pairs on E135's 28 glomeruli")),
    dict(id='routes',
         point="'given to the fitted model's PN stage ... as E142's arm was' (arm T); arm L's route; 'no new hold'",
         proposed=("arm T on E196's imposed arm's route: E142's main arm on A1's own PN stage at the parameters of "
                   "E142's saved run on the wiring (APL on and off), A1's normalization; arm L and the shapes on E196 "
                   "step 2's read path at the base's saved megamat parameters (E195's start_of), pn_rates added to the "
                   "base's kwargs; so arms T and L at the fitted model run at different saved parameters, each read "
                   "against its own record read"),
         why=("the entry reads arm L's neutral line against 'each base's saved run', which for the family is E171's; "
              "arm T is E142's arm, at its saved run's parameters as E196 read it"),
         reading=("stands (ruling 11); every table that sets the arms side by side names each arm's route (score.csv, "
                  "window_errors.csv and placement.csv 'route', classes.json 'routes')")),
    dict(id='part_I',
         point=("'its read lies within a tolerance fixed in the lock of the saved run of E196's imposed arm'; "
                "'where route 1 does not return it, the arm's record read is its reference'"),
         proposed=("arm T's record read against E196's A1_imposed_record_megamat_<wiring> (E142's saved run, which "
                   "E196 returned exactly): on each wiring the boutons' and the claws' response rate of the window of "
                   "record (E179's reader, its curve set on each run's own window) within the stage's spread (0.015, "
                   "0.017); the KC somata's response rates beside. Exact agreement is not expected: arm T's record is "
                   "the lab window in single-sample noise units, E142's table E135's trial-noise units, and their "
                   "arrangements differ (Spearman 0.978 over the 476 entries). Arm L: 'returns it' where no entry of "
                   "the spike counts or responses differs in either condition"),
         why="the entry fixes the tolerance in the lock and names no measure; these are the measures the classes read",
         reading=("replaced in one part (ruling 12): arm T's record read is read through the curve, noise and criterion"
                  " set on E196's saved imposed read, as a window of it (`windows_reading` of E196's "
                  "combined_run(saved, ours, ours)), with the regions the same, and its boutons' and claws' response "
                  "rate is within 0.015 and 0.017 (as response rates) of the saved read's own (combined_run(saved, "
                  "saved, saved)); its value through its own curve (the draft's reading) and the somata's response "
                  "rates beside. Arm L's part stands")),
    dict(id='measures',
         point="'by E196's step 2's reader, with the stage's curve, noise and criterion set once on the arm's record "
               "read'",
         proposed=("E196's combined_run of the arm's record, early and late reads, read by E179's model_windows and "
                   "model_index on each wiring (its seed index in E179's wirings), the curve set on the record read's "
                   "window; the arm's record value 1 (one input in both windows)"),
         why="E196's reader, unchanged",
         reading=("stands, with ruling 13's precision: a wiring whose record, early and late reads do not keep the same"
                  " regions at a stage is not read there (no kept and no index at that stage, no class on the wiring: "
                  "the arm's class is 'not_read') and is named")),
    dict(id='beside',
         point="'the KC somata's responders, and megamat's boutons and claws in the early and the late window against "
               "that window's flies (E173's reader), as the change from the arm's record read'",
         proposed=("the somata: the model's KC response rate with APL on of the late read over the early read's; the "
                   "windows: E173's flies_for of the window and half and E136's StageLoss (strength by odor) on the "
                   "boutons and claws of each read and of the arm's record read, per wiring, on all flies and each "
                   "half, and the change read minus record"),
         why="E173's reader, unchanged",
         reading=("stands, with ruling 14's addition: a placement table at no extra read (placement.csv, classes.json "
                  "'placement'): per arm, wiring and measure each window's value over the arm's record read's, as the "
                  "mean PN rate on E135's 28 glomeruli (each read's table of PN rates), the response rates at the "
                  "boutons and the claws (the record read's through its own curve, the windows' through the record "
                  "read's) and the somata's response rate with APL on; arm T's rows state ruling 2's cause (D3)")),
    dict(id='classes',
         point="the classes' edges, and 'the boutons' fall alone'",
         proposed=("'makes': responders kept inside E173's 90 % interval (unrounded: 0.625 to 0.732, 0.456 to 0.578) "
                   "at both stages on both wirings with the index over 1 (strictly); 'a part': (1 - kept) / (1 - the "
                   "flies' value) at least 1/3 at both stages on both wirings; 'the boutons' fall alone': the boutons "
                   "'makes' on both wirings and the claws on neither; 'does not carry': the boutons keep 0.90 or more "
                   "on both wirings; the first that holds; a near-tie where the wirings differ on any"),
         why="the entry's classes; it does not define 'the boutons' fall alone'",
         reading=("replaced in one part (ruling 15): 'the boutons' fall alone' is the boutons a third of the way or "
                  "more on both wirings (0.893 or less kept) where 'a part' fails at the claws (over 0.835 on a "
                  "wiring); the near-tie test reads the boutons' third of the way and 'does not carry'; boutons between"
                  " 0.893 and 0.90 on both wirings have no class ('none'); the rest as proposed")),
    dict(id='letter',
         point=("'the first of (z), (a), (b), (c) that applies'; 'a near-tie: the wirings, or arms T and L, disagree; "
                "it is named and turns no letter'; arm T 'as a lead' under the stop rule"),
         proposed=("(z) where Part I fails (arm T's identity on either wiring); else the letter on which arms T and L "
                   "agree at the fitted model ((a) makes, (b) a part or the boutons alone, (c) does not carry); where "
                   "they disagree, no letter and the near-tie named; the family's arm L named beside where its class "
                   "differs; under the stop rule arm T's class is given as a lead with no letter"),
         why="the entry names no rule between the bases; arms T and L are both read at the fitted model",
         reading=("replaced (ruling 16): at the fitted model, each arm on both wirings, (z) where Part I fails; (a) "
                  "where both arms make the fall; (b) where both carry a part or more ('makes', 'part' or 'the boutons'"
                  " fall alone') and are not both 'makes'; (c) where both do not carry; else no letter, a near-tie "
                  "named with each arm's class. E205's gate (classes.json 'e205_gate'): met by (a), (b) or a near-tie, "
                  "not met by (z) or (c), pending until every listed read is done; a near-tie in which arm L does not "
                  "carry on both wirings is flagged ('arm_L_not_carry'), to be said in the Status and in chat. The "
                  "family's arm L is named beside where its class differs, turning nothing; under the stop rule arm T's"
                  " class is a lead, as proposed")),
    dict(id='shape_matters',
         point="(d) 'the line or the subtraction gives an index over 1 where the scaling does not'",
         proposed=("the index over 1 at both stages on both wirings for arm L at the fitted model (step 1) or the "
                   "subtraction (step 2), and not for the scaling"),
         why="the classes' 'index over 1' read at both stages and wirings"),
    dict(id='nearer_late',
         point="(e) 'the late read's error under the arm's record read's in the late window by more than the stage's "
               "spread, on both wirings against both halves'",
         proposed=("at the boutons and the claws both; (e) beside where any of step 1's arms (T at the fitted model, L "
                   "at both bases) is nearer late, the arms named; the shapes' named beside, giving no (e)"),
         why="the entry's (e) is megamat's boutons and claws together"),
    dict(id='lanes',
         point="the read order",
         proposed=("hal-1 and hal-2 by claims (E196's part_read); Part I's six first, then steps 1 and 2 once Part I's "
                   "verdict passes (identity.json, written by the lane that finds Part I done); a lane polls while "
                   "Part I runs elsewhere"),
         why="'If arm T's identity fails, it stops'"),
)

DISAGREEMENTS: Tuple[dict, ...] = (
    dict(id='D1', text=(
        "E196's imposed arm checks E142's saved table within 1e-9 Hz (50a3e7b: E142's M1 run was made on viki, its A1 "
        "PN rates 1.4e-14 Hz off hal's). Arm T's record identity compares two tables made in one process from one "
        "stage (the curve and E135's rank rule), so it is exact (0 entries differ); its read is compared with E196's "
        "saved imposed read by the tolerance of 'part_I', not entry for entry.")),
    dict(id='D2', text=(
        "The entry quotes the flies' intervals rounded (0.62 to 0.73 at the boutons); the code reads E173's unrounded "
        "values (0.6250 to 0.7320), as E196's step 2 did.")),
    dict(id='D3', text=(
        "The windows sit above the record (step0.json's levels, noise units): on the 417 of 476 entries a window "
        "replaces, the record's table averages 3.69, the early window 5.41 and the late 3.89. Two causes: the record "
        "averages every fly with the pair, read or not, a window only the flies that read it; and on the read pairs "
        "the lab window lies below the two windows' mean (4.13 against 4.43, r 0.98). Arm L takes the record as the "
        "windows' mean, as the entry says; arm T reads the levels as they are, so its early read lies above its record "
        "read. Information for the planner ('record_table' names the alternative), not a choice."),
         numbers=("the draft's (ba8b2bc): the read-pair means on every loader glomerulus; step 0's levels hold them "
                  "on E135's 28 since the rulings ('read_pairs'; 'read_pairs_all_glomeruli' beside)")),
)


def lock_draft(s0: Optional[Mapping] = None) -> dict:
    """The lock's draft: the definitions, step 0's numbers (`step0`), the read list and budget, the classes, outcomes
    and chances (under the rulings; the entry's first ones beside), E205's gate, the constants, the sources' sha256,
    the open points with the code's proposed readings (and 'reading', the reading as coded where a ruling replaced or
    added to it) and the disagreements (D1 to D3). Status 'draft': no model read runs under it."""
    s0 = step0() if s0 is None else dict(s0)
    lk196 = _read_json(E196_LOCK)
    rec = dict(
        experiment=EXPERIMENT, status='draft', script=SCRIPT, canonical_name=CANONICAL_NAME, planner=PLANNER,
        entry=ENTRY, spec_note=SPEC_NOTE,
        definitions=dict(
            windows=("E196's under amendment a1, from the shared directory's data/megamat_orn_pn_windows/"
                     "window_tables.csv: the seven dendrite flies' read pairs, with E136's halves. No trace is read "
                     "anew."),
            one_curve=("The record's dendrite table in the windows' unit, ranked onto the base's own PN rates on "
                       "E135's 28 glomeruli (E135's rule), kept as a monotone curve: interpolated between its points "
                       "and flat past its ends. The same curve reads every window and arm of a base."),
            arm_T=("Each window's dendrite table (E196's; a pair no fly reads keeps the record's value) through the "
                   "one curve, given to the fitted model's PN stage on the 28 glomeruli by olfsysm's pn_rates, as "
                   "E142's arm was. The other glomeruli keep the fitted model's own rates."),
            arm_L=("The fall as two numbers, late = a x early - b: the line through the bottom and top thirds of the "
                   "fit half's pairs, sorted by the mean of their two windows. The base's own PN rates are taken as "
                   "the mean of the two windows, and every glomerulus's early and late rates follow through the one "
                   "curve. Bases: the fitted model and the unrefitted family."),
            shapes=("At the fitted model: the same mean fall as a pure scaling and as a pure subtraction, and the line "
                    "at 1.5 times its fall."),
            reads=("Megamat at the half-second pulse, at the saved megamat factors with no new hold, on the "
                   "hemibrain's wiring and M1 (E196's step 2's rule). Each arm has its own record read through the "
                   "same route."),
            measures=("By E196's step 2's reader, with the stage's curve, noise and criterion set once on the arm's "
                      "record read: responders kept late over early and the form index at the boutons and the claws, "
                      "on the same regions in both windows."),
            beside=("The KC somata's responders, and megamat's boutons and claws in the early and the late window "
                    "against that window's flies (E173's reader), as the change from the arm's record read."),
            classes=("E196's. 'Makes the fall': inside the flies' intervals at both stages on both wirings (0.62 to "
                     "0.73 at the boutons, 0.456 to 0.578 at the claws), with the index over 1. 'A part': a third of "
                     "the way or more from the arm's record to the flies' at both stages on both wirings. 'Does not "
                     "carry': the boutons keep 0.90 or more on both wirings."),
            nearer_late=("The late read's error under the arm's record read's in the late window by more than the "
                         "stage's spread (0.015 at the boutons, 0.017 at the claws), on both wirings against both "
                         "halves."),
            near_tie="The wirings, or arms T and L, disagree. It is named and turns no letter.",
            budget='32 reads'),
        step0=s0, reads=s0['reads'], budget=READ_CAP, arms=list(ARMS), arm_words=ARM_WORDS, base_words=BASE_WORDS,
        wirings=list(WIRINGS), units=UNIT, stop_r=STOP_R, dose=DOSE, kept_not_carry=KEPT_NOT_CARRY,
        part_share=PART_SHARE, spreads=SPREADS, downstream=DOWNSTREAM, own_tol_hz=OWN_TOL_HZ,
        classes=CLASS_WORDS, letter_of_class=LETTER_OF_CLASS, carries=list(CARRIES), outcomes=OUTCOMES,
        chances=CHANCES, outcomes_entry=OUTCOMES_ENTRY, chances_entry=CHANCES_ENTRY,
        outcome_order=list(OUTCOME_ORDER), beside=list(BESIDE), follows=FOLLOWS, e205_gate=E205_GATE_WORDS,
        arm_L_flag=ARM_L_FLAG_WORDS, routes=ROUTE_WORDS, d3=D3_WORDS,
        sources=dict(e196_lock_sha256=lk196.get('sha256'), windows_sha256=s0['windows_file']['sha256'],
                     e135_glomeruli=s0['glomeruli'], e196_imposed_record=E196_IMPOSED_RECORD),
        open_points=[dict(p, status='proposed') for p in OPEN_POINTS],
        disagreements=[dict(x, status='proposed') for x in DISAGREEMENTS],
        realism=("Megamat only, at 10^-3 on both sides: no number involves paa, euc or -aPine, and no APL16 read is "
                 "made, so no band can be left. Hard to defend, named in advance: single samples about 1.7 s apart "
                 "read as windows; dF/F read as rates through one curve; the line carried to glomeruli that were not "
                 "recorded; each window run as its own half-second pulse."),
        holds=['no fit, no search, no input factor, no olfsysm change (pn_rates is the committed option)',
               'megamat at 10^-3 only; no APL16 read', 'no trace and nothing from Tom/2p_data is read anew'],
        commits=_commits(), host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = lock_sha(rec)
    return rec


def _is_ancestor(commit: str) -> bool:
    """Whether `commit` names a commit of this repository that HEAD contains (git merge-base --is-ancestor)."""
    import subprocess
    r = subprocess.run(['git', 'merge-base', '--is-ancestor', str(commit), 'HEAD'], cwd=H.HERE, capture_output=True,
                       text=True)
    return r.returncode == 0


def read_rulings(path: Optional[Path] = None) -> dict:
    """The planner's rulings on the open points and the disagreements (experiments/E204_rulings.json: 'planner',
    'when', 'applied_by' and 'rulings', a list of {'id', 'ruling', 'stands'} with 'code' naming the commit that
    implements a ruling that does not let the proposed reading stand, or adds to it). RuntimeError where a point or a
    disagreement has no ruling, a changed reading no code, or a code a commit HEAD does not contain."""
    path = RULINGS_COPY if path is None else Path(path)
    r = _read_json(path)
    if not r:
        raise RuntimeError(f'{path.name} is missing: the open points await a ruling')
    ruled = {x['id']: x for x in r.get('rulings', [])}
    missing = [p['id'] for p in (*OPEN_POINTS, *DISAGREEMENTS) if p['id'] not in ruled]
    if missing:
        raise RuntimeError(f'open points without a ruling: {missing}')
    changed = [i for i, x in ruled.items() if not x.get('stands') and not x.get('code')]
    if changed:
        raise RuntimeError(f'rulings that change a reading without the code that implements it: {changed}')
    unknown = sorted({str(x['code']) for x in ruled.values() if x.get('code') and not _is_ancestor(str(x['code']))})
    if unknown:
        raise RuntimeError(f'rulings whose code is not a commit HEAD contains: {unknown}')
    for k in ('planner', 'when', 'applied_by'):
        if not str(r.get(k, '')).strip():
            raise RuntimeError(f'{path.name} has no {k!r}')
    return r


def _ruled(p: Mapping, by: Mapping[str, Mapping]) -> dict:
    x = by[p['id']]
    return dict(p, status='ruled', ruling=x['ruling'], stands=bool(x.get('stands')),
                **({'code': x['code']} if x.get('code') else {}))


def lock_final() -> dict:
    """The final lock: the draft made again (its step 0 and read list must equal the committed draft's, else
    RuntimeError), its open points and disagreements given their rulings (`read_rulings`), status 'locked' and its
    sha256."""
    old = _read_json(LOCK_COPY)
    if old.get('status') != 'draft':
        raise RuntimeError(f'{LOCK_COPY.name} is not a draft ({old.get("status")!r})')
    rul = read_rulings()
    rec = lock_draft()
    for k in ('step0', 'reads'):
        a = {kk: v for kk, v in rec[k].items() if kk not in ('e142_preview',)} if k == 'step0' else rec[k]
        b = {kk: v for kk, v in old[k].items() if kk not in ('e142_preview',)} if k == 'step0' else old[k]
        if json.dumps(a, sort_keys=True) != json.dumps(b, sort_keys=True):
            raise RuntimeError(f"the draft's {k} changed since it was committed")
    by = {x['id']: x for x in rul['rulings']}
    rec.pop('sha256', None)
    rec['open_points'] = [_ruled(p, by) for p in rec['open_points']]
    rec['disagreements'] = [_ruled(p, by) for p in rec['disagreements']]
    rec.update(status='locked', rulings=dict(planner=rul['planner'], when=rul['when'], applied_by=rul['applied_by'],
                                             **({'source': rul['source']} if rul.get('source') else {})),
               draft_sha256=old.get('sha256'))
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = lock_sha(rec)
    return rec


def part_lock(log=print, final: bool = False) -> dict:
    """Writes the draft to experiments/E204_lock.json and results/.../lock_draft.json (the same bytes), or with `final`
    the final lock (`lock_final`) to experiments/E204_lock.json and results/.../lock.json. A final lock is not
    rewritten."""
    old = _read_json(LOCK_COPY)
    if old.get('status') == 'locked':
        raise PermissionError(f'{LOCK_COPY.name} is final: it is not rewritten')
    rec = lock_final() if final else lock_draft()
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    (results_dir() / (LOCK_NAME if final else DRAFT_NAME)).write_text(txt)
    if final:
        log(f'wrote the final lock {LOCK_COPY} (sha256 {rec["sha256"][:12]}); commit it before any read')
    else:
        s = rec['step0']
        log(f"wrote the draft {LOCK_COPY} ({len(rec['open_points'])} open points, proposed); stop rule "
            f"{s['stop']['stop']}: {s['stop']['why']}; {len(rec['reads'])} reads")
    return rec


# ---------------------------------------------------------------------------
# amendment a1: the lock amended by appending (E200's `amended_lock_text` and `write_amendment`, E190's `amended_lock`
# and `amended_from`), never made again

def a1_note_path() -> Path:
    """The saved rulings of amendment a1 (the shared directory's notes/E204_partI_rulings.md)."""
    return Path(DIRS['a1_note']) if 'a1_note' in DIRS else H.shared_dir() / A1_NOTE


def note_block(text: str) -> str:
    """The lock's block of the rulings note (section 3's fenced json after "**The lock's block**"), as written."""
    i = text.index("**The lock's block**")
    j = text.index('```json\n', i) + len('```json\n')
    return text[j:text.index('\n```', j)]


def check_a1_note() -> dict:
    """The saved note is the one ruled (its sha256 A1_NOTE_SHA256) and its lock's block is A1_RECORD_TEXT, word for
    word. RuntimeError otherwise."""
    p = a1_note_path()
    sha = _sha256_file(p)
    if sha != A1_NOTE_SHA256:
        raise RuntimeError(f'{p} has sha256 {sha}, not the ruled note\'s {A1_NOTE_SHA256}')
    if note_block(p.read_text(encoding='utf-8')) != A1_RECORD_TEXT:
        raise RuntimeError(f"{p}'s lock block is not A1_RECORD_TEXT")
    return dict(path=A1_NOTE, sha256=sha)


def a1_record(when: str) -> dict:
    """Amendment a1's block (AMENDMENT_A1, the note's sha256 filled) with its time filled: 'applied' "by hal <when>, as
    returned", `when` the time the lock is amended (YYYY-MM-DD HH:MM, which on 2026-12-22 fills the block's <TIME>
    alone). Every other entry as ruled."""
    rec = json.loads(json.dumps(AMENDMENT_A1))
    if A1_TIME_FIELD not in rec['applied']:
        raise RuntimeError(f"a1's 'applied' has no {A1_TIME_FIELD!r} to fill")
    rec['applied'] = rec['applied'].replace(A1_TIME_FIELD, str(when))
    if any(f in json.dumps(rec) for f in ('<TIME>', A1_SHA_FIELD)):
        raise RuntimeError('a marked field of a1 is not filled')
    return rec


def amended_lock_text(old_text: str, amendment: Mapping, previous_sha256: str) -> str:
    """The lock text `old_text` with `amendment` appended (E190's `amended_lock`: every earlier entry byte for byte, one
    'amendment_<id>' entry with its writing: time, host, commits, the previous lock's sha256, here the lock's own,
    `previous_sha256`); an id used before is refused (RuntimeError), and so is a text that would change an earlier
    entry (E190's `amended_from`)."""
    E190 = _E190()
    rec = E190.amended_lock(json.loads(old_text), amendment, previous_sha256)
    text = E190._lock_text(rec)
    if not text.startswith(old_text.rstrip()[:-1].rstrip()) or not E190.amended_from(text, old_text):
        raise RuntimeError('the amendment would change an earlier entry of the lock')
    return text


def write_amendment(amendment: Mapping, previous_sha256: str) -> dict:
    """An amendment written over the lock (`amended_lock_text`) to experiments/E204_lock.json and results/.../lock.json
    with the same bytes; refused unless both copies hold the same lock before it. Commit the copy."""
    old_text = LOCK_COPY.read_text()
    shared = results_dir() / LOCK_NAME
    if not shared.exists() or shared.read_text() != old_text:
        raise RuntimeError(f'{shared} is not {LOCK_COPY.name}: not amended')
    text = amended_lock_text(old_text, amendment, previous_sha256)
    LOCK_COPY.write_text(text)
    tmp = shared.with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, shared)
    return json.loads(text)


def part_amend_a1(log=print) -> dict:
    """Amendment a1 (its spec's item 2): on the committed final lock as locked (its own sha256
    A1_PREVIOUS_LOCK_SHA256), once (a second a1 is refused), with the saved note checked (`check_a1_note`): Part I's
    record as locked kept byte for byte as identity_as_locked.json (`keep_as_locked`; refused unless identity.json was
    made under that lock), the block (`a1_record` at this time) appended to both copies of the lock with the same bytes
    (`write_amendment`), identity.json removed, and read_list.csv written again with the 32 listed reads
    (`listed_reads`). No model read. Commit experiments/E204_lock.json before any read."""
    lock = require_lock_final()
    if A1_KEY in lock:
        raise RuntimeError('amendment a1 is in the lock already: a second a1 is refused')
    if amendments_of(lock):
        raise RuntimeError(f'the lock holds other amendments ({amendments_of(lock)}): a1 was ruled on the lock as locked')
    if lock.get('sha256') != A1_PREVIOUS_LOCK_SHA256:
        raise RuntimeError(f"the lock is {lock.get('sha256')}, not the one a1 was ruled on ({A1_PREVIOUS_LOCK_SHA256})")
    if list(AMENDMENT_A1['reads']) != [r['tag'] for r in a1_rows()]:
        raise RuntimeError(f"a1's reads {AMENDMENT_A1['reads']} are not a1_rows'")
    note = check_a1_note()
    kept = keep_as_locked(lock['sha256'])
    ident = results_dir() / 'identity.json'
    if ident.exists() and ident.read_bytes() != (results_dir() / IDENTITY_AS_LOCKED).read_bytes():
        raise RuntimeError(f'identity.json is not the record kept as {IDENTITY_AS_LOCKED}: not amended')
    rec = write_amendment(a1_record(_now()), lock['sha256'])
    if ident.exists():
        ident.unlink()
    rl = pd.DataFrame(listed_reads(rec))
    _write_csv(rl, 'read_list.csv')
    log(f"E204: amendment a1 written to {LOCK_COPY} and {results_dir() / LOCK_NAME} (file sha256 "
        f"{_sha256_file(LOCK_COPY)}; the lock's own sha256 {rec['sha256']}, as locked; over "
        f"{rec[A1_KEY]['writing']['previous_lock_sha256']}); note {note['sha256'][:12]}; Part I as locked kept as "
        f"{IDENTITY_AS_LOCKED} ({kept['sha256'][:12]}), identity.json removed; read_list.csv {len(rl)} reads. Commit "
        f"{LOCK_COPY.name} before any read")
    return rec


# ---------------------------------------------------------------------------
# the write-up's tables and the archive's parameters, from saved results and runs only (no trace read, no simulation)

E196_RESULTS = 'E196_input_pulse_windows'
E179_RESULTS = 'E179_fall_form'
# megamat's operating point, Remy's four megamat flies by her criterion (E134's lock, 'remy_megamat_criterion_rate';
# E166's FLIES_RATE): the saved models were held there, and the reads here make no new hold
FLIES_RATE = 0.0915
KEY_WORDS: Dict[str, str] = {
    'T_A1': 'arm T, the dendrite tables, at the fitted model',
    'L_A1': 'arm L, the fitted line, at the fitted model',
    'L_F': 'arm L, the fitted line, at the unrefitted family',
    'scaling_A1': 'the same mean fall as a pure scaling, at the fitted model',
    'subtraction_A1': 'the same mean fall as a pure subtraction, at the fitted model',
    'dose_A1': 'the line at 1.5 times its fall, at the fitted model',
    'E196_A1': "E196's step 2: the fitted model on each window's measured ORN-terminal input",
    'E196_F': "E196's step 2: the unrefitted family on each window's measured ORN-terminal input",
    'E196_A1_imposed': "E196's imposed arm: the dendrite tables ranked onto the fitted model's own PN rates (a lead)",
}
E196_ROUTE_WORDS: Dict[str, str] = {
    'A1': "E196 step 2's read path at the base's saved megamat parameters, each window's ORN-terminal input",
    'F': "E196 step 2's read path at the base's saved megamat parameters, each window's ORN-terminal input",
    'A1_imposed': "E142's saved run's parameters, the window's dendrite table rank for rank (E196's imposed arm)"}
WRITEUP_STAGE_PARAMS: Tuple[str, ...] = ('pn_inhadd', 'pn_inhsc', 'ln_inhsc', 'ln_inhadd', 'pn_tanhsc')
VARIANT_PARAMS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                   'wKCKC_scale')


def other_results(experiment: str) -> Path:
    """<shared>/results/<experiment>/ of another experiment, not created (DIRS[experiment] in tests)."""
    return Path(DIRS[experiment]) if experiment in DIRS else H.shared_dir() / 'results' / experiment


def flies_index(path: Optional[Path] = None) -> Dict[str, Dict[str, float]]:
    """The flies' form index at the boutons and the claws with its 90 % interval, from E179's flies_index.json
    (stages.<stage>.index, lo, hi): the values E196's note and this entry's table quote (1.256, 1.168 to 1.380 at the
    boutons; 1.397, 1.278 to 1.517 at the claws)."""
    p = Path(path) if path is not None else other_results(E179_RESULTS) / 'flies_index.json'
    st = json.loads(p.read_text())['stages']
    return {s: dict(index=float(st[s]['index']), lo=float(st[s]['lo']), hi=float(st[s]['hi'])) for s in STAGES}


def third_edge(stage: str, flies: Mapping[str, Mapping[str, float]] = DOWNSTREAM,
               base_value: float = BASE_VALUE) -> float:
    """The responders kept a third of the way from the arm's record (`base_value`) to the flies' at a stage: 0.893 at
    the boutons, 0.835 at the claws (CLASS_WORDS 'boutons_alone', ruling 15)."""
    return base_value - PART_SHARE * (base_value - float(flies[stage]['late_over_early']))


def kept_table(score: pd.DataFrame, e196_step2: Optional[pd.DataFrame] = None,
               flies: Mapping[str, Mapping[str, float]] = DOWNSTREAM,
               findex: Optional[Mapping[str, Mapping[str, float]]] = None,
               classes: Optional[Mapping[str, Mapping]] = None, base_value: float = BASE_VALUE) -> pd.DataFrame:
    """score.csv's rows (each arm, wiring and stage: responders kept late over early and the form index) and E196's
    step2.csv's beside them (key 'E196_<base>', source E196), with the flies' kept and its interval (`flies`), the share
    of the way from the arm's record to the flies' ((base_value - kept) / (base_value - the flies')), whether it is a
    third or more, the kept value at a third (`third_edge`) and the margin past it (that value less kept: over 0 the
    arm is past the third by that much), whether kept lies inside the flies' interval, the flies' index and interval
    (`findex`, E179's), whether the index is over 1 and inside that interval, and each E204 arm's class
    (classes.json's 'classes')."""
    cols = ['key', 'route', 'wiring', 'stage', 'kept', 'index', 'early', 'late']
    s = score[[c for c in cols + ['record'] if c in score.columns]].copy()
    s.insert(0, 'source', EXPERIMENT)
    parts = [s]
    if e196_step2 is not None and len(e196_step2):
        e = e196_step2.copy()
        e['key'] = 'E196_' + e['base'].astype(str)
        e['route'] = e['base'].astype(str).map(E196_ROUTE_WORDS)
        e = e[[c for c in cols if c in e.columns]]
        e.insert(0, 'source', E196_RESULTS)
        parts.append(e)
    df = pd.concat(parts, ignore_index=True)
    df['words'] = df['key'].map(KEY_WORDS)
    df['flies_kept'] = df['stage'].map({k: float(v['late_over_early']) for k, v in flies.items()})
    df['flies_lo'] = df['stage'].map({k: float(v['lo']) for k, v in flies.items()})
    df['flies_hi'] = df['stage'].map({k: float(v['hi']) for k, v in flies.items()})
    df['share'] = (base_value - df['kept']) / (base_value - df['flies_kept'])
    df['third'] = df['share'] >= PART_SHARE
    df['third_edge'] = df['stage'].map({k: third_edge(k, flies, base_value) for k in flies})
    df['margin'] = df['third_edge'] - df['kept']
    df['inside'] = (df['kept'] >= df['flies_lo']) & (df['kept'] <= df['flies_hi'])
    if findex:
        df['flies_index'] = df['stage'].map({k: v['index'] for k, v in findex.items()})
        df['flies_index_lo'] = df['stage'].map({k: v['lo'] for k, v in findex.items()})
        df['flies_index_hi'] = df['stage'].map({k: v['hi'] for k, v in findex.items()})
        df['index_inside'] = (df['index'] >= df['flies_index_lo']) & (df['index'] <= df['flies_index_hi'])
    df['index_over_1'] = df['index'] > 1
    if classes:
        df['class'] = df['key'].map({k: v.get('cls') for k, v in classes.items()})
    return df


def _find_read_file(name: str) -> Path:
    """A saved read's file in read_dirs (the first folder that holds it); FileNotFoundError otherwise."""
    d = next((Path(x) for x in read_dirs() if (Path(x) / name).exists()), None)
    if d is None:
        raise FileNotFoundError(f'{name} not in {[str(x) for x in read_dirs()]}')
    return d / name


def max_counts(tag: str) -> Dict[str, int]:
    """A saved read's largest spike count per KC and odor with APL on and with APL off (its <tag>_on_ and
    <tag>_acute_off_spike_counts.parquet)."""
    return {c: int(np.nanmax(pd.read_parquet(_find_read_file(f'{tag}_{f}_spike_counts.parquet')).to_numpy(
        dtype=float))) for c, f in (('on', 'on'), ('off', 'acute_off'))}


def realism_table(reads: pd.DataFrame, rl: pd.DataFrame, counts=None) -> pd.DataFrame:
    """One row per listed read that is done, in the list's order: its arm, base, window, wiring and kind; the KC
    somata's response rate with APL on and with APL off over megamat's KC-odor entries (the reads' 'rate_on',
    'rate_off': two spikes or more), their ratio (off over on), the APL-on rate less the flies' operating point
    (FLIES_RATE), and the largest spike count with APL on and off (`counts`, default `max_counts`)."""
    counts = max_counts if counts is None else counts
    r = reads.assign(tag=reads['tag'].astype(str)).drop_duplicates('tag', keep='last').set_index('tag')
    rows = []
    for _, lr in rl.sort_values('order').iterrows():
        t = str(lr['tag'])
        if t not in r.index:
            continue
        on, off = float(r.loc[t, 'rate_on']), float(r.loc[t, 'rate_off'])
        mx = counts(t)
        rows.append(dict(tag=t, key=f"{lr['arm']}_{lr['base']}", arm=lr['arm'], base=lr['base'], window=lr['window'],
                         wiring=lr['wiring'], kind=lr['kind'], part=str(lr['part']), rate_on=on, rate_off=off,
                         ratio=off / on if on else float('nan'), flies_rate=FLIES_RATE,
                         rate_on_minus_flies=on - FLIES_RATE, max_count_on=mx['on'], max_count_off=mx['off'],
                         queue_commit=r.loc[t].get('queue_commit'), time=r.loc[t].get('time')))
    return pd.DataFrame(rows)


def errors_table(we: pd.DataFrame, spreads: Mapping[str, float] = SPREADS) -> pd.DataFrame:
    """window_errors.csv per arm, window and stage: over the four cells of the two halves and two wirings the change
    from the arm's record read (lower: nearer that window's flies) at its least and most, the cells nearer by more than
    the stage's spread ('n_nearer') and further by more than it ('n_further'); beside, against all the flies, the
    record read's error, the window read's and the change on each wiring."""
    rows = []
    for (k, win, st), g in we.groupby(['key', 'window', 'stage'], sort=False):
        h = g[g['half'].isin(HALVES)]
        sp = float(spreads[st])
        a = g[g['half'] == 'all'].set_index('wiring')
        r = dict(key=k, window=win, stage=st, spread=sp, change_min=float(h['change'].min()),
                 change_max=float(h['change'].max()), n_cells=int(len(h)), n_nearer=int((h['change'] < -sp).sum()),
                 n_further=int((h['change'] > sp).sum()))
        for w in WIRINGS:
            for c in ('record', 'read', 'change'):
                r[f'{c}_all_{w}'] = float(a.loc[w, c]) if w in a.index else float('nan')
        rows.append(r)
    return pd.DataFrame(rows)


def _span(x: pd.Series) -> List[float]:
    return [float(x.min()), float(x.max())]


def writeup_record(kept: pd.DataFrame, realism: pd.DataFrame, errors: pd.DataFrame, classes: Mapping,
                   identity: Mapping) -> dict:
    """writeup.json's body: per key (each arm and E196's beside) and stage the ranges over the wirings of kept, the
    index and the share of the way, the least margin past a third, and the counts inside the flies' intervals; E196's
    base reads' range of kept over both stages (the saved models on the ORN terminals' windows); per arm the KC
    somata's APL-on response rate in its record, early and late reads; per arm and window the cells of (e) nearer and
    further beyond the spread; the letter with a1's marking, E205's gate and (d) (classes.json); Part I as locked and
    under a1 (identity.json)."""
    arms = {}
    for k, g in kept.groupby('key', sort=False):
        st = {}
        for s, gs in g.groupby('stage', sort=False):
            st[str(s)] = dict(kept=_span(gs['kept']), index=_span(gs['index']), share=_span(gs['share']),
                              margin_min=float(gs['margin'].min()), inside=int(gs['inside'].sum()),
                              third=int(gs['third'].sum()), rows=int(len(gs)),
                              index_inside=int(gs['index_inside'].sum()) if 'index_inside' in gs else None)
        arms[str(k)] = dict(source=str(g['source'].iloc[0]), words=KEY_WORDS.get(str(k)), stages=st,
                            cls=(classes.get('classes', {}).get(str(k)) or {}).get('cls'))
    base = kept[kept['key'].isin(['E196_A1', 'E196_F'])]
    rates = {}
    for k, g in realism.groupby('key', sort=False):
        rates[str(k)] = {str(w): _span(gw['rate_on']) for w, gw in g.groupby('window', sort=False)}
    for k in [x for x in arms if x.split('_', 1)[0] in SHAPES]:
        rec = realism[(realism['key'] == 'L_A1') & (realism['window'] == 'record')]
        if len(rec):
            rates.setdefault(k, {})['record'] = _span(rec['rate_on'])
    errs = {}
    for (k, win), g in errors.groupby(['key', 'window'], sort=False):
        errs.setdefault(str(k), {})[str(win)] = {str(s): dict(change=[float(r['change_min']), float(r['change_max'])],
                                                              nearer=int(r['n_nearer']), further=int(r['n_further']),
                                                              cells=int(r['n_cells']))
                                                 for s, r in g.set_index('stage').iterrows()}
    out = classes.get('outcome') or {}
    al = identity.get('as_locked') or {}
    return dict(
        arms=arms, e196_base_reads_kept=_span(base['kept']) if len(base) else None,
        somata_rate_on=rates, flies_rate=FLIES_RATE, window_errors=errs,
        letter=dict(letter=out.get('letter'), letter_text=classes.get('letter_text') or out.get('letter_text'),
                    as_locked=classes.get('as_locked'), as_locked_words=classes.get('as_locked_words'),
                    beside=out.get('beside'), shape_matters=classes.get('shape_matters'),
                    e205_gate=classes.get('e205_gate'), e205_gate_as_locked=classes.get('e205_gate_as_locked')),
        part_i=dict(ok=identity.get('ok'), ok_as_locked=identity.get('ok_as_locked'), amendment=identity.get('amendment'),
                    as_locked={w: (v.get('stages') or {}) for w, v in (al.get('T') or {}).items()},
                    route={w: (v.get('route') or {}) for w, v in (identity.get('T') or {}).items()}),
        third_edges={s: third_edge(s) for s in STAGES})


def part_writeup(log=print) -> dict:
    """The write-up's tables from the score's results, the reads' rows and the saved runs (no trace read, no
    simulation): writeup_kept.csv (`kept_table` of score.csv with E196's step2.csv beside and E179's flies' index),
    writeup_realism.csv (`realism_table`), writeup_errors.csv (`errors_table` of window_errors.csv) and writeup.json
    (`writeup_record`, with the host, time and commits). Refused until the score is complete."""
    res = results_dir()
    classes = _read_json(res / 'classes.json')
    if not classes.get('complete'):
        raise RuntimeError('classes.json is not complete: the write-up waits for every listed read and the score')
    e196 = other_results(E196_RESULTS) / 'step2.csv'
    kept = kept_table(pd.read_csv(res / 'score.csv'), pd.read_csv(e196) if e196.exists() else None,
                      findex=flies_index(), classes=classes.get('classes'))
    _write_csv(kept, 'writeup_kept.csv')
    real = realism_table(reads_table(), read_list())
    _write_csv(real, 'writeup_realism.csv')
    errs = errors_table(pd.read_csv(res / 'window_errors.csv'))
    _write_csv(errs, 'writeup_errors.csv')
    rec = dict(writeup_record(kept, real, errs, classes, _read_json(res / 'identity.json')),
               lock_sha256=classes.get('lock_file_sha256') or classes.get('lock_sha256'), host=_host(), time=_now(),
               commits=_commits())
    _write_json(res / 'writeup.json', rec)
    log(f'E204 writeup: {len(kept)} kept rows, {len(real)} reads, {len(errs)} error rows; '
        f"{rec['letter']['letter_text']} ({rec['letter']['as_locked_words']})")
    return rec


def stage_params(arm: Mapping) -> Dict[str, float]:
    """The PN stage's global parameters a read ran at (WRITEUP_STAGE_PARAMS, absolute values), from its arm's record:
    arm T's port identity (E142's saved run's stage), arm L's and the shapes' stage port (the base's own)."""
    p = ((arm.get('stage') or {}).get('port') or {}).get('params') or (arm.get('port_identity') or {}).get('params')
    if not p:
        raise KeyError("the arm's record holds no PN stage parameters ('stage.port' or 'port_identity')")
    return {k: float(p[k]) for k in WRITEUP_STAGE_PARAMS}


def input_words(arm: str, window: str, a: Optional[float] = None, b: Optional[float] = None) -> str:
    """What a read's PN stage was given (variants.csv's 'input'); every read takes the megamat ORN input of record."""
    if arm == 'T' and window == ROUTE_WINDOW:
        return ("the megamat ORN input of record; the fitted model's PN stage given E135's dendrite record in "
                "trial-noise units (E196's imposed_dendrites('record')) ranked onto its own PN rates on E135's 28 "
                "glomeruli, at E142's saved run's parameters (amendment a1's route read)")
    if arm == 'T':
        what = ("the record's dendrite table (the lab window)" if window == 'record' else
                f"the {window} window's dendrite table (the record's value where no fly reads a pair)")
        return (f"the megamat ORN input of record; the fitted model's PN stage given {what} of "
                f"data/{WINDOWS_DATA}/window_tables.csv in single-sample noise units through the one curve on E135's "
                "28 glomeruli, at E142's saved run's parameters")
    line = (f'the neutral line (a {a:g}, b {b:g})' if window == 'record' else
            f'late = a x early - b (a {a:.4f}, b {b:.4f})')
    return (f"the megamat ORN input of record; the base's own PN rates taken as the windows' mean and every "
            f"glomerulus's {window} rate by {line} through the one curve, at the base's saved megamat parameters")


def variant_rows(read_dir: Path, reads: pd.DataFrame, rl: pd.DataFrame,
                 kwargs_by_base: Mapping[str, Mapping]) -> pd.DataFrame:
    """One row per saved read (read_dir's <tag>_run.json) for the model-output archive's params.csv: its listed read
    (part, arm, base, line, window, wiring, kind, route, record_tag), the saved run whose parameters it used, every
    parameter as an absolute value with APL on and off (off_), the PN stage's global parameters it ran at
    (`stage_params`; where the base's kwargs give pn_inhadd and pn_inhsc they must agree), arm L's line (line_a,
    line_b), its input (`input_words`) and the sha256 of its ORN input, of its table of PN rates, of its dendrite
    record and of its curve, its response rates, spike counts' maxima and entries that differ from the saved run, the
    clip counts, and the reads table's host, lane, time and commits. ValueError for a run with no row in the reads or
    the list."""
    rd = Path(read_dir)
    reads = reads.assign(tag=reads['tag'].astype(str)).drop_duplicates('tag', keep='last').set_index('tag')
    rl = rl.assign(tag=rl['tag'].astype(str)).set_index('tag')
    rows, unread = [], []
    for q in sorted(rd.glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if tag not in reads.index or tag not in rl.index:
            unread.append(tag)
            continue
        row, lr = reads.loc[tag], rl.loc[tag]
        arm, base, window = str(lr['arm']), str(lr['base']), str(lr['window'])
        ar = d.get('arm_record') or {}
        sp = stage_params(ar)
        kw = dict(kwargs_by_base.get(base) or {})
        for k in ('pn_inhadd', 'pn_inhsc'):
            if k in kw and not np.isclose(float(kw[k]), sp[k], rtol=1e-12, atol=0):
                raise ValueError(f"{tag}: the stage's {k} {sp[k]} is not {base}'s {kw[k]}")
        p, poff = d['params'], d['params_off']
        orn = rd / f'{tag}_orn.parquet'
        mx = {c: int(np.nanmax(pd.read_parquet(rd / f'{tag}_{f}_spike_counts.parquet').to_numpy(dtype=float)))
              for c, f in (('on', 'on'), ('off', 'acute_off'))}
        clip = ar.get('clip') or {}
        ends = ar.get('past_ends') or {}
        a, b = ar.get('a'), ar.get('b')
        r = dict(tag=tag, variant=tag, base=base, model=d.get('model'), arm=arm, line=lr.get('line'),
                 line_a=None if a is None else float(a), line_b=None if b is None else float(b), step=str(lr['part']),
                 part=str(lr['part']), kind=lr['kind'], window=window, panel=d.get('panel', PANEL),
                 wiring=str(lr['wiring']), route=str(lr['route']), route_words=ROUTE_WORDS[str(lr['route'])],
                 record_tag=lr['record_tag'], start=base, start_run=d.get('start_run'), hold=d.get('hold'),
                 subdir='read', reading=d.get('reading', 'read'), units=ar.get('units'),
                 input=input_words(arm, window, a, b),
                 input_sha256=_frame_sha(pd.read_parquet(orn)) if orn.exists() else None,
                 table_sha256=ar.get('table_sha256'), dendrites=ar.get('dendrites'),
                 dendrites_sha256=ar.get('dendrites_sha256'), record_sha256=ar.get('record_sha256'),
                 curve_sha256=(ar.get('curve') or {}).get('sha256'),
                 **{c: float(p[c]) for c in VARIANT_PARAMS}, **{f'off_{c}': float(poff[c]) for c in VARIANT_PARAMS},
                 **sp, rate_on=float(row['rate_on']), rate_off=float(row['rate_off']), max_count_on=mx['on'],
                 max_count_off=mx['off'], differ_on=int(row['differ_on']), differ_off=int(row['differ_off']),
                 clip_n_clipped=clip.get('n_clipped'), past_ends_below=ends.get('below'),
                 past_ends_above=ends.get('above'), lock_sha256=d.get('lock_sha256'))
        what = 'the route read' if window == ROUTE_WINDOW else (
            'the record read' if window == 'record' else f'the {window} read')
        r['kind_words'] = (f"{ARM_WORDS[arm]}; {BASE_WORDS[base]}; {what}: {r['input']}; at {d.get('start_run')}'s "
                           "parameters, no new hold")
        r.update({k: row.get(k) for k in ('host', 'lane', 'time', 'queue_commit', 'pyolfsysm_commit')})
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} saved runs have no row in the reads or the list: {sorted(unread)[:5]}')
    if not rows:
        raise FileNotFoundError(f'no <tag>_run.json under {rd}')
    return pd.DataFrame(rows)


def provenance_record(variants: pd.DataFrame, kwargs_by_base: Mapping[str, Mapping]) -> dict:
    """provenance.json for the archive: the script, the lock (its own sha256 as locked, the amended file's sha256,
    the draft's, amendment a1's block), each part's record (host, time, lock, commits) from its JSON, the rulings' and
    the diagnosis' notes, the bases' kwargs (`bases`, by name, which archive_tools/migrate_model_output_params.py
    reads), the routes, the reads' commits, the window tables' sha256 and how to regenerate."""
    res = results_dir()
    lock = _read_json(res / LOCK_NAME)
    parts = {}
    for name in ('step0.json', IDENTITY_AS_LOCKED, 'identity.json', 'classes.json', 'writeup.json'):
        rec = _read_json(res / name)
        parts[name] = {k: rec.get(k) for k in ('host', 'time', 'lock_sha256', 'amendment', 'ok', 'ok_as_locked',
                                               'commits') if k in rec}
    wt = windows_path()
    commits = variants[['queue_commit', 'pyolfsysm_commit']].drop_duplicates().to_dict(orient='records')
    lf = res / LOCK_NAME
    return dict(
        experiment=EXPERIMENT, script=SCRIPT, canonical_name=CANONICAL_NAME, entry=ENTRY, spec_note=SPEC_NOTE,
        rulings=['notes/E204_rulings.md', A1_NOTE], diagnosis='notes/E204_partI_diagnosis.md',
        lock=dict(path=f'results/{EXPERIMENT}/{LOCK_NAME}', copy=f'experiments/{LOCK_COPY.name}',
                  status=lock.get('status'), sha256=lock.get('sha256'), draft_sha256=lock.get('draft_sha256'),
                  file_sha256=_sha256_file(lf) if lf.exists() else None, amendment_a1=lock.get(A1_KEY)),
        parts=parts, bases={str(b): dict(kw) for b, kw in kwargs_by_base.items()}, base_words=BASE_WORDS,
        arm_words=ARM_WORDS, routes=ROUTE_WORDS,
        reads=dict(n=int(len(variants)), list=f'results/{EXPERIMENT}/read_list.csv', commits=commits,
                   tables=sorted(p.name for p in res.glob('reads_*.csv'))),
        window_tables=dict(path=f'data/{WINDOWS_DATA}/window_tables.csv',
                           sha256=_sha256_file(wt) if wt.exists() else None),
        regenerate=(f"./venv/bin/python -u -m experiments.{EXPERIMENT} --part read --lane <host>-<n> at the read's "
                    "queue_commit (variants.csv), under the lock as amended by a1 (results/.../lock.json), after "
                    "--part plan; --part identity reads Part I, --part score the arms"),
        written=_now(), host=_host(), **{f'written_{k}': v for k, v in _commits().items()})


def part_variants(log=print) -> pd.DataFrame:
    """The model-output archive's parameters of every saved read (no simulation): variants.csv (`variant_rows` on
    outputs/<EXPERIMENT>/read/ with the reads tables, the read list and each base's kwargs, E196's `base_kwargs`) and
    provenance.json (`provenance_record`) in results/<EXPERIMENT>/."""
    rl, reads = read_list(), reads_table()
    kw = {b: _E196().base_kwargs(b, WIRINGS) for b in sorted(set(rl['base'].astype(str)))}
    df = variant_rows(local_dir('read'), reads, rl, kw)
    _write_csv(df, 'variants.csv')
    _write_json(results_dir() / 'provenance.json', provenance_record(df, kw))
    log(f'E204 variants: {len(df)} reads, variants.csv and provenance.json ({_now()})')
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('step0', 'lock', 'amend_a1', 'plan', 'list', 'read', 'identity', 'score', 'writeup',
                             'variants'))
    ap.add_argument('--final', action='store_true', help='with --part lock: the final lock from the rulings')
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB)
    a = ap.parse_args(argv)
    log = lambda m: print(m, flush=True)
    if a.part == 'lock':
        part_lock(log=log, final=a.final)
        return
    if a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, log=log)
        return
    dict(step0=part_step0, amend_a1=part_amend_a1, plan=part_plan, list=part_list, identity=part_identity,
         score=part_score, writeup=part_writeup, variants=part_variants)[a.part](log=log)


if __name__ == '__main__':
    main()

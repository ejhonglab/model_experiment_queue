#!/usr/bin/env python3
"""E168, the mixtures' rise over their dilutions at the saved settings: whether the weaker antennal-lobe
normalization's cost at weak stimuli shows on measured dilutions, on both mixture panels (experiment_priorities.md,
E168; proposed by atlas's Fable planner, claude-fable-5-2, 2026-12-07 09:30; moved by atlas on Tom's word of 2026-12-07
about 09:40, planned by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 09:38; claimed by atlas
2026-12-07 09:58).

No simulation, no fit, no search: the flies' recordings (E137's committed lock and reduced per-trial files) and saved
model runs only (E134's step-3 runs, E150's 27 saved settings, E158's grid, E144's male calyces, E134's five other
models; E160's loaders). The mixtures stay held out; the read is a description that gates nothing, chooses no setting
and changes no class of record.

Definitions (the entry's; fixed in experiments/E168_lock.json before any setting's rise is read):
- the dilutions: each mixture ('kmix', 'cmix') at -2, -1 and 0 (log10 of its dilution), the panel's stimuli
  '<panel>-2', '<panel>-1', '<panel>0'; the model's input at each the lab's measured ORN response (E134's mixture input);
- the rise: for a panel, the response rate at 0 over that at -2 (APL on); beside, -1 over -2 and the same two ratios of
  the mean response (`rise_row`, E137's `_rise` with the responders at -2 counted);
- the flies' reading (`FLY_READINGS`): E137's, under its committed lock: the uploaded table's trials (each stimulus's
  first block) in baseline-noise units on megamat's footing, at megamat's soma criterion; one rise per fly; beside, the
  first presentations and session z;
- the model's reading of record (`MODEL_READINGS`): E137's re-score of a run (the reading's quantile curve set per
  wiring on the flies' pooled trial means, the flies' trial noise, the flies' criterion); beside, raw counts (two or
  more spikes) and the curve set on the components' second block;
- the measured range: from the lowest fly's rise to the highest;
- the allowance: each fly's rise over its own fall of the components from their first block to their second (E137's
  position table: the median over the components of the second block's response rate over the first's, in the
  reading's units); a construction, not a measurement;
- the settings (`settings`): the family as fitted and E150's 27 saved settings on all eight wirings, E158's 16 new grid
  cells (its 8 saved cells are saved settings); beside, the male calyces' saved runs and E134's five other models;
- the ladder (`LADDER`): the family's calyx at the additive term 31.4 (the family held), 100, 314, 1000 and 3141;
- a change (`paired_change`): the log of a setting's rise minus the log of the family held's (a male calyx's setting:
  its calyx's own family's), wiring by wiring, with its mean and standard error over the wirings;
- silent at -2: a model wiring on which fewer than MIN_RESPONDERS KCs respond at -2 has no rise by that reading; it is
  listed with its counts and counted as above every fly.

The names of the readings (`reading_name`, `move_name`; descriptions, no class of record made or changed):
"flatter than the flies", "steeper than measured", "steeper than the flies", "inside"; "steepens the rise",
"flattens it", "does not move it"; a near-tie (rule 5) where the name differs between the reading of record and raw
counts. Outcomes (`outcome`): the first of (z), (d), (a), (b), (c) that applies, by the reading of record; (e) to (i)
beside (`beside_e` ... `beside_i`).

Parts (CLI `--part`):
- lock (part L): experiments/E168_lock.json and results/E168_mixture_dilution_rise/lock.json, byte-identical, with
  the sha256 of its contents inside ('sha256': of the JSON without 'sha256', 'time' and 'host', E161's rule), the run
  inventory (every setting's mixture runs with their files' digest; no rise read); refuses if any part's statistic
  exists; commit it first;
- identities (part L, after the committed lock): (1) every fly's rise returns E137's rise.csv under every reading and
  units; (2) the family as fitted and held, and E134's five other models, return E137's rise on every wiring by each of
  E137's readings and raw counts through this path; (3) three settings' view errors at the control mixtures (the
  family held, E139:F_inhadd1000, E136:A1, on T) return E150's views/errors.parquet through this path; identity.csv
  and identity.json. No setting's rise beyond these is read;
- rulings: the planner's rulings on the lock's OPEN_POINTS (RULINGS, None until ruled), experiments/E168_rulings.json and
  results/.../rulings.json, byte-identical; parts F, M, N, G and the score refuse without it;
- f (part F): the flies, each fly's rise and allowance at each panel, the first presentations and session z beside;
- m (part M): every setting's rise on every wiring at each panel by every model reading, its response rates at the
  three dilutions, its responders at -2, its overall response rate (the operating point) and its realism flags;
- n (part N): every setting's change from its family; the ladder's steps; on the grid the change with the rung at
  each of the eight calyx cells and the changes with the KC-KC dose and with APL->bouton at each rung;
- g (part G): for the ladder's settings the rise of the summed response in the measured ORN input, at the model's PN
  dendrites (beside), PN boutons, claws and somata;
- score (part S): the names, the outcome and (e) to (i), with the price on the APL effect and the realism marks;
  classes.json, score_*.csv, tables.md.

Outputs: <shared>/results/E168_mixture_dilution_rise/ (lock.json, identity.csv, identity.json, rulings.json,
part_*.csv, score_*.csv, classes.json, tables.md, provenance_<part>.json); outputs/E168_mixture_dilution_rise/ (the
E143 reference cache of identity 3).

Holds (CLAUDE.md, the entry): no model is run; no olfsysm change; no input factor changed or searched; no connectome
table; Yang's processed products not read; Remy's processed data without the bouton fly 2022-10-21 fly02 and without
her older megamat soma flies; the mixtures enter no loss; no measure, gate, yardstick or class of record changes; the
megamat stage error is not scored again; no setting is chosen, removed or made a base.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E168_mixture_dilution_rise --part lock      # then commit the lock
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E168_mixture_dilution_rise \\
        --part identities
    ./venv/bin/python -u -m experiments.E168_mixture_dilution_rise --part rulings   # once ruled; then commit
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E168_mixture_dilution_rise \\
        --part f|m|n|g|score
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E168_mixture_dilution_rise'
SCRIPT = 'experiments/E168_mixture_dilution_rise.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E168_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E168_rulings.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 09:38'
ENTRY = ("experiment_priorities.md item E168 (proposed by atlas's Fable planner, claude-fable-5-2, 2026-12-07 09:30; "
         "moved by atlas on Tom's word of 2026-12-07 about 09:40; claimed by atlas 2026-12-07 09:58)")

PANELS: Tuple[str, ...] = ('kmix', 'cmix')
DILUTIONS: Tuple[int, ...] = (-2, -1, 0)
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS

# the flies' readings: name -> (E137 reading, units); 'record' first
FLY_READINGS: Dict[str, Tuple[str, str]] = {
    'record': ('components_first_block', 'noise'),
    'first_presentations': ('first_presentations', 'noise'),
    'session_z': ('as_uploaded', 'z'),
}
# the model's readings: name -> (E137 reading the curve and noise are set on, units); 'raw' has no curve or noise
MODEL_READINGS: Dict[str, Optional[Tuple[str, str]]] = {
    'record': ('components_first_block', 'noise'),
    'raw': None,
    'second_block': ('components_second_block', 'noise'),
}
RECORD = 'record'
RAW = 'raw'
RISE = 'rate_0_over_m2'          # the rise; the other ratios beside
RISE_COLUMNS: Tuple[str, ...] = ('rate_0_over_m2', 'rate_m1_over_m2', 'rate_mix0_over_components', 'mean_0_over_m2',
                                 'mean_m1_over_m2', 'mean_mix0_over_components')
MIN_RESPONDERS = 10              # "silent at -2": fewer KCs than this respond at -2
NAME_SHARE = 6 / 8               # the names: on six of the eight wirings (E160's need_of: three of four)
MIN_NAME_WIRINGS = 4             # fewer wirings: values and no name (E160's MIN_CLASS_WIRINGS)
MOVE_SHARE = 7 / 8               # "steepens" / "flattens": the sign on seven of the eight
MOVE_SE = 2.0                    # ... and the mean change beyond twice its standard error
IDENTITY_TOL = 1e-9

FLATTER = 'flatter than the flies'
STEEPER_MEASURED = 'steeper than measured'
STEEPER_FLIES = 'steeper than the flies'
INSIDE = 'inside'
NO_NAME = 'no name (fewer than four wirings)'
STEEPENS = 'steepens the rise'
FLATTENS = 'flattens it'
NO_MOVE = 'does not move it'

# the ladder of the additive term at the family's calyx (E150's LADDERS['additive_term'])
LADDER: Tuple[Tuple[str, float], ...] = (('family', 31.4088), ('E139:F_inhadd100', 100.0),
                                         ('E139:F_inhadd314', 314.0), ('E139:F_inhadd1000', 1000.0),
                                         ('E139:F_inhadd3141', 3141.0))
FAMILY_HELD: Tuple[str, str] = ('saved', 'family')
FAMILY_FITTED: Tuple[str, str] = ('family_fitted', 'family_fitted')
RUNG_1000: Tuple[str, str] = ('saved', 'E139:F_inhadd1000')
A1: Tuple[str, str] = ('saved', 'E136:A1')
# identity 3: E150's view errors at the control mixtures (on T) of these settings
IDENTITY_E150_SETTINGS: Tuple[str, ...] = ('family', 'E139:F_inhadd1000', 'E136:A1')
IDENTITY_E150_KEY = 'kc_soma/cmix/on'
# part G's stages, in order ('pn_dendrite' beside)
G_STAGES: Tuple[str, ...] = ('orn', 'pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
# the price on the APL effect (E139's price_rule: per target the mean change on T of the calibrated pattern part from
# the family's, the largest over the targets)
PRICE_TARGETS: Tuple[str, ...] = ('z8', 'halfA', 'halfB')
E137_RESULTS = 'E137_heldout_readings'
E139_RESULTS = 'E139_normalization_ladder'
E141_RESULTS = 'E141_kckc_rise_forms'
E150_RESULTS = 'E150_heldout_panels_calyx'
E158_RESULTS = 'E158_calyx_released_panels'
E160_RESULTS = 'E160_coresponders'

CHANCES: Dict[str, str] = {'z': '1 in 20', 'd': '3 in 20', 'a': '1 in 10', 'b': '2 in 5', 'c': '3 in 10'}
OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails: it stops at the lock.',
    'd': 'The panels differ: the weaker normalization (the family\'s calyx at 1000) steepens the rise at one panel and '
         'not at the other; it is named, and nothing is built on one panel of 4 or of 7 flies.',
    'a': 'Steeper than the flies: the normalization steepens the rise at both panels, and the family\'s calyx at 1000 '
         'or A1 is steeper than the flies at one of them; it goes to Tom and Yang as a count against that '
         'normalization as a base as it stands; it removes no setting and adopts no guard.',
    'b': 'It steepens, inside what the flies allow: the direction is the cost\'s, and 11 flies cannot show it as a '
         'miss; the size is given beside the flies\' range, and the caveat on the cost stays, with a measured bound.',
    'c': 'It does not steepen (at neither panel): on measured dilutions down to 10^-2 of a mixture there is no cost; '
         'what E102 read at 10^-7 stays with the estimates of the input there.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'd', 'a', 'b', 'c')
BESIDE: Dict[str, str] = {
    'e': 'whether the rise changes in one direction along the ladder',
    'f': 'whether the KC-KC dose or APL->bouton moves the rise at the rung 1000: what the calyx gives back',
    'g': "at which of the model's stages the rise is made",
    'h': 'which of the 27 settings are flatter than the flies or steeper than measured',
    'i': "the mean response's rise, which the family lacks at the kiwi mixtures on raw counts (1.04 against the "
         "flies' 1.74)",
}
HOLDS: Tuple[str, ...] = (
    'no model is run: recordings and saved runs only; no simulation, no fit, no search',
    'no olfsysm change; no input factor changed or searched; no connectome table read',
    "Yang's processed products are not read; Remy's processed data without the bouton fly 2022-10-21 fly02 and "
    'without her older megamat soma flies',
    'the mixtures stay held out and enter no loss; the read is a description',
    'no measure, gate, yardstick or class of record changes; the megamat stage error is not scored again',
    'no setting is chosen, removed or made a base',
    'the kiwi mixtures class nothing alone: their rise is read beside the control mixtures\'',
)

# the choices where the entry is silent (each with what the code does and why); the planner rules on them before
# part M is read
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='fly_reading_of_record',
         point="Which of E137's readings is 'the uploaded table's trials in baseline-noise units'.",
         chosen="E137's 'components_first_block' in 'noise' units (each stimulus's first block, the uploaded table's "
                "trials, at the E134 lock's megamat soma criterion 5.9486). The mixtures have one block each, so the "
                "flies' mixture values are the same under 'as_uploaded', 'components_first_block', "
                "'components_second_block' and 'components_both_blocks' in noise units (E137's rise.csv: kiwi "
                'median 1.89, 1.32 to 3.28; control 2.31, 1.26 to 3.49, as the entry quotes).',
         why="It is E160's 'cmix/first' (E137's reading of record for the mixtures) and reproduces the entry's table."),
    dict(id='model_reading_of_record',
         point="Which flies the model's curve and noise are set on for the reading of record.",
         chosen="The 'components_first_block' flies in noise units (E160's E137_READINGS 'cmix/first' and "
                "'kmix/first'): the curve set per wiring on those flies' pooled trial means over the panel's eight "
                'stimuli, their trial noise (TrialNoise on the first blocks), their criterion. Beside: '
                "'components_second_block' (the entry's 'curve set on the components' second block') and raw counts.",
         why="It returns the entry's 2.18 (2.01 to 2.34) and 2.38 (1.70 to 2.57) for the family as fitted."),
    dict(id='allowance_fall',
         point="'Its own fall of the components from their first block to their second': which statistic.",
         chosen="The median over the fly's components of the second block's response rate over the first's (E137's "
                "position_summary.csv, rate_block1_over_block0, in the reading's units; E137's position_decline.csv "
                "'component_rate_later_over_first_block'). The allowance is the fly's rate rise over it; beside, the "
                'mean response rise over the median fall of the mean response. A fly with one block of components '
                '(the control flies 2022-03-29/2 and 2022-04-04/1) has no allowance; the highest allowance is over '
                'the flies that have one.',
         why="It reproduces the planner's arithmetic in the entry (kiwi 3.51, 2.32 to 8.05; control 3.26 and 6.29)."),
    dict(id='flies_range_for_every_reading',
         point='Which flies\' range each model reading is named against.',
         chosen="Every model reading (record, raw counts, second block) is named against the flies' range and "
                "allowance by the flies' reading of record (the mixtures' values are the same under the first- and "
                'second-block readings; a ratio has no units).',
         why="The entry's names name one measured range and one allowance."),
    dict(id='silent_flies',
         point="Whether 'silent at -2' applies to the flies.",
         chosen='No: the rule names wirings. Each fly\'s responders at -2 are tabled beside (part F), and the '
                'smallest count is named in the note.',
         why='The entry defines it for a wiring.'),
    dict(id='silent_in_changes',
         point='How a silent wiring enters a change.',
         chosen="A setting silent where its base is not counts as a positive sign (steeper) and is left out of the "
                'mean and standard error; a base silent where the setting is not counts as a negative sign and is '
                'left out; both silent: left out of both. n_signed counts the wirings with a sign.',
         why="'Counted as above every fly' read as an infinitely steep rise."),
    dict(id='fewer_wirings',
         point='Settings read on fewer than eight wirings (the male calyces on four, their F and D runs and E134\'s '
               'five other models on one).',
         chosen="The names need ceil(6/8 n) of n wirings (E160's need_of: three of four); fewer than four wirings: "
                'values and no name. The moves need ceil(7/8 n) of the wirings with a sign.',
         why="E160's and E165's rule for six of eight."),
    dict(id='standard_error',
         point='The standard error of a change.',
         chosen='The sample standard deviation (ddof 1) of the per-wiring changes over the wirings with a finite '
                'change, over the square root of their number.',
         why='The usual standard error of a mean over wirings.'),
    dict(id='name_precedence',
         point='A setting that meets more than one name.',
         chosen="The name is the first that holds of 'steeper than the flies', 'steeper than measured', 'flatter than "
                "the flies', else 'inside'; each count and flag is kept as a column. 'Below' and 'above' are strict.",
         why="'Steeper than the flies' implies 'steeper than measured' wherever the highest allowance exceeds the "
             'highest rise.'),
    dict(id='change_bases',
         point='The base of a change for each setting.',
         chosen="The family held ('family', E134's mixtures_held runs) for the family as fitted, the 27 saved "
                "settings and the grid's cells; a male calyx's setting its calyx's own family ('L:family', "
                "'R:family') on the same wiring; the hemibrain-argmax calyx ('H:') and E134's five other models: no "
                'change (one run each).',
         why="CLAUDE.md's drawing rule: a variant on another brain's wiring is read from that calyx's own family."),
    dict(id='grid_changes',
         point="'The change with the rung at each of the eight calyx cells, and the changes with the KC-KC dose and "
               "with APL->bouton at each rung'.",
         chosen='Rung: at each calyx cell (KC-KC factor k, APL->bouton factor b) the cell at 314 and at 1000 minus the '
                'cell at 31.4 with the same k and b. Dose: at each rung and b, the cell at k = 1.8, 3.24, 5.83 minus '
                'the cell at k = 1. APL->bouton: at each rung and k, the cell at b = 0.155 minus the cell at b = 1. '
                'All paired by wiring, named by move_name.',
         why='The one-factor differences of the grid.'),
    dict(id='beside_e_one_direction',
         point="(e) 'Whether the rise changes in one direction along the ladder'.",
         chosen="One direction where the means of the ladder's changes from the family (0 at 31.4, then 100, 314, 1000, "
                '3141) are monotone (every step between neighbouring rungs of the same sign); each step\'s paired '
                'change and its move name beside.',
         why='A description; the steps say whether a step is beyond its error.'),
    dict(id='beside_f_gives_back',
         point="(f) 'What the calyx gives back'.",
         chosen="At the rung 1000, each dose change (k = 1.8, 3.24, 5.83 against k = 1, at b = 1 and at b = 0.155) and "
                'each APL->bouton change (b = 0.155 against b = 1, at every k), named by move_name; it gives back '
                "where its mean is of the sign opposite to the family's calyx at 1000's change from the family.",
         why='A description of the grid at the rung the outcome reads.'),
    dict(id='beside_g_stages',
         point="(g) The stages, and 'the summed response'.",
         chosen="For the ladder's five settings on all eight wirings, APL on: the sum over units of the signed response "
                "at each dilution (the measured ORN input's deltas; the window mean minus the settled pre-odor mean "
                "of each PN, bouton and claw; the KCs' spike counts), its rise (0 over -2, -1 over -2), and the step "
                'between neighbouring stages (the log rise at a stage minus at the one before). The PN dendrites are '
                "added beside (the entry names the ORN input, the boutons, the claws and the somata). The stage named "
                "is the one whose step changes most from the family's to the rung 1000's (mean over wirings).",
         why='Where the normalization acts (the PN dendrites) is the first place its change can show.'),
    dict(id='realism_of_record',
         point="'A setting with a flag of record is marked in the tables'.",
         chosen="The realism flag of each setting's saved APL16 run per wiring by E136's apl16_realism (as E158's "
                "realism_of_cell, and as E139's, E141's and E158's score_apl16.csv give it); a setting is marked "
                'where any wiring has a flag, the wirings named, with whether the family held is flagged on the same '
                'wiring. Settings without APL16 runs (E134\'s other models but the firing ceiling): none.',
         why='One source for every setting, the one the saved classes read.'),
    dict(id='price',
         point="Each setting's price on the APL effect, 'from E139's and E141's saved classes'.",
         chosen="E139's and E141's classes.json price_on_apl_effect.price_value for their arms (E139's price_rule: the "
                "largest over z8, halfA and halfB of the mean change on T of the calibrated pattern part from the "
                "family's); the family 0; beside, the grid's new cells by the same rule from E158's score_apl16.csv "
                "(checked on its saved cells against E139's and E141's values); E136:A0, A2 to A4, E145's and E149's "
                'points and the male calyces: none.',
         why="The entry names E139's and E141's classes; the grid's cells have the same statistics saved."),
    dict(id='operating_point',
         point="The model's overall response rate and the panel's operating point (0.054).",
         chosen="The operating point E134's held_rate('mixtures') from E134's lock (the two mixture panels' KC somata "
                'response rates at the lock\'s criterion, weighted by their stimuli); each run\'s overall rate the mean '
                "of its saved APL-on responses (two or more spikes) over the KCs and the mixture input's 16 stimuli.",
         why='It is the rate the held runs were held at.'),
    dict(id='identity_3_settings',
         point="Identity 3's 'three settings' and what is compared.",
         chosen="The family held, E139:F_inhadd1000 and E136:A1 on T (E150 read its settings on T), at the control "
                "mixtures' somata ('kc_soma/cmix/on', reading 'all'): strength, sharing, breadth and the error over "
                "all views, through E150's 'all' path (E134's lock's default soma reading, E143's reference).",
         why='The family, the rung the outcome reads and A1.'),
    dict(id='identity_2_scope',
         point="Identity 2's 'each reading'.",
         chosen="Every reading of E137's rise.csv (its five readings in both units, with noise) and raw counts, for "
                "the family as fitted and held on all eight wirings and E134's five other models (seed index 0).",
         why='The whole of E137\'s model rows.'),
    dict(id='identity_tolerance',
         point='The tolerance of the identities.',
         chosen=f'{IDENTITY_TOL:g} absolute (the same code; E137\'s tables round-trip floats).',
         why="E160's and E165's identities."),
)
# the rulings on the lock's open points (notes/E168_rulings.md, 2026-12-07 10:23), recorded before part F
RULINGS_NOTES: Tuple[str, ...] = ('notes/E168_rulings.md',)
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 10:23'
HOLD_TOL = 0.005                 # E150's hold test: an APL-on response rate within 0.5 % of the operating point
RULINGS: Optional[Dict[str, object]] = dict(
    source=("notes/E168_rulings.md, 'Before any setting's rise was read: the lock's open points' (planned by "
            + RULINGS_PLANNER + ", before any setting's rise was read), with its section 'The edits' (12 edits, "
            "applied by atlas's Opus code subagent)"),
    lock=("the lock stands byte for byte (sha256 3eef9a98311d...), and part L's three identities with it; where a "
          "ruling makes a line of the lock precise or adds to it, the ruling is of record"),
    entry=("no class, outcome, threshold, name or chance of the entry changes; no open point is inconsistent with "
           "the entry; the mixtures stay held out and the read is a description; nothing is chosen"),
    points={
        'fly_reading_of_record': ("stands as locked: every fly's rise is the same under E137's four block readings in "
                                  "baseline-noise units (difference 0), and it returns the entry's 1.89 (1.32 to "
                                  "3.28) and 2.31 (1.26 to 3.49)"),
        'model_reading_of_record': ("stands as locked: it returns the entry's rows of the family as fitted and held; "
                                    "for the write-up, the curve is set over the panel's eight stimuli, so a rise by "
                                    "the record also moves with the components' strength, which raw counts do not "
                                    "(the near-tie covers it)"),
        'allowance_fall': ("stands as locked: it returns the entry's 3.51 (2.32 to 8.05) and 3.26 and 6.29; all nine "
                           "falls are below 1 (0.34 to 0.61), so no allowance is below its fly's rise; at the control "
                           "mixtures the fly with the highest rise (3.49) has no allowance, so beside any name there "
                           "its rise over the panel's two measured falls is given (6.75 and 9.02), with the counts of "
                           "wirings above each; the name stays by 6.29"),
        'flies_range_for_every_reading': ("stands as locked; the flies' ranges by the first presentations and in "
                                          "session z are tabled beside by part F and name nothing"),
        'silent_flies': ("stands as locked: no fly is near it (35 to 182 responders at -2 by E137's tables); the "
                         "fewest, 35, is the control fly whose allowance is the panel's highest"),
        'silent_in_changes': ("made precise: the signs and the mean as locked; the size test (the mean beyond twice "
                              "its standard error) needs four or more finite changes; with fewer, and four or more "
                              "signed wirings, the move is named by the signs alone (seven of eight of the signed "
                              "wirings), marked 'signs_alone', with no size"),
        'fewer_wirings': ("stands as locked for the names; made precise for the moves: a change with fewer than four "
                          "signed wirings reads 'no name (fewer than four wirings)', not 'does not move it'"),
        'standard_error': 'stands as locked',
        'name_precedence': ("stands as locked; a name that holds only by silent wirings is marked 'by_silence'; each "
                            "setting's name on S and on T (three of four) goes beside its name on eight"),
        'change_bases': 'stands as locked',
        'grid_changes': 'stands as locked',
        'beside_e_one_direction': ("made precise: where a rung has a silent wiring, the ladder's means are taken over "
                                   "the wirings with a finite change at every rung; fewer than four such wirings: "
                                   "'not read on the means', with the steps' moves"),
        'beside_f_gives_back': ("made precise: a dose's or APL->bouton's change gives back where its move is named "
                                "and opposite to the named move of the family's calyx at 1000 from the family; where "
                                "that rung 'does not move it', nothing gives back and the moves are tabled"),
        'beside_g_stages': ("made precise: the steps of record are the entry's three (the ORN input to the PN "
                            "boutons, the boutons to the claws, the claws to the somata), paired by wiring with "
                            "their standard error; the PN dendrites split the first step and go beside; the stage "
                            "named is the one of the three whose step changes most from the family to the rung "
                            "1000, said to be within twice its standard error where it is; the family's own steps "
                            "are tabled"),
        'realism_of_record': ("stands as locked: each mark is the flag of record derived again from the saved APL16 "
                              "run by the function that scored it; no APL16 statistic is new; a mark that differs "
                              "from a saved score's flag is listed and the saved flag stands; the marks involve paa, "
                              "euc and -aPine"),
        'price': ("stands as locked for E139's and E141's arms (of record); the grid's new cells' prices are "
                  "arithmetic on E158's saved table, labelled not of record, and given only if the rule returns "
                  "every saved cell's price of record within 1e-9"),
        'operating_point': ("stands as locked; each run's response rate is tested against the operating point by "
                            "E150's hold test (within 0.5 %); a run not held is marked and named, and stays in the "
                            "names and the changes; the family as fitted is not held by construction"),
        'identity_3_settings': 'stands as locked (run: 48 values, largest difference 4.4e-16)',
        'identity_2_scope': 'stands as locked (run: 2772 values, largest difference 0)',
        'identity_tolerance': 'stands as locked',
    },
    departures=dict(
        outcome_letter=("as coded: the first of (z), (d), (a), (b), (c) by the reading of record; (c) covers "
                        "'flattens' and 'does not move it', and the note says which; under every letter the names "
                        "of the family's calyx at 1000 and of A1 at each panel go beside it"),
        a_at_one_panel=("(a) reads as the entry writes it, at either panel; the record names the panel and the "
                        "setting; where it is the kiwi mixtures alone the letter is given as '(a), at the kiwi "
                        "mixtures only', with the control mixtures' name beside, and it goes to Tom and Yang worded so"),
        near_tie=("a near-tie is any name, move or letter that differs between the reading of record and raw "
                  "counts; the second-block reading is tabled and makes no near-tie"),
        h_lists=("(h) lists the 27 settings and the family as fitted, with 'steeper than the flies' too; the grid's "
                 "new cells' names are tabled beside"),
        apl16_line=("the entry's 'no APL16 number is read' is read as: none is scored anew or given as a result; "
                    "the marks and the prices are quoted beside, with their concentration caveat"),
        fitted_settings=("the names are on all eight wirings, as the entry says; the mixtures were in no fit; for a "
                         "setting fitted on four wirings (A1 on S) the name on its four other wirings goes beside, "
                         "and a name that differs there is marked (rule 5)"),
        dirty_checkout=("the lock records a dirty checkout: the uncommitted files are another session's report work, "
                        "and none changes a value read here (kcq/apl_effect.py gains a figure helper only); every "
                        "part's provenance records the state"),
    ),
    operating=dict(
        read_once=("parts M and G refuse a second run; a code error found afterwards is named in chat.md before any "
                   "re-read, and the first tables are kept under a dated name; parts F and N and the score may be "
                   "run again"),
        locked_code_files=("no change to a code file of the lock is pulled or committed before the score; if one's "
                           "sha256 differs when a part runs, the identities are run again first and must pass"),
        nothing_chosen=("no setting is chosen, removed or made a base; no class of record, gate, guard or yardstick "
                        "changes; whether a letter counts for or against the weaker normalization is Tom's and Yang's"),
    ),
    edits=[f'edit {i}' for i in range(1, 13)],
)

_C: Dict[object, object] = {}
DIRS: Dict[str, Path] = {}


# ---------------------------------------------------------------------------
# folders and files

def results_dir() -> Path:
    """<shared>/results/E168_mixture_dilution_rise/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E168_mixture_dilution_rise/[<part>/] (created)."""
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
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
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


# ---------------------------------------------------------------------------
# the rise

def stim_name(panel: str, dilution: int) -> str:
    """The panel's stimulus at a dilution: 'kmix-2', 'kmix-1', 'kmix0' (data_prep's KMIX_ODORS / CMIX_ODORS)."""
    if panel not in PANELS or int(dilution) not in DILUTIONS:
        raise ValueError(f'{panel=} {dilution=}')
    return f'{panel}{int(dilution)}'


def _e137():
    from experiments import E137_heldout_readings as E137
    return E137


def rise_row(values: pd.DataFrame, responds: pd.DataFrame, panel: str) -> dict:
    """One units x stimuli table's rise (E137's `_rise`, the mixture over its components included) with, beside, the
    response rate and mean response at each dilution, the responders at -2 ('n_resp_m2'), the units ('n_units') and
    'silent' (n_resp_m2 < MIN_RESPONDERS). The ratios are kept as computed for a silent table; the names and changes
    treat it as having no rise."""
    out = dict(_e137()._rise(values, responds, panel))
    rate, mean = responds.mean(axis=0), values.mean(axis=0)
    for d in DILUTIONS:
        s = stim_name(panel, d)
        tag = f'm{-d}' if d < 0 else str(d)
        out[f'rate_{tag}'] = float(rate.get(s, np.nan))
        out[f'mean_{tag}'] = float(mean.get(s, np.nan))
    lo = stim_name(panel, -2)
    n = int(np.nansum(responds[lo].to_numpy(dtype=float))) if lo in responds.columns else 0
    out['n_resp_m2'] = n
    out['n_units'] = int(responds.shape[0])
    out['silent'] = bool(n < MIN_RESPONDERS)
    return out


# ---------------------------------------------------------------------------
# the flies (part F)

def e137_lock() -> dict:
    """E137's committed lock (E137's `load_lock`: PermissionError with uncommitted changes), cached."""
    if 'e137_lock' not in _C:
        _C['e137_lock'] = _e137().load_lock()
    return _C['e137_lock']


def fly_side(panel: str, reading: str, units: str):
    """E137's flies of a panel under one of its readings: (data_prep's Population, E137's TrialNoise or None), from
    E137's `reading_population` under its committed lock, cached."""
    k = ('flies', panel, reading, units)
    if k not in _C:
        _C[k] = _e137().reading_population(panel, reading, units, e137_lock())
    return _C[k]


def fly_rises(readings: Optional[Mapping[str, Tuple[str, str]]] = None) -> pd.DataFrame:
    """Each fly's rise at each panel under each of `readings` (name -> (E137 reading, units); default FLY_READINGS):
    one row per panel, reading, fly (the flies' populations as E137's `fly_reference` and part `rise` read them)."""
    from kcq import population_fit as P
    readings = FLY_READINGS if readings is None else readings
    rows = []
    for panel in PANELS:
        for name, (rd, units) in readings.items():
            pop, _ = fly_side(panel, rd, units)
            for f in P.fly_populations(pop):
                rows.append(dict(panel=panel, reading=name, e137_reading=rd, units=units, fly=str(f.name),
                                 **rise_row(f.values, f.responds, panel)))
    return pd.DataFrame(rows)


def component_fall(summary: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """Each fly's fall of the components from their first block to their second, per units (E137's
    position_summary.csv: the median over the fly's components of rate_block1_over_block0, 'fall_rate', and of
    mean_block1_over_block0, 'fall_mean'); NaN for a fly with one block of components."""
    if summary is None:
        summary = pd.read_csv(_shared('results', E137_RESULTS, 'position_summary.csv'))
    s = summary[summary['kind'] == 'component']
    g = s.groupby(['fly', 'panel', 'units'])
    return pd.DataFrame(dict(fall_rate=g['rate_block1_over_block0'].median(),
                             fall_mean=g['mean_block1_over_block0'].median(),
                             n_components=g.size(),
                             n_two_blocks=g['n_blocks'].apply(lambda x: int((x >= 2).sum())))).reset_index()


def with_allowance(flies: pd.DataFrame, fall: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """`fly_rises` with each fly's fall (`component_fall`, in the reading's units) and its allowance: 'allowance' the
    rate rise over the rate fall, 'allowance_mean' the mean response's rise over the mean response's fall."""
    fall = component_fall() if fall is None else fall
    x = flies.merge(fall, on=['fly', 'panel', 'units'], how='left')
    x['allowance'] = x[RISE] / x['fall_rate']
    x['allowance_mean'] = x['mean_0_over_m2'] / x['fall_mean']
    return x


def flies_range(flies: pd.DataFrame, panel: str, reading: str = RECORD, column: str = RISE) -> dict:
    """The flies' measured range and allowance at a panel by a fly reading: lowest and highest rise, highest
    allowance (over the flies with one), the flies, the flies with an allowance, the median rise."""
    x = flies[(flies['panel'] == panel) & (flies['reading'] == reading)]
    v = x[column].astype(float)
    al = x['allowance'].astype(float) if 'allowance' in x else pd.Series(dtype=float)
    al = al[np.isfinite(al)]
    return dict(panel=panel, reading=reading, column=column, n_flies=int(len(x)), lowest=float(v.min()),
                highest=float(v.max()), median=float(v.median()),
                highest_allowance=float(al.max()) if len(al) else np.nan, n_allowance=int(len(al)),
                flies=[str(f) for f in x['fly']],
                allowance_flies=[str(f) for f, a in zip(x['fly'], x.get('allowance', [])) if np.isfinite(a)])


# ---------------------------------------------------------------------------
# the settings and the model's readings (part M)

def _e160():
    from experiments import E160_coresponders as E160
    return E160


def _e158():
    from experiments import E158_calyx_released_panels as E158
    return E158


def settings() -> List[dict]:
    """The settings read on the mixture input: group, name, wirings, role ('model' or 'beside'), calyx (male groups)
    and source; E160's `part_m_settings` without E147's model flies (no mixture runs), in its order."""
    out = []
    for s in _e160().part_m_settings():
        if s['group'] == 'model_flies' or 'mixtures' not in s['inputs']:
            continue
        calyx = s['name'].split(':', 1)[0] if s['group'] in ('male', 'male_beside') else None
        role = 'beside' if s['group'] in ('male', 'male_beside', 'beside_models') else 'model'
        out.append(dict(group=s['group'], name=s['name'], wirings=list(s['wirings']), role=role, calyx=calyx,
                        source=s['source']))
    return out


def setting_of(group: str, name: str) -> dict:
    for s in settings():
        if s['group'] == group and s['name'] == name:
            return s
    raise KeyError((group, name))


def seed_index(group: str, name: str, wiring: str) -> int:
    """A wiring's seed index for the curve and the noise: E160's (E136's position in WIRINGS; E144's for a male
    calyx's wiring; 0 for one run of another model, as E134's score and E137 read it)."""
    calyx = name.split(':', 1)[0] if group in ('male', 'male_beside') else None
    return int(_e160().seed_index(wiring, calyx))


def load_runs(group: str, name: str, wirings: Optional[Sequence[str]] = None, inp: str = 'mixtures'
              ) -> Dict[str, object]:
    """A setting's saved runs on an input per wiring (E160's `group_runs`; missing wirings left out)."""
    if wirings is None:
        wirings = setting_of(group, name)['wirings']
    return _e160().group_runs(group, name, inp, list(wirings))


def grid_setting(c) -> Tuple[str, str]:
    """A grid cell's (group, name): a saved cell its saved setting ('saved', E143's name), a new cell ('grid', its
    name)."""
    return ('saved', c.saved) if c.saved is not None else ('grid', c.name)


def _panel_odors(run, panel: str) -> List[str]:
    from kcq import stage_readings as R
    return list(dict(R.run_panels(run, 'kc_soma'))[panel])


def read_curve(run, panel: str, e137_reading: str, units: str, si: int) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """A run's KC somata at a mixture panel through one of E137's readings, as E137's `read_model_panel` reads a run
    (E160's `e137_model_values`: the curve set on the reading's flies, their trial noise at NOISE_SEED + si; responds
    strictly above the flies' criterion): (values, responds)."""
    from kcq import stage_readings as R
    pop, noise = fly_side(panel, e137_reading, units)
    odors = _panel_odors(run, panel)
    U = R.sample_units(run, 'kc_soma', 'on', odors, R.DEFAULT_READINGS['kc_soma'], si)
    V = _e160().e137_model_values(U, pop, noise, si)
    return V, (V > float(pop.criterion)).astype(float)


def read_raw(run, panel: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """A run's APL-on spike counts at a mixture panel and its responses at two or more spikes (E137's raw counts)."""
    from kcq import stage_readings as R
    c = R._abbrev(run.conditions['on']['spike_counts'])[_panel_odors(run, panel)].astype(float)
    return c, (c >= R.MODEL_SPIKES).astype(float)


def read_model(run, panel: str, reading: str, si: int) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """A run's KC somata at a mixture panel under a model reading (MODEL_READINGS): (values, responds), units x the
    panel's stimuli. 'record' and 'second_block' through `read_curve`; 'raw' through `read_raw`."""
    spec = MODEL_READINGS[reading]
    if spec is None:
        return read_raw(run, panel)
    return read_curve(run, panel, spec[0], spec[1], si)


def overall_rate(run) -> float:
    """The run's APL-on response rate over all the mixture input's stimuli: the mean of its saved responses (two or
    more spikes) over the KCs and the stimuli (the operating point)."""
    r = run.conditions['on']['responses'].to_numpy(dtype=float)
    return float((r > 0.5).mean())


def operating_point() -> float:
    """The mixture input's operating point: E134's held_rate('mixtures') from E134's lock."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    return float(B.held_rate('mixtures', R.require_lock()))


def model_rises(group: str, name: str, runs: Mapping[str, object],
                readings: Sequence[str] = tuple(MODEL_READINGS)) -> pd.DataFrame:
    """A setting's rise on each wiring at each panel by each reading: one row per wiring, panel and reading, with the
    run's tag, its seed index and its overall response rate."""
    rows = []
    for w, run in runs.items():
        si = seed_index(group, name, w)
        orate = overall_rate(run)
        for panel in PANELS:
            for reading in readings:
                v, r = read_model(run, panel, reading, si)
                rows.append(dict(group=group, name=name, wiring=w, panel=panel, reading=reading, seed_index=si,
                                 tag=getattr(run, 'tag', ''), overall_rate=orate, **rise_row(v, r, panel)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the names and the changes

def need_of(n_wirings: int, share: float = NAME_SHARE) -> int:
    """How many of `n_wirings` a name needs: the share rounded up (six of eight, three of four; seven of eight with
    MOVE_SHARE)."""
    return int(math.ceil(float(share) * int(n_wirings) - 1e-12))


def reading_name(rises: pd.Series, silent: pd.Series, rng: Mapping[str, float]) -> dict:
    """The name of one setting's reading at one panel (one rise per wiring; `rng` a `flies_range`): the wirings below
    the lowest fly's rise, above the highest fly's and above the highest allowance (strictly; a silent wiring counts
    above both and below neither), and the name: "steeper than the flies", else "steeper than measured", else
    "flatter than the flies", else "inside" (each on `need_of` of the wirings), as 'label'; fewer than
    MIN_NAME_WIRINGS wirings: values and no name. 'by_silence' (the rulings' edit 4): the label is one of the two
    "steeper" names and holds only by the silent wirings (the count without them is below `need`)."""
    rises = pd.Series(rises, dtype=float)
    silent = pd.Series(silent).reindex(rises.index).fillna(False).astype(bool)
    n = int(len(rises))
    live = rises[~silent]
    below = int((live < float(rng['lowest'])).sum())
    above = int((live > float(rng['highest'])).sum()) + int(silent.sum())
    ha = float(rng.get('highest_allowance', np.nan))
    above_al = (int((live > ha).sum()) + int(silent.sum())) if np.isfinite(ha) else 0
    need = need_of(n)
    flags = dict(flatter=below >= need, steeper_measured=above >= need, steeper_flies=np.isfinite(ha) and above_al >= need)
    if n < MIN_NAME_WIRINGS:
        name = NO_NAME
        flags = {k: False for k in flags}
    elif flags['steeper_flies']:
        name = STEEPER_FLIES
    elif flags['steeper_measured']:
        name = STEEPER_MEASURED
    elif flags['flatter']:
        name = FLATTER
    else:
        name = INSIDE
    n_sil = int(silent.sum())
    by_silence = ((name == STEEPER_FLIES and above_al - n_sil < need) or
                  (name == STEEPER_MEASURED and above - n_sil < need))
    return dict(n_wirings=n, need=need, n_silent=n_sil, n_below_lowest=below, n_above_highest=above,
                n_above_allowance=above_al, median=float(live.median()) if len(live) else np.nan,
                lowest=float(live.min()) if len(live) else np.nan, highest=float(live.max()) if len(live) else np.nan,
                label=name, by_silence=bool(by_silence), **{k: bool(v) for k, v in flags.items()})


def paired_change(rises: pd.Series, base: pd.Series, silent: Optional[pd.Series] = None,
                  base_silent: Optional[pd.Series] = None) -> dict:
    """A change: log(rise) minus log(base rise), wiring by wiring on the wirings both have; its mean, standard error
    (sample sd over the wirings with a finite change / sqrt of their number), the positive and negative signs (a
    setting silent where its base is not: positive; the base silent where the setting is not: negative; both silent:
    none), and the per-wiring changes ('changes', NaN where silent)."""
    rises, base = pd.Series(rises, dtype=float), pd.Series(base, dtype=float)
    ws = [w for w in rises.index if w in base.index]
    s = (pd.Series(False, index=ws) if silent is None else pd.Series(silent).reindex(ws).fillna(False).astype(bool))
    b = (pd.Series(False, index=ws) if base_silent is None
         else pd.Series(base_silent).reindex(ws).fillna(False).astype(bool))
    with np.errstate(divide='ignore', invalid='ignore'):
        ch = np.log(rises.reindex(ws)) - np.log(base.reindex(ws))
    ch = ch.where(~s & ~b)
    fin = ch[np.isfinite(ch)]
    n = int(len(fin))
    mean = float(fin.mean()) if n else np.nan
    se = float(fin.std(ddof=1) / math.sqrt(n)) if n >= 2 else np.nan
    pos = int((fin > 0).sum()) + int((s & ~b).sum())
    neg = int((fin < 0).sum()) + int((b & ~s).sum())
    return dict(n_paired=len(ws), n=n, n_signed=pos + neg + int((fin == 0).sum()), mean=mean, se=se,
                n_pos=pos, n_neg=neg, n_setting_silent=int((s & ~b).sum()), n_base_silent=int((b & ~s).sum()),
                n_both_silent=int((s & b).sum()), ratio=float(np.exp(mean)) if np.isfinite(mean) else np.nan,
                changes={w: (float(v) if np.isfinite(v) else None) for w, v in ch.items()})


def signs_alone(change: Mapping[str, object]) -> bool:
    """Whether a change's move is named by its signs alone (the rulings' edit 3): fewer than four finite changes and
    four or more signed wirings."""
    return int(change.get('n', 0)) < MIN_NAME_WIRINGS and int(change.get('n_signed', 0)) >= MIN_NAME_WIRINGS


def move_name(change: Mapping[str, object]) -> str:
    """"steepens the rise" where the mean change is positive beyond MOVE_SE standard errors with its sign on seven of
    the eight wirings (`need_of` with MOVE_SHARE of the wirings with a sign); "flattens it" likewise; otherwise "does
    not move it". As ruled (edit 3): fewer than four signed wirings read NO_NAME; with fewer than four finite changes
    and four or more signed wirings the move is named by the signs alone (`signs_alone`), with no size test."""
    mean, se = float(change.get('mean', np.nan)), float(change.get('se', np.nan))
    n_signed = int(change.get('n_signed', 0))
    if n_signed < MIN_NAME_WIRINGS:
        return NO_NAME
    need = need_of(n_signed, MOVE_SHARE)
    if signs_alone(change):
        if int(change['n_pos']) >= need:
            return STEEPENS
        if int(change['n_neg']) >= need:
            return FLATTENS
        return NO_MOVE
    if not np.isfinite(mean) or not np.isfinite(se):
        return NO_MOVE
    if mean > MOVE_SE * se and int(change['n_pos']) >= need:
        return STEEPENS
    if -mean > MOVE_SE * se and int(change['n_neg']) >= need:
        return FLATTENS
    return NO_MOVE


def near_tie(name_record: str, name_raw: str) -> bool:
    """Rule 5: a name that differs between the reading of record and raw counts."""
    return str(name_record) != str(name_raw)


def outcome(moves: Mapping[str, str], steeper_than_flies: Mapping[str, bool], identities_passed: bool = True) -> dict:
    """The first of (z), (d), (a), (b), (c) that applies by the reading of record: `moves` the move of the family's
    calyx at 1000 from the family held per panel, `steeper_than_flies` whether F_inhadd1000 or A1 is "steeper than the
    flies" per panel."""
    if not identities_passed:
        letter = 'z'
    else:
        st = [p for p in PANELS if moves.get(p) == STEEPENS]
        if len(st) == 1:
            letter = 'd'
        elif len(st) == len(PANELS):
            letter = 'a' if any(bool(steeper_than_flies.get(p)) for p in PANELS) else 'b'
        else:
            letter = 'c'
    return dict(letter=letter, text=OUTCOMES[letter], chance=CHANCES[letter], moves=dict(moves),
                steeper_than_flies={p: bool(steeper_than_flies.get(p)) for p in PANELS})


def one_direction(means: Sequence[float]) -> str:
    """(e): 'rises' / 'falls' where every step between neighbouring rungs' means has that sign, else 'not one
    direction'."""
    d = np.diff(np.asarray(list(means), dtype=float))
    if len(d) and np.all(np.isfinite(d)) and np.all(d > 0):
        return 'rises'
    if len(d) and np.all(np.isfinite(d)) and np.all(d < 0):
        return 'falls'
    return 'not one direction'


# ---------------------------------------------------------------------------
# the lock (part L)

def _files() -> Dict[str, Path]:
    from data_prep import stage_population_data as D
    f = {'e137_lock': H.HERE / 'experiments' / 'E137_lock.json',
         'e134_lock': H.HERE / 'experiments' / 'E134_lock.json',
         'e137_rise': _shared('results', E137_RESULTS, 'rise.csv'),
         'e137_position_summary': _shared('results', E137_RESULTS, 'position_summary.csv'),
         'e137_position_decline': _shared('results', E137_RESULTS, 'position_decline.csv'),
         'e150_errors': _shared('results', E150_RESULTS, 'views', 'errors.parquet'),
         'e139_classes': _shared('results', E139_RESULTS, 'classes.json'),
         'e141_classes': _shared('results', E141_RESULTS, 'classes.json'),
         'e158_score_apl16': _shared('results', E158_RESULTS, 'score_apl16.csv'),
         'e160_inventory': _shared('results', E160_RESULTS, 'inventory.csv')}
    for p in PANELS:
        f[f'population_kc_soma_{p}'] = D.pop_path(('kc_soma', p, 'wild_type'))
    return f


CODE_FILES: Tuple[str, ...] = ('experiments/E137_heldout_readings.py', 'experiments/E160_coresponders.py',
                               'experiments/E150_heldout_panels_calyx.py', 'experiments/E152_odor_sampling.py',
                               'experiments/E143_megamat_fly_sampling.py', 'experiments/E158_calyx_released_panels.py',
                               'experiments/E158_calyx_grid_reads.py', 'experiments/E144_a1_malecns_calyces.py',
                               'kcq/stage_readings.py', 'kcq/population_fit.py')


def _run_digest(run) -> dict:
    files = sorted(getattr(run, 'files', []) or [], key=lambda e: e['path'])
    h = hashlib.sha256('\n'.join(f"{Path(e['path']).name} {e['sha256']}" for e in files).encode()).hexdigest()
    folder = _rel(Path(files[0]['path']).parent) if files else ''
    on = run.conditions.get('on', {})
    sc = on.get('spike_counts')
    return dict(tag=getattr(run, 'tag', ''), source=getattr(run, 'source', ''), folder=folder, n_files=len(files),
                files_digest=h, has_soma=sc is not None, stages=list(run.stages()),
                n_kcs=int(sc.shape[0]) if sc is not None else 0, n_stimuli=int(sc.shape[1]) if sc is not None else 0)


def inventory(log=print) -> List[dict]:
    """Every setting's saved mixture runs (no statistic): one entry per setting and wiring with its tag, source,
    folder, files' digest (sha256 over the names and sha256 of every file the loader read), stages and shape; a
    wiring not saved is listed with saved False."""
    out = []
    t0 = time.time()
    for s in settings():
        err = ''
        try:
            runs = load_runs(s['group'], s['name'], s['wirings'])
        except Exception as e:          # an inventory records a loader's failure, it does not stop on it
            runs, err = {}, f'{type(e).__name__}: {e}'[:300]
        for w in s['wirings']:
            r = runs.get(w)
            rec = dict(group=s['group'], name=s['name'], wiring=w, saved=r is not None, error=err)
            if r is not None:
                rec.update(_run_digest(r))
            out.append(rec)
        log(f"inventory {s['group']} {s['name']}: {len(runs)} of {len(s['wirings'])} ({time.time() - t0:.0f} s)")
    return out


def flies_record() -> dict:
    """The flies of each panel by E137's lock and the noise of each reading the model is read through (the trial
    noise's SD and trials per stimulus; no rise)."""
    L = e137_lock()
    out = {}
    for panel in PANELS:
        flies = sorted(k for k, v in L['flies'].items() if v['panel'] == panel)
        noise = {}
        for name, spec in MODEL_READINGS.items():
            if spec is None:
                continue
            pop, nz = fly_side(panel, spec[0], spec[1])
            noise[name] = dict(e137_reading=spec[0], units=spec[1], criterion=float(pop.criterion),
                               trial_noise=None if nz is None else nz.as_dict())
        out[panel] = dict(flies=flies, n_flies=len(flies), stimuli=[stim_name(panel, d) for d in DILUTIONS],
                          model_readings=noise)
    out['criteria'] = dict(L['criteria'])
    out['footing'] = dict(L['footing'])
    return out


def grid_record() -> List[dict]:
    """The grid's 24 cells (E158's CELLS): factors and the (group, name) each is read as."""
    out = []
    for c in _e158().CELLS:
        g, n = grid_setting(c)
        out.append(dict(cell=c.name, pn_inhadd=c.pn_inhadd, kckc=c.kckc, aplpn=c.aplpn, saved=c.saved, group=g,
                        name=n))
    return out


DEFINITIONS: Dict[str, str] = {
    'dilutions': "each mixture at -2, -1 and 0 (log10 of its dilution), three presentations each, in that order, in "
                 "consecutive blocks; the model's input at each the lab's measured ORN response (E134's mixture input)",
    'rise': 'for a panel, the response rate at 0 over that at -2 (APL on); beside, at -1 over -2 and the same two '
            "ratios of the mean response (rise_row; E137's _rise)",
    'flies_reading': "E137's, under its committed lock: the uploaded table's trials (components_first_block) in "
                     "baseline-noise units on megamat's footing, at megamat's soma criterion; one rise per fly; beside, "
                     'the first presentations and session z (FLY_READINGS)',
    'model_reading_of_record': "E137's re-score of a run: the reading's curve, the flies' trial noise and the flies' "
                               'criterion (components_first_block, noise units); beside, raw counts (two or more '
                               "spikes) and the curve set on the components' second block (MODEL_READINGS)",
    'measured_range': "from the lowest fly's rise to the highest (flies' reading of record)",
    'allowance': "each fly's rise divided by its own fall of the components from their first block to their second "
                 "(E137's position table); a construction, not a measurement",
    'settings': "E150's 27 saved settings and the family as fitted, on all eight wirings, and E158's 24 cells of the "
                "calyx grid (16 new; 8 are saved settings); beside, the male calyces' saved runs and E134's five "
                'other models',
    'ladder': "the family's calyx at the additive term 31.4 (the family held), 100, 314, 1000 and 3141",
    'change': "the log of a setting's rise minus the log of the family held's, wiring by wiring, with its mean and "
              'standard error over the wirings',
    'silent_at_m2': f'a wiring on which fewer than {MIN_RESPONDERS} KCs respond at -2 has no rise by that reading; it '
                    'is listed with its counts and counted as above every fly',
}
READING_NAMES: Dict[str, str] = {
    FLATTER: "below the lowest fly's rise on six of the eight wirings",
    STEEPER_MEASURED: "above the highest fly's rise on six of the eight",
    STEEPER_FLIES: "above the highest fly's allowance on six of the eight (at the control mixtures the allowance is two "
                   "flies')",
    INSIDE: 'none of these',
    STEEPENS: "(the weaker normalization, at a panel) the change of the family's calyx at 1000 is positive, beyond "
              'twice its standard error, with its sign on seven of the eight wirings',
    FLATTENS: 'likewise negative',
    NO_MOVE: 'otherwise',
    'near_tie': 'a name that differs between the reading of record and raw counts (rule 5)',
}
IDENTITIES: Dict[str, str] = {
    '1_flies': "every fly's rise returns E137's rise.csv (side 'flies') under every reading and units, all six ratios",
    '2_models': "the family as fitted and held on all eight wirings and E134's five other models return E137's rise.csv "
                "(side 'model') on every wiring by each of E137's readings and units and raw counts, all six ratios, "
                "through this path (E160's loaders and seed index, E160's e137_model_values)",
    '3_e150': "the family held, E139:F_inhadd1000 and E136:A1 on T return E150's views/errors.parquet at the control "
              "mixtures (key kc_soma/cmix/on, reading 'all'): strength, sharing, breadth and all views, through this "
              "path's loaders and E150's 'all' read",
}


def _lock_sha(rec: Mapping) -> str:
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(_jsonable(body), sort_keys=True).encode()).hexdigest()


def lock_contents(inv: Optional[List[dict]] = None, log=print) -> dict:
    """The lock: every definition of the entry tied to the code (DEFINITIONS, FLY_READINGS, MODEL_READINGS, the
    thresholds), the flies and their noise, the settings with the run inventory, the ladder and the grid, the names,
    the outcomes with their chances and order, (e) to (i), the identities, OPEN_POINTS, the holds, the operating
    point, the input files' and the code files' sha256."""
    inv = inventory(log) if inv is None else inv
    rec = dict(
        experiment=EXPERIMENT, step='lock (part L)', script=SCRIPT, planner=PLANNER, entry=ENTRY,
        commits={k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))},
        definitions=DEFINITIONS, panels=list(PANELS), dilutions=list(DILUTIONS),
        fly_readings={k: list(v) for k, v in FLY_READINGS.items()},
        model_readings={k: (None if v is None else list(v)) for k, v in MODEL_READINGS.items()},
        record=RECORD, near_tie_reading=RAW, rise_column=RISE, rise_columns=list(RISE_COLUMNS),
        thresholds=dict(min_responders=MIN_RESPONDERS, name_share=NAME_SHARE, min_name_wirings=MIN_NAME_WIRINGS,
                        move_share=MOVE_SHARE, move_se=MOVE_SE, need={str(n): need_of(n) for n in range(1, 9)},
                        need_move={str(n): need_of(n, MOVE_SHARE) for n in range(1, 9)}),
        flies=flies_record(), operating_point=dict(value=operating_point(), source="E134's held_rate('mixtures')",
                                                   entry_value=0.054),
        settings=settings(), inventory=inv,
        inventory_summary=dict(n=len(inv), n_saved=int(sum(bool(e['saved']) for e in inv)),
                               missing=[f"{e['group']}|{e['name']}|{e['wiring']}" for e in inv
                                        if not e['saved'] or not e.get('has_soma')]),
        ladder=[dict(name=n, pn_inhadd=a) for n, a in LADDER], grid=grid_record(),
        bases=dict(family_held=list(FAMILY_HELD), family_fitted=list(FAMILY_FITTED), rung_1000=list(RUNG_1000),
                   a1=list(A1)),
        reading_names=READING_NAMES, outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER), chances=CHANCES,
        beside=BESIDE, identities=IDENTITIES, identity_tolerance=IDENTITY_TOL,
        identity_e150=dict(settings=list(IDENTITY_E150_SETTINGS), key=IDENTITY_E150_KEY, wirings=list(T_WIRINGS)),
        g_stages=list(G_STAGES), price_targets=list(PRICE_TARGETS),
        open_points=[dict(p) for p in OPEN_POINTS], holds=list(HOLDS),
        files=_file_record(_files()), code_files=_file_record({c: H.HERE / c for c in CODE_FILES}),
        host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = _lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any statistic of this experiment already written in results/ (the lock comes first)."""
    found = []
    for pat in ('identity*', 'part_*', 'score*', 'classes.json', 'tables.md', 'provenance_*', RULINGS_NAME):
        found += [str(p) for p in results_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E168_lock.json, the same bytes, with 'sha256' of its
    contents); refuses a different existing lock or any statistic written before it. Then commit the copy."""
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
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before any other part')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's readings, thresholds, settings, ladder, grid and open points are the lock's (ValueError
    otherwise)."""
    bad = []
    if lock.get('fly_readings') != {k: list(v) for k, v in FLY_READINGS.items()}:
        bad.append('fly readings')
    if lock.get('model_readings') != {k: (None if v is None else list(v)) for k, v in MODEL_READINGS.items()}:
        bad.append('model readings')
    th = lock.get('thresholds') or {}
    if (th.get('min_responders'), th.get('name_share'), th.get('move_share'), th.get('move_se')) != \
            (MIN_RESPONDERS, NAME_SHARE, MOVE_SHARE, MOVE_SE):
        bad.append('thresholds')
    if [(s['group'], s['name']) for s in lock.get('settings') or []] != [(s['group'], s['name']) for s in settings()]:
        bad.append('settings')
    if [(e['name'], e['pn_inhadd']) for e in lock.get('ladder') or []] != [(n, a) for n, a in LADDER]:
        bad.append('ladder')
    if [e['cell'] for e in lock.get('grid') or []] != [c.name for c in _e158().CELLS]:
        bad.append('grid')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its
    sha256 its contents'; with `check` its input files unchanged and the code's constants the lock's (a changed code
    file is printed, not refused). PermissionError before; ValueError for a changed file, constant or sha256."""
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


# ---------------------------------------------------------------------------
# the identities (part L)

def _compare(rows: List[dict], identity: str, key: str, field: str, mine, saved) -> None:
    m, s = float(mine), float(saved)
    if np.isfinite(m) and np.isfinite(s):
        d = abs(m - s)
    else:
        d = 0.0 if (np.isnan(m) and np.isnan(s)) or (m == s) else np.inf
    rows.append(dict(identity=identity, key=key, field=field, mine=m, saved=s, abs_diff=float(d),
                     passed=bool(d <= IDENTITY_TOL)))


def _e137_rise_table() -> pd.DataFrame:
    return pd.read_csv(_shared('results', E137_RESULTS, 'rise.csv'), float_precision='round_trip')


def identity_flies(rows: List[dict], saved: Optional[pd.DataFrame] = None, log=print) -> None:
    """Identity 1: every fly's rise, under each of E137's readings and units, against E137's rise.csv."""
    E137 = _e137()
    saved = _e137_rise_table() if saved is None else saved
    readings = {f'{r}/{u}': (r, u) for r in E137.READINGS for u in E137.UNITS}
    mine = fly_rises(readings)
    s = saved[saved['side'] == 'flies'].set_index(['panel', 'reading', 'units', 'wiring'])
    for r in mine.to_dict('records'):
        k = (r['panel'], r['e137_reading'], r['units'], r['fly'])
        key = '|'.join(k)
        if k not in s.index:
            rows.append(dict(identity='1_flies', key=key, field='row', mine=np.nan, saved=np.nan, abs_diff=np.inf,
                             passed=False))
            continue
        for c in RISE_COLUMNS:
            _compare(rows, '1_flies', key, c, r[c], s.loc[k, c])
    n_saved = int(len(s))
    if n_saved != len(mine):
        rows.append(dict(identity='1_flies', key='count', field='rows', mine=float(len(mine)), saved=float(n_saved),
                         abs_diff=np.inf, passed=False))
    log(f'identity 1: {len(mine)} fly rows')


IDENTITY_MODEL_GROUPS: Tuple[Tuple[str, str, str], ...] = (
    ('fitted', 'family_fitted', 'family_fitted'), ('held', 'saved', 'family'),
    ('published_hemibrain', 'beside_models', 'published_hemibrain'), ('uniform_draw', 'beside_models', 'uniform_draw'),
    ('bouton_baseline', 'beside_models', 'bouton_baseline'), ('reference', 'beside_models', 'reference'),
    ('firing_ceiling', 'beside_models', 'firing_ceiling'))


def identity_models(rows: List[dict], saved: Optional[pd.DataFrame] = None, log=print) -> None:
    """Identity 2: the family as fitted and held and E134's five other models, through this path, against E137's
    rise.csv on every wiring, each of E137's readings and units, and raw counts."""
    E137 = _e137()
    saved = _e137_rise_table() if saved is None else saved
    s = saved[saved['side'] == 'model'].set_index(['panel', 'reading', 'units', 'group', 'wiring'])
    for g137, group, name in IDENTITY_MODEL_GROUPS:
        st = setting_of(group, name)
        runs = load_runs(group, name, st['wirings'])
        if len(runs) != len(st['wirings']):
            rows.append(dict(identity='2_models', key=f'{g137}|runs', field='runs', mine=float(len(runs)),
                             saved=float(len(st['wirings'])), abs_diff=np.inf, passed=False))
        for w, run in runs.items():
            si = seed_index(group, name, w)
            wl = run.wiring
            for panel in PANELS:
                for rd in E137.READINGS:
                    for u in E137.UNITS:
                        v, r = read_curve(run, panel, rd, u, si)
                        mine = rise_row(v, r, panel)
                        k = (panel, rd, u, g137, wl)
                        if k not in s.index:
                            rows.append(dict(identity='2_models', key='|'.join(k), field='row', mine=np.nan,
                                             saved=np.nan, abs_diff=np.inf, passed=False))
                            continue
                        for c in RISE_COLUMNS:
                            _compare(rows, '2_models', '|'.join(k), c, mine[c], s.loc[k, c])
                v, r = read_raw(run, panel)
                mine = rise_row(v, r, panel)
                k = (panel, 'raw_counts', 'spikes', g137, wl)
                for c in RISE_COLUMNS:
                    if k in s.index:
                        _compare(rows, '2_models', '|'.join(k), c, mine[c], s.loc[k, c])
                    else:
                        rows.append(dict(identity='2_models', key='|'.join(k), field=c, mine=np.nan, saved=np.nan,
                                         abs_diff=np.inf, passed=False))
        log(f'identity 2: {g137} ({len(runs)} runs)')


def e150_all_errors(run, wiring: str, key: str = IDENTITY_E150_KEY) -> dict:
    """A run's view errors at a held-out panel's somata by E150's 'all' read (`read_input`'s j=None branch: E134's
    lock's default soma reading with a fresh FlyCache at E136's seed index, E143's reference of the key on the run's
    odors, `reference_views` and `score_views`), with E143's reference cache in this experiment's local folder."""
    from experiments import E136_stage_population_fit as F
    from experiments import E143_megamat_fly_sampling as E143m
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    rd = R.read_run(run, stages=['kc_soma'], lock=R.require_lock(), flies=R.FlyCache(), seed_index=F.seed_index(wiring))
    st, pan, cond = key.split('/')
    pop = rd.populations.get((st, pan, cond))
    with E143m.views_at(local_dir('e143_views')):
        ref = E143m._reference(key, list(pop.values.columns))
        sc = PF.score_views(PF.reference_views(pop, ref), ref)
    return dict(strength=sc.views.get('strength'), sharing=sc.views.get('sharing'), breadth=sc.views.get('breadth'),
                all=sc.error)


def identity_e150(rows: List[dict], log=print) -> None:
    """Identity 3: three settings' view errors at the control mixtures on T against E150's views/errors.parquet."""
    e = pd.read_parquet(_shared('results', E150_RESULTS, 'views', 'errors.parquet'))
    e = e[(e['key'].astype(str) == IDENTITY_E150_KEY) & (e['reading'].astype(str) == 'all')]
    e = e.assign(name=e['name'].astype(str), wiring=e['wiring'].astype(str)).set_index(['name', 'wiring'])
    for name in IDENTITY_E150_SETTINGS:
        runs = load_runs('saved', name, T_WIRINGS)
        for w in T_WIRINGS:
            key = f'{name}|{w}'
            if w not in runs or (name, w) not in e.index:
                rows.append(dict(identity='3_e150', key=key, field='row', mine=np.nan, saved=np.nan, abs_diff=np.inf,
                                 passed=False))
                continue
            mine = e150_all_errors(runs[w], w)
            for c in ('strength', 'sharing', 'breadth', 'all'):
                _compare(rows, '3_e150', key, c, mine[c], e.loc[(name, w), c])
        log(f'identity 3: {name}')


def identities(log=print) -> dict:
    """Part L's three identities (module docstring), under the committed lock, written to identity.csv and
    identity.json (with the lock's sha256). Reads only the identities' values."""
    lock = require_lock()
    rows: List[dict] = []
    t0 = time.time()
    saved = _e137_rise_table()
    identity_flies(rows, saved, log)
    identity_models(rows, saved, log)
    identity_e150(rows, log)
    df = pd.DataFrame(rows)
    p = _write_csv(df, 'identity.csv')
    by = {k: dict(n=int(len(x)), passed=bool(x['passed'].all()), max_abs_diff=float(x['abs_diff'].max()),
                  n_failed=int((~x['passed']).sum()))
          for k, x in df.groupby('identity')}
    rec = dict(experiment=EXPERIMENT, part='identities (part L)', identities=IDENTITIES, by_identity=by,
               passed=bool(df['passed'].all() and len(by) == len(IDENTITIES)), tolerance=IDENTITY_TOL,
               lock_sha256=lock['sha256'], table='results/E168_mixture_dilution_rise/identity.csv',
               table_sha256=_sha256_file(p), seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
               commits={k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))})
    _write_json(results_dir() / 'identity.json', rec)
    log(f"identities: passed {rec['passed']}; " + ', '.join(f"{k} {v['n']} max {v['max_abs_diff']:.2e}"
                                                            for k, v in by.items()))
    return rec


# ---------------------------------------------------------------------------
# the rulings on OPEN_POINTS (recorded before parts F, M, N, G and the score)

def rulings_contents() -> dict:
    """The rulings' record: RULINGS, the planner, when it was ruled, the notes with their sha256 as they stand, the
    lock's sha256 and identity.json's."""
    lock = require_lock(check=False)
    ip = results_dir() / 'identity.json'
    notes = {n: _sha256_file(_shared(n)) for n in RULINGS_NOTES}
    return json.loads(json.dumps(_jsonable(dict(
        experiment=EXPERIMENT, record="the planner's rulings on the lock's open points (not the lock)",
        planner=RULINGS_PLANNER, ruled="2026-12-07, before any setting's rise was read", rulings=RULINGS,
        notes=list(RULINGS_NOTES), notes_sha256=notes, lock_sha256=lock['sha256'],
        identity_json_sha256=_sha256_file(ip) if ip.exists() else None, host=_host(), time=_now()))))


def _strip(d: Mapping) -> dict:
    return {k: v for k, v in d.items() if k not in ('time', 'host')}


def make_rulings_record() -> dict:
    """Writes the planner's rulings on OPEN_POINTS (RULINGS) to experiments/E168_rulings.json and results/.../
    rulings.json (the same bytes), after the committed lock and passed identities; refuses while RULINGS is None or to
    rewrite one that differs. Then commit the copy."""
    if RULINGS is None:
        raise PermissionError("no rulings yet: the planner rules on the lock's OPEN_POINTS first")
    lock = require_lock()
    ip = results_dir() / 'identity.json'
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
    print(f'wrote {RULINGS_COPY} and {shared}; commit {RULINGS_COPY.name} before part F', flush=True)
    return rec


def require_rulings(check: bool = True) -> dict:
    """The committed rulings record, the same bytes as results/.../rulings.json, with the code's RULINGS and the
    committed lock's sha256 (PermissionError before; ValueError for a record that differs). Its sha256 in 'sha256'."""
    from kcq import stage_readings as R
    if RULINGS is None or not RULINGS_COPY.exists():
        raise PermissionError("no rulings on the lock's open points yet: no setting's rise is read before them")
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
    ip = results_dir() / 'identity.json'
    if not ip.exists() or not json.loads(ip.read_text()).get('passed'):
        raise RuntimeError('an identity failed or is missing: outcome (z), it stops at the lock')
    return lock, rul


def _read_once(name: str) -> None:
    """Parts M and G are read once (the rulings' edit 2): PermissionError where their table exists. A code error found
    afterwards is named before any re-read, and the first table is kept under a dated name."""
    if (results_dir() / name).exists():
        raise PermissionError(f'{name} exists: this part is read once (keep it under a dated name before any re-read)')


def provenance(part: str, lock: Mapping, rul: Mapping, **extra) -> None:
    rec = dict(experiment=EXPERIMENT, part=part, script=SCRIPT, host=_host(), time=_now(), lock_sha256=lock['sha256'],
               rulings_sha256=rul.get('sha256'), commits=H.code_commits(),
               code_files_now={c: _sha256_file(H.HERE / c) for c in CODE_FILES}, **extra)
    _write_json(results_dir() / f'provenance_{part}.json', rec)


# ---------------------------------------------------------------------------
# part F: the flies

def part_f(log=print) -> pd.DataFrame:
    """Part F: each fly's rise and allowance at each panel under FLY_READINGS (part_f_flies.csv) and the flies' range
    per panel and reading (part_f_range.csv)."""
    lock, rul = _gate()
    fl = with_allowance(fly_rises())
    _write_csv(fl, 'part_f_flies.csv')
    rg = pd.DataFrame([dict({k: v for k, v in flies_range(fl, p, r).items() if not isinstance(v, list)},
                            flies='; '.join(flies_range(fl, p, r)['flies']))
                       for p in PANELS for r in FLY_READINGS])
    _write_csv(rg, 'part_f_range.csv')
    provenance('part_f', lock, rul)
    log(rg.to_string())
    return fl


def _flies_table() -> pd.DataFrame:
    p = results_dir() / 'part_f_flies.csv'
    if not p.exists():
        raise RuntimeError('part_f_flies.csv: run --part f first')
    return pd.read_csv(p)


# ---------------------------------------------------------------------------
# part M: the settings

def realism_of_record(group: str, name: str, wirings: Sequence[str]) -> Dict[str, str]:
    """Per wiring, the realism flag of the setting's saved APL16 run (E136's `apl16_realism`, '' inside every band;
    None where no APL16 run is saved)."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    try:
        runs = load_runs(group, name, wirings, inp='apl16')
    except Exception:
        runs = {}
    out = {}
    for w in wirings:
        r = runs.get(w)
        if r is None:
            out[w] = None
            continue
        o = {k: r.conditions[k]['responses'] for k in R.CONDITIONS}
        f = F.apl16_realism(o['on'], o['off'])['realism_flag']
        out[w] = f if isinstance(f, str) else ''
    return out


def part_m(log=print) -> pd.DataFrame:
    """Part M: every setting's rises on every wiring at each panel by every model reading (part_m_rises.csv; a setting
    or wiring without a soma table is listed in part_m_missing.csv and not read) and the realism flags of record per
    wiring (part_m_realism.csv). Read once: refuses where part_m_rises.csv exists (the rulings' edit 2)."""
    _read_once('part_m_rises.csv')
    lock, rul = _gate()
    t0 = time.time()
    rows, missing, real = [], [], []
    for s in settings():
        runs = load_runs(s['group'], s['name'], s['wirings'])
        for w in s['wirings']:
            if w not in runs or runs[w].conditions.get('on', {}).get('spike_counts') is None:
                missing.append(dict(group=s['group'], name=s['name'], wiring=w))
        runs = {w: r for w, r in runs.items() if r.conditions.get('on', {}).get('spike_counts') is not None}
        df = model_rises(s['group'], s['name'], runs)
        if len(df):
            df.insert(2, 'role', s['role'])
            rows.append(df)
        for w, f in realism_of_record(s['group'], s['name'], s['wirings']).items():
            real.append(dict(group=s['group'], name=s['name'], wiring=w, realism_flag=f, has_apl16=f is not None))
        log(f"part M {s['group']} {s['name']}: {len(runs)} runs ({time.time() - t0:.0f} s)")
    out = pd.concat(rows, ignore_index=True)
    _write_csv(out, 'part_m_rises.csv')
    _write_csv(pd.DataFrame(missing, columns=['group', 'name', 'wiring']), 'part_m_missing.csv')
    _write_csv(pd.DataFrame(real), 'part_m_realism.csv')
    provenance('part_m', lock, rul, operating_point=operating_point(), seconds=round(time.time() - t0, 1))
    return out


def _rises_table() -> pd.DataFrame:
    p = results_dir() / 'part_m_rises.csv'
    if not p.exists():
        raise RuntimeError('part_m_rises.csv: run --part m first')
    return pd.read_csv(p, keep_default_na=False, na_values=[''])


def _series(m: pd.DataFrame, group: str, name: str, panel: str, reading: str,
            column: str = RISE) -> Tuple[pd.Series, pd.Series]:
    x = m[(m['group'] == group) & (m['name'] == name) & (m['panel'] == panel) & (m['reading'] == reading)]
    x = x.set_index('wiring')
    sil = x['silent'].astype(str).str.lower().isin(['true', '1'])
    return x[column].astype(float), sil


def names_table(m: pd.DataFrame, flies: pd.DataFrame) -> pd.DataFrame:
    """Every setting's name at each panel by each reading against the flies' range by the record, with the near-tie
    (record against raw counts) and, for a setting read on all eight wirings, its name on S and on T ('label_S',
    'label_T': three of four; the rulings' edit 5)."""
    rows = []
    for (g, n), _ in m.groupby(['group', 'name'], sort=False):
        for panel in PANELS:
            rng = flies_range(flies, panel, RECORD)
            here = []
            for reading in MODEL_READINGS:
                r, sil = _series(m, g, n, panel, reading)
                if not len(r):
                    continue
                rec = dict(group=g, name=n, panel=panel, reading=reading, **reading_name(r, sil, rng))
                eight = set(WIRINGS) <= set(r.index)
                for half, ws in (('S', S_WIRINGS), ('T', T_WIRINGS)):
                    rec[f'label_{half}'] = (reading_name(r.reindex(list(ws)), sil.reindex(list(ws)), rng)['label']
                                            if eight else '')
                here.append(rec)
            names = {x['reading']: x['label'] for x in here}
            for x in here:
                x['near_tie'] = near_tie(names.get(RECORD, ''), names.get(RAW, ''))
            rows += here
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# part N: the changes

def base_of(group: str, name: str) -> Optional[Tuple[str, str]]:
    """The base of a setting's change (the lock's open point 'change_bases'): the family held; a male calyx's setting
    its calyx's own family; none for the hemibrain-argmax calyx and E134's other models."""
    if group == 'male':
        cx = name.split(':', 1)[0]
        return ('male', f'{cx}:family')
    if group in ('male_beside', 'beside_models'):
        return None
    return FAMILY_HELD


def change_of(m: pd.DataFrame, setting: Tuple[str, str], base: Tuple[str, str], panel: str, reading: str,
              column: str = RISE) -> dict:
    r, s = _series(m, setting[0], setting[1], panel, reading, column)
    b, bs = _series(m, base[0], base[1], panel, reading, column)
    ch = paired_change(r, b, s, bs)
    ch['move'] = move_name(ch)
    ch['signs_alone'] = signs_alone(ch)
    return ch


def _change_row(kind: str, setting: Tuple[str, str], base: Tuple[str, str], panel: str, reading: str, ch: dict,
                **extra) -> dict:
    return dict(kind=kind, group=setting[0], name=setting[1], base_group=base[0], base_name=base[1], panel=panel,
                reading=reading, **extra, **{k: v for k, v in ch.items() if k != 'changes'},
                changes=json.dumps(ch['changes']))


def grid_cells_by() -> Dict[Tuple[float, float, float], Tuple[str, str]]:
    """(pn_inhadd, kckc, aplpn) -> the cell's (group, name)."""
    return {(c.pn_inhadd, round(c.kckc, 6), c.aplpn): grid_setting(c) for c in _e158().CELLS}


def part_n(log=print) -> pd.DataFrame:
    """Part N: every setting's change from its base (kind 'setting'), the ladder's steps between neighbouring rungs
    ('ladder_step'), and on the grid the rung's change at each calyx cell ('grid_rung'), the dose's at each rung and
    APL->bouton ('grid_dose') and APL->bouton's at each rung and dose ('grid_aplpn'); each at each panel by each model
    reading, for the rise and the mean response's rise (column). part_n_changes.csv."""
    lock, rul = _gate()
    m = _rises_table()
    E158 = _e158()
    rows = []
    cols = (RISE, 'mean_0_over_m2')
    for panel in PANELS:
        for reading in MODEL_READINGS:
            for col in cols:
                for (g, n), _ in m.groupby(['group', 'name'], sort=False):
                    b = base_of(g, n)
                    if b is None or (g, n) == b:
                        continue
                    rows.append(_change_row('setting', (g, n), b, panel, reading, change_of(m, (g, n), b, panel,
                                                                                            reading, col), column=col))
                lad = [('saved', s) for s, _ in LADDER]
                for lo, hi in zip(lad[:-1], lad[1:]):
                    rows.append(_change_row('ladder_step', hi, lo, panel, reading,
                                            change_of(m, hi, lo, panel, reading, col), column=col))
                cells = grid_cells_by()
                ks = [round(k, 6) for k in E158.KCKC_LEVELS]
                for k in ks:
                    for b in E158.APLPN_LEVELS:
                        base = cells[(E158.PN_INHADD_DEFAULT, k, b)]
                        for a in E158.INHADD_LEVELS[1:]:
                            rows.append(_change_row('grid_rung', cells[(a, k, b)], base, panel, reading,
                                                    change_of(m, cells[(a, k, b)], base, panel, reading, col),
                                                    column=col, pn_inhadd=a, kckc=k, aplpn=b))
                for a in E158.INHADD_LEVELS:
                    for b in E158.APLPN_LEVELS:
                        base = cells[(a, ks[0], b)]
                        for k in ks[1:]:
                            rows.append(_change_row('grid_dose', cells[(a, k, b)], base, panel, reading,
                                                    change_of(m, cells[(a, k, b)], base, panel, reading, col),
                                                    column=col, pn_inhadd=a, kckc=k, aplpn=b))
                    for k in ks:
                        lo_b, hi_b = max(E158.APLPN_LEVELS), min(E158.APLPN_LEVELS)
                        rows.append(_change_row('grid_aplpn', cells[(a, k, hi_b)], cells[(a, k, lo_b)], panel, reading,
                                                change_of(m, cells[(a, k, hi_b)], cells[(a, k, lo_b)], panel, reading,
                                                          col), column=col, pn_inhadd=a, kckc=k, aplpn=hi_b))
    df = pd.DataFrame(rows)
    _write_csv(df, 'part_n_changes.csv')
    provenance('part_n', lock, rul)
    log(f'part N: {len(df)} changes')
    return df


# ---------------------------------------------------------------------------
# part G: the stages

def stage_sums(run, panel: str) -> pd.DataFrame:
    """Part G for one run at one panel: per stage of G_STAGES, the summed signed response (APL on; kcq.stage_readings'
    `stage_changes`: the ORN input's deltas, each PN's, bouton's and claw's window mean minus its settled pre-odor
    mean, the KCs' spike counts) at each dilution and its rises (0 over -2, -1 over -2); a stage the run lacks is
    left out."""
    from kcq import stage_readings as R
    stims = [stim_name(panel, d) for d in DILUTIONS]
    rows = []
    have = set(run.stages())
    for st in G_STAGES:
        if st not in have:
            continue
        X = R.stage_changes(run, st, 'on', stims)
        s = X.sum(axis=0)
        lo = float(s[stims[0]])
        rows.append(dict(stage=st, n_units=int(X.shape[0]), sum_m2=lo, sum_m1=float(s[stims[1]]),
                         sum_0=float(s[stims[2]]), rise_0_over_m2=float(s[stims[2]]) / lo if lo else np.nan,
                         rise_m1_over_m2=float(s[stims[1]]) / lo if lo else np.nan))
    return pd.DataFrame(rows)


def part_g(log=print) -> pd.DataFrame:
    """Part G: the ladder's five settings on all eight wirings, the rise of the summed response at each stage and the
    step from the stage before (part_g_stages.csv). Read once: refuses where part_g_stages.csv exists (the rulings'
    edit 2)."""
    _read_once('part_g_stages.csv')
    lock, rul = _gate()
    rows = []
    for name, a in LADDER:
        runs = load_runs('saved', name, WIRINGS)
        for w, run in runs.items():
            for panel in PANELS:
                df = stage_sums(run, panel)
                lr = np.log(df['rise_0_over_m2'].astype(float).where(df['rise_0_over_m2'] > 0))
                df['step_log_rise'] = lr.diff()
                df.insert(0, 'panel', panel)
                df.insert(0, 'wiring', w)
                df.insert(0, 'pn_inhadd', a)
                df.insert(0, 'name', name)
                rows.append(df)
        log(f'part G {name}: {len(runs)} runs')
    out = pd.concat(rows, ignore_index=True)
    _write_csv(out, 'part_g_stages.csv')
    provenance('part_g', lock, rul)
    return out


# ---------------------------------------------------------------------------
# part S: the score

def price_table() -> pd.DataFrame:
    """Each setting's price on the APL effect (the lock's open point 'price', as ruled; edit 11): E139's and E141's
    price_value (of record); the family 0; the grid's new cells by E139's rule from E158's score_apl16.csv, not of
    record, given only where the rule returns every saved cell's price of record within 1e-9 (the 'check' rows,
    'check_abs_diff'); otherwise no grid price, and the source says why."""
    rows = []
    srcs = {'E139': json.loads(_shared('results', E139_RESULTS, 'classes.json').read_text())['classes'],
            'E141': json.loads(_shared('results', E141_RESULTS, 'classes.json').read_text())['classes']}
    rows.append(dict(group='saved', name='family', price=0.0, source='the base', of_record=True))
    for exp, cl in srcs.items():
        for arm, c in cl.items():
            p = (c.get('price_on_apl_effect') or {}).get('price_value')
            if p is None or (exp == 'E141' and arm in srcs['E139']):     # E141's copies of E139's arms
                continue
            nm = 'E136:A1' if arm == 'A1' else f'{exp}:{arm}'
            rows.append(dict(group='saved', name=nm, price=float(p), source=f'{exp} classes.json', of_record=True,
                             flagged_wirings=json.dumps(c.get('flagged_wirings') or {})))
    sc = pd.read_csv(_shared('results', E158_RESULTS, 'score_apl16.csv'))
    E158 = _e158()
    fam = sc[sc['arm'] == E158.cell_name(E158.PN_INHADD_DEFAULT, 1.0, 1.0)].set_index('wiring')
    known = {r['name']: r['price'] for r in rows}
    grid, checks = [], []
    for c in E158.CELLS:
        x = sc[sc['arm'] == c.name].set_index('wiring')
        per = [float((x[f'price_{t}_pattern'] - fam[f'price_{t}_pattern']).reindex(list(T_WIRINGS)).mean())
               for t in PRICE_TARGETS]
        val = float(np.max(per)) if per and np.all(np.isfinite(per)) else np.nan
        g, n = grid_setting(c)
        if g == 'grid':
            grid.append(dict(group=g, name=n, price=val, source="E139's rule on E158's score_apl16.csv (not of record)",
                             of_record=False))
        elif n in known:
            checks.append(dict(group='check', name=n, price=val, source="E139's rule on E158's score_apl16.csv",
                               of_record=False, check_abs_diff=abs(val - known[n])))
    ok = bool(checks) and all(np.isfinite(r['check_abs_diff']) and r['check_abs_diff'] <= 1e-9 for r in checks)
    if not ok:
        worst = max((r['check_abs_diff'] for r in checks), default=np.nan)
        for r in grid:
            r['price'] = np.nan
            r['source'] = (f"none: E139's rule on E158's score_apl16.csv does not return every saved cell's price of "
                           f"record within 1e-9 (largest difference {worst:.3g})")
    return pd.DataFrame(rows + grid + checks)


def realism_marks(real: pd.DataFrame) -> pd.DataFrame:
    """Per setting, the wirings with a realism flag of record and those where the family held is flagged too."""
    fam = real[(real['group'] == FAMILY_HELD[0]) & (real['name'] == FAMILY_HELD[1])].set_index('wiring')['realism_flag']
    rows = []
    for (g, n), x in real.groupby(['group', 'name'], sort=False):
        fl = x[x['realism_flag'].fillna('').astype(str) != '']
        rows.append(dict(group=g, name=n, has_apl16=bool(x['has_apl16'].astype(str).str.lower().eq('true').any()),
                         flagged=bool(len(fl)), flagged_wirings='; '.join(f'{w}: {f}' for w, f in
                                                                         zip(fl['wiring'], fl['realism_flag'])),
                         family_flagged_same=', '.join(w for w in fl['wiring'] if str(fam.get(w, '') or '') != '')))
    return pd.DataFrame(rows)


SAVED_FLAG_SOURCES: Tuple[str, ...] = (E139_RESULTS, E141_RESULTS, E158_RESULTS)


def realism_check(real: pd.DataFrame) -> pd.DataFrame:
    """The marks against the saved scores' flags (E139's, E141's and E158's score_apl16.csv, per arm and wiring): one
    row per mark that differs; the saved flag stands (the ruling on realism_of_record)."""
    E158 = _e158()
    to_setting = {'family': ('saved', 'family'), 'A1': A1}
    rows = []
    for exp in SAVED_FLAG_SOURCES:
        sc = pd.read_csv(_shared('results', exp, 'score_apl16.csv'), keep_default_na=False)
        for r in sc[['arm', 'wiring', 'realism_flag']].to_dict('records'):
            arm = str(r['arm'])
            if arm in to_setting:
                g, n = to_setting[arm]
            elif exp == E158_RESULTS:
                try:
                    g, n = grid_setting(E158.cell(arm))
                except KeyError:
                    continue
            else:
                g, n = 'saved', f"{exp.split('_')[0]}:{arm}"
            x = real[(real['group'] == g) & (real['name'] == n) & (real['wiring'].astype(str) == str(r['wiring']))]
            if not len(x):
                continue
            mine, saved = str(x['realism_flag'].iloc[0] or ''), str(r['realism_flag'] or '')
            if mine != saved:
                rows.append(dict(source=exp, arm=arm, group=g, name=n, wiring=r['wiring'], mark=mine, saved_flag=saved))
    return pd.DataFrame(rows, columns=['source', 'arm', 'group', 'name', 'wiring', 'mark', 'saved_flag'])


def held_table(m: pd.DataFrame, op: float) -> pd.DataFrame:
    """The held marks (the rulings' edit 6): one row per setting and wiring, its overall response rate, its ratio to
    the operating point minus 1 and 'held' (within HOLD_TOL, E150's hold test on the APL-on rate)."""
    x = m.drop_duplicates(['group', 'name', 'wiring'])[['group', 'name', 'role', 'wiring', 'overall_rate']].copy()
    x['operating_point'] = float(op)
    x['rel_dev'] = x['overall_rate'].astype(float) / float(op) - 1.0
    x['held'] = x['rel_dev'].abs() <= HOLD_TOL
    return x.reset_index(drop=True)


G_CHAIN: Tuple[str, ...] = ('orn', 'pn_bouton', 'kc_claw', 'kc_soma')     # the steps of record
G_HALF: Tuple[Tuple[str, str], ...] = (('orn', 'pn_dendrite'), ('pn_dendrite', 'pn_bouton'))   # beside


def _mse(x: pd.Series) -> Tuple[float, float, int]:
    x = pd.Series(x, dtype=float)
    x = x[np.isfinite(x)]
    n = int(len(x))
    return (float(x.mean()) if n else np.nan, float(x.std(ddof=1) / math.sqrt(n)) if n >= 2 else np.nan, n)


def stage_steps(g: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, List[str]]]:
    """(g) as ruled (edit 10): per wiring, the steps of the log rise on the chain orn, pn_bouton, kc_claw, kc_soma
    (kind 'chain'), and the dendrites' two half-steps (kind 'dendrites_beside'); a wiring with a non-positive sum at -2
    or at 0 at any stage and rung is left out of that panel everywhere and listed. Returns (per panel, stage, kind and
    rung: the mean and standard error of the step and of the step minus the family's on the same wiring; the
    per-wiring steps; the wirings left out per panel)."""
    g = g.copy()
    bad = ~((g['sum_m2'].astype(float) > 0) & (g['sum_0'].astype(float) > 0))
    dropped = {p: sorted(set(g.loc[bad & (g['panel'] == p), 'wiring'].astype(str))) for p in PANELS}
    keep = g[[str(w) not in dropped.get(p, []) for p, w in zip(g['panel'], g['wiring'])]].copy()
    keep['log_rise'] = np.log(keep['rise_0_over_m2'].astype(float))
    piv = keep.pivot_table(index=['panel', 'name', 'pn_inhadd', 'wiring'], columns='stage', values='log_rise')
    pairs = [(a, b, 'chain') for a, b in zip(G_CHAIN[:-1], G_CHAIN[1:])] + [(a, b, 'dendrites_beside')
                                                                           for a, b in G_HALF]
    rows = []
    for (p, n, a, w), r in piv.iterrows():
        for lo, hi, kind in pairs:
            if lo in r.index and hi in r.index:
                rows.append(dict(panel=p, name=n, pn_inhadd=a, wiring=w, from_stage=lo, stage=hi, kind=kind,
                                 step=float(r[hi] - r[lo])))
    st = pd.DataFrame(rows)
    fam = st[st['name'] == LADDER[0][0]].set_index(['panel', 'from_stage', 'stage', 'wiring'])['step']
    st['step_minus_family'] = [float(r.step - fam.get((r.panel, r.from_stage, r.stage, r.wiring), np.nan))
                               for r in st.itertuples()]
    out = []
    for (p, lo, hi, kind, n, a), x in st.groupby(['panel', 'from_stage', 'stage', 'kind', 'name', 'pn_inhadd'],
                                                 sort=False):
        m1, s1, k1 = _mse(x['step'])
        m2, s2, k2 = _mse(x['step_minus_family'])
        out.append(dict(panel=p, from_stage=lo, stage=hi, kind=kind, name=n, pn_inhadd=a, mean_step=m1, se_step=s1,
                        n=k1, mean_minus_family=m2, se_minus_family=s2, n_paired=k2,
                        beyond_2se=bool(np.isfinite(m2) and np.isfinite(s2) and abs(m2) > MOVE_SE * s2)))
    return pd.DataFrame(out), st, dropped


def ladder_e(ch: pd.DataFrame, m: pd.DataFrame, panel: str, reading: str = RECORD) -> dict:
    """(e) as ruled (edit 8): from the `changes` of the ladder's rows, the wirings finite at every rung, the means over
    them (0 at the family), n_common and each rung's count of silent wirings; fewer than four common wirings: "not read
    on the means"; the steps' moves beside."""
    per = {}
    for n, _ in LADDER[1:]:
        r = ch[(ch['kind'] == 'setting') & (ch['group'] == 'saved') & (ch['name'] == n) & (ch['panel'] == panel) &
               (ch['reading'] == reading) & (ch['column'] == RISE)]
        per[n] = json.loads(r['changes'].iloc[0]) if len(r) else {}
    common = [w for w in WIRINGS if all(per[n].get(w) is not None for n in per)]
    means = [0.0] + [float(np.mean([per[n][w] for w in common])) if common else np.nan for n in per]
    silent = {}
    for n, _ in LADDER:
        _, sil = _series(m, 'saved', n, panel, reading)
        silent[n] = int(sil.sum())
    steps = ch[(ch['kind'] == 'ladder_step') & (ch['panel'] == panel) & (ch['reading'] == reading) &
               (ch['column'] == RISE)][['name', 'base_name', 'mean', 'se', 'n_signed', 'move', 'signs_alone']]
    direction = one_direction(means) if len(common) >= MIN_NAME_WIRINGS else 'not read on the means'
    return dict(common_wirings=common, n_common=len(common), means=means, rungs=[a for _, a in LADDER],
                direction=direction, silent=silent, steps=steps.to_dict('records'))


def gives_back(move: str, rung_move: str) -> bool:
    """(f) as ruled (edit 9): a change gives back where its move is named ("steepens the rise" or "flattens it") and is
    the opposite of the rung 1000's named move at that panel; never where the rung 1000's move is not named."""
    named = (STEEPENS, FLATTENS)
    return bool(move in named and rung_move in named and move != rung_move)


def _bool(x) -> bool:
    return str(x).strip().lower() in ('true', '1', '1.0')


NAME_FIELDS: Tuple[str, ...] = ('label', 'flatter', 'steeper_measured', 'steeper_flies', 'by_silence', 'n_wirings',
                                'need', 'n_silent', 'n_below_lowest', 'n_above_highest', 'n_above_allowance',
                                'median', 'lowest', 'highest', 'label_S', 'label_T', 'near_tie')
CHANGE_FIELDS: Tuple[str, ...] = ('mean', 'se', 'n', 'n_signed', 'n_pos', 'n_neg', 'n_setting_silent', 'ratio', 'move',
                                  'signs_alone')


def no_allowance_fly(flies: pd.DataFrame, m: pd.DataFrame, panel: str) -> Optional[dict]:
    """(edit 7) At a panel whose highest-rise fly (by the record) has no allowance: that fly's rise over the lowest and
    the highest measured fall of the panel's flies, and how many wirings of the rung 1000 and of A1 (by the record) lie
    above each (a silent wiring counts above)."""
    x = flies[(flies['panel'] == panel) & (flies['reading'] == RECORD)]
    top = x.loc[x[RISE].astype(float).idxmax()]
    if np.isfinite(float(top.get('allowance', np.nan))):
        return None
    falls = x['fall_rate'].astype(float)
    falls = falls[np.isfinite(falls)]
    if not len(falls):
        return None
    rise = float(top[RISE])
    out = dict(fly=str(top['fly']), rise=rise, over_lowest_fall=rise / float(falls.min()),
               over_highest_fall=rise / float(falls.max()), lowest_fall=float(falls.min()),
               highest_fall=float(falls.max()))
    for lab, s in (('rung_1000', RUNG_1000), ('A1', A1)):
        r, sil = _series(m, s[0], s[1], panel, RECORD)
        for k in ('over_lowest_fall', 'over_highest_fall'):
            out[f'{lab}_above_{k}'] = int(((r > out[k]) & ~sil).sum() + sil.sum())
        out[f'{lab}_n_wirings'] = int(len(r))
    return out


def all_name_ties(names: pd.DataFrame) -> List[str]:
    """Every setting and panel whose name differs between the reading of record and raw counts (rule 5)."""
    x = names[(names['reading'] == RECORD) & names['near_tie'].astype(bool)]
    return [f'{r.group}|{r.name}|{r.panel}: {r.label} by the record' for r in x.itertuples()]


def all_move_ties(ch: pd.DataFrame) -> List[str]:
    """Every setting's change from its base, at each panel, whose move differs between the reading of record and raw
    counts (rule 5)."""
    x = ch[(ch['kind'] == 'setting') & (ch['column'] == RISE)]
    a = x[x['reading'] == RECORD].set_index(['group', 'name', 'panel'])['move']
    b = x[x['reading'] == RAW].set_index(['group', 'name', 'panel'])['move']
    return [f'{g}|{n}|{p}: {a[(g, n, p)]} by the record, {b[(g, n, p)]} on raw counts' for g, n, p in a.index
            if (g, n, p) in b.index and a[(g, n, p)] != b[(g, n, p)]]


def part_score(log=print) -> dict:
    """Part S: the names (score_names.csv), the changes' moves (from part_n_changes.csv), the outcome by each model
    reading, the records of the rung 1000 and of A1, (e) to (i), the held marks, the price and the realism marks
    (score_held.csv, score_price.csv, score_realism.csv, score_realism_check.csv, score_stage_steps.csv,
    score_stage_steps_wirings.csv) and classes.json."""
    lock, rul = _gate()
    flies = _flies_table()
    m = _rises_table()
    ch = pd.read_csv(results_dir() / 'part_n_changes.csv')
    names = names_table(m, flies)
    _write_csv(names, 'score_names.csv')
    op = operating_point()

    def sel(kind, g, n, panel, reading, col=RISE):
        return ch[(ch['kind'] == kind) & (ch['group'] == g) & (ch['name'] == n) & (ch['panel'] == panel) &
                  (ch['reading'] == reading) & (ch['column'] == col)]

    def nm(g, n, panel, reading):
        return names[(names['group'] == g) & (names['name'] == n) & (names['panel'] == panel) &
                     (names['reading'] == reading)]

    # the records of the rung 1000 and of A1 (edit 7)
    named = {}
    for lab, s in (('rung_1000', RUNG_1000), ('A1', A1)):
        named[lab] = {p: {rd: {k: nm(*s, p, rd)[k].iloc[0] for k in NAME_FIELDS if k in names} for rd in MODEL_READINGS}
                      for p in PANELS}
    rung_change = {p: {rd: {k: sel('setting', *RUNG_1000, p, rd)[k].iloc[0] for k in CHANGE_FIELDS}
                       for rd in MODEL_READINGS} for p in PANELS}
    a1_change = {p: {rd: {k: sel('setting', *A1, p, rd)[k].iloc[0] for k in CHANGE_FIELDS}
                     for rd in MODEL_READINGS} for p in PANELS}
    by_reading, a_panels_by = {}, {}
    for rd in MODEL_READINGS:
        moves = {p: str(rung_change[p][rd]['move']) for p in PANELS}
        a_p = {p: [lab for lab in named if _bool(named[lab][p][rd]['steeper_flies'])] for p in PANELS}
        a_panels_by[rd] = {p: v for p, v in a_p.items() if v}
        by_reading[rd] = outcome(moves, {p: bool(a_p[p]) for p in PANELS}, True)
    letter = dict(by_reading[RECORD])
    a_panels = a_panels_by[RECORD]
    a_kiwi_only = bool(letter['letter'] == 'a' and set(a_panels) == {'kmix'})
    if a_kiwi_only:
        letter['text'] = ('(a), at the kiwi mixtures only: ' + letter['text'] + " The control mixtures' names: "
                          + ', '.join(f"{lab} {named[lab]['cmix'][RECORD]['label']}" for lab in named))
    which_c = None
    if letter['letter'] == 'c':
        which_c = {p: rung_change[p][RECORD]['move'] for p in PANELS}
    near_ties = dict(letter=by_reading[RECORD]['letter'] != by_reading[RAW]['letter'],
                     moves={p: rung_change[p][RECORD]['move'] != rung_change[p][RAW]['move'] for p in PANELS},
                     a1_moves={p: a1_change[p][RECORD]['move'] != a1_change[p][RAW]['move'] for p in PANELS},
                     names={lab: {p: named[lab][p][RECORD]['label'] != named[lab][p][RAW]['label'] for p in PANELS}
                            for lab in named},
                     all_names=all_name_ties(names), all_moves=all_move_ties(ch))
    # the held marks (edit 6)
    held = held_table(m, op)
    _write_csv(held, 'score_held.csv')
    not_held = held[~held['held']]
    nh_list = [f'{r.group}|{r.name}|{r.wiring}' for r in not_held.itertuples()]
    nh_key = {(RUNG_1000[0], RUNG_1000[1]): 'rung_1000', (A1[0], A1[1]): 'A1'}
    nh_named = sorted({nh_key[(r.group, r.name)] for r in not_held.itertuples() if (r.group, r.name) in nh_key})
    # (e), (f), (g), (h), (i)
    e = {p: ladder_e(ch, m, p) for p in PANELS}
    f = {}
    for p in PANELS:
        rm = str(rung_change[p][RECORD]['move'])
        x = ch[(ch['kind'].isin(['grid_dose', 'grid_aplpn'])) & (ch['panel'] == p) & (ch['reading'] == RECORD) &
               (ch['column'] == RISE) & (ch['pn_inhadd'].astype(float) == 1000.0)]
        f[p] = dict(rung_1000_move=rm, rows=[dict(kind=r['kind'], name=r['name'], base=r['base_name'], kckc=r['kckc'],
                                                  aplpn=r['aplpn'], mean=r['mean'], se=r['se'], move=r['move'],
                                                  signs_alone=r['signs_alone'], gives_back=gives_back(r['move'], rm))
                                             for r in x.to_dict('records')])
    g = {}
    gp = results_dir() / 'part_g_stages.csv'
    if gp.exists():
        summ, per_w, dropped = stage_steps(pd.read_csv(gp))
        _write_csv(summ, 'score_stage_steps.csv')
        _write_csv(per_w, 'score_stage_steps_wirings.csv')
        for p in PANELS:
            x = summ[(summ['panel'] == p) & (summ['kind'] == 'chain') & (summ['pn_inhadd'].astype(float) == 1000.0)]
            rec = dict(dropped_wirings=dropped.get(p, []))
            if len(x):
                i = x['mean_minus_family'].abs().idxmax()
                rec.update(stage=str(x.loc[i, 'stage']), from_stage=str(x.loc[i, 'from_stage']),
                           mean_minus_family=float(x.loc[i, 'mean_minus_family']),
                           se_minus_family=float(x.loc[i, 'se_minus_family']), beyond_2se=bool(x.loc[i, 'beyond_2se']))
            g[p] = rec
    h = {}
    for p in PANELS:
        x = names[(names['panel'] == p) & (names['reading'] == RECORD)]
        main = x[x['group'].isin(['saved', 'family_fitted'])]
        h[p] = {lab: sorted(main[main[flag].astype(bool)]['name'].tolist())
                for lab, flag in ((FLATTER, 'flatter'), (STEEPER_MEASURED, 'steeper_measured'),
                                  (STEEPER_FLIES, 'steeper_flies'))}
        gr = x[x['group'] == 'grid']
        h[p]['grid_beside'] = {r['name']: r['label'] for r in gr.to_dict('records')}
    i_ = {}
    for p in PANELS:
        fr = flies_range(flies, p, RECORD, 'mean_0_over_m2')
        rows = {}
        for s in (FAMILY_HELD, FAMILY_FITTED, RUNG_1000, A1):
            for rd in (RECORD, RAW):
                r, _ = _series(m, s[0], s[1], p, rd, 'mean_0_over_m2')
                rows[f'{s[1]}|{rd}'] = dict(median=float(r.median()), lowest=float(r.min()), highest=float(r.max()))
        i_[p] = dict(flies=dict(median=fr['median'], lowest=fr['lowest'], highest=fr['highest']), models=rows)
    price = price_table()
    _write_csv(price, 'score_price.csv')
    real_raw = pd.read_csv(results_dir() / 'part_m_realism.csv', keep_default_na=False)
    real = realism_marks(real_raw)
    _write_csv(real, 'score_realism.csv')
    rchk = realism_check(real_raw)
    _write_csv(rchk, 'score_realism_check.csv')
    rec = dict(experiment=EXPERIMENT, outcome=letter, outcome_by_reading=by_reading, which_c=which_c,
               a_panels=a_panels, a_panels_by_reading=a_panels_by, a_kiwi_only=a_kiwi_only, near_ties=near_ties,
               named=named, rung_1000_change=rung_change, a1_change=a1_change,
               no_allowance_fly={p: no_allowance_fly(flies, m, p) for p in PANELS},
               held=dict(operating_point=op, tol=HOLD_TOL, not_held=nh_list, n_not_held=len(nh_list),
                         rung_1000_or_a1_not_held=nh_named),
               beside=dict(e=e, f=f, g=g, h=h, i=i_),
               realism=dict(n_marked=int(real['flagged'].sum()), n_differ_from_saved=int(len(rchk))),
               flies={p: flies_range(flies, p, RECORD) for p in PANELS},
               lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], host=_host(), time=_now())
    _write_json(results_dir() / 'classes.json', rec)
    provenance('score', lock, rul)
    log(f"outcome ({letter['letter']}): {letter['text']}")
    return rec


# ---------------------------------------------------------------------------

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'identities', 'rulings', 'f', 'm', 'n', 'g', 'score'))
    a = ap.parse_args(argv)
    log = lambda s: print(s, flush=True)
    if a.part == 'lock':
        make_lock(log)
    elif a.part == 'identities':
        identities(log)
    elif a.part == 'rulings':
        make_rulings_record()
    elif a.part == 'f':
        part_f(log)
    elif a.part == 'm':
        part_m(log)
    elif a.part == 'n':
        part_n(log)
    elif a.part == 'g':
        part_g(log)
    elif a.part == 'score':
        part_score(log)


if __name__ == '__main__':
    main()

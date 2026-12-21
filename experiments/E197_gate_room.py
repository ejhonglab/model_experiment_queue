#!/usr/bin/env python3
"""E197, what megamat's gate can still tell at a bar of 0.063, and where room is left: the saved models with each
megamat stage, each set of stages and each odor's entry put at the flies' own values, at both pulses and through the
flies' sampling, with the room at the held-out somata and what their strength by odor follows (experiment_priorities.md
E197; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36; notes/E196_to_E199_entries_
planner.md; moved in by hal 2026-12-21 10:54 as second; claimed by atlas 2026-12-21 10:56; code by atlas's Opus code
subagent).

No simulation, no fit and no search: the recordings and the saved runs only, and no class of record changes. The bar is
megamat's 0.063 (Tom, 2026-12-20 10:40); no measure, bar, class or yardstick changes.

Definitions (the entry's; fixed in experiments/E197_lock.json before any value is read; OPEN_POINTS say where the code
chose a reading the entry does not give):
- the settings (SETTINGS, NAMES): the unrefitted family, the fitted model (E136's A1) and the fitted model with the
  depletion at 0.01 and the firing ceiling (E181's 'fitted-dep0.01-ceil3'), each at the half-second pulse and at the
  flies' pulses, from saved runs, read through E136's score path (E139's measure, strength by odor) under the names
  E181's score registers (`registered`);
- the wirings: T (P3, P4, M2, M3); a stage's value the mean over T of each wiring's error; megamat's stage error the
  mean over T of each wiring's root mean square of its four stages' errors (E136's, E143's);
- the halves: E136's split of each stage's flies (seed 0; the fit half and the held-out half); the model read against
  a half as E136 reads it (the half's flies set the curve and the noise), in all the stage's flies' one-fly units;
- "stage-perfect": a setting's strength-by-odor view at a stage replaced by the fit half's mean view, read against the
  held-out half; each of the 15 sets of megamat's four stages; with the halves exchanged beside;
- "entry-perfect": one odor's entry at one stage (both strength parts of that odor) put at the fit half's value;
- through the flies' sampling: E143's 1000 resamples (seed 0), drawn within each half (`within_half_draws`;
  OPEN_POINTS resamples); E143's own draws split by position beside; the share on which a fall exceeds the bar;
- a panel's room: the fitted model's error at a held-out panel less the error of one half of the panel's flies as the
  prediction for the other, in units of the panel's own spread (PANEL_SPREADS);
- the four features of the recorded ORN input (FEATURES): the summed input, the largest glomerulus's input, the
  effective number of glomeruli (E140's breadth: the participation ratio of the positive part) and the summed input
  weighted by each glomerulus's share of the hemibrain's claws; each fitted as a line over megamat's 16 odors other
  than aa against megamat's soma flies, read on validation2's and the mixtures' odors against each half of their
  flies, beside the fitted model's somata and N_RANDOM features with random weights by glomerulus.

Design (CLI `--part`):
- lock (no value read): experiments/E197_lock.json and results/E197_gate_room/lock.json, the same bytes; commit it;
- step0 (the identity; the stop rule): every setting's megamat runs on T read against each half through E136's score
  path (`read_megamat_all`, to outputs/E197_gate_room/), then (i) E181's score of record returns the quoted stage table
  for the three settings at both pulses within 0.0005 and the flies' row returns from this code's halves, and (ii) this
  code's reading returns E181's per-wiring values against both halves within 1e-9; else outcome (z), and nothing more
  runs (step0.json, step0_quoted.csv, step0_path.csv);
- a (part A): the 15 sets made perfect for each setting at each pulse, in both directions, on the split and through
  the resamples of record ('within'), with two readings beside, no class ('reference': only the reference half
  resampled, the perfect view the other half's measured mean, E143's rule; 'e143': E143's own draws split by position)
  (part_a.csv, part_a_stages.csv);
- b (part B): the 68 entries (part_b.csv, 'within' of record, 'reference' beside);
- read: the held-out panels' KC somata of the family, the fitted model and E195's Sb at the fitted model on the eight
  wirings at 0.5 s, read as E136's score_panels reads them (validation2's sets i and j by E151's own reading), and the
  flies' sides with their floors, to outputs/ (panel_*.parquet, panel_flies.json);
- c (part C): per panel the floor, half to half, the ORN recordings as the prediction (E155's yardstick), the three
  models against all the flies and each half, the rooms, and the identity beside against E136's panel values
  (part_c.csv, part_c_rooms.csv, part_c_identity.csv);
- d (part D): the four features and N_RANDOM random ones as lines over megamat's somata odors other than aa, read on
  validation2's three sets and the mixtures against each half, beside the fitted model (part_d*.csv);
- score: the classes and the letters (classes.json); writeup: the note's tables (writeup.json, writeup_part_*.csv).
A set or entry passes for the letters when it passes in both directions; one that passes in one only is a near-tie,
named, which turns no letter (OPEN_POINTS exchanged).

Amendment a1 (`--part amend-a1`; the planner's rulings on three open points, notes/E197_rulings_planner.md, ruled by
A1_PLANNER): every earlier entry of the lock kept byte for byte, one entry 'amendment_a1' appended (`_lock_sha` leaves
it out, so the lock's sha256 stays). Under it:
- the draws of record are 'reference' (`resamples`): the reference half alone redrawn, the perfect view the other
  half's measured mean; the lock's 'within' is given beside as "as locked";
- a letter is given only when no set it reads is a near-tie (`exchanged`, in both senses): (a) and (b) ask that no
  single stage, and no pair, pass in either direction (`no_pass`); (c) a single stage that passes in both;
- (d) reads the room like for like on both halves (`room`), a near-tie where they disagree;
- the score as locked is kept: classes_as_locked.json and writeup_as_locked.json (classes.json and writeup.json as
  scored at a52e889, the same bytes) before the first write, and the letters as locked recomputed beside;
- part A adds the median and SD of each fall over the resamples to part_a.csv (its earlier columns asserted unchanged)
  and part_a_lean.csv (where each draw centers: the setting's and the perfect view's megamat stage error).

Holds (CLAUDE.md, the entry): no simulation, no model run, no olfsysm change; nothing fitted (but the lines of part D,
fixed in the lock, on megamat only), searched or chosen; no class of record changes; only Pratyush's hemibrain;
Remy's processed data without the bouton fly 2022-10-21 fly02; only Yang's processed products; the mixtures read, not
fitted; validation2 has served once as a test set (E138), and nothing here is chosen from that regression's classes.

Concentrations: megamat at 10^-3. The APL16 rows involve paa, euc and -aPine at stand-in ORN concentrations
(H.APPROX_CONC_NOTE).

Usage (from the repository root, with -m; a few threads, under nice):
    ./venv/bin/python -u -m experiments.E197_gate_room --part lock        # then commit experiments/E197_lock.json
    ./venv/bin/python -u -m experiments.E197_gate_room --part amend-a1    # from a clean worktree; commit the lock
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 nice -n 10 ./venv/bin/python -u -m experiments.E197_gate_room \\
        --part step0|a|b|read|c|d|score|writeup|all
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import itertools
import json
import os
import socket
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E197_gate_room'
SCRIPT = 'experiments/E197_gate_room.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E197_lock.json'
CANONICAL_NAME = "what megamat's gate can still tell at its bar, and where room is left"
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36'
PLAN_NOTE = 'notes/E196_to_E199_entries_planner.md'
ENTRY = ("experiment_priorities.md item E197 (" + PLAN_NOTE + "; planned by " + PLANNER + "; moved in by hal "
         "2026-12-21 10:54 as second; claimed by atlas 2026-12-21 10:56)")
DIRS: Dict[str, Path] = {}      # 'results', 'local' in tests

# ---------------------------------------------------------------------------
# the settings, pulses, wirings, stages

SETTINGS: Tuple[str, ...] = ('family', 'fitted', 'fitted_dep_ceil')
SETTING_WORDS: Dict[str, str] = {
    'family': 'the unrefitted family',
    'fitted': 'the fitted model (KC-KC x3.24, APL->bouton x0.155)',
    'fitted_dep_ceil': 'the fitted model with the depletion at 0.01 and the firing ceiling (E181)',
}
HALF, FLIES = 'half', 'flies'
PULSES: Tuple[str, ...] = (HALF, FLIES)
PULSE_WORDS: Dict[str, str] = {HALF: 'the half-second pulse', FLIES: "the flies' pulses"}
# the names E136's score functions read each setting under (E181's score of record registers them)
NAMES: Dict[Tuple[str, str], str] = {
    ('family', HALF): 'family',
    ('fitted', HALF): 'A1',
    ('fitted_dep_ceil', HALF): 'E181:fitted-dep0.01-ceil3-p05@record',
    ('family', FLIES): 'E175:family@record',
    ('fitted', FLIES): 'E175:fitted@record',
    ('fitted_dep_ceil', FLIES): 'E181:fitted-dep0.01-ceil3@record',
}
E181_ARMS: Tuple[str, ...] = ('fitted-dep0.01-ceil3', 'fitted-dep0.01-ceil3-p05')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
ALL_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1') + T_WIRINGS
STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
STAGE_WORDS: Dict[str, str] = {'pn_dendrite': 'PN dendrites', 'pn_bouton': 'PN boutons', 'kc_claw': 'KC claws',
                               'kc_soma': 'KC somata'}
STRENGTH_PARTS: Tuple[str, ...] = ('strength/rate', 'strength/mean')
HALVES: Tuple[str, ...] = ('fit', 'held')
DIRECTIONS: Tuple[str, ...] = ('record', 'exchanged')   # record: the fit half predicts the held-out half

# ---------------------------------------------------------------------------
# the bar, the resamples, the panels

BAR = 0.063                     # megamat's bar (Tom, 2026-12-20 10:40)
QUARTER = BAR / 4.0             # part B lists the entries worth a quarter of the bar or more
N_BOOT, BOOT_SEED = 1000, 0     # E143's
PASS_SHARE = 0.5                # "passes the gate": a fall beyond the bar on more than half of the resamples
CI: Tuple[float, float] = (0.05, 0.95)
STEP0_QUOTED_TOL = 0.0005       # the stage table of record is quoted to three decimals
STEP0_PATH_TOL = 1e-9           # this code's reading against the saved scores
WITHOUT_ODOR = 'aa'
# the panels of part C (input, panel, condition), validation2's three sets of flies apart
PANEL_KEYS: Tuple[str, ...] = ('validation2/k', 'validation2/i', 'validation2/j', 'cmix', 'kmix', 'apl16/on',
                               'apl16/off')
PANEL_WORDS: Dict[str, str] = {
    'validation2/k': "validation2's baseline flies (set k, six)", 'validation2/i': "validation2's set i (eight)",
    'validation2/j': "validation2's set j (six)", 'cmix': 'the control mixtures', 'kmix': 'the kiwi mixtures',
    'apl16/on': 'the APL16 somata, APL on (control flies)', 'apl16/off': 'the APL16 somata, APL off (APL output '
    'blocked (TNT))'}
# each panel's own spread (the entry's: the family's eight wirings at 0.5 s, E136's and E139's classes); the kiwi
# mixtures' spread is E136's beside; sets i and j have no spread of record and are given in validation2's
PANEL_SPREADS: Dict[str, float] = {'validation2/k': 0.038, 'validation2/i': 0.038, 'validation2/j': 0.038,
                                   'cmix': 0.027, 'kmix': 0.117, 'apl16/on': 0.051, 'apl16/off': 0.090}
ROOM_TIMES = 5.0                # outcome (d): validation2's room more than five of its spreads
# part C's models at the half-second pulse (the held-out panels' readings of record): the family, the fitted model and
# the fitted model under the KCs' spikes with the boutons' input (E195's Sb)
PANEL_MODELS: Tuple[str, ...] = ('family', 'fitted', 'fitted_Sb')

# ---------------------------------------------------------------------------
# part D: the input's features

FEATURES: Tuple[str, ...] = ('summed', 'largest', 'effective_number', 'claw_weighted')
FEATURE_WORDS: Dict[str, str] = {
    'summed': 'the summed input',
    'largest': "the largest glomerulus's input",
    'effective_number': 'the effective number of glomeruli (E140)',
    'claw_weighted': "the summed input weighted by each glomerulus's share of the hemibrain's claws",
}
D_PANELS: Tuple[str, ...] = ('validation2/k', 'validation2/i', 'validation2/j', 'cmix', 'kmix')
N_RANDOM, RANDOM_SEED = 1000, 197
RANDOM_Q = 0.05                 # "lower than 95 % of the random features'"

# ---------------------------------------------------------------------------
# the classes and the outcomes (the entry's words)

CLASSES: Dict[str, str] = {
    'passes': ("passes the gate: a stage-perfect or entry-perfect setting falls by more than 0.063 against the "
               "held-out half, on more than half of the resamples"),
    'nearer': ("a feature is nearer: its error at a held-out panel is lower than the fitted model's by more than the "
               "panel's spread on both halves of the panel's flies, and lower than 95 % of the random features' (a "
               "lead, rule 4)"),
    'near_tie': 'a near-tie: the halves disagree; named, and it turns no letter',
}
OUTCOMES: Dict[str, str] = {
    'z': 'the identity fails (1 in 20); it stops',
    'a': 'at the half-second pulse no single stage made perfect passes the gate at the fitted model (9 in 10)',
    'b': 'no set of two stages passes on more than half of the resamples there (1 in 2)',
    'c': "at the flies' pulses a single stage made perfect passes (2 in 3)",
    'd': "validation2's room is more than five of its spreads (4 in 5)",
    'e': 'a feature is nearer at validation2 (1 in 5)',
}
STOP_RULE = 'step 0: if the saved scores do not return the stage table of record, outcome (z), and it stops'

# the stage table of record (megamat, strength by odor, one-fly units, T against the held-out half, the mean over T):
# per row the four stages and megamat's stage error ('stage'), with its source
QUOTED: Dict[str, Dict[str, float]] = {
    'flies': dict(pn_dendrite=0.798, pn_bouton=0.817, kc_claw=0.830, kc_soma=0.970, stage=0.856),
    'family@half': dict(pn_dendrite=1.012, pn_bouton=1.194, kc_claw=0.972, kc_soma=1.003, stage=1.049),
    'fitted@half': dict(pn_dendrite=0.858, pn_bouton=1.005, kc_claw=0.905, kc_soma=0.961, stage=0.934),
    'fitted_dep_ceil@half': dict(pn_dendrite=0.858, pn_bouton=1.001, kc_claw=0.909, kc_soma=0.920, stage=0.924),
    'family@flies': dict(pn_dendrite=1.210, pn_bouton=1.378, kc_claw=1.136, kc_soma=1.015, stage=1.193),
    'fitted@flies': dict(pn_dendrite=0.941, pn_bouton=1.140, kc_claw=0.962, kc_soma=0.980, stage=1.009),
    'fitted_dep_ceil@flies': dict(pn_dendrite=0.941, pn_bouton=1.111, kc_claw=0.966, kc_soma=0.935, stage=0.991),
}
QUOTED_SOURCES: Dict[str, str] = {
    'flies': "E136's write-up tables (the fit half's mean view as the prediction for the held-out half), as E143's, "
             "E181's and E182's notes quote them",
    'family@half': "E136's and E139's classes at 0.5 s (E143's, E181's and E182's stage tables)",
    'fitted@half': "E136's A1 at 0.5 s (the entry's table; E143's, E181's and E182's stage tables)",
    'fitted_dep_ceil@half': "E181's note, the stage table at 0.5 s (step 3)",
    'family@flies': "E175's family at the flies' pulses (E181's and E182's stage tables)",
    'fitted@flies': "E175's fitted model at the flies' pulses (the entry; E181's and E182's stage tables)",
    'fitted_dep_ceil@flies': "E181's note, the stage table (fitted, depletion 0.01 with the ceiling)",
}
# the saved scores step 0 reads (E181's score of record holds the six names, each half, each wiring)
SCORE_OF_RECORD = ('E181_bound_and_depletion_terms', 'score_megamat.csv')

OPEN_POINTS: Tuple[Dict[str, str], ...] = (
    dict(id='settings',
         point="which saved reads are the three settings at each pulse",
         chosen=("E136's score names as E181's score of record registers them: at 0.5 s E136's 'family' and 'A1' and "
                 "E181's 'fitted-dep0.01-ceil3-p05' (step 3); at the flies' pulses E175's 'family' and 'fitted' and "
                 "E181's 'fitted-dep0.01-ceil3'; read on T through E136's score path under E139's measure"),
         why=("the third setting is the one the report item calls 'the one setting that holds under both pulses' "
              "(E181's (h)); E181's score_megamat.csv holds all six names, each half and wiring")),
    dict(id='identity',
         point="what 'the saved scores return the stage table of record' reads, and its tolerance",
         chosen=("(i) E181's score_megamat.csv (views 'measure', half 'held', the T wirings) returns every value of "
                 "QUOTED for the six rows within 0.0005 (they are quoted to three decimals), each stage's value the "
                 "mean over T and megamat's the mean over T of each wiring's RMS of its stages; the flies' row from "
                 "this code's halves within 0.0005; (ii) this code's reading (E136's Flies, read_run and "
                 "reference_views) returns E181's saved per-wiring stage errors against both halves within 1e-9. "
                 "Either failing is outcome (z), and nothing more runs"),
         why="the entry's step 0 and stop rule; (ii) is what every later part is built on"),
    dict(id='measure',
         point="the measure at each stage",
         chosen=("strength by odor (parts 'rate' and 'mean'), the RMS of the two parts' errors, in all the stage's "
                 "flies' one-fly units; the PN dendrites on strength alone (E139's measure in force, E136's error "
                 "column 'error')"),
         why="the measure adopted by Tom and Yang (2026-11-24); E143's and E182's"),
    dict(id='perfect_view',
         point="'stage-perfect': what replaces the setting's view and how megamat's stage error is then read",
         chosen=("both strength parts of the stage replaced by the fit half's mean parts; that stage's error is then "
                 "the fit half's mean against the held-out half's, the same on every wiring; the other stages keep "
                 "each wiring's own error; megamat's stage error is the mean over T of each wiring's RMS of its four "
                 "stages; the fall is the setting's megamat value less the stage-perfect one (positive: lower)"),
         why="the entry's definition, read with E136's and E143's megamat stage error"),
    dict(id='exchanged',
         point="'with the halves exchanged'",
         chosen=("the setting read against the fit half (E136's 'fit' reading: the fit half's flies set the curve and "
                 "the noise), the held-out half's mean as the perfect view; beside the record direction; a set or "
                 "entry whose pass differs between the two directions is a near-tie (named, turns no letter)"),
         why="the entry's 'a near-tie: the halves disagree'"),
    dict(id='resamples',
         point="'E143's 1000 resamples' against a held-out half: E143's draws are of all a stage's flies",
         chosen=("E143's count and seed (1000, 0), drawn within each half of E136's split: per stage in STAGES' "
                 "order the fit half's flies with replacement, then the held-out half's, one generator "
                 "(np.random.default_rng(0)); the resampled held-out half's mean is the reference and the resampled "
                 "fit half's mean the perfect view (roles swapped for the exchanged direction, the same draws); the "
                 "model's reading and the one-fly units unchanged (E143's rule). Beside, no class: E143's own draws "
                 "(E143's `resamples` on E143's lock) split by E136's positions, where a fly may fall in both halves"),
         why=("E143's draws mix the halves, and the entry reads every fall 'against the held-out half'; drawing "
              "within each half keeps the held-out flies out of the prediction")),
    dict(id='share',
         point="'the share on which a fall exceeds 0.063' and 'on more than half of the resamples'",
         chosen=("over the 1000 resamples (the unresampled split apart): the share with a fall strictly above 0.063; "
                 "'passes' when that share is strictly above 0.5; the split of record's fall is given beside"),
         why="the entry's words"),
    dict(id='entries',
         point="'one odor's entry at one stage' and the list of part B",
         chosen=("both strength parts (rate and mean) of the odor at the stage put at the fit half's mean values, the "
                 "other odors unchanged (nothing renormalized, as E138's 'without'); every (stage, odor) of the "
                 "strength view (68 where each stage reads megamat's 17 odors); listed when its fall on the split of "
                 "record is 0.01575 (a quarter of 0.063) or more; each entry also read through the resamples and "
                 "classed by 'passes'"),
         why="the entry's part B"),
    dict(id='c_setting',
         point="outcome (c) does not name the setting",
         chosen=("(c) reads the fitted model at the flies' pulses (E175's fitted), as (a) names the fitted model; "
                 "the family and the third setting are given beside, at both pulses"),
         why="(a) and (c) are the same question at the two pulses; (a) names the fitted model"),
    dict(id='panel_pulse',
         point="the pulse of part C",
         chosen=("the half-second pulse, at which the held-out panels' values of record and E195's were read; the "
                 "family's and the fitted model's values against all the flies at the flies' pulses beside, from "
                 "E181's score_panels.csv"),
         why="E195 read only at 0.5 s; the entry quotes the panels' values at 0.5 s"),
    dict(id='panel_halves',
         point="'one half as the prediction for the other' at a held-out panel",
         chosen=("each panel's flies split by E136's rule (kcq.population_fit.split_halves(n, 1, seed 0): the first "
                 "floor(n / 2) flies the first half, the rest the second), the first half's mean as the prediction "
                 "for the second, in all the panel's flies' one-fly units (strength by odor); the other direction "
                 "beside. Validation2's sets in E151's order (set k E136's reference of six on its 15 odors; sets i "
                 "and j on their own odors); the mixtures and the APL16 panel as E136's score_panels reads them"),
         why="the split of record's rule at megamat, applied to each panel"),
    dict(id='room',
         point="'the fitted model's error' in a panel's room",
         chosen=("the mean over the fitted model's eight wirings of each wiring's strength error against all the "
                 "panel's flies at 0.5 s (E136's score_panels reading; E151's own reading for sets i and j); room = "
                 "(that error - the first half as the prediction for the second) / the panel's spread. Beside, like "
                 "for like: the fitted model against the second half less the first half against it (the model's "
                 "reading unchanged), and the exchanged direction"),
         why="the entry's definition, with the panel values of record"),
    dict(id='spreads',
         point="the spreads of the kiwi mixtures and of validation2's sets i and j, which the entry does not give",
         chosen=("the kiwi mixtures 0.117 (E136's beside, as E195's table gives it); sets i and j in validation2's "
                 "0.038 (no spread of record; no outcome reads them)"),
         why="no new spread is made"),
    dict(id='floor_orn',
         point="the floor and the ORN recordings as the prediction at each panel",
         chosen=("the floor: kcq.population_fit.floor of the panel's reference on strength by odor (1000 draws, seed "
                 "0), the mean; the ORN recordings as the prediction: E155's yardstick (E156's no-step reading of "
                 "record) on the step's odors, 'orn->validation2/k', '/i', '/j', 'orn->cmix', 'orn->kmix'; not read "
                 "for the APL16 panel (no ORN recordings of it; E155 and E156 read none)"),
         why="the yardsticks of record, unchanged"),
    dict(id='features',
         point="the four features of the recorded ORN input",
         chosen=("on E138's panel_input (the model's ORN input on its 36 glomeruli, the lab's ORN recordings, spike "
                 "deltas), per odor: the summed input (E140's input_sum, signed); the largest glomerulus's input "
                 "(E140's input_max); the effective number of glomeruli (E140's input_breadth: (sum of the positive "
                 "part)^2 / sum of its squares); the summed input weighted by each glomerulus's share of the "
                 "hemibrain's claws (the claws' glomeruli of the 'real' wiring in the family's saved megamat run, "
                 "glomeruli without claws weighted 0)"),
         why="the entry fixes them 'here'; E140's definitions"),
    dict(id='line',
         point="'each feature as a line fitted over megamat's 16 odors other than aa against megamat's soma flies'",
         chosen=("per strength part, least squares y = a + b f over megamat's somata odors other than aa, y the soma "
                 "flies' mean part (all four flies, E136's reading of all the flies); applied to a panel's reading "
                 "odors and divided by its mean over them (NaN if not positive), no clipping; read against each half "
                 "of the panel's flies in all its flies' units"),
         why="a strength view is a multiple of the panel's mean"),
    dict(id='random_weights',
         point="'1,000 features with random weights by glomerulus'",
         chosen=("sum over glomeruli of w_g x_g, w_g independent exponential(1) over the input's glomeruli "
                 "(np.random.default_rng(197)), each fitted and read as the four"),
         why="positive weights, as the four features weight the input; a line absorbs the scale"),
    dict(id='nearer',
         point="'lower than 95 % of the random features'' and the fitted model's error against a half",
         chosen=("on each half: the feature's error below the fitted model's by more than the panel's spread, and "
                 "below the 5th percentile of the random features' errors on that half; 'nearer' on both halves. The "
                 "fitted model's error against a half: the mean over its eight wirings of each wiring's error against "
                 "the half's mean (its reading unchanged). (e) reads validation2's baseline flies (set k); sets i and "
                 "j and the mixtures beside"),
         why="the entry's class; validation2's baseline flies are its panel of record"),
    dict(id='outcomes',
         point="how the letters are read",
         chosen=("each by itself; (a) over the four single stages and (b) over the six pairs of stages, at the "
                 "fitted model at 0.5 s, by 'passes'; (c) the fitted model's four single stages at the flies' pulses; "
                 "(d) the room of validation2's baseline flies; (e) as 'nearer'. (z) stops everything"),
         why="the entry's outcomes"),
)

# ---------------------------------------------------------------------------
# amendment a1: the planner's rulings on three open points (`exchanged`, `resamples`, `room`)

AMENDMENT_PREFIX = 'amendment_'      # E190's
A1_ID = 'a1'
A1_NOTE = 'notes/E197_rulings_planner.md'
A1_NOTE_SHA256 = 'c2d34a96a0c03e3fa6cad510df4ae12e8f3663b41f0a35540972d7e81882bf47'
A1_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-21 11:27'
A1_PROVENANCE = f'(ruled by {A1_PLANNER})'
# the three "Ruling." paragraphs of the saved text's section 2, verbatim
A1_RULINGS: Dict[str, str] = {
    'exchanged': ("**Ruling.** A set or entry whose pass differs between the two directions is a near-tie. A letter is "
                  "given only when no set it reads is a near-tie. So (c) needs a single stage that passes on both "
                  "halves, and (a) and (b) need that no single stage, and no pair, pass on either."),
    'resamples': ("**Ruling.** A resample redraws the flies that the settings are read against, and nothing else: the "
                  "reference half alone, with replacement, E143's count and seed. The perfect view stays the measured "
                  "mean of the other half. This is the reading of record, by amendment a1. The lock's draw of both "
                  "halves stays in every table beside it, named \"as locked\". E143's draws split by position are "
                  "kept as a description only."),
    'room': ("**Ruling.** A panel's room is read like for like and on both halves: the fitted model's error against "
             "one half of the panel's flies, less the other half's error as the prediction for it, over the panel's "
             "spread. (d) asks more than five on both halves; a disagreement is a near-tie. The locked room stays "
             "beside."),
}
A1_DRAWS = 'reference'                 # the draws of record under a1
LETTERS_AS_LOCKED: Tuple[str, ...] = ('a', 'b')
# classes.json as scored at a52e889 under the lock's readings (kept as classes_as_locked.json)
CLASSES_AS_LOCKED_SHA256 = 'e17fc83dac251adde7d6ff70cb8888f15d8e7f30d9d5a9e5c62b70308abf62d9'
# part_a.csv as written at a52e889: its columns are asserted unchanged before it is first replaced
PART_A_AS_LOCKED_SHA256 = '8cc10e919a83225dbf8b73ad520e6bf4cbbdb5f3e32b0c644a8581b8a4944b25'
PART_A_COLUMNS_AS_LOCKED: Tuple[str, ...] = ('draws', 'setting', 'pulse', 'direction', 'set', 'size', 'megamat',
                                             'megamat_perfect', 'fall', 'share', 'lo', 'hi', 'passes',
                                             'beyond_on_split')
AS_LOCKED_FILES: Dict[str, str] = {'classes.json': 'classes_as_locked.json', 'writeup.json': 'writeup_as_locked.json'}
A1_READING_OF_LETTERS = (
    "as ruled (amendment a1): the draws of record redraw the reference half alone, the perfect view the other half's "
    "measured mean; a set or entry passes when it passes in both directions, and one that passes in one only is a "
    "near-tie; a letter is given only when no set it reads is a near-tie: (a) and (b) when no single stage, and no "
    "pair, passes in either direction, (c) when a single stage passes in both; (d) when validation2's room, like for "
    "like, is more than five of its spreads against both halves, a near-tie when the halves disagree; (e) as locked")


# ---------------------------------------------------------------------------
# folders and helpers

def out_dir() -> Path:
    """<shared>/results/E197_gate_room/ (or the test folder)."""
    d = DIRS.get('results') or H.results_dir(EXPERIMENT)
    Path(d).mkdir(parents=True, exist_ok=True)
    return Path(d)


def local_dir(part: str = '') -> Path:
    """outputs/E197_gate_room/[part] (or the test folder)."""
    d = Path(DIRS.get('local') or H.outputs_dir(EXPERIMENT)) / part
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return x.item()
    if isinstance(x, float) and not np.isfinite(x):
        return None
    if isinstance(x, Path):
        return str(x)
    return x


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1) + '\n')
    os.replace(tmp, path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = out_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _lock_sha(rec: Mapping) -> str:
    """The lock's content sha256: every entry but 'sha256', 'time', 'host' and the amendments, so that an amendment
    appended later leaves it unchanged."""
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')
            and not str(k).startswith(AMENDMENT_PREFIX)}
    return hashlib.sha256(json.dumps(_jsonable(body), sort_keys=True).encode()).hexdigest()


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def provenance(part: str, lock: Mapping, **extra) -> None:
    """provenance_<part>.json: the script, `H.code_commits()`, host, time, the lock's sha256 and `extra`."""
    _write_json(out_dir() / f'provenance_{part}.json',
                dict(part=part, script=SCRIPT, **H.code_commits(), host=_host(), time=_now(),
                     lock_sha256=lock.get('sha256'), amendments=[a.get('id') for a in amendments_of(lock)], **extra))


def shared_file(experiment: str, *parts: str) -> Path:
    return H.shared_dir() / 'results' / experiment / Path(*parts)


# the files of record this experiment reads (the lock records their sha256; the runs are read through their
# experiments' loaders)
def input_files() -> Dict[str, Path]:
    return {
        'E181/score_megamat.csv': shared_file(*SCORE_OF_RECORD),
        'E181/score_panels.csv': shared_file('E181_bound_and_depletion_terms', 'score_panels.csv'),
        'E181/classes.json': shared_file('E181_bound_and_depletion_terms', 'classes.json'),
        'E136/score_panels.csv': shared_file('E136_stage_population_fit', 'measure_strength', 'score_panels.csv'),
        'E192/writeup_panels_summary.csv': shared_file('E192_fitted_gains_panels', 'writeup_panels_summary.csv'),
        'E195/score.json': shared_file('E195_apl_drive_stages', 'score.json'),
        'E195/writeup_holds.csv': shared_file('E195_apl_drive_stages', 'writeup_holds.csv'),
        'E134_lock.json': H.HERE / 'experiments' / 'E134_lock.json',
        'E143_lock.json': H.HERE / 'experiments' / 'E143_lock.json',
        'E151_lock.json': H.HERE / 'experiments' / 'E151_lock.json',
        'E181_lock.json': H.HERE / 'experiments' / 'E181_lock.json',
        'E195_lock.json': H.HERE / 'experiments' / 'E195_lock.json',
    }


def _file_record(files: Mapping[str, Path]) -> Dict[str, dict]:
    out = {}
    for k, p in files.items():
        p = Path(p)
        rel = str(p.relative_to(H.HERE)) if str(p).startswith(str(H.HERE)) else str(p)
        out[k] = dict(path=rel, sha256=_sha256_file(p) if p.exists() else None)
    return out


# ---------------------------------------------------------------------------
# pure functions (planted values in the tests)

def stage_sets(stages: Sequence[str] = STAGES) -> List[Tuple[str, ...]]:
    """The 15 non-empty sets of megamat's four stages, by size then in the stages' order."""
    return [c for k in range(1, len(stages) + 1) for c in itertools.combinations(tuple(stages), k)]


def set_label(s: Sequence[str]) -> str:
    """A set of stages as one ASCII label ('pn_bouton+kc_claw')."""
    return '+'.join(s)


def set_words(s: Sequence[str]) -> str:
    """A set of stages in words ('PN boutons and KC claws')."""
    w = [STAGE_WORDS[x] for x in s]
    return w[0] if len(w) == 1 else ', '.join(w[:-1]) + ' and ' + w[-1]


def within_half_draws(sizes: Mapping[str, Tuple[int, int]], n_boot: int = N_BOOT, seed: int = BOOT_SEED
                      ) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """Per stage (in `sizes`' order) the resamples of its two halves: (n_boot x n_fit, n_boot x n_held) indices into
    each half, the fit half's drawn before the held-out half's, one generator."""
    rng = np.random.default_rng(seed)
    out = {}
    for st, (nf, nh) in sizes.items():
        f = rng.integers(0, int(nf), size=(n_boot, int(nf)))
        h = rng.integers(0, int(nh), size=(n_boot, int(nh)))
        out[st] = (f, h)
    return out


def weights_of(draws: np.ndarray, positions: Sequence[int], n: int) -> np.ndarray:
    """References x flies weights (each row sums to 1) of resampled draws: `draws` (n_boot x k) index `positions`
    (the half's flies among all n); the unresampled half is appended as the last row."""
    positions = np.asarray(positions, dtype=int)
    draws = np.asarray(draws, dtype=int)
    W = np.zeros((len(draws) + 1, n))
    for i, d in enumerate(draws):
        np.add.at(W[i], positions[d], 1.0)
    W[:-1] /= draws.shape[1]
    W[-1, positions] = 1.0 / len(positions)
    return W


def weights_of_e143(draws: np.ndarray, positions: Sequence[int], n: int) -> np.ndarray:
    """E143's own draws (n_boot x n fly indices among all n) split by position: a half's resample is the drawn flies at
    the half's `positions` (a fly may fall in both halves); the unresampled half last."""
    positions = np.asarray(positions, dtype=int)
    sub = np.asarray(draws, dtype=int)[:, positions]
    W = np.zeros((len(sub) + 1, n))
    for i, d in enumerate(sub):
        np.add.at(W[i], d, 1.0)
    W[:-1] /= len(positions)
    W[-1, positions] = 1.0 / len(positions)
    return W


def weighted_means(X: np.ndarray, W: np.ndarray) -> np.ndarray:
    """References x entries: the NaN-aware weighted mean of the flies' parts (`X` flies x entries) under each row of
    `W` (references x flies); NaN where no weighted fly defines the entry."""
    fin = np.isfinite(X)
    X0 = np.where(fin, X, 0.0)
    with np.errstate(invalid='ignore', divide='ignore'):
        den = W @ fin.astype(float)
        return np.where(den > 0, (W @ X0) / np.where(den > 0, den, 1.0), np.nan)


def part_errors(model: np.ndarray, means: np.ndarray, unit: float) -> np.ndarray:
    """Each model row's error on a part against each reference mean: the RMS over the entries both define, over
    `unit` (kcq.population_fit's score_rows). `model` rows x entries (or references x rows x entries), `means`
    references x entries; returns references x rows."""
    M = np.asarray(model, dtype=float)
    m = np.asarray(means, dtype=float)
    if M.ndim == 2:
        M = M[None, :, :]
    D = M - m[:, None, :]
    ok = np.isfinite(D)
    with np.errstate(invalid='ignore', divide='ignore'):
        msd = np.where(ok, D ** 2, 0.0).sum(axis=2) / np.maximum(ok.sum(axis=2), 1)
    return np.where(ok.any(axis=2), np.sqrt(msd), np.nan) / float(unit)


def strength_errors(model: Mapping[str, np.ndarray], means: Mapping[str, np.ndarray], units: Mapping[str, float]
                    ) -> np.ndarray:
    """References x rows: strength by odor's error, the RMS of its parts' errors (STRENGTH_PARTS present)."""
    qs = [q for q in STRENGTH_PARTS if q in model]
    pe = [part_errors(model[q], means[q], units[q]) for q in qs]
    return np.sqrt(np.mean(np.square(pe), axis=0))


def megamat_of(stage_errors: Mapping[str, np.ndarray]) -> np.ndarray:
    """Per reference, the mean over the wirings of each wiring's RMS of its stages' errors (each references x
    wirings; a stage given as references alone is the same on every wiring)."""
    arrs = []
    for st in STAGES:
        e = np.asarray(stage_errors[st], dtype=float)
        arrs.append(e if e.ndim == 2 else e[:, None])
    K = max(a.shape[0] for a in arrs)
    Wn = max(a.shape[1] for a in arrs)
    arrs = [np.broadcast_to(a, (K, Wn)) for a in arrs]
    return np.sqrt(np.mean(np.square(arrs), axis=0)).mean(axis=1)


def perfect_falls(stage_errors: Mapping[str, np.ndarray], perfect: Mapping[str, np.ndarray],
                  sets: Sequence[Tuple[str, ...]]) -> pd.DataFrame:
    """References x sets: megamat's stage error of the setting less its error with the stages of each set made
    perfect (each stage's error then `perfect[stage]`, one per reference, the same on every wiring)."""
    base = megamat_of(stage_errors)
    out = {}
    for s in sets:
        e = {st: (np.asarray(perfect[st], dtype=float) if st in s else stage_errors[st]) for st in STAGES}
        out[set_label(s)] = base - megamat_of(e)
    return pd.DataFrame(out)


def entry_stage_errors(model: Mapping[str, np.ndarray], means: Mapping[str, np.ndarray],
                       perfect: Mapping[str, np.ndarray], units: Mapping[str, float]) -> np.ndarray:
    """References x wirings x entries: one stage's strength error with each entry (both strength parts of that odor)
    put at the perfect view's value. `model[q]` wirings x entries, `means[q]` and `perfect[q]` references x entries;
    the other entries unchanged, nothing renormalized."""
    out = []
    for q in [q for q in STRENGTH_PARTS if q in model]:
        M = np.asarray(model[q], dtype=float)[None, :, :]
        m = np.asarray(means[q], dtype=float)[:, None, :]
        p = np.asarray(perfect[q], dtype=float)[:, None, :]
        d = M - m                                        # K x W x O
        dp = np.broadcast_to(p - m, d.shape)             # K x W x O (the same on every wiring)
        okd, okp = np.isfinite(d), np.isfinite(dp)
        sse = np.where(okd, d ** 2, 0.0).sum(axis=2, keepdims=True)
        n = okd.sum(axis=2, keepdims=True)
        sse_e = sse - np.where(okd, d ** 2, 0.0) + np.where(okp, dp ** 2, 0.0)
        n_e = n - okd + okp
        with np.errstate(invalid='ignore', divide='ignore'):
            pe = np.where(n_e > 0, np.sqrt(sse_e / np.maximum(n_e, 1)), np.nan) / float(units[q])
        out.append(pe)
    return np.sqrt(np.mean(np.square(out), axis=0))


def entry_falls(stage_errors: Mapping[str, np.ndarray], stage: str, entry_errors: np.ndarray) -> np.ndarray:
    """References x entries: megamat's stage error of the setting less its error with one entry of `stage` made
    perfect (`entry_errors`: references x wirings x entries from `entry_stage_errors`)."""
    base = megamat_of(stage_errors)
    others = sum(np.square(np.asarray(stage_errors[st], dtype=float)) for st in STAGES if st != stage)
    tot = others[:, :, None] + np.square(entry_errors)
    return base[:, None] - np.sqrt(tot / len(STAGES)).mean(axis=1)


def share_beyond(falls: np.ndarray, bar: float = BAR) -> float:
    """The share of resamples on which a fall exceeds the bar (the unresampled reference, the last, left out)."""
    f = np.asarray(falls, dtype=float)[:-1]
    f = f[np.isfinite(f)]
    return float(np.mean(f > bar)) if len(f) else np.nan


def interval(x: np.ndarray, ci: Tuple[float, float] = CI) -> Tuple[float, float]:
    """The 5 % to 95 % interval over the resamples (the last, unresampled, left out)."""
    f = np.asarray(x, dtype=float)[:-1]
    f = f[np.isfinite(f)]
    if not len(f):
        return np.nan, np.nan
    return float(np.quantile(f, ci[0])), float(np.quantile(f, ci[1]))


def median_sd(x: np.ndarray) -> Tuple[float, float]:
    """The median and the SD (ddof 1) over the resamples (the last, unresampled, left out)."""
    f = np.asarray(x, dtype=float)[:-1]
    f = f[np.isfinite(f)]
    if not len(f):
        return np.nan, np.nan
    return float(np.median(f)), (float(np.std(f, ddof=1)) if len(f) > 1 else np.nan)


def lean_row(model: np.ndarray, perfect: np.ndarray) -> dict:
    """Where a draw centers (part_a_lean.csv): a setting's megamat stage error (`model`, per reference) and the perfect
    view's at all four stages (`perfect`), on the split (the last reference) and their medians over the resamples; the
    fall of all four (`model` less `perfect`) on the split, its median, SD and share beyond the bar, and the number of
    distinct falls among the resamples (to 1e-9)."""
    m, p = np.asarray(model, dtype=float), np.asarray(perfect, dtype=float)
    f = m - p
    fm, fs = median_sd(f)
    ff = f[:-1][np.isfinite(f[:-1])]
    return dict(megamat=float(m[-1]), megamat_median=median_sd(m)[0], perfect=float(p[-1]),
                perfect_median=median_sd(p)[0], fall=float(f[-1]), fall_median=fm, fall_sd=fs,
                share=share_beyond(f), n_distinct=int(len(np.unique(np.round(ff, 9)))))


def same_columns_as_locked(new: pd.DataFrame, old_text: str,
                           columns: Sequence[str] = PART_A_COLUMNS_AS_LOCKED) -> bool:
    """Whether `new`'s `columns`, written as part_a.csv is, are the old file's (`old_text`) cell for cell, as text: the
    whole file where it has those columns alone (the file of a52e889), else those columns of it."""
    import io
    mine = new[list(columns)].to_csv(index=False)
    old = pd.read_csv(io.StringIO(old_text), dtype=str, keep_default_na=False)
    if list(old.columns) == list(columns):
        return mine == old_text
    if not set(columns) <= set(old.columns):
        return False
    return pd.read_csv(io.StringIO(mine), dtype=str, keep_default_na=False).equals(
        old[list(columns)].reset_index(drop=True))


def passes(share: float, threshold: float = PASS_SHARE) -> bool:
    """"Passes the gate": beyond the bar on more than half of the resamples."""
    return bool(np.isfinite(share) and share > threshold)


def room(model_error: float, half_error: float, spread: float) -> float:
    """A panel's room: the model's error less the half-to-half error, in units of the panel's spread."""
    return float((model_error - half_error) / spread)


def effective_number(x: pd.Series) -> float:
    """E140's breadth: the participation ratio of the positive part, (sum)^2 / sum of squares."""
    pos = x.astype(float).clip(lower=0)
    s2 = float((pos ** 2).sum())
    return float(pos.sum() ** 2 / s2) if s2 > 0 else np.nan


def input_features(inp: pd.DataFrame, claw_share: pd.Series) -> pd.DataFrame:
    """Per odor of an input (glomeruli x odors, spike deltas) the four features (FEATURES): the summed input (signed),
    the largest glomerulus's input, the effective number of glomeruli (E140's breadth) and the summed input weighted by
    each glomerulus's share of the hemibrain's claws (a glomerulus without claws weighted 0). Index the odors."""
    w = claw_share.reindex([str(g) for g in inp.index]).fillna(0.0).to_numpy(dtype=float)
    rows = {}
    for o in inp.columns:
        x = inp[o].astype(float)
        xv = x.to_numpy(dtype=float)
        ok = np.isfinite(xv)
        rows[o] = dict(summed=float(np.sum(xv[ok])), largest=float(np.max(xv[ok])) if ok.any() else np.nan,
                       effective_number=effective_number(x[ok]), claw_weighted=float(np.sum(w[ok] * xv[ok])))
    return pd.DataFrame.from_dict(rows, orient='index')[list(FEATURES)]


def random_features(inp: pd.DataFrame, n: int = N_RANDOM, seed: int = RANDOM_SEED) -> pd.DataFrame:
    """Odors x n features: sum over glomeruli of w_g x_g, w_g independent exponential(1) (OPEN_POINTS random_weights);
    missing input entries count 0."""
    rng = np.random.default_rng(seed)
    Wt = rng.exponential(1.0, size=(n, inp.shape[0]))
    X = np.nan_to_num(inp.to_numpy(dtype=float), nan=0.0)
    return pd.DataFrame((Wt @ X).T, index=list(inp.columns), columns=[f'random{i:04d}' for i in range(n)])


def line_view(feature_fit: pd.Series, target: Mapping[str, pd.Series], feature_read: pd.Series,
              read_odors: Sequence[str]) -> Dict[str, pd.Series]:
    """A feature's strength view on a panel's odors: per strength part the least-squares line y = a + b f fitted over
    the odors of `feature_fit` (against `target[part]`, the flies' mean part on those odors), applied to
    `feature_read` on `read_odors` and divided by its mean over them (NaN if that mean is not positive)."""
    out = {}
    for q, y in target.items():
        x = feature_fit.astype(float)
        yy = y.reindex(x.index).astype(float)
        ok = np.isfinite(x.to_numpy()) & np.isfinite(yy.to_numpy())
        if ok.sum() < 2 or np.ptp(x.to_numpy()[ok]) == 0:
            out[q] = pd.Series(np.nan, index=list(read_odors))
            continue
        b, a = np.polyfit(x.to_numpy()[ok], yy.to_numpy()[ok], 1)
        pred = a + b * feature_read.reindex(list(read_odors)).astype(float)
        m = float(np.nanmean(pred.to_numpy())) if np.isfinite(pred.to_numpy()).any() else np.nan
        out[q] = pred / m if np.isfinite(m) and m > 0 else pd.Series(np.nan, index=list(read_odors))
    return out


def line_views_many(Ff: pd.DataFrame, Fr: pd.DataFrame, target: Mapping[str, pd.Series], fit_odors: Sequence[str],
                    read_odors: Sequence[str]) -> Dict[str, np.ndarray]:
    """`line_view` for many features at once: `Ff` the fit odors x features, `Fr` the read odors x the same features
    (a panel's own input; an odor it lacks is NaN); per strength part, features x read odors (NaN rows where a line is
    undefined or its mean over the read odors is not positive)."""
    Xf = Ff.reindex(list(fit_odors)).to_numpy(dtype=float)         # fit odors x features
    Xr = Fr.reindex(list(read_odors)).to_numpy(dtype=float)        # read odors x features
    out = {}
    for q, y in target.items():
        yy = y.reindex(list(fit_odors)).to_numpy(dtype=float)
        ok = np.isfinite(yy)
        x = Xf[ok]
        yv = yy[ok]
        xm, ym = x.mean(axis=0), yv.mean()
        sxx = ((x - xm) ** 2).sum(axis=0)
        with np.errstate(invalid='ignore', divide='ignore'):
            b = np.where(sxx > 0, ((x - xm) * (yv - ym)[:, None]).sum(axis=0) / np.where(sxx > 0, sxx, 1.0), np.nan)
        a = ym - b * xm
        pred = a[None, :] + b[None, :] * Xr                         # read odors x features
        with np.errstate(invalid='ignore'):
            m = np.nanmean(np.where(np.isfinite(pred), pred, np.nan), axis=0)
        good = np.isfinite(m) & (m > 0)
        out[q] = np.where(good[None, :], pred / np.where(good, m, 1.0)[None, :], np.nan).T
    return out


def feature_nearer(feat: Mapping[str, float], fitted: Mapping[str, float], random: Mapping[str, np.ndarray],
                   spread: float, q: float = RANDOM_Q) -> dict:
    """"A feature is nearer" on each half (keys of `feat`) and on both: its error below the fitted model's by more than
    `spread`, and below the q-quantile of the random features' errors on that half."""
    per = {}
    for h in feat:
        rq = float(np.nanquantile(np.asarray(random[h], dtype=float), q))
        below_fitted = bool(feat[h] < fitted[h] - spread)
        below_random = bool(feat[h] < rq)
        per[h] = dict(error=float(feat[h]), fitted=float(fitted[h]), change=float(feat[h] - fitted[h]),
                      random_q=rq, below_fitted=below_fitted, below_random=below_random,
                      nearer=below_fitted and below_random,
                      random_share_below=float(np.mean(np.asarray(random[h], dtype=float) < feat[h])))
    both = bool(per) and all(v['nearer'] for v in per.values())
    tie = bool(per) and (len({v['nearer'] for v in per.values()}) > 1)
    return dict(halves=per, nearer=both, near_tie=tie)


ROOM_SIDES: Tuple[str, ...] = ('second', 'first')   # the like-for-like rooms: against the second half, the first


def outcome_letters(identity_ok: bool, a_record: Mapping, flies_record: Mapping, rooms: Mapping,
                    nearer: Mapping, a1: bool = False, rooms_like_for_like: Optional[Mapping] = None) -> dict:
    """Each outcome read by itself: (z), and (a) to (e) only where the identity holds.

    Without amendment a1, the lock's readings: (a) and (b) by 'passes' (both directions), (d) by the locked room.
    Under a1, two-sided: a letter is given only when no set it reads is a near-tie; (a) needs all four single stages
    and (b) all six pairs `no_pass` (neither direction passes), (c) a single stage that passes in both directions,
    (d) both like-for-like rooms above ROOM_TIMES; (e) as locked; 'near_ties' names per letter the sets, the two rooms
    or the features on which the halves disagree.

    Args:
        identity_ok: step 0's verdict.
        a_record: the fitted model at 0.5 s, per set label {'passes': bool, 'no_pass': bool, 'near_tie': bool, ...}
            (`set_records`).
        flies_record: the fitted model at the flies' pulses, the same.
        rooms: per panel key its locked room (validation2's baseline flies 'validation2/k').
        nearer: per panel key, per feature, `feature_nearer`'s record.
        a1: whether the lock holds amendment a1.
        rooms_like_for_like: under a1, per panel key its like-for-like rooms against the second half and the first
            (ROOM_SIDES).
    """
    if not identity_ok:
        return dict(z=True, a=None, b=None, c=None, d=None, e=None, given=['z'])
    singles = [set_label((s,)) for s in STAGES]
    pairs = [set_label(p) for p in itertools.combinations(STAGES, 2)]
    e_rec = nearer.get('validation2/k') or {}
    e = any(v.get('nearer') for v in e_rec.values())
    if not a1:
        a = not any(a_record[k]['passes'] for k in singles)
        b = not any(a_record[k]['passes'] for k in pairs)
        c = any(flies_record[k]['passes'] for k in singles)
        r = rooms.get('validation2/k')
        d = bool(r is not None and np.isfinite(r) and r > ROOM_TIMES)
        out = dict(z=False, a=a, b=b, c=c, d=d, e=e)
        out['given'] = [k for k in ('a', 'b', 'c', 'd', 'e') if out[k]]
        return out
    a = all(a_record[k]['no_pass'] for k in singles)
    b = all(a_record[k]['no_pass'] for k in pairs)
    c = any(flies_record[k]['passes'] for k in singles)
    rb = (rooms_like_for_like or {}).get('validation2/k')
    above = [bool(np.isfinite(x) and x > ROOM_TIMES) for x in rb] if rb is not None else []
    d = bool(above) and all(above)
    near_ties = dict(
        a=[k for k in singles if a_record[k]['near_tie']],
        b=[k for k in pairs if a_record[k]['near_tie']],
        c=[k for k in singles if flies_record[k]['near_tie']],
        d=([dict(against=h, room=float(x)) for h, x in zip(ROOM_SIDES, rb)] if len(set(above)) > 1 else []),
        e=[f for f, v in e_rec.items() if v.get('near_tie')])
    out = dict(z=False, a=a, b=b, c=c, d=d, e=e)
    out['given'] = [k for k in ('a', 'b', 'c', 'd', 'e') if out[k]]
    out['near_ties'] = near_ties
    return out


# ---------------------------------------------------------------------------
# the parts

def lock_contents() -> dict:
    """The lock: the definitions, settings, quoted table, bars, resamples, panels, features, classes, outcomes, the stop
    rule, the open points with the readings chosen, and the sha256 of the score files of record read."""
    rec = dict(
        experiment=EXPERIMENT, script=SCRIPT, entry=ENTRY, planner=PLANNER, canonical_name=CANONICAL_NAME,
        definitions=dict(
            settings={s: SETTING_WORDS[s] for s in SETTINGS},
            names={f'{s}@{p}': NAMES[(s, p)] for s in SETTINGS for p in PULSES},
            pulses=PULSE_WORDS, t_wirings=list(T_WIRINGS), stages=list(STAGES), strength_parts=list(STRENGTH_PARTS),
            halves="E136's split_names (kcq.population_fit.split_halves(n, 1, seed 0)): the fit half and the held-out "
                   "half of each megamat stage",
            stage_perfect=("a setting's strength-by-odor view at a stage replaced by the fit half's mean view, read "
                           "against the held-out half on T; each of the 15 sets of megamat's four stages; with the "
                           "halves exchanged beside"),
            entry_perfect="one odor's entry at one stage put at the fit half's value",
            resamples=dict(n_boot=N_BOOT, seed=BOOT_SEED, drawn='within each half (OPEN_POINTS resamples)',
                           beside="E143's own draws split by E136's positions", ci=list(CI)),
            panel_room=("the fitted model's error less the error of one half of the panel's flies as the prediction "
                        "for the other, in units of the panel's own spread"),
            panel_spreads=PANEL_SPREADS, panels=PANEL_WORDS, panel_models=list(PANEL_MODELS),
            features=FEATURE_WORDS, feature_panels=list(D_PANELS), random_features=dict(n=N_RANDOM, seed=RANDOM_SEED,
                                                                                        quantile=RANDOM_Q),
            without_odor=WITHOUT_ODOR),
        bar=BAR, quarter=QUARTER, pass_share=PASS_SHARE, room_times=ROOM_TIMES,
        quoted=QUOTED, quoted_sources=QUOTED_SOURCES, score_of_record='/'.join(SCORE_OF_RECORD),
        tolerances=dict(quoted=STEP0_QUOTED_TOL, path=STEP0_PATH_TOL),
        classes=CLASSES, outcomes=OUTCOMES, stop_rule=STOP_RULE,
        open_points=[dict(p) for p in OPEN_POINTS],
        holds=("no simulation, no model run, no olfsysm change; nothing fitted (but part D's lines, on megamat only), "
               "searched or chosen; no class of record changes; only Pratyush's hemibrain; Remy's processed data "
               "without the bouton fly 2022-10-21 fly02; only Yang's processed products; the mixtures read, not "
               "fitted; nothing chosen from E138's regression's classes"),
        concentrations=H.APPROX_CONC_NOTE,
        files=_file_record(input_files()),
        host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec)))
    rec['sha256'] = _lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any statistic of this experiment already in results/ (the lock comes first)."""
    found = []
    for pat in ('step0*', 'part_*', 'score*', 'classes.json', 'writeup*', 'provenance_*'):
        found += [str(p) for p in out_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E197_lock.json, the same bytes); refuses a different
    existing lock or any statistic written before it. Then commit the copy."""
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    rec = lock_contents()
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


def _committed(path: Path) -> bool:
    import subprocess
    r = subprocess.run(['git', '-C', str(H.HERE), 'status', '--porcelain', '--', str(path)], capture_output=True,
                       text=True)
    t = subprocess.run(['git', '-C', str(H.HERE), 'ls-files', '--error-unmatch', str(path)], capture_output=True,
                       text=True)
    return r.returncode == 0 and not r.stdout.strip() and t.returncode == 0


def check_lock_constants(lock: Mapping) -> None:
    """The code's settings, bars, resamples, quoted table and open points are the lock's (ValueError otherwise)."""
    bad = []
    d = lock.get('definitions') or {}
    if d.get('names') != {f'{s}@{p}': NAMES[(s, p)] for s in SETTINGS for p in PULSES}:
        bad.append('names')
    if (lock.get('bar'), lock.get('pass_share'), lock.get('room_times')) != (BAR, PASS_SHARE, ROOM_TIMES):
        bad.append('bars')
    r = d.get('resamples') or {}
    if (r.get('n_boot'), r.get('seed')) != (N_BOOT, BOOT_SEED):
        bad.append('resamples')
    if lock.get('quoted') != json.loads(json.dumps(QUOTED)):
        bad.append('quoted')
    if d.get('panel_spreads') != PANEL_SPREADS:
        bad.append('spreads')
    rf = d.get('random_features') or {}
    if (rf.get('n'), rf.get('seed'), rf.get('quantile')) != (N_RANDOM, RANDOM_SEED, RANDOM_Q):
        bad.append('random features')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None, committed: bool = True) -> dict:
    """The committed lock (experiments/E197_lock.json, the same bytes as results/.../lock.json), its constants the
    code's. An amended lock is taken: its sha256 leaves the amendments out (`_lock_sha`), and amendment a1, where it is
    held, must be the code's (its draws of record, rulings and letters as locked)."""
    copy = LOCK_COPY if copy is None else Path(copy)
    shared = lock_path() if shared is None else Path(shared)
    if not copy.exists() or not shared.exists():
        raise RuntimeError('no lock: run --part lock and commit experiments/E197_lock.json first')
    if copy.read_bytes() != shared.read_bytes():
        raise RuntimeError(f'{copy} and {shared} differ')
    if committed and not _committed(copy):
        raise RuntimeError(f'{copy} is not committed')
    lock = json.loads(copy.read_text())
    if lock.get('sha256') != _lock_sha(lock):
        raise RuntimeError("the lock's sha256 does not match its contents")
    check_lock_constants(lock)
    if has_a1(lock):
        am = lock[f'{AMENDMENT_PREFIX}{A1_ID}']
        if (am.get('draws_of_record'), am.get('rulings'), am.get('letters_as_locked')) != \
                (A1_DRAWS, A1_RULINGS, list(LETTERS_AS_LOCKED)):
            raise ValueError("the lock's amendment a1 is not the code's")
    return lock


# ---------------------------------------------------------------------------
# amendment a1 (E190's pattern: `amended_lock`, `write_amendment`, `amended_from`)

def amendments_of(lock: Mapping) -> List[dict]:
    """The lock's amendments in their order (its 'amendment_<id>' entries)."""
    return [v for k, v in lock.items() if str(k).startswith(AMENDMENT_PREFIX) and isinstance(v, Mapping)]


def has_a1(lock: Mapping) -> bool:
    """Whether the lock holds amendment a1."""
    return f'{AMENDMENT_PREFIX}{A1_ID}' in lock


def draws_of_record(lock: Mapping) -> str:
    """'reference' under a lock that holds amendment a1, 'within' (the lock's reading) otherwise."""
    return A1_DRAWS if has_a1(lock) else 'within'


def a1_amendment(note: Optional[Path] = None, note_sha256: Optional[str] = None) -> dict:
    """Amendment a1: its id, the rulings' provenance line, the saved text's path and sha256 (checked against
    `note_sha256`, A1_NOTE_SHA256 by default), the draws of record, the three "Ruling." paragraphs of its section 2
    verbatim (each checked to occur in the saved text), the letters as locked and the sha256 of classes.json as scored
    at a52e889."""
    note_sha256 = note_sha256 or A1_NOTE_SHA256
    note = H.shared_dir() / A1_NOTE if note is None else Path(note)
    if not note.exists():
        raise RuntimeError(f'{note}: the rulings are not saved')
    sha = _sha256_file(note)
    if sha != note_sha256:
        raise RuntimeError(f'{note}: sha256 {sha}, not the rulings of record {note_sha256}')
    text = note.read_text()
    missing = [k for k, v in A1_RULINGS.items() if text.count(v) != 1]
    if missing:
        raise RuntimeError(f'the rulings {missing} do not occur once, verbatim, in {note}')
    return dict(id=A1_ID, provenance=A1_PROVENANCE, note=dict(path=A1_NOTE, sha256=sha),
                draws_of_record=A1_DRAWS, rulings=dict(A1_RULINGS), letters_as_locked=list(LETTERS_AS_LOCKED),
                classes_as_locked=dict(file=AS_LOCKED_FILES['classes.json'], scored_at='a52e889',
                                       sha256=CLASSES_AS_LOCKED_SHA256),
                reading_of_letters=A1_READING_OF_LETTERS)


def write_amendment(amendment: Mapping) -> dict:
    """An amendment written over the lock (E190's `amended_lock`: every entry of the lock before it kept byte for byte,
    one 'amendment_<id>' entry appended, with its writing) to experiments/E197_lock.json and results/.../lock.json, the
    same bytes (E190's `write_amendment`); refused unless both copies hold the same lock before it. Commit the copy."""
    from experiments import E190_glomerulus_apl_site_fits as M
    old_text = LOCK_COPY.read_text()
    if not lock_path().exists() or lock_path().read_text() != old_text:
        raise RuntimeError(f'{lock_path()} is not {LOCK_COPY.name}: not amended')
    old = json.loads(old_text)
    rec = M.amended_lock(old, amendment, _sha256_file(LOCK_COPY))
    text = json.dumps(rec, indent=1) + '\n'
    if not text.startswith(old_text.rstrip()[:-1].rstrip()) or not M.amended_from(text, old_text):
        raise RuntimeError('the amendment would change an earlier entry of the lock')
    if _lock_sha(rec) != old.get('sha256'):
        raise RuntimeError("the amendment would change the lock's sha256")
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def part_amend_a1(log=print) -> dict:
    """Writes amendment a1 over the committed lock (refused once written); then commit experiments/E197_lock.json."""
    lock = require_lock()
    if has_a1(lock):
        raise RuntimeError('amendment a1 is in the lock already')
    rec = write_amendment(a1_amendment())
    log(f'wrote amendment a1 to {LOCK_COPY} and {lock_path()} (file sha256 {_sha256_file(LOCK_COPY)}; the lock\'s '
        f'sha256 stays {rec["sha256"]}); commit {LOCK_COPY.name} before the score')
    return rec


def _copy_bytes(src: Path, dst: Path) -> None:
    tmp = dst.with_name(f'.{dst.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_bytes(Path(src).read_bytes())
    os.replace(tmp, dst)


def keep_as_locked(expected: Optional[str] = None) -> str:
    """The score as locked, kept: before the first write under amendment a1, classes.json and writeup.json (as scored
    at a52e889; classes.json's sha256 `expected`, CLASSES_AS_LOCKED_SHA256 by default) copied, the same bytes, to
    classes_as_locked.json and writeup_as_locked.json; on every later run classes_as_locked.json's sha256 checked.
    Returns that sha256."""
    expected = expected or CLASSES_AS_LOCKED_SHA256
    d = out_dir()
    kept = d / AS_LOCKED_FILES['classes.json']
    if not kept.exists():
        src = d / 'classes.json'
        if not src.exists() or _sha256_file(src) != expected:
            raise RuntimeError(f'{src} is not classes.json as scored at a52e889 (sha256 {expected}): the score as '
                               'locked cannot be kept')
        for a, b in AS_LOCKED_FILES.items():
            if not (d / a).exists():
                raise RuntimeError(f'{d / a} is missing: the score as locked cannot be kept')
        for a, b in AS_LOCKED_FILES.items():
            _copy_bytes(d / a, d / b)
    sha = _sha256_file(kept)
    if sha != expected:
        raise RuntimeError(f'{kept} has sha256 {sha}, not {expected}')
    return sha


# ---------------------------------------------------------------------------
# the reading of the saved runs (E136's score path, as E181's score of record registers the names)

_C: Dict[object, object] = {}


@contextlib.contextmanager
def registered():
    """E136's module under E139's measure (strength by odor; E175's `e136`), with E181's references and the third
    setting's two arms registered (E181's `register_references` and `register`), and E195's Sb at the fitted model
    ('A1-Sb', E195's `name_loader`) for the panels."""
    from experiments import E175_flies_pulse_stages as P175
    from experiments import E181_bound_and_depletion_terms as E181
    from experiments import E195_apl_drive_stages as E195
    with P175.e136() as F:
        E181.register_references(F)
        E181.register(F, list(E181_ARMS))
        F.register_variant(SB_NAME, E195.name_loader(E195.FITTED, 'Sb'))
        yield F


SB_NAME = 'A1-Sb'            # E195's name of Sb at the fitted model
PANEL_NAMES: Dict[str, str] = {'family': 'family', 'fitted': 'A1', 'fitted_Sb': SB_NAME}


def _lock134() -> dict:
    from kcq import stage_readings as R
    if 'lock134' not in _C:
        _C['lock134'] = R.require_lock()
    return _C['lock134']


def megamat_flies(F, odors: Mapping[str, Sequence[str]]) -> Dict[str, dict]:
    """Per megamat stage, all its flies' strength parts on the model's odors (E136's `Flies(None)` reference, E134's
    `fly_side_read`), their one-fly units and E136's halves: {'flies', 'odors', 'parts' (per part flies x odors),
    'units', 'fit', 'held' (names)}."""
    fl = F.Flies(None, STAGES, views='measure')
    out = {}
    for st in STAGES:
        ref = fl.reference(st, list(odors[st]))
        out[st] = dict(flies=list(ref.flies), odors=list(ref.odors),
                       parts={q: ref.parts[q] for q in STRENGTH_PARTS},
                       units={q: float(ref.one_fly[q]) for q in STRENGTH_PARTS},
                       fit=list(fl.names[st]['fit']), held=list(fl.names[st]['held']))
    return out


def read_megamat(F, name: str, half: str) -> Tuple[pd.DataFrame, Dict[str, List[str]]]:
    """A setting's megamat runs on T read against a half as E136's StageLoss reads them (the half's flies set the
    curve and the noise; E136's seed index): long rows (wiring, stage, part, odor, value) of the strength parts, and
    each stage's odors."""
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    runs = F.megamat_runs(name, list(T_WIRINGS), half)
    if runs is None:
        raise RuntimeError(f'{name}: a megamat run on T is missing')
    flies = F.Flies(half, STAGES, views='measure')
    rows, odors = [], {}
    for w in T_WIRINGS:
        rd = R.read_run(runs[w], stages=list(STAGES), lock=_lock134(), flies=flies.cache, seed_index=F.seed_index(w))
        for st in STAGES:
            pop = rd.populations[(st, 'megamat', 'on')]
            od = list(pop.values.columns)
            odors.setdefault(st, od)
            if od != odors[st]:
                raise RuntimeError(f'{name} {w} {st}: the odors differ between wirings')
            v = PF.reference_views(pop, flies.reference(st, od))
            for q in STRENGTH_PARTS:
                for o, x in v[q].items():
                    rows.append(dict(wiring=w, stage=st, part=q, odor=str(o), value=float(x)))
    return pd.DataFrame(rows), odors


def megamat_paths() -> Dict[str, Path]:
    d = local_dir()
    return dict(parts=d / 'megamat_parts.parquet', flies=d / 'megamat_flies.parquet', meta=d / 'megamat_flies.json')


def read_megamat_all(log=print) -> None:
    """Every setting's megamat parts at both pulses against both halves, and the flies' side, to outputs/."""
    rows, odors_all, t0 = [], None, time.time()
    with registered() as F:
        for s in SETTINGS:
            for p in PULSES:
                for h in HALVES:
                    df, od = read_megamat(F, NAMES[(s, p)], h)
                    odors_all = odors_all or od
                    if od != odors_all:
                        raise RuntimeError(f'{s}@{p} {h}: odors differ from the first setting\'s')
                    rows.append(df.assign(setting=s, pulse=p, half=h))
                    log(f'E197 read megamat {s}@{p} against the {h} half ({time.time() - t0:.0f} s)')
        fl = megamat_flies(F, odors_all)
    parts = pd.concat(rows, ignore_index=True)
    frows, meta = [], {}
    for st, d in fl.items():
        for q, df in d['parts'].items():
            for f, r in df.iterrows():
                for o, x in r.items():
                    frows.append(dict(stage=st, part=q, fly=str(f), odor=str(o), value=float(x)))
        meta[st] = dict(flies=d['flies'], odors=d['odors'], units=d['units'], fit=d['fit'], held=d['held'])
    p = megamat_paths()
    parts.to_parquet(p['parts'])
    pd.DataFrame(frows).to_parquet(p['flies'])
    p['meta'].write_text(json.dumps(meta, indent=1) + '\n')


@dataclass
class Side:
    """One stage's (or panel's) flies: their parts (per part flies x odors), units, odors, flies' names and halves'
    positions (record: 'fit' and 'held'; a panel: 'first' and 'second')."""
    flies: List[str]
    odors: List[str]
    parts: Dict[str, np.ndarray]
    units: Dict[str, float]
    halves: Dict[str, np.ndarray]


def load_megamat() -> Tuple[pd.DataFrame, Dict[str, Side]]:
    """The saved megamat parts and the flies' sides (`read_megamat_all`'s files)."""
    if 'megamat' in _C:
        return _C['megamat']
    p = megamat_paths()
    if not all(x.exists() for x in p.values()):
        raise RuntimeError('the megamat parts are not read: run --part step0')
    parts = pd.read_parquet(p['parts'])
    fl = pd.read_parquet(p['flies'])
    meta = json.loads(p['meta'].read_text())
    sides = {}
    for st in STAGES:
        m = meta[st]
        X = {}
        for q in STRENGTH_PARTS:
            x = fl[(fl.stage == st) & (fl.part == q)].pivot(index='fly', columns='odor', values='value')
            X[q] = x.reindex(index=m['flies'], columns=m['odors']).to_numpy(dtype=float)
        sides[st] = Side(flies=list(m['flies']), odors=list(m['odors']), parts=X, units=dict(m['units']),
                         halves={'fit': np.array([m['flies'].index(f) for f in m['fit']]),
                                 'held': np.array([m['flies'].index(f) for f in m['held']])})
    _C['megamat'] = (parts, sides)
    return _C['megamat']


def model_arrays(parts: pd.DataFrame, setting: str, pulse: str, half: str, side: Side, stage: str
                 ) -> Dict[str, np.ndarray]:
    """Per strength part, wirings (T) x odors of a setting's parts at a stage, read against a half."""
    x = parts[(parts.setting == setting) & (parts.pulse == pulse) & (parts.half == half) & (parts.stage == stage)]
    out = {}
    for q in STRENGTH_PARTS:
        y = x[x.part == q].pivot(index='wiring', columns='odor', values='value')
        out[q] = y.reindex(index=list(T_WIRINGS), columns=side.odors).to_numpy(dtype=float)
    return out


# ---------------------------------------------------------------------------
# the references of a direction and the draws

DIRECTION_HALVES: Dict[str, Tuple[str, str]] = {'record': ('fit', 'held'), 'exchanged': ('held', 'fit')}
# the draws: 'within' of record by the lock (OPEN_POINTS resamples), "as locked" under amendment a1; 'reference' (the
# same draws of the reference half, the perfect view fixed at the other half's measured mean: E143's rule that a
# resample changes the reference only) beside by the lock, of record under amendment a1; 'e143' (E143's own draws
# split by position) beside, a description only
DRAWS: Tuple[str, ...] = ('within', 'reference', 'e143')
DRAW_WORDS: Dict[str, str] = {
    'within': 'both halves resampled, each within itself',
    'reference': "only the reference half resampled, the perfect view the other half's measured mean",
    'e143': "E143's own draws of all the flies, split by position (a fly may fall in both halves)",
}


def draw_roles(lock: Mapping) -> Dict[str, str]:
    """Each draw's role under the lock: 'of record', 'as locked' (the lock's draws under amendment a1) or 'beside'."""
    rec = draws_of_record(lock)
    return {k: ('of record' if k == rec else 'as locked' if (k == 'within' and has_a1(lock)) else 'beside')
            for k in DRAWS}


def megamat_draws(sides: Mapping[str, Side], kind: str = 'within') -> Dict[str, Dict[str, np.ndarray]]:
    """Per stage, per half ('fit', 'held'), references x flies weights: the resamples and the unresampled half last.
    'within' and 'reference': `within_half_draws` (under 'reference' the perfect view's weights are then fixed by
    `direction_means`); 'e143': E143's own draws (`E143.resamples` on its lock, the flies in its order checked against
    the side's) split by E136's positions."""
    key = ('draws', kind)
    if key in _C:
        return _C[key]
    out: Dict[str, Dict[str, np.ndarray]] = {}
    if kind in ('within', 'reference'):
        dr = within_half_draws({st: (len(sd.halves['fit']), len(sd.halves['held'])) for st, sd in sides.items()})
        for st, sd in sides.items():
            n = len(sd.flies)
            out[st] = {'fit': weights_of(dr[st][0], sd.halves['fit'], n),
                       'held': weights_of(dr[st][1], sd.halves['held'], n)}
    elif kind == 'e143':
        from experiments import E143_megamat_fly_sampling as E143
        lk = E143.require_lock()
        dr = E143.resamples(lk)
        for st, sd in sides.items():
            k = E143.megamat_key(st)
            names = [str(f) for f in E143.lock_flies(lk, k)]
            if names != [str(f) for f in sd.flies]:
                raise RuntimeError(f"{st}: E143's lock's flies {names} are not this side's {sd.flies}")
            n = len(sd.flies)
            out[st] = {'fit': weights_of_e143(dr[k], sd.halves['fit'], n),
                       'held': weights_of_e143(dr[k], sd.halves['held'], n)}
    else:
        raise ValueError(f'{kind=}')
    _C[key] = out
    return out


def direction_means(sd: Side, W: Mapping[str, np.ndarray], direction: str, fixed_pred: bool = False
                    ) -> Tuple[dict, dict]:
    """(the reference's means, the perfect view's means) per part, references x odors, for a direction; with
    `fixed_pred` the perfect view is the other half's measured mean on every reference (the 'reference' draws)."""
    pred, ref = DIRECTION_HALVES[direction]
    Wp = np.repeat(W[pred][-1:], len(W[pred]), axis=0) if fixed_pred else W[pred]
    return ({q: weighted_means(sd.parts[q], W[ref]) for q in STRENGTH_PARTS},
            {q: weighted_means(sd.parts[q], Wp) for q in STRENGTH_PARTS})


def setting_errors(parts: pd.DataFrame, sides: Mapping[str, Side], setting: str, pulse: str, direction: str,
                   W: Mapping[str, Mapping[str, np.ndarray]], fixed_pred: bool = False
                   ) -> Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray], Dict[str, dict]]:
    """Per stage: the setting's errors (references x T wirings, read against the direction's reference half), the
    perfect view's errors (references) and the arrays (model, ref means, perfect means)."""
    E, P, A = {}, {}, {}
    ref_half = DIRECTION_HALVES[direction][1]
    for st, sd in sides.items():
        M = model_arrays(parts, setting, pulse, ref_half, sd, st)
        rm, pm = direction_means(sd, W[st], direction, fixed_pred)
        E[st] = strength_errors(M, rm, sd.units)
        P[st] = _perfect_errors(pm, rm, sd.units)
        A[st] = dict(model=M, ref=rm, perfect=pm)
    return E, P, A


def _perfect_errors(pm: Mapping[str, np.ndarray], rm: Mapping[str, np.ndarray], units: Mapping[str, float]
                    ) -> np.ndarray:
    """Per reference, the perfect view's strength error against the same reference (row by row)."""
    pe = []
    for q in STRENGTH_PARTS:
        D = np.asarray(pm[q], dtype=float) - np.asarray(rm[q], dtype=float)
        ok = np.isfinite(D)
        with np.errstate(invalid='ignore', divide='ignore'):
            msd = np.where(ok, D ** 2, 0.0).sum(axis=1) / np.maximum(ok.sum(axis=1), 1)
        pe.append(np.where(ok.any(axis=1), np.sqrt(msd), np.nan) / float(units[q]))
    return np.sqrt(np.mean(np.square(pe), axis=0))


# ---------------------------------------------------------------------------
# step 0: the identity

def quoted_rows(score: pd.DataFrame) -> pd.DataFrame:
    """Per setting and pulse, the saved score's T means (views 'measure', half 'held') beside the quoted values."""
    rows = []
    for s in SETTINGS:
        for p in PULSES:
            x = score[(score.name == NAMES[(s, p)]) & (score.half == 'held') & (score.views == 'measure')
                      & score.wiring.isin(T_WIRINGS)].drop_duplicates('wiring')
            q = QUOTED[f'{s}@{p}']
            for k in ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma', 'stage'):
                v = float(x[k].mean()) if len(x) == len(T_WIRINGS) else np.nan
                rows.append(dict(row=f'{s}@{p}', name=NAMES[(s, p)], value=k, saved=v, quoted=q[k],
                                 diff=v - q[k], n_wirings=int(len(x)),
                                 ok=bool(np.isfinite(v) and abs(v - q[k]) <= STEP0_QUOTED_TOL + 1e-12)))
    return pd.DataFrame(rows)


def flies_row(sides: Mapping[str, Side]) -> Dict[str, float]:
    """The flies' row: the fit half's mean view as the prediction for the held-out half, per stage, and megamat's
    stage error (their RMS)."""
    out = {}
    for st, sd in sides.items():
        n = len(sd.flies)
        Wf = np.zeros((1, n))
        Wf[0, sd.halves['fit']] = 1.0 / len(sd.halves['fit'])
        Wh = np.zeros((1, n))
        Wh[0, sd.halves['held']] = 1.0 / len(sd.halves['held'])
        out[st] = float(_perfect_errors({q: weighted_means(sd.parts[q], Wf) for q in STRENGTH_PARTS},
                                        {q: weighted_means(sd.parts[q], Wh) for q in STRENGTH_PARTS}, sd.units)[0])
    out['stage'] = float(np.sqrt(np.mean([out[st] ** 2 for st in STAGES])))
    return out


def path_rows(score: pd.DataFrame, parts: pd.DataFrame, sides: Mapping[str, Side]) -> pd.DataFrame:
    """This code's per-wiring stage errors (its parts against each half's unresampled mean) beside the saved score's,
    per setting, pulse, half, wiring and stage."""
    rows = []
    for s in SETTINGS:
        for p in PULSES:
            for h in HALVES:
                x = score[(score.name == NAMES[(s, p)]) & (score.half == h) & (score.views == 'measure')]
                x = x.drop_duplicates('wiring').set_index('wiring')
                for st, sd in sides.items():
                    M = model_arrays(parts, s, p, h, sd, st)
                    n = len(sd.flies)
                    Wh = np.zeros((1, n))
                    Wh[0, sd.halves[h]] = 1.0 / len(sd.halves[h])
                    e = strength_errors(M, {q: weighted_means(sd.parts[q], Wh) for q in STRENGTH_PARTS}, sd.units)[0]
                    for w, v in zip(T_WIRINGS, e):
                        sv = float(x.loc[w, st]) if w in x.index else np.nan
                        rows.append(dict(setting=s, pulse=p, half=h, wiring=w, stage=st, mine=float(v), saved=sv,
                                         diff=float(v - sv),
                                         ok=bool(np.isfinite(sv) and abs(v - sv) <= STEP0_PATH_TOL)))
    return pd.DataFrame(rows)


def part_step0(log=print) -> dict:
    """Step 0 under the committed lock: the megamat parts read (`read_megamat_all`), (i) the saved scores against the
    quoted stage table of record and the flies' row, (ii) this code's reading against the saved scores; step0.json,
    step0_quoted.csv, step0_path.csv. (z) where either fails."""
    lock = require_lock()
    t0 = time.time()
    if not all(p.exists() for p in megamat_paths().values()):
        read_megamat_all(log=log)
    _C.pop('megamat', None)
    parts, sides = load_megamat()
    score = pd.read_csv(shared_file(*SCORE_OF_RECORD))
    q = quoted_rows(score)
    fr = flies_row(sides)
    frows = pd.DataFrame([dict(row='flies', name='the fit half as the prediction', value=k, saved=fr[k],
                               quoted=QUOTED['flies'][k], diff=fr[k] - QUOTED['flies'][k], n_wirings=0,
                               ok=bool(abs(fr[k] - QUOTED['flies'][k]) <= STEP0_QUOTED_TOL + 1e-12))
                          for k in ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma', 'stage')])
    q = pd.concat([frows, q], ignore_index=True)
    pr = path_rows(score, parts, sides)
    _write_csv(q, 'step0_quoted.csv')
    _write_csv(pr, 'step0_path.csv')
    ok_q, ok_p = bool(q.ok.all()), bool(pr.ok.all())
    rec = dict(identity=ok_q and ok_p, quoted_ok=ok_q, path_ok=ok_p, n_quoted=int(len(q)),
               n_quoted_failing=int((~q.ok).sum()), quoted_max_abs_diff=float(q['diff'].abs().max()),
               n_path=int(len(pr)), n_path_failing=int((~pr.ok).sum()),
               path_max_abs_diff=float(pr['diff'].abs().max()),
               odors={st: sd.odors for st, sd in sides.items()},
               halves={st: dict(fit=[sd.flies[i] for i in sd.halves['fit']],
                                held=[sd.flies[i] for i in sd.halves['held']]) for st, sd in sides.items()},
               flies_row=fr, outcome='z' if not (ok_q and ok_p) else None, lock_sha256=lock['sha256'],
               score_of_record_sha256=_sha256_file(shared_file(*SCORE_OF_RECORD)),
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), **_commits())
    _write_json(out_dir() / 'step0.json', rec)
    provenance('step0', lock)
    log(f"E197 step 0: identity {'holds' if rec['identity'] else 'FAILS (z)'}; quoted max |diff| "
        f"{rec['quoted_max_abs_diff']:.2e}, path max |diff| {rec['path_max_abs_diff']:.2e}")
    return rec


def require_step0() -> dict:
    """Step 0's record, with the identity holding (the stop rule: RuntimeError otherwise)."""
    p = out_dir() / 'step0.json'
    if not p.exists():
        raise RuntimeError('step 0 has not run')
    rec = json.loads(p.read_text())
    if not rec.get('identity'):
        raise RuntimeError("step 0's identity fails: outcome (z), and nothing more runs (the stop rule)")
    return rec


# ---------------------------------------------------------------------------
# part A: megamat stage-perfect; part B: entry-perfect

def part_a(log=print) -> dict:
    """Part A: for each setting at each pulse, direction and draws, the 15 sets' falls on the split and through the
    resamples, with their median and SD over the resamples (part_a.csv; the columns it had at a52e889 asserted
    unchanged before it is replaced), the stage values on the split (part_a_stages.csv) and where each draw centers
    (part_a_lean.csv: the setting's and the perfect view's megamat stage error, on the split and at the median)."""
    lock = require_lock()
    if has_a1(lock):
        keep_as_locked()
    require_step0()
    parts, sides = load_megamat()
    sets = stage_sets()
    rows, srows, lean = [], [], []
    for kind in DRAWS:
        W = megamat_draws(sides, kind)
        for s in SETTINGS:
            for p in PULSES:
                for d in DIRECTIONS:
                    E, P, _ = setting_errors(parts, sides, s, p, d, W, fixed_pred=kind == 'reference')
                    falls = perfect_falls(E, P, sets)
                    base = megamat_of(E)
                    if kind == 'within':
                        srows.append(dict(setting=s, pulse=p, direction=d, megamat=float(base[-1]),
                                          **{st: float(E[st][-1].mean()) for st in STAGES},
                                          **{f'perfect_{st}': float(P[st][-1]) for st in STAGES}))
                    lean.append(dict(draws=kind, setting=s, pulse=p, direction=d,
                                     **lean_row(base, megamat_of(P))))
                    for st_set in sets:
                        lab = set_label(st_set)
                        f = falls[lab].to_numpy()
                        lo, hi = interval(f)
                        sh = share_beyond(f)
                        med, sd = median_sd(f)
                        rows.append(dict(draws=kind, setting=s, pulse=p, direction=d, set=lab, size=len(st_set),
                                         megamat=float(base[-1]), megamat_perfect=float(base[-1] - f[-1]),
                                         fall=float(f[-1]), share=sh, lo=lo, hi=hi, passes=passes(sh),
                                         beyond_on_split=bool(f[-1] > BAR), median=med, sd=sd))
        log(f'E197 part A: {kind} draws done')
    a = pd.DataFrame(rows)
    old = out_dir() / 'part_a.csv'
    if old.exists():
        txt = old.read_text()
        if txt.split('\n', 1)[0] == ','.join(PART_A_COLUMNS_AS_LOCKED) and _sha256_file(old) != PART_A_AS_LOCKED_SHA256:
            raise RuntimeError(f'{old} has the columns of a52e889 but not its file (sha256 {PART_A_AS_LOCKED_SHA256})')
        if not same_columns_as_locked(a, txt):
            raise RuntimeError(f"{old}: the columns it had at a52e889 would change; not replaced")
        log(f'E197 part A: the columns of {old.name} as at a52e889 are unchanged (it had sha256 '
            f'{_sha256_file(old)}; a52e889\'s {PART_A_AS_LOCKED_SHA256})')
    _write_csv(a, 'part_a.csv')
    _write_csv(pd.DataFrame(srows), 'part_a_stages.csv')
    _write_csv(pd.DataFrame(lean), 'part_a_lean.csv')
    provenance('a', lock)
    return dict(n=len(a))


def part_b(log=print) -> dict:
    """Part B: for each setting at each pulse and direction, the 68 entries' falls on the split and through the
    resamples of record (part_b.csv); those worth a quarter of the bar or more on the split are 'listed'."""
    lock = require_lock()
    require_step0()
    parts, sides = load_megamat()
    rows = []
    for kind, s, p, d in itertools.product(('within', 'reference'), SETTINGS, PULSES, DIRECTIONS):
        W = megamat_draws(sides, kind)
        E, _, A = setting_errors(parts, sides, s, p, d, W, fixed_pred=kind == 'reference')
        for st, sd in sides.items():
            ee = entry_stage_errors(A[st]['model'], A[st]['ref'], A[st]['perfect'], sd.units)
            fe = entry_falls(E, st, ee)
            for j, o in enumerate(sd.odors):
                f = fe[:, j]
                lo, hi = interval(f)
                sh = share_beyond(f)
                rows.append(dict(draws=kind, setting=s, pulse=p, direction=d, stage=st, odor=o, fall=float(f[-1]),
                                 share=sh, lo=lo, hi=hi, passes=passes(sh), listed=bool(f[-1] >= QUARTER)))
    b = pd.DataFrame(rows)
    _write_csv(b, 'part_b.csv')
    provenance('b', lock)
    rec = b[b.draws == 'within']
    log(f'E197 part B: {len(rec)} rows of record, {int(rec.listed.sum())} listed, {int(rec.passes.sum())} pass')
    return dict(n=len(b))


# ---------------------------------------------------------------------------
# the held-out panels: the read (part C's and D's inputs)

PANEL_POP_KEYS: Dict[Tuple[str, str, str], str] = {
    ('kc_soma', 'validation2', 'on'): 'validation2/k', ('kc_soma', 'cmix', 'on'): 'cmix',
    ('kc_soma', 'kmix', 'on'): 'kmix', ('kc_soma', 'apl16', 'on'): 'apl16/on', ('kc_soma', 'apl16', 'off'): 'apl16/off'}
PANEL_INPUTS: Tuple[str, ...] = ('validation2', 'mixtures', 'apl16')
V2_SETS: Tuple[str, ...] = ('i', 'j')
ORN_STEPS: Dict[str, str] = {'validation2/k': 'orn->validation2/k', 'validation2/i': 'orn->validation2/i',
                             'validation2/j': 'orn->validation2/j', 'cmix': 'orn->cmix', 'kmix': 'orn->kmix'}


def strength_reference(ref):
    """A reference's strength parts alone, in its one-fly units (kcq.population_fit's FlyReference)."""
    from kcq import population_fit as PF
    return PF._reference_from_parts({q: ref.parts[q] for q in STRENGTH_PARTS}, list(ref.flies), list(ref.odors),
                                    ref.breadth_edges, {q: ref.one_fly[q] for q in STRENGTH_PARTS})


def panel_paths() -> Dict[str, Path]:
    d = local_dir()
    return dict(parts=d / 'panel_parts.parquet', flies=d / 'panel_flies.parquet', meta=d / 'panel_flies.json')


def part_read(log=print) -> dict:
    """The held-out panels' KC somata of the three models on the eight wirings at 0.5 s (E136's score_panels reading:
    all the panel's flies set the curve; validation2's sets i and j by E151's own reading), their strength parts, and
    the flies' sides with their floors; to outputs/ (panel_parts.parquet, panel_flies.parquet, panel_flies.json)."""
    from experiments import E134_population_baseline as B
    from experiments import E151_validation2_other_flies as E151
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    lock = require_lock()
    require_step0()
    t0 = time.time()
    rows, refs = [], {}
    with registered() as F:
        cache = R.FlyCache()
        for m in PANEL_MODELS:
            name = PANEL_NAMES[m]
            for w in ALL_WIRINGS:
                for inp in PANEL_INPUTS:
                    run = F.load_read(F.ReadPoint(name, inp, w, None))
                    if run is None:
                        log(f'E197 read: {m} {inp} {w} missing')
                        continue
                    rd = R.read_run(run, stages=['kc_soma'], lock=_lock134(), flies=cache, seed_index=F.seed_index(w))
                    for key, pop in rd.populations.items():
                        pk = PANEL_POP_KEYS.get(key)
                        if pk is None:
                            continue
                        if pk not in refs:
                            fp, have = B.fly_side_read(cache.get(key))
                            od = [o for o in pop.values.columns if o in set(have)]
                            refs[pk] = PF.fly_reference(fp, od, B.breadth_edges(len(od)), parts=list(STRENGTH_PARTS))
                        v = PF.reference_views(pop, refs[pk])
                        rows += [dict(model=m, wiring=w, key=pk, part=q, odor=str(o), value=float(x))
                                 for q in STRENGTH_PARTS for o, x in v[q].items()]
                    if inp == 'validation2':
                        for s in V2_SETS:
                            sr = E151.set_reading(s)
                            pk = f'validation2/{s}'
                            refs.setdefault(pk, strength_reference(sr.ref))
                            pop = E151.read_population(run, w, sr.cache)
                            v = PF.reference_views(pop, refs[pk])
                            rows += [dict(model=m, wiring=w, key=pk, part=q, odor=str(o), value=float(x))
                                     for q in STRENGTH_PARTS for o, x in v[q].items()]
                log(f'E197 read: {m} on {w} ({time.time() - t0:.0f} s)')
    frows, meta = [], {}
    for pk, ref in refs.items():
        for q in STRENGTH_PARTS:
            for f, r in ref.parts[q].iterrows():
                frows += [dict(key=pk, part=q, fly=str(f), odor=str(o), value=float(x)) for o, x in r.items()]
        fl = PF.floor_summary(PF.floor(ref, n_boot=N_BOOT, seed=BOOT_SEED))
        meta[pk] = dict(flies=[str(f) for f in ref.flies], odors=[str(o) for o in ref.odors],
                        units={q: float(ref.one_fly[q]) for q in STRENGTH_PARTS}, floor=float(fl['error']))
    p = panel_paths()
    pd.DataFrame(rows).to_parquet(p['parts'])
    pd.DataFrame(frows).to_parquet(p['flies'])
    p['meta'].write_text(json.dumps(meta, indent=1) + '\n')
    provenance('read', lock, seconds=round(time.time() - t0, 1), n_rows=len(rows))
    return dict(n=len(rows), keys=sorted(refs))


def load_panels() -> Tuple[pd.DataFrame, Dict[str, Side], Dict[str, dict]]:
    """The saved panel parts, the flies' sides (halves 'first' and 'second' by E136's rule) and the meta."""
    if 'panels' in _C:
        return _C['panels']
    from kcq import population_fit as PF
    p = panel_paths()
    if not all(x.exists() for x in p.values()):
        raise RuntimeError('the panels are not read: run --part read')
    parts = pd.read_parquet(p['parts'])
    fl = pd.read_parquet(p['flies'])
    meta = json.loads(p['meta'].read_text())
    sides = {}
    for pk, m in meta.items():
        X = {}
        for q in STRENGTH_PARTS:
            x = fl[(fl.key == pk) & (fl.part == q)].pivot(index='fly', columns='odor', values='value')
            X[q] = x.reindex(index=m['flies'], columns=m['odors']).to_numpy(dtype=float)
        a, b = PF.split_halves(len(m['flies']), 1, 0)[0]
        sides[pk] = Side(flies=list(m['flies']), odors=list(m['odors']), parts=X, units=dict(m['units']),
                         halves={'first': np.asarray(a), 'second': np.asarray(b)})
    _C['panels'] = (parts, sides, meta)
    return _C['panels']


def half_weights(sd: Side) -> Dict[str, np.ndarray]:
    """One row of weights per reference: all the flies, the first half, the second."""
    n = len(sd.flies)
    out = {'all': np.full((1, n), 1.0 / n)}
    for h, idx in sd.halves.items():
        w = np.zeros((1, n))
        w[0, idx] = 1.0 / len(idx)
        out[h] = w
    return out


def panel_model_errors(parts: pd.DataFrame, sd: Side, key: str, model: str) -> Dict[str, np.ndarray]:
    """Per reference ('all', 'first', 'second') a model's per-wiring strength errors on a panel (ALL_WIRINGS order;
    NaN where a wiring is not read)."""
    x = parts[(parts.model == model) & (parts.key == key)]
    M = {}
    for q in STRENGTH_PARTS:
        y = x[x.part == q].pivot(index='wiring', columns='odor', values='value')
        M[q] = y.reindex(index=list(ALL_WIRINGS), columns=sd.odors).to_numpy(dtype=float)
    out = {}
    for h, w in half_weights(sd).items():
        out[h] = strength_errors(M, {q: weighted_means(sd.parts[q], w) for q in STRENGTH_PARTS}, sd.units)[0]
    return out


def half_to_half(sd: Side) -> Dict[str, float]:
    """'first->second' (the first half's mean as the prediction for the second) and 'second->first'."""
    w = half_weights(sd)
    m = {h: {q: weighted_means(sd.parts[q], w[h]) for q in STRENGTH_PARTS} for h in ('first', 'second')}
    return {'first->second': float(_perfect_errors(m['first'], m['second'], sd.units)[0]),
            'second->first': float(_perfect_errors(m['second'], m['first'], sd.units)[0])}


def orn_yardstick(key: str) -> Tuple[float, int]:
    """E155's yardstick on strength by odor at a panel (the ORN recordings' mean view as the prediction for all the
    panel's flies, on the step's odors) and the number of odors; (NaN, 0) where no step is of record."""
    if key not in ORN_STEPS:
        return np.nan, 0
    from experiments import E155_no_step_by_term as E155
    y = E155.yardstick(ORN_STEPS[key])
    return float(y['strength']), len(E155.step_odors(ORN_STEPS[key]))


def part_c(log=print) -> dict:
    """Part C: per panel the floor, half to half, the ORN recordings as the prediction and the three models against
    all the flies and each half (part_c.csv), and each panel's room (part_c_rooms.csv)."""
    lock = require_lock()
    require_step0()
    parts, sides, meta = load_panels()
    rows, rooms = [], []
    saved = pd.read_csv(input_files()['E136/score_panels.csv'])
    for pk in PANEL_KEYS:
        sd = sides[pk]
        hh = half_to_half(sd)
        orn, n_orn = orn_yardstick(pk)
        base = dict(key=pk, n_flies=len(sd.flies), n_odors=len(sd.odors), n_first=len(sd.halves['first']),
                    n_second=len(sd.halves['second']))
        rows.append(dict(base, row='floor', against='all', value=float(meta[pk]['floor']), n_wirings=0))
        rows.append(dict(base, row='half_to_half', against='second', value=hh['first->second'], n_wirings=0))
        rows.append(dict(base, row='half_to_half', against='first', value=hh['second->first'], n_wirings=0))
        rows.append(dict(base, row='orn', against='all', value=orn, n_wirings=0, n_orn_odors=n_orn))
        errs = {}
        for m in PANEL_MODELS:
            e = panel_model_errors(parts, sd, pk, m)
            errs[m] = e
            for h, v in e.items():
                ok = np.isfinite(v)
                rows.append(dict(base, row=m, against=h, value=float(np.mean(v[ok])) if ok.all() else np.nan,
                                 n_wirings=int(ok.sum()),
                                 value_t=float(np.mean(v[[ALL_WIRINGS.index(w) for w in T_WIRINGS]])),
                                 sd_wirings=float(np.std(v[ok], ddof=1)) if ok.sum() > 1 else np.nan))
        spread = PANEL_SPREADS[pk]
        fit_all = float(np.mean(errs['fitted']['all']))
        sb_all = float(np.mean(errs['fitted_Sb']['all']))
        rooms.append(dict(key=pk, spread=spread, fitted=fit_all, fitted_Sb=sb_all,
                          family=float(np.mean(errs['family']['all'])), half_to_half=hh['first->second'],
                          room=room(fit_all, hh['first->second'], spread),
                          room_Sb=room(sb_all, hh['first->second'], spread),
                          room_like_for_like=room(float(np.mean(errs['fitted']['second'])), hh['first->second'],
                                                  spread),
                          room_like_for_like_exchanged=room(float(np.mean(errs['fitted']['first'])),
                                                            hh['second->first'], spread),
                          floor=float(meta[pk]['floor']), orn=orn,
                          orn_room=room(orn, hh['first->second'], spread) if np.isfinite(orn) else np.nan))
    c = pd.DataFrame(rows)
    r = pd.DataFrame(rooms)
    # the identity beside: the family's and the fitted model's values against all the flies against E136's of record
    ids = []
    keymap = {'validation2/k': ('validation2', 'on'), 'cmix': ('cmix', 'on'), 'kmix': ('kmix', 'on'),
              'apl16/on': ('apl16', 'on'), 'apl16/off': ('apl16', 'off')}
    for pk, (pan, cond) in keymap.items():
        for m, arm in (('family', 'family'), ('fitted', 'A1')):
            e = panel_model_errors(parts, sides[pk], pk, m)['all']
            x = saved[(saved.arm == arm) & (saved.panel == pan) & (saved.condition == cond)].set_index('wiring')
            for w, v in zip(ALL_WIRINGS, e):
                sv = float(x.loc[w, 'error']) if w in x.index else np.nan
                ids.append(dict(key=pk, model=m, wiring=w, mine=float(v), saved=sv, diff=float(v - sv)))
    ids = pd.DataFrame(ids)
    _write_csv(c, 'part_c.csv')
    _write_csv(r, 'part_c_rooms.csv')
    _write_csv(ids, 'part_c_identity.csv')
    provenance('c', lock, identity_max_abs_diff=float(ids['diff'].abs().max()))
    log(f"E197 part C: rooms {dict(zip(r.key, r.room.round(2)))}; identity max |diff| "
        f"{float(ids['diff'].abs().max()):.2e}")
    return dict(rooms=dict(zip(r.key, r.room)))


# ---------------------------------------------------------------------------
# part D: what the flies' strength by odor follows

def claw_shares(F) -> pd.Series:
    """Each glomerulus's share of the hemibrain's claws: the claws' glomeruli of the 'real' wiring in the family's
    saved megamat run (E134's megamat_held run)."""
    run = F.load_read(F.ReadPoint('family', 'megamat', 'real', 'held'))
    cg = pd.Series(np.asarray(run.meta['claw_glomerulus']).astype(str)).value_counts()
    return (cg / cg.sum()).rename('claw_share')


def panel_input_of(key: str) -> pd.DataFrame:
    """The model's ORN input (E138's panel_input) a panel key's odors are read on."""
    from experiments import E138_strength_by_odor_entries as E138
    inp = 'validation2' if key.startswith('validation2') else 'mixtures'
    return E138.panel_input(inp)


def random_weights(glomeruli: Sequence[str], n: int = N_RANDOM, seed: int = RANDOM_SEED) -> pd.DataFrame:
    """n x glomeruli independent exponential(1) weights (OPEN_POINTS random_weights)."""
    rng = np.random.default_rng(seed)
    return pd.DataFrame(rng.exponential(1.0, size=(n, len(glomeruli))), columns=list(glomeruli),
                        index=[f'random{i:04d}' for i in range(n)])


def weighted_inputs(inp: pd.DataFrame, Wt: pd.DataFrame) -> pd.DataFrame:
    """Odors x features: each row of `Wt` (weights by glomerulus) applied to the input (missing entries count 0)."""
    X = inp.reindex(list(Wt.columns)).fillna(0.0).to_numpy(dtype=float)
    return pd.DataFrame((Wt.to_numpy() @ X).T, index=list(inp.columns), columns=list(Wt.index))


def line_errors(Ff: pd.DataFrame, Fr: pd.DataFrame, target: Mapping[str, pd.Series], fit_odors: Sequence[str],
                sd: Side) -> Dict[str, np.ndarray]:
    """Per half ('first', 'second'), per feature (columns of `Ff` and `Fr`), the strength error of its line's view
    against the half's mean (all the panel's flies' units)."""
    views = line_views_many(Ff, Fr, target, fit_odors, sd.odors)
    w = half_weights(sd)
    return {h: strength_errors(views, {q: weighted_means(sd.parts[q], w[h]) for q in STRENGTH_PARTS}, sd.units)[0]
            for h in ('first', 'second')}


def part_d(log=print) -> dict:
    """Part D: the four features and N_RANDOM random features as lines over megamat's somata odors other than aa,
    read on validation2's and the mixtures' odors against each half, beside the fitted model's somata
    (part_d.csv, part_d_random.csv, part_d_lines.csv)."""
    from experiments import E138_strength_by_odor_entries as E138
    lock = require_lock()
    require_step0()
    _, msides = load_megamat()
    parts, sides, _ = load_panels()
    som = msides['kc_soma']
    allw = np.full((1, len(som.flies)), 1.0 / len(som.flies))
    target = {q: pd.Series(weighted_means(som.parts[q], allw)[0], index=som.odors) for q in STRENGTH_PARTS}
    fit_odors = [o for o in som.odors if o != WITHOUT_ODOR]
    with registered() as F:
        share = claw_shares(F)
    mega_in = E138.panel_input('megamat')
    Ff = input_features(mega_in[fit_odors], share)
    Wt = random_weights([str(g) for g in mega_in.index])
    Rf = weighted_inputs(mega_in[fit_odors], Wt)
    lines = []
    for f in FEATURES:
        for q in STRENGTH_PARTS:
            x, y = Ff[f].to_numpy(dtype=float), target[q].reindex(fit_odors).to_numpy(dtype=float)
            b, a = np.polyfit(x, y, 1)
            lines.append(dict(feature=f, part=q, intercept=float(a), slope=float(b),
                              r=float(np.corrcoef(x, y)[0, 1]), n_odors=len(fit_odors)))
    rows, rrows = [], []
    for pk in D_PANELS:
        sd = sides[pk]
        inp = panel_input_of(pk)
        missing = [o for o in sd.odors if o not in inp.columns]
        Fr = input_features(inp[[o for o in sd.odors if o in inp.columns]], share)
        Rr = weighted_inputs(inp[[o for o in sd.odors if o in inp.columns]], Wt)
        fe = line_errors(Ff, Fr, target, fit_odors, sd)
        re_ = line_errors(Rf, Rr, target, fit_odors, sd)
        fm = panel_model_errors(parts, sd, pk, 'fitted')
        fitted = {h: float(np.mean(fm[h])) for h in ('first', 'second')}
        spread = PANEL_SPREADS[pk]
        for j, f in enumerate(FEATURES):
            rec = feature_nearer({h: float(fe[h][j]) for h in ('first', 'second')}, fitted,
                                 {h: re_[h] for h in ('first', 'second')}, spread)
            for h, v in rec['halves'].items():
                rows.append(dict(key=pk, feature=f, half=h, spread=spread, n_odors=len(sd.odors),
                                 missing_input=','.join(missing), nearer_both=rec['nearer'],
                                 near_tie=rec['near_tie'], **v))
        for h in ('first', 'second'):
            x = re_[h][np.isfinite(re_[h])]
            rrows.append(dict(key=pk, half=h, n=int(len(x)), n_undefined=int(N_RANDOM - len(x)),
                              q05=float(np.quantile(x, 0.05)), median=float(np.median(x)),
                              q95=float(np.quantile(x, 0.95)), fitted=fitted[h],
                              share_below_fitted_by_spread=float(np.mean(x < fitted[h] - spread))))
    d = pd.DataFrame(rows)
    _write_csv(d, 'part_d.csv')
    _write_csv(pd.DataFrame(rrows), 'part_d_random.csv')
    _write_csv(pd.DataFrame(lines), 'part_d_lines.csv')
    _write_csv(share.rename_axis('glomerulus').reset_index(), 'part_d_claw_shares.csv')
    provenance('d', lock)
    log(f"E197 part D: nearer {d[d.nearer_both].drop_duplicates(['key', 'feature'])[['key', 'feature']].values.tolist()}")
    return dict(n=len(d))


# ---------------------------------------------------------------------------
# the score: the classes and the letters

def set_records(a: pd.DataFrame, setting: str, pulse: str, draws: str = 'within') -> Dict[str, dict]:
    """Per set (label) of one setting at one pulse: the record direction's and the exchanged direction's fall, share
    and pass under the draws of record (`draws`: 'within' by the lock, 'reference' under amendment a1), the near-tie
    (the directions disagree), the pass the letters read (both directions), `no_pass` (neither direction passes), and
    the other two draws' shares beside."""
    out = {}
    x = a[(a.setting == setting) & (a.pulse == pulse)]
    for lab in dict.fromkeys(x['set']):
        y = x[x['set'] == lab]

        def one(dr, d):
            r = y[(y.draws == dr) & (y.direction == d)].iloc[0]
            return dict(fall=float(r.fall), share=float(r.share), lo=float(r.lo), hi=float(r.hi),
                        passes=bool(r.passes), beyond_on_split=bool(r.beyond_on_split),
                        megamat=float(r.megamat), megamat_perfect=float(r.megamat_perfect),
                        **{k: float(r[k]) for k in ('median', 'sd') if k in r.index})
        rec, exc = one(draws, 'record'), one(draws, 'exchanged')
        out[lab] = dict(size=int(y['size'].iloc[0]), draws=draws, record=rec, exchanged=exc,
                        near_tie=bool(rec['passes'] != exc['passes']),
                        passes=bool(rec['passes'] and exc['passes']),
                        no_pass=bool(not rec['passes'] and not exc['passes']),
                        beside={dr: {d: one(dr, d)['share'] for d in DIRECTIONS} for dr in DRAWS if dr != draws})
    return out


def part_score(log=print) -> dict:
    """The classes and the letters under the committed lock (classes.json): per setting, pulse and set the pass of
    record, the exchanged direction and the near-ties; the entries; the rooms; the features; the letters, each read by
    itself ((z) alone where step 0 fails).

    Under amendment a1 the score as locked is kept first (`keep_as_locked`); the sets and the entries are read on the
    draws of record ('reference'), the letters as ruled (`outcome_letters` with `a1`), and the letters as locked are
    recomputed by the lock's readings ('within', the locked room) and asserted equal to classes_as_locked.json's."""
    lock = require_lock()
    a1 = has_a1(lock)
    if a1:
        keep_as_locked()
    draws = draws_of_record(lock)
    s0 = json.loads((out_dir() / 'step0.json').read_text())
    base = dict(lock_sha256=lock['sha256'], time=_now(), host=_host(), **_commits())
    if not s0.get('identity'):
        rec = dict(base, letters=outcome_letters(False, {}, {}, {}, {}), step0=s0)
        _write_json(out_dir() / 'classes.json', rec)
        provenance('score', lock)
        log('E197 score: (z), the identity fails; it stops')
        return rec
    a = pd.read_csv(out_dir() / 'part_a.csv')
    b = pd.read_csv(out_dir() / 'part_b.csv')
    rooms = pd.read_csv(out_dir() / 'part_c_rooms.csv')
    d = pd.read_csv(out_dir() / 'part_d.csv')
    sets = {f'{s}@{p}': set_records(a, s, p, draws) for s in SETTINGS for p in PULSES}
    near_ties = [dict(row=k, set=lab, record=v['record']['share'], exchanged=v['exchanged']['share'],
                      passes_record=v['record']['passes'], passes_exchanged=v['exchanged']['passes'])
                 for k, sv in sets.items() for lab, v in sv.items() if v['near_tie']]
    br = b[b.draws == draws]
    entries = {}
    for s in SETTINGS:
        for p in PULSES:
            x = br[(br.setting == s) & (br.pulse == p)]
            r = x[x.direction == 'record'].set_index(['stage', 'odor'])
            e = x[x.direction == 'exchanged'].set_index(['stage', 'odor'])
            listed = r[r.listed].sort_values('fall', ascending=False)
            entries[f'{s}@{p}'] = dict(
                n_entries=int(len(r)), n_listed=int(r.listed.sum()),
                passes=[f'{st}/{o}' for (st, o) in r.index if bool(r.loc[(st, o), 'passes'])
                        and bool(e.loc[(st, o), 'passes'])],
                near_ties=[f'{st}/{o}' for (st, o) in r.index if bool(r.loc[(st, o), 'passes'])
                           != bool(e.loc[(st, o), 'passes'])],
                listed=[dict(stage=st, odor=o, fall=float(v.fall), share=float(v.share),
                             fall_exchanged=float(e.loc[(st, o), 'fall']), share_exchanged=float(e.loc[(st, o), 'share']))
                        for (st, o), v in listed.iterrows()])
    room_rec = {str(r.key): dict(room=float(r.room), room_Sb=float(r.room_Sb), fitted=float(r.fitted),
                                 half_to_half=float(r.half_to_half), spread=float(r.spread),
                                 room_like_for_like=float(r.room_like_for_like),
                                 room_like_for_like_exchanged=float(r.room_like_for_like_exchanged))
                for r in rooms.itertuples()}
    nearer = {}
    for (k, f), g in d.groupby(['key', 'feature'], sort=False):
        nearer.setdefault(str(k), {})[str(f)] = dict(
            nearer=bool(g.nearer_both.iloc[0]), near_tie=bool(g.near_tie.iloc[0]),
            halves={str(r.half): dict(error=float(r.error), fitted=float(r.fitted), random_q=float(r.random_q),
                                      below_fitted=bool(r.below_fitted), below_random=bool(r.below_random))
                    for r in g.itertuples()})
    locked_rooms = {k: v['room'] for k, v in room_rec.items()}
    letters = outcome_letters(True, sets['fitted@half'], sets['fitted@flies'], locked_rooms, nearer, a1=a1,
                              rooms_like_for_like={k: (v['room_like_for_like'], v['room_like_for_like_exchanged'])
                                                   for k, v in room_rec.items()})
    singles = [set_label((s,)) for s in STAGES]
    pairs = [set_label(p) for p in itertools.combinations(STAGES, 2)]
    detail = dict(
        a=dict(sets=singles, shares={k: sets['fitted@half'][k]['record']['share'] for k in singles},
               exchanged={k: sets['fitted@half'][k]['exchanged']['share'] for k in singles}),
        b=dict(sets=pairs, shares={k: sets['fitted@half'][k]['record']['share'] for k in pairs},
               exchanged={k: sets['fitted@half'][k]['exchanged']['share'] for k in pairs},
               beyond_on_split=[k for k in pairs if sets['fitted@half'][k]['record']['beyond_on_split']]),
        c=dict(sets=singles, shares={k: sets['fitted@flies'][k]['record']['share'] for k in singles},
               exchanged={k: sets['fitted@flies'][k]['exchanged']['share'] for k in singles},
               record_passes=[k for k in singles if sets['fitted@flies'][k]['record']['passes']],
               near_ties=[k for k in singles if sets['fitted@flies'][k]['near_tie']],
               other_settings={f'{s}@{p}': [k for k in singles if sets[f'{s}@{p}'][k]['passes']]
                               for s in SETTINGS for p in PULSES}),
        d=room_rec.get('validation2/k'),
        e=nearer.get('validation2/k'))
    if a1:
        for k in ('a', 'b'):
            detail[k]['no_pass'] = [x for x in detail[k]['sets'] if sets['fitted@half'][x]['no_pass']]
        detail['b']['beyond_on_split_exchanged'] = [k for k in pairs
                                                    if sets['fitted@half'][k]['exchanged']['beyond_on_split']]
    rec = dict(base, letters=letters, detail=detail, sets=sets, near_ties=near_ties, entries=entries, rooms=room_rec,
               nearer=nearer, step0=dict(identity=True, quoted_max_abs_diff=s0['quoted_max_abs_diff'],
                                         path_max_abs_diff=s0['path_max_abs_diff']),
               reading_of_letters=("a set or entry passes for the letters when it passes in both directions; one "
                                   "that passes in one direction only is a near-tie, named, and turns no letter "
                                   "(OPEN_POINTS exchanged)"))
    if a1:
        locked = outcome_letters(True, set_records(a, 'fitted', HALF, 'within'),
                                 set_records(a, 'fitted', FLIES, 'within'), locked_rooms, nearer)
        kept = json.loads((out_dir() / AS_LOCKED_FILES['classes.json']).read_text())['letters']
        if locked != kept:
            raise RuntimeError(f'the letters as locked, recomputed, are {locked}, not classes_as_locked.json\'s {kept}')
        am = lock[f'{AMENDMENT_PREFIX}{A1_ID}']
        rec.update(amendment=dict(id=am['id'], provenance=am['provenance'], note=am['note'],
                                  lock_file_sha256=_sha256_file(LOCK_COPY) if LOCK_COPY.exists() else None),
                   draws_of_record=draws, letters_as_locked=locked, reading_of_letters=A1_READING_OF_LETTERS)
    _write_json(out_dir() / 'classes.json', rec)
    provenance('score', lock)
    log(f"E197 score: letters given {letters['given']}"
        + (f" (as locked {rec['letters_as_locked']['given']}); near-ties by letter {letters['near_ties']}" if a1
           else f'; near-ties {len(near_ties)}'))
    return rec


# ---------------------------------------------------------------------------
# the write-up's tables (no simulation)

WRITEUP_JSON = 'writeup.json'


def part_writeup(log=print) -> dict:
    """The note's tables from the score of record (writeup.json, writeup_part_a.csv, writeup_part_c.csv,
    writeup_part_d.csv): the stage table, part A's singles, pairs and all four per setting and pulse, part B's listed
    entries, part C's panels, part D's features, the letters.

    Under amendment a1 (the score as locked kept first): writeup_part_a.csv has the shares of record ('reference'),
    the locked shares beside ('as_locked', the 'within' draws), E143's draws by position beside, and each set's class
    ('yes', 'near-tie', 'no'); writeup_part_c.csv the fitted model against each half with both like-for-like rooms and
    the locked room; writeup.json the letters as ruled and as locked."""
    lock = require_lock()
    a1 = has_a1(lock)
    if a1:
        keep_as_locked()
    cl = json.loads((out_dir() / 'classes.json').read_text())
    s0 = json.loads((out_dir() / 'step0.json').read_text())
    q = pd.read_csv(out_dir() / 'step0_quoted.csv')
    stage_rows = []
    for row in ['flies'] + [f'{s}@{p}' for p in PULSES for s in SETTINGS]:
        x = q[q.row == row].set_index('value')
        stage_rows.append(dict(row=row, **{k: float(x.loc[k, 'saved']) for k in (*STAGES, 'stage')}))
    roles = draw_roles(lock)
    names = {k: ('as_locked' if r == 'as locked' else k) for k, r in roles.items()}
    wa = []
    for s in SETTINGS:
        for p in PULSES:
            for lab, v in cl['sets'][f'{s}@{p}'].items():
                row = dict(setting=s, pulse=p, set=lab, size=v['size'], megamat=v['record']['megamat'],
                           megamat_perfect=v['record']['megamat_perfect'], fall=v['record']['fall'],
                           share=v['record']['share'], lo=v['record']['lo'], hi=v['record']['hi'],
                           fall_exchanged=v['exchanged']['fall'], share_exchanged=v['exchanged']['share'])
                if a1:
                    row.update(median=v['record'].get('median'), sd=v['record'].get('sd'),
                               median_exchanged=v['exchanged'].get('median'), sd_exchanged=v['exchanged'].get('sd'))
                for dr, sh in v['beside'].items():
                    row[f'share_{names[dr]}'] = sh['record']
                    row[f'share_{names[dr]}_exchanged'] = sh['exchanged']
                row.update(passes=v['passes'], near_tie=v['near_tie'])
                if a1:
                    row['class'] = 'yes' if v['passes'] else 'near-tie' if v['near_tie'] else 'no'
                wa.append(row)
    wa = pd.DataFrame(wa)
    c = pd.read_csv(out_dir() / 'part_c.csv')
    wc = c.pivot_table(index='key', columns=['row', 'against'], values='value', aggfunc='first')
    wc.columns = [f'{r}_{h}' for r, h in wc.columns]
    wc = wc.reindex(list(PANEL_KEYS)).reset_index()
    if a1:
        rm = pd.read_csv(out_dir() / 'part_c_rooms.csv').set_index('key')
        wc['spread'] = wc.key.map(rm['spread'])
        wc['room_second'] = wc.key.map(rm['room_like_for_like'])
        wc['room_first'] = wc.key.map(rm['room_like_for_like_exchanged'])
        wc['room_as_locked'] = wc.key.map(rm['room'])
    d = pd.read_csv(out_dir() / 'part_d.csv')
    _write_csv(wa, 'writeup_part_a.csv')
    _write_csv(wc, 'writeup_part_c.csv')
    _write_csv(d, 'writeup_part_d.csv')
    rec = dict(lock_sha256=lock['sha256'], time=_now(), host=_host(), **_commits(), stage_table=stage_rows,
               step0=dict(identity=s0['identity'], quoted_max_abs_diff=s0['quoted_max_abs_diff'],
                          path_max_abs_diff=s0['path_max_abs_diff'], n_quoted=s0['n_quoted'], n_path=s0['n_path'],
                          halves=s0['halves']),
               letters=cl['letters'], detail=cl['detail'], entries=cl['entries'], rooms=cl['rooms'],
               near_ties=cl['near_ties'], part_d_lines=pd.read_csv(out_dir() / 'part_d_lines.csv').to_dict('records'),
               part_d_random=pd.read_csv(out_dir() / 'part_d_random.csv').to_dict('records'),
               draws={k: f'{w} ({roles[k]})' for k, w in DRAW_WORDS.items()})
    if a1:
        lean = out_dir() / 'part_a_lean.csv'
        rec.update(amendment=cl.get('amendment'), draws_of_record=cl.get('draws_of_record'),
                   letters_as_ruled=cl['letters'], letters_as_locked=cl.get('letters_as_locked'),
                   reading_of_letters=cl.get('reading_of_letters'),
                   part_a_lean=pd.read_csv(lean).to_dict('records') if lean.exists() else None)
    _write_json(out_dir() / WRITEUP_JSON, rec)
    provenance('writeup', lock)
    log(f'E197 write-up tables written ({len(wa)} part A rows)')
    return rec


PARTS: Dict[str, object] = {'lock': make_lock, 'amend-a1': part_amend_a1, 'step0': part_step0, 'read': part_read,
                             'a': part_a, 'b': part_b, 'c': part_c, 'd': part_d, 'score': part_score,
                             'writeup': part_writeup}


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=list(PARTS) + ['all'])
    args = ap.parse_args(argv)
    if args.part == 'all':
        for p in ('step0', 'a', 'b', 'read', 'c', 'd', 'score', 'writeup'):
            PARTS[p]()
        return
    PARTS[args.part]()


if __name__ == '__main__':
    main()

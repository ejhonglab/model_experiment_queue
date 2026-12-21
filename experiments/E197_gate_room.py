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
- step0 (the identity; the stop rule): the saved scores return the stage table of record for the three settings at
  both pulses (QUOTED), and this code's reading returns the saved scores; else outcome (z) and nothing more runs;
- read: each setting's strength parts per pulse, half, wiring and stage, the flies' parts, and the panels' parts, saved
  under outputs/E197_gate_room/ (`part_read`);
- a, b, c, d: parts A (stage-perfect), B (entry-perfect), C (the held-out somata's room), D (the input's features);
- score: the classes and the outcomes (classes.json); writeup: the note's tables (writeup.json, writeup_*.csv).

Holds (CLAUDE.md, the entry): no simulation, no model run, no olfsysm change; nothing fitted (but the lines of part D,
fixed in the lock, on megamat only), searched or chosen; no class of record changes; only Pratyush's hemibrain;
Remy's processed data without the bouton fly 2022-10-21 fly02; only Yang's processed products; the mixtures read, not
fitted; validation2 has served once as a test set (E138), and nothing here is chosen from that regression's classes.

Concentrations: megamat at 10^-3. The APL16 rows involve paa, euc and -aPine at stand-in ORN concentrations
(H.APPROX_CONC_NOTE).

Usage (from the repository root, with -m; a few threads, under nice):
    ./venv/bin/python -u -m experiments.E197_gate_room --part lock        # then commit experiments/E197_lock.json
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 nice -n 10 ./venv/bin/python -u -m experiments.E197_gate_room \\
        --part step0|read|a|b|c|d|score|writeup|all
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import socket
import time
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
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(_jsonable(body), sort_keys=True).encode()).hexdigest()


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def provenance(part: str, lock: Mapping, **extra) -> None:
    """provenance_<part>.json: the script, `H.code_commits()`, host, time, the lock's sha256 and `extra`."""
    _write_json(out_dir() / f'provenance_{part}.json',
                dict(part=part, script=SCRIPT, **H.code_commits(), host=_host(), time=_now(),
                     lock_sha256=lock.get('sha256'), **extra))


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
    raise NotImplementedError


def within_half_draws(sizes: Mapping[str, Tuple[int, int]], n_boot: int = N_BOOT, seed: int = BOOT_SEED
                      ) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """Per stage (in `sizes`' order) the resamples of its two halves: (n_boot x n_fit, n_boot x n_held) indices into
    each half, the fit half's drawn before the held-out half's, one generator."""
    raise NotImplementedError


def weights_of(draws: np.ndarray, n: int) -> np.ndarray:
    """References x flies weights of resamples (counts / size), with the unresampled half as the last row."""
    raise NotImplementedError


def part_errors(model: np.ndarray, means: np.ndarray, unit: float) -> np.ndarray:
    """References x rows: each model row's error on a part (RMS over the entries both define, over `unit`) against
    each reference mean (kcq.population_fit's score_rows, vectorized)."""
    raise NotImplementedError


def strength_errors(model: Mapping[str, np.ndarray], means: Mapping[str, np.ndarray], units: Mapping[str, float]
                    ) -> np.ndarray:
    """References x rows: strength by odor's error, the RMS of its two parts' errors."""
    raise NotImplementedError


def megamat_of(stage_errors: Mapping[str, np.ndarray]) -> np.ndarray:
    """Per reference, the mean over the wirings of each wiring's RMS of its stages' errors (each references x
    wirings)."""
    raise NotImplementedError


def perfect_falls(stage_errors: Mapping[str, np.ndarray], perfect: Mapping[str, np.ndarray],
                  sets: Sequence[Tuple[str, ...]]) -> pd.DataFrame:
    """References x sets: megamat's stage error of the setting less its error with the stages of each set made
    perfect (each stage's error then `perfect[stage]`, one per reference, the same on every wiring)."""
    raise NotImplementedError


def entry_falls(model: Mapping[str, Mapping[str, np.ndarray]], means: Mapping[str, Mapping[str, np.ndarray]],
                perfect: Mapping[str, Mapping[str, np.ndarray]], units: Mapping[str, Mapping[str, float]],
                stage_errors: Mapping[str, np.ndarray]) -> Dict[Tuple[str, int], np.ndarray]:
    """Per (stage, entry index) the references' falls of megamat's stage error with that entry (both strength parts)
    put at the perfect view's value."""
    raise NotImplementedError


def share_beyond(falls: np.ndarray, bar: float = BAR) -> float:
    """The share of resamples on which a fall exceeds the bar (the unresampled reference left out)."""
    raise NotImplementedError


def passes(share: float, threshold: float = PASS_SHARE) -> bool:
    """"Passes the gate": beyond the bar on more than half of the resamples."""
    raise NotImplementedError


def room(model_error: float, half_error: float, spread: float) -> float:
    """A panel's room: the model's error less the half-to-half error, in units of the panel's spread."""
    raise NotImplementedError


def input_features(inp: pd.DataFrame, claw_share: pd.Series) -> pd.DataFrame:
    """Per odor of an input (glomeruli x odors, spike deltas) the four features (FEATURES)."""
    raise NotImplementedError


def random_features(inp: pd.DataFrame, n: int = N_RANDOM, seed: int = RANDOM_SEED) -> pd.DataFrame:
    """Odors x n features with random weights by glomerulus (OPEN_POINTS random_weights)."""
    raise NotImplementedError


def line_view(feature_fit: pd.Series, target: Mapping[str, pd.Series], feature_read: pd.Series,
              read_odors: Sequence[str]) -> Dict[str, pd.Series]:
    """A feature's strength view on a panel's odors: per strength part the line fitted over the fit odors (feature
    against the flies' mean part), applied to the panel's odors and made a multiple of its mean over them."""
    raise NotImplementedError


def feature_nearer(feat: Mapping[str, float], fitted: Mapping[str, float], random: Mapping[str, np.ndarray],
                   spread: float) -> dict:
    """"A feature is nearer" on each half and on both."""
    raise NotImplementedError


def outcome_letters(identity_ok: bool, a_record: Mapping, flies_record: Mapping, rooms: Mapping,
                    nearer: Mapping) -> dict:
    """Each outcome read by itself: (z), (a) to (e)."""
    raise NotImplementedError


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
    code's."""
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
    return lock


def part_step0() -> dict:
    raise NotImplementedError


def part_read() -> dict:
    raise NotImplementedError


def part_a() -> dict:
    raise NotImplementedError


def part_b() -> dict:
    raise NotImplementedError


def part_c() -> dict:
    raise NotImplementedError


def part_d() -> dict:
    raise NotImplementedError


def part_score() -> dict:
    raise NotImplementedError


def part_writeup() -> dict:
    raise NotImplementedError


PARTS: Dict[str, object] = {'lock': make_lock, 'step0': part_step0, 'read': part_read, 'a': part_a, 'b': part_b,
                             'c': part_c, 'd': part_d, 'score': part_score, 'writeup': part_writeup}


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=list(PARTS) + ['all'])
    args = ap.parse_args(argv)
    if args.part == 'all':
        for p in ('step0', 'read', 'a', 'b', 'c', 'd', 'score', 'writeup'):
            PARTS[p]()
        return
    PARTS[args.part]()


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E184, a confirming fit of the per-glomerulus gains to and from APL on megamat's stages: a sensitivity map and ridge
solutions at the sites the screen (E183) names, under strength alone and with the co-response as a constraint, with
controls fitted to odor-permuted flies (a fit; no olfsysm change).

The entry: notes/new_directions_2026-12-14.md in the shared directory, entry 2 (E184), with the Addendum's section C
(the title; design item 0, the launch rule; the free gains; "Requires") and the Second addendum's section C (E's
indicator as a fourth scalar of the structured solution; the sparse solution set beside E's eight; a set's move counts
as a site's move only where the set is specific and the panel clean for it, or where C or R moves as well). Planned by a
Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 11:28; approved by Tom 2026-12-14 about 11:20 and
11:50; code by atlas's Opus code subagent.

Every read is E183's runner's model (experiments/E183_glomerulus_apl_screen.py: its `base_weights`, `arm_weights`
with one raw-score part at the read's site, and `hold_and_run`, which holds both response rates at the base's own
counts) reading a profile file that this module writes in E183's format (glomerulus, score, site) under
results/E184_glomerulus_apl_fit/profiles/, from the read list this module writes (read_list.csv), by claims under
results/E184_glomerulus_apl_fit/claims/; `--part read` is that loop (E183's file is not changed), and the runs are
saved under the list's tags in outputs/E184_glomerulus_apl_fit/read/ and the archive. The loss and its linearization:
- The loss (E136's, the measure in force: strength by odor, E139's `e136`): the megamat stage error of S's mean views
  (real, P1, P2, M1) against half a, each stage's population error in one-fly units, their root mean square over the
  stages. Every population error is a root mean square of weighted entry differences (kcq/population_fit.py's
  `score_rows`), so the loss squared is a weighted sum of squared entry residuals (`entry_weights`); `read_entries`
  reproduces E136's StageLoss exactly (`identity_entries`).
- The map: each free glomerulus at x2 (log-gain ln 2) at the site, on the hemibrain wiring and M1, each read holding both
  response rates at the base's counts (E161's hold, as E183's runner reads); the eight largest at x1/2 too. A glomerulus's
  column of the Jacobian is the change of the wiring's view entries per unit log-gain (the central difference where the
  x1/2 read exists), the mean over the two wirings, taken as every S wiring's change (`build_map`). The co-response's
  gradient likewise (E170's constraint reading at matched response rates, the mean over half a's soma flies).
- The solutions (`solve`): the ridge over the free glomeruli, |s| <= ln 4, its strength chosen by leaving one megamat odor
  out (`choose_lambda`); four scalars on the fixed profiles C, R, the glomerulus's drive over the 27 stimuli megamat
  leaves out and E's indicator (`structured_solution`); a sparse one of at most eight glomeruli by forward selection on
  the leave-one-odor-out loss (`sparse_solution`); the ridge's constrained twin, the co-response's predicted reading held
  under half a's ceiling (`constrained_solution`).
- The controls from the same map: two ridge solutions to odor-permuted flies (E136's control form, its 20 permutations in
  two sets of ten); the ridge's profile with glomerulus labels permuted, two draws; four odor folds, each solved without
  its odors and predicted on them.
- The null round's stop (design item 0): where the ridge's predicted fall on odors left out is under NULL_STOP, nothing
  is simulated and the site is closed.

Parts (CLI `--part`):
- lock (no read): experiments/E184_lock.json and results/E184_glomerulus_apl_fit/lock.json, byte-identical, committed
  before any read;
- launch: design item 0 on E183's wave-1 classes (`launch_rule`), or the mode and sites given (`--mode`, `--sites`),
  recorded in launch.json;
- map: `--stage x2` the one-glomerulus files and read list rows of the launched sites; `--stage half` (once the x2 reads
  are in) the x1/2 files of each site's eight largest;
- read (`--lane <host>-<n> [--stages ...] [--sites ...] [--reverse] [--max-rss-gb G]`): a lane of the read list's
  reads in its order, needing E183's part I (base F) exact; exits 75 above G after a read;
- entries (no simulation): every saved megamat read's entries and constraint reading, cached under entries/, beside
  the lanes;
- status (no simulation): the read list's state by base, site and stage;
- variants (no simulation): variants.csv for the model-output archive's params.csv, one row per archived read;
- identity (reads saved runs, no simulation): `read_entries` against E136's StageLoss on the base's saved S runs;
- solve (no simulation): the sensitivity table, the solutions and the controls of a site (`--site`), solutions.json,
  sensitivity.csv, solutions.csv;
- points: `--stage solutions` each solution's profile at MULTIPLES on S; `--stage controls` the label-permuted draws on T
  and the odor folds on S at the ridge's point; `--stage record` each solution's point on T, the point of record's
  panels and the fitted model;
- score (no simulation): the classes and the outcome of a site's round (`part_score`, `classes_of`, `outcome_of`),
  score_<base>_<site>.json and score_points_<base>_<site>.csv.

Holds (CLAUDE.md, the entry): Pratyush's hemibrain only (the family's wirings, 'first' claws pinned); no olfsysm change;
no input factor; the breadth exponent stays 2; no held-out panel in a loss; at most READ_CAP_BASE reads a base and
READ_CAP in all; a second round or a second base goes to Tom with the first round's result and is not launched before.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E184_glomerulus_apl_fit --part lock
    ./venv/bin/python -u -m experiments.E184_glomerulus_apl_fit --part launch --mode null --sites aplbouton
    ./venv/bin/python -u -m experiments.E184_glomerulus_apl_fit --part map --stage x2
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E184_glomerulus_apl_fit --part read --lane <host>-<n> [--reverse] [--max-rss-gb 20]
    ./venv/bin/python -u -m experiments.E184_glomerulus_apl_fit --part map --stage half   # once the x2 reads are in
    ./venv/bin/python -u -m experiments.E184_glomerulus_apl_fit --part solve --site aplbouton
    ./venv/bin/python -u -m experiments.E184_glomerulus_apl_fit --part points --stage solutions --site aplbouton
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import socket
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E184_glomerulus_apl_fit'
SCRIPT = 'experiments/E184_glomerulus_apl_fit.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E184_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-14 11:28 (entry, Addendum C, Second addendum C)'
ENTRY = ("notes/new_directions_2026-12-14.md, entry 2 (E184) with the Addendum's section C and the Second addendum's "
         "section C; approved by Tom 2026-12-14 about 11:20 and 11:50 (\"launch a more complete fit as necessary to "
         "confirm the fast fixed value checks\")")
PANEL = 'megamat'

# E183's sites (its SITES keys) in plain words
SITES: Dict[str, str] = {
    'aplkc': "APL->KC by the claws' glomeruli (E75's cell form)",
    'aplclaw': 'APL->claw, each claw by its own glomerulus',
    'aplbouton': 'APL->bouton by glomerulus',
    'boutonapl': 'bouton->APL by glomerulus',
    'kcapl': "KC->APL by the claws' glomeruli (the cell form on KC->APL)",
}
NULL_DEFAULT_SITE = 'aplbouton'
# E183's (E171's) base names: F the unrefitted family; A1 the fitted model (E136's A1 at its fitted point, 0.934)
BASE = 'F'
FITTED_BASE = 'A1'
RECORD_PANELS: Tuple[str, ...] = ('validation2', 'mixtures', 'apl16')
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 20.0
# E14's eight (E75's E15_EIGHT): the Second addendum's set E
E_EIGHT: Tuple[str, ...] = ('DM2', 'VM2', 'DM1', 'DM6', 'VM7d', 'DM4', 'VM3', 'VA2')
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
MAP_WIRINGS: Tuple[str, ...] = ('real', 'M1')
MAP_DOSE = 2.0
NEG_DOSE = 0.5
N_NEG = 8
MIN_CLAWS = 20
N_FREE_EXPECTED = 36
S_MAX = float(np.log(4.0))
MULTIPLES: Tuple[float, ...] = (0.5, 1.0, 1.5, 2.0)
BAR = 0.020
IMPROVE_SE = 2.0
NULL_STOP = 0.010
MAX_SITES = 2
SPARSE_MAX = 8
SPARSE_TOL = 0.0005
N_FOLDS = 4
FOLD_SEED = 184
LABEL_SEED = 184
N_LABEL_DRAWS = 2
# E136's 20 permutations (seed 136) in two sets of ten: the two odor-permuted controls
PERM_SETS: Tuple[Tuple[int, ...], ...] = (tuple(range(0, 10)), tuple(range(10, 20)))
# the ridge's strengths, as multiples of the mean squared column norm of the weighted map
LAMBDA_REL: Tuple[float, ...] = (0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0)
READ_CAP_BASE = 600
READ_CAP = 1200
WITHOUT_ODOR = 'aa'
# the co-response's spread at megamat's somata (error in one-fly units; E183's table)
CO_SPREAD = 0.64
# the bars E183 quotes for megamat's stages (printed beside E136's spreads, which the classes use)
STAGE_BARS_E183: Dict[str, float] = {'pn_dendrite': 0.045, 'pn_bouton': 0.015, 'kc_claw': 0.017,
                                     'kc_soma': 0.057}
# the structured solution's profiles: C and R from E183's profiles, the drive and E's indicator from here
STRUCT_PROFILES: Tuple[str, ...] = ('C', 'R', 'drive', 'E')
# the sets and profiles of E183's wave 1, and whether megamat is clean for them (the Second addendum's table A)
MEGAMAT_CLEAN: Dict[str, str] = {'E': 'not clean', 'C': 'where chosen', 'R': 'where chosen', 'Cv': 'clean',
                                 'D_megamat': 'clean', 'B': 'not fitted', 'P': 'control', 'X8a': 'control',
                                 'X8b': 'control'}
SOLUTIONS: Tuple[str, ...] = ('ridge', 'structured', 'sparse', 'constrained')
STRENGTH_SOLUTIONS: Tuple[str, ...] = ('ridge', 'structured', 'sparse')
PERM_CONTROLS: Tuple[str, ...] = ('permA', 'permB')
IDENTITY_TOL = 1e-9

DEFINITIONS: Dict[str, str] = {
    'sites': ("those E183 leaves open, at most two (the two with the largest fall on T), by design item 0 "
              "(`launch_rule`); 'confirm a null': one site, the one whose R arm has the lowest megamat stage error on "
              "T, or APL->bouton if R is not read"),
    'bases': ("the unrefitted family (E183's F); a context that E183's step 2 leaves open only on Tom's word with the "
              "first result"),
    'launch': ("design item 0, on E183's wave-1 score (score_arms.csv): 'confirm a move' at each site with a test arm "
               "of the family that moves strength or the co-response and is specific (its controls read), at most "
               "two, the lowest megamat stage error on T first; a set's move (E, D_megamat) counts only where the "
               "set is specific (against X8) and megamat is clean for it (the Second addendum's table A: D clean, E "
               "not), or where C or R moves at the site as well; otherwise 'confirm a null' at the site whose R arm "
               "has the lowest stage error on T, or APL->bouton; the replacement of the breadth weighting is not "
               "fitted"),
    'free': ("one log-gain per site for each of the 36 glomeruli with 20 or more claws on the hemibrain wiring and ORN "
             "data in the lab's input, within ±ln 4; the other glomeruli stay at 1; nothing else is freed; the breadth "
             "exponent stays 2"),
    'loss': ("E136's megamat stage error on strength by odor (E139's measure) on S's mean views against half a, plus a "
             "ridge on the squared log-gains"),
    'ridge_strength': ("chosen by leaving one megamat odor out inside the fit, over LAMBDA_REL times the mean squared "
                       "column norm of the weighted map"),
    'constraint': ("E170's: the co-response at megamat's somata at matched response rates (the mean over S of the mean "
                   "over half a's two soma flies), held under half a's ceiling (2.2202, unit 0.168); where no point in "
                   "the box meets it, the twin minimizes E170's constrained loss (the loss plus the excess in one-fly "
                   "units) and is marked not met"),
    'map': ("each free glomerulus at x2 at each open site, megamat, on the hemibrain wiring and M1, both rates held at "
            "the base's counts; the eight largest a site (by the norm of their x2 column of the weighted map) at x1/2 "
            "too; a column is the change of the entries per unit log-gain, the central difference where x1/2 is read, "
            "the mean over the two wirings, taken as each S wiring's change"),
    'structured': ("four scalars a site on fixed profiles: C and R (E183's profiles files), the glomerulus's drive (its "
                   "mean ORN response over the 27 stimuli megamat leaves out, E170's `drive_keep`, z-scored over the "
                   "free glomeruli) and E's indicator (1 on E's eight, 0 elsewhere); |s| <= ln 4 on every glomerulus; "
                   "a profile not on hand is left out and named"),
    'sparse': ("at most eight glomeruli, added one at a time by the lowest leave-one-odor-out loss at no ridge, while "
               "it falls by SPARSE_TOL or more; reported beside E's eight (how many are among them)"),
    'perm_controls': ("two ridge solutions against half a with odor labels permuted, E136's control form (the mean of "
                      "the squared residuals over its permutations) on its 20 permutations (seed 136) taken in two sets "
                      "of ten; simulated as the solutions are; their fall read on T against half b with the labels as "
                      "recorded"),
    'label_controls': "the ridge's profile with its scores permuted among the free glomeruli, two draws (seed 184)",
    'odor_folds': ("megamat's odors in four folds (seed 184, sizes 5, 4, 4, 4); each fold's ridge fitted without its "
                   "odors' entries (its strength chosen inside by leaving one of its own odors out), predicted and read "
                   "on them; they keep at least half of the fall where fitted when the pooled fall on the folds' "
                   "entries is at least half the ridge's fall on the same entries"),
    'points': ("each solution at 0.5, 1, 1.5 and 2 times its scores on S; its point the multiple with the lowest loss "
               "with both rates held on all four wirings (a control's against its own permuted flies)"),
    'point_of_record': ("the strength solutions' (ridge, structured, sparse) point with the lowest loss on S against "
                        "half a; read on T, then validation2, the mixtures and the APL16 input on eight wirings, then at "
                        "the fitted model on T; every solution's point is read on T beside"),
    'null_stop': ("'confirm a null': if the ridge's predicted fall on odors left out (the loss at the base minus the "
                  "loss rebuilt from each odor's entries predicted by the ridge fitted without it) is under 0.010, "
                  "nothing is simulated and the site is closed; otherwise the round goes on as 'confirm a move'"),
    'budget': "at most 600 reads a base and 1,200 in all; one round; a second round or base goes to Tom first",
}
CLASSES: Dict[str, str] = {
    'improves_and_holds': ("megamat's stage error on T against half b falls by more than 0.020 and twice its standard "
                           "error (E136's: the larger of half the family's spread and the SD of the per-wiring changes "
                           "over 2); no megamat stage and no held-out panel worse beyond its bar; the odor folds keep at "
                           "least half of the fall where fitted; the fall larger than each control's where it was not "
                           "fitted by more than the bar; every band kept"),
    'megamat_only': "the first clause without one of the others; the note names which",
    'aas_alone': "the fall is inside the bar with aa's entry left out (its term out of each stage's error, the number of odors kept)",
    'co_cost': "strength at the co-response's cost: the co-response's excess rises by more than its spread (0.64)",
}
OUTCOMES: Dict[str, str] = {
    'z': 'an identity fails',
    'a': ("a profile improves and holds: to Tom and Yang as a candidate, with its gains against the counted APL synapses "
          "per bouton by glomerulus in the hemibrain and the male CNS"),
    'b': 'megamat only: enough gains fit a panel, and they do not transfer; not re-incorporated',
    'c': "aa's alone: a lead on aa's glomeruli, not a gain of the model",
    'd': 'no fall beyond the bar where fitted: static gains to and from APL by glomerulus are closed at these sites',
    'e': "beside: the constrained twin lowers the co-response's excess below the base's at no cost on strength",
    'null_closed': "the null round's stop: the ridge's predicted fall on odors left out under 0.010; the site is closed",
}
CHANCES: Dict[str, str] = {'z': '1 in 20', 'a': '1 in 8', 'b': '7 in 20', 'c': '3 in 20', 'd': '13 in 40',
                           'e': '1 in 4'}
NAMED_HARD_TO_DEFEND: Tuple[str, ...] = (
    'any gain outside the counted range between glomeruli',
    'any profile with no measured correlate (a correlation under 0.5 with counted APL synapses per bouton in both brains)',
)

# the places where the entry is silent and this code chose (Tom asked for speed: each is a stated choice)
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='s_wirings_from_map', point="how two mapped wirings stand for S's four in S's mean views",
         chosen="the Jacobian of the mean over real and M1 is taken as every S wiring's change, so S's mean views "
                "change by it; the base's mean views are the four S wirings' saved runs",
         why="the entry maps on the hemibrain wiring and M1 and fits E136's loss on S's mean views"),
    dict(id='linearization', point='what is linear in the linear solutions',
         chosen="the entries of the views (strength by odor per stage and part), not the errors: the loss squared is "
                "then quadratic in the scores (Gauss-Newton), so the ridge is a bounded linear least squares",
         why="exact for the error's form (`score_rows`); the errors' own linearization would be cruder"),
    dict(id='central_difference', point='the x1/2 reads in the map',
         chosen="the column of a glomerulus read at both x2 and x1/2 is their central difference; the curvature is "
                "written beside; the eight largest by the norm of the x2 column of the weighted map",
         why="E75's eight a site at x1/2, chosen by the size of the x2 change"),
    dict(id='lambda_grid', point="the ridge's strengths",
         chosen="0, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30 times the mean squared column norm of the weighted map",
         why="scale-free, so the same grid serves every site and control"),
    dict(id='loo_pooling', point='the leave-one-odor-out loss',
         chosen="the root of the sum over the 17 odors of the squared residuals of each odor's entries predicted by "
                "the fit without that odor's entries (an entry of several odors counted once in all); the "
                "predicted fall on odors left out is the base's loss minus it",
         why="in the loss's own units, comparable with the bar and the stop's 0.010"),
    dict(id='perm_controls', point="'two solutions to odor-permuted flies'",
         chosen="E136's control form (the mean over permutations of the squared residuals) on its 20 permutations, "
                "seed 136, in two sets of ten",
         why="E136's and E170's control form, two independent draws of it"),
    dict(id='label_controls', point='where the label-permuted draws are read',
         chosen="at the ridge's point multiple, on T against half b (8 reads), with their linear prediction on S beside",
         why="the class compares falls where not fitted"),
    dict(id='folds_read', point="where the odor folds are read",
         chosen="each fold's solution at the ridge's point multiple on S against half a (16 reads), its fall on its "
                "own odors' entries against the ridge's on the same entries",
         why="'keep at least half of the fall where fitted'"),
    dict(id='point_of_record', point='which solution is the point of record',
         chosen="the lowest loss on S against half a among the strength solutions' points; every solution's point is "
                "read on T beside (16 reads); the panels at the point of record only",
         why="chosen where fitted, tested where not; the twin's class is beside (e)"),
    dict(id='holds', point="a read's hold",
         chosen="met where neither factor ended at its bracket's bound (E161's hold as E171's reads record it); a map "
                "read with a failed hold sets its glomerulus's column at the site to 0 and is named",
         why="E161's rule for failed holds"),
    dict(id='lock_sparse_e', point="'The lock reports how many of the sparse solution's glomeruli are among E's'",
         chosen="the lock fixes the report; the count is in solutions.json and the score (the lock is written before "
                "any read, so it cannot hold a fitted set)",
         why='the Second addendum, read with the lock-first rule'),
    dict(id='fall_without_T', point='a fall beyond the bar where fitted that does not reach the first clause on T',
         chosen="reads (b), megamat only, with the first clause on T named as what failed",
         why="'megamat only' is the improvement that does not transfer; (d) is no fall where fitted"),
    dict(id='spreads', point="the bars of the stages and panels",
         chosen="E136's: the SD over the family's eight wirings against half b; the four bars E183 quotes (0.045, "
                "0.015, 0.017, 0.057) are printed beside",
         why="E136's classes, which E183 reads"),
    dict(id='reads_through_e183', point="'the map is E183's runner with one-glomerulus profile files'",
         chosen="E184's read part calls E183's own base_weights, arm_weights (one raw part at the read's site) and "
                "hold_and_run, with E184's profiles, tags, claims and folders; E183's file is not changed, and its "
                "part I (base F on P3) is the identity the reads stand on",
         why="E183's runner reads only its locked arms and profiles; this needs no hook in it"),
    dict(id='fitted_model', point="'the fitted model' (0.934) as a base",
         chosen="E171's base A1 (E136's A1 at its fitted point under strength by odor), read on T at the point of "
                "record's multiple, its hold from A1's own runs; E171's identity of record stands for it",
         why="E171 and E183 read 'the fitted model' so"),
    dict(id='panels_read', point="the point of record's panels",
         chosen="validation2, the mixtures and the APL16 input on the eight wirings, each held at its base run's own "
                "counts on that panel (E171's start_of); scored by E136's score_panels and apl16_rows against the "
                "family's, a panel worse beyond the SD of the family's eight wirings",
         why="E136's 'holds' and E171's reads of the same panels"),
    dict(id='folds_point', point='which point the odor folds stand for',
         chosen="the folds are the ridge's (the entry's 'four odor folds'); their share of the ridge's fall on S is "
                "the class's 'keep at least half' whichever solution is the point of record",
         why='one set of folds a site, read at the ridge\'s point'),
    dict(id='structured_scale', point="the structured solution's profiles",
         chosen="C and R as E183 writes them, the drive z-scored over the free glomeruli, E's indicator 0/1; no ridge "
                "on the four scalars",
         why="four scalars on 17 odors need none; the scalars absorb each profile's scale"),
)


# ---------------------------------------------------------------------------
# folders and small helpers

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E184_glomerulus_apl_fit/ (created)."""
    d = DIRS['results'] if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def profiles_dir() -> Path:
    """results/E184_glomerulus_apl_fit/profiles/ (created): the profile files E183's runner reads (`load_profile`'s
    root)."""
    d = out_dir() / 'profiles'
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """Where the reads' runs are saved and looked for: outputs/E184_glomerulus_apl_fit/read/ and the archive's
    data/model_outputs/E184_glomerulus_apl_fit/read/."""
    if 'local' in DIRS:
        return [DIRS['local'] / 'read']
    return [H.outputs_dir(EXPERIMENT) / 'read', H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT / 'read']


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
    if isinstance(x, np.ndarray):
        return [_jsonable(v) for v in x.tolist()]
    if isinstance(x, (np.floating, float)):
        v = float(x)
        return v if np.isfinite(v) else None
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def _dumps(obj) -> str:
    return json.dumps(_jsonable(obj), indent=1, sort_keys=False) + '\n'


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(_dumps(obj))
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _commits() -> dict:
    try:
        return dict(H.code_commits())
    except Exception as e:      # provenance is recorded, not required, in no-simulation parts
        return dict(code_commits_error=f'{type(e).__name__}: {e}')


def mult_label(m: float) -> str:
    """A multiple as an ASCII file-name label: 0.5 -> '0p5', 1 -> '1', 1.5 -> '1p5'."""
    return f'{float(m):g}'.replace('.', 'p')


@contextlib.contextmanager
def _e136() -> Iterator[object]:
    """E136's module with its measure set to E139's (strength by odor alone), restored after."""
    from experiments import E139_normalization_ladder as E139
    with E139.e136() as F:
        yield F


# ---------------------------------------------------------------------------
# the free glomeruli and the fixed profiles

def claws_per_glomerulus(wiring: str = 'real') -> pd.Series:
    """Claws per glomerulus on a wiring (E83's claw x bouton matrix, E75's `claw_glomeruli`)."""
    from experiments import E75_glomerulus_apl_profile as E75
    from experiments import E83_cross_wiring_fit as E83
    W = E83.wiring_parts(wiring)['W']
    return E75.claw_glomeruli(W).value_counts().sort_index()


def input_glomeruli() -> List[str]:
    """The glomeruli with ORN data in the lab's input: those of the odors on hand (E161's `on_hand`, the 55 stimuli)
    with a finite, nonzero response to at least one stimulus."""
    from experiments import E161_kc_specific_gains as E161
    X, _ = E161.on_hand()
    g = X.index.get_level_values('glomerulus') if 'glomerulus' in X.index.names else X.index
    v = X.to_numpy(dtype=float)
    ok = (np.isfinite(v) & (v != 0)).any(axis=1)
    return sorted(str(x) for x, k in zip(g, ok) if k)


def select_free(claws: pd.Series, with_input: Sequence[str], min_claws: int = MIN_CLAWS) -> List[str]:
    """The glomeruli with `min_claws` or more claws and ORN data, sorted."""
    have = set(str(x) for x in with_input)
    return sorted(str(g) for g, n in claws.items() if int(n) >= int(min_claws) and str(g) in have)


def free_glomeruli(wiring: str = 'real') -> List[str]:
    """The free gains' glomeruli: those with MIN_CLAWS or more claws on the hemibrain wiring and ORN data in the lab's
    input, sorted (the lock's list is of record once written)."""
    lk = _read_json(LOCK_COPY) if 'results' not in DIRS else _read_json(lock_path())
    if lk.get('free_glomeruli'):
        return list(lk['free_glomeruli'])
    return select_free(claws_per_glomerulus(wiring), input_glomeruli())


def glomerulus_drive() -> pd.Series:
    """Each glomerulus's mean ORN response over the stimuli on hand that megamat's read leaves out (E170's
    `drive_keep('megamat')`, 27 stimuli); cached in results/.../drive_megamat.csv."""
    cache = out_dir() / 'drive_megamat.csv'
    if cache.exists():
        d = pd.read_csv(cache)
        return pd.Series(d['drive'].to_numpy(dtype=float), index=d['glomerulus'].astype(str), name='drive')
    from experiments import E161_kc_specific_gains as E161
    from experiments import E170_calyx_gains_fit as E170
    X, st = E161.on_hand()
    keys = st['key'].astype(str).tolist()
    keep = set(str(k) for k in E170.drive_keep(PANEL))
    cols = [c for c, k in zip(X.columns, keys) if k in keep]
    if len(cols) != len(keep):
        raise RuntimeError(f'the drive keeps {len(keep)} stimuli, {len(cols)} found in the input')
    g = X.index.get_level_values('glomerulus') if 'glomerulus' in X.index.names else X.index
    out = pd.Series(X[cols].to_numpy(dtype=float).mean(axis=1), index=[str(x) for x in g], name='drive')
    pd.DataFrame(dict(glomerulus=out.index, drive=out.to_numpy())).to_csv(cache, index=False)
    return out


def zscore(x: pd.Series) -> pd.Series:
    v = x.to_numpy(dtype=float)
    sd = float(np.std(v))
    return pd.Series((v - v.mean()) / sd if sd > 0 else np.zeros(len(v)), index=x.index, name=x.name)


def structured_profiles(free: Sequence[str], c: Optional[pd.Series], r: Optional[pd.Series],
                        drive: Optional[pd.Series]) -> pd.DataFrame:
    """The structured solution's fixed profiles on the free glomeruli (columns of STRUCT_PROFILES that are on hand; a
    glomerulus a profile does not list scores 0): C and R as given, the drive z-scored over the free glomeruli, E's
    indicator."""
    free = list(free)
    cols = {}
    if c is not None:
        cols['C'] = c.reindex(free).fillna(0.0).astype(float)
    if r is not None:
        cols['R'] = r.reindex(free).fillna(0.0).astype(float)
    if drive is not None:
        cols['drive'] = zscore(drive.reindex(free).astype(float))
    cols['E'] = pd.Series([1.0 if g in E_EIGHT else 0.0 for g in free], index=free)
    return pd.DataFrame(cols, index=free)[[k for k in STRUCT_PROFILES if k in cols]]


def e183_profile(name: str) -> Optional[pd.Series]:
    """A profile of E183's (its profiles/<name>.csv by E183's `load_profile`), None if not written yet."""
    from experiments import E183_glomerulus_apl_screen as E183
    try:
        return E183.load_profile(name)
    except FileNotFoundError:
        return None


# ---------------------------------------------------------------------------
# the entries of the loss (E136's StageLoss, written as weighted squared entry differences)

@dataclass
class Entries:
    """The loss's entries of a set of runs read against one half's references.

    Attributes:
        frame: one row per (stage, part, entry): 'view', 'odors' (the megamat odors the entry belongs to, '|'-joined;
            '' for none), 'mean' (the reference's mean), 'unit' (the part's one-fly unit), 'n_views' (the stage's
            views in its error), 'n_parts' (the view's parts) and one value column per run (wiring or read).
        stages: the stages, in the loss's order.
        perm_means: per permutation index, the permuted references' means (aligned to `frame`), or {}.
    """
    frame: pd.DataFrame
    stages: Tuple[str, ...]
    perm_means: Dict[int, np.ndarray] = field(default_factory=dict)

    def odors_of(self) -> List[Tuple[str, ...]]:
        return [tuple(x for x in str(s).split('|') if x) for s in self.frame['odors']]


def entry_odors(part: str, entry: str) -> str:
    """The odors an entry belongs to, '|'-joined: a strength entry its odor, a sharing entry its pair's two, a breadth
    or matrix entry none (the matrix's 'glomerulus|odor' gives its odor)."""
    from kcq import population_fit as P
    view = part.split('/')[0]
    if view == 'strength':
        return str(entry)
    if view == 'sharing':
        return str(entry)
    if view == P.NAMED_VIEW:
        return str(entry).split(P.PAIR_SEP, 1)[1] if P.PAIR_SEP in str(entry) else ''
    return ''


def stage_view_counts(parts: Sequence[str], with_matrix: bool) -> Tuple[Dict[str, int], int]:
    """Per view of a stage's parts, its number of parts, and the number of views in the stage's error ('error': the
    three views present; 'error_with_matrix': with the matrix view)."""
    from kcq import population_fit as P
    views: Dict[str, int] = {}
    for p in parts:
        v = p.split('/')[0]
        if v == P.NAMED_VIEW and not with_matrix:
            continue
        views[v] = views.get(v, 0) + 1
    return views, len(views)


def entry_weights(E: Entries, values: np.ndarray, mean: Optional[np.ndarray] = None) -> np.ndarray:
    """Each entry's weight for a column of values, such that the loss squared (the mean over the stages of each
    stage's error squared) is the sum of (weight x (value - mean)) squared: 1 / sqrt(n_stages n_views n_parts n_ok
    unit^2), with n_ok the part's entries defined on both sides; 0 where undefined or outside the error."""
    f = E.frame
    m = f['mean'].to_numpy(dtype=float) if mean is None else np.asarray(mean, dtype=float)
    d = np.asarray(values, dtype=float) - m
    ok = np.isfinite(d) & (f['n_parts'].to_numpy(dtype=float) > 0)
    w = np.zeros(len(f))
    keys = list(zip(f.index.get_level_values('stage'), f.index.get_level_values('part')))
    groups: Dict[Tuple[str, str], List[int]] = {}
    for i, k in enumerate(keys):
        groups.setdefault(k, []).append(i)
    n_st = len(E.stages)
    for k, idx in groups.items():
        idx = np.asarray(idx)
        n_ok = int(ok[idx].sum())
        if n_ok == 0:
            continue
        row = f.iloc[idx[0]]
        if float(row['n_parts']) <= 0:
            continue
        den = n_st * float(row['n_views']) * float(row['n_parts']) * n_ok * float(row['unit']) ** 2
        w[idx[ok[idx]]] = 1.0 / np.sqrt(den)
    return w


def residuals(E: Entries, values: np.ndarray, mean: Optional[np.ndarray] = None,
              weights: Optional[np.ndarray] = None) -> np.ndarray:
    """The weighted residuals of a column of values (0 where undefined): the loss is the root of their sum of squares."""
    m = E.frame['mean'].to_numpy(dtype=float) if mean is None else np.asarray(mean, dtype=float)
    w = entry_weights(E, values, m) if weights is None else np.asarray(weights, dtype=float)
    d = np.asarray(values, dtype=float) - m
    return np.where(w > 0, w * np.where(np.isfinite(d), d, 0.0), 0.0)


def errors_of(E: Entries, r: np.ndarray, drop_odors: Sequence[str] = ()) -> Dict[str, float]:
    """The loss ('stage_error') and each stage's error ('<stage>_error') of weighted residuals `r`; `drop_odors` take
    their entries' terms out (the number of entries kept: E138's form)."""
    r = np.asarray(r, dtype=float).copy()
    if drop_odors:
        drop = set(drop_odors)
        hit = np.array([bool(set(o) & drop) for o in E.odors_of()])
        r[hit] = 0.0
    st = np.asarray(E.frame.index.get_level_values('stage'))
    n = len(E.stages)
    out = {f'{s}_error': float(np.sqrt(n * np.sum(r[st == s] ** 2))) for s in E.stages}
    out['stage_error'] = float(np.sqrt(np.sum(r ** 2)))
    return out


def s_mean(E: Entries, columns: Sequence[str]) -> np.ndarray:
    """The wirings' mean views (hal's `mean_views`: the NaN-aware mean over `columns`)."""
    A = E.frame[list(columns)].to_numpy(dtype=float)
    fin = np.isfinite(A)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(fin.any(axis=1), np.where(fin, A, 0.0).sum(axis=1) / fin.sum(axis=1), np.nan)


_FLIES: Dict[tuple, object] = {}


def _flies(F, half: Optional[str], stages: Sequence[str], perm_idx: Sequence[int] = ()):
    """E136's `Flies` of a half on the stages (with E136's permutations where `perm_idx` is given), cached."""
    key = (half, tuple(stages), bool(perm_idx))
    if key not in _FLIES:
        from data_prep import stage_population_data as D
        perms = F.permutations(list(D.panel_odors(PANEL))) if perm_idx else None
        _FLIES[key] = F.Flies(half, stages, perms=perms)
    return _FLIES[key]


def loss_stages(F) -> Tuple[str, ...]:
    """E136's readable stages (the loss's)."""
    return tuple(F.readable_stages())


def read_entries(runs: Mapping[str, object], half: Optional[str] = 'fit', perms: bool = False,
                 stages: Optional[Sequence[str]] = None) -> Entries:
    """The loss's entries of `runs` ({column name: a megamat run}; a column is a wiring of a set or one read, whose
    wiring is the run's own) read as E136's StageLoss reads them (atlas's `read_run` with `half`'s flies, each run at its
    wiring's seed index) against `half`'s references (E136's `Flies`, in all flies' units); with `perms`, the means of
    E136's 20 permuted references beside."""
    from kcq import population_fit as P
    from kcq import stage_readings as R
    with _e136() as F:
        lock = R.require_lock()
        stages = tuple(stages) if stages is not None else loss_stages(F)
        flies = _flies(F, half, stages, range(F.N_PERMS) if perms else ())
        rows, values, pm = [], {c: [] for c in runs}, {}
        reads = {}
        for c, run in runs.items():
            w = str(getattr(run, 'wiring', None) or c)
            reads[c] = R.read_run(run, stages=stages, lock=lock, flies=flies.cache, seed_index=F.seed_index(w))
        for st in stages:
            key = (st, F.PANEL, 'on')
            pops = {c: reads[c].populations[key] for c in runs}
            odors = list(next(iter(pops.values())).values.columns)
            ref = flies.reference(st, odors)
            col = F.error_column(st, flies.views)
            counts, n_views = stage_view_counts(list(ref.mean), col == 'error_with_matrix')
            views = {c: P.reference_views(p, ref) for c, p in pops.items()}
            arrays = P.stack_views(list(views.values()), ref)
            for part, m in ref.mean.items():
                v = part.split('/')[0]
                n_parts = counts.get(v, 0)
                for j, e in enumerate(m.index):
                    rows.append(dict(stage=st, part=part, entry=str(e), view=v, odors=entry_odors(part, str(e)),
                                     mean=float(m.iloc[j]), unit=float(ref.one_fly[part]), n_views=n_views,
                                     n_parts=n_parts))
                for i, c in enumerate(runs):
                    values[c].extend(arrays[part][i].tolist())
                if perms:
                    for k in range(len(flies.perms)):
                        rk = flies.reference(st, odors, k)
                        if abs(float(rk.one_fly[part]) - float(ref.one_fly[part])) > 1e-9 * abs(float(ref.one_fly[part])):
                            raise RuntimeError(f'{st} {part}: a permuted reference has another one-fly unit')
                        pm.setdefault(k, []).extend(rk.mean[part].reindex(m.index).to_numpy(dtype=float).tolist())
        frame = pd.DataFrame(rows).set_index(['stage', 'part', 'entry'])
        for c in runs:
            frame[c] = np.asarray(values[c], dtype=float)
        return Entries(frame=frame, stages=stages, perm_means={k: np.asarray(v) for k, v in pm.items()})


def identity_entries(runs: Mapping[str, object], half: str = 'fit') -> dict:
    """The entries against E136's StageLoss on the same runs (a set of wirings): the loss and every stage's error of
    the wirings' mean views, and each wiring's own; the largest absolute difference (must be under IDENTITY_TOL)."""
    from kcq import stage_readings as R
    E = read_entries(runs, half)
    with _e136() as F:
        sl = F.StageLoss(E.stages, _flies(F, half, E.stages), R.require_lock())(runs)
    v = s_mean(E, list(runs))
    mine = errors_of(E, residuals(E, v))
    diffs = {k: abs(mine[k] - float(sl[k])) for k in mine}
    for w in runs:
        ew = errors_of(E, residuals(E, E.frame[w].to_numpy(dtype=float)))
        diffs[f'stage_error_{w}'] = abs(ew['stage_error'] - float(sl[f'stage_error_{w}']))
        for s in E.stages:
            diffs[f'{s}_error_{w}'] = abs(ew[f'{s}_error'] - float(sl[f'{s}_error_{w}']))
    worst = max(diffs.values())
    return dict(half=half, wirings=list(runs), loss_entries=mine['stage_error'], loss_e136=float(sl['stage_error']),
                max_abs_diff=worst, exact=bool(worst < IDENTITY_TOL), diffs=diffs)


# ---------------------------------------------------------------------------
# the linear map and its solutions (pure: the tests plant maps)

@dataclass
class LinearMap:
    """A site's linearization at a base.

    Attributes:
        site, base: the site (SITES) and the base.
        glomeruli: the free glomeruli (the columns of A).
        r0: the base's weighted residuals of S's mean views against half a (entries); the loss is |r0 + A s|.
        A: the weighted Jacobian of S's mean views per unit log-gain (entries x glomeruli).
        stage: each entry's stage; odors: each entry's odors (tuples); stages: the loss's stages.
        co0, g: the co-response's reading at the base (the mean over S) and its gradient per unit log-gain.
        ceiling, unit: half a's ceiling of the co-response and its one-fly unit.
        r0_perm: per permutation index, the base's weighted residuals against that permutation's references.
        excluded: glomeruli whose column was set to 0 (a failed hold), with why.
    """
    site: str
    base: str
    glomeruli: List[str]
    r0: np.ndarray
    A: np.ndarray
    stage: np.ndarray
    odors: List[Tuple[str, ...]]
    stages: Tuple[str, ...]
    co0: float = float('nan')
    g: Optional[np.ndarray] = None
    ceiling: float = float('nan')
    unit: float = float('nan')
    r0_perm: Dict[int, np.ndarray] = field(default_factory=dict)
    excluded: Dict[str, str] = field(default_factory=dict)

    @property
    def k(self) -> int:
        return len(self.glomeruli)


def predicted_loss(r0: np.ndarray, A: np.ndarray, s: np.ndarray, rows: Optional[np.ndarray] = None) -> float:
    """The linear prediction of the loss at scores `s` (over the entries of `rows`, all by default)."""
    r = r0 + A @ s
    if rows is not None:
        r = r[rows]
    return float(np.sqrt(np.sum(r ** 2)))


def predicted_errors(M: LinearMap, s: np.ndarray, drop_odors: Sequence[str] = ()) -> Dict[str, float]:
    """The predicted loss and each stage's error at scores `s` (`drop_odors` as `errors_of`)."""
    r = M.r0 + M.A @ s
    if drop_odors:
        drop = set(drop_odors)
        r = np.where(np.array([bool(set(o) & drop) for o in M.odors]), 0.0, r)
    n = len(M.stages)
    out = {f'{st}_error': float(np.sqrt(n * np.sum(r[M.stage == st] ** 2))) for st in M.stages}
    out['stage_error'] = float(np.sqrt(np.sum(r ** 2)))
    return out


def predicted_co(M: LinearMap, s: np.ndarray) -> Tuple[float, float]:
    """The co-response's predicted reading at `s` and its excess over the ceiling in one-fly units (0 inside)."""
    if M.g is None or not np.isfinite(M.co0):
        return float('nan'), float('nan')
    co = float(M.co0 + M.g @ s)
    return co, float(max(0.0, (co - M.ceiling) / M.unit))


def lambda_grid(A: np.ndarray) -> List[float]:
    """The ridge's strengths: LAMBDA_REL times the mean squared column norm of the weighted map."""
    tau = float(np.mean(np.sum(A ** 2, axis=0))) if A.size else 0.0
    return [float(c * tau) for c in LAMBDA_REL]


def ridge(A: np.ndarray, r0: np.ndarray, lam: float, s_max: float = S_MAX) -> np.ndarray:
    """The scores minimizing |r0 + A s|^2 + lam |s|^2 with |s_g| <= s_max (scipy's bounded linear least squares)."""
    from scipy.optimize import lsq_linear
    k = A.shape[1]
    if k == 0:
        return np.zeros(0)
    if lam > 0:
        AA = np.vstack([A, np.sqrt(lam) * np.eye(k)])
        b = np.concatenate([-r0, np.zeros(k)])
    else:
        AA, b = A, -r0
    return lsq_linear(AA, b, bounds=(-s_max, s_max), method='bvls' if k <= 80 else 'trf').x


def odor_masks(odors_of: Sequence[Tuple[str, ...]], odors: Sequence[str]) -> Dict[str, np.ndarray]:
    """Per odor, the entries that belong to it."""
    return {o: np.array([o in t for t in odors_of]) for o in odors}


def panel_odors_of(odors_of: Sequence[Tuple[str, ...]]) -> List[str]:
    """The odors the entries belong to, in their first order."""
    return list(dict.fromkeys(o for t in odors_of for o in t))


def loo_loss(A: np.ndarray, R0: np.ndarray, odors_of: Sequence[Tuple[str, ...]], lam: float,
             odors: Optional[Sequence[str]] = None, rows: Optional[np.ndarray] = None) -> float:
    """The leave-one-odor-out loss: for each odor, the ridge fitted on the entries without it (on the mean of the
    targets `R0`, targets x entries, so that a control's fit is E136's mean over permutations), its residuals on the
    odor's entries; the root of their sum of squares (the mean over the targets; an entry of several odors weighted by
    1 / their number), plus the entries of no odor at the base. `rows` restricts everything to some entries."""
    R0 = np.atleast_2d(R0)
    n = R0.shape[1]
    rows = np.ones(n, dtype=bool) if rows is None else np.asarray(rows, dtype=bool)
    od = [odors_of[i] for i in range(n)]
    odors = panel_odors_of([od[i] for i in np.flatnonzero(rows)]) if odors is None else list(odors)
    masks = odor_masks(od, odors)
    nown = np.array([max(1, sum(o in odors for o in t)) for t in od], dtype=float)
    covered = np.zeros(n, dtype=bool)
    total = 0.0
    rbar = R0.mean(axis=0)
    for o in odors:
        held = masks[o] & rows
        if not held.any():
            continue
        fit = rows & ~masks[o]
        s = ridge(A[fit], rbar[fit], lam)
        pred = R0[:, held] + (A[held] @ s)[None, :]
        total += float(np.mean(np.sum(pred ** 2 / nown[held][None, :], axis=1)))
        covered |= held
    rest = rows & ~covered
    total += float(np.mean(np.sum(R0[:, rest] ** 2, axis=1)))
    return float(np.sqrt(total))


def base_loss(R0: np.ndarray, rows: Optional[np.ndarray] = None) -> float:
    """The root of the mean over targets of the sum of squared residuals (over `rows`)."""
    R0 = np.atleast_2d(R0)
    if rows is not None:
        R0 = R0[:, np.asarray(rows, dtype=bool)]
    return float(np.sqrt(np.mean(np.sum(R0 ** 2, axis=1))))


def choose_lambda(A: np.ndarray, R0: np.ndarray, odors_of: Sequence[Tuple[str, ...]],
                  rows: Optional[np.ndarray] = None, odors: Optional[Sequence[str]] = None) -> Tuple[float, pd.DataFrame]:
    """The ridge's strength with the lowest leave-one-odor-out loss (`loo_loss`), the lowest on a tie; and the table."""
    grid = lambda_grid(A if rows is None else A[np.asarray(rows, dtype=bool)])
    tab = pd.DataFrame([dict(rel=c, lam=lam, loo_loss=loo_loss(A, R0, odors_of, lam, odors=odors, rows=rows))
                        for c, lam in zip(LAMBDA_REL, grid)])
    best = tab.loc[tab['loo_loss'].idxmin()]
    return float(best['lam']), tab


def ridge_solution(M: LinearMap, R0: Optional[np.ndarray] = None, rows: Optional[np.ndarray] = None,
                   odors: Optional[Sequence[str]] = None) -> dict:
    """The ridge over the free glomeruli against targets `R0` (default the base's residuals against half a), on the
    entries of `rows`, its strength by leaving one odor out: scores, strength, the predicted loss where fitted, the
    leave-one-odor-out loss and the predicted fall on odors left out."""
    R0 = np.atleast_2d(M.r0 if R0 is None else R0)
    lam, tab = choose_lambda(M.A, R0, M.odors, rows=rows, odors=odors)
    fit = np.ones(len(M.r0), dtype=bool) if rows is None else np.asarray(rows, dtype=bool)
    s = ridge(M.A[fit], R0.mean(axis=0)[fit], lam)
    l0 = base_loss(R0, fit)
    loo = float(tab.loc[tab['lam'] == lam, 'loo_loss'].iloc[0])
    pred = float(np.sqrt(np.mean(np.sum((R0[:, fit] + (M.A[fit] @ s)[None, :]) ** 2, axis=1))))
    return dict(scores=s, lam=lam, lam_rel=float(tab.loc[tab['lam'] == lam, 'rel'].iloc[0]), loss0=l0,
                loss_pred=pred, fall_pred=l0 - pred, loo_loss=loo, fall_loo=l0 - loo,
                n_at_bound=int((np.abs(s) >= S_MAX - 1e-9).sum()), lambda_table=tab.to_dict('records'))


def _bounded_profile_lsq(B: np.ndarray, r0: np.ndarray, P: np.ndarray, s_max: float = S_MAX) -> np.ndarray:
    """The coefficients c minimizing |r0 + B c|^2 (B = A P) with |P c| <= s_max elementwise (SLSQP from 0)."""
    from scipy.optimize import minimize
    q = P.shape[1]
    if q == 0:
        return np.zeros(0)
    H2 = B.T @ B
    h = B.T @ r0
    cons = [dict(type='ineq', fun=lambda c: s_max - P @ c, jac=lambda c: -P),
            dict(type='ineq', fun=lambda c: s_max + P @ c, jac=lambda c: P)]
    res = minimize(lambda c: float(c @ H2 @ c + 2 * h @ c), np.zeros(q), jac=lambda c: 2 * (H2 @ c + h),
                   constraints=cons, method='SLSQP', options=dict(maxiter=500, ftol=1e-14))
    c = res.x
    viol = float(np.max(np.abs(P @ c))) - s_max
    if viol > 1e-6:
        c = c * (s_max / float(np.max(np.abs(P @ c))))
    return c


def structured_solution(M: LinearMap, profiles: pd.DataFrame) -> dict:
    """Scalars on the fixed profiles (columns of `profiles`, indexed by the free glomeruli): s = profiles @ c, |s| <=
    ln 4, minimizing the predicted loss; the leave-one-odor-out loss beside (the scalars fitted without each odor), and
    each profile's own scalar alone."""
    P = profiles.reindex(M.glomeruli).fillna(0.0).to_numpy(dtype=float)
    B = M.A @ P
    c = _bounded_profile_lsq(B, M.r0, P)
    s = P @ c
    masks = odor_masks(M.odors, panel_odors_of(M.odors))
    nown = np.array([max(1, len(t)) for t in M.odors], dtype=float)
    total, covered = 0.0, np.zeros(len(M.r0), dtype=bool)
    for o, held in masks.items():
        co = _bounded_profile_lsq(B[~held], M.r0[~held], P)
        total += float(np.sum((M.r0[held] + B[held] @ co) ** 2 / nown[held]))
        covered |= held
    total += float(np.sum(M.r0[~covered] ** 2))
    l0 = predicted_loss(M.r0, M.A, np.zeros(M.k))
    alone = {}
    for j, name in enumerate(profiles.columns):
        cj = _bounded_profile_lsq(B[:, [j]], M.r0, P[:, [j]])
        alone[name] = dict(coef=float(cj[0]), loss_pred=predicted_loss(M.r0, M.A, P[:, [j]] @ cj))
    return dict(scores=s, coefs={n: float(x) for n, x in zip(profiles.columns, c)}, profiles=list(profiles.columns),
                loss0=l0, loss_pred=predicted_loss(M.r0, M.A, s), fall_pred=l0 - predicted_loss(M.r0, M.A, s),
                loo_loss=float(np.sqrt(total)), fall_loo=l0 - float(np.sqrt(total)), alone=alone,
                n_at_bound=int((np.abs(s) >= S_MAX - 1e-9).sum()))


def sparse_solution(M: LinearMap, max_n: int = SPARSE_MAX, tol: float = SPARSE_TOL) -> dict:
    """At most `max_n` glomeruli, added one at a time by the lowest leave-one-odor-out loss at no ridge, while it falls
    by `tol` or more; scores fitted on the chosen at no ridge; how many are among E's eight."""
    chosen: List[int] = []
    l0 = predicted_loss(M.r0, M.A, np.zeros(M.k))
    best = l0
    path = []
    for _ in range(int(max_n)):
        cand = []
        for j in range(M.k):
            if j in chosen:
                continue
            cols = chosen + [j]
            cand.append((loo_loss(M.A[:, cols], M.r0, M.odors, 0.0), j))
        if not cand:
            break
        v, j = min(cand)
        if best - v < tol:
            break
        chosen.append(j)
        best = v
        path.append(dict(glomerulus=M.glomeruli[j], loo_loss=v))
    s = np.zeros(M.k)
    if chosen:
        s[chosen] = ridge(M.A[:, chosen], M.r0, 0.0)
    names = [M.glomeruli[j] for j in chosen]
    return dict(scores=s, glomeruli=names, path=path, loss0=l0, loss_pred=predicted_loss(M.r0, M.A, s),
                fall_pred=l0 - predicted_loss(M.r0, M.A, s), loo_loss=best, fall_loo=l0 - best,
                n_in_e=int(sum(g in E_EIGHT for g in names)), in_e=[g for g in names if g in E_EIGHT],
                n_at_bound=int((np.abs(s) >= S_MAX - 1e-9).sum()))


def constrained_solution(M: LinearMap, lam: float) -> dict:
    """The ridge's constrained twin: min |r0 + A s|^2 + lam |s|^2 with the co-response's predicted reading at or under
    the ceiling, |s| <= ln 4 (SLSQP); where no point in the box meets the ceiling, the minimum of E170's constrained loss
    (the root of the ridge's objective plus the excess in one-fly units; L-BFGS-B), marked not met."""
    from scipy.optimize import minimize
    if M.g is None or not np.isfinite(M.co0):
        raise ValueError('the map has no co-response')
    k = M.k
    H2 = M.A.T @ M.A + lam * np.eye(k)
    h = M.A.T @ M.r0
    c0 = float(M.r0 @ M.r0)
    bounds = [(-S_MAX, S_MAX)] * k
    co_min = float(M.co0 - S_MAX * np.sum(np.abs(M.g)))
    feasible = co_min <= M.ceiling
    if feasible:
        start = ridge(M.A, M.r0, lam)
        if M.co0 + M.g @ start > M.ceiling:
            t = -S_MAX * np.sign(M.g)
            start = t
        cons = [dict(type='ineq', fun=lambda s: M.ceiling - (M.co0 + M.g @ s), jac=lambda s: -M.g)]
        res = minimize(lambda s: float(s @ H2 @ s + 2 * h @ s + c0), start, jac=lambda s: 2 * (H2 @ s + h),
                       bounds=bounds, constraints=cons, method='SLSQP', options=dict(maxiter=1000, ftol=1e-14))
        s = np.clip(res.x, -S_MAX, S_MAX)
        met = bool(M.co0 + M.g @ s <= M.ceiling + 1e-9)
        how = 'SLSQP with the ceiling as a constraint'
    else:
        def f(s):
            q = max(float(s @ H2 @ s + 2 * h @ s + c0), 1e-300)
            return float(np.sqrt(q) + (M.co0 + M.g @ s - M.ceiling) / M.unit)

        def jf(s):
            q = max(float(s @ H2 @ s + 2 * h @ s + c0), 1e-300)
            return (H2 @ s + h) / np.sqrt(q) + M.g / M.unit
        res = minimize(f, -S_MAX * np.sign(M.g) * 0.5, jac=jf, bounds=bounds, method='L-BFGS-B')
        s = res.x
        met = False
        how = "E170's constrained loss (no point in the box meets the ceiling)"
    co, ex = predicted_co(M, s)
    l0 = predicted_loss(M.r0, M.A, np.zeros(k))
    return dict(scores=s, lam=lam, met=met, feasible=feasible, how=how, co_pred=co, excess_pred=ex, co_min=co_min,
                loss0=l0, loss_pred=predicted_loss(M.r0, M.A, s), fall_pred=l0 - predicted_loss(M.r0, M.A, s),
                n_at_bound=int((np.abs(s) >= S_MAX - 1e-9).sum()))


def fold_odors(odors: Sequence[str], n: int = N_FOLDS, seed: int = FOLD_SEED) -> List[List[str]]:
    """Megamat's odors in `n` folds: a permutation by `np.random.default_rng(seed)`, split in order (sizes as
    `np.array_split`)."""
    od = sorted(odors)
    p = np.random.default_rng(seed).permutation(len(od))
    return [[od[i] for i in part] for part in np.array_split(p, n)]


def fold_controls(M: LinearMap, full: Mapping, n: int = N_FOLDS) -> dict:
    """The odor folds: each fold's ridge fitted without its odors' entries (its strength chosen inside by leaving one
    of its own odors out), predicted on them; the pooled loss on the folds' entries at the base, the ridge's and the
    folds' own predictions, and the share of the ridge's fall the folds keep."""
    odors = panel_odors_of(M.odors)
    folds = fold_odors(odors, n)
    masks = odor_masks(M.odors, odors)
    s_full = np.asarray(full['scores'], dtype=float)
    r_full = M.r0 + M.A @ s_full
    res, pooled_fold, held_all = [], np.zeros(len(M.r0)), np.zeros(len(M.r0), dtype=bool)
    for i, fo in enumerate(folds):
        held = np.zeros(len(M.r0), dtype=bool)
        for o in fo:
            held |= masks[o]
        sol = ridge_solution(M, rows=~held, odors=[o for o in odors if o not in fo])
        r = M.r0 + M.A @ sol['scores']
        pooled_fold[held] = r[held]
        held_all |= held
        res.append(dict(fold=i, odors=fo, scores=sol['scores'], lam=sol['lam'],
                        loss0_held=float(np.sqrt(np.sum(M.r0[held] ** 2))),
                        loss_fold_held=float(np.sqrt(np.sum(r[held] ** 2))),
                        loss_full_held=float(np.sqrt(np.sum(r_full[held] ** 2)))))
    l0 = float(np.sqrt(np.sum(M.r0[held_all] ** 2)))
    lf = float(np.sqrt(np.sum(pooled_fold[held_all] ** 2)))
    lr = float(np.sqrt(np.sum(r_full[held_all] ** 2)))
    keep = (l0 - lf) / (l0 - lr) if (l0 - lr) > 0 else float('nan')
    return dict(folds=res, loss0=l0, loss_folds=lf, loss_full=lr, fall_folds=l0 - lf, fall_full=l0 - lr,
                keep_share=keep)


def label_controls(M: LinearMap, s: np.ndarray, draws: int = N_LABEL_DRAWS, seed: int = LABEL_SEED) -> List[dict]:
    """The fitted scores permuted among the free glomeruli (`draws` draws of `np.random.default_rng(seed + d)`, d from
    1), with their predicted loss."""
    out = []
    for d in range(1, int(draws) + 1):
        p = np.random.default_rng(int(seed) + d).permutation(M.k)
        sp = np.asarray(s, dtype=float)[p]
        out.append(dict(draw=d, perm=p.tolist(), scores=sp, loss_pred=predicted_loss(M.r0, M.A, sp)))
    return out


def perm_controls(M: LinearMap, sets: Sequence[Sequence[int]] = PERM_SETS) -> List[dict]:
    """The ridge against half a with odor labels permuted, E136's control form (the mean over a set of permutations of
    the squared residuals), one solution per set; each with its predicted loss against its own permuted flies and
    against the flies as recorded."""
    out = []
    for name, idx in zip(PERM_CONTROLS, sets):
        miss = [i for i in idx if i not in M.r0_perm]
        if miss:
            raise ValueError(f'{name}: the map has no residuals for permutations {miss}')
        R0 = np.array([M.r0_perm[i] for i in idx])
        sol = ridge_solution(M, R0=R0)
        sol.update(name=name, perms=list(idx), loss_true_pred=predicted_loss(M.r0, M.A, sol['scores']),
                   loss_true0=predicted_loss(M.r0, M.A, np.zeros(M.k)))
        out.append(sol)
    return out


def sensitivity_table(M: LinearMap) -> pd.DataFrame:
    """Per free glomerulus, the linear sensitivity per unit log-gain at the base: of the loss, of each stage's error
    and of the co-response's reading; and the predicted loss at x2 (ln 2) of the glomerulus alone."""
    l0 = predicted_errors(M, np.zeros(M.k))
    n = len(M.stages)
    rows = []
    for j, gl in enumerate(M.glomeruli):
        a = M.A[:, j]
        row = dict(glomerulus=gl, d_loss=float(M.r0 @ a) / l0['stage_error'] if l0['stage_error'] > 0 else np.nan)
        for st in M.stages:
            m = M.stage == st
            e = l0[f'{st}_error']
            row[f'd_{st}'] = float(n * (M.r0[m] @ a[m]) / e) if e > 0 else 0.0
        row['d_co'] = float(M.g[j]) if M.g is not None else np.nan
        s = np.zeros(M.k)
        s[j] = np.log(MAP_DOSE)
        row['loss_x2_pred'] = predicted_loss(M.r0, M.A, s)
        row['column_norm'] = float(np.sqrt(a @ a))
        row['in_e'] = gl in E_EIGHT
        row['excluded'] = M.excluded.get(gl, '')
        rows.append(row)
    return pd.DataFrame(rows)


def solve_map(M: LinearMap, profiles: Optional[pd.DataFrame] = None, mode: str = 'move') -> dict:
    """Every solution and control of a map (no simulation): the ridge, the structured, the sparse and the constrained
    solutions, the controls, and the null round's stop (`mode` 'null': where the ridge's predicted fall on odors left
    out is under NULL_STOP, the record says the site is closed and nothing is to be simulated)."""
    out: dict = dict(site=M.site, base=M.base, glomeruli=list(M.glomeruli), mode=mode, excluded=dict(M.excluded))
    rid = ridge_solution(M)
    out['ridge'] = rid
    out['null_stop'] = dict(fall_loo=rid['fall_loo'], threshold=NULL_STOP, closed=bool(rid['fall_loo'] < NULL_STOP))
    simulate = not (mode == 'null' and out['null_stop']['closed'])
    out['simulate'] = simulate
    if profiles is not None and len(profiles.columns):
        out['structured'] = structured_solution(M, profiles)
    out['sparse'] = sparse_solution(M)
    if M.g is not None and np.isfinite(M.co0):
        out['constrained'] = constrained_solution(M, rid['lam'])
        co, ex = predicted_co(M, np.zeros(M.k))
        out['co_base'] = dict(co=co, excess=ex, ceiling=M.ceiling, unit=M.unit)
        for name in SOLUTIONS:
            if name in out:
                out[name]['co_pred'], out[name]['excess_pred'] = predicted_co(M, out[name]['scores'])
    if M.r0_perm:
        out['perm_controls'] = perm_controls(M)
    out['label_controls'] = label_controls(M, rid['scores'])
    out['odor_folds'] = fold_controls(M, rid)
    for name in SOLUTIONS:
        if name in out:
            out[name]['errors_pred'] = predicted_errors(M, out[name]['scores'])
            out[name]['errors_pred_without_aa'] = predicted_errors(M, out[name]['scores'], (WITHOUT_ODOR,))
    out['errors_base'] = predicted_errors(M, np.zeros(M.k))
    out['errors_base_without_aa'] = predicted_errors(M, np.zeros(M.k), (WITHOUT_ODOR,))
    return out


# ---------------------------------------------------------------------------
# the launch rule (design item 0, with the Second addendum's rule for sets)

SETS_NOT_PROFILES: Tuple[str, ...] = ('E', 'D_megamat', 'Cv')


def launch_rule(arms: pd.DataFrame) -> dict:
    """Design item 0 on E183's wave-1 classes. `arms`: one row per arm read on megamat on T, with columns 'site',
    'profile' (E183's profile or set name: C, R, E, D_megamat, Cv, B, P, X8a, X8b), 'moves_strength', 'moves_co',
    'specific' (against P for a profile, X8 for a set), 'stage_error_T' (the mean over T against half b). A site moves
    where an arm of C or R (or Cv) moves strength or the co-response and is specific; a set's move (E, D_megamat)
    counts only where the set is specific and megamat is clean for it (MEGAMAT_CLEAN), or where C or R moves at the
    site as well; B (not fitted) and the controls count for nothing. 'move': up to MAX_SITES moving sites, the lowest
    stage error on T first; else 'null' at one site: the one whose R arm has the lowest stage error on T, else
    NULL_DEFAULT_SITE."""
    a = arms.copy()
    for c in ('moves_strength', 'moves_co', 'specific'):
        a[c] = a[c].astype(str).str.lower().isin(('true', '1', '1.0'))
    a['moves'] = (a['moves_strength'] | a['moves_co']) & a['specific']
    a = a[a['site'].isin(SITES)]
    cr_moves = set(a[a['profile'].isin(('C', 'R')) & a['moves']]['site'])
    counted = []
    for r in a.itertuples():
        if not r.moves or r.profile in ('B', 'P', 'X8a', 'X8b'):
            continue
        if r.profile in ('C', 'R', 'Cv'):
            counted.append(r)
        elif r.profile in SETS_NOT_PROFILES or str(r.profile).startswith('D_'):
            if MEGAMAT_CLEAN.get(str(r.profile), 'not clean') == 'clean' or r.site in cr_moves:
                counted.append(r)
    why = {}
    if counted:
        best = {}
        for r in counted:
            v = float(r.stage_error_T)
            if r.site not in best or v < best[r.site]:
                best[r.site] = v
        sites = sorted(best, key=lambda s: best[s])[:MAX_SITES]
        why = {s: dict(stage_error_T=best[s], arms=[str(r.profile) for r in counted if r.site == s]) for s in sites}
        return dict(mode='move', sites=sites, why=why)
    rr = a[a['profile'] == 'R']
    if len(rr):
        s = str(rr.loc[rr['stage_error_T'].astype(float).idxmin(), 'site'])
        return dict(mode='null', sites=[s], why={s: 'the R arm with the lowest megamat stage error on T'})
    return dict(mode='null', sites=[NULL_DEFAULT_SITE], why={NULL_DEFAULT_SITE: 'R not read: APL->bouton'})




# ---------------------------------------------------------------------------
# the profile files and the read list

READ_LIST = 'read_list.csv'
READ_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'stage', 'base', 'site', 'profile', 'profile_sha256', 'dose', 'panel',
                                 'wiring', 'half', 'solution', 'multiple', 'glomerulus')
NAME_OK = set('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-')


def _name(name: str) -> str:
    if not name or not set(name) <= NAME_OK:
        raise ValueError(f'{name!r}: a profile name is ASCII letters, digits and - (E183\'s NAME_RE)')
    return name


def map_profile_name(site: str, glomerulus: str, dose: float) -> str:
    """'E184m-<site>-<glomerulus>-x<dose>' (E183's profile names: letters, digits and -)."""
    return _name(f'E184m-{site}-{glomerulus}-x{mult_label(dose)}')


def point_profile_name(site: str, solution: str, multiple: float) -> str:
    """'E184p-<site>-<solution>-x<multiple>'."""
    return _name(f'E184p-{site}-{solution}-x{mult_label(multiple)}')


def read_tag(base: str, profile: str, panel: str, wiring: str) -> str:
    """'<base>-<profile>_<panel>_<wiring>', E183's form ('<arm>_<panel>_<wiring>'), ASCII."""
    t = f'{base}-{profile}_{panel}_{wiring}'
    if not all(ch.isascii() and (ch.isalnum() or ch in '_-') for ch in t):
        raise ValueError(f'{t!r} is not an ASCII tag')
    return t


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_profile(name: str, site: str, scores: Mapping[str, float]) -> Tuple[Path, str]:
    """profiles/<name>.csv in E183's format (glomerulus, score, site; the nonzero scores, sorted by glomerulus).

    A file written before is never rewritten: it is kept as it is when it holds the same scores (the same bytes, or the
    same values read back exactly, with pandas' round-trip float parser; its default parser can be one unit in the last
    place off what was written, which is no difference of scores), so that a later stage at the same scores and multiple
    (the record's reads on T at a point read on S) shares the file every earlier read used; and the read list's
    sha256 of it must still be the file's. RuntimeError for other scores. Returns (path, its sha256)."""
    rows = sorted((str(g), float(v)) for g, v in scores.items() if float(v) != 0.0)
    df = pd.DataFrame([dict(glomerulus=g, score=v, site=site) for g, v in rows], columns=['glomerulus', 'score', 'site'])
    p = profiles_dir() / f'{_name(name)}.csv'
    if p.exists():
        same = p.read_text() == df.to_csv(index=False)
        if not same:
            old = pd.read_csv(p, float_precision='round_trip')
            same = (len(old) == len(df) and list(old['glomerulus'].astype(str)) == list(df['glomerulus'])
                    and np.array_equal(old['score'].to_numpy(dtype=float), df['score'].to_numpy(dtype=float))
                    and list(old['site'].astype(str)) == list(df['site']))
        if not same:
            raise RuntimeError(f'{p}: written before with other scores; remove it by hand if that is meant')
        sha = _sha256_file(p)
        rl = read_list()
        if len(rl):
            used = set(rl.loc[rl['profile'].astype(str) == name, 'profile_sha256'].astype(str))
            if used - {sha}:
                raise RuntimeError(f'{p}: its sha256 {sha[:8]}... is not the one its listed reads used ({sorted(used)})')
        return p, sha
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p, _sha256_file(p)


def read_list() -> pd.DataFrame:
    p = out_dir() / READ_LIST
    return pd.read_csv(p) if p.exists() else pd.DataFrame(columns=list(READ_COLUMNS))


def append_reads(rows: Sequence[dict]) -> pd.DataFrame:
    """Adds rows to read_list.csv (a tag already listed is kept as it is), ordered after the last; refuses past the read
    caps (READ_CAP_BASE a base, READ_CAP in all)."""
    old = read_list()
    have = set(old['tag'].astype(str)) if len(old) else set()
    new, seen = [], set()
    for r in rows:
        if r['tag'] in have or r['tag'] in seen:
            continue
        seen.add(r['tag'])
        new.append(dict(r))
    start = int(old['order'].max()) + 1 if len(old) else 0
    for i, r in enumerate(new):
        r['order'] = start + i
    df = pd.concat([old, pd.DataFrame(new, columns=list(READ_COLUMNS))], ignore_index=True) if new else old
    per_base = df.groupby('base').size() if len(df) else pd.Series(dtype=int)
    if (per_base > READ_CAP_BASE).any() or len(df) > READ_CAP:
        raise RuntimeError(f'the read list would pass the caps: {per_base.to_dict()} reads by base, {len(df)} in all')
    tmp = out_dir() / f'.{READ_LIST}.{_host()}.{os.getpid()}.tmp'
    df.to_csv(tmp, index=False)
    os.replace(tmp, out_dir() / READ_LIST)
    return df


def map_rows(site: str, glomeruli: Sequence[str], dose: float, base: str = BASE,
             wirings: Sequence[str] = MAP_WIRINGS) -> List[dict]:
    """The map's profile files (one glomerulus at log-gain ln `dose`) and their read rows on `wirings` (megamat, raw
    scores, read against half a)."""
    rows = []
    for gl in glomeruli:
        name = map_profile_name(site, gl, dose)
        _, sha = write_profile(name, site, {gl: float(np.log(dose))})
        for w in wirings:
            rows.append(dict(tag=read_tag(base, name, PANEL, w), stage='map' if dose == MAP_DOSE else 'map_half',
                             base=base, site=site, profile=name, profile_sha256=sha, dose='raw', panel=PANEL,
                             wiring=w, half='fit', solution='', multiple=np.nan, glomerulus=gl))
    return rows


def point_rows(site: str, solution: str, glomeruli: Sequence[str], scores: np.ndarray, multiples: Sequence[float],
               wirings: Sequence[str], stage: str, base: str = BASE, panel: str = PANEL,
               half: str = 'fit') -> List[dict]:
    """A solution's profile files at each multiple of its scores and their read rows on `wirings`."""
    rows = []
    for m in multiples:
        name = point_profile_name(site, solution, m)
        _, sha = write_profile(name, site, {g: float(v) * float(m) for g, v in zip(glomeruli, scores)})
        for w in wirings:
            rows.append(dict(tag=read_tag(base, name, panel, w), stage=stage, base=base, site=site, profile=name,
                             profile_sha256=sha, dose='raw', panel=panel, wiring=w, half=half, solution=solution,
                             multiple=float(m), glomerulus=''))
    return rows


# ---------------------------------------------------------------------------
# the reads: E183's runner's model with E184's profiles (no change to E183's file)

def _e183():
    from experiments import E183_glomerulus_apl_screen as E183
    return E183


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def hold_and_run_panel(base: str, wiring: str, panel: str, weights: Mapping[str, pd.Series], label: str) -> dict:
    """E183's `hold_and_run` on any panel E171's bases start on (megamat is E183's own function): the base's model on
    the panel's input with the four unscaled APL weights set in place (E183's `build_with` with the panel), both rates
    held at the start run's own counts (E161's `hold_arm`), both conditions run with every stage saved."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E183 = _e183()
    if panel == PANEL:
        return E183.hold_and_run(base, wiring, weights, label)
    E161, E171 = E183._e161(), E183._e171()
    t0 = time.time()
    with E183._family_module() as F:
        lock = R.require_lock()
        p0, start = E171.start_of(base, wiring, panel)
        orn = B.panel_input(panel)
        read_targets = F.read_targets(wiring, panel, orn.shape[1], lock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built = B.build_family(wiring, panel, dict(p0), extra_kws=E171.base_kws(base, wiring, panel))
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    shas = {}
    for name in E183.CELLS:
        w = weights[name]
        c = cells[name].cell_contents
        if c.size != len(w):
            raise RuntimeError(f'{name}: {c.size} weights in the simulator, {len(w)} given')
        c[...] = np.asarray(w.to_numpy(dtype=float)).reshape(c.shape)
        shas[name] = E183._sha(w.to_numpy())
    built.info.update(base=base, e183_weights_sha256=shas)
    hold = E161.hold_arm(built, p0, targets[:2], size, label=label)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    _, rv, _ = built.vars()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(),
                seconds=round(time.time() - t0, 1), peak_rss_gb=E183._peak_rss_gb())


def run_read(row: Mapping) -> dict:
    """One read of the read list without claiming or saving: the profile file (its sha256 the list's) as one part at
    its site with raw scores (E183's `ArmSpec`, `Part`, `base_weights`, `arm_weights`), through E183's `hold_and_run`
    (megamat) or `hold_and_run_panel`; adds 'weights', 'base_weights', 'W', 'factor_record'."""
    E183 = _e183()
    p = profiles_dir() / f"{row['profile']}.csv"
    if _sha256_file(p) != str(row['profile_sha256']):
        raise RuntimeError(f"{p.name} is not the read list's (sha256 {str(row['profile_sha256'])[:8]}...)")
    prof = E183.load_profile(str(row['profile']), str(row['site']), root=profiles_dir())
    spec = E183.ArmSpec(f"{row['base']}-{row['profile']}", str(row['base']),
                        (E183.Part(str(row['profile']), str(row['site']), 'raw'),), 'E184')
    bw, W = E183.base_weights(str(row['base']), str(row['wiring']))
    w, rec = E183.arm_weights(spec, bw, W, {str(row['profile']): prof})
    rr = hold_and_run_panel(str(row['base']), str(row['wiring']), str(row['panel']), w, f"E184 {row['tag']}")
    rr.update(weights=w, base_weights=bw, W=W, factor_record=rec, spec=spec)
    return rr


def save_read(row: Mapping, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet and <tag>_boutons.parquet
    (E183's `factors_tables`), its row in reads_<host>_<lane>.csv and its provenance in provenance_read_<host>_<lane>.json
    (E183's `save_read` with E184's tag, folders and lock)."""
    from dataclasses import asdict
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E183 = _e183()
    E161 = E183._e161()
    tag = str(row['tag'])
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    keys = ('stage', 'base', 'site', 'profile', 'profile_sha256', 'panel', 'wiring', 'half', 'solution', 'multiple',
            'glomerulus')
    meta = {k: (None if isinstance(row[k], float) and not np.isfinite(row[k]) else row[k]) for k in keys}
    info = dict(model='C2', reading='read', experiment=EXPERIMENT, spec=asdict(rr['spec']), params=p, params_off=poff,
                start_params=rr['start_params'], start_run=rr['start_run'].tag, hold_form=E161.HOLD_FORM,
                factor_record=rr['factor_record'],
                hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, time=_now(), **meta,
                **{k: v for k, v in built.info.items() if str(k).startswith('e183_')})
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    tab, bt = E183.factors_tables(str(row['wiring']), rr)
    for d in read_dirs():
        Path(d).mkdir(parents=True, exist_ok=True)
        E183._put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        E183._put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
    rec = dict(tag=tag, **meta, hold_form=E161.HOLD_FORM, **{k: float(v) for k, v in p.items()},
               **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        rec.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    fr = rr['factor_record']['parts']
    rec.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
               factor_min=min(r['factor_min'] for r in fr), factor_max=max(r['factor_max'] for r in fr),
               factor_q10=min(r['factor_q10'] for r in fr), factor_q90=max(r['factor_q90'] for r in fr),
               **(E183.read_coresponse(rr, tag, str(row['wiring'])) if row['panel'] == PANEL else {}),
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], **_commits())
    with _e136() as F:
        F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', rec)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return rec


def identity_needed(bases: Sequence[str]) -> None:
    """The identities the reads stand on: E183's part I (base F through its path, exact on P3) for F; E171's for A1.
    RuntimeError otherwise."""
    E183 = _e183()
    for b in set(bases):
        if b == 'F':
            st = E183.identity_state('F')
        elif b == FITTED_BASE:
            st = E183._e171().identity_state('real')
        else:
            raise RuntimeError(f'base {b}: no identity of record')
        if st != 'exact':
            raise RuntimeError(f'base {b}: the identity is {st}')


def part_read(lane: str, stages: Optional[Sequence[str]] = None, sites: Optional[Sequence[str]] = None,
              reverse: bool = False, reclaim: bool = False, max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB,
              log=print) -> int:
    """A lane of the read list's reads in its order (reversed with `reverse`; only `stages` and `sites` where given),
    each claimed by mkdir of results/E184_glomerulus_apl_fit/claims/<tag>/ (E134's `claim`, released on failure),
    skipping what is done or claimed; under the committed lock and the identities of record. The list is read again
    when the lane reaches its end, so rows added meanwhile (the x1/2 map, the points) are taken; the lane ends when
    none is left to it. After a read, once the memory passes `max_rss_gb`, the process exits with EXIT_RESTART.
    Returns the number of reads made."""
    from experiments import E134_population_baseline as B
    lock = require_lock()
    n, tried = 0, set()
    while True:
        rl = read_list().sort_values('order')
        if stages:
            rl = rl[rl['stage'].isin(stages)]
        if sites:
            rl = rl[rl['site'].isin(sites)]
        done = set(reads_table()['tag'].astype(str))
        todo = [r for r in (rl.iloc[::-1] if reverse else rl).to_dict('records')
                if str(r['tag']) not in done and str(r['tag']) not in tried]
        if not todo:
            break
        identity_needed(sorted({str(r['base']) for r in todo}))
        for row in todo:
            tag = str(row['tag'])
            tried.add(tag)
            if tag in set(reads_table()['tag'].astype(str)):
                continue
            if not B.claim(tag, lane, reclaim, root=out_dir()):
                continue
            try:
                rr = run_read(row)
                rec = save_read(row, rr, lane, lock)
            except BaseException:
                B.release(tag, root=out_dir())
                raise
            n += 1
            log(f"E184 {tag}: {rec['seconds']:.0f} s, peak {rec['peak_rss_gb']} GB, hold x{rec['thr_factor']:.4g} / "
                f"x{rec['apl_factor']:.4g} in {rec['hold_n_sims']} simulations", flush=True)
            del rr
            import gc
            gc.collect()
            if max_rss_gb and _e183().rss_gb() > float(max_rss_gb):
                log(f'E184 lane {lane}: memory above {max_rss_gb} GB after {tag}: exit {EXIT_RESTART} to be restarted')
                raise SystemExit(EXIT_RESTART)
    log(f'E184 lane {lane}: {n} reads made, {_now()}')
    return n


# ---------------------------------------------------------------------------
# the reads' entries (cached), the base's frames and a site's map

def load_run(tag: str):
    """A read's saved run (E134's step-3 layout in `read_dirs`), None if absent."""
    from kcq import stage_readings as R
    try:
        return R.load_step3_run(tag, dirs=read_dirs())
    except FileNotFoundError:
        return None


def hold_ok(run) -> bool:
    """Whether a read's hold met both rates: neither factor at its bracket's bound (E161's hold, as the reads record it
    in the run's info); a run without a hold record (a base's saved run) reads as held."""
    h = (getattr(run, 'info', None) or {}).get('hold') or {}
    return not any(str(h.get(k)).lower() in ('true', '1', '1.0') for k in ('at_bound_thr', 'at_bound_apl'))


def base_runs(base: str, wirings: Sequence[str], panel: str = PANEL) -> Dict[str, object]:
    """The family's saved megamat runs (E134's megamat_held through E136's `load_read`)."""
    if base != BASE:
        raise NotImplementedError(f"base {base!r}: only the family is a base before Tom's word on a context")
    out = {}
    with _e136() as F:
        for w in wirings:
            r = F.load_read(F.ReadPoint(F.FAMILY, panel, w, None))
            if r is None:
                raise FileNotFoundError(f"the family's {panel} run on {w}")
            out[w] = r
    return out


def co_reading():
    """E170's constraint reading (`ConstraintReading` on `constraint_record()`: the co-response at megamat's somata at
    matched response rates, per half the mean over its soma flies, with each half's ceiling)."""
    from experiments import E170_calyx_gains_fit as E170
    if 'co' not in _CACHE:
        _CACHE['co'] = E170.ConstraintReading(E170.constraint_record())
    return _CACHE['co']


_CACHE: Dict[str, object] = {}


def base_frame(half: str) -> Entries:
    """The family's entries against a half's references: 'fit' its four S runs (with E136's 20 permuted references
    beside), 'held' its eight runs; cached in memory and in results/.../entries/base_<half>.parquet."""
    key = f'base_{half}'
    if key in _CACHE:
        return _CACHE[key]
    d = out_dir() / 'entries'
    p, pp = d / f'{key}.parquet', d / f'{key}_perm.parquet'
    if p.exists():
        frame = pd.read_parquet(p)
        st = tuple(dict.fromkeys(frame.index.get_level_values('stage')))
        pm = {}
        if pp.exists():
            t = pd.read_parquet(pp)
            pm = {int(c): t[c].to_numpy(dtype=float) for c in t.columns}
        E = Entries(frame=frame, stages=st, perm_means=pm)
    else:
        ws = S_WIRINGS if half == 'fit' else S_WIRINGS + T_WIRINGS
        E = read_entries(base_runs(BASE, ws), half, perms=(half == 'fit'))
        d.mkdir(parents=True, exist_ok=True)
        E.frame.to_parquet(p)
        if E.perm_means:
            pd.DataFrame({str(k): v for k, v in E.perm_means.items()}, index=E.frame.index).to_parquet(pp)
    _CACHE[key] = E
    return E


def base_co(half_wirings: Sequence[str]) -> dict:
    """The constraint reading of the family's saved runs on some wirings (cached)."""
    key = 'co_base_' + '_'.join(half_wirings)
    if key not in _CACHE:
        p = out_dir() / 'entries' / f'{key}.json'
        if p.exists():
            _CACHE[key] = _read_json(p)
        else:
            _CACHE[key] = {k: float(v) for k, v in co_reading()(base_runs(BASE, half_wirings)).items()}
            _write_json(p, _CACHE[key])
    return _CACHE[key]


def read_values(tag: str, wiring: str, half: str) -> Optional[Tuple[np.ndarray, dict, bool]]:
    """A read's entries against a half's references, aligned to `base_frame(half)`, its constraint reading (megamat)
    and whether its hold was met; cached in results/.../entries/<tag>_<half>.parquet and .json. None while the run is
    not saved."""
    d = out_dir() / 'entries'
    p, pj = d / f'{tag}_{half}.parquet', d / f'{tag}_{half}.json'
    E0 = base_frame(half)
    if p.exists() and pj.exists():
        v = pd.read_parquet(p)['value'].reindex(E0.frame.index).to_numpy(dtype=float)
        j = _read_json(pj)
        return v, j['co'], bool(j['held'])
    run = load_run(tag)
    if run is None:
        return None
    E = read_entries({wiring: run}, half, stages=E0.stages)
    s = E.frame[wiring].reindex(E0.frame.index)
    co = {k: float(v) for k, v in co_reading()({wiring: run}).items()}
    d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({'value': s}).to_parquet(p)
    _write_json(pj, dict(tag=tag, wiring=wiring, half=half, co=co, held=hold_ok(run)))
    return s.to_numpy(dtype=float), co, hold_ok(run)


def part_entries(stages: Optional[Sequence[str]] = None, log=print) -> int:
    """The entries of every saved megamat read of the read list not cached yet (no simulation; run beside the lanes
    so that the solve and the score read caches). Returns the number computed."""
    rl = read_list()
    rl = rl[rl['panel'] == PANEL]
    if stages:
        rl = rl[rl['stage'].isin(stages)]
    n = 0
    for r in rl.sort_values('order').itertuples():
        half = 'held' if str(r.half) == 'held' else 'fit'
        if (out_dir() / 'entries' / f'{r.tag}_{half}.parquet').exists():
            continue
        if read_values(str(r.tag), str(r.wiring), half) is not None:
            n += 1
    log(f'E184 entries: {n} reads read, {_now()}')
    return n


def build_map(site: str, base: str = BASE, allow_missing: bool = False) -> Tuple[LinearMap, pd.DataFrame]:
    """A site's linear map from its saved reads (read_list.csv's map rows): the family's S runs against half a (E136's
    20 permuted references beside) give r0; each map read's entries on its wiring against half a, the Jacobian per unit
    log-gain (the central difference where x1/2 is read), the mean over MAP_WIRINGS; the constraint reading at the
    base (the mean over S) and its gradient likewise. Returns the map and a table of its reads (tag, glomerulus, dose,
    wiring, held, the co-response, the read's own errors on its wiring against half a)."""
    rl = read_list()
    rl = rl[(rl['site'] == site) & (rl['base'] == base) & rl['stage'].isin(('map', 'map_half'))]
    free = free_glomeruli()
    E0 = base_frame('fit')
    v0 = s_mean(E0, list(S_WIRINGS))
    w0 = entry_weights(E0, v0)
    r0 = residuals(E0, v0, weights=w0)
    r0_perm = {k: residuals(E0, v0, mean=m, weights=entry_weights(E0, v0, m)) for k, m in E0.perm_means.items()}
    c0 = base_co(S_WIRINGS)
    rec = co_reading().rec
    table, got, missing = [], {}, []
    for r in rl.itertuples():
        res = read_values(str(r.tag), str(r.wiring), 'fit')
        if res is None:
            missing.append(str(r.tag))
            continue
        vr, co, held = res
        dose = MAP_DOSE if r.stage == 'map' else NEG_DOSE
        ew = errors_of(E0, residuals(E0, vr))
        eb = errors_of(E0, residuals(E0, E0.frame[r.wiring].to_numpy(dtype=float)))
        table.append(dict(tag=r.tag, glomerulus=r.glomerulus, dose=dose, wiring=r.wiring, held=held,
                          co=co[f'co_matched_a_{r.wiring}'], co_base=c0[f'co_matched_a_{r.wiring}'],
                          **{f'read_{k}': v for k, v in ew.items()},
                          **{f'change_{k}': ew[k] - eb[k] for k in ew}))
        got[(str(r.glomerulus), dose, str(r.wiring))] = (vr, co[f'co_matched_a_{r.wiring}'], held)
    if missing and not allow_missing:
        raise RuntimeError(f'{len(missing)} map reads of {site} are missing, e.g. {missing[:3]}')
    A = np.zeros((len(v0), len(free)))
    g = np.zeros(len(free))
    excluded: Dict[str, str] = {}
    step = np.log(MAP_DOSE) - np.log(NEG_DOSE)
    for j, gl in enumerate(free):
        cols, gs = [], []
        for w in MAP_WIRINGS:
            up, dn = got.get((gl, MAP_DOSE, w)), got.get((gl, NEG_DOSE, w))
            if up is None:
                continue
            if not up[2] or (dn is not None and not dn[2]):
                excluded[gl] = f'a failed hold on {w}'
                break
            if dn is not None:
                cols.append((up[0] - dn[0]) / step)
                gs.append((up[1] - dn[1]) / step)
            else:
                cols.append((up[0] - E0.frame[w].to_numpy(dtype=float)) / np.log(MAP_DOSE))
                gs.append((up[1] - c0[f'co_matched_a_{w}']) / np.log(MAP_DOSE))
        if gl in excluded:
            continue
        if not cols:
            excluded[gl] = 'not read'
            continue
        C = np.array(cols)
        fin = np.isfinite(C)
        col = np.where(fin.any(axis=0), np.where(fin, C, 0.0).sum(axis=0) / np.maximum(fin.sum(axis=0), 1), 0.0)
        A[:, j] = w0 * col
        g[j] = float(np.mean(gs))
    M = LinearMap(site=site, base=base, glomeruli=list(free), r0=r0, A=A,
                  stage=np.asarray(E0.frame.index.get_level_values('stage')), odors=E0.odors_of(), stages=E0.stages,
                  co0=float(c0['co_matched_a']), g=g, ceiling=float(rec['ceilings']['a']['ceiling']),
                  unit=float(rec['unit']), r0_perm=r0_perm, excluded=excluded)
    return M, pd.DataFrame(table)


def neg_glomeruli(M: LinearMap, n: int = N_NEG) -> List[str]:
    """The site's `n` largest glomeruli for the x1/2 reads: by the norm of their x2 column of the weighted map, the
    first by name on a tie."""
    norms = np.sqrt(np.sum(M.A ** 2, axis=0))
    order = sorted(range(M.k), key=lambda j: (-norms[j], M.glomeruli[j]))
    return [M.glomeruli[j] for j in order[:n] if norms[j] > 0]


# ---------------------------------------------------------------------------
# the lock

def lock_contents(free: Optional[Sequence[str]] = None, claws: Optional[pd.Series] = None) -> dict:
    """The lock's record: the entry, the definitions, the free glomeruli with their claws, E's eight among them, the
    map, the solutions, the controls, the classes, the outcomes, the budgets and OPEN_POINTS."""
    if claws is None:
        claws = claws_per_glomerulus('real')
    if free is None:
        free = select_free(claws, input_glomeruli())
    free = list(free)
    rec = dict(experiment=EXPERIMENT, script=SCRIPT, planner=PLANNER, entry=ENTRY, definitions=DEFINITIONS,
               sites=SITES, null_default_site=NULL_DEFAULT_SITE, base=BASE, fitted_base=FITTED_BASE,
               free_glomeruli=free, n_free=len(free), n_free_expected=N_FREE_EXPECTED,
               claws={str(g): int(claws.get(g, 0)) for g in free}, min_claws=MIN_CLAWS, s_max=S_MAX,
               e_eight=list(E_EIGHT), e_in_free=[g for g in E_EIGHT if g in free],
               e_not_free=[g for g in E_EIGHT if g not in free],
               map=dict(wirings=list(MAP_WIRINGS), dose=MAP_DOSE, neg_dose=NEG_DOSE, n_neg=N_NEG,
                        reads_per_site=len(free) * len(MAP_WIRINGS) + N_NEG * len(MAP_WIRINGS)),
               s_wirings=list(S_WIRINGS), t_wirings=list(T_WIRINGS), multiples=list(MULTIPLES),
               lambda_rel=list(LAMBDA_REL),
               sparse=dict(max=SPARSE_MAX, tol=SPARSE_TOL,
                           report="the number of its glomeruli among E's eight, per site (solutions.json, the score)"),
               structured_profiles=list(STRUCT_PROFILES), perm_sets=[list(x) for x in PERM_SETS],
               e136_permutations=dict(n=20, seed=136), n_folds=N_FOLDS, fold_seed=FOLD_SEED, label_seed=LABEL_SEED,
               n_label_draws=N_LABEL_DRAWS, bar=BAR, improve_se=IMPROVE_SE, null_stop=NULL_STOP, max_sites=MAX_SITES,
               read_cap_base=READ_CAP_BASE, read_cap=READ_CAP, without_odor=WITHOUT_ODOR, co_spread=CO_SPREAD,
               stage_bars_e183=STAGE_BARS_E183, megamat_clean=MEGAMAT_CLEAN, classes=CLASSES, outcomes=OUTCOMES,
               chances=CHANCES, named_hard_to_defend=list(NAMED_HARD_TO_DEFEND), open_points=list(OPEN_POINTS))
    rec['sha256'] = _sha(_dumps(rec))
    return rec


def write_lock() -> dict:
    """Writes the lock to experiments/E184_lock.json and results/.../lock.json, byte-identical (refuses to change a
    lock already written)."""
    rec = lock_contents()
    text = _dumps(rec)
    for p in (LOCK_COPY, lock_path()):
        if p.exists() and p.read_text() != text:
            raise RuntimeError(f'{p} holds another lock; a changed lock is a new decision')
    for p in (LOCK_COPY, lock_path()):
        p.write_text(text)
    print(f"E184 lock: {rec['n_free']} free glomeruli a site ({len(rec['e_in_free'])} of E's eight among them), "
          f"sha256 {rec['sha256'][:12]}; commit experiments/E184_lock.json before any read", flush=True)
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E184_lock.json, the same bytes as results/.../lock.json, committed and
    unchanged in git where `check_git`); RuntimeError otherwise."""
    import subprocess
    if not LOCK_COPY.exists():
        raise RuntimeError('E184: no lock; run --part lock and commit experiments/E184_lock.json first')
    a = LOCK_COPY.read_text()
    if lock_path().exists() and lock_path().read_text() != a:
        raise RuntimeError('E184: the lock in results/ differs from experiments/E184_lock.json')
    if check_git:
        rel = str(LOCK_COPY.relative_to(H.HERE))
        st = subprocess.run(['git', 'status', '--porcelain', '--', rel], cwd=H.HERE, capture_output=True, text=True)
        if st.returncode != 0 or st.stdout.strip():
            raise RuntimeError(f'E184: {rel} is not committed as it is')
    return json.loads(a)


# ---------------------------------------------------------------------------
# the parts

def launch_path() -> Path:
    return out_dir() / 'launch.json'


def launch_arms_from_e183(score_arms: pd.DataFrame) -> pd.DataFrame:
    """E183's score_arms.csv as `launch_rule`'s table: the family's scored single-site test arms ('site' its sites,
    'profile' its profile, a reversed C counted as C), 'moves_co' its moves_coresponse, 'specific' True only where its
    controls were read and it is specific, 'stage_error_T' its stage error on T against half b."""
    t = score_arms.copy()
    truthy = lambda x: str(x).strip().lower() in ('true', '1', '1.0')
    t = t[t['scored'].map(truthy) & (t['base'].astype(str) == BASE) & (t['role'].astype(str) == 'test')
          & ~t['sites'].astype(str).str.contains(r'\+', regex=True)]
    return pd.DataFrame(dict(site=t['sites'].astype(str), profile=t['profiles'].astype(str),
                             moves_strength=t['moves_strength'].map(truthy), moves_co=t['moves_coresponse'].map(truthy),
                             specific=t['specific'].map(truthy), stage_error_T=t['stage_error'].astype(float),
                             arm=t['arm'].astype(str))).reset_index(drop=True)


def part_launch(mode: Optional[str], sites: Optional[Sequence[str]], arms_csv: Optional[str],
                from_e183: bool = False) -> dict:
    """Design item 0: from E183's wave-1 classes (`arms_csv` with `launch_rule`'s columns), or the mode and sites given;
    launch.json."""
    require_lock()
    if from_e183:
        src = _e183().out_dir() / 'score_arms.csv'
        arms = launch_arms_from_e183(pd.read_csv(src))
        rec = launch_rule(arms)
        rec.update(source=str(src), source_sha256=_sha256_file(src), arms=arms.to_dict('records'))
    elif arms_csv:
        rec = launch_rule(pd.read_csv(arms_csv))
        rec['source'] = str(arms_csv)
    else:
        if mode not in ('move', 'null') or not sites:
            raise ValueError('--mode move|null and --sites, or --arms-csv')
        bad = [s for s in sites if s not in SITES]
        if bad or len(sites) > (MAX_SITES if mode == 'move' else 1):
            raise ValueError(f'sites {sites}')
        rec = dict(mode=mode, sites=list(sites), why='given', source='--mode/--sites')
    rec.update(time=_now(), host=_host(), **_commits())
    _write_json(launch_path(), rec)
    print(f"E184 launch: {rec['mode']} at {rec['sites']}", flush=True)
    return rec


def part_map(stage: str, base: str = BASE) -> pd.DataFrame:
    """The map's profile files and read rows of the launched sites: `stage` 'x2' (every free glomerulus on MAP_WIRINGS),
    'half' (each site's eight largest at x1/2, from the x2 reads, which must be in)."""
    require_lock()
    la = _read_json(launch_path())
    if not la:
        raise RuntimeError('E184: no launch.json; run --part launch')
    free = free_glomeruli()
    rows = []
    for site in la['sites']:
        if stage == 'x2':
            rows += map_rows(site, free, MAP_DOSE, base)
        elif stage == 'half':
            M, _ = build_map(site, base)
            rows += map_rows(site, neg_glomeruli(M), NEG_DOSE, base)
        else:
            raise ValueError(stage)
    df = append_reads(rows)
    print(f'E184 map {stage}: {len(rows)} reads listed ({len(df)} in the list)', flush=True)
    return df


def solutions_path(site: str, base: str = BASE) -> Path:
    return out_dir() / f'solutions_{base}_{site}.json'


def part_solve(site: str, base: str = BASE, allow_missing: bool = False) -> dict:
    """A site's sensitivity table, solutions and controls (no simulation): sensitivity_<base>_<site>.csv,
    map_reads_<base>_<site>.csv, solutions_<base>_<site>.json and solutions_<base>_<site>.csv (scores by glomerulus)."""
    lock = require_lock()
    la = _read_json(launch_path())
    M, reads = build_map(site, base, allow_missing)
    prof = structured_profiles(M.glomeruli, e183_profile('C'), e183_profile('R'), glomerulus_drive())
    res = solve_map(M, prof, mode=la.get('mode', 'move'))
    res.update(lock_sha256=lock['sha256'], time=_now(), host=_host(),
               profiles_missing=[p for p in STRUCT_PROFILES if p not in prof.columns],
               profile_values=prof.reset_index().rename(columns={'index': 'glomerulus'}).to_dict('records'),
               n_map_reads=len(reads), n_map_reads_failed_hold=int((~reads['held'].astype(bool)).sum())
               if len(reads) else 0, **_commits())
    sens = sensitivity_table(M)
    sens.to_csv(out_dir() / f'sensitivity_{base}_{site}.csv', index=False)
    reads.to_csv(out_dir() / f'map_reads_{base}_{site}.csv', index=False)
    sc = pd.DataFrame({name: res[name]['scores'] for name in SOLUTIONS if name in res}, index=M.glomeruli)
    for c in res.get('perm_controls', []):
        sc[c['name']] = c['scores']
    sc.index.name = 'glomerulus'
    sc.to_csv(out_dir() / f'solutions_{base}_{site}.csv')
    _write_json(solutions_path(site, base), res)
    rid = res['ridge']
    print(f"E184 solve {site}: predicted where fitted {rid['loss0']:.4f} -> {rid['loss_pred']:.4f}; predicted fall on "
          f"odors left out {rid['fall_loo']:.4f} (the null round stops under {NULL_STOP}): "
          f"{'nothing is simulated, the site is closed' if not res['simulate'] else 'to simulate'}", flush=True)
    return res


def _scores_of(res: Mapping, name: str) -> np.ndarray:
    if name in res:
        return np.asarray(res[name]['scores'], dtype=float)
    for c in res.get('perm_controls', []):
        if c['name'] == name:
            return np.asarray(c['scores'], dtype=float)
    raise KeyError(name)


def part_points(stage: str, site: str, base: str = BASE) -> pd.DataFrame:
    """The points' profile files and read rows: 'solutions' each solution (the ridge first) and the odor-permuted
    controls at MULTIPLES on S; 'controls' the label-permuted draws on T and the odor folds on S at the ridge's point;
    'record' each solution's and control's point on T, the point of record's panels on the eight wirings and the point
    of record at the fitted model on T."""
    require_lock()
    res = _read_json(solutions_path(site, base))
    if not res:
        raise RuntimeError(f'E184: no solutions for {site}; run --part solve')
    if not res.get('simulate', True):
        raise RuntimeError(f"E184 {site}: the null round's stop closed the site; nothing is simulated")
    gl = res['glomeruli']
    rows: List[dict] = []
    if stage == 'solutions':
        for name in SOLUTIONS:
            if name in res:
                rows += point_rows(site, name, gl, _scores_of(res, name), MULTIPLES, S_WIRINGS, 'solution', base)
        for c in res.get('perm_controls', []):
            rows += point_rows(site, c['name'], gl, _scores_of(res, c['name']), MULTIPLES, S_WIRINGS, 'perm_control',
                               base)
    elif stage == 'controls':
        k = points_of(site, base)['ridge']['multiple']
        if k is None:
            raise RuntimeError(f'{site}: the ridge has no held point')
        for c in res['label_controls']:
            rows += point_rows(site, f"label{c['draw']}", gl, np.asarray(c['scores'], dtype=float), [k], T_WIRINGS,
                               'label_control', base, half='held')
        for f in res['odor_folds']['folds']:
            rows += point_rows(site, f"fold{f['fold']}", gl, np.asarray(f['scores'], dtype=float), [k], S_WIRINGS,
                               'odor_fold', base)
    elif stage == 'record':
        pts = points_of(site, base)
        for name, p in pts.items():
            if p['multiple'] is not None:
                rows += point_rows(site, name, gl, _scores_of(res, name), [p['multiple']], T_WIRINGS, 'record_T',
                                   base, half='held')
        rec = point_of_record(pts)
        sc, k = _scores_of(res, rec), pts[rec]['multiple']
        for panel in RECORD_PANELS:
            rows += point_rows(site, rec, gl, sc, [k], S_WIRINGS + T_WIRINGS, 'record_panel', base, panel=panel,
                               half='')
        rows += point_rows(site, rec, gl, sc, [k], T_WIRINGS, 'record_fitted', FITTED_BASE, half='held')
    else:
        raise ValueError(stage)
    df = append_reads(rows)
    print(f'E184 points {stage} {site}: {len(rows)} reads listed ({len(df)} in the list)', flush=True)
    return df


def s_loss_of(tags: Mapping[str, str], perm_idx: Sequence[int] = ()) -> Optional[dict]:
    """A point's loss on S against half a from its four reads ({wiring: tag}; E136's loss on S's mean views), whether
    every hold was met and its constraint reading (the mean over S of half a's matched co-response); against E136's
    control form (the root of the mean over the permutations of `perm_idx` of the squared residuals) where given. None
    while a read is missing."""
    E0 = base_frame('fit')
    cols, co, held = {}, [], True
    for w, t in tags.items():
        res = read_values(t, w, 'fit')
        if res is None:
            return None
        cols[w] = res[0]
        co.append(res[1][f'co_matched_a_{w}'])
        held = held and res[2]
    A = np.array(list(cols.values()))
    fin = np.isfinite(A)
    with np.errstate(invalid='ignore', divide='ignore'):
        v = np.where(fin.any(axis=0), np.where(fin, A, 0.0).sum(axis=0) / fin.sum(axis=0), np.nan)
    out = dict(held=held, co_matched_a=float(np.mean(co)), values=v)
    if perm_idx:
        sq = [np.sum(residuals(E0, v, mean=E0.perm_means[k]) ** 2) for k in perm_idx]
        out['loss'] = float(np.sqrt(np.mean(sq)))
    else:
        out['loss'] = errors_of(E0, residuals(E0, v))['stage_error']
    return out


def points_of(site: str, base: str = BASE) -> Dict[str, dict]:
    """Each solution's (and odor-permuted control's) point from its reads on S: the multiple with the lowest loss with
    both rates held on all four wirings (a control's against its own permutations). RuntimeError while a read is
    missing."""
    rl = read_list()
    rl = rl[(rl['site'] == site) & (rl['base'] == base) & rl['stage'].isin(('solution', 'perm_control'))]
    res = _read_json(solutions_path(site, base))
    perm_of = {c['name']: c['perms'] for c in res.get('perm_controls', [])}
    out = {}
    for name, g in rl.groupby('solution'):
        rows = []
        for m, gm in g.groupby('multiple'):
            v = s_loss_of(dict(zip(gm['wiring'].astype(str), gm['tag'].astype(str))), perm_of.get(name, ()))
            if v is None:
                raise RuntimeError(f'{site} {name} x{m}: a read is missing')
            rows.append(dict(multiple=float(m), loss=v['loss'], held=v['held'], co_matched_a=v['co_matched_a']))
        ok = [r for r in rows if r['held']]
        best = min(ok, key=lambda r: (r['loss'], r['multiple'])) if ok else None
        out[str(name)] = dict(multiple=best['multiple'] if best else None, loss=best['loss'] if best else None,
                              curve=rows)
    return out


def point_of_record(pts: Mapping[str, dict]) -> str:
    """The strength solutions' point with the lowest loss on S (the earlier in STRENGTH_SOLUTIONS on a tie)."""
    have = [n for n in STRENGTH_SOLUTIONS if n in pts and pts[n]['loss'] is not None]
    if not have:
        raise RuntimeError('no strength solution has a held point')
    return min(have, key=lambda n: (pts[n]['loss'], STRENGTH_SOLUTIONS.index(n)))


# ---------------------------------------------------------------------------
# the classes and the outcome (pure: the score passes the values in)

def se_of(changes: Sequence[float], spread: float) -> float:
    """E136's standard error over wirings: the larger of half the spread and the SD of the per-wiring changes over 2."""
    ch = np.asarray(list(changes), dtype=float)
    return float(max(0.5 * float(spread), float(np.std(ch, ddof=1)) / 2.0 if len(ch) > 1 else 0.0))


def classes_of(v: Mapping) -> dict:
    """E184's classes of a point from its values (on T against half b unless named): 'change_T' per wiring (the point
    minus the base, megamat stage error), 'spread' (the family's), 'stage_change' (per stage, the mean change) and
    'stage_bars'; 'panel_change' and 'panel_bars' (held-out panels); 'folds_keep' (the odor folds' share of the fall
    where fitted); 'control_falls' (per control, its fall where not fitted, positive a fall); 'bands_kept';
    'change_T_without_aa' per wiring; 'fall_S' (where fitted, positive a fall); 'excess_change' (the co-response's
    excess, the point minus the base)."""
    ch = np.asarray(list(v['change_T']), dtype=float)
    mean_ch = float(ch.mean())
    se = se_of(ch, float(v['spread']))
    first = bool(mean_ch < -BAR and mean_ch < -IMPROVE_SE * se)
    fall = -mean_ch
    fails = []
    worse = [s for s, c in (v.get('stage_change') or {}).items() if c > float(v['stage_bars'][s])]
    if worse:
        fails.append(f'stages worse beyond their bars: {worse}')
    pw = [p for p, c in (v.get('panel_change') or {}).items() if c > float(v['panel_bars'][p])]
    if pw:
        fails.append(f'held-out panels worse beyond their bars: {pw}')
    if not v.get('panel_change'):
        fails.append('no held-out panel read')
    fk = v.get('folds_keep')
    if fk is None or not np.isfinite(float(fk)) or float(fk) < 0.5:
        fails.append(f'the odor folds keep {fk} of the fall where fitted (under 0.5)')
    cf = {k: float(x) for k, x in (v.get('control_falls') or {}).items()}
    beaten = [k for k, x in cf.items() if not fall > x + BAR]
    if beaten or not cf:
        fails.append(f'not beyond the controls by more than the bar: {beaten or "no control read"}')
    if not v.get('bands_kept', False):
        fails.append('a realism band left')
    wo = v.get('change_T_without_aa')
    aas = bool(first and wo is not None and -float(np.mean(np.asarray(list(wo), dtype=float))) <= BAR)
    fall_s = float(v.get('fall_S', np.nan))
    ex = float(v.get('excess_change', np.nan))
    return dict(change_T=mean_ch, se=se, first_clause=first, fails=fails, improves_and_holds=bool(first and not fails),
                megamat_only=bool((first and fails) or (not first and np.isfinite(fall_s) and fall_s > BAR)),
                aas_alone=aas, fall_S=fall_s, falls_where_fitted=bool(np.isfinite(fall_s) and fall_s > BAR),
                co_cost=bool(np.isfinite(ex) and ex > CO_SPREAD), excess_change=ex)


def outcome_of(identity_failed: bool, cls: Optional[Mapping], twin: Optional[Mapping] = None,
               null_closed: bool = False) -> dict:
    """The first outcome that applies (z, a, b, c, d), with (e) beside: the constrained twin's excess below the base's
    with no strength cost (`twin`: 'excess_change' negative and 'change_T_mean', its mean change of megamat's stage
    error on T, not above the bar)."""
    beside = {}
    if twin is not None:
        beside['e'] = bool(float(twin.get('excess_change', np.nan)) < 0
                           and float(twin.get('change_T_mean', np.nan)) <= BAR)
    if identity_failed:
        return dict(letter='z', beside=beside)
    if null_closed:
        return dict(letter='null_closed', beside=beside)
    if cls is None:
        return dict(letter=None, why='no class yet', beside=beside)
    if cls['improves_and_holds']:
        letter = 'a'
    elif cls['megamat_only']:
        letter = 'b'
    elif cls['aas_alone']:
        letter = 'c'
    elif not cls['falls_where_fitted']:
        letter = 'd'
    else:
        letter = 'b'
    out = dict(letter=letter, beside=beside)
    if cls.get('aas_alone') and letter != 'c':
        beside['c'] = True
    if not cls['first_clause'] and letter == 'b':
        out['why'] = 'falls where fitted; the first clause on T fails (OPEN_POINTS fall_without_T)'
    return out


# ---------------------------------------------------------------------------
# the score (no simulation)

def _t_errors(tags: Mapping[str, str], drop: Sequence[str] = ()) -> Optional[Dict[str, Dict[str, float]]]:
    """Per T wiring, the megamat errors of a point's read against half b (and with `drop`'s odors left out); None while
    a read is missing."""
    E0 = base_frame('held')
    out = {}
    for w, t in tags.items():
        res = read_values(t, w, 'held')
        if res is None:
            return None
        out[w] = errors_of(E0, residuals(E0, res[0]), drop)
    return out


def _t_co(tags: Mapping[str, str]) -> Optional[float]:
    """The constraint reading of a point's T reads against half b (the mean over T of half b's matched co-response)."""
    vals = []
    for w, t in tags.items():
        res = read_values(t, w, 'held')
        if res is None:
            return None
        vals.append(res[1][f'co_matched_b_{w}'])
    return float(np.mean(vals))


def _tags(rl: pd.DataFrame, stage: str, solution: str) -> Dict[str, str]:
    r = rl[(rl['stage'] == stage) & (rl['solution'] == solution)]
    return dict(zip(r['wiring'].astype(str), r['tag'].astype(str)))


def register_point(F, name: str, rl: pd.DataFrame, solution: str) -> None:
    """Registers a point with E136's score functions: its megamat reads on T and its panel reads (`load_run` by tag)."""
    by = {}
    for r in rl[(rl['solution'] == solution) & rl['stage'].isin(('record_T', 'record_panel'))].itertuples():
        by[(str(r.panel), str(r.wiring))] = str(r.tag)

    def loader(pt, claw_after=False):
        t = by.get((pt.panel, pt.wiring))
        return load_run(t) if t else None
    F.register_variant(name, loader)


def part_score(site: str, base: str = BASE) -> dict:
    """The classes and the outcome of a site's round from its reads (no simulation): every point on T against half b
    (megamat's stage error per wiring and per stage, without aa's entry beside, the co-response's excess against half
    b's ceiling), the point of record's held-out panels (E136's `score_panels`, against the family's on the eight
    wirings with E136's spreads) and APL16 bands (E136's `apl16_rows`), the odor folds' share of the ridge's fall on S,
    the controls' falls on T; score_<base>_<site>.json and score_points_<base>_<site>.csv."""
    lock = require_lock()
    res = _read_json(solutions_path(site, base))
    if not res:
        raise RuntimeError(f'E184: no solutions for {site}')
    if not res.get('simulate', True):
        rec = dict(site=site, base=base, outcome=outcome_of(False, None, null_closed=True), null_stop=res['null_stop'],
                   lock_sha256=lock['sha256'], time=_now(), host=_host(), **_commits())
        _write_json(out_dir() / f'score_{base}_{site}.json', rec)
        return rec
    rl = read_list()
    rl = rl[(rl['site'] == site)]
    pts = points_of(site, base)
    rec_name = point_of_record(pts)
    E8 = base_frame('held')
    base_err = {w: errors_of(E8, residuals(E8, E8.frame[w].to_numpy(dtype=float))) for w in S_WIRINGS + T_WIRINGS}
    base_err_aa = {w: errors_of(E8, residuals(E8, E8.frame[w].to_numpy(dtype=float)), (WITHOUT_ODOR,))
                   for w in T_WIRINGS}
    sd = lambda xs: float(np.std(np.asarray(list(xs), dtype=float), ddof=1))
    stages = E8.stages
    spread = sd(base_err[w]['stage_error'] for w in S_WIRINGS + T_WIRINGS)
    stage_bars = {s: sd(base_err[w][f'{s}_error'] for w in S_WIRINGS + T_WIRINGS) for s in stages}
    co_base_b = base_co(T_WIRINGS)['co_matched_b']
    unit = float(co_reading().rec['unit'])
    ceil_b = float(co_reading().rec['ceilings']['b']['ceiling'])
    excess = lambda x: max(0.0, (x - ceil_b) / unit)
    rows, per = [], {}
    for name in list(pts) + [f'label{d}' for d in range(1, N_LABEL_DRAWS + 1)]:
        st = 'label_control' if name.startswith('label') else 'record_T'
        tags = _tags(rl, st, name)
        if len(tags) != len(T_WIRINGS):
            continue
        te = _t_errors(tags)
        ta = _t_errors(tags, (WITHOUT_ODOR,))
        co = _t_co(tags)
        if te is None or ta is None or co is None:
            continue
        ch = [te[w]['stage_error'] - base_err[w]['stage_error'] for w in T_WIRINGS]
        per[name] = dict(change_T=ch, change_T_mean=float(np.mean(ch)),
                         change_T_without_aa=[ta[w]['stage_error'] - base_err_aa[w]['stage_error'] for w in T_WIRINGS],
                         stage_change={s: float(np.mean([te[w][f'{s}_error'] - base_err[w][f'{s}_error']
                                                         for w in T_WIRINGS])) for s in stages},
                         excess_change=excess(co) - excess(co_base_b), co_T=co)
        rows.append(dict(point=name, **{f'change_T_{w}': c for w, c in zip(T_WIRINGS, ch)},
                         change_T_mean=float(np.mean(ch)), co_T=co, excess_T=excess(co),
                         excess_change=per[name]['excess_change'],
                         multiple=(pts.get(name) or {}).get('multiple'), loss_S=(pts.get(name) or {}).get('loss')))
    s0 = errors_of(base_frame('fit'), residuals(base_frame('fit'), s_mean(base_frame('fit'), list(S_WIRINGS))))
    # the odor folds, on S against half a: the folds' own reads on their odors' entries, against the ridge's
    folds = None
    E0 = base_frame('fit')
    v0 = s_mean(E0, list(S_WIRINGS))
    r_base = residuals(E0, v0)
    rk = pts.get('ridge', {}).get('multiple')
    ridge_tags = rl[(rl['stage'] == 'solution') & (rl['solution'] == 'ridge') & (rl['multiple'] == rk)]
    rv = s_loss_of(dict(zip(ridge_tags['wiring'].astype(str), ridge_tags['tag'].astype(str)))) if rk else None
    if rv is not None:
        r_ridge = residuals(E0, rv['values'], weights=entry_weights(E0, v0))
        masks = odor_masks(E0.odors_of(), panel_odors_of(E0.odors_of()))
        pooled, held_all, ok = np.zeros(len(v0)), np.zeros(len(v0), dtype=bool), True
        for f in res['odor_folds']['folds']:
            fv = s_loss_of(_tags(rl, 'odor_fold', f"fold{f['fold']}"))
            if fv is None:
                ok = False
                break
            held = np.zeros(len(v0), dtype=bool)
            for o in f['odors']:
                held |= masks[o]
            pooled[held] = residuals(E0, fv['values'], weights=entry_weights(E0, v0))[held]
            held_all |= held
        if ok:
            l0 = float(np.sqrt(np.sum(r_base[held_all] ** 2)))
            lf = float(np.sqrt(np.sum(pooled[held_all] ** 2)))
            lr = float(np.sqrt(np.sum(r_ridge[held_all] ** 2)))
            folds = dict(loss0=l0, loss_folds=lf, loss_ridge=lr,
                         keep=(l0 - lf) / (l0 - lr) if l0 - lr > 0 else float('nan'))
    # the point of record's panels and bands, through E136's score functions
    panel_change, panel_bars, bands_kept = {}, {}, None
    with _e136() as F:
        vname = f'E184-{base}-{site}-{rec_name}'
        register_point(F, vname, rl, rec_name)
        pv = F.score_panels(vname, wirings=F.WIRINGS)
        fam = F.score_panels(F.FAMILY, wirings=F.WIRINGS)
        if len(pv) and len(fam):
            for key in F.HOLDS_PANELS:
                inp, pan, cond = key
                sel = lambda d: d[(d['input'] == inp) & (d['panel'] == pan) & (d['condition'] == cond)
                                  & d['wiring'].isin(F.WIRINGS)].set_index('wiring')['error']
                a, b = sel(pv), sel(fam)
                if len(a) == len(F.WIRINGS) and len(b) == len(F.WIRINGS):
                    k = '/'.join(key)
                    panel_change[k] = float((a - b.reindex(a.index)).mean())
                    panel_bars[k] = sd(b)
        a16 = F.apl16_rows(vname)
        f16 = F.apl16_rows(F.FAMILY)
        if len(a16):
            fam_ok = set(f16[f16['realism_flag'].astype(str).isin(('', 'nan', 'None', 'False'))]['wiring']) \
                if len(f16) else set(F.WIRINGS)
            flagged = a16[~a16['realism_flag'].astype(str).isin(('', 'nan', 'None', 'False'))]
            bands_kept = bool(not len(set(flagged['wiring']) & fam_ok)) and len(a16) == len(F.WIRINGS)
    # beside: the point of record at the fitted model (A1) on T against half b, against A1's own runs
    fitted = None
    ft = rl[rl['stage'] == 'record_fitted']
    ftags = dict(zip(ft['wiring'].astype(str), ft['tag'].astype(str)))
    te = _t_errors(ftags) if len(ftags) == len(T_WIRINGS) else None
    if te is not None:
        with _e136() as F:
            aruns = F.megamat_runs(FITTED_BASE, list(T_WIRINGS), 'held')
        if aruns:
            Ea = read_entries(aruns, 'held', stages=E8.stages)
            fb = {w: errors_of(E8, residuals(E8, Ea.frame[w].reindex(E8.frame.index).to_numpy(dtype=float)))
                  for w in T_WIRINGS}
            ch = [te[w]['stage_error'] - fb[w]['stage_error'] for w in T_WIRINGS]
            fitted = dict(change_T=ch, change_T_mean=float(np.mean(ch)),
                          value_T_mean=float(np.mean([te[w]['stage_error'] for w in T_WIRINGS])),
                          base_T_mean=float(np.mean([fb[w]['stage_error'] for w in T_WIRINGS])),
                          adds=bool(np.mean(ch) < -BAR and np.mean(ch) < -IMPROVE_SE * se_of(ch, spread)))
    controls = {n: -per[n]['change_T_mean'] for n in per if n in PERM_CONTROLS or n.startswith('label')}
    cls = None
    if rec_name in per:
        cls = classes_of(dict(change_T=per[rec_name]['change_T'], spread=spread,
                              stage_change=per[rec_name]['stage_change'], stage_bars=stage_bars,
                              panel_change=panel_change, panel_bars=panel_bars,
                              folds_keep=folds['keep'] if folds else None, control_falls=controls,
                              bands_kept=bool(bands_kept), change_T_without_aa=per[rec_name]['change_T_without_aa'],
                              fall_S=s0['stage_error'] - pts[rec_name]['loss'],
                              excess_change=per[rec_name]['excess_change']))
    out = dict(site=site, base=base, point_of_record=rec_name, points=pts, per_point=per, spread=spread,
               stage_bars=stage_bars, stage_bars_e183=STAGE_BARS_E183, panel_change=panel_change,
               panel_bars=panel_bars, bands_kept=bands_kept, folds=folds, controls=controls, loss_S_base=s0,
               fitted_model=fitted,
               classes=cls, sparse_in_e=dict(n=res['sparse']['n_in_e'], glomeruli=res['sparse']['in_e'],
                                             sparse=res['sparse']['glomeruli']),
               outcome=outcome_of(False, cls, per.get('constrained')), lock_sha256=lock['sha256'], time=_now(),
               host=_host(), **_commits())
    pd.DataFrame(rows).to_csv(out_dir() / f'score_points_{base}_{site}.csv', index=False)
    _write_json(out_dir() / f'score_{base}_{site}.json', out)
    print(f"E184 score {site}: point of record {rec_name}; outcome {out['outcome']}", flush=True)
    return out


def part_status(log=print) -> pd.DataFrame:
    """The read list's state by base, site and stage: listed, read (a row in a lane's reads table), claimed and not
    read, waiting (no simulation)."""
    rl = read_list()
    if not len(rl):
        log('E184: the read list is empty')
        return rl
    done = set(reads_table()['tag'].astype(str))
    claims = out_dir() / 'claims'
    rl = rl.assign(read=rl['tag'].astype(str).isin(done),
                   claimed=[(claims / str(t)).exists() for t in rl['tag']])
    tab = rl.groupby(['base', 'site', 'stage'], sort=False).agg(listed=('tag', 'size'), read=('read', 'sum'),
                                                                 claimed=('claimed', 'sum'))
    tab['in_hand'] = tab['claimed'] - tab['read']
    log(tab.to_string())
    return tab


# the reads' columns copied into variants.csv (the archive's params.csv keeps those in its PARAM_COLS)
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'wKCKC_scale', 'off_fixed_thr',
    'off_wAPLKC_scale', 'off_wKCAPL_scale', 'off_wAPLPN_scale', 'off_wPNAPL_scale', 'off_wKCKC_scale', 'rate_on',
    'rate_off', 'max_count_on', 'max_count_off', 'target_on', 'target_off', 'thr_factor', 'apl_factor', 'at_bound_thr',
    'at_bound_apl', 'hold_n_sims', 'factor_min', 'factor_max', 'input_sha256')


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json) with its stage, base, site, profile file (name and sha256), solution, multiple and glomerulus
    (the read list's), the hold's form and the family's saved run it started from (the run's record), and
    VARIANT_READ_COLUMNS from the tag's row of the reads (both conditions' absolute parameters, the rates, the hold's
    factors, the profile factor's range). The profile files are in results/.../profiles/. A run with no row in the reads
    is refused (no simulation)."""
    arch = Path(arch) if arch is not None else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        row = reads.loc[tag]
        get = lambda k: d.get(k) if d.get(k) is not None else (row[k] if k in row.index else None)
        r = dict(tag=tag, variant=tag, arm=get('profile'), part=get('stage'), base=get('base'), site=get('site'),
                 profile=get('profile'), profile_sha256=get('profile_sha256'), solution=get('solution'),
                 multiple=get('multiple'), glomerulus=get('glomerulus'), panel=get('panel'), wiring=get('wiring'),
                 read_half=get('half'), hold_form=d.get('hold_form'), start_run=d.get('start_run'), subdir='read',
                 model=d.get('model'), reading=d.get('reading', 'read'))
        r['kind_words'] = (f"{r['base']} with the profile {r['profile']} at {SITES.get(str(r['site']), r['site'])} "
                           f"(E183's runner, raw scores as factors over the boutons' mean), on the {r['panel']} input, "
                           f"wiring {r['wiring']}, from the base's saved run, both response counts held at its own "
                           f"({r['hold_form']}'s hold)")
        for c in VARIANT_READ_COLUMNS:
            r[c] = row.get(c) if c in row.index else None
        r.update(host=row.get('host'), lane=row.get('lane'), time=row.get('time'), lock_sha256=row.get('lock_sha256'),
                 queue_commit=row.get('queue_commit'), pyolfsysm_commit=row.get('pyolfsysm_commit'))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    p = Path(out) if out is not None else out_dir() / 'variants.csv'
    df.to_csv(p, index=False)
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=['lock', 'launch', 'map', 'read', 'entries', 'identity', 'solve', 'points', 'score',
                             'status', 'variants'])
    ap.add_argument('--stage', default=None, help="map: x2|half; points: solutions|controls|record")
    ap.add_argument('--stages', nargs='*', default=None, help='read, entries: the read list stages to take')
    ap.add_argument('--site', default=None, choices=sorted(SITES))
    ap.add_argument('--sites', nargs='*', default=None)
    ap.add_argument('--base', default=BASE)
    ap.add_argument('--mode', default=None, choices=['move', 'null'])
    ap.add_argument('--arms-csv', default=None)
    ap.add_argument('--from-e183', action='store_true', help="launch: design item 0 on E183's score_arms.csv")
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB)
    ap.add_argument('--allow-missing', action='store_true')
    args = ap.parse_args(argv)
    if args.part == 'lock':
        write_lock()
    elif args.part == 'launch':
        part_launch(args.mode, args.sites, args.arms_csv, args.from_e183)
    elif args.part == 'map':
        part_map(args.stage or 'x2', args.base)
    elif args.part == 'read':
        if not args.lane:
            raise SystemExit('--lane')
        part_read(args.lane, args.stages, args.sites, args.reverse, args.reclaim, args.max_rss_gb)
    elif args.part == 'entries':
        part_entries(args.stages)
    elif args.part == 'status':
        part_status()
    elif args.part == 'variants':
        print(f'E184 variants.csv: {len(write_variants())} runs', flush=True)
    elif args.part == 'identity':
        rec = identity_entries(base_runs(args.base, S_WIRINGS), 'fit')
        rec.update(time=_now(), host=_host(), **_commits())
        _write_json(out_dir() / 'identity_entries.json', rec)
        print(f"E184 identity: loss {rec['loss_entries']:.6f} by the entries, {rec['loss_e136']:.6f} by E136's "
              f"StageLoss, largest difference {rec['max_abs_diff']:.2e}: {'exact' if rec['exact'] else 'FAILED'}",
              flush=True)
    elif args.part in ('solve', 'points', 'score'):
        if not args.site:
            raise SystemExit('--site')
        if args.part == 'solve':
            part_solve(args.site, args.base, args.allow_missing)
        elif args.part == 'points':
            part_points(args.stage or 'solutions', args.site, args.base)
        else:
            part_score(args.site, args.base)


if __name__ == '__main__':
    main()

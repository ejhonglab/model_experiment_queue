#!/usr/bin/env python3
"""E190, the per-glomerulus gains to and from APL fitted at every site, alone and jointly (experiment_priorities.md
E190; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-17 09:13; moved in by hal 2026-12-17
09:33 as first, on Tom's ruling of 2026-12-14 11:20 and his word of 11:50, restated 2026-12-17 09:12; the planner's
full text in the shared directory's notes/E190_entry_planner.md). A fit; no input factor; no olfsysm change. Only
Pratyush's hemibrain in the model (his male CNS tables only for the comparison with counted synapses).

The base, the wirings and the halves are the screen's (E183): the unrefitted family F on its eight wirings (S = real,
P1, P2, M1; T = P3, P4, M2, M3), half a the fit half and half b the held-out half. Every read starts from the base's
saved megamat run and holds its two response counts (E139's hold, E161's `hold_arm`), through E183's runner (its
`base_weights`, `arm_weights`, `hold_and_run`), E184's panel path (`hold_and_run_panel`) and E187's local contexts
(`hold_and_run` in L0 and G), unchanged. A read's free gains are raw log-gains by glomerulus at one or more of the five
sites (E183's forms, each factor divided by its mean over the site's units; two sites on one cell, APL->KC and
APL->claw, multiply, the product divided by its mean), written as profile files in the screen's format with their
sha256 in the read list.

The read list (results/E190_glomerulus_apl_site_fits/read_list.csv) holds every read, in order, with its step, cell,
context, profiles (site -> file and sha256), panel, wiring and half; lanes take its reads by claims
(results/.../claims/<tag>/), forward or from the far end, and read it again when they reach its end, so that reads
listed meanwhile (the probes, the fits' steps) are taken. `--part plan` lists step 1 (the maps and the counted arms,
as the lock fixes them) and step 2 (each site's probes once its map is in); `--part advance` (piece 2) lists the fits'
steps. Nothing is listed beyond READ_CAP or a wave's budget.

Steps (the entry's Design):
- step 0, no simulation (`part_step0`): E184's map at APL->bouton against every saved read at that site (E183's,
  E184's, E188's and E189's arms), its first-order predicted change against the read one, by dose; the guard's values
  and spreads of record (E139's class on the eight wirings against all the flies); the fold assignment; for each cell
  whose maps are in, the map's first-order fall where fitted and on odors left out, for the true flies and for the 20
  permutations (written before the cell's first step is listed);
- part I (`part_identity`), 4 reads on P3, keyed by the lock's sha256: every score 0 at all five sites returns the
  family's saved megamat run (0 differing counts, both factors 1); E184's sparse point through this path returns E184's
  saved read; every score 0 in L0 and in G returns each context's saved base (E162's U0, E185's ch-own-b100);
- step 1, the maps (288 reads): each free glomerulus at x2 at bouton->APL, KC->APL, APL->KC and APL->claw, in that
  order, on the hemibrain wiring and M1; beside, on T, the counted weights evened and sharpened by glomerulus at
  bouton->APL and APL->claw (E189's forms, 16 reads);
- step 2, the probes (at most 163 reads): at each site, its eight largest map columns at x2 in L0 and G on the
  hemibrain wiring and M1, and a context's base there where it is not saved;
- steps 3 to 7 and the score: piece 2 (`part_advance`, `part_score`).

Parts (CLI `--part`): lock; step0; identity [--which zero sparse L0 G]; plan; read --lane <host>-<n> [--steps ...]
[--reverse] [--max-rss-gb G]; list; advance; score.

Outputs: results/E190_glomerulus_apl_site_fits/ (lock.json, profiles/, read_list.csv, identity_P3.json,
reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, entries/, step0*.{json,csv},
unit_potentials/); runs in outputs/E190_glomerulus_apl_site_fits/read/ and the archive's
data/model_outputs/E190.../read/ (E134's step-3 layout, with <tag>_factors.parquet, <tag>_boutons.parquet and, in a
local context, <tag>_unit_potentials.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part lock      # from a clean worktree; commit
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 coordination/mem_guarded.sh 8 \\
        ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part identity
    ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part plan      # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E190_glomerulus_apl_site_fits --part read --lane <host>-<n> [--reverse] [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part step0     # no simulation
    ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part advance   # no simulation
    ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part score
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import re
import socket
import sys
import time
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E190_glomerulus_apl_site_fits'
SCRIPT = 'experiments/E190_glomerulus_apl_site_fits.py'
LOCK_COPY = H.HERE / 'experiments' / 'E190_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-17 09:13'
CANONICAL_NAME = 'the per-glomerulus gains to and from APL fitted at every site, alone and jointly'
ENTRY = ("experiment_priorities.md item E190 (planned by " + PLANNER + "; moved in by hal 2026-12-17 09:33 as first, "
         "on Tom's ruling of 2026-12-14 11:20 and his word of 11:50, restated 2026-12-17 09:12; verbatim in "
         "notes/E190_entry_planner.md, section 3)")
SPEC_NOTE = 'notes/E190_entry_planner.md'
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
BASE = 'F'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0
IDENTITY_WIRING = 'P3'
READ_CAP = 2400

# the five sites (E183's SITES keys); the four mapped here, in the entry's order; APL->bouton's map is E184's
SITES: Tuple[str, ...] = ('aplbouton', 'boutonapl', 'aplkc', 'aplclaw', 'kcapl')
MAP_SITES: Tuple[str, ...] = ('boutonapl', 'kcapl', 'aplkc', 'aplclaw')
E184_SITE = 'aplbouton'
SITE_WORDS: Dict[str, str] = {
    'aplbouton': 'APL->bouton by glomerulus',
    'boutonapl': 'bouton->APL by glomerulus',
    'aplkc': "APL->KC by the claws' glomeruli (E75's cell form)",
    'aplclaw': "APL->claw, each claw by its own glomerulus",
    'kcapl': "KC->APL by the claws' glomeruli (the cell form on KC->APL)",
}
# the seven cells: the five sites alone, the joint cell (180 gains) and the counted-profile cell (15 scalars)
CELLS: Tuple[str, ...] = SITES + ('joint', 'counted')
# the contexts of a read and the E171 base each starts from
CONTEXTS: Tuple[str, ...] = ('F', 'L0', 'G', 'K0', 'A1')
CONTEXT_BASE: Dict[str, str] = {'F': 'F', 'L0': 'F', 'G': 'F', 'K0': 'K', 'A1': 'A1'}
LOCAL: Tuple[str, ...] = ('L0', 'G')
CONTEXT_WORDS: Dict[str, str] = {
    'F': "the unrefitted family under one APL (E183's runner)",
    'L0': ("APL as the hemibrain's 529 arbor units, uncoupled (E162's U0, through E187's `hold_and_run`)"),
    'G': ("one APL unit per glomerulus on its own channel (E185's ch-own-b100, through E187's `hold_and_run`)"),
    'K0': "the family without its breadth weighting of APL->KC (E161's K0, E171's base K)",
    'A1': "the fitted model (E136's A1 at its fitted point, E171's base A1)",
}

# the wirings and the map
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
ALL_WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
MAP_WIRINGS: Tuple[str, ...] = ('real', 'M1')
MAP_DOSE = 2.0
S_MAX = float(np.log(4.0))
N_PROBE = 8
COUNTED_SITES: Tuple[str, ...] = ('boutonapl', 'aplclaw')
COUNTED_KINDS: Tuple[str, ...] = ('Ev', 'Sh')
# the sparse point of E184 (its point of record at APL->bouton) that part I reads again
E184_SPARSE_PROFILE = 'E184p-aplbouton-sparse-x1'
E184_SPARSE_TAG = f'F-{E184_SPARSE_PROFILE}_{PANEL}_{IDENTITY_WIRING}'
IDENTITIES: Tuple[str, ...] = ('zero', 'sparse', 'L0', 'G')

# the fits (piece 2; fixed here so that the lock holds them before any read)
STEP_SIZES: Tuple[float, ...] = (0.5, 1.0, 2.0)
CANDIDATES: Tuple[str, ...] = ('ridge', 'free')
FREE_RATIO = 4.0          # the free candidate scaled so that each site's factor has a 90th over 10th percentile of 4
MAX_STEPS = 3
MIN_STEP_FALL = 0.005
PERM_MAX_STEPS = 2
N_LABEL_DRAWS = 5
LABEL_FIRST_SEED = 2026121701
DRAW_BAND = 0.25
N_FOLDS = 4
MAX_CONTROL_POINTS = 3
MAX_CONTEXT_POINTS = 4
MAX_CONTEXT_FITS = 2
MAX_CONFIRM_POINTS = 2

# the bars and the values of record (the entry's)
BAR = 0.020
SE_TIMES = 2.0
STAGE_BARS: Dict[str, float] = {'pn_dendrite': 0.045, 'pn_bouton': 0.015, 'kc_claw': 0.017, 'kc_soma': 0.057}
PANEL_BARS: Dict[str, float] = {'validation2': 0.038, 'mixtures (control)': 0.027, 'apl16 somata, APL on': 0.051,
                                'apl16 somata, APL off': 0.090}
FAMILY_S_A = 0.975        # the loss at the family: S's mean views against half a
FAMILY_T_B = 1.049        # T against half b, the mean of the per-wiring values (of record)
FAMILY_T_A = 0.991
FAMILY_S_A_MEAN = 0.988
FAMILY_ALL8 = 0.918
FAMILY_ALL8_SPREAD = 0.020
FITTED_MODEL = 0.934
SCALAR_OF_RECORD_T_B = -0.011
# the guard's values and spreads as the planner read them from E189's writeup_views_all8.csv; step 0 writes them of
# record (step0_guard.json), and the classes read step 0's
GUARD_PLANNER: Dict[str, Dict[str, float]] = {'pn_bouton': dict(value=1.038, spread=0.036),
                                              'kc_claw': dict(value=0.762, spread=0.013),
                                              'kc_soma': dict(value=1.040, spread=0.052)}
PROBE_R_MIN = 0.7
PROBE_SIZE: Tuple[float, float] = (0.5, 2.0)

# the waves (the entry's design steps) and their budgets; each listed read's step belongs to one wave
WAVES: Dict[str, dict] = {
    '1': dict(words='maps at four sites; counted weights evened and sharpened', budget=304, steps=('map', 'counted')),
    '2': dict(words='probes in L0 and G, and a context base where not saved', budget=163, steps=('probe', 'base')),
    '3': dict(words='the fits of seven cells (the steps, the guarded steps)', budget=504, steps=('fit', 'guarded')),
    '4': dict(words="each cell's points on T against both halves", budget=84, steps=('onT',)),
    '5': dict(words='controls: odor folds, label draws, fits to odor-permuted flies', budget=396,
              steps=('fold', 'label', 'perm', 'permT')),
    '67': dict(words='contexts (transplants, a context\'s own fit) and confirmation (panels, refits without each '
                     'fold, the fit made again at the fitted model)', budget=876,
               steps=('transplant', 'ctxmap', 'ctxfit', 'ctxT', 'ctxfold', 'panel', 'refit', 'a1map', 'a1fit')),
}
STEP_WAVE: Dict[str, str] = {s: w for w, d in WAVES.items() for s in d['steps']}

DEFINITIONS: Dict[str, str] = {
    'base': ("the unrefitted family (E183's F) on its eight wirings; S is real, P1, P2, M1 and T is P3, P4, M2, M3; half "
             "a the fit half and half b the held-out half"),
    'sites': ("APL->bouton, bouton->APL, APL->KC by the claws' glomeruli, APL->claw by the claw's own glomerulus and "
              "KC->APL by the claws' glomeruli (E183's forms, each factor divided by its mean)"),
    'free_gains': ("one log-gain a site for each of the 36 glomeruli with 20 or more claws and ORN data (E184's list), "
                   "within +-ln 4; the breadth exponent stays 2; a glomerulus whose map read fails its hold stays at 1"),
    'hold': "E139's, at the base's own two response counts on every read (E161's hold_arm)",
    'loss': ("E136's megamat stage error on strength by odor (E139's measure), on S's mean views against half a (the "
             "family 0.975)"),
    'map': ("E184's: each free glomerulus at x2 on the hemibrain wiring and M1 (72 reads a site), the column the change "
            "of the entries per unit log-gain, the mean over the two wirings, taken as each S wiring's change; "
            "APL->bouton's is E184's on hand (with its central differences); no second one-glomerulus map is read"),
    'step': ("two candidates solved from the cell's map at its current point: 'the ridge's', E184's ridge with its "
             "strength chosen by leaving one megamat odor out; 'the free one', the bounded least squares (no ridge), "
             "scaled so that each site's factor has a 90th over 10th percentile of 4 over the site's units (the "
             "screen's dose 1); each simulated on S at 0.5, 1 and 2 times its log-gains (24 reads)"),
    'accept': ("the lowest simulated loss, if below the current point's; the map is then corrected so that it returns "
               "that step's simulated change of S's mean views (a secant update, rank one); no second one-glomerulus "
               "map is read"),
    'fit': ("at most three steps; it ends when no simulated point lowers the loss, or after a step that lowers it by "
            "under 0.005"),
    'cells': ("the five sites, 36 gains each; the joint cell, all five sites' 180 gains on the five maps side by side; "
              "the counted-profile cell"),
    'counted_cell': ("three scalars a site, 15 in all, on profiles that use no megamat odor and no fly: the log of the "
                     "site's mean counted weight per bouton or claw of the glomerulus, the glomerulus's drive over the "
                     "27 stimuli megamat's read leaves out, and the log of its claws; one candidate a step, 12 reads"),
    'points': ("the point of record (the lowest simulated loss of its fit); the ridge's point (the ridge candidate's "
               "lowest at step 1); the guarded point (the lowest simulated loss among points inside the wall)"),
    'wall': ("on S's mean views against half a, no megamat stage's error over all views above the family's by more than "
             "that stage's spread; where a cell falls where fitted and no simulated point is inside, one step is solved "
             "with the rise held under the spread (E184's constrained solve) and simulated: 12 reads"),
    'label_draws': ("a point's gains permuted among the 36 glomeruli, five draws by E188's rule (correlation with the "
                    "point within +-0.25), the same permutation at every site"),
    'odor_folds': ("megamat's odors in E184's four folds; a fold's step is the ridge's first step solved without its "
                   "odors' entries, simulated on S at the fit's accepted size"),
    'perm_fits': ("the cell's fit made against half a with odor labels permuted (E136's control form, its 20 "
                  "permutations in two sets of ten), the free candidate, at most two steps: 24 reads each"),
    'contexts': ("L0 and G (E187's); K0, the family without its breadth weighting (E161's); the fitted model (E136's "
                 "A1)"),
    'probe': ("at each site, the eight glomeruli with the largest map columns, at x2 in L0 and in G on the hemibrain "
              "wiring and M1, against the same columns under one APL"),
    'readings': ("T against half b (of record; the family 1.049), T against half a (0.991), S against half a (0.988 as "
                 "the wirings' mean), and the eight wirings against all the flies (0.918, spread 0.020)"),
    'budget': "2,400 reads at most; anything the entry leaves open is written here as an open point with the choice made",
}
CLASSES: Dict[str, str] = {
    'falls_where_fitted': "the loss on S's mean views against half a is under 0.975 by more than 0.020",
    'holds_on_T': ("megamat's stage error on T falls by more than 0.020 and twice its standard error against half b, "
                   "and likewise against half a"),
    'holds_on_odors': ("the folds' pooled fall on their own odors' entries is at least half the fit's first step's fall "
                       "on the same entries (E184's rule)"),
    'specific': ("the fall on T against half b is beyond that of at least four of the five label draws by more than "
                 "the bar (E188's rule)"),
    'beyond_permuted': ("on T with the labels as recorded, the fall is larger than each permuted fit's by more than the "
                        "bar"),
    'permuted_fitted_as_far': "each permuted fit's fall on its own flies is at least the true fit's where fitted",
    'passes_guard': ("E139's class on the eight wirings is 'improves', not 'strength at another view's cost'"),
    'holds_on_panels': ("no held-out panel's KC-soma error worse beyond its bar (validation2 0.038, the mixtures 0.027, "
                        "the APL16 somata 0.051 with APL on and 0.090 with APL off), and every band kept"),
    'improves_and_holds': 'every class above',
    'megamat_only': ("holds on the other wirings and flies and fails a later one; the note names which"),
    'where_fitted_only': "falls where fitted and does not hold on T",
    'joint_adds': ("its fall exceeds the best single site's by more than the bar, where fitted, and the same on T"),
    'local_changes': "E187's class for a transplanted point",
    'probe_differs': ("the probed columns' correlation with one APL's is under 0.7, or their size is outside 0.5 to 2 "
                      "times one APL's"),
    'unchanged': ("'stands in for the breadth weighting', 'adds to the fitted model', 'aa's alone', 'the scalar does as "
                  "much': E183's, E184's and E189's, unchanged (the scalar of record, APL->bouton x0.155, is -0.011 on "
                  "T against half b)"),
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c), (d) that applies; the others beside',
    'z': 'An identity fails (1 in 30). It stops.',
    'a': ('A point improves and holds (1 in 15). It goes to Tom and Yang as a candidate to re-incorporate, with its gains '
          'against the counted synapses and its read at the fitted model. No base is named.'),
    'b': ('Megamat only (3 in 10). A point holds on the other wirings and flies and fails on odors, on labels, at the '
          'guard or at a panel.'),
    'c': 'Where fitted only (1 in 2). Cells fall where fitted and no point holds on T against both halves.',
    'd': 'No cell falls where fitted beyond the bar (1 in 10). The gains cannot fit even megamat\'s own odors.',
    'e': ('The joint fit adds where fitted (1 in 2), and on T (1 in 10). If it adds on T, the joint fit is made again '
          'without each site in turn, as a new listing in the lock.'),
    'f': ('A context opens (1 in 4): a local APL or the missing breadth weighting changes what a gain does, and that '
          'context\'s own fit runs.'),
    'g': ('The guard binds (1 in 4): a point that holds on T is "strength at another view\'s cost", and its guarded '
          'point keeps under half of the fall.'),
    'h': 'The counted-profile cell holds on T (1 in 12).',
    'i': 'The permuted flies are fitted as far (3 in 5). The fall where fitted is then what the gains do for any labels.',
    'j': 'A point adds to the fitted model (1 in 25).',
    'closes': ("With (b), (c) or (d), and no context's fit improving, static gains by glomerulus to and from APL are "
               "closed for the megamat stage error at the family: fitted at every site, alone, jointly, inside a local "
               "APL and without the breadth weighting. No further fit of them follows from this entry."),
}
REALISM: Tuple[str, ...] = (
    "The four bands for every APL16 read of step 7, with any flag posted as 'Realism flag:'. Megamat reads carry no band.",
    "Megamat's response rates are held at the family's counts on every read (0.0915 with APL on, the flies' 0.0915). A "
    "hold that ends at a bound gives no class, and each read's factor on APL is reported.",
    "Hard to defend, named in advance: a static APL weight by glomerulus with no measured correlate (a correlation under "
    "0.5 with the site's counted synapses in both brains); any gain at +-ln 4; in G, 54 compartments by glomerulus "
    "(E185's).",
    "The counted range between glomeruli is 15-fold at APL->bouton in the hemibrain. The gains multiply the counted "
    "weights, so each point's resulting range is given beside it.",
)
# where the entry is silent and this code chose
STATEMENTS: Tuple[str, ...] = (
    "A read's weights: E183's arm_weights of one raw part a site with free gains (Part(site, site, 'raw')) on E183's "
    "base_weights of the context's base (F for F, L0 and G; K for K0; A1 for A1); a site with every score 0 has the "
    "factor 1 exactly; APL->KC and APL->claw share the cell wAPLKC_unscaled, so the joint cell's factor there is the "
    "product of the two sites' factors divided by its mean (E183's arm_weights).",
    "Every read holds the start run's two response counts: in F, K0 and A1 through E184's hold_and_run_panel (E183's "
    "hold_and_run on megamat), in L0 and G through E187's hold_and_run (its context_check against E187's lock), "
    "unchanged.",
    "Part I is keyed by the lock's sha256 (or one it was amended from), not by olfsysm's build hash, so that one record "
    "serves every host; every read waits until all four identities are exact, and a failed one stops every lane "
    "(outcome (z)).",
    "Part I 'zero': every score 0 at all five sites through point_weights (the new path, five zero parts), against the "
    "family's saved megamat run on P3: 0 differing spike counts and responses with APL on and off, both factors "
    "exactly 1, the weights the base's (E189's identity_b_record).",
    "Part I 'sparse': E184's sparse point (its profile file E184p-aplbouton-sparse-x1, the sha256 E184's read list "
    "holds) at APL->bouton through this path on P3, against E184's saved read F-E184p-aplbouton-sparse-x1_megamat_P3 "
    "(made on atlas): 0 differing counts and responses and both conditions' held parameters the saved read's (E188's "
    "identity_record).",
    "Part I 'L0' and 'G': every score 0 through E187's local path on P3 against E162's U0_megamat_P3 and E185's "
    "ch-own-b100_megamat_P3 (E187's identity_record).",
    "Step 1's map reads are listed in the entry's site order (bouton->APL, KC->APL, APL->KC, APL->claw), per glomerulus "
    "in E184's order of the free glomeruli, per wiring (the hemibrain wiring, then M1); the 16 counted reads follow. "
    "Lanes read forward or from the far end.",
    "The map of a site is E184's build_map form on this experiment's reads: the family's S runs against half a give r0 "
    "(E184's cached base frame), each map read's entries on its wiring against half a, the column per unit log-gain "
    "(ln 2) the mean over the two wirings, the co-response's gradient beside (E170's reading).",
    "A probe's glomeruli: E184's neg_glomeruli rule (the eight largest norms of a glomerulus's column of the weighted "
    "map, the first by name on a tie). A site's probes are listed once its 72 map reads are all saved and load.",
    "A context's base on the hemibrain wiring and M1 is its saved read where one is (E162's U0 on T and the hemibrain "
    "wiring; E185's ch-own-b100 on T), otherwise read through this path with every score 0 (step 'base': L0 on M1, G "
    "on the hemibrain wiring and M1).",
    "A read listed as done whose run does not load (after the NFS folder is opened again) stops the advance and the "
    "score: nothing is decided on a missing read.",
)
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='counted_weights', point="'APL's counted weights evened and sharpened by glomerulus' at bouton->APL and "
                                     "APL->claw (E189's forms)",
         chosen=("the counted weight of a glomerulus is the mean of E83's wnorm (the hemibrain's counted synapses "
                 "normalized, before the breadth weighting) over its boutons (bouton->APL: wPNAPL, the same on every "
                 "wiring) or over its claws on the wiring read (APL->claw: wAPLKC by the claw's glomerulus, which "
                 "differs between wirings); Ev scores -ln of it and Sh +ln of it (0 where the mean is 0), as E189's "
                 "evened_profile and sharpened_profile; on APL->claw one file per T wiring"),
         why=("E189's forms make the means equal (Ev) or square them (Sh) on the wiring read; the claws' glomeruli are "
              "dealt again on the permuted wirings, so their counted means by glomerulus differ by wiring")),
    dict(id='probe_columns', point="'the eight glomeruli with the largest map columns'",
         chosen="E184's neg_glomeruli on the site's map (the norm of the column of the weighted strength map)",
         why="E184's rule for its eight largest"),
    dict(id='identities_all', point='which reads wait on which identity',
         chosen="every read waits on all four of part I (and, for K0, A1 and the panels, on the identities of record "
                "E189 names: E183's part I of K, E171's of A1, E183's panel identities)",
         why="(z) stops the experiment"),
    dict(id='free_scaling', point="'scaled so that each site's factor has a 90th over 10th percentile of 4'",
         chosen=("the free candidate's log-gains at each site multiplied by the one factor that gives the site's factor "
                 "(E183's log_units over the site's units on the hemibrain wiring) a 90th over 10th percentile of 4 "
                 "(E183's dose_scale); a site whose gains are all 0 is left at 0; the scaled gains are clipped to "
                 "+-ln 4"),
         why="the screen's dose 1, on the wiring whose counted synapses are the hemibrain's"),
)

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


# ---------------------------------------------------------------------------
# folders and records

def out_dir() -> Path:
    """<shared>/results/E190_glomerulus_apl_site_fits/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def profiles_dir() -> Path:
    """results/E190_glomerulus_apl_site_fits/profiles/ (created): the profile files E183's runner reads."""
    d = out_dir() / 'profiles'
    d.mkdir(parents=True, exist_ok=True)
    return d


def entries_dir() -> Path:
    d = out_dir() / 'entries'
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    base = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs() -> List[Path]:
    """The local run folder and the archive's (outputs/E190.../read/, data/model_outputs/E190.../read/)."""
    if 'local' in DIRS:
        return [local_dir('read')]
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def identity_path(wiring: str = IDENTITY_WIRING) -> Path:
    return out_dir() / f'identity_{wiring}.json'


def fresh(*dirs: Path) -> None:
    """E187's `fresh` (E188's, E189's): each folder opened again so that the NFS client revalidates it (atlas caches a
    'not found' for up to 30 min)."""
    _e187().fresh(*dirs)


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _json_default(x):
    return x.item() if hasattr(x, 'item') else str(x)


def _js(x):
    return json.loads(json.dumps(x, default=_json_default))


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_js(obj), indent=1) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(Path(path).read_text()) if Path(path).exists() else {}


def _put_parquet(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp)
    os.replace(tmp, path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = out_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    flat = df.copy()
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list, tuple))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(_js(x)) if isinstance(x, (dict, list, tuple)) else x)
    flat.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _sha_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def rss_gb() -> float:
    """This process's resident memory now (GB, /proc/self/status's VmRSS)."""
    try:
        for line in Path('/proc/self/status').read_text().splitlines():
            if line.startswith('VmRSS:'):
                return float(line.split()[1]) / 1024 ** 2
    except OSError:
        pass
    return float('nan')


def _e136():
    from experiments import E136_stage_population_fit as F
    return F


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


def _e162():
    from experiments import E162_local_apl as E162
    return E162


def _e171():
    from experiments import E171_oracle_coresponders_stages as E171
    return E171


def _e183():
    from experiments import E183_glomerulus_apl_screen as E183
    return E183


def _e184():
    from experiments import E184_glomerulus_apl_fit as E184
    return E184


def _e187():
    from experiments import E187_glomerulus_gains_local_apl as E187
    return E187


def _e188():
    from experiments import E188_permuted_control_redrawn as E188
    return E188


def _e189():
    from experiments import E189_bouton_draws_fall as E189
    return E189


def _family_module():
    from experiments import E139_normalization_ladder as E139
    return E139.e136()


# ---------------------------------------------------------------------------
# names

NAME_OK = set('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-')


def _name(name: str) -> str:
    if not name or not set(name) <= NAME_OK:
        raise ValueError(f'{name!r}: a label or profile name is ASCII letters, digits and - (E183\'s NAME_RE)')
    return name


def read_tag(context: str, label: str, panel: str, wiring: str) -> str:
    """'<context>-<label>_<panel>_<wiring>' (ASCII; E183's '<arm>_<panel>_<wiring>'), e.g.
    'F-E190m-boutonapl-DM2-x2_megamat_real'."""
    if context not in CONTEXTS:
        raise ValueError(f'{context=}')
    return f'{context}-{_name(label)}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str, str]:
    """(context, label, panel, wiring) of a read tag."""
    arm, panel, wiring = str(tag).rsplit('_', 2)
    context, label = arm.split('-', 1)
    if read_tag(context, label, panel, wiring) != tag:
        raise ValueError(f'{tag=}')
    return context, label, panel, wiring


def mult_label(m: float) -> str:
    """A multiple as an ASCII label: 0.5 -> '0p5', 1 -> '1', 2 -> '2' (E184's)."""
    return f'{float(m):g}'.replace('.', 'p').replace('-', 'm')


def map_label(site: str, glomerulus: str, dose: float = MAP_DOSE) -> str:
    """'E190m-<site>-<glomerulus>-x<dose>': a map read's label and profile name."""
    return _name(f'E190m-{site}-{glomerulus}-x{mult_label(dose)}')


def counted_label(site: str, kind: str) -> str:
    """'E190c-<site>-<kind>': a counted arm's label (its profile per wiring at APL->claw: '<label>-<wiring>')."""
    return _name(f'E190c-{site}-{kind}')


# ---------------------------------------------------------------------------
# the free glomeruli and the counted profiles

def e184_lock() -> dict:
    """E184's committed lock (its free glomeruli and their claws)."""
    return json.loads(_e184().LOCK_COPY.read_text())


def free_glomeruli() -> List[str]:
    """E184's 36 free glomeruli, in its lock's order (sorted)."""
    return [str(g) for g in e184_lock()['free_glomeruli']]


def counted_means_boutons(w: pd.Series, glomeruli: Sequence[str]) -> pd.Series:
    """The mean counted weight per bouton of each glomerulus (E189's `counted_means` on a bouton-indexed weight)."""
    return _e189().counted_means(w, glomeruli)


def counted_means_claws(w: pd.Series, W: pd.DataFrame, glomeruli: Sequence[str]) -> pd.Series:
    """The mean counted weight per claw of each glomerulus (claws indexed as the cell, their glomerulus E75's
    `claw_glomeruli`), 0 for a glomerulus with no claw on the wiring."""
    from experiments import E75_glomerulus_apl_profile as E75
    cg = E75.claw_glomeruli(W).reindex(w.index)
    if cg.isna().any():
        raise ValueError('claws of the weights missing from W')
    m = pd.Series(w.to_numpy(dtype=float), index=cg.astype(str).to_numpy()).groupby(level=0).mean()
    return m.reindex([str(g) for g in glomeruli]).fillna(0.0).astype(float).rename('mean')


def counted_profile(means: pd.Series, kind: str) -> pd.Series:
    """Ev (E189's `evened_profile`) or Sh (`sharpened_profile`) of the counted means."""
    E189 = _e189()
    if kind == 'Ev':
        return E189.evened_profile(means)
    if kind == 'Sh':
        return E189.sharpened_profile(means)
    raise ValueError(f'{kind=}')


def counted_inputs(wirings: Sequence[str] = T_WIRINGS) -> dict:
    """The counted means of the counted arms: bouton->APL from E83's wnorm['wPNAPL'] (checked the same on every wiring
    given), APL->claw from wnorm['wAPLKC'] per wiring (OPEN_POINTS 'counted_weights')."""
    from experiments import E83_cross_wiring_fit as E83
    free = free_glomeruli()
    out = {'boutonapl': None, 'aplclaw': {}}
    shas = {}
    for w in wirings:
        P = E83.wiring_parts(w)
        wn, W = P['wnorm'], P['W']
        mb = counted_means_boutons(wn['wPNAPL'], free)
        if out['boutonapl'] is None:
            out['boutonapl'] = mb
        elif not np.array_equal(mb.to_numpy(), out['boutonapl'].to_numpy()):
            raise RuntimeError(f'the counted bouton->APL means differ on {w}')
        out['aplclaw'][w] = counted_means_claws(wn['wAPLKC'], W, free)
        shas[w] = dict(wPNAPL=_e183()._sha(wn['wPNAPL'].to_numpy()), wAPLKC=_e183()._sha(wn['wAPLKC'].to_numpy()))
    out['record'] = dict(wnorm_sha256=shas)
    return out


# ---------------------------------------------------------------------------
# the profile files and the read list

def write_profile(name: str, site: str, scores: Mapping[str, float]) -> Tuple[Path, str]:
    """profiles/<name>.csv in E183's format (glomerulus, score, site; the nonzero scores, sorted by glomerulus), as
    E184's `write_profile`: a file written before is kept when it holds the same scores and refused otherwise, and the
    read list's sha256 of it must still be the file's. Returns (path, its sha256)."""
    rows = sorted((str(g), float(v)) for g, v in scores.items() if float(v) != 0.0)
    df = pd.DataFrame([dict(glomerulus=g, score=v, site=site) for g, v in rows], columns=['glomerulus', 'score', 'site'])
    p = profiles_dir() / f'{_name(name)}.csv'
    text = df.to_csv(index=False)
    if p.exists():
        same = p.read_text() == text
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
            used = set()
            for js in rl['profiles'].dropna().astype(str):
                for nm, sh in (json.loads(js) or {}).values():
                    if nm == name:
                        used.add(sh)
            if used - {sha}:
                raise RuntimeError(f'{p}: its sha256 {sha[:8]}... is not the one its listed reads used')
        return p, sha
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, p)
    return p, _sha256_file(p)


def load_scores(name: str, site: str, sha256: Optional[str] = None, root: Optional[Path] = None) -> pd.Series:
    """A profile file's scores at a site (E183's `load_profile`), its sha256 checked where given."""
    root = Path(root) if root is not None else profiles_dir()
    p = root / f'{name}.csv'
    if sha256 is not None and (not p.exists() or _sha256_file(p) != str(sha256)):
        raise RuntimeError(f"{p.name} is not the read list's (sha256 {str(sha256)[:8]}...)")
    return _e183().load_profile(name, site, root=root)


READ_LIST = 'read_list.csv'
READ_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'step', 'wave', 'cell', 'context', 'label', 'panel', 'wiring', 'half',
                                 'profiles', 'site', 'glomerulus', 'kind', 'fit', 'stepno', 'candidate', 'size',
                                 'point', 'listed', 'listed_host', 'listed_commit')


def read_list() -> pd.DataFrame:
    """read_list.csv (the folder made `fresh` first), every column as text but 'order'."""
    fresh(out_dir())
    p = out_dir() / READ_LIST
    if not p.exists():
        return pd.DataFrame(columns=list(READ_COLUMNS))
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df['order'] = df['order'].astype(int)
    return df


def profiles_json(entries: Mapping[str, Tuple[str, str]]) -> str:
    """The read list's 'profiles': {site: [file name, sha256]} in SITES' order."""
    return json.dumps({s: list(entries[s]) for s in SITES if s in entries}, sort_keys=False)


def append_reads(rows: Sequence[dict], cap: int = READ_CAP) -> pd.DataFrame:
    """Adds rows to read_list.csv (a tag already listed is kept as it is) after the last, each with its wave; refuses
    past READ_CAP in all or past a wave's budget (WAVES). Returns the list."""
    old = read_list()
    have = set(old['tag']) if len(old) else set()
    new, seen = [], set()
    for r in rows:
        if r['tag'] in have or r['tag'] in seen:
            continue
        seen.add(r['tag'])
        r = {k: ('' if r.get(k) is None else r.get(k)) for k in READ_COLUMNS}
        r['wave'] = STEP_WAVE[str(r['step'])]
        new.append(r)
    if not new:
        return old
    start = int(old['order'].max()) + 1 if len(old) else 0
    stamp = dict(listed=_now(), listed_host=_host(), listed_commit=str(H.code_commits().get('queue_commit', '')))
    for i, r in enumerate(new):
        r.update(order=start + i, **stamp)
    df = pd.concat([old, pd.DataFrame(new, columns=list(READ_COLUMNS)).astype({'order': int})], ignore_index=True)
    per_wave = df.groupby('wave').size().to_dict()
    over = {w: n for w, n in per_wave.items() if n > WAVES[w]['budget']}
    if len(df) > cap or over:
        raise RuntimeError(f'the read list would pass the cap ({len(df)} of {cap}) or a wave\'s budget ({over})')
    tmp = out_dir() / f'.{READ_LIST}.{_host()}.{os.getpid()}.tmp'
    df.to_csv(tmp, index=False)
    os.replace(tmp, out_dir() / READ_LIST)
    return df


def _row(step: str, context: str, label: str, wiring: str, profiles: Mapping[str, Tuple[str, str]], panel: str = PANEL,
         half: str = 'fit', **kw) -> dict:
    r = dict(tag=read_tag(context, label, panel, wiring), step=step, context=context, label=label, panel=panel,
             wiring=wiring, half=half, profiles=profiles_json(profiles))
    r.update({k: v for k, v in kw.items() if k in READ_COLUMNS})
    return r


def map_rows(site: str, glomeruli: Optional[Sequence[str]] = None, context: str = BASE,
             wirings: Sequence[str] = MAP_WIRINGS, step: str = 'map') -> List[dict]:
    """A site's map reads: each glomerulus at x2 (log-gain ln 2, raw) at the site on `wirings`, megamat, read against
    half a (E184's `map_rows`); the profile files written (guarded)."""
    rows = []
    for g in (free_glomeruli() if glomeruli is None else glomeruli):
        name = map_label(site, g)
        _, sha = write_profile(name, site, {g: float(np.log(MAP_DOSE))})
        for w in wirings:
            rows.append(_row(step, context, name, w, {site: (name, sha)}, site=site, glomerulus=g, cell=site))
    return rows


def counted_profiles(inputs: Optional[Mapping] = None) -> Dict[Tuple[str, str, str], pd.Series]:
    """The counted arms' profiles by (site, kind, wiring) on T (OPEN_POINTS 'counted_weights')."""
    inp = counted_inputs() if inputs is None else inputs
    out = {}
    for k in COUNTED_KINDS:
        for w in T_WIRINGS:
            out[('boutonapl', k, w)] = counted_profile(inp['boutonapl'], k)
            out[('aplclaw', k, w)] = counted_profile(inp['aplclaw'][w], k)
    return out


def counted_profile_name(site: str, kind: str, wiring: str) -> str:
    """The counted arm's profile file: one file at bouton->APL, one per wiring at APL->claw."""
    return counted_label(site, kind) + (f'-{wiring}' if site == 'aplclaw' else '')


def counted_rows(profiles: Optional[Mapping[Tuple[str, str, str], pd.Series]] = None) -> List[dict]:
    """The 16 counted reads on T: Ev and Sh at bouton->APL and at APL->claw (per site, per kind, per wiring of T)."""
    profs = counted_profiles() if profiles is None else profiles
    rows = []
    for site in COUNTED_SITES:
        for k in COUNTED_KINDS:
            for w in T_WIRINGS:
                name = counted_profile_name(site, k, w)
                _, sha = write_profile(name, site, profs[(site, k, w)].to_dict())
                rows.append(_row('counted', BASE, counted_label(site, k), w, {site: (name, sha)}, half='held',
                                 site=site, kind=k, cell=site))
    return rows


def probe_rows(site: str, glomeruli: Sequence[str]) -> List[dict]:
    """A site's probes: each of `glomeruli` (its eight largest map columns) at x2 in L0 and G on MAP_WIRINGS."""
    return [dict(r, kind='probe') for ctx in LOCAL for r in map_rows(site, glomeruli, ctx, MAP_WIRINGS, 'probe')]


def missing_context_bases() -> Dict[str, List[str]]:
    """The local contexts' bases on MAP_WIRINGS with no saved read (E187's `saved_base_run`)."""
    E187 = _e187()
    out = {}
    for ctx in LOCAL:
        miss = [w for w in MAP_WIRINGS if E187.saved_base_run(ctx, w) is None]
        if miss:
            out[ctx] = miss
    return out


def base_rows(missing: Mapping[str, Sequence[str]]) -> List[dict]:
    """The context bases read with every score 0 where no saved one is ('<context>-base')."""
    return [_row('base', ctx, 'base', w, {}, kind='base') for ctx in LOCAL for w in missing.get(ctx, ())]


# ---------------------------------------------------------------------------
# the weights and a read

def point_weights(context: str, wiring: str, profiles: Mapping[str, pd.Series], all_sites: bool = False):
    """The four unscaled APL weights of raw log-gains by site (`profiles`: site -> scores by glomerulus): E183's
    `arm_weights` of one raw part a site on E183's `base_weights` of the context's base; with `all_sites`, every site
    given a part (an absent one every score 0). Returns (weights, base weights, W, factor record)."""
    E183 = _e183()
    base = CONTEXT_BASE[context]
    bw, W = E183.base_weights(base, wiring)
    sites = [s for s in SITES if s in profiles or all_sites]
    profs = {s: (profiles[s] if s in profiles else pd.Series(dtype=float)) for s in sites}
    if not sites:
        return {c: bw[c] for c in E183.CELLS}, bw, W, dict(parts=[], cells=[])
    spec = E183.ArmSpec('E190', base, tuple(E183.Part(s, s, 'raw') for s in sites), 'E190')
    w, rec = E183.arm_weights(spec, bw, W, profs)
    return w, bw, W, rec


def hold_and_run(context: str, wiring: str, panel: str, weights: Mapping[str, pd.Series], W: pd.DataFrame,
                 label: str) -> dict:
    """A read's model held and run: in F, K0 and A1 E184's `hold_and_run_panel` (E183's `hold_and_run` on megamat) from
    the base's saved run on the panel; in L0 and G E187's `hold_and_run` (megamat only) after E187's `context_check`
    against its lock. Returns E183's dict with 'build', 'apl_off' and 'potentials' (None under one APL)."""
    if context in LOCAL:
        if panel != PANEL:
            raise ValueError(f'{context}: megamat only')
        E187 = _e187()
        lk185 = E187.context_check(context, E187.require_lock(check_git=False))
        return E187.hold_and_run(context, wiring, weights, W, label, lock185=lk185)
    rr = _e184().hold_and_run_panel(CONTEXT_BASE[context], wiring, panel, weights, label)
    rr.update(build=None, apl_off=None, potentials=None)
    return rr


def row_profiles(row: Mapping) -> Dict[str, pd.Series]:
    """A listed read's scores by site, each file's sha256 checked against the list's."""
    ent = json.loads(str(row.get('profiles') or '{}') or '{}')
    return {s: load_scores(nm, s, sha) for s, (nm, sha) in ent.items()}


def run_read(row: Mapping) -> dict:
    """One listed read without claiming or saving: its profiles (`row_profiles`) as raw parts (`point_weights`) through
    `hold_and_run`; adds 'weights', 'base_weights', 'W' and 'factor_record'."""
    profs = row_profiles(row)
    w, bw, W, rec = point_weights(str(row['context']), str(row['wiring']), profs)
    rr = hold_and_run(str(row['context']), str(row['wiring']), str(row['panel']), w, W, f"E190 {row['tag']}")
    rr.update(weights=w, base_weights=bw, W=W, factor_record=rec)
    return rr


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag (the folder made `fresh` first)."""
    fresh(out_dir())
    fs = [pd.read_csv(f, float_precision='round_trip') for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


ROW_META: Tuple[str, ...] = ('step', 'wave', 'cell', 'context', 'label', 'panel', 'wiring', 'half', 'site', 'glomerulus',
                             'kind', 'fit', 'stepno', 'candidate', 'size', 'point')


def save_read(row: Mapping, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet, <tag>_boutons.parquet and
    (local contexts) <tag>_unit_potentials.parquet beside, its row in reads_<host>_<lane>.csv and its provenance in
    provenance_read_<host>_<lane>.json (E187's `save_read` with E190's listed read)."""
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161, E183 = _e161(), _e183()
    F = _e136()
    tag = str(row['tag'])
    wiring, panel, context = str(row['wiring']), str(row['panel']), str(row['context'])
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = E183.factors_tables(wiring, rr)
    meta = {k: str(row.get(k, '')) for k in ROW_META}
    build = rr.get('build') or {}
    info = _js(dict(model='C2', reading='read', experiment=EXPERIMENT, tag=tag, **meta, profiles=str(row['profiles']),
                    base=CONTEXT_BASE[context], params=p, params_off=poff, start_params=rr['start_params'],
                    start_run=rr['start_run'].tag, hold_form=E161.HOLD_FORM, factor_record=rr['factor_record'],
                    apl_unit_build={k: v for k, v in build.items() if k != 'units'} if build else None,
                    apl_off=rr.get('apl_off'),
                    hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                    lock_sha256=lock['sha256'], host=_host(), lane=lane, time=_now(),
                    **{k: v for k, v in built.info.items() if str(k).startswith('e183_')}))
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        _put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
        if rr.get('potentials') is not None:
            _put_parquet(rr['potentials'], Path(d) / f'{tag}_unit_potentials.parquet')
    if rr.get('potentials') is not None:
        _put_parquet(rr['potentials'], out_dir() / 'unit_potentials' / f'{tag}.parquet')
    fr = rr['factor_record']['parts']
    rec = dict(tag=tag, **meta, profiles=str(row['profiles']), base=CONTEXT_BASE[context], hold_form=E161.HOLD_FORM,
               n_units=int(build.get('n_units', 1)) if build else 1,
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        rec.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    co = {}
    if panel == PANEL:
        co = E183.read_coresponse(rr, tag, wiring)
    elif panel == 'validation2':
        co = E183.read_coresponse(rr, tag, wiring, panel, _e189().V2_CO_READING)
    rec.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
               apl_off_spike_counts_differ=(rr.get('apl_off') or {}).get('apl_off_spike_counts_differ'),
               apl_off_responses_differ=(rr.get('apl_off') or {}).get('apl_off_responses_differ'),
               factor_min=min((r['factor_min'] for r in fr), default=1.0),
               factor_max=max((r['factor_max'] for r in fr), default=1.0),
               wAPLKC_sum_ratio=float(tab.wAPLKC_kc.sum() / tab.wAPLKC_kc_base.sum()),
               wKCAPL_sum_ratio=float(tab.wKCAPL_kc.sum() / tab.wKCAPL_kc_base.sum()),
               wAPLPN_sum_ratio=float(bt.wAPLPN.sum() / bt.wAPLPN_base.sum()),
               wPNAPL_sum_ratio=float(bt.wPNAPL.sum() / bt.wPNAPL_base.sum()),
               **{f'{c}_sha256': built.info['e183_weights_sha256'][c] for c in E183.CELLS}, **co,
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', rec)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return rec


def identities_of_record(row: Mapping) -> Dict[str, str]:
    """The identities of record a read stands on beside part I (E189's `identities_of_record`): E183's part I of K for
    K0, E171's for A1, E183's panel identity for the family on validation2 and the APL16 input."""
    ctx, panel = str(row['context']), str(row['panel'])
    E183 = _e183()
    if ctx == 'K0':
        return {'E183 K megamat': E183.identity_state('K')}
    if ctx == 'A1':
        return {'E171 real': _e171().identity_state('real')}
    if ctx == BASE and panel in E183.A2_PANELS:
        return {f'E183 F {panel}': E183.identity_state(BASE, panel)}
    return {}


def read(row: Mapping, lane: str, lock: Mapping, reclaim: bool = False, done: Optional[set] = None
         ) -> Optional[dict]:
    """One listed read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None if done or claimed
    elsewhere; released on failure), refused until part I and the identities of record it stands on are exact."""
    from experiments import E134_population_baseline as B
    tag = str(row['tag'])
    if done is not None and tag in done:
        return None
    st = identity_state(lock)
    if st != 'exact':
        raise RuntimeError(f"{tag}: E190's part I is {st}")
    rec = identities_of_record(row)
    if any(v != 'exact' for v in rec.values()):
        raise RuntimeError(f'{tag}: the identities of record are {rec}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E190 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(row)
        out = save_read(row, rr, lane, lock)
        print(f"E190 {tag}: {out['seconds']:.0f} s, peak {out['peak_rss_gb']} GB, rate on {out['rate_on']:.4f} / off "
              f"{out['rate_off']:.4f}, hold x{out['thr_factor']:.4g} / x{out['apl_factor']:.4g} in "
              f"{out['hold_n_sims']} simulations", flush=True)
        del rr
        gc.collect()
        return out
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def part_read(lane: str, steps: Optional[Sequence[str]] = None, cells: Optional[Sequence[str]] = None,
              reverse: bool = False, reclaim: bool = False, max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB,
              log=print) -> int:
    """A lane of the read list in its order (reversed with `reverse`; only `steps` and `cells` where given), by claims,
    skipping what is done or claimed elsewhere, under the committed lock and an exact part I (a failed one stops the
    lane: outcome (z)). The list is read again when the lane reaches its end, so rows listed meanwhile are taken; the
    lane ends when none is left to it. After a read, once the memory passes `max_rss_gb`, the process exits with
    EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    st = identity_state(lock)
    if st == 'failed':
        raise RuntimeError("E190's part I failed (outcome (z)); no read runs")
    if st != 'exact':
        log(f"E190 lane {lane}: part I is not recorded exact under this lock; no read runs yet")
        return 0
    n, tried = 0, set()
    while True:
        rl = read_list().sort_values('order')
        if steps:
            rl = rl[rl['step'].isin(steps)]
        if cells:
            rl = rl[rl['cell'].isin(cells)]
        check_listed(rl, lock)
        done = set(reads_table()['tag'].astype(str))
        todo = [r for r in (rl.iloc[::-1] if reverse else rl).to_dict('records')
                if str(r['tag']) not in done and str(r['tag']) not in tried]
        if not todo:
            break
        for row in todo:
            tried.add(str(row['tag']))
            out = read(row, lane, lock, reclaim, set(reads_table()['tag'].astype(str)))
            if out is None:
                continue
            n += 1
            if max_rss_gb and rss_gb() > float(max_rss_gb):
                log(f'E190 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                    f'{EXIT_RESTART} to be restarted')
                sys.exit(EXIT_RESTART)
    log(f'E190 lane {lane}: {n} reads made, {_now()}')
    return n


def check_listed(rl: pd.DataFrame, lock: Mapping) -> None:
    """RuntimeError unless every listed read of step 1 is the lock's (its tag and profiles), and every listed probe
    follows the lock's rule (its profile its site's map file at its glomerulus, in L0 or G)."""
    fixed = {r['tag']: r['profiles'] for r in (lock.get('reads') or {}).get('step1') or []}
    for r in rl.to_dict('records'):
        if r['step'] in ('map', 'counted'):
            if r['tag'] not in fixed or json.loads(r['profiles']) != json.loads(fixed[r['tag']]):
                raise RuntimeError(f"{r['tag']}: a step-1 read that is not the lock's")
        elif r['step'] == 'probe':
            got = json.loads(r['profiles'])
            if r['context'] not in LOCAL or list(got) != [r['site']] or \
                    got[r['site']][0] != map_label(r['site'], r['glomerulus']):
                raise RuntimeError(f"{r['tag']}: a probe that is not its site's map file in a local context")


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open), and the counts by step and state."""
    rl = read_list()
    done = set(reads_table()['tag'].astype(str))
    cdir = out_dir() / 'claims'
    fresh(cdir)
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    rl['state'] = ['done' if t in done else 'claimed' if t in claims else 'open' for t in rl['tag']]
    if len(rl):
        log(rl.groupby(['wave', 'step', 'state']).size().to_string())
        log(f'{len(rl)} reads listed of the cap {READ_CAP}')
    else:
        log('E190: no reads listed')
    return rl


# ---------------------------------------------------------------------------
# part I, the identities

def zero_profiles() -> Dict[str, pd.Series]:
    """Every score 0 at every site."""
    return {s: pd.Series(dtype=float) for s in SITES}


def identity_zero() -> dict:
    """'zero': every score 0 at all five sites through `point_weights` on P3 against the family's saved megamat run
    (E189's `identity_b_record`: 0 differing counts and responses, both factors exactly 1, the weights the base's)."""
    E183 = _e183()
    w, bw, W, _ = point_weights(BASE, IDENTITY_WIRING, zero_profiles(), all_sites=True)
    same = bool(all(np.array_equal(w[c].to_numpy(), bw[c].to_numpy()) for c in E183.CELLS))
    rr = hold_and_run(BASE, IDENTITY_WIRING, PANEL, w, W, 'E190 identity zero')
    rec = dict(_e189().identity_b_record(rr, same), seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    del rr
    gc.collect()
    return rec


def sparse_record() -> dict:
    """What 'sparse' reads again: E184's sparse point's profile file (its sha256 E184's read list's) and saved read."""
    E184 = _e184()
    rl = E184.read_list()
    hit = rl[rl['tag'].astype(str) == E184_SPARSE_TAG]
    if len(hit) != 1:
        raise RuntimeError(f"E184's read list does not hold {E184_SPARSE_TAG} once")
    sha = str(hit['profile_sha256'].iloc[0])
    p = E184.profiles_dir() / f'{E184_SPARSE_PROFILE}.csv'
    if _sha256_file(p) != sha:
        raise RuntimeError(f"E184's {p.name} is not its read list's")
    fresh(*E184.read_dirs())
    j = next((Path(d) / f'{E184_SPARSE_TAG}_run.json' for d in E184.read_dirs()
              if (Path(d) / f'{E184_SPARSE_TAG}_run.json').exists()), None)
    if j is None:
        raise FileNotFoundError(f"E184's saved read {E184_SPARSE_TAG} is not on hand")
    info = json.loads(j.read_text())
    return dict(profile=E184_SPARSE_PROFILE, profile_file=str(p), profile_sha256=sha, site=E184_SITE,
                against=E184_SPARSE_TAG, against_file=str(j), against_sha256=_sha256_file(j),
                against_host=info.get('host'), against_lock_sha256=info.get('lock_sha256'),
                weights_sha256=info.get('e183_weights_sha256'), hold=info.get('hold', {}).get('apl_factor'))


def identity_sparse() -> dict:
    """'sparse': E184's sparse point at APL->bouton through this path on P3 against E184's saved read (E188's
    `identity_record`)."""
    from kcq import stage_readings as R
    E184 = _e184()
    rec0 = sparse_record()
    sc = load_scores(E184_SPARSE_PROFILE, E184_SITE, rec0['profile_sha256'], root=E184.profiles_dir())
    saved = R.load_step3_run(E184_SPARSE_TAG, dirs=E184.read_dirs())
    w, bw, W, frec = point_weights(BASE, IDENTITY_WIRING, {E184_SITE: sc})
    rr = hold_and_run(BASE, IDENTITY_WIRING, PANEL, w, W, 'E190 identity sparse')
    rec = dict(_e188().identity_record(rr, saved), seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'],
               factor_record=frec)
    del rr
    gc.collect()
    return rec


def identity_context(context: str) -> dict:
    """'L0' or 'G': every score 0 through E187's local path on P3 against the context's saved base read (E187's
    `identity_record`, with the weights the base's)."""
    E183, E187 = _e183(), _e187()
    saved = E187.saved_base_run(context, IDENTITY_WIRING)
    if saved is None:
        raise FileNotFoundError(f'{context}: no saved base read on {IDENTITY_WIRING}')
    w, bw, W, _ = point_weights(context, IDENTITY_WIRING, zero_profiles(), all_sites=True)
    same = bool(all(np.array_equal(w[c].to_numpy(), bw[c].to_numpy()) for c in E183.CELLS))
    rr = hold_and_run(context, IDENTITY_WIRING, PANEL, w, W, f'E190 identity {context}')
    rec = dict(E187.identity_record(rr, saved, context, E187.saved_potentials(context, IDENTITY_WIRING)),
               weights_are_base=same, seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(rec['exact'] and same)
    del rr
    gc.collect()
    return rec


def part_identity(which: Sequence[str] = IDENTITIES, write: bool = True) -> dict:
    """Part I: each identity of `which`, written to identity_P3.json as it ends, merged with the others' records made
    under the same lock (or one it was amended from)."""
    lock = require_lock()
    fresh(out_dir())
    old = _read_json(identity_path())
    rec = dict(old) if old.get('lock_sha256') in _lock_chain(lock) else {}
    rec.update(wiring=IDENTITY_WIRING, lock_sha256=lock['sha256'])
    fns = dict(zero=identity_zero, sparse=identity_sparse, L0=lambda: identity_context('L0'),
               G=lambda: identity_context('G'))
    for k in which:
        t0 = time.time()
        r = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), **_commits())
        try:
            r.update(fns[k]())
        except (RuntimeError, ValueError, FileNotFoundError) as e:
            r.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False)
        r['seconds_total'] = round(time.time() - t0, 1)
        rec[k] = r
        print(f"E190 identity {k} on {IDENTITY_WIRING}: exact {r.get('exact')}, differ {r.get('differ')}, hold "
              f"x{r.get('thr_factor')} / x{r.get('apl_factor')}, {r['seconds_total']:.0f} s"
              f"{', ' + r['error'] if 'error' in r else ''}", flush=True)
        rec['exact'] = {x: (rec.get(x) or {}).get('exact') for x in IDENTITIES}
        if write:
            _write_json(identity_path(), rec)
    return rec


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256 and those it was amended from."""
    out = {lock.get('sha256')}
    out |= {(a.get('writing') or {}).get('previous_lock_sha256') for a in amendments_of(lock)}
    return {x for x in out if x}


def identity_state(lock: Optional[Mapping] = None) -> str:
    """'exact' (all four identities exact under the committed lock or one it was amended from), 'failed' (any failed)
    or 'missing'."""
    lock = lock if lock is not None else require_lock(check_git=False)
    fresh(out_dir())
    rec = _read_json(identity_path())
    if not rec or rec.get('lock_sha256') not in _lock_chain(lock):
        return 'missing'
    ex = [(rec.get(k) or {}).get('exact') for k in IDENTITIES]
    if any(x is False for x in ex):
        return 'failed'
    return 'exact' if all(x is True for x in ex) else 'missing'


# ---------------------------------------------------------------------------
# the lock

def entry_text(path: Optional[Path] = None) -> str:
    """E190's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph (which changes as it runs)."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E190\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E190')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


STEP1_KEYS: Tuple[str, ...] = ('tag', 'step', 'cell', 'context', 'label', 'panel', 'wiring', 'half', 'profiles', 'site',
                                'glomerulus', 'kind')


def step1_reads() -> List[dict]:
    """Step 1's reads as the lock fixes them: the 288 map reads in the entry's site order, then the 16 counted reads;
    the profile files written (guarded)."""
    rows = []
    for site in MAP_SITES:
        rows += map_rows(site)
    rows += counted_rows()
    return rows


def lock_contents() -> dict:
    """The definitions the lock fixes: the entry's text and the planner's note, the sites, the free glomeruli, the
    contexts with their bases and units, step 1's reads (tags and profiles, in order), the probes' rule and the context
    bases to read, part I with what each identity must return, the starts, the hold, the fits' constants, the waves'
    budgets and the cap, the readings, the bars and the values of record, the classes, the outcomes, realism,
    STATEMENTS and OPEN_POINTS, with the other experiments' locks' and runners' sha256. Writes step 1's profile files
    (guarded)."""
    E161, E171, E183, E184, E187, E188, E189 = (_e161(), _e171(), _e183(), _e184(), _e187(), _e188(), _e189())
    lk183, lk187, lk188, lk189 = (E183.require_lock(check_git=False), E187.require_lock(check_git=False),
                                  E188.require_lock(check_git=False), E189.require_lock(check_git=False))
    lk184 = e184_lock()
    free = free_glomeruli()
    inputs = counted_inputs()
    s1 = step1_reads()
    starts = {}
    for b, ws in (('F', ALL_WIRINGS),):
        for w in ws:
            _, run = E171.start_of(b, w, PANEL)
            off, on = E161.family_counts(run)
            starts[f'{b}_{PANEL}_{w}'] = dict(tag=run.tag, source=run.source, counts_off=off, counts_on=on)
    missing = missing_context_bases()
    sp = sparse_record()
    et = entry_text()
    note = H.shared_dir() / SPEC_NOTE
    runners = {n: _sha256_file(H.HERE / 'experiments' / f'{m.EXPERIMENT}.py') for n, m in
               (('e183', E183), ('e184', E184), ('e187', E187), ('e188', E188), ('e189', E189))}
    folds = E184.fold_odors(_megamat_odors())
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(note)),
        wirings=dict(S=list(S_WIRINGS), T=list(T_WIRINGS), map=list(MAP_WIRINGS)), panel=PANEL, base=BASE,
        sites={s: dict(cell=E183.SITES[s][0], form=E183.SITES[s][1], unit=E183.SITES[s][2], words=SITE_WORDS[s])
               for s in SITES},
        map_sites=list(MAP_SITES), e184_site=E184_SITE, cells=list(CELLS),
        free_glomeruli=free, n_free=len(free), claws={g: int(lk184['claws'][g]) for g in free}, s_max=S_MAX,
        map=dict(dose=MAP_DOSE, wirings=list(MAP_WIRINGS), reads_per_site=len(free) * len(MAP_WIRINGS),
                 e184_map=dict(source="E184's build_map('aplbouton', 'F') (its entries cache, no simulation)",
                               files={n: _sha256_file(E184.out_dir() / n) for n in
                                      ('read_list.csv', 'sensitivity_F_aplbouton.csv', 'solutions_F_aplbouton.json')})),
        contexts={c: dict(base=CONTEXT_BASE[c], words=CONTEXT_WORDS[c]) for c in CONTEXTS},
        local_contexts=_js(lk187['contexts']), l0_tables_sha256=_e162().HEMIBRAIN_TABLES_SHA256,
        reads=dict(step1=[{k: r.get(k, '') for k in STEP1_KEYS} for r in s1],
                   n_step1=len(s1), n_map=sum(r['step'] == 'map' for r in s1),
                   n_counted=sum(r['step'] == 'counted' for r in s1),
                   probes=dict(n_glomeruli=N_PROBE, rule=DEFINITIONS['probe'], contexts=list(LOCAL),
                               wirings=list(MAP_WIRINGS), glomeruli="E184's neg_glomeruli on the site's map"),
                   missing_context_bases=missing,
                   n_base=sum(len(v) for v in missing.values())),
        counted=dict(sites=list(COUNTED_SITES), kinds=list(COUNTED_KINDS),
                     means_boutonapl={g: float(v) for g, v in inputs['boutonapl'].items()},
                     means_aplclaw={w: {g: float(v) for g, v in m.items()} for w, m in inputs['aplclaw'].items()},
                     record=inputs['record']),
        identities=dict(
            wiring=IDENTITY_WIRING, which=list(IDENTITIES),
            zero=dict(against="the family's saved megamat run on P3", start=starts[f'F_{PANEL}_{IDENTITY_WIRING}'],
                      rule="0 differing spike counts and responses with APL on and off, both factors exactly 1, the "
                           "weights the base's"),
            sparse=dict(sp, rule="0 differing spike counts and responses with APL on and off, both conditions' held "
                                 "parameters the saved read's (E188's identity_record)"),
            L0=dict(against="E162's U0_megamat_P3 (E187's saved_base_run)", rule="E187's identity_record"),
            G=dict(against="E185's ch-own-b100_megamat_P3 (E187's saved_base_run)", rule="E187's identity_record")),
        starts=starts, hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                                 targets="the start run's own two response counts (E161's family_counts)"),
        definitions=DEFINITIONS,
        fits=dict(step_sizes=list(STEP_SIZES), candidates=list(CANDIDATES), free_ratio=FREE_RATIO,
                  max_steps=MAX_STEPS, min_step_fall=MIN_STEP_FALL, perm_max_steps=PERM_MAX_STEPS,
                  lambda_rel=list(E184.LAMBDA_REL), perm_sets=[list(x) for x in E184.PERM_SETS],
                  e136_permutations=dict(n=20, seed=136), n_folds=N_FOLDS, folds=folds, fold_seed=E184.FOLD_SEED,
                  label_draws=dict(n=N_LABEL_DRAWS, first_seed=LABEL_FIRST_SEED, band=DRAW_BAND,
                                   rule="E188's draw_rule on the point's gains over the 36 glomeruli (one permutation "
                                        "at every site; the correlation over the stacked sites' gains)"),
                  max_control_points=MAX_CONTROL_POINTS, max_context_points=MAX_CONTEXT_POINTS,
                  max_context_fits=MAX_CONTEXT_FITS, max_confirm_points=MAX_CONFIRM_POINTS),
        waves=WAVES, read_cap=READ_CAP,
        bars=dict(bar=BAR, se_times=SE_TIMES, stages=STAGE_BARS, panels=PANEL_BARS, probe_r_min=PROBE_R_MIN,
                  probe_size=list(PROBE_SIZE)),
        values_of_record=dict(family_S_a=FAMILY_S_A, family_T_b=FAMILY_T_B, family_T_a=FAMILY_T_A,
                              family_S_a_mean=FAMILY_S_A_MEAN, family_all8=FAMILY_ALL8,
                              family_all8_spread=FAMILY_ALL8_SPREAD, fitted_model=FITTED_MODEL,
                              scalar_of_record_T_b=SCALAR_OF_RECORD_T_B, guard_planner=GUARD_PLANNER,
                              guard_of_record="step 0's step0_guard.json (E139's class on the eight wirings)"),
        classes=CLASSES, outcomes=OUTCOMES, realism=list(REALISM), statements=list(STATEMENTS),
        open_points=list(OPEN_POINTS),
        locks=dict(e161=_sha256_file(E161.LOCK_PATH), e171=_sha256_file(E171.LOCK_COPY), e183=lk183['sha256'],
                   e184=_sha256_file(E184.LOCK_COPY), e187=lk187['sha256'], e188=lk188['sha256'],
                   e189=lk189['sha256']),
        runners=runners, time=_now(), host=_host(), **_commits()))


def _megamat_odors() -> List[str]:
    """Megamat's 17 odors (the stage-population data's panel odors)."""
    from data_prep import stage_population_data as D
    return [str(o) for o in D.panel_odors(PANEL)]


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'spec_note', 'runners', 'previous_lock_sha256')
AMENDMENT_PREFIX = 'amendment_'


def amendments_of(lock: Mapping) -> List[dict]:
    """The lock's amendments in their order (its 'amendment_<id>' entries)."""
    return [v for k, v in lock.items() if str(k).startswith(AMENDMENT_PREFIX) and isinstance(v, Mapping)]


def amended_lock(old: Mapping, amendment: Mapping, previous_sha256: str) -> dict:
    """An amendment's lock (E183's pattern, every entry of the lock before it kept byte for byte): the lock before it
    as it was, in its order, with one new entry 'amendment_<id>' appended (the amendment's definitions and listings,
    and its writing: time, host, commits, the previous lock's sha256). An id used before is refused."""
    out = _js(old)
    aid = _name(str(amendment['id']))
    key = f'{AMENDMENT_PREFIX}{aid}'
    if key in out:
        raise RuntimeError(f'amendment {aid} is in the lock already')
    w = dict(time=_now(), host=_host(), previous_lock_sha256=previous_sha256,
             **{k: v for k, v in _commits().items() if str(k).endswith(('_commit', '_dirty'))})
    out[key] = _js(dict(amendment, writing=w))
    return out


def _lock_text(rec: Mapping) -> str:
    return json.dumps(_js(rec), indent=1) + '\n'


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E190_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Once reads exist, a new lock may change only VOLATILE entries and the
    commits (an amendment goes through `write_amendment`)."""
    rec = lock_contents()
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        changed = sorted(k for k in set(old) | set(rec) if k not in VOLATILE and not k.endswith(('_commit', '_dirty'))
                         and json.dumps(old.get(k), sort_keys=True) != json.dumps(rec.get(k), sort_keys=True))
        if len(reads_table()) and changed:
            raise RuntimeError(f'reads exist and the new lock changes {changed}; amend it instead')
        rec['previous_lock_sha256'] = _sha256_file(LOCK_COPY)
    text = _lock_text(rec)
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def write_amendment(amendment: Mapping) -> dict:
    """An amendment written over the committed lock (`amended_lock`), to both copies with the same bytes (the lock
    before it a byte prefix of the new text, but its closing brace); commit it before any read it lists."""
    old_text = LOCK_COPY.read_text()
    rec = amended_lock(json.loads(old_text), amendment, _sha256_file(LOCK_COPY))
    text = _lock_text(rec)
    if not text.startswith(old_text.rstrip()[:-1].rstrip()):
        raise RuntimeError('the amendment would change an earlier entry of the lock')
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E190_lock.json committed with no uncommitted change, unless not `check_git`, and
    the same bytes as results/.../lock.json); PermissionError otherwise. Its sha256 in 'sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    fresh(out_dir())
    if not lock_path().exists() or lock_path().read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{lock_path()} differs from {LOCK_COPY.name}')
    lock = json.loads(LOCK_COPY.read_text())
    lock['sha256'] = _sha256_file(LOCK_COPY)
    return lock


# ---------------------------------------------------------------------------
# the entries of the loss and the maps

def load_run(tag: str, dirs: Optional[Sequence[Path]] = None):
    """A saved run by its tag (E134's step-3 layout; this experiment's read folders by default), None if absent; the
    folders made `fresh` first."""
    from kcq import stage_readings as R
    dirs = list(dirs) if dirs is not None else read_dirs()
    fresh(*dirs)
    try:
        return R.load_step3_run(tag, dirs=dirs)
    except (FileNotFoundError, ValueError):
        return None


def entry_values(tag: str, wiring: str, half: str = 'fit', dirs: Optional[Sequence[Path]] = None
                 ) -> Optional[Tuple[np.ndarray, dict, bool]]:
    """A run's strength entries against a half's references, aligned to E184's `base_frame(half)`, its co-response
    reading (E170's, megamat) and whether its hold was met: E184's `read_values` with this experiment's cache
    (entries/<tag>_<half>.parquet and .json) and the run's own folders (`dirs`). None while the run is not saved."""
    E184 = _e184()
    p, pj = entries_dir() / f'{tag}_{half}.parquet', entries_dir() / f'{tag}_{half}.json'
    E0 = E184.base_frame(half)
    if p.exists() and pj.exists():
        v = pd.read_parquet(p)['value'].reindex(E0.frame.index).to_numpy(dtype=float)
        j = _read_json(pj)
        return v, j['co'], bool(j['held'])
    run = load_run(tag, dirs)
    if run is None:
        return None
    E = E184.read_entries({wiring: run}, half, stages=E0.stages)
    s = E.frame[wiring].reindex(E0.frame.index)
    co = {k: float(v) for k, v in E184.co_reading()({wiring: run}).items()}
    _put_parquet(pd.DataFrame({'value': s}), p)
    _write_json(pj, dict(tag=tag, wiring=wiring, half=half, co=co, held=E184.hold_ok(run)))
    return s.to_numpy(dtype=float), co, E184.hold_ok(run)


def done_unloaded(tags: Sequence[str]) -> List[str]:
    """Of `tags` listed done in the reads, those whose run does not load after the folders are opened again."""
    done = set(reads_table()['tag'].astype(str))
    return [t for t in tags if t in done and load_run(t) is None]


def map_state(site: str) -> dict:
    """A site's map reads: listed, done and loadable; 'complete' when every one of its 72 is done and loads (RuntimeError
    for a done read that does not load); APL->bouton's is E184's (complete)."""
    if site == E184_SITE:
        return dict(site=site, source='E184', complete=True, n=72, done=72)
    rl = read_list()
    rl = rl[(rl['step'] == 'map') & (rl['site'] == site)]
    done = set(reads_table()['tag'].astype(str))
    tags = list(rl['tag'])
    got = [t for t in tags if t in done]
    bad = done_unloaded(got) if len(got) == len(tags) and tags else []
    if bad:
        raise RuntimeError(f'{site}: map reads listed done do not load: {bad[:3]}')
    return dict(site=site, source='E190', complete=bool(tags) and len(got) == len(tags), n=len(tags), done=len(got))


def site_map(site: str, allow_missing: bool = False):
    """A site's linear map (E184's `LinearMap`): APL->bouton E184's `build_map`; another site E184's form on this
    experiment's map reads (r0 and the 20 permuted residuals from E184's cached base frame of S against half a, each
    read's entries on its wiring against half a, the column per unit log-gain the mean over the two wirings, the
    co-response's gradient beside). Returns (map, its reads' table)."""
    E184 = _e184()
    if site == E184_SITE:
        return E184.build_map(site, BASE)
    rl = read_list()
    rl = rl[(rl['step'] == 'map') & (rl['site'] == site) & (rl['context'] == BASE)]
    free = free_glomeruli()
    E0 = E184.base_frame('fit')
    v0 = E184.s_mean(E0, list(S_WIRINGS))
    w0 = E184.entry_weights(E0, v0)
    r0 = E184.residuals(E0, v0, weights=w0)
    r0_perm = {k: E184.residuals(E0, v0, mean=m, weights=E184.entry_weights(E0, v0, m)) for k, m in E0.perm_means.items()}
    c0 = E184.base_co(S_WIRINGS)
    rec = E184.co_reading().rec
    table, got, missing = [], {}, []
    for r in rl.itertuples():
        res = entry_values(str(r.tag), str(r.wiring), 'fit')
        if res is None:
            missing.append(str(r.tag))
            continue
        vr, co, held = res
        ew = E184.errors_of(E0, E184.residuals(E0, vr))
        eb = E184.errors_of(E0, E184.residuals(E0, E0.frame[r.wiring].to_numpy(dtype=float)))
        table.append(dict(tag=r.tag, glomerulus=r.glomerulus, dose=MAP_DOSE, wiring=r.wiring, held=held,
                          co=co[f'co_matched_a_{r.wiring}'], co_base=c0[f'co_matched_a_{r.wiring}'],
                          **{f'read_{k}': v for k, v in ew.items()}, **{f'change_{k}': ew[k] - eb[k] for k in ew}))
        got[(str(r.glomerulus), str(r.wiring))] = (vr, co[f'co_matched_a_{r.wiring}'], held)
    if missing and not allow_missing:
        raise RuntimeError(f'{len(missing)} map reads of {site} are missing, e.g. {missing[:3]}')
    A = np.zeros((len(v0), len(free)))
    g = np.zeros(len(free))
    excluded: Dict[str, str] = {}
    for j, gl in enumerate(free):
        cols, gs = [], []
        for w in MAP_WIRINGS:
            up = got.get((gl, w))
            if up is None:
                continue
            if not up[2]:
                excluded[gl] = f'a failed hold on {w}'
                break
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
    M = E184.LinearMap(site=site, base=BASE, glomeruli=list(free), r0=r0, A=A,
                       stage=np.asarray(E0.frame.index.get_level_values('stage')), odors=E0.odors_of(), stages=E0.stages,
                       co0=float(c0['co_matched_a']), g=g, ceiling=float(rec['ceilings']['a']['ceiling']),
                       unit=float(rec['unit']), r0_perm=r0_perm, excluded=excluded)
    return M, pd.DataFrame(table)


def probe_glomeruli(M) -> List[str]:
    """A site's eight largest map columns (E184's `neg_glomeruli`)."""
    return _e184().neg_glomeruli(M, N_PROBE)


# ---------------------------------------------------------------------------
# the plan: step 1 and step 2's listings (no simulation)

def lock_step1_rows(lock: Mapping) -> List[dict]:
    """Step 1's reads as the lock holds them, each profile file's sha256 checked against the lock's."""
    rows = [dict(r) for r in (lock.get('reads') or {}).get('step1') or []]
    seen = {}
    for r in rows:
        for s_, (nm, sha) in json.loads(r['profiles']).items():
            if nm not in seen:
                p = profiles_dir() / f'{nm}.csv'
                seen[nm] = _sha256_file(p) if p.exists() else None
            if seen[nm] != sha:
                raise RuntimeError(f"profiles/{nm}.csv is not the lock's (sha256 {sha[:8]}...)")
    return rows


def part_plan(log=print) -> dict:
    """Lists step 1's reads as the lock holds them (the profile files checked against it) and, for every site whose map
    is complete (APL->bouton's on hand), its probes, with the context bases where none is saved; refuses a read beyond
    the cap or a wave's budget. Returns what it listed."""
    lock = require_lock()
    rl = append_reads(lock_step1_rows(lock))
    n1 = len(rl)
    probes = dict(_read_json(out_dir() / 'probes.json').get('sites') or {})
    new = []
    for site in SITES:
        if site in probes:
            continue
        st = map_state(site)
        if not st['complete']:
            log(f"E190 plan: {site}'s map {st['done']} of {st['n']} reads; its probes wait")
            continue
        M, _ = site_map(site)
        gl = probe_glomeruli(M)
        norms = np.sqrt(np.sum(M.A ** 2, axis=0))
        probes[site] = dict(glomeruli=gl, norms={M.glomeruli[j]: float(norms[j]) for j in range(M.k)},
                            excluded=dict(M.excluded), time=_now(), host=_host())
        new += probe_rows(site, gl)
    miss = (lock.get('reads') or {}).get('missing_context_bases') or {}
    new += base_rows(miss)
    rl = append_reads(new)
    if probes:
        _write_json(out_dir() / 'probes.json', dict(sites=probes, lock_sha256=lock['sha256'], **_commits()))
    log(f'E190 plan: {n1} reads after step 1, {len(rl)} listed in all; probes listed at {sorted(probes)}')
    return dict(n_listed=len(rl), probes=sorted(probes))


# ---------------------------------------------------------------------------
# step 0 (no simulation)

def _megamat_runs(base_name: str, wirings: Sequence[str]) -> Dict[str, object]:
    """The family's saved megamat runs (E184's `base_runs`)."""
    return _e184().base_runs(base_name, wirings)


def base_frame_all() -> object:
    """The family's eight wirings' strength entries against half a (E184's `read_entries`), cached in
    entries/base_fit_all.parquet; aligned to E184's base frame of S against half a."""
    E184 = _e184()
    p = entries_dir() / 'base_fit_all.parquet'
    E0 = E184.base_frame('fit')
    if p.exists():
        frame = pd.read_parquet(p)
    else:
        E = E184.read_entries(_megamat_runs(BASE, ALL_WIRINGS), 'fit', stages=E0.stages)
        frame = E.frame
        _put_parquet(frame, p)
    frame = frame.reindex(E0.frame.index)
    for w in S_WIRINGS:
        a, b = frame[w].to_numpy(dtype=float), E0.frame[w].to_numpy(dtype=float)
        if not np.allclose(np.nan_to_num(a, nan=-9), np.nan_to_num(b, nan=-9), rtol=0, atol=1e-12):
            raise RuntimeError(f"the family's entries on {w} are not E184's base frame's")
    return E184.Entries(frame=frame, stages=E0.stages, perm_means=E0.perm_means)


def aplbouton_saved_reads() -> pd.DataFrame:
    """Every saved megamat read at APL->bouton alone in the family under one APL with the family's hold: E183's arms,
    E184's read list (the map's x2 and x1/2 reads, the solutions, the controls, the folds and the points on T), E188's
    and E189's arms. One row per (source, arm, wiring): tag, folders, the profile, its dose and sign (or 'raw')."""
    E183, E184, E188, E189 = _e183(), _e184(), _e188(), _e189()
    rows = []
    for a, s in E183.ARMS.items():
        if s.base == 'F' and len(s.parts) == 1 and s.parts[0].site == E184_SITE:
            q = s.parts[0]
            for w in T_WIRINGS:
                rows.append(dict(source='E183', arm=a, tag=E183.read_tag(a, w), wiring=w, profile=q.profile,
                                 dose=q.dose, sign=q.sign, kind='arm'))
    rl = E184.read_list()
    rl = rl[(rl['site'] == E184_SITE) & (rl['panel'] == PANEL) & (rl['base'] == 'F')]
    for r in rl.itertuples():
        rows.append(dict(source='E184', arm=f'F-{r.profile}', tag=str(r.tag), wiring=str(r.wiring),
                         profile=str(r.profile), dose='raw', sign=1, kind=str(r.stage)))
    for a, s in E188.ARMS.items():
        if s.base == 'F' and s.context == 'one' and s.site == E184_SITE and s.step in ('1', '1b', '2'):
            for w in ALL_WIRINGS:
                rows.append(dict(source='E188', arm=a, tag=f'{a}_{PANEL}_{w}', wiring=w, profile=s.profile,
                                 dose=s.dose, sign=s.sign, kind='arm'))
    for a, s in E189.ARMS.items():
        if s.base == 'F' and s.hold == 'family' and s.site == E184_SITE and s.step == '1':
            for w in ALL_WIRINGS:
                rows.append(dict(source='E189', arm=a, tag=f'{a}_{PANEL}_{w}', wiring=w, profile=s.profile,
                                 dose=s.dose, sign=s.sign, kind='arm'))
    return pd.DataFrame(rows)


def _source_dirs(source: str) -> List[Path]:
    return {'E183': _e183().read_dirs, 'E184': _e184().read_dirs, 'E188': _e188().read_dirs,
            'E189': _e189().read_dirs}[source]()


def _applied_scores(row: Mapping, glomeruli: Sequence[str], profiles: Mapping) -> Optional[np.ndarray]:
    """A saved read's applied log-gains over `glomeruli` on its wiring: the screen's `part_scores` at its dose and sign
    on the wiring's APL->bouton weights (raw for E184's files)."""
    E183, E184 = _e183(), _e184()
    if row['source'] == 'E184':
        try:
            sc = E183.load_profile(str(row['profile']), E184_SITE, root=E184.profiles_dir())
        except FileNotFoundError:
            return None
        return sc.reindex(list(glomeruli)).fillna(0.0).to_numpy(dtype=float)
    prof = profiles.get((row['source'], row['profile']))
    if prof is None:
        return None
    bw, W = E183.base_weights(BASE, str(row['wiring']))
    sc, _ = E183.part_scores(E183.Part(str(row['profile']), E184_SITE, str(row['dose']), int(row['sign'])), prof, W,
                             bw['wAPLPN_unscaled'])
    return np.array([sc.get(g, 0.0) for g in glomeruli], dtype=float)


def _saved_profiles(rows: pd.DataFrame) -> Dict[Tuple[str, str], pd.Series]:
    """The profiles of the saved arms by (source, name), through their experiments' loaders under their locks."""
    E183, E188, E189 = _e183(), _e188(), _e189()
    out = {}
    for src, name in sorted({(r.source, r.profile) for r in rows.itertuples() if r.source != 'E184'}):
        try:
            if src == 'E183' or name in ('C', 'P'):
                out[(src, name)] = E183.load_profiles([name], E183.require_lock(check_git=False))[name]
            elif src == 'E188' or name in E189.DRAWS:
                out[(src, name)] = E188.load_profiles([name], E188.require_lock(check_git=False))[name]
            else:
                out[(src, name)] = E189.load_profiles([name], E189.require_lock(check_git=False))[name]
        except (RuntimeError, FileNotFoundError, ValueError, KeyError) as e:
            print(f'E190 step 0: profile {name} of {src} not loaded ({type(e).__name__}: {e})', flush=True)
    return out


def map_check(log=print) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 0's first table: E184's map at APL->bouton against every saved read at that site. Per read (on its own
    wiring against half a): the read change of the stage error (the read's minus the family's on the same wiring), the
    map's first-order prediction (the loss's gradient at the wiring's own residuals times the applied log-gains) and its
    linearized prediction (the Gauss-Newton loss at them), from E184's map columns (taken as every wiring's change).
    Returns (per read, by dose: n, the correlation, the median ratio of read to first-order, the share of agreeing
    signs)."""
    E184 = _e184()
    M, _ = E184.build_map(E184_SITE, BASE)
    E0 = base_frame_all()
    rows = aplbouton_saved_reads()
    profs = _saved_profiles(rows)
    out = []
    for r in rows.to_dict('records'):
        w = str(r['wiring'])
        res = entry_values(str(r['tag']), w, 'fit', _source_dirs(str(r['source'])))
        if res is None:
            continue
        s = _applied_scores(r, M.glomeruli, profs)
        if s is None:
            continue
        vb = E0.frame[w].to_numpy(dtype=float)
        wb = E184.entry_weights(E0, vb)
        rb = E184.residuals(E0, vb, weights=wb)
        rr_ = E184.residuals(E0, res[0], weights=E184.entry_weights(E0, res[0]))
        lb, lr = float(np.linalg.norm(rb)), float(np.linalg.norm(rr_))
        grad = (M.A.T @ rb) / lb if lb > 0 else np.zeros(M.k)
        lin = float(np.linalg.norm(rb + M.A @ s)) - lb
        dose = 'raw' if r['dose'] == 'raw' else f"{r['dose']}{'r' if int(r['sign']) < 0 else ''}"
        out.append(dict(r, dose_group=r['dose'] if r['source'] != 'E184' else f"raw:{r['kind']}", dose_sign=dose,
                        held=bool(res[2]), loss_family=lb, loss_read=lr, change_read=lr - lb,
                        change_first_order=float(grad @ s), change_linear=lin,
                        scores_l1=float(np.abs(s).sum()), scores_max=float(np.abs(s).max()) if len(s) else 0.0))
        if len(out) % 25 == 0:
            log(f'E190 step 0 map check: {len(out)} reads read')
    tab = pd.DataFrame(out)
    summ = []
    if len(tab):
        for d, g in tab[tab['held']].groupby('dose_group'):
            x, y = g['change_first_order'].to_numpy(), g['change_read'].to_numpy()
            ok = np.abs(x) > 0
            summ.append(dict(dose=d, n=len(g), r=float(np.corrcoef(x, y)[0, 1]) if len(g) > 2 and x.std() > 0 else None,
                             median_ratio=float(np.median(y[ok] / x[ok])) if ok.any() else None,
                             share_same_sign=float(np.mean(np.sign(x[ok]) == np.sign(y[ok]))) if ok.any() else None,
                             mean_read=float(y.mean()), mean_first_order=float(x.mean()),
                             mean_linear=float(g['change_linear'].mean())))
    return tab, pd.DataFrame(summ)


def guard_of_record(log=print) -> dict:
    """The guard's values and spreads of record: E139's class on the eight wirings against all the flies for the family
    (E186's `score_values` and `bars`, as E189's `eight_classes` reads them): each megamat stage's error over all views
    and its spread."""
    F0 = _e136()
    from experiments import E186_apl_plasticity_rule as E186
    stages = tuple(F0.LOSS_STAGES)
    with _family_module() as F, F.paths(out=out_dir()):
        vals = E186.score_values(F, [F0.FAMILY], {F0.FAMILY: tuple(ALL_WIRINGS)}, stages)
        bb = E186.bars(F, stages, vals)
    g = vals['g_mega'][F0.FAMILY]
    sp = bb['g_spreads']
    rec = dict(values=_js(g), spreads=_js(sp), strength_spreads=_js(bb['spreads']), planner=GUARD_PLANNER,
               words="E139's guard (all views) for the family on the eight wirings against all the flies")
    log(f'E190 step 0 guard of record: {json.dumps(rec["values"])[:300]} spreads {json.dumps(rec["spreads"])[:300]}')
    return rec


def cell_prediction(cell: str, M) -> dict:
    """Step 0 for a cell before its first step: the map's linear (Gauss-Newton) fall of the ridge's solution where
    fitted and on odors left out (E184's `ridge_solution`), and its first-order fall (the gradient along it), for the
    true flies and for each of E136's 20 permutations (each permutation's residuals as the targets)."""
    E184 = _e184()
    rid = E184.ridge_solution(M)
    s = np.asarray(rid['scores'], dtype=float)
    l0 = float(np.linalg.norm(M.r0))
    out = dict(cell=cell, k=int(M.k), true=dict(loss0=rid['loss0'], fall_linear=rid['fall_pred'],
                                                fall_loo=rid['fall_loo'], lam_rel=rid['lam_rel'],
                                                fall_first_order=float(-(M.A.T @ M.r0) @ s / l0) if l0 > 0 else 0.0,
                                                n_at_bound=rid['n_at_bound']),
               perms={})
    for k, r0k in sorted(M.r0_perm.items()):
        sol = E184.ridge_solution(M, R0=np.atleast_2d(r0k))
        sk = np.asarray(sol['scores'], dtype=float)
        lk = float(np.linalg.norm(r0k))
        out['perms'][int(k)] = dict(loss0=sol['loss0'], fall_linear=sol['fall_pred'], fall_loo=sol['fall_loo'],
                                    fall_first_order=float(-(M.A.T @ r0k) @ sk / lk) if lk > 0 else 0.0)
    pf = [v['fall_linear'] for v in out['perms'].values()]
    pl = [v['fall_loo'] for v in out['perms'].values()]
    out['summary'] = dict(perm_fall_linear_median=float(np.median(pf)) if pf else None,
                          perm_fall_loo_median=float(np.median(pl)) if pl else None,
                          true_beyond_perms_linear=int(sum(out['true']['fall_linear'] > x for x in pf)),
                          true_beyond_perms_loo=int(sum(out['true']['fall_loo'] > x for x in pl)), n_perms=len(pf),
                          closes_nothing="no cell is closed on a prediction")
    return out


def part_step0(log=print, parts: Sequence[str] = ('guard', 'folds', 'cells', 'map')) -> dict:
    """Step 0 (no simulation; after the lock): the guard's values and spreads of record (step0_guard.json), the fold
    assignment (step0_folds.json), each site cell's map prediction where its map is in (step0_cell_<cell>.json, never
    rewritten), and E184's map at APL->bouton against every saved read at that site (step0_map_check.csv,
    step0_map_check_by_dose.csv). Returns the record (step0.json)."""
    lock = require_lock(check_git=False)
    t0 = time.time()
    out = dict(experiment=EXPERIMENT, part='step 0 (no simulation)', host=_host(), time=_now(),
               lock_sha256=lock['sha256'], **_commits())
    if 'folds' in parts:
        folds = _e184().fold_odors(_megamat_odors())
        if folds != lock['fits']['folds']:
            raise RuntimeError("the fold assignment is not the lock's")
        _write_json(out_dir() / 'step0_folds.json', dict(folds=folds, seed=_e184().FOLD_SEED, n=N_FOLDS))
        out['folds'] = folds
    if 'guard' in parts:
        g = guard_of_record(log)
        _write_json(out_dir() / 'step0_guard.json', dict(g, lock_sha256=lock['sha256'], time=_now(), host=_host()))
        out['guard'] = g
    if 'cells' in parts:
        out['cells'] = {}
        for site in SITES:
            p = out_dir() / f'step0_cell_{site}.json'
            if p.exists():
                out['cells'][site] = 'written before'
                continue
            if not map_state(site)['complete']:
                out['cells'][site] = 'map not in'
                continue
            M, _ = site_map(site)
            rec = cell_prediction(site, M)
            _write_json(p, dict(rec, lock_sha256=lock['sha256'], time=_now(), host=_host()))
            out['cells'][site] = rec['true']
            log(f"E190 step 0 cell {site}: linear fall where fitted {rec['true']['fall_linear']:.4f}, on odors left out "
                f"{rec['true']['fall_loo']:.4f}; permutations' median {rec['summary']['perm_fall_linear_median']:.4f} "
                f"/ {rec['summary']['perm_fall_loo_median']:.4f}")
    if 'map' in parts:
        tab, summ = map_check(log)
        _write_csv(tab, 'step0_map_check.csv')
        _write_csv(summ, 'step0_map_check_by_dose.csv')
        log(summ.round(4).to_string(index=False) if len(summ) else 'E190 step 0: no saved read at APL->bouton read')
        out['map_check'] = json.loads(summ.to_json(orient='records')) if len(summ) else []
        out['map_check_n'] = int(len(tab))
    out['seconds'] = round(time.time() - t0, 1)
    old = _read_json(out_dir() / 'step0.json')
    _write_json(out_dir() / 'step0.json', dict(old, **out))
    return out


# ---------------------------------------------------------------------------
# piece 2: the fits, the advance and the score

def part_advance(log=print) -> dict:
    """Accepts or ends each cell's step and lists the next reads (no simulation). Piece 2."""
    raise NotImplementedError('E190 piece 2: the fits are not written yet')


def part_score(log=print) -> dict:
    """The classes, the gates' listings and the outcome. Piece 2."""
    raise NotImplementedError('E190 piece 2: the score is not written yet')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'step0', 'identity', 'plan', 'list', 'read', 'advance', 'score'))
    ap.add_argument('--which', nargs='*', default=list(IDENTITIES), choices=IDENTITIES, help='--part identity: which')
    ap.add_argument('--step0', nargs='*', default=['guard', 'folds', 'cells', 'map'],
                    choices=('guard', 'folds', 'cells', 'map'), help='--part step0: which parts')
    ap.add_argument('--steps', nargs='*', default=None, help="--part read: only these steps of the read list")
    ap.add_argument('--cells', nargs='*', default=None, help="--part read: only these cells")
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)', flush=True)
    elif a.part == 'step0':
        part_step0(parts=a.step0)
    elif a.part == 'identity':
        rec = part_identity(a.which)
        bad = [k for k in a.which if not (rec.get(k) or {}).get('exact')]
        if bad:
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact for {bad}: "
                             f"{[(rec.get(k) or {}).get('differ') for k in bad]}")
    elif a.part == 'plan':
        part_plan()
    elif a.part == 'list':
        part_list()
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.steps, a.cells, a.reverse, a.reclaim, a.max_rss_gb or None)
    elif a.part == 'advance':
        part_advance()
    else:
        part_score()


if __name__ == '__main__':
    main()

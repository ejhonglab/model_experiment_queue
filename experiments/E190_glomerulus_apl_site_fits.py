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

Amendment a2 (experiments/E190_a2_compartments.py): APL as the calyx's compartments (the contexts Z_CONTEXTS), gains by
compartment at four sites (Z_SITES), two identities that gate a2's reads alone (A2_IDENTITIES), a wave of its own kept in
read_list_a2.csv (a lane at an older commit never takes one; `read_list` gives both, and a lane takes a2's reads behind
the others), the cap A2_CAP.

Parts (CLI `--part`): lock; amend-p2; amend-a1; amend-a2; step0 [--step0 ... a2]; identity [--which zero sparse L0 G
L1 Zunits Zhalves]; plan; read --lane <host>-<n> [--steps ...] [--reverse] [--max-rss-gb G]; list; advance; score.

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
import contextlib
import gc
import hashlib
import json
import os
import re
import socket
import sys
import time
from dataclasses import dataclass, field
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
# the cap: 2,400 in the lock of record, 2,950 since amendment a1
READ_CAP = 2950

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
CONTEXTS: Tuple[str, ...] = ('F', 'L0', 'G', 'K0', 'A1', 'L1', 'L0p3', 'L3')
CONTEXT_BASE: Dict[str, str] = {'F': 'F', 'L0': 'F', 'G': 'F', 'K0': 'K', 'A1': 'A1', 'L1': 'F', 'L0p3': 'F', 'L3': 'F'}
LOCAL: Tuple[str, ...] = ('L0', 'G')
# amendment a1: L0's units at a coupling above 0 (E162's coupling names), read through E187's hold with E162's build
COUPLED: Dict[str, str] = {'L1': '1', 'L0p3': '0.3', 'L3': '3'}
UNITS_CONTEXTS: Tuple[str, ...] = ('L0',) + tuple(COUPLED)
CONTEXT_WORDS: Dict[str, str] = {
    'F': "the unrefitted family under one APL (E183's runner)",
    'L0': ("APL as the hemibrain's 529 arbor units, uncoupled (E162's U0, through E187's `hold_and_run`)"),
    'G': ("one APL unit per glomerulus on its own channel (E185's ch-own-b100, through E187's `hold_and_run`)"),
    'K0': "the family without its breadth weighting of APL->KC (E161's K0, E171's base K)",
    'A1': "the fitted model (E136's A1 at its fitted point, E171's base A1)",
    'L1': "L0's units at coupling 1 (E162's U1; amendment a1)",
    'L0p3': "L0's units at coupling 0.3 (E162's U0.3; amendment a1, gated)",
    'L3': "L0's units at coupling 3 (E162's U3; amendment a1, gated)",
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
# amendment a1's fifth identity: every score 0 in L1 on P3 against E162's saved U1 read; it gates L1's reads alone
L1_IDENTITY = 'L1'
A1_ID = 'a1'
A1_NOTE = 'notes/E190_amendment_a1_planner.md'
# a1's local cells (cell, context), fitted whatever the probes say; their maps' columns read on the hemibrain wiring
LOCAL_CELLS: Tuple[Tuple[str, str], ...] = (('joint', 'L0'), ('joint', 'G'), ('counted', 'L0'))
LOCAL_MAP_WIRING = 'real'
# a1's bases beside the entry's: L0 and G on P1 and P2
A1_BASES: Dict[str, Tuple[str, ...]] = {'L0': ('P1', 'P2'), 'G': ('P1', 'P2')}

# amendment a2 (experiments/E190_a2_compartments.py): APL as the calyx's compartments, 'Z' and the partition's name;
# the random partitions 'ZD<n>r<i>' (the units dealt at random into n equal parts, draw i); gains by compartment at four
# sites; two identities that gate a2's reads alone; a wave of its own, kept in read_list_a2.csv
A2_ID = 'a2'
Z_PARTITIONS: Tuple[str, ...] = ('H2', 'Q4', 'R3', 'C12', 'K64', 'H1', 'L4')
Z_RANDOM_SIZES: Tuple[int, ...] = (2, 3, 4, 12, 64)
Z_RANDOM_DRAWS = 3
Z_CONTEXTS: Tuple[str, ...] = (tuple(f'Z{p}' for p in Z_PARTITIONS)
                               + tuple(f'ZD{n}r{i}' for n in Z_RANDOM_SIZES for i in range(1, Z_RANDOM_DRAWS + 1)))
ALL_CONTEXTS: Tuple[str, ...] = CONTEXTS + Z_CONTEXTS
CONTEXT_BASE.update({c: 'F' for c in Z_CONTEXTS})
CONTEXT_WORDS.update({c: (f"the family with APL as the calyx's compartments {c[1:]} (amendment a2)" if c[1] != 'D' else
                          f"the family with APL as the arbor's units dealt at random into {c[2:].split('r')[0]} equal "
                          f"compartments, draw {c.split('r')[-1]} (amendment a2)") for c in Z_CONTEXTS})
Z_SITES: Tuple[str, ...] = ('zaplbouton', 'zboutonapl', 'zaplclaw', 'zclawapl')
A2_IDENTITIES: Tuple[str, ...] = ('Zunits', 'Zhalves')
A2_WAVE = 'a2'
A2_BUDGET = 1020
A2_CAP = 3400
A2_STEPS: Tuple[str, ...] = ('zbase', 'zlmap', 'zmap', 'zcarry', 'zfold', 'zfit', 'zguarded', 'zonT', 'zfoldc', 'zback',
                             'zlabel', 'zperm', 'zpermT', 'zrand', 'zpanel')
READ_LIST_A2 = 'read_list_a2.csv'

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
    '2': dict(words=("probes in L0 and G, within each context's own map (a1: every free glomerulus at x2 at the five "
                     "sites in L0 and G on the hemibrain wiring), and the contexts' bases where not saved"), budget=447,
              steps=('probe', 'lmap', 'base')),
    '3': dict(words='the fits of seven cells and of a1\'s three local cells (the steps, the guarded steps)', budget=732,
              steps=('fit', 'guarded')),
    '4': dict(words="each cell's points on T against both halves (a1: the local points too)", budget=116,
              steps=('onT',)),
    '5': dict(words='controls: odor folds, label draws, fits to odor-permuted flies (a1: in the contexts too)',
              budget=596, steps=('fold', 'label', 'perm', 'permT')),
    '67': dict(words=("contexts (transplants, K0's own fit) and confirmation (panels, refits without each fold, the fit "
                      "made again at the fitted model); a1: the reverse transplants, L1 and the other couplings, G's "
                      "panel bases"), budget=743,
               steps=('transplant', 'ctxmap', 'ctxfit', 'ctxT', 'ctxfold', 'panel', 'refit', 'a1map', 'a1fit',
                      'reverse', 'coupled', 'pbase')),
}
# the budgets in the lock of record, before amendment a1
WAVES_OF_RECORD: Dict[str, int] = {'1': 304, '2': 163, '3': 504, '4': 84, '5': 396, '67': 876}
STEP_WAVE: Dict[str, str] = {s: w for w, d in WAVES.items() for s in d['steps']}
STEP_WAVE.update({s: A2_WAVE for s in A2_STEPS})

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


def _e185():
    from experiments import E185_glomerulus_apl_channels as E185
    return E185


def _a2():
    from experiments import E190_a2_compartments as Z
    return Z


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
    if context not in ALL_CONTEXTS:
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


def _read_list_file(name: str) -> pd.DataFrame:
    p = out_dir() / name
    if not p.exists():
        return pd.DataFrame(columns=list(READ_COLUMNS))
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df['order'] = df['order'].astype(int)
    return df


def read_list() -> pd.DataFrame:
    """read_list.csv and amendment a2's read_list_a2.csv after it (the folder made `fresh` first), every column as
    text but 'order'. a2's rows are kept in a file of their own so that a lane at an older commit, which reads
    read_list.csv alone, never takes a read in a compartment context."""
    fresh(out_dir())
    main, a2 = _read_list_file(READ_LIST), _read_list_file(READ_LIST_A2)
    if not len(a2):
        return main
    return pd.concat([main, a2], ignore_index=True) if len(main) else a2


def profiles_json(entries: Mapping[str, Tuple[str, str]]) -> str:
    """The read list's 'profiles': {site: [file name, sha256]} in SITES' order (a2's compartment sites, Z_SITES,
    after)."""
    return json.dumps({s: list(entries[s]) for s in SITES + Z_SITES if s in entries}, sort_keys=False)


def limits(lock: Mapping) -> Tuple[int, Dict[str, int]]:
    """The cap and the waves' budgets in force under a lock: amendment a2's (A2_CAP; WAVES and wave a2's A2_BUDGET) once
    the lock holds it, else a1's (READ_CAP, WAVES) once it holds that, else the lock of record's (2,400;
    WAVES_OF_RECORD)."""
    if f'{AMENDMENT_PREFIX}{A2_ID}' in lock:
        return A2_CAP, dict({w: int(d['budget']) for w, d in WAVES.items()}, **{A2_WAVE: A2_BUDGET})
    if f'{AMENDMENT_PREFIX}{A1_ID}' in lock:
        return READ_CAP, {w: int(d['budget']) for w, d in WAVES.items()}
    return int(lock.get('read_cap', 2400)), dict(WAVES_OF_RECORD)


def append_reads(rows: Sequence[dict], cap: Optional[int] = None, budgets: Optional[Mapping[str, int]] = None
                 ) -> pd.DataFrame:
    """Adds rows to read_list.csv (a2's wave to read_list_a2.csv; a tag already listed is kept as it is) after the
    last, each with its wave; refuses past the cap in all or past a wave's budget (`limits`; READ_CAP and WAVES by
    default), over both files. Returns the list (both)."""
    cap = READ_CAP if cap is None else int(cap)
    budgets = {w: int(d['budget']) for w, d in WAVES.items()} if budgets is None else dict(budgets)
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
    over = {w: n for w, n in per_wave.items() if n > budgets.get(w, 0)}
    if len(df) > cap or over:
        raise RuntimeError(f'the read list would pass the cap ({len(df)} of {cap}) or a wave\'s budget ({over})')
    for name, sel in ((READ_LIST, df['wave'] != A2_WAVE), (READ_LIST_A2, df['wave'] == A2_WAVE)):
        if not any((r['wave'] == A2_WAVE) == (name == READ_LIST_A2) for r in new):
            continue
        tmp = out_dir() / f'.{name}.{_host()}.{os.getpid()}.tmp'
        df[sel].to_csv(tmp, index=False)
        os.replace(tmp, out_dir() / name)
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


A1_G_SITES_ORDER: Tuple[str, ...] = ('boutonapl', 'kcapl', 'aplbouton', 'aplkc', 'aplclaw')


def local_column_rows(free: Optional[Sequence[str]] = None) -> List[dict]:
    """Amendment a1's local columns: every free glomerulus at x2 at each of the five sites in L0 and in G on the
    hemibrain wiring (360 reads; the probed eight's reads there are the same reads), L0's first, then G's with the
    three sites from APL last (a1's order of dropping); the profile files the maps' (guarded)."""
    rows = []
    for ctx, sites in (('L0', SITES), ('G', A1_G_SITES_ORDER)):
        for site in sites:
            rows += [dict(r, kind='lmap') for r in map_rows(site, free, ctx, (LOCAL_MAP_WIRING,), 'lmap')]
    return rows


def a1_base_rows() -> List[dict]:
    """Amendment a1's four bases: L0 and G on P1 and P2, read with every score 0 where no saved read is."""
    E187 = _e187()
    return [_row('base', ctx, 'base', w, {}, kind='base') for ctx, ws in A1_BASES.items() for w in ws
            if E187.saved_base_run(ctx, w) is None]


def check_a1_rows(rows: Sequence[Mapping]) -> None:
    """RuntimeError unless every a1 read follows its rule: a local column is its site's map file at its glomerulus, in
    L0 or G, on the hemibrain wiring; a base has no profile, in L0 or G."""
    for r in rows:
        prof = json.loads(r['profiles'] or '{}')
        if r['step'] == 'lmap':
            ok = (r['context'] in LOCAL and r['wiring'] == LOCAL_MAP_WIRING and list(prof) == [r['site']]
                  and prof[r['site']][0] == map_label(r['site'], r['glomerulus']))
        elif r['step'] == 'base':
            ok = r['context'] in LOCAL and not prof
        else:
            ok = False
        if not ok:
            raise RuntimeError(f"{r['tag']}: not an a1 read by its rule")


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
    against its lock; in L1 (and the gated couplings) `hold_and_run_coupled`; in a compartment context (a2) its
    `hold_and_run_zone`. Returns E183's dict with 'build', 'apl_off' and 'potentials' (None under one APL)."""
    if context in LOCAL:
        if panel != PANEL:
            raise ValueError(f'{context}: megamat only')
        E187 = _e187()
        lk185 = E187.context_check(context, E187.require_lock(check_git=False))
        return E187.hold_and_run(context, wiring, weights, W, label, lock185=lk185)
    if context in COUPLED:
        if panel != PANEL:
            raise ValueError(f'{context}: megamat only')
        return hold_and_run_coupled(COUPLED[context], wiring, weights, W, label)
    if context in Z_CONTEXTS:
        if panel != PANEL:
            raise ValueError(f'{context}: megamat only (a panel path in a compartment context is written only if a gate '
                             f'opens it)')
        return _a2().hold_and_run_zone(context, wiring, weights, W, label, lock=require_lock(check_git=False))
    rr = _e184().hold_and_run_panel(CONTEXT_BASE[context], wiring, panel, weights, label)
    rr.update(build=None, apl_off=None, potentials=None)
    return rr


def build_coupled(coupling: str, wiring: str, params: Mapping[str, float], weights: Mapping[str, pd.Series]):
    """L0's units at a coupling above 0 (amendment a1): E187's L0 build (`build_context`) with E162's coupling of that
    name in place of 0: E162's `build_units` with the hemibrain's tables and its `check_build`, the four weights set in
    place (E187's `_set_cells`) and the tables' support checked again with them. Returns (built, claw reader, build
    record)."""
    from kcq import apl_units as AU
    E162, E187 = _e162(), _e187()
    built = E162.build_units(wiring, PANEL, dict(params), E162.coupling_value(coupling), E187.L0_TABLES)
    rec = dict(E162.check_build(built, E187.L0_TABLES))
    E187._set_cells(built, weights)
    mp, rv, _ = built.vars()
    if int(mp.kc.n_apl_units) != int(rec['n_units']):
        raise RuntimeError(f"{mp.kc.n_apl_units} units in olfsysm, the build's {rec['n_units']}")
    sup = AU.support(AU.tables_of(rv, E187.L0_TABLES), E187._au_weights(weights))
    AU.check_support(sup)
    rec.update(support_arm=sup, coupling=coupling, coupling_value=E162.coupling_value(coupling))
    return built, AU.UnitsClawReader(), rec


def hold_and_run_coupled(coupling: str, wiring: str, weights: Mapping[str, pd.Series], W: pd.DataFrame,
                         label: str) -> dict:
    """E187's `hold_and_run` for L0 with the units at `coupling` (`build_coupled`): the family's saved megamat run's
    start and counts, E161's hold, E162's APL-off check, both conditions run with every stage saved and the claws read
    with their own unit's inhibition, which must give the hold's outputs exactly; the units' potentials beside."""
    from experiments import E134_population_baseline as B
    from kcq import apl_units as AU
    from kcq import stage_readings as R
    E161, E162, E171, E187 = _e161(), _e162(), _e171(), _e187()
    t0 = time.time()
    with _family_module() as F:
        rlock = R.require_lock()
        p0, start = E171.start_of(BASE, wiring, PANEL)
        orn = B.panel_input(PANEL)
        read_targets = F.read_targets(wiring, PANEL, orn.shape[1], rlock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built, reader, build = build_coupled(coupling, wiring, p0, weights)
    hold = E161.hold_arm(built, p0, targets[:2], size, label=label)
    if int(hold['on'][0].size) != size:
        raise RuntimeError(f"{label}: {hold['on'][0].size} entries, the saved run {size}")
    off = E162.apl_off_check(hold, start)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    AU.RECORDS.clear()
    out = B.run_stages(B.Point(PANEL, 'held', wiring), built, p, poff, claw_reader=reader)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    pot = E162.potentials_table(list(AU.RECORDS), int(build['n_units']))
    AU.RECORDS.clear()
    _, rv, _ = built.vars()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(), build=build,
                apl_off=off, potentials=pot, seconds=round(time.time() - t0, 1), peak_rss_gb=E187._peak_rss_gb())


def row_profiles(row: Mapping) -> Dict[str, object]:
    """A listed read's scores by site, each file's sha256 checked against the list's: by glomerulus (a Series) at
    SITES, gains by compartment (a2's `ZProfile`) at Z_SITES."""
    ent = json.loads(str(row.get('profiles') or '{}') or '{}')
    out = {}
    for s, (nm, sha) in ent.items():
        out[s] = _a2().load_zprofile(nm, s, sha) if s in Z_SITES else load_scores(nm, s, sha)
    return out


def run_read(row: Mapping) -> dict:
    """One listed read without claiming or saving: its profiles (`row_profiles`) as raw parts (`point_weights`; gains
    by compartment a2's `zone_point_weights`) through `hold_and_run`; adds 'weights', 'base_weights', 'W' and
    'factor_record'."""
    profs = row_profiles(row)
    zp = {s: v for s, v in profs.items() if s in Z_SITES}
    if zp:
        w, bw, W, rec = _a2().zone_point_weights(str(row['context']), str(row['wiring']),
                                                 {s: v for s, v in profs.items() if s not in Z_SITES}, zp)
    else:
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
    elsewhere; released on failure), refused until part I and the identities of record it stands on are exact (a read
    in L1 L1's identity too; a read of wave a2 a2's two identities, under a lock that holds a2)."""
    from experiments import E134_population_baseline as B
    tag = str(row['tag'])
    if done is not None and tag in done:
        return None
    st = identity_state(lock)
    if st != 'exact':
        raise RuntimeError(f"{tag}: E190's part I is {st}")
    if str(row['context']) in COUPLED:
        st = identity_state(lock, (L1_IDENTITY,))
        if st != 'exact':
            raise RuntimeError(f"{tag}: L1's identity (amendment a1) is {st}")
    if str(row.get('wave', '')) == A2_WAVE or str(row['context']) in Z_CONTEXTS:
        if f'{AMENDMENT_PREFIX}{A2_ID}' not in lock:
            raise RuntimeError(f"{tag}: amendment a2 is not in this lane's lock")
        st = identity_state(lock, A2_IDENTITIES)
        if st != 'exact':
            raise RuntimeError(f"{tag}: a2's identities are {st}")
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
    lane ends when none is left to it. Amendment a2's reads (wave a2) are taken only once every other listed read open
    to the lane is taken, and only under a lock that holds a2 with a2's two identities exact (a failed one, outcome
    (y), stops a2's reads alone). After a read, once the memory passes `max_rss_gb`, the process exits with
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
        if identity_state(lock, (L1_IDENTITY,)) != 'exact':
            rl = rl[~rl['context'].isin(tuple(COUPLED))]
        a2_rows = rl['wave'] == A2_WAVE
        if a2_rows.any() and not a2_open(lock):
            rl = rl[~a2_rows]
        rows = [r for r in (rl.iloc[::-1] if reverse else rl).to_dict('records')
                if str(r['tag']) not in done and str(r['tag']) not in tried]
        # a2's reads behind the others, forward or from the far end
        todo = [r for r in rows if r['wave'] != A2_WAVE] + [r for r in rows if r['wave'] == A2_WAVE]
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


def a2_open(lock: Mapping) -> bool:
    """Whether a2's reads may be taken under `lock`: it holds amendment a2 and a2's two identities are exact."""
    return f'{AMENDMENT_PREFIX}{A2_ID}' in lock and identity_state(lock, A2_IDENTITIES) == 'exact'


def check_listed(rl: pd.DataFrame, lock: Mapping) -> None:
    """RuntimeError unless every listed read of step 1 is the lock's (its tag and profiles), every listed probe
    follows the lock's rule (its profile its site's map file at its glomerulus, in L0 or G), and, under a lock that
    holds a2, every a2 read its rule (`E190_a2_compartments.check_rows`)."""
    fixed = {r['tag']: r['profiles'] for r in (lock.get('reads') or {}).get('step1') or []}
    for r in rl.to_dict('records'):
        if r['step'] in ('map', 'counted'):
            if r['tag'] not in fixed or json.loads(r['profiles']) != json.loads(fixed[r['tag']]):
                raise RuntimeError(f"{r['tag']}: a step-1 read that is not the lock's")
        elif r['step'] == 'lmap':
            check_a1_rows([r])
        elif r['step'] == 'probe':
            got = json.loads(r['profiles'])
            if r['context'] not in LOCAL or list(got) != [r['site']] or \
                    got[r['site']][0] != map_label(r['site'], r['glomerulus']):
                raise RuntimeError(f"{r['tag']}: a probe that is not its site's map file in a local context")
        elif r['step'] in A2_STEPS:
            if f'{AMENDMENT_PREFIX}{A2_ID}' in lock:
                _a2().check_rows([r], lock)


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
        cap, _ = limits(require_lock(check_git=False))
        log(f'{len(rl)} reads listed of the cap {cap}')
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


def identity_coupled(context: str = L1_IDENTITY) -> dict:
    """'L1' (amendment a1): every score 0 in L1 on P3 (`hold_and_run_coupled` at coupling 1) against E162's saved
    U1_megamat_P3 (E187's `identity_record`, with the weights the base's)."""
    E162, E183, E187 = _e162(), _e183(), _e187()
    c = COUPLED[context]
    saved = E162.load_variant_run(SimpleNamespace(arm=E162.arm_name(c), panel=PANEL, wiring=IDENTITY_WIRING,
                                                  half=None))
    if saved is None:
        raise FileNotFoundError(f'{context}: no saved E162 read {E162.arm_name(c)} on {IDENTITY_WIRING}')
    pot = None
    tag = E162.read_tag(c, E187.L0_TABLES, PANEL, IDENTITY_WIRING)
    for d in E162.read_dirs():
        q = Path(d) / f'{tag}_unit_potentials.parquet'
        if q.exists():
            pot = pd.read_parquet(q)
            break
    w, bw, W, _ = point_weights(context, IDENTITY_WIRING, zero_profiles(), all_sites=True)
    same = bool(all(np.array_equal(w[k].to_numpy(), bw[k].to_numpy()) for k in E183.CELLS))
    rr = hold_and_run(context, IDENTITY_WIRING, PANEL, w, W, f'E190 identity {context}')
    rec = dict(E187.identity_record(rr, saved, context, pot), weights_are_base=same, seconds=rr['seconds'],
               peak_rss_gb=rr['peak_rss_gb'])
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
    rec = dict(old) if old.get('lock_sha256') in (_lock_chain(lock) | shared_chain()) else {}
    rec.update(wiring=IDENTITY_WIRING, lock_sha256=lock['sha256'])
    fns = dict(zero=identity_zero, sparse=identity_sparse, L0=lambda: identity_context('L0'),
               G=lambda: identity_context('G'), L1=identity_coupled, Zunits=lambda: _a2().identity_units(),
               Zhalves=lambda: _a2().identity_halves())
    for k in which:
        t0 = time.time()
        r = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), lock_sha256=lock['sha256'],
                 **_commits())
        try:
            r.update(fns[k]())
        except (RuntimeError, ValueError, FileNotFoundError) as e:
            r.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False)
        r['seconds_total'] = round(time.time() - t0, 1)
        rec[k] = r
        print(f"E190 identity {k} on {IDENTITY_WIRING}: exact {r.get('exact')}, differ {r.get('differ')}, hold "
              f"x{r.get('thr_factor')} / x{r.get('apl_factor')}, {r['seconds_total']:.0f} s"
              f"{', ' + r['error'] if 'error' in r else ''}", flush=True)
        rec['exact'] = {x: (rec.get(x) or {}).get('exact') for x in IDENTITIES + (L1_IDENTITY,) + A2_IDENTITIES
                        if x in rec}
        if write:
            _write_json(identity_path(), rec)
    return rec


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256 and those it was amended from."""
    out = {lock.get('sha256')}
    out |= {(a.get('writing') or {}).get('previous_lock_sha256') for a in amendments_of(lock)}
    return {x for x in out if x}


def shared_chain() -> set:
    """The shared copy's sha256 and those it was amended from (results/.../lock.json)."""
    if not lock_path().exists():
        return set()
    text = lock_path().read_text()
    return _lock_chain(dict(json.loads(text), sha256=_sha_text(text)))


def identity_state(lock: Optional[Mapping] = None, which: Sequence[str] = IDENTITIES) -> str:
    """'exact' (each identity of `which` exact under the committed lock, the shared copy, or one either was amended
    from), 'failed' (any failed) or 'missing'. Part I's four by default; L1's identity (a1) gates L1's reads alone."""
    lock = lock if lock is not None else require_lock(check_git=False)
    fresh(out_dir())
    rec = _read_json(identity_path())
    chain = _lock_chain(lock) | shared_chain()
    if not rec:
        return 'missing'
    ex = []
    for k in which:
        r = rec.get(k) or {}
        ok = (r.get('lock_sha256') or rec.get('lock_sha256')) in chain
        ex.append(r.get('exact') if ok else None)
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


def amended_from(newer: str, older: str) -> bool:
    """Whether the lock text `newer` is `older` with amendments appended (every earlier entry byte for byte, the new
    top-level entries all amendments; pure)."""
    if newer == older:
        return True
    head = older.rstrip()[:-1].rstrip()
    if not older.rstrip().endswith('}') or not newer.startswith(head):
        return False
    try:
        a, b = json.loads(older), json.loads(newer)
    except ValueError:
        return False
    extra = [k for k in b if k not in a]
    return bool(extra) and all(str(k).startswith(AMENDMENT_PREFIX) for k in extra) and \
        all(json.dumps(a[k]) == json.dumps(b[k]) for k in a)


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E190_lock.json committed with no uncommitted change, unless not `check_git`);
    results/.../lock.json must hold the same bytes, or the same lock with amendments appended (a lane at an older
    commit keeps reading under the definitions it holds, every one still in force; it takes an amendment's listings
    once it pulls). PermissionError otherwise. Its sha256 in 'sha256', and 'results_sha256' the shared copy's."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    fresh(out_dir())
    mine = LOCK_COPY.read_text()
    if not lock_path().exists() or not amended_from(lock_path().read_text(), mine):
        raise PermissionError(f'{lock_path()} is neither {LOCK_COPY.name} nor it amended')
    lock = json.loads(mine)
    lock['sha256'] = _sha256_file(LOCK_COPY)
    lock['results_sha256'] = _sha256_file(lock_path())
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
    is complete (APL->bouton's on hand), its probes, with the context bases where none is saved; a1's reads and a2's
    first reads as the lock holds them (a2's in read_list_a2.csv; its lanes wait on a2's identities); refuses a read
    beyond the cap or a wave's budget. Returns what it listed."""
    lock = require_lock()
    cap, budgets = limits(lock)
    rl = append_reads(lock_step1_rows(lock), cap, budgets)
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
    rl = append_reads(new, cap, budgets)
    a1 = lock.get(f'{AMENDMENT_PREFIX}{A1_ID}')
    if a1:
        rows_a1 = [dict(r) for r in a1['reads']['listed']]
        check_a1_rows(rows_a1)
        rl = append_reads(rows_a1, cap, budgets)
    if f'{AMENDMENT_PREFIX}{A2_ID}' in lock:
        rl = append_reads(_a2().plan_rows(lock), cap, budgets)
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
    if 'a2' in parts:
        out['a2'] = _a2().part_step0_a2(lock, log)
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
# piece 2: the entries over every view, the cells' maps, the fits, the advance and the score

PIECE2_ID = 'p2'
FITS_FILE = 'fits.json'
GATES_FILE = 'gates.json'
PERM_TARGETS: Tuple[str, ...] = ('pA', 'pB')
# a fit's kind -> the read list's step of its steps' reads
FIT_STEP: Dict[str, str] = {'true': 'fit', 'perm': 'perm', 'refit': 'refit', 'context': 'ctxfit'}
COUNTED_PROFILES: Tuple[str, ...] = ('counted', 'drive', 'claws')
# the counted weight of each site's glomerulus: E83's wnorm key and whether it is per bouton or per claw
COUNTED_WEIGHT: Dict[str, Tuple[str, str]] = {'aplbouton': ('wAPLPN', 'bouton'), 'boutonapl': ('wPNAPL', 'bouton'),
                                              'aplkc': ('wAPLKC', 'claw'), 'aplclaw': ('wAPLKC', 'claw'),
                                              'kcapl': ('wKCAPL', 'claw')}
PIECE2_OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='second_step', point="when a fit takes its second and third steps (the Definitions' 'it ends ... after a "
                                 "step that lowers it by under 0.005' against the Design's 'a cell takes a second step "
                                 "unless no size of either candidate lowered the loss, and a third only if the second "
                                 "lowered it by 0.005 or more')",
         chosen="the Design's: a second step unless no simulated point of the first lowered the loss; a third only if "
                "the second lowered it by 0.005 or more; never more than three (two for a fit to odor-permuted flies)",
         why="the Design is the more specific text, and the budget of step 3 is written for it"),
    dict(id='later_steps', point="the candidates at a fit's second and third steps",
         chosen=("both are solved for the point itself on the map corrected by the secant updates, linearized at the "
                 "current point (the residuals there are the simulated ones): the ridge's shrinks the log-gains toward "
                 "0 (the counted weight), its strength chosen again by leaving one odor out; the free one is the "
                 "bounded least squares; the step is the solved point less the current one, and the free step (not the "
                 "point) is scaled to the screen's dose 1 at each site; the sizes 0.5, 1 and 2 multiply the step, each "
                 "log-gain clipped to +-ln 4"),
         why="at the first step, from the family, point and step are the same; the dose is a step's size"),
    dict(id='free_scale_wiring', point="the wiring on which the free step's dose is measured",
         chosen="the hemibrain wiring ('real'): E183's dose_scale of the site's step over the site's units there",
         why="the counted synapses are the hemibrain's; the screen measured doses per wiring, but a point has one set "
             "of log-gains for every wiring"),
    dict(id='counted_cell', point="the counted-profile cell's three profiles a site and its one candidate",
         chosen=("each profile over the 36 free glomeruli z-scored (E184's zscore): the log of the mean counted weight "
                 "of the site's own synapses per bouton (APL->bouton wAPLPN, bouton->APL wPNAPL) or per claw (APL->KC "
                 "and APL->claw wAPLKC, KC->APL wKCAPL) by glomerulus on the hemibrain wiring (E83's wnorm, 0 where "
                 "the mean is 0), the glomerulus's drive over the 27 stimuli megamat's read leaves out (E184's "
                 "glomerulus_drive) and the log of its claws on the hemibrain wiring (E184's lock); the candidate is "
                 "E184's bounded profile least squares (no ridge, no dose scaling), each log-gain within +-ln 4"),
         why="E184's structured solution's form; the scalars absorb each profile's scale"),
    dict(id='joint_map', point="the joint cell's map",
         chosen="the five sites' maps side by side (180 columns), APL->bouton's E184's; the counted cell's the joint "
                "map times the 15 profiles (block by site)",
         why="the entry's 'the five maps side by side'; no read beyond the maps"),
    dict(id='wall_map', point="the map of the guard's errors (every view) and the guarded step",
         chosen=("every map read's entries over every view (E136's Flies with every view) against half a, the columns "
                 "as the strength map's; the family's errors over every view on S's mean views against half a; each "
                 "stage's spread E139's guard spread (step 0's g_spreads); the guarded step solved from the fit's end "
                 "point's map (the secant updates applied to both maps) by SLSQP: the strength loss with the predicted "
                 "error of every megamat stage over every view held at or under the family's plus its spread, every "
                 "log-gain within +-ln 4, from the family; simulated at 0.5, 1 and 2 times on S (12 reads)"),
         why="E184's constrained solve with the wall's constraints in place of the co-response's"),
    dict(id='perm_fit_points', point="a fit to odor-permuted flies' point and its read on T",
         chosen="its point of record (the lowest loss against its own permuted flies) read on T against half b with "
                "the labels as recorded (4 reads)",
         why="E184's perm controls' form"),
    dict(id='fold_size', point="'simulated on S at the fit's accepted size'",
         chosen="the multiple of the step accepted at the fit's first step (0.5, 1 or 2), applied to each fold's "
                "ridge step from the family; for the counted cell, its one candidate without the fold's odors",
         why="the folds stand for the first step"),
    dict(id='label_draws', point="the label draws of a point with gains at several sites",
         chosen=("one permutation of the 36 glomeruli (numpy's default_rng(seed).permutation, E188's) applied to every "
                 "site's gains; kept when the Pearson correlation of the stacked gains with the point's lies within "
                 "+-0.25; seeds from 2026121701 upward in order; read on T against half b"),
         why="E188's rule, 'the same permutation at every site'"),
    dict(id='holding_points', point="'at most three points that hold on T (the largest falls against half a)'",
         chosen="among every true fit's points (of record, the ridge's, the guarded) under one APL that hold on T, the "
                "three with the largest falls on T against half a, one point a cell at most",
         why="the controls are a cell's"),
    dict(id='transplant_points', point="step 6's 'at most four points'",
         chosen="the holding points of step 5 (up to three), else the cells' points of record with the largest falls "
                "where fitted, and the joint cell's point of record, four at most; each read on T in L0, G, K0 and at "
                "the fitted model (A1)",
         why="the entry's order"),
    dict(id='context_fits', point="a context's own fit and the fit made again at the fitted model",
         chosen="listed only by an amendment written when the score's gate names them (the context's map and base "
                "reads, which the entry budgets inside 'at most 176 each')",
         why="hal's planner is writing the local-APL fits as an amendment (2026-12-17 ~10:00); no local-APL cell is "
             "coded before its text"),
)


# ---------------------------------------------------------------------------
# the entries over every view (the wall)

_FLIES_ALL: Dict[tuple, object] = {}


def _flies_all(F, half: Optional[str], stages: Sequence[str]):
    """E136's Flies of a half on every view (cached apart from E184's strength flies)."""
    key = (half, tuple(stages))
    if key not in _FLIES_ALL:
        _FLIES_ALL[key] = F.Flies(half, stages, views=None)
    return _FLIES_ALL[key]


def read_entries_all(runs: Mapping[str, object], half: Optional[str] = 'fit', stages: Optional[Sequence[str]] = None):
    """E184's `read_entries` on every view (E136's Flies with views None): the entries of every view of every megamat
    stage, so that a stage's error over all views is the root of its weighted squares (E184's `errors_of`)."""
    from kcq import population_fit as P
    from kcq import stage_readings as R
    E184 = _e184()
    F = _e136()
    lock = R.require_lock()
    # the strength loss's stages (E139's readable four), not E136's readable stages under every view (two): the guard
    # reads every view of every megamat stage, as E139's class on the eight wirings does (E136's LOSS_STAGES)
    stages = tuple(stages) if stages is not None else tuple(F.LOSS_STAGES)
    flies = _flies_all(F, half, stages)
    rows, values = [], {c: [] for c in runs}
    reads = {c: R.read_run(run, stages=stages, lock=lock, flies=flies.cache,
                           seed_index=F.seed_index(str(getattr(run, 'wiring', None) or c))) for c, run in runs.items()}
    for st in stages:
        key = (st, F.PANEL, 'on')
        pops = {c: reads[c].populations[key] for c in runs}
        odors = list(next(iter(pops.values())).values.columns)
        ref = flies.reference(st, odors)
        col = F.error_column(st, flies.views)
        counts, n_views = E184.stage_view_counts(list(ref.mean), col == 'error_with_matrix')
        views = {c: P.reference_views(p, ref) for c, p in pops.items()}
        arrays = P.stack_views(list(views.values()), ref)
        for part, m in ref.mean.items():
            v = part.split('/')[0]
            n_parts = counts.get(v, 0)
            for j, e in enumerate(m.index):
                rows.append(dict(stage=st, part=part, entry=str(e), view=v, odors=E184.entry_odors(part, str(e)),
                                 mean=float(m.iloc[j]), unit=float(ref.one_fly[part]), n_views=n_views,
                                 n_parts=n_parts))
            for i, c in enumerate(runs):
                values[c].extend(arrays[part][i].tolist())
    frame = pd.DataFrame(rows).set_index(['stage', 'part', 'entry'])
    for c in runs:
        frame[c] = np.asarray(values[c], dtype=float)
    return E184.Entries(frame=frame, stages=stages)


def base_frame_views() -> object:
    """The family's four S runs' entries over every view against half a (cached in entries/base_fit_views.parquet)."""
    E184 = _e184()
    p = entries_dir() / 'base_fit_views4.parquet'
    if p.exists():
        frame = pd.read_parquet(p)
        return E184.Entries(frame=frame, stages=tuple(dict.fromkeys(frame.index.get_level_values('stage'))))
    E = read_entries_all(_megamat_runs(BASE, S_WIRINGS), 'fit')
    _put_parquet(E.frame, p)
    return E


def entry_values_all(tag: str, wiring: str, dirs: Optional[Sequence[Path]] = None) -> Optional[np.ndarray]:
    """A run's entries over every view against half a, aligned to `base_frame_views` (cached in
    entries/<tag>_fit_views.parquet); None while the run is not saved."""
    p = entries_dir() / f'{tag}_fit_views4.parquet'
    E0 = base_frame_views()
    if p.exists():
        return pd.read_parquet(p)['value'].reindex(E0.frame.index).to_numpy(dtype=float)
    run = load_run(tag, dirs)
    if run is None:
        return None
    E = read_entries_all({wiring: run}, 'fit', stages=E0.stages)
    s = E.frame[wiring].reindex(E0.frame.index)
    _put_parquet(pd.DataFrame({'value': s}), p)
    return s.to_numpy(dtype=float)


def wall_errors(values_all: np.ndarray) -> Dict[str, float]:
    """Each megamat stage's error over every view (and the root mean square) of S's mean views."""
    E184 = _e184()
    E0 = base_frame_views()
    return E184.errors_of(E0, E184.residuals(E0, values_all))


def wall_reference(lock: Optional[Mapping] = None, context: str = BASE) -> dict:
    """The wall: the family's (in a local context the context's base's, a1) error over every view by stage on S's mean
    views against half a, and each stage's spread (step 0's guard of record, E139's g_spreads); a stage's ceiling is
    the two summed."""
    E184 = _e184()
    E0 = base_frame_views()
    if context == BASE:
        fam = wall_errors(E184.s_mean(E0, list(S_WIRINGS)))
    else:
        base = context_r0(context)
        if base is None:
            raise RuntimeError(f"{context}'s base on S is not all read")
        fam = base['wall']
    g = _read_json(out_dir() / 'step0_guard.json')
    if not g:
        raise RuntimeError("step 0's guard of record (step0_guard.json) is not written: run --part step0 first")
    sp = g['spreads']
    stages = list(E0.stages)
    return dict(family={s: fam[f'{s}_error'] for s in stages}, spreads={s: float(sp[s]) for s in stages},
                ceiling={s: fam[f'{s}_error'] + float(sp[s]) for s in stages})


def inside_wall(errs: Mapping[str, float], ref: Mapping) -> bool:
    """Whether every stage's error over every view is at or under the family's plus its spread (pure)."""
    return all(float(errs[f'{s}_error']) <= float(c) + 1e-12 for s, c in ref['ceiling'].items())


# ---------------------------------------------------------------------------
# the cells' maps (pure where they take their inputs)

def gain_index(free: Optional[Sequence[str]] = None) -> List[Tuple[str, str]]:
    """The 180 free gains, (site, glomerulus), site by site in SITES' order."""
    free = free_glomeruli() if free is None else list(free)
    return [(s, g) for s in SITES for g in free]


@dataclass
class CellMap:
    """A cell's linearization at the family.

    Attributes:
        cell, context: the cell (CELLS) and the context of its reads.
        names: the coordinates' names ('<site>:<glomerulus>' or '<site>:<profile>').
        to_gains: the 180 free gains of a point (gain_index) per coordinate (180 x k): gains = to_gains @ x.
        A: the weighted strength map per unit coordinate (entries x k); r0, r0_perm: the family's residuals of S's
            mean views against half a (and under each of E136's permutations); odors, stage, stages as E184's map.
        A_all: the map of the entries over every view (or None); r0_all: the family's residuals over every view.
        excluded: coordinates whose column was set to 0, with why.
        space: 'glomerulus' (gains by glomerulus, `to_gains` onto the 180) or 'compartment' (a2's gains by compartment,
            the coordinates the gains themselves, site by site in Z_SITES' order).
        partition: a2's compartment context of a compartment cell's gains.
    """
    cell: str
    context: str
    names: List[str]
    to_gains: np.ndarray
    A: np.ndarray
    r0: np.ndarray
    r0_perm: Dict[int, np.ndarray]
    odors: List[Tuple[str, ...]]
    stage: np.ndarray
    stages: Tuple[str, ...]
    A_all: Optional[np.ndarray] = None
    r0_all: Optional[np.ndarray] = None
    stage_all: Optional[np.ndarray] = None
    excluded: Dict[str, str] = field(default_factory=dict)
    space: str = 'glomerulus'
    partition: Optional[str] = None

    @property
    def k(self) -> int:
        return len(self.names)

    def linear_map(self):
        """E184's LinearMap of the strength map (for E184's solves)."""
        return _e184().LinearMap(site=self.cell, base=self.context, glomeruli=list(self.names), r0=self.r0, A=self.A,
                                 stage=self.stage, odors=self.odors, stages=self.stages, r0_perm=self.r0_perm,
                                 excluded=dict(self.excluded))


def site_block(site: str, free: Sequence[str]) -> np.ndarray:
    """The 180 x 36 block that puts a site's 36 gains in place."""
    idx = gain_index(free)
    P = np.zeros((len(idx), len(free)))
    for j, g in enumerate(free):
        P[idx.index((site, g)), j] = 1.0
    return P


def counted_cell_profiles(free: Sequence[str], counted_log: Mapping[str, Mapping[str, float]],
                          drive: Mapping[str, float], claws: Mapping[str, float]) -> Tuple[np.ndarray, List[str]]:
    """The counted cell's 15 profiles (pure): for each site its three, z-scored over the free glomeruli (E184's
    zscore): the log of the site's counted weight (`counted_log[site]`), the drive and the log of the claws; as the
    180 x 15 matrix from scalars to gains, and the names."""
    E184 = _e184()
    free = list(free)
    cols, names = [], []
    for site in SITES:
        blk = site_block(site, free)
        for prof, vals in (('counted', counted_log[site]), ('drive', drive), ('claws', claws)):
            z = E184.zscore(pd.Series([float(vals.get(g, 0.0)) for g in free], index=free)).to_numpy(dtype=float)
            cols.append(blk @ z)
            names.append(f'{site}:{prof}')
    return np.array(cols).T, names


def counted_cell_inputs() -> dict:
    """The counted cell's inputs on the hemibrain wiring: per site the log of the mean counted weight per bouton or
    claw by free glomerulus (E83's wnorm; 0 where the mean is 0), the drive (E184's glomerulus_drive) and the log of
    the claws (E184's lock)."""
    from experiments import E83_cross_wiring_fit as E83
    free = free_glomeruli()
    P = E83.wiring_parts('real')
    wn, W = P['wnorm'], P['W']
    out = {}
    for site, (key, unit) in COUNTED_WEIGHT.items():
        m = counted_means_boutons(wn[key], free) if unit == 'bouton' else counted_means_claws(wn[key], W, free)
        out[site] = {g: (float(np.log(v)) if v > 0 else 0.0) for g, v in m.items()}
    drive = _e184().glomerulus_drive()
    claws = e184_lock()['claws']
    return dict(counted_log=out, drive={g: float(drive.get(g, np.nan)) for g in free},
                claws={g: float(np.log(float(claws[g]))) for g in free})


def apply_secant(A: np.ndarray, dx: np.ndarray, dr: np.ndarray) -> np.ndarray:
    """The rank-one secant (Broyden) update: the map that returns the simulated change `dr` for the step `dx`."""
    dx = np.asarray(dx, dtype=float)
    den = float(dx @ dx)
    if den <= 0:
        return A
    return A + np.outer(np.asarray(dr, dtype=float) - A @ dx, dx) / den


def _site_maps_all(site: str) -> Tuple[np.ndarray, np.ndarray]:
    """A site's map over every view (entries x 36, weighted as the family's S mean) and the family's residuals: each
    map read's entries over every view on its wiring against half a, per unit log-gain (the central difference where
    E184 read x1/2), the mean over the two wirings."""
    E184 = _e184()
    E0 = base_frame_views()
    v0 = E184.s_mean(E0, list(S_WIRINGS))
    w0 = E184.entry_weights(E0, v0)
    r0 = E184.residuals(E0, v0, weights=w0)
    free = free_glomeruli()
    if site == E184_SITE:
        rl = E184.read_list()
        rl = rl[(rl['site'] == site) & (rl['base'] == BASE) & rl['stage'].isin(('map', 'map_half'))]
        dirs = E184.read_dirs()
        rows = [(str(r.tag), str(r.glomerulus), E184.MAP_DOSE if r.stage == 'map' else E184.NEG_DOSE, str(r.wiring))
                for r in rl.itertuples()]
    else:
        rl = read_list()
        rl = rl[(rl['step'] == 'map') & (rl['site'] == site) & (rl['context'] == BASE)]
        dirs = read_dirs()
        rows = [(str(r.tag), str(r.glomerulus), MAP_DOSE, str(r.wiring)) for r in rl.itertuples()]
    got = {}
    for tag, g, dose, w in rows:
        v = entry_values_all(tag, w, dirs)
        if v is None:
            raise RuntimeError(f'{site}: the map read {tag} is not saved')
        got[(g, dose, w)] = v
    A = np.zeros((len(v0), len(free)))
    step = np.log(E184.MAP_DOSE) - np.log(E184.NEG_DOSE)
    for j, g in enumerate(free):
        cols = []
        for w in MAP_WIRINGS:
            up, dn = got.get((g, MAP_DOSE, w)), got.get((g, E184.NEG_DOSE, w))
            if up is None:
                continue
            cols.append((up - dn) / step if dn is not None else (up - E0.frame[w].to_numpy(dtype=float)) / np.log(MAP_DOSE))
        if cols:
            C = np.array(cols)
            fin = np.isfinite(C)
            col = np.where(fin.any(axis=0), np.where(fin, C, 0.0).sum(axis=0) / np.maximum(fin.sum(axis=0), 1), 0.0)
            A[:, j] = w0 * col
    return A, r0


def cell_map(cell: str, context: str = BASE, with_all: bool = True, lock: Optional[Mapping] = None) -> CellMap:
    """A cell's map at the family: a site's (`site_map`), the joint cell's five side by side, the counted cell's the
    joint map times its 15 profiles (from the lock's piece-2 amendment); with `with_all` the maps over every view too.
    Only the family's context (F) is mapped here; another context's cells come by amendment."""
    if context != BASE:
        raise NotImplementedError(f'a cell in context {context} is listed by an amendment (PIECE2_OPEN_POINTS '
                                  f"'context_fits')")
    free = free_glomeruli()
    sites = [cell] if cell in SITES else list(SITES)
    maps = {s: site_map(s)[0] for s in sites}
    m0 = maps[sites[0]]
    A = np.hstack([maps[s].A for s in sites])
    names = [f'{s}:{g}' for s in sites for g in free]
    excluded = {f'{s}:{g}': why for s in sites for g, why in maps[s].excluded.items()}
    T = np.hstack([site_block(s, free) for s in sites])
    A_all = r0_all = stage_all = None
    if with_all:
        alls = {s: _site_maps_all(s) for s in sites}
        A_all = np.hstack([alls[s][0] for s in sites])
        r0_all = alls[sites[0]][1]
        stage_all = np.asarray(base_frame_views().frame.index.get_level_values('stage'))
    if cell == 'counted':
        lk = lock if lock is not None else require_lock(check_git=False)
        am = (lk.get(f'{AMENDMENT_PREFIX}{PIECE2_ID}') or {}).get('counted_cell')
        if not am:
            raise RuntimeError("the counted cell's profiles are not in the lock (piece 2's amendment)")
        P, names = counted_cell_profiles(free, am['counted_log'], am['drive'], am['claws'])
        A = A @ P
        A_all = A_all @ P if A_all is not None else None
        T = P
        excluded = {}
    return CellMap(cell=cell, context=context, names=names, to_gains=T, A=A, r0=m0.r0, r0_perm=dict(m0.r0_perm),
                   odors=list(m0.odors), stage=m0.stage, stages=m0.stages, A_all=A_all, r0_all=r0_all,
                   stage_all=stage_all, excluded=excluded)


def gains_by_site(gains: np.ndarray, free: Optional[Sequence[str]] = None) -> Dict[str, Dict[str, float]]:
    """A point's 180 gains as {site: {glomerulus: log-gain}} (the nonzero ones; a site with none left out)."""
    out: Dict[str, Dict[str, float]] = {}
    for (s, g), v in zip(gain_index(free), np.asarray(gains, dtype=float)):
        if v != 0.0:
            out.setdefault(s, {})[g] = float(v)
    return out


# ---------------------------------------------------------------------------
# amendment a1: the contexts' bases and maps (cells by context)

def map_key(cell: str, context: str = BASE) -> str:
    return f'{context}:{cell}'


def context_base_run(ctx: str, wiring: str):
    """A context's base run on megamat (every score 0): the family's saved run under one APL; in L0 and G E187's saved
    base read, else this experiment's base read ('<ctx>-base'); in L1 E162's saved U1 read, else this experiment's (a2,
    on P1, P2 and M1); in a compartment context its base read (a2); None while missing."""
    if ctx == BASE:
        return _megamat_runs(BASE, [wiring])[wiring]
    if ctx in LOCAL:
        r = _e187().saved_base_run(ctx, wiring)
        return r if r is not None else load_run(read_tag(ctx, 'base', PANEL, wiring))
    if ctx in COUPLED:
        E162 = _e162()
        r = E162.load_variant_run(SimpleNamespace(arm=E162.arm_name(COUPLED[ctx]), panel=PANEL, wiring=wiring,
                                                  half=None))
        return r if r is not None else load_run(read_tag(ctx, 'base', PANEL, wiring))
    if ctx in Z_CONTEXTS:
        return load_run(read_tag(ctx, 'base', PANEL, wiring))
    if ctx in ('K0', 'A1'):
        try:
            return _e171().start_of(CONTEXT_BASE[ctx], wiring, PANEL)[1]
        except FileNotFoundError:
            return None
    raise ValueError(f'{ctx=}')


def context_base_values(ctx: str, wiring: str, views: str = 'strength') -> Optional[np.ndarray]:
    """A context's base entries on a wiring against half a (strength, aligned to E184's base frame; or every view,
    aligned to `base_frame_views`), cached as entries/ctxbase-<ctx>_<wiring>_fit[_views4].parquet; None while the base
    run is missing. Under one APL, the family's frames' own columns."""
    E184 = _e184()
    E0 = E184.base_frame('fit') if views == 'strength' else base_frame_views()
    if ctx == BASE and wiring in E0.frame.columns:
        return E0.frame[wiring].to_numpy(dtype=float)
    p = entries_dir() / f"ctxbase-{ctx}_{wiring}_fit{'' if views == 'strength' else '_views4'}.parquet"
    if p.exists():
        return pd.read_parquet(p)['value'].reindex(E0.frame.index).to_numpy(dtype=float)
    run = context_base_run(ctx, wiring)
    if run is None:
        return None
    E = (E184.read_entries({wiring: run}, 'fit', stages=E0.stages) if views == 'strength'
         else read_entries_all({wiring: run}, 'fit', stages=E0.stages))
    s_ = E.frame[wiring].reindex(E0.frame.index)
    _put_parquet(pd.DataFrame({'value': s_}), p)
    return s_.to_numpy(dtype=float)


def one_map_tag(site: str, glomerulus: str, wiring: str) -> Tuple[str, List[Path]]:
    """One APL's map read of a glomerulus at x2 on a wiring, and its folders (E184's at APL->bouton)."""
    if site == E184_SITE:
        return f'F-E184m-{site}-{glomerulus}-x2_{PANEL}_{wiring}', _e184().read_dirs()
    return read_tag(BASE, map_label(site, glomerulus), PANEL, wiring), read_dirs()


def context_differences(site: str, ctx: str, with_all: bool = True,
                        free: Optional[Sequence[str]] = None) -> dict:
    """A context's differences from one APL at a site (a1's local map): per free glomerulus, its read in the context
    minus one APL's read on the same wiring, each from its own base, per unit log-gain, averaged over the wirings read
    in the context (the hemibrain wiring; M1 too for a probed glomerulus); a read that fails its hold keeps one APL's
    column (no difference). Returns per glomerulus the strength difference (entries) and, with `with_all`, the one over
    every view, with the wirings used and why a column was kept."""
    E184 = _e184()
    free = free_glomeruli() if free is None else list(free)
    done = set(reads_table()['tag'].astype(str))
    E0 = E184.base_frame('fit')
    out = dict(d={}, d_all={}, used={}, kept={})
    for g in free:
        ds, dsa, used = [], [], []
        for w in MAP_WIRINGS:
            t = read_tag(ctx, map_label(site, g), PANEL, w)
            if t not in done:
                continue
            rc = entry_values(t, w, 'fit')
            if rc is None:
                raise RuntimeError(f'{t} is done in the reads but does not load (NFS: try again later)')
            if not rc[2]:
                out['kept'][g] = f'a failed hold on {w}'
                ds = []
                break
            ot, od = one_map_tag(site, g, w)
            ro = entry_values(ot, w, 'fit', od)
            vb = context_base_values(ctx, w)
            if ro is None or vb is None:
                raise RuntimeError(f"{site} {g} {w}: one APL's map read or {ctx}'s base is not on hand")
            ds.append(((rc[0] - vb) - (ro[0] - E0.frame[w].to_numpy(dtype=float))) / np.log(MAP_DOSE))
            if with_all:
                va = entry_values_all(t, w)
                oa = entry_values_all(ot, w, od)
                ba = context_base_values(ctx, w, 'all')
                fa = base_frame_views().frame[w].to_numpy(dtype=float)
                dsa.append(((va - ba) - (oa - fa)) / np.log(MAP_DOSE))
            used.append(w)
        if ds:
            out['d'][g] = np.nanmean(np.array(ds), axis=0)
            if with_all:
                out['d_all'][g] = np.nanmean(np.array(dsa), axis=0)
            out['used'][g] = used
        elif g not in out['kept']:
            out['kept'][g] = 'not read in the context'
    return out


def context_map(site: str, ctx: str, with_all: bool = True) -> Tuple[np.ndarray, Optional[np.ndarray], dict]:
    """A site's map in a local context (a1): one APL's column plus the context's difference (`context_differences`),
    weighted as the family's S mean; (strength map, map over every view, record)."""
    E184 = _e184()
    M1, _ = site_map(site)
    free = list(M1.glomeruli)
    E0 = E184.base_frame('fit')
    w0 = E184.entry_weights(E0, E184.s_mean(E0, list(S_WIRINGS)))
    A = M1.A.copy()
    A_all = None
    diff = context_differences(site, ctx, with_all, free)
    if with_all:
        A_all, _ = _site_maps_all(site)
        A_all = A_all.copy()
        Ea = base_frame_views()
        wa = E184.entry_weights(Ea, E184.s_mean(Ea, list(S_WIRINGS)))
    for j, g in enumerate(free):
        if g in diff['d']:
            A[:, j] = A[:, j] + w0 * np.nan_to_num(diff['d'][g])
            if with_all:
                A_all[:, j] = A_all[:, j] + wa * np.nan_to_num(diff['d_all'][g])
    rec = dict(site=site, context=ctx, used=diff['used'], kept=diff['kept'])
    return A, A_all, rec


def context_r0(ctx: str) -> Optional[dict]:
    """A context's base on S against half a: its mean views' residuals (weighted as the family's; the 20 permutations'
    beside) and over every view; None while a base run on S is missing."""
    E184 = _e184()
    E0 = E184.base_frame('fit')
    Ea = base_frame_views()
    vs, va = [], []
    for w in S_WIRINGS:
        v = context_base_values(ctx, w)
        a = context_base_values(ctx, w, 'all')
        if v is None or a is None:
            return None
        vs.append(v)
        va.append(a)
    fr = pd.DataFrame(np.array(vs).T, index=E0.frame.index, columns=list(S_WIRINGS))
    v = E184.s_mean(E184.Entries(frame=fr, stages=E0.stages), list(S_WIRINGS))
    v0 = E184.s_mean(E0, list(S_WIRINGS))
    w0 = E184.entry_weights(E0, v0)
    r0 = E184.residuals(E0, v, weights=w0)
    perm = {k: E184.residuals(E0, v, mean=m, weights=E184.entry_weights(E0, v0, m)) for k, m in E0.perm_means.items()}
    fa = pd.DataFrame(np.array(va).T, index=Ea.frame.index, columns=list(S_WIRINGS))
    v_all = E184.s_mean(E184.Entries(frame=fa, stages=Ea.stages), list(S_WIRINGS))
    return dict(v=v, r0=r0, r0_perm=perm, v_all=v_all, r0_all=_all_residuals(v_all), loss0=float(np.linalg.norm(r0)),
                wall=wall_errors(v_all))


def local_cell_map(cell: str, ctx: str, with_all: bool = True, lock: Optional[Mapping] = None) -> CellMap:
    """A local cell's map (a1): the five sites' context maps side by side at the context's base (its residuals on S);
    the counted cell's times its 15 profiles."""
    base = context_r0(ctx)
    if base is None:
        raise RuntimeError(f"{ctx}'s base on S is not all read")
    free = free_glomeruli()
    blocks, alls, excluded = [], [], {}
    for s in SITES:
        A, A_all, rec = context_map(s, ctx, with_all)
        blocks.append(A)
        alls.append(A_all)
        excluded.update({f'{s}:{g}': f'one APL\'s column ({why})' for g, why in rec['kept'].items()})
    one = site_map(SITES[0])[0]
    A = np.hstack(blocks)
    A_all = np.hstack(alls) if with_all else None
    names = [f'{s}:{g}' for s in SITES for g in free]
    T = np.hstack([site_block(s, free) for s in SITES])
    if cell == 'counted':
        lk = lock if lock is not None else require_lock(check_git=False)
        am = (lk.get(f'{AMENDMENT_PREFIX}{PIECE2_ID}') or {}).get('counted_cell')
        P, names = counted_cell_profiles(free, am['counted_log'], am['drive'], am['claws'])
        A, A_all, T = A @ P, (A_all @ P if A_all is not None else None), P
    elif cell != 'joint':
        raise NotImplementedError(f'no {cell} cell in {ctx} (a1 fits the joint cell, and the counted cell in L0)')
    return CellMap(cell=cell, context=ctx, names=names, to_gains=T, A=A, r0=base['r0'], r0_perm=base['r0_perm'],
                   odors=list(one.odors), stage=one.stage, stages=one.stages, A_all=A_all, r0_all=base['r0_all'],
                   stage_all=np.asarray(base_frame_views().frame.index.get_level_values('stage')) if with_all else None,
                   excluded=excluded)


def local_ready(ctx: str) -> dict:
    """Whether a context's cells can start (a1): one APL's five maps complete, every listed local column and probe of
    the context read (and loading), and its base on S on hand."""
    ready = cells_ready()
    rl = read_list()
    rl = rl[(rl['context'] == ctx) & rl['step'].isin(('lmap', 'probe'))]
    done = set(reads_table()['tag'].astype(str))
    left = [t for t in rl['tag'] if t not in done]
    bases = [w for w in S_WIRINGS if context_base_run(ctx, w) is None]
    return dict(ok=bool(ready['joint'] and not left and not bases and len(rl)), maps_one=ready['joint'],
                columns_left=len(left), bases_missing=bases)


# ---------------------------------------------------------------------------
# the solves (pure: the tests plant maps)

def clip_box(CM: CellMap, x: np.ndarray) -> np.ndarray:
    """A point inside the box: every gain within +-ln 4 (coordinates clipped for a gain cell; the scalars scaled toward
    0 for the counted cell)."""
    x = np.asarray(x, dtype=float)
    if CM.cell != 'counted':
        return np.clip(x, -S_MAX, S_MAX)
    g = CM.to_gains @ x
    mx = float(np.max(np.abs(g))) if g.size else 0.0
    return x * (S_MAX / mx) if mx > S_MAX else x


def _rows(CM: CellMap, drop_odors: Sequence[str] = ()) -> np.ndarray:
    drop = set(drop_odors)
    return np.array([not (set(o) & drop) for o in CM.odors], dtype=bool)


def target_r0(CM: CellMap, target: str) -> np.ndarray:
    """The family's residuals for a fit's flies: the true flies (1 x entries) or a set of E136's permutations."""
    if target == 'true':
        return np.atleast_2d(CM.r0)
    idx = _e184().PERM_SETS[PERM_TARGETS.index(target)]
    return np.array([CM.r0_perm[i] for i in idx])


def loss_of(R: np.ndarray, rows: Optional[np.ndarray] = None) -> float:
    """The loss of residuals (targets x entries): the root of the mean over targets of the sum of squares (E136's
    control form; the plain loss for one target)."""
    return _e184().base_loss(np.atleast_2d(R), rows)


def free_step_scale(CM: CellMap, step: np.ndarray, ratio: float = FREE_RATIO,
                    scale_of=None) -> Tuple[np.ndarray, dict]:
    """The free step scaled site by site to the screen's dose: each site's part of the step's gains multiplied so that
    its factor has a 90th over 10th percentile of `ratio` over the site's units on the hemibrain wiring (E183's
    `dose_scale`; `scale_of(site, scores, ratio)` in the tests); a site whose part cannot be dosed is left at 0. A
    compartment cell's (a2) by its factor over the site's rows with shares (`E190_a2_compartments.zone_step_scale`)."""
    if CM.space == 'compartment':
        return _a2().zone_step_scale(CM, step, ratio, scale_of)
    gains = CM.to_gains @ np.asarray(step, dtype=float)
    out = np.zeros_like(gains)
    rec = {}
    if scale_of is None:
        E183 = _e183()
        bw, W = E183.base_weights(BASE, 'real')

        def scale_of(site, scores, r):
            return E183.dose_scale(site, scores, W, bw[E183.SITES[site][0]], r)[0]
    idx = gain_index()
    for site in SITES:
        sel = np.array([s == site for s, _ in idx])
        part = gains[sel]
        if not np.any(part != 0):
            continue
        try:
            a = float(scale_of(site, {g: float(v) for g, v in zip([g_ for s_, g_ in idx if s_ == site], part)}, ratio))
        except ValueError as e:     # E183's DoseError: the part is flat over the units
            rec[site] = dict(multiplier=0.0, why=str(e))
            continue
        out[sel] = a * part
        rec[site] = dict(multiplier=a)
    x, *_ = np.linalg.lstsq(CM.to_gains, out, rcond=None)
    return x, rec


def solve_candidates(CM: CellMap, x_cur: np.ndarray, R_cur: np.ndarray, A: np.ndarray, kind: str,
                     drop_odors: Sequence[str] = (), scale_of=None) -> Dict[str, dict]:
    """A step's candidates at the current point (pure on the map): the residuals linearized at the current point
    (`R_cur` the simulated ones, `A` the map corrected by the secant updates), solved for the point itself. 'ridge'
    (E184's ridge, its strength chosen by leaving one odor out, shrinking toward the family) and 'free' (the bounded
    least squares, its step scaled to dose 1 site by site, `free_step_scale`) for a gain cell; the counted cell's one
    candidate 'lsq' (E184's bounded profile least squares); a fit to odor-permuted flies the free one alone. Returns
    per candidate its step (the solved point less the current one), the solved point and a record."""
    E184 = _e184()
    rows = _rows(CM, drop_odors)
    odors = [o for o in E184.panel_odors_of(CM.odors) if o not in set(drop_odors)]
    R0p = np.atleast_2d(R_cur) - (A @ x_cur)[None, :]
    rbar = R0p.mean(axis=0)
    out = {}
    if CM.cell == 'counted':
        c = E184._bounded_profile_lsq(A[rows], rbar[rows], CM.to_gains)
        out['lsq'] = dict(x=c, step=c - x_cur)
        return out
    if kind != 'perm':
        lam, tab = E184.choose_lambda(A, R0p, CM.odors, rows=rows, odors=odors)
        x = E184.ridge(A[rows], rbar[rows], lam)
        out['ridge'] = dict(x=x, step=x - x_cur, lam=lam, lam_rel=float(tab.loc[tab['lam'] == lam, 'rel'].iloc[0]))
    if CM.space == 'compartment':
        xf = _a2().min_norm_free(A[rows], rbar[rows], CM)
    else:
        xf = E184.ridge(A[rows], rbar[rows], 0.0)
    st, rec = free_step_scale(CM, xf - x_cur, scale_of=scale_of)
    out['free'] = dict(x=xf, step=st, scale=rec)
    return out


def candidate_points(CM: CellMap, x_cur: np.ndarray, cands: Mapping[str, Mapping],
                     sizes: Sequence[float] = STEP_SIZES) -> Dict[str, Dict[float, np.ndarray]]:
    """Each candidate's points at the sizes: the current point plus the size times its step, inside the box."""
    return {c: {float(m): clip_box(CM, x_cur + float(m) * np.asarray(d['step'], dtype=float)) for m in sizes}
            for c, d in cands.items()}


def guarded_solution(CM: CellMap, A: np.ndarray, A_all: np.ndarray, R_cur: np.ndarray, Rall_cur: np.ndarray,
                     x_cur: np.ndarray, ceiling: Mapping[str, float]) -> dict:
    """The guarded step (E184's constrained solve with the wall): from the family, the strength loss of the map
    linearized at the fit's end point, with every megamat stage's predicted error over every view at or under its
    ceiling and every gain within +-ln 4 (SLSQP). Returns the point (x), whether the wall is met at it, and the
    predicted errors."""
    from scipy.optimize import minimize
    r0 = np.atleast_2d(R_cur).mean(axis=0) - A @ x_cur
    ra = np.asarray(Rall_cur, dtype=float) - A_all @ x_cur
    st = np.asarray(CM.stage_all)
    stages = list(ceiling)
    n = len(stages)

    def err(x, s):
        r = (ra + A_all @ x)[st == s]
        return float(np.sqrt(n * np.sum(r ** 2)))
    cons = [dict(type='ineq', fun=(lambda x, s=s: float(ceiling[s]) - err(x, s))) for s in stages]
    if CM.cell == 'counted':
        cons += [dict(type='ineq', fun=lambda x: S_MAX - CM.to_gains @ x),
                 dict(type='ineq', fun=lambda x: S_MAX + CM.to_gains @ x)]
        bounds = None
    else:
        bounds = [(-S_MAX, S_MAX)] * CM.k
    H2, h = A.T @ A, A.T @ r0
    res = minimize(lambda x: float(x @ H2 @ x + 2 * h @ x), np.zeros(CM.k), jac=lambda x: 2 * (H2 @ x + h),
                   bounds=bounds, constraints=cons, method='SLSQP', options=dict(maxiter=500, ftol=1e-12))
    x = clip_box(CM, res.x)
    pred = {s: err(x, s) for s in stages}
    return dict(x=x, met=bool(all(pred[s] <= ceiling[s] + 1e-9 for s in stages)), predicted=pred,
                loss_pred=float(np.linalg.norm(r0 + A @ x)), loss0_pred=float(np.linalg.norm(r0)), how=str(res.message))


def label_draws(gains: np.ndarray, n_free: int, first_seed: int = LABEL_FIRST_SEED, n: int = N_LABEL_DRAWS,
                band: float = DRAW_BAND, max_seeds: int = 10_000) -> List[dict]:
    """The label draws of a point's 180 gains (pure): one permutation of the free glomeruli (E188's permutation_of)
    applied at every site, kept when the Pearson correlation of the stacked gains with the point's lies within
    +-`band`; seeds from `first_seed` in order until `n` are kept."""
    E188 = _e188()
    g = np.asarray(gains, dtype=float).reshape(len(SITES), n_free)
    x = g.ravel()
    out, seed = [], int(first_seed)
    while len(out) < n:
        if seed - first_seed >= max_seeds:
            raise RuntimeError(f'{max_seeds} seeds kept only {len(out)} draws')
        p = E188.permutation_of(n_free, seed)
        y = g[:, p].ravel()
        r = float(np.corrcoef(x, y)[0, 1]) if x.std() > 0 and y.std() > 0 else float('nan')
        if E188.kept_draw(r, band):
            out.append(dict(seed=seed, r=r, perm=p.tolist(), gains=y))
        seed += 1
    return out


# ---------------------------------------------------------------------------
# the fits' records and a point's reads

def fits_path() -> Path:
    return out_dir() / FITS_FILE


def load_fits() -> dict:
    fresh(out_dir())
    return _read_json(fits_path()) or dict(fits={}, order=[])


def fit_id(cell: str, kind: str = 'true', target: str = 'true', context: str = BASE, fold: Optional[int] = None) -> str:
    """'<cell>' (a true fit under one APL), '<cell>-pA' / '-pB' (to odor-permuted flies), '<cell>-x<i>' (made again
    without fold i's odors); in another context the same with '<context>-' before (a1's 'L0-joint', 'G-joint-pA')."""
    pre = '' if context == BASE else f'{context}-'
    if kind == 'perm':
        return f'{pre}{cell}-{target}'
    if kind == 'refit':
        return f'{pre}{cell}-x{int(fold)}'
    return f'{pre}{cell}'


def point_label(fid: str, k: int, cand: str, m: float) -> str:
    return _name(f'E190f-{fid}-s{int(k)}-{cand}-x{mult_label(m)}')


def point_rows(label: str, gains: np.ndarray, step: str, wirings: Sequence[str], half: str, context: str = BASE,
               panel: str = PANEL, **kw) -> List[dict]:
    """A point's profile files (one a site with gains, '<label>-<site>') and its reads on `wirings`."""
    profs = {}
    for site, sc in gains_by_site(gains).items():
        name = f'{label}-{site}'
        _, sha = write_profile(name, site, sc)
        profs[site] = (name, sha)
    return [_row(step, context, label, w, profs, panel=panel, half=half, **kw) for w in wirings]


def row_gains(row: Mapping) -> np.ndarray:
    """A listed read's 180 gains, from its profile files (each sha256 checked; read with pandas' round-trip float parser,
    so that the same gains written again give the same file)."""
    g = np.zeros(len(gain_index()))
    idx = {k: i for i, k in enumerate(gain_index())}
    for site, (nm, sha) in json.loads(str(row.get('profiles') or '{}') or '{}').items():
        if site not in SITES:
            continue
        p = profiles_dir() / f'{nm}.csv'
        if _sha256_file(p) != sha:
            raise RuntimeError(f"{p.name} is not the read list's")
        df = pd.read_csv(p, float_precision='round_trip')
        for gl, v, st in zip(df['glomerulus'].astype(str), df['score'].to_numpy(dtype=float), df['site'].astype(str)):
            if st in (site, 'any', '') and (site, gl) in idx:
                g[idx[(site, gl)]] = float(v)
    return g


def point_values(label: str, context: str = BASE, wirings: Sequence[str] = S_WIRINGS, with_all: bool = True
                 ) -> Optional[dict]:
    """A point's simulated S mean views against half a (strength, and over every view with `with_all`), from its reads
    (None while one is not done; RuntimeError for a done read that does not load)."""
    E184 = _e184()
    done = set(reads_table()['tag'].astype(str))
    tags = {w: read_tag(context, label, PANEL, w) for w in wirings}
    if not all(t in done for t in tags.values()):
        return None
    vals, alls, held = [], [], []
    for w, t in tags.items():
        res = entry_values(t, w, 'fit', read_dirs())
        if res is None:
            raise RuntimeError(f'{t} is done in the reads but does not load (NFS: try again later)')
        vals.append(res[0])
        held.append(res[2])
        if with_all:
            alls.append(entry_values_all(t, w))
    E0 = E184.base_frame('fit')
    fr = pd.DataFrame(np.array(vals).T, index=E0.frame.index)
    v = E184.s_mean(E184.Entries(frame=fr, stages=E0.stages), list(fr.columns))
    out = dict(v=v, held=all(held))
    if with_all:
        Ea = base_frame_views()
        fa = pd.DataFrame(np.array(alls).T, index=Ea.frame.index)
        out['v_all'] = E184.s_mean(E184.Entries(frame=fa, stages=Ea.stages), list(fa.columns))
    return out


def point_residuals(CM: CellMap, v: np.ndarray, target: str) -> np.ndarray:
    """A point's residuals against a fit's flies (targets x entries), weighted as the family's (E184's map's)."""
    E184 = _e184()
    E0 = E184.base_frame('fit')
    v0 = E184.s_mean(E0, list(S_WIRINGS))
    if target == 'true':
        return np.atleast_2d(E184.residuals(E0, v, weights=E184.entry_weights(E0, v0)))
    idx = E184.PERM_SETS[PERM_TARGETS.index(target)]
    return np.array([E184.residuals(E0, v, mean=E0.perm_means[i], weights=E184.entry_weights(E0, v0, E0.perm_means[i]))
                     for i in idx])


# ---------------------------------------------------------------------------
# a fit's state machine (no simulation)

def new_fit(fid: str, cell: str, kind: str, target: str, CM: CellMap, drop_odors: Sequence[str] = (),
            context: str = BASE) -> dict:
    """A fit's record at the family: no step yet."""
    R0 = target_r0(CM, target)
    rows = _rows(CM, drop_odors)
    return dict(fit=fid, cell=cell, kind=kind, target=target, context=context, drop_odors=list(drop_odors),
                status='new', k=0, x=[0.0] * CM.k, names=list(CM.names), loss0=loss_of(R0, rows),
                loss=loss_of(R0, rows), steps=[], secant=[], created=_now())


A2_FIT_STEP: Dict[str, str] = {'fit': 'zfit', 'perm': 'zperm', 'guarded': 'zguarded', 'fold': 'zfoldc'}


def fit_step(fit: Mapping, step: str) -> str:
    """The read list's step of a fit's reads: the entry's (FIT_STEP, 'guarded', 'fold'), or a2's for an a2 fit."""
    return A2_FIT_STEP[step] if fit.get('a2') else step


def cell_point_rows(CM: CellMap, label: str, x: np.ndarray, step: str, wirings: Sequence[str], half: str,
                    context: str = BASE, **kw) -> List[dict]:
    """A point of a cell at its coordinates `x`: `point_rows` of its 180 gains, or (a compartment cell, a2) the files of
    its gains by compartment (`E190_a2_compartments.zpoint_rows`)."""
    if CM.space == 'compartment':
        return _a2().zpoint_rows(label, x, CM, step, wirings, half, context, **kw)
    return point_rows(label, CM.to_gains @ x, step, wirings, half, context, **kw)


def list_step(fit: dict, CM: CellMap, A: np.ndarray, R_cur: np.ndarray, scale_of=None,
              extra: Optional[Mapping[str, Mapping]] = None) -> List[dict]:
    """Solves the fit's next step at its current point and returns its reads (3 sizes of each candidate on S, in the
    fit's context); `extra` candidates beside (a1's 'one' at a local joint cell's first step); the step's record goes
    into `fit`."""
    k = int(fit['k']) + 1
    x_cur = np.asarray(fit['x'], dtype=float)
    cands = solve_candidates(CM, x_cur, R_cur, A, fit['kind'], fit.get('drop_odors') or (), scale_of)
    cands.update(dict(extra or {}))
    pts = candidate_points(CM, x_cur, cands)
    step = dict(k=k, x_from=list(map(float, x_cur)), listed=_now(), candidates={}, labels={})
    rows = []
    for c, by in pts.items():
        step['candidates'][c] = {kk: (list(map(float, v)) if isinstance(v, np.ndarray) else _js(v))
                                 for kk, v in cands[c].items()}
        step['labels'][c] = {}
        for m, x in by.items():
            lab = point_label(fit['fit'], k, c, m)
            step['labels'][c][mult_label(m)] = dict(label=lab, size=m, x=list(map(float, x)))
            rows += cell_point_rows(CM, lab, x, fit_step(fit, FIT_STEP[fit['kind']]), S_WIRINGS, 'fit', fit['context'],
                                    cell=fit['cell'], fit=fit['fit'], stepno=k, candidate=c, size=m)
    fit['steps'].append(step)
    fit['k'] = k
    fit['status'] = 'stepping'
    return rows


def step_labels(step: Mapping) -> List[dict]:
    return [v for c in step['labels'].values() for v in c.values()]


def decide_step(fit: dict, CM: CellMap, A: np.ndarray, A_all: Optional[np.ndarray], values: Mapping[str, Mapping],
                wall: Optional[Mapping] = None, residuals_of=None, wall_errors_of=None, all_residuals_of=None
                ) -> Tuple[np.ndarray, Optional[np.ndarray], str]:
    """Decides the fit's current step from its points' simulated values (pure on them: `values` per label with 'v',
    'v_all' and 'held'): each point's loss (and wall); a point whose hold ended at a bound is never accepted (it gives no
    class); the lowest of the others accepted if below the current loss, the map corrected by the
    secant update (and the map over every view); the fit goes on or ends (PIECE2_OPEN_POINTS 'second_step').
    Returns (map, map over every view, what was decided)."""
    residuals_of = point_residuals if residuals_of is None else residuals_of
    wall_errors_of = wall_errors if wall_errors_of is None else wall_errors_of
    all_residuals_of = _all_residuals if all_residuals_of is None else all_residuals_of
    step = fit['steps'][-1]
    rows = _rows(CM, fit.get('drop_odors') or ())
    x_cur = np.asarray(fit['x'], dtype=float)
    R_cur = np.asarray(fit['R'], dtype=float) if 'R' in fit else target_r0(CM, fit['target'])
    losses, inside = {}, {}
    for p in step_labels(step):
        val = values[p['label']]
        R = residuals_of(CM, val['v'], fit['target'])
        losses[p['label']] = loss_of(R, rows)
        if wall is not None and val.get('v_all') is not None:
            inside[p['label']] = bool(inside_wall(wall_errors_of(val['v_all']), wall))
    held = {lab: bool(values[lab].get('held', True)) for lab in losses}
    step.update(losses=losses, inside=inside, held=held, decided=_now())
    ok = [t for t in losses if held[t]]
    best = min(ok, key=lambda t: (losses[t], t)) if ok else None
    cur = float(fit['loss'])
    if best is not None and losses[best] < cur:
        p = next(q for q in step_labels(step) if q['label'] == best)
        x_new = np.asarray(p['x'], dtype=float)
        R_new = residuals_of(CM, values[best]['v'], fit['target'])
        dx = x_new - x_cur
        A = apply_secant(A, dx, (R_new - np.atleast_2d(R_cur)).mean(axis=0))
        if A_all is not None and values[best].get('v_all') is not None and fit.get('R_all') is not None:
            Ra_new = all_residuals_of(values[best]['v_all'])
            A_all = apply_secant(A_all, dx, Ra_new - np.asarray(fit['R_all'], dtype=float))
            fit['R_all'] = list(map(float, Ra_new))
        fit['secant'].append(dict(k=step['k'], dx=list(map(float, dx)), label=best))
        step.update(accepted=best, fall=cur - losses[best])
        fit.update(x=list(map(float, x_new)), loss=losses[best], R=np.atleast_2d(R_new).tolist())
        k = int(step['k'])
        limit = PERM_MAX_STEPS if fit['kind'] == 'perm' else MAX_STEPS
        if k >= limit:
            fit.update(status='ended', ended=f'{k} steps')
            why = 'accepted; ended at the last step'
        elif k >= 2 and step['fall'] < MIN_STEP_FALL:
            fit.update(status='ended', ended=f'step {k} lowered the loss by under {MIN_STEP_FALL}')
            why = 'accepted; ended (fall under 0.005)'
        else:
            fit['status'] = 'ready'
            why = 'accepted; next step'
    else:
        step.update(accepted=None, fall=0.0)
        fit.update(status='ended', ended='no simulated point lowered the loss')
        why = 'ended: no point lowered the loss'
    return A, A_all, why


def _all_residuals(v_all: np.ndarray) -> np.ndarray:
    E184 = _e184()
    E0 = base_frame_views()
    v0 = E184.s_mean(E0, list(S_WIRINGS))
    return E184.residuals(E0, v_all, weights=E184.entry_weights(E0, v0))


def fit_maps(fit: Mapping, CM: CellMap, values_of) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    """A fit's maps after its secant updates, replayed from its accepted points (`values_of(label)` their values)."""
    A, A_all = CM.A.copy(), (CM.A_all.copy() if CM.A_all is not None else None)
    R = target_r0(CM, fit['target'])
    Ra = CM.r0_all
    for s in fit.get('secant') or []:
        val = values_of(s['label'])
        Rn = point_residuals(CM, val['v'], fit['target'])
        A = apply_secant(A, np.asarray(s['dx']), (Rn - np.atleast_2d(R)).mean(axis=0))
        if A_all is not None and val.get('v_all') is not None:
            Ran = _all_residuals(val['v_all'])
            A_all = apply_secant(A_all, np.asarray(s['dx']), Ran - Ra)
            Ra = Ran
        R = Rn
    return A, A_all


def fit_points(fit: Mapping) -> dict:
    """A fit's points (pure on its record): of record (its lowest simulated loss), the ridge's (the ridge candidate's
    lowest at step 1), the guarded (the lowest loss among points inside the wall, the guarded step's included)."""
    allp = {}
    for st in fit.get('steps') or []:
        for p in step_labels(st):
            if p['label'] in (st.get('losses') or {}) and (st.get('held') or {}).get(p['label'], True):
                allp[p['label']] = dict(label=p['label'], loss=st['losses'][p['label']], k=st['k'],
                                        inside=(st.get('inside') or {}).get(p['label']))
    g = fit.get('guarded') or {}
    for lab, loss in (g.get('losses') or {}).items():
        if (g.get('held') or {}).get(lab, True):
            allp[lab] = dict(label=lab, loss=loss, k='guarded', inside=(g.get('inside') or {}).get(lab))
    steps_only = {k: v for k, v in allp.items() if v['k'] != 'guarded'}
    out = {}
    if steps_only:
        rec = min(steps_only.values(), key=lambda p: (p['loss'], p['label']))
        if rec['loss'] < fit['loss0']:
            out['record'] = rec
    s1 = (fit.get('steps') or [{}])[0]
    rid = [allp[v['label']] for v in ((s1.get('labels') or {}).get('ridge') or {}).values() if v['label'] in allp]
    if rid:
        r = min(rid, key=lambda p: (p['loss'], p['label']))
        if r['loss'] < fit['loss0']:
            out['ridge'] = r
    ins = [p for p in allp.values() if p.get('inside')]
    if ins:
        gp = min(ins, key=lambda p: (p['loss'], p['label']))
        if gp['loss'] < fit['loss0']:
            out['guarded'] = gp
    return out


def falls_where_fitted(fit: Mapping) -> Optional[bool]:
    """'Falls where fitted': the fit's lowest loss under the family's by more than the bar (pure)."""
    pts = fit_points(fit)
    if fit.get('status') != 'ended':
        return None
    if 'record' not in pts:
        return False
    return bool(float(fit['loss0']) - float(pts['record']['loss']) > BAR)


# ---------------------------------------------------------------------------
# the advance (no simulation)

def _values_of_factory(context: str = BASE, with_all: bool = True):
    cache: Dict[str, dict] = {}

    def values_of(label: str) -> dict:
        if label not in cache:
            v = point_values(label, context, with_all=with_all)
            if v is None:
                raise RuntimeError(f'{label}: its S reads are not all done')
            cache[label] = v
        return cache[label]
    return values_of


def piece2_lock(lock: Mapping) -> dict:
    """The lock's piece-2 amendment; RuntimeError until it is written."""
    am = lock.get(f'{AMENDMENT_PREFIX}{PIECE2_ID}')
    if not am:
        raise RuntimeError("piece 2's amendment is not in the lock (--part amend-p2, then commit it)")
    return am


def cells_ready() -> Dict[str, bool]:
    """Which cells' maps are complete (a site's own; the joint and counted cells all five)."""
    st = {s: bool(map_state(s)['complete']) for s in SITES}
    st['joint'] = st['counted'] = all(st[s] for s in SITES)
    return st


def one_candidate(CM_one: CellMap, scale_of=None) -> dict:
    """a1's third candidate at a local cell's first step: the free one solved from one APL's map alone at the family
    (its step scaled to dose 1 site by site), to be simulated in the context."""
    c = solve_candidates(CM_one, np.zeros(CM_one.k), target_r0(CM_one, 'true'), CM_one.A, 'perm', scale_of=scale_of)
    return dict(c['free'], source="one APL's map at the family")


def advance_fit(fit: dict, CM: CellMap, wall: Mapping, log=print, CM_one: Optional[CellMap] = None) -> List[dict]:
    """One fit's advance: decides its current step once its reads are in, then lists its next step (or the guarded
    step, once it ends); at a local joint cell's first step, one APL's candidate beside (`CM_one`, a1). Returns the
    reads to list."""
    with_all = fit['kind'] != 'perm'
    values_of = _values_of_factory(fit['context'], with_all)
    rows: List[dict] = []
    if fit['status'] == 'stepping':
        st = fit['steps'][-1]
        vals = {}
        for p in step_labels(st):
            v = point_values(p['label'], fit['context'], with_all=with_all)
            if v is None:
                return []
            vals[p['label']] = v
        A, A_all = fit_maps(fit, CM, values_of)
        if with_all and 'R_all' not in fit and CM.r0_all is not None:
            fit['R_all'] = list(map(float, CM.r0_all))
        _, _, why = decide_step(fit, CM, A, A_all, vals, wall if fit['kind'] != 'perm' else None)
        log(f"E190 advance {fit['fit']} step {st['k']}: losses "
            f"{ {k: round(v, 4) for k, v in st['losses'].items()} }; {why}")
    if fit['status'] in ('new', 'ready'):
        A, _ = fit_maps(fit, CM, values_of)
        R = np.asarray(fit['R'], dtype=float) if 'R' in fit else target_r0(CM, fit['target'])
        extra = None
        if ((fit['context'] in LOCAL or fit['context'] in Z_CONTEXTS) and fit['cell'] == 'joint'
                and fit['kind'] == 'true' and int(fit['k']) == 0 and CM_one is not None):
            extra = {'one': one_candidate(CM_one)}
        rows += list_step(fit, CM, A, R, extra=extra)
        log(f"E190 advance {fit['fit']}: step {fit['k']} listed ({len(rows)} reads)")
    elif fit['status'] == 'ended' and fit['kind'] == 'true' and 'guarded' not in fit:
        rows += guarded_rows(fit, CM, wall, values_of, log)
    elif fit['status'] == 'ended' and fit['kind'] == 'true' and (fit.get('guarded') or {}).get('status') == 'listed':
        g = fit['guarded']
        vals = {}
        for lab in g['labels'].values():
            v = point_values(lab, fit['context'])
            if v is None:
                return []
            vals[lab] = v
        g['losses'] = {lab: loss_of(point_residuals(CM, v['v'], 'true'), _rows(CM, fit.get('drop_odors') or ()))
                       for lab, v in vals.items()}
        g['inside'] = {lab: bool(inside_wall(wall_errors(v['v_all']), wall)) for lab, v in vals.items()}
        g['held'] = {lab: bool(v.get('held', True)) for lab, v in vals.items()}
        g['status'] = 'decided'
        log(f"E190 advance {fit['fit']} guarded: losses {g['losses']}, inside {g['inside']}")
    return rows


def guarded_rows(fit: dict, CM: CellMap, wall: Mapping, values_of, log=print) -> List[dict]:
    """After a true fit ends: where it falls where fitted and no simulated point is inside the wall, the guarded
    step's 12 reads; otherwise none (the record says why)."""
    pts = fit_points(fit)
    if not falls_where_fitted(fit):
        fit['guarded'] = dict(status='none', why='does not fall where fitted')
        return []
    if 'guarded' in pts:
        fit['guarded'] = dict(status='none', why='a simulated point is inside the wall')
        return []
    A, A_all = fit_maps(fit, CM, values_of)
    if A_all is None:
        raise RuntimeError(f"{fit['fit']}: no map over every view for the guarded step")
    R = np.asarray(fit['R'], dtype=float)
    Ra = np.asarray(fit['R_all'], dtype=float)
    sol = guarded_solution(CM, A, A_all, R, Ra, np.asarray(fit['x'], dtype=float), wall['ceiling'])
    labels, rows = {}, []
    for m in STEP_SIZES:
        lab = _name(f"E190g-{fit['fit']}-x{mult_label(m)}")
        x = clip_box(CM, float(m) * sol['x'])
        labels[mult_label(m)] = lab
        rows += cell_point_rows(CM, lab, x, fit_step(fit, 'guarded'), S_WIRINGS, 'fit', fit['context'],
                                cell=fit['cell'], fit=fit['fit'], candidate='guarded', size=m)
    fit['guarded'] = dict(status='listed', labels=labels, x=list(map(float, sol['x'])), met_pred=sol['met'],
                          predicted=sol['predicted'], loss_pred=sol['loss_pred'], listed=_now())
    log(f"E190 advance {fit['fit']}: the guarded step listed (predicted inside {sol['met']})")
    return rows


def start_fits(fits: dict, ready: Mapping[str, bool], lock: Mapping, log=print) -> List[str]:
    """The true fits under one APL of the cells whose maps are in, each after step 0's prediction for it is written."""
    started = []
    for cell in CELLS:
        fid = fit_id(cell)
        if fid in fits['fits'] or not ready.get(cell):
            continue
        CM = cell_map(cell, lock=lock)
        p = out_dir() / f'step0_cell_{cell}.json'
        if not p.exists():
            rec = cell_prediction(cell, CM.linear_map())
            _write_json(p, dict(rec, lock_sha256=lock['sha256'], time=_now(), host=_host()))
        fits['fits'][fid] = new_fit(fid, cell, 'true', 'true', CM)
        fits['order'].append(fid)
        started.append(fid)
    if f'{AMENDMENT_PREFIX}{A1_ID}' in lock:
        for cell, ctx in LOCAL_CELLS:
            fid = fit_id(cell, context=ctx)
            if fid in fits['fits']:
                continue
            st = local_ready(ctx)
            if not st['ok']:
                log(f'E190 advance: {fid} waits ({st})')
                continue
            CM = local_cell_map(cell, ctx, lock=lock)
            pc = out_dir() / f'step0_context_{ctx}.json'
            if not pc.exists():
                base = context_r0(ctx)
                _write_json(pc, dict(context=ctx, loss0=base['loss0'], wall=base['wall'],
                                     wall_reference=wall_reference(lock, ctx), lock_sha256=lock['sha256'], time=_now(),
                                     host=_host(), words="the context's base loss and guard values of record (a1)"))
            p = out_dir() / f'step0_cell_{fid}.json'
            if not p.exists():
                rec = cell_prediction(fid, CM.linear_map())
                _write_json(p, dict(rec, lock_sha256=lock['sha256'], time=_now(), host=_host()))
            fits['fits'][fid] = new_fit(fid, cell, 'true', 'true', CM, context=ctx)
            fits['order'].append(fid)
            started.append(fid)
    return started


def part_advance(log=print) -> dict:
    """The advance (no simulation; one process at a time, under the committed lock with piece 2's amendment and an
    exact part I): starts the true fit of every cell whose maps are in (step 0's prediction first), decides each
    fit's step once its reads are in (accepting the lowest point below the current loss, with the secant update) and
    lists its next step or its guarded step; then the gates of steps 4 to 7 (`advance_gates`). Writes fits.json and
    the read list; refuses on a done read that does not load."""
    lock = require_lock()
    piece2_lock(lock)
    if identity_state(lock) != 'exact':
        raise RuntimeError(f"part I is {identity_state(lock)}: nothing is advanced")
    with advance_guard():
        return _advance(lock, log)


ADVANCE_LOCK = 'advance.lock'
ADVANCE_STALE_S = 4 * 3600


@contextlib.contextmanager
def advance_guard():
    """One advance (or score) at a time over every host: mkdir of results/.../advance.lock (atomic on NFS), removed
    after; one older than four hours is taken as stale (its holder.json removed first, then the folder)."""
    d = out_dir() / ADVANCE_LOCK
    try:
        d.mkdir()
    except FileExistsError:
        age = time.time() - d.stat().st_mtime
        if age < ADVANCE_STALE_S:
            raise RuntimeError(f'{d} is held ({age / 60:.0f} min old): another advance or score runs')
        (d / 'holder.json').unlink(missing_ok=True)
        d.rmdir()
        d.mkdir()
    _write_json(d / 'holder.json', dict(host=_host(), pid=os.getpid(), time=_now()))
    try:
        yield
    finally:
        (d / 'holder.json').unlink(missing_ok=True)
        d.rmdir()


def _advance(lock: Mapping, log=print) -> dict:
    part_plan(log)
    fits = load_fits()
    ready = cells_ready()
    started = start_fits(fits, ready, lock, log)
    rows = []
    maps: Dict[str, CellMap] = {}
    walls: Dict[str, dict] = {}
    for fid in list(fits['order']):
        fit = fits['fits'][fid]
        if fit.get('a2'):
            continue
        ctx = fit['context']
        key = map_key(fit['cell'], ctx)
        if key not in maps:
            maps[key] = cell_map(fit['cell'], lock=lock) if ctx == BASE else local_cell_map(fit['cell'], ctx, lock=lock)
        if ctx not in walls:
            walls[ctx] = wall_reference(lock, ctx)
        one = None
        if ctx in LOCAL and fit['cell'] == 'joint' and int(fit['k']) == 0:
            if map_key('joint') not in maps:
                maps[map_key('joint')] = cell_map('joint', lock=lock)
            one = maps[map_key('joint')]
        rows += advance_fit(fit, maps[key], walls[ctx], log, CM_one=one)
    rows += advance_gates(fits, maps, lock, log)
    append_reads(rows, *limits(lock))
    if f'{AMENDMENT_PREFIX}{A2_ID}' in lock:
        # a2's advance after the entry's and a1's, which never wait on it: on any failure a2's changes to the fits are
        # dropped (nothing of a2 listed or written) and the rest is kept
        import copy
        import traceback
        snap = copy.deepcopy(fits)
        try:
            rows_a2, g2 = _a2().a2_advance(fits, lock, log)
            append_reads(rows_a2, *limits(lock))
            _a2().write_gates(g2, lock)
            rows += rows_a2
        except Exception as e:
            fits.clear()
            fits.update(snap)
            log(f'E190 advance: a2 not advanced ({type(e).__name__}: {e})\n{traceback.format_exc()}')
    fits.update(time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits())
    _write_json(fits_path(), fits)
    log(f'E190 advance: started {started}; {len(rows)} reads listed; '
        f"{ {f: fits['fits'][f]['status'] for f in fits['order']} }")
    return dict(started=started, listed=len(rows))


# ---------------------------------------------------------------------------
# the gates of steps 4 to 7 (listings) and the score's classes

def point_name(context: str, label: str) -> str:
    """A point's name for E136's score functions: its tag's arm part."""
    return f'{context}-{label}'


def _variant_loader(context: str, label: str):
    def load(pt, claw_after: bool = False):
        return load_run(read_tag(context, label, pt.panel, pt.wiring))
    return load


def score_points(names_labels: Mapping[str, Tuple[str, str]], readings: Mapping[str, Sequence[str]],
                 eight: Sequence[str] = (), with_panels: Sequence[str] = (), bases: Optional[Mapping[str, object]] = None,
                 co: Sequence[str] = (), log=print) -> dict:
    """Points' megamat values at the readings (`readings`: reading -> the names read there; E189's `reading_scores`:
    per wiring, the mean over the reading's wirings and the wirings' mean views) beside the family's, each point's
    loader registered with E136 for the block; E139's class on the eight wirings (E189's `eight_classes`) for the names
    of `eight` (with the held-out panels for those of `with_panels`); `bases` other loaders by name (the contexts'
    bases); the co-response on T (E189's `coresponse_on_t`) for the names of `co`."""
    F0 = _e136()
    E189 = _e189()
    out = dict(vals={}, level={}, common={}, eight={}, co={})
    loaders = {n: _variant_loader(ctx, lab) for n, (ctx, lab) in names_labels.items()}
    loaders.update(dict(bases or {}))
    with _family_module() as F, F.paths(out=out_dir()):
        for n, ld in loaders.items():
            F.register_variant(n, ld)
        try:
            for rd, ns in readings.items():
                v, lv, cm = E189.reading_scores(F, [F0.FAMILY, *[n for n in ns if n != F0.FAMILY]], rd)
                out['vals'][rd], out['level'][rd], out['common'][rd] = v, lv, cm
                log(f'E190 score at {rd}: {len(lv)} names read')
            for n in eight:
                out['eight'][n] = E189.eight_classes(F, [n], with_panels=n in set(with_panels))[n]
            if co:
                out['co'] = E189.coresponse_on_t(F, [F0.FAMILY, *co])
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)
    return out


def unloaded_points(sc: Mapping, names_labels: Mapping[str, Tuple[str, str]], reading: str = 'T_b',
                    wirings: Sequence[str] = T_WIRINGS) -> List[str]:
    """Names whose reads on `wirings` are all done but whose values at `reading` are missing (a done read that did not
    load: the NFS client may hold a cached 'not found')."""
    done = set(reads_table()['tag'].astype(str))
    out = []
    for n, (ctx, lab) in names_labels.items():
        if all(read_tag(ctx, lab, PANEL, w) in done for w in wirings) and n not in (sc['vals'].get(reading) or {}):
            out.append(n)
    return out


def t_classes(sc: Mapping, name: str, base: Optional[str] = None) -> dict:
    """A point's classes on T (pure on the scores): its changes on T against half b and half a against its base on
    the same wirings and flies (the family; a1's local point its context's base, `base`; E189's `fall_class`); 'holds
    on T' both confirmed."""
    E189 = _e189()
    F0 = _e136()
    base = F0.FAMILY if base is None else base
    out = {}
    for rd in ('T_b', 'T_a', 'S_a', 'all8'):
        a, b = (sc['vals'].get(rd) or {}).get(name), (sc['vals'].get(rd) or {}).get(base)
        out[rd] = E189.fall_class(a, b) if a and b else dict(change=None, se=None, confirmed=None)
    tb, ta = out['T_b']['confirmed'], out['T_a']['confirmed']
    out['holds_on_T'] = None if tb is None or ta is None else bool(tb and ta)
    return out


def gates_path() -> Path:
    return out_dir() / GATES_FILE


def _point_entries(fits: Mapping, contexts: Sequence[str] = (BASE,)) -> List[dict]:
    """Every ended true fit's points in `contexts` (under one APL by default; a1's local ones with LOCAL), one row per
    (fit, kind), with the fit's context."""
    out = []
    for fid in fits['order']:
        f = fits['fits'][fid]
        if f['kind'] != 'true' or f['context'] not in contexts or f['status'] != 'ended':
            continue
        if (f.get('guarded') or {}).get('status') == 'listed':
            continue
        for kind, p in fit_points(f).items():
            out.append(dict(fit=fid, cell=f['cell'], context=f['context'], kind=kind, label=p['label'], loss=p['loss'],
                            fall_fitted=f['loss0'] - p['loss']))
    return out


def advance_gates(fits: dict, maps: Mapping[str, CellMap], lock: Mapping, log=print) -> List[dict]:
    """Steps 4 to 7's listings (written to gates.json once decided): each ended true fit's points on T in its own
    context (step 4); the controls (step 5): the odor folds of a cell that falls where fitted (in its context), the
    joint cell's fits to odor-permuted flies (always), and for at most three points under one APL that hold on T their
    label draws and (another cell's) fits to odor-permuted flies; a1's local gates (`local_gates`); the transplants
    (step 6) once step 5's choice is made; step 7's panels for at most two points that pass every class so far."""
    gates = _read_json(gates_path())
    rows: List[dict] = []
    contexts = (BASE,) + (LOCAL if f'{AMENDMENT_PREFIX}{A1_ID}' in lock else ())
    pts = _point_entries(fits, contexts)
    # step 4: each point on T, in its context
    onT = gates.setdefault('4', {})
    for p in pts:
        if p['label'] in onT:
            continue
        g = row_gains_label(p['label'])
        rows += point_rows(p['label'], g, 'onT', T_WIRINGS, 'held', p['context'], cell=p['cell'], fit=p['fit'],
                           point=p['kind'])
        onT[p['label']] = dict(p, listed=_now())
    # step 5: folds for every cell that falls where fitted, in its context
    folds = gates.setdefault('5_folds', {})
    for fid in fits['order']:
        f = fits['fits'][fid]
        if f['kind'] != 'true' or f['context'] not in contexts or fid in folds or not falls_where_fitted(f):
            continue
        rows += fold_rows(f, maps[map_key(f['cell'], f['context'])], lock)
        folds[fid] = dict(listed=_now())
    # step 5: the joint cell's two fits to odor-permuted flies, once its true fit ended
    jf = fits['fits'].get(fit_id('joint'))
    if jf and jf['status'] == 'ended':
        for t in PERM_TARGETS:
            pid = fit_id('joint', 'perm', t)
            if pid not in fits['fits']:
                fits['fits'][pid] = new_fit(pid, 'joint', 'perm', t, maps[map_key('joint')])
                fits['order'].append(pid)
    # the perm fits' points on T (in their context)
    for fid in fits['order']:
        f = fits['fits'][fid]
        if f['kind'] != 'perm' or f['status'] != 'ended' or f.get('a2'):
            continue
        rec = fit_points(f).get('record')
        if rec and rec['label'] not in onT:
            rows += point_rows(rec['label'], row_gains_label(rec['label']), 'permT', T_WIRINGS, 'held', f['context'],
                               cell=f['cell'], fit=fid, point='record')
            onT[rec['label']] = dict(fit=fid, cell=f['cell'], context=f['context'], kind='perm record',
                                     label=rec['label'], listed=_now())
    # step 5's choice: at most three points under one APL that hold on T, once every true fit's points are read on T
    rows += step5_choice(fits, gates, maps, log)
    if f'{AMENDMENT_PREFIX}{A1_ID}' in lock:
        rows += local_gates(fits, gates, maps, log)
    rows += step6_transplants(fits, gates, log)
    rows += step7_panels(fits, gates, log)
    _write_json(gates_path(), dict(gates, time=_now(), host=_host(), lock_sha256=lock['sha256']))
    return rows


def local_fits_ended(fits: Mapping) -> bool:
    """Whether a1's three local fits have all ended (their guarded steps decided)."""
    loc = [fits['fits'].get(fit_id(c, context=x)) for c, x in LOCAL_CELLS]
    return all(f is not None and f['status'] == 'ended' and (f.get('guarded') or {}).get('status') != 'listed'
               for f in loc)


def local_gates(fits: dict, gates: dict, maps: Mapping[str, CellMap], log=print) -> List[dict]:
    """a1's gates once the three local fits have ended: each local cell's point of record read under one APL on T (the
    reverse transplants, 12 reads) and L0's two points of record in L1 on T (8 reads), at once; then, once every local
    point is read on T, the local choice (written once): the label draws in its context for at most two local points
    that hold on T against its base (the largest falls against half a), and fits to odor-permuted flies in the context
    for at most two local cells (one whose point holds on T, or whose fall where fitted exceeds one APL's joint cell's
    by more than the bar); and once L1's reads are scored, couplings 0.3 and 3 for an L0 point that holds on T and keeps
    under half of its fall in L1 (8 reads)."""
    if not local_fits_ended(fits):
        return []
    rows: List[dict] = []
    recs = {}
    for c, x in LOCAL_CELLS:
        f = fits['fits'][fit_id(c, context=x)]
        r = fit_points(f).get('record')
        if r:
            recs[f['fit']] = dict(fit=f['fit'], cell=c, context=x, label=r['label'],
                                  fall_fitted=f['loss0'] - r['loss'])
    if 'a1_reverse' not in gates:
        for r in recs.values():
            g = row_gains_label(r['label'])
            rows += point_rows(r['label'], g, 'reverse', T_WIRINGS, 'held', BASE, cell=r['cell'], fit=r['fit'],
                               point='record')
            if r['context'] == 'L0':
                rows += point_rows(r['label'], g, 'coupled', T_WIRINGS, 'held', 'L1', cell=r['cell'], fit=r['fit'],
                                   point='record')
        gates['a1_reverse'] = dict(points=list(recs.values()), time=_now(), host=_host())
        log(f"E190 a1: reverse transplants and L1 reads of {sorted(recs)}")
    if 'a1_choice' not in gates:
        pts = _point_entries(fits, LOCAL)
        done = set(reads_table()['tag'].astype(str))
        if pts and all(read_tag(p['context'], p['label'], PANEL, w) in done for p in pts for w in T_WIRINGS):
            names = {point_name(p['context'], p['label']): (p['context'], p['label']) for p in pts}
            sc = score_points(names, {'T_b': list(names) + [f'{c}-base' for c in LOCAL], 'T_a': list(names)
                                      + [f'{c}-base' for c in LOCAL]}, bases=context_base_loaders(), log=log)
            miss = unloaded_points(sc, names)
            if miss:
                raise RuntimeError(f"a1's choice: reads done of {miss[:4]} did not load; nothing decided (NFS: later)")
            hold = []
            for p in pts:
                tc = t_classes(sc, point_name(p['context'], p['label']), f"{p['context']}-base")
                p.update(holds_on_T=tc['holds_on_T'], change_T_a=tc['T_a']['change'], change_T_b=tc['T_b']['change'])
                if tc['holds_on_T']:
                    hold.append(p)
            hold.sort(key=lambda p: (p['change_T_a'], p['label']))
            chosen = hold[:2]
            n_free = len(free_glomeruli())
            for p in chosen:
                p['draws'] = []
                for j, d in enumerate(label_draws(row_gains_label(p['label']), n_free), 1):
                    lab = _name(f"E190l-{p['label'][len('E190f-'):]}-d{j}")
                    rows += point_rows(lab, d['gains'], 'label', T_WIRINGS, 'held', p['context'], cell=p['cell'],
                                       fit=p['fit'], point=p['label'])
                    p['draws'].append(dict(label=lab, seed=d['seed'], r=d['r']))
            jf = fits['fits'].get(fit_id('joint'))
            one_fall = (jf['loss0'] - jf['loss']) if jf and jf['status'] == 'ended' else None
            cells = []
            for p in chosen:
                if p['fit'] not in cells:
                    cells.append(p['fit'])
            for r in sorted(recs.values(), key=lambda r: -r['fall_fitted']):
                if one_fall is not None and r['fall_fitted'] - one_fall > BAR and r['fit'] not in cells:
                    cells.append(r['fit'])
            cells = cells[:2]
            for fid in cells:
                f = fits['fits'][fid]
                for t in PERM_TARGETS:
                    pid = fit_id(f['cell'], 'perm', t, context=f['context'])
                    if pid not in fits['fits']:
                        fits['fits'][pid] = new_fit(pid, f['cell'], 'perm', t,
                                                    maps[map_key(f['cell'], f['context'])], context=f['context'])
                        fits['order'].append(pid)
            gates['a1_choice'] = dict(points=pts, chosen=chosen, perm_cells=cells, one_joint_fall=one_fall,
                                      time=_now(), host=_host())
            log(f"E190 a1 choice: {len(hold)} local points hold on T; draws for {[p['label'] for p in chosen]}; "
                f"perm fits for {cells}")
    if 'a1_couplings' not in gates:
        l0 = [r for r in recs.values() if r['context'] == 'L0']
        done = set(reads_table()['tag'].astype(str))
        if l0 and all(read_tag(c, r['label'], PANEL, w) in done for r in l0 for c in ('L0', 'L1') for w in T_WIRINGS):
            names = {point_name(c, r['label']): (c, r['label']) for r in l0 for c in ('L0', 'L1')}
            sc = score_points(names, {'T_b': list(names) + ['L0-base', 'L1-base'],
                                      'T_a': list(names) + ['L0-base', 'L1-base']}, bases=context_base_loaders(),
                              log=log)
            more = []
            for r in l0:
                t0 = t_classes(sc, point_name('L0', r['label']), 'L0-base')
                t1 = t_classes(sc, point_name('L1', r['label']), 'L1-base')
                c0, c1 = t0['T_b']['change'], t1['T_b']['change']
                keeps = None if c0 is None or c1 is None or c0 >= 0 else bool(-c1 >= 0.5 * -c0)
                r.update(holds_on_T=t0['holds_on_T'], change_L0=c0, change_L1=c1, holds_coupled=keeps)
                if t0['holds_on_T'] and keeps is False:
                    g = row_gains_label(r['label'])
                    for ctx in ('L0p3', 'L3'):
                        more += point_rows(r['label'], g, 'coupled', T_WIRINGS, 'held', ctx, cell=r['cell'],
                                           fit=r['fit'], point='record')
            if all(r.get('holds_coupled') is not None or r.get('holds_on_T') is not None for r in l0):
                rows += more
                gates['a1_couplings'] = dict(points=l0, listed=bool(more), time=_now(), host=_host())
    return rows


def row_gains_label(label: str) -> np.ndarray:
    """A listed point's 180 gains, from the profile files of its first listed read."""
    rl = read_list()
    hit = rl[rl['label'] == label]
    if not len(hit):
        raise RuntimeError(f'{label} is not listed')
    return row_gains(hit.iloc[0].to_dict())


def fold_rows(fit: Mapping, CM: CellMap, lock: Mapping) -> List[dict]:
    """A cell's four odor folds: the ridge's first step (the counted cell's one candidate) solved on its map at its base
    (the family's, or a1's context base) without each fold's odors' entries, at the size accepted at the fit's first
    step, on S in the fit's context (16 reads)."""
    folds = lock['fits']['folds']
    s1 = fit['steps'][0]
    acc = s1.get('accepted')
    size = next((v['size'] for c in s1['labels'].values() for v in c.values() if v['label'] == acc), 1.0)
    rows = []
    for i, fo in enumerate(folds):
        cands = solve_candidates(CM, np.zeros(CM.k), target_r0(CM, 'true'), CM.A, 'true', drop_odors=fo)
        c = 'lsq' if CM.cell == 'counted' else 'ridge'
        x = clip_box(CM, float(size) * np.asarray(cands[c]['step'], dtype=float))
        lab = _name(f"E190d-{fit['fit']}-f{i}-x{mult_label(size)}")
        rows += cell_point_rows(CM, lab, x, fit_step(fit, 'fold'), S_WIRINGS, 'fit', fit['context'],
                                cell=fit['cell'], fit=fit['fit'], candidate=c, size=size, point=f'fold{i}')
    return rows


def fold_keep(CM: CellMap, folds: Sequence[Sequence[str]], fold_v: Mapping[int, np.ndarray],
              step1_v: np.ndarray) -> dict:
    """'Holds on odors left out' (pure on the values): the folds' pooled fall on their own odors' entries against the
    fit's first step's simulated fall on the same entries (E184's rule: at least half)."""
    r0 = CM.r0
    held_all = np.zeros(len(r0), dtype=bool)
    pooled = np.zeros(len(r0))
    for i, fo in enumerate(folds):
        held = ~_rows(CM, fo)
        r = point_residuals(CM, fold_v[i], 'true')[0]
        pooled[held] = r[held]
        held_all |= held
    r1 = point_residuals(CM, step1_v, 'true')[0]
    l0 = float(np.sqrt(np.sum(r0[held_all] ** 2)))
    lf = float(np.sqrt(np.sum(pooled[held_all] ** 2)))
    l1 = float(np.sqrt(np.sum(r1[held_all] ** 2)))
    keep = (l0 - lf) / (l0 - l1) if (l0 - l1) > 0 else float('nan')
    return dict(loss0=l0, loss_folds=lf, loss_step1=l1, fall_folds=l0 - lf, fall_step1=l0 - l1, keep_share=keep,
                holds=bool(np.isfinite(keep) and keep >= 0.5) if np.isfinite(keep) else None)


def step5_choice(fits: dict, gates: dict, maps: Mapping[str, CellMap], log=print) -> List[dict]:
    """Step 5's choice (written once): every true fit ended and every point read on T, the points that hold on T, at
    most three (one a cell, the largest falls on T against half a); their label draws on T and, for a cell other than
    the joint one, its two fits to odor-permuted flies."""
    if '5_choice' in gates:
        return []
    cells_done = [f for f in fits['fits'].values() if f['kind'] == 'true' and f['context'] == BASE]
    if len(cells_done) < len(CELLS) or any(f['status'] != 'ended' or
                                           (f.get('guarded') or {}).get('status') == 'listed' for f in cells_done):
        return []
    done = set(reads_table()['tag'].astype(str))
    pts = _point_entries(fits)
    for p in pts:
        if not all(read_tag(BASE, p['label'], PANEL, w) in done for w in T_WIRINGS):
            return []
    names = {point_name(BASE, p['label']): (BASE, p['label']) for p in pts}
    sc = score_points(names, {'T_b': list(names), 'T_a': list(names)}, log=log)
    miss = unloaded_points(sc, names)
    if miss:
        raise RuntimeError(f"step 5's choice: reads done of {miss[:4]} did not load; nothing decided (NFS: later)")
    hold = []
    for p in pts:
        tc = t_classes(sc, point_name(BASE, p['label']))
        p.update(holds_on_T=tc['holds_on_T'], change_T_a=tc['T_a']['change'], change_T_b=tc['T_b']['change'])
        if tc['holds_on_T']:
            hold.append(p)
    hold.sort(key=lambda p: (p['change_T_a'], p['label']))
    chosen, seen = [], set()
    for p in hold:
        if p['cell'] in seen:
            continue
        chosen.append(p)
        seen.add(p['cell'])
        if len(chosen) >= MAX_CONTROL_POINTS:
            break
    rows = []
    n_free = len(free_glomeruli())
    for p in chosen:
        g = row_gains_label(p['label'])
        draws = label_draws(g, n_free)
        p['draws'] = []
        for j, d in enumerate(draws, 1):
            lab = _name(f"E190l-{p['label'][len('E190f-'):]}-d{j}")
            rows += point_rows(lab, d['gains'], 'label', T_WIRINGS, 'held', cell=p['cell'], fit=p['fit'],
                               point=p['label'])
            p['draws'].append(dict(label=lab, seed=d['seed'], r=d['r']))
        if p['cell'] != 'joint':
            for t in PERM_TARGETS:
                pid = fit_id(p['cell'], 'perm', t)
                if pid not in fits['fits']:
                    fits['fits'][pid] = new_fit(pid, p['cell'], 'perm', t, maps[map_key(p['cell'])])
                    fits['order'].append(pid)
    gates['5_choice'] = dict(points=pts, chosen=chosen, time=_now(), host=_host())
    log(f"E190 gate 5: {len(hold)} points hold on T; chosen {[p['label'] for p in chosen]}")
    return rows


def step6_transplants(fits: dict, gates: dict, log=print) -> List[dict]:
    """Step 6's transplants (written once step 5's choice is): at most four points read on T in L0, G, K0 and at the
    fitted model (PIECE2_OPEN_POINTS 'transplant_points')."""
    if '6' in gates or '5_choice' not in gates:
        return []
    ch = gates['5_choice']
    pts = list(ch['chosen'])
    if not pts:
        rec = sorted([p for p in ch['points'] if p['kind'] == 'record'], key=lambda p: (-p['fall_fitted'], p['label']))
        pts = [p for p in rec if p['cell'] != 'joint'][:MAX_CONTEXT_POINTS - 1]
    joint = next((p for p in ch['points'] if p['cell'] == 'joint' and p['kind'] == 'record'), None)
    if joint and joint['label'] not in {p['label'] for p in pts}:
        pts = pts[:MAX_CONTEXT_POINTS - 1] + [joint]
    pts = pts[:MAX_CONTEXT_POINTS]
    rows = []
    for p in pts:
        g = row_gains_label(p['label'])
        for ctx in ('L0', 'G', 'K0', 'A1'):
            rows += point_rows(p['label'], g, 'transplant', T_WIRINGS, 'held', ctx, cell=p['cell'], fit=p['fit'],
                               point=p['kind'])
    gates['6'] = dict(points=[p['label'] for p in pts], time=_now(), host=_host())
    log(f"E190 gate 6: transplants of {gates['6']['points']}")
    return rows


def step7_panels(fits: dict, gates: dict, log=print) -> List[dict]:
    """Step 7's panels (written once the score has every class of step 5's points): at most two points that hold on T,
    hold on odors left out, are specific and pass the guard: validation2, the mixtures and the APL16 input on the
    eight wirings (24 reads each). The refits without each fold and the fitted model's refit come by amendment."""
    if '7' in gates:
        return []
    cl = _read_json(out_dir() / 'score.json').get('step7_candidates')
    if cl is None:
        return []
    rows = []
    for lab in cl[:MAX_CONFIRM_POINTS]:
        g = row_gains_label(lab)
        for panel in ('validation2', 'mixtures', 'apl16'):
            rows += point_rows(lab, g, 'panel', ALL_WIRINGS, 'all', BASE, panel, point=lab)
    gates['7'] = dict(points=list(cl[:MAX_CONFIRM_POINTS]), time=_now(), host=_host())
    return rows


# ---------------------------------------------------------------------------
# the score (no simulation)

def classes_of_point(p: Mapping, tc: Mapping, folds: Optional[Mapping], draws: Optional[Sequence[Mapping]],
                     perm_falls: Optional[Sequence[float]], perm_fitted: Optional[Sequence[float]],
                     guard: Optional[Mapping], panels: Optional[Mapping], fit_fall: float) -> dict:
    """A point's classes (pure on their inputs): falls where fitted, holds on T, on odors left out, specific against
    its label draws (E188's rule on strength), beyond the permuted flies, the permuted flies fitted as far, passes the
    guard, holds on the panels; then 'improves and holds', 'megamat only' (with what failed) and 'where fitted only'."""
    E188 = _e188()
    c = dict(label=p['label'], fit=p['fit'], cell=p['cell'], kind=p['kind'], fall_fitted=p['fall_fitted'],
             falls_where_fitted=bool(p['fall_fitted'] > BAR), holds_on_T=tc.get('holds_on_T'),
             change_T_b=(tc.get('T_b') or {}).get('change'), change_T_a=(tc.get('T_a') or {}).get('change'))
    c['holds_on_odors'] = None if folds is None else folds.get('holds')
    if draws is not None and c['change_T_b'] is not None:
        sp = E188.specific_against_draws(dict(d_stage=c['change_T_b']), [dict(d_stage=d) for d in draws],
                                         {}, [{} for _ in draws], n_total=N_LABEL_DRAWS)
        c['specific'] = sp['specific_strength_draws']
        c['n_draws_beaten'] = sp['n_beaten_strength']
    else:
        c['specific'] = None
    if perm_falls is not None and c['change_T_b'] is not None:
        c['beyond_permuted'] = bool(all(-c['change_T_b'] > float(x) + BAR for x in perm_falls))
    else:
        c['beyond_permuted'] = None
    c['permuted_fitted_as_far'] = (None if perm_fitted is None else
                                   bool(all(float(x) >= float(fit_fall) for x in perm_fitted)))
    c['passes_guard'] = None if guard is None else bool(guard.get('improves'))
    c['guard_class'] = None if guard is None else guard.get('cls')
    c['holds_on_panels'] = None if panels is None else bool(panels.get('cls') == 'holds')
    keys = ('holds_on_T', 'holds_on_odors', 'specific', 'beyond_permuted', 'passes_guard', 'holds_on_panels')
    vals = [c[k] for k in keys]
    c['improves_and_holds'] = (True if c['falls_where_fitted'] and all(v is True for v in vals) else
                               False if any(v is False for v in vals) or not c['falls_where_fitted'] else None)
    failed = [k for k in keys[1:] if c[k] is False]
    c['megamat_only'] = bool(c['holds_on_T'] is True and failed) if c['holds_on_T'] is not None else None
    c['megamat_only_fails'] = failed
    c['where_fitted_only'] = (bool(c['falls_where_fitted'] and c['holds_on_T'] is False)
                              if c['holds_on_T'] is not None else None)
    return c


def outcome_of(identity_failed: bool, rows: Sequence[Mapping], any_falls: Optional[bool]) -> dict:
    """The outcome letter (pure): (z) an identity fails; (a) a point improves and holds; (b) megamat only; (c) where
    fitted only; (d) no cell falls where fitted beyond the bar; None while a class waits."""
    if identity_failed:
        return dict(letter='z', why=OUTCOMES['z'])
    if any(r.get('improves_and_holds') is True for r in rows):
        return dict(letter='a', why=OUTCOMES['a'])
    if any(r.get('megamat_only') is True for r in rows):
        return dict(letter='b', why=OUTCOMES['b'])
    if any_falls is False:
        return dict(letter='d', why=OUTCOMES['d'])
    if rows and all(r.get('holds_on_T') is False for r in rows if r.get('falls_where_fitted')) and any_falls:
        return dict(letter='c', why=OUTCOMES['c'])
    return dict(letter=None, why='waits on classes not yet read')


def _run_loader(fn):
    def load(pt, claw_after: bool = False):
        try:
            return fn(pt.wiring)
        except (FileNotFoundError, ValueError):
            return None
    return load


def context_base_loaders() -> Dict[str, object]:
    """The contexts' bases on megamat as loaders for E136's score functions: 'L0-base' and 'G-base' (E187's saved
    reads, else E190's base reads), 'K0-base' and 'A1-base' (E171's starts)."""
    E171, E187 = _e171(), _e187()

    def local(ctx):
        def fn(w):
            r = E187.saved_base_run(ctx, w)
            return r if r is not None else load_run(read_tag(ctx, 'base', PANEL, w))
        return fn
    return {'L0-base': _run_loader(local('L0')), 'G-base': _run_loader(local('G')),
            'K0-base': _run_loader(lambda w: E171.start_of('K', w, PANEL)[1]),
            'A1-base': _run_loader(lambda w: E171.start_of('A1', w, PANEL)[1]),
            **{f'{c}-base': _run_loader(lambda w, c=c: context_base_run(c, w)) for c in COUPLED}}


def fold_record(fit: Mapping, CM: CellMap, lock: Mapping) -> Optional[dict]:
    """'Holds on odors left out' of a fit whose folds are read (`fold_keep` on the folds' and the first step's
    simulated values); None while a fold read is missing."""
    folds = lock['fits']['folds']
    rl = read_list()
    rl = rl[(rl['step'] == fit_step(fit, 'fold')) & (rl['fit'] == fit['fit'])]
    labs = {int(str(r.point)[len('fold'):]): str(r.label) for r in rl.itertuples()}
    if len(labs) < len(folds):
        return None
    fv = {}
    for i, lab in labs.items():
        v = point_values(lab, fit['context'], with_all=False)
        if v is None:
            return None
        fv[i] = v['v']
    acc = fit['steps'][0].get('accepted')
    if not acc:
        return None
    s1 = point_values(acc, fit['context'], with_all=False)
    if s1 is None:
        return None
    return dict(fold_keep(CM, folds, fv, s1['v']), step1_point=acc, labels=labs)


def probe_record(site: str, ctx: str, glomeruli: Sequence[str]) -> Optional[dict]:
    """'The probe differs' at a site in a context (on the strength entries against half a, weighted as the family's):
    the probed columns (each glomerulus at x2 in the context less the context's base on the same wiring, per unit
    log-gain) stacked over the eight glomeruli and the two wirings, against the same columns under one APL; their
    correlation and the ratio of their norms; None while a read is missing."""
    E184, E187 = _e184(), _e187()
    E0 = E184.base_frame('fit')
    w0 = E184.entry_weights(E0, E184.s_mean(E0, list(S_WIRINGS)))
    ctx_cols, one_cols = [], []
    for w in MAP_WIRINGS:
        saved = E187.saved_base_run(ctx, w)
        if saved is not None:
            p = entries_dir() / f'ctxbase-{ctx}_{w}_fit.parquet'
            if p.exists():
                vb = pd.read_parquet(p)['value'].reindex(E0.frame.index).to_numpy(dtype=float)
            else:
                Eb = E184.read_entries({w: saved}, 'fit', stages=E0.stages)
                s_ = Eb.frame[w].reindex(E0.frame.index)
                _put_parquet(pd.DataFrame({'value': s_}), p)
                vb = s_.to_numpy(dtype=float)
        else:
            res = entry_values(read_tag(ctx, 'base', PANEL, w), w, 'fit')
            if res is None:
                return None
            vb = res[0]
        for g in glomeruli:
            lab = map_label(site, g)
            rc = entry_values(read_tag(ctx, lab, PANEL, w), w, 'fit')
            if site == E184_SITE:
                ro = entry_values(f'F-E184m-{site}-{g}-x2_{PANEL}_{w}', w, 'fit', E184.read_dirs())
            else:
                ro = entry_values(read_tag(BASE, lab, PANEL, w), w, 'fit')
            if rc is None or ro is None:
                return None
            ctx_cols.append(w0 * np.nan_to_num(rc[0] - vb) / np.log(MAP_DOSE))
            one_cols.append(w0 * np.nan_to_num(ro[0] - E0.frame[w].to_numpy(dtype=float)) / np.log(MAP_DOSE))
    a, b = np.concatenate(ctx_cols), np.concatenate(one_cols)
    r = float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else float('nan')
    size = float(np.linalg.norm(a) / np.linalg.norm(b)) if np.linalg.norm(b) > 0 else float('nan')
    return dict(site=site, context=ctx, glomeruli=list(glomeruli), r=r, size=size,
                differs=bool(not (r >= PROBE_R_MIN) or not (PROBE_SIZE[0] <= size <= PROBE_SIZE[1])))


def point_gain_record(label: str) -> dict:
    """A point's gains by site: their range (max over min factor), how many are at +-ln 4 (named hard to defend)."""
    g = row_gains_label(label)
    out = {}
    for site, sc in gains_by_site(g).items():
        v = np.array(list(sc.values()))
        out[site] = dict(n=int(len(v)), range_factor=float(np.exp(v.max() - min(v.min(), 0.0))) if len(v) else 1.0,
                         n_at_bound=int((np.abs(v) >= S_MAX - 1e-9).sum()))
    return out


def part_score(log=print) -> dict:
    """The score (no simulation): every true fit's points under one APL with their classes (T against both halves,
    the folds, the label draws, the fits to odor-permuted flies, E139's class on the eight wirings, the panels), the
    joint fit's addition, the transplants' context classes, the probes, the outcome with the letters beside, and step
    7's candidates (score.json, score_points.csv, score_transplants.csv, score_probes.csv). Refuses while a done read
    does not load."""
    lock = require_lock(check_git=False)
    with advance_guard():
        return _score(lock, log)


def local_classes(sc: Mapping, p: Mapping, gates: Mapping, one_joint: Optional[str]) -> dict:
    """a1's classes of a local point (pure on the scores): 'below the family' (on T against both halves, from the
    family); for a local joint cell's point of record 'a local APL adds to the fit' (fit against fit: its per-wiring
    change from its base less one APL's joint point's change from the family, on T against half b and half a, and on
    S against half a for 'where fitted'); 'the fall needs the local APL' and 'a better direction, not the local APL's'
    (from its read under one APL and one APL's joint point transplanted into the context); 'the order's' (where
    fitted, the hemibrain wiring's fall outside P1's, P2's and M1's); 'holds with coupled units' (L1, from gates)."""
    E189 = _e189()
    F0 = _e136()
    n = point_name(p['context'], p['label'])
    base = f"{p['context']}-base"
    out = {}
    fam = {rd: E189.fall_class((sc['vals'].get(rd) or {}).get(n), (sc['vals'].get(rd) or {}).get(F0.FAMILY))
           if (sc['vals'].get(rd) or {}).get(n) and (sc['vals'].get(rd) or {}).get(F0.FAMILY) else {}
           for rd in ('T_b', 'T_a')}
    cf = [fam[rd].get('confirmed') for rd in ('T_b', 'T_a')]
    out['below_family'] = None if any(x is None for x in cf) else bool(all(cf))
    out['change_from_family_T_b'] = fam['T_b'].get('change')

    def diff(rd, mine, mine_base, theirs, theirs_base):
        v = sc['vals'].get(rd) or {}
        if not all(k in v for k in (mine, mine_base, theirs, theirs_base)):
            return None
        ws = [w for w in v[mine] if w in v[mine_base] and w in v[theirs] and w in v[theirs_base]]
        d = [(v[mine][w]['stage'] - v[mine_base][w]['stage']) - (v[theirs][w]['stage'] - v[theirs_base][w]['stage'])
             for w in ws]
        if len(d) < 2:
            return None
        m, se = float(np.mean(d)), float(np.std(d, ddof=1) / np.sqrt(len(d)))
        return dict(change=m, se=se, adds=bool(m < -BAR and -m > SE_TIMES * se), wirings=ws)
    if p['cell'] == 'joint' and p['kind'] == 'record' and one_joint:
        one = point_name(BASE, one_joint)
        la = {rd: diff(rd, n, base, one, F0.FAMILY) for rd in ('T_b', 'T_a', 'S_a')}
        out['local_adds_detail'] = la
        tb, ta = la['T_b'], la['T_a']
        out['local_adds_on_T'] = None if tb is None or ta is None else bool(tb['adds'] and ta['adds'])
        out['local_adds_where_fitted'] = None if la['S_a'] is None else bool(la['S_a']['adds'])
    rev = point_name(BASE, p['label'])
    lc = (sc['vals'].get('T_b') or {})
    own = E189.fall_class(lc.get(n), lc.get(base)) if lc.get(n) and lc.get(base) else {}
    rv = E189.fall_class(lc.get(rev), lc.get(F0.FAMILY)) if lc.get(rev) and lc.get(F0.FAMILY) else {}
    c_own, c_rev = own.get('change'), rv.get('change')
    out.update(change_own_T_b=c_own, change_under_one_T_b=c_rev)
    keeps_under_half = None if c_own is None or c_rev is None or c_own >= 0 else bool(-c_rev < 0.5 * -c_own)
    tr = point_name(p['context'], one_joint) if one_joint else None
    ct = (E189.fall_class(lc.get(tr), lc.get(base)) if tr and lc.get(tr) and lc.get(base) else {}).get('change')
    out['change_one_joint_in_context_T_b'] = ct
    falls_less = None if ct is None or c_own is None else bool(ct > c_own + BAR)
    out['needs_local'] = (None if keeps_under_half is None or falls_less is None
                          else bool(keeps_under_half and falls_less))
    adds = out.get('local_adds_on_T')
    out['better_direction'] = (None if adds is None or c_own is None or c_rev is None
                               else bool(adds and c_rev <= c_own + BAR))
    sa = sc['vals'].get('S_a') or {}
    if sa.get(n) and sa.get(base):
        f = {w: -(sa[n][w]['stage'] - sa[base][w]['stage']) for w in S_WIRINGS if w in sa[n] and w in sa[base]}
        others = [f[w] for w in ('P1', 'P2', 'M1') if w in f]
        out['orders'] = (None if 'real' not in f or len(others) < 3 else
                         bool(f['real'] > max(others) + BAR or f['real'] < min(others) - BAR))
        out['falls_S_by_wiring'] = f
    cp = next((r for r in (gates.get('a1_couplings') or {}).get('points') or [] if r['label'] == p['label']), None)
    out['holds_coupled'] = None if cp is None else cp.get('holds_coupled')
    return out


def context_map_differs(site: str, ctx: str) -> Optional[dict]:
    """a1's 'the context's map differs' (reported, gates nothing): the probe rule over all 36 columns on the hemibrain
    wiring at a site (the context's columns per unit log-gain from its base against one APL's from the family,
    weighted as the family's S mean), with the glomeruli among the context's eight largest columns that are not among
    one APL's; None while a column is missing."""
    E184 = _e184()
    E0 = E184.base_frame('fit')
    w0 = E184.entry_weights(E0, E184.s_mean(E0, list(S_WIRINGS)))
    free = free_glomeruli()
    vb, vf = context_base_values(ctx, LOCAL_MAP_WIRING), E0.frame[LOCAL_MAP_WIRING].to_numpy(dtype=float)
    if vb is None:
        return None
    cc, oc = [], []
    for g in free:
        rc = entry_values(read_tag(ctx, map_label(site, g), PANEL, LOCAL_MAP_WIRING), LOCAL_MAP_WIRING, 'fit')
        ot, od = one_map_tag(site, g, LOCAL_MAP_WIRING)
        ro = entry_values(ot, LOCAL_MAP_WIRING, 'fit', od)
        if rc is None or ro is None:
            return None
        cc.append(w0 * np.nan_to_num(rc[0] - vb) / np.log(MAP_DOSE))
        oc.append(w0 * np.nan_to_num(ro[0] - vf) / np.log(MAP_DOSE))
    a, b = np.concatenate(cc), np.concatenate(oc)
    r = float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else float('nan')
    size = float(np.linalg.norm(a) / np.linalg.norm(b)) if np.linalg.norm(b) > 0 else float('nan')
    nc = [float(np.linalg.norm(x)) for x in cc]
    no = [float(np.linalg.norm(x)) for x in oc]
    top_c = [free[i] for i in np.argsort(-np.array(nc), kind='stable')[:N_PROBE]]
    top_o = [free[i] for i in np.argsort(-np.array(no), kind='stable')[:N_PROBE]]
    return dict(site=site, context=ctx, r=r, size=size,
                differs=bool(not (r >= PROBE_R_MIN) or not (PROBE_SIZE[0] <= size <= PROBE_SIZE[1])),
                top_context=top_c, top_one=top_o, new_in_context=[g for g in top_c if g not in top_o])


_SYNAPSES: Dict[str, pd.DataFrame] = {}
# the counted synapses a site's gains are read against (the entry's "the site's counted synapses"), per claw
SITE_SYNAPSE: Dict[str, str] = {'aplkc': 'apl_claw_per_claw', 'aplclaw': 'apl_claw_per_claw',
                                'kcapl': 'claw_apl_per_claw'}


def synapse_tables() -> Dict[str, pd.DataFrame]:
    """APL's counted synapses with the claws by glomerulus in the hemibrain and the male CNS's two calyces (E188's
    `synapse_table` form: E130's `step0_wiring_only` and `apl_counts` on Pratyush's tables), cached for the process."""
    if not _SYNAPSES:
        from experiments import E130_malecns_family as E130
        from experiments import E75_glomerulus_apl_profile as E75
        for cal in _e188().SYNAPSE_CALYCES:
            W = E130.step0_wiring_only(cal)
            a = E130.apl_counts(cal, W)
            df = pd.DataFrame({'glomerulus': E75.claw_glomeruli(W).astype(str).to_numpy(),
                               'apl_kc': a['apl_kc'].to_numpy(dtype=float), 'kc_apl': a['kc_apl'].to_numpy(dtype=float)})
            _SYNAPSES[cal] = df.groupby('glomerulus').agg(n_claws=('apl_kc', 'size'),
                                                          apl_claw_per_claw=('apl_kc', 'mean'),
                                                          claw_apl_per_claw=('kc_apl', 'mean'))
    return _SYNAPSES


def synapse_record(label: str, lock: Mapping) -> dict:
    """Each site's fitted gains of a point against APL's counted synapses (the score's comparison; descriptive): at a
    claw site, the Pearson and Spearman correlations with the site's counted synapses per claw in each calyx (the
    hemibrain and the male CNS's two); at a bouton site, with the hemibrain's counted weight per bouton (piece 2's
    amendment's counted_log; the male CNS's boutons are not read here). 'no_measured_correlate' where every
    correlation is under 0.5 (named hard to defend in advance)."""
    gains = gains_by_site(row_gains_label(label))
    free = free_glomeruli()
    out = {}
    try:
        tabs = synapse_tables()
    except Exception as e:      # recorded; the comparison is a description
        return dict(error=f'{type(e).__name__}: {e}'[:300])
    counted = ((lock.get(f'{AMENDMENT_PREFIX}{PIECE2_ID}') or {}).get('counted_cell') or {}).get('counted_log') or {}
    for site, sc in gains.items():
        x = pd.Series([sc.get(g, 0.0) for g in free], index=free)
        rows = []
        if site in SITE_SYNAPSE:
            for cal, t in tabs.items():
                y = t[SITE_SYNAPSE[site]].reindex(free)
                ok = y.notna()
                if ok.sum() > 2 and x[ok].std() > 0 and y[ok].std() > 0:
                    rows.append(dict(calyx=cal, pearson=float(np.corrcoef(x[ok], y[ok])[0, 1]),
                                     spearman=float(H.spearman(x[ok], y[ok])), n=int(ok.sum())))
        elif site in counted:
            y = pd.Series([counted[site].get(g, np.nan) for g in free], index=free)
            ok = y.notna()
            if x[ok].std() > 0 and y[ok].std() > 0:
                rows.append(dict(calyx='hemibrain (log counted weight per bouton)',
                                 pearson=float(np.corrcoef(x[ok], y[ok])[0, 1]),
                                 spearman=float(H.spearman(x[ok], y[ok])), n=int(ok.sum())))
        out[site] = dict(rows=rows, no_measured_correlate=bool(rows) and all(abs(r['pearson']) < 0.5 for r in rows))
    return out


def one_pattern_share(context: str, label: str) -> Optional[dict]:
    """The share of a local point's APL map that is one pattern shared by all odors (E162's `map_row` of its saved
    unit potentials on T, the mean over the wirings read), a1's realism."""
    E162 = _e162()
    rows = []
    for w in T_WIRINGS:
        q = out_dir() / 'unit_potentials' / f'{read_tag(context, label, PANEL, w)}.parquet'
        if q.exists():
            try:
                rows.append(E162.map_row(pd.read_parquet(q)))
            except Exception as e:      # recorded beside; the share is a description
                rows.append(dict(error=f'{type(e).__name__}: {e}'[:200]))
    ok = [r for r in rows if 'shared' in r]
    if not ok:
        return None
    return dict(shared=float(np.mean([r['shared'] for r in ok])), n=len(ok),
                shared_demeaned=float(np.mean([r.get('shared_demeaned', np.nan) for r in ok])))


def _score(lock: Mapping, log=print) -> dict:
    F0 = _e136()
    E187 = _e187()
    fits = load_fits()
    gates = _read_json(gates_path())
    a1 = f'{AMENDMENT_PREFIX}{A1_ID}' in lock
    pts = _point_entries(fits)
    lpts = _point_entries(fits, LOCAL) if a1 else []
    chosen = {c['label']: c for c in (gates.get('5_choice') or {}).get('chosen') or []}
    lchosen = {c['label']: c for c in (gates.get('a1_choice') or {}).get('chosen') or []}
    names = {point_name(BASE, p['label']): (BASE, p['label']) for p in pts}
    names.update({point_name(p['context'], p['label']): (p['context'], p['label']) for p in lpts})
    for c in list(chosen.values()) + list(lchosen.values()):
        for d in c.get('draws') or []:
            names[point_name(c.get('context', BASE), d['label'])] = (c.get('context', BASE), d['label'])
    for f in fits['fits'].values():
        rec = fit_points(f).get('record') if f['kind'] == 'perm' and not f.get('a2') else None
        if rec:
            names[point_name(f['context'], rec['label'])] = (f['context'], rec['label'])
    tr = (gates.get('6') or {}).get('points') or []
    for lab in tr:
        for ctx in ('L0', 'G', 'K0', 'A1'):
            names[point_name(ctx, lab)] = (ctx, lab)
    for r in (gates.get('a1_reverse') or {}).get('points') or []:
        names[point_name(BASE, r['label'])] = (BASE, r['label'])
        if r['context'] == 'L0':
            names[point_name('L1', r['label'])] = ('L1', r['label'])
    for r in (gates.get('a1_couplings') or {}).get('points') or []:
        for ctx in ('L0p3', 'L3'):
            names[point_name(ctx, r['label'])] = (ctx, r['label'])
    done = set(reads_table()['tag'].astype(str))
    panels_done = set((gates.get('7') or {}).get('points') or [])
    ch_names = [point_name(BASE, lab) for lab in chosen] + [point_name(c['context'], lab) for lab, c in lchosen.items()]
    ch_names += [point_name(p['context'], p['label']) for p in lpts if p['kind'] == 'record']
    ch_names += [point_name(BASE, p['label']) for p in pts if p['cell'] == 'joint' and p['kind'] == 'record']
    eight = [n for n in dict.fromkeys(point_name(BASE, lab) for lab in chosen)
             if all(read_tag(BASE, names[n][1], PANEL, w) in done for w in ALL_WIRINGS)]
    eight += [n for n in dict.fromkeys(point_name(c['context'], lab) for lab, c in lchosen.items())
              if all(read_tag(names[n][0], names[n][1], PANEL, w) in done for w in ALL_WIRINGS)]
    wp = [point_name(BASE, lab) for lab in panels_done
          if all(read_tag(BASE, lab, pn, w) in done for pn in ('validation2', 'mixtures', 'apl16') for w in ALL_WIRINGS)]
    co = [point_name(ctx, lab) for lab in tr for ctx in ('F', 'L0', 'G', 'K0', 'A1')] + \
        (['L0-base', 'G-base', 'K0-base', 'A1-base'] if tr else [])
    base_names = [f'{c}-base' for c in ('L0', 'G', 'K0', 'A1') + tuple(COUPLED)] if (tr or lpts) else []
    rd = {'T_b': list(names) + base_names, 'T_a': list(names) + base_names,
          'S_a': list(dict.fromkeys(ch_names)) + (['L0-base', 'G-base'] if lpts else []),
          'all8': list(dict.fromkeys(ch_names))}
    sc = score_points(names, rd, eight, wp, context_base_loaders() if base_names else {}, co, log)
    miss = unloaded_points(sc, names)
    if miss:
        raise RuntimeError(f"{len(miss)} points' reads on T are done but did not load ({miss[:4]}); the NFS client may "
                           f"still hold a cached 'not found': run the score again later, nothing written")
    maps: Dict[str, CellMap] = {}
    rows = []
    one_joint = next((p['label'] for p in pts if p['cell'] == 'joint' and p['kind'] == 'record'), None)
    for p in pts + lpts:
        ctx = p['context']
        n = point_name(ctx, p['label'])
        tc = t_classes(sc, n, None if ctx == BASE else f'{ctx}-base')
        f = fits['fits'][p['fit']]
        key = map_key(f['cell'], ctx)
        if key not in maps and (gates.get('5_folds') or {}).get(p['fit']):
            maps[key] = (cell_map(f['cell'], with_all=False, lock=lock) if ctx == BASE
                         else local_cell_map(f['cell'], ctx, with_all=False, lock=lock))
        folds = fold_record(f, maps[key], lock) if key in maps else None
        ch = chosen.get(p['label']) if ctx == BASE else lchosen.get(p['label'])
        draws = None
        if ch:
            dv = [t_classes(sc, point_name(ctx, d['label']), None if ctx == BASE else f'{ctx}-base')['T_b']['change']
                  for d in ch.get('draws') or []]
            draws = dv if len(dv) == N_LABEL_DRAWS and all(x is not None for x in dv) else None
        perm = [fits['fits'].get(fit_id(p['cell'], 'perm', t, context=ctx)) for t in PERM_TARGETS]
        perm_falls = perm_fitted = None
        if all(q is not None and q['status'] == 'ended' for q in perm):
            perm_fitted = [q['loss0'] - q['loss'] for q in perm]
            pf = []
            for q in perm:
                rec = fit_points(q).get('record')
                c_ = (t_classes(sc, point_name(ctx, rec['label']), None if ctx == BASE else f'{ctx}-base')['T_b']
                      ['change'] if rec else 0.0)
                pf.append(-c_ if c_ is not None else None)
            perm_falls = pf if all(x is not None for x in pf) else None
        guard = sc['eight'].get(n)
        pan = sc['eight'].get(n) if n in wp else None
        r = classes_of_point(p, tc, folds, draws, perm_falls, perm_fitted, guard, pan, f['loss0'] - f['loss'])
        r.update(context=ctx, folds=folds, gains=point_gain_record(p['label']), T_b_se=(tc['T_b'] or {}).get('se'),
                 change_S_a=tc['S_a']['change'], change_all8=tc['all8']['change'], chosen=bool(ch),
                 draws_T_b=draws, perm_falls_T_b=perm_falls, perm_fitted=perm_fitted)
        if p['kind'] == 'record' or ch:
            r['synapses'] = synapse_record(p['label'], lock)
        if ctx != BASE:
            r.update(local_classes(sc, p, gates, one_joint))
            r['one_pattern'] = one_pattern_share(ctx, p['label']) if ctx == 'L0' else None
            if r.get('improves_and_holds') is True and r.get('below_family') is not True:
                r['improves_and_holds'] = None if r.get('below_family') is None else False
        rows.append(r)
    # the joint fit adds: where fitted, and on T against half b (under one APL)
    by_cell = {r['cell']: r for r in rows if r['kind'] == 'record' and r['context'] == BASE}
    joint_adds = None
    if 'joint' in by_cell and all(s_ in by_cell for s_ in SITES):
        j = by_cell['joint']
        best = max(SITES, key=lambda s_: by_cell[s_]['fall_fitted'])
        jt = j.get('change_T_b')
        st_ = [by_cell[s_].get('change_T_b') for s_ in SITES]
        joint_adds = dict(best_site=best, fitted=bool(j['fall_fitted'] - by_cell[best]['fall_fitted'] > BAR),
                          on_T=(None if jt is None or any(x is None for x in st_) else
                                bool(-jt - max(-x for x in st_) > BAR)))
    # the transplants: E187's class against one APL
    trows = []
    for lab in tr:
        one = point_name(BASE, lab)
        for ctx in ('L0', 'G', 'K0', 'A1'):
            n, b = point_name(ctx, lab), f'{ctx}-base'
            v = sc['vals'].get('T_b') or {}
            if n in v and b in v and one in v and F0.FAMILY in v:
                c = E187.context_classes(v[n], v[b], v[one], v[F0.FAMILY], sc['co'].get(n, {}), sc['co'].get(b, {}),
                                         sc['co'].get(one, {}), sc['co'].get(F0.FAMILY, {}), list(T_WIRINGS))
                trows.append(dict(label=lab, context=ctx, **{k: c[k] for k in ('d_change', 'd_change_se',
                                                                                'differs_strength',
                                                                                'differs_coresponse', 'differs')},
                                  change_context=float(np.mean(list(c['change_context'].values()))),
                                  change_one=float(np.mean(list(c['change_one'].values())))))
    # the probes (the entry's), and a1's context maps over all 36 columns
    prows = []
    probes = (_read_json(out_dir() / 'probes.json').get('sites') or {})
    for site, rec in probes.items():
        for ctx in LOCAL:
            pr = probe_record(site, ctx, rec['glomeruli'])
            if pr is not None:
                prows.append(pr)
    mrows = []
    if a1:
        for ctx in LOCAL:
            for site in SITES:
                mr = context_map_differs(site, ctx)
                if mr is not None:
                    mrows.append(mr)
    any_falls = None
    trues = [f for f in fits['fits'].values() if f['kind'] == 'true' and f['context'] == BASE]
    if len(trues) == len(CELLS) and all(f['status'] == 'ended' for f in trues):
        any_falls = any(falls_where_fitted(f) for f in trues)
    letter = outcome_of(identity_state(lock) == 'failed', rows, any_falls)
    counted = next((r for r in rows if r['cell'] == 'counted' and r['kind'] == 'record' and r['context'] == BASE),
                   None)
    loc = [r for r in rows if r['context'] != BASE]
    ljoint = [r for r in loc if r['cell'] == 'joint' and r['kind'] == 'record']

    def any_of(key, rs):
        vals = [r.get(key) for r in rs]
        return True if any(v is True for v in vals) else (None if not vals or any(v is None for v in vals) else False)
    letters = dict(e=joint_adds, f=(True if any(t['differs'] for t in trows if t['context'] == 'K0') else
                                    None if not trows else False),
                   g=[r['label'] for r in rows if r.get('holds_on_T') and r.get('passes_guard') is False],
                   h=None if counted is None else counted.get('holds_on_T'),
                   i=[r['label'] for r in rows if r.get('permuted_fitted_as_far')],
                   j=[t['label'] for t in trows if t['context'] == 'A1' and t['change_context'] < -BAR])
    if a1:
        k_fit, k_T = any_of('local_adds_where_fitted', ljoint), any_of('local_adds_on_T', ljoint)
        letters.update(k=dict(where_fitted=k_fit, on_T=k_T),
                       l=(None if k_T is None else not k_T),
                       m=any_of('needs_local', [r for r in loc if r['kind'] == 'record']),
                       n=any_of('orders', [r for r in loc if r['kind'] == 'record']),
                       o=any_of('better_direction', ljoint))
    decided = [r for r in rows if r['chosen']]
    step7 = None
    if gates.get('5_choice') is not None and all(r['holds_on_odors'] is not None and r['specific'] is not None
                                                 and r['passes_guard'] is not None for r in decided):
        step7 = [r['label'] for r in decided if r['context'] == BASE and r['holds_on_T'] and r['holds_on_odors']
                 and r['specific'] and r['passes_guard']]
    step7_local = [r['label'] for r in decided if r['context'] != BASE and r['holds_on_T'] and r['holds_on_odors']
                   and r['specific'] and r['passes_guard'] and r.get('below_family')]
    res = dict(lock_sha256=lock['sha256'], time=_now(), host=_host(), classes=CLASSES, outcomes=OUTCOMES,
               identity=identity_state(lock), identity_l1=identity_state(lock, (L1_IDENTITY,)), outcome=letter,
               letters=letters, joint_adds=joint_adds, step7_candidates=step7,
               step7_local_candidates=dict(points=step7_local,
                                           why="a local point's panel path is written only if one reaches step 7 (a1)"),
               points=rows, transplants=trows, probes=prows, context_maps=mrows, level=sc['level'],
               common=sc['common'], eight={k: {kk: vv for kk, vv in v.items() if kk != 'all_eight'}
                                           for k, v in sc['eight'].items()},
               fits={f: dict(status=v['status'], loss0=v['loss0'], loss=v['loss'], k=v['k'], ended=v.get('ended'),
                             context=v['context'])
                     for f, v in fits['fits'].items()}, **_commits())
    if rows:
        _write_csv(pd.DataFrame(rows), 'score_points.csv')
    if trows:
        _write_csv(pd.DataFrame(trows), 'score_transplants.csv')
    if prows:
        _write_csv(pd.DataFrame(prows), 'score_probes.csv')
    if mrows:
        _write_csv(pd.DataFrame(mrows), 'score_context_maps.csv')
    _write_json(out_dir() / 'score.json', res)
    if f'{AMENDMENT_PREFIX}{A2_ID}' in lock:
        try:
            _a2().a2_score(lock, fits, res, log)
        except Exception as e:      # a2's rows wait (a read not loaded); the entry's and a1's score stands
            import traceback
            log(f'E190 score: a2\'s rows not scored ({type(e).__name__}: {e})\n{traceback.format_exc()}')
            _write_json(out_dir() / 'score_a2.json', dict(error=f'{type(e).__name__}: {e}'[:2000], time=_now(),
                                                          host=_host(), lock_sha256=lock['sha256']))
    log(f"E190 score: outcome {letter['letter']} ({letter['why']}); {len(rows)} points ({len(loc)} local), "
        f"{len(trows)} transplants, {len(prows)} probes; beside {letters}")
    return res


VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'wKCKC_scale',
    'off_fixed_thr', 'off_wAPLKC_scale', 'off_wKCAPL_scale', 'off_wAPLPN_scale', 'off_wPNAPL_scale', 'off_wKCKC_scale',
    'rate_on', 'rate_off', 'max_count_on', 'max_count_off', 'target_on', 'target_off', 'thr_factor', 'apl_factor',
    'at_bound_thr', 'at_bound_apl', 'hold_n_sims', 'factor_min', 'factor_max', 'input_sha256')


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json) with its listed read (step, wave, cell, context, label, site, glomerulus, kind, fit, step
    number, candidate, size, point, its profiles with their sha256), its panel and wiring, the hold, the start run, and
    VARIANT_READ_COLUMNS from the tag's row of the reads. A run with no row in the reads is refused (no simulation)."""
    arch = Path(arch) if arch is not None else archive_dir()
    fresh(arch / 'read')
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rl = read_list().set_index('tag')
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index or tag not in rl.index:
            unread.append(tag)
            continue
        row, lr = reads.loc[tag], rl.loc[tag]
        context, label, panel, wiring = parse_tag(tag)
        r = dict(tag=tag, variant=tag, context=context, base=CONTEXT_BASE[context], label=label, panel=panel,
                 wiring=wiring, **{k: lr[k] for k in ('step', 'wave', 'cell', 'site', 'glomerulus', 'kind', 'fit',
                                                     'stepno', 'candidate', 'size', 'point', 'half', 'profiles')},
                 hold_form=d.get('hold_form'), start_run=d.get('start_run'), subdir='read', model=d.get('model'),
                 reading=d.get('reading', 'read'))
        r['kind_words'] = (f"{label} ({lr['step']} of cell {lr['cell'] or '-'}): raw log-gains by glomerulus at "
                           f"{', '.join(json.loads(lr['profiles'] or '{}')) or 'no site'} in {CONTEXT_WORDS[context]}; "
                           f"on the {panel} input, wiring {wiring}, held at the start run {r['start_run']}'s counts")
        for c in VARIANT_READ_COLUMNS:
            r[c] = row.get(c) if c in row.index else None
        r.update(host=row.get('host'), lane=row.get('lane'), time=row.get('time'), lock_sha256=row.get('lock_sha256'),
                 queue_commit=row.get('queue_commit'), pyolfsysm_commit=row.get('pyolfsysm_commit'))
        rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in the reads or the list: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no read/<tag>_run.json under {arch}')
    p = Path(out) if out is not None else out_dir() / 'variants.csv'
    df.to_csv(p, index=False)
    return df


WRITEUP_VIEWS = 'writeup_views_all8.csv'
WRITEUP_STAGES = 'writeup_stages_T.csv'


def writeup_names(score: Mapping, score_a2: Optional[Mapping] = None
                  ) -> Tuple[Dict[str, Tuple[str, str]], Dict[str, Tuple[str, str]], List[str]]:
    """The write-up's names (pure on the scores): (the points read on the eight wirings, score.json's `eight` and every
    amendment a2 point of record whose guard over all views was read, each name -> (context, label); amendment a2's
    points of every kind, whose stages on T its score does not keep; the bases '<context>-base' of the contexts of
    both other than one APL, sorted)."""
    eight: Dict[str, Tuple[str, str]] = {}
    for n in (score.get('eight') or {}):
        ctx, lab = str(n).split('-', 1)
        eight[n] = (ctx, lab)
    on_t: Dict[str, Tuple[str, str]] = {}
    for p in (score_a2 or {}).get('points') or []:
        n = point_name(p['context'], p['label'])
        on_t[n] = (p['context'], p['label'])
        if p.get('kind') == 'record' and p.get('guard_base'):
            eight[n] = (p['context'], p['label'])
    bases = sorted({f'{c}-base' for c, _ in list(eight.values()) + list(on_t.values()) if c != BASE})
    return eight, on_t, bases


def part_writeup(log=print) -> Dict[str, pd.DataFrame]:
    """The write-up's tables (no simulation), from the score of record (score.json, score_a2.json): E189's
    `writeup_views` (every view of each megamat stage on the eight wirings against all the flies, the family beside)
    for `writeup_names`' eight-wiring points and their contexts' bases, written to writeup_views_all8.csv; and each
    stage's strength by odor and megamat's stage error (E189's `reading_scores`, the mean over the reading's wirings)
    on T against half b and half a for amendment a2's points and the bases, and on the eight wirings against all the
    flies ('all8') for the eight-wiring points and the bases, beside the family, written to writeup_stages_T.csv (name,
    reading, stage, value)."""
    E189, F0 = _e189(), _e136()
    sc = _read_json(out_dir() / 'score.json')
    if not sc.get('eight'):
        raise RuntimeError('score.json names no point read on the eight wirings: run --part score first')
    a2 = _read_json(out_dir() / 'score_a2.json') or None
    eight, on_t, bases = writeup_names(sc, a2)
    loaders = {n: _variant_loader(c, lab) for n, (c, lab) in {**eight, **on_t}.items()}
    base_loaders = context_base_loaders()
    base_loaders.update(_a2()._context_base_loaders([b[:-len('-base')] for b in bases
                                                     if b[:-len('-base')] in Z_CONTEXTS]))
    loaders.update({b: base_loaders[b] for b in bases})
    rows = []
    with _family_module() as F, F.paths(out=out_dir()):
        for n, ld in loaders.items():
            F.register_variant(n, ld)
        try:
            views = E189.writeup_views(F, list(eight) + bases)
            for rd, ns in (('T_b', [*on_t, *bases]), ('T_a', [*on_t, *bases]), ('all8', [*eight, *bases])):
                _, lv, _ = E189.reading_scores(F, [F0.FAMILY, *ns], rd)
                rows += [dict(name=n, reading=rd, stage=k, value=v) for n, st in lv.items() for k, v in st.items()]
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)
    stages = pd.DataFrame(rows)
    _write_csv(views, WRITEUP_VIEWS)
    _write_csv(stages, WRITEUP_STAGES)
    log(f'E190 {WRITEUP_VIEWS}: {len(views)} rows for {len(eight)} points and {len(bases)} bases; '
        f'{WRITEUP_STAGES}: {len(stages)} rows')
    return dict(views=views, stages=stages)


def piece2_amendment() -> dict:
    """Piece 2's amendment (written over the lock before any read of the fits): the fits' readings of the entry where
    it is silent (PIECE2_OPEN_POINTS), the counted cell's profiles' inputs, the read list's steps of the fits, the fit
    ids and the labels' forms."""
    E184 = _e184()
    return dict(
        id=PIECE2_ID, words=("piece 2: the fits (the step solver, the secant update, the advance, the wall and the "
                             "guarded step), the controls, the transplants, the panels and the score"),
        open_points=list(PIECE2_OPEN_POINTS), counted_cell=counted_cell_inputs(),
        counted_profiles=list(COUNTED_PROFILES), counted_weight={k: list(v) for k, v in COUNTED_WEIGHT.items()},
        fit_steps=FIT_STEP, perm_targets={t: list(E184.PERM_SETS[i]) for i, t in enumerate(PERM_TARGETS)},
        fit_ids="'<cell>' (true, one APL), '<cell>-pA' / '-pB' (odor-permuted flies), '<cell>-x<i>' (without fold i), "
                "'<context>-<cell>' (a context's own fit, by amendment)",
        labels=dict(step="E190f-<fit>-s<k>-<candidate>-x<size>", guarded='E190g-<fit>-x<size>',
                    fold='E190d-<fit>-f<i>-x<size>', draw='E190l-<point without E190f->-d<j>',
                    files="'<label>-<site>' a site with gains"),
        candidates=dict(gain_cell=['ridge', 'free'], counted_cell=['lsq'], perm_fit=['free']),
        gates=dict(step4="each ended true fit's points (of record, the ridge's, the guarded) on T against half b",
                   step5=("the folds of every true fit that falls where fitted; the joint cell's two fits to "
                          "odor-permuted flies once its true fit ends, with their points of record on T; once every "
                          "true fit ended and every point is read on T, at most three points that hold on T (one a "
                          "cell, the largest falls on T against half a) with five label draws each on T and, for a "
                          "cell other than the joint one, its two fits to odor-permuted flies"),
                   step6=PIECE2_OPEN_POINTS[10]['chosen'],
                   step7=("validation2, the mixtures and the APL16 input on the eight wirings for at most two points "
                          "the score names (hold on T and on odors, specific, pass the guard)")),
        time=_now(), host=_host())


A1_OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='local_order', point="the order of a1's local columns in the read list",
         chosen="after step 1 and the entry's probes and bases: L0's 180 (site by site in SITES' order, the glomeruli in "
                "E184's order), then G's with the three sites from APL last (bouton->APL, KC->APL, then APL->bouton, "
                "APL->KC, APL->claw), so that a1's second dropping is the list's tail",
         why="a1's 'if lanes run short, dropped in this order'"),
    dict(id='local_probe_overlap', point="the probed eight's reads on the hemibrain wiring",
         chosen="a local column on the hemibrain wiring and a probe there are the same read (one tag): whichever is "
                "listed first holds it; the probes are read on M1 besides",
         why="a1: 'The site's probed eight are read on M1 too'"),
    dict(id='coupled_build', point="L1 (and couplings 0.3 and 3) through E187's hold",
         chosen="E187's hold_and_run copied with E162's build_units at the coupling's value (E187's build_context pins "
                "coupling 0): the same start, hold, APL-off check, claw reader and potentials",
         why="a1's Requires: 'E162's build_units at coupling 1 through E187's hold'"),
    dict(id='l1_gate', point="what L1's identity gates",
         chosen="the reads in L1, L0p3 and L3 alone; a lane skips them while it is not exact; part I's four gate every "
                "read as before",
         why="a1: 'It gates L1's reads only'"),
    dict(id='budgets', point="the waves' budgets as amended",
         chosen="wave 2 447 (probe, lmap, base), wave 3 732, wave 4 116, wave 5 596, waves 6 and 7 743 (with the "
                "reverse transplants, the coupled reads and G's panel bases), the cap 2,950; part I's five outside",
         why="a1's 'Design, as amended'"),
)


def a1_section(path: Optional[Path] = None) -> str:
    """E190's entry from '*Amendment a1' to its proposal lines (the amendment's text as applied)."""
    t = entry_text(path)
    i = t.index('*Amendment a1')
    j = t.find('\n   - proposed by ', i)
    return t[i:j if j > 0 else len(t)].rstrip() + '\n'


def a1_amendment() -> dict:
    """Amendment a1 (hal 2026-12-17 10:14; planned by a Fable subagent, claude-fable-5-2, spawned from hal 09:56): its
    text and the planner's note (sha256), the contexts and the local cells, the local maps' rule, the reads it lists
    (the 360 local columns and the four bases, in order), L1's identity, the budgets and the cap, its open points."""
    E162 = _e162()
    sec = a1_section()
    rows = local_column_rows() + a1_base_rows()
    check_a1_rows(rows)
    note = H.shared_dir() / A1_NOTE
    return dict(
        id=A1_ID, words=("the local APLs fitted whatever the probes and the transplants say: the joint cell in L0 and in "
                         "G and the counted-profile cell in L0, on maps of their own; L1's points; the reverse "
                         "transplants"),
        text=dict(source=PRIORITIES, text=sec, sha256=_sha_text(sec)),
        planner_note=dict(path=A1_NOTE, sha256=_sha256_file(note) if note.exists() else None),
        contexts={c: dict(base=CONTEXT_BASE[c], words=CONTEXT_WORDS[c], coupling=COUPLED.get(c)) for c in COUPLED},
        local_cells=[dict(cell=c, context=x) for c, x in LOCAL_CELLS],
        local_map=dict(wiring=LOCAL_MAP_WIRING, dose=MAP_DOSE, sites=list(SITES),
                       rule=("a column is one APL's column plus the context's difference: its read in the context "
                             "minus one APL's read on the same wiring, each from its own base, averaged where both "
                             "wirings are read (the probed eight on M1 too); a read that fails its hold keeps one APL's "
                             "column")),
        reads=dict(listed=[{k: r.get(k, '') for k in STEP1_KEYS} for r in rows],
                   n_lmap=sum(r['step'] == 'lmap' for r in rows), n_base=sum(r['step'] == 'base' for r in rows)),
        identity_l1=dict(wiring=IDENTITY_WIRING, against=E162.read_tag('1', 'hemibrain', PANEL, IDENTITY_WIRING),
                         rule="E187's identity_record; it gates the reads in L1, L0p3 and L3 alone"),
        waves={w: dict(d, steps=list(d['steps'])) for w, d in WAVES.items()}, read_cap=READ_CAP,
        open_points=list(A1_OPEN_POINTS), time=_now(), host=_host())


def write_a1_amendment() -> dict:
    """Writes amendment a1 over the committed lock (refused once written, or before piece 2's)."""
    lock = require_lock()
    if f'{AMENDMENT_PREFIX}{A1_ID}' in lock:
        raise RuntimeError('amendment a1 is in the lock already')
    return write_amendment(a1_amendment())


def write_piece2_amendment() -> dict:
    """Writes piece 2's amendment over the committed lock (refused once written)."""
    lock = require_lock()
    if f'{AMENDMENT_PREFIX}{PIECE2_ID}' in lock:
        raise RuntimeError("piece 2's amendment is in the lock already")
    return write_amendment(piece2_amendment())


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'amend-p2', 'amend-a1', 'amend-a2', 'step0', 'identity', 'plan', 'list', 'read',
                             'advance', 'score', 'variants', 'writeup'))
    ap.add_argument('--which', nargs='*', default=list(IDENTITIES), choices=IDENTITIES + (L1_IDENTITY,) + A2_IDENTITIES,
                    help="--part identity: which (L1: amendment a1's fifth, which gates L1's reads alone; Zunits and "
                         "Zhalves: amendment a2's two, which gate a2's reads alone)")
    ap.add_argument('--step0', nargs='*', default=['guard', 'folds', 'cells', 'map'],
                    choices=('guard', 'folds', 'cells', 'map', 'a2'),
                    help="--part step0: which parts (a2: amendment a2's partitions' tables)")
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
    elif a.part == 'amend-p2':
        write_piece2_amendment()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read of the fits)', flush=True)
    elif a.part == 'amend-a1':
        write_a1_amendment()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read of a1)', flush=True)
    elif a.part == 'amend-a2':
        _a2().write_a2_amendment()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read of a2)', flush=True)
    elif a.part == 'step0':
        part_step0(parts=a.step0)
    elif a.part == 'identity':
        rec = part_identity(a.which)
        bad = [k for k in a.which if not (rec.get(k) or {}).get('exact')]
        if bad:
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact for {bad}: "
                             f"{[(rec.get(k) or {}).get('differ') for k in bad]}")
    elif a.part == 'plan':
        with advance_guard():
            part_plan()
    elif a.part == 'list':
        part_list()
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.steps, a.cells, a.reverse, a.reclaim, a.max_rss_gb or None)
    elif a.part == 'advance':
        part_advance()
    elif a.part == 'variants':
        print(f'E190 variants.csv: {len(write_variants())} runs', flush=True)
    elif a.part == 'writeup':
        part_writeup()
    else:
        part_score()


if __name__ == '__main__':
    main()

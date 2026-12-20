#!/usr/bin/env python3
"""E192, the fitted per-glomerulus gains read on the held-out panels, with the gain at the claws along the breadth
weighting (experiment_priorities.md E192; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-20
01:10; moved in by viki 2026-12-20 01:28 under the idle-host rule, inside the line of Tom's ruling of 2026-12-14 11:20;
the planner's full text in the shared directory's notes/E192_idle_host_planner.md). Reads at fixed values named
beforehand: no fit, no search, no input factor, no olfsysm change. Only Pratyush's hemibrain.

Part P reads E190's two megamat-only points, J (the joint point, E190f-joint-s3-free-x0p5, 180 gains at five sites) and
B (the APL->bouton point, E190f-aplbouton-s2-free-x0p5, 36 gains), by the sha256 of their saved profile files, on the
held-out panels (validation2, the mixtures, the APL16 input with APL on and off): at the unrefitted family on the eight
wirings (P1); at the fitted model (E136's A1) on megamat on S and on the panels on the eight wirings (P2); two of E190's
label draws of each point at validation2 and the APL16 input on T (P3). Every read goes through E190's `run_read`
(`point_weights`, `hold_and_run`, which is E184's `hold_and_run_panel` off megamat), unchanged: each read holds its
base's two response counts on that panel.

Part D reads the gain at the claws (olfsysm's `apl_inh_divisive`, E191's D-c) beside linear APL ('base') along the
breadth weighting (E170's exponent k: E161's `weighted` of the counted APL->KC weights at k): at the family with k at 1
and at 0.5 (D1); at the fitted model with k at 0 (D2), both through E191's `hold_and_run_arm` (its start E171's); at the
fitted model's calyx at the additive term 3141 (E174's cell BK_a3141_g1, the rule's PN gain) with k at 2 and at 0 (D3),
built as E174 reads that cell (E136's A1 kwargs at the cell's coordinates) and held through E191's `hold` from E174's
saved megamat read of the cell (`hold_and_run_cell`).

Not as written in the lock of record (its 'stopped'): P2's 48 panel reads at the fitted model. E184's
`hold_and_run_panel` takes its start from E171's `start_of`, whose base A1 starts on megamat only (E171's
BASES['A1'].panels), so the fitted model has no panel path through E184's. Amendment a1 (viki 2026-12-20 02:19; planned
by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-20 02:03; notes/E192_amendment_a1_planner.md) reads
them: each from E136's saved A1 run on its panel and wiring (`fitted_panel_start`), E184's steps from its
`read_targets` line on (`hold_and_run_fitted_panel`, E191's `build_panel('A1', ...)` the build); three identities on P3
('A1validation2', 'A1mixtures', 'A1apl16') gate a1's rows alone (a failure drops them; it is not outcome (z)); a1's 48
rows in read_list_a1.csv, taken only under a lock that holds a1 (a lane at an older commit never sees them); part I
counts 8 and the gated wave 77 (a gate lists whole arms); the lock's open points ruled and five readings changed
(`outcome_letters`, `by_glomerulus`, the guard against the fitted model). A1k0's gated panel reads are named in a1 and
coded only when a gate names such an arm; the cell's stay refused.

Waves (the entry's Design): step 0 (no simulation, `part_step0`); part I (`part_identity`, five reads on P3: the
family's saved validation2, mixtures and APL16 runs through the new path, J against E190's saved megamat read, E174's
cell at 3141 against E174's saved megamat read, each with 0 differing counts; a1's three beside); P1, P2, P3 (136
planned, 88 listed in the lock of record, 136 with a1's 48); D1, D2, D3 (40); the gated reads of part D (at most 80, 77
under a1: S's wirings for at most four arms with their bases, then the panels for at most two, `part_gates`); the score
(`part_score`). The cap: 261 with part I's five (with a1's eight).

Parts (CLI `--part`): lock; amend-a1 (writes a1 to experiments/E192_lock.json only; commit it); copy-lock (the committed
lock to results/.../lock.json, refused unless it is the shared copy amended); step0; identity [--which ...]; plan; list;
read --lane <host>-<n> [--reverse] [--max-rss-gb G] [--waves ...]; score; gates; variants.

Outputs: results/E192_fitted_gains_panels/ (lock.json, read_list.csv, read_list_gated.csv, read_list_a1.csv,
identity_P3.json, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, entries/, step0*.{json,csv},
score*.{json,csv}, gates.json); runs in outputs/E192_fitted_gains_panels/read/ and the archive's
data/model_outputs/E192.../read/ (E134's step-3 layout, with <tag>_factors.parquet and <tag>_boutons.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part lock      # from a clean worktree; commit it
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part amend-a1  # from a clean worktree; commit it
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part copy-lock # once committed
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part step0     # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part identity
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part plan      # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part read --lane <host>-<n> [--reverse] \\
        [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E192_fitted_gains_panels --part score     # no simulation
"""
from __future__ import annotations

import argparse
import contextlib
import gc
import json
import os
import re
import sys
import time
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E190_glomerulus_apl_site_fits as M
from experiments import E191_apl_output_maps as N
from kcq import harness as H

EXPERIMENT = 'E192_fitted_gains_panels'
SCRIPT = 'experiments/E192_fitted_gains_panels.py'
LOCK_COPY = H.HERE / 'experiments' / 'E192_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-20 01:10'
CANONICAL_NAME = ('the fitted per-glomerulus gains read on the held-out panels, with the gain at the claws along the '
                  'breadth weighting')
ENTRY = ("experiment_priorities.md item E192 (planned by " + PLANNER + "; moved in by viki 2026-12-20 01:28 under the "
         "idle-host rule, inside the line of Tom's ruling of 2026-12-14 11:20; verbatim in "
         "notes/E192_idle_host_planner.md, section 3)")
SPEC_NOTE = 'notes/E192_idle_host_planner.md'
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
APL16 = 'apl16'
# the held-out panels in the entry's order of reading (the APL16 input first within each step)
PANELS: Tuple[str, ...] = (APL16, 'validation2', 'mixtures')
DRAW_PANELS: Tuple[str, ...] = (APL16, 'validation2')
IDENTITY_WIRING = 'P3'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0
BAR = M.BAR
SE_TIMES = M.SE_TIMES
S_WIRINGS, T_WIRINGS, ALL_WIRINGS = M.S_WIRINGS, M.T_WIRINGS, M.ALL_WIRINGS

# ---------------------------------------------------------------------------
# part P: the points, their draws and the bases

POINTS: Dict[str, str] = {'J': 'E190f-joint-s3-free-x0p5', 'B': 'E190f-aplbouton-s2-free-x0p5'}
POINT_CELLS: Dict[str, str] = {'J': 'joint', 'B': 'aplbouton'}
POINT_WORDS: Dict[str, str] = {
    'J': "J, E190's joint point (180 gains by glomerulus at five sites; its fit's point of record, the free candidate "
         "at step 3, x0.5)",
    'B': "B, E190's APL->bouton point (36 gains by glomerulus; its fit's point of record, the free candidate at step 2, "
         "x0.5)",
}
# E190's label draws d1 and d2 of each point (E190's gates.json 5_choice)
DRAWS: Dict[str, Tuple[str, str]] = {
    'Jd1': ('J', 'E190l-joint-s3-free-x0p5-d1'), 'Jd2': ('J', 'E190l-joint-s3-free-x0p5-d2'),
    'Bd1': ('B', 'E190l-aplbouton-s2-free-x0p5-d1'), 'Bd2': ('B', 'E190l-aplbouton-s2-free-x0p5-d2'),
}
LABELS: Dict[str, str] = dict(POINTS, **{k: v[1] for k, v in DRAWS.items()})
# the bases: the unrefitted family and the fitted model (E190's contexts; E171's starts)
FAMILY, FITTED = 'F', 'A1'
P_BASES: Tuple[str, ...] = (FAMILY, FITTED)
BASE_WORDS: Dict[str, str] = {FAMILY: M.CONTEXT_WORDS['F'], FITTED: M.CONTEXT_WORDS['A1']}

# ---------------------------------------------------------------------------
# part D: the contexts along the breadth weighting and the arms

LINEAR = N.LINEAR                    # 'base': linear APL
GAIN_ARM = 'D-c'                     # E191's gain at the claws (olfsysm's apl_inh_divisive, E92's 'div' form)
D_ARMS: Tuple[str, ...] = (LINEAR, GAIN_ARM)
CELL = 'BK_a3141_g1'                 # E174's cell: the fitted model's calyx at the additive term 3141, the rule's gain
CELL_START = 'C3141'
# context -> (its start: E171's base or E174's cell, the breadth exponent k, its wave)
D_CONTEXTS: Dict[str, dict] = {
    'Fk1': dict(start=FAMILY, exponent=1.0, wave='D1'),
    'Fk0p5': dict(start=FAMILY, exponent=0.5, wave='D1'),
    'A1k0': dict(start=FITTED, exponent=0.0, wave='D2'),
    'C3141k2': dict(start=CELL_START, exponent=2.0, wave='D3'),
    'C3141k0': dict(start=CELL_START, exponent=0.0, wave='D3'),
}
D_CONTEXT_WORDS: Dict[str, str] = {
    'Fk1': "the unrefitted family with APL's breadth weighting at exponent 1 (the family's 2)",
    'Fk0p5': "the unrefitted family with APL's breadth weighting at exponent 0.5",
    'A1k0': "the fitted model (E136's A1, E171's start) without APL's breadth weighting (exponent 0)",
    'C3141k2': ("the fitted model's calyx at the PN normalization's additive term 3141 and the rule's PN gain (E174's "
                "cell BK_a3141_g1), APL's breadth weighting at the family's exponent 2"),
    'C3141k0': "E174's cell BK_a3141_g1 without APL's breadth weighting (exponent 0)",
}
ARM_WORDS: Dict[str, str] = {LINEAR: 'linear APL', GAIN_ARM: N.MAP_WORDS['D'] + ', at the claws'}
FAMILY_EXP = 2.0

# ---------------------------------------------------------------------------
# the waves and their budgets (the entry's Design); part I's five beside

WAVES: Dict[str, dict] = {
    'P1': dict(words='J and B at the family: three panels on eight wirings', budget=48),
    'P2': dict(words='J and B at the fitted model: megamat on S, three panels on eight wirings', budget=56),
    'P3': dict(words='draws d1 and d2 of each point at validation2 and the APL16 input, on T', budget=32),
    'D1': dict(words='the family at exponents 1 and 0.5, linear and with the gain, on T', budget=16),
    'D2': dict(words='the fitted model at exponent 0, linear and with the gain, on T', budget=8),
    'D3': dict(words="the fitted model's calyx at 3141, exponents 2 and 0, linear and with the gain, on T", budget=16),
    'gated': dict(words="part D: S's wirings for at most four arms with their bases (32); the panels for at most two "
                        "(48)", budget=80),
}
N_IDENTITY_READS = 5
BUDGET = 261
READ_CAP = BUDGET - N_IDENTITY_READS
GATE_BUDGETS: Dict[str, int] = {'other_wirings': 32, 'panels': 48}
GATE_MAX_ARMS: Dict[str, int] = {'other_wirings': 4, 'panels': 2}
GATED = 'gated'
LIST_COLUMNS: Tuple[str, ...] = ('order', 'tag', 'wave', 'kind', 'point', 'base', 'context', 'label', 'arm', 'panel',
                                 'wiring', 'profiles', 'listed', 'listed_host', 'listed_commit', 'gate')
# planned rows that are not listed, and why (the entry cannot be implemented as written there)
STOPPED: Dict[str, str] = {
    'P2_panels': ("P2's panel reads at the fitted model (48: J and B on validation2, the mixtures and the APL16 input "
                  "on the eight wirings). The entry's hold is E184's panel path, whose start is E171's start_of; E171's "
                  "base A1 starts on megamat only (BASES['A1'].panels == ('megamat',); its source reads megamat's runs "
                  "whatever the panel), so E184's hold_and_run_panel refuses A1 on every held-out panel. E136's saved "
                  "A1 panel runs (A1_<panel>_<wiring>, the eight wirings, the three panels) are on hand. Not listed; "
                  "a planner names the path (e.g. E184's steps from E136's saved A1 panel runs) by amendment."),
}

# ---------------------------------------------------------------------------
# amendment a1 (viki 2026-12-20 02:19; planned by A1_PLANNER, notes/E192_amendment_a1_planner.md): P2's 48 panel reads
# at the fitted model, each from E136's saved A1 run on its panel and wiring (`hold_and_run_fitted_panel`); three
# identities on P3 that gate a1's rows alone; the rows in read_list_a1.csv; part I 8 reads and the gated wave 77 (the
# budget stays 261); the lock's open points ruled and five readings changed. Every constant of the lock of record stays.

A1_ID = 'a1'
A1_KEY = f'{M.AMENDMENT_PREFIX}{A1_ID}'
A1_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-20 02:03'
A1_NOTE = 'notes/E192_amendment_a1_planner.md'
A1_STOPPED = 'P2_panels'
A1_IDENTITIES: Tuple[str, ...] = ('A1validation2', 'A1mixtures', 'A1apl16')
A1_N_IDENTITY_READS = N_IDENTITY_READS + len(A1_IDENTITIES)            # part I's eight
A1_GATED_BUDGET = 77
A1_BUDGETS: Dict[str, int] = dict({w: int(d['budget']) for w, d in WAVES.items()}, **{GATED: A1_GATED_BUDGET})
A1_READ_CAP = BUDGET - A1_N_IDENTITY_READS                             # 253 listed, 261 with part I's eight
# 'by glomerulus on other odors' under a1: the point beats both draws on both keys; (e) reads validation2
A1_BY_GLOMERULUS_KEYS: Tuple[Tuple[str, str, str], ...] = (('validation2', 'validation2', 'on'),
                                                            ('apl16', 'apl16', 'on'))
A1_E_KEY: Tuple[str, str, str] = ('validation2', 'validation2', 'on')
A1K0_REFUSED = 'path named in a1, coded when a gate names it'
A1_PATH: Tuple[dict, ...] = (
    dict(step='start', what=("the fitted model's saved read on that panel and wiring: its APL-on parameters and its "
                             "two response counts"), whose="E136's A1_<panel>_<wiring>, named in the lock"),
    dict(step='model',
         what="the fitted model on the panel's input at the start's parameters, with its PN stage on that input",
         whose="E134's `build_family` with E171's `base_kws('A1', wiring, panel)`, as E184 builds it"),
    dict(step='weights', what="the point's profiles on the fitted model's four APL weight arrays, set in place",
         whose="E190's `point_weights` in context A1, unchanged"),
    dict(step='hold', what="the start run's two response counts: the threshold with APL off, then the tied APL scales",
         whose="E161's `hold_arm`, the lock's form and brackets"),
    dict(step='run', what="APL on and off with every stage saved, equal to the hold's outputs",
         whose="E134's `run_stages`"),
)
A1_PATH_RULES: Tuple[str, ...] = (
    "Only the start differs from E184's panel path. Every other step is that function's (`hold_and_run_fitted_panel`: "
    "E184's `hold_and_run_panel` from its `read_targets` line on; E191's `build_panel('A1', ...)` the build).",
    "A start is refused unless the saved run's arm, panel and wiring are the read's, and its coordinates are the "
    "fitted ones that `base_kws` reads now (E136's `fitted_z('A1')`; `fitted_panel_start`).",
    "The hold is the entry's: each read holds its base's two response counts on that panel. A hold that ends at a "
    "bound gives no class.",
)
A1_CLASSES: Dict[str, str] = {
    'pair': 'a point at a base: J and B, each at the family and at the fitted model',
    'at_the_fitted_model': ("'pays', 'keeps the panels' and 'carries' at the fitted model: the pair's 24 panel reads "
                            "against the fitted model's saved run on the same panel and wiring; the bars are the "
                            "entry's, with the four bands on each APL16 read"),
    'adds_to_the_fitted_model_and_keeps_its_panels': (
        "megamat on the eight wirings below the fitted model's by more than the bar, no megamat stage worse beyond its "
        "spread (on strength and over all views), and no panel paying; megamat is P2's 8 reads on S and E190's saved "
        "reads on T"),
    'letters_a_b_c': "(a), (b) and (c) read all four pairs (the family's two alone if a1's identities fail)",
    'letter_d': "(d) compares a point's panel class at the two bases",
    'beside_a_b': ("under (a) or (b) the score gives the pair's megamat class beside: 'improves by rule 3' at the "
                   "family, 'adds to the fitted model and keeps its panels' at the fitted model"),
}
A1_READINGS: Dict[str, str] = {
    'by_glomerulus': ("'by glomerulus on other odors' needs both panels: the point beats both draws on validation2 and "
                      "on the APL16 somata with APL on, each by more than 0.020 and twice the standard error; APL off "
                      "beside"),
    'e': "(e) reads validation2: it turns where a point fails to beat one of its draws there, outside a near-tie",
    'b': "(b) is a pair that keeps the panels firmly and does not carry firmly",
    'near_tie': ("a near-tie turns no letter, from (a) to (i); if it leaves none of (a), (b), (c), the score gives no "
                 "first letter and names the near-ties; the gates read the classes as they are"),
    'guard_at_the_fitted_model': (
        "for a fitted-model pair, and for part D's arms at the fitted model and at the cell, 'inside the guard' and "
        "'holds' read E139's class with the fitted model in the family's place, on strength and over all views; the "
        "gate to the panels keeps the lock's rule"),
    'open_panel_reads': "no first letter while a listed panel read of part P is open",
    'd': "(d) turns only where the two classes differ and neither rests on a near-tie",
    'pairs_named': "a pair with no class, or one that neither pays nor keeps, is named beside",
}
A1_PART_D: Tuple[str, ...] = (
    "At the fitted model without the breadth weighting (D2's context): the same start and build, with E191's arm, "
    "hold and claw reader. A gain arm's base on a panel is the linear read at exponent 0 from the same start. A linear "
    "arm's base is the fitted model's saved run.",
    "One identity on that gate, counted in its reads: the fitted model's own weights with linear APL return the saved "
    "APL16 run on P3.",
    "Coded only if a gate names such an arm. Until then the gate refuses it and says so ('" + A1K0_REFUSED + "').",
    "At the cell at 3141 the panel reads stay refused. E174 saved that cell on megamat only, so no start exists. An "
    "arm of the cell that passes the guard is named 'panels not read', and its panels come by a further amendment.",
)
A1_STEP0: str = ("Step 0 stands as read: 'the curve rises' is false for both points under the lock's one shuffle (J "
                 "0.449 at 16 training odors and 0.327 at 9; B -1.75 at 16), and a1 changes nothing in it; the level "
                 "is not the simulated one (at 13 training odors 0.60 and 0.96, E190's simulated folds -0.04 and "
                 "-0.34)")
# the lock's open points as ruled in a1 (the planner's section 3, verbatim)
A1_OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='order', ruling='confirmed',
         reading="a1's rows follow: its three identities, then the 48 in the entry's order"),
    dict(id='p2_panels', ruling='replaced',
         reading="a1's path: E184's steps from E136's saved A1 run on that panel, three identities on P3"),
    dict(id='cell_identity', ruling='confirmed',
         reading="C3141 gates D3 alone; a failure drops D3 and is not (z). It was exact at 02:09, so D3 is read"),
    dict(id='cell_path', ruling='confirmed',
         reading="as chosen; the identity returned E174's saved read with 0 differing counts"),
    dict(id='lies_under', ruling='confirmed for the gate',
         reading="letter (i) turns only outside a near-tie on both halves (changes (i))"),
    dict(id='one_choice', ruling='confirmed',
         reading="the five gain arms as one choice, each against its own context's linear base"),
    dict(id='by_glomerulus', ruling='replaced',
         reading=("the bar 0.020 with twice the standard error stays; the class needs validation2 and the APL16 somata "
                  "with APL on, both; APL off beside; (e) reads validation2 (changes the class and (e))")),
    dict(id='curve', ruling='confirmed',
         reading=("one shuffle, seed 192, as computed before a1; (f) stays false for J and B; no further shuffle is "
                  "read")),
    dict(id='panel_class_d', ruling='replaced in part',
         reading="(d) turns only where the two classes differ and neither rests on a near-tie (changes (d))"),
    dict(id='adds_fitted_d', ruling='confirmed', reading="E184's rule against the fitted model's own runs on T"),
    dict(id='letter_pairs', ruling='replaced in part',
         reading=("all four pairs once P2's panels are read; (b) is \"keeps firmly, does not carry firmly\"; no first "
                  "letter while a listed panel read of part P is open; a pair with no class, or one that neither pays "
                  "nor keeps, is named beside (changes (b))")),
    dict(id='near_tie_letters', ruling='confirmed and widened',
         reading=("it holds for every letter from (a) to (i); with none of (a), (b), (c) left, no first letter is "
                  "given and the near-ties are named")),
    dict(id='rule_3_and_fitted', ruling='confirmed as the lock words it',
         reading=("the views count at the fitted model too, which the code does not yet do; the same guard reads (h) "
                  "\"inside the guard\" and (i) \"holds\" (changes those clauses)")),
    dict(id='gated_s_bases', ruling='confirmed',
         reading="as chosen; the note says the fitted model's S runs are its fit's own wirings"),
)
A1_STATEMENTS: Tuple[str, ...] = (
    "a1's 48 rows are the lock's stopped rows ('" + A1_STOPPED + "') with their tags, in the entry's order (the APL16 "
    "input, validation2, the mixtures; J then B; S then T), in read_list_a1.csv; read_list, append_reads, "
    "check_listed, row_ready, part_plan and part_list take them only under a lock that holds amendment a1, so a lane "
    "at an older commit never sees them.",
    "Each a1 read is E190's run_read of its row in context A1 (`point_weights`, unchanged) through "
    "`hold_and_run_fitted_panel`; saved in this experiment's folders.",
    "a1's reads wait on part I, a1 in the committed lock, and a1's three identities exact; a failed one drops them "
    "(the score says so) and is not outcome (z): no other read uses this path. The letters then read the family's "
    "pairs alone.",
    "The budget stays 261: part I 8 (5 + a1's 3), P1, P3 and part D 120, P2 56 (megamat on S 8, the panels 48), the "
    "gated wave 77 (each gate keeps its limit, 32 and 48; an arm is listed whole with its base; one that would pass 77 "
    "is not listed and is named).",
)


def has_a1(lock: Optional[Mapping]) -> bool:
    """Whether a lock holds amendment a1."""
    return bool(lock) and A1_KEY in lock


def _lock_now(lock: Optional[Mapping] = None) -> Mapping:
    """`lock`, else experiments/E192_lock.json as it stands (not checked; {} if there is none)."""
    if lock is not None:
        return lock
    try:
        return json.loads(LOCK_COPY.read_text())
    except (FileNotFoundError, ValueError):
        return {}


def limits(lock: Optional[Mapping]) -> Tuple[int, Dict[str, int]]:
    """The cap and the waves' budgets under a lock: a1's (A1_READ_CAP; A1_BUDGETS, the gated wave 77) once it holds a1,
    else the lock of record's (READ_CAP; WAVES)."""
    if has_a1(lock):
        return A1_READ_CAP, dict(A1_BUDGETS)
    return READ_CAP, {w: int(d['budget']) for w, d in WAVES.items()}


def is_a1_row(row: Mapping) -> bool:
    """Whether a row is one of a1's: part P at the fitted model off megamat (P2's panel reads)."""
    return (str(row.get('wave', '')) != GATED and str(row.get('context', '')) == FITTED
            and str(row.get('panel', '')) not in ('', PANEL))

# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E192_fitted_gains_panels/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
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
    if 'local' in DIRS:
        return [local_dir('read')]
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def identity_path(wiring: str = IDENTITY_WIRING) -> Path:
    return out_dir() / f'identity_{wiring}.json'


fresh = M.fresh
_host, _now, _js, _write_json, _read_json = M._host, M._now, M._js, M._write_json, M._read_json
_sha256_file, _sha_text, _commits, rss_gb = M._sha256_file, M._sha_text, M._commits, M.rss_gb


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    """`name` in out_dir() (written through a temporary file; dicts and lists as JSON)."""
    p = out_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    flat = df.copy()
    for c in flat.columns:
        if flat[c].map(lambda x: isinstance(x, (dict, list, tuple))).any():
            flat[c] = flat[c].map(lambda x: json.dumps(_js(x)) if isinstance(x, (dict, list, tuple)) else x)
    flat.to_csv(tmp, index=False)
    os.replace(tmp, p)
    return p


# ---------------------------------------------------------------------------
# names

def read_tag(context: str, label: str, panel: str, wiring: str) -> str:
    """'<context>-<label>_<panel>_<wiring>': part P E190's form ('F-E190f-joint-s3-free-x0p5_apl16_P3'), part D E191's
    ('Fk1-D-c_megamat_P3', 'C3141k0-base_megamat_M2')."""
    if context in P_BASES:
        if label not in LABELS.values():
            raise ValueError(f'{label=}: not a point or draw of part P')
    elif context in D_CONTEXTS:
        if label not in D_ARMS:
            raise ValueError(f'{label=}: not an arm of part D')
    else:
        raise ValueError(f'{context=}')
    if panel not in (PANEL,) + PANELS or wiring not in ALL_WIRINGS:
        raise ValueError(f'{panel=} {wiring=}')
    return f'{context}-{label}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str, str]:
    """(context, label, panel, wiring) of a read tag."""
    head, panel, wiring = str(tag).rsplit('_', 2)
    context, label = head.split('-', 1)
    if read_tag(context, label, panel, wiring) != tag:
        raise ValueError(f'{tag=}')
    return context, label, panel, wiring


def point_key(label: str) -> str:
    """'J', 'B', 'Jd1', ... of an E190 label."""
    for k, v in LABELS.items():
        if v == label:
            return k
    raise ValueError(f'{label=}')


# ---------------------------------------------------------------------------
# the profiles (E190's files, by their sha256)

def e190_profiles(label: str) -> Dict[str, Tuple[str, str]]:
    """A point's or draw's profiles as E190's read list holds them ({site: (file name, sha256)}), the same in every
    listed read of the label, each file's sha256 checked on hand (RuntimeError otherwise)."""
    rl = M.read_list()
    hit = rl[rl['label'].astype(str) == label] if len(rl) else rl
    if not len(hit):
        raise RuntimeError(f"{label} is not in E190's read list")
    got = {json.dumps(json.loads(str(p) or '{}'), sort_keys=True) for p in hit['profiles']}
    if len(got) != 1:
        raise RuntimeError(f"{label}: E190's read list holds it with {len(got)} sets of profiles")
    prof = {s: (str(v[0]), str(v[1])) for s, v in json.loads(next(iter(got))).items()}
    if not prof:
        raise RuntimeError(f'{label}: no profile file')
    for s, (nm, sha) in prof.items():
        p = M.profiles_dir() / f'{nm}.csv'
        if not p.exists() or _sha256_file(p) != sha:
            raise RuntimeError(f"E190's profiles/{nm}.csv is not its read list's (sha256 {sha[:8]}...)")
    return prof


def profiles_json(prof: Mapping[str, Sequence[str]]) -> str:
    """E190's read list's 'profiles' text of a label's profiles (E190's `profiles_json`: SITES' order)."""
    return M.profiles_json({s: tuple(v) for s, v in prof.items()})


def profiles_record() -> Dict[str, dict]:
    """The lock's record of part P's labels: per key (J, B, Jd1, ...) its E190 label, cell, profiles (site -> [file,
    sha256]), and, for a draw, its point and E190's seed and correlation (gates.json 5_choice)."""
    gates = _read_json(M.gates_path())
    chosen = {c['label']: c for c in (gates.get('5_choice') or {}).get('chosen') or []}
    out = {}
    for k, lab in LABELS.items():
        point = k if k in POINTS else DRAWS[k][0]
        rec = dict(label=lab, point=point, cell=POINT_CELLS[point],
                   profiles={s: list(v) for s, v in e190_profiles(lab).items()})
        if k in DRAWS:
            c = chosen.get(POINTS[point])
            d = next((x for x in (c or {}).get('draws') or [] if x['label'] == lab), None)
            if d is None:
                raise RuntimeError(f"{lab}: not one of E190's draws of {POINTS[point]} (gates.json 5_choice)")
            rec.update(seed=int(d['seed']), r=float(d['r']))
        out[k] = rec
    return out


# ---------------------------------------------------------------------------
# the planned reads

def _row(wave: str, kind: str, point: str, base: str, context: str, label: str, panel: str, wiring: str,
         profiles: str = '', arm: str = '') -> dict:
    return dict(tag=read_tag(context, label, panel, wiring), wave=wave, kind=kind, point=point, base=base,
                context=context, label=label, arm=arm, panel=panel, wiring=wiring, profiles=profiles)


def planned_rows(profiles: Optional[Mapping[str, Mapping]] = None) -> List[dict]:
    """Every planned read of parts P and D (no gated read), in the entry's order with the APL16 input first within each
    step, each with 'stopped' (the key of STOPPED, or ''): P1 (the panels, the points, the eight wirings); P2 (megamat on
    S, then the panels on the eight wirings, stopped); P3 (the two panels, the four draws, T); D1, D2, D3 (the contexts,
    linear then the gain, T). 176 reads, 128 of them not stopped. `profiles` (key -> record with 'profiles', the lock's
    `profiles_record`) gives part P's files; E190's read list by default."""
    prof = profiles_record() if profiles is None else profiles
    pj = {k: profiles_json(prof[k]['profiles']) for k in LABELS}
    rows: List[dict] = []
    for panel in PANELS:
        for p in POINTS:
            rows += [_row('P1', 'point', p, FAMILY, FAMILY, POINTS[p], panel, w, pj[p]) for w in ALL_WIRINGS]
    for p in POINTS:
        rows += [_row('P2', 'point', p, FITTED, FITTED, POINTS[p], PANEL, w, pj[p]) for w in S_WIRINGS]
    for panel in PANELS:
        for p in POINTS:
            rows += [dict(_row('P2', 'point', p, FITTED, FITTED, POINTS[p], panel, w, pj[p]), stopped='P2_panels')
                     for w in ALL_WIRINGS]
    for panel in DRAW_PANELS:
        for d, (p, lab) in DRAWS.items():
            rows += [_row('P3', 'draw', d, FAMILY, FAMILY, lab, panel, w, pj[d]) for w in T_WIRINGS]
    for ctx, c in D_CONTEXTS.items():
        for arm in D_ARMS:
            rows += [_row(c['wave'], 'arm', ctx, c['start'], ctx, arm, PANEL, w, arm=arm) for w in T_WIRINGS]
    order = {w: i for i, w in enumerate(WAVES)}
    rows.sort(key=lambda r: order[r['wave']])        # stable: each wave in its own order
    for r in rows:
        r.setdefault('stopped', '')
    return rows


def listed_rows(profiles: Optional[Mapping[str, Mapping]] = None) -> List[dict]:
    """The planned rows that are not stopped (the plan lists them)."""
    return [r for r in planned_rows(profiles) if not r.get('stopped')]


# ---------------------------------------------------------------------------
# part D's weights and paths

def d_weights(context: str, wiring: str):
    """A part D read's four unscaled weights: its start's base weights (E183's `base_weights`: the family's for F, the
    fitted model's for A1 and for E174's cell, whose calyx is A1's) with APL->KC at the context's breadth exponent (E170's
    freeing: E161's `weighted` of E83's counted APL->KC weights by the family's breadth at k). Returns (weights, base
    weights, W, record)."""
    from experiments import E83_cross_wiring_fit as E83
    E161, E183 = M._e161(), M._e183()
    c = D_CONTEXTS[context]
    base = FITTED if c['start'] == CELL_START else c['start']
    bw, W = E183.base_weights(base, wiring)
    Pp = E83.wiring_parts(wiring)
    w0 = Pp['wnorm']['wAPLKC']
    wa = E161.weighted(w0, Pp['breadth'], float(c['exponent']))
    w = {k: bw[k] for k in E183.CELLS}
    w['wAPLKC_unscaled'] = wa
    a, b = wa.to_numpy(dtype=float), w0.to_numpy(dtype=float)
    ok = b > 0
    f = a[ok] / b[ok]
    same = bool(np.array_equal(a, bw['wAPLKC_unscaled'].to_numpy(dtype=float)))
    rec = dict(context=context, start=c['start'], weights_of=base, exponent=float(c['exponent']),
               wAPLKC_sha256=E183._sha(wa.to_numpy()), base_wAPLKC_sha256=E183._sha(bw['wAPLKC_unscaled'].to_numpy()),
               same_as_base=same, breadth_span=float(f.max() / f.min()) if len(f) and f.min() > 0 else None,
               parts=[], cells=[] if same else ['wAPLKC_unscaled'])
    return w, bw, W, rec


def cell_start(wiring: str):
    """E174's saved megamat read of the cell at 3141 on a wiring: (its APL-on parameters, the run)."""
    from experiments import E174_pn_gain_ladder as E174
    from kcq import stage_readings as R
    dirs = E174.read_dirs()
    fresh(*dirs)
    run = R.load_step3_run(E174.read_tag(E174.Read(CELL, PANEL, wiring)), dirs=dirs)
    return {k: float(v) for k, v in run.info['params'].items()}, run


def cell_kws(wiring: str, panel: str = PANEL) -> dict:
    """The cell's model kwargs beside the family's, as E174 reads the cell (E136's `read_at` of A1 at the cell's
    coordinates): A1's arm kwargs and E136's `a1_kws` at the cell's coordinates (E174's `Cell.z`: pn_inhadd 3141,
    pn_inhsc E77's `inhsc_for(3141)` x1), E171's `base_kws` with the cell's coordinates in the fitted ones' place
    (A1 in its 'search' mode, RuntimeError otherwise)."""
    from experiments import E134_population_baseline as B
    from experiments import E174_pn_gain_ladder as E174
    with M._family_module() as F:
        mode = F.require_e135()['mode']
        if mode != 'search':
            raise RuntimeError(f"E135's verdict puts A1 in mode {mode!r}: E174's cell was read in mode 'search'")
        orn = B.panel_input(panel)
        return dict(F.arm_kws(FITTED), **F.a1_kws(wiring, panel, orn, E174.CELLS[CELL].z()))


def build_cell(wiring: str, params: Mapping[str, float], weights: Mapping[str, pd.Series]):
    """The cell's model on megamat at `params` (E134's `build_family` with `cell_kws`), its four unscaled APL weights
    set in place as E183's `build_with` sets them (with each array's sha256 and the build's own before)."""
    from experiments import E134_population_baseline as B
    E183 = M._e183()
    kws = cell_kws(wiring, PANEL)
    built = B.build_family(wiring, PANEL, dict(params), extra_kws=kws)
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    shas, before = {}, {}
    for name in E183.CELLS:
        w = weights[name]
        c = cells[name].cell_contents
        if c.size != len(w):
            raise RuntimeError(f'{name}: {c.size} weights in the simulator, {len(w)} given')
        before[name] = E183._sha(c.ravel())
        c[...] = np.asarray(w.to_numpy(dtype=float)).reshape(c.shape)
        shas[name] = E183._sha(w.to_numpy())
    built.info.update(base=CELL_START, cell=CELL, cell_kws={k: (float(v) if isinstance(v, (int, float)) else str(v))
                                                             for k, v in kws.items()},
                      e183_weights_sha256=shas, e183_built_weights_sha256=before)
    return built


def hold_and_run_cell(wiring: str, arm: str, weights: Mapping[str, pd.Series], label: str) -> dict:
    """A read at E174's cell: `build_cell` from the cell's saved megamat read's parameters (`cell_start`), the arm set
    (E191's `apply_arm`), both response counts of that read held (E191's `hold`, the gain's wider bracket for D-c),
    both conditions run with every stage saved and the claws read as E191 reads them under one APL
    (`one_apl_reader`), which must give the hold's outputs exactly. Returns E191's dict."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161 = M._e161()
    t0 = time.time()
    with M._family_module() as F:
        rlock = R.require_lock()
        p0, start = cell_start(wiring)
        orn = B.panel_input(PANEL)
        read_targets = F.read_targets(wiring, PANEL, orn.shape[1], rlock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built = build_cell(wiring, p0, weights)
    form = N.apply_arm(built, arm)
    mp, _, _ = built.vars()
    reader = N.one_apl_reader(arm, mp)
    hd = N.hold(built, p0, targets[:2], size, label, arm != LINEAR and N.is_gain(arm))
    if int(hd['on'][0].size) != size:
        raise RuntimeError(f"{label}: {hd['on'][0].size} entries, the saved run {size}")
    p, poff = dict(hd['params']), dict(hd['params_off'])
    out = B.run_stages(B.Point(PANEL, 'held', wiring), built, p, poff, claw_reader=reader)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hd[c][1]) or B._differ(out[c]['responses'], hd[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    N.check_form(built, form)
    _, rv, _ = built.vars()
    return dict(out=out, hold=hd, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(), build=None,
                apl_off=None, potentials=None, form=form, seconds=round(time.time() - t0, 1),
                peak_rss_gb=M._e187()._peak_rss_gb())


def fitted_panel_start(wiring: str, panel: str):
    """Amendment a1's start of a read at the fitted model off megamat: E136's saved read A1_<panel>_<wiring> (E136's
    `load_read` inside E139's measure, `M._family_module()`), as (its APL-on parameters, the run). Refused unless the
    run is on hand (FileNotFoundError), its arm, panel and wiring are the read's, and its coordinates are E136's
    `fitted_z('A1')`, the ones E171's `base_kws` reads now (RuntimeError)."""
    if panel not in PANELS or wiring not in ALL_WIRINGS:
        raise ValueError(f'{panel=} {wiring=}: a1 starts the fitted model on the held-out panels only')
    with M._family_module() as F:
        run = F.load_read(F.ReadPoint(FITTED, panel, wiring, None))
        if run is None:
            raise FileNotFoundError(f"E136's saved read {FITTED}_{panel}_{wiring} is not on hand")
        z = {k: float(v) for k, v in F.fitted_z(FITTED).items()}
    info = run.info or {}
    got = (str(info.get('arm')), str(info.get('panel')), str(info.get('wiring')))
    if got != (FITTED, panel, wiring):
        raise RuntimeError(f"{FITTED}_{panel}_{wiring}: the saved run is arm {got[0]}, panel {got[1]}, wiring {got[2]}")
    zr = {k: float(v) for k, v in (info.get('z') or {}).items()}
    if zr != z:
        raise RuntimeError(f"{FITTED}_{panel}_{wiring}: the saved run's coordinates {zr} are not the fitted ones {z}")
    return {k: float(v) for k, v in info['params'].items()}, run


def hold_and_run_fitted_panel(wiring: str, panel: str, weights: Mapping[str, pd.Series], label: str) -> dict:
    """Amendment a1's read at the fitted model off megamat: E184's `hold_and_run_panel` from its `read_targets` line on,
    with `fitted_panel_start` as the start (E136's saved A1 run on the panel and wiring) and E191's `build_panel('A1',
    ...)` as the build (E134's `build_family` with E171's `base_kws('A1', wiring, panel)`, the four unscaled APL weights
    set in place); both rates held at the start run's own counts (E161's `hold_arm`), both conditions run with every
    stage saved, which must give the hold's outputs exactly. Returns E190's `hold_and_run` dict."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    if panel == PANEL:
        raise ValueError(f"{label}: megamat at the fitted model is E183's path (E190's hold_and_run)")
    E161, E183 = M._e161(), M._e183()
    t0 = time.time()
    with M._family_module() as F:
        lock = R.require_lock()
        p0, start = fitted_panel_start(wiring, panel)
        orn = B.panel_input(panel)
        read_targets = F.read_targets(wiring, panel, orn.shape[1], lock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built = N.build_panel(FITTED, wiring, panel, p0, weights)
    hold = E161.hold_arm(built, p0, targets[:2], size, label=label)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    _, rv, _ = built.vars()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(),
                seconds=round(time.time() - t0, 1), peak_rss_gb=E183._peak_rss_gb(), build=None, apl_off=None,
                potentials=None)


def d_path(context: str, panel: str) -> str:
    """A part D read's path: 'arm' (E191's `hold_and_run_arm`: the family on any panel E171 starts it on, the fitted
    model on megamat), 'cell' (`hold_and_run_cell`, megamat), or NotImplementedError where there is none (the fitted
    model and the cell off megamat: the gate's panels, which the score names)."""
    start = D_CONTEXTS[context]['start']
    if panel == PANEL:
        return 'cell' if start == CELL_START else 'arm'
    if start == FAMILY:
        return 'arm'
    why = ('E171 starts A1 on megamat only' if start == FITTED else
           'E174 read the cell on panels only for its named cells')
    raise NotImplementedError(f'{context} on {panel}: no panel path ({why})')


def run_read(row: Mapping) -> dict:
    """One listed read without claiming or saving: part P E190's `run_read` (its profiles from E190's files by their
    sha256, `point_weights`, `hold_and_run`; the fitted model off megamat a1's `hold_and_run_fitted_panel`); part D its
    weights (`d_weights`) through E191's `hold_and_run_arm` (the family and the fitted model) or `hold_and_run_cell`
    (the cell at 3141). Adds 'weights', 'base_weights', 'W', 'factor_record'."""
    ctx, wiring, panel, tag = str(row['context']), str(row['wiring']), str(row['panel']), str(row['tag'])
    label = f'E192 {tag}'
    if ctx in P_BASES:
        profs = M.row_profiles(row)
        w, bw, W, rec = M.point_weights(ctx, wiring, profs)
        if ctx == FITTED and panel != PANEL:
            rr = hold_and_run_fitted_panel(wiring, panel, w, label)
        else:
            rr = M.hold_and_run(ctx, wiring, panel, w, W, label)
    else:
        arm = str(row['label'])
        w, bw, W, rec = d_weights(ctx, wiring)
        if d_path(ctx, panel) == 'cell':
            rr = hold_and_run_cell(wiring, arm, w, label)
        else:
            rr = N.hold_and_run_arm(D_CONTEXTS[ctx]['start'], wiring, panel, arm, w, W, label)
    rr.update(weights=w, base_weights=bw, W=W, factor_record=rec)
    return rr


# ---------------------------------------------------------------------------
# the read list, the reads and the lanes

READ_LIST = 'read_list.csv'
READ_LIST_GATED = 'read_list_gated.csv'
READ_LIST_A1 = 'read_list_a1.csv'


def _read_list_file(name: str) -> pd.DataFrame:
    p = out_dir() / name
    if not p.exists():
        return pd.DataFrame(columns=list(LIST_COLUMNS))
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    df['order'] = df['order'].astype(int)
    return df


def read_list(lock: Optional[Mapping] = None) -> pd.DataFrame:
    """read_list.csv, read_list_gated.csv and, under a lock that holds amendment a1 (`lock`, else the lock copy as it
    stands), a1's read_list_a1.csv after them (the folder made `fresh` first), every column as text but 'order'. The
    gated reads (E191's form) and a1's are kept in files of their own, so a lane at an older commit, which reads the
    first two alone, never takes one of a1's."""
    fresh(out_dir())
    parts = [_read_list_file(READ_LIST), _read_list_file(READ_LIST_GATED)]
    if has_a1(_lock_now(lock)):
        parts.append(_read_list_file(READ_LIST_A1))
    got = [p for p in parts if len(p)]
    if not got:
        return parts[0]
    return pd.concat(got, ignore_index=True) if len(got) > 1 else got[0]


def _list_file_of(row: Mapping) -> str:
    """The read list file a row is kept in: a gated row read_list_gated.csv, an a1 row read_list_a1.csv, the others
    read_list.csv."""
    return READ_LIST_GATED if str(row.get('wave')) == GATED else READ_LIST_A1 if is_a1_row(row) else READ_LIST


def append_reads(rows: Sequence[dict], cap: Optional[int] = None, budgets: Optional[Mapping[str, int]] = None,
                 lock: Optional[Mapping] = None) -> pd.DataFrame:
    """Adds rows to the read list after the last (a gated row to read_list_gated.csv, an a1 row to read_list_a1.csv; a
    tag listed before kept as it is), refusing past the cap or a wave's budget over every file (`limits` of `lock`, else
    of the lock copy as it stands, where `cap` and `budgets` are not given), any stopped row, and an a1 row under a lock
    without amendment a1. Returns the list (every file the lock reads)."""
    lk = _lock_now(lock)
    dcap, dbud = limits(lk)
    cap = dcap if cap is None else int(cap)
    budgets = dbud if budgets is None else dict(budgets)
    old = read_list(lk)
    have = set(old['tag']) if len(old) else set()
    new, seen = [], set()
    for r in rows:
        if r.get('stopped'):
            raise RuntimeError(f"{r['tag']}: a stopped read ({r['stopped']}) is not listed")
        if is_a1_row(r) and not has_a1(lk):
            raise RuntimeError(f"{r['tag']}: an a1 read is listed only under a lock that holds amendment a1")
        if r['tag'] in have or r['tag'] in seen:
            continue
        seen.add(r['tag'])
        new.append({k: ('' if r.get(k) is None else r.get(k)) for k in LIST_COLUMNS})
    if not new:
        return old
    start = int(old['order'].max()) + 1 if len(old) else 0
    stamp = dict(listed=_now(), listed_host=_host(), listed_commit=str(H.code_commits().get('queue_commit', '')))
    for i, r in enumerate(new):
        r.update(order=start + i, **stamp)
    df = pd.concat([old, pd.DataFrame(new, columns=list(LIST_COLUMNS)).astype({'order': int})], ignore_index=True)
    per_wave = df.groupby('wave').size().to_dict()
    over = {w: n for w, n in per_wave.items() if n > budgets.get(w, 0)}
    gates = df[df['wave'] == GATED].groupby('gate').size().to_dict() if (df['wave'] == GATED).any() else {}
    over.update({f'gate {g}': n for g, n in gates.items() if n > GATE_BUDGETS.get(g, 0)})
    if len(df) > int(cap) or over:
        raise RuntimeError(f"the read list would pass the cap ({len(df)} of {cap}) or a wave's budget ({over})")
    files = np.array([_list_file_of(r) for r in df.to_dict('records')], dtype=object)
    for name in (READ_LIST, READ_LIST_GATED, READ_LIST_A1):
        if not any(_list_file_of(r) == name for r in new):
            continue
        tmp = out_dir() / f'.{name}.{_host()}.{os.getpid()}.tmp'
        df[files == name][list(LIST_COLUMNS)].to_csv(tmp, index=False)
        os.replace(tmp, out_dir() / name)
    return df


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag (the folder made `fresh` first)."""
    fresh(out_dir())
    fs = [pd.read_csv(f, float_precision='round_trip') for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def load_run(tag: str, dirs: Optional[Sequence[Path]] = None):
    """A saved read by its tag (E134's step-3 layout; this experiment's read folders by default), None if absent."""
    from kcq import stage_readings as R
    dirs = list(dirs) if dirs is not None else read_dirs()
    fresh(*dirs)
    try:
        return R.load_step3_run(tag, dirs=dirs)
    except (FileNotFoundError, ValueError):
        return None


def identities_of_record(row: Mapping) -> Dict[str, str]:
    """The identities of record a read stands on beside part I: part P E190's (E183's panel identity for the family on
    validation2 and the APL16 input, E171's of A1 for the fitted model); part D E191's part I ('zero', 'E136') for the
    family's and the fitted model's contexts (their path is E191's), with E171's of A1 at the fitted model, and E174's
    part I at the cell."""
    ctx, panel = str(row['context']), str(row['panel'])
    if ctx in P_BASES:
        return M.identities_of_record(dict(context=ctx, panel=panel))
    start = D_CONTEXTS[ctx]['start']
    if start == CELL_START:
        from experiments import E174_pn_gain_ladder as E174
        try:
            E174.require_identity()
            st = 'exact'
        except RuntimeError as e:
            st = f'failed or missing ({e})'
        return {'E174 part I': st}
    out = {'E191 part I': N.identity_state(N.require_lock(check_git=False))}
    out.update(M.identities_of_record(dict(context=start, panel=panel)))
    return out


def row_ready(row: Mapping, lock: Mapping, done: Optional[set] = None) -> Tuple[bool, str]:
    """Whether a listed read may run now, and why not (pure but for the identities' records): part I's four of part P
    exact (outcome (z) stops everything); an a1 row (`is_a1_row`) a lock that holds amendment a1 and a1's three
    identities exact (failed: a1's rows are dropped, not outcome (z)); a read of D3, and any read at the cell, 'C3141'
    exact too (failed: D3 is dropped, the entry's fallback); a part D read off megamat a path (`d_path`); the identities
    of record it stands on (`identities_of_record`)."""
    st = identity_state(lock)
    if st != 'exact':
        return False, f'part I is {st}'
    if is_a1_row(row):
        if not has_a1(lock):
            return False, "amendment a1 is not in this lane's lock"
        sa = identity_state(lock, A1_IDENTITIES)
        if sa != 'exact':
            return False, (f"a1's identities are {sa}" + ("; P2's panel reads are dropped (not outcome (z))"
                                                           if sa == 'failed' else ''))
    ctx = str(row['context'])
    if ctx in D_CONTEXTS and D_CONTEXTS[ctx]['start'] == CELL_START:
        sc = identity_state(lock, (CELL_IDENTITY,))
        if sc != 'exact':
            return False, (f"the cell's identity is {sc}" + ('; D3 is dropped (the entry\'s fallback)'
                                                              if sc == 'failed' else ''))
    if ctx in D_CONTEXTS:
        try:
            d_path(ctx, str(row['panel']))
        except NotImplementedError as e:
            return False, str(e)
    for k, s in identities_of_record(row).items():
        if s != 'exact':
            return False, f'{k} is {s}'
    return True, ''


ROW_META: Tuple[str, ...] = ('wave', 'kind', 'point', 'base', 'context', 'label', 'arm', 'panel', 'wiring', 'gate')


def save_read(row: Mapping, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet and <tag>_boutons.parquet
    beside, its row in reads_<host>_<lane>.csv and its provenance (H.model_provenance) in
    provenance_read_<host>_<lane>.json (E190's and E191's `save_read` with E192's listed read)."""
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161, E183, F = M._e161(), M._e183(), M._e136()
    tag = str(row['tag'])
    wiring, panel, ctx = str(row['wiring']), str(row['panel']), str(row['context'])
    out, hd, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = E183.factors_tables(wiring, rr)
    meta = {k: str(row.get(k, '')) for k in ROW_META}
    gain = ctx in D_CONTEXTS and str(row['label']) == GAIN_ARM
    start = D_CONTEXTS[ctx]['start'] if ctx in D_CONTEXTS else ctx
    bracket = list(N.GAIN_APL_BRACKET) if gain else list(E161.HOLD_FORMS[E161.HOLD_FORM]['apl_bracket'])
    info = _js(dict(model='C2', reading='read', experiment=EXPERIMENT, tag=tag, **meta, start=start,
                    profiles=str(row.get('profiles') or ''), params=p, params_off=poff,
                    start_params=rr['start_params'], start_run=rr['start_run'].tag, hold_form=E161.HOLD_FORM,
                    apl_bracket=bracket, form=rr.get('form'), factor_record=rr.get('factor_record'),
                    hold={k: v for k, v in hd.items() if k not in ('on', 'off', 'params', 'params_off')},
                    lock_sha256=lock['sha256'], host=_host(), lane=lane, time=_now(),
                    **{k: v for k, v in built.info.items() if str(k).startswith(('e183_', 'cell'))}))
    if is_a1_row(row):
        st = rr['start_run']
        info.update(path="amendment a1: hold_and_run_fitted_panel from E136's saved A1 run on the panel and wiring",
                    start_run_json_sha256=next((f.get('sha256') for f in getattr(st, 'files', None) or []
                                                if str(f.get('path', '')).endswith(f'{st.tag}_run.json')), None))
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        M._put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        M._put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
    fr = (rr.get('factor_record') or {}).get('parts') or []
    rec = dict(tag=tag, **meta, start=start, profiles=str(row.get('profiles') or ''), hold_form=E161.HOLD_FORM,
               exponent=D_CONTEXTS[ctx]['exponent'] if ctx in D_CONTEXTS else FAMILY_EXP,
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        rec.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    co = {}
    if panel == PANEL:
        co = E183.read_coresponse(rr, tag, wiring)
    elif panel == 'validation2':
        co = E183.read_coresponse(rr, tag, wiring, panel, M._e189().V2_CO_READING)
    rec.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hd['thr_factor'], apl_factor=hd['apl_factor'], at_bound_thr=hd['at_bound_thr'],
               at_bound_apl=hd['at_bound_apl'], hold_n_sims=hd['n_sims'],
               factor_min=min((r['factor_min'] for r in fr), default=1.0),
               factor_max=max((r['factor_max'] for r in fr), default=1.0),
               breadth_span=(rr.get('factor_record') or {}).get('breadth_span'),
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


def check_listed(rl: pd.DataFrame, lock: Mapping) -> None:
    """RuntimeError unless every listed read is one of the lock's planned reads that is not stopped, with the lock's
    wave, context, label, panel, wiring and profiles, an a1 row that amendment a1 lists (the same, under a lock that
    holds a1), or a gated read that its gate listed (gates.json)."""
    fixed = {r['tag']: r for r in (lock.get('reads') or {}).get('planned') or []}
    fixed_a1 = {r['tag']: r for r in a1_listed(lock)} if has_a1(lock) else {}
    keys = ('wave', 'context', 'label', 'panel', 'wiring', 'profiles')
    gates = None
    for r in rl.to_dict('records'):
        if is_a1_row(r):
            if not has_a1(lock):
                raise RuntimeError(f"{r['tag']}: an a1 read under a lock without amendment a1")
            f = fixed_a1.get(r['tag'])
            if f is None or any(str(f[k]) != str(r[k]) for k in keys):
                raise RuntimeError(f"{r['tag']}: a listed a1 read that is not amendment a1's")
            continue
        if r['wave'] == GATED:
            gates = _read_json(gates_path()) if gates is None else gates
            g = (gates.get('gates') or {}).get(str(r.get('gate', '')))
            if not g or r['tag'] not in set(g.get('tags') or []):
                raise RuntimeError(f"{r['tag']}: a gated read that its gate did not list")
            c, lab, _, _ = parse_tag(r['tag'])
            if c not in D_CONTEXTS or lab not in D_ARMS:
                raise RuntimeError(f"{r['tag']}: a gated read that is not part D's")
            continue
        f = fixed.get(r['tag'])
        if f is None or f.get('stopped') or any(str(f[k]) != str(r[k]) for k in ('wave', 'context', 'label', 'panel',
                                                                                    'wiring', 'profiles')):
            raise RuntimeError(f"{r['tag']}: a listed read that is not the lock's")


def read(row: Mapping, lane: str, lock: Mapping, reclaim: bool = False, done: Optional[set] = None) -> Optional[dict]:
    """One listed read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`, claim.json written through a
    temporary file; None if done or claimed elsewhere; released on failure), refused unless it is ready
    (`row_ready`). Prints its completion line ('E192 <tag>: <N> s, peak <X> GB, ...')."""
    from experiments import E134_population_baseline as B
    tag = str(row['tag'])
    if done is not None and tag in done:
        return None
    ok, why = row_ready(row, lock, done)
    if not ok:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E192 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(row)
        out = save_read(row, rr, lane, lock)
        print(f"E192 {tag}: {out['seconds']:.0f} s, peak {out['peak_rss_gb']} GB, rate on {out['rate_on']:.4f} / off "
              f"{out['rate_off']:.4f}, hold x{out['thr_factor']:.4g} / x{out['apl_factor']:.4g} in "
              f"{out['hold_n_sims']} simulations", flush=True)
        del rr
        gc.collect()
        return out
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def part_read(lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, waves: Optional[Sequence[str]] = None,
              log=print) -> int:
    """A lane of the read list in its order (reversed with `reverse`; only `waves` where given), by claims, skipping
    what is done, claimed elsewhere or not ready (`row_ready`), under the committed lock and an exact part I (a failed
    one stops the lane: outcome (z)). The list is read again when the lane reaches its end; the lane ends when none is
    left to it. After a read, once the memory passes `max_rss_gb`, the process exits with EXIT_RESTART. Returns the
    number of reads made."""
    lock = require_lock()
    st = identity_state(lock)
    if st == 'failed':
        raise RuntimeError("E192's part I failed (outcome (z)); no read runs")
    if st != 'exact':
        log(f'E192 lane {lane}: part I is not recorded exact under this lock; no read runs yet')
        return 0
    n, tried = 0, set()
    while True:
        rl = read_list(lock).sort_values('order')
        if waves:
            rl = rl[rl['wave'].isin(waves)]
        check_listed(rl, lock)
        done = set(reads_table()['tag'].astype(str))
        rows = [r for r in rl.to_dict('records') if str(r['tag']) not in done and str(r['tag']) not in tried]
        if reverse:
            rows = rows[::-1]
        todo = [r for r in rows if row_ready(r, lock, done)[0]]
        if not todo:
            held = len(rows) - len(todo)
            if held:
                log(f'E192 lane {lane}: {held} listed reads not ready here ({row_ready(rows[0], lock, done)[1]})')
            break
        row = todo[0]
        tried.add(str(row['tag']))
        out = read(row, lane, lock, reclaim, set(reads_table()['tag'].astype(str)))
        if out is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E192 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E192 lane {lane}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> pd.DataFrame:
    """Every listed read with its state (done, claimed, open), and the counts by wave and state (a1's rows only under a
    lock copy that holds amendment a1; the lock copy as it stands, not checked: this only shows state)."""
    lk = _lock_now()
    rl = read_list(lk)
    done = set(reads_table()['tag'].astype(str))
    cdir = out_dir() / 'claims'
    fresh(cdir)
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    rl['state'] = ['done' if t in done else 'claimed' if t in claims else 'open' for t in rl['tag']]
    cap, _ = limits(lk)
    if len(rl):
        log(rl.groupby(['wave', 'context', 'state']).size().to_string())
        log(f'{len(rl)} reads listed of the cap {cap} ({BUDGET} with part I\'s '
            f'{A1_N_IDENTITY_READS if has_a1(lk) else N_IDENTITY_READS})'
            + (f'; a1\'s rows {int(sum(is_a1_row(r) for r in rl.to_dict("records")))} of 48' if has_a1(lk) else ''))
    else:
        log('E192: no reads listed')
    return rl


def _check_profiles(rows: Sequence[Mapping]) -> None:
    """RuntimeError unless every part P row's profile files are on hand with the sha256 the row holds."""
    seen: Dict[str, Optional[str]] = {}
    for r in rows:
        if r.get('kind') in ('point', 'draw'):
            for s, (nm, sha) in json.loads(r['profiles']).items():
                if nm not in seen:
                    p = M.profiles_dir() / f'{nm}.csv'
                    seen[nm] = _sha256_file(p) if p.exists() else None
                if seen[nm] != sha:
                    raise RuntimeError(f"E190's profiles/{nm}.csv is not the lock's (sha256 {sha[:8]}...)")


def part_plan(log=print) -> pd.DataFrame:
    """Lists the lock's planned reads that are not stopped (no simulation), in its order: P1, P2's megamat on S, P3,
    D1, D2, D3 (128); P2's panel reads at the fitted model are stopped in the lock of record. Under a lock that holds
    amendment a1, a1's 48 rows after them in read_list_a1.csv (`a1_rows`), unless a1's identities have failed (its rows
    are then dropped: not outcome (z))."""
    lock = require_lock()
    rows = [dict(r) for r in (lock.get('reads') or {}).get('planned') or []]
    _check_profiles(rows)
    cap, budgets = limits(lock)
    keep = [r for r in rows if not r.get('stopped')]
    rl = append_reads(keep, cap, budgets, lock=lock)
    a1 = ''
    if has_a1(lock):
        sa = identity_state(lock, A1_IDENTITIES)
        if sa == 'failed':
            a1 = "; a1's identities failed: its 48 rows are dropped, not listed (not outcome (z))"
        else:
            rl = append_reads(a1_rows(lock), cap, budgets, lock=lock)
            a1 = f"; a1's rows listed in {READ_LIST_A1} (a1's identities {sa})"
    check_listed(rl, lock)
    log(f'E192 plan: {len(rl)} reads listed ({rl.groupby("wave").size().to_dict()}); stopped in the lock of record: '
        f'{sum(bool(r.get("stopped")) for r in rows)} ({sorted({r["stopped"] for r in rows if r.get("stopped")})})'
        + a1)
    return rl


# ---------------------------------------------------------------------------
# part I

P_IDENTITIES: Tuple[str, ...] = ('Fvalidation2', 'Fmixtures', 'Fapl16', 'J')
CELL_IDENTITY = 'C3141'
IDENTITIES: Tuple[str, ...] = P_IDENTITIES + (CELL_IDENTITY,)


def counts_differ(out: Mapping, saved) -> Dict[str, int]:
    """The differing entries of the spike counts and the responses with APL on and off of a run in memory (E134's
    `run_stages` outputs) against a saved run (E161's `_differ`)."""
    from kcq import stage_readings as R
    E161 = M._e161()
    return {f'{c}_{k}': int(E161._differ(out[c][k], saved.conditions[c][k]))
            for c in R.CONDITIONS for k in ('spike_counts', 'responses')}


def identity_panel(panel: str) -> dict:
    """'F<panel>': every score 0 at all five sites through E190's `point_weights` and `hold_and_run` in the family on
    the panel on P3, against the family's saved run on it (E171's start, the run the hold starts from). Exact with 0
    differing counts and responses (the entry's); E189's `identity_b_record` beside (factors exactly 1, the weights the
    base's)."""
    E183 = M._e183()
    w, bw, W, _ = M.point_weights(FAMILY, IDENTITY_WIRING, M.zero_profiles(), all_sites=True)
    same = bool(all(np.array_equal(w[c].to_numpy(), bw[c].to_numpy()) for c in E183.CELLS))
    rr = M.hold_and_run(FAMILY, IDENTITY_WIRING, panel, w, W, f'E192 identity F {panel}')
    b = M._e189().identity_b_record(rr, same)
    rec = dict(against=b['against'], against_source=b['against_source'], differ=counts_differ(rr['out'], rr['start_run']),
               thr_factor=b['thr_factor'], apl_factor=b['apl_factor'], hold_n_sims=b['hold_n_sims'],
               weights_are_base=same, params_equal_start=b['params_equal_start'], exact_e189=b['exact'],
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()))
    del rr
    gc.collect()
    return rec


def identity_j() -> dict:
    """'J': J's profiles (E190's files, by their sha256) through this experiment's read path in the family on megamat
    on P3, against E190's saved read F-E190f-joint-s3-free-x0p5_megamat_P3. Exact with 0 differing counts and responses
    (the entry's); E188's `identity_record` beside (the held parameters the saved read's)."""
    tag190 = M.read_tag(FAMILY, POINTS['J'], PANEL, IDENTITY_WIRING)
    saved = M.load_run(tag190)
    if saved is None:
        raise FileNotFoundError(f"E190's saved read {tag190} is not on hand")
    row = _row('I', 'point', 'J', FAMILY, FAMILY, POINTS['J'], PANEL, IDENTITY_WIRING,
               profiles_json(e190_profiles(POINTS['J'])))
    rr = run_read(dict(row, tag=f'identity-{row["tag"]}'))
    e = M._e188().identity_record(rr, saved)
    rec = dict(against=tag190, differ=counts_differ(rr['out'], saved), params_equal_saved=e['params_equal_saved'],
               params_off_equal_saved=e['params_off_equal_saved'], thr_factor=e['thr_factor'],
               apl_factor=e['apl_factor'], hold_n_sims=e['hold_n_sims'], exact_e188=e['exact'],
               weights_sha256_equal_saved=e['weights_sha256_equal_saved'], seconds=rr['seconds'],
               peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()))
    del rr
    gc.collect()
    return rec


def identity_cell() -> dict:
    """'C3141': E174's cell at exponent 2 with linear APL through `hold_and_run_cell` on P3, against E174's saved
    megamat read of the cell there. Exact with 0 differing counts and responses (the entry's); beside, the hold's
    factors, the parameters' equality with the saved read's and whether the weights set are the build's own."""
    w, _, _, frec = d_weights('C3141k2', IDENTITY_WIRING)
    rr = hold_and_run_cell(IDENTITY_WIRING, LINEAR, w, 'E192 identity C3141')
    saved = rr['start_run']
    info = saved.info or {}
    bi = rr['built'].info
    rec = dict(against=saved.tag, against_source=saved.source, differ=counts_differ(rr['out'], saved),
               thr_factor=float(rr['hold']['thr_factor']), apl_factor=float(rr['hold']['apl_factor']),
               hold_n_sims=int(rr['hold']['n_sims']), params_equal_saved=_js(rr['params']) == _js(info.get('params')),
               params_off_equal_saved=_js(rr['params_off']) == _js(info.get('params_off')),
               weights_are_builds_own=bool(bi.get('e183_weights_sha256') == bi.get('e183_built_weights_sha256')),
               weights_same_as_base=frec['same_as_base'], cell_kws=bi.get('cell_kws'),
               saved_pn=dict(pn_inhadd=info.get('pn_inhadd'), pn_inhsc=info.get('pn_inhsc')),
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()))
    del rr
    gc.collect()
    return rec


def identity_fitted_panel(panel: str) -> dict:
    """'A1<panel>' (amendment a1): every score 0 at all five sites through E190's `point_weights` in context A1 and
    `hold_and_run_fitted_panel` on the panel on P3, against the start run (E136's saved A1_<panel>_P3). Exact with 0
    differing counts and responses with APL on and off; the hold's factors and parameters beside, with E189's
    `identity_b_record` (factors exactly 1, the weights the base's)."""
    E183 = M._e183()
    w, bw, W, _ = M.point_weights(FITTED, IDENTITY_WIRING, M.zero_profiles(), all_sites=True)
    same = bool(all(np.array_equal(w[c].to_numpy(), bw[c].to_numpy()) for c in E183.CELLS))
    rr = hold_and_run_fitted_panel(IDENTITY_WIRING, panel, w, f'E192 identity A1 {panel}')
    b = M._e189().identity_b_record(rr, same)
    start = rr['start_run']
    sinfo = start.info or {}
    rec = dict(against=b['against'], against_source=b['against_source'],
               against_run_json_sha256=(start.files[0] or {}).get('sha256') if getattr(start, 'files', None) else None,
               differ=counts_differ(rr['out'], start), targets=b['targets'], thr_factor=b['thr_factor'],
               apl_factor=b['apl_factor'], hold_n_sims=b['hold_n_sims'], weights_are_base=same,
               params=rr['params'], params_off=rr['params_off'], start_params=rr['start_params'],
               start_params_off=sinfo.get('params_off'), params_equal_start=b['params_equal_start'],
               params_off_equal_start=_js(rr['params_off']) == _js(sinfo.get('params_off')), exact_e189=b['exact'],
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()))
    del rr
    gc.collect()
    return rec


IDENTITY_FUNCS = {
    'Fvalidation2': lambda: identity_panel('validation2'), 'Fmixtures': lambda: identity_panel('mixtures'),
    'Fapl16': lambda: identity_panel(APL16), 'J': identity_j, CELL_IDENTITY: identity_cell,
    'A1validation2': lambda: identity_fitted_panel('validation2'),
    'A1mixtures': lambda: identity_fitted_panel('mixtures'), 'A1apl16': lambda: identity_fitted_panel(APL16),
}
ALL_IDENTITIES: Tuple[str, ...] = IDENTITIES + A1_IDENTITIES


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256, the shared copy's, and those either was amended from (E190's `_lock_chain`)."""
    return M._lock_chain(lock) | {x for x in (lock.get('results_sha256'),) if x}


def part_identity(which: Sequence[str] = IDENTITIES, write: bool = True) -> dict:
    """Part I: each identity of `which`, written to identity_P3.json as it ends, merged with the others' records made
    under the same lock (or one it was amended from). a1's three (A1_IDENTITIES) only under a lock that holds amendment
    a1 (RuntimeError otherwise, before any runs)."""
    lock = require_lock()
    if any(k in A1_IDENTITIES for k in which) and not has_a1(lock):
        raise RuntimeError("a1's identities run only under a lock that holds amendment a1 (--part amend-a1, commit it, "
                           "--part copy-lock)")
    fresh(out_dir())
    old = _read_json(identity_path())
    rec = dict(old) if old.get('lock_sha256') in _lock_chain(lock) else {}
    rec.update(wiring=IDENTITY_WIRING, lock_sha256=lock['sha256'])
    for k in which:
        t0 = time.time()
        r = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), lock_sha256=lock['sha256'],
                 **_commits())
        try:
            r.update(IDENTITY_FUNCS[k]())
        except (RuntimeError, ValueError, FileNotFoundError) as e:
            r.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False)
        r['seconds_total'] = round(time.time() - t0, 1)
        rec[k] = r
        print(f"E192 identity {k} on {IDENTITY_WIRING}: exact {r.get('exact')}, differ {r.get('differ')}, hold "
              f"x{r.get('thr_factor')} / x{r.get('apl_factor')}, {r['seconds_total']:.0f} s"
              f"{', ' + r['error'] if 'error' in r else ''}", flush=True)
        rec['exact'] = {x: (rec.get(x) or {}).get('exact') for x in ALL_IDENTITIES if x in rec}
        if write:
            _write_json(identity_path(), rec)
    return rec


def identity_state(lock: Optional[Mapping] = None, which: Sequence[str] = P_IDENTITIES) -> str:
    """'exact' (each identity of `which` exact under the lock), 'failed' (any failed) or 'missing'. Part P's four by
    default (they gate every read; a failed one is outcome (z)); (CELL_IDENTITY,) gates D3 alone."""
    lock = lock if lock is not None else require_lock(check_git=False)
    fresh(out_dir())
    rec = _read_json(identity_path())
    if not rec:
        return 'missing'
    chain = _lock_chain(lock)
    ex = []
    for k in which:
        r = rec.get(k) or {}
        ex.append(r.get('exact') if (r.get('lock_sha256') or rec.get('lock_sha256')) in chain else None)
    if any(x is False for x in ex):
        return 'failed'
    return 'exact' if all(x is True for x in ex) else 'missing'


# ---------------------------------------------------------------------------
# the lock

DEFINITIONS: Dict[str, str] = {
    'points': ("J is E190f-joint-s3-free-x0p5 and B is E190f-aplbouton-s2-free-x0p5 (E190's points of record of the "
               "joint cell and of APL->bouton under one APL), each by the sha256 of its saved profile files (E190's "
               "profiles/, one file a site), as E190's read list holds them"),
    'bases': ("the unrefitted family (E190's F, E171's start F) and the fitted model (E136's A1, E171's start A1), each "
              "with its saved runs: the family's on megamat and the three panels on the eight wirings, the fitted "
              "model's on megamat on the eight wirings (E171's) and on the panels (E136's A1 reads, no path: 'stopped')"),
    'panels': ("validation2, the mixtures (the control mixtures gate; the kiwi mixtures beside, spread 0.117) and the "
               "APL16 input with APL on and off, the KC somata; megamat's 17 odors at 10^-3"),
    'draws': ("E190's label draws d1 and d2 of each point (its gates.json 5_choice: one permutation of the 36 free "
              "glomeruli at every site, kept within +-0.25 of the point's correlation), by the sha256 of their files"),
    'hold': ("part P: E184's panel path (E190's hold_and_run: E184's hold_and_run_panel off megamat, E183's "
             "hold_and_run on megamat), each read holding its base's two response counts on that panel (E161's "
             "hold_arm); part D: E191's hold (E161's hold_arm; the gain with E136's wider bracket of the tied APL "
             "factor, 0.01 to 10) at the start run's own two counts. A hold that ends at a bound gives no class"),
    'part_d_arms': ("the gain at the claws (olfsysm's apl_inh_divisive, E191's D-c) beside linear APL, at the family "
                    "with the breadth exponent at 1 and at 0.5; at the fitted model with the exponent at 0; at the "
                    "fitted model's calyx at the additive term 3141 (E174's cell BK_a3141_g1, the rule's PN gain), with "
                    "the exponent at 2 and at 0. An arm's base is the linear read in its context"),
    'breadth_exponent': ("E170's: APL->KC's unscaled weights are E83's counted per-claw weights times each KC's "
                         "breadth factor to the power k (E161's weighted, pyolfsysm.rebuild's breadth_weights), the "
                         "family's k 2; k 0 is the counted weights themselves"),
    'wirings_halves_readings_bars_spreads': ("E190's (by its lock's sha256): S real, P1, P2, M1 and T P3, P4, M2, M3; "
                                             "half a the fit half, half b the held-out half; T against half b of "
                                             "record, T against half a, S against half a and the eight wirings against "
                                             "all the flies; the bar 0.020 with twice the standard error; the stage "
                                             "bars and the panels' bars"),
    'budget': "261 reads at most, part I's five included; the entry's open points are written here with the choice made",
}
CLASSES: Dict[str, str] = {
    'change': "a change is from the point's or arm's base on the same wirings and flies",
    'pays': ("a held-out panel's KC-soma error is worse beyond its bar (validation2 0.038, the control mixtures 0.027, "
             "the APL16 somata 0.051 with APL on and 0.090 with APL off): the mean over the wirings read of the "
             "point's error minus its base's on the same wiring; the note names which"),
    'keeps_the_panels': "none is worse beyond its bar, and every band is kept (E190's 'holds on the panels')",
    'carries': ("keeps the panels, and validation2's, the control mixtures' or the APL16 somata's error with APL on is "
                "lower beyond its bar"),
    'by_glomerulus_on_other_odors': ("the point's panel error on T is lower than each draw's by more than the bar and "
                                     "twice the standard error of the per-wiring differences (per panel read with the "
                                     "draws: validation2, the APL16 somata with APL on and with APL off)"),
    'improves_by_rule_3': "E139's class on the eight wirings with the panels is 'holds' (E189's eight_classes)",
    'adds_to_the_fitted_model_and_keeps_its_panels': ("megamat lower than the fitted model's beyond the bar on the "
                                                      "eight wirings, and no megamat stage or panel worse than the "
                                                      "fitted model's beyond its spread"),
    'the_curve_rises': ("the first-order share kept at 16 training odors is at least 0.25, and above its value at 9 by "
                        "more than 0.15"),
    'part_d': ("E191's 'falls' (beyond the bar and twice its standard error on T against both halves, from the arm's "
               "base), 'passes the guard' (E139's class on the eight wirings 'improves'), 'holds on odors left out' "
               "and 'beyond the chance of the grid', with part D's arms as one choice; E184's 'adds to the fitted "
               "model' (on T against half b below the fitted model's by more than the bar and twice E136's standard "
               "error)"),
    'near_tie': "a class whose margin is inside twice its standard error: named, it turns no letter",
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c) that applies; the others beside',
    'z': 'An identity fails (1 in 30). It stops.',
    'a': 'A point carries (1 in 20). It goes to Tom and Yang with E190\'s fold failure beside. No base is named.',
    'b': ('A point keeps the panels and does not carry (1 in 8). By rule 3 as written it improves; by megamat\'s '
          'left-out odors it does not. Which test rules is Tom\'s and Yang\'s.'),
    'c': 'Every point pays at a panel (4 in 5). The fitted gains are megamat only by rule 3 as well.',
    'd': 'The fitted model changes a point\'s class (1 in 6).',
    'e': 'On other odors megamat\'s profile does what its shuffles do (3 in 5).',
    'f': 'The curve rises (1 in 5). A lead.',
    'g': 'A weaker breadth weighting keeps the claws\' gain\'s fall inside the guard (1 in 6).',
    'h': 'The gain at the claws without the weighting adds to the fitted model on megamat (1 in 5), inside the guard '
         '(1 in 12).',
    'i': 'At 3141 an arm lies under the fitted model by the bar (1 in 6), and holds (1 in 20).',
    'j': 'A realism flag on an APL16 read (1 in 5).',
    'closes': ("With (c) and none of (f), (g), (h): fitted static gains by glomerulus are megamat's odors' own by both "
               "tests, and static maps are closed with the gain at the claws. With (a), (b) or (f): the same fits with "
               "validation2's and the APL16 panel's somata in the loss become the next proposal. With (g), (h) or (i): "
               "the arm's panels are read here, and an arm that holds goes to Tom and Yang beside the fitted model."),
}
GATE_RULES: Dict[str, str] = {
    'other_wirings': ("an arm of part D goes to S's wirings if it falls on T against both halves (the gain against its "
                      "context's linear base), or lies under the fitted model by the bar (any part D read set, linear "
                      "or the gain, against the fitted model's own runs on T against both halves); at most four, the "
                      "largest falls below the fitted model on T against half b first; each with its base on S where "
                      "the base is the arm's context's linear read (32 reads at most)"),
    'panels': ("an arm read on the eight wirings goes to the panels if it then passes the guard (E139's class on the "
               "eight wirings 'improves'); at most two, the largest falls first; validation2, the mixtures and the "
               "APL16 input on T, with its base on each (48 reads at most). A panel path exists only for the family's "
               "contexts (E171's F starts on the panels); at the fitted model and at the cell the gate's reads are "
               "refused and the score says so"),
}
REALISM: Tuple[str, ...] = (
    "The four bands for every APL16 read, with any flag posted as 'Realism flag:'. Megamat's response rate is held at "
    "the base's (0.0915 at the family, the flies' 0.0915) on every read. Each read's factor on APL is reported.",
    "Hard to defend, named in advance: J's 180 and B's 36 fitted gains, which E190's score marks as having no measured "
    "correlate; the additive term 3141, with next to no lateral inhibition.",
    "The breadth weighting spans about 25,000-fold at exponent 2, about 160-fold at 1 and about 13-fold at 0.5 (the "
    "planner's arithmetic). The gain at the claws stands for shunting at the claw.",
    "Concentrations: megamat is at 10^-3 on both sides, and no megamat number involves paa, euc or -aPine. Every APL16 "
    "read does: their model input is the ORN data within 1 log10 unit of the flies' concentrations.",
)
STATEMENTS: Tuple[str, ...] = (
    "Part P's reads are E190's run_read of a row holding the label's E190 profiles (site -> [file, sha256], checked on "
    "every read), in the base's context (E190's F or A1): E190's point_weights (E183's arm_weights of one raw part a "
    "site on E183's base_weights of the base) and E190's hold_and_run (E184's hold_and_run_panel off megamat, E183's "
    "hold_and_run on megamat), unchanged; saved in this experiment's folders.",
    "Part D's reads at the family and at the fitted model are E191's hold_and_run_arm in E191's contexts F and A1 (E171's "
    "starts: the family's saved megamat run; E136's A1 reads on T, E122's A1 evaluations on S) with the read's weights "
    "(`d_weights`) and the arm (E191's apply_arm: D-c E92's 'div' form; E191's one-APL reader); unchanged.",
    "Part D's reads at E174's cell are E191's apply_arm, hold and one-APL reader on the cell's model built as E174 reads "
    "it (E134's build_family with E136's A1 kwargs at the cell's coordinates; E171's base_kws with the cell's "
    "coordinates), the weights set in place as E183's build_with sets them, from E174's saved megamat read of the cell "
    "(its parameters, its two counts): `hold_and_run_cell`. No file of E174 or E191 is changed.",
    "Part I (keyed by this lock's sha256): 'Fvalidation2', 'Fmixtures' and 'Fapl16', every score 0 at all five sites "
    "through E190's point_weights and hold_and_run in F on the panel against E171's start of F on it (the family's "
    "saved run); 'J', J's profiles in F on megamat against E190's saved read F-E190f-joint-s3-free-x0p5_megamat_P3; "
    "'C3141', the cell at k 2 linear through hold_and_run_cell against E174's saved BK_a3141_g1_megamat_P3. Each "
    "passes with 0 differing spike counts and responses with APL on and off (the entry's); the hold's factors, the "
    "parameters' equality and the weights beside.",
    "Every read waits on part I's four of part P exact (outcome (z) when one fails); D3's reads wait on 'C3141' too. "
    "A failed 'C3141' is the entry's fallback, not (z): E174's cell did not start through E191's hold, D3 is dropped, "
    "and the score says so.",
    "The identities of record a read stands on beside part I: E183's panel identity for the family on a panel and "
    "E171's of A1 for the fitted model (E190's identities_of_record); E191's part I ('zero', 'E136') for part D's "
    "reads at the family and the fitted model; E174's part I for the cell.",
    "The read list holds the lock's planned reads that are not stopped, and the gated reads by their gates "
    "(read_list_gated.csv); nothing is listed past the cap (256 listed, 261 with part I) or a wave's budget.",
)
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='order', point="'in the table's order, the APL16 input first within each step'",
         chosen=("P1: the APL16 input, then validation2, then the mixtures; within a panel J then B; within a point "
                 "the eight wirings, S then T. P2: megamat on S (J then B), then the panels likewise (stopped). P3: the "
                 "APL16 input then validation2; within a panel Jd1, Jd2, Bd1, Bd2; T. Part D: D1, D2, D3; within a "
                 "wave its contexts, linear then the gain, T"),
         why="the entry's order; a lane reads the list forward or from its far end"),
    dict(id='p2_panels', point="the fitted model's panel reads (P2)", chosen=STOPPED['P2_panels'],
         why="the entry's function does not do what it says for A1; no fallback is given"),
    dict(id='cell_identity', point="part I's fifth read and the fallback for D3",
         chosen=("'C3141' gates D3's 16 reads alone: exact, D3 is read; failed, D3 is dropped by the entry's fallback "
                 "and the score says so (not outcome (z), which the four identities of part P carry)"),
         why="the entry: 'If E174's cell cannot start through E191's hold without changing either file, D3 is dropped'"),
    dict(id='cell_path', point="'E174's cell at 3141' through 'E191's hold'",
         chosen=("E174's cell BK_a3141_g1 (the fitted model's two calyx factors, APL->bouton x0.155 and KC-KC x3.24, "
                 "at the additive term 3141 and the gain x1 on E77's inhsc_for): its model built with E136's A1 "
                 "kwargs at the cell's coordinates, its start E174's saved megamat read (its parameters, its two "
                 "counts), held by E191's hold, the weights the fitted model's base weights at the context's exponent"),
         why="E191's hold_and_run_arm starts only from E171's bases; its hold takes any built model"),
    dict(id='lies_under', point="'lies under the fitted model by the bar'",
         chosen=("a part D read set (linear or the gain) whose megamat stage error on T is below the fitted model's "
                 "own runs (E171's A1 start) by more than the bar, against half b and against half a; its standard "
                 "error beside (a near-tie inside twice it)"),
         why="the entry names the bar only"),
    dict(id='one_choice', point="'with part D's arms as one choice'",
         chosen=("E191's folds by choice and chance of the grid over the five gain arms of part D together, each "
                 "arm's fall from its own context's linear base: per fold the arm with the largest fall on the other "
                 "folds' odors' entries against half a (none if none falls); the pooled falls on each fold's own "
                 "entries against half b; against each of E136's 20 odor-permuted halves a. With one context they are "
                 "E191's functions exactly (tested)"),
         why="the arms' bases differ (the family at k 1 and 0.5, the fitted model at k 0, the cell at k 2 and 0)"),
    dict(id='by_glomerulus', point="'by glomerulus on other odors': which panels",
         chosen=("per panel read with the draws (validation2 on; the APL16 somata on and off), on T: the point's "
                 "per-wiring error less each draw's below -bar on the mean and beyond twice its standard error (SD over "
                 "sqrt(n)); a point is 'by glomerulus' where it holds on at least one panel against both draws; (e) "
                 "where a point holds on none"),
         why="the entry names the panels of P3 and the rule, not how the panels combine"),
    dict(id='curve', point="'the curve over training odors'",
         chosen=("E190's map of J's and B's cells at the family (cell_map, no simulation); the ridge's first step "
                 "(E190's solve_candidates, 'ridge') solved without n = 1, 2, 4 and 8 odors (training on 16, 15, 13 and "
                 "9): megamat's 17 odors shuffled with seed 192 and dealt into floor(17 / n) groups of n, one solve "
                 "per group; the first-order share kept (E190's fold_keep's form on the map's predicted residuals: "
                 "the pooled fall of each group's step on its own odors' entries over the all-odor step's fall on the "
                 "same entries); beside, E190's simulated four-fold shares of record"),
         why="the entry names the counts and the share, not the draws"),
    dict(id='panel_class_d', point="'the fitted model changes a point's class' (d)",
         chosen=("a point whose class on the panels (pays, keeps the panels, carries) at the fitted model differs from "
                 "its class at the family; None while either is unread (the fitted model's panels are stopped)"),
         why="the entry names the letter only"),
    dict(id='adds_fitted_d', point="E184's 'adds to the fitted model' for a part D arm",
         chosen=("the arm's megamat stage error on T against half b, per wiring, less the fitted model's own (E171's "
                 "A1 start): its mean below -0.020 and below minus twice E184's se_of (the larger of half the family's "
                 "spread over the eight wirings against half b and the SD of the changes over 2)"),
         why="E184's rule at the fitted model"),
    dict(id='letter_pairs', point="which points (a), (b) and (c) read",
         chosen=("every (point, base) pair whose three panels are read on the eight wirings: (a) a pair carries; (b) a "
                 "pair keeps the panels and does not carry; (c) every pair read pays, J and B both read. While the "
                 "fitted model's panels are stopped its pairs are unread, and the letters are read on the family's "
                 "(the score says so)"),
         why="the entry's letters name the points, not the bases"),
    dict(id='near_tie_letters', point="'a near-tie ... is named and turns no letter'",
         chosen=("a panel class decided only by a near-tie (a margin from its bar inside twice the change's standard "
                 "error, the SD of the per-wiring changes over sqrt(n)) is named in the score; the letters read each "
                 "class's firm version (pays, keeps the panels and carries without a near-tie)"),
         why="so that no letter turns on a margin inside its noise"),
    dict(id='rule_3_and_fitted', point="'improves by rule 3' and 'adds to the fitted model and keeps its panels'",
         chosen=("'improves by rule 3' at the family (E189's eight_classes with the panels against the family); at the "
                 "fitted model 'adds to the fitted model and keeps its panels': megamat on the eight wirings against "
                 "all the flies below the fitted model's own runs by more than the bar (E189's fall_class's change), "
                 "no megamat stage and no view worse than the fitted model's beyond its spread (E191's guard_record "
                 "against the fitted model), no panel worse beyond its bar (None while the panels are stopped). The "
                 "fitted model's megamat runs are E171's start of A1: E136's reads on T, its fit's best evaluation on "
                 "S, where it was fitted"),
         why="E139's class is against the family; the fitted model is the base of P2"),
    dict(id='gated_s_bases', point="'S's wirings for at most four arms with their bases'",
         chosen=("a gain arm on S with its context's linear base on S (8 reads); a linear read set that lies under the "
                 "fitted model on S alone (4 reads: its base is the fitted model, whose S runs are saved)"),
         why="each arm's change is from its own base on the same wirings"),
)


def entry_text(path: Optional[Path] = None) -> str:
    """E192's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E192\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E192')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


LIST_KEYS: Tuple[str, ...] = ('tag', 'wave', 'kind', 'point', 'base', 'context', 'label', 'arm', 'panel', 'wiring',
                               'profiles', 'stopped')
# the values of record the entry quotes (strength by odor, one-fly units, lower is better)
VALUES_OF_RECORD: Dict[str, object] = dict(
    flies_T_b=0.856, family_T_b=M.FAMILY_T_B, family_all8=M.FAMILY_ALL8, fitted_model_T_b=M.FITTED_MODEL,
    J_T_b=1.016, J_all8=0.852, B_T_b=1.007, B_all8=0.864, J_at_fitted_T_b=0.903, B_at_fitted_T_b=0.905,
    e184_eight_gains_T_b=1.060, k0_T_b=1.035, k0_gain_claws_T_b=1.008, simulated_fold_shares=[-0.04, -0.34],
    kiwi_mixtures_spread=0.117, bouton_share_family=0.71, bouton_share_k0_gain=0.34, bouton_share_synapses=0.105,
    e184_calibrated_pattern=dict(family=0.056, eight_gains=0.067, floor=0.029))
CURVE_COUNTS: Tuple[int, ...] = (1, 2, 4, 8)
CURVE_SEED = 192
CURVE_MIN_AT_16 = 0.25
CURVE_RISE = 0.15


def d_context_record(ctx: str) -> dict:
    """A part D context's record for the lock: its start, exponent, wave and words; the cell's coordinates and PN
    kwargs for the cell's."""
    c = D_CONTEXTS[ctx]
    out = dict(start=c['start'], exponent=c['exponent'], wave=c['wave'], words=D_CONTEXT_WORDS[ctx])
    if c['start'] == CELL_START:
        from experiments import E174_pn_gain_ladder as E174
        cell = E174.CELLS[CELL]
        out.update(cell=CELL, calyx=cell.calyx, term=cell.term, gain=cell.gain, z=cell.z(), pn_kws=cell.pn_kws(),
                   calyx_factors=dict(E174.CALYCES[cell.calyx]))
    return out


def lock_contents() -> dict:
    """The definitions the lock fixes before any read: the entry's text and the planner's note, the points and draws
    by their profiles' sha256, the bases, the panels, the hold, part D's contexts and arms, the waves with their
    budgets and planned reads (the stopped ones with why), part I, E190's wirings, halves, readings, bars and spreads
    (by its lock's sha256), the classes with their thresholds, the outcomes, the gates' rules, realism, STATEMENTS and
    OPEN_POINTS, with the other experiments' locks' sha256."""
    from experiments import E161_kc_specific_gains as E161
    from experiments import E171_oracle_coresponders_stages as E171
    from experiments import E174_pn_gain_ladder as E174
    E184 = M._e184()
    lk190 = M.require_lock(check_git=False)
    lk191 = N.require_lock(check_git=False)
    et = entry_text()
    note = H.shared_dir() / SPEC_NOTE
    prof = profiles_record()
    planned = planned_rows(prof)
    listed = [r for r in planned if not r['stopped']]
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=_sha_text(et)),
        spec_note=dict(path=SPEC_NOTE, sha256=_sha256_file(note)),
        definitions=DEFINITIONS,
        points={k: dict(prof[k], words=POINT_WORDS[k]) for k in POINTS},
        draws={k: prof[k] for k in DRAWS},
        bases={b: dict(words=BASE_WORDS[b], start="E171's start_of(" + repr(b) + ", wiring, panel)",
                       panels=list(E171.BASES[b].panels)) for b in P_BASES},
        panels=dict(read=list(PANELS), draws=list(DRAW_PANELS), gate=[list(k) for k in N.PANEL_HOLD_BARS],
                    beside=[['mixtures', 'kmix', 'on']], bars=dict(M.PANEL_BARS), kiwi_spread=0.117),
        hold=dict(part_p="E190's hold_and_run: E184's hold_and_run_panel off megamat, E183's hold_and_run on megamat",
                  part_d="E191's hold_and_run_arm (F, A1) and hold_and_run_cell (E174's cell), E191's hold",
                  form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  gain_apl_bracket=list(N.GAIN_APL_BRACKET),
                  targets="the start run's own two response counts (E161's family_counts)"),
        part_d=dict(arms={a: ARM_WORDS[a] for a in D_ARMS}, gain_form=N.GAIN_FORM['c'],
                    contexts={c: d_context_record(c) for c in D_CONTEXTS}, family_exponent=FAMILY_EXP),
        wirings=dict(S=list(S_WIRINGS), T=list(T_WIRINGS), identity=IDENTITY_WIRING),
        e190=dict(lock_sha256=lk190['sha256'], readings=dict(M.DEFINITIONS)['readings'],
                  bars=dict(bar=BAR, se_times=SE_TIMES, stages=M.STAGE_BARS, panels=M.PANEL_BARS),
                  folds=E184.fold_odors(M._megamat_odors()), permutations=dict(n=M._e136().N_PERMS,
                                                                                seed=M._e136().PERM_SEED)),
        waves=WAVES, budget=BUDGET, read_cap=READ_CAP, n_identity_reads=N_IDENTITY_READS, gates=GATE_RULES,
        gate_budgets=GATE_BUDGETS, gate_max_arms=GATE_MAX_ARMS,
        reads=dict(planned=[{k: r[k] for k in LIST_KEYS} for r in planned], n_planned=len(planned),
                   n_listed=len(listed),
                   per_wave={w: sum(r['wave'] == w for r in planned) for w in WAVES if w != GATED},
                   listed_per_wave={w: sum(r['wave'] == w for r in listed) for w in WAVES if w != GATED},
                   n_part_p=sum(r['wave'].startswith('P') for r in planned),
                   n_part_d=sum(r['wave'].startswith('D') for r in planned)),
        stopped=STOPPED,
        identities=dict(wiring=IDENTITY_WIRING, part_p=list(P_IDENTITIES), cell=CELL_IDENTITY,
                        criterion="0 differing spike counts and responses with APL on and off (the entry's)",
                        j_against=M.read_tag(FAMILY, POINTS['J'], PANEL, IDENTITY_WIRING),
                        cell_against=E174.read_tag(E174.Read(CELL, PANEL, IDENTITY_WIRING))),
        classes=CLASSES, outcomes=OUTCOMES, values_of_record=VALUES_OF_RECORD,
        thresholds=dict(bar=BAR, se_times=SE_TIMES, panel_bars=M.PANEL_BARS, stage_bars=M.STAGE_BARS,
                        curve_counts=list(CURVE_COUNTS), curve_seed=CURVE_SEED, curve_min_at_16=CURVE_MIN_AT_16,
                        curve_rise=CURVE_RISE, e184_bar=E184.BAR, e184_improve_se=E184.IMPROVE_SE),
        realism=list(REALISM), statements=list(STATEMENTS), open_points=list(OPEN_POINTS),
        locks=dict(e190=lk190['sha256'], e191=lk191['sha256'], e184=_sha256_file(E184.LOCK_COPY),
                   e174=_sha256_file(E174.LOCK_COPY), e171=_sha256_file(E171.LOCK_COPY),
                   e161=_sha256_file(E161.LOCK_PATH)),
        time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'spec_note', 'previous_lock_sha256')


def write_lock() -> dict:
    """The definitions (`lock_contents`) written to experiments/E192_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Once reads exist, a new lock may change only VOLATILE entries and the
    commits."""
    rec = lock_contents()
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        changed = sorted(k for k in set(old) | set(rec) if k not in VOLATILE and not k.endswith(('_commit', '_dirty'))
                         and json.dumps(old.get(k), sort_keys=True) != json.dumps(rec.get(k), sort_keys=True))
        if len(reads_table()) and changed:
            raise RuntimeError(f'reads exist and the new lock changes {changed}; amend it instead')
        rec['previous_lock_sha256'] = _sha256_file(LOCK_COPY)
    text = json.dumps(_js(rec), indent=1) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E192_lock.json committed with no uncommitted change, unless not `check_git`);
    results/.../lock.json must hold the same bytes, or the same lock with amendments appended (E190's `amended_from`).
    PermissionError otherwise. Its sha256 in 'sha256', the shared copy's in 'results_sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    fresh(out_dir())
    mine = LOCK_COPY.read_text()
    if not lock_path().exists() or not M.amended_from(lock_path().read_text(), mine):
        raise PermissionError(f'{lock_path()} is neither {LOCK_COPY.name} nor it amended')
    lock = json.loads(mine)
    lock['sha256'] = _sha256_file(LOCK_COPY)
    lock['results_sha256'] = _sha256_file(lock_path())
    return lock


# ---------------------------------------------------------------------------
# amendment a1: its rows, its starts, its writing

def a1_listed(lock: Mapping) -> List[dict]:
    """Amendment a1's listed rows as the lock holds them ([] without a1)."""
    return [dict(r) for r in ((lock.get(A1_KEY) or {}).get('reads') or {}).get('listed') or []]


def a1_planned_rows(profiles: Optional[Mapping[str, Mapping]] = None) -> List[dict]:
    """a1's 48 rows as the code plans them (pure on `profiles`): the planned rows stopped as 'P2_panels', in their
    order (the APL16 input, validation2, the mixtures; J then B; S then T), not stopped."""
    return [dict(r, stopped='') for r in planned_rows(profiles) if r['stopped'] == A1_STOPPED]


def a1_rows(lock: Mapping) -> List[dict]:
    """a1's rows as the lock holds them (`a1_listed`), each profile file's sha256 checked on hand; RuntimeError without
    a1."""
    if not has_a1(lock):
        raise RuntimeError('amendment a1 is not in the lock (--part amend-a1, then commit it)')
    rows = a1_listed(lock)
    _check_profiles(rows)
    return rows


def a1_section(path: Optional[Path] = None) -> str:
    """E192's entry in experiment_priorities.md from '*Amendment a1' to the end of its open points' table (the
    amendment's text as applied, under the Status line)."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E192\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E192')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    i = next((k for k, s in enumerate(body) if s.lstrip().startswith('*Amendment a1')), None)
    if i is None:
        raise RuntimeError(f"{p.name}: E192's entry has no '*Amendment a1'")
    h = next((k for k in range(i, len(body)) if 'open points, as ruled in amendment a1' in body[k]), None)
    j = len(body)
    if h is not None:
        j = h + 1
        while j < len(body) and not body[j].strip():
            j += 1
        while j < len(body) and body[j].lstrip().startswith('|'):
            j += 1
    return '\n'.join(body[i:j]).strip() + '\n'


def a1_starts(log=print) -> List[dict]:
    """The 24 starts of a1's path (no simulation): per held-out panel and wiring E136's saved A1 run through
    `fitted_panel_start` (its refusals), with its tag, its run.json's path and sha256, its APL-on and APL-off
    parameters, its two response counts (E161's `family_counts`) and its coordinates."""
    E161 = M._e161()
    out = []
    for panel in PANELS:
        for w in ALL_WIRINGS:
            p0, run = fitted_panel_start(w, panel)
            off, on = E161.family_counts(run)
            rj = next((f for f in run.files if str(f.get('path', '')).endswith(f'{run.tag}_run.json')), {})
            out.append(dict(tag=run.tag, panel=panel, wiring=w, run_json=rj.get('path'),
                            run_json_sha256=rj.get('sha256'), params=p0,
                            params_off={k: float(v) for k, v in (run.info.get('params_off') or {}).items()},
                            counts=dict(off=int(off), on=int(on)), size=int(run.conditions['on']['responses'].size),
                            coordinates={k: float(v) for k, v in (run.info.get('z') or {}).items()}))
            del run
            gc.collect()
        log(f'E192 a1: the starts on {panel} read ({len(out)} of {len(PANELS) * len(ALL_WIRINGS)})')
    return out


def a1_amendment(lock: Optional[Mapping] = None, log=print) -> dict:
    """Amendment a1 (viki 2026-12-20 02:19; planned by A1_PLANNER): its text as applied (sha256) and the planner's note
    (sha256), the path's words and rules, the 24 start runs (`a1_starts`), the 48 rows (the lock's stopped rows with
    their tags, `a1_planned_rows` the same), the three identities, the budgets, the classes and readings it changes,
    part D's gated panel reads, step 0, the open points as ruled, its statements."""
    lock = lock if lock is not None else require_lock()
    if has_a1(lock):
        raise RuntimeError('amendment a1 is in the lock already')
    sec = a1_section()
    note = H.shared_dir() / A1_NOTE
    stopped = [dict(r) for r in (lock.get('reads') or {}).get('planned') or [] if r.get('stopped') == A1_STOPPED]
    rows = [dict(r, stopped='') for r in stopped]
    mine = a1_planned_rows({**lock['points'], **lock['draws']})
    if [{k: r[k] for k in LIST_KEYS} for r in mine] != [{k: r[k] for k in LIST_KEYS} for r in rows] or len(rows) != 48:
        raise RuntimeError(f"a1's rows ({len(mine)}) are not the lock's {len(rows)} stopped rows")
    _check_profiles(rows)
    starts = a1_starts(log)
    against = {k: f'{FITTED}_{p}_{IDENTITY_WIRING}' for k, p in zip(A1_IDENTITIES, ('validation2', 'mixtures', APL16))}
    return _js(dict(
        id=A1_ID, words=("P2's 48 panel reads at the fitted model, each from E136's saved A1 run on its panel and "
                         "wiring; three identities on P3 gate them alone; the lock's open points ruled; five readings "
                         "of classes or letters changed"),
        text=dict(source=PRIORITIES, text=sec, sha256=_sha_text(sec)), planner=A1_PLANNER,
        planner_note=dict(path=A1_NOTE, sha256=_sha256_file(note) if note.exists() else None),
        replaces_stopped=A1_STOPPED,
        path=dict(function='hold_and_run_fitted_panel', start='fitted_panel_start', steps=list(A1_PATH),
                  rules=list(A1_PATH_RULES)),
        starts=starts,
        reads=dict(listed=[{k: r[k] for k in LIST_KEYS} for r in rows], n=len(rows), file=READ_LIST_A1,
                   order="the entry's: the APL16 input, validation2, the mixtures; J then B; S then T",
                   waits_on="part I, a1 in the committed lock, and a1's three identities exact"),
        identities=dict(wiring=IDENTITY_WIRING, which=list(A1_IDENTITIES), against=against,
                        rule=("every score 0 at all five sites through E190's point_weights in context A1 and "
                              "hold_and_run_fitted_panel against the start run; 0 differing spike counts and responses "
                              "with APL on and off; the hold's factors and parameters beside"),
                        gates=("a1's 48 rows alone; a failure drops them, and the score says so; it is not outcome "
                               "(z). The letters then read the family's pairs alone")),
        budgets=dict(budget=BUDGET, n_identity_reads=A1_N_IDENTITY_READS, read_cap=A1_READ_CAP, waves=A1_BUDGETS,
                     gate_budgets=GATE_BUDGETS, gated=A1_GATED_BUDGET,
                     rule=("each gate keeps its own limit; an arm is listed whole with its base; one that would pass "
                           f"{A1_GATED_BUDGET} is not listed, and the gates' record and the score name it")),
        classes=A1_CLASSES, readings=A1_READINGS,
        by_glomerulus_keys=[list(k) for k in A1_BY_GLOMERULUS_KEYS], e_key=list(A1_E_KEY),
        part_d=list(A1_PART_D), a1k0_refused=A1K0_REFUSED, step0=A1_STEP0, open_points=list(A1_OPEN_POINTS),
        statements=list(A1_STATEMENTS), time=_now(), host=_host()))


def _lock_text(rec: Mapping) -> str:
    return json.dumps(_js(rec), indent=1) + '\n'


def write_amendment(amendment: Mapping) -> dict:
    """An amendment written over the committed lock (E190's `amended_lock`: every entry of the lock before it kept byte
    for byte, one 'amendment_<id>' entry appended, with its writing) to experiments/E192_lock.json alone: commit it,
    then `copy_lock` (E190's `write_amendment` writes both copies at once; here the shared copy waits for the commit so
    that the lanes reading under the lock before it are checked to accept it first)."""
    old_text = LOCK_COPY.read_text()
    rec = M.amended_lock(json.loads(old_text), amendment, _sha256_file(LOCK_COPY))
    text = _lock_text(rec)
    if not text.startswith(old_text.rstrip()[:-1].rstrip()) or not M.amended_from(text, old_text):
        raise RuntimeError('the amendment would change an earlier entry of the lock')
    LOCK_COPY.write_text(text)
    return rec


def write_a1_amendment(log=print) -> dict:
    """Writes amendment a1 over the committed lock (refused once written)."""
    lock = require_lock()
    if has_a1(lock):
        raise RuntimeError('amendment a1 is in the lock already')
    return write_amendment(a1_amendment(lock, log))


def copy_lock(check_git: bool = True) -> str:
    """The committed lock copied to results/.../lock.json (through a temporary file), refused unless it is committed
    (with `check_git`) and the shared copy as it stands is the same or the lock before it (E190's `amended_from`: every
    earlier entry byte for byte, the new entries all amendments), so that a lane holding the shared copy's lock keeps
    accepting it. Returns the shared copy's sha256."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    mine = LOCK_COPY.read_text()
    fresh(out_dir())
    if lock_path().exists():
        cur = lock_path().read_text()
        if cur == mine:
            return _sha256_file(lock_path())
        if not M.amended_from(mine, cur):
            raise PermissionError(f'{LOCK_COPY.name} is not {lock_path()} amended: not copied')
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(mine)
    os.replace(tmp, lock_path())
    return _sha256_file(lock_path())


# ---------------------------------------------------------------------------
# names and loaders for E136's score functions

FITTED_NAME = 'A1-base'


def p_name(base: str, key: str) -> str:
    """A point's or draw's name at a base ('F-J', 'A1-B', 'F-Jd1')."""
    if base not in P_BASES or key not in LABELS:
        raise ValueError(f'{base=} {key=}')
    return f'{base}-{key}'


def d_name(context: str, arm: str) -> str:
    """A part D read set's name ('Fk1-D-c', 'C3141k0-base'; E191's `name_of` form)."""
    if context not in D_CONTEXTS or arm not in D_ARMS:
        raise ValueError(f'{context=} {arm=}')
    return f'{context}-{arm}'


def p_loader(base: str, label: str):
    """E136's loader of a part P label's runs at a base: this experiment's read where there is one, else E190's (its
    megamat reads of the points and draws: the family on the eight wirings, the fitted model on T)."""
    def load(pt, claw_after: bool = False):
        r = load_run(read_tag(base, label, pt.panel, pt.wiring))
        return r if r is not None else M.load_run(M.read_tag(base, label, pt.panel, pt.wiring))
    return load


def d_loader(context: str, arm: str):
    """E136's loader of a part D read set's runs."""
    def load(pt, claw_after: bool = False):
        return load_run(read_tag(context, arm, pt.panel, pt.wiring))
    return load


def fitted_loader():
    """E136's loader of the fitted model's own runs: on megamat E171's start of A1 (E136's A1 reads on T, its fit's
    evaluations on S), resolved now, outside `registered` (whose block points E136's out_dir, where E171 finds A1's fit
    record, at this experiment's folder); on a panel E136's saved A1 read (inside E136's measure, as the score's block
    sets it)."""
    mega = {}
    for w in ALL_WIRINGS:
        try:
            mega[w] = M._e171().start_of(FITTED, w, PANEL)[1]
        except (FileNotFoundError, ValueError):
            mega[w] = None

    def load(pt, claw_after: bool = False):
        F0 = M._e136()
        if pt.panel == PANEL:
            return mega.get(pt.wiring)
        return F0.load_read(F0.ReadPoint(FITTED, pt.panel, pt.wiring, None))
    return load


def all_loaders() -> Dict[str, object]:
    """Every name the score reads: part P's at both bases, part D's, and the fitted model's own."""
    out = {p_name(b, k): p_loader(b, LABELS[k]) for b in P_BASES for k in POINTS}
    out.update({p_name(FAMILY, d): p_loader(FAMILY, LABELS[d]) for d in DRAWS})
    out.update({d_name(c, a): d_loader(c, a) for c in D_CONTEXTS for a in D_ARMS})
    out[FITTED_NAME] = fitted_loader()
    return out


@contextlib.contextmanager
def registered(loaders: Mapping[str, object]):
    """E136's module (measure strength, E139's `e136`) with `loaders` registered as its variants and its outputs in this
    experiment's folder, for the block (E191's `registered` with this experiment's folder)."""
    with M._family_module() as F, F.paths(out=out_dir()):
        for n, ld in loaders.items():
            F.register_variant(n, ld)
        try:
            yield F
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)


# ---------------------------------------------------------------------------
# the score's pure functions

GATE_KEYS: Tuple[Tuple[str, str, str], ...] = tuple(N.PANEL_HOLD_BARS)
CARRY_KEYS: Tuple[Tuple[str, str, str], ...] = (('validation2', 'validation2', 'on'), ('mixtures', 'cmix', 'on'),
                                                ('apl16', 'apl16', 'on'))
KIWI_KEY: Tuple[str, str, str] = ('mixtures', 'kmix', 'on')
KIWI_SPREAD = 0.117
DRAW_KEYS: Tuple[Tuple[str, str, str], ...] = (('validation2', 'validation2', 'on'), ('apl16', 'apl16', 'on'),
                                               ('apl16', 'apl16', 'off'))


def key_name(key: Sequence[str]) -> str:
    return '/'.join(key)


def _mean_se(d: Sequence[float]) -> Tuple[float, float]:
    d = [float(x) for x in d]
    m = float(np.mean(d))
    se = float(np.std(d, ddof=1) / np.sqrt(len(d))) if len(d) > 1 else 0.0
    return m, se


def panel_changes(point_v: Mapping[Tuple[str, str, str], Mapping[str, float]],
                  base_v: Mapping[Tuple[str, str, str], Mapping[str, float]],
                  wirings: Optional[Sequence[str]] = None) -> Dict[str, dict]:
    """Per panel key of the class and the kiwi mixtures beside (pure on E136's `panel_values`): the per-wiring KC-soma
    errors of the point less its base's on the same wirings (`wirings`, else every wiring both read), their mean and
    standard error (SD over sqrt(n)); None where either side is not read on them."""
    out = {}
    for key in GATE_KEYS + (KIWI_KEY,):
        a, b = point_v.get(key) or {}, base_v.get(key) or {}
        ws = [w for w in (wirings if wirings is not None else a) if w in a and w in b]
        if not ws or (wirings is not None and len(ws) < len(wirings)):
            out[key_name(key)] = None
            continue
        d = [a[w] - b[w] for w in ws]
        m, se = _mean_se(d)
        out[key_name(key)] = dict(change=m, se=se, n=len(ws), changes=dict(zip(ws, d)),
                                  bar=N.PANEL_HOLD_BARS.get(key, KIWI_SPREAD))
    return out


def panel_classes(changes: Mapping[str, Optional[Mapping]], flags: Sequence[str]) -> dict:
    """The panel classes of a point or arm (pure): 'pays' (a gate panel's error worse beyond its bar; `pays_on` names
    which), 'keeps' (none worse beyond its bar and every band kept: no realism flag in `flags`), 'carries' (keeps, and
    validation2's, the control mixtures' or the APL16 somata's error with APL on lower beyond its bar; `carries_on`).
    Each with a firm version that no near-tie decides (a margin from the bar inside twice the change's standard error:
    `near_ties`). None while a gate panel is not read. The kiwi mixtures are beside (`kiwi_worse` against 0.117)."""
    gate = {key_name(k): changes.get(key_name(k)) for k in GATE_KEYS}
    if any(v is None for v in gate.values()):
        return dict(pays=None, keeps=None, carries=None, pays_firm=None, keeps_firm=None, carries_firm=None,
                    pays_on=[], carries_on=[], near_ties=[], bands_kept=None, read=False,
                    missing=[k for k, v in gate.items() if v is None])
    bands = not any(str(f) for f in flags)
    worse, worse_firm, better, better_firm, near = [], [], [], [], []
    for k, v in gate.items():
        bar, ch, se = float(v['bar']), float(v['change']), float(v['se'])
        if ch > bar:
            worse.append(k)
            if ch - bar > SE_TIMES * se:
                worse_firm.append(k)
        if abs(ch - bar) <= SE_TIMES * se:
            near.append(f'{k} worse')
        if tuple(k.split('/')) in CARRY_KEYS:
            if ch < -bar:
                better.append(k)
                if -bar - ch > SE_TIMES * se:
                    better_firm.append(k)
            if abs(ch + bar) <= SE_TIMES * se:
                near.append(f'{k} lower')
    keeps = bool(not worse and bands)
    keeps_firm = bool(keeps and not any(n.endswith(' worse') for n in near))
    kiwi = changes.get(key_name(KIWI_KEY))
    return dict(pays=bool(worse), pays_firm=bool(worse_firm), pays_on=worse, keeps=keeps, keeps_firm=keeps_firm,
                carries=bool(keeps and better), carries_firm=bool(keeps_firm and better_firm), carries_on=better,
                near_ties=near, bands_kept=bands, read=True,
                kiwi_worse=None if kiwi is None else bool(kiwi['change'] > KIWI_SPREAD))


def panel_class_label(c: Mapping) -> Optional[str]:
    """'carries', 'keeps the panels' or 'pays' (None while unread), for letter (d)."""
    if not c or c.get('read') is not True:
        return None
    return 'carries' if c.get('carries') else 'keeps the panels' if c.get('keeps') else 'pays' if c.get('pays') \
        else 'neither'


def by_glomerulus(point_v: Mapping[Tuple[str, str, str], Mapping[str, float]],
                  draws_v: Sequence[Mapping[Tuple[str, str, str], Mapping[str, float]]],
                  wirings: Sequence[str] = T_WIRINGS, keys: Sequence[Tuple[str, str, str]] = DRAW_KEYS,
                  require: Optional[Sequence[Tuple[str, str, str]]] = None) -> dict:
    """'By glomerulus on other odors' (pure): per panel key, against each draw, the per-wiring KC-soma error of the
    point less the draw's on `wirings`: beaten when the mean is below -bar and beyond twice its standard error; the key
    holds when every draw is beaten; the point is 'by glomerulus' where a key holds (OPEN_POINTS 'by_glomerulus'), or,
    with `require` (amendment a1: validation2 and the APL16 somata with APL on, A1_BY_GLOMERULUS_KEYS), where every
    required key holds (the others beside). None while a read is missing."""
    per = {}
    for key in keys:
        a = point_v.get(key) or {}
        rows = []
        for dv in draws_v:
            b = dv.get(key) or {}
            if not all(w in a and w in b for w in wirings):
                rows = None
                break
            m, se = _mean_se([a[w] - b[w] for w in wirings])
            rows.append(dict(diff=m, se=se, beaten=bool(m < -BAR and -m > SE_TIMES * se),
                             near_tie=bool(abs(m + BAR) <= SE_TIMES * se)))
        per[key_name(key)] = None if rows is None else dict(draws=rows, holds=bool(all(r['beaten'] for r in rows)))
    if any(v is None for v in per.values()) or not draws_v:
        return dict(by_glomerulus=None, per=per)
    if require is not None:
        return dict(by_glomerulus=bool(all(per[key_name(k)]['holds'] for k in require)), per=per,
                    required=[key_name(k) for k in require])
    return dict(by_glomerulus=bool(any(v['holds'] for v in per.values())), per=per)


def fails_draw_firmly(per: Optional[Mapping], key: Sequence[str] = A1_E_KEY) -> Optional[bool]:
    """Amendment a1's (e) on one point (pure on `by_glomerulus`'s 'per'): on validation2 the point fails to beat one of
    its draws outside a near-tie; None while unread."""
    k = (per or {}).get(key_name(key))
    if not k:
        return None
    return bool(any(not d['beaten'] and not d.get('near_tie') for d in k['draws']))


def panel_class_label_firm(c: Optional[Mapping]) -> Optional[str]:
    """A pair's panel class for amendment a1's (d), or None where it rests on a near-tie (pure): 'pays' firmly; else,
    with no near-tie of a panel's worsening, 'neither' (a band left) or, keeping the panels firmly, 'carries' firmly, or
    'keeps the panels' with no near-tie of a carry; None while unread."""
    if not c or c.get('read') is not True:
        return None
    near = list(c.get('near_ties') or [])
    if c.get('pays_firm'):
        return 'pays'
    if any(n.endswith(' worse') for n in near):
        return None
    if not c.get('keeps'):
        return 'neither' if not c.get('pays') else None
    if c.get('carries_firm'):
        return 'carries'
    if any(n.endswith(' lower') for n in near):
        return None
    return 'keeps the panels'


def fall_near_tie(r: Mapping) -> Optional[bool]:
    """Whether an arm's fall from its base rests on a near-tie (pure on E191's `arm_classes`): its change's margin from
    the bar inside twice its standard error on T against half b or half a; None while either is missing."""
    got = [(r.get('change_T_b'), r.get('se_T_b')), (r.get('change_T_a'), r.get('se_T_a'))]
    if any(c is None or not np.isfinite(float(c)) for c, _ in got):
        return None
    se = [float(s) if s is not None and np.isfinite(float(s)) else 0.0 for _, s in got]
    return bool(any(abs(float(c) + BAR) <= SE_TIMES * s for (c, _), s in zip(got, se)))


def adds_fitted_keeps_panels(mega_ok: Optional[bool], guard: Mapping, panels_ok: Optional[bool],
                             a1: bool = False) -> Optional[bool]:
    """'Adds to the fitted model and keeps its panels' of a fitted-model pair (pure): False where megamat is not below
    the fitted model's by the bar, a megamat stage is worse beyond its spread (E191's `guard_record` against the fitted
    model: 'stage_worse'; under amendment a1 over all views too, 'guard_worse'), or a panel pays; None while the panels
    are unread; else whether megamat is below."""
    worse = bool(guard.get('stage_worse')) or (a1 and bool(guard.get('guard_worse')))
    if mega_ok is False or worse or panels_ok is False:
        return False
    return None if panels_ok is None else bool(mega_ok)


def first_order_keep(r0: np.ndarray, A: np.ndarray, odors_of: Sequence[Tuple[str, ...]],
                     groups: Sequence[Sequence[str]], xs: Sequence[np.ndarray], x_full: np.ndarray) -> dict:
    """The first-order share kept on odors left out (pure on the map): with each group's step solved without its odors'
    entries, the first-order fall of the loss on the group's own entries (-(A_g^T r0_g) . x / |r0 over every group's
    entries|), pooled over the groups, over the same of the step solved on all odors. NaN where the all-odor step does
    not fall there."""
    r0 = np.asarray(r0, dtype=float)
    A = np.asarray(A, dtype=float)
    held = np.zeros(len(r0), dtype=bool)
    num = den = 0.0
    for g, x in zip(groups, xs):
        rows = np.array([bool(set(o) & set(g)) for o in odors_of], dtype=bool)
        held |= rows
        num += float(-(A[rows].T @ r0[rows]) @ np.asarray(x, dtype=float))
        den += float(-(A[rows].T @ r0[rows]) @ np.asarray(x_full, dtype=float))
    norm = float(np.linalg.norm(r0[held]))
    if norm <= 0:
        return dict(fall_groups=0.0, fall_all=0.0, share=float('nan'), n_entries=int(held.sum()))
    fg, fa = num / norm, den / norm
    return dict(fall_groups=fg, fall_all=fa, share=fg / fa if fa > 0 else float('nan'), n_entries=int(held.sum()))


def curve_groups(odors: Sequence[str], n_out: int, seed: int = CURVE_SEED) -> List[List[str]]:
    """The odors shuffled with `seed` (numpy's default_rng) and dealt into floor(len / n_out) groups of `n_out`."""
    order = list(np.random.default_rng(seed).permutation(list(odors)))
    return [order[i * n_out:(i + 1) * n_out] for i in range(len(odors) // n_out)]


def curve_rises(shares: Mapping[int, float], n_total: int = 17) -> Optional[bool]:
    """'The curve rises' (pure): the share kept at 16 training odors at least CURVE_MIN_AT_16 and above its value at 9
    by more than CURVE_RISE; None while either is missing or not finite. `shares` by the number of training odors."""
    a, b = shares.get(n_total - 1), shares.get(n_total - 8)
    if a is None or b is None or not (np.isfinite(a) and np.isfinite(b)):
        return None
    return bool(a >= CURVE_MIN_AT_16 and a - b > CURVE_RISE)


def lies_under(vals: Mapping, name: str, fitted: str = FITTED_NAME) -> dict:
    """'Lies under the fitted model by the bar' (pure on E189's reading values): the change of megamat's stage error
    from the fitted model's on T against half b and half a (E189's `fall_class`), both below -BAR; a near-tie where a
    margin is inside twice its standard error; None while a wiring is missing."""
    E189 = M._e189()
    out = {}
    for rd in ('T_b', 'T_a'):
        a, b = (vals.get(rd) or {}).get(name), (vals.get(rd) or {}).get(fitted)
        out[rd] = E189.fall_class(a, b) if a and b else dict(change=None, se=None)
    tb, ta = out['T_b'].get('change'), out['T_a'].get('change')
    if tb is None or ta is None:
        return dict(lies_under=None, change_fitted_T_b=tb, change_fitted_T_a=ta, near_tie=None)
    near = any(abs(float(out[rd]['change']) + BAR) <= SE_TIMES * float(out[rd]['se'] or 0.0) for rd in ('T_b', 'T_a'))
    return dict(lies_under=bool(tb < -BAR and ta < -BAR), change_fitted_T_b=tb, change_fitted_T_a=ta,
                se_fitted_T_b=out['T_b']['se'], se_fitted_T_a=out['T_a']['se'], near_tie=bool(near))


def adds_to_fitted(changes: Sequence[float], spread: float) -> dict:
    """E184's 'adds to the fitted model' (pure): the per-wiring changes on T against half b from the fitted model's own
    runs, their mean below -BAR and below minus E184's IMPROVE_SE times its `se_of` (the larger of half the family's
    spread and the SD over 2)."""
    E184 = M._e184()
    ch = [float(x) for x in changes]
    if not ch:
        return dict(adds=None)
    m = float(np.mean(ch))
    se = E184.se_of(ch, spread)
    return dict(adds=bool(m < -E184.BAR and m < -E184.IMPROVE_SE * se), change=m, se=se, spread=spread,
                near_tie=bool(abs(m + E184.BAR) <= SE_TIMES * se))


def choose_paired(R: Mapping[str, np.ndarray], bases: Mapping[str, str], rows: Optional[np.ndarray] = None
                  ) -> Tuple[Optional[str], float]:
    """The arm whose error over `rows` falls most below its own base's, and its fall; (None, 0) if none falls (pure;
    ties to the first arm by name). With one base it is E191's `choose_arm` (None for its base)."""
    best: Tuple[Optional[str], float] = (None, 0.0)
    for arm in sorted(bases):
        fall = N.err_of(R[bases[arm]], rows) - N.err_of(R[arm], rows)
        if fall > best[1]:
            best = (arm, float(fall))
    return best


def folds_by_choice_paired(Ra: Mapping[str, np.ndarray], Rb: Mapping[str, np.ndarray], bases: Mapping[str, str],
                           odors_of: Sequence[Tuple[str, ...]], folds: Sequence[Sequence[str]]) -> dict:
    """E191's 'holds on odors left out' with the arms as one choice, each against its own base (pure; E191's
    `folds_by_choice` where every arm has the same base): per fold the arm with the largest fall on the other folds'
    entries against half a (none if none falls), its fall on the fold's entries against half b; pooled over the folds
    (each fold's entries the chosen arm's residuals, against its base's) against what the arm chosen on all odors gives
    on the same entries. 'holds' when the pooled fall is at least half of it."""
    n = len(odors_of)
    chosen_all, fall_all_a = choose_paired(Ra, bases, np.ones(n, dtype=bool))
    some_base = next(iter(bases.values())) if bases else None
    ref = np.array(Rb[bases[chosen_all]] if chosen_all else Rb[some_base], dtype=float, copy=True)
    pooled, pooled0 = ref.copy(), ref.copy()
    held = np.zeros(n, dtype=bool)
    per = []
    for k, fo in enumerate(folds):
        out_k = N.fold_rows(odors_of, fo)
        arm, fall_a = choose_paired(Ra, bases, ~out_k)
        b = bases[arm] if arm else (bases[chosen_all] if chosen_all else some_base)
        pooled[:, out_k] = Rb[arm if arm else b][:, out_k]
        pooled0[:, out_k] = Rb[b][:, out_k]
        held |= out_k
        per.append(dict(fold=k, odors=list(fo), chosen=arm, fall_other_folds_a=fall_a,
                        fall_fold_b=N.err_of(Rb[b], out_k) - N.err_of(Rb[arm if arm else b], out_k)))
    if chosen_all is None:
        return dict(chosen_all=None, fall_all_a=0.0, folds=per, holds=None, keep_share=float('nan'))
    b_all = bases[chosen_all]
    l0f, lf = N.err_of(pooled0, held), N.err_of(pooled, held)
    l0, l1 = N.err_of(Rb[b_all], held), N.err_of(Rb[chosen_all], held)
    fall_folds, fall_all = l0f - lf, l0 - l1
    keep = fall_folds / fall_all if fall_all > 0 else float('nan')
    return dict(chosen_all=chosen_all, fall_all_a=fall_all_a, folds=per, loss0_folds_b=l0f, loss_folds_b=lf,
                loss0_b=l0, loss_chosen_b=l1, fall_folds_b=fall_folds, fall_chosen_b=fall_all, keep_share=keep,
                holds=None if not fall_all > 0 else bool(keep >= 0.5))


def grid_chance_paired(Ra: Mapping[str, np.ndarray], Ra_perm: Sequence[Mapping[str, np.ndarray]],
                       bases: Mapping[str, str], need: int = 19) -> dict:
    """E191's 'beyond the chance of the grid' with the arms as one choice, each against its own base (pure; E191's
    `grid_chance` where every arm has the same base)."""
    arm, fall = choose_paired(Ra, bases)
    perm = [choose_paired(Rp, bases) for Rp in Ra_perm]
    n_below = int(sum(fall > f for _, f in perm))
    return dict(chosen=arm, fall=fall, perm_chosen=[a for a, _ in perm], perm_falls=[f for _, f in perm],
                n_permutations=len(perm), n_below=n_below, beyond=None if arm is None else bool(n_below >= need))


def outcome_letters(identity_failed: bool, points: Sequence[Mapping], arms: Sequence[Mapping] = (),
                    curve: Optional[Mapping[str, Optional[bool]]] = None, flags: Sequence[str] = (),
                    cell_failed: bool = False, a1: bool = False, a1_dropped: bool = False,
                    open_panel_reads: int = 0) -> dict:
    """The outcome (pure on the score's rows): the first of (z), (a), (b), (c) that applies (None while none can be
    told), and the letters beside. `points` the part P rows (point, base, panel classes with their firm versions,
    'by_glomerulus' at the family), `arms` part D's rows (context, arm, falls, passes_guard, adds_fitted, lies_under,
    panels' keeps), `curve` per point whether it rises, `flags` every APL16 read's realism flag. A class decided only by
    a near-tie turns no letter (its firm version is read). With `cell_failed` D3 is dropped (the entry's fallback).
    With `a1` (a lock that holds amendment a1) `outcome_letters_a1` reads them."""
    if a1:
        return outcome_letters_a1(identity_failed, points, arms, curve, flags, cell_failed, a1_dropped,
                                  open_panel_reads)
    read = [p for p in points if p.get('read')]
    first = None
    if identity_failed:
        first = 'z'
    elif any(p.get('carries_firm') for p in read):
        first = 'a'
    elif any(p.get('keeps_firm') and not p.get('carries') for p in read):
        first = 'b'
    elif read and {p['point'] for p in read} >= set(POINTS) and all(p.get('pays_firm') for p in read):
        first = 'c'
    beside = []
    by = {(p['point'], p['base']): p for p in points}
    if any(panel_class_label(by.get((q, FAMILY)) or {}) and panel_class_label(by.get((q, FITTED)) or {}) and
           panel_class_label(by[(q, FAMILY)]) != panel_class_label(by[(q, FITTED)]) for q in POINTS):
        beside.append('d')
    if any(p.get('base') == FAMILY and p.get('by_glomerulus') is False for p in points):
        beside.append('e')
    if any(v for v in (curve or {}).values()):
        beside.append('f')
    d1 = [a for a in arms if D_CONTEXTS.get(a.get('context'), {}).get('wave') == 'D1' and a.get('arm') == GAIN_ARM]
    if any(a.get('falls') and a.get('passes_guard') for a in d1):
        beside.append('g')
    d2 = [a for a in arms if a.get('context') == 'A1k0' and a.get('arm') == GAIN_ARM]
    if any(a.get('adds_fitted') for a in d2):
        beside.append('h')
    d3 = [a for a in arms if D_CONTEXTS.get(a.get('context'), {}).get('start') == CELL_START]
    if any(a.get('lies_under') for a in d3):
        beside.append('i')
    if any(str(f) for f in flags):
        beside.append('j')
    return dict(first=first, beside=beside,
                h_inside_guard=(any(a.get('adds_fitted') and a.get('passes_guard') for a in d2)
                                if any(a.get('adds_fitted') is not None for a in d2) else None),
                i_holds=(any(a.get('lies_under') and a.get('passes_guard') and a.get('keeps') for a in d3)
                         if any(a.get('lies_under') is not None for a in d3) else None),
                d3_dropped=bool(cell_failed),
                near_ties=sorted({f"{p['point']} at {p['base']}: {n}" for p in read for n in p.get('near_ties') or []}))


def outcome_letters_a1(identity_failed: bool, points: Sequence[Mapping], arms: Sequence[Mapping] = (),
                       curve: Optional[Mapping[str, Optional[bool]]] = None, flags: Sequence[str] = (),
                       cell_failed: bool = False, a1_dropped: bool = False, open_panel_reads: int = 0) -> dict:
    """The outcome under amendment a1 (pure; A1_READINGS): the pairs are J and B at the family and at the fitted model
    (the family's alone with `a1_dropped`, a1's identities failed); no first letter but (z) while `open_panel_reads`
    listed panel reads of part P are open; (a) a pair carries firmly; (b) a pair keeps the panels firmly and does not
    carry firmly; (c) every pair is read and pays firmly. Beside: (d) a point's firm panel classes at the two bases
    differ (`panel_class_label_firm`), (e) a point at the family fails to beat a draw on validation2 outside a near-tie
    (`fails_draw_firmly`), (f) the curve, (g) a D1 gain arm falls outside a near-tie (`fall_near_tie`) and passes the
    guard, (h) A1k0's gain adds to the fitted model outside a near-tie, (i) an arm at the cell lies under the fitted
    model outside a near-tie on both halves, (j) a realism flag. (h)'s 'inside the guard' and (i)'s 'holds' read the
    guard against the fitted model ('passes_guard_fitted'). A pair with no class, or one that neither pays nor keeps,
    is named ('pairs_named'); under (a) or (b) the pairs that give it with their megamat class ('first_pairs'); the
    near-ties that turned no letter are named."""
    bases = (FAMILY,) if a1_dropped else P_BASES
    by = {(p['point'], p['base']): p for p in points}
    pairs = [by.get((q, b)) or dict(point=q, base=b, read=False) for q in POINTS for b in bases]
    read = [p for p in pairs if p.get('read')]
    first, blocked = None, None
    if identity_failed:
        first = 'z'
    elif open_panel_reads:
        blocked = f'{int(open_panel_reads)} listed panel reads of part P open'
    elif any(p.get('carries_firm') for p in read):
        first = 'a'
    elif any(p.get('keeps_firm') and not p.get('carries_firm') for p in read):
        first = 'b'
    elif read and len(read) == len(pairs) and all(p.get('pays_firm') for p in read):
        first = 'c'

    def megamat_class(p):
        if p['base'] == FAMILY:
            return dict(point=p['point'], base=p['base'], megamat_class='improves by rule 3',
                        holds=p.get('improves_by_rule_3'))
        return dict(point=p['point'], base=p['base'], megamat_class='adds to the fitted model and keeps its panels',
                    holds=p.get('adds_fitted_keeps_panels'))
    first_pairs = [megamat_class(p) for p in read if (first == 'a' and p.get('carries_firm')) or
                   (first == 'b' and p.get('keeps_firm') and not p.get('carries_firm'))]
    beside, near_letters = [], []
    if not a1_dropped:
        for q in POINTS:
            cf, ca = by.get((q, FAMILY)) or {}, by.get((q, FITTED)) or {}
            lf, la = panel_class_label_firm(cf), panel_class_label_firm(ca)
            if lf and la and lf != la:
                if 'd' not in beside:
                    beside.append('d')
            elif panel_class_label(cf) and panel_class_label(ca) and panel_class_label(cf) != panel_class_label(ca):
                near_letters.append(f'(d) {q}: {panel_class_label(cf)} at the family, {panel_class_label(ca)} at the '
                                    f'fitted model, resting on a near-tie')
    fam = [p for p in points if p.get('base') == FAMILY]
    if any(fails_draw_firmly(p.get('by_glomerulus_per')) for p in fam):
        beside.append('e')
    for p in fam:
        k = (p.get('by_glomerulus_per') or {}).get(key_name(A1_E_KEY)) or {}
        if any(not d['beaten'] and d.get('near_tie') for d in k.get('draws') or []):
            near_letters.append(f"(e) {p['point']}: a draw on validation2 not beaten inside a near-tie")
    if any(v for v in (curve or {}).values()):
        beside.append('f')
    d1 = [a for a in arms if D_CONTEXTS.get(a.get('context'), {}).get('wave') == 'D1' and a.get('arm') == GAIN_ARM]
    if any(a.get('falls') and a.get('passes_guard') and not a.get('falls_near_tie') for a in d1):
        beside.append('g')
    near_letters += [f"(g) {a.get('name') or a['context']}: its fall rests on a near-tie" for a in d1
                     if a.get('falls') and a.get('passes_guard') and a.get('falls_near_tie')]
    d2 = [a for a in arms if a.get('context') == 'A1k0' and a.get('arm') == GAIN_ARM]
    h_firm = [a for a in d2 if a.get('adds_fitted') and not a.get('adds_fitted_near_tie')]
    if h_firm:
        beside.append('h')
    near_letters += [f"(h) {a.get('name') or a['context']}: adds to the fitted model inside a near-tie" for a in d2
                     if a.get('adds_fitted') and a.get('adds_fitted_near_tie')]
    d3 = [a for a in arms if D_CONTEXTS.get(a.get('context'), {}).get('start') == CELL_START]
    i_firm = [a for a in d3 if a.get('lies_under') and not a.get('lies_under_near_tie', a.get('near_tie'))]
    if i_firm:
        beside.append('i')
    near_letters += [f"(i) {a.get('name') or a['context']}: lies under the fitted model inside a near-tie" for a in d3
                     if a.get('lies_under') and a.get('lies_under_near_tie', a.get('near_tie'))]
    if any(str(f) for f in flags):
        beside.append('j')
    named = []
    for p in pairs:
        lab = panel_class_label(p)
        if lab is None:
            named.append(f"{p['point']} at {p['base']}: no class" + (f" ({p['why']})" if p.get('why') else ''))
        elif lab == 'neither':
            named.append(f"{p['point']} at {p['base']}: neither pays nor keeps the panels")
    return dict(first=first, beside=beside, first_blocked=blocked, first_pairs=first_pairs,
                pairs=[f"{p['point']} at {p['base']}" for p in pairs], pairs_named=named,
                h_inside_guard=(any(a.get('passes_guard_fitted') for a in h_firm)
                                if any(a.get('adds_fitted') is not None for a in d2) else None),
                i_holds=(any(a.get('passes_guard_fitted') and a.get('keeps') for a in i_firm)
                         if any(a.get('lies_under') is not None for a in d3) else None),
                panels_not_read=sorted(str(a.get('name') or a['context']) for a in d3 if a.get('passes_guard')),
                d3_dropped=bool(cell_failed), a1_dropped=bool(a1_dropped),
                near_ties=sorted({f"{p['point']} at {p['base']}: {n}" for p in read for n in p.get('near_ties') or []}),
                near_ties_letters=near_letters)


# ---------------------------------------------------------------------------
# step 0 (no simulation)

def step0_curve(log=print) -> pd.DataFrame:
    """The curve over training odors (a lead): for J's and B's cells, E190's map at the family (`cell_map`, no
    simulation) and the ridge's first step (E190's `solve_candidates`, 'ridge') solved on all odors and without each
    group of n odors (`curve_groups`, n in CURVE_COUNTS), its first-order share kept on them (`first_order_keep`);
    E190's simulated four-fold shares of record beside."""
    E184 = M._e184()
    lk190 = M.require_lock(check_git=False)
    sc190 = {r['label']: r for r in _read_json(M.out_dir() / 'score.json').get('points') or []}
    rows = []
    for p, cell in POINT_CELLS.items():
        CM = M.cell_map(cell, M.BASE, with_all=False, lock=lk190)
        odors = E184.panel_odors_of(CM.odors)
        x0 = np.zeros(CM.k)
        R0 = M.target_r0(CM, 'true')
        x_full = M.solve_candidates(CM, x0, R0, CM.A, 'true')['ridge']['x']
        sim = ((sc190.get(POINTS[p]) or {}).get('folds') or {}).get('keep_share')
        for n in CURVE_COUNTS:
            groups = curve_groups(odors, n)
            xs = [M.solve_candidates(CM, x0, R0, CM.A, 'true', drop_odors=g)['ridge']['x'] for g in groups]
            k = first_order_keep(CM.r0, CM.A, CM.odors, groups, xs, x_full)
            rows.append(dict(point=p, cell=cell, n_out=n, n_train=len(odors) - n, n_groups=len(groups),
                             groups=groups, simulated_four_fold_share=sim, **k))
        log(f'E192 step 0 curve: {p} ({cell}) {[(r["n_train"], round(r["share"], 3)) for r in rows if r["point"] == p]}')
    return pd.DataFrame(rows)


def step0_who_pays(log=print) -> pd.DataFrame:
    """Who pays for the claws' gain (from E191's reads, no simulation): each megamat stage's error by view on the eight
    wirings for K0 with the gain at the claws (K0-D-c) and its base (K0-base), E189's `writeup_views` as E191's
    write-up wrote them (writeup_views_all8.csv)."""
    p = N.out_dir() / N.WRITEUP_VIEWS
    if not p.exists():
        raise FileNotFoundError(f"E191's {p.name} is not written (E191's --part writeup)")
    v = pd.read_csv(p)
    out = v[v['name'].isin(['K0-D-c', 'K0-base'])].reset_index(drop=True)
    log(f'E192 step 0 who pays: {len(out)} rows of E191\'s write-up views')
    return out


def step0_record(log=print) -> dict:
    """Of record (no simulation): the family's and the fitted model's megamat stage error at the readings (E189's
    `reading_scores`), their KC-soma errors on the held-out panels on the eight wirings (E136's `score_panels`), the
    family's spread over the eight wirings against half b (E184's), the bars and the spreads."""
    E189, F0 = M._e189(), M._e136()
    out = dict(bars=dict(panels=M.PANEL_BARS, stages=M.STAGE_BARS, bar=BAR, se_times=SE_TIMES, kiwi_spread=KIWI_SPREAD),
               levels={}, panels={})
    with registered({FITTED_NAME: fitted_loader()}) as F:
        for rd in ('T_b', 'T_a', 'all8'):
            _, lv, _ = E189.reading_scores(F, [F0.FAMILY, FITTED_NAME], rd)
            out['levels'][rd] = lv
        out['family_spread_all8_b'] = family_spread(F)
        for n, arm in ((F0.FAMILY, F0.FAMILY), (FITTED, FITTED)):
            pv = F.panel_values(F.score_panels(arm, wirings=list(ALL_WIRINGS)), arm)
            out['panels'][n] = {key_name(k): dict(mean=float(np.mean(list(v.values()))) if v else None, n=len(v),
                                                  by_wiring=v) for k, v in pv.items()}
    log(f"E192 step 0 record: levels {{rd: {{n: v.get('stage')}}}} = "
        f"{ {rd: {n: round(v.get('stage', np.nan), 3) for n, v in lv.items()} for rd, lv in out['levels'].items()} }")
    return out


def family_spread(F) -> float:
    """E184's spread: the SD over the eight wirings of the family's megamat stage error against half b."""
    F0 = M._e136()
    stages = F0.LOSS_STAGES
    sc = F.score_megamat(F0.FAMILY, stages, 'held', list(ALL_WIRINGS))
    v = F.megamat_values(sc, stages, list(ALL_WIRINGS))
    return float(np.std([float(v[w]['stage']) for w in ALL_WIRINGS], ddof=1))


def part_step0(log=print, parts: Sequence[str] = ('curve', 'pays', 'record')) -> dict:
    """Step 0 (no simulation): the curve over training odors (step0_curve.csv), who pays for the claws' gain
    (step0_who_pays.csv), and of record every base's panel errors, the bars and the spreads; step0.json the summary."""
    t0 = time.time()
    rec = dict(time=_now(), host=_host(), **_commits())
    if 'curve' in parts:
        cv = step0_curve(log)
        _write_csv(cv, 'step0_curve.csv')
        rec['curve'] = {p: {int(r['n_train']): r['share'] for r in cv[cv['point'] == p].to_dict('records')}
                        for p in POINTS}
        rec['curve_rises'] = {p: curve_rises(v) for p, v in rec['curve'].items()}
        rec['simulated_four_fold'] = {p: cv[cv['point'] == p]['simulated_four_fold_share'].iloc[0] for p in POINTS}
    if 'pays' in parts:
        wp = step0_who_pays(log)
        _write_csv(wp, 'step0_who_pays.csv')
        rec['who_pays'] = wp[wp['column'].isin(['error', 'view_strength'])][
            ['name', 'stage', 'column', 'value', 'family', 'change', 'se']].to_dict('records')
    if 'record' in parts:
        rec['record'] = step0_record(log)
    rec['seconds'] = round(time.time() - t0, 1)
    old = _read_json(out_dir() / 'step0.json')
    _write_json(out_dir() / 'step0.json', dict(old, **rec))
    log(f'E192 step 0: {sorted(k for k in rec if k not in ("time", "host"))} in {rec["seconds"]:.0f} s; the curve '
        f'rises: {rec.get("curve_rises")}')
    return rec


# ---------------------------------------------------------------------------
# the score (no simulation)

def entries_dir() -> Path:
    d = out_dir() / 'entries'
    d.mkdir(parents=True, exist_ok=True)
    return d


def entry_values(name: str, loader, wiring: str, half: str) -> Optional[np.ndarray]:
    """A name's strength entries on a wiring against a half's references ('fit' half a, 'held' half b), aligned to
    E184's `base_frame(half)` (E184's `read_entries`; E191's `entry_values` with this experiment's loaders), cached in
    entries/<name>_<wiring>_<half>.parquet; None while the run is not saved."""
    E184 = M._e184()
    E0 = E184.base_frame(half)
    p = entries_dir() / f'{name}_{wiring}_{half}.parquet'
    if p.exists():
        return pd.read_parquet(p)['value'].reindex(E0.frame.index).to_numpy(dtype=float)
    run = loader(SimpleNamespace(panel=PANEL, wiring=wiring))
    if run is None:
        return None
    E = E184.read_entries({wiring: run}, half, stages=E0.stages)
    v = E.frame[wiring].reindex(E0.frame.index)
    M._put_parquet(pd.DataFrame({'value': v}), p)
    return v.to_numpy(dtype=float)


def d_choice(loaders: Mapping[str, object], log=print) -> Optional[dict]:
    """Part D's arms as one choice on T (`folds_by_choice_paired`, `grid_chance_paired`): each gain arm against its
    context's linear base, from their entries (E184's frames: half a with E136's 20 permuted references, half b); the
    contexts whose reads are all in; None while none is."""
    E184 = M._e184()
    Ea, Eb = E184.base_frame('fit'), E184.base_frame('held')
    vals_a, vals_b, bases = {}, {}, {}
    for ctx in D_CONTEXTS:
        got = {}
        for arm in D_ARMS:
            n = d_name(ctx, arm)
            va = [entry_values(n, loaders[n], w, 'fit') for w in T_WIRINGS]
            vb = [entry_values(n, loaders[n], w, 'held') for w in T_WIRINGS]
            if any(v is None for v in va + vb):
                got = None
                break
            got[n] = (va, vb)
        if not got:
            continue
        for n, (va, vb) in got.items():
            vals_a[n], vals_b[n] = va, vb
        bases[d_name(ctx, GAIN_ARM)] = d_name(ctx, LINEAR)
    if not bases:
        return None
    Ra = {a: N.residual_matrix(v, Ea) for a, v in vals_a.items()}
    Rb = {a: N.residual_matrix(v, Eb) for a, v in vals_b.items()}
    Rp = [{a: N.residual_matrix(v, Ea, mean=Ea.perm_means[i]) for a, v in vals_a.items()} for i in sorted(Ea.perm_means)]
    lock = require_lock(check_git=False)
    fc = folds_by_choice_paired(Ra, Rb, bases, Ea.odors_of(), lock['e190']['folds'])
    gc_ = grid_chance_paired(Ra, Rp, bases)
    log(f'E192 score: part D as one choice over {sorted(bases)}: chosen {fc["chosen_all"]}, keep '
        f'{fc.get("keep_share")}; grid {gc_["n_below"]} of {gc_["n_permutations"]}')
    return dict(arms=sorted(bases), folds=fc, grid=gc_)


def panel_odor_entries(F, name: str, panel: str, wirings: Sequence[str]) -> pd.DataFrame:
    """Each panel's strength entries by odor (a reading beside, choosing nothing): per KC-soma population key of the
    panel and wiring, each strength part's entry per odor, (the model's part less the flies' mean) over the part's
    one-fly unit, as E136's `score_panels` reads the runs (its references and seeds); the APL16 entries marked by
    whether the odor is one of megamat's twelve (a lead). Empty where a run is missing."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as P
    from kcq import stage_readings as R
    flies = R.FlyCache()
    lock = R.require_lock()
    runs = [F.load_read(F.ReadPoint(name, panel, w, None)) for w in wirings]
    if any(r is None for r in runs):
        return pd.DataFrame()
    reads = {w: R.read_run(r, stages=['kc_soma'], lock=lock, flies=flies, seed_index=F.seed_index(w))
             for w, r in zip(wirings, runs)}
    rows = []
    mega = set(H.MEGAMAT12)
    for key in sorted({k for rd in reads.values() for k in rd.populations}):
        st, pan, cond = key
        fl = flies.get(key)
        if fl is None:
            continue
        fp, have = B.fly_side_read(fl)
        od = [o for o in reads[wirings[0]].populations[key].values.columns if o in set(have)]
        ref = P.fly_reference(fp, od, B.breadth_edges(len(od)), parts=F.measure_parts(F.MEASURES[F.MEASURE]))
        for w in wirings:
            v = P.population_views(reads[w].populations[key], ref.odors, ref.breadth_edges, list(ref.parts))
            for q, m in ref.mean.items():
                if not q.startswith('strength/') or q not in v:
                    continue
                e = (v[q].reindex(m.index) - m) / float(ref.one_fly[q])
                rows += [dict(name=name, input=panel, stage=st, panel=pan, condition=cond, wiring=w, part=q,
                              odor=str(o), entry=float(x), megamat_odor=H.odor_abbrev(str(o)) in mega)
                         for o, x in e.items()]
    return pd.DataFrame(rows)


def apl16_split(entries: pd.DataFrame) -> List[dict]:
    """The APL16 panel's strength entries split into megamat's twelve odors and the other four (pure): per name,
    condition and part, the root mean square of the entries over the wirings in each group."""
    if entries is None or not len(entries):
        return []
    x = entries[entries['input'] == APL16]
    out = []
    for (n, c, q), g in x.groupby(['name', 'condition', 'part']):
        out.append(dict(name=n, condition=c, part=q,
                        rms_megamat12=float(np.sqrt(np.mean(g[g['megamat_odor']]['entry'] ** 2))),
                        rms_other4=float(np.sqrt(np.mean(g[~g['megamat_odor']]['entry'] ** 2)))))
    return out


def _done_all(tags: Sequence[str], done: set) -> bool:
    return bool(tags) and all(t in done for t in tags)


def _flags_of(ar: pd.DataFrame) -> List[str]:
    return [str(f) for f in ar['realism_flag'].fillna('').astype(str) if str(f) not in ('', 'nan', 'None', 'False')] \
        if len(ar) and 'realism_flag' in ar else []


def open_panel_reads(lock: Mapping, done: set, a1_dropped: bool = False) -> List[str]:
    """Amendment a1's 'open' panel reads of part P (pure on the lock and the reads done): the tags of the lock's planned
    panel reads of P1, P2 and P3 that are not stopped, with a1's 48 unless they are dropped (`a1_dropped`), that are not
    done. a1's rows count whether listed yet or not, so no first letter is read on the family's pairs before them."""
    rows = [r for r in (lock.get('reads') or {}).get('planned') or []
            if str(r['wave']) in ('P1', 'P2', 'P3') and str(r['panel']) != PANEL and not r.get('stopped')]
    if has_a1(lock) and not a1_dropped:
        rows += a1_listed(lock)
    return [str(r['tag']) for r in rows if str(r['tag']) not in done]


def part_score(log=print) -> dict:
    """The score (no simulation): for J and B at each base, megamat's values against the base (T against both halves,
    the eight wirings), the panel classes (`panel_classes`: pays, keeps the panels, carries), 'by glomerulus on other
    odors' against the draws, E139's class on the eight wirings with the panels at the family ('improves by rule 3'),
    'adds to the fitted model and keeps its panels' at the fitted model; for part D's arms E191's classes
    (`arm_classes`), 'lies under the fitted model', E184's 'adds to the fitted model', part D as one choice
    (`d_choice`), the guard for arms read on S; the bands and the APL effect (E139's calibrated readout) for every APL16
    read; the readings beside (each panel's strength entries by odor, the APL16 split, the co-response and the share
    of APL's inhibition at the boutons for part D, each read's factor on APL); the outcome letters (`outcome_letters`).
    Under a lock that holds amendment a1 (A1_READINGS): the fitted model's pairs read on a1's panel reads (dropped if
    a1's identities failed), 'by glomerulus' on validation2 and the APL16 somata with APL on both, 'adds to the fitted
    model and keeps its panels' false on a view worse too, the guard against the fitted model beside for the arms at the
    fitted model and at the cell, a linear arm at A1k0 read on its panels against the fitted model, the near-ties of
    the falls, of 'adds to the fitted model' and of 'lies under', and no first letter while a listed panel read of
    part P is open. Writes score.json, score_points.csv, score_arms.csv, score_apl16.csv, score_panel_entries.csv."""
    from experiments import E139_normalization_ladder as E139
    t0 = time.time()
    lock = require_lock(check_git=False)
    a1 = has_a1(lock)
    a1_state = identity_state(lock, A1_IDENTITIES) if a1 else None
    a1_dropped = a1_state == 'failed'
    E189, F0 = M._e189(), M._e136()
    rl = read_list(lock)
    rt = reads_table()
    rti = rt.set_index('tag') if len(rt) else pd.DataFrame()
    done = set(rt['tag'].astype(str))
    done190 = set(M.reads_table()['tag'].astype(str))
    loaders = all_loaders()
    step0 = _read_json(out_dir() / 'step0.json')
    pnames = [p_name(b, k) for b in P_BASES for k in POINTS]
    dnames = [d_name(c, a) for c in D_CONTEXTS for a in D_ARMS]
    names = pnames + [p_name(FAMILY, d) for d in DRAWS] + dnames + [FITTED_NAME]
    points, arms, apl_rows, entries = [], [], [], []
    with registered(loaders) as F:
        vals, level = {}, {}
        for rd in ('T_b', 'T_a', 'all8'):
            v, lv, _ = E189.reading_scores(F, [F0.FAMILY, *names], rd)
            vals[rd], level[rd] = v, lv
        spread = family_spread(F)
        pv: Dict[str, dict] = {}

        def panels_of(n: str, ws: Sequence[str]) -> dict:
            k = (n, tuple(ws))
            if k not in pv:
                pv[k] = F.panel_values(F.score_panels(n, wirings=list(ws)), n)
            return pv[k]
        base_panels = {FAMILY: F0.FAMILY, FITTED: FITTED}
        # part P
        for b in P_BASES:
            for q in POINTS:
                n = p_name(b, q)
                bn = F0.FAMILY if b == FAMILY else FITTED_NAME
                r = dict(point=q, base=b, name=n, label=POINTS[q])
                for rd in ('T_b', 'T_a', 'all8'):
                    a, bb = (vals.get(rd) or {}).get(n), (vals.get(rd) or {}).get(bn)
                    fc = E189.fall_class(a, bb) if a and bb else {}
                    r.update({f'change_{rd}': fc.get('change'), f'se_{rd}': fc.get('se'),
                              f'level_{rd}': ((level.get(rd) or {}).get(n) or {}).get('stage')})
                ptags = [read_tag(b, POINTS[q], pn, w) for pn in PANELS for w in ALL_WIRINGS]
                got = [rti.loc[t] for t in ptags if len(rti) and t in rti.index]
                r['apl_factor'] = float(np.mean([float(g['apl_factor']) for g in got])) if got else None
                r['at_bound'] = any(str(g.get('at_bound_apl')).lower() == 'true' or
                                    str(g.get('at_bound_thr')).lower() == 'true' for g in got)
                flags = []
                if _done_all(ptags, done) and not r['at_bound']:
                    ch = panel_changes(panels_of(n, ALL_WIRINGS), panels_of(base_panels[b], ALL_WIRINGS),
                                       list(ALL_WIRINGS))
                    flags = _flags_of(F.apl16_rows(n))
                    r.update(panel_changes=ch, flags=flags, **panel_classes(ch, flags))
                else:
                    if r['at_bound']:
                        why = 'a hold ended at a bound: no class'
                    elif b == FITTED and not a1:
                        why = 'stopped: ' + STOPPED['P2_panels'][:100] + '...'
                    elif b == FITTED and a1_dropped:
                        why = "dropped: a1's identities failed (not outcome (z))"
                    else:
                        why = 'panel reads not all in'
                    r.update(panel_classes({}, []), read=False, why=why)
                if b == FAMILY:
                    dtags = [read_tag(FAMILY, LABELS[d], pn, w) for d in DRAWS if DRAWS[d][0] == q
                             for pn in DRAW_PANELS for w in T_WIRINGS]
                    if _done_all(dtags, done) and _done_all(ptags, done):
                        bg = by_glomerulus(panels_of(n, T_WIRINGS),
                                           [panels_of(p_name(FAMILY, d), T_WIRINGS) for d in DRAWS if DRAWS[d][0] == q],
                                           require=A1_BY_GLOMERULUS_KEYS if a1 else None)
                        r.update(by_glomerulus=bg['by_glomerulus'], by_glomerulus_per=bg['per'])
                        if a1:
                            r['fails_draw_validation2'] = fails_draw_firmly(bg['per'])
                    else:
                        r.update(by_glomerulus=None)
                    if r.get('read'):
                        e8 = E189.eight_classes(F, [n], with_panels=True)[n]
                        r.update(e139_class=e8.get('cls'), improves_by_rule_3=None if e8.get('cls') is None
                                 else e8.get('cls') == 'holds', e139_improves=e8.get('improves'))
                else:
                    s_tags = [read_tag(FITTED, POINTS[q], PANEL, w) for w in S_WIRINGS]
                    t_tags = [M.read_tag(FITTED, POINTS[q], PANEL, w) for w in T_WIRINGS]
                    if _done_all(s_tags, done) and _done_all(t_tags, done190):
                        g = N.guard_record(F, n, ALL_WIRINGS, FITTED_NAME)
                        lower = r.get('change_all8')
                        mega_ok = None if lower is None else bool(lower < -BAR)
                        r.update(guard_vs_fitted=g, megamat_below_fitted=mega_ok,
                                 stage_worse_vs_fitted=g.get('stage_worse'), view_worse_vs_fitted=g.get('guard_worse'))
                        panels_ok = None if not r.get('read') else bool(not r.get('pays'))
                        r['adds_fitted_keeps_panels'] = adds_fitted_keeps_panels(mega_ok, g, panels_ok, a1)
                points.append(r)
        # part D
        for ctx in D_CONTEXTS:
            for arm in D_ARMS:
                n = d_name(ctx, arm)
                tags = [read_tag(ctx, arm, PANEL, w) for w in T_WIRINGS]
                got = [rti.loc[t] for t in tags if len(rti) and t in rti.index]
                at_bound = any(str(g.get('at_bound_apl')).lower() == 'true' or
                               str(g.get('at_bound_thr')).lower() == 'true' for g in got)
                r = dict(context=ctx, arm=arm, name=n, wave=D_CONTEXTS[ctx]['wave'], start=D_CONTEXTS[ctx]['start'],
                         exponent=D_CONTEXTS[ctx]['exponent'], n_read=len(got), at_bound=at_bound)
                if arm == GAIN_ARM:
                    r.update({k: v for k, v in N.arm_classes(vals, ctx, arm, at_bound).items()
                              if k not in ('context', 'arm')})
                    if a1:
                        r['falls_near_tie'] = fall_near_tie(r) if r.get('falls') is not None else None
                r.update(lies_under(vals, n))
                if a1:
                    r['lies_under_near_tie'] = r.get('near_tie')
                ch = [float(vals['T_b'][n][w]['stage']) - float(vals['T_b'][FITTED_NAME][w]['stage'])
                      for w in T_WIRINGS] if n in (vals.get('T_b') or {}) and FITTED_NAME in (vals.get('T_b') or {}) \
                    else []
                af = adds_to_fitted(ch, spread) if len(ch) == len(T_WIRINGS) and not at_bound else dict(adds=None)
                r.update(adds_fitted=af.get('adds'), adds_fitted_change=af.get('change'), adds_fitted_se=af.get('se'))
                if a1:
                    r['adds_fitted_near_tie'] = af.get('near_tie')
                r.update(apl_factor=float(np.mean([float(g['apl_factor']) for g in got])) if got else None,
                         co_error=float(np.mean([float(g['co_error']) for g in got if pd.notna(g.get('co_error'))]))
                         if got and all('co_error' in g.index for g in got) else None)
                shares = [N.bouton_share(load_run(t), w) for t, w in zip(tags, T_WIRINGS) if t in done]
                ok = [x for x in shares if x is not None]
                r['bouton_share'] = float(np.mean(ok)) if ok else None
                if all(read_tag(ctx, arm, PANEL, w) in done for w in S_WIRINGS) and len(got) == len(T_WIRINGS):
                    g8 = N.guard_record(F, n, ALL_WIRINGS)
                    r.update(passes_guard=g8.get('improves'), e139_class=g8.get('cls'),
                             guard_vs_base=N.guard_record(F, n, ALL_WIRINGS, d_name(ctx, LINEAR))
                             if arm == GAIN_ARM else None)
                    if a1 and D_CONTEXTS[ctx]['start'] in (FITTED, CELL_START):
                        # a1: 'inside the guard' and 'holds' at the fitted model and at the cell read E139's class
                        # with the fitted model in the family's place; the gate to the panels keeps passes_guard
                        gf = N.guard_record(F, n, ALL_WIRINGS, FITTED_NAME)
                        r.update(guard_vs_fitted=gf, passes_guard_fitted=gf.get('improves'),
                                 e139_class_vs_fitted=gf.get('cls'))
                ptags = [read_tag(ctx, a, pn, w) for a in (arm, LINEAR) for pn in PANELS for w in T_WIRINGS]
                if _done_all(ptags, done):
                    lin_base = (base_panels[FITTED] if a1 and D_CONTEXTS[ctx]['start'] == FITTED
                                else base_panels[FAMILY])
                    chp = panel_changes(panels_of(n, T_WIRINGS), panels_of(d_name(ctx, LINEAR) if arm == GAIN_ARM
                                                                           else lin_base, T_WIRINGS),
                                        list(T_WIRINGS))
                    fl = _flags_of(F.apl16_rows(n))
                    r.update(panel_changes=chp, **{k: v for k, v in panel_classes(chp, fl).items() if k != 'read'})
                arms.append(r)
        # every APL16 read: the bands and the APL effect (E139's calibrated readout)
        for n in names:
            if n == FITTED_NAME:
                continue
            ar = F.apl16_rows(n)
            for x in ar.to_dict('records'):
                run = F.load_read(F.ReadPoint(n, APL16, x['wiring'], None))
                eff = E139.apl_effect_parts(E139.run_outputs(run)) if run is not None else {}
                apl_rows.append(dict(name=n, **{k: v for k, v in x.items() if k != 'arm'},
                                     **{f'cal_{k}': v for k, v in eff.items()}))
                if isinstance(x.get('realism_flag'), str) and x['realism_flag']:
                    log(f"Realism flag: {n} on the APL16 input, {x['wiring']}: {x['realism_flag']}")
        # beside: each panel's strength entries by odor for the points at the family
        for q in POINTS:
            n = p_name(FAMILY, q)
            for pn in PANELS:
                try:
                    entries.append(panel_odor_entries(F, n, pn, list(ALL_WIRINGS)))
                except Exception as e:      # a reading beside; the score names what it could not read
                    log(f'E192 score: {n} {pn} entries by odor not read ({type(e).__name__}: {e})')
    ch_d = d_choice(loaders, log)
    if ch_d:
        for r in arms:
            if r['arm'] == GAIN_ARM and r['name'] in ch_d['arms']:
                r['holds_odors'] = ch_d['folds']['holds'] if r['name'] == ch_d['folds']['chosen_all'] else None
                r['beyond_chance'] = ch_d['grid']['beyond'] if r['name'] == ch_d['grid']['chosen'] else None
    curve = step0.get('curve_rises') or {}
    flags = [str(x.get('realism_flag')) for x in apl_rows if isinstance(x.get('realism_flag'), str)
             and x['realism_flag']]
    id_failed = identity_state(lock) == 'failed'
    cell_failed = identity_state(lock, (CELL_IDENTITY,)) == 'failed'
    open_p = open_panel_reads(lock, done, a1_dropped) if a1 else []
    letters = outcome_letters(id_failed, points, arms, curve, flags, cell_failed, a1=a1, a1_dropped=a1_dropped,
                              open_panel_reads=len(open_p))
    _write_csv(pd.DataFrame(points), 'score_points.csv')
    _write_csv(pd.DataFrame(arms), 'score_arms.csv')
    if apl_rows:
        _write_csv(pd.DataFrame(apl_rows), 'score_apl16.csv')
    ent = pd.concat([e for e in entries if len(e)], ignore_index=True) if any(len(e) for e in entries) else None
    if ent is not None:
        _write_csv(ent, 'score_panel_entries.csv')
    rec = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], letters=letters, outcomes=OUTCOMES,
               identity=identity_state(lock), identity_cell=identity_state(lock, (CELL_IDENTITY,)),
               d3=('dropped: the cell did not return E174\'s saved read through E191\'s hold (the entry\'s fallback)'
                   if cell_failed else None),
               stopped=STOPPED, family_spread_all8_b=spread, levels=level, part_d_choice=ch_d,
               apl16_split=apl16_split(ent), curve_rises=curve, n_points=len(points), n_arms=len(arms),
               n_apl16_reads=len(apl_rows), seconds=round(time.time() - t0, 1), **_commits())
    if a1:
        gates = (_read_json(gates_path()) or {}).get('gates') or {}
        rec['a1'] = dict(identities=a1_state, dropped=(("P2's panel reads dropped: a1's identities failed (not "
                                                        "outcome (z)); the letters read the family's pairs alone")
                                                       if a1_dropped else None),
                         open_panel_reads=open_p, readings=A1_READINGS,
                         gates_not_listed={g: x.get('not_listed') for g, x in gates.items() if x.get('not_listed')},
                         gates_refused={g: x.get('refused') for g, x in gates.items() if x.get('refused')})
    _write_json(out_dir() / 'score.json', rec)
    log(f"E192 score: outcome {letters['first']} (beside {letters['beside']})"
        + (f" [{letters['first_blocked']}]" if letters.get('first_blocked') else '')
        + f"; near-ties {letters['near_ties']}; {len(apl_rows)} APL16 reads, {len(flags)} flagged; "
        f"{rec['seconds']:.0f} s")
    return rec


# ---------------------------------------------------------------------------
# the gated reads (part D)

GATES_FILE = 'gates.json'


def gates_path() -> Path:
    return out_dir() / GATES_FILE


def gate_rows(arms: Sequence[Mapping], a1: bool = False, listed_before: Optional[Mapping[str, str]] = None
              ) -> Dict[str, dict]:
    """The gated reads each gate lists from the score's arm rows (pure; GATE_RULES): 'other_wirings', the arms that
    fall on T against both halves or lie under the fitted model by the bar (not at a bound), at most four, the largest
    falls below the fitted model on T against half b first, each on S with its context's linear base where the arm is
    the gain; 'panels', of the arms read on S, those that pass the guard, at most two, on the three panels on T with
    their bases, in the family's contexts only (the others are named in 'refused'). With `a1` (amendment a1,
    `gate_rows_a1`): whole arms, at most 77 gated reads in all."""
    if a1:
        return gate_rows_a1(arms, listed_before)
    out: Dict[str, dict] = {}
    ok = [a for a in arms if not a.get('at_bound')]
    cand = [a for a in ok if a.get('falls') is True or a.get('lies_under') is True]
    cand.sort(key=lambda a: (float(a.get('change_fitted_T_b') if a.get('change_fitted_T_b') is not None else 0.0),
                             a['name']))
    op = cand[:GATE_MAX_ARMS['other_wirings']]
    rows, listed = [], set()
    for a in op:
        for arm in ((a['arm'], LINEAR) if a['arm'] == GAIN_ARM else (a['arm'],)):
            for w in S_WIRINGS:
                r = _row(GATED, 'arm', a['context'], D_CONTEXTS[a['context']]['start'], a['context'], arm, PANEL, w,
                         arm=arm)
                if r['tag'] not in listed:
                    listed.add(r['tag'])
                    rows.append(dict(r, gate='other_wirings'))
    out['other_wirings'] = dict(arms=[a['name'] for a in op], rows=rows[:GATE_BUDGETS['other_wirings']],
                                cut=max(0, len(rows) - GATE_BUDGETS['other_wirings']))
    guard = [a for a in ok if a.get('passes_guard') is True]
    guard.sort(key=lambda a: (float(a.get('change_fitted_T_b') if a.get('change_fitted_T_b') is not None else 0.0),
                              a['name']))
    op2 = guard[:GATE_MAX_ARMS['panels']]
    rows2, refused = [], []
    for a in op2:
        if D_CONTEXTS[a['context']]['start'] != FAMILY:
            refused.append(dict(arm=a['name'], why=f"no panel path in {a['context']} (E171 starts the fitted model on "
                                                    f"megamat only; E174 read the cell on panels for its named cells)"))
            continue
        for arm in ((a['arm'], LINEAR) if a['arm'] == GAIN_ARM else (a['arm'],)):
            for pn in PANELS:
                for w in T_WIRINGS:
                    r = _row(GATED, 'arm', a['context'], FAMILY, a['context'], arm, pn, w, arm=arm)
                    if r['tag'] not in listed:
                        listed.add(r['tag'])
                        rows2.append(dict(r, gate='panels'))
    out['panels'] = dict(arms=[a['name'] for a in op2], rows=rows2[:GATE_BUDGETS['panels']],
                         cut=max(0, len(rows2) - GATE_BUDGETS['panels']), refused=refused)
    return out


def _arm_group(a: Mapping, gate: str) -> List[dict]:
    """An arm's gated rows with its base (pure): on S for 'other_wirings', on the three panels on T for 'panels'; the
    gain with its context's linear base."""
    arms_ = (a['arm'], LINEAR) if a['arm'] == GAIN_ARM else (a['arm'],)
    cells = ([(PANEL, w) for w in S_WIRINGS] if gate == 'other_wirings' else
             [(pn, w) for pn in PANELS for w in T_WIRINGS])
    out, seen = [], set()
    for arm in arms_:
        for pn, w in cells:
            r = dict(_row(GATED, 'arm', a['context'], D_CONTEXTS[a['context']]['start'], a['context'], arm, pn, w,
                          arm=arm), gate=gate)
            if r['tag'] not in seen:
                seen.add(r['tag'])
                out.append(r)
    return out


def gate_rows_a1(arms: Sequence[Mapping], listed_before: Optional[Mapping[str, str]] = None) -> Dict[str, dict]:
    """The gates under amendment a1 (pure): GATE_RULES' arms in their order, each listed whole with its base
    (`_arm_group`; rows listed before, `listed_before` tag -> gate, not again), refused (named in 'not_listed' with
    why) where it would pass its gate's limit (32, 48) or the gated wave's 77 over both gates and every listing; at the
    panels an arm at A1k0 refused with A1K0_REFUSED and one at the cell as in the lock of record ('refused')."""
    before = dict(listed_before or {})
    count = {g: sum(1 for v in before.values() if v == g) for g in GATE_BUDGETS}
    total = len(before)
    seen = set(before)
    out: Dict[str, dict] = {}
    ok = [a for a in arms if not a.get('at_bound')]

    def take(gate: str, a: Mapping, rows: list, names: list, not_listed: list) -> None:
        nonlocal total
        new = [r for r in _arm_group(a, gate) if r['tag'] not in seen]
        if count[gate] + len(new) > GATE_BUDGETS[gate]:
            not_listed.append(dict(arm=a['name'], reads=len(new), why=f"would pass the gate's {GATE_BUDGETS[gate]}"))
            return
        if total + len(new) > A1_GATED_BUDGET:
            not_listed.append(dict(arm=a['name'], reads=len(new),
                                   why=f"would pass the gated wave's {A1_GATED_BUDGET} (amendment a1)"))
            return
        seen.update(r['tag'] for r in new)
        count[gate] += len(new)
        total += len(new)
        rows += new
        names.append(a['name'])

    cand = [a for a in ok if a.get('falls') is True or a.get('lies_under') is True]
    cand.sort(key=lambda a: (float(a.get('change_fitted_T_b') if a.get('change_fitted_T_b') is not None else 0.0),
                             a['name']))
    rows, names, nl = [], [], []
    for a in cand[:GATE_MAX_ARMS['other_wirings']]:
        take('other_wirings', a, rows, names, nl)
    out['other_wirings'] = dict(arms=names, rows=rows, cut=0, not_listed=nl)
    guard = [a for a in ok if a.get('passes_guard') is True]
    guard.sort(key=lambda a: (float(a.get('change_fitted_T_b') if a.get('change_fitted_T_b') is not None else 0.0),
                              a['name']))
    rows2, names2, nl2, refused = [], [], [], []
    for a in guard[:GATE_MAX_ARMS['panels']]:
        start = D_CONTEXTS[a['context']]['start']
        if start == FITTED:
            refused.append(dict(arm=a['name'], why=A1K0_REFUSED))
        elif start != FAMILY:
            refused.append(dict(arm=a['name'], why=f"no panel path in {a['context']} (E171 starts the fitted model on "
                                                   f"megamat only; E174 read the cell on panels for its named cells)"))
        else:
            take('panels', a, rows2, names2, nl2)
    out['panels'] = dict(arms=names2, rows=rows2, cut=0, not_listed=nl2, refused=refused)
    return out


def part_gates(log=print) -> dict:
    """Lists part D's gated reads (no simulation) from the score's arm rows (score_arms.csv, `part_score` first): each
    gate's rows appended to read_list_gated.csv and the gate's record (its arms, its tags, what it refused, when) to
    gates.json; a gate listed before keeps its record (its new rows are added). Under a lock that holds amendment a1,
    `gate_rows_a1` (whole arms, the gated wave's 77 counted over the reads listed before) and a1's limits; the arms not
    listed are named in gates.json ('not_listed')."""
    lock = require_lock()
    a1 = has_a1(lock)
    p = out_dir() / 'score_arms.csv'
    if not p.exists():
        raise FileNotFoundError('score_arms.csv: run --part score first')
    arms = pd.read_csv(p).replace({np.nan: None}).to_dict('records')
    for a in arms:
        for k in ('falls', 'lies_under', 'at_bound', 'passes_guard'):
            if isinstance(a.get(k), str):
                a[k] = a[k].lower() == 'true'
    if a1:
        rl0 = read_list(lock)
        g0 = rl0[rl0['wave'] == GATED] if len(rl0) else rl0
        gr = gate_rows(arms, a1=True, listed_before=dict(zip(g0['tag'].astype(str), g0['gate'].astype(str))))
    else:
        gr = gate_rows(arms)
    rec = _read_json(gates_path()) or dict(gates={})
    rows = []
    for g in ('other_wirings', 'panels'):
        x = gr[g]
        old = rec['gates'].get(g) or {}
        tags = list(dict.fromkeys((old.get('tags') or []) + [r['tag'] for r in x['rows']]))
        if not tags and not x.get('refused') and not x.get('not_listed'):
            continue
        rec['gates'][g] = dict(old, arms=sorted(set(old.get('arms') or []) | set(x['arms'])), tags=tags, cut=x['cut'],
                               refused=x.get('refused') or old.get('refused') or [], rule=GATE_RULES[g],
                               listed=old.get('listed') or _now(), updated=_now(), host=_host())
        if a1:
            rec['gates'][g].update(not_listed=x.get('not_listed') or [], gated_budget=A1_GATED_BUDGET,
                                   rule_a1=(f"amendment a1: an arm is listed whole with its base; one that would pass "
                                            f"its gate's limit or the gated wave's {A1_GATED_BUDGET} is not listed"))
        rows += x['rows']
    _write_json(gates_path(), rec)
    cap, budgets = limits(lock)
    rl = append_reads(rows, cap, budgets, lock=lock)
    check_listed(rl, lock)
    log(f"E192 gates: {[(g, len(gr[g]['rows'])) for g in gr]}; {int((rl['wave'] == GATED).sum())} gated reads listed; "
        f"refused {gr['panels'].get('refused')}"
        + (f"; not listed {[x for g in gr for x in gr[g].get('not_listed') or []]}" if a1 else ''))
    return rec


# ---------------------------------------------------------------------------
# the write-up's tables (no simulation)

WRITEUP_APL16_ROWS = 'writeup_apl16_bases.csv'
WRITEUP_APL16 = 'writeup_apl16.csv'
WRITEUP_PANELS = 'writeup_panels.csv'
WRITEUP_PANELS_SUMMARY = 'writeup_panels_summary.csv'
WRITEUP_PANELS_VIEWS = 'writeup_panels_views.csv'
WRITEUP_ENTRIES = 'writeup_apl16_entries.csv'
WRITEUP_SPLIT = 'writeup_apl16_split.csv'
WRITEUP_JSON = 'writeup.json'
# the bands (kcq.apl_effect's, E136's `apl16_realism`) and the largest counts; the APL effect under the calibrated
# readout (E67's `full_row`: loss, mean, pattern part, rho on the per-pair APL effect) with E139's amplitude and shape
# parts (`apl_effect_parts`, prefixed cal_ as the score writes them)
WRITEUP_BAND_COLS: Tuple[str, ...] = ('rate_on', 'rate_off', 'rate_ratio', 'rate_rho_on', 'rate_rho_off', 'opk_on_tv',
                                      'opk_off_tv', 'max_count_on', 'max_count_off')
WRITEUP_EFFECT_COLS: Tuple[str, ...] = ('cal_loss', 'cal_mean', 'cal_pattern', 'cal_rho', 'cal_z8_amplitude',
                                        'cal_z8_shape', 'cal_z8_sd_ratio', 'cal_z8_pearson')
# the write-up's bases on the held-out panels: the unrefitted family (E136's 'family') and the fitted model
WRITEUP_BASE_NAMES: Tuple[str, ...] = ('family', FITTED_NAME)


def writeup_wirings(name: str) -> Tuple[str, ...]:
    """The wirings a name is read on at the panels: the draws on T, the points and the bases on all eight."""
    return T_WIRINGS if name in {p_name(FAMILY, d) for d in DRAWS} else ALL_WIRINGS


def writeup_base_of(name: str) -> str:
    """A name's base on the panels: the fitted model for the fitted model's pairs, else the unrefitted family."""
    return FITTED_NAME if name.startswith(f'{FITTED}-') and name != FITTED_NAME else 'family'


def apl16_summary(rows: pd.DataFrame) -> pd.DataFrame:
    """The bands and the APL effect of every name's APL16 reads (pure on the score's score_apl16.csv rows and the
    bases' rows): per name and reading ('all8': every wiring read; 'T': T's four), the number of reads, the mean, least
    and largest of each of WRITEUP_BAND_COLS and WRITEUP_EFFECT_COLS present, and the flagged wirings with their flags.
    A reading is given only where all its wirings are read."""
    out = []
    if rows is None or not len(rows):
        return pd.DataFrame()
    for n, g in rows.groupby('name', sort=False):
        for rd, ws in (('all8', ALL_WIRINGS), ('T', T_WIRINGS)):
            x = g[g['wiring'].astype(str).isin(ws)]
            if not set(ws) <= set(x['wiring'].astype(str)):
                continue
            r = dict(name=n, reading=rd, n=len(x), wirings=','.join(str(w) for w in x['wiring']))
            for c in WRITEUP_BAND_COLS + WRITEUP_EFFECT_COLS:
                if c in x:
                    v = pd.to_numeric(x[c], errors='coerce')
                    r.update({f'{c}_mean': float(v.mean()), f'{c}_min': float(v.min()), f'{c}_max': float(v.max())})
            fl = {str(w): str(f) for w, f in zip(x['wiring'], x.get('realism_flag', pd.Series(index=x.index)))
                  if isinstance(f, str) and f and f not in ('nan', 'None', 'False')}
            r.update(n_flagged=len(fl), flags=json.dumps(fl))
            out.append(r)
    return pd.DataFrame(out)


def panel_summary(long: pd.DataFrame) -> pd.DataFrame:
    """Each name's KC-soma error on every held-out panel (pure on writeup_panels.csv's rows: name, key, views,
    wiring, error; `views` 'strength', the measure in force, or 'all', every view, the guard's): per name, key, views
    and reading ('all8' where the name is read on all eight wirings, 'T' always), the mean error over the reading's
    wirings, its base's (`writeup_base_of`) on the same wirings, and the change with its standard error over wirings
    (SD over sqrt(n)), as `panel_changes` reads them; the base's own rows have no change."""
    out = []
    if long is None or not len(long):
        return pd.DataFrame()
    long = long if 'views' in long else long.assign(views='strength')
    v = {(str(r.name), str(r.key), str(r.views), str(r.wiring)): float(r.error) for r in long.itertuples()}
    for (n, k, vw), g in long.groupby(['name', 'key', 'views'], sort=False):
        ws_read = set(g['wiring'].astype(str))
        base = writeup_base_of(str(n)) if str(n) not in WRITEUP_BASE_NAMES else None
        for rd, ws in (('all8', ALL_WIRINGS), ('T', T_WIRINGS)):
            if not set(ws) <= ws_read:
                continue
            lv = float(np.mean([v[(n, k, vw, w)] for w in ws]))
            r = dict(name=n, key=k, views=vw, reading=rd, n=len(ws), level=lv, base=base)
            if base is not None and all((base, k, vw, w) in v for w in ws):
                m, se = _mean_se([v[(n, k, vw, w)] - v[(base, k, vw, w)] for w in ws])
                r.update(base_level=float(np.mean([v[(base, k, vw, w)] for w in ws])), change=m, se=se)
            out.append(r)
    return pd.DataFrame(out)


def _e139_record(rec: Mapping) -> dict:
    """E139's class with the panels on the eight wirings (E189's `eight_classes` record), kept for the write-up: the
    class, what decides it (the megamat change, the stages and panels worse beyond their spreads, on strength and over
    every view) and each panel's comparison on strength and over every view (change, spread, worse)."""
    c8 = rec.get('all_eight') or {}

    def cmp(d):
        return {k: {f: d[k].get(f) for f in ('change', 'se', 'spread', 'arm', 'ref', 'worse_than_spread', 'improves')}
                for k in d if isinstance(d.get(k), Mapping) and d[k].get('complete')}
    return _js(dict(cls=rec.get('cls'), improves=rec.get('improves'),
                    megamat={f: (c8.get('megamat') or {}).get(f) for f in ('change', 'se', 'spread', 'arm', 'ref')},
                    stage_worse=c8.get('stage_worse'), guard_worse=c8.get('guard_worse'),
                    panel_worse=c8.get('panel_worse'), panel_missing=c8.get('panel_missing'),
                    stages=cmp(c8.get('stages') or {}), panels=cmp(c8.get('panels') or {}),
                    panels_beside=cmp(c8.get('panels_beside') or {}), guard=cmp(c8.get('guard') or {}),
                    flags=(rec.get('apl16') or {}).get('flags')))


def part_writeup(log=print) -> dict:
    """The write-up's tables (no simulation), from the score of record (score.json, score_apl16.csv): the bases' APL16
    reads on the eight wirings (E136's `apl16_rows` and E139's `apl_effect_parts` of the family's and the fitted
    model's saved runs, as the score reads the points'; writeup_apl16_bases.csv); every name's bands and APL effect by
    reading (`apl16_summary`, writeup_apl16.csv); every name's and base's KC-soma error on the held-out panels by
    wiring, on strength (the measure in force) and over every view (the guard's reading), with every view's error kept
    (E136's `score_panels`, the draws on T; writeup_panels.csv, writeup_panels_views.csv) and their changes from the
    base (`panel_summary`, writeup_panels_summary.csv); the APL16 panel's strength entries by odor for the bases and
    the fitted model's pairs, which the score reads for the family's pairs only (`panel_odor_entries`;
    writeup_apl16_entries.csv), and the split into megamat's twelve odors and the other four for all of them with the
    score's rows (`apl16_split`; writeup_apl16_split.csv); and E139's class with the panels for J and B at the family
    with what decides it (E189's `eight_classes`; writeup.json)."""
    from experiments import E139_normalization_ladder as E139
    sc = _read_json(out_dir() / 'score.json')
    if not sc.get('letters') or not (out_dir() / 'score_apl16.csv').exists():
        raise RuntimeError('score.json or score_apl16.csv is not written: run --part score first')
    t0 = time.time()
    require_lock(check_git=False)
    E189, F0 = M._e189(), M._e136()
    loaders = all_loaders()
    pts = pd.read_csv(out_dir() / 'score_apl16.csv')
    fam_pairs = [p_name(FAMILY, q) for q in POINTS]
    names = [*fam_pairs, *(p_name(FITTED, q) for q in POINTS), *(p_name(FAMILY, d) for d in DRAWS)]
    base_rows, long, views, entries = [], [], [], []
    with registered(loaders) as F:
        for n, arm in (('family', F0.FAMILY), (FITTED_NAME, FITTED_NAME)):
            for x in F.apl16_rows(arm).to_dict('records'):
                run = F.load_read(F.ReadPoint(arm, APL16, x['wiring'], None))
                eff = E139.apl_effect_parts(E139.run_outputs(run)) if run is not None else {}
                base_rows.append(dict(name=n, **{k: v for k, v in x.items() if k != 'arm'},
                                      **{f'cal_{k}': v for k, v in eff.items()}))
        for n, arm in [('family', F0.FAMILY), (FITTED_NAME, FITTED_NAME)] + [(n, n) for n in names]:
            for vw, sel in (('strength', 'measure'), ('all', None)):
                rows = F.score_panels(arm, views=sel, wirings=list(writeup_wirings(n)))
                pv = F.panel_values(rows, arm)
                long += [dict(name=n, key=key_name(k), views=vw, wiring=w, error=e) for k, d in pv.items()
                         for w, e in d.items()]
                if len(rows):
                    views.append(rows.assign(name=n))
        for n in ('family', FITTED_NAME, *(p_name(FITTED, q) for q in POINTS)):
            entries.append(panel_odor_entries(F, n, APL16, list(ALL_WIRINGS)))
        e8 = E189.eight_classes(F, fam_pairs, with_panels=True)
    bases = pd.DataFrame(base_rows)
    _write_csv(bases, WRITEUP_APL16_ROWS)
    summ = apl16_summary(pd.concat([bases, pts], ignore_index=True))
    _write_csv(summ, WRITEUP_APL16)
    long = pd.DataFrame(long)
    _write_csv(long, WRITEUP_PANELS)
    ps = panel_summary(long)
    _write_csv(ps, WRITEUP_PANELS_SUMMARY)
    _write_csv(pd.concat(views, ignore_index=True) if views else pd.DataFrame(), WRITEUP_PANELS_VIEWS)
    ent = pd.concat([e for e in entries if len(e)], ignore_index=True) if any(len(e) for e in entries) else None
    split = list(sc.get('apl16_split') or [])
    if ent is not None:
        _write_csv(ent, WRITEUP_ENTRIES)
        split = apl16_split(ent) + split
    _write_csv(pd.DataFrame(split), WRITEUP_SPLIT)
    rec = dict(time=_now(), host=_host(), lock_sha256=sc.get('lock_sha256'), score_time=sc.get('time'),
               e139_with_panels={n: _e139_record(e8[n]) for n in fam_pairs},
               files=[WRITEUP_APL16_ROWS, WRITEUP_APL16, WRITEUP_PANELS, WRITEUP_PANELS_SUMMARY,
                      WRITEUP_PANELS_VIEWS, WRITEUP_ENTRIES, WRITEUP_SPLIT],
               seconds=round(time.time() - t0, 1), **_commits())
    _write_json(out_dir() / WRITEUP_JSON, rec)
    log(f"E192 write-up: {len(bases)} base APL16 rows, {len(summ)} summary rows, {len(long)} panel errors, E139's "
        f"class with the panels {{{', '.join(f'{n}: {rec['e139_with_panels'][n]['cls']}' for n in fam_pairs)}}}; "
        f"{rec['seconds']:.0f} s")
    return rec


# ---------------------------------------------------------------------------
# the model-output archive

VARIANT_READ_COLUMNS: Tuple[str, ...] = M.VARIANT_READ_COLUMNS


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json) with its listed read (wave, kind, point, base, context, label, arm, panel, wiring, profiles,
    gate), the breadth exponent, the arm's olfsysm form, the hold, the start run, and VARIANT_READ_COLUMNS from the
    tag's row of the reads. A run with no row in the reads is refused (no simulation)."""
    arch = Path(arch) if arch is not None else archive_dir()
    fresh(arch / 'read')
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rl = read_list(_lock_now()).set_index('tag')
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index or tag not in rl.index:
            unread.append(tag)
            continue
        row, lr = reads.loc[tag], rl.loc[tag]
        context, label, panel, wiring = parse_tag(tag)
        form = d.get('form') or {}
        r = dict(tag=tag, variant=tag, context=context, label=label, panel=panel, wiring=wiring,
                 **{k: lr[k] for k in ('wave', 'kind', 'point', 'base', 'arm', 'profiles', 'gate')},
                 start=D_CONTEXTS[context]['start'] if context in D_CONTEXTS else context,
                 exponent=D_CONTEXTS[context]['exponent'] if context in D_CONTEXTS else FAMILY_EXP,
                 hold_form=d.get('hold_form'), apl_bracket=json.dumps(d.get('apl_bracket')),
                 start_run=d.get('start_run'), subdir='read', model=d.get('model'), reading=d.get('reading', 'read'),
                 apl_inh_divisive=form.get('apl_inh_divisive'), bouton_inh_divisive=form.get('bouton_inh_divisive'))
        if context in D_CONTEXTS:
            r['kind_words'] = (f"{ARM_WORDS[label]} in {D_CONTEXT_WORDS[context]}; on the {panel} input, wiring "
                               f"{wiring}, held at the start run {r['start_run']}'s counts")
        else:
            r['kind_words'] = (f"{label} (E190's raw log-gains by glomerulus at "
                               f"{', '.join(json.loads(lr['profiles'] or '{}')) or 'no site'}) in "
                               f"{BASE_WORDS[context]}; on the {panel} input, wiring {wiring}, held at the start run "
                               f"{r['start_run']}'s counts")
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


# ---------------------------------------------------------------------------
# the CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'amend-a1', 'copy-lock', 'step0', 'identity', 'plan', 'list', 'read', 'score',
                             'gates', 'variants', 'writeup'))
    ap.add_argument('--which', nargs='*', default=list(IDENTITIES), choices=ALL_IDENTITIES,
                    help="--part identity: which (part I's five by default; a1's three by name)")
    ap.add_argument('--step0', nargs='*', default=['curve', 'pays', 'record'], choices=('curve', 'pays', 'record'))
    ap.add_argument('--waves', nargs='*', default=None, help='--part read: only these waves')
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)', flush=True)
    elif a.part == 'amend-a1':
        write_a1_amendment()
        print(f'{LOCK_COPY.name}: amendment a1 written, sha256 {_sha256_file(LOCK_COPY)} (commit it, then '
              f'--part copy-lock, before any of a1 runs)', flush=True)
    elif a.part == 'copy-lock':
        print(f'{lock_path()}: sha256 {copy_lock()}', flush=True)
    elif a.part == 'step0':
        part_step0(parts=a.step0)
    elif a.part == 'identity':
        rec = part_identity(a.which)
        bad = [k for k in a.which if not (rec.get(k) or {}).get('exact')]
        if bad:
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact for {bad}: "
                             f"{[(rec.get(k) or {}).get('differ') or (rec.get(k) or {}).get('error') for k in bad]}")
    elif a.part == 'plan':
        part_plan()
    elif a.part == 'list':
        part_list()
    elif a.part == 'score':
        part_score()
    elif a.part == 'gates':
        part_gates()
    elif a.part == 'variants':
        print(f'E192 variants.csv: {len(write_variants())} runs', flush=True)
    elif a.part == 'writeup':
        part_writeup()
    else:
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.reverse, a.reclaim, a.max_rss_gb or None, a.waves)


if __name__ == '__main__':
    main()

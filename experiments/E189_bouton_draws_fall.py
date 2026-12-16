#!/usr/bin/env python3
"""E189, the permuted draws' fall at APL->bouton read on the other flies, wirings and panels (experiment_priorities.md
E189, planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-15 18:49; moved in by viki 2026-12-15
19:09 under the idle-host rule, placed first). The two draws of the permuted control drawn again (E188's P1 and P2) that
lowered megamat's stage error at APL->bouton, three more draws and the five reverses, the same two draws held at the
boutons, the counted APL->bouton weights evened, sharpened and dealt again, and two directed profiles. Reads at fixed
values named beforehand; no fit, no search, no input factor, no olfsysm change. Only Pratyush's hemibrain.

The base, the hold, the site and the doses are the screen's (E183): the unrefitted family F on its eight wirings (S =
real, P1, P2, M1; T = P3, P4, M2, M3), each read starting from the family's saved run and holding its two response
counts; an arm's four unscaled APL weights are E183's `arm_weights` of one part (profile, site 'aplbouton', dose, sign) on
E183's `base_weights`, so a draw's weights are E188's (and the screen's) for the same profile, site and dose. Two holds
(HOLD_WORDS): 'family', E139's hold of record (E161's `hold_arm`: the threshold with APL off, then one factor on
APL->KC, KC->APL and bouton->APL), through E183's `hold_and_run` and E184's `hold_and_run_panel` unchanged; and
'bouton', "held at the boutons": the same model and threshold bisection, then the one factor on the APL->bouton scale
alone (pyolfsysm.tuning's `hold_rates` with `tied_on` ('wAPLPN_scale',), E139's brackets and steps), APL->KC, KC->APL
and bouton->APL at the family's values (`hold_and_run_boutons`).

The profiles (PROFILE_WORDS): C, megamat's co-responder profile (E183's file); P1 to P5, E188's draws (its files of
record, their sha256 E188's lock's); D, E184's drive profile (each driven glomerulus's mean ORN response over the 27
stimuli megamat's read leaves out, E184's `glomerulus_drive`, z-scored over the 36 driven glomeruli as E184's structured
solution takes it); and the counted weights over the 36 driven glomeruli, unscaled (dose 'raw'): Ev (each glomerulus's
score -ln of its mean counted APL->bouton weight per bouton, so that the 36 means are equal), Sh (+ln of it, so that
the counted profile is squared), K1 and K2 (the means dealt to other glomeruli by E183 step 0's `permuted_profile`,
seeds 2026121601 and 2026121602, the score ln(dealt mean / own mean)); DC4, with no counted synapse, stays at zero. D and
the counted profiles are written by `--part lock` to results/E189_bouton_draws_fall/profiles/ in the screen's format,
their sha256 in the lock.

Steps (the entry's Design):
- step 0, no simulation (`part_step0`, after the lock): every arm on record at a random profile under one APL (E183's
  random eights and P, E184's label draws, E188's draws, E187's P reversed under one APL) and C's and P's arms at
  APL->bouton, scored on T against half a and against all the flies, beside half b (step0_record_arms.csv), with the
  arms of record against their recorded values (step0_record.csv); E184's sensitivity map applied to each profile of
  step 1 at its dose through the screen's `part_scores` and `site_factor` (step0_map.csv: the predicted change on S
  against half a, written before the reads); each profile against megamat's drive, the drive without megamat's odors and
  the counted synapses (step0_profiles.csv, step0_glomeruli.csv), with the hold's factors of each arm on record
  (step0_hold_factors.csv); the scalar of record (E158's cell a31p4_k1_b0p155) through this score (step0_scalar.csv);
- part I (`part_identity`): (A) P1 at dose 1 on P3 through the family's hold against E188's saved read, 0 differing
  counts; (B) every score 0 held at the boutons on P3 against the family's saved megamat run, 0 differing counts and
  both factors 1 (identity_P3.json, keyed by the lock);
- step 1, megamat, 80 reads (STEP1, in the entry's order);
- step 1b, gated (at most 24 reads): megamat on S for step 1's arms on T that move strength on T against half b at no
  megamat cost, at most six, the largest falls on T against half a (gates.json, written once by the score);
- step 2, gated (at most 84 reads): for each arm read on the eight wirings that improves there against all the flies
  (E139's class) and is confirmed on the other half (T against half a), at most three, the largest falls on S against
  half a: validation2, the mixtures and the APL16 input on the eight wirings (24) and megamat at the fitted model (A1)
  on T (4) (gates.json, written once by the score);
- the score (`part_score`): the classes for every arm (CLASSES), the gates, E139's classes for step 2's arms, the four
  bands and the APL effect (calibrated readout) for every APL16 read, the outcome letters (OUTCOMES) and what E188's
  outcome (g) reads against them (score_arms.csv, score_sets.csv, score_record.csv, score.json).

Parts (CLI `--part`): lock; step0; identity [--which A|B]; read --lane <host>-<n> [--step 1|1b|2] [--arms ...]
[--reverse] [--max-rss-gb G]; score; list; variants (the archive's table, no simulation); writeup (every view of each
megamat stage for step 2's candidates on the eight wirings against all the flies, writeup_views_all8.csv, no
simulation).

Outputs: results/E189_bouton_draws_fall/ (profiles/, lock.json, step0_*.csv, step0.json, identity_P3.json,
reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, gates.json, score_*.csv, score.json,
variants.csv); runs in outputs/E189_bouton_draws_fall/read/ and the archive's data/model_outputs/E189.../read/ (E134's
step-3 layout, with <tag>_factors.parquet and <tag>_boutons.parquet beside).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E189_bouton_draws_fall --part lock        # from a clean checkout; commit it
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 nice -n 10 ./venv/bin/python -u -m experiments.E189_bouton_draws_fall \\
        --part step0                                                          # no simulation
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E189_bouton_draws_fall --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E189_bouton_draws_fall --part read --step 1 --lane <host>-<n> [--reverse] [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E189_bouton_draws_fall --part score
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
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E189_bouton_draws_fall'
SCRIPT = 'experiments/E189_bouton_draws_fall.py'
LOCK_COPY = H.HERE / 'experiments' / 'E189_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-15 18:49'
CANONICAL_NAME = "the permuted draws' fall at APL->bouton read on the other flies, wirings and panels"
ENTRY = ("experiment_priorities.md item E189 (planned by " + PLANNER + "; proposed and moved in by viki 2026-12-15 "
         "19:09 under the idle-host rule, placed first; verbatim in notes/E189_entry_planner.md, section 3)")
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
BASE = 'F'
FITTED_BASE = 'A1'
SITE = 'aplbouton'
ONE = 'one'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0
IDENTITY_WIRING = 'P3'
IDENTITY_ARM = 'F-P1-aplbouton-d1'

# the profiles
DRAWS: Tuple[str, ...] = ('P1', 'P2', 'P3', 'P4', 'P5')
FALL_DRAWS: Tuple[str, ...] = ('P1', 'P2')
K_SEEDS: Dict[str, int] = {'K1': 2026121601, 'K2': 2026121602}
COUNTED: Tuple[str, ...] = ('Ev', 'Sh', 'K1', 'K2')
OWN_PROFILES: Tuple[str, ...] = ('D',) + COUNTED
NO_SYNAPSE = 'DC4'
OWN_FORMAT = '%.17g'

# the holds
HOLDS: Tuple[str, ...] = ('family', 'bouton')
BOUTON_TIED_ON: Tuple[str, ...] = ('wAPLPN_scale',)
BOUTON_HOLD_FORM = 'E189-bouton'
HOLD_WORDS: Dict[str, str] = {
    'family': ("E139's hold of record (E161's hold_arm): the somatic threshold with APL off, then one factor on APL->KC, "
               "KC->APL and bouton->APL tied, to the start run's two response counts"),
    'bouton': ("held at the boutons: the same threshold bisection with APL off, then one factor on the APL->bouton scale "
               "alone (pyolfsysm.tuning.hold_rates with tied_on ('wAPLPN_scale',), E139's brackets and steps), APL->KC, "
               "KC->APL and bouton->APL at the family's values"),
}

# the bars (the screen's, E139's, the entry's)
BAR_STAGE = 0.020
SE_TIMES = 2.0
CO_SPREAD = 0.64
CO_SPREAD_MATCHED = 0.74
CO_ON = 3
FITTED_MODEL = 0.934
FAMILY_ALL8 = 0.918
HOLD_KEEPS = 0.5
SET_MEAN = -0.020
SET_BELOW = 4
DIRECTION_PAIRS = 4
DRAWS_TOO = 0.5
PANEL_PAYS: Dict[str, float] = {'validation2': 0.038, 'mixtures (control)': 0.027, 'apl16 somata, APL on': 0.051,
                                'apl16 somata, APL off': 0.090}
STEP1B_MAX = 6
STEP2_MAX = 3
STEP2_PANELS: Tuple[str, ...] = ('validation2', 'mixtures', 'apl16')
V2_CO_READING = 'validation2/k'

# the readings: name -> (wirings, half: 'held' half b, 'fit' half a, None all the flies)
READINGS: Dict[str, Tuple[str, Optional[str]]] = {
    'T_b': ('T', 'held'), 'T_a': ('T', 'fit'), 'S_a': ('S', 'fit'), 'all8': ('all', None), 'T_all': ('T', None)}
READING_WORDS: Dict[str, str] = {
    'T_b': 'T against half b (the reading of record)', 'T_a': 'T against half a', 'S_a': 'S against half a',
    'all8': 'the eight wirings against all the flies', 'T_all': 'T against all the flies'}

# the scalar of record (E158's cell at the family's additive term, KC-KC x1, APL->bouton x0.155)
SCALAR_CELL = 'a31p4_k1_b0p155'
SCALAR = 'E158-a31p4-k1-b0p155'


@dataclass(frozen=True)
class Arm:
    """One arm of E189 (or an arm of record read before, scored here).

    Attributes:
        name: '<prefix>-<profile>[r]-<site>-<dose>'; the prefix is the base and the hold: 'F' (the family, E139's
            hold), 'Fb' (the family, held at the boutons), 'A1' / 'A1b' (the fitted model, step 2); an arm of record
            keeps its experiment's name ('F-X8a-aplbouton-x2', 'one-Pr-kcapl-d1', 'E184-label1-aplbouton-x2').
        base: 'F' or 'A1'.
        hold: 'family' (E139's hold of record) or 'bouton' (one factor on APL->bouton alone).
        profile: 'C', 'D', a draw 'P1'..'P5', 'Ev', 'Sh', 'K1', 'K2', or an arm of record's profile.
        site: an E183 SITES key ('aplbouton' for every arm read here).
        dose: an E183 DOSES key ('d1', 'd2', 'raw', 'x2', 'x4').
        sign: +1, or -1 for the profile reversed.
        step: '1', '2' (the fitted model's twins) or 'record'.
        wirings: the wirings of its own reads in its step ('S' or 'T'; '' for an arm of record).
        role: 'draw', 'reverse', 'held', 'directed', 'counted', 'dose2', 'fitted twin', 'record' or 'random of record'.
        source: where its megamat reads on T are ('E189', 'E188', 'E183', 'E187' or 'E184').
        description: in plain words.
    """
    name: str
    base: str
    hold: str
    profile: str
    site: str
    dose: str
    sign: int
    step: str
    wirings: str
    role: str
    source: str = 'E189'
    description: str = ''


SITE_WORDS: Dict[str, str] = {'aplkc': 'APL->KC', 'kcapl': 'KC->APL', 'aplbouton': 'APL->bouton'}
DOSE_WORDS: Dict[str, str] = {'d1': 'dose 1', 'd2': 'dose 2', 'raw': 'unscaled', 'x2': 'x2', 'x4': 'x4'}
PROFILE_WORDS: Dict[str, str] = {
    'C': "C, megamat's co-responder profile (E183)",
    'D': ("D, E184's drive profile: each driven glomerulus's mean ORN response over the 27 stimuli megamat's read leaves "
          "out, z-scored over the 36 driven glomeruli"),
    **{p: f"{p}, E188's draw (C's values permuted among the 36 driven glomeruli)" for p in DRAWS},
    'Ev': "Ev, the counted APL->bouton weights evened (gain the inverse of each glomerulus's mean per bouton)",
    'Sh': "Sh, the counted APL->bouton weights sharpened (gain each glomerulus's mean per bouton: the profile squared)",
    'K1': f"K1, the counted means dealt to other glomeruli (seed {K_SEEDS['K1']})",
    'K2': f"K2, the counted means dealt to other glomeruli (seed {K_SEEDS['K2']})",
}


def prefix_of(base: str, hold: str) -> str:
    """'F', 'Fb', 'A1' or 'A1b'."""
    return base + ('b' if hold == 'bouton' else '')


def arm_name(prefix: str, profile: str, site: str, dose: str, sign: int = 1) -> str:
    """'<prefix>-<profile>[r]-<site>-<dose>' (E183's naming: 'r' for the profile reversed)."""
    return f"{prefix}-{profile}{'r' if sign < 0 else ''}-{site}-{dose}"


def _arm(base: str, hold: str, profile: str, dose: str, sign: int, step: str, wirings: str, role: str,
         source: str = 'E189', site: str = SITE, name: Optional[str] = None, words: str = '') -> Arm:
    if not words:
        p = PROFILE_WORDS.get(profile, profile).split(',')[0]
        words = (f"{p}{' reversed' if sign < 0 else ''} at {SITE_WORDS.get(site, site)}, {DOSE_WORDS.get(dose, dose)}"
                 f"{', held at the boutons' if hold == 'bouton' else ''}"
                 f"{' at the fitted model (A1)' if base == FITTED_BASE else ''}")
    return Arm(name or arm_name(prefix_of(base, hold), profile, site, dose, sign), base, hold, profile, site, dose,
               int(sign), step, wirings, role, source, words)


def _arms() -> List[Arm]:
    s1: List[Arm] = []
    # step 1, megamat, in the entry's order
    s1 += [_arm(BASE, 'family', p, 'd1', 1, '1', 'S', 'draw', 'E188') for p in FALL_DRAWS]
    s1 += [_arm(BASE, 'bouton', p, 'd1', 1, '1', 'T', 'held') for p in FALL_DRAWS]
    s1 += [_arm(BASE, 'family', p, 'd1', 1, '1', 'T', 'draw') for p in DRAWS[2:]]
    s1 += [_arm(BASE, 'family', p, 'd1', -1, '1', 'T', 'reverse') for p in DRAWS]
    s1 += [_arm(BASE, 'family', p, 'd1', -1, '1', 'T', 'directed') for p in ('C', 'D')]
    s1 += [_arm(BASE, 'family', p, 'raw', 1, '1', 'T', 'counted') for p in COUNTED]
    s1 += [_arm(BASE, 'family', p, 'd2', 1, '1', 'T', 'dose2') for p in FALL_DRAWS]
    out = list(s1)
    # step 2's twins at the fitted model (read for an arm the gate names)
    out += [_arm(FITTED_BASE, a.hold, a.profile, a.dose, a.sign, '2', 'T', 'fitted twin') for a in s1]
    # the arms of record (not read again)
    rec = [('F-C-aplbouton-d1', 'C', 'aplbouton', 'd1', 1, 'record', 'E183'),
           ('F-C-aplbouton-d2', 'C', 'aplbouton', 'd2', 1, 'record', 'E183'),
           ('F-P-aplbouton-d1', 'P', 'aplbouton', 'd1', 1, 'random of record', 'E183'),
           ('F-X8a-aplbouton-x2', 'X8_1', 'aplbouton', 'x2', 1, 'random of record', 'E183'),
           ('F-X8b-aplbouton-x2', 'X8_2', 'aplbouton', 'x2', 1, 'random of record', 'E183'),
           ('F-X8a-aplkc-x2', 'X8_1', 'aplkc', 'x2', 1, 'random of record', 'E183'),
           ('F-X8a-aplkc-x4', 'X8_1', 'aplkc', 'x4', 1, 'random of record', 'E183'),
           ('F-P-aplkc-d1', 'P', 'aplkc', 'd1', 1, 'random of record', 'E183'),
           ('F-P-aplkc-d2', 'P', 'aplkc', 'd2', 1, 'random of record', 'E183'),
           ('one-Pr-kcapl-d1', 'P', 'kcapl', 'd1', -1, 'random of record', 'E187')]
    for site, dose, sign in (('kcapl', 'd1', -1), ('kcapl', 'd2', -1), ('aplkc', 'd1', 1), ('aplkc', 'd2', 1)):
        rec += [(arm_name(BASE, p, site, dose, sign), p, site, dose, sign, 'random of record', 'E188') for p in DRAWS]
    rec += [(f'E184-{k}-aplbouton-x2', k, 'aplbouton', 'raw', 1, 'random of record', 'E184') for k in ('label1', 'label2')]
    for name, prof, site, dose, sign, role, src in rec:
        words = ''
        if src == 'E184':
            words = (f"E184's {prof}: the ridge solution's profile at APL->bouton with its glomerulus labels permuted, at "
                     "twice the ridge's scores (E184's label control)")
        elif prof.startswith('X8'):
            words = (f"{'X8a' if prof == 'X8_1' else 'X8b'}, a random eight (E183) at {SITE_WORDS[site]}, "
                     f"{DOSE_WORDS[dose]}")
        elif prof == 'P':
            words = (f"P, C permuted (seed 183, E183){' reversed' if sign < 0 else ''} at {SITE_WORDS[site]}, "
                     f"{DOSE_WORDS[dose]}{' (under one APL, E187)' if src == 'E187' else ''}")
        out.append(_arm(BASE, 'family', prof, dose, sign, 'record', '', role, src, site, name, words))
    return out


ARMS: Dict[str, Arm] = {a.name: a for a in _arms()}
STEP1: Tuple[str, ...] = tuple(a.name for a in ARMS.values() if a.step == '1')
STEP1_T: Tuple[str, ...] = tuple(a for a in STEP1 if ARMS[a].wirings == 'T')
TWINS: Dict[str, str] = {a: arm_name(prefix_of(FITTED_BASE, ARMS[a].hold), ARMS[a].profile, SITE, ARMS[a].dose,
                                     ARMS[a].sign) for a in STEP1}
RECORD: Tuple[str, ...] = tuple(a.name for a in ARMS.values() if a.step == 'record')
RANDOM_OF_RECORD: Tuple[str, ...] = tuple(a.name for a in ARMS.values() if a.role == 'random of record')
# step 0's first table: every arm on record at a random profile under one APL (E188's two bouton draws included) and
# C's and P's arms at APL->bouton
STEP0_ARMS: Tuple[str, ...] = (('F-P1-aplbouton-d1', 'F-P2-aplbouton-d1') + RECORD)
DRAW_ARMS: Tuple[str, ...] = tuple(arm_name(BASE, p, SITE, 'd1') for p in DRAWS)
REVERSE_ARMS: Tuple[str, ...] = tuple(arm_name(BASE, p, SITE, 'd1', -1) for p in DRAWS)
HELD_ARMS: Dict[str, str] = {arm_name(BASE, p, SITE, 'd1'): arm_name('Fb', p, SITE, 'd1') for p in FALL_DRAWS}
DIRECTED_ARMS: Tuple[str, ...] = (arm_name(BASE, 'C', SITE, 'd1', -1), arm_name(BASE, 'D', SITE, 'd1', -1))
EV_ARM = arm_name(BASE, 'Ev', SITE, 'raw')
C_BOUTON = 'F-C-aplbouton-d1'
P_BOUTON = 'F-P-aplbouton-d1'

CLASSES: Dict[str, str] = {
    'moves_strength': ("the screen's, unchanged: megamat's stage error on T against half b under the family's by more "
                       "than 0.020 and twice its standard error (the SD of the per-wiring changes over sqrt(4)); E183's "
                       "`strength_classes`"),
    'costs': ("the screen's: megamat's stage error on T against half b worse than the family's beyond 0.020, or any "
              "megamat stage beyond its bar (pn_dendrite 0.045, pn_bouton 0.015, kc_claw 0.017, kc_soma 0.057)"),
    'moves_coresponse': ("the screen's: the co-response's error at megamat's somata falls by more than 0.64 (0.74 at "
                         "matched response rates) on three of T's four wirings, by both readings; E183's `co_classes`"),
    'confirmed_on_the_other_half': ("the same runs (T) against half a fall by more than 0.020 and twice the standard "
                                    "error, against the family on the same wirings and flies"),
    'confirmed_on_the_other_wirings': "S against half a likewise (E188's class)",
    'improves_holds_megamat_only': (
        "E139's, on the eight wirings against all the flies (E136's `classify` with E186's `bars`, as E161, E186 and "
        "E188 read them); the family reads 0.918 there, bar 0.020; a held-out panel pays beyond 0.038 (validation2), "
        "0.027 (the control mixtures), 0.051 (the APL16 somata, APL on) or 0.090 (APL off)"),
    'the_draws_fall_as_a_set': ("the mean change of the five draws at dose 1 (P1 to P5 at APL->bouton, on T against "
                                "half b) below -0.020 and at least four of them below zero"),
    'unevenness_itself': "the five reverses at dose 1 fall as a set too",
    'a_direction': "a draw and its reverse at dose 1 differ in sign in at least four of the five pairs",
    'the_holds': ("held at the boutons, a draw keeps less than half of its fall of record (P1 and P2 at dose 1, E188's "
                  "reads on T against half b)"),
    'the_scalar_does_as_much': ("the scalar of record (E158's cell a31p4_k1_b0p155) falls, on T against half b against "
                                "the family, by at least the arm's fall less the bar (0.020)"),
    'adds_to_the_fitted_model': ("the arm's twin at the fitted model (A1) on T against half b under 0.934 by more than "
                                 "0.020 and twice the standard error of its per-wiring changes from A1's own runs"),
    'no_class': "a read whose hold ends at a bound gives its arm no class",
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c) that applies; the others beside',
    'z': 'An identity fails (1 in 40). It stops.',
    'a': ('An arm is confirmed and holds (1 in 12). It goes to Tom and Yang with its carrier named. No base is named, '
          'and a fit along it is Tom\'s to open.'),
    'b': ('An arm is confirmed and megamat alone gains (3 in 8). The note names what pays. The site is megamat\'s own, '
          'as the confirming fit read it.'),
    'c': ("No arm is confirmed (about 1 in 2). The falls are T's and half b's. Megamat's two halves of the flies do not "
          "agree on a profile at the boutons, and static gains by glomerulus are closed at every site."),
    'd': 'The draws fall as a set (2 in 5).',
    'e': 'Unevenness itself (1 in 6): a draw and its reverse both fall.',
    'f': ("The hold's (1 in 3): held at the boutons, P1 and P2 keep less than half. The fall is then APL's work moved to "
          "the claws."),
    'g': ('The evened counted weights move strength (1 in 5). The counted profile by glomerulus would then cost megamat. '
          'That goes to Tom and Yang as a statement, with no change of a default.'),
    'h': 'A directed profile moves strength and is confirmed on the other half (1 in 5).',
    'i': 'A confirmed arm adds to the fitted model (1 in 20).',
    'j': "What stands and what turns in the record: E188's \"the cost is C's glomeruli's\", reading by reading.",
}
STEPS: Dict[str, str] = {
    '1': ("80 reads, megamat, in this order: P1 and P2 at dose 1 on S (8); on T: P1 and P2 at dose 1 held at the boutons "
          "(8); P3 to P5 at dose 1 (12); P1 to P5 reversed at dose 1 (20); Cr and Dr (8); Ev, Sh, K1 and K2 (16); P1 and "
          "P2 at dose 2 (8)"),
    '1b': ("gated, at most 24 reads: megamat on S for each of step 1's arms on T that moves strength on T against half b "
           "at no megamat cost; at most six, the largest falls on T against half a"),
    '2': ("gated, at most 84 reads: for each arm read on the eight wirings that improves there against all the flies "
          "(E139's class) and is confirmed on the other half (T against half a), at most three, the largest falls on S "
          "against half a: validation2, the mixtures and the APL16 input on the eight wirings (24), and megamat at the "
          "fitted model (A1) on T (4)"),
}
# where the entry is silent and this code chose (the lock's 'statements'); the choices that a planner may revisit are
# OPEN_POINTS
STATEMENTS: Tuple[str, ...] = (
    "Every arm's weights are E183's arm_weights of one part (profile, 'aplbouton', dose, sign) on E183's base_weights of "
    "its base, so that a draw's weights are E188's and the screen's for the same profile, site, dose and sign; a "
    "reversed profile is its scores times -1 at the same multiplier.",
    "Doses 1 and 2 are the screen's ('d1', 'd2': the factor's 90th over 10th percentile 4 or 16 over the boutons); the "
    "counted profiles Ev, Sh, K1 and K2 are applied unscaled ('raw', multiplier 1), as written.",
    "The counted APL->bouton weight per bouton of a glomerulus is the mean of the family's unscaled wAPLPN over the "
    "glomerulus's boutons (E83's wnorm: the hemibrain's counted synapses normalized to mean 1 over the 389 boutons), the "
    "same on every wiring (checked at the lock); a glomerulus's gain multiplies each of its boutons, and the screen's "
    "site_factor divides the factor by its mean over the boutons.",
    "Ev's score is -ln of the glomerulus's mean and Sh's +ln of it (DC4, mean 0, scores 0), so that after the factor "
    "the 35 counted means are equal (Ev) or squared up to one constant (Sh).",
    "D is E184's glomerulus_drive (its cached drive_megamat.csv: each glomerulus's mean ORN response over the 27 stimuli "
    "megamat's read leaves out) z-scored over the 36 driven glomeruli (E184's zscore, as its structured solution takes "
    "it), 0 elsewhere; Dr is D at sign -1, dose 1.",
    "E189's own profile files (D, Ev, Sh, K1, K2) are written in the screen's format over C.csv's glomeruli (0 where "
    "unscored) with '%.17g' (pandas reads them back within an ulp); the scores of record are the files as E183's "
    "load_profile reads them (the lock's 'own' scores), their sha256 in the lock, and every read checks them.",
    "Held at the boutons: E183's model on the same start (E171's start_of, the family's saved run) with the same "
    "threshold bisection, then one factor on 'wAPLPN_scale' alone; the APL-off condition is E161's (APL->KC and "
    "APL->bouton at 0). Its build on megamat is E183's build_with, on another panel E184's hold_and_run_panel's.",
    "Every E189 read waits on both identities of part I and on the identities of record its path stands on (E183's part "
    "I of the family on megamat, and its panel identities on validation2 and apl16; E171's part I for A1), as E188's do.",
    "The readings (READINGS) are E136's score_megamat on the reading's wirings against the half (E136's 'held' is half "
    "b, 'fit' half a, None all the flies); an arm's stage error at a reading is the mean over the wirings of the "
    "per-wiring values (E136's 'mean' row; the family's 1.049 on T against half b), its change against the family on "
    "the same wirings and flies; the error of the wirings' mean views is reported beside.",
    "An arm's megamat runs on T are E189's reads, or, for P1 and P2 at dose 1, E188's saved reads (their sha256 and "
    "lock checked by E188's loader); its S runs are E189's (step 1 for P1 and P2 at dose 1, step 1b for the others).",
    "'Moves strength', 'costs' and 'moves the co-response' are E183's strength_classes and co_classes on T against half "
    "b against the family, unchanged; 'confirmed on the other half' and 'on the other wirings' are strength_classes' "
    "'moves_strength' on T against half a and on S against half a.",
    "Step 1b's gate is written once every step-1 arm on T (18 arms) is scored on T against half b and half a: the arms "
    "that move strength at no cost (and whose holds end at no bound), ordered by their change on T against half a "
    "(lowest first; a tie to the step's order), the first six.",
    "Step 2's gate is written once step 1b's gate is written and every arm it opened is read on S (with P1 and P2 at dose "
    "1 on S): the arms read on the eight wirings whose E139 class there (E136's classify on megamat alone, with E186's "
    "bars) improves and which are confirmed on the other half, ordered by their change on S against half a (lowest "
    "first), the first three; each with its 24 panel reads and its A1 twin's four megamat reads on T.",
    "An arm 'confirmed' for the outcome is one step 2's gate names; (a) when one of them is classed 'holds' by E139's "
    "classes on the eight wirings with the held-out panels, (b) when they are all read and none holds, (c) when the gate "
    "names none; a letter that needs a read waits.",
    "'The hold's' compares each held arm's change on T against half b with its draw's change of record (E188's read of "
    "F-P1/P2-aplbouton-d1 there): it keeps less than half when its change is above half of the draw's (a draw that does "
    "not fall gives no class); (f) needs both P1 and P2.",
    "'The scalar does as much' is read on T against half b: the scalar's change against the family there, against each "
    "arm's change (fall_scalar >= fall_arm - 0.020); the scalar's runs are E158's saved grid reads of cell "
    "a31p4_k1_b0p155 (its runner's tags, from the archive or a local copy), read, not read again.",
    "(j) reads E188's sentence on each reading where C at APL->bouton dose 1 and the five draws there are read (T against "
    "half b, T against half a, T against all the flies): it stands where C costs (its change above 0.020) and the draws "
    "do not do it too (E188's draws_do_it_too: the draws' mean change at least half of C's, in its direction), and turns "
    "otherwise.",
    "The APL16 reads of step 2 are read on the four bands (E136's apl16_rows and realism_of; a flag is logged as "
    "'Realism flag:') and the APL effect through E139's calibrated readout (apl_effect_parts on run_outputs), gating "
    "nothing.",
    "Part I (A): P1 at dose 1 on P3 through the family's hold against E188's saved read F-P1-aplbouton-d1_megamat_P3: 0 "
    "differing spike counts and responses with APL on and off and both conditions' held parameters equal (E188's "
    "identity_record); (B): every score 0 (E183's zero_weights) held at the boutons on P3 against the family's saved "
    "megamat run: 0 differing counts and responses, both factors exactly 1, the weights the base's.",
    "The arms of record return within 0.001 through this score (stage_error, stage_error_base, d_stage, co_error, "
    "co_error_base on T against half b, as their experiments' score_arms.csv hold them; E184's label draws on d_stage "
    "alone, E184's co_T being another reading); otherwise the score reads (z).",
)
OPEN_POINTS: Tuple[str, ...] = (
    "K1 and K2: the means are dealt among the 35 driven glomeruli with a counted synapse (DC4, mean 0, stays at zero "
    "and is not dealt), so that each K draw is a permutation of the 36 means with DC4 fixed; dealing DC4's zero to "
    "another glomerulus would need a gain of 0 there (a score of minus infinity). The seeds are the entry's; "
    "permuted_profile's permutation is over 35 places.",
    "D is z-scored over the 36 driven glomeruli (E184's structured solution's form) before the dose; the dose's "
    "multiplier fixes its scale, and the z-scoring fixes its offset against the undriven glomeruli (score 0).",
    "E184's map is applied to the raw applied scores (the dose's multiplier and the sign times the profile, over E184's "
    "36 free glomeruli), E184's own convention for its solutions' predicted points (predicted_errors at s); the "
    "multiplier is the same on every S wiring (the bouton weights are the same), and the map's quantity is the stage "
    "error of S's mean views against half a. The map was read under the family's hold, so its prediction for the arms "
    "held at the boutons is the same as for the family's hold, noted so.",
    "Step 1b's candidates are step 1's arms on T (P1 and P2 at dose 1 are read on S in step 1 already); step 2's "
    "candidates are every arm read on the eight wirings, P1 and P2 at dose 1 included.",
    "Step 2's 'improves on the eight wirings' is E139's class read on megamat alone (E136's classify with no panel "
    "values: 'improves (held-out panels not all read)'); the class of record ('holds', 'megamat only') is read again "
    "with the panels once step 2's reads are in.",
    "A step-2 arm held at the boutons reads its panels with the bouton hold (E184's panel path with the bouton hold) "
    "and its A1 twin held at the boutons; part I's identity B is on megamat only.",
    "The scalar of record has no value in E136's per-wiring form on record; step 0 writes it, and its record check is "
    "the step-0 table itself (not a gate of (z)).",
)


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E189_bouton_draws_fall/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def profiles_dir() -> Path:
    """results/E189_bouton_draws_fall/profiles/ (created): E189's own profile files."""
    d = out_dir() / 'profiles'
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
    """The local run folder and the archive's (outputs/E189.../read/, data/model_outputs/E189.../read/)."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def gates_path() -> Path:
    return out_dir() / 'gates.json'


def identity_path(wiring: str = IDENTITY_WIRING) -> Path:
    return out_dir() / f'identity_{wiring}.json'


def fresh(*dirs: Path) -> None:
    """E187's `fresh`: each folder opened again so that the NFS client revalidates it."""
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
    tmp.write_text(json.dumps(obj, indent=1, default=_json_default) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text()) if Path(path).exists() else {}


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


def _e158g():
    from experiments import E158_calyx_grid_reads as G
    return G


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


def scalar_dirs() -> List[Path]:
    """Where the scalar of record's grid reads are (E158's runner's layout, not created here): a local copy where one
    exists (outputs/E158_calyx_released_panels/grid/read/), then the archive's."""
    G = _e158g()
    local = H.HERE / 'outputs' / 'E158_calyx_released_panels' / G.GRID / G.READ_SUB
    return ([local] if local.is_dir() else []) + [Path(G.archive_root()) / G.GRID / G.READ_SUB]


def scalar_tag(panel: str, wiring: str) -> str:
    """The scalar of record's grid read's tag (E158's runner's `grid_tag`)."""
    G = _e158g()
    return G.grid_tag(G.find_cell(SCALAR_CELL), panel, wiring)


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


def _step0():
    from analyses import E183_step0 as S0
    return S0


def _family_module():
    from experiments import E139_normalization_ladder as E139
    return E139.e136()


def _wirings(which: str = 'T') -> Tuple[str, ...]:
    from experiments import E136_stage_population_fit as F
    return tuple({'T': F.T_WIRINGS, 'S': F.S_WIRINGS, 'all': F.WIRINGS}[which])


# ---------------------------------------------------------------------------
# names and the read lists

def read_tag(arm: str, wiring: str, panel: str = PANEL) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'F-P3-aplbouton-d1_megamat_P3'; E189 reads only its step-1 and step-2 arms, and a
    panel other than megamat only for a step-1 arm (step 2's panels)."""
    if arm not in ARMS or '_' in arm or ARMS[arm].step not in ('1', '2') or (
            panel != PANEL and (panel not in STEP2_PANELS or ARMS[arm].step != '1')):
        raise ValueError(f'{arm=} {panel=}')
    return f'{arm}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str]:
    """(arm, panel, wiring) of a read tag."""
    arm, panel, wiring = str(tag).rsplit('_', 2)
    read_tag(arm, wiring, panel)
    return arm, panel, wiring


def step1_reads() -> List[Tuple[str, str, str]]:
    """Step 1's 80 reads in the entry's order: per arm in STEP1's order, per wiring of its set (S or T)."""
    return [(a, PANEL, w) for a in STEP1 for w in _wirings(ARMS[a].wirings)]


def planned_reads(step: str = '1', arms: Optional[Sequence[str]] = None,
                  gates: Optional[Mapping] = None) -> List[Tuple[str, str, str]]:
    """(arm, panel, wiring) of a step's reads in a forward lane's order: step 1's 80 in the entry's order; steps 1b and
    2 as gates.json lists them (none until the score writes the gate). `arms` a subset."""
    if step == '1':
        jobs = step1_reads()
    elif step == '1b':
        g = (gates or {}).get('1b') or {}
        jobs = [tuple(x) for x in (g.get('reads') or [])]
    elif step == '2':
        g = (gates or {}).get('2') or {}
        jobs = [tuple(x) for x in (g.get('reads') or [])]
    else:
        raise ValueError(f'{step=}')
    if arms is not None:
        bad = [a for a in arms if a not in ARMS]
        if bad:
            raise ValueError(f'not arms of E189: {bad}')
        jobs = [j for j in jobs if j[0] in set(arms)]
    return jobs


# ---------------------------------------------------------------------------
# the profiles (pure where they take their inputs)

def counted_means(w_aplpn: pd.Series, driven: Sequence[str]) -> pd.Series:
    """The mean counted APL->bouton weight per bouton of each driven glomerulus (the family's unscaled wAPLPN, indexed
    with a 'glomerulus' level), 0 for a driven glomerulus with no bouton."""
    m = w_aplpn.groupby(level='glomerulus').mean()
    m.index = m.index.astype(str)
    return m.reindex([str(g) for g in driven]).fillna(0.0).astype(float).rename('mean')


def _log_or_zero(x: pd.Series) -> pd.Series:
    v = x.to_numpy(dtype=float)
    out = np.zeros(len(v))
    ok = v > 0
    out[ok] = np.log(v[ok])
    return pd.Series(out, index=x.index)


def evened_profile(means: pd.Series) -> pd.Series:
    """Ev: each glomerulus's score -ln(its mean), so that the means are equal after the factor; 0 where the mean is 0
    (DC4)."""
    return (-_log_or_zero(means)).rename('score')


def sharpened_profile(means: pd.Series) -> pd.Series:
    """Sh: each glomerulus's score ln(its mean), so that the counted profile is squared; 0 where the mean is 0."""
    return _log_or_zero(means).rename('score')


def dealt_means(means: pd.Series, driven: Sequence[str], seed: int) -> pd.Series:
    """The means dealt to other glomeruli: E183 step 0's `permuted_profile` of the means among the driven glomeruli with
    a counted synapse (mean > 0), seed `seed`; a glomerulus with none (DC4) keeps its 0 (OPEN_POINTS)."""
    g = [str(x) for x in driven]
    m = means.reindex(g).fillna(0.0).astype(float)
    have = [x for x in g if m[x] > 0]
    d = _step0().permuted_profile(m, have, int(seed))
    return pd.Series([float(d[x]) if x in d.index else 0.0 for x in g], index=pd.Index(g, name='glomerulus'),
                     name='mean')


def dealt_profile(means: pd.Series, driven: Sequence[str], seed: int) -> pd.Series:
    """K: the score ln(dealt mean / own mean) (`dealt_means`), so that the glomeruli's means become the dealt ones; 0
    where either is 0."""
    g = [str(x) for x in driven]
    m = means.reindex(g).fillna(0.0).astype(float)
    d = dealt_means(m, g, seed)
    return (_log_or_zero(d) - _log_or_zero(m)).rename('score')


def drive_profile(drive: pd.Series, driven: Sequence[str]) -> pd.Series:
    """D: the drive (E184's `glomerulus_drive`) z-scored over the driven glomeruli as E184's structured solution takes
    it (E184's `zscore`)."""
    g = [str(x) for x in driven]
    d = drive.copy()
    d.index = d.index.astype(str)
    return _e184().zscore(d.reindex(g).astype(float)).rename('score')


def own_profiles(means: pd.Series, drive: pd.Series, driven: Sequence[str]) -> Dict[str, pd.Series]:
    """E189's own profiles over the driven glomeruli: D, Ev, Sh, K1, K2 (pure on their inputs)."""
    out = {'D': drive_profile(drive, driven), 'Ev': evened_profile(means), 'Sh': sharpened_profile(means)}
    for k, s in K_SEEDS.items():
        out[k] = dealt_profile(means, driven, s)
    return {k: out[k] for k in OWN_PROFILES}


def means_after(w_aplpn: pd.Series, scores: Mapping[str, float], W: Optional[pd.DataFrame] = None) -> pd.Series:
    """Each glomerulus's mean APL->bouton weight per bouton after a profile's factor (E183's `site_factor` at
    'aplbouton' on `w_aplpn`)."""
    f = _e183().site_factor(SITE, dict(scores), W, w_aplpn)
    w = w_aplpn * f.to_numpy(dtype=float)
    m = w.groupby(level='glomerulus').mean()
    m.index = m.index.astype(str)
    return m


def own_file_text(scores: pd.Series, glomeruli: Sequence[str]) -> str:
    """An E189 profile's file in the screen's format (E183 step 0's `profile_frame` over `glomeruli`, '%.17g')."""
    return _step0().profile_frame(scores, glomeruli).to_csv(index=False, float_format=OWN_FORMAT)


def profile_inputs() -> dict:
    """The inputs of E189's own profiles: the 36 driven glomeruli (E183's profiles.json, checked by E188's
    `e183_profiles_record`), C's glomeruli, the counted means per wiring (checked equal on every wiring) and E184's
    drive; with a record."""
    E183, E184, E188 = _e183(), _e184(), _e188()
    c, driven, prec = E188.e183_profiles_record()
    means, rec_w = None, {}
    for w in _wirings('all'):
        bw, _ = E183.base_weights(BASE, w)
        m = counted_means(bw['wAPLPN_unscaled'], driven)
        rec_w[w] = hashlib.sha256(np.ascontiguousarray(bw['wAPLPN_unscaled'].to_numpy(dtype=float))).hexdigest()
        if means is None:
            means, w0 = m, bw['wAPLPN_unscaled']
        elif not np.array_equal(m.to_numpy(), means.to_numpy()):
            raise RuntimeError(f"the counted APL->bouton means differ on {w}: the counted profiles need one wiring")
    free = list(E184.free_glomeruli())
    if [str(x) for x in free] != [str(x) for x in driven]:
        raise RuntimeError("E184's free glomeruli are not E183's 36 driven glomeruli")
    drive = E184.glomerulus_drive()
    dcache = E184.out_dir() / 'drive_megamat.csv'
    return dict(c=c, driven=driven, glomeruli=list(c.index.astype(str)), means=means, w_aplpn=w0, drive=drive,
                record=dict(profiles=prec, wAPLPN_sha256_by_wiring=rec_w, drive_file=str(dcache),
                            drive_sha256=_sha256_file(dcache) if dcache.exists() else None,
                            free_glomeruli_are_driven=True))


def write_own_profiles(profiles: Mapping[str, pd.Series], glomeruli: Sequence[str]) -> Dict[str, dict]:
    """profiles/<name>.csv for E189's own profiles (refused where a file exists with other contents: the lock records
    them); each file's record."""
    out = {}
    for n, p in profiles.items():
        path = profiles_dir() / f'{n}.csv'
        _step0().write_guarded(path, own_file_text(p, glomeruli))
        back = _e183().load_profile(n, root=profiles_dir())
        out[n] = dict(file=path.name, sha256=_sha256_file(path), scores={str(g): float(v) for g, v in back.items()})
    return out


def load_profiles(names: Sequence[str], lock: Optional[Mapping] = None) -> Dict[str, pd.Series]:
    """Profiles by name: 'C' and 'P' the screen's files (their sha256 E183's lock's), P1..P5 E188's files of record
    (their sha256 E188's lock's), E189's own from profiles/ (their sha256 the lock's when `lock` is given)."""
    E183, E188 = _e183(), _e188()
    out = {}
    for n in names:
        if n in ('C', 'P'):
            out.update(E183.load_profiles([n], E183.require_lock(check_git=False)))
        elif n in DRAWS:
            out.update(E188.load_profiles([n], E188.require_lock(check_git=False)))
        elif n in OWN_PROFILES:
            p = profiles_dir() / f'{n}.csv'
            if lock is not None:
                want = ((lock.get('profiles') or {}).get('own') or {}).get(n, {}).get('sha256')
                if not want or not p.exists() or _sha256_file(p) != want:
                    raise RuntimeError(f"profiles/{n}.csv is not the lock's")
            out[n] = E183.load_profile(n, root=profiles_dir())
        else:
            raise ValueError(f'{n=}')
    return out


# ---------------------------------------------------------------------------
# the weights, the holds and a read

def gain_spec(arm: str):
    """An arm as E183's `ArmSpec` (one part: profile, site, dose, sign), for E183's `arm_weights`."""
    E183 = _e183()
    a = ARMS[arm]
    return E183.ArmSpec(arm, a.base, (E183.Part(a.profile, a.site, a.dose, int(a.sign)),), 'E189', a.role)


def arm_weights(arm: str, wiring: str, profiles: Optional[Mapping[str, pd.Series]] = None,
                lock: Optional[Mapping] = None):
    """An arm's four unscaled APL weights on a wiring: E183's `arm_weights` of its one part on E183's `base_weights` of
    its base. Returns (weights, base weights, the wiring's claw x bouton matrix, factor record)."""
    E183 = _e183()
    spec = gain_spec(arm)
    bw, W = E183.base_weights(ARMS[arm].base, wiring)
    profs = dict(profiles) if profiles is not None else load_profiles([ARMS[arm].profile], lock)
    w, rec = E183.arm_weights(spec, bw, W, profs)
    return w, bw, W, rec


def hold_form(hold: str) -> dict:
    """A hold's form: 'family' E161's E139 form; 'bouton' the same with `tied_on` the APL->bouton scale alone."""
    E161 = _e161()
    base = dict(E161.HOLD_FORMS['E139'])
    if hold == 'family':
        return base
    if hold == 'bouton':
        return dict(base, tied_on=BOUTON_TIED_ON)
    raise ValueError(f'{hold=}')


def hold_boutons(built, params: Mapping[str, float], targets: Tuple[int, int], size: int, label: str = '') -> dict:
    """'Held at the boutons': pyolfsysm.tuning's `hold_rates` with E139's brackets and steps and `tied_on` the
    APL->bouton scale alone; the APL-off condition E161's."""
    from experiments.E69_kc_firing_ceiling import BISECT_ITERS
    from pyolfsysm import tuning
    hf = hold_form('bouton')
    return tuning.hold_rates(built.sim, dict(params), target_off=int(targets[0]), target_on=int(targets[1]),
                             size=int(size), off_params=dict(_e161().APL_OFF), tied_on=hf['tied_on'],
                             thr_bracket=hf['thr_bracket'], thr_step=hf['thr_step'], apl_bracket=hf['apl_bracket'],
                             apl_step=hf['apl_step'], label=label, max_iters=BISECT_ITERS)


def _build_on(base: str, wiring: str, panel: str, p0: Mapping[str, float], weights: Mapping[str, pd.Series]):
    """A base's model on a panel's input with the four unscaled APL weights set in place: E183's `build_with` on
    megamat; on another panel E184's `hold_and_run_panel`'s build."""
    from experiments import E134_population_baseline as B
    E183, E171 = _e183(), _e171()
    if panel == PANEL:
        return E183.build_with(base, wiring, p0, weights)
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
    return built


def hold_and_run_boutons(base: str, wiring: str, panel: str, weights: Mapping[str, pd.Series], label: str) -> dict:
    """E183's `hold_and_run` (E184's `hold_and_run_panel` on another panel) with the hold at the boutons
    (`hold_boutons`): the base's model from its start (E171's `start_of`) with `weights`, both rates held at the start
    run's own response counts, both conditions run with every stage saved (E134's `run_stages`, which must give the
    hold's outputs exactly). Returns the same dict as E183's `hold_and_run`."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161, E171, E183 = _e161(), _e171(), _e183()
    t0 = time.time()
    with _family_module() as F:
        lock = R.require_lock()
        p0, start = E171.start_of(base, wiring, panel)
        orn = B.panel_input(panel)
        read_targets = F.read_targets(wiring, panel, orn.shape[1], lock)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built = _build_on(base, wiring, panel, p0, weights)
    hold = hold_boutons(built, p0, targets[:2], size, label=label)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    _, rv, _ = built.vars()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, built=built,
                start_run=start, start_params=p0, thresholds=np.asarray(rv.kc.thr, dtype=float).ravel(),
                seconds=round(time.time() - t0, 1), peak_rss_gb=E183._peak_rss_gb())


def hold_and_run_arm(arm: str, wiring: str, panel: str, weights: Mapping[str, pd.Series], W: pd.DataFrame,
                     label: str) -> dict:
    """An arm's model held and run: the family's hold through E183's `hold_and_run` (megamat) or E184's
    `hold_and_run_panel` (another panel), unchanged; held at the boutons through `hold_and_run_boutons`."""
    a = ARMS[arm]
    if a.hold == 'family':
        if panel == PANEL:
            rr = _e183().hold_and_run(a.base, wiring, weights, label)
        else:
            rr = _e184().hold_and_run_panel(a.base, wiring, panel, weights, label)
    else:
        rr = hold_and_run_boutons(a.base, wiring, panel, weights, label)
    return rr


def run_read(arm: str, wiring: str, panel: str = PANEL, lock: Optional[Mapping] = None, label: str = 'E189') -> dict:
    """One read without claiming or saving: the arm's weights (`arm_weights`, E189's own profiles checked against
    `lock`) through `hold_and_run_arm`; adds 'weights', 'base_weights', 'W' and 'factor_record'."""
    w, bw, W, rec = arm_weights(arm, wiring, lock=lock)
    rr = hold_and_run_arm(arm, wiring, panel, w, W, f'{label} {arm}_{panel}_{wiring}')
    rr.update(weights=w, base_weights=bw, W=W, factor_record=rec)
    return rr


# ---------------------------------------------------------------------------
# the lock

def entry_text(path: Optional[Path] = None) -> str:
    """E189's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph (which changes as it runs)."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E189\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E189')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


def _arms_json() -> dict:
    return _js({a: asdict(s) for a, s in ARMS.items()})


def _same_arms(lock: Mapping) -> None:
    """RuntimeError unless the lock's arms and step 1's reads are the code's."""
    if lock.get('arms') != _arms_json() or lock.get('step1') != list(STEP1) or \
            lock.get('step1_reads') != [list(x) for x in step1_reads()]:
        raise RuntimeError("the lock's arms or steps are not the code's")


RECORD_VALUE_KEYS: Tuple[str, ...] = ('stage_error', 'stage_error_base', 'd_stage', 'co_error', 'co_error_base')


def recorded_values() -> Dict[str, dict]:
    """The values on record of step 0's arms (STEP0_ARMS) on T against half b, as their experiments' scores hold them:
    E183's, E187's and E188's score_arms.csv (RECORD_VALUE_KEYS), E184's score_points_F_aplbouton.csv (d_stage alone,
    its 'change_T_mean'); with each file's sha256."""
    out = {}
    mods = {'E183': _e183(), 'E187': _e187(), 'E188': _e188()}
    for src, mod in mods.items():
        p = mod.out_dir() / 'score_arms.csv'
        df = pd.read_csv(p).set_index('arm')
        sha = _sha256_file(p)
        for a in STEP0_ARMS:
            s = ARMS[a]
            if s.source != src or a not in df.index:
                continue
            row = df.loc[a]
            rec = {k: float(row[k]) for k in RECORD_VALUE_KEYS if k in row.index and pd.notna(row[k])}
            out[a] = dict(source=src, file=str(p), file_sha256=sha, **rec)
    p = _e184().out_dir() / 'score_points_F_aplbouton.csv'
    df = pd.read_csv(p).set_index('point')
    for a in STEP0_ARMS:
        s = ARMS[a]
        if s.source == 'E184' and s.profile in df.index:
            out[a] = dict(source='E184', file=str(p), file_sha256=_sha256_file(p),
                          d_stage=float(df.loc[s.profile, 'change_T_mean']))
    return out


def e184_tag(arm: str, wiring: str) -> str:
    """The tag of an E184 label draw's read on T (E184's read list)."""
    return f"F-E184p-aplbouton-{ARMS[arm].profile}-x2_{PANEL}_{wiring}"


def identity_records() -> dict:
    """What part I's identities must return: (A) E188's saved read of P1 at dose 1 on P3 (its run's info: host, lock,
    the hold's factors, the weights' sha256); (B) the family's saved megamat run on P3 (its tag, source and counts),
    with both factors 1."""
    E161, E171, E188 = _e161(), _e171(), _e188()
    tag = f'{IDENTITY_ARM}_{PANEL}_{IDENTITY_WIRING}'
    fresh(*E188.read_dirs())
    j = next((Path(d) / f'{tag}_run.json' for d in E188.read_dirs() if (Path(d) / f'{tag}_run.json').exists()), None)
    if j is None:
        raise FileNotFoundError(f"E188's saved read {tag} is not on hand")
    info = json.loads(j.read_text())      # a saved run's <tag>_run.json is its info
    h = info.get('hold') or {}
    _, run = E171.start_of(BASE, IDENTITY_WIRING, PANEL)
    off, on = E161.family_counts(run)
    return dict(
        A=dict(arm=IDENTITY_ARM, wiring=IDENTITY_WIRING, hold='family', against=tag, against_file=str(j),
               against_sha256=_sha256_file(j), against_host=info.get('host'), against_lock_sha256=info.get('lock_sha256'),
               thr_factor=h.get('thr_factor'), apl_factor=h.get('apl_factor'), hold_n_sims=h.get('n_sims'),
               weights_sha256=info.get('e183_weights_sha256'),
               rule=("0 differing spike counts and responses with APL on and off, and both conditions' held parameters "
                     "the saved read's (E188's identity_record)")),
        B=dict(wiring=IDENTITY_WIRING, hold='bouton', weights="every score 0 at every site (E183's zero_weights)",
               against=run.tag, against_source=run.source, counts_off=off, counts_on=on, thr_factor=1.0, apl_factor=1.0,
               rule="0 differing spike counts and responses with APL on and off, both factors exactly 1"))


def lock_contents() -> dict:
    """The definitions the lock fixes: the entry's text, the profiles (C's and the draws' files of record, E189's own
    with their scores and sha256, their inputs), the arms and the reads of every step (step 1's 80 in order; 1b and 2
    gated), the starts, both holds, part I with what each identity must return, the arms of record with their recorded
    values, the scalar of record, the map's source, the bars, the classes, the outcomes, STATEMENTS and OPEN_POINTS, with
    the other experiments' locks' and runners' sha256. Writes E189's own profile files (guarded)."""
    E161, E171, E183, E184, E187, E188 = _e161(), _e171(), _e183(), _e184(), _e187(), _e188()
    lk183, lk187, lk188 = (E183.require_lock(check_git=False), E187.require_lock(check_git=False),
                           E188.require_lock(check_git=False))
    pin = profile_inputs()
    own = own_profiles(pin['means'], pin['drive'], pin['driven'])
    files = write_own_profiles(own, pin['glomeruli'])
    means_after_ev = means_after(pin['w_aplpn'], own['Ev'])
    draws = {n: dict(lk188['draws']['files'][n], file=str(E188.profiles_dir() / f'{n}.csv')) for n in DRAWS}
    for n in DRAWS:
        if _sha256_file(Path(draws[n]['file'])) != draws[n]['sha256']:
            raise RuntimeError(f"E188's profiles/{n}.csv is not E188's lock's")
    for a, s in ARMS.items():
        if s.source == 'E183' and s.step == 'record':
            if a not in E183.ARMS or E183.ARMS[a].parts != gain_spec(a).parts:
                raise RuntimeError(f"{a}: E189's spec is not the screen's")
        if s.source == 'E188' and a in E188.ARMS:
            e = E188.ARMS[a]
            if (e.profile, e.site, e.dose, e.sign, e.base, e.context) != (s.profile, s.site, s.dose, s.sign, s.base, ONE):
                raise RuntimeError(f"{a}: E189's spec is not E188's")
        if s.source == 'E187' and a in E187.ARMS and E187.gain_spec(E187.ARMS[a].gain).parts != gain_spec(a).parts:
            raise RuntimeError(f"{a}: E189's spec is not E187's")
    starts = {}
    for base, ws in ((BASE, _wirings('all')), (FITTED_BASE, _wirings('T'))):
        for w in ws:
            _, run = E171.start_of(base, w, PANEL)
            off, on = E161.family_counts(run)
            starts[f'{base}_{PANEL}_{w}'] = dict(tag=run.tag, source=run.source, counts_off=off, counts_on=on)
    G = _e158g()
    cell = G.find_cell(SCALAR_CELL)
    scalar_runs = {}
    for w in _wirings('all'):
        tag = scalar_tag(PANEL, w)
        arch = Path(G.archive_root()) / G.GRID / G.READ_SUB / f'{tag}_run.json'
        scalar_runs[w] = dict(tag=tag, archived=arch.exists(),
                              run_json_sha256=_sha256_file(arch) if arch.exists() else None)
    runners = {n: _sha256_file(H.HERE / 'experiments' / f'{m.EXPERIMENT}.py') for n, m in
               (('e183', E183), ('e184', E184), ('e187', E187), ('e188', E188))}
    map_files = {n: _sha256_file(E184.out_dir() / n) for n in ('read_list.csv', 'sensitivity_F_aplbouton.csv',
                                                               'solutions_F_aplbouton.json')}
    et = entry_text()
    s1 = step1_reads()
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=hashlib.sha256(et.encode()).hexdigest()),
        wirings=dict(S=list(_wirings('S')), T=list(_wirings('T'))), panel=PANEL, base=BASE, fitted_base=FITTED_BASE,
        site=SITE,
        profiles=dict(
            C=pin['record']['profiles']['C'], driven=pin['driven'], profiles_json=pin['record']['profiles']['profiles_json'],
            draws=draws, e188_lock_sha256=lk188['sha256'],
            own=files, own_format=OWN_FORMAT, k_seeds=K_SEEDS, no_synapse=NO_SYNAPSE,
            counted_means={str(g): float(v) for g, v in pin['means'].items()},
            counted_means_after_ev={str(g): float(means_after_ev.get(str(g), np.nan)) for g in pin['driven']},
            dealt_means={k: {str(g): float(v) for g, v in dealt_means(pin['means'], pin['driven'], s).items()}
                         for k, s in K_SEEDS.items()},
            drive={str(g): float(pin['drive'].get(str(g), np.nan)) for g in pin['driven']},
            inputs=pin['record'], words=PROFILE_WORDS),
        arms=_arms_json(), step1=list(STEP1), step1_reads=[list(x) for x in s1], twins=TWINS, steps=STEPS,
        step1b_max=STEP1B_MAX, step2_max=STEP2_MAX, step2_panels=list(STEP2_PANELS),
        n_reads=dict(step1=len(s1), step1b_at_most=STEP1B_MAX * len(_wirings('S')),
                     step2_at_most=STEP2_MAX * (len(STEP2_PANELS) * len(_wirings('all')) + len(_wirings('T')))),
        gated_lists=("steps 1b and 2 are written to results/E189_bouton_draws_fall/gates.json by the score, once "
                     "decided, and never rewritten (gates.json's '1b' and '2', each with its 'reads')"),
        record=dict(arms=list(STEP0_ARMS), random=list(RANDOM_OF_RECORD), values=recorded_values(), tolerance=1e-3,
                    keys=list(RECORD_VALUE_KEYS)),
        identities=identity_records(),
        starts=starts,
        holds={h: dict(hold_form(h), words=HOLD_WORDS[h], form=('E139' if h == 'family' else BOUTON_HOLD_FORM))
               for h in HOLDS},
        hold_off=E161.APL_OFF,
        scalar=dict(name=SCALAR, cell=SCALAR_CELL, cell_def=_js(asdict(cell)), runs=scalar_runs,
                    e158_lock_sha256=_sha256_file(H.HERE / 'experiments' / 'E158_lock.json'),
                    words=("E158's cell at the family's additive term (pn_inhadd 31.4088), KC-KC x1 and APL->bouton "
                           "x0.155, read, not read again")),
        map=dict(source="E184's build_map('aplbouton', 'F') (its entries cache, no simulation)", files=map_files,
                 glomeruli=list(E184.free_glomeruli())),
        readings={k: dict(wirings=v[0], half=v[1], words=READING_WORDS[k]) for k, v in READINGS.items()},
        bars=dict(stage=BAR_STAGE, stages=E183.STAGE_BARS, se_times=SE_TIMES, co_spread=CO_SPREAD,
                  co_spread_matched=CO_SPREAD_MATCHED, co_on=CO_ON, fitted_model=FITTED_MODEL, family_all8=FAMILY_ALL8,
                  hold_keeps=HOLD_KEEPS, set_mean=SET_MEAN, set_below=SET_BELOW, direction_pairs=DIRECTION_PAIRS,
                  draws_too=DRAWS_TOO, panel_pays=PANEL_PAYS),
        classes=CLASSES, outcomes=OUTCOMES, statements=list(STATEMENTS), open_points=list(OPEN_POINTS),
        locks=dict(e183=lk183['sha256'], e187=lk187['sha256'], e188=lk188['sha256'], e161=_sha256_file(E161.LOCK_PATH),
                   e171=_sha256_file(E171.LOCK_COPY), e184=_sha256_file(E184.LOCK_COPY)),
        runners=runners, time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'runners', 'previous_lock_sha256')


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E189_lock.json and results/.../lock.json with the same
    bytes; commit the first before any read. Once reads exist, a new lock may change only VOLATILE entries and the
    commits."""
    rec = lock_contents()
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        changed = sorted(k for k in set(old) | set(rec) if k not in VOLATILE and not k.endswith(('_commit', '_dirty'))
                         and json.dumps(old.get(k), default=_json_default, sort_keys=True)
                         != json.dumps(rec.get(k), default=_json_default, sort_keys=True))
        if len(reads_table()) and changed:
            raise RuntimeError(f'reads exist and the new lock changes {changed}')
        rec['previous_lock_sha256'] = _sha256_file(LOCK_COPY)
    text = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E189_lock.json committed with no uncommitted change, unless not `check_git`, and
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
# part I, the identities

def identity_b_record(rr: Mapping, weights_are_base: bool) -> dict:
    """Identity B's record (pure on its inputs): the differing spike counts and responses with APL on and off against
    the start run (the family's saved megamat run), the hold's factors and simulations; 'exact' when every count is 0,
    both factors are exactly 1 and the weights are the base's."""
    from kcq import stage_readings as R
    E161 = _e161()
    start, hold = rr['start_run'], rr['hold']
    rec = dict(against=start.tag, against_source=start.source, targets=[int(x) for x in rr['targets'][:2]],
               thr_factor=float(hold['thr_factor']), apl_factor=float(hold['apl_factor']),
               hold_n_sims=int(hold['n_sims']), weights_are_base=bool(weights_are_base),
               differ={f'{c}_{k}': E161._differ(rr['out'][c][k], start.conditions[c][k])
                       for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
               params_equal_start=_js(rr['params']) == _js(rr['start_params']))
    rec['exact'] = bool(rec['thr_factor'] == 1.0 and rec['apl_factor'] == 1.0 and weights_are_base
                        and all(v == 0 for v in rec['differ'].values()))
    return rec


def identity_a(lock: Mapping) -> dict:
    """Identity A: P1 at dose 1 on P3 through the family's hold (`run_read`) against E188's saved read (E188's
    `identity_record`)."""
    from kcq import stage_readings as R
    E188 = _e188()
    fresh(*E188.read_dirs())
    saved = R.load_step3_run(f'{IDENTITY_ARM}_{PANEL}_{IDENTITY_WIRING}', dirs=E188.read_dirs())
    rr = run_read(IDENTITY_ARM, IDENTITY_WIRING, PANEL, lock, label='E189 identity A')
    rec = dict(E188.identity_record(rr, saved), seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'],
               factor_record=rr['factor_record'])
    del rr
    gc.collect()
    return rec


def identity_b() -> dict:
    """Identity B: every score 0 at every site (E183's `zero_weights`) held at the boutons on P3 against the family's
    saved megamat run (`identity_b_record`)."""
    E183 = _e183()
    bw, W = E183.base_weights(BASE, IDENTITY_WIRING)
    zw = E183.zero_weights(bw, W)
    same = bool(all(np.array_equal(zw[c].to_numpy(), bw[c].to_numpy()) for c in E183.CELLS))
    rr = hold_and_run_boutons(BASE, IDENTITY_WIRING, PANEL, zw, label='E189 identity B')
    rec = dict(identity_b_record(rr, same), seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    del rr
    gc.collect()
    return rec


def part_identity(which: Sequence[str] = ('A', 'B'), write: bool = True) -> dict:
    """Part I: identity A and identity B (`which`), each written to identity_P3.json as it ends, merged with the other's
    record when it was made under the same lock."""
    lock = require_lock()
    old = _read_json(identity_path())
    rec = dict(old) if old.get('lock_sha256') == lock['sha256'] else {}
    rec.update(wiring=IDENTITY_WIRING, lock_sha256=lock['sha256'])
    for k in which:
        t0 = time.time()
        r = dict(host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'), **_commits())
        try:
            r.update(identity_a(lock) if k == 'A' else identity_b())
        except (RuntimeError, ValueError, FileNotFoundError) as e:
            r.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False)
        r['seconds_total'] = round(time.time() - t0, 1)
        rec[k] = r
        print(f"E189 identity {k} on {IDENTITY_WIRING}: exact {r.get('exact')}, differ {r.get('differ')}, hold "
              f"x{r.get('thr_factor')} / x{r.get('apl_factor')}, {r['seconds_total']:.0f} s"
              f"{', ' + r['error'] if 'error' in r else ''}", flush=True)
        rec['exact'] = {x: (rec.get(x) or {}).get('exact') for x in ('A', 'B')}
        if write:
            _write_json(identity_path(), rec)
    return rec


def identity_state(lock: Optional[Mapping] = None) -> str:
    """'exact' (both identities exact under the committed lock), 'failed' (either failed) or 'missing'."""
    lock = lock if lock is not None else require_lock(check_git=False)
    fresh(out_dir())
    rec = _read_json(identity_path())
    if not rec or rec.get('lock_sha256') != lock.get('sha256'):
        return 'missing'
    ex = [(rec.get(k) or {}).get('exact') for k in ('A', 'B')]
    if any(x is False for x in ex):
        return 'failed'
    return 'exact' if all(x is True for x in ex) else 'missing'


def identities_of_record(arm: str, panel: str) -> Dict[str, str]:
    """The identities of record a read stands on: E183's part I of the family on megamat (and its panel identity on
    validation2 and apl16) for base F; E171's part I for A1."""
    a = ARMS[arm]
    E183 = _e183()
    if a.base == FITTED_BASE:
        return {'E171 real': _e171().identity_state('real')}
    out = {'E183 F megamat': E183.identity_state(BASE)}
    if panel in E183.A2_PANELS:
        out[f'E183 F {panel}'] = E183.identity_state(BASE, panel)
    return out


# ---------------------------------------------------------------------------
# the reads

def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag (the folder made `fresh` first)."""
    fresh(out_dir())
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def profile_sha(lock: Mapping, profile: str) -> str:
    """A profile's sha256 of record: C's E183's lock's, a draw's E188's lock's, E189's own the lock's."""
    pr = lock['profiles']
    if profile == 'C':
        return pr['C']['sha256']
    if profile in DRAWS:
        return pr['draws'][profile]['sha256']
    return pr['own'][profile]['sha256']


def save_read(arm: str, wiring: str, panel: str, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet and <tag>_boutons.parquet
    beside, its row in reads_<host>_<lane>.csv and its provenance in provenance_read_<host>_<lane>.json."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161, E183 = _e161(), _e183()
    tag = read_tag(arm, wiring, panel)
    spec = ARMS[arm]
    hold_name = E161.HOLD_FORM if spec.hold == 'family' else BOUTON_HOLD_FORM
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = E183.factors_tables(wiring, rr)
    prof_sha = {spec.profile: profile_sha(lock, spec.profile)}
    info = _js(dict(model='C2', wiring=wiring, panel=panel, reading='read', arm=arm, base=spec.base, hold_kind=spec.hold,
                    step=spec.step, spec=asdict(spec), gain_spec=asdict(gain_spec(arm)), params=p, params_off=poff,
                    start_params=rr['start_params'], start_run=rr['start_run'].tag, hold_form=hold_name,
                    hold_tied_on=list(hold_form(spec.hold)['tied_on']), factor_record=rr['factor_record'],
                    profiles_sha256=prof_sha,
                    hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                    lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, time=_now(),
                    **{k: v for k, v in built.info.items() if str(k).startswith('e183_')}))
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        _put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
    fr = rr['factor_record']['parts']
    row = dict(tag=tag, arm=arm, base=spec.base, hold=spec.hold, step=spec.step, role=spec.role, profile=spec.profile,
               site=spec.site, dose=spec.dose, sign=spec.sign, panel=panel, wiring=wiring, hold_form=hold_name,
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        row.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max())})
    co = {}
    if panel == PANEL:
        co = E183.read_coresponse(rr, tag, wiring)
    elif panel == 'validation2':
        co = E183.read_coresponse(rr, tag, wiring, panel, V2_CO_READING)
    row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
               multipliers=json.dumps([r['applied_multiplier'] for r in fr]),
               factor_min=min((r['factor_min'] for r in fr), default=1.0),
               factor_max=max((r['factor_max'] for r in fr), default=1.0),
               wAPLPN_sum_ratio=float(bt.wAPLPN.sum() / bt.wAPLPN_base.sum()),
               **{f'{c}_sha256': built.info['e183_weights_sha256'][c] for c in E183.CELLS}, **co,
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], profiles_sha256=json.dumps(prof_sha), **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', row)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return row


def read(arm: str, wiring: str, panel: str, lane: str, lock: Mapping, reclaim: bool = False,
         done: Optional[set] = None) -> Optional[dict]:
    """One read, claimed by mkdir of results/.../claims/<tag>/ (E134's `claim`; None if done or claimed elsewhere;
    released on failure), refused until part I and the identities of record it stands on are exact: `run_read`, then
    `save_read`."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, wiring, panel)
    if done is not None and tag in done:
        return None
    st = identity_state(lock)
    if st != 'exact':
        raise RuntimeError(f"{tag}: E189's part I is {st}")
    rec = identities_of_record(arm, panel)
    if any(v != 'exact' for v in rec.values()):
        raise RuntimeError(f'{tag}: the identities of record are {rec}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E189 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(arm, wiring, panel, lock)
        row = save_read(arm, wiring, panel, rr, lane, lock)
        print(f"E189 {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, rate on {row['rate_on']:.4f} / off "
              f"{row['rate_off']:.4f}, hold x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g} in "
              f"{row['hold_n_sims']} simulations, co-response error {row.get('co_error', float('nan')):.3f}",
              flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def part_read(lane: str, step: str = '1', arms: Optional[Sequence[str]] = None, reverse: bool = False,
              reclaim: bool = False, max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a step's reads (`planned_reads`; 1b and 2 as gates.json lists them), reversed with `reverse`, skipping
    what is done or claimed elsewhere, under the committed lock (with the code's arms), E189's exact part I (a failed
    one stops the lane: outcome (z)) and the identities of record. After a read, once the memory passes `max_rss_gb`,
    the process exits with EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    _same_arms(lock)
    st = identity_state(lock)
    if st == 'failed':
        raise RuntimeError("E189's part I failed (outcome (z)); no read runs")
    if st != 'exact':
        log(f"E189 lane {lane}: E189's part I is not recorded exact under this lock; no read runs yet")
        return 0
    fresh(out_dir())
    jobs = planned_reads(step, arms, _read_json(gates_path()))
    if not jobs:
        log(f'E189 lane {lane}: no reads listed for step {step}')
        return 0
    n = 0
    for a, p, w in (jobs[::-1] if reverse else jobs):
        row = read(a, w, p, lane, lock, reclaim, set(reads_table().tag))
        if row is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E189 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E189 lane {lane} step {step}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> pd.DataFrame:
    """Every planned read (step 1, and steps 1b and 2 as gates.json lists them) with its state (done, claimed,
    open)."""
    done = set(reads_table().tag)
    cdir = out_dir() / 'claims'
    claims = {p.name for p in cdir.glob('*')} if cdir.exists() else set()
    gates = _read_json(gates_path())
    rows = []
    for step in ('1', '1b', '2'):
        for i, (a, p, w) in enumerate(planned_reads(step, gates=gates)):
            t = read_tag(a, w, p)
            rows.append(dict(step=step, index=i, tag=t, state='done' if t in done else 'claimed' if t in claims
                             else 'open'))
    df = pd.DataFrame(rows)
    log(df.to_string(index=False) if len(df) else 'E189: no reads planned')
    if len(df):
        log(df.groupby(['step', 'state']).size().to_string())
    return df


# ---------------------------------------------------------------------------
# the classes (pure: the score passes the values in)

def fall_class(arm_vals: Mapping[str, Mapping[str, float]], base_vals: Mapping[str, Mapping[str, float]]) -> dict:
    """'Confirmed' on a reading (pure): the mean of the per-wiring changes of the stage error (arm minus the family on
    the same wiring) below -0.020 and below minus twice its standard error (the SD over sqrt(n)); None while a wiring
    is missing on either side."""
    ws = [w for w in base_vals if w in arm_vals]
    if not ws or len(ws) < len(base_vals):
        return dict(change=None, se=None, confirmed=None, n=len(ws))
    d = [float(arm_vals[w]['stage']) - float(base_vals[w]['stage']) for w in ws]
    m = float(np.mean(d))
    se = float(np.std(d, ddof=1) / np.sqrt(len(d))) if len(d) > 1 else float('nan')
    return dict(change=m, se=se, confirmed=bool(m < -BAR_STAGE and -m > SE_TIMES * se), n=len(ws),
                changes=dict(zip(ws, d)))


def falls_as_a_set(changes: Sequence[Optional[float]], n_total: int = len(DRAWS)) -> Optional[bool]:
    """'Falls as a set' (pure): the mean change below SET_MEAN and at least SET_BELOW below zero; None until all
    `n_total` are read."""
    x = [float(v) for v in changes if v is not None and np.isfinite(v)]
    if len(x) < n_total:
        return None
    return bool(np.mean(x) < SET_MEAN and sum(v < 0 for v in x) >= SET_BELOW)


def a_direction(draws: Sequence[Optional[float]], reverses: Sequence[Optional[float]]) -> Optional[bool]:
    """'A direction' (pure): a draw and its reverse differ in sign in at least DIRECTION_PAIRS of the pairs; None until
    every pair is read."""
    pairs = list(zip(draws, reverses))
    if any(a is None or b is None or not np.isfinite(a) or not np.isfinite(b) for a, b in pairs):
        return None
    return bool(sum(np.sign(a) * np.sign(b) < 0 for a, b in pairs) >= DIRECTION_PAIRS)


def keeps_less_than_half(held_change: Optional[float], record_change: Optional[float]) -> Optional[bool]:
    """'The hold's' for one draw (pure): held at the boutons it keeps less than half of its fall of record (its change
    above half of the record's); None while unread or where the draw of record does not fall."""
    if held_change is None or record_change is None or not np.isfinite(held_change) or not np.isfinite(record_change):
        return None
    if record_change >= 0:
        return None
    return bool(-float(held_change) < HOLD_KEEPS * -float(record_change))


def scalar_does_as_much(scalar_change: Optional[float], arm_change: Optional[float]) -> Optional[bool]:
    """'The scalar does as much' (pure): the scalar's fall at least the arm's fall less the bar; None while either is
    unread or for an arm that does not fall."""
    if scalar_change is None or arm_change is None or not np.isfinite(scalar_change) or not np.isfinite(arm_change):
        return None
    if arm_change >= 0:
        return None
    return bool(-float(scalar_change) >= -float(arm_change) - BAR_STAGE)


def adds_to_fitted(twin_vals: Mapping[str, Mapping[str, float]], a1_vals: Mapping[str, Mapping[str, float]]
                   ) -> Optional[dict]:
    """'Adds to the fitted model' (pure): the twin's stage error on T against half b (the mean over T) under
    FITTED_MODEL by more than the bar and twice the standard error of its per-wiring changes from A1's own runs."""
    ws = [w for w in a1_vals if w in twin_vals]
    if not ws or len(ws) < len(a1_vals):
        return None
    ch = [float(twin_vals[w]['stage']) - float(a1_vals[w]['stage']) for w in ws]
    v = float(np.mean([float(twin_vals[w]['stage']) for w in ws]))
    se = float(np.std(ch, ddof=1) / np.sqrt(len(ch))) if len(ch) > 1 else float('nan')
    return dict(value=v, a1_value=float(np.mean([float(a1_vals[w]['stage']) for w in ws])), changes=dict(zip(ws, ch)),
                se=se, fitted_model=FITTED_MODEL,
                adds=bool(FITTED_MODEL - v > BAR_STAGE and FITTED_MODEL - v > SE_TIMES * se))


def gate_1b(rows: Mapping[str, Mapping], candidates: Sequence[str] = STEP1_T, n_max: int = STEP1B_MAX
            ) -> Optional[dict]:
    """Step 1b's gate (pure) from the score's rows: None until every candidate is scored on T against half b and half
    a; then the arms that move strength at no cost (with no hold at a bound), ordered by their change on T against
    half a (lowest first; a tie to the candidates' order), the first `n_max`."""
    for a in candidates:
        r = rows.get(a) or {}
        if not r.get('scored') or r.get('d_stage_T_a') is None:
            return None
    ok = [a for a in candidates if rows[a].get('moves_strength') and not rows[a].get('costs')
          and not rows[a].get('no_class')]
    order = sorted(ok, key=lambda a: (float(rows[a]['d_stage_T_a']), list(candidates).index(a)))
    chosen = order[:n_max]
    return dict(open=bool(chosen), arms=chosen, qualified=order, n_qualified=len(order),
                why=(f"{len(order)} of {len(candidates)} arms on T move strength at no megamat cost; the {len(chosen)} "
                     "with the largest falls on T against half a are read on S" if order else
                     "no arm of step 1 on T moves strength at no megamat cost: step 1b does not run"))


def gate_2(rows: Mapping[str, Mapping], candidates: Sequence[str], n_max: int = STEP2_MAX) -> dict:
    """Step 2's gate (pure) from the rows of the arms read on the eight wirings (`candidates`, each with 'improves_8'
    and 'confirmed_T_a' and 'd_stage_S_a'): the arms that improve on the eight wirings and are confirmed on the other
    half, ordered by their change on S against half a (lowest first), the first `n_max`."""
    ok = [a for a in candidates if (rows.get(a) or {}).get('improves_8') and (rows.get(a) or {}).get('confirmed_T_a')
          and not (rows.get(a) or {}).get('no_class')]
    order = sorted(ok, key=lambda a: (float(rows[a]['d_stage_S_a']), list(candidates).index(a)))
    chosen = order[:n_max]
    return dict(open=bool(chosen), arms=chosen, qualified=order, n_qualified=len(order),
                why=(f"{len(order)} arm(s) improve on the eight wirings and are confirmed on the other half; the "
                     f"{len(chosen)} with the largest falls on S against half a go to step 2" if order else
                     "no arm improves on the eight wirings and is confirmed on the other half: no step 2"))


def step2_reads(arm: str, all_wirings: Sequence[str], t_wirings: Sequence[str]) -> List[Tuple[str, str, str]]:
    """Step 2's reads of one arm (pure): validation2, the mixtures and the APL16 input on the eight wirings, then its
    twin at the fitted model on megamat on T."""
    out = [(arm, p, w) for p in STEP2_PANELS for w in all_wirings]
    out += [(TWINS[arm], PANEL, w) for w in t_wirings]
    return out


def outcome_letter(identity_failed: bool, record_ok: Optional[bool], gates: Mapping,
                   step2: Mapping[str, Mapping]) -> dict:
    """The entry's outcome (pure), the first of (z), (a), (b), (c) that applies: `gates` gates.json; `step2` per arm of
    step 2 its class on the eight wirings with the panels ('cls'; None while unread). A letter that waits says so."""
    if identity_failed:
        return dict(letter='z', why="E189's part I failed")
    if record_ok is False:
        return dict(letter='z', why='the arms of record do not return within 0.001 through this score')
    g1 = (gates or {}).get('1b')
    if g1 is None:
        return dict(letter='waits on step 1', why="step 1b's gate is not written")
    g2 = (gates or {}).get('2')
    if g2 is None:
        return dict(letter='waits on step 1b', why="step 2's gate is not written")
    arms = list(g2.get('arms') or [])
    if not arms:
        return dict(letter='c', why=g2.get('why', 'no arm is confirmed'))
    cls = {a: (step2.get(a) or {}).get('cls') for a in arms}
    if any(v == 'holds' for v in cls.values()):
        a = next(a for a, v in cls.items() if v == 'holds')
        return dict(letter='a', why=f"{a} is confirmed and holds on the eight wirings", arms=cls)
    if any(v is None for v in cls.values()):
        return dict(letter='waits on step 2', why=f'step 2 is not read for {[a for a, v in cls.items() if v is None]}',
                    arms=cls)
    return dict(letter='b', why=f'confirmed arms, none holds: {cls}', arms=cls)


def cost_is_cs(c_change: Optional[float], draw_changes: Sequence[Optional[float]]) -> dict:
    """(j) on one reading (pure): E188's "the cost is C's glomeruli's" stands where C costs (its change above the bar)
    and the draws do not do it too (E188's `draws_do_it_too`), turns otherwise; waits while unread."""
    x = [v for v in draw_changes if v is not None and np.isfinite(v)]
    if c_change is None or not np.isfinite(c_change) or len(x) < len(DRAWS):
        return dict(verdict='waits', c_change=c_change, draws_mean=float(np.mean(x)) if x else None)
    too = _e188().draws_do_it_too(float(c_change), x, len(DRAWS), DRAWS_TOO)
    stands = bool(c_change > BAR_STAGE and too is False)
    return dict(verdict='stands' if stands else 'turns', c_change=float(c_change), draws_mean=float(np.mean(x)),
                c_costs=bool(c_change > BAR_STAGE), draws_do_it_too=too, draws_changes=x)


def record_check(values: Mapping[str, Mapping[str, float]], recorded: Mapping[str, Mapping[str, float]],
                 tol: float = 1e-3) -> dict:
    """The arms of record through this score against their records: E188's `record_check` (pure)."""
    return _e188().record_check(values, recorded, tol)


# ---------------------------------------------------------------------------
# the score's reading of the saved runs

_RUNS: Dict[Tuple[str, str, str], object] = {}


def load_variant_run(pt, claw_after: bool = False):
    """A read's run for E136's score functions (cached for the process): E189's own read where one is saved (None if
    read under another lock or with another spec); else for an arm of record (or P1 and P2 at dose 1 on T) its saved
    read through its own experiment's loader; the scalar of record E158's saved grid read."""
    from kcq import stage_readings as R
    key = (pt.arm, pt.panel, pt.wiring)
    if key in _RUNS:
        return _RUNS[key]
    run = None
    if pt.arm == SCALAR:
        try:
            run = R.load_step3_run(scalar_tag(pt.panel, pt.wiring), dirs=scalar_dirs())
        except (FileNotFoundError, ValueError):
            run = None
    else:
        a = ARMS[pt.arm]
        if a.step in ('1', '2'):
            try:
                run = R.load_step3_run(read_tag(pt.arm, pt.wiring, pt.panel), dirs=read_dirs())
            except (FileNotFoundError, ValueError):
                run = None
            if run is not None:
                lock = require_lock(check_git=False)
                info = run.info or {}
                if info.get('lock_sha256') != lock.get('sha256') or info.get('spec') != lock['arms'][pt.arm]:
                    run = None
        if run is None and a.source != 'E189':
            run = _record_run(pt, claw_after)
    if run is not None:
        _RUNS[key] = run
    return run


def _record_run(pt, claw_after: bool = False):
    """An arm of record's saved read through its experiment's loader (no E189 lock needed)."""
    from kcq import stage_readings as R
    a = ARMS[pt.arm]
    if a.source == 'E183':
        E183 = _e183()
        fresh(*E183.read_dirs())
        return E183.load_variant_run(pt, claw_after)
    if a.source == 'E187':
        return _e187().load_variant_run(pt, claw_after)
    if a.source == 'E188':
        E188 = _e188()
        fresh(*E188.read_dirs())
        return E188.load_variant_run(pt, claw_after)
    if a.source == 'E184':
        if pt.panel != PANEL:
            return None
        try:
            return R.load_step3_run(e184_tag(pt.arm, pt.wiring), dirs=_e184().read_dirs())
        except FileNotFoundError:
            return None
    return None


def hold_at_bound(run) -> bool:
    """Whether a read's hold ended at a bound (its run's info['hold'], as E184's `hold_ok` reads it)."""
    h = (getattr(run, 'info', None) or {}).get('hold') or {}
    return any(str(h.get(k)).lower() in ('true', '1', '1.0') for k in ('at_bound_thr', 'at_bound_apl'))


def reading_scores(F, names: Sequence[str], reading: str) -> Tuple[dict, dict, dict]:
    """Per name (registered with E136 by the caller) its megamat values at a reading: (vals per wiring, level (the mean
    over the reading's wirings), common (the wirings' mean views)); names whose runs are not all there are left out."""
    from experiments import E136_stage_population_fit as F0
    stages = F0.LOSS_STAGES
    wset, half = READINGS[reading]
    ws = list(_wirings(wset))
    vals, level, common = {}, {}, {}
    for name in names:
        sc = F.score_megamat(name, stages, half, ws)
        if sc is None:
            continue
        vals[name] = F.megamat_values(sc, stages, ws)
        common[name] = dict(stage=float(sc['stage_error']), **{s: float(sc[f'{s}_error']) for s in stages})
        level[name] = {k: float(np.mean([vals[name][w][k] for w in ws])) for k in ('stage', *stages)}
    return vals, level, common


def coresponse_on_t(F, names: Sequence[str]) -> Dict[str, Dict[str, dict]]:
    """Per name its co-response at megamat's somata on each T wiring (E161's `coresponse`, E183's CO_READING: of record
    and at matched response rates); names with a T run missing left out."""
    E161, E183 = _e161(), _e183()
    out = {}
    for name in names:
        co = {}
        for w in _wirings('T'):
            run = F.load_read(F.ReadPoint(name, PANEL, w, 'held'))
            if run is None:
                co = None
                break
            try:
                c = E161.coresponse(run, E183.CO_READING, w)
            except Exception as e:      # a run the hook cannot read (e.g. another runner's layout): logged, left out
                print(f'E189 co-response of {name} on {w} not read: {type(e).__name__}: {e}'[:300], flush=True)
                co = None
                break
            co[w] = dict(error=float(c['error']), matched_error=float(c['matched_error']), value=float(c['value']))
        if co:
            out[name] = co
    return out


def score_names(done: set) -> List[str]:
    """The names the score reads: the family, A1 where a twin is read, step 0's arms, step 1's arms, the twins read and
    the scalar of record."""
    from experiments import E136_stage_population_fit as F0
    twins = [t for t in TWINS.values() if any(x.startswith(f'{t}_') for x in done)]
    names = [F0.FAMILY] + ([FITTED_BASE] if twins else []) + list(STEP0_ARMS) + \
        [a for a in STEP1 if a not in STEP0_ARMS] + twins + [SCALAR]
    return list(dict.fromkeys(names))


def all_scores(F, names: Sequence[str], readings: Sequence[str] = tuple(READINGS), log=print) -> dict:
    """Every name at every reading (`reading_scores`) and the co-response on T (`coresponse_on_t`)."""
    out = dict(vals={}, level={}, common={})
    for rd in readings:
        v, lv, cm = reading_scores(F, names, rd)
        out['vals'][rd], out['level'][rd], out['common'][rd] = v, lv, cm
        log(f"E189 score at {rd}: {len(lv)} names read" + (
            f" (family {lv['family']['stage']:.4f})" if 'family' in lv else ''))
    out['co'] = coresponse_on_t(F, [n for n in names if n in out['level'].get('T_b', {})])
    return out


def base_name(arm: str) -> str:
    """The name an arm's change is read against: the family, or A1 for a twin at the fitted model."""
    from experiments import E136_stage_population_fit as F0
    return FITTED_BASE if ARMS[arm].base == FITTED_BASE else F0.FAMILY


def arm_rows(sc: Mapping, names: Sequence[str], bounds: Mapping[str, bool]) -> Dict[str, dict]:
    """Per arm (and the scalar): the screen's classes on T against half b against its base (E183's `strength_classes`,
    `co_classes`), the changes at every reading against the family on the same wirings and flies, 'confirmed on the
    other half' (T against half a) and 'on the other wirings' (S against half a); 'no_class' where a read's hold ended
    at a bound (`bounds`)."""
    E183 = _e183()
    T = list(_wirings('T'))
    rows: Dict[str, dict] = {}
    for a in names:
        if a == SCALAR:
            spec = dict(arm=a, role='scalar of record', source='E158', description=SCALAR_CELL)
            b = 'family'
        elif a in ARMS:
            s = ARMS[a]
            spec = dict(arm=a, base=s.base, hold=s.hold, profile=s.profile, site=s.site, dose=s.dose, sign=s.sign,
                        step=s.step, role=s.role, source=s.source, description=s.description)
            b = base_name(a)
        else:
            continue
        lv, vals = sc['level'], sc['vals']
        r = dict(spec, base_name=b, scored=bool(a in lv['T_b'] and b in lv['T_b']), no_class=bool(bounds.get(a)))
        for rd in READINGS:
            if a in lv[rd] and b in lv[rd]:
                r[f'stage_error_{rd}'] = lv[rd][a]['stage']
                r[f'stage_error_base_{rd}'] = lv[rd][b]['stage']
                fc = fall_class(vals[rd][a], vals[rd][b])
                r[f'd_stage_{rd}'], r[f'se_{rd}'] = fc['change'], fc['se']
                r[f'confirmed_{rd}'] = fc['confirmed']
                r[f'common_{rd}'] = sc['common'][rd][a]['stage']
        if r['scored']:
            r.update(stage_error=lv['T_b'][a]['stage'], stage_error_base=lv['T_b'][b]['stage'],
                     **{f'{st}_error': lv['T_b'][a][st] for st in lv['T_b'][a] if st != 'stage'},
                     **E183.strength_classes(vals['T_b'][a], vals['T_b'][b], lv['T_b'][a], lv['T_b'][b]))
            co = sc['co']
            if a in co and b in co:
                r.update(E183.co_classes(co[a], co[b]))
                r['co_change'] = float(np.mean([co[a][w]['error'] - co[b][w]['error'] for w in T]))
            if r['no_class']:
                for k in ('moves_strength', 'costs', 'moves_coresponse'):
                    r[k] = None
        rows[a] = r
    return rows


def eight_classes(F, names: Sequence[str], with_panels: bool = False) -> Dict[str, dict]:
    """E139's class of each name on the eight wirings against all the flies (E136's `classify` with E186's `bars`, as
    E161, E186 and E188 read them; the panels only `with_panels`), with the APL16 bands and the APL effect where the
    panels are read."""
    from experiments import E136_stage_population_fit as F0
    from experiments import E139_normalization_ladder as E139
    from experiments import E186_apl_plasticity_rule as E186
    stages = tuple(F0.LOSS_STAGES)
    ALL = list(_wirings('all'))
    ws_of = {F0.FAMILY: tuple(ALL), **{n: tuple(ALL) for n in names}}
    vals = E186.score_values(F, [F0.FAMILY, *names], ws_of, stages)
    bb = E186.bars(F, stages, vals)
    guard = dict(mega=vals['g_mega'], panels=vals['g_pv'], spreads=bb['g_spreads'])
    out = {}
    for n in names:
        if n not in vals['mega']:
            out[n] = dict(cls=None, improves=None, why='megamat on the eight wirings not all read')
            continue
        pv = vals['pv'] if with_panels else {F0.FAMILY: {}, n: {}}
        realism = {}
        rec = {}
        if with_panels:
            apl = pd.concat([F.apl16_rows(v).assign(name=v) for v in (F0.FAMILY, n)], ignore_index=True)
            realism = {v: F.realism_of(apl[apl.name == v]) for v in (F0.FAMILY, n)}
            flags = {str(r.wiring): str(r.realism_flag) for r in apl[apl.name == n].itertuples()
                     if isinstance(r.realism_flag, str) and r.realism_flag}
            rec['apl16'] = dict(flags=flags, rows=json.loads(apl[apl.name == n].to_json(orient='records')))
            for w, fl in flags.items():
                print(f'Realism flag: {n} on the APL16 input, {w}: {fl}', flush=True)
            eff = {}
            for w in ALL:
                run = F.load_read(F.ReadPoint(n, 'apl16', w, None))
                if run is not None:
                    eff[w] = E139.apl_effect_parts(E139.run_outputs(run))
            rec['apl_effect'] = eff
        g = guard if with_panels else dict(guard, panels={F0.FAMILY: {}, n: {}})
        c8 = F.classify(n, stages, vals['mega'], pv, bb['spreads'], realism, {}, None, g, wirings=ALL)
        rec.update(cls=c8['cls'], improves=bool(c8['improves']), megamat=c8['megamat'], all_eight=c8,
                   spreads=bb['spreads'])
        out[n] = rec
    return out


def write_gates(rows: Mapping[str, Mapping], lock: Mapping, F=None, log=print) -> dict:
    """gates.json: step 1b's gate (`gate_1b`) and step 2's (`gate_2`, with E139's class on megamat on the eight wirings
    from `eight_classes`), each written once decided and never rewritten."""
    cur = _read_json(gates_path())
    out = dict(cur)
    stamp = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits())
    S, T, ALL = _wirings('S'), _wirings('T'), _wirings('all')
    if '1b' not in out:
        g = gate_1b(rows)
        if g is not None:
            g['reads'] = [[a, PANEL, w] for a in g['arms'] for w in S]
            out['1b'] = dict(g, rule=STEPS['1b'], **stamp)
            log(f"E189 gate 1b: {g['why']}: {g['arms']}")
    if '1b' in out and '2' not in out and F is not None:
        done = set(reads_table()['tag'].astype(str))
        need = [read_tag(a, w, p) for a, p, w in [tuple(x) for x in out['1b'].get('reads') or []]]
        need += [read_tag(a, w, PANEL) for a in STEP1 if ARMS[a].wirings == 'S' for w in S]
        if all(t in done for t in need):
            cands = [a for a in STEP1 if ARMS[a].wirings == 'S'] + list(out['1b'].get('arms') or [])
            ec = eight_classes(F, cands)
            r2 = {a: dict(rows.get(a) or {}, improves_8=(ec.get(a) or {}).get('improves'),
                          confirmed_T_a=(rows.get(a) or {}).get('confirmed_T_a'),
                          d_stage_S_a=(rows.get(a) or {}).get('d_stage_S_a')) for a in cands}
            missing = [a for a in cands if r2[a]['improves_8'] is None or r2[a]['d_stage_S_a'] is None]
            if missing:
                raise RuntimeError(f"step 2's gate: {missing} are read on the eight wirings but did not score; run the "
                                   f"score again later (nothing written for the gate)")
            g = gate_2(r2, cands)
            g['reads'] = [list(x) for a in g['arms'] for x in step2_reads(a, ALL, T)]
            g['candidates'] = {a: dict(improves_8=r2[a]['improves_8'], cls_megamat=(ec.get(a) or {}).get('cls'),
                                       confirmed_T_a=r2[a]['confirmed_T_a'], d_stage_S_a=r2[a]['d_stage_S_a'],
                                       d_stage_all8=(rows.get(a) or {}).get('d_stage_all8')) for a in cands}
            out['2'] = dict(g, rule=STEPS['2'], **stamp)
            log(f"E189 gate 2: {g['why']}: {g['arms']}")
    if out != cur:
        _write_json(gates_path(), out)
    return out


def step2_classes(F, gates: Mapping, rows: Mapping[str, Mapping], sc: Mapping) -> Dict[str, dict]:
    """The classes of step 2's arms once read: E139's on the eight wirings with the held-out panels (`eight_classes`),
    the APL16 bands and the APL effect, the co-response at validation2's baseline somata (E161's coresponse_classes),
    and 'adds to the fitted model' (its A1 twin on T); per arm, None-filled while reads are missing."""
    from experiments import E136_stage_population_fit as F0
    E161 = _e161()
    ALL = list(_wirings('all'))
    done = set(reads_table()['tag'].astype(str))
    g = (gates or {}).get('2') or {}
    out = {}
    for arm in g.get('arms') or []:
        need = [read_tag(a, w, p) for a, p, w in step2_reads(arm, ALL, _wirings('T'))]
        missing = [t for t in need if t not in done]
        rec = dict(arm=arm, reads_missing=missing, complete=not missing, cls=None)
        if missing:
            out[arm] = rec
            continue
        ec = eight_classes(F, [arm], with_panels=True)[arm]
        lost = [k for k in F0.HOLDS_PANELS if not (ec.get('all_eight') or {}).get('panels', {}).get('/'.join(k), {})
                .get('complete')]
        if lost:
            raise RuntimeError(f"{arm}: step 2's panel reads are done but did not load ({lost}); the NFS client may still "
                               f"hold a cached 'not found': run the score again later")
        rec.update(ec)
        twin = TWINS[arm]
        tv = sc['vals']['T_b'].get(twin)
        av = sc['vals']['T_b'].get(FITTED_BASE)
        rec['adds_to_the_fitted_model'] = adds_to_fitted(tv, av) if tv and av else None
        ws_of = {F0.FAMILY: tuple(ALL), arm: tuple(ALL)}
        co, status = E161.coresponse_table(F, [F0.FAMILY, arm], ws_of)
        rec['coresponse_status'] = status
        if len(co):
            cc = E161.coresponse_classes(co, arm, F0.FAMILY, wirings=ALL)
            rec['coresponse'] = cc
            rec['carries_to_validation2'] = (cc.get(V2_CO_READING) or {}).get('moves_toward')
        out[arm] = rec
    return out


def set_classes(rows: Mapping[str, Mapping], scalar_row: Optional[Mapping]) -> dict:
    """The classes over sets of arms (pure on the rows): the draws fall as a set, unevenness itself, a direction (on T
    against half b), the hold's for P1 and P2, the evened weights moving strength, the directed profiles, and the scalar
    against each arm."""
    ch = lambda a: (rows.get(a) or {}).get('d_stage') if (rows.get(a) or {}).get('scored') else None
    d = [ch(a) for a in DRAW_ARMS]
    r = [ch(a) for a in REVERSE_ARMS]
    held = {a: keeps_less_than_half(ch(h), ch(a)) for a, h in HELD_ARMS.items()}
    hv = list(held.values())
    sch = (scalar_row or {}).get('d_stage') if (scalar_row or {}).get('scored') else None
    directed = {a: dict(moves_strength=(rows.get(a) or {}).get('moves_strength'),
                        confirmed_T_a=(rows.get(a) or {}).get('confirmed_T_a'))
                for a in DIRECTED_ARMS}
    for a, x in directed.items():
        x['moves_and_confirmed'] = (None if x['moves_strength'] is None or x['confirmed_T_a'] is None
                                    else bool(x['moves_strength'] and x['confirmed_T_a']))
    return dict(
        draws=dict(arms=list(DRAW_ARMS), changes=d, mean=float(np.mean([v for v in d if v is not None]))
                   if any(v is not None for v in d) else None, falls_as_a_set=falls_as_a_set(d)),
        reverses=dict(arms=list(REVERSE_ARMS), changes=r, mean=float(np.mean([v for v in r if v is not None]))
                      if any(v is not None for v in r) else None, falls_as_a_set=falls_as_a_set(r)),
        a_direction=a_direction(d, r),
        the_holds=dict(per_draw=held, both=(None if any(v is None for v in hv) else bool(all(hv)))),
        ev_moves_strength=(rows.get(EV_ARM) or {}).get('moves_strength'),
        directed=directed,
        scalar=dict(d_stage=sch, does_as_much={a: scalar_does_as_much(sch, ch(a)) for a in STEP1 if ch(a) is not None}))


def part_score(log=print) -> dict:
    """The score (no simulation): every name at every reading (`all_scores`), the classes (`arm_rows`), the arms of
    record against their records (`record_check`), the gates (gates.json, `write_gates`), step 2's classes once read
    (`step2_classes`), the set classes (`set_classes`), (j) reading by reading (`cost_is_cs`), the outcome
    (`outcome_letter`) with (d) to (j) beside. Refuses (nothing written) while a done read does not load. Writes
    score_arms.csv, score_sets.json's tables (score_sets.csv), score_record.csv and score.json."""
    from experiments import E136_stage_population_fit as F0
    lock = require_lock(check_git=False)
    done = set(reads_table()['tag'].astype(str))
    names = score_names(done)
    _RUNS.clear()
    with _family_module() as F, F.paths(out=out_dir()):
        for n in names:
            if n not in (F0.FAMILY, FITTED_BASE):
                F.register_variant(n, load_variant_run)
        try:
            sc = all_scores(F, names, log=log)
            miss = unloaded(done, sc)
            if miss:
                raise RuntimeError(f"{len(miss)} reads done in the reads table did not load: {miss[:8]}; the NFS client "
                                   f"may still hold a cached 'not found' for them, or a run file is missing: run the "
                                   f"score again later, nothing written")
            bounds = {n: any(hold_at_bound(r) for (a, p, w), r in _RUNS.items() if a == n and p == PANEL) for n in names}
            rows = arm_rows(sc, names, bounds)
            recorded = (lock.get('record') or {}).get('values') or {}
            here = {a: {k: rows[a].get(k) for k in RECORD_VALUE_KEYS if k in recorded[a]}
                    for a in recorded if rows.get(a, {}).get('scored')}
            rc = record_check(here, recorded, float((lock.get('record') or {}).get('tolerance', 1e-3)))
            gates = write_gates(rows, lock, F, log)
            s2 = step2_classes(F, gates, rows, sc)
        finally:
            for n in names:
                F.VARIANT_LOADERS.pop(n, None)
    idf = identity_state(lock)
    letter = outcome_letter(idf == 'failed', rc['ok'], gates, s2)
    sets = set_classes(rows, rows.get(SCALAR))
    j = {}
    for rd in ('T_b', 'T_a', 'T_all', 'S_a', 'all8'):
        cr = rows.get(C_BOUTON) or {}
        j[rd] = cost_is_cs(cr.get(f'd_stage_{rd}'), [(rows.get(a) or {}).get(f'd_stage_{rd}') for a in DRAW_ARMS])
        j[rd]['p_change'] = (rows.get(P_BOUTON) or {}).get(f'd_stage_{rd}')
    confirmed = list(((gates.get('2') or {}).get('arms')) or [])
    beside = dict(
        d=sets['draws'], e=dict(draws=sets['draws']['falls_as_a_set'], reverses=sets['reverses']['falls_as_a_set'],
                                unevenness_itself=(None if sets['draws']['falls_as_a_set'] is None
                                                   or sets['reverses']['falls_as_a_set'] is None else
                                                   bool(sets['draws']['falls_as_a_set']
                                                        and sets['reverses']['falls_as_a_set'])),
                                a_direction=sets['a_direction']),
        f=sets['the_holds'], g=dict(arm=EV_ARM, moves_strength=sets['ev_moves_strength'],
                                    d_stage=(rows.get(EV_ARM) or {}).get('d_stage')),
        h=dict(sets['directed'], any=(True if any(x['moves_and_confirmed'] for x in sets['directed'].values()) else
                                      None if any(x['moves_and_confirmed'] is None for x in sets['directed'].values())
                                      else False)),
        i={a: ((s2.get(a) or {}).get('adds_to_the_fitted_model') or {}).get('adds') for a in confirmed},
        j=j)
    letters = dict(d=sets['draws']['falls_as_a_set'], e=beside['e']['unevenness_itself'], f=sets['the_holds']['both'],
                   g=sets['ev_moves_strength'], h=beside['h']['any'],
                   i=(True if any(v for v in beside['i'].values()) else None if not beside['i'] or
                      any(v is None for v in beside['i'].values()) else False))
    _write_csv(pd.DataFrame(list(rows.values())), 'score_arms.csv')
    _write_csv(pd.DataFrame([dict(reading=k, **v) for k, v in j.items()]), 'score_record.csv')
    _write_csv(pd.DataFrame([dict(letter=k, applies=v, why=OUTCOMES[k]) for k, v in letters.items()]),
               'score_sets.csv')
    res = dict(lock_sha256=lock['sha256'], time=_now(), host=_host(), classes=CLASSES, outcomes=OUTCOMES,
               identity=idf, record_check=rc, outcome=letter, letters=letters, beside=beside, sets=sets, gates=gates,
               step2=s2, level=sc['level'], common=sc['common'], values=sc['vals'], coresponse=sc['co'], arms=rows,
               **_commits())
    _write_json(out_dir() / 'score.json', res)
    show = [c for c in ('arm', 'scored', 'stage_error', 'd_stage', 'se', 'd_stage_T_a', 'd_stage_S_a', 'd_stage_all8',
                        'co_error', 'moves_strength', 'costs', 'moves_coresponse', 'confirmed_T_a', 'no_class')]
    df = pd.DataFrame([{k: r.get(k) for k in show} for r in rows.values() if r.get('scored')])
    log(df.to_string(index=False) if len(df) else 'E189: nothing scored')
    log(f"E189 record check: ok {rc['ok']} (largest difference {rc['max_abs_diff']:.2e}; missing {rc['missing']})")
    log(f"E189 outcome: {letter['letter']} ({letter.get('why', '')}); beside {letters}")
    return res


def unloaded(done: set, sc: Mapping) -> List[str]:
    """E189's megamat reads done (in `done`) that the score could not load (pure on the score's values): per arm whose
    reads on a wiring set are all done, the tags of the wirings its values lack."""
    out = []
    for a in list(STEP1) + list(TWINS.values()):
        for wset, rd in (('T', 'T_b'), ('S', 'S_a')):
            tags = [f'{a}_{PANEL}_{w}' for w in _wirings(wset)]
            if all(t in done for t in tags) and a not in (sc['vals'].get(rd) or {}):
                out += tags
    return out


# ---------------------------------------------------------------------------
# step 0 (no simulation)

def map_predictions(lock: Mapping, profiles: Mapping[str, pd.Series], log=print) -> pd.DataFrame:
    """E184's sensitivity map at APL->bouton (its `build_map`, no simulation) applied to each step-1 profile at its
    arm's dose and sign (and C's and P's arms at APL->bouton beside): per S wiring the multiplier by the screen's
    `part_scores` on the wiring's APL->bouton weights, the applied scores over the map's 36 glomeruli (their mean over
    S), the predicted change of the stage error of S's mean views against half a and of each stage (E184's
    `predicted_errors` at the scores less at 0: the column of record, 'predicted_change_S_a', as the lock's open point
    names it), and the factor's spread through the screen's `site_factor`. Beside: the map's first-order prediction
    (the loss's gradient at 0 times the scores, with no curvature: '..._first_order'), and both at each glomerulus's log
    factor through the screen's `site_factor` (the factor divided by its mean over the boutons, the undriven
    glomeruli's shift left out: '..._site_factor')."""
    E183, E184 = _e183(), _e184()
    M, _ = E184.build_map(SITE, BASE)
    z = E184.predicted_errors(M, np.zeros(M.k))
    grad = (M.A.T @ M.r0) / float(np.linalg.norm(M.r0))

    def first_order(v):
        return float(grad @ v)
    arms = list(STEP1) + [C_BOUTON, 'F-C-aplbouton-d2', P_BOUTON]
    rows = []
    for a in arms:
        s = ARMS[a]
        prof = profiles[s.profile]
        part = E183.Part(s.profile, SITE, s.dose, s.sign)
        mult, applied = [], []
        for w in _wirings('S'):
            bw, W = E183.base_weights(BASE, w)
            sc, r = E183.part_scores(part, prof, W, bw['wAPLPN_unscaled'])
            mult.append(float(r['applied_multiplier']))
            applied.append(np.array([sc.get(g, 0.0) for g in M.glomeruli], dtype=float))
            if w == _wirings('S')[0]:
                fs = E183.site_factor(SITE, sc, W, bw['wAPLPN_unscaled'])
                f = fs.to_numpy(dtype=float)
                lf = np.log(fs.groupby(level='glomerulus').mean())
                lf.index = lf.index.astype(str)
                sf = lf.reindex(M.glomeruli).fillna(0.0).to_numpy(dtype=float)
        sv = np.mean(applied, axis=0)
        pe = E184.predicted_errors(M, sv)
        pf = E184.predicted_errors(M, sf)
        rows.append(dict(arm=a, profile=s.profile, dose=s.dose, sign=s.sign, hold=s.hold, step=s.step,
                         multiplier_S=json.dumps(mult), multiplier=float(np.mean(mult)),
                         score_min=float(sv.min()), score_max=float(sv.max()),
                         factor_q10=float(np.quantile(f, 0.1, method=E183.QUANTILE_METHOD)),
                         factor_q90=float(np.quantile(f, 0.9, method=E183.QUANTILE_METHOD)),
                         factor_min=float(f.min()), factor_max=float(f.max()),
                         predicted_stage_error_S_a=pe['stage_error'], base_stage_error_S_a=z['stage_error'],
                         predicted_change_S_a=pe['stage_error'] - z['stage_error'],
                         **{f'predicted_change_{st}': pe[f'{st}_error'] - z[f'{st}_error'] for st in M.stages},
                         predicted_change_S_a_first_order=first_order(sv),
                         predicted_change_S_a_site_factor=pf['stage_error'] - z['stage_error'],
                         predicted_change_S_a_site_factor_first_order=first_order(sf),
                         map_hold='family' if s.hold == 'family' else 'family (the map was read under the family hold)'))
    df = pd.DataFrame(rows)
    log(df[['arm', 'multiplier', 'factor_q10', 'factor_q90', 'predicted_change_S_a', 'predicted_change_S_a_first_order',
            'predicted_change_S_a_site_factor', 'predicted_change_S_a_site_factor_first_order']].to_string(index=False))
    return df


def profile_table(profiles: Mapping[str, pd.Series], pin: Mapping) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Each profile against megamat's drive (its mean ORN response over megamat's 17 odors, E134's panel_input), the
    drive without megamat's odors (E184's drive) and the counted synapses per bouton (APL->bouton and bouton->APL, the
    family's unscaled weights on the hemibrain wiring) over the 36 driven glomeruli: Pearson r and Spearman rho; and the
    per-glomerulus table."""
    from experiments import E134_population_baseline as B
    E183 = _e183()
    g = [str(x) for x in pin['driven']]
    mm = B.panel_input(PANEL)
    mm.index = mm.index.astype(str)
    mdrive = mm.mean(axis=1).reindex(g)
    bw, _ = E183.base_weights(BASE, 'real')
    pn_apl = counted_means(bw['wPNAPL_unscaled'], g)
    nb = bw['wAPLPN_unscaled'].groupby(level='glomerulus').size()
    nb.index = nb.index.astype(str)
    glom = pd.DataFrame(dict(glomerulus=g, drive_megamat=mdrive.to_numpy(dtype=float),
                             drive_without_megamat=pin['drive'].reindex(g).to_numpy(dtype=float),
                             apl_bouton_per_bouton=pin['means'].reindex(g).to_numpy(dtype=float),
                             bouton_apl_per_bouton=pn_apl.reindex(g).to_numpy(dtype=float),
                             n_boutons=nb.reindex(g).fillna(0).to_numpy(dtype=int)))
    for n, p in profiles.items():
        glom[f'score_{n}'] = p.reindex(g).fillna(0.0).to_numpy(dtype=float)
    rows = []
    for n in profiles:
        x = glom[f'score_{n}']
        for col in ('drive_megamat', 'drive_without_megamat', 'apl_bouton_per_bouton', 'bouton_apl_per_bouton'):
            y = glom[col]
            ok = x.notna() & y.notna()
            rows.append(dict(profile=n, against=col, n=int(ok.sum()),
                             pearson=float(np.corrcoef(x[ok], y[ok])[0, 1]) if x[ok].std() > 0 else float('nan'),
                             spearman=float(H.spearman(x[ok], y[ok])) if x[ok].std() > 0 else float('nan')))
    return pd.DataFrame(rows), glom


def hold_factor_table() -> pd.DataFrame:
    """The hold's factors of each arm on record (step 0's arms: their experiments' reads tables, on T) and of E189's
    reads where made: thr_factor, apl_factor per wiring, with their range."""
    srcs = {'E183': _e183(), 'E187': _e187(), 'E188': _e188(), 'E184': _e184()}
    tabs = {}
    for k, m in srcs.items():
        try:
            fresh(m.out_dir())
            tabs[k] = m.reads_table()
        except Exception as e:      # recorded; a table that cannot be read leaves its arms out
            tabs[k] = pd.DataFrame(columns=['tag'])
            print(f'E189 step 0: the reads of {k} could not be read ({type(e).__name__}: {e})', flush=True)
    rows = []
    for a in STEP0_ARMS:
        s = ARMS[a]
        t = tabs.get(s.source)
        if t is None or not len(t):
            continue
        t = t.set_index(t['tag'].astype(str))
        for w in _wirings('T'):
            tag = e184_tag(a, w) if s.source == 'E184' else f'{a}_{PANEL}_{w}'
            if tag in t.index:
                r = t.loc[tag]
                rows.append(dict(arm=a, source=s.source, wiring=w, thr_factor=float(r.get('thr_factor', np.nan)),
                                 apl_factor=float(r.get('apl_factor', np.nan)),
                                 at_bound=bool(str(r.get('at_bound_thr')).lower() == 'true'
                                               or str(r.get('at_bound_apl')).lower() == 'true')))
    df = pd.DataFrame(rows)
    if len(df):
        agg = df.groupby('arm').agg(apl_factor_min=('apl_factor', 'min'), apl_factor_max=('apl_factor', 'max'),
                                    thr_factor_min=('thr_factor', 'min'), thr_factor_max=('thr_factor', 'max'))
        df = df.merge(agg.reset_index(), on='arm')
    return df


def part_step0(log=print) -> dict:
    """Step 0 (no simulation; after the lock): every arm on record at a random profile under one APL and C's and P's
    arms at APL->bouton at every reading beside half b (step0_record_arms.csv) and the arms of record against their
    recorded values (step0_record.csv); E184's map on each profile of step 1 (step0_map.csv); each profile against the
    drives and the counted synapses (step0_profiles.csv, step0_glomeruli.csv) with the hold's factors of each arm on
    record (step0_hold_factors.csv); the scalar of record through this score (step0_scalar.csv); step0.json."""
    from experiments import E136_stage_population_fit as F0
    t0 = time.time()
    lock = require_lock(check_git=False)
    _same_arms(lock)
    pin = profile_inputs()
    names = sorted({a.profile for a in ARMS.values() if a.step == '1'} | {'C', 'P'})
    profs = load_profiles(names, lock)
    mp = map_predictions(lock, profs, log)
    _write_csv(mp, 'step0_map.csv')
    pt, glom = profile_table(profs, pin)
    _write_csv(pt, 'step0_profiles.csv')
    _write_csv(glom, 'step0_glomeruli.csv')
    log(pt.pivot(index='profile', columns='against', values='pearson').round(3).to_string())
    hf = hold_factor_table()
    _write_csv(hf, 'step0_hold_factors.csv')
    names_sc = [F0.FAMILY, *STEP0_ARMS, SCALAR]
    _RUNS.clear()
    with _family_module() as F, F.paths(out=out_dir()):
        for n in names_sc[1:]:
            F.register_variant(n, load_variant_run)
        try:
            sc = all_scores(F, names_sc, readings=('T_b', 'T_a', 'T_all', 'S_a', 'all8'), log=log)
        finally:
            for n in names_sc[1:]:
                F.VARIANT_LOADERS.pop(n, None)
    rows = arm_rows(sc, names_sc[1:], {})
    keep = ['arm', 'role', 'source', 'site', 'dose', 'sign', 'description']
    for rd in ('T_b', 'T_a', 'T_all', 'S_a', 'all8'):
        keep += [f'stage_error_{rd}', f'd_stage_{rd}', f'se_{rd}', f'confirmed_{rd}']
    keep += ['moves_strength', 'costs', 'co_error', 'co_error_base', 'moves_coresponse', 'pn_bouton_error',
             'kc_claw_error', 'kc_soma_error']
    tab = pd.DataFrame([{k: r.get(k) for k in keep} for r in rows.values()])
    if len(hf):
        tab = tab.merge(hf.groupby('arm')[['apl_factor_min', 'apl_factor_max']].first().reset_index(), on='arm',
                        how='left')
    _write_csv(tab[tab.arm != SCALAR], 'step0_record_arms.csv')
    show = [c for c in ('arm', 'stage_error_T_b', 'd_stage_T_b', 'd_stage_T_a', 'd_stage_T_all', 'apl_factor_min',
                        'apl_factor_max') if c in tab.columns]
    log(tab[show].round(4).to_string(index=False))
    recorded = (lock.get('record') or {}).get('values') or {}
    here = {a: {k: rows[a].get(k) for k in RECORD_VALUE_KEYS if k in recorded[a]}
            for a in recorded if rows.get(a, {}).get('scored')}
    rc = record_check(here, recorded, float((lock.get('record') or {}).get('tolerance', 1e-3)))
    _write_csv(pd.DataFrame(rc['rows']), 'step0_record.csv')
    log(f"E189 step 0, the arms of record through the score: ok {rc['ok']}, largest difference "
        f"{rc['max_abs_diff']:.2e}, missing {rc['missing']}")
    srow = rows.get(SCALAR) or {}
    scal = pd.DataFrame([dict(reading=rd, words=READING_WORDS[rd], stage_error=srow.get(f'stage_error_{rd}'),
                              family=srow.get(f'stage_error_base_{rd}'), change=srow.get(f'd_stage_{rd}'),
                              se=srow.get(f'se_{rd}'), confirmed=srow.get(f'confirmed_{rd}'))
                         for rd in ('T_b', 'T_a', 'T_all', 'S_a', 'all8')])
    _write_csv(scal, 'step0_scalar.csv')
    log(scal.round(4).to_string(index=False))
    out = dict(experiment=EXPERIMENT, part='step 0 (no simulation)', host=_host(), time=_now(),
               lock_sha256=lock['sha256'], record_check=rc, scalar=json.loads(scal.to_json(orient='records')),
               scalar_moves_strength=srow.get('moves_strength'), scalar_costs=srow.get('costs'),
               map=json.loads(mp.to_json(orient='records')), profiles=json.loads(pt.to_json(orient='records')),
               level={rd: sc['level'][rd] for rd in sc['level']}, **_commits())
    out['seconds'] = round(time.time() - t0, 1)
    _write_json(out_dir() / 'step0.json', out)
    return out


# ---------------------------------------------------------------------------
# the model-output archive's table

VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'wKCKC_scale',
    'off_fixed_thr', 'off_wAPLKC_scale', 'off_wKCAPL_scale', 'off_wAPLPN_scale', 'off_wPNAPL_scale', 'off_wKCKC_scale',
    'rate_on', 'rate_off', 'max_count_on', 'max_count_off', 'target_on', 'target_off', 'thr_factor', 'apl_factor',
    'at_bound_thr', 'at_bound_apl', 'hold_n_sims', 'multipliers', 'factor_min', 'factor_max', 'input_sha256')


def read_step(arm: str, panel: str, wiring: str) -> str:
    """The step a read was made in: '2' for a panel other than megamat or a twin at the fitted model; '1b' for a
    step-1 arm on T read on S; else '1'."""
    a = ARMS[arm]
    if panel != PANEL or a.step == '2':
        return '2'
    if a.wirings == 'T' and wiring in _wirings('S'):
        return '1b'
    return '1'


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json) with its arm (base, hold, profile, site, dose, sign; a draw's seed and its file's sha256), the
    step it was read in, its panel and wiring, the hold, the family's saved run it started from, and
    VARIANT_READ_COLUMNS from the tag's row of the reads. A run with no row in the reads is refused (no simulation)."""
    arch = Path(arch) if arch is not None else archive_dir()
    fresh(arch / 'read')
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    lock = _read_json(LOCK_COPY)
    seeds = {n: (((lock.get('profiles') or {}).get('draws') or {}).get(n) or {}).get('seed') for n in DRAWS}
    seeds.update(K_SEEDS)
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        row = reads.loc[tag]
        arm, panel, wiring = parse_tag(tag)
        spec = ARMS[arm]
        prof_sha = json.loads(row['profiles_sha256']) if isinstance(row.get('profiles_sha256'), str) else {}
        r = dict(tag=tag, variant=tag, arm=arm, base=spec.base, hold=spec.hold, step=read_step(arm, panel, wiring),
                 role=spec.role, profile=spec.profile, site=spec.site, dose=spec.dose, sign=spec.sign,
                 seed=seeds.get(spec.profile), profile_sha256=prof_sha.get(spec.profile), panel=panel, wiring=wiring,
                 hold_form=d.get('hold_form') or (d.get('info') or {}).get('hold_form'),
                 start_run=d.get('start_run') or (d.get('info') or {}).get('start_run'), subdir='read',
                 model=d.get('model'), reading=d.get('reading', 'read'))
        r['kind_words'] = (f"{arm} ({spec.description}): {HOLD_WORDS[spec.hold]}; on the {panel} input, wiring {wiring}, "
                           f"from the {'fitted model' if spec.base == FITTED_BASE else 'family'}'s saved run "
                           f"{r['start_run']}")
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
    df['seed'] = df['seed'].astype('Int64')
    p = Path(out) if out is not None else out_dir() / 'variants.csv'
    df.to_csv(p, index=False)
    return df


WRITEUP_VIEWS = 'writeup_views_all8.csv'
VIEW_COLUMNS: Tuple[str, ...] = ('error', 'view_strength', 'view_sharing', 'view_breadth')


def views_rows(views: Mapping[str, Mapping[str, Mapping[str, Mapping[str, float]]]], family: str,
               wirings: Sequence[str], columns: Sequence[str] = VIEW_COLUMNS) -> pd.DataFrame:
    """The write-up's table of every view (pure): `views[name][stage][wiring][column]` (each wiring's population error
    over every view, 'error', and each view's error, 'view_<view>', in one-fly units); per name other than `family`,
    stage and column: the family's and the name's mean over `wirings`, the mean of the per-wiring changes (name minus
    the family on the same wiring), its SD over the wirings divided by sqrt(n), the wirings on which the name is lower,
    and the family's own SD over `wirings`. Stages or columns a name lacks are left out."""
    rows = []
    fam = views[family]
    for name, per in views.items():
        if name == family:
            continue
        for stage, byw in per.items():
            if stage not in fam:
                continue
            for col in columns:
                ws = [w for w in wirings if col in (byw.get(w) or {}) and col in (fam[stage].get(w) or {})]
                if len(ws) < len(wirings):
                    continue
                a = np.array([float(byw[w][col]) for w in ws])
                f = np.array([float(fam[stage][w][col]) for w in ws])
                d = a - f
                rows.append(dict(name=name, stage=stage, column=col, family=float(f.mean()), value=float(a.mean()),
                                 change=float(d.mean()), se=float(d.std(ddof=1) / np.sqrt(len(d))) if len(d) > 1
                                 else float('nan'), wirings_lower=int((d < 0).sum()), n_wirings=len(ws),
                                 family_sd=float(f.std(ddof=1)) if len(f) > 1 else float('nan')))
    return pd.DataFrame(rows)


def writeup_views(F, names: Sequence[str]) -> pd.DataFrame:
    """Every view of each megamat stage for the family and `names` on the eight wirings against all the flies (no
    simulation): E136's StageLoss reading under every view (views=None, the reading E139's guard takes), each wiring's
    row of `wirings_as_flies`, laid out by `views_rows`. `F` is E136's module with `names` registered."""
    from experiments import E136_stage_population_fit as F0
    from kcq import population_fit as P
    from kcq import stage_readings as R
    stages = tuple(F0.LOSS_STAGES)
    ALL = list(_wirings('all'))
    flies = F.Flies(None, stages, views=None)
    sl = F.StageLoss(stages, flies, R.require_lock(), split=False)
    views: Dict[str, dict] = {}
    for n in [F0.FAMILY, *names]:
        runs = F.megamat_runs(n, ALL, None)
        if runs is None:
            raise RuntimeError(f'{n}: a megamat run on the eight wirings did not load')
        reads = sl.read(runs)
        per = {}
        for st in stages:
            pops = [reads[w].populations[(st, F.PANEL, 'on')] for w in ALL]
            tab = P.wirings_as_flies(pops, flies.reference(st, list(pops[0].values.columns)))
            per[st] = {w: {c: float(tab.loc[p.name, c]) for c in tab.columns if c in VIEW_COLUMNS}
                       for w, p in zip(ALL, pops)}
        views[n] = per
    return views_rows(views, F0.FAMILY, ALL)


def part_writeup(log=print) -> pd.DataFrame:
    """The write-up's table (no simulation): `writeup_views` for step 2's gate's candidates (the arms read on the eight
    wirings), written to results/E189_bouton_draws_fall/writeup_views_all8.csv."""
    g = _read_json(gates_path()).get('2') or {}
    names = sorted(g.get('candidates') or {})
    if not names:
        raise RuntimeError("step 2's gate is not written: nothing read on the eight wirings")
    with _family_module() as F, F.paths(out=out_dir()):
        for n in names:
            F.register_variant(n, load_variant_run)
        try:
            df = writeup_views(F, names)
        finally:
            for n in names:
                F.VARIANT_LOADERS.pop(n, None)
    _write_csv(df, WRITEUP_VIEWS)
    log(f'E189 {WRITEUP_VIEWS}: {len(df)} rows for {len(names)} arms')
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('step0', 'lock', 'identity', 'read', 'score', 'list', 'variants', 'writeup'))
    ap.add_argument('--step', default='1', choices=('1', '1b', '2'), help='--part read: the step')
    ap.add_argument('--arms', nargs='*', default=None, help="--part read: a subset of the step's arms")
    ap.add_argument('--which', nargs='*', default=['A', 'B'], choices=('A', 'B'), help='--part identity: which')
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'step0':
        part_step0()
    elif a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)', flush=True)
    elif a.part == 'identity':
        rec = part_identity(a.which)
        bad = [k for k in a.which if not (rec.get(k) or {}).get('exact')]
        if bad:
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact for {bad}: "
                             f"{[(rec.get(k) or {}).get('differ') for k in bad]}")
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.step, a.arms or None, a.reverse, a.reclaim, a.max_rss_gb or None)
    elif a.part == 'list':
        part_list()
    elif a.part == 'variants':
        print(f'E189 variants.csv: {len(write_variants())} runs', flush=True)
    elif a.part == 'writeup':
        part_writeup()
    else:
        part_score()


if __name__ == '__main__':
    main()

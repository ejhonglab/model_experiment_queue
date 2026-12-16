#!/usr/bin/env python3
"""E188, the permuted control of the per-glomerulus gains drawn again (experiment_priorities.md E188, planned by a Fable
subagent, claude-fable-5-2, spawned from atlas 2026-12-15 12:43; moved in by atlas 2026-12-15 13:09 under the idle-host
rule, placed first). Megamat's co-responder profile C (the screen's, E183) on APL's weights onto the KCs and, reversed,
on the KCs' weights onto APL, read against five independent permutations of it (P1 to P5) at the screen's two doses.
Reads at fixed values named beforehand; no fit, no search, no input factor, no olfsysm change. Only Pratyush's
hemibrain (his male CNS tables in step 0's synapse table alone).

The draws (`draw_rule`): C's values (the screen's locked profiles/C.csv) permuted among the 36 driven glomeruli by the
screen's own function (E183 step 0's `permuted_profile`), seeds 2026121501, 2026121502 and so on, in order; a draw is
kept if its Pearson correlation with C over the 36 glomeruli lies within +-0.25; the first five kept are P1 to P5, and
every seed tried is recorded (draws.json). The draw files are results/E188_permuted_control_redrawn/profiles/<P1..P5>.csv,
in the screen's format. P of record (seed 183) is not read again.

The base, the hold, the sites and the doses are the screen's: the unrefitted family on T (P3, P4, M2, M3), each read
starting from the family's saved megamat run and holding its two response counts (E161's hold, E139's form); an arm's
four unscaled APL weights are E183's `arm_weights` of its one part on E183's `base_weights`, so an arm's weights are the
screen's for the same profile, site, dose and sign. Reads run through the screen's path (E183's `hold_and_run`), E187's
two local APLs (E187's `hold_and_run` in L0 and G, step 1b) and E184's panel path (`hold_and_run_panel`, step 2; the
fitted model E171's A1 as a base).

Steps (the entry's Design):
- step 0, no simulation (`part_step0`): the draws by the rule; for P and each draw its correlation with C, fixed
  points, where C's four positive gains land, and the correlation of its per-KC log factors with C's on each wiring;
  the count over uniform draws; C against the counted synapses between APL and the claws by glomerulus (the hemibrain,
  the male CNS's two calyces beside); the arms of record through the score (within 0.001 of their records);
- part I (`part_identity`): C reversed at KC->APL at dose 1 on P3 read again through the screen's path, against the
  screen's saved read: 0 differing counts and responses with APL on and off (identity_P3.json, keyed by the lock);
- step 1, megamat on T, 92 reads (STEP1, in the entry's order);
- step 1b, gated (24 reads): P1 to P3 reversed at KC->APL dose 1 in L0 and G on T, listed by the score in gates.json
  when, at dose 1 under one APL, the draws do not do what C reversed does;
- step 2, gated (at most 68 reads): for C reversed at KC->APL and for C at APL->KC, as the score lists them in
  gates.json (`step2_reads`);
- the score (`part_score`): the screen's classes for every arm and draw, 'specific against the draws', 'the draws do it
  too', the near-tie, the gate's classes for step 2's arms (E139's on eight wirings as E161 and E186 read them), the
  bands and the APL effect for every APL16 read, the readings of record against the draws, and the outcome.

Parts (CLI `--part`): step0; lock; identity; read --lane <host>-<n> [--step 1|1b|2] [--arms ...] [--reverse]
[--max-rss-gb G]; score; list; variants (the archive's table, no simulation); writeup (the APL16 rows and the APL
effect of step 2's arms and the family on the eight wirings, from saved reads, no simulation).

Outputs: results/E188_permuted_control_redrawn/ (profiles/, draws.json, step0_*.csv, step0.json, lock.json,
identity_P3.json, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, gates.json, score_arms.csv,
score_record.csv, score.json, variants.csv, writeup_apl16.csv, writeup_apl_effect.csv); runs in outputs/E188_permuted_control_redrawn/read/ and the archive's
data/model_outputs/E188.../read/ (E134's step-3 layout, with <tag>_factors.parquet, <tag>_boutons.parquet and, in a
local context, <tag>_unit_potentials.parquet beside).

Usage (from the repository root):
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E188_permuted_control_redrawn \\
        --part step0                                                          # no simulation
    ./venv/bin/python -u -m experiments.E188_permuted_control_redrawn --part lock      # from a clean worktree; commit
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 coordination/mem_guarded.sh 8 \\
        ./venv/bin/python -u -m experiments.E188_permuted_control_redrawn --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E188_permuted_control_redrawn --part read --lane <host>-<n> [--reverse] [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E188_permuted_control_redrawn --part score
    ./venv/bin/python -u -m experiments.E188_permuted_control_redrawn --part writeup    # after the score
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
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E188_permuted_control_redrawn'
SCRIPT = 'experiments/E188_permuted_control_redrawn.py'
LOCK_COPY = H.HERE / 'experiments' / 'E188_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-15 12:43'
CANONICAL_NAME = 'the permuted control of the per-glomerulus gains drawn again'
ENTRY = ("experiment_priorities.md item E188 (planned by " + PLANNER + "; proposed and moved in by atlas 2026-12-15 "
         "13:09 under the idle-host rule, placed first)")
PRIORITIES = 'experiment_priorities.md'
PANEL = 'megamat'
BASE = 'F'
FITTED_BASE = 'A1'
ONE = 'one'
CONTEXTS: Tuple[str, ...] = ('L0', 'G')
IDENTITY_WIRING = 'P3'
IDENTITY_ARM = 'F-Cr-kcapl-d1'
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 16.0

# the draws
DRAWS: Tuple[str, ...] = ('P1', 'P2', 'P3', 'P4', 'P5')
FIRST_SEED = 2026121501
DRAW_BAND = 0.25
SEED_OF_RECORD = 183
MAX_SEEDS = 10_000
DRAWS_1B: Tuple[str, ...] = DRAWS[:3]
BOUTON_DRAWS: Tuple[str, ...] = DRAWS[:2]
# 'specific against the draws': beyond at least SPECIFIC_OF of the draws at the same site and dose (four of five); with
# fewer draws at a site (three in a local APL, two at APL->bouton), beyond every one (STATEMENTS)
SPECIFIC_OF = 4
UNIFORM_DRAWS = 100_000
UNIFORM_SEED = 188

# the bars (the screen's, E183's)
BAR_STAGE = 0.020
CO_SPREAD = 0.64
CO_SPREAD_MATCHED = 0.74
CO_ON = 3
SE_TIMES = 2.0
FITTED_MODEL = 0.934
DRAWS_TOO = 0.5

STEP2_PANELS: Tuple[str, ...] = ('validation2', 'mixtures', 'apl16')
V2_CO_READING = 'validation2/k'
SYNAPSE_CALYCES: Tuple[str, ...] = ('hemibrain-first', 'malecns-left', 'malecns-right')


@dataclass(frozen=True)
class Arm:
    """One arm of E188.

    Attributes:
        name: '<prefix>-<profile>[r]-<site>-<dose>', the prefix the base under one APL ('F', 'A1'; E187's own control
            under one APL keeps its 'one-' name) or the local context ('L0', 'G'); e.g. 'F-P1r-kcapl-d1',
            'L0-P2r-kcapl-d1', 'A1-Cr-kcapl-d1'.
        context: 'one' (the single APL), 'L0' or 'G' (E187's local APLs).
        base: 'F' (the unrefitted family) or 'A1' (E171's fitted model, step 2).
        profile: 'C', a draw ('P1' to 'P5'), or 'P' (seed 183: the controls of record only).
        site: an E183 SITES key.
        dose: an E183 DOSES key ('d1', 'd2').
        sign: +1, or -1 for the profile reversed.
        step: '1', '1b', '2' or 'record' (read before, not read again on megamat on T).
        role: 'test' (C, read here), 'draw', 'record' (an arm of record) or 'control of record' (P's reads).
        source: where its megamat reads on T are: 'E188', 'E183' or 'E187'.
        description: in plain words.
    """
    name: str
    context: str
    base: str
    profile: str
    site: str
    dose: str
    sign: int
    step: str
    role: str
    source: str = 'E188'
    description: str = ''


SITE_WORDS: Dict[str, str] = {'aplkc': 'APL->KC', 'kcapl': 'KC->APL', 'aplbouton': 'APL->bouton'}
DOSE_WORDS: Dict[str, str] = {'d1': 'dose 1', 'd2': 'dose 2'}


def arm_name(prefix: str, profile: str, site: str, dose: str, sign: int = 1) -> str:
    """'<prefix>-<profile>[r]-<site>-<dose>' (E183's naming: 'r' for the profile reversed)."""
    return f"{prefix}-{profile}{'r' if sign < 0 else ''}-{site}-{dose}"


def _arm(prefix: str, context: str, base: str, profile: str, site: str, dose: str, sign: int, step: str, role: str,
         source: str = 'E188') -> Arm:
    where = '' if context == ONE else f', in {context}'
    base_words = '' if base == BASE else ' at the fitted model (A1)'
    words = (f"{profile}{' reversed' if sign < 0 else ''} at {SITE_WORDS[site]}, {DOSE_WORDS[dose]}{where}"
             f"{base_words}")
    return Arm(arm_name(prefix, profile, site, dose, sign), context, base, profile, site, dose, sign, step, role,
               source, words)


def _arms() -> List[Arm]:
    out = []
    # step 1, megamat on T under one APL, in the entry's order
    out += [_arm(BASE, ONE, BASE, p, 'kcapl', 'd1', -1, '1', 'draw') for p in DRAWS]
    out.append(_arm(BASE, ONE, BASE, 'C', 'kcapl', 'd2', -1, '1', 'test'))
    out += [_arm(BASE, ONE, BASE, p, 'kcapl', 'd2', -1, '1', 'draw') for p in DRAWS]
    out += [_arm(BASE, ONE, BASE, p, 'aplkc', 'd2', 1, '1', 'draw') for p in DRAWS]
    out += [_arm(BASE, ONE, BASE, p, 'aplkc', 'd1', 1, '1', 'draw') for p in DRAWS]
    out += [_arm(BASE, ONE, BASE, p, 'aplbouton', 'd1', 1, '1', 'draw') for p in BOUTON_DRAWS]
    # step 1b (gated): P1 to P3 reversed at KC->APL dose 1 in the two local APLs on T
    for ctx in CONTEXTS:
        out += [_arm(ctx, ctx, BASE, p, 'kcapl', 'd1', -1, '1b', 'draw') for p in DRAWS_1B]
    # step 2 (gated): C reversed at KC->APL at the fitted model, at the dose the gate names
    out += [_arm(FITTED_BASE, ONE, FITTED_BASE, 'C', 'kcapl', d, -1, '2', 'test') for d in ('d1', 'd2')]
    # the arms of record (not read again on megamat on T)
    out += [_arm(BASE, ONE, BASE, 'C', 'aplkc', 'd1', 1, 'record', 'record', 'E183'),
            _arm(BASE, ONE, BASE, 'C', 'aplkc', 'd2', 1, 'record', 'record', 'E183'),
            _arm(BASE, ONE, BASE, 'C', 'kcapl', 'd1', -1, 'record', 'record', 'E183'),
            _arm(BASE, ONE, BASE, 'C', 'aplbouton', 'd1', 1, 'record', 'record', 'E183')]
    out += [_arm(ctx, ctx, BASE, 'C', 'kcapl', 'd1', -1, 'record', 'record', 'E187') for ctx in CONTEXTS]
    # P of record's reads, the controls of record
    out += [_arm(BASE, ONE, BASE, 'P', 'aplkc', 'd1', 1, 'record', 'control of record', 'E183'),
            _arm(BASE, ONE, BASE, 'P', 'aplkc', 'd2', 1, 'record', 'control of record', 'E183'),
            _arm(BASE, ONE, BASE, 'P', 'aplbouton', 'd1', 1, 'record', 'control of record', 'E183'),
            _arm(ONE, ONE, BASE, 'P', 'kcapl', 'd1', -1, 'record', 'control of record', 'E187')]
    out += [_arm(ctx, ctx, BASE, 'P', 'kcapl', 'd1', -1, 'record', 'control of record', 'E187') for ctx in CONTEXTS]
    return out


ARMS: Dict[str, Arm] = {a.name: a for a in _arms()}
STEP1: Tuple[str, ...] = tuple(a.name for a in ARMS.values() if a.step == '1')
STEP1B: Tuple[str, ...] = tuple(a.name for a in ARMS.values() if a.step == '1b')
RECORD: Tuple[str, ...] = tuple(a.name for a in ARMS.values() if a.role == 'record')
CONTROLS_OF_RECORD: Tuple[str, ...] = tuple(a.name for a in ARMS.values() if a.role == 'control of record')
# each arm of record's control of record (the reading of record it was read against)
CONTROL_OF_RECORD: Dict[str, str] = {
    'F-C-aplkc-d1': 'F-P-aplkc-d1', 'F-C-aplkc-d2': 'F-P-aplkc-d2', 'F-C-aplbouton-d1': 'F-P-aplbouton-d1',
    'F-Cr-kcapl-d1': 'one-Pr-kcapl-d1', 'L0-Cr-kcapl-d1': 'L0-Pr-kcapl-d1', 'G-Cr-kcapl-d1': 'G-Pr-kcapl-d1'}
# the two arms whose readings the outcome turns on: C reversed at KC->APL and C at APL->KC, under one APL, by dose
CR_ARMS: Dict[str, str] = {'d1': 'F-Cr-kcapl-d1', 'd2': 'F-Cr-kcapl-d2'}
CK_ARMS: Dict[str, str] = {'d1': 'F-C-aplkc-d1', 'd2': 'F-C-aplkc-d2'}

CLASSES: Dict[str, str] = {
    'moves_strength': ("the screen's: megamat's stage error on T against the held-out half under the base's by more "
                       "than 0.020 and twice its standard error (the SD of the per-wiring changes over sqrt(4)); E183's "
                       "`strength_classes`"),
    'moves_coresponse': ("the screen's: the co-response's error at megamat's somata falls by more than 0.64 (0.74 at "
                         "matched response rates) on three of T's four wirings, by both readings; E183's `co_classes`"),
    'costs': ("the screen's: megamat's stage error worse than the base's beyond 0.020, or any megamat stage beyond its "
              "bar (pn_dendrite 0.045, pn_bouton 0.015, kc_claw 0.017, kc_soma 0.057)"),
    'specific_against_the_draws': (
        "beyond at least four of the five draws at the same site and dose: on strength, the arm's change of megamat's "
        "stage error below the draw's by more than 0.020; on the co-response, its error below the draw's by more than "
        "0.64 on three of four wirings (record reading); with fewer draws at a site (three inside a local APL, two at "
        "APL->bouton), beyond every one"),
    'the_draws_do_it_too': ("the mean of the draws' changes (against the same base on the same wirings) at least half "
                            "of the arm's, in its direction; on strength and on the co-response's error"),
    'near_tie_with_its_controls': "neither 'specific against the draws' nor 'the draws do it too' (on that quantity)",
    'confirmed_where_megamat_did_not_choose_it': ("megamat's stage error on S against half a (the fit half) falls by "
                                                  "more than 0.020 and twice its standard error"),
    'holds_and_the_gates_other_classes': ("E139's, on eight wirings against all the flies (E136's `classify` on the "
                                          "eight wirings), with the family's values and bars at the held-out somata "
                                          "as E161 and the plasticity rule (E186) read them (E186's `bars`)"),
    'adds_to_the_fitted_model': ("the arm at the fitted model (A1) on T against the held-out half under 0.934 by more "
                                 "than 0.020 and twice the standard error of its per-wiring changes from A1's own runs"),
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c), (d) that applies, read on C reversed at KC->APL; the others beside',
    'z': 'An identity fails (1 in 40). It stops.',
    'a': ('It moves strength, is specific against the draws, and holds (1 in 12). A gain by glomerulus on the KCs\' '
          'weights onto APL improves on the gate and keeps the held-out panels. It goes to Tom and Yang.'),
    'b': ('It moves strength and is specific, and megamat alone gains (1 in 4). The note names what pays, and whether '
          'validation2, its clean panel, follows.'),
    'c': ('The draws do it too (1 in 4). The reading of record stands on independent controls: an uneven profile on '
          "those weights lowers megamat's stage error whichever driven glomeruli carry it."),
    'd': ('A near-tie (2 in 5). C reversed does not move strength under one APL at either dose, or lies beyond its '
          'draws by less than the bar. The lead closes under the bar.'),
    'e': ("C at APL->KC is specific on megamat's co-response (3 in 5). The screen's verdict at APL->KC turns."),
    'f': ("It carries to validation2 (1 in 6): the co-response at validation2's baseline somata moves toward the "
          'flies.'),
    'g': "At APL->bouton: whether megamat's cost there (+0.064 for C, +0.061 for P) is any uneven profile's.",
    'h': "Inside a local APL (if step 1b runs): whether E187's 'not specific' turns.",
    'i': 'What stands and what turns in the record, reading by reading.',
}
STEPS: Dict[str, str] = {
    '1': ("92 reads, megamat on T, in this order: at KC->APL, P1 to P5 reversed at dose 1 (20), C reversed at dose 2 "
          "(4), P1 to P5 reversed at dose 2 (20); at APL->KC, P1 to P5 at dose 2 (20), then at dose 1 (20); at "
          "APL->bouton, P1 and P2 at dose 1 (8)"),
    '1b': ("gated, 24 reads: only if, at dose 1 under one APL, the draws do not do what C reversed does ('the draws do "
           "it too' on strength is False): P1 to P3 reversed at KC->APL at dose 1, inside the two local APLs (E187's L0 "
           "and G) on T"),
    '2': ("gated, at most 68 reads, under one APL: for C reversed at KC->APL, at the lower dose at which it moves "
          "strength and is specific against the draws: megamat on S (4), validation2, the mixtures and the APL16 input "
          "on eight wirings (24), megamat at the fitted model on T (4), and the draw nearest the draws' median at "
          "validation2 on T (4); for C at APL->KC, if it moves the co-response at no cost and is specific, at dose 2 or "
          "else dose 1: the same without the fitted model (32)"),
}
# where the entry is silent and this code chose
STATEMENTS: Tuple[str, ...] = (
    "The draws are permutations of C's values as the screen's reads applied them (E183's load_profile of the locked "
    "profiles/C.csv) among the 36 driven glomeruli of the screen's profiles.json, by E183 step 0's permuted_profile "
    "(numpy's default_rng(seed).permutation); their files are written in the screen's format (every glomerulus of C.csv, "
    "0 where not driven, '%.10g'), so that seed 183 gives P.csv's scores exactly.",
    "Each draw is read at the screen's sites and doses through E183's arm_weights (one part: the profile, the site, the "
    "dose and the sign), the multiplier per wiring by the screen's rule; P_k reversed is P_k's scores times -1 at the "
    "same multiplier, as C reversed is C's.",
    "'Specific against the draws' with fewer than five draws at a site: beyond every draw read there (three of three "
    "inside a local APL, step 1b; two of two at APL->bouton), the entry's four of five being no more than one miss in "
    "five. While draws are unread it is decided when the count already reaches the rule or can no longer reach it, and "
    "otherwise left open (None).",
    "'The draws do it too' is read on strength (the change of megamat's stage error) and on the co-response (the change "
    "of its error at megamat's somata, record reading), each against the same base on the same wirings of T, and only "
    "once every draw at that site and dose is read.",
    "The outcome is read on C reversed at KC->APL under one APL: (a) or (b) at the lower dose at which it moves strength "
    "and is specific on strength against the draws, by step 2's class there ('holds' gives (a), any other class (b)); "
    "else (c) when the draws do it too on strength at that lower moving dose, or at dose 1 when it moves at neither; "
    "else (d). The letter waits while a read it needs is missing.",
    "Step 1b's gate reads 'the draws do it too' on strength at dose 1 under one APL; it is written to gates.json once "
    "the five draws there are read, and never rewritten.",
    "Step 2's arms: C reversed at KC->APL at the lower dose where it moves strength and is specific on strength against "
    "the draws; C at APL->KC at dose 2, or else dose 1, where it moves the co-response at no cost and is specific on the "
    "co-response against the draws. 'The draw nearest the draws' median' is the draw at that site and dose whose change "
    "is nearest the median of the five draws' changes, on the quantity the arm passed on (strength for C reversed, the "
    "co-response for C at APL->KC); a tie goes to the lower draw. Each arm's step 2 is listed in gates.json once its "
    "doses are decided, and never rewritten.",
    "Step 2's megamat reads on S and its panel reads of an arm of record (F-Cr-kcapl-d1, F-C-aplkc-d1/d2) are E188's own "
    "reads under the arm's name; its megamat reads on T stay the screen's. The class on eight wirings reads both.",
    "The identities of record stand while the read path is theirs: the screen's part I of the family (megamat) for "
    "every read on base F, its panel identities (validation2, apl16) for the panel reads where recorded; E187's part I "
    "of L0 and G for step 1b; E171's part I for A1 (as E184's identity_needed). Every read also waits on E188's own "
    "part I, the one re-read, exact under the lock.",
    "Part I compares the re-read with the screen's saved read F-Cr-kcapl-d1_megamat_P3 (made on disco): 0 differing "
    "spike counts and responses with APL on and off and both conditions' held parameters equal; whether the four "
    "weight arrays' sha256 equal the saved read's is recorded beside (numpy's exp may differ in the last bits between "
    "hosts, E187's statement).",
    "The arms of record return within 0.001 through this score: megamat's stage error on T (the mean over T of the "
    "per-wiring values against the held-out half), the base's, their change and the co-response's error and the base's, "
    "against the values the screen's and E187's score_arms.csv held at the lock (recorded in the lock); otherwise the "
    "score reads (z).",
    "Megamat's stage error and each stage's, as the classes read them: the mean over T's four wirings of the per-wiring "
    "values against the held-out half (E136's 'mean' row; the family's 1.049); the error of the wirings' mean views is "
    "reported beside.",
    "Step 0's per-KC log factor: a KC's summed score over its claws (E183 step 0's kc_score on the claws per glomerulus "
    "of the family's saved megamat run on each wiring), the same at APL->KC and at KC->APL (both the cell form on the "
    "same claws), before any dose (a correlation is unchanged by the multiplier and by the sign of both).",
    "Step 0's synapse table: per glomerulus the mean counted synapses per claw, APL->claw and claw->APL (olfsysm's "
    "connectome_APL_weights through E130's apl_counts on E130's step0_wiring_only, no simulation), on the family's "
    "hemibrain wiring ('hemibrain-first') and, beside, the male CNS's two calyces (Pratyush's tables); C's Pearson r "
    "and Spearman rho with each over the 36 driven glomeruli.",
    "Step 0's count over uniform draws: 100,000 permutations of C's values among the 36 driven glomeruli by numpy's "
    "default_rng(188): the share at or above P's correlation with C, the share inside +-0.25, and the share keeping C's "
    "three largest gains on the same three glomeruli (1/7140 exactly).",
)
OPEN_POINTS: Tuple[str, ...] = ()


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E188_permuted_control_redrawn/ (created)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def profiles_dir() -> Path:
    """results/E188_permuted_control_redrawn/profiles/ (created): the draws' files."""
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
    """The local run folder and the archive's (outputs/E188.../read/, data/model_outputs/E188.../read/)."""
    return [local_dir('read'), archive_dir() / 'read']


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def fresh(*dirs: Path) -> None:
    """E187's `fresh`: each folder opened again so that the NFS client revalidates it (atlas caches a 'not found' for
    up to 30 min)."""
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
    return json.loads(path.read_text()) if path.exists() else {}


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


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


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
# names

def read_tag(arm: str, wiring: str, panel: str = PANEL) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'F-P1r-kcapl-d1_megamat_P3'; a panel other than megamat only for step 2's
    arms under one APL (STEP2_PANELS)."""
    if arm not in ARMS or '_' in arm or (panel != PANEL and (panel not in STEP2_PANELS or ARMS[arm].context != ONE
                                                              or ARMS[arm].base != BASE)):
        raise ValueError(f'{arm=} {panel=}')
    return f'{arm}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str]:
    """(arm, panel, wiring) of a read tag."""
    arm, panel, wiring = str(tag).rsplit('_', 2)
    read_tag(arm, wiring, panel)
    return arm, panel, wiring


def draws_of(arm: str) -> Tuple[str, ...]:
    """The draw arms at an arm's context, base, site, dose and sign, in DRAWS' order."""
    a = ARMS[arm]
    return tuple(n for n, d in ARMS.items() if d.role == 'draw' and (d.context, d.base, d.site, d.dose, d.sign)
                 == (a.context, a.base, a.site, a.dose, a.sign))


def n_draws_at(arm: str) -> int:
    """How many draws the design reads at an arm's site and dose (five; three in a local APL; two at APL->bouton)."""
    return len(draws_of(arm))


def specific_of_n(arm: str) -> int:
    """'Specific against the draws' asks beyond this many of the draws at the arm's site and dose (STATEMENTS)."""
    n = n_draws_at(arm)
    return SPECIFIC_OF if n == len(DRAWS) else n


def planned_reads(step: str = '1', arms: Optional[Sequence[str]] = None,
                  gates: Optional[Mapping] = None) -> List[Tuple[str, str, str]]:
    """(arm, panel, wiring) of a step's reads in a forward lane's order: step 1's 92 (per arm in STEP1's order, per
    wiring of T); step 1b's 24 once gates.json opens it; step 2's as gates.json lists them. `arms` a subset."""
    T = _wirings('T')
    if step == '1':
        jobs = [(a, PANEL, w) for a in STEP1 for w in T]
    elif step == '1b':
        jobs = [(a, PANEL, w) for a in STEP1B for w in T] if ((gates or {}).get('1b') or {}).get('open') else []
    elif step == '2':
        jobs = []
        for rec in ((gates or {}).get('2') or {}).values():
            jobs += [tuple(x) for x in (rec.get('reads') or [])]
    else:
        raise ValueError(f'{step=}')
    if arms is not None:
        bad = [a for a in arms if a not in ARMS]
        if bad:
            raise ValueError(f'not arms of E188: {bad}')
        jobs = [j for j in jobs if j[0] in set(arms)]
    return jobs


# ---------------------------------------------------------------------------
# the profiles and the draws (pure where they take their inputs)

def permutation_of(n: int, seed: int) -> np.ndarray:
    """The permutation E183 step 0's `permuted_profile` applies: numpy's default_rng(seed).permutation(n)."""
    return np.random.default_rng(seed).permutation(n)


def draw_profile(c: pd.Series, driven: Sequence[str], seed: int) -> pd.Series:
    """C's values permuted among `driven` by numpy's default_rng(seed) (E183 step 0's `permuted_profile`)."""
    return _step0().permuted_profile(c, list(driven), int(seed))


def pearson_over(a: pd.Series, b: pd.Series, glomeruli: Sequence[str]) -> float:
    """The Pearson correlation of two profiles over `glomeruli` (0 where a profile has no score)."""
    g = list(glomeruli)
    x = a.reindex(g).fillna(0.0).to_numpy(dtype=float)
    y = b.reindex(g).fillna(0.0).to_numpy(dtype=float)
    return float(np.corrcoef(x, y)[0, 1])


def kept_draw(r: float, band: float = DRAW_BAND) -> bool:
    """A draw is kept when its correlation with C lies within +-`band` (inclusive)."""
    return bool(np.isfinite(r) and abs(float(r)) <= band)


def draw_rule(c: pd.Series, driven: Sequence[str], first_seed: int = FIRST_SEED, n: int = len(DRAWS),
              band: float = DRAW_BAND, names: Sequence[str] = DRAWS, max_seeds: int = MAX_SEEDS
              ) -> Tuple[Dict[str, pd.Series], List[dict]]:
    """The draws by the entry's rule: seeds from `first_seed` in order, each draw kept if its Pearson correlation with
    C over `driven` lies within +-`band`, until `n` are kept (named `names` in order). Returns ({'P1': ..., ...},
    every seed tried: seed, r, kept, name). RuntimeError if `max_seeds` give fewer than `n`."""
    out, tried = {}, []
    seed = int(first_seed)
    while len(out) < n:
        if seed - first_seed >= max_seeds:
            raise RuntimeError(f'{max_seeds} seeds from {first_seed} kept only {len(out)} draws within +-{band}')
        p = draw_profile(c, driven, seed)
        r = pearson_over(c, p, driven)
        k = kept_draw(r, band)
        name = names[len(out)] if k else None
        if k:
            out[name] = p
        tried.append(dict(seed=seed, r=r, kept=k, name=name))
        seed += 1
    return out, tried


def draw_record(c: pd.Series, p: pd.Series, driven: Sequence[str], seed: int, k_top: int = 3) -> dict:
    """A draw beside C over `driven` (pure): its correlation, its fixed points (glomeruli the permutation maps to
    themselves), the glomeruli that keep their value, where C's positive gains land (each gain's glomerulus -> the one
    that carries it in the draw), and whether C's `k_top` largest gains stay on the same glomeruli."""
    g = list(driven)
    perm = permutation_of(len(g), seed)
    cv = c.reindex(g).fillna(0.0).to_numpy(dtype=float)
    pv = p.reindex(g).fillna(0.0).to_numpy(dtype=float)
    if not np.array_equal(cv[perm], pv):
        raise ValueError(f'seed {seed} does not give this draw from C')
    fixed = [g[i] for i in range(len(g)) if perm[i] == i]
    keep = [g[i] for i in range(len(g)) if cv[i] == pv[i]]
    land = {g[int(perm[i])]: g[i] for i in range(len(g)) if cv[perm[i]] > 0}
    order = np.argsort(-cv, kind='stable')
    top = [g[i] for i in order[:k_top]]
    top_draw = [g[i] for i in np.argsort(-pv, kind='stable')[:k_top]]
    return dict(seed=int(seed), r=pearson_over(c, p, g), n_fixed=len(fixed), fixed_points=fixed, n_keep_value=len(keep),
                positive_gains_land=dict(sorted(land.items())), top=top, top_in_draw=top_draw,
                top_kept=bool(set(top) == set(top_draw)), n_top_on_top=len(set(top) & set(top_draw)))


def uniform_counts(c: pd.Series, driven: Sequence[str], r_ref: float, n: int = UNIFORM_DRAWS,
                   seed: int = UNIFORM_SEED, band: float = DRAW_BAND, k_top: int = 3) -> dict:
    """Over `n` uniform permutations of C's values among `driven` (numpy's default_rng(`seed`), one generator): the
    share whose correlation with C is at or above `r_ref` (P's), the share inside +-`band`, the share keeping C's
    `k_top` largest gains on the same glomeruli, and the correlations' mean and SD; with the exact chance of the last
    (k_top! (m - k_top)! / m!)."""
    g = list(driven)
    cv = c.reindex(g).fillna(0.0).to_numpy(dtype=float)
    m = len(cv)
    rng = np.random.default_rng(seed)
    P = np.argsort(rng.random((n, m)), axis=1)
    X = cv[P]
    xc = X - X.mean(axis=1, keepdims=True)
    cc = cv - cv.mean()
    r = (xc @ cc) / (np.sqrt((xc ** 2).sum(axis=1)) * np.sqrt((cc ** 2).sum()))
    top = set(np.argsort(-cv, kind='stable')[:k_top].tolist())
    top_pos = np.array(sorted(top))
    top_kept = np.isin(P[:, top_pos], top_pos).all(axis=1)
    from math import factorial
    exact = factorial(k_top) * factorial(m - k_top) / factorial(m)
    return dict(n=int(n), seed=int(seed), m=m, r_ref=float(r_ref), n_at_or_above_ref=int((r >= r_ref).sum()),
                share_at_or_above_ref=float((r >= r_ref).mean()), share_inside_band=float((np.abs(r) <= band).mean()),
                band=band, r_mean=float(r.mean()), r_sd=float(r.std(ddof=1)), r_max=float(r.max()),
                n_top_kept=int(top_kept.sum()), share_top_kept=float(top_kept.mean()), top_kept_exact=float(exact),
                top_kept_one_in=float(1.0 / exact))


def kc_correlations(claws: Mapping[str, pd.DataFrame], profiles: Mapping[str, pd.Series], ref: str = 'C'
                    ) -> pd.DataFrame:
    """Per wiring and profile, the Pearson correlation over the KCs of the profile's per-KC log factor (a KC's summed
    score over its claws, E183 step 0's `kc_score`) with `ref`'s (pure on the claws per glomerulus tables)."""
    S0 = _step0()
    rows = []
    for w, cl in claws.items():
        x0 = S0.kc_score(cl, profiles[ref])
        for name, p in profiles.items():
            if name == ref:
                continue
            x = S0.kc_score(cl, p)
            rows.append(dict(wiring=w, profile=name, n_kcs=int(len(x)),
                             r=float(np.corrcoef(x0.to_numpy(), x.to_numpy())[0, 1])))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the profiles' files

def e183_profiles_record() -> Tuple[pd.Series, List[str], dict]:
    """C as the screen's reads applied it (E183's load_profile of profiles/C.csv) and the 36 driven glomeruli of its
    profiles.json, each file's sha256 checked against E183's committed lock; with a record of the files."""
    E183 = _e183()
    lock = E183.require_lock(check_git=False)
    rec = {}
    for n in ('C', 'P'):
        p = E183.profiles_dir() / f'{n}.csv'
        sha = _sha256_file(p)
        if sha != lock['profiles'][n]['sha256']:
            raise RuntimeError(f"E183's profiles/{n}.csv is not its lock's")
        rec[n] = dict(file=str(p), sha256=sha)
    pj = E183.profiles_dir() / E183.PROFILES_RECORD
    sha = _sha256_file(pj)
    if sha != (lock.get('profiles_record') or {}).get('sha256'):
        raise RuntimeError(f"E183's {pj.name} is not its lock's")
    rec['profiles_json'] = dict(file=str(pj), sha256=sha)
    rec['e183_lock_sha256'] = lock['sha256']
    driven = [str(g) for g in json.loads(pj.read_text())['driven']]
    return E183.load_profile('C'), driven, rec


def draw_file_text(p: pd.Series, glomeruli: Sequence[str]) -> str:
    """A draw's file in the screen's format: E183 step 0's `profile_frame` over `glomeruli`, '%.10g'."""
    return _step0().profile_frame(p, glomeruli).to_csv(index=False, float_format='%.10g')


def write_draws(draws: Mapping[str, pd.Series], glomeruli: Sequence[str]) -> Dict[str, dict]:
    """profiles/<name>.csv for each draw (refused where a file exists with other contents: the lock records them);
    returns each file's record."""
    out = {}
    for n, p in draws.items():
        path = profiles_dir() / f'{n}.csv'
        _step0().write_guarded(path, draw_file_text(p, glomeruli))
        out[n] = dict(file=path.name, sha256=_sha256_file(path))
    return out


def load_profiles(names: Sequence[str], lock: Optional[Mapping] = None) -> Dict[str, pd.Series]:
    """Profiles by name: 'C' and 'P' the screen's files (their sha256 E183's lock's), the draws E188's (their sha256
    the lock's when `lock` is given)."""
    E183 = _e183()
    out = {}
    for n in names:
        if n in ('C', 'P'):
            out.update(E183.load_profiles([n], E183.require_lock(check_git=False)))
            continue
        if n not in DRAWS:
            raise ValueError(f'{n=}')
        p = profiles_dir() / f'{n}.csv'
        if lock is not None:
            want = ((lock.get('draws') or {}).get('files') or {}).get(n, {}).get('sha256')
            if not want or not p.exists() or _sha256_file(p) != want:
                raise RuntimeError(f"profiles/{n}.csv is not the lock's")
        out[n] = E183.load_profile(n, root=profiles_dir())
    return out


# ---------------------------------------------------------------------------
# the weights and a read

def gain_spec(arm: str):
    """An arm as E183's `ArmSpec` (one part: profile, site, dose, sign), for E183's `arm_weights`."""
    E183 = _e183()
    a = ARMS[arm]
    return E183.ArmSpec(arm, a.base, (E183.Part(a.profile, a.site, a.dose, int(a.sign)),), 'E188', a.role)


def arm_weights(arm: str, wiring: str, profiles: Optional[Mapping[str, pd.Series]] = None,
                lock: Optional[Mapping] = None):
    """An arm's four unscaled APL weights on a wiring: E183's `arm_weights` of its one part on E183's `base_weights` of
    its base (so an arm's weights are the screen's for the same profile, site, dose and sign). Returns (weights, base
    weights, the wiring's claw x bouton matrix, factor record)."""
    E183 = _e183()
    spec = gain_spec(arm)
    bw, W = E183.base_weights(ARMS[arm].base, wiring)
    profs = dict(profiles) if profiles is not None else load_profiles([ARMS[arm].profile], lock)
    w, rec = E183.arm_weights(spec, bw, W, profs)
    return w, bw, W, rec


def hold_and_run_arm(arm: str, wiring: str, panel: str, weights: Mapping[str, pd.Series], W: pd.DataFrame,
                     label: str) -> dict:
    """An arm's model held at its start run's counts and run with every stage saved: under one APL on megamat E183's
    `hold_and_run` (base F or A1), on another panel E184's `hold_and_run_panel`; in L0 or G E187's `hold_and_run` (its
    context checked against E187's committed lock)."""
    a = ARMS[arm]
    if a.context == ONE:
        if panel == PANEL:
            rr = _e183().hold_and_run(a.base, wiring, weights, label)
        else:
            rr = _e184().hold_and_run_panel(a.base, wiring, panel, weights, label)
        rr.setdefault('build', None)
        rr.setdefault('potentials', None)
        rr.setdefault('apl_off', None)
        return rr
    E187 = _e187()
    lk185 = E187.context_check(a.context, E187.require_lock())
    return E187.hold_and_run(a.context, wiring, weights, W, label, lock185=lk185)


def run_read(arm: str, wiring: str, panel: str = PANEL, lock: Optional[Mapping] = None, label: str = 'E188') -> dict:
    """One read without claiming or saving: the arm's weights (`arm_weights`, the draws' files checked against `lock`)
    through `hold_and_run_arm`; adds 'weights', 'base_weights', 'W' and 'factor_record'."""
    w, bw, W, rec = arm_weights(arm, wiring, lock=lock)
    rr = hold_and_run_arm(arm, wiring, panel, w, W, f'{label} {read_tag(arm, wiring, panel)}')
    rr.update(weights=w, base_weights=bw, W=W, factor_record=rec)
    return rr


# ---------------------------------------------------------------------------
# the lock

def entry_text(path: Optional[Path] = None) -> str:
    """E188's entry in experiment_priorities.md as it stands, from its numbered line to the next item, without its
    Status paragraph (which changes as it runs)."""
    p = Path(path) if path is not None else H.shared_dir() / PRIORITIES
    lines = p.read_text().splitlines()
    start = next((i for i, s in enumerate(lines) if re.match(r'^\d+\. \*\*E188\b', s)), None)
    if start is None:
        raise RuntimeError(f'{p.name}: no entry E188')
    end = next((i for i in range(start + 1, len(lines)) if re.match(r'^(\d+\. \*\*E\d+\b|## )', lines[i])), len(lines))
    body = lines[start:end]
    st = next((i for i, s in enumerate(body) if re.match(r'^\s*Status:', s)), None)
    if st is not None:
        body = body[:st]
    return '\n'.join(body).rstrip() + '\n'


def _arms_json() -> dict:
    return _js({a: asdict(s) for a, s in ARMS.items()})


def _same_arms(lock: Mapping) -> None:
    """RuntimeError unless the lock's arms and steps are the code's."""
    if lock.get('arms') != _arms_json() or lock.get('step1') != list(STEP1) or lock.get('step1b') != list(STEP1B):
        raise RuntimeError("the lock's arms or steps are not the code's")


RECORD_VALUE_KEYS: Tuple[str, ...] = ('stage_error', 'stage_error_base', 'd_stage', 'co_error', 'co_error_base')


def recorded_values() -> Dict[str, dict]:
    """The arms of record's and the controls of record's values as their experiments' scores hold them
    (score_arms.csv of E183 and of E187: RECORD_VALUE_KEYS, 'specific' where read), with each file's sha256."""
    out = {}
    for src, mod in (('E183', _e183()), ('E187', _e187())):
        p = mod.out_dir() / 'score_arms.csv'
        df = pd.read_csv(p).set_index('arm')
        sha = _sha256_file(p)
        for a, s in ARMS.items():
            if s.source != src or a not in df.index:
                continue
            row = df.loc[a]
            rec = {k: float(row[k]) for k in RECORD_VALUE_KEYS if k in row.index and pd.notna(row[k])}
            sp = row.get('specific')
            rec['specific'] = None if sp is None or (isinstance(sp, float) and np.isnan(sp)) else bool(
                str(sp).lower() in ('true', '1', '1.0'))
            out[a] = dict(source=src, file=str(p), file_sha256=sha, **rec)
    return out


def lock_contents() -> dict:
    """The definitions the lock fixes: the entry's text, the draws (every seed tried, the files' sha256 and scores),
    C's and P's files (E183's lock's), the 36 driven glomeruli, the arms and steps with their reads, the arms of record
    and the controls of record (their sources' locks and specs, their recorded values), the start runs, the hold, part I,
    the bars, the classes, the outcomes, STATEMENTS and OPEN_POINTS, with E161's, E171's, E183's, E184's and E187's locks'
    and runners' sha256."""
    E161, E171, E183, E187 = _e161(), _e171(), _e183(), _e187()
    lk183, lk187 = E183.require_lock(), E187.require_lock()
    c, driven, prec = e183_profiles_record()
    step0 = _read_json(out_dir() / 'draws.json')
    if not step0:
        raise FileNotFoundError('draws.json: run --part step0 first')
    draws, tried = draw_rule(c, driven)
    if [dict(seed=t['seed'], kept=t['kept'], name=t['name']) for t in tried] != \
            [dict(seed=t['seed'], kept=t['kept'], name=t['name']) for t in step0['tried']]:
        raise RuntimeError("draws.json's seeds are not the rule's")
    files = {}
    for n, p in draws.items():
        f = profiles_dir() / f'{n}.csv'
        if not f.exists() or f.read_text() != draw_file_text(p, E183.load_profile('C').index):
            raise RuntimeError(f"profiles/{n}.csv is not the rule's draw (run --part step0)")
        files[n] = dict(file=f.name, sha256=_sha256_file(f), seed=int(next(t['seed'] for t in tried if t['name'] == n)),
                        r=pearson_over(c, p, driven), scores={g: float(v) for g, v in p.items()})
    for a, s in ARMS.items():
        if s.source == 'E183' and _js(asdict(E183.ARMS[a])) != lk183['arms'][a]:
            raise RuntimeError(f"E183's arm {a} is not its lock's")
        if s.source == 'E187' and _js(asdict(E187.ARMS[a])) != lk187['arms'][a]:
            raise RuntimeError(f"E187's arm {a} is not its lock's")
        if s.source == 'E183' and gain_spec(a).parts != E183.ARMS[a].parts:
            raise RuntimeError(f"{a}: E188's spec is not the screen's")
        if s.source == 'E187' and gain_spec(a).parts != E187.gain_spec(E187.ARMS[a].gain).parts:
            raise RuntimeError(f"{a}: E188's spec is not E187's")
    starts = {}
    for w in _wirings('T'):
        _, run = E171.start_of(BASE, w, PANEL)
        off, on = E161.family_counts(run)
        starts[f'{BASE}_{PANEL}_{w}'] = dict(tag=run.tag, source=run.source, counts_off=off, counts_on=on)
    runners = {n: _sha256_file(H.HERE / 'experiments' / f'{m.EXPERIMENT}.py') for n, m in
               (('e183', E183), ('e184', _e184()), ('e187', E187))}
    et = entry_text()
    n_step2 = 2 * (4 + 3 * 8 + 4) + 4
    return _js(dict(
        experiment=EXPERIMENT, canonical_name=CANONICAL_NAME, planner=PLANNER, entry=ENTRY, script=SCRIPT,
        entry_text=dict(source=PRIORITIES, text=et, sha256=hashlib.sha256(et.encode()).hexdigest()),
        wirings=dict(S=list(_wirings('S')), T=list(_wirings('T'))), panel=PANEL, base=BASE, fitted_base=FITTED_BASE,
        draws=dict(rule=("C's values permuted among the 36 driven glomeruli by E183 step 0's permuted_profile, seeds "
                         f"from {FIRST_SEED} in order, kept within +-{DRAW_BAND} of C (Pearson over the 36); the first "
                         f"{len(DRAWS)} kept"), first_seed=FIRST_SEED, band=DRAW_BAND, names=list(DRAWS),
                   tried=tried, files=files, seed_of_record=SEED_OF_RECORD),
        profiles=dict(C=prec['C'], P=prec['P'], profiles_json=prec['profiles_json'], driven=driven),
        arms=_arms_json(), step1=list(STEP1), step1b=list(STEP1B), steps=STEPS,
        n_reads=dict(step1=len(planned_reads('1')), step1b=len(STEP1B) * len(_wirings('T')),
                     step2_at_most=n_step2),
        record=dict(arms=list(RECORD), controls=list(CONTROLS_OF_RECORD), control_of_record=CONTROL_OF_RECORD,
                    values=recorded_values(), tolerance=1e-3),
        starts=starts,
        hold=dict(form=E161.HOLD_FORM, **E161.HOLD_FORMS[E161.HOLD_FORM], off=E161.APL_OFF,
                  targets="the start run's own two response counts (E161's family_counts)"),
        identity=dict(wiring=IDENTITY_WIRING, arm=IDENTITY_ARM, against=f'{IDENTITY_ARM}_{PANEL}_{IDENTITY_WIRING}',
                      against_dirs="E183's read_dirs",
                      rule=("0 differing spike counts and responses with APL on and off against the screen's saved "
                            "read, and the held parameters of both conditions the saved read's")),
        bars=dict(stage=BAR_STAGE, stages=E183.STAGE_BARS, co_spread=CO_SPREAD, co_spread_matched=CO_SPREAD_MATCHED,
                  co_on=CO_ON, se_times=SE_TIMES, fitted_model=FITTED_MODEL, draws_too=DRAWS_TOO,
                  specific_of=SPECIFIC_OF),
        step2_panels=list(STEP2_PANELS), v2_co_reading=V2_CO_READING,
        classes=CLASSES, outcomes=OUTCOMES, statements=list(STATEMENTS), open_points=list(OPEN_POINTS),
        locks=dict(e183=lk183['sha256'], e187=lk187['sha256'], e161=_sha256_file(E161.LOCK_PATH),
                   e171=_sha256_file(E171.LOCK_COPY), e184=_sha256_file(_e184().LOCK_COPY)),
        runners=runners, time=_now(), host=_host(), **_commits()))


VOLATILE: Tuple[str, ...] = ('time', 'host', 'entry_text', 'runners', 'previous_lock_sha256')


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E188_lock.json and results/.../lock.json with the same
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
    """The committed lock (experiments/E188_lock.json committed with no uncommitted change, unless not `check_git`, and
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


def _lock_chain(lock: Mapping) -> set:
    """The lock's sha256 and those it was written over."""
    return {x for x in (lock.get('sha256'),) if x}


# ---------------------------------------------------------------------------
# part I, the identity

def identity_path(wiring: str = IDENTITY_WIRING) -> Path:
    return out_dir() / f'identity_{wiring}.json'


def identity_record(rr: Mapping, saved) -> dict:
    """Part I's record (pure on its inputs): the differing spike counts and responses with APL on and off against the
    screen's saved read, whether the held parameters of both conditions are the saved read's, the hold's factors
    beside the saved read's, and whether the four weight arrays' sha256 are the saved read's; 'exact' when every count
    is 0 and both parameter sets are equal."""
    from kcq import stage_readings as R
    E161 = _e161()
    info = saved.info or {}
    sh = info.get('hold') or {}
    mine = (rr['built'].info or {}).get('e183_weights_sha256') or {}
    theirs = info.get('e183_weights_sha256') or {}
    rec = dict(saved=saved.tag, saved_source=saved.source, saved_host=info.get('host'),
               saved_lock_sha256=info.get('lock_sha256'),
               differ={f'{c}_{k}': E161._differ(rr['out'][c][k], saved.conditions[c][k])
                       for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
               params_equal_saved=_js(rr['params']) == _js(info.get('params')),
               params_off_equal_saved=_js(rr['params_off']) == _js(info.get('params_off')),
               thr_factor=float(rr['hold']['thr_factor']), apl_factor=float(rr['hold']['apl_factor']),
               hold_n_sims=int(rr['hold']['n_sims']), saved_thr_factor=sh.get('thr_factor'),
               saved_apl_factor=sh.get('apl_factor'), saved_hold_n_sims=sh.get('n_sims'),
               weights_sha256_equal_saved={c: mine.get(c) == theirs.get(c) for c in sorted(set(mine) | set(theirs))})
    rec['exact'] = bool(all(v == 0 for v in rec['differ'].values()) and rec['params_equal_saved']
                        and rec['params_off_equal_saved'])
    return rec


def saved_identity_read():
    """The screen's saved read that part I reads again (E183's read folders)."""
    from kcq import stage_readings as R
    E183 = _e183()
    fresh(*E183.read_dirs())
    return R.load_step3_run(f'{IDENTITY_ARM}_{PANEL}_{IDENTITY_WIRING}', dirs=E183.read_dirs())


def part_identity(write: bool = True) -> dict:
    """Part I: C reversed at KC->APL dose 1 on P3 through the screen's path (`run_read`) against the screen's saved read
    (`identity_record`); written to identity_P3.json under the committed lock's sha256."""
    lock = require_lock()
    t0 = time.time()
    rec = dict(arm=IDENTITY_ARM, wiring=IDENTITY_WIRING, host=_host(), time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), hold_form=_e161().HOLD_FORM, lock_sha256=lock['sha256'],
               **_commits())
    try:
        saved = saved_identity_read()
        rr = run_read(IDENTITY_ARM, IDENTITY_WIRING, PANEL, lock, label='E188 identity')
        rec.update(identity_record(rr, saved), seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'],
                   factor_record=rr['factor_record'])
        del rr
        gc.collect()
    except (RuntimeError, ValueError, FileNotFoundError) as e:
        rec.update(error=f'{type(e).__name__}: {e}'[:2000], exact=False)
    rec['seconds_total'] = round(time.time() - t0, 1)
    print(f"E188 identity {IDENTITY_ARM} {IDENTITY_WIRING}: exact {rec['exact']}, differ {rec.get('differ')}, params "
          f"equal {rec.get('params_equal_saved')} / {rec.get('params_off_equal_saved')}, hold x{rec.get('thr_factor')} / "
          f"x{rec.get('apl_factor')} (saved x{rec.get('saved_thr_factor')} / x{rec.get('saved_apl_factor')}), weights "
          f"as saved {rec.get('weights_sha256_equal_saved')}, {rec['seconds_total']:.0f} s"
          f"{', ' + rec['error'] if 'error' in rec else ''}", flush=True)
    if write:
        _write_json(identity_path(), rec)
    return rec


def identity_state(lock: Optional[Mapping] = None) -> str:
    """'exact', 'failed' or 'missing': part I under the committed lock (identity_P3.json, keyed by the lock's
    sha256)."""
    lock = lock if lock is not None else require_lock(check_git=False)
    fresh(out_dir())
    rec = _read_json(identity_path())
    if not rec or rec.get('lock_sha256') not in _lock_chain(lock):
        return 'missing'
    return 'exact' if rec.get('exact') is True else 'failed'


def identities_of_record(arm: str, panel: str) -> Dict[str, str]:
    """The identities of record a read stands on (STATEMENTS), by name -> state: the screen's part I of the family on
    megamat (and its panel identity on validation2 and apl16) for base F under one APL; E187's part I of L0 or G in a
    local context; E171's part I for A1."""
    a = ARMS[arm]
    E183 = _e183()
    out = {}
    if a.context in CONTEXTS:
        out[f'E187 {a.context}'] = _e187().identity_state(a.context)
    elif a.base == FITTED_BASE:
        out['E171 real'] = _e171().identity_state('real')
    else:
        out['E183 F megamat'] = E183.identity_state(BASE)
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


def save_read(arm: str, wiring: str, panel: str, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet, <tag>_boutons.parquet and
    (local contexts) <tag>_unit_potentials.parquet beside, its row in reads_<host>_<lane>.csv and its provenance in
    provenance_read_<host>_<lane>.json."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    E161, E183 = _e161(), _e183()
    tag = read_tag(arm, wiring, panel)
    spec = ARMS[arm]
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab, bt = E183.factors_tables(wiring, rr)
    prof_sha = {spec.profile: (lock['draws']['files'][spec.profile]['sha256'] if spec.profile in DRAWS
                               else lock['profiles'][spec.profile]['sha256'])}
    build = rr.get('build') or {}
    info = _js(dict(model='C2', wiring=wiring, panel=panel, reading='read', arm=arm, context=spec.context,
                    base=spec.base, step=spec.step, spec=asdict(spec), gain_spec=asdict(gain_spec(arm)),
                    params=p, params_off=poff, start_params=rr['start_params'], start_run=rr['start_run'].tag,
                    hold_form=E161.HOLD_FORM, factor_record=rr['factor_record'], profiles_sha256=prof_sha,
                    apl_unit_build={k: v for k, v in build.items() if k != 'units'} if build else None,
                    apl_off=rr.get('apl_off'),
                    hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                    lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, time=_now(),
                    **{k: v for k, v in built.info.items() if str(k).startswith('e183_')}))
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
        _put_parquet(bt, Path(d) / f'{tag}_boutons.parquet')
        if rr.get('potentials') is not None:
            _put_parquet(rr['potentials'], Path(d) / f'{tag}_unit_potentials.parquet')
    fr = rr['factor_record']['parts']
    row = dict(tag=tag, arm=arm, context=spec.context, base=spec.base, step=spec.step, role=spec.role,
               profile=spec.profile, site=spec.site, dose=spec.dose, sign=spec.sign, panel=panel, wiring=wiring,
               hold_form=E161.HOLD_FORM, n_units=int(build.get('n_units', 1)) if build else 1,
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
               apl_off_spike_counts_differ=(rr.get('apl_off') or {}).get('apl_off_spike_counts_differ'),
               multipliers=json.dumps([r['applied_multiplier'] for r in fr]),
               factor_min=min((r['factor_min'] for r in fr), default=1.0),
               factor_max=max((r['factor_max'] for r in fr), default=1.0),
               wAPLKC_sum_ratio=float(tab.wAPLKC_kc.sum() / tab.wAPLKC_kc_base.sum()),
               wKCAPL_sum_ratio=float(tab.wKCAPL_kc.sum() / tab.wKCAPL_kc_base.sum()),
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
    released on failure), refused until E188's part I and the identities of record it stands on are exact:
    `run_read`, then `save_read`."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, wiring, panel)
    if done is not None and tag in done:
        return None
    st = identity_state(lock)
    if st != 'exact':
        raise RuntimeError(f"{tag}: E188's part I is {st}")
    rec = identities_of_record(arm, panel)
    if any(v != 'exact' for v in rec.values()):
        raise RuntimeError(f'{tag}: the identities of record are {rec}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E188 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(arm, wiring, panel, lock)
        row = save_read(arm, wiring, panel, rr, lane, lock)
        print(f"E188 {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, rate on {row['rate_on']:.4f} / off "
              f"{row['rate_off']:.4f}, hold x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g} in "
              f"{row['hold_n_sims']} simulations, co-response error {row.get('co_error', float('nan')):.3f}",
              flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def gates_path() -> Path:
    return out_dir() / 'gates.json'


def part_read(lane: str, step: str = '1', arms: Optional[Sequence[str]] = None, reverse: bool = False,
              reclaim: bool = False, max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a step's reads (`planned_reads`; 1b and 2 as gates.json lists them), reversed with `reverse`, skipping
    what is done or claimed elsewhere, under the committed lock (with the code's arms), E188's exact part I (a failed
    one stops the lane: outcome (z)) and the identities of record. After a read, once the memory passes `max_rss_gb`,
    the process exits with EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    _same_arms(lock)
    st = identity_state(lock)
    if st == 'failed':
        raise RuntimeError("E188's part I failed (outcome (z)); no read runs")
    if st != 'exact':
        log(f"E188 lane {lane}: E188's part I is not recorded under this lock; no read runs yet")
        return 0
    fresh(out_dir())
    jobs = planned_reads(step, arms, _read_json(gates_path()))
    if not jobs:
        log(f'E188 lane {lane}: no reads listed for step {step}')
        return 0
    n = 0
    for a, p, w in (jobs[::-1] if reverse else jobs):
        row = read(a, w, p, lane, lock, reclaim, set(reads_table().tag))
        if row is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'E188 lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'E188 lane {lane} step {step}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> pd.DataFrame:
    """Every planned read (step 1, step 1b and step 2 as gates.json lists them) with its state (done, claimed,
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
    log(df.to_string(index=False) if len(df) else 'E188: no reads planned')
    if len(df):
        log(df.groupby(['step', 'state']).size().to_string())
    return df


# ---------------------------------------------------------------------------
# the classes (pure: the score passes the values in)

def _decided(n_beat: int, n_read: int, n_total: int, n_of: int) -> Optional[bool]:
    """True once `n_beat` reaches `n_of`; False once it can no longer (the unread all beaten would not reach it); else
    None."""
    if n_beat >= n_of:
        return True
    if n_beat + (n_total - n_read) < n_of:
        return False
    return None


def specific_against_draws(arm: Mapping, draws: Sequence[Mapping], arm_co: Mapping[str, Mapping[str, float]],
                           draws_co: Sequence[Mapping[str, Mapping[str, float]]], n_total: int = len(DRAWS),
                           n_of: int = SPECIFIC_OF) -> dict:
    """'Specific against the draws' (pure): beyond at least `n_of` of the `n_total` draws at the same site and dose,
    on strength (the arm's 'd_stage' below the draw's by more than BAR_STAGE) and on the co-response (its error below
    the draw's by more than CO_SPREAD on CO_ON wirings, record reading); `draws` the draws read so far, each with
    'd_stage' (and its per-wiring co-response in `draws_co`). Each class True, False, or None while the draws read cannot
    decide; 'specific_draws' True if either is True, False if both are False."""
    beat_s, beat_c = [], []
    for d, dc in zip(draws, draws_co):
        beat_s.append(bool(float(arm['d_stage']) < float(d['d_stage']) - BAR_STAGE))
        ws = [w for w in arm_co if w in dc]
        beat_c.append(bool(sum(float(dc[w]['error']) - float(arm_co[w]['error']) > CO_SPREAD for w in ws) >= CO_ON))
    s = _decided(sum(beat_s), len(beat_s), n_total, n_of)
    c = _decided(sum(beat_c), len(beat_c), n_total, n_of)
    either = True if (s is True or c is True) else (False if (s is False and c is False) else None)
    return dict(specific_strength_draws=s, specific_coresponse_draws=c, specific_draws=either,
                n_beaten_strength=int(sum(beat_s)), n_beaten_coresponse=int(sum(beat_c)), n_draws_read=len(draws),
                n_draws=int(n_total), n_of=int(n_of), beaten_strength=beat_s, beaten_coresponse=beat_c)


def draws_do_it_too(arm_change: float, draw_changes: Sequence[float], n_total: int = len(DRAWS),
                    share: float = DRAWS_TOO) -> Optional[bool]:
    """'The draws do it too' (pure): the mean of the draws' changes at least `share` of the arm's, in its direction;
    None until all `n_total` draws are read or for an arm that does not change."""
    x = [float(v) for v in draw_changes if v is not None and np.isfinite(v)]
    if len(x) < n_total or arm_change is None or not np.isfinite(arm_change) or arm_change == 0:
        return None
    m = float(np.mean(x))
    return bool(m <= share * arm_change) if arm_change < 0 else bool(m >= share * arm_change)


def near_tie(specific: Optional[bool], too: Optional[bool]) -> Optional[bool]:
    """'A near-tie with its controls' (pure): neither 'specific against the draws' nor 'the draws do it too'; None
    while either is undecided."""
    if specific is None or too is None:
        return None
    return bool(not specific and not too)


def nearest_median(changes: Mapping[str, float]) -> Optional[str]:
    """The draw whose change is nearest the median of the draws' changes (a tie to the first in `changes`' order)."""
    if not changes:
        return None
    med = float(np.median(list(changes.values())))
    return min(changes, key=lambda k: (abs(float(changes[k]) - med), list(changes).index(k)))


def gate_1b(cr_d1: Optional[Mapping]) -> Optional[dict]:
    """Step 1b's gate (pure) from C reversed at KC->APL dose 1 under one APL's row: open when 'the draws do it too' on
    strength is False; None while it is undecided."""
    too = (cr_d1 or {}).get('draws_too_strength')
    if too is None:
        return None
    return dict(open=bool(too is False), draws_too_strength=bool(too),
                why=("the draws do it too on strength at dose 1 under one APL: step 1b does not run" if too else
                     "the draws do not do what C reversed does at dose 1 under one APL: step 1b runs"))


def step2_choice(rows: Mapping[str, Mapping], cr: Mapping[str, str] = CR_ARMS, ck: Mapping[str, str] = CK_ARMS
                 ) -> Dict[str, Optional[dict]]:
    """Step 2's arms (pure) from the score's rows: for C reversed at KC->APL the lower dose at which it moves strength
    and is specific on strength against the draws; for C at APL->KC dose 2, or else dose 1, at which it moves the
    co-response at no cost and is specific on the co-response. Per key ('cr', 'ck'): None while undecided, else
    dict(arm=None or the arm, dose, why)."""
    def ok_cr(r):
        if not r or not r.get('scored'):
            return None
        if not r.get('moves_strength'):
            return False
        return r.get('specific_strength_draws')

    def ok_ck(r):
        if not r or not r.get('scored'):
            return None
        if not r.get('moves_coresponse') or r.get('costs'):
            return False
        return r.get('specific_coresponse_draws')
    out = {}
    for key, order, ok, what in (('cr', ('d1', 'd2'), ok_cr, 'moves strength and is specific on strength'),
                                 ('ck', ('d2', 'd1'), ok_ck, 'moves the co-response at no cost and is specific on it')):
        names = cr if key == 'cr' else ck
        res = None
        for d in order:
            v = ok(rows.get(names[d]))
            if v is None:
                res = 'wait'
                break
            if v:
                res = dict(arm=names[d], dose=d, why=f'{names[d]} {what}')
                break
        if res == 'wait':
            out[key] = None
        else:
            out[key] = res or dict(arm=None, dose=None, why=f'at neither dose it {what}: no step 2')
    return out


def step2_reads(arm: str, draw_arm: Optional[str], fitted: bool, s_wirings: Sequence[str],
                all_wirings: Sequence[str], t_wirings: Sequence[str]) -> List[Tuple[str, str, str]]:
    """Step 2's reads of one arm (pure): megamat on S, validation2, the mixtures and the APL16 input on the eight
    wirings, with `fitted` megamat at the fitted model on T (the arm's A1 twin), and the draw nearest the draws' median
    at validation2 on T."""
    out = [(arm, PANEL, w) for w in s_wirings]
    out += [(arm, p, w) for p in STEP2_PANELS for w in all_wirings]
    if fitted:
        a = ARMS[arm]
        out += [(arm_name(FITTED_BASE, a.profile, a.site, a.dose, a.sign), PANEL, w) for w in t_wirings]
    if draw_arm:
        out += [(draw_arm, 'validation2', w) for w in t_wirings]
    return out


def outcome_letter(identity_failed: bool, record_ok: Optional[bool], rows: Mapping[str, Mapping],
                   step2: Mapping[str, Optional[Mapping]], cr: Mapping[str, str] = CR_ARMS) -> dict:
    """The entry's outcome (pure), the first of (z), (a), (b), (c), (d) that applies, read on C reversed at KC->APL
    under one APL (STATEMENTS): `rows` the score's rows by arm; `step2` per arm of step 2 its gate class ('cls',
    E139's on eight wirings; None while unread). A letter that waits on reads says so."""
    if identity_failed:
        return dict(letter='z', why="E188's part I failed")
    if record_ok is False:
        return dict(letter='z', why='the arms of record do not return within 0.001 through this score')
    r = {d: rows.get(a) or {} for d, a in cr.items()}
    if not r['d1'].get('scored'):
        return dict(letter='waits on step 1', why='C reversed at KC->APL dose 1 is not scored')
    moving = None
    for d in ('d1', 'd2'):
        x = r[d]
        if not x.get('scored'):
            return dict(letter='waits on step 1', why=f'{cr[d]} is not scored')
        if x.get('moves_strength'):
            sp = x.get('specific_strength_draws')
            if sp is None:
                return dict(letter='waits on step 1', why=f'{cr[d]} moves strength; its draws are not all read')
            if sp:
                moving = d
                break
    if moving is not None:
        g = (step2 or {}).get(cr[moving]) or {}
        cls = g.get('cls')
        if cls is None:
            return dict(letter='waits on step 2', why=f'{cr[moving]} moves strength and is specific; step 2 not read')
        return dict(letter='a' if cls == 'holds' else 'b', why=f'{cr[moving]}: class {cls!r} on eight wirings',
                    dose=moving)
    first = next((d for d in ('d1', 'd2') if r[d].get('moves_strength')), 'd1')
    too = r[first].get('draws_too_strength')
    if too is None:
        return dict(letter='waits on step 1', why=f"{cr[first]}: 'the draws do it too' waits on its draws")
    if too:
        return dict(letter='c', why=f'the draws do it too on strength at {first}', dose=first)
    return dict(letter='d', why=("C reversed does not move strength under one APL at either dose, or lies beyond its "
                                 'draws by less than the bar'), dose=first)


def record_check(values: Mapping[str, Mapping[str, float]], recorded: Mapping[str, Mapping[str, float]],
                 tol: float = 1e-3) -> dict:
    """The arms of record through this score against their records (pure): per arm and key of RECORD_VALUE_KEYS the
    absolute difference; 'ok' when every one read is within `tol`, None while an arm of record is not scored."""
    rows, missing = [], []
    for a, rec in recorded.items():
        if a not in values:
            missing.append(a)
            continue
        for k in RECORD_VALUE_KEYS:
            if k in rec and k in values[a] and values[a][k] is not None:
                d = abs(float(values[a][k]) - float(rec[k]))
                rows.append(dict(arm=a, key=k, recorded=float(rec[k]), here=float(values[a][k]), abs_diff=d,
                                 within=bool(d <= tol)))
    ok = None if missing else bool(rows and all(r['within'] for r in rows))
    return dict(ok=ok, tol=tol, rows=rows, missing=missing,
                max_abs_diff=float(max((r['abs_diff'] for r in rows), default=float('nan'))))


def reading_of_record(arm: str, row: Mapping, recorded: Optional[Mapping]) -> dict:
    """One reading of record against the draws (pure): the arm, its control of record, the reading of record ('specific'
    against P, as recorded and as this score reads it again), and what it reads against the draws: 'stands' where the
    draws give the same answer on 'specific', 'turns' where they do not, 'waits' while undecided."""
    rec_sp = (recorded or {}).get('specific')
    here_sp = row.get('specific_record')
    draws_sp = row.get('specific_draws')
    of_record = rec_sp if rec_sp is not None else here_sp
    if draws_sp is None or of_record is None:
        verdict = 'waits'
    else:
        verdict = 'stands' if bool(draws_sp) == bool(of_record) else 'turns'
    return dict(arm=arm, control_of_record=CONTROL_OF_RECORD.get(arm), context=ARMS[arm].context,
                site=ARMS[arm].site, dose=ARMS[arm].dose, sign=ARMS[arm].sign,
                specific_of_record=rec_sp, specific_of_record_here=here_sp,
                specific_strength_draws=row.get('specific_strength_draws'),
                specific_coresponse_draws=row.get('specific_coresponse_draws'), specific_draws=draws_sp,
                draws_too_strength=row.get('draws_too_strength'),
                draws_too_coresponse=row.get('draws_too_coresponse'), verdict=verdict)


# ---------------------------------------------------------------------------
# the score's reading of the saved runs

def arms_with_reads(done: set) -> List[str]:
    """The arms with at least one E188 read done (`done`: the reads table's tags), in ARMS' order."""
    return [a for a in ARMS if any(t.startswith(f'{a}_') for t in done)]


def unloaded(done: set, vals: Mapping[str, Mapping[str, Mapping]], wirings: Optional[Sequence[str]] = None
             ) -> List[str]:
    """E188's megamat reads on T done (in `done`) that the score could not load (pure): per arm whose four T reads are
    done, the tags of the wirings its values lack."""
    T = list(wirings if wirings is not None else _wirings('T'))
    out = []
    for a in ARMS:
        tags = [f'{a}_{PANEL}_{w}' for w in T]
        if all(t in done for t in tags):
            got = vals.get(a) or {}
            out += [f'{a}_{PANEL}_{w}' for w in T if w not in got]
    return out


def load_variant_run(pt, claw_after: bool = False):
    """A read's run for E136's score functions: E188's own read where one is saved (the read folders made `fresh`
    first; None if read under another lock or with another spec), else for an arm of the screen or of E187 its saved
    read there (their own loaders, under their committed locks)."""
    from kcq import stage_readings as R
    a = ARMS[pt.arm]
    fresh(*read_dirs())
    try:
        run = R.load_step3_run(read_tag(pt.arm, pt.wiring, pt.panel), dirs=read_dirs())
    except (FileNotFoundError, ValueError):
        run = None
    if run is not None:
        lock = require_lock(check_git=False)
        info = run.info or {}
        if info.get('lock_sha256') not in _lock_chain(lock) or info.get('spec') != lock['arms'][pt.arm]:
            return None
        return run
    if a.source == 'E183':
        E183 = _e183()
        fresh(*E183.read_dirs())
        return E183.load_variant_run(pt, claw_after)
    if a.source == 'E187':
        E187 = _e187()
        return E187.load_variant_run(pt, claw_after)
    return None


def megamat_scores(F, names: Sequence[str], log=print) -> Tuple[dict, dict, dict, dict]:
    """Per name (registered with E136 by the caller) its megamat values on T against the held-out half: (vals per
    wiring, level (the mean over T), common (the wirings' mean views), co-response per wiring); names whose runs are
    not all there are left out."""
    from experiments import E136_stage_population_fit as F0
    E161, E183 = _e161(), _e183()
    stages = F0.LOSS_STAGES
    T = list(_wirings('T'))
    vals, level, common, co = {}, {}, {}, {}
    for name in names:
        sc = F.score_megamat(name, stages, 'held', T)
        if sc is None:
            continue
        vals[name] = F.megamat_values(sc, stages, T)
        common[name] = dict(stage=float(sc['stage_error']), **{s: float(sc[f'{s}_error']) for s in stages})
        level[name] = {k: float(np.mean([vals[name][w][k] for w in T])) for k in ('stage', *stages)}
        co[name] = {}
        for w in T:
            run = F.load_read(F.ReadPoint(name, PANEL, w, 'held'))
            c = E161.coresponse(run, E183.CO_READING, w)
            co[name][w] = dict(error=float(c['error']), matched_error=float(c['matched_error']), value=float(c['value']))
        log(f"E188 score {name}: megamat stage error {level[name]['stage']:.4f} (mean over T; of the wirings' mean "
            f"views {common[name]['stage']:.4f})")
    return vals, level, common, co


def base_name(arm: str) -> str:
    """The name an arm's change is read against: the family under one APL, its context's base in L0 or G, A1 for an
    arm at the fitted model."""
    from experiments import E136_stage_population_fit as F0
    a = ARMS[arm]
    if a.context in CONTEXTS:
        return f'{a.context}-base'
    return FITTED_BASE if a.base == FITTED_BASE else F0.FAMILY


def classes_on_t(names: Sequence[str], vals, level, common, co) -> Dict[str, dict]:
    """Per arm scored on T: the screen's classes against its base (E183's `strength_classes`, `co_classes`), the
    co-response's mean change, the reading of record against its control of record (E183's `specific_of`), and
    against the draws at its site and dose ('specific against the draws', 'the draws do it too' on both quantities, the
    near-tie)."""
    E183 = _e183()
    T = list(_wirings('T'))
    rows: Dict[str, dict] = {}
    for a in names:
        if a not in ARMS:
            continue
        spec = ARMS[a]
        b = base_name(a)
        r = dict(arm=a, context=spec.context, base=spec.base, profile=spec.profile, site=spec.site, dose=spec.dose,
                 sign=spec.sign, step=spec.step, role=spec.role, source=spec.source, base_name=b,
                 description=spec.description, scored=bool(a in level and b in level))
        if r['scored']:
            r.update(stage_error=level[a]['stage'], stage_error_base=level[b]['stage'],
                     stage_error_common=common[a]['stage'], stage_error_common_base=common[b]['stage'],
                     **{f'{st}_error': level[a][st] for st in level[a] if st != 'stage'},
                     **E183.strength_classes(vals[a], vals[b], level[a], level[b]), **E183.co_classes(co[a], co[b]))
            r['co_change'] = float(np.mean([co[a][w]['error'] - co[b][w]['error'] for w in T]))
        rows[a] = r
    for a, r in rows.items():
        if not r['scored']:
            continue
        ctl = CONTROL_OF_RECORD.get(a)
        if ctl and (rows.get(ctl) or {}).get('scored'):
            s = E183.specific_of(r, [rows[ctl]], co[a], [co[ctl]])
            r.update(specific_record=s['specific'], specific_record_strength=s['specific_strength'],
                     specific_record_coresponse=s['specific_coresponse'], control_of_record=ctl)
        if ARMS[a].profile in ('C',):
            ds = [d for d in draws_of(a) if (rows.get(d) or {}).get('scored')]
            n_total = n_draws_at(a)
            if n_total:
                r.update(specific_against_draws(r, [rows[d] for d in ds], co[a], [co[d] for d in ds], n_total,
                                                specific_of_n(a)), draws_read=';'.join(ds))
                r['draws_mean_d_stage'] = float(np.mean([rows[d]['d_stage'] for d in ds])) if ds else float('nan')
                r['draws_mean_co_change'] = float(np.mean([rows[d]['co_change'] for d in ds])) if ds else float('nan')
                r['draws_too_strength'] = draws_do_it_too(r['d_stage'], [rows[d]['d_stage'] for d in ds], n_total)
                r['draws_too_coresponse'] = draws_do_it_too(r['co_change'], [rows[d]['co_change'] for d in ds],
                                                            n_total)
                r['near_tie_strength'] = near_tie(r.get('specific_strength_draws'), r['draws_too_strength'])
                r['near_tie_coresponse'] = near_tie(r.get('specific_coresponse_draws'), r['draws_too_coresponse'])
    return rows


def write_gates(rows: Mapping[str, Mapping], lock: Mapping, log=print) -> dict:
    """gates.json: step 1b's gate (`gate_1b`) and step 2's choices and reads (`step2_choice`, `step2_reads`), each
    written once decided and never rewritten."""
    cur = _read_json(gates_path())
    out = dict(cur)
    stamp = dict(time=_now(), host=_host(), lock_sha256=lock['sha256'], **_commits())
    if '1b' not in out:
        g = gate_1b(rows.get(CR_ARMS['d1']))
        if g is not None:
            out['1b'] = dict(g, rule=STEPS['1b'], reads=[list(x) for x in planned_reads('1b', gates={'1b': g})],
                             **stamp)
            log(f"E188 gate 1b: {g['why']}")
    s2 = dict(out.get('2') or {})
    ch = step2_choice(rows)
    for key, c in ch.items():
        if c is None or key in s2:
            continue
        reads = []
        draw_arm = None
        if c['arm']:
            q = 'd_stage' if key == 'cr' else 'co_change'
            changes = {d: rows[d][q] for d in draws_of(c['arm']) if (rows.get(d) or {}).get('scored')}
            draw_arm = nearest_median(changes)
            reads = step2_reads(c['arm'], draw_arm, key == 'cr', _wirings('S'), _wirings('all'), _wirings('T'))
        s2[key] = dict(c, draw_nearest_median=draw_arm, reads=[list(x) for x in reads], rule=STEPS['2'], **stamp)
        log(f"E188 gate 2 ({key}): {c['why']}; {len(reads)} reads")
    if s2:
        out['2'] = s2
    if out != cur:
        _write_json(gates_path(), out)
    return out


def step2_classes(F, gates: Mapping, rows: Mapping[str, Mapping], log=print) -> Dict[str, dict]:
    """The gate's classes of step 2's arms once read: E139's class on the eight wirings against all the flies (E136's
    `classify` with E186's `bars`, as E161 and E186 read them), 'confirmed where megamat did not choose it' (S against
    half a), 'adds to the fitted model' (C reversed's A1 twin on T), the co-response at validation2's baseline somata
    (E161's `coresponse_classes`), the APL16 bands and the APL effect; per arm, None-filled while reads are missing."""
    from experiments import E136_stage_population_fit as F0
    from experiments import E139_normalization_ladder as E139
    from experiments import E186_apl_plasticity_rule as E186
    E161 = _e161()
    stages = tuple(F0.LOSS_STAGES)
    S, T, ALL = list(_wirings('S')), list(_wirings('T')), list(_wirings('all'))
    done = set(reads_table()['tag'].astype(str))
    out = {}
    for key, g in ((gates.get('2') or {}).items()):
        arm = g.get('arm')
        if not arm:
            continue
        need = [read_tag(x[0], x[2], x[1]) for x in g.get('reads') or []]
        missing = [t for t in need if t not in done]
        rec = dict(arm=arm, key=key, reads_missing=missing, complete=not missing, cls=None)
        if missing:
            out[arm] = rec
            continue
        ws_of = {F0.FAMILY: tuple(ALL), arm: tuple(ALL)}
        vals = E186.score_values(F, [F0.FAMILY, arm], ws_of, stages)
        lost = [k for k in F0.HOLDS_PANELS if len((vals['pv'].get(arm) or {}).get(k, {})) < len(ALL)]
        if arm not in vals['mega'] or lost:
            raise RuntimeError(f"{arm}: step 2's reads are done in the reads table but did not load (megamat on the "
                               f"eight wirings {'loaded' if arm in vals['mega'] else 'not loaded'}; panels short: "
                               f"{lost}); the NFS client may still hold a cached 'not found': run the score again later")
        bb = E186.bars(F, stages, vals)
        guard = dict(mega=vals['g_mega'], panels=vals['g_pv'], spreads=bb['g_spreads'])
        apl = pd.concat([F.apl16_rows(v).assign(name=v) for v in (F0.FAMILY, arm)], ignore_index=True)
        realism = {v: F.realism_of(apl[apl.name == v]) for v in (F0.FAMILY, arm)}
        c8 = F.classify(arm, stages, vals['mega'], vals['pv'], bb['spreads'], realism, {}, None, guard, wirings=ALL)
        rec.update(cls=c8['cls'], all_eight=c8, spreads=bb['spreads'])
        a_s = F.score_megamat(arm, stages, 'fit', S)
        f_s = F.score_megamat(F0.FAMILY, stages, 'fit', S)
        if a_s is not None and f_s is not None:
            ch = [a_s[f'stage_error_{w}'] - f_s[f'stage_error_{w}'] for w in S]
            m, se = float(np.mean(ch)), float(np.std(ch, ddof=1) / np.sqrt(len(ch)))
            rec['confirmed_on_S'] = dict(changes=dict(zip(S, ch)), change=m, se=se,
                                         confirmed=bool(m < -BAR_STAGE and -m > SE_TIMES * se))
        if key == 'cr':
            a1 = arm_name(FITTED_BASE, 'C', ARMS[arm].site, ARMS[arm].dose, ARMS[arm].sign)
            x = F.score_megamat(a1, stages, 'held', T)
            y = F.score_megamat(FITTED_BASE, stages, 'held', T)
            if x is not None and y is not None:
                ch = [x[f'stage_error_{w}'] - y[f'stage_error_{w}'] for w in T]
                v = float(np.mean([x[f'stage_error_{w}'] for w in T]))
                se = float(np.std(ch, ddof=1) / np.sqrt(len(ch)))
                rec['adds_to_the_fitted_model'] = dict(
                    value=v, a1_value=float(np.mean([y[f'stage_error_{w}'] for w in T])), changes=dict(zip(T, ch)),
                    se=se, fitted_model=FITTED_MODEL,
                    adds=bool(FITTED_MODEL - v > BAR_STAGE and FITTED_MODEL - v > SE_TIMES * se))
        co, status = E161.coresponse_table(F, [F0.FAMILY, arm], ws_of)
        rec['coresponse_status'] = status
        if len(co):
            cc = E161.coresponse_classes(co, arm, F0.FAMILY, wirings=ALL)
            rec['coresponse'] = cc
            rec['carries_to_validation2'] = (cc.get(V2_CO_READING) or {}).get('moves_toward')
        flags = {str(r.wiring): str(r.realism_flag) for r in apl[apl.name == arm].itertuples()
                 if isinstance(r.realism_flag, str) and r.realism_flag}
        rec['apl16'] = dict(flags=flags, rows=json.loads(apl[apl.name == arm].to_json(orient='records')))
        for w, fl in flags.items():
            log(f'Realism flag: {arm} on the APL16 input, {w}: {fl}')
        eff = {}
        for w in ALL:
            run = F.load_read(F.ReadPoint(arm, 'apl16', w, None))
            if run is not None:
                eff[w] = E139.apl_effect_parts(E139.run_outputs(run))
        rec['apl_effect'] = eff
        dm = g.get('draw_nearest_median')
        if dm:
            from experiments.E183_glomerulus_apl_screen import panel_errors
            pr = pd.concat([F.score_panels(n, wirings=T) for n in (F0.FAMILY, arm, dm)], ignore_index=True)
            fe, ae, de = (panel_errors(pr, n, wirings=T) for n in (F0.FAMILY, arm, dm))
            rec['draw_at_validation2'] = dict(draw=dm, change_arm=float(np.mean([ae[w] - fe[w] for w in T])),
                                              change_draw=float(np.mean([de[w] - fe[w] for w in T])))
        out[arm] = rec
    return out


def part_score(log=print) -> dict:
    """The score (no simulation): megamat on T against the held-out half for the family, the context bases, the arms
    of record, the controls of record and E188's reads (E136's `score_megamat`, E161's `coresponse`); `classes_on_t`;
    the arms of record against their records (`record_check`); the gates (gates.json, `write_gates`); step 2's classes
    once read (`step2_classes`); the readings of record against the draws (`reading_of_record`); the outcome
    (`outcome_letter`) with (e) to (i) beside. Refuses (nothing written) while a done read does not load. Writes
    score_arms.csv, score_record.csv and score.json."""
    from experiments import E136_stage_population_fit as F0
    E187 = _e187()
    lock = require_lock(check_git=False)
    done = set(reads_table()['tag'].astype(str))
    mine = arms_with_reads(done)
    names = [F0.FAMILY, *[f'{c}-base' for c in CONTEXTS], *RECORD, *CONTROLS_OF_RECORD,
             *[a for a in mine if a not in RECORD]]
    if any(ARMS[a].base == FITTED_BASE for a in mine):
        names.insert(1, FITTED_BASE)
    with _family_module() as F, F.paths(out=out_dir()):
        loaders = {**{f'{c}-base': E187.load_base_run for c in CONTEXTS},
                   **{a: load_variant_run for a in ARMS if a in names or a in mine}}
        for n, f in loaders.items():
            F.register_variant(n, f)
        try:
            vals, level, common, co = megamat_scores(F, names, log)
            miss = unloaded(done, vals)
            if miss:
                raise RuntimeError(f"{len(miss)} reads done in the reads table did not load: {miss[:8]}; the NFS client "
                                   f"may still hold a cached 'not found' for them (atlas mounts the shared directory "
                                   f"with acdirmax=1800 s), or a run file is missing: run the score again later, nothing "
                                   f"written")
            rows = classes_on_t([a for a in ARMS], vals, level, common, co)
            recorded = (lock.get('record') or {}).get('values') or {}
            here = {a: {k: rows[a].get(k) for k in RECORD_VALUE_KEYS} for a in recorded if rows.get(a, {}).get('scored')}
            rc = record_check(here, recorded, float((lock.get('record') or {}).get('tolerance', 1e-3)))
            gates = write_gates(rows, lock, log)
            s2 = step2_classes(F, gates, rows, log)
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)
    idf = identity_state(lock)
    letter = outcome_letter(idf == 'failed', rc['ok'], rows, s2)
    readings = [reading_of_record(a, rows.get(a) or {}, recorded.get(a)) for a in CONTROL_OF_RECORD]
    ck = {d: rows.get(a) or {} for d, a in CK_ARMS.items()}
    beside = dict(
        e=dict(specific_coresponse_draws={d: r.get('specific_coresponse_draws') for d, r in ck.items()},
               turns=(True if any(r.get('specific_coresponse_draws') is True for r in ck.values()) else
                      False if all(r.get('specific_coresponse_draws') is False for r in ck.values()) else None)),
        f={a: r.get('carries_to_validation2') for a, r in s2.items()},
        g={k: (rows.get('F-C-aplbouton-d1') or {}).get(k) for k in
           ('d_stage', 'draws_mean_d_stage', 'draws_too_strength', 'specific_strength_draws', 'co_change',
            'draws_too_coresponse', 'specific_coresponse_draws')},
        h={a: {k: (rows.get(a) or {}).get(k) for k in ('specific_strength_draws', 'specific_coresponse_draws',
                                                        'specific_draws', 'draws_too_strength', 'n_draws_read')}
           for a in ('L0-Cr-kcapl-d1', 'G-Cr-kcapl-d1')},
        i=readings)
    _write_csv(pd.DataFrame(list(rows.values())), 'score_arms.csv')
    _write_csv(pd.DataFrame(readings), 'score_record.csv')
    res = dict(lock_sha256=lock['sha256'], time=_now(), host=_host(), classes=CLASSES, outcomes=OUTCOMES,
               identity=idf, record_check=rc, outcome=letter, beside=beside, gates=gates, step2=s2, level=level,
               common=common, values=vals, coresponse=co, arms=rows, **_commits())
    _write_json(out_dir() / 'score.json', res)
    show = [c for c in ('arm', 'scored', 'stage_error', 'd_stage', 'se', 'co_error', 'co_change', 'moves_strength',
                        'moves_coresponse', 'costs', 'specific_record', 'specific_strength_draws',
                        'specific_coresponse_draws', 'draws_too_strength', 'draws_too_coresponse', 'n_draws_read')]
    df = pd.DataFrame([{k: r.get(k) for k in show} for r in rows.values() if r.get('scored')])
    log(df.to_string(index=False) if len(df) else 'E188: nothing scored')
    log(f"E188 record check: ok {rc['ok']} (largest difference {rc['max_abs_diff']:.2e}; missing {rc['missing']})")
    log(f"E188 outcome: {letter['letter']} ({letter.get('why', '')})")
    return res


# ---------------------------------------------------------------------------
# step 0 (no simulation)

def claws_tables(wirings: Sequence[str]) -> Tuple[Dict[str, pd.DataFrame], dict]:
    """Per wiring each KC's claws per glomerulus: E183 step 0's cache (outputs/E183.../step0_cache/<w>_claws.parquet,
    made from the family's saved megamat runs) where present, else from the saved run's claw metadata (E171's
    `base_run`, E183 step 0's `claws_per_glomerulus`); with a record of the source."""
    S0 = _step0()
    out, rec = {}, {}
    for w in wirings:
        p = H.outputs_dir(_e183().EXPERIMENT) / 'step0_cache' / f'{w}_claws.parquet'
        if p.exists():
            out[w] = pd.read_parquet(p)
            rec[w] = dict(source=str(p), sha256=_sha256_file(p))
            continue
        run = _e171().base_run(BASE, PANEL, w)
        out[w] = S0.claws_per_glomerulus(np.asarray(run.meta['kc_of_claw']),
                                         np.asarray(run.meta['claw_glomerulus']).astype(str))
        rec[w] = dict(source=f'saved run {run.tag}')
    return out, rec


def synapse_table(c: pd.Series, driven: Sequence[str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """C against APL's counted synapses with the claws by glomerulus (no simulation): per calyx of SYNAPSE_CALYCES
    (E130's `step0_wiring_only` and `apl_counts`: olfsysm's `connectome_APL_weights` on Pratyush's tables) each
    glomerulus's claws and its mean APL->claw and claw->APL synapses per claw; C's Pearson r and Spearman rho with each
    over `driven`. Returns (per glomerulus, the correlations)."""
    from experiments import E130_malecns_family as E130
    from experiments import E75_glomerulus_apl_profile as E75
    g = list(driven)
    per, corr = [], []
    for cal in SYNAPSE_CALYCES:
        W = E130.step0_wiring_only(cal)
        a = E130.apl_counts(cal, W)
        cg = E75.claw_glomeruli(W).astype(str).to_numpy()
        df = pd.DataFrame({'glomerulus': cg, 'apl_kc': a['apl_kc'].to_numpy(dtype=float),
                           'kc_apl': a['kc_apl'].to_numpy(dtype=float)})
        agg = df.groupby('glomerulus').agg(n_claws=('apl_kc', 'size'), apl_claw_per_claw=('apl_kc', 'mean'),
                                           claw_apl_per_claw=('kc_apl', 'mean')).reindex(g)
        agg['C'] = c.reindex(g).fillna(0.0).to_numpy()
        per.append(agg.reset_index().assign(calyx=cal))
        for col, what in (('apl_claw_per_claw', 'APL->claw'), ('claw_apl_per_claw', 'claw->APL')):
            ok = agg[col].notna()
            x, y = agg.loc[ok, 'C'], agg.loc[ok, col]
            corr.append(dict(calyx=cal, direction=what, n_glomeruli=int(ok.sum()),
                             pearson=float(np.corrcoef(x, y)[0, 1]), spearman=float(H.spearman(x, y))))
    return pd.concat(per, ignore_index=True), pd.DataFrame(corr)


def part_step0(record: bool = True, log=print) -> dict:
    """Step 0 (no simulation): the draws by the rule (every seed tried; draws.json and the files profiles/P1..P5.csv);
    for P and each draw its correlation with C, fixed points, where C's four positive gains land and whether C's three
    largest stay (step0_draws.csv); the per-KC log factors' correlation with C's on each wiring (step0_kc.csv); the
    count over uniform draws (in step0.json); C against the counted APL<->claw synapses by glomerulus
    (step0_synapses.csv, step0_synapse_corr.csv); with `record`, the arms of record through the score against their
    records (step0_record.csv; needs only saved reads)."""
    t0 = time.time()
    c, driven, prec = e183_profiles_record()
    E183 = _e183()
    draws, tried = draw_rule(c, driven)
    files = write_draws(draws, list(E183.load_profile('C').index))
    p_rec = E183.load_profile('P')
    seeds = {n: next(t['seed'] for t in tried if t['name'] == n) for n in draws}
    rows = [dict(profile='P', **draw_record(c, p_rec, driven, SEED_OF_RECORD))]
    rows += [dict(profile=n, **draw_record(c, p, driven, seeds[n])) for n, p in draws.items()]
    dr = pd.DataFrame(rows)
    _write_csv(dr, 'step0_draws.csv')
    log(dr[['profile', 'seed', 'r', 'n_fixed', 'n_keep_value', 'top_kept', 'n_top_on_top']].to_string(index=False))
    claws, crec = claws_tables(_wirings('all'))
    kc = kc_correlations(claws, {'C': c, 'P': p_rec, **draws})
    _write_csv(kc, 'step0_kc.csv')
    kc_t = kc[kc.wiring.isin(_wirings('T'))].pivot(index='profile', columns='wiring', values='r')
    log(kc_t.round(3).to_string())
    uni = uniform_counts(c, driven, pearson_over(c, p_rec, driven))
    log(f"uniform draws: {uni['n_at_or_above_ref']} of {uni['n']} at or above P's r {uni['r_ref']:.3f}; inside +-0.25 "
        f"{uni['share_inside_band']:.3f}; C's three largest kept {uni['n_top_kept']} ({uni['share_top_kept']:.2e}; "
        f"exactly 1 in {uni['top_kept_one_in']:.0f})")
    syn, syn_c = synapse_table(c, driven)
    _write_csv(syn, 'step0_synapses.csv')
    _write_csv(syn_c, 'step0_synapse_corr.csv')
    log(syn_c.to_string(index=False))
    out = dict(experiment=EXPERIMENT, part='step 0 (no simulation)', host=_host(), time=_now(), profiles=prec,
               driven=driven, rule=dict(first_seed=FIRST_SEED, band=DRAW_BAND, names=list(DRAWS)), tried=tried,
               files=files, draws=json.loads(dr.to_json(orient='records')), kc_claws=crec,
               kc_correlation_T=json.loads(kc_t.to_json()),
               kc_correlation_T_mean=kc[kc.wiring.isin(_wirings('T'))].groupby('profile')['r'].mean().to_dict(),
               uniform=uni, synapse_corr=json.loads(syn_c.to_json(orient='records')), **_commits())
    _write_json(out_dir() / 'draws.json', dict(rule=out['rule'], driven=driven, tried=tried, files=files,
                                               profiles=prec))
    if record:
        out['record_check'] = step0_record_check(log)
    out['seconds'] = round(time.time() - t0, 1)
    _write_json(out_dir() / 'step0.json', out)
    return out


def step0_record_check(log=print) -> dict:
    """The arms of record (and the controls of record) through this score's reading of their saved reads, against the
    values their experiments' score_arms.csv hold (`record_check`); step0_record.csv. No simulation."""
    from experiments import E136_stage_population_fit as F0
    E187 = _e187()
    names = [F0.FAMILY, *[f'{c}-base' for c in CONTEXTS], *RECORD, *CONTROLS_OF_RECORD]
    with _family_module() as F, F.paths(out=out_dir()):
        loaders = {**{f'{c}-base': E187.load_base_run for c in CONTEXTS},
                   **{a: load_variant_run_of_record for a in (*RECORD, *CONTROLS_OF_RECORD)}}
        for n, f in loaders.items():
            F.register_variant(n, f)
        try:
            vals, level, common, co = megamat_scores(F, names, log)
        finally:
            for n in loaders:
                F.VARIANT_LOADERS.pop(n, None)
    rows = classes_on_t(list(RECORD) + list(CONTROLS_OF_RECORD), vals, level, common, co)
    recorded = recorded_values()
    here = {a: {k: rows[a].get(k) for k in RECORD_VALUE_KEYS} for a in recorded if rows.get(a, {}).get('scored')}
    rc = record_check(here, recorded)
    _write_csv(pd.DataFrame(rc['rows']), 'step0_record.csv')
    log(f"E188 step 0, the arms of record through the score: ok {rc['ok']}, largest difference "
        f"{rc['max_abs_diff']:.2e}, missing {rc['missing']}")
    return dict(rc, specific_of_record_here={a: rows[a].get('specific_record') for a in CONTROL_OF_RECORD
                                             if a in rows})


def load_variant_run_of_record(pt, claw_after: bool = False):
    """An arm of record's or a control of record's saved read through its own experiment's loader (no E188 lock
    needed: step 0 runs before it)."""
    a = ARMS[pt.arm]
    if a.source == 'E183':
        E183 = _e183()
        fresh(*E183.read_dirs())
        return E183.load_variant_run(pt, claw_after)
    if a.source == 'E187':
        return _e187().load_variant_run(pt, claw_after)
    return None


# ---------------------------------------------------------------------------
# the model-output archive's table

VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    'n_units', 'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'wKCKC_scale',
    'off_fixed_thr', 'off_wAPLKC_scale', 'off_wKCAPL_scale', 'off_wAPLPN_scale', 'off_wPNAPL_scale', 'off_wKCKC_scale',
    'rate_on', 'rate_off', 'max_count_on', 'max_count_off', 'target_on', 'target_off', 'thr_factor', 'apl_factor',
    'at_bound_thr', 'at_bound_apl', 'hold_n_sims', 'multipliers', 'factor_min', 'factor_max', 'input_sha256')
CONTEXT_WORDS: Dict[str, str] = {
    ONE: "under the single APL (E183's path)",
    'L0': ("in L0, APL as the 529 units of Pratyush's segmentation of the hemibrain's APL arbor, uncoupled (E187's L0, "
           "E162's U0)"),
    'G': ("in G, APL as one unit per glomerulus, each driven by and inhibiting its own glomerulus's boutons and claws "
          "(E187's G, E185's own channel at beta 1)"),
}


def read_step(arm: str, panel: str, wiring: str) -> str:
    """The step a read was made in: '2' for a panel other than megamat or megamat off T (step 2's reads, of an arm of
    record or of the draw nearest the draws' median), else the arm's own step ('1' or '1b')."""
    if panel != PANEL or wiring not in _wirings('T'):
        return '2'
    return ARMS[arm].step


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json) with its arm (context, profile, site, dose, sign; a draw's seed and its file's sha256), the
    step it was read in (`read_step`), its base, panel and wiring, the hold's form, the family's saved run it started
    from, and VARIANT_READ_COLUMNS from the tag's row of the reads. A run with no row in the reads is refused (no
    simulation)."""
    arch = Path(arch) if arch is not None else archive_dir()
    fresh(arch / 'read')
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    seeds = {str(t['name']): int(t['seed']) for t in (_read_json(out_dir() / 'draws.json').get('tried') or [])
             if t.get('kept')}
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
        r = dict(tag=tag, variant=tag, arm=arm, context=spec.context, step=read_step(arm, panel, wiring),
                 role=spec.role, profile=spec.profile, site=spec.site, dose=spec.dose, sign=spec.sign,
                 seed=seeds.get(spec.profile), profile_sha256=prof_sha.get(spec.profile), base=spec.base,
                 panel=panel, wiring=wiring, hold_form=d.get('hold_form'), start_run=d.get('start_run'),
                 subdir='read', model=d.get('model'), reading=d.get('reading', 'read'))
        drawn = (f"; {spec.profile} is C's values permuted among the 36 driven glomeruli, seed {r['seed']}"
                 if spec.profile in DRAWS else '')
        r['kind_words'] = (f"{arm} ({spec.description}{drawn}): {CONTEXT_WORDS[spec.context]}, on the {panel} input, "
                           f"wiring {wiring}, from the family's saved run {r['start_run']}, both response counts "
                           f"held at its own ({r['hold_form']}'s hold)")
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


WRITEUP_APL16 = 'writeup_apl16.csv'
WRITEUP_APL_EFFECT = 'writeup_apl_effect.csv'


def writeup_tables(F, arms: Sequence[str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """The family's and `arms`' APL16 reads on E136's eight wirings, from saved runs (no simulation), laid out as E186's
    score_apl16.csv and score_apl_effect.csv: E136's `apl16_rows` with a `name` column (the frame that `step2_classes`
    builds and does not save), and E139's `apl_effect_parts` per name and wiring (`name`, `wiring`, its parts). `F` is
    E136's module with `arms` registered."""
    from experiments import E136_stage_population_fit as F0
    from experiments import E139_normalization_ladder as E139
    names = [F0.FAMILY, *arms]
    apl = pd.concat([F.apl16_rows(v).assign(name=v) for v in names], ignore_index=True)
    eff = []
    for v in names:
        for w in _wirings('all'):
            run = F.load_read(F.ReadPoint(v, 'apl16', w, None))
            if run is not None:
                eff.append(dict(name=v, wiring=w, **E139.apl_effect_parts(E139.run_outputs(run))))
    return apl, pd.DataFrame(eff)


def write_writeup(log=print) -> Dict[str, Path]:
    """writeup_apl16.csv and writeup_apl_effect.csv in out_dir(), for the write-up and the pages (no simulation): the
    APL16 rows with the bands and the APL effect of the family and of each arm that step 2 read in full (score.json's
    `step2`), on the eight wirings (`writeup_tables`). score.json, the score of record, is read and not written again.
    Refuses (nothing written) while a name's eight APL16 reads do not all load."""
    from experiments import E136_stage_population_fit as F0
    sc = _read_json(out_dir() / 'score.json')
    arms = [a for a, r in (sc.get('step2') or {}).items() if (r or {}).get('complete')]
    if not arms:
        raise FileNotFoundError('score.json has no step 2 arm read in full: run --part score first')
    with _family_module() as F, F.paths(out=out_dir()):
        for a in arms:
            F.register_variant(a, load_variant_run)
        try:
            apl, eff = writeup_tables(F, arms)
        finally:
            for a in arms:
                F.VARIANT_LOADERS.pop(a, None)
    n = len(_wirings('all'))
    for df, what in ((apl, 'APL16 rows'), (eff, 'APL effect')):
        got = df.groupby('name').size().to_dict() if len(df) else {}
        short = {v: int(got.get(v, 0)) for v in (F0.FAMILY, *arms) if got.get(v, 0) != n}
        if short:
            raise RuntimeError(f"{what}: not {n} wirings loaded for {short}; the NFS client may still hold a cached "
                               f"'not found': run it again later, nothing written")
    out = dict(apl16=_write_csv(apl, WRITEUP_APL16), apl_effect=_write_csv(eff, WRITEUP_APL_EFFECT))
    log(f"E188 write-up tables: {', '.join(p.name for p in out.values())} ({F0.FAMILY} and {', '.join(arms)} on {n} "
        f"wirings)")
    return out


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('step0', 'lock', 'identity', 'read', 'score', 'list', 'variants', 'writeup'))
    ap.add_argument('--step', default='1', choices=('1', '1b', '2'), help='--part read: the step')
    ap.add_argument('--arms', nargs='*', default=None, help="--part read: a subset of the step's arms")
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--no-record', action='store_true', help='--part step0: without the arms of record through the score')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'--part read: exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'step0':
        part_step0(record=not a.no_record)
    elif a.part == 'lock':
        write_lock()
        print(f'{LOCK_COPY.name}: sha256 {_sha256_file(LOCK_COPY)} (commit it before any read)', flush=True)
    elif a.part == 'identity':
        rec = part_identity()
        if not rec.get('exact'):
            raise SystemExit(f"part I on {IDENTITY_WIRING} is not exact: {rec.get('differ')} {rec.get('error', '')}")
    elif a.part == 'read':
        if not a.lane:
            raise SystemExit('--lane is required')
        part_read(a.lane, a.step, a.arms or None, a.reverse, a.reclaim, a.max_rss_gb or None)
    elif a.part == 'list':
        part_list()
    elif a.part == 'variants':
        print(f'E188 variants.csv: {len(write_variants())} runs', flush=True)
    elif a.part == 'writeup':
        write_writeup()
    else:
        part_score()


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E157 steps 3, 4 and 5 (viki's part; experiment_priorities.md, E157, design steps 4, 5 and 6; planned by a Fable
subagent, claude-fable-5-2, spawned from viki 2026-11-29 23:04; viki's parts claimed 2026-11-29 23:17): the settings'
own rungs, the imposed arms with no APL beside, and the counting's and the reading's parts as leads. No simulation, no
fit, no gate adopted: saved runs are read again at the PN stage (never run). On the pattern of sharing every class is a
description.

It builds on disco's module, experiments/E157_bouton_step_like_for_like.py (M: the tables, the counts, the two readings
of a table, the rungs, the rise's parts, the yardsticks, the folders and the lock), on E156's step 6
(experiments/E156_own_steps.py, O6: a setting's saved runs, its no-APL run and E148's reading of a run), on E155's steps
4 and 5 (experiments/E155_own_change.py, O: the imposed arms and E142's runs read again) and on E155's module (E: the
step, the settings' saved parts, the split by term), and copies none of them.

The readings the entry leaves open for these steps are constants (READINGS, with the basis of each in READING_BASIS;
CHOICES) that refuse until set, as E156's step 6 did: each part checks its own before anything is read. Readings A to E
of notes/E157_rulings.md (viki's planner, 2026-11-29 23:26), which disco's lock (1a34d92) records, are followed here:
each fly's own table on all its glomeruli (M.FLY_GLOMERULI 'all'), the dF/F tables at rungs 3 and 4 only, and the
lock's DEFINITIONS 'layout': at rungs 2 and 4 a table's boutons in the hemibrain-first wiring's own order
(M.bouton_glomeruli()), a setting's own table in its run's meta['bouton_glomerulus'] order, rung 3 in the layout rung 4
has with every count at one, and two countings compared in one layout (a Series of counts laid out in the wiring's
order, as M.bouton_reading_views lays it out; a guard checks that the hemibrain's counts as a Series read as the
wiring's own boutons).

Step 3, the settings' own rungs (`part_step3`). For the eleven (E155's lock), on each T wiring, the setting's own table
is its saved PN changes (the PN window mean minus its settled pre-odor mean, glomeruli x megamat's 17 odors):
- rung 1: E156's "own dendrites", the dendrite reading as E148 reads a run (E134's default: the glomeruli every dendrite
  fly holds, the curve set on the table's pooled values against the dendrite flies, their noise and criterion, the
  wiring's seed index);
- rung 2: the same table counted by the run's own boutons (in its order), by the dendrite reading, under READINGS
  'setting_rung2' (CHOICES: 'counted', the reading applied whole to the counted units; 'repeated', rung 1's population
  with its units repeated); both go in the table;
- rung 3: the table counted once, by the bouton reading (M.bouton_reading_views, the wiring's seed index, the run's
  layout);
- rung 4: E156's "no-APL boutons", the table on the run's own boutons in their order, by the bouton reading;
- per term, on the mean view over T: the four rungs, the rise (rung 4 minus rung 1, the rise before APL), its counting's
  and reading's parts (M.rise_parts, both orders beside) and the rise class (M.rise_class; no class where the rise is
  within the setting's spread, rise <= spread, so a fall too); the spread E156's ruled one (the SD over T of the
  setting's boutons' term as scored), the SD over T of each wiring's own rise beside; the mean table's rise (its rungs
  through M.mean_table_ladder, T's seed indices) beside, and the class "the reading's alone" (the rise exceeds the mean
  table's by no more than the spread) or "the model's as well" (by more), withheld under READINGS 'alone_withheld';
- (g), per clause as the lock's OUTCOME_RULE records a letter with two (G_CLAUSES: g_a1, A1's rise is the reading's
  alone on strength; g_family, the family's is the model's as well), each 'holds', 'does not hold' or 'not read';
- guards (a setting whose guard fails keeps no class; S keeps none): the run's boutons per glomerulus are the
  hemibrain's and lie in the table's order (the wiring's own layout); rung 1 per wiring equals E148's saved views at the
  dendrites; rung 4 per wiring equals E156's no-APL boutons read E156's way (O6.no_apl_run through E148's reading); for
  E156's four step-6 settings, rungs 1 and 4 per wiring equal E156's step6_bouton_parts_wirings.csv. A run not saved is
  left out and named.

Step 4, beside: the imposed arms with no APL (`part_step4`). For E155's arms with the dendrites right (STEP4_ARMS:
E135's imposed arm in noise units and in dF/F, E142's arm on A1's own PN stage) and, beside, E142's other two saved
imposed arms on every wiring (STEP4_BESIDE): per T wiring the arm's PN changes on its own boutons by the bouton reading
(its no-APL boutons), against rung 4 of the mean table in the arm's units at the same seed index (the identity,
ARM_IDENTITY), and its boutons as scored (E148's saved views; E142's arms read again as E155 read them); APL's part (the
boutons' term minus the no-APL boutons' term, on the mean views over T) against the arm's spread (the SD over T of its
boutons' term). (i): APL's part within the spread for the arms that decide (I_ARMS, E155's 'right' arms in noise units),
under READINGS 'arm_identity', 'i_within' and 'i_terms'. The arms' permuted controls and E142's arms saved on one wiring
are not read (NOT_READ_ARMS).

Step 5, beside, as leads (rule 4) (`part_step5`). On each fly's own tables (the mean of the flies' views at every rung)
and on the mean table, in noise units: the counting's part with each glomerulus counted once in turn; with E142's 1000
permuted counts (E142's permutations of the hemibrain's counts among the dendrite flies' 29 glomeruli, its seed); with
the male CNS's two calyces' counts (E142's counts.csv); and the reading's part with the curve, the noise and the
criterion each taken alone and each left out (READING_VARIANTS). Every comparison of countings is read under both
layouts (LAYOUTS: 'one_layout', every counting in the wiring's glomerulus order with the added noise; 'no_noise', the
bouton reading without the added noise on both sides); (h), the hemibrain's counting's part inside the middle 0.9 of the
permuted counts', is read on the table set READINGS 'h_table' (each fly's own), under the layout 'h_layout' (one
layout with the added noise), on the terms 'h_terms' (both: one letter where it holds on both, each term beside).
Global guards stop the step (RuntimeError) before anything is written: this module's reading of a table with every part
of the bouton reading on (and with the noise off) equals M.bouton_reading_views; the hemibrain's counts as a Series read
as the wiring's own boutons in their order (one layout); E142's counts.csv holds the hemibrain's counts of
M.bouton_counts(); every fly glomerulus is among E142's 29; M.FLY_GLOMERULI is the ruled 'all'; the hemibrain's rungs
here equal disco's ladders (M.flies_ladders, M.mean_table_ladder).

Outputs (in <shared>/results/E157_bouton_step_like_for_like/, each table with a `key` column of ASCII row names):
step3_setting_rungs.csv, step3_setting_rungs_wirings.csv, step3_guard_*.csv, step3.json; step4_arms.csv,
step4_arms_wirings.csv, step4_guard_*.csv, step4.json; step5_one_glomerulus.csv, step5_permuted.csv,
step5_permuted_summary.csv, step5_male_cns.csv, step5_reading_parts.csv, step5.json; provenance_step3.json, ...
`score_steps_3_5(lock)` reads them back ('outcomes': the clauses of (g) that hold, and (h) and (i) where they apply;
'clauses': (g)'s two, each 'holds', 'does not hold' or 'not read').

Usage (from the repository root, with -m; after disco's lock and step 0, with every READINGS of the part set):
    ./venv/bin/python -u -m experiments.E157_bouton_rungs --part step3                 # minutes
    ./venv/bin/python -u -m experiments.E157_bouton_rungs --part step4                 # minutes
    OMP_NUM_THREADS=1 ./venv/bin/python -u -m experiments.E157_bouton_rungs --part step5 --jobs 8   # about 5 min
"""
from __future__ import annotations

import argparse
import json
import os
import socket
import time
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E155_no_step_by_term as E
from experiments import E155_own_change as O
from experiments import E156_own_steps as O6
from experiments import E156_yardstick_like_for_like as L
from experiments import E157_bouton_step_like_for_like as M
from kcq import harness as H

SCRIPT = 'experiments/E157_bouton_rungs.py'
STEP = M.STEP
T_WIRINGS: Tuple[str, ...] = tuple(M.T_WIRINGS)
CLASS_TERMS: Tuple[str, ...] = tuple(M.CLASS_TERMS)
TERMS: Tuple[str, ...] = CLASS_TERMS + ('level',)
RUNGS: Tuple[int, ...] = tuple(M.RUNGS)
IDENTITY_TOL, PROBE_TOL = L.IDENTITY_TOL, L.PROBE_TOL
VIEW_TOL = 1e-12                 # this module's reading against the stub's (the same arithmetic)
DENDRITE_ON = ('pn_dendrite', 'megamat', 'on')
FAMILY, A1 = 'family', 'E136:A1'
ELEVEN: Tuple[str, ...] = tuple(E.ELEVEN)                 # E155's lock's 'eleven'
NO_CLASS_BAND: Tuple[str, ...] = tuple(E.NO_CLASS_BAND)   # S keeps no class
STEP6_SETTINGS: Tuple[str, ...] = tuple(O6.STEP6_SETTINGS)  # E156's step-6 four, whose per-wiring terms are saved
READING_ALONE, MODELS_AS_WELL = "the reading's alone", "the model's as well"
WITHIN_SPREAD = "no class (the rise is within the setting's spread over T)"
A_FALL = 'no class (a fall)'
G_WANT: Dict[str, str] = {A1: READING_ALONE, FAMILY: MODELS_AS_WELL}
G_CLAUSES: Dict[str, str] = {'g_a1': A1, 'g_family': FAMILY}
G_TERM = 'strength'
HOLDS, DOES_NOT_HOLD, NOT_READ = 'holds', 'does not hold', 'not read'
G_RULE = ("(g) per clause on strength, as the lock's OUTCOME_RULE records a letter with two: g_a1 holds where A1's "
          "rise before APL is classed the reading's alone, g_family where the family's is classed the model's as well; "
          "a clause does not hold where its setting is classed the other way, and is not read where it keeps no class; "
          "the score lists the clauses that hold, never a bare (g)")

# step 4: the arms (E155's ARMS5: those with the dendrites right; the noise-unit two decide (i), as E155's (h))
STEP4_ARMS: Tuple[str, ...] = tuple(a.name for a in O.ARMS5 if a.kind == 'right')
I_ARMS: Tuple[str, ...] = tuple(O.H_ARMS)
STEP4_BESIDE: Tuple[str, ...] = ('E142:imposed_a1', 'E142:imposed_aplpn')
NOT_READ_ARMS: Dict[str, str] = {
    **{a.name: 'a permuted control: its PN stage is not the mean table (no identity with its rung 4)'
       for a in O.ARMS5 if a.kind == 'control'},
    'E142:imposed_a1_glom_perm': 'saved on one wiring only', 'E142:imposed_a1_odor_perm': 'saved on one wiring only',
    'E142:imposed_aplpn_none': 'saved on one wiring only (APL->bouton at none could not be held, E142)',
    'E142:imposed_kckc': 'not saved', 'E142:imposed_kckc_aplpn_none': 'not saved'}
ARM_UNITS: Dict[str, str] = {'E135:imposed_dff': 'dff'}
I_RULE = ("(i) applies where APL's part (the boutons' term minus the no-APL boutons' term, on the mean views over T) "
          "is within the arm's spread (the SD over T of its boutons' term) for every arm of I_ARMS on every term of "
          "READINGS 'i_terms', 'within' as READINGS 'i_within' reads it; False where one is outside, whatever the "
          "others; None ('not read') where none is outside and one or more keep no class (an arm not read on every T "
          "wiring, a guard failed, or its identity failed where READINGS 'arm_identity' withholds)")

# step 5
LAYOUTS: Tuple[str, ...] = ('one_layout', 'no_noise')
TABLE_SETS: Tuple[str, ...] = ('fly_own', 'mean_table')
H_MIDDLE = 0.9                   # (h): inside the middle 0.9 of the permuted counts' parts
MALE_CALYCES: Tuple[str, ...] = ('malecns-left', 'malecns-right')
E142_EXPERIMENT = 'E142_dendrite_bouton_step'
READING_VARIANTS: Dict[str, Dict[str, object]] = {
    'full': dict(curve=True, noise=True, criterion='bouton'),
    'subset_only': dict(curve=False, noise=False, criterion='dendrite'),
    'curve_alone': dict(curve=True, noise=False, criterion='dendrite'),
    'noise_alone': dict(curve=False, noise=True, criterion='dendrite'),
    'criterion_alone': dict(curve=False, noise=False, criterion='bouton'),
    'without_curve': dict(curve=False, noise=True, criterion='bouton'),
    'without_noise': dict(curve=True, noise=False, criterion='bouton'),
    'without_criterion': dict(curve=True, noise=True, criterion='dendrite'),
}
H_RULE = ("(h) applies where the hemibrain's counting's part lies inside the middle 0.9 of the counting's parts under "
          "E142's 1000 permuted counts (from the 5th to the 95th percentile), on the table set READINGS 'h_table', "
          "under the layout READINGS 'h_layout', on every term of READINGS 'h_terms'; False where it lies outside on "
          "one")

# ---------------------------------------------------------------------------
# the readings that wait on a ruling (viki's code subagent, claude-opus-5-5, 2026-11-29; not decided in code)

CHOICES: Dict[str, Dict[str, str]] = {
    'setting_rung2': {
        'counted': "the dendrite reading applied whole to the setting's table counted by its boutons: the glomeruli "
                   "every dendrite fly holds, each repeated by the run's boutons (the wiring's order), the curve set "
                   "on the counted units' own pooled values against the dendrite flies, their noise drawn for each "
                   "counted unit, their criterion (as rung 4 applies the bouton reading to the counted boutons, E156's "
                   "ruled 'own')",
        'repeated': "rung 1's population as read (one curve on the glomeruli counted once, one noise draw per "
                    "glomerulus) with its units repeated by the run's boutons, as a recorded table's rung 2 repeats "
                    "each recorded row with the noise it holds"},
    'alone_withheld': {
        'fall': "'the reading's alone' / 'the model's as well' withheld only where the setting's rise is a fall "
                "(rise <= 0; the spread's 'a fall keeps no class')",
        'spread': "withheld where the setting's rise is within its spread (rise <= spread, the rise classes' rule, so "
                  "a fall too)"},
    'arm_identity': {
        'views': "an arm's no-APL boutons equal rung 4 of the mean table entry by entry within 1e-9 on every T wiring "
                 "(the arms' PN changes on the 28 are the mean table rank for rank on the model's own rates, clipped, "
                 "so the quantile curve's knots alone can break it); an arm that fails keeps no class in (i)",
        'terms': "the identity on the terms of the mean views over T within 5e-4 (E155's PROBE_TOL); an arm that "
                 "fails keeps no class in (i)",
        'beside': "the identity's differences are reported and decide nothing: (i) is read on every arm read on every "
                  "T wiring"},
    'i_within': {
        'abs': "within the arm's spread: |APL's part| <= spread",
        'signed': "within the arm's spread: APL's part <= spread (E156's ruled reading of a rise 'within the spread', "
                  "so that APL bringing the boutons nearer is within)"},
    'i_terms': {'both': '(i) read on the pattern and on strength (the pattern a description)',
                'strength': '(i) read on strength, the term that gates; the pattern beside'},
    'h_table': {'fly_own': "(h) read on each fly's own tables (the mean of the flies' views at every rung), as (a) to "
                           "(c) and (f) are; the mean table beside",
                'mean_table': '(h) read on the mean table; each fly\'s own beside'},
    'h_layout': {
        'one_layout': "every counting compared (the hemibrain's, each permutation, each male-CNS calyx, each "
                      "glomerulus counted once) takes one layout: each glomerulus's units together, the glomeruli in "
                      "the hemibrain-first wiring's order (its own order for the hemibrain's counts), with the added "
                      "noise",
        'no_noise': "every counting compared, the hemibrain's included, read by the bouton reading without the added "
                    "noise (the reading the definitions give beside), so that no layout places the noise"},
    'h_terms': {'both': '(h) read on the pattern and on strength (the pattern a description)',
                'strength': '(h) read on strength, the term that gates; the pattern beside'},
}
PART_READINGS: Dict[str, Tuple[str, ...]] = {
    'step3': ('setting_rung2', 'alone_withheld'),
    'step4': ('arm_identity', 'i_within', 'i_terms'),
    'step5': ('h_table', 'h_layout', 'h_terms'),
}
CHOICES_TEXT: Tuple[str, ...] = (
    "Readings of E157's steps 3 to 5 that the entry, the stub and notes/E157_rulings.md leave open and that bear on a "
    "class or a letter (viki's code subagent, claude-opus-5-5, 2026-11-29; to be ruled before any statistic of the "
    "part):",
    "1. step 3, rung 2 of a setting's own table ('counted by its boutons, by the dendrite reading'): " +
    '; '.join(f"'{k}': {v}" for k, v in CHOICES['setting_rung2'].items()),
    "2. step 3, 'a fall keeps no class' for 'the reading's alone' / 'the model's as well': " +
    '; '.join(f"'{k}': {v}" for k, v in CHOICES['alone_withheld'].items()),
    "3. step 4, the identity of an arm's no-APL boutons with rung 4 of the mean table: " +
    '; '.join(f"'{k}': {v}" for k, v in CHOICES['arm_identity'].items()),
    "4. step 4, (i)'s 'within the arm's spread': " + '; '.join(f"'{k}': {v}" for k, v in CHOICES['i_within'].items()),
    "5. step 4, (i)'s terms: " + '; '.join(f"'{k}': {v}" for k, v in CHOICES['i_terms'].items()),
    "6. step 5, the table set (h) is read on (set from ruling A's text, READING_BASIS): " +
    '; '.join(f"'{k}': {v}" for k, v in CHOICES['h_table'].items()),
    "7. step 5, the layout of compared countings (the planner's open point of 23:41; set from the lock's DEFINITIONS "
    "'layout', READING_BASIS): " + '; '.join(f"'{k}': {v}" for k, v in CHOICES['h_layout'].items()),
    "8. step 5, (h)'s terms: " + '; '.join(f"'{k}': {v}" for k, v in CHOICES['h_terms'].items()),
    "Read here as direct: the eleven are E155's lock's; a setting's rungs 1 and 4 are E156's own dendrites and no-APL "
    "boutons (ruling A), its rungs 1 and 2 on the glomeruli every dendrite fly holds and its rungs 3 and 4 on the "
    "shared 28's boutons (E134's default readings); the spread E156's ruled one; the mean table's rise through "
    "M.mean_table_ladder; the arms are E155's (its ARMS5), I_ARMS its noise-unit arms with the dendrites right; E142's "
    "permutations its own (seed 0, 1000, among its lock's 29 'dendrites'); the male CNS's counts E142's counts.csv; "
    "the reading's parts with each ingredient alone and left out, both as leads.")
# the options chosen and the basis of each (notes/E157_rulings.md, "Ruling on E157's steps 3 to 5 readings"), committed
# before any part ran; every other option is computed beside, and a cell that differs under it is named a near-tie
STEPS35_PROVENANCE = ("viki's planner (a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-30 00:03), "
                      "notes/E157_rulings.md, ruled from the text before steps 3 to 5 ran")
READINGS: Dict[str, Optional[str]] = dict(
    setting_rung2='repeated', alone_withheld='spread', arm_identity='terms', i_within='signed', i_terms='both',
    h_table='fly_own', h_layout='one_layout', h_terms='both')
_WHY: Dict[str, str] = dict(
    setting_rung2="the setting's dendrites as read stand where a recorded table stands, and rung 2 repeats those "
                  "units with the curve and the noise they hold; 'counted' beside",
    alone_withheld="both are classes of one rise: a setting keeps both classes or neither; 'fall' beside",
    arm_identity="both class terms of the mean views over T within 0.0005, in the arm's units; an arm that fails keeps "
                 "no class in (i) and is named under (k); 'views' and 'beside' beside",
    i_within="APL's part at or below the spread, as E156's ruling read a rise 'within the spread'; 'abs' beside",
    i_terms="(i) one letter, listed where it holds on both terms, each term's cell beside; a term with no class 'not "
            "read'",
    h_table="the lock's ruling A: its choice touches (f) and (h), and E142's permuted counts, which (h) reads, move "
            "among the flies' 29; the mean table beside",
    h_layout="the lock's DEFINITIONS 'layout': where two countings are compared, both take one layout; 'no_noise' "
             "beside",
    h_terms="(h) one letter, listed where it holds on both terms, each term's cell beside; a term with no class 'not "
            "read'")
READING_BASIS: Dict[str, Optional[str]] = {k: f'{STEPS35_PROVENANCE}: {_WHY[k]}' for k in CHOICES}
FLY_GLOMERULI_RULED = 'all'      # notes/E157_rulings.md, A (viki's planner, 2026-11-29 23:26); the lock's fly_glomeruli
_C: Dict[object, object] = {}


def require_readings(part: str) -> Dict[str, str]:
    """The readings a part needs ({choice: option}); RuntimeError until each of PART_READINGS[part] is one of its
    CHOICES' options with its basis recorded (READING_BASIS)."""
    need = PART_READINGS[part]
    bad = [k for k in need if READINGS.get(k) not in CHOICES[k] or not READING_BASIS.get(k)]
    if bad:
        raise RuntimeError(f"{part}'s readings are not ruled: {', '.join(bad)} (CHOICES_TEXT) wait for a planner's "
                           f"ruling (set READINGS and READING_BASIS, and commit, before any statistic)")
    return {k: str(READINGS[k]) for k in need}


def basis_of(readings: Mapping[str, str]) -> Dict[str, Optional[str]]:
    return {k: READING_BASIS.get(k) for k in readings}


def steps35_lock_items() -> dict:
    """What disco's lock may record of steps 3 to 5 (under 'steps35'): the choices, the rulings, the readings, the
    settings, the arms, the countings and the rules of (g), (h) and (i)."""
    return dict(module=SCRIPT, choices=CHOICES, choices_text=list(CHOICES_TEXT), basis=dict(READING_BASIS),
                readings=dict(READINGS), fly_glomeruli=FLY_GLOMERULI_RULED, eleven=list(ELEVEN),
                no_class_band=list(NO_CLASS_BAND), step4_arms=list(STEP4_ARMS), i_arms=list(I_ARMS),
                step4_beside=list(STEP4_BESIDE), not_read_arms=NOT_READ_ARMS, layouts=list(LAYOUTS),
                table_sets=list(TABLE_SETS), h_middle=H_MIDDLE, male_calyces=list(MALE_CALYCES),
                reading_variants=READING_VARIANTS, g_rule=G_RULE, h_rule=H_RULE, i_rule=I_RULE)


def check_lock_steps35(lock: Mapping) -> None:
    """Where the lock records 'steps35', its readings must be this module's (PermissionError otherwise)."""
    rec = lock.get('steps35') if isinstance(lock, Mapping) else None
    if not rec:
        return
    got = {k: v for k, v in (rec.get('readings') or {}).items() if v is not None}
    mine = {k: v for k, v in READINGS.items() if v is not None}
    clash = {k: (got[k], mine.get(k)) for k in got if mine.get(k) != got[k]}
    if clash:
        raise PermissionError(f"the lock's steps35 readings differ from this module's: {clash}")


def _require(part: str) -> Tuple[dict, Dict[str, str]]:
    """The ruled readings, then the lock (disco's `require_lock`, its step 0 where the stub has `require_step0`)."""
    rd = require_readings(part)
    lock = M.require_lock()
    check_lock_steps35(lock)
    req0 = getattr(M, 'require_step0', None)
    if callable(req0):
        req0()
    return lock, rd


# ---------------------------------------------------------------------------
# small helpers

def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _sd(x) -> float:
    x = np.asarray(list(x), dtype=float)
    x = x[np.isfinite(x)]
    return float(np.std(x, ddof=1)) if len(x) > 1 else np.nan


def _kept(cls) -> bool:
    return isinstance(cls, str) and not cls.startswith('no class')


def _describe(cls: str, term: str) -> str:
    """A class's wording: on strength as it is; on the pattern (a view that does not gate) as a description."""
    if term in E.GATING_TERMS or not _kept(cls):
        return cls
    return f'reads {cls} on the {term} (a description; the {term} does not gate)'


def _write_csv(df: pd.DataFrame, name: str):
    path = M.results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _write(name: str, obj) -> None:
    E._write_json(M.results_dir() / name, obj)


def _provenance(part: str, lock: Mapping, commits: Mapping, **extra) -> None:
    _write(f'provenance_{part}.json', dict(part=part, script=SCRIPT, **commits, host=_host(), time=_now(),
                                           lock_sha256=lock.get('sha256'), **extra))


def views_diff(mine: Optional[Mapping[str, pd.Series]], ref: Optional[Mapping[str, pd.Series]],
               parts: Sequence[str] = E.PARTS) -> float:
    """The largest entry difference between two sets of parts on `ref`'s entries (inf where a part or an entry is
    missing, or NaN on one side only); 0 where both are empty."""
    if mine is None or ref is None:
        return np.inf
    d = 0.0
    for q in parts:
        if q not in ref:
            continue
        if q not in mine:
            return np.inf
        b = ref[q].to_numpy(dtype=float)
        a = mine[q].reindex(ref[q].index).to_numpy(dtype=float)
        if (np.isnan(a) != np.isnan(b)).any():
            return np.inf
        if np.isfinite(a).any():
            d = max(d, float(np.nanmax(np.abs(a - b))))
    return d


def terms_of(views: Mapping[str, pd.Series]) -> pd.Series:
    """One prediction's terms against the bouton flies (M's reference)."""
    return E.terms([views], M.reference()).iloc[0]


def mean_views(views: Sequence[Mapping[str, pd.Series]]) -> Dict[str, pd.Series]:
    from kcq import population_fit as PF
    return PF.mean_views(list(views))


# ---------------------------------------------------------------------------
# a setting's own table and its rungs

def setting_runs(setting: str, wirings: Sequence[str] = T_WIRINGS) -> Dict[str, object]:
    """A setting's saved megamat runs per wiring (E156's `step6_runs`, E143's `setting_runs`); a wiring not saved is
    left out."""
    return O6.step6_runs(setting, wirings)


def setting_table(run) -> pd.DataFrame:
    """A run's own table: its PN changes (the PN window mean minus its settled pre-odor mean), glomeruli x the step's
    odors, in the run's glomerulus order (M.setting_pn_changes)."""
    return M.setting_pn_changes(run)[0].astype(float)


def bouton_order(run) -> np.ndarray:
    """Each of the run's boutons' glomerulus, in its order (the lock's layout of a setting's own table)."""
    return M.setting_pn_changes(run)[1]


def run_counts(run) -> pd.Series:
    """A run's own boutons per glomerulus (its `bouton_glomerulus`), in the order of their first bouton."""
    g = pd.Series(np.asarray(run.meta['bouton_glomerulus']).astype(str))
    c = g.value_counts()
    return c.reindex(list(dict.fromkeys(g))).astype(int)


def layout_ok(run, table: pd.DataFrame) -> bool:
    """Whether the run's boutons lie each glomerulus's together, the glomeruli in the table's row order (as the
    hemibrain-first wiring's do), so that its counts as a Series lay out as its own bouton order."""
    g = np.asarray(run.meta['bouton_glomerulus']).astype(str)
    first = list(dict.fromkeys(g))
    contiguous = all((np.diff(np.flatnonzero(g == x)) == 1).all() for x in first)
    return bool(contiguous and first == [x for x in table.index if x in set(first)])


def dendrite_flies():
    """The dendrite flies E148 reads a run's dendrites against (megamat, APL on, all flies)."""
    if 'dendrite_flies' not in _C:
        from experiments import E148_megamat_other_views as M148
        _C['dendrite_flies'] = M148._cache_of({'pn_dendrite': 'all'}).get(DENDRITE_ON)
    return _C['dendrite_flies']


def model_dendrite_population(table: pd.DataFrame, seed_index: int, counts=None, rung2: str = 'counted'):
    """A model table through the dendrite reading as E148 reads a run (E134's default: the glomeruli every dendrite fly
    holds, the curve, the noise and the criterion; the seed index of the wiring), counted once (`counts` None, rung 1)
    or by `counts` (rung 2, CHOICES['setting_rung2'][`rung2`]; a run's meta['bouton_glomerulus'], its boutons in its
    order, or a Series, as M.units_of takes them)."""
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    if rung2 not in CHOICES['setting_rung2']:
        raise ValueError(f'{rung2=}')
    rd = R.DEFAULT_READINGS['pn_dendrite']
    fl = dendrite_flies()
    od = list(M.step_odors())
    si = int(seed_index)
    gl = R.driver_glomeruli('pn_dendrite', 'megamat', rd.glomeruli, flies=fl,
                            model_glomeruli=[str(x) for x in table.index])
    U = R.sample_driver_glomeruli(table, gl)
    if counts is not None and rung2 == 'counted':
        U, _ = M.units_of(U, counts)
    curve = R.set_curve(R.pooled_values([U]), fl, od, rd, si)
    pop, _, crit = R.finish_population(U, 'pn_dendrite', 'on', rd, curve, fl, od, si, 'table')
    if counts is not None and rung2 == 'repeated':
        V, _ = M.units_of(pop.values, counts)
        pop = PF.Population.from_criterion(V, crit, at_or_above=False, name='table', named_units=False, graded=True)
    return pop


def setting_wiring_views(run, wiring: str, rung2: Sequence[str] = tuple(CHOICES['setting_rung2'])) -> dict:
    """One run's four rungs (rung 2 under each option of `rung2`): {'r1', 'r2': {option: views}, 'r3', 'r4'}, each the
    run's own table read at the wiring's seed index."""
    si = M._seed_index(wiring)
    T, bg = M.setting_pn_changes(run)
    return dict(r1=M._views_on_reference(model_dendrite_population(T, si)),
                r2={m: M._views_on_reference(model_dendrite_population(T, si, bg, m)) for m in rung2},
                r3=M.bouton_reading_views(T, None, (si,), layout=bg), r4=M.bouton_reading_views(T, bg, (si,)))


def rung_views(wv: Mapping[str, Mapping], option: str) -> Dict[int, Mapping[str, pd.Series]]:
    return {1: wv['r1'], 2: wv['r2'][option], 3: wv['r3'], 4: wv['r4']}


# ---------------------------------------------------------------------------
# step 3's classes

def setting_rise_class(counting: float, rise: float, spread: float) -> str:
    """The rise class of a setting: no class where a value is undefined, or where the rise is within its spread
    (rise <= spread, so a fall too); else M.rise_class (the counting's at two thirds or more, the reading's at a third
    or less, both otherwise)."""
    if not (np.isfinite(counting) and np.isfinite(rise) and np.isfinite(spread)):
        return 'no class'
    if rise <= spread:
        return WITHIN_SPREAD
    return M.rise_class(counting, rise)


def alone_class(rise: float, mean_rise: float, spread: float, withheld: str) -> str:
    """'the reading's alone' where the setting's rise before APL exceeds the mean table's rise by no more than its
    spread, 'the model's as well' where by more; withheld under CHOICES['alone_withheld'][`withheld`]."""
    if withheld not in CHOICES['alone_withheld']:
        raise ValueError(f'{withheld=}')
    if not (np.isfinite(rise) and np.isfinite(mean_rise) and np.isfinite(spread)):
        return 'no class'
    if withheld == 'fall' and rise <= 0:
        return A_FALL
    if withheld == 'spread' and rise <= spread:
        return WITHIN_SPREAD
    return READING_ALONE if rise - mean_rise <= spread else MODELS_AS_WELL


def mean_table_rungs(units: str = 'noise') -> pd.DataFrame:
    """The mean table's four rungs' terms (M.mean_table_ladder: E135's table, the hemibrain-first wiring's boutons in
    its order, T's seed indices)."""
    key = ('mt_terms', units)
    if key not in _C:
        _C[key] = M.rung_terms(M.mean_table_ladder(units, True))
    return _C[key]


def step3_rows(views: Mapping[str, Mapping[str, dict]], spreads: Mapping[str, pd.DataFrame], mean_terms: pd.DataFrame,
               readings: Mapping[str, str], settings: Sequence[str] = ELEVEN, no_class: Sequence[str] = (),
               wirings: Sequence[str] = T_WIRINGS) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Per setting and term the four rungs (rung 2 under both options), the rise and its parts, the spreads, the mean
    table's rise and the classes under the ruled readings (the others' beside, a class that differs named by
    `differs_*`); each wiring's rungs beside. `views[setting][wiring]` are `setting_wiring_views`; `spreads[setting]`
    each wiring's boutons' terms as scored (index the wirings)."""
    r2_ruled, wh_ruled = readings['setting_rung2'], readings['alone_withheld']
    rows, wrows = [], []
    for st in settings:
        wv = views.get(st) or {}
        sp = spreads.get(st)
        if any(w not in wv for w in wirings) or sp is None or any(w not in sp.index for w in wirings):
            rows.append(dict(key=L._key('setting_rungs', st), setting=st, read=False,
                             why='not every T wiring read (a run not saved, or its boutons as scored not saved)'))
            continue
        nc = st in set(no_class)
        per_opt = {}
        for m in CHOICES['setting_rung2']:
            mv = {k: mean_views([rung_views(wv[w], m)[k] for w in wirings]) for k in RUNGS}
            per_opt[m] = (M.rise_parts(M.rung_terms(mv), TERMS),
                          {w: M.rung_terms(rung_views(wv[w], m)) for w in wirings})
        for c in TERMS:
            p, wt = per_opt[r2_ruled]
            rec = dict(key=L._key('setting_rungs', st, c), setting=st, read=True, term=c, class_term=c in CLASS_TERMS,
                       eleven=st in set(ELEVEN), no_class_band=st in set(NO_CLASS_BAND))
            rec.update({f'rung{k}': p[c]['rungs'][k] for k in RUNGS})
            rec.update(rise=p[c]['rise'], counting=p[c]['counting'], reading=p[c]['reading'],
                       counting_first_counting=p[c]['count_first']['counting'],
                       counting_first_reading=p[c]['count_first']['reading'],
                       reading_first_counting=p[c]['read_first']['counting'],
                       reading_first_reading=p[c]['read_first']['reading'])
            for m, (pm, _) in per_opt.items():
                rec.update({f'rung2_{m}': pm[c]['rungs'][2], f'counting_{m}': pm[c]['counting'],
                            f'reading_{m}': pm[c]['reading']})
            spread = _sd(sp[c].reindex(list(wirings)))
            rise_w = [float(wt[w].loc[4, c] - wt[w].loc[1, c]) for w in wirings]
            mean_rise = float(mean_terms.loc[4, c] - mean_terms.loc[1, c])
            rec.update(spread_boutons=spread, spread_rise=_sd(rise_w), mean_table_rise=mean_rise,
                       excess_over_mean_table=rec['rise'] - mean_rise, rung2_reading=r2_ruled,
                       alone_withheld=wh_ruled)
            if c in CLASS_TERMS:
                rc = {m: ('no class' if nc else setting_rise_class(pm[c]['counting'], pm[c]['rise'], spread))
                      for m, (pm, _) in per_opt.items()}
                ac = {wh: ('no class' if nc else alone_class(rec['rise'], mean_rise, spread, wh))
                      for wh in CHOICES['alone_withheld']}
                rec.update({f'rise_cls_{m}': v for m, v in rc.items()})
                rec.update({f'alone_cls_{wh}': v for wh, v in ac.items()})
                rec.update(rise_cls=rc[r2_ruled], rise_wording=_describe(rc[r2_ruled], c), alone_cls=ac[wh_ruled],
                           alone_wording=_describe(ac[wh_ruled], c),
                           rise_cls_differs_under_other_rung2=len(set(rc.values())) > 1,
                           alone_cls_differs_under_other_withheld=len(set(ac.values())) > 1)
            rows.append(rec)
            for w in wirings:
                t = wt[w]
                wrows.append(dict(key=L._key('setting_rungs_wiring', st, c, w), setting=st, term=c, wiring=w,
                                  **{f'rung{k}': float(t.loc[k, c]) for k in RUNGS},
                                  **{f'rung2_{m}': float(per_opt[m][1][w].loc[2, c]) for m in per_opt},
                                  rise=float(t.loc[4, c] - t.loc[1, c]), boutons_as_scored=float(sp.loc[w, c])))
    return pd.DataFrame(rows), pd.DataFrame(wrows)


def letter_g(t3: pd.DataFrame, want: Mapping[str, str] = G_WANT, term: str = G_TERM) -> dict:
    """(g) per clause (G_RULE) from step 3's rows ('alone_cls' on `term`)."""
    x = t3[(t3['term'] == term) & t3['setting'].isin(list(want))] if len(t3) and 'term' in t3 else pd.DataFrame()
    by = {r['setting']: r.get('alone_cls') for r in x.to_dict('records')}
    clauses = {}
    for cl, s in G_CLAUSES.items():
        c = by.get(s)
        clauses[cl] = NOT_READ if not _kept(c) else (HOLDS if c == want[s] else DOES_NOT_HOLD)
    return dict(clauses=clauses, by={s: by.get(s) for s in want}, term=term, rule=G_RULE)


# ---------------------------------------------------------------------------
# step 3's guards

def guard_counts(run, setting: str, wiring: str) -> dict:
    """The run's boutons per glomerulus are the hemibrain's (M.bouton_counts) and lie in the table's order."""
    c = run_counts(run)
    hb = M.bouton_counts()
    allg = sorted(set(c.index) | set(hb.index))
    diff = [g for g in allg if int(c.get(g, 0)) != int(hb.get(g, 0))]
    lay = layout_ok(run, setting_table(run))
    return dict(key=L._key('counts', setting, wiring), setting=setting, wiring=wiring, n_boutons=int(c.sum()),
                differ_from_hemibrain=';'.join(diff[:10]), layout_ok=lay, passed=bool(not diff and lay))


def e156_no_apl_views(run, wiring: str, setting: str) -> Optional[Dict[str, pd.Series]]:
    """E156's no-APL boutons of a run read E156's way (O6.no_apl_run through E148's reading, laid out as E's
    setting_parts), as one set of parts."""
    s = E.STEPS[STEP]
    rows, _ = O6.read_rows(O6.no_apl_run(run), wiring, ['pn_bouton'], setting)
    parts = O6.parts_from_rows(rows, s.down, list(M.step_odors()), [wiring])
    if not parts or any(wiring not in df.index for df in parts.values()):
        return None
    return {q: df.loc[wiring] for q, df in parts.items()}


def saved_dendrite_views(setting: str, wiring: str) -> Optional[Dict[str, pd.Series]]:
    """E148's saved views of a setting at the dendrites on one wiring (E156's own dendrites)."""
    s = E.STEPS[STEP]
    sp = E.setting_parts(STEP, setting, [wiring], reading=s.up)
    if not sp or any(wiring not in df.index for df in sp.values()):
        return None
    return {q: df.loc[wiring] for q, df in sp.items()}


def e156_step6_terms() -> Optional[pd.DataFrame]:
    """E156's step6_bouton_parts_wirings.csv under its ruled curve ('own'), indexed by (setting, term, wiring)."""
    p = L.results_dir() / 'step6_bouton_parts_wirings.csv'
    if not p.exists():
        return None
    d = pd.read_csv(p, float_precision='round_trip')
    d = d[d['curve'] == O6.STEP6_CURVE]
    return d.set_index(['setting', 'term', 'wiring'])


def step3_guards(views: Mapping[str, Mapping[str, dict]], runs: Mapping[str, Mapping[str, object]],
                 e156_terms: Optional[pd.DataFrame], tol: float = IDENTITY_TOL) -> Dict[str, pd.DataFrame]:
    """The identities of step 3, per setting and wiring: 'counts', 'reread' (rung 1 against E148's saved views),
    'no_apl' (rung 4 against E156's reading of the no-APL run) and 'e156_step6' (rungs 1 and 4's terms against E156's
    saved per-wiring terms, its four settings)."""
    out = {k: [] for k in ('counts', 'reread', 'no_apl', 'e156_step6')}
    for st, by_w in views.items():
        for w, wv in by_w.items():
            run = runs[st][w]
            out['counts'].append(guard_counts(run, st, w))
            d1 = views_diff(wv['r1'], saved_dendrite_views(st, w))
            out['reread'].append(dict(key=L._key('reread', st, w), setting=st, wiring=w, max_abs_diff=d1,
                                      passed=bool(d1 <= tol)))
            d4 = views_diff(wv['r4'], e156_no_apl_views(run, w, st))
            out['no_apl'].append(dict(key=L._key('no_apl', st, w), setting=st, wiring=w, max_abs_diff=d4,
                                      passed=bool(d4 <= tol)))
            if st in STEP6_SETTINGS and e156_terms is not None:
                t1, t4 = terms_of(wv['r1']), terms_of(wv['r4'])
                d = 0.0
                for c in TERMS:
                    k = (st, c, w)
                    if k not in e156_terms.index:
                        d = np.inf
                        continue
                    d = max(d, abs(float(t1[c]) - float(e156_terms.loc[k, 'dendrites'])),
                            abs(float(t4[c]) - float(e156_terms.loc[k, 'no_apl'])))
                out['e156_step6'].append(dict(key=L._key('e156_step6', st, w), setting=st, wiring=w, max_abs_diff=d,
                                              passed=bool(d <= tol)))
    return {k: (pd.DataFrame(v) if v else pd.DataFrame(columns=['key', 'setting', 'passed'])) for k, v in out.items()}


def failed_settings(guards: Mapping[str, pd.DataFrame]) -> List[str]:
    return O6.failed_settings(guards)


def boutons_as_scored(setting: str, wirings: Sequence[str] = T_WIRINGS) -> pd.DataFrame:
    """Each wiring's boutons' terms as scored (E148's saved views; E156's spread), index the wirings saved."""
    return O6.wiring_terms(STEP, setting, wirings=wirings)


def step3_read(settings: Sequence[str] = ELEVEN, wirings: Sequence[str] = T_WIRINGS,
               runs_of: Optional[Callable] = None) -> dict:
    """Every setting's runs read at the four rungs, with their boutons as scored; the runs not saved, named."""
    runs_of = setting_runs if runs_of is None else runs_of
    views, runs, spreads, missing = {}, {}, {}, []
    for st in settings:
        rs = runs_of(st, wirings)
        runs[st], views[st] = {}, {}
        for w in wirings:
            if w not in rs:
                missing.append(dict(setting=st, wiring=w, reason='run not saved'))
                continue
            runs[st][w] = rs[w]
            views[st][w] = setting_wiring_views(rs[w], w)
            print(f'step 3 read {st} {w}', flush=True)
        spreads[st] = boutons_as_scored(st, wirings)
    return dict(views=views, runs=runs, spreads=spreads, missing=missing)


def part_step3() -> dict:
    """Step 3 on the lock and the ruled readings: the reads, the guards, the settings' rungs and (g) (step3.json)."""
    lock, rd = _require('step3')
    commits = H.code_commits()
    t0 = time.time()
    r = step3_read()
    guards = step3_guards(r['views'], r['runs'], e156_step6_terms())
    for nm, df in guards.items():
        _write_csv(df, f'step3_guard_{nm}.csv')
        print(f"step 3 guard {nm}: {bool(df['passed'].all()) if len(df) else 'empty'} {time.time() - t0:.0f} s",
              flush=True)
    bad = failed_settings(guards) + sorted({m['setting'] for m in r['missing']})
    no_class = sorted(set(NO_CLASS_BAND) | set(bad))
    t3, w3 = step3_rows(r['views'], r['spreads'], mean_table_rungs('noise'), rd, no_class=no_class)
    _write_csv(t3, 'step3_setting_rungs.csv')
    _write_csv(w3, 'step3_setting_rungs_wirings.csv')
    g = letter_g(t3)
    rec = dict(part='step3', script=SCRIPT, g=g, outcomes=[c for c, st in g['clauses'].items() if st == HOLDS],
               readings=rd,
               basis=basis_of(rd), no_class=no_class, missing=r['missing'],
               guards_failed=[f'{k}:{x}' for k, df in guards.items() if len(df)
                              for x in df.loc[~df['passed'].astype(bool), 'key'].astype(str)],
               near_ties=near_ties_step3(t3), mean_table_rungs=mean_table_rungs('noise')[list(TERMS)].to_dict(),
               tables=['step3_setting_rungs.csv', 'step3_setting_rungs_wirings.csv'] +
               [f'step3_guard_{k}.csv' for k in guards], seconds=round(time.time() - t0, 1), host=_host(),
               time=_now(), lock_sha256=lock.get('sha256'))
    _write('step3.json', rec)
    _provenance('step3', lock, commits, seconds=rec['seconds'], readings=rd, basis=basis_of(rd))
    return {k: rec[k] for k in ('g', 'no_class', 'missing', 'guards_failed', 'near_ties', 'seconds')}


def near_ties_step3(t3: pd.DataFrame) -> List[dict]:
    """The classes that differ under the other option of a ruled reading (rule 5), named."""
    if not len(t3) or 'rise_cls' not in t3:
        return []
    x = t3[t3['rise_cls'].notna()]
    m = (x['rise_cls_differs_under_other_rung2'].astype(bool) |
         x['alone_cls_differs_under_other_withheld'].astype(bool))
    cols = [c for c in x.columns if c.startswith('rise_cls') or c.startswith('alone_cls')]
    return [dict(key=r['key'], setting=r['setting'], term=r['term'], **{c: r[c] for c in cols})
            for r in x[m].to_dict('records')]


# ---------------------------------------------------------------------------
# step 4: the imposed arms with no APL

def arm_runs(arm: str, wirings: Sequence[str] = T_WIRINGS) -> Dict[str, object]:
    """An arm's saved megamat runs per wiring: E135's through E143's `setting_runs`, E142's through E155's loader; a
    wiring not saved is left out."""
    if arm.startswith('E142:'):
        out = {}
        for w in wirings:
            try:
                out[w] = O._load_e142_run(arm, w)
            except FileNotFoundError:
                pass
        return out
    return setting_runs(arm, wirings)


def arm_bouton_parts(arm: str, wirings: Sequence[str] = T_WIRINGS) -> Dict[str, pd.DataFrame]:
    """An arm's boutons as scored, per part wirings x entries: E135's arms E148's saved views, E142's arms their runs
    read again as E155 read them (O.reread_e142)."""
    s = E.STEPS[STEP]
    od = list(M.step_odors())
    if arm.startswith('E142:'):
        rows, _ = O.reread_e142(arms=(arm,), wirings=tuple(wirings))
        x = rows[rows['name'] == arm] if len(rows) else rows
        return O6.parts_from_rows(x, s.down, od, wirings)
    return E.setting_parts(STEP, arm, wirings, reading=s.down)


def arm_wiring_views(run, wiring: str, units: str) -> dict:
    """An arm's no-APL boutons on one wiring (its PN changes on its own boutons in its run's order, the bouton reading
    at the wiring's seed index) and rung 4 of the mean table in `units` at the same seed index (the hemibrain-first
    wiring's boutons in its order; for 'dff' the dF/F table through the bouton reading, ruling B)."""
    si = M._seed_index(wiring)
    T, bg = M.setting_pn_changes(run)
    return dict(no_apl=M.bouton_reading_views(T, bg, (si,)),
                mean_table_r4=M.bouton_reading_views(M.mean_table(units), M.bouton_glomeruli(), (si,)))


def step4_read(arms: Sequence[str] = STEP4_ARMS + STEP4_BESIDE, wirings: Sequence[str] = T_WIRINGS,
               runs_of: Optional[Callable] = None, parts_of: Optional[Callable] = None) -> dict:
    """Every arm's runs read again at the PN stage, its boutons as scored, the guards' records; the runs not saved
    named."""
    runs_of = arm_runs if runs_of is None else runs_of
    parts_of = arm_bouton_parts if parts_of is None else parts_of
    views, boutons, missing, counts, noapl = {}, {}, [], [], []
    for a in arms:
        rs = runs_of(a, wirings)
        views[a] = {}
        for w in wirings:
            if w not in rs:
                missing.append(dict(arm=a, wiring=w, reason='run not saved'))
                continue
            views[a][w] = arm_wiring_views(rs[w], w, ARM_UNITS.get(a, 'noise'))
            counts.append(guard_counts(rs[w], a, w))
            d = views_diff(views[a][w]['no_apl'], e156_no_apl_views(rs[w], w, a))
            noapl.append(dict(key=L._key('no_apl', a, w), setting=a, wiring=w, max_abs_diff=d,
                              passed=bool(d <= IDENTITY_TOL)))
            print(f'step 4 read {a} {w}', flush=True)
        bp = parts_of(a, wirings)
        boutons[a] = {w: {q: df.loc[w] for q, df in bp.items()} for w in wirings
                      if bp and all(w in df.index for df in bp.values())}
    return dict(views=views, boutons=boutons, missing=missing,
                guards={'counts': pd.DataFrame(counts), 'no_apl': pd.DataFrame(noapl)})


def apl_within(apl: float, spread: float, within: str) -> Optional[bool]:
    """Whether APL's part is within the arm's spread (CHOICES['i_within']); None where a value is undefined."""
    if within not in CHOICES['i_within']:
        raise ValueError(f'{within=}')
    if not (np.isfinite(apl) and np.isfinite(spread)):
        return None
    return bool((abs(apl) if within == 'abs' else apl) <= spread)


def identity_passes(view_diffs: Sequence[float], term_diffs: Mapping[str, float], rule: str) -> bool:
    """The identity of an arm's no-APL boutons with rung 4 of the mean table (CHOICES['arm_identity'])."""
    if rule == 'views':
        return bool(len(view_diffs) and max(view_diffs) <= IDENTITY_TOL)
    if rule == 'terms':
        return bool(term_diffs and all(abs(v) <= PROBE_TOL for v in term_diffs.values()))
    if rule == 'beside':
        return True
    raise ValueError(f'{rule=}')


def step4_rows(r: Mapping, readings: Mapping[str, str], arms: Sequence[str] = STEP4_ARMS + STEP4_BESIDE,
               no_class: Sequence[str] = (), wirings: Sequence[str] = T_WIRINGS) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Per arm and term: the no-APL boutons' term, rung 4 of the mean table (in the arm's units), the identity's
    differences, the boutons' term as scored, APL's part, the spreads and whether APL's part is within under both
    readings (the ruled one decides: 'within'); each wiring's values beside."""
    idr, wr = readings['arm_identity'], readings['i_within']
    rows, wrows = [], []
    for a in arms:
        v, b = r['views'].get(a) or {}, r['boutons'].get(a) or {}
        if any(w not in v for w in wirings) or any(w not in b for w in wirings):
            rows.append(dict(key=L._key('arm', a), arm=a, read=False,
                             why='not every T wiring read (a run, or its boutons as scored, not saved)'))
            continue
        units = ARM_UNITS.get(a, 'noise')
        na = terms_of(mean_views([v[w]['no_apl'] for w in wirings]))
        bo = terms_of(mean_views([b[w] for w in wirings]))
        mt = terms_of(M.mean_table_rung4(units))
        wt ={w: (terms_of(v[w]['no_apl']), terms_of(b[w])) for w in wirings}
        view_diffs = [views_diff(v[w]['no_apl'], v[w]['mean_table_r4']) for w in wirings]
        term_diffs = {c: float(na[c] - mt[c]) for c in CLASS_TERMS}
        ident = {k: identity_passes(view_diffs, term_diffs, k) for k in CHOICES['arm_identity']}
        nc = a in set(no_class) or not ident[idr]
        for c in TERMS:
            apl = float(bo[c] - na[c])
            spread = _sd([wt[w][1][c] for w in wirings])
            rec = dict(key=L._key('arm', a, c), arm=a, read=True, term=c, units=units, decides=a in set(I_ARMS),
                       no_apl=float(na[c]), mean_table_rung4=float(mt[c]), identity_term_diff=float(na[c] - mt[c]),
                       identity_max_view_diff=float(max(view_diffs)), boutons=float(bo[c]), apl=apl,
                       spread_boutons=spread, spread_apl=_sd([wt[w][1][c] - wt[w][0][c] for w in wirings]),
                       **{f'identity_{k}': p for k, p in ident.items()}, arm_identity=idr, i_within=wr)
            if c in CLASS_TERMS:
                for k in CHOICES['i_within']:
                    rec[f'within_{k}'] = apl_within(apl, spread, k)
                rec['within'] = None if nc else rec[f'within_{wr}']
                rec['within_differs_under_other_reading'] = len({rec[f'within_{k}'] for k in CHOICES['i_within']}) > 1
            rows.append(rec)
            for w in wirings:
                wrows.append(dict(key=L._key('arm_wiring', a, c, w), arm=a, term=c, wiring=w,
                                  no_apl=float(wt[w][0][c]), boutons=float(wt[w][1][c]),
                                  apl=float(wt[w][1][c] - wt[w][0][c]),
                                  mean_table_rung4=float(terms_of(v[w]['mean_table_r4'])[c]),
                                  identity_view_diff=views_diff(v[w]['no_apl'], v[w]['mean_table_r4'])))
    return pd.DataFrame(rows), pd.DataFrame(wrows)


def letter_i(t4: pd.DataFrame, terms: str, arms: Sequence[str] = I_ARMS) -> dict:
    """(i) (I_RULE) from step 4's rows ('within'): one letter on the terms of CHOICES['i_terms'][`terms`], each class
    term's status beside ('by_term': 'holds' where every arm of `arms` is within, 'does not hold' where one is outside,
    'not read' otherwise) and every cell; where it holds on one term alone, that term is named a near-tie."""
    x = t4[t4['arm'].isin(list(arms)) & t4['term'].isin(list(CLASS_TERMS))] if len(t4) and 'term' in t4 \
        else pd.DataFrame()
    cells = {f"{r['arm']}|{r['term']}": _tri(r.get('within')) for r in x.to_dict('records')}
    for a in arms:
        for c in CLASS_TERMS:
            cells.setdefault(f'{a}|{c}', None)
    by_term = {c: _status(_all_of([cells[f'{a}|{c}'] for a in arms])) for c in CLASS_TERMS}
    tt = CLASS_TERMS if terms == 'both' else ('strength',)
    applies = _all_of([_tri_of(by_term[c]) for c in tt])
    return dict(applies=applies, by_term=by_term, cells=cells, terms=list(tt),
                near_ties=term_near_ties('i', by_term, applies), rule=I_RULE)


def _all_of(vals: Sequence[Optional[bool]]) -> Optional[bool]:
    """False where one is False, True where all are True, None otherwise (or where there are none)."""
    vals = list(vals)
    if any(v is False for v in vals):
        return False
    if vals and all(v is True for v in vals):
        return True
    return None


def _status(v: Optional[bool]) -> str:
    return HOLDS if v is True else (DOES_NOT_HOLD if v is False else NOT_READ)


def _tri_of(status: str) -> Optional[bool]:
    return True if status == HOLDS else (False if status == DOES_NOT_HOLD else None)


def term_near_ties(letter: str, by_term: Mapping[str, str], applies: Optional[bool]) -> List[dict]:
    """A letter that does not hold on both terms but holds on one: that term named (the letter is a near-tie with the
    reading on that term alone)."""
    held = [c for c in CLASS_TERMS if by_term.get(c) == HOLDS]
    if applies is True or len(held) != 1:
        return []
    return [dict(kind='term', letter=letter, holds_on=held[0], by_term=dict(by_term),
                 why=f'({letter}) holds on the {held[0]} alone: a near-tie with the reading on that term alone')]


def _tri(v) -> Optional[bool]:
    """True, False or None (None, NaN)."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    return bool(v)


def identity_failed(t4: pd.DataFrame, rule: str) -> List[str]:
    """The arms read whose identity fails under `rule` (CHOICES['arm_identity'])."""
    col = f'identity_{rule}'
    if not len(t4) or col not in t4:
        return []
    x = t4[t4['read'].astype(bool)]
    return sorted(set(x.loc[~x[col].astype(bool), 'arm']))


def near_ties_step4(t4: pd.DataFrame) -> List[dict]:
    """The cells whose 'within' differs under the other reading of 'i_within', or whose arm's identity passes under
    one rule and fails under another (rule 5), named."""
    if not len(t4) or 'within_differs_under_other_reading' not in t4:
        return []
    x = t4[t4['term'].isin(list(CLASS_TERMS))]
    idc = [f'identity_{k}' for k in CHOICES['arm_identity']]
    out = []
    for r in x.to_dict('records'):
        idv = {c: bool(r[c]) for c in idc if c in r}
        if bool(r['within_differs_under_other_reading']) or len(set(idv.values())) > 1:
            out.append(dict(key=r['key'], arm=r['arm'], term=r['term'],
                            **{f'within_{k}': _tri(r.get(f'within_{k}')) for k in CHOICES['i_within']}, **idv))
    return out


def step4_guards_failed(guards: Mapping[str, pd.DataFrame], identity_failed_arms: Sequence[str], rule: str
                        ) -> List[str]:
    """Step 4's failures for (k): each guard row that failed ('<guard>:<key>') and each arm read whose identity with
    rung 4 of the mean table fails under the ruled `rule` ('identity_<rule>:<arm>'), every one named."""
    out = [f'{k}:{x}' for k, df in guards.items() if len(df)
           for x in df.loc[~df['passed'].astype(bool), 'key'].astype(str)]
    return out + [f'identity_{rule}:{a}' for a in identity_failed_arms]


def part_step4() -> dict:
    """Step 4 on the lock and the ruled readings: the arms read again, the identity, APL's part and (i) (step4.json)."""
    lock, rd = _require('step4')
    commits = H.code_commits()
    t0 = time.time()
    r = step4_read()
    for nm, df in r['guards'].items():
        _write_csv(df, f'step4_guard_{nm}.csv')
        print(f"step 4 guard {nm}: {bool(df['passed'].all()) if len(df) else 'empty'} {time.time() - t0:.0f} s",
              flush=True)
    bad = failed_settings(r['guards']) + sorted({m['arm'] for m in r['missing']})
    t4, w4 = step4_rows(r, rd, no_class=bad)
    _write_csv(t4, 'step4_arms.csv')
    _write_csv(w4, 'step4_arms_wirings.csv')
    i = letter_i(t4, rd['i_terms'])
    idf = identity_failed(t4, rd['arm_identity'])
    rec = dict(part='step4', script=SCRIPT, i=i, outcomes=['i'] if i['applies'] else [], readings=rd,
               basis=basis_of(rd), no_class=sorted(set(bad) | set(idf)), missing=r['missing'], not_read=NOT_READ_ARMS,
               identity_failed=idf, near_ties=near_ties_step4(t4) + i['near_ties'],
               guards_failed=step4_guards_failed(r['guards'], idf, rd['arm_identity']),
               tables=['step4_arms.csv', 'step4_arms_wirings.csv'] + [f'step4_guard_{k}.csv' for k in r['guards']],
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), lock_sha256=lock.get('sha256'))
    _write('step4.json', rec)
    _provenance('step4', lock, commits, seconds=rec['seconds'], readings=rd, basis=basis_of(rd))
    return {k: rec[k] for k in ('i', 'no_class', 'missing', 'identity_failed', 'guards_failed', 'near_ties', 'seconds')}


# ---------------------------------------------------------------------------
# step 5: the counting's and the reading's parts as leads

def variant_views(table: pd.DataFrame, counts, variant: str, seed_indices: Sequence[int] = M.T_SEEDS,
                  layout=None) -> Dict[str, pd.Series]:
    """A table through the bouton reading with its curve, its noise and its criterion each on or off
    (READING_VARIANTS[`variant`]; off: no curve, no added noise, the dendrites' criterion): the units as M's
    `bouton_reading_views` makes them (the shared 28's boutons, pool 1, the silent dropped; its layout, the lock's),
    each seed index's reading, the mean view over them. 'full' is M's reading, 'without_noise' M's reading without the
    added noise."""
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    spec = READING_VARIANTS[variant]
    reading = R.DEFAULT_READINGS['pn_bouton']
    od = list(M.step_odors())
    fl = M._bouton_flies()
    if layout is None:
        layout = counts if (counts is not None and not isinstance(counts, pd.Series)) else M.bouton_glomeruli()
    X, g = M.units_of(table, counts, layout)
    crit = float(fl.criterion) if spec['criterion'] == 'bouton' else float(M._dendrite_criterion())
    vs = []
    for si in seed_indices:
        U = R.pool_boutons(X, g, reading.pool, reading.subset, R.POOL_SEED + int(si))
        V = R.apply_curve(U, R.set_curve(R.pooled_values([U]), fl, od, reading, int(si))) if spec['curve'] \
            else U.astype(float).copy()
        if spec['noise'] and R.has_trials(fl):
            nm = R._fly_noise_cached(fl, reading.noise, [o for o in od if o in U.columns])
            V = R.add_measurement_noise(V, nm, np.random.default_rng(R.NOISE_SEED + int(si)))
        pop = PF.Population.from_criterion(V, crit, at_or_above=False, name='table', named_units=False, graded=True)
        vs.append(M._views_on_reference(pop))
    return mean_views(vs)


def table_sets() -> Dict[str, List[pd.DataFrame]]:
    """Step 5's table sets in noise units: each fly's own tables (M.fly_tables, the ruled glomeruli) and the mean
    table."""
    return {'fly_own': list(M.fly_tables('noise').values()), 'mean_table': [M.mean_table('noise')]}


def set_terms(tables: Sequence[pd.DataFrame], rung: int, counts: Optional[pd.Series] = None,
              noise: bool = True, variant: Optional[str] = None) -> pd.Series:
    """A table set's terms at one rung: the mean of the tables' views (one table: its views) against the bouton flies.
    Rungs 1 and 2 M's dendrite reading (once, by `counts`), rungs 3 and 4 M's bouton reading (once, by `counts`; without
    the added noise where not `noise`) or `variant`'s."""
    vs = []
    for t in tables:
        if rung in (1, 2):
            vs.append(M.dendrite_reading_views(t, counts if rung == 2 else None))
        elif variant is not None:
            vs.append(variant_views(t, counts if rung == 4 else None, variant))
        else:
            vs.append(M.bouton_reading_views(t, counts if rung == 4 else None, noise=noise))
    return terms_of(mean_views(vs))


def counting_part(fixed: Mapping[str, pd.Series], r2: pd.Series, r4: pd.Series) -> pd.Series:
    """The counting's part per term: the mean of (rung 2 minus rung 1) and (rung 4 minus rung 3)."""
    return 0.5 * ((r2 - fixed['r1']) + (r4 - fixed['r3']))


def fixed_rungs(tables: Sequence[pd.DataFrame]) -> Dict[str, pd.Series]:
    """A set's rungs that no counting changes: rung 1, and rung 3 with and without the added noise."""
    return dict(r1=set_terms(tables, 1), r3=set_terms(tables, 3), r3_no_noise=set_terms(tables, 3, noise=False))


def counted_rungs(tables: Sequence[pd.DataFrame], counts: pd.Series) -> Dict[str, pd.Series]:
    """A set's rungs under a counting: rung 2, and rung 4 with and without the added noise."""
    return dict(r2=set_terms(tables, 2, counts), r4=set_terms(tables, 4, counts),
                r4_no_noise=set_terms(tables, 4, counts, noise=False))


def counting_parts(fixed: Mapping[str, pd.Series], cr: Mapping[str, pd.Series]) -> Dict[str, pd.Series]:
    """The counting's part under each layout (LAYOUTS)."""
    return {'one_layout': counting_part(fixed, cr['r2'], cr['r4']),
            'no_noise': 0.5 * ((cr['r2'] - fixed['r1']) + (cr['r4_no_noise'] - fixed['r3_no_noise']))}


def e142_dendrites() -> List[str]:
    """E142's lock's 29 dendrite glomeruli, in its order (the positions its permutations move)."""
    lk = json.loads((H.HERE / 'experiments' / 'E142_lock.json').read_text())
    return [str(g) for g in lk['glomeruli']['dendrites']]


def e142_counts() -> pd.DataFrame:
    """E142's counts.csv (each calyx's boutons per glomerulus, as E142's step 0 read them)."""
    return pd.read_csv(H.results_dir(E142_EXPERIMENT) / 'counts.csv')


def calyx_counts(calyx: str, counts: Optional[pd.DataFrame] = None) -> pd.Series:
    c = e142_counts() if counts is None else counts
    x = c[c['calyx'] == calyx]
    return pd.Series(x['n_boutons'].astype(int).to_numpy(), index=x['glomerulus'].astype(str).to_numpy())


def permuted_counts(base: pd.Series, glomeruli: Sequence[str], n_perm: Optional[int] = None) -> List[pd.Series]:
    """E142's permuted counts: its permutations (E142_step0.permutations, its N_PERM and seed) of `base` on
    `glomeruli` (E142's 29, in its order; a glomerulus without a count 0); the glomeruli outside keep `base`'s."""
    from experiments import E142_step0 as S0
    gl = list(glomeruli)
    w = base.reindex(gl).fillna(0).astype(int).to_numpy()
    perms = S0.permutations(len(gl))
    if n_perm is not None:
        perms = perms[:int(n_perm)]
    rest = base.drop([g for g in gl if g in base.index])
    return [pd.concat([pd.Series(w[p], index=gl), rest]) for p in perms]


def one_glomerulus_counts(base: pd.Series, glomeruli: Sequence[str]) -> Dict[str, pd.Series]:
    """Each glomerulus of `glomeruli` counted once in turn, the others by `base`."""
    out = {}
    for g in glomeruli:
        c = base.copy()
        c[g] = 1
        out[g] = c
    return out


def step5_guards(sets: Mapping[str, Sequence[pd.DataFrame]], counts: Optional[pd.DataFrame] = None,
                 tol: float = VIEW_TOL) -> dict:
    """The global guards of step 5; RuntimeError (the step stops before anything is written) where one fails: the ruled
    fly glomeruli, E142's counts.csv against M.bouton_counts(), every fly glomerulus among E142's 29, the hemibrain's
    counts as a Series reading as the wiring's own boutons in their order (one layout for every counting compared, the
    lock's DEFINITIONS 'layout'), and this module's reading against M's."""
    fails = []
    if M.FLY_GLOMERULI != FLY_GLOMERULI_RULED:
        fails.append(f"M.FLY_GLOMERULI is {M.FLY_GLOMERULI!r}, the ruling's {FLY_GLOMERULI_RULED!r}")
    hb = M.bouton_counts()
    mine = calyx_counts('hemibrain-first', counts)
    allg = sorted(set(hb.index) | set(mine.index))
    diff = [g for g in allg if int(hb.get(g, 0)) != int(mine.get(g, 0))]
    if diff:
        fails.append(f"E142's counts.csv differs from M.bouton_counts() at {diff[:10]}")
    g29 = set(e142_dendrites())
    outside = sorted({str(g) for t in sets.get('fly_own', []) for g in t.index} - g29)
    if outside:
        fails.append(f"fly glomeruli outside E142's 29: {outside}")
    t = sets['mean_table'][0]
    d_lay = max(views_diff(M.bouton_reading_views(x, hb, noise=nz), M.bouton_reading_views(x, M.bouton_glomeruli(),
                                                                                           noise=nz))
                for x in (t, sets['fly_own'][0] if sets.get('fly_own') else t) for nz in (True, False))
    if not d_lay <= tol:
        fails.append(f"the hemibrain's counts as a Series do not read as the wiring's own boutons ({d_lay}): the "
                     f"countings compared would not share one layout")
    d_full = views_diff(variant_views(t, hb, 'full'), M.bouton_reading_views(t, hb))
    d_nn = views_diff(variant_views(t, hb, 'without_noise'), M.bouton_reading_views(t, hb, noise=False))
    if not (d_full <= tol and d_nn <= tol):
        fails.append(f"this module's reading differs from M.bouton_reading_views ({d_full}, {d_nn})")
    if fails:
        raise RuntimeError('step 5 guards failed: ' + '; '.join(fails))
    return dict(passed=True, view_diff_full=d_full, view_diff_without_noise=d_nn, view_diff_layout=d_lay)


def ladder_identity(sets: Mapping[str, Sequence[pd.DataFrame]], fixed: Mapping[str, Mapping[str, pd.Series]],
                    hb_rungs: Mapping[str, Mapping[str, pd.Series]], tol: float = IDENTITY_TOL) -> Dict[str, float]:
    """The hemibrain's rungs of each table set here against disco's ladders (M.flies_ladders, M.mean_table_ladder;
    noise units, with the added noise): the largest term difference per set; RuntimeError beyond `tol`."""
    ref = {'fly_own': lambda: M.rung_terms(M.flies_ladders('noise', True)[1]),
           'mean_table': lambda: M.rung_terms(M.mean_table_ladder('noise', True))}
    out = {}
    for n in sets:
        mine = pd.DataFrame([fixed[n]['r1'], hb_rungs[n]['r2'], fixed[n]['r3'], hb_rungs[n]['r4']], index=list(RUNGS))
        theirs = ref[n]()
        out[n] = float(np.nanmax(np.abs(mine[list(TERMS)].to_numpy(dtype=float) -
                                        theirs[list(TERMS)].to_numpy(dtype=float))))
    if any(not v <= tol for v in out.values()):
        raise RuntimeError(f"step 5 guards failed: the hemibrain's rungs differ from disco's ladders {out}")
    return out


def _rows_of(parts: Mapping[str, pd.Series], **cols) -> List[dict]:
    return [dict(**cols, layout=lay, term=c, counting=float(p[c])) for lay, p in parts.items() for c in TERMS]


_POOL_STATE: Dict[str, object] = {}


def _perm_job(idx: Sequence[int]) -> List[Tuple[int, Dict[str, Dict[str, Dict[str, float]]]]]:
    """Worker: the counting's parts of the permutations `idx` on every table set (forked state)."""
    st = _POOL_STATE
    out = []
    for i in idx:
        res = {}
        for name, tables in st['sets'].items():
            cp = counting_parts(st['fixed'][name], counted_rungs(tables, st['perms'][i]))
            res[name] = {lay: {c: float(p[c]) for c in TERMS} for lay, p in cp.items()}
        out.append((int(i), res))
    return out


def permuted_parts(sets: Mapping[str, Sequence[pd.DataFrame]], fixed: Mapping[str, Mapping[str, pd.Series]],
                   perms: Sequence[pd.Series], jobs: int = 1) -> pd.DataFrame:
    """The counting's part of every table set under every permuted counting, both layouts (long rows)."""
    _POOL_STATE.update(sets=sets, fixed=fixed, perms=list(perms))
    chunks = [list(range(i, len(perms), max(1, jobs))) for i in range(max(1, jobs))]
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(jobs) as pool:
            res = [x for part in pool.map(_perm_job, chunks) for x in part]
    else:
        res = _perm_job(list(range(len(perms))))
    rows = [dict(key=L._key('perm', name, i, lay, c), table_set=name, perm=i, layout=lay, term=c, counting=v)
            for i, r in sorted(res) for name, by in r.items() for lay, d in by.items() for c, v in d.items()]
    return pd.DataFrame(rows)


def permuted_summary(actual: pd.DataFrame, perm: pd.DataFrame, middle: float = H_MIDDLE) -> pd.DataFrame:
    """Per table set, layout and term: the hemibrain's counting's part, the permuted parts' middle `middle` (its lower
    and upper percentiles), its percentile among them and whether it lies inside."""
    lo_q, hi_q = 50.0 * (1.0 - middle), 50.0 * (1.0 + middle)
    rows = []
    for (name, lay, c), g in perm.groupby(['table_set', 'layout', 'term'], sort=False):
        x = g['counting'].to_numpy(dtype=float)
        x = x[np.isfinite(x)]
        a = actual[(actual['table_set'] == name) & (actual['layout'] == lay) & (actual['term'] == c)]['counting']
        v = float(a.iloc[0]) if len(a) else np.nan
        lo, hi = (float(np.percentile(x, lo_q)), float(np.percentile(x, hi_q))) if len(x) else (np.nan, np.nan)
        rows.append(dict(key=L._key('perm_summary', name, lay, c), table_set=name, layout=lay, term=c, hemibrain=v,
                         n_perm=int(len(x)), lower=lo, upper=hi, percentile=float(np.mean(x < v)) if len(x) else np.nan,
                         inside=(bool(lo <= v <= hi) if np.isfinite(v) and len(x) else None)))
    return pd.DataFrame(rows)


def letter_h(summary: pd.DataFrame, table: str, layout: str, terms: str) -> dict:
    """(h) (H_RULE) under the ruled table set, layout and terms: one letter, each class term's status beside
    ('by_term': 'holds' inside, 'does not hold' outside, 'not read' undefined); near-ties: an (h) that would read
    otherwise under another table set or layout, and a term on which alone it holds."""
    tt = CLASS_TERMS if terms == 'both' else ('strength',)

    def read(tb, ly):
        x = summary[(summary['table_set'] == tb) & (summary['layout'] == ly)] if len(summary) else summary
        cells = {r['term']: _tri(r['inside']) for r in x.to_dict('records')}
        by_term = {c: _status(cells.get(c)) for c in CLASS_TERMS}
        return _all_of([cells.get(c) for c in tt]), by_term
    applies, by_term = read(table, layout)
    others = {f'{tb}|{ly}': read(tb, ly)[0] for tb in TABLE_SETS for ly in LAYOUTS if (tb, ly) != (table, layout)}
    near = [dict(kind='reading', reading=k, applies=v) for k, v in others.items() if v != applies]
    return dict(applies=applies, by_term=by_term, cells={c: _tri_of(v) for c, v in by_term.items()}, table_set=table,
                layout=layout, terms=list(tt), others=others,
                near_ties=near + term_near_ties('h', by_term, applies), rule=H_RULE)


def step5_compute(sets: Mapping[str, Sequence[pd.DataFrame]], counts_csv: Optional[pd.DataFrame] = None,
                  n_perm: Optional[int] = None, jobs: int = 1, ladders: bool = True) -> Dict[str, pd.DataFrame]:
    """Step 5's tables: the one-glomerulus, permuted, male-CNS and reading-part leads on every table set (every counting
    a Series, laid out in the wiring's order; with `ladders`, the hemibrain's rungs checked against disco's first,
    `ladder_identity`, which stops the step where they differ)."""
    hb = M.bouton_counts()
    fixed = {n: fixed_rungs(t) for n, t in sets.items()}
    hb_rungs = {n: counted_rungs(t, hb) for n, t in sets.items()}
    ladder_diff = ladder_identity(sets, fixed, hb_rungs) if ladders else None
    actual = pd.DataFrame([r for n in sets for r in _rows_of(counting_parts(fixed[n], hb_rungs[n]), table_set=n,
                                                              counting_of='hemibrain')])
    one = []
    for n, t in sets.items():
        gl = list(dict.fromkeys(str(g) for x in t for g in x.index))
        base = counting_parts(fixed[n], hb_rungs[n])
        for g, c in one_glomerulus_counts(hb, gl).items():
            cp = counting_parts(fixed[n], counted_rungs(t, c))
            for lay, p in cp.items():
                for term in TERMS:
                    one.append(dict(key=L._key('one_glomerulus', n, g, lay, term), table_set=n, glomerulus=g,
                                    count=int(hb.get(g, 0)), layout=lay, term=term, counting=float(p[term]),
                                    change=float(p[term] - base[lay][term])))
        print(f'step 5 one glomerulus at a time: {n}', flush=True)
    perms = permuted_counts(hb, e142_dendrites(), n_perm)
    perm = permuted_parts(sets, fixed, perms, jobs)
    print(f'step 5 permuted counts: {len(perms)}', flush=True)
    male = []
    for cal in MALE_CALYCES:
        c = calyx_counts(cal, counts_csv)
        for n, t in sets.items():
            gl = sorted({str(g) for x in t for g in x.index})
            for r in _rows_of(counting_parts(fixed[n], counted_rungs(t, c)), table_set=n, calyx=cal):
                r['hemibrain'] = float(actual[(actual['table_set'] == n) & (actual['layout'] == r['layout']) &
                                              (actual['term'] == r['term'])]['counting'].iloc[0])
                r['glomeruli_without_count'] = ';'.join(g for g in gl if int(c.get(g, 0)) == 0)
                r['key'] = L._key('male_cns', cal, n, r['layout'], r['term'])
                male.append(r)
    reading = []
    for n, t in sets.items():
        r2 = hb_rungs[n]['r2']
        for v in READING_VARIANTS:
            r3v, r4v = set_terms(t, 3, variant=v), set_terms(t, 4, hb, variant=v)
            for c in TERMS:
                reading.append(dict(key=L._key('reading_part', n, v, c), table_set=n, variant=v, term=c,
                                    rung3=float(r3v[c]), rung4=float(r4v[c]),
                                    reading=float(0.5 * ((r3v[c] - fixed[n]['r1'][c]) + (r4v[c] - r2[c])))))
    return dict(actual=actual, one=pd.DataFrame(one), perm=perm, summary=permuted_summary(actual, perm),
                male=pd.DataFrame(male), reading=pd.DataFrame(reading), ladder_diff=ladder_diff)


def part_step5(n_perm: Optional[int] = None, jobs: int = 1) -> dict:
    """Step 5 on the lock and the ruled readings: the guards (which stop it), the leads and (h) (step5.json)."""
    lock, rd = _require('step5')
    commits = H.code_commits()
    t0 = time.time()
    sets = table_sets()
    counts = e142_counts()
    guard = step5_guards(sets, counts)
    out = step5_compute(sets, counts, n_perm=n_perm, jobs=jobs)
    names = {'actual': 'step5_hemibrain.csv', 'one': 'step5_one_glomerulus.csv', 'perm': 'step5_permuted.csv',
             'summary': 'step5_permuted_summary.csv', 'male': 'step5_male_cns.csv',
             'reading': 'step5_reading_parts.csv'}
    guard['ladder_diff'] = out['ladder_diff']
    for k, nm in names.items():
        df = out[k]
        if k == 'actual':
            df = df.assign(key=[L._key('hemibrain', a, b, c) for a, b, c in zip(df.table_set, df.layout, df.term)])
        _write_csv(df, nm)
    h = letter_h(out['summary'], rd['h_table'], rd['h_layout'], rd['h_terms'])
    rec = dict(part='step5', script=SCRIPT, h=h, outcomes=['h'] if h['applies'] else [], readings=rd,
               basis=basis_of(rd), guards=guard, guards_failed=[], n_perm=int(out['summary']['n_perm'].max()),
               fly_glomeruli=M.FLY_GLOMERULI, tables=list(names.values()), seconds=round(time.time() - t0, 1),
               host=_host(), time=_now(), lock_sha256=lock.get('sha256'))
    _write('step5.json', rec)
    _provenance('step5', lock, commits, seconds=rec['seconds'], readings=rd, basis=basis_of(rd), jobs=jobs)
    return {k: rec[k] for k in ('h', 'guards', 'n_perm', 'seconds')}


# ---------------------------------------------------------------------------
# the score's call

def _read_part(name: str, lock: Mapping) -> Tuple[Optional[dict], Optional[str]]:
    p = M.results_dir() / f'{name}.json'
    if not p.exists():
        return None, f'{name} has not run (--part {name})'
    rec = json.loads(p.read_text())
    if rec.get('lock_sha256') != lock.get('sha256'):
        return None, f'{name}.json was written on another lock'
    return rec, None


def score_steps_3_5(lock: Mapping) -> dict:
    """The score's call (disco's `part_score`): (g) from step3.json per clause, (i) from step4.json and (h) from
    step5.json, each when written on this lock. 'outcomes' lists the clauses of (g) that hold (g_a1, g_family; never a
    bare (g), the lock's OUTCOME_RULE) and 'h' and 'i' where they apply; 'clauses' each of (g)'s clauses as 'holds',
    'does not hold' or 'not read'; 'waits' why a part is not read; the tables, the runs not saved and 'guards_failed'.
    RuntimeError when none has run."""
    recs, waits = {}, {}
    for p in ('step3', 'step4', 'step5'):
        recs[p], w = _read_part(p, lock)
        if w:
            waits[p] = w
    if all(v is None for v in recs.values()):
        raise RuntimeError(f'steps 3 to 5 have not run: {waits}')
    g = (recs['step3'] or {}).get('g') or dict(why=waits.get('step3'))
    clauses = {c: ((g.get('clauses') or {}).get(c) or NOT_READ) for c in G_CLAUSES}
    h = (recs['step5'] or {}).get('h') or dict(applies=None, why=waits.get('step5'))
    i = (recs['step4'] or {}).get('i') or dict(applies=None, why=waits.get('step4'))
    outcomes = [c for c in G_CLAUSES if clauses[c] == HOLDS] + [k for k, v in (('h', h), ('i', i)) if v.get('applies')]
    near = {p: (r or {}).get('near_ties') for p, r in recs.items() if p != 'step5'}
    near['step5'] = h.get('near_ties')
    return dict(outcomes=outcomes, clauses=clauses, g=g, h=h, i=i, waits=waits,
                tables=[t for r in recs.values() if r for t in r.get('tables', [])],
                readings={p: (r or {}).get('readings') for p, r in recs.items()},
                basis={p: (r or {}).get('basis') for p, r in recs.items()},
                no_class={p: (r or {}).get('no_class') for p, r in recs.items() if p != 'step5'},
                missing=[m for p in ('step3', 'step4') for m in ((recs[p] or {}).get('missing') or [])],
                near_ties=near, guards_failed=[x for r in recs.values() if r for x in (r.get('guards_failed') or [])])


PARTS_CLI: Tuple[str, ...] = ('step3', 'step4', 'step5')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    ap.add_argument('--jobs', type=int, default=1, help='step 5: processes for the permuted counts')
    ap.add_argument('--n-perm', type=int, default=None, help="step 5: the first n of E142's permutations (all: None)")
    a = ap.parse_args(argv)
    out = part_step5(a.n_perm, a.jobs) if a.part == 'step5' else globals()[f'part_{a.part}']()
    print(json.dumps(out, indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

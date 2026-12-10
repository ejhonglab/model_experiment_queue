#!/usr/bin/env python3
"""E170, the calyx's gains fitted in combination, with megamat's co-response held inside the flies' range and the same
fit under strength alone beside (experiment_priorities.md, E170; option B of
notes/fitted_combination_proposal_2026-12-07.md, planned by a Fable subagent, claude-fable-5-2, spawned from atlas
2026-12-07 about 10:10; moved by atlas on Tom's words of 2026-12-07 11:03 and 11:09; code by atlas's Opus code
subagent).

"The family", S (real, P1, P2, M1), T (P3, P4, M2, M3), halves a ('fit') and b ('held'), the readings, the stage loss,
the hold, the bar and the classes are E136's; the start is E139's step-3 arm at pn_inhadd 1000 (`fit_arm_def(1000)`,
E139's saved setting F at that rung); the co-response, its one-fly units and matched response rates are E160's lock's;
the drive, the breadth and the threshold factor are E161's (the drive with the read panel's odors left out, E164's
form); the per-claw threshold is E136's A3 and E163's C arms.

The model (`FitModel`, E136's `ArmModel` with two more coordinates): the family on S with the antennal lobe's additive
term fixed at 1000, five free factors (`COORDS`; 0 is the start, the family's value of each):
- 'aplpn', 'kckc': E136's shared log factors on each wiring's own APL->bouton and KC-KC scales;
- 'power': p, each KC's threshold times (drive / mean drive) ** p (the simulator's `kc_thr_factor`; E161's D arms), the
  drive E161's at the fit's own antennal lobe (`drive_table` at RUNG) over the odors on hand without the read panel's
  (megamat's evaluations keep 27 of the 55 stimuli), the breadth behind APL->KC taken again under the factor by
  E161's pre-pass (`prepass_breadth`, at the family's antennal lobe on the APL16 input, no per-claw threshold);
- 'claw_thr': olfsysm's per-claw threshold in units of E136's CLAW_THR_UNIT (50 Hz), set by rebuilding each wiring
  (E136's claw_thr_check found the in-place setting not exact);
- 'bexp': the exponent k of APL's breadth weighting minus the family's 2 (pyolfsysm.rebuild's `breadth_weights` on
  each claw's normalized APL->KC weight; E161's K0 is k = 0), the weights set in place.
At power 0 and k = 2 the weights are the build's own, byte for byte, and no threshold factor is passed: the start is
E139's step-3 arm exactly. The somatic threshold and the APL->KC scale with its two tied scales are held at every
evaluation by E136's hold of megamat's two response rates (seven parameters, under E136's cap of eight).

The fits (`FITS`), one lane each, E136's Nelder-Mead with its tolerances, its bound and hold penalties, MAXFEV calls
and one restart:
- 'con', the constrained fit: E136's loss plus the excess of the constraint's reading over half a's ceiling, in the
  co-response's one-fly units, where positive (`constrained_loss`); a wall, not a weight: the fitted point is the
  lowest strength loss among the evaluations with no excess (`fitted_point`), and none where none meets the ceiling;
- 'twin': the same five factors under E136's loss alone (the megamat stage error on strength by odor, S's mean views,
  against half a);
- 'perm', the control: the twin's form against half a with odor labels permuted (E136's 20 permutations).
The constraint's reading (`ConstraintReading`): E160's co-response at megamat's somata at matched response rates, by
E160's reading of record (its curve and noise from all four soma flies at the wiring's seed index); on each S wiring
the mean over half a's two soma flies of the model's co-response at each fly's response rate, the mean over S. Every
fly's matched value and the reading at the criterion of record are saved beside at every evaluation, so the other half
is read with no simulation. A lane's first three evaluations are the start and E139's settings B and K at 1000: the
hold starts them from E139's saved held parameters, and their losses must return step 0's values from the saved runs
(`start_values`, E145's start check). A lane prints one liveness line per evaluation (`liveness_line`: the count, the
seconds, the holds met, the memory) and no value.

Parts (CLI `--part`):
- lock (no simulation): experiments/E170_lock.json and results/.../lock.json, byte-identical, with its sha256 of
  contents (E168's rule): the definitions, the ceilings of both halves read from the flies, the first steps, the
  budgets, the saved runs with digests, OPEN_POINTS; commit it before any other part;
- step0 (no simulation): `--tables start` the start values of the three fits' first three evaluations from E139's
  saved runs (step0_start.json; before any fit); `--tables beside` (beside the fits, before any fit's value is read)
  the two losses on the saved settings against both halves on S and on T, E160's rule-2 row for megamat on this split,
  and the written prediction per fit;
- prep: the drive tables at the rung on the eight wirings, before the lanes start;
- rulings (no simulation): the rulings' record (notes/E170_rulings.md; experiments/E170_rulings.json and
  results/.../rulings.json, byte-identical), written once after the identities of record are exact and step 0's beside
  tables are checked, and committed before any fit; fit, determined, read and score refuse without it;
- identity (a few model runs): the start through the fit's path against E139's saved megamat reads on S; the builder
  against E164's power-0.5, E163's 40 Hz and E161's exponent-0 megamat runs at their own held parameters; the drive in
  chunks against E161's one-pass table; the constraint's reading against E160's matched values on the family's saved
  runs; identity.csv and identity.json under the lock's sha256 (a failure stops the fits: outcome (z));
- fit (`--fit con|twin|perm --lane <lane>`): one fit, claimed, resumable from its history (also on another host after
  `--part archive` on the host it leaves), exiting with code EXIT_RESTART after an evaluation once its memory passes
  `--max-rss-gb` (its supervisor restarts it from its history);
- determined, rescore, archive: E136's single-factor returns of a fitted point, every evaluation scored again against
  both halves (no simulation), and the handover (a host's evaluations copied to the model-output archive);
- read: the reads at the fitted points (E136's 28 each), the control's four and the start at the APL16 input;
- score: the classes per fitted point against the family and the start, the control's fall, the constraint's classes,
  the price against the twin (and beside with the claws after the threshold), score_constraint.csv, E143's resampled
  reading and the letter (`part_score`);
- claims, confirm (after the score; the rulings' edit 11): the claims by rule (experiments/E170_claims.json, committed
  as the last commit before the read), then the confirming read once at validation2's sets i and j and the control
  mixtures, against the start;
- variants: variants.csv for the model-output archive's params.csv.

Holds (CLAUDE.md, the entry): Pratyush's hemibrain only, 'first' claws pinned (the family's wirings); no olfsysm change
(every factor is an existing option: E136's scales, `kc_thr_factor`, `claw_thr`, the unscaled APL->KC weights in
place); no input factor changed or searched; no held-out panel in a loss; no dose of KC-KC beyond x5.83; nothing
published.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E170_calyx_gains_fit --part lock
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E170_calyx_gains_fit --part fit --fit con --lane <host>-fit
"""
from __future__ import annotations

import argparse
import contextlib
import gc
import hashlib
import json
import os
import resource
import signal
import socket
import time
from dataclasses import asdict, dataclass
from functools import partial
from pathlib import Path
from typing import Callable, Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E136_stage_population_fit as F
from kcq import harness as H

EXPERIMENT = 'E170_calyx_gains_fit'
SCRIPT = 'experiments/E170_calyx_gains_fit.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E170_lock.json'
PLANNER = ('a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 about 10:10 (option B); the move\'s '
           'definitions by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 11:05, addendum 11:20')
ENTRY = ("experiment_priorities.md item E170 (proposed by atlas's Fable planner, claude-fable-5-2, 2026-12-07 about "
         "10:10, as option B of notes/fitted_combination_proposal_2026-12-07.md; approved by Tom 2026-12-07 11:03 and "
         "11:09 in atlas's terminal; moved and claimed by atlas 2026-12-07 11:22)")
MEASURE = 'strength'
PANEL = 'megamat'
RUNG = 1000.0
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')


@dataclass(frozen=True)
class FitSpec:
    """One of the three fits.

    Attributes:
        name: the fit's short name ('con', 'twin', 'perm').
        arm: its arm's name among E136's arms (`extra_arms`), naming its records and evaluations.
        constrained: whether the constraint's excess enters its loss.
        control: whether it reads half a with odor labels permuted.
        description: in plain words.
    """
    name: str
    arm: str
    constrained: bool
    control: bool
    description: str


FITS: Dict[str, FitSpec] = {s.name: s for s in (
    FitSpec('con', 'E170con', True, False,
            "the constrained fit: strength by odor with megamat's co-response held under half a's ceiling"),
    FitSpec('twin', 'E170twin', False, False, 'the twin: the same five factors under strength by odor alone'),
    FitSpec('perm', 'E170perm', False, True, "the control: the twin's form against odor-permuted flies"),
)}
FIT_OF_ARM: Dict[str, str] = {s.arm: s.name for s in FITS.values()}

# the searched coordinates (0 is the start, the family's value): ln factors (aplpn, kckc), the power p itself, the
# per-claw threshold in units of CLAW_THR_UNIT, the breadth exponent minus the family's
COORDS: Tuple[str, ...] = ('aplpn', 'kckc', 'power', 'claw_thr', 'bexp')
NEW_COORDS: Tuple[str, ...] = ('power', 'claw_thr', 'bexp')
FAMILY_EXP = 2.0
CLAW_THR_UNIT = 50.0
KCKC_LIMIT = 5.83
BOUNDS: Dict[str, Tuple[float, float]] = {
    'aplpn': (float(np.log(1.0 / 30.0)), float(np.log(1.07))),
    'kckc': (float(np.log(0.1)), float(np.log(KCKC_LIMIT))),
    'power': (0.0, 1.0),
    'claw_thr': (0.0, 50.0 / CLAW_THR_UNIT),
    'bexp': (0.0 - FAMILY_EXP, 3.0 - FAMILY_EXP),
}
# the first steps: E139's settings B (APL->bouton x0.155) and K (KC-KC x3.24) at 1000, then power 0.5, 40 Hz and
# exponent 1; Nelder-Mead's first simplex is evaluated in this order after the start
FIRST_STEP: Dict[str, float] = {'aplpn': float(np.log(0.155)), 'kckc': float(np.log(3.24)), 'power': 0.5,
                                'claw_thr': 40.0 / CLAW_THR_UNIT, 'bexp': 1.0 - FAMILY_EXP}
# E139's settings at the rung that the first three evaluations are (the start F, then B, then K)
START_SETTINGS: Tuple[str, ...] = ('F', 'B', 'K')
MAXFEV = 170
# "at a bound" (the entry: the upper ends, the exponent at 0, and E136's rule for the two factors): per coordinate,
# the ends that are bounds and the tolerance (E136's 2 % of a factor's bound and 2 Hz; 0.02 of the power; 2 % of the
# exponent's range, 0.06)
BOUND_ENDS: Dict[str, Tuple[str, ...]] = {'aplpn': ('low', 'high'), 'kckc': ('low', 'high'), 'power': ('high',),
                                          'claw_thr': ('high',), 'bexp': ('low', 'high')}
AT_BOUND_TOL: Dict[str, float] = {'aplpn': float(np.log1p(0.02)), 'kckc': float(np.log1p(0.02)), 'power': 0.02,
                                  'claw_thr': 2.0 / CLAW_THR_UNIT, 'bexp': 0.06}
# the per-claw threshold is set by rebuilding the wiring's simulator (E136's claw_thr_check.json: not exact in place)
CLAW_MODE = 'rebuild'
# the constraint's reading: E160's soma reading at megamat
CO_READING = 'megamat/kc_soma'
HALF_OF: Dict[str, str] = {'a': 'fit', 'b': 'held'}
# the drive's stimuli are computed in chunks of this many (memory; per-stimulus independence checked in part I)
DRIVE_CHUNK = 17
# a lane exits after an evaluation with this code once its memory passes its limit; its supervisor restarts it
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 12.0
IDENTITY_TOL = 1e-9

# per E170 fit: its saved settings in the entry's table (step 0's beside tables): name -> (source, loader key, the
# coordinates it is in E170's form where it is one, its antennal lobe)
TABLE_SETTINGS: Tuple[Tuple[str, str], ...] = (
    ('family', "the unrefitted family (E134's megamat_held)"),
    ('E161:D1', "a KC's threshold scaled to its drive, power 0.5 (E161's D1, the drive over all the odors on hand)"),
    ('E164:D1L', "the same, the read panel's odors left out of the drive (E164's D1L)"),
    ('E161:D2', 'the same form at power 1 (E161 D2)'),
    ('E163:C1_fam', "the per-claw threshold at 40 Hz (E163's C1 at the family's antennal lobe)"),
    ('E161:K0', "APL's breadth exponent at 0 (E161's K0)"),
    ('E139:F_inhadd314', "the family's calyx at the additive term 314 (E139's F_inhadd314)"),
    ('E163:C1_inhadd314', "that calyx with the per-claw threshold at 38 Hz (E163's C1 at inhadd314)"),
    ('E139:F_inhadd1000', "the start: the family's calyx at the additive term 1000 (E139's F_inhadd1000)"),
    ('E139:B_inhadd1000', "E139's setting B at 1000 (APL->bouton x0.155)"),
    ('E139:K_inhadd1000', "E139's setting K at 1000 (KC-KC x3.24)"),
)
# the builder's identities (part I): name -> (saved megamat read's experiment and tag prefix, E170's coordinates, the
# antennal lobe (None: the family's), where its pre-pass is cached)
BUILDER_IDENTITIES: Dict[str, dict] = {
    'E164:D1L': dict(experiment='E164_apl_evenness_stages', tag='D1L_megamat_{w}', z=dict(power=0.5), rung=None,
                     prepass='E164_apl_evenness_stages'),
    'E163:C1_fam': dict(experiment='E163_claw_forms', tag='C1_fam_megamat_{w}', z=dict(claw_thr=40.0 / CLAW_THR_UNIT),
                        rung=None, prepass=None),
    'E161:K0': dict(experiment='E161_kc_specific_gains', tag='K0_megamat_{w}', z=dict(bexp=-FAMILY_EXP), rung=None,
                    prepass=None),
}

DEFINITIONS: Dict[str, str] = {
    'model': ("E136's family on S with the antennal lobe's additive term fixed at 1000 (pn_inhadd 1000, pn_inhsc by "
              "E77's inhsc_for: E139's fit_arm_def(1000)); the start every factor at the family's value: E139's saved "
              "setting F at 1000"),
    'free': ("APL->bouton x1/30 to x1.07 and KC-KC x0.1 to x5.83 (E136's shared log factors on each wiring's own "
             "scales), the power of a KC's drive on its threshold 0 to 1 (E161's D arms), the per-claw threshold 0 to "
             "50 Hz (E136's A3, E163's C arms), the exponent of APL's breadth weighting 0 to 3 (the family's 2)"),
    'held': ("the somatic threshold and the APL->KC scale with its two tied scales, set at every evaluation by E136's "
             "hold of megamat's two response rates"),
    'drive': ("E161's: each KC's mean summed claw input in the response window with APL off over the odors on hand, "
              "at the fit's own antennal lobe (1000), the read panel's odors left out (E164's form)"),
    'breadth': ("the family's own, taken again under the threshold factor by E161's pre-pass; not taken again under "
                "the per-claw threshold or at the rung"),
    'twin_loss': "E136's: the megamat stage error on strength by odor, on S's mean views, against half a",
    'constraint': ("E160's co-response at megamat's somata at matched response rates: on each S wiring the mean over "
                   "half a's two soma flies of the model's co-response at each fly's response rate; the mean over S; "
                   "the reading at the criterion of record saved beside"),
    'ceiling': ("half a's flies' mean co-response plus the most atypical megamat fly's distance (in one-fly units of "
                "all four flies); half b's by the same rule, for the reads; the bare range beside"),
    'constrained_loss': ("the twin's loss plus the excess: the constraint's reading minus the ceiling, in the "
                         "co-response's one-fly units, where positive; a wall, not a weight"),
    'fitted_point': ("the twin's E136's: the best evaluation, each factor returned alone, the 0.010 rule; the "
                     "constrained fit's the lowest loss among the evaluations that meet the ceiling, with the same "
                     "returns, a returned point still meeting the ceiling"),
    'fitted_away': ("a new factor at its start value, or not determined; the upper ends (power 1, 50 Hz, exponent 3), "
                    "the exponent at 0 and E136's rule for the two factors are bounds; KC-KC's x5.83 is Tom's limit"),
    'search': ("E136's Nelder-Mead with its tolerances and its bound and hold penalties, 170 evaluations per fit with "
               "one restart; the constrained fit restarts from its best point that meets the ceiling, or from its "
               "lowest loss if none does"),
    'control': ("the twin's form and loss against half a's flies with odor labels permuted (E136's 20 "
                "permutations); it tests strength only"),
    'a_value': ("a fit's loss, its co-response or its factors at any evaluation after the start's; a lane's liveness "
                "(the evaluation count, the seconds, the holds met, the memory) is not a value"),
}

# the classes, outcomes and their chances, as the entry fixes them (the planner's estimates)
CLASSES: Dict[str, str] = {
    'per_point': "E136's classes with E139's price, on T against half b, against the start and against the family",
    'control_fall': ("from the start, on T, against the permuted held-out half; the twin has no class if its own fall "
                     "from the start is not larger; E136's 0.040 and E145's 0.050 beside"),
    'meets_where_fitted': "the fitted point's reading on S against half a has no excess",
    'inside_where_read': ("at megamat's somata on T against half b, at matched response rates, the point is above the "
                          "most atypical fly's distance on fewer than three of the four wirings (E160's class)"),
    'price': ("the constrained point's megamat stage error on T against half b minus the twin's, wiring by wiring; "
              "within the bar under twice its standard error over wirings (E136's, so 0.020 or more), with no stage "
              "above the twin's by more than that stage's spread"),
    'near_tie': ("a name that differs between matched response rates and the criterion of record, or that returns on "
                 "under 0.8 of the resamples; given with its share"),
    'no_class': "a point outside a realism band on a wiring, at a bound on a determined factor, or with a failed hold",
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'c', 'd', 'b', 'a')
OUTCOMES: Dict[str, str] = {
    'z': 'an identity fails; it stops at the lock',
    'c': 'the ceiling is not met inside the ranges: no evaluation meets it',
    'd': "met on the fit half's flies only: met where fitted and not inside where read",
    'b': 'met at a price: met and inside where read, with a price beyond the bar, a band left or a bound',
    'a': 'a candidate: met, inside where read, the price within the bar, every band kept, no bound',
    'e': "the twin's new factors: fitted away or not determined, or the drive's power determined near 1",
    'f': "the twin's class against the start and the control",
    'g': "the co-response where nothing was fitted to it: validation2's baseline six, sets i and j and the control "
         "mixtures beside",
    'h': 'the APL16 panel: strength, all views, its co-response, the bands and the APL-effect statistics',
    'i': "which factors carry the constraint, from the constrained point's returns",
    'j': "the control's fall beside 0.040 and 0.050",
    'k': "Yang's answer, and the point under her reading",
}
CHANCES: Dict[str, str] = {'z': '1 in 20', 'c': '9 in 20', 'd': '1 in 10', 'b': '3 in 10', 'a': '1 in 10',
                           'e': 'fitted away or not determined 4 in 5; the power near 1 1 in 5', 'f': 'about 1 in 10'}
# the written prediction per fit (the entry's estimates, quoted; step 0 writes it before any fit's value is read)
PREDICTION: Dict[str, str] = {
    'con': ("the planner's: the ceiling not met inside the ranges 9 in 20, met at a price 3 in 10, met on the fit "
            "half's flies only 1 in 10, a candidate 1 in 10; expected to rise above the twin, the rise being the price "
            "of removing the excess; the start is expected near 6 units at matched response rates, the two forms "
            "that moved it reached 4.4 to 5.9"),
    'twin': ("may fall about 0.02 below the start; its new factors fitted away or not determined 4 in 5, the drive's "
             "power determined near 1 1 in 5; that it adds and holds about 1 in 10"),
    'perm': "its fall from the start beside E136's 0.040 and E145's 0.050",
}
NAMED_HARD_TO_DEFEND: Tuple[str, ...] = (
    'thresholds that differ 51 times among KCs at power 0.5 and 316 times at power 1 (the family\'s 9.0)',
    'APL->KC at 4.1 to 7.5 times the family\'s under a 40 Hz threshold (response rate rho with APL on left its band '
    'on P1 and P3)',
    'KC-KC at x5.83, a scale of 134 to 269 against the family\'s 23 to 46, with no named carrier in the calyx',
    'the additive term at 1000 (the mixtures\' rise at the top of the flies\' range, E168; the KCs nearly silent at '
    'low '
    'concentration on estimated input, E139)',
    "about seven tenths of APL's inhibition at the boutons, against the connectome's 0.105",
)

# the places where the entry is silent and this code chose (point / chosen / why), for atlas's planner before any fit
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='claws_in_loss', point="which claws the loss's claw stage reads under a per-claw threshold",
         chosen="the claws before the threshold (E90's claw_inputs), as E136's A3 read its claws in its loss; the "
                "claws after the threshold are saved beside at the megamat reads",
         why="E136's convention for the same option; the claw regions' curve is set on the pooled values"),
    dict(id='claw_rebuild', point='how the per-claw threshold is set at an evaluation',
         chosen="by rebuilding each wiring's simulator with claw_thr (E136's 'rebuild' mode), four builds per new "
                "value",
         why="E136's claw_thr_check.json (hal 2026-11-24 16:01, and disco's) reads the in-place setting not exact: "
             "3839 responses differ on real at 40 Hz"),
    dict(id='co_reading_flies', point="whose curve and noise the constraint's reading reads the model's somata with",
         chosen="E160's reading of record: all four megamat soma flies' curve and noise at the wiring's seed index "
                "(E160's model_population); half a gives only the two matched response rates and the ceiling",
         why="the identity with E160's matched values on saved runs; at matched rates the curve plays no part (the "
             "criterion is a quantile), the noise does, and E160's lock fixes it"),
    dict(id='ceiling', point="the ceilings' numbers",
         chosen="half a (2022-10-10/1, low; 2022-10-11/1, high): mean 1.9717 + 0.2485 (1.476 one-fly units of "
                "0.1684) = 2.2202; half b (2022-10-10/2, low; 2022-11-10/1, high): 1.8916 + 0.2485 = 2.1401; the "
                "flies' range 1.745 to 2.057 (the lock's constraint.ceilings hold the exact values)",
         why="the entry's rule with E160's flies (the atypical distance from all four flies, the same for both "
             "halves); the proposal's 2.18 used the four flies' mean"),
    dict(id='start_check', point="how the first three evaluations return step 0's values",
         chosen="the hold's memory is seeded with E139's saved held parameters of F, B and K at 1000 on each S wiring "
                "(as log factors over E134's held point), so the hold's first simulation of each is E139's run; the "
                "loss, each stage's error and the constraint's reading must match step 0's to E136's 6e-5, else the "
                "lane stops",
         why="E145's start check; E139's reads were held by E77's bisection, the fit holds by E136's secant, which "
             "accepts a run within 0.5 % of its target, so a seeded start reproduces E139's run exactly"),
    dict(id='new_bounds', point="the new coordinates' scales and bound penalty",
         chosen="power and the exponent linear (0 to 1; 0 to 3 as k - 2), the per-claw threshold in units of 50 Hz "
                "(0 to 1); E136's overshoot penalty, one one-fly unit per 0.1 of a coordinate, on every coordinate",
         why="the entry's ranges in E136's form (A3's unit for the threshold); the first steps 0.5, 0.8 and -1 are "
             "of the size of E136's log steps"),
    dict(id='at_bound', point="'at a bound' for the new factors",
         chosen="power at 0.98 or more, the per-claw threshold at 48 Hz or more (E136's 2 Hz), the exponent at 0.06 "
                "or less or 2.94 or more (2 % of its range); APL->bouton and KC-KC within 2 % of either bound (E136's; "
                "KC-KC's upper bound is Tom's x5.83); power 0 and 0 Hz are the start, fitted away and not bounds",
         why="the entry names the ends; the tolerances are E136's in kind"),
    dict(id='determined_con', point="the 0.010 rule for the constrained fit",
         chosen="a factor is not determined when its return raises the constrained loss by under 0.010 and the "
                "returned point still meets the ceiling; the point with every such factor returned is classed when "
                "its loss is within 0.010 and it meets the ceiling",
         why="'a returned point must still meet the ceiling'; a factor whose return leaves the ceiling carries the "
             "constraint (outcome (i))"),
    dict(id='budget', point='what counts toward 170 evaluations',
         chosen="E136's maxfev: 170 calls of the loss per fit, the restart included, a revisited point counted; the "
                "restart (half the first steps) when 15 or more are left",
         why="E136's semantics, so that a resumed fit retraces the same calls"),
    dict(id='drive_chunks', point="the drive at the rung over the 55 stimuli on hand",
         chosen="computed in chunks of 17 stimuli (E161's drive_table did one pass); the chunked drive at the "
                "family's antennal lobe must equal E161's one-pass table exactly on the hemibrain (part I)",
         why="memory on atlas's 14 GB lane; with APL off a stimulus's claw input does not depend on the others"),
    dict(id='drive_params', point="the parameters the drive at the rung is run at",
         chosen="each wiring's APL16 fit's parameters (E161's drive_table), APL off, pn_inhadd 1000 and pn_inhsc as "
                "the arm's",
         why="with APL off the claws' input does not depend on the KCs' parameters; only the antennal lobe changes"),
    dict(id='prepass', point="the breadth under the threshold factor",
         chosen="E161's prepass_breadth (the base at the family's antennal lobe on the APL16 input, no per-claw "
                "threshold), cached per wiring, power, read panel and rung in results/.../prepass/; at power 0 the "
                "family's breadth itself, no pre-pass",
         why="the entry's 'not taken again under the per-claw threshold or at the rung'"),
    dict(id='restart', point="where each fit restarts",
         chosen="the constrained fit from its best evaluation that meets the ceiling, else its lowest constrained "
                "loss; the twin and the control from their lowest loss (E136's); the restart's point kept in "
                "fit_restart_<arm>.json",
         why="the entry; E136's record so that a resumed fit restarts where it did"),
    dict(id='no_meeting', point="the constrained fit's records when no evaluation meets the ceiling",
         chosen="no fitted point, no returns and no reads at it; fit_<arm>.json gives the lowest excess reached and "
                "its evaluation, which is archived",
         why="outcome (c): 'the note gives the lowest excess reached and the strength error there'"),
    dict(id='control_reading', point="the constraint's reading in the control",
         chosen="computed and saved at every evaluation, steering nothing",
         why="cheap, and the rescore reads it beside; a permutation leaves the flies' co-response unchanged"),
    dict(id='memory', point="atlas's supervisor",
         chosen="the lane exits with code 75 after an evaluation once its memory passes 12 GB and is restarted from "
                "its history; the history is written atomically; a SIGTERM (the meshing guard) keeps the claim",
         why="the entry's supervisor; a restart retraces through the history with no simulation"),
    dict(id='prediction', point="the written prediction per fit",
         chosen="the entry's estimates quoted (PREDICTION), written by step 0's beside part before any fit's value is "
                "read",
         why="the entry gives the planner's odds; a planner may replace them before then"),
    dict(id='reads_drive', point="the reads' drive",
         chosen="at the rung, each read panel's odors left out (validation2's, the mixtures' sessions, the APL16 "
                "panel's), its own pre-pass per panel",
         why="the entry: 'no held-out read is set by its own odors'"),
)


# the rulings on the lock's open points (notes/E170_rulings.md, before any fit), pasted verbatim; recorded by
# `--part rulings` in experiments/E170_rulings.json (the same bytes in results/) before any fit
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E170_rulings.json'
RULINGS_NOTE = 'notes/E170_rulings.md'
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 13:43'
RULINGS: Optional[Dict[str, object]] = dict(
    source=("notes/E170_rulings.md, 'Before the first fit: the lock's open points' (planned by " + RULINGS_PLANNER
            + ", before any fit started and from no fit's value), with its section 'The edits' (applied by atlas's "
            "Opus code subagent)"),
    lock=("the lock stands byte for byte (content sha256 e11b66cc5136..., file sha256 687709c7ac97...), and step 0's "
          "start values and the identities with it; where a ruling makes a line of the lock precise, adds to it or "
          "replaces it (the prediction, the lanes), the ruling is of record"),
    entry=("no class, outcome, threshold, range, first step or budget of the entry changes; three of its lines on the "
           "saved co-responses are corrected from E160's table and its estimates of time are revised; nothing is "
           "chosen, no gate, guard, yardstick or base is adopted, and Yang's two questions stay open"),
    points={
        'claws_in_loss': ("stands: the claws before the threshold, as E136's A3 and E163's ruling 5; made precise at "
                          "the score: for a fitted point with a per-claw threshold the megamat stage error on T and "
                          "the price are also given with the claws read after it, and a 'within the bar' that differs "
                          "is a near-tie"),
        'claw_rebuild': ("stands: E136's check reads the in-place setting not exact, and E136's rule then rebuilds"),
        'co_reading_flies': ("stands, named: the entry asks for E160's reading and its identity (exact to 4.4e-16); "
                             "half b's two flies so enter the constraint by the reading's noise, by the one-fly unit "
                             "and by the most atypical fly's distance, and 'inside where read' is held out in its "
                             "wirings, its response rates and its ceiling's mean, not in the reading's noise"),
        'ceiling': ("stands: 2.2202 for half a and 2.1401 for half b are of record (the entry's 2.18 was arithmetic on "
                    "the four flies' mean); named: half b's is the stricter (the start stands 3.33 units over half "
                    "a's on S and 4.51 over half b's on the same runs)"),
        'start_check': ("stands, made precise: a failed start check stops that lane only and is posted in chat.md; "
                        "a planner says whether it is (z) before any lane goes on from it"),
        'new_bounds': 'stands',
        'at_bound': 'stands',
        'determined_con': "stands, with 'meets the ceiling' as ruled (departures, meets_and_the_holds)",
        'budget': 'stands',
        'drive_chunks': ("stands; its identity of record is still to be written: identity.csv holds the comparison "
                         "of 12:01 (-1, made before 3dfe193); no fit starts before part I returns 0 there"),
        'drive_params': 'stands',
        'prepass': ("stands; named: the factor's drive is taken at the rung and the pre-pass's base at the family's "
                    "antennal lobe, as the entry's line has it"),
        'restart': "stands, with 'meets the ceiling' as ruled",
        'no_meeting': ("stands, made precise: under (c) the twin and the control still take their returns, reads "
                       "(40) and score; the lowest excess is given among the evaluations with both holds met, and "
                       "over all evaluations beside"),
        'control_reading': 'stands',
        'memory': ("stands, made precise: the limit holds on every host, so every lane runs under a loop that starts "
                   "it again on exit code 75"),
        'prediction': ("changed: the prediction of record is this record's (prediction); the lock's and "
                       "prediction.json's text stays as first written at 11:54 and is quoted as such"),
        'reads_drive': ("stands; named: with a power above 0 a fitted point's KC thresholds differ by read panel "
                        "(E164's form), and megamat's read on T has the fit's own"),
    },
    departures=dict(
        meets_and_the_holds=("made precise: an evaluation meets a ceiling where its reading has no excess and both "
                             "response rates are held on all four wirings (E136's hold, within 0.5 %); a co-response "
                             "from a missed hold is not at the operating point and does not count (E163's ruling "
                             "15); so the constrained fit's point, its restart, its returns and (c) read 'meets' so; "
                             "the search's loss is unchanged; evaluations with no excess and a missed hold are "
                             "counted beside"),
        identities_of_record=("made precise: the constraint's reading on eight wirings, the start on S's four, each "
                              "of the builder's three on S's four, the drive on the hemibrain, every row 0 in "
                              "identity.csv under the lock's sha256; require_identity reads the table, not the "
                              "flag"),
        step0_committed=("made precise: step 0 is committed by digest in this record; its beside tables were written "
                         "from a checkout recorded dirty (6058350), so they are run again and must return the "
                         "digests below, with the uncommitted paths recorded"),
        values_first_read=("made precise: a lane is watched by its liveness lines to its end; a fit's values are "
                           "first read when its record (fit_<arm>.json) is written, and the first reading of the "
                           "classes is the score's"),
        letter_and_holds=("made precise: a T wiring whose megamat read misses its hold counts as above the ceiling; "
                          "(a) needs both fitted points classed, so a point with a failed hold reads (b) at best"),
        ceiling_is_one_sided=("as the entry defines it; beside: each half's floor (its mean minus the same distance, "
                              "1.7232 and 1.6430) and a mark 'below the flies' range' for a point under it; the mark "
                              "names nothing"),
        halves_offset=("named: at the start 'inside where read' asks a fall of 3.92 units on T against half b (its "
                       "second lowest wiring) where the wall asks 3.33 on S against half a; beside every letter the "
                       "reading and the excess of the start, the twin's point and the constrained point on S and on "
                       "T against each half, and the number of the constrained fit's evaluations that meet both "
                       "halves' ceilings on S with the lowest strength among them (a description: no point, no read)"),
        resampled_reading=("the score as coded lacks E145's resampled reading (E143's 1,000 resamples), which the "
                           "entry's score and near-tie ask for: added before the score is first run"),
        confirming_readings=("(g) as coded reads validation2's baseline six; its sets i and j and the control "
                             "mixtures are E160's confirming readings and open only with this experiment's own "
                             "committed claims, once, after the score, by E161's ruling of 2026-12-03 16:50, "
                             "section 2, against the start"),
        lanes=("the lock's lanes are not a definition: the lane plan in the entry's Status is of record, and a fit "
               "moves between hosts by its history after --part archive"),
    ),
    prediction=dict(
        written=("2026-12-07, before any fit started, with step 0's table of saved runs and E160's table in view; "
                 "the planner's estimates"),
        corrected=("the start's co-response error is 5.10 one-fly units at matched response rates (E160's table; the "
                   "family 7.09), not 'near 6'; the lowest saved setting there is 2.95 (E136's A4), not 4.42"),
        con=("the ceiling not met with both rates held inside the ranges 8 in 20; met on the fit half's flies only "
             "6 in 20; met at a price 4 in 20; a candidate 1 in 20; an identity fails 1 in 20; where met, expected "
             "above the twin by more than the bar (a 40 Hz threshold alone cost 0.05 on S against half a)"),
        twin=("as first written: may fall about 0.02 below the start; its new factors fitted away or not determined "
              "4 in 5, the drive's power determined near 1 1 in 5; that it adds and holds about 1 in 10"),
        perm="as first written: its fall from the start beside E136's 0.040 and E145's 0.050",
        first=("the lock's: not met 9 in 20, met at a price 3 in 10, met on the fit half's flies only 1 in 10, a "
               "candidate 1 in 10, an identity fails 1 in 20"),
    ),
    seen=dict(
        step0_start_json='285dc3c0034850cea983173fcbba372c97fd550a67d56c33239d4427543bb4fb',
        step0_table_csv='51cdf0fd6b5cb2f3952ebd0709cf31a1a5336d487a9c3b2ea4c64e024da40291',
        step0_rule2_csv='7279c8bffce3581d59b04a7216eb629a0f932b347cda25ff38577297a271e845',
        prediction_json='3c44529316de2153013ae5e4cfaa4dce811116172a8d339c708fead0ee99eb84',
        e160_part_m_classes_csv='ae4295e2c95237d1cdb655db3f75017c565206e8c2fe70b9235d6909d3417e96',
    ),
)


# ---------------------------------------------------------------------------
# folders and small helpers

DIRS: Dict[str, Path] = {}       # 'results', 'local', 'archive' in tests


def out_dir() -> Path:
    """<shared>/results/E170_calyx_gains_fit/ (created)."""
    d = DIRS['results'] if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E170_calyx_gains_fit/[<part>/] (created)."""
    d = DIRS['local'] if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = d / part if part else d
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E170_calyx_gains_fit/."""
    return DIRS['archive'] if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def read_dirs() -> List[Path]:
    """Where the reads' runs are: outputs/.../read/, then the archive's."""
    return [local_dir('read'), archive_dir() / 'read']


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
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.ndarray):
        return [_jsonable(v) for v in x.tolist()]
    if isinstance(x, Path):
        return str(x)
    return x


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1, default=str) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text()) if path.exists() else {}


def _write_csv(df: pd.DataFrame, path: Path) -> Path:
    """`df` to `path` atomically (a temporary file renamed), so that a stopped process never leaves it truncated."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _sha(x) -> str:
    return hashlib.sha256(np.ascontiguousarray(np.asarray(x, dtype='<f8')).tobytes()).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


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


def peak_rss_gb() -> float:
    """This process's peak resident memory (GB)."""
    return float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) / 1024 ** 2


def fly_key(fly: str) -> str:
    """A fly's name as a column suffix ('2022-10-10/1' -> '2022-10-10_1')."""
    return str(fly).replace('/', '_')


def _e160():
    from experiments import E160_coresponders as E160
    return E160


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


def _e139():
    from experiments import E139_normalization_ladder as E139
    return E139


class MemoryRestart(RuntimeError):
    """A lane's memory passed its limit after an evaluation: the process exits with EXIT_RESTART, to be restarted
    from its history."""


# ---------------------------------------------------------------------------
# the coordinates (pure)

def coord_value(k: str, v: float) -> float:
    """A coordinate's value as reported: the factor for aplpn and kckc, the power, the per-claw threshold in Hz, the
    breadth exponent k."""
    if k in ('aplpn', 'kckc'):
        return float(np.exp(v))
    if k == 'power':
        return float(v)
    if k == 'claw_thr':
        return CLAW_THR_UNIT * float(v)
    if k == 'bexp':
        return FAMILY_EXP + float(v)
    raise ValueError(f'{k=}')


def clip_coords(zv: Sequence[float]) -> Tuple[Tuple[float, ...], float]:
    """COORDS' values clipped to BOUNDS and the bound penalty (E136's: one one-fly unit per BOUND_PENALTY_PER of
    overshoot, summed over the coordinates)."""
    zc, over = [], 0.0
    for k, v in zip(COORDS, zv):
        lo, hi = BOUNDS[k]
        c = float(min(max(float(v), lo), hi))
        over += abs(float(v) - c)
        zc.append(c)
    return tuple(zc), float(over / F.BOUND_PENALTY_PER)


def at_bound(z: Mapping[str, float], keys: Optional[Sequence[str]] = None) -> List[str]:
    """The coordinates of `keys` (default COORDS) at a bound (BOUND_ENDS, AT_BOUND_TOL): e.g. 'power high'."""
    out = []
    for k in (COORDS if keys is None else keys):
        lo, hi = BOUNDS[k]
        v, tol = float(z[k]), AT_BOUND_TOL[k]
        if 'low' in BOUND_ENDS[k] and v - lo <= tol:
            out.append(f'{k} low')
        if 'high' in BOUND_ENDS[k] and hi - v <= tol:
            out.append(f'{k} high')
    return out


def setting_coords(setting: str) -> Tuple[float, ...]:
    """The coordinates of one of E139's settings at RUNG in E170's form (E139's `point_z`: aplpn and kckc; the new
    factors at their start)."""
    pz = _e139().point_z(setting, RUNG)
    z = dict(aplpn=float(pz['aplpn']), kckc=float(pz['kckc']), power=0.0, claw_thr=0.0, bexp=0.0)
    return tuple(z[k] for k in COORDS)


def first_simplex() -> np.ndarray:
    """Nelder-Mead's first simplex: the start, then the start plus each first step (E136's `run_nm`)."""
    x0 = np.zeros(len(COORDS))
    steps = np.array([FIRST_STEP[k] for k in COORDS], dtype=float)
    return np.vstack([x0] + [x0 + steps[i] * np.eye(len(x0))[i] for i in range(len(x0))])


# ---------------------------------------------------------------------------
# the constraint (pure; the tests plant values)

def matched_coresponse(values: pd.DataFrame, fly_rates: Mapping[str, float]) -> Dict[str, dict]:
    """The model's co-response at each fly's response rate (E160's `matched_criterion`, `responses`, `co_response`,
    `fly_rate`, as E160's `model_stats` reads them): per fly, the matched criterion, the rate attained and the model's
    co-response."""
    E160 = _e160()
    out = {}
    for f, r in fly_rates.items():
        cm = E160.matched_criterion(values.to_numpy(), float(r))
        out[str(f)] = dict(criterion=float(cm), rate=float(E160.fly_rate(values, cm)),
                           co=float(E160.co_response(E160.responses(values, cm))))
    return out


def ceiling_of(fly_co: Mapping[str, float], half: Sequence[str]) -> dict:
    """The ceiling of one half: the mean co-response of the half's flies plus the most atypical fly's distance from
    the other flies' mean among all the flies of `fly_co` (E160's `one_fly_unit` and the largest leave-one-out
    distance), with the unit, that distance (also in units), the half's mean and the flies' bare range beside."""
    from kcq import population_fit as P
    names = list(fly_co)
    co = np.asarray([float(fly_co[f]) for f in names])
    unit = float(P._one_fly_unit(co[:, None]))
    atyp = float(np.max(np.abs(P._loo_diffs(co[:, None])[:, 0])))
    miss = [f for f in half if f not in fly_co]
    if miss or not half:
        raise ValueError(f'the half names flies without a co-response: {miss}')
    m = float(np.mean([float(fly_co[f]) for f in half]))
    return dict(ceiling=m + atyp, half_mean=m, atyp=atyp, atyp_units=atyp / unit, unit=unit, flies=list(half),
                range=[float(co.min()), float(co.max())], flies_mean=float(co.mean()))


def excess_of(reading: float, ceiling: float, unit: float) -> float:
    """The constraint's excess: (reading - ceiling) / unit where positive, else 0 (NaN for a NaN reading)."""
    if not np.isfinite(reading):
        return float('nan')
    return float(max(0.0, (float(reading) - float(ceiling)) / float(unit)))


def constrained_loss(loss: float, excess: float) -> float:
    """The constrained loss: the twin's loss plus the excess (a wall: zero inside, steering only outside)."""
    return float(loss) + float(excess)


def _truthy(x) -> bool:
    """A flag as read back from a CSV (a bool, or its text)."""
    return str(x).strip().lower() in ('true', '1', '1.0')


def holds_met_row(row: Mapping) -> bool:
    """Whether both response rates were held on every wiring of an evaluation's row (every 'hold_ok_<wiring>' true; a
    row without such columns reads as held)."""
    return all(_truthy(v) for k, v in row.items() if str(k).startswith('hold_ok_'))


def no_excess(row: Mapping, half: str = 'a') -> bool:
    """Whether an evaluation's reading against `half` has no excess over that half's ceiling (finite, not above 0)."""
    v = float(row[f'excess_{half}'])
    return bool(np.isfinite(v) and v <= 0.0)


def meets(row: Mapping, half: str = 'a') -> bool:
    """Whether an evaluation meets a half's ceiling as ruled (notes/E170_rulings.md, 'meets the ceiling needs both
    response rates held'): its reading has no excess (`no_excess`) and both response rates are held on every wiring
    (`holds_met_row`; a row without hold columns reads as before)."""
    return no_excess(row, half) and holds_met_row(row)


def meets_counts(hist) -> Dict[str, int]:
    """The numbers of evaluations with no excess against half a, with no excess and a missed hold, and with a missed
    hold (the rulings' counts beside the constrained fit's point)."""
    rows = _rows(hist)
    return dict(n_no_excess=int(sum(no_excess(r) for r in rows)),
                n_no_excess_missed_hold=int(sum(no_excess(r) and not holds_met_row(r) for r in rows)),
                n_missed_hold=int(sum(not holds_met_row(r) for r in rows)), n_meets=int(sum(meets(r) for r in rows)))


def _rows(hist) -> List[dict]:
    return hist.to_dict('records') if isinstance(hist, pd.DataFrame) else [dict(r) for r in hist]


def fitted_point(hist, constrained: bool) -> Optional[dict]:
    """A fit's best evaluation: the lowest loss ('loss_sim': strength with the holds' penalty; the control's the
    permutations' mean), among the evaluations that meet half a's ceiling for the constrained fit (None where none
    does); the earlier on a tie."""
    rows = _rows(hist)
    if constrained:
        rows = [r for r in rows if meets(r)]
    if not rows:
        return None
    return min(rows, key=lambda r: (float(r['loss_sim']), int(r['eval'])))


def lowest_excess(hist, held_only: bool = True) -> Optional[dict]:
    """The evaluation with the lowest excess over half a's ceiling (then the lowest loss), among the evaluations with
    both holds met (`held_only`, the ruling's) or over all of them (beside): the constrained fit's record where none
    meets it."""
    rows = [r for r in _rows(hist) if np.isfinite(float(r['excess_a'])) and (holds_met_row(r) or not held_only)]
    if not rows:
        return None
    return min(rows, key=lambda r: (float(r['excess_a']), float(r['loss_sim']), int(r['eval'])))


def restart_row(hist, constrained: bool) -> dict:
    """The evaluation a fit restarts from: the constrained fit's best that meets the ceiling, else its lowest
    constrained loss; the twin's and the control's lowest loss (E136's)."""
    rows = _rows(hist)
    if constrained:
        best = fitted_point(rows, True)
        if best is not None:
            return best
        return min(rows, key=lambda r: (float(r['loss_fit']), int(r['eval'])))
    return min(rows, key=lambda r: (float(r['loss_sim']), int(r['eval'])))


def liveness_line(fit: str, i, seconds: float, holds_met: int, n_holds: int, rss: float, peak: float,
                  what: str = 'eval') -> str:
    """One evaluation's liveness line: the count, the seconds, the holds met and the memory, and no value."""
    return (f'E170 {fit} {what} {i}: {seconds:.0f} s, holds met {int(holds_met)}/{int(n_holds)}, memory {rss:.1f} GB '
            f'(peak {peak:.1f} GB), {_now()}')


def outcome_letter(identity_failed: bool, any_meets: bool, met_where_fitted: Optional[bool],
                   inside_where_read: Optional[bool], price_within_bar: Optional[bool], bands_kept: Optional[bool],
                   at_bound_determined: Optional[bool], both_classed: Optional[bool] = True) -> str:
    """The first of (z), (c), (d), (b), (a) that applies (the entry's order): (z) an identity failed; (c) no evaluation
    met the ceiling (both rates held, `meets`); (d) met where fitted and not inside where read; (b) met and inside where
    read with a price beyond the bar, a band left, a bound on a determined factor, or not both fitted points classed
    (the rulings: a point with a failed hold reads (b) at best); (a) otherwise."""
    if identity_failed:
        return 'z'
    if not any_meets or met_where_fitted is False:
        return 'c'
    if not inside_where_read:
        return 'd'
    if not price_within_bar or not bands_kept or at_bound_determined or not both_classed:
        return 'b'
    return 'a'


# ---------------------------------------------------------------------------
# E136 in this experiment's folders, with the fits' arms

def rung_kws(rung: Optional[float] = RUNG) -> Dict[str, float]:
    """The antennal lobe's model kwargs at a rung (E139's `fit_arm_def`: pn_inhadd and pn_inhsc); {} for None, the
    family's."""
    if rung is None:
        return {}
    return dict(_e139().fit_arm_def(float(rung)).kws)


def arm_defs() -> List[object]:
    """The three fits' arms as E136 `Arm`s: E139's step-3 arm at RUNG with COORDS searched."""
    base = _e139().fit_arm_def(RUNG)
    return [F.Arm(s.arm, f'E170 {s.name}: {s.description} (at pn_inhadd {RUNG:g})', COORDS, dict(base.kws))
            for s in FITS.values()]


@contextlib.contextmanager
def context() -> Iterator[object]:
    """E136 on the adopted measure (E139's `e136`) with its fit records, evaluations and archived evaluations in this
    experiment's folders (`paths`) and the three fits' arms among its arms (`extra_arms`)."""
    with _e139().e136() as F_, F_.paths(out=out_dir(), local=local_dir(), archive=archive_dir()), \
            F_.extra_arms(*arm_defs()):
        yield F_


# ---------------------------------------------------------------------------
# the KC factors: the drive, the threshold factor, the breadth and the APL->KC weights

_DRIVE: Dict[tuple, Dict[str, pd.DataFrame]] = {}


def drive_keep(panel: str) -> List[str]:
    """The stimuli of the odors on hand kept for a read panel's drive (E161's `kept_stimuli` without the panel's
    odors, E164's form); RuntimeError if a kept stimulus is one of them."""
    E161 = _e161()
    st = E161.on_hand()[1]
    od = E161.panel_abbrevs(panel)
    keep = E161.kept_stimuli(st, od)
    ab = dict(zip(st['key'].astype(str), st['abbrev'].astype(str)))
    bad = [k for k in keep if ab[str(k)] in set(od)]
    if bad:
        raise RuntimeError(f"the drive for {panel} would hold its odors: {bad}")
    return keep


def compute_drive_table(wiring: str, kws: Mapping[str, float], chunk: int = DRIVE_CHUNK) -> Dict[str, pd.DataFrame]:
    """E161's `drive_table` at the antennal lobe of `kws` ({} the family's), run in chunks of `chunk` stimuli: each
    KC's summed claw input on the odors on hand with APL off ('win' the response window, 'evoked' the window minus the
    settled pre-odor window), the family on the combined input at the wiring's APL16 fit's parameters (with APL off the
    claws' input does not depend on the KCs' parameters). Returns {'win', 'evoked'}: KCs x stimulus keys."""
    from experiments import E134_population_baseline as B
    from experiments import E83_cross_wiring_fit as E83
    E161 = _e161()
    X, _ = E161.on_hand()
    p = dict(E83.saved_fit(wiring)['p'])
    parts: Dict[str, list] = {'win': [], 'evoked': []}
    for j0 in range(0, X.shape[1], int(chunk)):
        Xc = X.iloc[:, j0:j0 + int(chunk)]
        built = B.build_family(wiring, 'apl16', p, orn=Xc, extra_kws=dict(kws) or None)
        r, s = built.sim(dict(p, **E161.APL_OFF))
        mp, rv, order = built.vars()
        keys = E161._stim_columns(s)
        stg = B.read_model_stages(mp, rv, built.W, order, keys, built.glomeruli, ('pn', 'claw'))
        kc = built.W.index.get_level_values(H.KC_ID_LEVEL)
        for k, frame in (('win', stg[f'claw_{E161.DRIVE_WINDOW}']),
                         ('evoked', stg[f'claw_{E161.DRIVE_WINDOW}'] - stg[f'claw_{E161.DRIVE_PRE}'])):
            t = frame.groupby(np.asarray(kc), sort=False).sum()
            t.index.name = H.KC_ID_LEVEL
            t = t.reindex(s.index.get_level_values(H.KC_ID_LEVEL))
            t.columns = pd.Index([str(c) for c in t.columns], name='stimulus')
            parts[k].append(t.astype(float))
        del built, r, s, mp, rv, stg
        gc.collect()
    return {k: pd.concat(v, axis=1) for k, v in parts.items()}


def drive_table(wiring: str, rung: Optional[float] = RUNG) -> Dict[str, pd.DataFrame]:
    """The drive tables at a rung's antennal lobe (`compute_drive_table`), cached in results/.../onhand/
    <wiring>_inhadd<rung>_drive_<win|evoked>.parquet and in memory; at None (the family's) E161's own table."""
    key = (wiring, rung)
    if key in _DRIVE:
        return _DRIVE[key]
    if rung is None:
        _DRIVE[key] = _e161().drive_table(wiring)
        return _DRIVE[key]
    paths = {k: out_dir() / 'onhand' / f'{wiring}_inhadd{float(rung):g}_drive_{k}.parquet' for k in ('win', 'evoked')}
    if all(p.exists() for p in paths.values()):
        _DRIVE[key] = {k: pd.read_parquet(p) for k, p in paths.items()}
        return _DRIVE[key]
    t = compute_drive_table(wiring, rung_kws(rung))
    want = list(_e161().on_hand()[1]['key'].astype(str))
    for k, d in list(t.items()):
        if sorted(str(c) for c in d.columns) != sorted(want):
            raise RuntimeError(f'{wiring}: the chunked drive table has other stimuli than the odors on hand')
        d = t[k] = d[want]
        p = paths[k]
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
        d.to_parquet(tmp)
        os.replace(tmp, p)
    _DRIVE[key] = t
    return t


def kc_drive_at(wiring: str, panel: str, rung: Optional[float] = RUNG, kind: str = 'win') -> pd.Series:
    """A KC's drive for a read panel: its mean over the kept stimuli (`drive_keep`) of the drive table at the rung,
    indexed as E161's `kc_meta`."""
    meta = _e161().kc_meta(wiring)
    t = drive_table(wiring, rung)[kind]
    return t[drive_keep(panel)].mean(axis=1).reindex(meta.index)


def prepass_tag(power: float, panel: str, rung: Optional[float]) -> str:
    """A pre-pass's cache tag: 'drive<power>[_inhadd<rung>]_without_<panel>' (power by repr, so that 0.5 is E164's
    'drive0.5_without_megamat' at the family's antennal lobe)."""
    return f'drive{float(power)!r}' + ('' if rung is None else f'_inhadd{float(rung):g}') + f'_without_{panel}'


def kc_factors(wiring: str, power: float, bexp: float, panel: str = PANEL, rung: Optional[float] = RUNG,
               prepass_root: Optional[Path] = None) -> dict:
    """The per-KC factors of a point on a wiring for a read panel: 'thr_factor' (None at power 0; else (drive / mean)
    ** power, E161's `power_factor`, the drive `kc_drive_at`), 'breadth' (the family's at power 0; else taken again
    under the factor by E161's `prepass_breadth`, cached under `prepass_root`, default this experiment's results),
    'wAPLKC' (None at power 0 and exponent 2: the build's own weights; else the family's normalized per-claw APL->KC
    weights times the breadth factor at FAMILY_EXP + bexp, E161's `weighted`), 'prepass' and 'record' (the factors'
    summary for the run's info: power, exponent, panel, rung, the factor's range and sha256, the pre-pass's)."""
    from experiments import E83_cross_wiring_fit as E83
    E161 = _e161()
    power, bexp = float(power), float(bexp)
    Pp = E83.wiring_parts(wiring)
    fam = Pp['breadth'].astype(float)
    thr, breadth, prep = None, fam, None
    if power != 0.0:
        drive = kc_drive_at(wiring, panel, rung)
        thr = E161.power_factor(drive, power)
        root = Path(prepass_root) if prepass_root is not None else out_dir()
        breadth, prep = E161.prepass_breadth(wiring, thr, prepass_tag(power, panel, rung), root=root, label='E170')
    wa = None if (power == 0.0 and bexp == 0.0) else E161.weighted(Pp['wnorm']['wAPLKC'], breadth, FAMILY_EXP + bexp)
    rec = dict(power=power, exponent=FAMILY_EXP + bexp, panel=panel, rung=rung,
               thr_factor_min=None if thr is None else float(thr.min()),
               thr_factor_max=None if thr is None else float(thr.max()),
               thr_factor_sha256=None if thr is None else _sha(thr.to_numpy()),
               breadth_sha256=_sha(breadth.to_numpy()), wAPLKC_sha256=None if wa is None else _sha(wa.to_numpy()),
               prepass=None if prep is None else {k: v for k, v in prep.items() if k != 'history'})
    return dict(thr_factor=thr, breadth=breadth, wAPLKC=wa, prepass=prep, record=rec,
                meta_index=E161.kc_meta(wiring).index if thr is not None else None)


def _closure(sim) -> dict:
    return dict(zip(sim.__code__.co_freevars, sim.__closure__))


def apply_kc(built, fac: Mapping, w0: np.ndarray, sim0: Callable) -> None:
    """A point's KC factors set on a built wiring: its unscaled APL->KC weights (in the simulator's own array, in
    place) to `fac`'s, or back to the build's own `w0` byte for byte; its simulator `sim0` called with the threshold
    factor (`kc_thr_factor`, per KC in output order), or `sim0` itself without one."""
    c = _closure(sim0)['wAPLKC_unscaled'].cell_contents
    w = w0 if fac['wAPLKC'] is None else np.asarray(fac['wAPLKC'].to_numpy(dtype=float))
    if c.size != np.asarray(w).size:
        raise RuntimeError(f'wAPLKC_unscaled: {c.size} weights in the simulator, {np.asarray(w).size} given')
    c[...] = np.asarray(w).reshape(c.shape)
    thr = fac['thr_factor']
    if thr is None:
        built.sim = sim0
    else:
        built.sim = partial(sim0, kc_thr_factor=thr.reindex(fac['meta_index']).to_numpy(dtype=float))


def build_model(wiring: str, panel: str, params: Mapping[str, float], z: Mapping[str, float],
                rung: Optional[float] = RUNG, orn: Optional[pd.DataFrame] = None,
                prepass_root: Optional[Path] = None):
    """A point's model on one wiring and a panel's input (or `orn`) at `params`: E134's `build_family` with the rung's
    antennal lobe and the per-claw threshold (`claw_thr` in Hz where above 0), then its KC factors for the panel
    (`kc_factors`, `apply_kc`). Returns (Built, the factors)."""
    from experiments import E134_population_baseline as B
    kws = rung_kws(rung)
    ct = CLAW_THR_UNIT * float(z.get('claw_thr', 0.0))
    if ct > 0:
        kws['claw_thr'] = ct
    built = B.build_family(wiring, panel, dict(params), orn=orn, extra_kws=kws or None)
    sim0 = built.sim
    w0 = _closure(sim0)['wAPLKC_unscaled'].cell_contents.copy()
    fac = kc_factors(wiring, float(z.get('power', 0.0)), float(z.get('bexp', 0.0)), panel, rung, prepass_root)
    apply_kc(built, fac, w0, sim0)
    built.info.update(e170=dict(fac['record'], claw_thr=ct if ct > 0 else None, kws=kws))
    return built, fac


class FitModel(F.ArmModel):
    """E136's `ArmModel` of one fit's arm on the S wirings, with the threshold factor's power and the breadth
    exponent set on each wiring before its hold (`set_kc`: the APL->KC weights in place, the simulator called with the
    threshold factor), the per-claw threshold by rebuilding (CLAW_MODE), and the hold's memory seeded with E139's held
    points (`seed`). Each run's info carries its factors' record under 'e170'."""

    def __init__(self, arm: str, wirings: Optional[Sequence[str]] = None, lock: Optional[Mapping] = None,
                 rung: Optional[float] = RUNG, prepass_root: Optional[Path] = None):
        super().__init__(arm, wirings, claw_mode=CLAW_MODE, lock=lock)
        self.rung = rung
        self.prepass_root = prepass_root
        self._sim0: Dict[str, Callable] = {}
        self._seen: Dict[str, object] = {}
        self._w0: Dict[str, np.ndarray] = {}
        self.kc_records: Dict[str, dict] = {}
        for w in self.wirings:
            self._capture(w)

    def _capture(self, wiring: str) -> None:
        """Keeps a new build's own simulator and checks its unscaled APL->KC weights are the first build's."""
        b = self.built[wiring]
        if self._seen.get(wiring) is b:
            return
        self._sim0[wiring] = b.sim
        w = _closure(b.sim)['wAPLKC_unscaled'].cell_contents
        if wiring not in self._w0:
            self._w0[wiring] = w.copy()
        elif not np.array_equal(w, self._w0[wiring]):
            raise RuntimeError(f"{wiring}: a rebuild's APL->KC weights differ from the first build's")
        self._seen[wiring] = b

    def _rebuild(self, wiring: str, kws: Mapping) -> None:
        self._sim0.pop(wiring, None)
        self._seen.pop(wiring, None)
        super()._rebuild(wiring, kws)
        self._capture(wiring)

    def set_kc(self, wiring: str, z: Mapping[str, float]) -> None:
        """The KC factors of `z` on a wiring's current build (`kc_factors` on megamat, `apply_kc`)."""
        self._capture(wiring)
        fac = kc_factors(wiring, float(z.get('power', 0.0)), float(z.get('bexp', 0.0)), PANEL, self.rung,
                         self.prepass_root)
        apply_kc(self.built[wiring], fac, self._w0[wiring], self._sim0[wiring])
        self.kc_records[wiring] = fac['record']

    def hold(self, wiring: str, z: Mapping[str, float]):
        self.set_kc(wiring, z)
        return super().hold(wiring, z)

    def run(self, z: Mapping[str, float], tag_prefix: str = '') -> Dict[str, object]:
        runs = super().run(z, tag_prefix)
        for w, run in runs.items():
            run.info['e170'] = dict(self.kc_records[w])
        return runs

    def seed(self, seeds: Sequence[Mapping]) -> None:
        """The hold's memory seeded with held points (`start_seeds`: per setting its coordinates and, per wiring, the
        log factors of its held threshold and APL->KC scale over the start, and the held parameters, which
        `params_for` must return to 1e-12)."""
        for s in seeds:
            z = dict(zip(COORDS, s['coords']))
            for w in self.wirings:
                xt, xa = s['x'][w]
                p, _, _ = self.params_for(w, z, xt, xa)
                want = s['params'][w]
                bad = {k: (p[k], v) for k, v in want.items() if k in p
                       and abs(p[k] - float(v)) > 1e-12 * max(abs(float(v)), 1e-300)}
                if bad:
                    raise RuntimeError(f"{s['setting']} {w}: the seed does not return E139's held parameters: {bad}")
                self.memory[w].append((tuple(float(c) for c in s['coords']), float(xt), float(xa)))


def _run_info(tag: str, dirs: Sequence[Path]) -> dict:
    d = next((Path(x) for x in dirs if (Path(x) / f'{tag}_run.json').exists()), None)
    if d is None:
        raise FileNotFoundError(f'{tag}_run.json not in {[str(x) for x in dirs]}')
    return json.loads((d / f'{tag}_run.json').read_text())


def start_seeds(wirings: Sequence[str]) -> List[dict]:
    """The hold's seeds: for each of E139's settings F, B, K at RUNG, its coordinates (`setting_coords`) and per
    wiring E139's saved megamat read's held parameters, with the log factors of its threshold and APL->KC scale over
    the wiring's start (E134's held point, E136's `start_params`)."""
    E139 = _e139()
    out = []
    for s in START_SETTINGS:
        rec = dict(setting=s, coords=setting_coords(s), x={}, params={})
        for w in wirings:
            info = _run_info(E139.point_tag(E139.Point(s, RUNG, PANEL, w)), E139.read_dirs())
            p = {k: float(v) for k, v in info['params'].items()}
            base, _ = F.start_params(w)
            rec['x'][w] = (float(np.log(p['fixed_thr'] / base['fixed_thr'])),
                           float(np.log(p['wAPLKC_scale'] / base['wAPLKC_scale'])))
            rec['params'][w] = p
        out.append(rec)
    return out


# ---------------------------------------------------------------------------
# the loss

def constraint_record() -> dict:
    """The constraint's flies (E160's at its reading of record): their names, response rates and co-responses at the
    criterion of record, the criterion, the halves' fly names (E136's split of the soma flies) and each half's ceiling
    (`ceiling_of`)."""
    E160 = _e160()
    fs = E160.fly_side(CO_READING)
    names = [str(f) for f in fs['names']]
    st = fs['stats'][E160.RECORD]
    rates = {f: float(st.loc[f, 'rate']) for f in names}
    co = {f: float(st.loc[f, 'co_response']) for f in names}
    halves_e136 = F.split_names(F.all_flies(('kc_soma',))['kc_soma'])
    halves = {h: [str(f) for f in halves_e136[HALF_OF[h]]] for h in HALF_OF}
    if sorted(halves['a'] + halves['b']) != sorted(names):
        raise RuntimeError(f"E136's soma halves {halves} are not E160's flies {names}")
    levels = E160.megamat_levels()
    return dict(reading=CO_READING, reading_name=E160.RECORD_READING, criterion=float(fs['crits'][E160.RECORD]),
                flies=names, rates=rates, co=co, levels={k: list(v) for k, v in levels.items()}, halves=halves,
                ceilings={h: ceiling_of(co, halves[h]) for h in halves}, flies_mean=float(fs['mean']),
                unit=float(fs['unit']), atyp=float(fs['atyp']))


class ConstraintReading:
    """The constraint's reading of a set of runs (E160's soma reading of record at megamat, `model_values`): on each
    wiring the model's co-response at each fly's response rate (`matched_coresponse`) and at the criterion of record;
    per half the mean over the wirings of the mean over the half's flies, and its excess over the half's ceiling. Keys:
    'co_matched_<a|b>', 'excess_<a|b>', 'co_record', 'excess_record_<a|b>', each wiring's 'co_matched_<a|b>_<w>', and
    each fly's 'co_<w>_<fly>', 'rate_attained_<w>_<fly>'."""

    def __init__(self, rec: Mapping):
        self.rec = dict(rec)
        self.rates = {str(f): float(r) for f, r in rec['rates'].items()}
        if 'lock_checked' not in _e160()._C:
            _e160().require_lock()
            _e160()._C['lock_checked'] = True

    def wiring_values(self, run, wiring: str) -> pd.DataFrame:
        return _e160().model_values(run, CO_READING, wiring)

    def __call__(self, runs: Mapping[str, object]) -> Dict[str, float]:
        E160 = _e160()
        out: Dict[str, float] = {}
        per = {h: [] for h in HALF_OF}
        rec_vals = []
        for w, run in runs.items():
            v = self.wiring_values(run, w)
            m = matched_coresponse(v, self.rates)
            for f, x in m.items():
                out[f'co_{w}_{fly_key(f)}'] = x['co']
                out[f'rate_attained_{w}_{fly_key(f)}'] = x['rate']
            for h in HALF_OF:
                x = float(np.mean([m[f]['co'] for f in self.rec['halves'][h]]))
                out[f'co_matched_{h}_{w}'] = x
                per[h].append(x)
            r = float(E160.co_response(E160.responses(v, float(self.rec['criterion']))))
            out[f'co_record_{w}'] = r
            out[f'rate_record_{w}'] = float(E160.fly_rate(v, float(self.rec['criterion'])))
            rec_vals.append(r)
        unit = float(self.rec['unit'])
        for h in HALF_OF:
            ce = float(self.rec['ceilings'][h]['ceiling'])
            out[f'co_matched_{h}'] = float(np.mean(per[h]))
            out[f'excess_{h}'] = excess_of(out[f'co_matched_{h}'], ce, unit)
        out['co_record'] = float(np.mean(rec_vals))
        for h in HALF_OF:
            out[f'excess_record_{h}'] = excess_of(out['co_record'], float(self.rec['ceilings'][h]['ceiling']), unit)
        return out


class FitLoss:
    """A fit's loss on a set of S runs: E136's `StageLoss` on the readable stages against half a (permuted for the
    control), the holds' penalty ('loss_sim'), the constraint's reading (`ConstraintReading`) and the fit's objective
    'loss_fit' (`constrained_loss` against half a for the constrained fit, 'loss_sim' otherwise)."""

    def __init__(self, spec: FitSpec, stages: Sequence[str], lock134: Mapping, co_rec: Mapping,
                 check_pn: bool = True):
        from data_prep import stage_population_data as D
        perms = F.permutations(list(D.panel_odors(PANEL))) if spec.control else None
        self.spec = spec
        self.stage = F.StageLoss(stages, F.Flies('fit', stages, perms=perms), lock134, check_pn=check_pn)
        self.co = ConstraintReading(co_rec)

    def __call__(self, runs: Mapping[str, object]) -> Dict[str, float]:
        res = dict(self.stage(runs))
        res['hold_penalty'] = F.hold_penalty(runs)
        res['loss_sim'] = res['loss_stages'] + res['hold_penalty']
        res.update(self.co(runs))
        res['loss_fit'] = (constrained_loss(res['loss_sim'], res['excess_a']) if self.spec.constrained
                           else res['loss_sim'])
        return res


# the values the start check compares (step 0's from the saved runs, the fit's first three evaluations)
START_KEYS: Tuple[str, ...] = ('loss_stages', 'stage_error', 'co_matched_a', 'co_matched_b', 'co_record')


def start_check(got: Mapping[str, float], want: Mapping[str, float], tol: float = F.START_CHECK_TOL) -> List[str]:
    """The keys of `want` (step 0's values) that `got` does not return to `tol` (a NaN on either side fails)."""
    bad = []
    for k, v in want.items():
        g = got.get(k)
        if g is None or not np.isfinite(float(g)) or not np.isfinite(float(v)) or abs(float(g) - float(v)) > tol:
            bad.append(k)
    return bad


# ---------------------------------------------------------------------------
# the lock

def run_digest(tag: str, dirs: Sequence[Path]) -> dict:
    """A saved run's digest: the sha256 of its run.json and of its responses and spike counts with APL on and off,
    and one sha256 over them; the folder it was found in."""
    from kcq import stage_readings as R
    d = next((Path(x) for x in dirs if (Path(x) / f'{tag}_run.json').exists()), None)
    if d is None:
        return dict(tag=tag, saved=False)
    names = [f'{tag}_run.json'] + [f'{tag}_{R.CONDITION_FILE[c]}_{k}.parquet' for c in R.CONDITIONS
                                   for k in ('responses', 'spike_counts')]
    shas = {n: _sha256_file(d / n) for n in names if (d / n).exists()}
    return dict(tag=tag, saved=len(shas) == len(names), folder=str(d), files=shas,
                sha256=hashlib.sha256(json.dumps(shas, sort_keys=True).encode()).hexdigest())


def saved_run_tags(setting: str, wiring: str) -> Tuple[str, List[Path]]:
    """A saved setting's megamat run on a wiring: (its tag, the folders it is in)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    if setting == 'family':
        return B.tag_of(B.Point(PANEL, 'held', wiring)), R.step3_dirs()
    exp, name = setting.split(':')
    if exp == 'E139':
        E139 = _e139()
        s, r = E139.parse_variant(name)
        return E139.point_tag(E139.Point(s, r, PANEL, wiring)), E139.read_dirs()
    if exp == 'E161':
        E161 = _e161()
        return E161.read_tag(name, PANEL, wiring), E161.read_dirs()
    if exp == 'E163':
        from experiments import E163_claw_forms as E163
        arm, base = name.split('_', 1)
        return E163.read_tag(arm, base, PANEL, wiring), E163.read_dirs()
    if exp == 'E164':
        from experiments import E164_apl_evenness_stages as E164
        return E164.read_tag(name, PANEL, wiring), E164.read_dirs()
    raise ValueError(f'{setting=}')


def load_saved(setting: str, wiring: str):
    """A saved setting's megamat run on a wiring (`saved_run_tags`, kcq.stage_readings' `load_step3_run`)."""
    from kcq import stage_readings as R
    tag, dirs = saved_run_tags(setting, wiring)
    return R.load_step3_run(tag, dirs=dirs)


def inventory(log=print) -> List[dict]:
    """The saved runs the lock lists, with digests (`run_digest`): every setting of TABLE_SETTINGS on the eight
    wirings, and the builder identities' runs on S."""
    rows = []
    for name, what in TABLE_SETTINGS:
        for w in F.WIRINGS:
            tag, dirs = saved_run_tags(name, w)
            rows.append(dict(group='table', setting=name, wiring=w, what=what, **run_digest(tag, dirs)))
    for name, spec in BUILDER_IDENTITIES.items():
        if any(r['setting'] == name for r in rows):
            continue
        for w in F.S_WIRINGS:
            tag, dirs = saved_run_tags(name, w)
            rows.append(dict(group='builder_identity', setting=name, wiring=w, **run_digest(tag, dirs)))
    log(f'E170 lock: {len(rows)} saved runs digested ({sum(r["saved"] for r in rows)} saved)')
    return rows


def _lock_sha(rec: Mapping) -> str:
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(_jsonable(body), sort_keys=True).encode()).hexdigest()


def _file_entry(path: Path) -> dict:
    return dict(path=str(Path(path).relative_to(H.HERE)) if str(path).startswith(str(H.HERE)) else str(path),
                sha256=_sha256_file(Path(path)))


def lock_contents(inv: Optional[List[dict]] = None, log=print) -> dict:
    """The lock: the definitions, the model and its five coordinates with their bounds, first steps and the start
    settings, the budgets and the hold, the stage loss's stages, the constraint with the ceilings of both halves read
    from the flies, the drive's kept stimuli, the classes, outcomes, chances and the prediction, the saved runs with
    digests, the locks and records it rests on, and OPEN_POINTS."""
    from data_prep import stage_population_data as D
    E161 = _e161()
    inv = inventory(log) if inv is None else inv
    co = constraint_record()
    with context() as F_:
        gate = F_.require_gate()
        stages = list(F_.readable_stages(gate['classes']))
    claw_chk = H.results_dir(F.EXPERIMENT) / 'measure_strength' / 'claw_thr_check.json'
    keep = drive_keep(PANEL)
    rec = dict(
        experiment=EXPERIMENT, part='lock', script=SCRIPT, planner=PLANNER, entry=ENTRY,
        commits=_commits(), definitions=DEFINITIONS,
        model=dict(rung=RUNG, kws=rung_kws(RUNG), arms={s.name: asdict(s) for s in FITS.values()},
                   family=("C2's breadth-2 APL-effect fit (E67) on E72 part B's eight wirings, each at its own fit "
                           "(E83)"),
                   wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)), claw_mode=CLAW_MODE,
                   claw_thr_check=dict(path=str(claw_chk), sha256=_sha256_file(claw_chk) if claw_chk.exists() else None,
                                       exact=_read_json(claw_chk).get('exact'))),
        coords=dict(names=list(COORDS), bounds={k: list(v) for k, v in BOUNDS.items()},
                    bounds_as_values={k: [coord_value(k, v) for v in BOUNDS[k]] for k in COORDS},
                    first_steps=dict(FIRST_STEP), first_steps_as_values={k: coord_value(k, v)
                                                                         for k, v in FIRST_STEP.items()},
                    first_simplex=first_simplex().tolist(), start_settings=list(START_SETTINGS),
                    start_settings_coords={s: list(setting_coords(s)) for s in START_SETTINGS},
                    bound_ends={k: list(v) for k, v in BOUND_ENDS.items()}, at_bound_tol=dict(AT_BOUND_TOL),
                    family_exp=FAMILY_EXP, claw_thr_unit=CLAW_THR_UNIT, kckc_limit=KCKC_LIMIT,
                    free=len(COORDS), held=list(F.HELD), max_free=F.MAX_FREE),
        search=dict(method='Nelder-Mead (scipy), E136 fit_arm\'s form', maxfev=MAXFEV, restarts=1,
                    restart_min_left=F.RESTART_MIN_LEFT, restart_steps='half the first steps', xatol=F.XATOL,
                    fatol=F.FATOL, bound_penalty_per=F.BOUND_PENALTY_PER, not_determined=F.NOT_DETERMINED,
                    start_check_tol=F.START_CHECK_TOL, start_check_keys=list(START_KEYS)),
        hold=dict(tol=F.HOLD_TOL, max_sims=F.HOLD_MAX_SIMS, first_max_sims=F.HOLD_FIRST_MAX_SIMS,
                  range=list(F.HOLD_RANGE), miss_per=F.HOLD_MISS_PER, slope0=dict(F.HOLD_SLOPE0),
                  targets="E134's held_targets for megamat on each wiring (E136's ArmModel)",
                  seeds="E139's saved held parameters of F, B and K at 1000 on each S wiring"),
        loss=dict(measure=MEASURE, stages=stages, half='a (E136\'s fit half)', views=list(F.MEASURES[MEASURE]),
                  reading="E136's StageLoss on S's mean views ('common'), check_pn",
                  control=dict(perm_seed=F.PERM_SEED, n_perms=F.N_PERMS,
                               odors=list(D.panel_odors(PANEL)))),
        constraint=co,
        drive=dict(window=E161.DRIVE_WINDOW, chunk=DRIVE_CHUNK, kept_for_megamat=keep, n_kept=len(keep),
                   n_on_hand=int(E161.on_hand()[0].shape[1]), rung_kws=rung_kws(RUNG),
                   prepass="E161's prepass_breadth (E10's PREPASS brackets; the base at the family's antennal lobe on "
                           "the APL16 input)"),
        budgets=dict(evaluations_per_fit=MAXFEV, restarts=1, returns='each factor alone, then all not determined',
                     reads=68, fits=list(FITS)),
        lanes=dict(con="viki, 16 threads, first", twin="atlas, 8 threads, then to viki by its history",
                   perm="behind the twin"),
        classes=CLASSES, outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER), chances=CHANCES,
        prediction=PREDICTION, named_hard_to_defend=list(NAMED_HARD_TO_DEFEND),
        table_settings=[dict(name=n, what=w) for n, w in TABLE_SETTINGS],
        builder_identities={k: dict(v) for k, v in BUILDER_IDENTITIES.items()},
        inventory=inv, inventory_summary=dict(n=len(inv), n_saved=int(sum(bool(r['saved']) for r in inv)),
                                              missing=[f"{r['setting']}|{r['wiring']}" for r in inv if not r['saved']]),
        locks=dict(e134=_file_entry(H.HERE / 'experiments' / 'E134_lock.json'),
                   e160=_file_entry(H.HERE / 'experiments' / 'E160_lock.json'),
                   e161=_file_entry(H.HERE / 'experiments' / 'E161_lock.json'),
                   e139_script=_file_entry(H.HERE / 'experiments' / 'E139_normalization_ladder.py'),
                   e136_script=_file_entry(H.HERE / 'experiments' / 'E136_stage_population_fit.py')),
        open_points=[dict(p) for p in OPEN_POINTS],
        host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec), default=str))
    rec['sha256'] = _lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any statistic or fit record of this experiment already in results/ (the lock comes first)."""
    found = []
    for pat in ('identity*', 'step0*', 'fit_*', 'reads_*', 'rescore_*', 'determined_*', 'score*', 'classes.json'):
        found += [str(p) for p in out_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E170_lock.json, the same bytes, with 'sha256' of its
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
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, lock_path())
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before any other part')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's coordinates, bounds, first steps, budget and open points are the lock's (ValueError otherwise)."""
    bad = []
    c = lock.get('coords') or {}
    if c.get('names') != list(COORDS) or c.get('bounds') != {k: list(v) for k, v in BOUNDS.items()}:
        bad.append('coordinates')
    if c.get('first_steps') != dict(FIRST_STEP):
        bad.append('first steps')
    if (lock.get('search') or {}).get('maxfev') != MAXFEV:
        bad.append('budget')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if (lock.get('model') or {}).get('claw_mode') != CLAW_MODE:
        bad.append('claw mode')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its
    sha256 its contents'; with `check` the code's constants the lock's. PermissionError before; ValueError for a
    changed constant or sha256."""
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
        check_lock_constants(lock)
    return lock


# ---------------------------------------------------------------------------
# the rulings' record (notes/E170_rulings.md, edit 1), written once before any fit

RULINGS_DIGESTS: Tuple[str, ...] = ('identity.csv', 'identity.json', 'step0_start.json', 'step0_table.csv',
                                    'step0_rule2.csv', 'prediction.json')


def rulings_path() -> Path:
    return out_dir() / RULINGS_NAME


def rulings_contents() -> dict:
    """The rulings' record: RULINGS_NOTE, RULINGS_PLANNER and RULINGS with the note's sha256, the lock's two sha256
    (of its contents and of its file), the sha256 of identity.csv, identity.json, step0_start.json, step0_table.csv,
    step0_rule2.csv and prediction.json (and of each host's identity rows beside), the identities' status and step 0's
    check, and its own sha256 of contents (E168's rule)."""
    lock = require_lock()
    note = H.shared_dir() / RULINGS_NOTE
    digests = {n: _sha256_file(out_dir() / n) for n in RULINGS_DIGESTS}
    hosts = {p.name: _sha256_file(p) for p in sorted(out_dir().glob('identity_*.csv'))}
    st = require_identity(lock)
    s0 = require_step0_seen()
    rec = dict(experiment=EXPERIMENT, part='rulings', script=SCRIPT, note=RULINGS_NOTE, note_sha256=_sha256_file(note),
               planner=RULINGS_PLANNER, rulings=RULINGS, lock_sha256=lock['sha256'],
               lock_file_sha256=_sha256_file(LOCK_COPY), digests=digests, identity_rows_by_host=hosts,
               identities=dict(exact=st['exact'], n_rows=st['n_rows']), step0_seen_check=s0['seen_check'],
               commits=_commits(), host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec), default=str))
    rec['sha256'] = _lock_sha(rec)
    return rec


def make_rulings(log=print) -> dict:
    """Writes the rulings' record (experiments/E170_rulings.json and results/.../rulings.json, the same bytes);
    refuses before the identities of record are exact (`require_identity`) and step 0's beside tables are checked
    (`require_step0_seen`), and never writes over a record that exists. Then commit the copy before any fit."""
    if RULINGS_COPY.exists() or rulings_path().exists():
        raise RuntimeError(f'the rulings\' record exists ({RULINGS_COPY.name} or {rulings_path()}): it is never '
                           f'written again')
    rec = rulings_contents()
    txt = json.dumps(rec, indent=1) + '\n'
    RULINGS_COPY.write_text(txt)
    tmp = rulings_path().with_name(f'.{RULINGS_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, rulings_path())
    log(f"wrote {RULINGS_COPY} and {rulings_path()} (sha256 {rec['sha256']}); commit {RULINGS_COPY.name} before any "
        f"fit")
    return rec


def require_rulings(copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed rulings' record: RULINGS_COPY committed with no uncommitted change, the same bytes as the shared
    copy, its sha256 its contents', its rulings this module's RULINGS and its lock the committed lock's.
    PermissionError before; ValueError for a changed record."""
    from kcq import stage_readings as R
    copy = RULINGS_COPY if copy is None else Path(copy)
    shared = rulings_path() if shared is None else Path(shared)
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no rulings\' record yet (--part rulings, then commit it): no fit starts')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    rec = json.loads(copy.read_text())
    if rec.get('sha256') != _lock_sha(rec):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if rec.get('rulings') != json.loads(json.dumps(_jsonable(RULINGS), default=str)):
        raise ValueError(f"{copy.name}: its rulings are not this module's RULINGS")
    if rec.get('lock_sha256') != require_lock()['sha256']:
        raise ValueError(f"{copy.name} was written under another lock")
    return rec


# ---------------------------------------------------------------------------
# step 0 (no simulation)

def _readable(F_) -> Tuple[str, ...]:
    return tuple(F_.readable_stages(F_.require_gate()['classes']))


def start_values(log=print) -> dict:
    """The values the fits' first three evaluations must return (the start, E139's F, then B and K at 1000), from
    E139's saved megamat reads on S: per setting and fit, its loss (E136's StageLoss against half a, the control's
    permuted), the megamat stage error and the constraint's readings (START_KEYS)."""
    from kcq import stage_readings as R
    lock = require_lock()
    out = dict(lock_sha256=lock['sha256'], settings={}, host=_host(), time=_now())
    with context() as F_:
        stages = _readable(F_)
        lock134 = R.require_lock()
        for s in START_SETTINGS:
            runs = {w: load_saved(f'E139:{_e139().variant(s, RUNG)}', w) for w in F_.S_WIRINGS}
            out['settings'][s] = dict(coords=list(setting_coords(s)), fits={})
            for name, spec in FITS.items():
                res = FitLoss(spec, stages, lock134, lock['constraint'])(runs)
                out['settings'][s]['fits'][name] = {k: float(res[k]) for k in START_KEYS + tuple(
                    f'{st}_error' for st in stages)}
            log(f'E170 step 0: the start values of {s} written')
            del runs
            gc.collect()
    _write_json(out_dir() / 'step0_start.json', out)
    return out


def require_start_values(lock: Mapping) -> dict:
    """step0_start.json under the committed lock's sha256 (RuntimeError before `start_values`)."""
    rec = _read_json(out_dir() / 'step0_start.json')
    if not rec or rec.get('lock_sha256') != lock['sha256']:
        raise RuntimeError('step 0\'s start values are not written under the committed lock (--part step0 --tables '
                           'start)')
    return rec


def table_rows(settings: Sequence[str], log=print) -> pd.DataFrame:
    """Step 0's table: each saved setting's megamat runs on S and on T against halves a and b: the megamat stage error
    on strength of the wirings' mean views (the loss's reading) and the mean of each wiring's (the classes'), each
    stage's, the constraint's reading against the half and its excess, the constrained loss, and the reading at the
    criterion of record."""
    from kcq import stage_readings as R
    lock = require_lock()
    rows = []
    with context() as F_:
        stages = _readable(F_)
        lock134 = R.require_lock()
        co = ConstraintReading(lock['constraint'])
        for name in settings:
            for which, ws in (('S', F_.S_WIRINGS), ('T', F_.T_WIRINGS)):
                runs = {w: load_saved(name, w) for w in ws}
                cr = co(runs)
                for h in HALF_OF:
                    sl = F_.StageLoss(stages, F_.Flies(HALF_OF[h], stages), lock134)(runs)
                    per = [sl[f'stage_error_{w}'] for w in ws]
                    rows.append(dict(setting=name, wirings=which, half=h, stage_error=sl['stage_error'],
                                     stage_error_mean_wirings=float(np.mean(per)),
                                     **{f'{st}_error': sl[f'{st}_error'] for st in stages},
                                     co_matched=cr[f'co_matched_{h}'], excess=cr[f'excess_{h}'],
                                     constrained_loss=constrained_loss(sl['stage_error'], cr[f'excess_{h}']),
                                     co_record=cr['co_record'], excess_record=cr[f'excess_record_{h}'],
                                     co_matched_error_all_flies=(cr[f'co_matched_{h}'] - lock['constraint'][
                                         'flies_mean']) / lock['constraint']['unit'],
                                     **{f'co_matched_{h}_{w}': cr[f'co_matched_{h}_{w}'] for w in ws}))
                log(f'E170 step 0: {name} on {which}')
                del runs
                gc.collect()
    return pd.DataFrame(rows)


def rule2_row() -> pd.DataFrame:
    """E160's rule-2 row for megamat's somata on this split (part_r_splits.csv: the split whose halves, as indices into
    E160's `reading_flies`, are E136's a and b), as a description; every megamat split where it is not identified."""
    E160 = _e160()
    lock = require_lock()
    p = E160.results_dir() / 'part_r_splits.csv'
    if not p.exists():
        return pd.DataFrame()
    df = pd.read_csv(p, dtype={'half_a': str, 'half_b': str})
    df = df[df.reading.astype(str) == CO_READING].copy()
    flies = E160.reading_flies(CO_READING)
    a = set(lock['constraint']['halves']['a'])

    def names(x) -> set:
        return {flies[int(i)] for i in str(x).split()}
    hit = df[[names(r.half_a) in (a, set(flies) - a) for r in df.itertuples()]]
    if len(hit) == 1:
        return hit.assign(this_split=True)
    return df.assign(this_split=False, note='the split was not identified; every megamat split given')


SEEN_TOL = 1e-12


def uncommitted_paths() -> List[str]:
    """The paths of this checkout with uncommitted changes (`git status --porcelain`), recorded beside step 0."""
    import subprocess
    r = subprocess.run(['git', '-C', str(H.HERE), 'status', '--porcelain'], capture_output=True, text=True)
    return [line[3:] for line in r.stdout.splitlines() if line.strip()]


def same_table(a: pd.DataFrame, b: pd.DataFrame, tol: float = SEEN_TOL) -> bool:
    """Whether two tables have the same columns and rows, their text equal and their numbers within `tol`."""
    if list(a.columns) != list(b.columns) or a.shape != b.shape:
        return False
    for c in a.columns:
        x, y = a[c], b[c]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            xv, yv = x.to_numpy(dtype=float), y.to_numpy(dtype=float)
            both = np.isnan(xv) & np.isnan(yv)
            if not (both | (np.abs(xv - yv) <= tol)).all():
                return False
        elif not (x.astype(str).to_numpy() == y.astype(str).to_numpy()).all():
            return False
    return True


def seen_check(name: str, path: Path, seen_copy: Optional[Path]) -> dict:
    """A table of step 0 written again against the digest the rulings saw (RULINGS['seen']): 'same bytes', or 'equal
    within 1e-12' against the copy kept of the seen file, else 'differs' (post it and ask a planner before any fit)."""
    want = RULINGS['seen'][name]
    got = _sha256_file(path)
    if got == want:
        return dict(table=path.name, sha256=got, seen=want, verdict='same bytes', ok=True)
    if seen_copy is not None and seen_copy.exists() and _sha256_file(seen_copy) == want:
        ok = same_table(pd.read_csv(path), pd.read_csv(seen_copy))
        return dict(table=path.name, sha256=got, seen=want, verdict='equal within 1e-12' if ok else 'differs', ok=ok)
    return dict(table=path.name, sha256=got, seen=want, verdict='differs (no copy of the seen table)', ok=False)


def part_step0(tables: Sequence[str] = ('start',), log=print) -> dict:
    """Step 0 (no simulation): 'start' the fits' start values (`start_values`, before any fit); 'beside' the table of
    the saved settings (step0_table.csv), E160's rule-2 row on this split (step0_rule2.csv) and the written prediction
    per fit (prediction.json, only if not written). The beside tables run again (the rulings' edit 4) are checked
    against the digests the rulings saw (`seen_check`; the seen files are kept as '<name>.seen.csv' before they are
    written over), and step0.json records the checkout's uncommitted paths and the check."""
    out = {}
    if 'start' in tables:
        out['start'] = start_values(log)['time']
    if 'beside' in tables:
        lock = require_lock()
        dirty = uncommitted_paths()
        keep = {}
        for name, fn in (('step0_table_csv', 'step0_table.csv'), ('step0_rule2_csv', 'step0_rule2.csv')):
            path, copy = out_dir() / fn, out_dir() / fn.replace('.csv', '.seen.csv')
            if path.exists() and not copy.exists() and _sha256_file(path) == RULINGS['seen'][name]:
                copy.write_bytes(path.read_bytes())
            keep[name] = (path, copy)
        t = table_rows([n for n, _ in TABLE_SETTINGS], log)
        _write_csv(t, out_dir() / 'step0_table.csv')
        r2 = rule2_row()
        _write_csv(r2, out_dir() / 'step0_rule2.csv')
        fits_started = [s.name for s in FITS.values() if (out_dir() / f'fit_history_{s.arm}.csv').exists()]
        if not (out_dir() / 'prediction.json').exists():
            _write_json(out_dir() / 'prediction.json',
                        dict(prediction=PREDICTION, chances=CHANCES, lock_sha256=lock['sha256'],
                             fits_started_at_writing=fits_started, host=_host(), time=_now()))
        checks = {k: seen_check(k, *v) for k, v in keep.items()}
        out['beside'] = dict(table_rows=len(t), rule2_rows=len(r2))
        out['seen_check'] = dict(ok=all(c['ok'] for c in checks.values()), tables=checks)
        _write_json(out_dir() / 'step0.json', dict(out, lock_sha256=lock['sha256'], uncommitted_paths=dirty,
                                                   host=_host(), time=_now(), **_commits()))
        if not out['seen_check']['ok']:
            log("E170 step 0: a beside table differs from the digest the rulings saw: post it and ask a planner "
                "before any fit")
    return out


def require_step0_seen() -> dict:
    """step0.json's check of the beside tables run again against the rulings' digests (RuntimeError unless ok)."""
    rec = _read_json(out_dir() / 'step0.json')
    if not (rec.get('seen_check') or {}).get('ok'):
        raise RuntimeError("step 0's beside tables are not checked against the rulings' digests (--part step0 "
                           "--tables beside), or differ")
    return rec


# ---------------------------------------------------------------------------
# the identities (a few model runs)

def _differ(a: pd.DataFrame, b: pd.DataFrame) -> int:
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    return int(B._differ(R._abbrev(a), R._abbrev(b)))


def identity_start(log=print) -> List[dict]:
    """The start through the fit's path (the twin's `FitModel`, seeded, at the start) on S against E139's saved
    F_inhadd1000 megamat reads: 0 differing counts and responses, one simulation per hold, and the twin's loss and the
    constraint's readings equal to step 0's start values."""
    from kcq import stage_readings as R
    lock = require_lock()
    sv = require_start_values(lock)['settings']['F']['fits']['twin']
    rows = []
    with context() as F_:
        stages = _readable(F_)
        lock134 = R.require_lock()
        spec = FITS['twin']
        m = FitModel(spec.arm, F_.S_WIRINGS, lock=lock134)
        m.seed(start_seeds(F_.S_WIRINGS))
        t0 = time.time()
        runs = m.run(dict(zip(COORDS, setting_coords('F'))), tag_prefix='identity_start_')
        for w, run in runs.items():
            saved = load_saved(f'E139:{_e139().variant("F", RUNG)}', w)
            h = run.info['hold']
            for c in R.CONDITIONS:
                for k in ('spike_counts', 'responses'):
                    rows.append(dict(identity='start', wiring=w, item=f'{c}/{k}',
                                     differ=_differ(run.conditions[c][k], saved.conditions[c][k])))
            rows.append(dict(identity='start', wiring=w, item='hold_sims',
                             differ=int(h['off']['n_sims'] + h['on']['n_sims'] - 2)))
        res = FitLoss(spec, stages, lock134, lock['constraint'])(runs)
        for k in start_check(res, sv):
            rows.append(dict(identity='start', wiring='S', item=f'start value {k}', differ=1))
        rows.append(dict(identity='start', wiring='S', item='start values', differ=len(start_check(res, sv)),
                         seconds=round(time.time() - t0, 1)))
        log(liveness_line('identity', 'start', time.time() - t0,
                          sum(bool(r.info['hold']['off']['ok']) + bool(r.info['hold']['on']['ok'])
                              for r in runs.values()), 2 * len(runs), rss_gb(), peak_rss_gb(), what='part'))
        del runs, m
        gc.collect()
    return rows


def identity_builder(wirings: Sequence[str], log=print) -> List[dict]:
    """The builder (`build_model`, at the family's antennal lobe) against saved megamat reads at their own held
    parameters (BUILDER_IDENTITIES: E164's D1L at power 0.5, E163's C1 at 40 Hz, E161's K0 at exponent 0): 0
    differing spike counts and responses with APL on and off."""
    from kcq import stage_readings as R
    rows = []
    for name, spec in BUILDER_IDENTITIES.items():
        for w in wirings:
            t0 = time.time()
            saved = load_saved(name, w)
            z = dict(dict.fromkeys(COORDS, 0.0), **spec['z'])
            root = None if spec['prepass'] is None else H.results_dir(spec['prepass'])
            built, fac = build_model(w, PANEL, saved.info['params'], z, rung=spec['rung'], prepass_root=root)
            for c, p in (('on', saved.info['params']), ('off', saved.info['params_off'])):
                r, s = built.sim(dict(p))
                for k, x in (('responses', r), ('spike_counts', s)):
                    rows.append(dict(identity=f'builder {name}', wiring=w, item=f'{c}/{k}',
                                     differ=_differ(x, saved.conditions[c][k]), seconds=round(time.time() - t0, 1)))
            log(liveness_line('identity', f'{name} {w}', time.time() - t0, 0, 0, rss_gb(), peak_rss_gb(),
                              what='builder'))
            del built, fac, saved
            gc.collect()
    return rows


def identity_drive(wiring: str = 'real', log=print) -> List[dict]:
    """The drive in chunks (`compute_drive_table` at the family's antennal lobe) against E161's one-pass table on one
    wiring: every value equal, stimulus by stimulus (the one-pass table's columns come in the simulator's order of the
    sessions, the chunks' in the odors on hand's; -1 where the KCs or the stimuli differ)."""
    t0 = time.time()
    mine = compute_drive_table(wiring, {})
    ref = _e161().drive_table(wiring)
    rows = []
    for k in ('win', 'evoked'):
        a, b = mine[k], ref[k]
        same = sorted(map(str, a.columns)) == sorted(map(str, b.columns)) and a.shape == b.shape \
            and a.index.equals(b.index)
        d = int((a.to_numpy() != b[a.columns].to_numpy()).sum()) if same else -1
        rows.append(dict(identity='drive chunks', wiring=wiring, item=k, differ=d, seconds=round(time.time() - t0, 1)))
    log(liveness_line('identity', f'drive {wiring}', time.time() - t0, 0, 0, rss_gb(), peak_rss_gb(), what='part'))
    return rows


def identity_co(wirings: Sequence[str] = F.WIRINGS, log=print) -> List[dict]:
    """The constraint's reading on the family's saved megamat runs (E134's megamat_held) against E160's part M matched
    values (part_m_matched.csv: group 'saved', name 'family', the reading of record): every fly's model co-response on
    every wiring to IDENTITY_TOL."""
    E160 = _e160()
    lock = require_lock()
    mm = pd.read_csv(E160.results_dir() / 'part_m_matched.csv')
    mm = mm[(mm.group == E160.FAMILY_HELD[0]) & (mm.name == E160.FAMILY_HELD[1]) & (mm.reading == CO_READING)
            & (mm.reading_name == E160.RECORD_READING) & mm.fly.isna() & mm.calyx.isna()]
    co = ConstraintReading(lock['constraint'])
    rows = []
    for w in wirings:
        run = load_saved('family', w)
        res = co({w: run})
        for f in lock['constraint']['flies']:
            x = mm[(mm.wiring == w) & (mm.flies_fly.astype(str) == f)]
            d = abs(float(x.model_co.iloc[0]) - res[f'co_{w}_{fly_key(f)}']) if len(x) == 1 else float('inf')
            rows.append(dict(identity='constraint reading', wiring=w, item=f'matched co {f}',
                             differ=int(d > IDENTITY_TOL), max_abs_diff=d))
    log(f'E170 identity: the constraint reading on {len(wirings)} wirings')
    return rows


IDENTITY_KEY: Tuple[str, ...] = ('identity', 'wiring')
IDENTITY_LOCK_STALE = 600.0


def required_identities(lock: Mapping) -> List[Tuple[str, str, str]]:
    """The identities of record (the rulings): (identity, wiring, item) of every row that must be in identity.csv
    with differ 0: the constraint's reading on the eight wirings (each fly), the start on S's four (counts and
    responses with APL on and off, the holds' simulations) with its start values, each of the builder's three on S's
    four, and the drive in chunks on the hemibrain."""
    from kcq import stage_readings as R
    items = [f'{c}/{k}' for c in R.CONDITIONS for k in ('spike_counts', 'responses')]
    out = [('constraint reading', w, f'matched co {f}') for w in F.WIRINGS for f in lock['constraint']['flies']]
    out += [('start', w, x) for w in F.S_WIRINGS for x in items + ['hold_sims']] + [('start', 'S', 'start values')]
    out += [(f'builder {n}', w, x) for n in BUILDER_IDENTITIES for w in F.S_WIRINGS for x in items]
    out += [('drive chunks', 'real', k) for k in ('win', 'evoked')]
    return out


def latest_batches(df: pd.DataFrame) -> pd.DataFrame:
    """Per (identity, wiring), the rows of its latest batch (the latest 'time'; a part run again replaces its earlier
    rows, failed ones included)."""
    if not len(df):
        return df
    t = df.groupby(list(IDENTITY_KEY))['time'].transform('max')
    return df[df['time'].astype(str) == t.astype(str)].reset_index(drop=True)


def identity_status(df: pd.DataFrame, lock: Mapping) -> dict:
    """identity.csv's rows under the lock against the identities of record (`required_identities`): 'exact' where
    every required row is there with differ 0 and no row under the lock differs; the missing and failed rows."""
    d = df[df.lock_sha256.astype(str) == lock['sha256']] if len(df) else df
    d = latest_batches(d)
    have = {(str(r.identity), str(r.wiring), str(r.item)): float(r.differ) for r in d.itertuples()} if len(d) else {}
    missing = [list(k) for k in required_identities(lock) if k not in have]
    failed = [list(k) for k, v in have.items() if not v == 0.0]
    return dict(exact=bool(not missing and not failed), missing=missing, failed=failed, n_rows=len(have))


@contextlib.contextmanager
def _identity_lock() -> Iterator[None]:
    """An mkdir lock on results/.../identity.lock (atomic on NFS) around the rebuild of identity.csv; a lock older than
    IDENTITY_LOCK_STALE seconds is taken as stale."""
    d = out_dir() / 'identity.lock'
    t0 = time.time()
    while True:
        try:
            d.mkdir()
            break
        except FileExistsError:
            try:
                if time.time() - d.stat().st_mtime > IDENTITY_LOCK_STALE:
                    d.rmdir()
                    continue
            except OSError:
                pass
            if time.time() - t0 > 2 * IDENTITY_LOCK_STALE:
                raise RuntimeError(f'{d} held for too long')
            time.sleep(2)
    try:
        yield
    finally:
        try:
            d.rmdir()
        except OSError:
            pass


def write_identity_rows(df: pd.DataFrame) -> pd.DataFrame:
    """A batch of identity rows written so that hosts do not clobber each other: into this host's own
    identity_<host>.csv (its earlier rows of the same identity and wiring replaced), then identity.csv rebuilt, under
    an mkdir lock, as every host's file together (rows of a host that has no file of its own yet, from before the
    per-host files, are moved into one first). Returns identity.csv's rows."""
    own = out_dir() / f'identity_{_host()}.csv'
    union = out_dir() / 'identity.csv'
    with _identity_lock():
        if union.exists():
            old = pd.read_csv(union)
            for h, g in old.groupby(old.host.astype(str)):
                hp = out_dir() / f'identity_{h}.csv'
                if not hp.exists():
                    _write_csv(g, hp)
        if own.exists():
            prev = pd.read_csv(own)
            keys = set(map(tuple, df[list(IDENTITY_KEY)].astype(str).to_numpy()))
            prev = prev[[tuple(x) not in keys for x in prev[list(IDENTITY_KEY)].astype(str).to_numpy()]]
            df = pd.concat([prev, df], ignore_index=True)
        _write_csv(df, own)
        files = sorted(out_dir().glob('identity_*.csv'))
        allr = pd.concat([pd.read_csv(f) for f in files], ignore_index=True) if files else df
        _write_csv(allr, union)
    return allr


def part_identity(parts: Sequence[str] = ('co', 'start', 'builder', 'drive'), wirings: Optional[Sequence[str]] = None,
                  skip_done: bool = False, log=print) -> dict:
    """The identities (`identity_co`, `identity_start`, `identity_builder` on `wirings` (default S), `identity_drive`
    on the hemibrain), written under the lock's sha256 to this host's identity_<host>.csv and identity.csv, every
    host's rows together (`write_identity_rows`); identity.json the status against the identities of record
    (`identity_status`). With `skip_done`, a part (a builder's wiring) already in identity.csv with differ 0 is not
    run again (two hosts sharing the identities)."""
    lock = require_lock()
    t0 = time.time()
    rows: List[dict] = []
    ws = tuple(F.S_WIRINGS if wirings is None else wirings)
    if skip_done:
        p = out_dir() / 'identity.csv'
        have = identity_status(pd.read_csv(p) if p.exists() else pd.DataFrame(), lock)
        undone = {(i, w) for i, w, _ in map(tuple, have['missing'] + have['failed'])}
        done = {'co': not any(i == 'constraint reading' for i, _ in undone),
                'start': not any(i == 'start' for i, _ in undone),
                'drive': not any(i == 'drive chunks' for i, _ in undone)}
        ws = tuple(w for w in ws if any(i.startswith('builder ') and x == w for i, x in undone))
        for k in [k for k in parts if done.get(k)]:
            log(f'E170 identity: {k} is in identity.csv with differ 0, skipped')
        parts = [k for k in parts if not done.get(k) and (k != 'builder' or ws)]
    if 'co' in parts:
        rows += identity_co(log=log)
    if 'start' in parts:
        rows += identity_start(log)
    if 'builder' in parts:
        rows += identity_builder(ws, log)
    if 'drive' in parts:
        rows += identity_drive(log=log)
    if not rows:
        log('E170 identity: nothing to run')
        return dict(lock_sha256=lock['sha256'], skipped=True, **identity_status(
            pd.read_csv(out_dir() / 'identity.csv'), lock))
    df = pd.DataFrame(rows)
    df['lock_sha256'] = lock['sha256']
    df['host'], df['time'] = _host(), time.strftime('%Y-%m-%d %H:%M:%S')
    allr = write_identity_rows(df)
    st = identity_status(allr, lock)
    rec = dict(lock_sha256=lock['sha256'], exact=st['exact'], complete=not st['missing'], failed=st['failed'],
               missing=st['missing'], n_rows=st['n_rows'], parts_run=list(parts), seconds=round(time.time() - t0, 1),
               host=_host(), time=_now(), **_commits())
    _write_json(out_dir() / 'identity.json', rec)
    return rec


def part_prep(wirings: Sequence[str] = F.WIRINGS, log=print) -> dict:
    """The drive tables at the rung (`drive_table`, cached in results/.../onhand/) on `wirings`, computed once before
    the lanes start so that two lanes do not compute them at once (no fit value; one APL-off pass per chunk)."""
    lock = require_lock()
    done = {}
    for w in wirings:
        t0 = time.time()
        t = drive_table(w, RUNG)
        done[w] = int(t['win'].shape[1])
        log(liveness_line('prep', f'drive {w}', time.time() - t0, 0, 0, rss_gb(), peak_rss_gb(), what='part'))
    return dict(lock_sha256=lock['sha256'], drive_tables=done)


def require_identity(lock: Mapping) -> dict:
    """The identities of record in identity.csv under the committed lock, every row with differ 0 (`identity_status`;
    the flag in identity.json opens nothing). RuntimeError otherwise: no fit starts (outcome (z) where one fails)."""
    p = out_dir() / 'identity.csv'
    st = identity_status(pd.read_csv(p) if p.exists() else pd.DataFrame(), lock)
    if not st['exact']:
        raise RuntimeError(f"the identities of record are not all in identity.csv with differ 0 under the committed "
                           f"lock ({len(st['missing'])} missing, {len(st['failed'])} failed): no fit starts")
    return st


# ---------------------------------------------------------------------------
# the fit

def history_path(spec: FitSpec) -> Path:
    return out_dir() / f'fit_history_{spec.arm}.csv'


def history_row(i, z: Mapping[str, float], res: Mapping[str, float], runs: Mapping[str, object], seconds: float,
                lane: str) -> dict:
    """One evaluation's history row: its coordinates (z_<name>) and their values (value_<name>), the loss and its
    parts, the constraint's readings, the rates, the holds (E136's columns, so that `restore_memory` reads them), each
    wiring's held parameters and per-claw threshold and its KC factors' record, the seconds and the memory."""
    row = dict(eval=i, **{f'z_{k}': float(z[k]) for k in COORDS},
               **{f'value_{k}': coord_value(k, z[k]) for k in COORDS})
    row.update({k: v for k, v in res.items()})
    row.update(seconds=round(seconds, 1), rss_gb=round(rss_gb(), 2), peak_rss_gb=round(peak_rss_gb(), 2), host=_host(),
               lane=lane, time=_now(), threads=os.environ.get('OMP_NUM_THREADS'))
    for w, run in runs.items():
        hd = run.info['hold']
        row.update({f'x_thr_{w}': hd['x_thr'], f'x_apl_{w}': hd['x_apl'],
                    f'slope_thr_{w}': hd['off']['slope'], f'slope_apl_{w}': hd['on']['slope'],
                    f'hold_sims_{w}': hd['off']['n_sims'] + hd['on']['n_sims'],
                    f'hold_ok_{w}': bool(hd['off']['ok'] and hd['on']['ok']),
                    f'hold_at_end_{w}': bool(hd['off']['at_end'] or hd['on']['at_end'])})
        row.update({f'{k}_{w}': v for k, v in run.info['params'].items()})
        row[f'claw_thr_{w}'] = run.info.get('claw_thr')
        e = run.info.get('e170') or {}
        row.update({f'thr_factor_min_{w}': e.get('thr_factor_min'), f'thr_factor_max_{w}': e.get('thr_factor_max'),
                    f'prepass_n_sims_{w}': (e.get('prepass') or {}).get('n_sims'),
                    f'prepass_at_bound_{w}': (e.get('prepass') or {}).get('at_bound')})
        sc = run.conditions['on']['spike_counts'].to_numpy(dtype=float)
        row[f'max_count_on_{w}'] = float(sc.max())
    return row


def holds_met(runs: Mapping[str, object]) -> int:
    return int(sum(bool(r.info['hold'][c]['ok']) for r in runs.values() for c in ('off', 'on')))


def restart_point(spec: FitSpec, hist: Sequence[dict], resumed: bool) -> dict:
    """The row a fit's restart starts from (`restart_row`), kept in fit_restart_<arm>.json so that a resumed fit
    restarts where it did (E136's `restart_point`)."""
    path = out_dir() / f'fit_restart_{spec.arm}.json'
    rec = _read_json(path) if resumed else {}
    if rec:
        rows = [r for r in hist if int(r['eval']) == int(rec['from_eval'])]
        if not rows:
            raise RuntimeError(f"{path} names eval {rec['from_eval']}, which is not in the history")
        return rows[0]
    best = restart_row(hist, spec.constrained)
    _write_json(path, dict(arm=spec.arm, fit=spec.name, from_eval=int(best['eval']), n_evals=len(hist), host=_host(),
                           time=_now()))
    return best


def fit(fit_name: str, lane: str, maxfev: int = MAXFEV, resume: bool = True,
        max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> dict:
    """One fit (FITS) on S against half a, as the module docstring says: E136's Nelder-Mead from the start with the
    first simplex `first_simplex`, `maxfev` calls with one restart; every simulated evaluation's row appended to
    fit_history_<arm>.csv (atomically) and its stages saved (E136's `save_eval`, outputs/.../fit_<arm>/); the first
    three evaluations checked against step 0's start values (`start_check`); resumable from the history (an
    evaluation whose clipped coordinates are in it is not simulated again, the holds' memory and slopes restored), on
    any host. Prints one liveness line per evaluation and no value; raises MemoryRestart after an evaluation once the
    memory passes `max_rss_gb`. Writes fit_<arm>.json (the fitted point, `fitted_point`; for the constrained fit
    where none meets the ceiling, the lowest excess reached) and archives that evaluation."""
    from scipy.optimize import minimize
    from kcq import stage_readings as R
    spec = FITS[fit_name]
    lock = require_lock()
    require_identity(lock)
    require_rulings()
    sv = require_start_values(lock)['settings']
    start_of = {tuple(v['coords']): (s, v['fits'][spec.name]) for s, v in sv.items()}
    with context() as F_:
        stages = _readable(F_)
        lock134 = R.require_lock()
        loss = FitLoss(spec, stages, lock134, lock['constraint'])
        m = FitModel(spec.arm, F_.S_WIRINGS, lock=lock134)
        m.seed(start_seeds(F_.S_WIRINGS))
        hp = history_path(spec)
        memo: Dict[Tuple[float, ...], float] = {}
        hist: List[dict] = []
        if resume and hp.exists():
            for r in F_.restore_memory(m, pd.read_csv(hp, float_precision='round_trip')):
                memo[tuple(float(r[f'z_{k}']) for k in COORDS)] = float(r['loss_fit'])
                hist.append(r)
            log(f'E170 {spec.name}: resumed from {len(hist)} evaluations')
        resumed = bool(hist)
        if not resumed:
            (out_dir() / f'fit_restart_{spec.arm}.json').unlink(missing_ok=True)
        calls = {'n': 0}
        t0 = time.time()

        def f(zv: np.ndarray) -> float:
            calls['n'] += 1
            zc, bpen = clip_coords(zv)
            if zc not in memo:
                i = len(hist)
                z = dict(zip(COORDS, zc))
                t1 = time.time()
                runs = m.run(z, tag_prefix=f'{spec.arm}_e{i}_')
                res = loss(runs)
                F_.save_eval(spec.arm, i, runs)
                row = history_row(i, z, res, runs, time.time() - t1, lane)
                if i < len(START_SETTINGS) and zc in start_of:
                    s, want = start_of[zc]
                    bad = start_check(res, want)
                    row['start_check'] = 'pass' if not bad else 'fail'
                    if bad:
                        _write_json(out_dir() / f'start_check_failed_{spec.arm}.json',
                                    dict(eval=i, setting=s, keys=bad, got={k: res.get(k) for k in want}, want=want,
                                         host=_host(), time=_now()))
                        raise RuntimeError(f'E170 {spec.name}: the start check fails at eval {i} ({s}) on {bad}; see '
                                           f'start_check_failed_{spec.arm}.json')
                hist.append(row)
                memo[zc] = float(row['loss_fit'])
                _write_csv(pd.DataFrame(hist), hp)
                log(liveness_line(spec.name, i, row['seconds'], holds_met(runs), 2 * len(runs), rss_gb(),
                                  peak_rss_gb()) + (f", start check {row['start_check']}" if 'start_check' in row
                                                    else ''))
                del runs
                gc.collect()
                if max_rss_gb and rss_gb() > float(max_rss_gb):
                    raise MemoryRestart(f'memory {rss_gb():.1f} GB above {max_rss_gb} GB after eval {i}')
            return memo[zc] + bpen

        def run_nm(simplex: np.ndarray, n: int):
            return minimize(f, simplex[0], method='Nelder-Mead',
                            options=dict(maxfev=n, initial_simplex=simplex, xatol=F_.XATOL, fatol=F_.FATOL))

        res1 = run_nm(first_simplex(), int(maxfev))
        messages = [str(res1.message)]
        left = int(maxfev) - calls['n']
        restarted, restart_from = False, None
        if left >= F_.RESTART_MIN_LEFT:
            st = restart_point(spec, hist, resumed)
            restart_from = int(st['eval'])
            x1 = np.array([float(st[f'z_{k}']) for k in COORDS])
            steps = np.array([FIRST_STEP[k] for k in COORDS], dtype=float) / 2.0
            res2 = run_nm(np.vstack([x1] + [x1 + steps[i] * np.eye(len(x1))[i] for i in range(len(x1))]), left)
            messages.append(str(res2.message))
            restarted = True
        best = fitted_point(hist, spec.constrained)
        low = lowest_excess(hist)
        low_all = lowest_excess(hist, held_only=False)
        out = dict(fit=spec.name, arm=spec.arm, constrained=spec.constrained, control=spec.control,
                   searched=list(COORDS), stages=list(stages), measure=MEASURE, lock_sha256=lock['sha256'],
                   n_evals=len(hist), n_calls=calls['n'], budget=int(maxfev), restarted=restarted,
                   restart_from=restart_from, messages=messages, any_meets=any(meets(r) for r in hist),
                   best_eval=None if best is None else int(best['eval']),
                   best_z=None if best is None else {k: float(best[f'z_{k}']) for k in COORDS},
                   best=None if best is None else dict(best),
                   lowest_excess_eval=None if low is None else int(low['eval']),
                   lowest_excess=None if low is None else float(low['excess_a']),
                   lowest_excess_all_eval=None if low_all is None else int(low_all['eval']),
                   lowest_excess_all=None if low_all is None else float(low_all['excess_a']),
                   **meets_counts(hist),
                   seconds=round(time.time() - t0, 1), host=_host(), lane=lane, time=_now(), **_commits())
        if best is not None:
            bz = out['best_z']
            out['factors'] = {k: coord_value(k, v) for k, v in bz.items()}
            out['at_bound'] = at_bound(bz) + [f'hold at an end on {w}' for w in F_.S_WIRINGS
                                              if best.get(f'hold_at_end_{w}')]
        archived = []
        for i in sorted({e for e in (out['best_eval'], out['lowest_excess_eval'], out['lowest_excess_all_eval'])
                         if e is not None}):
            archived += [str(p) for p in F_.archive_best(spec.arm, int(i))]
        out['archived'] = archived
        _write_json(out_dir() / f'fit_{spec.arm}.json', out)
    log(f'E170 {spec.name}: the fit ended after {len(hist)} evaluations ({calls["n"]} calls), '
        f'{time.time() - t0:.0f} s, {_now()}')
    return dict(fit=spec.name, n_evals=len(hist), n_calls=calls['n'])


def fit_record(spec: FitSpec) -> dict:
    return _read_json(out_dir() / f'fit_{spec.arm}.json')


def fitted_z(fit_name: str) -> Dict[str, float]:
    """A fit's coordinates for the reads: its classed point after the returns (the control's best point); RuntimeError
    where it has none."""
    spec = FITS[fit_name]
    rec = fit_record(spec)
    z = rec.get('classed_z') if not spec.control else rec.get('best_z')
    if not z:
        raise RuntimeError(f'{fit_name} has no {"best" if spec.control else "classed"} point (fit_{spec.arm}.json)')
    return {k: float(v) for k, v in z.items()}


def determined(fit_name: str, lane: str = 'det', threshold: float = F.NOT_DETERMINED, log=print) -> dict:
    """The single-factor returns of a fitted point (E136's `determined` with the constrained rule, OPEN_POINTS
    'determined_con'): each coordinate not at its start returned alone to it, both rates held again (warm starts from
    the fit's history), one evaluation each on S against half a; a factor is not determined when its return raises the
    fit's loss by under `threshold` and, for the constrained fit, the returned point still meets the ceiling; the point
    with every such factor returned is classed when its loss is within `threshold` of the best's (and meets the
    ceiling). Rows in determined_<arm>.csv, stages saved ('<arm>_det_<label>_<wiring>'); fit_<arm>.json gains
    'determined', 'classed_z', 'classed_loss', 'classed_meets', 'at_bound_classed'. Not for the control; a constrained
    fit with no point meeting the ceiling gets none."""
    from kcq import stage_readings as R
    spec = FITS[fit_name]
    if spec.control:
        raise ValueError('the control has no single-factor returns')
    lock = require_lock()
    require_rulings()
    rec = fit_record(spec)
    if not rec:
        raise RuntimeError(f'{fit_name} is not fitted yet (fit_{spec.arm}.json)')
    if rec.get('best_eval') is None:
        rec.update(determined=None, classed_z=None, classed_loss=None, determined_time=_now())
        _write_json(out_dir() / f'fit_{spec.arm}.json', rec)
        return rec
    with context() as F_:
        stages = _readable(F_)
        lock134 = R.require_lock()
        loss = FitLoss(spec, stages, lock134, lock['constraint'])
        m = FitModel(spec.arm, F_.S_WIRINGS, lock=lock134)
        m.seed(start_seeds(F_.S_WIRINGS))
        F_.restore_memory(m, pd.read_csv(history_path(spec), float_precision='round_trip'))
        best_z = {k: float(v) for k, v in rec['best_z'].items()}
        best_loss = float(rec['best']['loss_fit'])
        rows: List[dict] = []
        det: Dict[str, dict] = {}

        def evaluate(label: str, z: Dict[str, float]) -> dict:
            t1 = time.time()
            runs = m.run(z, tag_prefix=f'{spec.arm}_det_{label}_')
            res = loss(runs)
            F_.save_eval(spec.arm, f'det_{label}', runs)
            row = dict(label=label, **history_row(f'det_{label}', z, res, runs, time.time() - t1, lane))
            rows.append(row)
            _write_csv(pd.DataFrame(rows), out_dir() / f'determined_{spec.arm}.csv')
            log(liveness_line(spec.name, label, row['seconds'], holds_met(runs), 2 * len(runs), rss_gb(),
                              peak_rss_gb(), what='return'))
            del runs
            gc.collect()
            return row

        for k in COORDS:
            if best_z[k] == 0.0:
                det[k] = dict(returned_loss=best_loss, rise=0.0, determined=False, meets=True,
                              note='at its start value already')
                continue
            r = evaluate(f'{k}0', dict(best_z, **{k: 0.0}))
            rise = float(r['loss_fit']) - best_loss
            ok = (not spec.constrained) or meets(r)
            det[k] = dict(returned_loss=float(r['loss_fit']), rise=rise, determined=bool(rise >= threshold or not ok),
                          meets=bool(meets(r)), excess=float(r['excess_a']))
        free = [k for k in COORDS if not det[k]['determined'] and best_z[k] != 0.0]
        classed, classed_loss, classed_meets = dict(best_z), best_loss, True
        if free:
            z_all = dict(best_z, **{k: 0.0 for k in free})
            if len(free) == 1:
                l_all, m_all = det[free[0]]['returned_loss'], det[free[0]]['meets']
            else:
                r = evaluate('none', z_all)
                l_all, m_all = float(r['loss_fit']), meets(r)
            if l_all - best_loss <= threshold and (m_all or not spec.constrained):
                classed, classed_loss, classed_meets = z_all, l_all, bool(m_all)
        dets = [k for k in COORDS if det[k]['determined']]
        rec.update(determined=det, classed_z=classed, classed_loss=classed_loss, classed_meets=classed_meets,
                   not_determined_threshold=threshold, at_bound_classed=at_bound(classed, dets),
                   fitted_away=[k for k in NEW_COORDS if k not in dets], determined_time=_now(),
                   determined_commits=_commits())
        _write_json(out_dir() / f'fit_{spec.arm}.json', rec)
    log(f'E170 {fit_name}: the returns ended ({len(rows)} evaluations), {_now()}')
    return dict(fit=fit_name, n_returns=len(rows))


def saved_evals(spec: FitSpec) -> List[int]:
    """The evaluations of a fit whose stages this host saved (every S wiring's run.json under
    outputs/.../fit_<arm>/)."""
    d = local_dir(f'fit_{spec.arm}')
    hp = history_path(spec)
    evals = [int(i) for i in pd.read_csv(hp)['eval']] if hp.exists() else []
    return [i for i in evals if all((d / f'{spec.arm}_e{i}_{w}_run.json').exists() for w in F.S_WIRINGS)]


def part_archive(fit_name: str, evals: Optional[Sequence[int]] = None, log=print) -> List[int]:
    """The handover (E145's): the evaluations this host saved of a fit (default all, `saved_evals`) copied to the
    archive's fit_<arm>/ (E136's `archive_evals`), so that the host that resumes the fit, its archive of the best and
    the rescore find them. Run before another host resumes the fit."""
    spec = FITS[fit_name]
    evals = saved_evals(spec) if evals is None else [int(i) for i in evals]
    if not evals:
        return []
    with context() as F_:
        done = F_.archive_evals(spec.arm, evals)
    log(f'E170 {fit_name}: {len(done)} evaluations archived from {_host()}')
    return done


def co_rescore(spec: FitSpec) -> pd.DataFrame:
    """The constraint's two readings against both halves for every evaluation of a fit, from its history (no
    simulation): the matched reading and its excess, the reading at the criterion of record and its excess, and the
    constrained loss, per half; rescore_co_<arm>.csv."""
    h = pd.read_csv(history_path(spec), float_precision='round_trip')
    rows = []
    for _, r in h.iterrows():
        for half in HALF_OF:
            rows.append(dict(arm=spec.arm, eval=int(r['eval']), half=half, co_matched=r[f'co_matched_{half}'],
                             excess=r[f'excess_{half}'], co_record=r['co_record'],
                             excess_record=r[f'excess_record_{half}'], loss_sim=r['loss_sim'],
                             meets=bool(meets(r, half))))
    df = pd.DataFrame(rows)
    _write_csv(df, out_dir() / f'rescore_co_{spec.arm}.csv')
    return df


def part_rescore(fit_name: str, log=print) -> dict:
    """Every evaluation of a fit scored again with no simulation (E136's `rescore` in this experiment's folders: every
    measure, against half a and half b; the evaluations saved on this host or handed over to the archive, merged with
    other hosts' rows), and the constraint's readings against both halves from the history (`co_rescore`)."""
    spec = FITS[fit_name]
    with context() as F_:
        df = F_.rescore(spec.arm)
    co = co_rescore(spec)
    n = int(df['eval'].nunique()) if len(df) else 0
    log(f'E170 {fit_name}: {n} evaluations rescored')
    return dict(rescored=n, rows=int(len(df)), co_rows=int(len(co)))


def own_claim(tag: str, lane: str) -> bool:
    """Whether a fit's claim is this host's and lane's (a lane restarted by its supervisor or after the meshing guard
    takes it again)."""
    rec = _read_json(out_dir() / 'claims' / tag / 'claim.json')
    return bool(rec) and rec.get('host') == _host() and str(rec.get('lane')) == str(lane)


def part_fit(fit_name: str, lane: str, reclaim: bool = False, parts: Sequence[str] = ('fit', 'determined', 'rescore'),
             max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> dict:
    """One fit's lane: claimed ('fit_<name>' in results/.../claims/; this host's and lane's own claim is taken again;
    another's only with `reclaim`), then each part skipped where its record is complete: the fit, the returns (not for
    the control) and the rescore. The claim is released on an error, kept when the lane is stopped (SIGTERM) or
    restarts for its memory."""
    from experiments import E134_population_baseline as B
    spec = FITS[fit_name]
    tag = f'fit_{fit_name}'
    if not B.claim(tag, lane, reclaim or own_claim(tag, lane), root=out_dir()):
        raise RuntimeError(f'{fit_name} is claimed by another lane ({out_dir()}/claims/{tag}); --reclaim to take it')
    try:
        if 'fit' in parts and not fit_record(spec):
            fit(fit_name, lane, max_rss_gb=max_rss_gb, log=log)
        rec = fit_record(spec)
        if 'determined' in parts and rec and not spec.control and 'determined' not in rec:
            determined(fit_name, lane, log=log)
        if 'rescore' in parts and rec:
            part_rescore(fit_name, log)
    except (MemoryRestart, SystemExit, KeyboardInterrupt):
        raise
    except BaseException:
        B.release(tag, root=out_dir())
        raise
    return dict(fit=fit_name, lane=lane, done=bool(fit_record(spec)))


# ---------------------------------------------------------------------------
# the reads (E136's 28 at each fitted point, the control's 4, the start at the APL16 input)

@dataclass(frozen=True)
class ReadPt:
    """One read: a fitted point ('con', 'twin'), the control's best point ('perm') or the start ('start') on one
    wiring and one panel's input."""
    point: str
    panel: str
    wiring: str


def read_tag(pt: ReadPt) -> str:
    """'<point>_<panel>_<wiring>', e.g. 'con_megamat_P3'."""
    if pt.point not in (*FITS, 'start') or pt.panel not in PANELS or pt.wiring not in F.WIRINGS:
        raise ValueError(f'{pt}')
    return f'{pt.point}_{pt.panel}_{pt.wiring}'


def planned_reads() -> List[ReadPt]:
    """The 68 reads in a forward lane's order: for each fitted point (con, twin) megamat on T, then validation2, the
    mixtures and the APL16 input on the eight wirings; the control's megamat on T; the start on the APL16 input on the
    eight wirings."""
    pts = []
    for p in ('con', 'twin'):
        pts += [ReadPt(p, PANEL, w) for w in F.T_WIRINGS]
        pts += [ReadPt(p, q, w) for q in PANELS if q != PANEL for w in F.WIRINGS]
    pts += [ReadPt('perm', PANEL, w) for w in F.T_WIRINGS]
    pts += [ReadPt('start', 'apl16', w) for w in F.WIRINGS]
    return pts


def point_z(point: str) -> Dict[str, float]:
    """A read's coordinates: the start's (all 0), the control's best point, a fit's classed point."""
    if point == 'start':
        return dict.fromkeys(COORDS, 0.0)
    return fitted_z(point)


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def run_read(pt: ReadPt, z: Mapping[str, float], label: str = 'E170') -> dict:
    """One read without claiming or saving, E136's read at E170's model: on the wiring's held megamat point times the
    aplpn and kckc factors, the model built with the rung, the per-claw threshold and the KC factors for the read
    panel (`build_model`), both rates held exactly at the panel's operating point (E77's `hold_rates`, E136's
    `read_targets`), both conditions run with every stage saved (which must give the hold's outputs exactly); a
    megamat read with a per-claw threshold also reads its claws after it."""
    from experiments import E134_population_baseline as B
    from experiments.E77_input_screen import hold_rates
    from kcq import stage_readings as R
    t0 = time.time()
    lock134 = R.require_lock()
    p0, _ = F.start_params(pt.wiring)
    for k in ('aplpn', 'kckc'):
        for kk in F.FACTORS[k]:
            p0[kk] = p0[kk] * float(np.exp(z[k]))
    orn = B.panel_input(pt.panel)
    targets = F.read_targets(pt.wiring, pt.panel, orn.shape[1], lock134)
    built, fac = build_model(pt.wiring, pt.panel, p0, z, RUNG)
    hold = hold_rates(lambda: built.sim, target_off=targets[0], target_on=targets[1], params=dict(p0),
                      label=f'{label} {read_tag(pt)}', apl_bracket=F.HOLD_RANGE)
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(PANEL, 'held', pt.wiring), built, p, poff)
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{read_tag(pt)} {c}: the saved run differs from the hold's outputs")
    ct = CLAW_THR_UNIT * float(z['claw_thr'])
    out2 = None
    if ct > 0 and pt.panel == PANEL:
        out2 = B.run_stages(B.Point(PANEL, 'held', pt.wiring), built, p, poff,
                            claw_reader=F.claw_reader_after_threshold(ct))
    mp, rv, _ = built.vars()
    thr = np.asarray(rv.kc.thr, dtype=float).ravel()
    return dict(out=out, out_clawafter=out2, hold=hold, params=p, params_off=poff, targets=targets, built=built,
                fac=fac, thresholds=thr, claw_thr=ct if ct > 0 else None, p0=p0, seconds=round(time.time() - t0, 1),
                peak_rss_gb=round(peak_rss_gb(), 2))


def save_read(pt: ReadPt, z: Mapping[str, float], rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout; the claws after the threshold as '<tag>_clawafter'),
    its row in reads_<host>_<lane>.csv and its provenance (H.model_provenance) in provenance_read_<host>_<lane>.json.
    Returns the row."""
    from experiments import E134_population_baseline as B
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    tag = read_tag(pt)
    built, hold, p, poff = rr['built'], rr['hold'], rr['params'], rr['params_off']
    info = dict(model=B.FAMILY, wiring=pt.wiring, panel=pt.panel, reading='read', arm=pt.point,
                point=pt.point, z=dict(z), params=p, params_off=poff, claw_thr=rr['claw_thr'],
                e170=built.info.get('e170'), lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane,
                time=_now(), hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')})
    R.save_step3_run(tag, rr['out'], built.meta, built.orn, info, read_dirs())
    if rr.get('out_clawafter') is not None:
        R.save_step3_run(f'{tag}_clawafter', rr['out_clawafter'], built.meta, built.orn,
                         dict(info, tag=f'{tag}_clawafter', reading='read, claws after the threshold'), read_dirs())
    t_off, t_on, f_off, f_on = rr['targets']
    thr = rr['thresholds']
    row = dict(tag=tag, point=pt.point, panel=pt.panel, wiring=pt.wiring, **{f'z_{k}': float(z[k]) for k in COORDS},
               **{f'value_{k}': coord_value(k, z[k]) for k in COORDS}, claw_thr=rr['claw_thr'],
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        row.update({f'rate_{c}': float((rr['out'][c]['responses'].to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(rr['out'][c]['spike_counts'].to_numpy(dtype=float).max())})
    e = built.info.get('e170') or {}
    row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
               thr_max_over_min=float(np.nanmax(thr) / np.nanmin(thr)) if len(thr) and np.nanmin(thr) > 0 else np.nan,
               kc_thr_factor_min=e.get('thr_factor_min'), kc_thr_factor_max=e.get('thr_factor_max'),
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', row)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')}, params=p,
                               params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return row


def read(pt: ReadPt, lane: str, reclaim: bool = False, done: Optional[set] = None, log=print) -> Optional[dict]:
    """One read, claimed by mkdir of results/.../claims/<tag>/ (None if done or claimed elsewhere; released on
    failure): `run_read` at the point's coordinates, then `save_read`. Prints its seconds and memory only."""
    from experiments import E134_population_baseline as B
    tag = read_tag(pt)
    if done is not None and tag in done:
        return None
    lock = require_lock()
    require_rulings()
    z = point_z(pt.point)
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        log(f'E170 {tag}: claimed by another process, skipped')
        return None
    try:
        rr = run_read(pt, z)
        row = save_read(pt, z, rr, lane, lock)
        log(f"E170 read {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, {_now()}")
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


def part_read(lane: str, reverse: bool = False, reclaim: bool = False, log=print) -> None:
    """A lane of reads: every planned read whose point is written (the fits' classed points, the control's best, the
    start always), skipping what is done or claimed elsewhere."""
    def ready(p: str) -> bool:
        if p == 'start':
            return True
        try:
            fitted_z(p)
            return True
        except RuntimeError:
            return False
    pts = [pt for pt in planned_reads() if ready(pt.point)]
    for pt in (pts[::-1] if reverse else pts):
        read(pt, lane, reclaim, set(reads_table().tag), log)


# the score's names for E136's score functions (registered variants; not the fits' arm names, whose E136 read tags
# differ from this experiment's): the start (E139's F_inhadd1000 reads, and this experiment's start reads at the APL16
# input) and each fit's point
START = 'E170:start'
POINT_VARIANTS: Dict[str, str] = {'con': 'E170:con', 'twin': 'E170:twin', 'perm': 'E170:perm'}


def classed_tag(fit_name: str, wiring: str) -> str:
    """The saved evaluation of a fit's classed point on an S wiring (the control's best): its best evaluation
    ('<arm>_e<i>_<wiring>') where the classed point is the best, else the returns' evaluation of the classed point
    ('<arm>_det_<factor>0_<wiring>' for one factor returned, '<arm>_det_none_<wiring>' for more)."""
    spec = FITS[fit_name]
    rec = fit_record(spec)
    if rec.get('best_eval') is None:
        raise RuntimeError(f'{fit_name} has no fitted point')
    cz = rec.get('classed_z') or rec['best_z']
    back = [k for k in COORDS if float(rec['best_z'][k]) != 0.0 and float(cz[k]) == 0.0]
    if spec.control or not back:
        return f"{spec.arm}_e{int(rec['best_eval'])}_{wiring}"
    return f"{spec.arm}_det_{back[0]}0_{wiring}" if len(back) == 1 else f'{spec.arm}_det_none_{wiring}'


def load_point_run(pt, claw_after: bool = False):
    """A run of the score's names for E136's score functions (`pt` an E136 ReadPoint whose arm is START or one of
    POINT_VARIANTS), None if absent: the start's megamat, validation2 and mixture runs E139's F_inhadd1000 reads, its
    APL16 runs this experiment's start reads; a fit's megamat runs on S its classed point's evaluation (`classed_tag`),
    every other run its read under the committed lock (with `claw_after`, a megamat read's claws after the
    threshold)."""
    from kcq import stage_readings as R
    E139 = _e139()
    try:
        if pt.arm == START:
            if pt.panel != 'apl16':
                return E139.load_variant_run(types_ns(arm=E139.variant('F', RUNG), panel=pt.panel, wiring=pt.wiring))
            tag = read_tag(ReadPt('start', 'apl16', pt.wiring))
        else:
            fit_name = {v: k for k, v in POINT_VARIANTS.items()}[pt.arm]
            spec = FITS[fit_name]
            if pt.panel == PANEL and pt.wiring in F.S_WIRINGS:
                return R.load_step3_run(classed_tag(fit_name, pt.wiring),
                                        dirs=[local_dir(f'fit_{spec.arm}'), archive_dir() / f'fit_{spec.arm}'])
            tag = read_tag(ReadPt(fit_name, pt.panel, pt.wiring))
        run = R.load_step3_run(f'{tag}_clawafter' if claw_after and pt.panel == PANEL else tag, dirs=read_dirs())
    except (FileNotFoundError, RuntimeError, KeyError):
        return None
    return run if (run.info or {}).get('lock_sha256') == require_lock()['sha256'] else None


def types_ns(**kw):
    from types import SimpleNamespace
    return SimpleNamespace(**kw)


def inside_where_read(values: Mapping[str, float], ceiling: float, n_wirings: int = 4,
                      failed: Sequence[str] = ()) -> dict:
    """E160's class at megamat's somata against half b: a wiring is above where its reading exceeds half b's ceiling
    (half b's mean plus the most atypical fly's distance), or where its megamat read missed its hold (`failed`, the
    rulings: a co-response off the operating point does not count); the point is inside where read when it is above
    on fewer than E160's `need_of` of the wirings (three of four)."""
    need = _e160().need_of(n_wirings)
    v = {w: float(x) for w, x in values.items() if np.isfinite(float(x))}
    failed = sorted(set(map(str, failed)))
    above = sorted(set(w for w, x in v.items() if x > float(ceiling)) | set(failed))
    complete = len(set(v) | set(failed)) == int(n_wirings)
    return dict(n_above=len(above), above=above, failed_holds=failed, need=need, n_wirings=len(set(v) | set(failed)),
                complete=complete, inside=bool(complete and len(above) < need))


def constraint_price(con: Mapping[str, Mapping[str, float]], twin: Mapping[str, Mapping[str, float]],
                     spreads: Mapping[str, float], stages: Sequence[str], wirings: Sequence[str]) -> dict:
    """The price: the constrained point's megamat stage error minus the twin's, wiring by wiring on `wirings` (E136's
    `compare` with the family's spread: the standard error the larger of half the spread and the SD of the changes over
    sqrt(n)); within the bar when the mean change is under IMPROVE_SE standard errors and no stage's change is above
    that stage's spread."""
    m = F.compare({w: v['stage'] for w, v in con.items()}, {w: v['stage'] for w, v in twin.items()}, spreads['stage'],
                  wirings)
    st = {x: F.compare({w: v[x] for w, v in con.items()}, {w: v[x] for w, v in twin.items()}, spreads[x], wirings)
          for x in stages}
    if not m.get('complete') or not all(v.get('complete') for v in st.values()):
        return dict(complete=False, megamat=m, stages=st, within_bar=None)
    worse = [x for x, v in st.items() if v.get('worse_than_spread')]
    bar = F.IMPROVE_SE * m['se']
    return dict(complete=True, price=m['change'], bar=bar, within_bar=bool(m['change'] < bar and not worse),
                stage_worse=worse, megamat=m, stages=st)


def _reads_failed(point: str, reads: pd.DataFrame) -> List[str]:
    """A point's reads whose hold failed: at a bracket's bound, or a rate more than E136's HOLD_TOL (relative) from its
    target (E139's rule)."""
    bad = []
    if not len(reads) or 'point' not in reads.columns:
        return bad
    for r in reads[reads.point.astype(str) == point].itertuples():
        miss = [abs(float(getattr(r, f'rate_{c}')) - float(getattr(r, f'frac_{c}_target')))
                / float(getattr(r, f'frac_{c}_target')) for c in ('on', 'off')]
        if _e139()._truthy(r.at_bound_thr) or _e139()._truthy(r.at_bound_apl) or not max(miss) <= F.HOLD_TOL:
            bad.append(str(r.tag))
    return bad


NO_CLASSES: Tuple[Optional[str], ...] = (None, 'no class', 'reads missing')
NEAR_TIE_SHARE = 0.8
CLAWS_AFTER = 'claws after the threshold'


def is_classed(rec: Optional[Mapping]) -> bool:
    """Whether a point's class record gives it a class (not 'no class', not 'reads missing')."""
    return bool(rec) and rec.get('cls') not in NO_CLASSES


def restrict_to(rv, name: str, ref: str, wirings: Sequence[str]):
    """E143's `Resampled` (on the eight wirings) kept to one comparison: `name` and the reference `ref` (E143's
    `reclass` reads it as 'family'), both on `wirings` (E145's `restrict` with any reference)."""
    from experiments import E143_megamat_fly_sampling as E143
    idx = [F.WIRINGS.index(w) for w in wirings]

    def pick(d: Mapping[str, np.ndarray]) -> Dict[str, np.ndarray]:
        return {name: d[name][:, idx], 'family': d[ref][:, idx]} if name in d and ref in d else {}
    return E143.Resampled(mega={k: pick(d) for k, d in rv.mega.items()},
                          guard={k: pick(d) for k, d in rv.guard.items()},
                          panels={k: pick(d) for k, d in rv.panels.items()},
                          guard_panels={k: pick(d) for k, d in rv.guard_panels.items()})


def class_shares(rec: Mapping, name: str, ref: str, rv, wirings: Sequence[str]) -> Tuple[dict, List[dict]]:
    """One class through E143's resamples (as E145's score): the class recomputed on every reference (E143's
    `class_interval_rows` on `restrict_to`), the share of resamples giving the scored class, and 'near_tie' where that
    share is under NEAR_TIE_SHARE (the entry's rule 5). Returns (the class row, the comparisons' rows)."""
    from experiments import E143_megamat_fly_sampling as E143
    krow, rows = E143.class_interval_rows(EXPERIMENT, name, name, rec, restrict_to(rv, name, ref, wirings), None)
    krow = dict(krow, reference=ref, near_tie=bool(not (krow['share_scored'] >= NEAR_TIE_SHARE)))
    return krow, [dict(r, reference=ref) for r in rows]


def resampled_reading(classes: Mapping[str, Mapping], points: Sequence[str], log=print) -> Tuple[dict, pd.DataFrame,
                                                                                               pd.DataFrame]:
    """E143's resampled reading of the score's classes (the rulings' edit 6, as E145's `part_resampled`): the family,
    the start and the fitted points read once against all the flies on each input (E143's `read_runs`, saved under
    outputs/.../views/ and read again only where their wirings changed), E143's 1,000 resamples of its lock's flies as
    references with all the flies last (`resampled_values` on the eight wirings), and each point's classes against the
    family and against the start recomputed on each (`class_shares` on T). Returns (per point and reference the
    share, the class against all the flies and the near-tie; the class rows; the comparisons' rows)."""
    from experiments import E143_megamat_fly_sampling as E143
    e143_lock = E143.require_lock()
    names = [F.FAMILY, START] + [POINT_VARIANTS[n] for n in points]
    with score_context() as F_, E143.views_at(local_dir('views')):
        for name in names:
            load = (lambda pt, claw_after=False: F_.load_read(pt)) if name == F_.FAMILY else load_point_run
            for panel in PANELS:
                runs = {w: load(F_.ReadPoint(name, panel, w, None)) for w in F_.WIRINGS}
                runs = {w: r for w, r in runs.items() if r is not None}
                if not runs:
                    continue
                path = E143.views_path(name, panel)
                if path.exists() and sorted(set(pd.read_parquet(path, columns=['wiring'])['wiring'])) == sorted(runs):
                    continue
                t1 = time.time()
                df = E143.read_runs(name, panel, runs)
                df['n_wirings'] = len(runs)
                tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
                df.to_parquet(tmp, index=False)
                os.replace(tmp, path)
                log(f'E170 views {name} {panel}: {len(runs)} wirings, {time.time() - t1:.0f} s')
        keys = {E143.megamat_key(st): E143.megamat_key(st) for st in E143.LOSS_STAGES}
        keys.update({E143.side_key(k): k for k in E143.HOLDS_PANELS + E143.BESIDE_PANELS})
        sides = {}
        for key, lock_key in keys.items():
            sides[key] = E143.load_side(key, names)
            E143.check_side_flies(sides[key], E143.lock_flies(e143_lock, lock_key))
        draws = E143.resamples(e143_lock)
        rv = E143.resampled_values(e143_lock, draws, side_of=sides.__getitem__, wirings=F_.WIRINGS)
    out, krows, crows = {}, [], []
    for n in points:
        v = POINT_VARIANTS[n]
        for lab, ref in (('family', F.FAMILY), ('start', START)):
            rec = (classes.get(n) or {}).get(f'against_{lab}')
            if not rec or 'megamat' not in rec:
                continue
            krow, rows = class_shares(rec, v, ref, rv, F.T_WIRINGS)
            out.setdefault(n, {})[lab] = dict(cls=rec.get('cls'), share=krow['share_scored'],
                                              cls_all_flies=krow['cls_all_flies'], shares=krow['shares'],
                                              near_tie=krow['near_tie'])
            krows.append(dict(point=n, against=lab, **{k: (json.dumps(x) if k == 'shares' else x)
                                                       for k, x in krow.items()}))
            crows += [dict(point=n, against=lab, **r) for r in rows]
    rec = dict(points=out, n_boot=int(len(next(iter(rv.mega['stage'].values()))) - 1), boot_seed=E143.BOOT_SEED,
               near_tie_below=NEAR_TIE_SHARE, e143_lock_sha256=e143_lock.get('sha256'),
               reference="E143's resamples of all the stage's or panel's flies (the last reference all the flies); the "
                         "model read once against all the flies; the classes as scored on T against half b")
    return rec, pd.DataFrame(krows), pd.DataFrame(crows)


def constraint_rows(readings: Mapping[Tuple[str, str], Mapping[str, float]], co_rec: Mapping) -> pd.DataFrame:
    """score_constraint.csv's rows (the rulings' edit 8, a description: no point and no read): per point and set of
    wirings (`readings`: (point, 'S' or 'T') -> `ConstraintReading`'s dict on those runs), against each half its
    matched reading and excess, the half's ceiling and floor (its mean minus the most atypical fly's distance) with the
    mark 'below the flies\' range' under the floor, and the reading at the criterion of record with its excess."""
    rows = []
    for (point, which), cr in readings.items():
        for h in HALF_OF:
            ce = co_rec['ceilings'][h]
            floor = float(ce['half_mean']) - float(ce['atyp'])
            x = float(cr[f'co_matched_{h}'])
            rows.append(dict(point=point, wirings=which, half=h, co_matched=x, excess=float(cr[f'excess_{h}']),
                             ceiling=float(ce['ceiling']), floor=floor,
                             mark="below the flies' range" if x < floor else '',
                             co_record=float(cr['co_record']), excess_record=float(cr[f'excess_record_{h}'])))
    return pd.DataFrame(rows)


def meets_both(hist) -> dict:
    """From a fit's history (no simulation): the number of evaluations that meet both halves' ceilings on S (`meets`,
    both rates held) and the lowest strength loss among them (a description beside the letter: no point)."""
    rows = [r for r in _rows(hist) if meets(r, 'a') and meets(r, 'b')]
    best = min(rows, key=lambda r: (float(r['loss_sim']), int(r['eval']))) if rows else None
    return dict(n_meet_both=len(rows), lowest_strength=None if best is None else float(best['loss_sim']),
                lowest_strength_eval=None if best is None else int(best['eval']))


def claws_after_beside(before: Mapping[str, Mapping[str, Mapping[str, float]]],
                       after: Mapping[str, Mapping[str, Mapping[str, float]]], spreads: Mapping[str, float],
                       stages: Sequence[str], wirings: Sequence[str]) -> dict:
    """The rulings' edit 9, beside: per point the megamat stage error on `wirings` (the mean of each wiring's) with
    the claws read before the per-claw threshold (`before`, as the loss reads them) and after it (`after`; a point
    without a threshold the same runs), and the price of the constrained point against the twin both ways
    (`constraint_price`), a near-tie where 'within the bar' differs."""
    out = {}
    for n in before:
        out[n] = dict(stage_before=float(np.mean([before[n][w]['stage'] for w in wirings])) if before[n] else None,
                      stage_after=float(np.mean([after[n][w]['stage'] for w in wirings]))
                      if after.get(n) else None)
    if 'con' in before and 'twin' in before and after.get('con') and after.get('twin'):
        pb = constraint_price(before['con'], before['twin'], spreads, stages, wirings)
        pa = constraint_price(after['con'], after['twin'], spreads, stages, wirings)
        out['price'] = dict(before=pb.get('price'), after=pa.get('price'), within_bar_before=pb.get('within_bar'),
                            within_bar_after=pa.get('within_bar'),
                            near_tie=bool(pb.get('within_bar') is not None and pa.get('within_bar') is not None
                                          and pb['within_bar'] != pa['within_bar']))
    return out


@contextlib.contextmanager
def score_context() -> Iterator[object]:
    """E136 on the adopted measure with its records in this experiment's folders (no arms added) and the score's names
    registered (`load_point_run`); the registrations are removed after."""
    with _e139().e136() as F_, F_.paths(out=out_dir(), local=local_dir(), archive=archive_dir()):
        names = [START, *POINT_VARIANTS.values()]
        for n in names:
            F_.register_variant(n, load_point_run)
        try:
            yield F_
        finally:
            for n in names:
                F_.VARIANT_LOADERS.pop(n, None)


def part_score(resampled: bool = True, log=print) -> dict:
    """The score (the entry's classes and names, with the rulings' edits 6 to 9): the start, the twin's and the
    constrained fit's points through E139's `score_sets` (the megamat stages on all eight wirings against both halves
    and all flies, the held-out panels on the measure and on every view, the APL16 rows with the price's statistics and
    the realism flags, E137's readings and the somata without aa beside); per fitted point E136's classes (`classify`,
    on T against half b) against the unrefitted family and against the start (the family's spreads; against the start
    with the control's fall from the start under the permutations, as E136 reads it); E139's price on the APL effect
    against both; the failed holds; 'meets the ceiling where fitted' (the classed point's reading on S against half a);
    'inside where read' at matched response rates and at the criterion of record, a T wiring whose megamat read missed
    its hold counted above (a near-tie where they differ; `inside_where_read`); the price against the twin
    (`constraint_price`), and beside it with the claws read after the per-claw threshold (`claws_after_beside`); the
    co-response at the APL16 panel and at validation2's baseline six (E160's `run_coresponse`); score_constraint.csv
    (`constraint_rows`, `meets_both`); E143's resampled reading of every class (`resampled_reading`, a near-tie under
    0.8); and the outcome letter (`outcome_letter`; (a) only with both points classed). classes.json, score_*.csv,
    e143_class_shares.csv, e143_intervals_changes.csv, provenance_score.json."""
    from kcq import stage_readings as R
    t0 = time.time()
    lock = require_lock()
    require_rulings()
    ip = out_dir() / 'identity.csv'
    ident = identity_status(pd.read_csv(ip) if ip.exists() else pd.DataFrame(), lock)
    recs = {n: fit_record(FITS[n]) for n in FITS}
    co_rec = lock['constraint']
    co = ConstraintReading(co_rec)
    ce_b = float(co_rec['ceilings']['b']['ceiling'])
    with score_context() as F_:
        stages = _readable(F_)
        pts = [n for n in ('twin', 'con') if recs[n].get('classed_z')]
        allv = [F_.FAMILY, START] + [POINT_VARIANTS[n] for n in pts]
        S = _e139().score_sets(F_, allv, stages, label_of=lambda v: dict(point=v))
        mega, pv, spreads, guard, realism, parts = (S[k] for k in ('mega', 'pv', 'spreads', 'guard', 'realism',
                                                                   'parts'))
        control_fall = None
        if recs['perm'].get('best_eval') is not None:
            sp = F_.score_megamat(START, stages, 'held', F_.T_WIRINGS, perms=True)
            cp = F_.score_megamat(POINT_VARIANTS['perm'], stages, 'held', F_.T_WIRINGS, perms=True)
            if sp is not None and cp is not None:
                control_fall = float(np.mean([sp[f'stage_error_perm_{w}'] - cp[f'stage_error_perm_{w}']
                                              for w in F_.T_WIRINGS]))
        reads = reads_table()
        reads = reads[reads.lock_sha256.astype(str) == lock['sha256']] if 'lock_sha256' in reads else reads.iloc[:0]
        swap = lambda d: {**d, F_.FAMILY: d.get(START, {})}
        guard_start = dict(mega=swap(guard['mega']), panels=swap(guard['panels']), spreads=guard['spreads'])
        classes, co_rows, readings = {}, [], {}
        for which, ws in (('S', F_.S_WIRINGS), ('T', F_.T_WIRINGS)):
            runs = {w: load_point_run(types_ns(arm=START, panel=PANEL, wiring=w)) for w in ws}
            if all(r is not None for r in runs.values()):
                readings[('start', which)] = co(runs)
        for n in pts:
            v = POINT_VARIANTS[n]
            if v not in mega:
                classes[n] = dict(cls='reads missing')
                continue
            fam = F_.classify(v, stages, mega, pv, spreads, realism, recs[n], None, guard)
            st = F_.classify(v, stages, swap(mega), swap(pv), spreads, swap(realism), recs[n], control_fall,
                             guard_start)
            failed = _reads_failed(n, reads)
            for c in (fam, st):
                if failed:
                    c['reasons'].append('a hold fails: ' + ', '.join(failed))
                    c['cls'] = 'no class'
            rec = dict(against_family=fam, against_start=st, holds_failed=failed,
                       price_on_apl_effect=dict(family=_e139().price_of(parts, v, F_.FAMILY),
                                                start=_e139().price_of(parts, v, START)),
                       flagged_wirings={w: f for w, f in realism.get(v, {}).items() if f},
                       fit=dict(classed_z=recs[n].get('classed_z'), factors_classed={
                           k: coord_value(k, x) for k, x in (recs[n].get('classed_z') or {}).items()},
                           determined=recs[n].get('determined'), fitted_away=recs[n].get('fitted_away'),
                           at_bound_classed=recs[n].get('at_bound_classed'),
                           classed_meets=recs[n].get('classed_meets')))
            failed_t = [str(t).rsplit('_', 1)[-1] for t in failed if str(t).startswith(f'{n}_{PANEL}_')]
            for which, ws in (('S', F_.S_WIRINGS), ('T', F_.T_WIRINGS)):
                runs = {w: load_point_run(types_ns(arm=v, panel=PANEL, wiring=w)) for w in ws}
                if all(r is not None for r in runs.values()):
                    readings[(n, which)] = co(runs)
            cr = readings.get((n, 'T'))
            if cr is not None:
                rec['inside_where_read'] = inside_where_read({w: cr[f'co_matched_b_{w}'] for w in F_.T_WIRINGS}, ce_b,
                                                             failed=failed_t)
                rec['inside_at_record'] = inside_where_read({w: cr[f'co_record_{w}'] for w in F_.T_WIRINGS}, ce_b,
                                                            failed=failed_t)
                rec['near_tie_inside'] = bool(rec['inside_where_read']['inside'] != rec['inside_at_record']['inside'])
                co_rows += [dict(point=n, wiring=w, reading='megamat/kc_soma, half b',
                                 co_matched=cr[f'co_matched_b_{w}'], co_record=cr[f'co_record_{w}'], ceiling=ce_b,
                                 hold_failed=w in failed_t) for w in F_.T_WIRINGS]
            for reading, inp in (('apl16/on', 'apl16'), ('apl16/off', 'apl16'), ('validation2/k', 'validation2')):
                for w in F_.WIRINGS:
                    run = load_point_run(types_ns(arm=v, panel=inp, wiring=w))
                    if run is not None:
                        x = _e160().run_coresponse(run, reading, w)
                        co_rows.append(dict(point=n, wiring=w, reading=reading, co_record=x['value'],
                                            error=x['error'], flies_max_error=x['flies_max_error']))
            classes[n] = rec
        # beside: the megamat stage error on T and the price with the claws read after the per-claw threshold
        before = {n: {w: mega[POINT_VARIANTS[n]][w] for w in F_.T_WIRINGS} for n in pts if POINT_VARIANTS[n] in mega}
        after = {}
        for n in before:
            if float((recs[n].get('classed_z') or {}).get('claw_thr', 0.0)) > 0.0:
                sc = F_.score_megamat(POINT_VARIANTS[n], stages, 'held', F_.T_WIRINGS, claw_after=True)
                after[n] = F_.megamat_values(sc, stages, F_.T_WIRINGS) if sc is not None else None
            else:
                after[n] = before[n]
        claws = claws_after_beside(before, after, spreads, stages, F_.T_WIRINGS)
        letter, price = None, None
        both_classed = all(is_classed(classes.get(n, {}).get(f'against_{r}')) for n in ('con', 'twin')
                           for r in ('start', 'family'))
        if 'con' in classes and 'twin' in classes and 'against_start' in classes['con']:
            price = constraint_price(mega.get(POINT_VARIANTS['con'], {}), mega.get(POINT_VARIANTS['twin'], {}),
                                     spreads, stages, F_.T_WIRINGS)
            classes['con']['price_against_twin'] = price
            classes['con']['price_claws_after'] = claws.get('price')
            c = classes['con']
            letter = outcome_letter(not ident['exact'], bool(recs['con'].get('any_meets')),
                                    bool(recs['con'].get('classed_meets')),
                                    (c.get('inside_where_read') or {}).get('inside'), price.get('within_bar'),
                                    not c['flagged_wirings'], bool(recs['con'].get('at_bound_classed')),
                                    both_classed)
        elif recs['con'] and not recs['con'].get('any_meets'):
            letter = outcome_letter(not ident['exact'], False, None, None, None, None, None)
        con_rows = constraint_rows(readings, co_rec)
        hp = history_path(FITS['con'])
        mb = meets_both(pd.read_csv(hp, float_precision='round_trip')) if hp.exists() else None
        pd.DataFrame(S['mrows']).to_csv(out_dir() / 'score_megamat.csv', index=False)
        S['panels'].to_csv(out_dir() / 'score_panels.csv', index=False)
        S['g_panels'].to_csv(out_dir() / 'score_panels_all_views.csv', index=False)
        S['apl'].to_csv(out_dir() / 'score_apl16.csv', index=False)
        S['e137'].to_csv(out_dir() / 'score_panels_e137.csv', index=False)
        pd.DataFrame(co_rows).to_csv(out_dir() / 'score_coresponse.csv', index=False)
        con_rows.to_csv(out_dir() / 'score_constraint.csv', index=False)
    res = None
    if resampled and pts:
        res, krows, crows = resampled_reading(classes, pts, log)
        krows.to_csv(out_dir() / 'e143_class_shares.csv', index=False)
        crows.to_csv(out_dir() / 'e143_intervals_changes.csv', index=False)
        for n, by in res['points'].items():
            classes[n]['resampled'] = by
            classes[n]['near_ties'] = sorted(f'against the {r}' for r, x in by.items() if x['near_tie']) + \
                (['inside where read'] if classes[n].get('near_tie_inside') else []) + \
                (['within the bar, claws after the threshold'] if n == 'con' and (claws.get('price') or {}).get(
                    'near_tie') else [])
    out = dict(lock_sha256=lock['sha256'], stages=list(stages), measure=MEASURE, points=pts, spreads=spreads,
               control_fall=control_fall, control_fall_beside=dict(E136=0.040, E145=0.050), identities=ident,
               letter=letter, both_classed=both_classed, classes=classes, claws_after=claws,
               constraint=dict(file='score_constraint.csv', meets_both_on_S=mb,
                               note='a description: no point and no read'),
               resampled=res if res is not None else 'not read (resampled=False)', beside=S['beside'])
    _write_json(out_dir() / 'classes.json', out)
    _write_json(out_dir() / 'provenance_score.json', dict(part='score', script=SCRIPT, lock_sha256=lock['sha256'],
                                                          rulings_sha256=require_rulings()['sha256'],
                                                          e134_lock=R.require_lock().get('written'),
                                                          seconds=round(time.time() - t0, 1), host=_host(),
                                                          time=_now(), **_commits()))
    log(f'E170 score: written ({time.time() - t0:.0f} s)')
    return dict(letter=letter, points=pts)


# ---------------------------------------------------------------------------
# the claims and the confirming read (the rulings' edit 11: E161's ruling of 2026-12-03 16:50, section 2, against the
# start): once, after the score, the claims committed first

CONFIRM_READINGS: Tuple[str, ...] = ('validation2/i', 'validation2/j', 'cmix')
CLAIMS_NAME = 'claims.json'
CLAIMS_COPY = H.HERE / 'experiments' / 'E170_claims.json'
CONFIRM_RECORD = 'confirm_record.json'
MOVES_TOWARD = 'moves the co-response toward the flies'
NOT_AWAY = 'does not move it away'


def moves_class(point: Mapping[str, float], ref: Mapping[str, float], spread: float) -> dict:
    """E161's class on the co-response's absolute error (one-fly units) of a point against a reference, wiring by
    wiring: 'toward' where it falls by more than `spread` (the family's SD over its eight wirings at that reading),
    'away' where it rises by more; the point moves toward (away from) the flies on E160's `need_of` of the wirings (six
    of eight). Not classed where a wiring is missing."""
    ws = [w for w in point if w in ref and np.isfinite(point[w]) and np.isfinite(ref[w])]
    n_all = max(len(point), len(ref))
    need = _e160().need_of(n_all) if n_all else 0
    if not ws or len(ws) < n_all or not np.isfinite(spread):
        return dict(classed=False, n=len(ws))
    ch = {w: abs(float(point[w])) - abs(float(ref[w])) for w in ws}
    n_t = int(sum(c < -spread for c in ch.values()))
    n_a = int(sum(c > spread for c in ch.values()))
    return dict(classed=True, n=len(ws), need=need, spread=float(spread), changes=ch, n_toward=n_t, n_away=n_a,
                moves_toward=bool(n_t >= need), moves_away=bool(n_a >= need),
                mean_change=float(np.mean(list(ch.values()))))


def claim_holds(claim: str, cls: Mapping) -> Optional[bool]:
    """Whether a claim holds on a reading's class (None where it is not classed: it counts as not held)."""
    if not cls.get('classed'):
        return None
    return bool(cls['moves_toward']) if claim == MOVES_TOWARD else bool(not cls['moves_away'])


def confirmed_of(holds: Mapping[str, Optional[bool]]) -> bool:
    """"Confirmed": two or more of the three claims hold (a reading not classed counts as not held)."""
    return bool(sum(bool(v) for v in holds.values()) >= 2)


def _co_errors(name: str, panel: str, reading: str, claims: Optional[Path] = None,
               matched: bool = False) -> Dict[str, float]:
    """A name's co-response error (one-fly units, E160's reading of record; `matched`: at matched response rates) at a
    reading on the eight wirings, through E160's hook (`run_coresponse`, a confirming reading only with `claims`)."""
    E160 = _e160()
    out = {}
    with score_context() as F_:
        for w in F_.WIRINGS:
            run = (F_.load_read(F_.ReadPoint(name, panel, w, None)) if name == F_.FAMILY
                   else load_point_run(types_ns(arm=name, panel=panel, wiring=w)))
            if run is None:
                continue
            if matched:
                rd = E160.CMIX_OF_RECORD if reading == 'cmix' else reading
                row, _ = E160.model_stats(E160.values_at(run, rd, w).values, rd, E160.RECORD_READING)
                out[w] = float(row['matched_error'])
            else:
                out[w] = float(E160.run_coresponse(run, reading, w, claims=claims)['error'])
    return out


def claims_contents(log=print) -> dict:
    """The claims (by rule, before the read): the point (the twin's; the constrained fit has none) and its class at
    megamat's somata against the start by the reading of record (`moves_class`, the family's spread); at each
    confirming reading, "moves the co-response toward the flies" if it does so there, otherwise "does not move it
    away"; the rule for "confirmed"; the readings; the sha256 of the lock, the rulings' record, the score's classes,
    E160's addendum and E137's lock."""
    lock = require_lock()
    rul = require_rulings()
    cl = out_dir() / 'classes.json'
    if not cl.exists():
        raise RuntimeError('no score yet (classes.json): the claims follow the score')
    E160 = _e160()
    add = E160.require_addendum()
    points = [n for n in json.loads(cl.read_text()).get('points', [])]
    fam = _co_errors(F.FAMILY, PANEL, CO_READING)
    spread = float(np.std([abs(v) for v in fam.values()], ddof=1))
    start = _co_errors(START, PANEL, CO_READING)
    pts = {}
    for n in points:
        mine = _co_errors(POINT_VARIANTS[n], PANEL, CO_READING)
        mc = moves_class(mine, start, spread)
        claim = MOVES_TOWARD if mc.get('moves_toward') else NOT_AWAY
        pts[n] = dict(megamat=dict(mc, point=mine, start=start, family=fam),
                      claims={r: claim for r in CONFIRM_READINGS})
        log(f'E170 claims: {n}: "{claim}" at each confirming reading')
    e137 = H.HERE / 'experiments' / 'E137_lock.json'
    rec = dict(experiment=EXPERIMENT, part='claims', script=SCRIPT,
               ruling=("notes/E170_rulings.md (g) and edit 11, by E161's ruling of 2026-12-03 16:50, section 2: the "
                       "confirming readings read once, after the score, with these committed claims, against the "
                       "start"),
               against='the start (E139:F_inhadd1000, its reads)', points=pts,
               rule=dict(claims=f'"{MOVES_TOWARD}" where the point moves it toward the flies at megamat\'s somata by '
                                f'the reading of record (|error| falls by more than the family\'s spread on six of '
                                f'eight wirings, against the start); otherwise "{NOT_AWAY}" (|error| rises by more '
                                f'than the spread on fewer than six of eight)',
                         confirmed='two or more of the three claims hold; a reading not classed counts as not held',
                         spread="the SD over the family's eight wirings of its absolute error at that reading"),
               readings=list(CONFIRM_READINGS), cmix_reading=E160.CMIX_OF_RECORD,
               megamat_spread=spread, lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
               classes_sha256=_sha256_file(cl), e160_addendum_sha256=add['sha256'],
               e137_lock_sha256=_sha256_file(e137), host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec), default=str))
    rec['sha256'] = _lock_sha(rec)
    return rec


def make_claims(log=print) -> dict:
    """Writes the claims (experiments/E170_claims.json and results/.../claims.json, the same bytes); never
    rewritten. Commit the copy as the last commit before the read."""
    if CLAIMS_COPY.exists() or (out_dir() / CLAIMS_NAME).exists():
        raise RuntimeError('the claims exist: they are never written again')
    rec = claims_contents(log)
    txt = json.dumps(rec, indent=1) + '\n'
    CLAIMS_COPY.write_text(txt)
    tmp = (out_dir() / CLAIMS_NAME).with_name(f'.{CLAIMS_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, out_dir() / CLAIMS_NAME)
    log(f"wrote {CLAIMS_COPY} (sha256 {rec['sha256']}); commit it before the read")
    return rec


def require_claims() -> dict:
    """The committed claims: CLAIMS_COPY committed with no uncommitted change, the same bytes in results/, its sha256
    its contents', and the score's classes unchanged since (PermissionError or ValueError otherwise)."""
    from kcq import stage_readings as R
    if not CLAIMS_COPY.exists() or not R._committed(CLAIMS_COPY):
        raise PermissionError(f'{CLAIMS_COPY.name} is not written and committed (--part claims, then commit)')
    sh = out_dir() / CLAIMS_NAME
    if not sh.exists() or sh.read_bytes() != CLAIMS_COPY.read_bytes():
        raise PermissionError(f'{sh} differs from the committed {CLAIMS_COPY.name}')
    rec = json.loads(CLAIMS_COPY.read_text())
    if rec.get('sha256') != _lock_sha(rec):
        raise ValueError(f'{CLAIMS_COPY.name}: its sha256 does not match its contents')
    if rec.get('classes_sha256') != _sha256_file(out_dir() / 'classes.json'):
        raise ValueError("the score's classes changed after the claims: the read refuses")
    return rec


def confirm_guard(fam: Mapping[str, Mapping[str, float]], tol: float = IDENTITY_TOL) -> dict:
    """The family through the hook against E160's part C values (part_c_values.csv: the family held, the reading of
    record; the control mixtures on E137's first block) at each confirming reading: the largest difference of the
    co-response and 'ok' within `tol`."""
    E160 = _e160()
    v = pd.read_csv(E160.results_dir() / 'part_c_values.csv')
    v = v[(v.group == E160.FAMILY_HELD[0]) & (v.name == E160.FAMILY_HELD[1]) & (v.reading_name == E160.RECORD_READING)]
    out = {}
    for r, vals in fam.items():
        rd = E160.CMIX_OF_RECORD if r == 'cmix' else r
        x = v[v.reading == rd].set_index('wiring')['co_response']
        d = [abs(float(x[w]) - float(vals[w])) for w in vals if w in x.index]
        out[r] = dict(max_abs_diff=max(d) if d else None, n=len(d), ok=bool(d and len(d) == len(vals)
                                                                             and max(d) <= tol))
    return dict(readings=out, ok=all(o['ok'] for o in out.values()))


def part_confirm(log=print) -> dict:
    """The confirming read, once (edit 11): requires the committed claims (`require_claims`) and E160's addendum
    open; refuses a second run. The family through E160's hook must return E160's part C values (`confirm_guard`),
    else nothing is classed and a planner is asked. Then each point and the start on the eight wirings at
    validation2's sets i and j and the control mixtures (E160's `run_coresponse` with the claims), each point's class
    against the start (`moves_class`, the family's spread at the reading), each claim held, did not hold or not
    classed (`claim_holds`), 'confirmed' (`confirmed_of`); beside, the same at matched response rates, a claim that
    differs there a near-tie. confirm_values.csv, confirm_record.json, provenance_confirm.json."""
    t0 = time.time()
    if (out_dir() / CONFIRM_RECORD).exists():
        raise RuntimeError('the confirming read has run: it refuses a second run (the first values are kept)')
    cl = require_claims()
    E160 = _e160()
    E160.require_addendum()
    rows, fam, rec_points = [], {}, {}
    inp = {'validation2/i': 'validation2', 'validation2/j': 'validation2', 'cmix': 'mixtures'}
    for r in CONFIRM_READINGS:
        fam[r] = _co_errors(F.FAMILY, inp[r], r, claims=CLAIMS_COPY)
    with score_context() as F_:
        guard = confirm_guard({r: {w: float(E160.run_coresponse(
            F_.load_read(F_.ReadPoint(F_.FAMILY, inp[r], w, None)), r, w, claims=CLAIMS_COPY)['value'])
            for w in F_.WIRINGS} for r in CONFIRM_READINGS})
    if not guard['ok']:
        rec = dict(guard=guard, classed=False, note='the guard fails: nothing is classed; a planner is asked',
                   claims_sha256=cl['sha256'], host=_host(), time=_now())
        _write_json(out_dir() / CONFIRM_RECORD, rec)
        log('E170 confirm: the guard fails; nothing is classed')
        return rec
    start = {r: _co_errors(START, inp[r], r, claims=CLAIMS_COPY) for r in CONFIRM_READINGS}
    start_m = {r: _co_errors(START, inp[r], r, matched=True) for r in CONFIRM_READINGS}
    fam_m = {r: _co_errors(F.FAMILY, inp[r], r, matched=True) for r in CONFIRM_READINGS}
    for n, pc in cl['points'].items():
        v = POINT_VARIANTS[n]
        by = {}
        for r in CONFIRM_READINGS:
            sp = float(np.std([abs(x) for x in fam[r].values()], ddof=1))
            sp_m = float(np.std([abs(x) for x in fam_m[r].values()], ddof=1))
            mine = _co_errors(v, inp[r], r, claims=CLAIMS_COPY)
            mine_m = _co_errors(v, inp[r], r, matched=True)
            c, cm = moves_class(mine, start[r], sp), moves_class(mine_m, start_m[r], sp_m)
            claim = pc['claims'][r]
            h, hm = claim_holds(claim, c), claim_holds(claim, cm)
            by[r] = dict(claim=claim, holds=h, holds_matched=hm, near_tie=bool(h != hm), cls=c, cls_matched=cm)
            for w in F.WIRINGS:
                rows.append(dict(point=n, reading=r, wiring=w, error=mine.get(w), start_error=start[r].get(w),
                                 family_error=fam[r].get(w), matched_error=mine_m.get(w),
                                 start_matched_error=start_m[r].get(w), family_matched_error=fam_m[r].get(w)))
        rec_points[n] = dict(readings=by, confirmed=confirmed_of({r: x['holds'] for r, x in by.items()}),
                             confirmed_matched=confirmed_of({r: x['holds_matched'] for r, x in by.items()}))
        log(f"E170 confirm: {n}: confirmed {rec_points[n]['confirmed']}")
    _write_csv(pd.DataFrame(rows), out_dir() / 'confirm_values.csv')
    rec = dict(guard=guard, classed=True, points=rec_points, claims_sha256=cl['sha256'], against='the start',
               host=_host(), time=_now())
    _write_json(out_dir() / CONFIRM_RECORD, rec)
    _write_json(out_dir() / 'provenance_confirm.json', dict(part='confirm', script=SCRIPT, claims_sha256=cl['sha256'],
                                                            seconds=round(time.time() - t0, 1), host=_host(),
                                                            time=_now(), **_commits()))
    return rec


# ---------------------------------------------------------------------------
# the archive's params.csv

def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per run the archive holds
    (<tag>_run.json in fit_<arm>/ and read/), with its point, panel, wiring, reading, evaluation, coordinates and
    their values, both conditions' absolute parameters, the per-claw threshold, the antennal lobe's terms, the KC
    factors' record and where and when it ran."""
    arch = Path(arch) if arch is not None else archive_dir()
    rows = []
    for p in sorted(arch.glob('*/*_run.json')):
        d = json.loads(p.read_text())
        z = d.get('z') or {}
        e = d.get('e170') or {}
        r = dict(tag=d['tag'], variant=d['tag'], subdir=p.parent.name, arm=d.get('arm'), panel=d.get('panel'),
                 wiring=d.get('wiring'), reading=d.get('reading'), eval=d.get('eval'), model=d.get('model'),
                 kind=(f"{FIT_OF_ARM.get(str(d.get('arm')), d.get('arm'))}: evaluation {d.get('eval')} on searched "
                       f"wiring {d.get('wiring')}" if d.get('reading') == 'fit' else
                       f"{d.get('point', d.get('arm'))} read on the {d.get('panel')} input, wiring {d.get('wiring')}, "
                       f"both response rates held"))
        r.update({f'z_{k}': v for k, v in z.items()})
        r.update({f'value_{k}': coord_value(k, v) for k, v in z.items() if k in COORDS})
        r.update({k: (d.get('params') or {}).get(k) for k in F.VARIANT_PARAMS})
        r.update({f'off_{k}': (d.get('params_off') or {}).get(k) for k in F.VARIANT_PARAMS})
        r.update(claw_thr=d.get('claw_thr'), pn_inhadd=rung_kws(RUNG)['pn_inhadd'], pn_inhsc=rung_kws(RUNG)['pn_inhsc'],
                 power=e.get('power'), exponent=e.get('exponent'), thr_factor_min=e.get('thr_factor_min'),
                 thr_factor_max=e.get('thr_factor_max'), host=d.get('host'), lane=d.get('lane'), time=d.get('time'))
        rows.append(r)
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no <tag>_run.json under {arch}/<folder>/')
    _write_csv(df, out_dir() / 'variants.csv')
    return df


# ---------------------------------------------------------------------------

def _term(signum, frame):
    raise SystemExit(128 + int(signum))


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'prep', 'step0', 'rulings', 'fit',
                                                      'determined', 'rescore', 'archive', 'read', 'score', 'claims',
                                                      'confirm', 'variants'))
    ap.add_argument('--fit', choices=tuple(FITS))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--tables', nargs='+', default=['start'], choices=('start', 'beside'),
                    help='--part step0: the start values (before the fits) or the tables beside them')
    ap.add_argument('--identities', nargs='+', default=['co', 'start', 'builder', 'drive'],
                    choices=('co', 'start', 'builder', 'drive'))
    ap.add_argument('--wirings', nargs='+', help="--part identity: the builder's wirings (default S); --part prep: "
                                                  "the drive's (default all eight)")
    ap.add_argument('--skip-done', action='store_true',
                    help='--part identity: skip what identity.csv already holds with differ 0')
    ap.add_argument('--evals', nargs='+', type=int, help='--part archive: these evaluations (default all saved here)')
    ap.add_argument('--fit-parts', nargs='+', default=['fit', 'determined', 'rescore'],
                    choices=('fit', 'determined', 'rescore'))
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help='--part fit: exit with code 75 after an evaluation above this memory (0: never)')
    a = ap.parse_args(argv)
    signal.signal(signal.SIGTERM, _term)
    if a.part == 'lock':
        rec = make_lock()
        print(f"E170 lock: sha256 {rec['sha256']}, {len(rec['open_points'])} open points", flush=True)
    elif a.part == 'step0':
        print(json.dumps(part_step0(a.tables), default=str), flush=True)
    elif a.part == 'identity':
        rec = part_identity(a.identities, a.wirings, a.skip_done)
        print(json.dumps({k: rec.get(k) for k in ('exact', 'missing', 'failed', 'n_rows', 'seconds')}, default=str),
              flush=True)
    elif a.part == 'rulings':
        rec = make_rulings()
        print(f"E170 rulings' record: sha256 {rec['sha256']}", flush=True)
    elif a.part == 'prep':
        print(json.dumps(part_prep(tuple(a.wirings or F.WIRINGS))), flush=True)
    elif a.part in ('fit', 'determined', 'rescore', 'archive'):
        if a.fit is None:
            raise SystemExit(f'--part {a.part} needs --fit')
        if a.part == 'fit':
            try:
                print(json.dumps(part_fit(a.fit, a.lane, a.reclaim, a.fit_parts, a.max_rss_gb or None)), flush=True)
            except MemoryRestart as e:
                print(f'E170 {a.fit}: {e}; exiting for a restart from the history', flush=True)
                raise SystemExit(EXIT_RESTART)
        elif a.part == 'determined':
            print(json.dumps(determined(a.fit, a.lane)), flush=True)
        elif a.part == 'rescore':
            print(json.dumps(part_rescore(a.fit)), flush=True)
        else:
            print(json.dumps(part_archive(a.fit, a.evals)), flush=True)
    elif a.part == 'read':
        part_read(a.lane, a.reverse, a.reclaim)
    elif a.part == 'score':
        print(json.dumps(part_score()), flush=True)
    elif a.part == 'claims':
        rec = make_claims()
        print(f"E170 claims: sha256 {rec['sha256']}", flush=True)
    elif a.part == 'confirm':
        rec = part_confirm()
        print(json.dumps({n: dict(confirmed=x['confirmed'], confirmed_matched=x['confirmed_matched'])
                          for n, x in (rec.get('points') or {}).items()}), flush=True)
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)


if __name__ == '__main__':
    main()

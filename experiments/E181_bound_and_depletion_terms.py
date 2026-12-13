#!/usr/bin/env python3
"""E181, a bound on the late firing and the depletion at the fitted model's calyx, at two additive terms: the firing
ceiling, threshold accommodation and bouton depletion at the fitted model (its own term, 1017) and at its calyx at the
additive term 3141, read at the flies' pulses (experiment_priorities.md, E181; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-13 12:44; notes/new_directions_2026-12-13.md; moved by viki 2026-12-13 13:06
under the idle-host rule; claimed by hal 2026-12-13 13:07; code by hal's Opus code subagent). Reads at fixed values
named beforehand on E175's runner: no fit, no search, no olfsysm change (bouton_ves_p, bouton_tau_r,
kc_refractory_period, kc_adapt_inc, kc_adapt_tau, kc_accom_k and kc_accom_tau are existing options).

Definitions (the lock, experiments/E181_lock.json, committed before any read; `lock_contents`):
- the bases: the fitted model (E136's A1 at its classed point, the additive term 1017 and the PN gain x1.09; E175's
  'fitted', at E175's lock's coordinates) and its calyx at the additive term 3141 at the rule's gain (E174's cell
  BK_a3141_g1, E178's arm 'BK-a3141-g1', at E178's lock's coordinates, E174's `Cell.z`);
- the bounds at their values of record: the firing ceiling (E175's ceil3: a 3 ms refractory period, 0.1114 of the
  threshold per spike over 3 s) and threshold accommodation (E176's passing point a500t: k 5.42, 500 ms);
- the depletions (bouton_ves_p, bouton_tau_r): release probability 0.01, 0.02 and 0.03 with recovery over 1 s (E177's
  dep0.01, dep0.02, dep0.03; `E177.make_spec`'s), and 0.05 with recovery over olfsysm's default 0.2 s, the steady state
  of dep0.01 ('dep0.01-r0.2');
- the ten arms (ARMS): at the fitted model dep0.01-r0.2, dep0.02, ceil3, a500t, dep0.01 with ceil3, dep0.01 with a500t;
  at the cell at 3141 dep0.01, dep0.03, ceil3, a500t; each E175's `Arm` with the arm's kwargs on its base;
- the pulses, windows, hold and readings: E175's at the flies' pulses (megamat, validation2 and the mixtures at 3 s,
  the APL16 input at 2 s); at 0.5 s ('-p05') E134's reading of the whole half second (E177's `twin_kws`), both rates
  held at E136's `read_targets` (E139's hold);
- the references: the unrefitted family at the same pulse (E139's classes); the arm's own base ("free", "bounds the
  late firing", step 2's rule; E177's fitted model with depletion at 0.01 for the arms built on it, OPEN_POINTS
  combined_reference); the fitted model at the pulse ("adds"); at the flies' pulses E175's, E177's and E178's reads, at
  0.5 s those of record (E136's family and A1, E174's BK_a3141_g1, E177's fitted-dep0.01-p05).

Parts (CLI `--part`):
- lock (no simulation): experiments/E181_lock.json and results/.../lock.json, the same bytes (`--draft`: the committed
  copy only, marked a draft); commit the copy before step 0;
- step0 (no simulation, under the committed lock): the entry's quoted values from the tables of record (within 0.001),
  the bases' saved reads classed by this script's score path, the flies' yardsticks, and E178's score of record against
  the entry's values of the cell (the arms at 3141 open only where they agree and E178's reads are complete);
- identity (part I): on P3, 0 differing counts and responses each, the new path against E177's fitted-dep0.01 on
  megamat at 3 s, E176's calyx1000-a500t on megamat at 3 s, E175's calyx1000-ceil3 on the APL16 input at 2 s and E178's
  BK-a3141-g1 on megamat at 3 s (identity_<digest[:12]>.csv and .json for the code state, which every lane needs); a
  stage matrix beyond E175's WINDOW_TOL, differing spike times or a hold's parameter or factor beyond a relative 1e-12
  of the saved run file's stops the lanes, an error of the path and not (z); a last-bit row gates nothing and is named
  with both hosts (IDENTITY_GATE);
- rulings (`--record <json>`): the planner's rulings on the lock's OPEN_POINTS; the score and steps 2 and 3 need them;
- step1 (lanes): the ten arms on megamat at 3 s and the APL16 input at 2 s on T, 80 reads, the fitted model's arms first;
  the arms at 3141 only once step 0 opens them (a forward lane stops there, a reverse lane skips them);
- score (no simulation): the classes at each pulse apart, step 2's and step 3's arms and the outcomes (classes.json);
- step2 (lanes, gated): the score's arms (`step2_rule`, at most five): S on megamat and the APL16 input, validation2 and
  the mixtures at 3 s on the eight wirings, 24 reads an arm;
- step3 (lanes, gated): megamat at 0.5 s on the eight wirings for each arm of step 2, 8 reads an arm;
- step3p (lanes, gated): validation2, the mixtures and the APL16 input at 0.5 s on the eight wirings for each arm of step
  3 that improves there with no megamat stage worse on any view (`step3p_rule`), 24 reads an arm;
- variants: variants.csv for the model-output archive's params.csv; list: the planned reads and their state.

A lane exits with E175's EXIT_RESTART (75) after a read once its memory passes `--max-rss-gb` (coordination/
mem_guarded.sh restarts it; done and claimed reads are skipped), and runs the code it imported at its start.

The rulings on the lock's open points (notes/E181_rulings.md; planned by a Fable subagent, claude-fable-5-2, spawned
from viki 2026-12-13 15:04), applied before the lock's record (edits 1 to 4 of notes/E181_rulings_draft.md, section 3):
- edit 1: the outcomes (a) to (h), the realism and the gate in the entry's words and chances, and the descriptions
  beside named in the lock;
- edit 2: part I reads the hold to a relative HOLD_PARAM_RTOL (`hold_rows`) and stops the lanes for differing spike
  times, as the ruling on E180's part I reads a hold's last bit (`identity_summary`, `identity_record`);
- edit 3: the letter is given once it cannot change (`letter_of`): an arm at 3141 that adds and cannot hold no longer
  makes it wait, (b) names what pays and whether the cell pays it, and the gap is written in fixed words (GAP_WORDS);
  beside, (d)'s words, (h) under both readings and (c)'s clauses (`beside_letters`);
- edit 4: step 2's order against the fit half and all the flies beside (`step2_rule`), and the time course on T beside
  (`carries_record`), its sign in words for the faster recovery (CARRY_WORDS).
No read path, arm, bar, count or class changes.

Holds (CLAUDE.md, the entry): only Pratyush's hemibrain (the family's eight wirings); no olfsysm change; no input factor
searched; no fit; only Yang's processed products; Remy's bouton fly 2022-10-21 fly02 stays out (E134's lock); the
mixtures held out (read, not fitted).

Concentrations: megamat at 10^-3. Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data
within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Outputs: results/E181_bound_and_depletion_terms/ (lock.json, rulings.json, step0*, identity_*, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score_*.csv, classes.json, provenance_*.json, variants.csv); the reads'
runs in outputs/E181_bound_and_depletion_terms/read/ and data/model_outputs/E181_bound_and_depletion_terms/read/
(E175's layout).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E181_bound_and_depletion_terms --part lock | score | variants | list
    ./venv/bin/python -u -m experiments.E181_bound_and_depletion_terms --part rulings --record <rulings json>
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E181_bound_and_depletion_terms --part step0 | identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E181_bound_and_depletion_terms --part step1 --lane <host>-<n> [--reverse] [--max-rss-gb 30]
"""
from __future__ import annotations

import argparse
import gc
import json
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from experiments import E175_flies_pulse_stages as P

EXPERIMENT = 'E181_bound_and_depletion_terms'
SCRIPT = 'experiments/E181_bound_and_depletion_terms.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E181_lock.json'
LABEL = 'E181'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44'
PLAN_NOTE = 'notes/new_directions_2026-12-13.md'
ENTRY = ("experiment_priorities.md item E181 (" + PLAN_NOTE + "; planned by " + PLANNER + "; moved by viki 2026-12-13 "
         "13:06 under the idle-host rule on viki's brief of 2026-12-13 12:44; claimed by hal 2026-12-13 13:07)")
CANONICAL_NAME = "a bound on the late firing and the depletion at the fitted model's calyx, at two additive terms"
EXIT_RESTART = P.EXIT_RESTART
DEFAULT_MAX_RSS_GB = P.DEFAULT_MAX_RSS_GB
ReadPt = P.ReadPt

# ---------------------------------------------------------------------------
# the bases, the bounds, the depletions and the arms

FAMILY, FITTED, CALYX = 'family', 'fitted', 'calyx1000'
# the fitted model's calyx at the additive term 3141 at the rule's gain: E174's cell BK_a3141_g1, E178's arm (its
# `arm_name`), read on E175's runner on the fitted model's base at the cell's coordinates
CELL = 'BK_a3141_g1'
CELL_ARM = 'BK-a3141-g1'
# the arms' bases, and the base read only by part I (E176's passing point and E175's ceiling at the calyx at 1000)
BASES: Tuple[str, ...] = (FITTED, CELL_ARM)
IDENTITY_ONLY_BASES: Tuple[str, ...] = (CALYX,)
# each base's base on E175's runner (its E136 arm and claw reader)
E175_BASE: Dict[str, str] = {FITTED: FITTED, CELL_ARM: FITTED, CALYX: CALYX}
# E177's arm that holds at the flies' pulses: the fitted model with depletion at 0.01, recovery over 1 s
DEP_REF = 'fitted-dep0.01'
# the depletions, named by their steady state (release probability x recovery) as E177 names them, '-r0.2' for the
# recovery over olfsysm's default 0.2 s: (bouton_ves_p, bouton_tau_r); 0.05 written as such, since 0.01 / 0.2 is
# 0.049999999999999996 in floating point
DEPLETIONS: Dict[str, Tuple[float, float]] = {
    'dep0.01': (0.01, 1.0), 'dep0.02': (0.02, 1.0), 'dep0.03': (0.03, 1.0), 'dep0.01-r0.2': (0.05, 0.2)}
# the depletion of the steady state 0.01 at recovery over 1 s, the fast-recovery arm's twin (E177's)
FAST_RECOVERY = 'dep0.01-r0.2'
# the two bounds at their values of record: E175's firing ceiling (E82's B2_fit0_tau3) and E176's passing point
# (a500t: k 5.42, tau 500 ms; E176's lock's ladder value)
CEILING, ACCOM = 'ceil3', 'a500t'
ACCOM_K = 5.424690937011326
ACCOM_TAU = 0.5
BOUNDS: Dict[str, Tuple[Tuple[str, float], ...]] = {
    CEILING: tuple(sorted((k, float(v)) for k, v in P.ADAPTATIONS['ceil3'].kws)),
    ACCOM: (('kc_accom_k', ACCOM_K), ('kc_accom_tau', ACCOM_TAU))}
BOUND_WORDS: Dict[str, str] = {
    CEILING: ("the firing ceiling (E175's ceil3): a 3 ms refractory period and an adaptation of 0.1114 of the threshold "
              "per spike, decaying over 3 s"),
    ACCOM: "threshold accommodation at E176's passing point a500t: k 5.42 over 500 ms"}
HALF_PULSE = 0.5
HALF_SUFFIX = 'p05'
PULSE_KEYS: Tuple[str, ...] = ('flies', 'half')
PANELS: Tuple[str, ...] = ('megamat', 'apl16', 'validation2', 'mixtures')
STEP1_PANELS: Tuple[str, ...] = ('megamat', 'apl16')
HELD_OUT_PANELS: Tuple[str, ...] = ('validation2', 'mixtures')
HALF_PANELS: Tuple[str, ...] = ('validation2', 'mixtures', 'apl16')


@dataclass(frozen=True)
class Spec:
    """One E181 arm: a base, a depletion and / or a bound, and a pulse.

    Attributes:
        name: '<base>[-<depletion>][-<bound>][-p05]' (no '_': tags are '<arm>_<panel>_<wiring>'); part I's arms are
            named as the reads they return (E177's fitted-dep0.01, E176's calyx1000-a500t, E175's calyx1000-ceil3,
            E178's BK-a3141-g1).
        base: FITTED, CELL_ARM or (part I only) CALYX.
        depletion: a key of DEPLETIONS, or ''.
        bound: a key of BOUNDS, or ''.
        pulse: None (each panel's flies' pulse, E175's PULSES) or HALF_PULSE.
    """
    name: str
    base: str
    depletion: str = ''
    bound: str = ''
    pulse: Optional[float] = None

    @property
    def pulse_key(self) -> str:
        return 'half' if self.pulse is not None else 'flies'

    @property
    def is_bound(self) -> bool:
        return bool(self.bound)

    @property
    def is_depletion(self) -> bool:
        return bool(self.depletion)

    def kwargs(self) -> Dict[str, float]:
        """The depletion's and the bound's kwargs, passed through E175's `simulate_read` ({} for a base alone)."""
        out: Dict[str, float] = {}
        if self.depletion:
            p, tau = DEPLETIONS[self.depletion]
            out.update(bouton_ves_p=float(p), bouton_tau_r=float(tau))
        if self.bound:
            out.update({k: float(v) for k, v in BOUNDS[self.bound]})
        return out

    def twin(self) -> Optional[str]:
        """The arm at the flies' pulses of a half-second arm (None for one at the flies' pulses)."""
        return None if self.pulse is None else make_spec(self.base, self.depletion, self.bound).name

    def half(self) -> 'Spec':
        """The same arm at the 0.5 s pulse."""
        return make_spec(self.base, self.depletion, self.bound, HALF_PULSE)

    def description(self) -> str:
        desc = (P.BASES[FITTED].description if self.base == FITTED else P.BASES[CALYX].description
                if self.base == CALYX else f"E174's {CELL}: the fitted model's two factors at the antennal lobe's "
                                           "additive term 3141 and the PN gain x1 (E178's arm)")
        if self.depletion:
            p, tau = DEPLETIONS[self.depletion]
            desc += f'; bouton depletion at release probability {p:g}, recovery over {tau:g} s'
        if self.bound:
            desc += f'; {BOUND_WORDS[self.bound]}'
        if self.pulse is not None:
            desc += f'; at the {self.pulse:g} s pulse'
        return desc

    def arm(self) -> 'P.Arm':
        """E175's Arm of this spec: its base on E175's runner (E175_BASE; the cell's coordinates are the lock's), the
        kwargs as sorted pairs, and an adaptation label '<depletion>[-<bound>]'."""
        label = '-'.join(x for x in (self.depletion, self.bound) if x)
        return P.Arm(self.name, E175_BASE[self.base], label, tuple(sorted(self.kwargs().items())), self.description())

    def record(self) -> dict:
        return dict(name=self.name, base=self.base, e175_base=E175_BASE[self.base], depletion=self.depletion,
                    bound=self.bound, pulse=self.pulse, pulse_key=self.pulse_key, kws=self.kwargs(),
                    reference=reference_of(self) if self.base in BASES and (self.depletion or self.bound) else None)


def make_spec(base: str, depletion: str = '', bound: str = '', pulse: Optional[float] = None) -> Spec:
    """A spec by its parts, named '<base>[-<depletion>][-<bound>][-p05]'."""
    if base not in BASES + IDENTITY_ONLY_BASES:
        raise ValueError(f'{base=}')
    if depletion and depletion not in DEPLETIONS:
        raise ValueError(f'{depletion=}')
    if bound and bound not in BOUNDS:
        raise ValueError(f'{bound=}')
    if pulse is not None and float(pulse) != HALF_PULSE:
        raise ValueError(f'{pulse=}')
    name = '-'.join([base] + [x for x in (depletion, bound) if x] + ([HALF_SUFFIX] if pulse is not None else []))
    if '_' in name:
        raise ValueError(name)
    return Spec(name, base, depletion, bound, None if pulse is None else float(pulse))


def _all_specs() -> Dict[str, Spec]:
    out = {}
    for b in BASES + IDENTITY_ONLY_BASES:
        for d in ('',) + tuple(DEPLETIONS):
            for bd in ('',) + tuple(BOUNDS):
                for p in (None, HALF_PULSE):
                    s = make_spec(b, d, bd, p)
                    out[s.name] = s
    return out


_SPECS = _all_specs()


def parse_spec(name: str) -> Spec:
    """`make_spec`'s inverse (ValueError for another name)."""
    if name not in _SPECS:
        raise ValueError(f'{name!r} is not an E181 arm')
    return _SPECS[name]


FITTED_ARMS: Tuple[Spec, ...] = (make_spec(FITTED, FAST_RECOVERY), make_spec(FITTED, 'dep0.02'),
                                 make_spec(FITTED, bound=CEILING), make_spec(FITTED, bound=ACCOM),
                                 make_spec(FITTED, 'dep0.01', CEILING), make_spec(FITTED, 'dep0.01', ACCOM))
CELL_ARMS: Tuple[Spec, ...] = (make_spec(CELL_ARM, 'dep0.01'), make_spec(CELL_ARM, 'dep0.03'),
                               make_spec(CELL_ARM, bound=CEILING), make_spec(CELL_ARM, bound=ACCOM))
ARMS: Tuple[Spec, ...] = FITTED_ARMS + CELL_ARMS
ARM_NAMES: Tuple[str, ...] = tuple(s.name for s in ARMS)


def reference_of(spec: Spec) -> str:
    """The arm's own base for "free", "bounds the late firing" and step 2's rule: E177's fitted model with depletion at
    0.01 (DEP_REF) for a bound with the depletion at 0.01 at the fitted model, else its base (OPEN_POINTS
    combined_reference)."""
    if spec.base == FITTED and spec.depletion == 'dep0.01' and spec.bound:
        return DEP_REF
    return spec.base


def half_kws(spec: Spec) -> dict:
    """E175's `simulate_read` kwargs for a spec's pulse (E177's `twin_kws`): none at the flies' pulses; at HALF_PULSE
    the onset window and no record, so that its stages are E134's reading of the whole 0.5 s."""
    if spec.pulse is None:
        return {}
    return dict(pulse=float(spec.pulse), windows={'onset': P.E173_WINDOWS['onset']}, record={})


# ---------------------------------------------------------------------------
# the reads

STEP2_MAX_ARMS = 5
COUNTS: Dict[str, int] = {'step1': 80, 'step2': 24, 'step3': 8, 'step3p': 24}
MAX_READS: Dict[str, int] = {'step1': 80, 'step2': 120, 'step3': 40, 'step3p': 120}
GATED_PARTS: Tuple[str, ...] = ('step2', 'step3', 'step3p')


def planned_reads(part: str, arms: Optional[Sequence[str]] = None) -> List[Tuple[Spec, ReadPt]]:
    """A part's reads in a forward lane's order: 'step1' the ten arms (the fitted model's first) on megamat at 3 s and
    the APL16 input at 2 s on T (80); 'step2' the arms the score names (`arms`, at most five, in its order): the S
    wirings of megamat and the APL16 input, and validation2 and the mixtures at 3 s on the eight wirings (24 an arm);
    'step3' megamat at 0.5 s on the eight wirings for each arm of step 2 (8 an arm); 'step3p' validation2, the mixtures
    and the APL16 input at 0.5 s on the eight wirings for each arm the score names (24 an arm). Each arm's reads
    together, per panel T before S."""
    from experiments import E136_stage_population_fit as F
    T, S = tuple(F.T_WIRINGS), tuple(F.S_WIRINGS)
    W8 = T + S
    pts: List[Tuple[Spec, ReadPt]] = []
    if part == 'step1':
        for s in ARMS:
            for p in STEP1_PANELS:
                pts += [(s, ReadPt(s.name, p, w)) for w in T]
        return pts
    if part not in GATED_PARTS:
        raise ValueError(f'{part=}')
    names = list(arms or [])
    if len(names) > STEP2_MAX_ARMS:
        raise ValueError(f'{part}: {len(names)} arms, above {STEP2_MAX_ARMS}')
    for a in names:
        s = parse_spec(a)
        if s.name not in ARM_NAMES:
            raise ValueError(f'{a} is not an arm of step 1')
        if part == 'step2':
            for p in STEP1_PANELS:
                pts += [(s, ReadPt(s.name, p, w)) for w in S]
            for p in HELD_OUT_PANELS:
                pts += [(s, ReadPt(s.name, p, w)) for w in W8]
        else:
            h = s.half()
            for p in (('megamat',) if part == 'step3' else HALF_PANELS):
                pts += [(h, ReadPt(h.name, p, w)) for w in W8]
    if len(pts) > MAX_READS[part]:
        raise RuntimeError(f'{part} names {len(pts)} reads, above {MAX_READS[part]}')
    return pts


# ---------------------------------------------------------------------------
# the classes, the gate and the outcomes (the entry's)

# the bar on megamat's stage error at each pulse: an arm improves where it lies under the reference by more than two
# standard errors (E136's `compare`) and the bar (OPEN_POINTS gate_bar)
BARS: Dict[str, float] = {'flies': 0.030, 'half': 0.020}
IMPROVE_SE = 2.0
# "adds to the fitted model": under its megamat stage error at the pulse by more than two standard errors and 0.030
# (E178's `adds_to_fitted`)
ADDS_BAR = 0.030
# step 2's rule and "takes back the somata's cost": megamat not above the base's (the cell's) by more than this
STEP2_BAR = 0.020
TAKES_BACK_BAR = 0.020
# E176's reading of "bounds the late firing" on T: the near-tie count of wirings
BOUND_MIN_WIRINGS_T = 3
# "the time course carries it" on the eight wirings (E177's `carries`)
CARRY_MIN_WIRINGS = 6
NOT_APPLICABLE = 'not read at this pulse'
WITHOUT_ODOR = 'aa'

# the outcomes, (a) to (h) in the entry's sentences and chances (notes/E181_rulings.md, edit 1; the draft's chances for
# (b), (c), (d), (e), (g) and (h) differed)
OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20). It stops.',
    'a': ("An arm at 3141 adds to the fitted model at the flies' pulse and holds (1 in 6). It goes to Tom and Yang beside "
          "the open decision, with its class at 0.5 s. It is read as a population of model flies and through the flies' "
          "sampling (E182). No base is named."),
    'b': "An arm takes back the somata's cost, and a view or a panel pays (1 in 4). The note names what pays.",
    'c': ("No arm at 3141 takes back the somata's cost (1 in 2). Under the weaker lateral term the somata's cost at the "
          "flies' pulse is not the late firing's, and a compression at the boutons does not remove it. What is left is "
          "the calyx, which megamat's flies do not order."),
    'd': ("A bound is free at the fitted model (accommodation 1 in 2, the ceiling 1 in 5). It goes to Tom and Yang with "
          "the two candidates on record. None is chosen."),
    'e': "A bound keeps the hold (1 in 5). The setting that holds at the flies' pulses would then carry a bound.",
    'f': ("The hold stands at the default recovery (1 in 2). Where the time course does not carry it either, the gain is "
          "the steady state's, and this arm is the static form."),
    'g': 'The hold stands at 0.02 (1 in 3).',
    'h': 'An arm of step 2 holds at the half-second pulse as well (1 in 8). It would hold under both readings.',
    'i': 'A hold fails. That arm has no class, and the letter does not wait on it.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
OUTCOMES_BESIDE: Tuple[str, ...] = ('d', 'e', 'f', 'g', 'h', 'i')
CLASS_TEXT: Dict[str, str] = {
    'e139': ("'improves', 'holds', 'megamat only', 'one stage at another's cost', 'strength at another view's cost': "
             "E139's (E136's classify on T against the held-out half, the guard on every view) against the unrefitted "
             "family at the same pulse, with the bar (0.030 at the flies' pulse, 0.020 at 0.5 s)"),
    'free': "E175's is_free against the arm's own base at the same pulse, on T (E176's reading)",
    'bounds_late': ("E175's bounds_late against the arm's own base (APL off at the 2 s pulse, the late share under half "
                    "its base's and the largest count under the level 79), on T (E176's reading)"),
    'adds': ("E178's adds_to_fitted: megamat's stage error under the fitted model's at the pulse (1.009 on T) by more "
             "than two standard errors and by more than 0.030"),
    'takes_back': ("the arms at 3141: the KC somata no longer worse than the family's beyond the spread, on strength "
                   "and on every view, and megamat not above the cell's by more than 0.020"),
    'hold_default_recovery': "the arm at release probability 0.05 over 0.2 s holds",
    'hold_002': 'the arm at release probability 0.02 holds',
    'carries': "E177's: the fast-recovery arm against its 1 s twin (E177's fitted-dep0.01) on eight wirings",
    'bound_keeps_hold': 'an arm of a bound with the depletion at 0.01 bounds the late firing and holds',
}
GATE_TEXT = ("Strength by odor alone, at each pulse apart: megamat's stage error on T against the held-out half. An arm "
             "improves where it lies under the reference by more than two standard errors and the bar (0.030 at the "
             "flies' pulse, 0.020 at 0.5 s), with no megamat stage and no held-out panel worse beyond its spread. "
             "Sharing, breadth and the matrix view go beside. Nothing is chosen by a correlation. No bound and no base "
             "is named.")
STEP2_TEXT = ("Step 2's rule: the hold is met on T; megamat is not above the base's by more than 0.020; no band is left; "
              "a bound arm also bounds the late firing; a depletion arm's megamat somata are not worse than the "
              "family's beyond their spread. At most five arms, those at 3141 first and the lowest megamat first.")
# the realism text, the entry's four groups (notes/E181_rulings.md, edit 1)
REALISM_TEXT = (
    "Reported, not optimized. The four bands for every APL16 read, with any flag posted as 'Realism flag:'. Named in "
    "advance as hard to defend. The bounds: accommodation's k 5.42, a threshold raised by more than five times the KC's "
    "low-passed depolarization; a response confined to the onset with APL off, which the flies' traces with APL output "
    "blocked (TNT) do not show (E84's ratio is reported for each arm); the ceiling's adaptation of 0.1114 of the "
    "threshold per spike, which lasts 3 s. The depletions: every release probability (0.01, 0.02, 0.03 and 0.05) and "
    "both recoveries (1 s and 0.2 s), with no measurement cited. The bases: next to no lateral inhibition in the "
    "antennal lobe at the additive term 3141, whose defence is Tom's and Yang's to weigh; the fitted model's KC-KC at "
    "x3.24 with no named carrier and APL->bouton at x0.155. Reported: the hold's factors against the base's, the "
    "largest spike counts and the late shares with APL on and off.")
# the descriptions beside (notes/E181_rulings.md, edit 5), named in the lock
DESCRIPTIONS_TEXT = (
    "Beside, in no class and no letter (notes/E181_rulings.md, edit 5; in a module of their own outside CODE_FILES, "
    "from saved runs and tables only): each arm against its own base on every held-out reading and on megamat at each "
    "pulse; the hold's two factors against its base's (score_holds.csv); E84's late-over-early ratio with APL off "
    "relative to APL on, per arm and base, against the flies' (score_tnt_ratio.csv); the price on the APL effect as "
    "E139 reads it; megamat's stages on each view (score_megamat_views.csv); the near-ties by code; the fall and its "
    "form by E179's reader of other experiments' arms.")

# the entry's table of record (rounded to 3 decimals; on T against the held-out half; 'half' the 0.5 s pulse, 'flies'
# the flies' pulse; 'max_count_off' the largest spike count with APL off on the APL16 input at 2 s over the eight
# wirings); the flies' row is E136's yardsticks (the fit half as the prediction of the held-out half)
QUOTED: Dict[str, Dict[str, float]] = {
    'flies': {'stage': 0.856, 'kc_soma': 0.970, 'pn_bouton': 0.817},
    'family': {'stage@half': 1.049, 'stage@flies': 1.193, 'kc_soma@half': 1.003, 'kc_soma@flies': 1.015,
               'pn_bouton@flies': 1.378, 'max_count_off': 237},
    'family-ceil3': {'stage@flies': 1.178, 'max_count_off': 15},
    'calyx1000': {'stage@half': 0.956, 'stage@flies': 1.022, 'kc_soma@half': 1.004, 'kc_soma@flies': 1.016,
                  'pn_bouton@flies': 1.166, 'max_count_off': 321},
    'calyx1000-ceil3': {'stage@flies': 1.038, 'kc_soma@flies': 1.098, 'max_count_off': 17},
    'calyx1000-a500t': {'stage@half': 0.947, 'stage@flies': 1.015, 'kc_soma@half': 0.973, 'kc_soma@flies': 0.971,
                        'pn_bouton@flies': 1.176, 'max_count_off': 72},
    'fitted': {'stage@half': 0.934, 'stage@flies': 1.009, 'kc_soma@half': 0.961, 'kc_soma@flies': 0.980,
               'pn_bouton@flies': 1.140, 'max_count_off': 334},
    'fitted-dep0.01': {'stage@half': 0.929, 'stage@flies': 1.000, 'kc_soma@half': 0.960, 'kc_soma@flies': 0.980,
                       'pn_bouton@flies': 1.107, 'max_count_off': 241},
    CELL_ARM: {'stage@half': 0.947, 'stage@flies': 0.975, 'kc_soma@half': 1.033, 'kc_soma@flies': 1.125,
               'pn_bouton@flies': 0.985},
}
QUOTED_TOL = 0.001
# the rows whose values gate the arms at 3141 (E178's score of record); the others gate every lane
CELL_ROWS: Tuple[str, ...] = (CELL_ARM,)

# the lock's open points (point / chosen / why): readings the entry leaves open, taken here at the reading nearest its
# words, for a planner's ruling before the score (none bears on step 1's reads, which the entry fixes)
OPEN_POINTS: Tuple[Dict[str, str], ...] = (
    dict(id='identity_gate',
         point="part I's '0 differing counts': what the stage matrices of the saved windows and the spike times are",
         chosen=("E178's ruled form (E178_rulings.json, identity_gate): the counts and the responses gate (a failure is "
                 "(z)); a stage matrix that both runs hold and that differs beyond E175's WINDOW_TOL stops the lanes as "
                 "an error of the path, posted, not (z); the spike times, the hold's parameters and the arm's kwargs "
                 "against the saved run's are compared beside and stop nothing"),
         why="the entry names only the counts; E178's planner ruled the windows this way for the same runner"),
    dict(id='e178_score_of_record',
         point=("'E178's score of record' and 'the arms at 3141 open when E178's reads are complete'; E178's score ran "
                "at 2026-12-13 13:15 from f697860 while this code was written"),
         chosen=("E178's results/E178_additive_term_pulses/classes.json made with every read of E178's reads tables "
                 "(its identity_of_reads n_reads equal to the reads on hand) and every read E178 plans on hand (part M's "
                 "48 and part P's for its part_p_cells, part P named); the cell's values from its score_megamat.csv "
                 "(name BK-a3141-g1, view record, half held, pulse flies) and its lock's half-second values, means over T, "
                 "within 0.001 of the entry's (0.975, 1.125, 0.985 at the flies' pulse; 0.947, 1.033 at 0.5 s), and "
                 "this script's score path returning them within 0.001; step 0 records it, and a step-1 lane reads its "
                 "record (step0.json 'cell_open')"),
         why="the entry's words; read from the files E178's score writes, so nothing waits on a person"),
    dict(id='step0_quoted',
         point=("which of the entry's quoted values gate, and the sources of two of them: the flies' row (0.856, "
                "0.970, 0.817) and the largest spike counts"),
         chosen=("every value of QUOTED, from the tables of record (E175's, E176's, E177's and E178's score_megamat.csv "
                 "and reads tables, means over T against the held-out half); the flies' row is E136's yardsticks on "
                 "the measure in force (the fit half's mean views scored against the held-out half; 'stage' the root "
                 "mean square of the four stages' half_to_half: 0.8564, 0.9696, 0.8169 when this code was written); "
                 "the largest count is the largest max_count_off over the eight wirings on the APL16 input at 2 s. A "
                 "value of the cell's row that does not return closes the arms at 3141; any other closes every lane "
                 "until a planner's word"),
         why="the entry: 'the quoted values must return within 0.001'; the flies' row computed reproduces the quoted"),
    dict(id='gate_bar',
         point="'under the reference by more than 2 SE and the bar' against E139's class, whose 'improves' is 2 SE alone",
         chosen=("both: E136's classify, then an arm whose megamat change from the family is not under minus the bar "
                 "(0.030 at the flies' pulse, 0.020 at 0.5 s) is 'does not improve' (`gated_class`); the class without "
                 "the bar is kept beside ('cls_without_bar')"),
         why="the entry's gate names both; E177 read the bar as the two standard errors' name"),
    dict(id='combined_reference',
         point=("'the arm's own base' for the two arms of a bound with the depletion at 0.01 at the fitted model "
                "(for 'free', 'bounds the late firing' and step 2's 'the base's')"),
         chosen=("E177's fitted model with depletion at 0.01 (its reads at the flies' pulses), as the entry's references "
                 "name it for 'the arms built on it'; the fitted model alone beside ('free_vs_fitted')"),
         why="the entry: 'the fitted model with depletion at 0.01, for the arms built on it'"),
    dict(id='combined_rule',
         point="step 2's rule for an arm that is both a bound and a depletion",
         chosen=("both conditions: it must bound the late firing (against E177's fitted-dep0.01) and its megamat somata "
                 "must not be worse than the family's beyond their spread"),
         why="the words name 'a bound arm' and 'a depletion arm', and such an arm is both"),
    dict(id='band_left',
         point="step 2's 'no band is left'",
         chosen=("E175's is_free's leaves_band on T: no wiring of T whose APL16 read leaves a band that the arm's own "
                 "base's read on that wiring keeps"),
         why="the reading 'free' gives a band left, on the wirings step 1 reads"),
    dict(id='classes_on_t',
         point="'free' and 'bounds the late firing' at the flies' pulses on T or on eight wirings",
         chosen=("on T (E176's reading: is_free with the bands on T, bounds_late on T with the near-tie at 3 of 4), the "
                 "class of record; for an arm of step 2 the same on the eight wirings beside ('free_8', "
                 "'bounds_late_8'), a class that differs being a near-tie"),
         why="step 1 reads T only, and every arm is classed on what step 1 reads"),
    dict(id='step2_named_when',
         point="when step 2's arms are named",
         chosen=("once every arm's step-2 rule is read: its eight step-1 reads on hand (an arm with a failed hold among "
                 "them counts as read and does not pass), with the references' reads on T; the naming is kept in "
                 "classes.json and not changed by a later score under the same lock and rulings"),
         why="the order 'those at 3141 first' needs every arm's rule"),
    dict(id='step2_order',
         point="'those at 3141 first and the lowest megamat first'",
         chosen=("the passing arms at 3141 first, then the fitted model's; within each, the lowest mean over T of "
                 "megamat's stage error at the flies' pulse against the held-out half first, ties in ARMS' order; the "
                 "first five"),
         why="the entry's two orders, the first one leading"),
    dict(id='step3p_rule',
         point="step 3's 'improves there with no megamat stage worse on any view'",
         chosen=("the 0.5 s class (`gated_class` against E136's family at 0.5 s, E139's spreads of record) 'improves' "
                 "(E136's classify's improves, which already needs no stage worse beyond its spread and no stage worse "
                 "on the guard's every view) with the bar 0.020; named per arm once its eight reads are on hand"),
         why="the words; classify's 'improves' carries the stage and view conditions"),
    dict(id='half_references',
         point="the references at 0.5 s",
         chosen=("E136's family and A1 (the fitted model; its S wirings its fit's best evaluation), E174's BK_a3141_g1 "
                 "(the cell; E178's half-second values) and E177's fitted-dep0.01-p05 (megamat only); spreads E139's "
                 "of record, the recomputed beside"),
         why="the runs every 0.5 s class of record reads"),
    dict(id='carries_reading',
         point="'the time course carries it: E177's, that arm against its 1 s twin on eight wirings'",
         chosen=("E177's `carries` with the fast-recovery arm (fitted-dep0.01-r0.2) in the place of the slowed arm and "
                 "E177's fitted-dep0.01 as its twin, at the flies' pulses on the eight wirings (the bar 0.030, the "
                 "APL16 somata's spread with APL on), read only where the arm is among step 2's; 'not read' otherwise"),
         why="E177's reading with the recovery faster, not slower"),
    dict(id='letter_gap',
         point=("an arm at 3141 that takes back the somata's cost and neither adds and holds nor is classed 'megamat "
                "only' or 'strength at another view's cost' (e.g. 'holds' without adding, or 'one stage at another's "
                "cost')"),
         chosen=("no letter: (a), (b) and (c) do not apply; the letter is left to a planner with the arm named "
                 "('gap'); an arm that takes back the cost and is not among step 2's makes the letter wait (its panels "
                 "are not read), named"),
         why="the entry's three letters do not cover it"),
    dict(id='b_pays',
         point="(b)'s 'a view or a panel pays'",
         chosen=("E139's class 'megamat only' (a panel pays) or 'strength at another view's cost' (a view pays), as E178 "
                 "reads them (B_READINGS); 'one stage at another's cost' (a stage pays) is not (b)"),
         why="the words name a view and a panel"),
    dict(id='rulings_before',
         point="what waits on these rulings",
         chosen=("the score and steps 2 and 3 (which read the score); step 0, part I and step 1 do not, since no open "
                 "point changes a read of step 1"),
         why="step 1's reads are fixed by the entry; a ruling can change only what the score makes of them"),
)

# ---------------------------------------------------------------------------
# folders

DIRS: Dict[str, Path] = {}       # 'results', 'local', 'archive' in tests


def out_dir() -> Path:
    """<shared>/results/E181_bound_and_depletion_terms/ (created)."""
    d = DIRS.get('results') or H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E181_bound_and_depletion_terms/."""
    return DIRS.get('archive') or H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E181_bound_and_depletion_terms/[<part>/] (created)."""
    base = DIRS.get('local') or H.outputs_dir(EXPERIMENT)
    d = base / part if part else base
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs(archive: bool = True) -> List[Path]:
    """Where the reads' runs are written and found: outputs/.../read/, then (with `archive`) the archive's read/."""
    return [local_dir('read')] + ([archive_dir() / 'read'] if archive else [])


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def _results(name: str) -> Path:
    return DIRS.get(f'results_{name}') or H.shared_dir() / 'results' / name


def reads_table(root: Optional[Path] = None) -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv in `root` (default out_dir()), the last row per tag."""
    return P.reads_table(out_dir() if root is None else root)


# ---------------------------------------------------------------------------
# the lock

E175_RESULTS = 'E175_flies_pulse_stages'
E176_RESULTS = 'E176_threshold_accommodation'
E177_RESULTS = 'E177_bouton_depletion_pulses'
E178_RESULTS = 'E178_additive_term_pulses'
STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')

# the code a read rests on: this script and E175's CODE_FILES (the read path's modules and locks); the arms' kwargs and
# the bases' coordinates are this script's and its lock's, checked against E175's, E176's, E177's and E178's at the
# lock; part I is made for each state of them with olfsysm's build
CODE_FILES: Tuple[str, ...] = (SCRIPT,) + tuple(P.CODE_FILES)


def kwargs_checks(lock175: Mapping, lock176: Mapping) -> Dict[str, dict]:
    """The arms' kwargs against the experiments they come from: each depletion at 1 s against E177's `make_spec`'s
    (dep0.01, dep0.02, dep0.03 at the fitted model), the fast recovery's steady state against dep0.01's (to 1e-12),
    the ceiling against E175's ADAPTATIONS['ceil3'] and its lock, accommodation against E176's lock's point a500t
    (its k and tau, and E176's `accom_kws`); 'same' per item."""
    from experiments import E176_threshold_accommodation as A
    from experiments import E177_bouton_depletion_pulses as D
    out = {}
    for d in ('dep0.01', 'dep0.02', 'dep0.03'):
        mine = make_spec(FITTED, d).kwargs()
        theirs = D.make_spec(FITTED, d).kwargs()
        out[d] = dict(mine=mine, e177=theirs, same=mine == theirs)
    p, tau = DEPLETIONS[FAST_RECOVERY]
    p1, tau1 = DEPLETIONS['dep0.01']
    out[FAST_RECOVERY] = dict(steady=p * tau, steady_dep0_01=p1 * tau1, default_tau_r=tau,
                              same=bool(abs(p * tau - p1 * tau1) <= 1e-12 and tau == 0.2))
    ceil = dict(BOUNDS[CEILING])
    out[CEILING] = dict(mine=ceil, e175=P.ADAPTATIONS['ceil3'].kwargs(),
                        e175_lock=(lock175.get('adaptations') or {}).get('ceil3'),
                        same=ceil == P.ADAPTATIONS['ceil3'].kwargs())
    pts = {x['name']: x for x in (lock176.get('points') or [])}
    a = pts.get(ACCOM) or {}
    mine = dict(BOUNDS[ACCOM])
    theirs = A.accom_kws(a['k'], a['tau']) if a else {}
    out[ACCOM] = dict(mine=mine, e176_point=a, e176=theirs, same=mine == theirs,
                      rounds_to_entry=bool(round(ACCOM_K, 2) == 5.42 and ACCOM_TAU == 0.5))
    return out


def base_coordinates(lock175: Mapping, lock178: Mapping) -> Dict[str, dict]:
    """The bases' coordinates in E136's A1: the fitted model and the calyx at 1000 from E175's lock, the cell from
    E178's lock (checked against E174's `Cell.z`; ValueError where they differ)."""
    from experiments import E174_pn_gain_ladder as L
    from experiments import E178_additive_term_pulses as M
    cz = M.arm_z(lock178, CELL_ARM)
    if cz != {k: float(v) for k, v in L.CELLS[CELL].z().items()}:
        raise ValueError(f"E178's lock's coordinates of {CELL} are not E174's Cell.z")
    out = {b: dict(z=P.lock_z(lock175, b), e175_base=b, source="E175's lock",
                   description=lock175['bases'][b]['description']) for b in (FITTED, CALYX)}
    out[CELL_ARM] = dict(z=cz, e175_base=FITTED, source=f"E178's lock (E174's {CELL}: Cell.z)",
                         description=lock178['cells'][CELL].get('description'),
                         pn_inhadd=lock178['cells'][CELL].get('pn_inhadd'),
                         pn_inhsc=lock178['cells'][CELL].get('pn_inhsc'))
    return out


IDENTITY_WIRING = 'P3'
# part I: (check, the spec through this path, the panel, the experiment whose read it returns), in the entry's order
IDENTITY: Tuple[Tuple[str, Spec, str, str], ...] = (
    ('e177', make_spec(FITTED, 'dep0.01'), 'megamat', E177_RESULTS),
    ('e176', make_spec(CALYX, bound=ACCOM), 'megamat', E176_RESULTS),
    ('e175', make_spec(CALYX, bound=CEILING), 'apl16', E175_RESULTS),
    ('e178', make_spec(CELL_ARM), 'megamat', E178_RESULTS))
IDENTITY_CHECKS: Tuple[str, ...] = tuple(f'{c}|{s.name}' for c, s, _, _ in IDENTITY)
# Part I's reading of the hold (notes/E181_rulings.md, point identity_gate, edit 2, as the ruling on E180's part I reads
# it, notes/E180_identity_ruling.md): each of the hold's absolute parameters and its two factors within this relative
# difference of the saved run file's is the same point of the hold's bisection. Its two bounds: one ulp in a factor
# moves a parameter by at most 4.4e-16 of its value, and two points of one bisection lie at least 5e-11 apart. Not
# E136's HOLD_TOL, which is on the response rates.
HOLD_PARAM_RTOL = 1e-12
HOLD_FACTORS: Tuple[str, ...] = ('thr_factor', 'apl_factor')
IDENTITY_GATE = ("(z): 0 differing spike counts and responses, APL on and off; the lanes stop, an error of the path and "
                 "not (z), for a stage matrix beyond E175's WINDOW_TOL, differing spike times, or a hold's parameter or "
                 "factor beyond a relative HOLD_PARAM_RTOL (1e-12) of the saved run file's; a value within it and not "
                 "equal is a last-bit row, named with both hosts, gating nothing (notes/E181_rulings.md, identity_gate)")


def reads_record() -> dict:
    return dict(parts={'step1': dict(arms=list(ARM_NAMES), panels=list(STEP1_PANELS), wirings='T',
                                     n_reads=len(planned_reads('step1'))),
                       'step2': dict(per_arm=COUNTS['step2'], max_arms=STEP2_MAX_ARMS, max_reads=MAX_READS['step2'],
                                     panels=dict(S=list(STEP1_PANELS), eight=list(HELD_OUT_PANELS))),
                       'step3': dict(per_arm=COUNTS['step3'], max_reads=MAX_READS['step3'], panels=['megamat'],
                                     pulse=HALF_PULSE),
                       'step3p': dict(per_arm=COUNTS['step3p'], max_reads=MAX_READS['step3p'],
                                      panels=list(HALF_PANELS), pulse=HALF_PULSE)},
                order="each arm's reads together (the fitted model's arms first in step 1), per panel T before S",
                tag='<arm>_<panel>_<wiring>', claims=f'results/{EXPERIMENT}/claims/<tag>/claim.json')


def lock_contents(log=print) -> dict:
    """The lock: the bases' coordinates, the bounds, the depletions, the ten arms with their kwargs checked against
    E175's, E176's and E177's (`kwargs_checks`; RuntimeError where one differs), the pulses, windows, hold and readings
    (E175's lock and rulings by sha256), the references, the classes with their numbers, the gate, the outcomes,
    realism, the reads, part I's checks, the entry's quoted values, OPEN_POINTS and the files it rests on; 'sha256' of
    its contents (E175's `_lock_sha`)."""
    from experiments import E136_stage_population_fit as F
    from experiments import E176_threshold_accommodation as A
    from experiments import E177_bouton_depletion_pulses as D
    from experiments import E178_additive_term_pulses as M
    lock175 = P.require_lock()
    rul175 = P.require_rulings(lock175)
    lock176 = json.loads(A.LOCK_COPY.read_text())
    lock177 = json.loads(D.LOCK_COPY.read_text())
    lock178 = M.require_lock()
    checks = kwargs_checks(lock175, lock176)
    bad = [k for k, v in checks.items() if not v['same']]
    if bad:
        raise RuntimeError(f"the arms' kwargs differ from their sources: {bad}")
    level = int(lock175['classes']['bounds_the_late_firing']['level'])
    rec = dict(
        experiment=EXPERIMENT, part='lock', script=SCRIPT, entry=ENTRY, plan_note=PLAN_NOTE, planner=PLANNER,
        canonical_name=CANONICAL_NAME, commits=P._commits(),
        bases=base_coordinates(lock175, lock178),
        depletions={k: dict(bouton_ves_p=p, bouton_tau_r=t, steady=p * t) for k, (p, t) in DEPLETIONS.items()},
        bounds={k: dict(kws=dict(v), description=BOUND_WORDS[k]) for k, v in BOUNDS.items()},
        arms=[s.record() for s in ARMS], arm_order=list(ARM_NAMES), kwargs_checks=checks,
        runner=dict(script=P.SCRIPT, lock_sha256=lock175['sha256'], rulings_sha256=rul175['sha256'],
                    pulses=dict(P.PULSES), tail=P.TAIL,
                    windows={p: dict(zip(('windows', 'record'), P.windows_for(p))) for p in P.PULSES},
                    half=dict(pulse=HALF_PULSE, windows={'onset': list(P.E173_WINDOWS['onset'])}, record={},
                              reading="E134's: the stages over the whole 0.5 s, the onset window beside"),
                    hold=lock175['hold']),
        references=dict(
            text=("the unrefitted family at the same pulse for E139's classes; the arm's own base for 'free', 'bounds "
                  "the late firing' and step 2's rule (E177's fitted model with depletion at 0.01 for the arms built on "
                  "it); the fitted model at the pulse for 'adds'"),
            flies={FAMILY: "E175's family", FITTED: "E175's fitted", DEP_REF: "E177's fitted-dep0.01",
                   CELL_ARM: "E178's BK-a3141-g1"},
            half={FAMILY: "E136's family", FITTED: "E136's A1", DEP_REF: "E177's fitted-dep0.01-p05 (megamat only)",
                  CELL_ARM: f"E174's {CELL}"}),
        spreads=dict(flies="the SD over E175's family's eight wirings at the flies' pulses (as E177 and E178 read it)",
                     half="E139's classes.json 'spreads' and 'beside' 'spreads_all_views', the recomputed beside"),
        classes=dict(text=CLASS_TEXT, bars=dict(BARS), improve_se=IMPROVE_SE, adds_bar=ADDS_BAR, step2_bar=STEP2_BAR,
                     takes_back_bar=TAKES_BACK_BAR, bound_level=level,
                     bound_level_source=f"E175's lock (sha256 {lock175['sha256']})",
                     late_share_factor=P.LATE_SHARE_FACTOR, free_bar=P.FREE_BAR,
                     bound_min_wirings_t=BOUND_MIN_WIRINGS_T, carry_min_wirings=CARRY_MIN_WIRINGS,
                     wirings=list(F.T_WIRINGS), half='held', measure="strength (E139's)"),
        gate=GATE_TEXT, step2_rule=STEP2_TEXT, outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER),
        outcomes_beside=list(OUTCOMES_BESIDE), realism=REALISM_TEXT, descriptions=DESCRIPTIONS_TEXT,
        score=("each pulse apart: megamat's stage error with every stage and view against the held-out half, and on the "
               "measure against all the flies (the shortcut reading, as E174's, E175's, E177's and E178's scores keep "
               "it, so that a later experiment can add E181's settings with an exact identity: E182's rulings, point "
               "later_arms, viki's planner 2026-12-13 14:06) and against the fit half, each with its 'common' row; the "
               "held-out panels, the bands, the late firing, the APL effect, the somata with and without aa's entry"),
        score_halves=['held', 'all', 'fit'],
        concentrations=dict(megamat='10^-3', apl16=H.APPROX_CONC_NOTE),
        reads=reads_record(), wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)),
        identity=dict(wiring=IDENTITY_WIRING, checks=[dict(check=c, arm=s.name, panel=p, source=e)
                                                      for c, s, p, e in IDENTITY],
                      gate="0 differing counts and responses each", window_tol=P.WINDOW_TOL),
        quoted=dict(values=QUOTED, tol=QUOTED_TOL, cell_rows=list(CELL_ROWS)),
        open_points=[dict(p) for p in OPEN_POINTS],
        rests_on=dict(e175_lock=P._file_entry(P.LOCK_COPY), e175_rulings=P._file_entry(P.RULINGS_COPY),
                      e176_lock=P._file_entry(A.LOCK_COPY), e177_lock=P._file_entry(D.LOCK_COPY),
                      e177_lock_sha256=lock177.get('sha256'), e178_lock=P._file_entry(M.LOCK_COPY),
                      e178_rulings=P._file_entry(M.RULINGS_COPY), e176_lock_sha256=lock176.get('sha256'),
                      code_files={f: P._file_entry(H.HERE / f) for f in CODE_FILES},
                      note=("the code files as they stood when the lock was made; every read records the digest of "
                            "the code it ran (`code_state`), and part I is made for each")),
        host=P._host(), time=P._now())
    rec = json.loads(json.dumps(P._jsonable(rec), default=str))
    rec['sha256'] = P._lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any step 0, identity, read or score of this experiment already in results/ (the lock comes before them)."""
    found = []
    for pat in ('step0*', 'identity*', 'reads_*', 'score*', 'classes.json'):
        found += [str(p) for p in out_dir().glob(pat)]
    return sorted(found)


DRAFT_NOTE = ("the lock's skeleton, committed with the script's interface: `--part lock` makes the lock record and "
              "replaces it before step 0, part I or any read; require_lock refuses a draft")


def make_lock(draft: bool = False, log=print) -> dict:
    """Writes the lock: with `draft`, experiments/E181_lock.json only, marked a draft (not over a lock that is not a
    draft); else experiments/E181_lock.json and results/.../lock.json, the same bytes, over a draft or nothing (a lock
    of the same contents is not rewritten; one that differs is refused, and so is any step 0, identity, read or score
    written before it). Then commit the copy."""
    rec = lock_contents(log=log)
    old = json.loads(LOCK_COPY.read_text()) if LOCK_COPY.exists() else None
    if draft:
        if old is not None and not old.get('draft'):
            raise RuntimeError(f'{LOCK_COPY} is a lock, not a draft: no draft is written over it')
        rec = dict(rec, draft=True, draft_note=DRAFT_NOTE)
        rec['sha256'] = P._lock_sha(rec)
        P._put(LOCK_COPY, lambda q: q.write_text(json.dumps(rec, indent=1) + '\n'))
        log(f'wrote the draft {LOCK_COPY} (sha256 {rec["sha256"]}); commit it')
        return rec
    if lock_path().exists() and not (old or {}).get('draft'):
        shared = json.loads(lock_path().read_text())
        if shared.get('sha256') == rec['sha256']:
            log(f'{lock_path()} exists with these contents: not rewritten')
            return shared
        raise RuntimeError(f'{lock_path()} exists and differs: the lock is not rewritten')
    if old is not None and not old.get('draft'):
        if old.get('sha256') == rec['sha256']:
            log(f'{LOCK_COPY} exists with these contents: not rewritten')
            return old
        raise RuntimeError(f'{LOCK_COPY} exists and differs: the lock is not rewritten')
    found = stats_written()
    if found:
        raise PermissionError(f'step 0, identities, reads or scores exist before the lock ({found[:3]}): the lock '
                              'comes first')
    txt = json.dumps(rec, indent=1) + '\n'
    P._put(LOCK_COPY, lambda q: q.write_text(txt))
    P._put(lock_path(), lambda q: q.write_text(txt))
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before step 0')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's arms, kwargs, read counts, classes' numbers, quoted values and open points are the lock's (ValueError
    otherwise)."""
    bad = []
    if list(lock.get('arm_order') or []) != list(ARM_NAMES) or \
            any(a.get('kws') != parse_spec(a['name']).kwargs() for a in lock.get('arms') or []):
        bad.append('the arms')
    if {k: (v.get('bouton_ves_p'), v.get('bouton_tau_r')) for k, v in (lock.get('depletions') or {}).items()} != \
            DEPLETIONS:
        bad.append('the depletions')
    if {k: v.get('kws') for k, v in (lock.get('bounds') or {}).items()} != {k: dict(v) for k, v in BOUNDS.items()}:
        bad.append('the bounds')
    if dict((lock.get('runner') or {}).get('pulses') or {}) != P.PULSES:
        bad.append('the pulses')
    c = lock.get('classes') or {}
    if dict(c.get('bars') or {}) != BARS or c.get('adds_bar') != ADDS_BAR or c.get('step2_bar') != STEP2_BAR \
            or c.get('takes_back_bar') != TAKES_BACK_BAR or c.get('improve_se') != IMPROVE_SE:
        bad.append('the classes')
    rd = (lock.get('reads') or {}).get('parts') or {}
    if (rd.get('step1') or {}).get('n_reads') != COUNTS['step1'] or \
            any((rd.get(p) or {}).get('max_reads') != MAX_READS[p] for p in GATED_PARTS):
        bad.append('the reads')
    if (lock.get('quoted') or {}).get('values') != QUOTED or (lock.get('quoted') or {}).get('tol') != QUOTED_TOL:
        bad.append('the quoted values')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if [x.get('arm') for x in (lock.get('identity') or {}).get('checks') or []] != [s.name for _, s, _, _ in IDENTITY]:
        bad.append('part I')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, not a draft, the same bytes as the shared
    copy, its sha256 its contents'; with `check` the code's constants the lock's. PermissionError before (or for a
    draft); ValueError for a changed constant or sha256."""
    from kcq import stage_readings as R
    copy = LOCK_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no lock yet (--part lock, then commit it)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    lock = json.loads(copy.read_text())
    if lock.get('draft'):
        raise PermissionError(f'{copy.name} is a draft: --part lock makes the lock record, then commit it')
    shared = lock_path() if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    if lock.get('sha256') != P._lock_sha(lock):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if check:
        check_lock_constants(lock)
    return lock


def lock_z(lock: Mapping, base: str) -> Dict[str, float]:
    """A base's coordinates as the lock records them."""
    return {k: float(v) for k, v in lock['bases'][base]['z'].items()}


# ---------------------------------------------------------------------------
# step 0 (no simulation): the tables of record, the score path on the bases, E178's score of record

def _t_mean(vals: Mapping[str, Mapping[str, float]], key: str, wirings: Sequence[str]) -> Optional[float]:
    if not vals or any(w not in vals or key not in vals[w] for w in wirings):
        return None
    return float(np.mean([float(vals[w][key]) for w in wirings]))


def _by_wiring(x: pd.DataFrame, wirings: Sequence[str]) -> Dict[str, Dict[str, float]]:
    """Rows of a score table as per-wiring values (the last row per wiring), over `wirings` where present."""
    x = x.assign(wiring=x.wiring.astype(str))
    x = x[x.wiring.isin(list(wirings))].drop_duplicates('wiring', keep='last').set_index('wiring')
    cols = [c for c in ('stage', 'downstream', *STAGES) if c in x.columns]
    return {w: {c: float(x.at[w, c]) for c in cols} for w in x.index}


def path_diffs(mine: Mapping, rec: Mapping, keys: Sequence[str], wirings: Sequence[str]) -> Dict[str, Optional[float]]:
    """Per key the absolute difference of the means over `wirings` (None where either is missing)."""
    out = {}
    for k in keys:
        a, b = _t_mean(mine, k, wirings), _t_mean(rec, k, wirings)
        out[k] = None if a is None or b is None else abs(a - b)
    return out


def record_values(tables: Mapping[str, pd.DataFrame], lock178: Optional[Mapping] = None,
                  wirings: Sequence[str] = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3'), half: str = 'held'
                  ) -> Dict[str, Dict[str, Dict[str, Dict[str, float]]]]:
    """The quoted rows' values in the tables of record (`tables`: E175's, E176's, E177's and E178's score_megamat.csv
    by experiment name), against the held-out half (or `half`: 'all' the shortcut reading, 'fit'; where a table keeps
    it): per row of QUOTED (but the flies'), 'flies' and 'half', per wiring
    the values. E175: window record, PN window lab, its twins '<base>@0.5s'; E176: its arm at pulse 'flies', its twin
    '-p05' at '0.5 s'; E177: 'E177:<arm>@record' on the measure, pulse 'flies' / 'half'; E178: the cell's name, view
    record, pulse flies, and its lock's half-second values (`lock178`, the held-out half only)."""
    out: Dict[str, Dict[str, Dict[str, Dict[str, float]]]] = {}
    t = tables.get(E175_RESULTS)
    if t is not None:
        t = t[t.half.astype(str) == half]
        for a in ('family', 'family-ceil3', 'calyx1000', 'calyx1000-ceil3', 'fitted'):
            fl = t[(t.arm.astype(str) == a) & (t.window.astype(str) == P.RECORD) & (t.pn_window.astype(str) == P.LAB)]
            hf = t[t.arm.astype(str) == f'{a}@0.5s']
            out[a] = dict(flies=_by_wiring(fl, wirings), half=_by_wiring(hf, wirings))
    t = tables.get(E176_RESULTS)
    if t is not None:
        t = t[t.half.astype(str) == half]
        a = 'calyx1000-a500t'
        out[a] = dict(flies=_by_wiring(t[(t.arm.astype(str) == a) & (t.pulse.astype(str) == 'flies')], wirings),
                      half=_by_wiring(t[(t.arm.astype(str) == f'{a}-p05')], wirings))
    t = tables.get(E177_RESULTS)
    if t is not None:
        t = t[(t.half.astype(str) == half) & (t.views.astype(str) == 'measure')]
        out[DEP_REF] = dict(
            flies=_by_wiring(t[(t.name.astype(str) == f'E177:{DEP_REF}@record') & (t.pulse.astype(str) == 'flies')],
                             wirings),
            half=_by_wiring(t[(t.name.astype(str) == f'E177:{DEP_REF}-p05@record') & (t.pulse.astype(str) == 'half')],
                            wirings))
    t = tables.get(E178_RESULTS)
    if t is not None:
        t = t[(t.half.astype(str) == half) & (t.name.astype(str) == CELL_ARM) & (t.view.astype(str) == P.RECORD)
              & (t.pulse.astype(str) == 'flies')]
        hs = {}
        if lock178 is not None and half == 'held':
            hs = {w: dict(v) for w, v in ((lock178.get('half_second') or {}).get('values') or {}).get(CELL, {}).items()}
        out[CELL_ARM] = dict(flies=_by_wiring(t, wirings), half=hs)
    return out


def largest_counts(reads: Mapping[str, pd.DataFrame]) -> Dict[str, Optional[float]]:
    """The quoted rows' largest spike count with APL off on the APL16 input at 2 s (the largest max_count_off over the
    eight wirings of the reads tables `reads`, by experiment name; None where a row has no such reads)."""
    out = {}
    src = {'family': E175_RESULTS, 'family-ceil3': E175_RESULTS, 'calyx1000': E175_RESULTS,
           'calyx1000-ceil3': E175_RESULTS, 'fitted': E175_RESULTS, 'calyx1000-a500t': E176_RESULTS,
           DEP_REF: E177_RESULTS, CELL_ARM: E178_RESULTS}
    for a, e in src.items():
        r = reads.get(e)
        if r is None or not len(r) or 'max_count_off' not in r:
            out[a] = None
            continue
        x = r[(r.arm.astype(str) == a) & (r.panel.astype(str) == 'apl16')
              & (pd.to_numeric(r.pulse, errors='coerce') == P.PULSES['apl16'])]
        out[a] = float(x.max_count_off.max()) if len(x) else None
    return out


def quoted_check(values: Mapping[str, Mapping], counts: Mapping[str, Optional[float]],
                 flies: Optional[Mapping[str, float]], wirings_t: Sequence[str],
                 quoted: Optional[Mapping[str, Mapping[str, float]]] = None, tol: float = QUOTED_TOL) -> dict:
    """QUOTED against the values of record (`values`: `record_values`; `counts`: `largest_counts`; `flies`: the flies'
    row, 'stage', 'kc_soma', 'pn_bouton'), the means over `wirings_t` (T): per row and item the quoted value, the
    computed one and whether within `tol`; 'rows_within' per row, 'all_within', 'cell_within' (CELL_ROWS) and
    'others_within' (the rest)."""
    quoted = QUOTED if quoted is None else quoted
    rows, per = [], {}
    for name, q in quoted.items():
        ok = True
        for item, qv in q.items():
            if name == 'flies':
                v = (flies or {}).get(item)
            elif item == 'max_count_off':
                v = counts.get(name)
            else:
                key, pk = item.split('@')
                v = _t_mean((values.get(name) or {}).get(pk) or {}, key, wirings_t)
            within = bool(v is not None and np.isfinite(v) and abs(float(v) - float(qv)) <= tol + 1e-12)
            ok = ok and within
            rows.append(dict(row=name, item=item, quoted=float(qv), computed=None if v is None else float(v),
                             within=within))
        per[name] = ok
    cell = all(per[r] for r in CELL_ROWS if r in per)
    others = all(v for r, v in per.items() if r not in CELL_ROWS)
    return dict(tol=float(tol), rows=rows, rows_within=per, cell_within=bool(cell), others_within=bool(others),
                all_within=bool(cell and others))


def e178_record_state(reads178: pd.DataFrame, classes178: Mapping) -> dict:
    """Whether E178's score is of record (OPEN_POINTS e178_score_of_record): part P named, every read E178 plans (part
    M's 48 and part P's of its part_p_cells) in its reads tables, and its classes.json made with every read on hand
    (its identity_of_reads n_reads equal to the reads tables' count)."""
    from experiments import E178_additive_term_pulses as M
    have = set(reads178.tag.astype(str)) if len(reads178) and 'tag' in reads178 else set()
    named = bool(classes178.get('part_p_named'))
    cells = list(classes178.get('part_p_cells') or [])
    planned = [P.read_tag(pt) for pt in M.planned_reads('M')] + \
        ([P.read_tag(pt) for pt in M.planned_reads('P', cells)] if cells else [])
    missing = [t for t in planned if t not in have]
    n_scored = (classes178.get('identity_of_reads') or {}).get('n_reads')
    of_record = bool(named and not missing and n_scored is not None and int(n_scored) == len(have))
    return dict(part_p_named=named, part_p_cells=cells, n_planned=len(planned), missing=missing[:10],
                n_missing=len(missing), n_reads=len(have), n_scored=n_scored, complete=bool(named and not missing),
                of_record=of_record, outcome=classes178.get('outcome'),
                cell_class=(((classes178.get('classes') or {}).get(CELL) or {}).get('e139') or {}).get('cls'),
                lock_sha256=classes178.get('lock_sha256'), rulings_sha256=classes178.get('rulings_sha256'))


def _class_fields(rec: Mapping) -> Dict[str, object]:
    """A record's classes in brief: each sub-record's 'cls', else its 'free' or 'bounds'."""
    out = {}
    for k, v in (rec or {}).items():
        if isinstance(v, Mapping):
            for f in ('cls', 'free', 'bounds', 'adds'):
                if f in v:
                    out[k] = v[f]
                    break
    return out


def classes_of_record() -> Dict[str, dict]:
    """The bases' classes of record at the flies' pulses (a description): E175's for the family with the ceiling, the
    calyx at 1000 (with the ceiling) and the fitted model, E176's step 2 for its passing point, E177's for its fitted
    model with depletion at 0.01, E178's for the cell."""
    out = {}
    c = P._read_json(_results(E175_RESULTS) / 'classes.json')
    for a in ('family-ceil3', 'calyx1000', 'calyx1000-ceil3', 'fitted'):
        out[a] = dict(source=E175_RESULTS, **_class_fields((c.get('classes') or {}).get(a) or {}))
    c = P._read_json(_results(E176_RESULTS) / 'classes.json')
    out['calyx1000-a500t'] = dict(source=E176_RESULTS, **_class_fields(
        ((c.get('step1') or {}).get('calyx1000-a500t') or {})), step2=_class_fields(
        ((c.get('step2') or {}).get('calyx1000-a500t') or {})))
    c = P._read_json(_results(E177_RESULTS) / 'classes.json')
    out[DEP_REF] = dict(source=E177_RESULTS, **_class_fields(((c.get('classes') or {}).get('flies') or {}).get(DEP_REF)
                                                              or {}))
    c = P._read_json(_results(E178_RESULTS) / 'classes.json')
    out[CELL_ARM] = dict(source=E178_RESULTS, **_class_fields((c.get('classes') or {}).get(CELL) or {}))
    return out


# the step-0 record's file
STEP0_NAME = 'step0.json'


def part_step0(log=print) -> dict:
    """Step 0 (no simulation) under the committed lock: QUOTED against the tables of record (`record_values`,
    `largest_counts`, the flies' row from E136's yardsticks; `quoted_check`); E178's score of record
    (`e178_record_state`); the bases' saved reads through this script's score path (`pulse_values` of the references
    at both pulses, their means over T against the tables of record within QUOTED_TOL, 'path_returns') and classed
    against the family by `gated_class` ('classes', a description, with the classes of record beside); beside, not a
    gate, the same against all the flies (the shortcut reading) where the tables keep it ('path_all'). 'quoted_ok':
    every row but the cell's within; 'cell_open': the cell's row within, its path returning and E178's score of record
    (OPEN_POINTS e178_score_of_record, step0_quoted). step0.json, step0_values.csv and provenance_step0.json."""
    from experiments import E178_additive_term_pulses as M
    t0 = time.time()
    lock = require_lock()
    tables, reads, files = {}, {}, {}
    for e in (E175_RESULTS, E176_RESULTS, E177_RESULTS, E178_RESULTS):
        p = _results(e) / 'score_megamat.csv'
        files[e] = P._file_entry(p)
        if p.exists():
            tables[e] = pd.read_csv(p)
        reads[e] = P.reads_table(_results(e))
    lock178 = M.require_lock()
    values = record_values(tables, lock178)
    values_all = record_values(tables, lock178, half='all')
    counts = largest_counts(reads)
    classes178 = P._read_json(_results(E178_RESULTS) / 'classes.json')
    e178 = e178_record_state(reads[E178_RESULTS], classes178)
    with P.e136() as F:
        F.require_gate()
        stages = stages_read(F)
        T = tuple(F.T_WIRINGS)
        y = F.yardsticks(F.LOSS_STAGES)
        hh = {s: float(y[s]['half_to_half']) for s in F.LOSS_STAGES}
        flies = dict(stage=float(np.sqrt(np.mean(np.square(list(hh.values()))))), **hh)
        register_references(F)
        S = {pk: pulse_values(F, pk, [], stages, log) for pk in PULSE_KEYS}
        path, path_all, classes = {}, {}, {}
        for pk in PULSE_KEYS:
            for ref, n in S[pk]['refs'].items():
                rec = values.get(ref, {}).get(pk) or {}
                mine = S[pk]['mega'].get(n) or {}
                diffs = path_diffs(mine, rec, ('stage', *stages), T)
                path[f'{ref}@{pk}'] = dict(name=n, diffs=diffs, returns=bool(diffs and all(
                    d is not None and d <= QUOTED_TOL for d in diffs.values())))
                rec_all = values_all.get(ref, {}).get(pk) or {}
                mine_all = ((S[pk]['halves'].get(n) or {}).get('all') or {}).get('values') or {}
                d_all = path_diffs(mine_all, rec_all, ('stage', *stages), T) if rec_all else {}
                path_all[f'{ref}@{pk}'] = dict(name=n, diffs=d_all, returns=(bool(all(
                    d is not None and d <= QUOTED_TOL for d in d_all.values())) if d_all else None))
                if ref != FAMILY:
                    c = gated_class(F, n, stages, S[pk], pk)
                    classes[f'{ref}@{pk}'] = {k: c.get(k) for k in ('status', 'cls', 'cls_without_bar', 'improves',
                                                                    'stage_worse', 'panel_worse', 'panel_missing')}
    chk = quoted_check(values, counts, flies, T)
    path_ok_fit = all(v['returns'] for k, v in path.items() if not k.startswith(CELL_ARM))
    path_ok_cell = all(v['returns'] for k, v in path.items() if k.startswith(CELL_ARM))
    quoted_ok = bool(chk['others_within'] and path_ok_fit)
    cell_open = bool(quoted_ok and chk['cell_within'] and path_ok_cell and e178['of_record'])
    why = [] if cell_open else ([] if quoted_ok else ['a quoted value or the path does not return (every lane)']) + \
        ([] if chk['cell_within'] else ["the cell's quoted values do not return"]) + \
        ([] if path_ok_cell else ["the score path does not return the cell's values"]) + \
        ([] if e178['of_record'] else ["E178's score is not of record (reads incomplete or not every read scored)"])
    vrows = [dict(row=r, pulse=pk, **{f'{k}_T': _t_mean(v, k, T) for k in ('stage', *STAGES)})
             for r, d in values.items() for pk, v in d.items()]
    out = out_dir()
    pd.DataFrame(vrows).to_csv(out / 'step0_values.csv', index=False)
    rec = dict(part='step0', lock_sha256=lock['sha256'], quoted=chk, flies=flies, counts=counts, path=path,
               path_all=path_all,
               classes=classes, classes_of_record=classes_of_record(), e178=e178, quoted_ok=quoted_ok,
               cell_open=cell_open, closed_because=why, stages=list(stages), tables=files,
               concentrations=H.APPROX_CONC_NOTE, seconds=round(time.time() - t0, 1), host=P._host(), time=P._now())
    P._write_json(out / STEP0_NAME, rec)
    P._write_json(out / 'provenance_step0.json', dict(part='step0', script=SCRIPT, lock_sha256=lock['sha256'],
                                                      tables=files, host=P._host(), time=P._now(), **P._commits()))
    log(f"{LABEL} step0: quoted {'return' if chk['all_within'] else 'do NOT all return'} "
        f"({sum(r['within'] for r in chk['rows'])} of {len(chk['rows'])}); the path returns the references "
        f"{path_ok_fit and path_ok_cell} (against all the flies, beside: "
        f"{ {k: v['returns'] for k, v in path_all.items()} }); E178 of record {e178['of_record']}; lanes open "
        f"{quoted_ok}, the arms at 3141 "
        f"open {cell_open}" + (f' ({why})' if why else '') + f' ({time.time() - t0:.0f} s)')
    return rec


def require_step0(lock: Mapping) -> dict:
    """Step 0's record under the lock with 'quoted_ok' (PermissionError otherwise: a quoted value that does not return
    waits for a planner's word)."""
    rec = P._read_json(out_dir() / STEP0_NAME)
    if not rec:
        raise PermissionError(f'{STEP0_NAME}: step 0 is not made (--part step0)')
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f'{STEP0_NAME} was made under another lock')
    if not rec.get('quoted_ok'):
        raise PermissionError(f"{STEP0_NAME}: a quoted value does not return (a planner's word first): "
                              f"{[r for r in (rec.get('quoted') or {}).get('rows') or [] if not r.get('within')][:5]}")
    return rec


def cell_open(step0: Mapping) -> Tuple[bool, str]:
    """Whether the arms at 3141 are open to the lanes (step 0's record), with the reason."""
    if step0.get('cell_open'):
        return True, 'open'
    return False, '; '.join(step0.get('closed_because') or ['step 0 does not open them'])


# ---------------------------------------------------------------------------
# part I: the identities

def code_state(files: Optional[Sequence[str]] = None, root: Optional[Path] = None,
               build_sha256: Optional[str] = None) -> dict:
    """E175's `code_state` over CODE_FILES (or `files`): each file's sha256, olfsysm's build and `digest`."""
    return P.code_state(CODE_FILES if files is None else files, root, build_sha256)


def identity_paths(digest: str) -> Tuple[Path, Path]:
    """Part I for the code state `digest`: (identity_<its first 12 characters>.csv, .json)."""
    stem = f'identity_{str(digest)[:12]}'
    return out_dir() / f'{stem}.csv', out_dir() / f'{stem}.json'


def source_dirs(experiment: str) -> List[Path]:
    """Where an experiment's reads are saved (its module's `read_dirs`)."""
    from experiments import E176_threshold_accommodation as A
    from experiments import E177_bouton_depletion_pulses as D
    from experiments import E178_additive_term_pulses as M
    return {E175_RESULTS: P.read_dirs, E176_RESULTS: A.read_dirs, E177_RESULTS: D.read_dirs,
            E178_RESULTS: M.read_dirs}[experiment]()


def saved_info(tag: str, dirs: Sequence[Path]) -> dict:
    """A saved read's run.json ({} if absent)."""
    d = P.run_dir(tag, dirs)
    return json.loads((d / f'{tag}_run.json').read_text()) if d is not None else {}


def definition_rows(spec: Spec, z: Mapping[str, float], info: Mapping, base: Mapping) -> List[dict]:
    """Part I's beside rows of the arm's definition against the saved read's run.json: its kwargs ('arm_kws') and its
    coordinates ('z'), the number of keys whose values differ (exact)."""
    rows = []
    for item, mine, saved in (('arm kwargs', spec.kwargs(), info.get('arm_kws')), ('coordinates', dict(z),
                                                                                  info.get('z'))):
        if saved is None:
            rows.append(dict(base, kind='beside', gate=False, item=item, differ=1, value='not in the saved run'))
            continue
        keys = set(mine) | set(saved)
        n = sum(1 for k in keys if k not in mine or k not in saved or float(mine[k]) != float(saved[k]))
        rows.append(dict(base, kind='beside', gate=False, item=item, differ=int(n),
                         value=json.dumps({k: float(v) for k, v in mine.items()})[:300]))
    return rows


def hold_rel_diff(a: float, b: float) -> float:
    """The relative difference of two of the hold's values: 0 where they are equal, else |a - b| / max(|a|, |b|); NaN
    where either is NaN (a value on one side only)."""
    a, b = float(a), float(b)
    if np.isnan(a) or np.isnan(b):
        return float('nan')
    if a == b:
        return 0.0
    return float(abs(a - b) / max(abs(a), abs(b)))


def _num_or_nan(x) -> float:
    return float('nan') if x is None else float(x)


def hold_rows(hold: Mapping, info: Mapping, base: Mapping, rtol: float = HOLD_PARAM_RTOL) -> List[dict]:
    """Part I's rows of the hold (notes/E181_rulings.md, edit 2): of kind 'hold' (gate False), one per parameter of
    'params' and 'params_off' that either side records (this path's `hold` against the saved run file `info`), and
    one per factor of HOLD_FACTORS where both sides record it (the run file's under 'hold'). Each holds both values at
    17 digits ('value', this path's / the saved run's), 'rel_diff' (`hold_rel_diff`), 'differ' 0 within `rtol` and 1
    otherwise (1 for a parameter on one side only or a NaN), and 'last_bits' 1 where the two are within `rtol` and not
    equal."""
    rows = []

    def one(item: str, a: float, b: float) -> dict:
        r = hold_rel_diff(a, b)
        same = bool(not np.isnan(r) and r <= rtol)
        return dict(base, kind='hold', gate=False, item=item, value=f'{a:.17g} / {b:.17g}', rel_diff=r,
                    differ=0 if same else 1, last_bits=int(same and a != b))

    for k in ('params', 'params_off'):
        mine, saved = dict(hold.get(k) or {}), dict(info.get(k) or {})
        for p in sorted(set(mine) | set(saved)):
            rows.append(one(f'hold {k} {p}', _num_or_nan(mine.get(p)), _num_or_nan(saved.get(p))))
    ref = info.get('hold') or {}
    for k in HOLD_FACTORS:
        if hold.get(k) is not None and ref.get(k) is not None:
            rows.append(one(f'hold {k}', float(hold[k]), float(ref[k])))
    return rows


def is_spike_times_row(item) -> bool:
    """A row of the spike times compared with the saved run's (E178's `compare_run`'s '<cond> spike times'), not the
    check that they add up to the counts."""
    return str(item).endswith(' spike times')


def identity_one(check: str, spec: Spec, panel: str, experiment: str, lock: Mapping, log=print) -> List[dict]:
    """One of part I's checks: the spec on `panel` on IDENTITY_WIRING through this path (E175's `simulate_read` of its
    arm at the lock's coordinates and the panel's flies' pulse) against the experiment's saved read of the same name,
    by E178's `compare_run` (the gate, the windows, the spike times and E178's exact rows of the hold, beside), with
    the hold's rows (`hold_rows`, to HOLD_PARAM_RTOL) and the arm's definition beside (`definition_rows`). Every row
    carries 'ref_host' and 'ref_time', the host and time of the saved read from its run file; saved spike times not
    found give each condition's spike-times row 1 differing (notes/E181_rulings.md, edit 2)."""
    from experiments import E177_bouton_depletion_pulses as D
    from experiments import E178_additive_term_pulses as M
    from kcq import stage_readings as R
    w = IDENTITY_WIRING
    pt = ReadPt(spec.name, panel, w)
    tag = P.read_tag(pt)
    dirs = source_dirs(experiment)
    z = lock_z(lock, spec.base)
    info = saved_info(tag, dirs)
    D.check_memory()
    rr = P.simulate_read(spec.arm(), panel, w, z, label=f'{LABEL} identity {tag}')
    base = dict(check=check, name=spec.name, wiring=w, against=f'{experiment}:{tag}', pulse=rr['pulse'],
                seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], ref_host=info.get('host'),
                ref_time=info.get('time'))
    spikes = P.load_spike_times(tag, dirs)
    rows = M.compare_run(rr, tag, dirs, base, spikes=spikes)
    if spikes is None and info:
        rows += [dict(base, kind='beside', gate=False, item=f'{c} spike times', differ=1,
                      value='the saved spike times not found') for c in R.CONDITIONS]
    if info:
        rows += hold_rows(rr['hold'], info, base)
    rows += definition_rows(spec, z, info, base)
    log(f"{LABEL} identity {tag} against {experiment} (saved on {info.get('host')}): "
        f"{sum(r['differ'] for r in rows if r['gate'])} differing in the gate, "
        f"{sum(r['differ'] for r in rows if r['kind'] == 'window')} in the windows, "
        f"{sum(r['differ'] for r in rows if is_spike_times_row(r['item']))} in the spike times, "
        f"{sum(r['differ'] for r in rows if r['kind'] == 'hold')} in the hold beyond {HOLD_PARAM_RTOL:g} "
        f"({sum(int(r.get('last_bits') or 0) for r in rows)} last-bit rows), {sum(r['differ'] for r in rows)} in all "
        f"({rr['seconds']:.0f} s, peak {rr['peak_rss_gb']} GB)")
    del rr
    gc.collect()
    return rows


def identity_summary(tab: pd.DataFrame, lock: Mapping) -> dict:
    """Part I's record of its rows (E178's form, with the gate of notes/E181_rulings.md, IDENTITY_GATE): 'complete'
    where every check of IDENTITY_CHECKS is read, 'exact' where every 'gate' row has 0 differing ((z) otherwise),
    'windows_equal' where every 'window' row has, 'hold_same_point' where every 'hold' row has (within HOLD_PARAM_RTOL)
    and 'spikes_equal' where every beside row of the spike times has (otherwise the lanes stop, an error of the path,
    not (z)); 'all_equal' where every row has, and 'bitwise' where it is so with no last-bit row; the failed gate rows,
    the differing window, hold, spike-times and beside rows ('windows_differ', 'hold_differ', 'spikes_differ',
    'beside_differ'), the last-bit rows with both hosts ('last_bits'), and each check's seconds and peak memory."""
    from experiments import E178_additive_term_pulses as M
    have = set(tab.check.astype(str) + '|' + tab.name.astype(str)) if len(tab) else set()
    complete = set(IDENTITY_CHECKS) <= have
    kind = M._kind(tab) if len(tab) else pd.Series([], dtype=object)
    cols = [c for c in ('check', 'name', 'item', 'value') if c in tab]

    def rows(kd: str) -> pd.DataFrame:
        return tab[(kind == kd).to_numpy()] if len(tab) else tab

    g, wn, bs, hd = rows('gate'), rows('window'), rows('beside'), rows('hold')
    sp = bs[bs.item.map(is_spike_times_row).to_numpy()] if len(bs) else bs
    if len(tab) and 'last_bits' in tab:
        lb = tab[(pd.to_numeric(tab['last_bits'], errors='coerce').fillna(0) != 0).to_numpy()]
        lcols = [c for c in ('check', 'name', 'item', 'value', 'rel_diff', 'ref_host', 'host') if c in tab]
        last = [dict(r, rel_diff=float(r['rel_diff'])) if 'rel_diff' in r else r for r in lb[lcols].to_dict('records')]
    else:
        last = []
    all_equal = bool(complete and (tab.differ == 0).all())
    return dict(lock_sha256=lock['sha256'], gate=IDENTITY_GATE, complete=complete,
                exact=bool(complete and (g.differ == 0).all()),
                windows_equal=bool(complete and (wn.differ == 0).all()),
                hold_rtol=HOLD_PARAM_RTOL,
                hold_same_point=bool(complete and (hd.differ == 0).all()),
                spikes_equal=bool(complete and (sp.differ == 0).all()),
                all_equal=all_equal, bitwise=bool(all_equal and not last),
                failed=g[g.differ != 0][['check', 'name', 'item']].to_dict('records') if len(g) else [],
                windows_differ=wn[wn.differ != 0][cols].to_dict('records') if len(wn) else [],
                hold_differ=hd[hd.differ != 0][cols].to_dict('records') if len(hd) else [],
                spikes_differ=sp[sp.differ != 0][cols].to_dict('records') if len(sp) else [],
                beside_differ=bs[bs.differ != 0][cols].to_dict('records') if len(bs) else [],
                last_bits=last,
                timing=(tab.groupby(['check', 'name'])[['seconds', 'peak_rss_gb']].max().reset_index()
                        .to_dict('records') if len(tab) and 'seconds' in tab else []))


def _log_last_bits(rec: Mapping, log=print) -> None:
    for r in rec.get('last_bits') or []:
        log(f"{LABEL} identity: a last-bit row (within {HOLD_PARAM_RTOL:g}, gating nothing; name it in the Status with "
            f"both hosts): {r.get('check')} {r.get('item')} {r.get('value')} (rel_diff {r.get('rel_diff'):.3g}; this "
            f"path on {r.get('host')}, the saved read on {r.get('ref_host')})")


def part_identity(log=print) -> dict:
    """Part I under the committed lock for the code as it stands (`code_state`, which must still be the code's at its
    end): `identity_one` of each of IDENTITY; identity_<digest[:12]>.csv (one row per item) and .json
    (`identity_summary`, the code state, the model's provenance; written last). A record of this state under the lock
    that is complete, exact, with its windows equal, its holds at the same point and its spike times equal is returned
    without simulating; one that is not is kept under a dated name and made again. A gate that fails is outcome (z);
    a stage matrix, a hold or spike times that differ stop the lanes, an error of the path (IDENTITY_GATE). Each
    last-bit row is logged with both hosts."""
    from experiments import E134_population_baseline as B
    lock = require_lock()
    t0 = time.time()
    state = code_state()
    cp, jp = identity_paths(state['digest'])
    old = P._read_json(jp)
    if (old.get('lock_sha256') == lock['sha256'] and (old.get('code_state') or {}).get('digest') == state['digest']
            and old.get('complete') and old.get('exact') and old.get('windows_equal')
            and old.get('hold_same_point') and old.get('spikes_equal')):
        log(f'{jp.name}: part I for this code state is complete, exact, its windows equal, its holds at the same point '
            'and its spike times equal; not made again')
        _log_last_bits(old, log)
        return old
    stamp = time.strftime('%Y%m%d-%H%M%S')
    for p in (cp, jp):
        if p.exists():
            os.replace(p, p.with_name(f'{p.stem}_before_{stamp}{p.suffix}'))
    log(f"{LABEL} identity: code state {state['digest'][:12]} (olfsysm build {state['olfsysm_source_sha256'][:12]}), "
        f'{P._now()}')
    rows: List[dict] = []
    extra = dict(lock_sha256=lock['sha256'], code_digest=state['digest'], host=P._host(),
                 **{k: v for k, v in P._commits().items() if k in ('queue_commit', 'pyolfsysm_commit')})
    for check, spec, panel, experiment in IDENTITY:
        rows += [dict(r, time=P._now(), **extra) for r in identity_one(check, spec, panel, experiment, lock, log)]
        P._put(cp, lambda q: pd.DataFrame(rows).to_csv(q, index=False))
    if code_state()['digest'] != state['digest']:
        raise RuntimeError('the code changed while part I ran: nothing written (make it again)')
    tab = pd.DataFrame(rows)
    rec = dict(part='identity', script=SCRIPT, **identity_summary(tab, lock), code_state=state, csv=cp.name,
               csv_sha256=P._sha256_file(cp), seconds=round(time.time() - t0, 1),
               model=H.model_provenance(orn_deltas=B.panel_input('megamat')), host=P._host(), time=P._now(),
               **P._commits())
    P._write_json(jp, rec)
    log(f"{LABEL} identity ({jp.name}): complete {rec['complete']}, exact {rec['exact']}, windows equal "
        f"{rec['windows_equal']}, holds at the same point {rec['hold_same_point']}, spike times equal "
        f"{rec['spikes_equal']}, all equal {rec['all_equal']}, bitwise {rec['bitwise']}"
        + (f"; failed {rec['failed']}" if rec['failed'] else '') + f' ({rec["seconds"]:.0f} s)')
    for r in rec['windows_differ']:
        log(f'{LABEL} identity: a stage matrix differs (the lanes stop; post it as an error of the path): {r}')
    for r in rec['hold_differ']:
        log(f'{LABEL} identity: a hold beyond {HOLD_PARAM_RTOL:g} (the lanes stop; post it as an error of the path): '
            f'{r}')
    for r in rec['spikes_differ']:
        log(f'{LABEL} identity: the spike times differ (the lanes stop; post it as an error of the path): {r}')
    _log_last_bits(rec, log)
    for r in rec['beside_differ']:
        log(f'{LABEL} identity: beside, differs (name it in the Status before step 1): {r}')
    return rec


def identity_record(lock: Mapping, digest: str) -> dict:
    """Part I for the code state `digest`: its record under the lock's sha256 and complete (PermissionError
    otherwise), exact (RuntimeError otherwise: outcome (z)), and with its stage matrices equal, its holds at the same
    point and its spike times equal (PermissionError otherwise, never (z): an error of the path, to be posted, the rows
    named; notes/E181_rulings.md, edit 2). A last-bit row gates nothing."""
    _, jp = identity_paths(digest)
    rec = P._read_json(jp)
    if not rec:
        raise PermissionError(f'part I is not made for the code state {str(digest)[:12]} ({jp.name} is missing): '
                              '--part identity')
    if (rec.get('code_state') or {}).get('digest') != digest:
        raise PermissionError(f'{jp.name} is the record of another code state')
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f'{jp.name} was made under another lock')
    if not rec.get('complete'):
        raise PermissionError(f'{jp.name}: part I is not complete')
    if not rec.get('exact'):
        raise RuntimeError(f"{jp.name}: an identity fails for the code state {str(digest)[:12]}: {rec.get('failed')}")
    if not rec.get('windows_equal'):
        raise PermissionError(f"{jp.name}: a stage matrix differs for the code state {str(digest)[:12]} (an error of "
                              f"the path, not (z); post it, and no lane starts): {rec.get('windows_differ')}")
    if not rec.get('hold_same_point') or not rec.get('spikes_equal'):
        raise PermissionError(f"{jp.name}: for the code state {str(digest)[:12]} a hold beyond {HOLD_PARAM_RTOL:g} or "
                              "spike times that differ (an error of the path, not (z); post it, and no lane starts): "
                              f"the hold {rec.get('hold_differ')}, the spike times {rec.get('spikes_differ')}")
    return rec


def require_identity(lock: Mapping, state: Optional[Mapping] = None) -> dict:
    """Part I for the code as it stands (`code_state`, or `state`). A lane refuses without it."""
    state = code_state() if state is None else state
    return identity_record(lock, str(state['digest']))


def require_identity_of_reads(lock: Mapping, reads: pd.DataFrame) -> dict:
    """The same for every code digest among the reads (PermissionError for a read without a digest or a digest without
    a complete record; one that is not exact gives exact False, outcome (z)). Returns dict(exact, n_reads, digests)."""
    if not len(reads):
        return dict(exact=True, n_reads=0, digests={})
    d = reads['code_digest'] if 'code_digest' in reads else pd.Series([None] * len(reads), index=reads.index)
    d = d.fillna('').astype(str)
    if (d == '').any():
        raise PermissionError(f"reads without a code digest: {reads.tag[d == ''].tolist()[:5]}")
    out = {}
    for g in sorted(set(d)):
        try:
            rec, ok = identity_record(lock, g), True
        except RuntimeError:
            rec, ok = P._read_json(identity_paths(g)[1]), False
        out[g] = dict(record=identity_paths(g)[1].name, host=rec.get('host'), time=rec.get('time'),
                      n_reads=int((d == g).sum()), exact=ok)
    return dict(exact=all(v['exact'] for v in out.values()), n_reads=int(len(reads)), digests=out)


# ---------------------------------------------------------------------------
# the rulings on OPEN_POINTS (a planner's, before the score)

RULINGS_COPY = H.HERE / 'experiments' / 'E181_rulings.json'
RULINGS_NAME = 'rulings.json'


def check_rulings(rec: Mapping, lock: Mapping, name: str = RULINGS_COPY.name) -> None:
    """A rulings record names the lock's sha256 ('lock_sha256') and its planner ('planner'), and rules on every one of
    OPEN_POINTS and on no other ('points': id -> the ruling); PermissionError otherwise."""
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f"{name} names another lock ({str(rec.get('lock_sha256'))[:12]})")
    got, want = set(rec.get('points') or {}), [p['id'] for p in OPEN_POINTS]
    missing, other = [k for k in want if k not in got], sorted(got - set(want))
    if missing or other or not rec.get('planner'):
        raise PermissionError(f'{name} does not rule on the open points: missing {missing}, others {other}, '
                              f"planner {rec.get('planner')!r}")


def make_rulings_record(source: Path, log=print) -> dict:
    """Writes the planner's rulings record from `source` (its JSON, `check_rulings` against the committed lock) to
    experiments/E181_rulings.json and results/.../rulings.json, the same bytes; one of other contents is not
    rewritten. Then commit the copy: the score opens with it."""
    lock = require_lock()
    rec = json.loads(Path(source).read_text())
    check_rulings(rec, lock, Path(source).name)
    txt = json.dumps(rec, indent=1) + '\n'
    shared = out_dir() / RULINGS_NAME
    for q in (RULINGS_COPY, shared):
        if q.exists() and q.read_text() != txt:
            raise RuntimeError(f'{q} exists and differs: the rulings record is not rewritten')
    for q in (RULINGS_COPY, shared):
        P._put(q, lambda f: f.write_text(txt))
    log(f'wrote {RULINGS_COPY} and {shared} (sha256 {P._sha256_file(RULINGS_COPY)}); commit {RULINGS_COPY.name}')
    return rec


def require_rulings(lock: Mapping, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The planner's rulings: experiments/E181_rulings.json committed with no change, the same bytes as
    results/.../rulings.json, `check_rulings`. PermissionError otherwise. The score and steps 2 and 3 call it."""
    from kcq import stage_readings as R
    copy = RULINGS_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f"{copy.name}: no rulings on the lock's open points yet (a planner rules before the "
                              'score)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / RULINGS_NAME if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    rec = json.loads(copy.read_text())
    check_rulings(rec, lock, copy.name)
    return dict(rec, sha256=P._sha256_file(copy))


# ---------------------------------------------------------------------------
# the reads and the lanes

def read(spec: Spec, pt: ReadPt, lane: str, ctx: 'P.Ctx', z: Mapping[str, float], reclaim: bool = False,
         done: Optional[set] = None, log=print) -> Optional[dict]:
    """One read, claimed by mkdir of <ctx.root>/claims/<tag>/ as E175's (None if done or claimed elsewhere; released
    on failure): E175's `simulate_read` of the spec's arm at its pulse (`half_kws`), then E175's `save_read`."""
    from experiments import E134_population_baseline as B
    from experiments import E177_bouton_depletion_pulses as D
    tag = P.read_tag(pt)
    if pt.arm != spec.name:
        raise ValueError(f'{pt} is not a read of {spec.name}')
    if done is not None and tag in done:
        return None
    if not B.claim(tag, lane, reclaim, root=ctx.root):
        log(f'{ctx.label} {tag}: claimed by another process, skipped')
        return None
    try:
        D.check_memory()
        arm = spec.arm()
        rr = P.simulate_read(arm, pt.panel, pt.wiring, z, label=f'{ctx.label} {tag}', **half_kws(spec))
        row = P.save_read(pt, arm, z, rr, lane, ctx)
        log(f"{ctx.label} read {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, hold "
            f"{row['hold_n_sims']} simulations, {P._now()}")
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=ctx.root)
        raise


def lane_code_state() -> dict:
    """The code state a lane runs: `code_state` read before and after the read path's modules are imported (E175's
    `_import_read_path`), which must agree (RuntimeError otherwise)."""
    before = code_state()
    P._import_read_path()
    state = code_state()
    if state['digest'] != before['digest']:
        raise RuntimeError('the code changed as the lane started: start it again')
    return state


def gate_of(part: str, lock: Mapping, rulings: Optional[Mapping] = None, classes: Optional[Mapping] = None
            ) -> List[str]:
    """A gated part's arms as the score names them (classes.json 'step2' / 'step3' / 'step3p' 'arms'), only from a
    score made under this lock and these rulings; [] before."""
    c = P._read_json(out_dir() / 'classes.json') if classes is None else classes
    if not c or c.get('lock_sha256') != lock['sha256']:
        return []
    if rulings is not None and c.get('rulings_sha256') != rulings.get('sha256'):
        return []
    return list((c.get(part) or {}).get('arms') or [])


def lane_points(part: str, pts: Sequence[Tuple[Spec, ReadPt]], is_open: bool, reverse: bool
                ) -> Tuple[List[Tuple[Spec, ReadPt]], Optional[str]]:
    """The reads a lane takes, in its order: with the arms at 3141 closed (not `is_open`), a forward lane stops at the
    first of them, a reverse lane skips them; returns (the reads, why it stops early or None)."""
    order = list(pts[::-1] if reverse else pts)
    if is_open:
        return order, None
    out = []
    for s, pt in order:
        if s.base == CELL_ARM:
            if reverse:
                continue
            return out, f'stops at {P.read_tag(pt)}: the arms at 3141 are closed'
        out.append((s, pt))
    return out, None


def part_lane(part: str, lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a part's reads (`planned_reads`; the gated parts' arms from the score, `gate_of`), the list reversed
    with `reverse`, skipping what is done or claimed elsewhere; under the committed lock, step 0's record
    (`require_step0`; the arms at 3141 only where it opens them, `lane_points`), part I for the code the lane runs
    (`require_identity` of `lane_code_state`) and, for the gated parts, the rulings. After a read, once the memory
    passes `max_rss_gb`, the process exits with EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    s0 = require_step0(lock)
    state = lane_code_state()
    require_identity(lock, state)
    if part == 'step1':
        pts = planned_reads('step1')
    elif part in GATED_PARTS:
        rul = require_rulings(lock)
        arms = gate_of(part, lock, rul)
        if not arms:
            log(f'{LABEL} {part}: the score names no arm (classes.json {part}); nothing to read')
            return 0
        pts = planned_reads(part, arms)
    else:
        raise ValueError(f'{part=}')
    is_open, why = cell_open(s0)
    pts, stop = lane_points(part, pts, is_open, reverse)
    if not is_open:
        log(f'{LABEL} lane {lane} {part}: the arms at 3141 are closed ({why})')
    ctx = P.Ctx(EXPERIMENT, SCRIPT, out_dir(), tuple(read_dirs()), str(lock['sha256']), label=LABEL,
                code_digest=state['digest'])
    n = 0
    for spec, pt in pts:
        row = read(spec, pt, lane, ctx, lock_z(lock, spec.base), reclaim=reclaim,
                   done=set(reads_table().tag.astype(str)), log=log)
        if row is None:
            continue
        n += 1
        if max_rss_gb and P.rss_gb() > float(max_rss_gb):
            log(f'{LABEL} lane {lane}: memory {P.rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'{LABEL} lane {lane} {part}: {n} reads made' + (f'; {stop}' if stop else '') + f', {P._now()}')
    return n


def part_list(log=print) -> None:
    """Prints every planned read (step 1, and the gated parts once the score names their arms) with its state."""
    done = set(reads_table().tag.astype(str))
    claims = {p.name for p in (out_dir() / 'claims').glob('*')} if (out_dir() / 'claims').exists() else set()
    c = P._read_json(out_dir() / 'classes.json')
    for part in ('step1',) + GATED_PARTS:
        arms = list((c.get(part) or {}).get('arms') or []) if part in GATED_PARTS else None
        if part in GATED_PARTS and not arms:
            log(f'{part}: no arm named yet')
            continue
        pts = planned_reads(part, arms)
        log(f'{part}: {len(pts)} reads')
        for _, pt in pts:
            t = P.read_tag(pt)
            log(f"  {t}  {'done' if t in done else 'claimed' if t in claims else '-'}")


# ---------------------------------------------------------------------------
# the score: names, loaders and values

VARIANT_PREFIX = 'E181:'


def variant_name(arm: str) -> str:
    """The name an arm's reads are registered under with E136's score functions: 'E181:<arm>@record' (as saved)."""
    return f'{VARIANT_PREFIX}{arm}@{P.RECORD}'


def parse_variant_name(name: str) -> str:
    s = str(name)
    if not s.startswith(VARIANT_PREFIX) or not s.endswith(f'@{P.RECORD}'):
        raise ValueError(f'{name!r} is not an E181 variant')
    return s[len(VARIANT_PREFIX):-len(f'@{P.RECORD}')]


def load_variant_run(pt, claw_after: bool = False):
    """The run of a registered E181 name's point for E136's score functions: the read as saved (E175's
    `load_read_run` without the other windows, from this experiment's folders); None if absent."""
    arm = parse_variant_name(pt.arm)
    return P.load_read_run(P.read_tag(ReadPt(arm, pt.panel, pt.wiring)), dirs=read_dirs(), windows=False)


def ref_names(pk: str) -> Dict[str, str]:
    """Per reference (the family, the fitted model, E177's fitted model with depletion at 0.01, the cell) its
    registered name at a pulse (OPEN_POINTS half_references)."""
    from experiments import E177_bouton_depletion_pulses as D
    from experiments import E178_additive_term_pulses as M
    if pk == 'flies':
        return {FAMILY: P.variant_name(FAMILY), FITTED: P.variant_name(FITTED), DEP_REF: D.variant_name(DEP_REF),
                CELL_ARM: M.variant_name(CELL_ARM)}
    return {FAMILY: 'family', FITTED: 'A1', DEP_REF: D.variant_name(f'{DEP_REF}-{HALF_SUFFIX}'), CELL_ARM: CELL}


def register_references(F) -> None:
    """Registers the references with E136's score functions (E136's family and A1 are its own)."""
    from experiments import E174_pn_gain_ladder as L
    from experiments import E177_bouton_depletion_pulses as D
    from experiments import E178_additive_term_pulses as M
    P.register(F, [P.variant_name(FAMILY), P.variant_name(FITTED)])
    D.register(F, [DEP_REF, f'{DEP_REF}-{HALF_SUFFIX}'])
    F.register_variant(M.variant_name(CELL_ARM), M.load_variant_run)
    L.register_variants(F, [CELL])


def register(F, arms: Sequence[str]) -> None:
    """Registers E181's arms (by name) with E136's score functions."""
    for a in arms:
        parse_spec(a)
        F.register_variant(variant_name(a), load_variant_run)


def stages_read(F) -> Tuple[str, ...]:
    """The stages the score reads (E136's stage classes on the measure in force), recorded in this experiment's
    stage_classes.json; RuntimeError if a stage is not readable."""
    cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
    P._write_json(out_dir() / 'stage_classes.json', dict(measure=F.MEASURE, classes=cl, time=P._now(), host=P._host(),
                                                          **P._commits()))
    bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
    if bad:
        raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
    return tuple(F.LOSS_STAGES)


# the halves of the flies the score keeps megamat against: the held-out half (the classes'), all the flies (the shortcut
# reading, as E174's, E175's, E177's and E178's scores keep it, so that a later experiment can return E181's settings
# exactly: E182's rulings, point later_arms, viki's planner 2026-12-13 14:06) and the fit half; None is all the flies
HALVES: Tuple[Optional[str], ...] = ('held', None, 'fit')


def score_on(F, name: str, stages: Sequence[str], half: Optional[str] = 'held', views='measure'):
    """E136's `score_megamat` of a registered name on the eight wirings where all are read, else on T (step 1 reads T
    only; a wiring's values do not depend on the others scored beside it): (StageLoss's dict, the wirings), or (None,
    ()) while a run on T is missing."""
    for ws in (tuple(F.WIRINGS), tuple(F.T_WIRINGS)):
        sc = F.score_megamat(name, stages, half, ws, views=views)
        if sc is not None:
            return sc, ws
    return None, ()


def common_of(sc: Mapping[str, float], stages: Sequence[str]) -> Dict[str, float]:
    """StageLoss's errors over the wirings scored together (the wirings' mean views; E178's 'common' row)."""
    return dict(stage=float(sc['stage_error']), downstream=float(sc.get('stage_error_downstream', np.nan)),
                **{s: float(sc[f'{s}_error']) for s in stages})


def pulse_values(F, pk: str, arms: Sequence[str], stages: Sequence[str], log=print) -> dict:
    """The score's values at a pulse for the arms (E181 names) and the references (`ref_names`): per registered name
    its megamat values (`score_on`: on the eight wirings where all are read, else on T) against each of HALVES on the
    measure ('halves': per half 'held', 'all' or 'fit' its per-wiring values, the wirings and the 'common' row of
    StageLoss's errors over them), against the held-out half on the measure ('mega') and on every view ('guard'), its
    held-out panels ('pv', and on every view 'g_pv'), its APL16 rows ('apl_rows', with the realism flags 'flags'), the
    score_panels rows ('panel_rows'); the spreads (the flies' pulses: over E175's family's eight wirings; 0.5 s:
    E139's of record, the recomputed beside) and the guard's spreads (the same on every view)."""
    from experiments import E177_bouton_depletion_pulses as D
    W = tuple(F.WIRINGS)
    refs = ref_names(pk)
    arm_names = {a: variant_name(a) for a in arms}
    names = list(dict.fromkeys(list(refs.values()) + list(arm_names.values())))
    mega, guard, halves, pv, g_pv, flags, prow, arows = {}, {}, {}, {}, {}, {}, [], []
    for n in names:
        halves[n] = {}
        for half in HALVES:
            sc, ws = score_on(F, n, stages, half)
            if sc is not None:
                halves[n][half or 'all'] = dict(values=F.megamat_values(sc, stages, ws), wirings=list(ws),
                                                common=common_of(sc, stages))
        mega[n] = (halves[n].get('held') or {}).get('values')
        sc, ws = score_on(F, n, stages, 'held', views=None)
        guard[n] = F.megamat_values(sc, stages, ws) if sc is not None else None
        p = F.score_panels(n)
        pv[n] = F.panel_values(p, n) if len(p) else {k: {} for k in F.SCORED_PANELS}
        if len(p):
            prow.append(p.assign(pulse=pk, views_kind='measure'))
        gp = F.score_panels(n, views=None)
        g_pv[n] = F.panel_values(gp, n) if len(gp) else {k: {} for k in F.SCORED_PANELS}
        if len(gp):
            prow.append(gp.assign(pulse=pk, views_kind='all'))
        r = F.apl16_rows(n)
        flags[n] = F.realism_of(r)
        if len(r):
            arows.append(r.assign(pulse=pk))
        log(f'{LABEL} score {pk}: {n} read')
    fam = refs[FAMILY]
    computed = D.spreads_of(F, mega.get(fam), ['stage', 'downstream', *stages])
    g_computed = D.spreads_of(F, guard.get(fam), ['stage', *stages])
    for key in F.SCORED_PANELS:
        k = '/'.join(key)
        v, gv = pv.get(fam, {}).get(key, {}), g_pv.get(fam, {}).get(key, {})
        computed[k] = F._sd(v.values()) if len(v) == len(W) else np.nan
        g_computed[k] = F._sd(gv.values()) if len(gv) == len(W) else np.nan
    if pk == 'flies':
        spreads, g_spreads, diff, g_diff = dict(computed), dict(g_computed), None, None
        source = "E175's family's eight wirings at the flies' pulses"
    else:
        spreads, diff = D.spreads_against(D.e139_spreads(), computed)
        g_spreads, g_diff = D.spreads_against(D.e139_guard_spreads(), g_computed)
        source = "E139's classes.json (0.5 s), the recomputed beside"
    return dict(refs=refs, arm_names=arm_names, mega=mega, guard=guard, halves=halves, pv=pv, g_pv=g_pv, flags=flags,
                spreads=spreads, spreads_source=source, spreads_computed=computed, spreads_max_abs_diff=diff,
                g_spreads=g_spreads, g_spreads_computed=g_computed, g_spreads_max_abs_diff=g_diff,
                panel_rows=pd.concat(prow, ignore_index=True, sort=False) if prow else pd.DataFrame(),
                apl_rows=pd.concat(arows, ignore_index=True, sort=False) if arows else pd.DataFrame())


# ---------------------------------------------------------------------------
# the score: the classes (pure functions of planted or scored values)

def apply_bar(c: Mapping, bar: float) -> dict:
    """E139's class with the gate's bar (OPEN_POINTS gate_bar): where E136's classify gives a class that needs
    'improves' on megamat ('holds', 'megamat only', 'improves (held-out panels not all read)', "one stage at another's
    cost", "strength at another view's cost") and megamat's change from the family is not under -`bar`, the class is
    'does not improve' and 'improves' false; 'cls_without_bar' keeps classify's."""
    out = dict(c)
    out['cls_without_bar'] = c.get('cls')
    change = (c.get('megamat') or {}).get('change')
    out['under_bar'] = bool(change is not None and change < -float(bar))
    out['bar'] = float(bar)
    needs = ('holds', 'megamat only', 'improves (held-out panels not all read)', "one stage at another's cost",
             "strength at another view's cost")
    if c.get('cls') in needs and not out['under_bar']:
        out.update(cls='does not improve', improves=False,
                   reasons=list(c.get('reasons') or []) + [f'under the family by less than the bar {bar:g}'])
    return out


def gated_class(F, name: str, stages: Sequence[str], S: Mapping, pk: str) -> dict:
    """E139's class of a registered name against the family at the same pulse with the bar (`apply_bar` of E177's
    `e139_class`, the guard on every view where both have it); 'not read' without the megamat values."""
    from experiments import E177_bouton_depletion_pulses as D
    fam = S['refs'][FAMILY]
    guard = dict(arm=S['guard'].get(name), family=S['guard'].get(fam), arm_panels=S['g_pv'].get(name),
                 family_panels=S['g_pv'].get(fam), spreads=S['g_spreads'])
    c = D.e139_class(F, name, stages, S['mega'].get(name), S['mega'].get(fam), S['pv'].get(name), S['pv'].get(fam),
                     S['spreads'], S['flags'].get(name, {}), S['flags'].get(fam, {}), guard)
    if c.get('status') != 'read':
        return c
    return apply_bar(c, BARS[pk])


def takes_back(F, arm_v, fam_v, cell_v, g_arm, g_fam, spreads: Mapping[str, float], g_spreads: Mapping[str, float],
               wirings: Sequence[str]) -> dict:
    """"Takes back the somata's cost" (the arms at 3141): the KC somata not worse than the family's beyond the spread
    (E136's `compare` on `wirings`, T) on strength (`arm_v`, `fam_v`) and on every view (`g_arm`, `g_fam`, the guard's
    values and spreads), and megamat's stage error not above the cell's (`cell_v`) by more than TAKES_BACK_BAR on T's
    mean; 'not read' while a value is missing."""
    ws = tuple(wirings)
    for v in (arm_v, fam_v, cell_v, g_arm, g_fam):
        if not v or any(w not in v for w in ws):
            return dict(status=P.NOT_READ, takes_back=None)
    s = F.compare({w: arm_v[w]['kc_soma'] for w in ws}, {w: fam_v[w]['kc_soma'] for w in ws},
                  float(spreads.get('kc_soma', np.nan)), ws)
    g = F.compare({w: g_arm[w]['kc_soma'] for w in ws}, {w: g_fam[w]['kc_soma'] for w in ws},
                  float(g_spreads.get('kc_soma', np.nan)), ws)
    m = float(np.mean([arm_v[w]['stage'] - cell_v[w]['stage'] for w in ws]))
    tb = bool(not s['worse_than_spread'] and not g['worse_than_spread'] and m <= TAKES_BACK_BAR)
    return dict(status='read', takes_back=tb, somata_strength=s, somata_every_view=g, megamat_above_cell=m,
                bar=TAKES_BACK_BAR)


def rows_of(reads: pd.DataFrame, arm: str, panel: str) -> pd.DataFrame:
    if not len(reads) or 'arm' not in reads:
        return pd.DataFrame()
    return reads[(reads.arm.astype(str) == arm) & (reads.panel.astype(str) == panel)]


def tags_of(*groups) -> List[str]:
    return [P.read_tag(ReadPt(a, p, w)) for a, p, ws in groups for w in ws]


def step2_record(F, spec: Spec, S: Mapping, have: set, failed: set, level: float, reads: pd.DataFrame,
                 stages: Sequence[str]) -> dict:
    """An arm's step-2 rule (OPEN_POINTS combined_rule, band_left, step2_named_when) on T at the flies' pulses: 'not
    read' until its eight step-1 reads and its base's and the family's on T are on hand; 'passes' false where a hold
    fails among its step-1 reads, megamat is above its base's by more than STEP2_BAR (T's mean against the held-out
    half), a band is left (is_free's leaves_band on T), a bound arm does not bound the late firing (on T) or a depletion
    arm's KC somata are worse than the family's beyond their spread; the reasons named. Beside, for the order
    (notes/E181_rulings.md, point step2_order, edit 4): 'megamat_T_fit' and 'megamat_T_all', the arm's mean over T
    against the fit half and against all the flies (the score's 'halves'; None where not kept)."""
    T = tuple(F.T_WIRINGS)
    ref = reference_of(spec)
    rn, fam, name = S['refs'][ref], S['refs'][FAMILY], S['arm_names'][spec.name]
    need = tags_of(*[(spec.name, p, T) for p in STEP1_PANELS])
    ref_need = tags_of(*[(ref, p, T) for p in STEP1_PANELS], (FAMILY, 'megamat', T))
    st = P.class_status(need + ref_need, have, set())
    if st[0] != 'read':
        return dict(status=P.NOT_READ, reads=st[1], passes=None)
    reasons = []
    bad = [t for t in need if t in failed]
    if bad:
        return dict(status=P.HOLD_FAILS, reads=bad, passes=False, reasons=['a hold fails on T'])
    mega = S['mega']
    if not mega.get(name) or not mega.get(rn) or not mega.get(fam):
        return dict(status=P.NOT_READ, reads=['the megamat values'], passes=None)
    above = _t_mean(mega[name], 'stage', T) - _t_mean(mega[rn], 'stage', T)
    if above > STEP2_BAR:
        reasons.append(f"megamat above its base's by {above:.4f}, more than {STEP2_BAR}")
    left = [w for w in T if S['flags'].get(name, {}).get(w) and not S['flags'].get(rn, {}).get(w)]
    if left:
        reasons.append('leaves a band on ' + ', '.join(left))
    hv = (S.get('halves') or {}).get(name) or {}
    rec = dict(status='read', reference=ref, megamat_above_base=float(above), leaves_band=left,
               megamat_T=_t_mean(mega[name], 'stage', T),
               megamat_T_fit=_t_mean((hv.get('fit') or {}).get('values') or {}, 'stage', T),
               megamat_T_all=_t_mean((hv.get('all') or {}).get('values') or {}, 'stage', T))
    if spec.is_bound:
        bl = P.bounds_late(rows_of(reads, spec.name, 'apl16'), rows_of(reads, ref, 'apl16'), level, T,
                           BOUND_MIN_WIRINGS_T)
        rec['bounds_late'] = bl
        if not bl.get('bounds'):
            reasons.append('does not bound the late firing on T')
    if spec.is_depletion:
        c = F.compare({w: mega[name][w]['kc_soma'] for w in T}, {w: mega[fam][w]['kc_soma'] for w in T},
                      float(S['spreads'].get('kc_soma', np.nan)), T)
        rec['somata_vs_family'] = c
        if c.get('worse_than_spread'):
            reasons.append("its megamat somata are worse than the family's beyond their spread")
    return dict(rec, passes=not reasons, reasons=reasons)


def step2_rule(recs: Mapping[str, Mapping]) -> dict:
    """Step 2's arms (OPEN_POINTS step2_named_when, step2_order): None ('named' false) until every arm's rule is read
    (or fails for a hold); then the passing arms at 3141 first, then the fitted model's, each the lowest megamat over T
    first (ties in ARMS' order), at most STEP2_MAX_ARMS. Beside (notes/E181_rulings.md, point step2_order, edit 4):
    'order_beside', per passing arm its three means over T (against the held-out half, the fit half and all the
    flies); 'named_by_fit' and 'named_by_all', the arms the same order would name by each (None where a mean is
    missing); 'order_near_tie' where either differs as a set from 'arms', which step 2 reads all the same."""
    st = {a: (recs.get(a) or {}).get('status') for a in ARM_NAMES}
    if any(s not in ('read', P.HOLD_FAILS) for s in st.values()):
        return dict(named=False, arms=[], waits=[a for a, s in st.items() if s not in ('read', P.HOLD_FAILS)])
    passing = [a for a in ARM_NAMES if recs[a].get('passes')]

    def order(key: str) -> Optional[List[str]]:
        if any(recs[a].get(key) is None for a in passing):
            return None
        return sorted(passing, key=lambda a: (0 if parse_spec(a).base == CELL_ARM else 1, recs[a][key],
                                              ARM_NAMES.index(a)))

    ordered = order('megamat_T')
    arms = ordered[:STEP2_MAX_ARMS]
    by_fit, by_all = order('megamat_T_fit'), order('megamat_T_all')
    by_fit, by_all = (None if x is None else x[:STEP2_MAX_ARMS] for x in (by_fit, by_all))
    return dict(named=True, arms=arms, passing=ordered, not_named=ordered[STEP2_MAX_ARMS:],
                n_reads=COUNTS['step2'] * len(arms), failing={a: recs[a].get('reasons') for a in ARM_NAMES
                                                             if not recs[a].get('passes')},
                order_beside={a: dict(held=recs[a].get('megamat_T'), fit=recs[a].get('megamat_T_fit'),
                                      all=recs[a].get('megamat_T_all')) for a in ordered},
                named_by_fit=by_fit, named_by_all=by_all,
                order_near_tie=bool(any(x is not None and set(x) != set(arms) for x in (by_fit, by_all))))


def step3p_rule(step3: Sequence[str], half: Mapping[str, Mapping]) -> dict:
    """Step 3's panels (OPEN_POINTS step3p_rule): per arm of step 3 (its name at the flies' pulses), once its class at
    0.5 s is read, named where it 'improves' (the class with the bar); 'decided' per arm."""
    arms, decided = [], {}
    for a in step3:
        r = half.get(parse_spec(a).half().name) or {}
        e = r.get('e139') or {}
        if r.get('status') == P.HOLD_FAILS:
            decided[a] = True
        elif r.get('status') == 'read' and e.get('status') == 'read':
            decided[a] = True
            if e.get('improves'):
                arms.append(a)
        else:
            decided[a] = False
    return dict(arms=arms, decided=decided, n_reads=COUNTS['step3p'] * len(arms))


B_READINGS: Dict[str, str] = {'megamat only': 'a panel pays', "strength at another view's cost": 'a view pays'}
# where an arm takes back the somata's cost and neither (a) nor (b) applies, the outcome in fixed words by the arm's
# class against the family (notes/E181_rulings.md, point letter_gap, edit 3); no letter is given
GAP_WORDS: Dict[str, str] = {
    'holds': "takes back the somata's cost and holds, without adding to the fitted model",
    "one stage at another's cost": "takes back the somata's cost, and a megamat stage pays",
    'no class': "takes back the somata's cost outside a band",
    'improves (held-out panels not all read)': "takes back the somata's cost on megamat; its panels are not read",
    'does not improve': "takes back the somata's cost without lying under the family by the bar",
}
GAP_UNRULED = "takes back the somata's cost (its class {cls!r} has no words ruled)"
# the classes that no panel still to be read can make 'holds' (notes/E181_rulings.md, edit 3)
CANNOT_HOLD: Tuple[str, ...] = ('megamat only', "one stage at another's cost", "strength at another view's cost",
                                'does not improve', 'no class')


def _cls(r: Mapping) -> Optional[str]:
    return (r.get('e139') or {}).get('cls') if r.get('status') == 'read' else None


def _pays(e139: Mapping) -> List[str]:
    """The readings that pay in an E139 class: its held-out panels worse ('panel_worse') and its views ('guard_worse')."""
    return list(e139.get('panel_worse') or []) + [k for k in e139.get('guard_worse') or []
                                                  if k not in (e139.get('panel_worse') or [])]


def gap_entry(arm: str, r: Mapping, step2_failing: Optional[Mapping] = None) -> dict:
    """An arm that takes back the somata's cost, in GAP_WORDS' fixed words by its class: with 'stage_worse' for "one
    stage at another's cost", the class's 'reasons' for 'no class' (posted with its 'Realism flag:'), and step 2's
    reasons for the arm (`step2_failing`) for 'improves (held-out panels not all read)'."""
    e = r.get('e139') or {}
    c = e.get('cls')
    out = dict(arm=arm, cls=c, adds=(r.get('adds') or {}).get('adds'), words=GAP_WORDS.get(c))
    if c == "one stage at another's cost":
        out['stage_worse'] = list(e.get('stage_worse') or [])
    elif c == 'no class':
        out['reasons'] = list(e.get('reasons') or [])
    elif c == 'improves (held-out panels not all read)':
        out['step2_reasons'] = list((step2_failing or {}).get(arm) or [])
    return out


def letter_of(identity_exact: bool, cells: Mapping[str, Mapping], step2_arms: Sequence[str], step2_named: bool,
              waits: Sequence[str] = (), cell_class: Optional[Mapping] = None,
              step2_failing: Optional[Mapping] = None) -> dict:
    """The letter over the arms at 3141 (`cells`: per arm its record with 'status', 'adds', 'takes_back', 'e139' and
    'panels_read'), given once it cannot change (notes/E181_rulings.md, points letter_gap and b_pays, edit 3), in this
    order: (z) where an identity is not exact; None while `waits` names a reference's failed hold, or while an arm's
    megamat reads on T, its 'takes_back' or its 'adds' are not read; 'no_class', the arms with a failed hold (None with
    'all_without_class' where all four are so); None while a read arm that takes back the cost or adds still has
    step-2 reads to come (step 2 not named, or the arm in `step2_arms` without 'panels_read'), named in 'waits'; then
    (a) a read arm that adds with the class 'holds'; (b) a read arm that takes back the cost with a class of
    B_READINGS, whether or not its panels are all read, 'pays' per arm with the reading, its 'panel_worse',
    'guard_worse' and 'panel_missing', and 'base_pays', those of them that the cell's own class (`cell_class`, E139's
    class of the cell against the family from the same score) has; (c) no read arm takes back the cost, with 'no_class'
    and 'adders' (the read arms that add, with their class); else None with 'gap' (per arm that takes back the cost its
    class and words, `gap_entry`) and 'written', the words joined, and no 'waits'. Under (a) and (b), 'beside' lists
    every other arm that takes back the cost with its class and words. `step2_failing`: step 2's reasons per arm."""
    if not identity_exact:
        return dict(letter='z')
    if waits:
        return dict(letter=None, waits=list(waits))
    pending = [a for a, r in cells.items() if r.get('status') not in ('read', P.HOLD_FAILS)
               or (r.get('status') == 'read' and ((r.get('takes_back') or {}).get('status') != 'read'
                                                  or (r.get('adds') or {}).get('status') != 'read'))]
    if pending:
        return dict(letter=None, waits=pending)
    no_class = [a for a, r in cells.items() if r.get('status') == P.HOLD_FAILS]
    if cells and len(no_class) == len(cells):
        return dict(letter=None, no_class=no_class, all_without_class=True,
                    waits=["every arm at 3141 is without a class for a failed hold (a planner's word)"])
    read = {a: r for a, r in cells.items() if r.get('status') == 'read'}
    tb = [a for a, r in read.items() if (r.get('takes_back') or {}).get('takes_back')]
    adding = [a for a, r in read.items() if (r.get('adds') or {}).get('adds')]
    to_read = [a for a in read if (a in tb or a in adding)
               and (not step2_named or (a in step2_arms and not read[a].get('panels_read')))]
    if to_read:
        why = {a: ('step 2 not named yet' if not step2_named else "among step 2's arms, its panels not all read")
               for a in to_read}
        return dict(letter=None, no_class=no_class, to_read=to_read,
                    waits=[f'{a}: takes back the cost or adds; {why[a]}' for a in to_read])

    def beside(named: Sequence[str]) -> List[dict]:
        return [gap_entry(a, read[a], step2_failing) for a in tb if a not in named]

    holding = [a for a in adding if _cls(read[a]) == 'holds']
    if holding:
        return dict(letter='a', arms=holding, no_class=no_class, beside=beside(holding))
    paying = [a for a in tb if _cls(read[a]) in B_READINGS]
    if paying:
        cell_pays = _pays(cell_class) if cell_class and cell_class.get('status') == 'read' else None
        pays = {}
        for a in paying:
            e = read[a]['e139']
            mine = _pays(e)
            pays[a] = dict(reading=B_READINGS[e['cls']], cls=e['cls'], panel_worse=list(e.get('panel_worse') or []),
                           guard_worse=list(e.get('guard_worse') or []),
                           panel_missing=list(e.get('panel_missing') or []),
                           base_pays=None if cell_pays is None else [k for k in mine if k in cell_pays])
        return dict(letter='b', arms=paying, pays=pays, cell_class=(cell_class or {}).get('cls'), no_class=no_class,
                    beside=beside(paying))
    if not tb:
        return dict(letter='c', arms=[], no_class=no_class,
                    adders=[dict(arm=a, cls=_cls(read[a])) for a in adding])
    gap = [gap_entry(a, read[a], step2_failing) for a in tb]
    written = '; '.join(f"{g['arm']} {g['words'] or GAP_UNRULED.format(cls=g['cls'])}" for g in gap)
    return dict(letter=None, gap=gap, written=written, no_class=no_class)


def beside_letters(flies: Mapping[str, Mapping], half: Mapping[str, Mapping], step2_arms: Sequence[str]) -> dict:
    """The outcomes beside the letter: (d) the bounds at the fitted model that are 'free', with 'd_words' per arm
    ("free, and bounds the late firing" or "free, without bounding the late firing", from its 'bounds_late' on T);
    (e) the arms of a bound with the depletion at 0.01 that bound the late firing and hold; (f) the fast-recovery arm
    holds; (g) the arm at 0.02 holds; (h) the arms of step 2 that hold at 0.5 s, 'h_both' those of them that also hold
    at the flies' pulses; (i) the arms without a class for a failed hold, per pulse; 'c_clauses' for (c)'s second
    sentence: 'late_firing', the bound arms at 3141 that are read, bound the late firing on T and do not take back the
    cost, and 'compression', the depletion arms at 3141 that are read and do not take back the cost (their values in
    'compression_values'). An arm holds False where its class can no longer become 'holds' (CANNOT_HOLD, also without
    its panels, or a failed hold), None where its class is still open or not read (notes/E181_rulings.md, edit 3)."""
    def holds(a: str) -> Optional[bool]:
        r = flies.get(a) or {}
        if r.get('status') == P.HOLD_FAILS:
            return False
        c = _cls(r)
        if c == 'holds':
            return True
        if c in CANNOT_HOLD:
            return False
        return None

    d = [a for a in ARM_NAMES if parse_spec(a).base == FITTED and parse_spec(a).bound and not parse_spec(a).depletion
         and ((flies.get(a) or {}).get('free') or {}).get('free')]
    d_words = {a: ('free, and bounds the late firing' if ((flies.get(a) or {}).get('bounds_late') or {}).get('bounds')
                   else 'free, without bounding the late firing') for a in d}
    keep = {}
    for a in ARM_NAMES:
        s = parse_spec(a)
        if s.base == FITTED and s.bound and s.depletion == 'dep0.01':
            bl = ((flies.get(a) or {}).get('bounds_late') or {}).get('bounds')
            h = holds(a)
            keep[a] = None if h is None or bl is None else bool(bl and h)
    f_arm, g_arm = make_spec(FITTED, FAST_RECOVERY).name, make_spec(FITTED, 'dep0.02').name
    h = [a for a in step2_arms if _cls(half.get(parse_spec(a).half().name) or {}) == 'holds']
    late, comp, comp_v = [], [], {}
    for sp in CELL_ARMS:
        r = flies.get(sp.name) or {}
        if r.get('status') != 'read' or (r.get('takes_back') or {}).get('status') != 'read':
            continue
        if (r.get('takes_back') or {}).get('takes_back'):
            continue
        if sp.is_bound and ((r.get('bounds_late') or {}).get('bounds')):
            late.append(sp.name)
        if sp.is_depletion:
            comp.append(sp.name)
            t = r['takes_back']
            comp_v[sp.name] = dict(megamat_above_cell=t.get('megamat_above_cell'),
                                   somata_change=(t.get('somata_strength') or {}).get('change'), cls=_cls(r))
    return dict(
        d=d, d_words=d_words, e=[a for a, v in keep.items() if v], e_read=keep,
        f=holds(f_arm), g=holds(g_arm), h=h, h_both=[a for a in h if holds(a)],
        i={'flies': [a for a, r in flies.items() if r.get('status') == P.HOLD_FAILS],
           'half': [a for a, r in half.items() if r.get('status') == P.HOLD_FAILS]},
        c_clauses=dict(late_firing=late, compression=comp, compression_values=comp_v))


def arm_record(F, spec: Spec, stages: Sequence[str], S: Mapping, have: set, failed: set, level: float,
               reads: pd.DataFrame) -> dict:
    """One arm's classes at the flies' pulses from the score's values (`S`, `pulse_values`'): 'not read' until its
    megamat reads on T are on hand; 'no class: a hold fails' where a read of it fails its hold; E139's class against
    the family with the bar (`gated_class`), 'panels_read' where its held-out panels are read on T; 'free' and 'bounds
    the late firing' against its own base on T (OPEN_POINTS classes_on_t, with the eight beside for an arm read there);
    'adds' (E178's `adds_to_fitted`); for the arms at 3141 'takes_back'. `reads`: E181's and the references' reads."""
    from experiments import E178_additive_term_pulses as M
    W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
    name = S['arm_names'][spec.name]
    ref = reference_of(spec)
    refs, mega, flags, sp = S['refs'], S['mega'], S['flags'], S['spreads']
    rn, fam, fit = refs[ref], refs[FAMILY], refs[FITTED]
    rec = dict(spec.record(), name=name)
    own = [t for p in PANELS for t in tags_of((spec.name, p, W)) if t in have]
    missing = [t for t in tags_of((spec.name, 'megamat', T)) if t not in have]
    if missing:
        return dict(rec, status=P.NOT_READ, reads=missing)
    bad = [t for t in own if t in failed]
    if bad:
        return dict(rec, status=P.HOLD_FAILS, reads=bad)
    rec['status'] = 'read'
    rec['e139'] = gated_class(F, name, stages, S, 'flies')
    rec['panels_read'] = all(t in have for p in HELD_OUT_PANELS for t in tags_of((spec.name, p, T))) and \
        all(t in have for t in tags_of((spec.name, 'apl16', T)))
    a_v, r_v = mega.get(name), mega.get(rn)
    apl_t = all(t in have for t in tags_of((spec.name, 'apl16', T), (ref, 'apl16', T)))
    if a_v and r_v and all(w in a_v and w in r_v for w in T) and apl_t:
        rec['free'] = dict(P.is_free(a_v, r_v, sp, stages, flags.get(name, {}), flags.get(rn, {}), T, T), base=ref)
        if ref != FITTED and mega.get(fit):
            rec['free_vs_fitted'] = P.is_free(a_v, mega[fit], sp, stages, flags.get(name, {}), flags.get(fit, {}),
                                              T, T)
        if all(w in a_v and w in r_v for w in W) and all(t in have for t in tags_of((spec.name, 'apl16', W),
                                                                                    (ref, 'apl16', W))):
            rec['free_8'] = P.is_free(a_v, r_v, sp, stages, flags.get(name, {}), flags.get(rn, {}), T, W)
    else:
        rec['free'] = dict(status=P.NOT_READ, free=None)
    if spec.is_bound:
        if apl_t:
            rec['bounds_late'] = P.bounds_late(rows_of(reads, spec.name, 'apl16'), rows_of(reads, ref, 'apl16'), level,
                                               T, BOUND_MIN_WIRINGS_T)
            if all(t in have for t in tags_of((spec.name, 'apl16', W), (ref, 'apl16', W))):
                rec['bounds_late_8'] = P.bounds_late(rows_of(reads, spec.name, 'apl16'), rows_of(reads, ref, 'apl16'),
                                                     level, W)
        else:
            rec['bounds_late'] = dict(status=P.NOT_READ, bounds=None)
    for k in ('free', 'bounds_late'):
        if k in rec and f'{k}_8' in rec:
            key = 'free' if k == 'free' else 'bounds'
            rec[f'{k}_near_tie'] = bool(rec[k].get(key) != rec[f'{k}_8'].get(key))
    if a_v and mega.get(fit):
        rec['adds'] = M.adds_to_fitted(a_v, mega[fit], sp['stage'], T)
    else:
        rec['adds'] = dict(status=P.NOT_READ, adds=False)
    if spec.base == CELL_ARM:
        rec['takes_back'] = takes_back(F, a_v, mega.get(fam), mega.get(refs[CELL_ARM]), S['guard'].get(name),
                                       S['guard'].get(fam), sp, S['g_spreads'], T)
    return rec


def half_record(F, spec: Spec, stages: Sequence[str], S: Mapping, have: set, failed: set) -> dict:
    """A step-3 arm's class at 0.5 s: 'not read' until its megamat reads on the eight wirings are on hand; 'no class:
    a hold fails' where one of its reads fails; E139's class against E136's family at 0.5 s with the bar 0.020
    (`gated_class`), 'panels_read' once step 3's panels are read."""
    W = tuple(F.WIRINGS)
    name = S['arm_names'][spec.name]
    rec = dict(spec.record(), name=name)
    missing = [t for t in tags_of((spec.name, 'megamat', W)) if t not in have]
    if missing:
        return dict(rec, status=P.NOT_READ, reads=missing)
    bad = [t for p in PANELS for t in tags_of((spec.name, p, W)) if t in have and t in failed]
    if bad:
        return dict(rec, status=P.HOLD_FAILS, reads=bad)
    rec.update(status='read', e139=gated_class(F, name, stages, S, 'half'),
               panels_read=all(t in have for p in HALF_PANELS for t in tags_of((spec.name, p, W))))
    return rec


def reference_reads() -> pd.DataFrame:
    """The references' reads at the flies' pulses: E175's family and fitted model, E177's fitted-dep0.01, E178's cell
    (each experiment's reads tables, their rows of those arms)."""
    parts = []
    for e, arms in ((E175_RESULTS, (FAMILY, FITTED)), (E177_RESULTS, (DEP_REF,)), (E178_RESULTS, (CELL_ARM,))):
        r = P.reads_table(_results(e))
        if len(r) and 'arm' in r:
            parts.append(r[r.arm.astype(str).isin(arms)].assign(source=e))
    return pd.concat(parts, ignore_index=True, sort=False) if parts else pd.DataFrame(columns=['tag'])


# the time course's sign in words, for the faster recovery (notes/E181_rulings.md, point carries_reading, edit 4; E177's
# words for a slower recovery are not used)
CARRY_WORDS: Dict[str, str] = {
    'nearer': 'the fast-recovery arm lies nearer the flies than its twin at 1 s',
    'further': 'the fast-recovery arm lies further from the flies than its twin at 1 s',
    'mixed': 'nearer on one reading and further on the other'}
CARRY_MIN_WIRINGS_T = 3


def carries_words(rec: Mapping) -> dict:
    """E177's `carries` record with its (g) text ('g_text') dropped and 'words' (CARRY_WORDS of its 'sign'; None where
    no reading moves) added."""
    out = {k: v for k, v in rec.items() if k != 'g_text'}
    if out.get('status') == 'read':
        out['words'] = CARRY_WORDS.get(str(out.get('sign'))) if out.get('sign') else None
    return out


def carries_record(F, S: Mapping, step2_arms: Sequence[str], have: set, failed: set) -> dict:
    """"The time course carries it" (OPEN_POINTS carries_reading): E177's `carries` of the fast-recovery arm against
    E177's fitted-dep0.01 on the eight wirings at the flies' pulses; 'not read' unless the arm is among step 2's with
    its reads on hand. Beside, in no outcome (notes/E181_rulings.md, edit 4): 'on_T', the same on T's four wirings
    with a need of CARRY_MIN_WIRINGS_T and the same bar and spreads, read once the arm's and its twin's megamat and
    APL16 reads on T are on hand, whatever the arm's state. Both with 'words' in place of E177's 'g_text'."""
    from experiments import E177_bouton_depletion_pulses as D
    W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
    a = make_spec(FITTED, FAST_RECOVERY).name
    sp = S['spreads']
    n, tn = S['arm_names'][a], S['refs'][DEP_REF]

    def one(ws: Sequence[str], need: int) -> dict:
        st = P.class_status(tags_of((a, 'megamat', ws), (a, 'apl16', ws), (DEP_REF, 'megamat', ws),
                                    (DEP_REF, 'apl16', ws)), have, failed)
        if st[0] != 'read':
            return dict(status=st[0], reads=st[1], carries=None)
        return carries_words(D.carries(S['mega'].get(n), S['mega'].get(tn), S['pv'].get(n), S['pv'].get(tn),
                                       BARS['flies'], float(sp.get('apl16/apl16/on', np.nan)), ws, need,
                                       apl_off_spread=float(sp.get('apl16/apl16/off', np.nan))))

    on_t = one(T, CARRY_MIN_WIRINGS_T)
    if a not in step2_arms:
        return dict(status=P.NOT_READ, carries=None, why='the arm is not among step 2\'s', on_T=on_t)
    return dict(one(W, CARRY_MIN_WIRINGS), on_T=on_t)


def megamat_rows(pk: str, S: Mapping) -> List[dict]:
    """score_megamat.csv's rows of a pulse: per name (its arm beside), half ('held', 'all' the shortcut reading against
    all the flies, 'fit') and wiring its values on the measure ('views' 'measure'), with a 'common' row of the errors
    over the wirings scored together ('scored_on' 'eight' or 'T'); and against the held-out half on every view
    ('views' 'all', per wiring)."""
    rows = []
    for n, hv in S['halves'].items():
        for half, d in hv.items():
            lab = dict(pulse=pk, name=n, arm=_arm_of(n), half=half, views='measure',
                       scored_on='eight' if len(d['wirings']) == 8 else 'T')
            rows += [dict(lab, wiring=w, **x) for w, x in d['values'].items()]
            rows.append(dict(lab, wiring='common', **d['common']))
    for n, v in S['guard'].items():
        for w, x in (v or {}).items():
            rows.append(dict(pulse=pk, name=n, arm=_arm_of(n), half='held', views='all',
                             scored_on='eight' if len(v) == 8 else 'T', wiring=w, **x))
    return rows


def part_score(log=print) -> dict:
    """The score under the committed lock and rulings, with part I exact for every code digest among the reads
    (`require_identity_of_reads`; (z) where one is not): at each pulse apart (`pulse_values`), megamat's stage error with
    every stage and view (score_megamat.csv), the held-out panels (score_panels.csv), the APL16 rows with the bands and
    the largest counts (score_apl16.csv), the somata with and without aa's entry (score_without_aa.csv), the APL effect
    (E139's parts, a description); the classes (`arm_record`, `half_record`), step 2's rule and arms (kept once named
    under this lock and these rulings), step 3's and its panels' arms, the letter and the outcomes beside
    (classes.json); provenance_score.json."""
    from experiments import E139_normalization_ladder as E139
    t0 = time.time()
    lock = require_lock()
    rul = require_rulings(lock)
    level = float(lock['classes']['bound_level'])
    reads = reads_table()
    ident = require_identity_of_reads(lock, reads)
    refr = reference_reads()
    allreads = pd.concat([x for x in (refr, reads) if len(x)], ignore_index=True, sort=False) \
        if len(reads) or len(refr) else pd.DataFrame(columns=['tag'])
    have = set(allreads.tag.astype(str)) if len(allreads) else set()
    failed = set(P.failed_tags(P.failed_holds(allreads)))
    old = P._read_json(out_dir() / 'classes.json')
    kept = old if old.get('lock_sha256') == lock['sha256'] and old.get('rulings_sha256') == rul['sha256'] else {}
    with P.e136() as F:
        F.require_gate()
        stages = stages_read(F)
        W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
        register_references(F)
        register(F, list(ARM_NAMES))
        S = {'flies': pulse_values(F, 'flies', list(ARM_NAMES), stages, log)}
        flies = {a: arm_record(F, parse_spec(a), stages, S['flies'], have, failed, level, allreads)
                 for a in ARM_NAMES}
        rules = {a: step2_record(F, parse_spec(a), S['flies'], have, failed, level, allreads, stages)
                 for a in ARM_NAMES}
        s2 = (kept.get('step2') if (kept.get('step2') or {}).get('named') else None) or step2_rule(rules)
        if (kept.get('step2') or {}).get('named'):
            again = step2_rule(rules)
            s2 = dict(s2, recomputed=again.get('arms'), recomputed_differs=bool(again.get('arms') != s2.get('arms')))
        step2_arms = list(s2.get('arms') or [])
        half_arms = [parse_spec(a).half().name for a in step2_arms]
        half: Dict[str, dict] = {}
        if half_arms:
            register(F, half_arms)
            S['half'] = pulse_values(F, 'half', half_arms, stages, log)
            half = {h: half_record(F, parse_spec(h), stages, S['half'], have, failed) for h in half_arms}
        s3 = dict(arms=step2_arms, n_reads=COUNTS['step3'] * len(step2_arms))
        s3p_new = step3p_rule(step2_arms, half)
        s3p_old = kept.get('step3p') or {}
        s3p = dict(s3p_new, arms=list(dict.fromkeys(list(s3p_old.get('arms') or []) + s3p_new['arms'])))
        ref_tags = tags_of(*[(r, p, W) for r in (FAMILY, FITTED, DEP_REF, CELL_ARM) for p in PANELS])
        waits = sorted(t for t in failed if t in set(ref_tags))
        cells = {s.name: flies[s.name] for s in CELL_ARMS}
        cell_class = gated_class(F, S['flies']['refs'][CELL_ARM], stages, S['flies'], 'flies')
        letter = letter_of(bool(ident['exact']), cells, step2_arms, bool(s2.get('named')), waits,
                           cell_class=cell_class, step2_failing=s2.get('failing'))
        beside = beside_letters(flies, half, step2_arms)
        carries = carries_record(F, S['flies'], step2_arms, have, failed)
        wrows, parts = [], {}
        for pk, Sp in S.items():
            for n in list(dict.fromkeys(list(Sp['refs'].values()) + list(Sp['arm_names'].values()))):
                x = F.stage_without_odor(n, 'kc_soma', WITHOUT_ODOR, 'held', T)
                if x is not None:
                    wrows.append(x.assign(pulse=pk))
                runs = {w: F.load_read(F.ReadPoint(n, 'apl16', w, None)) for w in W}
                parts.setdefault(pk, {})[n] = {w: E139.apl_effect_parts(E139.run_outputs(r)) for w, r in runs.items()
                                               if r is not None}
                del runs
        flagged = {pk: {n: {w: f for w, f in fl.items() if f} for n, fl in Sp['flags'].items() if any(fl.values())}
                   for pk, Sp in S.items()}
        d = out_dir()
        pd.DataFrame([r for pk, Sp in S.items() for r in megamat_rows(pk, Sp)]).to_csv(d / 'score_megamat.csv',
                                                                                     index=False)
        prows = [Sp['panel_rows'] for Sp in S.values() if len(Sp['panel_rows'])]
        (pd.concat(prows, ignore_index=True, sort=False) if prows else pd.DataFrame()).to_csv(d / 'score_panels.csv',
                                                                                            index=False)
        arows = [Sp['apl_rows'] for Sp in S.values() if len(Sp['apl_rows'])]
        apl = pd.concat(arows, ignore_index=True, sort=False) if arows else pd.DataFrame()
        if len(apl) and len(allreads):
            m = {(str(r.arm), str(r.wiring)): r for r in allreads[allreads.panel.astype(str) == 'apl16'].itertuples()}
            for col in ('max_count_on', 'max_count_off', 'late_share_on', 'late_share_off'):
                if col in allreads:
                    apl[col] = [getattr(m.get((_arm_of(x.arm), str(x.wiring))), col, None) for x in apl.itertuples()]
        apl.to_csv(d / 'score_apl16.csv', index=False)
        (pd.concat(wrows, ignore_index=True, sort=False) if wrows else pd.DataFrame()).to_csv(
            d / 'score_without_aa.csv', index=False)
        out = dict(lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], stages=list(stages), measure=F.MEASURE,
                   level=level, spreads={pk: Sp['spreads'] for pk, Sp in S.items()},
                   spreads_source={pk: Sp['spreads_source'] for pk, Sp in S.items()},
                   spreads_max_abs_diff={pk: Sp['spreads_max_abs_diff'] for pk, Sp in S.items()},
                   g_spreads={pk: Sp['g_spreads'] for pk, Sp in S.items()},
                   refs={pk: Sp['refs'] for pk, Sp in S.items()}, classes=dict(flies=flies, half=half),
                   step2_rules=rules, step2=s2, step3=s3, step3p=s3p, outcome=letter.get('letter'), letter=letter,
                   outcomes_beside=beside, carries=carries, letter_waits=waits, realism_flags=flagged,
                   apl_effect=parts, identity_of_reads=ident, failed_holds=sorted(failed),
                   concentrations=H.APPROX_CONC_NOTE)
        P._write_json(d / 'classes.json', out)
        P._write_json(d / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
            code_digests=sorted(ident['digests']), seconds=round(time.time() - t0, 1), host=P._host(), time=P._now(),
            **P._commits()))
    log(f"{LABEL} score: letter {letter.get('letter')} (waits {letter.get('waits')}), step 2 {step2_arms} (named "
        f"{s2.get('named')}), step 3's panels {s3p['arms']}, beside {beside} ({time.time() - t0:.0f} s)")
    return out


def _arm_of(name: str) -> str:
    """The arm of a registered name (E181's, E175's, E177's or E178's '<prefix>:<arm>@<view>'; others as given)."""
    s = str(name)
    if ':' in s and '@' in s:
        return s.split(':', 1)[1].split('@', 1)[0]
    return s


# ---------------------------------------------------------------------------
# the archive's variants

VARIANT_COLUMNS: Tuple[str, ...] = tuple(P.VARIANT_COLUMNS) + ('kc_accom_k', 'kc_accom_tau')


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json), with the tag, the arm (as 'variant'), its base, depletion and bound, the panel and wiring,
    and VARIANT_COLUMNS from the run's run.json (E175's `run_params`: both conditions' absolute parameters, the
    coordinates, the arm's kwargs, the pulse's timing, the hold), the rest from the tag's row in the reads."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        pt = P.parse_tag(tag)
        s = parse_spec(pt.arm)
        row = reads.loc[tag]
        frun = P.run_params(d)
        r = dict(tag=tag, variant=pt.arm, arm=pt.arm, base=s.base, depletion=s.depletion, bound=s.bound,
                 panel=pt.panel, wiring=pt.wiring, part='read', subdir='read', reading=d.get('reading', 'read'),
                 model=d.get('model'))
        r.update({c: (frun[c] if c in frun else row[c] if c in row.index else None) for c in VARIANT_COLUMNS})
        rows.append(r)
    if unread:
        raise RuntimeError(f'runs in the archive with no row in the reads: {unread[:5]}')
    df = pd.DataFrame(rows)
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


# ---------------------------------------------------------------------------
# CLI

PARTS: Tuple[str, ...] = ('lock', 'step0', 'identity', 'rulings', 'step1', 'step2', 'step3', 'step3p', 'score',
                          'variants', 'list')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--lane', help="a lane's name (step1, step2, step3, step3p): '<host>' or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true', help="take the part's reads from the far end")
    ap.add_argument('--reclaim', action='store_true', help='take a claimed read (only after its lane is known dead)')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    ap.add_argument('--record', help="--part rulings: the planner's rulings record (JSON) to write")
    ap.add_argument('--draft', action='store_true', help='--part lock: the committed copy only, marked a draft')
    a = ap.parse_args(argv)
    if a.draft and a.part != 'lock':
        ap.error('--draft is for --part lock')
    if a.part == 'lock':
        make_lock(draft=a.draft)
    elif a.part == 'step0':
        part_step0()
    elif a.part == 'identity':
        part_identity()
    elif a.part == 'rulings':
        if not a.record:
            ap.error('--part rulings needs --record <json>')
        make_rulings_record(Path(a.record))
    elif a.part in ('step1',) + GATED_PARTS:
        if not a.lane:
            ap.error('--lane is required for the lanes')
        part_lane(a.part, a.lane, reverse=a.reverse, reclaim=a.reclaim, max_rss_gb=a.max_rss_gb or None)
    elif a.part == 'score':
        part_score()
    elif a.part == 'variants':
        write_variants()
    elif a.part == 'list':
        part_list()


if __name__ == '__main__':
    main()

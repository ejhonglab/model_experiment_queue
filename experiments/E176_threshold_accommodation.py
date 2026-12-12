#!/usr/bin/env python3
"""E176, threshold accommodation in the KCs under the stage target: a subthreshold, KC-intrinsic feedback as the bound on
sustained firing at the flies' pulses, and in place of the rise of the inhibition among KCs (experiment_priorities.md,
E176; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-10 11:22; moved on Tom's word of
2026-12-10 11:24; claimed by atlas 2026-12-10 11:59; code by atlas's Opus code subagent). Reads at fixed scales on
E175's runner: no fit, no search.

The option (olfsysm cde8ac3, off by default): each KC's threshold is raised by k times a low-pass, with time constant
tau, of its own potential above rest (fit_mb_model's kc_accom_k, kc_accom_tau; the fixed-parameter simulator's
`kc_spiking`).

Definitions (the lock, experiments/E176_lock.json, committed before any read of step 1; `lock_contents`):
- the ladder (design item 2, `part_ladder`, no fly value): the family on the hemibrain's real wiring, APL off, the APL16
  input at the 2 s pulse at E82's B1_C2 point (E82's protocol, the point E175's step 0 read; E90's B5), at fixed
  parameters, k along LADDER_GRID and bisected (N_BISECT) at each time constant of TAUS; per time constant the two
  values of k at which the largest spike count halves ('h') and falls to a tenth ('t') of k = 0's (`named_k`);
- a point: (k, tau) of the ladder's six named values; an arm: a point at a base of E175's (`Spec`, `make_spec`), its
  kwargs passed through E175's runner (`simulate_read`: E139's hold of both rates at the pulse, E175's windows and
  stage readouts); step 2's arms at the family's calyx at 1000 with KC-KC at x1 and at zero, and their megamat twins at
  the 0.5 s pulse;
- the classes, on E175's functions, on T against the held-out half: "bounds the late firing" and "free" (E175's
  `bounds_late`, `is_free`, read on T's four wirings as the lock says), "improves" (E139's class, E136's `classify`, the
  arm against its base at the pulse; against the family beside), and step 2's "stands in for the rise";
- the outcomes (OUTCOMES) as the entry gives them, and OPEN_POINTS (point / chosen / why) for a planner's ruling before
  step 1's reads.

Parts (CLI `--part`):
- ladder (model runs at fixed parameters, one process): ladder.csv, ladder.json;
- lock (no simulation): experiments/E176_lock.json and results/.../lock.json, the same bytes, its content sha256 by
  E168's rule (E175's `_lock_sha`); commit the copy before the identities;
- identity: with the option off, this path returns E175's part I runs (E134's held megamat runs at 0.5 s on the eight
  wirings, E90's 2 s run) with 0 differing counts; at k = 0 an arm equals its base (the ladder's simulator at every time
  constant, and E176's read path at the APL16 input's pulse against E175's reads of the bases); the option acts, alike
  set per simulation and given to the build as a read gives it (the rulings' edit 1, `identity_routes`);
  identity_<digest[:12]>.json for the code state (`code_state`), which every lane needs;
- rulings (`--record <json>`): the planner's rulings record, experiments/E176_rulings.json and results/.../rulings.json,
  the same bytes (`make_rulings_record`); commit the copy, and the lanes open;
- read (lanes, `--step 1|2 --lane <host>[-<n>] [--reverse]`): step 1's 96 reads, step 2's after the score names a
  passing point, each claimed under results/.../claims/<tag>/ as E175's are; not before a planner's rulings on the
  lock's open points are committed (experiments/E176_rulings.json, `require_rulings`);
- score (no simulation): the classes, the gate, step 2's point and class, the outcomes (classes.json, score_*.csv);
- variants: variants.csv for the model-output archive's params.csv; list: the planned reads and their state.

The rulings on the lock's open points (notes/E176_rulings.md; planned by a Fable subagent, claude-fable-5-2, spawned
from viki 2026-12-10 18:14; experiments/E176_rulings.json), before any read; the lock stands byte for byte and, where
a ruling differs from it, the ruling is of record. Its seven edits: an identity that the option acts alike through
both routes (`identity_routes`); 'improves' as E139's class reads it, so that an arm that leaves a band its base keeps
does not pass (`improves_of`); step 1's record beside the classes, with whether the option acted (`bound_beside`,
`option_acted`); step 2's point named on the fit half (`passing_point`); the outcomes with (z) narrowed, a failed
hold taking its arm's class, the letter waiting on E175's failed holds or an option that did not act, and (d) worded
by what was read (`outcome_letters`, RULED_OUTCOME_RULE); step 2's class beside the family's spread of record, its own
flags, the twins' labels, the APL effect's rise taken back and E175's adaptations on T (`stands_other_spread`,
`apl_effect_rise`, `e175_adaptations_on_t`); their tests.

Holds (CLAUDE.md, the entry): only Pratyush's hemibrain (the family's eight wirings); the olfsysm option off by
default, on at cde8ac3; no input factor searched; no fit (a fit with accommodation would be a new proposal); only Yang's
processed products; Remy's bouton fly 2022-10-21 fly02 stays out (E134's lock); the mixtures held out (read, not
fitted).

Concentrations: megamat at 10^-3. Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data
within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Outputs: results/E176_threshold_accommodation/ (ladder.*, lock.json, identity_*, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score_*.csv, classes.json, provenance_*.json, variants.csv); the reads'
runs in outputs/E176_threshold_accommodation/read/ and data/model_outputs/E176_threshold_accommodation/read/ (E175's
layout).

Usage (from the repository root; olfsysm at cde8ac3 or later, installed editable):
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E176_threshold_accommodation --part ladder | identity
    ./venv/bin/python -u -m experiments.E176_threshold_accommodation --part lock | score | variants | list
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E176_threshold_accommodation --part read --step 1 --lane <host>[-<n>] [--reverse]
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import math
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

EXPERIMENT = 'E176_threshold_accommodation'
SCRIPT = 'experiments/E176_threshold_accommodation.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E176_lock.json'
ENTRY = ("experiment_priorities.md item E176 (planned by a Fable subagent, claude-fable-5-2, spawned from viki "
         "2026-12-10 11:22; moved on Tom's word of 2026-12-10 11:24; claimed by atlas 2026-12-10 11:59)")
CANONICAL_NAME = 'threshold accommodation in the KCs'
# the olfsysm build that has the option
OLFSYSM_COMMIT = 'cde8ac3'
ACCOM_KEYS: Tuple[str, str] = ('kc_accom_k', 'kc_accom_tau')

# ---------------------------------------------------------------------------
# the ladder (design item 2): no fly value enters

# the time constants (s), the entry's 50, 150 and 500 ms
TAUS: Tuple[float, ...] = (0.05, 0.15, 0.5)
# the hemibrain's real wiring, the family at E82's B1_C2 point (E90's B5), APL off, the APL16 input at the 2 s pulse
LADDER_WIRING = 'real'
LADDER_POINT = 'B1_C2'
LADDER_PULSE = 2.0
# k = 0, then quarter decades from 10^-2 up, ascending until the largest count is under a tenth of k = 0's
LADDER_GRID: Tuple[float, ...] = (0.0,) + tuple(float(10.0 ** (j / 4.0)) for j in range(-8, 13))
# geometric bisections between the grid's bracketing values (a sixty-fourth of a decade)
N_BISECT = 4
# the two values named per time constant: the largest count at most this fraction of k = 0's
TARGETS: Dict[str, float] = {'h': 0.5, 't': 0.1}
TARGET_WORDS: Dict[str, str] = {'h': 'halves', 't': 'falls to a tenth'}

# ---------------------------------------------------------------------------
# the arms

# step 1's bases (E175's BASES keys), panels and wirings
STEP1_BASES: Tuple[str, ...] = ('family', 'calyx1000')
STEP1_PANELS: Tuple[str, ...] = ('apl16', 'megamat')
# step 2: the family's calyx at the additive term 1000, KC-KC at x1 and at zero; the panels at their pulses
STEP2_BASE = 'calyx1000'
STEP2_KCKC: Tuple[str, ...] = ('x1', 'x0')
STEP2_PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
# the twins of step 2's arms at the model's 0.5 s pulse (megamat, E134's reading)
TWIN_PULSE = 0.5
TWIN_SUFFIX = 'p05'
# the fitted model on the held-out panels at their pulses, where E175's part P has not read it
FITTED = 'fitted'
FITTED_PANELS: Tuple[str, ...] = ('validation2', 'mixtures')


@dataclass(frozen=True)
class Spec:
    """One arm of E176: a base of E175's with the option's kwargs, read at a pulse.

    Attributes:
        name: '<base>[-kk0]-a<tau in ms><h|t>[-p05]' (no '_': tags are '<arm>_<panel>_<wiring>'), or E175's 'fitted'.
        base: a key of E175's BASES.
        k: kc_accom_k (None: the option off).
        tau: kc_accom_tau (s; None with the option off).
        target: the ladder's value it is ('h' or 't'; '' with the option off).
        kckc: 'x1' (the base's KC-KC scale) or 'x0' (KC-KC at zero).
        pulse: None (each panel's flies' pulse, E175's PULSES) or TWIN_PULSE.
    """
    name: str
    base: str
    k: Optional[float]
    tau: Optional[float]
    target: str = ''
    kckc: str = 'x1'
    pulse: Optional[float] = None

    def kwargs(self) -> Dict[str, float]:
        """The option's kwargs ({} with it off)."""
        return {} if self.k is None else accom_kws(self.k, self.tau)

    def arm(self) -> 'P.Arm':
        """E175's Arm of this spec (its kwargs passed through E175's `simulate_read`)."""
        desc = P.BASES[self.base].description
        if self.kckc == 'x0':
            desc += '; KC-KC at zero'
        if self.k is not None:
            desc += f'; threshold accommodation k {self.k:.6g}, tau {self.tau:g} s'
        if self.pulse is not None:
            desc += f'; at the {self.pulse:g} s pulse'
        return P.Arm(self.name, self.base, 'accommodation' if self.k is not None else '',
                     tuple(sorted(self.kwargs().items())), desc)

    def z(self, lock175: Mapping) -> Dict[str, float]:
        """The coordinates of its base in E175's lock, with KC-KC at zero for 'x0' (E136's kckc log factor at -inf,
        which E136's `hold_at` applies as the factor 0 on the wiring's own KC-KC scale)."""
        z = P.lock_z(lock175, self.base)
        if self.kckc == 'x0':
            z['kckc'] = -math.inf
        return z


def accom_kws(k: float, tau: float) -> Dict[str, float]:
    """fit_mb_model's kwargs of the option: kc_accom_k and kc_accom_tau, as floats."""
    k, tau = float(k), float(tau)
    if not (math.isfinite(k) and k >= 0.0) or not (math.isfinite(tau) and tau > 0.0):
        raise ValueError(f'kc_accom_k {k}, kc_accom_tau {tau}')
    return dict(kc_accom_k=k, kc_accom_tau=tau)


def point_name(tau: float, target: str) -> str:
    """'a<tau in ms><h|t>' (e.g. 'a150h')."""
    if target not in TARGETS:
        raise ValueError(f'{target=}')
    ms = float(tau) * 1000.0
    if abs(ms - round(ms)) > 1e-9:
        raise ValueError(f'{tau=} is not a whole number of ms')
    return f'a{int(round(ms))}{target}'


def make_spec(base: str, k: Optional[float] = None, tau: Optional[float] = None, target: str = '',
              kckc: str = 'x1', pulse: Optional[float] = None) -> Spec:
    """A spec with its name (`Spec`): '<base>[-kk0][-<point>][-p05]'."""
    if base not in P.BASES:
        raise ValueError(f'{base=}')
    if kckc not in STEP2_KCKC:
        raise ValueError(f'{kckc=}')
    if (k is None) != (tau is None) or (k is None) != (not target):
        raise ValueError(f'k {k}, tau {tau} and target {target!r} go together')
    if pulse is not None and float(pulse) != TWIN_PULSE:
        raise ValueError(f'{pulse=}')
    parts = [base] + (['kk0'] if kckc == 'x0' else []) + ([point_name(tau, target)] if k is not None else []) \
        + ([TWIN_SUFFIX] if pulse is not None else [])
    name = '-'.join(parts)
    if '_' in name:
        raise ValueError(name)
    return Spec(name, base, None if k is None else float(k), None if tau is None else float(tau), target, kckc,
                None if pulse is None else float(pulse))


# ---------------------------------------------------------------------------
# the classes, the gates and the outcomes (the entry's)

# step 1's classes on T's four wirings (E175's rulings, 'e176'): "bounds the late firing" by the mean over the four and
# the largest count over them, beside the count of wirings (3 of 4, E175's MOVE_MIN_WIRINGS_T); "free" by E175's
# `is_free` on T; the level is E175's lock's
BOUND_MIN_WIRINGS_T = 3
# step 2's "stands in for the rise": megamat's stage error within this of the fitted model's at the pulse
STANDS_IN_BAR = 0.020
OUTCOMES: Dict[str, str] = {
    'z': 'An identity or a hold fails (1 in 20). It stops.',
    'a': ('It bounds the late firing and is free (1 in 3). A third candidate bound: it goes to Tom and Yang with '
          "E175's outcome (e), for the base's bound."),
    'b': ("It improves megamat at the flies' pulse (1 in 10). A candidate, read as a population of model flies and "
          "through the flies' sampling."),
    'c': ('It stands in for the rise (1 in 8). The second inhibition has a carrier inside the KC. It goes to Tom and '
          'Yang.'),
    'd': ('It bounds only at a cost, or not at all (2 in 5). Subthreshold dynamics at the soma close with the '
          'spike-triggered ones.'),
}
OUTCOME_RULE = ("(z) where an identity record of a code state among the reads is not exact, or where any read of "
                "E176's own fails its hold (E139's rule: at a bound of its bracket, or a response rate more than 0.5 % "
                "from its target); else (a), (b) and (c), as many as apply; (d) where no point of step 1 passes (step 2 "
                "is then not read); none while a class it needs is 'not read'")
GATE_STEP1 = ("Step 1 stops E176 unless a point 'bounds the late firing' and is 'free' (E175's classes, on T), or "
              "'improves' megamat at the flies' pulse (E139's class, against its base)")
GATE_STEP2 = ("'stands in for the rise': with KC-KC at x1 or zero, megamat's stage error is within 0.020 of the "
              "fitted model's at the pulse on T against the held-out half, and no held-out panel is worse than the "
              "fitted model's by more than its spread")
OPTION_TEXT = ("olfsysm cde8ac3's threshold accommodation (p.kc.accom_k / p.kc.accom_tau; fit_mb_model's kc_accom_k, "
               "kc_accom_tau; the fixed-parameter simulator's kc_spiking): each KC's u follows max(Vm - rest, 0) with "
               "time constant tau and the KC spikes when Vm > thr + k u, with APL on and off; k = 0 is off (the "
               "default)")
REALISM_TEXT = ("Reported, not optimized: k and the time constant, the largest spike counts at both pulses and the four "
                "bands at the 2 s pulse. A time constant above 0.5 s would be hard to tell from the firing ceiling's "
                "adaptation. KCs carry a large A-type potassium current through Shal (Gasque et al. 2005); its time "
                "constants in KCs are not known to the planner.")
APL_EFFECT_TEXT = ("the APL-effect statistics of every APL16 read at the 2 s pulse (raw counts, E139's apl_effect_parts), "
                   "a held-out test, gating nothing")

# the lock's open points (point / chosen / why): judgments the entry leaves open, for a planner's ruling before step 1's
# reads
OPEN_POINTS: Tuple[Dict[str, str], ...] = (
    dict(id='ladder_rule',
         point=("the entry names the two values of k 'at which the largest spike count halves and falls to a tenth' "
                "and gives no grid or rule"),
         chosen=("k = 0, then quarter decades from 0.01 up, ascending until two grid values in a row are at or under a "
                 "tenth of k = 0's largest count, then 4 geometric bisections in each bracket (a sixty-fourth of a "
                 "decade); the named k is the smallest k of the ladder whose largest count is at most half (a tenth) of "
                 "k = 0's, with every larger k's at most that too"),
         why=("fixed in the code before the ladder ran (5626f00); the bisection is finer than any difference a read "
              "could tell, and 'with every larger k's too' keeps a count that is not monotone in k from naming a k "
              "that the next one undoes")),
    dict(id='ladder_point',
         point="'the family, APL off, 2 s' on the real wiring names no parameters",
         chosen=("E82's B1_C2 point (E90's B5: the family on the real wiring re-held at the 2 s pulse, its breadth "
                 "taken at 2 s), APL off at its params_off, at fixed parameters (no hold), the option set per "
                 "simulation (the simulator's kc_spiking)"),
         why=("E82's protocol as E175's step 0 read it; at fixed parameters the ladder reads the option alone, and "
              "steps 1 and 2 hold both rates again at every point")),
    dict(id='one_ladder_both_bases',
         point="step 1 reads k's two values at the family and at the family's calyx at 1000, from one ladder",
         chosen="the same six (k, tau) at both bases, the ladder's (on the family)",
         why="the entry names one ladder, on the family, and no fly value enters"),
    dict(id='classes_on_t',
         point=("step 1 reads T's four wirings, and E175's 'bounds the late firing' and 'free' are on the eight "
                "(E175's rulings, 'e176', leave the four-wiring reading to this lock)"),
         chosen=("'bounds the late firing': with APL off at the 2 s pulse, the mean over T's four of the late share "
                 "(spikes later than 0.5 s) under half its base's mean over the same four (the base: E175's read of "
                 "it at 2 s), and the largest count over the four under E175's level, 79 (strict); beside, the "
                 "wirings on which both hold one by one, a near-tie where 3 of 4 and the class differ. 'Free': "
                 "E175's is_free on T for megamat (the mean change of megamat's stage error not above the base's by "
                 "more than 0.020, no stage's mean change above its spread) and for the APL16 bands (no wiring "
                 "leaves a band its base keeps), the spreads over E175's family's eight wirings at the pulse"),
         why=("E175's functions with their wirings argument, which its rulings provide for this; the level is "
              "E175's, fixed before any of E175's reads")),
    dict(id='improves_reference',
         point=("'improves megamat at the flies' pulse (E139's class)': E139's class reads a setting against the "
                "unrefitted family"),
         chosen=("E136's classify as E139 reads it (megamat's stage error lower by more than 2 standard errors on T "
                 "against the held-out half, no stage worse than its spread, the guard on every view) of the arm "
                 "against its own base at the pulse; against the family at the pulse beside"),
         why=("at the family's calyx at 1000 the family as reference would credit accommodation with the calyx's own "
              "fall; at the family the two readings are one")),
    dict(id='step2_point',
         point="'the passing point at the additive term 1000' where several points, or none, pass there",
         chosen=("once every step-1 class is read: among the points that pass at the family's calyx at 1000, the one "
                 "with the lowest megamat stage error at the pulse on T against the held-out half; where none passes "
                 "there but one passes at the family, the same rule there, and that (k, tau) is read at the family's "
                 "calyx at 1000"),
         why=("strength by odor alone chooses (the main goal); step 2's eight wirings and held-out panels then test "
              "the choice")),
    dict(id='kckc_zero',
         point="'KC-KC at zero' at the family's calyx at 1000 is not a point of E136's A1",
         chosen=("E136's A1 at the base's coordinates with the KC-KC factor 0 (its kckc log factor at -inf, which "
                 "E136's hold_at applies as the factor 0 on the wiring's own KC-KC scale, as A4's kckc_fixed 0 is "
                 "applied), both rates held again"),
         why="A1 has no fixed KC-KC; the factor 0 is A4's form (E110's) on A1's model"),
    dict(id='step2_reads',
         point="step 2's 96 reads",
         chosen=("the two arms on megamat, validation2's baseline input, the mixtures and the APL16 input at their "
                 "pulses on the eight wirings (64), their megamat twins at the 0.5 s pulse (16), and the fitted model "
                 "on validation2 and the mixtures at their pulses where E175's part P has not read it (16); the x1 "
                 "arm's T reads on megamat and the APL16 input are step 1's and are not made again"),
         why=("the entry's count; 'beside the fitted model's x3.24' needs its held-out panels at the pulse, which "
              "E175 reads only under its part P's rule; its megamat and APL16 reads at the pulse are E175's")),
    dict(id='stands_in',
         point="'within 0.020 of the fitted model's' and 'its spread' in step 2's gate",
         chosen=("read for a cost, as E175's rulings read 'free': the mean over T of the arm's megamat stage error at "
                 "the pulse minus the fitted model's not above 0.020; each held-out panel of E136's HOLDS_PANELS "
                 "(validation2, the control mixtures, the APL16 input on and off) by E136's compare on T against the "
                 "fitted model, its spread the SD over E175's family's eight wirings at the pulse where E175 has read "
                 "them, else over the fitted model's eight; either arm, KC-KC at x1 or at zero, gives (c)"),
         why=("an arm below the fitted model's has not failed to stand in; the family's spread is the classes' "
              "convention, and E175 reads the family's held-out panels only under its part P's rule")),
    dict(id='outcomes',
         point="the outcomes are not ordered, and (z) reads 'a hold fails'",
         chosen=OUTCOME_RULE,
         why=("the entry's text; E175's rulings read a failed hold more narrowly for E175 (the arm's class only), "
              "which a planner may take over here")),
    dict(id='twins',
         point="step 2's 'megamat's 0.5 s twins'",
         chosen=("megamat at the 0.5 s pulse, held exactly at megamat's operating point at 0.5 s, the stages as E134 "
                 "reads them (the whole 0.5 s; the onset window beside); a description beside step 2's class "
                 "(the entry's expectation: within 0.010 of the base's at 0.5 s), against E139's F_inhadd1000 read"),
         why="E175's part I reads the 0.5 s pulse so; E134's reading is that of every 0.5 s twin"),
    dict(id='apl_effect_pulses',
         point="the APL-effect statistics 'computed at both pulses'",
         chosen=("every APL16 read at the 2 s pulse (raw counts, E139's apl_effect_parts), gating nothing; E176 "
                 "reads megamat only at the 0.5 s pulse, so the APL effect at 0.5 s is the bases' of record (E90's, "
                 "E139's)"),
         why="the APL effect is defined on the APL16 panel"),
)

# ---------------------------------------------------------------------------
# paths


def out_dir() -> Path:
    """<shared>/results/E176_threshold_accommodation/ (created)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E176_threshold_accommodation/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E176_threshold_accommodation/[<part>/] (created)."""
    d = H.outputs_dir(EXPERIMENT) / part if part else H.outputs_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs(archive: bool = True) -> List[Path]:
    """Where the reads' runs are written and found: outputs/.../read/, then (with `archive`) the archive's read/."""
    return [local_dir('read')] + ([archive_dir() / 'read'] if archive else [])


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def mem_available_gb() -> float:
    """The host's available memory now (GB, /proc/meminfo's MemAvailable; inf where it cannot be read)."""
    try:
        for line in Path('/proc/meminfo').read_text().splitlines():
            if line.startswith('MemAvailable:'):
                return float(line.split()[1]) / 1024 ** 2
    except OSError:
        pass
    return float('inf')


# a simulation is not started with less available memory than this (GB; atlas is shared with meshing jobs)
MIN_AVAILABLE_GB = 8.0


def check_memory(min_gb: float = MIN_AVAILABLE_GB) -> None:
    """MemoryError where the host's available memory is under `min_gb` (before a simulation)."""
    a = mem_available_gb()
    if a < float(min_gb):
        raise MemoryError(f'{a:.1f} GB available, under {min_gb} GB: stopped before the next simulation')


# ---------------------------------------------------------------------------
# the ladder


def ladder_simulator(extra_kws: Optional[Mapping[str, float]] = None):
    """E82's B1_C2 point as a fixed-parameter simulator at the 2 s pulse (E175's `identity_e90` build: E83's
    `build_simulator` on the real wiring with E82's breadth at 2 s, whose sha256 must be the point's), with
    `extra_kws` beside the pulse's timing in its build (as E136's `hold_at` passes an arm's kwargs; none for the
    ladder). Returns (simulate, b5, info) with b5 E90's `b5_spec()` (its 'params' and 'params_off') and info E83's."""
    from experiments import E80_pulse as E80P
    from experiments import E82_protocol_runs as E82R
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E90_model_stages as E90
    b = E90.b5_spec()
    spec = b['spec']
    if float(spec['pulse']) != LADDER_PULSE or E80P.timing_kws(LADDER_PULSE) != P.timing_kws(LADDER_PULSE):
        raise RuntimeError(f"E82's {LADDER_POINT} pulse {spec['pulse']} is not the ladder's {LADDER_PULSE}")
    m = E82R.model_parts('C2')
    if m['kc']:
        raise RuntimeError(f"E82's C2 has KC spiking kwargs {m['kc']}: the ladder's family has none")
    breadth = E82R.point_breadth(spec, m)
    if E80P._sha(breadth.to_numpy()) != b['rec']['breadth_sha256']:
        raise RuntimeError(f"the breadth at {LADDER_PULSE} s is not E82's {LADDER_POINT}'s")
    sim, info = E83.build_simulator(LADDER_WIRING, breadth=breadth, params=dict(b['params']),
                                    extra_kws=dict(P.timing_kws(LADDER_PULSE), **dict(extra_kws or {})))
    return sim, b, info


def ladder_row(sim, params: Mapping[str, float], k: Optional[float], tau: Optional[float],
               condition: str = 'off') -> Tuple[dict, pd.DataFrame, pd.DataFrame]:
    """One simulation of the ladder at (k, tau) (k None: the option unset): E175's `spike_summary` of its spike counts,
    responses and spike times at the 2 s pulse (the largest count, the late share, the rate), with the seconds.
    Returns (row, responses, spike counts)."""
    check_memory()
    t0 = time.time()
    kws = {} if k is None else dict(kc_spiking=accom_kws(k, tau))
    r, s, sp = sim(dict(params), spike_times=True, **kws)
    row = dict(condition=condition, option='unset' if k is None else 'set', k=np.nan if k is None else float(k),
               tau=np.nan if tau is None else float(tau), **P.spike_summary(s, r, sp, LADDER_PULSE),
               seconds=round(time.time() - t0, 1), time=P._now())
    del sp
    return row, r, s


def _tau_rows(rows: pd.DataFrame) -> pd.DataFrame:
    """One time constant's rows with k set, by k ascending (the last row of a k repeated)."""
    x = rows[rows['option'] == 'set'] if 'option' in rows else rows
    return x.drop_duplicates('k', keep='last').sort_values('k').reset_index(drop=True)


def named_k(rows: pd.DataFrame, level: float) -> Optional[float]:
    """The smallest k among the ladder's rows of one time constant whose largest count is at most `level`, with every
    larger k's at most `level` too (None if none is)."""
    x = _tau_rows(rows)
    named = None
    for k, c in zip(x['k'].to_numpy(dtype=float)[::-1], x['max_count'].to_numpy(dtype=float)[::-1]):
        if c > level:
            break
        named = float(k)
    return named


def bracket(rows: pd.DataFrame, level: float) -> Optional[Tuple[float, float]]:
    """The two consecutive k of the rows (one time constant) between which the largest count first falls to `level`
    and stays there: (the largest k above `level`, the smallest k at or under it above that); None if not bracketed."""
    named = named_k(rows, level)
    if named is None:
        return None
    ks = _tau_rows(rows)['k'].to_numpy(dtype=float)
    below = ks[ks < named]
    if not len(below):
        return None
    return float(below.max()), named


def _ladder_done(x: pd.DataFrame, level_t: float) -> bool:
    """The grid's stop: the last two k > 0 at or under the tenth's level."""
    x = _tau_rows(x)
    x = x[x['k'] > 0]
    return len(x) >= 2 and bool((x['max_count'].to_numpy(dtype=float)[-2:] <= level_t).all())


def part_ladder(log=print) -> dict:
    """The ladder (no fly value): the option unset and k = 0 at every time constant (which must equal E82's saved
    B1_C2 counts), the grid ascending until the largest count is at most a tenth of k = 0's, then N_BISECT geometric
    bisections around each target; ladder.csv (every simulation), ladder.json (per time constant the named values,
    the identities, the point and the provenance)."""
    from experiments import E134_population_baseline as B
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    if not has_option():
        raise RuntimeError(f'the installed olfsysm has no threshold accommodation (needs {OLFSYSM_COMMIT} or later)')
    t0 = time.time()
    csv = out_dir() / 'ladder.csv'
    sim, b, info = ladder_simulator()
    off = dict(b['params_off'])
    saved, _, saved_files = P.load_e82_point(LADDER_POINT)
    rows: List[dict] = []

    def keep(row: dict) -> dict:
        rows.append(row)
        P._put(csv, lambda q: pd.DataFrame(rows).to_csv(q, index=False))
        log(f"E176 ladder {row['condition']} k {row['k']:.6g} tau {row['tau']:.6g}: largest count {row['max_count']}, "
            f"late share {row['late_share']:.4f}, rate {row['rate']:.4f} ({row['seconds']:.0f} s, "
            f"{mem_available_gb():.1f} GB available)")
        return row

    row, r0, s0 = ladder_row(sim, off, None, None)
    ident = dict(unset_vs_e82_counts=B._differ(R._abbrev(s0), R._abbrev(saved['off'][1])),
                 unset_vs_e82_responses=B._differ(R._abbrev(r0), R._abbrev(saved['off'][0])))
    keep(dict(row, differ_from_unset=0, differ_from_e82=ident['unset_vs_e82_counts']))
    if ident['unset_vs_e82_counts'] or ident['unset_vs_e82_responses']:
        raise RuntimeError(f"the ladder's simulator with the option unset is not E82's {LADDER_POINT}: {ident}")
    k0_max = int(row['max_count'])
    levels = {t: TARGETS[t] * k0_max for t in TARGETS}
    named: Dict[str, dict] = {}
    for tau in TAUS:
        for k in LADDER_GRID:
            row, _, s = ladder_row(sim, off, k, tau)
            if k == 0.0:
                d = B._differ(R._abbrev(s), R._abbrev(s0))
                row['differ_from_unset'] = d
                ident[f'k0_tau{tau:g}_vs_unset_counts'] = d
                if d:
                    keep(row)
                    raise RuntimeError(f'k = 0 at tau {tau:g} differs from the option unset in {d} counts')
            keep(dict(row))
            del s
            if k > 0.0 and _ladder_done(pd.DataFrame([r for r in rows if r['tau'] == tau]), levels['t']):
                break
        for t, level in levels.items():
            for _ in range(N_BISECT):
                br = bracket(pd.DataFrame([r for r in rows if r['tau'] == tau]), level)
                if br is None:
                    break
                lo, hi = br
                if lo <= 0.0:
                    break
                keep(ladder_row(sim, off, float(np.sqrt(lo * hi)), tau)[0])
        x = pd.DataFrame([r for r in rows if r['tau'] == tau])
        named[f'{tau:g}'] = {t: dict(k=named_k(x, level), level=level, bracket=bracket(x, level),
                                     words=TARGET_WORDS[t]) for t, level in levels.items()}
        for t, v in named[f'{tau:g}'].items():
            if v['k'] is not None:
                rr = _tau_rows(x).set_index('k').loc[v['k']]
                v.update(max_count=int(rr['max_count']), late_share=float(rr['late_share']), rate=float(rr['rate']))
        log(f"E176 ladder tau {tau:g}: named {named[f'{tau:g}']}")
    gc.collect()
    rec = dict(experiment=EXPERIMENT, part='ladder', script=SCRIPT, point=LADDER_POINT, wiring=LADDER_WIRING,
               pulse=LADDER_PULSE, timing=P.timing_kws(LADDER_PULSE), condition='APL off (E82\'s params_off)',
               params_off=off, params=dict(b['params']), grid=list(LADDER_GRID), n_bisect=N_BISECT,
               targets=dict(TARGETS), k0_max_count=k0_max, levels=levels, named=named, identities=ident,
               exact=bool(all(v == 0 for v in ident.values())), n_simulations=len(rows),
               e82_files=saved_files, input_sha256=frame_sha256(info['orn']), model_kws=info['kws'],
               csv='ladder.csv', csv_sha256=P._sha256_file(csv), seconds=round(time.time() - t0, 1),
               provenance=H.model_provenance(orn_deltas=info['orn']), host=P._host(), time=P._now(), **P._commits())
    P._write_json(out_dir() / 'ladder.json', rec)
    log(f"E176 ladder: {len(rows)} simulations, {time.time() - t0:.0f} s; ladder.json written")
    return rec


def has_option() -> bool:
    """Whether the installed olfsysm has threshold accommodation (cde8ac3 or later)."""
    import olfsysm as osm
    return hasattr(osm.ModelParams().kc, 'accom_k')


# ---------------------------------------------------------------------------
# the specs of the steps and the reads

# the fitted model (E175's arm), read by step 2 on FITTED_PANELS where E175 has not read it
FITTED_SPEC = Spec(FITTED, FITTED, None, None)


def ladder_points(ladder: Mapping) -> List[Tuple[float, float, str]]:
    """The six named (k, tau, target) of a ladder record (ladder.json, or the lock's 'ladder'), in TAUS' order, 'h'
    then 't'; RuntimeError where one is not named."""
    named = ladder['named']
    out = []
    for tau in TAUS:
        for t in TARGETS:
            v = (named.get(f'{tau:g}') or {}).get(t) or {}
            if v.get('k') is None:
                raise RuntimeError(f"the ladder names no k at tau {tau:g} at which the largest count {TARGET_WORDS[t]}")
            out.append((float(v['k']), float(tau), t))
    return out


def step1_specs(lock: Mapping) -> List[Spec]:
    """Step 1's twelve arms: each named point of the lock's ladder at each of STEP1_BASES, in the points' order."""
    return [make_spec(b, k, tau, t) for k, tau, t in ladder_points(lock['ladder']) for b in STEP1_BASES]


def step2_specs(point: Tuple[float, float, str]) -> List[Spec]:
    """Step 2's arms for the passing point: STEP2_BASE with KC-KC at x1 and at zero at the flies' pulses, then their
    megamat twins at TWIN_PULSE."""
    k, tau, t = point
    return ([make_spec(STEP2_BASE, k, tau, t, kc) for kc in STEP2_KCKC]
            + [make_spec(STEP2_BASE, k, tau, t, kc, TWIN_PULSE) for kc in STEP2_KCKC])


def spec_record(s: Spec) -> dict:
    """A spec as the lock and the score record it."""
    return dict(name=s.name, base=s.base, k=s.k, tau=s.tau, target=s.target, kckc=s.kckc, pulse=s.pulse,
                kws=s.kwargs(), point=point_name(s.tau, s.target) if s.k is not None else None)


def planned_reads(step: str, lock: Mapping, point: Optional[Tuple[float, float, str]] = None,
                  fitted_done: Sequence[str] = ()) -> List[Tuple[Spec, 'P.ReadPt']]:
    """A step's reads in a forward lane's order. Step 1: per point, per base, per panel (STEP1_PANELS), T's wirings
    (96). Step 2 (`point`): the two arms on STEP2_PANELS, T's wirings first, then S's, their megamat twins on the
    eight wirings, and the fitted model on FITTED_PANELS where E175 has not read it (`fitted_done`: those tags)."""
    from experiments import E136_stage_population_fit as F
    pts: List[Tuple[Spec, P.ReadPt]] = []
    if step == '1':
        for s in step1_specs(lock):
            for p in STEP1_PANELS:
                pts += [(s, P.ReadPt(s.name, p, w)) for w in F.T_WIRINGS]
        return pts
    if step != '2':
        raise ValueError(f'{step=}')
    if point is None:
        raise ValueError('step 2 needs its point')
    specs = step2_specs(point)
    at, twins = specs[:len(STEP2_KCKC)], specs[len(STEP2_KCKC):]
    for group in (F.T_WIRINGS, F.S_WIRINGS):
        for s in at:
            for p in STEP2_PANELS:
                pts += [(s, P.ReadPt(s.name, p, w)) for w in group]
    for s in twins:
        pts += [(s, P.ReadPt(s.name, 'megamat', w)) for w in F.WIRINGS]
    done = set(fitted_done)
    for p in FITTED_PANELS:
        pts += [(FITTED_SPEC, P.ReadPt(FITTED, p, w)) for w in F.WIRINGS
                if P.read_tag(P.ReadPt(FITTED, p, w)) not in done]
    return pts


def twin_kws(spec: Spec) -> dict:
    """E175's `simulate_read` kwargs for a spec's pulse: none at the flies' pulses; for a twin TWIN_PULSE with the
    onset window and no record, so that its stages are E134's reading of the whole 0.5 s (as E175's part I)."""
    if spec.pulse is None:
        return {}
    return dict(pulse=float(spec.pulse), windows={'onset': P.E173_WINDOWS['onset']}, record={})


def read(spec: Spec, pt: 'P.ReadPt', lane: str, ctx: 'P.Ctx', z: Mapping[str, float], reclaim: bool = False,
         done: Optional[set] = None, log=print) -> Optional[dict]:
    """One read, claimed by mkdir of <ctx.root>/claims/<tag>/ as E175's (None if done or claimed elsewhere; released
    on failure): E175's `simulate_read` of the spec's arm at its pulse (a twin at TWIN_PULSE with E134's reading),
    then E175's `save_read`."""
    from experiments import E134_population_baseline as B
    tag = P.read_tag(pt)
    if pt.arm != spec.name:
        raise ValueError(f'{pt} is not a read of {spec.name}')
    if done is not None and tag in done:
        return None
    if not B.claim(tag, lane, reclaim, root=ctx.root):
        log(f'{ctx.label} {tag}: claimed by another process, skipped')
        return None
    try:
        check_memory()
        arm = spec.arm()
        rr = P.simulate_read(arm, pt.panel, pt.wiring, z, label=f'{ctx.label} {tag}', **twin_kws(spec))
        row = P.save_read(pt, arm, z, rr, lane, ctx)
        log(f"{ctx.label} read {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, hold "
            f"{row['hold_n_sims']} simulations, {P._now()}")
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=ctx.root)
        raise


def reads_table(root: Optional[Path] = None) -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv in `root` (default out_dir()), the last row per tag."""
    return P.reads_table(out_dir() if root is None else root)


# ---------------------------------------------------------------------------
# the lock

NAMED_RULE = OPEN_POINTS[0]['chosen']


def _olfsysm_build() -> dict:
    from pyolfsysm.mb_model import olfsysm_build_info
    bi = olfsysm_build_info()
    return {k: bi.get(k) for k in ('git_hash', 'git_dirty', 'cpp_dirty', 'source_sha256', 'build_host')}


def lock_contents(log=print) -> dict:
    """The lock: the ladder's named values per time constant with its files' sha256, the definitions (E175's runner,
    its lock and rulings, the bases' coordinates, the pulses, the windows, the hold), the arms, the read list of steps
    1 and 2, the classes, the gates and the outcomes, the inputs' sha256, olfsysm's commit and build, OPEN_POINTS;
    'sha256' of its contents by E168's rule (E175's `_lock_sha`). Needs the ladder (ladder.json, exact)."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    lad = P._read_json(out_dir() / 'ladder.json')
    if not lad:
        raise RuntimeError('the ladder is not run (ladder.json): the lock names its values from it')
    if not lad.get('exact'):
        raise RuntimeError(f"the ladder's identities fail: {lad.get('identities')}")
    points = ladder_points(lad)
    lock175 = P.require_lock()
    rul175 = P.require_rulings(lock175)
    level = int(lock175['classes']['bounds_the_late_firing']['level'])
    build = _olfsysm_build()
    if not str(build.get('git_hash') or '').startswith(OLFSYSM_COMMIT) and not has_option():
        raise RuntimeError(f'olfsysm {build.get("git_hash")} has no threshold accommodation')
    s1 = step1_specs(dict(ladder=lad))
    s2_example = planned_reads('2', dict(ladder=lad), points[0])
    ladder_files = {n: P._file_entry(out_dir() / n) for n in ('ladder.json', 'ladder.csv')}
    rec = dict(
        experiment=EXPERIMENT, part='lock', script=SCRIPT, entry=ENTRY, canonical_name=CANONICAL_NAME,
        commits=P._commits(), olfsysm=dict(commit=OLFSYSM_COMMIT, build=build),
        option=dict(kwargs=list(ACCOM_KEYS), text=OPTION_TEXT),
        ladder=dict(point=LADDER_POINT, wiring=LADDER_WIRING, pulse=LADDER_PULSE,
                    condition="APL off at E82's B1_C2 params_off, at fixed parameters (no hold)",
                    params_off=lad['params_off'], grid=list(LADDER_GRID), n_bisect=N_BISECT, targets=dict(TARGETS),
                    rule=NAMED_RULE, k0_max_count=lad['k0_max_count'], levels=lad['levels'], named=lad['named'],
                    identities=lad['identities'], exact=lad['exact'], n_simulations=lad['n_simulations'],
                    late_after=P.LATE_AFTER, files=ladder_files, host=lad.get('host'), time=lad.get('time'),
                    queue_commit=lad.get('queue_commit'), queue_dirty=lad.get('queue_dirty')),
        points=[dict(name=point_name(tau, t), k=k, tau=tau, target=t, words=TARGET_WORDS[t]) for k, tau, t in points],
        runner=dict(script=P.SCRIPT, lock_sha256=lock175['sha256'], rulings_sha256=rul175['sha256'],
                    pulses=dict(P.PULSES), tail=P.TAIL,
                    windows={p: dict(zip(('windows', 'record'), P.windows_for(p))) for p in STEP2_PANELS},
                    bases={b: dict(z=lock175['bases'][b]['z'], description=P.BASES[b].description)
                           for b in (*STEP1_BASES, FITTED)},
                    hold=lock175['hold'],
                    twin=dict(pulse=TWIN_PULSE, windows={'onset': list(P.E173_WINDOWS['onset'])},
                              reading="E134's: the stages over the whole 0.5 s, the onset window beside")),
        step1=dict(text=("k's two values by time constants of 50, 150 and 500 ms, at the family and at the family's "
                         "calyx at 1000, megamat at 3 s and the APL16 input at 2 s, T's wirings, both rates held"),
                   bases=list(STEP1_BASES), panels=list(STEP1_PANELS), wirings=list(F.T_WIRINGS),
                   arms=[spec_record(s) for s in s1], n_reads=len(planned_reads('1', dict(ladder=lad))),
                   order="per point (TAUS' order, 'h' then 't'), per base, per panel (apl16, megamat), T's wirings",
                   tag='<arm>_<panel>_<wiring>', claims=f'results/{EXPERIMENT}/claims/<tag>/claim.json'),
        step2=dict(text=("on a pass, eight wirings: the passing point at the additive term 1000 with KC-KC at x1 and "
                         "at zero, beside the fitted model's x3.24, on megamat, validation2's baseline input, the "
                         "mixtures and the APL16 input at their pulses, with megamat's 0.5 s twins"),
                   base=STEP2_BASE, kckc=dict(x1="the base's own KC-KC scale", x0='KC-KC at zero (OPEN_POINTS kckc_zero)'),
                   panels=list(STEP2_PANELS), wirings=list(F.WIRINGS), twin_pulse=TWIN_PULSE,
                   fitted_panels=list(FITTED_PANELS), point_rule=OPEN_POINTS[5]['chosen'],
                   n_reads=len(s2_example), reads_rule=OPEN_POINTS[7]['chosen']),
        classes=dict(
            bounds_the_late_firing=dict(text=("with APL off at the 2 s pulse, the share of spikes later than 0.5 s is "
                                              "under half its base's, and the largest count is under the level"),
                                        factor=P.LATE_SHARE_FACTOR, level=level,
                                        level_source=f"E175's lock (sha256 {lock175['sha256']}), from its step 0",
                                        wirings=list(F.T_WIRINGS), min_wirings_beside=BOUND_MIN_WIRINGS_T,
                                        reading=OPEN_POINTS[3]['chosen']),
            free=dict(text=("megamat's stage error at the pulse within 0.020 of its base's, no stage worse by more "
                            "than its spread, and the bands kept at the 2 s pulse"), bar=P.FREE_BAR,
                      wirings=list(F.T_WIRINGS), wirings_apl16=list(F.T_WIRINGS),
                      spreads="the SD over E175's family's eight wirings at the pulse against the held-out half"),
            improves=dict(text="E139's class 'improves' at the flies' pulse", reference='the arm\'s base at the pulse',
                          beside='the family at the pulse', margin_se=F.IMPROVE_SE, wirings=list(F.T_WIRINGS),
                          half='held', measure='strength (E139\'s)', reading=OPEN_POINTS[4]['chosen']),
            passes="bounds the late firing and free, or improves",
            stands_in_for_the_rise=dict(text=GATE_STEP2, bar=STANDS_IN_BAR, wirings=list(F.T_WIRINGS),
                                        panels=['/'.join(k) for k in F.HOLDS_PANELS],
                                        reading=OPEN_POINTS[8]['chosen'])),
        gates=dict(step1=GATE_STEP1, step2=GATE_STEP2),
        outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE, realism=REALISM_TEXT, apl_effect=APL_EFFECT_TEXT,
        concentrations=dict(megamat='10^-3', apl16=H.APPROX_CONC_NOTE),
        inputs={p: frame_sha256(B.panel_input(p)) for p in F.READ_PANELS},
        rests_on={Path(f).name: P._file_entry(H.HERE / f) for f in CODE_FILES if f != SCRIPT},
        open_points=[dict(p) for p in OPEN_POINTS], host=P._host(), time=P._now())
    rec = json.loads(json.dumps(P._jsonable(rec), default=str))
    rec['sha256'] = P._lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any identity, read or score of this experiment already in results/ (the lock comes before them)."""
    found = []
    for pat in ('identity*', 'reads_*', 'score*', 'classes.json'):
        found += [str(p) for p in out_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E176_lock.json, the same bytes); refuses a different
    existing lock, or any identity, read or score before it. Then commit the copy."""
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
        raise PermissionError(f'identities, reads or scores exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    P._put(lock_path(), lambda q: q.write_text(txt))
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before the identities')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's ladder, arms, classes' numbers and open points are the lock's (ValueError otherwise)."""
    bad = []
    lad = lock.get('ladder') or {}
    if [float(x) for x in lad.get('grid') or []] != list(LADDER_GRID) or lad.get('n_bisect') != N_BISECT \
            or dict(lad.get('targets') or {}) != TARGETS:
        bad.append('the ladder')
    if [p.get('tau') for p in lock.get('points') or []] != [t for t in TAUS for _ in TARGETS]:
        bad.append('the time constants')
    try:
        if [a['name'] for a in (lock.get('step1') or {}).get('arms') or []] != [s.name for s in step1_specs(lock)]:
            bad.append('the arms')
    except (KeyError, RuntimeError):
        bad.append('the arms')
    c = lock.get('classes') or {}
    if ((c.get('bounds_the_late_firing') or {}).get('min_wirings_beside') != BOUND_MIN_WIRINGS_T
            or (c.get('bounds_the_late_firing') or {}).get('factor') != P.LATE_SHARE_FACTOR
            or (c.get('free') or {}).get('bar') != P.FREE_BAR
            or (c.get('stands_in_for_the_rise') or {}).get('bar') != STANDS_IN_BAR):
        bad.append('the classes')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its sha256
    its contents'; with `check` the code's constants the lock's. PermissionError before; ValueError for a changed
    constant or sha256."""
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
    if lock.get('sha256') != P._lock_sha(lock):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if check:
        check_lock_constants(lock)
    return lock


# ---------------------------------------------------------------------------
# the identities

# the code a read rests on: this script, E175's CODE_FILES (its script, the read path's modules and locks), E175's lock
# and rulings (the bases' coordinates, the level) and E80's pulse module (the timing); `code_state` hashes them with
# olfsysm's build, and the identities are made for each state of them
CODE_FILES: Tuple[str, ...] = ((SCRIPT,) + tuple(f for f in P.CODE_FILES if f != SCRIPT)
                               + ('experiments/E175_lock.json', 'experiments/E175_rulings.json',
                                  'experiments/E80_pulse.py'))
# the read path's k = 0 check: the first of T's wirings, the default time constant
IDENTITY_WIRING = 'P3'
IDENTITY_TAU = 0.15


def code_state() -> dict:
    """The state of the code a read runs (E175's `code_state` on CODE_FILES and olfsysm's build)."""
    return P.code_state(files=CODE_FILES)


def identity_paths(digest: str) -> Tuple[Path, Path]:
    """The identities of the code state `digest`: (identity_<its first 12 characters>.csv, .json)."""
    stem = f'identity_{str(digest)[:12]}'
    return out_dir() / f'{stem}.csv', out_dir() / f'{stem}.json'


def identity_off_e134(wiring: str, log=print) -> List[dict]:
    """(a) on one wiring: the family with the option off (`make_spec`'s spec, whose arm must be E175's) on the megamat
    input at the 0.5 s pulse through this path (E175's `simulate_read`, held at E134's saved run's own counts) against
    E134's held run: 0 differing counts and responses, the hold at factors 1, the stage matrices of E134's window and
    both pre-odor windows equal, the spike times adding up to the counts."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    spec = make_spec('family')
    if spec.arm() != P.ARM_BY_NAME['family'] or spec.kwargs():
        raise RuntimeError("E176's family with the option off is not E175's family arm")
    tag = B.tag_of(B.Point('megamat', 'held', wiring))
    saved = R.load_step3_run(tag, settled=False)
    targets = (P.n_responses(saved.conditions['off']['responses']), P.n_responses(saved.conditions['on']['responses']))
    check_memory()
    rr = P.simulate_read(spec.arm(), 'megamat', wiring, {}, pulse=P.IDENTITY_PULSE,
                         windows={'onset': P.E173_WINDOWS['onset']}, record={}, counts=targets,
                         label=f'E176 identity {wiring}')
    base = dict(check='off_e134_held', wiring=wiring, against=f'E134:step3:{tag}', seconds=rr['seconds'],
                peak_rss_gb=rr['peak_rss_gb'])
    h = rr['hold']
    rows = [dict(base, item='hold factors', value=f"{h['thr_factor']:.12g} / {h['apl_factor']:.12g}",
                 differ=int(h['thr_factor'] != 1.0) + int(h['apl_factor'] != 1.0))]
    for c in R.CONDITIONS:
        mine, sv = rr['out'][c], saved.conditions[c]
        for k in ('spike_counts', 'responses'):
            rows.append(dict(base, item=f'{c} {k}', differ=B._differ(R._abbrev(mine[k]), R._abbrev(sv[k]))))
        for s in R.STAGE_FILES:
            for x in ('win', 'pre', 'pre_settled'):
                k = f'{s}_{x}'
                ok = k in sv and P._frame_equal(R._abbrev(mine[k]), sv[k])
                rows.append(dict(base, item=f'{c} {k}', differ=0 if ok else 1))
        n = int(mine['spike_counts'].to_numpy(dtype=float).sum())
        rows.append(dict(base, item=f'{c} spike times', value=len(rr['spikes'][c]),
                         differ=int(len(rr['spikes'][c]) != n)))
    log(f"E176 identity (option off) E134 {wiring}: {sum(r['differ'] for r in rows)} differing ({rr['seconds']:.0f} s, "
        f"peak {rr['peak_rss_gb']} GB)")
    del rr
    gc.collect()
    return rows


def identity_ladder(log=print) -> List[dict]:
    """(a) E90's 2 s run (B5: E82's B1_C2 point) through the ladder's simulator with the option unset, APL on and off:
    0 differing counts and responses against E90's saved B5 and the spike times E82's; (b) k = 0 at every time
    constant of TAUS, APL on and off, equal to the option unset (counts and responses)."""
    from experiments import E134_population_baseline as B
    from experiments import E82_protocol_runs as E82R
    from kcq import stage_readings as R
    t0 = time.time()
    P.reset_peak_rss()
    sim, b, _ = ladder_simulator()
    saved = R.load_e90_run('real_pulse2', 'B5', settled=False)
    _, sp82, _ = P.load_e82_point(LADDER_POINT)
    rows = []
    for c, params in (('on', b['params']), ('off', b['params_off'])):
        check_memory()
        r0, s0, sp0 = sim(dict(params), spike_times=True)
        sv = saved.conditions[c]
        base = dict(check='off_e90_b5', wiring=LADDER_WIRING, against="E90:B5:real_pulse2 (E82's B1_C2)")
        rows.append(dict(base, item=f'{c} spike_counts',
                         differ=B._differ(R._abbrev(s0), R._abbrev(sv['spike_counts']))))
        rows.append(dict(base, item=f'{c} responses', differ=B._differ(R._abbrev(r0), R._abbrev(sv['responses']))))
        key = ['odor', 'kc', 'step']
        eq = E82R.spikes_equal(sp0.sort_values(key).reset_index(drop=True),
                               sp82[c].sort_values(key).reset_index(drop=True))
        rows.append(dict(base, item=f"{c} spike times, E82's", differ=0 if eq else 1))
        del sp0
        for tau in TAUS:
            check_memory()
            r, s = sim(dict(params), kc_spiking=accom_kws(0.0, tau))
            b0 = dict(check='k0_ladder', wiring=LADDER_WIRING, against='the option unset')
            rows.append(dict(b0, item=f'{c} tau {tau:g} spike_counts', differ=B._differ(R._abbrev(s), R._abbrev(s0))))
            rows.append(dict(b0, item=f'{c} tau {tau:g} responses', differ=B._differ(R._abbrev(r), R._abbrev(r0))))
    secs, peak = round(time.time() - t0, 1), round(P.peak_rss_gb(), 2)
    for r in rows:
        r.update(seconds=secs, peak_rss_gb=peak)
    log(f"E176 identity ladder: {sum(r['differ'] for r in rows)} differing ({secs:.0f} s, peak {peak} GB)")
    del sim
    gc.collect()
    return rows


# the rulings' edit 1: the lock's point at which the option is checked to act alike through both routes
ROUTES_POINT = 'a150h'


def identity_routes(lock: Mapping, log=print, simulator=None) -> List[dict]:
    """(c) The option acts, and alike through both routes (the rulings' edit 1): at the lock's point ROUTES_POINT, on
    the hemibrain's own wiring at E82's B1_C2 parameters, APL on and off, the ladder's simulator with the option set
    per simulation (`kc_spiking`) and the same build with the option in its build's kwargs (`ladder_simulator`'s
    `extra_kws`, as E136's `hold_at` passes an arm's kwargs): 0 differing counts and responses and the same spike times
    between the two, and the APL-off run's largest count and response rate the lock's ladder values of the point.
    `simulator` (default `ladder_simulator`) is called as simulator() and simulator(extra_kws=...)."""
    from experiments import E134_population_baseline as B
    from experiments import E82_protocol_runs as E82R
    from kcq import stage_readings as R
    simulator = ladder_simulator if simulator is None else simulator
    t0 = time.time()
    P.reset_peak_rss()
    pt = next(x for x in lock['points'] if x['name'] == ROUTES_POINT)
    k, tau = float(pt['k']), float(pt['tau'])
    named = lock['ladder']['named'][f'{tau:g}'][pt['target']]
    out: Dict[str, dict] = {}
    for route in ('per_simulation', 'build'):
        check_memory()
        sim, b, _ = simulator() if route == 'per_simulation' else simulator(extra_kws=accom_kws(k, tau))
        for c, params in (('on', b['params']), ('off', b['params_off'])):
            kws = dict(kc_spiking=accom_kws(k, tau)) if route == 'per_simulation' else {}
            r, s, sp = sim(dict(params), spike_times=True, **kws)
            out.setdefault(route, {})[c] = (r, s, sp)
        del sim
        gc.collect()
    base = dict(check='kpos_routes', wiring=LADDER_WIRING, against=f'the option per simulation, at {ROUTES_POINT}')
    rows = []
    key = ['odor', 'kc', 'step']
    for c in ('on', 'off'):
        (r1, s1, sp1), (r2, s2, sp2) = out['per_simulation'][c], out['build'][c]
        rows.append(dict(base, item=f'{c} spike_counts', differ=B._differ(R._abbrev(s2), R._abbrev(s1))))
        rows.append(dict(base, item=f'{c} responses', differ=B._differ(R._abbrev(r2), R._abbrev(r1))))
        eq = E82R.spikes_equal(sp2.sort_values(key).reset_index(drop=True), sp1.sort_values(key).reset_index(drop=True))
        rows.append(dict(base, item=f'{c} spike times', differ=0 if eq else 1))
    r, s, sp = out['per_simulation']['off']
    summ = P.spike_summary(s, r, sp, LADDER_PULSE)
    rows.append(dict(base, item=f"off largest count against the lock's {ROUTES_POINT}",
                     value=f"{summ['max_count']} / {named['max_count']}",
                     differ=int(int(summ['max_count']) != int(named['max_count']))))
    rows.append(dict(base, item=f"off response rate against the lock's {ROUTES_POINT}",
                     value=f"{summ['rate']:.17g} / {float(named['rate']):.17g}",
                     differ=int(not np.isclose(summ['rate'], float(named['rate']), rtol=1e-12, atol=0.0))))
    secs, peak = round(time.time() - t0, 1), round(P.peak_rss_gb(), 2)
    for x in rows:
        x.update(seconds=secs, peak_rss_gb=peak)
    log(f"E176 identity routes at {ROUTES_POINT}: {sum(x['differ'] for x in rows)} differing ({secs:.0f} s, peak "
        f"{peak} GB)")
    del out
    gc.collect()
    return rows


# the hold's parameters compared in the read path's k = 0 check (absolute; 'off_' with APL off), as E175's reads record
HOLD_PARAMS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                'wKCKC_scale')


def identity_k0_read(base: str, log=print) -> List[dict]:
    """(b) through the read path: the base at k = 0 (IDENTITY_TAU) at the APL16 input's pulse on IDENTITY_WIRING
    against E175's read of the base there: 0 differing counts and responses, the same spike times, and the hold's
    absolute parameters equal to those its run.json records (JSON keeps a float exactly, where the reads' CSV may not).
    A row with `differ` None where E175's read is not on hand."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    check = f'k0_read_{base}'
    tag175 = P.read_tag(P.ReadPt(base, 'apl16', IDENTITY_WIRING))
    run175 = P.load_read_run(tag175, windows=False)
    sp175 = P.load_spike_times(tag175)
    info = dict((run175.info or {}) if run175 is not None else {})
    base_row = dict(check=check, wiring=IDENTITY_WIRING, against=f'E175:{tag175}')
    if run175 is None or sp175 is None or not info.get('params') or not info.get('params_off'):
        return [dict(base_row, item=f"E175's read {tag175}", differ=None, value='not on hand')]
    spec = Spec(f'{base}-k0', base, 0.0, IDENTITY_TAU)
    check_memory()
    rr = P.simulate_read(spec.arm(), 'apl16', IDENTITY_WIRING, spec.z(P.require_lock()),
                         label=f'E176 identity k0 {base}')
    base_row.update(seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rows = []
    for c in R.CONDITIONS:
        mine, sv = rr['out'][c], run175.conditions[c]
        for k in ('spike_counts', 'responses'):
            rows.append(dict(base_row, item=f'{c} {k}', differ=B._differ(R._abbrev(mine[k]), R._abbrev(sv[k]))))
        key = ['odor', 'kc', 'step']
        from experiments import E82_protocol_runs as E82R
        eq = E82R.spikes_equal(rr['spikes'][c].sort_values(key).reset_index(drop=True),
                               sp175[c].sort_values(key).reset_index(drop=True))
        rows.append(dict(base_row, item=f'{c} spike times', differ=0 if eq else 1))
    for pre, ps, ref in (('', rr['hold']['params'], info['params']), ('off_', rr['hold']['params_off'],
                                                                       info['params_off'])):
        for k in HOLD_PARAMS:
            if k in ps or k in ref:
                a, b_ = float(ps.get(k, np.nan)), float(ref.get(k, np.nan))
                rows.append(dict(base_row, item=f'hold {pre}{k}', value=f'{a:.17g} / {b_:.17g}', differ=int(a != b_)))
    log(f"E176 identity k = 0 {base} {IDENTITY_WIRING}: {sum(r['differ'] for r in rows)} differing "
        f"({rr['seconds']:.0f} s, peak {rr['peak_rss_gb']} GB)")
    del rr
    gc.collect()
    return rows


def identity_summary(tab: pd.DataFrame, lock: Mapping) -> dict:
    """The identities' record of their rows: 'complete' where every check is read (none 'not on hand'), 'exact' where
    complete and every row has 0 differing, the failed rows, each check's seconds and peak memory."""
    from experiments import E136_stage_population_fit as F
    want = ({f'off_e134_held|{w}' for w in F.WIRINGS} | {f'off_e90_b5|{LADDER_WIRING}', f'k0_ladder|{LADDER_WIRING}',
                                                          f'kpos_routes|{LADDER_WIRING}'}
            | {f'k0_read_{b}|{IDENTITY_WIRING}' for b in STEP1_BASES})
    have = set(tab.check.astype(str) + '|' + tab.wiring.astype(str)) if len(tab) else set()
    d = pd.to_numeric(tab['differ'], errors='coerce') if len(tab) else pd.Series(dtype=float)
    complete = bool(want <= have and d.notna().all())
    return dict(lock_sha256=lock['sha256'], complete=complete, exact=bool(complete and (d == 0).all()),
                missing=sorted(want - have), not_on_hand=tab[d.isna()][['check', 'item']].to_dict('records')
                if len(tab) else [],
                failed=tab[d.fillna(0) != 0][['check', 'wiring', 'item']].to_dict('records') if len(tab) else [],
                timing=(tab.groupby(['check', 'wiring'])[['seconds', 'peak_rss_gb']].max().reset_index()
                        .to_dict('records') if len(tab) and 'seconds' in tab else []))


def part_identity(log=print) -> dict:
    """The identities under the committed lock, for the code as it stands (`code_state`): (a) the option off, E134's
    held megamat runs at 0.5 s on the eight wirings (`identity_off_e134`) and E90's 2 s run (`identity_ladder`), 0
    differing counts; (b) k = 0 equals its base, in the ladder's simulator at every time constant (`identity_ladder`)
    and through the read path at the APL16 input's pulse against E175's reads of both bases (`identity_k0_read`);
    (c) the option acts, alike through both routes (`identity_routes`, the rulings' edit 1).
    identity_<digest[:12]>.csv (written as the checks go) and .json (last). A record of this state under the lock that
    is complete and exact is returned without simulating; one that is not is kept under a dated name."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    if not has_option():
        raise RuntimeError(f'the installed olfsysm has no threshold accommodation (needs {OLFSYSM_COMMIT} or later)')
    lock = require_lock()
    t0 = time.time()
    state = code_state()
    cp, jp = identity_paths(state['digest'])
    old = P._read_json(jp)
    if (old.get('lock_sha256') == lock['sha256'] and (old.get('code_state') or {}).get('digest') == state['digest']
            and old.get('complete') and old.get('exact')):
        log(f'{jp.name}: the identities of this code state are complete and exact; not made again')
        return old
    stamp = time.strftime('%Y%m%d-%H%M%S')
    for p in (cp, jp):
        if p.exists():
            os.replace(p, p.with_name(f'{p.stem}_before_{stamp}{p.suffix}'))
    log(f"E176 identities: code state {state['digest'][:12]} (olfsysm build {state['olfsysm_source_sha256'][:12]}), "
        f'{P._now()}')
    rows: List[dict] = []
    extra = dict(lock_sha256=lock['sha256'], code_digest=state['digest'], host=P._host(),
                 **{k: v for k, v in P._commits().items() if k in ('queue_commit', 'pyolfsysm_commit')})

    def keep(new: List[dict]) -> None:
        rows.extend(dict(r, time=P._now(), **extra) for r in new)
        P._put(cp, lambda q: pd.DataFrame(rows).to_csv(q, index=False))

    for w in F.WIRINGS:
        keep(identity_off_e134(w, log))
    keep(identity_ladder(log))
    keep(identity_routes(lock, log))
    for b in STEP1_BASES:
        keep(identity_k0_read(b, log))
    if code_state()['digest'] != state['digest']:
        raise RuntimeError('the code changed while the identities were made: no record written (make them again)')
    tab = pd.DataFrame(rows)
    rec = dict(part='identity', script=SCRIPT, **identity_summary(tab, lock), code_state=state, csv=cp.name,
               csv_sha256=P._sha256_file(cp), seconds=round(time.time() - t0, 1),
               model=H.model_provenance(orn_deltas=B.panel_input('megamat')), host=P._host(), time=P._now(),
               **P._commits())
    P._write_json(jp, rec)
    log(f"E176 identities ({jp.name}): complete {rec['complete']}, exact {rec['exact']}"
        + (f"; failed {rec['failed']}" if rec['failed'] else '') + f' ({rec["seconds"]:.0f} s)')
    return rec


def identity_record(lock: Mapping, digest: str) -> dict:
    """The identities of the code state `digest` (identity_<digest[:12]>.json): that digest's record, under the lock's
    sha256 and complete (PermissionError otherwise), and exact (RuntimeError otherwise)."""
    _, jp = identity_paths(digest)
    rec = P._read_json(jp)
    if not rec:
        raise PermissionError(f'the identities are not made for the code state {str(digest)[:12]} ({jp.name} is '
                              'missing): --part identity')
    if (rec.get('code_state') or {}).get('digest') != digest:
        raise PermissionError(f'{jp.name} is the record of another code state')
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f'{jp.name} was made under another lock')
    if not rec.get('complete'):
        raise PermissionError(f'{jp.name}: the identities are not complete')
    if not rec.get('exact'):
        raise RuntimeError(f"{jp.name}: an identity fails for the code state {str(digest)[:12]}: {rec.get('failed')}")
    return rec


def require_identity(lock: Mapping, state: Optional[Mapping] = None) -> dict:
    """The identity record of the code as it stands (`code_state`, or `state`), complete and exact under the lock
    (`identity_record`). A lane refuses without it."""
    state = code_state() if state is None else state
    return identity_record(lock, str(state['digest']))


def require_identity_of_reads(lock: Mapping, reads: pd.DataFrame) -> dict:
    """The identity record of every code digest among the reads (their `code_digest`): PermissionError for a read
    without a digest or a digest without a complete record; a record that is not exact gives exact False (outcome
    (z)). Returns dict(exact, n_reads, digests)."""
    if not len(reads):
        return dict(exact=True, n_reads=0, digests={})
    d = (reads['code_digest'] if 'code_digest' in reads else pd.Series([None] * len(reads), index=reads.index))
    d = d.fillna('').astype(str)
    if (d == '').any():
        raise PermissionError(f"reads without a code digest: {reads.tag[d == ''].tolist()[:5]}")
    out = {}
    for g in sorted(set(d)):
        try:
            rec = identity_record(lock, g)
            ok = True
        except RuntimeError:
            rec, ok = P._read_json(identity_paths(g)[1]), False
        out[g] = dict(record=identity_paths(g)[1].name, host=rec.get('host'), time=rec.get('time'),
                      n_reads=int((d == g).sum()), exact=ok)
    return dict(exact=all(v['exact'] for v in out.values()), n_reads=int(len(reads)), digests=out)


# ---------------------------------------------------------------------------
# the rulings on OPEN_POINTS (a planner's, before step 1's reads)

RULINGS_COPY = H.HERE / 'experiments' / 'E176_rulings.json'
RULINGS_NAME = 'rulings.json'
# the ruling (notes/E176_rulings.md in the shared directory; planned by a Fable subagent, claude-fable-5-2, spawned
# from viki 2026-12-10 18:14), whose seven edits this code carries
RULINGS_NOTE = 'notes/E176_rulings.md'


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
    """Writes the planner's rulings record from `source` (its JSON, checked by `check_rulings` against the committed
    lock) to experiments/E176_rulings.json and results/.../rulings.json, the same bytes; a record of other contents is
    not rewritten. Then commit the copy: the lanes open with it."""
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
    """The planner's rulings on the lock's open points, which come before any read: experiments/E176_rulings.json,
    committed with no change, the same bytes as results/.../rulings.json, naming the lock's sha256 ('lock_sha256') and
    ruling on every one of OPEN_POINTS and on no other ('points': id -> the ruling), with the planner ('planner')
    (`check_rulings`). PermissionError otherwise. The lanes and the score call it."""
    from kcq import stage_readings as R
    copy = RULINGS_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f"{copy.name}: no rulings on the lock's open points yet (a planner rules before step 1's "
                              'reads)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / RULINGS_NAME if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    rec = json.loads(copy.read_text())
    check_rulings(rec, lock, copy.name)
    return dict(rec, sha256=P._sha256_file(copy))


# ---------------------------------------------------------------------------
# the lanes


def _import_read_path() -> None:
    """Imports the Python modules of CODE_FILES now (a module first imported later would be read from its file as it
    stands then)."""
    import importlib
    for f in CODE_FILES:
        if f.endswith('.py') and f != SCRIPT:
            importlib.import_module(f[:-len('.py')].replace('/', '.'))


def lane_code_state() -> dict:
    """The code state a lane runs: `code_state` read before and after the read path's modules are imported, which must
    agree (RuntimeError otherwise)."""
    before = code_state()
    _import_read_path()
    state = code_state()
    if state['digest'] != before['digest']:
        raise RuntimeError('the code changed as the lane started: start it again')
    return state


def step2_point(lock: Mapping) -> Optional[Tuple[float, float, str]]:
    """Step 2's point from the score's classes.json ('step2_point'), which must be one of the lock's named points; None
    before the score names one."""
    rec = P._read_json(out_dir() / 'classes.json').get('step2_point')
    if not rec:
        return None
    pt = (float(rec['k']), float(rec['tau']), str(rec['target']))
    if pt not in ladder_points(lock['ladder']):
        raise ValueError(f"classes.json's step 2 point {pt} is not one of the lock's")
    return pt


def fitted_read_by_e175() -> List[str]:
    """The tags of E175's reads of the fitted model on FITTED_PANELS (its part P's), which step 2 does not make again."""
    t = P.reads_table()
    if not len(t) or 'arm' not in t:
        return []
    x = t[(t.arm.astype(str) == FITTED) & t.panel.astype(str).isin(FITTED_PANELS)]
    return sorted(x.tag.astype(str))


def part_lane(step: str, lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = P.DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a step's reads (`planned_reads`; step 2's point from the score's classes.json), the list reversed with
    `reverse`, skipping what is done or claimed elsewhere; under the committed lock, the planner's rulings on its open
    points (`require_rulings`) and E175's lock, with the identity record of the code it runs (`require_identity` of `lane_code_state`); each read's row records its digest. After a
    read, once the memory passes `max_rss_gb`, the process exits with E175's EXIT_RESTART. Returns the number of reads
    made."""
    if not has_option():
        raise RuntimeError(f'the installed olfsysm has no threshold accommodation: pull olfsysm ({OLFSYSM_COMMIT} or '
                           'later) and reinstall it (pip install -e ../olfsysm), then --part identity')
    lock = require_lock()
    require_rulings(lock)
    lock175 = P.require_lock()
    state = lane_code_state()
    require_identity(lock, state)
    point = None
    if step == '2':
        point = step2_point(lock)
        if point is None:
            log('E176 step 2: the score names no passing point (classes.json step2_point); nothing to read')
            return 0
    ctx = P.Ctx(EXPERIMENT, SCRIPT, out_dir(), tuple(read_dirs()), str(lock['sha256']), label='E176',
                code_digest=state['digest'])
    pts = planned_reads(step, lock, point, fitted_read_by_e175() if step == '2' else ())
    n = 0
    for spec, pt in (pts[::-1] if reverse else pts):
        row = read(spec, pt, lane, ctx, spec.z(lock175), reclaim=reclaim, done=set(reads_table().tag), log=log)
        if row is None:
            continue
        n += 1
        if max_rss_gb and P.rss_gb() > float(max_rss_gb):
            log(f'E176 lane {lane}: memory {P.rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{P.EXIT_RESTART} to be restarted')
            sys.exit(P.EXIT_RESTART)
    log(f'E176 lane {lane} step {step}: {n} reads made, {P._now()}')
    return n


# ---------------------------------------------------------------------------
# the score


def stages_read(F) -> Tuple[str, ...]:
    """The stages the score reads, as E175's `stages_read` (E136's stage classes on the measure in force), its record
    written to this experiment's stage_classes.json; RuntimeError if a stage is not readable."""
    cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
    P._write_json(out_dir() / 'stage_classes.json', dict(measure=F.MEASURE, classes=cl, time=P._now(), host=P._host(),
                                                         **P._commits()))
    bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
    if bad:
        raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
    return tuple(F.LOSS_STAGES)


def variant_name(arm: str) -> str:
    """The name an E176 arm's reads are registered under with E136's score functions: 'E176:<arm>@record' (the stages
    as saved: the window of record at the flies' pulses, E134's reading at the 0.5 s pulse)."""
    return f'E176:{arm}@{P.RECORD}'


def parse_variant_name(name: str) -> str:
    s = str(name)
    if not s.startswith('E176:') or not s.endswith(f'@{P.RECORD}'):
        raise ValueError(f'{name!r} is not an E176 variant')
    return s[len('E176:'):-len(f'@{P.RECORD}')]


def load_variant_run(pt, claw_after: bool = False):
    """The run of a registered E176 variant's point for E136's score functions: the read of its arm on the point's
    panel and wiring as saved (E175's `load_read_run`, without the other windows); None if absent."""
    arm = parse_variant_name(pt.arm)
    return P.load_read_run(P.read_tag(P.ReadPt(arm, pt.panel, pt.wiring)), dirs=read_dirs(), windows=False)


def register(F, names: Sequence[str]) -> None:
    """Registers E176 arms (by arm name) with E136's score functions."""
    for n in names:
        F.register_variant(variant_name(n), load_variant_run)


def values_of(F, name: str, stages: Sequence[str], wirings: Sequence[str], views='measure', half: Optional[str] = 'held'):
    """A registered name's megamat values on `wirings` against a half of the flies (default the held-out half; 'fit'
    the fit half, the rulings' edit 4) (E136's `megamat_values` of its `score_megamat`; `views=None` every view, rule
    3's guard); None while a read is missing."""
    sc = F.score_megamat(name, stages, half, tuple(wirings), views=views)
    return None if sc is None else F.megamat_values(sc, stages, tuple(wirings))


def spreads_of(F, fam: Optional[Mapping[str, Mapping[str, float]]], keys: Sequence[str]) -> Dict[str, float]:
    """The SD over the wirings of each of `keys` in per-wiring values (E175's spreads; {} without values)."""
    return {k: F._sd(v[k] for v in fam.values()) for k in keys} if fam else {}


def improves_of(F, name: str, stages: Sequence[str], arm_v, ref_v, spreads, flags_arm, flags_ref, g_arm=None,
                g_ref=None, g_spreads=None) -> dict:
    """E139's class 'improves' of an arm against a reference at the pulse (OPEN_POINTS improves_reference, as the
    rulings make it precise): E136's `classify` with the reference in the family's place, on T against the held-out
    half, the guard on every view where given; no held-out panel enters (step 1 reads none). 'megamat_improves' is
    classify's 'improves' (megamat's own comparison) and 'reasons' its reasons for 'no class' (a band left that the
    reference keeps, reads missing); 'improves' is true only where megamat improves and there is no reason (the rulings'
    edit 2: as E139's class reads it, an arm that leaves a band its base keeps does not pass by 'improves')."""
    guard = None
    if g_arm and g_ref:
        guard = dict(mega={F.FAMILY: g_ref, name: g_arm}, panels={F.FAMILY: {}, name: {}}, spreads=dict(g_spreads or {}))
    c = F.classify(name, stages, {F.FAMILY: ref_v, name: arm_v}, {F.FAMILY: {}, name: {}}, dict(spreads),
                   {name: dict(flags_arm or {}), F.FAMILY: dict(flags_ref or {})}, {}, None, guard,
                   wirings=F.T_WIRINGS)
    mi = bool(c['improves'])
    return dict(improves=bool(mi and not c['reasons']), megamat_improves=mi, cls=c['cls'], megamat=c['megamat'],
                stage_worse=c['stage_worse'], guard_worse=c['guard_worse'], reasons=list(c['reasons']))


# the rulings' edit 3: the APL16 columns put beside each arm's classes (APL off at the 2 s pulse, and the hold's
# factors), and those whose equality with its base's on a wiring says that the option did not act
BESIDE_COLUMNS: Tuple[str, ...] = ('max_count_off', 'late_share_off', 'max_late_count_off', 'n_spikes_off', 'thr_factor',
                                   'apl_factor')
ACTED_COLUMNS: Tuple[str, ...] = ('n_spikes_on', 'n_spikes_off', 'thr_factor', 'apl_factor')


def _by_wiring(rows: Optional[pd.DataFrame], wirings: Sequence[str]) -> pd.DataFrame:
    if rows is None or not len(rows) or 'wiring' not in rows:
        return pd.DataFrame()
    x = rows.assign(wiring=rows.wiring.astype(str))
    return x[x.wiring.isin([str(w) for w in wirings])].drop_duplicates('wiring', keep='last').set_index('wiring')


def option_acted(arm_rows: pd.DataFrame, base_rows: pd.DataFrame, wirings: Sequence[str]) -> dict:
    """Whether the option acted (the rulings' edit 3): per wiring where both reads' rows are on hand, False where the
    arm's ACTED_COLUMNS (both conditions' spike totals and the hold's two factors) all equal its base's. 'acted' is
    False where any wiring did not act, None where no wiring could be compared."""
    a, b = _by_wiring(arm_rows, wirings), _by_wiring(base_rows, wirings)
    each = {}
    for w in [str(x) for x in wirings]:
        if w in a.index and w in b.index and all(c in a and c in b for c in ACTED_COLUMNS):
            each[w] = not all(float(a.at[w, c]) == float(b.at[w, c]) for c in ACTED_COLUMNS)
    return dict(by_wiring=each, not_acted=[w for w, v in each.items() if not v],
                acted=(all(each.values()) if each else None))


def bound_beside(arm_rows: pd.DataFrame, base_rows: pd.DataFrame, spec: Optional[Spec], lock: Mapping,
                 wirings: Sequence[str]) -> dict:
    """Step 1's record beside the classes (the rulings' edit 3; no class reads it): per wiring the arm's and its base's
    BESIDE_COLUMNS from their APL16 reads' rows, the hold's two factors as arm over base ('thr_ratio', 'apl_ratio')
    and whether the option acted there (`option_acted`); and the lock's ladder values of the arm's point."""
    a, b = _by_wiring(arm_rows, wirings), _by_wiring(base_rows, wirings)
    rows = {}
    for w in [str(x) for x in wirings]:
        r = {}
        for c in BESIDE_COLUMNS:
            r[f'arm_{c}'] = float(a.at[w, c]) if w in a.index and c in a else None
            r[f'base_{c}'] = float(b.at[w, c]) if w in b.index and c in b else None
        for f in ('thr', 'apl'):
            x, y = r[f'arm_{f}_factor'], r[f'base_{f}_factor']
            r[f'{f}_ratio'] = (x / y) if x is not None and y not in (None, 0.0) else None
        rows[w] = r
    acted = option_acted(arm_rows, base_rows, wirings)
    for w, v in acted['by_wiring'].items():
        rows[w]['option_acted'] = v
    ladder = None
    if spec is not None and spec.k is not None:
        ladder = dict((lock.get('ladder') or {}).get('named', {}).get(f'{spec.tau:g}', {}).get(spec.target) or {})
    return dict(wirings=rows, ladder=ladder, option_acted=acted['acted'], not_acted=acted['not_acted'])


def step1_point_classes(F, name: str, stages: Sequence[str], arm_v, base_v, fam_v, spreads: Mapping[str, float],
                        flags: Mapping[str, Mapping[str, str]], arm_rows: pd.DataFrame, base_rows: pd.DataFrame,
                        level: float, status: Tuple[str, List[str]], guard: Optional[Mapping] = None,
                        arm_v_fit=None, apl16_holds_met: bool = False) -> dict:
    """One step-1 arm's classes on T (OPEN_POINTS classes_on_t, improves_reference, as the rulings make them precise):
    'bounds_late' (E175's `bounds_late`, APL off at 2 s against its base's E175 reads, the level E175's), 'free'
    (E175's `is_free`, megamat and the APL16 bands on T), 'improves' (E139's class against its base at the pulse,
    `improves_of`; against the family beside), 'bounds_and_free' and 'passes' (bounds and free, or improves); the mean
    megamat stage error on T against the held-out half ('stage_t') and the fit half ('stage_t_fit', from `arm_v_fit`;
    the rulings' edit 4); or the status where a read is missing or a hold of its own fails ('no class: a hold fails',
    with, as a description, 'bounds_late' where only megamat's hold failed and the APL16 reads of the arm and its base
    are on hand with their holds met, `apl16_holds_met`). `flags`: 'arm', 'base', 'family' per wiring its APL16 read's
    realism flag; `guard`: 'arm', 'base', 'family' (values on every view) and 'spreads'. Near-ties: 'bounds the late
    firing' between the mean over T and the count of wirings; 'improves' between its base and the family, or between
    megamat's own comparison and the class."""
    T = tuple(F.T_WIRINGS)
    if status[0] != 'read':
        rec = dict(status=status[0], reads=status[1], passes=None, bounds_and_free=None, improves=None)
        if status[0] == P.HOLD_FAILS and apl16_holds_met and all(P.parse_tag(t).panel == 'megamat' for t in status[1]):
            bl = P.bounds_late(arm_rows, base_rows, level, wirings=T, min_wirings=BOUND_MIN_WIRINGS_T)
            if bl.get('status') == 'read':
                rec['bounds_late'] = dict(bl, description=True)
        return rec
    if not arm_v or not base_v or not spreads or not arm_v_fit:
        return dict(status=P.NOT_READ, reads=['the values at the pulse'], passes=None, bounds_and_free=None,
                    improves=None)
    g = guard or {}
    bl = P.bounds_late(arm_rows, base_rows, level, wirings=T, min_wirings=BOUND_MIN_WIRINGS_T)
    fr = P.is_free(arm_v, base_v, spreads, stages, flags.get('arm', {}), flags.get('base', {}), T, T)
    imp = improves_of(F, name, stages, arm_v, base_v, spreads, flags.get('arm'), flags.get('base'), g.get('arm'),
                      g.get('base'), g.get('spreads'))
    imp_f = (improves_of(F, name, stages, arm_v, fam_v, spreads, flags.get('arm'), flags.get('family'), g.get('arm'),
                         g.get('family'), g.get('spreads')) if fam_v else None)
    if bl.get('status') != 'read' or fr.get('status') != 'read':
        return dict(status=P.NOT_READ, reads=['the APL16 reads of the arm or its base'], bounds_late=bl, free=fr,
                    improves_record=imp, passes=None, bounds_and_free=None, improves=None)
    bf = bool(bl['bounds'] and fr['free'])
    near = []
    if bl.get('near_tie'):
        near.append(f"'bounds the late firing': {bl['bounds']} on the mean over T, {bl['n_wirings_bound']} of "
                    f"{bl['n_wirings']} wirings one by one")
    if imp_f is not None and imp_f['improves'] != imp['improves']:
        near.append(f"'improves': {imp['improves']} against its base, {imp_f['improves']} against the family")
    if imp['megamat_improves'] != imp['improves']:
        near.append(f"'improves': megamat's own comparison {imp['megamat_improves']}, the class {imp['improves']} "
                    f"({'; '.join(imp['reasons'])})")
    return dict(status='read', bounds_late=bl, free=fr, improves=imp['improves'],
                megamat_improves=imp['megamat_improves'], improves_record=imp, improves_vs_family=imp_f,
                bounds_and_free=bf, passes=bool(bf or imp['improves']),
                stage_t=float(np.mean([arm_v[w]['stage'] for w in T])),
                stage_t_fit=float(np.mean([arm_v_fit[w]['stage'] for w in T])),
                base_stage_t=float(np.mean([base_v[w]['stage'] for w in T])), near_ties=near)


def passing_point(classes: Mapping[str, Mapping], specs: Sequence[Spec]) -> Optional[dict]:
    """Step 2's point (OPEN_POINTS step2_point, as the rulings change it; edit 4): None while an arm of step 1 is 'not
    read' (an arm without a class for a failed hold neither passes nor blocks); among the points that pass at
    STEP2_BASE, the one with the lowest megamat stage error at the pulse on T against the fit half ('stage_t_fit',
    ties by name); else the same among those that pass at the family; None where none passes. Recorded: the candidates
    with both halves' values, 'lowest_held' (the lowest against the held-out half) and 'near_tie' where the choice is
    not it."""
    if not specs or any((classes.get(s.name) or {}).get('status') not in ('read', P.HOLD_FAILS) for s in specs):
        return None
    for base in (STEP2_BASE, *[b for b in STEP1_BASES if b != STEP2_BASE]):
        c = [s for s in specs if s.base == base and classes[s.name].get('status') == 'read'
             and classes[s.name].get('passes')]
        if c:
            best = min(c, key=lambda s: (classes[s.name]['stage_t_fit'], s.name))
            low = min(c, key=lambda s: (classes[s.name]['stage_t'], s.name))
            return dict(k=best.k, tau=best.tau, target=best.target, point=point_name(best.tau, best.target),
                        passed_at=base, arm=best.name, stage_t_fit=classes[best.name]['stage_t_fit'],
                        stage_t=classes[best.name]['stage_t'], lowest_held=low.name, near_tie=low.name != best.name,
                        candidates=[dict(arm=s.name, stage_t_fit=classes[s.name]['stage_t_fit'],
                                         stage_t=classes[s.name]['stage_t']) for s in sorted(c, key=lambda x: x.name)])
    return None


def stands_in(F, arm_v, fit_v, arm_panels, fit_panels, panel_spreads: Mapping[str, float],
              wirings: Optional[Sequence[str]] = None) -> dict:
    """Step 2's "stands in for the rise" for one arm (OPEN_POINTS stands_in): the mean over `wirings` (default T) of
    its megamat stage error at the pulse minus the fitted model's not above STANDS_IN_BAR, and no held-out panel of
    E136's HOLDS_PANELS worse than the fitted model's by more than its spread (E136's `compare`; a panel without both
    reads or a finite spread is missing, and the class is then 'not read')."""
    ws = tuple(F.T_WIRINGS if wirings is None else wirings)
    if not arm_v or not fit_v or any(w not in arm_v or w not in fit_v for w in ws):
        return dict(status=P.NOT_READ, reads=['the megamat values at the pulse'], stands=None)
    ch = float(np.mean([arm_v[w]['stage'] - fit_v[w]['stage'] for w in ws]))
    panels, worse, missing = {}, [], []
    for key in F.HOLDS_PANELS:
        k = '/'.join(key)
        sp = float(panel_spreads.get(k, np.nan))
        c = F.compare(dict((arm_panels or {}).get(key, {})), dict((fit_panels or {}).get(key, {})), sp, ws)
        panels[k] = c
        if not c.get('complete') or not np.isfinite(sp):
            missing.append(k)
        elif c.get('worse_than_spread'):
            worse.append(k)
    within = bool(ch <= STANDS_IN_BAR)
    return dict(status='read' if not missing else P.NOT_READ, change=ch, arm=float(np.mean([arm_v[w]['stage'] for w in ws])),
                fitted=float(np.mean([fit_v[w]['stage'] for w in ws])), within_bar=within, panels=panels,
                panel_worse=worse, panel_missing=missing,
                stands=(bool(within and not worse) if not missing else None))


def stands_other_spread(F, arm_v, fit_v, arm_panels, fit_panels, panel_spreads: Mapping[str, float],
                        spread_source: Mapping[str, str], e139_spreads: Mapping[str, float],
                        wirings: Optional[Sequence[str]] = None) -> Optional[dict]:
    """The rulings' edit 6: where a panel's spread is the fitted model's (`spread_source`), "stands in" read again
    with the family's spread of record at the 0.5 s pulse for those panels (E139's classes.json 'spreads',
    `e139_spreads`), beside; 'near_tie' where the class differs from `stands_in`'s. None where no panel's spread is the
    fitted model's."""
    keys = [k for k, v in spread_source.items() if v == 'the fitted model']
    if not keys:
        return None
    other = dict(panel_spreads, **{k: float(e139_spreads.get(k, np.nan)) for k in keys})
    a = stands_in(F, arm_v, fit_v, arm_panels, fit_panels, panel_spreads, wirings)
    b = stands_in(F, arm_v, fit_v, arm_panels, fit_panels, other, wirings)
    return dict(panels=keys, spreads={k: other[k] for k in keys}, status=b['status'], stands=b.get('stands'),
                panel_worse=b.get('panel_worse'),
                near_tie=bool(a.get('status') == 'read' and b.get('status') == 'read' and a['stands'] != b['stands']))


def e139_spreads() -> Dict[str, float]:
    """E139's spreads of record at the 0.5 s pulse (its classes.json 'spreads': the stages and the held-out panels'
    keys, the SD over the family's eight wirings); {} where it is not on hand."""
    d = P._read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
    return {k: float(v) for k, v in (d.get('spreads') or {}).items() if v is not None}


# the bases' APL16 rows at the 0.5 s pulse of record (E139's score_apl16.csv): per base its arm there and what it is
APL16_05_OF_RECORD: Dict[str, Tuple[str, str]] = {
    'family': ('family', "E136's reads of the unrefitted family (E90's part B, the wirings' own fits), as E139's "
                         "score_apl16.csv holds them"),
    'calyx1000': ('F_inhadd1000', "E102's runs at the additive term 1000, which took the breadth again at that rung, as "
                                  "E139's score_apl16.csv holds them"),
}
RISE_MIN = 0.010


def apl16_rows_05(base: str) -> pd.DataFrame:
    """A base's APL16 rows at the 0.5 s pulse of record (APL16_05_OF_RECORD; E139's score_apl16.csv), empty where
    not on hand."""
    p = H.results_dir('E139_normalization_ladder') / 'score_apl16.csv'
    if base not in APL16_05_OF_RECORD or not p.exists():
        return pd.DataFrame()
    d = pd.read_csv(p)
    return d[d.arm.astype(str) == APL16_05_OF_RECORD[base][0]].reset_index(drop=True)


def apl_effect_rise(arm_rows: pd.DataFrame, base2_rows: pd.DataFrame, base05_rows: pd.DataFrame,
                    wirings: Sequence[str]) -> dict:
    """The rulings' edit 6, a description: T's mean of the raw-count APL-effect loss (E67's 'raw_loss') of the arm at
    2 s, of its base at 2 s and of its base at 0.5 s of record where on hand; the base's rise (2 s minus 0.5 s) and,
    where it is RISE_MIN or more, the share of it that the arm takes back at 2 s ((base at 2 s - arm) / rise), 'most'
    where over a half."""
    def mean(x):
        y = _by_wiring(x, wirings)
        if not len(y) or 'raw_loss' not in y or any(str(w) not in y.index for w in wirings):
            return None
        return float(np.mean([float(y.at[str(w), 'raw_loss']) for w in wirings]))
    a, b2, b05 = mean(arm_rows), mean(base2_rows), mean(base05_rows)
    rec = dict(arm_2s=a, base_2s=b2, base_05s=b05, rise=None, share_taken_back=None, most=None)
    if b2 is not None and b05 is not None:
        rec['rise'] = b2 - b05
        if a is not None and rec['rise'] >= RISE_MIN:
            rec['share_taken_back'] = (b2 - a) / rec['rise']
            rec['most'] = bool(rec['share_taken_back'] > 0.5)
    return rec


RULED_OUTCOME_RULE = ("as the rulings read it (point outcomes): (z) where an identity record of a code state among the "
                      "reads is not exact, or where every arm of step 1 is without a class for a failed hold; a failed "
                      "hold of E176's own takes its arm's class ('no class: a hold fails'); no letter while one waits "
                      "(a failed hold among E175's reads that a class reads, or among E176's reads of the fitted model, "
                      "or an arm whose option did not act); else (a) and (b) over the arms with a class, (d) where "
                      "neither, 'bounds at a cost' or 'does not bound at the values read'; (c) over step 2's arms with "
                      "a class")


def outcome_letters(identity_exact: bool, step1: Mapping[str, Mapping], step2: Optional[Mapping[str, Mapping]],
                    waits: Sequence[str] = ()) -> dict:
    """The outcomes as the rulings read them (point outcomes; edit 5; RULED_OUTCOME_RULE): 'z' where `identity_exact`
    is false or every arm of step 1 has no class for a failed hold ('z_reason'); no letter (None) with 'letter_waits'
    where `waits` is not empty, or while an arm of step 1 is 'not read'; 'a' and 'b' over the arms with status 'read';
    with neither, 'd' with 'd_reading' ('bounds at a cost' where such an arm bounds the late firing, else 'does not
    bound at the values read'); 'c' over step 2's arms with status 'read', 'complete' once each is 'read' or without a
    class for a failed hold, 'c_outside_band' the arms that stand in and leave a band the fitted model keeps;
    'unclassed', the arms of step 1 without a class for a failed hold, with their reads."""
    rec = dict(letters=None, complete=False, a=None, b=None, c=None, z_reason=None, d_reading=None,
               letter_waits=list(waits), c_outside_band=[],
               unclassed={n: list(r.get('reads') or []) for n, r in step1.items() if r.get('status') == P.HOLD_FAILS})
    if not identity_exact:
        return dict(rec, letters=['z'], complete=True,
                    z_reason='the identity record of a code state among the reads is not exact')
    if step1 and all(r.get('status') == P.HOLD_FAILS for r in step1.values()):
        return dict(rec, letters=['z'], complete=True, z_reason='every arm of step 1 is without a class: a hold fails')
    if waits or not step1 or any(r.get('status') not in ('read', P.HOLD_FAILS) for r in step1.values()):
        return rec
    read = [r for r in step1.values() if r.get('status') == 'read']
    a = any(bool(r['bounds_and_free']) for r in read)
    b = any(bool(r['improves']) for r in read)
    if not (a or b):
        bounds = any(bool((r.get('bounds_late') or {}).get('bounds')) for r in read)
        return dict(rec, letters=['d'], complete=True, a=False, b=False,
                    d_reading='bounds at a cost' if bounds else 'does not bound at the values read')
    letters = [x for x, v in (('a', a), ('b', b)) if v]
    s2 = dict(step2 or {})
    if s2 and all(r.get('status') in ('read', P.HOLD_FAILS) for r in s2.values()):
        rd = {n: r for n, r in s2.items() if r.get('status') == 'read'}
        c = any(bool(r.get('stands')) for r in rd.values())
        return dict(rec, letters=letters + (['c'] if c else []), complete=True, a=a, b=b, c=c,
                    c_outside_band=sorted(n for n, r in rd.items() if r.get('stands') and r.get('leaves_band')))
    return dict(rec, letters=letters, a=a, b=b)


def _tags(*groups) -> List[str]:
    return [P.read_tag(P.ReadPt(a, p, w)) for a, p, ws in groups for w in ws]


def apl16_frame(F, name: str, arm: str, reads: pd.DataFrame) -> pd.DataFrame:
    """A registered name's APL16 rows (E136's `apl16_rows`: the APL-effect statistics, the bands, the largest counts)
    with the late shares of its reads' rows (`reads`, the arm's)."""
    r = F.apl16_rows(name)
    if not len(r):
        return r
    r = r.assign(arm=arm)
    x = reads[(reads.arm.astype(str) == arm) & (reads.panel.astype(str) == 'apl16')] if len(reads) and 'arm' in reads \
        else pd.DataFrame()
    for col in ('late_share_on', 'late_share_off', 'max_late_count_off', 'after_pulse_share_off'):
        if col in x:
            r[col] = r.wiring.map(dict(zip(x.wiring.astype(str), x[col])))
    return r


def _rows_of(reads: pd.DataFrame, arm: str, panel: str) -> pd.DataFrame:
    if not len(reads) or 'arm' not in reads:
        return pd.DataFrame()
    return reads[(reads.arm.astype(str) == arm) & (reads.panel.astype(str) == panel)]


def e175_adaptations_on_t(F, stages: Sequence[str], spreads: Mapping[str, float], reads175: pd.DataFrame,
                          level: float) -> Dict[str, dict]:
    """The rulings' edit 6, a description: E175's adaptation arms by E175's `bounds_late` and `is_free` on T's four
    wirings, from E175's reads (their class of record is E175's, on the eight), so that the three candidate bounds are
    given side by side on T."""
    T = tuple(F.T_WIRINGS)
    out = {}
    for a in P.ARMS:
        if not a.adaptation:
            continue
        v = values_of(F, P.variant_name(a.name), stages, T)
        bv = values_of(F, P.variant_name(a.base), stages, T)
        fa = F.realism_of(apl16_frame(F, P.variant_name(a.name), a.name, reads175))
        fb = F.realism_of(apl16_frame(F, P.variant_name(a.base), a.base, reads175))
        bl = P.bounds_late(_rows_of(reads175, a.name, 'apl16'), _rows_of(reads175, a.base, 'apl16'), level, T,
                           min_wirings=BOUND_MIN_WIRINGS_T)
        fr = (P.is_free(v, bv, spreads, stages, fa, fb, T, T) if v and bv and spreads
              else dict(status=P.NOT_READ))
        out[a.name] = dict(base=a.base, adaptation=a.adaptation, bounds_late=bl, free=fr,
                           description="E175's arm on T's four wirings; its class of record is E175's, on the eight")
    return out


def part_score(log=print) -> dict:
    """The score under the committed lock (and E175's) and the committed rulings' record (`require_rulings`), with the
    identity record of every code state among the reads (`require_identity_of_reads`, whose result (z) reads): every
    E176 arm registered with E136's score functions (`register`) beside E175's reads of the bases and the fitted model
    (E175's `register`), on strength by odor (E139's measure), against the held-out half (and the fit half for step 2's
    point). Step 1's classes per arm (`step1_point_classes`) with its record beside (`bound_beside`, `option_acted`,
    `apl_effect_rise`), the gate and step 2's point (`passing_point`); step 2's class per arm (`stands_in`, with
    `stands_other_spread`, its own flags and the bands it leaves) once its reads are on hand, its twins beside; E175's
    adaptation arms on T beside (`e175_adaptations_on_t`); the outcomes (`outcome_letters`, with the waits: failed
    holds among E175's reads that a class reads, among E176's reads of the fitted model, and arms whose option did not
    act); the APL-effect statistics of every APL16 read beside, gating nothing. classes.json, score_megamat.csv,
    score_apl16.csv, score_panels.csv, provenance_score.json."""
    from experiments import E139_normalization_ladder as E139
    from kcq import stage_readings as R
    t0 = time.time()
    lock = require_lock()
    rul = require_rulings(lock)
    lock175 = P.require_lock()
    level = float(lock['classes']['bounds_the_late_firing']['level'])
    reads = reads_table()
    reads175 = P.reads_table()
    ident = require_identity_of_reads(lock, reads)
    have = (set(reads.tag.astype(str)) if len(reads) else set()) | (set(reads175.tag.astype(str)) if len(reads175)
                                                                     else set())
    fh, fh175 = P.failed_holds(reads), P.failed_holds(reads175)
    bad176 = [t for t in P.failed_tags(fh) if P.parse_tag(t).arm != FITTED]
    bad_fitted176 = [t for t in P.failed_tags(fh) if P.parse_tag(t).arm == FITTED]
    bad175 = set(P.failed_tags(fh175))
    specs1 = step1_specs(lock)
    e175 = {b: P.variant_name(b) for b in (*STEP1_BASES, FITTED)}
    read175: set = set()
    near_ties: List[str] = []
    not_acted: List[str] = []
    with P.e136() as F:
        F.require_gate()
        stages = stages_read(F)
        T, W = tuple(F.T_WIRINGS), tuple(F.WIRINGS)
        register(F, [s.name for s in specs1] + [FITTED])
        P.register(F, list(e175.values()) + [P.variant_name(a.name) for a in P.ARMS if a.adaptation])
        mrows, arows, apl_parts = [], [], {}

        def keep_rows(label: str, v, wirings, panel: str = 'megamat', pulse: str = 'flies', half: str = 'held') -> None:
            if v:
                mrows.extend(dict(arm=label, panel=panel, pulse=pulse, half=half, wiring=w, **v[w]) for w in wirings)

        fam_w = values_of(F, e175['family'], stages, W)
        g_fam_w = values_of(F, e175['family'], stages, W, views=None)
        keep_rows('E175:family', fam_w, W)
        spreads = spreads_of(F, fam_w, ['stage', 'downstream', *stages])
        g_spreads = spreads_of(F, g_fam_w, ['stage', *stages])
        base_t = {b: values_of(F, e175[b], stages, T) for b in STEP1_BASES}
        g_base_t = {b: values_of(F, e175[b], stages, T, views=None) for b in STEP1_BASES}
        for b in STEP1_BASES:
            if b != 'family':
                keep_rows(f'E175:{b}', base_t[b], T)
        flags175, rows175 = {}, {}
        for b in STEP1_BASES:
            r = apl16_frame(F, e175[b], b, reads175)
            flags175[b], rows175[b] = F.realism_of(r), r
            if len(r):
                arows.append(r.assign(source='E175'))
        read175 |= set(_tags(*[(b, p, T) for b in STEP1_BASES for p in STEP1_PANELS], ('family', 'megamat', W)))
        classes1: Dict[str, dict] = {}
        for s in specs1:
            name = variant_name(s.name)
            arm_v = values_of(F, name, stages, T)
            arm_v_fit = values_of(F, name, stages, T, half='fit')
            keep_rows(s.name, arm_v, T)
            keep_rows(s.name, arm_v_fit, T, half='fit')
            r = apl16_frame(F, name, s.name, reads)
            if len(r):
                arows.append(r.assign(source='E176'))
            own = _tags((s.name, 'megamat', T), (s.name, 'apl16', T))
            st = P.class_status(own + _tags((s.base, 'megamat', T), (s.base, 'apl16', T), ('family', 'megamat', W)),
                                have, bad176)
            rows_a, rows_b = _rows_of(reads, s.name, 'apl16'), _rows_of(reads175, s.base, 'apl16')
            apl_tags = _tags((s.name, 'apl16', T), (s.base, 'apl16', T))
            apl_ok = all(t in have for t in apl_tags) and not (set(apl_tags) & (set(bad176) | bad175))
            guard = dict(arm=values_of(F, name, stages, T, views=None), base=g_base_t[s.base],
                         family=g_base_t['family'], spreads=g_spreads)
            cl = step1_point_classes(F, name, stages, arm_v, base_t[s.base], base_t['family'], spreads,
                                     dict(arm=F.realism_of(r), base=flags175.get(s.base, {}),
                                          family=flags175.get('family', {})),
                                     rows_a, rows_b, level, st, guard, arm_v_fit=arm_v_fit, apl16_holds_met=apl_ok)
            beside = bound_beside(rows_a, rows_b, s, lock, T)
            acted_m = option_acted(_rows_of(reads, s.name, 'megamat'), _rows_of(reads175, s.base, 'megamat'), T)
            acted = (None if beside['option_acted'] is None and acted_m['acted'] is None
                     else beside['option_acted'] is not False and acted_m['acted'] is not False)
            if acted is False:
                not_acted.append(s.name)
            rise = apl_effect_rise(r, rows175.get(s.base, pd.DataFrame()), apl16_rows_05(s.base), T)
            rise['base_05s_source'] = APL16_05_OF_RECORD[s.base][1]
            classes1[s.name] = dict(spec_record(s), **cl, beside=beside, option_acted=acted,
                                    option_acted_megamat=acted_m, apl_effect_rise=rise)
            near_ties += [f'{s.name}: {x}' for x in cl.get('near_ties') or []]
            runs = {w: F.load_read(F.ReadPoint(name, 'apl16', w, None)) for w in T}
            apl_parts[s.name] = {w: E139.apl_effect_parts(E139.run_outputs(x)) for w, x in runs.items()
                                 if x is not None}
        point = passing_point(classes1, specs1)
        if point and point.get('near_tie'):
            near_ties.append(f"step 2's point: {point['arm']} on the fit half, {point['lowest_held']} lowest against "
                             f"the held-out half")
        step1_read = all(c.get('status') in ('read', P.HOLD_FAILS) for c in classes1.values())
        classes2, twins, panel_rows = None, {}, []
        if point is not None:
            specs2 = step2_specs((point['k'], point['tau'], point['target']))
            register(F, [s.name for s in specs2 if s.name not in {x.name for x in specs1}])
            fit_t = values_of(F, e175['fitted'], stages, T)
            keep_rows('E175:fitted', fit_t, T)

            def panels_of(name: str) -> Tuple[Dict, pd.DataFrame]:
                p = F.score_panels(name)
                return (F.panel_values(p, name) if len(p) else {k: {} for k in F.SCORED_PANELS}), p

            pv_fit175, p1 = panels_of(e175['fitted'])
            pv_fit176, p2 = panels_of(variant_name(FITTED))
            pv_fam175, p3 = panels_of(e175['family'])
            panel_rows += [p for p in (p1, p2, p3) if len(p)]
            fit_panels, panel_spreads, spread_source = {}, {}, {}
            for key in F.SCORED_PANELS:
                k = '/'.join(key)
                a, b_ = pv_fit175.get(key, {}), pv_fit176.get(key, {})
                fit_panels[key] = a if len(a) == len(W) else b_
                fam = pv_fam175.get(key, {})
                if len(fam) == len(W):
                    panel_spreads[k], spread_source[k] = F._sd(fam.values()), "E175's family"
                    read175 |= set(_tags(('family', key[0], W)))
                elif len(fit_panels[key]) == len(W):
                    panel_spreads[k], spread_source[k] = F._sd(fit_panels[key].values()), 'the fitted model'
            read175 |= set(_tags((FITTED, 'megamat', T), (FITTED, 'apl16', W)))
            read175 |= {t for t in _tags(*[(FITTED, p, W) for p in FITTED_PANELS]) if t in set(reads175.tag.astype(str))
                        } if len(reads175) else set()
            flags_fit = F.realism_of(apl16_frame(F, e175['fitted'], FITTED, reads175))
            e139_sp = e139_spreads()
            classes2 = {}
            for s in specs2[:len(STEP2_KCKC)]:
                name = variant_name(s.name)
                arm_v = values_of(F, name, stages, W)
                keep_rows(s.name, arm_v, W)
                pv, p4 = panels_of(name)
                if len(p4):
                    panel_rows.append(p4)
                r = apl16_frame(F, name, s.name, reads)
                if len(r):
                    arows.append(r.assign(source='E176'))
                own_flags = F.realism_of(r)
                fit_tags = _tags(*[(FITTED, p, W) for p in FITTED_PANELS])
                st = P.class_status(_tags(*[(s.name, p, W) for p in STEP2_PANELS], (FITTED, 'megamat', T),
                                          (FITTED, 'apl16', W)) + fit_tags, have, bad176)
                if st[0] != 'read':
                    rec = dict(status=st[0], reads=st[1], stands=None)
                else:
                    rec = stands_in(F, arm_v, fit_t, pv, fit_panels, panel_spreads, T)
                    other = stands_other_spread(F, arm_v, fit_t, pv, fit_panels, panel_spreads, spread_source,
                                                e139_sp, T)
                    if other is not None:
                        rec['stands_other_spread'] = other
                        if other['near_tie']:
                            near_ties.append(f"{s.name}: 'stands in for the rise' {rec['stands']} with the fitted "
                                             f"model's spread, {other['stands']} with the family's of record at 0.5 s")
                rec.update(own_flags={w: own_flags.get(w, None) for w in W},
                           leaves_band=[w for w in W if own_flags.get(w) and not flags_fit.get(w)])
                classes2[s.name] = dict(spec_record(s), **rec, spread_source=spread_source)
            E139.register_variants(F, [P.BASES[STEP2_BASE].twin[1]])
            tw_base = values_of(F, P.BASES[STEP2_BASE].twin[1], stages, W)
            keep_rows(f'E139:{P.BASES[STEP2_BASE].twin[1]}', tw_base, W, pulse='0.5 s')
            for s in specs2[len(STEP2_KCKC):]:
                v = values_of(F, variant_name(s.name), stages, W)
                keep_rows(s.name, v, W, pulse='0.5 s')
                label = 'accommodation alone' if s.kckc == 'x1' else 'accommodation and KC-KC at zero together'
                if v and tw_base:
                    ch = float(np.mean([v[w]['stage'] - tw_base[w]['stage'] for w in T]))
                    tw = dict(reads=label, change_t=ch, against=f"E139's {P.BASES[STEP2_BASE].twin[1]}")
                    if s.kckc == 'x1':
                        tw.update(expectation='within 0.010 of its base at 0.5 s (the entry), the bar 0.020 beside',
                                  within_expectation=bool(abs(ch) <= 0.010), within_bar=bool(abs(ch) <= STANDS_IN_BAR))
                    twins[s.name] = tw
                else:
                    twins[s.name] = dict(reads=label, status=P.NOT_READ)
        waits = sorted(bad175 & read175) + sorted(bad_fitted176) + [f'{n}: the option did not act' for n in not_acted]
        L = outcome_letters(bool(ident['exact']), classes1, classes2, waits)
        adaptations = e175_adaptations_on_t(F, stages, spreads, reads175, level)
        pd.DataFrame(mrows).to_csv(out_dir() / 'score_megamat.csv', index=False)
        (pd.concat(arows, ignore_index=True, sort=False) if arows else pd.DataFrame()).to_csv(
            out_dir() / 'score_apl16.csv', index=False)
        (pd.concat(panel_rows, ignore_index=True, sort=False) if panel_rows else pd.DataFrame()).to_csv(
            out_dir() / 'score_panels.csv', index=False)
        out = dict(lock_sha256=lock['sha256'], lock175_sha256=lock175['sha256'], rulings_sha256=rul['sha256'],
                   stages=list(stages), measure=F.MEASURE, level=level, spreads_pulse=spreads, step1=classes1,
                   step1_read=step1_read,
                   gate1=dict(text=GATE_STEP1, passes=[n for n, c in classes1.items() if c.get('passes')]),
                   step2_point=point, step2=classes2, twins=twins, outcome=L, outcome_rule=RULED_OUTCOME_RULE,
                   near_ties=near_ties, unclassed=L['unclassed'], d_reading=L['d_reading'],
                   letter_waits=L['letter_waits'], e175_adaptations_on_t=adaptations, failed_holds=fh,
                   failed_holds_e175=fh175, identity_of_reads=ident, apl_effect=apl_parts, flags_e175=flags175,
                   concentrations=H.APPROX_CONC_NOTE)
        P._write_json(out_dir() / 'classes.json', out)
        P._write_json(out_dir() / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock_sha256=lock['sha256'], lock175_sha256=lock175['sha256'],
            rulings_sha256=rul['sha256'], code_digests=sorted(ident['digests']), e134_lock=R.require_lock().get('sha256'),
            seconds=round(time.time() - t0, 1), host=P._host(), time=P._now(), **P._commits()))
    log(f"E176 score: outcome {L['letters']} (complete {L['complete']}, waits {len(L['letter_waits'])}), step 1 passes "
        f"{out['gate1']['passes']}, step 2 point {point and point['point']} ({time.time() - t0:.0f} s)")
    return out


# ---------------------------------------------------------------------------
# the archive's variants, the list, the CLI

VARIANT_COLUMNS: Tuple[str, ...] = P.VARIANT_COLUMNS + ACCOM_KEYS


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json), with the tag, the arm (as 'variant'), its base, the panel and wiring, and VARIANT_COLUMNS:
    the parameters from the run's run.json (E175's `run_params`: both conditions' absolute parameters, 'off_' with APL
    off; the coordinates, z_kckc -inf for KC-KC at zero; the option's kwargs; the pulse's timing; the hold), the rest
    (the rates, the largest counts, the input's sha256, where, when and the commits) from the tag's row in the reads.
    E176's reads tables were written before the reads tables' fix of 2026-12-12 (unresolved_issues.md), so their floats
    may differ from run.json in the last digits; run.json holds the exact values."""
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
        row = reads.loc[tag]
        frun = P.run_params(d)
        r = dict(tag=tag, variant=pt.arm, arm=pt.arm, base=d.get('base'), kind=d.get('adaptation'), panel=pt.panel,
                 wiring=pt.wiring, part='read', subdir='read', reading=d.get('reading', 'read'), model=d.get('model'))
        r.update({c: (frun[c] if c in frun else row[c] if c in row.index else None) for c in VARIANT_COLUMNS})
        rows.append(r)
    if unread:
        raise RuntimeError(f'runs in the archive with no row in the reads: {unread[:5]}')
    df = pd.DataFrame(rows)
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


def part_list(log=print) -> None:
    """Prints every planned read of step 1 (and of step 2 once the score names its point) with its tag and whether it
    is done or claimed."""
    lock = require_lock()
    done = set(reads_table().tag)
    claims = {p.name for p in (out_dir() / 'claims').glob('*')} if (out_dir() / 'claims').exists() else set()
    point = step2_point(lock)
    for step in ('1', '2'):
        if step == '2' and point is None:
            log('step 2: no passing point named yet')
            continue
        pts = planned_reads(step, lock, point, fitted_read_by_e175() if step == '2' else ())
        log(f'step {step}: {len(pts)} reads')
        for _, pt in pts:
            t = P.read_tag(pt)
            log(f"  {t}  {'done' if t in done else 'claimed' if t in claims else '-'}")


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('ladder', 'lock', 'identity', 'rulings', 'read', 'score', 'variants', 'list'))
    ap.add_argument('--step', choices=('1', '2'), help='the reads of step 1 or step 2')
    ap.add_argument('--record', help="--part rulings: the planner's rulings record (JSON) to write")
    ap.add_argument('--lane', help="a lane's name: '<host>' or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true', help="take the step's reads from the far end")
    ap.add_argument('--reclaim', action='store_true', help='take a claimed read (only after its lane is known dead)')
    ap.add_argument('--max-rss-gb', type=float, default=P.DEFAULT_MAX_RSS_GB,
                    help=f'exit {P.EXIT_RESTART} after a read once the memory passes this (0: never)')
    a = ap.parse_args(argv)
    if a.part == 'ladder':
        part_ladder()
    elif a.part == 'lock':
        make_lock()
    elif a.part == 'identity':
        part_identity()
    elif a.part == 'rulings':
        if not a.record:
            ap.error('--part rulings needs --record')
        make_rulings_record(Path(a.record))
    elif a.part == 'read':
        if not a.step or not a.lane:
            ap.error('--part read needs --step and --lane')
        part_lane(a.step, a.lane, reverse=a.reverse, reclaim=a.reclaim, max_rss_gb=a.max_rss_gb or None)
    elif a.part == 'score':
        part_score()
    elif a.part == 'variants':
        write_variants()
    elif a.part == 'list':
        part_list()


if __name__ == '__main__':
    main()

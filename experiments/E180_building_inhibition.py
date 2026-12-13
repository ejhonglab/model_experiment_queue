#!/usr/bin/env python3
"""E180, an inhibition that builds during the pulse: APL's time constant slowed at the flies' pulses, and two forms
before the calyx read at the PN stage alone (experiment_priorities.md, E180; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-13 12:44; moved by viki 2026-12-13 13:06 under the idle-host rule; claimed
by viki 2026-12-13 13:06; code by viki's Opus code subagent; step 0 by atlas's, experiments/E180_step0.py;
notes/new_directions_2026-12-13.md). Reads at fixed values named beforehand on E175's flies' pulse runner: no fit, no
search, no olfsysm change before the gated step 3 (`apl_taum` is an existing fit_mb_model keyword).

How `apl_taum` reaches olfsysm: an arm is E175's `Arm` with the kwargs (('apl_taum', value),); E175's `simulate_read`
passes them to E136's `hold_at` as `extra_kws`, which adds them last to the model kwargs that E83's `build_simulator`
gives `make_fixed_param_kc_simulator` (whose `fit_mb_model` sets mp.kc.apl_taum before any simulation, the tuning
included, and whose simulations reuse it), and the same kwargs build the run again (E134's `build_family`). No shared
file changes. Every read checks that the built model's mp.kc.apl_taum is the arm's value (`check_taum`) before it is
saved.

Definitions (the lock, experiments/E180_lock.json, committed before any read; `lock_contents`):
- the slowed arms (`make_spec`): APL's time constant (`apl_taum`) at 1 s and 3 s (TAUM_VALUES), for olfsysm's 0.05 s,
  at the unrefitted family and at the fitted model's point (E175's bases 'family' and 'fitted', at E175's lock's
  coordinates), both response rates held again (E139's hold, E175's `simulate_read`); named '<base>-taum<value>'
  ('-p05' at the half-second pulse of step 2);
- the pulses, windows, hold, readings and spreads: E175's at the flies' pulses (megamat, validation2 and the mixtures at
  3 s, the APL16 input at 2 s; E175's windows and readings; the spreads the SD over E175's family's eight wirings);
- the fall: E175's response rate late over early (`model_fall`) against E173's 90 % intervals at the boutons and the
  claws; the form: E179's index (its reader of other experiments' arms, `model_reads`, and its `model_classes`) against
  its intervals of the flies; both recorded in the lock with the files they come from;
- step 0's definitions (the slowed lateral term, the adapting input, the terms, the PN stage read as boutons, the class
  "a form passes at the PN stage"): experiments/E180_step0.py's `step0_definitions`, which atlas's code implements.

Design (the entry's items):
1. step 0 (no mushroom-body simulation, no lane): experiments/E180_step0.py;
2. part I, identities (`part_identity`): on P3, with `apl_taum` passed at olfsysm's 0.05 s, this path returns E175's
   megamat reads at 3 s of the family and of the fitted model and the family's APL16 read at 2 s, each with 0
   differing counts and responses, the same spike times and olfsysm's apl_taum 0.05 in the built model, exactly, and
   the hold's absolute parameters and its two factors within a relative HOLD_PARAM_RTOL (1e-12) of E175's run file:
   the same point of the hold's bisection, each value within it and not equal named as a last-bit row with both hosts
   (notes/E180_identity_ruling.md; identity_<digest[:12]>.json);
3. step 1, the slowed APL on T (`--part step1`): the two values at the two bases, megamat at 3 s and the APL16 input at
   2 s, on T's four wirings: 32 reads;
4. step 2, gated (`--part step2`, `step2_rule`): for at most two arms with the hold met, megamat's stage error not
   above the base's by more than 0.020 on T, and the flies' fall or the flies' form at a stage: the other four wirings
   (megamat and the APL16 input), validation2 and the mixtures at 3 s on the eight wirings, and megamat at 0.5 s on
   the eight beside: 32 reads an arm, at most 64;
5. step 3, gated on step 0 and on an olfsysm option off by default (`part_step3`): not implemented (Yang or Tom may
   stop it before it is coded);
6. the score (`part_score`): megamat's stage error with every stage and view, the classes, the fall, the form, the
   bands, the late firing with APL on and off, the APL effect, the somata with and without aa's entry, the flies'
   traces with APL output blocked (TNT) late over early against E84's interval, APL's level before the odor beside;
   step 2's reads and the outcomes.

The classes, on T against the held-out half (MIN_WIRINGS_T: 3 of T's 4 wirings where a class counts wirings):
- "gives the flies' fall at a stage": the response rate late over early inside E173's 90 % interval at that stage on 3
  of 4 wirings; "falls past it": under the interval on 3 of 4 (`fall_classes`);
- "has the flies' form at a stage": E179's `model_classes` on T's four (its MIN_WIRINGS_T);
- "free", "bounds the late firing": E175's `is_free` and `bounds_late` against the arm's own base;
- "improves on its base" (the gate, outcome (e)): megamat's stage error under the base's by more than two standard
  errors (E136's `compare`, the spread at the pulse) and the bar (0.030), no megamat stage worse beyond its spread;
  no class of the gate outside a band;
- "improves", "holds", "megamat only", "one stage at another's cost": E139's (E136's `classify`) against the family at
  the pulse, for step 2's arms once their held-out panels are read.

Outcomes (OUTCOMES, the planner's chances): the first of (z), (a), (b), (c) that applies, the others beside: (z) an
identity fails; (a) a slowed APL gives the flies' fall at the boutons and at the claws; (b) it gives the fall at one
stage, or falls past it at one; (c) no slowed APL gives the fall or falls past it; (d) a slowed APL has the flies' form
at a stage; (e) a slowed APL improves megamat on its base; (f) a form passes at the PN stage (step 0); (g) a hold fails
(that arm has no class, and the letter does not wait on it).

The rulings on the lock's open points (experiments/E180_rulings.json; notes/E180_rulings.md, planned by a Fable
subagent, claude-fable-5-2, spawned from viki 2026-12-13 13:39), applied before the lock's record and part I (edits 1 to
7 of notes/E180_rulings_draft.md, section 3; edit 8 is step 0's):
- APL's start is read as olfsysm runs it (at 0 at -0.5 s), so every class of the fall and the form, the bracket and the
  letter of a slowed arm carry AS_RUN, and the settling's share of APL's rise is estimated per read beside, in no class
  (`reached`, `settling_of`, `settling_record`);
- (e) is megamat's part with the holds of the arm's eight step-1 reads met and its bands read and none left; the gate in
  full adds the held-out readings on T after step 2, the APL16 somata at once (`gate_record`); the bands read 'not read'
  until the arm's four APL16 reads on T are on hand;
- step 2's arms: (e)'s with the gate open, then arms inside every band, then arms outside one, each by the change; the
  rule waits for every arm's eight step-1 reads (or a failed hold) and for the form, and its arms are named once
  (`step2_rule`, `step2_record`);
- the letter is given once it cannot change (every arm `step1_complete`), written with AS_RUN, the stages not classed
  and the arms without a class whose megamat reads are described (`outcome_letters`); a stage with fewer than three of
  T's wirings read is not classed (`fall_classes`); failed holds among step 2's reads take step 2's classes only;
- the form's class of record is T's (3 of 4) with E179's words and near-ties, the eight's count beside (`form_classes`);
  an unread form is 'not read' and step 2 waits;
- the flies' traces with APL output blocked (TNT) are written against the base's (`tnt_record`); APL off is checked
  against the base read by read, and the hold's factors tabled over the base's (`off_identity_rows`, `late_rows`).

The ruling on part I's first record (notes/E180_identity_ruling.md, planned by a Fable subagent, claude-fable-5-2,
spawned from viki 2026-12-13 14:57): the hold's parameters are read to a relative HOLD_PARAM_RTOL (1e-12), not bit for
bit, in part I (`_hold_rows`, with the hold's two factors) and in the score's APL-off threshold (`off_identity_rows`):
a hold's last bit is the host's (the exponential in pyolfsysm's bisection, read from the code, not measured).

Parts (CLI `--part`):
- lock (no simulation): experiments/E180_lock.json and results/.../lock.json, the same bytes (`--draft`: the committed
  copy only, marked a draft, for viki's planner; `require_lock` refuses a draft);
- rulings (`--record <json>`): the planner's rulings on the lock's OPEN_POINTS (experiments/E180_rulings.json and
  results/.../rulings.json, the same bytes), before any read;
- identity: part I (above);
- step1, step2 (lanes, `--lane <host>[-<n>] [--reverse] [--max-rss-gb]`, claims under results/.../claims/<tag>/, exit
  75 to be restarted once the memory passes the limit); step 2's reads are named by the score (classes.json 'step2');
- score (no simulation); variants: variants.csv for the model-output archive's params.csv; list: the planned reads and
  their state.

Holds (CLAUDE.md, the entry): only Pratyush's hemibrain (the family's eight wirings); no olfsysm change before step 3;
no input factor searched; no fit; only Yang's processed products; Remy's bouton fly 2022-10-21 fly02 stays out; no
bouton identity from position or tuning; the mixtures held out (read, not fitted).

Concentrations: megamat at 10^-3. Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data
within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Outputs: results/E180_building_inhibition/ (lock.json, rulings.json, identity_*, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score_*.csv, classes.json, provenance_score.json, variants.csv; step 0's
files, experiments/E180_step0.py's); the reads' runs in outputs/E180_building_inhibition/read/ and
data/model_outputs/E180_building_inhibition/read/ (E175's layout).

Usage (from the repository root; one simulation process at a time on viki):
    ./venv/bin/python -u -m experiments.E180_building_inhibition --part lock [--draft] | score | variants | list
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E180_building_inhibition --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E180_building_inhibition --part step1 --lane <host>[-<n>] [--reverse] [--max-rss-gb 20]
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

EXPERIMENT = 'E180_building_inhibition'
SCRIPT = 'experiments/E180_building_inhibition.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E180_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44'
ENTRY = ("experiment_priorities.md item E180 (planned by a Fable subagent, claude-fable-5-2, spawned from viki "
         "2026-12-13 12:44; moved by viki 2026-12-13 13:06 under the idle-host rule; claimed by viki 2026-12-13 13:06)")
PLAN_NOTE = 'notes/new_directions_2026-12-13.md'
CANONICAL_NAME = 'an inhibition that builds during the pulse: APL slowed, and two forms at the PN stage'
LABEL = 'E180'

# ---------------------------------------------------------------------------
# the arms

FAMILY, FITTED = 'family', 'fitted'
# the bases the slowed APL is read at (E175's BASES keys)
BASES_READ: Tuple[str, ...] = (FAMILY, FITTED)
# olfsysm's APL time constant (s; mp.kc.apl_taum's default, olfsysm.cpp) and the slowed values (s)
TAUM_DEFAULT = 0.05
TAUM_VALUES: Tuple[float, ...] = (1.0, 3.0)
TAUM_KW = 'apl_taum'
HALF_PULSE = 0.5
HALF_SUFFIX = 'p05'
# the step-1 panels: megamat at 3 s and the APL16 input at 2 s (E175's PULSES)
STEP1_PANELS: Tuple[str, ...] = ('megamat', 'apl16')
PANELS: Tuple[str, ...] = ('megamat', 'apl16', 'validation2', 'mixtures')


def _num(x: float) -> str:
    """A value as it stands in a name ('1', '3', '0.05')."""
    return format(float(x), 'g')


@dataclass(frozen=True)
class Spec:
    """One E180 arm: a base of E175's, APL's time constant and a pulse.

    Attributes:
        name: '<base>-taum<value>[-p05]' (no '_': tags are '<arm>_<panel>_<wiring>').
        base: a key of E175's BASES (FAMILY or FITTED).
        taum: APL's time constant (s), fit_mb_model's `apl_taum`.
        pulse: None (each panel's flies' pulse, E175's PULSES) or HALF_PULSE (step 2's megamat beside).
    """
    name: str
    base: str
    taum: float
    pulse: Optional[float] = None

    @property
    def pulse_key(self) -> str:
        return 'half' if self.pulse is not None else 'flies'

    @property
    def identity(self) -> bool:
        """An arm at olfsysm's own time constant (part I's)."""
        return self.taum == TAUM_DEFAULT

    def kwargs(self) -> Dict[str, float]:
        """The kwargs passed through to the simulator: {'apl_taum': taum}."""
        return {TAUM_KW: float(self.taum)}

    def arm(self) -> 'P.Arm':
        """E175's Arm of this spec: the base and ('apl_taum', taum) passed through (E136's `hold_at` `extra_kws`)."""
        desc = f"{P.BASES[self.base].description}; APL's time constant (apl_taum) at {_num(self.taum)} s"
        if self.pulse is not None:
            desc += f'; at the {self.pulse:g} s pulse'
        return P.Arm(self.name, self.base, f'taum{_num(self.taum)}', ((TAUM_KW, float(self.taum)),), desc)

    def base_name(self) -> str:
        """The arm's own base at the same pulse: E175's base read at the flies' pulses; at 0.5 s the name of record
        (REFS_HALF)."""
        return self.base if self.pulse is None else REFS_HALF[self.base]

    def record(self) -> dict:
        return dict(name=self.name, base=self.base, apl_taum=self.taum, pulse=self.pulse, pulse_key=self.pulse_key,
                    kws=self.kwargs())


def make_spec(base: str, taum: float, pulse: Optional[float] = None) -> Spec:
    """A spec by its base (FAMILY or FITTED), time constant (one of TAUM_VALUES, or TAUM_DEFAULT for part I) and pulse
    (None: the flies'; HALF_PULSE), named '<base>-taum<value>[-p05]'."""
    if base not in BASES_READ:
        raise ValueError(f'{base=}')
    taum = float(taum)
    if taum not in TAUM_VALUES and taum != TAUM_DEFAULT:
        raise ValueError(f'{taum=}')
    if pulse is not None and float(pulse) != HALF_PULSE:
        raise ValueError(f'{pulse=}')
    if pulse is not None and taum == TAUM_DEFAULT:
        raise ValueError('part I reads the flies\' pulses only')
    name = f'{base}-taum{_num(taum)}' + (f'-{HALF_SUFFIX}' if pulse is not None else '')
    if '_' in name:
        raise ValueError(name)
    return Spec(name, base, taum, None if pulse is None else float(pulse))


def parse_spec(name: str) -> Spec:
    """The spec of an arm's name (`make_spec`'s inverse); ValueError for another name."""
    parts = str(name).split('-')
    if len(parts) not in (2, 3) or not parts[1].startswith('taum'):
        raise ValueError(f'{name!r} is not an E180 arm')
    pulse = None
    if len(parts) == 3:
        if parts[2] != HALF_SUFFIX:
            raise ValueError(f'{name!r} is not an E180 arm')
        pulse = HALF_PULSE
    try:
        taum = float(parts[1][len('taum'):])
    except ValueError:
        raise ValueError(f'{name!r} is not an E180 arm') from None
    s = make_spec(parts[0], taum, pulse)
    if s.name != name:
        raise ValueError(f'{name!r} is not an E180 arm')
    return s


def step1_specs() -> List[Spec]:
    """The four slowed arms at the flies' pulses, in a lane's order: per base, per value."""
    return [make_spec(b, t) for b in BASES_READ for t in TAUM_VALUES]


ReadPt = P.ReadPt
STEP1_COUNT = 32
STEP2_MAX_ARMS = 2
STEP2_PER_ARM = 32
STEP2_MAX = STEP2_MAX_ARMS * STEP2_PER_ARM


def step2_groups(arm: str) -> List[Tuple[Spec, str, Tuple[str, ...]]]:
    """Step 2's reads of one step-1 arm as (spec, panel, wirings), in a lane's order: megamat and the APL16 input on
    S's four wirings, validation2 and the mixtures at 3 s on the eight, megamat at 0.5 s on the eight (32 reads)."""
    from experiments import E136_stage_population_fit as F
    s = parse_spec(arm)
    if s.pulse is not None or s.identity:
        raise ValueError(f'{arm} is not a step-1 arm')
    h = make_spec(s.base, s.taum, HALF_PULSE)
    return [(s, 'megamat', tuple(F.S_WIRINGS)), (s, 'apl16', tuple(F.S_WIRINGS)),
            (s, 'validation2', tuple(F.WIRINGS)), (s, 'mixtures', tuple(F.WIRINGS)),
            (h, 'megamat', tuple(F.WIRINGS))]


def planned_reads(part: str, gate: Optional[Mapping] = None) -> List[Tuple[Spec, ReadPt]]:
    """A part's reads in a forward lane's order: step1, per arm (`step1_specs`), per panel (megamat, then the APL16
    input), T's wirings (32); step2, the arms the score's gate names (`gate`: its `step2_rule` record, 'arms'), each
    `step2_groups` (at most 64)."""
    from experiments import E136_stage_population_fit as F
    pts: List[Tuple[Spec, ReadPt]] = []
    if part == 'step1':
        for s in step1_specs():
            for p in STEP1_PANELS:
                pts += [(s, ReadPt(s.name, p, w)) for w in F.T_WIRINGS]
        return pts
    if part != 'step2':
        raise ValueError(f'{part=}')
    arms = list((gate or {}).get('arms') or [])
    if len(arms) > STEP2_MAX_ARMS:
        raise RuntimeError(f'step 2 names {len(arms)} arms, above {STEP2_MAX_ARMS}')
    for a in arms:
        for s, p, ws in step2_groups(a):
            pts += [(s, ReadPt(s.name, p, w)) for w in ws]
    if len(pts) > STEP2_MAX:
        raise RuntimeError(f'step 2 names {len(pts)} reads, above {STEP2_MAX}')
    return pts


# ---------------------------------------------------------------------------
# the classes, the gate and the outcomes (the entry's)

# the gate's bar on megamat's stage error at the flies' pulse (the entry's "two standard errors and the bar (0.030)")
GATE_BAR = 0.030
# step 2's rule: megamat's stage error not above the base's by more than this (T's mean)
STEP2_BAR = 0.020
# a class that counts wirings on T's four: 3 of 4 (the entry's "on 3 of 4 wirings")
MIN_WIRINGS_T = 3
# the eight wirings' counts beside T's for step 2's arms: 6 of 8 (the rulings' point classes_on_t, edit 5)
MIN_WIRINGS_EIGHT = 6
NOT_APPLICABLE = 'not read at this pulse'
# the clause every class of the fall and the form, the bracket and the letter of a slowed arm carry (the rulings' point
# apl_pre_odor): olfsysm starts APL's potential at 0 at the KC layer's first step
AS_RUN = 'as olfsysm starts APL (at 0, half a second before the odor)'
# olfsysm's KC layer's first step (s; p.time.start, olfsysm.cpp), where APL's potential starts at 0 (inh.setZero at the
# top of sim_KC_layer)
KC_START = -0.5
# APL's windows (E173's names, E175's saved 'apl' columns) whose means give the settling's estimate, (early, late) per
# panel: megamat's late window; the APL16 input's 'mid' (1 to 2 s) at its 2 s pulse
SETTLING_WINDOWS: Dict[str, Tuple[str, str]] = {'megamat': ('early', 'late'), 'apl16': ('early', 'mid')}
# words for the letter and the gate's state
STAGE_WORDS: Dict[str, str] = {'pn_bouton': 'the boutons', 'kc_claw': 'the claws'}
PANEL_WORDS: Dict[str, str] = {'megamat': 'megamat', 'apl16': 'the APL16 input', 'validation2': 'validation2',
                               'mixtures': 'the mixtures'}
READING_WORDS: Dict[str, str] = {'validation2/validation2/on': 'validation2',
                                 'mixtures/cmix/on': 'the control mixtures',
                                 'apl16/apl16/on': 'the APL16 somata with APL on',
                                 'apl16/apl16/off': 'the APL16 somata with APL off'}
# the somata given with and without this odor's entry (E140's, E139's WITHOUT_ODOR)
WITHOUT_ODOR = 'aa'
# the flies' traces with APL output blocked (TNT) relative to the control flies' (E84, trace_ratio_tests.csv): the row
# and the model's reading as E84 reads the models (all KC x odor entries, 4-8.1 s over 0-2 s, the control flies'
# kernel fitted under an onset burst)
E84 = 'E84_trace_time_course'
E84_FILE = 'trace_ratio_tests.csv'
E84_SUBSET = 'APL output blocked (TNT), all eight'
E84_SELECTION = 'all'
E84_RATIO = '4-8.1 over 0-2'
E84_KERNEL = 'measured_onset'
TRACE_WINDOWS: Tuple[Tuple[float, float], ...] = ((0.0, 2.0), (2.0, 4.0), (4.0, 8.1))
# E179's flies' index (its part flies) and E173's intervals of the fall (E175's reader)
E179 = 'E179_fall_form'
E179_FLIES = 'flies_index.json'

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20). It stops.',
    'a': ("A slowed APL gives the flies' fall at the boutons and at the claws (1 in 6). It is the first maker of the "
          "fall. It goes to Tom and Yang beside the open decision, with megamat at the pulse, its form, its hold and "
          "what is hard to defend. Nothing is chosen."),
    'b': ("It gives the fall at one stage, or falls past it at one (1 in 3). The note says which stage, and whether the "
          "two values bracket the flies. A value set between them would be a fit to the fall, and a new proposal."),
    'c': "No slowed APL gives the fall or falls past it (2 in 5). A build-up through APL alone is closed at the two "
         "values.",
    'd': "A slowed APL has the flies' form at a stage (1 in 3).",
    'e': 'A slowed APL improves megamat on its base (1 in 6). Step 2 reads its panels.',
    'f': ("A form passes at the PN stage (1 in 4). Step 3 follows. If none does, neither form makes the fall before the "
          "calyx at the values read."),
    'g': 'A hold fails (1 in 4). That arm has no class, and the letter does not wait on it.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
OUTCOMES_BESIDE: Tuple[str, ...] = ('d', 'e', 'f', 'g')
CLASS_TEXT: Dict[str, str] = {
    'gives_the_fall': ("the response rate late over early (E175's model_fall, APL on) inside E173's 90 % interval at "
                       "that stage on 3 of T's 4 wirings"),
    'falls_past': "the response rate late over early under E173's interval at that stage on 3 of T's 4 wirings",
    'has_the_form': "E179's model_classes on T's four wirings (3 of 4 inside its flies' interval of the index)",
    'free': "E175's is_free, against the arm's own base, on T (its bands on the wirings its APL16 reads are on)",
    'bounds_late': "E175's bounds_late (APL off at the 2 s pulse, against the arm's own base, the level of E175's lock)",
    'improves_on_base': ("the gate: E136's compare of megamat's stage error with the base's on T (two standard errors, "
                         "the spread at the pulse) and the change under -0.030, no megamat stage worse beyond its "
                         "spread; no class of the gate outside a band"),
    'e139': ("'improves', 'holds', 'megamat only', 'one stage at another's cost': E139's (E136's classify on T against "
             "the held-out half, the guard on every view), against the unrefitted family at the flies' pulses, for "
             "step 2's arms"),
}
GATE_TEXT = ("Strength by odor alone: megamat's stage error at the flies' pulse on T against the held-out half. An arm "
             "improves on its base where it lies under it by more than two standard errors and the bar (0.030), with "
             "no megamat stage and no held-out panel worse beyond its spread. The fall and its form are descriptions "
             "and choose nothing.")
STEP2_TEXT = ("For at most two arms with the hold met, megamat's stage error not above the base's by more than 0.020, "
              "and the fall or the flies' form at a stage: the other four wirings, validation2 and the mixtures at 3 s "
              "on eight wirings, and megamat at 0.5 s beside (32 reads an arm, at most 64)")
STEP3_TEXT = ("Gated on step 0, an option off by default. For one form that passes at the PN stage: the slowed lateral "
              "term as a pyolfsysm keyword, or the adapting input as an olfsysm option. With it off every saved run "
              "returns with 0 differing counts. Then megamat and the APL16 input at the family and the fitted model "
              "on T, up to 32 reads. Yang or Tom may stop it before it is coded.")
REALISM_TEXT = (
    "Reported, not optimized. The four bands for every APL16 read, with any flag posted as 'Realism flag:'; an arm "
    "outside a band gets no class of the gate. Named in advance as hard to defend: an APL time constant of 1 s or 3 s, "
    "with no measurement cited (APL's own recordings on hand are of 0.5 s and 1 s pulses, E103, so they do not show a "
    "build-up over seconds), and a hold that raises APL's weight several times; APL's level before the odor, which "
    "olfsysm starts at 0 half a second before the onset (39 % of its spontaneous level at the onset at 1 s, 15 % at "
    "3 s); step 0's input profile with no megamat "
    "ORN time course on hand, and a lateral term ten times slower than olfsysm's. The flies' traces with APL output "
    "blocked (TNT): their late-over-early signal relative to the control flies' is 1.07 (90 % interval 0.94 to 1.23, "
    "E84), reported for each arm, a value outside named as what the flies' traces speak against. No bound: the largest "
    "spike counts and the late shares with APL on and off. The standing terms: the fitted model's KC-KC at x3.24 with "
    "no named carrier and APL->bouton at x0.155; the family's seven tenths of its inhibition at the PN boutons.")
APL_EFFECT_TEXT = ("the APL-effect statistics of every APL16 read (E139's apl_effect_parts, raw counts; a held-out test, "
                   "gating nothing), the price against the family beside")

# the lock's open points (point / chosen / why): judgments the entry leaves open, for viki's planner before any read
OPEN_POINTS: Tuple[Dict[str, str], ...] = (
    dict(id='apl_pre_odor',
         point=("APL's level before the odor at a time constant of 1 s and 3 s, when the run before the onset is "
                "shorter: olfsysm starts APL's potential at 0 (inh.setZero, sim_KC_layer) at the KC layer's first step, "
                "p.time.start = -0.5 s (the ORN, LN and PN layers start at p.time.pre_start = -2 s), and relaxes it "
                "towards its spontaneous level (its input from the spontaneous boutons through wPNAPL and from the KCs) "
                "with time constant apl_taum; at the onset it has reached 1 - exp(-0.5 / apl_taum) of that level: "
                "about 100 % at 0.05 s, 39 % at 1 s, 15 % at 3 s (22 % and 8 % at -0.25 s, the start of the settled "
                "pre-odor window); APL inhibits the boutons too (wAPLPN), so the boutons' pre-odor rates, which the "
                "stage readings subtract, are less inhibited than at the steady state (E175's calyx1000 megamat P3: "
                "the boutons' mean over -0.5 to 0 s 6.96 Hz with APL on, 9.16 Hz with APL off at 0.05 s), and the "
                "build-up over the pulse then includes APL's rise from 0 towards its spontaneous level; that level is "
                "a large part of APL's activity: on E175's megamat reads at 3 s (T's mean, APL on) APL's mean over "
                "-0.25 to 0 s is 0.60 of its mean over the window of record (0.5 to 3 s) at the family (11.1 of 18.6) "
                "and 0.39 at the fitted model (19.1 of 48.6), and on the APL16 reads at 2 s (0.5 to 2 s) 0.58 and "
                "0.38"),
         chosen=("(i) read as olfsysm runs it: the pre-odor is not lengthened and APL starts at 0; every read saves "
                 "APL's mean over -0.5 to 0 s and -0.25 to 0 s per odor (E134's 'apl' table) and the boutons' pre-odor "
                 "means, and the score tables them against the base's (score_apl_pre.csv), so the share is measured "
                 "read by read; named beside every class of the fall"),
         why=("the options: (i) as chosen; (ii) a longer KC-layer pre-odor (mp.time_start, e.g. -10 s at 3 s), which "
              "fit_mb_model does not take (its TIME_PARAMS are time_stim_end and time_end): a new pyolfsysm keyword, "
              "about 5 to 20 times the KC layer's steps before the onset, and the APL16 holds and part I made again; "
              "(iii) APL's potential started at its spontaneous steady state, an olfsysm option (C++); (ii) and (iii) "
              "are model changes that Yang or Tom decide, and the entry rules out an olfsysm change before step 3")),
    dict(id='step1_order',
         point="the order of step 1's 32 reads in a lane",
         chosen=("per arm (family-taum1, family-taum3, fitted-taum1, fitted-taum3), per panel (megamat, then the APL16 "
                 "input), T's four wirings (P3, P4, M2, M3); viki's lane forward, atlas's from the far end "
                 "(--reverse)"),
         why="an arm's megamat reads, which every class of the fall and the gate reads, come together"),
    dict(id='classes_on_t',
         point=("the classes read on T's four wirings after step 1 (E175's classes count 6 of 8): 'free', 'bounds the "
                "late firing' and the fall"),
         chosen=("'gives the flies' fall at a stage' and 'falls past it' on 3 of T's 4 (the entry's); 'has the flies' "
                 "form' E179's 3 of 4 on T; 'free' E175's is_free on T with its bands on the wirings the arm's APL16 "
                 "reads are on (T after step 1, the eight after step 2); 'bounds the late firing' E175's bounds_late "
                 "on the same wirings, its near-tie at 3 of 4 on T (6 of 8 on the eight)"),
         why="the entry classes on T; the counts follow E175's and E179's for four wirings"),
    dict(id='falls_past_reading',
         point="'falls past it': the response rate late over early 'under the interval on 3 of 4'",
         chosen=("under E173's lower bound (strictly) on 3 of T's 4 wirings at that stage, a wiring whose windows keep "
                 "different regions or whose reading fails counting as neither; 'gives' and 'falls past' are read per "
                 "stage, and a stage with both (impossible on four wirings at 3 each) is not given"),
         why="the entry's words; E175's gives_the_fall reads 'inside' inclusively"),
    dict(id='improves_on_base',
         point="(e) 'improves megamat on its base' after step 1, before the held-out panels are read",
         chosen=("E136's compare of megamat's stage error with the base's on T against the held-out half, the spread "
                 "of E175's family's eight wirings at the flies' pulse: the mean change under -2 standard errors and "
                 "under -0.030, and no megamat stage's mean change above its spread; the held-out panels' part read "
                 "after step 2 (no held-out panel worse than the base's beyond its spread); an arm with a failed hold or "
                 "an APL16 read outside a band has no class of the gate"),
         why="the gate's words; the panels exist only after step 2"),
    dict(id='step2_rule',
         point=("step 2's rule: 'the fall or the flies' form at a stage', which arms when more than two qualify, and "
                "whether an arm of (e) without the fall or the form enters ('(e) ... Step 2 reads its panels')"),
         chosen=("an arm qualifies with every read of step 1 holding (no failed hold), megamat's stage error on T's mean "
                 "not above its base's by more than 0.020, and 'gives the flies' fall' or 'has the flies' form' at the "
                 "boutons or the claws ('falls past it' does not qualify); an arm of (e) enters as well (its panels are "
                 "what (e) waits on); at most two, by megamat's stage error's change from the base on T, lowest first, "
                 "then by name; the rule waits until all four arms are read or have a failed hold"),
         why=("the entry's rule, with (e)'s 'step 2 reads its panels'; an arm outside a band still qualifies (the bands "
              "gate the classes of the gate, not the reads)")),
    dict(id='step2_reads',
         point="step 2's reads of an arm and the half-second reading",
         chosen=("32 reads: megamat and the APL16 input on S's four wirings, validation2 and the mixtures at 3 s on the "
                 "eight, megamat at 0.5 s on the eight ('<arm>-p05': E134's reading of the whole half second, E175's "
                 "simulate_read with the onset window and no record, both rates held at E136's read_targets); at 0.5 s "
                 "megamat's stage error is a description against the base's of record (E136's family and A1), in no "
                 "class"),
         why="the entry's count (64 for two arms); E177's half-second reading"),
    dict(id='form_reader',
         point="where E179's reader of other experiments' arms runs and writes",
         chosen=("E180's score calls E179's functions under E179's gate (its lock, rulings and identity of its code "
                 "state: `_gate`): `external_arm_reads(EXPERIMENT)` (E180's megamat reads at 3 s), `model_reads` with "
                 "E179's beside readings and `window_sds`, `model_classes` against E179's flies' index "
                 "(flies_index.json under E179's lock) and E173's values; written to E180's results "
                 "(score_form_index.csv, score_form_fall.csv); E179's results are not written. The same rows come from "
                 "E179's own '--part models --external E180_building_inhibition --external-only', which writes E179's "
                 "results; either may be run"),
         why="one reading, E179's code, outputs in E180's folder; E179's gate stays E179's"),
    dict(id='tnt_ratio',
         point=("the model's late-over-early signal with APL off relative to APL on, against the flies' traces with APL "
                "output blocked (TNT), 1.07 (0.94 to 1.23)"),
         chosen=("as E84 reads the models (its predicted_window_means, done again here on the APL16 reads' spike times "
                 "at 2 s): all KC x odor entries, the mean of the kernel-convolved signal over 4 to 8.1 s over that over "
                 "0 to 2 s, APL off over APL on, through the control flies' kernel fitted under an onset burst "
                 "(E84's 'measured_onset', rise and decay from trace_ratio_tests.csv); against the flies' row of all "
                 "eight recordings, all entries; per wiring and T's mean, a description in no class"),
         why="E84's own model reading of the 1.07 the entry quotes"),
    dict(id='failed_holds',
         point="a failed hold, and a failed hold of a base's read",
         chosen=("E139's rule (a bound of the bracket, or a response rate more than 0.5 % from its target, E175's "
                 "failed_holds) on any of an arm's reads takes that arm's classes ('no class: a hold fails', outcome "
                 "(g)); a failed hold among E175's reads of a base that a class reads makes the letter wait for a "
                 "planner's word"),
         why="the entry's (g); a base with a failed hold is no reference"),
    dict(id='hold_bracket',
         point=("the hold's bracket at a slowed APL: E136's hold_at holds APL's scales within HOLD_RANGE, 0.1 to 10 "
                "times the wiring's held point (E77's hold_rates, apl_bracket); E82 found the hold raised APL's weight "
                "1.8 times at 0.25 s and 3.3 times at 1 s on the APL16 input, so at 3 s it may need more than 10 times"),
         chosen=("E136's bracket as it stands: an arm whose hold ends at the bound fails its hold ('at_bound_apl', "
                 "outcome (g)), and the factor reached is tabled; no wider bracket"),
         why=("a wider bracket needs hold_at to take one (a change to E136's code, which this experiment does not "
              "make); a weight more than ten times the base's is what the entry names as hard to defend")),
    dict(id='band_rule',
         point="'an arm outside a band gets no class of the gate'",
         chosen=("an arm any of whose APL16 reads carries a realism flag (E136's apl16_realism) has no class of the gate "
                 "((e) and E139's classes); its fall, form, 'free' and 'bounds the late firing' stand, and every flag "
                 "is posted"),
         why="the entry's words; the fall and the form are descriptions"),
    dict(id='letter_complete',
         point="when the letter is given",
         chosen=("once each of the four arms has its megamat reads on T and its fall read at both stages, or has a "
                 "failed hold; then the first of (a), (b), (c); (z) at once where an identity of a code state among the "
                 "reads is not exact; (f) waits for step 0's record"),
         why="the entry's order; the letter does not wait on an arm with a failed hold"),
    dict(id='bracket',
         point="(b)'s 'whether the two values bracket the flies'",
         chosen=("per base and stage, on T's mean of the response rate late over early: one value's above E173's "
                 "interval and the other's under it, or one inside; written per base, a description"),
         why="the entry names no reading; T's means are what the classes read"),
    dict(id='step0_gain',
         point=("step 0's terms 31.4, 1000 and 3141 'without a form, which return E178's step-0 values exactly': E178 "
                "read each term at the gains 0.36 and 1 (its STEP0_GAINS); the entry names no gain"),
         chosen=("the gain 1 (olfsysm's pn_inhsc unscaled; E178's points a31p4088_g1, a1000_g1, a3141_g1), so twelve "
                 "cells with a form and three without; the gain 0.36 not read"),
         why=("the entry's count (twelve and three) holds one gain; olfsysm's own gain is the one the forms do not "
              "move; the option: both gains (24 and 6), at no lane's cost")),
    dict(id='input_profile_form',
         point="step 0's adapting input: 'falls over 1 s to a plateau of 0.7 or 0.5 of its start'",
         chosen=("a linear fall from the onset over 1 s to the plateau, held to the pulse's end, the whole scaled so "
                 "that its mean over 0 to 3 s is 1 (the scale is 6 / (1 + 5 c): start 1.333 and plateau 0.933 for 0.7; "
                 "start 1.714 and plateau 0.857 for 0.5); the ORN input's odor part only (the rates less the "
                 "spontaneous rates) is multiplied"),
         why="the option: an exponential fall with a time constant of 1 s; the entry gives the duration and the mean"),
    dict(id='ln_slow_start',
         point=("step 0's slowed lateral term before the odor: olfsysm starts the LNs' slow inhibition (inhB) at 50 at "
                "p.time.pre_start (-2 s) and relaxes it with tauGB; at 1.2 s about 19 % of its starting gap remains at "
                "the onset, at 4 s about 61 % (0.7 % at olfsysm's 0.4 s)"),
         chosen=("read as olfsysm runs it (the port starts inhB at 50 at -2 s, as E135's ln_layer does); the PN "
                 "spontaneous rate over the settled pre-odor window is tabled per cell beside"),
         why=("the option: inhB started at its spontaneous level, a change to the port in step 0 and an option in "
              "step 3; the pre-odor gap is then not part of the form's reading")),
)

# ---------------------------------------------------------------------------
# paths, small helpers


def out_dir() -> Path:
    """<shared>/results/E180_building_inhibition/ (created)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E180_building_inhibition/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E180_building_inhibition/[<part>/] (created)."""
    d = H.outputs_dir(EXPERIMENT) / part if part else H.outputs_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs(archive: bool = True) -> List[Path]:
    """Where E180's reads' runs are written and found: outputs/.../read/, then (with `archive`) the archive's read/."""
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


# a simulation is not started with less available memory than this (GB; reads at 3 s peak at 21 to 22 GB)
MIN_AVAILABLE_GB = 8.0


def check_memory(min_gb: float = MIN_AVAILABLE_GB) -> None:
    """MemoryError where the host's available memory is under `min_gb` (before a simulation)."""
    a = mem_available_gb()
    if a < float(min_gb):
        raise MemoryError(f'{a:.1f} GB available, under {min_gb} GB: stopped before the next simulation')


# ---------------------------------------------------------------------------
# the reads


def twin_kws(spec: Spec) -> dict:
    """E175's `simulate_read` kwargs for a spec's pulse: none at the flies' pulses; at HALF_PULSE the onset window and
    no record, so that its stages are E134's reading of the whole 0.5 s (E177's `twin_kws`)."""
    if spec.pulse is None:
        return {}
    return dict(pulse=float(spec.pulse), windows={'onset': P.E173_WINDOWS['onset']}, record={})


def built_taum(rr: Mapping) -> float:
    """APL's time constant olfsysm ran a read with: the built model's mp.kc.apl_taum (E134's Built `vars`)."""
    mp = rr['built'].vars()[0]
    return float(mp.kc.apl_taum)


def check_taum(spec: Spec, rr: Mapping) -> float:
    """RuntimeError unless the read's built model ran with the arm's time constant (`built_taum`); returns it."""
    got = built_taum(rr)
    if got != float(spec.taum):
        raise RuntimeError(f'{spec.name}: olfsysm ran with apl_taum {got}, not {spec.taum}: the kwarg did not reach '
                           'the model')
    return got


def read(spec: Spec, pt: ReadPt, lane: str, ctx: 'P.Ctx', z: Mapping[str, float], reclaim: bool = False,
         done: Optional[set] = None, log=print) -> Optional[dict]:
    """One read, claimed by mkdir of <ctx.root>/claims/<tag>/ as E175's (None if done or claimed elsewhere; released
    on failure): E175's `simulate_read` of the spec's arm at its pulse (`twin_kws`), the time constant checked in the
    built model (`check_taum`), then E175's `save_read` (the run in ctx.dirs, its row with the lock's sha256, the code
    digest and the arm's apl_taum, its provenance)."""
    from experiments import E134_population_baseline as B
    tag = P.read_tag(pt)
    if pt.arm != spec.name:
        raise ValueError(f'{pt} is not a read of {spec.name}')
    if spec.identity:
        raise ValueError(f"{tag}: part I's arm is read by --part identity, not by a lane")
    if done is not None and tag in done:
        return None
    if not B.claim(tag, lane, reclaim, root=ctx.root):
        log(f'{ctx.label} {tag}: claimed by another process, skipped')
        return None
    try:
        check_memory()
        arm = spec.arm()
        rr = P.simulate_read(arm, pt.panel, pt.wiring, z, label=f'{ctx.label} {tag}', **twin_kws(spec))
        check_taum(spec, rr)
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
# the records the lock fixes: the intervals of the fall, of the form and of the flies' traces


def e173_intervals() -> Tuple[Optional[Dict[str, Dict[str, float]]], dict]:
    """E173's 90 % intervals of the response rate late over early at the boutons and claws (E175's
    `e173_fall_intervals`) and the file they come from."""
    p = H.shared_dir() / 'results' / P.E173 / P.E173_CHANGE_SUMMARY
    return P.e173_fall_intervals(p), P._file_entry(p)


def e179_flies_index(path: Optional[Path] = None) -> Tuple[Optional[Dict[str, dict]], dict]:
    """E179's flies' index per stage (its flies_index.json 'stages': 'index', 'lo', 'hi', 'fly_range', the class) and
    the file; None where not on hand."""
    p = H.shared_dir() / 'results' / E179 / E179_FLIES if path is None else Path(path)
    d = P._read_json(p)
    st = d.get('stages') if d else None
    if not st:
        return None, P._file_entry(p)
    keep = ('index', 'lo', 'hi', 'fly_range')
    return ({s: {k: v for k, v in st[s].items() if k in keep} for s in P.FALL_STAGES if s in st},
            dict(P._file_entry(p), lock_sha256=d.get('lock_sha256')))


def e84_interval(path: Optional[Path] = None) -> Tuple[Optional[dict], dict]:
    """The flies' late-over-early signal with APL output blocked (TNT) relative to the control flies' (E84's
    trace_ratio_tests.csv: E84_SUBSET, E84_SELECTION, E84_RATIO: value, lo, hi) and E84's kernel (E84_KERNEL: rise and
    decay, s); None where not on hand."""
    p = H.shared_dir() / 'results' / E84 / E84_FILE if path is None else Path(path)
    if not p.exists():
        return None, P._file_entry(p)
    d = pd.read_csv(p, float_precision='round_trip')
    f = d[(d.kind == 'flies') & (d.subset == E84_SUBSET) & (d.selection == E84_SELECTION) & (d.ratio == E84_RATIO)]
    k = d[(d.kind == 'model') & (d.kernel == E84_KERNEL)]
    if len(f) != 1 or not len(k):
        return None, P._file_entry(p)
    kr = k[['rise', 'decay']].astype(float).drop_duplicates()
    if len(kr) != 1:
        raise RuntimeError(f'{p.name}: the kernel {E84_KERNEL} has {len(kr)} values')
    return (dict(value=float(f.value.iloc[0]), lo=float(f.lo.iloc[0]), hi=float(f.hi.iloc[0]), subset=E84_SUBSET,
                 selection=E84_SELECTION, ratio=E84_RATIO, kernel=E84_KERNEL, rise=float(kr.rise.iloc[0]),
                 decay=float(kr.decay.iloc[0])), P._file_entry(p))


# ---------------------------------------------------------------------------
# the lock

CODE_FILES: Tuple[str, ...] = (SCRIPT,) + tuple(P.CODE_FILES) + ('experiments/E175_lock.json',)


def _olfsysm_build() -> dict:
    from pyolfsysm.mb_model import olfsysm_build_info
    bi = olfsysm_build_info()
    return {k: bi.get(k) for k in ('git_hash', 'git_dirty', 'cpp_dirty', 'source_sha256', 'build_host')}


def reads_record() -> dict:
    """The read lists as the lock records them."""
    return dict(
        step1=dict(arms=[s.name for s in step1_specs()], panels=list(STEP1_PANELS), wirings='T',
                   n_reads=len(planned_reads('step1'))),
        step2=dict(max_arms=STEP2_MAX_ARMS, per_arm=STEP2_PER_ARM, max_reads=STEP2_MAX, rule=STEP2_TEXT,
                   groups=[dict(arm='<arm>' if s.pulse is None else f'<arm>-{HALF_SUFFIX}', panel=p,
                                wirings='S' if len(ws) == 4 else 'all eight')
                           for s, p, ws in step2_groups(step1_specs()[0].name)]),
        step3=dict(text=STEP3_TEXT, max_reads=32, implemented=False),
        order="step 1: per arm, per panel, T's wirings; step 2: per arm, its groups in order",
        tag='<arm>_<panel>_<wiring>', claims=f'results/{EXPERIMENT}/claims/<tag>/claim.json')


def step0_record() -> dict:
    """Step 0's definitions (experiments/E180_step0.py's `step0_definitions`) and its script's sha256."""
    from experiments import E180_step0 as S0
    return dict(script=S0.SCRIPT, definitions=S0.step0_definitions(),
                implemented_when_locked=bool(getattr(S0, 'IMPLEMENTED', False)),
                file=P._file_entry(H.HERE / S0.SCRIPT))


def lock_contents(log=print) -> dict:
    """The lock: the arms, the pulses, windows, hold and readings on E175's runner (E175's lock and rulings by sha256,
    the bases' coordinates), the references and spreads, the classes, the intervals of the fall, the form and the flies'
    traces (their values and files), the gate, step 2's rule, the outcomes with their chances, realism, the read lists,
    step 0's definitions, the inputs' and the read path's sha256, olfsysm's build, OPEN_POINTS; 'sha256' of its contents
    by E168's rule (E175's `_lock_sha`). No simulation."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    lock175 = P.require_lock()
    rul175 = P.require_rulings(lock175)
    level = int(lock175['classes']['bounds_the_late_firing']['level'])
    e173, e173_file = e173_intervals()
    e179, e179_file = e179_flies_index()
    e84, e84_file = e84_interval()
    specs = step1_specs() + [make_spec(b, TAUM_DEFAULT) for b in BASES_READ]
    rec = dict(
        experiment=EXPERIMENT, part='lock', script=SCRIPT, entry=ENTRY, plan_note=PLAN_NOTE, planner=PLANNER,
        canonical_name=CANONICAL_NAME, commits=P._commits(), olfsysm=_olfsysm_build(),
        arms=dict(definition=("APL's time constant (apl_taum) at 1 s and at 3 s, for olfsysm's 0.05 s, at the "
                              "unrefitted family and at the fitted model's point (E175's bases), both response rates "
                              "held again"),
                  taum_values=list(TAUM_VALUES), taum_default=TAUM_DEFAULT, kwarg=TAUM_KW, bases=list(BASES_READ),
                  specs=[s.record() for s in specs],
                  path=("E175's Arm kwargs -> E175's simulate_read -> E136's hold_at extra_kws -> E83's build_simulator "
                        "-> make_fixed_param_kc_simulator -> fit_mb_model (mp.kc.apl_taum, before any simulation); the "
                        "same kwargs build the run again (E134's build_family); every read checks the built model's "
                        "mp.kc.apl_taum (check_taum)")),
        pulses=dict(flies=dict(P.PULSES), half=HALF_PULSE, tail=P.TAIL),
        runner=dict(script=P.SCRIPT, lock_sha256=lock175['sha256'], rulings_sha256=rul175['sha256'],
                    windows=dict(flies={p: dict(zip(('windows', 'record'), P.windows_for(p))) for p in PANELS},
                                 half=dict(windows={'onset': list(P.E173_WINDOWS['onset'])}, record={},
                                           reading="E134's: the stages over the whole 0.5 s, the onset window beside")),
                    bases={b: dict(z=lock175['bases'][b]['z'], description=P.BASES[b].description)
                           for b in BASES_READ},
                    hold=lock175['hold']),
        references=dict(text=("the arm's own base at the same pulse ('free', 'bounds the late firing', the gate); the "
                              "unrefitted family at the flies' pulses for E139's classes"),
                        flies={b: f"E175's reads of {b}" for b in BASES_READ},
                        half={FAMILY: "E136's family (E134's megamat held runs)", FITTED: "E136's A1"}),
        spreads="E175's: the SD over E175's family's eight wirings at the flies' pulses",
        classes=dict(text=CLASS_TEXT, gate_bar=GATE_BAR, margin_se=F.IMPROVE_SE, wirings=list(F.T_WIRINGS),
                     min_wirings_t=MIN_WIRINGS_T, half='held', measure="strength (E139's)", step2_bar=STEP2_BAR,
                     bound_level=level, bound_level_source=f"E175's lock (sha256 {lock175['sha256']})",
                     late_share_factor=P.LATE_SHARE_FACTOR),
        fall=dict(reading="E175's model_fall: the response rate late (2 to 3 s) over early (0.5 to 1 s), APL on, at "
                          "the boutons and the claws, each window through the curve set on the window of record",
                  intervals=e173, file=e173_file),
        form=dict(reading=("E179's index (the top third's fall over the bottom third's) by its reader of other "
                           "experiments' arms (external_arm_reads, model_reads, model_classes)"),
                  flies=e179, file=e179_file),
        traces=dict(reading=("as E84 reads the models: all KC x odor entries, 4 to 8.1 s over 0 to 2 s, APL off over "
                             "APL on, through E84's kernel"), flies=e84, file=e84_file, windows=[list(w) for w in
                                                                                                  TRACE_WINDOWS]),
        gate=GATE_TEXT, step2_rule=STEP2_TEXT, outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER),
        outcomes_beside=list(OUTCOMES_BESIDE), realism=REALISM_TEXT, apl_effect=APL_EFFECT_TEXT,
        score=("megamat's stage error with every stage and view, the fall, the form, the late firing with APL on and "
               "off, the bands, the APL effect, the somata with and without aa's entry, the flies' traces with APL "
               "output blocked (TNT), APL's level before the odor beside"),
        tested_on=("the values are fixed beforehand, and none is named on a panel; megamat is classed on T against the "
                   "held-out half; the fall's intervals rest on five bouton flies and four claw flies (E173, E179), so "
                   "the fall and the form are leads; the same held-out panels have judged every setting since the "
                   "stage fit"),
        concentrations=dict(megamat='10^-3', apl16=H.APPROX_CONC_NOTE),
        reads=reads_record(), wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)),
        step0=step0_record(),
        inputs={p: frame_sha256(B.panel_input(p)) for p in F.READ_PANELS},
        rests_on={f: P._file_entry(H.HERE / f) for f in CODE_FILES if f != SCRIPT},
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


DRAFT_NOTE = ("a draft for viki's planner: the lock record is made once (--part lock) after the rulings on its open "
              "points, before part I, and replaces this draft; require_lock refuses a draft")


def make_lock(draft: bool = False, log=print) -> dict:
    """Writes the lock: with `draft`, experiments/E180_lock.json only, marked a draft ('draft', DRAFT_NOTE; not over a
    lock that is not a draft); else experiments/E180_lock.json and results/.../lock.json, the same bytes, over a draft
    or nothing (a lock of the same contents is not rewritten; one that differs is refused, and so is any identity, read
    or score written before it). Then commit the copy."""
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
        raise PermissionError(f'identities, reads or scores exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(rec, indent=1) + '\n'
    P._put(LOCK_COPY, lambda q: q.write_text(txt))
    P._put(lock_path(), lambda q: q.write_text(txt))
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before part I')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's arms, read counts, classes' numbers and open points are the lock's (ValueError otherwise)."""
    bad = []
    a = lock.get('arms') or {}
    if list(a.get('taum_values') or []) != list(TAUM_VALUES) or a.get('taum_default') != TAUM_DEFAULT \
            or list(a.get('bases') or []) != list(BASES_READ):
        bad.append('the arms')
    rd = lock.get('reads') or {}
    if (rd.get('step1') or {}).get('n_reads') != STEP1_COUNT or (rd.get('step2') or {}).get('max_reads') != STEP2_MAX \
            or (rd.get('step2') or {}).get('per_arm') != STEP2_PER_ARM:
        bad.append('the reads')
    c = lock.get('classes') or {}
    if c.get('gate_bar') != GATE_BAR or c.get('step2_bar') != STEP2_BAR or c.get('min_wirings_t') != MIN_WIRINGS_T:
        bad.append('the classes')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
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


# ---------------------------------------------------------------------------
# part I: the identities

IDENTITY_WIRING = 'P3'
# (base, panel): E175's reads this path returns with apl_taum passed at olfsysm's 0.05 s
IDENTITY_READS: Tuple[Tuple[str, str], ...] = ((FAMILY, 'megamat'), (FITTED, 'megamat'), (FAMILY, 'apl16'))
IDENTITY_CHECKS: Tuple[str, ...] = tuple(f'e175|{b}|{p}' for b, p in IDENTITY_READS)
HOLD_PARAMS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                'wKCKC_scale')
# The hold's two factors, compared as its parameters are (this path's hold against E175's run file's 'hold').
HOLD_FACTORS: Tuple[str, ...] = ('thr_factor', 'apl_factor')
# Part I's gate on the hold (notes/E180_identity_ruling.md): each absolute parameter and factor within this relative
# difference of E175's run file reads as the same point of the hold's bisection. Its two bounds: one ulp in a factor
# moves a parameter by at most 4.4e-16 of its value, and two points of pyolfsysm's bisection (each new point at least
# 5 % of its bracket from every point tried, stopping under a bracket of 1e-9 log units) lie at least 5e-11 apart.
# Not E136's HOLD_TOL, which is on the response rates.
HOLD_PARAM_RTOL = 1e-12
IDENTITY_GATE = ("counts, responses, spike times and olfsysm's apl_taum exact; the hold's absolute parameters and its "
                 "two factors within a relative 1e-12 of E175's run file (the same point of the bisection), each value "
                 "within it and not equal a last-bit row (notes/E180_identity_ruling.md)")


def identity_spec() -> List[Tuple[Spec, str, str]]:
    """Part I's reads: (this path's spec at olfsysm's time constant, the panel, E175's tag it must return)."""
    return [(make_spec(b, TAUM_DEFAULT), p, P.read_tag(ReadPt(b, p, IDENTITY_WIRING))) for b, p in IDENTITY_READS]


def code_state() -> dict:
    """The state of the code a read runs (E175's `code_state` on CODE_FILES and olfsysm's build)."""
    return P.code_state(files=CODE_FILES)


def identity_paths(digest: str) -> Tuple[Path, Path]:
    """The identities of the code state `digest`: (identity_<its first 12 characters>.csv, .json)."""
    stem = f'identity_{str(digest)[:12]}'
    return out_dir() / f'{stem}.csv', out_dir() / f'{stem}.json'


def hold_rel_diff(a: float, b: float) -> float:
    """The relative difference of two of the hold's values: 0 where they are equal, else |a - b| / max(|a|, |b|); NaN
    where either is NaN (a value on one side only)."""
    a, b = float(a), float(b)
    if np.isnan(a) or np.isnan(b):
        return float('nan')
    if a == b:
        return 0.0
    return float(abs(a - b) / max(abs(a), abs(b)))


def hold_same_point(a: float, b: float, rtol: float = HOLD_PARAM_RTOL) -> bool:
    """Whether two of the hold's values are the same point of the hold's bisection: their `hold_rel_diff` at most
    `rtol` (False where either is NaN)."""
    r = hold_rel_diff(a, b)
    return bool(not np.isnan(r) and r <= rtol)


def _hold_row(base_row: dict, item: str, a: float, b: float) -> dict:
    """One row of the hold: `value` both values at 17 digits (this path's / E175's), `rel_diff` (`hold_rel_diff`),
    `differ` 0 at the same point of the bisection (within HOLD_PARAM_RTOL) and 1 otherwise (a NaN gives 1), and
    `last_bits` 1 where the two are at the same point and not equal."""
    a, b = float(a), float(b)
    r = hold_rel_diff(a, b)
    same = hold_same_point(a, b)
    return dict(base_row, item=item, value=f'{a:.17g} / {b:.17g}', rel_diff=r, differ=0 if same else 1,
                last_bits=int(same and a != b))


def _num_or_nan(x) -> float:
    return float('nan') if x is None else float(x)


def _hold_rows(base_row: dict, hold: Mapping, info: Mapping) -> List[dict]:
    """The hold's rows of one check (notes/E180_identity_ruling.md): each of HOLD_PARAMS with APL on and off ('off_')
    that either side records, this path's hold (`hold`) against E175's run file (`info`), and 'hold thr_factor' and
    'hold apl_factor', this path's factors against the run file's 'hold', left out where either side records no factor.
    Each row as `_hold_row`: 0 differing within HOLD_PARAM_RTOL, a value within it and not equal flagged `last_bits`."""
    rows = []
    for pre, ps, ref in (('', hold['params'], info.get('params') or {}),
                         ('off_', hold['params_off'], info.get('params_off') or {})):
        for k in HOLD_PARAMS:
            if k in ps or k in ref:
                rows.append(_hold_row(base_row, f'hold {pre}{k}', _num_or_nan(ps.get(k)), _num_or_nan(ref.get(k))))
    ref_hold = info.get('hold') or {}
    for k in HOLD_FACTORS:
        if hold.get(k) is not None and ref_hold.get(k) is not None:
            rows.append(_hold_row(base_row, f'hold {k}', float(hold[k]), float(ref_hold[k])))
    return rows


def identity_e175(base: str, panel: str, lock175: Mapping, log=print) -> List[dict]:
    """Part I, one read: the base with apl_taum passed at olfsysm's 0.05 s at the panel's flies' pulse on
    IDENTITY_WIRING through this path (`make_spec`'s arm, E175's `simulate_read`) against E175's read of the base: 0
    differing counts and responses, the same spike times and olfsysm's mp.kc.apl_taum 0.05 in the built model, exactly;
    the hold's absolute parameters and its two factors within a relative HOLD_PARAM_RTOL of those its run.json records
    (`_hold_rows`; notes/E180_identity_ruling.md). Every row carries `ref_host` and `ref_time`, the host and time of
    E175's read from its run file. A row with `differ` None where E175's read is not on hand."""
    from experiments import E134_population_baseline as B
    from experiments import E82_protocol_runs as E82R
    from kcq import stage_readings as R
    spec = make_spec(base, TAUM_DEFAULT)
    tag = P.read_tag(ReadPt(base, panel, IDENTITY_WIRING))
    run = P.load_read_run(tag, windows=False)
    sp = P.load_spike_times(tag)
    info = dict((run.info or {}) if run is not None else {})
    base_row = dict(check=f'e175|{base}|{panel}', wiring=IDENTITY_WIRING, against=f'E175:{tag}', arm=spec.name,
                    ref_host=info.get('host'), ref_time=info.get('time'))
    if run is None or sp is None or not info.get('params'):
        return [dict(base_row, item=f"E175's read {tag}", differ=None, value='not on hand')]
    check_memory()
    rr = P.simulate_read(spec.arm(), panel, IDENTITY_WIRING, P.lock_z(lock175, base),
                         label=f'E180 identity {spec.name}_{panel}_{IDENTITY_WIRING}')
    base_row.update(seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    got = built_taum(rr)
    rows = [dict(base_row, item='olfsysm apl_taum', value=f'{got:.17g}', differ=int(got != TAUM_DEFAULT))]
    key = ['odor', 'kc', 'step']
    for c in R.CONDITIONS:
        mine, sv = rr['out'][c], run.conditions[c]
        for k in ('spike_counts', 'responses'):
            rows.append(dict(base_row, item=f'{c} {k}', differ=B._differ(R._abbrev(mine[k]), R._abbrev(sv[k]))))
        eq = E82R.spikes_equal(rr['spikes'][c].sort_values(key).reset_index(drop=True),
                               sp[c].sort_values(key).reset_index(drop=True))
        rows.append(dict(base_row, item=f'{c} spike times', differ=0 if eq else 1))
    rows += _hold_rows(base_row, rr['hold'], info)
    log(f"E180 identity {tag}: {sum(int(r['differ'] or 0) for r in rows)} differing, "
        f"{sum(int(r.get('last_bits') or 0) for r in rows)} last-bit rows (E175's read made on {info.get('host')}; "
        f"{rr['seconds']:.0f} s, peak {rr['peak_rss_gb']} GB)")
    del rr
    gc.collect()
    return rows


def identity_last_bits(tab: pd.DataFrame) -> List[dict]:
    """The rows of `tab` flagged `last_bits` (a hold's value within HOLD_PARAM_RTOL of E175's and not equal to it),
    each with its check, wiring, item, value, rel_diff, ref_host (the host of E175's read) and host (this path's);
    none for a table without the column."""
    if not len(tab) or 'last_bits' not in tab:
        return []
    lb = pd.to_numeric(tab['last_bits'], errors='coerce').fillna(0) != 0
    cols = [c for c in ('check', 'wiring', 'item', 'value', 'rel_diff', 'ref_host', 'host') if c in tab]
    out = tab[lb][cols].to_dict('records')
    for r in out:
        if 'rel_diff' in r:
            r['rel_diff'] = float(r['rel_diff'])
    return out


def identity_summary(tab: pd.DataFrame, lock: Mapping) -> dict:
    """The identities' record of their rows, under the gate of notes/E180_identity_ruling.md (`gate`, IDENTITY_GATE;
    the hold's rows' `differ` already read to HOLD_PARAM_RTOL, `_hold_rows`): 'complete' where every check of
    IDENTITY_CHECKS is read (none 'not on hand'), 'exact' where complete and every row has 0 differing, the failed
    rows, each check's seconds and memory; 'hold_rtol'; 'last_bits', the rows within the tolerance and not equal
    (`identity_last_bits`, none for a table without the column); 'bitwise' where exact with no last-bit row."""
    have = set(tab.check.astype(str)) if len(tab) else set()
    d = pd.to_numeric(tab['differ'], errors='coerce') if len(tab) else pd.Series(dtype=float)
    complete = bool(set(IDENTITY_CHECKS) <= have and d.notna().all())
    exact = bool(complete and (d == 0).all())
    last = identity_last_bits(tab)
    return dict(lock_sha256=lock['sha256'], complete=complete, exact=exact,
                missing=sorted(set(IDENTITY_CHECKS) - have),
                not_on_hand=tab[d.isna()][['check', 'item']].to_dict('records') if len(tab) else [],
                failed=tab[d.fillna(0) != 0][['check', 'wiring', 'item']].to_dict('records') if len(tab) else [],
                timing=(tab.groupby(['check'])[['seconds', 'peak_rss_gb']].max().reset_index().to_dict('records')
                        if len(tab) and 'seconds' in tab else []),
                hold_rtol=HOLD_PARAM_RTOL, last_bits=last, bitwise=bool(exact and not last), gate=IDENTITY_GATE)


def part_identity(log=print) -> dict:
    """Part I under the committed lock and rulings, for the code as it stands (`code_state`): `identity_e175` for each
    of IDENTITY_READS; identity_<digest[:12]>.csv (written as the checks go) and .json (last). The gate is that of
    notes/E180_identity_ruling.md (IDENTITY_GATE): counts, responses, spike times and apl_taum exact, the hold's
    parameters and factors within HOLD_PARAM_RTOL, each last-bit row listed with both hosts ('last_bits', 'bitwise'
    beside 'exact'). A record of this state under the lock that is complete and exact is returned without simulating;
    one that is not is kept under a dated name. A record of a code state that reads which is not exact under this gate
    is outcome (z)."""
    from experiments import E134_population_baseline as B
    lock = require_lock()
    require_rulings(lock)
    lock175 = P.require_lock()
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
    log(f"E180 identities: code state {state['digest'][:12]} (olfsysm build {state['olfsysm_source_sha256'][:12]}), "
        f'{P._now()}')
    rows: List[dict] = []
    extra = dict(lock_sha256=lock['sha256'], code_digest=state['digest'], host=P._host(),
                 **{k: v for k, v in P._commits().items() if k in ('queue_commit', 'pyolfsysm_commit')})
    for base, panel in IDENTITY_READS:
        rows.extend(dict(r, time=P._now(), **extra) for r in identity_e175(base, panel, lock175, log))
        P._put(cp, lambda q: pd.DataFrame(rows).to_csv(q, index=False))
    if code_state()['digest'] != state['digest']:
        raise RuntimeError('the code changed while the identities were made: no record written (make them again)')
    tab = pd.DataFrame(rows)
    rec = dict(part='identity', script=SCRIPT, **identity_summary(tab, lock), code_state=state, csv=cp.name,
               csv_sha256=P._sha256_file(cp), seconds=round(time.time() - t0, 1),
               model=H.model_provenance(orn_deltas=B.panel_input('megamat')), host=P._host(), time=P._now(),
               **P._commits())
    P._write_json(jp, rec)
    log(f"E180 identities ({jp.name}): complete {rec['complete']}, exact {rec['exact']}, bitwise {rec['bitwise']}"
        + (f"; failed {rec['failed']}" if rec['failed'] else '')
        + (f"; last-bit rows {[(x['check'], x['item']) for x in rec['last_bits']]}" if rec['last_bits'] else '')
        + f' ({rec["seconds"]:.0f} s)')
    return rec


def identity_record(lock: Mapping, digest: str) -> dict:
    """The identities of the code state `digest`: under the lock's sha256 and complete (PermissionError otherwise), and
    exact (RuntimeError otherwise)."""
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
    """The identity record of the code as it stands (`code_state`, or `state`), complete and exact. A lane refuses
    without it."""
    state = code_state() if state is None else state
    return identity_record(lock, str(state['digest']))


def require_identity_of_reads(lock: Mapping, reads: pd.DataFrame) -> dict:
    """The identity record of every code digest among the reads: PermissionError for a read without a digest or a
    digest without a complete record; one that is not exact gives exact False (outcome (z))."""
    if not len(reads):
        return dict(exact=True, n_reads=0, digests={})
    d = (reads['code_digest'] if 'code_digest' in reads else pd.Series([None] * len(reads), index=reads.index))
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
# the rulings on OPEN_POINTS (viki's planner's, before any read)

RULINGS_COPY = H.HERE / 'experiments' / 'E180_rulings.json'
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
    experiments/E180_rulings.json and results/.../rulings.json, the same bytes; one of other contents is not
    rewritten. Then commit the copy: part I and the lanes open with it."""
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
    """The planner's rulings on the lock's open points: experiments/E180_rulings.json committed with no change, the
    same bytes as results/.../rulings.json, `check_rulings`. PermissionError otherwise."""
    from kcq import stage_readings as R
    copy = RULINGS_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f"{copy.name}: no rulings on the lock's open points yet (a planner rules before any read)")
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
    """Imports the Python modules of CODE_FILES now (a module first imported later would be read as it stands then)."""
    import importlib
    for f in CODE_FILES:
        if f.endswith('.py') and f != SCRIPT:
            importlib.import_module(f[:-len('.py')].replace('/', '.'))


def lane_code_state() -> dict:
    """The code state a lane runs: `code_state` before and after the read path's modules are imported, which must
    agree (RuntimeError otherwise)."""
    before = code_state()
    _import_read_path()
    state = code_state()
    if state['digest'] != before['digest']:
        raise RuntimeError('the code changed as the lane started: start it again')
    return state


def step2_gate() -> dict:
    """Step 2's arms as the score names them (classes.json 'step2'); {} before the score."""
    return dict(P._read_json(out_dir() / 'classes.json').get('step2') or {})


def part_lane(part: str, lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = P.DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a part's reads (`planned_reads`; step 2's from the score's gate), the list reversed with `reverse`,
    skipping what is done or claimed elsewhere; under the committed lock, the planner's rulings and E175's lock, with
    the identity record of the code it runs (`require_identity` of `lane_code_state`); each read's row records the
    lock's sha256 and the code digest. After a read, once the memory passes `max_rss_gb`, the process exits with E175's
    EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    require_rulings(lock)
    lock175 = P.require_lock()
    state = lane_code_state()
    require_identity(lock, state)
    gate = step2_gate() if part == 'step2' else None
    if part == 'step2' and not (gate or {}).get('arms'):
        log('E180 step 2: the score names no arm (classes.json step2); nothing to read')
        return 0
    ctx = P.Ctx(EXPERIMENT, SCRIPT, out_dir(), tuple(read_dirs()), str(lock['sha256']), label=LABEL,
                code_digest=state['digest'])
    pts = planned_reads(part, gate)
    n = 0
    for spec, pt in (pts[::-1] if reverse else pts):
        row = read(spec, pt, lane, ctx, P.lock_z(lock175, spec.base), reclaim=reclaim, done=set(reads_table().tag),
                   log=log)
        if row is None:
            continue
        n += 1
        if max_rss_gb and P.rss_gb() > float(max_rss_gb):
            log(f'E180 lane {lane}: memory {P.rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{P.EXIT_RESTART} to be restarted')
            sys.exit(P.EXIT_RESTART)
    log(f'E180 lane {lane} {part}: {n} reads made, {P._now()}')
    return n


def part_step3(log=print) -> None:
    """Step 3 (STEP3_TEXT): gated on step 0 ('a form passes at the PN stage') and on an olfsysm option off by default
    (the slowed lateral term as a pyolfsysm keyword, or the adapting input as an olfsysm option), which Yang or Tom
    decide and may stop before it is coded. Not implemented."""
    raise NotImplementedError("E180 step 3 waits on step 0's class and on an olfsysm option that Yang or Tom decide")


def part_list(log=print) -> None:
    """Prints every planned read of step 1 (and step 2 once the score names its arms) with its tag and state."""
    done = set(reads_table().tag)
    claims = {p.name for p in (out_dir() / 'claims').glob('*')} if (out_dir() / 'claims').exists() else set()
    for part in ('step1', 'step2'):
        gate = step2_gate() if part == 'step2' else None
        if part == 'step2' and not (gate or {}).get('arms'):
            log('step2: no arm named yet')
            continue
        pts = planned_reads(part, gate)
        log(f'{part}: {len(pts)} reads')
        for _, pt in pts:
            t = P.read_tag(pt)
            log(f"  {t}  {'done' if t in done else 'claimed' if t in claims else '-'}")


# ---------------------------------------------------------------------------
# the score: names and loaders

VIEW = P.RECORD
# the bases at 0.5 s: the names of record with E136's score functions
REFS_HALF: Dict[str, str] = {FAMILY: 'family', FITTED: 'A1'}


def variant_name(arm: str) -> str:
    """The name an arm's reads (or a base's, E175's reads) are registered under with E136's score functions:
    'E180:<arm>@record' (the stages as saved)."""
    return f'E180:{arm}@{VIEW}'


def parse_variant_name(name: str) -> str:
    s = str(name)
    if not s.startswith('E180:') or not s.endswith(f'@{VIEW}'):
        raise ValueError(f'{name!r} is not an E180 variant')
    return s[len('E180:'):-len(f'@{VIEW}')]


def dirs_of(arm: str) -> List[Path]:
    """Where an arm's runs are: E175's read folders for its bases, E180's for the slowed arms."""
    return P.read_dirs() if arm in BASES_READ else read_dirs()


def load_variant_run(pt, claw_after: bool = False):
    """The run of a registered E180 name's point for E136's score functions: the read as saved (E175's
    `load_read_run`, without the other windows), from E175's folders for a base, else E180's; None if absent."""
    arm = parse_variant_name(pt.arm)
    return P.load_read_run(P.read_tag(ReadPt(arm, pt.panel, pt.wiring)), dirs=dirs_of(arm), windows=False)


def register(F, arms: Sequence[str]) -> None:
    """Registers arms (by name; the bases as E175's reads) with E136's score functions."""
    for a in arms:
        F.register_variant(variant_name(a), load_variant_run)


def stages_read(F) -> Tuple[str, ...]:
    """The stages the score reads (E136's stage classes on the measure in force), recorded in stage_classes.json;
    RuntimeError if a stage is not readable."""
    cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
    P._write_json(out_dir() / 'stage_classes.json', dict(measure=F.MEASURE, classes=cl, time=P._now(), host=P._host(),
                                                         **P._commits()))
    bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
    if bad:
        raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
    return tuple(F.LOSS_STAGES)


def _tags(*groups) -> List[str]:
    return [P.read_tag(ReadPt(a, p, w)) for a, p, ws in groups for w in ws]


def _rows_of(reads: pd.DataFrame, arm: str, panel: str) -> pd.DataFrame:
    if not len(reads) or 'arm' not in reads:
        return pd.DataFrame()
    return reads[(reads.arm.astype(str) == arm) & (reads.panel.astype(str) == panel)]


def wirings_read(have: set, arm: str, panel: str) -> Tuple[str, ...]:
    """The wirings an arm's reads on a panel cover: the eight where all are on hand, else T's four where those are, else
    ()."""
    from experiments import E136_stage_population_fit as F
    for ws in (F.WIRINGS, F.T_WIRINGS):
        if all(t in have for t in _tags((arm, panel, ws))):
            return tuple(ws)
    return ()


# ---------------------------------------------------------------------------
# the score: the classes (pure functions of planted or scored values)


def t_mean(v: Mapping[str, float], wirings: Sequence[str]) -> Optional[float]:
    """The mean over `wirings` of a per-wiring mapping; None where one is missing or not finite."""
    if not v or any(w not in v or v[w] is None or not np.isfinite(float(v[w])) for w in wirings):
        return None
    return float(np.mean([float(v[w]) for w in wirings]))


def fall_classes(rows: pd.DataFrame, ivals: Optional[Mapping[str, Mapping[str, float]]], wirings: Sequence[str],
                 min_wirings: int = MIN_WIRINGS_T) -> dict:
    """"Gives the flies' fall at a stage" and "falls past it" from one arm's rows of E175's `model_fall` (per wiring and
    stage: 'ratio', 'regions_differ', or 'note' where the reading failed): per stage the wirings inside E173's 90 %
    interval (inclusive) and under it (strict), each class on `min_wirings` of `wirings`, the ratios, T's mean, and a
    near-tie where a count is at the need or one under it. A wiring whose windows keep different regions, or whose
    reading failed, counts as neither. 'not read' until every wiring has a row at both stages; "waits for E173's
    intervals" without them.

    The rulings' edit 4 (point falls_past_reading): per stage `n_read`, the wirings read (neither different regions nor
    a failed reading), and `classed`, `n_read` at least `min_wirings`; a stage not classed has neither class and is
    listed in `not_classed`, so that the letter is written with it and no class rests silently on wirings not read."""
    ws = [str(w) for w in wirings]
    if ivals is None:
        return dict(status="waits for E173's intervals")
    tab = {}
    for s in P.FALL_STAGES:
        x = rows[rows.stage == s] if len(rows) and 'stage' in rows else pd.DataFrame(columns=['wiring'])
        x = x.assign(wiring=x.wiring.astype(str)) if len(x) else x
        tab[s] = x.drop_duplicates('wiring', keep='last').set_index('wiring') if len(x) else x
    missing = [f'{w} {s}' for s in P.FALL_STAGES for w in ws if w not in tab[s].index]
    if missing:
        return dict(status=P.NOT_READ, missing=missing)
    out = dict(status='read', wirings=ws, min_wirings=int(min_wirings), stages={})
    for s in P.FALL_STAGES:
        x = tab[s].reindex(ws)
        ratio = pd.to_numeric(x['ratio'], errors='coerce') if 'ratio' in x else pd.Series(np.nan, index=ws)
        differ = x['regions_differ'].map(P._truthy) if 'regions_differ' in x else pd.Series(False, index=ws)
        ok = ratio.notna() & ~differ.astype(bool)
        iv = ivals[s]
        r = ratio[ok]
        inside = int(r.between(iv['lo'], iv['hi']).sum())
        below = int((r < iv['lo']).sum())
        above = int((r > iv['hi']).sum())
        n_read = int(ok.sum())
        classed = bool(n_read >= min_wirings)
        gives, past = classed and inside >= min_wirings, classed and below >= min_wirings
        out['stages'][s] = dict(
            interval=dict(lo=float(iv['lo']), hi=float(iv['hi'])), inside=inside, below=below, above=above,
            n_read=n_read, classed=classed,
            not_read=[w for w in ws if not ok[w]], ratios={w: (float(ratio[w]) if ok[w] else None) for w in ws},
            t_mean=float(r.mean()) if len(r) == len(ws) else None, gives=bool(gives and not past),
            falls_past=bool(past and not gives),
            near_tie=bool(inside in (min_wirings - 1, min_wirings) or below in (min_wirings - 1, min_wirings)))
    st = out['stages']
    out['gives_both'] = all(st[s]['gives'] for s in P.FALL_STAGES)
    out['gives_at'] = [s for s in P.FALL_STAGES if st[s]['gives']]
    out['falls_past_at'] = [s for s in P.FALL_STAGES if st[s]['falls_past']]
    out['not_classed'] = [s for s in P.FALL_STAGES if not st[s]['classed']]
    return out


def bracket(t_means: Mapping[float, Optional[float]], iv: Mapping[str, float]) -> Optional[str]:
    """Whether the two values bracket the flies at a stage (the open point 'bracket'): from the response rate late over
    early on T's mean at each value (`t_means`: taum -> mean, None where not read): 'brackets' where one lies above
    E173's interval and the other under it, 'inside' where one lies inside, 'above' or 'under' where both do; None
    while a value is missing."""
    v = [x for x in t_means.values()]
    if len(v) < 2 or any(x is None for x in v):
        return None
    where = ['inside' if iv['lo'] <= x <= iv['hi'] else 'above' if x > iv['hi'] else 'under' for x in v]
    if 'inside' in where:
        return 'inside'
    if 'above' in where and 'under' in where:
        return 'brackets'
    return where[0]


def reached(tau: float, a: float, b: float, t0: float = KC_START) -> float:
    """The mean over [a, b] (s) of 1 - exp(-(t - t0) / tau), that is 1 - tau / (b - a) (exp(-(a - t0) / tau) -
    exp(-(b - t0) / tau)): the share of its level that a first-order filter with time constant `tau` (s), started at 0
    at `t0` under a constant drive, has reached on average over the window (the rulings' edit 2; olfsysm's APL, started
    at 0 at the KC layer's first step, KC_START)."""
    tau, a, b, t0 = float(tau), float(a), float(b), float(t0)
    if not (tau > 0 and b > a and a >= t0):
        raise ValueError(f'{tau=}, {a=}, {b=}, {t0=}')
    return float(1.0 - tau / (b - a) * (np.exp(-(a - t0) / tau) - np.exp(-(b - t0) / tau)))


def settling_of(apl: Optional[pd.DataFrame], taum: float, early: str = 'early', late: str = 'late') -> dict:
    """APL's settling beside its classes (the rulings' edit 2, point apl_pre_odor), from one read's 'apl' table (odors x
    E134's 'pre', -0.5 to 0 s, and 'pre_settled', -0.25 to 0 s, and the named windows' means, E175's): per odor APL's
    spontaneous level estimated from the settled pre-odor window by the filter's equation, level = pre_settled /
    reached(taum, -0.25, 0), and the settling's part of APL's rise from `early` to `late`, level x (reached over `late`
    - reached over `early`); per read `settling_share`, the sum over the odors of the settling's rise over the sum of
    the rise (`late` less `early`), None where that sum is not above 0. The check: `pre_ratio`, the mean of
    'pre_settled' over the mean of 'pre', against `pre_ratio_expected`, reached(taum, -0.25, 0) / reached(taum, -0.5,
    0) (1.459 at 1 s, 1.486 at 3 s); a lower ratio says the drive falls as APL rises, and the share is then an upper
    estimate. An estimate from window means under a constant spontaneous drive, not a measurement, in no class; 'not
    read' where a column is missing."""
    from kcq import stage_readings as R
    need = ('pre', 'pre_settled', early, late)
    if apl is None or any(c not in apl for c in need):
        return dict(status=P.NOT_READ, missing=[c for c in need if apl is None or c not in apl])
    x = {c: pd.to_numeric(apl[c], errors='coerce').to_numpy(dtype=float) for c in need}
    r_set, r_pre = reached(taum, *R.SETTLED_PRE_WINDOW), reached(taum, *R.PRE_WINDOW)
    r_early, r_late = reached(taum, *P.E173_WINDOWS[early]), reached(taum, *P.E173_WINDOWS[late])
    level = x['pre_settled'] / r_set
    s_rise = level * (r_late - r_early)
    rise = x[late] - x[early]
    ok = np.isfinite(level) & np.isfinite(rise)
    tot = float(rise[ok].sum())
    pre = float(np.nanmean(x['pre']))
    return dict(status='read', taum=float(taum), windows=[early, late],
                reached=dict(pre=r_pre, pre_settled=r_set, early=r_early, late=r_late),
                level=float(np.mean(level[ok])) if ok.any() else None,
                settling_rise=float(np.mean(s_rise[ok])) if ok.any() else None,
                rise=float(np.mean(rise[ok])) if ok.any() else None,
                settling_share=float(s_rise[ok].sum() / tot) if tot > 0 else None,
                pre_ratio=float(np.nanmean(x['pre_settled']) / pre) if pre > 0 else None,
                pre_ratio_expected=float(r_set / r_pre), n_odors=int(ok.sum()))


def gate_record(megamat: Optional[bool], bands: Mapping, panels: Mapping, step2_failed: Sequence[str] = ()) -> dict:
    """The gate's record (the rulings' edit 3, points improves_on_base and band_rule): 'megamat', `improves_on_base`'s
    reading; 'e', megamat's part with the bands read and none left (None until megamat and the arm's four APL16 reads
    on T are read; the holds of its eight step-1 reads are met wherever an arm's record is read); 'open', 'e' with no
    reading on hand worse than the base's beyond its spread on T (`panels_against_base`'s 'worse'; the APL16 somata are
    step 1's reads and count at once); 'met', 'open' with every panel of E136's HOLDS_PANELS read (HOLD_FAILS where a
    read of step 2 fails its hold, `step2_failed`); 'state', the words (e) is written with: "its panels wait on step 2",
    "the gate is met" or "<readings> pay" (None where 'e' is not true); 'improves', equal to 'open'."""
    br = (bands or {}).get('status') == 'read'
    e = None if megamat is None or not br else bool(megamat and not bands.get('outside'))
    worse = list((panels or {}).get('worse') or [])
    missing = list((panels or {}).get('missing') or [])
    opn = None if e is None else bool(e and not worse)
    met = P.HOLD_FAILS if step2_failed else (None if opn is None else bool(opn and not missing))
    state = None
    if e:
        state = (' and '.join(READING_WORDS.get(k, k) for k in worse) + ' pay' if worse else
                 P.HOLD_FAILS if step2_failed else 'its panels wait on step 2' if missing else 'the gate is met')
    return dict(megamat=megamat, e=e, open=opn, met=met, state=state, improves=opn,
                no_class_outside_band=bool(bands.get('outside')) if br else None)


def improves_on_base(F, arm_v: Optional[Mapping[str, Mapping[str, float]]],
                     base_v: Optional[Mapping[str, Mapping[str, float]]], spreads: Mapping[str, float],
                     stages: Sequence[str], wirings: Sequence[str], bar: float = GATE_BAR) -> dict:
    """The gate on megamat (the open point 'improves_on_base'): E136's `compare` of megamat's stage error with the
    base's on `wirings` (two standard errors with the spread at the pulse), the mean change under -`bar`, and no
    megamat stage's mean change above its spread. 'not read' without the values."""
    ws = list(wirings)
    if not arm_v or not base_v or any(w not in arm_v or w not in base_v for w in ws) or 'stage' not in spreads:
        return dict(status=P.NOT_READ, improves=None)
    cmp = F.compare({w: arm_v[w]['stage'] for w in ws}, {w: base_v[w]['stage'] for w in ws}, spreads['stage'], ws)
    ch = {s: float(np.mean([arm_v[w][s] - base_v[w][s] for w in ws])) for s in stages}
    worse = [s for s in stages if ch[s] > spreads.get(s, np.inf)]
    imp = bool(cmp.get('improves') and cmp['change'] < -float(bar) and not worse)
    return dict(status='read', improves=imp, compare=cmp, change=cmp.get('change'), bar=float(bar), stage_changes=ch,
                stage_worse=worse)


def panels_against_base(F, arm_pv: Mapping, base_pv: Mapping, spreads: Mapping[str, float],
                        wirings: Sequence[str]) -> dict:
    """The gate's held-out panels against the base after step 2: per panel of E136's HOLDS_PANELS, E136's `compare` on
    `wirings` with the panel's spread; 'worse' where a panel's change is above its spread; 'not read' while one is
    missing."""
    out, worse, missing = {}, [], []
    for key in F.HOLDS_PANELS:
        k = '/'.join(key)
        a, b = (arm_pv or {}).get(key, {}), (base_pv or {}).get(key, {})
        if any(w not in a or w not in b for w in wirings):
            missing.append(k)
            continue
        c = F.compare(a, b, float(spreads.get(k, np.nan)), list(wirings))
        out[k] = c
        if c.get('worse_than_spread'):
            worse.append(k)
    return dict(status=P.NOT_READ if missing else 'read', panels=out, worse=worse, missing=missing)


def e139_class(F, arm: str, stages: Sequence[str], arm_v, fam_v, arm_pv, fam_pv, spreads: Mapping[str, float],
               flags_arm: Mapping[str, str], flags_fam: Mapping[str, str], guard: Optional[Mapping] = None) -> dict:
    """E139's class of a step-2 arm against the unrefitted family at the flies' pulses (E177's `e139_class`): E136's
    `classify` on T against the held-out half, the held-out panels on hand, the guard on every view where given.
    'not read' without the megamat values."""
    if not arm_v or not fam_v or not spreads:
        return dict(status=P.NOT_READ, reads=['the megamat values'], cls=None, improves=None)
    g = None
    if guard and guard.get('arm') and guard.get('family'):
        g = dict(mega={F.FAMILY: guard['family'], arm: guard['arm']},
                 panels={F.FAMILY: guard.get('family_panels') or {}, arm: guard.get('arm_panels') or {}},
                 spreads=dict(guard.get('spreads') or {}))
    c = F.classify(arm, stages, {F.FAMILY: fam_v, arm: arm_v}, {F.FAMILY: fam_pv or {}, arm: arm_pv or {}},
                   dict(spreads), {arm: dict(flags_arm or {}), F.FAMILY: dict(flags_fam or {})}, {}, None, g)
    return dict(status='read', cls=c['cls'], improves=bool(c['improves']), megamat=c['megamat'], stages=c['stages'],
                panels=c['panels'], stage_worse=c['stage_worse'], guard_worse=c['guard_worse'],
                panel_worse=c['panel_worse'], panel_missing=c['panel_missing'], reasons=list(c['reasons']))


def trace_window_means(responses: pd.DataFrame, spikes: pd.DataFrame, rise: float, decay: float,
                       windows: Sequence[Tuple[float, float]] = TRACE_WINDOWS) -> Dict[Tuple[str, float, float], float]:
    """E84's `predicted_window_means` for one condition (done again here, so that E84's module is not imported): per
    selection ('resp', the responses; 'all', every KC x odor entry) and window, the mean over the selection's entries of
    the spikes' kernel-convolved signal over the window (`H.indicator_kernel_integral`, the indicator kernel's rise and
    decay in s)."""
    R = responses.to_numpy(dtype=float) > 0.5
    tt = spikes.time_s.to_numpy(dtype=float)
    isr = R[spikes.kc.to_numpy(), spikes.odor.to_numpy()] if len(spikes) else np.zeros(0, dtype=bool)
    out = {}
    for kind, sel, n in (('resp', isr, int(R.sum())), ('all', np.ones_like(isr), R.size)):
        tu, cnt = np.unique(tt[sel], return_counts=True)
        for a, b in windows:
            area = ((H.indicator_kernel_integral(b - tu, rise, decay) - H.indicator_kernel_integral(a - tu, rise, decay))
                    @ cnt) if len(tu) else 0.0
            out[(kind, a, b)] = float(area / (b - a) / max(n, 1))
    return out


def tnt_ratio(responses: Mapping[str, pd.DataFrame], spikes: Mapping[str, pd.DataFrame], rise: float, decay: float,
              selection: str = E84_SELECTION) -> float:
    """The model's late-over-early signal with APL off relative to APL on, as E84 reads the models (the open point
    'tnt_ratio'): (off / on over 4 to 8.1 s) over (off / on over 0 to 2 s) of `trace_window_means`; NaN where an APL-on
    window's signal is 0."""
    m = {c: trace_window_means(responses[c], spikes[c], rise, decay) for c in ('on', 'off')}
    rat = {}
    for a, b in TRACE_WINDOWS:
        on, off = m['on'][(selection, a, b)], m['off'][(selection, a, b)]
        rat[(a, b)] = off / on if on > 0 else np.nan
    return float(rat[(4.0, 8.1)] / rat[(0.0, 2.0)])


def step1_complete(r: Mapping) -> bool:
    """An arm's record has its eight step-1 reads on hand, or a failed hold among those on hand (`arm_record`'s
    'step1_complete'; a record without it, as before the rulings, is complete once read or with a failed hold)."""
    return bool(r.get('step1_complete', r.get('status') in ('read', P.HOLD_FAILS)))


def form_state(r: Mapping) -> Optional[str]:
    """None where an arm's record has the form read at both stages (E179's classes, 'read' or a failed hold), else the
    reason it is not read."""
    f = r.get('form') or {}
    if not any(s in f for s in P.FALL_STAGES):
        return str(f.get('status') or P.NOT_READ)
    bad = [f"{s}: {(f.get(s) or {}).get('status', P.NOT_READ)}" for s in P.FALL_STAGES
           if (f.get(s) or {}).get('status') not in ('read', P.HOLD_FAILS)]
    return '; '.join(bad) or None


def _e_of(r: Mapping) -> bool:
    g = r.get('gate') or {}
    return bool(g.get('e') if 'e' in g else g.get('improves'))


def _stages_words(stages: Sequence[str], the: bool = True) -> str:
    w = ' and '.join(STAGE_WORDS.get(s, s)[len('the '):] for s in stages)
    return f'the {w}' if the else w


def outcome_letters(identity_exact: bool, recs: Mapping[str, Mapping], step0: Optional[Mapping],
                    letter_waits: Sequence[str] = (), form_status: Optional[str] = None) -> dict:
    """The outcomes (the open point 'letter_complete'): (z) where an identity is not exact; else, once every arm's fall
    is read at both stages or it has a failed hold, the first of (a) an arm gives the fall at both stages, (b) one gives
    it at one stage or falls past it at one, (c) none; None while an arm waits (named), or while a base's read with a
    failed hold makes the letter wait. Beside: (d) an arm has the flies' form at a stage, (e) an arm improves on its
    base with its hold met inside every band, (f) step 0's 'a form passes at the PN stage' (None until step 0's record),
    (g) the arms with a failed hold.

    The rulings (points letter_complete, failed_holds, falls_past_reading, form_reader, improves_on_base; edits 3 to 5):
    the letter is given once it cannot change: it waits until every arm is `step1_complete` (its eight step-1 reads on
    hand, or a failed hold among them). 'qualifiers': per arm the stages not classed ('not_classed'), and the arms
    without a class whose megamat reads, described, give the fall or fall past it at a stage ('described');
    'letter_written', the letter with AS_RUN and its qualifiers. (d) lists (arm, stage, written) for every stage whose
    index class is met ('d', E179's words); where the form is not read ('d_status', from `form_status` or the arms'
    records) (d) is not given. (e) is given beside where an arm's gate['e'] is true ('improves' for a record without
    'e'), with 'e_state' per arm."""
    beside, waits = [], []
    held = {a: r for a, r in recs.items() if r.get('status') == 'read'}
    failed = sorted(a for a, r in recs.items() if r.get('status') == P.HOLD_FAILS)
    for a, r in recs.items():
        if not step1_complete(r) or r.get('status') not in ('read', P.HOLD_FAILS):
            waits.append(a)
        elif r.get('status') == 'read' and (r.get('fall') or {}).get('status') != 'read':
            waits.append(a)
    if form_status is not None:
        d_status = 'read' if form_status == 'read' else str(form_status)
    else:
        nr = [f'{a}: {form_state(r)}' for a, r in held.items() if form_state(r)]
        d_status = f"not read: {'; '.join(nr)}" if nr else 'read'
    d = ([dict(arm=a, stage=s, written=((r.get('form') or {}).get(s) or {}).get('written'))
          for a, r in held.items() for s in P.FALL_STAGES if ((r.get('form') or {}).get(s) or {}).get('has')]
         if d_status == 'read' else [])
    if d:
        beside.append('d')
    e_state = {a: (r.get('gate') or {}).get('state') for a, r in held.items() if _e_of(r)}
    if e_state:
        beside.append('e')
    f = None if not step0 else bool(any(v.get('passes') for v in (step0.get('passes') or {}).values()))
    if f:
        beside.append('f')
    if failed:
        beside.append('g')
    if not identity_exact:
        letter = 'z'
    elif waits or letter_waits:
        letter = None
    elif any(r['fall']['gives_both'] for r in held.values()):
        letter = 'a'
    elif any(r['fall']['gives_at'] or r['fall']['falls_past_at'] for r in held.values()):
        letter = 'b'
    else:
        letter = 'c'
    not_classed = {a: list(r['fall']['not_classed']) for a, r in held.items()
                   if (r.get('fall') or {}).get('not_classed')}
    described = {}
    for a in failed:
        dsc = (recs[a].get('described') or {}).get('fall') or {}
        if dsc.get('status') == 'read' and (dsc.get('gives_at') or dsc.get('falls_past_at')):
            described[a] = dict(gives_at=list(dsc.get('gives_at') or []),
                                falls_past_at=list(dsc.get('falls_past_at') or []),
                                hold_fails_on=[h['panel'] for h in recs[a].get('hold_failed_on') or []])
    words = [f"with {a}'s {_stages_words(ss, the=False)} not classed" for a, ss in sorted(not_classed.items())]
    for a, v in sorted(described.items()):
        parts = ([f"giving the fall at {_stages_words(v['gives_at'])}"] if v['gives_at'] else []) + \
                ([f"falling past it at {_stages_words(v['falls_past_at'])}"] if v['falls_past_at'] else [])
        on = ' and '.join(PANEL_WORDS.get(p, p) for p in v['hold_fails_on']) or 'a read'
        words.append(f"with {a} {' and '.join(parts)} on megamat while its hold fails on {on}")
    written = None
    if letter == 'z':
        written = '(z)'
    elif letter is not None:
        written = f'({letter}), {AS_RUN}' + ''.join(f'; {w}' for w in words)
    return dict(letter=letter, text=OUTCOMES.get(letter) if letter else None, beside=beside,
                beside_text={k: OUTCOMES[k] for k in beside}, waits=sorted(waits), letter_waits=list(letter_waits),
                hold_failed=failed, step0_passes=f, as_run=AS_RUN, letter_written=written,
                qualifiers=dict(not_classed=not_classed, described=described, words=words),
                d=d, d_status=d_status, e_state=e_state,
                gives_at={a: r['fall']['gives_at'] for a, r in held.items() if (r.get('fall') or {}).get('status')
                          == 'read'},
                falls_past_at={a: r['fall']['falls_past_at'] for a, r in held.items()
                               if (r.get('fall') or {}).get('status') == 'read'})


def step2_rule(recs: Mapping[str, Mapping], max_arms: int = STEP2_MAX_ARMS, bar: float = STEP2_BAR) -> dict:
    """Step 2's arms (the open point 'step2_rule'): an arm qualifies with every step-1 read holding, megamat's stage
    error's change from its base on T not above `bar`, and 'gives the flies' fall' or 'has the flies' form' at a stage,
    or with (e) ('improves on its base'); at most `max_arms`. Waits ('arms' empty, 'complete' False) until every arm is
    read or has a failed hold.

    The rulings (point step2_rule, changed; edit 3): (i) an arm of (e) qualifies with the gate open (gate['open']); (ii)
    an arm with its holds met, the change not above `bar` and the fall or E179's index class at the boutons or the
    claws ('falls past it' does not qualify; an arm outside a band qualifies). Each qualified arm has a 'tier': 0, (i);
    1, (ii) inside every band; 2, (ii) outside a band; the order is (tier, change, name). The rule waits also while an
    arm lacks one of its eight step-1 reads (`step1_complete`) or while the form of an arm with a class is not read
    (`form_state`). Its arms are named once (`step2_record`)."""
    waits = []
    for a, r in recs.items():
        st = r.get('status')
        if not step1_complete(r) or st not in ('read', P.HOLD_FAILS):
            waits.append(a)
        elif st == 'read' and (r.get('stage_change') is None or form_state(r)):
            waits.append(a)
    if waits:
        return dict(complete=False, waits=sorted(waits), arms=[], n_reads=0, qualified={})
    qual = {}
    for a, r in recs.items():
        if r.get('status') != 'read':
            continue
        fall = r.get('fall') or {}
        form = r.get('form') or {}
        has_form = [s for s in P.FALL_STAGES if (form.get(s) or {}).get('has')]
        gives = list(fall.get('gives_at') or [])
        e_open = bool((r.get('gate') or {}).get('open'))
        within = r['stage_change'] <= bar
        why = []
        if e_open:
            why.append('(e) with the gate open')
        if within and (gives or has_form):
            why.append('the fall or the form with the stage error within the bar')
        if why:
            outside = bool((r.get('bands') or {}).get('outside'))
            qual[a] = dict(stage_change=float(r['stage_change']), gives_at=gives, form_at=has_form, e=e_open,
                           outside_band=outside, tier=0 if e_open else 2 if outside else 1, why=why)
    order = sorted(qual, key=lambda a: (qual[a]['tier'], qual[a]['stage_change'], a))
    arms = order[:max_arms]
    return dict(complete=True, waits=[], qualified=qual, order=order, arms=arms, n_reads=len(arms) * STEP2_PER_ARM,
                rule=STEP2_TEXT, bar=float(bar), max_arms=int(max_arms),
                order_rule="(e)'s arms with the gate open, then arms inside every band, then arms outside one; within "
                           "each by megamat's stage error's change from its base on T's mean, lowest first, then by "
                           "name")


def step2_record(old: Optional[Mapping], now: Mapping, when: str) -> Tuple[dict, Optional[dict]]:
    """Step 2's arms are named once (the rulings' edit 3, point step2_rule): where the earlier score's record (`old`,
    classes.json 'step2') is complete it is kept, with its 'named_at', and the rule computed now (`now`) goes beside
    (returned second, classes.json 'step2_now'); else `now`, with 'named_at' `when` once it is complete, and None."""
    if old and old.get('complete'):
        return dict(old), dict(now)
    rec = dict(now)
    if rec.get('complete'):
        rec['named_at'] = str(when)
    return rec, None


# ---------------------------------------------------------------------------
# the score: values


def _panels(F, n: str, views, wirings_by_panel: Mapping[str, Tuple[str, ...]]) -> pd.DataFrame:
    """E136's `score_panels` of a name on the wirings its reads cover: the eight by default, T's four for a panel whose
    reads are on T only (`wirings_by_panel`, input -> wirings; a panel's rows read on T's four are T's)."""
    rows = []
    full = F.score_panels(n, views=views)
    if len(full):
        rows.append(full)
    have = set(full.input.astype(str)) if len(full) else set()
    t_only = {p for p, ws in wirings_by_panel.items() if ws and len(ws) == len(F.T_WIRINGS) and p not in have}
    if t_only:
        part = F.score_panels(n, views=views, wirings=tuple(F.T_WIRINGS))
        if len(part):
            rows.append(part[part.input.astype(str).isin(t_only)])
    return pd.concat(rows, ignore_index=True, sort=False) if rows else pd.DataFrame()


def values_of(F, name: str, stages: Sequence[str], wirings: Sequence[str], views='measure',
              half: Optional[str] = 'held'):
    """A registered name's megamat values on `wirings` against a half of the flies (E136's `megamat_values` of its
    `score_megamat`; `views=None` every view); None while a run is missing."""
    sc = F.score_megamat(name, stages, half, tuple(wirings), views=views)
    return None if sc is None else F.megamat_values(sc, stages, tuple(wirings))


def spreads_of(F, fam: Optional[Mapping[str, Mapping[str, float]]], keys: Sequence[str]) -> Dict[str, float]:
    return {k: F._sd(v[k] for v in fam.values()) for k in keys} if fam else {}


def pulse_values(F, arms: Sequence[str], have: set, stages: Sequence[str], log=print) -> dict:
    """The score's values at the flies' pulses for the arms and the two bases (registered names): per name its megamat
    values against the held-out half on T (on the measure, 'mega'; on every view, 'guard'; the fit half and all flies,
    'mega_fit', 'mega_all') and on the eight where all are read ('mega8'), its held-out panels on the wirings read
    ('pv', every view 'g_pv'), its APL16 rows with the realism flags ('apl_rows', 'flags'); the spreads (the SD over
    E175's family's eight wirings) and the guard's."""
    W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
    names = {a: variant_name(a) for a in list(dict.fromkeys(list(BASES_READ) + list(arms)))}
    mega, guard, mega_fit, mega_all, mega8, pv, g_pv, flags, prow, arows = ({}, {}, {}, {}, {}, {}, {}, {}, [], [])
    for a, n in names.items():
        mega[n] = values_of(F, n, stages, T)
        guard[n] = values_of(F, n, stages, T, views=None)
        mega_fit[n] = values_of(F, n, stages, T, half='fit')
        mega_all[n] = values_of(F, n, stages, T, half=None)
        mega8[n] = values_of(F, n, stages, W) if wirings_read(have, a, 'megamat') == W else None
        wb = {p: wirings_read(have, a, p) for p in PANELS if p != 'megamat'}
        p = _panels(F, n, 'measure', wb)
        pv[n] = F.panel_values(p, n) if len(p) else {k: {} for k in F.SCORED_PANELS}
        if len(p):
            prow.append(p.assign(views_kind='measure'))
        gp = _panels(F, n, None, wb)
        g_pv[n] = F.panel_values(gp, n) if len(gp) else {k: {} for k in F.SCORED_PANELS}
        if len(gp):
            prow.append(gp.assign(views_kind='all'))
        r = F.apl16_rows(n)
        flags[n] = F.realism_of(r)
        if len(r):
            arows.append(r)
        log(f'E180 score: {n} read')
    fam = names[FAMILY]
    fam8 = values_of(F, fam, stages, W)
    spreads = spreads_of(F, fam8, ['stage', 'downstream', *stages])
    for key in F.SCORED_PANELS:
        k = '/'.join(key)
        v = pv.get(fam, {}).get(key, {})
        spreads[k] = F._sd(v.values()) if len(v) == len(W) else np.nan
    g8 = values_of(F, fam, stages, W, views=None)
    g_spreads = spreads_of(F, g8, ['stage', *stages])
    for key in F.SCORED_PANELS:
        k = '/'.join(key)
        v = g_pv.get(fam, {}).get(key, {})
        g_spreads[k] = F._sd(v.values()) if len(v) == len(W) else np.nan
    return dict(names=names, mega=mega, guard=guard, mega_fit=mega_fit, mega_all=mega_all, mega8=mega8, pv=pv,
                g_pv=g_pv, flags=flags, spreads=spreads, g_spreads=g_spreads,
                spreads_source="E175's family's eight wirings at the flies' pulses",
                panel_rows=pd.concat(prow, ignore_index=True, sort=False) if prow else pd.DataFrame(),
                apl_rows=pd.concat(arows, ignore_index=True, sort=False) if arows else pd.DataFrame())


def half_values(F, half_arms: Sequence[str], stages: Sequence[str], failed: Sequence[str] = (), log=print) -> dict:
    """Step 2's megamat at 0.5 s beside, a description in no class: per half-second arm its megamat values on the eight
    and on T against the held-out half, and its base's of record (REFS_HALF), with the change on T's mean;
    'hold_failed', the wirings of '<arm>-p05' whose hold fails (`failed`, tags; the rulings' edit 4, point
    step2_reads: named with the half-second reads, they take no class at the flies' pulses)."""
    from experiments import E136_stage_population_fit as F_
    W, T = tuple(F_.WIRINGS), tuple(F_.T_WIRINGS)
    failed = set(failed)
    out = {}
    for a in half_arms:
        s = parse_spec(a)
        n, b = variant_name(a), s.base_name()
        av, bv = values_of(F, n, stages, W), values_of(F, b, stages, W)
        ch = None
        if av and bv:
            ch = {k: float(np.mean([av[w][k] - bv[w][k] for w in T])) for k in ['stage', *stages]}
        out[a] = dict(name=n, base=b, values=av, base_values=bv, change_t=ch, status='read' if av else P.NOT_READ,
                      hold_failed=[w for w in W if P.read_tag(ReadPt(a, 'megamat', w)) in failed])
        log(f'E180 score 0.5 s: {a} read')
    return out


def fall_rows(arms: Sequence[str], wirings: Mapping[str, Sequence[str]], log=print) -> pd.DataFrame:
    """The responders late over early at the flies' pulse (E175's `model_fall`, APL on, the boutons and claws) of each
    arm's megamat reads at 3 s (E180's, or E175's for a base) on its wirings: one row per arm, wiring and stage; a
    reading that fails is recorded ('not read'), not fatal."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    flies = R.FlyCache()
    rows = []
    for a in arms:
        for w in wirings.get(a) or ():
            run = P.load_read_run(P.read_tag(ReadPt(a, 'megamat', w)), dirs=dirs_of(a), windows=True)
            if run is None:
                continue
            for stage in P.FALL_STAGES:
                try:
                    rows.append(dict(arm=a, wiring=w, stage=stage, **P.model_fall(run, stage, F.WIRINGS.index(w),
                                                                                  flies)))
                except Exception as e:   # a description: recorded, not fatal
                    rows.append(dict(arm=a, wiring=w, stage=stage, note=f'not read: {e!r}'[:300]))
            del run
    log(f'E180 score: the fall over the pulse read for {len(arms)} arms')
    return pd.DataFrame(rows)


def form_reads(reads: pd.DataFrame, log=print) -> dict:
    """The form by E179's reader of other experiments' arms (the open point 'form_reader'), under E179's gate: E180's
    megamat reads at 3 s (`external_arm_reads`), `model_reads` with E179's beside readings and `window_sds`, and
    `model_classes` against E179's flies' index (under E179's lock) and E173's values; dict(status, index rows, fall
    rows, classes per arm). 'not read' with the reason where E179's gate or its flies' index is not on hand. With the
    rulings' edit 5 the classes are `form_classes`' (the class of record on T's four, the windows' own noise and the
    eight beside)."""
    from experiments import E179_fall_form as E179m
    from kcq import stage_readings as R
    try:
        lock179, _, _ = E179m._gate()
    except (PermissionError, RuntimeError, ValueError) as e:
        return dict(status=f"not read: E179's gate ({e})"[:400])
    fj = E179m._read_json(E179m.results_dir() / 'flies_index.json')
    if not fj or fj.get('lock_sha256') != lock179['sha256']:
        return dict(status="not read: E179's part flies has not run under its lock")
    rows = E179m.external_arm_reads(EXPERIMENT)
    if not len(rows):
        return dict(status='not read: no megamat read at 3 s on hand', index=pd.DataFrame(), fall=pd.DataFrame(),
                    classes={})
    trs = [(str(r.arm), str(r.wiring), str(r.tag)) for r in rows.itertuples()]
    sds = E179m.window_sds()
    fall, idx = E179m.model_reads(trs, E179m.external_read_dirs(EXPERIMENT), R.FlyCache(), log=log, with_beside=True,
                                  window_sd=sds, experiment=EXPERIMENT)
    idx, fall = pd.DataFrame(idx), pd.DataFrame(fall)
    failed = {EXPERIMENT: E179m.megamat_failed_holds(EXPERIMENT, reads)}
    fc = form_classes(E179m, idx, fall, fj['stages'], failed, E179m.e173_values())
    return dict(status='read', index=idx, fall=fall, window_sd=sds, e179_lock_sha256=lock179['sha256'], **fc)


def form_classes(E179m, idx: pd.DataFrame, fall: pd.DataFrame, flies_idx: Mapping[str, Mapping],
                 failed: Optional[Mapping], fall_interval: Optional[Mapping]) -> dict:
    """The form's classes from E179's index and fall rows (the rulings' edit 5, points form_reader and classes_on_t):
    'classes', the class of record, E179's `model_classes` on T's wirings' rows with the reading of record (3 of 4,
    after step 2 too; E179's 'written': "has the flies' form" only with the flies' fall at that stage, else "the flies'
    index without the flies' fall"); 'classes_own', the same under the windows' own noise; 'classes_eight', E179's
    count on the eight (6 of 8) for an arm read on all of them. Per arm and stage of 'classes', beside: 'has_own',
    'has_eight' and 'inside_eight', and 'near_tie' where 'has' differs between any two of them or E179's own near-tie
    holds (a count at the need or one under it, or the arm's index with its wirings as flies on the other side)."""
    T = tuple(E179m.T_WIRINGS)

    def on_t(d: pd.DataFrame) -> pd.DataFrame:
        return d[d.wiring.astype(str).isin(T)] if len(d) and 'wiring' in d else d
    if not len(idx):
        return dict(classes={}, classes_own={}, classes_eight={})
    it, ft = on_t(idx), on_t(fall)
    rec = E179m.model_classes(it, flies_idx, 'record', ft, failed, fall_interval) if len(it) else {}
    own = E179m.model_classes(it, flies_idx, 'windows_own_noise', ft, failed, fall_interval) if len(it) else {}
    allw = E179m.model_classes(idx, flies_idx, 'record', fall, failed, fall_interval)
    eight = {}
    for k, r in allw.items():
        e8 = {s: v for s, v in r.items() if v.get('on') == 'the eight wirings'}
        if e8:
            eight[k] = e8
    for k, r in rec.items():
        for s, v in r.items():
            if v.get('status') not in ('read', P.HOLD_FAILS):
                continue
            o = (own.get(k) or {}).get(s) or {}
            e8 = (eight.get(k) or {}).get(s)
            v['has_own'] = o.get('has')
            if e8 is not None:
                v.update(has_eight=e8.get('has'), inside_eight=e8.get('inside'),
                         min_wirings_eight=e8.get('min_wirings'))
            hs = {h for h in (v.get('has'), o.get('has'), (e8 or {}).get('has')) if h is not None}
            v['near_tie'] = bool(v.get('near_tie') or len(hs) > 1)
    return dict(classes=rec, classes_own=own, classes_eight=eight)


def apl_pre_rows(names: Mapping[str, str], have: set, log=print) -> pd.DataFrame:
    """APL's level before the odor beside (the open point 'apl_pre_odor'): per arm or base, panel (megamat, the APL16
    input) and wiring read, APL's mean activity with APL on over E134's pre-odor windows ('apl' table: 'pre', -0.5 to 0
    s; 'pre_settled', -0.25 to 0 s), over the window of record ('win') and over each named window the table holds
    ('apl_<window>': megamat's 'early' and 'late', the APL16 input's 'early' and 'mid', among E175's others), the mean
    over the odors, and the boutons' settled pre-odor mean rate. With the rulings' edit 2: the settling's estimate
    (`settling_of` over SETTLING_WINDOWS: 'apl_level', 'apl_rise', 'apl_settling_rise', 'settling_share', 'pre_ratio',
    'pre_ratio_expected'); a base's rows (0.05 s) carry the same columns."""
    from experiments import E136_stage_population_fit as F
    rows = []
    for a in names:
        for panel in STEP1_PANELS:
            for w in F.WIRINGS:
                if P.read_tag(ReadPt(a, panel, w)) not in have:
                    continue
                run = P.load_read_run(P.read_tag(ReadPt(a, panel, w)), dirs=dirs_of(a), windows=False)
                if run is None:
                    continue
                st = run.conditions['on']
                taum = TAUM_DEFAULT if a in BASES_READ else parse_spec(a).taum
                row = dict(arm=a, panel=panel, wiring=w, apl_taum=taum)
                apl = st.get('apl')
                if apl is not None:
                    for c in apl.columns:
                        row[f'apl_{c}'] = float(pd.to_numeric(apl[c], errors='coerce').mean())
                    est = settling_of(apl, taum, *SETTLING_WINDOWS[panel])
                    if est.get('status') == 'read':
                        row.update(settling_windows='/'.join(est['windows']), apl_level=est['level'],
                                   apl_rise=est['rise'], apl_settling_rise=est['settling_rise'],
                                   settling_share=est['settling_share'], pre_ratio=est['pre_ratio'],
                                   pre_ratio_expected=est['pre_ratio_expected'])
                # (the run is loaded settled: 'bouton_pre' is -0.25 to 0 s, 'bouton_pre_e90' -0.5 to 0 s)
                for k, col in (('bouton_pre', 'bouton_pre_settled_mean'), ('bouton_pre_e90', 'bouton_pre_mean')):
                    if k in st:
                        row[col] = float(np.nanmean(st[k].to_numpy(dtype=float)))
                rows.append(row)
                del run
    log(f"E180 score: APL's level before the odor read for {len(names)} names")
    return pd.DataFrame(rows)


def settling_record(pre: pd.DataFrame, arm: str, wirings: Sequence[str]) -> dict:
    """An arm's settling in classes.json (the rulings' edit 2): per panel (megamat; the APL16 input beside) its
    `settling_share` and `pre_ratio` per wiring (`apl_pre_rows`' rows) and on the mean over `wirings` (T; None while
    one is missing), `pre_ratio_expected`, and the clause AS_RUN; a description in no class and no letter."""
    out = dict(as_run=AS_RUN, reading=("an estimate from window means under a constant spontaneous drive (the filter's "
                                       "equation), not a measurement"))
    x = pre[pre.arm.astype(str) == arm] if len(pre) and 'arm' in pre else pd.DataFrame()
    for panel in STEP1_PANELS:
        y = x[x.panel.astype(str) == panel] if len(x) else x
        rec = dict(windows=list(SETTLING_WINDOWS[panel]))
        for k in ('settling_share', 'pre_ratio'):
            v = {str(r['wiring']): (float(r[k]) if k in r and pd.notna(r[k]) else None) for _, r in y.iterrows()}
            rec[k] = dict(per_wiring=v, t_mean=t_mean(v, wirings))
        pe = y['pre_ratio_expected'].dropna() if len(y) and 'pre_ratio_expected' in y else pd.Series(dtype=float)
        rec['pre_ratio_expected'] = float(pe.iloc[0]) if len(pe) else None
        out[panel] = rec
    return out


def tnt_rows(arms: Sequence[str], have: set, kernel: Optional[Mapping], log=print) -> pd.DataFrame:
    """The flies' traces with APL output blocked (TNT) (the open point 'tnt_ratio'): per arm or base and wiring of its
    APL16 reads, `tnt_ratio` through E84's kernel, from the saved spike times and responses."""
    from experiments import E136_stage_population_fit as F
    rows = []
    if not kernel:
        return pd.DataFrame()
    for a in arms:
        for w in F.WIRINGS:
            tag = P.read_tag(ReadPt(a, 'apl16', w))
            if tag not in have:
                continue
            run = P.load_read_run(tag, dirs=dirs_of(a), windows=False)
            sp = P.load_spike_times(tag, dirs=dirs_of(a))
            if run is None or sp is None:
                rows.append(dict(arm=a, wiring=w, status='not read: the run or its spike times are not on hand'))
                continue
            resp = {c: run.conditions[c]['responses'] for c in ('on', 'off')}
            rows.append(dict(arm=a, wiring=w, status='read',
                             ratio=tnt_ratio(resp, sp, float(kernel['rise']), float(kernel['decay'])),
                             ratio_resp=tnt_ratio(resp, sp, float(kernel['rise']), float(kernel['decay']), 'resp')))
            del run, sp
    log(f'E180 score: the late-over-early signal with APL off read for {len(arms)} names')
    return pd.DataFrame(rows)


TNT_WORDS: Tuple[str, str, str] = ('inside', 'outside, as its base is', 'outside, where its base is inside')


def tnt_record(rows: pd.DataFrame, arm: str, wirings: Sequence[str], flies: Optional[Mapping],
               base: Optional[Mapping] = None) -> dict:
    """An arm's model ratio on T's mean (and per wiring) against the flies' interval: 'outside' names what the flies'
    traces speak against; a description in no class. With the base's record (`base`, this function's of the arm's
    base; the rulings' edit 6, point tnt_ratio: with APL off a slowed arm is its base, so its ratio moves through APL on
    alone): 'base_t_mean', 'base_outside', 'change' (the arm's T mean less the base's) and 'words', one of TNT_WORDS
    ('inside', 'outside, as its base is', 'outside, where its base is inside'; only the last is named as what the
    flies' traces speak against in the slowed APL); no 'words' while either mean is missing."""
    x = rows[(rows.arm.astype(str) == arm)] if len(rows) and 'arm' in rows else pd.DataFrame()
    v = {str(r.wiring): float(r.ratio) for r in x.itertuples() if getattr(r, 'status', '') == 'read'} if len(x) else {}
    m = t_mean(v, wirings)
    out = dict(per_wiring=v, t_mean=m, flies=dict(flies) if flies else None)
    if m is not None and flies:
        out['outside'] = bool(not flies['lo'] <= m <= flies['hi'])
    if base is not None:
        bm = base.get('t_mean')
        out['base_t_mean'] = bm
        if bm is not None and flies:
            out['base_outside'] = bool(not flies['lo'] <= bm <= flies['hi'])
        if m is not None and bm is not None:
            out['change'] = float(m - bm)
            if flies:
                out['words'] = (TNT_WORDS[0] if not out['outside'] else TNT_WORDS[1] if out['base_outside']
                                else TNT_WORDS[2])
    return out


def step1_tags(arm: str) -> List[str]:
    """An arm's eight step-1 reads as tags: megamat and the APL16 input on T's four wirings."""
    from experiments import E136_stage_population_fit as F
    return _tags(*[(arm, p, tuple(F.T_WIRINGS)) for p in STEP1_PANELS])


def hold_failed_on(reads: pd.DataFrame, tags: Sequence[str]) -> List[dict]:
    """The reads whose hold fails (`tags`), per panel: the wirings and, from their rows in `reads`, the factors reached
    ('apl_factor', 'thr_factor') and whether each ended at a bound of its bracket (None where a row is not on hand)."""
    x = (reads.drop_duplicates('tag', keep='last').set_index('tag') if len(reads) and 'tag' in reads
         else pd.DataFrame())
    by: Dict[str, dict] = {}
    for t in tags:
        pt = P.parse_tag(t)
        d = by.setdefault(pt.panel, dict(panel=pt.panel, wirings=[], apl_factor={}, thr_factor={}, at_bound_apl={},
                                         at_bound_thr={}))
        d['wirings'].append(pt.wiring)
        r = x.loc[t] if len(x) and t in x.index else None
        for k in ('apl_factor', 'thr_factor'):
            d[k][pt.wiring] = float(r[k]) if r is not None and k in r.index and pd.notna(r[k]) else None
        for k in ('at_bound_apl', 'at_bound_thr'):
            d[k][pt.wiring] = P._truthy(r[k]) if r is not None and k in r.index else None
    return list(by.values())


def arm_record(F, spec: Spec, stages: Sequence[str], S: Mapping, have: set, failed: set, level: float,
               ivals: Optional[Mapping], fall: pd.DataFrame, form: Mapping, reads: pd.DataFrame,
               tnt: pd.DataFrame, flies_tnt: Optional[Mapping]) -> dict:
    """One step-1 arm's classes at the flies' pulses: its status ('not read' until its megamat reads on T are on hand;
    'no class: a hold fails' where any read of it fails its hold, outcome (g)), the bands (any flagged APL16 read: no
    class of the gate), megamat's stage error's change from its base on T, the gate ((e), `improves_on_base`; the
    panels against the base once step 2 has read them), 'free' and 'bounds the late firing' against its base, the fall
    (`fall_classes`, T), the form (E179's classes), E139's class against the family once its held-out panels are read,
    the flies' traces with APL output blocked (TNT) beside.

    The rulings (edits 3 to 6): the status reads the arm's eight step-1 reads alone (`step1_tags`): 'no class: a hold
    fails' where one on hand fails, with 'hold_failed_on' (`hold_failed_on`) and, where megamat's four reads are on hand
    with their holds met, 'described' (their fall and form, descriptions in no class); else 'not read' until megamat's
    four are on hand. 'step1_complete' once all eight are on hand or one fails its hold. Failed holds among step 2's
    reads go to 'step2_hold_failed' and take E139's class and gate['met'], not T's classes. The bands read 'not read'
    until the four APL16 reads on T are on hand, and the gate (`gate_record`: 'megamat', 'e', 'open', 'met', 'state',
    'improves') gives no class before. 'fall_eight' (6 of 8) for an arm whose megamat reads cover the eight, a class
    that differs from T's a near-tie ('differs_eight'). The flies' traces against the base's (`tnt_record`). The clause
    AS_RUN."""
    T, W = tuple(F.T_WIRINGS), tuple(F.WIRINGS)
    names = S['names']
    n, b = names[spec.name], names[spec.base]
    mega, pv, flags = S['mega'], S['pv'], S['flags']
    rec = dict(spec.record(), registered=n, base_registered=b, as_run=AS_RUN)
    s1 = step1_tags(spec.name)
    on1 = [t for t in s1 if t in have]
    bad = [t for t in on1 if t in failed]
    s2 = [t for p in PANELS for t in _tags((spec.name, p, W)) if t in have and t not in set(s1)]
    rec.update(step1_complete=bool(len(on1) == len(s1) or bad), step1_missing=[t for t in s1 if t not in have],
               step2_hold_failed=[t for t in s2 if t in failed])
    x = fall[fall.arm.astype(str) == spec.name] if len(fall) and 'arm' in fall else pd.DataFrame()
    fc = (form.get('classes') or {}).get(f'{EXPERIMENT}|{spec.name}') if form.get('status') == 'read' else None
    form_rec = fc if fc else dict(status=form.get('status', P.NOT_READ) if form.get('status') != 'read'
                                  else P.NOT_READ)
    rec['tnt'] = tnt_record(tnt, spec.name, T, flies_tnt, base=tnt_record(tnt, spec.base, T, flies_tnt))
    mega_t = _tags((spec.name, 'megamat', T))
    if bad:
        rec.update(status=P.HOLD_FAILS, reads=bad, hold_failed_on=hold_failed_on(reads, bad))
        if all(t in have and t not in failed for t in mega_t):
            rec['described'] = dict(fall=fall_classes(x, ivals, T), form=form_rec,
                                    note="megamat's reads described, in no class: a hold fails on another read")
        return rec
    missing = [t for t in mega_t if t not in have]
    if missing:
        return dict(rec, status=P.NOT_READ, reads=missing)
    rec['status'] = 'read'
    fl_all = flags.get(n) or {}
    fl = {w: f for w, f in fl_all.items() if f}
    bands_read = all(t in have for t in _tags((spec.name, 'apl16', T))) and all(w in fl_all for w in T)
    rec['bands'] = dict(status='read' if bands_read else P.NOT_READ, flags=fl,
                        outside=bool(fl) if bands_read else None, wirings=sorted(fl_all.keys()))
    rec['stage_change'] = (None if not mega.get(n) or not mega.get(b) else
                           float(np.mean([mega[n][w]['stage'] - mega[b][w]['stage'] for w in T])))
    g = improves_on_base(F, mega.get(n), mega.get(b), S['spreads'], stages, T)
    pan = panels_against_base(F, pv.get(n), pv.get(b), S['spreads'], T)
    g['panels'] = pan
    g.update(gate_record(g.get('improves'), rec['bands'], pan, rec['step2_hold_failed']))
    rec['gate'] = g
    wa = wirings_read(have, spec.name, 'apl16') or T
    if mega.get(n) and mega.get(b) and S['spreads']:
        rec['free'] = P.is_free(mega[n], mega[b], S['spreads'], stages, flags.get(n, {}), flags.get(b, {}), T, wa)
        rec['free']['base_name'] = b
    else:
        rec['free'] = dict(status=P.NOT_READ)
    bl_ok = all(t in have for t in _tags((spec.name, 'apl16', wa), (spec.base, 'apl16', wa)))
    rec['bounds_late'] = (P.bounds_late(_rows_of(reads, spec.name, 'apl16'), _rows_of(reads, spec.base, 'apl16'), level,
                                        wa, min_wirings=MIN_WIRINGS_T if len(wa) == len(T) else P.MOVE_MIN_WIRINGS)
                          if bl_ok else dict(status=P.NOT_READ))
    rec['fall'] = fall_classes(x, ivals, T)
    if wirings_read(have, spec.name, 'megamat') == W:
        f8 = fall_classes(x, ivals, W, min_wirings=MIN_WIRINGS_EIGHT)
        rec['fall_eight'] = f8
        if rec['fall'].get('status') == 'read' and f8.get('status') == 'read':
            diff = [s for s in P.FALL_STAGES
                    if (f8['stages'][s]['gives'], f8['stages'][s]['falls_past'])
                    != (rec['fall']['stages'][s]['gives'], rec['fall']['stages'][s]['falls_past'])]
            rec['fall']['differs_eight'] = diff
            for s in diff:
                rec['fall']['stages'][s]['near_tie'] = True
    rec['form'] = form_rec
    if rec['step2_hold_failed']:
        rec['e139'] = dict(status=P.HOLD_FAILS, reads=rec['step2_hold_failed'])
    elif wirings_read(have, spec.name, 'megamat') == W and all(wirings_read(have, spec.name, p) == W
                                                                for p in PANELS):
        guard = dict(arm=S['guard'].get(n), family=S['guard'].get(names[FAMILY]), arm_panels=S['g_pv'].get(n),
                     family_panels=S['g_pv'].get(names[FAMILY]), spreads=S['g_spreads'])
        rec['e139'] = (e139_class(F, spec.name, stages, mega.get(n), mega.get(names[FAMILY]), pv.get(n),
                                  pv.get(names[FAMILY]), S['spreads'], flags.get(n, {}), flags.get(names[FAMILY], {}),
                                  guard)
                       if not rec['bands']['outside'] else dict(status='no class: outside a band'))
    else:
        rec['e139'] = dict(status=P.NOT_READ, why="E139's classes are read for step 2's arms once their panels are")
    return rec


def megamat_rows(S: Mapping) -> List[dict]:
    """score_megamat.csv's rows: per name, half, view and wiring its values."""
    rows = []
    for half_key, kind, src in (('held', 'measure', S['mega']), ('held', 'all', S['guard']),
                                ('fit', 'measure', S['mega_fit']), ('all', 'measure', S['mega_all']),
                                ('held', 'measure8', S['mega8'])):
        for n, v in src.items():
            for w, x in (v or {}).items():
                rows.append(dict(name=n, half=half_key, views=kind, wiring=w, **x))
    return rows


def late_rows(reads: pd.DataFrame, arms: Sequence[str]) -> pd.DataFrame:
    """The late firing with APL on and off (a description; no bound): per arm or base, panel and wiring its reads' late
    share, share after the pulse, largest count and largest late count, with APL on and off, and the hold's factors.
    With the rulings' edit 7 (point hold_bracket: every read's factor tabled as a multiple of its base's), every panel
    read (step 2's validation2 and mixtures too) and 'apl_factor_over_base' and 'thr_factor_over_base', each read's
    factor over its base's (E175's read; a base over itself) at the same panel, wiring and pulse, NaN where the base's
    row is missing."""
    cols = [f'{k}_{c}' for k in ('rate', 'late_share', 'after_pulse_share', 'max_count', 'max_late_count',
                                 'p99_count_resp', 'n_spikes') for c in ('on', 'off')]
    if not len(reads) or 'arm' not in reads:
        return pd.DataFrame()
    x = reads[reads.arm.astype(str).isin(list(arms)) & reads.panel.astype(str).isin(PANELS)]
    facs = [c for c in ('thr_factor', 'apl_factor') if c in x]
    keep = ['arm', 'panel', 'wiring', 'pulse'] + [c for c in cols if c in x] + facs
    out = x[keep].reset_index(drop=True)
    b = reads[reads.arm.astype(str).isin(BASES_READ)]
    base = {(str(r['arm']), str(r['panel']), str(r['wiring']), float(r['pulse'])): r for _, r in b.iterrows()}
    for f in facs:
        v = []
        for _, r in out.iterrows():
            a = str(r['arm'])
            br = base.get((a if a in BASES_READ else parse_spec(a).base, str(r['panel']), str(r['wiring']),
                           float(r['pulse'])))
            v.append(float(r[f]) / float(br[f]) if br is not None and pd.notna(br[f]) and float(br[f]) != 0
                     else np.nan)
        out[f'{f.split("_")[0]}_factor_over_base'] = v
    return out


def off_identity_rows(arms: Sequence[str], have: set, log=print) -> pd.DataFrame:
    """With APL off a slowed arm is its base (the rulings' edit 7, point classes_on_t): per read of a slowed arm at a
    flies' pulse (`arms`, step-1 names) on hand (`have`), E134's `_differ` of its APL-off spike counts and responses
    against its base's read of the same panel and wiring (E175's, `P.load_read_run`), and the APL-off threshold
    (run.json's params_off fixed_thr) against the base's by part I's rule (notes/E180_identity_ruling.md): 'thr_equal'
    (bit equality), 'thr_rel_diff' (`hold_rel_diff`), 'thr_same_point' (within HOLD_PARAM_RTOL: the same point of the
    hold's bisection) and 'thr_last_bits' (the same point and not equal), with 'host' and 'base_host' from the two run
    files. 'differ' adds the entries that differ (a shape or index that differs counts one) and 1 for a threshold that
    is not the same point; 0 is expected, since the hold sets the threshold with APL off, where the time constant acts
    on nothing. A difference is an error to find and post before the score is used, not (z), and in no class; a
    last-bit threshold is listed (`off_identity_last_bits`) and gates nothing. A read whose run or base run is not on
    hand gets 'differ' None."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F

    def n_of(k: int) -> int:
        return 1 if k < 0 else int(k)
    rows = []
    for a in arms:
        s = parse_spec(a)
        if s.pulse is not None or s.identity:
            continue
        for panel in PANELS:
            for w in F.WIRINGS:
                tag = P.read_tag(ReadPt(a, panel, w))
                if tag not in have:
                    continue
                btag = P.read_tag(ReadPt(s.base, panel, w))
                row = dict(tag=tag, arm=a, base_tag=btag, panel=panel, wiring=w)
                run = P.load_read_run(tag, dirs=dirs_of(a), windows=False)
                brun = P.load_read_run(btag, dirs=dirs_of(s.base), windows=False) if run is not None else None
                if run is None or brun is None:
                    rows.append(dict(row, differ=None, note='not on hand: ' + (tag if run is None else btag)))
                    continue
                mine, theirs = run.conditions['off'], brun.conditions['off']
                n_sc = B._differ(mine['spike_counts'], theirs['spike_counts'])
                n_r = B._differ(mine['responses'], theirs['responses'])
                thr = _num_or_nan(((run.info or {}).get('params_off') or {}).get('fixed_thr'))
                bthr = _num_or_nan(((brun.info or {}).get('params_off') or {}).get('fixed_thr'))
                equal, point = bool(thr == bthr), hold_same_point(thr, bthr)
                rows.append(dict(row, host=(run.info or {}).get('host'), base_host=(brun.info or {}).get('host'),
                                 spike_counts_differ=n_sc, responses_differ=n_r, off_fixed_thr=thr,
                                 base_off_fixed_thr=bthr, thr_equal=equal, thr_rel_diff=hold_rel_diff(thr, bthr),
                                 thr_same_point=point, thr_last_bits=bool(point and not equal),
                                 differ=n_of(n_sc) + n_of(n_r) + (0 if point else 1)))
                del run, brun
    tab = pd.DataFrame(rows)
    bad = off_identity_differ(tab)
    if bad:
        log(f"E180 score: APL off differs from the base's read at {bad}: an error to find and post before the score "
            'is used')
    last = off_identity_last_bits(tab)
    if last:
        log(f"E180 score: APL off's threshold is the base's in its last bits only at {last} (the same point of the "
            'bisection; gates nothing)')
    return tab


def off_identity_differ(tab: pd.DataFrame) -> List[str]:
    """The reads of `off_identity_rows` whose APL-off half differs from the base's (classes.json 'off_identity')."""
    if not len(tab) or 'differ' not in tab:
        return []
    d = pd.to_numeric(tab['differ'], errors='coerce')
    return sorted(tab.tag[d.notna() & (d != 0)].astype(str))


def off_identity_last_bits(tab: pd.DataFrame) -> List[str]:
    """The reads of `off_identity_rows` whose APL-off threshold is the base's to HOLD_PARAM_RTOL and not equal to it
    (classes.json 'off_identity_last_bits'; notes/E180_identity_ruling.md); none for a table without the column."""
    if not len(tab) or 'thr_last_bits' not in tab:
        return []
    return sorted(tab.tag[tab['thr_last_bits'].eq(True)].astype(str))


def part_score(log=print) -> dict:
    """The score under the committed lock (and E175's) and the committed rulings, with the identity record of every code
    state among E180's reads (`require_identity_of_reads`, whose result (z) reads): megamat's stage error with every
    stage and view (score_megamat.csv), the held-out panels (score_panels.csv), the APL16 rows with the bands and the
    largest counts (score_apl16.csv), the late firing (score_late.csv), the fall (score_fall.csv), the form by E179's
    reader (score_form_index.csv, score_form_fall.csv), the somata with and without aa's entry (score_without_aa.csv),
    the flies' traces with APL output blocked (TNT) (score_tnt.csv), APL's level before the odor
    (score_apl_pre.csv), megamat at 0.5 s for step 2's arms (in classes.json); the classes per arm (`arm_record`), the
    brackets, step 2's arms (`step2_rule`), the APL effect and the outcomes (`outcome_letters`) in classes.json;
    provenance_score.json.

    With the rulings (edits 2 to 7): per arm its settling ('settling', `settling_record`) and AS_RUN; APL off against
    the base read by read (score_off_identity.csv, `off_identity_rows`; classes.json 'off_identity', the reads that
    differ, empty where none, and 'off_identity_last_bits', the reads whose threshold is the base's in its last bits
    only, notes/E180_identity_ruling.md); the hold's factors over the base's (score_late.csv); the form's status passed
    to the letter; step 2's arms named once (`step2_record`: an earlier complete 'step2' is kept, the rule computed now
    beside as 'step2_now'); the half-second reads' failed holds (`half_values`)."""
    from experiments import E139_normalization_ladder as E139
    from kcq import stage_readings as R
    t0 = time.time()
    lock = require_lock()
    rul = require_rulings(lock)
    lock175 = P.require_lock()
    level = float(lock['classes']['bound_level'])
    ivals = (lock.get('fall') or {}).get('intervals')
    flies_tnt = (lock.get('traces') or {}).get('flies')
    reads, reads175 = reads_table(), P.reads_table()
    ident = require_identity_of_reads(lock, reads)
    allreads = pd.concat([x for x in (reads175, reads) if len(x)], ignore_index=True, sort=False) \
        if len(reads) or len(reads175) else pd.DataFrame(columns=['tag'])
    have = set(allreads.tag.astype(str)) if len(allreads) else set()
    failed = set(P.failed_tags(P.failed_holds(allreads)))
    gate = step2_gate()
    arms = [s.name for s in step1_specs()]
    half_arms = [make_spec(parse_spec(a).base, parse_spec(a).taum, HALF_PULSE).name for a in gate.get('arms') or []]
    names_all = list(dict.fromkeys(list(BASES_READ) + arms))
    step0 = None
    try:
        from experiments import E180_step0 as S0
        if getattr(S0, 'IMPLEMENTED', False):
            step0 = S0.step0_result()
    except NotImplementedError:
        step0 = None
    with P.e136() as F:
        F.require_gate()
        stages = stages_read(F)
        W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
        register(F, names_all + half_arms)
        S = pulse_values(F, arms, have, stages, log)
        half = half_values(F, half_arms, stages, failed, log) if half_arms else {}
        fall = fall_rows(names_all, {a: wirings_read(have, a, 'megamat') for a in names_all}, log)
        form = form_reads(reads, log)
        tnt = tnt_rows(names_all, have, flies_tnt, log)
        recs = {a: arm_record(F, parse_spec(a), stages, S, have, failed, level, ivals, fall, form, allreads, tnt,
                              flies_tnt) for a in arms}
        base_fall = {b: fall_classes(fall[fall.arm.astype(str) == b] if len(fall) else pd.DataFrame(), ivals, T)
                     for b in BASES_READ}
        brackets = {}
        for b in BASES_READ:
            for s in P.FALL_STAGES:
                tm = {t: ((recs[make_spec(b, t).name].get('fall') or {}).get('stages') or {}).get(s, {}).get('t_mean')
                      for t in TAUM_VALUES}
                brackets[f'{b}|{s}'] = dict(t_means=tm, reading=bracket(tm, ivals[s]) if ivals else None,
                                            as_run=AS_RUN)
        base_tnt = {b: tnt_record(tnt, b, T, flies_tnt) for b in BASES_READ}
        ref_tags = _tags(*[(b, p, W) for b in BASES_READ for p in STEP1_PANELS])
        waits = sorted(t for t in failed if t in set(ref_tags))
        letters = outcome_letters(bool(ident['exact']), recs, step0, waits, form_status=form.get('status'))
        s2, s2_now = step2_record(gate, step2_rule(recs), P._now())
        # beside: the somata with and without aa's entry, the APL effect, APL's level before the odor
        wrows, apl_parts = [], {}
        for a, n in S['names'].items():
            x = F.stage_without_odor(n, 'kc_soma', WITHOUT_ODOR, 'held', T)
            if x is not None:
                wrows.append(x)
            runs = {w: F.load_read(F.ReadPoint(n, 'apl16', w, None)) for w in W}
            apl_parts[n] = {w: E139.apl_effect_parts(E139.run_outputs(r)) for w, r in runs.items() if r is not None}
        price = {n: E139.price_of(apl_parts, n, S['names'][FAMILY]) for n in S['names'].values()
                 if n != S['names'][FAMILY]}
        pre = apl_pre_rows({a: a for a in names_all}, have, log)
        for a in arms:
            recs[a]['settling'] = settling_record(pre, a, T)
        off = off_identity_rows(arms, have, log)
        flags_any = {n: {w: f for w, f in fl.items() if f} for n, fl in S['flags'].items() if any(fl.values())}
        d = out_dir()
        pd.DataFrame(megamat_rows(S)).to_csv(d / 'score_megamat.csv', index=False)
        S['panel_rows'].to_csv(d / 'score_panels.csv', index=False)
        S['apl_rows'].to_csv(d / 'score_apl16.csv', index=False)
        late_rows(allreads, names_all).to_csv(d / 'score_late.csv', index=False)
        fall.to_csv(d / 'score_fall.csv', index=False)
        if form.get('status') == 'read':
            form['index'].to_csv(d / 'score_form_index.csv', index=False)
            form['fall'].to_csv(d / 'score_form_fall.csv', index=False)
        (pd.concat(wrows, ignore_index=True, sort=False) if wrows else pd.DataFrame()).to_csv(
            d / 'score_without_aa.csv', index=False)
        tnt.to_csv(d / 'score_tnt.csv', index=False)
        pre.to_csv(d / 'score_apl_pre.csv', index=False)
        off.to_csv(d / 'score_off_identity.csv', index=False)
        out = dict(lock_sha256=lock['sha256'], lock175_sha256=lock175['sha256'], rulings_sha256=rul['sha256'],
                   stages=list(stages), measure=F.MEASURE, level=level, spreads=S['spreads'],
                   spreads_source=S['spreads_source'], g_spreads=S['g_spreads'], names=S['names'],
                   intervals=dict(fall=ivals, form=(lock.get('form') or {}).get('flies'), traces=flies_tnt),
                   classes=recs, base_fall=base_fall, brackets=brackets, base_tnt=base_tnt, half=half,
                   form_status=form.get('status'), step2=s2, step2_now=s2_now, outcome=letters, step0=step0,
                   price=price, off_identity=off_identity_differ(off),
                   off_identity_last_bits=off_identity_last_bits(off), as_run=AS_RUN,
                   realism_flags=flags_any, apl_effect=apl_parts, identity_of_reads=ident,
                   failed_holds=sorted(failed), letter_waits=waits, concentrations=H.APPROX_CONC_NOTE)
        P._write_json(d / 'classes.json', out)
        P._write_json(d / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock_sha256=lock['sha256'], lock175_sha256=lock175['sha256'],
            rulings_sha256=rul['sha256'], code_digests=sorted(ident['digests']), e134_lock=R.require_lock().get('sha256'),
            seconds=round(time.time() - t0, 1), host=P._host(), time=P._now(), **P._commits()))
    log(f"E180 score: letter {letters.get('letter')} (beside {letters['beside']}), step 2 {s2.get('arms')} "
        f"({time.time() - t0:.0f} s)")
    return out


# ---------------------------------------------------------------------------
# the archive's variants, the CLI

VARIANT_COLUMNS: Tuple[str, ...] = tuple(P.VARIANT_COLUMNS) + (TAUM_KW,)


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json), with the tag, the arm (as 'variant'), its base and time constant, the panel and wiring, and
    VARIANT_COLUMNS: the parameters from the run's run.json (E175's `run_params`: both conditions' absolute parameters,
    the coordinates, apl_taum, the pulse's timing, the hold), the rest from the tag's row in the reads."""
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
        r = dict(tag=tag, variant=pt.arm, arm=pt.arm, base=s.base, kind=f'taum{_num(s.taum)}', panel=pt.panel,
                 wiring=pt.wiring, part='read', subdir='read', reading=d.get('reading', 'read'), model=d.get('model'))
        r.update({c: (frun[c] if c in frun else row[c] if c in row.index else None) for c in VARIANT_COLUMNS})
        rows.append(r)
    if unread:
        raise RuntimeError(f'runs in the archive with no row in the reads: {unread[:5]}')
    df = pd.DataFrame(rows)
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('lock', 'rulings', 'identity', 'step1', 'step2', 'step3', 'score', 'variants', 'list'))
    ap.add_argument('--lane', help="a lane's name (step1, step2): '<host>' or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true', help="take the part's reads from the far end")
    ap.add_argument('--reclaim', action='store_true', help='take a claimed read (only after its lane is known dead)')
    ap.add_argument('--max-rss-gb', type=float, default=P.DEFAULT_MAX_RSS_GB,
                    help=f'exit {P.EXIT_RESTART} after a read once the memory passes this (0: never)')
    ap.add_argument('--record', help="--part rulings: the planner's rulings record (JSON) to write")
    ap.add_argument('--draft', action='store_true', help='--part lock: the committed copy only, marked a draft')
    a = ap.parse_args(argv)
    if a.draft and a.part != 'lock':
        ap.error('--draft is for --part lock')
    if a.part == 'lock':
        make_lock(draft=a.draft)
    elif a.part == 'rulings':
        if not a.record:
            ap.error('--part rulings needs --record')
        make_rulings_record(Path(a.record))
    elif a.part == 'identity':
        part_identity()
    elif a.part in ('step1', 'step2'):
        if not a.lane:
            ap.error('--lane is required for the lanes')
        part_lane(a.part, a.lane, reverse=a.reverse, reclaim=a.reclaim, max_rss_gb=a.max_rss_gb or None)
    elif a.part == 'step3':
        part_step3()
    elif a.part == 'score':
        part_score()
    elif a.part == 'variants':
        write_variants()
    elif a.part == 'list':
        part_list()


if __name__ == '__main__':
    main()

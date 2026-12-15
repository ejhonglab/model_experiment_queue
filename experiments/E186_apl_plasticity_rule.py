#!/usr/bin/env python3
"""E186, a plasticity rule for APL's weights onto the KCs: whether a KC's own activity, run to a steady state, makes the
family's breadth weighting (experiment_priorities.md E186; the shared directory's notes/E186_entry_planner.md, planned by
a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-14 11:09; approved by Tom 2026-12-14 in hal's terminal, "yes,
have a planner write it up"). Rules and values fixed beforehand; no fit, no search, no input factor, no olfsysm change.

"The family" is C2's breadth-2 APL-effect fit (E67) on E72 part B's eight wirings, each at its own fit (E83's `members`,
`saved_fit`), S = real, P1, P2, M1 and T = P3, P4, M2, M3, at the half-second pulse, as in E161, E164 and E171. Its
APL->KC weights are each KC's counted claw weights (E83's wnorm['wAPLKC']) times ((b + 1) / mean(b + 1)) ** 2, b the
KC's spike count summed over the APL16 input with APL off. An arm puts another factor per KC in that place and nothing
else changes: KC->APL, APL->bouton, bouton->APL, KC-KC and the thresholds stay the family's.

Definitions (the lock, experiments/E186_lock.json and results/E186_apl_plasticity_rule/lock.json, byte-identical, written
by `--part lock` and committed before any pass or read; `lock_contents` holds them all):
- an experience: a set of the model's ORN inputs. A, the APL16 input (16 stimuli, the family's own); B, E161's odors on
  hand (55 stimuli: megamat, validation2, the mixture sessions and the APL16 input, E161's `on_hand`); for step 3, B
  without a read panel's stimuli (E161's `kept_stimuli`, B2's rule). No KC recording enters a factor;
- a pass: the family at the wiring's fit (E83's `saved_fit`), built once on the experience's input (E134's
  `build_family`), its APL->KC cell set in place to the counted weights times the current factors, run with APL on; a,
  a KC's spike count summed over the experience. The experience's response count (two or more spikes) is held at the
  family's own, read once through the same path at the family's factors and the fit's scales;
- rule G: after each pass a KC's factor steps toward ((a + 1) / mean(a + 1)) ** 2, the family's formula with a in b's
  place; the count is held at every pass by the one APL factor of E139's hold (APL->KC, KC->APL and bouton->APL tied),
  bisected (pyolfsysm.tuning's `bisect_factor`, E139's step 1.25 and bracket 0.1 to 10 of the fit's scales) from the
  previous pass's factor;
- rule V (Vogels et al. 2011's form): a KC's factor rises while its a is above a common target theta and falls while
  below, between 0 and the family's largest factor on the wiring, the APL scales at the fit's. A step multiplies each
  factor by c * (a + 1) ** step (clipped), c common to the KCs; c is bisected at every pass (bracket 0.1 to 10, step
  1.25) so that the pass holds the count, so the target is not free: theta + 1 = c ** (-1 / step), the value at which
  the count is held. At a steady state each KC inside the bounds has a = theta;
- the step and "settled": both rules start from the counted synapses (every factor 1) and step 0.2 a pass in log factor
  (G: log f <- 0.8 log f + 0.2 log target; V: as above). "Settled": under 0.01 of APL's weight onto KCs changes hands
  between consecutive passes (half the summed absolute change of the KCs' shares), ten passes running, each with its
  count held (hit, or within E136's HOLD_TOL and not at a bound). An arm not settled after 300 passes has no class and
  is not read;
- form N (no iteration): (d / mean d) ** p, d the KC's drive over the experience (its mean summed claw input with APL
  off, E161's drive tables of record, `kc_drive`), p 1 and 2;
- the range controls on the family's own b: C100 and C10, the family's factors with the largest held to 100 and 10
  times the smallest (a ceiling: min(f, R * min f)); X1, the family's form at exponent 1;
- a read: one arm on one wiring with one panel's input, from the family's saved run on that panel and wiring (E161's
  `start_point`), both response counts held at that run's own by E139's hold (E161's `hold_arm`); the arms change
  APL->KC only, so the run with APL off is the family's;
- "the way to the family's weights": (the arm's value - the counted synapses') / (the family's - the counted
  synapses'), for the Gini of APL's weight over KCs and for the share on the family's H90 (the fewest KCs holding 0.9 of
  its weight); "the share of the weighting's work" at a reading: (K0's all-views error - the arm's) / (K0's - the
  family's), wiring by wiring, K0 and the family from E161's reads; readings: megamat's KC somata, validation2's
  baseline somata and the APL16 somata with APL on.

Arms (ARMS): G-A, G-B, V-A, V-B (rules), N1-A, N2-A, N1-B, N2-B (form N), C100, C10, X1 (controls); beside, Gf-A ...
Vf-B (a rule from the family's factors, read only where part U finds two steady states), G-BL, V-BL, N1-BL, N2-BL
(step 3's leave-out twins) and the identities F (the family's factors), N0-A (form N at exponent 0, K0) and CL (a
ceiling above the largest factor, the family).

Parts (CLI `--part`):
- lock: writes the lock (commit experiments/E186_lock.json before any pass or read; `require_lock`);
- step0: no simulation (`part_step0`): E161's values on record through this score within 0.001, the formula on E161's
  saved APL-off counts against the family's factors (A) and B1's (B), every arm's weights where no run is needed, one
  step of G and V from the family's saved APL16 runs; results/.../step0.json, step0_weights.csv;
- identity (part I, on P3): the family's factors through the reads' path against its saved megamat and APL16 runs, a
  pass over A against the family's saved APL16 run, a pass over B against a pass over A on their shared stimuli, a
  ceiling above the largest factor returns the family's factors, form N at exponent 0 against E161's saved K0 reads;
  results/.../identity_P3.json. Every pass and read waits on it;
- lane: `--step 1|2|3 --lane <host>-<n> [--reverse] [--max-rss-gb G]`: the step's steady states (claimed), then its
  reads, waiting (polling) on steady states another lane runs; exits 75 once the memory passes G after a pass or a
  read (a supervisor restarts it, and a steady state resumes from its checkpoint). Step 1: the 16 steady states on T,
  part U's four (P3, A), then the eleven arms on megamat and APL16 on T (88 reads); step 2: step2_arms.json's arms
  (`--part choose2`), validation2 and the mixtures on T and all four panels on S; step 3: the leave-out twins of the B
  arms that carry (a) or (b) (the score's letter, or --arms);
- u: part U's verdict from its steady states (results/.../part_u.json; step 1's lanes write it too, after each steady
  state, so a rule part U finds not single adds its second starts to the lanes' plan);
- score: the score (`part_score`), score_*.csv and score.json; choose2: step 2's arms (step2_arms.json, once);
- variants: variants.csv for the model-output archive's params.csv;
- list: every planned steady state and read of a step with its state.

Outputs: results/E186_apl_plasticity_rule/ (lock.json, identity_P3.json, step0*, steady/<key>.json, _factors.parquet
and _trace.csv, reads_<host>_<lane>.csv, provenance_*.json, claims/, part_u.json, step2_arms.json, score*); runs in
outputs/E186_apl_plasticity_rule/read/ and the archive's data/model_outputs/E186_apl_plasticity_rule/read/ (E134's
step-3 layout, <tag>_factors.parquet beside); every pass's factors and spike sums in outputs/.../steady/ (checkpoints).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E186_apl_plasticity_rule --part lock
    ./venv/bin/python -u -m experiments.E186_apl_plasticity_rule --part step0
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E186_apl_plasticity_rule --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E186_apl_plasticity_rule --part lane --step 1 --lane <host>-<n> [--reverse] [--max-rss-gb 32]
    (a lane exits 75 to be restarted: run it in a loop that starts it again on 75 and stops on any other exit)
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import socket
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E186_apl_plasticity_rule'
SCRIPT = 'experiments/E186_apl_plasticity_rule.py'
LOCK_COPY = H.HERE / 'experiments' / 'E186_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-14 11:09'
SPEC_NOTE = 'notes/E186_entry_planner.md'
ENTRY = ("experiment_priorities.md item E186 (" + SPEC_NOTE + ", planned by " + PLANNER + "; approved by Tom "
         "2026-12-14 in hal's terminal: \"yes, have a planner write it up\")")
CANONICAL_NAME = ("a plasticity rule for APL's weights onto the KCs: whether a KC's own activity, run to a steady "
                  "state, makes the family's breadth weighting")
EXIT_RESTART = 75
# a read on the APL16 input peaked at 11 GB on hal (P3, 2026-12-14); a pass over B holds 55 stimuli
DEFAULT_MAX_RSS_GB = 32.0
IDENTITY_WIRING = 'P3'
WAIT_SECONDS = 300

FAMILY_EXP = 2.0
RULE_STEP = 0.2
SETTLED_SHARE = 0.01
SETTLED_RUN = 10
MAX_PASSES = 300
# part U's tolerance (Tom, 2026-12-14 21:19: 0.05, raised from the entry's 0.02 above the lock's settled rule's
# shortfall of 0.043 on the planted V model; STATEMENTS' last)
PART_U_TOL = 0.05
PART_U_STEP = 0.1
# a pass's hold (E139's APL bisection: E161's HOLD_FORMS['E139'], tested) and its tolerance (E136's HOLD_TOL)
HOLD_BRACKET: Tuple[float, float] = (0.1, 10.0)
HOLD_STEP = 1.25
HOLD_TIED: Tuple[str, ...] = ('wAPLKC_scale', 'wKCAPL_scale', 'wPNAPL_scale')
HOLD_TOL = 0.005
CEILINGS: Dict[str, float] = {'C100': 100.0, 'C10': 10.0}
# the identity's ceiling (above the largest over the smallest factor on every wiring, about 25,000 to 40,000)
CEILING_ABOVE = 1e6
# a factor counted "at zero" (rule V never reaches 0 exactly): a thousandth of the counted synapses'
ZERO_FACTOR = 1e-3
EXPERIENCES: Tuple[str, ...] = ('A', 'B')
LEAVE_OUT_PREFIX = 'B-without-'
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
STEP1_PANELS: Tuple[str, ...] = ('megamat', 'apl16')
STEP2_PANELS_T: Tuple[str, ...] = ('validation2', 'mixtures')
STEP3_PANELS: Tuple[str, ...] = ('megamat', 'apl16')
STEP2_MAX = 5
# the classes' thresholds (the planner's, set where B1 passes and B2 does not)
WORK = 0.8
PART_OF_WORK = 0.5
WORK_UNDER_HALF_AT_MOST = 2
REACHES = 0.8
PART_OF_THE_WAY = 0.4
EXPERIENCE_ON = 6
H_SHARE, H90_SHARE = 0.5, 0.9
# the three readings of the share of the work (all views): name -> (where the value is read, its key)
SHARE_READINGS: Dict[str, Tuple[str, object]] = {
    'megamat/kc_soma': ('mega', 'kc_soma'),
    'validation2/k': ('panels', ('validation2', 'validation2', 'on')),
    'apl16/on': ('panels', ('apl16', 'apl16', 'on')),
}
STEP2_READINGS: Tuple[str, ...] = ('megamat/kc_soma', 'apl16/on')
# E161's arms on record, read through this score (step 0's check, the shares' K0 and the table's rows)
ON_RECORD: Tuple[str, ...] = ('K0', 'KP1', 'KP2', 'B1', 'B2')


@dataclass(frozen=True)
class ArmSpec:
    """One arm.

    Attributes:
        name: '<...>' (ASCII, '-' allowed, no '_').
        kind: 'rule' (iterated to a steady state), 'form' (form N), 'control' (a range control) or 'identity'.
        experience: 'A' or 'B' (None for the controls and the family's factors).
        rule: 'G' or 'V' (rules only).
        exponent: form N's p, X1's 1, the family's 2 (F, CL); None for the rules.
        ceiling: a range control's largest over smallest factor.
        start: a rule's start: 'counted' (every factor 1) or 'family' (the family's factors).
        leave_out: the experience without the read panel's stimuli (step 3's twins).
        role: 'arm', 'second start' (read only where part U finds two steady states), 'twin' (step 3) or 'identity'.
        description: in plain words.
    """
    name: str
    kind: str
    experience: Optional[str] = None
    rule: Optional[str] = None
    exponent: Optional[float] = None
    ceiling: Optional[float] = None
    start: str = 'counted'
    leave_out: bool = False
    role: str = 'arm'
    description: str = ''


def _rule_arm(rule: str, exp: str, start: str = 'counted', leave_out: bool = False, role: str = 'arm') -> ArmSpec:
    name = f"{rule}{'f' if start == 'family' else ''}-{exp}{'L' if leave_out else ''}"
    what = {'G': "growth with the KC's own activity (the family's formula on a with APL on)",
            'V': 'a common target (Vogels et al. 2011)'}[rule]
    return ArmSpec(name, 'rule', exp, rule, None, None, start, leave_out, role,
                   f"rule {rule}, {what}, iterated to a steady state over experience {exp}"
                   + (", from the family's factors" if start == 'family' else '')
                   + (", the read panel's stimuli left out" if leave_out else ''))


def _form_arm(p: float, exp: str, leave_out: bool = False, role: str = 'arm') -> ArmSpec:
    return ArmSpec(f"N{p:g}-{exp}{'L' if leave_out else ''}", 'form', exp, None, float(p), None, 'counted', leave_out,
                   role, f"form N, (d / mean d) ** {p:g}, d the KC's drive over experience {exp} with APL off"
                   + (", the read panel's stimuli left out" if leave_out else ''))


ARMS: Dict[str, ArmSpec] = {a.name: a for a in (
    _rule_arm('G', 'A'), _rule_arm('G', 'B'), _rule_arm('V', 'A'), _rule_arm('V', 'B'),
    _form_arm(1, 'A'), _form_arm(2, 'A'), _form_arm(1, 'B'), _form_arm(2, 'B'),
    ArmSpec('C100', 'control', exponent=FAMILY_EXP, ceiling=CEILINGS['C100'],
            description="the family's factors with the largest held to 100 times the smallest"),
    ArmSpec('C10', 'control', exponent=FAMILY_EXP, ceiling=CEILINGS['C10'],
            description="the family's factors with the largest held to 10 times the smallest"),
    ArmSpec('X1', 'control', exponent=1.0, description="the family's form at exponent 1"),
    _rule_arm('G', 'A', 'family', role='second start'), _rule_arm('G', 'B', 'family', role='second start'),
    _rule_arm('V', 'A', 'family', role='second start'), _rule_arm('V', 'B', 'family', role='second start'),
    _rule_arm('G', 'B', leave_out=True, role='twin'), _rule_arm('V', 'B', leave_out=True, role='twin'),
    _form_arm(1, 'B', leave_out=True, role='twin'), _form_arm(2, 'B', leave_out=True, role='twin'),
    ArmSpec('F', 'identity', exponent=FAMILY_EXP, role='identity', description="the family's factors (part I)"),
    ArmSpec('N0-A', 'form', 'A', exponent=0.0, role='identity', description='form N at exponent 0, K0 (part I)'),
    ArmSpec('CL', 'identity', exponent=FAMILY_EXP, ceiling=CEILING_ABOVE, role='identity',
            description="a ceiling above the largest factor, the family (part I)"),
)}
STEP1_ARMS: Tuple[str, ...] = ('G-A', 'G-B', 'V-A', 'V-B', 'N1-A', 'N2-A', 'N1-B', 'N2-B', 'C100', 'C10', 'X1')
RULE_ARMS: Tuple[str, ...] = ('G-A', 'G-B', 'V-A', 'V-B')
FORM_ARMS: Tuple[str, ...] = ('N1-A', 'N2-A', 'N1-B', 'N2-B')
CONTROL_ARMS: Tuple[str, ...] = ('C100', 'C10', 'X1')
SECOND_START: Dict[str, str] = {'G-A': 'Gf-A', 'G-B': 'Gf-B', 'V-A': 'Vf-A', 'V-B': 'Vf-B'}
TWINS: Dict[str, str] = {'G-B': 'G-BL', 'V-B': 'V-BL', 'N1-B': 'N1-BL', 'N2-B': 'N2-BL'}

# the planner's numbers the lock restates (the entry's table: E161's means over the eight wirings against all flies)
ON_RECORD_TABLE: Dict[str, dict] = {
    'family': dict(megamat_stage=0.918, bar=0.020, all_views_megamat_soma=1.040, all_views_validation2=1.164,
                   all_views_apl16_on=0.875, coresponse_megamat=2.85, pattern_apl_effect=0.056),
    'K0': dict(megamat_stage=+0.010, all_views_megamat_soma=+0.380, all_views_validation2=+0.314,
               all_views_apl16_on=+0.453, coresponse_megamat=3.52, pattern_apl_effect=0.077),
    'KP1': dict(megamat_stage=+0.003, all_views_megamat_soma=+0.479, all_views_validation2=+0.328,
                all_views_apl16_on=+0.504, coresponse_megamat=3.70, pattern_apl_effect=0.077),
    'B1': dict(megamat_stage=+0.002, all_views_megamat_soma=+0.029, all_views_validation2=-0.112,
               all_views_apl16_on=+0.046, coresponse_megamat=2.93, pattern_apl_effect=0.064),
    'B2': dict(megamat_stage=+0.008, all_views_megamat_soma=+0.122, all_views_validation2=+0.060,
               all_views_apl16_on=+0.170, coresponse_megamat=3.08, pattern_apl_effect=0.080),
    'flies': dict(coresponse_megamat=1.93, pattern_apl_effect_floor=0.029),
}
GATE_BARS: Dict[str, float] = dict(megamat=0.020, pn_dendrite=0.045, pn_bouton=0.015, kc_claw=0.017, kc_soma=0.057,
                                   validation2=0.038, cmix=0.027, apl16_on=0.051, apl16_off=0.090)
EXPECTATIONS: Dict[str, str] = {
    'G': 'does 0.4 to 0.8 of the work with a largest factor of 10 to 30', 'V': 'does under 0.5 of the work',
    'N2': 'does 0.6 to 0.9 of the work', 'C100': 'does 0.8 or more', 'C10': 'does 0.5 to 0.8', 'X1': 'does 0.7 to 0.95',
}
CLASSES: Dict[str, str] = {
    'e139': ("E139's classes on the gate as E161 scored them ('holds', 'megamat only', 'one stage at another's cost', "
             "'strength at another view's cost', 'does not improve'), on the eight wirings with all four panels; no "
             "class outside a band, at a bound of the hold, or unsettled"),
    'free_on_the_gate': ("E171's: neither megamat's stage error, nor a stage's, nor a held-out panel's strength error "
                         "above the family's by more than its bar (E171_score's `free_on_the_gate`, eight wirings)"),
    'does_the_work': ("the mean share of the weighting's work over the eight wirings is 0.8 or more at each of the three "
                      "readings, and under 0.5 on at most two wirings at any"),
    'does_part_of_it': "the mean share over the eight wirings is 0.5 or more at megamat's and at the APL16 somata",
    'reaches_the_family': "the way to the family's weights is 0.8 or more for the Gini and for H90's share (means)",
    'part_of_the_way': "the way to the family's weights is 0.4 or more for both",
    'tail_is_idle': "C100 does the weighting's work and is free on the gate",
    'experience_matters': ("a rule's arms on A and on B differ by more than the bar over all views, at megamat's or at "
                           "the APL16 somata, on six of eight wirings"),
}
OUTCOMES: Dict[str, str] = {
    'rule': 'the first of (z), (a), (b), (c), (d) that applies, read on G, V and N; the others beside',
    'z': 'An identity fails (1 in 20). It stops.',
    'a': ("A rule reproduces the weighting (1 in 10): an arm reaches the family's weights, does the weighting's work "
          "and is free on the gate. It goes to Tom and Yang. No base is named."),
    'b': ("A rule makes another weighting that does the work (3 in 10): an arm does the weighting's work and is free on "
          "the gate, or holds, without the family's weights. A refit under it needs Tom's and Yang's word."),
    'c': '(c) No rule does the work, and the tail is idle (3 in 10).',
    'd': '(d) No rule does the work, and the work needs the tail (1 in 4).',
    'e': "The experience: each rule on A against B, and whether B keeps the APL16 somata (B1 0.046, B2 0.170; bar 0.031).",
    'f': "The exponent and the range each rule reaches, and form N against the family and B1.",
    'g': "The order of the KCs: the share of the family's H silent with APL on (the family's 0.90), odors per KC.",
    'h': "The co-response at megamat's somata (the family's 2.85, K0's 3.52, the flies' 1.93) and the APL effect.",
    'i': 'A rule that does not settle, or settles in two places: no class, and the letter does not wait on it.',
}
AFTER_E183 = ("The gain screen's score (E183, megamat on T) changes no arm, class or threshold: K0 with the rebuilt "
              "weighting and K0 with the eight join the arms on record. The planner's chances: (c) 9 in 20 and (d) 1 "
              "in 10 if either stands in; (c) 1 in 5 and (d) 7 in 20 if neither does. The entry goes back to a planner "
              "before part I only if Tom and Yang put a stand-in in the weighting's place.")
# where the entry is silent and this code chose (the lock records them)
STATEMENTS: Tuple[str, ...] = (
    "The steps are taken in log factor: G's log f <- 0.8 log f + 0.2 log ((a + 1) / mean(a + 1)) ** 2 (the geometric "
    "form of 'moves toward', even on the factors' four decades); V's f <- clip(c * f * (a + 1) ** 0.2, 0, the family's "
    "largest factor). The fixed points are those of any damped step; part U's half step checks it.",
    "Rule V's target is held, not set: c, one multiplier common to the KCs in each pass's step, is bisected so that the "
    "pass holds the experience's count with the APL scales at the fit's (theta + 1 = c ** (-1 / step)); the first "
    "bisection starts at theta = the mean a of the pass before. V's factors never reach 0 exactly; 'at zero' counts a "
    "factor under 1e-3, a thousandth of the counted synapses'.",
    "The count is held at every pass from the previous pass's factor: that factor is run first and kept if its count "
    "is within E136's HOLD_TOL 0.005 of the target; otherwise bisected from it (E139's bracket 0.1 to 10 of the fit's "
    "scales and step 1.25; E69's 20 iterations; the run already made reused) until a run's count is within HOLD_TOL, "
    "that run kept, so a pass near the steady state costs one simulation. Pass 0 of G is held likewise from the fit's scales; pass 0 of V runs its start at the fit's scales "
    "(nothing to step from yet; held when the start is the family's).",
    "'Settled' asks the count held at each of the ten passes (hit, or within E136's HOLD_TOL 0.005 and not at a bound). "
    "The steady state is the last pass's factors; its a is that pass's.",
    "A rule arm is read only once its steady state on that wiring is settled; an unsettled one is not read, has no class "
    "and is listed under (i).",
    "Where part U finds a rule's steady state not single, the rule's arms on both experiences are read from the family's "
    "start as well (Gf-A, Gf-B, Vf-A, Vf-B) on the wirings its arms are read on.",
    "Step 0's one step from the family's saved APL-on runs is taken on experience A only (the APL16 run at the fit's "
    "scales, which is a pass at the family's factors); the panels' saved runs behind B are each held at their own "
    "parameters, so B has no such run. V's preview takes theta at that run's mean a.",
    "The range controls are a ceiling: min(f, R * min f) per wiring (the family's smallest factor, b = 0, stays). "
    "'The narrowest range control' is the one with the smallest mean over T of its largest over smallest factor.",
    "Step 2's five: the arms with no failed hold on two or more T wirings whose mean share on T is 0.5 or more at "
    "megamat's and at the APL16 somata; the narrowest passing range control takes a slot first, then rules and form N "
    "by the smaller of their two shares, then the other passing controls likewise.",
    "'The tail is idle' is read on C100. Where C100 is not read on S because it lost its slot to rules and form N while "
    "C10 (inside C100's range) is, C10 doing the work and free reads as idle a fortiori; C100 failing step 2's gate on "
    "T reads as not idle; otherwise it is 'not read'. An arm not read in step 2 does not do the work (its T mean was "
    "under 0.5 at a reading).",
    "Step 3's twins: for each B arm carrying (a) or (b), its factors made again over B without the read panel's stimuli "
    "(E161's kept_stimuli), a steady state per read panel and T wiring for a rule; read on megamat and APL16 on T and "
    "reported beside its arm (their shares and gate on T); no class changes.",
    "Weight statistics on each wiring: the Gini of the KCs' APL->KC weights (counted claw weights times the factor, "
    "summed per KC; kc_breadth_weighting_report's `gini`), the share on the family's H90 (`half_weight_set` at 0.9), the "
    "largest over the smallest factor, the KCs at zero and at the ceiling, and the least-squares slope of log factor on "
    "log(b + 1) over the KCs.",
    "'The order of the KCs' (g): the share of the family's H (the fewest KCs holding half its weight on the wiring; 29 "
    "on the hemibrain) with no response (two or more spikes) to any APL16 odor with APL on in the arm's APL16 read.",
    "The score reads E161's K0, KP1, KP2, B1 and B2 reads through E161's loader (its committed lock), and the family as "
    "E136 reads it.",
    "Part U's tolerance is 0.05 of APL's weight, not the entry's 0.02 (Tom, 2026-12-14 21:19, hal's terminal, over "
    "tightening 'settled' to 0.001). On the planted V model (the tests), a state settled by the lock's rule (under 0.01 "
    "a pass, ten passes running) still lies 0.043 of APL's weight from its steady state, KCs near zero moving slowly, "
    "so at 0.02 part U could find two steady states where there is one; 'settled' stays at 0.01 and ten passes.",
)


# ---------------------------------------------------------------------------
# folders and records

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E186_apl_plasticity_rule/ (created)."""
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
    return [local_dir('read'), archive_dir() / 'read']


def steady_dir() -> Path:
    d = out_dir() / 'steady'
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _json_default(x):
    return x.item() if hasattr(x, 'item') else str(x)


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


def _write_csv(df: pd.DataFrame, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _sha(x) -> str:
    a = np.ascontiguousarray(np.asarray(x, dtype=float), dtype='<f8')
    return hashlib.sha256(a.tobytes()).hexdigest()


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


def _peak_rss_gb() -> float:
    import resource
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2, 2)


def _e161():
    from experiments import E161_kc_specific_gains as E161
    return E161


def _family_module():
    from experiments import E139_normalization_ladder as E139
    return E139.e136()


def _bisect_iters() -> int:
    from experiments.E69_kc_firing_ceiling import BISECT_ITERS
    return int(BISECT_ITERS)


# ---------------------------------------------------------------------------
# pure pieces (no simulation; the tests plant values)

def g_target(a: pd.Series, k: float = FAMILY_EXP) -> pd.Series:
    """Rule G's target: ((a + 1) / mean(a + 1)) ** k per KC, the mean over the KCs of `a` (E161's `breadth_factor`,
    the family's formula, with a in b's place)."""
    return _e161().breadth_factor(a, k)


def g_step(f: pd.Series, a: pd.Series, step: float = RULE_STEP, k: float = FAMILY_EXP) -> pd.Series:
    """One damped step of rule G in log factor: exp((1 - step) log f + step log g_target(a)); at step 1 the target."""
    t = g_target(a.reindex(f.index), k)
    if float(step) == 1.0:
        return t.astype(float)
    return pd.Series(np.exp((1.0 - step) * np.log(f.to_numpy(dtype=float)) + step * np.log(t.to_numpy(dtype=float))),
                     index=f.index)


def v_step(f: pd.Series, a: pd.Series, c: float, step: float, ceiling: float) -> pd.Series:
    """One step of rule V: clip(c * f * (a + 1) ** step, 0, ceiling) per KC; a KC's factor rises where (a + 1) is above
    c ** (-1 / step) = theta + 1 and falls where it is below (`theta_of`)."""
    x = float(c) * f.to_numpy(dtype=float) * (a.reindex(f.index).to_numpy(dtype=float) + 1.0) ** float(step)
    return pd.Series(np.clip(x, 0.0, float(ceiling)), index=f.index)


def theta_of(c: float, step: float) -> float:
    """Rule V's common target at a step's multiplier c: c ** (-1 / step) - 1."""
    return float(c) ** (-1.0 / float(step)) - 1.0


def c_of_theta(theta: float, step: float) -> float:
    """The multiplier at a target: (theta + 1) ** (-step)."""
    return (float(theta) + 1.0) ** (-float(step))


def form_n(d: pd.Series, p: float) -> pd.Series:
    """Form N: (d / mean d) ** p per KC (E161's `power_factor`: exactly 1 at p = 0; ValueError where a d is not
    positive)."""
    return _e161().power_factor(d, p)


def ceiling_factor(f: pd.Series, ratio: float) -> pd.Series:
    """The range control: min(f, ratio * min f) per KC (the largest held to `ratio` times the smallest); `f` itself,
    the same values, where the ceiling is above its largest."""
    lim = float(ratio) * float(f.min())
    if lim >= float(f.max()):
        return f.copy()
    return f.clip(upper=lim)


def apply_factor(w0: pd.Series, f: pd.Series, kc_level: str = 'kc_id') -> pd.Series:
    """Per-claw weights `w0` times their KC's factor (pyolfsysm.rebuild's `breadth_weights` product, the same
    operations). ValueError where a claw's KC has no factor."""
    x = f.reindex(w0.index.get_level_values(kc_level))
    if x.isna().any():
        raise ValueError(f'{int(x.isna().sum())} claws of KCs without a factor')
    return w0 * x.to_numpy()


def kc_weights(w0: pd.Series, index: pd.Index, kc_level: str = 'kc_id') -> pd.Series:
    """Per-claw weights summed per KC, in `index`'s order."""
    s = w0.groupby(level=kc_level, sort=False).sum()
    return s.reindex(index).astype(float)


def weight_shares(w_counted: pd.Series, f: pd.Series) -> pd.Series:
    """Each KC's share of APL's weight onto KCs: its counted weight times its factor, over the total."""
    w = w_counted.reindex(f.index).to_numpy(dtype=float) * f.to_numpy(dtype=float)
    return pd.Series(w / w.sum(), index=f.index)


def changes_hands(s0: pd.Series, s1: pd.Series) -> float:
    """The share of APL's weight that changes hands between two states: half the summed absolute change of the KCs'
    shares (a total variation distance; 0 the same, 1 none in common)."""
    return float(0.5 * np.abs(s1.reindex(s0.index).to_numpy(dtype=float) - s0.to_numpy(dtype=float)).sum())


def settled_at(moved: Sequence[float], held: Sequence[bool], tol: float = SETTLED_SHARE,
               run: int = SETTLED_RUN) -> Optional[int]:
    """The first pass t at which a trace is settled: passes t - run + 1 .. t each moved under `tol` of APL's weight
    from the pass before and held their count; None if none is. Pass 0 (nothing before it) never counts."""
    k = 0
    for t, (m, h) in enumerate(zip(moved, held)):
        ok = t > 0 and m is not None and np.isfinite(m) and m < tol and bool(h)
        k = k + 1 if ok else 0
        if k >= run:
            return t
    return None


def gini(w: Sequence[float]) -> float:
    """The Gini coefficient of non-negative weights (kc_breadth_weighting_report's)."""
    from analyses.kc_breadth_weighting_report import gini as g
    return g(w)


def half_weight_set(w: pd.Series, share: float = H_SHARE) -> List:
    """The fewest KCs whose weights sum to `share` of the total (kc_breadth_weighting_report's)."""
    from analyses.kc_breadth_weighting_report import half_weight_set as h
    return h(w, share)


def log_slope(f: pd.Series, b: pd.Series) -> float:
    """The least-squares slope of log factor on log(b + 1) over the KCs with a positive factor (the family's is its
    exponent, 2)."""
    x = np.log(b.reindex(f.index).to_numpy(dtype=float) + 1.0)
    y = f.to_numpy(dtype=float)
    ok = (y > 0) & np.isfinite(x)
    if ok.sum() < 2 or np.ptp(x[ok]) == 0:
        return float('nan')
    return float(np.polyfit(x[ok], np.log(y[ok]), 1)[0])


def way_to_family(value: float, counted: float, family: float) -> float:
    """(the arm's value - the counted synapses') / (the family's - the counted synapses')."""
    d = float(family) - float(counted)
    return float((float(value) - float(counted)) / d) if d != 0 else float('nan')


def share_of_work(k0: float, arm: float, family: float) -> float:
    """(K0's error - the arm's) / (K0's - the family's): 1 does the weighting's whole work, 0 none."""
    d = float(k0) - float(family)
    return float((float(k0) - float(arm)) / d) if d != 0 else float('nan')


def weight_stats(f: pd.Series, w_counted: pd.Series, family: pd.Series, b: pd.Series,
                 ceiling: Optional[float] = None) -> dict:
    """The weights' statistics of one factor on one wiring (STATEMENTS): Gini of the KCs' weights, the share on the
    family's H90, the largest over the smallest factor, the KCs at zero (under ZERO_FACTOR) and at `ceiling`, the slope
    of log factor on log(b + 1); with the counted synapses' and the family's values and the way to the family's for the
    Gini and H90's share."""
    idx = family.index
    f = f.reindex(idx).astype(float)
    wc = w_counted.reindex(idx).astype(float)
    w = wc * f
    wf = wc * family.astype(float)
    h90 = set(half_weight_set(wf, H90_SHARE))
    on_h90 = np.asarray([k in h90 for k in idx])
    g_arm, g_cnt, g_fam = gini(w.to_numpy()), gini(wc.to_numpy()), gini(wf.to_numpy())
    s_arm, s_cnt, s_fam = (float(x[on_h90].sum() / x.sum()) for x in (w.to_numpy(), wc.to_numpy(), wf.to_numpy()))
    pos = f[f > 0]
    return dict(gini=g_arm, gini_counted=g_cnt, gini_family=g_fam, way_gini=way_to_family(g_arm, g_cnt, g_fam),
                h90_share=s_arm, h90_share_counted=s_cnt, h90_share_family=s_fam,
                way_h90=way_to_family(s_arm, s_cnt, s_fam), n_h90=int(on_h90.sum()),
                factor_min=float(f.min()), factor_max=float(f.max()),
                max_over_min=float(pos.max() / pos.min()) if len(pos) else float('nan'),
                n_zero=int((f < ZERO_FACTOR).sum()),
                n_ceiling=int((f >= float(ceiling) * (1 - 1e-12)).sum()) if ceiling is not None and np.isfinite(ceiling)
                else 0,
                slope_log_b=log_slope(f, b), factor_sha256=_sha(f.to_numpy()))


# ---------------------------------------------------------------------------
# the experiences

def experience_keys(experience: str) -> List[str]:
    """The stimuli of an experience as E161's on-hand keys ('<session>|<odor>'): A, the APL16 input's 16; B, the 55 on
    hand; 'B-without-<panel>', B without the panel's stimuli (E161's `kept_stimuli`, B2's rule)."""
    E161 = _e161()
    st = E161.on_hand()[1]
    if experience == 'A':
        return [str(k) for k, i in zip(st.key, st.inputs) if 'apl16' in str(i).split('+')]
    if experience == 'B':
        return [str(k) for k in st.key]
    if experience.startswith(LEAVE_OUT_PREFIX):
        panel = experience[len(LEAVE_OUT_PREFIX):]
        if panel not in PANELS:
            raise ValueError(f'{experience=}')
        return E161.kept_stimuli(st, E161.panel_abbrevs(panel))
    raise ValueError(f'{experience=}')


def experience_input(experience: str) -> Optional[pd.DataFrame]:
    """The model input of an experience: None for A (the APL16 input, E134's `panel_input('apl16')`), else E161's
    combined input over the experience's stimuli (columns ('panel', 'odor') as `on_hand` gives them)."""
    if experience == 'A':
        return None
    X, st = _e161().on_hand()
    col = {str(k): (str(s), str(m)) for k, s, m in zip(st.key, st.session, st.model_odor)}
    keys = experience_keys(experience)
    return X[[col[k] for k in keys]]


def arm_experience(arm: str, panel: Optional[str]) -> Optional[str]:
    """The experience behind an arm's factors for a read panel ('B-without-<panel>' for a twin)."""
    spec = ARMS[arm]
    if spec.experience is None:
        return None
    if spec.leave_out:
        if panel is None:
            raise ValueError(f'{arm}: a twin needs its read panel')
        return LEAVE_OUT_PREFIX + panel
    return spec.experience


# ---------------------------------------------------------------------------
# the loop (pure: the tests plant `run_pass`)

def n_responses(responses: pd.DataFrame) -> int:
    return int((responses.to_numpy(dtype=float) > 0.5).sum())


def kc_sums(spikes: pd.DataFrame, index: pd.Index) -> pd.Series:
    """a: each KC's spike count summed over the stimuli, in `index`'s order (by the KC id level)."""
    ids = spikes.index.get_level_values(H.KC_ID_LEVEL) if H.KC_ID_LEVEL in (spikes.index.names or []) else spikes.index
    a = pd.Series(spikes.to_numpy(dtype=float).sum(axis=1), index=pd.Index(np.asarray(ids), name=H.KC_ID_LEVEL))
    out = a.reindex(index)
    if out.isna().any():
        raise RuntimeError("the pass's KCs are not the factors'")
    return out


class _WithinTol(Exception):
    """A hold's run within the tolerance (ends the bisection)."""

    def __init__(self, q: float, out: tuple):
        super().__init__(q)
        self.q, self.out = q, out


def _hold(run_x: Callable[[float], tuple], target: int, size: int, x_prev: float, label: str, iters: int,
          tol: float = HOLD_TOL) -> Tuple[float, tuple, int, bool]:
    """A pass's hold: x_prev run first and kept if its count is within `tol` (relative) of `target`; otherwise
    `bisect_factor` (pyolfsysm.tuning) on x from x_prev (that run reused), within HOLD_BRACKET (absolute), E139's step,
    until a run's count is within `tol` (that run kept) or the bisection ends. Returns (x, outputs, simulations, at a
    bound)."""
    from pyolfsysm.tuning import bisect_factor
    n_runs = [0]

    def ev(q: float) -> tuple:
        out = run_x(x_prev * q)
        n_runs[0] += 1
        n = n_responses(out[0])
        if abs(n - int(target)) <= tol * int(target):
            raise _WithinTol(q, out)
        return out
    try:
        first = ev(1.0)
    except _WithinTol as e:
        print(f'  {label}: factor 1 -> {n_responses(e.out[0])} responses (target {target}), within the tolerance',
              flush=True)
        return float(x_prev), e.out, 1, False
    cache = {1.0: first}
    lo, hi = HOLD_BRACKET
    try:
        m, out, hist, at_bound = bisect_factor(lambda q: cache.pop(q) if q in cache else ev(q), int(target),
                                               int(size), (lo / x_prev, hi / x_prev), HOLD_STEP, label, iters)
    except _WithinTol as e:
        print(f'  {label}: factor {e.q:.6g} -> {n_responses(e.out[0])} responses (target {target}), within the '
              f'tolerance', flush=True)
        return float(x_prev * e.q), e.out, n_runs[0], False
    return float(x_prev * m), out, n_runs[0], bool(at_bound)


def iterate(rule: str, run_pass: Callable[[pd.Series, float], tuple], f0: pd.Series, w_counted: pd.Series,
            n_target: int, size: int, ceiling: float = float('inf'), step: float = RULE_STEP,
            max_passes: int = MAX_PASSES, label: str = 'E186', state: Optional[dict] = None,
            checkpoint: Optional[Callable[[dict], None]] = None, iters: Optional[int] = None,
            b: Optional[pd.Series] = None, tol: float = SETTLED_SHARE, run: int = SETTLED_RUN) -> dict:
    """A rule run to its steady state with the count held at every pass (the module's definitions).

    Args:
        rule: 'G' or 'V'.
        run_pass: (factors per KC, the APL factor on the fit's tied scales) -> (responses, spike counts), KCs x stimuli.
        f0: the start's factors (indexed by KC id, the model's order).
        w_counted: each KC's counted APL->KC weight (for the shares that change hands).
        n_target: the experience's response count to hold.
        size: KCs x stimuli.
        ceiling: V's largest factor.
        step: the damped step.
        state: a checkpoint's state to resume from (`iterate`'s own, as `checkpoint` got it).
        checkpoint: called with the state after every pass.
        b: the family's breadth (for the trace's slope; optional).
        tol, run: "settled" (`settled_at`); the lock's unless a test sets them.

    Returns the state: 'f', 'a' (the last pass's), 'g', 'c', 'trace' (one dict per pass: pass, g, c, theta,
    n_responses, target, hold_met, at_bound, n_sims, moved, factor_sha256, gini, max_over_min, n_zero, n_ceiling, a_mean,
    a_max, slope_log_b, seconds), 'f_by_pass' / 'a_by_pass' (lists of arrays), 'settled' (bool), 'settled_at' (pass or
    None), 'passes'.
    """
    if rule not in ('G', 'V'):
        raise ValueError(f'{rule=}')
    iters = _bisect_iters() if iters is None else int(iters)
    st = dict(state) if state else dict(trace=[], f_by_pass=[], a_by_pass=[], f=None, a=None, g=1.0, c=None)
    st['trace'], st['f_by_pass'], st['a_by_pass'] = list(st['trace']), list(st['f_by_pass']), list(st['a_by_pass'])
    idx = f0.index
    t = len(st['trace'])
    shares_prev = weight_shares(w_counted, st['f']) if t else None
    sa = settled_at([r['moved'] for r in st['trace']], [r['hold_met'] for r in st['trace']], tol, run)
    while sa is None and t < max_passes:
        t0 = time.time()
        lab = f'{label} pass {t}'
        c = None
        if t == 0:
            f = f0.astype(float).copy()
            if rule == 'G':
                g, (r, s), n_sims, at_bound = _hold(lambda x: run_pass(f, x), n_target, size, 1.0, lab, iters)
            else:
                g, (r, s), n_sims, at_bound = 1.0, run_pass(f, 1.0), 1, False
        elif rule == 'G':
            f = g_step(st['f'], st['a'], step)
            g, (r, s), n_sims, at_bound = _hold(lambda x: run_pass(f, x), n_target, size, float(st['g']), lab, iters)
        else:
            fa, aa = st['f'], st['a']
            c_prev = float(st['c']) if st['c'] is not None else c_of_theta(float(aa.mean()), step)
            c, (r, s), n_sims, at_bound = _hold(lambda x: run_pass(v_step(fa, aa, x, step, ceiling), 1.0), n_target,
                                                size, c_prev, lab, iters)
            f = v_step(fa, aa, c, step, ceiling)
            g = 1.0
        a = kc_sums(s, idx)
        n = n_responses(r)
        held = bool(n == n_target or (not at_bound and abs(n - n_target) <= HOLD_TOL * n_target))
        shares = weight_shares(w_counted, f)
        moved = changes_hands(shares_prev, shares) if shares_prev is not None else float('nan')
        fv = f.to_numpy(dtype=float)
        pos = fv[fv > 0]
        rec = dict(passes=t, g=float(g), c=None if c is None else float(c),
                   theta=None if c is None else theta_of(c, step), n_responses=n, target=int(n_target),
                   hold_met=held, at_bound=bool(at_bound), n_sims=int(n_sims), moved=moved, factor_sha256=_sha(fv),
                   gini=gini(w_counted.reindex(idx).to_numpy(dtype=float) * fv),
                   max_over_min=float(pos.max() / pos.min()) if len(pos) else float('nan'),
                   n_zero=int((fv < ZERO_FACTOR).sum()),
                   n_ceiling=int((fv >= ceiling * (1 - 1e-12)).sum()) if np.isfinite(ceiling) else 0,
                   a_mean=float(a.mean()), a_max=float(a.max()),
                   slope_log_b=log_slope(f, b) if b is not None else float('nan'), seconds=round(time.time() - t0, 1))
        st.update(f=f, a=a, g=float(g), c=None if c is None else float(c))
        st['trace'].append(rec)
        st['f_by_pass'].append(fv.copy())
        st['a_by_pass'].append(a.to_numpy(dtype=float).copy())
        th = '' if c is None else f", theta {rec['theta']:.4g}"
        print(f"{label} pass {t}: {n} responses (target {n_target}, held {held}), moved {moved:.4f}, g {g:.5g}{th}, "
              f"{n_sims} simulations, {rec['seconds']:.0f} s", flush=True)
        if checkpoint is not None:
            checkpoint(st)
        shares_prev = shares
        t += 1
        sa = settled_at([x['moved'] for x in st['trace']], [x['hold_met'] for x in st['trace']], tol, run)
    st.update(settled=sa is not None, settled_at=sa, passes=len(st['trace']))
    return st


# ---------------------------------------------------------------------------
# the lock

def _e139_spreads() -> Dict[str, float]:
    rec = _read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
    return {k: float(v) for k, v in (rec.get('spreads') or {}).items()}


def lock_contents() -> dict:
    """The definitions the lock fixes: the arms, the experiences with their stimuli, the rules, the step, "settled",
    the holds, the controls, the reads, the classes and their thresholds, the outcomes and their chances, the gate's
    bars, the steps' plans, the statements where the entry is silent, and the records it reads (E161's lock)."""
    E161 = _e161()
    st = E161.on_hand()[1]
    exps = {e: experience_keys(e) for e in EXPERIENCES}
    left = {p: experience_keys(LEAVE_OUT_PREFIX + p) for p in PANELS}
    e161_lock = json.loads(E161.LOCK_PATH.read_text())
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, script=SCRIPT, entry=ENTRY, planner=PLANNER, spec_note=SPEC_NOTE,
        canonical_name=CANONICAL_NAME,
        family=("C2's breadth-2 APL-effect fit (E67) on E72 part B's eight wirings, each at its own fit (E83), at the "
                "half-second pulse; APL->KC the counted claw weights (E83's wnorm['wAPLKC']) times ((b + 1) / mean(b + "
                "1)) ** 2"),
        wirings=dict(S=['real', 'P1', 'P2', 'M1'], T=['P3', 'P4', 'M2', 'M3']),
        factor=("one number per KC multiplying its counted APL->KC claw weights in the place of the family's; KC->APL, "
                "APL->bouton, bouton->APL, KC-KC and the thresholds stay the family's"),
        experiences=dict(A=exps['A'], B=exps['B'], n=dict(A=len(exps['A']), B=len(exps['B'])),
                         leave_out={LEAVE_OUT_PREFIX + p: v for p, v in left.items()},
                         rule=("A: the APL16 input; B: E161's odors on hand; 'B-without-<panel>': B without the panel's "
                               "stimuli by E161's kept_stimuli (B2's rule)")),
        odors_on_hand=json.loads(st.to_json(orient='records')),
        pass_=dict(model="the family at the wiring's fit (E83's saved_fit), built once per experience (E134's "
                         "build_family on the experience's input), APL->KC set in place each pass",
                   a="a KC's spike count summed over the experience with APL on",
                   count=("the experience's response count (two or more spikes), held at the family's own, read once "
                          "through the same path at the family's factors and the fit's scales")),
        rules=dict(
            G=dict(target="((a + 1) / mean(a + 1)) ** 2", exponent=FAMILY_EXP,
                   step="log f <- (1 - step) log f + step log target",
                   hold=("the one APL factor of E139's hold (APL->KC, KC->APL and bouton->APL tied) bisected at every "
                         "pass from the previous pass's")),
            V=dict(form="Vogels et al. 2011: rises while a > theta, falls while a < theta",
                   step="f <- clip(c * f * (a + 1) ** step, 0, the family's largest factor on the wiring)",
                   hold=("c bisected at every pass so that the pass holds the count, the APL scales at the fit's; "
                         "theta + 1 = c ** (-1 / step)"),
                   first_c="(the mean a of the pass before + 1) ** (-step)")),
        step=RULE_STEP, start='every factor 1 (the counted synapses)',
        settled=dict(share=SETTLED_SHARE, run=SETTLED_RUN, max_passes=MAX_PASSES,
                     rule=("under 0.01 of APL's weight onto KCs changes hands between consecutive passes (half the "
                           "summed absolute change of the KCs' shares), ten passes running, each pass's count held")),
        hold=dict(bracket=list(HOLD_BRACKET), step=HOLD_STEP, tied=list(HOLD_TIED), tol=HOLD_TOL,
                  first=("the previous pass's factor, kept if its count is within tol of the target (relative); else "
                         "bisected from it until a run's count is within tol, that run kept"),
                  iters=_bisect_iters(), e161_form=E161.HOLD_FORM, e161_hold=E161.HOLD_FORMS[E161.HOLD_FORM]),
        part_u=dict(wiring=IDENTITY_WIRING, experience='A', starts=['counted', 'family'], half_step=PART_U_STEP,
                    tol=PART_U_TOL, rule=("a rule's three settled states agree within 0.05 of APL's weight (pairwise "
                                          "shares changing hands); if not, the rule is read from both starts"),
                    entry_tol=0.02, ruling="Tom, 2026-12-14 21:19, hal's terminal (STATEMENTS' last)"),
        form_n=dict(drive=("E161's drive tables of record: a KC's mean summed claw input in the response window with APL "
                           "off over the experience's stimuli (E161's kc_drive, kind 'win')"), exponents=[1.0, 2.0]),
        controls=dict(ceilings=CEILINGS, rule='min(f, R * min f) on the family\'s factors', X1='exponent 1',
                      identity_ceiling=CEILING_ABOVE),
        zero_factor=ZERO_FACTOR,
        arms={k: asdict(v) for k, v in ARMS.items()},
        step1_arms=list(STEP1_ARMS), rule_arms=list(RULE_ARMS), form_arms=list(FORM_ARMS),
        control_arms=list(CONTROL_ARMS), second_start=SECOND_START, twins=TWINS,
        read=("one arm on one wiring with one panel's input, from the family's saved run on that panel and wiring "
              "(E161's start_point), both response counts held at that run's own by E139's hold (E161's hold_arm)"),
        steps=dict(
            step0='no simulation (part_step0)',
            I=("on P3: the family's factors through the reads' path return its saved megamat and APL16 runs with 0 "
                "differing counts; a pass over A returns the family's saved APL16 run; a pass over B returns a pass over "
                "A on their stimuli; a ceiling above the largest factor returns the family's factors; form N at exponent "
                "0 returns E161's K0 reads"),
            U='P3, experience A: G and V from the family\'s factors and at half the step',
            step1="T's four wirings: the 16 steady states, then the eleven arms on megamat and on the APL16 input: 88 reads",
            step2=("gated, at most five arms (STATEMENTS): validation2 and the mixtures on T, its factors and all four "
                   "panels on S; up to 120 reads"),
            step3=("for an arm on B carrying (a) or (b): its factors made again with the read panel's stimuli left out, "
                   "read on megamat and the APL16 input on T")),
        share_readings={k: [v[0], list(v[1]) if isinstance(v[1], tuple) else v[1]] for k, v in SHARE_READINGS.items()},
        step2_readings=list(STEP2_READINGS), step2_max=STEP2_MAX,
        thresholds=dict(work=WORK, part_of_work=PART_OF_WORK, under_half_at_most=WORK_UNDER_HALF_AT_MOST,
                        reaches=REACHES, part_of_the_way=PART_OF_THE_WAY, experience_on=EXPERIENCE_ON),
        classes=CLASSES, outcomes=OUTCOMES, expectations=EXPECTATIONS, gate_bars=GATE_BARS,
        on_record=dict(names=list(ON_RECORD), table=ON_RECORD_TABLE, source="E161's reads (its loader and lock)"),
        after_e183=AFTER_E183, statements=list(STATEMENTS),
        measure="strength by odor (E139's, E136's MEASURES['strength']); every view beside",
        spreads=dict(rule=("E161's: megamat's from the family's eight wirings against E136's held-out half, the held-out "
                           "panels' from the family's eight wirings; checked against E139's classes.json within 1e-9"),
                     e139_values=_e139_spreads()),
        e161_lock_sha256=e161_lock.get('sha256'), e161_lock_file_sha256=_sha256_file(E161.LOCK_PATH),
        realism=("the four bands for every APL16 read (E136's apl16_realism); any flag posted as 'Realism flag:'; per "
                 "arm the largest factor over the smallest, the KCs at zero or at the ceiling, the hold's factor, the "
                 "largest spike counts and the response rates by KC type"),
        time=_now(), host=_host(), **_commits()), default=_json_default))


def write_lock() -> dict:
    """The definitions (`lock_contents`), written to experiments/E186_lock.json and results/.../lock.json with the same
    bytes; commit the first before any pass or read. Refused once a pass or a read exists under a lock."""
    if LOCK_COPY.exists() and (any(steady_dir().glob('*.json')) or any(out_dir().glob('reads_*.csv'))):
        raise RuntimeError('steady states or reads exist: the lock is not written again')
    rec = lock_contents()
    text = json.dumps(rec, indent=1, default=_json_default) + '\n'
    LOCK_COPY.write_text(text)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(text)
    os.replace(tmp, lock_path())
    return rec


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (experiments/E186_lock.json committed with no uncommitted change, unless not `check_git`, and
    the same bytes as results/.../lock.json); PermissionError otherwise. Its sha256 (of the file) in 'sha256'."""
    from kcq import stage_readings as R
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet (--part lock, then commit it)')
    if check_git and not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    if not lock_path().exists() or lock_path().read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{lock_path()} differs from {LOCK_COPY.name}')
    lock = json.loads(LOCK_COPY.read_text())
    lock['sha256'] = _sha256_file(LOCK_COPY)
    return lock


# ---------------------------------------------------------------------------
# a wiring's pieces and an experience's model

_WIRING: Dict[str, dict] = {}


def wiring_bits(wiring: str) -> dict:
    """A wiring's pieces, cached: 'meta' (E161's `kc_meta`: per KC in the model's order), 'b' (the family's breadth),
    'family' (its factors), 'w0' (the counted per-claw APL->KC weights, E83's wnorm), 'w_counted' (per KC), 'p' (the
    fit's parameters), 'H' and 'H90' (the fewest KCs holding half and 0.9 of the family's weight)."""
    if wiring not in _WIRING:
        from experiments import E83_cross_wiring_fit as E83
        E161 = _e161()
        meta = E161.kc_meta(wiring)
        Pp = E83.wiring_parts(wiring)
        b = Pp['breadth'].astype(float).reindex(meta.index)
        if b.isna().any():
            raise RuntimeError(f"{wiring}: the family's breadth lacks KCs of the model")
        # in the breadth's own order, then the model's (the mean summed as pyolfsysm.rebuild's `breadth_weights` sums it)
        fam = E161.breadth_factor(Pp['breadth'].astype(float), FAMILY_EXP).reindex(meta.index)
        w0 = Pp['wnorm']['wAPLKC']
        wc = kc_weights(w0, meta.index)
        wf = wc * fam
        _WIRING[wiring] = dict(meta=meta, b=b, family=fam, w0=w0, w_counted=wc, p=dict(E83.saved_fit(wiring)['p']),
                               H=half_weight_set(wf, H_SHARE), H90=half_weight_set(wf, H90_SHARE))
    return _WIRING[wiring]


class ExperienceModel:
    """The family on one wiring built once on an experience's input at the wiring's fit, its APL->KC cell set in place
    to the counted weights times the factors at every run (no rebuild between passes).

    Attributes:
        wiring, experience: as given.
        built: E134's Built.
        size: KCs x stimuli.
        built_cell_sha256: the APL->KC cell as built (the family's weights).
    """

    def __init__(self, wiring: str, experience: str):
        from experiments import E134_population_baseline as B
        self.wiring, self.experience = wiring, experience
        wb = wiring_bits(wiring)
        self.p = dict(wb['p'])
        self.w0 = wb['w0']
        self.index = wb['meta'].index
        self.built = B.build_family(wiring, 'apl16', dict(self.p), orn=experience_input(experience))
        cells = dict(zip(self.built.sim.__code__.co_freevars, self.built.sim.__closure__))
        self.cell = cells['wAPLKC_unscaled'].cell_contents
        if self.cell.size != len(self.w0):
            raise RuntimeError(f'wAPLKC_unscaled: {self.cell.size} weights in the simulator, {len(self.w0)} counted')
        self.built_cell_sha256 = _sha(self.cell.ravel())
        self.size = int(len(self.index) * self.built.orn.shape[1])
        self.n_runs = 0

    def set_factors(self, f: pd.Series) -> str:
        """Sets the APL->KC cell to the counted weights times `f`; returns the cell's sha256."""
        w = apply_factor(self.w0, f.reindex(self.index))
        self.cell[...] = np.asarray(w.to_numpy(dtype=float)).reshape(self.cell.shape)
        return _sha(self.cell.ravel())

    def run(self, f: pd.Series, g: float = 1.0) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """One run with APL on at the factors `f` and the APL factor `g` on the fit's tied scales (HOLD_TIED)."""
        self.set_factors(f)
        p = dict(self.p) if float(g) == 1.0 else dict(self.p, **{k: self.p[k] * float(g) for k in HOLD_TIED})
        self.n_runs += 1
        return self.built.sim(p)


# ---------------------------------------------------------------------------
# the steady states

class RestartNeeded(Exception):
    """The lane's memory passed its limit after a pass (the checkpoint is saved)."""


def steady_key(rule: str, experience: str, wiring: str, start: str = 'counted', step: float = RULE_STEP) -> str:
    """'<rule>-<experience>_<wiring>[_from-family][_step-<step>]', e.g. 'G-A_P3', 'V-B-without-megamat_M2'."""
    if rule not in ('G', 'V') or start not in ('counted', 'family'):
        raise ValueError(f'{rule=} {start=}')
    if experience not in EXPERIENCES and not (experience.startswith(LEAVE_OUT_PREFIX)
                                              and experience[len(LEAVE_OUT_PREFIX):] in PANELS):
        raise ValueError(f'{experience=}')
    return (f'{rule}-{experience}_{wiring}' + ('_from-family' if start == 'family' else '')
            + (f'_step-{step:g}' if float(step) != RULE_STEP else ''))


def arm_steady_key(arm: str, wiring: str, panel: Optional[str] = None) -> str:
    spec = ARMS[arm]
    if spec.kind != 'rule':
        raise ValueError(f'{arm} is not a rule arm')
    return steady_key(spec.rule, arm_experience(arm, panel), wiring, spec.start)


def steady_record(key: str, lock: Optional[Mapping] = None) -> dict:
    """A steady state's record (results/.../steady/<key>.json) under the committed lock ({} if absent or another
    lock's)."""
    rec = _read_json(steady_dir() / f'{key}.json')
    if rec and lock is not None and rec.get('lock_sha256') != lock['sha256']:
        return {}
    return rec


def steady_factors(key: str, lock: Optional[Mapping] = None) -> pd.Series:
    """A settled steady state's factors (indexed by KC id); RuntimeError if not done or not settled."""
    rec = steady_record(key, lock)
    if not rec:
        raise RuntimeError(f'the steady state {key} is not done')
    if not rec.get('settled'):
        raise RuntimeError(f'the steady state {key} did not settle in {rec.get("passes")} passes')
    t = pd.read_parquet(steady_dir() / f'{key}_factors.parquet')
    if _sha(t['factor'].to_numpy()) != rec['factor_sha256']:
        raise RuntimeError(f'{key}: its factors are not its record\'s')
    return t['factor'].astype(float)


def _checkpoint_paths(key: str) -> Dict[str, Path]:
    d = local_dir('steady')
    return dict(json=d / f'{key}_checkpoint.json', f=d / f'{key}_f_by_pass.parquet', a=d / f'{key}_a_by_pass.parquet')


def save_checkpoint(key: str, st: Mapping, index: pd.Index, extra: Mapping) -> None:
    """A steady state's state after a pass (outputs/.../steady/): the trace, the run's settings and every pass's factors
    and spike sums (KCs x passes)."""
    p = _checkpoint_paths(key)
    cols = [str(r['passes']) for r in st['trace']]
    _put_parquet(pd.DataFrame(np.column_stack(st['f_by_pass']), index=index, columns=cols), p['f'])
    _put_parquet(pd.DataFrame(np.column_stack(st['a_by_pass']), index=index, columns=cols), p['a'])
    _write_json(p['json'], dict(extra, trace=st['trace'], g=st['g'], c=st['c'], n_passes=len(st['trace'])))


def load_checkpoint(key: str, lock_sha256: str, index: pd.Index) -> Optional[Tuple[dict, dict]]:
    """(the state to resume from, the run's settings) of a checkpoint under the lock, or None."""
    p = _checkpoint_paths(key)
    if not all(x.exists() for x in p.values()):
        return None
    rec = json.loads(p['json'].read_text())
    if rec.get('lock_sha256') != lock_sha256:
        return None
    F, A = pd.read_parquet(p['f']), pd.read_parquet(p['a'])
    n = int(rec['n_passes'])
    if F.shape[1] != n or A.shape[1] != n or not F.index.equals(index):
        return None
    st = dict(trace=rec['trace'], f_by_pass=[F.iloc[:, i].to_numpy() for i in range(n)],
              a_by_pass=[A.iloc[:, i].to_numpy() for i in range(n)], f=F.iloc[:, -1].astype(float),
              a=A.iloc[:, -1].astype(float), g=float(rec['g']), c=None if rec['c'] is None else float(rec['c']))
    for k in ('f', 'a'):
        st[k].index = index
    return st, rec


def steady_state(rule: str, experience: str, wiring: str, lane: str, start: str = 'counted', step: float = RULE_STEP,
                 reclaim: bool = False, max_rss_gb: Optional[float] = None) -> Optional[dict]:
    """One steady state, claimed by mkdir of results/.../claims/steady_<key>/ (None if done or claimed elsewhere):
    the experience's model built once, its count target (the family's factors at the fit's scales), the rule from
    `start` by `iterate` with a checkpoint after every pass (resumed from it), then results/.../steady/<key>.json (the
    record), <key>_factors.parquet (per KC: the final factor, a, the family's factor and breadth, the counted weight,
    type and claws) and <key>_trace.csv. With `max_rss_gb`, RestartNeeded once the memory passes it after a pass (the
    claim released, the checkpoint kept)."""
    from experiments import E134_population_baseline as B
    key = steady_key(rule, experience, wiring, start, step)
    lock = require_lock()
    if steady_record(key, lock):
        return None
    why = identity_waits(lock)
    if why:
        raise RuntimeError(f'{key}: {why}')
    tag = f'steady_{key}'
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E186 {key}: claimed by another process, skipped', flush=True)
        return None
    t0 = time.time()
    try:
        wb = wiring_bits(wiring)
        model = ExperienceModel(wiring, experience)
        ck = load_checkpoint(key, lock['sha256'], model.index)
        if ck is not None:
            state, extra = ck
            target = int(extra['target'])
            print(f'E186 {key}: resumed after pass {len(state["trace"]) - 1}', flush=True)
        else:
            state = None
            r, s = model.run(wb['family'], 1.0)
            target = n_responses(r)
            extra = dict(key=key, rule=rule, experience=experience, wiring=wiring, start=start, step=step,
                         target=target, target_size=model.size, lock_sha256=lock['sha256'], host=_host(), lane=lane,
                         started=_now(), family_a_mean=float(kc_sums(s, model.index).mean()),
                         built_cell_sha256=model.built_cell_sha256,
                         family_cell_sha256=model.set_factors(wb['family']))
        f0 = pd.Series(1.0, index=model.index) if start == 'counted' else wb['family'].copy()
        ceiling = float(wb['family'].max()) if rule == 'V' else float('inf')

        def checkpoint(st):
            save_checkpoint(key, st, model.index, extra)
            if max_rss_gb is not None and rss_gb() > max_rss_gb:
                raise RestartNeeded(f'{key}: memory {rss_gb():.1f} GB after pass {len(st["trace"]) - 1}')

        out = iterate(rule, model.run, f0, wb['w_counted'], target, model.size, ceiling, step, MAX_PASSES,
                      f'E186 {key}', state, checkpoint, b=wb['b'])
        f, a = out['f'], out['a']
        tab = wb['meta'][['kc_type', 'n_claws']].copy()
        tab['b'] = wb['b'].to_numpy()
        tab['family_factor'] = wb['family'].to_numpy()
        tab['w_counted'] = wb['w_counted'].to_numpy()
        tab['factor'] = f.reindex(tab.index).to_numpy()
        tab['a'] = a.reindex(tab.index).to_numpy()
        tr = pd.DataFrame(out['trace'])
        last = out['trace'][-1]
        stats = weight_stats(f, wb['w_counted'], wb['family'], wb['b'], ceiling if rule == 'V' else None)
        rec = dict(extra, settled=bool(out['settled']), settled_at=out['settled_at'], passes=int(out['passes']),
                   factor_sha256=_sha(tab['factor'].to_numpy()), g=out['g'], c=out['c'], theta=last['theta'],
                   n_responses=last['n_responses'], hold_met=last['hold_met'], ceiling=ceiling,
                   n_sims=int(tr.n_sims.sum()), weights=stats, finished=_now(), seconds=round(time.time() - t0, 1),
                   peak_rss_gb=_peak_rss_gb(), threads=os.environ.get('OMP_NUM_THREADS'), **_commits())
        _put_parquet(tab, steady_dir() / f'{key}_factors.parquet')
        _write_csv(tr, steady_dir() / f'{key}_trace.csv')
        _write_json(steady_dir() / f'{key}.json', rec)
        prov = out_dir() / f'provenance_steady_{_host()}_{lane}.json'
        pr = _read_json(prov) or dict(part='steady', lane=lane, script=SCRIPT, points={})
        pr['points'][key] = dict(info={k: v for k, v in model.built.info.items() if not str(k).startswith('_')},
                                 params=model.p, model=H.model_provenance(orn_deltas=model.built.orn))
        _write_json(prov, pr)
        print(f"E186 {key}: {'settled at pass ' + str(out['settled_at']) if out['settled'] else 'NOT settled'} after "
              f"{out['passes']} passes ({rec['n_sims']} simulations, {rec['seconds']:.0f} s); Gini "
              f"{stats['gini']:.3f}, largest over smallest {stats['max_over_min']:.4g}", flush=True)
        del model
        gc.collect()
        return rec
    except BaseException:
        B.release(tag, root=out_dir())
        raise


# ---------------------------------------------------------------------------
# an arm's factors and its reads

def E83_breadth(wiring: str) -> pd.Series:
    """The family's breadth in its own order (E83's `wiring_parts`)."""
    from experiments import E83_cross_wiring_fit as E83
    return E83.wiring_parts(wiring)['breadth'].astype(float)


def arm_factors(arm: str, wiring: str, panel: Optional[str] = None, lock: Optional[Mapping] = None
                ) -> Tuple[pd.Series, dict]:
    """An arm's per-KC factor on a wiring for a read panel (indexed by KC id in the model's order) and a record: the
    family's (F), a ceiling on it (C100, C10, CL), its form at exponent 1 (X1), form N on E161's drive over the
    experience (N1-A ... N2-BL, N0-A), or a rule's settled steady state (RuntimeError while it is not done)."""
    E161 = _e161()
    spec = ARMS[arm]
    wb = wiring_bits(wiring)
    idx = wb['meta'].index
    rec = dict(arm=arm, kind=spec.kind, wiring=wiring, panel=panel)
    if spec.kind == 'rule':
        key = arm_steady_key(arm, wiring, panel)
        f = steady_factors(key, lock).reindex(idx)
        rec.update(steady_key=key, steady=steady_record(key, lock).get('settled_at'))
    elif spec.kind == 'form':
        exp = arm_experience(arm, panel)
        keys = experience_keys(exp)
        d = E161.kc_drive(wiring, keys).reindex(idx)
        f = form_n(d, float(spec.exponent))
        rec.update(experience=exp, n_stimuli=len(keys), drive_sha256=_sha(d.to_numpy()))
    elif spec.ceiling is not None:
        f = ceiling_factor(wb['family'], float(spec.ceiling))
        rec.update(ceiling=float(spec.ceiling) * float(wb['family'].min()))
    elif spec.exponent == FAMILY_EXP:
        f = wb['family'].copy()
    elif spec.exponent is not None:
        f = E161.breadth_factor(E83_breadth(wiring), float(spec.exponent)).reindex(idx)
    else:
        raise ValueError(f'{arm=}')
    f = f.astype(float)
    if f.isna().any():
        raise RuntimeError(f'{arm} {wiring}: factors missing for {int(f.isna().sum())} KCs')
    rec['factor_sha256'] = _sha(f.to_numpy())
    return f, rec


def read_tag(arm: str, panel: str, wiring: str) -> str:
    """'<arm>_<panel>_<wiring>', e.g. 'G-A_megamat_P3'."""
    if arm not in ARMS or panel not in PANELS:
        raise ValueError(f'{arm=} {panel=}')
    return f'{arm}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str]:
    arm, panel, wiring = str(tag).rsplit('_', 2)
    read_tag(arm, panel, wiring)
    return arm, panel, wiring


def run_read(arm: str, wiring: str, panel: str, lock: Optional[Mapping] = None, label: str = 'E186') -> dict:
    """One read without claiming or saving (E161's `run_read` with this arm's factor): the family built on the panel
    from its saved run there (E161's `start_point`), its APL->KC cell set to the counted weights times the factor, both
    counts held at that run's own (E161's `family_counts`, `hold_arm`), both conditions run with every stage saved
    (E134's `run_stages`, which must give the hold's outputs). Returns dict(out, hold, params, params_off, targets,
    read_targets, factor, factor_record, built, start_run, start_params, thresholds, built_cell_sha256, cell_sha256,
    seconds, peak_rss_gb)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    E161 = _e161()
    t0 = time.time()
    f, frec = arm_factors(arm, wiring, panel, lock)
    with _family_module() as F:
        rl = R.require_lock()
        p0, start = E161.start_point(wiring, panel)
        orn = B.panel_input(panel)
        read_targets = F.read_targets(wiring, panel, orn.shape[1], rl)
    t_off, t_on = E161.family_counts(start)
    size = int(start.conditions['on']['responses'].size)
    targets = (t_off, t_on, t_off / size, t_on / size)
    built = B.build_family(wiring, panel, dict(p0))
    cells = dict(zip(built.sim.__code__.co_freevars, built.sim.__closure__))
    c = cells['wAPLKC_unscaled'].cell_contents
    wb = wiring_bits(wiring)
    if c.size != len(wb['w0']):
        raise RuntimeError(f'wAPLKC_unscaled: {c.size} weights in the simulator, {len(wb["w0"])} counted')
    before = _sha(c.ravel())
    w = apply_factor(wb['w0'], f)
    c[...] = np.asarray(w.to_numpy(dtype=float)).reshape(c.shape)
    built.info.update(arm=arm, e186_factor_sha256=frec['factor_sha256'], e186_cell_sha256=_sha(c.ravel()),
                      e186_built_cell_sha256=before)
    if len(wb['meta']) * orn.shape[1] != size:
        raise RuntimeError(f"{arm} {panel} {wiring}: the family's saved run has {size} entries")
    hold = E161.hold_arm(built, p0, targets[:2], size, label=f'{label} {read_tag(arm, panel, wiring)}')
    p, poff = dict(hold['params']), dict(hold['params_off'])
    out = B.run_stages(B.Point(panel, 'held', wiring), built, p, poff)
    for cond in R.CONDITIONS:
        if B._differ(out[cond]['spike_counts'], hold[cond][1]) or B._differ(out[cond]['responses'], hold[cond][0]):
            raise RuntimeError(f"{arm} {panel} {wiring} {cond}: the saved run differs from the hold's outputs")
    _, rv, _ = built.vars()
    thr = np.asarray(rv.kc.thr, dtype=float).ravel()
    return dict(out=out, hold=hold, params=p, params_off=poff, targets=targets, read_targets=read_targets, factor=f,
                factor_record=frec, built=built, start_run=start, start_params=p0, thresholds=thr,
                built_cell_sha256=before, cell_sha256=built.info['e186_cell_sha256'],
                seconds=round(time.time() - t0, 1), peak_rss_gb=_peak_rss_gb())


def reads_table() -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(out_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def lock_reads(lock: Optional[Mapping] = None) -> pd.DataFrame:
    """`reads_table`'s rows read under the committed lock."""
    rt = reads_table()
    if not len(rt) or 'lock_sha256' not in rt.columns:
        return rt.iloc[:0]
    lock = lock if lock is not None else require_lock()
    return rt[rt.lock_sha256.astype(str) == lock['sha256']].reset_index(drop=True)


def _rates_by_type(responses: pd.DataFrame) -> Dict[str, float]:
    if H.KC_TYPE_LEVEL not in responses.index.names:
        return {}
    r = responses.astype(float) > 0.5
    return {str(t): float(g.to_numpy().mean()) for t, g in r.groupby(level=H.KC_TYPE_LEVEL)}


def save_read(arm: str, wiring: str, panel: str, rr: Mapping, lane: str, lock: Mapping) -> dict:
    """A read's run saved in `read_dirs` (E134's step-3 layout) with <tag>_factors.parquet beside (per KC: type, claws,
    breadth, the family's and the arm's factor, the counted and the arm's weight, the threshold after the hold), its row
    in reads_<host>_<lane>.csv and its provenance in provenance_read_<host>_<lane>.json."""
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    tag = read_tag(arm, panel, wiring)
    spec = ARMS[arm]
    wb = wiring_bits(wiring)
    out, hold, p, poff, built = rr['out'], rr['hold'], rr['params'], rr['params_off'], rr['built']
    t_off, t_on, f_off, f_on = rr['targets']
    tab = wb['meta'][['kc_type', 'n_claws']].copy()
    tab['b'] = wb['b'].to_numpy()
    tab['family_factor'] = wb['family'].to_numpy()
    tab['factor'] = rr['factor'].reindex(tab.index).to_numpy()
    tab['w_counted'] = wb['w_counted'].to_numpy()
    tab['w_arm'] = tab['w_counted'] * tab['factor']
    tab['threshold'] = rr['thresholds'] if len(rr['thresholds']) == len(tab) else np.nan
    info = dict(model='C2', wiring=wiring, panel=panel, reading='read', arm=arm, spec=asdict(spec), params=p,
                params_off=poff, start_params=rr['start_params'], start_run=rr['start_run'].tag,
                hold_form=_e161().HOLD_FORM, factor_record=rr['factor_record'],
                hold={k: v for k, v in hold.items() if k not in ('on', 'off', 'params', 'params_off')},
                lock_sha256=lock['sha256'], tag=tag, host=_host(), lane=lane, time=_now(),
                **{k: v for k, v in built.info.items() if str(k).startswith('e186_')})
    R.save_step3_run(tag, out, built.meta, built.orn, info, read_dirs())
    for d in read_dirs():
        _put_parquet(tab, Path(d) / f'{tag}_factors.parquet')
    ceiling = rr['factor_record'].get('ceiling') if spec.ceiling is not None else (
        float(wb['family'].max()) if spec.rule == 'V' else None)
    ws = weight_stats(rr['factor'], wb['w_counted'], wb['family'], wb['b'], ceiling)
    row = dict(tag=tag, arm=arm, kind=spec.kind, role=spec.role, experience=arm_experience(arm, panel), panel=panel,
               wiring=wiring, hold_form=_e161().HOLD_FORM, **{k: float(v) for k, v in p.items()},
               **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in R.CONDITIONS:
        resp = out[c]['responses']
        row.update({f'rate_{c}': float((resp.to_numpy(dtype=float) > 0.5).mean()),
                    f'max_count_{c}': float(out[c]['spike_counts'].to_numpy(dtype=float).max()),
                    **{f'rate_{c}_{t}': v for t, v in _rates_by_type(resp).items()}})
    row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               read_target_off=int(rr['read_targets'][0]), read_target_on=int(rr['read_targets'][1]),
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'],
               **{f'w_{k}': v for k, v in ws.items()}, steady_key=rr['factor_record'].get('steady_key'),
               factor_sha256=rr['factor_record']['factor_sha256'], cell_sha256=rr['cell_sha256'],
               seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=lock['sha256'], **_commits())
    F._append_row(out_dir() / f'reads_{_host()}_{lane}.csv', row)
    prov_path = out_dir() / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=p, params_off=poff, model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return row


def read(arm: str, wiring: str, panel: str, lane: str, reclaim: bool = False, done: Optional[set] = None
         ) -> Optional[dict]:
    """One read, claimed by mkdir of results/.../claims/<tag>/ (None if done or claimed elsewhere; released on
    failure): `run_read`, then `save_read`. Refused until part I is exact."""
    from experiments import E134_population_baseline as B
    tag = read_tag(arm, panel, wiring)
    if done is not None and tag in done:
        return None
    lock = require_lock()
    why = identity_waits(lock)
    if why:
        raise RuntimeError(f'{tag}: {why}')
    if not B.claim(tag, lane, reclaim, root=out_dir()):
        print(f'E186 {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        rr = run_read(arm, wiring, panel, lock)
        row = save_read(arm, wiring, panel, rr, lane, lock)
        print(f"E186 {tag}: {row['seconds']:.0f} s, rate on {row['rate_on']:.4f} / off {row['rate_off']:.4f}, hold "
              f"x{row['thr_factor']:.4g} / x{row['apl_factor']:.4g}, Gini {row['w_gini']:.3f}", flush=True)
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=out_dir())
        raise


# ---------------------------------------------------------------------------
# part I, the identities (P3)

def identity_path() -> Path:
    return out_dir() / f'identity_{IDENTITY_WIRING}.json'


def identity_waits(lock: Optional[Mapping] = None) -> Optional[str]:
    """Why passes and reads must wait for part I (None if they need not): identity_P3.json absent, under another lock
    than the committed one, or not exact."""
    rec = _read_json(identity_path())
    if not rec:
        return f'part I is not done (no identity_{IDENTITY_WIRING}.json)'
    lock = lock if lock is not None else require_lock()
    if rec.get('lock_sha256') != lock['sha256']:
        return f'identity_{IDENTITY_WIRING}.json is under another lock'
    if rec.get('exact') is not True:
        return "part I is not exact (outcome (z): nothing is read)"
    return None


def part_identity(wiring: str = IDENTITY_WIRING) -> dict:
    """Part I on one wiring (P3): (1) a pass over A at the family's factors and the fit's scales against the family's
    saved APL16 run (APL on, 0 differing spike counts and responses), the family's factors setting the APL->KC cell to
    its built weights exactly; (2) a pass over B against the pass over A on their 16 shared stimuli (0 differing); (3) a
    ceiling above the largest factor (CL) returns the family's factors exactly; (4) the family's factors (F) through the
    reads' path on megamat and the APL16 input against its saved runs (0 differing with APL on and off, both holds at
    factor 1); (5) form N at exponent 0 (N0-A) is 1 for every KC and, through the reads' path on megamat and the APL16
    input, returns E161's saved K0 reads (0 differing). results/.../identity_<wiring>.json; RuntimeError if anything
    differs (outcome (z))."""
    from kcq import stage_readings as R
    E161 = _e161()
    t0 = time.time()
    lock = require_lock()
    wb = wiring_bits(wiring)
    fam = wb['family']
    rec = dict(wiring=wiring, host=_host(), time=_now(), threads=os.environ.get('OMP_NUM_THREADS'),
               lock_sha256=lock['sha256'], hold_form=E161.HOLD_FORM, **_commits())
    # (1) and (2): the passes
    mA = ExperienceModel(wiring, 'A')
    rec['family_cell_is_built'] = bool(mA.set_factors(fam) == mA.built_cell_sha256)
    rA, sA = mA.run(fam, 1.0)
    _, saved = E161.start_point(wiring, 'apl16')
    rec['pass_A'] = dict(n_responses=n_responses(rA), saved_n_responses=n_responses(saved.conditions['on']['responses']),
                         differ_spike_counts=E161._differ(sA, saved.conditions['on']['spike_counts']),
                         differ_responses=E161._differ(rA, saved.conditions['on']['responses']), saved=saved.tag)
    keysA = E161._stim_columns(sA)
    rec['pass_A']['keys_are_A'] = bool(sorted(keysA) == sorted(experience_keys('A')))
    del mA
    gc.collect()
    mB = ExperienceModel(wiring, 'B')
    rB, sB = mB.run(fam, 1.0)
    kB = E161._stim_columns(sB)
    sBk = sB.astype(float).copy()
    rBk = rB.astype(float).copy()
    sBk.columns = rBk.columns = kB
    missing = [k for k in keysA if k not in kB]
    if missing:
        rec['pass_B'] = dict(missing=missing)
    else:
        rec['pass_B'] = dict(n_stimuli=len(kB), n_responses=n_responses(rB), shared=len(keysA),
                             differ_spike_counts=int((sBk[keysA].to_numpy() != sA.to_numpy(dtype=float)).sum()),
                             differ_responses=int((rBk[keysA].to_numpy() != rA.to_numpy(dtype=float)).sum()),
                             same_kcs=bool(np.array_equal(np.asarray(sB.index.get_level_values(H.KC_ID_LEVEL)).astype(str),
                                                          np.asarray(sA.index.get_level_values(H.KC_ID_LEVEL)).astype(str))))
    del mB
    gc.collect()
    # (3) the ceiling above the largest factor
    fcl, _ = arm_factors('CL', wiring)
    rec['ceiling_above_returns_family'] = bool(np.array_equal(fcl.to_numpy(), fam.to_numpy()))
    # (4) the family's factors through the reads' path, (5) form N at exponent 0 against E161's K0
    f0, _ = arm_factors('N0-A', wiring)
    rec['n0_is_one'] = bool((f0 == 1.0).all())
    rec['family'], rec['n0'] = {}, {}
    with _family_module() as F:
        for panel in STEP1_PANELS:
            rr = run_read('F', wiring, panel, lock, label='E186 identity')
            start = rr['start_run']
            rec['family'][panel] = dict(
                saved=start.tag, differ={f'{c}_{k}': E161._differ(rr['out'][c][k], start.conditions[c][k])
                                         for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
                thr_factor=float(rr['hold']['thr_factor']), apl_factor=float(rr['hold']['apl_factor']),
                n_sims=int(rr['hold']['n_sims']), cell_is_built=bool(rr['cell_sha256'] == rr['built_cell_sha256']),
                seconds=rr['seconds'])
            del rr
            gc.collect()
            k0 = E161.load_variant_run(F.ReadPoint('K0', panel, wiring, None))
            rr = run_read('N0-A', wiring, panel, lock, label='E186 identity')
            rec['n0'][panel] = dict(
                e161_k0=None if k0 is None else k0.tag,
                differ=None if k0 is None else {f'{c}_{k}': E161._differ(rr['out'][c][k], k0.conditions[c][k])
                                                for c in R.CONDITIONS for k in ('spike_counts', 'responses')},
                thr_factor=float(rr['hold']['thr_factor']), apl_factor=float(rr['hold']['apl_factor']),
                seconds=rr['seconds'])
            del rr
            gc.collect()
    pa, pb = rec['pass_A'], rec['pass_B']
    rec['seconds'] = round(time.time() - t0, 1)
    rec['exact'] = bool(
        rec['family_cell_is_built'] and pa['keys_are_A'] and pa['differ_spike_counts'] == 0 and pa['differ_responses'] == 0
        and not pb.get('missing') and pb.get('differ_spike_counts') == 0 and pb.get('differ_responses') == 0
        and pb.get('same_kcs') and rec['ceiling_above_returns_family'] and rec['n0_is_one']
        and all(all(v == 0 for v in x['differ'].values()) and x['thr_factor'] == 1.0 and x['apl_factor'] == 1.0
                and x['cell_is_built'] for x in rec['family'].values())
        and all(x['differ'] is not None and all(v == 0 for v in x['differ'].values()) for x in rec['n0'].values()))
    rec['targets'] = dict(A=pa['n_responses'], B=pb.get('n_responses'))
    _write_json(out_dir() / f'identity_{wiring}.json', rec)
    if not rec['exact']:
        raise RuntimeError(f'the identity fails (outcome (z)): {json.dumps(rec, default=_json_default)}')
    return rec


# ---------------------------------------------------------------------------
# step 0, no simulation

E136_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1', 'P3', 'P4', 'M2', 'M3')


def _e161_factors(arm: str, wiring: str) -> Optional[pd.DataFrame]:
    """E161's saved factors table of an arm's megamat read on a wiring (None if absent)."""
    E161 = _e161()
    for d in E161.read_dirs():
        q = Path(d) / f'{arm}_megamat_{wiring}_factors.parquet'
        if q.exists():
            return pd.read_parquet(q)
    return None


def no_run_factors(wiring: str) -> Dict[str, pd.Series]:
    """The factors that need no run on a wiring: the family's, K0's (1), form N's four, the three range controls and
    the identity's ceiling."""
    wb = wiring_bits(wiring)
    out = {'family': wb['family'], 'K0': pd.Series(1.0, index=wb['meta'].index)}
    for a in (*FORM_ARMS, *CONTROL_ARMS, 'CL'):
        out[a] = arm_factors(a, wiring)[0]
    return out


def one_step_preview(wiring: str) -> Dict[str, pd.Series]:
    """One step of G and of V from the family's saved APL16 run (APL on, experience A, the fit's scales; its a): G's
    target and its step from the family's factors, V's step at theta = that run's mean a. Returns the factors and a."""
    E161 = _e161()
    wb = wiring_bits(wiring)
    _, run = E161.start_point(wiring, 'apl16')
    a = kc_sums(run.conditions['on']['spike_counts'], wb['meta'].index)
    c = c_of_theta(float(a.mean()), RULE_STEP)
    return dict(G_target=g_target(a), G_step=g_step(wb['family'], a), V_step=v_step(wb['family'], a, c, RULE_STEP,
                                                                                       float(wb['family'].max())), a=a)


def silent_share(responses_on: pd.DataFrame, kcs: Sequence) -> float:
    """The share of `kcs` with no response (two or more spikes) to any stimulus in an APL-on response matrix."""
    ids = np.asarray(responses_on.index.get_level_values(H.KC_ID_LEVEL))
    resp = pd.Series((responses_on.to_numpy(dtype=float) > 0.5).sum(axis=1), index=ids)
    x = resp.reindex(list(kcs))
    return float((x == 0).mean()) if len(x) and x.notna().all() else float('nan')


def part_step0(compare_e161: bool = True) -> dict:
    """Step 0 (no simulation): (a) the formula on E161's saved APL-off counts returns the family's factors over A and
    B1's over B on every wiring; (b) every arm's weights where no run is needed (form N, the range controls; the family
    and K0 beside) and the identity ceiling above the largest factor on every wiring; (c) one step of G and of V from
    the family's saved APL16 runs (`one_step_preview`): their weights, the share that changes hands, the family's H
    silent; (d) with `compare_e161`, E161's values for the family, K0, KP1, KP2, B1 and B2 through this score's value
    functions (`score_values`) within 0.001 of E161's score_megamat.csv, score_panels.csv and
    score_panels_all_views.csv. results/.../step0.json and step0_weights.csv."""
    E161 = _e161()
    t0 = time.time()
    lock = require_lock()
    rec = dict(lock_sha256=lock['sha256'], host=_host(), time=_now(), **_commits())
    form, rows = {}, []
    keysA = experience_keys('A')
    for w in E136_WIRINGS:
        wb = wiring_bits(w)
        oh = E161.on_hand_counts(w)
        bA = E161.breadth_over(oh, keysA).reindex(wb['meta'].index)
        bB = E161.breadth_over(oh).reindex(wb['meta'].index)
        gA, gB = g_target(bA), g_target(bB)
        b1 = _e161_factors('B1', w)
        form[w] = dict(A_equal=bool(np.allclose(gA.to_numpy(), wb['family'].to_numpy(), rtol=1e-12, atol=0)),
                       A_identical=bool(np.array_equal(gA.to_numpy(), wb['family'].to_numpy())),
                       A_max_abs_diff=float(np.max(np.abs(gA.to_numpy() - wb['family'].to_numpy()))),
                       B_equal_b1=None if b1 is None else bool(np.allclose(
                           gB.to_numpy(), b1['apl_factor'].reindex(wb['meta'].index).to_numpy(), rtol=1e-12, atol=0)),
                       B_max_abs_diff_b1=None if b1 is None else float(np.max(np.abs(
                           gB.to_numpy() - b1['apl_factor'].reindex(wb['meta'].index).to_numpy()))),
                       ceiling_above_largest=bool(CEILING_ABOVE * wb['family'].min() > wb['family'].max()),
                       family_max_over_min=float(wb['family'].max() / wb['family'].min()))
        facs = no_run_factors(w)
        prev = one_step_preview(w)
        sh_f = weight_shares(wb['w_counted'], wb['family'])
        _, run = E161.start_point(w, 'apl16')
        fam_silent = silent_share(run.conditions['on']['responses'], wb['H'])
        for name, f in list(facs.items()) + [(k, v) for k, v in prev.items() if k != 'a']:
            ceil = float(wb['family'].max()) if name == 'V_step' else (
                ARMS[name].ceiling * float(wb['family'].min()) if name in CEILINGS else None)
            rows.append(dict(name=name, wiring=w, kind='one step' if name in prev else 'no run',
                             moved_from_family=changes_hands(sh_f, weight_shares(wb['w_counted'], f)),
                             **weight_stats(f, wb['w_counted'], wb['family'], wb['b'], ceil)))
        rows.append(dict(name='family_H_silent_on_apl16', wiring=w, kind='order', h_silent=fam_silent,
                         n_H=len(wb['H']), a_mean=float(prev['a'].mean())))
    rec['formula'] = form
    rec['formula_exact'] = bool(all(v['A_equal'] for v in form.values())
                                and all(v['B_equal_b1'] is not False for v in form.values()))
    rec['ceiling_above_every_wiring'] = bool(all(v['ceiling_above_largest'] for v in form.values()))
    wt = pd.DataFrame(rows)
    _write_csv(wt, out_dir() / 'step0_weights.csv')
    rec['weights_means'] = json.loads(wt[wt.kind != 'order'].groupby('name')[
        ['gini', 'way_gini', 'h90_share', 'way_h90', 'max_over_min', 'n_zero', 'slope_log_b',
         'moved_from_family']].mean().to_json(orient='index'))
    if compare_e161:
        rec['e161'] = e161_check()
    rec['seconds'] = round(time.time() - t0, 1)
    _write_json(out_dir() / 'step0.json', rec)
    return rec


def e161_check(tol: float = 0.001) -> dict:
    """E161's values for the family and its arms on record through `score_values` against E161's score CSVs: the
    largest absolute difference per table (megamat on strength: the stage error, downstream and each stage per wiring;
    the held-out panels' error per wiring, on strength and on every view) and whether all are within `tol`."""
    E161 = _e161()
    d = H.results_dir(E161.EXPERIMENT)
    names = ['family', *ON_RECORD]
    with _family_module() as F:
        stages = tuple(F.LOSS_STAGES)
        register_on_record(F)
        vals = score_values(F, names, {n: tuple(F.WIRINGS) for n in names}, stages)
    out = {}
    m = pd.read_csv(d / 'score_megamat.csv')
    diffs = []
    for v in names:
        for w in F.WIRINGS:
            r = m[(m.arm == v) & (m.wiring == w)]
            if not len(r) or w not in vals['mega'].get(v, {}):
                diffs.append(np.inf)
                continue
            for k in ('stage', 'downstream', *stages):
                diffs.append(abs(float(r[k].iloc[0]) - float(vals['mega'][v][w][k])))
    out['megamat'] = float(np.max(diffs)) if diffs else float('nan')
    for name, csv, df in (('panels', 'score_panels.csv', vals['panels']),
                          ('panels_all_views', 'score_panels_all_views.csv', vals['g_panels'])):
        e = pd.read_csv(d / csv)
        e = e[e.arm.isin(names) & e.wiring.isin(F.WIRINGS)]
        key = ['arm', 'input', 'panel', 'condition', 'wiring']
        j = e[key + ['error']].merge(df[key + ['error']] if len(df) else pd.DataFrame(columns=key + ['error']),
                                     on=key, how='left', suffixes=('_e161', '_here'))
        dd = (j.error_e161 - j.error_here).abs()
        out[name] = float(dd.max()) if len(dd) and dd.notna().all() else float('inf')
        out[f'{name}_n'] = int(len(j))
    out['within'] = bool(all(out[k] <= tol for k in ('megamat', 'panels', 'panels_all_views')))
    out['tol'] = tol
    return out


# ---------------------------------------------------------------------------
# part U

def part_u_keys(rule: str) -> Dict[str, str]:
    """Part U's three steady states of a rule on P3 over A: the step 1 state, from the family's factors, at half the
    step."""
    return dict(main=steady_key(rule, 'A', IDENTITY_WIRING),
                family=steady_key(rule, 'A', IDENTITY_WIRING, 'family'),
                half_step=steady_key(rule, 'A', IDENTITY_WIRING, step=PART_U_STEP))


def part_u(write: bool = True) -> dict:
    """Part U's verdict (no simulation; its steady states run in step 1's lanes): per rule, whether its three states
    are settled and agree within PART_U_TOL (the largest share of APL's weight that changes hands between two of them):
    'single' True, False (read from both starts: SECOND_START) or None (waiting, or a state not settled).
    results/.../part_u.json."""
    lock = require_lock()
    wb = wiring_bits(IDENTITY_WIRING)
    out = dict(lock_sha256=lock['sha256'], tol=PART_U_TOL, time=_now(), host=_host(), rules={})
    for rule in ('G', 'V'):
        keys = part_u_keys(rule)
        recs = {k: steady_record(v, lock) for k, v in keys.items()}
        r = dict(keys=keys, settled={k: (v.get('settled') if v else None) for k, v in recs.items()})
        if not all(recs.values()):
            r.update(single=None, why='waiting on ' + ', '.join(keys[k] for k, v in recs.items() if not v))
        elif not all(v.get('settled') for v in recs.values()):
            r.update(single=None, why='a state did not settle (outcome (i))')
        else:
            sh = {k: weight_shares(wb['w_counted'], steady_factors(v, lock).reindex(wb['meta'].index))
                  for k, v in keys.items()}
            pairs = {f'{a}/{b}': changes_hands(sh[a], sh[b]) for a, b in (('main', 'family'), ('main', 'half_step'),
                                                                            ('family', 'half_step'))}
            r.update(pairs=pairs, largest=max(pairs.values()), single=bool(max(pairs.values()) <= PART_U_TOL),
                     why='')
        out['rules'][rule] = r
    if write:
        _write_json(out_dir() / 'part_u.json', out)
    return out


def not_single() -> List[str]:
    """The rules part U found with two steady states (part_u.json)."""
    rec = _read_json(out_dir() / 'part_u.json')
    return [r for r, v in (rec.get('rules') or {}).items() if v.get('single') is False]


# ---------------------------------------------------------------------------
# the lanes

T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')


def step2_arms() -> List[str]:
    """Step 2's arms (step2_arms.json, `choose2`); RuntimeError until it is written."""
    rec = _read_json(out_dir() / 'step2_arms.json')
    if 'arms' not in rec:
        raise RuntimeError('step 2 waits on step2_arms.json (--part choose2, once step 1 is read and scored)')
    return list(rec['arms'])


def step3_arms() -> List[str]:
    """Step 3's B arms: those carrying (a) or (b) in score.json's letter."""
    rec = _read_json(out_dir() / 'score.json')
    let = rec.get('letter') or {}
    if let.get('letter') not in ('a', 'b'):
        return []
    return [a for a in let.get('carrying') or [] if a in TWINS]


def _with_second_starts(arms: Sequence[str]) -> List[str]:
    rules = set(not_single())
    out = list(arms)
    for a in arms:
        if a in SECOND_START and ARMS[a].rule in rules and SECOND_START[a] not in out:
            out.append(SECOND_START[a])
    return out


def planned(step: int, arms: Optional[Sequence[str]] = None) -> Tuple[List[tuple], List[tuple]]:
    """A step's steady states (rule, experience, wiring, start, step) and reads (arm, panel, wiring), in a forward
    lane's order. Step 1: the eight steady states over A on T, part U's four, the eight over B on T (and the second
    starts of a rule part U finds not single), then STEP1_ARMS on megamat and APL16 on T; step 2: `step2_arms` (or
    `arms`), their steady states on S, validation2 and the mixtures on T and all four panels on S; step 3: the twins of
    `step3_arms` (or `arms`), their steady states over B without megamat and without APL16 on T, read on those panels
    on T."""
    steady: List[tuple] = []
    reads: List[tuple] = []

    def add_steady(rule, exp, w, start='counted', step_=RULE_STEP):
        x = (rule, exp, w, start, step_)
        if x not in steady:
            steady.append(x)
    if step == 1:
        sel = _with_second_starts(arms or STEP1_ARMS)
        for r in ('G', 'V'):
            for w in T_WIRINGS:
                add_steady(r, 'A', w)
        for r in ('G', 'V'):
            add_steady(r, 'A', IDENTITY_WIRING, 'family')
            add_steady(r, 'A', IDENTITY_WIRING, step_=PART_U_STEP)
        for a in sel:
            spec = ARMS[a]
            if spec.kind == 'rule':
                for w in T_WIRINGS:
                    add_steady(spec.rule, spec.experience, w, spec.start)
        reads = [(a, p, w) for a in sel for w in T_WIRINGS for p in STEP1_PANELS]
    elif step == 2:
        sel = _with_second_starts(arms or step2_arms())
        for a in sel:
            spec = ARMS[a]
            if spec.kind == 'rule':
                for w in S_WIRINGS:
                    add_steady(spec.rule, spec.experience, w, spec.start)
        reads = ([(a, p, w) for a in sel for w in T_WIRINGS for p in STEP2_PANELS_T]
                 + [(a, p, w) for a in sel for w in S_WIRINGS for p in PANELS])
    elif step == 3:
        sel = [TWINS[a] for a in (arms or step3_arms())]
        for tw in sel:
            spec = ARMS[tw]
            if spec.kind == 'rule':
                for p in STEP3_PANELS:
                    for w in T_WIRINGS:
                        add_steady(spec.rule, LEAVE_OUT_PREFIX + p, w)
        reads = [(a, p, w) for a in sel for w in T_WIRINGS for p in STEP3_PANELS]
    else:
        raise ValueError(f'{step=}')
    return steady, reads


def read_state(arm: str, panel: str, wiring: str, lock: Mapping, done: set) -> str:
    """'done', 'ready', 'waiting' (a steady state not done) or 'unsettled' (its steady state did not settle)."""
    if read_tag(arm, panel, wiring) in done:
        return 'done'
    if ARMS[arm].kind != 'rule':
        return 'ready'
    rec = steady_record(arm_steady_key(arm, wiring, panel), lock)
    if not rec:
        return 'waiting'
    return 'ready' if rec.get('settled') else 'unsettled'


def part_lane(step: int, lane: str, arms: Optional[Sequence[str]] = None, reverse: bool = False,
              reclaim: bool = False, max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, wait: bool = True) -> int:
    """A lane of a step (`planned`): its steady states (each claimed; reversed with `reverse`), then its reads whose
    factors are ready, again until nothing is left that this lane can do; with `wait`, it polls every WAIT_SECONDS while
    reads wait on steady states another lane runs. Exits with EXIT_RESTART once the memory passes `max_rss_gb` after a
    pass or a read (a steady state resumes from its checkpoint). Returns the number of steady states and reads made."""
    lock = require_lock()
    why = identity_waits(lock)
    if why:
        raise RuntimeError(why)
    n = 0
    while True:
        if step == 1:
            part_u()
        steady, reads = planned(step, arms)
        if reverse:
            steady, reads = steady[::-1], reads[::-1]
        for rule, exp, w, start, st in steady:
            try:
                if steady_state(rule, exp, w, lane, start, st, reclaim, max_rss_gb) is not None:
                    n += 1
                    if step == 1:
                        part_u()
            except RestartNeeded as e:
                print(f'E186 lane {lane}: {e}; exiting {EXIT_RESTART} for a restart', flush=True)
                sys.exit(EXIT_RESTART)
            gc.collect()
        done = set(lock_reads(lock).tag)
        waiting = []
        for a, p, w in reads:
            s = read_state(a, p, w, lock, done)
            if s == 'waiting':
                waiting.append(read_tag(a, p, w))
            elif s == 'unsettled':
                print(f'E186 {read_tag(a, p, w)}: not read, its steady state did not settle (outcome (i))', flush=True)
            elif s == 'ready':
                if read(a, w, p, lane, reclaim, done) is not None:
                    n += 1
                if max_rss_gb is not None and rss_gb() > max_rss_gb:
                    print(f'E186 lane {lane}: memory {rss_gb():.1f} GB after a read; exiting {EXIT_RESTART}', flush=True)
                    sys.exit(EXIT_RESTART)
        if not waiting:
            break
        if not wait:
            print(f'E186 lane {lane}: {len(waiting)} reads wait on steady states: {waiting[:6]}', flush=True)
            break
        print(f'E186 lane {lane}: {len(waiting)} reads wait on steady states run elsewhere; polling in {WAIT_SECONDS} s',
              flush=True)
        time.sleep(WAIT_SECONDS)
    print(f'E186 lane {lane}: step {step} done here ({n} made)', flush=True)
    return n


def part_list(step: int, arms: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Every planned steady state and read of a step with its state."""
    lock = require_lock()
    steady, reads = planned(step, arms)
    done = set(lock_reads(lock).tag)
    claims = out_dir() / 'claims'
    rows = []
    for rule, exp, w, start, st in steady:
        key = steady_key(rule, exp, w, start, st)
        rec = steady_record(key, lock)
        ck = _read_json(_checkpoint_paths(key)['json'])
        state = ('settled' if rec.get('settled') else 'unsettled') if rec else (
            'running' if (claims / f'steady_{key}').exists() else 'planned')
        rows.append(dict(kind='steady', item=key, state=state, passes=rec.get('passes') or ck.get('n_passes')))
    for a, p, w in reads:
        tag = read_tag(a, p, w)
        s = read_state(a, p, w, lock, done)
        if s == 'ready' and (claims / tag).exists():
            s = 'running'
        rows.append(dict(kind='read', item=tag, state=s))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the score

def load_variant_run(pt, claw_after: bool = False):
    """An arm's read for E136's score functions (`ReadPoint` with the arm as its arm), None if absent or read under
    another lock than the committed one."""
    from kcq import stage_readings as R
    try:
        run = R.load_step3_run(read_tag(pt.arm, pt.panel, pt.wiring), dirs=read_dirs())
    except FileNotFoundError:
        return None
    return run if (run.info or {}).get('lock_sha256') == require_lock()['sha256'] else None


def register_arms(F, arms: Sequence[str]) -> None:
    for a in arms:
        F.register_variant(a, load_variant_run)


def register_on_record(F) -> None:
    """E161's arms on record with E136's score functions, through E161's loader (its committed lock)."""
    E161 = _e161()
    for a in ON_RECORD:
        F.register_variant(a, E161.load_variant_run)


def arm_wirings(arm: str, reads: pd.DataFrame, panels: Sequence[str]) -> Tuple[str, ...]:
    """The wirings an arm is read on with every one of `panels`: all eight, else T, else ()."""
    have = set(reads.tag)
    for ws in (E136_WIRINGS, T_WIRINGS):
        if all(read_tag(arm, p, w) in have for p in panels for w in ws):
            return tuple(ws)
    return ()


def score_values(F, names: Sequence[str], ws_of: Mapping[str, Sequence[str]], stages: Sequence[str]) -> dict:
    """E136's values of each name on its wirings against all flies: 'mega' / 'g_mega' (megamat per wiring on strength
    / on every view, `megamat_values`), 'mrows' (score_megamat.csv's rows), 'panels' / 'g_panels' (the held-out
    panels' rows, `score_panels`), 'pv' / 'g_pv' (`panel_values`)."""
    mega, g_mega, mrows = {}, {}, []
    for v in names:
        ws = tuple(ws_of.get(v) or ())
        if not ws:
            continue
        sc = F.score_megamat(v, stages, None, ws)
        if sc is not None:
            mega[v] = F.megamat_values(sc, stages, ws)
            base = dict(arm=v, half='all', n_wirings=len(ws))
            for w, x in mega[v].items():
                mrows.append(dict(base, views='strength', wiring=w, **x))
            mrows.append(dict(base, views='strength', wiring='common', stage=sc['stage_error'],
                              downstream=sc['stage_error_downstream'], **{s: sc[f'{s}_error'] for s in stages}))
        gs = F.score_megamat(v, stages, None, ws, views=None)
        if gs is not None:
            g_mega[v] = F.megamat_values(gs, stages, ws)
            for w, x in g_mega[v].items():
                mrows.append(dict(arm=v, half='all', n_wirings=len(ws), views='all', wiring=w,
                                  **{k: x[k] for k in ('stage', 'downstream', *stages)}))
    prow = [F.score_panels(v, wirings=ws_of[v]) for v in names if ws_of.get(v)]
    panels = pd.concat([p for p in prow if len(p)], ignore_index=True) if any(len(p) for p in prow) else pd.DataFrame()
    grow = [F.score_panels(v, views=None, wirings=ws_of[v]) for v in names if ws_of.get(v)]
    g_panels = pd.concat([p for p in grow if len(p)], ignore_index=True) if any(len(p) for p in grow) else pd.DataFrame()
    pv = {v: F.panel_values(panels, v) if len(panels) else {} for v in names}
    g_pv = {v: F.panel_values(g_panels, v) if len(g_panels) else {} for v in names}
    return dict(mega=mega, g_mega=g_mega, mrows=mrows, panels=panels, g_panels=g_panels, pv=pv, g_pv=g_pv)


def bars(F, stages: Sequence[str], vals: Mapping) -> dict:
    """The bars as E161 took them (the lock's 'spreads'): megamat's spreads from the family's eight wirings against
    E136's held-out half, on the measure ('spreads') and on every view ('g_spreads'); the held-out panels' from the
    family's eight wirings; checked against E139's classes.json within 1e-9 (RuntimeError otherwise)."""
    def mega_spreads(v):
        return dict(stage=F._sd(x['stage'] for x in v.values()), downstream=F._sd(x['downstream'] for x in v.values()),
                    **{s: F._sd(x[s] for x in v.values()) for s in stages})
    held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS), stages, F.WIRINGS)
    g_held = F.megamat_values(F.score_megamat(F.FAMILY, stages, 'held', F.WIRINGS, views=None), stages, F.WIRINGS)
    spreads, g_spreads = mega_spreads(held), mega_spreads(g_held)
    for key in F.SCORED_PANELS:
        k = '/'.join(key)
        spreads[k] = F._sd(vals['pv'][F.FAMILY].get(key, {}).values())
        g_spreads[k] = F._sd(vals['g_pv'][F.FAMILY].get(key, {}).values())
    e139 = _read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
    check = {}
    for mine, theirs, lab in ((spreads, e139.get('spreads') or {}, 'measure'),
                              (g_spreads, (e139.get('beside') or {}).get('spreads_all_views') or {}, 'guard')):
        for k, v in theirs.items():
            if k in mine:
                check[f'{lab}/{k}'] = abs(float(mine[k]) - float(v))
    bad = {k: d for k, d in check.items() if not d <= 1e-9}
    if bad:
        raise RuntimeError(f"the bars differ from E139's classes.json by more than 1e-9: {bad}")
    return dict(spreads=spreads, g_spreads=g_spreads, check=check)


def reading_values(vals: Mapping, name: str, reading: str) -> Dict[str, float]:
    """A name's all-views error per wiring at one of SHARE_READINGS."""
    where, key = SHARE_READINGS[reading]
    if where == 'mega':
        return {w: float(x[key]) for w, x in vals['g_mega'].get(name, {}).items()}
    return dict(vals['g_pv'].get(name, {}).get(key, {}))


def shares_table(vals: Mapping, names: Sequence[str], family: str = 'family', k0: str = 'K0') -> pd.DataFrame:
    """The share of the weighting's work of each name at each reading, wiring by wiring (`share_of_work` on the
    all-views errors), with the three errors: rows name, reading, wiring, share, error, k0_error, family_error."""
    rows = []
    for reading in SHARE_READINGS:
        fk, ff = reading_values(vals, k0, reading), reading_values(vals, family, reading)
        for v in names:
            for w, e in reading_values(vals, v, reading).items():
                if w in fk and w in ff:
                    rows.append(dict(name=v, reading=reading, wiring=w, share=share_of_work(fk[w], e, ff[w]), error=e,
                                     k0_error=fk[w], family_error=ff[w]))
    return pd.DataFrame(rows, columns=['name', 'reading', 'wiring', 'share', 'error', 'k0_error', 'family_error'])


def work_classes(sh: pd.DataFrame, name: str, wirings: Sequence[str]) -> dict:
    """The classes on the shares over `wirings` (the eight, or T beside): per reading the mean share, the wirings under
    0.5; "does the weighting's work" (each mean 0.8 or more and at most two wirings under 0.5 at any, all three readings
    read on every wiring), "does part of it" (0.5 or more at megamat's and at the APL16 somata); None where a reading is
    not read on every one of `wirings`."""
    s = sh[(sh.name == name) & sh.wiring.isin(list(wirings))] if len(sh) else sh
    per = {}
    for reading in SHARE_READINGS:
        x = s[s.reading == reading]
        per[reading] = dict(n=int(len(x)), mean=float(x.share.mean()) if len(x) else float('nan'),
                            under_half=int((x.share < PART_OF_WORK).sum()),
                            complete=bool(len(x) == len(wirings)))
    full = all(per[r]['complete'] for r in SHARE_READINGS)
    part_read = all(per[r]['complete'] for r in STEP2_READINGS)
    does = (bool(all(per[r]['mean'] >= WORK and per[r]['under_half'] <= WORK_UNDER_HALF_AT_MOST for r in SHARE_READINGS))
            if full else None)
    part = bool(all(per[r]['mean'] >= PART_OF_WORK for r in STEP2_READINGS)) if part_read else None
    return dict(readings=per, does_the_work=does, does_part_of_it=part, n_wirings=len(wirings))


def way_classes(rows: pd.DataFrame) -> dict:
    """"Reaches the family's weights" and "part of the way" from per-wiring weight rows (columns w_way_gini, w_way_h90):
    the means over the wirings."""
    if not len(rows):
        return dict(way_gini=None, way_h90=None, reaches=None, part_of_the_way=None)
    g, h = float(rows.w_way_gini.mean()), float(rows.w_way_h90.mean())
    return dict(way_gini=g, way_h90=h, reaches=bool(g >= REACHES and h >= REACHES),
                part_of_the_way=bool(g >= PART_OF_THE_WAY and h >= PART_OF_THE_WAY), n_wirings=int(len(rows)))


def experience_matters(vals: Mapping, g_spreads: Mapping, a: str, b: str, wirings: Sequence[str]) -> dict:
    """A rule's arms on A (`a`) and on B (`b`): per wiring whether they differ by more than the bar over every view at
    megamat's somata or at the APL16 somata with APL on; 'matters' when on EXPERIENCE_ON of the eight wirings (None on
    fewer wirings read)."""
    bar_m, bar_a = g_spreads.get('kc_soma'), g_spreads.get('apl16/apl16/on')
    ma, mb = reading_values(vals, a, 'megamat/kc_soma'), reading_values(vals, b, 'megamat/kc_soma')
    aa, ab = reading_values(vals, a, 'apl16/on'), reading_values(vals, b, 'apl16/on')
    per = {}
    for w in wirings:
        if all(w in x for x in (ma, mb, aa, ab)):
            per[w] = bool(abs(ma[w] - mb[w]) > bar_m or abs(aa[w] - ab[w]) > bar_a)
    n = int(sum(per.values()))
    return dict(per_wiring=per, n_differ=n, n_read=len(per), bars=dict(megamat=bar_m, apl16_on=bar_a),
                matters=bool(n >= EXPERIENCE_ON) if len(per) == len(E136_WIRINGS) else None)


def choose_step2(candidates: Mapping[str, Mapping], spans: Mapping[str, float]) -> dict:
    """Step 2's arms (STATEMENTS): among `candidates` (arm -> dict(means at STEP2_READINGS, held, settled)), those held
    and settled whose means are 0.5 or more at both readings; the narrowest passing range control (the smallest mean
    over T of its largest over smallest factor, `spans`) first, then rules and form N by the smaller of their two means,
    then the other passing controls likewise; at most STEP2_MAX. Returns dict(arms, passing, narrowest_control)."""
    def score(a):
        return min(float(candidates[a]['means'][r]) for r in STEP2_READINGS)
    passing = [a for a, c in candidates.items() if c.get('held') and c.get('settled', True)
               and all(np.isfinite(c['means'].get(r, np.nan)) and c['means'][r] >= PART_OF_WORK for r in STEP2_READINGS)]
    controls = [a for a in passing if ARMS[a].kind == 'control']
    others = sorted([a for a in passing if ARMS[a].kind != 'control'], key=lambda a: (-score(a), a))
    narrow = min(controls, key=lambda a: (spans.get(a, np.inf), a)) if controls else None
    chosen = [narrow] if narrow else []
    for a in others + sorted([c for c in controls if c != narrow], key=lambda a: (-score(a), a)):
        if len(chosen) >= STEP2_MAX:
            break
        chosen.append(a)
    order = [a for a in chosen if ARMS[a].kind != 'control'] + [a for a in chosen if ARMS[a].kind == 'control']
    return dict(arms=order, passing=passing, narrowest_control=narrow,
                scores={a: score(a) for a in passing})


def tail_idle(classes: Mapping[str, Mapping], step2: Sequence[str], step1_pass: Sequence[str]) -> dict:
    """"The tail is idle" (STATEMENTS): read on C100 where it is read on the eight wirings; C10 doing the work and free
    where C100 lost its slot to rules and form N; not idle where C100 failed step 2's gate on T; else not read (None)."""
    c = classes.get('C100') or {}
    if c.get('does_the_work') is not None:
        idle = bool(c.get('does_the_work') and c.get('free_on_the_gate'))
        return dict(idle=idle, on='C100')
    if 'C100' not in step1_pass:
        return dict(idle=False, on='C100', why="C100 failed step 2's gate on T")
    c10 = classes.get('C10') or {}
    if 'C10' in step2 and c10.get('does_the_work') is not None:
        if c10.get('does_the_work') and c10.get('free_on_the_gate'):
            return dict(idle=True, on='C10', why="C10 (inside C100's range) does the work and is free: a fortiori")
    return dict(idle=None, on=None, why='C100 is not read on the eight wirings')


def outcome_letter(classes: Mapping[str, Mapping], identity_exact: bool, step2_done: bool,
                   tail: Mapping) -> dict:
    """The letter (OUTCOMES): (z) where part I is not exact; None while step 2 is not done; otherwise the first of (a)
    (an arm of G, V or N that reaches the family's weights, does the work and is free on the gate), (b) (one that does
    the work and is free on the gate, or holds), (c) (none does, the tail is idle), (d) (none does, the tail is not idle)
    over the rule and form arms with a class (settled, no failed hold); None, with its reason, where the tail is not
    read."""
    if not identity_exact:
        return dict(letter='z', why='part I is not exact', carrying=[])
    if not step2_done:
        return dict(letter=None, why='step 2 is not read', carrying=[])
    cands = [a for a, c in classes.items() if ARMS.get(a) and ARMS[a].kind in ('rule', 'form')
             and ARMS[a].role in ('arm', 'second start') and c.get('counted')]
    a_ = [a for a in cands if classes[a].get('reaches') and classes[a].get('does_the_work')
          and classes[a].get('free_on_the_gate')]
    if a_:
        return dict(letter='a', why='', carrying=a_)
    b_ = [a for a in cands if classes[a].get('does_the_work')
          and (classes[a].get('free_on_the_gate') or classes[a].get('cls') == 'holds')]
    if b_:
        return dict(letter='b', why='', carrying=b_)
    if tail.get('idle') is None:
        return dict(letter=None, why=f"no rule does the work; the tail is not read ({tail.get('why')})", carrying=[])
    return dict(letter='c' if tail['idle'] else 'd', why='', carrying=[tail.get('on')] if tail['idle'] else [])


def realism_rows(reads: pd.DataFrame, arm: str) -> dict:
    """The realism the entry names for every arm, per panel from its reads' rows: the largest over the smallest
    factor (the largest over the wirings), the KCs at zero and at the ceiling, the hold's APL factor (mean, least,
    largest), the largest spike counts and the response rates by KC type (means over the wirings)."""
    r = reads[reads.arm == arm]
    out = {}
    for p, g in r.groupby('panel'):
        rec = dict(max_over_min=float(g.w_max_over_min.max()), n_zero=int(g.w_n_zero.max()),
                   n_ceiling=int(g.w_n_ceiling.max()), apl_factor_mean=float(g.apl_factor.mean()),
                   apl_factor_min=float(g.apl_factor.min()), apl_factor_max=float(g.apl_factor.max()),
                   max_count_on=float(g.max_count_on.max()), max_count_off=float(g.max_count_off.max()))
        for c in ('on', 'off'):
            rec.update({k: float(g[k].mean()) for k in g.columns if str(k).startswith(f'rate_{c}_')})
        out[str(p)] = rec
    return out


def reads_weights(reads: pd.DataFrame, arm: str, panel_first: Sequence[str] = ('megamat', 'apl16')) -> pd.DataFrame:
    """An arm's weight statistics per wiring from its reads' rows (the first panel of `panel_first` read there)."""
    r = reads[reads.arm == arm]
    out = []
    for w, g in r.groupby('wiring'):
        for p in (*panel_first, *PANELS):
            x = g[g.panel == p]
            if len(x):
                out.append(x.iloc[-1])
                break
    return pd.DataFrame(out)


def part_score() -> dict:
    """The score of what is read under the committed lock: every arm read on T (megamat and APL16) or on the eight
    wirings, the family and E161's arms on record, through E136's score functions against all flies:
    - megamat's stage error, its stages and every view (score_megamat.csv); the held-out somata on strength and every
      view (score_panels.csv, score_panels_all_views.csv); the APL16 rows with the bands (score_apl16.csv) and the APL
      effect through the calibrated readout (score_apl_effect.csv); the co-response (E161's `coresponse_table`, E160's
      reading; score_coresponse.csv);
    - the shares of the weighting's work (score_shares.csv), the weights (score_weights.csv), the order of the KCs
      (score_order.csv);
    - score.json: per arm the comparisons on T (E136's `classify`), E139's class and "free on the gate" (E171's) on the
      eight wirings, the work and the way classes, the holds, its steady states; "the experience matters" per rule; step
      2's choice (`choose_step2`, recorded; `--part choose2` fixes it); part U; the tail; the letter."""
    from experiments import E139_normalization_ladder as E139
    from experiments.E171_score import free_on_the_gate
    E161 = _e161()
    t0 = time.time()
    lock = require_lock()
    reads = lock_reads(lock)
    with _family_module() as F:
        F.require_gate()
    arms = [a for a in ARMS if ARMS[a].role != 'identity' and a in set(reads.get('arm', pd.Series(dtype=str)))]
    with _family_module() as F:
        stages = tuple(F.LOSS_STAGES)
        register_on_record(F)
        register_arms(F, arms)
        ws_of = {F.FAMILY: tuple(F.WIRINGS), **{n: tuple(F.WIRINGS) for n in ON_RECORD}}
        for a in arms:
            ws_of[a] = arm_wirings(a, reads, ('megamat',)) or ()
        names = [F.FAMILY, *ON_RECORD, *[a for a in arms if ws_of[a]]]
        vals = score_values(F, names, ws_of, stages)
        bb = bars(F, stages, vals)
        spreads, g_spreads = bb['spreads'], bb['g_spreads']
        guard = dict(mega=vals['g_mega'], panels=vals['g_pv'], spreads=g_spreads)
        apl_rows, eff_rows, order_rows = [], [], []
        for v in names:
            r = F.apl16_rows(v)
            if len(r):
                apl_rows.append(r.assign(name=v))
            for w in F.WIRINGS:
                run = F.load_read(F.ReadPoint(v, 'apl16', w, None))
                if run is None:
                    continue
                eff_rows.append(dict(name=v, wiring=w, **E139.apl_effect_parts(E139.run_outputs(run))))
                order_rows.append(dict(name=v, wiring=w, h_silent=silent_share(run.conditions['on']['responses'],
                                                                                wiring_bits(w)['H']),
                                       n_H=len(wiring_bits(w)['H'])))
        apl = pd.concat(apl_rows, ignore_index=True) if apl_rows else pd.DataFrame()
        realism = {v: F.realism_of(apl[apl.name == v]) if len(apl) else {} for v in names}
        co, co_status = E161.coresponse_table(F, names, {n: ws_of.get(n, ()) for n in names})
        sh = shares_table(vals, names)
        classes, wrows, cands, spans = {}, [], {}, {}
        for v in arms:
            spec = ARMS[v]
            rec = dict(arm=v, spec=asdict(spec), wirings=list(ws_of[v]))
            rows = reads[reads.arm == v]
            failed = E161.holds_failed(v, rows, F.HOLD_TOL)
            fw = E161.failed_wirings(failed)
            n_t = len(fw & set(F.T_WIRINGS))
            rec.update(holds_failed=failed, held=bool(n_t < len(F.T_WIRINGS) / 2))
            if spec.kind == 'rule':
                st = {}
                for w in F.WIRINGS:
                    for p in (STEP3_PANELS if spec.leave_out else (None,)):
                        r = steady_record(arm_steady_key(v, w, p), lock)
                        if r:
                            st[w if p is None else f'{w}/{p}'] = dict(
                                settled=r.get('settled'), passes=r.get('passes'), theta=r.get('theta'), g=r.get('g'),
                                max_over_min=(r.get('weights') or {}).get('max_over_min'))
                rec['steady'] = st
                rec['settled'] = bool(st) and all(x['settled'] for x in st.values())
            else:
                rec['settled'] = True
            wr = reads_weights(reads, v)
            for _, x in wr.iterrows():
                wrows.append(dict(arm=v, wiring=x['wiring'], **{k: x[k] for k in x.index if str(k).startswith('w_')}))
            rec['way_T'] = way_classes(wr[wr.wiring.isin(F.T_WIRINGS)]) if len(wr) else way_classes(wr)
            rec['way'] = way_classes(wr) if len(wr) == len(F.WIRINGS) else dict(way_classes(wr), reaches=None,
                                                                              part_of_the_way=None)
            rec['reaches'], rec['part_of_the_way'] = rec['way']['reaches'], rec['way']['part_of_the_way']
            if len(wr):
                spans[v] = float(wr[wr.wiring.isin(F.T_WIRINGS)].w_max_over_min.mean())
            rec['work_T'] = work_classes(sh, v, F.T_WIRINGS)
            rec['work'] = work_classes(sh, v, F.WIRINGS)
            rec['does_the_work'], rec['does_part_of_it'] = rec['work']['does_the_work'], rec['work']['does_part_of_it']
            if v in STEP1_ARMS or v in SECOND_START.values():
                cands[v] = dict(means={r: rec['work_T']['readings'][r]['mean'] for r in STEP2_READINGS},
                                held=rec['held'], settled=rec['settled'])
            if v in vals['mega'] and F.FAMILY in vals['mega'] and all(w in vals['mega'][v] for w in F.T_WIRINGS):
                rec['on_T'] = F.classify(v, stages, vals['mega'], vals['pv'], spreads, realism, {}, None, guard,
                                         wirings=F.T_WIRINGS)
                ok, why = free_on_the_gate(rec['on_T'], failed)
                rec['free_on_the_gate_T'], rec['free_on_the_gate_T_failed_on'] = bool(ok), why
            eight = (len(ws_of[v]) == len(F.WIRINGS)
                     and all(len(vals['pv'].get(v, {}).get(k, {})) == len(F.WIRINGS) for k in F.HOLDS_PANELS))
            if eight:
                c8 = F.classify(v, stages, vals['mega'], vals['pv'], spreads, realism, {}, None, guard,
                                wirings=F.WIRINGS)
                if failed:
                    c8['reasons'].append('a hold fails: ' + ', '.join(failed))
                    c8['cls'] = 'no class'
                if not rec['settled']:
                    c8['reasons'].append('a steady state did not settle')
                    c8['cls'] = 'no class'
                ok, why = free_on_the_gate(c8, failed)
                rec.update(all_eight=c8, cls=c8['cls'], free_on_the_gate=bool(ok), free_on_the_gate_failed_on=why)
            else:
                rec.update(cls=None, free_on_the_gate=None,
                           why_no_class='not read on the eight wirings with every panel (step 2)')
            rec['counted'] = bool(eight and not failed and rec['settled'])
            rec['coresponse'] = E161.coresponse_classes(co, v, F.FAMILY, fw, wirings=ws_of[v]) if len(co) else {}
            rec['realism'] = realism_rows(reads, v)
            classes[v] = rec
        exp = {}
        for rule in ('G', 'V'):
            a, b = f'{rule}-A', f'{rule}-B'
            if a in classes and b in classes:
                ws = [w for w in F.WIRINGS if w in classes[a]['wirings'] and w in classes[b]['wirings']]
                exp[rule] = experience_matters(vals, g_spreads, a, b, ws)
        ident = _read_json(identity_path())
        identity_exact = bool(ident.get('exact') is True and ident.get('lock_sha256') == lock['sha256'])
        step1_done = all(read_state(a, p, w, lock, set(reads.tag)) in ('done', 'unsettled')
                         for a, p, w in planned(1)[1])
        choice = choose_step2(cands, spans) if step1_done else None
        s2 = _read_json(out_dir() / 'step2_arms.json')
        step2_list = list(s2.get('arms') or []) if s2 else []
        step2_done = bool(s2) and all(read_state(a, p, w, lock, set(reads.tag)) in ('done', 'unsettled')
                                      for a, p, w in planned(2, step2_list)[1])
        tail = tail_idle(classes, step2_list, (s2 or {}).get('passing') or [])
        letter = outcome_letter(classes, identity_exact, step2_done, tail)
        twins = {}
        for a, tw in TWINS.items():
            if tw in classes:
                twins[tw] = dict(of=a, work_T=classes[tw]['work_T'], on_T=classes[tw].get('on_T'),
                                 arm_work_T=(classes.get(a) or {}).get('work_T'))
        realism_flags = {v: {w: f for w, f in realism.get(v, {}).items() if f} for v in arms}
        out = dict(lock_sha256=lock['sha256'], measure=F.MEASURE, stages=list(stages), arms=arms,
                   identity_exact=identity_exact, step1_done=step1_done, step2_choice=choice, step2_arms=step2_list,
                   step2_done=step2_done, part_u=_read_json(out_dir() / 'part_u.json') or None,
                   spreads=spreads, spreads_all_views=g_spreads, bars_check_e139=bb['check'],
                   experience=exp, tail=tail, letter=letter, twins=twins, coresponse_status=co_status,
                   realism_flags={v: f for v, f in realism_flags.items() if f},
                   unsettled=sorted(v for v, c in classes.items() if ARMS[v].kind == 'rule' and not c['settled']),
                   classes=classes, time=_now(), host=_host())
        _write_csv(pd.DataFrame(vals['mrows']), out_dir() / 'score_megamat.csv')
        _write_csv(vals['panels'], out_dir() / 'score_panels.csv')
        _write_csv(vals['g_panels'], out_dir() / 'score_panels_all_views.csv')
        _write_csv(apl, out_dir() / 'score_apl16.csv')
        _write_csv(pd.DataFrame(eff_rows), out_dir() / 'score_apl_effect.csv')
        _write_csv(co, out_dir() / 'score_coresponse.csv')
        _write_csv(sh, out_dir() / 'score_shares.csv')
        _write_csv(pd.DataFrame(wrows), out_dir() / 'score_weights.csv')
        _write_csv(pd.DataFrame(order_rows), out_dir() / 'score_order.csv')
        _write_json(out_dir() / 'score.json', out)
        _write_json(out_dir() / 'provenance_score.json', dict(part='score', script=SCRIPT, lock=lock['sha256'],
                                                               seconds=round(time.time() - t0, 1), host=_host(),
                                                               time=_now(), arms=arms, **_commits()))
    return dict(letter=letter, step2_choice=choice, classes={v: c.get('cls') for v, c in classes.items()})


def choose2() -> dict:
    """Step 2's arms fixed once (step2_arms.json) from the score's choice; refused before step 1 is read and scored, or
    once written."""
    p = out_dir() / 'step2_arms.json'
    if p.exists():
        raise RuntimeError(f'{p} is written; remove it by hand if a new choice is meant')
    rec = _read_json(out_dir() / 'score.json')
    if not rec.get('step1_done') or not rec.get('step2_choice'):
        raise RuntimeError('step 1 is not read and scored (--part score once every step 1 read is done)')
    if rec.get('lock_sha256') != require_lock()['sha256']:
        raise RuntimeError('score.json is of another lock')
    out = dict(rec['step2_choice'], rule=STATEMENTS[8], time=_now(), host=_host(), lock_sha256=rec['lock_sha256'])
    _write_json(p, out)
    return out


# ---------------------------------------------------------------------------
# the model-output archive's params.csv

VARIANT_PARAM_KEYS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                       'wKCKC_scale')
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    *VARIANT_PARAM_KEYS, *(f'off_{k}' for k in VARIANT_PARAM_KEYS), 'hold_form', 'thr_factor', 'apl_factor',
    'at_bound_thr', 'at_bound_apl', 'target_on', 'target_off', 'rate_on', 'rate_off', 'max_count_on', 'max_count_off',
    'w_gini', 'w_h90_share', 'w_max_over_min', 'w_n_zero', 'w_n_ceiling', 'w_slope_log_b', 'steady_key',
    'factor_sha256', 'input_sha256')


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json) with the arm's definition (`ArmSpec`), the experience behind its factors, the steady state's
    key and its theta and g where a rule's, VARIANT_READ_COLUMNS from the tag's row of the reads, and the family's saved
    run it started from. Every KC's factor is beside the run (<tag>_factors.parquet); the steady states' records and
    every pass's factors are in results/.../steady/ and outputs/.../steady/. A run with no row in the reads is
    refused."""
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
        row = reads.loc[tag]
        arm = str(row['arm'])
        spec = ARMS[arm]
        st = steady_record(str(row['steady_key'])) if isinstance(row.get('steady_key'), str) else {}
        r = dict(tag=tag, variant=tag, arm=arm, kind=spec.kind, role=spec.role, rule=spec.rule,
                 exponent=spec.exponent, ceiling_ratio=spec.ceiling, start=spec.start, leave_out=spec.leave_out,
                 experience=row.get('experience'), panel=row['panel'], wiring=row['wiring'], subdir='read',
                 start_run=d.get('start_run'), steady_theta=st.get('theta'), steady_g=st.get('g'),
                 steady_passes=st.get('passes'), steady_settled_at=st.get('settled_at'))
        r['kind_words'] = (f"{arm} ({spec.description}) on the {r['panel']} input, wiring {r['wiring']}, from the "
                           f"family's saved run {r['start_run']}, both response counts held at its own (E139's hold)")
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
    _write_csv(df, Path(out) if out is not None else out_dir() / 'variants.csv')
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'step0', 'identity', 'lane', 'u', 'score', 'choose2',
                                                      'variants', 'list'))
    ap.add_argument('--step', type=int, default=1, choices=(1, 2, 3))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--arms', nargs='+', help="--part lane / list: the step's arms (default: the step's own)")
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--no-wait', action='store_true', help='--part lane: exit rather than poll for steady states')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB)
    ap.add_argument('--no-e161-check', action='store_true', help="--part step0: skip E161's values through the score")
    a = ap.parse_args(argv)
    if a.part == 'lock':
        rec = write_lock()
        print(f"E186 lock: {LOCK_COPY} and {lock_path()} ({rec['experiences']['n']}); commit {LOCK_COPY.name}",
              flush=True)
    elif a.part == 'step0':
        print(json.dumps(part_step0(not a.no_e161_check), indent=1, default=_json_default), flush=True)
    elif a.part == 'identity':
        print(json.dumps(part_identity(), indent=1, default=_json_default), flush=True)
    elif a.part == 'lane':
        with _family_module() as F:
            F.require_gate()
        part_lane(a.step, a.lane, a.arms, a.reverse, a.reclaim, a.max_rss_gb, not a.no_wait)
    elif a.part == 'u':
        print(json.dumps(part_u(), indent=1, default=_json_default), flush=True)
    elif a.part == 'score':
        print(json.dumps(part_score(), indent=1, default=_json_default), flush=True)
    elif a.part == 'choose2':
        print(json.dumps(choose2(), indent=1, default=_json_default), flush=True)
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)
    elif a.part == 'list':
        with pd.option_context('display.max_rows', 500, 'display.width', 200):
            print(part_list(a.step, a.arms).to_string(index=False), flush=True)


if __name__ == '__main__':
    main()

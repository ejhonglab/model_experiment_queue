#!/usr/bin/env python3
"""E177, the depletion at the PN boutons under the weaker antennal-lobe normalization, at both pulses: the held-out
panels for the two depletions read at the flies' pulses, the same two at the fitted model, all of them at the
half-second pulse, and the recovery slowed (experiment_priorities.md, E177; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-12 03:48; moved by hal 2026-12-12 04:11 on Tom's words of 2026-12-10 11:20;
claimed by viki 2026-12-12 04:14; code by viki's Opus code subagent). Reads at fixed values named beforehand on E175's
flies' pulse runner: no fit, no search, no olfsysm change (bouton_ves_p and bouton_tau_r are existing options).

Definitions (the lock, experiments/E177_lock.json, committed before any read; `lock_contents`):
- the arms (`make_spec`): bouton depletion at release probability 0.01 and 0.03 with recovery over 1 s (E175's
  dep0.01 and dep0.03, E82's B3 settings) at the family's calyx at the additive term 1000 and at the fitted model's
  point; an arm is E175's `Arm` (its kwargs passed through E175's `simulate_read`), the arms at the calyx at 1000 at the
  flies' pulses being E175's own;
- the slowed arms (part C): the same two steady states (the product of release probability and recovery, STEADY) with
  recovery over 3 s, at the calyx at 1000 ('-r3');
- the pulses, windows, hold and readings: E175's at the flies' pulses (megamat, validation2 and the mixtures at 3 s, the
  APL16 input at 2 s; E175's windows and readings); at 0.5 s ('-p05') E134's reading of the whole half second (E175's
  `simulate_read` with the onset window and no record, as E175's part I and E176's twins), both rates held at E136's
  `read_targets` (E139's hold) on every panel;
- the references (REFS): the unrefitted family at the same pulse for E139's classes; the arm's own base for "free"; the
  fitted model at the same pulse for "stands in for the rise"; at the flies' pulses E175's reads of the three bases, at
  0.5 s those of record (E136's family, E139's F_inhadd1000, E136's A1);
- the spreads: E175's at the flies' pulses (the SD over E175's family's eight wirings), E139's at 0.5 s.

Parts (CLI `--part`):
- step0 (no simulation): E175's saved score tables (score_megamat.csv, score_panels.csv, score_apl16.csv) of its nine
  arms, the six adaptation arms classed against the family at the pulse by E136's `classify` with megamat and the
  APL16 somata; the planner's probe reproduced (PROBE: a value counts when the unrounded value lies within 0.001 of the
  quoted one) and the entry's table of record beside (ENTRY_TABLE, rounded to 3 decimals); step0.json, step0_values.csv,
  step0_classes.csv, provenance_step0.json;
- lock (no simulation): experiments/E177_lock.json and results/.../lock.json, the same bytes (`--draft`: the committed
  copy only, marked a draft, which the lock then replaces; `require_lock` refuses a draft);
- identity (part I): on P3, this path returns E175's reads of the calyx at 1000 with depletion at 0.03 (megamat at 3 s,
  the APL16 input at 2 s) and, with the depletion off, E139's megamat run at 0.5 s, each with 0 differing counts
  (identity_<digest[:12]>.json for the code state, which every lane needs);
- rulings (`--record <json>`): the planner's rulings on the lock's OPEN_POINTS (experiments/E177_rulings.json and
  results/.../rulings.json, the same bytes), before any read;
- A, B, C, D (lanes, `--lane <host>[-<n>] [--reverse] [--max-rss-gb]`, claims under results/.../claims/<tag>/, exit
  75 to be restarted once the memory passes the limit): part A the flies' pulses (64 reads: the two depletions at the
  calyx at 1000 on validation2 and the mixtures, the two at the fitted model on megamat and the APL16 input); part B the
  half-second pulse (88: the two at the calyx at 1000 on the four panels, the two at the fitted model on megamat, and,
  last, the calyx at 1000 with the depletion off on the APL16 input, BASE_TWIN_HALF, added by the rulings); part C the
  recovery slowed (32: megamat and the APL16 input); part D gated by the score (`part_d_rule`, at most 112);
- score (no simulation): at each pulse apart, megamat's stage error with every stage and view, the held-out panels, the
  bands, the late firing, the responders late over early, the APL effect, the somata with and without aa's entry and
  the co-response (a description); the classes, part D's reads and the outcomes (classes.json, score_*.csv);
- variants: variants.csv for the model-output archive's params.csv; list: the planned reads and their state.

The classes, on T against the held-out half, at each pulse apart: "improves", "holds", "megamat only", "one stage at
another's cost" (E139's: E136's `classify` against the family at the same pulse); "free" (E175's `is_free`, against the
arm's own base); "stands in for the rise" (E176's `stands_in`, against the fitted model at the same pulse); "returns the
fitted model's hold" (a depletion at the fitted model 'holds' at the flies' pulses); "the time course carries it"
(`carries`: the slowed arm against its 1 s twin); "gives the flies' fall" and "bounds the late firing" (E175's).

Outcomes (OUTCOMES, the planner's chances): the first of (z), (a), (b), (c) that applies, the others beside: (z) an
identity fails; (a) an arm holds at the flies' pulses; (b) megamat only at the flies' pulses; (c) no arm improves with
its hold met; (d) an arm holds at the half-second pulse; (e) a depletion stands in for the rise; (f) it returns the
fitted model's hold; (g) the time course carries it; (h) a slowed arm gives the flies' fall; (i) a hold fails (that arm
has no class, and the letter does not wait on it).

The rulings on the lock's open points (notes/E177_rulings.md, 'The edits'; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-12 04:46; experiments/E177_rulings.json) added, all in the score but the
first:
- part B's eight reads of BASE_TWIN_HALF (point half_calyx_apl16): at 0.5 s 'free' for an arm at the calyx at 1000
  reads its bands against them (`free_half`), with E102's flags beside ('free_e102', a near-tie where they differ) and
  the two readings of the calyx at 1000's APL16 somata tabled (`base_paths`);
- the own change (`own_change`): each arm against its own base on each held-out reading, a description in no class;
- the letter (points letter_arms, letter_complete): release probability 0.02 never makes the letter wait; an arm that
  improves with its hold met outside a band gives '(c)' with `outside_band`; (d) reads the arms at the calyx at 1000,
  the fitted-model arms that hold at 0.5 s beside ('d_fitted');
- the time course beside its class (points time_course_reading, pool_settling): the sign in words and the count with
  APL off (`carries`), the share a slowed arm keeps (`kept_share`), the pre-odor output (`pre_odor_rows`) and the pool's
  gap at the onset (`pool_gap`), an estimate from mean rates;
- for Realism, the APL effect and the guard (point spreads_half): the hold's factors against the base's
  (`hold_beside`), the price per arm and pulse (`price_record`), and at 0.5 s the guard's spreads read from E139's
  record (`e139_guard_spreads`), the recomputed beside.

Holds (CLAUDE.md, the entry): only Pratyush's hemibrain (the family's eight wirings); no olfsysm change; no input factor
searched; no fit; only Yang's processed products; Remy's bouton fly 2022-10-21 fly02 stays out (E134's lock); no bouton
identity from position or tuning; the mixtures held out (read, not fitted).

Concentrations: megamat at 10^-3. Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data
within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Outputs: results/E177_bouton_depletion_pulses/ (step0*, lock.json, rulings.json, identity_*, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score_*.csv, classes.json, provenance_*.json, variants.csv); the reads'
runs in outputs/E177_bouton_depletion_pulses/read/ and data/model_outputs/E177_bouton_depletion_pulses/read/ (E175's
layout).

Usage (from the repository root; one simulation process at a time on viki):
    ./venv/bin/python -u -m experiments.E177_bouton_depletion_pulses --part step0 | lock [--draft] | score | list
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E177_bouton_depletion_pulses --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E177_bouton_depletion_pulses --part A --lane <host>[-<n>] [--reverse] [--max-rss-gb 20]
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

EXPERIMENT = 'E177_bouton_depletion_pulses'
SCRIPT = 'experiments/E177_bouton_depletion_pulses.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E177_lock.json'
ENTRY = ("experiment_priorities.md item E177 (planned by a Fable subagent, claude-fable-5-2, spawned from viki "
         "2026-12-12 03:48; moved by hal 2026-12-12 04:11 on Tom's words of 2026-12-10 11:20; claimed by viki "
         "2026-12-12 04:14)")
PLAN_NOTE = 'notes/new_directions_2026-12-12_answer.md'
CANONICAL_NAME = 'the depletion at the PN boutons under the weaker normalization, at both pulses'
LABEL = 'E177'

# ---------------------------------------------------------------------------
# the arms

FAMILY, CALYX, FITTED = 'family', 'calyx1000', 'fitted'
# the bases the depletions are read at (E175's BASES keys)
BASES_READ: Tuple[str, ...] = (CALYX, FITTED)
# the depletions by their steady state: release probability x recovery (s), the product that sets the steady state of
# the pool (olfsysm's n = 1 / (1 + bouton_ves_p bouton_tau_r r)); at recovery over 1 s the release probability itself
STEADY: Dict[str, float] = {'dep0.01': 0.01, 'dep0.03': 0.03, 'dep0.02': 0.02}
MAIN_STEADY: Tuple[str, ...] = ('dep0.01', 'dep0.03')
# part D's release probability 0.02 (only if 0.03 holds at a pulse where 0.01 does not)
EXTRA_STEADY = 'dep0.02'
RECOVERY = 1.0
SLOW_RECOVERY = 3.0
SLOW_SUFFIX = 'r3'
HALF_PULSE = 0.5
HALF_SUFFIX = 'p05'
# the two pulses: 'flies' (each panel at the flies' pulse, E175's PULSES) and 'half' (every panel at 0.5 s)
PULSE_KEYS: Tuple[str, ...] = ('flies', 'half')
PANELS: Tuple[str, ...] = ('megamat', 'apl16', 'validation2', 'mixtures')


@dataclass(frozen=True)
class Spec:
    """One E177 arm: a base of E175's, a depletion by its steady state and its recovery, and a pulse.

    Attributes:
        name: '<base>[-<steady>][-r3][-p05]' (no '_': tags are '<arm>_<panel>_<wiring>'); the arms at the calyx at
            1000 at the flies' pulses with recovery over 1 s, and the three bases, are E175's arms of the same name.
        base: a key of E175's BASES.
        steady: a key of STEADY ('' without depletion).
        tau_r: bouton_tau_r (s; None without depletion).
        pulse: None (each panel's flies' pulse, E175's PULSES) or HALF_PULSE.
    """
    name: str
    base: str
    steady: str = ''
    tau_r: Optional[float] = None
    pulse: Optional[float] = None

    @property
    def ves_p(self) -> Optional[float]:
        """bouton_ves_p: the steady state's product over the recovery (None without depletion)."""
        return None if not self.steady else float(STEADY[self.steady] / self.tau_r)

    @property
    def slowed(self) -> bool:
        return bool(self.steady) and self.tau_r == SLOW_RECOVERY

    @property
    def pulse_key(self) -> str:
        return 'half' if self.pulse is not None else 'flies'

    def kwargs(self) -> Dict[str, float]:
        """The depletion's kwargs (bouton_ves_p, bouton_tau_r; {} without depletion)."""
        return {} if not self.steady else dict(bouton_ves_p=self.ves_p, bouton_tau_r=float(self.tau_r))

    def twin(self) -> Optional[str]:
        """A slowed arm's twin at recovery over 1 s (the same steady state, base and pulse); None otherwise."""
        if not self.slowed:
            return None
        return make_spec(self.base, self.steady, pulse=self.pulse).name

    def arm(self) -> 'P.Arm':
        """E175's Arm of this spec: E175's own where it has one of this name and these kwargs (the bases and the
        depletions at 1 s at the flies' pulses), else a new one with the depletion's kwargs."""
        a = P.ARM_BY_NAME.get(self.name)
        if a is not None and a.kwargs() == self.kwargs():
            return a
        desc = P.BASES[self.base].description
        if self.steady:
            desc += (f'; bouton depletion at release probability {self.ves_p:.6g}, recovery over {self.tau_r:g} s '
                     f'(the steady state of {self.steady})')
        if self.pulse is not None:
            desc += f'; at the {self.pulse:g} s pulse'
        adaptation = self.steady + (f'-{SLOW_SUFFIX}' if self.slowed else '')
        kws = (('bouton_ves_p', self.ves_p), ('bouton_tau_r', float(self.tau_r))) if self.steady else ()
        return P.Arm(self.name, self.base, adaptation, kws, desc)

    def record(self) -> dict:
        return dict(name=self.name, base=self.base, steady=self.steady, steady_product=STEADY.get(self.steady),
                    bouton_ves_p=self.ves_p, bouton_tau_r=self.tau_r, pulse=self.pulse, pulse_key=self.pulse_key,
                    slowed=self.slowed, twin=self.twin(), kws=self.kwargs())


def make_spec(base: str, steady: str = '', slowed: bool = False, pulse: Optional[float] = None) -> Spec:
    """A spec by its base, steady state (a key of STEADY, '' for none), recovery (RECOVERY, or SLOW_RECOVERY where
    `slowed`) and pulse (None: the flies'; HALF_PULSE), named '<base>[-<steady>][-r3][-p05]'."""
    if base not in P.BASES:
        raise ValueError(f'{base=}')
    if steady and steady not in STEADY:
        raise ValueError(f'{steady=}')
    if slowed and not steady:
        raise ValueError('a slowed arm needs a depletion')
    if pulse is not None and float(pulse) != HALF_PULSE:
        raise ValueError(f'{pulse=}')
    parts = [base] + ([steady] if steady else []) + ([SLOW_SUFFIX] if slowed else []) \
        + ([HALF_SUFFIX] if pulse is not None else [])
    name = '-'.join(parts)
    if '_' in name:
        raise ValueError(name)
    return Spec(name, base, steady, (SLOW_RECOVERY if slowed else RECOVERY) if steady else None,
                None if pulse is None else float(pulse))


def parse_spec(name: str) -> Spec:
    """The spec of an arm's name (`make_spec`'s inverse); ValueError for another name."""
    parts = str(name).split('-')
    base, rest = parts[0], parts[1:]
    pulse = HALF_PULSE if rest and rest[-1] == HALF_SUFFIX else None
    rest = rest[:-1] if pulse is not None else rest
    slowed = bool(rest) and rest[-1] == SLOW_SUFFIX
    rest = rest[:-1] if slowed else rest
    if len(rest) > 1:
        raise ValueError(f'{name!r} is not an E177 arm')
    s = make_spec(base, rest[0] if rest else '', slowed, pulse)
    if s.name != name:
        raise ValueError(f'{name!r} is not an E177 arm')
    return s


# the calyx at 1000 with the depletion off on the APL16 input at 0.5 s through this path (part I's arm), part B's last
# eight reads (the rulings' point half_calyx_apl16): "free" at 0.5 s reads its bands against them and the depletion's
# own change at the APL16 somata reads them; E102's runs stay E139's of record, beside
BASE_TWIN_HALF = make_spec(CALYX, pulse=HALF_PULSE).name
# the arms of each part: (base, steady, slowed, pulse, panels)
PartGroup = Tuple[str, str, bool, Optional[float], Tuple[str, ...]]
PART_GROUPS: Dict[str, Tuple[PartGroup, ...]] = {
    'A': tuple((CALYX, s, False, None, ('validation2', 'mixtures')) for s in MAIN_STEADY)
    + tuple((FITTED, s, False, None, ('megamat', 'apl16')) for s in MAIN_STEADY),
    'B': tuple((CALYX, s, False, HALF_PULSE, PANELS) for s in MAIN_STEADY)
    + tuple((FITTED, s, False, HALF_PULSE, ('megamat',)) for s in MAIN_STEADY)
    + ((CALYX, '', False, HALF_PULSE, ('apl16',)),),
    'C': tuple((CALYX, s, True, None, ('megamat', 'apl16')) for s in MAIN_STEADY),
}
PART_COUNTS: Dict[str, int] = {'A': 64, 'B': 88, 'C': 32}
D_MAX = 112
# part D: a fitted-model arm's held-out panels at a pulse (the panels it has not been read on there)
D_HELD_OUT: Dict[str, Tuple[str, ...]] = {'flies': ('validation2', 'mixtures'),
                                          'half': ('validation2', 'mixtures', 'apl16')}
# the order in which part D's release probability 0.02 is read where both pulses would name it (OPEN_POINTS
# part_d_count): the flies' pulse first, at most one pulse
D_EXTRA_ORDER: Tuple[str, ...] = ('flies', 'half')

ReadPt = P.ReadPt


def main_specs(pk: str) -> List[Spec]:
    """The arms that enter E139's classes and the letters (a) to (d) at a pulse: the two depletions at the two bases."""
    return [make_spec(b, s, pulse=None if pk == 'flies' else HALF_PULSE) for b in BASES_READ for s in MAIN_STEADY]


def slowed_specs() -> List[Spec]:
    """Part C's two slowed arms at the calyx at 1000 at the flies' pulses."""
    return [make_spec(CALYX, s, True) for s in MAIN_STEADY]


def extra_spec(pk: str) -> Spec:
    """Part D's release probability 0.02 at the calyx at 1000 at a pulse."""
    return make_spec(CALYX, EXTRA_STEADY, pulse=None if pk == 'flies' else HALF_PULSE)


def _groups_reads(groups: Sequence[PartGroup]) -> List[Tuple[Spec, ReadPt]]:
    """Reads in a forward lane's order: per wiring group (T first, then S), per arm, per panel, the group's wirings."""
    from experiments import E136_stage_population_fit as F
    pts: List[Tuple[Spec, ReadPt]] = []
    for wg in (F.T_WIRINGS, F.S_WIRINGS):
        for base, steady, slowed, pulse, panels in groups:
            s = make_spec(base, steady, slowed, pulse)
            for p in panels:
                pts += [(s, ReadPt(s.name, p, w)) for w in wg]
    return pts


def planned_reads(part: str, gate: Optional[Mapping] = None) -> List[Tuple[Spec, ReadPt]]:
    """A part's reads in a forward lane's order (A 64, B 88, C 32); part D's from the score's gate (`gate`: its
    `part_d_rule` record, 'entries' of dict(arm, panels)), at most D_MAX."""
    if part in PART_GROUPS:
        return _groups_reads(PART_GROUPS[part])
    if part != 'D':
        raise ValueError(f'{part=}')
    groups = []
    for e in (gate or {}).get('entries') or []:
        s = parse_spec(e['arm'])
        groups.append((s.base, s.steady, s.slowed, s.pulse, tuple(e['panels'])))
    pts = _groups_reads(groups)
    if len(pts) > D_MAX:
        raise RuntimeError(f'part D names {len(pts)} reads, above {D_MAX}')
    return pts


def source_of(arm: str, panel: str) -> str:
    """Whose read an arm's point is: 'E175' for E175's reads (its nine arms on megamat and the APL16 input at the
    flies' pulses, its three bases on validation2 and the mixtures, part P), else 'E177'."""
    if arm in P.ARM_BY_NAME and (panel in ('megamat', 'apl16') or (arm in P.BASES and panel in P.PART_PANELS['P'])):
        return 'E175'
    return 'E177'


# ---------------------------------------------------------------------------
# the classes, the gate and the outcomes (the entry's)

# the bar on megamat's stage error at each pulse (the entry's 'two standard errors': 0.020 at 0.5 s, 0.030 at the
# flies' pulse); E136's `compare` computes the standard error from the spreads, the bar names the time course's
# threshold (`carries`)
BARS: Dict[str, float] = {'flies': 0.030, 'half': 0.020}
# "stands in for the rise": megamat's stage error within this of the fitted model's (E176's STANDS_IN_BAR)
STANDS_IN_BAR = 0.020
# "the time course carries it": on this many of the eight wirings with one sign (E175's MOVE_MIN_WIRINGS)
CARRY_MIN_WIRINGS = 6
# the APL16 somata with APL on, the time course's second reading
APL16_ON = ('apl16', 'apl16', 'on')
NOT_APPLICABLE = 'not read at this pulse'
# the somata given with and without this odor's entry (E140's, E139's WITHOUT_ODOR)
WITHOUT_ODOR = 'aa'

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20). It stops.',
    'a': ("An arm holds at the flies' pulses (2 in 5). It is the first setting that does. It goes to Tom and Yang "
          "beside the open decision, with its class at the half-second pulse and what is hard to defend. It is read as "
          "a population of model flies and through the flies' sampling for a near-tie. No base is named."),
    'b': ("Megamat only at the flies' pulses: a panel pays (2 in 5). The note names the panel. The depletion's gain is "
          "then the APL16 somata's, where the lead was seen."),
    'c': 'No arm improves with its hold met (1 in 8).',
    'd': ("An arm holds at the half-second pulse (1 in 5). Under the reading of record the weaker normalization would "
          "keep the held-out somata without the rise of the inhibition among KCs. It goes to Tom and Yang."),
    'e': 'A depletion stands in for the rise at a pulse (1 in 4).',
    'f': "It returns the fitted model's hold (1 in 3).",
    'g': ("The time course carries it (1 in 3). If it does not, the gain is the steady state's compression, and a "
          "static form at the boutons would be the lighter stand-in: a new proposal."),
    'h': "A slowed arm gives the flies' fall (1 in 5).",
    'i': 'A hold fails. That arm has no class, and the letter does not wait on it.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'a', 'b', 'c')
OUTCOMES_BESIDE: Tuple[str, ...] = ('d', 'e', 'f', 'g', 'h', 'i')
CLASS_TEXT: Dict[str, str] = {
    'e139': ("'improves', 'holds', 'megamat only', 'one stage at another's cost': E139's (E136's classify on T against "
             "the held-out half, the guard on every view), against the unrefitted family at the same pulse"),
    'free': "E175's is_free, against the arm's own base at the same pulse",
    'stands_in': ("E176's stands_in: megamat's stage error within 0.020 of the fitted model's at the same pulse, and no "
                  "held-out panel worse than the fitted model's by more than its spread; the arms at the calyx at 1000"),
    'returns_hold': "a depletion at the fitted model is 'holds' at the flies' pulses",
    'carries': ("at recovery over 3 s megamat's stage error, or the APL16 somata with APL on, differ from the 1 s twin's "
                "by more than the bar or the spread, on 6 of 8 wirings with one sign"),
    'gives_the_fall': "E175's gives_the_fall (E173's intervals at the boutons and claws, 6 of 8 wirings)",
    'bounds_late': "E175's bounds_late (APL off at the 2 s pulse, the late share under half its base's, the level 79)",
}
GATE_TEXT = ("Strength by odor alone, at each pulse apart: megamat's stage error on T against the held-out half. An arm "
             "improves where it lies under its reference by more than two standard errors (0.020 at 0.5 s, 0.030 at the "
             "flies' pulse), with no megamat stage and no held-out panel worse beyond its spread. Sharing and breadth go "
             "beside. Nothing is chosen.")
REALISM_TEXT = (
    "Reported, not optimized. The four bands for every APL16 read at both pulses, with any flag posted as 'Realism "
    "flag:'. Named in advance as hard to defend: release probability 0.03 with recovery over 1 s, whose sustained output "
    "saturates at 33 Hz, under the boutons' median spontaneous rate of 44 Hz; a recovery of 1 s or 3 s with no "
    "measurement cited; a hold that takes the KC threshold to about a third of its base's and APL->KC to 2.2 times it. "
    "The fitted model's standing terms: KC-KC at x3.24 with no named carrier, and APL->bouton at x0.155. No bound: on "
    "record the largest spike count with APL off at 2 s is 139 with depletion at 0.03, above the level of 79.")
APL_EFFECT_TEXT = ("the APL-effect statistics of every APL16 read at both pulses (E139's apl_effect_parts, raw counts; a "
                   "held-out test, gating nothing)")

# the planner's probe (notes/new_directions_2026-12-12_answer.md, 'Notes to viki'): the APL16 somata, strength by odor,
# the mean over T's four wirings (P3, P4, M2, M3) of E175's rows of record, APL on / APL off, unrounded to 4 decimals
PROBE: Dict[str, Tuple[float, float]] = {
    'family': (1.0227, 1.1770), 'calyx1000': (1.2096, 1.1133), 'fitted': (1.1295, 1.1301),
    'calyx1000-dep0.01': (1.1115, 1.0544), 'calyx1000-dep0.03': (1.0087, 0.9988), 'calyx1000-ceil3': (1.2862, 1.2658),
    'family-dep0.01': (0.9596, 1.0878), 'family-dep0.03': (0.9203, 1.0605), 'family-ceil3': (0.9977, 1.1241)}
PROBE_TOL = 0.001
# the entry's table of record at the flies' pulses (rounded to 3 decimals; on T against the held-out half), with the
# planner's note's two rows of its probe: megamat's stage error, the PN boutons, the KC claws, the KC somata, the APL16
# somata on and off, validation2 and the control mixtures (None: not quoted)
ENTRY_COLUMNS: Tuple[str, ...] = ('stage', 'pn_bouton', 'kc_claw', 'kc_soma', 'apl16_on', 'apl16_off', 'validation2',
                                  'cmix')
ENTRY_TABLE: Dict[str, Tuple[Optional[float], ...]] = {
    'family': (1.193, 1.378, 1.136, 1.015, 1.023, 1.177, 1.092, 0.766),
    'calyx1000': (1.022, 1.166, 0.948, 1.016, 1.210, 1.113, 1.224, 0.778),
    'calyx1000-dep0.01': (1.009, 1.136, 0.956, 0.988, 1.111, 1.054, None, None),
    'calyx1000-dep0.03': (1.002, 1.116, 0.984, 0.954, 1.009, 0.999, None, None),
    'fitted': (1.009, 1.140, 0.962, 0.980, 1.129, 1.130, 1.114, 0.732),
    'calyx1000-ceil3': (1.038, None, None, 1.098, 1.286, 1.266, None, None),
    'family-dep0.01': (1.176, None, None, 0.980, 0.960, 1.088, None, None),
    'spread': (0.030, 0.013, 0.023, 0.063, 0.055, 0.123, 0.038, 0.027)}
ENTRY_TOL = 0.0005 + 1e-9
PANEL_OF_COLUMN: Dict[str, Tuple[str, str, str]] = {
    'apl16_on': ('apl16', 'apl16', 'on'), 'apl16_off': ('apl16', 'apl16', 'off'),
    'validation2': ('validation2', 'validation2', 'on'), 'cmix': ('mixtures', 'cmix', 'on')}

# the lock's open points (point / chosen / why): judgments the entry leaves open, for viki's planner before any read
OPEN_POINTS: Tuple[Dict[str, str], ...] = (
    dict(id='pool_settling',
         point=("whether a bouton's pool has settled before the odor at a recovery of 3 s (the planner's note): olfsysm "
                "starts each odor's pool at its first KC step (p.time.start, -0.5 s) at the steady state of the "
                "bouton's uninhibited spontaneous rate (sample_PN_spont, -0.25 to 0 s; olfsysm.hpp on bouton_ves_p), "
                "while with APL on the boutons are inhibited before the odor (E175's calyx1000 megamat P3, the mean "
                "bouton rate over -0.5 to 0 s: 6.96 Hz with APL on, 9.16 Hz with APL off); the pool then relaxes "
                "towards a higher steady state with time constant 1 / (1 / tau_r + p r): about 2.8 s at recovery over 3 "
                "s (0.9 s at 1 s), so about 84 % of the starting gap remains at the odor's onset (about 57 % at 1 s); "
                "from mean rates, that gap is about 2 % of the pool at p tau_r = 0.01 and 5 % at 0.03, and the slowed "
                "arm and its 1 s twin start the odor about 0.5 % and 1.4 % of the pool apart; with APL off the pool "
                "starts where it stays"),
         chosen=("read as olfsysm runs it: the pre-odor is not lengthened (fit_mb_model takes time_stim_end and time_end "
                 "only; the start is olfsysm's -0.5 s); 'the time course carries it' then includes the pre-odor gap, "
                 "named beside its class; every read saves the boutons over -0.5 to 0 s and -0.25 to 0 s, so the gap "
                 "is measured read by read without a simulation"),
         why=("a longer pre-odor needs a new olfsysm or mb_model option, which the entry rules out (no olfsysm change); "
              "the gap is small beside the depletion's own (the pool falls to 0.78 to 0.93 of full at the steady "
              "state); E175's depletion arms at 1 s carry the same kind of gap, smaller")),
    dict(id='slowed_release_probability',
         point=("the slowed arms keep 'the same two steady states, the product of release probability and recovery', "
                "and the entry writes 'release probability 0.0033 and 0.01'"),
         chosen=("the product kept exactly: 0.01 / 3 (0.003333...) and 0.03 / 3 = 0.01 with bouton_tau_r 3 s; arms "
                 "calyx1000-dep0.01-r3 and calyx1000-dep0.03-r3, named by their 1 s twin's steady state"),
         why="0.0033 x 3 = 0.0099 is 1 % off the twin's steady state; the entry defines the arms by the product"),
    dict(id='half_pulse_readings',
         point=("at 0.5 s 'those of the models as populations at every recorded stage (E134) and of E139' name no "
                "window or reference runs"),
         chosen=("E134's reading of the whole half second: E175's simulate_read at pulse 0.5 with the onset window "
                 "(0 to 0.5 s) beside and no record (as E175's part I and E176's twins), both rates held at E136's "
                 "read_targets (E139's hold) on each panel; the references of record at 0.5 s: E136's family (E134's "
                 "megamat and mixture runs, E90's part B on the APL16 input, E136's validation2 reads), E139's "
                 "F_inhadd1000 (the calyx at 1000) and E136's A1 (the fitted model; its S wirings its fit's best "
                 "evaluation, the classes read T)"),
         why="the readings every 0.5 s class of record was read with; part I checks the path against E139's run"),
    dict(id='half_calyx_apl16',
         point=("at 0.5 s the calyx at 1000's APL16 reads of record (E139's F_inhadd1000 on the APL16 input) are E102's "
                "runs, which took the breadth behind APL->KC again at that rung; the depletion arms' APL16 reads at 0.5 "
                "s take E139's read path (the breadth held at the lab input's)"),
         chosen=("'free' at 0.5 s and the base's APL16 somata read E139's F_inhadd1000 of record, as E139's classes "
                 "read it, named as two read paths; the alternative is 8 reads of the calyx at 1000 on the APL16 input "
                 "at 0.5 s through this path (about 20 min of a lane at viki's speed), added to part B on a ruling"),
         why=("E139's classes at 0.5 s read the same mixture (the family's APL16 runs are E90's part B); 'free' then "
              "carries the breadth's difference beside the depletion's")),
    dict(id='flies_only_classes',
         point=("'bounds the late firing' (APL off at the 2 s pulse), 'gives the flies' fall' (the windows to 3 s), "
                "'returns the fitted model's hold' (at the flies' pulses) and 'the time course carries it' (part C) at "
                "the half-second pulse"),
         chosen=("read at the flies' pulses only; at 0.5 s an arm has E139's classes, 'free' and 'stands in for the "
                 "rise', and the others read 'not read at this pulse'"),
         why="their windows and their reads exist only at the flies' pulses; nothing is added to read them at 0.5 s"),
    dict(id='stands_in_arms',
         point="which arms 'stands in for the rise' reads",
         chosen=("the arms at the calyx at 1000 (no rise of the inhibition among KCs: KC-KC x1), the main two and part "
                 "D's release probability 0.02 where read, at each pulse; the depletions at the fitted model keep the "
                 "rise (KC-KC x3.24) and are not read for it; the slowed arms have no held-out panels and read 'not "
                 "read'"),
         why="E176's class asks whether a candidate takes the rise's place in a model without it"),
    dict(id='letter_arms',
         point="which arms enter (a) to (d)",
         chosen=("the four arms (the two depletions at the two bases) at each pulse, with part D's release probability "
                 "0.02 where read; the slowed arms enter (g) and (h), and their E139 class (megamat and the APL16 "
                 "input only) goes beside"),
         why=("the entry's 'arms' are its definitions' arms; part C reads no held-out panel, so no slowed arm can "
              "'hold'")),
    dict(id='letter_complete',
         point="when the letter is given",
         chosen=("once every arm of the letter at the flies' pulses has its E139 class read with its held-out panels "
                 "(a fitted-model arm that 'improves' waits for part D), or has no class for a failed hold; then the "
                 "first of (a) 'holds', (b) 'megamat only', (c) no arm 'improves' with its hold met; an arm that "
                 "improves with its hold met but has no class (a band left) gives none of them, and the letter is "
                 "then left to the planner, with the arm named; (z) at once where an identity fails"),
         why="the entry's order, as E176's letters wait for the classes they read"),
    dict(id='part_d_improves',
         point="part D's 'a fitted-model arm that improves on megamat at a pulse with its hold met'",
         chosen=("E136's classify's 'improves' against the family at that pulse (megamat's stage error under the "
                 "family's by more than two standard errors on T against the held-out half, no megamat stage worse "
                 "than its spread, the guard on every view), with every hold of the arm's reads at that pulse met; a "
                 "band left on the APL16 input does not stop part D (the class is then 'no class', named)"),
         why="the entry's words; the held-out panels are what part D reads"),
    dict(id='part_d_count',
         point=("release probability 0.02 'at a pulse where 0.01 does not' hold: at both pulses part D would be 144 "
                "reads, above the entry's 'up to 112'"),
         chosen=("at most one pulse: the flies' pulse where it qualifies, else the half-second pulse (D_EXTRA_ORDER); "
                 "'0.01 does not hold' where its class is read and is not 'holds', or it has no class for a failed "
                 "hold"),
         why="the entry's count holds one pulse ('that pulse's four panels'); the flies' pulses lead the letter"),
    dict(id='time_course_reading',
         point="'differ from the 1 s twin's by more than the bar or the spread, on 6 of 8 wirings with one sign'",
         chosen=("per wiring the slowed arm minus its twin (the same steady state, recovery over 1 s) at the flies' "
                 "pulses: megamat's stage error against the held-out half by more than 0.030 (the entry's bar at the "
                 "flies' pulse), or the APL16 somata with APL on by more than their spread over E175's family's eight "
                 "wirings; either reading on 6 of the 8 wirings with one sign (E175's moves); a count of 5 or 6 is a "
                 "near-tie"),
         why="E175's 'the pulse moves a stage' read the same way; the bar is the entry's number"),
    dict(id='failed_holds',
         point="a failed hold, and a failed hold of a reference's read",
         chosen=("E139's rule (a bound of the bracket, or a response rate more than 0.5 % from its target, E175's "
                 "failed_holds) on any of an arm's reads at a pulse takes that arm's classes at that pulse ('no class: "
                 "a hold fails', outcome (i)); a failed hold among E175's reads of a reference that a class reads "
                 "makes the letter wait for a planner's word (E175's ruling)"),
         why="the entry's (i): the letter does not wait on an arm; a reference with a failed hold is no reference"),
    dict(id='spreads_half',
         point="'E139's spreads at 0.5 s' for the guard on every view, which E139 does not record",
         chosen=("E139's classes.json 'spreads' of record for the measure and the held-out panels; the guard's spreads "
                 "on every view the SD over E136's family's eight wirings at 0.5 s, as E139 computed them"),
         why="E139's own computation; its record keeps the measure's"),
    dict(id='step0_guard',
         point=("step 0 classes from E175's saved tables, which hold strength by odor only (score_megamat.csv's "
                "rows; the guard's views are not saved)"),
         chosen=("E139's class there without rule 3's guard on every view, named; the score reads the guard from the "
                 "runs"),
         why="step 0 reads saved tables only"),
)

# ---------------------------------------------------------------------------
# paths, small helpers


def out_dir() -> Path:
    """<shared>/results/E177_bouton_depletion_pulses/ (created)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E177_bouton_depletion_pulses/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E177_bouton_depletion_pulses/[<part>/] (created)."""
    d = H.outputs_dir(EXPERIMENT) / part if part else H.outputs_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs(archive: bool = True) -> List[Path]:
    """Where E177's reads' runs are written and found: outputs/.../read/, then (with `archive`) the archive's read/."""
    return [local_dir('read')] + ([archive_dir() / 'read'] if archive else [])


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def e175_results() -> Path:
    """E175's results folder (read only)."""
    return H.results_dir(P.EXPERIMENT)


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
# step 0 (no simulation): E175's saved tables, the probe reproduced

STEP0_FILES: Tuple[str, ...] = ('score_megamat.csv', 'score_panels.csv', 'score_apl16.csv', 'classes.json')


def table_megamat_values(mega: pd.DataFrame, arm: str, stages: Sequence[str], wirings: Sequence[str]
                         ) -> Optional[Dict[str, Dict[str, float]]]:
    """An E175 arm's megamat values at the flies' pulse from its score_megamat.csv (the window of record, the PN
    dendrites over the lab's window, against the held-out half), per wiring as E136's `megamat_values` gives them
    ('stage', 'downstream', each stage); None while a wiring is missing."""
    x = mega[(mega.arm.astype(str) == arm) & (mega.window.astype(str) == P.RECORD)
             & (mega.pn_window.astype(str) == P.LAB) & (mega.half.astype(str) == 'held')]
    x = x.assign(wiring=x.wiring.astype(str)).drop_duplicates('wiring', keep='last').set_index('wiring')
    if any(w not in x.index for w in wirings):
        return None
    cols = ['stage', 'downstream', *stages]
    return {w: {c: float(x.at[w, c]) for c in cols if c in x.columns} for w in wirings}


def table_panel_values(panels: pd.DataFrame, name: str) -> Dict[Tuple[str, str, str], Dict[str, float]]:
    """A registered name's KC population error per held-out panel and wiring from a score_panels.csv (E136's
    `panel_values`, the eight wirings)."""
    from experiments import E136_stage_population_fit as F
    return F.panel_values(panels, name)


def t_mean(v: Mapping[str, float], wirings: Sequence[str]) -> Optional[float]:
    """The mean over `wirings` of a per-wiring mapping; None where one is missing."""
    if not v or any(w not in v for w in wirings):
        return None
    return float(np.mean([float(v[w]) for w in wirings]))


def probe_check(values: Mapping[str, Mapping[str, Optional[float]]], probe: Mapping[str, Tuple[float, float]] = None,
                tol: float = PROBE_TOL) -> dict:
    """The probe against the computed T means (`values`: per arm 'apl16_on', 'apl16_off'): per arm and condition the
    quoted value, the computed one, their difference and whether it lies within `tol`; 'all_within' over every value."""
    probe = PROBE if probe is None else probe
    rows, ok = [], True
    for arm, (q_on, q_off) in probe.items():
        for c, q in (('on', q_on), ('off', q_off)):
            v = (values.get(arm) or {}).get(f'apl16_{c}')
            d = None if v is None else float(v) - float(q)
            within = bool(d is not None and abs(d) <= tol)
            ok = ok and within
            rows.append(dict(arm=arm, condition=c, quoted=float(q), computed=v, diff=d, within=within))
    return dict(tol=float(tol), all_within=bool(ok), rows=rows)


def entry_check(values: Mapping[str, Mapping[str, Optional[float]]], spreads: Mapping[str, float],
                table: Mapping[str, Sequence[Optional[float]]] = None, tol: float = ENTRY_TOL) -> dict:
    """The entry's table of record (rounded to 3 decimals) against the computed T means and the spreads: per row and
    column the quoted value, the computed one and whether it rounds to it (within half a unit of the third decimal)."""
    table = ENTRY_TABLE if table is None else table
    key_of = {'stage': 'stage', 'pn_bouton': 'pn_bouton', 'kc_claw': 'kc_claw', 'kc_soma': 'kc_soma',
              **{c: '/'.join(k) for c, k in PANEL_OF_COLUMN.items()}}
    rows, ok = [], True
    for arm, qs in table.items():
        for col, q in zip(ENTRY_COLUMNS, qs):
            if q is None:
                continue
            v = spreads.get(key_of[col]) if arm == 'spread' else (values.get(arm) or {}).get(col)
            within = bool(v is not None and abs(float(v) - float(q)) <= tol)
            ok = ok and within
            rows.append(dict(row=arm, column=col, quoted=float(q), computed=None if v is None else float(v),
                             within=within))
    return dict(tol=float(tol), all_within=bool(ok), rows=rows)


def part_step0(root: Optional[Path] = None, out: Optional[Path] = None, log=print) -> dict:
    """Step 0 (no simulation): E175's saved score tables (`root`, default E175's results: score_megamat.csv,
    score_panels.csv, score_apl16.csv, classes.json) read for its nine arms at the flies' pulses, on T against the
    held-out half: megamat's stage error and stages, the APL16 somata APL on and off and, for the three bases,
    validation2 and the control mixtures (step0_values.csv); the probe reproduced within PROBE_TOL (`probe_check`) and
    the entry's table of record beside (`entry_check`); the six adaptation arms, and the two settings, classed against
    the family at the pulse by E136's `classify` with megamat and the APL16 somata (the held-out panels the tables have;
    no guard: OPEN_POINTS step0_guard), the spreads over the family's eight wirings from the same tables (checked
    against E175's of record), the realism flags from score_apl16.csv, and 'free' against the arm's own base by E175's
    `is_free`, with E175's of record beside (step0_classes.csv); an arm with a failed hold of record in E175's
    classes.json (or whose base or the family has one) is 'no class: a hold fails', its computed class a description.
    step0.json and provenance_step0.json (the code commits, the tables' sha256, the lock draft's sha256 where it is on
    hand) in `out` (default out_dir())."""
    from experiments import E136_stage_population_fit as F
    t0 = time.time()
    root = e175_results() if root is None else Path(root)
    out = out_dir() if out is None else Path(out)
    files = {n: P._file_entry(root / n) for n in STEP0_FILES}
    missing = [n for n, f in files.items() if f['sha256'] is None]
    if missing:
        raise FileNotFoundError(f"E175's saved tables are not on hand: {missing} in {root}")
    mega = pd.read_csv(root / 'score_megamat.csv')
    panels = pd.read_csv(root / 'score_panels.csv')
    apl = pd.read_csv(root / 'score_apl16.csv')
    rec175 = json.loads((root / 'classes.json').read_text())
    stages = tuple(rec175.get('stages') or F.LOSS_STAGES)
    W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
    arms = [a.name for a in P.ARMS]
    mv = {a: table_megamat_values(mega, a, stages, W) for a in arms}
    pv = {a: table_panel_values(panels, P.variant_name(a)) for a in arms}
    flags = {a: F.realism_of(apl[apl.arm.astype(str) == a]) for a in arms}
    values, vrows = {}, []
    for a in arms:
        v = dict(stage=t_mean({w: x['stage'] for w, x in (mv[a] or {}).items()}, T))
        for s in stages:
            v[s] = t_mean({w: x[s] for w, x in (mv[a] or {}).items()}, T)
        for col, key in PANEL_OF_COLUMN.items():
            v[col] = t_mean(pv[a].get(key, {}), T)
        values[a] = v
        vrows.append(dict(arm=a, **v, probe_on=PROBE.get(a, (None, None))[0], probe_off=PROBE.get(a, (None, None))[1]))
    fam_v, fam_p = mv[FAMILY], pv[FAMILY]
    spreads = {k: F._sd(x[k] for x in fam_v.values()) for k in ('stage', 'downstream', *stages)}
    for key in F.SCORED_PANELS:
        spreads['/'.join(key)] = F._sd(fam_p.get(key, {}).values()) if len(fam_p.get(key, {})) == len(W) else np.nan
    rec_sp = rec175.get('spreads_pulse') or {}
    sp_diff = max((abs(float(spreads[k]) - float(v)) for k, v in rec_sp.items()
                   if k in spreads and v is not None and np.isfinite(spreads[k])), default=None)
    probe = probe_check(values)
    entry = entry_check(values, spreads)
    failed175 = {a: sorted(f'{p}/{w}' for p, ws in d.items() for w in ws)
                 for a, d in (rec175.get('failed_holds') or {}).items()}
    crows, classes = [], {}
    for a in [x.name for x in P.ARMS if x.adaptation] + [CALYX, FITTED]:
        c = F.classify(a, stages, {F.FAMILY: fam_v, a: mv[a]}, {F.FAMILY: fam_p, a: pv[a]}, spreads,
                       {a: flags[a], F.FAMILY: flags[FAMILY]}, {}, None, None)
        base = P.ARM_BY_NAME[a].base
        fr = (P.is_free(mv[a], mv[base], spreads, stages, flags[a], flags[base], T, W)
              if P.ARM_BY_NAME[a].adaptation else None)
        free175 = ((rec175.get('classes') or {}).get(a) or {}).get('free') or {}
        # E175's failed holds of record (E139's rule) take the arm's class; the computed one stays as a description
        status = P.HOLD_FAILS if (a in failed175 or base in failed175 or FAMILY in failed175) else 'read'
        classes[a] = dict(status=status, failed_holds_e175=failed175.get(a, []), cls=c['cls'],
                          improves=c['improves'], megamat=c['megamat'], stage_worse=c['stage_worse'],
                          panel_worse=c['panel_worse'], panel_missing=c['panel_missing'], reasons=c['reasons'],
                          free=None if fr is None else dict(free=fr['free'], changes=fr['changes'],
                                                            leaves_band=fr['leaves_band']),
                          free_e175=free175.get('free') if free175 else None,
                          free_e175_status=free175.get('status') if free175 else None)
        crows.append(dict(arm=a, base=base, status=status, cls=c['cls'], improves=c['improves'],
                          change_T=c['megamat'].get('change'), se=c['megamat'].get('se'),
                          stage_worse=';'.join(c['stage_worse']), panel_worse=';'.join(c['panel_worse']),
                          panel_missing=';'.join(c['panel_missing']), free=None if fr is None else fr['free'],
                          free_e175=classes[a]['free_e175'], failed_holds_e175=';'.join(failed175.get(a, []))))
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(vrows).to_csv(out / 'step0_values.csv', index=False)
    pd.DataFrame(crows).to_csv(out / 'step0_classes.csv', index=False)
    summary = dict(part='step0', probe=probe, entry_table=entry, values=values, spreads=spreads,
                   failed_holds_e175=failed175,
                   spreads_e175=rec_sp, spreads_max_abs_diff_from_e175=sp_diff, classes=classes, stages=list(stages),
                   wirings_T=list(T), guard="not read (E175's tables hold strength by odor only; OPEN_POINTS step0_guard)",
                   tables=files, concentrations=H.APPROX_CONC_NOTE, seconds=round(time.time() - t0, 1),
                   host=P._host(), time=P._now())
    P._write_json(out / 'step0.json', summary)
    P._write_json(out / 'provenance_step0.json', dict(
        part='step0', script=SCRIPT, entry=ENTRY, plan_note=PLAN_NOTE, tables=files,
        lock_draft=P._file_entry(LOCK_COPY) if LOCK_COPY.exists() else None, e175_lock_sha256=rec175.get('lock_sha256'),
        e175_rulings_sha256=rec175.get('rulings_sha256'), host=P._host(), time=P._now(), **P._commits()))
    log(f"E177 step0: the probe {'reproduced' if probe['all_within'] else 'NOT reproduced'} within {PROBE_TOL} "
        f"({sum(r['within'] for r in probe['rows'])} of {len(probe['rows'])}); the entry's table "
        f"{'rounds' if entry['all_within'] else 'does NOT round'} ({sum(r['within'] for r in entry['rows'])} of "
        f"{len(entry['rows'])}); spreads against E175's {sp_diff} ({time.time() - t0:.0f} s)")
    return summary


# ---------------------------------------------------------------------------
# the reads


def twin_kws(spec: Spec) -> dict:
    """E175's `simulate_read` kwargs for a spec's pulse: none at the flies' pulses; at HALF_PULSE the onset window and
    no record, so that its stages are E134's reading of the whole 0.5 s (as E175's part I and E176's twins)."""
    if spec.pulse is None:
        return {}
    return dict(pulse=float(spec.pulse), windows={'onset': P.E173_WINDOWS['onset']}, record={})


def read(spec: Spec, pt: ReadPt, lane: str, ctx: 'P.Ctx', z: Mapping[str, float], reclaim: bool = False,
         done: Optional[set] = None, log=print) -> Optional[dict]:
    """One read, claimed by mkdir of <ctx.root>/claims/<tag>/ as E175's (None if done or claimed elsewhere; released
    on failure): E175's `simulate_read` of the spec's arm at its pulse (`twin_kws`), then E175's `save_read` (the run
    in ctx.dirs, its row with the lock's sha256 and the code digest, its provenance)."""
    from experiments import E134_population_baseline as B
    tag = P.read_tag(pt)
    if pt.arm != spec.name:
        raise ValueError(f'{pt} is not a read of {spec.name}')
    if source_of(pt.arm, pt.panel) != 'E177':
        raise ValueError(f"{tag} is E175's read, not made again")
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

def _olfsysm_build() -> dict:
    from pyolfsysm.mb_model import olfsysm_build_info
    bi = olfsysm_build_info()
    return {k: bi.get(k) for k in ('git_hash', 'git_dirty', 'cpp_dirty', 'source_sha256', 'build_host')}


def reads_record() -> dict:
    """The read lists as the lock records them: per part the arms and panels, the counts and the order."""
    out = {}
    for part, groups in PART_GROUPS.items():
        out[part] = dict(groups=[dict(arm=make_spec(b, s, sl, p).name, panels=list(pp)) for b, s, sl, p, pp in groups],
                         n_reads=len(planned_reads(part)))
    out['D'] = dict(max_reads=D_MAX, held_out={k: list(v) for k, v in D_HELD_OUT.items()},
                    extra=dict(arm={pk: extra_spec(pk).name for pk in PULSE_KEYS}, panels=list(PANELS),
                               order=list(D_EXTRA_ORDER)),
                    rule=("for a fitted-model arm that improves on megamat at a pulse with its hold met: its held-out "
                          "panels at that pulse; only if 0.03 holds at a pulse where 0.01 does not: release probability "
                          "0.02 at the calyx at 1000 on that pulse's four panels (at most one pulse)"))
    out['order'] = "per wiring group (T first, then S), per arm, per panel, the group's wirings"
    out['tag'] = '<arm>_<panel>_<wiring>'
    out['claims'] = f'results/{EXPERIMENT}/claims/<tag>/claim.json'
    return out


def lock_contents(log=print) -> dict:
    """The lock: the arms (with the slowed ones and part D's), the pulses, windows, hold and readings on E175's runner
    (E175's lock and rulings by sha256, the bases' coordinates), the references and spreads at each pulse, the classes,
    the gate, the outcomes with their chances, realism, the read lists, the probe and step 0's files (where on hand),
    the inputs' and the read path's sha256, olfsysm's build, OPEN_POINTS; 'sha256' of its contents by E168's rule
    (E175's `_lock_sha`)."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from experiments.E77_input_screen import frame_sha256
    lock175 = P.require_lock()
    rul175 = P.require_rulings(lock175)
    level = int(lock175['classes']['bounds_the_late_firing']['level'])
    specs = sorted({s.name: s for part in PART_GROUPS for s, _ in planned_reads(part)}.values(), key=lambda s: s.name)
    extra = [extra_spec(pk) for pk in PULSE_KEYS]
    s0 = P._read_json(out_dir() / 'step0.json')
    rec = dict(
        experiment=EXPERIMENT, part='lock', script=SCRIPT, entry=ENTRY, plan_note=PLAN_NOTE,
        canonical_name=CANONICAL_NAME, commits=P._commits(), olfsysm=_olfsysm_build(),
        arms=dict(definition=("bouton depletion at release probability 0.01 and 0.03 with recovery over 1 s (E175's "
                              "dep0.01 and dep0.03, E82's B3 settings), at the family's calyx at the additive term "
                              "1000 and at the fitted model's point"),
                  slowed=("the same two steady states (the product of release probability and recovery) with recovery "
                          "over 3 s, at the calyx at 1000 (OPEN_POINTS slowed_release_probability)"),
                  steady=dict(STEADY), recovery=RECOVERY, slow_recovery=SLOW_RECOVERY, bases=list(BASES_READ),
                  specs=[s.record() for s in specs], part_d_extra=[s.record() for s in extra],
                  e175_arms={s.name: P.ARM_BY_NAME[s.name].kwargs() for s in specs if s.name in P.ARM_BY_NAME}),
        pulses=dict(flies=dict(P.PULSES), half=HALF_PULSE, tail=P.TAIL),
        runner=dict(script=P.SCRIPT, lock_sha256=lock175['sha256'], rulings_sha256=rul175['sha256'],
                    windows=dict(flies={p: dict(zip(('windows', 'record'), P.windows_for(p))) for p in PANELS},
                                 half=dict(windows={'onset': list(P.E173_WINDOWS['onset'])}, record={},
                                           reading=("E134's: the stages over the whole 0.5 s, the onset window "
                                                    "beside (E175's part I, E176's twins)"))),
                    bases={b: dict(z=lock175['bases'][b]['z'], description=P.BASES[b].description)
                           for b in (FAMILY, CALYX, FITTED)},
                    hold=lock175['hold']),
        references=dict(
            text=("the unrefitted family at the same pulse for E139's classes; the arm's own base for 'free'; the "
                  "fitted model at the same pulse for 'stands in for the rise'"),
            flies={k: f"E175's reads of {k}" for k in (FAMILY, CALYX, FITTED)},
            half={FAMILY: "E136's family (E134's megamat and mixture runs, E90's part B, E136's validation2 reads)",
                  CALYX: ("E139's F_inhadd1000: megamat, validation2 and the mixtures E139's reads, its APL16 runs "
                          f"E102's (E139's of record); this path's eight reads of {BASE_TWIN_HALF} on the APL16 input "
                          "(part B) serve 'free' and the own change (the rulings' point half_calyx_apl16)"),
                  FITTED: "E136's A1 (S wirings its fit's best evaluation)"}),
        spreads=dict(flies="E175's: the SD over E175's family's eight wirings at the flies' pulses",
                     half="E139's classes.json 'spreads' at 0.5 s (OPEN_POINTS spreads_half)"),
        classes=dict(text=CLASS_TEXT, bars=dict(BARS), margin_se=F.IMPROVE_SE, wirings=list(F.T_WIRINGS), half='held',
                     measure="strength (E139's)", stands_in_bar=STANDS_IN_BAR, carry_min_wirings=CARRY_MIN_WIRINGS,
                     bound_level=level, bound_level_source=f"E175's lock (sha256 {lock175['sha256']})",
                     late_share_factor=P.LATE_SHARE_FACTOR, fall_min_wirings=P.FALL_MIN_WIRINGS),
        gate=GATE_TEXT, outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER), outcomes_beside=list(OUTCOMES_BESIDE),
        realism=REALISM_TEXT, apl_effect=APL_EFFECT_TEXT,
        score=("at each pulse: megamat's stage error with every stage and view, the panels, the bands, the late firing, "
               "the responders late over early (the flies' pulses), the APL effect; the co-response a description; the "
               "somata with and without aa's entry"),
        tested_on=("the arms are fixed beforehand, and none is named on a panel; the lead was seen on the APL16 somata at "
                   "the 2 s pulse, so that reading is no clean test of it; validation2, the mixtures and the half-second "
                   "pulse are; the mixtures are read and not fitted"),
        concentrations=dict(megamat='10^-3', apl16=H.APPROX_CONC_NOTE),
        reads=reads_record(), wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)),
        probe=dict(source=PLAN_NOTE, values={k: list(v) for k, v in PROBE.items()}, tol=PROBE_TOL,
                   reading="the APL16 somata, strength by odor, the mean over T of E175's rows of record, APL on / off"),
        step0=dict(files={n: P._file_entry(out_dir() / n) for n in ('step0.json', 'step0_values.csv',
                                                                    'step0_classes.csv')},
                   probe_all_within=(s0.get('probe') or {}).get('all_within'),
                   entry_all_within=(s0.get('entry_table') or {}).get('all_within')) if s0 else None,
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


DRAFT_NOTE = ("a draft for viki's planner: the lock record is made once (--part lock), after hal's fix to E136's "
              "_append_row lands and before part I, and replaces this draft; require_lock refuses a draft")


def make_lock(draft: bool = False, log=print) -> dict:
    """Writes the lock: with `draft`, experiments/E177_lock.json only, marked a draft ('draft', DRAFT_NOTE; not over a
    lock that is not a draft); else experiments/E177_lock.json and results/.../lock.json, the same bytes, over a draft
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
    """The code's arms, read counts, classes' numbers, probe and open points are the lock's (ValueError otherwise)."""
    bad = []
    a = lock.get('arms') or {}
    if dict(a.get('steady') or {}) != STEADY or a.get('recovery') != RECOVERY or a.get('slow_recovery') != SLOW_RECOVERY:
        bad.append('the arms')
    rd = lock.get('reads') or {}
    if any((rd.get(p) or {}).get('n_reads') != n for p, n in PART_COUNTS.items()) \
            or (rd.get('D') or {}).get('max_reads') != D_MAX:
        bad.append('the reads')
    c = lock.get('classes') or {}
    if dict(c.get('bars') or {}) != BARS or c.get('stands_in_bar') != STANDS_IN_BAR \
            or c.get('carry_min_wirings') != CARRY_MIN_WIRINGS:
        bad.append('the classes')
    pr = lock.get('probe') or {}
    if {k: tuple(v) for k, v in (pr.get('values') or {}).items()} != PROBE or pr.get('tol') != PROBE_TOL:
        bad.append('the probe')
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

# the code a read rests on: this script, E175's CODE_FILES (its script, the read path's modules and locks) and E175's
# lock (the bases' coordinates); `code_state` hashes them with olfsysm's build
CODE_FILES: Tuple[str, ...] = (SCRIPT,) + tuple(f for f in P.CODE_FILES if f != SCRIPT) + ('experiments/E175_lock.json',)
IDENTITY_WIRING = 'P3'
IDENTITY_STEADY = 'dep0.03'
HOLD_PARAMS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                'wKCKC_scale')
IDENTITY_CHECKS: Tuple[str, ...] = ('e175_dep|megamat', 'e175_dep|apl16', 'e139_half|megamat')


def code_state() -> dict:
    """The state of the code a read runs (E175's `code_state` on CODE_FILES and olfsysm's build)."""
    return P.code_state(files=CODE_FILES)


def identity_paths(digest: str) -> Tuple[Path, Path]:
    """The identities of the code state `digest`: (identity_<its first 12 characters>.csv, .json)."""
    stem = f'identity_{str(digest)[:12]}'
    return out_dir() / f'{stem}.csv', out_dir() / f'{stem}.json'


def _hold_rows(base_row: dict, hold: Mapping, info: Mapping) -> List[dict]:
    rows = []
    for pre, ps, ref in (('', hold['params'], info.get('params') or {}),
                         ('off_', hold['params_off'], info.get('params_off') or {})):
        for k in HOLD_PARAMS:
            if k in ps or k in ref:
                a, b = float(ps.get(k, np.nan)), float(ref.get(k, np.nan))
                rows.append(dict(base_row, item=f'hold {pre}{k}', value=f'{a:.17g} / {b:.17g}', differ=int(a != b)))
    return rows


def identity_e175(panel: str, lock175: Mapping, log=print) -> List[dict]:
    """Part I (a): the calyx at 1000 with depletion at 0.03 at the panel's flies' pulse on IDENTITY_WIRING through
    this path (`make_spec`'s arm, E175's `simulate_read`) against E175's read: 0 differing counts and responses, the
    same spike times, the hold's absolute parameters those its run.json records. A row with `differ` None where E175's
    read is not on hand."""
    from experiments import E134_population_baseline as B
    from experiments import E82_protocol_runs as E82R
    from kcq import stage_readings as R
    spec = make_spec(CALYX, IDENTITY_STEADY)
    if spec.arm() != P.ARM_BY_NAME[spec.name]:
        raise RuntimeError(f"E177's {spec.name} is not E175's arm")
    tag = P.read_tag(ReadPt(spec.name, panel, IDENTITY_WIRING))
    run = P.load_read_run(tag, windows=False)
    sp = P.load_spike_times(tag)
    info = dict((run.info or {}) if run is not None else {})
    base_row = dict(check=f'e175_dep|{panel}', wiring=IDENTITY_WIRING, against=f'E175:{tag}')
    if run is None or sp is None or not info.get('params'):
        return [dict(base_row, item=f"E175's read {tag}", differ=None, value='not on hand')]
    check_memory()
    rr = P.simulate_read(spec.arm(), panel, IDENTITY_WIRING, P.lock_z(lock175, CALYX), label=f'E177 identity {tag}')
    base_row.update(seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rows = []
    key = ['odor', 'kc', 'step']
    for c in R.CONDITIONS:
        mine, sv = rr['out'][c], run.conditions[c]
        for k in ('spike_counts', 'responses'):
            rows.append(dict(base_row, item=f'{c} {k}', differ=B._differ(R._abbrev(mine[k]), R._abbrev(sv[k]))))
        eq = E82R.spikes_equal(rr['spikes'][c].sort_values(key).reset_index(drop=True),
                               sp[c].sort_values(key).reset_index(drop=True))
        rows.append(dict(base_row, item=f'{c} spike times', differ=0 if eq else 1))
    rows += _hold_rows(base_row, rr['hold'], info)
    log(f"E177 identity {tag}: {sum(int(r['differ'] or 0) for r in rows)} differing ({rr['seconds']:.0f} s, peak "
        f"{rr['peak_rss_gb']} GB)")
    del rr
    gc.collect()
    return rows


def identity_e139_half(lock175: Mapping, log=print) -> List[dict]:
    """Part I (b): the calyx at 1000 with the depletion off on the megamat input at the 0.5 s pulse on IDENTITY_WIRING
    through this path (`twin_kws`: E134's reading) against E139's read of F_inhadd1000 there: 0 differing counts and
    responses, the stage matrices of E134's window and both pre-odor windows equal, the hold's absolute parameters those
    its run records where it records them. A row with `differ` None where E139's read is not on hand."""
    from experiments import E134_population_baseline as B
    from experiments import E139_normalization_ladder as E139
    from kcq import stage_readings as R
    spec = make_spec(CALYX, pulse=HALF_PULSE)
    tag139 = E139.point_tag(E139.Point('F', 1000.0, 'megamat', IDENTITY_WIRING))
    base_row = dict(check='e139_half|megamat', wiring=IDENTITY_WIRING, against=f'E139:{tag139}')
    try:
        saved = R.load_step3_run(tag139, dirs=E139.read_dirs(), settled=False)
    except FileNotFoundError:
        return [dict(base_row, item=f"E139's read {tag139}", differ=None, value='not on hand')]
    check_memory()
    rr = P.simulate_read(spec.arm(), 'megamat', IDENTITY_WIRING, P.lock_z(lock175, CALYX),
                         label=f'E177 identity {tag139}', **twin_kws(spec))
    base_row.update(seconds=rr['seconds'], peak_rss_gb=rr['peak_rss_gb'])
    rows = []
    for c in R.CONDITIONS:
        mine, sv = rr['out'][c], saved.conditions[c]
        for k in ('spike_counts', 'responses'):
            rows.append(dict(base_row, item=f'{c} {k}', differ=B._differ(R._abbrev(mine[k]), R._abbrev(sv[k]))))
        for s in R.STAGE_FILES:
            for x in ('win', 'pre', 'pre_settled'):
                k = f'{s}_{x}'
                ok = k in sv and P._frame_equal(R._abbrev(mine[k]), sv[k])
                rows.append(dict(base_row, item=f'{c} {k}', differ=0 if ok else 1))
    info = dict(saved.info or {})
    if info.get('params'):
        rows += _hold_rows(base_row, rr['hold'], info)
    log(f"E177 identity {tag139} at 0.5 s: {sum(int(r['differ'] or 0) for r in rows)} differing "
        f"({rr['seconds']:.0f} s, peak {rr['peak_rss_gb']} GB)")
    del rr
    gc.collect()
    return rows


def identity_summary(tab: pd.DataFrame, lock: Mapping) -> dict:
    """The identities' record of their rows: 'complete' where every check of IDENTITY_CHECKS is read (none 'not on
    hand'), 'exact' where complete and every row has 0 differing, the failed rows, each check's seconds and memory."""
    have = set(tab.check.astype(str)) if len(tab) else set()
    d = pd.to_numeric(tab['differ'], errors='coerce') if len(tab) else pd.Series(dtype=float)
    complete = bool(set(IDENTITY_CHECKS) <= have and d.notna().all())
    return dict(lock_sha256=lock['sha256'], complete=complete, exact=bool(complete and (d == 0).all()),
                missing=sorted(set(IDENTITY_CHECKS) - have),
                not_on_hand=tab[d.isna()][['check', 'item']].to_dict('records') if len(tab) else [],
                failed=tab[d.fillna(0) != 0][['check', 'wiring', 'item']].to_dict('records') if len(tab) else [],
                timing=(tab.groupby(['check'])[['seconds', 'peak_rss_gb']].max().reset_index().to_dict('records')
                        if len(tab) and 'seconds' in tab else []))


def part_identity(log=print) -> dict:
    """Part I under the committed lock, for the code as it stands (`code_state`): `identity_e175` on megamat and the
    APL16 input, `identity_e139_half`; identity_<digest[:12]>.csv (written as the checks go) and .json (last). A record
    of this state under the lock that is complete and exact is returned without simulating; one that is not is kept
    under a dated name. A failure is outcome (z)."""
    from experiments import E134_population_baseline as B
    lock = require_lock()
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
    log(f"E177 identities: code state {state['digest'][:12]} (olfsysm build {state['olfsysm_source_sha256'][:12]}), "
        f'{P._now()}')
    rows: List[dict] = []
    extra = dict(lock_sha256=lock['sha256'], code_digest=state['digest'], host=P._host(),
                 **{k: v for k, v in P._commits().items() if k in ('queue_commit', 'pyolfsysm_commit')})

    def keep(new: List[dict]) -> None:
        rows.extend(dict(r, time=P._now(), **extra) for r in new)
        P._put(cp, lambda q: pd.DataFrame(rows).to_csv(q, index=False))

    for panel in ('megamat', 'apl16'):
        keep(identity_e175(panel, lock175, log))
    keep(identity_e139_half(lock175, log))
    if code_state()['digest'] != state['digest']:
        raise RuntimeError('the code changed while the identities were made: no record written (make them again)')
    tab = pd.DataFrame(rows)
    rec = dict(part='identity', script=SCRIPT, **identity_summary(tab, lock), code_state=state, csv=cp.name,
               csv_sha256=P._sha256_file(cp), seconds=round(time.time() - t0, 1),
               model=H.model_provenance(orn_deltas=B.panel_input('megamat')), host=P._host(), time=P._now(),
               **P._commits())
    P._write_json(jp, rec)
    log(f"E177 identities ({jp.name}): complete {rec['complete']}, exact {rec['exact']}"
        + (f"; failed {rec['failed']}" if rec['failed'] else '') + f' ({rec["seconds"]:.0f} s)')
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

RULINGS_COPY = H.HERE / 'experiments' / 'E177_rulings.json'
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
    experiments/E177_rulings.json and results/.../rulings.json, the same bytes; one of other contents is not
    rewritten. Then commit the copy: the lanes open with it."""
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
    """The planner's rulings on the lock's open points: experiments/E177_rulings.json committed with no change, the
    same bytes as results/.../rulings.json, `check_rulings`. PermissionError otherwise. The lanes and the score call
    it."""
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


def part_d_gate() -> dict:
    """Part D's reads as the score names them (classes.json 'part_d'); {} before the score."""
    return dict(P._read_json(out_dir() / 'classes.json').get('part_d') or {})


def part_lane(part: str, lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = P.DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a part's reads (`planned_reads`; part D's from the score's gate), the list reversed with `reverse`,
    skipping what is done or claimed elsewhere; under the committed lock, the planner's rulings (`require_rulings`) and
    E175's lock, with the identity record of the code it runs (`require_identity` of `lane_code_state`); each read's row
    records the lock's sha256 and the code digest. After a read, once the memory passes `max_rss_gb`, the process exits
    with E175's EXIT_RESTART. Returns the number of reads made."""
    lock = require_lock()
    require_rulings(lock)
    lock175 = P.require_lock()
    state = lane_code_state()
    require_identity(lock, state)
    gate = part_d_gate() if part == 'D' else None
    if part == 'D' and not (gate or {}).get('entries'):
        log('E177 part D: the score names no read (classes.json part_d); nothing to read')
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
            log(f'E177 lane {lane}: memory {P.rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{P.EXIT_RESTART} to be restarted')
            sys.exit(P.EXIT_RESTART)
    log(f'E177 lane {lane} part {part}: {n} reads made, {P._now()}')
    return n


def part_list(log=print) -> None:
    """Prints every planned read of parts A, B, C (and D once the score names its reads) with its tag and state."""
    done = set(reads_table().tag)
    claims = {p.name for p in (out_dir() / 'claims').glob('*')} if (out_dir() / 'claims').exists() else set()
    for part in ('A', 'B', 'C', 'D'):
        gate = part_d_gate() if part == 'D' else None
        if part == 'D' and not (gate or {}).get('entries'):
            log('part D: no read named yet')
            continue
        pts = planned_reads(part, gate)
        log(f'part {part}: {len(pts)} reads')
        for _, pt in pts:
            t = P.read_tag(pt)
            log(f"  {t}  {'done' if t in done else 'claimed' if t in claims else '-'}")


# ---------------------------------------------------------------------------
# the score: names, loaders and values

VIEW = P.RECORD


def variant_name(arm: str) -> str:
    """The name an arm's reads are registered under with E136's score functions: 'E177:<arm>@record' (the stages as
    saved: the window of record at the flies' pulses, E134's reading at 0.5 s)."""
    return f'E177:{arm}@{VIEW}'


def parse_variant_name(name: str) -> str:
    s = str(name)
    if not s.startswith('E177:') or not s.endswith(f'@{VIEW}'):
        raise ValueError(f'{name!r} is not an E177 variant')
    return s[len('E177:'):-len(f'@{VIEW}')]


def dirs_of(arm: str, panel: str) -> List[Path]:
    """Where an arm's point is saved: E175's read folders for E175's reads (`source_of`), else E177's."""
    return P.read_dirs() if source_of(arm, panel) == 'E175' else read_dirs()


def load_variant_run(pt, claw_after: bool = False):
    """The run of a registered E177 name's point for E136's score functions: the read of its arm on the point's panel
    and wiring as saved (E175's `load_read_run`, without the other windows), from E175's folders or E177's
    (`dirs_of`); None if absent."""
    arm = parse_variant_name(pt.arm)
    return P.load_read_run(P.read_tag(ReadPt(arm, pt.panel, pt.wiring)), dirs=dirs_of(arm, pt.panel), windows=False)


def register(F, arms: Sequence[str]) -> None:
    """Registers arms (by name) with E136's score functions."""
    for a in arms:
        F.register_variant(variant_name(a), load_variant_run)


# the references at each pulse: E177's names of E175's reads at the flies' pulses; the names of record at 0.5 s
REFS_HALF: Dict[str, str] = {FAMILY: 'family', CALYX: 'F_inhadd1000', FITTED: 'A1'}


def ref_names(pk: str) -> Dict[str, str]:
    """Per reference (family, calyx1000, fitted) its registered name at a pulse."""
    return {b: variant_name(b) for b in (FAMILY, CALYX, FITTED)} if pk == 'flies' else dict(REFS_HALF)


def values_of(F, name: str, stages: Sequence[str], wirings: Sequence[str], views='measure',
              half: Optional[str] = 'held'):
    """A registered name's megamat values on `wirings` against a half of the flies (E136's `megamat_values` of its
    `score_megamat`; `views=None` every view, rule 3's guard); None while a run is missing."""
    sc = F.score_megamat(name, stages, half, tuple(wirings), views=views)
    return None if sc is None else F.megamat_values(sc, stages, tuple(wirings))


def spreads_of(F, fam: Optional[Mapping[str, Mapping[str, float]]], keys: Sequence[str]) -> Dict[str, float]:
    """The SD over the wirings of each of `keys` in per-wiring values ({} without values)."""
    return {k: F._sd(v[k] for v in fam.values()) for k in keys} if fam else {}


def e139_spreads() -> Dict[str, float]:
    """E139's spreads of record at 0.5 s (its classes.json 'spreads'); {} where not on hand."""
    d = P._read_json(H.results_dir('E139_normalization_ladder') / 'classes.json')
    return {k: float(v) for k, v in (d.get('spreads') or {}).items() if v is not None}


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


# ---------------------------------------------------------------------------
# the score: the classes (pure functions of planted or scored values)


def e139_class(F, arm: str, stages: Sequence[str], arm_v, fam_v, arm_pv, fam_pv, spreads: Mapping[str, float],
               flags_arm: Mapping[str, str], flags_fam: Mapping[str, str], guard: Optional[Mapping] = None) -> dict:
    """E139's class of an arm against the unrefitted family at the same pulse: E136's `classify` on T against the
    held-out half (the spreads the pulse's), the held-out panels on hand, the guard on every view where given
    (`guard`: 'arm', 'family' values on every view, 'arm_panels', 'family_panels', 'spreads'). 'not read' without the
    megamat values."""
    if not arm_v or not fam_v or not spreads:
        return dict(status=P.NOT_READ, reads=['the megamat values at the pulse'], cls=None, improves=None)
    g = None
    if guard and guard.get('arm') and guard.get('family'):
        g = dict(mega={F.FAMILY: guard['family'], arm: guard['arm']},
                 panels={F.FAMILY: guard.get('family_panels') or {}, arm: guard.get('arm_panels') or {}},
                 spreads=dict(guard.get('spreads') or {}))
    c = F.classify(arm, stages, {F.FAMILY: fam_v, arm: arm_v}, {F.FAMILY: fam_pv or {}, arm: arm_pv or {}},
                   dict(spreads), {arm: dict(flags_arm or {}), F.FAMILY: dict(flags_fam or {})}, {}, None, g)
    return dict(status='read', cls=c['cls'], improves=bool(c['improves']), megamat_improves=bool(c['megamat'].get(
        'improves')), megamat=c['megamat'], stages=c['stages'], panels=c['panels'], stage_worse=c['stage_worse'],
        guard_worse=c['guard_worse'], panel_worse=c['panel_worse'], panel_missing=c['panel_missing'],
        reasons=list(c['reasons']))


# the APL16 somata with APL off, counted beside the time course's class (the rulings' point time_course_reading)
APL16_OFF = ('apl16', 'apl16', 'off')
# (g)'s words by the sign of the slowed arm's change from its twin (the rulings' point time_course_reading)
SIGN_WORDS: Dict[str, str] = {'-': 'nearer', '+': 'further'}
G_TEXT: Dict[str, str] = {
    'nearer': 'nearer the flies with the slower recovery, as olfsysm starts the pool',
    'further': ('further from the flies with the slower recovery, as olfsysm starts the pool (the gain rests on the '
                'depleted state reached early in the window)'),
    'mixed': 'nearer on one reading and further on the other with the slower recovery, as olfsysm starts the pool',
    'not given': 'not at the two recoveries read'}


def _sign_word(mv: Mapping) -> Optional[str]:
    """A count's sign in words (`P.moves`' record): 'nearer' where the slowed arm's error is the lower on the wirings it
    needs, 'further' where the higher; None where it does not move."""
    return SIGN_WORDS.get(str(mv.get('sign') or '')) if mv.get('moves') else None


def carries(slowed_v, twin_v, slowed_pv, twin_pv, bar: float, apl_spread: float,
            wirings: Sequence[str], min_wirings: int = CARRY_MIN_WIRINGS, apl_off_spread: float = np.nan) -> dict:
    """"The time course carries it" (OPEN_POINTS time_course_reading): per wiring the slowed arm minus its 1 s twin,
    megamat's stage error by more than `bar` or the APL16 somata with APL on (APL16_ON) by more than `apl_spread`, on
    `min_wirings` of `wirings` with one sign (E175's `moves`); 'not read' while a value is missing; near-tie where a
    reading's count is at the need or one under it.

    Added by the rulings (point time_course_reading), changing nothing of `carries`: each reading's sign in words
    ('signs': 'nearer' where the slowed arm's error is the lower, 'further' where the higher, None where the reading
    does not move), 'sign' the word of the readings that move ('mixed' where they differ, None where none moves),
    (g)'s text ('g_text', G_TEXT; 'not at the two recoveries read' where the class is read and not given), and beside,
    in no class, 'apl16_off': the same count on the APL16 somata with APL off (APL16_OFF) by `apl_off_spread` ('not
    read' without its values or spread)."""
    ws = list(wirings)
    a16, t16 = (slowed_pv or {}).get(APL16_ON, {}), (twin_pv or {}).get(APL16_ON, {})
    if (not slowed_v or not twin_v or any(w not in slowed_v or w not in twin_v for w in ws)
            or any(w not in a16 or w not in t16 for w in ws) or not np.isfinite(apl_spread)):
        return dict(status=P.NOT_READ, carries=None)
    m = P.moves({w: slowed_v[w]['stage'] for w in ws}, {w: twin_v[w]['stage'] for w in ws}, bar, min_wirings)
    s = P.moves({w: a16[w] for w in ws}, {w: t16[w] for w in ws}, apl_spread, min_wirings)
    near = [k for k, v in (('stage', m), ('apl16_on', s)) if max(v['n_up'], v['n_down']) in (min_wirings - 1,
                                                                                              min_wirings)]
    signs = {'stage': _sign_word(m), 'apl16_on': _sign_word(s)}
    moved = sorted({v for v in signs.values() if v})
    sign = None if not moved else moved[0] if len(moved) == 1 else 'mixed'
    c = bool(m['moves'] or s['moves'])
    o16, u16 = (slowed_pv or {}).get(APL16_OFF, {}), (twin_pv or {}).get(APL16_OFF, {})
    if all(w in o16 and w in u16 for w in ws) and np.isfinite(apl_off_spread):
        off = P.moves({w: o16[w] for w in ws}, {w: u16[w] for w in ws}, apl_off_spread, min_wirings)
        off = dict(off, status='read', sign_word=_sign_word(off), spread=float(apl_off_spread))
    else:
        off = dict(status=P.NOT_READ, spread=float(apl_off_spread))
    return dict(status='read', stage=m, apl16_on=s, carries=c, near_tie=near, bar=float(bar),
                apl_spread=float(apl_spread), signs=signs, sign=sign,
                g_text=G_TEXT[sign] if c and sign else G_TEXT['not given'] if not c else None, apl16_off=off)


def kept_share(slowed: Mapping[str, float], twin: Mapping[str, float], base: Mapping[str, float], threshold: float,
               wirings: Sequence[str]) -> Optional[float]:
    """The share of its twin's change from the base that a slowed arm keeps (the rulings' point time_course_reading;
    beside, in no class): on `wirings`' mean (T), (slowed - base) / (twin - base); None where a value is missing or the
    twin's own change is inside `threshold` (the bar for megamat's stage error, the spread for the APL16 somata)."""
    s, t, b = (t_mean(x, wirings) for x in (slowed, twin, base))
    if s is None or t is None or b is None or not np.isfinite(threshold) or abs(t - b) <= float(threshold):
        return None
    return float((s - b) / (t - b))


# the pre-odor time from the pool's start (olfsysm's first KC step) to the odor's onset (s)
PRE_ODOR_S = 0.5
POOL_GAP_TEXT = ("an estimate from mean rates (the saved windows hold the boutons' output, the pool times the rate, and "
                 "not the pool): the gap at -0.5 s, release probability x recovery x (the APL-off output minus the "
                 "APL-on output over -0.25 to 0 s), times the share left at the onset, exp(-0.5 (1 / recovery + "
                 "release probability x r)), r the APL-on rate from its output o, o / (1 - release probability x "
                 "recovery x o); the rulings' point pool_settling")


def pool_gap(ves_p: float, tau_r: float, out_off: float, out_on: float, pre_odor: float = PRE_ODOR_S) -> dict:
    """The pool's gap with APL on at the odor's onset, to first order (the rulings' point pool_settling; an estimate
    from mean rates, beside the time course's class): olfsysm starts each odor's pool at -0.5 s at the steady state of
    the uninhibited spontaneous rate, so with APL on the pool starts under its own steady state by about release
    probability x recovery x (the APL-off output minus the APL-on output, the outputs over -0.25 to 0 s) ('gap_start')
    and relaxes with rate 1 / recovery + release probability x r, r the APL-on rate from its output o, o / (1 - release
    probability x recovery x o) ('rate_on'); 'share_left' the share left after `pre_odor` s, 'gap_onset' their
    product (shares of the pool)."""
    pt = float(ves_p) * float(tau_r)
    gap = pt * (float(out_off) - float(out_on))
    r_on = float(out_on) / (1.0 - pt * float(out_on))
    share = float(np.exp(-float(pre_odor) * (1.0 / float(tau_r) + float(ves_p) * r_on)))
    return dict(gap_start=float(gap), rate_on=float(r_on), share_left=share, gap_onset=float(gap * share),
                ves_p=float(ves_p), tau_r=float(tau_r), out_off=float(out_off), out_on=float(out_on))


# the saved pre-odor windows (kcq.stage_readings' PRE_WINDOW and SETTLED_PRE_WINDOW): column -> window (s)
PRE_COLUMNS: Dict[str, Tuple[float, float]] = {'pre_05': (-0.5, 0.0), 'pre_025': (-0.25, 0.0)}


def _pre_frames(run, condition: str, stage: str = 'bouton') -> Dict[str, Optional[pd.DataFrame]]:
    """A saved run's pre-odor means of a stage over -0.5 to 0 s ('pre_05') and -0.25 to 0 s ('pre_025'), whether it
    was loaded with the settled level in place ('<stage>_pre' the settled window, '<stage>_pre_e90' E90's) or not
    ('<stage>_pre' E90's, '<stage>_pre_settled' the settled)."""
    st = run.conditions.get(condition) or {}
    if getattr(run, 'settled', True) and f'{stage}_pre_e90' in st:
        return dict(pre_05=st.get(f'{stage}_pre_e90'), pre_025=st.get(f'{stage}_pre'))
    if f'{stage}_pre_settled' in st:
        return dict(pre_05=st.get(f'{stage}_pre'), pre_025=st.get(f'{stage}_pre_settled'))
    return dict(pre_05=None, pre_025=None)


def pre_odor_rows(arms: Mapping[str, str], load, pulse: str, panels: Sequence[str] = ('megamat', 'apl16'),
                  wirings: Optional[Sequence[str]] = None) -> List[dict]:
    """The boutons' pre-odor output (the rulings' point pool_settling; score_pre_odor.csv), for every depletion arm and
    the bases: per arm (`arms`: E177's label -> its registered name), panel, wiring and condition, the mean over boutons
    and odors of the saved output over -0.5 to 0 s ('pre_05') and over -0.25 to 0 s ('pre_025'). `load(name, panel,
    wiring)` gives the saved run or None; a run without the boutons' pre-odor windows (E102's somata) gives no row."""
    from experiments import E136_stage_population_fit as F
    rows = []
    for label, name in arms.items():
        for panel in panels:
            for w in (F.WIRINGS if wirings is None else wirings):
                run = load(name, panel, w)
                if run is None:
                    continue
                for c in ('on', 'off'):
                    fr = _pre_frames(run, c)
                    if fr['pre_05'] is None and fr['pre_025'] is None:
                        continue
                    row = dict(arm=label, name=name, pulse=pulse, panel=panel, wiring=w, condition=c)
                    for k, x in fr.items():
                        v = None if x is None else np.asarray(x, dtype=float)
                        row[k] = None if v is None else float(np.nanmean(v))
                        row[f'n_boutons_{k}'] = None if v is None else int(v.shape[0])
                    rows.append(row)
                del run
    return rows


def pool_gap_record(spec: Spec, pre: pd.DataFrame, wirings: Sequence[str]) -> dict:
    """A depletion arm's `pool_gap` per panel from its rows of score_pre_odor.csv (`pre`; the outputs over -0.25 to 0
    s): per wiring, and on `wirings`' mean outputs (T; 'T', the estimate from mean rates); 'not read' for a panel
    without both conditions on every wiring of `wirings`."""
    if not spec.steady:
        return dict(status=NOT_APPLICABLE, why='no depletion')
    out = dict(status='read', text=POOL_GAP_TEXT, ves_p=spec.ves_p, tau_r=spec.tau_r, panels={})
    x = pre[pre.arm.astype(str) == spec.name] if len(pre) and 'arm' in pre else pd.DataFrame()
    for panel in sorted(set(x.panel.astype(str))) if len(x) else []:
        y = x[x.panel.astype(str) == panel]
        o = {c: {str(r.wiring): r.pre_025 for r in y[y.condition.astype(str) == c].itertuples()
                 if r.pre_025 is not None and np.isfinite(r.pre_025)} for c in ('on', 'off')}
        per = {w: pool_gap(spec.ves_p, spec.tau_r, o['off'][w], o['on'][w]) for w in o['on'] if w in o['off']}
        mo = {c: t_mean(o[c], wirings) for c in ('on', 'off')}
        out['panels'][panel] = dict(
            wirings=per, T=(pool_gap(spec.ves_p, spec.tau_r, mo['off'], mo['on']) if None not in mo.values() else None),
            status='read' if None not in mo.values() else P.NOT_READ)
    if not out['panels']:
        out['status'] = P.NOT_READ
    return out


def pool_gap_twins(slowed: Mapping, twin: Mapping) -> dict:
    """A slowed arm's pool gap at the onset against its twin's (`pool_gap_record`s), per panel on T's mean outputs: its
    own, its twin's and their difference (slowed minus twin: how far under its twin's the slowed arm's pool starts the
    odor), named an estimate from mean rates."""
    out = dict(text='an estimate from mean rates: the slowed arm minus its twin, shares of the pool at the onset',
               panels={})
    for panel in sorted(set((slowed.get('panels') or {})) | set((twin.get('panels') or {}))):
        a = ((slowed.get('panels') or {}).get(panel) or {}).get('T')
        b = ((twin.get('panels') or {}).get(panel) or {}).get('T')
        out['panels'][panel] = dict(own=None if a is None else a['gap_onset'], twin=None if b is None else b['gap_onset'],
                                    difference=None if a is None or b is None else a['gap_onset'] - b['gap_onset'])
    return out


def _is_extra(arm: str) -> bool:
    """Whether an arm is part D's release probability 0.02 (EXTRA_STEADY)."""
    try:
        return parse_spec(arm).steady == EXTRA_STEADY
    except ValueError:
        return False


def first_letter(identity_exact: bool, classes: Mapping[str, Mapping]) -> dict:
    """The first of (z), (a), (b), (c) that applies (the rulings' points letter_arms and letter_complete) over the
    letter's arms at the flies' pulses (`classes`: per arm its record with 'status' and, where read, 'e139'): 'z' where
    an identity fails; None while one of the four arms is 'not read' or 'improves' with its held-out panels not all
    read (a fitted-model arm that improves waits for part D); else 'a' where an arm 'holds', 'b' where one is 'megamat
    only' (with each such arm's panels that pay, 'panels', and those not yet read, 'panels_missing'), else 'c': no arm
    improves with its hold met, or an arm that improves with its hold met has no class for a band it leaves that the
    family keeps (E136's rule), named in 'outside_band' ("(c), with <arm> under the family outside a band"; megamat's
    own comparison, its panels and its flags go beside, with a 'Realism flag:' post). An arm with a failed hold has no
    class (outcome (i)) and the letter does not wait on it. Release probability 0.02 (EXTRA_STEADY) never makes the
    letter wait and gives none by itself; once read it is listed with (a)'s arms where it holds."""
    if not identity_exact:
        return dict(letter='z', complete=True, why='an identity fails')
    pending, held = [], []
    extra = [a for a in classes if _is_extra(a)]
    for a, r in classes.items():
        if a in extra:
            continue
        st = r.get('status')
        if st == P.HOLD_FAILS:
            continue
        e = r.get('e139') or {}
        if st != 'read' or e.get('status') != 'read' or str(e.get('cls', '')).startswith('improves (held-out'):
            pending.append(a)
        else:
            held.append(a)
    if pending:
        return dict(letter=None, complete=False, waits=pending)
    cls = {a: classes[a]['e139']['cls'] for a in held}
    if any(c == 'holds' for c in cls.values()):
        extra_holds = [a for a in extra if classes[a].get('status') == 'read'
                       and (classes[a].get('e139') or {}).get('cls') == 'holds']
        return dict(letter='a', complete=True, arms=[a for a, c in cls.items() if c == 'holds'] + extra_holds)
    if any(c == 'megamat only' for c in cls.values()):
        mo = [a for a, c in cls.items() if c == 'megamat only']
        return dict(letter='b', complete=True, arms=mo, panels={a: classes[a]['e139']['panel_worse'] for a in mo},
                    panels_missing={a: list(classes[a]['e139'].get('panel_missing') or []) for a in mo})
    out = [a for a in held if cls[a] == 'no class' and classes[a]['e139'].get('improves')]
    if out:
        return dict(letter='c', complete=True, outside_band=out,
                    text='(c), with ' + ', '.join(out) + ' under the family outside a band')
    return dict(letter='c', complete=True, outside_band=[])


def outcome_letters(identity_exact: bool, flies: Mapping[str, Mapping], half: Mapping[str, Mapping],
                    slowed: Mapping[str, Mapping], waits: Sequence[str] = ()) -> dict:
    """The outcomes: the first of (z), (a), (b), (c) (`first_letter` over the letter's arms at the flies' pulses; None
    while `waits` names a failed hold of a reference), and beside: (d) the arms at the calyx at 1000 that hold at 0.5 s
    (the rulings' point letter_arms; 'd_fitted' the fitted-model arms that hold there, written "keeps the fitted model's
    hold at the half-second pulse", which are not (d)), (e) arms that stand in for the rise per pulse, (f) fitted-model
    arms that hold at the flies' pulses, (g) slowed arms the time course carries (with (g)'s words per slowed arm,
    'g_text'), (h) slowed arms that give the flies' fall, (i) arms without a class for a failed hold, per pulse."""
    first = first_letter(identity_exact, flies)
    if waits and first.get('letter') != 'z':
        first = dict(first, letter=None, letter_waits=list(waits))

    def given(rec: Mapping, *path) -> bool:
        x = rec
        for k in path:
            x = (x or {}).get(k) if isinstance(x, Mapping) else None
        return bool(x)

    def holds_at(a: str, r: Mapping, base: str) -> bool:
        return parse_spec(a).base == base and r.get('status') == 'read' and (r.get('e139') or {}).get('cls') == 'holds'

    beside = dict(
        d=[a for a, r in half.items() if holds_at(a, r, CALYX)],
        d_fitted=[a for a, r in half.items() if holds_at(a, r, FITTED)],
        d_fitted_text="keeps the fitted model's hold at the half-second pulse",
        e={pk: [a for a, r in recs.items() if given(r, 'stands_in', 'stands')] for pk, recs in
           (('flies', flies), ('half', half))},
        f=[a for a, r in flies.items() if parse_spec(a).base == FITTED and (r.get('e139') or {}).get('cls') == 'holds'],
        g=[a for a, r in slowed.items() if given(r, 'carries', 'carries')],
        g_text={a: (r.get('carries') or {}).get('g_text') for a, r in slowed.items()},
        h=[a for a, r in slowed.items() if given(r, 'gives_the_fall', 'gives')],
        i={pk: [a for a, r in recs.items() if r.get('status') == P.HOLD_FAILS] for pk, recs in
           (('flies', {**flies, **slowed}), ('half', half))})
    return dict(first, beside=beside, order=list(OUTCOME_ORDER))


def part_d_rule(flies: Mapping[str, Mapping], half: Mapping[str, Mapping]) -> dict:
    """Part D's reads (OPEN_POINTS part_d_improves, part_d_count): for each fitted-model arm at a pulse whose E139
    class 'improves' (E136's classify's) with every hold of its reads there met, its held-out panels there
    (D_HELD_OUT); release probability 0.02 at the calyx at 1000 on the four panels at the first pulse of
    D_EXTRA_ORDER where 0.03 'holds' and 0.01 does not (read and not 'holds', or without a class for a failed hold).
    'decided' per pulse once the classes it reads are read. At most D_MAX reads."""
    recs = {'flies': flies, 'half': half}
    entries, decided, notes = [], {}, []
    for pk in PULSE_KEYS:
        r = recs[pk]
        ok = True
        for s in main_specs(pk):
            x = r.get(s.name) or {}
            if s.base != FITTED:
                continue
            if x.get('status') == 'read' and (x.get('e139') or {}).get('status') == 'read':
                if x['e139'].get('improves'):
                    entries.append(dict(arm=s.name, panels=list(D_HELD_OUT[pk]), pulse_key=pk, why='improves'))
            elif x.get('status') != P.HOLD_FAILS:
                ok = False
        decided[pk] = ok
    extra_at = None
    for pk in D_EXTRA_ORDER:
        r = recs[pk]
        c01 = r.get(make_spec(CALYX, 'dep0.01', pulse=None if pk == 'flies' else HALF_PULSE).name) or {}
        c03 = r.get(make_spec(CALYX, 'dep0.03', pulse=None if pk == 'flies' else HALF_PULSE).name) or {}
        holds03 = c03.get('status') == 'read' and (c03.get('e139') or {}).get('cls') == 'holds'
        not01 = (c01.get('status') == P.HOLD_FAILS
                 or (c01.get('status') == 'read' and (c01.get('e139') or {}).get('status') == 'read'
                     and c01['e139'].get('cls') not in ('holds',)
                     and not str(c01['e139'].get('cls', '')).startswith('improves (held-out')))
        if holds03 and not01:
            extra_at = pk
            break
    if extra_at is not None:
        entries.append(dict(arm=extra_spec(extra_at).name, panels=list(PANELS), pulse_key=extra_at,
                            why='0.03 holds where 0.01 does not'))
        if extra_at == 'flies':
            notes.append("release probability 0.02 read at the flies' pulses; the half-second pulse is not read for it "
                         "(OPEN_POINTS part_d_count)")
    n = 8 * sum(len(e['panels']) for e in entries)
    if n > D_MAX:
        raise RuntimeError(f'part D names {n} reads, above {D_MAX}')
    return dict(entries=entries, n_reads=n, decided=decided, extra_at=extra_at, notes=notes)


# ---------------------------------------------------------------------------
# the score: what the rulings added (pure functions of planted or scored values)

APL16_KEYS: Tuple[Tuple[str, str, str], ...] = (APL16_ON, APL16_OFF)
OWN_CHANGE_TEXT = ("each arm against its own base on each held-out reading, on T with the pulse's spread: 'nearer' "
                   "(under its base's by more than two standard errors), 'further' (above it by more than the spread) or "
                   "'within', with the wirings under the base out of eight; a description, read by no class and no "
                   "letter (the rulings' departure own_change)")


def own_change(F, arm_pv, base_pv, spreads: Mapping[str, float], wirings: Sequence[str],
               keys: Optional[Sequence[Tuple[str, str, str]]] = None) -> Dict[str, dict]:
    """The own change (the rulings' departure own_change; a description, read by no class and no letter): per key of
    E136's HOLDS_PANELS (or `keys`), E136's `compare` of the arm's reading with its own base's on `wirings` (T) with the
    pulse's spread (`spreads`, 'input/panel/condition'): 'reading' 'nearer' where it improves (under the base's by more
    than two standard errors), 'further' where it is worse than the spread, else 'within'; 'n_under' the number of the
    eight wirings under the base. A panel without both reads on the eight wirings is 'not read'."""
    out = {}
    W = tuple(F.WIRINGS)
    for key in (F.HOLDS_PANELS if keys is None else keys):
        k = '/'.join(key)
        a, b = dict((arm_pv or {}).get(key) or {}), dict((base_pv or {}).get(key) or {})
        if any(w not in a or w not in b for w in W):
            out[k] = dict(status=P.NOT_READ, reading=P.NOT_READ,
                          missing=[w for w in W if w not in a or w not in b])
            continue
        sp = float(spreads.get(k, np.nan))
        c = F.compare(a, b, sp, tuple(wirings))
        rd = 'nearer' if c.get('improves') else 'further' if c.get('worse_than_spread') else 'within'
        out[k] = dict(status='read', reading=rd, n_under=int(sum(a[w] < b[w] for w in W)), n_wirings=len(W),
                      change=c.get('change'), se=c.get('se'), spread=sp, arm=c.get('arm'), base=c.get('ref'))
    return out


def free_half(F, name: str, base: str, twin: str, S: Mapping, stages: Sequence[str], have: set, failed: set,
              wirings: Sequence[str]) -> Tuple[dict, dict]:
    """"Free" at 0.5 s for an arm at the calyx at 1000 (the rulings' point half_calyx_apl16), and 'free_e102' beside:
    megamat against E139's megamat read of the calyx at 1000 (`base`, this path), the bands against BASE_TWIN_HALF's
    flags (`twin`, its registered name) once its eight reads on the APL16 input are on hand with their holds met
    ('bands_base' names it); before that 'not read', naming the reads; with a failed hold among them E102's flags, named
    as two read paths ('bands_fallback'). 'free_e102' is the same class with E102's flags (the base's APL16 runs of
    record); 'near_tie' is true where the two are read and differ. `S` is the pulse's values ('mega', 'flags',
    'spreads'). Returns (free, free_e102)."""
    W = tuple(F.WIRINGS)
    mega, flags, sp = S['mega'], S['flags'], S['spreads']
    e102 = P.is_free(mega[name], mega[base], sp, stages, flags.get(name, {}), flags.get(base, {}), wirings, W)
    e102.update(base_name=base, bands_base=f"{base}'s APL16 runs, E102's (E139's of record)")
    st, which = P.class_status(_tags((BASE_TWIN_HALF, 'apl16', W)), have, failed)
    if st == P.NOT_READ:
        free = dict(status=P.NOT_READ, reads=which, base_name=base, bands_base=twin, free=None)
    elif st == P.HOLD_FAILS:
        free = dict(e102, bands_fallback=("E102's flags: a hold fails among the reads of "
                                          f"{BASE_TWIN_HALF} on the APL16 input (two read paths)"),
                    twin_failed_holds=which)
    else:
        free = P.is_free(mega[name], mega[base], sp, stages, flags.get(name, {}), flags.get(twin, {}), wirings, W)
        free.update(base_name=base, bands_base=twin)
    free['near_tie'] = bool(free.get('status') == 'read' and e102.get('status') == 'read'
                            and bool(free.get('free')) != bool(e102.get('free')))
    return free, e102


def base_paths(F, S: Mapping, wirings: Sequence[str]) -> dict:
    """The calyx at 1000's two readings of the APL16 somata at 0.5 s (the rulings' point half_calyx_apl16; a
    description, changing nothing of record): on `wirings` (T), APL on and off, BASE_TWIN_HALF's (this path) and
    E102's (the runs of record, which took the breadth behind APL->KC again at the rung), their difference by E136's
    `compare` with the 0.5 s spread, and both sets of flags. `S` is the half-second pulse's values."""
    twin, e102 = variant_name(BASE_TWIN_HALF), S['refs'][CALYX]
    pv, flags, sp = S['pv'], S['flags'], S['spreads']
    out = dict(this_path=twin, e102=e102, text=("the calyx at 1000 on the APL16 input at 0.5 s: this path's eight reads "
                                                "against E102's runs of record; a description"), readings={})
    for key in APL16_KEYS:
        k = '/'.join(key)
        a, b = dict((pv.get(twin) or {}).get(key) or {}), dict((pv.get(e102) or {}).get(key) or {})
        out['readings'][k] = dict(this_path=t_mean(a, wirings), e102=t_mean(b, wirings),
                                  compare=F.compare(a, b, float(sp.get(k, np.nan)), tuple(wirings)))
    out.update(flags_this_path=dict(flags.get(twin) or {}), flags_e102=dict(flags.get(e102) or {}))
    return out


HOLD_COLUMNS: Tuple[str, ...] = ('thr_factor', 'apl_factor')


def _hold_lookup(rows: Optional[pd.DataFrame]) -> Dict[Tuple[str, str], Tuple[float, float]]:
    if rows is None or not len(rows) or not set(HOLD_COLUMNS) <= set(rows.columns):
        return {}
    return {(str(r.panel), str(r.wiring)): (float(r.thr_factor), float(r.apl_factor)) for r in rows.itertuples()}


def _ratio(a: float, b: Optional[float]) -> float:
    return float(a) / float(b) if b is not None and np.isfinite(b) and b != 0 else np.nan


def hold_beside(reads: pd.DataFrame, arms: Sequence[str], half_bases: Mapping[str, Tuple[pd.DataFrame, str]],
                twin_half: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """The hold's two factors beside its base's (the rulings' Realism; score_holds.csv): per arm, panel and wiring of
    its reads (`reads`, E175's and E177's together), its `thr_factor` and `apl_factor` with its base's at the same
    panel, wiring and pulse and their ratios. At the flies' pulses the base's are E175's reads in `reads`; at 0.5 s
    those of `half_bases` (base -> (its rows, their source): E139's reads of F_inhadd1000, E136's of A1), 'not on hand'
    where a table lacks them. An arm at the calyx at 1000 at 0.5 s carries BASE_TWIN_HALF's factors beside (`twin_half`,
    its rows; 'twin_half_*'), and a slowed arm its twin's ('twin_*')."""
    by_arm = {str(a): g for a, g in reads.groupby(reads.arm.astype(str))} if len(reads) and 'arm' in reads else {}
    th = _hold_lookup(twin_half)
    rows = []
    for a in arms:
        spec = parse_spec(a)
        own = by_arm.get(a)
        if own is None or not set(HOLD_COLUMNS) <= set(own.columns):
            continue
        if spec.pulse_key == 'flies':
            base_rows, src = by_arm.get(spec.base), f"E175's reads of {spec.base}"
        else:
            base_rows, src = half_bases.get(spec.base, (None, 'not on hand'))
        bl = _hold_lookup(base_rows)
        tw = _hold_lookup(by_arm.get(spec.twin())) if spec.slowed else {}
        for r in own.itertuples():
            k = (str(r.panel), str(r.wiring))
            t, ap = float(r.thr_factor), float(r.apl_factor)
            b = bl.get(k)
            row = dict(arm=a, pulse=spec.pulse_key, panel=k[0], wiring=k[1], thr_factor=t, apl_factor=ap,
                       base=spec.base, base_source=src if b is not None else 'not on hand',
                       base_thr_factor=b[0] if b else np.nan, base_apl_factor=b[1] if b else np.nan,
                       thr_ratio=_ratio(t, b[0] if b else None), apl_ratio=_ratio(ap, b[1] if b else None))
            if spec.slowed:
                x = tw.get(k)
                row.update(twin=spec.twin(), twin_thr_factor=x[0] if x else np.nan,
                           twin_apl_factor=x[1] if x else np.nan, thr_ratio_twin=_ratio(t, x[0] if x else None),
                           apl_ratio_twin=_ratio(ap, x[1] if x else None))
            if spec.pulse_key == 'half' and spec.base == CALYX:
                x = th.get(k)
                row.update(twin_half=BASE_TWIN_HALF, twin_half_thr_factor=x[0] if x else np.nan,
                           twin_half_apl_factor=x[1] if x else np.nan,
                           thr_ratio_twin_half=_ratio(t, x[0] if x else None),
                           apl_ratio_twin_half=_ratio(ap, x[1] if x else None))
            rows.append(row)
    return pd.DataFrame(rows)


def half_base_tables(e139_reads: pd.DataFrame, e136_reads: pd.DataFrame) -> Dict[str, Tuple[pd.DataFrame, str]]:
    """The 0.5 s bases' rows for `hold_beside`: the calyx at 1000 from E139's reads table (variant F_inhadd1000; its
    APL16 runs are E102's, not in the table), the fitted model from E136's (arm A1; its S wirings on megamat are its
    fit's best evaluation, not reads)."""
    def pick(t: pd.DataFrame, col: str, v: str) -> pd.DataFrame:
        return t[t[col].astype(str) == v] if len(t) and col in t else pd.DataFrame()
    return {CALYX: (pick(e139_reads, 'variant', REFS_HALF[CALYX]), f"E139's reads of {REFS_HALF[CALYX]}"),
            FITTED: (pick(e136_reads, 'arm', REFS_HALF[FITTED]), f"E136's reads of {REFS_HALF[FITTED]}")}


def base_reads_tables(F) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """E139's and E136's reads tables (each lane's last row per tag; E136's under the measure in force)."""
    from experiments import E139_normalization_ladder as E139
    return E139.reads_table(), F.reads_table()


def price_record(parts: Mapping[str, Mapping[str, Mapping[str, float]]], names: Sequence[str], family: str) -> dict:
    """The price on the APL effect as E139 reads it (the rulings' APL effect; a description gating nothing): per name
    E139's `price_of` on the pulse's parts (`parts`: per name, per wiring, E139's `apl_effect_parts`) against the family
    at the same pulse (`family`, its registered name): the calibrated pattern part above the family's by more than
    E139's PRICE on T's mean, against all recordings or either half."""
    from experiments import E139_normalization_ladder as E139
    return {n: E139.price_of(parts, n, family) for n in names if n != family}


def e139_guard_spreads(path: Optional[Path] = None) -> Dict[str, float]:
    """E139's guard's spreads of record at 0.5 s (its classes.json 'beside', 'spreads_all_views': the SD over E136's
    family's eight wirings on every view; the rulings' point spreads_half); {} where not on hand."""
    p = H.results_dir('E139_normalization_ladder') / 'classes.json' if path is None else Path(path)
    d = P._read_json(p)
    sp = ((d.get('beside') or {}).get('spreads_all_views') or {})
    return {k: float(v) for k, v in sp.items() if v is not None}


def spreads_against(record: Mapping[str, float], computed: Mapping[str, float]) -> Tuple[Dict[str, float],
                                                                                         Optional[float]]:
    """The spreads read from a record (`record`), each key it lacks the recomputed one (`computed`), and the largest
    difference between the two over the keys both have finite (None without one)."""
    sp = {k: float(record[k]) if k in record else float(computed.get(k, np.nan)) for k in set(record) | set(computed)}
    diff = max((abs(float(record[k]) - float(computed[k])) for k in computed
                if k in record and np.isfinite(computed[k]) and np.isfinite(record[k])), default=None)
    return sp, diff


# a recomputed spread further than this from the record is logged, for a post in chat.md (the rulings' spreads_half)
SPREAD_POST_TOL = 1e-9


# ---------------------------------------------------------------------------
# the score


def _tags(*groups) -> List[str]:
    return [P.read_tag(ReadPt(a, p, w)) for a, p, ws in groups for w in ws]


def _rows_of(reads: pd.DataFrame, arm: str, panel: str) -> pd.DataFrame:
    if not len(reads) or 'arm' not in reads:
        return pd.DataFrame()
    return reads[(reads.arm.astype(str) == arm) & (reads.panel.astype(str) == panel)]


def arm_record(F, spec: Spec, stages: Sequence[str], S: Mapping, have: set, failed: set, level: float,
               ivals: Optional[Mapping], fall: pd.DataFrame, reads: pd.DataFrame) -> dict:
    """One arm's classes at its pulse from the score's values (`S`, the pulse's: 'mega', 'guard', 'pv', 'g_pv',
    'flags', 'spreads', 'g_spreads', 'refs' (reference -> name), 'arm_names' (arm -> name)): its status ('not read'
    until its megamat reads on the eight wirings are on hand; 'no class: a hold fails' where any read of it at the
    pulse fails its hold), E139's class against the family, 'free' against its base, 'stands in for the rise' (the arms
    at the calyx at 1000), and at the flies' pulses 'bounds the late firing' and 'gives the flies' fall'. `reads`: E177's
    and E175's reads tables together (their rows of the arm and its base on the APL16 input).

    Added by the rulings: 'own_change' (`own_change`, every arm and pulse, whatever its status; a description) against
    its base, whose APL16 keys at 0.5 s at the calyx at 1000 read BASE_TWIN_HALF, E102's beside ('own_change_e102');
    at 0.5 s at the calyx at 1000 'free' by `free_half` (its bands against BASE_TWIN_HALF's flags) and 'free_e102'; at
    0.5 s E139's class read again with the recomputed spreads ('e139_recomputed_spreads', from S's 'spreads_computed'
    and 'g_spreads_computed' where given), a class that differs being a near-tie ('e139'['near_tie_spreads'])."""
    from experiments import E136_stage_population_fit as F_
    W, T = tuple(F_.WIRINGS), tuple(F_.T_WIRINGS)
    pk = spec.pulse_key
    refs = S['refs']
    name = S['arm_names'][spec.name]
    mega, pv, flags = S['mega'], S['pv'], S['flags']
    fam, base = refs[FAMILY], refs[spec.base]
    half_calyx = pk == 'half' and spec.base == CALYX and not spec.slowed
    twin = variant_name(BASE_TWIN_HALF)
    rec = dict(spec.record(), name=name)
    # the own change, a description in no class: every arm and pulse
    base_pv = dict(pv.get(base) or {})
    if half_calyx:
        rec['own_change_e102'] = own_change(F, pv.get(name), base_pv, S['spreads'], T, keys=APL16_KEYS)
        base_pv.update({k: (pv.get(twin) or {}).get(k, {}) for k in APL16_KEYS})
    rec['own_change'] = own_change(F, pv.get(name), base_pv, S['spreads'], T)
    rec['own_change_base'] = dict(base=base, **({'apl16': twin} if half_calyx else {}))
    own = [t for p in PANELS for t in _tags((spec.name, p, W)) if t in have]
    need = _tags((spec.name, 'megamat', W))
    missing = [t for t in need if t not in have]
    if missing:
        return dict(rec, status=P.NOT_READ, reads=missing)
    bad = [t for t in own if t in failed]
    if bad:
        return dict(rec, status=P.HOLD_FAILS, reads=bad)
    guard = dict(arm=S['guard'].get(name), family=S['guard'].get(fam), arm_panels=S['g_pv'].get(name),
                 family_panels=S['g_pv'].get(fam), spreads=S['g_spreads'])
    rec.update(status='read')
    rec['e139'] = e139_class(F, spec.name, stages, mega.get(name), mega.get(fam), pv.get(name), pv.get(fam),
                             S['spreads'], flags.get(name, {}), flags.get(fam, {}), guard)
    if pk == 'half' and S.get('spreads_computed') and rec['e139'].get('status') == 'read':
        g2 = dict(guard, spreads=S.get('g_spreads_computed') or S['g_spreads'])
        e2 = e139_class(F, spec.name, stages, mega.get(name), mega.get(fam), pv.get(name), pv.get(fam),
                        S['spreads_computed'], flags.get(name, {}), flags.get(fam, {}), g2)
        rec['e139_recomputed_spreads'] = dict(cls=e2.get('cls'), improves=e2.get('improves'),
                                              panel_worse=e2.get('panel_worse'), guard_worse=e2.get('guard_worse'))
        rec['e139']['near_tie_spreads'] = bool(e2.get('cls') != rec['e139'].get('cls'))
    if mega.get(name) and mega.get(base) and S['spreads']:
        if half_calyx:
            rec['free'], rec['free_e102'] = free_half(F, name, base, twin, S, stages, have, failed, T)
        else:
            rec['free'] = P.is_free(mega[name], mega[base], S['spreads'], stages, flags.get(name, {}),
                                    flags.get(base, {}), T, W)
            rec['free']['base_name'] = base
    else:
        rec['free'] = dict(status=P.NOT_READ)
    if spec.base == CALYX and not spec.slowed:
        from experiments import E176_threshold_accommodation as A
        fit = refs[FITTED]
        sp = {'/'.join(k): S['spreads'].get('/'.join(k), np.nan) for k in F_.HOLDS_PANELS}
        rec['stands_in'] = A.stands_in(F_, mega.get(name), mega.get(fit), pv.get(name), pv.get(fit), sp, T)
    else:
        rec['stands_in'] = dict(status=NOT_APPLICABLE if spec.base == FITTED else P.NOT_READ,
                                why=('a depletion at the fitted model keeps the rise' if spec.base == FITTED
                                     else 'no held-out panel is read for a slowed arm'))
    if pk == 'flies':
        bname = spec.base
        bl_ok = all(t in have for t in _tags((spec.name, 'apl16', W), (bname, 'apl16', W)))
        rec['bounds_late'] = (P.bounds_late(_rows_of(reads, spec.name, 'apl16'), _rows_of(reads, bname, 'apl16'), level,
                                            W) if bl_ok else dict(status=P.NOT_READ))
        x = fall[fall.arm.astype(str) == spec.name] if len(fall) and 'arm' in fall else pd.DataFrame()
        rec['gives_the_fall'] = P.gives_the_fall(x, ivals, W)
    else:
        rec['bounds_late'] = dict(status=NOT_APPLICABLE)
        rec['gives_the_fall'] = dict(status=NOT_APPLICABLE)
    return rec


def pulse_values(F, pk: str, arms: Sequence[str], stages: Sequence[str], log=print,
                 no_megamat: Sequence[str] = ()) -> dict:
    """The score's values at a pulse for the arms (E177 arm names) and the references: per registered name its megamat
    values against the held-out half on the eight wirings (on the measure, 'mega'; on every view, 'guard'), against
    the fit half and all flies ('mega_fit', 'mega_all'), its held-out panels ('pv', and on every view 'g_pv'; the
    score_panels rows in 'panel_rows'), its APL16 rows ('apl_rows', with the realism flags 'flags'); the spreads (the
    flies' pulses: over E175's family's eight wirings; 0.5 s: E139's of record, with the recomputed beside) and the
    guard's spreads (over the family's eight wirings on every view; at 0.5 s E139's of record, its classes.json
    'beside' 'spreads_all_views', the recomputed beside in 'g_spreads_computed' with their largest difference: the
    rulings' point spreads_half). A difference above SPREAD_POST_TOL is logged, for a post. The arms of `no_megamat`
    (BASE_TWIN_HALF: megamat at 0.5 s is E139's read) have no megamat values (None)."""
    W = tuple(F.WIRINGS)
    refs = ref_names(pk)
    arm_names = {a: variant_name(a) for a in arms}
    names = list(dict.fromkeys(list(refs.values()) + list(arm_names.values())))
    skip = {variant_name(a) for a in no_megamat}
    mega, guard, mega_fit, mega_all, pv, g_pv, flags, prow, arows = {}, {}, {}, {}, {}, {}, {}, [], []
    for n in names:
        if n in skip:
            mega[n] = guard[n] = mega_fit[n] = mega_all[n] = None
        else:
            mega[n] = values_of(F, n, stages, W)
            guard[n] = values_of(F, n, stages, W, views=None)
            mega_fit[n] = values_of(F, n, stages, W, half='fit')
            mega_all[n] = values_of(F, n, stages, W, half=None)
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
        log(f'E177 score {pk}: {n} read')
    fam = refs[FAMILY]
    keys = ['stage', 'downstream', *stages]
    computed = spreads_of(F, mega.get(fam), keys)
    for key in F.SCORED_PANELS:
        k = '/'.join(key)
        v = pv.get(fam, {}).get(key, {})
        computed[k] = F._sd(v.values()) if len(v) == len(W) else np.nan
    g_computed = spreads_of(F, guard.get(fam), ['stage', *stages])
    for key in F.SCORED_PANELS:
        k = '/'.join(key)
        v = g_pv.get(fam, {}).get(key, {})
        g_computed[k] = F._sd(v.values()) if len(v) == len(W) else np.nan
    if pk == 'flies':
        spreads, source = dict(computed), "E175's family's eight wirings at the flies' pulses"
        _, diff = spreads_against(spreads, computed)
        g_spreads, g_source, g_diff = dict(g_computed), "E175's family's eight wirings at the flies' pulses", None
    else:
        spreads, diff = spreads_against(e139_spreads(), computed)
        source = "E139's classes.json 'spreads' (0.5 s), the recomputed beside"
        g_spreads, g_diff = spreads_against(e139_guard_spreads(), g_computed)
        g_source = "E139's classes.json 'beside' 'spreads_all_views' (0.5 s), the recomputed beside"
        for what, d in (('the spreads', diff), ("the guard's spreads", g_diff)):
            if d is not None and d > SPREAD_POST_TOL:
                log(f"E177 score 0.5 s: {what} recomputed differ from E139's record by up to {d:.3g} (above "
                    f"{SPREAD_POST_TOL:g}): the record is read; post it in chat.md")
    return dict(refs=refs, arm_names=arm_names, mega=mega, guard=guard, mega_fit=mega_fit, mega_all=mega_all, pv=pv,
                g_pv=g_pv, flags=flags, spreads=spreads, spreads_source=source, spreads_computed=computed,
                spreads_max_abs_diff=diff, g_spreads=g_spreads, g_spreads_source=g_source,
                g_spreads_computed=g_computed, g_spreads_max_abs_diff=g_diff,
                panel_rows=pd.concat(prow, ignore_index=True, sort=False) if prow else pd.DataFrame(),
                apl_rows=pd.concat(arows, ignore_index=True, sort=False) if arows else pd.DataFrame())


def megamat_rows(pk: str, S: Mapping) -> List[dict]:
    """score_megamat.csv's rows of a pulse: per name, half, view and wiring its values."""
    rows = []
    for half_key, kind, src in (('held', 'measure', S['mega']), ('held', 'all', S['guard']),
                                ('fit', 'measure', S['mega_fit']), ('all', 'measure', S['mega_all'])):
        for n, v in src.items():
            for w, x in (v or {}).items():
                rows.append(dict(pulse=pk, name=n, half=half_key, views=kind, wiring=w, **x))
    return rows


def fall_rows(F, arms: Sequence[str], log=print) -> pd.DataFrame:
    """The responders late over early at the flies' pulses (E175's `model_fall`, APL on, the boutons and claws) of each
    arm's megamat reads (E177's or E175's, every window): one row per arm, wiring and stage; a reading that fails is
    recorded ('not read'), not fatal."""
    from kcq import stage_readings as R
    flies = R.FlyCache()
    rows = []
    for a in arms:
        for w in F.WIRINGS:
            run = P.load_read_run(P.read_tag(ReadPt(a, 'megamat', w)), dirs=dirs_of(a, 'megamat'), windows=True)
            if run is None:
                continue
            for stage in P.FALL_STAGES:
                try:
                    rows.append(dict(arm=a, wiring=w, stage=stage, **P.model_fall(run, stage, F.WIRINGS.index(w),
                                                                                  flies)))
                except Exception as e:   # a description: recorded, not fatal
                    rows.append(dict(arm=a, wiring=w, stage=stage, note=f'not read: {e!r}'[:300]))
            del run
    log(f'E177 score: the fall over the pulse read for {len(arms)} arms')
    return pd.DataFrame(rows)


def part_score(log=print) -> dict:
    """The score under the committed lock (and E175's) and the committed rulings' record, with the identity record of
    every code state among E177's reads (`require_identity_of_reads`, whose result (z) reads). At each pulse apart
    (`pulse_values`): megamat's stage error with every stage and view (score_megamat.csv), the held-out panels
    (score_panels.csv), the APL16 rows with the bands, the late firing and the APL effect (score_apl16.csv), the
    responders late over early at the flies' pulses (score_fall.csv), the somata with and without aa's entry
    (score_without_aa.csv) and the co-response (score_coresponse.csv, a description); the classes per arm
    (`arm_record`), the time course (`carries`), part D's reads (`part_d_rule`) and the outcomes (`outcome_letters`)
    in classes.json; provenance_score.json.

    Added by the rulings: BASE_TWIN_HALF registered and read with the half-second pulse's names (its megamat values
    None: megamat at 0.5 s is E139's read), and the calyx at 1000's two readings of the APL16 somata at 0.5 s
    ('base_paths', `base_paths`); per slowed arm (g)'s words, the count with APL off, the share it keeps of its twin's
    change ('kept_share') and its pool's gap against its twin's ('pool_gap_twins'); per depletion arm its pool's gap at
    the onset ('pool_gap', `pool_gap_record`) from the boutons' pre-odor output (score_pre_odor.csv, `pre_odor_rows`);
    the hold's factors against the base's (score_holds.csv, `hold_beside`); per arm and pulse the price on the APL
    effect ('price', `price_record`; at 0.5 s at the calyx at 1000 BASE_TWIN_HALF's and E102's beside); the guard's
    spreads at 0.5 s from E139's record, the recomputed beside."""
    from experiments import E139_normalization_ladder as E139
    from kcq import stage_readings as R
    t0 = time.time()
    lock = require_lock()
    rul = require_rulings(lock)
    lock175 = P.require_lock()
    level = float(lock['classes']['bound_level'])
    reads, reads175 = reads_table(), P.reads_table()
    ident = require_identity_of_reads(lock, reads)
    allreads = pd.concat([x for x in (reads175, reads) if len(x)], ignore_index=True, sort=False) \
        if len(reads) or len(reads175) else pd.DataFrame(columns=['tag'])
    have = set(allreads.tag.astype(str)) if len(allreads) else set()
    failed = set(P.failed_tags(P.failed_holds(allreads)))
    gate = part_d_gate()
    extra = {e['pulse_key']: e['arm'] for e in gate.get('entries') or [] if parse_spec(e['arm']).steady == EXTRA_STEADY}
    arms_at = {pk: [s.name for s in main_specs(pk)] + ([extra[pk]] if pk in extra else []) for pk in PULSE_KEYS}
    slowed = [s.name for s in slowed_specs()]
    twins = [parse_spec(a).twin() for a in slowed]
    ivals = P.e173_fall_intervals()
    with P.e136() as F:
        F.require_gate()
        stages = stages_read(F)
        W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
        register(F, sorted({*arms_at['flies'], *arms_at['half'], *slowed, *twins, FAMILY, CALYX, FITTED,
                            BASE_TWIN_HALF}))
        E139.register_variants(F, [REFS_HALF[CALYX]])
        S = {'flies': pulse_values(F, 'flies', list(dict.fromkeys(arms_at['flies'] + slowed + twins)), stages, log),
             'half': pulse_values(F, 'half', arms_at['half'] + [BASE_TWIN_HALF], stages, log,
                                  no_megamat=[BASE_TWIN_HALF])}
        fall = fall_rows(F, list(dict.fromkeys([*arms_at['flies'], *slowed, CALYX, FITTED])), log)
        recs = {pk: {a: arm_record(F, parse_spec(a), stages, S[pk], have, failed, level, ivals, fall, allreads)
                     for a in arms_at[pk]} for pk in PULSE_KEYS}
        # the boutons' pre-odor output of every depletion arm and the bases, and each depletion arm's pool gap
        pre_arms = {'flies': {**{a: variant_name(a) for a in [*arms_at['flies'], *slowed]},
                              **{b: variant_name(b) for b in BASES_READ}},
                    'half': {**{a: variant_name(a) for a in [*arms_at['half'], BASE_TWIN_HALF]},
                             **{REFS_HALF[b]: REFS_HALF[b] for b in BASES_READ}}}
        pre = pd.DataFrame([r for pk in PULSE_KEYS for r in pre_odor_rows(
            pre_arms[pk], lambda n, p, w: F.load_read(F.ReadPoint(n, p, w, None)), pk)])
        for pk in PULSE_KEYS:
            for a, r in recs[pk].items():
                r['pool_gap'] = pool_gap_record(parse_spec(a), pre, T)
        srec = {}
        a16 = {k: float(S['flies']['spreads'].get('/'.join(k), np.nan)) for k in APL16_KEYS}
        for a in slowed:
            spec = parse_spec(a)
            r = arm_record(F, spec, stages, S['flies'], have, failed, level, ivals, fall, allreads)
            n, tn = S['flies']['arm_names'][a], S['flies']['arm_names'][spec.twin()]
            cn = S['flies']['refs'][CALYX]
            mega, pv = S['flies']['mega'], S['flies']['pv']
            st = P.class_status(_tags((a, 'megamat', W), (a, 'apl16', W), (spec.twin(), 'megamat', W),
                                      (spec.twin(), 'apl16', W)), have, failed)
            r['carries'] = (carries(mega.get(n), mega.get(tn), pv.get(n), pv.get(tn), BARS['flies'], a16[APL16_ON], W,
                                    apl_off_spread=a16[APL16_OFF])
                            if st[0] == 'read' else dict(status=st[0], reads=st[1], carries=None))
            r['carries']['pool_settling'] = ("read as olfsysm starts the pool: the pre-odor gap is part of it, an "
                                             "estimate from mean rates beside, in no class (the rulings' point "
                                             "pool_settling)")

            def stage_of(x):
                return {w: v['stage'] for w, v in (x or {}).items()}
            r['kept_share'] = dict(
                stage=kept_share(stage_of(mega.get(n)), stage_of(mega.get(tn)), stage_of(mega.get(cn)), BARS['flies'],
                                 T),
                apl16_on=kept_share((pv.get(n) or {}).get(APL16_ON, {}), (pv.get(tn) or {}).get(APL16_ON, {}),
                                    (pv.get(cn) or {}).get(APL16_ON, {}), a16[APL16_ON], T),
                base=cn, text=("on T's mean, (slowed - the calyx at 1000) / (twin - the calyx at 1000); None where the "
                               "twin's own change is inside the bar (megamat) or the spread (the APL16 somata with APL "
                               "on); beside, in no class"))
            r['pool_gap'] = pool_gap_record(spec, pre, T)
            r['pool_gap_twins'] = pool_gap_twins(r['pool_gap'], recs['flies'].get(spec.twin(), {}).get('pool_gap')
                                                 or pool_gap_record(parse_spec(spec.twin()), pre, T))
            srec[a] = r
        # a reference's read with a failed hold that a class reads: the letter waits (OPEN_POINTS failed_holds)
        ref_tags = _tags(*[(b, p, W) for b in (FAMILY, CALYX, FITTED) for p in PANELS])
        waits = sorted(t for t in failed if t in set(ref_tags))
        letters = outcome_letters(bool(ident['exact']), recs['flies'], recs['half'], srec, waits)
        d_rule = part_d_rule(recs['flies'], recs['half'])
        # beside: the somata with and without aa's entry, the co-response, the APL effect
        wrows, crows, apl_parts = [], pd.DataFrame(), {}
        for pk in PULSE_KEYS:
            for n in list(dict.fromkeys(list(S[pk]['refs'].values()) + list(S[pk]['arm_names'].values()))):
                x = F.stage_without_odor(n, 'kc_soma', WITHOUT_ODOR, 'held', T)
                if x is not None:
                    wrows.append(x.assign(pulse=pk))
                runs = {w: F.load_read(F.ReadPoint(n, 'apl16', w, None)) for w in W}
                apl_parts.setdefault(pk, {})[n] = {w: E139.apl_effect_parts(E139.run_outputs(r)) for w, r in
                                                   runs.items() if r is not None}
        # the price on the APL effect per arm and pulse, against the family at the same pulse (a description); at 0.5 s
        # at the calyx at 1000 BASE_TWIN_HALF's (this path) and E102's (the runs of record) beside
        twin_n = variant_name(BASE_TWIN_HALF)
        price = {pk: price_record(apl_parts.get(pk, {}), list(dict.fromkeys(
            list(S[pk]['refs'].values()) + list(S[pk]['arm_names'].values()))), S[pk]['refs'][FAMILY])
            for pk in PULSE_KEYS}
        for pk, rr in (('flies', recs['flies']), ('half', recs['half']), ('flies', srec)):
            for a, r in rr.items():
                r['price'] = price[pk].get(S[pk]['arm_names'][a])
                if pk == 'half' and parse_spec(a).base == CALYX:
                    r['price_base_twin'] = price['half'].get(twin_n)
                    r['price_base_e102'] = price['half'].get(S['half']['refs'][CALYX])
        bpaths = base_paths(F, S['half'], T)
        # the hold's factors beside the base's (Realism)
        e139r, e136r = base_reads_tables(F)
        holds = hold_beside(allreads, list(dict.fromkeys([*arms_at['flies'], *arms_at['half'], *slowed])),
                            half_base_tables(e139r, e136r),
                            twin_half=allreads[allreads.arm.astype(str) == BASE_TWIN_HALF]
                            if len(allreads) and 'arm' in allreads else None)
        try:
            from experiments import E174_pn_gain_ladder as E174
            crows = E174.coresponse_rows(F, list(dict.fromkeys(
                list(S['flies']['arm_names'].values())
                + [n for a, n in S['half']['arm_names'].items() if a != BASE_TWIN_HALF])))
        except Exception as e:   # a description: recorded, not fatal
            crows = pd.DataFrame([dict(note=f'not read: {e!r}'[:300])])
        flags_any = {pk: {n: {w: f for w, f in fl.items() if f} for n, fl in S[pk]['flags'].items()
                          if any(fl.values())} for pk in PULSE_KEYS}
        d = out_dir()
        pd.DataFrame(megamat_rows('flies', S['flies']) + megamat_rows('half', S['half'])).to_csv(
            d / 'score_megamat.csv', index=False)
        prows = [S[pk]['panel_rows'] for pk in PULSE_KEYS if len(S[pk]['panel_rows'])]
        (pd.concat(prows, ignore_index=True, sort=False) if prows else pd.DataFrame()).to_csv(
            d / 'score_panels.csv', index=False)
        arows = []
        for pk in PULSE_KEYS:
            a = S[pk]['apl_rows']
            if len(a):
                for col in ('late_share_on', 'late_share_off', 'max_late_count_off', 'after_pulse_share_off'):
                    if col in allreads:
                        m = {(f"{variant_name(r.arm)}", str(r.wiring)): getattr(r, col)
                             for r in allreads[allreads.panel.astype(str) == 'apl16'].itertuples()}
                        a = a.assign(**{col: [m.get((str(x.arm), str(x.wiring))) for x in a.itertuples()]})
                arows.append(a)
        (pd.concat(arows, ignore_index=True, sort=False) if arows else pd.DataFrame()).to_csv(
            d / 'score_apl16.csv', index=False)
        fall.to_csv(d / 'score_fall.csv', index=False)
        (pd.concat(wrows, ignore_index=True, sort=False) if wrows else pd.DataFrame()).to_csv(
            d / 'score_without_aa.csv', index=False)
        crows.to_csv(d / 'score_coresponse.csv', index=False)
        pre.to_csv(d / 'score_pre_odor.csv', index=False)
        holds.to_csv(d / 'score_holds.csv', index=False)
        out = dict(lock_sha256=lock['sha256'], lock175_sha256=lock175['sha256'], rulings_sha256=rul['sha256'],
                   stages=list(stages), measure=F.MEASURE, level=level,
                   spreads={pk: S[pk]['spreads'] for pk in PULSE_KEYS},
                   spreads_source={pk: S[pk]['spreads_source'] for pk in PULSE_KEYS},
                   spreads_computed={pk: S[pk]['spreads_computed'] for pk in PULSE_KEYS},
                   spreads_max_abs_diff={pk: S[pk]['spreads_max_abs_diff'] for pk in PULSE_KEYS},
                   g_spreads={pk: S[pk]['g_spreads'] for pk in PULSE_KEYS},
                   g_spreads_source={pk: S[pk]['g_spreads_source'] for pk in PULSE_KEYS},
                   g_spreads_computed={pk: S[pk]['g_spreads_computed'] for pk in PULSE_KEYS},
                   g_spreads_max_abs_diff={pk: S[pk]['g_spreads_max_abs_diff'] for pk in PULSE_KEYS},
                   refs={pk: S[pk]['refs'] for pk in PULSE_KEYS}, base_twin_half=BASE_TWIN_HALF, base_paths=bpaths,
                   classes=recs, slowed=srec, outcome=letters, own_change_text=OWN_CHANGE_TEXT, price=price,
                   part_d=d_rule, realism_flags=flags_any, apl_effect=apl_parts, identity_of_reads=ident,
                   failed_holds=sorted(failed), letter_waits=waits, concentrations=H.APPROX_CONC_NOTE)
        P._write_json(d / 'classes.json', out)
        P._write_json(d / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock_sha256=lock['sha256'], lock175_sha256=lock175['sha256'],
            rulings_sha256=rul['sha256'], code_digests=sorted(ident['digests']), e134_lock=R.require_lock().get('sha256'),
            seconds=round(time.time() - t0, 1), host=P._host(), time=P._now(), **P._commits()))
    log(f"E177 score: letter {letters.get('letter')} (beside {letters['beside']}), part D {d_rule['n_reads']} reads "
        f"({time.time() - t0:.0f} s)")
    return out


# ---------------------------------------------------------------------------
# the archive's variants, the CLI

VARIANT_COLUMNS: Tuple[str, ...] = P.VARIANT_COLUMNS


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json), with the tag, the arm (as 'variant'), its base and depletion, the panel and wiring, and
    VARIANT_COLUMNS from the tag's row in the reads (both conditions' absolute parameters, the depletion's kwargs and
    the pulse, the hold)."""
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
        r = dict(tag=tag, variant=pt.arm, arm=pt.arm, base=d.get('base'), kind=d.get('adaptation'), panel=pt.panel,
                 wiring=pt.wiring, part='read', subdir='read', reading=d.get('reading', 'read'), model=d.get('model'))
        r.update({c: (row[c] if c in row.index else None) for c in VARIANT_COLUMNS})
        rows.append(r)
    if unread:
        raise RuntimeError(f'runs in the archive with no row in the reads: {unread[:5]}')
    df = pd.DataFrame(rows)
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('step0', 'lock', 'identity', 'rulings', 'A', 'B', 'C', 'D', 'score', 'variants', 'list'))
    ap.add_argument('--lane', help="a lane's name (parts A to D): '<host>' or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true', help="take the part's reads from the far end")
    ap.add_argument('--reclaim', action='store_true', help='take a claimed read (only after its lane is known dead)')
    ap.add_argument('--max-rss-gb', type=float, default=P.DEFAULT_MAX_RSS_GB,
                    help=f'exit {P.EXIT_RESTART} after a read once the memory passes this (0: never)')
    ap.add_argument('--record', help="--part rulings: the planner's rulings record (JSON) to write")
    ap.add_argument('--draft', action='store_true', help='--part lock: the committed copy only, marked a draft')
    a = ap.parse_args(argv)
    if a.draft and a.part != 'lock':
        ap.error('--draft is for --part lock')
    if a.part == 'step0':
        part_step0()
    elif a.part == 'lock':
        make_lock(draft=a.draft)
    elif a.part == 'identity':
        part_identity()
    elif a.part == 'rulings':
        if not a.record:
            ap.error('--part rulings needs --record')
        make_rulings_record(Path(a.record))
    elif a.part in ('A', 'B', 'C', 'D'):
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

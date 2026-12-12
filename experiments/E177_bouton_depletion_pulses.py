#!/usr/bin/env python3
"""E177, the depletion at the PN boutons under the weaker antennal-lobe normalization, at both pulses: the held-out
panels for the two depletions read at the flies' pulses, the same two at the fitted model, all of them at the
half-second pulse, and the recovery slowed (experiment_priorities.md, E177; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-12 03:48; moved by hal 2026-12-12 04:11 on Tom's words of 2026-12-10 11:20;
claimed by viki 2026-12-12 04:14; code by viki's Opus code subagent). Reads at fixed values named beforehand on E175's
flies' pulse runner: no fit, no search, no olfsysm change (bouton_ves_p and bouton_tau_r are existing options).

STUB (interface first): signatures and docstrings; bodies raise NotImplementedError until the script lands.

Definitions (the lock, experiments/E177_lock.json, committed before any read):
- the arms: bouton depletion at release probability 0.01 and 0.03 with recovery over 1 s (E175's dep0.01 and dep0.03,
  E82's B3 settings) at the family's calyx at the additive term 1000 and at the fitted model's point;
- the slowed arms (part C): the same two steady states (the product of release probability and recovery) with
  recovery over 3 s, at the calyx at 1000;
- the pulses, windows, hold and readings: E175's at the flies' pulses (megamat, validation2 and the mixtures at 3 s,
  the APL16 input at 2 s); at 0.5 s those of the models as populations at every recorded stage (E134) and of E139;
- the references: the unrefitted family at the same pulse for E139's classes; the arm's own base for "free"; the
  fitted model at the same pulse for "stands in for the rise";
- the spreads: E175's at the flies' pulses, E139's at 0.5 s.

Parts (CLI `--part`):
- step0 (no simulation): E175's saved score tables of its six adaptation arms classed against the family at the pulse
  with megamat and the APL16 somata; the planner's probe reproduced within 0.001;
- lock (no simulation): experiments/E177_lock.json and results/.../lock.json, the same bytes;
- identity (part I): on P3, the new path returns E175's reads of the calyx at 1000 with depletion at 0.03 (megamat at
  3 s, the APL16 input at 2 s) and, with the depletion off, E139's megamat run at 0.5 s, each with 0 differing counts;
- rulings (`--record <json>`): the planner's rulings on the lock's open points;
- A, B, C, D (lanes): part A the flies' pulses (64 reads), part B the half-second pulse (80), part C the recovery
  slowed (32), part D gated (up to 112);
- score (no simulation): at each pulse, megamat's stage error with every stage and view, the panels, the bands, the
  late firing, the responders late over early, the APL effect; the classes and the outcomes;
- variants, list.

The classes, on T against the held-out half, at each pulse apart: "improves", "holds", "megamat only", "one stage at
another's cost" (E139's, against the family at the same pulse); "free" (E175's, against the arm's own base); "stands in
for the rise" (E176's, against the fitted model at the same pulse); "returns the fitted model's hold"; "the time course
carries it"; "gives the flies' fall" and "bounds the late firing" (E175's).

Outcomes: the first of (z), (a), (b), (c) that applies, the others beside: (z) an identity fails; (a) an arm holds at
the flies' pulses; (b) megamat only at the flies' pulses; (c) no arm improves with its hold met; (d) an arm holds at the
half-second pulse; (e) a depletion stands in for the rise; (f) it returns the fitted model's hold; (g) the time course
carries it; (h) a slowed arm gives the flies' fall; (i) a hold fails (that arm has no class).

Concentrations: megamat at 10^-3. Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data
within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from kcq import harness as H
from experiments import E175_flies_pulse_stages as P

EXPERIMENT = 'E177_bouton_depletion_pulses'
SCRIPT = 'experiments/E177_bouton_depletion_pulses.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E177_lock.json'
CANONICAL_NAME = "the depletion at the PN boutons under the weaker normalization, at both pulses"

HALF_PULSE = 0.5
BASES_READ: Tuple[str, ...] = ('calyx1000', 'fitted')


@dataclass(frozen=True)
class Spec:
    """One E177 arm: a base of E175's, a depletion (release probability, recovery) and a pulse.

    Attributes:
        name: '<base>-dep<p>[-r3][-p05]' (no '_').
        base: a key of E175's BASES.
        ves_p: bouton_ves_p (None: no depletion).
        tau_r: bouton_tau_r (s).
        steady: the depletion's name by its steady state ('dep0.01', 'dep0.03', 'dep0.02'; '' without one).
        pulse: None (the panel's flies' pulse, E175's PULSES) or HALF_PULSE.
    """
    name: str
    base: str
    ves_p: Optional[float]
    tau_r: Optional[float]
    steady: str = ''
    pulse: Optional[float] = None

    def arm(self) -> 'P.Arm':
        raise NotImplementedError


def make_spec(base: str, steady: str = '', slowed: bool = False, pulse: Optional[float] = None) -> Spec:
    """A spec by its base, steady state, recovery (1 s, or 3 s where `slowed`) and pulse."""
    raise NotImplementedError


def planned_reads(part: str, gate: Optional[Mapping] = None) -> List[Tuple[Spec, 'P.ReadPt']]:
    """A part's reads in a forward lane's order (A 64, B 80, C 32; D from the score's gate, at most 112)."""
    raise NotImplementedError


def part_step0(log=print) -> dict:
    """Step 0 (no simulation): E175's saved score tables, the probe reproduced within 0.001."""
    raise NotImplementedError


def lock_contents(log=print) -> dict:
    """The lock's contents (definitions, arms, reads, classes, outcomes, open points), with its sha256."""
    raise NotImplementedError


def make_lock(log=print) -> dict:
    """Writes the lock (experiments/E177_lock.json and results/.../lock.json, the same bytes)."""
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    """The committed lock, its sha256 its contents'."""
    raise NotImplementedError


def part_identity(log=print) -> dict:
    """Part I on P3, for the code state as it stands."""
    raise NotImplementedError


def part_lane(part: str, lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = P.DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a part's reads; exits with E175's EXIT_RESTART once memory passes `max_rss_gb`."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The score at each pulse: the classes and the outcomes."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('step0', 'lock', 'identity', 'rulings', 'A', 'B', 'C', 'D', 'score', 'variants', 'list'))
    ap.add_argument('--lane')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=P.DEFAULT_MAX_RSS_GB)
    ap.add_argument('--record')
    ap.parse_args(argv)
    raise NotImplementedError('E177 is a stub: the script lands next')


if __name__ == '__main__':
    main()

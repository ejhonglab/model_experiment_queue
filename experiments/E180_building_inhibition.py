#!/usr/bin/env python3
"""E180, an inhibition that builds during the pulse: APL's time constant slowed at the flies' pulses, and two forms
before the calyx read at the PN stage alone (experiment_priorities.md, E180; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-13 12:44; moved by viki 2026-12-13 13:06 under the idle-host rule; claimed
by viki 2026-12-13 13:06; code by viki's Opus code subagent; step 0 by atlas's, experiments/E180_step0.py). Reads at
fixed values named beforehand on E175's flies' pulse runner: no fit, no search, no olfsysm change before the gated step
3 (`apl_taum` is an existing fit_mb_model keyword).

STUB (the interface; bodies raise NotImplementedError until the runner is committed).

Definitions (the lock, experiments/E180_lock.json, committed before any read):
- the slowed arms: APL's time constant (`apl_taum`) at 1 s and 3 s, for olfsysm's 0.05 s, at the unrefitted family and
  at the fitted model's point (E175's bases 'family' and 'fitted'), both response rates held again;
- the pulses, windows, hold, readings and spreads: E175's at the flies' pulses (megamat at 3 s, the APL16 input at 2 s);
- the fall and the form: E175's response rate late over early against E173's intervals, and E179's index against its
  intervals, by E179's reader of other experiments' arms;
- step 0's definitions (the slowed lateral term, the adapting input, the terms, the PN stage read as boutons):
  experiments/E180_step0.py.

Parts (CLI `--part`): lock, rulings, identity (part I), step1 (lanes), step2 (gated lanes), score, variants, list;
step0 is experiments/E180_step0.py's; step 3 is gated on step 0 and on an olfsysm option (NotImplementedError).

Outcomes: (z) an identity fails; (a) a slowed APL gives the flies' fall at the boutons and at the claws; (b) it gives
the fall at one stage, or falls past it at one; (c) no slowed APL gives the fall or falls past it; beside: (d) a slowed
APL has the flies' form at a stage; (e) a slowed APL improves megamat on its base; (f) a form passes at the PN stage;
(g) a hold fails.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

EXPERIMENT = 'E180_building_inhibition'
SCRIPT = 'experiments/E180_building_inhibition.py'
LABEL = 'E180'

FAMILY, FITTED = 'family', 'fitted'
BASES_READ: Tuple[str, ...] = (FAMILY, FITTED)
TAUM_DEFAULT = 0.05
TAUM_VALUES: Tuple[float, ...] = (1.0, 3.0)


@dataclass(frozen=True)
class Spec:
    """One E180 arm: a base of E175's, APL's time constant, and a pulse (None: the flies'; 0.5 for step 2's megamat
    beside). name '<base>-taum<value>[-p05]'."""
    name: str
    base: str
    taum: float
    pulse: Optional[float] = None


def make_spec(base: str, taum: float, pulse: Optional[float] = None) -> Spec:
    raise NotImplementedError


def parse_spec(name: str) -> Spec:
    raise NotImplementedError


def planned_reads(part: str, gate: Optional[Mapping] = None) -> list:
    """step1: 32 reads (2 values x 2 bases x megamat and the APL16 input x T); step2: from the gate, at most 64."""
    raise NotImplementedError


def lock_contents(log=print) -> dict:
    raise NotImplementedError


def make_lock(draft: bool = False, log=print) -> dict:
    raise NotImplementedError


def require_lock(check: bool = True) -> dict:
    raise NotImplementedError


def require_rulings(lock: Mapping) -> dict:
    raise NotImplementedError


def part_identity(log=print) -> dict:
    raise NotImplementedError


def part_lane(part: str, lane: str, reverse: bool = False, reclaim: bool = False, max_rss_gb: float = 20.0,
              log=print) -> int:
    raise NotImplementedError


def step2_rule(arms: Mapping[str, Mapping]) -> dict:
    raise NotImplementedError


def part_score(log=print) -> dict:
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    raise NotImplementedError


if __name__ == '__main__':
    main()

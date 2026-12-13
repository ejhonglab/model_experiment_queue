#!/usr/bin/env python3
"""E181, a bound on the late firing and the depletion at the fitted model's calyx, at its own additive term and at 3141,
at the flies' pulses (experiment_priorities.md, E181; planned by a Fable subagent, claude-fable-5-2, spawned from viki
2026-12-13 12:44; notes/new_directions_2026-12-13.md; moved by viki 2026-12-13 13:06 under the idle-host rule; claimed by
hal 2026-12-13 13:07; code by hal's Opus code subagent). Reads at fixed values named beforehand on E175's flies' pulse
runner: no fit, no search, no olfsysm change (bouton_ves_p, bouton_tau_r, kc_refractory_period, kc_adapt_inc,
kc_adapt_tau, kc_accom_k and kc_accom_tau are existing options).

STUB: the interface (signatures and docstrings); the bodies follow.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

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

# ---------------------------------------------------------------------------
# the bases, the bounds, the depletions and the arms

FAMILY, FITTED, CALYX = 'family', 'fitted', 'calyx1000'
# the fitted model's calyx at the additive term 3141 at the rule's gain: E174's cell BK_a3141_g1, the first cell of
# E178's part P, as E178 reads it on E175's runner (its arm name, E178's `arm_name`)
CELL = 'BK_a3141_g1'
CELL_ARM = 'BK-a3141-g1'
# the arms' two bases, and the base read only by part I (E176's passing point, E175's ceiling)
BASES: Tuple[str, ...] = (FITTED, CELL_ARM)
IDENTITY_ONLY_BASES: Tuple[str, ...] = (CALYX,)
# E177's arm that holds at the flies' pulses: the fitted model with depletion at 0.01, recovery over 1 s
DEP_REF = 'fitted-dep0.01'
# the depletions, named by their steady state (release probability x recovery) as E177 names them, '-r0.2' for the
# recovery over olfsysm's default 0.2 s: (bouton_ves_p, bouton_tau_r)
DEPLETIONS: Dict[str, Tuple[float, float]] = {
    'dep0.01': (0.01, 1.0), 'dep0.02': (0.02, 1.0), 'dep0.03': (0.03, 1.0), 'dep0.01-r0.2': (0.05, 0.2)}
# the two bounds at their values of record: E175's firing ceiling (E82's B2_fit0_tau3) and E176's passing point (a500t:
# k 5.42, tau 500 ms; E176's lock's ladder value, its classes' step-2 point)
CEILING, ACCOM = 'ceil3', 'a500t'
ACCOM_K = 5.424690937011326
ACCOM_TAU = 0.5
BOUNDS: Dict[str, Tuple[Tuple[str, float], ...]] = {
    CEILING: tuple((k, float(v)) for k, v in P.ADAPTATIONS['ceil3'].kws),
    ACCOM: (('kc_accom_k', ACCOM_K), ('kc_accom_tau', ACCOM_TAU))}
HALF_PULSE = 0.5
HALF_SUFFIX = 'p05'
PULSE_KEYS: Tuple[str, ...] = ('flies', 'half')
PANELS: Tuple[str, ...] = ('megamat', 'apl16', 'validation2', 'mixtures')


@dataclass(frozen=True)
class Spec:
    """One E181 arm: a base, a depletion and / or a bound, and a pulse.

    Attributes:
        name: '<base>[-<depletion>][-<bound>][-p05]' (no '_': tags are '<arm>_<panel>_<wiring>').
        base: FITTED, CELL_ARM, or (part I only) CALYX.
        depletion: a key of DEPLETIONS, or ''.
        bound: a key of BOUNDS, or ''.
        pulse: None (each panel's flies' pulse, E175's PULSES) or HALF_PULSE.
    """
    name: str
    base: str
    depletion: str = ''
    bound: str = ''
    pulse: Optional[float] = None

    def kwargs(self) -> Dict[str, float]:
        """The depletion's and the bound's kwargs, passed through E175's `simulate_read`."""
        raise NotImplementedError

    def arm(self) -> 'P.Arm':
        """E175's Arm of this spec: its E175 base ('fitted' for the cell, whose coordinates are the lock's) and kwargs."""
        raise NotImplementedError

    def record(self) -> dict:
        raise NotImplementedError


def make_spec(base: str, depletion: str = '', bound: str = '', pulse: Optional[float] = None) -> Spec:
    """A spec by its parts, named '<base>[-<depletion>][-<bound>][-p05]'."""
    raise NotImplementedError


def parse_spec(name: str) -> Spec:
    """`make_spec`'s inverse (ValueError for another name)."""
    raise NotImplementedError


def reference_of(spec: Spec) -> str:
    """The arm's own base for "free", "bounds the late firing" and step 2's rule: E177's fitted model with depletion at
    0.01 for an arm built on it (a bound with the depletion at 0.01), else its base (OPEN_POINTS combined_reference)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the reads

def planned_reads(part: str, arms: Optional[Sequence[str]] = None) -> List[Tuple[Spec, 'P.ReadPt']]:
    """A part's reads in a forward lane's order: 'step1' the ten arms (the fitted model's first) on megamat at 3 s and
    the APL16 input at 2 s on T (80); 'step2' the arms the score names (`arms`, at most five): the S wirings of both,
    and validation2 and the mixtures at 3 s on the eight wirings (24 an arm); 'step3' megamat at 0.5 s on the eight
    wirings for each arm of step 2 (8 an arm); 'step3p' validation2, the mixtures and the APL16 input at 0.5 s on the
    eight wirings for each arm the score names (24 an arm)."""
    raise NotImplementedError


def read(spec: Spec, pt: 'P.ReadPt', lane: str, ctx: 'P.Ctx', z: Mapping[str, float], reclaim: bool = False,
         done: Optional[set] = None, log=print) -> Optional[dict]:
    """One read, claimed by mkdir of <ctx.root>/claims/<tag>/ as E175's: E175's `simulate_read` of the spec's arm at
    its pulse (E177's `twin_kws` reading at 0.5 s), then E175's `save_read`."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock, step 0, part I, the rulings

def lock_contents(log=print) -> dict:
    """The lock: the bases' coordinates, the bounds, the depletions, the ten arms, the pulses, windows, hold and
    readings (E175's), the references, the classes, the gate, the outcomes, realism, the reads, OPEN_POINTS."""
    raise NotImplementedError


def make_lock(draft: bool = False, log=print) -> dict:
    """Writes the lock (experiments/E181_lock.json and results/.../lock.json, the same bytes; `draft`: the committed
    copy only, marked a draft)."""
    raise NotImplementedError


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (not a draft), the same bytes as the shared copy; with `check` the code's constants."""
    raise NotImplementedError


def part_step0(log=print) -> dict:
    """Step 0 (no simulation): the bases' saved reads classed by this script's score path, the entry's quoted values
    returned within 0.001, E178's score of record against the entry's values of the cell (the arms at 3141 stop for a
    ruling where they differ)."""
    raise NotImplementedError


def cell_open(log=print) -> Tuple[bool, str]:
    """Whether the arms at 3141 are open to the lanes (step 0's record: E178's reads complete, its score of record and
    this script's reading of the cell giving the entry's values), with the reason."""
    raise NotImplementedError


def part_identity(log=print) -> dict:
    """Part I: on P3 the new path returns E177's fitted model with depletion at 0.01 and E176's passing point on
    megamat at 3 s, E175's calyx at 1000 with the ceiling on the APL16 input at 2 s and E178's cell on megamat at 3 s,
    0 differing counts and responses each."""
    raise NotImplementedError


def make_rulings_record(source: Path, log=print) -> dict:
    """The planner's rulings on the lock's OPEN_POINTS (experiments/E181_rulings.json and results/.../rulings.json)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lanes, the score, the archive's variants

def part_lane(part: str, lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, log=print) -> int:
    """A lane of a part's reads, skipping what is done or claimed elsewhere (and, in step 1, the arms at 3141 until
    they open); exit EXIT_RESTART after a read once the memory passes `max_rss_gb`."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The score at each pulse apart: the classes, step 2's arms, step 3's, and the outcomes (classes.json)."""
    raise NotImplementedError


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv for the model-output archive's params.csv."""
    raise NotImplementedError


def part_list(log=print) -> None:
    """Prints every planned read with its tag and state."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'step0', 'identity', 'rulings', 'step1', 'step2', 'step3',
                                                      'step3p', 'score', 'variants', 'list'))
    ap.add_argument('--lane')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB)
    ap.add_argument('--record')
    ap.add_argument('--draft', action='store_true')
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E202, the fit of megamat's stages made at the flies' pulses, with a depletion at the PN boutons free, read at both
pulses (experiment_priorities.md E202; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31;
moved in by hal 2026-12-21 19:50 under the idle-host rule; claimed by disco 2026-12-21 19:52; the planner's full text in
the shared directory's notes/E200_to_E202_entries_planner.md). Megamat's fit of the antennal lobe's two terms and the
calyx's two scales made again at Remy's 3 s pulse, with the depletion's release probability as a fifth factor, on the
hemibrain's wiring and one re-draw (real and M1); its point then on the other wirings, the held-out panels and the
half-second pulse. No panel in the loss, no input factor, no olfsysm change. Only Pratyush's hemibrain (the family's
eight wirings, 'first' claws pinned).

STUB (interface first): the parts' signatures and docstrings; bodies raise NotImplementedError until implemented.

The design (the entry's; the lock, experiments/E202_lock.json, fixes every definition before any read):
- the runner and the hold: E175's (`simulate_read`: E136's `hold_at` of A1 at the point's four coordinates with the
  depletion's kwargs and the pulse's timing passed through, both response rates held again at the pulse, megamat's at
  the flies' 0.0915 by E136's `read_targets`; built again and run with every window, the spike times);
- the fit: E136's search (Nelder-Mead on log factors, XATOL / FATOL, one restart from the best point at half the steps
  when RESTART_MIN_LEFT or more calls are left; a point outside the bounds evaluated at the clipped point plus E136's
  bound penalty) over five factors: the PN normalization's two terms (E136's 'inhadd', 'inhsc'), APL->bouton ('aplpn'),
  KC-KC ('kckc'), and the depletion's release probability ('dep', the log factor on 0.01; 0.003 to 0.05; recovery
  1 s), E136's bounds for the four; from the fitted model's point (E175's lock's 'fitted') with the depletion at 0.01
  (E177's setting); the loss megamat's stage error at 3 s against half a over real and M1 (E136's StageLoss: the
  wirings' mean views), with E136's hold penalty; 80 calls at most (MAX_CALLS);
- the fit by claims (`part_fit`): each new point of the search is one call of two reads (real and M1), listed in the
  read list with its coordinates in points.json before any lane reads it; lanes (and the driver itself, with --lane)
  claim and read them; the driver waits for both rows, scores the call from the saved runs and records it in calls.json.
  A restarted driver replays the recorded calls in order without reading them again (the search is deterministic
  given the recorded losses); a recorded call that the search does not propose again at its place stops it;
- "falls": megamat's stage error on T against half b lies under the fitted model's (1.009 at the flies' pulses) by more
  than 0.063 (BAR); between 0.063 and E198's bar at 3 s (0.0742, BAR_3S) it is a near-tie;
- "holds": E139's class as E181 read it at the flies' pulses (E177's `e139_class` against the family, E181's spreads at
  the flies' pulses): no megamat stage and no held-out panel worse than the family's beyond its own spread;
- the budget: 230 reads; 400 with the twin.

Steps (the read list's waves; WAVES):
- 0, no simulation (`part_step0`): whether "megamat only" stands firmly at the three settings at 3141 (E181's
  depletions at 0.01 and 0.03 and E198's accommodation): E201's shares once its score is out, else E182's reader on
  those three. Stop rule: the fit is made only if at least one keeps "megamat only" on fewer than 0.8 of the
  resamples, and not if E200 has reported its outcome (b) before the first call;
- I (wave 'I', 2 reads): the identities at 3 s on the hemibrain's wiring: E175's fitted model and E181's calyx at 3141
  with the depletion at 0.03, each through this path against its saved run, 0 differing counts and responses;
- 1 (wave 'F', 160 reads at most): the fit at 3 s;
- 2 (wave 'P', 8 reads): its point on T, megamat at 3 s and at 0.5 s, against both halves. Stop rule: with no fall at
  3 s the entry ends at (c) and no panel is read;
- 3 (wave 'G', 26 reads, on a fall): megamat on P1 and P2, validation2 and the mixtures at 3 s and the APL16 input at
  2 s on all eight wirings (E181's step-2 path), with the four realism bands;
- 3h (wave 'H', 24 reads, only on a hold): validation2, the mixtures and the APL16 input at 0.5 s on all eight;
- the twin (waves 'W' and 'X', 168 reads, only on a fall): the same fit at the half-second pulse from the same start,
  with its point on T at both pulses; a fall is named the pulse's only beyond the twin's by the bar.

Outcomes (`outcome_letters`): the first of (z), (a), (b), (c); (d) and (e) beside.

Parts (CLI `--part`):
- lock: the lock to experiments/E202_lock.json and results/.../lock.json, the same bytes (commit it before any read);
- copy-lock: the committed lock copied to results/.../lock.json;
- step0 (no simulation): step0.json and step0_shares.csv;
- identity [--which e175 e181]: step I for the code as it stands (identity_<digest[:12]>.csv and .json, shared by every
  host whose code and olfsysm build give the same digest);
- fit [--lane L] [--twin]: the fit's driver (with --lane it reads the calls' rows itself as a lane would);
- read --lane L [--reverse] [--max-rss-gb G] [--waves ...] [--wait]: a lane by claims;
- release [--wave P|G|H|X]: lists the gated waves whose gate the record opens;
- list: the listed reads with their state;
- score (no simulation): score.json, score_calls.csv, score_megamat.csv, score_panels.csv, score_apl16.csv;
- variants: variants.csv for the model-output archive's params.csv.

Outputs: <shared>/results/E202_pulse_stage_fit/ (lock.json, step0*, identity_*, points.json, calls.json, fit_state.json,
read_list.csv, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, score*, variants.csv); runs in
outputs/E202_pulse_stage_fit/read/ (of the checkout the lane runs from) and the archive's
data/model_outputs/E202_pulse_stage_fit/read/ (E175's layout).

Concentrations: megamat at 10^-3 on both sides; validation2 and the mixtures as their reads of record. Every APL16 read
involves paa, euc and -aPine, whose model input is the ORN data within 1 log10 unit of the flies' concentrations
(H.APPROX_CONC_NOTE); megamat's, validation2's and the mixtures' do not.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part lock     # then commit experiments/E202_lock.json
    ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part step0
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part identity
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part fit --lane <host>-<n> [--max-rss-gb 16]
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 \\
        ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part read --lane <host>-<n> --wait
    ./venv/bin/python -u -m experiments.E202_pulse_stage_fit --part score
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E202_pulse_stage_fit'
SCRIPT = 'experiments/E202_pulse_stage_fit.py'
LOCK_COPY = H.HERE / 'experiments' / 'E202_lock.json'
LOCK_NAME = 'lock.json'
LABEL = 'E202'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 19:31'
CANONICAL_NAME = "the fit of megamat's stages made at the flies' pulses"
SPEC_NOTE = 'notes/E200_to_E202_entries_planner.md'
PRIORITIES = 'experiment_priorities.md'

PANEL = 'megamat'
FIT_WIRINGS: Tuple[str, ...] = ('real', 'M1')         # the hemibrain's wiring and one re-draw
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
ALL_WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
OTHER_S: Tuple[str, ...] = ('P1', 'P2')               # "megamat on the two other wirings"
FLIES_PULSE = 3.0                                     # E175's PULSES['megamat']
HALF_PULSE = 0.5
HALF_SUFFIX = 'p05'

# the five factors (log factors; E136's four, A1 in E135's 'search' mode, and the depletion's)
E136_COORDS: Tuple[str, ...] = ('aplpn', 'kckc', 'inhadd', 'inhsc')
COORDS: Tuple[str, ...] = E136_COORDS + ('dep',)
DEP_START = 0.01                                      # E177's setting: bouton_ves_p at the start
DEP_TAU = 1.0                                         # bouton_tau_r, fixed
DEP_RANGE: Tuple[float, float] = (0.003, 0.05)        # the entry's bounds of the release probability
DEP_FIRST_STEP = float(np.log(3.0))                   # 0.01 -> 0.03 (E177's / E181's dep0.03); OPEN_POINTS
MAX_CALLS = 80

# the bars and the record
BAR = 0.063                                           # Tom, 2026-12-20 10:40: megamat's bar
BAR_3S_QUOTED = 0.074                                 # E198's bar read at 3 s, as the entry quotes it
FITTED_QUOTED = 1.009                                 # the fitted model on T against half b at the flies' pulses
FLIES_QUOTED = 0.856                                  # the flies (E136's yardstick) at the flies' pulses
QUOTED_TOL = 0.001
FIRM_SHARE = 0.8                                      # "stands firmly": E143's and E182's CLASS_SHARE
STEP0_SETTINGS: Dict[str, str] = {                    # the three settings at 3141 whose "megamat only" step 0 reads
    'dep0.01': 'BK-a3141-g1-dep0.01', 'dep0.03': 'BK-a3141-g1-dep0.03', 'accom': 'BK-a3141-g1-a500t'}

# the waves of the read list and their budgets
WAVES: Dict[str, dict] = {
    'I': dict(words="step I: the identities at 3 s on the hemibrain's wiring", budget=2),
    'F': dict(words="step 1: the fit at 3 s, a call's two reads on real and M1", budget=2 * MAX_CALLS),
    'P': dict(words="step 2: its point on T, megamat at 3 s and at 0.5 s", budget=8),
    'G': dict(words="step 3, on a fall: megamat on P1 and P2, validation2 and the mixtures at 3 s and the APL16 input "
                    "at 2 s on all eight", budget=26),
    'H': dict(words="step 3h, only on a hold: validation2, the mixtures and the APL16 input at 0.5 s on all eight",
              budget=24),
    'W': dict(words="the twin, on a fall: the same fit at 0.5 s", budget=2 * MAX_CALLS),
    'X': dict(words="the twin's point on T, megamat at 3 s and at 0.5 s", budget=8),
}
BUDGET = 230                                          # without the twin
BUDGET_TWIN = 400                                     # with it
LANE_WAVES: Tuple[str, ...] = ('F', 'P', 'G', 'H', 'W', 'X')

DIRS: Dict[str, Path] = {}       # 'results', 'local', 'archive' in tests


# ---------------------------------------------------------------------------
# names, points and rows

def call_arm(k: int, twin: bool = False) -> str:
    """The arm of call k: 'fitp<k:03d>' (the fit at 3 s) or 'twinp<k:03d>-p05' (the twin at 0.5 s)."""
    raise NotImplementedError


def point_of_arm(arm: str) -> Tuple[str, Optional[float]]:
    """(the point's name in points.json, the pulse: None for each panel's flies' pulse, HALF_PULSE for '-p05')."""
    raise NotImplementedError


def dep_of(z: Mapping[str, float]) -> float:
    """The release probability of coordinates `z`: DEP_START x exp(z['dep'])."""
    raise NotImplementedError


def make_arm(name: str, point: Mapping) -> 'object':
    """E175's Arm of a point: the base 'fitted' (E136's A1, on E175's runner), the depletion's kwargs
    (bouton_ves_p, bouton_tau_r; none for a point without a depletion, step I's 'e175')."""
    raise NotImplementedError


def planned_rows() -> List[dict]:
    """Every row the lock plans, in the list's order: step I, the fit's calls, step 2, step 3, step 3h, the twin's
    calls and its point (388; the budgets cap what is listed)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the search (pure where it can be)

def clip(zv: Sequence[float]) -> Tuple[Tuple[float, ...], float]:
    """Coordinates clipped to E136's BOUNDS (the four) and the depletion's, with E136's bound penalty."""
    raise NotImplementedError


def start_point(lock: Mapping) -> Dict[str, float]:
    """The search's start: the fitted model's four coordinates (E175's lock) and 'dep' 0 (release probability 0.01)."""
    raise NotImplementedError


def first_steps() -> np.ndarray:
    """E136's FIRST_STEP for the four and DEP_FIRST_STEP for the depletion."""
    raise NotImplementedError


class CallRecord:
    """The fit's shared record of calls (calls.json): per distinct point its index, coordinates, run ('first' /
    'restart'), the search's call number, state and, once scored, its loss and readings."""

    def __init__(self, path: Path):
        raise NotImplementedError


def search(evaluate, x0: np.ndarray, steps: np.ndarray, max_calls: int = MAX_CALLS) -> dict:
    """E136's search (`fit_arm`'s Nelder-Mead with its memo, bound penalty and one restart at half the steps), with
    `evaluate(k, zc, run)` giving a new point's loss: deterministic given the losses."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# step 0, the outcomes and the gates (pure)

def step0_rule(shares: Mapping[str, Optional[float]], e200_b: bool, firm: float = FIRM_SHARE) -> dict:
    """The stop rule: the fit is made only if at least one setting keeps 'megamat only' on fewer than `firm` of the
    resamples, and not if E200 has reported (b) before the first call."""
    raise NotImplementedError


def falls_of(change: Optional[float], bar: float = BAR, bar_3s: Optional[float] = None) -> dict:
    """'falls' (change < -bar), 'beyond_both' (change < -bar_3s), 'near_tie' (a fall between the bars)."""
    raise NotImplementedError


def outcome_letters(step0: Mapping, identity: str, fall: Mapping, holds: Optional[bool], pays: Sequence[str],
                    flags: Sequence[str], halves_disagree: bool) -> dict:
    """The first of (z), (a), (b), (c); (d) and (e) beside."""
    raise NotImplementedError


def gates_of(state: Mapping) -> Dict[str, bool]:
    """Which gated waves the record opens: 'P' once the fit is done; 'G' and 'W' on a fall at 3 s; 'H' on a hold;
    'X' once the twin is done."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the parts

def write_lock(log=print) -> dict:
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    raise NotImplementedError


def copy_lock(check_git: bool = True) -> str:
    raise NotImplementedError


def part_step0(log=print) -> dict:
    raise NotImplementedError


def part_identity(which: Sequence[str] = ('e175', 'e181'), log=print) -> dict:
    raise NotImplementedError


def part_fit(lane: Optional[str] = None, twin: bool = False, reclaim: bool = False,
             max_rss_gb: Optional[float] = None, log=print) -> dict:
    raise NotImplementedError


def part_read(lane: str, reverse: bool = False, reclaim: bool = False, max_rss_gb: Optional[float] = None,
              waves: Optional[Sequence[str]] = None, wait: bool = False, log=print) -> int:
    raise NotImplementedError


def part_release(wave: Optional[str] = None, log=print) -> pd.DataFrame:
    raise NotImplementedError


def part_list(log=print) -> pd.DataFrame:
    raise NotImplementedError


def part_score(log=print) -> dict:
    raise NotImplementedError


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    raise NotImplementedError


PARTS: Tuple[str, ...] = ('lock', 'copy-lock', 'step0', 'identity', 'fit', 'read', 'release', 'list', 'score',
                          'variants')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--which', nargs='*', default=['e175', 'e181'], choices=['e175', 'e181'])
    ap.add_argument('--lane', default=None, help="'<host>-<n>'")
    ap.add_argument('--twin', action='store_true', help='--part fit: the twin at 0.5 s')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.add_argument('--wait', action='store_true', help='--part read: wait for the fit\'s calls while it runs')
    ap.add_argument('--waves', nargs='*', default=None, choices=list(LANE_WAVES))
    ap.add_argument('--wave', default=None, choices=['P', 'G', 'H', 'X'])
    ap.add_argument('--max-rss-gb', type=float, default=16.0)
    a = ap.parse_args(argv)
    raise NotImplementedError(a.part)


if __name__ == '__main__':
    main()

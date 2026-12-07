#!/usr/bin/env python3
"""E169, how many flies a soma reading needs to order the calyx: the consistency between halves of the flies by the size
of a half over the settings that differ only in the calyx, its signal and noise parts, what four flies can say of them,
and what megamat's somata would need (experiment_priorities.md, E169; proposed by atlas's Fable planner,
claude-fable-5-2, 2026-12-07 09:30; moved on Tom's word of 2026-12-07 about 09:40; claimed by atlas 2026-12-07 09:58).
Recordings and saved runs only: no simulation, no fit, no search, no gate adopted, no setting chosen, no class of record
made or changed. No file of Remy's older megamat soma flies is opened: their stimulus lists are read only from E159's
saved inventory tables (results/E159_older_megamat_somata/inventory_fly_odors.csv, inventory_odors.csv).

Definitions (the entry's; fixed in experiments/E169_lock.json before any consistency is read by size over a calyx-only
set):
- the soma readings (READINGS): megamat's four flies (last); validation2's six (set k), its sets i and j, and all 20
  under a scale per fly with the anchor rule beside; the APL16 panel with APL on and with APL off; beside, the two
  mixture panels (held out, described only);
- the calyx-only sets (SETS): the nine settings at the additive term 1000 (E150's 'inhadd1000'), a setting's value its
  mean over T; the grid's eight cells at each of its three rungs of the additive term (E158's CELLS), a cell's value
  its mean over the eight wirings;
- the error: strength by odor in the reading's one-fly units of all its flies, the pattern of sharing and all views
  beside; the model read once by all the reading's flies and a half changing the reference only (E143's shortcut)
  where the reading's read-once check passes (CHECK_TOL, `read_once_check`), otherwise each half read by its own flies
  on N_OWN_SPLITS seeded splits at each size (`own_values`);
- the consistency at a size k: Spearman rho over a set's settings between their errors against two disjoint halves of
  k flies, over N_DRAWS seeded draws or every division where there are fewer (`divisions`): the median and the least
  (the minimum, or the LEAST_PERCENTILE-th percentile with more than SPLITS_ALL_MAX draws; E150's `least`);
- the parts (`signal_noise`): the signal the covariance over the set's settings between their errors against the two
  halves, averaged over the draws; the noise at a size the variance over the settings within a half, less the signal;
  the rule: the noise falls as one over the flies to a half (`rule_consistency`);
- the need (`need_of`): the flies to a half at which the rule gives TARGET_RHO, NEED_FACTOR (4) times the noise of one
  fly over the signal, both taken at halves of 2; a signal that is not positive: "no gain with number" (inf);
- a range (`need_range`): the need with each fly left out, and with each pair left out where the reading has six or
  more flies;
- megamat's lower bound (`lower_bound`): the need with the signal replaced by the variance over the set of the errors
  against all four flies;
- megamat's odors: its 17 of record, and the 16 without aa;
- the flies that exist (part O): megamat's four in use with the fifth soma fly beside, the 14 older flies (4 readable
  now), and each megamat odor's number of older flies from E159's saved table.

The names of the readings (descriptions; no class of record is made or changed by them): "decided at a size",
"rises with number", "follows the rule", "four flies can say it", and megamat's "within reach", "at the edge",
"out of reach", "no gain with number" and "not told by four flies" (NAMES). Outcomes: the first of (z), (b), (c), (a),
(d) that applies, on strength over the nine at megamat's 16 odors; (e) to (i) beside (OUTCOMES).

Parts (CLI `--part`):
- lock (part L): experiments/E169_lock.json and results/E169_flies_per_half/lock.json, byte-identical, with its sha256
  in results/.../lock.sha256; the definitions, the readings' flies and odors, the sets' members, the seeds and draws,
  the names, the outcomes, the identities, OPEN_POINTS and the sha256 of every input file; commit it before any other
  part;
- views (part L): E143's read path into this experiment's own views folder (outputs/E169_flies_per_half/e143_views/:
  E143's settings read once against all flies on megamat and on the held-out inputs, E143's `read_setting`), for the
  identities; no simulation;
- identity (part L): (1) E143's table by the size of a half over all its settings (count_consistency.csv) returns through
  this experiment's consistency by size; (2) E150's and E151's consistency over the nine at each reading's largest half
  (the entry's table) returns through this experiment's reader and consistency; (3) megamat's nine return E143's -0.17
  (calyx.json kc_soma/inhadd1000); identity.csv and identity.json (with the lock's sha256). Outcome (z) if one fails;
- rulings: experiments/E169_rulings.json and results/.../rulings.json (the planner's rulings on OPEN_POINTS, RULINGS in
  this module), byte-identical; refused while RULINGS is None; parts S, V, K, M, O and the score refuse before it;
- s (part S): for each soma reading but megamat and each calyx-only set, the consistency at every size of a half its
  flies allow, on strength, with the pattern of sharing and all views beside;
- v (part V): the signal, the noise, the need and its range, and whether the measured curve follows the rule;
- k (part K): at each reading with eight or more flies, N_SUBSETS_OF_FOUR seeded subsets of four flies, each subset's need
  from its own three divisions, against the reading's need from all its flies;
- m (part M; after S, V and K are scored): megamat's parts, need, range and lower bound over the nine and the grid's
  cells at 1000, on 17 odors and on 16; beside, its claws and its somata with the fifth fly;
- o (part O): the need against the flies that exist and the flies per odor in the older flies' stimulus lists (E159's
  saved tables only);
- score (part W): the names, the outcome, the tables.

Outputs: <shared>/results/E169_flies_per_half/ (lock.json, lock.sha256, identity.csv, identity.json, rulings.json,
part_s_*.csv, part_v_*.csv, part_k_*.csv, part_m_*.csv, part_o_*.csv, score.json, tables.md, provenance_<part>.json);
outputs/E169_flies_per_half/ (e143_views/, own/: the own-reading errors per reading, set and half, read once each).

Holds (CLAUDE.md, the entry): no simulation, no olfsysm change; nothing fitted, searched, chosen or weighted; no measure,
gate, yardstick, rule for partial panels or class of record changed; validation2 has served once as a test set (E138's
item 6), and nothing here is chosen from that regression's classes or readings; the mixtures held out and described
only; Pratyush's hemibrain only (the saved runs); Remy's processed data without the bouton fly 2022-10-21 fly02 and
without her older megamat soma flies (only E159's saved stimulus-list tables are read); Yang's processed products only.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E169_flies_per_half --part lock      # then commit experiments/E169_lock.json
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E169_flies_per_half --part views
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E169_flies_per_half --part identity
    ./venv/bin/python -u -m experiments.E169_flies_per_half --part rulings   # once RULINGS is filled; commit the copy
    ./venv/bin/python -u -m experiments.E169_flies_per_half --part s|v|k|m|o|score
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E169_flies_per_half'
SCRIPT = 'experiments/E169_flies_per_half.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E169_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E169_rulings.json'
PLANNER = "atlas's Fable planner, claude-fable-5-2 (proposed 2026-12-07 09:30; moved 09:38)"
ENTRY = ("experiment_priorities.md item E169 (proposed by atlas's Fable planner 2026-12-07 09:30, moved on Tom's word "
         "of 2026-12-07 about 09:40; claimed by atlas 2026-12-07 09:58)")
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS

# the draws (the entry's): the consistency at a size over N_DRAWS seeded draws of two disjoint halves, or every
# division where there are fewer; each half read by its own flies on N_OWN_SPLITS seeded splits where the check fails
N_DRAWS, DRAW_SEED = 200, 0
N_OWN_SPLITS, OWN_SEED = 20, 0
CHECK_TOL = 0.02                       # E143's read-once check
SPLITS_ALL_MAX, LEAST_PERCENTILE = 35, 5.0
# the rule and the need: rho(k) = S / (S + N1 / k); the need is k at TARGET_RHO, NEED_FACTOR * N1 / S
TARGET_RHO = 0.8
NEED_FACTOR = TARGET_RHO / (1.0 - TARGET_RHO)
PARTS_HALF = 2                         # the parts are taken at halves of 2
# part K
FOUR = 4
N_SUBSETS_OF_FOUR, SUBSET_SEED = 200, 0
K_MIN_FLIES = 8
FOUR_SHARE, FOUR_FACTOR = 0.8, 2.0
# the names' thresholds (the entry's)
DECIDED_MEDIAN, DECIDED_LEAST = 0.8, 0.5
RISES_BY = 0.10
RULE_TOL = 0.10
WITHIN_REACH_MAX = 7
AT_EDGE: Tuple[int, ...] = (8, 9)
OUT_OF_REACH_LB = 10
WITHOUT_ODOR = 'aa'
VIEWS: Tuple[str, ...] = ('strength', 'pattern', 'sharing', 'breadth', 'all')


@dataclass(frozen=True)
class Reading:
    """One soma reading.

    Attributes:
        name: this experiment's name ('validation2/k', 'apl16/on', 'megamat/kc_soma', ...).
        label: what it is, in words.
        role: 'main' (parts S, V, K), 'beside' (the mixtures, described only) or 'megamat' (part M).
        key: its key as E143 and E150 give it ('kc_soma/validation2/on', ...).
        source: where its read-once parts and its own-reading halves come from ('e150', 'e151', 'e152', 'e143').
    """
    name: str
    label: str
    role: str
    key: str
    source: str


READINGS: Tuple[Reading, ...] = (
    Reading('validation2/k', "validation2, the six that every score uses", 'main', 'kc_soma/validation2/on', 'e152'),
    Reading('validation2/i', 'validation2, set i', 'main', 'kc_soma/validation2/on', 'e152'),
    Reading('validation2/j', 'validation2, set j', 'main', 'kc_soma/validation2/on', 'e152'),
    Reading('validation2/all20/scale_per_fly', 'validation2, all 20 under a scale per fly', 'main',
            'kc_soma/validation2/on', 'e151'),
    Reading('validation2/all20/anchor', 'validation2, all 20 under the anchor rule', 'main', 'kc_soma/validation2/on',
            'e151'),
    Reading('apl16/on', 'the APL16 panel, control flies', 'main', 'kc_soma/apl16/on', 'e152'),
    Reading('apl16/off', 'the APL16 panel, APL output blocked (TNT)', 'main', 'kc_soma/apl16/off', 'e152'),
    Reading('cmix', 'the control mixtures (held out)', 'beside', 'kc_soma/cmix/on', 'e152'),
    Reading('kmix', 'the kiwi mixtures (beside)', 'beside', 'kc_soma/kmix/on', 'e152'),
    Reading('megamat/kc_soma', "megamat's KC somata, 17 odors", 'megamat', 'kc_soma/megamat/on', 'e143'),
    Reading('megamat/kc_soma/no_aa', "megamat's KC somata without aa, 16 odors", 'megamat', 'kc_soma/megamat/on', 'e143'),
    Reading('megamat/kc_claw', "megamat's KC claws (beside)", 'megamat', 'kc_claw/megamat/on', 'e143'),
    Reading('megamat/kc_soma/fifth', "megamat's KC somata with the fifth soma fly (beside)", 'megamat',
            'kc_soma/megamat/on', 'e143'),
)
READING_BY_NAME: Dict[str, Reading] = {r.name: r for r in READINGS}
MAIN_READINGS: Tuple[str, ...] = tuple(r.name for r in READINGS if r.role == 'main')
BESIDE_READINGS: Tuple[str, ...] = tuple(r.name for r in READINGS if r.role == 'beside')
MEGAMAT_READINGS: Tuple[str, ...] = tuple(r.name for r in READINGS if r.role == 'megamat')

# the calyx-only sets: (members, the wirings a value is the mean over); filled from E150 and E158 by `sets`
SET_NAMES: Tuple[str, ...] = ('nine', 'grid_a31p4', 'grid_a314', 'grid_a1000')


def sets() -> Dict[str, Tuple[Tuple[str, ...], Tuple[str, ...]]]:
    """The calyx-only sets: 'nine' (E150's SETS['inhadd1000'], on T) and the grid's eight cells at each rung of the
    additive term (E158's CELLS by pn_inhadd, on all eight wirings), each (members, wirings)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the draws and the statistics (pure; tested on planted values)

def divisions(n: int, k: int, n_draws: int = N_DRAWS, seed: int = DRAW_SEED
              ) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """Two disjoint halves of k of n flies: every division (each unordered pair once, in lexicographic order) where
    there are at most `n_draws`, otherwise E143's `disjoint_halves(n, k, n_draws, seed)`."""
    raise NotImplementedError


def n_divisions(n: int, k: int) -> int:
    """The number of divisions of n flies into two disjoint halves of k (unordered)."""
    raise NotImplementedError


def consistency_draws(va: np.ndarray, vb: np.ndarray) -> np.ndarray:
    """Per draw (row), Spearman rho over the settings (columns) between the errors against half a and half b; NaN where
    fewer than three settings are finite or one side is constant."""
    raise NotImplementedError


def least(rho: Sequence[float]) -> float:
    """E150's least: the minimum, or the LEAST_PERCENTILE-th percentile with more than SPLITS_ALL_MAX draws."""
    raise NotImplementedError


def summary(rho: Sequence[float]) -> dict:
    """{'n', 'median', 'least', 'decided'} of a size's draws ("decided at a size": DECIDED_MEDIAN or more at the median,
    DECIDED_LEAST or more at the least)."""
    raise NotImplementedError


def signal_noise(va: np.ndarray, vb: np.ndarray) -> Tuple[float, float]:
    """The parts at one size: (signal, noise). The signal is the covariance over the settings (ddof 1) between the
    errors against half a and half b, averaged over the draws; the noise is the variance over the settings within a
    half (ddof 1; the mean of half a's and half b's), averaged over the draws, less the signal."""
    raise NotImplementedError


def rule_consistency(signal: float, noise: float, k0: int, k: Sequence[int]) -> np.ndarray:
    """The rule's consistency at sizes `k` from parts taken at halves of k0: S / (S + noise * k0 / k)."""
    raise NotImplementedError


def need_of(signal: float, noise: float, k0: int = PARTS_HALF) -> float:
    """The flies to a half at which the rule gives TARGET_RHO: NEED_FACTOR times the noise of one fly (noise * k0) over
    the signal; inf where the signal is not positive ("no gain with number")."""
    raise NotImplementedError


def lower_bound(var_all: float, noise: float, k0: int = PARTS_HALF) -> float:
    """Megamat's lower bound: the need with the signal replaced by the variance over the set of the errors against all
    the flies (`var_all`)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the names (descriptions; no class of record)

def decided_at_size(median: float, least_: float) -> bool:
    """"Decided at a size": DECIDED_MEDIAN or more at the median and DECIDED_LEAST or more at the least (E150's)."""
    raise NotImplementedError


def rises_with_number(curve: pd.DataFrame) -> Optional[bool]:
    """"Rises with number": the median at the reading's largest half exceeds that at halves of 2 by RISES_BY or more
    (`curve`: rows half, median); None with one size only."""
    raise NotImplementedError


def follows_rule(curve: pd.DataFrame, signal: float, noise: float, k0: int = PARTS_HALF) -> Optional[bool]:
    """"Follows the rule": the parts taken at halves of k0 give the measured median consistency at every larger size
    within RULE_TOL; None with no larger size."""
    raise NotImplementedError


def four_flies_can_say(subset_needs: Sequence[float], own_need: float) -> bool:
    """"Four flies can say it": FOUR_SHARE or more of the subsets of four give a need within a factor of FOUR_FACTOR of
    the reading's own."""
    raise NotImplementedError


def megamat_name(needs: Sequence[float], lower: float, signals: Sequence[float]) -> str:
    """Megamat's name from its needs over its whole range (`needs`, its own first), its lower bound and its signals over
    the range: "no gain with number" (no positive signal anywhere), "out of reach" (lower bound OUT_OF_REACH_LB or
    more), "within reach" (every need WITHIN_REACH_MAX or fewer), "at the edge" (every need within AT_EDGE's top), else
    "not told by four flies"."""
    raise NotImplementedError


def outcome(identity_passed: bool, megamat: str, four_flies_elsewhere: Mapping[str, bool]) -> str:
    """The first of (z), (b), (c), (a), (d) that applies (on strength over the nine at megamat's 16 odors)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the readings' data

def reading_flies(reading: str) -> Tuple[str, ...]:
    """A reading's flies in its reference's order (E152's, E151's for all 20, E148's for megamat; the fifth soma fly
    appended for 'megamat/kc_soma/fifth')."""
    raise NotImplementedError


def reading_odors(reading: str) -> Tuple[str, ...]:
    """A reading's odors (megamat's 17, or 16 without aa)."""
    raise NotImplementedError


def once_side(reading: str, set_name: str):
    """The read-once side of a reading over a set (E143's Side: the flies' parts and all the flies' one-fly units, the
    set's members' rows (name, wiring) read once by all the reading's flies)."""
    raise NotImplementedError


def once_values(reading: str, set_name: str, halves: Sequence[Tuple[Sequence[int], Sequence[int]]],
                view: str = 'strength') -> Tuple[np.ndarray, np.ndarray]:
    """(va, vb): draws x members, each member's value (the mean over its wirings) against half a and half b of each
    draw, read once (E143's `side_errors` with the halves' weights)."""
    raise NotImplementedError


def own_values(reading: str, set_name: str, halves: Sequence[Tuple[Sequence[int], Sequence[int]]],
               view: str = 'strength') -> Tuple[np.ndarray, np.ndarray]:
    """(va, vb) as `once_values`, each half read by its own flies (the curve, the noise and the criterion from the half's
    flies; E150's, E151's and E148's readers), its error against the half's part of the reading's reference in all the
    flies' one-fly units; each (member, wiring, half) read once and cached in outputs/.../own/."""
    raise NotImplementedError


def read_once_check(reading: str) -> dict:
    """E150's read-once check for a reading: the family's strength value against each half of the reading's first
    split, read once and by each half's own reading, within CHECK_TOL; decides the reading's mode ('once' or 'own')."""
    raise NotImplementedError


def values_at_size(reading: str, set_name: str, k: int, view: str = 'strength') -> dict:
    """The values at one size: the draws (`divisions`, or the own reading's N_OWN_SPLITS), (va, vb), the mode."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock, the identities and the rulings

OPEN_POINTS: Tuple[dict, ...] = ()
RULINGS: Optional[Dict[str, object]] = None


def lock_contents() -> dict:
    """The lock: the entry's definitions tied to the code, the readings' flies and odors, the sets' members, the draws
    and seeds, the names, the outcomes, the identities, OPEN_POINTS, the holds and every input file's sha256."""
    raise NotImplementedError


def part_lock() -> dict:
    """Writes experiments/E169_lock.json and results/.../lock.json (the same bytes) and lock.sha256; refuses to rewrite a
    lock that differs, or to write one after any statistic."""
    raise NotImplementedError


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None, check: bool = True) -> dict:
    """The committed lock (no uncommitted change, the same bytes as the shared copy, its files unchanged); its sha256 in
    'sha256'. PermissionError otherwise."""
    raise NotImplementedError


def part_views(jobs: int = 1) -> dict:
    """E143's read path into outputs/E169_flies_per_half/e143_views/ (E143's settings with role 'setting' on megamat and
    on the held-out inputs each was read on), for identity 1; no simulation."""
    raise NotImplementedError


def part_identity() -> dict:
    """The identities (1) E143's count table, (2) E150's and E151's rows of the entry's table at each reading's largest
    half, (3) megamat's nine at -0.17; identity.csv and identity.json."""
    raise NotImplementedError


def part_rulings() -> dict:
    """The planner's rulings on OPEN_POINTS (RULINGS) recorded beside the lock: experiments/E169_rulings.json and
    results/.../rulings.json; refused while RULINGS is None or before the identities passed."""
    raise NotImplementedError


def require_rulings() -> dict:
    """The committed rulings record (parts S, V, K, M, O and the score refuse before it)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the parts

def part_s() -> dict:
    """Part S: the curves (every size of a half each main and beside reading allows, each set, every view)."""
    raise NotImplementedError


def part_v() -> dict:
    """Part V: the parts at halves of 2, the need and its range, "follows the rule" and "rises with number"."""
    raise NotImplementedError


def part_k() -> dict:
    """Part K: N_SUBSETS_OF_FOUR seeded subsets of four flies at each reading with K_MIN_FLIES or more, each subset's
    need from its own three divisions, against the reading's own."""
    raise NotImplementedError


def part_m() -> dict:
    """Part M (after S, V and K): megamat's parts, need, range and lower bound over the nine and the grid's cells at
    1000, on 17 and 16 odors; its claws and its somata with the fifth fly beside."""
    raise NotImplementedError


def part_o() -> dict:
    """Part O: the need against the flies that exist and the flies per odor of the older flies (E159's saved tables)."""
    raise NotImplementedError


def part_score() -> dict:
    """Part W: the names, the outcome and the tables."""
    raise NotImplementedError


PARTS: Tuple[str, ...] = ('lock', 'views', 'identity', 'rulings', 's', 'v', 'k', 'm', 'o', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--jobs', type=int, default=1)
    a = ap.parse_args(argv)
    fn = {'lock': part_lock, 'views': lambda: part_views(a.jobs), 'identity': part_identity, 'rulings': part_rulings,
          's': part_s, 'v': part_v, 'k': part_k, 'm': part_m, 'o': part_o, 'score': part_score}[a.part]
    fn()


if __name__ == '__main__':
    main()

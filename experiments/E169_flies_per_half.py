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
- the soma readings (READINGS): megamat's four flies (part M, last); validation2's six (set k), its sets i and j, and all
  20 under a scale per fly with the anchor rule beside; the APL16 panel with APL on and with APL off; beside, the two
  mixture panels (held out, described only);
- the calyx-only sets (`sets`): the nine settings at the additive term 1000 (E150's SETS['inhadd1000']), a setting's
  value its mean over T; the grid's eight cells at each of its three rungs of the additive term (E158's CELLS), a cell's
  value its mean over the eight wirings;
- the error (`errors_of`): strength by odor in the reading's one-fly units of all its flies, the pattern of sharing
  (E154's split) and all views beside; the model read once by all the reading's flies and a half changing the reference
  only (E143's shortcut, `once_errors`) where the reading's read-once check passes (CHECK_TOL, `read_once_check`),
  otherwise each half read by its own flies (`own_errors`) on N_OWN_SPLITS seeded splits at each size (`own_splits`);
- the consistency at a size k (`curve_rows`): Spearman rho over a set's members between their values against two
  disjoint halves of k flies, over N_DRAWS seeded draws or every division where there are fewer (`divisions`): the
  median and the least (the minimum, or the LEAST_PERCENTILE-th percentile with more than SPLITS_ALL_MAX draws);
- the parts (`signal_noise`): the signal the covariance over the set's members between their values against the two
  halves, averaged over the draws; the noise at a size the variance over the members within a half, less the signal;
  the rule (`rule_consistency`): the noise falls as one over the flies to a half;
- the need (`need_of`): the flies to a half at which the rule gives TARGET_RHO, NEED_FACTOR (4) times the noise of one
  fly over the signal, both taken at halves of 2; a signal that is not positive: "no gain with number" (inf);
- a range (`need_range`): the need with each fly left out, and with each pair left out where the reading has six or more
  flies;
- megamat's lower bound (`lower_bound`): the need with the signal replaced by the variance over the set of the values
  against all four flies;
- megamat's odors: its 17 of record, and the 16 without aa (E143's rule for leaving an odor's entry out);
- the flies that exist (part O): megamat's four in use with the fifth soma fly beside, the 14 older flies (4 readable
  now: E159's group 'noise SD'), and each megamat odor's number of older flies (E159's saved table).

The names of the readings (descriptions; no class of record is made or changed by them; NAMES): "decided at a size",
"rises with number", "follows the rule", "four flies can say it", and megamat's "within reach", "at the edge",
"out of reach", "no gain with number" and "not told by four flies". Outcomes: the first of (z), (b), (c), (a), (d) that
applies, on strength over the nine at megamat's 16 odors; (e) to (i) beside (OUTCOMES, `outcome`).

Where the entry is silent the lock's OPEN_POINTS say what the code does now and the alternative; the planner's rulings
(RULINGS, part rulings) come before any part of S, V, K, M, O or the score.

Parts (CLI `--part`):
- lock (part L): experiments/E169_lock.json and results/E169_flies_per_half/lock.json, byte-identical, with its sha256
  in results/.../lock.sha256; commit the copy before any other part;
- views (part L): E143's read path (`E143.read_setting` inside `E143.views_at`) for the three E135 settings E143's count
  read on the APL16 panel (E152's views hold E143's 19 others), into outputs/E169_flies_per_half/e143_views/;
- identity (part L): (1) E143's table by the size of a half (count_consistency.csv) through `curve_rows` with E143's
  draws on the saved parts; (2) E150's and E151's rows of the entry's table at each reading's largest half through
  `own_errors` and `curve_rows`; (2b) the own reader against E152's, E148's and E151's saved own readings of the family
  on P3 at the first split's halves; (3) megamat's nine at E143's -0.17 (and 0.52 without aa) through `once_errors`;
  identity.csv and identity.json (with the lock's sha256). Outcome (z) if one fails;
- rulings: experiments/E169_rulings.json and results/.../rulings.json (RULINGS), byte-identical; refused while RULINGS is
  None or before the identities passed;
- s, v, k, m, o, score: parts S, V, K, M, O and W (the entry's design), each refused before the committed rulings.

Outputs: <shared>/results/E169_flies_per_half/ (lock.json, lock.sha256, identity.csv, identity.json, rulings.json,
part_s_curves.csv, part_s_check.csv, part_v_parts.csv, part_v_range.csv, part_k_subsets.csv, part_k_summary.csv,
part_m_*.csv, part_o_*.csv, score.json, tables.md, provenance_<part>.json); outputs/E169_flies_per_half/ (e143_views/;
own/<reading>/<member>__<wiring>.parquet: each half's own reading, read once and kept).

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
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E169_flies_per_half \\
        --part s|v|k|m|o|score [--jobs N]
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import socket
import time
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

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
E143, E148, E150, E151 = ('E143_megamat_fly_sampling', 'E148_megamat_other_views', 'E150_heldout_panels_calyx',
                          'E151_validation2_other_flies')
E152, E158, E159 = 'E152_odor_sampling', 'E158_calyx_released_panels', 'E159_older_megamat_somata'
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
RANGE_PAIRS_MIN = 6                    # each pair left out where the reading has six or more flies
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
IDENTITY_TOL = 1e-9
READER_TOL = 1e-9
FAMILY = 'family'
FAMILY_CELL = 'a31p4_k1_b1'
IDENTITY_WIRING = 'P3'
_C: Dict[object, object] = {}
DIRS: Dict[str, Path] = {}


@dataclass(frozen=True)
class Reading:
    """One soma reading.

    Attributes:
        name: this experiment's name ('validation2/k', 'apl16/on', 'megamat/kc_soma', ...).
        label: what it is, in words.
        role: 'main' (parts S, V, K), 'beside' (the mixtures, described only) or 'megamat' (part M).
        key: its key as E143 and E150 give it ('kc_soma/validation2/on', ...).
        table: E152's reading whose saved parts and flies it reads (E148's at megamat), '' for all 20 flies.
        input: the input its runs were read on ('validation2', 'apl16', 'mixtures', 'megamat').
    """
    name: str
    label: str
    role: str
    key: str
    table: str
    input: str


READINGS: Tuple[Reading, ...] = (
    Reading('validation2/k', 'validation2, the six that every score uses', 'main', 'kc_soma/validation2/on',
            'validation2/k', 'validation2'),
    Reading('validation2/i', 'validation2, set i', 'main', 'kc_soma/validation2/on', 'validation2/i', 'validation2'),
    Reading('validation2/j', 'validation2, set j', 'main', 'kc_soma/validation2/on', 'validation2/j', 'validation2'),
    Reading('validation2/all20/scale_per_fly', 'validation2, all 20 under a scale per fly', 'main',
            'kc_soma/validation2/on', '', 'validation2'),
    Reading('validation2/all20/anchor', 'validation2, all 20 under the anchor rule', 'main', 'kc_soma/validation2/on',
            '', 'validation2'),
    Reading('apl16/on', 'the APL16 panel, control flies', 'main', 'kc_soma/apl16/on', 'apl16/on', 'apl16'),
    Reading('apl16/off', 'the APL16 panel, APL output blocked (TNT)', 'main', 'kc_soma/apl16/off', 'apl16/off', 'apl16'),
    Reading('cmix', 'the control mixtures (held out)', 'beside', 'kc_soma/cmix/on', 'cmix', 'mixtures'),
    Reading('kmix', 'the kiwi mixtures (beside)', 'beside', 'kc_soma/kmix/on', 'kmix', 'mixtures'),
    Reading('megamat/kc_soma', "megamat's KC somata, 17 odors", 'megamat', 'kc_soma/megamat/on', 'megamat/kc_soma',
            'megamat'),
    Reading('megamat/kc_soma/no_aa', "megamat's KC somata without aa, 16 odors", 'megamat', 'kc_soma/megamat/on',
            'megamat/kc_soma', 'megamat'),
    Reading('megamat/kc_claw', "megamat's KC claws (beside)", 'megamat', 'kc_claw/megamat/on', 'megamat/kc_claw',
            'megamat'),
    Reading('megamat/kc_soma/fifth', "megamat's KC somata with the fifth soma fly (beside; read once)", 'megamat',
            'kc_soma/megamat/on', 'megamat/kc_soma', 'megamat'),
)
READING_BY_NAME: Dict[str, Reading] = {r.name: r for r in READINGS}
MAIN_READINGS: Tuple[str, ...] = tuple(r.name for r in READINGS if r.role == 'main')
BESIDE_READINGS: Tuple[str, ...] = tuple(r.name for r in READINGS if r.role == 'beside')
MEGAMAT_READINGS: Tuple[str, ...] = tuple(r.name for r in READINGS if r.role == 'megamat')
ALL20_RULE: Dict[str, str] = {'validation2/all20/scale_per_fly': 'scale_per_fly', 'validation2/all20/anchor': 'anchor'}
# readings whose saved own halves this reader may take as its own (APL off's saved halves had their curve set on a
# paired half of the control flies, OPEN_POINTS 'apl16_off_curve')
SAVED_OWN_OK: Dict[str, bool] = {r.name: r.name != 'apl16/off' for r in READINGS}
# readings read once only (the fifth soma fly is in no recorded population a FlyCache can hold)
ONCE_ONLY: Tuple[str, ...] = ('megamat/kc_soma/fifth',)
SET_NAMES: Tuple[str, ...] = ('nine', 'grid_a31p4', 'grid_a314', 'grid_a1000')
GRID_RUNG: Dict[str, float] = {'grid_a31p4': 31.4088, 'grid_a314': 314.0, 'grid_a1000': 1000.0}
# the identities' rows of the entry's table: (reading, E150's or E151's summary file, its row keys, the entry's values)
TABLE_ROWS: Tuple[Tuple[str, str, Dict[str, str], Tuple[float, float]], ...] = (
    ('validation2/k', E150, dict(key='kc_soma/validation2/on'), (0.90, 0.72)),
    ('validation2/i', E151, dict(set='i', odors='own'), (0.48, -0.40)),
    ('validation2/j', E151, dict(set='j', odors='own'), (0.42, -0.08)),
    ('validation2/all20/scale_per_fly', E151, dict(set='all20', odors='scale_per_fly'), (0.56, -0.00)),
    ('validation2/all20/anchor', E151, dict(set='all20', odors='anchor'), (0.88, 0.82)),
    ('apl16/on', E150, dict(key='kc_soma/apl16/on'), (0.42, -0.50)),
    ('apl16/off', E150, dict(key='kc_soma/apl16/off'), (0.20, -0.47)),
    ('cmix', E150, dict(key='kc_soma/cmix/on'), (-0.58, -0.75)),
    ('kmix', E150, dict(key='kc_soma/kmix/on'), (0.93, 0.85)),
)
# E143's count table's keys -> this experiment's readings (identity 1)
E143_COUNT_KEYS: Dict[str, str] = {
    'apl16/apl16/on': 'apl16/on', 'apl16/apl16/off': 'apl16/off', 'mixtures/kmix/on': 'kmix',
    'mixtures/cmix/on': 'cmix', 'validation2/validation2/on': 'validation2/k', 'pn_dendrite/megamat/on':
    'megamat/pn_dendrite', 'pn_bouton/megamat/on': 'megamat/pn_bouton', 'kc_claw/megamat/on': 'megamat/kc_claw',
    'kc_soma/megamat/on': 'megamat/kc_soma'}
# E143's settings its count read on the APL16 panel that E152's views do not hold (read here by E143's read path)
E135_ON_APL16: Tuple[str, ...] = ('E135:R1', 'E135:rung', 'E135:imposed')


# ---------------------------------------------------------------------------
# small helpers

def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def results_dir() -> Path:
    """<shared>/results/E169_flies_per_half/ (created); DIRS['results'] in tests."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E169_flies_per_half/[<part>/] (created); DIRS['local'] in tests."""
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def _shared(*parts: str) -> Path:
    return H.shared_dir() / Path(*parts)


def _safe(s: str) -> str:
    return str(s).replace(':', '__').replace('/', '_')


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        v = float(x)
        return None if not math.isfinite(v) else v
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, Path):
        return str(x)
    return x


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1) + '\n')
    os.replace(tmp, path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def sub_name(idx: Sequence[int]) -> str:
    return 'sub:' + '-'.join(str(int(i)) for i in sorted(idx))


def _modules():
    """(E143, E150, E151, E152, E154, E158) modules, imported once."""
    if 'mods' not in _C:
        from experiments import E143_megamat_fly_sampling as m143
        from experiments import E150_heldout_panels_calyx as m150
        from experiments import E151_validation2_other_flies as m151
        from experiments import E152_odor_sampling as m152
        from experiments import E154_sharing_level_pattern as m154
        from experiments import E158_calyx_released_panels as m158
        _C['mods'] = SimpleNamespace(E143=m143, E150=m150, E151=m151, E152=m152, E154=m154, E158=m158)
    return _C['mods']


# ---------------------------------------------------------------------------
# the calyx-only sets

def sets() -> Dict[str, Tuple[Tuple[str, ...], Tuple[str, ...]]]:
    """The calyx-only sets: 'nine' (E150's SETS['inhadd1000'], on T) and the grid's eight cells at each rung of the
    additive term (E158's CELLS by pn_inhadd, in the lock's order, on all eight wirings), each (members, wirings)."""
    if 'sets' not in _C:
        M = _modules()
        out = {'nine': (tuple(M.E150.SETS['inhadd1000']), T_WIRINGS)}
        for s, a in GRID_RUNG.items():
            out[s] = (tuple(c.name for c in M.E158.CELLS if abs(c.pn_inhadd - a) < 1e-6), WIRINGS)
        _C['sets'] = out
    return _C['sets']


# the family alone on T, read through the nine's tables (the read-once check)
EXTRA_SETS: Dict[str, Tuple[Tuple[str, ...], Tuple[str, ...]]] = {'_family': ((FAMILY,), T_WIRINGS)}


def all_sets() -> Dict[str, Tuple[Tuple[str, ...], Tuple[str, ...]]]:
    return {**sets(), **EXTRA_SETS}


def set_members(set_name: str) -> Tuple[str, ...]:
    return all_sets()[set_name][0]


def set_wirings(set_name: str) -> Tuple[str, ...]:
    return all_sets()[set_name][1]


def source_of(set_name: str) -> str:
    """'grid' for the grid's sets (E158's tables and runs), else 'nine' (E152's and E148's tables, the saved settings'
    runs)."""
    return 'grid' if str(set_name).startswith('grid') else 'nine'


# ---------------------------------------------------------------------------
# the draws and the statistics (pure; tested on planted values)

def n_divisions(n: int, k: int) -> int:
    """The number of divisions of n flies into two disjoint halves of k (unordered)."""
    if k < 1 or 2 * k > n:
        return 0
    return math.comb(n, k) * math.comb(n - k, k) // 2


def all_divisions(n: int, k: int) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """Every division of n flies into two disjoint halves of k, each unordered pair once (half a the one with the
    lowest fly), in lexicographic order of (a, b)."""
    out = []
    for a in itertools.combinations(range(n), k):
        rest = [i for i in range(n) if i not in a]
        for b in itertools.combinations(rest, k):
            if a < b:
                out.append((tuple(a), tuple(b)))
    return out


def divisions(n: int, k: int, n_draws: int = N_DRAWS, seed: int = DRAW_SEED
              ) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """Two disjoint halves of k of n flies: every division (`all_divisions`) where there are at most `n_draws`,
    otherwise E143's `disjoint_halves(n, k, n_draws, seed)` (each draw a permutation of the flies, its first k one half
    and its next k the other; draws may repeat)."""
    if n_divisions(n, k) <= n_draws:
        return all_divisions(n, k)
    return _modules().E143.disjoint_halves(n, k, n_draws, seed)


def own_splits(n: int, k: int, n_splits: int = N_OWN_SPLITS, seed: int = OWN_SEED
               ) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """The splits read by each half's own flies at a size: every division where there are at most `n_splits`, otherwise
    `n_splits` distinct divisions drawn without replacement (np.random.default_rng(seed)), each drawn as a permutation
    of the flies (its first k one half, its next k the other) until `n_splits` distinct ones are held."""
    if n_divisions(n, k) <= n_splits:
        return all_divisions(n, k)
    rng = np.random.default_rng(seed)
    out, seen = [], set()
    while len(out) < n_splits:
        p = rng.permutation(n)
        a, b = tuple(sorted(int(i) for i in p[:k])), tuple(sorted(int(i) for i in p[k:2 * k]))
        key = (min(a, b), max(a, b))
        if key not in seen:
            seen.add(key)
            out.append(key)
    return out


def consistency_draws(va: np.ndarray, vb: np.ndarray) -> np.ndarray:
    """Per draw (row), Spearman rho over the members (columns) between the values against half a and half b; NaN where
    fewer than three members are finite in both or one side is constant (scipy's, ties averaged)."""
    from scipy import stats
    va, vb = np.atleast_2d(np.asarray(va, dtype=float)), np.atleast_2d(np.asarray(vb, dtype=float))
    if va.size and np.isfinite(va).all() and np.isfinite(vb).all() and va.shape[1] >= 3:
        ra, rb = stats.rankdata(va, axis=1), stats.rankdata(vb, axis=1)
        return _row_corr(ra, rb)
    out = np.full(va.shape[0], np.nan)
    for i in range(va.shape[0]):
        ok = np.isfinite(va[i]) & np.isfinite(vb[i])
        if ok.sum() < 3 or np.ptp(va[i][ok]) == 0 or np.ptp(vb[i][ok]) == 0:
            continue
        out[i] = float(stats.spearmanr(va[i][ok], vb[i][ok])[0])
    return out


def _row_corr(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Row-wise Pearson correlation of two finite arrays (NaN where a row is constant)."""
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean(axis=1, keepdims=True)
    den = np.sqrt((a ** 2).sum(axis=1) * (b ** 2).sum(axis=1))
    with np.errstate(invalid='ignore', divide='ignore'):
        r = (a * b).sum(axis=1) / den
    return np.where(den > 0, np.clip(r, -1.0, 1.0), np.nan)


def least(rho: Sequence[float]) -> float:
    """E150's least: the minimum, or the LEAST_PERCENTILE-th percentile with more than SPLITS_ALL_MAX draws."""
    r = np.asarray(rho, dtype=float)
    r = r[np.isfinite(r)]
    if not len(r):
        return np.nan
    return float(np.percentile(r, LEAST_PERCENTILE)) if len(r) > SPLITS_ALL_MAX else float(r.min())


def decided_at_size(median: float, least_: float) -> bool:
    """"Decided at a size": DECIDED_MEDIAN or more at the median and DECIDED_LEAST or more at the least (E150's)."""
    return bool(np.isfinite(median) and np.isfinite(least_) and median >= DECIDED_MEDIAN and least_ >= DECIDED_LEAST)


def summary(rho: Sequence[float]) -> dict:
    """{'n', 'median', 'least', 'decided'} of a size's draws."""
    r = np.asarray(rho, dtype=float)
    f = r[np.isfinite(r)]
    med = float(np.median(f)) if len(f) else np.nan
    lst = least(f)
    return dict(n=int(len(r)), n_finite=int(len(f)), median=med, least=lst, decided=decided_at_size(med, lst))


def signal_noise(va: np.ndarray, vb: np.ndarray) -> Tuple[float, float]:
    """The parts at one size: (signal, noise). The signal is the covariance over the members (ddof 1) between the
    values against half a and half b, averaged over the draws; the noise is the variance over the members within a half
    (ddof 1; the mean of half a's and half b's), averaged over the draws, less the signal. Members not finite in a draw
    are left out of that draw."""
    va, vb = np.atleast_2d(np.asarray(va, dtype=float)), np.atleast_2d(np.asarray(vb, dtype=float))
    if va.size and np.isfinite(va).all() and np.isfinite(vb).all() and va.shape[1] >= 3:
        m = va.shape[1]
        ca, cb = va - va.mean(axis=1, keepdims=True), vb - vb.mean(axis=1, keepdims=True)
        sig = float(np.mean((ca * cb).sum(axis=1) / (m - 1)))
        var = float(np.mean(0.5 * ((ca ** 2).sum(axis=1) + (cb ** 2).sum(axis=1)) / (m - 1)))
        return sig, var - sig
    cov, var = [], []
    for i in range(va.shape[0]):
        ok = np.isfinite(va[i]) & np.isfinite(vb[i])
        if ok.sum() < 3:
            continue
        a, b = va[i][ok], vb[i][ok]
        cov.append(float(np.cov(a, b, ddof=1)[0, 1]))
        var.append(0.5 * (float(np.var(a, ddof=1)) + float(np.var(b, ddof=1))))
    if not cov:
        return np.nan, np.nan
    s = float(np.mean(cov))
    return s, float(np.mean(var)) - s


def rule_consistency(signal: float, noise: float, k0: int, k: Sequence[int]) -> np.ndarray:
    """The rule's consistency at sizes `k` from parts taken at halves of k0: S / (S + noise * k0 / k); NaN where the
    signal is not positive."""
    k = np.asarray(k, dtype=float)
    if not (np.isfinite(signal) and np.isfinite(noise)) or signal <= 0:
        return np.full(k.shape, np.nan)
    return signal / (signal + noise * float(k0) / k)


def need_of(signal: float, noise: float, k0: int = PARTS_HALF) -> float:
    """The flies to a half at which the rule gives TARGET_RHO: NEED_FACTOR times the noise of one fly (noise * k0) over
    the signal; inf where the signal is not positive ("no gain with number"), NaN where the parts are not finite. A
    noise that is not positive gives a need of 0 (any number of flies)."""
    if not (np.isfinite(signal) and np.isfinite(noise)):
        return np.nan
    if signal <= 0:
        return np.inf
    return max(0.0, NEED_FACTOR * noise * float(k0) / signal)


def lower_bound(var_all: float, noise: float, k0: int = PARTS_HALF) -> float:
    """Megamat's lower bound: the need with the signal replaced by the variance over the set of the values against all
    the flies (`var_all`)."""
    return need_of(var_all, noise, k0)


def need_whole(need: float) -> float:
    """A need in whole flies to a half (rounded up); inf and NaN kept."""
    return float(math.ceil(need - 1e-12)) if np.isfinite(need) else need


# ---------------------------------------------------------------------------
# the names (descriptions; no class of record)

NAMES: Dict[str, str] = {
    'decided_at_size': f'"decided at a size": {DECIDED_MEDIAN:g} or more at the median and {DECIDED_LEAST:g} or more at '
                       "the least (E150's)",
    'rises_with_number': f"\"rises with number\": the consistency at a reading's largest half exceeds that at halves of "
                         f"2 by {RISES_BY:g} or more at the median",
    'follows_rule': f'"follows the rule": the parts taken at halves of 2 give the measured consistency at every larger '
                    f'size within {RULE_TOL:g}',
    'four_flies_can_say': f'"four flies can say it" (a reading): {FOUR_SHARE:g} or more of its subsets of four give a '
                          f"need within a factor of {FOUR_FACTOR:g} of the reading's own",
    'within_reach': f'megamat "within reach": its need is {WITHIN_REACH_MAX} to a half or fewer over its whole range',
    'at_the_edge': f'megamat "at the edge": {AT_EDGE[0]} or {AT_EDGE[1]}',
    'out_of_reach': f'megamat "out of reach": its lower bound is {OUT_OF_REACH_LB} or more',
    'no_gain_with_number': 'megamat "no gain with number": its signal is not positive anywhere in its range',
    'not_told_by_four_flies': 'megamat otherwise "not told by four flies"',
    'note': 'descriptions only: no class of record is made or changed by them',
}


def rises_with_number(curve: pd.DataFrame) -> Optional[bool]:
    """"Rises with number": the median at the reading's largest half exceeds that at halves of 2 by RISES_BY or more
    (`curve`: rows 'half', 'median'); None with one size only."""
    c = curve.sort_values('half')
    if len(c) < 2 or 2 not in set(c['half']):
        return None
    two = float(c.loc[c['half'] == 2, 'median'].iloc[0])
    big = float(c['median'].iloc[-1])
    if not (np.isfinite(two) and np.isfinite(big)):
        return None
    return bool(big - two >= RISES_BY)


def follows_rule(curve: pd.DataFrame, signal: float, noise: float, k0: int = PARTS_HALF) -> Optional[bool]:
    """"Follows the rule": the parts taken at halves of k0 give the measured median consistency at every larger size
    within RULE_TOL; None with no larger size or no positive signal."""
    c = curve[curve['half'] > k0].sort_values('half')
    if not len(c) or not np.isfinite(signal) or signal <= 0:
        return None
    pred = rule_consistency(signal, noise, k0, c['half'].to_numpy())
    meas = c['median'].to_numpy(dtype=float)
    ok = np.isfinite(pred) & np.isfinite(meas)
    if not ok.any():
        return None
    return bool(np.all(np.abs(pred[ok] - meas[ok]) <= RULE_TOL))


def within_factor(a: float, b: float, factor: float = FOUR_FACTOR) -> bool:
    """Two needs within a factor of each other: both inf (no gain with number), or both finite and positive with
    max / min at most `factor` (both 0 counts as within)."""
    if not (np.isfinite(a) or np.isfinite(b)):
        return bool(np.isinf(a) and np.isinf(b))
    if not (np.isfinite(a) and np.isfinite(b)):
        return False
    if a <= 0 and b <= 0:
        return True
    if a <= 0 or b <= 0:
        return False
    return bool(max(a, b) / min(a, b) <= factor)


def four_flies_can_say(subset_needs: Sequence[float], own_need: float) -> bool:
    """"Four flies can say it": FOUR_SHARE or more of the subsets of four give a need within a factor of FOUR_FACTOR of
    the reading's own (`within_factor`; a NaN need counts as not within)."""
    n = list(subset_needs)
    if not n:
        return False
    return bool(np.mean([within_factor(float(x), float(own_need)) if np.isfinite(x) or np.isinf(x) else False
                         for x in n]) >= FOUR_SHARE)


def megamat_name(needs: Sequence[float], lower: float, signals: Sequence[float]) -> str:
    """Megamat's name from its needs over its whole range (its own first), its lower bound and its signals over the
    range, in this order: "no gain with number" (no positive signal anywhere in the range), "out of reach" (lower bound
    OUT_OF_REACH_LB or more), "within reach" (every need WITHIN_REACH_MAX or fewer), "at the edge" (every need at most
    AT_EDGE's top, one of them in AT_EDGE), else "not told by four flies"."""
    s = np.asarray(list(signals), dtype=float)
    if not len(s) or not np.any(s[np.isfinite(s)] > 0):
        return 'no gain with number'
    if np.isfinite(lower) and lower >= OUT_OF_REACH_LB or np.isinf(lower):
        return 'out of reach'
    n = np.array([need_whole(float(x)) for x in needs], dtype=float)
    if len(n) and np.all(np.isfinite(n)) and np.all(n <= WITHIN_REACH_MAX):
        return 'within reach'
    if len(n) and np.all(np.isfinite(n)) and np.all(n <= max(AT_EDGE)):
        return 'at the edge'
    return 'not told by four flies'


OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20): it stops at the lock.',
    'b': 'Out of reach (1 in 4): twenty flies or more would be needed, and 18 exist if every older fly could be read; '
         'asking Remy is not supported on this count.',
    'c': "No gain with number (1 in 4): on strength the calyx settings do not differ at megamat's somata by more than "
         "its flies' noise at any number; (b)'s conclusion by another route.",
    'a': "Within reach (1 in 10): megamat's need is within reach, and four flies can say it at the readings where that "
         'was checked; asking Remy for the older flies\' traces is supported on this count, and goes to Tom with the '
         'caveats named.',
    'd': "Not told by four flies (7 in 20): megamat's own flies cannot give the number; the other soma readings' needs "
         'over the calyx-only sets are given as stand-ins and as a description, and the decision stays open.',
    'e': 'Beside: whether the readings with many flies rise with number and follow the rule.',
    'f': 'Beside: whether the views that decide do so at 2 or 3 flies to a half.',
    'g': 'Beside: megamat with aa, with the fifth soma fly, and at its claws.',
    'h': "Beside: the APL16 panel's halves drawn by fly and not by recording.",
    'i': 'Beside: the need against the flies per odor of the older flies.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'b', 'c', 'a', 'd')


def outcome(identity_passed: bool, megamat: str, four_flies_elsewhere: Mapping[str, bool]) -> str:
    """The first of (z), (b), (c), (a), (d) that applies, from the identities, megamat's name (on strength over the nine
    at its 16 odors) and "four flies can say it" at the readings where part K checked it: (a) needs "within reach"
    and four flies saying it at every such reading; "at the edge", or "within reach" where they do not, is (d)."""
    if not identity_passed:
        return 'z'
    if megamat == 'out of reach':
        return 'b'
    if megamat == 'no gain with number':
        return 'c'
    if megamat == 'within reach' and four_flies_elsewhere and all(four_flies_elsewhere.values()):
        return 'a'
    return 'd'


# ---------------------------------------------------------------------------
# the readings' flies, odors, tables and the errors

def is_all20(reading: str) -> bool:
    return reading in ALL20_RULE


def reading_flies(reading: str) -> Tuple[str, ...]:
    """A reading's flies in its reference's order: E152's (E148's at megamat), E151's all 20; the fifth soma fly appended
    for 'megamat/kc_soma/fifth'."""
    M = _modules()
    if is_all20(reading):
        return tuple(M.E151.all20_flies())
    fl = tuple(str(f) for f in M.E152.table_of(READING_BY_NAME[reading].table).flies)
    if reading == 'megamat/kc_soma/fifth':
        fl = fl + (fifth_fly_name(),)
    return fl


def reading_odors(reading: str) -> Tuple[str, ...]:
    """A reading's odors (E152's; all 22 of validation2 for all 20 flies)."""
    M = _modules()
    if is_all20(reading):
        return tuple(M.E151.reading_odors(M.E151.ALL20))
    tab = READING_BY_NAME[reading].table if reading in READING_BY_NAME else reading
    return tuple(M.E152.table_of(tab).odors)


# beside megamat's 16 odors by E143's rule, the 16 by E152's part view (no name; ruling megamat_16_odors): a reading of
# this experiment's own, outside the lock's READINGS
PART16 = 'megamat/kc_soma/part16'
READING_BY_NAME[PART16] = Reading(PART16, "megamat's KC somata on 16 odors by E152's part view (beside, no name)",
                                  'megamat', 'kc_soma/megamat/on', 'megamat/kc_soma', 'megamat')
SAVED_OWN_OK[PART16] = True


def part_view_odors(reading: str) -> Optional[Tuple[str, ...]]:
    """The odors of E152's part view for PART16 (all but aa), else None."""
    if reading == PART16:
        return tuple(o for o in reading_odors(reading) if o != WITHOUT_ODOR)
    return None


def kept_odors(reading: str) -> Optional[Tuple[str, ...]]:
    """The odors whose entries are kept where an odor is left out ('megamat/kc_soma/no_aa': all but aa), else None."""
    if reading == 'megamat/kc_soma/no_aa':
        return tuple(o for o in reading_odors(reading) if o != WITHOUT_ODOR)
    return None


def fifth_fly_name() -> str:
    """The fifth soma fly (the same-fly recording's somata, E143's lock)."""
    lock = json.loads((H.HERE / 'experiments' / 'E143_lock.json').read_text())
    return str(lock['recordings']['kc_soma/megamat/same_fly']['flies'][0])


def sizes_of(reading: str) -> List[int]:
    """The sizes of a half a reading's flies allow: 2 to floor(n / 2) (1 too where n is 2 or 3)."""
    n = len(reading_flies(reading))
    return list(range(1 if n < 4 else 2, n // 2 + 1))


def table(reading: str, set_name: str):
    """The saved parts of a (non-all-20) reading over a set: E152's table (E148's at megamat) for the nine, E158's for
    the grid; the fifth soma fly's parts appended to the flies' for 'megamat/kc_soma/fifth' (E143's `_extra_fly_parts`
    rule)."""
    key = ('table', reading, source_of(set_name))
    if key in _C:
        return _C[key]
    M = _modules()
    tab = READING_BY_NAME[reading].table if reading in READING_BY_NAME else reading
    t = M.E152.table_of(tab) if source_of(set_name) == 'nine' else M.E158.table(tab)
    if reading == 'megamat/kc_soma/fifth':
        t = _with_fifth(t)
    _C[key] = t
    return t


def _with_fifth(t):
    """A megamat somata table with the fifth soma fly's parts appended (E143's `_extra_fly_parts`: E134's reading of the
    same-fly recording, the reference's odors and breadth bins)."""
    from data_prep import stage_population_data as D
    from experiments import E134_population_baseline as B
    from kcq import population_fit as PF
    pop = D.load_population('kc_soma', 'megamat', 'same_fly')
    fp = PF.fly_populations(pop)
    if len(fp) != 1:
        raise RuntimeError(f'kc_soma same_fly: {len(fp)} flies')
    odors = list(t.odors)
    v = PF.population_views(fp[0], odors, B.breadth_edges(len(odors)), list(t.fly_parts))
    name = fifth_fly_name()
    fparts = {}
    for q, df in t.fly_parts.items():
        row = v[q].reindex(df.columns).to_numpy(dtype=float) if q in v else np.full(df.shape[1], np.nan)
        fparts[q] = pd.concat([df, pd.DataFrame([row], index=[name], columns=df.columns)])
    return SimpleNamespace(fly_parts=fparts, model_parts=t.model_parts, rows=t.rows, flies=list(t.flies) + [name],
                           odors=t.odors)


def _weights(n: int, idx: Sequence[int]) -> np.ndarray:
    w = np.zeros(n)
    w[list(idx)] = 1.0 / len(idx)
    return w


def errors_of(fly_parts: Mapping[str, pd.DataFrame], rows: Mapping[str, pd.DataFrame], odors: Sequence[str],
              w: Optional[np.ndarray], keep: Optional[Sequence[str]] = None,
              part_view: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Every row's errors against a reference (the flies' mean weighted by `w`, a half's; all the flies' one-fly units):
    columns strength, pattern (E154's `part_split`), sharing, breadth and all (the root mean square of strength, sharing
    and breadth, E136's 'error'). With `keep`, strength by E143's rule for leaving the other odors' entries out (E152's
    `_without_errors`)."""
    M = _modules()
    sp = M.E154.part_split(fly_parts, rows, list(odors), w, True)
    out = pd.DataFrame(index=sp.index)
    for v in ('strength', 'pattern', 'sharing', 'breadth'):
        out[v] = sp[v].to_numpy(dtype=float) if v in sp.columns else np.nan
    out['all'] = np.sqrt(np.mean(np.square(out[['strength', 'sharing', 'breadth']].to_numpy(dtype=float)), axis=1))
    if keep is not None:
        wo = M.E152._without_errors(SimpleNamespace(fly_parts=fly_parts), rows, list(keep), w)
        out['strength'] = wo['strength'].reindex(out.index).to_numpy(dtype=float)
    if part_view is not None:
        pv = M.E152.part_view(fly_parts, rows, list(part_view), views=('strength',), mode='own', fly_weights=w)
        out['strength'] = pv.errors['strength'].reindex(out.index).to_numpy(dtype=float)
    return out


def _half_rows(t, half: str, names: Optional[Sequence[str]] = None) -> Optional[Dict[str, pd.DataFrame]]:
    """The model's rows of one saved half ('all' or 'sub:...' or E158's APL16 'p<j><a|b>'), indexed (name, wiring);
    None if the table has none."""
    lev = t.rows.get_level_values('half')
    sel = np.asarray(lev == half)
    if names is not None:
        sel &= np.asarray(t.rows.get_level_values('name').isin(list(names)))
    if not sel.any():
        return None
    out = {}
    for q, df in t.model_parts.items():
        x = df[sel]
        out[q] = x.set_axis(x.index.droplevel('half'), axis=0)
    return out


def saved_halves(reading: str, set_name: str) -> Dict[Tuple[int, ...], str]:
    """The halves a reading's table holds by their own reading: indices -> the row label ('sub:<indices>'; E158's APL16
    rows 'p<j><a|b>' by E134's paired splits)."""
    key = ('saved_halves', reading, set_name)
    if key in _C:
        return _C[key]
    if is_all20(reading) or reading in ONCE_ONLY or (source_of(set_name) == 'grid' and
                                                      READING_BY_NAME[reading].table in grid_saved_off()):
        _C[key] = {}
        return {}
    t = table(reading, set_name)
    out: Dict[Tuple[int, ...], str] = {}
    labels = sorted(set(str(h) for h in t.rows.get_level_values('half')))
    for h in labels:
        if h.startswith('sub:'):
            out[tuple(int(i) for i in h[4:].split('-'))] = h
    tab = READING_BY_NAME[reading].table
    if source_of(set_name) == 'grid' and tab in ('apl16/on', 'apl16/off'):
        sp = _modules().E158.apl16_paired_splits()
        for j, s in enumerate(sp):
            for hi, hn in enumerate(('a', 'b')):
                lab = f'p{j}{hn}'
                if lab in labels:
                    out.setdefault(tuple(sorted(int(i) for i in s[tab][hi])), lab)
    _C[key] = out
    return out


def grid_saved_off() -> Tuple[str, ...]:
    """The tables (E152's reading names) whose grid identity missed (identity_grid.json): their saved grid halves are
    not used, and every half of the grid is read here (ruling grid_identity)."""
    if 'grid_off' not in _C:
        p = results_dir() / 'identity_grid.json'
        rec = json.loads(p.read_text()) if p.exists() else {}
        _C['grid_off'] = tuple(sorted(t for t, ok in (rec.get('passed_by_table') or {}).items() if not ok))
    return _C['grid_off']


def _set_rows_index(set_name: str) -> pd.MultiIndex:
    mem, wir = all_sets()[set_name]
    return pd.MultiIndex.from_tuples([(m, w) for m in mem for w in wir], names=['name', 'wiring'])


def once_errors(reading: str, set_name: str, half: Optional[Sequence[int]]) -> pd.DataFrame:
    """Every (member, wiring) row's errors against a half (indices; None all the flies), the model read once by all the
    reading's flies (E143's shortcut): the table's 'all' rows (validation2's six as scored, E134's reading); all 20
    flies through E151's reading (`_all20_once`)."""
    hk = None if half is None else tuple(sorted(int(i) for i in half))
    key = ('once', reading, set_name, hk)
    if key in _C:
        return _C[key]
    if is_all20(reading):
        out = _all20_once_fast(reading, set_name, hk) if ALL20_FAST else _all20_once(reading, set_name, hk)
    else:
        t = table(reading, set_name)
        rows = _half_rows(t, 'all', set_members(set_name))
        if rows is None:
            raise RuntimeError(f'{reading} {set_name}: no read-once rows saved')
        w = None if hk is None else _weights(len(t.flies), hk)
        out = errors_of(t.fly_parts, rows, t.odors, w, kept_odors(reading), part_view_odors(reading))
    out = out.reindex(_set_rows_index(set_name))
    _C[key] = out
    return out


def own_errors(reading: str, set_name: str, half: Sequence[int], read: bool = True) -> pd.DataFrame:
    """Every (member, wiring) row's errors against a half (indices) read by the half's own flies (the curve, the noise
    and the criterion from the half's flies), in all the reading's flies' one-fly units: the saved own reading where
    the reading's tables hold the half (SAVED_OWN_OK), else this experiment's reader (`read_own_halves`, kept in
    outputs/.../own/; with `read` False a missing half is NaN)."""
    hk = tuple(sorted(int(i) for i in half))
    key = ('own', reading, set_name, hk)
    if key in _C:
        return _C[key]
    if reading in ONCE_ONLY:
        raise ValueError(f'{reading} is read once only')
    if is_all20(reading):
        out = _all20_own(reading, set_name, hk, read)
    else:
        t = table(reading, set_name)
        lab = saved_halves(reading, set_name).get(hk) if SAVED_OWN_OK[reading] else None
        rows = _half_rows(t, lab, set_members(set_name)) if lab is not None else None
        idx = _set_rows_index(set_name)
        if rows is None or len(rows[next(iter(rows))].index.intersection(idx)) < len(idx):
            try:
                rows = own_rows(reading, set_name, hk, read)
            except Exception as e:
                if len(hk) != 1:
                    raise
                print(f'E169 {reading} {set_name} {hk}: a single fly read by its own flies failed '
                      f'({type(e).__name__}: {e}); read once and marked', flush=True)
                _C.setdefault('single_fly_once', []).append(hk)
                out = once_errors(reading, set_name, hk)
                _C[key] = out
                return out
        out = errors_of(t.fly_parts, rows, t.odors, _weights(len(t.flies), hk), kept_odors(reading),
                        part_view_odors(reading)) if rows else None
        out = out.reindex(idx) if out is not None else pd.DataFrame(np.nan, index=idx, columns=list(VIEWS))
    _C[key] = out
    return out


def set_values(err: pd.DataFrame, set_name: str, view: str) -> pd.Series:
    """Each member's value: the mean over the set's wirings of each wiring's error on `view` (NaN unless all are read)."""
    mem, wir = all_sets()[set_name]
    x = err[view].unstack('wiring').reindex(index=list(mem), columns=list(wir))
    return x.mean(axis=1).where(x.notna().all(axis=1))


def values(reading: str, set_name: str, halves: Sequence[Tuple[Sequence[int], Sequence[int]]], mode: str,
           views: Sequence[str] = ('strength',), read: bool = True) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """Per view, (va, vb): draws x members, each member's value against half a and half b of each draw, read once
    (`once_errors`) or by each half's own flies (`own_errors`)."""
    f = once_errors if mode == 'once' else (lambda r, s, h: own_errors(r, s, h, read))
    out = {v: ([], []) for v in views}
    for a, b in halves:
        ea, eb = f(reading, set_name, a), f(reading, set_name, b)
        for v in views:
            out[v][0].append(set_values(ea, set_name, v).to_numpy(dtype=float))
            out[v][1].append(set_values(eb, set_name, v).to_numpy(dtype=float))
    return {v: (np.array(a), np.array(b)) for v, (a, b) in out.items()}


def all_values(reading: str, set_name: str, view: str = 'strength') -> pd.Series:
    """Each member's value against all the reading's flies (read once)."""
    return set_values(once_errors(reading, set_name, None), set_name, view)


# ---------------------------------------------------------------------------
# all 20 of validation2's flies (E151's reading under E137's two rules)

# all 20 read once through `_all20_once_fast` (the same values; `all20_fast_check` before part S)
ALL20_FAST = True


def _all20_target(reading: str, half: Optional[Tuple[int, ...]]):
    M = _modules()
    return M.E151.set_reading(M.E151.ALL20, half=half, rule=ALL20_RULE[reading])


def _all20_run_parts(set_name: str, member: str, wiring: str, rule: str) -> Optional[dict]:
    """One run's parts read once by all 20 flies that do not depend on the half (kcq.population_fit's
    `reference_views` under E137's partial reference): the parts other than strength and breadth, the raw strength
    parts, and each fly's breadth on the odors it was given in its own bins; every part aligned to the full
    reference's entries. None where the run is not saved."""
    from kcq import population_fit as PF
    M = _modules()
    key = ('all20_runparts', source_of(set_name), member, wiring, rule)
    if key in _C:
        return _C[key]
    pop = _all20_population(set_name, member, wiring)
    if pop is None:
        _C[key] = None
        return None
    full = M.E151.set_reference(M.E151.ALL20, rule=rule)
    lack = [o for o in full.odors if o not in pop.values.columns]
    if lack:
        raise ValueError(f'the model lacks {lack}')
    other = [q for q in full.parts if q not in PF.STRENGTH_PARTS and q != 'breadth/bins']
    fixed = PF.population_views(pop, full.odors, full.breadth_edges, other)
    out = dict(fixed={q: np.asarray(fixed[q].reindex(full.mean[q].index), dtype=float) for q in other if q in fixed},
               raw={}, bfly={})
    for q in [q for q in PF.STRENGTH_PARTS if q in full.parts]:
        if q == 'strength/mean' and not pop.graded:
            continue
        out['raw'][q] = np.asarray(PF._strength_raw(pop, full.odors, q).reindex(full.mean[q].index), dtype=float)
    if 'breadth/bins' in full.parts:
        nb = len(full.mean['breadth/bins'])
        for f in full.flies:
            od = full.fly_odors[f]
            if pop.values.reindex(columns=od).isna().all(axis=0).any():
                out['bfly'][f] = np.full(nb, np.nan)
            else:
                out['bfly'][f] = PF.breadth_counts(pop.responds.reindex(columns=od), full.fly_breadth_edges[f]
                                                   ).to_numpy(dtype=float)
    out['anchor_mean'] = {}
    if full.partial == 'anchor':
        for q, x in out['raw'].items():
            xs = pd.Series(x, index=full.mean[q].index)
            out['anchor_mean'][q] = (float(np.mean(xs.reindex(list(full.anchor)).to_numpy(dtype=float)))
                                     if len(full.anchor) else np.nan)
    _C[key] = out
    return out


def _all20_once_fast(reading: str, set_name: str, half: Optional[Tuple[int, ...]]) -> pd.DataFrame:
    """`_all20_once` computed at once over a set's rows (the same values: kcq.population_fit's `reference_views` under
    E137's partial reference, whose only parts that depend on the half are the 'fly_scale' rule's strength scale and
    the breadth averaged over the half's flies; then `score_rows`, as `score_views` scores). Checked against
    `_all20_once` by `all20_fast_check`."""
    from kcq import population_fit as PF
    rule = ALL20_RULE[reading]
    ref = _all20_target(reading, half).ref
    idx = _set_rows_index(set_name)
    rps = [_all20_run_parts(set_name, m, w, rule) for (m, w) in idx]
    have = np.array([rp is not None for rp in rps])
    arrays = {}
    for q, mq in ref.mean.items():
        nq = len(mq)
        A = np.full((len(idx), nq), np.nan)
        mu = np.asarray(mq, dtype=float)
        for i, rp in enumerate(rps):
            if rp is None:
                continue
            if q in rp['fixed']:
                A[i] = rp['fixed'][q]
            elif q in rp['raw']:
                x = rp['raw'][q]
                if ref.partial == 'anchor':
                    m = rp['anchor_mean'][q]
                    A[i] = x / m if np.isfinite(m) and m > 0 else np.nan
                else:
                    ok = np.isfinite(x) & np.isfinite(mu)
                    den = float(np.sum(x[ok] ** 2))
                    A[i] = x * (float(np.sum(x[ok] * mu[ok])) / den) if den > 0 else np.nan
            elif q == 'breadth/bins':
                A[i] = np.mean(np.array([rp['bfly'][f] for f in ref.flies]), axis=0)
        arrays[q] = A
    sc = PF.score_rows(arrays, {q: np.asarray(ref.mean[q], dtype=float) for q in arrays},
                       {q: ref.one_fly[q] for q in arrays})
    df = pd.DataFrame(index=idx, columns=list(VIEWS), dtype=float)
    for v in ('strength', 'sharing', 'breadth'):
        if f'view_{v}' in sc.columns:
            df[v] = np.where(have, sc[f'view_{v}'].to_numpy(dtype=float), np.nan)
    df['all'] = np.where(have, sc['error'].to_numpy(dtype=float), np.nan)
    df['pattern'] = np.nan
    return df


def all20_fast_check(set_name: str = 'nine', n_halves: int = 6, rows: int = 6) -> dict:
    """`_all20_once_fast` against `_all20_once` (E151's `score_population` per row) on the first rows of a set at
    halves of 2, 5 and 10 under both rules: the largest absolute difference."""
    d = 0.0
    sub = _set_rows_index(set_name)[:rows]
    for reading in ALL20_RULE:
        for k in (2, 5, 10):
            for a, b in divisions(20, k)[:max(1, n_halves // 2)]:
                for h in (a, b):
                    fast = _all20_once_fast(reading, set_name, h).loc[sub]
                    slow = _all20_once(reading, set_name, h, rows=sub).loc[sub]
                    for v in ('strength', 'sharing', 'breadth', 'all'):
                        x, y = fast[v].to_numpy(dtype=float), slow[v].to_numpy(dtype=float)
                        if (np.isfinite(x) != np.isfinite(y)).any():
                            return dict(set=set_name, largest_diff=np.inf, passed=False)
                        ok = np.isfinite(x)
                        if ok.any():
                            d = max(d, float(np.max(np.abs(x[ok] - y[ok]))))
    return dict(set=set_name, largest_diff=d, passed=bool(d <= READER_TOL))


def _all20_once(reading: str, set_name: str, half: Optional[Tuple[int, ...]],
                rows: Optional[Sequence[Tuple[str, str]]] = None) -> pd.DataFrame:
    """All 20 flies read once (E134's reading as scored: all 20 set the curve and the noise; E151's 'all' row), each
    run's views and errors against the half's part of E137's reference (E151's READING['all20']); `rows` a subset of
    the set's (member, wiring) rows (all by default)."""
    M = _modules()
    rd = _all20_target(reading, half)
    out_rows = []
    for (m, w) in (_set_rows_index(set_name) if rows is None else rows):
        pop = _all20_population(set_name, m, w)
        if pop is None:
            out_rows.append(dict(name=m, wiring=w))
            continue
        _, sc = M.E151.score_population(pop, rd.ref)
        out_rows.append(dict(name=m, wiring=w, strength=sc.views.get('strength'), sharing=sc.views.get('sharing'),
                             breadth=sc.views.get('breadth'), all=sc.error))
    df = pd.DataFrame(out_rows).set_index(['name', 'wiring'])
    df['pattern'] = np.nan
    return df.reindex(columns=list(VIEWS))


def _all20_population(set_name: str, member: str, wiring: str):
    """A run's validation2 somata read once by all 20 flies (E151's `read_population` with E134's reading), cached in
    memory; None where the run is not saved."""
    M = _modules()
    key = ('all20_pop', source_of(set_name), member, wiring)
    if key not in _C:
        runs = member_runs('validation2', set_name, member, [wiring])
        _C[key] = (M.E151.read_population(runs[wiring], wiring, M.E151._fly_cache(None)) if wiring in runs else None)
    return _C[key]


def _all20_saved_own(reading: str) -> pd.DataFrame:
    """E151's saved own readings of all 20 flies (views/errors.parquet, set 'all20', the reading's rule)."""
    key = ('all20_saved', reading)
    if key not in _C:
        e = pd.read_parquet(_shared('results', E151, 'views', 'errors.parquet'))
        e = e[(e['set'].astype(str) == 'all20') & (e['odors'].astype(str) == ALL20_RULE[reading])]
        _C[key] = e.assign(name=e['name'].astype(str), wiring=e['wiring'].astype(str), half=e['half'].astype(str))
    return _C[key]


def _all20_own(reading: str, set_name: str, half: Tuple[int, ...], read: bool) -> pd.DataFrame:
    """All 20 flies, a half read by its own flies (E151's READING['all20']): E151's saved errors for the nine where it
    read the half, else this experiment's reader (kept in outputs/.../own/)."""
    idx = _set_rows_index(set_name)
    out = pd.DataFrame(np.nan, index=idx, columns=list(VIEWS))
    if source_of(set_name) == 'nine':
        s = _all20_saved_own(reading)
        s = s[s['half'] == sub_name(half)].set_index(['name', 'wiring'])
        hit = s.index.intersection(idx)
        for v in ('strength', 'sharing', 'breadth', 'all'):
            out.loc[hit, v] = s.loc[hit, v].to_numpy(dtype=float)
    missing = [i for i in idx if not np.isfinite(out.loc[i, 'strength'])]
    if missing:
        got = own_rows(reading, set_name, half, read)
        if got is not None:
            g = got.reindex(idx)
            for v in ('strength', 'sharing', 'breadth', 'all'):
                fill = out[v].isna()
                out.loc[fill, v] = g.loc[fill, v]
    return out


# ---------------------------------------------------------------------------
# the own reader (each half by its own flies; no simulation)

def member_runs(inp: str, set_name: str, member: str, wirings: Sequence[str]) -> Dict[str, object]:
    """A member's saved runs on an input per wiring (missing ones left out): the nine by E152's `_setting_runs` (E143's
    at megamat), a grid cell by E158's `cell_runs`."""
    M = _modules()
    if source_of(set_name) == 'nine':
        if inp == 'megamat':
            return M.E143.setting_runs(M.E143.SETTING_BY_NAME[member], 'megamat', wirings)
        return M.E152._setting_runs(member, inp, wirings)
    return M.E158.cell_runs(M.E158.cell(member), inp, wirings)


def _flat(views: Mapping[str, pd.Series], parts: Sequence[str]) -> Dict[str, float]:
    return {f'{q}:{e}': float(v) for q in parts if q in views for e, v in views[q].items()}


def read_half(reading: str, run, wiring: str, half: Tuple[int, ...], on_half: Optional[Tuple[int, ...]] = None
              ) -> Dict[str, float]:
    """One run read by one half of a reading's flies (no simulation): the model's views (parts flat, '<part>:<entry>')
    against the reading's full reference, or for all 20 flies its errors (strength, sharing, breadth, all). Validation2's
    sets by E151's reading; the APL16 panel and the mixtures by E150's (a FlyCache holding the half; at APL off the
    curve is set on all the control flies, or on `on_half` of them, OPEN_POINTS 'apl16_off_curve'); megamat by E148's
    `read_views`."""
    M = _modules()
    from experiments import E136_stage_population_fit as F
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    flies = reading_flies(reading)
    names = tuple(flies[i] for i in half)
    rd = READING_BY_NAME[reading]
    if is_all20(reading):
        tg = _all20_target(reading, half)
        _, sc = M.E151.read_run_at_set(run, wiring, tg)
        return dict(strength=sc.views.get('strength'), sharing=sc.views.get('sharing'),
                    breadth=sc.views.get('breadth'), all=sc.error)
    if rd.input == 'validation2':
        s = rd.table.split('/')[1]
        pop = M.E151.read_population(run, wiring, M.E151._fly_cache(names))
        ref = M.E151.set_reference(s)
        v = M.E151.score_population(pop, ref)[0]
        return _flat(v, list(ref.parts))
    if rd.input == 'megamat':
        from experiments import E148_megamat_other_views as E148m
        st = rd.key.split('/')[0]
        cache = E148m._cache_of({st: sub_name(half)})
        rdg = R.read_run(run, stages=[st], lock=R.require_lock(), flies=cache, seed_index=F.seed_index(wiring))
        pop = rdg.populations.get((st, 'megamat', 'on'))
        if pop is None:
            raise RuntimeError(f'{reading} {wiring}: not read ({rdg.skipped})')
        with E148m._in_views():
            ref = M.E143._reference(rd.key, list(pop.values.columns))
        return _flat(PF.reference_views(pop, ref), list(ref.parts))
    st, pan, cond = rd.key.split('/')
    fixed = {(st, pan, c): None for c in R.CONDITIONS}
    fixed[(st, pan, cond)] = M.E152._subset_pop(rd.key, names)
    if cond == 'off':
        on_key = f'{st}/{pan}/on'
        on_fl = M.E150.panel_flies(on_key)
        fixed[(st, pan, 'on')] = (M.E150.panel_population(on_key) if on_half is None else
                                  M.E152._subset_pop(on_key, tuple(on_fl[i] for i in on_half)))
    cache = R.FlyCache(fixed=fixed, fallback=False)
    rdg = R.read_run(run, stages=[st], lock=M.E151._e134_lock(), flies=cache, seed_index=F.seed_index(wiring))
    pop = rdg.populations.get((st, pan, cond))
    if pop is None:
        raise RuntimeError(f'{reading} {wiring}: not read ({rdg.skipped})')
    ref = M.E152.heldout_reference(rd.table, list(pop.values.columns))
    return _flat(PF.reference_views(pop, ref), list(ref.parts))


OWN_FILE_OF: Dict[str, str] = {'megamat/kc_soma/no_aa': 'megamat/kc_soma', PART16: 'megamat/kc_soma'}


def own_path(reading: str, set_name: str, member: str, wiring: str) -> Path:
    """outputs/.../own/<reading>/<nine|grid>/<member>__<wiring>.parquet (megamat's 16-odor readings share the somata's
    files: the read is the same)."""
    d = local_dir(str(Path('own') / _safe(OWN_FILE_OF.get(reading, reading)) / source_of(set_name)))
    return d / f'{_safe(member)}__{wiring}.parquet'


def _own_file(p: Path) -> Optional[pd.DataFrame]:
    """An own file's table, held in memory once read (replaced when a read extends it)."""
    key = ('ownfile', str(p))
    if key not in _C:
        _C[key] = pd.read_parquet(p) if p.exists() else None
    return _C[key]


def _own_index(p: Path) -> Dict[str, int]:
    """An own file's halves: label -> its last row's position."""
    key = ('ownindex', str(p))
    if key not in _C:
        f = _own_file(p)
        _C[key] = {} if f is None else {str(h): i for i, h in enumerate(f['half'].astype(str))}
    return _C[key]


def _own_file_set(p: Path, df: pd.DataFrame) -> None:
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp, index=False)
    os.replace(tmp, p)
    _C[('ownfile', str(p))] = df
    _C.pop(('ownindex', str(p)), None)


def _failed(reading: str, half: Tuple[int, ...], e: Exception) -> None:
    """Records a half that could not be read by its own flies (`catch`): _C['read_failures'][reading]."""
    _C.setdefault('read_failures', {}).setdefault(reading, {})[tuple(sorted(half))] = f'{type(e).__name__}: {e}'


def read_own_halves(reading: str, set_name: str, member: str, wiring: str, halves: Sequence[Tuple[int, ...]],
                    catch: bool = False) -> pd.DataFrame:
    """A member's run on one wiring read by each half of `halves` not yet kept (`read_half`), added to its file in
    outputs/.../own/ (rows: half, then the flat parts or the errors); the whole file returned. With `catch`, a half
    that cannot be read is recorded (`_failed`) and the others are read."""
    p = own_path(reading, set_name, member, wiring)
    have = _own_file(p)
    have = have if have is not None else pd.DataFrame(columns=['half'])
    done = _own_index(p)
    todo = [tuple(sorted(h)) for h in halves if sub_name(h) not in done]
    if not todo:
        return have
    runs = member_runs(READING_BY_NAME[reading].input, set_name, member, [wiring])
    if wiring not in runs:
        return have
    if is_all20(reading):
        return _read_all20_both(set_name, member, wiring, runs[wiring], todo, reading, catch)
    rows = []
    for h in dict.fromkeys(todo):
        try:
            rows.append(dict(half=sub_name(h), **read_half(reading, runs[wiring], wiring, h)))
        except Exception as e:
            if not catch:
                raise
            _failed(reading, h, e)
    if not rows:
        return have
    df = pd.concat([have, pd.DataFrame(rows)], ignore_index=True) if len(have) else pd.DataFrame(rows)
    _own_file_set(p, df)
    return df


def _read_all20_both(set_name: str, member: str, wiring: str, run, halves: Sequence[Tuple[int, ...]],
                     reading: str, catch: bool = False) -> pd.DataFrame:
    """All 20 flies: each half's population read once (E151's `read_population` with the half's flies) and scored
    under both rules (E151's set_reading of each rule), each rule's file in outputs/.../own/ extended; `reading`'s
    file returned (RULINGS cost.shared_read)."""
    M = _modules()
    out = {}
    for r in ALL20_RULE:
        f = _own_file(own_path(r, set_name, member, wiring))
        out[r] = f if f is not None else pd.DataFrame(columns=['half'])
    new = {r: [] for r in ALL20_RULE}
    held = {r: _own_index(own_path(r, set_name, member, wiring)) for r in ALL20_RULE}
    for h in dict.fromkeys(tuple(sorted(x)) for x in halves):
        lab = sub_name(h)
        todo = [r for r in ALL20_RULE if lab not in held[r]]
        if not todo:
            continue
        tg0 = _all20_target(todo[0], h)
        try:
            pop = M.E151.read_population(run, wiring, tg0.cache)
        except Exception as e:
            if not catch:
                raise
            for r in todo:
                _failed(r, h, e)
            continue
        for r in todo:
            _, sc = M.E151.score_population(pop, _all20_target(r, h).ref)
            new[r].append(dict(half=lab, strength=sc.views.get('strength'), sharing=sc.views.get('sharing'),
                               breadth=sc.views.get('breadth'), all=sc.error))
    for r in ALL20_RULE:
        if new[r]:
            df = pd.concat([out[r], pd.DataFrame(new[r])], ignore_index=True) if len(out[r]) else pd.DataFrame(new[r])
            _own_file_set(own_path(r, set_name, member, wiring), df)
            out[r] = df
    return out[reading]


def own_rows(reading: str, set_name: str, half: Tuple[int, ...], read: bool = True):
    """A half's own reading of every (member, wiring) of a set from outputs/.../own/ (read where missing and `read`):
    the parts per part (rows (name, wiring)) for the table readings, the errors (DataFrame) for all 20; None if nothing
    is held."""
    lab = sub_name(half)
    recs = []
    for (m, w) in _set_rows_index(set_name):
        p = own_path(reading, set_name, m, w)
        if lab not in _own_index(p) and read:
            read_own_halves(reading, set_name, m, w, [half])
        pos = _own_index(p).get(lab)
        if pos is None:
            continue
        r = _own_file(p).iloc[pos].drop(labels=['half'])
        recs.append(((m, w), r))
    if not recs:
        return None
    idx = pd.MultiIndex.from_tuples([k for k, _ in recs], names=['name', 'wiring'])
    wide = pd.DataFrame([pd.to_numeric(r, errors='coerce') for _, r in recs])
    wide.index = idx
    if is_all20(reading):
        return wide
    t = table(reading, set_name)
    out = {}
    for q, fdf in t.fly_parts.items():
        cols = [f'{q}:{e}' for e in fdf.columns]
        out[q] = pd.DataFrame(wide.reindex(columns=cols).to_numpy(dtype=float), index=idx, columns=list(fdf.columns))
    return out


def prefetch_own(reading: str, set_name: str, halves: Sequence[Tuple[int, ...]], jobs: int = 1,
                 catch: bool = False) -> dict:
    """Reads every (member, wiring) of a set by each half of `halves` not yet kept (in `jobs` processes, one per
    member and wiring; with `catch` a half that cannot be read is recorded, `_failed`); a summary."""
    todo = [(reading, set_name, m, w, [tuple(sorted(h)) for h in halves], catch) for (m, w) in
            _set_rows_index(set_name)]
    t0 = time.time()
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(jobs) as pool:
            n = list(pool.imap_unordered(_prefetch_job, todo))
    else:
        n = [_prefetch_job(j) for j in todo]
    for k in [k for k in _C if isinstance(k, tuple) and (k[:3] == ('own', reading, set_name) or
                                                        (jobs > 1 and k[0] in ('ownfile', 'ownindex')))]:
        del _C[k]
    return dict(reading=reading, set=set_name, halves=len(halves), rows=int(sum(n)), seconds=round(time.time() - t0, 1))


def _prefetch_job(job) -> int:
    reading, set_name, m, w, halves, catch = job
    return int(len(read_own_halves(reading, set_name, m, w, halves, catch)))


# ---------------------------------------------------------------------------
# the read-once check and the curves

def first_split(reading: str) -> Tuple[Tuple[int, ...], Tuple[int, ...]]:
    """The reading's first split as its own experiment drew it: E150's `panel_splits(key)[0]` (E151's `set_splits` for
    sets i and j and all 20; E143's `stage_splits` at megamat)."""
    M = _modules()
    if is_all20(reading):
        a, b = M.E151.set_splits(M.E151.ALL20)[0]
    elif reading in ('validation2/i', 'validation2/j'):
        a, b = M.E151.set_splits(reading.split('/')[1])[0]
    elif reading.startswith('megamat/'):
        a, b = M.E143.stage_splits(len(reading_flies(reading)))[0]
    else:
        a, b = M.E150.panel_splits(READING_BY_NAME[reading].key)[0]
    return tuple(int(i) for i in a), tuple(int(i) for i in b)


def read_once_check(reading: str, read: bool = True) -> dict:
    """E150's read-once check for a reading: the family's strength value (the mean over T) against each half of the
    reading's first split, read once and by each half's own flies, within CHECK_TOL on both; the mode it gives
    ('once' if it passes, else 'own'; 'once' for a reading read once only)."""
    if reading in ONCE_ONLY:
        return dict(reading=reading, mode='once', passed=None, note='read once only')
    a, b = first_split(reading)
    rec = dict(reading=reading, half_a=sub_name(a), half_b=sub_name(b))
    diffs = []
    for lab, h in (('a', a), ('b', b)):
        once = _family_value(once_errors, reading, h)
        own = _family_value(lambda r, s, x: own_errors(r, s, x, read), reading, h)
        rec.update({f'once_{lab}': once, f'own_{lab}': own, f'diff_{lab}': abs(once - own)})
        diffs.append(abs(once - own))
    rec['passed'] = bool(np.all(np.isfinite(diffs)) and max(diffs) <= CHECK_TOL)
    rec['mode'] = 'once' if rec['passed'] else 'own'
    return rec


def _family_value(f: Callable, reading: str, half) -> float:
    """The family's strength value (mean over T) against a half, through the nine's tables (the family is in E152's
    and E148's saved settings)."""
    e = f(reading, '_family', half)
    return float(set_values(e, '_family', 'strength').iloc[0])


def own_splits_nine(n: int, k: int) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """The nine's splits by own flies at a size other than 2 and the largest (ruling own_splits_at_largest):
    N_OWN_SPLITS_NINE seeded splits, whose first N_OWN_SPLITS are the lock's (`own_splits`), or every division where
    there are fewer, the lock's first and the rest in lexicographic order."""
    if n_divisions(n, k) <= N_OWN_SPLITS_NINE:
        first = own_splits(n, k)
        held = set(first)
        return list(first) + [d for d in all_divisions(n, k) if d not in held]
    return own_splits(n, k, N_OWN_SPLITS_NINE, OWN_SEED)


def largest_own_splits(reading: str) -> Optional[List[Tuple[Tuple[int, ...], Tuple[int, ...]]]]:
    """E150's or E151's own splits of a reading (`table_splits`) where they are two halves of its largest size (the six
    10, set i 35, set j 10, all 20 E151's 200, APL off E150's 35), else None."""
    if reading not in READING_BY_NAME or reading.startswith('megamat/'):
        return None
    k = len(reading_flies(reading)) // 2
    sp = [(tuple(sorted(int(i) for i in a)), tuple(sorted(int(i) for i in b))) for a, b in table_splits(reading)]
    return sp if sp and all(len(a) == k and len(b) == k for a, b in sp) else None


def draws_at(reading: str, k: int, mode: str, set_name: str = 'nine'
             ) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """The draws at a size (ruling own_splits_at_largest): read once, and by own flies at halves of 2 (or 1),
    `divisions`; by own flies above 2, over the nine E150's or E151's own splits at the largest half where they are two
    halves of that size (`largest_own_splits`) and `own_splits_nine` at every other size, over the grid's sets the
    lock's `own_splits` (20)."""
    n = len(reading_flies(reading))
    if mode == 'once' or k <= PARTS_HALF:
        return divisions(n, k)
    if source_of(set_name) == 'nine':
        if k == n // 2:
            sp = largest_own_splits(reading)
            if sp is not None:
                return sp
        return own_splits_nine(n, k)
    return own_splits(n, k)


def pearson_draws(va: np.ndarray, vb: np.ndarray) -> np.ndarray:
    """Per draw, the Pearson correlation over the members between the values against half a and half b (beside the
    consistency; NaN as `consistency_draws`)."""
    va, vb = np.atleast_2d(np.asarray(va, dtype=float)), np.atleast_2d(np.asarray(vb, dtype=float))
    if va.size and np.isfinite(va).all() and np.isfinite(vb).all() and va.shape[1] >= 3:
        return _row_corr(va, vb)
    out = np.full(va.shape[0], np.nan)
    for i in range(va.shape[0]):
        ok = np.isfinite(va[i]) & np.isfinite(vb[i])
        if ok.sum() < 3 or np.ptp(va[i][ok]) == 0 or np.ptp(vb[i][ok]) == 0:
            continue
        out[i] = float(np.corrcoef(va[i][ok], vb[i][ok])[0, 1])
    return out


def curve_rows(reading: str, set_name: str, mode: str, sizes: Optional[Sequence[int]] = None,
               views: Sequence[str] = VIEWS, halves_of: Optional[Callable[[int], Sequence]] = None,
               read: bool = True, draws_out: Optional[List[dict]] = None) -> pd.DataFrame:
    """The consistency at every size (rows reading, set, mode, view, half, n draws, median, least, decided,
    pearson_median, signal, noise) over the set's members; `halves_of(k)` the draws at size k (default `draws_at`);
    with `draws_out`, one row per draw appended (draw index, rho, Pearson r)."""
    sizes = sizes_of(reading) if sizes is None else list(sizes)
    rows = []
    for k in sizes:
        hv = halves_of(k) if halves_of is not None else draws_at(reading, k, mode, set_name)
        vals = values(reading, set_name, hv, mode, views, read)
        for v in views:
            va, vb = vals[v]
            rho = consistency_draws(va, vb)
            pr = pearson_draws(va, vb)
            sm = summary(rho)
            s, nz = signal_noise(va, vb)
            f = pr[np.isfinite(pr)]
            rows.append(dict(reading=reading, set=set_name, mode=mode, view=v, half=int(k), n_flies=len(
                reading_flies(reading)), n_members=len(set_members(set_name)), n_draws=sm['n'],
                n_finite=sm['n_finite'], median=sm['median'], least=sm['least'], decided=sm['decided'],
                pearson_median=float(np.median(f)) if len(f) else np.nan, signal=s, noise=nz))
            if draws_out is not None:
                for i, (r, q) in enumerate(zip(rho, pr)):
                    draws_out.append(dict(reading=reading, set=set_name, mode=mode, view=v, half=int(k), draw=i,
                                          rho=float(r), pearson=float(q)))
    return pd.DataFrame(rows)


def parts_at_two(reading: str, set_name: str, mode: str, flies: Optional[Sequence[int]] = None,
                 view: str = 'strength', read: bool = True, k0: int = PARTS_HALF,
                 halves: Optional[Sequence] = None, exclude: Optional[set] = None) -> dict:
    """The parts at halves of k0 over the reading's flies (or the subset `flies`, indices into the reading's): the
    draws read once uses (`divisions` of those flies, in either mode: ruling own_splits_at_largest) or `halves`
    (indices into the reading's flies), the signal, the noise and the need."""
    fl = list(range(len(reading_flies(reading)))) if flies is None else [int(i) for i in flies]
    n = len(fl)
    if halves is None:
        if 2 * k0 > n:
            return dict(n=n, k0=k0, n_draws=0, signal=np.nan, noise=np.nan, need=np.nan, median=np.nan)
        base = divisions(n, k0) if k0 <= PARTS_HALF else own_splits(n, k0)
        hv = [(tuple(fl[i] for i in a), tuple(fl[i] for i in b)) for a, b in base]
    else:
        hv = [(tuple(a), tuple(b)) for a, b in halves]
    n_all = len(hv)
    if exclude:
        hv = [(a, b) for a, b in hv if tuple(sorted(a)) not in exclude and tuple(sorted(b)) not in exclude]
    if not hv:
        return dict(n=n, k0=k0, n_draws=0, n_dropped=n_all, signal=np.nan, noise=np.nan, need=np.nan, median=np.nan)
    va, vb = values(reading, set_name, hv, mode, (view,), read)[view]
    s, nz = signal_noise(va, vb)
    return dict(n=n, k0=k0, n_draws=len(hv), n_dropped=n_all - len(hv), signal=s, noise=nz, need=need_of(s, nz, k0),
                median=summary(consistency_draws(va, vb))['median'])


def need_range(reading: str, set_name: str, mode: str, view: str = 'strength', read: bool = True,
               exclude: Optional[set] = None) -> pd.DataFrame:
    """The need with each fly left out, and with each pair left out where the reading has RANGE_PAIRS_MIN or more flies
    (rows left_out, n, n_draws, signal, noise, need); where a left-out set has fewer than four flies the parts are taken
    at halves of 1 (OPEN_POINTS 'range_with_three')."""
    n = len(reading_flies(reading))
    outs = [((i,), [j for j in range(n) if j != i]) for i in range(n)]
    if n >= RANGE_PAIRS_MIN:
        outs += [(p, [j for j in range(n) if j not in p]) for p in itertools.combinations(range(n), 2)]
    rows = []
    for lo, keep in outs:
        k0 = PARTS_HALF if len(keep) >= 2 * PARTS_HALF else 1
        r = parts_at_two(reading, set_name, mode, keep, view, read, k0, exclude=exclude)
        rows.append(dict(reading=reading, set=set_name, mode=mode, view=view, left_out='-'.join(map(str, lo)), **r))
    return pd.DataFrame(rows)


def subsets_of_four(n: int, n_subsets: int = N_SUBSETS_OF_FOUR, seed: int = SUBSET_SEED) -> List[Tuple[int, ...]]:
    """Part K's subsets of four of n flies: every one where there are at most `n_subsets`, else `n_subsets` drawn as
    the first four of a permutation (np.random.default_rng(seed); may repeat)."""
    if math.comb(n, FOUR) <= n_subsets:
        return [tuple(c) for c in itertools.combinations(range(n), FOUR)]
    rng = np.random.default_rng(seed)
    return [tuple(sorted(int(i) for i in rng.permutation(n)[:FOUR])) for _ in range(n_subsets)]


# ---------------------------------------------------------------------------
# the lock

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='check_scope',
         point="what \"where E143's check of 0.02 passes\" checks for a soma reading",
         code_now="E150's read-once check per reading (`read_once_check`): the family's strength value (mean over T) "
                  "against each half of the reading's first split (E150's, E151's or E143's), read once and by each "
                  "half's own flies, within 0.02 on both; one mode per reading for every set, size and view, decided "
                  "at the start of part S. On record already (E150's part_a_read_once_check.csv): validation2's six, "
                  "the control mixtures and the APL16 panel with APL on fail it, APL off and the kiwi mixtures pass; "
                  "sets i and j, all 20 and megamat's somata are not yet checked",
         alternative="E143's own check (the megamat stage error on E136's split, passed) for every reading; or a check "
                     "per reading and size (the family at every draw)"),
    dict(id='own_splits_at_largest',
         point="the own reading's splits at a reading's largest half",
         code_now=f"{N_OWN_SPLITS} seeded divisions at every size (`own_splits`), the largest included, read by this "
                  "experiment's reader where not saved; the saved halves of E150's, E151's and E158's splits are used "
                  "where a drawn half is one of them; the identity reads the largest half on E150's and E151's own "
                  "splits",
         alternative="at the largest half, all of E150's and E151's saved splits (10, 35, 200, ...) in place of the 20 "
                     "seeded ones (no new read there, uneven numbers of draws by size)"),
    dict(id='odd_number_of_flies',
         point="the halves at a size where the number of flies is odd (the APL16 control flies 11, the kiwi mixtures 7)",
         code_now="two disjoint halves of k each at every size, one fly or more left out (E143's count rule); the "
                  "entry's '5 and 6' (E150's whole splits) only in identity 2",
         alternative='at the largest size the whole split (k against n - k), as E150 drew it'),
    dict(id='read_once_reading_of_the_six',
         point="'read once by all the reading's flies' at validation2's six",
         code_now="E134's reading as scored (all 20 flies set the curve and the noise; E143's and E150's 'all' row, "
                  "which E143's shortcut and E150's check used)",
         alternative="the six's own reading of all six (E152's 'own_all' row)"),
    dict(id='apl16_off_curve',
         point="APL off's own reading (the kc_soma reading sets APL off's curve on the control flies)",
         code_now="a half of the APL output blocked (TNT) recordings sets the noise and the criterion; the curve is set "
                  "on all 11 control recordings at every size (`read_half`); E150's and E158's saved APL-off halves, "
                  "whose curve a paired half of the control flies set, are used only in identity 2",
         alternative="the curve set on a paired control half of the same size (E150's pairing), or on the TNT half "
                     "itself"),
    dict(id='parts_statistics',
         point='how the parts are computed over a set',
         code_now="covariance and variances over the members with ddof 1 (members not finite in a draw left out), "
                  "averaged over the draws; the noise at halves of 2 the mean within-half variance less the signal; "
                  "the need NEED_FACTOR x 2 x noise / signal (4 x the noise of one fly over the signal), on the values "
                  "(not their ranks) though the consistency is Spearman's",
         alternative='the parts on the ranks of the values (so that the rule speaks to the Spearman consistency)'),
    dict(id='follows_rule_reading',
         point="what \"the parts taken at halves of 2 give the measured consistency\" compares",
         code_now="the rule's S / (S + noise x 2 / k) against the median Spearman consistency at each larger size, "
                  "within 0.10 at every one",
         alternative='against the median Pearson correlation of the values'),
    dict(id='range_with_three',
         point="megamat's range (four flies: one left out leaves three, which have no halves of 2)",
         code_now="where a left-out set has fewer than four flies the parts are taken at halves of 1 (three "
                  "divisions of one fly against one; the noise of one fly read directly, need 4 x noise / signal); "
                  "pairs are left out only where the reading has six or more",
         alternative="megamat's range is its need alone (no fly left out), with the leave-one-out needs at halves of 1 "
                     'beside'),
    dict(id='lower_bound_noise',
         point="the noise in megamat's lower bound",
         code_now="the noise at halves of 2 over its three divisions, the variance of the values against all four flies "
                  "in place of the signal (`lower_bound`)",
         alternative='the noise from each fly left out (halves of 1)'),
    dict(id='megamat_16_odors',
         point="megamat's 16 odors without aa",
         code_now="E143's rule (E138's 'without'): aa's entry counts as matching in strength, the number of entries and "
                  "the 17 odors' units, curve and criterion kept (E143's 0.52 / 0.28 is the identity); the other views "
                  "on 17",
         alternative='a reading on 16 odors (strength relative to the mean over 16, the one-fly units on 16)'),
    dict(id='fifth_fly',
         point="megamat's somata with the fifth soma fly",
         code_now="read once only (the model's rows read by the four flies' reading; the fifth fly's parts by E143's "
                  "`_extra_fly_parts` rule), one-fly units of the five; beside, never a name",
         alternative='each half by its own flies (the fifth fly is in no population a reading can hold now)'),
    dict(id='grid_saved_halves',
         point="the grid's saved own halves",
         code_now="E158's saved halves where a drawn half is one of them (validation2's six: E151's 20; megamat: the six "
                  "pairs; APL on: E134's paired halves, by their control flies), every other half read here; sets i "
                  "and j, all 20 and the mixtures have none saved",
         alternative='every half of the grid read here (no saved half used)'),
    dict(id='pattern_at_all20',
         point='the pattern of sharing for all 20 flies',
         code_now="not given (E151's reading scores whole views under E137's partial reference; no split of its "
                  'sharing parts exists); strength, sharing, breadth and all views given',
         alternative="E154's split on E137's reference"),
    dict(id='four_flies_inf',
         point="\"within a factor of two\" where a need is infinite",
         code_now='two infinite needs count as within; an infinite and a finite one do not; a need of 0 (noise not '
                  'positive) is within only of another 0',
         alternative='subsets with no positive signal left out of the share'),
    dict(id='megamat_name_order',
         point="the order of megamat's names where several apply",
         code_now="'no gain with number', then 'out of reach' (lower bound 10 or more), then 'within reach' (every need "
                  "over the range 7 or fewer), then 'at the edge' (every need 9 or fewer), else 'not told by four "
                  "flies'; a need is rounded up to whole flies",
         alternative="the entry's outcome order (z, b, c, a, d) read on the names directly"),
    dict(id='outcome_a_scope',
         point="(a)'s \"four flies can say it at the readings where that was checked\"",
         code_now="every reading of part K (validation2's set i and all 20 under both rules, the APL16 panel with APL on "
                  "and off) says it on strength over the nine; otherwise (a) falls to (d)",
         alternative='a majority of the readings of part K'),
    dict(id='grid_identity',
         point='an identity for the grid',
         code_now="none (the entry names none); the grid's reads are E158's, whose own step 0 had its identities",
         alternative="E158's rule-2 consistency at its largest halves (step4_rule2.csv) through this path"),
    dict(id='pairs_and_the_rule',
         point="the entry's planted test \"flies that share noise in pairs fail 'follows the rule'\"",
         code_now="not testable as written: averaged over uniform draws of disjoint halves, noise shared in any fixed "
                  "way among flies enters the signal (as the mean covariance between flies) and the noise still falls "
                  "exactly as 1 / k in expectation (the noise at k is (the mean variance less the mean covariance) / k), "
                  "so the rule holds for paired flies in expectation; on planted pairs (8 to 14 flies, 200 to 300 "
                  "members) the curve departed from the rule by 0.05 to 0.16, around the 0.10 tolerance, against 0.00 "
                  "to 0.04 for independent flies, and the need came out at 0.15 to 0.45 of the need of the same noise "
                  "drawn per fly. The test asserts what holds: the need biased low and the departure larger than "
                  "independent flies' (test_planted_pairs_share_noise)",
         alternative="detect pairs another way (outcome (h): the APL16 panel's halves drawn by fly, so that two "
                     "hemispheres of one fly are never split), and read \"follows the rule\" as a description only"),
    dict(id='own_reads_cost',
         point="the own readings' cost",
         code_now="every half not saved is read (no simulation; about 0.05 to 0.1 s a read): for a reading read by its "
                  "own flies, 20 splits at each size over the nine (36 runs) and the grid (192 runs), and every pair "
                  "of its flies for part K; on atlas about an hour or two per reading in one process",
         alternative='the grid by its own flies at halves of 2 and the largest half only'),
)
RULINGS_NOTE = 'notes/E169_rulings.md'
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 10:30'
N_OWN_SPLITS_NINE = 100                 # ruling own_splits_at_largest (N_OWN_SPLITS, the lock's 20, stays)
RULINGS: Optional[Dict[str, object]] = dict(
    source=("notes/E169_rulings.md, 'Before any consistency was read by size over a calyx-only set: the lock's open "
            "points' (planned by " + RULINGS_PLANNER + "; before parts S, V, K, H, M and O and the score), applied by "
            "atlas's Opus code subagent"),
    lock=("the lock stands byte for byte (sha256 cac6a187...), the identities with it; where a ruling differs from a "
          "line of the lock (own_splits_at_largest, grid_identity, pairs_and_the_rule) or adds to it (the modes tied, "
          "megamat read both ways, part H, the values beside), the ruling is of record"),
    entry=("no class, outcome, threshold or name of the entry changes; its third planted test is withdrawn "
           "(pairs_and_the_rule); nothing is chosen; whether Remy is asked is not decided here"),
    points={
        'check_scope': ("stands as coded: E150's check per reading on its first split, one mode per reading for every "
                        "set, size and view. Tied: megamat's 16 odors take the mode of megamat's somata on 17, and all "
                        "20 under the anchor rule takes the mode of all 20 under a scale per fly; each row's own check "
                        "stays tabled. E143's check on the megamat stage error is not carried to a single stage"),
        'own_splits_at_largest': ("changed (the draws; no class): read by own flies, halves of 2 use the draws read "
                                  "once uses (N_DRAWS seeded, or every division); over the nine the largest half uses "
                                  "E150's or E151's own splits where they are two halves of that size (the six 10, "
                                  "set i 35, set j 10, all 20 E151's 200) and every other size 100 seeded splits or "
                                  "every division where fewer (the first 20 are the lock's); over the grid's sets, "
                                  "sizes above 2 keep the lock's 20"),
        'odd_number_of_flies': ("stands as coded: two halves of k at every size; the entry's rows at 5 and 6 and at 3 "
                                "and 4 are quoted beside the curve as the values of record"),
        'read_once_reading_of_the_six': "stands as coded: E134's reading as scored, the one E150's check used",
        'apl16_off_curve': ("stands as coded: a half of the TNT recordings sets the noise and the criterion and all 11 "
                            "control recordings set the curve; it applies only if APL off fails its check here"),
        'parts_statistics': "stands as coded: on the values, as the entry defines the parts",
        'follows_rule_reading': ("stands as coded: the rule against the median Spearman consistency; beside, naming "
                                 "nothing: the median Pearson correlation per size, the rule's value and the departure "
                                 "per size, the departure at halves of 2, the first size at which the measured median "
                                 "reaches 0.8, and the two ratios of part_h['form']"),
        'range_with_three': ("stands as coded, in the reading's mode: megamat's range is each fly left out, at halves "
                             "of 1; a single fly's own reading that cannot be made is read once and marked; the need "
                             "at halves of 1 over all four flies goes beside the need at halves of 2"),
        'lower_bound_noise': ("stands as coded: the noise at halves of 2; the variance against all four flies is the "
                              "as-scored one (read once) in either mode"),
        'megamat_16_odors': ("stands as coded: E143's rule, the value of record and the identity; beside, with no "
                             "name: the 16 odors by E152's part view (strength a multiple of the mean over the 16, the "
                             "one-fly unit on the 16, no re-read)"),
        'fifth_fly': ("stands as coded: read once, beside, no name; megamat's four are tabled read once beside it "
                      "whatever their mode"),
        'grid_saved_halves': ("stands as coded for a reading whose grid identity returns (grid_identity); otherwise "
                              "every half of the grid is read here for that reading"),
        'pattern_at_all20': "stands as coded: not given for all 20",
        'four_flies_inf': ("stands as coded: a subset with no positive signal is not within a factor of two of a "
                           "finite need; the share of such subsets goes beside"),
        'megamat_name_order': ("stands as coded: a megamat has one name and the letter follows it; with no signal the "
                               "lower bound is about 16, so 'out of reach' first would leave (c) unreachable, and the "
                               "entry's planted test asks that a set with no signal read 'no gain with number'; 'at "
                               "the edge' takes (d) by elimination and is written with its own name"),
        'outcome_a_scope': ("made precise: (a) counts validation2's set i, all 20 under a scale per fly, and the APL16 "
                            "panel with APL on and with APL off, on strength over the nine; the anchor rule's row is "
                            "beside and enters no letter"),
        'grid_identity': ("changed: one identity is added before part S: the own reader returns E158's saved parts for "
                          "the family's cell on P3 at two saved halves of each reading with saved grid halves, within "
                          "1e-9; a reading that misses is posted in chat.md and its grid halves are all read here; it "
                          "is not (z)"),
        'pairs_and_the_rule': ("the entry's third planted test is withdrawn: with halves drawn uniformly from one set "
                               "of flies, noise that flies share enters the signal and the rest still falls as one "
                               "over the flies to a half, so the curve keeps the rule's form; the test as coded stands "
                               "in its place and a planted test of part H is added. 'Follows the rule' keeps its "
                               "definition and tolerance: it reads the curve's form, not the flies' independence, and "
                               "does not vouch for a need's level. Shared noise makes a need too low. Outcome (h) is "
                               "coded before part S, as part H"),
        'own_reads_cost': ("accepted: every reading whose check fails is read by each half's own flies; about 2 to 3 h "
                           "of one atlas process if all 20 passes its check and up to about 8 h if it does not, no "
                           "simulation, under the resource rules; all 20 is timed at its first size, and if its "
                           "projection passes 6 h it is read at halves of 2, 3, 4, 6, 8 and 10, said in the note"),
    },
    part_h=dict(
        what="outcome (h), beside: no name and no letter; after part K and before part M",
        flies=("a fly is a date and a fly number: the 11 control recordings are of 8 flies (3 with both hemispheres), "
               "the 8 TNT recordings of 7 flies (1 with both)"),
        draw=("a draw by fly at size k takes 2k different flies, k to a half, and one recording of each (the seed takes "
              "the hemisphere): a half holds k recordings, as by recording"),
        sizes="2 to half the flies: control 2, 3, 4; TNT 2, 3",
        draws=("in the reading's mode: N_DRAWS seeded per size read once; by own flies N_DRAWS at halves of 2 (the "
               "pairs are read) and N_OWN_SPLITS_NINE at each larger size"),
        sets="the nine at every size; the grid's three sets at halves of 2, and beyond only where no read is new",
        reads=("per size the consistency, the signal and the noise; at halves of 2 the need by fly with the need by "
               "recording, their ratio and the signals' difference; part K's subsets of four recordings of four flies "
               "against the need by fly"),
        reading=("both needs are always tabled; the stand-ins under (d) and the caveats under (a) quote the APL16 "
                 "panel by fly beside by recording; (a)'s condition stays by recording, and a 'four flies can say it' "
                 "that differs by fly makes (a) a near-tie"),
        bound=("from the lock's counts alone: fully shared hemispheres leave the control flies' need by recording too "
               "low by (1 + 0.055 x) / 0.945 and the TNT flies' by (1 + 0.036 x) / 0.964, x one recording's noise over "
               "the signal; under a factor of two unless the need by fly passes about 65 and 104 to a half"),
        form=("beside every 'follows the rule': the noise at each size times the size over the same at halves of 2, "
              "and the signal at each size over the signal at halves of 2; under the rule both are 1"),
        not_tested="noise shared by flies of one day or one batch",
    ),
    megamat=dict(
        mode="the somata's check on 17 odors gives the mode of both odor sets; the claws have their own",
        both_ways=("the somata on 17 and on 16 odors and the claws are tabled read once and by own pairs at halves of "
                   "2, whatever the check: the need and the lower bound both ways; the range in the check's mode, and "
                   "read once beside where the mode is own"),
        letter=("the name and the letter are the check's mode's; the name in the other mode goes beside, and a letter "
                "that differs there is a near-tie (rule 5)"),
        names=("names for the somata on 16 odors (the outcome's) and on 17 (beside, (g)); the claws', the fifth fly's "
               "and the part view's rows carry values and no name"),
        rule=("'the rule is used at megamat only where the other readings follow it' is how the need is quoted, not a "
              "condition of a letter: the letter's sentence says how many main readings follow the rule over the nine; "
              "if none does, the need is written as by a rule that the other readings do not follow"),
        a_and_d=("as coded, (a) needs all four readings of part K to say it; ideal flies planted with a need of 12 or "
                 "more read 'no' in at least five of six plantings, so a megamat 'within reach' that takes (d) is "
                 "written with the readings that read 'no' and the planted yardstick beside"),
    ),
    beside=["all 20: the odors that each half and both halves hold, per size",
            "(e) for every main reading, summed over part K's four of record",
            "part O: megamat's lower bound and the largest need of its range beside the need",
            "the planted yardsticks (part planted), which replace the planner's figures in the note"],
    cost=dict(accepted="about 2 to 3 h of one process if all 20 passes its check, up to about 8 h if not",
              shared_read="all 20's two rules may share one read of a run by a half, if identity 2b still returns",
              fallback="all 20 at halves of 2, 3, 4, 6, 8 and 10 if its projection passes 6 h"),
    discipline=("megamat is read last; a question of reading raised by parts S, V, K or H goes to a planner before "
                "part M, with the values named; a code error found after a part is read is named in chat.md before "
                "the re-read, and the first tables are kept under a dated name"),
    edits=dict(before_part_s=['1', '2', '3', '4', '5', '11', '12', '13'], before_part_v=['6'], before_part_k=['7'],
               before_part_m=['8', '9'], before_the_score=['10'], note='the edits are in notes/E169_rulings.md'),
)

RULINGS_BEFORE_M_NAME = 'rulings_before_part_m.json'
RULINGS_BEFORE_M_COPY = H.HERE / 'experiments' / 'E169_rulings_before_part_m.json'
RULINGS_BEFORE_M_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 14:34'
RULINGS_BEFORE_M: Dict[str, object] = dict(
    source=("notes/E169_rulings.md, 'Before part M: two questions of reading' (planned by "
            + RULINGS_BEFORE_M_PLANNER + "; after parts S, V, K and H were read and before any megamat value of "
            "this experiment), applied by atlas's Opus code subagent"),
    first_record=("RULINGS and experiments/E169_rulings.json stand byte for byte (sha256 b7908c79...); this record "
                  "is beside them, and what it adds is of record"),
    entry=("no class, outcome, threshold or name of the entry changes, and no definition of the lock; nothing is "
           "chosen; whether Remy is asked is not decided here"),
    seen=("every value of parts S, V, K and H; no megamat value of this experiment (results/E169_flies_per_half/ "
          "held no part_m_* file at 14:34 and at 14:48)"),
    letter=dict(
        a=("cannot apply: 'four flies can say it' reads no at all four readings of record over the nine (set i "
           "0.19, all 20 under a scale per fly 0.48, the APL16 panel with APL on 0.00 and with APL off 0.31, where "
           "0.8 is asked); by fly the APL16 panel reads no too (0.05 and 0.37), so (a) is not a near-tie"),
        yardstick=("ideal flies planted with a need of 12 or more read no in 0.79 to 1.00 of plantings (part "
                   "planted); the four needs of record are 15.8 or more"),
        follows=("megamat's name alone: 'no gain with number', tested first, gives (c); 'out of reach' gives (b); "
                 "every other name gives (d); a 'within reach' that takes (d) is written with the four readings "
                 "that read no"),
    ),
    all20_need=dict(
        values=("all 20 under a scale per fly, read once, strength over the nine: at halves of 2 the signal is "
                "-0.00005 and the noise 0.00097 (need inf, range 27.6 to inf); the consistency is 0.02 / -0.92 at "
                "2, 0.26 / -0.55 at 5 and 0.44 / -0.27 at 10; the two halves share a median of 16 of the 22 odors "
                "at 2 (least 9), 20 at 3, 21 at 4 and 22 from 5 (least 20 to 21); the need from the parts at 5 is "
                "98.9 and at 10 78.9 (75.8 to 98.9 from 5 to 10); under the anchor rule 2.6 at 2 and 2.1 at 10"),
        of_record=("inf stays the need of record, with its range: the lock takes the parts at halves of 2, fixed "
                   "before any curve"),
        beside=("for every reading, set and size alike, with no name: the need from the parts taken at that size "
                "(part B); for all 20 the note quotes the rows at 5 (the first size at which the two halves share "
                "all 22 odors in at least half the draws) and at 10 (the largest), both fixed after the values "
                "were seen, which the note says"),
        reading=("inf says that two flies to a half of this layout carry no calyx signal on strength, not that "
                 "the flies carry none; 'rises with number' and 'no gain with number' both stand, the rule taking "
                 "a signal that does not change with the size of a half"),
        odors=("a lead (rule 4): the scale per fly fits each half's reference on the odors the half holds; part B "
               "splits the draws of one size by the odors their halves share; the note says the signal follows "
               "the shared odors only if, at halves of 2 and of 3 over the nine, the draws that share more odors "
               "have the larger signal; the odors a half holds and the sets its flies are from are one variable"),
        e=("all 20 under a scale per fly rises with number; its 'follows the rule' is not read (no positive signal "
           "at halves of 2), in neither class; the form table's signal ratios are not quoted for it; (e) is "
           "counted over the entry's six main readings, the anchor rule's row beside"),
        stand_ins=("under (d), per reading over the nine: the need of record with its range; beside, the need in "
                   "the other mode, the need from the parts at the largest half, and by fly for the APL16 panel"),
        part_o=("a lead only: this reading is the nearest to the older megamat flies' layout (parts of a panel, a "
                "scale per fly)"),
        megamat=("nothing of part M changes: megamat's parts are at halves of 2, its largest, with halves of 1 "
                 "beside; part B's ratio of the need from the largest half to the need from halves of 2 at the "
                 "other readings is quoted as its yardstick (0.55 to 1.13 at six readings, 3.8 at the APL16 panel "
                 "with APL on, by the planner's arithmetic on part S's curves)"),
    ),
    both_ways=dict(
        values=("at the largest half on the same splits, read once against by own flies (median / least): set j "
                "0.32 / -0.10 against 0.42 / -0.08; all 20 under a scale per fly 0.44 / -0.27 against 0.56 / "
                "-0.00; under the anchor rule 0.98 / 0.88 against 0.88 / 0.82; the APL16 panel with APL off 0.35 "
                "/ -0.17 against 0.20 / -0.47; the checks' differences 0.001 to 0.014"),
        same_splits=("set j and APL off: every division; all 20: E151's 200 and this experiment's 200 are the same "
                     "draws (numpy default_rng(0) permutations of 20, cut at 10)"),
        check=("the read-once check does not bound the order of the nine, and the note says so: it holds the "
               "family's value at one split within 0.02, and the nine's values differ by an SD of about 0.01 to "
               "0.02 at set j, all 20 under a scale per fly and APL off; it stays the lock's rule for the mode of "
               "record"),
        tabled=("every main and beside reading over the nine, strength, read once and by own flies on the same "
                "draws: at halves of 2 the parts, the need and its range; at the largest half the median, the "
                "least and 'decided at a size'; the mode of record marked, the ratio of the two needs given"),
        apl_off=("three ways at its largest half: read once; this experiment's own reader (all 11 control "
                 "recordings set the curve); E150's own reading of record (a paired half of the control flies "
                 "sets the curve)"),
        missing=("a pair that cannot be read by its own flies is left out of both modes' draws and counted; it is "
                 "not read once in its place"),
        not_both_ways="the grid's sets, part K's subsets and part H; (a) stays by the mode of record",
        megamat=("stands as ruled (both ways; the name and the letter the check's mode's; a letter that differs a "
                 "near-tie); added: its need, lower bound and range quoted both ways wherever quoted, a name that "
                 "differs under one letter written with both names, its check's differences beside the SD of its "
                 "values over the set"),
    ),
    process=dict(
        fast_path=("all 20's read-once path was vectorized (`_all20_once_fast`; on main ae12b11, made as 1618aca "
                   "before a rebase); it changes no other reading's path; part S checks it against the per-row "
                   "scoring before all 20 is read (largest difference 0.0 on 6 rows by 6 halves, both rules, the "
                   "nine and the grid at 1000) and was rerun from the start; part B repeats the check over all 36 "
                   "rows of the nine"),
        first_tables=("the first run's rows of the six, set i and set j were overwritten by the rerun, from the "
                      "same kept own reads and seeded draws; not a code error, so no dated copy was due"),
        commits=("parts S, V and H's provenance name 1618aca, 584b397 and 5177761, which a rebase replaced by "
                 "ae12b11, d0d7d86 and abda231; part K's c3c7105 is on main; at all of them the script is git "
                 "blob 407a99ac517c5c5ea8254f44da9e8c29b4fd28e4, and kcq/ and the experiments it imports do not "
                 "differ from main's"),
        dirty=("queue_dirty is true for parts S and K: the flag is of the whole checkout, which other "
               "experiments' code subagents share (an inference: the provenance lists no file); from part B on "
               "the provenance carries the script's sha256, its git blob and whether it is committed"),
        redo='nothing is re-read',
    ),
    part_b=dict(
        what=("beside, before part M: no megamat reading, no name, no letter; strength; its tables "
              "part_b_need_by_size.csv, part_b_both_ways.csv, part_b_largest.csv, part_b_spread.csv, "
              "part_b_all20_draws.csv and part_b_all20_by_odors.csv"),
        identity=("at halves of 2 over the nine each reading's row in its mode of record returns part S's and "
                  "part V's within 1e-9; a miss is a code error: chat.md before any re-read, the first tables "
                  "kept under a dated name; it is not (z)"),
        cost='about 12,000 reads of saved runs, no simulation; all 20 timed at its first 200 reads',
    ),
    discipline=("megamat is read last: part M refuses before this record is committed and part B's tables exist; "
                "`--part rulings` is not run again (the note has grown, and the first record is not rewritten)"),
    edits=dict(before_part_b=['1', '2', '3', '6'], before_part_m=['4'], before_the_score=['5'],
               order=['tests', 'commit', 'rulings_m', 'commit the record', 'b', 'm', 'o', 'score'],
               note='the edits are in notes/E169_rulings.md'),
)

DEFINITIONS: Dict[str, str] = {
    'readings': "megamat's four (part M); validation2's six (set k), sets i and j, all 20 under a scale per fly with "
                'the anchor rule beside; the APL16 panel with APL on and APL off; beside, the two mixture panels',
    'sets': "the nine at pn_inhadd 1000 (E150's SETS['inhadd1000']), a value the mean over T; the grid's eight cells "
            "at each of its three rungs (E158's CELLS), a value the mean over the eight wirings",
    'error': "strength by odor in the reading's one-fly units of all its flies (E154's part_split on the saved parts, "
             "kcq/population_fit.py's units); the pattern of sharing and all views beside; read once by all the "
             "reading's flies and a half changing the reference only where the reading's check passes, otherwise "
             f'each half by its own flies on {N_OWN_SPLITS} seeded splits',
    'consistency': f'Spearman rho over a set between its values against two disjoint halves of k flies, over '
                   f'{N_DRAWS} seeded draws (E143\'s disjoint_halves, seed {DRAW_SEED}) or every division where there '
                   f'are fewer: the median and the least (the {LEAST_PERCENTILE:g}th percentile with more than '
                   f'{SPLITS_ALL_MAX} draws)',
    'parts': 'the signal the covariance over the set between the values against the two halves, averaged over the '
             'draws; the noise the variance within a half less the signal; the rule: noise falls as 1 / k',
    'need': f'{NEED_FACTOR:g} x the noise of one fly over the signal, both at halves of {PARTS_HALF}; a signal not '
            'positive: "no gain with number"',
    'range': 'the need with each fly left out, and each pair left out where the reading has six or more',
    'lower_bound': "megamat's need with the signal replaced by the variance over the set of the values against all "
                   'four flies',
    'megamat_odors': "megamat's 17 of record and the 16 without aa",
    'part_k': f'{N_SUBSETS_OF_FOUR} seeded subsets of four (seed {SUBSET_SEED}) at each reading with {K_MIN_FLIES} or '
              "more flies, each subset's need from its own three divisions, against the reading's own",
    'flies_that_exist': "megamat's four with the fifth beside; the 14 older flies, 4 readable now (E159's group 'noise "
                        "SD'); each megamat odor but aa given to 6 to 14 older flies (E159's inventory_odors.csv)",
}
IDENTITIES: Dict[str, str] = {
    '1': "E143's table by the size of a half over all its settings (count_consistency.csv: median, lo, hi, "
         "share_ge_high, share_lt_low, n_settings) returns through `values` read once and `consistency_draws` with "
         "E143's draws (disjoint_halves, 200, seed 0) on E152's and E148's saved parts (E135's three settings on the "
         "APL16 panel read by E143's read path, part views)",
    '2': "E150's and E151's rows of the entry's table (strength over the nine at each reading's largest half, median "
         "and least) return through `own_errors` on E150's and E151's splits and `consistency_draws` / `summary`",
    '2b': "the own reader (`read_half`) returns E152's saved own reading (E148's at megamat; E151's saved errors for "
          "all 20) of the family on P3 at both halves of each reading's first split (APL off with E150's paired "
          "control half)",
    '3': "megamat's nine return E143's calyx.json kc_soma/inhadd1000 (median -0.17, least -0.23) and calyx_no_aa.json "
         "(0.52 / 0.28) read once on E143's three splits",
    'tolerance': f'{IDENTITY_TOL:g} on every compared value ({READER_TOL:g} on the reader\'s parts)',
}
HOLDS: Tuple[str, ...] = (
    'no simulation, no model run, no olfsysm change; nothing fitted, searched, chosen or weighted',
    'no measure, gate, yardstick, rule for partial panels or class of record changed; the names are descriptions',
    "validation2 has served once as a test set (E138's item 6); nothing here is chosen from that regression's classes "
    'or readings',
    'the mixtures held out and described only', "Pratyush's hemibrain only (the saved runs); no connectome table",
    "Remy's processed data without the bouton fly 2022-10-21 fly02 and without her older megamat soma flies, of which "
    "only E159's saved stimulus-list tables are read", "Yang's processed products only",
    'whether Remy is asked is not decided here',
)


def lock_files() -> Dict[str, Path]:
    """The files the statistics and identities rest on (their sha256 in the lock)."""
    r = H.shared_dir() / 'results'
    out = {
        'e134_lock': H.HERE / 'experiments' / 'E134_lock.json',
        'e143_lock': H.HERE / 'experiments' / 'E143_lock.json',
        'e143_count': r / E143 / 'count_consistency.csv', 'e143_calyx': r / E143 / 'calyx.json',
        'e143_calyx_no_aa': r / E143 / 'calyx_no_aa.json',
        'e150_lock': H.HERE / 'experiments' / 'E150_lock.json',
        'e150_summary': r / E150 / 'part_a_consistency_summary.csv',
        'e150_check': r / E150 / 'part_a_read_once_check.csv',
        'e151_lock': H.HERE / 'experiments' / 'E151_lock.json',
        'e151_summary': r / E151 / 'part_a_consistency_summary.csv', 'e151_errors': r / E151 / 'views' / 'errors.parquet',
        'e152_lock': H.HERE / 'experiments' / 'E152_lock.json', 'e158_lock': H.HERE / 'experiments' / 'E158_lock.json',
        'e148_settings': r / E148 / 'views' / 'settings.parquet',
        'e159_fly_odors': r / E159 / 'inventory_fly_odors.csv', 'e159_odors': r / E159 / 'inventory_odors.csv',
    }
    for st in ('kc_soma', 'kc_claw', 'pn_dendrite', 'pn_bouton'):
        out[f'e148_flies_{st}'] = r / E148 / 'views' / f'flies__{st}_megamat_on.parquet'
    for rd in ('validation2_k', 'validation2_i', 'validation2_j', 'apl16_on', 'apl16_off', 'cmix', 'kmix'):
        out[f'e152_parts_{rd}'] = r / E152 / 'views' / f'parts_{rd}.parquet'
        out[f'e152_flies_{rd}'] = r / E152 / 'views' / f'flies_{rd}.parquet'
    return out


def _rel(p: Path) -> str:
    return str(p).replace(str(H.shared_dir()), '<shared>').replace(str(H.HERE), '<repo>')


def _resolve(s: str) -> Path:
    return Path(s.replace('<shared>', str(H.shared_dir())).replace('<repo>', str(H.HERE)))


def e158_views_manifest() -> dict:
    """The grid's saved views (E158's results/.../views/*.parquet): the sha256 of the sorted lines '<name> <sha256>',
    and their number."""
    d = H.shared_dir() / 'results' / E158 / 'views'
    lines = sorted(f'{p.name} {_sha256(p)}' for p in d.glob('*.parquet'))
    return dict(n=len(lines), sha256=hashlib.sha256('\n'.join(lines).encode()).hexdigest(), path=_rel(d))


def readings_record() -> dict:
    """Per reading: its label, role, key, table, input, flies (names), odors and sizes of a half."""
    out = {}
    for r in READINGS:
        fl = reading_flies(r.name)
        out[r.name] = dict(label=r.label, role=r.role, key=r.key, table=r.table, input=r.input, flies=list(fl),
                           n_flies=len(fl), odors=list(reading_odors(r.name)), kept_odors=kept_odors(r.name),
                           sizes=sizes_of(r.name), first_split=[list(x) for x in first_split(r.name)],
                           saved_own_ok=SAVED_OWN_OK[r.name], once_only=r.name in ONCE_ONLY)
    return out


def lock_contents() -> dict:
    """The lock: the entry's definitions tied to the code, the readings' flies and odors, the sets' members, the draws
    and seeds, the names, the outcomes, the identities, OPEN_POINTS, the holds and every input file's sha256."""
    rec = dict(
        experiment=EXPERIMENT, part='lock (part L)', script=SCRIPT, planner=PLANNER, entry=ENTRY, host=_host(),
        time=_now(), commits=H.code_commits(), definitions=DEFINITIONS, readings=readings_record(),
        sets={k: dict(members=list(m), wirings=list(w)) for k, (m, w) in sets().items()},
        draws=dict(n_draws=N_DRAWS, draw_seed=DRAW_SEED, n_own_splits=N_OWN_SPLITS, own_seed=OWN_SEED,
                   check_tol=CHECK_TOL, splits_all_max=SPLITS_ALL_MAX, least_percentile=LEAST_PERCENTILE,
                   n_subsets_of_four=N_SUBSETS_OF_FOUR, subset_seed=SUBSET_SEED, k_min_flies=K_MIN_FLIES),
        rule=dict(target_rho=TARGET_RHO, need_factor=NEED_FACTOR, parts_half=PARTS_HALF,
                  range_pairs_min=RANGE_PAIRS_MIN),
        thresholds=dict(decided_median=DECIDED_MEDIAN, decided_least=DECIDED_LEAST, rises_by=RISES_BY,
                        rule_tol=RULE_TOL, four_share=FOUR_SHARE, four_factor=FOUR_FACTOR,
                        within_reach_max=WITHIN_REACH_MAX, at_edge=list(AT_EDGE), out_of_reach_lb=OUT_OF_REACH_LB),
        views=list(VIEWS), names=NAMES, outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER),
        outcome_rule="the first of (z), (b), (c), (a), (d) that applies, on strength over the nine at megamat's 16 "
                     'odors; (e) to (i) beside',
        identities=IDENTITIES, identity_tolerance=IDENTITY_TOL,
        table_rows=[dict(reading=r, source=s, keys=k, entry=list(v)) for r, s, k, v in TABLE_ROWS],
        open_points=[dict(p) for p in OPEN_POINTS], holds=list(HOLDS),
        files={k: dict(path=_rel(p), bytes=p.stat().st_size, sha256=_sha256(p)) for k, p in lock_files().items()},
        e158_views=e158_views_manifest())
    return json.loads(json.dumps(_jsonable(rec)))


def _strip(d: Mapping) -> dict:
    return {k: v for k, v in d.items() if k not in ('time', 'host', 'commits')}


STAT_PATTERNS: Tuple[str, ...] = ('part_s*', 'part_v*', 'part_k*', 'part_m*', 'part_o*', 'score*')


def stats_written() -> List[str]:
    found = []
    for pat in STAT_PATTERNS:
        found += [str(p) for p in results_dir().glob(pat)]
    return sorted(found)


def part_lock() -> dict:
    """Writes experiments/E169_lock.json and results/.../lock.json (the same bytes) and lock.sha256 (sha256sum's
    format); refuses to rewrite a lock that differs, or to write one after any statistic of parts S to W."""
    lock = lock_contents()
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if _strip(old) == _strip(lock):
            print(f'{old_p} exists with these contents: not rewritten', flush=True)
            return dict(old, sha256=_sha256(old_p))
        raise RuntimeError(f'{old_p} exists and differs: the lock is not rewritten')
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(lock, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    sha = _sha256(LOCK_COPY)
    (results_dir() / 'lock.sha256').write_text(f'{sha}  {LOCK_NAME}\n')
    print(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {sha}); commit {LOCK_COPY.name} before any other part',
          flush=True)
    return dict(lock, sha256=sha)


def check_lock_constants(lock: Mapping) -> None:
    """The code's readings, sets, draws and open points are the lock's (ValueError otherwise)."""
    bad = []
    if sorted(lock.get('readings') or {}) != sorted(r.name for r in READINGS):
        bad.append('readings')
    for k, (m, w) in sets().items():
        if ((lock.get('sets') or {}).get(k) or {}).get('members') != list(m):
            bad.append(f'set {k}')
    d = lock.get('draws') or {}
    if (d.get('n_draws'), d.get('draw_seed'), d.get('n_own_splits'), d.get('own_seed')) != (
            N_DRAWS, DRAW_SEED, N_OWN_SPLITS, OWN_SEED):
        bad.append('draws')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None, check: bool = True) -> dict:
    """The committed lock (no uncommitted change, the same bytes as the shared copy, its files unchanged, the code's
    constants the lock's); its sha256 in 'sha256'. PermissionError otherwise (ValueError for a changed file)."""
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
    if check:
        for name, e in (lock.get('files') or {}).items():
            if _sha256(_resolve(e['path'])) != e['sha256']:
                raise ValueError(f"{name} ({e['path']}) differs from the lock's sha256")
        check_lock_constants(lock)
    lock['sha256'] = _sha256(copy)
    return lock


def provenance(part: str, lock: Mapping, **extra) -> None:
    commits = _C.get('commits_at_start') or H.code_commits()
    script = _C.get('script_at_start') or {}
    _write_json(results_dir() / f'provenance_{part}.json',
                dict(part=part, script=SCRIPT, **commits, **script, host=_host(), time=_now(),
                     lock_sha256=lock.get('sha256'), **extra))


# ---------------------------------------------------------------------------
# part views and the identities

def e143_views_dir() -> Path:
    return local_dir('e143_views')


def part_views(jobs: int = 1) -> dict:
    """E143's read path (`E143.read_setting` inside `E143.views_at`) for E135_ON_APL16 on the APL16 input, into
    outputs/E169_flies_per_half/e143_views/ (E143's count read them there; E152's views hold E143's 19 others); no
    simulation."""
    lock = require_lock()
    M = _modules()
    t0 = time.time()
    rows = []
    with M.E143.views_at(e143_views_dir()):
        for nm in E135_ON_APL16:
            p = M.E143.views_path(nm, 'apl16')
            if p.exists():
                rows.append(dict(setting=nm, status='saved before'))
                continue
            df = M.E143.read_setting(M.E143.SETTING_BY_NAME[nm], 'apl16')
            rows.append(dict(setting=nm, status='no runs' if df is None else f"read {int(df['n_wirings'].iloc[0])}"))
            print(f'E169 views {nm} apl16: {rows[-1]["status"]}', flush=True)
    rec = dict(rows=rows, seconds=round(time.time() - t0, 1), dir=str(e143_views_dir()))
    provenance('views', lock, **rec)
    return rec


def _e143_count_side(key: str):
    """E143's Side of a count key from this experiment's data path: E152's saved 'all' rows (E148's at megamat) of
    E143's settings with role 'setting', plus E135's three on the APL16 panel from part views; the flies' parts and
    their one-fly units (kcq.population_fit's `_one_fly_unit`)."""
    from kcq import population_fit as PF
    M = _modules()
    reading = E143_COUNT_KEYS[key]
    tab = M.E152.table_of(reading)
    names = M.E143.setting_names()
    rows = _half_rows(tab, 'all', names)
    T = list(T_WIRINGS)
    fparts, units, mparts = {}, {}, {}
    extra = None
    if reading.startswith('apl16/'):
        with M.E143.views_at(e143_views_dir()):
            fs = [M.E143.views_path(nm, 'apl16') for nm in E135_ON_APL16]
        missing = [str(f) for f in fs if not f.exists()]
        if missing:
            raise RuntimeError(f'{missing}: run --part views first')
        ex = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
        extra = ex[ex['key'].astype(str) == M.E143.side_key(key)]
    idx = [(n, w) for n in names for w in T]
    for q, fdf in tab.fly_parts.items():
        A = fdf.to_numpy(dtype=float)
        fparts[q] = A
        units[q] = float(PF._one_fly_unit(A))
        m = rows[q].reindex(columns=fdf.columns) if q in rows else None
        if m is None:
            continue
        if extra is not None:
            x = extra[extra['part'].astype(str) == q]
            xw = x.pivot_table(index=['setting', 'wiring'], columns='entry', values='value', aggfunc='first')
            xw.index = xw.index.set_names(['name', 'wiring'])
            m = pd.concat([m, xw.reindex(columns=fdf.columns)])
        mparts[q] = m.reindex(pd.MultiIndex.from_tuples(idx, names=['name', 'wiring'])).to_numpy(dtype=float)
    return M.E143.Side(key=key, flies=list(tab.flies), fly_parts={q: fparts[q] for q in mparts},
                       units={q: units[q] for q in mparts}, model=mparts,
                       rows=pd.MultiIndex.from_tuples(idx, names=['setting', 'wiring']))


def identity_e143_count() -> pd.DataFrame:
    """Identity 1: E143's count table through this experiment's data path and `consistency_draws` with E143's draws."""
    M = _modules()
    ref = pd.read_csv(_shared('results', E143, 'count_consistency.csv'))
    rows = []
    for _, r in ref.iterrows():
        key = str(r['key'])
        if key not in E143_COUNT_KEYS:
            continue
        sd = _e143_count_side(key)
        n, k = len(sd.flies), int(r['half'])
        hv = M.E143.disjoint_halves(n, k)
        W = np.vstack([M.E143.half_weights(n, [a for a, _ in hv]), M.E143.half_weights(n, [b for _, b in hv])])
        col = M.E143.stage_error_col(sd.key, ('strength',))
        with M.E143.views_at(e143_views_dir()):
            v = M.E143.setting_values(M.E143.side_errors(sd, W, ('strength',), col), sd)
        have = [nm for nm in M.E143.setting_names() if nm in v.columns and v[nm].notna().all()]
        va, vb = v.iloc[:len(hv)][have].to_numpy(), v.iloc[len(hv):][have].to_numpy()
        rho = consistency_draws(va, vb)
        f = rho[np.isfinite(rho)]
        got = dict(n_settings=len(have), median=float(np.median(f)), lo=float(np.quantile(f, 0.05)),
                   hi=float(np.quantile(f, 0.95)), share_ge_high=float(np.mean(f >= 0.8)),
                   share_lt_low=float(np.mean(f < 0.5)))
        for c, gv in got.items():
            rows.append(dict(identity='1', what=f'{key} half {k} {c}', expected=float(r[c]), got=float(gv),
                             diff=abs(float(r[c]) - float(gv)), passed=bool(abs(float(r[c]) - float(gv)) <=
                                                                           IDENTITY_TOL)))
    return pd.DataFrame(rows)


def table_splits(reading: str) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """The splits E150 or E151 read the entry's table's row on (E150's `panel_splits`, E151's `set_splits`)."""
    M = _modules()
    if is_all20(reading):
        return M.E151.set_splits(M.E151.ALL20)
    if reading in ('validation2/i', 'validation2/j'):
        return M.E151.set_splits(reading.split('/')[1])
    return M.E150.panel_splits(READING_BY_NAME[reading].key)


def identity_table() -> pd.DataFrame:
    """Identity 2: the entry's table's rows of E150 and E151 (strength over the nine at the largest half, median and
    least) through `own_errors` on their splits (E150's paired control halves at APL off, as saved) and `summary`."""
    rows = []
    s150 = pd.read_csv(_shared('results', E150, 'part_a_consistency_summary.csv'))
    s151 = pd.read_csv(_shared('results', E151, 'part_a_consistency_summary.csv'))
    for reading, src, keys, entry in TABLE_ROWS:
        if src == E150:
            ref = s150[(s150['key'] == keys['key']) & (s150['view'] == 'strength') & (s150['set'] == 'inhadd1000')]
        else:
            ref = s151[(s151['set'] == keys['set']) & (s151['odors'] == keys['odors']) & (s151['view'] == 'strength')
                       & (s151['settings'] == 'inhadd1000')]
        ref = ref.iloc[0]
        sp = table_splits(reading)
        old = SAVED_OWN_OK.get(reading)
        SAVED_OWN_OK[reading] = True          # the identity reads E150's saved halves (APL off's paired curve)
        try:
            vals = values(reading, 'nine', sp, 'own', ('strength',), read=False)['strength']
        finally:
            SAVED_OWN_OK[reading] = old
            for k in [k for k in _C if isinstance(k, tuple) and k[:2] == ('own', reading)]:
                del _C[k]
        sm = summary(consistency_draws(*vals))
        for c, gv in (('median', sm['median']), ('least', sm['least']), ('n_splits', sm['n_finite'])):
            ev = float(ref[c])
            rows.append(dict(identity='2', what=f'{reading} {c}', expected=ev, got=float(gv), diff=abs(ev - float(gv)),
                             passed=bool(abs(ev - float(gv)) <= IDENTITY_TOL)))
        rows.append(dict(identity='2', what=f'{reading} entry rounded', expected=float(entry[0]),
                         got=round(sm['median'], 2), diff=abs(entry[0] - round(sm['median'], 2)),
                         passed=bool(abs(entry[0] - round(sm['median'], 2)) < 0.005 + 1e-12
                                     and abs(entry[1] - round(sm['least'], 2)) < 0.005 + 1e-12)))
    return pd.DataFrame(rows)


def identity_reader() -> pd.DataFrame:
    """Identity 2b: `read_half` of the family on IDENTITY_WIRING at both halves of each reading's first split against
    the saved own reading (E152's parts, E148's at megamat, E151's errors for all 20; APL off with E150's paired
    control half), largest absolute difference."""
    M = _modules()
    rows = []
    for reading in MAIN_READINGS + BESIDE_READINGS + ('megamat/kc_soma', 'megamat/kc_claw'):
        a, b = first_split(reading)
        runs = member_runs(READING_BY_NAME[reading].input, 'nine', FAMILY, [IDENTITY_WIRING])
        run = runs[IDENTITY_WIRING]
        for hi, h in enumerate((a, b)):
            if is_all20(reading):
                got = read_half(reading, run, IDENTITY_WIRING, h)
                s = _all20_saved_own(reading)
                s = s[(s['half'] == sub_name(h)) & (s['name'] == FAMILY) & (s['wiring'] == IDENTITY_WIRING)].iloc[0]
                d = max(abs(float(got[v]) - float(s[v])) for v in ('strength', 'sharing', 'breadth', 'all'))
                n = 4
            else:
                on_half = None
                if reading == 'apl16/off':
                    subs_on = M.E150.key_subsets('kc_soma/apl16/on')
                    subs_off = M.E150.key_subsets('kc_soma/apl16/off')
                    on_half = tuple(subs_on[subs_off.index(tuple(h))])
                got = read_half(reading, run, IDENTITY_WIRING, h, on_half)
                t = table(reading, 'nine')
                lab = saved_halves(reading, 'nine')[tuple(sorted(h))]
                rr = _half_rows(t, lab, [FAMILY])
                exp = {f'{q}:{e}': float(v) for q, df in rr.items()
                       for e, v in df.loc[(FAMILY, IDENTITY_WIRING)].items()}
                common = [c for c in exp if c in got]
                diffs = [abs(got[c] - exp[c]) for c in common if np.isfinite(exp[c]) or np.isfinite(got[c])]
                nanmis = sum(1 for c in common if np.isfinite(exp[c]) != np.isfinite(got[c]))
                d = max([x for x in diffs if np.isfinite(x)] + [0.0]) + (np.inf if nanmis else 0.0)
                n = len(common)
                if len(common) < len(exp):
                    d = np.inf
            rows.append(dict(identity='2b', what=f'{reading} family {IDENTITY_WIRING} half {"ab"[hi]} '
                                                 f'{sub_name(h)} ({n} values)', expected=0.0, got=float(d),
                             diff=float(d), passed=bool(d <= READER_TOL)))
    return pd.DataFrame(rows)


def identity_megamat() -> pd.DataFrame:
    """Identity 3: megamat's nine, read once on E143's three splits, against E143's calyx.json and calyx_no_aa.json
    (kc_soma/inhadd1000 median and min)."""
    M = _modules()
    rows = []
    for reading, f in (('megamat/kc_soma', 'calyx.json'), ('megamat/kc_soma/no_aa', 'calyx_no_aa.json')):
        ref = json.loads(_shared('results', E143, f).read_text())['groups']['kc_soma/inhadd1000']
        sp = M.E143.stage_splits(len(reading_flies(reading)))
        va, vb = values(reading, 'nine', sp, 'once', ('strength',))['strength']
        rho = consistency_draws(va, vb)
        for c, gv in (('median', float(np.nanmedian(rho))), ('min', float(np.nanmin(rho)))):
            rows.append(dict(identity='3', what=f'{reading} {c}', expected=float(ref[c]), got=gv,
                             diff=abs(float(ref[c]) - gv), passed=bool(abs(float(ref[c]) - gv) <= IDENTITY_TOL)))
    return pd.DataFrame(rows)


def part_identity() -> dict:
    """The identities (1, 2, 2b, 3): identity.csv and identity.json (with the lock's sha256); outcome (z) if one
    fails."""
    lock = require_lock()
    t0 = time.time()
    parts = []
    for fn in (identity_e143_count, identity_table, identity_reader, identity_megamat):
        df = fn()
        parts.append(df)
        print(f'E169 identity {fn.__name__}: {int(df["passed"].sum())} of {len(df)} passed', flush=True)
    df = pd.concat(parts, ignore_index=True)
    p = _write_csv(df, 'identity.csv')
    by = {k: dict(n=int(len(g)), passed=int(g['passed'].sum()), largest_diff=float(g['diff'].max()))
          for k, g in df.groupby('identity', sort=False)}
    rec = dict(experiment=EXPERIMENT, part='identity', passed=bool(df['passed'].all()), by_identity=by,
               failed=df[~df['passed']].to_dict('records'), lock_sha256=lock['sha256'], table_sha256=_sha256(p),
               host=_host(), time=_now(), seconds=round(time.time() - t0, 1), commits=H.code_commits(),
               note='the identities only: no consistency is read by size over a calyx-only set before the rulings')
    _write_json(results_dir() / 'identity.json', rec)
    print(f"E169 identity: {'passed' if rec['passed'] else 'FAILED (outcome (z))'}", flush=True)
    return rec


def require_identity(lock: Mapping) -> dict:
    p = results_dir() / 'identity.json'
    if not p.exists():
        raise PermissionError('identity.json is missing: --part identity first')
    rec = json.loads(p.read_text())
    if not rec.get('passed'):
        raise PermissionError('an identity failed: outcome (z), it stops at the lock')
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError('identity.json was not read under the committed lock')
    return rec


# ---------------------------------------------------------------------------
# the rulings

def rulings_contents() -> dict:
    """The rulings' record: RULINGS, the note's sha256 as it stood when it was written, the lock's and identity.json's
    sha256."""
    return json.loads(json.dumps(_jsonable(dict(
        experiment=EXPERIMENT, record="the planner's rulings on the lock's open points (not the lock)",
        planner=RULINGS_PLANNER, note=RULINGS_NOTE, note_sha256=_sha256(_shared(RULINGS_NOTE)),
        rulings=RULINGS, lock_sha256=_sha256(LOCK_COPY),
        identity_json_sha256=_sha256(results_dir() / 'identity.json'), host=_host(), time=_now(),
        commits=H.code_commits()))))


def part_rulings() -> dict:
    """The planner's rulings on OPEN_POINTS (RULINGS) recorded beside the lock: experiments/E169_rulings.json and
    results/.../rulings.json (the same bytes); refused while RULINGS is None or before the identities passed."""
    if RULINGS is None:
        raise PermissionError("RULINGS is None: the planner has not ruled on the lock's open points")
    lock = require_lock()
    require_identity(lock)
    rec = rulings_contents()
    shared = results_dir() / RULINGS_NAME
    old_p = RULINGS_COPY if RULINGS_COPY.exists() else (shared if shared.exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if _strip(old) == _strip(rec):
            return dict(old, sha256=_sha256(old_p))
        raise RuntimeError(f'{old_p} exists and differs: the rulings record is not rewritten')
    txt = json.dumps(rec, indent=1) + '\n'
    RULINGS_COPY.write_text(txt)
    shared.write_text(txt)
    print(f'wrote {RULINGS_COPY} and {shared}; commit {RULINGS_COPY.name} before part S', flush=True)
    return dict(rec, sha256=_sha256(RULINGS_COPY))


def require_rulings() -> dict:
    """The committed rulings record (parts S, V, K, M, O and the score refuse before it), with the code's RULINGS and
    the committed lock's sha256."""
    from kcq import stage_readings as R
    if not RULINGS_COPY.exists():
        raise PermissionError(f"{RULINGS_COPY.name}: no rulings on the lock's open points yet")
    if not R._committed(RULINGS_COPY):
        raise PermissionError(f'{RULINGS_COPY.name} is not committed (or has uncommitted changes)')
    shared = results_dir() / RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != RULINGS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {RULINGS_COPY.name}')
    rec = json.loads(RULINGS_COPY.read_text())
    if rec.get('rulings') != json.loads(json.dumps(_jsonable(RULINGS))):
        raise ValueError("the code's RULINGS differ from the committed record")
    if rec.get('lock_sha256') != _sha256(LOCK_COPY):
        raise ValueError('the rulings record names another lock')
    rec['sha256'] = _sha256(RULINGS_COPY)
    return rec


def _require_all() -> Tuple[dict, dict]:
    lock = require_lock()
    require_identity(lock)
    return lock, require_rulings()


# ---------------------------------------------------------------------------
# the parts (the rulings' edits 2 to 12)

# the tied modes (ruling check_scope): a reading takes the mode of the reading it is tied to; its own check is tabled
MODE_TIES: Dict[str, str] = {'megamat/kc_soma/no_aa': 'megamat/kc_soma',
                             'validation2/all20/anchor': 'validation2/all20/scale_per_fly',
                             PART16: 'megamat/kc_soma'}
# part K's readings of record for (a) (ruling outcome_a_scope) and the anchor rule's beside
K_RECORD: Tuple[str, ...] = ('validation2/i', 'validation2/all20/scale_per_fly', 'apl16/on', 'apl16/off')
K_BESIDE: Tuple[str, ...] = ('validation2/all20/anchor',)
# all 20's fallback (ruling own_reads_cost)
ALL20_FALLBACK_SIZES: Tuple[int, ...] = (2, 3, 4, 6, 8, 10)
ALL20_PROJECTION_MAX_S = 6 * 3600.0
# part H (outcome (h)): the APL16 panel by fly
H_READINGS: Tuple[str, ...] = ('apl16/on', 'apl16/off')
H_SEED = 0
# megamat (part M): the readings named (16 odors, the outcome's; 17 beside) and those with values only
M_NAMED: Tuple[str, ...] = ('megamat/kc_soma/no_aa', 'megamat/kc_soma')
M_VALUES_ONLY: Tuple[str, ...] = (PART16, 'megamat/kc_claw', 'megamat/kc_soma/fifth')
M_SETS: Tuple[str, ...] = ('nine', 'grid_a1000')
# part planted: ideal flies (no recording, no run)
PLANTED_FLIES: Tuple[int, ...] = (6, 8, 11, 20)
PLANTED_MEMBERS: Tuple[int, ...] = (8, 9)
PLANTED_NOISE: Tuple[float, ...] = (1.0, 3.0, 10.0)
N_PLANTINGS, PLANTED_SEED = 100, 169
PAIRS_FLIES, PAIRS_NOISE, PAIRS_SHARED, PAIRS_MEMBERS = 8, 6.0, (0.0, 0.5, 1.0), (9, 300)


def script_record() -> dict:
    """The script as it stands: its sha256, its git blob and whether it is committed (kcq.stage_readings'
    `_committed`: tracked, no uncommitted change)."""
    import subprocess
    from kcq import stage_readings as R
    path = H.HERE / SCRIPT
    try:
        blob = subprocess.run(['git', 'hash-object', str(path)], cwd=H.HERE, capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception as e:      # noqa: BLE001 (recorded, never fatal)
        blob = f'unknown ({type(e).__name__})'
    return dict(script_sha256=_sha256(path), script_git_blob=blob, script_committed=bool(R._committed(path)))


def _start(part: str) -> None:
    """The code's commits and the script's record at a part's start (its provenance records these, not the tree at its
    end; ruling before part M, edit 2)."""
    _C['commits_at_start'] = H.code_commits()
    _C['script_at_start'] = script_record()
    _C['part_t0'] = time.time()


def _merge_write(df: pd.DataFrame, name: str, readings: Sequence[str]) -> Path:
    """Writes a part's table, keeping the rows of readings not in `readings` that the file already holds (a part run
    with --readings replaces those readings' rows only)."""
    p = results_dir() / name
    if p.exists() and 'reading' in df.columns:
        old = pd.read_csv(p)
        if 'reading' in old.columns:
            old = old[~old['reading'].isin(list(readings))]
            df = pd.concat([old, df], ignore_index=True) if len(old) else df
    return _write_csv(df, name)


def modes(readings: Sequence[str], read: bool = True) -> pd.DataFrame:
    """Each reading's read-once check (its own once, own, diff and passed columns) and its mode: its own check's, or
    the check of the reading it is tied to (MODE_TIES; `mode_from` names it; `own_mode` its own check's mode)."""
    need = list(dict.fromkeys(list(readings) + [MODE_TIES[r] for r in readings if r in MODE_TIES]))
    recs = {r: read_once_check(r, read) for r in need}
    rows = []
    for r in readings:
        rec = dict(recs[r])
        src = MODE_TIES.get(r, r)
        rec['own_mode'] = rec.get('mode')
        rec['mode'] = recs[src]['mode']
        rec['mode_from'] = src
        rows.append(rec)
    return pd.DataFrame(rows)


def _mode_of(reading: str) -> str:
    """A reading's mode from part S's checks (part M's for megamat)."""
    f = 'part_m_check.csv' if reading.startswith('megamat/') else 'part_s_check.csv'
    p = results_dir() / f
    if not p.exists():
        raise RuntimeError(f'{f} is missing: run its part first')
    m = pd.read_csv(p).set_index('reading')['mode']
    return str(m[reading])


def table_of_record() -> pd.DataFrame:
    """The entry's table's rows of E150 and E151 (the values of record, at their own splits: 5 and 6, 3 and 4, ...),
    quoted beside the curves (ruling odd_number_of_flies)."""
    s150 = pd.read_csv(_shared('results', E150, 'part_a_consistency_summary.csv'))
    s151 = pd.read_csv(_shared('results', E151, 'part_a_consistency_summary.csv'))
    rows = []
    for reading, src, keys, entry in TABLE_ROWS:
        if src == E150:
            r = s150[(s150['key'] == keys['key']) & (s150['view'] == 'strength') & (s150['set'] == 'inhadd1000')]
        else:
            r = s151[(s151['set'] == keys['set']) & (s151['odors'] == keys['odors']) & (s151['view'] == 'strength')
                     & (s151['settings'] == 'inhadd1000')]
        r = r.iloc[0]
        sp = table_splits(reading)
        sizes = sorted({(len(a), len(b)) for a, b in sp})
        rows.append(dict(reading=reading, source=src, halves=' / '.join(f'{a} and {b}' for a, b in sizes),
                         n_splits=int(r['n_splits']), median=float(r['median']), least=float(r['least'])))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the grid's reader identity (ruling grid_identity; edit 4)

GRID_ID_READINGS: Tuple[str, ...] = ('validation2/k', 'apl16/on', 'apl16/off', 'megamat/kc_soma', 'megamat/kc_claw')


def grid_identity_halves(reading: str) -> List[Tuple[Tuple[int, ...], str, Optional[Tuple[int, ...]]]]:
    """Two saved halves of a reading in E158's grid tables: (indices, E158's row label, the paired control half for
    APL off): the APL16 panel E134's paired split 0 ('p0a', 'p0b'), every other reading its first split."""
    M = _modules()
    tab = READING_BY_NAME[reading].table
    if tab in ('apl16/on', 'apl16/off'):
        sp = M.E158.apl16_paired_splits()[0]
        return [(tuple(sorted(int(i) for i in sp[tab][i])), f'p0{h}',
                 tuple(sorted(int(x) for x in sp['apl16/on'][i])) if tab == 'apl16/off' else None)
                for i, h in enumerate('ab')]
    a, b = first_split(reading)
    return [(a, sub_name(a), None), (b, sub_name(b), None)]


def _compare_parts(got: Mapping[str, float], exp: Mapping[str, float]) -> Tuple[float, int]:
    """The largest absolute difference between two flat parts (inf where an entry is missing or finite on one side
    only) and the number of entries compared."""
    common = [c for c in exp if c in got]
    if len(common) < len(exp):
        return np.inf, len(common)
    d = 0.0
    for c in common:
        a, b = float(got[c]), float(exp[c])
        if np.isfinite(a) != np.isfinite(b):
            return np.inf, len(common)
        if np.isfinite(a):
            d = max(d, abs(a - b))
    return d, len(common)


def part_identity_grid() -> dict:
    """The grid's reader identity: `read_half` of the family's cell on IDENTITY_WIRING at two saved halves of each
    reading with saved grid halves against E158's saved parts, within READER_TOL; identity_grid.csv and .json (the
    lock's sha256). A reading that misses has its grid halves all read here (`grid_saved_off`); it is not (z)."""
    lock = require_lock()
    require_identity(lock)
    rul = require_rulings()
    _start('identity_grid')
    rows = []
    for reading in GRID_ID_READINGS:
        runs = member_runs(READING_BY_NAME[reading].input, 'grid_a31p4', FAMILY_CELL, [IDENTITY_WIRING])
        t = table(reading, 'grid_a31p4')
        for h, lab, on_half in grid_identity_halves(reading):
            got = read_half(reading, runs[IDENTITY_WIRING], IDENTITY_WIRING, h, on_half)
            rr = _half_rows(t, lab, [FAMILY_CELL])
            exp = {} if rr is None else {f'{q}:{e}': float(v) for q, df in rr.items()
                                         for e, v in df.loc[(FAMILY_CELL, IDENTITY_WIRING)].items()}
            d, n = _compare_parts(got, exp) if exp else (np.inf, 0)
            rows.append(dict(identity='grid', reading=reading, table=READING_BY_NAME[reading].table,
                             what=f'{reading} {FAMILY_CELL} {IDENTITY_WIRING} {lab} {sub_name(h)} ({n} values)',
                             expected=0.0, got=float(d), diff=float(d), passed=bool(d <= READER_TOL)))
    df = pd.DataFrame(rows)
    p = _write_csv(df, 'identity_grid.csv')
    by = {t: bool(g['passed'].all()) for t, g in df.groupby('table', sort=False)}
    rec = dict(experiment=EXPERIMENT, part='identity_grid', passed=bool(df['passed'].all()), passed_by_table=by,
               failed=df[~df['passed']].to_dict('records'), lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
               table_sha256=_sha256(p), host=_host(), time=_now(), commits=_C['commits_at_start'],
               note="a reading that misses has its grid halves all read here (ruling grid_identity); not (z)")
    _write_json(results_dir() / 'identity_grid.json', rec)
    _C.pop('grid_off', None)
    print(f"E169 identity_grid: {int(df['passed'].sum())} of {len(df)} passed; by table {by}", flush=True)
    return rec


def require_identity_grid(lock: Mapping) -> dict:
    p = results_dir() / 'identity_grid.json'
    if not p.exists():
        raise PermissionError('identity_grid.json is missing: --part identity_grid first')
    rec = json.loads(p.read_text())
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError('identity_grid.json was not read under the committed lock')
    return rec


# ---------------------------------------------------------------------------
# the own reads ahead of the curves (edit 12: all 20 timed at its first size)

def _own_needed(reading: str, set_name: str, halves: Sequence[Tuple[int, ...]]) -> List[Tuple[int, ...]]:
    """The halves of `halves` a set's own reading still needs read: not saved in the tables (SAVED_OWN_OK), not in
    E151's saved errors for all 20 over the nine."""
    hs = list(dict.fromkeys(tuple(sorted(int(i) for i in h)) for h in halves))
    if is_all20(reading):
        if source_of(set_name) == 'nine':
            saved = set(_all20_saved_own(reading)['half'].astype(str))
            hs = [h for h in hs if sub_name(h) not in saved]
        return hs
    if SAVED_OWN_OK.get(reading):
        saved = saved_halves(reading, set_name)
        hs = [h for h in hs if h not in saved]
    return hs


def _count_reads(reading: str, set_name: str, halves: Sequence[Tuple[int, ...]]) -> int:
    """How many (member, wiring, half) reads the set's own files still lack for `halves`."""
    n = 0
    labs = [sub_name(h) for h in halves]
    for (m, w) in _set_rows_index(set_name):
        held = _own_index(own_path(reading, set_name, m, w))
        n += sum(1 for x in labs if x not in held)
    return n


def prefetch_reading(reading: str, mode: str, sizes: Sequence[int], jobs: int = 1,
                     sets_: Sequence[str] = SET_NAMES) -> Tuple[List[int], dict]:
    """Reads ahead every half a reading's curves need by own flies (no simulation). All 20 is timed at its first
    size, and read at ALL20_FALLBACK_SIZES if its projection passes ALL20_PROJECTION_MAX_S (ruling own_reads_cost).
    Returns (the sizes read, a record of the reads and the timing)."""
    rec = dict(reading=reading, mode=mode, sizes_planned=list(sizes), fallback=False)
    sizes = list(sizes)
    if mode != 'own':
        return sizes, rec
    t0 = time.time()
    need = {(s, k): _own_needed(reading, s, [h for ab in draws_at(reading, k, mode, s) for h in ab])
            for s in sets_ for k in sizes}
    first = sizes[0]
    n_first = sum(_count_reads(reading, s, need[(s, first)]) for s in sets_)
    for s in sets_:
        if need[(s, first)]:
            prefetch_own(reading, s, need[(s, first)], jobs)
    t1 = time.time() - t0
    rec.update(first_size=first, reads_first=int(n_first), seconds_first=round(t1, 1))
    if is_all20(reading) and len(sizes) > 1:
        rest = sum(_count_reads(reading, s, need[(s, k)]) for s in sets_ for k in sizes[1:])
        proj = t1 + t1 / max(n_first, 1) * rest
        rec.update(reads_rest=int(rest), projection_s=round(proj, 1))
        print(f'E169 {reading}: first size {first} read {n_first} in {t1:.0f} s; projection {proj / 3600:.2f} h',
              flush=True)
        if proj > ALL20_PROJECTION_MAX_S:
            sizes = [k for k in sizes if k in ALL20_FALLBACK_SIZES]
            rec['fallback'] = True
    for s in sets_:
        for k in sizes[1:]:
            if need[(s, k)]:
                prefetch_own(reading, s, need[(s, k)], jobs)
    rec.update(sizes=list(sizes), seconds=round(time.time() - t0, 1))
    return sizes, rec


def all20_odor_rows(reading: str, set_name: str, mode: str, sizes: Sequence[int]) -> List[dict]:
    """All 20 flies: per size the odors each half holds (given to at least one of its flies) and both halves hold,
    the median and the least over the draws (ruling: its small halves do not hold all 22 odors)."""
    M = _modules()
    fps = M.E151._fly_pops()
    flies = reading_flies(reading)
    given = [set(str(o) for o in fps[f].odors) for f in flies]
    rows = []
    for k in sizes:
        one, both = [], []
        for a, b in draws_at(reading, k, mode, set_name):
            oa = set().union(*(given[i] for i in a))
            ob = set().union(*(given[i] for i in b))
            one += [len(oa), len(ob)]
            both.append(len(oa & ob))
        rows.append(dict(reading=reading, set=set_name, mode=mode, half=int(k), n_draws=len(both),
                         n_odors=len(reading_odors(reading)), half_median=float(np.median(one)),
                         half_least=int(np.min(one)), both_median=float(np.median(both)), both_least=int(np.min(both)),
                         held='an odor is held by a half where at least one of its flies was given it'))
    return rows


def _shared_read_check() -> dict:
    """All 20's shared read (RULINGS cost.shared_read): one read of the family's run on P3 by each half of the first
    split, scored under both rules, against `read_half` under each rule (identity 2b's path)."""
    M = _modules()
    runs = member_runs('validation2', 'nine', FAMILY, [IDENTITY_WIRING])
    run = runs[IDENTITY_WIRING]
    d = 0.0
    for h in first_split('validation2/all20/anchor'):
        pop = M.E151.read_population(run, IDENTITY_WIRING, _all20_target('validation2/all20/anchor', h).cache)
        for r in ALL20_RULE:
            _, sc = M.E151.score_population(pop, _all20_target(r, h).ref)
            sep = read_half(r, run, IDENTITY_WIRING, h)
            d = max(d, abs(float(sc.views['strength']) - float(sep['strength'])), abs(float(sc.error) -
                                                                                      float(sep['all'])))
    return dict(largest_diff=d, passed=bool(d <= READER_TOL))


def part_s(jobs: int = 1, readings: Optional[Sequence[str]] = None) -> dict:
    """Part S: each main and beside reading's check and mode (tied ones by MODE_TIES), its own reads ahead (all 20
    timed), then its curve over every set and view (part_s_curves.csv with pearson_median), every draw
    (part_s_draws.csv: rho and Pearson r), all 20's odors per size (part_s_all20_odors.csv), the sizes read
    (part_s_sizes.csv) and the entry's values of record (part_s_of_record.csv); written reading by reading."""
    lock, rul = _require_all()
    require_identity_grid(lock)
    _start('part_s')
    readings = list(readings or (MAIN_READINGS + BESIDE_READINGS))
    t0 = time.time()
    chk = modes(readings)
    _merge_write(chk, 'part_s_check.csv', readings)
    _write_csv(table_of_record(), 'part_s_of_record.csv')
    shared = _shared_read_check() if any(is_all20(r) for r in readings) else None
    if shared is not None and not shared['passed']:
        raise RuntimeError(f"all 20's shared read differs from read_half ({shared}): read the rules apart")
    fast = None
    if any(is_all20(r) for r in readings) and ALL20_FAST:
        fast = [all20_fast_check('nine'), all20_fast_check('grid_a1000')]
        print(f'E169 all 20 read once, fast against per-row scoring: {fast}', flush=True)
        if not all(x['passed'] for x in fast):
            raise RuntimeError(f"all 20's fast read-once path differs from the per-row scoring ({fast})")
    recs = []
    for r in readings:
        mode = str(chk.set_index('reading').loc[r, 'mode'])
        sizes, rec = prefetch_reading(r, mode, sizes_of(r), jobs)
        curves, draws, odors = [], [], []
        for s in SET_NAMES:
            curves.append(curve_rows(r, s, mode, sizes=sizes, draws_out=draws))
            if is_all20(r):
                odors += all20_odor_rows(r, s, mode, sizes)
        _merge_write(pd.concat(curves, ignore_index=True), 'part_s_curves.csv', [r])
        _merge_write(pd.DataFrame(draws), 'part_s_draws.csv', [r])
        if odors:
            _merge_write(pd.DataFrame(odors), 'part_s_all20_odors.csv', [r])
        rec['sizes'] = list(sizes)
        recs.append(rec)
        _merge_write(pd.DataFrame([dict(rec, sizes=' '.join(map(str, rec['sizes'])),
                                        sizes_planned=' '.join(map(str, rec['sizes_planned'])))]),
                     'part_s_sizes.csv', [r])
        print(f'E169 part S {r} ({mode}, sizes {sizes}): {time.time() - t0:.0f} s', flush=True)
    provenance('part_s', lock, rulings_sha256=rul['sha256'], readings=readings, reads=recs, shared_read=shared,
               all20_fast_check=fast, seconds=round(time.time() - t0, 1))
    return dict(readings=readings, reads=recs)


# ---------------------------------------------------------------------------
# part planted (edit 11): ideal flies, drawn as the parts draw; no recording and no run

def _div_cached(n: int, k: int) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    key = ('div', n, k)
    if key not in _C:
        _C[key] = divisions(n, k)
    return _C[key]


def _means(X: np.ndarray, hv) -> Tuple[np.ndarray, np.ndarray]:
    A = np.array([X[list(a)].mean(axis=0) for a, _ in hv])
    B = np.array([X[list(b)].mean(axis=0) for _, b in hv])
    return A, B


def _planted_flies(rng, n: int, members: int, x: float) -> np.ndarray:
    """Ideal flies: true values with a variance over the members of exactly 1 (the signal), each fly's noise of
    variance x (one fly's noise x times the signal), independent."""
    mu = rng.normal(size=members)
    mu = (mu - mu.mean()) / mu.std(ddof=1)
    return mu[None, :] + rng.normal(size=(n, members)) * math.sqrt(x)


def planted_reading(X: np.ndarray, four: bool) -> dict:
    """One planting read as the parts read (read once, `divisions` at every size): the curve, the need at halves of 2,
    "follows the rule", "rises with number" and, with `four`, "four flies can say it" over part K's subsets."""
    n = X.shape[0]
    rows = []
    for k in range(2, n // 2 + 1):
        va, vb = _means(X, _div_cached(n, k))
        s, nz = signal_noise(va, vb)
        rows.append(dict(half=k, median=float(np.nanmedian(consistency_draws(va, vb))), signal=s, noise=nz))
    c = pd.DataFrame(rows)
    two = c[c['half'] == 2].iloc[0]
    need = need_of(two['signal'], two['noise'])
    out = dict(need=need, follows=follows_rule(c, two['signal'], two['noise']), rises=rises_with_number(c),
               four=None, share_within=np.nan)
    if four:
        needs = []
        for sub in subsets_of_four(n):
            hv = [(tuple(sub[i] for i in a), tuple(sub[i] for i in b)) for a, b in _div_cached(FOUR, PARTS_HALF)]
            needs.append(need_of(*signal_noise(*_means(X, hv))))
        out.update(four=four_flies_can_say(needs, need),
                   share_within=float(np.mean([within_factor(x, need) for x in needs])))
    return out


def _paired_recordings(rng, n_flies: int, members: int, x: float, shared: float) -> np.ndarray:
    """Flies of two recordings each (recordings 2f and 2f + 1 of fly f): true values of variance 1 over the members,
    each recording's noise of variance x, of which a share `shared` is the fly's own and common to its two."""
    mu = rng.normal(size=members)
    mu = (mu - mu.mean()) / mu.std(ddof=1)
    fly = np.repeat(rng.normal(size=(n_flies, members)), 2, axis=0)
    own = rng.normal(size=(2 * n_flies, members))
    return mu[None, :] + math.sqrt(x) * (math.sqrt(shared) * fly + math.sqrt(1.0 - shared) * own)


def draws_by_fly(groups: Sequence[Sequence[int]], k: int, n_draws: int, seed: int = H_SEED
                 ) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """Part H's draws by fly: each draw takes 2k different flies (a permutation of the flies, its first k to half a
    and its next k to half b) and one recording of each (the seed takes the hemisphere), so that a half holds k
    recordings, as by recording."""
    rng = np.random.default_rng([seed, k])
    out = []
    for _ in range(n_draws):
        p = rng.permutation(len(groups))
        a = tuple(sorted(int(rng.choice(groups[f])) for f in p[:k]))
        b = tuple(sorted(int(rng.choice(groups[f])) for f in p[k:2 * k]))
        out.append((a, b))
    return out


def part_planted() -> dict:
    """Part planted: ideal flies (PLANTED_FLIES x PLANTED_MEMBERS x one fly's noise PLANTED_NOISE times the signal,
    N_PLANTINGS each), and flies of two recordings sharing none, half or all of their noise (the need by recording and
    by fly); part_planted.csv, part_planted_summary.csv, part_planted_pairs.csv, part_planted_pairs_summary.csv."""
    lock, rul = _require_all()
    _start('planted')
    t0 = time.time()
    rows = []
    for n, m, x in itertools.product(PLANTED_FLIES, PLANTED_MEMBERS, PLANTED_NOISE):
        for i in range(N_PLANTINGS):
            X = _planted_flies(np.random.default_rng([PLANTED_SEED, n, m, int(x * 10), i]), n, m, x)
            r = planted_reading(X, n >= K_MIN_FLIES)
            rows.append(dict(flies=n, members=m, noise_over_signal=x, planting=i, planted_need=NEED_FACTOR * x,
                             need=r['need'], need_over_planted=r['need'] / (NEED_FACTOR * x), follows=r['follows'],
                             rises=r['rises'], four=r['four'], share_within=r['share_within']))
        print(f'E169 planted {n} flies, {m} members, x {x:g}: {time.time() - t0:.0f} s', flush=True)
    df = pd.DataFrame(rows)
    _write_csv(df, 'part_planted.csv')
    summ = []
    for (n, m, x), g in df.groupby(['flies', 'members', 'noise_over_signal'], sort=False):
        q = g['need_over_planted'].replace([np.inf], np.nan)
        summ.append(dict(flies=n, members=m, noise_over_signal=x, planted_need=NEED_FACTOR * x, plantings=len(g),
                         share_follows=float((g['follows'] == True).mean()),     # noqa: E712 (None counts as no)
                         share_rises=float((g['rises'] == True).mean()),         # noqa: E712
                         share_four=float((g['four'] == True).mean()) if n >= K_MIN_FLIES else np.nan,  # noqa: E712
                         share_no_gain=float(np.isinf(g['need']).mean()),
                         need_q25=float(np.nanquantile(q, 0.25)), need_q50=float(np.nanquantile(q, 0.5)),
                         need_q75=float(np.nanquantile(q, 0.75))))
    _write_csv(pd.DataFrame(summ), 'part_planted_summary.csv')
    prow = []
    groups = [[2 * f, 2 * f + 1] for f in range(PAIRS_FLIES)]
    by_fly = draws_by_fly(groups, PARTS_HALF, N_DRAWS)
    for m, sh in itertools.product(PAIRS_MEMBERS, PAIRS_SHARED):
        for i in range(N_PLANTINGS):
            X = _paired_recordings(np.random.default_rng([PLANTED_SEED, 2, m, int(sh * 10), i]), PAIRS_FLIES, m,
                                   PAIRS_NOISE, sh)
            n_rec = need_of(*signal_noise(*_means(X, _div_cached(2 * PAIRS_FLIES, PARTS_HALF))))
            n_fly = need_of(*signal_noise(*_means(X, by_fly)))
            prow.append(dict(members=m, shared=sh, planting=i, planted_need=NEED_FACTOR * PAIRS_NOISE,
                             need_by_recording=n_rec, need_by_fly=n_fly))
    pp = pd.DataFrame(prow)
    _write_csv(pp, 'part_planted_pairs.csv')
    ps = []
    for (m, sh), g in pp.groupby(['members', 'shared'], sort=False):
        ps.append(dict(members=m, shared=sh, planted_need=NEED_FACTOR * PAIRS_NOISE, plantings=len(g),
                       by_recording_q25=float(g['need_by_recording'].quantile(0.25)),
                       by_recording_q50=float(g['need_by_recording'].median()),
                       by_recording_q75=float(g['need_by_recording'].quantile(0.75)),
                       by_fly_q25=float(g['need_by_fly'].quantile(0.25)), by_fly_q50=float(g['need_by_fly'].median()),
                       by_fly_q75=float(g['need_by_fly'].quantile(0.75))))
    _write_csv(pd.DataFrame(ps), 'part_planted_pairs_summary.csv')
    provenance('planted', lock, rulings_sha256=rul['sha256'], seconds=round(time.time() - t0, 1),
               note='ideal flies only: no recording and no run is opened')
    return dict(n=len(df), pairs=len(pp))


# ---------------------------------------------------------------------------
# part V (edit 6)

def form_rows(c: pd.DataFrame, reading: str, set_name: str) -> List[dict]:
    """Per larger size: the measured median, the rule's value from halves of 2, the departure, signal(k) / signal(2)
    and noise(k) x k / (noise(2) x 2) (under the rule both ratios are 1)."""
    c = c.sort_values('half')
    two = c[c['half'] == PARTS_HALF]
    if not len(two):
        return []
    s2, n2 = float(two['signal'].iloc[0]), float(two['noise'].iloc[0])
    out = []
    for r in c[c['half'] > PARTS_HALF].itertuples():
        rule = float(rule_consistency(s2, n2, PARTS_HALF, [r.half])[0])
        out.append(dict(reading=reading, set=set_name, half=int(r.half), median=float(r.median),
                        pearson_median=float(getattr(r, 'pearson_median', np.nan)), rule=rule,
                        departure=float(r.median) - rule if np.isfinite(rule) else np.nan,
                        signal_ratio=float(r.signal) / s2 if s2 else np.nan,
                        noise_ratio=float(r.noise) * r.half / (n2 * PARTS_HALF) if n2 else np.nan))
    return out


def part_v(jobs: int = 1, readings: Optional[Sequence[str]] = None) -> dict:
    """Part V: per reading and set (strength), the parts at halves of 2 (part S's), the need and its range, "rises
    with number", "follows the rule", the departure at halves of 2 and the first size at 0.8 (part_v_parts.csv); per
    larger size the rule's form (part_v_form.csv); the range (part_v_range.csv)."""
    lock, rul = _require_all()
    _start('part_v')
    cur = pd.read_csv(results_dir() / 'part_s_curves.csv')
    readings = list(readings or (MAIN_READINGS + BESIDE_READINGS))
    t0 = time.time()
    for r in readings:
        mode = _mode_of(r)
        n = len(reading_flies(r))
        if mode == 'own':
            pairs = [tuple(p) for p in itertools.combinations(range(n), PARTS_HALF)]
            for s in SET_NAMES:
                hs = _own_needed(r, s, pairs)
                if hs:
                    prefetch_own(r, s, hs, jobs)
        prow, frow, rrow = [], [], []
        for s in SET_NAMES:
            c = cur[(cur['reading'] == r) & (cur['set'] == s) & (cur['view'] == 'strength')].sort_values('half')
            two = c[c['half'] == PARTS_HALF]
            s2, n2 = (float(two['signal'].iloc[0]), float(two['noise'].iloc[0])) if len(two) else (np.nan, np.nan)
            m2 = float(two['median'].iloc[0]) if len(two) else np.nan
            rg = need_range(r, s, mode)
            rrow.append(rg)
            frow += form_rows(c, r, s)
            need = need_of(s2, n2)
            rule2 = s2 / (s2 + n2) if np.isfinite(s2) and s2 > 0 else np.nan
            at08 = c[c['median'] >= TARGET_RHO]['half']
            fin = rg['need'].to_numpy(dtype=float)
            prow.append(dict(reading=r, set=s, mode=mode, n_flies=n, n_draws_two=int(two['n_draws'].iloc[0]) if
                             len(two) else 0, signal=s2, noise=n2, need=need, need_whole=need_whole(need),
                             range_min=float(np.nanmin(fin)) if np.isfinite(fin).any() or np.isinf(fin).any() else
                             np.nan, range_max=float(np.nanmax(fin)) if len(fin) else np.nan, n_range=int(len(rg)),
                             largest_half=int(c['half'].max()) if len(c) else np.nan,
                             median_largest=float(c['median'].iloc[-1]) if len(c) else np.nan, median_two=m2,
                             rule_two=rule2, departure_two=m2 - rule2 if np.isfinite(rule2) else np.nan,
                             first_size_at_08=int(at08.iloc[0]) if len(at08) else None,
                             rises_with_number=rises_with_number(c), follows_rule=follows_rule(c, s2, n2)))
        _merge_write(pd.DataFrame(prow), 'part_v_parts.csv', [r])
        _merge_write(pd.DataFrame(frow) if frow else pd.DataFrame(columns=['reading']), 'part_v_form.csv', [r])
        _merge_write(pd.concat(rrow, ignore_index=True), 'part_v_range.csv', [r])
        print(f'E169 part V {r} ({mode}): {time.time() - t0:.0f} s', flush=True)
    provenance('part_v', lock, rulings_sha256=rul['sha256'], readings=readings, seconds=round(time.time() - t0, 1))
    return dict(readings=readings)


# ---------------------------------------------------------------------------
# part K (edit 7)

def part_k(jobs: int = 1, readings: Optional[Sequence[str]] = None) -> dict:
    """Part K: at each main reading with K_MIN_FLIES or more flies, over every set, the subsets of four (each subset's
    need from its own three divisions) against the reading's own need (part V's): the share within a factor of two,
    the share with no positive signal, "four flies can say it", and whether the reading is of record for (a)
    (K_RECORD; the anchor rule's rows beside): part_k_subsets.csv, part_k_summary.csv."""
    lock, rul = _require_all()
    _start('part_k')
    pv = pd.read_csv(results_dir() / 'part_v_parts.csv')
    readings = list(readings or (K_RECORD + K_BESIDE))
    t0 = time.time()
    for r in readings:
        mode = _mode_of(r)
        n = len(reading_flies(r))
        if n < K_MIN_FLIES:
            continue
        subs = subsets_of_four(n)
        srows, sumrows = [], []
        for s in SET_NAMES:
            own = pv[(pv['reading'] == r) & (pv['set'] == s)]['need']
            own = float(own.iloc[0]) if len(own) else np.nan
            needs, sigs = [], []
            for i, sub in enumerate(subs):
                p = parts_at_two(r, s, mode, sub)
                needs.append(p['need'])
                sigs.append(p['signal'])
                srows.append(dict(reading=r, set=s, mode=mode, subset=i, flies='-'.join(map(str, sub)), **p))
            fin = [x for x in needs if not np.isnan(x)]
            sumrows.append(dict(reading=r, set=s, mode=mode, of_record=r in K_RECORD, own_need=own,
                                n_subsets=len(subs), share_within=float(np.mean([within_factor(x, own) for x in needs])),
                                share_no_signal=float(np.mean([not (np.isfinite(x) and x > 0) for x in sigs])),
                                four_flies_can_say=four_flies_can_say(needs, own),
                                median_need=float(np.median(fin)) if fin else np.nan))
        _merge_write(pd.DataFrame(srows), 'part_k_subsets.csv', [r])
        _merge_write(pd.DataFrame(sumrows), 'part_k_summary.csv', [r])
        print(f'E169 part K {r} ({mode}): {time.time() - t0:.0f} s', flush=True)
    provenance('part_k', lock, rulings_sha256=rul['sha256'], readings=readings, seconds=round(time.time() - t0, 1))
    return dict(readings=readings)


# ---------------------------------------------------------------------------
# part H (edit 8): the APL16 panel by fly (outcome (h), beside: no name and no letter)

def fly_of(recording: str) -> str:
    """A recording's fly: its date and fly number ('2024-07-10/2/L' -> '2024-07-10/2')."""
    return '/'.join(str(recording).split('/')[:2])


def fly_groups(reading: str) -> List[List[int]]:
    """A reading's recordings grouped by fly (indices into its flies, flies in order of first recording)."""
    out: Dict[str, List[int]] = {}
    for i, f in enumerate(reading_flies(reading)):
        out.setdefault(fly_of(f), []).append(i)
    return list(out.values())


def h_sizes(reading: str) -> List[int]:
    """Part H's sizes: 2 to half the flies (control 2, 3, 4; TNT 2, 3)."""
    return list(range(PARTS_HALF, len(fly_groups(reading)) // 2 + 1))


def h_draws(reading: str, k: int, mode: str) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """Part H's draws at a size: N_DRAWS read once; by own flies N_DRAWS at halves of 2 and N_OWN_SPLITS_NINE above."""
    n = N_DRAWS if (mode == 'once' or k <= PARTS_HALF) else N_OWN_SPLITS_NINE
    return draws_by_fly(fly_groups(reading), k, n)


def part_h(jobs: int = 1, readings: Optional[Sequence[str]] = None) -> dict:
    """Part H: the APL16 panel with halves drawn by fly (H_READINGS): per size and set the consistency, the signal and
    the noise (the nine at every size; the grid's sets at halves of 2, and beyond only where no read is new), at halves
    of 2 the need by fly beside the need by recording (part V's), their ratio and the signals' difference, and part K's
    subsets of four recordings of four flies against the need by fly: part_h_curves.csv, part_h_needs.csv,
    part_h_k.csv. Beside: no name and no letter."""
    lock, rul = _require_all()
    _start('part_h')
    pv = pd.read_csv(results_dir() / 'part_v_parts.csv')
    readings = list(readings or H_READINGS)
    t0 = time.time()
    for r in readings:
        mode = _mode_of(r)
        groups = fly_groups(r)
        crow, nrow, krow, skipped = [], [], [], []
        for s in SET_NAMES:
            sizes = h_sizes(r)
            if source_of(s) == 'grid' and mode == 'own':
                keep = [PARTS_HALF]
                for k in sizes[1:]:
                    hs = [h for ab in h_draws(r, k, mode) for h in ab]
                    if _count_reads(r, s, _own_needed(r, s, hs)) == 0:
                        keep.append(k)
                    else:
                        skipped.append(dict(set=s, half=k))
                sizes = keep
            if mode == 'own':
                for k in sizes:
                    hs = _own_needed(r, s, [h for ab in h_draws(r, k, mode) for h in ab])
                    if hs:
                        prefetch_own(r, s, hs, jobs)
            c = curve_rows(r, s, mode, sizes=sizes, views=('strength',), halves_of=lambda k: h_draws(r, k, mode))
            c['by'] = 'fly'
            crow.append(c)
            two = c[c['half'] == PARTS_HALF].iloc[0]
            nf = need_of(float(two['signal']), float(two['noise']))
            rec = pv[(pv['reading'] == r) & (pv['set'] == s)].iloc[0]
            nrow.append(dict(reading=r, set=s, mode=mode, n_flies=len(groups), n_recordings=len(reading_flies(r)),
                             signal_by_fly=float(two['signal']), noise_by_fly=float(two['noise']), need_by_fly=nf,
                             signal_by_recording=float(rec['signal']), noise_by_recording=float(rec['noise']),
                             need_by_recording=float(rec['need']),
                             ratio_fly_over_recording=(nf / float(rec['need']) if np.isfinite(nf) and
                                                       np.isfinite(float(rec['need'])) and float(rec['need']) > 0
                                                       else np.nan),
                             signal_difference=float(two['signal']) - float(rec['signal'])))
            if len(groups) >= FOUR:
                rng = np.random.default_rng([H_SEED, 4])
                subs = []
                for _ in range(N_SUBSETS_OF_FOUR):
                    p = rng.permutation(len(groups))[:FOUR]
                    subs.append(tuple(sorted(int(rng.choice(groups[f])) for f in p)))
                needs = [parts_at_two(r, s, mode, sub)['need'] for sub in subs]
                krow.append(dict(reading=r, set=s, mode=mode, n_subsets=len(subs), need_by_fly=nf,
                                 share_within=float(np.mean([within_factor(x, nf) for x in needs])),
                                 four_flies_can_say_by_fly=four_flies_can_say(needs, nf),
                                 median_need=float(np.nanmedian([x for x in needs if not np.isnan(x)]))))
        _merge_write(pd.concat(crow, ignore_index=True), 'part_h_curves.csv', [r])
        _merge_write(pd.DataFrame(nrow), 'part_h_needs.csv', [r])
        _merge_write(pd.DataFrame(krow), 'part_h_k.csv', [r])
        print(f'E169 part H {r} ({mode}): {time.time() - t0:.0f} s; grid sizes skipped {skipped}', flush=True)
    provenance('part_h', lock, rulings_sha256=rul['sha256'], readings=readings, seconds=round(time.time() - t0, 1))
    return dict(readings=readings)


# ---------------------------------------------------------------------------
# the second record (ruling before part M, edit 1)

STAT_TABLES_BEFORE_M: Tuple[str, ...] = ('part_s_*', 'part_v_*', 'part_k_*', 'part_h_*')


def rulings_m_contents() -> dict:
    """The second record: RULINGS_BEFORE_M, the note's sha256 as it now stands, the first record's and the lock's
    sha256, and the sha256 of every table of parts S, V, K and H."""
    tables = {}
    for pat in STAT_TABLES_BEFORE_M:
        for f in sorted(results_dir().glob(pat)):
            if f.suffix == '.csv':
                tables[f.name] = _sha256(f)
    return json.loads(json.dumps(_jsonable(dict(
        experiment=EXPERIMENT, record="the planner's rulings before part M (the second record; not the lock)",
        planner=RULINGS_BEFORE_M_PLANNER, note=RULINGS_NOTE, note_sha256=_sha256(_shared(RULINGS_NOTE)),
        rulings_before_part_m=RULINGS_BEFORE_M, first_record_sha256=_sha256(RULINGS_COPY),
        lock_sha256=_sha256(LOCK_COPY), tables_sha256=tables, host=_host(), time=_now(),
        commits=H.code_commits()))))


def part_rulings_m() -> dict:
    """Writes the second record, experiments/E169_rulings_before_part_m.json and results/.../rulings_before_part_m.json
    (the same bytes); refuses if a part_m_* file exists, or to rewrite a record that differs."""
    lock = require_lock()
    require_identity(lock)
    require_rulings()
    found = sorted(str(f) for f in results_dir().glob('part_m_*'))
    if found:
        raise PermissionError(f'part M has been read ({found[:2]}): the record before part M is not written')
    rec = rulings_m_contents()
    shared = results_dir() / RULINGS_BEFORE_M_NAME
    old_p = RULINGS_BEFORE_M_COPY if RULINGS_BEFORE_M_COPY.exists() else (shared if shared.exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if _strip(old) == _strip(rec):
            return dict(old, sha256=_sha256(old_p))
        raise RuntimeError(f'{old_p} exists and differs: the record before part M is not rewritten')
    txt = json.dumps(rec, indent=1) + '\n'
    RULINGS_BEFORE_M_COPY.write_text(txt)
    shared.write_text(txt)
    print(f'wrote {RULINGS_BEFORE_M_COPY} and {shared}; commit {RULINGS_BEFORE_M_COPY.name} before part B', flush=True)
    return dict(rec, sha256=_sha256(RULINGS_BEFORE_M_COPY))


def require_rulings_m() -> dict:
    """The committed second record (parts B, M and O and the score refuse before it): committed, the same bytes in
    results/, its constant the code's RULINGS_BEFORE_M."""
    from kcq import stage_readings as R
    if not RULINGS_BEFORE_M_COPY.exists():
        raise PermissionError(f'{RULINGS_BEFORE_M_COPY.name}: no record before part M yet (--part rulings_m)')
    if not R._committed(RULINGS_BEFORE_M_COPY):
        raise PermissionError(f'{RULINGS_BEFORE_M_COPY.name} is not committed (or has uncommitted changes)')
    shared = results_dir() / RULINGS_BEFORE_M_NAME
    if not shared.exists() or shared.read_bytes() != RULINGS_BEFORE_M_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {RULINGS_BEFORE_M_COPY.name}')
    rec = json.loads(RULINGS_BEFORE_M_COPY.read_text())
    if rec.get('rulings_before_part_m') != json.loads(json.dumps(_jsonable(RULINGS_BEFORE_M))):
        raise ValueError("the code's RULINGS_BEFORE_M differ from the committed record")
    rec['sha256'] = _sha256(RULINGS_BEFORE_M_COPY)
    return rec


def _require_all_m() -> Tuple[dict, dict, dict]:
    lock, rul = _require_all()
    return lock, rul, require_rulings_m()


# ---------------------------------------------------------------------------
# part B (ruling before part M, edit 3): beside, before part M; strength; no megamat reading, no name

B_READINGS: Tuple[str, ...] = MAIN_READINGS + BESIDE_READINGS
E_READINGS: Tuple[str, ...] = tuple(r for r in MAIN_READINGS if r != 'validation2/all20/anchor')  # the entry's six
ALL20_B_SIZES: Tuple[int, ...] = (2, 3, 4)
N_ALL20_TIMED = 200
ALL20_PROJECTION_POST_S = 2 * 3600.0


def need_by_size_rows(c: pd.DataFrame) -> List[dict]:
    """The need by the size its parts are taken at (no read): per reading, set and size of a curve table (strength),
    the signal, the noise, the need from the parts at that size, the rule's value at the largest half from those parts
    and the measured median there."""
    rows = []
    for (r, s), g in c.groupby(['reading', 'set'], sort=False):
        g = g.sort_values('half')
        kmax = int(g['half'].max())
        med_max = float(g.loc[g['half'] == kmax, 'median'].iloc[0])
        for x in g.itertuples():
            k = int(x.half)
            rows.append(dict(reading=r, set=s, mode=x.mode, half=k, signal=float(x.signal), noise=float(x.noise),
                             need=need_of(float(x.signal), float(x.noise), k), largest_half=kmax,
                             rule_at_largest=float(rule_consistency(float(x.signal), float(x.noise), k, [kmax])[0]),
                             median_at_largest=med_max))
    return rows


def need_ratio_rows(nb: pd.DataFrame) -> List[dict]:
    """Per reading and set: the need from the largest half over the need from halves of 2."""
    out = []
    for (r, s), g in nb.groupby(['reading', 'set'], sort=False):
        two = g[g['half'] == PARTS_HALF]['need']
        big = g[g['half'] == g['half'].max()]['need']
        n2, nk = (float(two.iloc[0]) if len(two) else np.nan), (float(big.iloc[0]) if len(big) else np.nan)
        ratio = nk / n2 if np.isfinite(n2) and np.isfinite(nk) and n2 > 0 else np.nan
        out.append(dict(reading=r, set=s, need_two=n2, need_largest=nk, largest_half=int(g['half'].max()),
                        ratio_largest_over_two=ratio))
    return out


def unreadable(reading: str) -> set:
    """The halves of a reading that could not be read by their own flies (recorded by part B's reads)."""
    return set((_C.get('read_failures') or {}).get(reading, {}))


def both_ways_rows(reading: str, mode_record: str, set_name: str = 'nine', read: bool = True,
                   exclude: Optional[set] = None) -> Tuple[List[dict], pd.DataFrame]:
    """A reading read once and by own flies at halves of 2 over a set, on the draws of record (`divisions`), the draws
    that hold a half that could not be read by its own flies left out of both modes and counted: per mode the draws
    used and dropped, the median, the least, the signal, the noise, the need and its range (rows), and the ranges."""
    n = len(reading_flies(reading))
    draws = divisions(n, PARTS_HALF)
    ex = set(exclude or ())
    keep = [(a, b) for a, b in draws if tuple(sorted(a)) not in ex and tuple(sorted(b)) not in ex]
    rows, rgs = [], []
    for mode in ('once', 'own'):
        if reading in ONCE_ONLY and mode == 'own':
            continue
        va, vb = values(reading, set_name, keep, mode, ('strength',), read)['strength'] if keep else (
            np.empty((0, 0)), np.empty((0, 0)))
        sm = summary(consistency_draws(va, vb)) if keep else dict(median=np.nan, least=np.nan)
        s, nz = signal_noise(va, vb) if keep else (np.nan, np.nan)
        rg = need_range(reading, set_name, mode, read=read, exclude=ex)
        fin = rg['need'].to_numpy(dtype=float)
        rows.append(dict(reading=reading, set=set_name, mode=mode, of_record=mode == mode_record, half=PARTS_HALF,
                         n_draws=len(keep), n_dropped=len(draws) - len(keep), n_unreadable=len(ex),
                         median=sm['median'], least=sm['least'], signal=s, noise=nz, need=need_of(s, nz),
                         range_min=float(np.nanmin(fin)) if len(fin) else np.nan,
                         range_max=float(np.nanmax(fin)) if len(fin) else np.nan))
        rgs.append(rg)
    ow = [r for r in rows if r['mode'] == 'own']
    on = [r for r in rows if r['mode'] == 'once']
    if ow and on:
        a, b = ow[0]['need'], on[0]['need']
        ratio = a / b if np.isfinite(a) and np.isfinite(b) and b > 0 else np.nan
        for r in rows:
            r['need_own_over_once'] = ratio
    return rows, pd.concat(rgs, ignore_index=True) if rgs else pd.DataFrame()


def largest_rows(reading: str, mode_record: str, read: bool = True) -> List[dict]:
    """A reading at its largest size with two halves of equal size over the nine, on the splits part S used there,
    read once and by own flies; APL off a third row, E150's saved own reading (identity 2's path)."""
    n = len(reading_flies(reading))
    k = n // 2
    sp = draws_at(reading, k, mode_record, 'nine')
    rows = []
    for mode in ('once', 'own'):
        va, vb = values(reading, 'nine', sp, mode, ('strength',), read)['strength']
        sm = summary(consistency_draws(va, vb))
        rows.append(dict(reading=reading, mode=mode, of_record=mode == mode_record, half=k, n_splits=len(sp),
                         median=sm['median'], least=sm['least'], decided=sm['decided'],
                         reader='read once' if mode == 'once' else "this experiment's own reader"))
    if reading == 'apl16/off':
        old = SAVED_OWN_OK.get(reading)
        for key in [x for x in _C if isinstance(x, tuple) and x[:2] == ('own', reading)]:
            del _C[key]
        SAVED_OWN_OK[reading] = True
        try:
            va, vb = values(reading, 'nine', sp, 'own', ('strength',), read=False)['strength']
        finally:
            SAVED_OWN_OK[reading] = old
            for key in [x for x in _C if isinstance(x, tuple) and x[:2] == ('own', reading)]:
                del _C[key]
        sm = summary(consistency_draws(va, vb))
        rows.append(dict(reading=reading, mode='own', of_record=False, half=k, n_splits=len(sp), median=sm['median'],
                         least=sm['least'], decided=sm['decided'],
                         reader="E150's saved own reading (a paired half of the control flies sets the curve)"))
    return rows


def spread_row(reading: str, check: pd.DataFrame) -> dict:
    """The SD over the nine of the values against all the flies (read once), the check's two differences, the
    tolerance and the larger difference over the SD."""
    v = all_values(reading, 'nine').to_numpy(dtype=float)
    sd = float(np.std(v[np.isfinite(v)], ddof=1))
    c = check.set_index('reading').loc[reading]
    da, db = float(c['diff_a']), float(c['diff_b'])
    return dict(reading=reading, sd_over_nine=sd, diff_a=da, diff_b=db, tolerance=CHECK_TOL,
                larger_diff_over_sd=max(da, db) / sd if sd > 0 else np.nan, mode=str(c['mode']))


def all20_draw_rows(rule_reading: str, sizes: Sequence[int] = ALL20_B_SIZES) -> List[dict]:
    """All 20 read once over the nine, per draw at halves of `sizes`: the odors half a, half b and both hold, the
    draw's covariance over the nine, the mean of the two halves' variances, and the consistency."""
    M = _modules()
    fps = M.E151._fly_pops()
    flies = reading_flies(rule_reading)
    given = [set(str(o) for o in fps[f].odors) for f in flies]
    rows = []
    for k in sizes:
        hv = divisions(len(flies), k)
        va, vb = values(rule_reading, 'nine', hv, 'once', ('strength',))['strength']
        rho = consistency_draws(va, vb)
        for i, ((a, b), x, y, r) in enumerate(zip(hv, va, vb, rho)):
            oa = set().union(*(given[j] for j in a))
            ob = set().union(*(given[j] for j in b))
            ok = np.isfinite(x) & np.isfinite(y)
            cov = float(np.cov(x[ok], y[ok], ddof=1)[0, 1]) if ok.sum() >= 3 else np.nan
            var = 0.5 * (float(np.var(x[ok], ddof=1)) + float(np.var(y[ok], ddof=1))) if ok.sum() >= 3 else np.nan
            rows.append(dict(reading=rule_reading, half=k, draw=i, odors_a=len(oa), odors_b=len(ob),
                             odors_both=len(oa & ob), covariance=cov, variance=var, consistency=float(r)))
    return rows


def all20_by_odor_rows(d: pd.DataFrame) -> List[dict]:
    """Per rule and size: Spearman over the draws between the odors both halves hold and the covariance; for the
    draws that share more odors than the size's median and for the rest, the draws, the signal (mean covariance),
    the noise (mean variance less it) and the median consistency (a group of fewer than 20 draws marked)."""
    from scipy import stats
    out = []
    for (r, k), g in d.groupby(['reading', 'half'], sort=False):
        ok = g['covariance'].notna()
        rho = float(stats.spearmanr(g.loc[ok, 'odors_both'], g.loc[ok, 'covariance'])[0]) if ok.sum() >= 3 and \
            g.loc[ok, 'odors_both'].nunique() > 1 else np.nan
        med = float(g['odors_both'].median())
        for grp, x in (('more', g[g['odors_both'] > med]), ('rest', g[g['odors_both'] <= med])):
            sig = float(x['covariance'].mean()) if len(x) else np.nan
            out.append(dict(reading=r, half=int(k), spearman_odors_covariance=rho, median_odors_both=med, group=grp,
                            n_draws=int(len(x)), small_group=bool(len(x) < 20), signal=sig,
                            noise=float(x['variance'].mean()) - sig if len(x) else np.nan,
                            median_consistency=float(x['consistency'].median()) if len(x) else np.nan))
    return out


def part_b_identity(bw: pd.DataFrame) -> dict:
    """At halves of 2 over the nine, each reading's row in its mode of record against part S's median, least, signal
    and noise and part V's need (within IDENTITY_TOL); `all20_fast_check` over all 36 rows of the nine."""
    cur = pd.read_csv(results_dir() / 'part_s_curves.csv')
    pv = pd.read_csv(results_dir() / 'part_v_parts.csv')
    rows = []
    for r in bw[bw['of_record']].itertuples():
        c = cur[(cur['reading'] == r.reading) & (cur['set'] == 'nine') & (cur['view'] == 'strength') &
                (cur['half'] == PARTS_HALF)].iloc[0]
        v = pv[(pv['reading'] == r.reading) & (pv['set'] == 'nine')].iloc[0]
        for k, a, b in (('median', r.median, c['median']), ('least', r.least, c['least']),
                        ('signal', r.signal, c['signal']), ('noise', r.noise, c['noise']), ('need', r.need, v['need'])):
            a, b = float(a), float(b)
            d = 0.0 if (np.isinf(a) and np.isinf(b) and a == b) or (np.isnan(a) and np.isnan(b)) else abs(a - b)
            rows.append(dict(reading=r.reading, what=k, got=a, expected=b, diff=d, passed=bool(d <= IDENTITY_TOL)))
    fast = all20_fast_check('nine', n_halves=6, rows=len(_set_rows_index('nine')))
    return dict(rows=rows, passed=bool(all(x['passed'] for x in rows)) and fast['passed'], all20_fast_check=fast)


def _b_read_pairs(reading: str, jobs: int, mode_record: str = 'once') -> dict:
    """Part B's reads: every pair of a reading's flies not yet kept by its own flies over the nine (a pair that cannot
    be read recorded, not read once in its place), then the halves of its largest splits that part B reads by own
    flies; all 20 timed at its first N_ALL20_TIMED reads."""
    n = len(reading_flies(reading))
    pairs = [tuple(p) for p in itertools.combinations(range(n), PARTS_HALF)]
    need = _own_needed(reading, 'nine', pairs)
    rec = dict(reading=reading, pairs=len(pairs), to_read=len(need))
    t0 = time.time()
    rows = len(_set_rows_index('nine'))
    if is_all20(reading) and need:
        first = need[:max(1, N_ALL20_TIMED // rows)]
        prefetch_own(reading, 'nine', first, jobs, catch=True)
        t1 = time.time() - t0
        per = t1 / max(1, len(first) * rows)
        proj = per * len(need) * rows
        rec.update(timed_reads=len(first) * rows, timed_seconds=round(t1, 1), projection_s=round(proj, 1),
                   projection_over_2h=bool(proj > ALL20_PROJECTION_POST_S))
        print(f'E169 part B {reading}: {len(first) * rows} reads in {t1:.0f} s; projection {proj / 3600:.2f} h',
              flush=True)
        need = need[len(first):]
    if need:
        prefetch_own(reading, 'nine', need, jobs, catch=True)
    big = _own_needed(reading, 'nine', [h for ab in draws_at(reading, n // 2, mode_record, 'nine') for h in ab])
    if big:
        prefetch_own(reading, 'nine', big, jobs, catch=True)
    rec.update(largest_to_read=len(big))
    rec['seconds'] = round(time.time() - t0, 1)
    rec['unreadable'] = sorted(sub_name(h) for h in unreadable(reading))
    return rec


def part_b(jobs: int = 1, readings: Optional[Sequence[str]] = None) -> dict:
    """Part B (beside, before part M; strength; no megamat reading, no name): part_b_need_by_size.csv (and
    part_b_need_ratio.csv), part_b_both_ways.csv (with part_b_both_ways_range.csv), part_b_largest.csv,
    part_b_spread.csv, part_b_all20_draws.csv and part_b_all20_by_odors.csv; its identities in provenance_part_b.json.
    A miss of an identity is a code error, not (z): the tables stand and the provenance says so."""
    lock, rul, rulm = _require_all_m()
    _start('part_b')
    t0 = time.time()
    readings = list(readings or B_READINGS)
    cur = pd.read_csv(results_dir() / 'part_s_curves.csv')
    chk = pd.read_csv(results_dir() / 'part_s_check.csv')
    mode_of = dict(zip(chk['reading'], chk['mode']))
    nb = pd.DataFrame(need_by_size_rows(cur[(cur['view'] == 'strength') & cur['reading'].isin(readings)]))
    od = pd.read_csv(results_dir() / 'part_s_all20_odors.csv')
    nb = nb.merge(od[['reading', 'set', 'half', 'both_median', 'both_least']].rename(
        columns={'both_median': 'odors_both_median', 'both_least': 'odors_both_least'}),
        on=['reading', 'set', 'half'], how='left')
    _write_csv(nb, 'part_b_need_by_size.csv')
    _write_csv(pd.DataFrame(need_ratio_rows(nb)), 'part_b_need_ratio.csv')
    reads = [_b_read_pairs(r, jobs, mode_of[r]) for r in readings]     # all 20's anchor rule: read with its twin's
    bw, bwr, lg, sp = [], [], [], []
    for r in readings:
        rows, rg = both_ways_rows(r, mode_of[r], exclude=unreadable(r))
        bw += rows
        bwr.append(rg)
        for x in largest_rows(r, mode_of[r]):
            lg.append(x)
        sp.append(spread_row(r, chk))
        print(f'E169 part B {r}: {time.time() - t0:.0f} s', flush=True)
    bw = pd.DataFrame(bw)
    _write_csv(bw, 'part_b_both_ways.csv')
    _write_csv(pd.concat(bwr, ignore_index=True), 'part_b_both_ways_range.csv')
    _write_csv(pd.DataFrame(lg), 'part_b_largest.csv')
    _write_csv(pd.DataFrame(sp), 'part_b_spread.csv')
    d = pd.DataFrame([x for r in ALL20_RULE if r in readings for x in all20_draw_rows(r)])
    if len(d):
        _write_csv(d, 'part_b_all20_draws.csv')
        _write_csv(pd.DataFrame(all20_by_odor_rows(d)), 'part_b_all20_by_odors.csv')
    ident = part_b_identity(bw)
    if not ident['passed']:
        print(f'E169 part B: an identity missed (a code error, not (z)): {ident}', flush=True)
    provenance('part_b', lock, rulings_sha256=rul['sha256'], rulings_before_m_sha256=rulm['sha256'],
               readings=readings, reads=reads, identity=ident, seconds=round(time.time() - t0, 1),
               failures={r: {sub_name(h): e for h, e in v.items()} for r, v in (_C.get('read_failures') or {}).items()})
    print(f"E169 part B: identity {'passed' if ident['passed'] else 'MISSED'}; {time.time() - t0:.0f} s", flush=True)
    return dict(identity=ident, reads=reads)


PART_B_TABLES: Tuple[str, ...] = ('part_b_need_by_size.csv', 'part_b_both_ways.csv', 'part_b_largest.csv',
                                  'part_b_spread.csv', 'part_b_all20_draws.csv', 'part_b_all20_by_odors.csv')


def e_classes(pv: pd.DataFrame, readings: Sequence[str] = E_READINGS, set_name: str = 'nine') -> Dict[str, dict]:
    """(e)'s three classes over a set: per name ("follows the rule", "rises with number"), the readings that read yes,
    no and not read (a NaN or None)."""
    out = {}
    g = pv[(pv['set'] == set_name) & pv['reading'].isin(list(readings))]
    for col in ('follows_rule', 'rises_with_number'):
        cls = {'yes': [], 'no': [], 'not read': []}
        for r in readings:
            x = g[g['reading'] == r][col]
            t = _truth(x.iloc[0]) if len(x) else None
            cls['yes' if t is True else ('no' if t is False else 'not read')].append(r)
        out[col] = cls
    return out


# ---------------------------------------------------------------------------
# part M (edit 9): megamat, read last

def _megamat_parts(r: str, s: str, mode: str, draws: List[dict]) -> Tuple[pd.DataFrame, dict, pd.DataFrame]:
    """One megamat reading over one set in one mode: its curve at halves of 2, the parts, the need, the lower bound (the
    variance of the values against all the flies, read once), the need at halves of 1 over all the flies and the
    range (each fly left out, at halves of 1; a single fly's own reading that cannot be made read once and marked)."""
    n = len(reading_flies(r))
    _C['single_fly_once'] = []
    c = curve_rows(r, s, mode, sizes=[PARTS_HALF], draws_out=draws)
    two = c[(c['half'] == PARTS_HALF) & (c['view'] == 'strength')].iloc[0]
    s2, n2 = float(two['signal']), float(two['noise'])
    va = float(np.var(all_values(r, s).to_numpy(dtype=float), ddof=1))
    k1 = parts_at_two(r, s, mode, k0=1)
    rg = need_range(r, s, mode)
    sfo = set(tuple(x) for x in _C.get('single_fly_once', []))
    rg['fallback_once'] = [any((j,) in sfo for j in range(n) if str(j) not in str(lo).split('-')) for lo in
                           rg['left_out']]
    rec = dict(reading=r, set=s, mode=mode, n_flies=n, n_draws_two=int(two['n_draws']), median_two=float(two['median']),
               signal=s2, noise=n2, need=need_of(s2, n2), need_whole=need_whole(need_of(s2, n2)), var_all=va,
               lower_bound=lower_bound(va, n2), need_k1_all=k1['need'], signal_k1_all=k1['signal'],
               noise_k1_all=k1['noise'], range_min=float(np.nanmin(rg['need'])), range_max=float(np.nanmax(rg['need'])),
               single_fly_once=' '.join(sorted(set(map(str, _C.get('single_fly_once', []))))))
    return c, rec, rg


def part_m(jobs: int = 1) -> dict:
    """Part M (after S, V, K and H): megamat's check (the somata's on 17 odors gives the mode of 17, 16 and the part
    view; the claws have their own; the fifth fly read once), then for the somata on 17 and 16 odors, the part view's 16
    and the claws, over the nine and the grid's cells at 1000, both modes at halves of 2 (the need, the lower bound,
    the need at halves of 1 over all four flies, the range), the fifth fly read once; names for the somata on 16 (the
    outcome's) and 17 (beside) in both modes, the check's mode of record: part_m_check.csv, part_m_curves.csv,
    part_m_parts.csv, part_m_range.csv, part_m_draws.csv."""
    lock, rul, rulm = _require_all_m()
    _start('part_m')
    for f in ('part_s_curves.csv', 'part_v_parts.csv', 'part_k_summary.csv', 'part_h_needs.csv') + PART_B_TABLES:
        if not (results_dir() / f).exists():
            raise RuntimeError(f'{f} is missing: part M is read after parts S, V, K, H and B')
    t0 = time.time()
    chk = modes(['megamat/kc_soma', 'megamat/kc_soma/no_aa', PART16, 'megamat/kc_claw', 'megamat/kc_soma/fifth'])
    _write_csv(chk, 'part_m_check.csv')
    mode_of = dict(zip(chk['reading'], chk['mode']))
    crow, prow, rrow, draws = [], [], [], []
    for r in M_NAMED + M_VALUES_ONLY:
        both = ('once',) if r in ONCE_ONLY else ('once', 'own')
        for s in M_SETS:
            if 'own' in both:
                n = len(reading_flies(r))
                hs = _own_needed(r, s, [tuple(p) for k0 in (1, PARTS_HALF)
                                        for p in itertools.combinations(range(n), k0)])
                if hs:
                    try:
                        prefetch_own(r, s, hs, jobs)
                    except Exception as e:      # a single fly's own reading that cannot be made: read once, marked
                        print(f'E169 part M {r} {s}: prefetch {type(e).__name__}: {e}', flush=True)
            for mode in both:
                c, rec, rg = _megamat_parts(r, s, mode, draws)
                rec['of_record'] = mode == mode_of[r]
                rec['check_mode'] = mode_of[r]
                ck = chk.set_index('reading').loc[r]
                rec['sd_over_set'] = math.sqrt(rec['var_all']) if np.isfinite(rec['var_all']) else np.nan
                rec['check_diff_a'] = float(ck['diff_a']) if 'diff_a' in ck and pd.notna(ck['diff_a']) else np.nan
                rec['check_diff_b'] = float(ck['diff_b']) if 'diff_b' in ck and pd.notna(ck['diff_b']) else np.nan
                if r in M_NAMED:
                    rec['name'] = megamat_name([rec['need']] + list(rg['need']), rec['lower_bound'],
                                               [rec['signal']] + list(rg['signal']))
                crow.append(c)
                prow.append(rec)
                rrow.append(rg.assign(of_record=mode == mode_of[r]))
        print(f'E169 part M {r}: {time.time() - t0:.0f} s', flush=True)
    _write_csv(pd.concat(crow, ignore_index=True), 'part_m_curves.csv')
    _write_csv(pd.DataFrame(prow), 'part_m_parts.csv')
    _write_csv(pd.concat(rrow, ignore_index=True), 'part_m_range.csv')
    _write_csv(pd.DataFrame(draws), 'part_m_draws.csv')
    provenance('part_m', lock, rulings_sha256=rul['sha256'], rulings_before_m_sha256=rulm['sha256'],
               seconds=round(time.time() - t0, 1))
    return dict(n=len(prow))


def part_o() -> dict:
    """Part O: the need against the flies that exist (megamat's four, the fifth, the 14 older flies, 4 readable now),
    with megamat's lower bound and the largest need of its range beside the need, and each megamat odor's number of
    older flies (E159's saved tables only): part_o_flies.csv, part_o_odors.csv."""
    lock, rul, rulm = _require_all_m()
    _start('part_o')
    pm = pd.read_csv(results_dir() / 'part_m_parts.csv')
    pm = pm[pm['reading'].isin(M_NAMED + (PART16, 'megamat/kc_claw'))]
    fo = pd.read_csv(_shared('results', E159, 'inventory_fly_odors.csv'))
    od = pd.read_csv(_shared('results', E159, 'inventory_odors.csv'))
    n_older = int(len(fo))
    n_readable = int((fo['group'].astype(str) == 'noise SD').sum())
    exist = {'megamat four': 4, 'with the fifth': 5, 'with the 4 readable older flies': 4 + n_readable,
             'with the fifth and the 4 readable': 5 + n_readable, 'with every older fly': 4 + n_older,
             'with the fifth and every older fly': 5 + n_older}
    frows = []
    for _, r in pm.iterrows():
        need = float(r['need_whole'])
        for lab, n in exist.items():
            frows.append(dict(reading=r['reading'], set=r['set'], mode=r['mode'], of_record=bool(r['of_record']),
                              need_to_a_half=need, lower_bound=float(r['lower_bound']),
                              range_max=float(r['range_max']), flies_needed=2 * need, flies=lab, n_flies=n,
                              enough=bool(np.isfinite(need) and n >= 2 * need),
                              enough_at_lower_bound=bool(np.isfinite(r['lower_bound']) and
                                                         n >= 2 * need_whole(float(r['lower_bound'])))))
    main = pm[(pm['reading'] == 'megamat/kc_soma/no_aa') & (pm['set'] == 'nine') & (pm['of_record'] == True)]  # noqa
    need = float(main['need_whole'].iloc[0]) if len(main) else np.nan
    orows = []
    for _, r in od.iterrows():
        n = 4 + int(r['flies_any_conc'])
        orows.append(dict(odor=r['odor'], older_flies=int(r['flies_any_conc']),
                          older_flies_two_trials=int(r['flies_within_1_two_trials']), with_megamat_four=n,
                          need_to_a_half=need, enough=bool(np.isfinite(need) and n >= 2 * need)))
    _write_csv(pd.DataFrame(frows), 'part_o_flies.csv')
    _write_csv(pd.DataFrame(orows), 'part_o_odors.csv')
    provenance('part_o', lock, rulings_sha256=rul['sha256'], rulings_before_m_sha256=rulm['sha256'],
               n_older=n_older, n_readable=n_readable)
    return dict(n_older=n_older, n_readable=n_readable)


# ---------------------------------------------------------------------------
# the score (edit 10)

def _md(df: pd.DataFrame, digits: int = 3) -> str:
    """A plain markdown table (no tabulate)."""
    def cell(x):
        if isinstance(x, (float, np.floating)):
            return '' if np.isnan(x) else ('inf' if np.isinf(x) else f'{x:.{digits}f}')
        return str(x)
    head = '| ' + ' | '.join(map(str, df.columns)) + ' |'
    sep = '|' + '|'.join('---' for _ in df.columns) + '|'
    body = ['| ' + ' | '.join(cell(x) for x in r) + ' |' for r in df.itertuples(index=False)]
    return '\n'.join([head, sep] + body)


def _truth(x) -> Optional[bool]:
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return None
    if isinstance(x, str):
        return {'True': True, 'False': False}.get(x)
    return bool(x)


def four_of_record(pk: pd.DataFrame) -> Dict[str, bool]:
    """"Four flies can say it" over the nine at part K's readings of record for (a) (K_RECORD; the anchor rule's row
    is beside and enters no letter); a reading of record missing from the table counts as not saying it."""
    nine = pk[(pk['set'] == 'nine') & pk['reading'].isin(K_RECORD)]
    got = {str(r['reading']): bool(_truth(r['four_flies_can_say'])) for _, r in nine.iterrows()}
    return {r: got.get(r, False) for r in K_RECORD}


def stand_in_rows(pv: pd.DataFrame, bw: pd.DataFrame, nr: pd.DataFrame, ph: pd.DataFrame) -> List[dict]:
    """The stand-ins under (d): per reading over the nine, the need of record with its range; beside, the need in the
    other mode (part B), the need from the parts at the largest half (part B) and, at the APL16 panel, by fly (part
    H)."""
    rows = []
    for r in MAIN_READINGS + BESIDE_READINGS:
        v = pv[(pv['reading'] == r) & (pv['set'] == 'nine')]
        if not len(v):
            continue
        v = v.iloc[0]
        o = bw[(bw['reading'] == r) & (bw['of_record'] == False)]           # noqa: E712
        x = nr[(nr['reading'] == r) & (nr['set'] == 'nine')]
        h = ph[(ph['reading'] == r) & (ph['set'] == 'nine')]
        rows.append(dict(reading=r, mode=str(v['mode']), need=float(v['need']), range_min=float(v['range_min']),
                         range_max=float(v['range_max']), other_mode=str(o['mode'].iloc[0]) if len(o) else '',
                         need_other_mode=float(o['need'].iloc[0]) if len(o) else np.nan,
                         need_from_largest=float(x['need_largest'].iloc[0]) if len(x) else np.nan,
                         largest_half=int(x['largest_half'].iloc[0]) if len(x) else np.nan,
                         need_by_fly=float(h['need_by_fly'].iloc[0]) if len(h) else np.nan,
                         of_e=r in E_READINGS, of_k=r in K_RECORD))
    return rows


def part_score() -> dict:
    """Part W: the letter from megamat's name on 16 odors over the nine in the check's mode and "four flies can say it"
    over K_RECORD; the other mode's name, letter, need, lower bound and range beside (a near-tie where the letter
    differs, a flag where the name differs); (e) in three classes over the entry's six main readings (the anchor
    rule's row beside); (h)'s ratios; the stand-ins; "at the edge" recorded with (d) by elimination: score.json,
    score_stand_ins.csv and tables.md."""
    lock, rul, rulm = _require_all_m()
    _start('score')
    ident = require_identity(lock)
    R_ = results_dir()
    pv = pd.read_csv(R_ / 'part_v_parts.csv')
    pk = pd.read_csv(R_ / 'part_k_summary.csv')
    pm = pd.read_csv(R_ / 'part_m_parts.csv')
    ph = pd.read_csv(R_ / 'part_h_needs.csv')
    phk = pd.read_csv(R_ / 'part_h_k.csv')
    bw = pd.read_csv(R_ / 'part_b_both_ways.csv')
    nr = pd.read_csv(R_ / 'part_b_need_ratio.csv')
    four = four_of_record(pk)
    meg = pm[(pm['reading'] == 'megamat/kc_soma/no_aa') & (pm['set'] == 'nine')]
    rec_row = meg[meg['of_record'] == True].iloc[0]          # noqa: E712
    oth_row = meg[meg['of_record'] == False]                  # noqa: E712
    passed = bool(ident.get('passed'))
    letter = outcome(passed, str(rec_row['name']), four)
    other = None
    if len(oth_row):
        o = oth_row.iloc[0]
        other = dict(mode=str(o['mode']), name=str(o['name']), letter=outcome(passed, str(o['name']), four),
                     need=float(o['need']), lower_bound=float(o['lower_bound']), range_min=float(o['range_min']),
                     range_max=float(o['range_max']), need_k1_all=float(o['need_k1_all']))
    m17 = pm[(pm['reading'] == 'megamat/kc_soma') & (pm['set'] == 'nine')]
    names17 = {str(r['mode']): str(r['name']) for _, r in m17.iterrows()}
    e = e_classes(pv)
    e_beside = e_classes(pv, ('validation2/all20/anchor',))
    h9 = ph[ph['set'] == 'nine']
    h = {str(r['reading']): dict(need_by_fly=float(r['need_by_fly']), need_by_recording=float(r['need_by_recording']),
                                  ratio=float(r['ratio_fly_over_recording']),
                                  signal_difference=float(r['signal_difference'])) for _, r in h9.iterrows()}
    for _, r in phk[phk['set'] == 'nine'].iterrows():
        h.setdefault(str(r['reading']), {})['four_flies_can_say_by_fly'] = bool(_truth(r['four_flies_can_say_by_fly']))
    near = bool(other is not None and other['letter'] != letter)
    name_differs = bool(other is not None and other['name'] != str(rec_row['name']))
    h_near = letter == 'a' and any(h.get(r, {}).get('four_flies_can_say_by_fly') is not None and
                                   h[r]['four_flies_can_say_by_fly'] != four.get(r) for r in H_READINGS)
    si = pd.DataFrame(stand_in_rows(pv, bw, nr, ph))
    _write_csv(si, 'score_stand_ins.csv')
    fol = e['follows_rule']
    sentence = (f"Of the entry's six main readings over the nine, {len(fol['yes'])} follow the rule "
                f"({', '.join(fol['yes']) or 'none'}), {len(fol['no'])} do not ({', '.join(fol['no']) or 'none'}) and "
                f"{len(fol['not read'])} cannot be read ({', '.join(fol['not read']) or 'none'})"
                + ('' if fol['yes'] else '; the need is written as by a rule that the other readings do not follow'))
    rec = dict(experiment=EXPERIMENT, outcome=letter, outcome_text=OUTCOMES[letter],
               megamat=dict(mode=str(rec_row['mode']), name=str(rec_row['name']), need=float(rec_row['need']),
                            lower_bound=float(rec_row['lower_bound']), range_min=float(rec_row['range_min']),
                            range_max=float(rec_row['range_max']), need_k1_all=float(rec_row['need_k1_all']),
                            sd_over_set=float(rec_row.get('sd_over_set', np.nan)),
                            check_diff_a=float(rec_row.get('check_diff_a', np.nan)),
                            check_diff_b=float(rec_row.get('check_diff_b', np.nan))),
               megamat_other_mode=other, near_tie=near, name_differs=name_differs,
               names_written=(f"{rec_row['name']} ({rec_row['mode']}) / {other['name']} ({other['mode']})"
                              if name_differs else str(rec_row['name'])),
               near_tie_by_fly=h_near, megamat_17_names=names17,
               at_the_edge_by_elimination=bool(str(rec_row['name']) == 'at the edge'),
               four_flies_can_say=four, e=e, e_beside=e_beside, h=h, letter_sentence=sentence,
               lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], rulings_before_m_sha256=rulm['sha256'],
               host=_host(), time=_now(), commits=_C['commits_at_start'], script=_C.get('script_at_start'),
               names=NAMES)
    _write_json(R_ / 'score.json', rec)
    md = ['# E169 tables', '', '## Part V (strength)', '', _md(pv), '', '## Part K', '', _md(pk), '',
          '## Part H (by fly)', '', _md(ph), '', _md(phk), '', '## Part B', '']
    for f in ('part_b_need_ratio.csv', 'part_b_both_ways.csv', 'part_b_largest.csv', 'part_b_spread.csv',
              'part_b_all20_by_odors.csv'):
        if (R_ / f).exists():
            md += [f'### {f}', '', _md(pd.read_csv(R_ / f)), '']
    md += ['## Part M', '', _md(pm), '', '## The stand-ins', '', _md(si), '']
    (R_ / 'tables.md').write_text('\n'.join(md) + '\n')
    provenance('score', lock, rulings_sha256=rul['sha256'], rulings_before_m_sha256=rulm['sha256'], outcome=letter)
    print(f'E169 score: ({letter}) {rec["names_written"]}; other mode {other}; near-tie {near}', flush=True)
    return rec


PARTS: Tuple[str, ...] = ('lock', 'views', 'identity', 'rulings', 'identity_grid', 'planted', 's', 'v', 'k', 'h',
                          'rulings_m', 'b', 'm', 'o', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--jobs', type=int, default=1)
    ap.add_argument('--readings', nargs='*', default=None, help='parts s, v, k, h and b: these readings only')
    a = ap.parse_args(argv)
    rd = a.readings or None
    fn = {'lock': part_lock, 'views': lambda: part_views(a.jobs), 'identity': part_identity, 'rulings': part_rulings,
          'identity_grid': part_identity_grid, 'planted': part_planted, 'rulings_m': part_rulings_m,
          'b': lambda: part_b(a.jobs, rd),
          's': lambda: part_s(a.jobs, rd), 'v': lambda: part_v(a.jobs, rd), 'k': lambda: part_k(a.jobs, rd),
          'h': lambda: part_h(a.jobs, rd), 'm': lambda: part_m(a.jobs), 'o': part_o, 'score': part_score}[a.part]
    fn()


if __name__ == '__main__':
    main()

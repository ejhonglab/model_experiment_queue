#!/usr/bin/env python3
"""E165, the co-response on the odors that megamat and the APL16 panel share: the best family and the arms that moved
the co-response against two sets of flies at one response rate (experiment_priorities.md, E165; planned by a Fable
subagent, claude-fable-5-2, spawned from viki 2026-12-04 21:08; moved by viki under the idle-host rule 2026-12-04 21:30,
claimed 21:31).

Nothing is run, fitted, searched or chosen: recordings and saved runs only. Megamat's four soma flies and the APL16
panel's 11 control recordings are read on their 12 shared odors; the family's saved megamat run (held at megamat's
response rate) and its APL16 run on its eight wirings, each read through its own panel's curve and its own flies'
noise, set on the whole panel, then on the shared odors only; the saved runs of D1, K0 (E161), D1L, Q2 (E164), C1 at
the family (E163) and A1 (E136, on its four wirings) beside.

Phase 1 (this code): the lock and part L's identities. No run is read on the shared odors before the planner's rulings
on the lock's open points are committed (`shared_values` refuses); parts F, M, T and the score are phase 2.

The interface (every name below is in this module):
- The shared odors, the sets and the runs: SHARED_ODORS, SETS, RUNS, ARMS, ARM_SOURCES, ARM_WIRINGS; `shared_odors()`,
  `set_tables(name)` (E160's `flies_of`), `record_criterion(name)`, `family_runs(input, wirings)` (E160's part M
  'saved' 'family'), `arm_runs(arm, input, wirings)` (each arm's own experiment's loader), `panel_values(run, reading,
  wiring)` (E160's `model_values`: a run read on its own panel's odors by the reading of record) and `shared_values`
  (then on the shared odors; refuses before the committed rulings).
- The footings: `reach(values, rate)`, `footing_criteria(tables, footing, record, rate)`, `rungs(stats_a)`.
- The statistics (E160's): `table_stats`, `set_stats`, `set_values`, `set_summary`; the joint resamples
  `joint_draws`; `gap`, `excess_rows`, `exceeds_gap`, `above_class`, `no_room`, `between_sets`; the outcome
  `outcome`.
- The lock: `lock_contents()`, `make_lock()`, `require_lock()`, OPEN_POINTS; the rulings' gate `require_rulings()`.
- Part L's identities: `identity_flies()`, `identity_runs()`, `identity_arms()`, `part_identity()`.
- Parts F, M, T and the score: `part_f()`, `part_m()`, `part_t()`, `score()` (phase 2, after the planner's rulings).

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E165_shared_odors_coresponse --part lock      # then commit experiments/E165_lock.json
    ./venv/bin/python -u -m experiments.E165_shared_odors_coresponse --part identity  # part L's identities
    ./venv/bin/python -u -m experiments.E165_shared_odors_coresponse --part flies|model|arms|score   # phase 2
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import socket
import time
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E160_coresponders as E160
from kcq import harness as H
from kcq import population_fit as P

EXPERIMENT = 'E165_shared_odors_coresponse'
SCRIPT = 'experiments/E165_shared_odors_coresponse.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E165_lock.json'
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E165_rulings.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-04 21:08'
ENTRY = ("experiment_priorities.md item E165 (proposed by viki 2026-12-04 21:30; moved by viki under the idle-host rule "
         "2026-12-04 21:30; claimed by viki 21:31)")
# the 12 odors megamat and the APL16 panel share, in the APL16 panel's order (= megamat's first 12); 66 pairs
SHARED_ODORS: Tuple[str, ...] = ('2h', 'IaA', 'pa', '2-but', 'eb', 'ep', '6al', 't2h', '1-8ol', '1-5ol', '1-6ol', 'ms')
# the two sets of flies: their E160 readings (E134's locked populations)
SETS: Dict[str, str] = {'megamat': 'megamat/kc_soma', 'control': 'apl16/on'}
# the two runs: the family held at each panel's operating point (E160's FAMILY_HELD), (input, reading)
RUNS: Dict[str, Tuple[str, str]] = {'megamat': ('megamat', 'megamat/kc_soma'), 'apl16': ('apl16', 'apl16/on')}
RUN_SET: Dict[str, str] = {'megamat': 'megamat', 'apl16': 'control'}   # the set each run is read against
WIRINGS: Tuple[str, ...] = E160.WIRINGS
T_WIRINGS: Tuple[str, ...] = E160.T_WIRINGS
S_WIRINGS: Tuple[str, ...] = E160.S_WIRINGS
# the arms beside: name -> (experiment, the name its experiment reads it under)
ARMS: Tuple[str, ...] = ('D1', 'K0', 'D1L', 'Q2', 'C1', 'A1')
ARM_SOURCES: Dict[str, Tuple[str, str]] = {'D1': ('E161', 'D1'), 'K0': ('E161', 'K0'), 'D1L': ('E164', 'D1L'),
                                           'Q2': ('E164', 'Q2'), 'C1': ('E163', 'C1_fam'), 'A1': ('E160', 'E136:A1')}
ARM_WIRINGS: Dict[str, Tuple[str, ...]] = {a: (T_WIRINGS if a == 'A1' else WIRINGS) for a in ARMS}
ARM_TEXT: Dict[str, str] = {
    'D1': "E161's D1: each KC's threshold times (drive / mean drive) ** 0.5 over the odors on hand (E161's reads, "
          "`E161.load_variant_run`, checked against E161's committed lock)",
    'K0': "E161's K0: the family without its breadth weighting of APL->KC (exponent 0) (E161's reads, "
          "`E161.load_variant_run`)",
    'D1L': "E164's D1L (E164's reads, `E164.load_variant_run`, checked against E164's committed lock)",
    'Q2': "E164's Q2 (E164's reads, `E164.load_variant_run`)",
    'C1': "E163's C1 at the family's base, 'C1_fam' (E163's reads, `E163.load_variant_run`, checked against E163's "
          "committed lock); not C1 at E139's inhadd314 base",
    'A1': "E136's fitted arm A1 through E160's part M path (E150's saved setting 'E136:A1': E143's setting_runs on "
          "megamat, E152's _setting_runs on the APL16 input), on its four wirings P3, P4, M2, M3",
}
INPUTS: Tuple[str, ...] = ('megamat', 'apl16')
READING_OF_INPUT: Dict[str, str] = {'megamat': 'megamat/kc_soma', 'apl16': 'apl16/on'}
FOOTINGS: Tuple[str, ...] = ('A', 'B')
MAIN_RUNGS: Tuple[str, ...] = ('control', 'megamat')     # the first is footing B's rung of record
BESIDE_RUNGS: Tuple[float, ...] = (0.05, 0.125)
N_RESAMPLES = 1000
SEED = 0
CI = 0.9
PERCENTILES = (5.0, 95.0)
IDENTITY_TOL = 1e-9
NOT_CLASSED = E160.NOT_CLASSED
MEGAMAT_LEVELS = E160.MEGAMAT_LEVELS
E160_RESULTS = 'E160_coresponders'
E160_PART_F = 'part_f_megamat_vs_control.csv'
E160_PART_M = 'part_m_values.csv'
ARM_RESULTS: Dict[str, str] = {'E161': 'E161_kc_specific_gains', 'E163': 'E163_claw_forms',
                               'E164': 'E164_apl_evenness_stages'}
ARM_LOCKS: Dict[str, str] = {'E161': 'experiments/E161_lock.json', 'E163': 'experiments/E163_lock.json',
                             'E164': 'experiments/E164_lock.json'}
DIRS: Dict[str, Path] = {}       # 'results' in tests
_C: Dict[object, object] = {}


# ---------------------------------------------------------------------------
# folders and small helpers

def results_dir() -> Path:
    """results/E165_shared_odors_coresponse/ in the shared directory (created; DIRS['results'] in tests)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _key(*parts) -> str:
    """A plain ASCII row name from its parts (lowercase, runs of other characters as one '_')."""
    s = '_'.join(str(p) for p in parts if p is not None and str(p) != '')
    return re.sub(r'[^A-Za-z0-9]+', '_', s).strip('_').lower()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def _write_json(path: Path, obj) -> None:
    tmp = path.with_name(f'.{path.name}.{_host()}.tmp')
    tmp.write_text(json.dumps(E160._jsonable(obj), indent=1) + '\n')
    tmp.replace(path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = results_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.tmp')
    df.to_csv(tmp, index=False)
    tmp.replace(p)
    return p


def _shared(*parts: str) -> Path:
    return H.shared_dir().joinpath(*parts)


def _e160_table(name: str) -> pd.DataFrame:
    """One of E160's committed result tables (results/E160_coresponders/<name>), cached."""
    k = ('e160', name)
    if k not in _C:
        _C[k] = pd.read_csv(_shared('results', E160_RESULTS, name), float_precision='round_trip')
    return _C[k].copy()


def _arm_module(exp: str):
    if exp == 'E161':
        from experiments import E161_kc_specific_gains as M
    elif exp == 'E163':
        from experiments import E163_claw_forms as M
    elif exp == 'E164':
        from experiments import E164_apl_evenness_stages as M
    else:
        raise ValueError(f'no archive loader for {exp!r}')
    return M


# ---------------------------------------------------------------------------
# the shared odors, the sets, the runs

def shared_odors() -> List[str]:
    """The 12 shared odors in the APL16 panel's order, checked against data_prep's APL16_ODORS[:12], megamat's odors
    and both readings' odors (ValueError otherwise)."""
    from data_prep import stage_population_data as D
    if tuple(SHARED_ODORS) != tuple(D.APL16_ODORS[:12]):
        raise ValueError(f'SHARED_ODORS {SHARED_ODORS} is not APL16_ODORS[:12] {tuple(D.APL16_ODORS[:12])}')
    lack = [o for o in SHARED_ODORS if o not in D.panel_odors('megamat')]
    if lack:
        raise ValueError(f'{lack} are not megamat odors')
    for r in SETS.values():
        miss = [o for o in SHARED_ODORS if o not in E160.reading_odors(r)]
        if miss:
            raise ValueError(f'{r} lacks {miss}')
    if len(SHARED_ODORS) != len(set(SHARED_ODORS)):
        raise ValueError('SHARED_ODORS repeats an odor')
    return list(SHARED_ODORS)


def set_tables(name: str, odors: Optional[Sequence[str]] = None) -> Dict[str, pd.DataFrame]:
    """A set's flies (E160's `flies_of` on the set's reading: E134's locked populations), each fly's KCs x odors trial
    means in its stage's units, on `odors` (default the shared odors), in the reading's order of flies."""
    od = shared_odors() if odors is None else list(odors)
    return {f: t.copy() for f, t in E160.flies_of(SETS[name], od).items()}


def record_criterion(name: str) -> float:
    """The criterion of record of a set ('megamat', 'control') or of a run's panel ('megamat', 'apl16'): E160's
    `criterion_of` (E134's lock): megamat's 5.9486, the APL16 somata's 1.9684 noise SDs."""
    reading = SETS[name] if name in SETS else RUNS[name][1]
    return float(E160.criterion_of(reading))


def family_runs(inp: str, wirings: Sequence[str] = WIRINGS) -> Dict[str, object]:
    """The family's saved runs on an input as E160's part M read them ('saved', 'family'; E160's FAMILY_HELD): on
    megamat E134's megamat_held runs (held at megamat's response rate), on the APL16 input E90's part B (the wirings'
    own fits); missing wirings left out."""
    if inp not in INPUTS:
        raise ValueError(f'{inp=}')
    return E160.group_runs(*E160.FAMILY_HELD, inp, list(wirings))


def arm_runs(arm: str, inp: str, wirings: Optional[Sequence[str]] = None) -> Dict[str, object]:
    """An arm's saved runs on an input per wiring (missing ones left out), from its own experiment's loader: E161's,
    E163's and E164's `load_variant_run` (their archived reads, checked against their committed locks), A1 through
    E160's part M path (`E160.group_runs('saved', 'E136:A1', ...)`)."""
    exp, name = ARM_SOURCES[arm]
    ws = list(ARM_WIRINGS[arm] if wirings is None else wirings)
    if inp not in INPUTS:
        raise ValueError(f'{inp=}')
    if exp == 'E160':
        return E160.group_runs('saved', name, inp, ws)
    M = _arm_module(exp)
    out = {}
    for w in ws:
        run = M.load_variant_run(SimpleNamespace(arm=name, panel=inp, wiring=w))
        if run is not None:
            out[w] = run
    return out


def panel_values(run, reading: str, wiring: str) -> pd.DataFrame:
    """A saved run read at a soma reading on its own panel's odors (E160's `model_values`, the reading of record: one
    quantile curve per wiring set on the run's pooled values against the panel's flies, the flies' trial noise at the
    wiring's seed index, all of the panel's odors): KCs x the panel's odors in the flies' units."""
    return E160.model_values(run, reading, wiring)


def shared_values(run, reading: str, wiring: str) -> pd.DataFrame:
    """`panel_values` on the shared odors only: the run read on its whole panel, then the 12 shared odors kept.
    Refuses (PermissionError) before the planner's rulings on the lock's open points are committed
    (`require_rulings`)."""
    require_rulings()
    return panel_values(run, reading, wiring)[shared_odors()]


# ---------------------------------------------------------------------------
# the footings

def reach(values, rate: float) -> dict:
    """The criterion at which `values` respond (strictly above it) at the response rate nearest `rate` over their
    finite entries (E160's `matched_criterion`), the rate attained, the miss and whether the rung is reached: the
    attained rate within one entry (1 / the number of finite entries) of `rate`."""
    a = np.asarray(values, dtype=float)
    n = int(np.isfinite(a).sum())
    if n == 0:
        return dict(criterion=float('nan'), attained=float('nan'), rate=float(rate), miss=float('nan'),
                    reached=False, n_entries=0)
    c = E160.matched_criterion(a, float(rate))
    att = E160.fly_rate(a, c)
    return dict(criterion=float(c), attained=float(att), rate=float(rate), miss=float(att - rate),
                reached=bool(abs(att - rate) <= 1.0 / n + 1e-12), n_entries=n)


def footing_criteria(tables: Mapping[str, pd.DataFrame], footing: str, record: float,
                     rate: Optional[float] = None) -> Dict[str, dict]:
    """Each table's criterion at a footing: 'A' (as scored) its criterion of record `record`; 'B' (one response rate)
    moved until its response rate over the table's odors is `rate` (`reach`). Per table: criterion, attained,
    reached (always at 'A')."""
    if footing == 'A':
        return {k: dict(criterion=float(record), attained=E160.fly_rate(t.to_numpy(dtype=float), record), rate=None,
                        miss=0.0, reached=True) for k, t in tables.items()}
    if footing != 'B' or rate is None:
        raise ValueError(f'{footing=} {rate=}')
    return {k: reach(t.to_numpy(dtype=float), float(rate)) for k, t in tables.items()}


def rungs(stats_a: Mapping[str, pd.DataFrame]) -> Dict[str, float]:
    """Footing B's rungs from the sets at footing A (`set_stats` per set): 'control' the control flies' mean response
    rate over the shared odors (the first, of record), 'megamat' megamat's flies', then BESIDE_RUNGS as 'r0p05',
    'r0p125'."""
    out = {'control': float(stats_a['control']['rate'].mean()), 'megamat': float(stats_a['megamat']['rate'].mean())}
    out.update({rung_label(r): float(r) for r in BESIDE_RUNGS})
    return out


def rung_label(rate: float) -> str:
    """'r0p05' for 0.05 (ASCII, no dot)."""
    return 'r' + f'{float(rate):g}'.replace('.', 'p')


# ---------------------------------------------------------------------------
# the statistics

def table_stats(table: pd.DataFrame, criterion: float) -> dict:
    """E160's `table_stats` with E134's breadth bins for the table's number of odors: its response rate, co-response,
    level on who responds and breadth shares ('none', 'one_to_three', 'four_or_more', 'bin_<label>')."""
    return E160.table_stats(table, float(criterion), E160.breadth_edges(table.shape[1]))


def set_stats(tables: Mapping[str, pd.DataFrame], criteria: Mapping[str, dict]) -> pd.DataFrame:
    """Per table (a fly or a wiring's run), its statistics at its criterion (`table_stats`), with 'criterion',
    'attained' (its response rate at it), 'reached' and 'level' (megamat's response level, '' elsewhere); index the
    tables' names."""
    rows = {}
    for k, t in tables.items():
        c = criteria[k]
        st = table_stats(t, c['criterion']) if np.isfinite(c['criterion']) else {}
        rows[k] = dict(criterion=float(c['criterion']), attained=float(c['attained']), reached=bool(c['reached']),
                       level=next((lv for lv, fl in MEGAMAT_LEVELS.items() if k in fl), ''), **st)
    return pd.DataFrame.from_dict(rows, orient='index')


def set_values(stats: pd.DataFrame, col: str = 'co_response') -> pd.Series:
    """A set's (or a run's wirings') values of one statistic over the tables that reached their rung (open point
    'unreachable_rung': a table that cannot reach it is left out)."""
    s = stats[stats['reached'].astype(bool)][col]
    return s.astype(float)


def set_summary(values: Sequence[float], names: Optional[Sequence[str]] = None) -> dict:
    """E160's `fly_summary` of a set's values (one per fly): mean, min, max, one-fly unit (the root mean squared
    distance of one fly's value from the other flies' mean), each fly against the others, the most atypical fly (in
    one-fly units, `most_atypical_abs`; in raw units `most_atypical_distance`), and the floor (sets of the same flies
    resampled with replacement, 1,000, seed 0, each set's mean against the measured mean in one-fly units)."""
    v = np.asarray(values, dtype=float)
    return E160.fly_summary(v, names)


def atypical_distance(values: Sequence[float]) -> float:
    """The most atypical fly's distance from the other flies' mean, in the statistic's own units (E160's above
    class's)."""
    f = np.asarray(values, dtype=float)
    return float(np.nanmax(np.abs(P._loo_diffs(f[:, None])[:, 0])))


def joint_draws(n_megamat: int, n_control: int, n: int = N_RESAMPLES, seed: int = SEED) -> Tuple[np.ndarray, np.ndarray]:
    """The joint resamples of the two sets' flies, with replacement: one generator (`seed`), megamat's draws first
    (n x n_megamat indices), then the control flies' (n x n_control)."""
    rng = np.random.default_rng(seed)
    dm = rng.integers(0, int(n_megamat), size=(int(n), int(n_megamat)))
    dc = rng.integers(0, int(n_control), size=(int(n), int(n_control)))
    return dm, dc


def _interval(x: np.ndarray) -> Tuple[float, float]:
    lo, hi = np.percentile(np.asarray(x, dtype=float), PERCENTILES)
    return float(lo), float(hi)


def gap(megamat: Sequence[float], control: Sequence[float], draws: Optional[Tuple[np.ndarray, np.ndarray]] = None) \
        -> dict:
    """G, the control flies' mean co-response minus megamat's flies' mean, with its 5th to 95th percentile over the
    joint resamples (`draws`, default `joint_draws` of the two sets' sizes), and "the sets differ" (the interval
    excludes zero). Beside: G in each set's one-fly unit."""
    m = np.asarray(megamat, dtype=float)
    c = np.asarray(control, dtype=float)
    dm, dc = joint_draws(len(m), len(c)) if draws is None else draws
    g = float(c.mean() - m.mean())
    boots = c[dc].mean(axis=1) - m[dm].mean(axis=1)
    lo, hi = _interval(boots)
    um, uc = E160.one_fly_unit(m), E160.one_fly_unit(c)
    return dict(G=g, G_lo=lo, G_hi=hi, sets_differ=bool(lo > 0 or hi < 0), megamat_mean=float(m.mean()),
                control_mean=float(c.mean()), n_megamat=int(len(m)), n_control=int(len(c)),
                G_in_megamat_units=g / um, G_in_control_units=g / uc, megamat_unit=um, control_unit=uc)


def excess_rows(megamat_run: Mapping[str, float], apl16_run: Mapping[str, float], megamat: Sequence[float],
                control: Sequence[float], draws: Optional[Tuple[np.ndarray, np.ndarray]] = None) -> pd.DataFrame:
    """Per wiring (WIRINGS' order, those in either run): X, the megamat run's co-response minus megamat's flies' mean;
    Y, the APL16 run's minus the control flies' mean; H, the megamat run's minus the APL16 run's; and X minus G
    (algebraically the megamat run minus the control flies' mean, megamat's flies cancelling in every resample); X,
    Y and X minus G with their 5th to 95th percentiles over the joint resamples (the run fixed, the flies resampled).
    A wiring missing from a run (or NaN, a run that could not reach its rung) has NaN there."""
    m = np.asarray(megamat, dtype=float)
    c = np.asarray(control, dtype=float)
    dm, dc = joint_draws(len(m), len(c)) if draws is None else draws
    M_, C_ = m[dm].mean(axis=1), c[dc].mean(axis=1)
    G_ = C_ - M_
    mm, cm = float(m.mean()), float(c.mean())
    ws = [w for w in WIRINGS if w in megamat_run or w in apl16_run]
    ws += [w for w in list(megamat_run) + list(apl16_run) if w not in ws]
    rows = []
    for w in ws:
        x_run = float(megamat_run.get(w, np.nan))
        y_run = float(apl16_run.get(w, np.nan))
        row = dict(wiring=w, megamat_run=x_run, apl16_run=y_run, megamat_mean=mm, control_mean=cm, G=cm - mm,
                   X=x_run - mm, Y=y_run - cm, H=x_run - y_run, X_minus_G=(x_run - mm) - (cm - mm))
        for name, val, boots in (('X', x_run, x_run - M_), ('Y', y_run, y_run - C_),
                                 ('X_minus_G', x_run, (x_run - M_) - G_)):
            lo, hi = _interval(boots) if np.isfinite(val) else (np.nan, np.nan)
            row[f'{name}_lo'], row[f'{name}_hi'] = lo, hi
        row['X_minus_G_above_zero'] = bool(np.isfinite(row['X_minus_G_lo']) and row['X_minus_G_lo'] > 0)
        rows.append(row)
    return pd.DataFrame(rows)


def exceeds_gap(rows: pd.DataFrame) -> dict:
    """"The excess exceeds the gap": the interval of X minus G lies above zero on six of the eight wirings (E160's
    `need_of`: three of four, ...; fewer than four wirings read: not classed). Wirings with no interval are not
    counted."""
    lo = rows['X_minus_G_lo'].to_numpy(dtype=float)
    lo = lo[np.isfinite(lo)]
    n, need = int(len(lo)), E160.need_of(len(lo))
    k = int(np.sum(lo > 0))
    cls = NOT_CLASSED if n < E160.MIN_CLASS_WIRINGS else ('exceeds' if k >= need else 'does not exceed')
    return dict(cls=cls, exceeds=bool(cls == 'exceeds'), n_above_zero=k, n_wirings=n, need=need)


def above_class(model: Sequence[float], flies: Sequence[float]) -> dict:
    """E160's "above the flies'" on given values (`E160.above_class`): a wiring is above where its value exceeds the
    flies' mean by more than the most atypical fly's distance from the other flies' mean; 'above' on six of eight
    (three of four), 'inside' otherwise, 'not classed' on fewer than four wirings."""
    return E160.above_class(np.asarray(model, dtype=float), np.asarray(flies, dtype=float))


def no_room(megamat: Sequence[float], control: Sequence[float]) -> dict:
    """"No room" as written: megamat's flies' mean plus their most atypical fly's distance lies below the control
    flies' mean minus theirs. Beside: "the room", the overlap of the two spreads (each set's mean plus or minus its most
    atypical fly's distance), its ends, and whether the spreads are apart in either direction."""
    m = np.asarray(megamat, dtype=float)
    c = np.asarray(control, dtype=float)
    am, ac = atypical_distance(m), atypical_distance(c)
    m_lo, m_hi = float(m.mean() - am), float(m.mean() + am)
    c_lo, c_hi = float(c.mean() - ac), float(c.mean() + ac)
    lo, hi = max(m_lo, c_lo), min(m_hi, c_hi)
    return dict(no_room=bool(m_hi < c_lo), megamat_spread=(m_lo, m_hi), control_spread=(c_lo, c_hi),
                room=bool(lo <= hi), room_lo=lo if lo <= hi else float('nan'), room_hi=hi if lo <= hi else float('nan'),
                apart_either_way=bool(lo > hi), megamat_atypical=am, control_atypical=ac)


def between_sets(arm_megamat: Mapping[str, float], arm_apl16: Mapping[str, float], megamat: Sequence[float],
                 control: Sequence[float]) -> dict:
    """"Between the sets" (an arm): on six of the eight wirings (three of four) its megamat run lies above megamat's
    flies' mean and its APL16 run below the control flies' mean, each by more than that set's floor (the distance in
    the set's one-fly units above the set's floor, E160's mean over 1,000 resamples). Read on the wirings with both
    runs."""
    fm, fc = set_summary(megamat), set_summary(control)
    ws = [w for w in WIRINGS if w in arm_megamat and w in arm_apl16
          and np.isfinite(arm_megamat[w]) and np.isfinite(arm_apl16[w])]
    per = {}
    for w in ws:
        dm = (float(arm_megamat[w]) - fm['mean']) / fm['one_fly_unit']
        dc = (fc['mean'] - float(arm_apl16[w])) / fc['one_fly_unit']
        per[w] = dict(megamat_above_in_units=dm, control_below_in_units=dc,
                      between=bool(dm > fm['floor'] and dc > fc['floor']))
    n, need = len(ws), E160.need_of(len(ws))
    k = int(sum(v['between'] for v in per.values()))
    cls = NOT_CLASSED if n < E160.MIN_CLASS_WIRINGS else ('between' if k >= need else 'not between')
    return dict(cls=cls, n_between=k, n_wirings=n, need=need, megamat_floor=fm['floor'], control_floor=fc['floor'],
                per_wiring=per)


OUTCOME_ORDER: Tuple[str, ...] = ('z', 'e', 'd', 'b', 'a', 'c')


def outcome(classes: Mapping[str, str], sets_differ: bool, exceeds: bool, identity_passed: bool) -> dict:
    """The first of (z), (e), (d), (b), (a), (c) that applies (the entry's order). `classes`: the megamat run's class
    against megamat's flies at footing A ('A') and at footing B's two main rungs ('B_control', of record, and
    'B_megamat'); `sets_differ` and `exceeds` at footing B's rung of record. (z) an identity fails; (e) inside at A and
    at both main rungs; (d) the class differs among the three (open point 'class_turns'); (b) above on all three and
    the excess exceeds the gap; (a) above, the sets differ and it does not; (c) above, and the sets do not differ."""
    keys = ('A', 'B_control', 'B_megamat')
    cl = [classes.get(k) for k in keys]
    if not identity_passed:
        return dict(letter='z', why='an identity failed: it stops at the lock')
    if any(c not in ('above', 'inside') for c in cl):
        return dict(letter=None, why=f'a class is not read ({dict(zip(keys, cl))})')
    if all(c == 'inside' for c in cl):
        return dict(letter='e', why='inside on both footings')
    if len(set(cl)) > 1:
        return dict(letter='d', why=f'the class turns with the footing ({dict(zip(keys, cl))})')
    if exceeds:
        return dict(letter='b', why='above on both footings, and the excess exceeds the gap')
    if sets_differ:
        return dict(letter='a', why='above on both, the sets differ, and the excess does not exceed the gap')
    return dict(letter='c', why="above on both, and megamat's flies decide neither: the sets are not told apart")


# ---------------------------------------------------------------------------
# the lock's texts

DEFINITIONS: Dict[str, dict] = {
    'shared_odors': dict(text="2h, IaA, pa, 2-but, eb, ep, 6al, t2h, 1-8ol, 1-5ol, 1-6ol and ms: the 12 odors that "
                              "megamat and the APL16 panel both hold, at the same concentrations (66 pairs)",
                         code='shared_odors (checked against data_prep.stage_population_data.APL16_ODORS[:12], '
                              "megamat's odors and both readings' odors)"),
    'sets': dict(text="megamat's four soma flies in use (E134's locked population kc_soma__megamat__wild_type, E160's "
                      "reading megamat/kc_soma) and the 11 control recordings of the APL16 panel (kc_soma__apl16__control, "
                      "E160's apl16/on); each fly's KCs x odors trial means in its stage's units (baseline-noise SDs)",
                 code="set_tables (E160.flies_of on the set's reading and the shared odors), record_criterion "
                      '(E160.criterion_of)'),
    'runs': dict(text="the family held at megamat's response rate on megamat's input (E134's megamat_held runs) and the "
                      "family on the APL16 input (E90's part B), each on its eight wirings as E160's part M read them "
                      "('saved', 'family'); each read through its own panel's curve and its own flies' noise, set on the "
                      'whole panel (E160.model_values: the reading of record, curve_noise, at the wiring\'s seed index), '
                      'and then on the shared odors only',
                 code='family_runs (E160.group_runs(*E160.FAMILY_HELD, ...)), panel_values (E160.model_values), '
                      'shared_values (panel_values on the shared odors; refuses before the committed rulings)'),
    'footing_A': dict(text='as scored: every fly and every run at its criterion of record (the flies at their set\'s, '
                           "the megamat run at megamat's 5.9486, the APL16 run at the APL16 somata's 1.9684)",
                      code="footing_criteria(tables, 'A', record_criterion(...))"),
    'footing_B': dict(text="one response rate (this experiment's reading of record): every fly's and every run's "
                           'criterion is moved until its response rate over the shared odors is the rung\'s. The two '
                           "main rungs are the control flies' mean response rate on the shared odors (the first, of "
                           "record) and megamat's flies'; 0.05 and 0.125 beside",
                      code="rungs (from set_stats at footing A), footing_criteria(tables, 'B', ..., rate) and reach "
                           '(E160.matched_criterion, a rung reached within one entry)'),
    'G': dict(text="the gap: the control flies' mean co-response minus megamat's flies', on the shared odors at a "
                   'footing (and rung)', code='gap'),
    'X': dict(text="the excess: the megamat run's co-response minus megamat's flies' mean, per wiring",
              code='excess_rows'),
    'Y': dict(text="the APL16 run's co-response minus the control flies' mean, per wiring (small by construction: the "
                   "APL16 run was fitted to the control flies)", code='excess_rows'),
    'H': dict(text="the megamat run's co-response minus the APL16 run's, per wiring", code='excess_rows'),
    'X_minus_G': dict(text='X minus G per wiring, with its interval over the joint resamples (algebraically the megamat '
                           "run minus the control flies' mean: megamat's flies cancel in every resample)",
                      code='excess_rows'),
    'X_share_of_17': dict(text="X as a share of megamat's 17-odor excess: per wiring X over the same run's excess on "
                               "megamat's 17 odors by the criteria of record (E160's part M co-response minus "
                               "megamat's flies' mean, results/E160_coresponders/part_m_values.csv)",
                          code='excess_17 (phase 2)'),
    'units': dict(text="each set's one-fly unit (the root mean squared distance of one fly's value from the other "
                       "flies' mean), floor and most atypical fly (its distance from the other flies' mean), taken "
                       'again on the shared odors at each footing and rung',
                  code='set_summary (E160.fly_summary), atypical_distance'),
    'intervals': dict(text="an interval is the 5th to 95th percentile over 1,000 joint resamples of the two sets' flies "
                           '(with replacement, seed 0)', n_resamples=N_RESAMPLES, seed=SEED,
                      percentiles=list(PERCENTILES), code='joint_draws, gap, excess_rows'),
    'co_response': dict(text=E160.STATISTICS['co_response'], code='table_stats (E160.table_stats, E160.co_response)'),
    'response': dict(text="a unit's trial mean strictly above its criterion (the model's value after its panel's curve "
                          "and its flies' noise)", code='E160.responses'),
    'numbers_of_odors_per_kc': dict(text="the shares of KCs in E134's breadth bins for 12 odors, with 'none', 'one to "
                                         "three' and 'four or more' beside", code='table_stats (E160.breadth_shares)'),
}
READING_NAMES: Dict[str, dict] = {
    'the_sets_differ': dict(text="G's interval excludes zero", code='gap -> sets_differ'),
    'above_megamat': dict(text="\"above megamat's flies'\" or \"inside\": E160's class on the shared odors; X exceeds "
                               "the most atypical megamat fly's distance on six of the eight wirings",
                          code='above_class (E160.above_class)'),
    'excess_exceeds_gap': dict(text='the interval of X minus G lies above zero on six of the eight wirings',
                               code='exceeds_gap'),
    'no_room': dict(text="megamat's flies' mean plus their most atypical fly's distance lies below the control flies' "
                         'mean minus theirs', code='no_room'),
    'between_the_sets': dict(text="an arm: on six of the eight wirings its megamat run lies above megamat's flies' "
                                  "mean and its APL16 run below the control flies' mean, each by more than that set's "
                                  'floor', code='between_sets'),
    'note': 'descriptions: no model\'s class of record is made or changed by them',
}
OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20). It stops at the lock.',
    'e': "The megamat run is inside megamat's flies' on the shared odors on both footings (1 in 20). The excess is then "
         "carried by megamat's five other odors, aa among them, and it goes to the lead on aa.",
    'd': 'Its class turns with the footing (1 in 3): above by the criteria of record and inside at one response rate, '
         "or different between the two main rungs. Megamat's part of the co-responders' result then depends on how "
         "four flies at two response levels are read; a question of reading for Tom and Yang, and E160's class of "
         'record stands meanwhile.',
    'b': "Above on both footings, and the excess exceeds the gap (1 in 6). The excess is the model's on odors that "
         "both sets were given; what is left unread is a fit, which is Tom's and Yang's.",
    'a': 'Above on both, the sets differ, and the excess does not exceed the gap (1 in 5). On these odors the family '
         "is no further from megamat's flies than the control flies are; it goes to Tom and Yang with the question of "
         'the yardstick.',
    'c': "Above on both, and megamat's flies decide neither (1 in 5): the sets are not told apart, and the excess is "
         'not told from the gap. Four flies do not carry the comparison, and the note says so.',
    'f': 'Beside: whether there is room inside both sets.',
    'g': 'Beside: which arms lie between the sets.',
    'h': "Beside: H, how much of the family's own difference between the two panels is the hold's and the reading's.",
    'i': 'Beside: the numbers of odors per KC of the two sets and of the two runs at one response rate.',
}
OUTCOME_RULE = 'the first of (z), (e), (d), (b), (a), (c) that applies, read at footing B; (f) to (i) go beside'
CHANCES: Dict[str, str] = {'z': '1 in 20', 'e': '1 in 20', 'd': '1 in 3', 'b': '1 in 6', 'a': '1 in 5', 'c': '1 in 5',
                           'source': PLANNER}
IDENTITIES: Dict[str, str] = {
    'a': "E160's part F values for the two sets on the shared odors return from this code (results/E160_coresponders/"
         'part_f_megamat_vs_control.csv, rows mvc_record_co_response_* and mvc_matched_co_response_*: every numeric '
         "field; the rows' response rates control_rate_12 and megamat_rate_12 beside); the flies only",
    'b': "on all of each panel's odors the two runs return E160's values of record on every wiring (results/"
         "E160_coresponders/part_m_values.csv, 'saved' 'family', reading curve_noise: co_response, rate, error, "
         'flies_mean, flies_unit, the breadth shares, level_who)',
    'c': "each arm's run returns its own experiment's co-response on each panel's own odors (E161's, E163's and E164's "
         "score_coresponse.csv: value, rate, error; A1, which none of them read, against E160's part M "
         "('saved', 'E136:A1')); beside, the family's rows of the three arms' tables",
    'reads': "every identity reads each panel's own full odor set only, never the shared-odor subset of a run",
    'tolerance': f'{IDENTITY_TOL:g} on every compared value',
}
OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='unreachable_rung',
         point='a fly or a run that cannot reach a rung',
         code_now="reach() calls a rung reached where the attained response rate over the shared odors lies within one "
                  "entry (1 / the table's finite entries) of the rung. A fly that does not reach it is left out of its "
                  "set at that rung (the set's mean, unit, floor and resamples on the other flies); a run that does not "
                  "is NaN on that wiring, which leaves the wiring out of the six-of-eight counts (E160's need_of of the "
                  'rest; fewer than four wirings: not classed). Every miss is recorded',
         alternative='keep every fly and run at the nearest attainable rate, with the miss recorded beside'),
    dict(id='criterion_moved_for_a_run',
         point='how the criterion is moved for a run',
         code_now="on the run's values after its panel's curve and its flies' noise (set on the whole panel, "
                  "unchanged), restricted to the 12 shared odors: E160's matched_criterion until the response rate over "
                  'the shared odors is the rung',
         alternative="move it on the whole panel's values until the whole panel's rate is the rung, then read the "
                     'shared odors; or set the curve again on the shared odors'),
    dict(id='per_fly_or_per_set',
         point="footing B's criterion for the flies",
         code_now="every fly's criterion is moved on its own until its rate is the rung (the entry's \"every fly's\"); "
                  "at the control rung megamat's flies are as in E160's part F 'matched' line",
         alternative="one criterion per set, moved until the set's mean rate is the rung (the flies' own differences in "
                     'response rate kept)'),
    dict(id='rung_values',
         point="the main rungs' values",
         code_now="computed from the flies at footing A: the control flies' mean rate over the shared odors "
                  "(0.07467501710052896 in E160's part F) and megamat's flies' (0.10293780213627043); the runs moved to "
                  'the same numbers; identity (a) checks both against E160',
         alternative="the entry's rounded 0.075 and 0.103"),
    dict(id='rung_of_record',
         point="which main rung footing B's readings are of record at",
         code_now="the first main rung (the control flies' rate) is of record for the classes, (b), (a) and (c) and the "
                  "reading names; the second (megamat's rate) is read beside, and a letter that differs there is "
                  "called a near-tie; (e) and (d) read the class at footing A and at both main rungs",
         alternative='both main rungs required to agree, a disagreement read as (d)'),
    dict(id='class_turns',
         point="(d), 'its class turns with the footing'",
         code_now="the megamat run's class against megamat's flies differs anywhere among footing A, footing B's first "
                  'main rung and its second (in either direction)',
         alternative="only 'above at footing A and inside at B's first main rung', or a difference between the two "
                     'main rungs'),
    dict(id='outcome_c',
         point='(c) when (b) does not apply and the sets do not differ',
         code_now="(c) wherever the run is above on both footings, the excess does not exceed the gap and the sets "
                  'are not told apart, whatever the interval of X minus G',
         alternative='also require the interval of X minus G to contain zero on three or more wirings, with no letter '
                     '(recorded as such) otherwise'),
    dict(id='x_minus_g_cancels',
         point="X minus G under the joint resamples",
         code_now="computed literally per draw as X* - G*; since X* - G* = (run - M*) - (C* - M*) = run - C*, megamat's "
                  "flies cancel and the interval is over the control flies' resamples alone: \"the excess exceeds the "
                  "gap\" reads whether the megamat run lies above the control flies' mean",
         alternative="draw X's and G's megamat flies independently (two resamples of megamat's flies), so that "
                     "megamat's four flies enter the interval twice"),
    dict(id='joint_draws',
         point='the joint resamples',
         code_now="one generator seeded 0: megamat's draws first (1,000 x its flies), then the control flies' (1,000 x "
                  'theirs); a set read on fewer flies at a rung (a fly that cannot reach it) gets draws of its own size '
                  'from the same seed',
         alternative='separate generators per set (seeds 0 and 1)'),
    dict(id='floor_in_between',
         point="\"by more than that set's floor\" (between the sets)",
         code_now="the arm run's distance from the set's mean, in the set's one-fly units, above the set's floor "
                  "(E160's fly_summary: the mean over 1,000 resamples of a resampled set's mean against the measured "
                  'mean, in one-fly units), at the same footing and rung',
         alternative="the floor's upper 90 % bound (floor_hi), or the most atypical fly's distance"),
    dict(id='no_room_direction',
         point="'no room' when megamat's flies lie above the control flies",
         code_now="as written, one direction only (megamat's top below the control flies' bottom); the overlap of the "
                  'two spreads and whether they are apart either way go beside',
         alternative='the symmetric reading of record (no overlap in either direction)'),
    dict(id='arm_sources',
         point='which archived runs give each arm on each panel and wiring',
         code_now='D1 and K0: E161\'s reads (E161.load_variant_run, lock-checked; archive data/model_outputs/'
                  "E161_kc_specific_gains/read); D1L and Q2: E164's; C1: E163's 'C1_fam' (at the family's base); A1: "
                  "E136's fitted arm through E160's part M path ('saved', 'E136:A1'). Each on megamat's and on the APL16 "
                  "input, read at megamat/kc_soma and apl16/on (APL on only)",
         alternative="C1 at E139's inhadd314 base ('C1_inhadd314') beside, or another arm of E161 / E164"),
    dict(id='a1_wirings',
         point="A1's four wirings",
         code_now='A1 is read on T (P3, P4, M2, M3) on both inputs, its megamat runs being saved on T only; three of '
                  'four; its APL16 runs on S (real, P1, P2, M1) are read in identity (c) only',
         alternative="A1's APL16 run on all eight wirings, its megamat run on four"),
    dict(id='megamat_levels',
         point="how megamat's two response levels are reported",
         code_now="beside, classing nothing: each statistic's mean over each level's two flies (E160's MEGAMAT_LEVELS: "
                  'low 2022-10-10/1 and /2, high 2022-10-11/1 and 2022-11-10/1) at every footing and rung; at footing B '
                  "each fly is at the rung, so the levels' rates are equal by construction",
         alternative='each fly given alone, or the levels as two sets with their own units'),
    dict(id='x_share_of_17',
         point="X as a share of megamat's 17-odor excess",
         code_now="per wiring, X on the shared odors over the same run's 17-odor excess by the criteria of record "
                  "(E160's part M co-response minus megamat's flies' mean on 17 odors), the mean over the wirings and "
                  "the ratio of the means beside; at footing B over the same 17-odor excess (E160's, unmoved)",
         alternative='the ratio of the means only, or the 17-odor excess also moved to the rung'),
    dict(id='c1_flagged_wirings',
         point="C1's two wirings outside the band on response rate rho",
         code_now="taken from E163's classes.json (variants C1_fam, realism: P1 and P3 at this lock) and marked in every "
                  "table of C1; C1's classes beside, of no record",
         alternative='C1 read without those two wirings (on six)'),
)
HOLDS: Tuple[str, ...] = (
    'no simulation, no fit, no search; no measure, gate, yardstick, reading or class of record changes; the megamat '
    'stage error is not scored again; no setting is chosen or made a base; no olfsysm change',
    "E160's lock, tables and script are not rewritten; its confirming readings stay closed",
    "no run is read on the shared odors before the planner's rulings on the open points are committed "
    '(experiments/E165_rulings.json; shared_values refuses)',
    "Yang's processed products only (the 11 control recordings in olfdb); Remy's processed data without the bouton fly "
    '2022-10-21 fly02 and without her older megamat soma flies; the mixtures and validation2 are not read; no '
    'connectome table',
    'the 12 shared odors are at the same concentrations in both sets and both inputs; the APL16 run\'s fit, hold and '
    'curve are over all 16 odors, paa, euc and -aPine among them (model input within 1 log10 unit of the flies\' '
    'concentrations), so Y, H and the arms\' APL16 values involve them through the run',
)


def e160_rungs() -> Dict[str, float]:
    """E160's committed part F response rates over the shared odors (control_rate_12, megamat_rate_12 of the row
    mvc_record_co_response_control_megamat): the values footing B's main rungs are expected to take."""
    t = _e160_table(E160_PART_F).set_index('key')
    r = t.loc['mvc_record_co_response_control_megamat']
    return {'control': float(r['control_rate_12']), 'megamat': float(r['megamat_rate_12'])}


def c1_flagged_wirings() -> List[str]:
    """C1's wirings outside a realism band (E163's classes.json, classes -> C1_fam -> realism: a non-empty text per
    flagged wiring)."""
    d = json.loads(_shared('results', ARM_RESULTS['E163'], 'classes.json').read_text())
    real = ((d.get('classes') or {}).get(ARM_SOURCES['C1'][1]) or {}).get('realism') or {}
    if not isinstance(real, dict) or not real:
        raise ValueError("E163's classes.json gives no realism record for C1_fam")
    return [w for w in WIRINGS if str(real.get(w) or '').strip()]


def _files() -> Dict[str, Path]:
    from data_prep import stage_population_data as D
    files = {'e134_lock': H.HERE / 'experiments' / 'E134_lock.json',
             'e160_lock': H.HERE / 'experiments' / 'E160_lock.json',
             'e160_rulings': H.HERE / 'experiments' / 'E160_rulings.json',
             'e160_script': H.HERE / E160.SCRIPT,
             'e160_part_f': _shared('results', E160_RESULTS, E160_PART_F),
             'e160_part_m': _shared('results', E160_RESULTS, E160_PART_M),
             'e163_classes': _shared('results', ARM_RESULTS['E163'], 'classes.json')}
    for name, reading in SETS.items():
        st, pan, coh = E160.POPULATION_OF[reading].split('__')
        files[f'population_{name}'] = D.pop_path((st, pan, coh))
    for exp, d in ARM_RESULTS.items():
        files[f'{exp.lower()}_score_coresponse'] = _shared('results', d, 'score_coresponse.csv')
        files[f'{exp.lower()}_lock'] = H.HERE / ARM_LOCKS[exp]
    return files


def _file_record(files: Mapping[str, Path]) -> dict:
    return {k: dict(path=str(v).replace(str(H.shared_dir()), '<shared>').replace(str(H.HERE), '<repo>'),
                    bytes=Path(v).stat().st_size, sha256=_sha256_file(Path(v))) for k, v in files.items()}


def sets_record() -> dict:
    """The lock's record of the two sets: reading, population, flies, criterion of record, units (E134's lock)."""
    lock134 = json.loads((H.HERE / 'experiments' / 'E134_lock.json').read_text())
    out = {}
    for name, reading in SETS.items():
        pop = lock134['populations'][E160.POPULATION_OF[reading]]
        flies = E160.reading_flies(reading)
        out[name] = dict(reading=reading, population=E160.POPULATION_OF[reading], flies=flies, n_flies=len(flies),
                         criterion_of_record=float(pop['criterion']), criterion_rule=pop['criterion_rule'],
                         units=pop['units'])
    out['megamat']['levels'] = {k: list(v) for k, v in E160.megamat_levels(lock134).items()}
    return out


def runs_record() -> dict:
    """The lock's record of the two runs and the arms: input, reading, wirings, source."""
    runs = {name: dict(input=inp, reading=reading, wirings=list(WIRINGS), read_against=RUN_SET[name],
                       group_name=list(E160.FAMILY_HELD), panel_odors=E160.reading_odors(reading),
                       source=("E134's megamat_held runs (the family held at megamat's response rate)" if inp == 'megamat'
                               else "E90's part B (the wirings' own fits on the APL16 input)"))
            for name, (inp, reading) in RUNS.items()}
    flagged = c1_flagged_wirings()
    arms = {a: dict(experiment=ARM_SOURCES[a][0], name=ARM_SOURCES[a][1], wirings=list(ARM_WIRINGS[a]),
                    inputs=list(INPUTS), readings=[READING_OF_INPUT[i] for i in INPUTS], source=ARM_TEXT[a],
                    score_table=(f"results/{ARM_RESULTS[ARM_SOURCES[a][0]]}/score_coresponse.csv"
                                 if ARM_SOURCES[a][0] in ARM_RESULTS else
                                 f"results/{E160_RESULTS}/{E160_PART_M} ('saved', 'E136:A1')"),
                    flagged_wirings=(flagged if a == 'C1' else []))
            for a in ARMS}
    return dict(runs=runs, arms=arms)


def lock_contents() -> dict:
    """The lock (before any run is read on the shared odors): every definition of the entry, each tied to the code
    that computes it (the shared odors, the two sets, the two runs, footings A and B with their rungs, G, X, Y, H,
    units and intervals, the arms beside with their archive sources), the names of the readings, the outcomes in
    order, the six-of-eight counts, the identities, the open points (what the code does now and the alternative), the
    holds, and the input files' sha256."""
    od = shared_odors()
    rec = dict(
        experiment=EXPERIMENT, step='lock (part L)', script=SCRIPT, planner=PLANNER, entry=ENTRY, host=_host(),
        time=_now(), commits=H.code_commits(),
        shared_odors=dict(odors=od, n=len(od), n_pairs=len(od) * (len(od) - 1) // 2,
                          check='data_prep.stage_population_data.APL16_ODORS[:12]'),
        sets=sets_record(), **runs_record(),
        footings=dict(A=DEFINITIONS['footing_A'], B=dict(DEFINITIONS['footing_B'], main_rungs=list(MAIN_RUNGS),
                                                         rung_of_record=MAIN_RUNGS[0],
                                                         beside_rungs=[float(r) for r in BESIDE_RUNGS],
                                                         beside_labels=[rung_label(r) for r in BESIDE_RUNGS],
                                                         expected_main_rungs=e160_rungs(),
                                                         expected_from=f'results/{E160_RESULTS}/{E160_PART_F}',
                                                         reach_rule='within one entry: |attained - rung| <= 1 / '
                                                                    "the table's finite entries")),
        definitions=DEFINITIONS, reading_names=READING_NAMES, outcomes=OUTCOMES, outcome_order=list(OUTCOME_ORDER),
        outcome_rule=OUTCOME_RULE, chances=CHANCES,
        six_of_eight=dict(rule="E160's need_of: six of eight, three of four (A1), the same share rounded up for five to "
                               'seven; fewer than four wirings: values and no class',
                          need={str(n): E160.need_of(n) for n in range(4, 9)},
                          min_wirings=E160.MIN_CLASS_WIRINGS, code='E160.need_of'),
        resamples=dict(n=N_RESAMPLES, seed=SEED, percentiles=list(PERCENTILES), ci=CI,
                       floor="E160's fly_summary (1,000 resamples, seed 0, each set on its own)"),
        identities=IDENTITIES, identity_tolerance=IDENTITY_TOL,
        open_points=[dict(p) for p in OPEN_POINTS], holds=list(HOLDS),
        files=_file_record(_files()))
    return json.loads(json.dumps(E160._jsonable(rec)))


def _strip(d: Mapping) -> dict:
    return {k: v for k, v in d.items() if k not in ('time', 'host', 'commits')}


def stats_written() -> List[str]:
    """Any statistic of parts F, M, T or the score already written in results/ (the lock comes first)."""
    found = []
    for pat in ('part_f*', 'part_m*', 'part_t*', 'score*', 'provenance_part_*'):
        found += [str(p) for p in results_dir().glob(pat)]
    return sorted(found)


def make_lock() -> dict:
    """Writes the lock, results/.../lock.json and experiments/E165_lock.json (the same bytes), and its sha256 in
    results/.../lock.sha256 (sha256sum's format). Refuses if a lock exists with other contents (it is never rewritten)
    or if a statistic of a part was written before it. Then commit the copy."""
    lock = lock_contents()
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if _strip(old) == _strip(lock):
            print(f'{old_p} exists with these contents: not rewritten', flush=True)
            return dict(old, sha256=_sha256_file(old_p))
        raise RuntimeError(f'{old_p} exists and differs: the lock is not rewritten')
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(lock, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    sha = _sha256_file(LOCK_COPY)
    (results_dir() / 'lock.sha256').write_text(f'{sha}  {LOCK_NAME}\n')
    print(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {sha}); commit {LOCK_COPY.name} before any other part',
          flush=True)
    return dict(lock, sha256=sha)


def check_lock_constants(lock: Mapping) -> None:
    """The code's shared odors, sets' flies, runs, arms, rungs and open points are the lock's (ValueError
    otherwise)."""
    bad = []
    if (lock.get('shared_odors') or {}).get('odors') != shared_odors():
        bad.append('shared odors')
    for name, reading in SETS.items():
        if ((lock.get('sets') or {}).get(name) or {}).get('flies') != E160.reading_flies(reading):
            bad.append(f'set {name}')
    arms = lock.get('arms') or {}
    if sorted(arms) != sorted(ARMS) or any(arms[a].get('wirings') != list(ARM_WIRINGS[a]) or
                                           arms[a].get('name') != ARM_SOURCES[a][1] for a in ARMS):
        bad.append('arms')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    fb = (lock.get('footings') or {}).get('B') or {}
    if fb.get('main_rungs') != list(MAIN_RUNGS) or fb.get('beside_rungs') != [float(r) for r in BESIDE_RUNGS]:
        bad.append('rungs')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None, check: bool = True) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change and the same bytes as the shared copy, its
    input files unchanged and the code's constants the lock's (with `check`); PermissionError otherwise (ValueError
    for a changed file or constant). Its sha256 in 'sha256'."""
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
            p = Path(e['path'].replace('<shared>', str(H.shared_dir())).replace('<repo>', str(H.HERE)))
            if _sha256_file(p) != e['sha256']:
                raise ValueError(f"{name} ({e['path']}) differs from the lock's sha256")
        check_lock_constants(lock)
    lock['sha256'] = _sha256_file(copy)
    return lock


def require_rulings(copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The planner's rulings on the lock's open points, committed (experiments/E165_rulings.json, the same bytes as
    results/.../rulings.json); PermissionError before. Every reading of a run on the shared odors waits on it."""
    from kcq import stage_readings as R
    copy = RULINGS_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f"{copy.name}: no rulings on the lock's open points yet; no run is read on the shared "
                              'odors before them')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = (results_dir() / RULINGS_NAME) if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    rec = json.loads(copy.read_text())
    rec['sha256'] = _sha256_file(copy)
    return rec


# ---------------------------------------------------------------------------
# part L, the identities (each panel's full odor set for the runs; the flies on the shared odors only as E160's
# part F read them)

def _compare(rows: List[dict], identity: str, key: str, field: str, mine, saved, beside: bool = False,
             **extra) -> None:
    try:
        m, s = float(mine), float(saved)
        d = abs(m - s) if (np.isfinite(m) and np.isfinite(s)) else (0.0 if (np.isnan(m) and np.isnan(s)) else np.inf)
    except (TypeError, ValueError):
        m, s = mine, saved
        d = 0.0 if str(mine) == str(saved) else np.inf
    rows.append(dict(identity=identity, key=key, field=field, mine=m, saved=s, abs_diff=float(d),
                     passed=bool(d <= IDENTITY_TOL), beside=bool(beside), **extra))


PART_F_FIELDS: Tuple[str, ...] = ('reference_mean', 'scored_mean', 'scored_mean_error', 'scored_each_min',
                                  'scored_each_max', 'reference_unit', 'reference_floor', 'reference_most_atypical',
                                  'n_reference', 'n_scored', 'n_odors')


def part_f_like(sides: Mapping[str, pd.DataFrame], ref: str, other: str, stat: str = 'co_response') -> dict:
    """E160's part F comparison fields from two sets' per-fly statistics (`set_stats`): the reference set's mean, unit,
    floor and most atypical fly (one-fly units), the other set's mean and its mean and each fly in the reference's
    one-fly units."""
    R_ = sides[ref][stat].to_numpy(dtype=float)
    O_ = sides[other][stat].to_numpy(dtype=float)
    fs = set_summary(R_, list(sides[ref].index))
    each = (O_ - fs['mean']) / fs['one_fly_unit']
    return dict(reference_mean=fs['mean'], scored_mean=float(O_.mean()),
                scored_mean_error=(float(O_.mean()) - fs['mean']) / fs['one_fly_unit'],
                scored_each_min=float(each.min()), scored_each_max=float(each.max()),
                reference_unit=fs['one_fly_unit'], reference_floor=fs['floor'],
                reference_most_atypical=fs['most_atypical_abs'], n_reference=fs['n_flies'], n_scored=int(len(O_)),
                n_odors=len(SHARED_ODORS))


def identity_flies(saved: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """Identity (a): E160's part F values for the two sets on the shared odors returned through this code: each set
    at footing A (`set_tables`, `record_criterion`, `footing_criteria`, `set_stats`), the main rungs (`rungs`), and
    megamat's flies at footing B's first rung (the control flies' mean rate) against the control flies at footing A,
    E160's 'matched' line. Compares every field of the rows mvc_record_co_response_* and mvc_matched_co_response_*,
    and beside them the rows' control_rate_12 and megamat_rate_12. The flies only; no run is read."""
    saved = _e160_table(E160_PART_F) if saved is None else saved
    saved = saved.set_index('key')
    tabs = {n: set_tables(n) for n in SETS}
    a = {n: set_stats(tabs[n], footing_criteria(tabs[n], 'A', record_criterion(n))) for n in SETS}
    rg = rungs(a)
    b_m = set_stats(tabs['megamat'], footing_criteria(tabs['megamat'], 'B', record_criterion('megamat'),
                                                      rg[MAIN_RUNGS[0]]))
    rows: List[dict] = []
    for opt, side_m in (('record', a['megamat']), ('matched', b_m)):
        sides = {'control': a['control'], 'megamat': side_m}
        for ref, other in (('control', 'megamat'), ('megamat', 'control')):
            key = f'mvc_{opt}_co_response_{ref}_{other}'
            s = saved.loc[key]
            mine = part_f_like(sides, ref, other)
            for f in PART_F_FIELDS:
                _compare(rows, 'a', key, f, mine[f], s[f])
            _compare(rows, 'a', key, 'control_rate_12', float(a['control']['rate'].mean()), s['control_rate_12'],
                     beside=True)
            _compare(rows, 'a', key, 'megamat_rate_12', float(side_m['rate'].mean()), s['megamat_rate_12'],
                     beside=True)
            _compare(rows, 'a', key, 'control_criterion', record_criterion('control'), s['control_criterion'],
                     beside=True)
            if opt == 'matched':
                crit = [float(x) for x in str(s['megamat_criteria']).split()]
                mine_c = [float(side_m.loc[f, 'criterion']) for f in side_m.index]
                _compare(rows, 'a', key, 'megamat_criteria_6g', max(abs(x - y) / abs(y) for x, y in zip(mine_c, crit))
                         <= 5e-6, True, beside=True)
                _compare(rows, 'a', key, 'megamat_reached_all', bool(side_m['reached'].all()), True, beside=True)
    return pd.DataFrame(rows)


RUN_FIELDS: Tuple[str, ...] = ('co_response', 'rate', 'level_who', 'none', 'one_to_three', 'four_or_more')


def run_record(values: pd.DataFrame, reading: str) -> dict:
    """A run's statistics on its panel's full odor set at the panel's criterion of record (`table_stats`), with its
    error against the panel's flies in their one-fly unit (E160's `flies_coresponse` and `one_fly_error`), as E160's
    part M recorded them."""
    crit = float(E160.criterion_of(reading))
    st = table_stats(values, crit)
    co = list(E160.flies_coresponse(reading).values())
    st.update(error=E160.one_fly_error(st['co_response'], co), flies_mean=float(np.mean(co)),
              flies_unit=E160.one_fly_unit(co), criterion=crit, n_odors=int(values.shape[1]))
    return st


def identity_runs(saved: Optional[pd.DataFrame] = None, wirings: Sequence[str] = WIRINGS) -> pd.DataFrame:
    """Identity (b): on all of each panel's odors the two runs (`family_runs`, `panel_values`) return E160's values of
    record on every wiring (results/E160_coresponders/part_m_values.csv, 'saved' 'family', curve_noise): co_response,
    rate, level_who, the breadth shares, error, flies_mean, flies_unit, and the run's tag beside."""
    saved = _e160_table(E160_PART_M) if saved is None else saved
    s0 = saved[(saved['group'] == E160.FAMILY_HELD[0]) & (saved['name'] == E160.FAMILY_HELD[1]) &
               (saved['reading_name'] == E160.RECORD_READING)]
    rows: List[dict] = []
    for name, (inp, reading) in RUNS.items():
        runs = family_runs(inp, wirings)
        for w in wirings:
            key = _key('b', name, reading, w)
            s = s0[(s0['reading'] == reading) & (s0['wiring'] == w)]
            if w not in runs or len(s) != 1:
                _compare(rows, 'b', key, 'present', w in runs and len(s) == 1, True, run=name, wiring=w)
                continue
            v = panel_values(runs[w], reading, w)
            if list(v.columns) != list(E160.reading_odors(reading)):
                raise ValueError(f"{key}: the run is not read on its panel's full odor set")
            mine = run_record(v, reading)
            s = s.iloc[0]
            for f in RUN_FIELDS + ('error', 'flies_mean', 'flies_unit'):
                _compare(rows, 'b', key, f, mine[f], s[f], run=name, wiring=w)
            _compare(rows, 'b', key, 'n_kcs', int(v.shape[0]), int(s['n_kcs']), run=name, wiring=w)
            _compare(rows, 'b', key, 'tag', getattr(runs[w], 'tag', ''), s['tag'], beside=True, run=name, wiring=w)
    return pd.DataFrame(rows)


def arm_table(exp: str) -> pd.DataFrame:
    """An arm experiment's committed co-response table (results/<exp>/score_coresponse.csv)."""
    return pd.read_csv(_shared('results', ARM_RESULTS[exp], 'score_coresponse.csv'), float_precision='round_trip')


def identity_arms(arms: Sequence[str] = ARMS, family_beside: bool = True) -> pd.DataFrame:
    """Identity (c): each arm's runs (`arm_runs`, on each panel's own odors through `panel_values`) return its own
    experiment's co-response: E161's, E163's and E164's score_coresponse.csv ('value', 'rate', 'error' of the row of
    the arm's name, reading and wiring); A1 against E160's part M ('saved', 'E136:A1': co_response, rate, error), on
    its four wirings and, beside, its APL16 runs on S. Beside: the family's rows of the three tables against the
    family's runs."""
    rows: List[dict] = []
    m160 = _e160_table(E160_PART_M)
    m160 = m160[m160['reading_name'] == E160.RECORD_READING]
    tables = {exp: arm_table(exp) for exp in ARM_RESULTS}
    for arm in arms:
        exp, name = ARM_SOURCES[arm]
        for inp in INPUTS:
            reading = READING_OF_INPUT[inp]
            ws = list(ARM_WIRINGS[arm]) + ([w for w in S_WIRINGS] if (arm == 'A1' and inp == 'apl16') else [])
            runs = arm_runs(arm, inp, ws)
            for w in ws:
                beside = w not in ARM_WIRINGS[arm]
                key = _key('c', arm, reading, w)
                if exp == 'E160':
                    s = m160[(m160['group'] == 'saved') & (m160['name'] == name) & (m160['reading'] == reading) &
                             (m160['wiring'] == w)]
                    cols = {'co_response': 'co_response', 'rate': 'rate', 'error': 'error'}
                else:
                    t = tables[exp]
                    s = t[(t['name'] == name) & (t['reading'] == reading) & (t['wiring'] == w)]
                    cols = {'co_response': 'value', 'rate': 'rate', 'error': 'error'}
                if w not in runs or len(s) != 1:
                    _compare(rows, 'c', key, 'present', w in runs and len(s) == 1, True, beside=beside, arm=arm,
                             wiring=w)
                    continue
                v = panel_values(runs[w], reading, w)
                if list(v.columns) != list(E160.reading_odors(reading)):
                    raise ValueError(f"{key}: the run is not read on its panel's full odor set")
                mine = run_record(v, reading)
                s = s.iloc[0]
                for f, col in cols.items():
                    _compare(rows, 'c', key, f, mine[f], s[col], beside=beside, arm=arm, wiring=w)
    if family_beside:
        for inp in INPUTS:
            reading = READING_OF_INPUT[inp]
            runs = family_runs(inp, WIRINGS)
            for w in WIRINGS:
                v = panel_values(runs[w], reading, w)
                mine = run_record(v, reading)
                for exp, t in tables.items():
                    s = t[(t['name'] == 'family') & (t['reading'] == reading) & (t['wiring'] == w)]
                    key = _key('c_family', exp, reading, w)
                    if len(s) != 1:
                        _compare(rows, 'c_family', key, 'present', False, True, beside=True, arm='family', wiring=w)
                        continue
                    for f, col in (('co_response', 'value'), ('rate', 'rate'), ('error', 'error')):
                        _compare(rows, 'c_family', key, f, mine[f], s.iloc[0][col], beside=True, arm='family',
                                 wiring=w)
    return pd.DataFrame(rows)


def identity_summary(df: pd.DataFrame) -> dict:
    """Per identity: rows, rows passed, the largest difference over the numeric fields (and the row that has it, None
    where every difference is 0), and whether it passes (every row of record and every row beside)."""
    out = {}
    for ident, sub in df.groupby('identity', sort=False):
        d = sub['abs_diff'].astype(float)
        num = sub[np.isfinite(d)]
        worst = sub.loc[d.idxmax()] if float(d.max()) > 0 else None
        out[ident] = dict(n=int(len(sub)), n_passed=int(sub['passed'].sum()), passed=bool(sub['passed'].all()),
                          max_abs_diff=float(d.max()),
                          max_abs_diff_finite=float(num['abs_diff'].max()) if len(num) else float('nan'),
                          worst=(None if worst is None else dict(key=str(worst['key']), field=str(worst['field']))),
                          n_of_record=int((~sub['beside'].astype(bool)).sum()),
                          n_beside=int(sub['beside'].astype(bool).sum()),
                          failed=[f"{r.key}:{r.field}" for r in sub[~sub['passed'].astype(bool)].itertuples()][:50])
    return out


def part_identity(log=print) -> dict:
    """Part L's identities under the committed lock: (a) the flies' part F values, (b) the two runs' part M values,
    (c) the arms' own co-responses. Writes results/.../identity.csv and identity.json (with the lock's sha256); an
    identity that fails is outcome (z): it stops at the lock."""
    lock = require_lock()
    t0 = time.time()
    tabs = []
    for name, fn in (('a', identity_flies), ('b', identity_runs), ('c', identity_arms)):
        df = fn()
        tabs.append(df)
        log(f'identity ({name}): {len(df)} rows, max diff {df.abs_diff.astype(float).max():.3g}, '
            f'{"passed" if df.passed.all() else "FAILED"} ({time.time() - t0:.0f} s)')
    df = pd.concat(tabs, ignore_index=True)
    p = _write_csv(df, 'identity.csv')
    by = identity_summary(df)
    passed = bool(all(by[k]['passed'] for k in ('a', 'b', 'c')))
    rec = dict(experiment=EXPERIMENT, part='identity (part L)', script=SCRIPT, host=_host(), time=_now(),
               seconds=round(time.time() - t0, 1), commits=H.code_commits(), lock_sha256=lock['sha256'],
               tolerance=IDENTITY_TOL, identities=by, passed=passed, beside_passed=bool(by.get('c_family', {})
                                                                                         .get('passed', True)),
               outcome_z=not passed, texts=IDENTITIES,
               sources=dict(a=f'results/{E160_RESULTS}/{E160_PART_F}', b=f'results/{E160_RESULTS}/{E160_PART_M}',
                            c=[f'results/{d}/score_coresponse.csv' for d in ARM_RESULTS.values()] +
                              [f"results/{E160_RESULTS}/{E160_PART_M} ('saved', 'E136:A1')"]),
               reads="each panel's full odor set for every run; the flies on the shared odors only as E160's part F "
                     'read them', table='identity.csv', table_sha256=_sha256_file(p))
    _write_json(results_dir() / 'identity.json', rec)
    return rec


# ---------------------------------------------------------------------------
# parts F, M, T and the score (phase 2, after the planner's rulings on the open points)

def part_f() -> dict:
    """Part F, the flies alone: on the shared odors at each footing and rung, each set's co-response, one-fly unit,
    floor and most atypical fly, and G with its interval; beside, the shares of KCs at no odor, one to three and four
    or more, megamat's two response levels apart, and the room. Phase 2."""
    raise NotImplementedError('part F is phase 2: after the planner rules on the lock\'s open points')


def part_m() -> dict:
    """Part M, the family: the two runs on the shared odors on each wiring, X, Y and H, X minus G with its interval, X
    as a share of megamat's 17-odor excess; the megamat run classed against megamat's flies and against the control
    flies. Phase 2 (reads runs on the shared odors: `shared_values` refuses before the rulings)."""
    require_rulings()
    raise NotImplementedError('part M is phase 2')


def part_t() -> dict:
    """Part T, the arms: each arm's megamat run against megamat's flies and its APL16 run against the control flies on
    the shared odors; how far each moved toward megamat's flies, how far it lies from the control flies, G beside,
    "between the sets". Phase 2."""
    require_rulings()
    raise NotImplementedError('part T is phase 2')


def score() -> dict:
    """Part S, the score: the outcome (the first of (z), (e), (d), (b), (a), (c)) at footing B and (f) to (i) beside.
    Phase 2."""
    require_rulings()
    raise NotImplementedError('the score is phase 2')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'flies', 'model', 'arms', 'score'))
    args = ap.parse_args(argv)
    pd.set_option('display.width', 250)
    if args.part == 'lock':
        rec = make_lock()
        print(f"lock sha256 {rec['sha256']}; {len(rec['open_points'])} open points", flush=True)
    elif args.part == 'identity':
        rec = part_identity()
        print(json.dumps({k: {x: v[x] for x in ('n', 'n_passed', 'passed', 'max_abs_diff', 'worst')}
                          for k, v in rec['identities'].items()}, indent=1), flush=True)
        print('passed' if rec['passed'] else 'AN IDENTITY FAILED: outcome (z), it stops at the lock', flush=True)
    else:
        {'flies': part_f, 'model': part_m, 'arms': part_t, 'score': score}[args.part]()


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E160, what the model's co-responders are and how far they lie from the flies': the co-response and the number of
odors per KC read at matched response rates at every soma reading, what the model's co-responders are made of, the
calyx's zones in Pratyush's tables, and what a filter by rule could reach (experiment_priorities.md, E160; planned by a
Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37; moved on Tom's request of 2026-12-03 about 11:33,
relayed by hal at 11:35; disco's parts claimed 2026-12-03 12:01: L, F, M, W, O, R, C and the note; atlas's part Z, the
calyx's zones, is experiments/E160_calyx_zones.py).

Nothing is fitted, searched, chosen or gated. Every model value is a saved run read again (E134's step-3 runs through
`kcq.stage_readings`, the settings of E143, E145, E149, E150, E158, the male calyces of E144, E134's other models and
E147's model flies), and part W's replays, if any, reproduce saved megamat runs with the family's committed builder.

The interface (every name below is in this module):
- The statistics: `responses(values, criterion)` (a unit's trial mean strictly above the criterion), `co_response(resp)`
  (over a panel's pairs of odors, the summed number of units responding to both over the summed number expected if
  each odor's responders were independent; 1 at chance), `breadth_shares(resp, edges)` (E134's breadth bins, with
  'none', 'one_to_three' and 'four_or_more' beside), `level_who(resp)` (E154's level on who responds: the mean cosine
  distance over the pairs, read for the identity), `fly_rate(values, criterion)`, `matched_criterion(values, rate)`.
- The error in one-fly units: `one_fly_unit`, `one_fly_error(model_value, fly_values)`, `vector_error`,
  `fly_summary` (the flies' mean, one-fly unit, floor over resamples, each fly against the others, the most atypical
  fly).
- The readings: EXPLORING ('megamat/kc_soma', 'apl16/on', 'apl16/off', 'validation2/k'), CONFIRMING
  ('validation2/i', 'validation2/j', 'cmix'), BESIDE ('kmix'), E152's names; `reading_odors`, `reading_flies`,
  `flies_of(reading)` (E134's locked populations, each fly's units x odors in its stage's units), `criterion_of`,
  `model_population(run, reading, wiring)` and `model_values` (the reading of record: one monotone curve on the pooled
  values, the flies' trial noise and criterion; `second=True` the stage's second reading, two or more spikes), LADDER,
  `reading_splits`. The confirming readings refuse before part C's addendum.
- The classes of the statistic: `above_class`, `strong_class`; of KCs: KC_CLASSES, `kc_classes(run, odors,
  responds_on, apl_weights, zones)`, `class_shares(classes, n_odors)`, `variance_explained(feature, n_odors)`,
  `class_verdict(shares, p95s)` ("carries" / "a handle" / "none").
- The zones, for atlas's part Z: ZONES (the lock's definitions). Part Z writes results/E160_coresponders/
  zones_<calyx>.parquet (one row per KC: kc_id and its zone labels), which part W reads.
- The saved settings of part M: `part_m_settings()`, `load_run(group, name, input, wiring, fly)` and `inventory()`.
- The lock: `identities()` (E134's breadth errors and E154's levels on who responds through this path, before the
  lock), `make_lock()`, `require_lock()`, `results_dir()`.
- The rulings of 2026-12-03 13:28 (notes/E160_rulings.md): RULINGS, recorded in experiments/E160_rulings.json and
  results/E160_coresponders/rulings.json (`make_rulings_record`, `require_rulings`; parts M onward refuse without
  it, and every later part's provenance carries its sha256). It is never lock_addendum.json.
- Parts: `part_f()` (the flies alone), `part_m(jobs)` (the models against the flies), `part_r(n_splits)` (rule 2),
  `part_w()` (the classes of KCs, the zone class not read until part Z), `part_o()` (the bound); the ruling before
  part C (14:24): the control mixtures on E137's reading (`read_e137`, E137_READINGS, `identity_kmix_e137`), the
  addendum (`make_addendum`, experiments/E160_lock_addendum.json, whose committed bytes open the confirming readings),
  `part_c()` once, and `score()`.
- The hook for other experiments (viki's E161 score): `run_coresponse(run, reading, wiring)` -> {'value', 'error',
  'flies_max_error', ...}, after the lock; the confirming readings refuse before part C's addendum.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E160_coresponders --part identities  # before the lock
    ./venv/bin/python -u -m experiments.E160_coresponders --part inventory   # part M's saved runs, before the lock
    ./venv/bin/python -u -m experiments.E160_coresponders --part lock    # then commit experiments/E160_lock.json
    ./venv/bin/python -u -m experiments.E160_coresponders --part f
    ./venv/bin/python -u -m experiments.E160_coresponders --part rulings # then commit experiments/E160_rulings.json
    ./venv/bin/python -u -m experiments.E160_coresponders --part m --jobs 3
    ./venv/bin/python -u -m experiments.E160_coresponders --part r [--beside]
    ./venv/bin/python -u -m experiments.E160_coresponders --part w|o
    ./venv/bin/python -u -m experiments.E160_coresponders --part identity_kmix
    ./venv/bin/python -u -m experiments.E160_coresponders --part addendum   # then commit experiments/E160_lock_addendum.json
    ./venv/bin/python -u -m experiments.E160_coresponders --part c          # once
    ./venv/bin/python -u -m experiments.E160_coresponders --part score
    ./venv/bin/python -u -m experiments.E160_coresponders --part addendum   # the claims of M and W, before C
    ./venv/bin/python -u -m experiments.E160_coresponders --part c|score
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import socket
import time
from dataclasses import asdict
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H
from kcq import population_fit as P

EXPERIMENT = 'E160_coresponders'
SCRIPT = 'experiments/E160_coresponders.py'
ZONES_SCRIPT = 'experiments/E160_calyx_zones.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E160_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37'
ENTRY = ("experiment_priorities.md item E160 (proposed by viki 2026-12-03 12:00; moved by viki on Tom's request of "
         "2026-12-03 about 11:33, relayed by hal at 11:35)")
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
REAL = 'real'

EXPLORING: Tuple[str, ...] = ('megamat/kc_soma', 'apl16/on', 'apl16/off', 'validation2/k')
CONFIRMING: Tuple[str, ...] = ('validation2/i', 'validation2/j', 'cmix')
BESIDE: Tuple[str, ...] = ('kmix',)
READINGS: Tuple[str, ...] = EXPLORING + CONFIRMING + BESIDE
ROLE: Dict[str, str] = {**{r: 'exploring' for r in EXPLORING}, **{r: 'confirming' for r in CONFIRMING},
                        **{r: 'beside' for r in BESIDE}}
# the model's input each reading's runs are on
INPUT_OF: Dict[str, str] = {'megamat/kc_soma': 'megamat', 'apl16/on': 'apl16', 'apl16/off': 'apl16',
                            'validation2/k': 'validation2', 'validation2/i': 'validation2',
                            'validation2/j': 'validation2', 'cmix': 'mixtures', 'kmix': 'mixtures'}
INPUTS: Tuple[str, ...] = ('megamat', 'apl16', 'validation2', 'mixtures')
# viki's population of each reading (data_prep/stage_population_data.py, E134's lock 'populations')
POPULATION_OF: Dict[str, str] = {'megamat/kc_soma': 'kc_soma__megamat__wild_type',
                                 'apl16/on': 'kc_soma__apl16__control', 'apl16/off': 'kc_soma__apl16__tnt',
                                 'validation2/k': 'kc_soma__validation2__wild_type',
                                 'validation2/i': 'kc_soma__validation2__wild_type',
                                 'validation2/j': 'kc_soma__validation2__wild_type',
                                 'cmix': 'kc_soma__cmix__wild_type', 'kmix': 'kc_soma__kmix__wild_type'}
# the criterion ladder, in the stage's units (noise SDs; session z at the mixtures), beside the criterion of record
LADDER: Dict[str, Tuple[float, ...]] = {'megamat': (2.0, 3.0, 4.0, 8.0), 'validation2': (2.0, 3.0, 4.0, 8.0),
                                         'apl16': (1.0, 3.0, 4.0), 'cmix': (1.0, 3.0, 4.0), 'kmix': (1.0, 3.0, 4.0)}
RECORD = 'record'
RECORD_READING = 'curve_noise'   # E134's default soma reading
SECOND_READING = 'raw'           # E134's first alternative at the KC somata: two or more spikes, no curve, no noise
KC_CLASSES: Tuple[str, ...] = ('kc_type', 'n_claws', 'lead_glomerulus', 'claws_for_half_drive', 'apl_weight', 'zone')
ZONE_FAMILIES: Tuple[str, ...] = ('zone_radial', 'zone_half1', 'zone_half2', 'zone_half3', 'zone_sector',
                                  'zone_module')
N_SPLITS = 20
N_SPLITS_BESIDE = 200
N_RESAMPLES = 1000
N_PERMUTATIONS = 200
SEED = 0
CI = 0.9
# the classes' thresholds (the entry's)
ABOVE_SHARE = 6 / 8              # "on six of the eight wirings" (three of four where four are read)
STRONG_RECORD = 1.2              # "sits in the strong responses": model over flies 1.2 or more at the record ...
STRONG_LOWEST = 1.1              # ... and 1.1 or less at the ladder's lowest
CARRIES_SHARE = 0.10             # a class "carries" at 0.10 or more of the variance of a KC's number of odors
PERM_PERCENTILE = 95.0           # "a handle" above the permutations' 95th percentile
USABLE_MEDIAN = 0.8              # rule 2: 0.8 or more at the median split
CONFIRMED_MIN = 2                # "confirmed": above the flies' at two of the three confirming readings
N_CLAWS_CAP = 10                 # n_claws classes: 1 .. 9 and '10plus'
HALF_DRIVE_CAP = 4               # claws_for_half_drive classes: '1', '2', '3', '4plus'
APL_QUANTILES = 4                # apl_weight classes: quartiles within a wiring
IDENTITY_TOL = 1e-9
MIN_CLASS_WIRINGS = 4            # ruling 6: fewer wirings get values and no class
NOT_CLASSED = 'not classed'
# Remy's four megamat soma flies at their two response levels (E134's lock, soma_criteria -> megamat ->
# per_fly_rate at 5.9486: 0.062, 0.054 and 0.124, 0.126); `megamat_levels` checks them against the lock
MEGAMAT_LEVELS: Dict[str, Tuple[str, ...]] = {'low': ('2022-10-10/1', '2022-10-10/2'),
                                              'high': ('2022-10-11/1', '2022-11-10/1')}
DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests
_C: Dict[object, object] = {}


# ---------------------------------------------------------------------------
# folders and small helpers

def results_dir() -> Path:
    """results/E160_coresponders/ in the shared directory (created on first use; DIRS['results'] in tests)."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E160_coresponders/[<part>/] in this checkout (created)."""
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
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


def _sha(obj) -> str:
    return hashlib.sha256(json.dumps(obj, default=str, sort_keys=True).encode()).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    return x


def _write_json(path: Path, obj) -> None:
    tmp = path.with_name(f'.{path.name}.{_host()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1) + '\n')
    tmp.replace(path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    p = results_dir() / name
    tmp = p.with_name(f'.{p.name}.{_host()}.tmp')
    df.to_csv(tmp, index=False)
    tmp.replace(p)
    return p


# ---------------------------------------------------------------------------
# the statistics

def responses(values: pd.DataFrame, criterion: float, at_or_above: bool = False) -> pd.DataFrame:
    """Units x odors, 1.0 where a unit's value lies above `criterion` (at or above with `at_or_above`, the model's own
    "two or more spikes"), 0.0 elsewhere, NaN where the value is NaN (an odor the unit was not given)."""
    v = values.astype(float)
    r = (v >= criterion) if at_or_above else (v > criterion)
    return r.astype(float).where(v.notna())


def co_response(resp) -> float:
    """The co-response of a table of responses (units x odors; 1 / 0, NaN where not given): over the pairs of odors,
    the summed number of units responding to both, over the summed number expected if each odor's responders were
    independent (for a pair, the units given both odors times the product of the two odors' response rates among
    them). 1 at chance; NaN where no pair has an expected co-response."""
    X = np.asarray(resp, dtype=float)
    if X.ndim != 2 or X.shape[1] < 2:
        return float('nan')
    F = np.isfinite(X).astype(float)
    X0 = np.where(F > 0, X, 0.0)
    obs = X0.T @ X0                         # per pair, the units responding to both
    N = F.T @ F                             # per pair, the units given both
    S = X0.T @ F                            # S[a, b]: responders to a among the units given b
    iu = np.triu_indices(X.shape[1], k=1)
    with np.errstate(invalid='ignore', divide='ignore'):
        exp = np.where(N > 0, S * S.T / np.where(N > 0, N, 1.0), 0.0)
    e = float(exp[iu].sum())
    return float(obs[iu].sum()) / e if e > 0 else float('nan')


def breadth_edges(n_odors: int):
    """E134's breadth bins for a panel read on `n_odors` odors (viki's `breadth_bins`: closed (lo, hi) pairs)."""
    from data_prep import stage_population_data as D
    return D.breadth_bins(int(n_odors))


def breadth_shares(resp, edges=None) -> pd.Series:
    """The shares of units in E134's breadth bins (`edges`, default those of the table's number of odors; labels as
    kcq.population_fit's `breadth_labels`, e.g. '0', '1', '2_3', '4_8', '9plus' / '9_17'), then 'none' (no odor),
    'one_to_three' and 'four_or_more' beside. A unit missing an odor is binned by the odors it was given."""
    X = np.asarray(resp, dtype=float)
    k = np.nansum(X, axis=1)
    edges = breadth_edges(X.shape[1]) if edges is None else edges
    bins, labels = P.breadth_bins(edges), P.breadth_labels(edges)
    if len(k) == 0:
        return pd.Series(np.nan, index=list(labels) + ['none', 'one_to_three', 'four_or_more'])
    out = [float(np.mean((k >= lo) & (k <= hi))) for lo, hi in bins]
    out += [float(np.mean(k == 0)), float(np.mean((k >= 1) & (k <= 3))), float(np.mean(k >= 4))]
    return pd.Series(out, index=list(labels) + ['none', 'one_to_three', 'four_or_more'])


def bin_labels(edges) -> List[str]:
    """The breadth bins' labels of `edges` (kcq.population_fit's)."""
    return list(P.breadth_labels(edges))


def level_who(resp) -> float:
    """E154's level on who responds: the mean cosine distance over the pairs of odors between their responses across
    the units (kcq.population_fit's `cosine_pairs`; NaN pairs left out)."""
    d = P.cosine_pairs(np.asarray(resp, dtype=float))
    return float(np.nanmean(d)) if np.isfinite(d).any() else float('nan')


def fly_rate(values, criterion: float, at_or_above: bool = False) -> float:
    """A table's overall response rate: the share of its unit x odor entries above `criterion` (at or above with
    `at_or_above`), over the entries it has (data_prep's `fly_rate`): for a table with every odor, the mean over the
    odors of the share of units responding."""
    a = np.asarray(values, dtype=float)
    ok = np.isfinite(a)
    if not ok.any():
        return float('nan')
    return float(((a[ok] >= criterion) if at_or_above else (a[ok] > criterion)).mean())


def matched_criterion(values, rate: float) -> float:
    """The criterion at which `values` respond (strictly above it) at the response rate nearest `rate` (the share of
    finite entries; for a table with every odor, the mean over odors of the share of units responding). With ties at
    the boundary the nearer of the two attainable rates is taken (the higher criterion on a tie). The criterion
    returned is the midpoint between the last value that does not respond and the first that does (the largest value
    where none responds, one below the smallest where all do)."""
    a = np.asarray(values, dtype=float)
    a = np.sort(a[np.isfinite(a)])
    n = len(a)
    if n == 0:
        return float('nan')
    target = float(rate) * n
    u = np.unique(a)
    above = n - np.searchsorted(a, u, side='right')        # responders when the criterion is at u[i]
    cand = np.concatenate([[n], above])                      # the first: below the smallest value
    i = int(np.argmin(np.abs(cand - target) + 1e-12 * np.arange(len(cand))[::-1]))
    if i == 0:
        return float(u[0] - 1.0)
    j = i - 1
    return float(u[j]) if j == len(u) - 1 else float((u[j] + u[j + 1]) / 2.0)


# ---------------------------------------------------------------------------
# the error in one-fly units

def _as_flies(x) -> np.ndarray:
    A = np.asarray(x, dtype=float)
    return A[:, None] if A.ndim == 1 else A


def one_fly_unit(fly_values) -> float:
    """The one-fly unit (kcq.population_fit's): the root mean squared distance of one fly's value (or vector, rows the
    flies) from the mean of the other flies, over flies and entries."""
    return float(P._one_fly_unit(_as_flies(fly_values)))


def one_fly_error(model_value: float, fly_values: Sequence[float]) -> float:
    """The model's value minus the flies' mean, over the one-fly unit (the root mean squared distance of one fly from
    the other flies' mean, as every view): signed, in one-fly units."""
    f = np.asarray(fly_values, dtype=float)
    return float((float(model_value) - float(np.nanmean(f))) / one_fly_unit(f))


def vector_error(model: Sequence[float], fly_table) -> float:
    """A vector's error (breadth's bins): the root mean squared difference from the flies' mean over its entries, over
    the flies' one-fly unit (kcq.population_fit's part error)."""
    A = _as_flies(fly_table)
    m = P._nanmean_rows(A)
    d = np.asarray(model, dtype=float) - m
    return float(np.sqrt(np.nanmean(d ** 2)) / P._one_fly_unit(A))


def fly_summary(fly_values, names: Optional[Sequence[str]] = None, n_resamples: int = N_RESAMPLES,
                seed: int = SEED) -> dict:
    """The flies' side of one statistic (a value per fly, or a vector per fly as rows): their mean (and, for a value,
    min and max), the one-fly unit, each fly against the others (its distance from the other flies' mean, in one-fly
    units; signed for a value, the root mean square over entries for a vector), the most atypical fly (the largest
    absolute distance), and the floor: sets of the same flies resampled with replacement (`n_resamples`, `seed`;
    kcq.population_fit's `floor` draws), each set's mean against the measured mean in one-fly units, their mean and
    90 % range."""
    A = _as_flies(fly_values)
    n = A.shape[0]
    names = [str(i) for i in range(n)] if names is None else [str(x) for x in names]
    mean = P._nanmean_rows(A)
    unit = float(P._one_fly_unit(A))
    loo = P._loo_diffs(A)
    scalar = A.shape[1] == 1
    with np.errstate(invalid='ignore'):
        each = (loo[:, 0] / unit) if scalar else np.sqrt(np.nanmean(loo ** 2, axis=1)) / unit
    i = int(np.nanargmax(np.abs(each))) if np.isfinite(each).any() else 0
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, n, size=(int(n_resamples), n))
    M = P._nanmean_rows(A[draws])
    with np.errstate(invalid='ignore'):
        fl = np.sqrt(np.nanmean((M - mean[None, :]) ** 2, axis=1)) / unit
    q = ((1 - CI) / 2, 1 - (1 - CI) / 2)
    out = dict(n_flies=n, mean=float(mean[0]) if scalar else [float(x) for x in mean], one_fly_unit=unit,
               each=dict(zip(names, [float(x) for x in each])), most_atypical_fly=names[i],
               most_atypical=float(each[i]), most_atypical_abs=float(abs(each[i])),
               loo_mean_abs=float(np.nanmean(np.abs(each))), floor=float(np.nanmean(fl)),
               floor_lo=float(np.nanquantile(fl, q[0])), floor_hi=float(np.nanquantile(fl, q[1])))
    if scalar:
        out.update(min=float(np.nanmin(A)), max=float(np.nanmax(A)),
                   most_atypical_distance=float(abs(loo[i, 0])))
    return out


# ---------------------------------------------------------------------------
# the classes of the statistic

def need_of(n_wirings: int) -> int:
    """How many of `n_wirings` wirings a class needs: six of eight, three of four, the same share rounded up for five
    to seven (ceil(6 / 8 of them)); a model read on fewer than MIN_CLASS_WIRINGS gets values and no class (ruling 6)."""
    return int(math.ceil(ABOVE_SHARE * int(n_wirings) - 1e-12))


def above_class(model_values: Sequence[float], fly_values: Sequence[float]) -> dict:
    """"Above the flies'" for one reading of a model (one value per wiring): a wiring is above if its value exceeds
    the flies' mean by more than the most atypical fly's distance from the other flies' mean; the model is above on
    six of eight wirings (three of four). The entry asks for it by the reading of record and at matched rates (each
    read here, combined by the caller)."""
    f = np.asarray(fly_values, dtype=float)
    loo = P._loo_diffs(f[:, None])[:, 0]
    atyp = float(np.nanmax(np.abs(loo)))
    m = np.asarray(model_values, dtype=float)
    m = m[np.isfinite(m)]
    d = m - float(np.nanmean(f))
    n_above = int(np.sum(d > atyp))
    need = need_of(len(m))
    cls = NOT_CLASSED if len(m) < MIN_CLASS_WIRINGS else ('above' if n_above >= need else 'inside')
    return dict(cls=cls, n_above=n_above, n_wirings=int(len(m)), need=need, atypical_distance=atyp,
                flies_mean=float(np.nanmean(f)), model_mean=float(np.nanmean(m)) if len(m) else float('nan'))


def strong_class(model_record: float, flies_record: float, model_lowest: float, flies_lowest: float) -> dict:
    """"Sits in the strong responses": the model's co-response over the flies' is STRONG_RECORD or more at the
    criterion of record and STRONG_LOWEST or less at the ladder's lowest (each the model's mean over its wirings over
    the flies' mean)."""
    r0 = float(model_record) / float(flies_record)
    r1 = float(model_lowest) / float(flies_lowest)
    return dict(cls='sits in the strong responses' if (r0 >= STRONG_RECORD and r1 <= STRONG_LOWEST) else 'no',
                ratio_record=r0, ratio_lowest=r1)


# ---------------------------------------------------------------------------
# the classes of KCs

def variance_explained(feature: pd.Series, n_odors: pd.Series, n_perm: int = N_PERMUTATIONS, seed: int = SEED) -> dict:
    """The share of the variance of a KC's number of odors that a class explains (the between-group sum of squares
    over the total, over the KCs with a class and a number), with the same under the class permuted among those KCs
    (`n_perm` permutations, `seed`): its mean and 95th percentile."""
    df = pd.DataFrame({'f': feature, 'y': n_odors}).dropna()
    y = df['y'].to_numpy(dtype=float)
    codes, uniq = pd.factorize(df['f'].astype(str), sort=True)
    G = len(uniq)
    tot = float(np.sum((y - y.mean()) ** 2)) if len(y) else 0.0

    def ve(c: np.ndarray) -> float:
        if tot <= 0:
            return float('nan')
        n = np.bincount(c, minlength=G).astype(float)
        s = np.bincount(c, weights=y, minlength=G)
        ok = n > 0
        return float(np.sum(s[ok] ** 2 / n[ok]) - len(y) * y.mean() ** 2) / tot

    share = ve(codes)
    rng = np.random.default_rng(seed)
    perms = np.array([ve(rng.permutation(codes)) for _ in range(int(n_perm))]) if n_perm else np.array([])
    return dict(share=share, perm_mean=float(np.mean(perms)) if len(perms) else float('nan'),
                perm_p95=float(np.percentile(perms, PERM_PERCENTILE)) if len(perms) else float('nan'),
                n_kcs=int(len(y)), n_groups=int(G))


def class_verdict(shares: Sequence[float], p95s: Sequence[float]) -> dict:
    """A class of KCs over a model's wirings: "carries" where it explains CARRIES_SHARE or more of the variance of a
    KC's number of odors and lies above its permutations' 95th percentile (ruling 10's guard) on six of eight wirings
    (three of four), "a handle" where it does not and lies above the permutations' 95th percentile on as many, "none"
    otherwise; "not classed" on fewer than four wirings (ruling 6)."""
    s = np.asarray(shares, dtype=float)
    p = np.asarray(p95s, dtype=float)
    need = need_of(len(s))
    n_carry = int(np.sum((s >= CARRIES_SHARE) & (s > p)))       # ruling 10: a wiring counts only above its p95 too
    n_above = int(np.sum(s > p))
    if len(s) < MIN_CLASS_WIRINGS:
        cls = NOT_CLASSED
    else:
        cls = 'carries' if n_carry >= need else ('a handle' if n_above >= need else 'none')
    return dict(cls=cls, n_carries=n_carry, n_above_perm=n_above, n_wirings=int(len(s)), need=need)


def class_shares(classes: pd.Series, n_odors: pd.Series) -> pd.DataFrame:
    """Per value of a class of KCs: its KCs, its share of the KCs, of the responses (the KCs' numbers of odors summed)
    and of the co-responses (each KC at k odors gives k (k - 1) / 2), and the co-responses' share over the KCs'."""
    df = pd.DataFrame({'c': classes, 'k': n_odors}).dropna()
    df['co'] = df['k'] * (df['k'] - 1) / 2
    g = df.groupby(df['c'].astype(str))
    out = pd.DataFrame({'n_kcs': g.size(), 'responses': g['k'].sum(), 'coresponses': g['co'].sum()})
    out['share_kcs'] = out['n_kcs'] / out['n_kcs'].sum()
    out['share_responses'] = out['responses'] / max(float(out['responses'].sum()), 1e-300)
    out['share_coresponses'] = out['coresponses'] / max(float(out['coresponses'].sum()), 1e-300)
    out['coresponses_over_kcs'] = out['share_coresponses'] / out['share_kcs']
    return out.rename_axis('value').reset_index()


def _claws_for_half(d: np.ndarray) -> float:
    """The fewest claws (ranked by drive) whose positive drive sums to half the KC's summed positive drive; NaN
    without positive drive."""
    x = np.sort(np.clip(np.asarray(d, dtype=float), 0.0, None))[::-1]
    tot = float(x.sum())
    if tot <= 0:
        return float('nan')
    return float(np.searchsorted(np.cumsum(x), tot / 2.0 - 1e-12 * tot) + 1)


def kc_classes(run, odors: Sequence[str], responds_on: pd.DataFrame, apl_weights: Optional[pd.Series] = None,
               zones: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """Per model KC (index kc_id): its type, its number of claws, its lead glomerulus (the glomerulus of its claw with
    the largest drive summed over `odors`), the claws that carry half of a response's drive (the median over its
    responses in `responds_on`, rounded down; none without a response), its weight from APL (in quartiles within the
    wiring, from `apl_weights` indexed by kc_id) and its zones (part Z's columns of `zones`, indexed by kc_id), with
    its number of odors (`n_odors`, from `responds_on`). A claw's drive is the claw stage's window activity with APL on
    (kcq.stage_readings' `stage_changes` at the claws: the window mean minus the settled pre-odor mean), its positive
    part (the lock's KC_CLASS_DEFS)."""
    from kcq import stage_readings as R
    odors = list(odors)
    sc = run.conditions['on']['spike_counts']
    kc_ids = np.asarray(sc.index.get_level_values('kc_id'))
    out = pd.DataFrame(index=pd.Index(kc_ids, name='kc_id'))
    out['kc_type'] = np.asarray(sc.index.get_level_values('kc_type')).astype(str)
    resp = responds_on.copy()
    resp.index = pd.Index(np.asarray(resp.index.get_level_values('kc_id') if 'kc_id' in (resp.index.names or [])
                                     else resp.index), name='kc_id')
    resp = resp.reindex(index=out.index, columns=odors)
    out['n_odors'] = resp.sum(axis=1, min_count=1)
    X = R.stage_changes(run, 'kc_claw', 'on', odors)
    D = np.clip(X.to_numpy(dtype=float), 0.0, None)
    kc_of = np.asarray(run.meta['kc_of_claw'])
    glom = np.asarray(run.meta['claw_glomerulus']).astype(str)
    if len(kc_of) != D.shape[0]:
        raise ValueError(f'{run.tag}: {len(kc_of)} claws in the metadata, {D.shape[0]} in the claw table')
    order = pd.Series(np.arange(len(kc_of))).groupby(kc_of).apply(list).to_dict()
    n_claws, lead, half = {}, {}, {}
    R_on = resp.to_numpy(dtype=float)
    pos = {k: i for i, k in enumerate(out.index)}
    for kc, idx in order.items():
        n_claws[kc] = len(idx)
        tot = D[idx].sum(axis=1)
        lead[kc] = glom[idx[int(np.argmax(tot))]] if tot.max() > 0 else None
        if kc in pos:
            r = R_on[pos[kc]]
            vals = [_claws_for_half(D[idx, j]) for j in range(len(odors)) if r[j] > 0.5]
            vals = [v for v in vals if np.isfinite(v)]
            half[kc] = float(np.floor(np.median(vals))) if vals else np.nan
    nc = pd.Series(n_claws).reindex(out.index)
    out['n_claws'] = nc.map(lambda v: None if pd.isna(v) else (f'{N_CLAWS_CAP}plus' if v >= N_CLAWS_CAP
                                                               else str(int(v))))
    out['lead_glomerulus'] = pd.Series(lead).reindex(out.index)
    hd = pd.Series(half).reindex(out.index)
    out['claws_for_half_drive'] = hd.map(lambda v: None if pd.isna(v) else (f'{HALF_DRIVE_CAP}plus'
                                                                            if v >= HALF_DRIVE_CAP else str(int(v))))
    if apl_weights is not None:
        w = pd.Series(apl_weights).reindex(out.index).astype(float)
        q = pd.qcut(w.rank(method='first'), APL_QUANTILES, labels=[f'q{i + 1}' for i in range(APL_QUANTILES)])
        out['apl_weight'] = q.astype(object).where(w.notna())
    if zones is not None:
        z = zones.copy()
        if 'kc_id' in z.columns:
            z = z.set_index('kc_id')
        for c in [c for c in z.columns if c.startswith('zone_')]:
            out[c] = z[c].reindex(out.index)
    return out


# ---------------------------------------------------------------------------
# the readings

def _e152():
    from experiments import E152_odor_sampling as E152
    return E152


def _e151():
    from experiments import E151_validation2_other_flies as E151
    return E151


def reading_key(reading: str) -> Tuple[str, str, str]:
    """(stage, panel, condition) of a reading (E152's READINGS)."""
    return tuple(_e152().READINGS[reading].key.split('/'))


def reading_panel(reading: str) -> str:
    return reading_key(reading)[1]


def set_of(reading: str) -> Optional[str]:
    """Validation2's set ('k', 'i', 'j') of a reading, None elsewhere."""
    return reading.split('/')[1] if reading.startswith('validation2/') else None


def reading_odors(reading: str) -> List[str]:
    """A reading's odors in the panel's order (E152's `reading_odors`: megamat's 17, the APL16 panel's 16,
    validation2's sets' odors (k: the six's 15), the mixture panels' 8 entries; E137's readings their panel's 8)."""
    if is_e137(reading):
        from data_prep import stage_population_data as D
        return list(D.panel_odors(E137_READINGS[reading][0]))
    return list(_e152().reading_odors(reading))


def reading_flies(reading: str) -> List[str]:
    """A reading's flies in its reference's order (E152's `reading_flies`)."""
    return [str(f) for f in _e152().reading_flies(reading)]


def ladder_of(reading: str) -> Tuple[float, ...]:
    """The criterion ladder: the lock's per panel; E137's baseline-noise readings megamat's (E137_LADDER, beside)."""
    if is_e137(reading):
        return E137_LADDER if E137_READINGS[reading][2] == 'noise' else LADDER[E137_READINGS[reading][0]]
    return LADDER[reading_panel(reading)]


def addendum_path() -> Path:
    return results_dir() / 'lock_addendum.json'


def is_confirming(reading: str) -> bool:
    """A confirming reading: validation2's sets i and j, the control mixtures under any reading."""
    return reading in CONFIRMING or reading.startswith('cmix/')


def _guard(reading: str) -> None:
    """The confirming readings are read once, in part C, after the lock's addendum: they open only where
    results/E160_coresponders/lock_addendum.json has the bytes of a committed experiments/E160_lock_addendum.json
    (PermissionError otherwise)."""
    if is_confirming(reading) and not addendum_open():
        raise PermissionError(f'{reading} is a confirming reading: read in part C only, after the addendum')


def _population(reading: str):
    """viki's recorded population behind a reading (all its flies, with trials; kcq.stage_readings' fly_side)."""
    from experiments import E148_megamat_other_views as M
    from experiments import E150_heldout_panels_calyx as E150
    if reading == 'megamat/kc_soma':
        return M.stage_flies('kc_soma')
    if reading.startswith('validation2/'):
        return _e151().population()
    return E150.panel_population('/'.join(reading_key(reading)))


def criterion_of(reading: str) -> float:
    """The flies' criterion of record at a reading (E134's lock, as the population carries it; E137's lock's for its
    readings)."""
    if is_e137(reading):
        return float(e137_population(reading)[0].criterion)
    return float(_population(reading).criterion)


def units_of(reading: str) -> str:
    return str(_population(reading).units)


def flies_of(reading: str, odors: Optional[Sequence[str]] = None) -> Dict[str, pd.DataFrame]:
    """A reading's flies (E134's locked populations, read as E134's step 1 reads them: `fly_side_read`, validation2's
    sets E151's fly populations), each fly's units x odors trial means in its stage's units, on the reading's odors
    (or `odors`), in the reading's order of flies. Refuses a confirming reading before part C's addendum."""
    _guard(reading)
    from experiments import E134_population_baseline as B
    od = reading_odors(reading) if odors is None else list(odors)
    if is_e137(reading):
        fp = P.fly_populations(e137_population(reading)[0])
        return {str(f.name): f.values.reindex(columns=od).astype(float) for f in fp}
    if reading.startswith('validation2/'):
        pops = _e151()._fly_pops()
        fp = [pops[n] for n in _e151().set_flies(set_of(reading))]
    else:
        fp, _ = B.fly_side_read(_population(reading))
    return {str(f.name): f.values.reindex(columns=od).astype(float) for f in fp}


def seed_index(wiring: str, calyx: Optional[str] = None) -> int:
    """A wiring's seed index for pooling and noise: E136's (its position in WIRINGS), E144's for a male calyx's wiring,
    0 for a single run of another model (as E134's score read it)."""
    if calyx is not None:
        from experiments.E144_a1_malecns_calyces import seed_index as s144
        return int(s144(calyx, wiring))
    return WIRINGS.index(wiring) if wiring in WIRINGS else 0


def _model_cache(reading: str):
    """The FlyCache a model is read with at a reading: validation2's sets E151's (set k as scored: all 20 flies set
    the curve and the noise; sets i and j their own flies), every other reading all the panel's flies."""
    from kcq import stage_readings as R
    s = set_of(reading)
    if s is not None:
        return _e151()._fly_cache(None if s == 'k' else tuple(_e151().set_flies(s)))
    if 'flycache' not in _C:
        _C['flycache'] = R.FlyCache()
    return _C['flycache']


def flies_map(reading: str) -> Dict[str, object]:
    """The flies a model is read against at a reading, per condition ('on' / 'off'; kcq.stage_readings' read_stage
    takes it): `_model_cache`'s for the reading's panel."""
    from kcq import stage_readings as R
    st, pan, _ = reading_key(reading)
    cache = _model_cache(reading)
    return {c: cache.get((st, pan, c)) for c in R.CONDITIONS}


def read_reading(run, reading: str, wiring: str, reading_name: str = 'curve_noise', calyx: Optional[str] = None,
                 flies: Optional[Mapping[str, object]] = None):
    """A saved run's KC somata read at one soma reading on its own panel only (kcq.stage_readings' read_stage, as
    read_run reads that panel): under E134's soma reading `reading_name` ('curve_noise' of record, 'raw' the second,
    'affine_noise', 'curve_noise_own' beside), against `flies` (default `flies_map`), at the wiring's seed index;
    kcq.population_fit's Population on the reading's odors."""
    _guard(reading)
    from kcq import stage_readings as R
    st, pan, cond = reading_key(reading)
    panels = dict(R.run_panels(run, st))
    if pan not in panels:
        raise ValueError(f'{getattr(run, "tag", run)}: no {pan} panel at {st}')
    rd = R.reading_by_name(st, reading_name)
    fm = dict(flies_map(reading) if flies is None else flies)
    pops, _, _, _ = R.read_stage(run, st, pan, list(panels[pan]), rd, fm, seed_index(wiring, calyx),
                                 lock=_e151()._e134_lock())
    pop = pops[cond]
    od = reading_odors(reading)
    lack = [o for o in od if o not in pop.values.columns]
    if lack:
        raise ValueError(f'{getattr(run, "tag", run)}: the run lacks {lack} at {reading}')
    return P.Population(pop.values[od], pop.responds[od], name=pop.name, graded=True)


def model_population(run, reading: str, wiring: str, second: bool = False, calyx: Optional[str] = None):
    """A saved run's KC somata read at a reading (kcq.population_fit's Population, on the reading's odors): by the
    reading of record, E134's default soma reading (one quantile curve per wiring set on the run's pooled APL-on values
    against the flies' pooled trial means, the flies' trial-to-trial noise at the wiring's seed, the flies'
    criterion), or with `second` the stage's second reading (two or more spikes, no curve, no noise). Read on the
    reading's panel alone (`read_reading`), as read_run reads it."""
    return read_reading(run, reading, wiring, SECOND_READING if second else RECORD_READING, calyx)


def model_values(run, reading: str, wiring: str, second: bool = False, calyx: Optional[str] = None) -> pd.DataFrame:
    """A saved run read at a soma reading (`model_population`'s values): KCs x the reading's odors, in the flies'
    units after the stage's curve and the flies' noise (the model's spike counts with `second`)."""
    return model_population(run, reading, wiring, second, calyx).values


def reading_splits(reading: str, n: int = N_SPLITS) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """The splits of a reading's flies (index tuples into `reading_flies`): every division (E143's `stage_splits`)
    where a reading has at most `n` of them (megamat's somata 3, validation2's six 10), otherwise `n` seeded halves
    (kcq.population_fit's `split_halves(n_flies, n, SEED)`)."""
    from experiments import E143_megamat_fly_sampling as E143m
    nf = len(reading_flies(reading))
    every = E143m.stage_splits(nf)
    if len(every) <= int(n):
        return [(tuple(int(i) for i in a), tuple(int(i) for i in b)) for a, b in every]
    return [(tuple(int(i) for i in a), tuple(int(i) for i in b)) for a, b in P.split_halves(nf, int(n), SEED)]


def megamat_levels(lock134: Optional[Mapping] = None) -> Dict[str, Tuple[str, ...]]:
    """MEGAMAT_LEVELS, checked against E134's lock (the low flies below the four flies' mean rate at the criterion of
    record, the high ones above; ValueError otherwise)."""
    if lock134 is None:
        lock134 = json.loads((H.HERE / 'experiments' / 'E134_lock.json').read_text())
    pr = lock134['soma_criteria']['megamat']['per_fly_rate']
    m = float(np.mean(list(pr.values())))
    low = tuple(sorted(f for f, r in pr.items() if r < m))
    high = tuple(sorted(f for f, r in pr.items() if r >= m))
    if (low, high) != (tuple(sorted(MEGAMAT_LEVELS['low'])), tuple(sorted(MEGAMAT_LEVELS['high']))):
        raise ValueError(f"megamat's levels in E134's lock are {low} / {high}, not {MEGAMAT_LEVELS}")
    return dict(MEGAMAT_LEVELS)


# ---------------------------------------------------------------------------
# the saved runs of part M (listed in the lock, read in part M)

def part_m_settings() -> List[dict]:
    """Part M's settings, by group: name, source, inputs, wirings (and the role: 'model' or 'beside')."""
    from experiments import E134_population_baseline as B
    from experiments import E144_a1_malecns_calyces as E144
    from experiments import E150_heldout_panels_calyx as E150
    out = [dict(group='family_fitted', name='family_fitted', source="the family as fitted: E134's step-3 "
                "megamat_fitted and mixtures_fitted runs, E90's part B on the APL16 input, E107's validation2_fitted "
                'runs', inputs=list(INPUTS), wirings=list(WIRINGS), role='model')]
    for name in E150.SETTINGS:
        out.append(dict(group='saved', name=name, source="E150's 27 saved settings (E143's 19 by E143's setting_runs, "
                        "E145's classed points by E145's cell_loader, E149's picks by E149's load_read; 'family' the "
                        'family held, E136:A1 the fitted model)', inputs=list(INPUTS), wirings=list(WIRINGS),
                        role='model'))
    from experiments import E158_calyx_released_panels as E158
    for c in E158.NEW_CELLS:
        out.append(dict(group='grid', name=c.name, source="E158's grid, a new cell (viki's runner, E158's cell_runs); "
                        "the grid's eight saved cells are the saved settings " + ', '.join(
                            sorted({x.saved for x in E158.SAVED_CELLS})), inputs=list(INPUTS), wirings=list(WIRINGS),
                        role='model'))
    for cx in ('L', 'R', 'H'):
        for s in ('family', 'B', 'A1', 'F', 'D1.8', 'D5.8'):
            ws = list(E144.WIRINGS_OF[cx]) if s in ('family', 'B', 'A1') else [REAL]
            out.append(dict(group='male' if cx != 'H' else 'male_beside', name=f'{cx}:{s}',
                            source=f"E144's reads of {E144.CALYCES[cx]} (E144_score's load_run)",
                            inputs=list(INPUTS), wirings=ws, role='model' if cx != 'H' else 'beside'))
    for m in B.BESIDE_MODELS:
        out.append(dict(group='beside_models', name=m, source=f"E134's step-3 '<panel>_fitted_{m}' runs; on the "
                        "APL16 input E90's D1 fit 1 for the firing ceiling, none saved for the others",
                        inputs=list(INPUTS), wirings=[m], role='model'))
    out.append(dict(group='model_flies', name='E147', source="E147's model flies (E147's load_point; family on "
                    'megamat on 8 wirings x 9 input flies, A1 on megamat and family and A1 on APL16 on T)',
                    inputs=['megamat', 'apl16'], wirings=list(WIRINGS), role='beside'))
    return out


def load_run(group: str, name: str, inp: str, wiring: str, fly: Optional[str] = None):
    """One saved run of part M (None where it is not saved)."""
    from kcq import stage_readings as R
    try:
        if group == 'family_fitted':
            if inp == 'megamat' or inp == 'mixtures':
                return R.load_step3_run(f'{inp}_fitted_{wiring}')
            if inp == 'apl16':
                return R.load_e90_run(wiring, 'B')
            return R.load_e107_run('validation2', 'fitted', wiring)
        if group in ('saved', 'grid'):
            return group_runs(group, name, inp, [wiring]).get(wiring)
        if group in ('male', 'male_beside'):
            from experiments import E144_score as S144
            from experiments.E144_a1_malecns_calyces import Point as P144
            cx, s = name.split(':', 1)
            return S144.load_run(P144(cx, s, wiring, inp))
        if group == 'beside_models':
            if inp == 'apl16':
                return R.load_e90_run('fit1', 'D1') if name == 'firing_ceiling' else None
            from experiments import E134_population_baseline as B
            return B.load_run(f'{inp}_fitted_{name}')
        if group == 'model_flies':
            from experiments import E147_megamat_input_flies as E147
            return E147.load_point(name)
    except FileNotFoundError:
        return None
    raise ValueError(f'unknown group {group!r}')


def setting_runs(name: str, inp: str, wirings: Sequence[str] = WIRINGS) -> Dict[str, object]:
    """A saved setting's runs on an input (E152's `_setting_runs` on the held-out inputs; on megamat E143's
    `setting_runs`, E145's `cell_loader` and E152's part B's `e149_pick_runs`), missing wirings left out."""
    if inp != 'megamat':
        return _e152()._setting_runs(name, inp, list(wirings))
    if name.startswith('E145_'):
        from experiments import E145_score as Sc
        load = Sc.cell_loader(name.split('_', 1)[1])
        return {w: r for w in wirings for r in [load(SimpleNamespace(panel='megamat', wiring=w, half=None))]
                if r is not None}
    if name.startswith('E149_'):
        from experiments import E152_classes_by_odors as Bc
        pick = name.split('_', 1)[1]
        rec = ((Bc.load_tables().get('E149') or {}).get('picks') or {}).get(pick)
        if rec is None:
            return {}
        try:
            runs = Bc.e149_pick_runs(pick, rec)
        except FileNotFoundError:
            return {}
        return {w: runs[w] for w in wirings if w in runs}
    from experiments import E143_megamat_fly_sampling as E143m
    return E143m.setting_runs(E143m.SETTING_BY_NAME[name], 'megamat', list(wirings))


def _model_fly_points() -> List[Tuple[str, str, str, str, str]]:
    """E147's points: (tag, setting, panel, fly, wiring)."""
    from experiments import E147_megamat_input_flies as E147
    out = []
    for step in (1, 2):
        for pt in E147.planned_points(step):
            out.append((E147.point_tag(pt.setting, pt.panel, pt.fly, pt.wiring), pt.setting, pt.panel, pt.fly,
                        pt.wiring))
    return out


def group_runs(group: str, name: str, inp: str, wirings: Sequence[str]) -> Dict[str, object]:
    """A part M setting's saved runs on an input per wiring of `wirings` (missing ones left out): the saved settings
    and the grid's cells through their own loaders in one call, every other group run by run (`load_run`)."""
    if group == 'saved':
        return setting_runs(name, inp, list(wirings))
    if group == 'grid':
        from experiments import E158_calyx_released_panels as E158
        return E158.cell_runs(E158.cell(name), inp, list(wirings))
    out = {}
    for w in wirings:
        r = load_run(group, name, inp, w)
        if r is not None:
            out[w] = r
    return out


def _inventory_row(group: str, name: str, inp: str, w: str, fly: Optional[str], role: str, run, tag: str = '',
                   err: str = '') -> dict:
    on = run.conditions.get('on', {}) if run is not None else {}
    sc = on.get('spike_counts')
    return dict(key=_key(group, name, inp, w, fly), group=group, name=name, input=inp, wiring=w, fly=fly or '',
                role=role, saved=run is not None, has_spike_counts=sc is not None, has_claw_win='claw_win' in on,
                n_kcs=int(sc.shape[0]) if sc is not None else 0, n_odors=int(sc.shape[1]) if sc is not None else 0,
                tag=getattr(run, 'tag', tag), source=getattr(run, 'source', ''), error=err)


def inventory(log=print) -> pd.DataFrame:
    """Every run part M would read, loaded once to see what is saved (no statistic): one row per group, name, input,
    wiring (and input fly) with whether the run is saved, whether it has the KC somata's spike counts and the claws'
    window activity with APL on, its KCs and odors; results/E160_coresponders/inventory.csv. A loader's failure is
    recorded in the row's `error` and the run counted as not saved."""
    rows = []
    t0 = time.time()
    for st in part_m_settings():
        g = st['group']
        if g == 'model_flies':
            for tag, setting, inp, fly, w in _model_fly_points():
                err, run = '', None
                try:
                    run = load_run(g, tag, inp, w, fly)
                except Exception as e:          # an inventory records a loader's failure, it does not stop on it
                    err = f'{type(e).__name__}: {e}'[:300]
                rows.append(_inventory_row(g, f'E147:{setting}', inp, w, fly, st['role'], run, tag, err))
        else:
            for inp in st['inputs']:
                err, runs = '', {}
                try:
                    runs = group_runs(g, st['name'], inp, st['wirings'])
                except Exception as e:
                    err = f'{type(e).__name__}: {e}'[:300]
                for w in st['wirings']:
                    rows.append(_inventory_row(g, st['name'], inp, w, None, st['role'], runs.get(w), '', err))
        log(f"inventory {g} {st['name']}: {time.time() - t0:.0f} s")
    df = pd.DataFrame(rows)
    _write_csv(df, 'inventory.csv')
    return df


def inventory_summary(df: pd.DataFrame) -> dict:
    """The lock's record of the inventory: per group and name, the inputs and wirings saved with a soma table and
    those not (listed, not read), and the runs without the claws' window activity (part W)."""
    out = {}
    for (g, n), sub in df.groupby(['group', 'name'], sort=False):
        have = sub[sub.has_spike_counts.astype(bool)]
        lack = sub[~sub.has_spike_counts.astype(bool)]
        noclaw = have[~have.has_claw_win.astype(bool)]
        rec = dict(saved={inp: sorted(set(x.wiring)) for inp, x in have.groupby('input')},
                   no_soma_table={inp: sorted(set(x.wiring)) for inp, x in lack.groupby('input')},
                   no_claw_win={inp: sorted(set(x.wiring)) for inp, x in noclaw.groupby('input')})
        if g == 'model_flies':
            rec = dict(n_saved=int(len(have)), n_not_saved=int(len(lack)), not_saved=sorted(lack.key)[:200],
                       no_claw_win=int(len(noclaw)))
        out[f'{g}|{n}'] = rec
    missing = [k for k, v in out.items() if v.get('no_soma_table') or v.get('n_not_saved')]
    return dict(per_setting=out, settings_with_runs_missing=missing, n_rows=int(len(df)),
                n_saved=int(df.has_spike_counts.astype(bool).sum()))


# ---------------------------------------------------------------------------
# the identities (before the lock): E134's breadth errors and E154's levels on who responds through this path

IDENTITY_BREADTH: Tuple[dict, ...] = (
    dict(reading='megamat/kc_soma', table='score_scores.csv', group='megamat_fitted', source='E134:step3'),
    dict(reading='megamat/kc_soma', table='score_scores.csv', group='megamat_held', source='E134:step3'),
    dict(reading='apl16/on', table='step2_scores.csv', group='B', source='E90:B'),
    dict(reading='apl16/off', table='step2_scores.csv', group='B', source='E90:B'),
    dict(reading='validation2/k', table='step2_scores.csv', group='validation2_fitted', source='E107:B'),
    dict(reading='validation2/k', table='step2_scores.csv', group='validation2_held', source='E107:B'),
)
E134_RESULTS = 'E134_population_baseline'
E154_RESULTS = 'E154_sharing_level_pattern'


def _identity_run(spec: Mapping, wiring: str):
    from kcq import stage_readings as R
    if spec['source'] == 'E134:step3':
        return R.load_step3_run(f"{spec['group']}_{wiring}")
    if spec['source'] == 'E90:B':
        return R.load_e90_run(wiring, 'B')
    return R.load_e107_run('validation2', spec['group'].split('_', 1)[1], wiring)


def fly_breadth_table(reading: str) -> pd.DataFrame:
    """The flies' breadth shares at a reading (rows the flies, columns E134's bins), at the criterion of record."""
    crit = criterion_of(reading)
    od = reading_odors(reading)
    e = breadth_edges(len(od))
    labs = bin_labels(e)
    return pd.DataFrame({f: breadth_shares(responses(t, crit), e)[labs] for f, t in flies_of(reading).items()}).T


def identity_breadth(log=print) -> pd.DataFrame:
    """Identity 1: E134's breadth errors (part_breadth_bins of the family's KC somata by the reading of record,
    curve_noise) returned through this path: each wiring's model values (`model_values`), its responses at the flies'
    criterion (`responses`), its shares in E134's bins (`breadth_shares`) and the error against the flies' shares in
    their one-fly unit (`vector_error`); also whether `responses` gives the population's own responders."""
    rows = []
    for spec in IDENTITY_BREADTH:
        reading = spec['reading']
        st, pan, cond = reading_key(reading)
        saved = pd.read_csv(H.shared_dir() / 'results' / E134_RESULTS / spec['table'])
        saved = saved[(saved.stage == st) & (saved.panel == pan) & (saved.condition == cond) &
                      (saved.reading == 'curve_noise') & (saved.group == spec['group']) & (saved.model == 'C2')]
        if 'source' in saved.columns:
            saved = saved[saved.source == spec['source']]
        flies = fly_breadth_table(reading)
        crit = criterion_of(reading)
        e = breadth_edges(len(reading_odors(reading)))
        for w in WIRINGS:
            run = _identity_run(spec, w)
            pop = model_population(run, reading, w)
            resp = responses(pop.values, crit)
            n_diff = int((resp.fillna(-1) != pop.responds.fillna(-1)).to_numpy().sum())
            mine = vector_error(breadth_shares(resp, e)[bin_labels(e)].to_numpy(), flies.to_numpy())
            s = saved[saved.wiring == w]
            theirs = float(s.part_breadth_bins.iloc[0]) if len(s) == 1 else float('nan')
            rows.append(dict(key=_key('breadth', reading, spec['group'], w), identity='e134_breadth',
                             reading=reading, group=spec['group'], source=spec['source'], wiring=w,
                             table=f"results/{E134_RESULTS}/{spec['table']}", mine=mine, saved=theirs,
                             abs_diff=abs(mine - theirs), n_responses_differ=n_diff,
                             passed=bool(abs(mine - theirs) <= IDENTITY_TOL and n_diff == 0)))
        log(f"identity breadth {reading} {spec['group']}: max diff "
            f"{max(r['abs_diff'] for r in rows[-len(WIRINGS):]):.2e}")
    return pd.DataFrame(rows)


def identity_levels(log=print) -> pd.DataFrame:
    """Identity 2: E154's levels on who responds (step 2's level_raw of the family on T at the exploring readings, and
    each fly's level) returned through this path: `model_values` / `flies_of`, `responses` at the flies' criterion and
    `level_who`."""
    rows = []
    d = H.shared_dir() / 'results' / E154_RESULTS
    lv = pd.read_csv(d / 'step2_levels.csv')
    fl = pd.read_csv(d / 'step2_flies.csv')
    for reading in EXPLORING:
        crit = criterion_of(reading)
        runs = setting_runs('family', INPUT_OF[reading], T_WIRINGS)
        for w in T_WIRINGS:
            pop = model_population(runs[w], reading, w)
            mine = level_who(responses(pop.values, crit))
            s = lv[(lv.reading == reading) & (lv.name == 'family') & (lv.wiring == w)]
            theirs = float(s.level_raw.iloc[0]) if len(s) == 1 else float('nan')
            rows.append(dict(key=_key('level', reading, 'family', w), identity='e154_level', reading=reading,
                             who='family', wiring=w, table=f'results/{E154_RESULTS}/step2_levels.csv', mine=mine,
                             saved=theirs, abs_diff=abs(mine - theirs), passed=bool(abs(mine - theirs) <= IDENTITY_TOL)))
        for f, t in flies_of(reading).items():
            mine = level_who(responses(t, crit))
            s = fl[(fl.reading == reading) & (fl.fly.astype(str) == f)]
            theirs = float(s.level.iloc[0]) if len(s) == 1 else float('nan')
            rows.append(dict(key=_key('level', reading, 'fly', f), identity='e154_level', reading=reading,
                             who='fly', wiring=f, table=f'results/{E154_RESULTS}/step2_flies.csv', mine=mine,
                             saved=theirs, abs_diff=abs(mine - theirs), passed=bool(abs(mine - theirs) <= IDENTITY_TOL)))
        log(f'identity levels {reading}: max diff {max(r["abs_diff"] for r in rows if r["reading"] == reading):.2e}')
    return pd.DataFrame(rows)


def identity_fly_breadth(log=print) -> pd.DataFrame:
    """Beside the two identities: the flies' breadth one-fly unit, floor and most atypical fly through `fly_summary`
    against E134's step 1 (flies_views.csv, part breadth_bins)."""
    v = pd.read_csv(H.shared_dir() / 'results' / E134_RESULTS / 'flies_views.csv')
    rows = []
    for reading in EXPLORING:
        if reading.startswith('validation2/'):
            pop = 'kc_soma__validation2__wild_type'
        else:
            pop = POPULATION_OF[reading]
        s = v[(v.population == pop) & (v.level == 'part') & (v.name == 'breadth_bins')]
        tab = fly_breadth_table(reading)
        fs = fly_summary(tab.to_numpy(), list(tab.index))
        for stat, mine, col in (('one_fly_unit', fs['one_fly_unit'], 'one_fly_unit'), ('floor', fs['floor'], 'floor'),
                                ('loo_max', fs['most_atypical_abs'], 'loo_max'),
                                ('loo_mean', fs['loo_mean_abs'], 'loo_mean')):
            theirs = float(s[col].iloc[0]) if len(s) == 1 else float('nan')
            rows.append(dict(key=_key('flies_breadth', reading, stat), identity='e134_flies_breadth', reading=reading,
                             who='flies', wiring=stat, table=f'results/{E134_RESULTS}/flies_views.csv', mine=mine,
                             saved=theirs, abs_diff=abs(mine - theirs), passed=bool(abs(mine - theirs) <= IDENTITY_TOL)))
        log(f'identity flies breadth {reading}: max diff {max(r["abs_diff"] for r in rows[-4:]):.2e}')
    return pd.DataFrame(rows)


def identities(log=print) -> dict:
    """The two identities of the entry (E134's breadth errors, E154's levels on who responds) and the flies' breadth
    beside, through this experiment's path, before the lock: results/E160_coresponders/identities.json and
    identities.csv. The lock is written only if both pass."""
    from kcq import stage_readings as R
    R.require_lock()
    t0 = time.time()
    tabs = [identity_breadth(log), identity_levels(log), identity_fly_breadth(log)]
    df = pd.concat(tabs, ignore_index=True)
    _write_csv(df, 'identities.csv')
    by = {}
    for ident, sub in df.groupby('identity', sort=False):
        by[ident] = dict(n=int(len(sub)), n_passed=int(sub.passed.sum()), max_abs_diff=float(sub.abs_diff.max()),
                         passed=bool(sub.passed.all()),
                         n_responses_differ=int(sub.n_responses_differ.fillna(0).sum())
                         if 'n_responses_differ' in sub else 0)
    rec = dict(experiment=EXPERIMENT, part='identities', host=_host(), time=_now(), tolerance=IDENTITY_TOL,
               seconds=round(time.time() - t0, 1), commits=H.code_commits(), identities=by,
               named=['e134_breadth', 'e154_level'], beside=['e134_flies_breadth'],
               passed=bool(by['e134_breadth']['passed'] and by['e154_level']['passed']),
               sources=dict(e134_breadth=[f"results/{E134_RESULTS}/{s['table']} group {s['group']}"
                                          for s in IDENTITY_BREADTH],
                            e154_level=[f'results/{E154_RESULTS}/step2_levels.csv (family, T)',
                                        f'results/{E154_RESULTS}/step2_flies.csv'],
                            e134_flies_breadth=[f'results/{E134_RESULTS}/flies_views.csv']),
               table='results/E160_coresponders/identities.csv', table_sha256=_sha256_file(results_dir() /
                                                                                           'identities.csv'))
    _write_json(results_dir() / 'identities.json', rec)
    return rec


# ---------------------------------------------------------------------------
# the lock's texts (the entry's, copied; and disco's readings where the entry is silent)

STATISTICS: Dict[str, str] = {
    'response': "a unit's trial mean strictly above the reading's criterion, in its stage's units (baseline-noise SDs; "
                "session z at the mixtures), as E134 fixed it for each soma reading; the model by the reading of "
                'record responds where its value after the curve and the noise is above the flies\' criterion; under '
                'the second reading at two or more spikes',
    'co_response': 'over the panel\'s pairs of odors, the summed number of KCs that respond to both, divided by the '
                   'summed number expected if each odor\'s responders were independent (per pair the KCs times the '
                   'product of the two odors\' response rates); 1 at chance. With k a KC\'s number of odors and p an '
                   "odor's response rate it is the sum over KCs of k (k - 1) over n ((sum p)^2 - sum p^2) for n KCs",
    'number_of_odors_per_kc': "the shares of KCs in E134's breadth bins for the panel (viki's breadth_bins of the "
                              "reading's number of odors), with 'none' (0), 'one to three' and 'four or more' beside",
    'level_who': "E154's level on who responds (the mean cosine distance over the pairs between the odors' response "
                 'vectors across the KCs): read only for the identity',
    'reading_of_record': "E134's default soma reading (kcq.stage_readings DEFAULT_READINGS['kc_soma'], 'curve_noise'): "
                         "one quantile curve per wiring set on the run's pooled APL-on values against the flies' pooled "
                         "trial means (each fly weighted equally), applied unchanged with APL off; the flies' trial-to-"
                         "trial residual noise ('residual') at NOISE_SEED plus the wiring's seed index; the flies' "
                         "criterion. A model's value is the mean over its wirings",
    'second_reading': "the stage's second reading, E134's first alternative at the KC somata ('raw'): the model's spike "
                      'counts at two or more spikes, no curve, no noise; the flies at their criterion of record. Read '
                      'for outcome (d) only; no matched-rate reading on raw counts (ties among integer counts)',
    'matched_rates': "beside: for each fly, the model's criterion moved (kcq's matched_criterion on the model's values "
                     "after the curve and the noise) until the model's response rate equals that fly's; the model's "
                     'matched value is the mean over the flies of its co-response at each fly\'s rate, compared with '
                     "the flies' mean as by the reading of record. A fly's rate: the share of its KC x odor trial means "
                     "above the criterion of record, over the reading's odors (data_prep's fly_rate). Megamat's four "
                     'soma flies respond at two levels (MEGAMAT_LEVELS), so every megamat matched value is also given '
                     'per level (the mean over the level\'s two flies)',
    'criterion_ladder': 'the co-response at 2, 3, 4 and 8 noise SDs beside the criterion of record at megamat and '
                        'validation2, and at 1, 3 and 4 (noise SDs; session z at the mixtures) at the APL16 panel and '
                        "the mixtures, the model through the same curve and noise",
    'error': "the model's value minus the flies' mean, over the one-fly unit: the root mean squared distance of one "
             "fly's value from the other flies' mean (kcq.population_fit's one-fly unit, as every view); signed for a "
             "value, the root mean square over the entries for breadth's bins",
    'floor': "sets of the same flies resampled with replacement (N_RESAMPLES = 1000, seed 0, kcq.population_fit's floor "
             "draws), each set's mean against the measured mean in the measured set's one-fly unit; the mean and the "
             '90 % range over the draws',
    'one_fly_against_the_others': "each fly's value minus the other flies' mean, in one-fly units; the most atypical "
                                  'fly is the one with the largest absolute distance',
}
KC_CLASS_DEFS: Dict[str, str] = {
    'kc_type': "the KC's type as the run's spike counts index it (level 'kc_type': ab, a'b', g on the hemibrain "
               "wirings; the male CNS's types on E144's calyces)",
    'n_claws': "the KC's number of claws in the wiring (the run's meta kc_of_claw), each count a class, 10 or more "
               "pooled ('10plus')",
    'lead_glomerulus': "the glomerulus (meta claw_glomerulus) of the KC's claw with the largest drive, the drive summed "
                       "over the reading's odors with APL on (ties: the first claw in the wiring's order); no class "
                       'where no claw has positive drive',
    'claws_for_half_drive': "at each of the KC's responses (APL on, the reading of record), the fewest of its claws, "
                            'ranked by their drive at that odor, whose drive sums to half of the KC\'s summed positive '
                            "claw drive there; the KC's class the median over its responses rounded down, '1', '2', "
                            "'3' or '4plus'. A KC with no response has no class, and this class is read among the KCs "
                            'with one or more responses',
    'apl_weight': "the KC's weight from APL: the wiring's APL->KC weight of the KC as the family's builder sets it "
                  "(E83's build_simulator, info['wAPLKC']: the hemibrain's APL->KC synapse weights normalized as "
                  'pyolfsysm does, then breadth-weighted with k = 2 on the lab input\'s breadth), in quartiles within '
                  "the wiring ('q1' lowest to 'q4'), the setting's common APL->KC scale leaving the quartiles "
                  "unchanged; the weights before breadth weighting (wnorm['wAPLKC']) beside; on the male calyces "
                  "E130's builder's",
    'zone': "each zone family of part Z's table (zone_radial, zone_half1, zone_half2, zone_half3, zone_sector, and "
            'zone_module on the male CNS) a class of its own, from the KC\'s kc_id',
    'drive': "a claw's drive is the claw stage's window activity with APL on: the saved run's claw_win minus its "
             "settled pre-odor mean (kcq.stage_readings' stage_changes at the claws, spike share 0), its positive part "
             "(disco's reading, pending the planner's)",
    'number_of_odors': "a KC's number of odors is its number at the reading of record with APL on, at megamat's KC "
                       'somata (17 odors) unless a table says otherwise; under the second reading beside',
    'variance_explained': "the between-group sum of squares of the KCs' numbers of odors over the total, over the KCs "
                          'with a class; against the same with the class permuted among those KCs (200 permutations, '
                          'seed 0, per wiring): the permutations\' mean and 95th percentile',
    'shares': "each class value's share of the KCs, of the responses and of the co-responses (a KC at k odors gives "
              'k (k - 1) / 2)',
}
ZONES: Dict[str, object] = dict(
    calyces=['hemibrain', 'malecns_left', 'malecns_right'],
    tables=dict(hemibrain="Pratyush's hemibrain PN-to-KCclaw tables of 2025-12-05 (olfsysm's "
                          'pyolfsysm/data/from_pratyush/2025-12-05/)',
                malecns="Pratyush's male CNS tables of 2026-10-25 (the shared directory's data/Male-CNS_Tom/), the "
                        'left and the right calyx each a calyx of its own'),
    positions='synapse positions as the connectome tables give them, and nothing else (no recorded region is placed); '
              "a claw's place is the centroid of its PN->KC synapses, a KC's place the centroid of all its PN->KC "
              "synapses in the calyx, a bouton's the centroid of its presynapses (atlas's proposal of 2026-12-03 12:02)",
    frame="each calyx its own: the centre is the centroid of its PN->KC synapses (each synapse one point); the axes "
          'are the principal axes of those synapse positions (the eigenvectors of their covariance), the long axis '
          'first, then by decreasing variance; each axis signed so that its component of largest magnitude is '
          'positive; the scales are the SD of the synapse positions along each axis',
    coordinates="a place's frame coordinates: its position minus the centre, projected on each axis, over that "
                "axis's scale",
    radial=dict(index="the square root of the sum of the three squared frame coordinates of the KC's place",
                thirds=['core', 'middle', 'shell'],
                cuts="the calyx's KCs' own terciles of the radial index (each third a third of the KCs)"),
    halves=dict(axes=[1, 2, 3], cut="the median over the calyx's KCs of the place's coordinate along the axis",
                labels=['lo', 'hi'], note='a place at the median goes to lo'),
    sectors=dict(about='the long axis (axis 1)', angle='atan2(coordinate on axis 3, coordinate on axis 2) in degrees',
                 n=4, labels=['a2_pos', 'a3_pos', 'a2_neg', 'a3_neg'],
                 edges_deg="a2_pos [-45, 45), a3_pos [45, 135), a2_neg [135, 180] and [-180, -135), a3_neg "
                           '[-135, -45)'),
    modules="on the male CNS the tables' own calyx modules beside, as the tables label them (none on the hemibrain)",
    output='results/E160_coresponders/zones_<calyx>.parquet (calyx one of hemibrain, malecns_left, malecns_right): one '
           'row per KC with kc_id (its bodyId), zone_radial, zone_half1, zone_half2, zone_half3, zone_sector and on '
           "the male CNS zone_module, beside x, y, z of its place, its frame coordinates c1, c2, c3 and its radial "
           'index r',
    model_kcs="a model KC takes the zones of its kc_id: the hemibrain bodyId on the family's eight wirings (and on "
              "E144's hemibrain calyx), the male CNS bodyId on E144's male calyces. On a re-drawn wiring a KC keeps "
              "its kc_id's zones (its place in the calyx) whatever inputs the draw gave its claws. Zones are of the "
              'model\'s KCs only',
)
CLASSES: Dict[str, str] = {
    'above': "\"above the flies'\" at a reading: the model's co-response is higher than the flies' mean by more than "
             "the most atypical fly's distance (from the other flies' mean), on six of the eight wirings (three of "
             'four where four are read), by the reading of record and at matched rates. "Inside" otherwise',
    'strong': '"sits in the strong responses": the model\'s co-response over the flies\' is 1.2 or more at the '
              "criterion of record and 1.1 or less at the ladder's lowest (each the model's mean over its wirings "
              "over the flies' mean)",
    'carries': 'a class of KCs "carries" the co-responders if it explains 0.10 or more of the variance of a KC\'s '
               "number of odors on six of the eight wirings (three of four); \"a handle\" if it does not and lies "
               "above the permutations' 95th percentile on as many; \"none\" below",
    'passes': 'a rule\'s bound "passes" if megamat\'s co-response and level of sharing come inside (each within the '
              "most atypical fly's distance of the flies' mean, on six of eight wirings), megamat's soma strength "
              'error rises by no more than its spread over the wirings (the SD over the eight wirings of the family\'s '
              'strength error before the rule), and the random control does not pass',
    'usable': '"usable" for the statistic: rule 2 (Spearman\'s rho over the saved settings between the co-response\'s '
              'error against one half of the flies and against the other) is 0.8 or more at the median split at the '
              "APL16 panel with APL on and with APL off, and at megamat's and validation2's baseline readings "
              '(megamat/kc_soma, validation2/k); the least split beside',
    'confirmed': '"confirmed": the family is above the flies\' at two of the three confirming readings '
                 '(validation2/i, validation2/j, cmix)',
}
OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (about 1 in 20). The experiment stops at the lock.',
    'd': "The excess is the reading's (1 in 10): it is not there under a stage's second reading. It is called not "
         'readable, and nothing is built on it.',
    'c': "It is not confirmed (1 in 10). It is megamat's four flies', and stays a lead.",
    'b': 'Confirmed, and no class carries it (1 in 4). The excess lies in how responses are spread among KCs of every '
         "kind. That is a question of the model's spiking or of the reading, and goes to Tom and Yang before any "
         'mechanism.',
    'a': 'Confirmed, and a class carries it (1 in 2). Single-claw responses point to the claw forms (E163), claw '
         "number or type to a KC's excitability (E161), and a zone to a local APL (E162).",
    'e': 'The statistic is usable, or not.',
    'f': 'The hemibrain wiring differs from its re-drawn versions, or not.',
    'g': 'A zone carries, is a handle or is none, on each of three calyces.',
    'h': "How much of the bouton baseline's excess the family removed.",
    'i': 'Which bounds pass.',
}
OUTCOME_RULE = 'the first of (z), (d), (c), (b), (a) that applies; (e) to (i) go beside'
CHANCES: Dict[str, str] = {'z': 'about 1 in 20', 'd': '1 in 10', 'c': '1 in 10', 'b': '1 in 4', 'a': '1 in 2',
                           'source': PLANNER}
PROBE: Dict[str, object] = dict(
    source="the planner's probe, before any committed code (megamat's KC somata, APL on, criterion of record, each "
           "model through the stage's curve and the flies' noise); the entry's table",
    rows=[
        dict(reading='co-response, the family as fitted, eight wirings', flies='1.75 to 2.06', model='2.53 to 2.64'),
        dict(reading="the same, the family held at the flies' response rate", flies='1.75 to 2.06',
             model='2.72 to 3.00'),
        dict(reading='the same, the bouton baseline / the reference model (one wiring each)', flies='1.75 to 2.06',
             model='3.83 / 2.58'),
        dict(reading='the same at a criterion of 2 noise SDs, the family held', flies='1.32 to 1.43',
             model='1.34 to 1.38'),
        dict(reading="silent KCs at each low-rate fly's own response rate", flies='0.49 to 0.54', model='0.60 to 0.68'),
        dict(reading='KCs at one to three odors, likewise', flies='0.41 to 0.43', model='0.22 to 0.30'),
        dict(reading="validation2, all 20 flies, each on its own odors at its own rate (medians)", flies='2.43',
             model='3.60'),
    ],
    notes=['The model packs its strong responses into fewer KCs: more silent KCs and fewer narrow responders than a '
           'fly at the same response rate, and about as many KCs at four or more odors.',
           'The hemibrain wiring reads like its seven re-drawn versions (2.53 against 2.54 to 2.64 as fitted).',
           "The planner's chances: about 1 in 2 that the excess is confirmed and one class of KCs carries it, 1 in 4 "
           'that it is confirmed and no class does.',
           "The probe already read all 20 of validation2's flies together, with the sets not kept apart: part C is not "
           'blind to the sign at sets i and j. The control mixtures were not read on this statistic.'],
)
BOUND_RULES: Dict[str, str] = {
    'where': "on the family's saved megamat soma tables (held, eight wirings), by the reading of record, APL on",
    'removal': "a removed response's value is set to the criterion of record (it no longer responds); every view is "
               'read again on the table so changed',
    'order': "within a rule's set of responses, KC by KC in a seeded random order (seed 0 and the wiring's seed index), "
             "all of a KC's responses in the set at once, until the wiring's co-response is at or below the flies' "
             'mean; a set exhausted first is read where it stops (recorded)',
    'zone': "the responses of the KCs in the zone (of any zone family of the calyx) whose share of the co-responses "
            'over its share of the KCs is largest on that wiring',
    'lead_glomeruli': "the responses of the KCs whose lead glomerulus is among the glomeruli ranked by their share of "
                      'the co-responses over their share of the KCs, taken in that order',
    'single_claw': "the responses whose claws_for_half_drive is 1",
    'broad': 'the responses of the KCs at four or more odors',
    'random': 'the responses of KCs drawn at random among the KCs that respond (the control)',
    'additive': "instead of removing: each KC's values divided by (its largest value over the odors over the median "
                'over KCs of the largest values) to the power g, g on 0, 0.25, ..., 2, the smallest g that brings the '
                "co-response to the flies' mean; values read at the criterion of record",
    'reading': "disco's reading of the entry's rules (the entry names the rules, not their order or removal), pending "
               "the planner's",
}
PREDICTION: Dict[str, object] = dict(
    source="the planner's probe and chances in the entry (no other prediction is made)",
    per_class={
        'above/megamat/kc_soma': dict(predicted='above', from_probe='the family as fitted 2.53 to 2.64 and held 2.72 '
                                      "to 3.00 against the flies' 1.75 to 2.06; matched rates: more silent KCs (0.60 "
                                      "to 0.68 against 0.49 to 0.54) at each low-rate fly's rate"),
        'above/validation2/k': dict(predicted='above', from_probe='all 20 flies on their own odors at their own rates, '
                                    'medians 3.60 against 2.43 (not set k alone)'),
        'above/apl16/on': dict(predicted='none given', from_probe='not probed'),
        'above/apl16/off': dict(predicted='none given', from_probe='not probed'),
        'strong/megamat/kc_soma': dict(predicted='sits in the strong responses', from_probe='the family held at '
                                       "2 noise SDs 1.34 to 1.38 against the flies' 1.32 to 1.43 (ratio about 1.0), "
                                       'at the criterion of record about 1.4 to 1.5'),
        'carries': dict(predicted='a class carries (1 in 2)', from_probe="the planner's chances: (a) 1 in 2 against "
                        '(b) 1 in 4'),
        'passes': dict(predicted='none given', from_probe='not probed'),
        'usable': dict(predicted='none given', from_probe='not probed'),
        'confirmed': dict(predicted='confirmed (3 in 4: (a) 1 in 2 plus (b) 1 in 4)',
                          from_probe='validation2, all 20 flies, medians 3.60 against 2.43; the mixtures not probed'),
        'f_hemibrain': dict(predicted='does not differ', from_probe='2.53 against 2.54 to 2.64 as fitted'),
        'h_bouton_baseline': dict(predicted="most of the bouton baseline's excess removed, not all",
                                  from_probe="bouton baseline 3.83 (one wiring), the family as fitted 2.53 to 2.64, "
                                             "the flies 1.75 to 2.06"),
    },
    outcome=dict(predicted='a', chance='1 in 2', rule=OUTCOME_RULE),
)
CHOICES: Tuple[str, ...] = (
    "one-fly unit: the root mean squared distance of one fly from the other flies' mean (kcq.population_fit's, 'as "
    "every view'); the entry's 'mean distance' is read so",
    "the flies' value at a reading is the mean over the flies of each fly's co-response (each fly a population, as each "
    'wiring is one); a set\'s co-response is never pooled over flies',
    "'above the flies'': the most atypical fly's distance is its distance from the other flies' mean (raw units); a "
    'wiring is above where model minus the flies\' mean exceeds it',
    "matched rates: the model's matched value is the mean over the flies of its co-response at each fly's rate; per "
    "level at megamat beside (MEGAMAT_LEVELS from E134's lock's per-fly rates at 5.9486: 0.062 and 0.054 low, 0.124 "
    'and 0.126 high)',
    "the classes' primary model is the family held at each panel's operating point (E143's / E150's 'family': E134's "
    "megamat_held and mixtures_held runs, E90's part B on the APL16 input, E136's validation2 reads); the family as "
    'fitted and A1 beside',
    "'six of eight wirings' is read as three of four where a setting is read on four (A1 and E136's arms on megamat on "
    'T; the male calyces on their four wirings)',
    "(d): the family is above at megamat by the reading of record but inside under the second reading ('raw', two or "
    'more spikes; no matched rates on raw counts); the flies keep their criterion of record',
    "(f): the hemibrain wiring differs from its re-drawn versions where its value lies outside the range of the seven "
    'others, by the reading of record at megamat (the other exploring readings beside)',
    "(g): a calyx's zone class is the strongest class over its zone families (carries over a handle over none), each "
    'family read as a class of its own',
    "part W: a claw's drive is its window activity with APL on (claw_win minus the settled pre-odor mean, positive "
    "part), disco's reading pending the planner's; a KC's number of odors at megamat's somata by the reading of record",
    "the KC's weight from APL: E83's builder's breadth-weighted APL->KC weight, in quartiles within a wiring",
    'zones: halves cut at the KCs\' median, radial thirds at the KCs\' terciles, sectors of 90 degrees about the long '
    "axis centred on axes 2 and 3; a model KC keeps its kc_id's zones on every wiring",
    'splits: every division where a reading has at most 20 (megamat 3, validation2/k 10), otherwise 20 seeded halves '
    "(split_halves(n, 20, 0)); the 200 beside likewise (apl16/off: all 35); each half read by its own flies (the "
    'curve, the noise, the reference and the one-fly unit); at apl16/off a half of the TNT recordings sets the noise '
    'and the reference while the curve is set on all control recordings, as E152\'s re-read reads a half',
    "part R: the saved settings are E150's 27, each the mean over its T wirings; the least split beside the median",
    "part O's rules (BOUND_RULES): the removal, its order and the additive rule's grid are disco's reading",
    'part F: megamat against the control flies on the 12 shared odors at three criteria: each set\'s own of record, '
    "the megamat flies at the APL16 criterion (E134's beside), and each megamat fly at the control flies' mean rate; "
    "the APL change also at matched rates (each TNT fly at the control flies' mean rate)",
    'every table has a plain ASCII key column; validation2/i, validation2/j and cmix are not read by any function '
    'before the addendum (a guard refuses them)',
)
HOLDS: Tuple[str, ...] = (
    'not a fit and not a search; no measure, gate, yardstick or class of record changes; the megamat stage error is '
    'not scored again; no setting is chosen or made a base; a bound enters no model',
    "validation2's sets i and j and the control mixtures are not read before part C",
    'no olfsysm change; part W\'s replays (if any) use the family\'s committed builder after an identity of 0 '
    'differing counts',
    "Pratyush's hemibrain and male CNS only; no recorded bouton or claw region is given an identity or a place",
    "Yang's processed products only; Remy's processed data without the bouton fly 2022-10-21 fly02 and without her "
    'older megamat soma flies',
    'megamat at 10^-3 on both sides; every number of the APL16 panel involves paa, euc and -aPine, whose model input '
    "is the ORN data within 1 log10 unit of the flies' concentrations",
)


def readings_record() -> dict:
    """The lock's readings: per reading its role, key, population, flies, odors, criterion of record, units, breadth
    bins, ladder, how a model is read there, and its splits."""
    lock134 = json.loads((H.HERE / 'experiments' / 'E134_lock.json').read_text())
    how = {
        'megamat/kc_soma': "the curve and the noise of Remy's four megamat flies (all of them)",
        'apl16/on': 'the curve and the noise of the 11 control recordings',
        'apl16/off': "the curve set with APL on against the control recordings and applied unchanged; the noise and "
                     'the criterion of the 8 recordings with APL output blocked (TNT)',
        'validation2/k': "as scored: all 20 flies set the curve and the noise (E134's reading, E150's 'all' row); the "
                         "six's reference on their 15 odors",
        'validation2/i': "the set's own reading (E151): its eight flies set the curve and the noise",
        'validation2/j': "the set's own reading (E151): its six flies set the curve and the noise",
        'cmix': "all four control-mixture flies set the curve; no noise (no single trials, kcq.stage_readings' "
                'NO_TRIALS_RULE)',
        'kmix': 'all seven kiwi-mixture flies set the curve; no noise (no single trials); beside, classes nothing',
    }
    out = {}
    for r in READINGS:
        pop = lock134['populations'][POPULATION_OF[r]]
        od = reading_odors(r)
        flies = reading_flies(r)
        sp = reading_splits(r, N_SPLITS)
        sb = reading_splits(r, N_SPLITS_BESIDE)
        out[r] = dict(role=ROLE[r], key='/'.join(reading_key(r)), input=INPUT_OF[r], population=POPULATION_OF[r],
                      flies=flies, n_flies=len(flies), odors=od, n_odors=len(od), criterion=float(pop['criterion']),
                      criterion_rule=pop['criterion_rule'], units=pop['units'],
                      breadth_bins=[list(b) for b in breadth_edges(len(od))], ladder=list(ladder_of(r)),
                      model_read=how[r],
                      splits=dict(n=len(sp), lists=[[list(a), list(b)] for a, b in sp], sha256=_sha(sp)),
                      splits_beside=dict(n=len(sb), sha256=_sha(sb), first=[list(sb[0][0]), list(sb[0][1])]))
    return out


def lock_contents(ident: Mapping, inv_summary: Mapping) -> dict:
    """The lock (the entry's definitions, before any statistic of part F or any model's co-response): the statistics,
    the readings with their flies, odors, criteria and units (E134's lock), the ladder, matched rates and megamat's
    levels, the error, the classes of KCs, the zones (for atlas), part M's settings with the inventory, the splits and
    resamples, the classes, the bound's rules, the outcomes, the identities, the prediction, the readings where the
    entry is silent, the holds, and the input files' sha256."""
    from data_prep import stage_population_data as D
    from kcq import stage_readings as R
    lock134 = json.loads((H.HERE / 'experiments' / 'E134_lock.json').read_text())
    files = {'e134_lock': H.HERE / 'experiments' / 'E134_lock.json'}
    for r in READINGS:
        st, pan, coh = POPULATION_OF[r].split('__')
        files[f'population_{pan}_{coh}'] = D.pop_path((st, pan, coh))
    rec = {k: dict(path=str(v).replace(str(H.shared_dir()), '<shared>').replace(str(H.HERE), '<repo>'),
                   bytes=Path(v).stat().st_size, sha256=_sha256_file(Path(v))) for k, v in files.items()}
    return json.loads(json.dumps(_jsonable(dict(
        experiment=EXPERIMENT, step='lock (part L)', script=SCRIPT, zones_script=ZONES_SCRIPT, planner=PLANNER,
        entry=ENTRY, host=_host(), time=_now(), commits=H.code_commits(),
        statistics=STATISTICS,
        readings=readings_record(), exploring=list(EXPLORING), confirming=list(CONFIRMING), beside=list(BESIDE),
        reading_of_record=asdict(R.DEFAULT_READINGS['kc_soma']),
        second_reading=asdict(R.reading_by_name('kc_soma', SECOND_READING)),
        ladder={k: list(v) for k, v in LADDER.items()},
        matched_rates=dict(rule=STATISTICS['matched_rates'], megamat_levels={k: list(v) for k, v in
                                                                            megamat_levels(lock134).items()},
                           megamat_per_fly_rate=lock134['soma_criteria']['megamat']['per_fly_rate'],
                           fly_rate='data_prep.stage_population_data.fly_rate on the reading\'s odors at the criterion '
                                    'of record'),
        seeds=dict(seed=SEED, seed_index="E136's seed_index for the family's wirings (the position in WIRINGS: "
                   + ', '.join(f'{w} {i}' for i, w in enumerate(WIRINGS)) + "); E144's seed_index(calyx, wiring) "
                   "for a male calyx's; 0 for another model's single run, as E134's score read it"),
        kc_classes=dict(classes=list(KC_CLASSES), definitions=KC_CLASS_DEFS, n_claws_cap=N_CLAWS_CAP,
                        half_drive_cap=HALF_DRIVE_CAP, apl_quantiles=APL_QUANTILES, n_permutations=N_PERMUTATIONS,
                        permutation_seed=SEED, carries_share=CARRIES_SHARE, perm_percentile=PERM_PERCENTILE),
        zones=ZONES,
        part_m=dict(settings=part_m_settings(), inventory=inv_summary,
                    rule='a setting without a saved soma table at an input and wiring is listed (inventory) and not '
                         'read there; the hemibrain wiring is set against the seven re-drawn ones; E147\'s model flies '
                         'go beside'),
        splits=dict(n=N_SPLITS, n_beside=N_SPLITS_BESIDE, seed=SEED, rule=CHOICES[12]),
        resamples=dict(n=N_RESAMPLES, seed=SEED, rule=STATISTICS['floor']),
        thresholds=dict(above_share=ABOVE_SHARE, strong_record=STRONG_RECORD, strong_lowest=STRONG_LOWEST,
                        carries_share=CARRIES_SHARE, perm_percentile=PERM_PERCENTILE, usable_median=USABLE_MEDIAN,
                        confirmed_min=CONFIRMED_MIN, identity_tol=IDENTITY_TOL),
        classes=CLASSES, bound=BOUND_RULES, outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE, chances=CHANCES,
        identities=dict(ident), prediction=PREDICTION, probe=PROBE, choices=list(CHOICES), holds=list(HOLDS),
        files=rec))))


def _strip(d: Mapping) -> dict:
    return {k: v for k, v in d.items() if k not in ('time', 'host', 'commits')}


def stats_written() -> List[str]:
    """Any statistic of this experiment beyond the identities and the inventory already written (part F, M, W, O, R,
    C, the score)."""
    rd = results_dir()
    found = []
    for pat in ('part_f*', 'part_m*', 'part_w*', 'part_o*', 'part_r*', 'part_c*', 'score*', 'classes.json',
                'provenance_part_*'):
        found += [str(p) for p in rd.glob(pat)]
    return sorted(found)


def make_lock() -> dict:
    """Writes the lock, results/E160_coresponders/lock.json and experiments/E160_lock.json (the same bytes), after
    the identities (identities.json, both passed) and the inventory (inventory.csv); refuses if a lock exists with
    other contents (it is never rewritten), if an identity failed (outcome (z): the experiment stops at the lock) or
    if any statistic of a part was written before it. Then commit the copy."""
    ip = results_dir() / 'identities.json'
    if not ip.exists():
        raise RuntimeError('no identities.json: run --part identities first (the identities come before the lock)')
    ident = json.loads(ip.read_text())
    if not ident.get('passed'):
        raise RuntimeError(f'an identity failed ({ident.get("identities")}): outcome (z), the experiment stops at the '
                           'lock')
    iv = results_dir() / 'inventory.csv'
    if not iv.exists():
        raise RuntimeError('no inventory.csv: run --part inventory first')
    inv = pd.read_csv(iv, keep_default_na=False)
    for c in ('saved', 'has_spike_counts', 'has_claw_win'):
        inv[c] = inv[c].astype(str).str.lower().eq('true')
    lock = lock_contents(ident, inventory_summary(inv))
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if _strip(old) == _strip(lock):
            print(f'{old_p} exists with these contents: not rewritten', flush=True)
            return old
        raise RuntimeError(f'{old_p} exists and differs: the lock is not rewritten')
    found = stats_written()
    if found:
        raise PermissionError(f'statistics exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(lock, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    print(f'wrote {LOCK_COPY} and {lock_path()}; commit {LOCK_COPY.name} before any other part', flush=True)
    return lock


def check_lock_constants(lock: Mapping) -> None:
    """The code's readings (flies, odors, criteria, splits), classes, zones and thresholds are the lock's (ValueError
    otherwise)."""
    bad = []
    rr = lock.get('readings') or {}
    for r in READINGS:
        x = rr.get(r) or {}
        if x.get('odors') != reading_odors(r) or x.get('flies') != reading_flies(r):
            bad.append(f'reading {r}')
        if (x.get('splits') or {}).get('sha256') != _sha(reading_splits(r, N_SPLITS)):
            bad.append(f'splits {r}')
    if lock.get('zones') != json.loads(json.dumps(_jsonable(ZONES))):
        bad.append('zones')
    if (lock.get('kc_classes') or {}).get('definitions') != KC_CLASS_DEFS:
        bad.append('kc classes')
    if lock.get('classes') != CLASSES or lock.get('ladder') != {k: list(v) for k, v in LADDER.items()}:
        bad.append('classes or ladder')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None, check: bool = True) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change and the same bytes as the shared copy, its
    input files unchanged and the code's constants the lock's; PermissionError otherwise (ValueError for a changed
    file or constant)."""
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


# ---------------------------------------------------------------------------
# part F, the flies alone

SCALAR_STATS: Tuple[str, ...] = ('rate', 'co_response', 'none', 'one_to_three', 'four_or_more', 'level_who')


def criteria_of(reading: str) -> List[Tuple[str, float]]:
    """The criterion of record and the ladder: [(label, criterion)], 'record' first, then 'ladder_<c>'."""
    return [(RECORD, criterion_of(reading))] + [(f'ladder_{c:g}', float(c)) for c in ladder_of(reading)]


def table_stats(table: pd.DataFrame, criterion: float, edges, at_or_above: bool = False) -> dict:
    """One table's statistics at a criterion: its response rate, co-response, breadth shares (bins as 'bin_<label>',
    and none / one to three / four or more) and level on who responds (`at_or_above` for the model's own "two or more
    spikes")."""
    resp = responses(table, criterion, at_or_above)
    sh = breadth_shares(resp, edges)
    labs = bin_labels(edges)
    out = dict(rate=fly_rate(table, criterion, at_or_above), co_response=co_response(resp), level_who=level_who(resp),
               none=float(sh['none']), one_to_three=float(sh['one_to_three']),
               four_or_more=float(sh['four_or_more']))
    out.update({f'bin_{b}': float(sh[b]) for b in labs})
    return out


def _level_of(reading: str, fly: str) -> str:
    if reading != 'megamat/kc_soma':
        return ''
    return next((k for k, v in MEGAMAT_LEVELS.items() if fly in v), '')


def part_f_flies() -> pd.DataFrame:
    """Each exploring reading's flies at the criterion of record and along the ladder: one row per reading, criterion
    and fly (part_f_flies.csv)."""
    rows = []
    for reading in EXPLORING:
        od = reading_odors(reading)
        e = breadth_edges(len(od))
        tables = flies_of(reading)
        for lab, c in criteria_of(reading):
            for f, t in tables.items():
                rows.append(dict(key=_key('fly', reading, lab, f), reading=reading, criterion_label=lab, criterion=c,
                                 fly=f, level=_level_of(reading, f), n_units=int(t.shape[0]), n_odors=len(od),
                                 **table_stats(t, c, e)))
    return pd.DataFrame(rows)


def _summary_row(key: str, base: Mapping, stat: str, X: np.ndarray, names: Sequence[str]) -> dict:
    fs = fly_summary(X, names)
    row = dict(key=key, **base, statistic=stat, n_flies=fs['n_flies'], one_fly_unit=fs['one_fly_unit'],
               floor=fs['floor'], floor_lo=fs['floor_lo'], floor_hi=fs['floor_hi'], loo_mean_abs=fs['loo_mean_abs'],
               most_atypical_fly=fs['most_atypical_fly'], most_atypical=fs['most_atypical'],
               most_atypical_abs=fs['most_atypical_abs'])
    if np.ndim(fs['mean']) == 0:
        row.update(mean=fs['mean'], min=fs['min'], max=fs['max'],
                   most_atypical_distance=fs['most_atypical_distance'])
    else:
        row.update(mean=np.nan, min=np.nan, max=np.nan, most_atypical_distance=np.nan,
                   mean_vector=' '.join(f'{x:.6g}' for x in fs['mean']))
    return row


def part_f_summary(flies: pd.DataFrame) -> pd.DataFrame:
    """Per exploring reading, criterion and statistic, the flies' mean, range, one-fly unit, floor, each fly against
    the others and the most atypical fly (part_f_summary.csv); breadth's bins also as one vector ('breadth_bins')."""
    rows = []
    for (reading, lab), sub in flies.groupby(['reading', 'criterion_label'], sort=False):
        names = list(sub.fly)
        base = dict(reading=reading, criterion_label=lab, criterion=float(sub.criterion.iloc[0]),
                    n_odors=int(sub.n_odors.iloc[0]))
        bins = [c for c in sub.columns if c.startswith('bin_') and sub[c].notna().all()]
        for stat in list(SCALAR_STATS) + bins:
            rows.append(_summary_row(_key('summary', reading, lab, stat), base, stat, sub[stat].to_numpy(dtype=float),
                                     names))
        rows.append(_summary_row(_key('summary', reading, lab, 'breadth_bins'), base, 'breadth_bins',
                                 sub[bins].to_numpy(dtype=float), names))
    return pd.DataFrame(rows)


def part_f_levels(flies: pd.DataFrame) -> pd.DataFrame:
    """Megamat's four flies by response level (low, high): the mean of each statistic over the level's two flies at
    the criterion of record and along the ladder (part_f_megamat_levels.csv)."""
    rows = []
    sub = flies[flies.reading == 'megamat/kc_soma']
    for (lab, lev), x in sub.groupby(['criterion_label', 'level'], sort=False):
        for stat in SCALAR_STATS:
            rows.append(dict(key=_key('level', lab, lev, stat), reading='megamat/kc_soma', criterion_label=lab,
                             level=lev, flies=' '.join(x.fly), statistic=stat, mean=float(x[stat].mean()),
                             min=float(x[stat].min()), max=float(x[stat].max())))
    return pd.DataFrame(rows)


def _side_table(tables: Mapping[str, pd.DataFrame], crit: Mapping[str, float], odors: Sequence[str], edges) -> \
        pd.DataFrame:
    return pd.DataFrame({f: table_stats(t[list(odors)], crit[f], edges) for f, t in tables.items()}).T


def part_f_megamat_vs_control() -> pd.DataFrame:
    """Remy's four megamat flies against the control flies (apl16/on) on the 12 odors the panels share, at three
    criteria for the megamat flies ('record': their own, 5.9486; 'apl16_criterion': the control flies', E134's beside;
    'matched': each megamat fly at the control flies' mean rate on the 12 odors), the control flies at their own: each
    side's mean and one-fly unit, and each side's mean in the other side's one-fly units beside the other side's floor
    and most atypical fly (part_f_megamat_vs_control.csv)."""
    from data_prep import stage_population_data as D
    od = list(D.APL16_ODORS[:12])
    e = breadth_edges(len(od))
    ctrl = flies_of('apl16/on', od)
    mm = flies_of('megamat/kc_soma', od)
    c_ctrl, c_mm = criterion_of('apl16/on'), criterion_of('megamat/kc_soma')
    side_c = _side_table(ctrl, {f: c_ctrl for f in ctrl}, od, e)
    ctrl_rate = float(side_c['rate'].mean())
    opts = {'record': {f: c_mm for f in mm}, 'apl16_criterion': {f: c_ctrl for f in mm},
            'matched': {f: matched_criterion(t.to_numpy(), ctrl_rate) for f, t in mm.items()}}
    rows = []
    for opt, crit in opts.items():
        side_m = _side_table(mm, crit, od, e)
        sides = {'control': side_c, 'megamat': side_m}
        bins = [c for c in side_c.columns if c.startswith('bin_')]
        for stat in list(SCALAR_STATS) + ['breadth_bins']:
            cols = bins if stat == 'breadth_bins' else [stat]
            for ref, other in (('control', 'megamat'), ('megamat', 'control')):
                R_ = sides[ref][cols].to_numpy(dtype=float)
                O_ = sides[other][cols].to_numpy(dtype=float)
                fs = fly_summary(R_, list(sides[ref].index))
                om = P._nanmean_rows(O_)
                err = (vector_error(om, R_) if stat == 'breadth_bins'
                       else (float(om[0]) - float(fs['mean'])) / fs['one_fly_unit'])
                each = [vector_error(o, R_) if stat == 'breadth_bins'
                        else (float(o[0]) - float(fs['mean'])) / fs['one_fly_unit'] for o in O_]
                rows.append(dict(key=_key('mvc', opt, stat, ref, other), megamat_criterion=opt,
                                 megamat_criteria=' '.join(f'{crit[f]:.6g}' for f in mm), control_criterion=c_ctrl,
                                 control_rate_12=ctrl_rate, megamat_rate_12=float(side_m['rate'].mean()),
                                 statistic=stat, reference=ref, scored=other,
                                 reference_mean=(fs['mean'] if stat != 'breadth_bins' else np.nan),
                                 scored_mean=(float(om[0]) if stat != 'breadth_bins' else np.nan),
                                 scored_mean_error=err, scored_each_min=float(np.min(each)),
                                 scored_each_max=float(np.max(each)), reference_unit=fs['one_fly_unit'],
                                 reference_floor=fs['floor'], reference_most_atypical=fs['most_atypical_abs'],
                                 n_reference=fs['n_flies'], n_scored=len(O_), n_odors=len(od)))
    return pd.DataFrame(rows)


def part_f_apl_change() -> pd.DataFrame:
    """The flies' own change from APL on to APL off (the control flies against APL output blocked (TNT), 16 odors): at
    the criterion of record, along the ladder, and with each TNT fly at the control flies' mean rate ('matched'): each
    side's mean, the change (off minus on) with its 90 % interval over joint resamples of both sets (N_RESAMPLES, seed
    0), and the change in each side's one-fly units (part_f_apl_change.csv)."""
    od = reading_odors('apl16/on')
    e = breadth_edges(len(od))
    on, off = flies_of('apl16/on'), flies_of('apl16/off')
    rows = []
    labs = [(lab, c, c) for lab, c in criteria_of('apl16/on')]
    side_on_rec = _side_table(on, {f: criterion_of('apl16/on') for f in on}, od, e)
    rate_on = float(side_on_rec['rate'].mean())
    labs.append(('matched', criterion_of('apl16/on'), None))
    rng = np.random.default_rng(SEED)
    d_on = rng.integers(0, len(on), size=(N_RESAMPLES, len(on)))
    d_off = rng.integers(0, len(off), size=(N_RESAMPLES, len(off)))
    q = ((1 - CI) / 2, 1 - (1 - CI) / 2)
    for lab, c_on, c_off in labs:
        s_on = _side_table(on, {f: c_on for f in on}, od, e)
        crit_off = ({f: c_off for f in off} if c_off is not None
                    else {f: matched_criterion(t.to_numpy(), rate_on) for f, t in off.items()})
        s_off = _side_table(off, crit_off, od, e)
        bins = [c for c in s_on.columns if c.startswith('bin_')]
        for stat in list(SCALAR_STATS) + bins:
            a = s_on[stat].to_numpy(dtype=float)
            b = s_off[stat].to_numpy(dtype=float)
            ch = float(b.mean() - a.mean())
            boots = b[d_off].mean(axis=1) - a[d_on].mean(axis=1)
            u_on, u_off = one_fly_unit(a), one_fly_unit(b)
            rows.append(dict(key=_key('aplchange', lab, stat), criterion_label=lab, criterion_on=c_on,
                             criterion_off=(c_off if c_off is not None else np.nan),
                             criteria_off=' '.join(f'{crit_off[f]:.6g}' for f in off), statistic=stat,
                             on_mean=float(a.mean()), off_mean=float(b.mean()), change=ch,
                             change_lo=float(np.quantile(boots, q[0])), change_hi=float(np.quantile(boots, q[1])),
                             on_unit=u_on, off_unit=u_off, change_in_on_units=ch / u_on, change_in_off_units=ch / u_off,
                             on_rate=float(s_on['rate'].mean()), off_rate=float(s_off['rate'].mean()),
                             n_on=len(on), n_off=len(off), n_odors=len(od)))
    return pd.DataFrame(rows)


def part_f_headline(summary: pd.DataFrame) -> pd.DataFrame:
    """The headline: each exploring reading's flies' co-response at the criterion of record, with its range, one-fly
    unit, floor and most atypical fly, and the flies' response rate (part_f_headline.csv)."""
    rows = []
    for reading in EXPLORING:
        s = summary[(summary.reading == reading) & (summary.criterion_label == RECORD)].set_index('statistic')
        c = s.loc['co_response']
        rows.append(dict(key=_key('headline', reading), reading=reading, n_flies=int(c.n_flies),
                         n_odors=int(c.n_odors), criterion=float(c.criterion), rate_mean=float(s.loc['rate', 'mean']),
                         co_response_mean=float(c['mean']), co_response_min=float(c['min']),
                         co_response_max=float(c['max']), one_fly_unit=float(c.one_fly_unit),
                         floor=float(c.floor), floor_lo=float(c.floor_lo), floor_hi=float(c.floor_hi),
                         most_atypical_fly=c.most_atypical_fly, most_atypical=float(c.most_atypical),
                         most_atypical_distance=float(c.most_atypical_distance),
                         none_mean=float(s.loc['none', 'mean']), one_to_three_mean=float(s.loc['one_to_three', 'mean']),
                         four_or_more_mean=float(s.loc['four_or_more', 'mean'])))
    return pd.DataFrame(rows)


def part_f() -> dict:
    """Part F, the flies alone (no model): every exploring reading's flies' co-response, breadth and ladder with the
    floor, each fly against the others and the most atypical fly; megamat's four by level; megamat's four against the
    control flies on their 12 shared odors; the flies' own change from APL on to APL off. Writes part_f_flies.csv,
    part_f_summary.csv, part_f_megamat_levels.csv, part_f_megamat_vs_control.csv, part_f_apl_change.csv,
    part_f_headline.csv and provenance_part_f.json."""
    lock = require_lock()
    t0 = time.time()
    flies = part_f_flies()
    summary = part_f_summary(flies)
    levels = part_f_levels(flies)
    mvc = part_f_megamat_vs_control()
    apl = part_f_apl_change()
    head = part_f_headline(summary)
    outs = {}
    for name, df in (('part_f_flies.csv', flies), ('part_f_summary.csv', summary),
                     ('part_f_megamat_levels.csv', levels), ('part_f_megamat_vs_control.csv', mvc),
                     ('part_f_apl_change.csv', apl), ('part_f_headline.csv', head)):
        p = _write_csv(df, name)
        outs[name] = dict(rows=int(len(df)), sha256=_sha256_file(p))
    prov = dict(experiment=EXPERIMENT, part='f', script=SCRIPT, host=_host(), time=_now(),
                seconds=round(time.time() - t0, 1), commits=H.code_commits(), lock_sha256=lock['sha256'],
                readings=list(EXPLORING), n_resamples=N_RESAMPLES, seed=SEED, outputs=outs,
                note='the flies alone: no model is read; the confirming readings are not read')
    _write_json(results_dir() / 'provenance_part_f.json', prov)
    return dict(headline=head, provenance=prov)


# ---------------------------------------------------------------------------
# the hook other experiments call (viki's E161 score)

def coresponse_against_flies(values: pd.DataFrame, criterion: float, fly_values: Sequence[float]) -> dict:
    """A model table's co-response at a criterion against the flies' co-responses: 'value', 'error' (the model's
    value minus the flies' mean in one-fly units, signed), 'flies_max_error' (the most atypical fly's distance from the
    other flies' mean in the same units, so that a wiring is "above the flies'" where 'error' exceeds it), the flies'
    mean and one-fly unit, and the model's response rate."""
    v = co_response(responses(values, criterion))
    f = np.asarray(fly_values, dtype=float)
    unit = one_fly_unit(f)
    loo = P._loo_diffs(f[:, None])[:, 0]
    return dict(value=float(v), error=float((v - float(np.mean(f))) / unit),
                flies_max_error=float(np.max(np.abs(loo)) / unit), flies_mean=float(np.mean(f)), one_fly_unit=unit,
                rate=fly_rate(values, criterion), n_flies=int(len(f)))


def flies_coresponse(reading: str) -> Dict[str, float]:
    """Each fly's co-response at a reading at the criterion of record (cached; `flies_of`, so a confirming reading
    refuses before part C's addendum)."""
    k = ('flies_co', reading)
    if k not in _C:
        crit = criterion_of(reading)
        _C[k] = {f: co_response(responses(t, crit)) for f, t in flies_of(reading).items()}
    return dict(_C[k])


def run_coresponse(run, reading: str, wiring: str, calyx: Optional[str] = None,
                   claims: Optional[Path] = None) -> dict:
    """The hook for other experiments' scores (viki's E161): a saved run's co-response at a soma reading by the reading
    of record (`model_population`, the part-M path), with keys 'value', 'error' (in one-fly units as the lock defines
    it: the run's value minus the flies' mean over the root mean squared distance of one fly from the other flies'
    mean) and 'flies_max_error' (the most atypical fly's distance in the same units: the wiring is "above the flies'"
    where 'error' exceeds it), beside 'flies_mean', 'one_fly_unit', 'rate', 'n_flies', 'reading', 'wiring'. Refuses
    before the committed lock (`require_lock`). A confirming reading (validation2/i, validation2/j, cmix) stays closed
    after E160's addendum too: it opens for a caller only with `claims`, the path of that experiment's own committed
    claims, and the addendum open; at the control mixtures it then reads E137's reading of record (CMIX_OF_RECORD)."""
    if is_confirming(reading):
        from kcq import stage_readings as R
        if claims is None or not Path(claims).exists() or not R._committed(Path(claims)):
            raise PermissionError(f"{reading}: a confirming reading opens only with the caller's own committed claims")
        _guard(reading)
        if reading == 'cmix':
            reading = CMIX_OF_RECORD
    if 'lock_checked' not in _C:
        require_lock()
        _C['lock_checked'] = True
    pop = values_at(run, reading, wiring) if is_e137(reading) else model_population(run, reading, wiring, calyx=calyx)
    out = coresponse_against_flies(pop.values, criterion_of(reading), list(flies_coresponse(reading).values()))
    out.update(reading=reading, wiring=wiring)
    return out


# ---------------------------------------------------------------------------
# the rulings of 2026-12-03 13:28 (notes/E160_rulings.md), recorded before part M

RULINGS_COPY = H.HERE / 'experiments' / 'E160_rulings.json'
RULINGS_NAME = 'rulings.json'         # never lock_addendum.json, whose existence opens the confirming readings
RULINGS_NOTES: Tuple[str, ...] = ('notes/E160_rulings.md', 'notes/E160_rulings_edits.md')
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 13:12'
RULINGS: Dict[str, object] = dict(
    source=("notes/E160_rulings.md, 'Before part M: the lock's choices' (planned by " + RULINGS_PLANNER + ", with part "
            "F's values of the flies in view, before any model's co-response was read; ruled 2026-12-03 13:28) and its "
            "edits, notes/E160_rulings_edits.md (applied verbatim by viki), applied by disco's code subagent"),
    lock=('the lock is not revised and stands byte for byte (part F with it); where a ruling differs from a line of '
          "the lock (8, 10, 14) the ruling is of record and the lock's reading goes beside"),
    items={
        '1': "the one-fly unit: as locked (the root mean squared distance of one fly from the other flies' mean)",
        '2': "the flies' value: as locked (the mean of each fly's co-response; KCs never pooled over flies)",
        '3': "'above the flies'': as locked (the largest unsigned distance of one fly from the other flies' mean, in "
             "the statistic's own units)",
        '4': "matched response rates: as locked, made precise: paired (the model at each fly's response rate against "
             "that fly), every matched value saved with the rate attained beside the fly's; megamat's two levels "
             'beside, each against its own two flies, classing nothing; the mixtures held to part C',
        '5': 'the class of record: the family held at each panel\'s operating point carries the classes and the '
             'letters; the family as fitted and A1 beside; a class that differs between held and as fitted is a '
             'near-tie (rule 5)',
        '6': "six of eight: three of four, the same share rounded up for five to seven; a model read on fewer than four "
             'wirings gets values and no class',
        '7': "(d): of record the family held is above at megamat by the class and inside on raw counts; (d) also where "
             "the family is inside at megamat by the class itself (the write-up names the reading that failed); beside "
             "the class under E134's other soma readings ('affine_noise'; with APL off 'curve_noise_own'), a class that "
             "differs there a near-tie; under (d) part C is not read without a planner's word",
        '8': "(f), changed: 'differs' where the hemibrain's value lies further from the mean of the seven re-drawn "
             'wirings than the most atypical of the seven lies from the other six\'s mean; by the reading of record at '
             'megamat; matched rates and the other exploring readings beside; the bare range beside',
        '9': "(g): a calyx's class the strongest over its zone families (on a male calyx the module family one of "
             'them); over the five frame families alone beside; the real wiring\'s share and verdict against the '
             're-drawn wirings\' range beside; each zone family against permutations within KC type (200, seed 0) '
             "beside; a zone's pointer to a local APL is a lead",
        '10': "part W: the drive and the number of odors as locked, the number on raw counts beside; claws for half the "
              'drive as locked (among responding KCs), every other class also among responding KCs beside; the '
              "weight from APL changed: of record the weight before the breadth weighting (wnorm['wAPLKC'], summed "
              "over a KC's claws) in quartiles within a wiring, the breadth-weighted one beside; 'carries' counts a "
              "wiring only where its share also exceeds its permutations' 95th percentile",
        '11': "the zones as locked; zone_module is r0.1_s0, a KC's module the one holding the largest sum of "
              "n_synapses over its claws (ties: its largest claw's module, then the lower label); k0.1_s0 and "
              "r0.1_s1 to s4 beside as module_* columns; no ROI rule on the male CNS (atlas's part Z)",
        '12': 'the splits as locked (with APL off a half of the TNT recordings sets the noise and the reference, the '
              "curve on all control flies)",
        '13': "part R: rule 2 orders the settings by the absolute error (the setting's mean co-response over T minus "
              "the half's flies' mean, unsigned), the signed error beside; at megamat the 25 settings saved on all "
              'four T wirings, 27 at the other readings; where every setting lies on one side of both halves\' flies '
              "rule 2 reads only whether the halves' curves and noise order the settings alike",
        '14': "part O, changed: of record the response rate held (after each removal the criterion lowered on the "
              "changed table until its response rate is the table's own before the rule; a removed KC stays silent "
              'and a removed response out at every criterion); the stop at the first removal that brings the held '
              "co-response to the flies' mean or below (a set exhausted first read where it stops); zone, leading "
              'glomeruli, broad and random KCs silence the KC, the single-claw rule takes a KC\'s entries at which one '
              'claw carries half its positive drive, responding or not; sets and ranks fixed on the table before the '
              "rule, the lock's order; the additive rule held too, a KC whose largest value is not positive unchanged "
              'and counted, the g of the lowest co-response where none reaches the flies\' mean; "passes" on the held '
              "table, the rise of megamat's soma strength error the mean over the eight wirings against its SD (ddof "
              '1) over them before the rule, against all four flies; a guard: before any rule the eight tables\' '
              "strength errors return E134's saved values within 1e-9; beside the unheld reading (the lock's lines) "
              'and each stopped table at matched response rates',
    },
    misfits=[
        "A1 and E136's arms: megamat on T only; they class on three of four, with the family on T beside",
        "E149's picks at megamat: three on T only, two on S only; read where saved",
        "E134's other models: one wiring each, four without an APL16 soma table; values only",
        '(h): the bouton baseline\'s run is as fitted, so it is set against the family as fitted on the hemibrain '
        'wiring, by the reading of record and at matched response rates',
        "claw activity missing for E107's validation2 runs and E139's F arms on the APL16 input: listed, not read, "
        'no replay',
        "validation2's baseline flies: their 10 divisions, each once",
    ],
    held_to_part_c=[
        'the mixtures at matched response rates: part M records the response rates attained at the kiwi mixtures; '
        "how the control mixtures' class is read is ruled with the addendum, without reading them",
        "under (d) part C waits for a planner's word",
    ],
)
ZONE_CLASS_READ = True           # part W's zone class: read by `part_zone` (atlas, 2026-12-07, on disco's release), after part Z's tables


def rulings_contents() -> dict:
    """The rulings' record: RULINGS, the two notes' sha256 as they stood when it was written, the lock's sha256."""
    notes = {n: _sha256_file(H.shared_dir() / n) for n in RULINGS_NOTES}
    return json.loads(json.dumps(_jsonable(dict(
        experiment=EXPERIMENT, record="the planner's rulings before part M (not the lock's addendum)",
        planner=RULINGS_PLANNER, ruled='2026-12-03 13:28', rulings=RULINGS, notes_sha256=notes,
        lock_sha256=_sha256_file(LOCK_COPY), host=_host(), time=_now(), commits=H.code_commits()))))


def make_rulings_record() -> dict:
    """Writes the rulings' record, experiments/E160_rulings.json and results/E160_coresponders/rulings.json (the same
    bytes); refuses to rewrite one that differs in substance. Then commit the copy."""
    rec = rulings_contents()
    shared = results_dir() / RULINGS_NAME
    old_p = RULINGS_COPY if RULINGS_COPY.exists() else (shared if shared.exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if _strip(old) == _strip(rec):
            print(f'{old_p} exists with these contents: not rewritten', flush=True)
            return old
        raise RuntimeError(f'{old_p} exists and differs: the rulings record is not rewritten')
    txt = json.dumps(rec, indent=1) + '\n'
    RULINGS_COPY.write_text(txt)
    shared.write_text(txt)
    print(f'wrote {RULINGS_COPY} and {shared}; commit {RULINGS_COPY.name} before part M', flush=True)
    return rec


def require_rulings() -> dict:
    """The committed rulings' record (committed with no uncommitted change, the same bytes as the shared copy, its
    rulings the code's RULINGS), with its 'sha256'; PermissionError otherwise. Parts M onward refuse without it."""
    from kcq import stage_readings as R
    if not RULINGS_COPY.exists():
        raise PermissionError(f'{RULINGS_COPY.name}: no rulings record yet (--part rulings, then commit it)')
    if not R._committed(RULINGS_COPY):
        raise PermissionError(f'{RULINGS_COPY.name} is not committed (or has uncommitted changes)')
    shared = results_dir() / RULINGS_NAME
    if not shared.exists() or shared.read_bytes() != RULINGS_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {RULINGS_COPY.name}')
    rec = json.loads(RULINGS_COPY.read_text())
    if rec.get('rulings') != json.loads(json.dumps(_jsonable(RULINGS))):
        raise ValueError("the code's RULINGS differ from the committed record")
    rec['sha256'] = _sha256_file(RULINGS_COPY)
    return rec


def _require_all() -> Tuple[dict, dict]:
    """The lock and the rulings' record, both required (parts M onward)."""
    lock = require_lock()
    rul = require_rulings()
    lock['rulings_sha256'] = rul['sha256']
    return lock, rul


def _provenance(part: str, lock: Mapping, rul: Mapping, t0: float, outputs: Mapping, **extra) -> dict:
    prov = dict(experiment=EXPERIMENT, part=part, script=SCRIPT, host=_host(), time=_now(),
                seconds=round(time.time() - t0, 1), commits=H.code_commits(), lock_sha256=lock['sha256'],
                rulings_sha256=rul['sha256'], outputs=dict(outputs), **extra)
    _write_json(results_dir() / f'provenance_part_{part}.json', prov)
    return prov


def _write_outputs(tables: Mapping[str, pd.DataFrame]) -> Dict[str, dict]:
    outs = {}
    for name, df in tables.items():
        p = _write_csv(df, name)
        outs[name] = dict(rows=int(len(df)), sha256=_sha256_file(p))
    return outs


# ---------------------------------------------------------------------------
# the flies' side of every reading, once

def fly_side(reading: str) -> dict:
    """The flies at a reading (cached): per fly its statistics at the criterion of record and along the ladder
    (`table_stats`), their co-responses, mean, one-fly unit and the most atypical fly's distance."""
    k = ('fly_side', reading)
    if k not in _C:
        od = reading_odors(reading)
        e = breadth_edges(len(od))
        tabs = flies_of(reading)
        crits = criteria_of(reading)
        stats = {lab: pd.DataFrame({f: table_stats(t, c, e) for f, t in tabs.items()}).T for lab, c in crits}
        co = stats[RECORD]['co_response'].to_numpy(dtype=float)
        loo = P._loo_diffs(co[:, None])[:, 0]
        lev = stats[RECORD]['level_who'].to_numpy(dtype=float)
        _C[k] = dict(names=list(tabs), tables=tabs, stats=stats, crits=dict(crits), co=co, mean=float(co.mean()),
                     unit=one_fly_unit(co), atyp=float(np.max(np.abs(loo))), edges=e, odors=od,
                     levels={f: _level_of(reading, f) for f in tabs}, level_mean=float(lev.mean()),
                     level_atyp=float(np.max(np.abs(P._loo_diffs(lev[:, None])[:, 0]))))
    return _C[k]


def lowest_ladder(reading: str) -> str:
    return f'ladder_{min(ladder_of(reading)):g}'


# ---------------------------------------------------------------------------
# part M, the models against the flies

INPUT_READINGS: Dict[str, Tuple[str, ...]] = {'megamat': ('megamat/kc_soma',), 'apl16': ('apl16/on', 'apl16/off'),
                                              'validation2': ('validation2/k',), 'mixtures': ('kmix',)}
BESIDE_SOMA_READINGS: Dict[str, Tuple[str, ...]] = {'megamat/kc_soma': ('affine_noise',),
                                                    'apl16/off': ('curve_noise_own',)}
KMIX_GROUPS: Tuple[str, ...] = ('family_fitted', 'saved')     # the kiwi mixtures read beside, attained rates only
FAMILY_HELD = ('saved', 'family')
FAMILY_FITTED = ('family_fitted', 'family_fitted')
A1 = ('saved', 'E136:A1')
MODEL_SPIKES = 2.0


def model_stats(values: pd.DataFrame, reading: str, reading_name: str) -> Tuple[dict, List[dict]]:
    """One model table at one reading: its statistics at the criterion (the flies' of record; two or more spikes under
    the second reading) with its error in one-fly units, along the ladder, and at each fly's response rate (paired:
    the matched criterion, the rate attained, the model's co-response and breadth there, the fly's, the difference),
    with the matched value (the mean over the flies) and its error, and per megamat level beside."""
    fs = fly_side(reading)
    e = fs['edges']
    raw = reading_name == SECOND_READING
    crit = MODEL_SPIKES if raw else fs['crits'][RECORD]
    st = table_stats(values, crit, e, at_or_above=raw)
    row = dict(reading_name=reading_name, criterion=crit, n_kcs=int(values.shape[0]), **st,
               error=float((st['co_response'] - fs['mean']) / fs['unit']), flies_mean=fs['mean'],
               flies_unit=fs['unit'], flies_atyp=fs['atyp'])
    matched = []
    if raw:
        return row, matched
    for lab, c in list(fs['crits'].items())[1:]:
        r = responses(values, c)
        row[f'co_{lab}'] = co_response(r)
        row[f'rate_{lab}'] = fly_rate(values, c)
    fst = fs['stats'][RECORD]
    for f in fs['names']:
        rate_f = float(fst.loc[f, 'rate'])
        cm = matched_criterion(values.to_numpy(), rate_f)
        sm = table_stats(values, cm, e)
        matched.append(dict(fly=f, level=fs['levels'][f], fly_rate=rate_f, matched_criterion=cm,
                            attained_rate=sm['rate'], model_co=sm['co_response'], fly_co=float(fst.loc[f, 'co_response']),
                            paired_diff=sm['co_response'] - float(fst.loc[f, 'co_response']),
                            model_none=sm['none'], fly_none=float(fst.loc[f, 'none']),
                            model_one_to_three=sm['one_to_three'], fly_one_to_three=float(fst.loc[f, 'one_to_three']),
                            model_four_or_more=sm['four_or_more'], fly_four_or_more=float(fst.loc[f, 'four_or_more'])))
    mv = float(np.mean([m['model_co'] for m in matched]))
    row.update(matched_value=mv, matched_error=float((mv - fs['mean']) / fs['unit']),
               matched_attained_minus_fly=float(np.mean([m['attained_rate'] - m['fly_rate'] for m in matched])),
               matched_none=float(np.mean([m['model_none'] for m in matched])),
               matched_one_to_three=float(np.mean([m['model_one_to_three'] for m in matched])),
               matched_four_or_more=float(np.mean([m['model_four_or_more'] for m in matched])))
    if reading == 'megamat/kc_soma':
        for lev, fl in MEGAMAT_LEVELS.items():
            ms = [m for m in matched if m['fly'] in fl]
            row[f'matched_{lev}_model'] = float(np.mean([m['model_co'] for m in ms]))
            row[f'matched_{lev}_flies'] = float(np.mean([m['fly_co'] for m in ms]))
            row[f'matched_{lev}_diff'] = row[f'matched_{lev}_model'] - row[f'matched_{lev}_flies']
    return row, matched


def _calyx_of(group: str, name: str) -> Optional[str]:
    return name.split(':', 1)[0] if group in ('male', 'male_beside') else None


def inventory_table() -> pd.DataFrame:
    """inventory.csv as read (booleans parsed)."""
    inv = pd.read_csv(results_dir() / 'inventory.csv', keep_default_na=False)
    for c in ('saved', 'has_spike_counts', 'has_claw_win'):
        inv[c] = inv[c].astype(str).str.lower().eq('true')
    return inv


def part_m_setting(group: str, name: str, rows: Sequence[Mapping]) -> Tuple[List[dict], List[dict]]:
    """One setting of part M (its inventory rows with a soma table): every saved run read at the exploring readings of
    its input (and the kiwi mixtures beside for the family and the saved settings), by the reading of record with the
    ladder and matched rates, the second reading, and E134's other soma readings beside."""
    vals, mats = [], []
    calyx = _calyx_of(group, name)
    by_input: Dict[str, List[Mapping]] = {}
    for r in rows:
        by_input.setdefault(r['input'], []).append(r)
    for inp, rs in by_input.items():
        readings = [x for x in INPUT_READINGS[inp] if x != 'kmix' or group in KMIX_GROUPS]
        if not readings:
            continue
        if group == 'model_flies':
            runs = {(r['wiring'], r['fly']): load_run(group, r['tag'], inp, r['wiring'], r['fly']) for r in rs}
        else:
            got = group_runs(group, name, inp, [r['wiring'] for r in rs])
            runs = {(w, ''): run for w, run in got.items()}
        for (w, fly), run in runs.items():
            if run is None:
                continue
            for reading in readings:
                names = [RECORD_READING] if reading == 'kmix' else [RECORD_READING, SECOND_READING]
                if group != 'model_flies':
                    names += list(BESIDE_SOMA_READINGS.get(reading, ()))
                for rn in names:
                    pop = read_reading(run, reading, w, rn, calyx)
                    row, matched = model_stats(pop.values, reading, rn)
                    base = dict(group=group, name=name, input=inp, reading=reading, wiring=w, fly=fly or '',
                                calyx=calyx or '', tag=getattr(run, 'tag', ''))
                    vals.append(dict(key=_key('m', group, name, reading, rn, w, fly), **base, **row))
                    for m in matched:
                        m = dict(m, flies_fly=m.pop('fly'))
                        mats.append(dict(key=_key('mm', group, name, reading, rn, w, fly, m['flies_fly']), **base,
                                         reading_name=rn, **m))
    return vals, mats


def _m_job(args) -> Tuple[List[dict], List[dict]]:
    group, name, rows = args
    return part_m_setting(group, name, rows)


def class_rows(values: pd.DataFrame) -> pd.DataFrame:
    """Per model (group, name, calyx), reading and soma reading: "above the flies'" by the reading's own criterion and
    at matched rates and both together, "sits in the strong responses" (the reading of record), the means over the
    wirings; "not classed" under four wirings; E147's model flies by their wirings' means over input flies."""
    rows = []
    v = values.copy()
    if (v.group == 'model_flies').any():
        mf = v[v.group == 'model_flies']
        num = [c for c in mf.columns if mf[c].dtype.kind in 'fi']
        agg = mf.groupby(['group', 'name', 'input', 'reading', 'reading_name', 'wiring'], as_index=False)[num].mean()
        v = pd.concat([v[v.group != 'model_flies'], agg.assign(fly='', calyx='')], ignore_index=True)
    for (g, n, cx, reading, rn), sub in v.groupby(['group', 'name', 'calyx', 'reading', 'reading_name'], sort=False):
        if reading == 'kmix':
            continue
        fs = fly_side(reading)
        rec = above_class(sub.co_response.to_numpy(), fs['co'])
        out = dict(key=_key('class', g, n, cx, reading, rn), group=g, name=n, calyx=cx, reading=reading,
                   reading_name=rn, n_wirings=rec['n_wirings'], wirings=' '.join(sub.wiring.astype(str)),
                   flies_mean=fs['mean'], flies_unit=fs['unit'], atypical_distance=fs['atyp'],
                   model_mean=float(sub.co_response.mean()), error_mean=float(sub.error.mean()),
                   error_min=float(sub.error.min()), error_max=float(sub.error.max()),
                   above_own=rec['cls'], n_above_own=rec['n_above'], need=rec['need'])
        if rn != SECOND_READING and 'matched_value' in sub:
            mat = above_class(sub.matched_value.to_numpy(), fs['co'])
            out.update(matched_mean=float(sub.matched_value.mean()), matched_error_mean=float(sub.matched_error.mean()),
                       above_matched=mat['cls'], n_above_matched=mat['n_above'])
            both = (NOT_CLASSED if NOT_CLASSED in (rec['cls'], mat['cls'])
                    else ('above' if rec['cls'] == mat['cls'] == 'above' else 'inside'))
            out['above'] = both
            low = lowest_ladder(reading)
            flies_low = float(fs['stats'][low]['co_response'].mean())
            sc = strong_class(out['model_mean'], fs['mean'], float(sub[f'co_{low}'].mean()), flies_low)
            out.update(strong=(sc['cls'] if rec['cls'] != NOT_CLASSED else NOT_CLASSED),
                       ratio_record=sc['ratio_record'], ratio_lowest=sc['ratio_lowest'], lowest=low,
                       model_mean_lowest=float(sub[f'co_{low}'].mean()), flies_mean_lowest=flies_low)
            for lev in MEGAMAT_LEVELS if reading == 'megamat/kc_soma' else ():
                out[f'matched_{lev}_diff_mean'] = float(sub[f'matched_{lev}_diff'].mean())
        else:
            out['above'] = rec['cls']
        rows.append(out)
    return pd.DataFrame(rows)


def hemibrain_yardstick(values: Mapping[str, float]) -> dict:
    """(f) as ruled: the hemibrain wiring 'differs' where its value lies further from the mean of the seven re-drawn
    wirings than the most atypical of the seven lies from the other six's mean; the bare range beside."""
    others = {w: float(v) for w, v in values.items() if w != REAL}
    x = np.array(list(others.values()))
    real = float(values[REAL])
    d_real = abs(real - float(x.mean()))
    atyp = float(np.max(np.abs(P._loo_diffs(x[:, None])[:, 0])))
    return dict(real=real, seven_mean=float(x.mean()), seven_min=float(x.min()), seven_max=float(x.max()),
                distance_real=d_real, atypical_of_seven=atyp, differs=bool(d_real > atyp),
                outside_range=bool(real < x.min() or real > x.max()), n_others=int(len(x)))


def part_m_outcomes(values: pd.DataFrame, classes: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame, dict]:
    """(d), (f) and (h) and the family's classes: the hemibrain table, the bouton baseline table and the record."""
    def cls_of(model, reading, rn=RECORD_READING):
        g, n = model
        x = classes[(classes.group == g) & (classes.name == n) & (classes.reading == reading) &
                    (classes.reading_name == rn) & (classes.calyx == '')]
        return x.iloc[0].to_dict() if len(x) else {}

    fam = {r: cls_of(FAMILY_HELD, r) for r in EXPLORING}
    fit = {r: cls_of(FAMILY_FITTED, r) for r in EXPLORING}
    a1 = {r: cls_of(A1, r) for r in EXPLORING}
    raw = cls_of(FAMILY_HELD, 'megamat/kc_soma', SECOND_READING)
    aff = cls_of(FAMILY_HELD, 'megamat/kc_soma', 'affine_noise')
    own = cls_of(FAMILY_HELD, 'apl16/off', 'curve_noise_own')
    mm = fam['megamat/kc_soma']
    failed = []
    if mm.get('above') != 'above':
        failed.append('the class of record at megamat (' + ', '.join(
            f"{k} {mm.get(k)}" for k in ('above_own', 'above_matched')) + ')')
    elif raw.get('above') != 'above':
        failed.append(f"the second reading at megamat (raw counts: {raw.get('above')})")
    d = dict(applies=bool(failed), failed=failed, record=mm.get('above'), record_own=mm.get('above_own'),
             record_matched=mm.get('above_matched'), raw=raw.get('above'), affine_noise=aff.get('above'),
             near_tie_affine=(aff.get('above') != mm.get('above')) if aff else None,
             apl16_off_curve_noise_own=own.get('above'),
             near_tie_own=(own.get('above') != fam['apl16/off'].get('above')) if own else None,
             note="under (d) part C is not read without a planner's word")
    near = {r: (fam[r].get('above') != fit[r].get('above')) if fam[r] and fit[r] else None for r in EXPLORING}
    # (f): the hemibrain against the seven re-drawn wirings
    hrows = []
    for model in (FAMILY_HELD, FAMILY_FITTED):
        for reading in EXPLORING:
            sub = values[(values.group == model[0]) & (values.name == model[1]) & (values.reading == reading) &
                         (values.reading_name == RECORD_READING)].set_index('wiring')
            if REAL not in sub.index or len(sub) < 8:
                continue
            for col, lab in (('co_response', 'record'), ('matched_value', 'matched')):
                y = hemibrain_yardstick(sub[col].to_dict())
                hrows.append(dict(key=_key('f', model[1], reading, lab), model=model[1], reading=reading,
                                  value=lab, of_record=bool(model == FAMILY_HELD and reading == 'megamat/kc_soma'
                                                            and lab == 'record'), **y))
    htab = pd.DataFrame(hrows)
    f_rec = htab[htab.of_record].iloc[0].to_dict() if len(htab) and htab.of_record.any() else {}
    # (h): the bouton baseline against the family as fitted on the hemibrain wiring
    brows = []
    for reading in ('megamat/kc_soma', 'validation2/k'):
        bb = values[(values.group == 'beside_models') & (values.name == 'bouton_baseline') &
                    (values.reading == reading) & (values.reading_name == RECORD_READING)]
        ff = values[(values.group == FAMILY_FITTED[0]) & (values.name == FAMILY_FITTED[1]) &
                    (values.reading == reading) & (values.reading_name == RECORD_READING) & (values.wiring == REAL)]
        if bb.empty or ff.empty:
            continue
        fs = fly_side(reading)
        for col, lab in (('co_response', 'record'), ('matched_value', 'matched')):
            b, f_ = float(bb[col].iloc[0]), float(ff[col].iloc[0])
            ex_b, ex_f = b - fs['mean'], f_ - fs['mean']
            brows.append(dict(key=_key('h', reading, lab), reading=reading, value=lab, bouton_baseline=b,
                              family_fitted_real=f_, flies_mean=fs['mean'], excess_bouton=ex_b, excess_family=ex_f,
                              share_removed=float((ex_b - ex_f) / ex_b) if ex_b != 0 else float('nan'),
                              bouton_error=ex_b / fs['unit'], family_error=ex_f / fs['unit']))
    btab = pd.DataFrame(brows)
    rec = dict(family_held=fam, family_fitted=fit, a1=a1, near_tie_held_vs_fitted=near, d=d, f=f_rec,
               h=btab.to_dict(orient='records'))
    return htab, btab, rec


def path_identities(log=print) -> dict:
    """The identities through part M's single-panel read (`read_reading`): E134's breadth errors and E154's levels
    again, in memory (identities.csv is not rewritten); RuntimeError if one fails."""
    b, lv = identity_breadth(log), identity_levels(log)
    out = dict(e134_breadth=dict(n=int(len(b)), passed=bool(b.passed.all()), max_abs_diff=float(b.abs_diff.max())),
               e154_level=dict(n=int(len(lv)), passed=bool(lv.passed.all()), max_abs_diff=float(lv.abs_diff.max())))
    if not (out['e134_breadth']['passed'] and out['e154_level']['passed']):
        raise RuntimeError(f"an identity fails through part M's path: {out}")
    return out


def part_m(jobs: int = 1, log=print) -> dict:
    """Part M: every saved setting with a soma table at the exploring readings (the inventory's runs), by the reading
    of record with the ladder and paired matched rates, the second reading and E134's other soma readings beside; the
    classes per model and reading; (d), (f) and (h). Never the confirming readings."""
    lock, rul = _require_all()
    t0 = time.time()
    ident = path_identities(log)
    inv = inventory_table()
    inv = inv[inv.has_spike_counts]
    jobs_list = [(g, n, sub.to_dict(orient='records')) for (g, n), sub in inv.groupby(['group', 'name'], sort=False)]
    vals, mats = [], []
    if jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=int(jobs)) as ex:
            for (g, n, _), (v, m) in zip(jobs_list, ex.map(_m_job, jobs_list)):
                vals += v
                mats += m
                log(f'part M {g} {n}: {time.time() - t0:.0f} s')
    else:
        for j in jobs_list:
            v, m = _m_job(j)
            vals += v
            mats += m
            log(f'part M {j[0]} {j[1]}: {time.time() - t0:.0f} s')
    values = pd.DataFrame(vals)
    matched = pd.DataFrame(mats)
    classes = class_rows(values)
    htab, btab, rec = part_m_outcomes(values, classes)
    mf = values[values.group == 'model_flies']
    mfs = (mf[mf.reading_name == RECORD_READING].groupby(['name', 'input', 'reading'], as_index=False)
           .agg(n=('co_response', 'size'), co_mean=('co_response', 'mean'), co_min=('co_response', 'min'),
                co_max=('co_response', 'max'), error_mean=('error', 'mean'), matched_mean=('matched_value', 'mean'),
                matched_error_mean=('matched_error', 'mean'))) if len(mf) else pd.DataFrame()
    if len(mfs):
        mfs.insert(0, 'key', [_key('mf', a, b, c) for a, b, c in zip(mfs.name, mfs.input, mfs.reading)])
    kmix = values[values.reading == 'kmix']
    km = (kmix.groupby(['group', 'name'], as_index=False).agg(
        n=('co_response', 'size'), co_mean=('co_response', 'mean'),
        attained_minus_fly=('matched_attained_minus_fly', 'mean'))) if len(kmix) else pd.DataFrame()
    if len(km):
        km.insert(0, 'key', [_key('kmix', a, b) for a, b in zip(km.group, km.name)])
    outs = _write_outputs({'part_m_values.csv': values, 'part_m_matched.csv': matched, 'part_m_classes.csv': classes,
                           'part_m_hemibrain.csv': htab, 'part_m_bouton_baseline.csv': btab,
                           'part_m_model_flies.csv': mfs, 'part_m_kmix.csv': km})
    _write_json(results_dir() / 'part_m_outcomes.json', rec)
    prov = _provenance('m', lock, rul, t0, outs, path_identities=ident, n_settings=len(jobs_list),
                       readings=list(EXPLORING) + ['kmix (beside, attained rates)'],
                       note='never the confirming readings (validation2/i, validation2/j, cmix)')
    return dict(classes=classes, outcomes=rec, provenance=prov)


# ---------------------------------------------------------------------------
# part R, rule 2 for the statistic

def part_r_settings(reading: str, inv: Optional[pd.DataFrame] = None) -> List[str]:
    """The saved settings read at a reading for rule 2: E150's 27, those saved with a soma table on all four T wirings
    at the reading's input (25 at megamat)."""
    from experiments import E150_heldout_panels_calyx as E150
    inv = inventory_table() if inv is None else inv
    x = inv[(inv.group == 'saved') & (inv.input == INPUT_OF[reading]) & inv.has_spike_counts &
            inv.wiring.isin(T_WIRINGS)]
    have = x.groupby('name').wiring.nunique()
    return [n for n in E150.SETTINGS if have.get(n, 0) == len(T_WIRINGS)]


def _half_population(reading: str, names: Sequence[str]):
    """The recorded population of a half of a reading's flies (kcq.stage_readings' subset_flies), cached."""
    from kcq import stage_readings as R
    k = ('half', reading, tuple(names))
    if k not in _C:
        _C[k] = R.subset_flies(_population(reading), list(names))
    return _C[k]


def read_half(run, reading: str, wiring: str, curve_flies, cond_flies, curve=None):
    """A run's KC somata at a reading read with a half's flies (each half by its own flies: the half sets the curve,
    the noise and the criterion; with APL off the curve is set with APL on against `curve_flies`, all control flies),
    on the reading's condition only, as read_stage reads it: (values on the reading's odors, the curve)."""
    from kcq import stage_readings as R
    st, pan, cond = reading_key(reading)
    odors = list(dict(R.run_panels(run, st))[pan])
    rd = R.DEFAULT_READINGS[st]
    si = seed_index(wiring)
    U = R.sample_units(run, st, cond, odors, rd, si)
    if curve is None:
        U_on = U if cond == 'on' else R.sample_units(run, st, 'on', odors, rd, si)
        curve = R.set_curve(R.pooled_values([U_on]), curve_flies, odors, rd, si)
    pop, _, _ = R.finish_population(U, st, cond, rd, curve, cond_flies, odors, si, f'{run.model}/{run.wiring}')
    return pop.values[reading_odors(reading)], curve


def _spearman(a: np.ndarray, b: np.ndarray) -> float:
    from scipy.stats import spearmanr
    ok = np.isfinite(a) & np.isfinite(b)
    return float(spearmanr(a[ok], b[ok]).correlation) if ok.sum() >= 3 else float('nan')


def part_r_reading(reading: str, n_splits: int = N_SPLITS, inv: Optional[pd.DataFrame] = None,
                   log=print) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Rule 2 at one reading: per split, Spearman's rho over the settings between the co-response's absolute error
    against one half of the flies and against the other (each half read by its own flies; the setting's value the mean
    over its T wirings, the error in the half's one-fly unit), with the signed error, breadth's error and the level's
    absolute error beside; (per split rows, per setting and half rows)."""
    fs = fly_side(reading)
    names = fs['names']
    splits = reading_splits(reading, n_splits)
    halves = sorted({h for sp in splits for h in sp})
    settings = part_r_settings(reading, inv)
    st, pan, cond = reading_key(reading)
    full_on = flies_map(reading)['on']
    labs = bin_labels(fs['edges'])
    fst = fs['stats'][RECORD]
    vals: Dict[Tuple[str, str, Tuple[int, ...]], dict] = {}
    checked = False
    t0 = time.time()
    for s in settings:
        runs = setting_runs(s, INPUT_OF[reading], T_WIRINGS)
        for w in T_WIRINGS:
            run = runs[w]
            if not checked:                              # the fast path is read_reading's, bitwise
                a, _ = read_half(run, reading, w, full_on, flies_map(reading)[cond] or full_on)
                b = read_reading(run, reading, w).values
                if not np.array_equal(a.to_numpy(), b.to_numpy(), equal_nan=True):
                    raise RuntimeError(f'part R: the half reading with all flies differs from the record at {reading}')
                checked = True
            curve_off = None
            for h in halves:
                hp = _half_population(reading, [names[i] for i in h])
                if cond == 'off':
                    v, curve_off = read_half(run, reading, w, full_on, hp, curve_off)
                else:
                    v, _ = read_half(run, reading, w, hp, hp)
                r = responses(v, fs['crits'][RECORD])
                sh = breadth_shares(r, fs['edges'])
                vals[(s, w, h)] = dict(co=co_response(r), level=level_who(r), bins=sh[labs].to_numpy(dtype=float))
        log(f'part R {reading} {s}: {time.time() - t0:.0f} s')
    rows, srows = [], []
    for i, (ha, hb) in enumerate(splits):
        errs = {}
        for side, h in (('a', ha), ('b', hb)):
            fl = [names[j] for j in h]
            fco = fst.loc[fl, 'co_response'].to_numpy(dtype=float)
            flev = fst.loc[fl, 'level_who'].to_numpy(dtype=float)
            fbins = fst.loc[fl, [f'bin_{x}' for x in labs]].to_numpy(dtype=float)
            u_co, u_lev = one_fly_unit(fco), one_fly_unit(flev)
            e = dict(abs=[], signed=[], breadth=[], level=[])
            for s in settings:
                co = float(np.mean([vals[(s, w, h)]['co'] for w in T_WIRINGS]))
                lev = float(np.mean([vals[(s, w, h)]['level'] for w in T_WIRINGS]))
                bins = np.mean([vals[(s, w, h)]['bins'] for w in T_WIRINGS], axis=0)
                sg = (co - float(fco.mean())) / u_co
                e['signed'].append(sg)
                e['abs'].append(abs(sg))
                e['breadth'].append(vector_error(bins, fbins))
                e['level'].append(abs(lev - float(flev.mean())) / u_lev)
                srows.append(dict(key=_key('rset', reading, i, side, s), reading=reading, split=i, side=side,
                                  half=' '.join(map(str, h)), setting=s, co_mean_T=co, flies_mean=float(fco.mean()),
                                  flies_unit=u_co, error=sg, abs_error=abs(sg), breadth_error=e['breadth'][-1],
                                  level_abs_error=e['level'][-1]))
            errs[side] = {k: np.array(v) for k, v in e.items()}
        a, b = errs['a'], errs['b']
        one_side = bool((np.all(a['signed'] > 0) and np.all(b['signed'] > 0)) or
                        (np.all(a['signed'] < 0) and np.all(b['signed'] < 0)))
        rows.append(dict(key=_key('rsplit', reading, i), reading=reading, split=i, half_a=' '.join(map(str, ha)),
                         half_b=' '.join(map(str, hb)), n_settings=len(settings),
                         rho_abs=_spearman(a['abs'], b['abs']), rho_signed=_spearman(a['signed'], b['signed']),
                         rho_breadth=_spearman(a['breadth'], b['breadth']), rho_level=_spearman(a['level'], b['level']),
                         all_one_side=one_side))
    return pd.DataFrame(rows), pd.DataFrame(srows)


def part_r(n_splits: int = N_SPLITS, log=print) -> dict:
    """Part R, rule 2 for the statistic (ruling 13): at each exploring reading the rho over the settings between the
    halves' absolute errors, per split; "usable" where the median is USABLE_MEDIAN or more at all four (the least split
    beside). `n_splits` N_SPLITS of record, N_SPLITS_BESIDE beside (files part_r_beside_*)."""
    lock, rul = _require_all()
    t0 = time.time()
    inv = inventory_table()
    sp, ss = [], []
    for reading in EXPLORING:
        a, b = part_r_reading(reading, n_splits, inv, log)
        sp.append(a)
        ss.append(b)
    splits = pd.concat(sp, ignore_index=True)
    sets = pd.concat(ss, ignore_index=True)
    summ = []
    for reading, x in splits.groupby('reading', sort=False):
        d = dict(key=_key('rsum', reading), reading=reading, n_splits=int(len(x)), n_settings=int(x.n_settings.iloc[0]))
        for c in ('rho_abs', 'rho_signed', 'rho_breadth', 'rho_level'):
            d[f'{c}_median'] = float(x[c].median())
            d[f'{c}_least'] = float(x[c].min())
        d['usable_here'] = bool(d['rho_abs_median'] >= USABLE_MEDIAN)
        d['all_one_side_splits'] = int(x.all_one_side.sum())
        summ.append(d)
    summary = pd.DataFrame(summ)
    usable = bool(summary.usable_here.all())
    pre = 'part_r' if n_splits == N_SPLITS else 'part_r_beside'
    outs = _write_outputs({f'{pre}_splits.csv': splits, f'{pre}_settings.csv': sets, f'{pre}_summary.csv': summary})
    rec = dict(usable=usable, n_splits=n_splits, rule=f'median rho of the absolute error >= {USABLE_MEDIAN} at the '
               'four exploring readings', per_reading=summary.to_dict(orient='records'))
    _write_json(results_dir() / f'{pre}_usable.json', rec)
    prov = _provenance('r' if n_splits == N_SPLITS else 'r_beside', lock, rul, t0, outs, n_splits=n_splits)
    return dict(summary=summary, usable=usable, provenance=prov)


# ---------------------------------------------------------------------------
# part W, what the model's co-responders are made of

W_MODELS: Tuple[Tuple[str, str], ...] = (FAMILY_HELD, A1)
W_READING = 'megamat/kc_soma'
W_CLASSES: Tuple[str, ...] = ('kc_type', 'n_claws', 'lead_glomerulus', 'claws_for_half_drive', 'apl_weight')
W_BESIDE_CLASSES: Tuple[str, ...] = ('apl_weight_breadth',)


def _quartiles(w: pd.Series) -> pd.Series:
    q = pd.qcut(w.rank(method='first'), APL_QUANTILES, labels=[f'q{i + 1}' for i in range(APL_QUANTILES)])
    return q.astype(object).where(w.notna())


def apl_weights(wiring: str) -> Tuple[pd.Series, pd.Series]:
    """The KCs' weights from APL on a wiring, by kc_id: of record the weight before the breadth weighting (the family's
    builder's wnorm['wAPLKC'], E83's `wiring_parts`, summed over a KC's claws), and the breadth-weighted weight beside
    (E83's build_simulator's wAPLKC: the same times the KC's breadth to the power BREADTH_K, summed). One run of the
    bouton base per wiring (its normalized weights; the breadth from the saved APL-off runs)."""
    k = ('apl', wiring)
    if k not in _C:
        from experiments import E10_joint_fit as J
        from experiments import E83_cross_wiring_fit as E83
        parts = E83.wiring_parts(wiring)
        wn = parts['wnorm']['wAPLKC']
        bw = J.breadth_weights(wn, parts['breadth'], E83.BREADTH_K)
        rec = wn.groupby(level='kc_id').sum()
        bes = bw.groupby(level='kc_id').sum()
        _C[k] = (rec, bes)
    return _C[k]


def input_of(reading: str) -> str:
    return INPUT_OF[base_panel(reading)]


def part_w_tables(reading: str = W_READING, models: Sequence[Tuple[str, str]] = W_MODELS,
                  log=print) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Part W's tables at a reading (megamat's of record; validation2's sets i and j for claim 4 and the control
    mixtures' values in part C, after the addendum): for each model on every wiring saved there, each class's share of
    the variance of a KC's number of odors over the reading's odors (by its reading of record; on raw counts beside),
    among all KCs and among the responding KCs, against 200 permutations (seed 0), its shares of the co-responses, and
    the verdicts over the wirings (ruling 10's guard). (variance, shares, verdicts)."""
    t0 = time.time()
    od = reading_odors(reading)
    rows, shares = [], []
    for g, n in models:
        runs = setting_runs(n, input_of(reading), WIRINGS) if g == 'saved' else group_runs(g, n, input_of(reading),
                                                                                         list(WIRINGS))
        for w, run in runs.items():
            pop = values_at(run, reading, w)
            raw = read_reading(run, base_panel(reading), w, SECOND_READING).values
            rec_w, bes_w = apl_weights(w)
            cl = kc_classes(run, od, pop.responds, apl_weights=rec_w)
            cl['apl_weight_breadth'] = _quartiles(bes_w.reindex(cl.index).astype(float))
            ids = np.asarray(raw.index.get_level_values('kc_id'))
            rawv = raw.reindex(columns=od).to_numpy(dtype=float)
            n_raw = pd.Series((rawv >= MODEL_SPIKES).sum(axis=1).astype(float), index=ids)
            cl['n_odors_raw'] = n_raw.reindex(cl.index)
            for cname in W_CLASSES + W_BESIDE_CLASSES:
                for count in ('record', 'raw'):
                    y = cl['n_odors'] if count == 'record' else cl['n_odors_raw']
                    for scope in ('all', 'responding'):
                        f = cl[cname] if scope == 'all' else cl[cname].where(cl['n_odors'] >= 1)
                        ve = variance_explained(f, y, N_PERMUTATIONS, SEED)
                        rows.append(dict(key=_key('w', reading, n, w, cname, count, scope), reading=reading, model=n,
                                         wiring=w, cls=cname, count=count, scope=scope,
                                         of_record=bool(cname in W_CLASSES and count == 'record' and scope == 'all'),
                                         **ve))
                sh = class_shares(cl[cname], cl['n_odors'])
                for r in sh.to_dict(orient='records'):
                    shares.append(dict(key=_key('wsh', reading, n, w, cname, r['value']), reading=reading, model=n,
                                       wiring=w, cls=cname, **r))
            log(f'part W {reading} {n} {w}: {time.time() - t0:.0f} s')
    ve = pd.DataFrame(rows)
    sh = pd.DataFrame(shares)
    ver = []
    for (m, c, count, scope), x in ve.groupby(['model', 'cls', 'count', 'scope'], sort=False):
        v = class_verdict(x.share.to_numpy(), x.perm_p95.to_numpy())
        ver.append(dict(key=_key('wv', reading, m, c, count, scope), reading=reading, model=m, cls=c, count=count,
                        scope=scope, of_record=bool(x.of_record.iloc[0]), share_mean=float(x.share.mean()),
                        share_min=float(x.share.min()), share_max=float(x.share.max()),
                        perm_p95_mean=float(x.perm_p95.mean()), verdict=v['cls'], n_carries=v['n_carries'],
                        n_above_perm=v['n_above_perm'], n_wirings=v['n_wirings'], need=v['need'],
                        wirings=' '.join(x.wiring)))
    return ve, sh, pd.DataFrame(ver)


def part_w(log=print) -> dict:
    """Part W (without the zone class; ZONE_CLASS_READ) at megamat's somata: `part_w_tables` for the family held and
    A1, written to part_w_variance.csv, part_w_shares.csv, part_w_verdicts.csv and part_w_record.json."""
    lock, rul = _require_all()
    t0 = time.time()
    ve, sh, verdicts = part_w_tables(W_READING, W_MODELS, log)
    outs = _write_outputs({'part_w_variance.csv': ve, 'part_w_shares.csv': sh, 'part_w_verdicts.csv': verdicts})
    fam = verdicts[(verdicts.model == FAMILY_HELD[1]) & verdicts.of_record]
    rec = dict(zone='not read: part Z waits for atlas (blocked on Tom); ZONE_CLASS_READ False',
               family_of_record={r['cls']: r['verdict'] for r in fam.to_dict(orient='records')},
               a_class_carries=bool((fam.verdict == 'carries').any()))
    _write_json(results_dir() / 'part_w_record.json', rec)
    prov = _provenance('w', lock, rul, t0, outs, models=[list(m) for m in W_MODELS], reading=W_READING,
                       zone_class_read=ZONE_CLASS_READ, n_permutations=N_PERMUTATIONS, seed=SEED)
    return dict(verdicts=verdicts, record=rec, provenance=prov)


# ---------------------------------------------------------------------------
# the zone read (atlas, 2026-12-07 10:13, on disco's release and Tom's word of about 09:40): part W's zone class, part O's
# zone rule and (g), as the lock and the rulings of 2026-12-03 13:28 (points 9, 11, 14) and 14:24 fix them; nothing added
# (planned by a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 09:38)

ZONE_CALYX_RUNS: Dict[str, Tuple[str, str, Optional[str]]] = {
    # calyx -> (group, name, E144's calyx letter): the family held on the hemibrain's eight wirings, E144's family on
    # each male calyx's four
    'hemibrain': (FAMILY_HELD[0], FAMILY_HELD[1], None),
    'malecns_left': ('male', 'L:family', 'L'),
    'malecns_right': ('male', 'R:family', 'R'),
}
ZONE_FRAME_FAMILIES: Tuple[str, ...] = tuple(f for f in ZONE_FAMILIES if f != 'zone_module')
ZONE_ORDER: Dict[str, int] = {'carries': 3, 'a handle': 2, 'none': 1, NOT_CLASSED: 0}
ZONE_CONFIRMING: Tuple[str, ...] = ('validation2/i', 'validation2/j')


def zone_table(calyx: str) -> pd.DataFrame:
    """Part Z's zones of a calyx (results/E160_coresponders/zones_<calyx>.parquet), indexed by kc_id: its zone_*
    columns (the families of the lock and ruling 11; on the male CNS zone_module as well)."""
    z = pd.read_parquet(results_dir() / f'zones_{calyx}.parquet')
    return z.set_index('kc_id')[[c for c in ZONE_FAMILIES if c in z.columns]]


def variance_explained_within(feature: pd.Series, n_odors: pd.Series, strata: pd.Series,
                              n_perm: int = N_PERMUTATIONS, seed: int = SEED) -> dict:
    """`variance_explained`'s share, against the class permuted among the KCs of each stratum (ruling 9's permutations
    within the KC type): the permutations' mean and 95th percentile."""
    df = pd.DataFrame({'f': feature, 'y': n_odors, 's': strata}).dropna()
    y = df['y'].to_numpy(dtype=float)
    codes, uniq = pd.factorize(df['f'].astype(str), sort=True)
    G = len(uniq)
    tot = float(np.sum((y - y.mean()) ** 2)) if len(y) else 0.0

    def ve(c: np.ndarray) -> float:
        if tot <= 0:
            return float('nan')
        n = np.bincount(c, minlength=G).astype(float)
        sm = np.bincount(c, weights=y, minlength=G)
        ok = n > 0
        return float(np.sum(sm[ok] ** 2 / n[ok]) - len(y) * y.mean() ** 2) / tot

    groups = [np.flatnonzero(df['s'].to_numpy() == g) for g in pd.unique(df['s'])]
    rng = np.random.default_rng(seed)
    perms = []
    for _ in range(int(n_perm)):
        c = codes.copy()
        for idx in groups:
            c[idx] = codes[idx][rng.permutation(len(idx))]
        perms.append(ve(c))
    perms = np.asarray(perms, dtype=float)
    return dict(share=ve(codes), within_perm_mean=float(np.mean(perms)) if len(perms) else float('nan'),
                within_perm_p95=float(np.percentile(perms, PERM_PERCENTILE)) if len(perms) else float('nan'))


def zone_frame(run, responds: pd.DataFrame, odors: Sequence[str], zones: pd.DataFrame) -> pd.DataFrame:
    """Per model KC (index kc_id): its type, its number of odors (`n_odors`, from `responds` on `odors`) and its zones
    (`zones`' columns by kc_id; a model KC keeps its kc_id's zones on every wiring, the lock's model_kcs)."""
    sc = run.conditions['on']['spike_counts']
    ids = np.asarray(sc.index.get_level_values('kc_id'))
    out = pd.DataFrame(index=pd.Index(ids, name='kc_id'))
    out['kc_type'] = np.asarray(sc.index.get_level_values('kc_type')).astype(str)
    resp = responds.copy()
    resp.index = pd.Index(np.asarray(resp.index.get_level_values('kc_id') if 'kc_id' in (resp.index.names or [])
                                     else resp.index), name='kc_id')
    out['n_odors'] = resp.reindex(index=out.index, columns=list(odors)).sum(axis=1, min_count=1)
    for c in zones.columns:
        out[c] = zones[c].reindex(out.index)
    return out


def zone_identity(log=print) -> pd.DataFrame:
    """The identity before the zone read: part W's five classes of record (the family held, megamat's somata, the
    reading of record, all KCs) recomputed on each wiring return part_w_variance.csv's shares exactly."""
    saved = pd.read_csv(results_dir() / 'part_w_variance.csv')
    saved = saved[(saved.model == FAMILY_HELD[1]) & saved.of_record.astype(bool)].set_index(['wiring', 'cls'])
    od = reading_odors(W_READING)
    runs = setting_runs(FAMILY_HELD[1], input_of(W_READING), WIRINGS)
    rows = []
    for w, run in runs.items():
        pop = values_at(run, W_READING, w)
        rec_w, _ = apl_weights(w)
        cl = kc_classes(run, od, pop.responds, apl_weights=rec_w)
        for cname in W_CLASSES:
            mine = variance_explained(cl[cname], cl['n_odors'], 0, SEED)['share']
            theirs = float(saved.loc[(w, cname), 'share'])
            rows.append(dict(key=_key('zid', w, cname), wiring=w, cls=cname, mine=mine, saved=theirs,
                             abs_diff=abs(mine - theirs), passed=bool(mine == theirs or abs(mine - theirs) <= 1e-12)))
        log(f'zone identity {w}: {time.time():.0f}')
    return pd.DataFrame(rows)


def _zone_rows(calyx: str, model: str, w: str, zf: pd.DataFrame, n_raw: pd.Series) -> List[dict]:
    rows = []
    for fam in [c for c in ZONE_FAMILIES if c in zf.columns]:
        for count in ('record', 'raw'):
            y = zf['n_odors'] if count == 'record' else n_raw.reindex(zf.index)
            for scope in ('all', 'responding'):
                f = zf[fam] if scope == 'all' else zf[fam].where(zf['n_odors'] >= 1)
                ve = variance_explained(f, y, N_PERMUTATIONS, SEED)
                vw = variance_explained_within(f, y, zf['kc_type'], N_PERMUTATIONS, SEED)
                rows.append(dict(key=_key('z', calyx, model, w, fam, count, scope), calyx=calyx, model=model,
                                 wiring=w, family=fam, count=count, scope=scope,
                                 of_record=bool(count == 'record' and scope == 'all'), **ve,
                                 within_perm_mean=vw['within_perm_mean'], within_perm_p95=vw['within_perm_p95']))
    return rows


def part_zone(log=print) -> dict:
    """The zone read: the identity first (`zone_identity`; RuntimeError where it fails), then part W's zone class (each
    zone family's share of the variance of a KC's number of odors at megamat's somata, the family held by the reading
    of record, against 200 permutations and, beside, 200 within the KC type; raw counts and the responding KCs beside;
    A1 beside on the hemibrain), (g) (a calyx's class the strongest over its zone families; the five frame families
    alone beside; a class of record that the within-type permutations do not support a near-tie, rule 5), the real
    wiring's share against the re-drawn ones' range, part O's zone rule (the responses of the KCs in the zone of any
    family whose share of the co-responses over its share of the KCs is largest, removed KC by KC with the rate held,
    as part O's rules) and, beside, a zone's share at the confirming readings from part_c_n_odors.parquet (part C not
    read again). Writes part_zone_identity.csv, part_zone_variance.csv, part_zone_shares.csv, part_zone_verdicts.csv,
    part_zone_o.csv, part_zone_o_summary.csv, part_zone_confirming.csv and part_zone_record.json."""
    from experiments import E134_population_baseline as B
    from experiments import E144_a1_malecns_calyces as E144
    lock, rul = _require_all()
    t0 = time.time()
    ident = zone_identity(log)
    if not ident.passed.all():
        _write_outputs({'part_zone_identity.csv': ident})
        raise RuntimeError(f"the zone read's identity fails: {ident[~ident.passed].key.tolist()[:5]}")
    od = reading_odors(W_READING)
    rows, shares = [], []
    for calyx, (g, n, cx) in ZONE_CALYX_RUNS.items():
        zones = zone_table(calyx)
        models = [(g, n)] + ([A1] if calyx == 'hemibrain' else [])
        for gg, nn in models:
            if gg == 'male':
                runs = {w: load_run('male', nn, 'megamat', w) for w in E144.WIRINGS_OF[cx]}
                runs = {w: r for w, r in runs.items() if r is not None}
            else:
                runs = setting_runs(nn, input_of(W_READING), WIRINGS)
            for w, run in runs.items():
                pop = values_at(run, W_READING, w, calyx=cx)
                raw = read_reading(run, base_panel(W_READING), w, SECOND_READING, cx).values
                ids = np.asarray(raw.index.get_level_values('kc_id'))
                n_raw = pd.Series((raw.reindex(columns=od).to_numpy(dtype=float) >= MODEL_SPIKES).sum(axis=1)
                                  .astype(float), index=ids)
                zf = zone_frame(run, pop.responds, od, zones)
                rows += _zone_rows(calyx, nn, w, zf, n_raw)
                for fam in [c for c in ZONE_FAMILIES if c in zf.columns]:
                    for r in class_shares(zf[fam], zf['n_odors']).to_dict(orient='records'):
                        shares.append(dict(key=_key('zsh', calyx, nn, w, fam, r['value']), calyx=calyx, model=nn,
                                           wiring=w, family=fam, **r))
                log(f'zone {calyx} {nn} {w}: {time.time() - t0:.0f} s')
    ve, sh = pd.DataFrame(rows), pd.DataFrame(shares)
    ver = []
    for (calyx, m, fam, count, scope), x in ve.groupby(['calyx', 'model', 'family', 'count', 'scope'], sort=False):
        v = class_verdict(x.share.to_numpy(), x.perm_p95.to_numpy())
        vw = class_verdict(x.share.to_numpy(), x.within_perm_p95.to_numpy())
        ver.append(dict(key=_key('zv', calyx, m, fam, count, scope), calyx=calyx, model=m, family=fam, count=count,
                        scope=scope, of_record=bool(x.of_record.iloc[0]), share_mean=float(x.share.mean()),
                        share_min=float(x.share.min()), share_max=float(x.share.max()),
                        perm_p95_mean=float(x.perm_p95.mean()), within_perm_p95_mean=float(x.within_perm_p95.mean()),
                        verdict=v['cls'], verdict_within_type=vw['cls'], n_carries=v['n_carries'],
                        n_above_perm=v['n_above_perm'], n_above_within=vw['n_above_perm'], n_wirings=v['n_wirings'],
                        need=v['need'], wirings=' '.join(x.wiring)))
    verdicts = pd.DataFrame(ver)
    g_rec = {}
    for calyx, (_, n, _) in ZONE_CALYX_RUNS.items():
        rec = verdicts[(verdicts.calyx == calyx) & (verdicts.model == n) & verdicts.of_record]
        if not len(rec):
            g_rec[calyx] = dict(cls=NOT_CLASSED, why='no run read')
            continue
        best = rec.loc[rec.verdict.map(ZONE_ORDER).idxmax()]
        frame = rec[rec.family.isin(ZONE_FRAME_FAMILIES)]
        fbest = frame.loc[frame.verdict.map(ZONE_ORDER).idxmax()] if len(frame) else None
        near = bool(ZONE_ORDER[best.verdict_within_type] < ZONE_ORDER[best.verdict])
        g_rec[calyx] = dict(cls=best.verdict, family=best.family, share_mean=best.share_mean,
                            within_type=best.verdict_within_type, near_tie_within_type=near,
                            by_family={r['family']: r['verdict'] for r in rec.to_dict('records')},
                            frame_only=None if fbest is None else dict(cls=fbest.verdict, family=fbest.family))
    # the real wiring against the re-drawn ones (the hemibrain's family held, of record)
    hb = ve[(ve.calyx == 'hemibrain') & (ve.model == FAMILY_HELD[1]) & ve.of_record]
    real_vs = {}
    for fam, x in hb.groupby('family'):
        real = x[x.wiring == REAL].share
        other = x[x.wiring != REAL].share
        real_vs[fam] = dict(real=float(real.iloc[0]) if len(real) else float('nan'),
                            redrawn_min=float(other.min()), redrawn_max=float(other.max()),
                            outside=bool(len(real) and (real.iloc[0] > other.max() or real.iloc[0] < other.min())))
    # part O's zone rule (the lock's bound: the zone of any family with the largest share of the co-responses over its
    # share of the KCs, on each wiring), as part O's rules, held and unheld
    fs = fly_side(W_READING)
    fp, _ = B.fly_side_read(_population(W_READING))
    ref = P.fly_reference(fp, od, B.breadth_edges(len(od)))
    zones_h = zone_table('hemibrain')
    runs = setting_runs(FAMILY_HELD[1], 'megamat', WIRINGS)
    orows = []
    for w in WIRINGS:
        run = runs[w]
        pop = model_population(run, W_READING, w)
        Vdf = pop.values
        V = Vdf.to_numpy(dtype=float)
        c0 = fs['crits'][RECORD]
        R0 = V > c0
        k0 = int(R0.sum())
        se0 = _strength_error(V, R0, Vdf, ref)
        ids = np.asarray(Vdf.index.get_level_values('kc_id'))
        k = pd.Series(R0.sum(axis=1).astype(float), index=ids)
        best = None
        for fam in zones_h.columns:
            zc = zones_h[fam].reindex(ids)
            shz = class_shares(pd.Series(zc.to_numpy(), index=ids), k)
            if not len(shz):
                continue
            top = shz.sort_values(['coresponses_over_kcs', 'value'], ascending=[False, True]).iloc[0]
            if best is None or top.coresponses_over_kcs > best[2]:
                best = (fam, top.value, float(top.coresponses_over_kcs))
        fam, val, ratio = best
        members = ids[(zones_h[fam].reindex(ids).astype(str) == str(val)).to_numpy()]
        rng = np.random.default_rng([SEED, seed_index(w)])
        order = list(rng.permutation(members))
        kc_pos = {kc: i for i, kc in enumerate(ids)}
        silence = {kc: (np.full(len(od), kc_pos[kc]), np.arange(len(od))) for kc in members}
        base = dict(wiring=w, k0=k0, rate0=float(R0.mean()), co0=co_response(R0.astype(float)), strength0=se0,
                    level0=level_who(R0.astype(float)), zone_family=fam, zone_value=str(val),
                    zone_coresponses_over_kcs=ratio, zone_kcs=int(len(members)))
        for held in (True, False):
            r = _run_removal(V, order, silence, k0, c0, fs, Vdf, ref, held)
            orows.append(dict(key=_key('oz', 'held' if held else 'unheld', w), rule='zone',
                              reading='held' if held else 'unheld', of_record=held, **base, **r))
        log(f'zone rule {w}: {time.time() - t0:.0f} s')
    otab = pd.DataFrame(orows)
    osaved = pd.read_csv(results_dir() / 'part_o_summary.csv')
    sd0 = float(osaved.strength_spread_sd.iloc[0])
    osum = []
    for rd_, x in otab.groupby('reading', sort=False):
        n_in = int((x.co_inside & x.level_inside).sum())
        rise = float((x.strength_error - x.strength0).mean())
        ctl = osaved[(osaved.rule == 'random') & (osaved.reading == rd_)]
        ctl_pass = bool(ctl.inside.iloc[0] and ctl.strength_ok.iloc[0]) if len(ctl) else False
        inside, ok = n_in >= need_of(len(x)), rise <= sd0
        osum.append(dict(key=_key('ozsum', rd_), rule='zone', reading=rd_, n_wirings=int(len(x)),
                         n_reached=int(x.reached.sum()), n_inside_co_and_level=n_in, need=need_of(len(x)),
                         inside=inside, strength_rise_mean=rise, strength_spread_sd=sd0, strength_ok=ok,
                         co_mean=float(x.co_response.mean()), level_mean=float(x.level_who.mean()),
                         flies_co_mean=fs['mean'], kcs_removed_mean=float(x.n_kcs_removed.mean()),
                         random_control_passes=ctl_pass, passes=bool(inside and ok and not ctl_pass)))
    osummary = pd.DataFrame(osum)
    # beside: a zone's share at the confirming readings (part C's saved numbers of odors per KC; part C not read again)
    cn = pd.read_parquet(results_dir() / 'part_c_n_odors.parquet')
    crow = []
    for (m, reading, w), x in cn.groupby(['model', 'reading', 'wiring'], sort=False):
        if m != FAMILY_HELD[1]:
            continue
        y = pd.Series(x['n_odors'].to_numpy(dtype=float), index=x['kc_id'].to_numpy())
        for fam in zones_h.columns:
            f = zones_h[fam].reindex(y.index)
            ve_ = variance_explained(f, y, N_PERMUTATIONS, SEED)
            crow.append(dict(key=_key('zc', reading, w, fam), model=m, reading=reading, wiring=w, family=fam, **ve_))
    conf = pd.DataFrame(crow)
    cver = []
    for (reading, fam), x in conf.groupby(['reading', 'family'], sort=False):
        v = class_verdict(x.share.to_numpy(), x.perm_p95.to_numpy())
        cver.append(dict(key=_key('zcv', reading, fam), reading=reading, family=fam, share_mean=float(x.share.mean()),
                         perm_p95_mean=float(x.perm_p95.mean()), verdict=v['cls'], n_wirings=v['n_wirings']))
    outs = _write_outputs({'part_zone_identity.csv': ident, 'part_zone_variance.csv': ve, 'part_zone_shares.csv': sh,
                           'part_zone_verdicts.csv': verdicts, 'part_zone_o.csv': otab,
                           'part_zone_o_summary.csv': osummary, 'part_zone_confirming.csv': conf,
                           'part_zone_confirming_verdicts.csv': pd.DataFrame(cver)})
    rec = dict(g=g_rec, real_vs_redrawn=real_vs,
               part_o_zone=dict(passes=bool(osummary[osummary.reading == 'held'].passes.iloc[0]),
                                record=osummary[osummary.reading == 'held'].iloc[0].to_dict()),
               confirming={f"{r['reading']}|{r['family']}": r['verdict'] for r in cver},
               identity=dict(passed=bool(ident.passed.all()), max_abs_diff=float(ident.abs_diff.max()),
                             n=int(len(ident))),
               planned_by='a Fable subagent, claude-fable-5-2, spawned from atlas 2026-12-07 09:38',
               taken_over='atlas, 2026-12-07 10:13, on disco\'s release (10:12)')
    _write_json(results_dir() / 'part_zone_record.json', rec)
    prov = _provenance('zone', lock, rul, t0, outs, n_permutations=N_PERMUTATIONS, seed=SEED,
                       calyces=list(ZONE_CALYX_RUNS), zone_families=list(ZONE_FAMILIES))
    return dict(record=rec, verdicts=verdicts, o_summary=osummary, provenance=prov)


# ---------------------------------------------------------------------------
# part O, the bound

O_RULES: Tuple[str, ...] = ('lead_glomeruli', 'single_claw', 'broad', 'random')
O_RULES_NOT_READ: Dict[str, str] = {'zone': 'part Z waits (atlas, blocked on Tom)'}
ADDITIVE_G: Tuple[float, ...] = tuple(float(g) for g in np.arange(0.0, 2.0001, 0.25))
SENTINEL = -1e300


def held_criterion(V: np.ndarray, mask: np.ndarray, k0: int) -> Tuple[float, np.ndarray]:
    """The criterion at which the table `V` (removed entries `mask` never responding) has `k0` responses, the nearest
    count attainable (`matched_criterion` on the table with the removed entries at SENTINEL), and its responses."""
    Vm = np.where(mask, SENTINEL, V)
    c = matched_criterion(Vm, k0 / Vm.size)
    return c, (Vm > c)


def claws_for_half_table(run, odors: Sequence[str]) -> pd.DataFrame:
    """Per KC (kc_id) and odor, the fewest of the KC's claws whose positive drive sums to half its summed positive
    claw drive at that odor (NaN without positive drive; every entry, responding or not, ruling 14)."""
    from kcq import stage_readings as R
    X = R.stage_changes(run, 'kc_claw', 'on', list(odors))
    D = np.clip(X.to_numpy(dtype=float), 0.0, None)
    kc_of = np.asarray(run.meta['kc_of_claw'])
    out = {}
    for kc, idx in pd.Series(np.arange(len(kc_of))).groupby(kc_of).apply(list).items():
        out[kc] = [_claws_for_half(D[idx, j]) for j in range(len(odors))]
    return pd.DataFrame.from_dict(out, orient='index', columns=list(odors)).rename_axis('kc_id')


def _strength_error(V: np.ndarray, R_: np.ndarray, template: pd.DataFrame, ref) -> float:
    pop = P.Population(pd.DataFrame(V, index=template.index, columns=template.columns),
                       pd.DataFrame(R_.astype(float), index=template.index, columns=template.columns), graded=True)
    return float(P.score(pop, ref).views['strength'])


def _o_table_stats(V: np.ndarray, R_: np.ndarray, crit: float, template, ref, fs) -> dict:
    co = co_response(R_.astype(float))
    lev = level_who(R_.astype(float))
    return dict(co_response=co, level_who=lev, rate=float(R_.mean()), criterion=float(crit),
                strength_error=_strength_error(V, R_, template, ref),
                co_inside=bool(abs(co - fs['mean']) <= fs['atyp']),
                level_inside=bool(abs(lev - fs['level_mean']) <= fs['level_atyp']))


def _o_matched(V: np.ndarray, mask: np.ndarray, fs) -> float:
    """Beside: the stopped table at each fly's response rate (removed entries never respond): the mean co-response."""
    Vm = np.where(mask, SENTINEL, V)
    out = []
    for f in fs['names']:
        c = matched_criterion(Vm, float(fs['stats'][RECORD].loc[f, 'rate']))
        out.append(co_response((Vm > c).astype(float)))
    return float(np.mean(out))


def _run_removal(V, order, entries, k0, c0, fs, template, ref, held: bool) -> dict:
    """Removes the rule's entries KC by KC in `order` until the table's co-response is at or below the flies' mean
    (held: the criterion lowered to keep `k0` responses, removed entries at the held criterion; unheld: the criterion
    of record, removed entries at it), and reads the stopped table; beside, the lowest co-response along the way and
    after how many KCs (a set exhausted first is read where it stops, ruling 14)."""
    mask = np.zeros(V.shape, dtype=bool)
    reached, n_kcs = False, 0
    c, R_ = (c0, V > c0)
    low = (float('inf'), 0)
    for i, kc in enumerate(order):
        mask[entries[kc]] = True
        if held:
            c, R_ = held_criterion(V, mask, k0)
        else:
            c, R_ = c0, (V > c0) & ~mask
        n_kcs = i + 1
        co = co_response(R_.astype(float))
        if np.isfinite(co) and co < low[0]:
            low = (co, n_kcs)
        if co <= fs['mean']:
            reached = True
            break
    Vs = np.where(mask, c, V)
    out = dict(reached=reached, exhausted=not reached, n_kcs_removed=n_kcs, n_entries_removed=int(mask.sum()),
               n_candidates=int(len(order)), co_min_path=low[0], n_kcs_at_min=low[1],
               **_o_table_stats(Vs, R_, c, template, ref, fs))
    out['matched_co'] = _o_matched(V, mask, fs)
    return out


def _additive(V: np.ndarray, k0: int, c0: float, fs, template, ref, held: bool) -> dict:
    """The additive rule: each KC's values divided by (its largest value over the median of the KCs' largest values)
    to the power g; a KC whose largest value is not positive is left unchanged (counted); the smallest g of ADDITIVE_G
    that brings the co-response to the flies' mean (else the g of the lowest), held or at the criterion of record."""
    mx = V.max(axis=1)
    med = float(np.median(mx))
    pos = mx > 0
    best = None
    for g in ADDITIVE_G:
        sc = np.ones_like(mx)
        if med > 0:
            sc[pos] = (mx[pos] / med) ** g
        Vg = V / sc[:, None]
        c, R_ = held_criterion(Vg, np.zeros(V.shape, dtype=bool), k0) if held else (c0, Vg > c0)
        co = co_response(R_.astype(float))
        if best is None or co < best[1]:
            best = (g, co, Vg, c, R_)
        if co <= fs['mean']:
            best = (g, co, Vg, c, R_)
            break
    g, co, Vg, c, R_ = best
    out = dict(reached=bool(co <= fs['mean']), exhausted=False, g=g, n_kcs_unchanged=int((~pos).sum()),
               median_largest=med, **_o_table_stats(Vg, R_, c, template, ref, fs))
    out['matched_co'] = _o_matched(Vg, np.zeros(V.shape, dtype=bool), fs)
    return out


def part_o(log=print) -> dict:
    """Part O, the bound (ruling 14): on the family held's eight megamat soma tables (reading of record, APL on), each
    rule's responses removed KC by KC with the response rate held until megamat's co-response is the flies' mean, every
    view read again; the lock's unheld reading and each stopped table at matched rates beside; the guard (the eight
    tables' strength errors are E134's within 1e-9); "passes" per rule, the random control beside."""
    from experiments import E134_population_baseline as B
    lock, rul = _require_all()
    t0 = time.time()
    fs = fly_side(W_READING)
    od = reading_odors(W_READING)
    fp, _ = B.fly_side_read(_population(W_READING))
    ref = P.fly_reference(fp, od, B.breadth_edges(len(od)))
    saved = pd.read_csv(H.shared_dir() / 'results' / E134_RESULTS / 'score_scores.csv')
    saved = saved[(saved.group == 'megamat_held') & (saved.stage == 'kc_soma') & (saved.reading == 'curve_noise') &
                  (saved.model == 'C2')].set_index('wiring')
    runs = setting_runs(FAMILY_HELD[1], 'megamat', WIRINGS)
    rows, guard = [], []
    for w in WIRINGS:
        run = runs[w]
        pop = model_population(run, W_READING, w)
        Vdf = pop.values
        V = Vdf.to_numpy(dtype=float)
        c0 = fs['crits'][RECORD]
        R0 = V > c0
        k0 = int(R0.sum())
        se0 = _strength_error(V, R0, Vdf, ref)
        theirs = float(saved.loc[w, 'view_strength'])
        guard.append(dict(key=_key('oguard', w), wiring=w, mine=se0, saved=theirs, abs_diff=abs(se0 - theirs),
                          passed=bool(abs(se0 - theirs) <= IDENTITY_TOL)))
        if not guard[-1]['passed']:
            raise RuntimeError(f"part O's guard: {w} strength error {se0} differs from E134's {theirs}")
        base = dict(wiring=w, k0=k0, rate0=float(R0.mean()), co0=co_response(R0.astype(float)),
                    strength0=se0, level0=level_who(R0.astype(float)))
        ids = np.asarray(Vdf.index.get_level_values('kc_id'))
        k = R0.sum(axis=1)
        rng = np.random.default_rng([SEED, seed_index(w)])
        cl = kc_classes(run, od, pop.responds)
        kc_pos = {kc: i for i, kc in enumerate(ids)}
        silence = {kc: (np.full(len(od), kc_pos[kc]), np.arange(len(od))) for kc in ids}
        sets = {}
        sets['broad'] = (list(rng.permutation(ids[k >= 4])), silence)
        sets['random'] = (list(rng.permutation(ids[k >= 1])), silence)
        n_by = pd.Series(k.astype(float), index=ids)
        shg = class_shares(cl['lead_glomerulus'].reindex(ids), n_by).sort_values(
            ['coresponses_over_kcs', 'value'], ascending=[False, True])
        lead = cl['lead_glomerulus'].reindex(ids)
        order = []
        for gname in shg['value']:
            members = ids[(lead == gname).to_numpy()]
            order += list(rng.permutation(members))
        sets['lead_glomeruli'] = (order, silence)
        half = claws_for_half_table(run, od).reindex(ids)
        one = (half.to_numpy(dtype=float) == 1.0)
        sc_kcs = ids[one.any(axis=1)]
        sc_entries = {kc: (np.full(int(one[kc_pos[kc]].sum()), kc_pos[kc]), np.flatnonzero(one[kc_pos[kc]]))
                      for kc in sc_kcs}
        sets['single_claw'] = (list(rng.permutation(sc_kcs)), sc_entries)
        for rule in O_RULES:
            order, entries = sets[rule]
            for held in (True, False):
                r = _run_removal(V, order, entries, k0, c0, fs, Vdf, ref, held)
                rows.append(dict(key=_key('o', rule, 'held' if held else 'unheld', w), rule=rule,
                                 reading='held' if held else 'unheld', of_record=held, **base, **r))
        for held in (True, False):
            r = _additive(V, k0, c0, fs, Vdf, ref, held)
            rows.append(dict(key=_key('o', 'additive', 'held' if held else 'unheld', w), rule='additive',
                             reading='held' if held else 'unheld', of_record=held, **base, **r))
        log(f'part O {w}: {time.time() - t0:.0f} s')
    tab = pd.DataFrame(rows)
    sd0 = float(np.std(tab.drop_duplicates('wiring').strength0.to_numpy(), ddof=1))
    summ = []
    for (rule, rd_), x in tab.groupby(['rule', 'reading'], sort=False):
        n_in = int((x.co_inside & x.level_inside).sum())
        rise = float((x.strength_error - x.strength0).mean())
        cond_inside = n_in >= need_of(len(x))
        cond_strength = rise <= sd0
        summ.append(dict(key=_key('osum', rule, rd_), rule=rule, reading=rd_, n_wirings=int(len(x)),
                         n_reached=int(x.reached.sum()), n_inside_co_and_level=n_in, need=need_of(len(x)),
                         inside=cond_inside, strength_rise_mean=rise, strength_spread_sd=sd0,
                         strength_ok=cond_strength, co_mean=float(x.co_response.mean()),
                         level_mean=float(x.level_who.mean()), flies_co_mean=fs['mean'],
                         flies_level_mean=fs['level_mean'], kcs_removed_mean=float(x.n_kcs_removed.mean())
                         if 'n_kcs_removed' in x else float('nan'), matched_co_mean=float(x.matched_co.mean()),
                         co_min_path_mean=float(x.co_min_path.mean()) if 'co_min_path' in x else float('nan')))
    summary = pd.DataFrame(summ)
    for rd_ in ('held', 'unheld'):
        ctl = summary[(summary.rule == 'random') & (summary.reading == rd_)]
        ctl_pass = bool(ctl.inside.iloc[0] and ctl.strength_ok.iloc[0]) if len(ctl) else False
        m = summary.reading == rd_
        summary.loc[m, 'random_control_passes'] = ctl_pass
        summary.loc[m, 'passes'] = summary.loc[m, 'inside'] & summary.loc[m, 'strength_ok'] & (not ctl_pass) & \
            (summary.loc[m, 'rule'] != 'random')
    outs = _write_outputs({'part_o_tables.csv': tab, 'part_o_summary.csv': summary,
                           'part_o_guard.csv': pd.DataFrame(guard)})
    rec = dict(passes={r['rule']: bool(r['passes']) for r in summary[summary.reading == 'held'].to_dict('records')},
               random_control_passes=bool(summary[summary.reading == 'held'].random_control_passes.iloc[0]),
               not_read=O_RULES_NOT_READ, strength_spread_sd=sd0)
    _write_json(results_dir() / 'part_o_record.json', rec)
    prov = _provenance('o', lock, rul, t0, outs, guard_max_abs_diff=float(pd.DataFrame(guard).abs_diff.max()),
                       additive_g=list(ADDITIVE_G))
    return dict(summary=summary, record=rec, provenance=prov)


# ---------------------------------------------------------------------------
# the ruling before part C (notes/E160_rulings.md, 'Before part C', planned by a Fable subagent, claude-fable-5-2,
# spawned from viki 2026-12-03 14:09; ruled 14:24): the control mixtures on E137's reading, the addendum's claims

ADDENDUM_NAME = 'lock_addendum.json'
ADDENDUM_COPY = H.HERE / 'experiments' / 'E160_lock_addendum.json'
PART_C_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 14:09'
CLAIMS_TEXT: Tuple[str, ...] = (
    "For the family held on its eight wirings, a class on six of them. Written before part C and read once.",
    "1. **Validation2's set i** (8 flies, 10 odors): above the flies', by the reading of record and at matched response "
    "rates.",
    "2. **Validation2's set j** (6 flies, 10 odors): above the flies', by the reading of record and at matched response "
    "rates.",
    "3. **The control mixtures** (4 flies, 8 stimuli): above the flies', by the reading of point 2, at its criterion and "
    "at matched response rates.",
    "4. **Beside, changing no letter:** the lead glomerulus carries at validation2's sets i and j. The lead is taken "
    "over the set's own odors, the number of odors by the set's reading of record, with the lock's thresholds.",
    '- **"Confirmed":** claims 1 to 3 hold at two or more. A reading that cannot be classed counts as not above. Under '
    'two the outcome is (c); where that rests on a reading not classed, the write-up says "not confirmed for want of a '
    'reading" and names it.',
    "- **No claim:**",
    "  - the control mixtures by the lock's line, and the kiwi mixtures;",
    "  - the family as fitted and A1 (beside; a class that differs from the family held's is a near-tie);",
    '  - raw counts, "sits in the strong responses" and the numbers of odors per KC;',
    "  - the lead glomerulus at the control mixtures (values only: three of its eight stimuli are dilutions of one "
    "mixture);",
    "  - any glomerulus by name.",
    "- **How claim 4 is read.** It is one model run read on two sets of odors. At both sets: the carry holds off "
    "megamat's odors. At one or none: the carry is megamat's. The letter is the lock's either way, by megamat's class.",
    "- **Part W stays megamat's until part C.** It is not read at validation2's baseline flies first. The three sets "
    "share one model run and most odors, so claim 4 would be no prediction.",
    "- **Part Z does not hold part C.** A zone's class is megamat's when it arrives. Part C saves each wiring's number "
    "of odors per KC at the confirming readings, so a zone's share there is read later from saved tables, beside and "
    "without a second read.",
    "- **Read once.** Part C runs after the addendum is committed and refuses a second run. A code error found "
    "afterwards is named in chat.md before any re-read, and the first values are kept.",
)
# the claims as part C reads them: (claim, reading of record, what holds)
CLAIMS: Tuple[Tuple[str, str, str], ...] = (
    ('1', 'validation2/i', 'above'), ('2', 'validation2/j', 'above'), ('3', 'cmix/first', 'above'),
    ('4', 'validation2/i+validation2/j', 'lead_glomerulus carries'))
# E137's readings of the mixture panels (its committed lock): name -> (panel, E137 reading, units, with noise)
E137_READINGS: Dict[str, Tuple[str, str, str, bool]] = {
    'cmix/first': ('cmix', 'components_first_block', 'noise', True),       # of record for the control mixtures
    'cmix/second': ('cmix', 'components_second_block', 'noise', True),     # beside (E136's beside reading)
    'kmix/first': ('kmix', 'components_first_block', 'noise', True),       # beside
    'kmix/second': ('kmix', 'components_second_block', 'noise', True),     # beside
    'kmix/uploaded': ('kmix', 'as_uploaded', 'z', False),                  # the identity's reading (no noise)
}
CMIX_OF_RECORD = 'cmix/first'
E137_LADDER: Tuple[float, ...] = (2.0, 3.0, 4.0, 8.0)   # megamat's ladder in E137's baseline-noise units (beside)
PART_C_RECORD = 'part_c_record.json'


def is_e137(reading: str) -> bool:
    return reading in E137_READINGS


def base_panel(reading: str) -> str:
    """The lock's reading of a mixture panel behind an E137 reading ('cmix', 'kmix'); the reading itself otherwise."""
    return E137_READINGS[reading][0] if is_e137(reading) else reading


def e137_lock() -> dict:
    """E137's committed lock (E137's `load_lock`: PermissionError with uncommitted changes), cached."""
    if 'e137_lock' not in _C:
        from experiments import E137_heldout_readings as E137
        _C['e137_lock'] = E137.load_lock()
    return _C['e137_lock']


def e137_population(reading: str):
    """An E137 reading's flies (data_prep's Population, E137's `reading_population` under its committed lock) and its
    TrialNoise (None for a reading without noise), cached."""
    k = ('e137', reading)
    if k not in _C:
        from experiments import E137_heldout_readings as E137
        panel, rd, units, noisy = E137_READINGS[reading]
        pop, noise = E137.reading_population(panel, rd, units, e137_lock())
        _C[k] = (pop, noise if noisy else None)
    return _C[k]


def read_e137(run, reading: str, wiring: str):
    """A run's KC somata at a mixture panel under an E137 reading, as E137's `read_model_panel` reads a run: the APL-on
    spike counts, the quantile curve set per wiring on the reading's flies' pooled trial means, E137's TrialNoise
    after the curve at NOISE_SEED plus the wiring's seed index (none for the identity's reading), the reading's
    criterion; kcq.population_fit's Population on the panel's stimuli."""
    _guard(reading)
    from kcq import stage_readings as R
    panel = E137_READINGS[reading][0]
    pop, noise = e137_population(reading)
    rd = R.DEFAULT_READINGS['kc_soma']
    si = seed_index(wiring)
    odors = list(dict(R.run_panels(run, 'kc_soma'))[panel])
    U = R.sample_units(run, 'kc_soma', 'on', odors, rd, si)
    V = e137_model_values(U, pop, noise, si)[reading_odors(reading)]
    return P.Population.from_criterion(V, float(pop.criterion), at_or_above=False, name=f'{run.model}/{run.wiring}',
                                       graded=True)


def e137_model_values(U: pd.DataFrame, flies, noise, si: int) -> pd.DataFrame:
    """E137's read of a model's units x stimuli spike counts `U`: E134's default soma curve set on `U`'s pooled
    values against `flies` (data_prep's Population: their pooled trial means), then `noise` (E137's TrialNoise) at
    NOISE_SEED + `si`, none where None."""
    from kcq import stage_readings as R
    rd = R.DEFAULT_READINGS['kc_soma']
    curve = R.set_curve(R.pooled_values([U]), flies, list(U.columns), rd, si)
    V = R.apply_curve(U, curve)
    if noise is not None:
        V = noise.add(V, np.random.default_rng(R.NOISE_SEED + int(si)))
    return V


def values_at(run, reading: str, wiring: str, reading_name: str = 'curve_noise', calyx: Optional[str] = None):
    """A run read at any reading of this module: E137's readings at the mixtures (`read_e137`; the record only),
    every other by `read_reading`."""
    if is_e137(reading):
        if reading_name != RECORD_READING:
            raise ValueError(f'{reading}: only the reading of record')
        return read_e137(run, reading, wiring)
    return read_reading(run, reading, wiring, reading_name, calyx)


def identity_kmix_e137(log=print) -> pd.DataFrame:
    """The identity of the mixtures' path (the ruling's edits): E137's 'as_uploaded' reading with no noise returns part
    M's saved kiwi-mixture values within IDENTITY_TOL, the seven flies' co-responses and the family held's eight.
    Writes identity_kmix_e137.csv and .json; no like-for-like value at either mixture panel is read."""
    reading = 'kmix/uploaded'
    mv = pd.read_csv(results_dir() / 'part_m_values.csv', keep_default_na=False)
    mm = pd.read_csv(results_dir() / 'part_m_matched.csv', keep_default_na=False)
    sel = lambda d: d[(d.group == FAMILY_HELD[0]) & (d.name == FAMILY_HELD[1]) & (d.reading == 'kmix') &
                      (d.reading_name == RECORD_READING)]
    saved_model = sel(mv).set_index('wiring').co_response.astype(float)
    sf = sel(mm)
    saved_flies = sf[sf.wiring == sf.wiring.iloc[0]].set_index('flies_fly').fly_co.astype(float)
    fs = fly_side(reading)
    rows = []
    for f, co in zip(fs['names'], fs['co']):
        theirs = float(saved_flies.get(f, np.nan))
        rows.append(dict(key=_key('ikmix', 'fly', f), who='fly', name=f, mine=float(co), saved=theirs,
                         abs_diff=abs(float(co) - theirs), passed=bool(abs(float(co) - theirs) <= IDENTITY_TOL)))
    runs = setting_runs(FAMILY_HELD[1], 'mixtures', WIRINGS)
    crit = criterion_of(reading)
    for w in WIRINGS:
        co = co_response(responses(read_e137(runs[w], reading, w).values, crit))
        theirs = float(saved_model.get(w, np.nan))
        rows.append(dict(key=_key('ikmix', 'family', w), who='family', name=w, mine=co, saved=theirs,
                         abs_diff=abs(co - theirs), passed=bool(abs(co - theirs) <= IDENTITY_TOL)))
    df = pd.DataFrame(rows)
    p = _write_csv(df, 'identity_kmix_e137.csv')
    rec = dict(experiment=EXPERIMENT, part='identity of the mixtures\' path', reading=E137_READINGS[reading],
               host=_host(), time=_now(), commits=H.code_commits(), tolerance=IDENTITY_TOL,
               n=int(len(df)), max_abs_diff=float(df.abs_diff.max()), passed=bool(df.passed.all()),
               e137_lock_sha256=_sha256_file(H.HERE / 'experiments' / 'E137_lock.json'),
               table='results/E160_coresponders/identity_kmix_e137.csv', table_sha256=_sha256_file(p))
    _write_json(results_dir() / 'identity_kmix_e137.json', rec)
    log(f"identity kmix (E137's as_uploaded, no noise): max diff {rec['max_abs_diff']:.2e}, passed {rec['passed']}")
    return df


# ---------------------------------------------------------------------------
# the addendum (the last commit before part C)

def addendum_open() -> bool:
    """Whether the confirming readings are open: results/E160_coresponders/lock_addendum.json has the bytes of a
    committed experiments/E160_lock_addendum.json."""
    from kcq import stage_readings as R
    shared = results_dir() / ADDENDUM_NAME
    if not (ADDENDUM_COPY.exists() and shared.exists()):
        return False
    return bool(R._committed(ADDENDUM_COPY) and shared.read_bytes() == ADDENDUM_COPY.read_bytes())


def require_addendum() -> dict:
    """The committed addendum (PermissionError otherwise), with its 'sha256'."""
    if not addendum_open():
        raise PermissionError('no committed addendum matching results/E160_coresponders/lock_addendum.json')
    rec = json.loads(ADDENDUM_COPY.read_text())
    rec['sha256'] = _sha256_file(ADDENDUM_COPY)
    return rec


def addendum_contents() -> dict:
    """The addendum: the claims verbatim as ruled, how part C reads them, the control mixtures' reading, the rule for
    "confirmed", the ruling's provenance line, the sha256 of the lock, the rulings' record, notes/E160_rulings.md as it
    stands and parts M, R, W and O's provenance, the identity of the mixtures' path and the predictions."""
    from kcq import stage_readings as R
    ident = json.loads((results_dir() / 'identity_kmix_e137.json').read_text())
    if not ident.get('passed'):
        raise RuntimeError('the identity of the mixtures\' path failed: the control mixtures are not classed (the '
                           'ruling); the addendum is written only on a planner\'s word')
    rd = results_dir()
    prov = {f'provenance_part_{p}.json': _sha256_file(rd / f'provenance_part_{p}.json')
            for p in ('m', 'r', 'r_beside', 'w', 'o')}
    return json.loads(json.dumps(_jsonable(dict(
        experiment=EXPERIMENT, record='the lock\'s addendum: the claims of parts M and W before part C',
        ruling=("notes/E160_rulings.md, 'Before part C: the carrying class, the mixtures' matched reading and the "
                "addendum's claims' (planned by " + PART_C_PLANNER + ', with the exploring readings\' results in view, '
                'before any confirming reading; ruled 2026-12-03 14:24), and its edits in notes/E160_rulings_edits.md'),
        claims_text=list(CLAIMS_TEXT),
        claims=[dict(claim=c, reading=r, holds_if=h) for c, r, h in CLAIMS],
        model="the family held (E143's / E150's 'family') on its eight wirings, a class on six of them",
        confirmed_rule='confirmed where claims 1 to 3 hold at two or more; a reading not classed counts as not above',
        control_mixtures_reading=dict(
            name=CMIX_OF_RECORD, e137_reading=E137_READINGS[CMIX_OF_RECORD][1],
            units="E137's 'noise': baseline-noise units on megamat's footing (E137's lock 'footing')",
            criterion=float(e137_lock()['criteria']['noise']),
            noise="E137's TrialNoise after the curve (the flies' single-trial residual SD about each cell's block "
                  'mean, pooled, over sqrt of the trials a mean averages)',
            seeds=f'NOISE_SEED ({R.NOISE_SEED}) plus the wiring\'s seed index (its position in WIRINGS)',
            curve="E134's default soma curve set per wiring on the reading's flies' pooled trial means",
            e137_lock_sha256=_sha256_file(H.HERE / 'experiments' / 'E137_lock.json'),
            beside=['cmix (the lock\'s line, session z, no noise: an upper bound, classing nothing)', 'cmix/second',
                    'kmix/first', 'kmix/second', 'kmix (part M\'s)'],
            ladder_beside=list(E137_LADDER)),
        identity=dict(ident),
        predictions=dict(source="the claims (the planner's, 14:24) and the lock's chances (planned 11:37)",
                         per_claim={c: h for c, _, h in CLAIMS},
                         confirmed='confirmed (the lock: 3 in 4)', outcome='(a), the lead glomerulus carrying at '
                         "megamat (part W); route: E163's part G as a lead, nothing added to E163"),
        sha256=dict(lock=_sha256_file(LOCK_COPY), rulings_record=_sha256_file(RULINGS_COPY),
                    rulings_note=_sha256_file(H.shared_dir() / RULINGS_NOTES[0]),
                    rulings_edits=_sha256_file(H.shared_dir() / RULINGS_NOTES[1]), **prov),
        host=_host(), time=_now(), commits=H.code_commits()))))


def make_addendum() -> dict:
    """Writes the addendum, results/E160_coresponders/lock_addendum.json and experiments/E160_lock_addendum.json (the
    same bytes), from a clean checkout; refuses to rewrite one that exists. Its committed copy opens the confirming
    readings (`_guard`); commit it before part C."""
    lock, rul = _require_all()
    if ADDENDUM_COPY.exists() or (results_dir() / ADDENDUM_NAME).exists():
        raise RuntimeError('the addendum exists: it is never rewritten')
    rec = addendum_contents()
    if rec['commits'].get('queue_dirty'):
        raise RuntimeError('the addendum is written from a clean checkout')
    txt = json.dumps(rec, indent=1) + '\n'
    ADDENDUM_COPY.write_text(txt)
    (results_dir() / ADDENDUM_NAME).write_text(txt)
    print(f'wrote {ADDENDUM_COPY} and {results_dir() / ADDENDUM_NAME}; commit {ADDENDUM_COPY.name}, then part C',
          flush=True)
    return rec


# ---------------------------------------------------------------------------
# part C, the confirming read (once)

PART_C_MODELS: Tuple[Tuple[str, str], ...] = (FAMILY_HELD, FAMILY_FITTED, A1)
PART_C_READINGS: Dict[str, Tuple[str, ...]] = {'validation2': ('validation2/i', 'validation2/j'),
                                               'mixtures': (CMIX_OF_RECORD, 'cmix', 'cmix/second', 'kmix/first',
                                                            'kmix/second')}
PART_C_OF_RECORD: Tuple[str, ...] = ('validation2/i', 'validation2/j', CMIX_OF_RECORD)


def claim_status(cls: Optional[str]) -> str:
    """A claim's status from its reading's class: 'held' (above), 'did not hold' (inside), 'not classed'."""
    return 'held' if cls == 'above' else ('did not hold' if cls == 'inside' else 'not classed')


def confirmed_of(classes: Mapping[str, Optional[str]]) -> dict:
    """"Confirmed": claims 1 to 3 above at two or more of their readings; a reading not classed counts as not above."""
    n = sum(1 for r in PART_C_OF_RECORD if classes.get(r) == 'above')
    want = [r for r in PART_C_OF_RECORD if classes.get(r) not in ('above', 'inside')]
    return dict(confirmed=bool(n >= CONFIRMED_MIN), n_above=n, not_classed=want,
                wording=('confirmed' if n >= CONFIRMED_MIN else
                         ('not confirmed for want of a reading (' + ', '.join(want) + ')' if want and
                          n + len(want) >= CONFIRMED_MIN else 'not confirmed')))


def _part_c_runs(model: Tuple[str, str], inp: str) -> Dict[str, object]:
    g, n = model
    return setting_runs(n, inp, WIRINGS) if g == 'saved' else group_runs(g, n, inp, list(WIRINGS))


def part_c(log=print) -> dict:
    """Part C, once: the family held (class of record), the family as fitted and A1 at validation2's sets i and j
    (each set by its own flies) and the control mixtures (E137's reading of record; the lock's line, E137's second
    block and the kiwi mixtures beside), by the reading of record and at matched response rates; the classes, the
    claims and "confirmed"; claim 4 (part W's lead glomerulus at sets i and j); each wiring's number of odors per KC at
    the confirming readings saved for part Z."""
    lock, rul = _require_all()
    add = require_addendum()
    if (results_dir() / PART_C_RECORD).exists():
        raise RuntimeError('part C has run: it refuses a second run (the first values are kept)')
    t0 = time.time()
    vals, mats, nod = [], [], []
    for model in PART_C_MODELS:
        g, n = model
        for inp, readings in PART_C_READINGS.items():
            runs = _part_c_runs(model, inp)
            for w, run in runs.items():
                for reading in readings:
                    names = [RECORD_READING]
                    if reading in ('validation2/i', 'validation2/j', 'cmix'):
                        names.append(SECOND_READING)
                    for rn in names:
                        pop = values_at(run, reading, w, rn)
                        row, matched = model_stats(pop.values, reading, rn)
                        base = dict(group=g, name=n, input=inp, reading=reading, wiring=w, fly='', calyx='',
                                    tag=getattr(run, 'tag', ''))
                        vals.append(dict(key=_key('c', g, n, reading, rn, w), **base, **row))
                        for m in matched:
                            m = dict(m, flies_fly=m.pop('fly'))
                            mats.append(dict(key=_key('cm', g, n, reading, rn, w, m['flies_fly']), **base,
                                             reading_name=rn, **m))
                        if rn == RECORD_READING and reading in PART_C_OF_RECORD:
                            k = pop.responds.sum(axis=1)
                            ids = np.asarray(pop.values.index.get_level_values('kc_id'))
                            types = np.asarray(pop.values.index.get_level_values('kc_type')).astype(str)
                            nod += [dict(model=n, reading=reading, wiring=w, kc_id=int(i), kc_type=t, n_odors=int(x))
                                    for i, t, x in zip(ids, types, k.to_numpy())]
            log(f'part C {n} {inp}: {time.time() - t0:.0f} s')
    values = pd.DataFrame(vals)
    matched = pd.DataFrame(mats)
    classes = class_rows(values)
    n_odors = pd.DataFrame(nod)
    n_odors.insert(0, 'key', [_key('cn', a, b, c, d) for a, b, c, d in zip(n_odors.model, n_odors.reading,
                                                                           n_odors.wiring, n_odors.kc_id)])

    def cls_of(model, reading, rn=RECORD_READING):
        x = classes[(classes.group == model[0]) & (classes.name == model[1]) & (classes.reading == reading) &
                    (classes.reading_name == rn)]
        return x.iloc[0].to_dict() if len(x) else {}

    fam = {r: cls_of(FAMILY_HELD, r) for r in PART_C_OF_RECORD}
    conf = confirmed_of({r: fam[r].get('above') for r in PART_C_OF_RECORD})
    # claim 4: part W's lead glomerulus at sets i and j (the family held's eight wirings), other classes beside
    w_tabs, carry = {}, {}
    for reading in ('validation2/i', 'validation2/j'):
        ve, sh, ver = part_w_tables(reading, (FAMILY_HELD,), log)
        pre = f"part_c_w_{_key(reading)}"
        w_tabs[f'{pre}_variance.csv'] = ve
        w_tabs[f'{pre}_shares.csv'] = sh
        w_tabs[f'{pre}_verdicts.csv'] = ver
        x = ver[(ver.cls == 'lead_glomerulus') & ver.of_record]
        carry[reading] = str(x.verdict.iloc[0]) if len(x) else NOT_CLASSED
    claims = {
        '1': claim_status(fam['validation2/i'].get('above')),
        '2': claim_status(fam['validation2/j'].get('above')),
        '3': claim_status(fam[CMIX_OF_RECORD].get('above')),
        '4': ('held' if all(v == 'carries' for v in carry.values()) else 'did not hold'),
    }
    beside = {}
    for model in (FAMILY_FITTED, A1):
        beside[model[1]] = {r: cls_of(model, r).get('above') for r in PART_C_OF_RECORD}
    near = {f'{m}|{r}': (v != fam[r].get('above')) for m, d in beside.items() for r, v in d.items()}
    rec = dict(claims=claims, confirmed=conf, family_held={r: {k: fam[r].get(k) for k in (
        'above', 'above_own', 'above_matched', 'n_above_own', 'n_above_matched', 'n_wirings', 'model_mean',
        'flies_mean', 'error_mean', 'matched_mean', 'matched_error_mean')} for r in PART_C_OF_RECORD},
        claim_4=dict(lead_glomerulus=carry, reading='the carry holds off megamat\'s odors where it carries at both '
                     'sets; at one or none it is megamat\'s'),
        beside=dict(classes=beside, near_tie=near,
                    upper_bound_cmix_lock_line=cls_of(FAMILY_HELD, 'cmix').get('above'),
                    cmix_second_block=cls_of(FAMILY_HELD, 'cmix/second').get('above'),
                    kmix_first_block=cls_of(FAMILY_HELD, 'kmix/first').get('above'),
                    raw={r: cls_of(FAMILY_HELD, r, SECOND_READING).get('above') for r in
                         ('validation2/i', 'validation2/j', 'cmix')}),
        addendum_sha256=add['sha256'])
    outs = _write_outputs({'part_c_values.csv': values, 'part_c_matched.csv': matched, 'part_c_classes.csv': classes,
                           **w_tabs})
    p = results_dir() / 'part_c_n_odors.parquet'
    n_odors.to_parquet(p, index=False)
    outs['part_c_n_odors.parquet'] = dict(rows=int(len(n_odors)), sha256=_sha256_file(p))
    _write_json(results_dir() / PART_C_RECORD, rec)
    _provenance('c', lock, rul, t0, outs, addendum_sha256=add['sha256'])
    return dict(classes=classes, record=rec)


# ---------------------------------------------------------------------------
# the score

def score(log=print) -> dict:
    """The outcome letter and (e) to (i) from the parts' records: (z) an identity failed, (d) the reading's, (c) not
    confirmed, (b) confirmed with no class carrying, (a) confirmed with a class carrying (the first that applies);
    score.json and score_outcomes.csv."""
    lock, rul = _require_all()
    add = require_addendum()
    t0 = time.time()
    rd = results_dir()
    rj = lambda n: json.loads((rd / n).read_text())
    ident, m, w, r, o, c = (rj('identities.json'), rj('part_m_outcomes.json'), rj('part_w_record.json'),
                            rj('part_r_usable.json'), rj('part_o_record.json'), rj(PART_C_RECORD))
    carrying = [k for k, v in w['family_of_record'].items() if v == 'carries']
    if not ident.get('passed'):
        letter, why = 'z', 'an identity failed'
    elif m['d']['applies']:
        letter, why = 'd', 'the excess is the reading\'s: ' + '; '.join(m['d']['failed'])
    elif not c['confirmed']['confirmed']:
        letter, why = 'c', c['confirmed']['wording']
    elif not carrying:
        letter, why = 'b', 'confirmed, and no class of KCs carries the co-responders'
    else:
        letter, why = 'a', 'confirmed, and ' + ', '.join(carrying) + ' carries'
    route = None
    if letter == 'a':
        route = ("the lead glomerulus points to E163's part G as a lead (DM2, VM2 and VM7d, the largest of megamat's "
                 'glomeruli by ORN input); nothing is added to E163; no pointer to E161, E162 or E163\'s claw arms'
                 if carrying == ['lead_glomerulus'] else
                 'single-claw responses -> E163, claw number or type -> E161, a zone -> E162 (the entry)')
    rsum = pd.read_csv(rd / 'part_r_summary.csv')
    rb = pd.read_csv(rd / 'part_r_beside_summary.csv')
    e = dict(usable=bool(r['usable']), per_reading={x['reading']: dict(
        rho_abs_median=x['rho_abs_median'], rho_abs_least=x['rho_abs_least'], rho_signed_median=x['rho_signed_median'],
        all_one_side_splits=x['all_one_side_splits']) for x in rsum.to_dict('records')},
        beside_200={x['reading']: x['rho_abs_median'] for x in rb.to_dict('records')},
        note="the signed error orders the settings alike (ruling 13's named case at megamat and validation2/k)")
    f = dict(m['f'])
    h = m['h']
    g = dict(read=False, why='part Z waits for atlas (blocked on Tom); ZONE_CLASS_READ False',
             saved_for_later='part_c_n_odors.parquet (each wiring\'s number of odors per KC at the confirming '
                             'readings)')
    i = dict(passes=o['passes'], random_control_passes=o['random_control_passes'], not_read=o['not_read'],
             strength_spread_sd=o['strength_spread_sd'])
    rec = dict(outcome=letter, why=why, route=route, rule=OUTCOME_RULE, claims=c['claims'],
               confirmed=c['confirmed'], claim_4=c['claim_4'], d=m['d'], e=e, f=f, g=g, h=h, i=i,
               carrying_classes_megamat=carrying, addendum_sha256=add['sha256'])
    rows = [dict(key='outcome', item='outcome', value=letter, detail=why),
            dict(key='route', item='route', value='' if route is None else 'E163 part G' if 'part G' in route else '',
                 detail=route or '')]
    where = {cl: rr for cl, rr, _ in CLAIMS}
    for k_, v in c['claims'].items():
        rows.append(dict(key=f'claim_{k_}', item=f'claim {k_}', value=v, detail=where.get(k_, '')))
    rows.append(dict(key='confirmed', item='confirmed', value=str(c['confirmed']['confirmed']),
                     detail=c['confirmed']['wording']))
    rows += [dict(key='e_usable', item='(e)', value=str(e['usable']), detail=json.dumps(_jsonable(e['per_reading']))),
             dict(key='f_differs', item='(f)', value=str(f.get('differs')), detail=json.dumps(_jsonable(f))),
             dict(key='g_zones', item='(g)', value='not read', detail=g['why']),
             dict(key='h_share_removed', item='(h)', value='; '.join(f"{x['reading']} {x['value']} "
                                                                     f"{x['share_removed']:.3f}" for x in h),
                  detail='the bouton baseline against the family as fitted on the hemibrain wiring'),
             dict(key='i_bounds', item='(i)', value='; '.join(f'{k_} {v}' for k_, v in i['passes'].items()),
                  detail=f"random control passes: {i['random_control_passes']}")]
    tab = pd.DataFrame(rows)
    outs = _write_outputs({'score_outcomes.csv': tab})
    _write_json(rd / 'score.json', rec)
    _provenance('score', lock, rul, t0, outs, addendum_sha256=add['sha256'])
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('identities', 'inventory', 'lock', 'rulings', 'f', 'm', 'w', 'o', 'r', 'identity_kmix',
                             'addendum', 'c', 'score', 'zone'))
    ap.add_argument('--jobs', type=int, default=1, help='part M: settings read in parallel processes')
    ap.add_argument('--beside', action='store_true', help=f'part R: the {N_SPLITS_BESIDE} splits beside')
    args = ap.parse_args(argv)
    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 40)
    if args.part == 'identities':
        rec = identities()
        print(json.dumps(rec['identities'], indent=1), flush=True)
        print('passed' if rec['passed'] else 'AN IDENTITY FAILED: outcome (z)', flush=True)
    elif args.part == 'inventory':
        df = inventory()
        print(json.dumps(inventory_summary(df)['settings_with_runs_missing'], indent=1), flush=True)
    elif args.part == 'lock':
        make_lock()
    elif args.part == 'rulings':
        make_rulings_record()
    elif args.part == 'f':
        print(part_f()['headline'].to_string(index=False), flush=True)
    elif args.part == 'm':
        out = part_m(jobs=args.jobs)
        c = out['classes']
        print(c[c.group.isin(['saved', 'family_fitted']) & c.name.isin(['family', 'family_fitted', 'E136:A1'])]
              .to_string(index=False), flush=True)
        print(json.dumps(_jsonable(out['outcomes']['d']), indent=1), flush=True)
    elif args.part == 'r':
        out = part_r(N_SPLITS_BESIDE if args.beside else N_SPLITS)
        print(out['summary'].to_string(index=False), '\nusable:', out['usable'], flush=True)
    elif args.part == 'w':
        out = part_w()
        print(out['verdicts'].to_string(index=False), flush=True)
    elif args.part == 'o':
        print(part_o()['summary'].to_string(index=False), flush=True)
    elif args.part == 'zone':
        out = part_zone()
        print(json.dumps(out['record'], indent=1, default=str), flush=True)
    elif args.part == 'identity_kmix':
        df = identity_kmix_e137()
        print(df.to_string(index=False), flush=True)
    elif args.part == 'addendum':
        rec = make_addendum()
        print(json.dumps(rec['claims'], indent=1), flush=True)
    elif args.part == 'c':
        out = part_c()
        print(json.dumps(_jsonable(out['record']), indent=1), flush=True)
    elif args.part == 'score':
        print(json.dumps(_jsonable(score()), indent=1), flush=True)


if __name__ == '__main__':
    main()

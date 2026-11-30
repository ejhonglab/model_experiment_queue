#!/usr/bin/env python3
"""E157, the dendrite recordings read as the model's boutons are read: the bouton step's counting and reading on the
flies' own dendrites and on each setting's (experiment_priorities.md, E157; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-29 23:04; moved in by viki under the idle-host rule 2026-11-29 23:16;
disco's parts claimed 2026-11-29 23:17: the lock, the stub, steps 0, 1 and 2, the score and the write-up; viki's:
steps 3, 4 and 5, experiments/E157_bouton_rungs.py). No simulation, no lane, no fit, no gate adopted: strength by odor
alone chooses and gates, no yardstick of record changes. On the pattern of sharing every class is a description.

The interface for viki's steps 3 to 5 (every name below is in this module):
- The step: STEP ('pn_dendrite->pn_bouton', megamat's 17 odors), `reference()` (the bouton flies on the step's odors,
  E155's), `step_odors()`.
- The tables: `fly_tables(units='noise')` (each dendrite fly's own glomeruli x odors table, E135's `recorded_stage`,
  on FLY_GLOMERULI: the reading the lock fixes), `mean_table(units='noise')` (E135's `dendrite_means`, the table the
  imposed arms are set from, on the 28 shared glomeruli); dF/F beside (units='dff').
- The counts: `bouton_counts(source='hemibrain')` (the hemibrain's boutons per glomerulus, E138's `wiring_counts` of
  'hemibrain-first', E142's step-0 counting; viki's permuted and male-CNS counts are passed in the same form, a Series
  glomerulus -> boutons), `units_of(table, counts=None)` (the table's rows repeated by their counts, or once).
- The two readings of a table:
  - `dendrite_reading_views(table, counts=None)` (a recorded table as the dendrite flies are read: the dendrite stage's
    criterion on the table's values, units counted once or by their boutons);
  - `bouton_reading_views(table, counts=None, seed_indices=T_SEEDS, noise=True)` (as for any run with no APL: each bouton
    its glomerulus's value, E134's default bouton reading (the shared 28's boutons, pool 1, the silent dropped), the curve
    set on the table's own pooled values against the bouton flies (E156's ruled 'own'), the bouton flies' noise and
    criterion, each seed index's reading, then the mean view over them; `noise=False` the reading without the added
    noise, beside).
- The four rungs: `rungs(table, counts=None, seed_indices=T_SEEDS, noise=True) -> Dict[int, views]` ((1) counted
  once, the dendrite reading; (2) counted by its boutons, the dendrite reading; (3) counted once, the bouton reading;
  (4) counted by its boutons, the bouton reading); `rung_terms(rung_views)` (each rung's terms against the bouton
  flies); `rise_parts(terms)` (the rise, rung 4 minus rung 1, and its counting's and reading's parts, each the mean
  over the two orders, with both orders beside).
- The yardsticks: `yardstick_as_scored()` (E155's: the dendrite flies' mean view), `like_for_like()` (rung 4 of each
  fly's own tables, the mean of the flies' views), `mean_table_rung4()`; `pair(a, b)` (E156's: two fixed predictions
  against the same resampled downstream means, ties within 1e-12 in neither share); `classify`, `wording` (E155's).
- Folders: `results_dir()` (<shared>/results/E157_bouton_step_like_for_like/), `local_dir(part='')`; `require_lock()`.
- The score's call: viki's experiments/E157_bouton_rungs.py `score_steps_3_5(lock) -> dict` ('outcomes' among (g),
  (h) and (i), with its tables and 'guards_failed'); `--part score` records why where it is missing.

Design (the entry's): step 0 (`--part step0`), step 1 (`--part step1`: the recordings through the four rungs), step 2
(`--part step2`: the settings against the like-for-like yardstick), steps 3 to 5 (viki's), the score (`--part score`),
the write-up tables (analyses/E157_writeup_tables.py, a `key` column of ASCII row names everywhere).

Holds (CLAUDE.md, the entry): nothing run, fitted, searched or weighted; no gate adopted; no yardstick or class as
scored changed; the megamat stage error not scored again; no setting chosen; no bouton region given an identity (the
counts are the connectome's boutons per glomerulus, put onto the dendrites' named glomeruli); Pratyush's hemibrain, his
male CNS's counts beside; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat flies;
Yang's processed products only; no held-out panel read.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part lock    # then commit experiments/E157_lock.json
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part step0
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part step1
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part step2
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part score
"""
from __future__ import annotations

import argparse
import json
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E155_no_step_by_term as E
from experiments import E156_yardstick_like_for_like as L
from kcq import harness as H

EXPERIMENT = 'E157_bouton_step_like_for_like'
SCRIPT = 'experiments/E157_bouton_step_like_for_like.py'
STEPS35_MODULE = 'experiments/E157_bouton_rungs.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E157_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 23:04'
STEP = 'pn_dendrite->pn_bouton'
BOUTON_KEY = ('pn_bouton', 'megamat', 'on')
DENDRITE_KEY = ('pn_dendrite', 'megamat', 'wild_type')
T_WIRINGS = E.T_WIRINGS
CLASS_TERMS, TERM_COLUMNS = E.CLASS_TERMS, E.TERM_COLUMNS
N_BOOT = E.N_BOOT
TIE_TOL = L.TIE_TOL
RUNGS: Tuple[int, ...] = (1, 2, 3, 4)
# each dendrite fly's own table: on the glomeruli it holds ('all', so that rung 1 is the yardstick as scored) or on those
# among the 28 shared ('shared28', the entry's words); the lock fixes it (see the readings sent to disco)
FLY_GLOMERULI = 'all'

_C: Dict[object, object] = {}


def _seed_index(w: str) -> int:
    from experiments import E136_stage_population_fit as F
    return F.seed_index(w)


T_SEEDS: Tuple[int, ...] = tuple(_seed_index(w) for w in T_WIRINGS)

# ---------------------------------------------------------------------------
# the step, the tables and the counts


def step_odors() -> Tuple[str, ...]:
    return E.step_odors(STEP)


def reference():
    """The bouton flies on the step's odors (E155's reference, the units as scored)."""
    return E.reference(STEP)


def fly_tables(units: str = 'noise', glomeruli: Optional[str] = None) -> Dict[str, pd.DataFrame]:
    """Each dendrite fly's own table (glomeruli x megamat's 17 odors; E135's `recorded_stage`, in the lock's noise units
    or in dF/F), on the glomeruli it holds (`glomeruli` 'all') or on those among the 28 shared ('shared28')."""
    from experiments import E135_antennal_lobe_dendrites as A
    rule = FLY_GLOMERULI if glomeruli is None else glomeruli
    key = ('fly_tables', units, rule)
    if key not in _C:
        rec = A.recorded_stage(A.PN_KEY, units)
        sh = set(A.shared_glomeruli())
        out = {}
        for f, t in rec.items():
            t = t.loc[t.notna().any(axis=1)]
            t.index = [str(g) for g in t.index]
            if rule == 'shared28':
                t = t.loc[[g for g in t.index if g in sh]]
            out[str(f)] = t.reindex(columns=list(step_odors())).astype(float)
        _C[key] = out
    return _C[key]


def mean_table(units: str = 'noise') -> pd.DataFrame:
    """The mean table: E135's `dendrite_means`, the fly mean of all PN flies on the 28 shared glomeruli, the table the
    imposed arms are set from (noise units, or dF/F beside)."""
    from experiments import E135_antennal_lobe_dendrites as A
    key = ('mean_table', units)
    if key not in _C:
        t = A.dendrite_means(units)
        t.index = [str(g) for g in t.index]
        _C[key] = t.reindex(columns=list(step_odors())).astype(float)
    return _C[key]


def bouton_counts(source: str = 'hemibrain') -> pd.Series:
    """The boutons per glomerulus: the hemibrain's (E138's `wiring_counts` of 'hemibrain-first', E142's step-0 counting,
    the family's wiring)."""
    key = ('counts', source)
    if key not in _C:
        from experiments import E138_strength_by_odor_entries as E138
        if source != 'hemibrain':
            raise ValueError(f'{source=}: other counts are passed in as a Series')
        c = E138.wiring_counts(E138.calyx_wiring('hemibrain-first'))
        _C[key] = c['n_boutons'].astype(int).rename(index=str)
    return _C[key]


def units_of(table: pd.DataFrame, counts: Optional[pd.Series] = None) -> Tuple[pd.DataFrame, np.ndarray]:
    """The table's units: each row once (`counts` None) or repeated by its glomerulus's count (a glomerulus with no
    count, or a count of 0, has no unit); (units x odors, each unit's glomerulus)."""
    gl = [str(g) for g in table.index]
    if counts is None:
        reps = np.ones(len(gl), dtype=int)
    else:
        reps = np.array([int(counts.get(g, 0)) for g in gl], dtype=int)
    idx = np.repeat(np.arange(len(gl)), reps)
    X = table.iloc[idx].copy()
    g = np.asarray(gl, dtype=object)[idx].astype(str)
    X.index = pd.RangeIndex(len(X))
    return X, g


# ---------------------------------------------------------------------------
# the two readings of a table

def _bouton_flies():
    if 'bouton_flies' not in _C:
        from experiments import E148_megamat_other_views as M
        _C['bouton_flies'] = M._cache_of({'pn_bouton': 'all'}).get(BOUTON_KEY)
    return _C['bouton_flies']


def _dendrite_criterion() -> float:
    from data_prep import stage_population_data as D
    return float(D.load_population(*DENDRITE_KEY).criterion)


def _views_on_reference(pop) -> Dict[str, pd.Series]:
    from kcq import population_fit as PF
    ref = reference()
    v = PF.population_views(pop, list(ref.odors), parts=list(E.PARTS))
    return {q: v[q].reindex(ref.mean[q].index) for q in E.PARTS if q in v and q in ref.mean}


def dendrite_reading_views(table: pd.DataFrame, counts: Optional[pd.Series] = None) -> Dict[str, pd.Series]:
    """A recorded table as the dendrite flies are read: its units (once or by their boutons), a response a value above the
    dendrite stage's criterion (noise units); its parts on the bouton flies' entries."""
    from kcq import population_fit as PF
    X, _ = units_of(table, counts)
    pop = PF.Population.from_criterion(X, _dendrite_criterion(), name='table', named_units=counts is None)
    return _views_on_reference(pop)


def bouton_reading_views(table: pd.DataFrame, counts: Optional[pd.Series] = None,
                         seed_indices: Sequence[int] = T_SEEDS, noise: bool = True) -> Dict[str, pd.Series]:
    """A table through the bouton reading as for any run with no APL: each bouton its glomerulus's value (`counts`, or
    each glomerulus one bouton), E134's default bouton reading (the shared 28's boutons, pool 1, the silent dropped), the
    curve set on the table's own pooled values against the bouton flies (E156's 'own'), the bouton flies' noise
    (`noise`) and criterion; each seed index's reading, then the mean view over them."""
    import dataclasses
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    reading = R.DEFAULT_READINGS['pn_bouton']
    if not noise:
        reading = dataclasses.replace(reading, noise='none')
    od = list(step_odors())
    fl = _bouton_flies()
    X, g = units_of(table, counts)
    vs = []
    for si in seed_indices:
        U = R.pool_boutons(X, g, reading.pool, reading.subset, R.POOL_SEED + int(si))
        curve = R.set_curve(R.pooled_values([U]), fl, od, reading, int(si))
        pop, _, _ = R.finish_population(U, 'pn_bouton', 'on', reading, curve, fl, od, int(si), 'table')
        vs.append(_views_on_reference(pop))
    return PF.mean_views(vs)


def rungs(table: pd.DataFrame, counts: Optional[pd.Series] = None, seed_indices: Sequence[int] = T_SEEDS,
          noise: bool = True) -> Dict[int, Dict[str, pd.Series]]:
    """The four rungs of a recorded table, each a prediction for the bouton flies."""
    c = bouton_counts() if counts is None else counts
    return {1: dendrite_reading_views(table), 2: dendrite_reading_views(table, c),
            3: bouton_reading_views(table, None, seed_indices, noise), 4: bouton_reading_views(table, c, seed_indices,
                                                                                               noise)}


def rung_terms(rv: Mapping[int, Mapping[str, pd.Series]]) -> pd.DataFrame:
    """Each rung's terms against the bouton flies (index the rungs)."""
    ref = reference()
    return E.terms([rv[k] for k in RUNGS], ref).set_axis(list(RUNGS), axis=0)


def rise_parts(terms: pd.DataFrame, columns: Sequence[str] = CLASS_TERMS) -> Dict[str, dict]:
    """Per term the rise (rung 4 minus rung 1) and its parts: the counting's part the mean over the two orders of what
    counting changes ((2 - 1) and (4 - 3)), the reading's likewise ((3 - 1) and (4 - 2)), so the two add to the rise;
    both orders beside."""
    out = {}
    for c in columns:
        r = {k: float(terms.loc[k, c]) for k in RUNGS}
        count_first = dict(counting=r[2] - r[1], reading=r[4] - r[2])
        read_first = dict(counting=r[4] - r[3], reading=r[3] - r[1])
        out[c] = dict(rise=r[4] - r[1], counting=0.5 * (count_first['counting'] + read_first['counting']),
                      reading=0.5 * (count_first['reading'] + read_first['reading']), count_first=count_first,
                      read_first=read_first, rungs=r)
    return out


def rise_class(counting: float, rise: float) -> str:
    """'the counting's' (two thirds or more of the rise), 'the reading's' (a third or less), 'both' otherwise; 'no class'
    for a fall (the other conditions of the class are the caller's)."""
    if not np.isfinite(rise) or rise <= 0:
        return 'no class'
    share = counting / rise
    return "the counting's" if share >= 2.0 / 3.0 else ("the reading's" if share <= 1.0 / 3.0 else 'both')


# ---------------------------------------------------------------------------
# the yardsticks

def yardstick_as_scored() -> Dict[str, pd.Series]:
    return E.yardstick_views(STEP)


def like_for_like(units: str = 'noise', noise: bool = True) -> Dict[str, pd.Series]:
    """Rung 4 of each fly's own tables, the mean of the flies' views."""
    from kcq import population_fit as PF
    key = ('l4l', units, noise)
    if key not in _C:
        _C[key] = PF.mean_views([bouton_reading_views(t, bouton_counts(), noise=noise)
                                 for t in fly_tables(units).values()])
    return _C[key]


def mean_table_rung4(units: str = 'noise', noise: bool = True) -> Dict[str, pd.Series]:
    key = ('mt4', units, noise)
    if key not in _C:
        _C[key] = bouton_reading_views(mean_table(units), bouton_counts(), noise=noise)
    return _C[key]


def pair(a: Mapping[str, pd.Series], b: Mapping[str, pd.Series], n_boot: int = N_BOOT) -> dict:
    """E156's pairing at the step: `a` against `b`, two fixed predictions against the same resampled downstream means."""
    return L.pair(a, b, STEP, n_boot=n_boot)


classify, wording = E.classify, E.wording

# ---------------------------------------------------------------------------
# folders and the lock

DIRS: Dict[str, Path] = {}


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


def results_dir() -> Path:
    """<shared>/results/E157_bouton_step_like_for_like/ (created); DIRS['results'] in tests."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy), its files
    checked; PermissionError otherwise."""
    from experiments import E150_heldout_panels_calyx as E150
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
    E150.check_files(lock)
    lock['sha256'] = E150._sha256(copy)
    return lock


def lock_contents() -> dict:
    raise NotImplementedError('the stub')


def part_lock() -> dict:
    raise NotImplementedError('the stub')


def part_step0() -> dict:
    raise NotImplementedError


def part_step1() -> dict:
    raise NotImplementedError


def part_step2() -> dict:
    raise NotImplementedError


def part_score() -> dict:
    raise NotImplementedError


PARTS_CLI: Tuple[str, ...] = ('lock', 'step0', 'step1', 'step2', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E154, the sharing error split into its level and its pattern, with the classes since the fit of all megamat stages
read under strength with the pattern of sharing (experiment_priorities.md, E154; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-29 16:33; moved in by viki under the idle-host rule 2026-11-29 16:56;
disco's parts claimed 2026-11-29 16:58: the lock, the stub, steps 0, 1 and 3, the score and the write-up; hal's: step
4, experiments/E154_sharing_resampled.py; viki's: steps 2 and 5, experiments/E154_level_margins.py). No simulation, no
fit, no gate adopted: strength by odor alone chooses and gates, and the classes as scored stand. A class under any gate
other than the adopted one is written "would hold under ..." and the like, never as a class of record.

The interface for hal's and viki's parts (every name below is in this module):
- The split of a sharing part (`split_terms(model, mean, unit)` on arrays; the entry's definition): with d the model's
  entries minus the flies' mean over the pairs both define, the level is mean(d) with its sign, the spread
  |sd_model - sd_flies| and the order sqrt(2 sd_model sd_flies (1 - r)) (sd over those pairs, ddof 0; r their Pearson
  correlation), each over the part's one-fly unit as scored; the pattern is sqrt(spread^2 + order^2); level^2 +
  pattern^2 is the part's error^2. SHARING_PARTS ('sharing/who', 'sharing/how_strongly'), TERMS.
- At a reading (`part_split(fly_parts, model_parts, odors, fly_weights=None, whole=False)`, from the saved as-scored
  parts as E152's `part_view` takes them): per row the columns 'strength', 'sharing', 'breadth' (whole panels only),
  'level' and 'pattern' (each the root mean square over the two sharing parts, so level^2 + pattern^2 = sharing^2),
  and per sharing part '<part>:level' (signed), ':spread', ':order', ':pattern', ':error'.
- Every saved row's split on a part of a reading's odors: `split_errors(reading, odors, half='all', mode='own',
  once=False)` -> DataFrame indexed (name, wiring) with those columns (E152's saved per-pair parts: E148's at megamat
  with E149's picks from E152's part B's views, E152's part A views at the held-out somata; a half's own reading, or
  read `once` against the half's mean).
- The gates (GATES): E153's 'strength' (as adopted), 'strength_sharing', 'sharing'; new 'strength_pattern' (the root
  mean square of the strength error and the pattern of sharing) and 'strength_level'; beside 'pattern', 'level' and,
  read once, 'strength_breadth'. `gate_views(gate)` (the columns a gate reads), `gate_error(errors, gate)` (the root
  mean square of those columns of a table, e.g. `split_errors(...)` or `reread_split(...)`), `gate_errors(reading,
  odors, half='all', gate=..., mode='own')` -> Series indexed (name, wiring).
- The classes under a gate (E153's lock's): `class_records()` (E152's part B's 33), `gate_source(gate)` and
  `values_under(gate, assign=None, src=None)` (E152's part B's Source and Values under the gate), `classify(gate,
  record, values, strength_values=None)` and `classes(gate, values, strength_values=None, records=None) -> DataFrame`
  (E136's ladder, E152's part B's `reclass_on`, every value in the gate's error; no permuted-control condition under a
  gate other than the adopted one, marked; "sharing at strength's cost" under a gate without strength), `wording(cls,
  gate)` ("would hold under strength with the pattern of sharing", ...).
- Megamat's stage error under a gate: `megamat_stage_error(gate, half, names=None, wirings=T_WIRINGS, odors=None)`
  (against half 'a' or 'b' of E136's split by that half's own reading), viki's pick.
- The levels for viki: `setting_levels(reading, part='sharing/who', half='all')` (each saved row's mean distance over
  the pairs, indexed (name, wiring)), `fly_levels(reading, part='sharing/who')` (each fly's mean distance) and
  `fly_split(reading)` (one fly against the others, by term).
- The re-read with the split kept, for hal: `reread_split(run, wiring, reading, odors, half=None)` -> one row (the
  views' errors and the split's columns) of a saved run re-read on a part (E152's re-read reading, mode 'part').
- The spreads through the flies (the lock fixes it): the spreads recomputed per resample decide "stands through the
  flies"; the spreads fixed at their read-once values go beside (SPREADS_RULE).
- Folders: `results_dir()` (<shared>/results/E154_sharing_level_pattern/), `local_dir(part='')`; `require_lock()`.
- The score's calls: hal's `experiments/E154_sharing_resampled.py` `score_step_4(lock) -> dict` (outcomes among (a),
  (b), (d), (i)) and viki's `experiments/E154_level_margins.py` `score_steps_2_5(lock) -> dict` (outcomes (e), (h)),
  each with 'outcomes' and its tables; `--part score` records why where a module is missing.

Design (the entry's): step 0 (`--part step0`: the identities and the prediction); step 1 (`--part step1`: the split
read once); step 2 (viki's); step 3 (`--part step3`: the classes under each gate read once, rule 2 per gate); step 4
(hal's); step 5 (viki's); the score (`--part score`); the write-up tables (analyses/E154_writeup_tables.py, a `key`
column of ASCII row names everywhere).

Holds (CLAUDE.md, the entry): nothing run, fitted, searched or weighted; no gate adopted, no setting chosen by any panel
under any gate, no class as scored changed; validation2 read as a held-out panel, nothing chosen from E138's readings of
it; Pratyush's hemibrain only; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat
flies; Yang's processed products only.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E154_sharing_level_pattern --part lock     # then commit experiments/E154_lock.json
    ./venv/bin/python -u -m experiments.E154_sharing_level_pattern --part step0
    ./venv/bin/python -u -m experiments.E154_sharing_level_pattern --part step1
    ./venv/bin/python -u -m experiments.E154_sharing_level_pattern --part step3
    ./venv/bin/python -u -m experiments.E154_sharing_level_pattern --part score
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

from experiments import E152_classes_by_odors as B
from experiments import E152_odor_sampling as P
from experiments import E153_classes_with_sharing as G3
from kcq import harness as H

EXPERIMENT = 'E154_sharing_level_pattern'
SCRIPT = 'experiments/E154_sharing_level_pattern.py'
STEP4_MODULE = 'experiments/E154_sharing_resampled.py'
STEPS25_MODULE = 'experiments/E154_level_margins.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E154_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 16:33'
S_WIRINGS, T_WIRINGS, WIRINGS = P.S_WIRINGS, P.T_WIRINGS, P.WIRINGS
STAGES: Tuple[str, ...] = P.MEGAMAT_STAGES
FAMILY = B.FAMILY
SPREADS_RULE = ("through the flies' sampling the spreads recomputed per resample decide 'stands through the flies' (as "
                "ruled for E153 on 2026-11-29 16:32); the spreads fixed at their read-once values go beside; a class "
                "on which the two readings differ is a near-tie (rule 5)")

# ---------------------------------------------------------------------------
# the split of a sharing part

SHARING_PARTS: Tuple[str, ...] = ('sharing/who', 'sharing/how_strongly')
TERMS: Tuple[str, ...] = ('level', 'spread', 'order', 'pattern')


def split_terms(model: np.ndarray, mean: np.ndarray, unit: float) -> Dict[str, np.ndarray]:
    """The split of a sharing part for every row of `model` (rows x entries) against the flies' `mean` (entries), each
    term over `unit` (the part's one-fly unit as scored): 'level' mean(d) with its sign (d the row's entries minus the
    mean over the entries both define), 'spread' |sd_row - sd_mean|, 'order' sqrt(2 sd_row sd_mean (1 - r)) (sd with
    ddof 0, r their Pearson correlation), 'pattern' sqrt(spread^2 + order^2) and 'error' the root mean square of d, so
    that level^2 + spread^2 + order^2 = error^2 (NaN where fewer than two entries are defined)."""
    M = np.atleast_2d(np.asarray(model, dtype=float))
    m = np.asarray(mean, dtype=float)
    out = {k: np.full(M.shape[0], np.nan) for k in ('level', 'spread', 'order', 'pattern', 'error')}
    for i in range(M.shape[0]):
        ok = np.isfinite(M[i]) & np.isfinite(m)
        if ok.sum() < 2:
            continue
        a, b = M[i, ok], m[ok]
        sa, sb = float(a.std()), float(b.std())
        cov = float(np.mean((a - a.mean()) * (b - b.mean())))
        order2 = max(2.0 * sa * sb - 2.0 * cov, 0.0)
        out['level'][i] = float(np.mean(a - b)) / unit
        out['spread'][i] = abs(sa - sb) / unit
        out['order'][i] = float(np.sqrt(order2)) / unit
        out['pattern'][i] = float(np.sqrt((sa - sb) ** 2 + order2)) / unit
        out['error'][i] = float(np.sqrt(np.mean((a - b) ** 2))) / unit
    return out


def part_split(fly_parts: Mapping[str, pd.DataFrame], model_parts: Mapping[str, pd.DataFrame], odors: Sequence[str],
               fly_weights: Optional[np.ndarray] = None, whole: bool = False, mode: str = 'own') -> pd.DataFrame:
    """A part of a reading's odors read with the split kept: E152's `part_view` (strength, sharing, and breadth on the
    whole panel) and, per sharing part, its terms (`split_terms`) against the flies' mean (`fly_weights` a half's) in
    the part's one-fly units of all the flies on the part; 'level' and 'pattern' the root mean square over the two
    sharing parts. Rows as `model_parts`'."""
    views = ('strength', 'sharing') + (('breadth',) if whole else ())
    pv = P.part_view(fly_parts, model_parts, odors, views=views, mode=mode, fly_weights=fly_weights, whole=whole)
    out = pv.errors.copy()
    lv, pt = [], []
    for q in SHARING_PARTS:
        if q not in pv.views:
            continue
        M = P.restrict(model_parts[q], q, odors, mode).reindex(columns=pv.mean[q].index)
        t = split_terms(M.to_numpy(dtype=float), pv.mean[q].to_numpy(dtype=float), pv.units[q])
        for k, v in t.items():
            out[f'{q}:{k}'] = v
        lv.append(t['level'] ** 2)
        pt.append(t['pattern'] ** 2)
    if lv:
        out['level'] = np.sqrt(np.mean(lv, axis=0))
        out['pattern'] = np.sqrt(np.mean(pt, axis=0))
    return out


_C: Dict[object, object] = {}


def split_errors(reading: str, odors: Sequence[str], half: str = 'all', mode: str = 'own', once: bool = False
                 ) -> pd.DataFrame:
    """Every saved row's split on a part of a reading's odors (`part_split`), indexed (name, wiring): E152's saved
    per-pair parts (E148's at megamat with E149's picks from E152's part B's views, E152's part A views at the held-out
    somata), against all the flies or a half's own reading ('sub:<indices>'; 'e136_a' / 'e136_b' at megamat), or read
    `once` (all the flies' rows against the half's mean)."""
    key = ('split', reading, tuple(odors), half, mode, once)
    if key in _C:
        return _C[key]
    rd = P.READINGS[reading]
    if reading == 'megamat/stage_error':
        raise ValueError('the stage error has no split of its own: read each stage')
    if rd.panel == 'megamat' and str(half).startswith('e136_'):
        half = P.sub_name(G3._split(rd.stage)[str(half)[5:]])
    t = P.table_of(reading)
    frames = [(t, False)]
    if rd.panel == 'megamat':
        x = G3.e149_tables().get(rd.stage)
        if x is not None:
            frames.append((x, True))
    out = []
    for tab, extra in frames:
        sel = tab.rows.get_level_values('half') == (P.HALF_ALL if once else str(half))
        mp = {q: df[sel] for q, df in tab.model_parts.items()}
        mp = {q: df.set_axis(df.index.droplevel('half'), axis=0) for q, df in mp.items()}
        if not len(next(iter(mp.values()))):
            continue
        whole = set(odors) == set(tab.odors)
        e = part_split(tab.fly_parts, mp, list(tab.odors) if whole else list(odors), P.half_weights(tab, half), whole,
                       mode)
        out.append(e if not extra else e[~e.index.isin(out[0].index)] if out else e)
    _C[key] = pd.concat(out)
    return _C[key]


# ---------------------------------------------------------------------------
# the gates

ADOPTED = 'strength'
E153_GATES: Tuple[str, ...] = G3.GATES
NEW_GATES: Tuple[str, ...] = ('strength_pattern', 'strength_level')
BESIDE_GATES: Tuple[str, ...] = ('pattern', 'level', 'strength_breadth')
GATES: Tuple[str, ...] = E153_GATES + NEW_GATES + BESIDE_GATES
GATE_NAMES: Dict[str, str] = {**G3.GATE_NAMES, 'strength_pattern': 'strength with the pattern of sharing',
                              'strength_level': 'strength with the level of sharing',
                              'pattern': 'the pattern of sharing alone', 'level': 'the level of sharing alone',
                              'strength_breadth': 'strength with breadth'}
GATE_COLUMNS: Dict[str, Tuple[str, ...]] = {
    'strength': ('strength',), 'strength_sharing': ('strength', 'sharing'), 'sharing': ('sharing',),
    'strength_pattern': ('strength', 'pattern'), 'strength_level': ('strength', 'level'), 'pattern': ('pattern',),
    'level': ('level',), 'strength_breadth': ('strength', 'breadth')}
WITHOUT_STRENGTH: Tuple[str, ...] = ('sharing', 'pattern', 'level')     # "sharing at strength's cost" is marked


def gate_views(gate: str) -> Tuple[str, ...]:
    """The columns a gate reads (of `split_errors` or `reread_split`)."""
    return GATE_COLUMNS[gate]


def gate_error(errors: pd.DataFrame, gate: str) -> pd.Series:
    """A gate's error from a table with its columns: the root mean square of the gate's columns."""
    cols = gate_views(gate)
    missing = [c for c in cols if c not in errors.columns]
    if missing:
        raise KeyError(f'{gate}: no {missing} in the errors')
    return pd.Series(np.sqrt(np.mean([errors[c].to_numpy(dtype=float) ** 2 for c in cols], axis=0)),
                     index=errors.index, name=gate)


def gate_errors(reading: str, odors: Sequence[str], half: str = 'all', gate: str = ADOPTED, mode: str = 'own'
                ) -> pd.Series:
    """Every saved row's error under a gate on a part of a reading's odors, indexed (name, wiring)."""
    return gate_error(split_errors(reading, odors, half, mode), gate)


# ---------------------------------------------------------------------------
# the classes under a gate (E153's lock's, with the gate's error)

def class_records(tables: Optional[Mapping[str, dict]] = None) -> List['B.ClassRecord']:
    return G3.class_records(tables)


def gate_source(gate: str):
    """E152's part B's `Source`, its errors under `gate` (`gate_errors`)."""
    import dataclasses
    key = ('src', gate)
    if key not in _C:
        base = G3.gate_source(ADOPTED)

        def errors(reading: str, odors: Tuple[str, ...], half: str, mode: str) -> pd.Series:
            try:
                return gate_errors(reading, odors, half, gate, mode)
            except FileNotFoundError:
                return pd.Series(dtype=float, index=pd.MultiIndex.from_tuples([], names=['name', 'wiring']))
        _C[key] = dataclasses.replace(base, errors=errors)
    return _C[key]


def values_under(gate: str, assign: Optional[Mapping[str, Tuple[str, ...]]] = None, src=None) -> 'B.Values':
    return B.compute_values(src if src is not None else gate_source(gate), dict(assign or {}), 'own', 'saved')


def wording(cls: str, gate: str) -> str:
    """A class's wording under a gate: as scored under the adopted gate; under another a conditional."""
    if gate == ADOPTED:
        return str(cls)
    g = GATE_NAMES[gate]
    special = {'holds': f'would hold under {g}', 'megamat only': f'would be megamat only under {g}',
               'does not improve': f'would not improve under {g}', 'no class': f'would have no class under {g}'}
    return special.get(str(cls), f'would be "{cls}" under {g}')


def classify(gate: str, record: 'B.ClassRecord', values: 'B.Values',
             strength_values: Optional['B.Values'] = None) -> dict:
    """One class under a gate: E153's `classify` rule (E152's part B's `reclass_on` on the gate's values; no
    permuted-control condition under a gate other than the adopted one, marked; "sharing at strength's cost" under a
    gate without strength, from `strength_values`)."""
    import dataclasses
    rec = dict(record.rec)
    marks = []
    if gate != ADOPTED and rec.get('control_fall') is not None:
        rec['control_fall'] = None
        marks.append(f'no control fit under {GATE_NAMES[gate]}')
    cr = dataclasses.replace(record, rec=rec)
    res = B.reclass_on(cr, values)
    cost = []
    if gate in WITHOUT_STRENGTH and strength_values is not None and 'stages' in rec:
        M, Mb = strength_values.mega[cr.half], strength_values.mega[B.SPREAD_HALF]
        for st, sc in rec['stages'].items():
            c = B._read_cmp(M[st], cr.name, FAMILY, sc, cr.wirings, False, Mb[st])
            if c is not None and c.get('complete') and c.get('worse_than_spread'):
                cost.append(st)
        if cost:
            marks.append("sharing at strength's cost")
    return dict(res, gate=gate, wording=wording(res['cls'], gate), marks=list(res.get('marks') or []) + marks,
                sharing_at_strength_cost=cost)


def classes(gate: str, values: 'B.Values', strength_values: Optional['B.Values'] = None,
            records: Optional[Sequence['B.ClassRecord']] = None) -> pd.DataFrame:
    """Every class record under a gate (`classify`): E153's `classes` columns."""
    rows = []
    for cr in (records if records is not None else class_records()):
        r = classify(gate, cr, values, strength_values)
        row = dict(key=f'{cr.key}__{gate}'.replace(':', '_').replace('.', 'p').lower(), table=cr.table, arm=cr.arm,
                   name=cr.name, gate=gate, cls_scored=cr.cls_scored, cls=r['cls'], wording=r['wording'],
                   fall=r.get('fall'), stage_worse=';'.join(r.get('stage_worse') or []),
                   guard_worse=';'.join(r.get('guard_worse') or []), panel_worse=';'.join(r.get('panel_worse') or []),
                   reasons=';'.join(str(x) for x in r.get('reasons') or []), marks=';'.join(r.get('marks') or []),
                   sharing_at_strength_cost=';'.join(r.get('sharing_at_strength_cost') or []))
        for what, c in (r.get('comps') or {}).items():
            if isinstance(c, dict):
                for f in ('change', 'se', 'spread', 'bar', 'improves', 'worse_than_spread'):
                    row[f'{what}:{f}'] = c.get(f)
        rows.append(row)
    return pd.DataFrame(rows)


def megamat_stage_error(gate: str, half: str, names: Optional[Sequence[str]] = None,
                        wirings: Sequence[str] = T_WIRINGS, odors: Optional[Sequence[str]] = None) -> pd.Series:
    """Each setting's megamat stage error under a gate against half 'a' or 'b' of E136's split by its own reading (the
    root mean square over the four stages of each stage's error under the gate), the mean over `wirings`."""
    per = []
    for st in STAGES:
        od = tuple(P.reading_odors(f'megamat/{st}')) if odors is None else tuple(odors)
        per.append(gate_errors(f'megamat/{st}', od, f'e136_{half}', gate))
    idx = per[0].index
    for x in per[1:]:
        idx = idx.intersection(x.index, sort=False)
    df = pd.Series(np.sqrt(np.mean([x.loc[idx].to_numpy() ** 2 for x in per], axis=0)), index=idx).rename('v')
    df = df.reset_index()
    df.columns = ['name', 'wiring', 'v']
    return P.setting_values(df, 'v', list(dict.fromkeys(df['name'])) if names is None else list(names), wirings)


# ---------------------------------------------------------------------------
# the levels (viki's) and the re-read with the split kept (hal's)

def setting_levels(reading: str, part: str = 'sharing/who', half: str = 'all') -> pd.Series:
    """Each saved row's mean distance over the pairs of a sharing part (the raw level, before the flies' mean is taken
    off), indexed (name, wiring)."""
    t = P.table_of(reading)
    sel = t.rows.get_level_values('half') == str(half)
    x = t.model_parts[part][sel]
    return pd.Series(x.mean(axis=1, skipna=True).to_numpy(), index=x.index.droplevel('half'), name=part)


def fly_levels(reading: str, part: str = 'sharing/who') -> pd.Series:
    """Each fly's mean distance over the pairs of a sharing part (its raw level)."""
    t = P.table_of(reading)
    return t.fly_parts[part].mean(axis=1, skipna=True).rename(part)


def fly_split(reading: str) -> pd.DataFrame:
    """One fly against the others by term: per fly and sharing part, the split of its entries against the mean of the
    other flies, in all the flies' one-fly unit."""
    from kcq import population_fit as PF
    t = P.table_of(reading)
    rows = []
    for q in SHARING_PARTS:
        A = t.fly_parts[q].to_numpy(dtype=float)
        unit = PF._one_fly_unit(A)
        others = A - PF._loo_diffs(A)
        for i, f in enumerate(t.flies):
            tt = split_terms(A[i:i + 1], others[i], unit)
            rows.append(dict(reading=reading, fly=f, part=q, **{k: float(v[0]) for k, v in tt.items()}))
    return pd.DataFrame(rows)


def reread_split(run, wiring: str, reading: str, odors: Sequence[str], half: Optional[Sequence[int]] = None
                 ) -> Dict[str, float]:
    """A saved run re-read on a part of a held-out reading's odors (E152's re-read reading, mode 'part': the flies'
    curve and noise set on the part) with the split kept: the views' errors and the split's columns of `part_split`.
    The read is E152's `reread` itself; the reference is rebuilt as it builds it (the reading's flies on the part, a
    half's part in all the flies' units), so the split is taken on the read's own views."""
    views, sc = P.reread(run, wiring, reading, list(odors), half=half, mode='part')
    ref = reread_reference(reading, odors, half)
    out = dict(strength=sc.views.get('strength'), sharing=sc.views.get('sharing'), breadth=sc.views.get('breadth'),
               all=sc.error)
    lv, pt = [], []
    for q in SHARING_PARTS:
        if q not in views or q not in ref.mean:
            continue
        m = ref.mean[q]
        t = split_terms(views[q].reindex(m.index).to_numpy(dtype=float)[None, :], m.to_numpy(dtype=float),
                        float(ref.one_fly[q]))
        for k, v in t.items():
            out[f'{q}:{k}'] = float(v[0])
        lv.append(t['level'][0] ** 2)
        pt.append(t['pattern'][0] ** 2)
    if lv:
        out['level'], out['pattern'] = float(np.sqrt(np.mean(lv))), float(np.sqrt(np.mean(pt)))
    return out


def reread_reference(reading: str, odors: Sequence[str], half: Optional[Sequence[int]] = None):
    """The reference E152's `reread` scores a part against (built as it builds it), cached."""
    from experiments import E134_population_baseline as Bp
    from kcq import population_fit as PF
    key = ('rref', reading, tuple(odors), None if half is None else tuple(int(i) for i in half))
    if key not in _C:
        rd = P.READINGS[reading]
        if rd.panel == 'validation2':
            s = reading.split('/')[1]
            full = P.E151.set_reference(s, list(odors))
            names = None if half is None else [P.E151.set_flies(s)[int(i)] for i in half]
        else:
            fp, have = Bp.fly_side_read(P.E150.panel_population(rd.key))
            od = [o for o in odors if o in set(have)]
            full = PF.fly_reference(fp, od, Bp.breadth_edges(len(od)))
            allf = P.E150.panel_flies(rd.key)
            names = None if half is None else [allf[int(i)] for i in half]
        _C[key] = full if names is None else PF.subset_reference(full, names, keep_units=True)
    return _C[key]


# ---------------------------------------------------------------------------
# folders and the lock

DIRS: Dict[str, Path] = {}


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


def results_dir() -> Path:
    """<shared>/results/E154_sharing_level_pattern/ (created); DIRS['results'] in tests."""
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


def lock_contents() -> dict:
    raise NotImplementedError


def part_lock() -> dict:
    raise NotImplementedError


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


# ---------------------------------------------------------------------------
# the parts

def part_step0() -> dict:
    raise NotImplementedError


def part_step1() -> dict:
    raise NotImplementedError


def part_step3() -> dict:
    raise NotImplementedError


def part_score() -> dict:
    raise NotImplementedError


PARTS: Tuple[str, ...] = ('lock', 'step0', 'step1', 'step3', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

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
  and per sharing part '<part>:level' (signed), ':spread', ':order', ':pattern', ':error' (from the split) and ':saved'
  (the part's error as E152's part_view gives it).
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
        out[f'{q}:saved'] = pv.views[q].to_numpy(dtype=float)       # the part's error as part_view gives it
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
    off), indexed (name, wiring). At megamat E149's picks are added from E152's part B's views, as `split_errors` adds
    them (E148's views lack them); a row already in E148's views is kept from there."""
    rd = P.READINGS[reading]
    frames = [P.table_of(reading)]
    if rd.panel == 'megamat':
        x = G3.e149_tables().get(rd.stage)
        if x is not None:
            frames.append(x)
    out = []
    for tab in frames:
        sel = tab.rows.get_level_values('half') == str(half)
        x = tab.model_parts[part][sel]
        s = pd.Series(x.mean(axis=1, skipna=True).to_numpy(), index=x.index.droplevel('half'), name=part)
        out.append(s if not out else s[~s.index.isin(out[0].index)])
    return pd.concat(out).rename(part)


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


# ---------------------------------------------------------------------------
# the lock's definitions

ENTRY = 'experiment_priorities.md item E154 (proposed and moved by viki 2026-11-29 16:56)'
OUTCOME_RECORDS: Dict[str, str] = {'F314': 'E139_F_inhadd314', 'D1.8': 'E141_D1.8_inhadd1000'}
FIXED_SCALE_TABLES: Tuple[str, ...] = ('E139', 'E141')
SOMA_READINGS: Tuple[str, ...] = ('megamat/kc_soma', 'validation2/k', 'cmix', 'apl16/on', 'apl16/off')
ONE_SIDED_READINGS: Tuple[str, ...] = ('megamat/pn_dendrite', 'megamat/pn_bouton', 'megamat/kc_claw', 'megamat/kc_soma',
                                       'validation2/k', 'cmix', 'apl16/on', 'apl16/off')
LEVELS_SHARE = 2.0 / 3.0
RULE2 = 0.8
IDENTITY_TOL, DECOMP_TOL, PROBE_TOL = 1e-9, 1e-12, 6e-4
FLY02 = '2023-04-15__fly02__megamat1'  # the claw fly E153's holds turn on first (outcome (i), hal's), E148's name
DEFINITIONS: Dict[str, str] = {
    'split': "of a sharing part: with d the model's entries minus the flies' mean over the pairs both define, the level "
             "is mean(d) with its sign, the spread |sd_model - sd_flies| and the order sqrt(2 sd_model sd_flies (1 - "
             "r)) (sd over those pairs with ddof 0, r their Pearson correlation), each over the part's one-fly unit as "
             "scored (all the reading's flies on the part); the pattern is sqrt(spread^2 + order^2); level^2 + "
             "pattern^2 is the part's error^2 (`split_terms`)",
    'at_a_reading': "a megamat stage or a held-out soma reading: the level of sharing and the pattern of sharing are each "
                    "the root mean square over the two sharing parts (who responds, how strongly), so that their "
                    "squares sum to the squared sharing error; the signed level of each part is kept beside",
    'gates': "as adopted: strength by odor; E153's: strength with sharing and sharing alone; new: strength with the "
             "pattern of sharing (the root mean square of the strength error and the pattern of sharing) and strength "
             "with the level of sharing; beside: the pattern alone, the level alone and, read once, strength with "
             "breadth (GATE_COLUMNS)",
    'class_under_a_gate': "E153's lock's: E136's classes read where E136 reads them (E152's part B's records: on T, "
                          "megamat against the record's read half of the first fit's split by that half's own reading, "
                          "each held-out panel against all its flies), every value, change, spread, standard error and "
                          "bar in the gate's error, the megamat stage error under a gate the root mean square over the "
                          "four stages of each stage's error under the gate; kept as scored: the guard on all views, "
                          "the bands, the bounds, the fixed reasons and E139's price; under a gate other than the "
                          "adopted one no permuted-control condition, marked; under a gate without strength (sharing "
                          "alone, the pattern alone, the level alone) the mark \"sharing at strength's cost\"",
    'spreads_through_the_flies': SPREADS_RULE,
    'odors': "E152's draws (one odor left out, one panel at a time, and the 200 two-thirds draws); megamat from E148's "
             "saved per-pair parts; the held-out somata from the saved runs read again on each part with the split "
             "kept (`reread_split`; hal's step 4)",
    'one_sided': "a reading and a sharing part: every saved setting's level (E143's 23 at megamat's stages, E150's 27 at "
                 "the held-out somata) has one sign on every wiring on which its rows are saved, against all the flies "
                 "(all eight wirings) and against both halves of every saved split of the reading's flies (each half "
                 "by its own reading: at megamat E136's split at the PN stages and all three splits at the claws and "
                 "somata; at the held-out somata every split, on T); a reading is one-sided where both its parts are",
    'the_levels': "the level's (a setting's gain on sharing at a reading): with the fall of the squared sharing error "
                  "the family's mean over T minus the setting's, and likewise the squared level, the fall is positive "
                  f"and the level's fall is {LEVELS_SHARE:.4g} or more of it",
    'margins': "the level expected from the margins (viki's step 2): for a table of responders, units by odors, the "
               "mean level over 200 shuffles that keep each unit's number of odors and each odor's number of "
               "responders; what is left is the level beyond the margins",
    'rule2': "step 3, per gate (E153's): the megamat stage error over E143's 19 and 23 between the two halves of E136's "
             "split; megamat's claws and somata over the 19 and 23 between the halves of all three splits; each "
             "held-out reading over the 27 and over the nine between the halves of every split of its flies (each half "
             "by its own reading); rho over the settings per split, 'passes' at a median of 0.8 or more",
    'odor_halves': "step 3, beside: E152's halves of megamat's odors read under the two new gates: rho over the nine "
                   "between the settings' values on the two halves of each of E152's 200 splits, all the flies, E152's "
                   "carry class, at the megamat stage error and each stage",
    'read': "none: no model is run; saved runs are read again where a saved part lacks the split (the held-out odor "
            "parts, hal's step 4) or the responders (viki's step 2)",
}
CLASSES: Dict[str, str] = {
    'the_levels': DEFINITIONS['the_levels'],
    'level_is_breadths': "(viki's) a reading, on who responds: over the saved settings the rho between the level and "
                         "the level expected from the margins is 0.8 or more, and at the median setting the margins' "
                         "part is two thirds or more of the squared level error",
    'e153': "would hold under a gate, stands through the flies (the spreads recomputed per resample decide), stands "
            "through the odors, stands, megamat's pick is found again and passes rule 2: E153's, with the gate's error",
    'panels_agree': "(viki's) E150's rule, as E153's step 4 applies it",
    'no_class': 'under any gate for a setting whose identity fails, or that leaves a band as scored',
}
OUTCOMES: Dict[str, str] = {
    'a': 'Both would hold and stand (about 1 in 5).',
    'b': 'One would (about 2 in 5).',
    'c': 'Neither would (about 2 in 5).',
    'd': 'Another setting at fixed scales would hold and stand under strength with the pattern (about 1 in 2, beside).',
    'e': "The level is breadth's at megamat's somata and at two or more held-out soma readings (about 3 in 4, beside).",
    'f': 'The pattern alone passes rule 2 at every soma reading, the APL16 somata included (about 1 in 2, beside).',
    'g': 'Rule 2 under the level passes at every one-sided reading and at no other (about 3 in 4, beside).',
    'h': "The panels agree under strength with the pattern, and megamat's pick is found again (beside).",
    'i': 'The holds that turn first on 2023-04-15 fly02 under strength with sharing no longer do under strength with '
         'the pattern (about 1 in 2, beside).',
    'j': 'An identity fails (about 1 in 10, beside).',
}
OUTCOME_RULE = ("the first of (a) to (c) that applies is the outcome, read under strength with the pattern of sharing on "
                "the two settings that E153 found to hold and stand under strength with sharing (E139's F at "
                "pn_inhadd 314 and E141's D1.8); (d) to (j) beside")
LETTERS_BY_PART: Dict[str, str] = {'a': 'hal (step 4)', 'b': 'hal (step 4)', 'c': 'hal (step 4)', 'd': 'hal (step 4)',
                                   'e': 'viki (step 2)', 'f': 'step 3', 'g': 'steps 1 and 3', 'h': 'viki (step 5)',
                                   'i': 'hal (step 4)', 'j': 'step 0'}
CHANCES: Dict[str, str] = {
    'both_stand': 'about 1 in 5', 'one_stands': 'about 2 in 5', 'neither_stands': 'about 2 in 5',
    'another_holds_and_stands': 'about 1 in 2', 'level_is_breadths': 'about 3 in 4',
    'pattern_passes_rule2_everywhere': 'about 1 in 2', 'a': 'about 1 in 5', 'b': 'about 2 in 5', 'c': 'about 2 in 5',
    'd': 'about 1 in 2', 'e': 'about 3 in 4', 'f': 'about 1 in 2', 'g': 'about 3 in 4', 'h_agree': 'about 1 in 3',
    'h_pick': 'about 3 in 5', 'i': 'about 1 in 2', 'j': 'about 1 in 10',
    'strength_pattern_passes_stage_error': 'about 9 in 10', 'strength_pattern_passes_megamat_soma': 'about 1 in 4',
    'source': "the planner's chances (the entry's)"}
IDENTITIES: Dict[str, str] = {
    'e153': f"E153's 99 class rows (its step1_classes.csv under its three gates) through this module's path: the same "
            f"class and every comparison's change within {IDENTITY_TOL:g}",
    'decomposition': f"level^2 + spread^2 + order^2 against every part's saved error (E152's `part_view` per part) on "
                     f"the whole panel of every reading and every saved half, within {DECOMP_TOL:g}",
    'e148': f"E148's sharing_split.csv (its four sets of saved settings: median_a, median_b and rho per stage, part and "
            f"term, the settings read once against each half of E136's split, the level as |mean d|) within "
            f"{IDENTITY_TOL:g}",
    'probe': f"the entry's probe table (megamat against all its flies, the held-out readings against all theirs, the "
             f"family's SD over the four T wirings) within {PROBE_TOL:g} (its printed rounding)",
    'shared_responders': "on planted responder tables, the number of shared responders summed over the pairs equals "
                         "the sum over units of k(k - 1)/2, k a unit's number of odors",
}
PROBE_SETTINGS: Dict[str, str] = {'F314': 'E139:F_inhadd314', 'A1': 'E136:A1', 'F1000': 'E139:F_inhadd1000',
                                  'B': 'E139:B_inhadd1000', 'K': 'E139:K_inhadd1000', 'D1.8': 'E141:D1.8_inhadd1000',
                                  'D5.8': 'E141:D5.8_inhadd1000', 'N': 'E141:N_inhadd1000', 'G': 'E141:G_inhadd1000',
                                  'S': 'E141:S_inhadd1000'}
# the probe's table as printed: column -> (the family's value, its SD over the four T wirings, changes in PROBE_SETTINGS
# order)
PROBE_TABLE: Dict[str, Tuple[float, float, Tuple[float, ...]]] = {
    'megamat/strength': (0.919, 0.020, (-0.035, -0.102, -0.064, -0.090, -0.080, -0.100, -0.098, -0.094, -0.099, -0.088)),
    'megamat/strength_sharing': (1.066, 0.010, (-0.044, -0.060, -0.088, -0.064, -0.093, -0.062, -0.051, -0.087, -0.015,
                                                -0.090)),
    'megamat/strength_pattern': (0.952, 0.010, (-0.025, -0.056, -0.051, -0.052, -0.061, -0.057, -0.055, -0.057, -0.043,
                                                -0.054)),
    'megamat/pattern': (0.984, 0.021, (-0.015, -0.015, -0.038, -0.018, -0.044, -0.019, -0.017, -0.023, 0.007, -0.022)),
    'megamat/level': (0.677, 0.025, (-0.071, -0.032, -0.143, -0.057, -0.124, -0.035, -0.005, -0.118, 0.068, -0.140)),
    'validation2/k/strength_sharing': (1.390, 0.048, (-0.029, -0.096, -0.051, -0.021, -0.104, -0.070, -0.130, -0.124,
                                                      0.069, -0.114)),
    'validation2/k/strength_pattern': (1.262, 0.025, (-0.005, -0.087, 0.005, -0.004, -0.053, -0.052, -0.113, -0.083,
                                                      0.022, -0.104)),
    'cmix/strength_sharing': (2.256, 0.239, (0.007, -0.279, -0.005, -0.063, -0.345, -0.216, -0.307, -0.371, -0.081,
                                             -0.389)),
    'cmix/strength_pattern': (1.228, 0.110, (0.037, -0.149, 0.058, 0.013, -0.085, -0.077, -0.186, -0.155, 0.010,
                                             -0.200)),
    'apl16/on/strength_sharing': (1.061, 0.033, (0.009, 0.000, 0.041, 0.045, -0.002, 0.021, -0.002, 0.004, 0.087,
                                                 0.001)),
    'apl16/on/strength_pattern': (1.059, 0.034, (0.010, -0.003, 0.040, 0.044, -0.008, 0.019, -0.006, -0.003, 0.070,
                                                 -0.005)),
}
JUDGMENTS: Tuple[str, ...] = (
    "Readings where the entry is silent, fixed here before any statistic beyond the probe:",
    "1. The spreads through the flies are named in SPREADS_RULE (the lock's text): recomputed per resample decide, "
    "fixed at the read-once values beside, a class on which they differ a near-tie.",
    "2. 'Sharing at strength's cost' (E153's mark under sharing alone) is marked under every gate without strength: "
    "sharing alone, the pattern alone and the level alone.",
    "3. The level at a reading is the root mean square of the two parts' levels (unsigned, so its square adds to the "
    "pattern's); each part's signed level is kept beside and decides 'one-sided'.",
    "4. 'One-sided' is read per reading and part on the saved settings that each reading's views hold (E143's 23 at "
    "megamat, E150's 27 at the held-out somata), on the wirings and halves the views save (DEFINITIONS 'one_sided'); a "
    "reading is one-sided where both its parts are.",
    "5. 'The level's' is read on the mean over T of the squared errors (the falls of the squared sharing error and of "
    "the squared level from the family's), at the record's read half at megamat and against all the flies at the "
    "held-out somata; no fall, no class.",
    "6. The outcomes' two settings are E139's record of F at pn_inhadd 314 and E141's record of D1.8 (the records "
    "E153's steps 2 and 3 found to stand).",
    "7. (f) reads rule 2 under the pattern alone at the five soma readings (megamat's somata over E143's 19; "
    "validation2's six, the control mixtures and the APL16 somata with APL on and off over the nine); the kiwi mixtures "
    "beside.",
    "8. (g) reads rule 2 under the level alone at megamat's claws and somata (over E143's 19) and at the four held-out "
    "soma readings (over the nine), against 'one-sided' at the same readings (both parts, DEFINITIONS 'one_sided').",
    "9. The probe's table is reproduced within its printed rounding (PROBE_TOL); its megamat columns are the megamat "
    "stage error against all the flies, the held-out columns against all their flies, each the mean over T.",
    "10. The prediction per class is mechanical: a class is predicted to hold where its stated chance is above 1 in 2, "
    "not to hold below, even at 1 in 2; the predicted outcome the most likely of (a) to (c) (ties to the first).",
)
HOLDS: Tuple[str, ...] = G3.HOLDS
REVISIONS: Tuple[dict, ...] = ()


def _frac(chance: str) -> float:
    import re
    m = re.fullmatch(r'about (\d+) in (\d+)', chance)
    return float(m.group(1)) / float(m.group(2)) if m else float('nan')


def prediction() -> dict:
    per = {}
    for k, c in CHANCES.items():
        if k == 'source':
            continue
        p = _frac(c)
        per[k] = dict(chance=c, p=p, predicted='holds' if p > 0.5 else 'even' if p == 0.5 else 'does not hold')
    return dict(per_class=per, predicted_outcome=max('abc', key=lambda x: (per[x]['p'], -'abc'.index(x))),
                rule=JUDGMENTS[10], source=CHANCES['source'])


def lock_files() -> Dict[str, Path]:
    out = dict(G3.lock_files())
    r = H.shared_dir() / 'results'
    out.update({'e153_lock': G3.LOCK_COPY, 'e153_step1_classes': r / G3.EXPERIMENT / 'step1_classes.csv',
                'e148_sharing_split': r / 'E148_megamat_other_views' / 'sharing_split.csv',
                'e148_lock': r / 'E148_megamat_other_views' / 'lock.json'})
    return out


def lock_contents() -> dict:
    """The lock's contents (the entry's definitions, before any statistic beyond the probe)."""
    from experiments import E150_heldout_panels_calyx as E150
    recs = class_records()
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, step4_module=STEP4_MODULE, steps25_module=STEPS25_MODULE,
        planner=PLANNER, host=_host(), time=_now(), commits=H.code_commits(), entry=ENTRY,
        gates=list(GATES), new_gates=list(NEW_GATES), beside_gates=list(BESIDE_GATES), adopted=ADOPTED,
        gate_names=GATE_NAMES, gate_columns={g: list(v) for g, v in GATE_COLUMNS.items()},
        without_strength=list(WITHOUT_STRENGTH), sharing_parts=list(SHARING_PARTS), terms=list(TERMS),
        spreads_rule=SPREADS_RULE, definitions=DEFINITIONS,
        records=[dict(key=cr.key, table=cr.table, arm=cr.arm, name=cr.name, half=cr.half, cls_scored=cr.cls_scored)
                 for cr in recs],
        outcome_records=OUTCOME_RECORDS, fixed_scale_tables=list(FIXED_SCALE_TABLES), soma_readings=list(SOMA_READINGS),
        one_sided_readings=list(ONE_SIDED_READINGS), fly02=FLY02,
        thresholds=dict(levels_share=LEVELS_SHARE, rule2=RULE2, identity_tol=IDENTITY_TOL, decomp_tol=DECOMP_TOL,
                        probe_tol=PROBE_TOL, stands_flies_share=G3.STANDS_FLIES_SHARE,
                        improve_se=float(B._e136().IMPROVE_SE)),
        identities=IDENTITIES, probe=dict(settings=PROBE_SETTINGS, table={k: [v[0], v[1], list(v[2])]
                                                                          for k, v in PROBE_TABLE.items()}),
        classes=CLASSES, outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE, letters_by_part=LETTERS_BY_PART,
        chances=CHANCES, prediction=prediction(), judgments=list(JUDGMENTS), holds=list(HOLDS),
        revisions=list(REVISIONS),
        calls=dict(step4=f'{STEP4_MODULE}: score_step_4(lock) -> dict', steps25=f'{STEPS25_MODULE}: '
                   'score_steps_2_5(lock) -> dict'),
        files={k: E150.file_record(v) for k, v in lock_files().items()}), default=str))


def _strip(d: Mapping) -> dict:
    return {k: v for k, v in d.items() if k not in ('time', 'host', 'commits', 'revisions')}


def stats_written() -> List[str]:
    rd = results_dir()
    found = []
    for pat in ('step*', 'prediction.json', 'classes*', 'score_*', 'provenance_*'):
        found += [str(p) for p in rd.glob(pat)]
    return sorted(found)


def part_lock() -> dict:
    """Writes the lock (results/.../lock.json and experiments/E154_lock.json, the same bytes), refusing if one exists
    with other contents (never rewritten) or any statistic has been written; then commit the copy."""
    lock = lock_contents()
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
# writing

def _write_json(path: Path, obj) -> None:
    import os
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n')
    os.replace(tmp, path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    import os
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def provenance(part: str, lock: Mapping, commits: Optional[Mapping] = None, **extra) -> None:
    _write_json(results_dir() / f'provenance_{part}.json',
                dict(part=part, script=SCRIPT, **(commits or H.code_commits()), host=_host(), time=_now(),
                     lock_sha256=lock.get('sha256'), **extra))


_key = G3._key


def _sv(e: pd.Series, names: Sequence[str], wirings: Sequence[str] = T_WIRINGS) -> pd.Series:
    df = e.rename('v').reset_index()
    df.columns = ['name', 'wiring', 'v']
    return P.setting_values(df, 'v', list(names), wirings)


# ---------------------------------------------------------------------------
# step 0: the identities

def identity_e153() -> pd.DataFrame:
    """E153's 99 class rows (its step1_classes.csv under its three gates) through this module's path: the class and
    the largest difference of any comparison's change."""
    ref = pd.read_csv(H.results_dir(G3.EXPERIMENT) / 'step1_classes.csv', float_precision='round_trip')
    recs = class_records()
    sv = values_under(ADOPTED)
    rows = []
    for g in E153_GATES:
        mine = classes(g, sv if g == ADOPTED else values_under(g), strength_values=sv, records=recs)
        r = ref[ref['gate'] == g].set_index(['table', 'arm'])
        for m in mine.to_dict('records'):
            x = r.loc[(m['table'], m['arm'])]
            cols = [c for c in mine.columns if c.endswith(':change') and c in r.columns]
            d = [_diff(float(m[c]), float(x[c])) for c in cols]
            rows.append(dict(key=_key('e153', g, m['table'], m['arm']), gate=g, record=f"{m['table']}_{m['arm']}",
                             cls=m['cls'], cls_e153=x['cls'], n_changes=len(d), max_abs_diff=max(d) if d else 0.0,
                             passed=bool(m['cls'] == x['cls'] and (not d or max(d) <= IDENTITY_TOL))))
    return pd.DataFrame(rows)


def _readings_halves() -> List[Tuple[str, str]]:
    out = []
    for r in list(P.MEGAMAT_READINGS) + list(P.HELDOUT_READINGS):
        if r == 'megamat/stage_error':
            continue
        t = P.table_of(r)
        out += [(r, h) for h in sorted(set(t.rows.get_level_values('half')))]
    return out


def identity_decomposition() -> pd.DataFrame:
    """level^2 + spread^2 + order^2 against every part's saved error (E152's part_view), whole panels, every half."""
    rows = []
    for r, h in _readings_halves():
        e = split_errors(r, P.reading_odors(r), h)
        for q in SHARING_PARTS:
            lhs = e[f'{q}:level'] ** 2 + e[f'{q}:spread'] ** 2 + e[f'{q}:order'] ** 2
            d = (lhs - e[f'{q}:saved'] ** 2).abs()
            rows.append(dict(key=_key('decomp', r, h, q), reading=r, half=h, part=q, rows=int(d.notna().sum()),
                             max_abs_diff=float(d.max())))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= DECOMP_TOL
    return out


def _diff(a: float, b: float) -> float:
    """|a - b|, 0 where both are NaN, infinite where one is."""
    if np.isnan(a) and np.isnan(b):
        return 0.0
    return float('inf') if (np.isnan(a) or np.isnan(b)) else abs(a - b)


def e148_settings_sets() -> Dict[str, List[str]]:
    """E148's design-4 sets made only of saved settings (read once): 'settings', 'settings_without_e135' and E143's two
    calyx groups."""
    from experiments import E143_megamat_fly_sampling as E143m
    return {'settings': [s.name for s in E143m.SETTINGS if s.role == 'setting'],
            'settings_without_e135': [s.name for s in E143m.SETTINGS if s.role == 'setting' and s.source != 'E135'],
            **{g: list(v) for g, v in E143m.CALYX_GROUPS.items()}}


def identity_e148() -> pd.DataFrame:
    """E148's sharing_split.csv on its sets made only of saved settings: each term's median over the set against half a
    and half b of E136's split (the settings read once against the half's mean, the level |mean d|, the mean over T)
    and their rho. Its other sets (cells' held evaluations and pools) are not in E152's saved rows and are not read."""
    ref = pd.read_csv(H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'sharing_split.csv')
    rows = []
    for k, names in e148_settings_sets().items():
        for st in STAGES:
            r = f'megamat/{st}'
            hv = G3._split(st)
            terms = {hn: split_errors(r, P.reading_odors(r), P.sub_name(hv[hn]), once=True) for hn in ('a', 'b')}
            for q in SHARING_PARTS:
                for term in ('level', 'spread', 'order'):
                    x = ref[(ref['stage'] == st) & (ref['part'] == q) & (ref['set'] == k) & (ref['term'] == term)]
                    if not len(x):
                        continue
                    x = x.iloc[0]
                    va = _sv(terms['a'][f'{q}:{term}'].abs(), names)
                    vb = _sv(terms['b'][f'{q}:{term}'].abs(), names)
                    got = dict(median_a=float(va.median()), median_b=float(vb.median()), rho=P.E150._rho(va, vb))
                    d = max(_diff(got[c], float(x[c])) for c in ('median_a', 'median_b', 'rho'))
                    rows.append(dict(key=_key('e148', k, st, q, term), set=k, stage=st, part=q, term=term, **got,
                                     e148_median_a=float(x['median_a']), e148_median_b=float(x['median_b']),
                                     e148_rho=float(x['rho']), max_abs_diff=d))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def megamat_all(gate: str, names: Sequence[str]) -> Tuple[pd.Series, pd.DataFrame]:
    """The megamat stage error under a gate against all the flies: each setting's mean over T, and the per-wiring
    values (rows name, wiring, v)."""
    per = [gate_errors(f'megamat/{st}', P.reading_odors(f'megamat/{st}'), P.HALF_ALL, gate) for st in STAGES]
    idx = per[0].index
    for x in per[1:]:
        idx = idx.intersection(x.index, sort=False)
    e = pd.Series(np.sqrt(np.mean([x.loc[idx].to_numpy() ** 2 for x in per], axis=0)), index=idx)
    df = e.rename('v').reset_index()
    df.columns = ['name', 'wiring', 'v']
    return P.setting_values(df, 'v', list(names)), df


def identity_probe() -> pd.DataFrame:
    """The entry's probe table: per column the family's value, its SD over the four T wirings (ddof 1) and each
    setting's change (the mean over T of the setting minus the family on the same wiring), against the printed values."""
    names = ['family'] + list(PROBE_SETTINGS.values())
    rows = []
    for col, (fam, sd, changes) in PROBE_TABLE.items():
        parts = col.split('/')
        gate = parts[-1]
        reading = '/'.join(parts[:-1])
        if reading == 'megamat':
            vals, df = megamat_all(gate, names)
        else:
            e = gate_errors(reading, P.reading_odors(reading), P.HALF_ALL, gate)
            vals = _sv(e, names)
            df = e.rename('v').reset_index()
            df.columns = ['name', 'wiring', 'v']
        f = df[(df['name'] == 'family') & df['wiring'].isin(list(T_WIRINGS))]['v'].to_numpy(dtype=float)
        got = [('family', float(vals['family']), fam), ('family_sd_t', float(np.std(f, ddof=1)), sd)]
        got += [(k, float(vals[n] - vals['family']), c) for (k, n), c in zip(PROBE_SETTINGS.items(), changes)]
        for what, g, printed in got:
            rows.append(dict(key=_key('probe', col, what), column=col, what=what, here=g, printed=printed,
                             max_abs_diff=abs(g - printed)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= PROBE_TOL
    return out


def shared_responders(table: np.ndarray) -> Tuple[int, int]:
    """(the number of shared responders summed over the pairs of odors, the sum over units of k(k - 1)/2): a units x
    odors 0/1 table's two sides of the identity."""
    T = np.asarray(table, dtype=int)
    n = T.shape[1]
    lhs = int(sum(int((T[:, i] & T[:, j]).sum()) for i in range(n) for j in range(i + 1, n)))
    k = T.sum(axis=1)
    return lhs, int((k * (k - 1) // 2).sum())


def identity_shared_responders(n_tables: int = 20, seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    ok = []
    for _ in range(n_tables):
        t = (rng.random((rng.integers(5, 60), rng.integers(4, 18))) < rng.uniform(0.05, 0.6)).astype(int)
        a, b = shared_responders(t)
        ok.append(a == b)
    return dict(tables=n_tables, passed=bool(all(ok)))


def part_step0() -> dict:
    """Step 0: the prediction (prediction.json, the lock's) and the identities (step0_*.csv, step0.json)."""
    lock = require_lock()
    commits = H.code_commits()
    t0 = time.time()
    pp = results_dir() / 'prediction.json'
    if not pp.exists():
        _write_json(pp, dict(lock['prediction'], chances=lock['chances'], written=_now(), host=_host(),
                             from_lock=lock.get('sha256')))
    out = {}
    for name, fn in (('e153', identity_e153), ('decomposition', identity_decomposition), ('e148', identity_e148),
                     ('probe', identity_probe)):
        df = fn()
        _write_csv(df, f'step0_identity_{name}.csv')
        out[name] = dict(rows=int(len(df)), passed=bool(df['passed'].all()),
                         max_abs_diff=float(df['max_abs_diff'].max()) if len(df) else None,
                         failed=df.loc[~df['passed'], 'key'].tolist()[:20])
        print(f'step 0 {name}: {out[name]["passed"]} {time.time() - t0:.0f} s', flush=True)
    out['shared_responders'] = identity_shared_responders()
    e153 = pd.read_csv(results_dir() / 'step0_identity_e153.csv')
    no_class = sorted(set(e153.loc[~e153['passed'].astype(bool), 'record']))
    rec = dict(part='step0', identities=out, identity_passed=all(v.get('passed') for v in out.values()),
               no_class_records=no_class, host=_host(), time=_now(), lock_sha256=lock.get('sha256'),
               seconds=round(time.time() - t0, 1))
    _write_json(results_dir() / 'step0.json', rec)
    provenance('step0', lock, commits)
    return rec


def require_step0() -> dict:
    p = results_dir() / 'step0.json'
    if not p.exists():
        raise RuntimeError('step 0 first (--part step0)')
    return json.loads(p.read_text())


# ---------------------------------------------------------------------------
# step 1: the split, read once

STEP1_HELDOUT: Tuple[str, ...] = ('validation2/k', 'cmix', 'apl16/on', 'apl16/off')
STEP1_BESIDE: Tuple[str, ...] = ('validation2/i', 'validation2/j', 'kmix')
SPLIT_COLS: Tuple[str, ...] = tuple(f'{q}:{t}' for q in SHARING_PARTS for t in ('level', 'spread', 'order', 'pattern',
                                                                                 'error')) + ('level', 'pattern',
                                                                                              'sharing', 'strength')


def _record_names() -> List[Tuple[str, str, str, str, Tuple[str, ...]]]:
    """(record key, its megamat name, its half, its held-out name, its wirings), per class record."""
    return [(cr.key, cr.name, cr.half, cr.panel_name, tuple(cr.wirings)) for cr in class_records()]


def _mean_t(e: pd.DataFrame, name: str, col: str, sq: bool = False, wirings: Sequence[str] = T_WIRINGS) -> float:
    """The mean over `wirings` of a column (of its square) for one name (NaN unless every wiring is read)."""
    x = e.reset_index()
    x = x[(x['name'] == name) & x['wiring'].isin(list(wirings))]
    if len(x) != len(wirings):
        return np.nan
    v = x[col].to_numpy(dtype=float)
    return float(np.mean(v ** 2)) if sq else float(np.mean(v))


def split_rows() -> pd.DataFrame:
    """Every record's split at megamat's four stages (against its read half by that half's own reading, and against all
    the flies beside) and at each held-out soma reading (against all its flies; sets i and j and the kiwi mixtures
    beside): the mean over T of each part's signed level, spread, order and pattern and of the reading's level, pattern
    and sharing error, and the falls of the squared sharing error and the squared level from the family's, with "the
    level's"; the family's own rows first ('family_a', 'family_b': megamat against E136's half a and half b, the
    held-out readings once)."""
    rows = []
    recs = [(f'family_{h}', FAMILY, h, FAMILY, tuple(T_WIRINGS)) for h in ('a', 'b')] + _record_names()
    specs = [(f'megamat/{st}', against) for st in STAGES for against in ('half', 'all')]
    specs += [(r, 'all') for r in STEP1_HELDOUT + STEP1_BESIDE]
    for reading, against in specs:
        mega = reading in P.MEGAMAT_READINGS
        cache = {}
        for key, name, half, pname, wir in recs:
            if key == 'family_b' and not (mega and against == 'half'):
                continue
            h = (f'e136_{half}' if (mega and against == 'half') else P.HALF_ALL)
            if h not in cache:
                cache[h] = split_errors(reading, P.reading_odors(reading), h)
            e = cache[h]
            nm = name if mega else pname
            if not (e.index.get_level_values('name') == nm).any():
                continue
            rk = key if (mega and against == 'half') or not key.startswith('family') else 'family'
            rec = dict(key=_key('split', rk, reading, against), record=rk, name=nm, reading=reading,
                       against=against if mega else 'all', half=h)
            for c in SPLIT_COLS:
                if c in e.columns:
                    rec[c] = _mean_t(e, nm, c, wirings=wir)
            fs = _mean_t(e, FAMILY, 'sharing', True, wir) - _mean_t(e, nm, 'sharing', True, wir)
            fl = _mean_t(e, FAMILY, 'level', True, wir) - _mean_t(e, nm, 'level', True, wir)
            rec.update(fall_sharing2=fs, fall_level2=fl, share_level=fl / fs if np.isfinite(fs) and fs != 0 else np.nan,
                       the_levels=bool(np.isfinite(fs) and fs > 0 and fl >= LEVELS_SHARE * fs))
            rows.append(rec)
    return pd.DataFrame(rows)


def flies_rows() -> pd.DataFrame:
    """The flies' own split: one fly against the others by term, and each fly's level (its mean distance), per reading
    and sharing part."""
    out = []
    for r in [f'megamat/{st}' for st in STAGES] + list(STEP1_HELDOUT + STEP1_BESIDE):
        fs = fly_split(r)
        for q in SHARING_PARTS:
            lv = fly_levels(r, q)
            fs.loc[fs['part'] == q, 'mean_distance'] = fs.loc[fs['part'] == q, 'fly'].map(lv).to_numpy()
        fs['key'] = [_key('fly', x.reading, x.fly, x.part) for x in fs.itertuples()]
        out.append(fs)
    return pd.concat(out, ignore_index=True)


def one_sided_rows() -> pd.DataFrame:
    """Per reading and sharing part: the signs of every saved setting's level (E143's 23 at megamat, E150's 27 at the
    held-out somata) on every saved wiring against all the flies and against both halves of every saved split; one-sided
    where every one has one sign."""
    rows = []
    for r in ONE_SIDED_READINGS:
        names = list(P.MEGAMAT_SETTINGS) if r in P.MEGAMAT_READINGS else list(P.SETTINGS)
        t = P.table_of(r)
        halves_ = sorted(set(t.rows.get_level_values('half')) - {'own_all'})
        for q in SHARING_PARTS:
            signs = []
            for h in halves_:
                e = split_errors(r, P.reading_odors(r), h)
                x = e.reset_index()
                x = x[x['name'].isin(names)]
                signs += list(np.sign(x[f'{q}:level'].to_numpy(dtype=float)))
            s = np.asarray(signs)
            s = s[np.isfinite(s)]
            pos, neg = int((s > 0).sum()), int((s < 0).sum())
            rows.append(dict(key=_key('one_sided', r, q), reading=r, part=q, halves=len(halves_), n=int(len(s)),
                             above=pos, below=neg, one_sided=bool(len(s) and (pos == 0 or neg == 0)),
                             sign='+' if neg == 0 and pos else ('-' if pos == 0 and neg else 'both')))
    df = pd.DataFrame(rows)
    both = df.groupby('reading')['one_sided'].all().rename('reading_one_sided')
    return df.merge(both, left_on='reading', right_index=True)


def part_step1() -> dict:
    """Step 1: the split read once (step1_split.csv), the flies' own split (step1_flies.csv) and the one-sided readings
    (step1_one_sided.csv)."""
    lock = require_lock()
    require_step0()
    commits = H.code_commits()
    t0 = time.time()
    sp = split_rows()
    _write_csv(sp, 'step1_split.csv')
    fl = flies_rows()
    _write_csv(fl, 'step1_flies.csv')
    os_ = one_sided_rows()
    _write_csv(os_, 'step1_one_sided.csv')
    rec = dict(part='step1', n_split=int(len(sp)), one_sided=sorted(set(os_.loc[os_['reading_one_sided'], 'reading'])),
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'step1.json', rec)
    provenance('step1', lock, commits)
    return rec


# ---------------------------------------------------------------------------
# step 3: the classes under each gate, read once; rule 2 per gate

def step3_classes(no_class: Sequence[str] = ()) -> pd.DataFrame:
    """Every record under every gate (GATES), read once, the class as scored and the class under strength with sharing
    beside; 'no class' under every gate for a record whose identity failed in step 0 (`no_class`, 'table_arm')."""
    recs = class_records()
    sv = values_under(ADOPTED)
    out = []
    for g in GATES:
        df = classes(g, sv if g == ADOPTED else values_under(g), strength_values=sv, records=recs)
        df['fixed_scale'] = df['table'].isin(list(FIXED_SCALE_TABLES))
        out.append(df)
    df = pd.concat(out, ignore_index=True, sort=False)
    bad = df['table'].astype(str) + '_' + df['arm'].astype(str)
    df.loc[bad.isin(list(no_class)), 'cls'] = 'no class'
    df.loc[bad.isin(list(no_class)), 'reasons'] = 'its identity failed in step 0'
    df['wording'] = [wording(c, g) for c, g in zip(df['cls'], df['gate'])]
    ss = df[df['gate'] == 'strength_sharing'].set_index(['table', 'arm'])['cls']
    df['cls_strength_sharing'] = [ss.get((t, a)) for t, a in zip(df['table'], df['arm'])]
    return df


def rule2_rows() -> pd.DataFrame:
    """Rule 2 per gate (the lock's 'rule2'), E153's readings with this module's gates."""
    rows = []
    m19, m23 = list(P.MEGAMAT_SETTINGS_WITHOUT_E135), list(P.MEGAMAT_SETTINGS)
    for g in GATES:
        a = megamat_stage_error(g, 'a', m23)
        b = megamat_stage_error(g, 'b', m23)
        for sn, ns in (('megamat19', m19), ('megamat23', m23)):
            rows.append(dict(gate=g, reading='megamat/stage_error', settings=sn, split=0,
                             rho=P.E150._rho(a[ns], b[ns])))
        for st in ('kc_claw', 'kc_soma'):
            r = f'megamat/{st}'
            for i, (ha, hb) in enumerate(P.fly_splits(r)):
                va = _sv(gate_errors(r, P.reading_odors(r), P.sub_name(ha), g), m23)
                vb = _sv(gate_errors(r, P.reading_odors(r), P.sub_name(hb), g), m23)
                for sn, ns in (('megamat19', m19), ('megamat23', m23)):
                    rows.append(dict(gate=g, reading=r, settings=sn, split=i, rho=P.E150._rho(va[ns], vb[ns])))
        for r in ('validation2/k', 'cmix', 'apl16/on', 'apl16/off', 'kmix'):
            names = list(P.SETTINGS)
            for i, (ha, hb) in enumerate(P.fly_splits(r)):
                va = _sv(gate_errors(r, P.reading_odors(r), P.sub_name(ha), g), names)
                vb = _sv(gate_errors(r, P.reading_odors(r), P.sub_name(hb), g), names)
                for sn in ('all', P.NINE):
                    ns = list(P.SETTING_SETS[sn])
                    rows.append(dict(gate=g, reading=r, settings=sn, split=i, rho=P.E150._rho(va[ns], vb[ns])))
    return pd.DataFrame(rows)


def odor_halves_rows() -> pd.DataFrame:
    """E152's halves of megamat's odors under the two new gates (the lock's 'odor_halves')."""
    nine = list(P.SETTING_SETS[P.NINE])
    rows = []
    for g in NEW_GATES:
        for i, (a, b) in enumerate(P.halves('megamat/stage_error')):
            per = {}
            for side, od in (('a', a), ('b', b)):
                errs = {st: gate_errors(f'megamat/{st}', od, P.HALF_ALL, g) for st in STAGES}
                idx = errs[STAGES[0]].index
                for x in errs.values():
                    idx = idx.intersection(x.index, sort=False)
                errs['stage_error'] = pd.Series(np.sqrt(np.mean([errs[st].loc[idx].to_numpy() ** 2 for st in STAGES],
                                                                axis=0)), index=idx)
                per[side] = {k: _sv(v, nine) for k, v in errs.items()}
            for k in per['a']:
                rows.append(dict(gate=g, reading=f'megamat/{k}', split=i, rho=P.E150._rho(per['a'][k], per['b'][k])))
    return pd.DataFrame(rows)


def part_step3() -> dict:
    """Step 3: the classes under each gate read once (step3_classes.csv), rule 2 per gate (step3_rule2.csv,
    step3_rule2_summary.csv), E152's halves of megamat's odors under the new gates (step3_odor_halves*.csv)."""
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    t0 = time.time()
    cl = step3_classes(s0.get('no_class_records') or [])
    _write_csv(cl, 'step3_classes.csv')
    print(f'step 3 classes {time.time() - t0:.0f} s', flush=True)
    r2 = rule2_rows()
    _write_csv(r2, 'step3_rule2.csv')
    r2s = G3.rule2_summary(r2)
    _write_csv(r2s, 'step3_rule2_summary.csv')
    print(f'step 3 rule 2 {time.time() - t0:.0f} s', flush=True)
    oh = odor_halves_rows()
    _write_csv(oh, 'step3_odor_halves.csv')
    ohs = pd.DataFrame([dict(key=_key('odor_halves', g, r), gate=g, reading=r, **P._summary(x['rho']))
                        for (g, r), x in oh.groupby(['gate', 'reading'], sort=False)])
    _write_csv(ohs, 'step3_odor_halves_summary.csv')
    rec = dict(part='step3', n_classes=int(len(cl)), seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'step3.json', rec)
    provenance('step3', lock, commits)
    return rec


# ---------------------------------------------------------------------------
# the score

def rule2_passes(r2s: pd.DataFrame, gate: str, reading: str) -> Optional[bool]:
    """Whether a gate passes rule 2 at a reading (megamat's over E143's 19, the held-out readings over the nine)."""
    sn = 'megamat19' if reading in P.MEGAMAT_READINGS else P.NINE
    x = r2s[(r2s['gate'] == gate) & (r2s['reading'] == reading) & (r2s['settings'] == sn)]
    return bool(x['passes'].iloc[0]) if len(x) else None


def my_letters(r2s: pd.DataFrame, one_sided: pd.DataFrame, s0: Mapping) -> dict:
    """(f) the pattern alone passes rule 2 at the five soma readings; (g) rule 2 under the level passes at exactly the
    one-sided readings among megamat's claws and somata and the four held-out soma readings; (j) an identity fails."""
    f_by = {r: rule2_passes(r2s, 'pattern', r) for r in SOMA_READINGS}
    g_readings = ('megamat/kc_claw',) + SOMA_READINGS
    os_ = one_sided.drop_duplicates('reading').set_index('reading')['reading_one_sided'].to_dict()
    g_by = {r: dict(level_passes=rule2_passes(r2s, 'level', r), one_sided=bool(os_.get(r))) for r in g_readings}
    g = all(v['level_passes'] == v['one_sided'] for v in g_by.values())
    return dict(f=bool(all(v for v in f_by.values())), f_by=f_by, g=g, g_by=g_by,
                j=not bool(s0.get('identity_passed', True)))


def part_score() -> dict:
    """The classes and outcomes: (f), (g) and (j) from steps 0, 1 and 3, and with hal's `score_step_4(lock)` ((a) to
    (c), (d), (i)) and viki's `score_steps_2_5(lock)` ((e), (h)) where they exist (why recorded where not)."""
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    r2s = pd.read_csv(results_dir() / 'step3_rule2_summary.csv')
    os_ = pd.read_csv(results_dir() / 'step1_one_sided.csv')
    ml = my_letters(r2s, os_, s0)
    parts, waits = {}, {}
    for key, mod, fn in (('step4', STEP4_MODULE, 'score_step_4'), ('steps25', STEPS25_MODULE, 'score_steps_2_5')):
        if not (H.HERE / mod).exists():
            waits[key] = f'{mod} is not in this checkout yet'
            continue
        try:
            import importlib
            parts[key] = getattr(importlib.import_module(mod[:-3].replace('/', '.')), fn)(lock)
        except Exception as e:          # the other hosts' parts; recorded, this module's letters stand
            waits[key] = f'{type(e).__name__}: {e}'
    hal = list((parts.get('step4') or {}).get('outcomes') or [])
    viki = list((parts.get('steps25') or {}).get('outcomes') or [])
    first = next((x for x in hal if x in 'abc'), None)
    beside = [x for x in 'defghij' if (x in hal and x in 'di') or (x in viki and x in 'eh') or
              (x == 'f' and ml['f']) or (x == 'g' and ml['g']) or (x == 'j' and ml['j'])]
    letters = ([first] if first else []) + beside
    rec = dict(mine=ml, step4=parts.get('step4'), steps25=parts.get('steps25'), waits=waits, first_of_a_to_c=first,
               outcomes=letters, outcome_text={x: OUTCOMES[x] for x in letters}, time=_now(), host=_host(),
               lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'classes.json', rec)
    provenance('score', lock, commits)
    return dict(outcomes=letters, first=first, waits=waits)


PARTS: Tuple[str, ...] = ('lock', 'step0', 'step1', 'step3', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

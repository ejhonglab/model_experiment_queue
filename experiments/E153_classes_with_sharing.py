#!/usr/bin/env python3
"""E153, the classes since the fit of all megamat stages read under strength with sharing and under sharing alone,
through the flies' and the odors' sampling (experiment_priorities.md, E153; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-29 14:46; moved in by viki under the idle-host rule 2026-11-29 15:05;
disco's parts claimed 2026-11-29 15:06: the lock, the stub, steps 0 and 1, the score and the write-up; hal's: steps 2
and 3, experiments/E153_classes_resampled.py; viki's: steps 4 and 5, experiments/E153_megamat_pick.py). No simulation,
no fit, no gate adopted: strength by odor alone chooses and gates, and the classes as scored stand. A class under a gate
other than the adopted one is written "would hold under ..." and the like, in every table and in the note.

The interface for hal's and viki's parts (every name below is in this module):
- The gates (GATES, the adopted one first): 'strength' (as adopted, the identity), 'strength_sharing' (the root mean
  square of the strength error and the sharing error: E134's two-view error, E148's L1), 'sharing' (the sharing error
  alone); beside, step 1 only, 'all' (E148's L2: the three views, the PN dendrites on four with the matrix).
  `gate_views(gate)` (the views a gate reads), `gate_error(errors, gate)` (a gate's error from a DataFrame with a
  column per view, e.g. disco's E152 `rows_errors(...)`, `part_view(...).errors` or a re-read's rows), `gate_errors(reading,
  odors, half='all', gate=..., mode='own')` (every saved row's error under the gate on a part of a reading's odors,
  indexed (name, wiring): E152's `rows_errors` with E149's picks at megamat from E152's part B's saved views).
- The settings and their records: `class_records()` (E152's part B's: E136's five arms, E139's eight settings, E141's
  read doses and forms, E145's cells, E149's five picks; each with its table, arm, names at megamat and at the held-out
  somata, its read wirings and half, and its record as scored); KIWI_BESIDE (the kiwi mixtures enter no class).
- The values a class reads, under a gate: `gate_source(gate)` (E152's part B's `Source` with its errors under the
  gate) and `values_under(gate, assign=None, src=None)` (E152's part B's `Values`: megamat's four stages against each
  half of E136's split by its own reading, the megamat stage error the root mean square over the four stages of each
  stage's error under the gate, the held-out readings against all their flies; `assign` a part of each reading's odors,
  default the whole panels). hal's resamples and draws build their own `Values` (the same fields) and pass them in.
- The classes under a gate: `classes(gate, values, strength_values=None, records=None) -> DataFrame` (one row per class
  record: key, table, arm, name, cls_scored, cls under the gate, its wording `wording(cls, gate)` ("would hold under
  strength with sharing", ...), fall, every comparison's change, se, spread and bar in the gate's error, the lists of
  the ladder, the marks). E136's ladder (E152's part B's `reclass_on`) with: the guard, bands, bounds, the fixed
  reasons and E139's price kept as scored; under a gate other than the adopted one no permuted-control condition (no
  control fit was made under another loss; marked 'no control fit under <gate>'); under sharing alone the mark
  "sharing at strength's cost" where a stage's strength error rises by more than its own spread (`strength_values`, the
  adopted gate's `Values` on the same part, needed for it). `classify(gate, record, values, strength_values=None)` is
  the same for one record.
- Megamat's stage error under a gate: `megamat_stage_error(gate, half, names=None, wirings=T_WIRINGS, odors=None)` ->
  Series (each setting's mean over `wirings` of its megamat stage error under the gate against half 'a' or 'b' of
  E136's split by that half's own reading; `odors` a part of megamat's 17), viki's pick.
- Folders: `results_dir()` (<shared>/results/E153_classes_with_sharing/), `local_dir(part='')`; `require_lock()` (the
  committed lock, its files checked; PermissionError before it).
- The score's calls: hal's `experiments/E153_classes_resampled.py` `score_steps_2_3(lock) -> dict` (outcomes among (a),
  (b), (d), (e), (g)) and viki's `experiments/E153_megamat_pick.py` `score_steps_4_5(lock) -> dict` (outcome (f)), each
  with 'outcomes' and its tables; `--part score` records why where a module is missing.

Design (the entry's): step 0 (`--part step0`: the identities and the prediction per class); step 1 (`--part step1`:
the classes under each gate read once, with rule 2 per gate); steps 2 and 3 (hal's), 4 and 5 (viki's); the score
(`--part score`); the write-up tables (analyses/E153_writeup_tables.py, a `key` column of ASCII row names everywhere).

Holds (CLAUDE.md, the entry): nothing run, fitted, searched or weighted; no gate adopted, no setting chosen by any panel
under any gate, no class as scored changed; validation2 read as a held-out panel, nothing chosen from E138's readings of
it; Pratyush's hemibrain only; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat
flies; Yang's processed products only.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E153_classes_with_sharing --part lock     # then commit experiments/E153_lock.json
    ./venv/bin/python -u -m experiments.E153_classes_with_sharing --part step0
    ./venv/bin/python -u -m experiments.E153_classes_with_sharing --part step1
    ./venv/bin/python -u -m experiments.E153_classes_with_sharing --part score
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
from kcq import harness as H

EXPERIMENT = 'E153_classes_with_sharing'
SCRIPT = 'experiments/E153_classes_with_sharing.py'
STEPS_23_MODULE = 'experiments/E153_classes_resampled.py'
STEPS_45_MODULE = 'experiments/E153_megamat_pick.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E153_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 14:46'
S_WIRINGS, T_WIRINGS, WIRINGS = P.S_WIRINGS, P.T_WIRINGS, P.WIRINGS
STAGES: Tuple[str, ...] = P.MEGAMAT_STAGES
FAMILY = B.FAMILY

# ---------------------------------------------------------------------------
# the gates

ADOPTED = 'strength'
GATES: Tuple[str, ...] = ('strength', 'strength_sharing', 'sharing')
GATE_ALL = 'all'                                   # beside, step 1 only (E148's L2)
GATE_NAMES: Dict[str, str] = {'strength': 'strength by odor (as adopted)', 'strength_sharing': 'strength with sharing',
                              'sharing': 'sharing alone', 'all': 'all three views'}
KIWI_BESIDE = 'kmix'


def gate_views(gate: str) -> Tuple[str, ...]:
    """The views a gate reads ('all': strength, sharing and breadth)."""
    return {'strength': ('strength',), 'strength_sharing': ('strength', 'sharing'), 'sharing': ('sharing',),
            'all': ('strength', 'sharing', 'breadth')}[gate]


def gate_error(errors: pd.DataFrame, gate: str) -> pd.Series:
    """A gate's error from a table with one column per view (each in its one-fly units): the root mean square of the
    gate's views (strength with sharing: E134's two-view error; 'all' the three views, E148's L2 where the matrix view
    is not given)."""
    vs = gate_views(gate)
    missing = [v for v in vs if v not in errors.columns]
    if missing:
        raise KeyError(f'{gate}: no {missing} in the errors')
    return pd.Series(np.sqrt(np.mean([errors[v].to_numpy(dtype=float) ** 2 for v in vs], axis=0)), index=errors.index,
                     name=gate)


def gate_errors(reading: str, odors: Sequence[str], half: str = 'all', gate: str = ADOPTED, mode: str = 'own'
                ) -> pd.Series:
    """Every saved row's error under a gate on a part of a reading's odors, indexed (name, wiring): E152's
    `rows_errors` on the gate's views (E148's settings views at megamat, E152's part A views at the held-out somata),
    E149's picks at megamat from E152's part B's saved views beside."""
    vs = list(gate_views(gate))
    key = ('gerr', reading, tuple(odors), half, gate, mode)
    if key not in _C:
        e = P.rows_errors(reading, list(odors), half=half, views=tuple(vs), mode=mode)
        rd = P.READINGS[reading]
        if rd.panel == 'megamat':
            t = e149_tables().get(rd.stage)
            if t is not None:
                h = P.sub_name(_split(rd.stage)[half[5:]]) if str(half).startswith('e136_') else half
                x = _table_views(t, odors, h, vs, mode)
                e = pd.concat([e, x[~x.index.isin(e.index)]])
        _C[key] = gate_error(e, gate)
    return _C[key]


_C: Dict[object, object] = {}


def _split(stage: str) -> Dict[str, Tuple[int, ...]]:
    """E136's split of a megamat stage's flies: {'a': its fit half, 'b': its held-out half} (index tuples)."""
    from experiments import E143_megamat_fly_sampling as E143m
    fit, held = E143m.e136_split(len(P.reading_flies(f'megamat/{stage}')))
    return {'a': tuple(sorted(fit)), 'b': tuple(sorted(held))}


def e149_tables() -> Dict[str, 'P.Table']:
    """E149's picks' megamat parts (E152's part B's saved views of their runs, every view) as Tables per stage."""
    if 'e149' not in _C:
        picks = (B.load_tables().get('E149') or {}).get('picks') or {}
        v = B.e149_megamat_views(picks)
        _C['e149'] = {st: B.views_table(v, st) for st in STAGES}
    return _C['e149']


def _table_views(t: 'P.Table', odors: Sequence[str], half: str, views: Sequence[str], mode: str) -> pd.DataFrame:
    sel = t.rows.get_level_values('half') == str(half)
    mp = {q: df[sel] for q, df in t.model_parts.items()}
    mp = {q: df.set_axis(df.index.droplevel('half'), axis=0) for q, df in mp.items()}
    whole = set(odors) == set(t.odors)
    vs = [v for v in views if v != 'breadth' or whole]
    return P.part_view(t.fly_parts, mp, list(t.odors) if whole else list(odors), views=vs, mode=mode,
                       fly_weights=P.half_weights(t, half), whole=whole).errors


# ---------------------------------------------------------------------------
# the settings, the values and the classes under a gate

def class_records(tables: Optional[Mapping[str, dict]] = None) -> List['B.ClassRecord']:
    """E152's part B's class records (every class of E136, E139, E141, E145 and E149)."""
    return B.class_records(tables if tables is not None else B.load_tables())


def gate_source(gate: str):
    """E152's part B's `Source`, its errors under `gate` (`gate_errors`; the guard and the re-read lookup as part B's)."""
    import dataclasses
    key = ('src', gate)
    if key not in _C:
        base, info = B.default_source(B.load_tables())

        def errors(reading: str, odors: Tuple[str, ...], half: str, mode: str) -> pd.Series:
            try:
                return gate_errors(reading, odors, half, gate, mode)
            except FileNotFoundError:
                return pd.Series(dtype=float, index=pd.MultiIndex.from_tuples([], names=['name', 'wiring']))
        _C[key] = dataclasses.replace(base, errors=errors)
    return _C[key]


def values_under(gate: str, assign: Optional[Mapping[str, Tuple[str, ...]]] = None, src=None) -> 'B.Values':
    """E152's part B's `Values` under a gate on a part (`assign`; default the whole panels)."""
    return B.compute_values(src if src is not None else gate_source(gate), dict(assign or {}), 'own', 'saved')


def wording(cls: str, gate: str) -> str:
    """A class's wording under a gate: as scored under the adopted gate ('holds'); under another gate a conditional
    ("would hold under strength with sharing", "would be megamat only under sharing alone", ...)."""
    if gate == ADOPTED:
        return str(cls)
    g = GATE_NAMES[gate]
    special = {'holds': f'would hold under {g}', 'megamat only': f'would be megamat only under {g}',
               'does not improve': f'would not improve under {g}', 'no class': f'would have no class under {g}'}
    return special.get(str(cls), f'would be "{cls}" under {g}')


def classify(gate: str, record: 'B.ClassRecord', values: 'B.Values',
             strength_values: Optional['B.Values'] = None) -> dict:
    """One class under a gate (E136's ladder, E152's part B's `reclass_on`, on `values` in the gate's error), with the
    entry's changes: no permuted-control condition under another gate (marked), and under sharing alone the mark
    "sharing at strength's cost"."""
    import dataclasses
    rec = dict(record.rec)
    marks = []
    if gate != ADOPTED and rec.get('control_fall') is not None:
        rec['control_fall'] = None
        marks.append(f'no control fit under {GATE_NAMES[gate]}')
    cr = dataclasses.replace(record, rec=rec)
    res = B.reclass_on(cr, values)
    cost = []
    if gate == 'sharing' and strength_values is not None and 'stages' in rec:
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
    """Every class record under a gate (`classify`): one row per record (key, table, arm, name, cls_scored, cls, wording,
    fall, per comparison its change, se, spread, bar, improves and worse_than_spread, the ladder's lists, the marks)."""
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
            if not isinstance(c, dict):
                continue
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
    E = pd.Series(np.sqrt(np.mean([x.loc[idx].to_numpy() ** 2 for x in per], axis=0)), index=idx, name='stage')
    df = E.reset_index()
    df.columns = ['name', 'wiring', 'stage']
    nm = list(dict.fromkeys(df['name'])) if names is None else list(names)
    return P.setting_values(df, 'stage', nm, wirings)


# ---------------------------------------------------------------------------
# folders and the lock

DIRS: Dict[str, Path] = {}


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


def results_dir() -> Path:
    """<shared>/results/E153_classes_with_sharing/ (created); DIRS['results'] in tests."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E153_classes_with_sharing/[<part>/] in this checkout (created)."""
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


def part_score() -> dict:
    """The classes and outcomes with hal's `score_steps_2_3(lock)` and viki's `score_steps_4_5(lock)` where they exist
    (why recorded where not)."""
    raise NotImplementedError


PARTS: Tuple[str, ...] = ('lock', 'step0', 'step1', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

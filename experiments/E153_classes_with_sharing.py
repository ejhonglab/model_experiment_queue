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
  alone); beside, step 1 only, 'all' (the three views at every stage and reading; E152's reader carries no matrix
  view, so at the PN dendrites it is not E148's L2 with the matrix: the lock's JUDGMENTS 1).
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
    gate's views (strength with sharing: E134's two-view error and E148's L1; 'all' the three views)."""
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


# ---------------------------------------------------------------------------
# the lock's definitions

ENTRY = 'experiment_priorities.md item E153 (proposed and moved by viki 2026-11-29 15:05)'
FIXED_SCALE_TABLES: Tuple[str, ...] = ('E139', 'E141')     # "the settings at fixed scales": E139's and E141's records
K_OR_N: Tuple[str, ...] = ('E139:K_inhadd1000', 'E141:K_inhadd1000', 'E141:N_inhadd1000')
STANDS_FLIES_SHARE = 0.8
RULE2 = 0.8
IDENTITY_TOL, IDENTITY_TOL_OTHER = 1e-9, 5e-4
DEFINITIONS: Dict[str, str] = {
    'gates': "as adopted: strength by odor (the identity); strength with sharing: at every megamat stage and every "
             "held-out soma reading the root mean square of the strength and the sharing errors (E134's two-view "
             "error, E148's L1); sharing alone: the sharing error; beside, step 1 only: all three views (the root mean "
             "square of strength, sharing and breadth at every stage and reading)",
    'class_under_a_gate': "E136's classes read where E136 reads them (E152's part B's records, `reclass_on`): on T, "
                          "megamat against the record's read half of the first fit's split by that half's own reading "
                          "(E136's, E139's and E141's the held-out half b; E145's and E149's cells their read half), "
                          "each held-out panel against all its flies; every value, change, spread, standard error and "
                          "bar in the gate's error; the megamat stage error under a gate the root mean square over the "
                          "four stages of each stage's error under the gate; the spreads the family's eight wirings "
                          "against half b, in the gate's error",
    'kept_as_scored': "the guard on all views, the bands, the bounds, the fixed reasons (a band, a bound, a failed hold, "
                      "reads stopped) and E139's price; under sharing alone the mark \"sharing at strength's cost\" "
                      "where a stage's strength error rises by more than its own spread (the adopted gate's comparison "
                      "at that stage)",
    'control': "no control fit was made under another loss: under a gate other than the adopted one a fitted point's "
               "or a pick's class is given without the permuted control's condition, and marked",
    'settings': "the records of E152's part B (E136's five arms, E139's eight settings, E141's read doses and forms, "
                "E145's cells, E149's five picks), each where it is read; the kiwi mixtures beside, in no class",
    'flies': "E143's 1,000 resamples (hal's step 2); beside, megamat against each half of every saved split and each "
             "held-out panel against both halves of every split, by each half's own reading",
    'odors': "E152's draws (one odor left out, one panel at a time, and the 200 two-thirds draws; hal's step 3); the "
             "held-out somata from E152's re-reads, megamat from E148's saved parts",
    'megamat_pick': "the setting that megamat's stage error under the gate puts lowest among the nine, on T, against "
                    "each half of the first fit's split by that half's own reading (viki's step 4)",
    'rule2': "step 1, per gate: the megamat stage error over E143's 19 and 23 saved settings between the two halves of "
             "E136's split (each stage's own split, each half by its own reading: the only split saved at every "
             "stage), and each of megamat's claws and somata between the halves of all three splits of its four flies; "
             "each held-out reading over the 27 and over the nine between the halves of every split of its flies "
             "(E150's splits, each half by its own reading, from E152's part A views): rho over the settings per split, "
             "'passes rule 2' at a median of 0.8 or more",
    'odor_halves': "step 1, beside: E152's halves of the odors read under strength with sharing: rho over the nine "
                   "between the settings' errors on the two halves of each of E152's 200 splits (megamat from E148's "
                   "parts in the part's own view, the held-out somata from E152's re-reads), E152's carry class",
    'read': "none: no model is run; E149's picks at megamat from E152's part B's saved views of their runs",
}
CLASSES: Dict[str, str] = {
    'holds_under_a_gate': "read once: E136's 'holds', with the gate's error in every part E136 reads on strength, the "
                          'three-view part (the guard) as scored',
    'stands_through_the_flies': f'the class under the gate as read once is the class on {STANDS_FLIES_SHARE:g} or more '
                                "of E143's resamples (hal's)",
    'stands_through_the_odors': "E152's rule: the class under the gate as read once on every one-odor-left-out part; "
                                "the share of the two-thirds draws beside (hal's)",
    'a_hold_stands': 'if it does both',
    'megamat_pick_found_again': "against each half, the pick has no held-out panel worse by more than its spread under "
                                "the gate (viki's)",
    'passes_rule2': f"a gate at a reading: the settings' order between halves of the flies agrees at {RULE2:g} or more "
                    'at the median split',
    'no_class': 'under any gate for a setting whose identity fails, or that leaves a band as scored',
}
OUTCOMES: Dict[str, str] = {
    'a': 'One or more hold and stand (about 2 in 5).',
    'b': 'Some hold as read once and none stands (about 1 in 2).',
    'c': 'None holds as read once (about 1 in 10).',
    'd': 'A hold under sharing alone stands (about 1 in 5, beside).',
    'e': 'A setting that is megamat only as scored holds and stands under strength with sharing (K or N; about 1 in 3, '
         'beside).',
    'f': 'Megamat\'s pick is found again under strength with sharing (about 2 in 3, beside).',
    'g': "Megamat's part of a hold turns on the claw flies under strength with sharing (about 4 in 5, beside).",
    'h': 'A gate with sharing misses rule 2 at a reading (at megamat about 1 in 10; at a held-out reading about 3 in 5, '
         'beside).',
    'i': 'An identity fails (about 1 in 10, beside).',
}
OUTCOME_RULE = ("the first of (a) to (c) that applies is the outcome, read under strength with sharing on the settings at "
                "fixed scales (E139's and E141's records); (d) to (i) beside")
LETTERS_BY_PART: Dict[str, str] = {'a': 'score (step 1 with hal)', 'b': 'score (step 1 with hal)', 'c': 'step 1',
                                   'd': 'hal (steps 2 and 3)', 'e': 'hal (steps 2 and 3)', 'f': 'viki (step 4)',
                                   'g': 'hal (step 2)', 'h': 'step 1', 'i': 'step 0'}
CHANCES: Dict[str, str] = {
    'fixed_scale_holds_once_strength_sharing': 'about 9 in 10', 'hold_stands_strength_sharing': 'about 2 in 5',
    'hold_stands_sharing': 'about 1 in 5', 'k_or_n_holds_and_stands': 'about 1 in 3',
    'megamat_part_turns_on_claw_flies': 'about 4 in 5', 'a': 'about 2 in 5', 'b': 'about 1 in 2', 'c': 'about 1 in 10',
    'd': 'about 1 in 5', 'e': 'about 1 in 3', 'f': 'about 2 in 3', 'g': 'about 4 in 5', 'h_megamat': 'about 1 in 10',
    'h_heldout': 'about 3 in 5', 'i': 'about 1 in 10', 'source': "the planner's chances (the entry's)"}
IDENTITIES: Dict[str, str] = {
    'adopted': f"under the adopted gate every class comes back as scored (E152's part B identity): every record's class "
               f"and its megamat change within {IDENTITY_TOL:g} of the class table's",
    'a1_two_view': "A1's megamat change under strength with sharing reproduces E136's beside.two_view A1 change "
                   f"(-0.0536) within {IDENTITY_TOL:g}",
    'fits_l1': "the four fits' L1 values at their L1 picks reproduce E148's losses_picks.csv (fit_loss and other_loss, "
               f"the evaluation's wirings' mean view against the fit and the other half) within {IDENTITY_TOL_OTHER:g}",
    'heldout_views': "the held-out somata's sharing and all-views rows reproduce E150's (views/errors.parquet, every "
                     f"setting, T wiring, 'all' and every half) within {IDENTITY_TOL:g}",
}
JUDGMENTS: Tuple[str, ...] = (
    "Readings where the entry is silent, fixed here before any statistic beyond the probe:",
    "1. 'All three views' (beside, step 1) is the root mean square of strength, sharing and breadth at every stage and "
    "reading; E152's reader carries no matrix view, so at the PN dendrites it is three views, not E148's L2 with the "
    "matrix (named so in every table).",
    "2. The planted test 'falls on sharing and rises on strength by the same amount' is read on the squared errors, "
    "which the gate combines by their root mean square (equal and opposite changes of the errors themselves change it "
    "at second order only).",
    "3. A fitted point's or a pick's class under another gate drops the permuted control's condition (E136's arms, "
    "E145's cells, E149's picks): a 'no class' as scored that rested on it becomes the ladder's class, marked 'no "
    "control fit under <gate>'.",
    "4. \"Sharing at strength's cost\": under sharing alone, a megamat stage whose strength change (the adopted gate's "
    "comparison at that stage, against the record's half) exceeds its spread; a mark beside the class, not a class.",
    "5. Rule 2 for the megamat stage error uses E136's split at every stage (the only split saved by each half's own "
    "reading at the PN stages); the claws and somata alone use all three splits of their four flies.",
    "6. The settings at fixed scales are E139's and E141's records (E141's B and K, which re-score E139's settings, "
    "count as records of their own); (e)'s 'K or N' are E139's and E141's K and E141's N.",
    "7. (a) and (b) need hal's 'stands' (steps 2 and 3); until hal's module scores, the score records (a) and (b) as "
    "waiting and gives (c) where none holds as read once.",
    "8. (h) applies where strength with sharing or sharing alone has a median below 0.8 at a reading's rule 2; the "
    "readings are megamat's stage error over E143's 19, and each held-out reading over the nine.",
    "9. The prediction per class is mechanical: a class is predicted to hold where its stated chance is above 1 in 2, "
    "not to hold below, even at 1 in 2; the predicted outcome the most likely of (a) to (c).",
)
HOLDS: Tuple[str, ...] = (
    'nothing run, fitted, searched or weighted; no gate adopted: strength by odor alone chooses and gates; no setting '
    'chosen by any panel under any gate; the classes as scored stand',
    "validation2 read as a held-out panel; nothing chosen from E138's readings of it",
    "Pratyush's hemibrain only; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat "
    "flies; Yang's processed products only; no bouton region given an identity",
)
REVISIONS: Tuple[dict, ...] = ()


def _frac(chance: str) -> float:
    import re
    m = re.fullmatch(r'about (\d+) in (\d+)', chance)
    return float(m.group(1)) / float(m.group(2)) if m else float('nan')


def prediction() -> dict:
    """The prediction per class from the entry's chances (JUDGMENTS 9)."""
    per = {}
    for k, c in CHANCES.items():
        if k == 'source':
            continue
        p = _frac(c)
        per[k] = dict(chance=c, p=p, predicted='holds' if p > 0.5 else 'even' if p == 0.5 else 'does not hold')
    return dict(per_class=per, predicted_outcome=max('abc', key=lambda x: per[x]['p']), rule=JUDGMENTS[9],
                source=CHANCES['source'])


def lock_files() -> Dict[str, Path]:
    r = H.shared_dir() / 'results'
    out = {'e152_lock': P.LOCK_COPY, 'e150_errors': r / 'E150_heldout_panels_calyx' / 'views' / 'errors.parquet',
           'e148_settings': r / 'E148_megamat_other_views' / 'views' / 'settings.parquet',
           'e148_losses_picks': r / 'E148_megamat_other_views' / 'losses_picks.csv',
           'e149_megamat_views': r / P.EXPERIMENT / 'part_b_e149_megamat_views.parquet'}
    for t, parts, _ in B.CLASS_TABLES:
        out[f'{t.lower()}_classes'] = r / Path(*parts)
    for st in STAGES:
        out[f'e148_flies_{st}'] = r / 'E148_megamat_other_views' / 'views' / f'flies__{st}_megamat_on.parquet'
    for cell in ('A1', 'X', 'F', 'W'):
        out[f'e148_cell_{cell}'] = r / 'E148_megamat_other_views' / 'views' / f'{cell}.parquet'
    for rd in P.HELDOUT_READINGS:
        out[f'e152_parts_{P.safe(rd)}'] = P.views_dir() / f'parts_{P.safe(rd)}.parquet'
        out[f'e152_flies_{P.safe(rd)}'] = P.views_dir() / f'flies_{P.safe(rd)}.parquet'
    return out


def lock_contents() -> dict:
    """The lock's contents (the entry's definitions, before any statistic beyond the probe)."""
    from experiments import E150_heldout_panels_calyx as E150
    recs = class_records()
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, steps_23_module=STEPS_23_MODULE,
        steps_45_module=STEPS_45_MODULE, planner=PLANNER, host=_host(), time=_now(), commits=H.code_commits(),
        entry=ENTRY, gates=list(GATES), adopted=ADOPTED, gate_beside=GATE_ALL, gate_names=GATE_NAMES,
        gate_views={g: list(gate_views(g)) for g in GATES + (GATE_ALL,)}, definitions=DEFINITIONS,
        records=[dict(key=cr.key, table=cr.table, arm=cr.arm, name=cr.name, panel_name=cr.panel_name,
                      wirings=list(cr.wirings), half=cr.half, cls_scored=cr.cls_scored) for cr in recs],
        fixed_scale_tables=list(FIXED_SCALE_TABLES), k_or_n=list(K_OR_N), kiwi_beside=KIWI_BESIDE,
        thresholds=dict(stands_flies_share=STANDS_FLIES_SHARE, rule2=RULE2, identity_tol=IDENTITY_TOL,
                        identity_tol_other=IDENTITY_TOL_OTHER, improve_se=float(B._e136().IMPROVE_SE)),
        identities=IDENTITIES, classes=CLASSES, outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE,
        letters_by_part=LETTERS_BY_PART, chances=CHANCES, prediction=prediction(), judgments=list(JUDGMENTS),
        holds=list(HOLDS), revisions=list(REVISIONS),
        calls=dict(steps_23=f'{STEPS_23_MODULE}: score_steps_2_3(lock) -> dict', steps_45=f'{STEPS_45_MODULE}: '
                   'score_steps_4_5(lock) -> dict'),
        files={k: E150.file_record(v) for k, v in lock_files().items()}), default=str))


def _strip(d: Mapping) -> dict:
    return {k: v for k, v in d.items() if k not in ('time', 'host', 'commits', 'revisions')}


def stats_written() -> List[str]:
    rd = results_dir()
    found = []
    for pat in ('step0*', 'step1*', 'prediction.json', 'classes*', 'score_*', 'provenance_*', 'steps_*'):
        found += [str(p) for p in rd.glob(pat)]
    return sorted(found)


def part_lock() -> dict:
    """Writes the lock (results/.../lock.json and experiments/E153_lock.json, the same bytes), refusing if one exists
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

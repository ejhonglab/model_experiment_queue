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


def _key(*parts) -> str:
    import re
    segs = []
    for p in parts:
        if p is None or str(p) == '':
            continue
        x = str(p)
        x = ('m' + x[1:]) if x.startswith('-') else ('p' + x[1:]) if x.startswith('+') else x
        segs.append(x.replace('.', 'p'))
    return re.sub(r'[^A-Za-z0-9]+', '_', '_'.join(segs)).strip('_').lower()


# ---------------------------------------------------------------------------
# step 0: the identities

def identity_adopted(rows: pd.DataFrame, records: Sequence['B.ClassRecord']) -> pd.DataFrame:
    """Under the adopted gate every class comes back as scored: per record the class and the largest difference of any
    comparison's change (megamat, each stage, each held-out panel) from the class table's."""
    by = {cr.key: cr for cr in records}
    out = []
    for r in rows.to_dict('records'):
        cr = by[f"{r['table']}_{r['arm']}"]
        rec = cr.rec
        pairs = [('megamat:change', rec.get('megamat'))]
        pairs += [(f'stage/{st}:change', sc) for st, sc in (rec.get('stages') or {}).items()]
        pairs += [(f'panel/{k}:change', sc) for k, sc in (rec.get('panels') or {}).items()]
        diffs = []
        for col, sc in pairs:
            c = r.get(col)
            ref = (sc or {}).get('change')
            if c is not None and ref is not None and np.isfinite(float(c)) and np.isfinite(float(ref)):
                diffs.append(abs(float(c) - float(ref)))
        d = max(diffs) if diffs else np.nan
        out.append(dict(key=_key('adopted', cr.key), record=cr.key, cls_scored=cr.cls_scored, cls=r['cls'],
                        same_class=bool(r['cls'] == cr.cls_scored), n_changes=len(diffs), max_abs_diff=d,
                        passed=bool(r['cls'] == cr.cls_scored and (not diffs or d <= IDENTITY_TOL))))
    return pd.DataFrame(out)


def identity_a1_two_view(rows_ss: pd.DataFrame) -> dict:
    """A1's megamat change under strength with sharing against E136's beside.two_view A1 change."""
    cl = json.loads((H.results_dir('E136_stage_population_fit') / 'measure_strength' / 'classes.json').read_text())
    ref = float(cl['beside']['two_view']['A1']['change'])
    got = float(rows_ss.loc[rows_ss['key'] == 'e136_a1__strength_sharing', 'megamat:change'].iloc[0])
    return dict(key='a1_two_view', e136=ref, here=got, max_abs_diff=abs(got - ref), passed=bool(abs(got - ref) <=
                                                                                                 IDENTITY_TOL))


def cell_l1(cell: str, eval_name: str, half: str) -> float:
    """A megamat fit's L1 (E148's: the root mean square of strength and sharing at the four stages) at one evaluation,
    its wirings' mean view on S against half 'a' or 'b' of E136's split by that half's own reading."""
    terms = []
    for st in STAGES:
        t = _cell_table(cell, st)
        lab = P.sub_name(_split(st)[half])
        sel = (t.rows.get_level_values('half') == lab) & (t.rows.get_level_values('name') == eval_name)
        mp = {q: df[sel].set_axis(df[sel].index.droplevel('half'), axis=0) for q, df in t.model_parts.items()}
        e = P.part_view(t.fly_parts, mp, t.odors, views=('strength', 'sharing'), fly_weights=P.half_weights(t, lab),
                        whole=True).errors
        terms += [float(e['strength'].iloc[0]) ** 2, float(e['sharing'].iloc[0]) ** 2]
    return float(np.sqrt(np.mean(terms)))


def _cell_table(cell: str, stage: str) -> 'P.Table':
    """An E148 cell's evaluations at a stage, every saved reading (the halves' own readings included), the wirings' mean
    parts per evaluation (rows (name, 'mean', reading))."""
    key = ('cell', cell, stage)
    if key not in _C:
        d = H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'views'
        x = pd.read_parquet(d / f'{cell}.parquet', filters=[('stage', '==', stage)])
        x = x[x['part'].isin(list(B.P.STRENGTH_PARTS + B.P.SHARING_PARTS))]
        x = x.assign(col=x['part'].astype(str) + ':' + x['entry'].astype(str))
        m = x.groupby(['name', 'reading', 'col'], observed=True)['value'].mean().unstack('col').reset_index()
        m = m.rename(columns={'reading': 'half'}).assign(wiring='mean')
        fl = P.megamat_table(stage)
        mp = P._split_wide(m[['name', 'wiring', 'half'] + [c for c in m.columns if ':' in c]], ['name', 'wiring', 'half'])
        mp = {q: df.reindex(columns=fl.fly_parts[q].columns) for q, df in mp.items() if q in fl.fly_parts}
        _C[key] = P.Table(fly_parts=fl.fly_parts, model_parts=mp, rows=next(iter(mp.values())).index, flies=fl.flies,
                          odors=fl.odors)
    return _C[key]


def identity_fits_l1() -> pd.DataFrame:
    """The four fits' L1 at their L1 picks on E136's split against E148's losses_picks.csv (fit_loss, other_loss)."""
    from experiments import E148_megamat_other_views as M
    x = pd.read_csv(H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'losses_picks.csv')
    x = x[(x['loss'] == 'L1') & (x['split'] == 'e136')]
    rows = []
    for r in x.itertuples():
        c = M.get_cell(r.cell)
        fit = cell_l1(r.cell, f'e{int(r.pick)}', c.fit_half)
        oth = cell_l1(r.cell, f'e{int(r.pick)}', c.other_half)
        d = max(abs(fit - r.fit_loss), abs(oth - r.other_loss))
        rows.append(dict(key=_key('fit_l1', r.cell), cell=r.cell, pick=int(r.pick), e148_fit=r.fit_loss, fit=fit,
                         e148_other=r.other_loss, other=oth, max_abs_diff=d, passed=bool(d <= IDENTITY_TOL_OTHER)))
    return pd.DataFrame(rows)


def identity_heldout_views() -> pd.DataFrame:
    """The held-out somata's sharing and all-views rows (E150's views/errors.parquet, every setting, T wiring, 'all'
    and every half) from E152's saved parts on the whole panel."""
    e150 = pd.read_parquet(H.results_dir('E150_heldout_panels_calyx') / 'views' / 'errors.parquet')
    for c in ('name', 'wiring', 'key', 'reading'):
        e150[c] = e150[c].astype(str)
    rows = []
    for rd in ('validation2/k', 'cmix', 'apl16/on', 'apl16/off', 'kmix'):
        key = P.READINGS[rd].key
        src = e150[e150['key'] == key]
        for half in sorted(set(src['reading'])):
            e = P.rows_errors(rd, P.reading_odors(rd), half, ('strength', 'sharing', 'breadth')).reset_index()
            e['all'] = gate_error(e, 'all').to_numpy()
            m = e.merge(src[src['reading'] == half][['name', 'wiring', 'sharing', 'all']], on=['name', 'wiring'],
                        suffixes=('', '_e150'))
            d = np.maximum((m['sharing'] - m['sharing_e150']).abs(), (m['all'] - m['all_e150']).abs())
            rows.append(dict(key=_key('heldout', rd, half), reading=rd, half=half, rows=int(len(m)),
                             max_abs_diff=float(d.max()) if len(m) else np.nan))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def part_step0() -> dict:
    """Step 0 (no simulation): the prediction (prediction.json, the lock's) and the identities (step0_*.csv,
    step0.json): the adopted gate's classes as scored, A1's two-view fall, the fits' L1 at their picks, the held-out
    somata's sharing and all-views rows."""
    lock = require_lock()
    commits = H.code_commits()
    t0 = time.time()
    pp = results_dir() / 'prediction.json'
    if not pp.exists():
        _write_json(pp, dict(lock['prediction'], chances=lock['chances'], written=_now(), host=_host(),
                             from_lock=lock.get('sha256')))
    recs = class_records()
    vs = values_under(ADOPTED)
    rs = classes(ADOPTED, vs, records=recs)
    ia = identity_adopted(rs, recs)
    _write_csv(ia, 'step0_identity_adopted.csv')
    rss = classes('strength_sharing', values_under('strength_sharing'), records=recs)
    a1 = identity_a1_two_view(rss)
    fl = identity_fits_l1()
    _write_csv(fl, 'step0_identity_fits_l1.csv')
    hv = identity_heldout_views()
    _write_csv(hv, 'step0_identity_heldout_views.csv')
    ids = dict(adopted=dict(rows=int(len(ia)), passed=bool(ia['passed'].all()),
                            max_abs_diff=float(ia['max_abs_diff'].max()), failed=ia.loc[~ia['passed'], 'record'].tolist()),
               a1_two_view=a1, fits_l1=dict(rows=int(len(fl)), passed=bool(fl['passed'].all()),
                                            max_abs_diff=float(fl['max_abs_diff'].max())),
               heldout_views=dict(rows=int(hv['rows'].sum()), passed=bool(hv['passed'].all()),
                                  max_abs_diff=float(hv['max_abs_diff'].max())))
    failed_records = ids['adopted']['failed']
    rec = dict(part='step0', identities=ids, identity_passed=all(v.get('passed') for v in ids.values()),
               no_class_records=failed_records, host=_host(), time=_now(), lock_sha256=lock.get('sha256'),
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
# step 1: the classes under each gate, read once; rule 2 per gate

STEP1_GATES: Tuple[str, ...] = GATES + (GATE_ALL,)


def step1_classes(no_class: Sequence[str] = ()) -> pd.DataFrame:
    """Every record under every gate (the adopted gate's values beside for the sharing mark), read once on the whole
    panels; a record whose identity failed gets no class under any gate."""
    recs = class_records()
    sv = values_under(ADOPTED)
    out = []
    for g in STEP1_GATES:
        v = sv if g == ADOPTED else values_under(g)
        df = classes(g, v, strength_values=sv, records=recs)
        df['fixed_scale'] = df['table'].isin(list(FIXED_SCALE_TABLES))
        df.loc[df['table'].astype(str).str.cat(df['arm'].astype(str), sep='_').isin(list(no_class)), 'cls'] = \
            'no class (identity failed)'
        df['wording'] = [wording(c, g) for c in df['cls']]
        out.append(df)
    return pd.concat(out, ignore_index=True, sort=False)


def _setting_values_of(e: pd.Series, names: Sequence[str], wirings: Sequence[str] = T_WIRINGS) -> pd.Series:
    df = e.rename('v').reset_index()
    df.columns = ['name', 'wiring', 'v']
    return P.setting_values(df, 'v', names, wirings)


def rule2_rows() -> pd.DataFrame:
    """Rule 2 per gate (the lock's 'rule2'): the megamat stage error over E143's 19 and 23 between E136's two halves;
    megamat's claws and somata over the 19 and 23 between the halves of all three splits; each held-out reading over
    the 27 and the nine between the halves of every split of its flies; rho over the settings per split."""
    rows = []
    m19, m23 = list(P.MEGAMAT_SETTINGS_WITHOUT_E135), list(P.MEGAMAT_SETTINGS)
    for g in STEP1_GATES:
        a = megamat_stage_error(g, 'a', m23)
        b = megamat_stage_error(g, 'b', m23)
        for sn, ns in (('megamat19', m19), ('megamat23', m23)):
            rows.append(dict(gate=g, reading='megamat/stage_error', settings=sn, split=0,
                             rho=P.E150._rho(a[ns], b[ns])))
        for st in ('kc_claw', 'kc_soma'):
            r = f'megamat/{st}'
            for i, (ha, hb) in enumerate(P.fly_splits(r)):
                va = _setting_values_of(gate_errors(r, P.reading_odors(r), P.sub_name(ha), g), m23)
                vb = _setting_values_of(gate_errors(r, P.reading_odors(r), P.sub_name(hb), g), m23)
                for sn, ns in (('megamat19', m19), ('megamat23', m23)):
                    rows.append(dict(gate=g, reading=r, settings=sn, split=i, rho=P.E150._rho(va[ns], vb[ns])))
        for r in ('validation2/k', 'cmix', 'apl16/on', 'apl16/off', 'kmix'):
            names = list(P.SETTINGS)
            for i, (ha, hb) in enumerate(P.fly_splits(r)):
                va = _setting_values_of(gate_errors(r, P.reading_odors(r), P.sub_name(ha), g), names)
                vb = _setting_values_of(gate_errors(r, P.reading_odors(r), P.sub_name(hb), g), names)
                for sn in ('all', P.NINE):
                    ns = list(P.SETTING_SETS[sn])
                    rows.append(dict(gate=g, reading=r, settings=sn, split=i, rho=P.E150._rho(va[ns], vb[ns])))
    return pd.DataFrame(rows)


def rule2_summary(df: pd.DataFrame) -> pd.DataFrame:
    out = []
    for (g, r, sn), x in df.groupby(['gate', 'reading', 'settings'], sort=False):
        f = x['rho'].to_numpy(dtype=float)
        f = f[np.isfinite(f)]
        med = float(np.median(f)) if len(f) else np.nan
        out.append(dict(key=_key('rule2', g, r, sn), gate=g, reading=r, settings=sn, n_splits=int(len(f)), median=med,
                        least=float(np.min(f)) if len(f) else np.nan, passes=bool(np.isfinite(med) and med >= RULE2)))
    return pd.DataFrame(out)


def odor_halves_rows(gate: str = 'strength_sharing') -> pd.DataFrame:
    """E152's halves of the odors read under a gate (the lock's 'odor_halves'): rho over the nine between the settings'
    values on the two halves of each of E152's splits, all the reading's flies (megamat from E148's parts in the part's
    own view, the held-out somata from E152's re-reads)."""
    nine = list(P.SETTING_SETS[P.NINE])
    rr = P.reread_table()
    rr = rr[rr['half'] == P.HALF_ALL]
    idx = {k: g for k, g in rr.groupby(['reading', 'part'], sort=False)}
    rows = []
    for r in P.VERDICT_READINGS + ('megamat/stage_error',):
        for i, (a, b) in enumerate(P.halves(r)):
            vals = []
            for side, od in (('a', a), ('b', b)):
                if r in P.MEGAMAT_READINGS:
                    if r == 'megamat/stage_error':
                        per = [gate_errors(f'megamat/{s}', od, P.HALF_ALL, gate) for s in STAGES]
                        ix = per[0].index
                        for q in per[1:]:
                            ix = ix.intersection(q.index, sort=False)
                        e = pd.Series(np.sqrt(np.mean([q.loc[ix].to_numpy() ** 2 for q in per], axis=0)), index=ix)
                    else:
                        e = gate_errors(r, od, P.HALF_ALL, gate)
                    vals.append(_setting_values_of(e, nine))
                else:
                    x = idx.get((r, f'split{i}:{side}'))
                    if x is None:
                        vals.append(pd.Series(np.nan, index=nine))
                        continue
                    x = x.assign(v=gate_error(x, gate).to_numpy())
                    vals.append(P.setting_values(x, 'v', nine))
            rows.append(dict(gate=gate, reading=r, split=i, rho=P.E150._rho(vals[0], vals[1])))
    return pd.DataFrame(rows)


def part_step1() -> dict:
    """Step 1: the classes under each gate read once (step1_classes.csv, one row per record and gate, the class as
    scored beside), rule 2 per gate (step1_rule2.csv, step1_rule2_summary.csv) and E152's halves of the odors under
    strength with sharing (step1_odor_halves.csv, step1_odor_halves_summary.csv)."""
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    t0 = time.time()
    cl = step1_classes(s0.get('no_class_records') or [])
    _write_csv(cl, 'step1_classes.csv')
    print(f'step 1 classes {time.time() - t0:.0f} s', flush=True)
    r2 = rule2_rows()
    _write_csv(r2, 'step1_rule2.csv')
    r2s = rule2_summary(r2)
    _write_csv(r2s, 'step1_rule2_summary.csv')
    print(f'step 1 rule 2 {time.time() - t0:.0f} s', flush=True)
    oh = pd.concat([odor_halves_rows(g) for g in ('strength_sharing', 'sharing')], ignore_index=True)
    _write_csv(oh, 'step1_odor_halves.csv')
    ohs = pd.DataFrame([dict(key=_key('odor_halves', g, r), gate=g, reading=r, **P._summary(x['rho']))
                        for (g, r), x in oh.groupby(['gate', 'reading'], sort=False)])
    _write_csv(ohs, 'step1_odor_halves_summary.csv')
    rec = dict(part='step1', n_classes=int(len(cl)), seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'step1.json', rec)
    provenance('step1', lock, commits)
    return rec


# ---------------------------------------------------------------------------
# the score

def step1_letters(cl: pd.DataFrame, r2s: pd.DataFrame, s0: Mapping) -> dict:
    """The letters step 1 and step 0 give: (c) none of the settings at fixed scales holds under strength with sharing as
    read once; whether (a) / (b) can be told (some hold: they wait for hal's 'stands'); (h) a gate with sharing misses
    rule 2 at megamat's stage error over E143's 19 or at a held-out reading over the nine; (i) an identity fails."""
    ss = cl[(cl['gate'] == 'strength_sharing') & cl['fixed_scale'].astype(bool)]
    ss = ss.assign(record=ss['table'].astype(str) + ':' + (ss['arm'] if 'arm' in ss else ss['name']).astype(str))
    holds_once = ss.loc[ss['cls'] == 'holds', 'record'].tolist()          # by record (E139's and E141's K are two)
    h_rows = r2s[r2s['gate'].isin(['strength_sharing', 'sharing']) &
                 (((r2s['reading'] == 'megamat/stage_error') & (r2s['settings'] == 'megamat19')) |
                  (r2s['reading'].isin(['validation2/k', 'cmix', 'apl16/on', 'apl16/off']) &
                   (r2s['settings'] == P.NINE)))]
    misses = h_rows.loc[~h_rows['passes'].astype(bool), ['gate', 'reading']].values.tolist()
    return dict(holds_once_fixed_scale=holds_once, c=not holds_once, h=bool(misses), h_misses=misses,
                i=not bool(s0.get('identity_passed', True)))


def part_score() -> dict:
    """The classes and outcomes: step 0's and step 1's letters ((c), (h), (i)), and with hal's `score_steps_2_3(lock)`
    ('stands': (a) or (b), and (d), (e), (g)) and viki's `score_steps_4_5(lock)` ((f)) where they exist (why recorded
    where not); classes.json."""
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    cl = pd.read_csv(results_dir() / 'step1_classes.csv')
    r2s = pd.read_csv(results_dir() / 'step1_rule2_summary.csv')
    sl = step1_letters(cl, r2s, s0)
    parts, waits = {}, {}
    for key, mod, fn in (('steps_2_3', STEPS_23_MODULE, 'score_steps_2_3'), ('steps_4_5', STEPS_45_MODULE,
                                                                             'score_steps_4_5')):
        if not (H.HERE / mod).exists():
            waits[key] = f'{mod} is not in this checkout yet'
            continue
        try:
            import importlib
            parts[key] = getattr(importlib.import_module(mod[:-3].replace('/', '.')), fn)(lock)
        except Exception as e:          # the other hosts' parts; recorded, step 1's letters stand
            waits[key] = f'{type(e).__name__}: {e}'
    hal = set((parts.get('steps_2_3') or {}).get('outcomes') or [])
    viki = set((parts.get('steps_4_5') or {}).get('outcomes') or [])
    if sl['c']:
        first = 'c'
    elif 'steps_2_3' in parts:
        first = 'a' if 'a' in hal else 'b'
    else:
        first = None                      # some hold as read once: (a) or (b) waits for hal's 'stands'
    beside = [x for x in 'defghi' if (x in hal and x in 'deg') or (x in viki and x == 'f') or
              (x == 'h' and sl['h']) or (x == 'i' and sl['i'])]
    letters = ([first] if first else []) + beside
    rec = dict(step1=sl, steps_2_3=parts.get('steps_2_3'), steps_4_5=parts.get('steps_4_5'), waits=waits,
               first_of_a_to_c=first, outcomes=letters, outcome_text={x: OUTCOMES[x] for x in letters},
               time=_now(), host=_host(), lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'classes.json', rec)
    provenance('score', lock, commits)
    return dict(outcomes=letters, first=first, waits=waits)


PARTS: Tuple[str, ...] = ('lock', 'step0', 'step1', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

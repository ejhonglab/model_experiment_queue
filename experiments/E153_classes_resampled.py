#!/usr/bin/env python3
"""E153's steps 2 and 3, the classes since the stage fit under each gate through the flies' and the odors' sampling
(hal's part; experiment_priorities.md, E153, design steps 3 and 4; planned by a Fable subagent, claude-fable-5-2,
spawned from viki 2026-11-29 14:46; hal's part claimed 2026-11-29 15:06). The gates, the class records, a gate's error
and the classes under a gate are disco's (experiments/E153_classes_with_sharing.py); disco's `--part score` calls
`score_steps_2_3(lock)`. No simulation, no fit, no gate adopted: a class under a gate other than the adopted one is
written "would hold under ..." (disco's `wording`).

What is read, under each gate (strength as adopted, strength with sharing, sharing alone):
- the class read once (disco's step 1: E152's part B's whole panels, every value, spread and bar in the gate's error);
- step 2, through the flies' sampling: each class recomputed on each of E143's 1,000 resamples of the flies (E143's
  draws, the same generator and order), at megamat's four stages (resampled together) and at the held-out somata,
  every model row read once against all the flies (E148's settings views, E149's picks' views, E152's held-out views),
  the reference the drawn flies' mean in all the flies' one-fly units (E143's rule), with the unresampled flies beside;
  "stands through the flies": the class as read once is the class on STANDS_SHARE or more of the resamples. Beside:
  megamat against every combination of the saved halves of its stages (each half by its own reading: E148's), and each
  held-out reading against both halves of every saved split (E150's, through E152's views), the other readings as the
  class reads them; the claws' halves name what megamat's part of a class turns on (outcome (g)); the flies whose
  absence from a resample goes with a turn are named as leads (rule 4);
- step 3, through the odors' sampling: each class on E152's parts (one odor left out, one panel at a time; the 200
  two-thirds draws), as E152's part B reads them: megamat from E148's saved parts (sharing on the pairs inside a part),
  the held-out somata on a part from E152's saved re-reads (every view; the lock's rule for E152), the whole readings
  from the saved parts; "stands through the odors" is E152's rule (the class as read once on every one-odor-left-out
  part), the share of the two-thirds draws beside, the odors that a class turns with named as leads (rule 4).

Spreads and bars: through the flies (step 2) every spread is fixed at its read-once value under the gate (E143's
convention, which gives E143's published shares under the adopted gate), with the spreads recomputed against each
resample beside; on every part of the odors (step 3) each spread is the family's SD over its eight wirings on the same
part (E152's part B's rule); where a reference lacks the family's eight wirings, the spread read once under the gate
(each class record's comparisons are replaced by their read-once values under the gate, `gate_record`). Under the
adopted gate the records are as scored, so that step 3 reproduces
E152's part B class by class. CHOICES lists the readings where the entry is silent.

Outputs (disco's `results_dir()`, results/E153_classes_with_sharing/): steps23_classes.csv (one row per class and gate:
the class read once, through the flies, through the halves, through the odors, the adopted gate's and the published
shares beside), steps23_flies.parquet (every class on every reference of step 2), steps23_odors.parquet (every class
on every part of step 3), steps23_fly_leads.csv, steps23_identity.csv, steps23_summary.json (the outcomes (a), (b),
(d), (e) and (g) with their readings) and provenance_steps23.json; a run that is not complete has the suffix
'_partial'. Every table has a `key` column of ASCII row names (disco's `classes` keys).

Usage (from the repository root, after disco's committed lock):
    ./venv/bin/python -u -m experiments.E153_classes_resampled --part steps23
    ./venv/bin/python -u -m experiments.E153_classes_resampled --part steps23 --n-resamples 50 --n-two-thirds 10
"""
from __future__ import annotations

import argparse
import copy
import dataclasses
import itertools
import json
import os
import socket
import time
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E152_classes_by_odors as B
from experiments import E152_odor_sampling as P
from experiments import E153_classes_with_sharing as G
from kcq import harness as H

SCRIPT = 'experiments/E153_classes_resampled.py'
GATES: Tuple[str, ...] = G.GATES
ADOPTED = G.ADOPTED
OUTCOME_GATE = 'strength_sharing'       # (a) to (c), (e) and (g) are read under strength with sharing
SHARING = 'sharing'                      # (d)
STANDS_SHARE = G.STANDS_FLIES_SHARE      # "stands through the flies" (the lock's 0.8)
STAGES: Tuple[str, ...] = B.STAGES
DOWNSTREAM: Tuple[str, ...] = B.DOWNSTREAM
MEGAMAT = B.MEGAMAT
FAMILY = B.FAMILY
VIEWS_ALL: Tuple[str, ...] = ('strength', 'sharing', 'breadth')
HELDOUT_READINGS: Tuple[str, ...] = tuple(B.PANEL_READINGS.values())
CLASS_KEY_OF: Dict[str, str] = {r: k for k, r in B.PANEL_READINGS.items()}     # 'validation2/k' -> E143's class key
CLAW = 'kc_claw'
# the settings at fixed scales and (e)'s K or N: the lock's (JUDGMENTS 6: E139's and E141's records, each a record of
# its own, named '<table>:<arm>')
FIXED_SCALE_TABLES: Tuple[str, ...] = G.FIXED_SCALE_TABLES
K_OR_N: Tuple[str, ...] = G.K_OR_N
E143_TABLES: Dict[str, str] = {'E136': 'E136_stage_population_fit', 'E139': 'E139_normalization_ladder',
                               'E141': 'E141_kckc_rise_forms'}
NOT_READ = B.NOT_READ
CHOICES: Tuple[str, ...] = (
    "a class under a gate is disco's `classify` (E152's part B's reclass_on in the gate's error: the guard, bands, "
    "bounds, fixed reasons and E139's price kept as scored; no permuted-control condition under another gate; under "
    "sharing alone the mark \"sharing at strength's cost\", with the adopted gate's values on the same reference)",
    "the class read once under a gate: disco's step 1 reading (E152's part B's whole panels under the gate: megamat "
    "against E136's half the class reads by its own reading, the held-out readings against all their flies)",
    "a class record under a gate other than the adopted one has its comparisons replaced by their read-once values "
    "under that gate (`gate_record`), so that a spread or a comparison taken as scored where a reference or a part "
    "lacks the family's eight wirings is the gate's and not strength's; under the adopted gate the records are as "
    "scored (E152's part B's identity)",
    "step 2: E143's draws (`resamples` on E143's committed lock: one generator, BOOT_SEED, megamat's stages then the "
    "held-out panels), the four megamat stages and the held-out panels resampled on the same index; every model row "
    "read once against all the flies (E148's settings views, E149's picks' views and E152's held-out views, 'all' "
    "rows), the reference the drawn flies' mean, the one-fly unit all the flies' (E143's rule); a resample stands for "
    "both halves of E136's split (E143 resampled all a stage's flies), the unresampled flies beside",
    "step 2's spreads (the entry is silent): every spread fixed at its read-once value under the gate (E143's "
    "convention: megamat's from the read-once half b, the held-out readings' from the gate's record, `gate_record`; "
    "a class read on S wirings keeps the family's spreads against the resample at the held-out readings), every "
    "standard error and bar from it by E136's compare on the resample's changes; under the adopted gate this gives "
    "E143's published shares; beside, every spread the family's SD over its eight wirings against the same resample "
    "(E152's part B's rule on parts), its share and \"stands\" beside each class and the outcomes' readings",
    "step 2's guard: kept as scored at megamat's stages (reclass_on's rule; E148's views hold no re-read of the "
    "guard's spread there), recomputed at the held-out panels on each resample (every view is saved there), as E143 "
    "and E152's part B did where they could",
    "step 2 beside, megamat's halves: every combination of the saved halves of the four stages (E148's: E136's split's "
    "two halves at the PN stages, every pair of the four flies at the claws and at the somata), each half by its own "
    "reading, the held-out readings against all their flies; E149's picks are saved on E136's halves only and are "
    "not read on the others",
    "step 2 beside, megamat's part of a class (outcome (g)): megamat's fall beyond its bar with no stage worse than its "
    "spread and no guard worse (E136's 'improves'), on each claw half with the other stages at the class's own half; "
    "it turns on the claw flies when it differs from its read-once value on a claw half",
    "step 2 beside, the held-out halves: each held-out reading against each half of every saved split (E150's own "
    "readings through E152's views, T only; validation2's six on all eight wirings where saved; set k's 'own_all' "
    "left out), megamat and the other readings as the class reads them",
    "step 3: E152's part B's parts (`part_list`: the whole panels, one odor left out of one panel at a time, the 200 "
    "two-thirds draws) in the part's own view only (the view that decides), the held-out somata on a part from "
    "E152's saved re-reads (its lock's rule after step 0's re-read check missed), their own and part B's units",
    '"stands through the odors" is E152\'s rule: the class as read once on every one-odor-left-out part read; a part '
    "where the class is not read leaves it undecided (None) unless it turns elsewhere; the two-thirds share is over "
    "the draws on which the class is read",
    '"stands": through the flies and through the odors; the outcomes are read on the settings at fixed scales as the '
    "lock defines them (JUDGMENTS 6: E139's and E141's records, each a record of its own, '<table>:<arm>'), every "
    'record beside',
    "(a): one or more hold as read once under strength with sharing and stand; (b): some hold as read once and none "
    "stands; (c) (none holds as read once) is step 1's, given beside; (d): a hold under sharing alone stands; (e): one "
    "of the lock's K or N (K_OR_N) holds and stands under strength with sharing; (g): megamat's part of a hold under "
    "strength with sharing turns on the claw flies",
    "a class whose identity fails (its read-once class under the adopted gate not as scored, the step-2 reader's "
    "read-once class not disco's, or its classes on E152's parts not part B's) gets no class through the samplings",
)


# ---------------------------------------------------------------------------
# small helpers

def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def row_key(record_key: str, gate: str) -> str:
    """disco's `classes` row key of a record under a gate ('e139_k_inhadd1000__strength_sharing')."""
    return f'{record_key}__{gate}'.replace(':', '_').replace('.', 'p').lower()


def _dicts(rows: Sequence[Tuple[str, str]], x: np.ndarray) -> Dict[Tuple[str, str], float]:
    return {r: float(v) for r, v in zip(rows, x) if np.isfinite(v)}


def gate_array(errs: Mapping[str, np.ndarray], gate: str) -> np.ndarray:
    """A gate's error from per-view arrays (disco's `gate_error` on arrays): the root mean square of the gate's views;
    KeyError where a view is absent."""
    vs = G.gate_views(gate)
    missing = [v for v in vs if v not in errs]
    if missing:
        raise KeyError(f'{gate}: no {missing} in the errors')
    return np.sqrt(np.mean([np.asarray(errs[v], dtype=float) ** 2 for v in vs], axis=0))


def megamat_part(res: Mapping) -> Optional[bool]:
    """Megamat's part of a class: its megamat stage error falls beyond the bar with no stage worse than its spread and no
    guard worse (E136's 'improves'); None where megamat is not read."""
    m = (res.get('comps') or {}).get('megamat')
    if res.get('cls') == NOT_READ or not m or not m.get('complete'):
        return None
    return bool(m.get('improves')) and not res.get('stage_worse') and not res.get('guard_worse')


# ---------------------------------------------------------------------------
# the class records under a gate

def _set_comparison(rec: dict, extra: dict, what: str, c: dict) -> None:
    kind, _, key = what.partition('/')
    if what == 'megamat':
        rec['megamat'] = c
    elif kind == 'stage' and key in (rec.get('stages') or {}):
        rec['stages'][key] = c
    elif kind == 'panel' and key in (rec.get('panels') or {}):
        rec['panels'][key] = c
    elif kind == 'beside' and key in (rec.get('panels_beside') or {}):
        rec['panels_beside'][key] = c
    elif what == 'adds/stage' and 'adds_vs_A0' in rec:
        rec['adds_vs_A0'] = c
    elif what == 'adds/downstream' and 'adds_downstream' in rec:
        rec['adds_downstream'] = c
    elif kind == 'vs_a1' and extra.get('against_a1'):
        sub, _, k = key.partition('/')
        a = extra['against_a1']
        if sub == 'megamat':
            a['megamat'] = c
        elif k in (a.get('panels') or {}):
            a['panels'][k] = c


def gate_record(cr: 'B.ClassRecord', once: Mapping, gate: str) -> 'B.ClassRecord':
    """A class record under a gate: as scored under the adopted gate; under another, every comparison it reads in the
    gate's error (not the guard's) replaced by its read-once value under the gate (`once`, disco's `classify` on the
    whole panels), so that what reclass_on takes as scored where a reference lacks a model or the family's eight
    wirings is the gate's."""
    if gate == ADOPTED:
        return cr
    rec, extra = copy.deepcopy(cr.rec), copy.deepcopy(cr.extra)
    for what, c in (once.get('comps') or {}).items():
        if what.startswith('guard/') or not isinstance(c, dict) or not c.get('complete'):
            continue
        _set_comparison(rec, extra, what, dict(c, source=f'read once under {gate}'))
    if 'against_a1' in rec and 'against_a1' in extra:
        rec['against_a1'] = extra['against_a1']
    return dataclasses.replace(cr, rec=rec, extra=extra)


def read_once(records: Sequence['B.ClassRecord'], values: Mapping[str, 'B.Values'],
              gates: Sequence[str] = GATES) -> Dict[str, Dict[str, dict]]:
    """Every record's class read once under each gate (disco's `classify` on `values`, per gate the whole panels'
    Values; the adopted gate's beside for "sharing at strength's cost")."""
    return {g: {cr.key: G.classify(g, cr, values[g], values[ADOPTED]) for cr in records} for g in gates}


def gate_records(records: Sequence['B.ClassRecord'], once: Mapping[str, Mapping[str, dict]],
                 gates: Sequence[str] = GATES) -> Dict[str, Dict[str, 'B.ClassRecord']]:
    return {g: {cr.key: gate_record(cr, once[g][cr.key], g) for cr in records} for g in gates}


# ---------------------------------------------------------------------------
# step 2's reader: many references of the flies at once (E143's weighting on E152's saved tables)

@dataclasses.dataclass
class Prepared:
    """A table's rows of one half prepared as `P.part_view` prepares them on the whole panel.

    Attributes:
        rows: the model rows (name, wiring).
        parts: per part, (flies x entries, rows x entries, the one-fly unit of all the flies).
    """
    rows: List[Tuple[str, str]]
    parts: Dict[str, Tuple[np.ndarray, np.ndarray, float]]


def prepare(t: 'P.Table', half: str = 'all', views: Sequence[str] = VIEWS_ALL, mode: str = 'own') -> Prepared:
    """A Table's rows of `half` on the whole panel, as `P.part_view(..., whole=True)` reads them (strength each row a
    multiple of its mean over the panel, sharing every pair, breadth's bins as saved; the one-fly unit from all the
    flies)."""
    from kcq import population_fit as PF
    sel = t.rows.get_level_values('half') == str(half)
    mp = {q: df[sel] for q, df in t.model_parts.items()}
    mp = {q: df.set_axis(df.index.droplevel('half'), axis=0) for q, df in mp.items()}
    parts = {}
    for view in views:
        for q in [q for q in mp if q.startswith(f'{view}/') and q in t.fly_parts]:
            if not q.startswith(('strength/', 'sharing/')):
                F = t.fly_parts[q].astype(float)
                M = mp[q].astype(float).reindex(columns=F.columns)
            else:
                F = P.restrict(t.fly_parts[q], q, t.odors, mode)
                M = P.restrict(mp[q], q, t.odors, mode).reindex(columns=F.columns)
            A = F.to_numpy(dtype=float)
            parts[q] = (A, M.to_numpy(dtype=float), float(PF._one_fly_unit(A)))
    idx = next(iter(mp.values())).index if mp else []
    return Prepared(rows=[(str(a), str(b)) for a, b in idx], parts=parts)


def weighted_errors(p: Prepared, W: np.ndarray, views: Sequence[str] = VIEWS_ALL, chunk: int = 128
                    ) -> Dict[str, np.ndarray]:
    """Every row's error per view against many references (`W`: references x flies weights, each reference the
    weighted mean of the flies' parts; E143's `_part_errors`), in all the flies' one-fly units, as `P.part_view` with
    `fly_weights` gives it for one reference. Returns per view references x rows."""
    W = np.atleast_2d(np.asarray(W, dtype=float))
    K = len(W)
    per = {}
    for q, (A, M, unit) in p.parts.items():
        fin = np.isfinite(A)
        with np.errstate(invalid='ignore', divide='ignore'):
            mu = (W @ np.where(fin, A, 0.0)) / (W @ fin.astype(float))
        out = np.full((K, M.shape[0]), np.nan)
        for a in range(0, K, chunk):
            D = M[None, :, :] - mu[a:a + chunk, None, :]
            ok = np.isfinite(D)
            n = ok.sum(axis=2)
            with np.errstate(invalid='ignore', divide='ignore'):
                rms = np.sqrt(np.where(ok, D ** 2, 0.0).sum(axis=2) / np.maximum(n, 1))
            out[a:a + chunk] = np.where(n > 0, rms, np.nan) / unit
        per[q] = out
    errs = {}
    for v in views:
        qs = [q for q in per if q.startswith(f'{v}/')]
        if qs:
            errs[v] = np.sqrt(np.mean([per[q] ** 2 for q in qs], axis=0))
    return errs


@dataclasses.dataclass
class FlyData:
    """What step 2 reads.

    Attributes:
        megamat: per megamat stage its Tables (E148's settings views, E149's picks' views), the same flies.
        panels: per held-out reading its Table (E152's views).
        draws: per reading ('megamat/<stage>' or a held-out reading) the resamples' fly indices (resamples x flies).
        halves: per megamat stage E136's split, {'a': 'sub:<fit half>', 'b': 'sub:<held-out half>'}.
    """
    megamat: Dict[str, List['P.Table']]
    panels: Dict[str, 'P.Table']
    draws: Dict[str, np.ndarray]
    halves: Dict[str, Dict[str, str]]


def _halves_of(t: 'P.Table') -> List[str]:
    return [h for h in dict.fromkeys(t.rows.get_level_values('half').astype(str)) if h.startswith('sub:')]


def table_errors(tables: Sequence['P.Table'], half: str, W: np.ndarray, views: Sequence[str] = VIEWS_ALL
                 ) -> Tuple[List[Tuple[str, str]], Dict[str, np.ndarray]]:
    """Every row of `tables` (the same flies) that holds `half`, its errors per view against the references of `W`
    (references x flies); a row met twice is read from the first table."""
    rows: List[Tuple[str, str]] = []
    out: Dict[str, List[np.ndarray]] = {}
    for t in tables:
        if half not in set(t.rows.get_level_values('half').astype(str)):
            continue
        p = prepare(t, half, views)
        e = weighted_errors(p, W, views)
        keep = [i for i, r in enumerate(p.rows) if r not in set(rows)]
        rows += [p.rows[i] for i in keep]
        for v, x in e.items():
            out.setdefault(v, []).append(x[:, keep])
    return rows, {v: np.concatenate(x, axis=1) for v, x in out.items()}


def _align(rows: Sequence[Tuple[str, str]], sub_rows: Sequence[Tuple[str, str]], x: np.ndarray) -> np.ndarray:
    """References x rows of `sub_rows` reindexed to `rows` (NaN where absent)."""
    pos = {r: i for i, r in enumerate(rows)}
    out = np.full((x.shape[0], len(rows)), np.nan)
    j = [pos[r] for r in sub_rows if r in pos]
    out[:, j] = x[:, [i for i, r in enumerate(sub_rows) if r in pos]]
    return out


def mega_stats(per_stage: Mapping[str, np.ndarray]) -> Dict[str, np.ndarray]:
    """Per statistic (E152's part B's Values.mega): each stage's error, the megamat stage error (the root mean square of
    the four stages') and the error after the PN dendrites, references x rows (NaN where a stage is missing)."""
    out = {s: per_stage[s] for s in STAGES}
    out['stage'] = np.sqrt(np.mean([per_stage[s] ** 2 for s in STAGES], axis=0))
    out['downstream'] = np.sqrt(np.mean([per_stage[s] ** 2 for s in DOWNSTREAM], axis=0))
    return out


@dataclasses.dataclass
class Refs:
    """Many references of the flies with every value a class reads on each, under every gate.

    Attributes:
        labels: per reference a dict naming it (kind and the halves or the resample's index).
        rows_mega: the megamat rows (name, wiring).
        mega: per gate, per half of E136's split ('a', 'b'), per statistic, references x rows.
        rows_panels: per held-out reading its rows.
        panels: per gate, per held-out reading, references x rows.
        guard: per held-out reading, references x rows of the error over every view (None where breadth is absent).
        guard_on: per held-out reading, per reference whether the guard is read there (else kept as scored).
        parted: per reference the readings read on it (a model missing there is 'not read', not as scored).
    """
    labels: List[dict]
    rows_mega: List[Tuple[str, str]]
    mega: Dict[str, Dict[str, Dict[str, np.ndarray]]]
    rows_panels: Dict[str, List[Tuple[str, str]]]
    panels: Dict[str, Dict[str, np.ndarray]]
    guard: Dict[str, Optional[np.ndarray]]
    guard_on: Dict[str, np.ndarray]
    parted: List[Tuple[str, ...]]

    @property
    def n(self) -> int:
        return len(self.labels)

    def values(self, k: int, gate: str) -> 'B.Values':
        """Reference k's Values under a gate (E152's part B's fields; megamat's halves 'a' and 'b')."""
        mega = {}
        for h in ('a', 'b'):
            src = self.mega[gate][h]
            if h == 'b' and self.mega[gate]['b'] is self.mega[gate]['a']:
                mega['b'] = mega['a']
                continue
            mega[h] = {st: _dicts(self.rows_mega, x[k]) for st, x in src.items()}
        panels = {r: _dicts(self.rows_panels[r], x[k]) for r, x in self.panels[gate].items()}
        guard = {r: (_dicts(self.rows_panels[r], self.guard[r][k])
                     if self.guard.get(r) is not None and self.guard_on[r][k] else None) for r in self.rows_panels}
        return B.Values(mega=mega, panels=panels, guard=guard, parted=self.parted[k])


def _gate_mega(per_stage_errs: Mapping[str, Mapping[str, np.ndarray]], gates: Sequence[str]
               ) -> Dict[str, Dict[str, np.ndarray]]:
    return {g: mega_stats({s: gate_array(per_stage_errs[s], g) for s in STAGES}) for g in gates}


def resample_refs(fd: FlyData, n_boot: Optional[int] = None, gates: Sequence[str] = GATES) -> Refs:
    """Step 2's references: each resample of `fd.draws` (the first `n_boot`, default all), then the unresampled flies;
    every model row read once against all the flies ('all' rows), the reference the drawn flies' mean (E143's
    `boot_weights`), megamat's four stages and the held-out readings on the same resample index; every reading read on
    each (parted), the guard read at the held-out readings."""
    from experiments import E143_megamat_fly_sampling as E143m

    def weights(reading: str) -> np.ndarray:
        d = fd.draws[reading]
        if n_boot is not None:
            d = d[:int(n_boot)]
        n = d.shape[1]
        return np.vstack([E143m.boot_weights(n, d), np.full((1, n), 1.0 / n)])

    per, rows_s = {}, {}
    for s in STAGES:
        rows_s[s], per[s] = table_errors(fd.megamat[s], 'all', weights(f'megamat/{s}'), ('strength', 'sharing'))
    rows = list(dict.fromkeys(r for s in STAGES for r in rows_s[s]))
    per = {s: {v: _align(rows, rows_s[s], x) for v, x in per[s].items()} for s in STAGES}
    K = next(iter(per[STAGES[0]].values())).shape[0]
    gm = _gate_mega(per, gates)
    mega = {g: {'a': gm[g], 'b': gm[g]} for g in gates}
    rows_p, panels, guard = {}, {g: {} for g in gates}, {}
    for r, t in fd.panels.items():
        rows_p[r], e = table_errors([t], 'all', weights(r), VIEWS_ALL)
        for g in gates:
            panels[g][r] = gate_array(e, g)
        guard[r] = gate_array(e, G.GATE_ALL) if 'breadth' in e else None
    labels = [dict(kind='resample', resample=i) for i in range(K - 1)] + [dict(kind='all flies', resample=-1)]
    return Refs(labels=labels, rows_mega=rows, mega=mega, rows_panels=rows_p, panels=panels, guard=guard,
                guard_on={r: np.ones(K, bool) for r in rows_p}, parted=[(MEGAMAT,) + tuple(rows_p)] * K)


def _stage_half_errors(fd: FlyData, gates: Sequence[str]):
    """Per megamat stage and saved half (each by its own reading), the rows and the per-view errors against the half."""
    out = {}
    for s in STAGES:
        t0 = fd.megamat[s][0]
        for h in _halves_of(t0):
            W = P.half_weights(t0, h)[None, :]
            out[(s, h)] = table_errors(fd.megamat[s], h, W, ('strength', 'sharing'))
    return out


def _whole_panels(fd: FlyData, gates: Sequence[str]):
    """Per held-out reading its rows, the gate errors against all its flies and the error over every view."""
    rows_p, panels, guard = {}, {g: {} for g in gates}, {}
    for r, t in fd.panels.items():
        n = len(t.flies)
        rows_p[r], e = table_errors([t], 'all', np.full((1, n), 1.0 / n), VIEWS_ALL)
        for g in gates:
            panels[g][r] = gate_array(e, g)
        guard[r] = gate_array(e, G.GATE_ALL) if 'breadth' in e else None
    return rows_p, panels, guard


def megamat_half_refs(fd: FlyData, gates: Sequence[str] = GATES, she=None, whole=None) -> Refs:
    """Step 2 beside: megamat against every combination of its stages' saved halves (each by its own reading; E148's),
    the held-out readings against all their flies (guard kept as scored); megamat read on each (parted)."""
    she = _stage_half_errors(fd, gates) if she is None else she
    rows_p, wpan, wguard = _whole_panels(fd, gates) if whole is None else whole
    rows = list(dict.fromkeys(r for (_, _), (rs, _) in she.items() for r in rs))
    halves = {s: [h for (st, h) in she if st == s] for s in STAGES}
    combos = list(itertools.product(*[halves[s] for s in STAGES]))
    K = len(combos)
    per = {s: {v: np.vstack([_align(rows, she[(s, c[i])][0], she[(s, c[i])][1][v]) for c in combos])
               for v in ('strength', 'sharing')} for i, s in enumerate(STAGES)}
    gm = _gate_mega(per, gates)
    mega = {g: {'a': gm[g], 'b': gm[g]} for g in gates}
    panels = {g: {r: np.repeat(x, K, axis=0) for r, x in wpan[g].items()} for g in gates}
    labels = [dict(kind='megamat halves', **{s: c[i] for i, s in enumerate(STAGES)}) for c in combos]
    return Refs(labels=labels, rows_mega=rows, mega=mega, rows_panels=rows_p, panels=panels,
                guard={r: (np.repeat(x, K, axis=0) if x is not None else None) for r, x in wguard.items()},
                guard_on={r: np.zeros(K, bool) for r in rows_p}, parted=[(MEGAMAT,)] * K)


def heldout_half_refs(fd: FlyData, gates: Sequence[str] = GATES, she=None, whole=None) -> Refs:
    """Step 2 beside: the read-once reference first (megamat against E136's halves by their own readings, the held-out
    readings against all their flies: the step-2 reader's identity with disco's step 1), then each held-out reading
    against each half of every saved split (by its own reading; set k's 'own_all' left out), megamat and the other
    readings as the class reads them; the varied reading read on it (parted) with its guard."""
    she = _stage_half_errors(fd, gates) if she is None else she
    rows_p, wpan, wguard = _whole_panels(fd, gates) if whole is None else whole
    rows = list(dict.fromkeys(r for (_, _), (rs, _) in she.items() for r in rs))
    one = {}
    for h in ('a', 'b'):
        per = {s: {v: _align(rows, she[(s, fd.halves[s][h])][0], she[(s, fd.halves[s][h])][1][v])
                   for v in ('strength', 'sharing')} for s in STAGES}
        one[h] = _gate_mega(per, gates)
    labels: List[dict] = [dict(kind='read once')]
    parted: List[Tuple[str, ...]] = [()]
    varied: List[Tuple[str, Optional[np.ndarray], Optional[np.ndarray]]] = [('', None, None)]
    for r, t in fd.panels.items():
        for h in _halves_of(t):
            W = P.half_weights(t, h)[None, :]
            rs, e = table_errors([t], h, W, VIEWS_ALL)
            gate_x = {g: _align(rows_p[r], rs, gate_array(e, g)) for g in gates}
            gx = _align(rows_p[r], rs, gate_array(e, G.GATE_ALL)) if 'breadth' in e else None
            labels.append(dict(kind='held-out halves', reading=r, half=h))
            parted.append((r,))
            varied.append((r, gate_x, gx))
    K = len(labels)
    mega = {g: {h: {st: np.repeat(x, K, axis=0) for st, x in one[h][g].items()} for h in ('a', 'b')} for g in gates}
    panels = {g: {r: np.repeat(x, K, axis=0) for r, x in wpan[g].items()} for g in gates}
    guard = {r: (np.repeat(x, K, axis=0) if x is not None else None) for r, x in wguard.items()}
    guard_on = {r: np.zeros(K, bool) for r in rows_p}
    for k, (r, gate_x, gx) in enumerate(varied):
        if not r:
            continue
        for g in gates:
            panels[g][r][k] = gate_x[g][0]
        if gx is not None and guard[r] is not None:
            guard[r][k] = gx[0]
            guard_on[r][k] = True
    return Refs(labels=labels, rows_mega=rows, mega=mega, rows_panels=rows_p, panels=panels, guard=guard,
                guard_on=guard_on, parted=parted)


REF_HALF = 'ref'                         # the reference's key in a Values with the read-once spreads beside
MAIN_SPREADS = 'read once'               # step 2 decides with every spread fixed at its read-once value (E143's)
BESIDE_SPREADS = 'per reference'         # beside: every spread the family's eight wirings against the same reference


def with_fixed_spreads(v: 'B.Values', once: 'B.Values', keep_s: bool = False) -> 'B.Values':
    """A reference's Values with every spread fixed at its read-once value under the gate (E143's convention): where
    the reference stands for both halves of E136's split (a resample, a combination of megamat's halves), megamat's
    values under REF_HALF and the read-once half b's beside (reclass_on takes its spreads from half b; the records are
    read with half REF_HALF); the family's S wirings left out at the held-out readings (unless `keep_s`, for a class
    read on S wirings), so that their spreads are the gate's record's (read once, `gate_record`)."""
    keep = (lambda d: dict(d)) if keep_s else \
        (lambda d: {k: x for k, x in d.items() if not (k[0] == FAMILY and k[1] in P.S_WIRINGS)})
    mega = {REF_HALF: v.mega['b'], 'b': once.mega['b']} if v.mega['a'] is v.mega['b'] else v.mega
    return B.Values(mega=mega, panels={r: keep(d) for r, d in v.panels.items()},
                    guard={r: (keep(d) if d is not None else None) for r, d in v.guard.items()}, parted=v.parted)


def _reads_s(cr: 'B.ClassRecord') -> bool:
    return bool(set(cr.wirings) & set(P.S_WIRINGS))


def classify_refs(refs: Refs, records: Sequence['B.ClassRecord'], recs: Mapping[str, Mapping[str, 'B.ClassRecord']],
                  gates: Sequence[str] = GATES, log: Optional[Callable[[str], None]] = None,
                  fixed: Optional[Mapping[str, 'B.Values']] = None) -> pd.DataFrame:
    """Every record's class on every reference under every gate (disco's `classify` on the gate's record): rows
    (reference, its label, gate, record, cls, megamat's part, fall, spreads). With `fixed` (per gate the read-once
    Values) each reference is read with its spreads fixed at their read-once values (`with_fixed_spreads`; spreads
    MAIN_SPREADS; a class read on S wirings keeps the family's S wirings at the held-out readings, so that its spreads
    there are the reference's) and with the spreads per reference beside (BESIDE_SPREADS)."""
    out = []
    t0 = time.time()
    ref_recs = {g: {k: dataclasses.replace(cr, half=REF_HALF) for k, cr in d.items()} for g, d in recs.items()}
    for k in range(refs.n):
        sv = refs.values(k, ADOPTED)
        vals = {g: (sv if g == ADOPTED else refs.values(k, g)) for g in gates}
        modes = [(BESIDE_SPREADS, {False: vals}, recs)]
        if fixed is not None:
            both = sv.mega['a'] is sv.mega['b']
            fv = {s_: {g: with_fixed_spreads(vals[g], fixed[g], s_) for g in gates} for s_ in (False, True)}
            modes.insert(0, (MAIN_SPREADS, fv, ref_recs if both else recs))
        for mode, vs, rs in modes:
            for cr in records:
                v = vs[_reads_s(cr)] if len(vs) > 1 else vs[False]
                for g in gates:
                    res = G.classify(g, rs[g][cr.key], v[g], v[ADOPTED])
                    out.append(dict(ref=k, **refs.labels[k], gate=g, record=cr.key, cls=res['cls'],
                                    megamat_part=megamat_part(res), fall=res.get('fall', np.nan), spreads=mode))
        if log is not None and (k % 200 == 0 or k == refs.n - 1):
            log(f'E153 steps 2-3: reference {k + 1} of {refs.n} ({refs.labels[k]["kind"]}), {time.time() - t0:.0f} s')
    return pd.DataFrame(out)


# ---------------------------------------------------------------------------
# step 3's sources: E152's part B's Source under a gate

def reread_rows() -> Optional[pd.DataFrame]:
    """E152's saved re-reads against all the flies (disco's `reread_table`, its three kinds, and part B's own units,
    results/E152_odor_sampling/reread/part_b/, which E152's part B read), with a column per gate ('gate:<gate>');
    None while none is written."""
    try:
        x = P.reread_table()
    except FileNotFoundError:
        return None
    d = P.results_dir() / 'reread' / B.REREAD_B_KIND
    fs = sorted(d.glob('u*.parquet')) if d.is_dir() else []
    if fs:
        x = pd.concat([x] + [pd.read_parquet(f) for f in fs], ignore_index=True)
        for c in ('name', 'wiring', 'reading', 'part', 'half'):
            x[c] = x[c].astype(str)
        x = x.drop_duplicates(['name', 'wiring', 'reading', 'part', 'half'], keep='first')
    x = x[x['half'].astype(str) == P.HALF_ALL].reset_index(drop=True)
    for g in GATES:
        x[f'gate:{g}'] = G.gate_error(x, g).to_numpy()
    return x


def odor_sources(rows: Optional[pd.DataFrame] = None, gates: Sequence[str] = GATES) -> Tuple[Dict[str, 'B.Source'], dict]:
    """Per gate E152's part B's Source: the saved parts' errors under the gate (disco's `gate_errors`, E149's picks at
    megamat beside), the held-out somata on a part from E152's saved re-reads under the gate, the guard from the
    re-reads' error over every view, the draws (disco's E152 `leave_one_out` and `two_thirds`). Returns (the sources,
    a record of what was read)."""
    from experiments import E143_megamat_fly_sampling as E143m
    rows = reread_rows() if rows is None else rows
    readings = [f'megamat/{s}' for s in STAGES] + list(HELDOUT_READINGS)
    odors = {r: tuple(P.reading_odors(r)) for r in readings}
    halves = {}
    for s in STAGES:
        fit, held = E143m.e136_split(len(P.reading_flies(f'megamat/{s}')))
        halves[s] = {'a': P.E150.sub_name(fit), 'b': P.E150.sub_name(held)}
    missing: List[str] = []

    def errors_of(gate: str):
        def errors(reading: str, od: Tuple[str, ...], half: str, mode: str) -> pd.Series:
            try:
                return G.gate_errors(reading, tuple(od), half, gate, mode)
            except FileNotFoundError:
                if reading not in missing:
                    missing.append(reading)
                return pd.Series(dtype=float, index=pd.MultiIndex.from_tuples([], names=['name', 'wiring']))
        return errors

    guard = B.reread_guard(rows) if rows is not None else None
    out = {g: B.Source(errors=errors_of(g), odors=odors, halves=halves, leave_one_out=P.leave_one_out,
                       two_thirds=P.two_thirds, guard=guard,
                       reread=B.reread_lookup(f'gate:{g}', rows) if rows is not None else None) for g in gates}
    info = dict(reread_rows=int(len(rows)) if rows is not None else 0,
                reread_parts=int(rows[['reading', 'part']].drop_duplicates().shape[0]) if rows is not None else 0,
                missing=missing)
    return out, info


def classify_parts(sources: Mapping[str, 'B.Source'], parts: Sequence['B.Part'], records: Sequence['B.ClassRecord'],
                   recs: Mapping[str, Mapping[str, 'B.ClassRecord']], gates: Sequence[str] = GATES,
                   heldout: str = 'reread', log: Optional[Callable[[str], None]] = None) -> pd.DataFrame:
    """Every record's class on every part under every gate (E152's part B's `compute_values` in the part's own view,
    the held-out somata on a part from `heldout`; disco's `classify` on the gate's record): rows (kind, group, label,
    draw, gate, record, cls, megamat's part, fall)."""
    out = []
    t0 = time.time()
    for i, part in enumerate(parts):
        vals = {g: B.compute_values(sources[g], part.assignment, 'own', heldout) for g in gates}
        for g in gates:
            for cr in records:
                res = G.classify(g, recs[g][cr.key], vals[g], vals[ADOPTED])
                out.append(dict(kind=part.kind, group=part.group, label=part.label, draw=part.draw, gate=g,
                                record=cr.key, cls=res['cls'], megamat_part=megamat_part(res),
                                fall=res.get('fall', np.nan)))
        if log is not None and (i % 25 == 0 or i == len(parts) - 1):
            log(f'E153 steps 2-3: part {i + 1} of {len(parts)} ({part.kind} {part.group} {part.label}), '
                f'{time.time() - t0:.0f} s')
    return pd.DataFrame(out)


# ---------------------------------------------------------------------------
# the summaries

def _shares(x: pd.Series) -> Dict[str, float]:
    return {str(k): float(v) for k, v in x.value_counts(normalize=True).sort_index().items()} if len(x) else {}


def fly_leads(flies: pd.DataFrame, once: Mapping[Tuple[str, str], str], draws: Mapping[str, np.ndarray],
              fly_names: Mapping[str, Sequence[str]]) -> pd.DataFrame:
    """Leads (rule 4): per gate and record whose class turns on some resamples but not all, per reading and fly, the
    share of the resamples that turn among those without the fly, beside the share among those with it."""
    rows = []
    rs = flies[flies['kind'] == 'resample']
    if 'spreads' in rs.columns and (rs['spreads'] == MAIN_SPREADS).any():
        rs = rs[rs['spreads'] == MAIN_SPREADS]
    for (g, key), x in rs.groupby(['gate', 'record'], sort=False):
        c0 = once.get((g, key))
        x = x[x['cls'] != NOT_READ].sort_values('resample')
        if not len(x):
            continue
        turn = (x['cls'] != c0).to_numpy()
        if turn.all() or not turn.any():
            continue
        idx = x['resample'].to_numpy(dtype=int)
        for r, d in draws.items():
            d = d[idx]
            for j, fl in enumerate(fly_names.get(r, [str(i) for i in range(d.shape[1])])):
                absent = (d == j).sum(axis=1) == 0
                if absent.all() or not absent.any():
                    continue
                rows.append(dict(key=row_key(key, g), gate=g, record=key, reading=r, fly=str(fl), fly_index=j,
                                 n_without=int(absent.sum()), turn_without=float(turn[absent].mean()),
                                 turn_with=float(turn[~absent].mean()),
                                 lead=float(turn[absent].mean() - turn[~absent].mean())))
    return pd.DataFrame(rows)


def _stands_odors(loo: pd.DataFrame, c0: str) -> Tuple[Optional[bool], List[str], int, int]:
    read = loo[loo['cls'] != NOT_READ]
    turns = read[read['cls'] != c0]
    unread = loo[loo['cls'] == NOT_READ]
    stands = False if len(turns) else (None if len(unread) or not len(loo) else True)
    return stands, [f'{r.group}:{r.label} -> {r.cls}' for r in turns.itertuples()], int(len(read)), int(len(unread))


def summarize(records: Sequence['B.ClassRecord'], once: Mapping[str, Mapping[str, dict]], flies: pd.DataFrame,
              halves: pd.DataFrame, odors: pd.DataFrame, fd_halves: Mapping[str, Mapping[str, str]],
              leads: Optional[pd.DataFrame] = None, e143: Optional[Mapping[Tuple[str, str], float]] = None,
              e152: Optional[Mapping[Tuple[str, str], dict]] = None, identity: Optional[pd.DataFrame] = None,
              gates: Sequence[str] = GATES) -> pd.DataFrame:
    """One row per record and gate: its class read once (with its wording), through the flies (the share of the
    resamples, "stands through the flies", the classes on the resamples, the unresampled flies' class, the leads),
    through megamat's halves (the share, the halves it turns on, megamat's part on the claws' halves), through the
    held-out halves (the share per reading), through the odors (E152's rule, the odors it turns with, the two-thirds
    share), "stands", and beside the adopted gate's shares and the published ones (E143's, E152's part B's)."""
    rows = []
    idt = identity.set_index(['record', 'gate']) if identity is not None and len(identity) else None
    for g in gates:
        for cr in records:
            res = once[g][cr.key]
            c0 = res['cls']
            part0 = megamat_part(res)
            row = dict(key=row_key(cr.key, g), record=cr.key, record_id=f'{cr.table}:{cr.arm}', table=cr.table,
                       arm=cr.arm, name=cr.name, gate=g, gate_name=G.GATE_NAMES[g],
                       fixed_scale=cr.table in FIXED_SCALE_TABLES, cls_scored=cr.cls_scored,
                       cls_once=c0, wording_once=G.wording(c0, g), megamat_part_once=part0,
                       fall_once=res.get('fall', np.nan), marks_once='; '.join(dict.fromkeys(res.get('marks') or [])),
                       sharing_at_strength_cost='; '.join(res.get('sharing_at_strength_cost') or []))
            ok = True
            if idt is not None and (cr.key, g) in idt.index:
                ok = bool(idt.loc[(cr.key, g), 'identity'])
                row['identity_why'] = idt.loc[(cr.key, g), 'why']
            row['identity'] = ok
            # through the flies
            f = flies[(flies['gate'] == g) & (flies['record'] == cr.key)] if len(flies) else flies
            if len(f) and 'spreads' in f.columns:
                ff = f[(f['spreads'] == BESIDE_SPREADS) & (f['kind'] == 'resample') & (f['cls'] != NOT_READ)]
                row['share_flies_per_reference'] = float((ff['cls'] == c0).mean()) if len(ff) else np.nan
                row['stands_flies_per_reference'] = bool(row['share_flies_per_reference'] >= STANDS_SHARE) \
                    if len(ff) and ok else None
                if (f['spreads'] == MAIN_SPREADS).any():
                    f = f[f['spreads'] == MAIN_SPREADS]
            fr = f[f['kind'] == 'resample'] if len(f) else f
            frr = fr[fr['cls'] != NOT_READ] if len(fr) else fr
            share = float((frr['cls'] == c0).mean()) if len(frr) else np.nan
            row.update(n_resamples=int(len(fr)), n_resamples_read=int(len(frr)), share_flies=share,
                       stands_flies=(None if not ok or not len(frr) else bool(share >= STANDS_SHARE)),
                       shares_flies=json.dumps(_shares(frr['cls'])) if len(frr) else '{}',
                       cls_all_flies=(f.loc[f['kind'] == 'all flies', 'cls'].iloc[0]
                                      if len(f) and (f['kind'] == 'all flies').any() else None))
            if leads is not None and len(leads):
                ld = leads[(leads['gate'] == g) & (leads['record'] == cr.key)].sort_values('lead', ascending=False)
                row['flies_turn_with'] = '; '.join(f'{r.reading}:{r.fly} (+{r.lead:.2f})'
                                                   for r in ld.head(3).itertuples() if r.lead > 0)
            if e143 is not None:
                row['share_flies_e143'] = e143.get((cr.table, cr.arm), np.nan) if g == ADOPTED else np.nan
            # through megamat's halves and the held-out halves
            h = halves[(halves['gate'] == g) & (halves['record'] == cr.key)] if len(halves) else halves
            if len(h) and 'spreads' in h.columns and (h['spreads'] == MAIN_SPREADS).any():
                h = h[h['spreads'] == MAIN_SPREADS]
            mh = h[h['kind'] == 'megamat halves'] if len(h) else h
            mhr = mh[mh['cls'] != NOT_READ] if len(mh) else mh
            row.update(n_megamat_halves=int(len(mh)), n_megamat_halves_read=int(len(mhr)),
                       share_megamat_halves=float((mhr['cls'] == c0).mean()) if len(mhr) else np.nan)
            own = {s: fd_halves[s][cr.half] for s in STAGES} if fd_halves else {}
            turn_with, by_stage = [], {}
            for s in STAGES:
                if not len(mh) or s not in mh.columns:
                    continue
                others = np.ones(len(mh), bool)
                for o in STAGES:
                    if o != s:
                        others &= (mh[o] == own[o]).to_numpy()
                x = mh[others]
                by_stage[s] = {str(r[s]): (r['cls'], r['megamat_part']) for _, r in x.iterrows()}
                turn_with += [f'{s}:{hh} -> {c}' for hh, (c, _) in by_stage[s].items() if c not in (c0, NOT_READ)]
            row['megamat_halves_turn_with'] = '; '.join(turn_with)
            for s, lab in ((CLAW, 'claw'), ('kc_soma', 'soma'), ('pn_bouton', 'bouton'), ('pn_dendrite', 'dendrite')):
                parts = [p for _, p in (by_stage.get(s) or {}).values() if p is not None]
                row[f'{lab}_classes'] = json.dumps({hh: c for hh, (c, _) in (by_stage.get(s) or {}).items()})
                row[f'{lab}_part_turns'] = (None if part0 is None or not parts else bool(any(p != part0 for p in parts)))
            hh = h[h['kind'] == 'held-out halves'] if len(h) else h
            hhr = hh[hh['cls'] != NOT_READ] if len(hh) else hh
            per_r = {r: float((x['cls'] == c0).mean()) for r, x in hhr.groupby('reading')} if len(hhr) else {}
            row.update(heldout_halves_share=json.dumps(per_r),
                       heldout_halves_turn_with='; '.join(f'{r} ({s:.2f})' for r, s in per_r.items() if s < 1))
            ro = h[h['kind'] == 'read once'] if len(h) else h
            row['cls_once_reader'] = ro['cls'].iloc[0] if len(ro) else None
            # through the odors
            o = odors[(odors['gate'] == g) & (odors['record'] == cr.key)] if len(odors) else odors
            loo = o[o['kind'] == 'leave_one_out'] if len(o) else o
            stands_o, turns, n_read, n_unread = _stands_odors(loo, c0) if len(loo) else (None, [], 0, 0)
            if not ok:
                stands_o = None
            tt = o[(o['kind'] == 'two_thirds') & (o['cls'] != NOT_READ)] if len(o) else o
            whole = o[o['kind'] == 'whole'] if len(o) else o
            row.update(cls_whole_part=whole['cls'].iloc[0] if len(whole) else None,
                       n_leave_one_out=int(len(loo)), n_loo_read=int(n_read), n_loo_not_read=int(n_unread),
                       stands_odors=stands_o, odors_turn_with='; '.join(turns),
                       n_two_thirds_read=int(len(tt)), share_two_thirds=float((tt['cls'] == c0).mean()) if len(tt)
                       else np.nan, shares_two_thirds=json.dumps(_shares(tt['cls'])) if len(tt) else '{}')
            if e152 is not None and g == ADOPTED:
                p = e152.get((cr.table, cr.arm)) or {}
                row.update(share_two_thirds_e152=p.get('share_two_thirds', np.nan), stands_odors_e152=p.get('stands'))
            sf, so = row['stands_flies'], row['stands_odors']
            if not ok:
                row['stands'] = None
            elif sf is False or so is False:
                row['stands'] = False
            else:
                row['stands'] = True if (sf and so) else None
            sff = row.get('stands_flies_per_reference')
            row['stands_per_reference'] = (None if not ok or sff is None or so is None and sff else
                                           bool(sff and so))
            row['verdict'] = verdict(c0, g, sf, so, ok)
            rows.append(row)
    df = pd.DataFrame(rows)
    if len(df):     # the adopted gate's shares beside each gate's
        ad = df[df['gate'] == ADOPTED].set_index('record')
        for c in ('share_flies', 'share_flies_per_reference', 'share_two_thirds', 'cls_once'):
            if c not in ad.columns:
                continue
            df[f'{c}_adopted'] = df['record'].map(ad[c])
    return df


def verdict(cls: str, gate: str, stands_flies: Optional[bool], stands_odors: Optional[bool], identity: bool) -> str:
    """A class's verdict in words, conditional under a gate other than the adopted one (disco's `wording`)."""
    if not identity:
        return 'no class: identity fails'
    w = G.wording(cls, gate)
    if stands_flies and stands_odors:
        return f'{w}; stands through the flies and the odors'
    bits = []
    if stands_flies is not None:
        bits.append('stands through the flies' if stands_flies else 'turns with the flies')
    if stands_odors is not None:
        bits.append('stands through the odors' if stands_odors else 'turns with an odor')
    else:
        bits.append('undecided through the odors (parts not read)')
    return f'{w}; ' + ', '.join(bits)


def outcomes(summary: pd.DataFrame, fixed_tables: Sequence[str] = FIXED_SCALE_TABLES,
             k_or_n: Sequence[str] = K_OR_N) -> dict:
    """The entry's outcomes of steps 2 and 3, read on the settings at fixed scales as the lock defines them (the
    records of `fixed_tables`, each '<table>:<arm>' a record of its own; a record whose identity fails is left out):
    (a) one or more hold as read once under strength with sharing and stand; (b) some hold as read once and none stands;
    (c) none holds as read once (step 1's, beside); (d) a hold under sharing alone stands; (e) one of `k_or_n` holds and
    stands under strength with sharing; (g) megamat's part of a hold under strength with sharing turns on the claw
    flies. Every reading is given over all the records beside ('all_records'). Returns 'outcomes' (the letters among
    (a), (b), (d), (e) and (g) that apply; the first of (a) and (b) where one applies) and each reading."""
    def reading(s: pd.DataFrame) -> dict:
        def ids(x: pd.DataFrame) -> List[str]:
            return list(dict.fromkeys(x['record_id']))
        sg = s[s['gate'] == OUTCOME_GATE]
        holds = sg[sg['cls_once'] == 'holds']
        stand = holds[holds['stands'] == True]      # noqa: E712 (None stays out)
        sh = s[(s['gate'] == SHARING) & (s['cls_once'] == 'holds')]
        sh_stand = sh[sh['stands'] == True]         # noqa: E712
        e = stand[stand['record_id'].isin(list(k_or_n))]
        g = holds[holds['claw_part_turns'] == True]     # noqa: E712
        c_ = 'stands_per_reference'
        fx = holds[holds[c_] == True] if c_ in holds else holds.iloc[:0]     # noqa: E712
        fxs = sh[sh[c_] == True] if c_ in sh else sh.iloc[:0]                # noqa: E712
        return dict(
            spreads_per_reference=dict(a=ids(fx), d=ids(fxs), e=ids(fx[fx['record_id'].isin(list(k_or_n))]),
                                       note="beside: the resamples read with every spread the family's eight wirings "
                                            'against the same resample; the outcomes are read with the spreads fixed '
                                            "at their read-once values (E143's convention)"),
            a=dict(holds=bool(len(stand)), records=ids(stand)),
            b=dict(holds=bool(len(holds) and not len(stand)), holds_once=ids(holds),
                   undecided=ids(holds[holds['stands'].isna()])),
            c=dict(holds=not bool(len(holds)), note="step 1's reading (disco's), given beside"),
            d=dict(holds=bool(len(sh_stand)), records=ids(sh_stand), holds_once=ids(sh)),
            e=dict(holds=bool(len(e)), records=ids(e),
                   k_or_n_holding_once=ids(holds[holds['record_id'].isin(list(k_or_n))])),
            g=dict(holds=bool(len(g)), records=ids(g), read=ids(holds[holds['claw_part_turns'].notna()]),
                   claw_classes={r.record_id: json.loads(r.claw_classes) for r in holds.itertuples()}))
    ok = summary['identity'].astype(bool)
    read = reading(summary[summary['table'].isin(list(fixed_tables)) & ok])
    read['all_records'] = {k: v for k, v in reading(summary[ok]).items() if k not in ('c', 'spreads_per_reference')}
    letters = [k for k in ('a', 'b') if read[k]['holds']][:1] + [k for k in ('d', 'e', 'g') if read[k]['holds']]
    return dict(outcomes=letters, readings=read, gate=OUTCOME_GATE, fixed_scale_tables=list(fixed_tables),
                k_or_n=list(k_or_n))


# ---------------------------------------------------------------------------
# the identities

def identity_table(records: Sequence['B.ClassRecord'], once: Mapping[str, Mapping[str, dict]], halves: pd.DataFrame,
                   odors: pd.DataFrame, e152_parts: Optional[pd.DataFrame] = None,
                   step1: Optional[Mapping[str, str]] = None, gates: Sequence[str] = GATES) -> pd.DataFrame:
    """Per record and gate: the read-once class under the adopted gate as scored; the read-once class disco's step 1's
    (`step1`: step1_classes.csv's class per row key, where written); the step-2 reader's read-once class and step 3's
    whole panels the read-once class; under the adopted gate, every class on E152's parts as E152's part B gave it in the
    part's own view (`e152_parts`: part_b_classes.csv's rows)."""
    rows = []
    e152 = None
    if e152_parts is not None and len(e152_parts):
        x = e152_parts[e152_parts['mode'] == 'own']
        e152 = {(r.table, r.arm, r.kind, str(r.group) if isinstance(r.group, str) else '', str(r.label)): r.cls
                for r in x.itertuples()}
    for g in gates:
        for cr in records:
            c0 = once[g][cr.key]['cls']
            why = []
            if g == ADOPTED and c0 != cr.cls_scored:
                why.append(f'read once {c0}, as scored {cr.cls_scored}')
            s1 = (step1 or {}).get(row_key(cr.key, g))
            if s1 is not None and s1 != c0:
                why.append(f"step 1's {s1}")
            h = halves[(halves['gate'] == g) & (halves['record'] == cr.key) & (halves['kind'] == 'read once')] \
                if len(halves) else halves
            if len(h) and 'spreads' in h.columns:
                h = h[h['spreads'] == MAIN_SPREADS]
            if len(h) and h['cls'].iloc[0] != c0:
                why.append(f"step 2's reader {h['cls'].iloc[0]}")
            o = odors[(odors['gate'] == g) & (odors['record'] == cr.key)] if len(odors) else odors
            w = o[o['kind'] == 'whole'] if len(o) else o
            if len(w) and w['cls'].iloc[0] != c0:
                why.append(f"step 3's whole {w['cls'].iloc[0]}")
            n_cmp = n_diff = 0
            if e152 is not None and g == ADOPTED and len(o):
                for r in o.itertuples():
                    k = (cr.table, cr.arm, r.kind, r.group if isinstance(r.group, str) else '', str(r.label))
                    if k in e152:
                        n_cmp += 1
                        n_diff += int(e152[k] != r.cls)
                if n_diff:
                    why.append(f"{n_diff} of {n_cmp} parts differ from E152's part B")
            rows.append(dict(key=row_key(cr.key, g), record=cr.key, gate=g, cls_once=c0, n_e152_parts=n_cmp,
                             n_e152_differ=n_diff, identity=not why, why='; '.join(why)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the run

OUTPUTS: Dict[str, str] = dict(classes='steps23_classes.csv', flies='steps23_flies.parquet',
                               odors='steps23_odors.parquet', leads='steps23_fly_leads.csv',
                               identity='steps23_identity.csv', summary_json='steps23_summary.json',
                               provenance='provenance_steps23.json')


def _write(df: pd.DataFrame, path: Path) -> Path:
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    if path.suffix == '.parquet':
        df.to_parquet(tmp, index=False)
    else:
        df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _write_json(path: Path, obj) -> Path:
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=B._jsonable) + '\n')
    os.replace(tmp, path)
    return path


def fly_data() -> Tuple[FlyData, dict]:
    """Step 2's data: E148's settings views and E149's picks' views per megamat stage (E152's `megamat_table`,
    disco's `e149_tables`), E152's held-out views, E143's draws on E143's committed lock (its flies checked against
    the views'), E136's split of each stage. Returns (the data, the flies' names per reading)."""
    from experiments import E143_megamat_fly_sampling as E143m
    lock143 = E143m.require_lock()
    d143 = E143m.resamples(lock143)
    e149 = G.e149_tables()
    mega = {s: [P.megamat_table(s)] + ([e149[s]] if s in e149 else []) for s in STAGES}
    panels = {r: P.heldout_table(r) for r in HELDOUT_READINGS}
    draws, names = {}, {}
    for s in STAGES:
        key = E143m.megamat_key(s)
        fl = [str(f) for f in E143m.lock_flies(lock143, key)]
        if fl != list(mega[s][0].flies):
            raise RuntimeError(f"{s}: E143's flies {fl} are not the views' {list(mega[s][0].flies)}")
        draws[f'megamat/{s}'], names[f'megamat/{s}'] = d143[key], fl
    for r in HELDOUT_READINGS:
        key = CLASS_KEY_OF[r]
        fl = [str(f) for f in E143m.lock_flies(lock143, key)]
        if fl != list(panels[r].flies):
            raise RuntimeError(f"{r}: E143's flies are not the views'")
        draws[r], names[r] = d143[key], fl
    halves = {}
    for s in STAGES:
        fit, held = E143m.e136_split(len(mega[s][0].flies))
        halves[s] = {'a': P.E150.sub_name(fit), 'b': P.E150.sub_name(held)}
    return FlyData(megamat=mega, panels=panels, draws=draws, halves=halves), dict(
        flies=names, e143_lock_sha256=lock143.get('sha256'), n_boot=int(next(iter(d143.values())).shape[0]))


def published() -> Tuple[Dict[Tuple[str, str], float], Dict[Tuple[str, str], dict], Optional[pd.DataFrame]]:
    """The adopted gate's published shares: E143's class_shares.csv (share of the resamples giving the class as scored)
    and E152's part B in the part's own view (from part_b_classes.csv: stands through the odors, the share of the
    two-thirds draws), with part B's class rows."""
    e143 = {}
    p = H.shared_dir() / 'results' / 'E143_megamat_fly_sampling' / 'class_shares.csv'
    if p.exists():
        inv = {v: k for k, v in E143_TABLES.items()}
        for r in pd.read_csv(p).itertuples():
            e143[(inv.get(r.table, r.table), str(r.arm))] = float(r.share_scored)
    e152, parts = {}, None
    p = P.results_dir() / B.OUTPUTS['classes']
    if p.exists():
        parts = pd.read_csv(p, keep_default_na=False, na_values=[''])
        parts['group'] = parts['group'].fillna('').astype(str)
        parts['label'] = parts['label'].astype(str)
        own = parts[parts['mode'] == 'own']
        for (t, a), x in own.groupby(['table', 'arm'], sort=False):
            loo = x[(x['kind'] == 'leave_one_out') & x['read'].astype(str).isin(['True', 'true'])]
            tt = x[(x['kind'] == 'two_thirds') & x['read'].astype(str).isin(['True', 'true'])]
            same = lambda y: y['cls'] == y['cls_scored']        # noqa: E731
            e152[(t, a)] = dict(stands=bool(same(loo).all()) if len(loo) else None,
                                share_two_thirds=float(same(tt).mean()) if len(tt) else np.nan)
    return e143, e152, parts


def score_dict(summ: pd.DataFrame, oc: Mapping, ident: pd.DataFrame, n: Optional[Mapping] = None) -> dict:
    """The dict disco's score reads (`score_steps_2_3`): 'outcomes' (the letters among (a), (b), (d), (e) and (g) that
    apply), 'readings' (each outcome's, (c) beside), 'classes' (per disco's row key: the class read once with its
    wording and verdict, through the flies and the odors), the identities and the counts."""
    classes = {r.key: dict(record=r.record, record_id=r.record_id, gate=r.gate, cls_scored=r.cls_scored,
                           cls_once=r.cls_once, wording=r.wording_once, verdict=r.verdict, share_flies=r.share_flies,
                           stands_flies=r.stands_flies, flies_turn_with=getattr(r, 'flies_turn_with', ''),
                           share_flies_per_reference=getattr(r, 'share_flies_per_reference', None),
                           stands_flies_per_reference=getattr(r, 'stands_flies_per_reference', None),
                           share_megamat_halves=r.share_megamat_halves, claw_part_turns=r.claw_part_turns,
                           stands_odors=r.stands_odors, odors_turn_with=r.odors_turn_with,
                           share_two_thirds=r.share_two_thirds, stands=r.stands, identity=r.identity)
               for r in summ.itertuples()}
    return dict(outcomes=list(oc['outcomes']), readings=oc['readings'], outcome_gate=OUTCOME_GATE,
                fixed_scale_tables=list(FIXED_SCALE_TABLES), k_or_n=list(K_OR_N), classes=classes,
                identity=dict(n=int(len(ident)), passed=int(ident['identity'].sum()) if len(ident) else 0,
                              failed=list(ident.loc[~ident['identity'], 'key']) if len(ident) else [],
                              e152_parts_compared=int(ident['n_e152_parts'].sum()) if len(ident) else 0,
                              e152_parts_differ=int(ident['n_e152_differ'].sum()) if len(ident) else 0),
                n=dict(n or {}))


def run_core(records: Sequence['B.ClassRecord'], srcs: Mapping[str, 'B.Source'], fd: FlyData,
             n_resamples: Optional[int] = None, n_two_thirds: Optional[int] = None, halves: bool = True,
             odors: bool = True, log: Optional[Callable[[str], None]] = None, gates: Sequence[str] = GATES):
    """The classes read once under each gate (step 3's sources on the whole panels: disco's step 1 reading), the gate's
    records, and every class on step 2's references (the resamples, then the held-out halves with the read-once
    reference first, then megamat's halves) and on step 3's parts. Returns (once, flies, halves, odors, parts)."""
    t0 = time.time()
    whole = {g: B.compute_values(srcs[g], {}, 'own', 'reread') for g in gates}
    once = read_once(records, whole, gates)
    recs = gate_records(records, once, gates)
    if log:
        log(f'E153 steps 2-3: read once, {time.time() - t0:.0f} s')
    she = _stage_half_errors(fd, gates)
    wp = _whole_panels(fd, gates)
    ho = heldout_half_refs(fd, gates, she, wp)
    fixed = {g: ho.values(0, g) for g in gates}         # the read-once reference (step 2's reader)
    flies = classify_refs(resample_refs(fd, n_resamples, gates), records, recs, gates, log=log, fixed=fixed)
    hv = pd.DataFrame()
    if halves:
        hv = pd.concat([classify_refs(ho, records, recs, gates, log=log, fixed=fixed),
                        classify_refs(megamat_half_refs(fd, gates, she, wp), records, recs, gates, log=log,
                                      fixed=fixed)],
                       ignore_index=True)
    od = pd.DataFrame()
    parts: List['B.Part'] = []
    if odors:
        parts = B.part_list(srcs[ADOPTED], n_two_thirds)
        od = classify_parts(srcs, parts, records, recs, gates, log=log)
    return once, flies, hv, od, parts


def steps23(lock: Optional[Mapping] = None, out: Optional[Path] = None, n_resamples: Optional[int] = None,
            n_two_thirds: Optional[int] = None, halves: bool = True, odors: bool = True, verbose: bool = True) -> dict:
    """Steps 2 and 3 on disco's committed lock (`G.require_lock`; refuses before it): the classes read once under each
    gate, through the flies (E143's resamples, megamat's and the held-out halves beside) and through the odors (E152's
    parts), the summaries, the identities and the outcomes, written to `out` (default disco's `results_dir()`). A run
    with fewer resamples or draws, or without the halves or the odors, is partial (files '_partial'). Returns the
    summary (`score_steps_2_3`'s dict)."""
    lock = G.require_lock() if lock is None else lock
    log = (lambda s: print(s, flush=True)) if verbose else None
    out = G.results_dir() if out is None else Path(out)
    t0 = time.time()
    records = G.class_records(B.load_tables())
    srcs, sinfo = odor_sources(reread_rows())
    fd, finfo = fly_data()
    once, flies, hv, od, parts = run_core(records, srcs, fd, n_resamples, n_two_thirds, halves, odors, log)
    e143, e152, e152_parts = published()
    s1p = G.results_dir() / 'step1_classes.csv'
    step1 = None
    if s1p.exists():
        s1 = pd.read_csv(s1p)
        step1 = {str(k): str(c) for k, c in zip(s1['key'], s1['cls'])}
    ident = identity_table(records, once, hv, od, e152_parts, step1)
    c_once = {(g, k): r['cls'] for g, d in once.items() for k, r in d.items()}
    leads = fly_leads(flies, c_once, {r: d[:n_resamples] if n_resamples else d for r, d in fd.draws.items()},
                      finfo['flies'])
    summ = summarize(records, once, flies, hv, od, fd.halves, leads, e143, e152, ident)
    oc = outcomes(summ)
    partial = bool(n_resamples is not None or n_two_thirds is not None or not halves or not odors)
    final = bool(not partial and not sinfo['missing'])
    sfx = '' if final else '_partial'
    paths = {k: out / (v.replace('.', f'{sfx}.', 1) if sfx else v) for k, v in OUTPUTS.items()}
    _write(summ, paths['classes'])
    fl_all = pd.concat([flies.assign(step='flies'), hv.assign(step='halves')], ignore_index=True)
    fl_all['key'] = [row_key(k, g) for k, g in zip(fl_all['record'], fl_all['gate'])]
    for c in STAGES + ('reading', 'half'):
        if c in fl_all.columns:
            fl_all[c] = fl_all[c].astype(object).where(fl_all[c].notna(), None).astype(str)
    _write(fl_all, paths['flies'])
    if len(od):
        od = od.assign(key=[row_key(k, g) for k, g in zip(od['record'], od['gate'])])
    _write(od, paths['odors'])
    _write(leads, paths['leads'])
    _write(ident, paths['identity'])
    n = dict(resamples=int(((flies['kind'] == 'resample') & (flies['spreads'] == MAIN_SPREADS)).sum()
                           // max(1, len(GATES) * len(records))),
             megamat_halves=int((hv['kind'] == 'megamat halves').sum() // max(1, len(GATES) * len(records)))
             if len(hv) else 0,
             heldout_halves=int((hv['kind'] == 'held-out halves').sum() // max(1, len(GATES) * len(records)))
             if len(hv) else 0, parts=len(parts))
    res = score_dict(summ, oc, ident, n)
    res.update(tables={k: str(p) for k, p in paths.items() if k not in ('summary_json', 'provenance')},
               partial=partial, final=final, not_saved=list(sinfo['missing']), reread=sinfo, choices=list(CHOICES),
               lock_sha256=lock.get('sha256'), e143_lock_sha256=finfo['e143_lock_sha256'], time=_now(), host=_host(),
               seconds=round(time.time() - t0, 1))
    _write_json(paths['summary_json'], res)
    _write_json(paths['provenance'], dict(part='steps23', script=SCRIPT, **H.code_commits(), host=_host(), time=_now(),
                                          lock_sha256=lock.get('sha256'), e143_lock_sha256=finfo['e143_lock_sha256'],
                                          seconds=res['seconds'], n_resamples=n_resamples, n_two_thirds=n_two_thirds,
                                          halves=halves, odors=odors, partial=partial, final=final, reread=sinfo,
                                          choices=list(CHOICES)))
    return res


def score_steps_2_3(lock: Mapping) -> dict:
    """disco's score's call: steps 2 and 3's summary (steps23_summary.json) when it was computed on this lock as a
    full run, else steps 2 and 3 run now. Returns a dict with 'outcomes' (the letters among (a), (b), (d), (e) and (g)
    that apply), 'readings' (each outcome's reading, (c) beside), 'classes' (per disco's row key: the class read once
    with its wording and verdict, through the flies and the odors) and the tables' paths."""
    p = G.results_dir() / OUTPUTS['summary_json']
    if p.exists():
        d = json.loads(p.read_text())
        if d.get('lock_sha256') == lock.get('sha256') and d.get('final'):
            return d
    return steps23(lock)


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('steps23',))
    ap.add_argument('--n-resamples', type=int, default=None, help='only the first N resamples (a partial run)')
    ap.add_argument('--n-two-thirds', type=int, default=None, help='only the first N two-thirds draws (partial)')
    ap.add_argument('--no-halves', action='store_true', help="without step 2's halves beside (partial)")
    ap.add_argument('--no-odors', action='store_true', help='without step 3 (partial)')
    a = ap.parse_args(argv)
    res = steps23(n_resamples=a.n_resamples, n_two_thirds=a.n_two_thirds, halves=not a.no_halves,
                  odors=not a.no_odors)
    print(json.dumps(dict(outcomes=res['outcomes'], readings=res['readings'], identity=res['identity'], n=res['n'],
                          partial=res['partial'], final=res['final'], seconds=res['seconds'],
                          classes={k: (v['verdict'], v['share_flies'], v['share_two_thirds'], v['odors_turn_with'][:120])
                                   for k, v in res['classes'].items()}), indent=1, default=str))


if __name__ == '__main__':
    main()

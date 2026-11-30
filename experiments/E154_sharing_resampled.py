#!/usr/bin/env python3
"""E154's step 4, the classes since the stage fit under each gate through the flies' and the odors' sampling, with the
sharing error split into its level and its pattern (hal's part; experiment_priorities.md, E154, design step 5; planned
by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 16:33; hal's part claimed 2026-11-29 16:57). The
split, the gates, the class records, a gate's error and the classes under a gate are disco's
(experiments/E154_sharing_level_pattern.py); disco's `--part score` calls `score_step_4(lock)`. E153's steps 2 and 3
(experiments/E153_classes_resampled.py) read again, the gate an argument. No simulation, no fit, no gate adopted: a
class under a gate other than the adopted one is written "would hold under ..." (disco's `wording`).

What is read, under each of step 4's gates (STEP4_GATES: strength as adopted; E153's strength with sharing and sharing
alone; strength with the pattern of sharing and with its level; beside, the pattern alone and the level alone):
- the class read once (disco's step 3 reading: E152's part B's whole panels, every value, spread and bar in the gate's
  error);
- through the flies' sampling: each class on each of E143's 1,000 resamples of the flies (E143's draws), at megamat's
  four stages and at the held-out somata, every model row read once against all the flies, the reference the drawn
  flies' mean in all the flies' one-fly units, the split of each sharing part taken against that reference; "stands
  through the flies" is the class as read once on STANDS_SHARE or more of the resamples, with the spreads recomputed per
  resample (the lock's SPREADS_RULE), the spreads fixed at their read-once values beside; beside, megamat against every
  combination of its stages' saved halves and each held-out reading against both halves of every saved split; the
  flies whose absence goes with a turn named as leads (rule 4);
- through the odors' sampling: each class on E152's parts (one odor left out, one panel at a time; the 200 two-thirds
  draws), megamat from the saved per-pair parts (disco's `split_errors`), the held-out somata on a part from this
  module's re-read with the split kept (`--part reread`, disco's `reread_split`); "stands through the odors" is E152's
  rule, the share of the two-thirds draws beside, the odors a class turns with named as leads.

The outcomes this part gives (disco's score reads them): the first of (a) to (c), read under strength with the pattern
of sharing on F at pn_inhadd 314 and D1.8 (both, one or neither would hold and stand); (d) another setting at fixed
scales would hold and stand under it; (i) the holds that turn first on the claw fly 2023-04-15 fly02 under strength
with sharing no longer do under it. CHOICES lists the readings where the entry is silent, fixed before any statistic.

The re-read (`--part reread`, sharded as E152's re-reads): every saved setting at the five held-out soma readings on
every one-odor-left-out part and every two-thirds draw, against all the flies, on T, and for the family and the points
read on S also on S (E152's part B's wirings), each unit claimed (results/E154_sharing_level_pattern/claims/reread_split/)
and written to results/E154_sharing_level_pattern/reread_split/u<index>.parquet. The fly halves need no re-read:
step 4's held-out halves are read from the saved per-pair parts on the whole panels (E152's views), as in E153.

Outputs (disco's `results_dir()`): step4_classes.csv (one row per class and gate), step4_flies.parquet,
step4_odors.parquet, step4_fly_leads.csv, step4_identity.csv, step4_reread_identity.csv, step4_summary.json and
provenance_step4.json; a run that is not complete has the suffix '_partial'. Every table has a `key` column of ASCII row
names (disco's `classes` keys).

Usage (from the repository root, after disco's committed lock):
    ./venv/bin/python -u -m experiments.E154_sharing_resampled --part reread_counts --shard 0/16    # no run
    ./venv/bin/python -u -m experiments.E154_sharing_resampled --part smoke_reread                 # writes nothing
    OMP_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E154_sharing_resampled --part reread \\
        --shard k/n --jobs J
    ./venv/bin/python -u -m experiments.E154_sharing_resampled --part step4
    ./venv/bin/python -u -m experiments.E154_sharing_resampled --part step4 --n-resamples 5 --n-two-thirds 2 \\
        --out <scratch folder>                                                                   # a partial smoke
"""
from __future__ import annotations

import argparse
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
from experiments import E153_classes_resampled as S3
from experiments import E153_classes_with_sharing as G3
from experiments import E154_sharing_level_pattern as L
from kcq import harness as H

SCRIPT = 'experiments/E154_sharing_resampled.py'
ADOPTED = L.ADOPTED
STEP4_GATES: Tuple[str, ...] = tuple(g for g in L.GATES if g != 'strength_breadth')
GATES = STEP4_GATES
E153_GATES: Tuple[str, ...] = tuple(L.E153_GATES)
OUTCOME_GATE = 'strength_pattern'           # (a) to (d) and (i) are read under strength with the pattern of sharing
E153_GATE = 'strength_sharing'              # (i)'s holds and leads under strength with sharing
OUTCOME_RECORDS: Tuple[str, ...] = ('E139:F_inhadd314', 'E141:D1.8_inhadd1000')    # the lock's outcome_records
OUTCOME_KEYS: Dict[str, str] = {'F314': 'E139_F_inhadd314', 'D1.8': 'E141_D1.8_inhadd1000'}   # (their record keys)
FIXED_SCALE_TABLES: Tuple[str, ...] = tuple(G3.FIXED_SCALE_TABLES)
FITTED_NAMES: Tuple[str, ...] = ('E136:A1',)    # the stage fit's point, re-scored in E139's and E141's tables
CLAW_FLY = '2023-04-15__fly02__megamat1'        # (i)'s claw fly (the lock's fly02)
CLAW_READING = 'megamat/kc_claw'
STANDS_SHARE = G3.STANDS_FLIES_SHARE            # "stands through the flies" (0.8)
GUARD = G3.GATE_ALL                             # rule 3's guard: the three views
GUARD_VIEWS: Tuple[str, ...] = ('strength', 'sharing', 'breadth')
STAGES: Tuple[str, ...] = B.STAGES
MEGAMAT = B.MEGAMAT
FAMILY = B.FAMILY
VIEWS_ALL: Tuple[str, ...] = S3.VIEWS_ALL
HELDOUT_READINGS: Tuple[str, ...] = S3.HELDOUT_READINGS
NOT_READ = B.NOT_READ
E153_TOL = 1e-12
REREAD_TOL = 1e-9
CHOICES: Tuple[str, ...] = (
    "the spreads (the lock's SPREADS_RULE, as disco names it): " + L.SPREADS_RULE + "; here 'per resample' is E153's "
    "reading after abc75d8 (every spread the family's SD over its eight wirings against the same resample, every "
    "standard error and bar from it by E136's compare) and 'fixed' E143's convention (megamat's spreads from the "
    "read-once half b, the held-out readings' from the gate's record; a class read on S wirings at a held-out reading "
    "is then not read), so that \"stands through the flies\" is 'stands_flies' (per resample) and 'stands' is built on "
    "it; 'stands_flies_fixed_spreads' and 'stands_fixed_spreads' go beside; 'near_tie' marks a class on which the two "
    "differ",
    "the gates read through the samplings: the lock's GATES but strength with breadth (read once only: breadth is not "
    "saved on a part at megamat, so it has no reading through the odors there): strength as adopted, strength with "
    "sharing, sharing alone, strength with the pattern of sharing, strength with the level of sharing, the pattern "
    "alone and the level alone (STEP4_GATES)",
    "a class under a gate is disco's `classify` (E153's rule: E152's part B's reclass_on in the gate's error; the "
    "guard, bands, bounds, fixed reasons and E139's price kept as scored; no permuted-control condition under another "
    "gate; under a gate without strength the mark \"sharing at strength's cost\", from the adopted gate's values on "
    "the same reference)",
    "the class read once under a gate: E152's part B's whole panels under the gate (disco's step 3 reading), and a "
    "class record under a gate other than the adopted one has its comparisons replaced by their read-once values "
    "under that gate (E153's `gate_record`)",
    "the split on a reference (disco's `split_terms` and `part_split`): per sharing part the level is the mean, over "
    "the pairs both define, of the row minus the reference (the drawn flies' weighted mean, or a half's mean), over "
    "all the flies' one-fly unit of the part, and the pattern the root of the part's squared error less the squared "
    "level (level^2 + pattern^2 = error^2, exactly the lock's spread^2 + order^2); at a reading 'level' and 'pattern' "
    "the root mean square over the two sharing parts; the gates' columns as GATE_COLUMNS",
    "through the flies: E153's step 2 (E143's draws on E143's committed lock, megamat's four stages and the held-out "
    "panels on the same resample index, every model row read once against all the flies, the reference the drawn "
    "flies' mean, the one-fly unit all the flies'); the guard as E153's (kept as scored at megamat's stages, "
    "recomputed at the held-out panels on each resample); beside, megamat's halves (every combination of the saved "
    "halves, each by its own reading) and the held-out halves (each half of every saved split by its own reading, T "
    "only, from the saved per-pair parts on the whole panels, so no fly half is re-read)",
    "through the odors: E152's part B's parts (the whole panels, one odor left out of one panel at a time, the 200 "
    "two-thirds draws) in the part's own view; megamat from the saved per-pair parts (disco's `split_errors`: sharing "
    "on the pairs inside the part, strength as multiples of the mean over it); the held-out somata on a part from this "
    "module's re-read with the split kept (disco's `reread_split`: E152's re-read reading in 'part' mode, the flies' "
    "curve and noise set on the part), against all the flies, on T for every saved setting and on all eight wirings "
    "for the family and the points read on S (E152's part B's wirings); whole readings from the saved parts; the guard "
    "on a re-read part from its three views' error",
    '"stands through the odors" is E152\'s rule (the class as read once on every one-odor-left-out part read; a part '
    "where the class is not read leaves it undecided unless it turns elsewhere); the two-thirds share is over the "
    'draws on which it is read; "stands": through the flies (per resample) and through the odors',
    "(a) to (c), under strength with the pattern of sharing on F at pn_inhadd 314 (E139:F_inhadd314) and D1.8 "
    "(E141:D1.8_inhadd1000): 'would hold and stand' is a class read once 'holds' with 'stands' True (undecided does "
    "not stand, and is named); (a) both, (b) exactly one, (c) neither",
    "(d): another setting at fixed scales is a record of E139's or E141's table (E153's lock, JUDGMENTS 6) other than "
    "F at 314 and D1.8 and other than the stage fit's A1 re-scored there (E136:A1, a point fitted to the megamat "
    "flies: CLAUDE.md's 'a setting at fixed scales that carries a factor fitted to megamat flies is a fitted "
    "variant'), which would hold and stand under strength with the pattern of sharing; A1's records beside",
    "(i), as the lock's writer read it before any step-4 statistic (disco, 2026-11-29 17:44, replacing this module's "
    "first reading): the records in question are every record (the settings at fixed scales beside) that holds as "
    "read once under strength with sharing and whose first lead under it (the largest positive difference between "
    "the share of resamples that turn without a fly and with it, E153's `fly_leads`, at any reading) is the lock's "
    "fly02 (2023-04-15 fly02) at megamat's claws; of them, those that hold as read once under strength with the "
    "pattern of sharing are tested, the others listed beside as untested; (i) applies when one or more is tested and "
    "none of the tested has fly02 as its first lead under strength with the pattern; with none tested, (i) is not "
    "testable (not 'applies')",
    "a class whose identity fails gets no class through the samplings: under the adopted gate its read-once class is "
    "not as scored; under any gate the step-2 reader's read-once class or step 3's whole panels are not the read-once "
    "class, or disco's step 3 class (where written) differs; under the adopted gate its classes on E152's parts are "
    "not part B's; or, for every gate of a record, its reading under E153's three gates does not reproduce E153's "
    "steps23_classes.csv (the class read once, the shares through the flies and the two-thirds draws, stands through "
    "the flies with either spread and through the odors) once the re-read is complete; the re-read's views' errors "
    "against E152's saved re-reads of the same parts are reported beside (step4_reread_identity.csv)",
)


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


row_key = S3.row_key


def check_lock(lock: Mapping) -> None:
    """The lock's names this module reads: its outcome records, fly02, the settings at fixed scales, the gates and the
    spreads' rule; ValueError where one differs."""
    want = dict(outcome_records=OUTCOME_KEYS, fly02=CLAW_FLY, fixed_scale_tables=list(FIXED_SCALE_TABLES),
                spreads_rule=L.SPREADS_RULE, gates=list(L.GATES))
    bad = [k for k, v in want.items() if k in lock and lock[k] != v]
    if bad:
        raise ValueError(f"the lock's {bad} differ from this module's")


def require_committed() -> None:
    """This module (its CHOICES) committed with no uncommitted change, before any statistic on real data."""
    from kcq import stage_readings as R
    if not R._committed(H.HERE / SCRIPT):
        raise PermissionError(f'{SCRIPT} has uncommitted changes: commit its CHOICES before any statistic')


# ---------------------------------------------------------------------------
# step 2's reader with the split kept

def weighted_terms(p: 'S3.Prepared', W: np.ndarray, views: Sequence[str] = VIEWS_ALL, chunk: int = 128
                   ) -> Dict[str, np.ndarray]:
    """Every row's error per view against many references (E153's `weighted_errors`: `W` references x flies weights,
    each reference the weighted mean of the flies' parts, in all the flies' one-fly units), with the split of the
    sharing parts kept: 'level' and 'pattern' (disco's `part_split` at a reading: the root mean square over the two
    sharing parts of each part's level, the mean of the row minus the reference, and of its pattern, the root of its
    squared error less the squared level). Returns per term references x rows."""
    W = np.atleast_2d(np.asarray(W, dtype=float))
    K = len(W)
    per, lev = {}, {}
    for q, (A, M, unit) in p.parts.items():
        fin = np.isfinite(A)
        with np.errstate(invalid='ignore', divide='ignore'):
            mu = (W @ np.where(fin, A, 0.0)) / (W @ fin.astype(float))
        out = np.full((K, M.shape[0]), np.nan)
        lv = np.full((K, M.shape[0]), np.nan) if q in L.SHARING_PARTS else None
        for a in range(0, K, chunk):
            D = M[None, :, :] - mu[a:a + chunk, None, :]
            ok = np.isfinite(D)
            n = ok.sum(axis=2)
            with np.errstate(invalid='ignore', divide='ignore'):
                rms = np.sqrt(np.where(ok, D ** 2, 0.0).sum(axis=2) / np.maximum(n, 1))
                out[a:a + chunk] = np.where(n > 0, rms, np.nan) / unit
                if lv is not None:
                    lv[a:a + chunk] = np.where(n > 1, np.where(ok, D, 0.0).sum(axis=2) / np.maximum(n, 1),
                                               np.nan) / unit
        per[q] = out
        if lv is not None:
            lev[q] = lv
    errs = {}
    for v in views:
        qs = [q for q in per if q.startswith(f'{v}/')]
        if qs:
            errs[v] = np.sqrt(np.mean([per[q] ** 2 for q in qs], axis=0))
    qs = [q for q in L.SHARING_PARTS if q in lev]
    if 'sharing' in views and qs:
        errs['level'] = np.sqrt(np.mean([lev[q] ** 2 for q in qs], axis=0))
        errs['pattern'] = np.sqrt(np.mean([np.maximum(per[q] ** 2 - lev[q] ** 2, 0.0) for q in qs], axis=0))
    return errs


def gate_array(errs: Mapping[str, np.ndarray], gate: str) -> np.ndarray:
    """A gate's error from per-term arrays (disco's `gate_error` on arrays; GUARD the three views); KeyError where a
    column is absent."""
    cols = GUARD_VIEWS if gate == GUARD else L.gate_views(gate)
    missing = [c for c in cols if c not in errs]
    if missing:
        raise KeyError(f'{gate}: no {missing} in the errors')
    return np.sqrt(np.mean([np.asarray(errs[c], dtype=float) ** 2 for c in cols], axis=0))


def table_terms(tables: Sequence['P.Table'], half: str, W: np.ndarray, views: Sequence[str] = VIEWS_ALL
                ) -> Tuple[List[Tuple[str, str]], Dict[str, np.ndarray]]:
    """E153's `table_errors` with the split kept (`weighted_terms`)."""
    rows: List[Tuple[str, str]] = []
    out: Dict[str, List[np.ndarray]] = {}
    for t in tables:
        if half not in set(t.rows.get_level_values('half').astype(str)):
            continue
        p = S3.prepare(t, half, views)
        e = weighted_terms(p, W, views)
        seen = set(rows)
        keep = [i for i, r in enumerate(p.rows) if r not in seen]
        rows += [p.rows[i] for i in keep]
        for v, x in e.items():
            out.setdefault(v, []).append(x[:, keep])
    return rows, {v: np.concatenate(x, axis=1) for v, x in out.items()}


MEGA_VIEWS: Tuple[str, ...] = ('strength', 'sharing')
MEGA_TERMS: Tuple[str, ...] = ('strength', 'sharing', 'level', 'pattern')


def _gate_mega(per_stage: Mapping[str, Mapping[str, np.ndarray]], gates: Sequence[str]
               ) -> Dict[str, Dict[str, np.ndarray]]:
    return {g: S3.mega_stats({s: gate_array(per_stage[s], g) for s in STAGES}) for g in gates}


def _panel_gates(e: Mapping[str, np.ndarray], gates: Sequence[str]) -> Tuple[Dict[str, np.ndarray], Optional[np.ndarray]]:
    return {g: gate_array(e, g) for g in gates}, (gate_array(e, GUARD) if 'breadth' in e else None)


def resample_refs(fd: 'S3.FlyData', n_boot: Optional[int] = None, gates: Sequence[str] = GATES) -> 'S3.Refs':
    """Step 2's references (E153's `resample_refs`, the split kept): each resample, then the unresampled flies."""
    from experiments import E143_megamat_fly_sampling as E143m

    def weights(reading: str) -> np.ndarray:
        d = fd.draws[reading]
        if n_boot is not None:
            d = d[:int(n_boot)]
        n = d.shape[1]
        return np.vstack([E143m.boot_weights(n, d), np.full((1, n), 1.0 / n)])

    per, rows_s = {}, {}
    for s in STAGES:
        rows_s[s], per[s] = table_terms(fd.megamat[s], 'all', weights(f'megamat/{s}'), MEGA_VIEWS)
    rows = list(dict.fromkeys(r for s in STAGES for r in rows_s[s]))
    per = {s: {v: S3._align(rows, rows_s[s], x) for v, x in per[s].items()} for s in STAGES}
    K = next(iter(per[STAGES[0]].values())).shape[0]
    gm = _gate_mega(per, gates)
    mega = {g: {'a': gm[g], 'b': gm[g]} for g in gates}
    rows_p, panels, guard = {}, {g: {} for g in gates}, {}
    for r, t in fd.panels.items():
        rows_p[r], e = table_terms([t], 'all', weights(r), VIEWS_ALL)
        pg, guard[r] = _panel_gates(e, gates)
        for g in gates:
            panels[g][r] = pg[g]
    labels = [dict(kind='resample', resample=i) for i in range(K - 1)] + [dict(kind='all flies', resample=-1)]
    return S3.Refs(labels=labels, rows_mega=rows, mega=mega, rows_panels=rows_p, panels=panels, guard=guard,
                   guard_on={r: np.ones(K, bool) for r in rows_p}, parted=[(MEGAMAT,) + tuple(rows_p)] * K)


def stage_half_terms(fd: 'S3.FlyData'):
    """Per megamat stage and saved half (each by its own reading), the rows and the per-term errors against the half."""
    out = {}
    for s in STAGES:
        t0 = fd.megamat[s][0]
        for h in S3._halves_of(t0):
            W = P.half_weights(t0, h)[None, :]
            out[(s, h)] = table_terms(fd.megamat[s], h, W, MEGA_VIEWS)
    return out


def whole_panels(fd: 'S3.FlyData', gates: Sequence[str]):
    """Per held-out reading its rows, the gate errors against all its flies and the guard's error."""
    rows_p, panels, guard = {}, {g: {} for g in gates}, {}
    for r, t in fd.panels.items():
        n = len(t.flies)
        rows_p[r], e = table_terms([t], 'all', np.full((1, n), 1.0 / n), VIEWS_ALL)
        pg, guard[r] = _panel_gates(e, gates)
        for g in gates:
            panels[g][r] = pg[g]
    return rows_p, panels, guard


def megamat_half_refs(fd: 'S3.FlyData', gates: Sequence[str] = GATES, she=None, whole=None) -> 'S3.Refs':
    """E153's `megamat_half_refs` with the split kept: megamat against every combination of its stages' saved halves,
    the held-out readings against all their flies (guard kept as scored)."""
    she = stage_half_terms(fd) if she is None else she
    rows_p, wpan, wguard = whole_panels(fd, gates) if whole is None else whole
    rows = list(dict.fromkeys(r for (_, _), (rs, _) in she.items() for r in rs))
    halves = {s: [h for (st, h) in she if st == s] for s in STAGES}
    combos = list(itertools.product(*[halves[s] for s in STAGES]))
    K = len(combos)
    per = {s: {v: np.vstack([S3._align(rows, she[(s, c[i])][0], she[(s, c[i])][1][v]) for c in combos])
               for v in MEGA_TERMS} for i, s in enumerate(STAGES)}
    gm = _gate_mega(per, gates)
    mega = {g: {'a': gm[g], 'b': gm[g]} for g in gates}
    panels = {g: {r: np.repeat(x, K, axis=0) for r, x in wpan[g].items()} for g in gates}
    labels = [dict(kind='megamat halves', **{s: c[i] for i, s in enumerate(STAGES)}) for c in combos]
    return S3.Refs(labels=labels, rows_mega=rows, mega=mega, rows_panels=rows_p, panels=panels,
                   guard={r: (np.repeat(x, K, axis=0) if x is not None else None) for r, x in wguard.items()},
                   guard_on={r: np.zeros(K, bool) for r in rows_p}, parted=[(MEGAMAT,)] * K)


def heldout_half_refs(fd: 'S3.FlyData', gates: Sequence[str] = GATES, she=None, whole=None) -> 'S3.Refs':
    """E153's `heldout_half_refs` with the split kept: the read-once reference first, then each held-out reading
    against each half of every saved split (by its own reading; set k's 'own_all' left out)."""
    she = stage_half_terms(fd) if she is None else she
    rows_p, wpan, wguard = whole_panels(fd, gates) if whole is None else whole
    rows = list(dict.fromkeys(r for (_, _), (rs, _) in she.items() for r in rs))
    one = {}
    for h in ('a', 'b'):
        per = {s: {v: S3._align(rows, she[(s, fd.halves[s][h])][0], she[(s, fd.halves[s][h])][1][v])
                   for v in MEGA_TERMS} for s in STAGES}
        one[h] = _gate_mega(per, gates)
    labels: List[dict] = [dict(kind='read once')]
    parted: List[Tuple[str, ...]] = [()]
    varied: List[Tuple[str, Optional[dict], Optional[np.ndarray]]] = [('', None, None)]
    for r, t in fd.panels.items():
        for h in S3._halves_of(t):
            W = P.half_weights(t, h)[None, :]
            rs, e = table_terms([t], h, W, VIEWS_ALL)
            pg, gx = _panel_gates(e, gates)
            labels.append(dict(kind='held-out halves', reading=r, half=h))
            parted.append((r,))
            varied.append((r, {g: S3._align(rows_p[r], rs, pg[g]) for g in gates},
                           S3._align(rows_p[r], rs, gx) if gx is not None else None))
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
    return S3.Refs(labels=labels, rows_mega=rows, mega=mega, rows_panels=rows_p, panels=panels, guard=guard,
                   guard_on=guard_on, parted=parted)


# ---------------------------------------------------------------------------
# the classes on references and parts

def read_once(records: Sequence['B.ClassRecord'], values: Mapping[str, 'B.Values'],
              gates: Sequence[str] = GATES) -> Dict[str, Dict[str, dict]]:
    """Every record's class read once under each gate (disco's `classify`; the adopted gate's values beside)."""
    return {g: {cr.key: L.classify(g, cr, values[g], values[ADOPTED]) for cr in records} for g in gates}


def gate_records(records: Sequence['B.ClassRecord'], once: Mapping[str, Mapping[str, dict]],
                 gates: Sequence[str] = GATES) -> Dict[str, Dict[str, 'B.ClassRecord']]:
    return {g: {cr.key: S3.gate_record(cr, once[g][cr.key], g) for cr in records} for g in gates}


def classify_refs(refs: 'S3.Refs', records: Sequence['B.ClassRecord'],
                  recs: Mapping[str, Mapping[str, 'B.ClassRecord']], gates: Sequence[str] = GATES,
                  log: Optional[Callable[[str], None]] = None,
                  fixed: Optional[Mapping[str, 'B.Values']] = None) -> pd.DataFrame:
    """E153's `classify_refs` under disco's `classify`: every record's class on every reference under every gate, the
    spreads per reference, and with `fixed` (per gate the read-once Values) beside with the spreads fixed."""
    out = []
    t0 = time.time()
    fixed_recs = {g: {k: dataclasses.replace(cr, half=S3.REF_HALF) for k, cr in d.items()} for g, d in recs.items()} \
        if fixed is not None else None
    for k in range(refs.n):
        sv = refs.values(k, ADOPTED)
        vals = {g: (sv if g == ADOPTED else refs.values(k, g)) for g in gates}
        modes = [('per reference', vals, recs)]
        if fixed is not None:
            modes.append(('read once', {g: S3.with_fixed_spreads(vals[g], fixed[g]) for g in gates}, fixed_recs))
        for mode, vs, rs in modes:
            for g in gates:
                for cr in records:
                    res = L.classify(g, rs[g][cr.key], vs[g], vs[ADOPTED])
                    out.append(dict(ref=k, **refs.labels[k], gate=g, record=cr.key, cls=res['cls'],
                                    megamat_part=S3.megamat_part(res), fall=res.get('fall', np.nan), spreads=mode))
        if log is not None and (k % 200 == 0 or k == refs.n - 1):
            log(f'E154 step 4: reference {k + 1} of {refs.n} ({refs.labels[k]["kind"]}), {time.time() - t0:.0f} s')
    return pd.DataFrame(out)


def odor_sources(rows: Optional[pd.DataFrame] = None, gates: Sequence[str] = GATES
                 ) -> Tuple[Dict[str, 'B.Source'], dict]:
    """Per gate E152's part B's Source: the saved parts' errors under the gate (disco's `gate_errors` on its
    `split_errors`), the held-out somata on a part from this module's re-read under the gate (`reread_rows`), the guard
    from the re-read's three views, the draws (E152's `leave_one_out` and `two_thirds`). Returns (the sources, a record
    of what was read)."""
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
                return L.gate_errors(reading, tuple(od), half, gate, mode)
            except FileNotFoundError:
                if reading not in missing:
                    missing.append(reading)
                return pd.Series(dtype=float, index=pd.MultiIndex.from_tuples([], names=['name', 'wiring']))
        return errors

    have = rows is not None and len(rows) > 0
    guard = B.reread_guard(rows) if have else None
    out = {g: B.Source(errors=errors_of(g), odors=odors, halves=halves, leave_one_out=P.leave_one_out,
                       two_thirds=P.two_thirds, guard=guard,
                       reread=B.reread_lookup(f'gate:{g}', rows) if have else None) for g in gates}
    info = dict(reread_rows=int(len(rows)) if have else 0,
                reread_parts=int(rows[['reading', 'part']].drop_duplicates().shape[0]) if have else 0,
                missing=missing)
    return out, info


def classify_parts(sources: Mapping[str, 'B.Source'], parts: Sequence['B.Part'], records: Sequence['B.ClassRecord'],
                   recs: Mapping[str, Mapping[str, 'B.ClassRecord']], gates: Sequence[str] = GATES,
                   heldout: str = 'reread', log: Optional[Callable[[str], None]] = None) -> pd.DataFrame:
    """E153's `classify_parts` under disco's `classify`: every record's class on every part under every gate."""
    out = []
    t0 = time.time()
    for i, part in enumerate(parts):
        vals = {g: B.compute_values(sources[g], part.assignment, 'own', heldout) for g in gates}
        for g in gates:
            for cr in records:
                res = L.classify(g, recs[g][cr.key], vals[g], vals[ADOPTED])
                out.append(dict(kind=part.kind, group=part.group, label=part.label, draw=part.draw, gate=g,
                                record=cr.key, cls=res['cls'], megamat_part=S3.megamat_part(res),
                                fall=res.get('fall', np.nan)))
        if log is not None and (i % 25 == 0 or i == len(parts) - 1):
            log(f'E154 step 4: part {i + 1} of {len(parts)} ({part.kind} {part.group} {part.label}), '
                f'{time.time() - t0:.0f} s')
    return pd.DataFrame(out)


# ---------------------------------------------------------------------------
# the summaries and the outcomes

def first_lead(leads: Optional[pd.DataFrame], gate: str, record: str) -> str:
    """A class's first lead under a gate ('<reading>:<fly>' of the largest positive lead), '' where none."""
    if leads is None or not len(leads):
        return ''
    ld = leads[(leads['gate'] == gate) & (leads['record'] == record) & (leads['lead'] > 0)]
    if not len(ld):
        return ''
    r = ld.sort_values('lead', ascending=False, kind='stable').iloc[0]
    return f'{r["reading"]}:{r["fly"]}'


def verdict(cls: str, gate: str, stands_flies: Optional[bool], stands_odors: Optional[bool], identity: bool) -> str:
    """A class's verdict in words, conditional under a gate other than the adopted one (disco's `wording`)."""
    if not identity:
        return 'no class: identity fails'
    w = L.wording(cls, gate)
    if stands_flies and stands_odors:
        return f'{w}; stands through the flies and the odors'
    bits = []
    if stands_flies is not None:
        bits.append('stands through the flies' if stands_flies else 'turns with the flies')
    bits.append(('stands through the odors' if stands_odors else 'turns with an odor') if stands_odors is not None
                else 'undecided through the odors (parts not read)')
    return f'{w}; ' + ', '.join(bits)


def summarize(records: Sequence['B.ClassRecord'], once: Mapping[str, Mapping[str, dict]], flies: pd.DataFrame,
              halves: pd.DataFrame, odors: pd.DataFrame, fd_halves: Mapping[str, Mapping[str, str]],
              leads: Optional[pd.DataFrame] = None, identity: Optional[pd.DataFrame] = None,
              gates: Sequence[str] = GATES) -> pd.DataFrame:
    """One row per record and gate (E153's `summarize`'s columns, disco's wording): the class read once, through the
    flies (per resample, which decides, and with the spreads fixed beside; 'near_tie' where they differ), through
    megamat's and the held-out halves, through the odors, 'stands', the first lead, and the adopted gate's shares
    beside."""
    rows = []
    idt = identity.set_index(['record', 'gate']) if identity is not None and len(identity) else None
    for g in gates:
        for cr in records:
            res = once[g][cr.key]
            c0 = res['cls']
            part0 = S3.megamat_part(res)
            row = dict(key=row_key(cr.key, g), record=cr.key, record_id=f'{cr.table}:{cr.arm}', table=cr.table,
                       arm=cr.arm, name=cr.name, gate=g, gate_name=L.GATE_NAMES[g],
                       fixed_scale=cr.table in FIXED_SCALE_TABLES, cls_scored=cr.cls_scored, cls_once=c0,
                       wording_once=L.wording(c0, g), megamat_part_once=part0, fall_once=res.get('fall', np.nan),
                       marks_once='; '.join(dict.fromkeys(res.get('marks') or [])),
                       sharing_at_strength_cost='; '.join(res.get('sharing_at_strength_cost') or []))
            ok = True
            if idt is not None and (cr.key, g) in idt.index:
                ok = bool(idt.loc[(cr.key, g), 'identity'])
                row['identity_why'] = idt.loc[(cr.key, g), 'why']
            row['identity'] = ok
            f = flies[(flies['gate'] == g) & (flies['record'] == cr.key)] if len(flies) else flies
            if len(f) and 'spreads' in f.columns:
                ff = f[(f['spreads'] == 'read once') & (f['kind'] == 'resample') & (f['cls'] != NOT_READ)]
                row['share_flies_fixed_spreads'] = float((ff['cls'] == c0).mean()) if len(ff) else np.nan
                row['stands_flies_fixed_spreads'] = bool(row['share_flies_fixed_spreads'] >= STANDS_SHARE) \
                    if len(ff) and ok else None
                f = f[f['spreads'] == 'per reference']
            fr = f[f['kind'] == 'resample'] if len(f) else f
            frr = fr[fr['cls'] != NOT_READ] if len(fr) else fr
            share = float((frr['cls'] == c0).mean()) if len(frr) else np.nan
            row.update(n_resamples=int(len(fr)), n_resamples_read=int(len(frr)), share_flies=share,
                       stands_flies=(None if not ok or not len(frr) else bool(share >= STANDS_SHARE)),
                       shares_flies=json.dumps(S3._shares(frr['cls'])) if len(frr) else '{}',
                       cls_all_flies=(f.loc[f['kind'] == 'all flies', 'cls'].iloc[0]
                                      if len(f) and (f['kind'] == 'all flies').any() else None))
            sf, sff = row['stands_flies'], row.get('stands_flies_fixed_spreads')
            row['near_tie'] = (None if sf is None or sff is None else bool(sf != sff))
            if leads is not None and len(leads):
                ld = leads[(leads['gate'] == g) & (leads['record'] == cr.key)].sort_values('lead', ascending=False,
                                                                                           kind='stable')
                row['flies_turn_with'] = '; '.join(f'{r.reading}:{r.fly} (+{r.lead:.2f})'
                                                   for r in ld.head(3).itertuples() if r.lead > 0)
            row['first_lead'] = first_lead(leads, g, cr.key)
            h = halves[(halves['gate'] == g) & (halves['record'] == cr.key)] if len(halves) else halves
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
            for s, lab in ((S3.CLAW, 'claw'), ('kc_soma', 'soma'), ('pn_bouton', 'bouton'), ('pn_dendrite', 'dendrite')):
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
            o = odors[(odors['gate'] == g) & (odors['record'] == cr.key)] if len(odors) else odors
            loo = o[o['kind'] == 'leave_one_out'] if len(o) else o
            stands_o, turns, n_read, n_unread = S3._stands_odors(loo, c0) if len(loo) else (None, [], 0, 0)
            if not ok:
                stands_o = None
            tt = o[(o['kind'] == 'two_thirds') & (o['cls'] != NOT_READ)] if len(o) else o
            whole = o[o['kind'] == 'whole'] if len(o) else o
            row.update(cls_whole_part=whole['cls'].iloc[0] if len(whole) else None,
                       n_leave_one_out=int(len(loo)), n_loo_read=int(n_read), n_loo_not_read=int(n_unread),
                       stands_odors=stands_o, odors_turn_with='; '.join(turns),
                       n_two_thirds_read=int(len(tt)), share_two_thirds=float((tt['cls'] == c0).mean()) if len(tt)
                       else np.nan, shares_two_thirds=json.dumps(S3._shares(tt['cls'])) if len(tt) else '{}')
            so = row['stands_odors']
            if not ok:
                row['stands'] = None
            elif sf is False or so is False:
                row['stands'] = False
            else:
                row['stands'] = True if (sf and so) else None
            row['stands_fixed_spreads'] = (None if not ok or sff is None or so is None and sff else bool(sff and so))
            row['verdict'] = verdict(c0, g, sf, so, ok)
            rows.append(row)
    df = pd.DataFrame(rows)
    if len(df):
        ad = df[df['gate'] == ADOPTED].set_index('record')
        for c in ('share_flies', 'share_flies_fixed_spreads', 'share_two_thirds', 'cls_once'):
            if c in ad.columns:
                df[f'{c}_adopted'] = df['record'].map(ad[c])
    return df


def _ids(x: pd.DataFrame) -> List[str]:
    return list(dict.fromkeys(x['record_id']))


def _holds_stands(s: pd.DataFrame) -> pd.DataFrame:
    return s[(s['cls_once'] == 'holds') & (s['stands'] == True)]      # noqa: E712 (None does not stand)


def claw_fly_reading(s: pd.DataFrame) -> dict:
    """(i) on the rows of `s` (a summary's, identity passing), as the lock's writer read it (CHOICES): the records that
    hold as read once under strength with sharing with the claw fly as their first lead; of them the tested, those
    that hold as read once under strength with the pattern of sharing (the others untested, beside), and the tested
    whose first lead there is still the claw fly. 'holds' where one or more is tested and none still turns first on
    the claw fly; 'testable' False where none is tested."""
    fly = f'{CLAW_READING}:{CLAW_FLY}'
    ss = s[(s['gate'] == E153_GATE) & (s['cls_once'] == 'holds')]
    on_claw = ss[ss['first_lead'].astype(str) == fly]
    sp = s[s['gate'] == OUTCOME_GATE].set_index('record_id')
    first = on_claw.set_index('record_id')['first_lead']
    tested, untested, still, detail = [], [], [], {}
    for rid in _ids(on_claw):
        r = sp.loc[rid] if rid in sp.index else None
        if r is not None and r['cls_once'] == 'holds':
            tested.append(rid)
            if str(r['first_lead']) == fly:
                still.append(rid)
        else:
            untested.append(rid)
        detail[rid] = dict(first_lead_strength_sharing=str(first.loc[rid]),
                           cls_once_strength_pattern=None if r is None else r['cls_once'],
                           first_lead_strength_pattern=None if r is None else str(r['first_lead']))
    return dict(holds=bool(tested) and not still, testable=bool(tested),
                turn_first_on_claw_fly_under_strength_sharing=_ids(on_claw), tested=tested, untested=untested,
                still_under_pattern=still, detail=detail)


def outcomes(summary: pd.DataFrame, outcome_records: Sequence[str] = OUTCOME_RECORDS,
             fixed_tables: Sequence[str] = FIXED_SCALE_TABLES, fitted: Sequence[str] = FITTED_NAMES) -> dict:
    """The entry's outcomes of step 4 (CHOICES): (a) to (c) under strength with the pattern of sharing on
    `outcome_records` (both, one or neither would hold and stand); (d) another setting at fixed scales (the records
    of `fixed_tables` other than those and other than the fitted points `fitted`) would hold and stand under it; (i)
    the holds whose first lead under strength with sharing is the claw fly no longer turn first on it under strength
    with the pattern (`claw_fly_reading`, every record; at fixed scales beside). Beside: per gate, the records that would hold and stand, with either spread.
    Returns 'outcomes' (the first of (a) to (c), then (d) and (i) where they apply), 'first_of_a_to_c' and each
    reading."""
    s = summary[summary['identity'].astype(bool)]
    sg = s[s['gate'] == OUTCOME_GATE]
    out_rows = sg[sg['record_id'].isin(list(outcome_records))]
    hs = _holds_stands(out_rows)
    per = {rid: dict(cls_once=r.cls_once, stands=r.stands, stands_flies=r.stands_flies, stands_odors=r.stands_odors,
                     share_flies=r.share_flies, near_tie=r.near_tie, stands_fixed_spreads=r.stands_fixed_spreads,
                     verdict=r.verdict) for rid, r in zip(out_rows['record_id'], out_rows.itertuples())}
    missing = [r for r in outcome_records if r not in per]
    n = len(set(hs['record_id']))
    first = 'a' if n == len(outcome_records) else ('b' if n >= 1 else 'c')
    if missing:
        first = None
    fx = sg[sg['table'].isin(list(fixed_tables)) & ~sg['record_id'].isin(list(outcome_records))]
    other = fx[~fx['name'].isin(list(fitted))]
    d_rows = _holds_stands(other)
    fitted_beside = _holds_stands(fx[fx['name'].isin(list(fitted))])
    i_all, i_fixed = claw_fly_reading(s), claw_fly_reading(s[s['table'].isin(list(fixed_tables))])
    by_gate = {}
    for g in sorted(set(s['gate']), key=list(GATES).index):
        x = s[s['gate'] == g]
        fixed = x[x['table'].isin(list(fixed_tables))]
        by_gate[g] = dict(holds_and_stands=_ids(_holds_stands(x)), at_fixed_scales=_ids(_holds_stands(fixed)),
                          fixed_spreads=_ids(x[(x['cls_once'] == 'holds') & (x['stands_fixed_spreads'] == True)]),  # noqa
                          near_ties=_ids(x[(x['cls_once'] == 'holds') & (x['near_tie'] == True)]))  # noqa: E712
    readings = dict(
        a=dict(holds=first == 'a', records=_ids(hs)), b=dict(holds=first == 'b', records=_ids(hs)),
        c=dict(holds=first == 'c'), per_setting=per, missing=missing,
        d=dict(holds=bool(len(d_rows)), records=_ids(d_rows), holds_once=_ids(other[other['cls_once'] == 'holds']),
               fitted_beside=_ids(fitted_beside)),
        i=dict(i_all, at_fixed_scales=i_fixed),
        by_gate=by_gate,
        note=("(a) to (c) and (d) read with the spreads per resample (SPREADS_RULE); with the spreads fixed beside in "
              "by_gate and per_setting"))
    letters = ([first] if first else []) + [k for k in ('d', 'i') if readings[k]['holds']]
    return dict(outcomes=letters, first_of_a_to_c=first, readings=readings, gate=OUTCOME_GATE,
                outcome_records=list(outcome_records), fixed_scale_tables=list(fixed_tables), fitted=list(fitted))


# ---------------------------------------------------------------------------
# the identities

E153_COLUMNS: Tuple[str, ...] = ('cls_once', 'share_flies', 'share_flies_fixed_spreads', 'stands_flies',
                                 'stands_flies_fixed_spreads', 'stands_odors', 'share_two_thirds', 'n_two_thirds_read',
                                 'claw_part_turns')


def _same(a, b, tol: float = E153_TOL) -> bool:
    na = a is None or (isinstance(a, float) and np.isnan(a))
    nb = b is None or (isinstance(b, float) and np.isnan(b))
    if na or nb:
        return na and nb
    if isinstance(a, (bool, np.bool_)) or isinstance(b, (bool, np.bool_)) or isinstance(a, str) or isinstance(b, str):
        return str(a).lower() == str(b).lower()
    return abs(float(a) - float(b)) <= tol


def e153_reproduction(summary: pd.DataFrame, e153: Optional[pd.DataFrame]) -> pd.DataFrame:
    """Per record and E153 gate, this run's reading against E153's steps23_classes.csv (E153_COLUMNS): rows (record,
    gate, n_compared, differ (the columns that differ))."""
    if e153 is None or not len(e153):
        return pd.DataFrame(columns=['record', 'gate', 'n_compared', 'differ'])
    ref = e153.set_index(['record', 'gate'])
    rows = []
    for r in summary[summary['gate'].isin(list(E153_GATES))].to_dict('records'):
        k = (r['record'], r['gate'])
        if k not in ref.index:
            rows.append(dict(record=r['record'], gate=r['gate'], n_compared=0, differ='not in E153'))
            continue
        e = ref.loc[k]
        cols = [c for c in E153_COLUMNS if c in e.index and c in r]
        diff = [c for c in cols if not _same(r[c], None if pd.isna(e[c]) else e[c])]
        rows.append(dict(record=r['record'], gate=r['gate'], n_compared=len(cols), differ=';'.join(diff)))
    return pd.DataFrame(rows)


def identity_table(records: Sequence['B.ClassRecord'], once: Mapping[str, Mapping[str, dict]], halves: pd.DataFrame,
                   odors: pd.DataFrame, e152_parts: Optional[pd.DataFrame] = None,
                   step3: Optional[Mapping[str, str]] = None, e153: Optional[pd.DataFrame] = None,
                   gates: Sequence[str] = GATES) -> pd.DataFrame:
    """E153's `identity_table` (the adopted gate as scored, disco's read-once class where written, the step-2 reader's
    and step 3's whole panels, part B's classes on E152's parts) with E153's reproduction (`e153`: the rows of
    `e153_reproduction` that differ fail the record under every gate)."""
    base = S3.identity_table(records, once, halves, odors, e152_parts, step3, gates)
    if e153 is None or not len(e153):
        return base.assign(e153_differ='')
    bad = {}
    for r in e153.itertuples():
        if r.differ:
            bad.setdefault(r.record, []).append(f'{r.gate}: {r.differ}')
    out = base.copy()
    out['e153_differ'] = [' | '.join(bad.get(k, [])) for k in out['record']]
    hit = out['e153_differ'] != ''
    out.loc[hit, 'identity'] = False
    out.loc[hit, 'why'] = [('; '.join(x for x in (w, f"E153 not reproduced ({d})") if x))
                           for w, d in zip(out.loc[hit, 'why'], out.loc[hit, 'e153_differ'])]
    return out


# ---------------------------------------------------------------------------
# the re-read with the split kept, sharded (E152's units, claims and workers under disco's results_dir())

REREAD_KIND = 'reread_split'
INPUTS: Tuple[str, ...] = ('validation2', 'mixtures', 'apl16')
_R: Dict[object, object] = {}


def reread_items(inp: str) -> List['P.ReadItem']:
    """One held-out input's re-reads against all the flies: at each of its held-out readings (E152's part B's
    HELDOUT_INPUT_OF) every one-odor-left-out part ('loo:<odor>', 'loo:mixture') and every two-thirds draw
    ('two_thirds<i>'), a part met twice at a reading read once (by its odors)."""
    key = ('items', inp)
    if key not in _R:
        draws = P.two_thirds()
        out = []
        for r in [r for r, i in B.HELDOUT_INPUT_OF.items() if i == inp]:
            seen = set()
            parts = [(f'loo:{lab}', tuple(pt)) for lab, pt in P.leave_one_out(r)]
            parts += [(f'two_thirds{i}', tuple(d[r])) for i, d in enumerate(draws)]
            for lab, pt in parts:
                k = B._odor_key(pt)
                if k in seen:
                    continue
                seen.add(k)
                out.append(P.ReadItem(r, lab, pt, P.HALF_ALL, None))
        _R[key] = out
    return _R[key]


def reread_units(tables: Optional[Mapping[str, dict]] = None) -> List['P.Unit']:
    """The units, in a fixed order: per group (a saved setting, a held-out input and a wiring: one run loaded; E152's
    part B's wirings, T for every saved setting and all eight for the family and the points read on S) its items in
    chunks of at most E152's UNIT_SIZE (one output file and one claim each); cached."""
    if 'units' not in _R:
        ws = B.reread_b_wirings(tables)
        out, g = [], 0
        for name in P.SETTINGS:
            for inp in INPUTS:
                its = reread_items(inp)
                for w in ws[name]:
                    for c in range(0, len(its), P.UNIT_SIZE):
                        out.append(P.Unit(len(out), REREAD_KIND, g, name, inp, w, c // P.UNIT_SIZE,
                                          its[c:c + P.UNIT_SIZE]))
                    g += 1
        _R['units'] = out
    return _R['units']


def reread_shards(n: int, units: Optional[Sequence['P.Unit']] = None) -> Tuple[List[List[int]], List[float]]:
    """The groups dealt into `n` shards of nearly equal cost (E152's REREAD_SECONDS per re-read), largest first, each
    to the least loaded shard so far; the same on every host. Returns (per shard its groups, per shard its seconds)."""
    return B.reread_b_shards(n, reread_units() if units is None else units)


def reread_dir() -> Path:
    d = L.results_dir() / REREAD_KIND
    d.mkdir(parents=True, exist_ok=True)
    return d


def unit_path(u: 'P.Unit') -> Path:
    return reread_dir() / f'u{u.index:05d}.parquet'


def claim_path(u: 'P.Unit') -> Path:
    d = L.results_dir() / 'claims' / REREAD_KIND
    d.mkdir(parents=True, exist_ok=True)
    return d / f'u{u.index:05d}.json'


def claim(u: 'P.Unit') -> bool:
    """E152's `claim` under disco's results_dir(): the claim file created exclusively (host, pid, time); taken over
    where it is stale (this host's and its pid gone, or older than E152's CLAIM_STALE_HOURS). Never deleted."""
    p = claim_path(u)
    rec = json.dumps(dict(unit=u.index, kind=u.kind, name=u.name, input=u.input, wiring=u.wiring, chunk=u.chunk,
                          host=_host(), pid=os.getpid(), time=_now(), epoch=time.time()))
    try:
        fd = os.open(p, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
        with os.fdopen(fd, 'w') as f:
            f.write(rec)
        return True
    except FileExistsError:
        try:
            old = json.loads(p.read_text())
        except (OSError, ValueError):
            return False
        stale = (old.get('host') == _host() and not P._pid_alive(old.get('pid', -1))) or \
            (time.time() - float(old.get('epoch', 0)) > P.CLAIM_STALE_HOURS * 3600)
        if not stale:
            return False
        tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
        tmp.write_text(rec)
        os.replace(tmp, p)
        return True


_RUNS: Dict[Tuple[str, str, str], object] = {}


def run_unit(u: 'P.Unit') -> dict:
    """A unit's re-reads (disco's `reread_split`), written atomically to its output file: per item name, wiring,
    reading, part, half, n_odors and the split's columns."""
    t0 = time.time()
    rk = (u.name, u.input, u.wiring)
    if rk not in _RUNS:
        _RUNS.clear()
        _RUNS[rk] = P._setting_runs(u.name, u.input, [u.wiring])[u.wiring]
    run = _RUNS[rk]
    rows = []
    for it in u.items:
        x = L.reread_split(run, u.wiring, it.reading, list(it.odors), half=it.idx)
        rows.append(dict(name=u.name, wiring=u.wiring, reading=it.reading, part=it.part, half=it.half,
                         n_odors=len(it.odors), **x))
    p = unit_path(u)
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    pd.DataFrame(rows).to_parquet(tmp, index=False)
    os.replace(tmp, p)
    return dict(unit=u.index, rows=len(rows), seconds=round(time.time() - t0, 1))


def _worker(args) -> List[dict]:
    """One process's share of a shard: the shard's groups at positions j, j + jobs, ...; a unit skipped where its
    output exists or another process holds its claim."""
    k, n, j, jobs = args
    units = reread_units()
    mine = set(reread_shards(n, units)[0][k][j::jobs])
    done = []
    for u in units:
        if u.group not in mine:
            continue
        if unit_path(u).exists() or not claim(u):
            continue
        done.append(run_unit(u))
        print(json.dumps(dict(kind=REREAD_KIND, **done[-1])), flush=True)
    return done


REREAD_SECONDS_HAL = 0.2065       # E152's part B on hal: 18,665 process-seconds for 90,388 re-reads (its shard records)


def reread_counts(n_shards: Optional[int] = None) -> dict:
    """The re-read's groups, units and re-reads, the CPU-hours by E152's REREAD_SECONDS (measured on disco) and at
    E152's part B's rate on hal, by input and wiring set, the units done, and with `n_shards` the largest shard's."""
    us = reread_units()
    have = {f.name for f in reread_dir().glob('u*.parquet')}
    sec = sum(P.REREAD_SECONDS[u.input] * len(u.items) for u in us)
    reads = int(sum(len(u.items) for u in us))
    by = {}
    for u in us:
        k = f"{u.input}/{'T' if u.wiring in P.T_WIRINGS else 'S'}"
        b = by.setdefault(k, dict(units=0, reads=0))
        b['units'] += 1
        b['reads'] += len(u.items)
    out = dict(groups=len({u.group for u in us}), units=len(us), reads=reads, cpu_hours_disco=round(sec / 3600, 2),
               cpu_hours_hal=round(reads * REREAD_SECONDS_HAL / 3600, 2), by=by,
               done=int(sum(f'u{u.index:05d}.parquet' in have for u in us)))
    if n_shards:
        sh, load = reread_shards(n_shards, us)
        out['largest_shard_cpu_hours_hal'] = round(max(load) / sec * reads * REREAD_SECONDS_HAL / 3600, 2)
        out['shards'] = int(n_shards)
    return out


def part_reread(jobs: int = 1, shard: str = '0/1') -> dict:
    """The re-read with the split kept (`reread_units`), sharded: `shard` 'k/n' takes the shard's groups, `jobs`
    processes share them; every unit claimed and written to disco's results_dir()/reread_split/u<index>.parquet. Only
    on disco's committed lock and this module committed."""
    lock = L.require_lock()
    check_lock(lock)
    require_committed()
    k, n = (int(x) for x in str(shard).split('/'))
    reread_units()
    commits = H.code_commits()
    t0 = time.time()
    args = [(k, n, j, max(1, int(jobs))) for j in range(max(1, int(jobs)))]
    rows: List[dict] = []
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(int(jobs)) as pool:
            for r in pool.imap_unordered(_worker, args):
                rows += r
    else:
        rows += _worker(args[0])
    rec = dict(part='reread', shard=shard, jobs=int(jobs), units=len(rows), reads=int(sum(r['rows'] for r in rows)),
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), lock_sha256=lock.get('sha256'),
               counts=reread_counts(), script=SCRIPT, **commits)
    S3._write_json(reread_dir() / f'shard_{k}of{n}_{_host()}_{os.getpid()}.json', rec)
    return dict(units=rec['units'], reads=rec['reads'], seconds=rec['seconds'], counts=rec['counts'])


def smoke_reread(n_items: int = 2) -> dict:
    """A smoke test of the re-read on real runs, writing nothing: the first `n_items` items of the first unit of each
    input (on a T wiring, and for the family on an S wiring), with timings and the views' errors against E152's saved
    re-reads of the same parts."""
    L.require_lock()
    old = saved_e152_rows()
    out, seen = [], set()
    for u in reread_units():
        key = (u.input, u.wiring in P.T_WIRINGS)
        if key in seen or u.chunk:
            continue
        seen.add(key)
        t0 = time.time()
        run = P._setting_runs(u.name, u.input, [u.wiring])[u.wiring]
        t1 = time.time()
        for it in u.items[:int(n_items)]:
            t2 = time.time()
            x = L.reread_split(run, u.wiring, it.reading, list(it.odors), half=it.idx)
            k = (u.name, u.wiring, it.reading, '+'.join(B._odor_key(it.odors)))
            o = old.loc[k] if old is not None and k in old.index else None
            d = max(abs(float(x[c]) - float(o[c])) for c in VIEW_COLUMNS) if o is not None else None
            out.append(dict(unit=u.index, name=u.name, input=u.input, wiring=u.wiring, reading=it.reading,
                            part=it.part, n_odors=len(it.odors),
                            sum_check=abs(x['level'] ** 2 + x['pattern'] ** 2 - x['sharing'] ** 2),
                            e152_max_abs_diff=d, load_seconds=round(t1 - t0, 2), seconds=round(time.time() - t2, 3)))
    return dict(rows=out)


VIEW_COLUMNS: Tuple[str, ...] = ('strength', 'sharing', 'breadth', 'all')


def part_keys(x: pd.DataFrame) -> List[Optional[str]]:
    """Each re-read row's part as an odor key ('+'-joined sorted odors, from its reading and label, `part_odors`),
    resolved once per distinct (reading, label); None where the label names no part."""
    draws = P.two_thirds()
    lab = {}
    for r, lb in set(zip(x['reading'], x['part'])):
        od = B.part_odors(r, lb, draws) if r in P.READINGS else None
        lab[(r, lb)] = '+'.join(B._odor_key(od)) if od is not None else None
    return [lab[(r, lb)] for r, lb in zip(x['reading'], x['part'])]


def saved_e152_rows() -> Optional[pd.DataFrame]:
    """E152's saved re-reads against all the flies (part B's `reread_rows`: disco's `reread_table` and part B's own
    units), the views' errors indexed by (name, wiring, reading, odor key), the first row of a part met twice."""
    x = B.reread_rows()          # part B's own units among them since 7985fdb
    if x is None:
        return None
    x = x.assign(**{c: x[c].astype(str) for c in ('name', 'wiring', 'reading', 'part')})
    x = x.assign(okey=part_keys(x))
    x = x[x['okey'].notna()].drop_duplicates(['name', 'wiring', 'reading', 'okey'], keep='first')
    return x.set_index(['name', 'wiring', 'reading', 'okey'])[list(VIEW_COLUMNS)]


def reread_rows(out_dir: Optional[Path] = None) -> Optional[pd.DataFrame]:
    """This module's re-reads against all the flies (every unit file), with a column per gate ('gate:<gate>'); None
    while none is written."""
    d = reread_dir() if out_dir is None else Path(out_dir)
    fs = sorted(d.glob('u*.parquet')) if d.is_dir() else []
    if not fs:
        return None
    x = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
    for c in ('name', 'wiring', 'reading', 'part', 'half'):
        x[c] = x[c].astype(str)
    x = x[x['half'] == P.HALF_ALL].drop_duplicates(['name', 'wiring', 'reading', 'part'], keep='first')
    x = x.reset_index(drop=True)
    for g in GATES:
        x[f'gate:{g}'] = L.gate_error(x, g).to_numpy()
    return x


def reread_identity(rows: Optional[pd.DataFrame], old: Optional[pd.DataFrame]) -> pd.DataFrame:
    """Per held-out reading, the re-read's views' errors against E152's saved re-reads of the same (setting, wiring,
    part): rows compared, rows without a saved re-read, the largest difference, and whether within REREAD_TOL."""
    cols = ['key', 'reading', 'n', 'n_missing', 'max_abs_diff', 'passed']
    if rows is None or old is None or not len(rows):
        return pd.DataFrame(columns=cols)
    x = rows.assign(okey=part_keys(rows))
    m = x.merge(old.reset_index(), on=['name', 'wiring', 'reading', 'okey'], how='left', suffixes=('', '_e152'))
    d = np.nanmax(np.abs(np.column_stack([m[c].to_numpy(dtype=float) - m[f'{c}_e152'].to_numpy(dtype=float)
                                          for c in VIEW_COLUMNS])), axis=1) if len(m) else np.array([])
    have = m[[f'{c}_e152' for c in VIEW_COLUMNS]].notna().any(axis=1).to_numpy()
    out = []
    for rd in sorted(set(m['reading'])):
        sel = (m['reading'] == rd).to_numpy()
        v = d[sel & have]
        mx = float(np.max(v)) if len(v) else np.nan
        out.append(dict(key=f'reread_{P.safe(rd)}', reading=rd, n=int(len(v)), n_missing=int((sel & ~have).sum()),
                        max_abs_diff=mx, passed=bool(len(v)) and bool(mx <= REREAD_TOL)))
    return pd.DataFrame(out, columns=cols)


# ---------------------------------------------------------------------------
# the run

OUTPUTS: Dict[str, str] = dict(classes='step4_classes.csv', flies='step4_flies.parquet', odors='step4_odors.parquet',
                               leads='step4_fly_leads.csv', identity='step4_identity.csv',
                               reread_identity='step4_reread_identity.csv', summary_json='step4_summary.json',
                               provenance='provenance_step4.json')


def run_core(records: Sequence['B.ClassRecord'], srcs: Mapping[str, 'B.Source'], fd: 'S3.FlyData',
             n_resamples: Optional[int] = None, n_two_thirds: Optional[int] = None, halves: bool = True,
             odors: bool = True, log: Optional[Callable[[str], None]] = None, gates: Sequence[str] = GATES):
    """E153's `run_core` under step 4's gates with the split kept: the classes read once, the gates' records, every
    class on the references through the flies (resamples, then the held-out halves with the read-once reference first,
    then megamat's halves) and on the parts. Returns (once, flies, halves, odors, parts)."""
    t0 = time.time()
    whole = {g: B.compute_values(srcs[g], {}, 'own', 'reread') for g in gates}
    once = read_once(records, whole, gates)
    recs = gate_records(records, once, gates)
    if log:
        log(f'E154 step 4: read once, {time.time() - t0:.0f} s')
    she = stage_half_terms(fd)
    wp = whole_panels(fd, gates)
    ho = heldout_half_refs(fd, gates, she, wp)
    fixed = {g: ho.values(0, g) for g in gates}
    flies = classify_refs(resample_refs(fd, n_resamples, gates), records, recs, gates, log=log, fixed=fixed)
    hv = pd.DataFrame()
    if halves:
        hv = pd.concat([classify_refs(ho, records, recs, gates, log=log),
                        classify_refs(megamat_half_refs(fd, gates, she, wp), records, recs, gates, log=log)],
                       ignore_index=True)
    od = pd.DataFrame()
    parts: List['B.Part'] = []
    if odors:
        parts = B.part_list(srcs[ADOPTED], n_two_thirds)
        od = classify_parts(srcs, parts, records, recs, gates, log=log)
    return once, flies, hv, od, parts


def score_dict(summ: pd.DataFrame, oc: Mapping, ident: pd.DataFrame, n: Optional[Mapping] = None) -> dict:
    """The dict disco's score reads (`score_step_4`): 'outcomes', 'first_of_a_to_c', 'readings', 'classes' (per
    disco's row key: the class read once with its wording and verdict, through the flies with either spread and the
    near tie, through the odors, stands, the first lead), the identities and the counts."""
    def g(r, c, d=None):
        return getattr(r, c, d)
    classes = {r.key: dict(record=r.record, record_id=r.record_id, gate=r.gate, cls_scored=r.cls_scored,
                           cls_once=r.cls_once, wording=r.wording_once, verdict=r.verdict, share_flies=r.share_flies,
                           stands_flies=r.stands_flies, share_flies_fixed_spreads=g(r, 'share_flies_fixed_spreads'),
                           stands_flies_fixed_spreads=g(r, 'stands_flies_fixed_spreads'), near_tie=g(r, 'near_tie'),
                           flies_turn_with=g(r, 'flies_turn_with', ''), first_lead=g(r, 'first_lead', ''),
                           share_megamat_halves=r.share_megamat_halves, claw_part_turns=r.claw_part_turns,
                           stands_odors=r.stands_odors, odors_turn_with=r.odors_turn_with,
                           share_two_thirds=r.share_two_thirds, stands=r.stands,
                           stands_fixed_spreads=g(r, 'stands_fixed_spreads'), identity=r.identity)
               for r in summ.itertuples()}
    return dict(outcomes=list(oc['outcomes']), first_of_a_to_c=oc['first_of_a_to_c'], readings=oc['readings'],
                outcome_gate=OUTCOME_GATE, outcome_records=list(OUTCOME_RECORDS),
                fixed_scale_tables=list(FIXED_SCALE_TABLES), gates=list(GATES), spreads_rule=L.SPREADS_RULE,
                classes=classes,
                identity=dict(n=int(len(ident)), passed=int(ident['identity'].sum()) if len(ident) else 0,
                              failed=list(ident.loc[~ident['identity'].astype(bool), 'key']) if len(ident) else [],
                              e152_parts_compared=int(ident['n_e152_parts'].sum()) if len(ident) else 0,
                              e152_parts_differ=int(ident['n_e152_differ'].sum()) if len(ident) else 0),
                n=dict(n or {}))


def _e153_table() -> Optional[pd.DataFrame]:
    p = G3.results_dir() / S3.OUTPUTS['classes']
    return pd.read_csv(p, keep_default_na=False, na_values=['']) if p.exists() else None


def _step3_classes() -> Optional[Dict[str, str]]:
    p = L.results_dir() / 'step3_classes.csv'
    if not p.exists():
        return None
    s = pd.read_csv(p)
    return {str(k): str(c) for k, c in zip(s['key'], s['cls'])} if {'key', 'cls'} <= set(s.columns) else None


def step4(lock: Optional[Mapping] = None, out: Optional[Path] = None, n_resamples: Optional[int] = None,
          n_two_thirds: Optional[int] = None, halves: bool = True, odors: bool = True, verbose: bool = True) -> dict:
    """Step 4 on disco's committed lock (`L.require_lock`) with this module committed: the classes read once under each
    gate, through the flies and through the odors, the summaries, the identities and the outcomes, written to `out`
    (default disco's `results_dir()`). A run with fewer resamples or draws, without the halves or the odors, or before
    the re-read is complete, is partial (files '_partial'). Returns `score_dict`'s dict."""
    lock = L.require_lock() if lock is None else lock
    check_lock(lock)
    require_committed()
    log = (lambda s: print(s, flush=True)) if verbose else None
    out = L.results_dir() if out is None else Path(out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    records = L.class_records(B.load_tables())
    rows = reread_rows()
    units = reread_units()
    done = {f.name for f in reread_dir().glob('u*.parquet')}
    reread_complete = all(f'u{u.index:05d}.parquet' in done for u in units)
    srcs, sinfo = odor_sources(rows)
    fd, finfo = S3.fly_data()
    once, flies, hv, od, parts = run_core(records, srcs, fd, n_resamples, n_two_thirds, halves, odors, log)
    _, _, e152_parts = S3.published()
    c_once = {(g, k): r['cls'] for g, d in once.items() for k, r in d.items()}
    leads = S3.fly_leads(flies, c_once, {r: d[:n_resamples] if n_resamples else d for r, d in fd.draws.items()},
                         finfo['flies'])
    summ0 = summarize(records, once, flies, hv, od, fd.halves, leads)
    partial = bool(n_resamples is not None or n_two_thirds is not None or not halves or not odors
                   or not reread_complete)
    rep = e153_reproduction(summ0, _e153_table())
    ident = identity_table(records, once, hv, od, e152_parts, _step3_classes(), rep if not partial else None)
    summ = summarize(records, once, flies, hv, od, fd.halves, leads, ident)
    oc = outcomes(summ)
    rid = reread_identity(rows, saved_e152_rows())
    final = bool(not partial and not sinfo['missing'])
    sfx = '' if final else '_partial'
    paths = {k: out / (v.replace('.', f'{sfx}.', 1) if sfx else v) for k, v in OUTPUTS.items()}
    S3._write(summ, paths['classes'])
    fl_all = pd.concat([flies.assign(step='flies'), hv.assign(step='halves')], ignore_index=True)
    fl_all['key'] = [row_key(k, g) for k, g in zip(fl_all['record'], fl_all['gate'])]
    for c in STAGES + ('reading', 'half'):
        if c in fl_all.columns:
            fl_all[c] = fl_all[c].astype(object).where(fl_all[c].notna(), None).astype(str)
    S3._write(fl_all, paths['flies'])
    if len(od):
        od = od.assign(key=[row_key(k, g) for k, g in zip(od['record'], od['gate'])])
    S3._write(od, paths['odors'])
    S3._write(leads, paths['leads'])
    S3._write(ident.merge(rep.rename(columns={'differ': 'e153_columns_differ'}), on=['record', 'gate'], how='left')
              if len(rep) else ident, paths['identity'])
    S3._write(rid, paths['reread_identity'])
    nrec = max(1, len(GATES) * len(records))
    n = dict(resamples=int(((flies['kind'] == 'resample') & (flies['spreads'] == 'per reference')).sum() // nrec),
             megamat_halves=int((hv['kind'] == 'megamat halves').sum() // nrec) if len(hv) else 0,
             heldout_halves=int((hv['kind'] == 'held-out halves').sum() // nrec) if len(hv) else 0, parts=len(parts),
             reread_units_done=int(len(done & {f'u{u.index:05d}.parquet' for u in units})), reread_units=len(units))
    res = score_dict(summ, oc, ident, n)
    res.update(tables={k: str(p) for k, p in paths.items() if k not in ('summary_json', 'provenance')},
               partial=partial, final=final, reread_complete=reread_complete, not_saved=list(sinfo['missing']),
               reread=sinfo, reread_identity=rid.to_dict('records'),
               e153_reproduced=(bool(len(rep)) and bool((rep['differ'] == '').all())) if not partial else None,
               choices=list(CHOICES), lock_sha256=lock.get('sha256'), e143_lock_sha256=finfo['e143_lock_sha256'],
               time=_now(), host=_host(), seconds=round(time.time() - t0, 1))
    S3._write_json(paths['summary_json'], res)
    S3._write_json(paths['provenance'], dict(part='step4', script=SCRIPT, **H.code_commits(), host=_host(), time=_now(),
                                             lock_sha256=lock.get('sha256'), e143_lock_sha256=finfo['e143_lock_sha256'],
                                             seconds=res['seconds'], n_resamples=n_resamples,
                                             n_two_thirds=n_two_thirds, halves=halves, odors=odors, partial=partial,
                                             final=final, reread=sinfo, choices=list(CHOICES)))
    return res


def score_step_4(lock: Mapping) -> dict:
    """disco's score's call: step 4's summary (step4_summary.json) when it was computed on this lock as a full run,
    else step 4 run now. Returns 'outcomes' (the first of (a) to (c), then (d) and (i) where they apply),
    'first_of_a_to_c', 'readings', 'classes' (per disco's row key) and the tables' paths."""
    p = L.results_dir() / OUTPUTS['summary_json']
    if p.exists():
        d = json.loads(p.read_text())
        if d.get('lock_sha256') == lock.get('sha256') and d.get('final'):
            return d
    return step4(lock)


PARTS: Tuple[str, ...] = ('reread_counts', 'smoke_reread', 'reread', 'step4')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--shard', default='0/1', help="the re-read's shard, 'k/n'")
    ap.add_argument('--jobs', type=int, default=1, help="the re-read's processes")
    ap.add_argument('--n-items', type=int, default=2, help="smoke_reread's items per unit")
    ap.add_argument('--n-resamples', type=int, default=None, help='only the first N resamples (a partial run)')
    ap.add_argument('--n-two-thirds', type=int, default=None, help='only the first N two-thirds draws (partial)')
    ap.add_argument('--no-halves', action='store_true', help="without the halves beside (partial)")
    ap.add_argument('--no-odors', action='store_true', help='without the odors (partial)')
    ap.add_argument('--out', default=None, help="step 4's output folder (default disco's results_dir())")
    a = ap.parse_args(argv)
    if a.part == 'reread_counts':
        res = reread_counts(int(a.shard.split('/')[1]) if '/' in a.shard else None)
    elif a.part == 'smoke_reread':
        res = smoke_reread(a.n_items)
    elif a.part == 'reread':
        res = part_reread(a.jobs, a.shard)
    else:
        r = step4(out=Path(a.out) if a.out else None, n_resamples=a.n_resamples, n_two_thirds=a.n_two_thirds,
                  halves=not a.no_halves, odors=not a.no_odors)
        res = dict(outcomes=r['outcomes'], first=r['first_of_a_to_c'], readings=r['readings'], identity=r['identity'],
                   n=r['n'], partial=r['partial'], final=r['final'], seconds=r['seconds'],
                   classes={k: (v['verdict'], v['share_flies'], v['share_two_thirds'], v['first_lead'])
                            for k, v in r['classes'].items()})
    print(json.dumps(res, indent=1, default=str))


if __name__ == '__main__':
    main()

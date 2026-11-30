#!/usr/bin/env python3
"""E155's steps 4 and 5 (viki's part of the saved settings against the no-step yardstick on the pattern of sharing and
on strength by odor, at every megamat stage and at the held-out somata; experiment_priorities.md, E155; planned by a
Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 18:23; viki's parts claimed 2026-11-29 18:48). No
simulation, no fit, no gate adopted: saved views are read, and E142's saved runs are read again (never run). Every class
on the pattern of sharing (a view that does not gate) is written as a description (E155_no_step_by_term's `wording`).

It builds on disco's module, experiments/E155_no_step_by_term.py (imported as E: the steps, the flies' parts, the
references, the yardsticks, the split by term, the resamples, the lock, the folders), and copies none of it.

Step 4, the models' own changes (DEFINITIONS 'own_change' of the lock). For megamat's 23 saved settings (E's
MEGAMAT_23, the lock's megamat_settings since its revision 1: E143's 19 and E145's four cells) and E135's nine arms (E's
`megamat_names`, as E148 saved them), at megamat's three later steps (dendrites to boutons, boutons to claws,
claws to somata; E's LATER_STEPS, all 17 odors), each setting's own change between its two saved stages (its mean view
over T at the downstream stage minus that at the upstream stage, per entry of each part) is put onto the upstream flies'
full mean (E's `own_change_views`) as the prediction for the downstream flies. Its terms (E's `terms`: strength, and the
pattern of sharing by E154's split) are read once and on E143's resamples of the downstream flies, the yardstick fixed
(the ruling's deciding reading, mode 'fixed'); beside, the paired reading (mode 'paired': the change put onto the same
redrawn upstream mean as the yardstick's, the ruling's item 5), with the upstream full mean's own share against the
paired yardstick (E's `control_rows`, the control). A setting "makes part of a step" (a setting, a step, a term) where
its own change is "nearer than no step" (E's `classify`). The Pearson correlation over each part's entries between the
model's change and the flies' change (the downstream flies' mean minus the upstream flies' mean) goes beside, as a
description. Outcome (e): no setting makes part of a step on the pattern at the three later steps (OWN_E_RULE).

Step 5, what the dendrites right carry (CLASSES 'carries_downstream' of the lock). E135's imposed arm and its permuted
controls, with the dF/F repeat and its controls beside, against their base (the family, E135's base, as E148 saved
them); E142's arm on A1's own PN stage (a1stage_imposed) and its two permuted controls against A1 (E142's
CARRY_REFERENCE, E136:A1 as E148 saved it), E142's saved runs read again here through E148's reading (`reread_e142`;
none run). At every megamat stage, by term: the arm's value and its base's (each the terms of the mean view over T
against all the stage's flies on its 17 odors), the base's spread over T (the SD, ddof 1, over the four T wirings of the
base's own per-wiring terms, as E136 takes a spread over wirings), and each wiring's change beside. An arm "carries
downstream" at a later stage (boutons, claws, somata; the dendrites beside) where its pattern is below its base's by
more than the base's spread. Outcome (h): the dendrites right do not carry the pattern past the boutons (OWN_H_RULE).
A run that E142 did not save, or a stage its run does not hold, is left out and named (`missing`).

The identities (`identities`; `--part identities` prints them and writes nothing; the run part writes them):
- e148_parts: every name's per-wiring parts at megamat's four stages through this module (E's `setting_parts`) equal
  E148's settings views read directly (results/E148_megamat_other_views/views/settings.parquet), within OWN_TOL;
- e154: each name's mean over T of its per-wiring terms at megamat's four stages equals E154's step-1 rows against all
  the flies (step1_split.csv) on every column both hold, within OWN_TOL;
- yardstick: a model with no change (its downstream view its upstream view) put onto the stage before is the yardstick:
  read once it equals E's `yardstick` and on the resamples E's `yardstick_rows` under both modes, within OWN_TOL, so it
  ties on every resample ("level with no step");
- flies_change: a model whose change is the flies' change gives 0 on strength, the level, the pattern and the sharing
  error once put onto the stage before (within ZERO_TOL: the order is a root of a difference of rounded products);
- own_change_views: this module's prediction is E's `own_change_views`, bit for bit;
- probe: the family's own change on the pattern at the three later steps (the probe's table's last column) and the
  probe's values of E135's imposed arm and the family at the four stages, within E's PROBE_TOL;
- e142_reread: E136:A1's saved runs on T, read again through this module's reading of E142's runs, equal E148's saved
  views of A1 at the four stages, within OWN_TOL (the check that E142's arms are read as A1 was);
- e142_stages: E142's arms' runs, read again, hold every stage on every T wiring, laid out as A1's saved parts (no
  value compared; where one does not, step 5 leaves it out and names it).
A name whose identity fails gets no class (an E142 arm when e142_reread fails).

Outputs (from `--part steps45`, or from disco's score through `score_steps_4_5(lock)`, which reads them back when their
lock matches): in <shared>/results/E155_no_step_by_term/ steps45_own_change.csv (step 4: one row per step and setting),
steps45_own_change_wirings.csv (each wiring's own change beside), steps45_dendrites.csv (step 5 by term: one row per arm,
stage and term), steps45_dendrites_classes.csv (step 5's classes: one row per arm and stage), steps45_identities.csv,
steps45_classes.json (the letters that hold among (e) and (h), with a short reading each) and provenance_steps45.json;
every table has a `key` column of plain ASCII row names.

Readings taken here where the entry, the lock and the rulings leave them open (JUDGMENTS, also in steps45_classes.json).

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E155_own_change --part identities     # prints, writes nothing
    ./venv/bin/python -u -m experiments.E155_own_change --part steps45        # after disco's lock and step 0
"""
from __future__ import annotations

import argparse
import json
import time
from collections import namedtuple
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E155_no_step_by_term as E
from kcq import harness as H

P = E.P
SCRIPT = 'experiments/E155_own_change.py'
PART = 'steps45'
OWN_STEPS: Tuple[str, ...] = E.LATER_STEPS
T_WIRINGS: Tuple[str, ...] = E.T_WIRINGS
OWN_TOL = 1e-12                  # the identities on views and terms
ZERO_TOL = 1e-6                  # a change equal to the flies' gives 0 (the order is a root of rounded products)
FAMILY = E.FAMILY

# step 5: an imposed arm, its base, its kind ('right': the recorded dendrites in their own arrangement; 'control': a
# permuted control of `right_of`), its source ('E148': E148's saved views; 'E142': E142's saved runs read again here)
# and whether it goes beside (no part of (h))
Arm5 = namedtuple('Arm5', 'name base kind right_of source beside')
A1 = 'E136:A1'
ARMS5: Tuple[Arm5, ...] = (
    Arm5('E135:imposed', FAMILY, 'right', 'E135:imposed', 'E148', False),
    Arm5('E135:imposed_glom_perm', FAMILY, 'control', 'E135:imposed', 'E148', False),
    Arm5('E135:imposed_odor_perm', FAMILY, 'control', 'E135:imposed', 'E148', False),
    Arm5('E135:imposed_dff', FAMILY, 'right', 'E135:imposed_dff', 'E148', True),
    Arm5('E135:imposed_glom_perm_dff', FAMILY, 'control', 'E135:imposed_dff', 'E148', True),
    Arm5('E135:imposed_odor_perm_dff', FAMILY, 'control', 'E135:imposed_dff', 'E148', True),
    Arm5('E142:a1stage_imposed', A1, 'right', 'E142:a1stage_imposed', 'E142', False),
    Arm5('E142:a1stage_imposed_glom_perm', A1, 'control', 'E142:a1stage_imposed', 'E142', False),
    Arm5('E142:a1stage_imposed_odor_perm', A1, 'control', 'E142:a1stage_imposed', 'E142', False),
)
E142_ARMS: Tuple[str, ...] = tuple(a.name for a in ARMS5 if a.source == 'E142')
H_ARMS: Tuple[str, ...] = tuple(a.name for a in ARMS5 if a.kind == 'right' and not a.beside)
STAGES5: Tuple[str, ...] = tuple(E.STAGES)
LATER5: Tuple[str, ...] = tuple(E.STAGES[1:])                  # the stages after the imposed one
PAST_BOUTONS: Tuple[str, ...] = ('kc_claw', 'kc_soma')
TERMS5: Tuple[str, ...] = tuple(E.TERM_COLUMNS)

OWN_E_RULE = ("(e) applies where none of the settings that decide (the lock's d_settings: megamat's 23, S without a "
              "class) makes part of a step on the pattern (its own change put onto the upstream flies' full mean "
              "'nearer than no step' under the deciding mode) at any of megamat's three later steps; E135's nine arms "
              "beside (the lock's d_beside), named where one makes part of a step")
OWN_H_RULE = ("(h) applies where neither arm with the dendrites right (E135's imposed arm on the family's PN stage, E142's "
              "arm on A1's own PN stage) carries downstream at the claws or the somata (its pattern below its base's by "
              "more than the base's spread over T); the dF/F repeat, the permuted controls and the boutons beside, a "
              "control that carries where its arm does marked")
JUDGMENTS: Tuple[str, ...] = (
    "Readings taken by viki's part where the entry, the lock and the rulings leave them open:",
    "1. (e) is decided by the lock's d_settings (megamat's 23 as its revision 1 reads them: E143's 19 and E145's four "
    "cells), S without a class, as the supplementary ruling reads (d); E135's nine arms go beside (d_beside) and are "
    "named where one makes part of a step.",
    "2. The correlation of the model's change with the flies' change is Pearson's r over each part's entries both "
    "define (strength's two parts and sharing's two), the flies' change the downstream flies' mean minus the upstream "
    "flies' mean on the step's odors.",
    "3. Under the paired reading the control's share is E's (the upstream flies' full mean as a fixed model against the "
    "paired yardstick), the same for every setting at a step; a model with no change ties exactly under both readings.",
    "4. Step 5's base: E135's arms against the family (E135's base, E134's held run of each wiring), E142's against A1 "
    "(E142's CARRY_REFERENCE), each as E148 saved it on T; an arm's and a base's value the terms of the mean view over T "
    "on the stage's 17 odors against all its flies; the base's spread over T the SD (ddof 1) over its four T wirings of "
    "its own per-wiring terms (E136's spread over wirings); 'by more than' strict.",
    "5. (h) is read on the two arms with the dendrites right in the trial-noise units (E135's imposed, E142's "
    "a1stage_imposed) at the claws and the somata; it applies where neither carries; the dF/F repeat and the permuted "
    "controls go beside, and a control that carries where its arm carries is marked (the carrying is then not the "
    "arrangement's).",
    "6. E142's runs are read again through E148's reading of a run (E134's lock's default reading with the curve, noise "
    "and criterion of all the stage's flies, the seed index of the wiring's position in E136's WIRINGS, the 'all' "
    "reading only), on T; a wiring whose run is not saved, or a stage its run does not hold, is left out and named, and "
    "an arm read on fewer than four T wirings at a stage is not read there.",
)

# ---------------------------------------------------------------------------
# the lock

def check_lock(lock: Mapping) -> Tuple[str, Optional[str]]:
    """The lock's definitions this part uses, checked against the constants it reads them through (E's), and the
    resampling modes (decides, beside). RuntimeError where they differ (the lock is never rewritten: E changed)."""
    th = lock.get('thresholds') or {}
    rs = lock.get('resampling') or {}
    want = dict(nearer=E.NEARER, n_boot=E.N_BOOT, up_seed=E.UP_SEED)
    got = dict(nearer=th.get('nearer'), n_boot=rs.get('n_boot'), up_seed=rs.get('up_seed'))
    bad = [k for k in want if got[k] != want[k]]
    if list(lock.get('megamat_settings') or []) != list(E.MEGAMAT_23):
        bad.append('megamat_settings')
    if list(lock.get('e135_arms') or []) != list(E.E135_ARMS):
        bad.append('e135_arms')
    if list(lock.get('no_class_band') or []) != list(E.NO_CLASS_BAND):
        bad.append('no_class_band')
    if list(lock.get('class_terms') or []) != list(E.CLASS_TERMS):
        bad.append('class_terms')
    if list(lock.get('term_columns') or []) != list(E.TERM_COLUMNS):
        bad.append('term_columns')
    if list(lock.get('d_settings') or []) != list(E.D_SETTINGS):
        bad.append('d_settings')
    if list(lock.get('d_beside') or []) != list(E.D_BESIDE):
        bad.append('d_beside')
    for n in OWN_STEPS:
        s = (lock.get('steps') or {}).get(n) or {}
        if (s.get('up'), s.get('down'), s.get('kind')) != (E.STEPS[n].up, E.STEPS[n].down, E.STEPS[n].kind):
            bad.append(f'steps/{n}')
    for k in ('makes_part_of_a_step', 'carries_downstream'):
        if k not in (lock.get('classes') or {}):
            bad.append(f'classes/{k}')
    if 'own_change' not in (lock.get('definitions') or {}):
        bad.append('definitions/own_change')
    dec, bes = rs.get('decides'), rs.get('beside')
    if dec not in E.RESAMPLE_MODES or (bes is not None and bes not in E.RESAMPLE_MODES):
        bad.append('resampling modes')
    if bad:
        raise RuntimeError(f"E155's lock differs from {E.SCRIPT} on {bad}: steps 4 and 5 are not read")
    return str(dec), (str(bes) if bes else None)


def no_class_names(s0: Optional[Mapping] = None, failed: Sequence[str] = ()) -> List[str]:
    """The names without a class: those leaving a band as scored (E's NO_CLASS_BAND), those whose identity failed in
    disco's step 0 (step0.json's no_class_settings) and those whose identity fails here."""
    out = set(E.NO_CLASS_BAND) | set((s0 or {}).get('no_class_settings') or []) | set(failed)
    return sorted(out)


# ---------------------------------------------------------------------------
# a setting's saved parts at a megamat stage

_C: Dict[object, object] = {}


def stage_reading(stage: str) -> str:
    return f'megamat/{stage}'


def stage_odors(stage: str) -> Tuple[str, ...]:
    """A megamat stage's odors as E148 saved it (all 17)."""
    return tuple(P.reading_odors(stage_reading(stage)))


def stage_parts(name: str, reading: str, odors: Sequence[str], wirings: Sequence[str] = T_WIRINGS
                ) -> Dict[str, pd.DataFrame]:
    """A model's saved parts at a megamat reading on `odors`: per part, wirings x entries (the wirings saved, in
    `wirings`' order), strength as multiples of each wiring's mean over `odors`. E148's names through E's
    `setting_parts`; E142's arms from their runs read again (`e142_parts`)."""
    if name in E142_ARMS:
        return e142_parts(name, reading, odors, wirings)
    return E.setting_parts(None, name, wirings, reading=reading, odors=tuple(odors))


def stage_view(name: str, reading: str, odors: Sequence[str], wirings: Sequence[str] = T_WIRINGS
               ) -> Optional[Dict[str, pd.Series]]:
    """A model's mean view over `wirings` at a reading on `odors` (E's `_weighted_mean` per part); None unless every
    wiring is saved."""
    sp = stage_parts(name, reading, odors, wirings)
    if not sp or any(len(df) != len(wirings) for df in sp.values()):
        return None
    return {q: E._weighted_mean(df) for q, df in sp.items()}


# ---------------------------------------------------------------------------
# E142's runs read again

E142_TAG = 'megamat_{arm}_{wiring}'


def _load_e142_run(arm: str, wiring: str):
    """E142's saved step-1 run of an arm on a wiring (E142's `load_point`); FileNotFoundError if it is not saved."""
    from experiments import E142_imposed_calyx_runs as E142r
    return E142r.load_point(E142_TAG.format(arm=arm.split(':', 1)[1], wiring=wiring))


def _read_run_rows(run, wiring: str, name: str, lock: Mapping) -> Tuple[pd.DataFrame, List[str]]:
    """One run read at megamat's four stages as E148's `read_views` reads it under the 'all' reading (E134's default
    reading with all the stage's flies, the seed index of the wiring's position in E136's WIRINGS): long rows (name,
    wiring, stage, part, entry, value) and the stages the run does not hold."""
    from experiments import E136_stage_population_fit as F
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    group = {st: 'all' for st in M.LOSS_STAGES}
    cache = M._cache_of(group)
    rows, missing = [], []
    with M._in_views():
        rd = R.read_run(run, stages=list(group), lock=lock, flies=cache, seed_index=F.seed_index(wiring))
        for st in group:
            key = (st, M.PANEL, 'on')
            if key not in rd.populations:
                missing.append(st)
                continue
            pop = rd.populations[key]
            ref = E143m._reference('/'.join(key), list(pop.values.columns))
            for q, x in PF.reference_views(pop, ref).items():
                if q in ref.parts:
                    rows.append(pd.DataFrame(dict(name=name, wiring=wiring, stage=st, part=q,
                                                  entry=[str(e) for e in x.index], value=x.to_numpy(dtype=float))))
    return (pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=['name', 'wiring', 'stage', 'part',
                                                                                  'entry', 'value'])), missing


def _e134_lock() -> Mapping:
    if 'e134_lock' not in _C:
        from kcq import stage_readings as R
        _C['e134_lock'] = R.require_lock()
    return _C['e134_lock']


def reread_e142(arms: Sequence[str] = E142_ARMS, wirings: Sequence[str] = T_WIRINGS
                ) -> Tuple[pd.DataFrame, List[dict]]:
    """E142's arms' saved runs on `wirings` read again (`_read_run_rows`), cached: (long rows, the missing: one record per
    wiring not saved or stage not held, with the reason)."""
    key = ('e142', tuple(arms), tuple(wirings))
    if key in _C:
        return _C[key]
    rows, missing = [], []
    for arm in arms:
        for w in wirings:
            try:
                run = _load_e142_run(arm, w)
            except FileNotFoundError as e:
                missing.append(dict(name=arm, wiring=w, stage='all', reason=f'run not saved: {e}'))
                continue
            df, miss = _read_run_rows(run, w, arm, _e134_lock())
            rows.append(df)
            missing += [dict(name=arm, wiring=w, stage=st, reason='the run does not hold the stage') for st in miss]
    out = (pd.concat(rows, ignore_index=True) if rows else
           pd.DataFrame(columns=['name', 'wiring', 'stage', 'part', 'entry', 'value'])), missing
    _C[key] = out
    return out


def e142_parts(name: str, reading: str, odors: Sequence[str], wirings: Sequence[str] = T_WIRINGS
               ) -> Dict[str, pd.DataFrame]:
    """An E142 arm's parts at a megamat reading, from its runs read again, as E152's `megamat_table` and E's
    `setting_parts` lay out E148's (each part's columns the flies' entries, then restricted to `odors`)."""
    rows, _ = reread_e142(wirings=tuple(T_WIRINGS) if set(wirings) <= set(T_WIRINGS) else tuple(wirings))
    stage = P.READINGS[reading].stage
    x = rows[(rows['name'] == name) & (rows['stage'] == stage)]
    if not len(x):
        return {}
    flies = P.table_of(reading).fly_parts
    out = {}
    for q in E.PARTS:
        y = x[x['part'] == q]
        if not len(y) or q not in flies:
            continue
        wide = y.pivot(index='wiring', columns='entry', values='value').reindex(columns=flies[q].columns)
        wide = wide.reindex([w for w in wirings if w in set(wide.index)])
        wide.index.name = None
        wide.columns.name = None
        out[q] = P.restrict(wide.astype(float), q, odors)
    return out


# ---------------------------------------------------------------------------
# step 4: the models' own changes

def _deltas(name: str, up: Mapping[str, pd.Series], down: Mapping[str, pd.Series]) -> Dict[str, pd.Series]:
    """A model's change per part on the step's reference entries (its downstream view minus its upstream view)."""
    ref = E.reference(name)
    return {q: down[q].reindex(ref.mean[q].index) - up[q].reindex(ref.mean[q].index) for q in ref.mean
            if q in up and q in down}


def flies_change(name: str) -> Dict[str, pd.Series]:
    """The flies' change per part on the step's reference entries: the downstream flies' mean minus the upstream flies'
    mean (the yardstick's prediction)."""
    ref = E.reference(name)
    y = E.yardstick_views(name)
    return {q: ref.mean[q] - y[q].reindex(ref.mean[q].index) for q in ref.mean if q in y}


def own_change_rows(name: str, delta: Mapping[str, pd.Series], mode: str, n_boot: int = E.N_BOOT) -> pd.DataFrame:
    """A model's change put onto the stage before, read on each resample of the downstream flies (resamples x terms):
    'fixed' onto the upstream flies' full mean (the ruling's deciding reading), 'paired' onto the same redrawn upstream
    mean as the yardstick's on that resample (beside)."""
    if mode not in E.RESAMPLE_MODES:
        raise ValueError(f'{mode=}')
    s = E.STEPS[name]
    ref = E.reference(name)
    Wd, Wu = E.paired_weights(name, n_boot)
    means = ref.means_of(Wd)
    if mode == 'fixed':
        y = E.yardstick_views(name, odors=ref.odors)
        pred = {q: y[q].reindex(ref.mean[q].index) + delta[q] for q in delta if q in y}
        return E.terms([pred], ref, means)
    up = E.flies_parts(s.up, ref.odors)
    arrays = {q: E._wmean_rows(up[q].reindex(columns=ref.mean[q].index), Wu) +
              delta[q].to_numpy(dtype=float)[None, :] for q in E.PARTS if q in up and q in ref.mean and q in delta}
    return E.terms_arrays(arrays, ref, means)


def _pearson(a: pd.Series, b: pd.Series) -> float:
    x, y = np.asarray(a, dtype=float), np.asarray(b.reindex(a.index), dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3 or np.std(x[ok]) == 0 or np.std(y[ok]) == 0:
        return np.nan
    return float(np.corrcoef(x[ok], y[ok])[0, 1])


def describe(text: str, term: str) -> str:
    """A class's text on a term: as it is on strength (a gating view), as a description on the pattern."""
    if term in E.GATING_TERMS or text == 'no class':
        return text
    return f'{text} on the {term} (a description; the {term} does not gate)'


def own_change_part(name: str, setting: str, modes: Sequence[str], no_class: Sequence[str] = (),
                    n_boot: int = E.N_BOOT) -> Tuple[dict, List[dict]]:
    """One setting at one later megamat step: its own change put onto the stage before, read once and on the resamples
    under each mode, with its class per class term, the control's share, the correlation of its change with the flies'
    and its own value at the downstream stage beside; and each wiring's own change (beside)."""
    s = E.STEPS[name]
    od = E.step_odors(name)
    ref = E.reference(name)
    rec = dict(key=E._key('own', name, setting), step=name, name=setting, up=s.up, down=s.down, n_odors=len(od),
               e135_arm=setting in E.E135_ARMS, deciding=setting in E.D_SETTINGS,
               in_23=setting in E.MEGAMAT_23)
    up, down = stage_view(setting, s.up, od), stage_view(setting, s.down, od)
    if up is None or down is None:
        rec.update(read=False, why='not every T wiring saved at both stages')
        return rec, []
    rec['read'] = True
    delta = _deltas(name, up, down)
    pred = E.own_change_views(name, up, down)
    val = E.terms([pred], ref).iloc[0]
    sv = E.terms([down], ref).iloc[0]
    y = E.yardstick(name)
    rec.update({f'own:{c}': float(val[c]) for c in E.TERM_COLUMNS if c in val})
    rec.update({f'yardstick:{c}': float(y[c]) for c in E.CLASS_TERMS + ('level',)})
    rec.update({f'setting:{c}': float(sv[c]) for c in E.CLASS_TERMS + ('level',)})
    fc = flies_change(name)
    rec.update({f'r:{q}': _pearson(delta[q], fc[q]) for q in E.PARTS if q in delta and q in fc})
    cls_by = {}
    for m in modes:
        rows = own_change_rows(name, delta, m, n_boot)
        ym = E.yardstick_rows(name, m, n_boot)
        for c in E.CLASS_TERMS:
            lo, hi = E.nearer_share(rows, ym, c), E.further_share(rows, ym, c)
            cls = 'no class' if setting in set(no_class) else E.classify(lo, hi)
            makes = cls == 'nearer than no step'
            cls_by[(m, c)] = cls
            rec.update({f'{m}:{c}:below': lo, f'{m}:{c}:above': hi, f'{m}:{c}:cls': cls,
                        f'{m}:{c}:wording': E.wording(cls, c), f'{m}:{c}:makes_part': bool(makes),
                        f'{m}:{c}:makes_part_wording': describe('no class' if cls == 'no class' else
                                                                ('makes part of a step' if makes else
                                                                 'makes no part of a step'), c)})
            if m == 'paired':
                rec[f'{m}:{c}:control_below'] = E.nearer_share(E.control_rows(name, n_boot), ym, c)
    if len(modes) > 1:
        for c in E.CLASS_TERMS:
            rec[f'{c}:modes_differ'] = bool(cls_by[(modes[0], c)] != cls_by[(modes[1], c)])
    wrows = []
    sp_up, sp_down = stage_parts(setting, s.up, od), stage_parts(setting, s.down, od)
    for w in T_WIRINGS:
        if not all(w in df.index for df in list(sp_up.values()) + list(sp_down.values())):
            continue
        pw = E.own_change_views(name, {q: df.loc[w] for q, df in sp_up.items()},
                                {q: df.loc[w] for q, df in sp_down.items()})
        t = E.terms([pw], ref).iloc[0]
        wrows.append(dict(key=E._key('own_wiring', name, setting, w), step=name, name=setting, wiring=w,
                          **{c: float(t[c]) for c in ('strength', 'level', 'pattern', 'sharing')},
                          yardstick_pattern=float(y['pattern']), yardstick_strength=float(y['strength'])))
    return rec, wrows


def step4(modes: Sequence[str], no_class: Sequence[str] = (), names: Optional[Sequence[str]] = None,
          steps: Sequence[str] = OWN_STEPS, n_boot: int = E.N_BOOT) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 4: every name (E's `megamat_names`: megamat's 23 and E135's nine arms) at every later megamat step."""
    names = list(E.megamat_names()) if names is None else list(names)
    rows, wrows = [], []
    for n in steps:
        for st in names:
            r, w = own_change_part(n, st, modes, no_class, n_boot)
            rows.append(r)
            wrows += w
    return pd.DataFrame(rows), pd.DataFrame(wrows)


def letter_e(tab: pd.DataFrame, mode: str, deciding: Sequence[str] = E.D_SETTINGS,
             beside: Sequence[str] = E.D_BESIDE, steps: Sequence[str] = OWN_STEPS) -> dict:
    """(e) under a mode (OWN_E_RULE): None where no deciding setting is classed at some step."""
    x = tab[tab['step'].isin(list(steps)) & tab['read'].astype(bool)]
    col = f'{mode}:pattern:cls'

    def makers(names, term='pattern'):
        z = x[x['name'].isin(list(names)) & (x[f'{mode}:{term}:cls'] == 'nearer than no step')]
        return [f'{r.name}@{r.step}' for r in z[['name', 'step']].itertuples(index=False)]
    classed = {n: int(((x['step'] == n) & x['name'].isin(list(deciding)) & (x[col] != 'no class')).sum())
               for n in steps}
    unread = sorted(f'{r.name}@{r.step}' for r in
                    tab[tab['step'].isin(list(steps)) & ~tab['read'].astype(bool) &
                        tab['name'].isin(list(deciding))][['name', 'step']].itertuples(index=False))
    dec = makers(deciding)
    applies = None if not all(classed.values()) else not dec
    return dict(applies=applies, mode=mode, makes_part=dec, classed=classed, unread=unread,
                makes_part_beside=makers(beside), makes_part_on_strength=makers(deciding, 'strength'))


# ---------------------------------------------------------------------------
# step 5: what the dendrites right carry

def stage_values(name: str, stage: str) -> Optional[Tuple[pd.Series, pd.DataFrame]]:
    """A model at a megamat stage on its 17 odors against all its flies: (the terms of its mean view over T, each T
    wiring's own terms); None unless every T wiring is read."""
    rd, od = stage_reading(stage), stage_odors(stage)
    sp = stage_parts(name, rd, od)
    if not sp or any(len(df) != len(T_WIRINGS) for df in sp.values()):
        return None
    ref = E.ref_of(rd, od)
    mv = {q: E._weighted_mean(df) for q, df in sp.items()}
    ws = list(next(iter(sp.values())).index)
    wt = E.terms([{q: df.loc[w] for q, df in sp.items()} for w in ws], ref).set_axis(ws, axis=0)
    return E.terms([mv], ref).iloc[0], wt


def _spread(x) -> float:
    x = np.asarray(list(x), dtype=float)
    x = x[np.isfinite(x)]
    return float(np.std(x, ddof=1)) if len(x) > 1 else np.nan


def step5(no_class: Sequence[str] = (), arms: Sequence[Arm5] = ARMS5, stages: Sequence[str] = STAGES5
          ) -> Tuple[pd.DataFrame, pd.DataFrame, List[dict]]:
    """Step 5: every arm against its base at every megamat stage, by term (one row per arm, stage and term), the
    classes (one row per arm and stage: 'carries downstream' on the pattern at the stages after the dendrites, strength
    beside), and the arms and stages not read (named)."""
    rows, crows, missing = [], [], []
    vals: Dict[Tuple[str, str], Optional[Tuple[pd.Series, pd.DataFrame]]] = {}

    def get(name, st):
        if (name, st) not in vals:
            vals[(name, st)] = stage_values(name, st)
        return vals[(name, st)]
    e142_missing = reread_e142()[1] if any(a.source == 'E142' for a in arms) else []
    for a in arms:
        for st in stages:
            av, bv = get(a.name, st), get(a.base, st)
            if av is None or bv is None:
                why = [m['reason'] + f" ({m['wiring']})" for m in e142_missing if m['name'] == a.name and
                       m['stage'] in ('all', st)] if a.source == 'E142' else []
                missing.append(dict(name=a.name, base=a.base, stage=st,
                                    reason='; '.join(why) or ('the arm' if av is None else 'its base') +
                                    ' not read on every T wiring'))
                continue
            (aval, awt), (bval, bwt) = av, bv
            later = st in LATER5
            for c in TERMS5:
                if c not in aval.index or c not in bval.index:
                    continue
                ch = (awt[c] - bwt[c].reindex(awt.index)).to_numpy(dtype=float)
                below_by = float(bval[c] - aval[c])
                spread = _spread(bwt[c])
                rows.append(dict(key=E._key('dend', a.name, st, c), name=a.name, base=a.base, kind=a.kind,
                                 right_of=a.right_of, source=a.source, beside=a.beside, stage=st, later=later, term=c,
                                 arm=float(aval[c]), base_value=float(bval[c]), below_by=below_by,
                                 base_spread=spread, below_by_more_than_spread=bool(np.isfinite(spread) and
                                                                                  below_by > spread),
                                 arm_mean_t=float(np.nanmean(awt[c])), base_mean_t=float(np.nanmean(bwt[c])),
                                 change_mean=float(np.nanmean(ch)), change_sd=_spread(ch)))
            nc = a.name in set(no_class) or a.base in set(no_class)
            rec = dict(key=E._key('carry', a.name, st), name=a.name, base=a.base, kind=a.kind, right_of=a.right_of,
                       source=a.source, beside=a.beside or not later, stage=st, later=later)
            for c in E.CLASS_TERMS:
                below_by, spread = float(bval[c] - aval[c]), _spread(bwt[c])
                hit = bool(np.isfinite(spread) and below_by > spread)
                rec.update({f'{c}:arm': float(aval[c]), f'{c}:base': float(bval[c]), f'{c}:below_by': below_by,
                            f'{c}:base_spread': spread, f'{c}:below_by_more_than_spread': hit})
            carries = None if nc else bool(rec['pattern:below_by_more_than_spread'])
            rec['carries'] = carries
            rec['cls'] = 'no class' if nc else ('carries downstream' if carries else 'does not carry downstream')
            rec['wording'] = describe(rec['cls'], 'pattern')
            crows.append(rec)
    cl = pd.DataFrame(crows)
    if len(cl):
        cc = []
        for r in cl.itertuples(index=False):
            if r.kind != 'right':
                cc.append(None)
                continue
            ctl = cl[(cl['right_of'] == r.name) & (cl['kind'] == 'control') & (cl['stage'] == r.stage)]
            cc.append(sorted(ctl.loc[ctl['carries'] == True, 'name']) if len(ctl) else None)    # noqa: E712
        cl['controls_carrying'] = [None if x is None else ';'.join(x) for x in cc]
        cl['carries_with_a_control'] = [bool(r.carries) and bool(x) if x is not None else None
                                        for r, x in zip(cl.itertuples(index=False), cc)]
    return pd.DataFrame(rows), cl, missing


def letter_h(cl: pd.DataFrame, arms: Sequence[str] = H_ARMS, stages: Sequence[str] = PAST_BOUTONS) -> dict:
    """(h) (OWN_H_RULE): None where no arm with the dendrites right is classed at the claws or the somata."""
    if not len(cl):
        return dict(applies=None, carries=[], read=[], beside={})
    x = cl[cl['name'].isin(list(arms)) & cl['stage'].isin(list(stages)) & cl['carries'].notna()]
    carriers = sorted(f'{r.name}@{r.stage}' for r in x[x['carries'] == True].itertuples(index=False))  # noqa: E712
    read = sorted(f'{r.name}@{r.stage}' for r in x.itertuples(index=False))
    wanted = [f'{a}@{s}' for a in arms for s in stages]
    besides = cl[~(cl['name'].isin(list(arms)) & cl['stage'].isin(list(stages))) & (cl['carries'] == True)]  # noqa
    return dict(applies=(None if not read else not carriers), carries=carriers, read=read,
                not_read=[w for w in wanted if w not in read],
                carries_beside=sorted(f'{r.name}@{r.stage}' for r in besides.itertuples(index=False)),
                with_a_control=sorted(f'{r.name}@{r.stage}' for r in x.itertuples(index=False)
                                      if r.carries_with_a_control))


# ---------------------------------------------------------------------------
# the identities

def _e148_direct(name: str, stage: str, wirings: Sequence[str] = T_WIRINGS) -> Dict[str, pd.DataFrame]:
    """E148's saved views of a name at a stage read directly (reading 'all'), per part wirings x entries (as saved)."""
    d = H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'views'
    key = ('e148', stage)
    if key not in _C:
        _C[key] = pd.read_parquet(d / 'settings.parquet', filters=[('stage', '==', stage), ('reading', '==', 'all')],
                                  columns=['name', 'wiring', 'part', 'entry', 'value'])
    x = _C[key]
    x = x[(x['name'].astype(str) == name) & x['wiring'].astype(str).isin(list(wirings))]
    out = {}
    for q in E.PARTS:
        y = x[x['part'].astype(str) == q]
        if len(y):
            out[q] = y.assign(wiring=y['wiring'].astype(str), entry=y['entry'].astype(str)).pivot(
                index='wiring', columns='entry', values='value')
    return out


def identity_e148_parts(names: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Every name's per-wiring parts at megamat's four stages (`stage_parts`, all 17 odors) against E148's settings
    views read directly, as saved."""
    rows = []
    for nm in (list(dict.fromkeys(list(E.megamat_names()) + [A1])) if names is None else list(names)):
        for st in STAGES5:
            mine = stage_parts(nm, stage_reading(st), stage_odors(st))
            dire = _e148_direct(nm, st)
            for q in E.PARTS:
                if q not in mine or q not in dire:
                    rows.append(dict(key=E._key('id_e148', nm, st, q), kind='e148_parts', name=nm, stage=st, part=q,
                                     n=0, max_abs_diff=float('inf')))
                    continue
                a = mine[q]
                b = dire[q].reindex(index=a.index, columns=a.columns)
                d = np.abs(a.to_numpy(dtype=float) - b.to_numpy(dtype=float))
                same_nan = np.isnan(a.to_numpy(dtype=float)) == np.isnan(b.to_numpy(dtype=float))
                rows.append(dict(key=E._key('id_e148', nm, st, q), kind='e148_parts', name=nm, stage=st, part=q,
                                 n=int(a.size), max_abs_diff=float(np.nanmax(d)) if np.isfinite(d).any() and
                                 same_nan.all() else (0.0 if same_nan.all() else float('inf'))))
    out = pd.DataFrame(rows)
    out['passed'] = (out['max_abs_diff'] <= OWN_TOL) & (out['n'] > 0)
    return out


def identity_e154() -> pd.DataFrame:
    """Each name's mean over its record's wirings of its per-wiring terms at megamat's four stages (through
    `stage_parts`) against E154's step-1 rows against all the flies, on every column both hold (E145's cells on their
    eight wirings, the others on T)."""
    ref = pd.read_csv(E.lock_files()['e154_step1_split'], float_precision='round_trip')
    ref = ref[(ref['against'] == 'all') & ref['reading'].isin([stage_reading(s) for s in STAGES5])]
    wir = {k: tuple(w) for k, _, _, _, w in E.S4._record_names()}
    names = set(E.megamat_names())
    cols = [c for c in E.TERM_COLUMNS if c in ref.columns and c not in E.STRENGTH_PARTS]
    rows = []
    for r in ref.to_dict('records'):
        w = tuple(T_WIRINGS) if r['record'] == FAMILY else wir.get(r['record'])
        if r['name'] not in names or w is None:
            continue
        st = P.READINGS[r['reading']].stage
        od = stage_odors(st)
        sp = stage_parts(r['name'], r['reading'], od, w)
        if not sp or any(len(df) != len(w) for df in sp.values()):
            d = float('inf')
        else:
            t = E.terms([{q: df.loc[x] for q, df in sp.items()} for x in w], E.ref_of(r['reading'], od))
            m = t.mean(axis=0)
            d = max(E._diff(m[c], r[c]) for c in cols)
        rows.append(dict(key=E._key('id_e154', r['record'], r['reading']), kind='e154', name=r['name'],
                         record=r['record'], stage=st, wirings=len(w), n=len(cols), max_abs_diff=d))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= OWN_TOL
    return out


def identity_yardstick(n_boot: int = E.N_BOOT, modes: Sequence[str] = E.RESAMPLE_MODES,
                       steps: Sequence[str] = OWN_STEPS) -> pd.DataFrame:
    """A model with no change put onto the stage before is the yardstick: read once (E's `yardstick`) and on the
    resamples under each mode (E's `yardstick_rows`); so it ties on every resample."""
    rows = []
    for n in steps:
        ref = E.reference(n)
        zero = {q: pd.Series(0.0, index=ref.mean[q].index) for q in ref.mean}
        y = E.yardstick_views(n)
        once = E.terms([E.own_change_views(n, y, y)], ref).iloc[0]
        yy = E.yardstick(n)
        cols = [c for c in E.TERM_COLUMNS if c in once.index]
        rows.append(dict(key=E._key('id_yard', n, 'once'), kind='yardstick', step=n, mode='once', n=len(cols),
                         max_abs_diff=max(E._diff(once[c], yy[c]) for c in cols), ties_below=np.nan,
                         ties_above=np.nan))
        for m in modes:
            a, b = own_change_rows(n, zero, m, n_boot), E.yardstick_rows(n, m, n_boot)
            cs = [c for c in cols if c in a and c in b]
            d = max(float(np.nanmax(np.abs(a[c].to_numpy() - b[c].to_numpy()))) for c in cs)
            rows.append(dict(key=E._key('id_yard', n, m), kind='yardstick', step=n, mode=m, n=len(cs), max_abs_diff=d,
                             ties_below=E.nearer_share(a, b, 'pattern'), ties_above=E.further_share(a, b, 'pattern'),
                             cls=E.classify(E.nearer_share(a, b, 'pattern'), E.further_share(a, b, 'pattern'))))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= OWN_TOL
    return out


def identity_flies_change(steps: Sequence[str] = OWN_STEPS) -> pd.DataFrame:
    """A model whose change is the flies' change gives 0 once put onto the stage before (strength, the level, the
    pattern and the sharing error)."""
    rows = []
    for n in steps:
        ref = E.reference(n)
        y = E.yardstick_views(n)
        fc = flies_change(n)
        m_up = {q: y[q] * 1.3 + 0.1 for q in fc}
        m_down = {q: m_up[q].reindex(fc[q].index) + fc[q] for q in fc}
        t = E.terms([E.own_change_views(n, m_up, m_down)], ref).iloc[0]
        cols = ('strength', 'level', 'pattern', 'sharing')
        rows.append(dict(key=E._key('id_flies', n), kind='flies_change', step=n, n=len(cols),
                         max_abs_diff=max(abs(float(t[c])) for c in cols)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= ZERO_TOL
    return out


def identity_own_change_views(names: Sequence[str] = (FAMILY, A1), steps: Sequence[str] = OWN_STEPS) -> pd.DataFrame:
    """This module's prediction (the upstream flies' full mean plus `_deltas`) is E's `own_change_views`, bit for
    bit."""
    rows = []
    for n in steps:
        s, od = E.STEPS[n], E.step_odors(n)
        y = E.yardstick_views(n)
        for nm in names:
            up, down = stage_view(nm, s.up, od), stage_view(nm, s.down, od)
            if up is None or down is None:
                rows.append(dict(key=E._key('id_ocv', n, nm), kind='own_change_views', step=n, name=nm, n=0,
                                 max_abs_diff=float('inf')))
                continue
            dl = _deltas(n, up, down)
            ov = E.own_change_views(n, up, down)
            d = max(float(np.nanmax(np.abs((y[q].reindex(dl[q].index) + dl[q]).to_numpy() -
                                           ov[q].reindex(dl[q].index).to_numpy()))) for q in dl)
            rows.append(dict(key=E._key('id_ocv', n, nm), kind='own_change_views', step=n, name=nm, n=len(dl),
                             max_abs_diff=d))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] == 0.0
    return out


# the probe's values (the entry's step table's last column, and the bullet on E135's imposed arm, 17 odors)
PROBE_OWN: Dict[str, float] = {n: v[-1] for n, v in E.PROBE_STEPS.items()}
PROBE_STAGES: Dict[Tuple[str, str], float] = {
    ('E135:imposed', 'pn_dendrite'): 0.574, ('E135:imposed', 'pn_bouton'): 0.852, (FAMILY, 'pn_bouton'): 0.937,
    ('E135:imposed', 'kc_claw'): 1.103, (FAMILY, 'kc_claw'): 0.922, ('E135:imposed', 'kc_soma'): 1.155,
    (FAMILY, 'kc_soma'): 0.978}


def identity_probe() -> pd.DataFrame:
    rows = []
    for n, v in PROBE_OWN.items():
        s, od = E.STEPS[n], E.step_odors(n)
        up, down = stage_view(FAMILY, s.up, od), stage_view(FAMILY, s.down, od)
        here = float(E.terms([E.own_change_views(n, up, down)], E.reference(n)).iloc[0]['pattern'])
        rows.append(dict(key=E._key('id_probe', 'own', n), kind='probe', step=n, name=FAMILY, here=here, printed=v,
                         max_abs_diff=E._diff(here, v)))
    for (nm, st), v in PROBE_STAGES.items():
        sv = stage_values(nm, st)
        here = float(sv[0]['pattern']) if sv is not None else np.nan
        rows.append(dict(key=E._key('id_probe', nm, st), kind='probe', stage=st, name=nm, here=here, printed=v,
                         max_abs_diff=E._diff(here, v)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= E.PROBE_TOL
    return out


def identity_e142_reread(wirings: Sequence[str] = T_WIRINGS) -> pd.DataFrame:
    """A1's saved runs on T read again by `_read_run_rows` (E142's arms' reading) against E148's saved views of A1."""
    from experiments import E143_megamat_fly_sampling as E143m
    st_a1 = next(s for s in E143m.SETTINGS if s.name == A1)
    runs = E143m.setting_runs(st_a1, 'megamat', tuple(wirings))
    rows = []
    got = []
    for w in wirings:
        if w not in runs:
            rows.append(dict(key=E._key('id_reread', A1, w), kind='e142_reread', name=A1, wiring=w, stage='all', n=0,
                             max_abs_diff=float('inf')))
            continue
        df, _ = _read_run_rows(runs[w], w, A1, _e134_lock())
        got.append(df)
    mine = pd.concat(got, ignore_index=True) if got else pd.DataFrame(columns=['wiring', 'stage', 'part', 'entry',
                                                                               'value'])
    d = H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'views'
    sv = pd.read_parquet(d / 'settings.parquet', filters=[('name', '==', A1), ('reading', '==', 'all')],
                         columns=['wiring', 'stage', 'part', 'entry', 'value'])
    sv = sv[sv['wiring'].astype(str).isin(list(wirings))]
    for c in ('wiring', 'stage', 'part', 'entry'):
        sv[c] = sv[c].astype(str)
        mine[c] = mine[c].astype(str)
    j = sv.merge(mine, on=['wiring', 'stage', 'part', 'entry'], how='outer', suffixes=('_e148', '_here'))
    for (w, st), g in j.groupby(['wiring', 'stage']):
        a, b = g['value_e148'].to_numpy(dtype=float), g['value_here'].to_numpy(dtype=float)
        same_nan = bool((np.isnan(a) == np.isnan(b)).all())
        dd = np.abs(a - b)
        rows.append(dict(key=E._key('id_reread', A1, w, st), kind='e142_reread', name=A1, wiring=w, stage=st,
                         n=int(len(g)), max_abs_diff=(float(np.nanmax(dd)) if np.isfinite(dd).any() else 0.0)
                         if same_nan else float('inf')))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= OWN_TOL
    return out


def identity_e142_stages(arms: Sequence[str] = E142_ARMS) -> pd.DataFrame:
    """E142's arms' runs read again hold every megamat stage on every T wiring, each part laid out as A1's saved parts
    (the same wirings and entries; no value is compared): the stages that step 5 can read, the rest named."""
    _, missing = reread_e142()
    rows = []
    for arm in arms:
        for st in STAGES5:
            rd, od = stage_reading(st), stage_odors(st)
            mine, a1 = e142_parts(arm, rd, od), stage_parts(A1, rd, od)
            miss = [m for m in missing if m['name'] == arm and m['stage'] in ('all', st)]
            ok = bool(mine) and not miss and all(q in mine and list(mine[q].index) == list(a1[q].index) and
                                                 list(mine[q].columns) == list(a1[q].columns) for q in a1)
            rows.append(dict(key=E._key('id_e142_stages', arm, st), kind='e142_stages', name=arm, stage=st,
                             n=int(sum(df.size for df in mine.values())), max_abs_diff=0.0 if ok else float('inf'),
                             why='; '.join(f"{m['wiring']}: {m['reason']}" for m in miss)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] == 0.0
    return out


IDENTITY_FNS = (('e148_parts', identity_e148_parts), ('e154', identity_e154), ('yardstick', identity_yardstick),
                ('flies_change', identity_flies_change), ('own_change_views', identity_own_change_views),
                ('probe', identity_probe), ('e142_reread', identity_e142_reread), ('e142_stages', identity_e142_stages))


def identities(verbose: bool = False) -> pd.DataFrame:
    """Every identity (IDENTITY_FNS) in one table (a `kind` column)."""
    t0 = time.time()
    out = []
    for nm, fn in IDENTITY_FNS:
        df = fn()
        out.append(df.assign(kind=nm))
        if verbose:
            ok = df.loc[np.isfinite(df['max_abs_diff']), 'max_abs_diff']
            print(f'identity {nm}: passed {bool(df["passed"].all())} ({len(df)} rows, largest difference '
                  f'{float(ok.max()) if len(ok) else float("nan"):.3g}) {time.time() - t0:.0f} s', flush=True)
    return pd.concat(out, ignore_index=True)


def failed_names(ids: pd.DataFrame) -> List[str]:
    """The names without a class from this part's identities: a name whose e148_parts or e154 identity fails, and E142's
    arms when the reread of A1 fails."""
    bad = ids[~ids['passed'].astype(bool)]
    out = set(bad.loc[bad['kind'].isin(['e148_parts', 'e154']), 'name'].dropna().astype(str))
    if (bad['kind'] == 'e142_reread').any():
        out |= set(E142_ARMS)
    return sorted(out)


# ---------------------------------------------------------------------------
# the run part and the score's call

CLASSES_FILE = 'steps45_classes.json'


def reading_e(e: Mapping) -> str:
    if e.get('applies') is None:
        return f"(e) not read: a deciding setting is not classed at {[k for k, v in e['classed'].items() if not v]}"
    head = ('(e) holds: no setting that decides makes part of a step on the pattern at megamat\'s three later steps'
            if e['applies'] else f"(e) does not hold: {', '.join(e['makes_part'])} make part of a step on the pattern")
    tail = (f" under the {e['mode']} reading ({sum(e['classed'].values())} classed setting-steps; a description, the "
            f"pattern does not gate)")
    extra = []
    if e.get('makes_part_beside'):
        extra.append(f"E135's arms beside: {', '.join(e['makes_part_beside'])}")
    if e.get('makes_part_on_strength'):
        extra.append(f"on strength (beside): {', '.join(e['makes_part_on_strength'])}")
    return head + tail + ('. ' + '; '.join(extra) if extra else '') + '.'


def reading_h(h: Mapping) -> str:
    if h.get('applies') is None:
        return '(h) not read: no arm with the dendrites right is read at the claws or the somata'
    head = ('(h) holds: neither arm with the dendrites right carries the pattern past the boutons'
            if h['applies'] else f"(h) does not hold: {', '.join(h['carries'])} carry the pattern downstream")
    extra = []
    if h.get('not_read'):
        extra.append(f"not read: {', '.join(h['not_read'])}")
    if h.get('carries_beside'):
        extra.append(f"carrying beside: {', '.join(h['carries_beside'])}")
    if h.get('with_a_control'):
        extra.append(f"a permuted control carries too: {', '.join(h['with_a_control'])}")
    return head + ' (a description; the pattern does not gate)' + ('. ' + '; '.join(extra) if extra else '') + '.'


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    return E._write_csv(df, name)


def run_steps45(lock: Mapping, s0: Optional[Mapping] = None, n_boot: int = E.N_BOOT) -> dict:
    """Steps 4 and 5 on the lock: the identities, the tables, the letters (e) and (h) and the provenance, written to
    the results folder (module docstring); returns the classes record."""
    dec, bes = check_lock(lock)
    modes = [dec] + ([bes] if bes else [])
    commits = H.code_commits()
    t0 = time.time()
    ids = identities(verbose=True)
    _write_csv(ids, 'steps45_identities.csv')
    no_class = no_class_names(s0, failed_names(ids))
    t4, w4 = step4(modes, no_class, n_boot=n_boot)
    _write_csv(t4, 'steps45_own_change.csv')
    _write_csv(w4, 'steps45_own_change_wirings.csv')
    print(f'step 4: {len(t4)} rows {time.time() - t0:.0f} s', flush=True)
    t5, c5, miss = step5(no_class)
    _write_csv(t5, 'steps45_dendrites.csv')
    _write_csv(c5, 'steps45_dendrites_classes.csv')
    print(f'step 5: {len(c5)} classes, {len(miss)} not read {time.time() - t0:.0f} s', flush=True)
    e = letter_e(t4, dec)
    e_beside = letter_e(t4, bes) if bes else None
    h = letter_h(c5)
    outcomes = [x for x, v in (('e', e), ('h', h)) if v.get('applies')]
    id_sum = {k: dict(rows=int((ids['kind'] == k).sum()), passed=bool(ids.loc[ids['kind'] == k, 'passed'].all()),
                      max_abs_diff=float(ids.loc[(ids['kind'] == k) & np.isfinite(ids['max_abs_diff']),
                                                 'max_abs_diff'].max()),
                      failed=ids.loc[(ids['kind'] == k) & ~ids['passed'].astype(bool), 'key'].tolist()[:30])
              for k, _ in IDENTITY_FNS}
    rec = dict(part=PART, script=SCRIPT, outcomes=outcomes, e=e, e_beside_mode=e_beside,
               e_differs_between_modes=bool(e_beside is not None and e_beside.get('applies') != e.get('applies')),
               h=h, readings=dict(e=reading_e(e), h=reading_h(h)),
               outcome_text={x: E.OUTCOMES[x] for x in 'eh'}, rules=dict(e=OWN_E_RULE, h=OWN_H_RULE),
               modes=dict(decides=dec, beside=bes), no_class=no_class, missing=miss, identities=id_sum,
               identity_passed=bool(ids['passed'].all()), judgments=list(JUDGMENTS),
               tables=['steps45_own_change.csv', 'steps45_own_change_wirings.csv', 'steps45_dendrites.csv',
                       'steps45_dendrites_classes.csv', 'steps45_identities.csv'],
               n_boot=n_boot, seconds=round(time.time() - t0, 1), host=E._host(), time=E._now(),
               lock_sha256=lock.get('sha256'))
    E._write_json(E.results_dir() / CLASSES_FILE, rec)
    E._write_json(E.results_dir() / f'provenance_{PART}.json',
                  dict(part=PART, script=SCRIPT, **commits, host=E._host(), time=E._now(),
                       lock_sha256=lock.get('sha256'), seconds=rec['seconds'],
                       inputs=dict(e148_settings_views=str(E.lock_files()['e148_settings_views']),
                                   e154_step1_split=str(E.lock_files()['e154_step1_split']),
                                   e142_runs=sorted({str(p) for p in _e142_dirs()}))))
    return rec


def _e142_dirs() -> List[Path]:
    from experiments import E142_imposed_calyx_runs as E142r
    return list(E142r.step1_dirs())


def _summary(rec: Mapping) -> dict:
    return dict(outcomes=list(rec.get('outcomes') or []), readings=rec.get('readings'), e=rec.get('e'), h=rec.get('h'),
                modes=rec.get('modes'), identity_passed=rec.get('identity_passed'), no_class=rec.get('no_class'),
                missing=rec.get('missing'), tables=rec.get('tables'), lock_sha256=rec.get('lock_sha256'))


def score_steps_4_5(lock: Mapping) -> dict:
    """The score's call (disco's `part_score`): steps 4 and 5's classes, read back from steps45_classes.json when it was
    written on this lock, else run (`run_steps45`, which writes the tables); 'outcomes' the letters that hold among (e)
    and (h)."""
    p = E.results_dir() / CLASSES_FILE
    if p.exists():
        rec = json.loads(p.read_text())
        if rec.get('lock_sha256') == lock.get('sha256'):
            return _summary(rec)
    return _summary(run_steps45(lock, E.require_step0()))


def part_steps45() -> dict:
    """`--part steps45`: on the committed lock, after disco's step 0."""
    lock = E.require_lock()
    s0 = E.require_step0()
    return _summary(run_steps45(lock, s0))


def part_identities() -> dict:
    """`--part identities`: every identity printed, nothing written (no lock needed)."""
    ids = identities(verbose=True)
    bad = ids[~ids['passed'].astype(bool)]
    if len(bad):
        print(bad.to_string()[:5000], flush=True)
    by = {k: dict(rows=int((ids['kind'] == k).sum()), passed=bool(ids.loc[ids['kind'] == k, 'passed'].all()),
                  max_abs_diff=float(ids.loc[(ids['kind'] == k) & np.isfinite(ids['max_abs_diff']),
                                             'max_abs_diff'].max()))
          for k, _ in IDENTITY_FNS}
    return dict(passed=bool(ids['passed'].all()), by_kind=by, failed_names=failed_names(ids))


PARTS_CLI: Tuple[str, ...] = ('steps45', 'identities')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

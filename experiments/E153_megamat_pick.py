#!/usr/bin/env python3
"""E153's steps 4 and 5 (viki's part; experiment_priorities.md, E153, design steps 4 and 5; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-29 14:46; viki's part claimed 2026-11-29 15:05). The lock, the gates, the
classes under a gate and the score are disco's (experiments/E153_classes_with_sharing.py, `G` here); disco's `--part
score` calls `score_steps_4_5(lock)`. No simulation, no fit, no gate adopted: strength by odor alone chooses and gates,
and the classes as scored stand. A class under a gate other than the adopted one is written by disco's `wording`.

Step 4, megamat's pick at the held-out somata, under each gate of GATES ('strength' the adopted gate, the identity):
- megamat's pick: the setting that megamat's stage error under the gate (disco's `megamat_stage_error`: the root mean
  square over the four stages of each stage's error under the gate, the mean over T) puts lowest among the nine at
  pn_inhadd 1000 (E150's set 'inhadd1000'), against each half 'a' and 'b' of the first fit's split by that half's own
  reading;
- the pick's class under the gate: disco's `classes` for every class record of that setting (its megamat name);
- "megamat's pick is found again" (a gate): against each half, the pick has no held-out panel (validation2's six, the
  control mixtures, the APL16 somata with APL on and off) worse by more than its spread under the gate: the change from
  the unrefitted family (the mean over T of the per-wiring differences) above the family's spread there (the SD over its
  eight wirings, in the gate's error), E152's part B's `_read_cmp` (E136's `compare`), the comparison disco's `classify`
  reads at a held-out panel; the kiwi mixtures beside, never a verdict. If the picks against the two halves differ,
  they are near-ties (rule 5), recorded;
- its place among the nine at every held-out reading under the same gate (the values against all the panel's flies,
  the mean over T; 1 the lowest), beside E150's regret;
- the agreement between megamat's order (under the gate, per half) and each held-out reading's order (under the same
  gate), over the nine and over all 27 saved settings, by E150's rule (`_rho`, `pair_index`, `agreement_class`;
  AGREE_MEDIAN and AGREE_SHARE): the rho over the set between the settings' values against all the flies (megamat:
  against the half), with its median and its shares above and below 0 over joint draws. The draws are E150's: N_BOOT
  resamples of a panel's flies with replacement, read once (the reading of all the flies fixed, the resample's mean the
  reference, in all the flies' units; the generator seeded per panel as E150's `boot_values`), and, for the panels whose
  read-once check missed in E150 (its part_a_classes.json 'read_by_halves': validation2, the control mixtures, the APL16
  somata with APL on), every half of every split of their flies, each by its own reading (E150's `halves_values`).
  Megamat's side is resampled within the half (E150 resamples megamat's flies; here the half's flies with replacement,
  read once on the half's own reading, one draw per stage in the stages' order from one generator seeded as E150's for
  megamat).

Step 5, what a hold under a gate carries, as scored: for every class record that holds under a gate other than the
adopted one (disco's `classes`, read once on the whole panels), from the saved results tables only (a missing value is
recorded as missing, never computed by a new run; `Sources`):
- its strength parts at every stage and panel: the record as scored (its class table's classes.json: megamat's change
  and bar, each stage's and each held-out panel's change and spread, the kiwi mixtures beside);
- E139's price on the APL effect: the record's 'price_on_apl_effect' (E139's and E141's classes.json) or 'price' (E145's
  cells and E149's picks), else that of another class table's record of the same setting (E136's A1 has E139's);
- its response at low concentration where E98's extended input was read: E149's score_beside_extended.csv, then E141's,
  then E139's (E149's reading of it; E139's F at 1000 is the row 'F_inhadd1000 (E102)');
- its thresholds and scales after the holds: the mean over its read wirings of the experiment's reads tables (the last
  row per tag, each experiment's `reads_table`) at the megamat and APL16 panels;
- the share of APL's inhibition made at the PN boutons: the experiment's writeup_values.csv ('bouton_share_mean',
  megamat and APL16; the connectome's 0.105 beside);
- the bands: the experiment's score_apl16.csv (realism_flag per wiring, the response rates, their ratio, response rate
  rho with APL on), and results/apl_effect/by_variant.csv where it has the setting (it holds no experiment after E133).

Outputs (`score_steps_4_5(lock)`, `--part steps45`; disco's `results_dir()`): step4_picks.csv, step4_places.csv,
step4_agreement.csv, step5_carries.csv, steps45_classes.json and provenance_steps45.json. Every table has a `key`
column of ASCII row names. `--part identities` prints the identities on the real data and writes nothing.

Usage (from the repository root, with -m; needs E153's committed lock and disco's step 0):
    ./venv/bin/python -u -m experiments.E153_megamat_pick --part identities
    ./venv/bin/python -u -m experiments.E153_megamat_pick --part steps45
"""
from __future__ import annotations

import argparse
import json
import re
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E150_heldout_panels_calyx as E150
from experiments import E153_classes_with_sharing as G
from kcq import harness as H

B, P = G.B, G.P
SCRIPT = 'experiments/E153_megamat_pick.py'
FAMILY = G.FAMILY
GATES: Tuple[str, ...] = G.GATES
ADOPTED = G.ADOPTED
OTHER_GATES: Tuple[str, ...] = tuple(g for g in GATES if g != ADOPTED)
HALVES: Tuple[str, ...] = ('a', 'b')
STAGES: Tuple[str, ...] = G.STAGES
T_WIRINGS, WIRINGS = G.T_WIRINGS, G.WIRINGS
NINE_SET = P.NINE                                            # E150's 'inhadd1000'
SETS: Dict[str, Tuple[str, ...]] = {'nine': tuple(E150.SETS[NINE_SET]), 'all': tuple(E150.SETS['all'])}
NINE: Tuple[str, ...] = SETS['nine']
HOLDS_READINGS: Tuple[str, ...] = tuple(B.HOLDS_PANELS.values())       # validation2/k, cmix, apl16/on, apl16/off
BESIDE_READINGS: Tuple[str, ...] = tuple(B.BESIDE_PANELS.values())     # kmix: beside, never a verdict
HELDOUT_READINGS: Tuple[str, ...] = HOLDS_READINGS + BESIDE_READINGS
# a reading's key in the class tables ('validation2/k' -> 'validation2/validation2/on')
PANEL_KEY: Dict[str, str] = {r: k for k, r in B.PANEL_READINGS.items()}
# E150's agreement rule and draws (its lock's part_a.thresholds; checked against it by `check_lock`)
AGREE_MEDIAN, AGREE_SHARE = E150.AGREE_MEDIAN, E150.AGREE_SHARE
N_BOOT, BOOT_SEED = E150.N_BOOT, E150.BOOT_SEED
MEGAMAT_PANEL = 'megamat'                    # the generator's seed for megamat's draws, as E150's `boot_values`
DRAW_CHUNK = 200
# "found again"'s classes (a gate's); under a gate other than the adopted one written by disco's `wording`
FOUND, NOT_FOUND, UNDECIDED = 'found again', 'not found again', 'undecided (a held-out panel not read)'
NEAR_TIES = 'the picks against the two halves differ: near-ties (rule 5)'
OUTPUTS: Dict[str, str] = dict(picks='step4_picks.csv', places='step4_places.csv', agreement='step4_agreement.csv',
                               carries='step5_carries.csv', classes='steps45_classes.json',
                               provenance='provenance_steps45.json')
IDENTITY_TOL = G.IDENTITY_TOL                # 1e-9: the class tables' values recomputed by another code path
HELDOUT_TOL = 1e-12                          # the held-out values under strength against E150's errors.parquet
# the readings where the entry and the lock are silent, fixed here (steps45_classes.json 'choices')
CHOICES: Tuple[str, ...] = (
    "the nine: E150's set 'inhadd1000' (A1, E139's F, B and K, E141's D1.8, D5.8, N, G and S at pn_inhadd 1000); all "
    "saved settings: E150's 27 (E149's We24 and Xe21 have no megamat values on T and drop out of megamat's side)",
    "a tie for the lowest megamat stage error goes to the first of the nine in E150's order; the runner-up and the "
    "margin are given beside, as a description",
    "the pick's class under a gate: every class record whose megamat name is the pick (E136's, E139's and E141's A1, "
    "E139's and E141's K, ...), read by disco's `classes` with the adopted gate's values beside",
    "\"worse\" at a held-out panel: E152's part B's `_read_cmp` with no scored fallback (the comparison disco's "
    "`classify` reads there): the change from the family above the family's spread over its eight wirings; a panel "
    "where the pick or the family lacks a wiring leaves \"found again\" undecided",
    "outcome (f): the pick under strength with sharing is found again against both halves; if the two picks differ, "
    "they are near-ties (rule 5) and (f) is read for each",
    "the place among the nine: 1 the lowest, the settings with values on all four T wirings ranked; E150's regret "
    "((the pick's value - the nine's lowest) / (the family's - the nine's lowest)) beside",
    "the agreement's draws: E150's (N_BOOT resamples read once, the generator seeded per panel; by halves, each by its "
    "own reading, for the panels in E150's 'read_by_halves'); megamat's side resampled within the half (the half's "
    "flies with replacement, read once on the half's own reading), the pairs by E150's `pair_index`",
    "step 5's rows: every class record that holds under strength with sharing or under sharing alone as read once, "
    "one row per record and gate",
    "step 5's thresholds and scales: the mean over the record's read wirings of the experiment's reads (the last row "
    "per tag) at the megamat panel and at the APL16 panel; E145's A1 cell is E136's A1 (the same runs, E152's "
    "PANEL_NAME_OF), so its reads and its low-concentration row are E136's A1's, marked",
    "step 5's bands: the experiment's score_apl16.csv (the realism flags on the record's read wirings and on all "
    "eight); results/apl_effect/by_variant.csv has no row of E136 to E149, recorded as missing there",
)


# ---------------------------------------------------------------------------
# small helpers

def _key(*parts) -> str:
    return G._key(*parts)


def _mean_over(vals: Mapping[Tuple[str, str], float], names: Sequence[str],
               wirings: Sequence[str] = T_WIRINGS) -> pd.Series:
    """Each name's mean over `wirings` of a Values dict ((name, wiring) -> value); NaN unless all are there."""
    out = {}
    for n in names:
        x = [vals.get((n, w)) for w in wirings]
        out[n] = float(np.mean(x)) if all(v is not None and np.isfinite(v) for v in x) else np.nan
    return pd.Series(out, dtype=float)


def _values_of(errors: pd.DataFrame, names: Sequence[str], wirings: Sequence[str] = T_WIRINGS) -> np.ndarray:
    """Draws x names: each name's mean over `wirings` of its rows' errors (columns (name, wiring)); NaN unless all."""
    out = np.full((len(errors), len(names)), np.nan)
    cols = errors.columns
    for j, n in enumerate(names):
        cs = [(n, w) for w in wirings]
        if all(c in cols for c in cs):
            out[:, j] = errors[cs].to_numpy(dtype=float).mean(axis=1)
    return out


def pick_of(values: pd.Series, names: Sequence[str] = NINE) -> dict:
    """The lowest of `names` in `values` (the first in `names`' order on a tie), with the runner-up and the margin."""
    v = pd.Series({n: float(values.get(n, np.nan)) for n in names}, dtype=float)
    ok = v[np.isfinite(v.to_numpy())]
    if not len(ok):
        return dict(pick=None, value=np.nan, runner_up=None, runner_up_value=np.nan, margin=np.nan, n=0)
    order = sorted(ok.index, key=lambda n: (ok[n], list(names).index(n)))
    p = order[0]
    r = order[1] if len(order) > 1 else None
    return dict(pick=p, value=float(ok[p]), runner_up=r, runner_up_value=float(ok[r]) if r else np.nan,
                margin=float(ok[r] - ok[p]) if r else np.nan, n=int(len(ok)))


def place_of(values: pd.Series, name: str, names: Sequence[str] = NINE) -> dict:
    """A setting's place among `names` (1 the lowest; the settings with a value ranked), the lowest and the order."""
    v = pd.Series({n: float(values.get(n, np.nan)) for n in names}, dtype=float)
    ok = v[np.isfinite(v.to_numpy())]
    order = sorted(ok.index, key=lambda n: (ok[n], list(names).index(n)))
    place = order.index(name) + 1 if name in order else None
    return dict(place=place, n_ranked=int(len(order)), lowest=order[0] if order else None,
                lowest_value=float(ok[order[0]]) if order else np.nan, order=';'.join(order))


def check_lock(lock: Mapping, records: Optional[Sequence['B.ClassRecord']] = None) -> None:
    """The lock's gates, adopted gate, kiwi panel, improvement bar and records are this module's; E150's agreement
    thresholds and sets are E150's lock's (ValueError otherwise)."""
    probs = []
    if list(lock.get('gates') or []) != list(GATES):
        probs.append(f"gates {lock.get('gates')} != {list(GATES)}")
    if lock.get('adopted') != ADOPTED:
        probs.append(f"adopted {lock.get('adopted')} != {ADOPTED}")
    if lock.get('kiwi_beside') != G.KIWI_BESIDE:
        probs.append(f"kiwi_beside {lock.get('kiwi_beside')} != {G.KIWI_BESIDE}")
    th = lock.get('thresholds') or {}
    if 'improve_se' in th and float(th['improve_se']) != float(B._e136().IMPROVE_SE):
        probs.append(f"improve_se {th['improve_se']} != E136's {B._e136().IMPROVE_SE}")
    if 'megamat_pick' in (lock.get('definitions') or {}) and 'lowest among the nine' not in lock['definitions'][
            'megamat_pick']:
        probs.append("the lock's megamat_pick is not 'the lowest among the nine'")
    if records is not None and lock.get('records') is not None:
        lk = [r['key'] for r in lock['records']]
        if lk != [cr.key for cr in records]:
            probs.append(f'the records differ from the lock ({len(lk)} in the lock, {len(records)} here)')
    e150 = E150.LOCK_COPY
    if e150.exists():
        pa = json.loads(e150.read_text()).get('part_a') or {}
        t = pa.get('thresholds') or {}
        for k, v in (('agree_median', AGREE_MEDIAN), ('agree_share', AGREE_SHARE), ('n_boot', N_BOOT),
                     ('boot_seed', BOOT_SEED)):
            if k in t and float(t[k]) != float(v):
                probs.append(f"E150's {k} {t[k]} != {v}")
        for s, names in SETS.items():
            k = NINE_SET if s == 'nine' else s
            if k in (pa.get('sets') or {}) and list(pa['sets'][k]) != list(names):
                probs.append(f"E150's set {k} differs")
    if probs:
        raise ValueError('; '.join(probs))


# ---------------------------------------------------------------------------
# errors on weighted references (E152's `part_view` with a matrix of fly weights: one reference per row)

def draw_errors(t: 'P.Table', model_parts: Mapping[str, pd.DataFrame], W: np.ndarray, views: Sequence[str],
                chunk: int = DRAW_CHUNK) -> np.ndarray:
    """Draws x rows: each model row's error under the views' root mean square (a gate's error) against each row of
    `W` (draws x the table's flies: fly weights, e.g. a resample's counts over its size), on the whole panel in its own
    view (E152's `rows_errors` on the whole panel: `restrict` in 'own' mode, each part's root mean square over its
    entries of the row minus the weighted flies' mean, over the part's one-fly unit of all the flies; a view the root
    mean square of its parts, the gate the root mean square of its views). A row of `W` that is a half's weights gives
    `rows_errors` against that half exactly."""
    from kcq import population_fit as PF
    W = np.atleast_2d(np.asarray(W, dtype=float))
    nrows = len(next(iter(model_parts.values())))
    by_view = []
    for view in views:
        qs = [q for q in model_parts if q.startswith(f'{view}/') and q in t.fly_parts]
        sq = []
        for q in qs:
            F = P.restrict(t.fly_parts[q], q, t.odors, 'own')
            M = P.restrict(model_parts[q], q, t.odors, 'own').reindex(columns=F.columns)
            A = F.to_numpy(dtype=float)
            unit = PF._one_fly_unit(A)
            fin = np.isfinite(A)
            Mx = M.to_numpy(dtype=float)
            e = np.full((len(W), nrows), np.nan)
            for s in range(0, len(W), chunk):
                w = W[s:s + chunk]
                with np.errstate(invalid='ignore', divide='ignore'):
                    mu = (w @ np.where(fin, A, 0.0)) / (w @ fin.astype(float))
                D = Mx[None, :, :] - mu[:, None, :]
                ok = np.isfinite(D)
                with np.errstate(invalid='ignore', divide='ignore'):
                    rms = np.sqrt(np.where(ok, D ** 2, 0.0).sum(axis=2) / np.maximum(ok.sum(axis=2), 1))
                e[s:s + chunk] = np.where(ok.any(axis=2), rms, np.nan) / unit
            sq.append(e ** 2)
        if not sq:
            raise KeyError(f'no {view} parts in the table')
        by_view.append(np.mean(sq, axis=0))            # a view's squared error: the mean of its parts' squares
    return np.sqrt(np.mean(by_view, axis=0))


def _rows_of(t: 'P.Table', half: str, names: Optional[Sequence[str]] = None,
             wirings: Optional[Sequence[str]] = None) -> Dict[str, pd.DataFrame]:
    """A table's model parts on one reading's rows ('half' level == `half`), indexed (name, wiring)."""
    lv = t.rows.get_level_values
    sel = lv('half') == str(half)
    if names is not None:
        sel &= lv('name').isin(list(names))
    if wirings is not None:
        sel &= lv('wiring').isin(list(wirings))
    return {q: df[sel].set_axis(df[sel].index.droplevel('half'), axis=0) for q, df in t.model_parts.items()}


def boot_weights(n: int, draws: np.ndarray) -> np.ndarray:
    """Draws x n fly weights of resamples (E143's `boot_weights`: each drawn fly's count over the draw's size)."""
    from experiments import E143_megamat_fly_sampling as E143m
    return E143m.boot_weights(n, np.asarray(draws, dtype=int))


def half_draws(idx: Sequence[int], rng: np.random.Generator, n_boot: int = N_BOOT) -> np.ndarray:
    """n_boot resamples of a half's flies with replacement (E150's `draws_for` on the half), as indices of the stage's
    flies."""
    idx = np.asarray(list(idx), dtype=int)
    return idx[rng.integers(0, len(idx), size=(n_boot, len(idx)))]


def megamat_tables(stage: str) -> List['P.Table']:
    """A megamat stage's saved parts: E148's settings views and E149's picks (E152's part B's saved views)."""
    out = [P.megamat_table(stage)]
    t = G.e149_tables().get(stage)
    if t is not None:
        out.append(t)
    return out


def megamat_draw_values(gate: str, half: str, names: Sequence[str], n_boot: int = N_BOOT, seed: int = BOOT_SEED,
                        identity: bool = False, tables=None) -> np.ndarray:
    """Draws x names: megamat's stage error under a gate against resamples of half 'a' or 'b' of E136's split, each
    stage read once on the half's own reading (the half's rows), the resample's mean the reference, in all the flies'
    units; the stage error the root mean square over the four stages, then the mean over T. `identity` gives one row:
    the half itself (disco's `megamat_stage_error`). `tables` (stage -> [Table], default `megamat_tables`) and the
    split (`G._split`) are where the tests plant theirs."""
    rng = np.random.default_rng(seed + sum(ord(c) for c in MEGAMAT_PANEL))
    views = G.gate_views(gate)
    per = []
    for st in STAGES:
        idx = G._split(st)[half]
        lab = P.sub_name(idx)
        tabs = (tables or {}).get(st) if tables is not None else megamat_tables(st)
        d = np.asarray([list(idx)]) if identity else half_draws(idx, rng, n_boot)
        frames, seen = [], set()
        for t in tabs:
            mp = _rows_of(t, lab, None, T_WIRINGS)
            ix = next(iter(mp.values())).index
            keep = [i for i, k in enumerate(ix) if k not in seen]
            if not keep:
                continue
            mp = {q: df.iloc[keep] for q, df in mp.items()}
            W = boot_weights(len(t.flies), d)
            e = draw_errors(t, mp, W, views)
            frames.append(pd.DataFrame(e, columns=pd.MultiIndex.from_tuples(list(mp[next(iter(mp))].index))))
            seen.update(mp[next(iter(mp))].index)
        per.append(pd.concat(frames, axis=1))
    cols = per[0].columns
    for x in per[1:]:
        cols = cols.intersection(x.columns, sort=False)
    E = np.sqrt(np.mean([x[cols].to_numpy() ** 2 for x in per], axis=0))
    return _values_of(pd.DataFrame(E, columns=cols), names)


def read_by_halves() -> Tuple[str, ...]:
    """The held-out readings E150 read by halves (its part_a_classes.json 'read_by_halves', its read-once check's
    misses), as E152's readings."""
    p = H.results_dir('E150_heldout_panels_calyx') / 'part_a_classes.json'
    keys = set(json.loads(p.read_text()).get('read_by_halves') or [])
    return tuple(r for r in HELDOUT_READINGS if P.READINGS[r].key in keys)


def heldout_draw_values(gate: str, reading: str, names: Sequence[str], kind: str, n_boot: int = N_BOOT,
                        seed: int = BOOT_SEED, identity: bool = False) -> np.ndarray:
    """Draws x names: a held-out reading's values under a gate (the mean over T): 'resamples' (E150's: n_boot
    resamples of all the panel's flies, read once on all the flies' reading, the generator seeded per panel) or
    'halves' (every half of every split of its flies, E150's `key_subsets`, each by its own reading; disco's
    `gate_errors`). `identity`: one row, all the flies (disco's `gate_errors` on 'all')."""
    t = P.heldout_table(reading)
    key = P.READINGS[reading].key
    if kind == 'halves' and not identity:
        rows = []
        for h in E150.key_subsets(key, len(t.flies)):
            e = G.gate_errors(reading, P.reading_odors(reading), P.sub_name(h), gate)
            rows.append(G._setting_values_of(e, names).to_numpy(dtype=float))
        return np.vstack(rows)
    n = len(t.flies)
    if identity:
        d = np.arange(n)[None, :]
    else:
        pan = E150.panel_of(f'{key}|strength')          # E150's `boot_values`: one generator per panel
        d = np.random.default_rng(seed + sum(ord(c) for c in pan)).integers(0, n, size=(n_boot, n))
    mp = _rows_of(t, P.HALF_ALL, None, T_WIRINGS)
    e = draw_errors(t, mp, boot_weights(n, d), G.gate_views(gate))
    return _values_of(pd.DataFrame(e, columns=pd.MultiIndex.from_tuples(list(mp[next(iter(mp))].index))), names)


# ---------------------------------------------------------------------------
# step 4

def agreement(full_a: Sequence[float], full_b: Sequence[float], draws_a: Optional[np.ndarray],
              draws_b: Optional[np.ndarray], kinds: Tuple[str, str]) -> dict:
    """E150's agreement of two readings over a set (its `step2_agreement` row): the rho between their values against
    all the flies, the median and the shares above and below 0 over their joint draws (`pair_index`), and the class
    (`agreement_class`: "agree", "oppose" or "unrelated")."""
    pairs = E150.pair_index(None if draws_a is None else len(draws_a), None if draws_b is None else len(draws_b), kinds)
    fa, fb = np.asarray(full_a, dtype=float), np.asarray(full_b, dtype=float)
    rb = np.asarray([E150._rho(draws_a[i] if draws_a is not None else fa, draws_b[j] if draws_b is not None else fb)
                     for i, j in pairs], dtype=float)
    ok = np.isfinite(rb)
    rec = dict(rho=E150._rho(fa, fb), median=float(np.nanmedian(rb)) if ok.any() else np.nan,
               share_above=float(np.mean(rb[ok] > 0)) if ok.any() else np.nan,
               share_below=float(np.mean(rb[ok] < 0)) if ok.any() else np.nan, n_draws=int(len(rb)),
               n=int((np.isfinite(fa) & np.isfinite(fb)).sum()))
    rec['agreement'] = E150.agreement_class(rec)
    return rec


def found_again(values: 'B.Values', pick: str, readings: Sequence[str] = HOLDS_READINGS,
                wirings: Sequence[str] = T_WIRINGS) -> dict:
    """"Megamat's pick is found again" against one half: no held-out panel where the pick is worse than the unrefitted
    family by more than the family's spread (E152's part B's `_read_cmp` on the whole panel, no scored fallback: the
    comparison disco's `classify` reads at a held-out panel). Returns the class (FOUND, NOT_FOUND or UNDECIDED), the
    panels worse and missing, and per panel the comparison."""
    comps, worse, missing = {}, [], []
    for r in readings:
        vals = values.panels.get(r) or {}
        if B.has(vals, pick, wirings) and B.has(vals, FAMILY, wirings):
            c = B._read_cmp(vals, pick, FAMILY, {}, wirings, False)
        else:
            c = dict(complete=False)
        comps[r] = c
        if not c.get('complete'):
            missing.append(r)
        elif c.get('worse_than_spread'):
            worse.append(r)
    cls = NOT_FOUND if worse else (UNDECIDED if missing else FOUND)
    return dict(cls=cls, found=(False if worse else (None if missing else True)), worse=worse, missing=missing,
                comps=comps)


def _class_strings(rows: pd.DataFrame, pick: str, gate: str, mod=None) -> dict:
    mod = G if mod is None else mod
    x = rows[(rows['gate'] == gate) & (rows['name'] == pick)] if len(rows) else rows
    recs = [f"{t}_{a}" for t, a in zip(x['table'], x['arm'])] if len(x) else []
    cls = list(dict.fromkeys(x['cls'].astype(str))) if len(x) else []
    return dict(pick_records=';'.join(recs), pick_cls=';'.join(cls),
                pick_wording=';'.join(mod.wording(c, gate) for c in cls))


def step4(values: Mapping[str, 'B.Values'], classes_rows: pd.DataFrame,
          megamat: Optional[Mapping[Tuple[str, str], pd.Series]] = None, gates: Optional[Sequence[str]] = None,
          mod=None) -> Tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Megamat's pick under each gate against each half (`megamat`: (gate, half) -> values over the nine, default
    disco's `megamat_stage_error`), its class, "found again" and its places at every held-out reading under the same
    gate (`values`: gate -> disco's `values_under`). Returns (picks, places, per gate and half the record). `gates`
    (default GATES) and `mod` (the module whose `megamat_stage_error`, `GATE_NAMES` and `wording` are read, default
    E153's `G`) let a later experiment read its own gates through this function (E154's steps 2 and 5)."""
    mod = G if mod is None else mod
    picks, places, rec = [], [], {}
    for g in (GATES if gates is None else tuple(gates)):
        v = values[g]
        hv = {r: _mean_over(v.panels.get(r) or {}, list(NINE) + [FAMILY]) for r in HELDOUT_READINGS}
        per = {}
        for h in HALVES:
            mv = (megamat or {}).get((g, h))
            if mv is None:
                mv = mod.megamat_stage_error(g, h, list(NINE) + [FAMILY])
            pk = pick_of(mv, NINE)
            fa = found_again(v, pk['pick']) if pk['pick'] else dict(cls=UNDECIDED, found=None, worse=[], missing=[],
                                                                     comps={})
            per[h] = dict(pk, family_value=float(mv.get(FAMILY, np.nan)), found=fa)
            for r in HELDOUT_READINGS:
                c = fa['comps'].get(r)
                if c is None and pk['pick']:
                    vals = v.panels.get(r) or {}
                    c = B._read_cmp(vals, pk['pick'], FAMILY, {}, T_WIRINGS, False) if (
                        B.has(vals, pk['pick'], T_WIRINGS) and B.has(vals, FAMILY, T_WIRINGS)) else {}
                pl = place_of(hv[r], pk['pick'], NINE) if pk['pick'] else dict(place=None, n_ranked=0, lowest=None,
                                                                             lowest_value=np.nan, order='')
                fam = float(hv[r].get(FAMILY, np.nan))
                pv = float(hv[r].get(pk['pick'], np.nan)) if pk['pick'] else np.nan
                den = fam - pl['lowest_value']
                places.append(dict(key=_key('place', g, h, r), gate=g, half=h, pick=pk['pick'], reading=r,
                                   role='held out' if r in HOLDS_READINGS else 'beside', place=pl['place'],
                                   n_ranked=pl['n_ranked'], pick_value=pv, lowest_setting=pl['lowest'],
                                   lowest_value=pl['lowest_value'], family_value=fam,
                                   change=(c or {}).get('change'), se=(c or {}).get('se'),
                                   spread=(c or {}).get('spread'), bar=(c or {}).get('bar'),
                                   worse_than_spread=(c or {}).get('worse_than_spread'),
                                   regret=float((pv - pl['lowest_value']) / den) if np.isfinite(den) and den > 0
                                   else np.nan, order=pl['order']))
        differ = per['a']['pick'] != per['b']['pick']
        for h in HALVES:
            x = per[h]
            fa = x['found']
            picks.append(dict(key=_key('pick', g, h), gate=g, gate_name=mod.GATE_NAMES[g], half=h, pick=x['pick'],
                              pick_value=x['value'], family_value=x['family_value'],
                              pick_change=x['value'] - x['family_value'], runner_up=x['runner_up'],
                              runner_up_value=x['runner_up_value'], margin=x['margin'], n_ranked=x['n'],
                              **(_class_strings(classes_rows, x['pick'], g, mod) if x['pick'] else {}),
                              found_again=fa['found'], found_class=fa['cls'], found_wording=mod.wording(fa['cls'], g),
                              worse_panels=';'.join(fa['worse']), missing_panels=';'.join(fa['missing']),
                              picks_differ=differ,
                              near_ties=NEAR_TIES if differ else ''))
        rec[g] = dict(picks={h: per[h]['pick'] for h in HALVES}, found={h: per[h]['found']['found'] for h in HALVES},
                      found_class={h: per[h]['found']['cls'] for h in HALVES},
                      found_wording={h: mod.wording(per[h]['found']['cls'], g) for h in HALVES},
                      worse={h: per[h]['found']['worse'] for h in HALVES}, picks_differ=differ)
    return pd.DataFrame(picks), pd.DataFrame(places), rec


def step4_agreement(halves_readings: Sequence[str], n_boot: int = N_BOOT, gates: Sequence[str] = GATES,
                    log=None) -> pd.DataFrame:
    """The agreement of megamat's order under each gate (per half) with each held-out reading's order under the same
    gate, over the nine and over all 27, by E150's rule (`agreement`)."""
    names = list(SETS['all'])
    rows = []
    for g in gates:
        t0 = time.time()
        held = {}
        for r in HELDOUT_READINGS:
            kind = 'halves' if r in halves_readings else 'resamples'
            full = pd.Series(heldout_draw_values(g, r, names, kind, identity=True)[0], index=names)
            held[r] = (full, heldout_draw_values(g, r, names, kind, n_boot), kind)
        for h in HALVES:
            mfull = pd.Series(megamat_draw_values(g, h, names, identity=True)[0], index=names)
            mdraw = megamat_draw_values(g, h, names, n_boot)
            for sname, ns in SETS.items():
                j = [names.index(n) for n in ns]
                for r in HELDOUT_READINGS:
                    full, dr, kind = held[r]
                    a = agreement(mfull[list(ns)].to_numpy(), full[list(ns)].to_numpy(), mdraw[:, j], dr[:, j],
                                  ('resamples', kind))
                    rows.append(dict(key=_key('agree', g, h, sname, r), gate=g, gate_name=G.GATE_NAMES[g], half=h,
                                     set=sname, reading=r, role='held out' if r in HOLDS_READINGS else 'beside',
                                     draws_megamat='resamples of the half', draws_heldout=kind, **a,
                                     wording=G.wording(a['agreement'], g)))
        if log is not None:
            log(f'E153 step 4: agreement under {g}, {time.time() - t0:.0f} s')
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# step 5: what a hold under a gate carries, as scored

EXP_FOLDERS: Dict[str, Tuple[str, ...]] = {'E136': ('E136_stage_population_fit', 'measure_strength'),
                                           'E139': ('E139_normalization_ladder',), 'E141': ('E141_kckc_rise_forms',),
                                           'E145': ('E145_stage_fit_replication',), 'E149': ('E149_two_view_picks',)}
EXTENDED_ORDER: Tuple[str, ...] = ('E149', 'E141', 'E139')          # E149's reading of E98's extended input first
LOW_COLUMNS: Tuple[str, ...] = ('low_on', 'low_off', 'low_off_over_on', 'low_flies_on', 'low_flies_off',
                                'low_class_on', 'low_class_off')
SCALE_COLUMNS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                  'wKCKC_scale', 'thr_factor', 'apl_factor')
BAND_COLUMNS: Tuple[str, ...] = ('rate_on', 'rate_off', 'ratio', 'rate_rho_on', 'opk_on_tv', 'opk_off_tv')
MISSING = 'missing'


def setting_parts(name: str) -> Tuple[Optional[str], Optional[str]]:
    """A saved setting's experiment and its arm there: 'E136:A1' -> ('E136', 'A1'), 'E145_X' -> ('E145', 'X'),
    'E149_Fe86' -> ('E149', 'Fe86'), 'family' -> ('E136', 'family'); (None, None) otherwise."""
    if name == FAMILY:
        return 'E136', FAMILY
    m = re.fullmatch(r'(E13[69]|E141):(.+)', name)
    if m:
        return m.group(1), m.group(2)
    m = re.fullmatch(r'(E145|E149)_(.+)', name)
    if m:
        return m.group(1), m.group(2)
    return None, None


@dataclass
class Sources:
    """The saved results tables step 5 reads (`results` the shared directory's results/), loaded once each."""
    results: Path = field(default_factory=lambda: H.shared_dir() / 'results')
    _c: Dict[object, object] = field(default_factory=dict)

    def folder(self, exp: str) -> Path:
        return self.results / Path(*EXP_FOLDERS[exp])

    def rel(self, path: Path) -> str:
        try:
            return str(Path(path).relative_to(self.results.parent))
        except ValueError:
            return str(path)

    def _csv(self, path: Path) -> Optional[pd.DataFrame]:
        if path not in self._c:
            self._c[path] = pd.read_csv(path, low_memory=False) if path.exists() else None
        return self._c[path]

    def class_tables(self) -> Dict[str, dict]:
        if 'tables' not in self._c:
            out = {}
            for t, parts, _ in B.CLASS_TABLES:
                p = self.results / Path(*parts)
                if p.exists():
                    out[t] = json.loads(p.read_text())
            self._c['tables'] = out
        return self._c['tables']

    def class_path(self, table: str) -> str:
        return self.rel(self.results / Path(*dict((t, p) for t, p, _ in B.CLASS_TABLES)[table]))

    def reads(self, exp: str, arm: str) -> Tuple[Optional[pd.DataFrame], str]:
        """An arm's reads rows (the experiment's reads_*.csv, the last row per tag), and the files' label."""
        d = self.folder(exp) / arm if exp == 'E145' else self.folder(exp)
        fs = sorted(d.glob('reads_*.csv')) if d.is_dir() else []
        if not fs:
            return None, f'{MISSING}: no {self.rel(d)}/reads_*.csv'
        key = ('reads', str(d))
        if key not in self._c:
            self._c[key] = pd.concat([pd.read_csv(f, low_memory=False) for f in fs], ignore_index=True,
                                     sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)
        x = self._c[key]
        col = {'E136': 'arm', 'E139': 'variant', 'E141': 'variant', 'E145': 'arm', 'E149': 'pick'}[exp]
        a = 'A1' if exp == 'E145' else arm               # an E145 cell's own reads hold its arm 'A1'
        if col not in x.columns:
            return None, f'{MISSING}: no {col} in {self.rel(d)}/reads_*.csv'
        return x[x[col].astype(str) == a], f'{self.rel(d)}/reads_*.csv'

    def writeup(self, exp: str) -> Tuple[Optional[pd.DataFrame], str]:
        p = self.folder(exp) / 'writeup_values.csv'
        return self._csv(p), self.rel(p)

    def score_apl16(self, exp: str) -> Tuple[Optional[pd.DataFrame], str]:
        p = self.folder(exp) / 'score_apl16.csv'
        return self._csv(p), self.rel(p)

    def extended(self, exp: str) -> Tuple[Optional[pd.DataFrame], str]:
        p = self.folder(exp) / 'score_beside_extended.csv'
        return self._csv(p), self.rel(p)

    def by_variant(self) -> Tuple[Optional[pd.DataFrame], str]:
        p = self.results / 'apl_effect' / 'by_variant.csv'
        return self._csv(p), self.rel(p)


def _record_raw(src: Sources, table: str, arm: str) -> dict:
    kind = dict((t, k) for t, _, k in B.CLASS_TABLES)[table]
    return dict(((src.class_tables().get(table) or {}).get(kind) or {}).get(arm) or {})


def _as_scored_parts(cr: 'B.ClassRecord', src: Sources) -> dict:
    """The record's strength parts as scored (its class table)."""
    rec = cr.rec
    out = {}
    m = rec.get('megamat') or {}
    out['scored_megamat_change'] = m.get('change')
    out['scored_megamat_bar'] = float(B._e136().IMPROVE_SE * float(m['se'])) if m.get('se') is not None else None
    for st in STAGES:
        c = (rec.get('stages') or {}).get(st) or {}
        out[f'scored_{st}_change'], out[f'scored_{st}_spread'] = c.get('change'), c.get('spread')
    for k, r in B.PANEL_READINGS.items():
        c = ((rec.get('panels') or {}).get(k) or (rec.get('panels_beside') or {}).get(k)) or {}
        nm = P.safe(r)
        out[f'scored_{nm}_change'], out[f'scored_{nm}_spread'] = c.get('change'), c.get('spread')
    out['scored_source'] = src.class_path(cr.table) if 'megamat' in rec else f'{MISSING}: no megamat in the record'
    return out


def _price(cr: 'B.ClassRecord', src: Sources) -> dict:
    """E139's price on the APL effect as scored: the record's own, else another class table's record of the setting."""
    cands = [(cr.table, cr.arm)]
    for t in ('E139', 'E141'):
        for arm in ((src.class_tables().get(t) or {}).get('classes') or {}):
            if B.setting_of(t, arm) == cr.panel_name and (t, arm) not in cands:
                cands.append((t, arm))
    for t, arm in cands:
        raw = _record_raw(src, t, arm)
        p = raw.get('price_on_apl_effect') or raw.get('price')
        if isinstance(p, dict) and p.get('complete'):
            return dict(price_value=p.get('price_value'), price=p.get('price'), price_8=p.get('price_8'),
                        price_threshold=p.get('threshold'),
                        price_source=f'{src.class_path(t)} ({t} {arm})' + ('' if (t, arm) == cands[0] else
                                                                            ', the same setting'))
    return dict(price_value=None, price=None, price_8=None, price_threshold=None,
                price_source=f'{MISSING}: no price in {", ".join(f"{t} {a}" for t, a in cands)}')


def _variant_names(name: str) -> Tuple[str, ...]:
    """A setting's rows in the score_beside_extended tables (E139's F at 1000 is E102's row)."""
    nm = B.PANEL_NAME_OF.get(name, name)
    exp, arm = setting_parts(nm)
    if exp is None:
        return ()
    return (arm, f'{arm} (E102)') if exp == 'E139' else (arm,)


def _low(cr: 'B.ClassRecord', src: Sources) -> dict:
    out = {c: None for c in LOW_COLUMNS}
    exp, _ = setting_parts(cr.name)
    if exp == 'E145' and cr.name not in B.PANEL_NAME_OF:
        out['low_source'] = f"{MISSING}: E145's cells were not read on E98's extended input"
        return out
    want = _variant_names(cr.name)
    for e in EXTENDED_ORDER:
        x, lab = src.extended(e)
        if x is None or 'variant' not in x.columns:
            continue
        hit = x[x['variant'].astype(str).isin(want)]
        if len(hit):
            r = hit.iloc[0]
            out.update({c: (r[c] if c in r.index and pd.notna(r[c]) else None) for c in LOW_COLUMNS})
            note = '' if cr.name not in B.PANEL_NAME_OF else f', {B.PANEL_NAME_OF[cr.name]} (the same runs)'
            out['low_source'] = f"{lab} ({r['variant']}, {r.get('source', '')}{note})"
            return out
    out['low_source'] = f"{MISSING}: {', '.join(want) or cr.name} not in the score_beside_extended tables"
    return out


def _scales(cr: 'B.ClassRecord', src: Sources) -> dict:
    out = {}
    nm = cr.name
    exp, arm = setting_parts(nm)
    note = ''
    if exp == 'E145' and nm in B.PANEL_NAME_OF:          # E145's A1 cell is E136's A1 (the same runs)
        exp, arm = setting_parts(B.PANEL_NAME_OF[nm])
        note = f', {B.PANEL_NAME_OF[nm]} (the same runs)'
    x, lab = src.reads(exp, arm) if exp else (None, f'{MISSING}: no experiment for {nm}')
    for panel in ('megamat', 'apl16'):
        y = x[(x['panel'].astype(str) == panel) & x['wiring'].astype(str).isin(list(cr.wirings))] \
            if x is not None and len(x) else None
        n = 0 if y is None else int(y['wiring'].nunique())
        for c in SCALE_COLUMNS:
            out[f'{panel}_{c}'] = float(pd.to_numeric(y[c], errors='coerce').mean()) \
                if (y is not None and n and c in y.columns) else None
        out[f'{panel}_n_wirings'] = n
        bc = [c for c in ('at_bound_thr', 'at_bound_apl') if y is not None and c in y.columns]
        if y is not None and n and bc:
            out[f'{panel}_at_bound'] = bool(y[bc].astype(str).isin(['True', '1', '1.0']).to_numpy().any())
        else:
            out[f'{panel}_at_bound'] = None
    out['scales_source'] = (lab + note) if (x is not None and len(x)) else (
        lab if x is None else f'{MISSING}: no rows of {arm} in {lab}')
    return out


def _bouton_share(cr: 'B.ClassRecord', src: Sources) -> dict:
    exp, arm = setting_parts(cr.name)
    x, lab = src.writeup(exp) if exp else (None, f'{MISSING}: no experiment')
    out = {'bouton_share_megamat': None, 'bouton_share_apl16': None, 'bouton_share_connectome': None}
    if x is None:
        out['bouton_share_source'] = f'{MISSING}: {lab}' if exp else lab
        return out
    s = x[x['statistic'].astype(str).isin(['bouton_share_mean', 'bouton_share'])]
    for panel in ('megamat', 'apl16'):
        r = s[(s['arm'].astype(str) == arm) & (s['panel'].astype(str) == panel) &
              (s['statistic'].astype(str) == 'bouton_share_mean')]
        out[f'bouton_share_{panel}'] = float(r['value'].iloc[0]) if len(r) else None
    c = s[(s['arm'].astype(str) == 'connectome') & (s['statistic'].astype(str) == 'bouton_share')]
    out['bouton_share_connectome'] = float(c['value'].iloc[0]) if len(c) else None
    out['bouton_share_source'] = lab if out['bouton_share_megamat'] is not None else \
        f'{MISSING}: no bouton_share_mean of {arm} in {lab}'
    return out


def _bands(cr: 'B.ClassRecord', src: Sources) -> dict:
    exp, arm = setting_parts(cr.name)
    out = {f'band_{c}': None for c in BAND_COLUMNS}
    out.update(band_flagged_read=None, band_flagged_8=None, band_flags='', band_reasons='')
    x, lab = src.score_apl16(exp) if exp else (None, f'{MISSING}: no experiment')
    a = cr.name if exp in ('E145', 'E149') else arm
    y = x[x['arm'].astype(str) == a] if x is not None and 'arm' in x.columns else None
    if y is not None and len(y):
        y = y.drop_duplicates('wiring', keep='last')
        yr = y[y['wiring'].astype(str).isin(list(cr.wirings))]
        for c in BAND_COLUMNS:
            out[f'band_{c}'] = float(pd.to_numeric(yr[c], errors='coerce').mean()) if c in yr.columns and len(yr) \
                else None
        fl = y['realism_flag'].fillna('').astype(str) if 'realism_flag' in y.columns else pd.Series('', index=y.index)
        fl = fl.where(fl.str.lower() != 'nan', '')
        out['band_flagged_read'] = int((fl[y['wiring'].astype(str).isin(list(cr.wirings))] != '').sum())
        out['band_flagged_8'] = int((fl != '').sum())
        out['band_flags'] = '; '.join(sorted(set(f for f in fl if f)))
        out['bands_source'] = lab
    else:
        out['bands_source'] = f'{MISSING}: no {a} in {lab}'
    out['band_reasons'] = '; '.join(str(r) for r in (cr.rec.get('reasons') or []) if 'band' in str(r) or
                                    'response rate' in str(r))
    bv, blab = src.by_variant()
    hit = bv[bv['exp'].astype(str) == cr.table] if bv is not None and 'exp' in bv.columns else None
    out['by_variant_source'] = blab if hit is not None and len(hit) else f'{MISSING}: no {cr.table} rows in {blab}'
    return out


def carries_row(cr: 'B.ClassRecord', gate: str, cls: str, src: Sources, mod=None) -> dict:
    """Step 5's row for one record that holds under a gate: what it carries, as scored (every part from `Sources`;
    a value not in the saved tables is None and its *_source says 'missing: ...'). `mod`: the module whose
    `GATE_NAMES` and `wording` name the gate (default E153's `G`)."""
    mod = G if mod is None else mod
    row = dict(key=_key('carries', gate, cr.key), gate=gate, gate_name=mod.GATE_NAMES[gate], record=cr.key,
               table=cr.table, arm=cr.arm, name=cr.name, panel_name=cr.panel_name, wirings=';'.join(cr.wirings),
               half=cr.half, cls_scored=cr.cls_scored, cls=cls, wording=mod.wording(cls, gate))
    for f in (_as_scored_parts, _price, _low, _scales, _bouton_share, _bands):
        row.update(f(cr, src))
    return row


def step5(classes_rows: pd.DataFrame, records: Sequence['B.ClassRecord'], src: Optional[Sources] = None,
          gates: Sequence[str] = OTHER_GATES, mod=None) -> pd.DataFrame:
    """Every record that holds under a gate other than the adopted one (`classes_rows`: disco's `classes` rows with a
    'gate' column), what it carries as scored (`mod` as `carries_row`'s)."""
    src = Sources() if src is None else src
    by = {cr.key: cr for cr in records}
    rows = []
    for r in classes_rows.to_dict('records'):
        if r['gate'] not in gates or r['cls'] != 'holds':
            continue
        cr = by.get(f"{r['table']}_{r['arm']}")
        if cr is not None:
            rows.append(carries_row(cr, r['gate'], r['cls'], src, mod))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# the score

def gate_classes(values: Mapping[str, 'B.Values'], records: Sequence['B.ClassRecord'],
                 no_class: Sequence[str] = ()) -> pd.DataFrame:
    """Every record under every gate of GATES (disco's `classes`, the adopted gate's values beside, as disco's
    `step1_classes`; a record whose identity failed gets no class)."""
    out = []
    for g in GATES:
        df = G.classes(g, values[g], strength_values=values[ADOPTED], records=records)
        df.loc[df['table'].astype(str).str.cat(df['arm'].astype(str), sep='_').isin(list(no_class)), 'cls'] = \
            'no class (identity failed)'
        df['wording'] = [G.wording(c, g) for c in df['cls']]
        out.append(df)
    return pd.concat(out, ignore_index=True, sort=False)


def outcome_f(rec: Mapping[str, dict], gate: str = 'strength_sharing') -> Tuple[List[str], str]:
    """(f): megamat's pick under strength with sharing is found again against both halves; ([letters], a reading)."""
    r = rec[gate]
    found = [r['found'][h] for h in HALVES]
    picks = r['picks']
    tie = (f" The picks differ ({picks['a']} against half a, {picks['b']} against half b): near-ties (rule 5)."
           if r['picks_differ'] else f" The pick is {picks['a']} against both halves.")
    words = '; '.join(f"against half {h}: {r['found_wording'][h]}" +
                      (f" (worse at {', '.join(r['worse'][h])})" if r['worse'][h] else '') for h in HALVES)
    if all(f is True for f in found):
        return ['f'], f'(f) holds: {words}.' + tie
    if any(f is False for f in found):
        return [], f'(f) does not hold: {words}.' + tie
    return [], f'(f) undecided (a held-out panel not read): {words}.' + tie


def _write_json(path: Path, obj) -> Path:
    G._write_json(path, obj)
    return path


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


def score_steps_4_5(lock: Mapping, n_boot: int = N_BOOT, log=print) -> dict:
    """Steps 4 and 5 on the saved values (no simulation): the tables (OUTPUTS) to disco's `results_dir()`. Refuses
    before disco's step 0 (`require_step0`). Returns 'outcomes' (['f'] when (f) holds, else []), 'outcome_f', 'classes'
    (per gate the picks, "found again" and the holds step 5 reads) and the tables' paths."""
    s0 = G.require_step0()
    t0 = time.time()
    commits = H.code_commits()
    records = G.class_records()
    check_lock(lock, records)
    no_class = list(s0.get('no_class_records') or [])
    values = {g: G.values_under(g) for g in GATES}
    log(f'E153 steps 4-5: values under {len(GATES)} gates, {time.time() - t0:.0f} s')
    cl = gate_classes(values, records, no_class)
    step1_check = None
    p1 = G.results_dir() / 'step1_classes.csv'
    if p1.exists():
        s1 = pd.read_csv(p1)
        s1 = s1[s1['gate'].isin(list(GATES))].set_index('key')['cls'].astype(str)
        mine = cl.set_index('key')['cls'].astype(str)
        j = mine.index.intersection(s1.index)
        step1_check = dict(rows=int(len(j)), same=int((mine.loc[j] == s1.loc[j]).sum()),
                           differ=mine.loc[j][mine.loc[j] != s1.loc[j]].index.tolist())
    picks, places, rec = step4(values, cl)
    log(f'E153 steps 4-5: picks and places, {time.time() - t0:.0f} s')
    agree = step4_agreement(read_by_halves(), n_boot, log=log)
    carries = step5(cl, records)
    letters, text = outcome_f(rec)
    out = G.results_dir()
    paths = {}
    for k, df in (('picks', picks), ('places', places), ('agreement', agree), ('carries', carries)):
        paths[k] = str(G._write_csv(df, OUTPUTS[k]))
    holds = {g: cl[(cl['gate'] == g) & (cl['cls'] == 'holds')]['key'].tolist() for g in OTHER_GATES}
    classes = {g: dict(rec[g], gate_name=G.GATE_NAMES[g]) for g in GATES}
    for g in OTHER_GATES:
        classes[g]['holds_carried'] = holds[g]
    res = dict(part='steps45', outcomes=letters, outcome_f=text, classes=classes,
               agreement={f'{r.gate}|{r.half}|{r.set}|{r.reading}': r.agreement for r in agree.itertuples()},
               step1_check=step1_check, no_class_records=no_class, read_by_halves=list(read_by_halves()),
               n_boot=int(n_boot), choices=list(CHOICES), tables=paths, time=G._now(), host=G._host(),
               lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1))
    paths['classes'] = str(_write_json(out / OUTPUTS['classes'], _jsonable(res)))
    _write_json(out / OUTPUTS['provenance'], dict(part='steps45', script=SCRIPT, **commits, host=G._host(),
                                                  time=G._now(), lock_sha256=lock.get('sha256'),
                                                  step0_time=s0.get('time'), n_boot=int(n_boot)))
    paths['provenance'] = str(out / OUTPUTS['provenance'])
    return _jsonable(dict(outcomes=letters, outcome_f=text, classes=classes, tables=paths))


# ---------------------------------------------------------------------------
# the identities (printed, nothing written)

def identities(log=print) -> dict:
    """On the real data, nothing written: (1) megamat's stage error under the adopted gate against half b for the
    nine equals E136's, E139's and E141's records (the arm's and the family's megamat values as scored); (2) against
    each half, every class record read on T (E145's F cell and E149's picks of it against half a) equals its record's
    arm and family values (no saved value has the nine against half a); (3) the held-out values under strength equal
    E150's views/errors.parquet ('all' and every half, every setting, T wirings); (4) A1's megamat change under strength
    with sharing reproduces E136's beside.two_view (-0.0536); (5) this module's weighted references at a half's or all
    the flies' weights give disco's values exactly, under every gate; (6) the held-out resamples under strength against
    E150's `resampled_values` (the first draws); (7) step 5's sources for every class record (as scored; which columns
    each finds and which it records as missing), no class under any gate read."""
    out = {}
    nine = list(NINE) + [FAMILY]
    mb = G.megamat_stage_error(ADOPTED, 'b', nine)
    d = []
    for cr in G.class_records():
        if cr.table in ('E136', 'E139', 'E141') and cr.name in NINE and 'megamat' in cr.rec:
            d += [abs(mb[cr.name] - cr.rec['megamat']['arm']), abs(mb[FAMILY] - cr.rec['megamat']['ref'])]
    out['megamat_half_b_vs_records'] = dict(n=len(d), max_abs_diff=float(max(d)))
    d, nm = [], []
    for h in HALVES:
        mh = G.megamat_stage_error(ADOPTED, h)
        for cr in G.class_records():
            m = cr.rec.get('megamat') or {}
            if cr.half != h or tuple(cr.wirings) != tuple(T_WIRINGS) or not m.get('complete'):
                continue
            if cr.name in mh.index and np.isfinite(mh[cr.name]):
                d += [abs(mh[cr.name] - m['arm']), abs(mh[FAMILY] - m['ref'])]
                nm.append(f'{cr.key}@{h}')
    out['megamat_records_on_t_both_halves'] = dict(n=len(d), records=nm, max_abs_diff=float(max(d)))
    err = E150.errors_table()
    d, n_rows = [], 0
    for r in HELDOUT_READINGS:
        key = P.READINGS[r].key
        src = err[err['key'].astype(str) == key]
        for half in sorted(set(src['reading'].astype(str))):
            e = G.gate_errors(r, P.reading_odors(r), half, ADOPTED)
            x = src[src['reading'].astype(str) == half].set_index(['name', 'wiring'])['strength']
            x.index = pd.MultiIndex.from_arrays([x.index.get_level_values(0).astype(str),
                                                 x.index.get_level_values(1).astype(str)])
            j = e.index.intersection(x.index)
            n_rows += len(j)
            d.append(float(np.max(np.abs(e.loc[j].to_numpy() - x.loc[j].to_numpy()))) if len(j) else 0.0)
    vs = G.values_under(ADOPTED)
    dv = []
    for r in HOLDS_READINGS:
        x = err[(err['key'].astype(str) == P.READINGS[r].key) & (err['reading'].astype(str) == 'all')]
        for t in x.itertuples():
            v = vs.panels[r].get((str(t.name), str(t.wiring)))
            if v is not None:
                dv.append(abs(v - t.strength))
    out['heldout_vs_e150'] = dict(rows=n_rows, max_abs_diff=float(max(d)), values_under_rows=len(dv),
                                  values_under_max_abs_diff=float(max(dv)), tol=HELDOUT_TOL,
                                  passed=bool(max(d) <= HELDOUT_TOL and max(dv) <= HELDOUT_TOL))
    ms = G.megamat_stage_error('strength_sharing', 'b', ['E136:A1', FAMILY])
    cl = json.loads((H.results_dir('E136_stage_population_fit') / 'measure_strength' / 'classes.json').read_text())
    ref = float(cl['beside']['two_view']['A1']['change'])
    out['a1_two_view'] = dict(here=float(ms['E136:A1'] - ms[FAMILY]), e136=ref,
                              abs_diff=float(abs(ms['E136:A1'] - ms[FAMILY] - ref)))
    d = []
    names = list(dict.fromkeys(list(SETS['all']) + [FAMILY]))
    for g in GATES:
        for h in HALVES:
            a = megamat_draw_values(g, h, names, identity=True)[0]
            b = G.megamat_stage_error(g, h, names).reindex(names).to_numpy(dtype=float)
            ok = np.isfinite(a) | np.isfinite(b)
            d.append(float(np.nanmax(np.abs(a[ok] - b[ok]))))
        for r in HELDOUT_READINGS:
            a = heldout_draw_values(g, r, names, 'resamples', identity=True)[0]
            b = G._setting_values_of(G.gate_errors(r, P.reading_odors(r), 'all', g), names).to_numpy(dtype=float)
            d.append(float(np.nanmax(np.abs(a - b))))
    out['weighted_references_vs_disco'] = dict(n=len(d), max_abs_diff=float(max(d)))
    try:
        parts = pd.read_parquet(E150.views_dir() / 'parts.parquet')
        d = []
        for r in ('apl16/off', 'kmix'):
            key = P.READINGS[r].key
            pan = E150.panel_of(f'{key}|strength')
            dr = E150.draws_for(len(E150.panel_flies(key)), np.random.default_rng(BOOT_SEED + sum(ord(c) for c in pan)))
            e150 = E150.resampled_values(key, 'strength', parts, list(SETS['all']), dr[:20])
            here = heldout_draw_values(ADOPTED, r, list(SETS['all']), 'resamples')[:20]
            d.append(float(np.nanmax(np.abs(e150 - here))))
        out['heldout_resamples_vs_e150'] = dict(readings=['apl16/off', 'kmix'], draws=20, max_abs_diff=float(max(d)))
    except Exception as e:          # a check beside; recorded
        out['heldout_resamples_vs_e150'] = f'not read: {type(e).__name__}: {e}'
    src = Sources()
    groups = {'scored_source': 'strength parts as scored', 'price_source': "E139's price",
              'low_source': 'low concentration', 'scales_source': 'thresholds and scales',
              'bouton_share_source': 'bouton share', 'bands_source': 'bands', 'by_variant_source': 'by_variant.csv'}
    found: Dict[str, Dict[str, List[str]]] = {g: {} for g in groups.values()}
    for cr in G.class_records():
        row = carries_row(cr, ADOPTED, cr.cls_scored, src)
        for col, g in groups.items():
            v = str(row.get(col))
            lab = 'missing' if v.startswith(MISSING) else re.sub(r' \(.*', '', v)
            found[g].setdefault(lab, []).append(cr.key)
    out['step5_sources'] = {g: {k: len(v) if k != 'missing' else v for k, v in d.items()} for g, d in found.items()}
    for k, tol in (('megamat_half_b_vs_records', IDENTITY_TOL), ('megamat_records_on_t_both_halves', IDENTITY_TOL),
                   ('weighted_references_vs_disco', HELDOUT_TOL)):
        out[k]['passed'] = bool(out[k]['max_abs_diff'] <= tol)
    out['a1_two_view']['passed'] = bool(out['a1_two_view']['abs_diff'] <= IDENTITY_TOL)
    log(json.dumps(out, indent=1, default=str))
    return out


PARTS: Tuple[str, ...] = ('steps45', 'identities')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--n-boot', type=int, default=N_BOOT, help='resamples per panel (default E150 N_BOOT)')
    a = ap.parse_args(argv)
    if a.part == 'identities':
        identities()
        return
    lock = G.require_lock()
    G.require_step0()
    print(json.dumps(score_steps_4_5(lock, a.n_boot), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

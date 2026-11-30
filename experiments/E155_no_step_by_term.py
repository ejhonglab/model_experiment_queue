#!/usr/bin/env python3
"""E155, the saved settings against the no-step yardstick on the pattern of sharing and on strength by odor, at every
megamat stage and at the held-out somata (experiment_priorities.md, E155; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-29 18:23; moved in by viki under the idle-host rule 2026-11-29 18:47;
disco's parts claimed 2026-11-29 18:49: the lock, the stub, steps 0, 1 and 2 with the released panels' choice, the
score and the write-up; hal's: step 3, experiments/E155_model_flies_paired.py; viki's: steps 4 and 5,
experiments/E155_own_change.py). No simulation, no lane, no fit, no gate adopted: strength by odor alone chooses and
gates, and the classes as scored stand. A class on the pattern of sharing (a view that does not gate) is written as a
description, never as a class of record (`wording`).

The interface for hal's and viki's parts (every name below is in this module):
- The steps (STEPS, `step(name)`): per step its upstream source ('orn/<panel>' for E134's locked ORN populations, or
  an E152 reading for a recorded stage), its downstream reading (E152's: E148's saved megamat views, E150's at the
  held-out somata), its odors (`step_odors`) and whether it goes beside. At megamat: the ORNs to the PN dendrites;
  each later stage from the stage before (all 17 odors) and from the ORNs (the 15 every ORN fly holds); at the held-out
  somata from their ORNs (validation2's six, the control and kiwi mixtures); beside, validation2's sets i and j and
  the APL16 somata with APL on and off (from megamat's ORN flies, on megamat's 12 odors).
- The flies' parts: `flies_parts(source, odors)` -> per part, flies x entries (each fly's own part on `odors`; the
  ORN flies from E134's locked populations through kcq.population_fit's `population_views`, a recorded stage from
  E152's tables restricted as E152's `restrict` does, strength as multiples of each fly's mean over `odors`).
- The downstream reference of a step: `reference(step_name)` -> Ref (per part the flies' parts, their mean and the
  one-fly unit as scored on the step's odors; `with_weights(W)` the means of resampled sets of them).
- The yardstick by term: `yardstick_views(step_name, up_weights=None)` (the upstream flies' mean parts, or a
  resampled set's) and `terms(views, ref, means=None)` -> one row per prediction of the split by term (E154's
  `split_terms`): 'strength' (the view, whole) and its parts, per sharing part '<part>:level' (signed), ':spread',
  ':order', ':pattern', ':error', and at the reading 'level', 'pattern', 'sharing' (the root mean square over the two
  sharing parts). `yardstick(step_name)` -> its terms read once.
- A setting's value: `setting_parts(step_name, name, wirings=T_WIRINGS)` (each wiring's parts on the step's odors,
  as-scored rows of the reading against all the flies) and `setting_views(step_name, name)` (their mean over the
  wirings: the mean view over T at the averaged input); `setting_terms(step_name, name)`.
- The paired resamples: `paired_weights(step_name, n_boot=N_BOOT)` -> (W_down, W_up) (resamples x flies weights;
  the downstream flies E143's draws where E143 drew them, the upstream flies seeded draws, PAIRED_RULE) and
  `resampled_terms(views, step_name, W_down)` (each fixed prediction's terms against the resampled downstream mean,
  units as scored); the yardstick through the resamples under a mode (RESAMPLE_MODES: 'paired', the entry's option A,
  the upstream flies resampled; 'fixed', option B, the yardstick at the upstream flies' full mean), with
  `yardstick_rows(step_name, mode, n_boot)`, `interval_rows` (both stages resampled, step 1's interval),
  `control_rows` (the upstream full mean as a fixed model: it ties exactly under 'fixed', and its share is the
  control under 'paired') and `setting_class(setting_rows, step_name, mode, term)`; `nearer_share(setting_rows, yardstick_rows, term)` and `further_share(...)` (strict, ties in neither);
  `classify(share_below, share_above)` -> 'nearer than no step', 'further than no step' or 'level with no step';
  `wording(cls, term)`.
- The split of a part against any prediction: `split_against(prediction, mean, unit)` (E154's `split_terms`).
- A model fly against its own ORN fly (hal): `upstream_fly_views(step_name)` -> per upstream fly its own parts on the
  step's odors, `fly_terms(model_views, orn_fly_views, step_name)` -> the two rows of terms against the downstream
  flies' mean.
- A model's own change put onto the recorded stage before (viki): `own_change_views(step_name, up_views,
  down_views, up_weights=None)` (per entry the upstream flies' mean plus the model's downstream mean view minus its
  upstream mean view) and `own_change_terms(step_name, name)` from E148's saved views of both stages;
  `megamat_names()` (E143's 23 and E135's nine arms as E148 saved them).
- The released panels' choice: `released_choice(values)` on strength (the family and the settings at pn_inhadd 1000
  that keep a class).
- Folders: `results_dir()` (<shared>/results/E155_no_step_by_term/), `local_dir(part='')`; `require_lock()`.
- The score's calls: hal's `experiments/E155_model_flies_paired.py` `score_step_3(lock) -> dict` (outcome (f)) and
  viki's `experiments/E155_own_change.py` `score_steps_4_5(lock) -> dict` (outcomes (e), (h)), each with 'outcomes'
  and its tables; `--part score` records why where a module is missing.

Design (the entry's): step 0 (`--part step0`: the identities and the prediction); step 1 (`--part step1`: the
yardsticks by term, the flies alone); step 2 (`--part step2`: the saved settings against the yardsticks, with the
released panels' choice beside); step 3 (hal's); steps 4 and 5 (viki's); the score (`--part score`); the write-up
tables (analyses/E155_writeup_tables.py, a `key` column of ASCII row names everywhere).

Holds (CLAUDE.md, the entry): nothing run, fitted, searched or weighted; no gate adopted, no setting chosen; Tom's
word of 2026-11-29 18:40 used for nothing (the released panels' choice is a description); the mixtures held out;
nothing chosen from E138's readings of validation2; Pratyush's hemibrain only; Remy's processed data without the bouton
fly 2022-10-21 fly02 and her older megamat flies; Yang's processed products only.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E155_no_step_by_term --part lock     # then commit experiments/E155_lock.json
    ./venv/bin/python -u -m experiments.E155_no_step_by_term --part step0
    ./venv/bin/python -u -m experiments.E155_no_step_by_term --part step1
    ./venv/bin/python -u -m experiments.E155_no_step_by_term --part step2
    ./venv/bin/python -u -m experiments.E155_no_step_by_term --part score
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E152_odor_sampling as P
from experiments import E154_sharing_level_pattern as S4
from kcq import harness as H

EXPERIMENT = 'E155_no_step_by_term'
SCRIPT = 'experiments/E155_no_step_by_term.py'
STEP3_MODULE = 'experiments/E155_model_flies_paired.py'
STEPS45_MODULE = 'experiments/E155_own_change.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E155_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 18:23'
S_WIRINGS, T_WIRINGS, WIRINGS = P.S_WIRINGS, P.T_WIRINGS, P.WIRINGS
STAGES: Tuple[str, ...] = P.MEGAMAT_STAGES
FAMILY = 'family'
SHARING_PARTS: Tuple[str, ...] = S4.SHARING_PARTS
STRENGTH_PARTS: Tuple[str, ...] = ('strength/rate', 'strength/mean')
PARTS: Tuple[str, ...] = STRENGTH_PARTS + SHARING_PARTS
N_BOOT = 1000
UP_SEED = 155                  # the upstream flies' draws (PAIRED_RULE)
NEARER = 0.8                   # "nearer than no step": below the yardstick on 0.8 or more of the paired resamples

# ---------------------------------------------------------------------------
# the steps


@dataclasses.dataclass(frozen=True)
class Step:
    """A step: `up` the upstream source ('orn/<panel>' or an E152 reading), `down` the downstream E152 reading,
    `odors` the odors read (the downstream reading's that every upstream fly holds; None: all of them), `beside`."""
    name: str
    up: str
    down: str
    kind: str                  # 'from_orn' or 'stage_before'
    beside: bool = False
    odors: Optional[Tuple[str, ...]] = None


ORN_KEYS: Dict[str, Tuple[str, str, str]] = {'orn/megamat': ('orn', 'megamat', 'wild_type'),
                                             'orn/validation2': ('orn', 'validation2', 'wild_type'),
                                             'orn/cmix': ('orn', 'cmix', 'wild_type'),
                                             'orn/kmix': ('orn', 'kmix', 'wild_type')}


def _steps() -> Dict[str, Step]:
    out = {}
    for st in STAGES:
        out[f'orn->{st}'] = Step(f'orn->{st}', 'orn/megamat', f'megamat/{st}', 'from_orn')
    for up, down in zip(STAGES[:-1], STAGES[1:]):
        out[f'{up}->{down}'] = Step(f'{up}->{down}', f'megamat/{up}', f'megamat/{down}', 'stage_before')
    out['orn->validation2/k'] = Step('orn->validation2/k', 'orn/validation2', 'validation2/k', 'from_orn')
    out['orn->cmix'] = Step('orn->cmix', 'orn/cmix', 'cmix', 'from_orn')
    out['orn->kmix'] = Step('orn->kmix', 'orn/kmix', 'kmix', 'from_orn')
    for s in ('i', 'j'):
        out[f'orn->validation2/{s}'] = Step(f'orn->validation2/{s}', 'orn/validation2', f'validation2/{s}',
                                            'from_orn', beside=True)
    for c in ('on', 'off'):
        out[f'orn->apl16/{c}'] = Step(f'orn->apl16/{c}', 'orn/megamat', f'apl16/{c}', 'from_orn', beside=True)
    return out


STEPS: Dict[str, Step] = _steps()
MAIN_STEPS: Tuple[str, ...] = tuple(k for k, v in STEPS.items() if not v.beside)
SOMA_STEPS: Tuple[str, ...] = ('kc_claw->kc_soma', 'orn->kc_soma', 'orn->validation2/k', 'orn->cmix', 'orn->kmix')
LATER_STEPS: Tuple[str, ...] = tuple(f'{u}->{d}' for u, d in zip(STAGES[:-1], STAGES[1:]))
DOWNSTREAM_KEY: Dict[str, str] = {'megamat/pn_dendrite': 'stage/pn_dendrite/megamat/on'}


def step(name: str) -> Step:
    return STEPS[name]


_C: Dict[object, object] = {}


def _orn_flies(source: str):
    """E134's locked ORN populations of a panel, one kcq.population_fit Population per fly (E134_flies' reading)."""
    key = ('orn', source)
    if key not in _C:
        from experiments import E134_flies as F
        _C[key] = F.reading(ORN_KEYS[source])
    return _C[key]


def source_flies(source: str) -> List[str]:
    if source in ORN_KEYS:
        return [f.name for f in _orn_flies(source)[0]]
    return list(P.table_of(source).flies)


def source_odors(source: str) -> List[str]:
    if source in ORN_KEYS:
        return list(_orn_flies(source)[1])
    return list(P.reading_odors(source))


def step_odors(name: str) -> Tuple[str, ...]:
    """The odors a step is read on: the downstream reading's that every upstream fly holds, in its order."""
    s = STEPS[name]
    if s.odors is not None:
        return s.odors
    up = set(source_odors(s.up))
    return tuple(o for o in P.reading_odors(s.down) if o in up)


def flies_parts(source: str, odors: Sequence[str]) -> Dict[str, pd.DataFrame]:
    """Per part (PARTS), each fly's own part on `odors` (flies x entries): the ORN flies from E134's locked populations
    (`population_views` on `odors`), a recorded stage from E152's table restricted (`P.restrict`, strength as multiples
    of each fly's mean over `odors`)."""
    key = ('fparts', source, tuple(odors))
    if key in _C:
        return _C[key]
    from kcq import population_fit as PF
    if source in ORN_KEYS:
        flies, _ = _orn_flies(source)
        vs = [PF.population_views(f, list(odors), parts=list(PARTS)) for f in flies]
        out = {q: pd.DataFrame([v[q] for v in vs], index=[f.name for f in flies]) for q in PARTS if q in vs[0]}
    else:
        t = P.table_of(source)
        out = {q: P.restrict(t.fly_parts[q], q, odors).set_axis(list(t.flies), axis=0) for q in PARTS
               if q in t.fly_parts}
    _C[key] = out
    return out


@dataclasses.dataclass
class Ref:
    """A step's downstream flies on its odors: per part the flies' parts, their mean and the one-fly unit as scored."""
    parts: Dict[str, pd.DataFrame]
    mean: Dict[str, pd.Series]
    units: Dict[str, float]
    flies: List[str]
    odors: Tuple[str, ...]

    def means_of(self, W: np.ndarray) -> Dict[str, np.ndarray]:
        """Per part, resamples x entries: the weighted means of the flies' parts (W resamples x flies)."""
        return {q: _wmean_rows(df, W) for q, df in self.parts.items()}


def reference(name: str, odors: Optional[Sequence[str]] = None) -> Ref:
    """A step's downstream reference on its odors (or `odors`), the units as scored on them."""
    from kcq import population_fit as PF
    s = STEPS[name]
    od = tuple(step_odors(name) if odors is None else odors)
    key = ('ref', name, od)
    if key not in _C:
        fp = flies_parts(s.down, od)
        _C[key] = Ref(parts=fp, mean={q: pd.Series(PF._nanmean_rows(df.to_numpy(dtype=float)), index=df.columns)
                                      for q, df in fp.items()},
                      units={q: PF._one_fly_unit(df.to_numpy(dtype=float)) for q, df in fp.items()},
                      flies=source_flies(s.down), odors=od)
    return _C[key]


def _weighted_mean(df: pd.DataFrame, w: Optional[np.ndarray] = None) -> pd.Series:
    from kcq import population_fit as PF
    A = df.to_numpy(dtype=float)
    if w is None:
        return pd.Series(PF._nanmean_rows(A), index=df.columns)
    fin = np.isfinite(A)
    with np.errstate(invalid='ignore', divide='ignore'):
        return pd.Series((w @ np.where(fin, A, 0.0)) / (w @ fin.astype(float)), index=df.columns)


def yardstick_views(name: str, up_weights: Optional[np.ndarray] = None, odors: Optional[Sequence[str]] = None
                    ) -> Dict[str, pd.Series]:
    """The no-step yardstick's prediction: the upstream flies' mean parts on the step's odors (a resampled set's with
    `up_weights`, flies weights)."""
    s = STEPS[name]
    od = tuple(step_odors(name) if odors is None else odors)
    up = flies_parts(s.up, od)
    return {q: _weighted_mean(df, up_weights) for q, df in up.items()}


def upstream_fly_views(name: str, odors: Optional[Sequence[str]] = None) -> Dict[str, Dict[str, pd.Series]]:
    """Per upstream fly its own parts on the step's odors (hal's step 3: each ORN fly's own view)."""
    s = STEPS[name]
    od = tuple(step_odors(name) if odors is None else odors)
    up = flies_parts(s.up, od)
    flies = list(next(iter(up.values())).index)
    return {f: {q: df.loc[f] for q, df in up.items()} for f in flies}


def split_rows(A: np.ndarray, M: np.ndarray, unit: float) -> Dict[str, np.ndarray]:
    """E154's split (`split_terms`), vectorized over rows: each row of `A` against the same row of `M` (or one `M` for
    every row) over the entries both define, over `unit`; NaN where fewer than two entries are defined."""
    A = np.atleast_2d(np.asarray(A, dtype=float))
    M = np.broadcast_to(np.asarray(M, dtype=float), A.shape)
    ok = np.isfinite(A) & np.isfinite(M)
    n = ok.sum(axis=1)
    a, b = np.where(ok, A, np.nan), np.where(ok, M, np.nan)
    with np.errstate(invalid='ignore', divide='ignore'), __import__('warnings').catch_warnings():
        __import__('warnings').simplefilter('ignore', RuntimeWarning)
        ma, mb = np.nanmean(a, axis=1), np.nanmean(b, axis=1)
        da, db = a - ma[:, None], b - mb[:, None]
        sa, sb = np.sqrt(np.nanmean(da ** 2, axis=1)), np.sqrt(np.nanmean(db ** 2, axis=1))
        cov = np.nanmean(da * db, axis=1)
        order2 = np.maximum(2.0 * sa * sb - 2.0 * cov, 0.0)
        out = dict(level=np.nanmean(a - b, axis=1) / unit, spread=np.abs(sa - sb) / unit,
                   order=np.sqrt(order2) / unit, pattern=np.sqrt((sa - sb) ** 2 + order2) / unit,
                   error=np.sqrt(np.nanmean((a - b) ** 2, axis=1)) / unit)
    bad = n < 2
    return {k: np.where(bad, np.nan, v) for k, v in out.items()}


def split_against(prediction: np.ndarray, mean: np.ndarray, unit: float) -> Dict[str, np.ndarray]:
    """E154's split of a part: rows of predictions against a mean (or one mean per row), over `unit`."""
    return split_rows(prediction, mean, unit)


def _strength_error(pred: np.ndarray, mean: np.ndarray, unit: float) -> np.ndarray:
    D = np.atleast_2d(pred) - np.atleast_2d(mean)
    ok = np.isfinite(D)
    with np.errstate(invalid='ignore', divide='ignore'):
        r = np.sqrt(np.where(ok, D ** 2, 0.0).sum(axis=1) / np.maximum(ok.sum(axis=1), 1))
    return np.where(ok.any(axis=1), r, np.nan) / unit


def _stack(views: Sequence[Mapping[str, pd.Series]], ref: 'Ref', q: str) -> np.ndarray:
    idx = ref.mean[q].index
    return np.array([np.asarray(v[q].reindex(idx), dtype=float) for v in views]).reshape(len(views), len(idx))


def terms_arrays(arrays: Mapping[str, np.ndarray], ref: 'Ref', means: Optional[Mapping[str, np.ndarray]] = None
                 ) -> pd.DataFrame:
    """`terms` on arrays: per part, rows x the reference's entries (one prediction broadcast to every row of `means`
    when it has one row)."""
    out: Dict[str, np.ndarray] = {}
    for q in PARTS:
        if q not in ref.mean or q not in arrays:
            continue
        m = ref.mean[q].to_numpy(dtype=float) if means is None else np.asarray(means[q], dtype=float)
        A = np.asarray(arrays[q], dtype=float)
        if m.ndim == 2 and A.shape[0] == 1:
            A = np.broadcast_to(A, m.shape)
        if q in STRENGTH_PARTS:
            out[q] = _strength_error(A, m, ref.units[q])
        else:
            for k, v in split_rows(A, m, ref.units[q]).items():
                out[f'{q}:{k}'] = v
    df = pd.DataFrame(out)
    sp = [q for q in STRENGTH_PARTS if q in df]
    df['strength'] = np.sqrt(np.mean([df[q].to_numpy() ** 2 for q in sp], axis=0)) if sp else np.nan
    sh = [q for q in SHARING_PARTS if f'{q}:error' in df]
    for k, col in (('level', 'level'), ('pattern', 'pattern'), ('sharing', 'error')):
        df[k] = np.sqrt(np.mean([df[f'{q}:{col}'].to_numpy() ** 2 for q in sh], axis=0)) if sh else np.nan
    return df


def terms(views: Sequence[Mapping[str, pd.Series]], ref: 'Ref', means: Optional[Mapping[str, np.ndarray]] = None
          ) -> pd.DataFrame:
    """The split by term of predictions (each a set of parts) against the reference's mean (or `means`, per part one
    mean per row, e.g. a resample's): one row per prediction (or per row of `means` for one prediction), columns
    'strength' and its parts, per sharing part '<part>:level|spread|order|pattern|error', and 'level', 'pattern',
    'sharing' at the reading."""
    views = list(views)
    return terms_arrays({q: _stack(views, ref, q) for q in PARTS if q in ref.mean and all(q in v for v in views)},
                        ref, means)


def yardstick(name: str) -> pd.Series:
    """The yardstick's terms read once (the upstream flies' mean against the downstream flies' mean)."""
    return terms([yardstick_views(name)], reference(name)).iloc[0]


# ---------------------------------------------------------------------------
# the settings

def megamat_names() -> Tuple[str, ...]:
    """E143's 23 megamat settings and E135's nine arms, as E148 saved them."""
    return tuple(P.MEGAMAT_SETTINGS) + tuple(n for n in E135_ARMS if n not in P.MEGAMAT_SETTINGS)


E135_ARMS: Tuple[str, ...] = ('E135:R1', 'E135:rung', 'E135:rung_glom_perm', 'E135:imposed', 'E135:imposed_dff',
                              'E135:imposed_glom_perm', 'E135:imposed_glom_perm_dff', 'E135:imposed_odor_perm',
                              'E135:imposed_odor_perm_dff')


def setting_parts(name: str, setting: str, wirings: Sequence[str] = T_WIRINGS, reading: Optional[str] = None,
                  odors: Optional[Sequence[str]] = None) -> Dict[str, pd.DataFrame]:
    """A setting's saved parts at a step's downstream reading (or `reading`) on the step's odors: per part, wirings x
    entries (the as-scored rows read against all the flies, strength as multiples of each wiring's mean over the
    odors)."""
    s = STEPS[name]
    rd = s.down if reading is None else reading
    od = tuple(step_odors(name) if odors is None else odors)
    t = P.table_of(rd)
    out = {}
    for q in PARTS:
        if q not in t.model_parts:
            continue
        x = t.model_parts[q]
        sel = (x.index.get_level_values('name') == setting) & (x.index.get_level_values('half') == P.HALF_ALL)
        x = x[sel]
        x = x.set_axis(x.index.get_level_values('wiring'), axis=0)
        x = x[~x.index.duplicated()].reindex([w for w in wirings if w in set(x.index)])
        out[q] = P.restrict(x, q, od)
    return out


def setting_views(name: str, setting: str, wirings: Sequence[str] = T_WIRINGS) -> Optional[Dict[str, pd.Series]]:
    """A setting's mean view over `wirings` (at the averaged input) on a step's odors; None unless every wiring is
    saved."""
    sp = setting_parts(name, setting, wirings)
    if not sp or any(len(df) != len(wirings) for df in sp.values()):
        return None
    return {q: _weighted_mean(df) for q, df in sp.items()}


def setting_terms(name: str, setting: str, wirings: Sequence[str] = T_WIRINGS) -> Optional[pd.Series]:
    v = setting_views(name, setting, wirings)
    return None if v is None else terms([v], reference(name)).iloc[0]


def own_change_views(name: str, up_views: Mapping[str, pd.Series], down_views: Mapping[str, pd.Series],
                     up_weights: Optional[np.ndarray] = None) -> Dict[str, pd.Series]:
    """A model's own change put onto the recorded stage before: per entry, the upstream flies' mean plus the model's
    downstream view minus its upstream view (on the step's odors)."""
    y = yardstick_views(name, up_weights)
    return {q: y[q] + (down_views[q].reindex(y[q].index) - up_views[q].reindex(y[q].index)) for q in y
            if q in up_views and q in down_views}


def own_change_terms(name: str, setting: str, wirings: Sequence[str] = T_WIRINGS) -> Optional[pd.Series]:
    """A setting's own change between its saved stages of a megamat step, put onto the recorded stage before (E148's
    saved views of both stages, each the mean over `wirings`), by term."""
    s = STEPS[name]
    if s.kind != 'stage_before':
        raise ValueError(f'{name}: a model\'s own change is read at megamat\'s later steps')
    down = setting_views(name, setting, wirings)
    up = {q: _weighted_mean(df) for q, df in setting_parts(name, setting, wirings, reading=s.up).items()}
    if down is None or not up:
        return None
    return terms([own_change_views(name, up, down)], reference(name)).iloc[0]


def fly_terms(model_views: Mapping[str, pd.Series], orn_fly_views: Mapping[str, pd.Series], name: str
              ) -> pd.DataFrame:
    """A model fly and its own ORN fly, each against the downstream flies' mean (rows 'model', 'orn')."""
    return terms([model_views, orn_fly_views], reference(name)).set_axis(['model', 'orn'], axis=0)


# ---------------------------------------------------------------------------
# the paired resamples

PAIRED_RULE = ("the downstream flies' draws are E143's 1,000 (its committed lock's `resamples`, the reading's key) where "
               "E143 drew them, else numpy's default_rng(UP_SEED + 1) on the reading's flies; the upstream flies' "
               "draws are numpy's default_rng(UP_SEED) per upstream source, drawn once per source in STEPS' order of "
               "first use and shared by every step from that source, so that resample b pairs the same upstream set "
               "with each downstream stage; the setting and the yardstick are read against the same resampled "
               "downstream mean, the units as scored")


def _e143_draws() -> Dict[str, np.ndarray]:
    if 'e143' not in _C:
        from experiments import E143_megamat_fly_sampling as E143m
        lock = E143m.require_lock()
        d = E143m.resamples(lock)
        out = {}
        for st in STAGES:
            k = E143m.megamat_key(st)
            out[f'megamat/{st}'] = (d[k], [str(f) for f in E143m.lock_flies(lock, k)])
        from experiments import E152_classes_by_odors as B
        for k, r in B.PANEL_READINGS.items():
            out[r] = (d[k], [str(f) for f in E143m.lock_flies(lock, k)])
        _C['e143'] = out
    return _C['e143']


def draws_of(source: str, n_boot: int = N_BOOT, upstream: bool = False) -> np.ndarray:
    """A source's draws (resamples x flies indices), PAIRED_RULE."""
    from experiments import E143_megamat_fly_sampling as E143m  # noqa: F401
    key = ('draws', source, n_boot, upstream)
    if key in _C:
        return _C[key]
    n = len(source_flies(source))
    if not upstream and source in _e143_draws():
        d, fl = _e143_draws()[source]
        if fl != source_flies(source):
            raise RuntimeError(f"{source}: E143's flies {fl} are not the views' {source_flies(source)}")
        out = d[:n_boot]
    else:
        seed = UP_SEED if upstream else UP_SEED + 1
        out = np.random.default_rng([seed, _source_index(source)]).integers(0, n, size=(n_boot, n))
    _C[key] = out
    return out


def _source_index(source: str) -> int:
    srcs = list(dict.fromkeys([s for st in STEPS.values() for s in (st.up, st.down)]))
    return srcs.index(source)


def weights_of(draws: np.ndarray, n: int) -> np.ndarray:
    W = np.zeros((len(draws), n))
    for i, d in enumerate(draws):
        np.add.at(W[i], d, 1.0)
    return W / draws.shape[1]


def paired_weights(name: str, n_boot: int = N_BOOT) -> Tuple[np.ndarray, np.ndarray]:
    """(W_down, W_up): resamples x flies weights of the downstream and the upstream flies (PAIRED_RULE)."""
    s = STEPS[name]
    nd, nu = len(source_flies(s.down)), len(source_flies(s.up))
    return (weights_of(draws_of(s.down, n_boot), nd), weights_of(draws_of(s.up, n_boot, upstream=True), nu))


def resampled_terms(views: Sequence[Mapping[str, pd.Series]], name: str, W_down: np.ndarray) -> List[pd.DataFrame]:
    """Each fixed prediction's terms on each resample (against the resampled downstream mean, the units as scored):
    one DataFrame (resamples x columns) per prediction."""
    ref = reference(name)
    means = ref.means_of(W_down)
    return [terms([v], ref, means) for v in views]


RESAMPLE_MODES: Tuple[str, ...] = ('paired', 'fixed')
RESAMPLE_MODE_TEXT: Dict[str, str] = {
    'paired': "the entry's paired resamples as written (option A): on resample b the yardstick is the resampled "
              "upstream flies' mean against the resampled downstream mean, the setting fixed against the same "
              "resampled downstream mean",
    'fixed': "the yardstick fixed at the upstream flies' full mean (option B): on resample b the yardstick and the "
             "setting are each a fixed prediction against the same resampled downstream mean; the upstream draws give "
             "the yardstick's own interval only"}


def yardstick_rows(name: str, mode: str, n_boot: int = N_BOOT) -> pd.DataFrame:
    """The yardstick's terms on each resample under a mode (RESAMPLE_MODES): 'paired' the resampled upstream flies'
    mean against the resampled downstream mean; 'fixed' the upstream flies' full mean against the resampled downstream
    mean."""
    if mode not in RESAMPLE_MODES:
        raise ValueError(f'{mode=}')
    s = STEPS[name]
    ref = reference(name)
    Wd, Wu = paired_weights(name, n_boot)
    means = ref.means_of(Wd)
    if mode == 'fixed':
        return terms([yardstick_views(name)], ref, means)
    up = flies_parts(s.up, ref.odors)
    arrays = {q: _wmean_rows(up[q].reindex(columns=ref.mean[q].index), Wu) for q in PARTS if q in up and q in ref.mean}
    return terms_arrays(arrays, ref, means)


def _wmean_rows(df: pd.DataFrame, W: np.ndarray) -> np.ndarray:
    """Resamples x entries: the weighted means of a flies x entries table (W resamples x flies), NaN-aware."""
    A = df.to_numpy(dtype=float)
    fin = np.isfinite(A)
    with np.errstate(invalid='ignore', divide='ignore'):
        return (W @ np.where(fin, A, 0.0)) / (W @ fin.astype(float))


def interval_rows(name: str, n_boot: int = N_BOOT) -> pd.DataFrame:
    """The yardstick's own terms on each resample with both stages' flies resampled (step 1's 5 to 95 % interval,
    under either mode): `yardstick_rows(name, 'paired')`."""
    return yardstick_rows(name, 'paired', n_boot)


def control_rows(name: str, n_boot: int = N_BOOT) -> pd.DataFrame:
    """The control: the upstream flies' full mean read as a fixed model against the resampled downstream means (under
    'fixed' it is the yardstick itself, so it ties exactly; under 'paired' its share is reported beside every class)."""
    return yardstick_rows(name, 'fixed', n_boot)


def setting_class(setting_rows: pd.DataFrame, name: str, mode: str, term: str, n_boot: int = N_BOOT) -> dict:
    """A setting's class at a step on a term under a mode: the shares below and above the yardstick and the class."""
    y = yardstick_rows(name, mode, n_boot)
    lo, hi = nearer_share(setting_rows, y, term), further_share(setting_rows, y, term)
    return dict(mode=mode, term=term, share_below=lo, share_above=hi, cls=classify(lo, hi),
                wording=wording(classify(lo, hi), term))


def nearer_share(setting_rows: pd.DataFrame, yardstick_rows: pd.DataFrame, term: str) -> float:
    """The share of resamples on which the setting's `term` is below the yardstick's (strictly)."""
    a, b = setting_rows[term].to_numpy(dtype=float), yardstick_rows[term].to_numpy(dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.mean(a[ok] < b[ok])) if ok.any() else np.nan


def further_share(setting_rows: pd.DataFrame, yardstick_rows: pd.DataFrame, term: str) -> float:
    """The share of resamples on which the setting's `term` is above the yardstick's (strictly; ties in neither)."""
    a, b = setting_rows[term].to_numpy(dtype=float), yardstick_rows[term].to_numpy(dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.mean(a[ok] > b[ok])) if ok.any() else np.nan


def classify(share_below: float, share_above: float) -> str:
    """'nearer than no step' (below on NEARER or more), 'further than no step' (above on NEARER or more), else 'level
    with no step' (a near-tie, rule 5); ties count in neither share."""
    if not (np.isfinite(share_below) and np.isfinite(share_above)):
        return 'no class'
    above = share_above
    if share_below >= NEARER:
        return 'nearer than no step'
    if above >= NEARER:
        return 'further than no step'
    return 'level with no step'


GATING_TERMS: Tuple[str, ...] = ('strength',)


def wording(cls: str, term: str) -> str:
    """A class's wording: on strength as it is; on the pattern (a view that does not gate) as a description."""
    if term in GATING_TERMS or cls == 'no class':
        return str(cls)
    return f'reads {cls} on the {term} (a description; the {term} does not gate)'


# ---------------------------------------------------------------------------
# the released panels' choice

RELEASED_READINGS: Tuple[str, ...] = ('validation2/k', 'apl16/on', 'apl16/off')


def released_choice(values: pd.DataFrame) -> dict:
    """The released panels' choice on strength (a description; no setting is chosen): `values` settings x readings
    (RELEASED_READINGS). Each reading's lowest and the lowest root mean square over the three."""
    raise NotImplementedError('the stub: after the lock')


# ---------------------------------------------------------------------------
# folders and the lock

DIRS: Dict[str, Path] = {}


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


def results_dir() -> Path:
    """<shared>/results/E155_no_step_by_term/ (created); DIRS['results'] in tests."""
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
    raise NotImplementedError('the stub')


def part_lock() -> dict:
    raise NotImplementedError('the stub')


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

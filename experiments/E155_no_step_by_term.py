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
- The released panels' choice: `released_values()`, `released_choice(values)`, `released_resamples()` and
  `released_part()` on strength (the family and E150's nine at pn_inhadd 1000 that keep a class; a description).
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


def ref_of(reading: str, odors: Sequence[str]) -> Ref:
    """A reading's flies on `odors` (an E152 reading): per part their parts, mean and one-fly unit on those odors."""
    from kcq import population_fit as PF
    od = tuple(odors)
    key = ('refof', reading, od)
    if key not in _C:
        fp = flies_parts(reading, od)
        _C[key] = Ref(parts=fp, mean={q: pd.Series(PF._nanmean_rows(df.to_numpy(dtype=float)), index=df.columns)
                                      for q, df in fp.items()},
                      units={q: PF._one_fly_unit(df.to_numpy(dtype=float)) for q, df in fp.items()},
                      flies=source_flies(reading), odors=od)
    return _C[key]


def reference(name: str, odors: Optional[Sequence[str]] = None) -> Ref:
    """A step's downstream reference on its odors (or `odors`), the units as scored on them."""
    return ref_of(STEPS[name].down, tuple(step_odors(name) if odors is None else odors))


def _weighted_mean(df: pd.DataFrame, w: Optional[np.ndarray] = None) -> pd.Series:
    from kcq import population_fit as PF
    A = df.to_numpy(dtype=float)
    if w is None:
        return pd.Series(PF._nanmean_rows(A), index=df.columns)
    fin = np.isfinite(A)
    with np.errstate(invalid='ignore', divide='ignore'):
        return pd.Series((w @ np.where(fin, A, 0.0)) / (w @ fin.astype(float)), index=df.columns)


def yardstick_views(name: str, up_weights: Optional[np.ndarray] = None, odors: Optional[Sequence[str]] = None
                    ) -> Dict[str, pd.Series]:  # noqa: D401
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


def yardstick(name: str, odors: Optional[Sequence[str]] = None) -> pd.Series:
    """The yardstick's terms read once (the upstream flies' mean against the downstream flies' mean), on the step's
    odors or `odors`."""
    return terms([yardstick_views(name, odors=odors)], reference(name, odors)).iloc[0]


# ---------------------------------------------------------------------------
# the settings

def megamat_names() -> Tuple[str, ...]:
    """Megamat's 23 saved settings (MEGAMAT_23) and E135's nine arms, as E148 saved them."""
    return MEGAMAT_23 + E135_ARMS


# megamat's 23 saved settings, the entry's: E148's saved settings without E135's arms (E143's 19 and E145's four cells;
# the lock's revision 1 corrected a reading of them as E143's 23)
MEGAMAT_23: Tuple[str, ...] = tuple(P.MEGAMAT_SETTINGS_WITHOUT_E135) + ('E145_A1', 'E145_F', 'E145_W', 'E145_X')
E135_ARMS: Tuple[str, ...] = ('E135:R1', 'E135:rung', 'E135:rung_glom_perm', 'E135:imposed', 'E135:imposed_dff',
                              'E135:imposed_glom_perm', 'E135:imposed_glom_perm_dff', 'E135:imposed_odor_perm',
                              'E135:imposed_odor_perm_dff')


def setting_parts(name: Optional[str], setting: str, wirings: Sequence[str] = T_WIRINGS,
                  reading: Optional[str] = None, odors: Optional[Sequence[str]] = None) -> Dict[str, pd.DataFrame]:
    """A setting's saved parts at a step's downstream reading (or `reading`) on the step's odors (or `odors`): per
    part, wirings x entries (the as-scored rows read against all the flies, strength as multiples of each wiring's mean
    over the odors). `name` may be None when `reading` and `odors` are given."""
    rd = STEPS[name].down if reading is None else reading
    od = tuple(step_odors(name) if odors is None else odors)
    t = _table_with(rd, setting)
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


def _table_with(reading: str, setting: str):
    """The saved table holding a setting's rows at a reading: E152's (E148's settings views at megamat), or at megamat
    E149's picks' views (E153's `e149_tables`, as E154 reads them) where E148's lack the setting."""
    t = P.table_of(reading)
    rd = P.READINGS[reading]
    if rd.panel == 'megamat':
        names = set(next(iter(t.model_parts.values())).index.get_level_values('name'))
        if setting not in names:
            x = S4.G3.e149_tables().get(rd.stage)
            if x is not None and setting in set(next(iter(x.model_parts.values())).index.get_level_values('name')):
                return x
    return t


def setting_views(name: str, setting: str, wirings: Sequence[str] = T_WIRINGS,
                  odors: Optional[Sequence[str]] = None) -> Optional[Dict[str, pd.Series]]:
    """A setting's mean view over `wirings` (at the averaged input) on a step's odors (or `odors`); None unless every
    wiring is saved."""
    sp = setting_parts(name, setting, wirings, odors=odors)
    if not sp or any(len(df) != len(wirings) for df in sp.values()):
        return None
    return {q: _weighted_mean(df) for q, df in sp.items()}


def setting_terms(name: str, setting: str, wirings: Sequence[str] = T_WIRINGS) -> Optional[pd.Series]:
    """A setting's value at a step: the terms of its mean view over `wirings` against the downstream flies."""
    v = setting_views(name, setting, wirings)
    return None if v is None else terms([v], reference(name)).iloc[0]


def wiring_terms(reading: str, setting: str, wirings: Sequence[str] = T_WIRINGS,
                 odors: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Each wiring's terms at a reading on `odors` (default all of the reading's) against all its flies (index the
    wirings saved)."""
    od = tuple(P.reading_odors(reading) if odors is None else odors)
    sp = setting_parts(None, setting, wirings, reading=reading, odors=od)
    if not sp or not len(next(iter(sp.values()))):
        return pd.DataFrame()
    ws = list(next(iter(sp.values())).index)
    return terms([{q: df.loc[w] for q, df in sp.items()} for w in ws], ref_of(reading, od)).set_axis(ws, axis=0)


def mean_t_terms(reading: str, setting: str, wirings: Sequence[str] = T_WIRINGS,
                 odors: Optional[Sequence[str]] = None) -> Optional[pd.Series]:
    """The mean over `wirings` of each wiring's terms (E150's and E136's reading of a setting's value; NaN-free only
    when every wiring is saved, else None)."""
    t = wiring_terms(reading, setting, wirings, odors)
    return None if len(t) != len(wirings) else t.mean(axis=0)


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
               "E143 drew them, else numpy.random.default_rng([UP_SEED + 1, k]).integers(0, n, size=(1000, n)); the "
               "upstream flies' draws are numpy.random.default_rng([UP_SEED, k]).integers(0, n, size=(1000, n)), one "
               "set per upstream source shared by every step from it; k is the source's index among the steps' "
               "sources in STEPS' order (SEEDS lists each), n its number of flies, UP_SEED 155")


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
    return SOURCES.index(source)


SOURCES: List[str] = list(dict.fromkeys([s for st in STEPS.values() for s in (st.up, st.down)]))


def seeds() -> Dict[str, dict]:
    """Every source's draws as the code makes them (the lock's SEEDS): E143's, or the seed sequence of a seeded set."""
    out = {}
    e143 = set(_e143_draws())
    for st in STEPS.values():
        out.setdefault(st.up, {})['upstream'] = [UP_SEED, _source_index(st.up)]
        out.setdefault(st.down, {})['downstream'] = ("E143's draws" if st.down in e143 else
                                                     [UP_SEED + 1, _source_index(st.down)])
    return out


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


def resampled_terms(views: Sequence[Mapping[str, pd.Series]], name: str, W_down: np.ndarray,
                    odors: Optional[Sequence[str]] = None) -> List[pd.DataFrame]:
    """Each fixed prediction's terms on each resample (against the resampled downstream mean, the units as scored):
    one DataFrame (resamples x columns) per prediction."""
    ref = reference(name, odors)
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


def yardstick_rows(name: str, mode: str, n_boot: int = N_BOOT, odors: Optional[Sequence[str]] = None
                   ) -> pd.DataFrame:
    """The yardstick's terms on each resample under a mode (RESAMPLE_MODES): 'paired' the resampled upstream flies'
    mean against the resampled downstream mean; 'fixed' the upstream flies' full mean against the resampled downstream
    mean."""
    if mode not in RESAMPLE_MODES:
        raise ValueError(f'{mode=}')
    key = ('yrows', name, mode, n_boot, None if odors is None else tuple(odors))
    if key in _C:
        return _C[key]
    s = STEPS[name]
    ref = reference(name, odors)
    Wd, Wu = paired_weights(name, n_boot)
    means = ref.means_of(Wd)
    if mode == 'fixed':
        _C[key] = terms([yardstick_views(name, odors=ref.odors)], ref, means)
        return _C[key]
    up = flies_parts(s.up, ref.odors)
    arrays = {q: _wmean_rows(up[q].reindex(columns=ref.mean[q].index), Wu) for q in PARTS if q in up and q in ref.mean}
    _C[key] = terms_arrays(arrays, ref, means)
    return _C[key]


def _wmean_rows(df: pd.DataFrame, W: np.ndarray) -> np.ndarray:
    """Resamples x entries: the weighted means of a flies x entries table (W resamples x flies), NaN-aware."""
    A = df.to_numpy(dtype=float)
    fin = np.isfinite(A)
    with np.errstate(invalid='ignore', divide='ignore'):
        return (W @ np.where(fin, A, 0.0)) / (W @ fin.astype(float))


def interval_rows(name: str, n_boot: int = N_BOOT, odors: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """The yardstick's own terms on each resample with both stages' flies resampled (step 1's 5 to 95 % interval,
    under either mode): `yardstick_rows(name, 'paired')`."""
    return yardstick_rows(name, 'paired', n_boot, odors)


def control_rows(name: str, n_boot: int = N_BOOT, odors: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """The control: the upstream flies' full mean read as a fixed model against the resampled downstream means (under
    'fixed' it is the yardstick itself, so it ties exactly; under 'paired' its share is reported beside every class)."""
    return yardstick_rows(name, 'fixed', n_boot, odors)


def setting_class(setting_rows: pd.DataFrame, name: str, mode: str, term: str, n_boot: int = N_BOOT,
                  odors: Optional[Sequence[str]] = None) -> dict:
    """A setting's class at a step on a term under a mode: the shares below and above the yardstick and the class."""
    y = yardstick_rows(name, mode, n_boot, odors)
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
# the settings named by the entry

ELEVEN: Tuple[str, ...] = ('family', 'E139:F_inhadd314', 'E136:A1', 'E139:F_inhadd1000', 'E139:B_inhadd1000',
                           'E139:K_inhadd1000', 'E141:D1.8_inhadd1000', 'E141:D5.8_inhadd1000', 'E141:N_inhadd1000',
                           'E141:G_inhadd1000', 'E141:S_inhadd1000')
NO_CLASS_BAND: Tuple[str, ...] = ('E141:S_inhadd1000',)        # leaves a realism band on P3 as scored (E141's record)
# the released panels' choice (the supplementary ruling's 1): the family and E150's nine at pn_inhadd 1000 that keep a
# class (A1, F, B, K, D1.8, D5.8, N, G) decide; the choice without A1 goes beside, (k) marked if the two differ; F at
# 314 and S beside
CHOICE_SET: Tuple[str, ...] = ('family', 'E136:A1', 'E139:F_inhadd1000', 'E139:B_inhadd1000', 'E139:K_inhadd1000',
                               'E141:D1.8_inhadd1000', 'E141:D5.8_inhadd1000', 'E141:N_inhadd1000', 'E141:G_inhadd1000')
CHOICE_SET_WITHOUT_A1: Tuple[str, ...] = tuple(n for n in CHOICE_SET if n != 'E136:A1')
CHOICE_BESIDE: Tuple[str, ...] = ('E139:F_inhadd314', 'E141:S_inhadd1000')
# (d): megamat's 23 decide; E135's nine arms beside (their PN stage is fitted to or set from the dendrite flies; the
# supplementary ruling's 3, met by the 23 as the lock's revision 1 reads them)
D_SETTINGS: Tuple[str, ...] = MEGAMAT_23
D_BESIDE: Tuple[str, ...] = E135_ARMS
# "at an end of the range": the family's scale of the inhibition among KCs (no rise: the family, F, B and G, E154's
# description) or the largest dose read (E150's dose ladder)
NO_RISE: Tuple[str, ...] = ('family', 'E139:F_inhadd1000', 'E139:B_inhadd1000', 'E141:G_inhadd1000')
DOSE_LADDER: Tuple[Tuple[str, float], ...] = tuple(P.E150.LADDERS['dose'])
LARGEST_DOSE: str = max(DOSE_LADDER, key=lambda x: x[1])[0]
END_OF_RANGE: Tuple[str, ...] = NO_RISE + (LARGEST_DOSE,)
SOMA_OUTCOME_STEPS: Dict[str, str] = {'megamat': 'kc_claw->kc_soma', 'validation2': 'orn->validation2/k',
                                      'cmix': 'orn->cmix'}
BEFORE_CALYX_STEPS: Tuple[str, ...] = ('orn->pn_dendrite', 'orn->pn_bouton', 'pn_dendrite->pn_bouton')
FLIES_ORN_STEPS: Tuple[str, ...] = ('orn->pn_dendrite', 'orn->pn_bouton', 'orn->kc_claw', 'orn->kc_soma')
CLASS_TERMS: Tuple[str, ...] = ('pattern', 'strength')
TERM_COLUMNS: Tuple[str, ...] = (('strength',) + STRENGTH_PARTS +
                                 tuple(f'{q}:{t}' for q in SHARING_PARTS for t in ('level', 'spread', 'order',
                                                                                  'pattern', 'error')) +
                                 ('level', 'pattern', 'sharing'))
IDENTITY_TOL, PROBE_TOL, PROBE_RANGE_TOL = 1e-9, 5.0e-4 + 1e-9, 5.0e-3 + 1e-9
MODEL_INPUT = ('megamat_fitted', 'C2')     # E134's saved populations of the family's runs (group, model)

# the probe's three tables, as printed
PROBE_PATTERN: Dict[str, Tuple[float, float, float, float, int, int]] = {
    'orn->pn_dendrite': (0.680, 0.907, 0.77, 0.92, 0, 23), 'orn->pn_bouton': (0.712, 1.017, 0.97, 1.04, 0, 23),
    'orn->kc_claw': (0.749, 0.871, 0.85, 0.89, 0, 23), 'orn->kc_soma': (1.032, 0.945, 0.83, 1.02, 23, 23),
    'orn->validation2/k': (1.126, 1.349, 1.13, 1.35, 0, 27), 'orn->cmix': (0.995, 1.477, 1.13, 1.77, 0, 27),
    'orn->kmix': (0.885, 1.558, 1.24, 1.76, 0, 27)}
PROBE_STEPS: Dict[str, Tuple[float, float, float, float, int, int, float]] = {
    'pn_dendrite->pn_bouton': (0.699, 0.937, 0.89, 0.98, 0, 23, 0.846),
    'pn_bouton->kc_claw': (1.089, 0.922, 0.91, 0.96, 23, 23, 1.200),
    'kc_claw->kc_soma': (1.014, 0.978, 0.87, 1.05, 19, 23, 1.181)}
PROBE_STRENGTH: Dict[str, Tuple[float, float, float, float]] = {
    'family': (1.102, 1.035, 1.134, 1.091), 'E139:F_inhadd314': (1.151, 1.077, 1.105, 1.112),
    'E139:F_inhadd1000': (1.210, 1.152, 1.087, 1.151), 'E139:B_inhadd1000': (1.183, 1.136, 1.088, 1.136),
    'E139:K_inhadd1000': (1.117, 1.087, 1.072, 1.092), 'E141:D1.8_inhadd1000': (1.124, 1.087, 1.067, 1.093),
    'E136:A1': (1.086, 1.064, 1.089, 1.080), 'E141:D5.8_inhadd1000': (1.067, 1.064, 1.104, 1.078),
    'E141:N_inhadd1000': (1.102, 1.099, 1.092, 1.098), 'E141:G_inhadd1000': (1.147, 1.080, 1.086, 1.105),
    'E141:S_inhadd1000': (1.062, 1.126, 1.143, 1.111)}
PROBE_ORN_V2_STRENGTH = (1.01, 5.0e-3 + 1e-9)
# one fly against the others on the pattern, all of a megamat stage's odors (the probe's "for scale"), printed to 2 places
PROBE_ONE_FLY: Dict[str, float] = {'pn_dendrite': 0.97, 'pn_bouton': 0.75, 'kc_claw': 0.80, 'kc_soma': 0.76}

# the steps of E134's no-step table, by this module's names
E134_STEP_NAMES: Dict[str, str] = {
    'orn__megamat__wild_type -> pn_dendrite__megamat__wild_type': 'orn->pn_dendrite',
    'pn_dendrite__megamat__wild_type -> pn_bouton__megamat__wild_type': 'pn_dendrite->pn_bouton',
    'pn_bouton__megamat__wild_type -> kc_claw__megamat__wild_type': 'pn_bouton->kc_claw',
    'kc_claw__megamat__wild_type -> kc_soma__megamat__wild_type': 'kc_claw->kc_soma',
    'orn__validation2__wild_type -> kc_soma__validation2__wild_type': 'orn->validation2/k',
    'orn__kmix__wild_type -> kc_soma__kmix__wild_type': 'orn->kmix',
    'orn__cmix__wild_type -> kc_soma__cmix__wild_type': 'orn->cmix'}
E134_MINE: Dict[str, str] = {'part_strength_rate': 'strength/rate', 'part_strength_mean': 'strength/mean',
                             'part_sharing_who': 'sharing/who:error',
                             'part_sharing_how_strongly': 'sharing/how_strongly:error', 'view_strength': 'strength',
                             'view_sharing': 'sharing'}

# ---------------------------------------------------------------------------
# the lock's definitions

ENTRY = 'experiment_priorities.md item E155 (proposed and moved by viki 2026-11-29 18:47)'
# the reading of the yardstick through the resamples: the planner's ruling (disco, 2026-11-29), set before the lock
RESAMPLE_DECIDES: Optional[str] = 'fixed'
RESAMPLE_BESIDE: Optional[str] = 'paired'
RULING: str = 'planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 19:02; ruled 19:12'
SUPPLEMENTARY_RULING: str = ('planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 19:02; '
                              'posted 19:17')
SUPPLEMENTARY_TEXT: Tuple[str, ...] = (
    "1. Reading 3 as corrected: A1 is in the choice set. The deciding set is the family plus A1, F, B, K, D1.8, D5.8, "
    "N and G; S and F at 314 beside. 'At an end of the range' unchanged. The choice without A1 goes beside, and (k) is "
    "marked if the two differ. Reason: the entry's choice is 'among the family and those at pn_inhadd 1000 that keep a "
    "class', with no 'at fixed scales'; its 'A1 and the eight at pn_inhadd 1000' lists E150's nine in their order; the "
    "probe ranks A1 among the candidates, and (k) asks where a fit of the calyx's two scales would end, which at "
    "megamat is A1.",
    "2. Accepted as written: (g), with S beside for want of a class; (i) on the 15 odors, with the aggregate over flies "
    "checked against the probe's four all-odor values; one odor left out at every main step, read as the first "
    "ruling's reading 4 (here its 5); a term's own unit.",
    "3. Amended, (d): the three steps stand, but E135's four arms among megamat's 23 are read beside and do not decide "
    "(d); their PN stage is fitted to or set from the dendrite flies.",
    "4. Amended, (j): the source stands, but it is read per term, not 'on either': the pattern marks the pattern's "
    "classes and strength marks strength's, each with the first ruling's planted test (the yardstick read once inside "
    "its own interval).",
    "Everything else from the 19:12 ruling stands.")
RULING_TEXT: Tuple[str, ...] = (
    "1. The class: the yardstick is E134's as scored, the upstream flies' full mean, a fixed prediction; a class is "
    "read on E143's resamples of the downstream flies alone, the setting and the yardstick each against the same "
    "resampled downstream mean, ties in neither share. The paired share (both stages redrawn) and the upstream mean's "
    "own share as its control go beside, as descriptions; a class that differs between them is marked and not changed. "
    "The upstream draws give step 1's interval, with the read-once value beside.",
    "2. The same rule elsewhere: a model's own change is put onto the full upstream mean (viki's); the model flies' "
    "mean view and their ORN flies' mean view are two fixed predictions (hal's). For (j): the yardstick read once must "
    "lie inside its own interval, or (j) keeps no class at that reading.",
    "3. Readings 1, 2 and 5 accepted (here JUDGMENTS 2, 6 and the one-odor-left-out reading 5 as amended). Reading 1 "
    "amended: the lock gives the seed exactly as the code draws it (PAIRED_RULE, SEEDS).",
    "4. Reading 3 amended: the choice set as first proposed (the family plus F, B, K, D1.8, D5.8, N and G at 1000) "
    "decides; the choice with A1 in the set goes beside; F at 314 and S beside. The dose's ladder is E150's: B, D1.8, "
    "A1, D5.8 (so the entry's 1.210 is F's).",
    "5. Reading 4 amended: with one odor left out, the class at the held-out somata is read as at megamat, from the "
    "saved per-pair parts restricted to the part; E154's split re-reads go beside with no class.",
    "6. The probe's resample shares were of both stages redrawn; its 'further' findings stand against the lean, and its "
    "'nearer' ones were helped by it. No class, bar or outcome changes. The chances under the ruling: (a) about 3 in "
    "5, (b) about 3 in 10, (c) about 1 in 10.")
DEFINITIONS: Dict[str, str] = {
    'no_step_yardstick': "the main goal's, read as E134's lock reads it: the mean part of the upstream stage's flies, "
                         "each fly read by its own stage's criterion on the downstream reference's odors, as the "
                         "prediction for the downstream flies, in the downstream part's one-fly unit as scored on those "
                         "odors (E134's `no_step_score`); the ORN flies from E134's locked populations, the recorded "
                         "megamat stages and the held-out somata from E152's tables (E148's and E150's saved flies' "
                         "parts), strength as multiples of each fly's mean over the odors read",
    'by_term': "E154's split of a sharing part (level with its sign, spread, order, pattern; level^2 + pattern^2 the "
               "part's error^2), and at a reading the root mean square over the two sharing parts; strength by odor "
               "read whole (the root mean square of its two parts); the level goes beside and enters no class",
    'steps': "at megamat the ORNs to each stage on the 15 odors that every ORN fly holds, and each later stage from the "
             "stage before on all 17; at the held-out somata from their ORNs on the odors every ORN fly holds "
             "(validation2's six on 15, each mixture panel on 8); beside, validation2's sets i and j on the odors the "
             "ORN flies hold and the APL16 somata with APL on and with APL off from megamat's ORN flies on the 12 "
             "odors of megamat in the panel (66 pairs)",
    'setting_value': "the terms of the setting's mean view over T (each wiring's saved parts on the step's odors, the "
                     "as-scored rows read against all the flies, strength as multiples of each wiring's mean over the "
                     "odors, then the mean over the four T wirings) against all the downstream flies; each wiring's "
                     "own value beside",
    'resampling': "the planner's ruling (RULING, RULING_TEXT): the yardstick is E134's as scored, the upstream flies' "
                  "full mean, a fixed prediction; a class is read on E143's resamples of the downstream flies alone "
                  "(mode 'fixed'), the setting and the yardstick each against the same resampled downstream mean, the "
                  "units as scored, ties in neither share; beside, as descriptions, the paired share (mode 'paired': "
                  "the upstream flies redrawn too) and the upstream mean's own share against the paired yardstick (its "
                  "control); a class that differs between 'fixed' and 'paired' is marked and not changed; the "
                  "upstream draws give step 1's interval (both stages redrawn), the read-once value beside; draws as "
                  "PAIRED_RULE and SEEDS give them",
    'nearer': f"'nearer than no step' (a setting, a reading, a term): the setting's value below the yardstick's on "
              f"{NEARER:g} or more of the resamples; 'further than no step' above on {NEARER:g} or more; 'level with no "
              f"step' neither, a near-tie (rule 5); ties count in neither share",
    'eleven': "the family, F at pn_inhadd 314, A1 and the eight at pn_inhadd 1000 (F, B, K, D1.8, D5.8, N, G, S); S "
              "leaves a band on P3 and keeps no class",
    'own_change': "per entry of a part, the upstream flies' mean plus the setting's downstream mean view minus its "
                  "upstream mean view, as the prediction for the downstream flies (viki's step 4), at megamat's three "
                  "later steps",
    'by_input_fly': "a saved model fly's view of a stage beside its own ORN fly's view on the same odors, both against "
                    "the downstream flies' mean; the population's mean view beside the ORN flies' mean view (hal's step "
                    "3)",
    'model_input': "E134's saved ORN-stage populations of the family's runs (group megamat_fitted, model C2, the four T "
                   "wirings; the same values as megamat_held's), read as the ORN flies are (a response a value above "
                   "the ORN stage's criterion, 2.0), their mean view over T as the prediction for each later megamat "
                   "stage from the ORNs",
    'released_choice': "the setting, among the family and E150's nine at pn_inhadd 1000 that keep a class (A1, F, B, K, "
                       "D1.8, D5.8, N, G), with the lowest root mean square of its strength errors at validation2's six "
                       "and the APL16 somata with APL on and off, each reading whole as scored (validation2's six on "
                       "15 odors, the APL16 somata on all 16), a setting's value there the mean over T of its wirings' "
                       "strength errors (E150's reading), the mean view's value beside; each reading's own choice "
                       "beside; the choice without A1 beside, (k) marked if the two differ; F at 314 and S beside, "
                       "outside the choice; the dose's ladder E150's (B 1.0, D1.8, A1 3.24, D5.8 5.83)",
    'read': 'none: no model is run; saved runs are read again only by hal (step 3) and viki (step 5)',
}
CLASSES: Dict[str, str] = {
    'nearer': DEFINITIONS['nearer'],
    'makes_part_of_a_step': "(viki's) a setting's own change put onto the recorded stage before is nearer than no step",
    'readings_agree': "(hal's) the class of the setting's mean view at the averaged input is the class of its model "
                      "flies' mean view against their ORN flies' mean view",
    'carries_downstream': "(viki's) an imposed arm's pattern is below its base's by more than the base's spread over T",
    'yardstick_is_the_readings': "a megamat stage from the ORNs: the model's input read as the ORN stage, taken as the "
                                 "prediction, lies outside the yardstick's 5 to 95 % interval (both stages' flies "
                                 "resampled) on the pattern or on strength; a reading whose yardstick read once lies "
                                 "outside its own interval keeps no class (the ruling's 2)",
    'choice_near_tie': f"the released panels' choice together is a near-tie if no setting is the choice on {NEARER:g} "
                       f"or more of E143's resamples of the three readings' flies (one index b for the three)",
    'choice_end_of_range': "the choice together lies at an end of the range if it is at the family's scale of the "
                           "inhibition among KCs (the family, F, B, G) or at the largest dose read (D5.8)",
    'no_class': 'for a setting whose identity fails, or that leaves a band as scored (S)',
}
OUTCOMES: Dict[str, str] = {
    'a': 'Megamat only (about 3 in 5).', 'b': 'Nearer nowhere (about 3 in 10, as ruled; the entry: 1 in 10).',
    'c': "Nearer at validation2's six or at the control mixtures (about 1 in 10, as ruled; the entry: 3 in 10).",
    'd': 'Before the calyx every setting is further than no step on the pattern, at megamat\'s dendrites and boutons '
         '(about 9 in 10, beside).',
    'e': 'No setting makes part of a step on the pattern at megamat\'s three later steps (about 3 in 4, beside).',
    'f': "The readings agree at megamat's somata and at validation2's six, for the family and A1 (about 2 in 3, "
         "beside).",
    'g': "On strength by odor no setting is nearer than the ORN recordings at validation2's six (about 2 in 3, beside).",
    'h': 'The dendrites right do not carry the pattern past the boutons (about 3 in 5, beside).',
    'i': "The flies' pattern is the ORNs' until the claws (about 2 in 3, beside).",
    'j': "The yardstick is the reading's at one megamat stage or more (about 1 in 4, beside).",
    'k': 'The released panels choose no calyx on strength (about 4 in 5, beside).',
    'l': 'An identity fails (about 1 in 10, beside).',
}
OUTCOME_RULE = ("the first of (a) to (c) that applies is the outcome, read on the pattern of sharing at the KC somata "
                "for the eleven (S without a class): (a) one or more nearer than no step at megamat's somata from the "
                "claws and none at validation2's six or the control mixtures from their ORNs; (b) none at megamat's "
                "somata either; (c) one or more at validation2's six or the control mixtures; (d) to (l) beside")
LETTERS_BY_PART: Dict[str, str] = {'a': 'step 2', 'b': 'step 2', 'c': 'step 2', 'd': 'step 2', 'e': 'viki (step 4)',
                                   'f': 'hal (step 3)', 'g': 'step 2', 'h': 'viki (step 5)', 'i': 'step 1',
                                   'j': 'step 1', 'k': 'step 2 (the released panels)', 'l': 'step 0'}
CHANCES: Dict[str, str] = {'a': 'about 3 in 5', 'b': 'about 3 in 10', 'c': 'about 1 in 10', 'd': 'about 9 in 10',
                           'e': 'about 3 in 4', 'f': 'about 2 in 3', 'g': 'about 2 in 3', 'h': 'about 3 in 5',
                           'i': 'about 2 in 3', 'j': 'about 1 in 4', 'k': 'about 4 in 5', 'l': 'about 1 in 10',
                           'source': "the planner's chances (the entry's; (b) and (c) as ruled 19:12, the entry's "
                                     "about 1 in 10 and about 3 in 10)"}
IDENTITIES: Dict[str, str] = {
    'e134': f"E134's 72 no-step rows (flies_no_step.csv, column no_step) from the locked populations (E134_flies' "
            f"reading, kcq.population_fit's no_step_score) within {IDENTITY_TOL:g}",
    'e134_mine': f"this module's yardstick on E134's seven steps (its strength and sharing parts and views, from E152's "
                 f"tables for the recorded stages) against the same rows within {IDENTITY_TOL:g}",
    'e154': f"E154's step-1 rows read against all the flies (step1_split.csv, against 'all': every record at megamat's "
            f"four stages and at the held-out somata, the family's included), each the mean over the record's wirings "
            f"of each wiring's terms on the whole panel, within {IDENTITY_TOL:g}",
    'e150_dose': f"E150's ladders along the dose (part_a_ladders.csv, ladder 'dose', values) on strength and sharing at "
                 f"the five held-out readings and on strength at megamat's four stages, each the mean over T of the "
                 f"wirings' errors against all the flies, within {IDENTITY_TOL:g}",
    'decomposition': f"level^2 + spread^2 + order^2 against every yardstick's whole error of each sharing part, every "
                     f"step, within {IDENTITY_TOL:g}",
    'probe': f"the entry's three tables (values within {PROBE_TOL:.4g}, the ranges within {PROBE_RANGE_TOL:.4g}, the "
             f"counts exactly; their printed rounding)",
}
JUDGMENTS: Tuple[str, ...] = (
    "Readings where the entry is silent, fixed here before any statistic beyond the probe:",
    "1. The yardstick through the resamples is the planner's ruling (RULING, RULING_TEXT), on disco's question of "
    "2026-11-29 18:5x: under the entry's paired resamples a fixed model equal to the upstream flies' mean read nearer "
    "on 0.64 to 0.82 of 200 resamples on the pattern (disco's code subagent's check, the only statistic read beyond the "
    "probe before the lock).",
    "2. The upstream flies' draws are seeded once per upstream source and shared by every step from it; downstream "
    "readings without E143 draws (validation2's sets i and j) get seeded draws; the seeds exactly as the code draws them "
    "are PAIRED_RULE and SEEDS.",
    "3. The released panels' choice reads each panel whole as scored (validation2's six on 15 odors, the APL16 somata "
    "on all 16), a setting's value there the mean over T of its wirings' strength errors (E150's reading and the "
    "probe's), the mean view's value beside; the together value is the root mean square of the three.",
    "4. The choice set deciding is the family and E150's nine at pn_inhadd 1000 that keep a class (A1, F, B, K, D1.8, "
    "D5.8, N, G); the choice without A1 goes beside, and (k) is marked if the two differ; F at 314 and S beside (the "
    "supplementary ruling's 1, replacing the first ruling's 4). 'At an end of the range' is the family's scale of the "
    "inhibition among KCs (no rise: the family, F, B, G) or the largest dose read (D5.8, on E150's ladder B, D1.8, A1, "
    "D5.8).",
    "5. One odor left out, at megamat and at the held-out somata alike, is read like the whole from the saved per-pair "
    "parts restricted to the part (E148's and E152's tables; the units on the part), with the resamples; a mixture "
    "panel's part without the mixture and its dilutions goes with them (E152's leave_one_out); E154's split re-reads "
    "go beside at the held-out somata with no class (the ruling's 5).",
    "6. The APL16 somata beside: APL on against the control flies and APL off against APL output blocked (TNT), both "
    "from megamat's ORN flies.",
    "7. (d) reads megamat's 23 (E148's saved settings without E135's arms: E143's 19 and E145's four cells) at the "
    "ORNs to the dendrites, the ORNs to the boutons and the dendrites to the boutons, and applies where every one is "
    "'further than no step' on the pattern at all three; E135's nine arms go beside and do not decide (their PN stage "
    "is fitted to or set from the dendrite flies), so the supplementary ruling's 3 is met with every E135 arm beside "
    "(the lock's revision 1).",
    "8. (g) reads the 27 at validation2's six from its ORNs on strength, and applies where none is 'nearer than no "
    "step'; S, without a class, beside.",
    "9. (i) compares, on each megamat stage from the ORNs on the 15 odors, the yardstick's pattern read once with one "
    "downstream fly against the others (each fly against the mean of the others, in the units as scored on those odors, "
    "the root mean square over the flies of each fly's pattern): it applies where the yardstick is below at the "
    "dendrites, boutons and claws and not below at the somata. The aggregate over flies is checked in step 0 against "
    "the probe's 0.97 / 0.75 / 0.80 / 0.76 on all the odors (PROBE_ONE_FLY; the mean over the flies beside).",
    "10. (j) reads the model's input (DEFINITIONS 'model_input') at the four megamat stages from the ORNs, per term "
    "(the supplementary ruling's 4): on the pattern it applies where the model's input lies outside the yardstick's 5 "
    "to 95 % interval on the pattern at one stage or more, and marks the pattern's classes at the step from the ORNs to "
    "that stage; likewise on strength; a stage and term whose yardstick read once lies outside its own interval keeps "
    "no class there (the ruling's 2). The score lists it as 'j_pattern' and 'j_strength'.",
    "11. The class with one odor left out is read for the eleven at every main step; a part on which a class differs "
    "from the whole's is a lead (rule 4) and changes no class.",
    "12. 'Each term in a unit of its own' (step 1, beside): a term of the yardstick over the root mean square of the "
    "same term for one downstream fly against the others.",
    "13. The prediction per class is mechanical: a class is predicted to hold where its stated chance is above 1 in 2, "
    "not to hold below, even at 1 in 2; the predicted outcome the most likely of (a) to (c).",
    "14. The probe's resample shares were of both stages redrawn: its 'further' findings stand against the lean, and its "
    "'nearer' ones were helped by it (the ruling's 6).",
)
HOLDS: Tuple[str, ...] = (
    'nothing run, fitted, searched or weighted', 'no gate adopted: strength by odor alone chooses and gates',
    "Tom's word of 2026-11-29 18:40 used for nothing: no fit, no setting chosen by validation2 or the APL16 panel",
    'the control and kiwi mixtures held out', "nothing chosen from E138's readings of validation2",
    "Pratyush's hemibrain only", "Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat "
    "flies", "Yang's processed products only", 'no bouton region given an identity')
REVISIONS: Tuple[dict, ...] = (
    dict(revision=1, time='2026-11-29 19:23', host='disco',
         what="megamat_settings from E143's 23 (P.MEGAMAT_SETTINGS, with E135's four arms) to the entry's 23 (E143's 19 "
              "and E145's four cells: E145_A1, E145_F, E145_W, E145_X); d_settings to all 23 and d_beside to E135's "
              "nine arms; judgment 7 reworded",
         why="megamat's 23 read as E143's 23 by error; the entry's 23 are E148's saved settings without E135's arms "
             "('Megamat's 23 saved settings and E135's nine arms as E148 saved them'; step 2: 'Megamat's 23 at its four "
             "stages, with E135's nine arms beside'); corrected after step 0's probe identity failed on it and before "
             "any step-1 or step-2 statistic; authorized by disco, the lock's writer",
         replaces=dict(commit='5446173', sha256='8baebc81bfffac2ceacda92aa5906f0341a178847f5e41fa275c99189ffb50c0')),
    dict(revision=2, time='2026-11-29 19:34', host='disco', after_statistics=True,
         ruling='planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 19:28; posted 19:33, from '
                'the text with no E155 result read',
         what="(d)'s 'every setting' read as every setting that keeps a class: megamat's 23 without S (and without any "
              "setting whose identity fails) decide, at the three steps; E135's nine arms stay beside; beside, as a "
              "description, S's shares above the yardstick at the three steps: if S would be 'further' too the note "
              "says so for all 23, if not (d) is marked and not changed; no class, measure, yardstick or outcome text "
              "changes (d_settings stays the 23, judgment 7 stands as written and is read this way)",
         why="ruled after the score ran: (d) is worded in a class; the entry gives S none ('No class for a setting ... "
             "that leaves a band as scored'); the entry and lock read 'the eleven' and (g) the same way; E153 and E154 "
             "decided class-worded outcomes without S; counting S's 'no class' as a miss would make (d) never apply",
         replaces=dict(commit='c897a36', sha256='37f9ccbf4b0f06fd44e782d569c3b20882050628acb1d55824a482118f43b3b8')),)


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
                rule=JUDGMENTS[13], source=CHANCES['source'])


def lock_files() -> Dict[str, Path]:
    r = H.shared_dir() / 'results'
    from experiments import E134_population_baseline as Bp
    d148 = r / 'E148_megamat_other_views' / 'views'
    out = {'e134_lock': H.HERE / 'experiments' / 'E134_lock.json', 'e134_no_step': r / Bp.EXPERIMENT /
           'flies_no_step.csv', 'e154_lock': S4.LOCK_COPY, 'e154_step1_split': r / S4.EXPERIMENT / 'step1_split.csv',
           'e150_lock': r / 'E150_heldout_panels_calyx' / 'lock.json',
           'e150_ladders': r / 'E150_heldout_panels_calyx' / 'part_a_ladders.csv',
           'e148_settings_views': d148 / 'settings.parquet', 'e143_lock': H.HERE / 'experiments' / 'E143_lock.json'}
    for st in STAGES:
        out[f'e148_flies_{st}'] = d148 / f'flies__{st}_megamat_on.parquet'
    vd = r / 'E152_odor_sampling' / 'views'
    for rd in P.HELDOUT_READINGS:
        out[f'e152_parts_{P.safe(rd)}'] = vd / f'parts_{P.safe(rd)}.parquet'
        out[f'e152_flies_{P.safe(rd)}'] = vd / f'flies_{P.safe(rd)}.parquet'
    for w in T_WIRINGS:
        out[f'e134_model_input_{w}'] = model_input_path(w)
    return {k: v for k, v in out.items()}


def model_input_path(wiring: str, panel: str = 'megamat') -> Path:
    from experiments import E134_population_baseline as Bp
    g, m = MODEL_INPUT
    return (H.shared_dir() / 'results' / Bp.EXPERIMENT / 'populations_score' /
            f'{g}__{m}__{wiring}__orn__{panel}__on.parquet')


def lock_contents() -> dict:
    """The lock's contents (the entry's definitions, before any statistic beyond the probe); refuses until the
    planner's ruling on the resampling is set."""
    from experiments import E150_heldout_panels_calyx as E150
    if RESAMPLE_DECIDES not in RESAMPLE_MODES or (RESAMPLE_BESIDE is not None and RESAMPLE_BESIDE not in RESAMPLE_MODES):
        raise RuntimeError("the planner's ruling on the yardstick's resampling is not set (RESAMPLE_DECIDES)")
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, step3_module=STEP3_MODULE, steps45_module=STEPS45_MODULE,
        planner=PLANNER, host=_host(), time=_now(), commits=H.code_commits(), entry=ENTRY,
        resampling=dict(decides=RESAMPLE_DECIDES, beside=RESAMPLE_BESIDE, ruling=RULING, ruling_text=list(RULING_TEXT),
                        supplementary_ruling=SUPPLEMENTARY_RULING, supplementary_text=list(SUPPLEMENTARY_TEXT),
                        decides_text=RESAMPLE_MODE_TEXT[RESAMPLE_DECIDES],
                        beside_text=RESAMPLE_MODE_TEXT.get(RESAMPLE_BESIDE) if RESAMPLE_BESIDE else None,
                        paired_rule=PAIRED_RULE, n_boot=N_BOOT, up_seed=UP_SEED, sources=SOURCES, seeds=seeds()),
        definitions=DEFINITIONS,
        steps={k: dict(up=v.up, down=v.down, kind=v.kind, beside=v.beside) for k, v in STEPS.items()},
        main_steps=list(MAIN_STEPS), soma_outcome_steps=SOMA_OUTCOME_STEPS, before_calyx_steps=list(BEFORE_CALYX_STEPS),
        flies_orn_steps=list(FLIES_ORN_STEPS), class_terms=list(CLASS_TERMS), gating_terms=list(GATING_TERMS),
        term_columns=list(TERM_COLUMNS), megamat_settings=list(MEGAMAT_23), e135_arms=list(E135_ARMS),
        heldout_settings=list(P.SETTINGS), eleven=list(ELEVEN), no_class_band=list(NO_CLASS_BAND),
        choice_set=list(CHOICE_SET), choice_set_without_a1=list(CHOICE_SET_WITHOUT_A1),
        choice_beside=list(CHOICE_BESIDE), d_settings=list(D_SETTINGS), d_beside=list(D_BESIDE),
        probe_one_fly=PROBE_ONE_FLY,
        no_rise=list(NO_RISE),
        dose_ladder=[list(x) for x in DOSE_LADDER], largest_dose=LARGEST_DOSE, end_of_range=list(END_OF_RANGE),
        released_readings=list(RELEASED_READINGS), model_input=list(MODEL_INPUT),
        thresholds=dict(nearer=NEARER, identity_tol=IDENTITY_TOL, probe_tol=PROBE_TOL,
                        probe_range_tol=PROBE_RANGE_TOL),
        identities=IDENTITIES,
        probe=dict(pattern={k: list(v) for k, v in PROBE_PATTERN.items()},
                   steps={k: list(v) for k, v in PROBE_STEPS.items()},
                   strength={k: list(v) for k, v in PROBE_STRENGTH.items()}, orn_v2_strength=list(PROBE_ORN_V2_STRENGTH)),
        classes=CLASSES, outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE, letters_by_part=LETTERS_BY_PART,
        chances=CHANCES, prediction=prediction(), judgments=list(JUDGMENTS), holds=list(HOLDS),
        revisions=list(REVISIONS),
        calls=dict(step3=f'{STEP3_MODULE}: score_step_3(lock) -> dict',
                   steps45=f'{STEPS45_MODULE}: score_steps_4_5(lock) -> dict'),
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
    """Writes the lock (results/.../lock.json and experiments/E155_lock.json, the same bytes), refusing if one exists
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


def part_revise() -> dict:
    """Rewrites the lock with its REVISIONS (both copies, the same bytes): before any step-1 or step-2 statistic, or
    after them only for a revision marked `after_statistics` (a ruling that came after the score ran), and only when
    the last revision is not yet in the written lock."""
    rd = results_dir()
    later = sorted(str(p) for pat in ('step1*', 'step2*', 'classes*', 'provenance_step1*', 'provenance_step2*',
                                      'provenance_score*') for p in rd.glob(pat))
    if not REVISIONS:
        raise RuntimeError('no revision to write')
    if later and not REVISIONS[-1].get('after_statistics'):
        raise PermissionError(f'statistics beyond step 0 exist ({later[:3]}): the lock is not revised')
    old = json.loads(LOCK_COPY.read_text())
    if [r.get('revision') for r in old.get('revisions') or []] == [r['revision'] for r in REVISIONS]:
        print('the lock already holds these revisions: not rewritten', flush=True)
        return old
    lock = lock_contents()
    txt = json.dumps(lock, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    print(f'revised {LOCK_COPY} and {lock_path()}; commit {LOCK_COPY.name}, then rerun step 0', flush=True)
    return lock


def lock_modes(lock: Mapping) -> Tuple[str, Optional[str]]:
    r = lock['resampling']
    return r['decides'], r.get('beside')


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


_key = S4._key


def _diff(a, b) -> float:
    a, b = float(a), float(b)
    if np.isnan(a) and np.isnan(b):
        return 0.0
    return float('inf') if (np.isnan(a) or np.isnan(b)) else abs(a - b)


# ---------------------------------------------------------------------------
# step 0: the identities

def identity_e134() -> pd.DataFrame:
    """E134's 72 no-step rows from the locked populations, and this module's path on its seven steps."""
    from experiments import E134_flies as F
    from kcq import population_fit as PF
    ref_rows = pd.read_csv(lock_files()['e134_no_step'], float_precision='round_trip')
    rows = []
    for up, down in F.STEPS:
        step_label = f'{F.pname(up)} -> {F.pname(down)}'
        x = ref_rows[ref_rows['step'] == step_label]
        if not len(x):
            continue
        fu, _ = F.reading(up)
        fd, _ = F.reading(down)
        od = F.step_odors(up, down)
        s = PF.no_step_score(fu, PF.fly_reference(fd, od, F.edges(len(od)))).as_series()
        mine = yardstick(E134_STEP_NAMES[step_label]) if step_label in E134_STEP_NAMES else None
        for r in x.itertuples():
            rows.append(dict(key=_key('e134', E134_STEP_NAMES.get(step_label, step_label), r.name), kind='locked',
                             step=step_label, name=r.name, here=float(s.get(r.name, np.nan)), e134=float(r.no_step),
                             max_abs_diff=_diff(s.get(r.name, np.nan), r.no_step)))
            if mine is not None and r.name in E134_MINE:
                rows.append(dict(key=_key('e134_mine', E134_STEP_NAMES[step_label], r.name), kind='this path',
                                 step=step_label, name=r.name, here=float(mine[E134_MINE[r.name]]),
                                 e134=float(r.no_step), max_abs_diff=_diff(mine[E134_MINE[r.name]], r.no_step)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_e154() -> pd.DataFrame:
    """E154's step-1 rows against all the flies through this path (the mean over the record's wirings of each wiring's
    terms on the whole panel)."""
    ref = pd.read_csv(lock_files()['e154_step1_split'], float_precision='round_trip')
    ref = ref[ref['against'] == 'all']
    wir = {k: w for k, _, _, _, w in S4._record_names()}
    cols = [c for c in TERM_COLUMNS if c in ref.columns and c not in STRENGTH_PARTS]
    rows = []
    for r in ref.to_dict('records'):
        w = tuple(T_WIRINGS) if r['record'] == 'family' else wir[r['record']]
        t = mean_t_terms(r['reading'], r['name'], w)
        d = max(_diff(t[c], r[c]) for c in cols) if t is not None else float('inf')
        rows.append(dict(key=_key('e154', r['record'], r['reading']), record=r['record'], name=r['name'],
                         reading=r['reading'], n_columns=len(cols), max_abs_diff=d))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


E150_KEYS: Dict[str, str] = {'kc_soma/validation2/on': 'validation2/k', 'kc_soma/cmix/on': 'cmix',
                             'kc_soma/kmix/on': 'kmix', 'kc_soma/apl16/on': 'apl16/on', 'kc_soma/apl16/off': 'apl16/off'}


def identity_e150_dose() -> pd.DataFrame:
    """E150's dose ladder on strength and sharing at the held-out readings and on strength at megamat's stages."""
    lad = pd.read_csv(lock_files()['e150_ladders'])
    lad = lad[lad['ladder'] == 'dose']
    names = [n for n, _ in DOSE_LADDER]
    rows = []
    for r in lad.to_dict('records'):
        rd = r['reading']
        if rd.startswith('megamat/'):
            _, st, view = rd.split('/')
            reading = f'megamat/{st}'
        else:
            k, view = rd.split('|')
            reading = E150_KEYS.get(k)
        if reading is None or view not in ('strength', 'sharing'):
            continue
        vals = json.loads(r['values'])
        here = [float(mean_t_terms(reading, n)[view]) for n in names]
        rows.append(dict(key=_key('e150_dose', reading, view), reading=reading, view=view, here=json.dumps(here),
                         e150=json.dumps(vals), max_abs_diff=max(_diff(a, b) for a, b in zip(here, vals))))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_decomposition() -> pd.DataFrame:
    rows = []
    for n in STEPS:
        y = yardstick(n)
        for q in SHARING_PARTS:
            lhs = y[f'{q}:level'] ** 2 + y[f'{q}:spread'] ** 2 + y[f'{q}:order'] ** 2
            rows.append(dict(key=_key('decomp', n, q), step=n, part=q, max_abs_diff=_diff(lhs, y[f'{q}:error'] ** 2)))
        rows.append(dict(key=_key('decomp', n, 'reading'), step=n, part='at the reading',
                         max_abs_diff=_diff(y['level'] ** 2 + y['pattern'] ** 2, y['sharing'] ** 2)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def settings_of(name: str) -> List[str]:
    """The saved settings read at a step: megamat's 23 (E135's nine arms beside, `megamat_names`), the 27 at the
    held-out somata."""
    return list(MEGAMAT_23) if STEPS[name].down in P.MEGAMAT_READINGS else list(P.SETTINGS)


def released_values(names: Sequence[str] = CHOICE_SET + CHOICE_BESIDE) -> pd.DataFrame:
    """Settings x the released readings and 'together': the mean over T of the wirings' strength errors, each reading
    whole as scored; the mean view's value beside ('<reading>:mean_view')."""
    rows = []
    for n in names:
        rec = dict(name=n)
        for r in RELEASED_READINGS:
            t = mean_t_terms(r, n)
            rec[r] = float(t['strength']) if t is not None else np.nan
            v = setting_parts(None, n, reading=r, odors=P.reading_odors(r))
            if v and len(next(iter(v.values()))) == len(T_WIRINGS):
                mv = {q: _weighted_mean(df) for q, df in v.items()}
                rec[f'{r}:mean_view'] = float(terms([mv], ref_of(r, P.reading_odors(r))).iloc[0]['strength'])
        rec['together'] = float(np.sqrt(np.mean([rec[r] ** 2 for r in RELEASED_READINGS])))
        rows.append(rec)
    return pd.DataFrame(rows).set_index('name')


def identity_probe() -> pd.DataFrame:
    rows = []

    def add(table, what, here, printed, tol):
        d = _diff(here, printed)
        rows.append(dict(key=_key('probe', table, what), table=table, what=what, here=here, printed=printed,
                         max_abs_diff=d, passed=bool(d <= tol)))
    for n, (yd, fam, lo, hi, k, of) in PROBE_PATTERN.items():
        vals = {s: setting_terms(n, s) for s in settings_of(n)}
        pat = pd.Series({s: float(v['pattern']) for s, v in vals.items() if v is not None})
        y = float(yardstick(n)['pattern'])
        add('pattern', f'{n}_yardstick', y, yd, PROBE_TOL)
        add('pattern', f'{n}_family', float(pat['family']), fam, PROBE_TOL)
        add('pattern', f'{n}_lowest', float(pat.min()), lo, PROBE_RANGE_TOL)
        add('pattern', f'{n}_highest', float(pat.max()), hi, PROBE_RANGE_TOL)
        add('pattern', f'{n}_nearer', float((pat < y).sum()), k, 0)
        add('pattern', f'{n}_of', float(len(pat)), of, 0)
    for n, (yd, fam, lo, hi, k, of, own) in PROBE_STEPS.items():
        vals = {s: setting_terms(n, s) for s in settings_of(n)}
        pat = pd.Series({s: float(v['pattern']) for s, v in vals.items() if v is not None})
        y = float(yardstick(n)['pattern'])
        add('steps', f'{n}_yardstick', y, yd, PROBE_TOL)
        add('steps', f'{n}_family', float(pat['family']), fam, PROBE_TOL)
        add('steps', f'{n}_lowest', float(pat.min()), lo, PROBE_RANGE_TOL)
        add('steps', f'{n}_highest', float(pat.max()), hi, PROBE_RANGE_TOL)
        add('steps', f'{n}_nearer', float((pat < y).sum()), k, 0)
        add('steps', f'{n}_of', float(len(pat)), of, 0)
        add('steps', f'{n}_family_own_change', float(own_change_terms(n, 'family')['pattern']), own, PROBE_TOL)
    rv = released_values(list(PROBE_STRENGTH))
    for s, vals in PROBE_STRENGTH.items():
        for c, v in zip(list(RELEASED_READINGS) + ['together'], vals):
            add('strength', f'{s}_{c}', float(rv.loc[s, c]), v, PROBE_TOL)
    add('strength', 'orn_validation2_k', float(yardstick('orn->validation2/k')['strength']), *PROBE_ORN_V2_STRENGTH)
    for st, v in PROBE_ONE_FLY.items():
        loo = loo_reading(f'megamat/{st}', P.reading_odors(f'megamat/{st}'))
        add('one_fly', f'{st}_rms', float(np.sqrt(np.nanmean(loo['pattern'].to_numpy(dtype=float) ** 2))), v,
            PROBE_RANGE_TOL)
        rows.append(dict(key=_key('probe', 'one_fly', f'{st}_mean_beside'), table='one_fly', what=f'{st}_mean_beside',
                         here=float(np.nanmean(loo['pattern'])), printed=v, max_abs_diff=0.0, passed=True))
    return pd.DataFrame(rows)


def part_step0() -> dict:
    """Step 0: the prediction (prediction.json, the lock's) and the identities (step0_identity_*.csv, step0.json)."""
    lock = require_lock()
    commits = H.code_commits()
    t0 = time.time()
    pp = results_dir() / 'prediction.json'
    if not pp.exists():
        _write_json(pp, dict(lock['prediction'], chances=lock['chances'], written=_now(), host=_host(),
                             from_lock=lock.get('sha256')))
    out = {}
    for nm, fn in (('e134', identity_e134), ('e154', identity_e154), ('e150_dose', identity_e150_dose),
                   ('decomposition', identity_decomposition), ('probe', identity_probe)):
        df = fn()
        _write_csv(df, f'step0_identity_{nm}.csv')
        out[nm] = dict(rows=int(len(df)), passed=bool(df['passed'].all()),
                       max_abs_diff=float(df.loc[np.isfinite(df['max_abs_diff']), 'max_abs_diff'].max())
                       if np.isfinite(df['max_abs_diff']).any() else None,
                       failed=df.loc[~df['passed'], 'key'].tolist()[:30])
        print(f'step 0 {nm}: {out[nm]["passed"]} {time.time() - t0:.0f} s', flush=True)
    e154 = pd.read_csv(results_dir() / 'step0_identity_e154.csv')
    no_class = sorted(set(e154.loc[~e154['passed'].astype(bool), 'name']))
    rec = dict(part='step0', identities=out, identity_passed=all(v['passed'] for v in out.values()),
               no_class_settings=no_class, host=_host(), time=_now(), lock_sha256=lock.get('sha256'),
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
# step 1: the yardsticks by term, the flies alone

def loo_terms(name: str, odors: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """One downstream fly against the others: per fly, its parts against the mean of the other flies, in the units as
    scored on the step's odors (index the flies)."""
    return loo_of(reference(name, odors))


def loo_reading(reading: str, odors: Sequence[str]) -> pd.DataFrame:
    """`loo_terms` at a reading on `odors` (the probe's check of (i)'s aggregate)."""
    return loo_of(ref_of(reading, odors))


def loo_of(ref: Ref) -> pd.DataFrame:
    flies = list(next(iter(ref.parts.values())).index)
    rows = []
    for i, f in enumerate(flies):
        others = [j for j in range(len(flies)) if j != i]
        means = {q: _weighted_mean(df.iloc[others]).to_numpy(dtype=float)[None, :] for q, df in ref.parts.items()}
        rows.append(terms([{q: df.iloc[i] for q, df in ref.parts.items()}], ref, means).iloc[0])
    return pd.DataFrame(rows).set_axis(flies, axis=0)


def upstream_terms(name: str) -> pd.DataFrame:
    """Each upstream fly's own parts as the prediction (index the upstream flies)."""
    ups = upstream_fly_views(name)
    return terms(list(ups.values()), reference(name)).set_axis(list(ups), axis=0)


def model_input_views(name: str, wirings: Sequence[str] = T_WIRINGS) -> Optional[Dict[str, pd.Series]]:
    """The model's input read as the ORN stage (DEFINITIONS 'model_input'): the mean view over `wirings` on the step's
    odors; None where the step is not from megamat's ORNs or a file is missing."""
    from data_prep import stage_population_data as D
    from kcq import population_fit as PF
    s = STEPS[name]
    if s.up != 'orn/megamat' or s.down not in P.MEGAMAT_READINGS:
        return None
    vs = []
    for w in wirings:
        p = model_input_path(w)
        if not p.exists():
            return None
        v = pd.read_parquet(p)
        pop = PF.Population.from_criterion(v, float(D.CRITERIA['orn']), name=f'model_input_{w}', named_units=True)
        vs.append(PF.population_views(pop, list(step_odors(name)), parts=list(PARTS)))
    return PF.mean_views(vs)


def part_step1() -> dict:
    """Step 1: per step and term the yardstick read once, its 5 to 95 % interval (both stages resampled), each upstream
    fly as the prediction (mean, least, most), one downstream fly against the others (root mean square over the flies),
    the yardstick in that unit, and the model's input read as the ORN stage with 'outside' (step1_yardsticks.csv); the
    flies' rows (step1_flies.csv); (i) and (j) (step1.json)."""
    lock = require_lock()
    require_step0()
    commits = H.code_commits()
    t0 = time.time()
    rows, frows = [], []
    for n in STEPS:
        y = yardstick(n)
        iv = interval_rows(n)
        up = upstream_terms(n)
        loo = loo_terms(n)
        mi = model_input_views(n)
        mt = terms([mi], reference(n)).iloc[0] if mi is not None else None
        for c in TERM_COLUMNS:
            if c not in y.index:
                continue
            lrms = float(np.sqrt(np.nanmean(loo[c].to_numpy(dtype=float) ** 2)))
            p5, p95 = float(np.nanpercentile(iv[c], 5)), float(np.nanpercentile(iv[c], 95))
            rec = dict(key=_key('yard', n, c), step=n, beside=STEPS[n].beside, term=c, n_odors=len(step_odors(n)),
                       yardstick=float(y[c]), p5=p5, p95=p95, upstream_fly_mean=float(up[c].mean()),
                       upstream_fly_least=float(up[c].min()), upstream_fly_most=float(up[c].max()),
                       one_fly_against_others=lrms, own_unit=float(y[c]) / lrms if lrms > 0 else np.nan)
            if mt is not None:
                v = float(mt[c])
                rec.update(model_input=v, model_input_outside=bool(np.isfinite(v) and (v < p5 or v > p95)))
            rows.append(rec)
        for f, r in loo.iterrows():
            frows.append(dict(key=_key('loo', n, f), step=n, fly=f, side='downstream', **{c: r[c] for c in TERM_COLUMNS
                                                                                         if c in r}))
        for f, r in up.iterrows():
            frows.append(dict(key=_key('up', n, f), step=n, fly=f, side='upstream', **{c: r[c] for c in TERM_COLUMNS
                                                                                      if c in r}))
        print(f'step 1 {n} {time.time() - t0:.0f} s', flush=True)
    df = pd.DataFrame(rows)
    _write_csv(df, 'step1_yardsticks.csv')
    _write_csv(pd.DataFrame(frows), 'step1_flies.csv')
    rec = dict(part='step1', i=letter_i(df), j=letter_j(df), seconds=round(time.time() - t0, 1), host=_host(),
               time=_now(), lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'step1.json', rec)
    provenance('step1', lock, commits)
    return rec


def letter_i(df: pd.DataFrame) -> dict:
    """(i): the yardstick's pattern below one fly against the others at megamat's dendrites, boutons and claws from the
    ORNs, and not below at the somata."""
    x = df[(df['term'] == 'pattern') & df['step'].isin(list(FLIES_ORN_STEPS))].set_index('step')
    by = {n: dict(yardstick=float(x.loc[n, 'yardstick']), one_fly=float(x.loc[n, 'one_fly_against_others']),
                  below=bool(x.loc[n, 'yardstick'] < x.loc[n, 'one_fly_against_others'])) for n in FLIES_ORN_STEPS
          if n in x.index}
    ok = all(by[n]['below'] for n in FLIES_ORN_STEPS[:3]) and not by[FLIES_ORN_STEPS[3]]['below']
    return dict(applies=bool(ok), by=by)


def letter_j(df: pd.DataFrame) -> dict:
    """(j), per term (the supplementary ruling's 4): the model's input outside the yardstick's interval at one megamat
    stage or more from the ORNs, the pattern marking the pattern's classes and strength strength's; a stage and term
    whose yardstick read once lies outside its own interval keeps no class there."""
    x = df[df['term'].isin(list(CLASS_TERMS)) & df['step'].isin(list(FLIES_ORN_STEPS))]
    if 'model_input' not in x or not x['model_input'].notna().any():
        return dict(applies=None, by={}, marked=[])
    x = x[x['model_input'].notna()]
    by = {}
    for r in x.itertuples():
        inside = bool(r.p5 <= r.yardstick <= r.p95)
        by[f'{r.step}|{r.term}'] = dict(model_input=r.model_input, yardstick=r.yardstick, p5=r.p5, p95=r.p95,
                                        yardstick_inside=inside,
                                        outside=bool(r.model_input_outside) if inside else None)
    by_term = {}
    for t in CLASS_TERMS:
        kt = {k: v for k, v in by.items() if k.endswith(f'|{t}')}
        marked = sorted(k.split('|')[0] for k, v in kt.items() if v['outside'])
        by_term[t] = dict(applies=bool(marked), marked=marked,
                          no_class=sorted(k.split('|')[0] for k, v in kt.items() if v['outside'] is None))
    return dict(by=by, by_term=by_term)


# ---------------------------------------------------------------------------
# step 2: the saved settings against the yardsticks

def classes_at(name: str, settings: Sequence[str], modes: Sequence[str], odors: Optional[Sequence[str]] = None,
               n_boot: int = N_BOOT) -> pd.DataFrame:
    """Every setting's value at a step (on the step's odors or `odors`) and its class on each class term under each
    mode, with the control's shares."""
    ref = reference(name, odors)
    Wd, _ = paired_weights(name, n_boot)
    means = ref.means_of(Wd)
    y = yardstick(name, odors)
    ctrl = control_rows(name, n_boot, odors)
    rows = []
    for st in settings:
        v = setting_views(name, st, odors=odors)
        if v is None:
            continue
        val = terms([v], ref).iloc[0]
        res = terms([v], ref, means)
        rec = dict(step=name, name=st, n_odors=len(ref.odors), **{f'value:{c}': float(val[c]) for c in TERM_COLUMNS
                                                                   if c in val},
                   **{f'yardstick:{c}': float(y[c]) for c in CLASS_TERMS + ('level',)})
        for k, m in enumerate(modes):
            ym = yardstick_rows(name, m, n_boot, odors)
            for c in CLASS_TERMS:
                lo, hi = nearer_share(res, ym, c), further_share(res, ym, c)
                cls = 'no class' if st in NO_CLASS_BAND else classify(lo, hi)
                rec.update({f'{m}:{c}:below': lo, f'{m}:{c}:above': hi, f'{m}:{c}:cls': cls,
                            f'{m}:{c}:wording': wording(cls, c) if k == 0 else
                            f'{cls} with both stages redrawn (a description, beside)'})
                if m == 'paired':
                    rec[f'{m}:{c}:control_below'] = nearer_share(ctrl, ym, c)
                    rec[f'{m}:{c}:control_above'] = further_share(ctrl, ym, c)
        if len(modes) > 1:
            for c in CLASS_TERMS:
                rec[f'{c}:modes_differ'] = bool(rec[f'{modes[0]}:{c}:cls'] != rec[f'{modes[1]}:{c}:cls'])
        rows.append(rec)
    return pd.DataFrame(rows)


def wiring_rows(name: str, settings: Sequence[str]) -> pd.DataFrame:
    """Each wiring's own value at a step (beside)."""
    out = []
    for st in settings:
        sp = setting_parts(name, st)
        if not sp or not len(next(iter(sp.values()))):
            continue
        ws = list(next(iter(sp.values())).index)
        t = terms([{q: df.loc[w] for q, df in sp.items()} for w in ws], reference(name))
        for w, (_, r) in zip(ws, t.iterrows()):
            out.append(dict(key=_key('wiring', name, st, w), step=name, name=st, wiring=w,
                            **{c: float(r[c]) for c in ('strength', 'level', 'pattern', 'sharing')}))
    return pd.DataFrame(out)


def loo_parts(name: str) -> List[Tuple[str, Tuple[str, ...]]]:
    """A step's parts with one odor left out (and at a mixture panel the mixture with its dilutions, E152's)."""
    od = step_odors(name)
    out = [(o, tuple(x for x in od if x != o)) for o in od]
    grp = P.mixture_group(STEPS[name].down)
    if grp and any(o in grp for o in od):
        out.append(('mixture', tuple(x for x in od if x not in grp)))
    return out


def loo_classes(name: str, modes: Sequence[str], n_boot: int = N_BOOT) -> pd.DataFrame:
    """The eleven at a step with one odor left out, each part read like the whole from the saved per-pair parts
    restricted to it (JUDGMENTS 5, the ruling's 5)."""
    out = []
    for o, part in loo_parts(name):
        x = classes_at(name, ELEVEN, modes, odors=part, n_boot=n_boot)
        x.insert(1, 'left_out', o)
        out.append(x)
    return pd.concat(out, ignore_index=True)


def _reread_rows() -> pd.DataFrame:
    if 'reread' not in _C:
        import glob
        d = H.shared_dir() / 'results' / S4.EXPERIMENT / 'reread_split'
        fs = sorted(glob.glob(str(d / 'u*.parquet')))
        x = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
        _C['reread'] = x[(x['half'] == P.HALF_ALL) & x['part'].astype(str).str.startswith('loo')]
    return _C['reread']


def loo_heldout(name: str, saved: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """Beside, with no class (the first ruling's item 6.4, the ruling's 5): the eleven at a held-out soma step with one
    odor left out from E154's re-reads, read once: each part's mean over T of the wirings' terms against the yardstick
    on the part (the ORN flies' mean against the re-read's reference), beside the restricted saved part's value against
    its own yardstick on the part (step 2's one-odor-left-out rows, `saved`); an odor is marked (`<term>:marked`) where
    the two fall on opposite sides of the yardstick. The whole panel's read-once side goes beside."""
    s = STEPS[name]
    sv = None if saved is None else saved[saved['step'] == name].set_index(['left_out', 'name'])
    rr = _reread_rows()
    rr = rr[(rr['reading'] == s.down) & rr['wiring'].isin(list(T_WIRINGS))]
    out = []
    whole_y = yardstick(name)
    for lab, part in P.leave_one_out(s.down):
        if any(o not in set(source_odors(s.up)) for o in part):
            continue
        rref = S4.reread_reference(s.down, part)
        ref = Ref(parts={}, mean={q: rref.mean[q] for q in PARTS if q in rref.mean},
                  units={q: float(rref.one_fly[q]) for q in PARTS if q in rref.one_fly}, flies=list(rref.flies),
                  odors=tuple(part))
        y = terms([yardstick_views(name, odors=part)], ref).iloc[0]
        x = rr[rr['part'].astype(str) == f'loo:{lab}']
        for st in ELEVEN:
            z = x[x['name'] == st]
            if len(z) != len(T_WIRINGS):
                out.append(dict(step=name, left_out=lab, name=st, read=False))
                continue
            whole = mean_t_terms(s.down, st)
            if whole is None:
                out.append(dict(step=name, left_out=lab, name=st, read=False))
                continue
            rec = dict(step=name, left_out=lab, name=st, read=True, n_odors=len(part))
            for c in CLASS_TERMS:
                v = float(z[c].mean())
                side = _side(v, float(y[c]))
                wv = float(whole[c])
                wside = _side(wv, float(whole_y[c]))
                rec.update({f'value:{c}': v, f'yardstick:{c}': float(y[c]), f'{c}:side': side,
                            f'{c}:whole_side': wside})
                if sv is not None and (lab, st) in sv.index:
                    pv, py = float(sv.loc[(lab, st), f'value:{c}']), float(sv.loc[(lab, st), f'yardstick:{c}'])
                    ps = _side(pv, py)
                    rec.update({f'saved_part_value:{c}': pv, f'saved_part_yardstick:{c}': py,
                                f'{c}:saved_part_side': ps,
                                f'{c}:marked': bool({side, ps} == {'below', 'above'})})
            out.append(rec)
    return pd.DataFrame(out)


def _side(v: float, y: float) -> str:
    return 'below' if v < y else ('above' if v > y else 'tie')


def rereads_beside(saved: pd.DataFrame, steps: Sequence[str] = ('orn->validation2/k', 'orn->cmix', 'orn->kmix')
                   ) -> pd.DataFrame:
    """E154's re-reads beside at the held-out soma steps (`loo_heldout`, against step 2's one-odor-left-out rows)."""
    rr = pd.concat([loo_heldout(n, saved).assign(source="E154's re-reads, read once, beside, no class")
                    for n in steps], ignore_index=True)
    rr['key'] = [_key('reread', a, b, c) for a, b, c in zip(rr['step'], rr['left_out'], rr['name'])]
    return rr


def part_step2_beside() -> dict:
    """The two descriptions of step 2 again, as the first ruling words them (item 6.2: the released panels' choice's
    distance from the yardstick at validation2's six in step 2's reading; item 6.4: E154's re-reads marked per odor
    against the restricted saved parts): step2_released.json and step2_loo_rereads.csv rewritten from step 2's own
    step2_loo.csv; no class is computed or changed."""
    lock = require_lock()
    require_step0()
    commits = H.code_commits()
    lo = pd.read_csv(results_dir() / 'step2_loo.csv')
    rr = rereads_beside(lo)
    _write_csv(rr, 'step2_loo_rereads.csv')
    rel = released_part()
    _write_json(results_dir() / 'step2_released.json', rel)
    marked = {}
    for c in CLASS_TERMS:
        col = f'{c}:marked'
        if col in rr:
            x = rr[rr[col].fillna(False).astype(bool)]
            marked[c] = {f'{a}|{b}': sorted(g['left_out']) for (a, b), g in x.groupby(['step', 'name'])}
    rec = dict(part='step2_beside', marked=marked, together=rel['together'], host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'step2_beside.json', rec)
    provenance('step2_beside', lock, commits)
    return rec


def released_choice(values: pd.DataFrame, names: Sequence[str] = CHOICE_SET) -> dict:
    """The released panels' choice on strength (a description; no setting is chosen): per reading and together, the
    setting with the lowest value among `names`."""
    v = values.loc[[n for n in names if n in values.index]]
    out = {r: str(v[r].idxmin()) for r in list(RELEASED_READINGS) + ['together']}
    return out


def released_resamples(n_boot: int = N_BOOT, names: Sequence[str] = CHOICE_SET) -> pd.DataFrame:
    """On E143's resamples of the three readings' flies (one index b), each setting's values (the mean over T of the
    wirings' strength errors against the resampled mean, the units as scored) and the choice per reading and
    together: one row per resample."""
    per = {}
    for r in RELEASED_READINGS:
        ref = ref_of(r, P.reading_odors(r))
        W = weights_of(draws_of(r, n_boot), len(source_flies(r)))
        means = ref.means_of(W)
        vals = {}
        for n in names:
            sp = setting_parts(None, n, reading=r, odors=P.reading_odors(r))
            ws = list(next(iter(sp.values())).index)
            vals[n] = np.mean([terms([{q: df.loc[w] for q, df in sp.items()}], ref, means)['strength'].to_numpy()
                               for w in ws], axis=0)
        per[r] = pd.DataFrame(vals)
    tog = np.sqrt(np.mean([per[r].to_numpy() ** 2 for r in RELEASED_READINGS], axis=0))
    per['together'] = pd.DataFrame(tog, columns=list(names))
    return pd.DataFrame({r: per[r].idxmin(axis=1) for r in per})


def released_part(n_boot: int = N_BOOT) -> dict:
    """Step 2, beside: the released panels' choice with its shares, where it lies along the dose, its distance from
    the yardstick at validation2's six, its classes as scored and at the mixtures and megamat's stages (step 2's)."""
    vals = released_values()
    choice = released_choice(vals)
    rs = released_resamples(n_boot)
    shares = {r: rs[r].value_counts(normalize=True).to_dict() for r in rs.columns}
    tog = choice['together']
    cc = choice_class(shares['together'], tog)
    choice_wo = released_choice(vals, CHOICE_SET_WITHOUT_A1)
    rs_wo = released_resamples(n_boot, CHOICE_SET_WITHOUT_A1)
    shares_wo = {r: rs_wo[r].value_counts(normalize=True).to_dict() for r in rs_wo.columns}
    cc_wo = choice_class(shares_wo['together'], choice_wo['together'])
    beside_wo = dict(choice=choice_wo, shares=shares_wo,
                     together=dict(choice=choice_wo['together'], **cc_wo,
                                   dose=dict(DOSE_LADDER).get(choice_wo['together'])))
    dose = dict(DOSE_LADDER).get(tog)
    yv2 = float(yardstick('orn->validation2/k')['strength'])
    # the distance from the yardstick at validation2's six is step 2's reading (the first ruling's item 6.2): the
    # choice's mean view over T on the yardstick's odors against the fixed yardstick; the mean over T of the wirings'
    # values (the choice's own reading) beside
    v2_mean_view = float(setting_terms('orn->validation2/k', tog)['strength'])
    rec = {cr.panel_name: cr.cls_scored for cr in S4.class_records()}
    return dict(values=vals.reset_index().to_dict('records'), choice=choice, shares=shares,
                together=dict(choice=tog, **cc, dose=dose,
                              v2_minus_yardstick=v2_mean_view - yv2, v2_mean_view=v2_mean_view,
                              v2_minus_yardstick_mean_over_t=float(vals.loc[tog, 'validation2/k']) - yv2,
                              v2_yardstick=yv2, cls_scored=rec.get(tog)),
                k=cc['k'], without_a1=beside_wo,
                k_marked=bool(cc['k'] != cc_wo['k'] or tog != choice_wo['together']))


def choice_class(shares: Mapping[str, float], choice: str) -> dict:
    """The choice together: 'a near-tie' if no setting is the choice on NEARER or more of the resamples, 'at an end of
    the range' if it is in END_OF_RANGE; (k) if either."""
    best = max(shares.values()) if shares else 0.0
    near_tie, end = bool(best < NEARER), bool(choice in END_OF_RANGE)
    return dict(share=float(shares.get(choice, 0.0)), best_share=float(best), near_tie=near_tie, end_of_range=end,
                k=bool(near_tie or end))


def part_step2() -> dict:
    """Step 2: every saved setting at every step against its yardstick (step2_settings.csv, with E135's nine arms
    beside at megamat), each wiring's value (step2_wirings.csv), the eleven with one odor left out (step2_loo.csv), and
    the released panels' choice (step2_released.json, step2_released_resamples.csv)."""
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    dec, bes = lock_modes(lock)
    modes = [dec] + ([bes] if bes else [])
    t0 = time.time()
    no_class = set(s0.get('no_class_settings') or [])
    rows, wrows, lrows, rrows, pending = [], [], [], [], []
    for n in STEPS:
        names = settings_of(n) + ([a for a in E135_ARMS if a not in MEGAMAT_23]
                                  if STEPS[n].down in P.MEGAMAT_READINGS else [])
        x = classes_at(n, names, modes)
        for c in CLASS_TERMS:
            for m in modes:
                bad = x['name'].isin(list(no_class))
                x.loc[bad, f'{m}:{c}:cls'] = 'no class'
                x.loc[bad, f'{m}:{c}:wording'] = 'no class'
        s1 = json.loads((results_dir() / 'step1.json').read_text()) if (results_dir() / 'step1.json').exists() else {}
        for c in CLASS_TERMS:
            jt = ((s1.get('j') or {}).get('by_term') or {}).get(c) or {}
            x[f'{c}:yardstick_is_the_readings'] = n in set(jt.get('marked') or [])
        x['beside'] = STEPS[n].beside
        x['e135_arm'] = x['name'].isin(list(E135_ARMS))
        x['key'] = [_key('setting', n, s) for s in x['name']]
        rows.append(x)
        wrows.append(wiring_rows(n, names))
        if not STEPS[n].beside:
            if STEPS[n].down in P.MEGAMAT_READINGS:
                lrows.append(loo_classes(n, modes).assign(source="E148's parts"))
            else:
                lrows.append(loo_classes(n, modes).assign(source="E152's parts"))
                pending.append(n)
        print(f'step 2 {n} {time.time() - t0:.0f} s', flush=True)
    st = pd.concat(rows, ignore_index=True)
    _write_csv(st, 'step2_settings.csv')
    _write_csv(pd.concat(wrows, ignore_index=True), 'step2_wirings.csv')
    lo = pd.concat(lrows, ignore_index=True)
    lo['key'] = [_key('loo', a, b, c) for a, b, c in zip(lo['step'], lo['left_out'], lo['name'])]
    _write_csv(lo, 'step2_loo.csv')
    _write_csv(rereads_beside(lo, pending), 'step2_loo_rereads.csv')
    rel = released_part()
    _write_json(results_dir() / 'step2_released.json', rel)
    rec = dict(part='step2', modes=modes, n_rows=int(len(st)), seconds=round(time.time() - t0, 1), host=_host(),
               time=_now(), lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'step2.json', rec)
    provenance('step2', lock, commits)
    return rec


# ---------------------------------------------------------------------------
# the score

def my_letters(st: pd.DataFrame, s1: Mapping, rel: Mapping, s0: Mapping, mode: str) -> dict:
    """(a) to (c), (d), (g), (i), (j), (k), (l) under the deciding mode."""
    def nearer(step_name, term, names):
        x = st[(st['step'] == step_name) & st['name'].isin(list(names))]
        return sorted(x.loc[x[f'{mode}:{term}:cls'] == 'nearer than no step', 'name'])
    eleven = [n for n in ELEVEN if n not in NO_CLASS_BAND]
    mega = nearer(SOMA_OUTCOME_STEPS['megamat'], 'pattern', eleven)
    held = {k: nearer(SOMA_OUTCOME_STEPS[k], 'pattern', eleven) for k in ('validation2', 'cmix')}
    any_held = any(held.values())
    first = 'c' if any_held else ('a' if mega else 'b')
    # (d) on the settings that keep a class (the lock's revision 2): the 23 without S and without any whose identity
    # failed; S's shares above the yardstick beside, the note for all 23 if S would be further too, else (d) marked
    no_cls = set(NO_CLASS_BAND) | set(s0.get('no_class_settings') or [])
    d_names = [n for n in D_SETTINGS if n not in no_cls]
    d_by, d_beside, s_above = {}, {}, {}
    for n in BEFORE_CALYX_STEPS:
        x = st[(st['step'] == n) & st['name'].isin(d_names)]
        d_by[n] = dict(further=int((x[f'{mode}:pattern:cls'] == 'further than no step').sum()), of=int(len(x)))
        z = st[(st['step'] == n) & st['name'].isin(list(D_BESIDE))]
        d_beside[n] = dict(zip(z['name'], z[f'{mode}:pattern:cls']))
        for nm in sorted(no_cls & set(D_SETTINGS)):
            w = st[(st['step'] == n) & (st['name'] == nm)]
            s_above.setdefault(nm, {})[n] = float(w[f'{mode}:pattern:above'].iloc[0]) if len(w) else float('nan')
    d = all(v['further'] == v['of'] and v['of'] > 0 for v in d_by.values())
    without_class_further = all(all(v >= NEARER for v in by.values()) for by in s_above.values())
    d_all_23 = bool(d and without_class_further)
    d_marked = bool(d and not without_class_further)
    g_x = st[(st['step'] == 'orn->validation2/k') & st['name'].isin(list(P.SETTINGS))]
    g_near = sorted(g_x.loc[g_x[f'{mode}:strength:cls'] == 'nearer than no step', 'name'])
    jt = (s1.get('j') or {}).get('by_term') or {}
    return dict(first=first, megamat_nearer=mega, heldout_nearer=held, d=d, d_by=d_by, d_beside=d_beside,
                d_settings=d_names, d_without_class_above=s_above, d_all_23=d_all_23, d_marked=d_marked, g=not g_near,
                g_nearer=g_near, g_beside={'E141:S_inhadd1000': 'no class (leaves a band)'},
                i=(s1.get('i') or {}).get('applies'), j_pattern=(jt.get('pattern') or {}).get('applies'),
                j_strength=(jt.get('strength') or {}).get('applies'), j=jt, k=bool(rel.get('k')),
                k_marked=bool(rel.get('k_marked')), l=not bool(s0.get('identity_passed', True)))


def outcome_text(letter: str) -> str:
    """An outcome's text; (j) and (f) per term ('j_pattern', 'f_strength', ...)."""
    if letter[:2] in ('j_', 'f_'):
        return f"{OUTCOMES[letter[0]]} On {TERM_LABELS[letter[2:]]}."
    return OUTCOMES[letter]


TERM_LABELS: Dict[str, str] = {'pattern': 'the pattern of sharing', 'strength': 'strength by odor'}


def part_score() -> dict:
    """The classes and outcomes: mine from steps 0 to 2, hal's `score_step_3(lock)` ((f)) and viki's
    `score_steps_4_5(lock)` ((e), (h)) where they exist (why recorded where not)."""
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    dec, bes = lock_modes(lock)
    st = pd.read_csv(results_dir() / 'step2_settings.csv')
    s1 = json.loads((results_dir() / 'step1.json').read_text())
    rel = json.loads((results_dir() / 'step2_released.json').read_text())
    ml = my_letters(st, s1, rel, s0, dec)
    beside = my_letters(st, s1, rel, s0, bes) if bes else None
    parts, waits = {}, {}
    for key, mod, fn in (('step3', STEP3_MODULE, 'score_step_3'), ('steps45', STEPS45_MODULE, 'score_steps_4_5')):
        if not (H.HERE / mod).exists():
            waits[key] = f'{mod} is not in this checkout yet'
            continue
        try:
            import importlib
            parts[key] = getattr(importlib.import_module(mod[:-3].replace('/', '.')), fn)(lock)
        except Exception as e:          # the other hosts' parts; recorded, this module's letters stand
            waits[key] = f'{type(e).__name__}: {e}'
    hal = list((parts.get('step3') or {}).get('outcomes') or [])
    viki = list((parts.get('steps45') or {}).get('outcomes') or [])
    beside_l = []
    for x in 'defghijkl':
        if x == 'j':
            beside_l += [f'j_{t}' for t in CLASS_TERMS if ml.get(f'j_{t}')]
        elif x == 'f':
            beside_l += [y for y in ('f', 'f_pattern', 'f_strength') if y in hal]
        elif (x in 'dgikl' and ml.get(x)) or (x in 'eh' and x in viki):
            beside_l.append(x)
    letters = [ml['first']] + beside_l
    rec = dict(mine=ml, mine_beside_mode=beside, modes=dict(decides=dec, beside=bes), step3=parts.get('step3'),
               steps45=parts.get('steps45'), waits=waits, first_of_a_to_c=ml['first'], outcomes=letters,
               outcome_text={x: outcome_text(x) for x in letters}, time=_now(), host=_host(),
               lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'classes.json', rec)
    provenance('score', lock, commits)
    return dict(outcomes=letters, first=ml['first'], waits=waits)


PARTS_CLI: Tuple[str, ...] = ('lock', 'revise', 'step0', 'step1', 'step2', 'step2_beside', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

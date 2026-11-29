#!/usr/bin/env python3
"""E152's part C, the planted partial panels: E137's two rules for partial panels read on complete panels dealt at
random into partial ones, against the complete panel's reading (experiment_priorities.md, E152, design step 7 "Part C,
step 6", the class "recovers the complete panel" and outcome (i); the lock experiments/E152_lock.json). viki's part C;
code by an Opus code subagent of viki's session (claude-opus-5-5, xhigh). No simulation, no fit and no re-read:
everything is read from the saved as-scored per-odor strength parts.

What it reads.
- The readings: the lock's deal readings ('validation2/k', 'megamat/kc_soma', 'apl16/on', 'apl16/off'), each with
  E152's `deals(reading, anchors='panel')` (the verdict) and `deals(reading, anchors='seeded')` (beside), 200 each,
  checked against the lock's sha256 of the deals (`check_deals`, the structure of E152's `draws_record`).
- The source: the as-scored strength parts ('strength/rate', 'strength/mean') of the flies (flies x odors) and of every
  saved setting on the T wirings ((setting, wiring) x odors), read once on the whole panel. At the held-out somata
  E150's views (results/E150_heldout_panels_calyx/views/parts.parquet and flies__<key>.parquet; E150's reading as
  scored, at validation2's six all 20 flies setting the curve and the noise); at megamat's somata E148's settings views
  (cell 'settings', reading 'all') through E152's `megamat_table`. `strength_parts(reading, source=...)` switches
  either to E152's `table_of` ('table_of': part A's views at the held-out somata once disco's views run has written
  them) or to this module's own loaders ('own'); DEFAULT_SOURCE gives the default per panel.
- Why the saved parts suffice. E137's two rules (kcq.population_fit's `partial_reference` and `reference_views`) act on
  each fly's and the model's raw per-odor response rates and mean responses, and both are invariant to one factor per
  row: the anchor rule divides a row by its mean over the anchors; the scale per fly is fitted per fly (its fixed point
  holds the scaled rows, whatever factor a row starts with); the model's reading under it is its least-squares scale
  onto the flies' mean. The as-scored multiples are the raw values with one factor per row, so they read the same; the
  tests prove the identity on synthetic populations to 1e-12 under both rules.

A deal's reading under a rule ('anchor' or 'fly_scale', kcq.population_fit's PARTIAL_RULES): each fly is given its
set's odors (the others NaN); its as-scored strength parts are masked so; the rule is applied as `partial_reference`
applies it (anchor: each fly's row over its mean on the deal's three anchors; fly_scale: `_fit_scales`); the
reference (each part's mean and one-fly unit over all the reading's odors) by `_reference_from_parts` on the masked,
ruled table; each model row read by the rule as `reference_views` reads a model (anchor: over its mean on the anchors;
fly_scale: x (x.mu) / (x.x) over the entries the flies define) and scored with `score_rows` (its view_strength). A
setting's value is the mean over the four T wirings of its strength error (E150's rule: NaN unless all four are read).
The complete panel's reading is the same saved parts with every fly given every odor, as scored (strength a multiple
of the mean over all the reading's odors, the panel's own units).

The class and the outcome (the lock's): "recovers the complete panel" (a rule, per reading and set of settings): the ρ
between the rule's reading of a deal and the complete panel's, over the set's settings, is 0.8 or more at the median
deal and 0.5 or more on 95 % of the deals (the lock's recovers_median, recovers_min and recovers_share); classed at
validation2's six with the panel's anchors (paa, PEA, guai) over the nine settings at pn_inhadd 1000, a description
everywhere else. Outcome (i), at the classed reading: 'one: anchor' or 'one: fly_scale' (one rule recovers, the other
does not: (i) holds), 'both' or 'neither'.

Beside each deal reading: the family's level (the family's strength value under the rule minus its complete value) and
"reads the calyx" (E150's decided over the nine across the reading's splits of its flies, read once from the saved
parts: a description).

The readings where the entry and the lock are silent (JUDGMENTS), fixed here before any part C statistic. Outputs
(results/E152_odor_sampling/, written only by `score_part_c`): part_c_deals.csv, part_c_summary.csv,
part_c_complete.csv, part_c_identities.csv, part_c_classes.json, provenance_part_c.json; every table has a `key` column
of plain ASCII row names (e.g. 'validation2_k__panel__anchor__inhadd1000').

Usage (from the repository root, with -m; part C's statistics wait for disco's step 0):
    ./venv/bin/python -u -m experiments.E152_planted_panels --part identities   # prints the identities, writes nothing
    OMP_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E152_planted_panels --part c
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

from experiments import E150_heldout_panels_calyx as E150
from experiments import E152_odor_sampling as E152
from kcq import harness as H
from kcq import population_fit as PF

PART = 'part_c'
SCRIPT = E152.PART_C_MODULE
AUTHOR = "viki's part C; code by an Opus code subagent of viki's session (claude-opus-5-5, xhigh)"
RULES: Tuple[str, ...] = tuple(PF.PARTIAL_RULES)            # ('anchor', 'fly_scale')
ANCHOR_MODES: Tuple[str, ...] = ('panel', 'seeded')
STRENGTH_PARTS: Tuple[str, ...] = ('strength/rate', 'strength/mean')
T_WIRINGS: Tuple[str, ...] = E150.T_WIRINGS
NINE, ALL = E152.NINE, 'all'
SET_NAMES: Tuple[str, ...] = (NINE, ALL)
FAMILY = 'family'
CLASSED = ('validation2/k', 'panel', NINE)                   # where "recovers the complete panel" is a class
CALYX_SET = NINE                                             # "reads the calyx" is decided over the nine
NO_CALYX_READINGS: Tuple[str, ...] = ('megamat/kc_soma',)    # lock judgment 11: not read at megamat
SOURCES: Tuple[str, ...] = ('own', 'table_of')
DEFAULT_SOURCE: Dict[str, str] = {'megamat': 'table_of', 'heldout': 'own'}
DIRS: Dict[str, Path] = {}       # 'e150_views', 'e148_views' in tests

JUDGMENTS: Tuple[str, ...] = (
    "Part C's readings where the entry and the lock are silent, fixed before any part C statistic:",
    "1. The source: the saved as-scored strength parts, read once on the whole panel, no re-read (the module "
    "docstring: both rules are invariant to one factor per row, so the as-scored multiples read as the raw values do). "
    "At the held-out somata E150's views (E150's reading as scored; at validation2's six all 20 flies set the curve and "
    "the noise), at megamat's somata E148's settings views (reading 'all'); E152's `table_of` is the switchable source.",
    "2. A deal's anchors are its three (E152's `deals`), passed to the rule explicitly, also where another odor happens "
    "to be given to every set.",
    "3. The complete panel's reading is as scored: every fly given every odor, strength a multiple of the mean over all "
    "the reading's odors, the panel's own units; its values reproduce E150's 'all' rows (E148's at megamat).",
    "4. A setting's value is the mean over the four T wirings of its strength error, NaN unless all four are read and "
    "finite (E150's rule).",
    "5. ρ is E150's `_rho` (Spearman over the settings both readings define; NaN with fewer than three or a constant "
    "side), between a deal's values and the complete panel's, over the nine and over all the saved settings (the 27 at "
    "the held-out somata; at megamat's somata those of the 27 saved there, E149's five picks missing).",
    "6. 'Recovers the complete panel': the median ρ over the deals with a finite ρ is 0.8 or more, and the share of all "
    "200 deals with a ρ of 0.5 or more is 0.95 or more (a deal whose ρ is undefined counts as below). Classed at "
    "validation2's six with the panel's anchors over the nine; every other row (the seeded anchors, all the saved "
    "settings, the other readings) a description.",
    "7. Outcome (i) from the two classed rows: 'one: <rule>' when exactly one rule recovers ((i) holds), 'both' or "
    "'neither' otherwise. A reading whose identity fails (11) gets no class and (i) is then not read.",
    "8. The family's level: the family's strength value under the rule on a deal minus its complete value; the median "
    "and the 5th and 95th percentiles over the deals.",
    "9. 'Reads the calyx' on a deal: E150's decided (0.8 at the median split, 0.5 at the least: the minimum, or the 5th "
    "percentile with more than 35 splits) over the nine, across the reading's splits of its flies (E152's "
    "`fly_splits`). Each half is read as E151's all-20 path reads one (the entry: part C is on E137's two rules as that "
    "path applies them): the deal's reference subset to the half's flies (kcq.population_fit's `subset_reference(full, "
    "half, keep_units=True)`), each fly with the odors the deal gave it, the deal's fly scales (fly_scale) and the "
    "deal's one-fly units kept; the model read against the half's mean as `reference_views` reads a model against that "
    "subset reference (the anchor rule per row on the deal's anchors; the scale per fly fitted onto the half's mean). "
    "It is read once from the saved parts (the model as scored by all the flies), so it is a description, not E150's "
    "own reading of each half. Over all the saved settings beside. Beside it, labelled 'refit' (decided_refit, "
    "median_refit, least_refit): the scale per fly refitted on each half's flies alone (under the anchor rule the two "
    "coincide). Not read at megamat (lock judgment 11). (A brief before any statistic had the refit as the verdict's "
    "half; it was corrected to the entry's path before any part C statistic.)",
    "10. The complete panel's 'reads the calyx' is E150's class as scored (part_a_classes.json: strength over the nine, "
    "each half by its own reading); beside it the complete panel's decided read once from the same saved parts (each "
    "half of the as-scored flies against its own mean in all the flies' units), the like-for-like comparison for the "
    "deals'.",
    "11. The identities, per reading: the complete reading against E150's saved strength values (errors.parquet, "
    "reading 'all', the mean over T) at the held-out somata, and at megamat's somata against E148's (beside_settings.csv "
    "soma_strength for E143's settings, and E148's own side path for every saved setting); and a deal with every fly "
    "given every odor, read under the anchor rule with every odor an anchor, against the complete reading. Each passes "
    "at the lock's identity_tol (1e-12) on the largest absolute difference over the settings both define; a reading "
    "whose identity fails gets no class.",
    "12. Part C's statistics wait for disco's step 0: `score_part_c` refuses before a step-0 output exists in "
    "results/E152_odor_sampling/.",
)


# ---------------------------------------------------------------------------
# the source: the saved as-scored strength parts

Parts = namedtuple('Parts', 'reading flies odors fly model rows source')
"""A reading's as-scored strength parts: `flies` (E152's `reading_flies` order), `odors` (`reading_odors`), `fly` (per
part a flies x odors array), `model` (per part a rows x odors array), `rows` (a list of (setting, wiring) on T, the
settings in the lock's order), `source`."""


def _panel_kind(reading: str) -> str:
    return 'megamat' if E152.READINGS[reading].panel == 'megamat' else 'heldout'


def e150_views() -> Path:
    return Path(DIRS['e150_views']) if 'e150_views' in DIRS else \
        H.shared_dir() / 'results' / E150.EXPERIMENT / 'views'


def e148_views() -> Path:
    return Path(DIRS['e148_views']) if 'e148_views' in DIRS else \
        H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'views'


def _table_from_long(flies: pd.DataFrame, model: pd.DataFrame, reading: str) -> E152.Table:
    """E152's Table (strength parts only, half 'all') from long tables: `flies` (part, fly, entry, value), `model`
    (name, wiring, part, entry, value)."""
    fp, mp = {}, {}
    order = list(dict.fromkeys(flies['fly'].astype(str)))
    for q in STRENGTH_PARTS:
        f = flies[flies['part'].astype(str) == q]
        if not len(f):
            continue
        entries = list(dict.fromkeys(f['entry'].astype(str)))
        fp[q] = f.assign(fly=f['fly'].astype(str), entry=f['entry'].astype(str)).pivot(
            index='fly', columns='entry', values='value').reindex(index=order, columns=entries).astype(float)
        m = model[model['part'].astype(str) == q]
        m = pd.DataFrame(dict(name=m['name'].astype(str), wiring=m['wiring'].astype(str), half=E152.HALF_ALL,
                              entry=m['entry'].astype(str), value=m['value'].astype(float)))
        mp[q] = m.pivot_table(index=['name', 'wiring', 'half'], columns='entry', values='value', aggfunc='first',
                              dropna=False).reindex(columns=entries).astype(float)
    rows = next(iter(mp.values())).index
    return E152.Table(fly_parts=fp, model_parts=mp, rows=rows, flies=order, odors=E152.reading_odors(reading))


def own_table(reading: str) -> E152.Table:
    """This module's loader: E150's views at the held-out somata (key E152.READINGS[reading].key, every saved setting
    on T, its reading as scored) or E148's settings views at megamat's somata (cell 'settings', reading 'all', eval -1),
    as E152's Table with the strength parts only."""
    rd = E152.READINGS[reading]
    flt = [('part', 'in', list(STRENGTH_PARTS))]
    if _panel_kind(reading) == 'megamat':
        d = e148_views()
        m = pd.read_parquet(d / 'settings.parquet', filters=[('stage', '==', rd.stage), ('reading', '==', 'all')] + flt)
        m = m[(m['cell'].astype(str) == 'settings') & (m['eval'] == -1)]
        f = pd.read_parquet(d / f'flies__{rd.stage}_megamat_on.parquet')
    else:
        d = e150_views()
        m = pd.read_parquet(d / 'parts.parquet', filters=[('key', '==', rd.key)] + flt)
        f = pd.read_parquet(d / f"flies__{rd.key.replace('/', '_')}.parquet")
    return _table_from_long(f, m, reading)


def strength_parts(reading: str, source: Optional[str] = None, names: Optional[Sequence[str]] = None) -> Parts:
    """A reading's as-scored strength parts on the T wirings, from `source` ('own' this module's loaders, 'table_of'
    E152's; default DEFAULT_SOURCE by panel): the flies in `reading_flies` order, the odors in `reading_odors` order,
    the rows (setting, wiring) of `names` (default E152's SETTINGS) that are saved, in that order and T's."""
    source = source or DEFAULT_SOURCE[_panel_kind(reading)]
    if source not in SOURCES:
        raise ValueError(f'{source=}; one of {SOURCES}')
    t = own_table(reading) if source == 'own' else E152.table_of(reading)
    flies = [str(f) for f in E152.reading_flies(reading)]
    odors = list(E152.reading_odors(reading))
    names = list(E152.SETTINGS if names is None else names)
    fly, model, rows = {}, {}, None
    for q in STRENGTH_PARTS:
        F = t.fly_parts[q]
        if set(map(str, F.index)) != set(flies) or not set(odors) <= set(map(str, F.columns)):
            raise ValueError(f'{reading} {q}: the saved flies or odors are not the reading\'s')
        fly[q] = F.set_axis([str(i) for i in F.index], axis=0).reindex(index=flies, columns=odors).to_numpy(float)
        M = t.model_parts[q]
        M = M[M.index.get_level_values('half').astype(str) == E152.HALF_ALL]
        M = M.set_axis(pd.MultiIndex.from_arrays([M.index.get_level_values('name').astype(str),
                                                  M.index.get_level_values('wiring').astype(str)]), axis=0)
        have = set(M.index)
        if rows is None:
            rows = [(n, w) for n in names for w in T_WIRINGS if (n, w) in have]
        model[q] = M.reindex(index=pd.MultiIndex.from_tuples(rows), columns=odors).to_numpy(float)
    return Parts(reading=reading, flies=tuple(flies), odors=tuple(odors), fly=fly, model=model, rows=list(rows),
                 source=source)


def saved_names(parts: Parts, names: Sequence[str]) -> List[str]:
    """The settings of `names` saved on all four T wirings."""
    have = {}
    for n, w in parts.rows:
        have.setdefault(n, set()).add(w)
    return [n for n in names if have.get(n, set()) >= set(T_WIRINGS)]


# ---------------------------------------------------------------------------
# the rules on the saved parts

def _row_mean(X: np.ndarray, idx: Sequence[int], nan_aware: bool) -> np.ndarray:
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.nanmean(X[:, list(idx)], axis=1) if nan_aware else np.mean(X[:, list(idx)], axis=1)


def rule_flies(X: np.ndarray, given: np.ndarray, rule: str, anchor_idx: Sequence[int], part: str = '') -> np.ndarray:
    """A flies x odors table of an as-scored strength part, masked to the odors each fly was given (`given`), under a
    rule as `partial_reference` applies it: 'anchor' each row over its (NaN-aware) mean on the anchors (NaN where not
    positive), 'fly_scale' each row times its `_fit_scales` scale; None the masked table as it is."""
    Xm = np.where(given, X, np.nan)
    if rule is None:
        return Xm
    if rule == 'anchor':
        m = _row_mean(Xm, anchor_idx, nan_aware=True)
        s = np.where(np.isfinite(m) & (m > 0), 1.0 / m, np.nan)
    elif rule == 'fly_scale':
        s = PF._fit_scales(Xm, part)
    else:
        raise ValueError(f'unknown rule {rule!r}; one of {RULES}')
    return Xm * s[:, None]


def rule_model(M: np.ndarray, rule: Optional[str], anchor_idx: Sequence[int], mu: np.ndarray) -> np.ndarray:
    """Model rows x odors of an as-scored strength part read by a rule as `reference_views` reads a model: 'anchor'
    each row over its mean on the anchors (NaN rows where it is not positive or undefined), 'fly_scale' each row times
    its least-squares scale onto the flies' mean `mu` over the entries both define; None as scored."""
    if rule is None:
        return M
    if rule == 'anchor':
        m = _row_mean(M, anchor_idx, nan_aware=False)
        ok = np.isfinite(m) & (m > 0)
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.where(ok[:, None], M / np.where(ok, m, 1.0)[:, None], np.nan)
    if rule == 'fly_scale':
        ok = np.isfinite(M) & np.isfinite(mu)[None, :]
        num = np.where(ok, M * np.where(np.isfinite(mu), mu, 0.0)[None, :], 0.0).sum(axis=1)
        den = np.where(ok, M ** 2, 0.0).sum(axis=1)
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.where((den > 0)[:, None], M * (num / np.where(den > 0, den, 1.0))[:, None], np.nan)
    raise ValueError(f'unknown rule {rule!r}; one of {RULES}')


Reading = namedtuple('Reading', 'errors ruled mean units')
"""A deal's reading: `errors` (the strength view's error of every model row), `ruled` (per part the flies' ruled
table), `mean` and `units` (per part the reference's mean and one-fly unit)."""


def read_rows(parts: Parts, given: np.ndarray, rule: Optional[str], anchors: Sequence[str]) -> Reading:
    """Every model row's strength error under a rule (None: as scored) on flies given the odors of `given` (flies x
    odors booleans): the reference by `_reference_from_parts` on the masked, ruled table over all the reading's odors,
    the model rows read by the rule, scored by `score_rows` (its view_strength)."""
    ai = [parts.odors.index(o) for o in anchors]
    ruled = {q: rule_flies(parts.fly[q], given, rule, ai, q) for q in STRENGTH_PARTS}
    ref = PF._reference_from_parts({q: pd.DataFrame(ruled[q], index=list(parts.flies), columns=list(parts.odors))
                                    for q in STRENGTH_PARTS}, list(parts.flies), list(parts.odors), ())
    mean = {q: ref.mean[q].to_numpy(dtype=float) for q in STRENGTH_PARTS}
    arrays = {q: rule_model(parts.model[q], rule, ai, mean[q]) for q in STRENGTH_PARTS}
    sc = PF.score_rows(arrays, mean, {q: ref.one_fly[q] for q in STRENGTH_PARTS})
    return Reading(errors=sc['view_strength'].to_numpy(dtype=float), ruled=ruled, mean=mean,
                   units=dict(ref.one_fly))


def deal_given(parts: Parts, deal) -> np.ndarray:
    """Flies x odors: whether the deal gave each fly each odor (its set's odors)."""
    G = np.zeros((len(parts.flies), len(parts.odors)), dtype=bool)
    pos = {f: i for i, f in enumerate(parts.flies)}
    opos = {o: j for j, o in enumerate(parts.odors)}
    for s in deal.sets:
        for f in s.flies:
            G[pos[str(f)], [opos[o] for o in s.odors]] = True
    if not G.any(axis=1).all():
        raise ValueError('a fly in no set of the deal')
    return G


def setting_values(errors: np.ndarray, rows: Sequence[Tuple[str, str]], names: Sequence[str]) -> pd.Series:
    """Each setting's value: the mean over the four T wirings of its rows' errors, NaN unless all four are read and
    finite (E150's rule)."""
    by: Dict[str, List[float]] = {}
    for (n, w), e in zip(rows, np.asarray(errors, dtype=float)):
        if w in T_WIRINGS:
            by.setdefault(n, []).append(float(e))
    return pd.Series({n: float(np.mean(by[n])) if len(by.get(n, [])) == len(T_WIRINGS) and
                      np.all(np.isfinite(by[n])) else np.nan for n in names}, dtype=float)


def values_matrix(E: np.ndarray, rows: Sequence[Tuple[str, str]], names: Sequence[str]) -> np.ndarray:
    """`setting_values` of many readings at once: E (readings x rows) -> readings x names."""
    pos = {r: i for i, r in enumerate(rows)}
    idx = np.array([[pos.get((n, w), -1) for w in T_WIRINGS] for n in names], dtype=int).reshape(len(names),
                                                                                                 len(T_WIRINGS))
    E = np.atleast_2d(np.asarray(E, dtype=float))
    V = E[:, np.where(idx >= 0, idx, 0)]                       # readings x names x wirings
    V = np.where((idx >= 0)[None, :, :], V, np.nan)
    with np.errstate(invalid='ignore'):
        return np.where(np.isfinite(V).all(axis=2), V.mean(axis=2), np.nan)


def complete_values(parts: Parts, names: Sequence[str]) -> pd.Series:
    """The complete panel's reading: every fly given every odor, as scored (no rule)."""
    G = np.ones((len(parts.flies), len(parts.odors)), dtype=bool)
    return setting_values(read_rows(parts, G, None, ()).errors, parts.rows, names)


HALF_MODES: Tuple[str, ...] = ('subset', 'refit')


def half_errors(parts: Parts, given: np.ndarray, rule: Optional[str], anchors: Sequence[str], full: Reading,
                halves: Sequence[Tuple[int, ...]], mode: str = 'subset') -> np.ndarray:
    """Halves x model rows: each row's strength error against each half of the flies (indices into `parts.flies`),
    each half its flies with the odors of `given`, read once and scored against the half's own mean in the units of all
    the deal's flies (`full.units`).

    Mode 'subset' (the verdict's, E151's all-20 path: kcq.population_fit's `subset_reference(full, half,
    keep_units=True)`): the half's rows are the deal's ruled rows (the deal's fly scales kept), and the model is read by
    the rule against the half as `reference_views` reads a model against that subset reference (anchors as on the whole
    deal; fly_scale fitted onto the half's mean). Mode 'refit' (beside): the scale per fly refitted on the half's flies
    alone, the model fitted onto that half's mean (NaN for a half whose scales cannot be fitted); under the anchor rule
    and as scored the two modes coincide."""
    if mode not in HALF_MODES:
        raise ValueError(f'{mode=}; one of {HALF_MODES}')
    ai = [parts.odors.index(o) for o in anchors]
    n_rows = len(parts.rows)
    arrays, means = {q: [] for q in STRENGTH_PARTS}, {q: [] for q in STRENGTH_PARTS}
    for h in halves:
        h = list(h)
        for q in STRENGTH_PARTS:
            if rule == 'fly_scale' and mode == 'refit':
                try:
                    R = rule_flies(parts.fly[q][h], given[h], rule, ai, q)
                except (ValueError, RuntimeError):
                    R = np.full((len(h), len(parts.odors)), np.nan)
            else:
                R = full.ruled[q][h]
            mu = PF._nanmean_rows(R)
            M = rule_model(parts.model[q], rule, ai, mu)
            arrays[q].append(M)
            means[q].append(np.broadcast_to(mu, M.shape))
    A = {q: np.concatenate(arrays[q], axis=0) for q in STRENGTH_PARTS}
    Mu = {q: np.concatenate(means[q], axis=0) for q in STRENGTH_PARTS}
    sc = PF.score_rows(A, Mu, {q: full.units[q] for q in STRENGTH_PARTS})
    return sc['view_strength'].to_numpy(dtype=float).reshape(len(halves), n_rows)


def split_rhos(parts: Parts, given: np.ndarray, rule: Optional[str], anchors: Sequence[str], full: Reading,
               splits: Sequence[Tuple[Tuple[int, ...], Tuple[int, ...]]], sets: Mapping[str, Sequence[str]],
               mode: str = 'subset') -> Dict[str, np.ndarray]:
    """Per set of settings, the ρ over its settings between their values against half a and against half b of every
    split (`half_errors` in `mode`)."""
    uniq: List[Tuple[int, ...]] = []
    for a, b in splits:
        for h in (tuple(a), tuple(b)):
            if h not in uniq:
                uniq.append(h)
    E = half_errors(parts, given, rule, anchors, full, uniq, mode)
    at = {h: i for i, h in enumerate(uniq)}
    out = {}
    for s, names in sets.items():
        V = values_matrix(E, parts.rows, list(names))
        out[s] = np.array([E150._rho(V[at[tuple(a)]], V[at[tuple(b)]]) for a, b in splits])
    return out


def calyx_summary(rho: Sequence[float]) -> dict:
    """E150's decided with its median and least over the splits."""
    r = np.asarray(rho, dtype=float)
    fin = r[np.isfinite(r)]
    return dict(decided=E150.decided(r), median=float(np.median(fin)) if len(fin) else np.nan,
                least=E150.least(r), n_splits=int(len(r)))


# ---------------------------------------------------------------------------
# the deals and their readings

def deals_record(readings: Sequence[str] = E152.DEAL_READINGS) -> Tuple[Dict[str, list], str]:
    """Every deal of the deal readings under both anchors ({'<reading>/<anchors>': deals}) and their sha256 in the
    structure of E152's `draws_record`."""
    deals = {f'{r}/{a}': E152.deals(r, anchors=a) for r in readings for a in ANCHOR_MODES}
    dl = {k: [[[list(s.flies), list(s.odors)] for s in d.sets] + [list(d.anchors)] for d in v]
          for k, v in deals.items()}
    return deals, E152._sha(dl)


def check_deals(lock: Mapping) -> Dict[str, list]:
    """The deals, checked against the lock's sha256 (ValueError otherwise)."""
    dd = (lock.get('draws') or {}).get('deals') or {}
    readings = list(dd.get('readings') or E152.DEAL_READINGS)
    deals, sha = deals_record(readings)
    if dd.get('sha256') != sha:
        raise ValueError(f"the deals' sha256 {sha[:12]} differs from the lock's {str(dd.get('sha256'))[:12]}")
    if int(dd.get('n', E152.N_DEALS)) != len(next(iter(deals.values()))):
        raise ValueError("the number of deals differs from the lock's")
    return deals


def deal_rows(parts: Parts, deal, rule: str, complete: pd.Series, sets: Mapping[str, Sequence[str]],
              splits: Optional[Sequence] = None) -> List[dict]:
    """One deal read under one rule: per set of settings the ρ with the complete panel's values, the family's level
    and, where `splits` are given, "reads the calyx" (its decided, median and least: each half the deal's reference
    subset to the half's flies, E151's all-20 path) with the per-half refit beside ('decided_refit', 'median_refit',
    'least_refit')."""
    G = deal_given(parts, deal)
    full = read_rows(parts, G, rule, deal.anchors)
    allnames = list(dict.fromkeys(n for ns in sets.values() for n in ns))
    vals = setting_values(full.errors, parts.rows, allnames)
    rh = split_rhos(parts, G, rule, deal.anchors, full, splits, sets, 'subset') if splits else {}
    if splits and rule == 'fly_scale':
        rf = split_rhos(parts, G, rule, deal.anchors, full, splits, sets, 'refit')
    else:                                  # the anchor rule's halves are the same rows either way
        rf = rh
    fam = float(vals.get(FAMILY, np.nan))
    fam_c = float(complete.get(FAMILY, np.nan))
    out = []
    for s, names in sets.items():
        r = dict(set=s, n_settings=len(names),
                 rho=E150._rho(vals[list(names)].to_numpy(), complete[list(names)].to_numpy()),
                 family_value=fam, family_complete=fam_c, family_diff=fam - fam_c)
        if splits:
            c, cr = calyx_summary(rh[s]), calyx_summary(rf[s])
            r.update(decided=c['decided'], decided_median=c['median'], decided_least=c['least'],
                     n_splits=c['n_splits'], decided_refit=cr['decided'], median_refit=cr['median'],
                     least_refit=cr['least'])
        else:
            r.update(decided=np.nan, decided_median=np.nan, decided_least=np.nan, n_splits=0, decided_refit=np.nan,
                     median_refit=np.nan, least_refit=np.nan)
        out.append(r)
    return out


def recovers(rho: Sequence[float], thresholds: Mapping) -> dict:
    """The class "recovers the complete panel" of one rule's deals (JUDGMENTS 6)."""
    r = np.asarray(rho, dtype=float)
    fin = r[np.isfinite(r)]
    med = float(np.median(fin)) if len(fin) else np.nan
    share = float(np.mean(np.where(np.isfinite(r), r, -np.inf) >= float(thresholds['recovers_min']))) if len(r) else \
        np.nan
    ok = bool(np.isfinite(med) and med >= float(thresholds['recovers_median']) and
              share >= float(thresholds['recovers_share']))
    return dict(n_deals=int(len(r)), n_nan=int(len(r) - len(fin)), median_rho=med,
                p5_rho=float(np.percentile(fin, 5)) if len(fin) else np.nan, share_ge_min=share, recovers=ok)


def outcome_i(classes: Mapping[str, Optional[bool]]) -> str:
    """Outcome (i)'s reading from the classed rows ({rule: recovers}): 'one: <rule>', 'both', 'neither' (or 'no class'
    where a rule's row has none)."""
    if any(v is None for v in classes.values()):
        return 'no class'
    yes = [k for k in RULES if classes.get(k)]
    return 'both' if len(yes) == len(RULES) else 'neither' if not yes else f'one: {yes[0]}'


def key_of(reading: str, anchors: Optional[str] = None, rule: Optional[str] = None, s: Optional[str] = None,
           deal: Optional[int] = None) -> str:
    """A table row's ASCII name, e.g. 'validation2_k__panel__anchor__inhadd1000' (with '__d007' for a deal)."""
    parts = [E152.safe(reading)] + [x for x in (anchors, rule, s) if x is not None]
    if deal is not None:
        parts.append(f'd{int(deal):03d}')
    return '__'.join(parts).replace('.', '_').replace(':', '_')


# ---------------------------------------------------------------------------
# the identities

def e150_complete_values(reading: str, names: Sequence[str]) -> pd.Series:
    """E150's saved strength values at a held-out reading (errors.parquet, reading 'all', the mean over T)."""
    err = pd.read_parquet(e150_views() / 'errors.parquet', filters=[('key', '==', E152.READINGS[reading].key),
                                                                     ('reading', '==', 'all')])
    return E150.setting_values(err, E152.READINGS[reading].key, 'all', 'strength', names)


def e148_complete_values(stage: str, names: Sequence[str]) -> Dict[str, pd.Series]:
    """E148's strength values at a megamat stage against all the flies: 'csv' its beside_settings.csv (soma_strength,
    the somata only; E143's settings), 'side' E148's own side path (`_side`, `view_errors`, E143's `values_of`)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    out = {}
    if stage == 'kc_soma':
        p = e148_views().parent / 'beside_settings.csv'
        if p.exists():
            b = pd.read_csv(p, float_precision='round_trip').set_index('setting')['soma_strength']
            out['csv'] = pd.Series({n: float(b[n]) for n in names if n in b.index}, dtype=float)
    sd = M._side(M.SETTINGS_CELL, stage, 'all', 'T')
    n = len(sd.flies)
    v = E143m.values_of(M.view_errors(sd, E143m.half_weights(n, [tuple(range(n))]), ('strength',)), sd.rows).iloc[0]
    out['side'] = pd.Series({nm: float(v[f'{M.SETTINGS_CELL}:{nm}']) for nm in names
                             if f'{M.SETTINGS_CELL}:{nm}' in v.index}, dtype=float)
    return out


def identities(reading: str, parts: Parts, names: Sequence[str], complete: pd.Series,
               tol: float = E152.IDENTITY_TOL) -> List[dict]:
    """The reading's identities (JUDGMENTS 11): rows identity, n, max_abs_diff, tol, passed."""
    rows = []

    def add(name, mine, theirs, t):
        common = [n for n in theirs.index if n in mine.index and np.isfinite(theirs[n]) and np.isfinite(mine[n])]
        d = float(np.max(np.abs(mine[common].to_numpy() - theirs[common].to_numpy()))) if common else np.nan
        rows.append(dict(reading=reading, identity=name, n=len(common), max_abs_diff=d, tol=t,
                         passed=bool(common) and bool(d <= t)))

    if _panel_kind(reading) == 'heldout':
        add('complete reading = E150 errors.parquet (all, mean over T)', complete,
            e150_complete_values(reading, names), tol)
    else:
        for k, v in e148_complete_values(E152.READINGS[reading].stage, names).items():
            add(f'complete reading = E148 {k}', complete, v, tol)
    G = np.ones((len(parts.flies), len(parts.odors)), dtype=bool)
    every = setting_values(read_rows(parts, G, 'anchor', parts.odors).errors, parts.rows, names)
    add('every odor given, anchor rule on every odor = complete reading', every, complete, tol)
    return rows


# ---------------------------------------------------------------------------
# the score

def _complete_class(reading: str) -> object:
    """E150's "reads the calyx" as scored (strength over the nine) at a held-out reading; 'not read' at megamat."""
    if reading in NO_CALYX_READINGS:
        return 'not read'
    p = e150_views().parent / 'part_a_classes.json'
    rc = (json.loads(p.read_text()).get('reads_calyx') or {}).get(E152.READINGS[reading].key) or {}
    return rc.get('strength')


def step0_done() -> List[str]:
    return sorted(str(p) for p in E152.results_dir().glob('step0*.json'))


def score_reading(reading: str, deals: Mapping[str, list], lock: Mapping, source: Optional[str] = None,
                  log=print) -> Dict[str, object]:
    """One deal reading under both anchors and both rules: the deals' rows, the summary rows, the complete panel's
    values and the identities."""
    th = lock['thresholds']
    heldout = list(lock['settings']['heldout'])
    parts = strength_parts(reading, source, heldout)
    names_all = saved_names(parts, heldout)
    sets = {NINE: [n for n in lock['settings']['heldout_sets'][NINE]], ALL: names_all}
    missing = {s: [n for n in (heldout if s == ALL else sets[s]) if n not in names_all] for s in sets}
    if missing[NINE]:
        raise ValueError(f'{reading}: the nine are not all saved ({missing[NINE]})')
    complete = complete_values(parts, heldout)
    ids = identities(reading, parts, heldout, complete, float(th['identity_tol']))
    ok = all(r['passed'] for r in ids)
    splits = None if reading in NO_CALYX_READINGS else E152.fly_splits(reading)
    G1 = np.ones((len(parts.flies), len(parts.odors)), dtype=bool)
    comp_calyx = {}
    if splits:
        full = read_rows(parts, G1, None, ())
        rh = split_rhos(parts, G1, None, (), full, splits, sets)
        comp_calyx = {s: calyx_summary(rh[s]) for s in sets}
    deal_tab, summ = [], []
    for a in ANCHOR_MODES:
        for rule in RULES:
            t0 = time.time()
            rows = []
            for d in deals[f'{reading}/{a}']:
                for r in deal_rows(parts, d, rule, complete, sets, splits):
                    rows.append(dict(key=key_of(reading, a, rule, r['set'], d.index), reading=reading, anchors=a,
                                     rule=rule, deal=d.index, anchor_odors='+'.join(d.anchors), **r))
            deal_tab += rows
            df = pd.DataFrame(rows)
            for s in sets:
                g = df[df['set'] == s]
                rec = recovers(g['rho'].to_numpy(), th)
                classed = (reading, a, s) == CLASSED
                diff = g['family_diff'].to_numpy(dtype=float)
                fin = diff[np.isfinite(diff)]
                dec = g['decided'].to_numpy()
                summ.append(dict(
                    key=key_of(reading, a, rule, s), reading=reading, anchors=a, rule=rule, set=s,
                    n_settings=len(sets[s]), **rec, classed=classed,
                    cls=('no class' if not ok else ('recovers' if rec['recovers'] else 'does not recover'))
                    if classed else 'description',
                    family_complete=float(complete.get(FAMILY, np.nan)),
                    family_diff_median=float(np.median(fin)) if len(fin) else np.nan,
                    family_diff_p5=float(np.percentile(fin, 5)) if len(fin) else np.nan,
                    family_diff_p95=float(np.percentile(fin, 95)) if len(fin) else np.nan,
                    share_reads_calyx=float(np.mean(dec.astype(float))) if splits else np.nan,
                    share_reads_calyx_refit=float(np.mean(g['decided_refit'].to_numpy().astype(float))) if splits
                    else np.nan,
                    complete_reads_calyx=_complete_class(reading) if s == CALYX_SET else 'not classed',
                    complete_decided_read_once=comp_calyx[s]['decided'] if splits else np.nan,
                    complete_median_read_once=comp_calyx[s]['median'] if splits else np.nan,
                    complete_least_read_once=comp_calyx[s]['least'] if splits else np.nan,
                    identities_pass=ok, source=parts.source))
            log(f'{reading} {a} {rule}: {len(deals[f"{reading}/{a}"])} deals in {time.time() - t0:.1f} s')
    comp = pd.DataFrame(dict(key=[key_of(reading, s=n) for n in heldout], reading=reading, setting=heldout,
                             value=complete.reindex(heldout).to_numpy(), saved=[n in names_all for n in heldout]))
    return dict(deals=deal_tab, summary=summ, complete=comp, identities=ids, missing=missing, identities_pass=ok,
                source=parts.source)


def score_part_c(lock: Mapping, source: Optional[str] = None, readings: Optional[Sequence[str]] = None,
                 require_step0: bool = True, log=print) -> dict:
    """Part C (the lock's call): every deal reading under both anchors and both rules, the class "recovers the complete
    panel" and outcome (i); writes part_c_deals.csv, part_c_summary.csv, part_c_complete.csv, part_c_identities.csv,
    part_c_classes.json and provenance_part_c.json to results/E152_odor_sampling/. Returns dict(outcomes (['i'] where
    (i) holds, else [], as E152's `part_score` reads the letters), outcome_i (its reading: 'one: anchor',
    'one: fly_scale', 'both', 'neither', 'no class'), classes, tables (their paths), identities_pass, ...)."""
    if require_step0 and not step0_done():
        raise PermissionError("part C's statistics wait for disco's step 0 (no step0*.json in results/ yet)")
    th = lock['thresholds']
    if (float(th['decided_median']), float(th['decided_min'])) != (E150.DECIDED_MEDIAN, E150.DECIDED_MIN):
        raise ValueError("the lock's decided thresholds differ from E150's")
    commits = H.code_commits()
    t0 = time.time()
    deals = check_deals(lock)
    readings = list(readings or (lock.get('draws') or {}).get('deals', {}).get('readings') or E152.DEAL_READINGS)
    per = {r: score_reading(r, deals, lock, source, log) for r in readings}
    D = pd.DataFrame([x for r in readings for x in per[r]['deals']])
    S = pd.DataFrame([x for r in readings for x in per[r]['summary']])
    C = pd.concat([per[r]['complete'] for r in readings], ignore_index=True)
    I = pd.DataFrame([dict(key=key_of(x['reading'], s=f"identity{i}"), **x) for r in readings
                      for i, x in enumerate(per[r]['identities'])])
    paths = {n: str(E152._write_csv(df, f'part_c_{n}.csv')) for n, df in
             (('deals', D), ('summary', S), ('complete', C), ('identities', I))}
    cl = {}
    for rec in S.to_dict('records'):
        cl[rec['key']] = dict(reading=rec['reading'], anchors=rec['anchors'], rule=rec['rule'], set=rec['set'],
                              recovers=bool(rec['recovers']), cls=rec['cls'], median_rho=rec['median_rho'],
                              share_ge_min=rec['share_ge_min'])
    r0, a0, s0 = CLASSED
    classed = {}
    for rule in RULES:
        row = S[(S['reading'] == r0) & (S['anchors'] == a0) & (S['set'] == s0) & (S['rule'] == rule)]
        classed[rule] = None if (not len(row) or not per.get(r0, {}).get('identities_pass')) else \
            bool(row['recovers'].iloc[0])
    oi = outcome_i(classed) if r0 in per else 'not read'
    out = dict(outcomes=['i'] if oi.startswith('one: ') else [], outcome_i=oi, i_holds=oi.startswith('one: '),
               classed=dict(reading=r0, anchors=a0, set=s0,
                                                                                 rules=classed),
               classes=cl, outcome_text=lock.get('outcomes', {}).get('i'), thresholds={
                   k: th[k] for k in ('recovers_median', 'recovers_min', 'recovers_share', 'decided_median',
                                      'decided_min', 'identity_tol')},
               identities_pass={r: per[r]['identities_pass'] for r in readings},
               missing_settings={r: per[r]['missing'] for r in readings},
               sources={r: per[r]['source'] for r in readings}, judgments=list(JUDGMENTS), tables=paths,
               lock_sha256=lock.get('sha256'), host=E152._host(), time=E152._now())
    E152._write_json(E152.results_dir() / 'part_c_classes.json', out)
    files = {}
    for k, p in (('e150_parts', e150_views() / 'parts.parquet'), ('e150_errors', e150_views() / 'errors.parquet'),
                 ('e150_part_a_classes', e150_views().parent / 'part_a_classes.json'),
                 ('e148_settings', e148_views() / 'settings.parquet'),
                 ('e148_beside_settings', e148_views().parent / 'beside_settings.csv')):
        if Path(p).exists():
            files[k] = E150.file_record(p)
    E152._write_json(E152.results_dir() / 'provenance_part_c.json', dict(
        part=PART, script=SCRIPT, author=AUTHOR, **commits, host=E152._host(), time=E152._now(),
        lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1), files=files, readings=readings,
        sources={r: per[r]['source'] for r in readings}))
    out['tables']['classes'] = str(E152.results_dir() / 'part_c_classes.json')
    return out


def print_identities(source: Optional[str] = None) -> pd.DataFrame:
    """The identities of every deal reading (no statistic, nothing written)."""
    rows = []
    for r in E152.DEAL_READINGS:
        parts = strength_parts(r, source, E152.SETTINGS)
        comp = complete_values(parts, E152.SETTINGS)
        rows += identities(r, parts, E152.SETTINGS, comp)
        rows[-1]['missing'] = ','.join(n for n in E152.SETTINGS if n not in saved_names(parts, E152.SETTINGS))
    df = pd.DataFrame(rows)
    with pd.option_context('display.width', 200, 'display.max_colwidth', 80):
        print(df.to_string(index=False))
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('c', 'identities'))
    ap.add_argument('--source', choices=SOURCES, default=None, help='the saved parts\' source (default by panel)')
    a = ap.parse_args(argv)
    if a.part == 'identities':
        print_identities(a.source)
        return
    lock = E152.require_lock()
    out = score_part_c(lock, a.source)
    print(json.dumps({k: out[k] for k in ('outcomes', 'outcome_i', 'classed', 'identities_pass', 'tables')}, indent=1,
                     default=str))


if __name__ == '__main__':
    main()

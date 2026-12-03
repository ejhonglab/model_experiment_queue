#!/usr/bin/env python3
"""E159's part P, the planted test on the older flies' own layout: the two rules for partial panels (a scale per fly
of record, the anchor rule beside) read on complete populations dealt into the older megamat soma flies' layout,
against the same flies read complete (experiment_priorities.md, E159, design item 4 and "What the planted test
decides"; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 10:17; atlas's part, code by
atlas's session, claude-opus-5-5). No simulation, no fit, and no response of the older flies: part P reads only their
layout (part I's layout.json: per older fly its read recordings, each with the megamat odors it was given and its
number of cells), from disco's lock.

A deal (`planted_deals`, 200 seeded): each complete fly is given one older fly's layout (a distinct one where there
are enough), and its cells are dealt at random among that fly's recordings in proportion to their cells
(`assign_cells`). Each odor of the layout is then read on the cells of the recordings that hold it (`dealt_raw`): the
response rate is the share of those cells that respond, the mean response their mean value; an odor no recording of
the layout holds is not given. The complete reading is the same flies with every cell given every odor read.

The complete populations (`complete_cells`):
- P1, of record: the 11 control recordings of the APL16 panel (E134's locked population kc_soma/apl16/control), on the
  megamat odors that they share with the layout, against E158's saved views at the APL16 somata with APL on;
- P2, beside: the family's 72 megamat model flies (E147's step 1: nine ORN flies on eight wirings) read at megamat's
  somata as E147 reads them, 14 to a deal, against E158's saved views at megamat's somata;
- P3, beside: megamat's four flies (kc_soma/megamat/wild_type), four layouts to a deal, against the same views.

How a deal is read (E152's part C, experiments/E152_planted_panels.py, on these raw parts), by the entry's
Definitions: a scale per fly (of record, 'fly_scale') is one scale per recording and strength part, fitted as E137's
rule fits a fly's (kcq.population_fit's `_fit_scales` over all the deal's recordings, each its cells' parts on its
odors), a fly's row the mean of its recordings' scaled rows; one scale for the whole fly ('fly_scale_whole', its
recordings' cells pooled per odor) beside; the anchor rule ('anchor') each recording's row over its mean on the odors
that every read recording was given, a fly's row the mean of its recordings' rows (not read where there is no such
odor). Then the flies' reference by `_reference_from_parts`, each model row read by the rule (E152's `rule_model`) and
scored by `score_rows`; a setting's value the mean over the four T wirings of its strength error. The complete reading is the anchor rule with every odor read an anchor (each row as a
multiple of its mean over the odors read: as scored). The model rows are E158's saved views ('all' half), multiples
of one factor per row, which both rules ignore.

The classes (the entry's, fixed beforehand): "recovers the complete panel" (a rule, on a planted population): the ρ
over the eight cells at the additive term 1000 between a deal's values and the complete values is 0.8 or more at the
median deal and 0.5 or more on 95 % of the deals (E152's `recovers`); "usable here": it recovers on P1, and "in doubt"
where P2 gives the other verdict. The reading of record follows the entry's table (`reading_of_record`), with the scale per recording (of record) as "a scale
per fly"; the whole fly's scale and the anchor rule are classed beside.

Outputs (results/E159_older_megamat_somata/, written only by `score_part_p`): part_p_deals.csv (every deal, rule and
population), part_p_summary.csv, part_p_classes.json, provenance_part_p.json; every table has a `key` column of plain
ASCII row names (e.g. 'P1__fly_scale__inhadd1000').

Usage (from the repository root, with -m; waits for disco's layout and lock):
    OMP_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E159_planted_layout --part cells  # P2's cache
    OMP_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E159_planted_layout --part p
"""
from __future__ import annotations

import argparse
import hashlib
import json
import socket
import time
import zlib
from collections import namedtuple
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E152_planted_panels as E152P
from kcq import harness as H
from kcq import population_fit as PF

EXPERIMENT = 'E159_older_megamat_somata'
PART = 'part_p'
AUTHOR = "atlas's part P; code by atlas's session (claude-opus-5-5)"
# the entry's Definitions: 'fly_scale' one scale per recording and strength part (E137's fit, each recording one set
# of cells given part of the panel), a fly's row the mean of its recordings' scaled rows; 'fly_scale_whole' one scale
# for the whole fly (its recordings' cells pooled per odor), beside; 'anchor' E137's on the odors that every read
# recording was given, per recording, a fly's row the mean of its recordings' rows
RULES: Tuple[str, ...] = ('fly_scale', 'fly_scale_whole', 'anchor')
RULE_OF_RECORD = 'fly_scale'
MODEL_RULE: Dict[str, str] = {'fly_scale': 'fly_scale', 'fly_scale_whole': 'fly_scale', 'anchor': 'anchor'}
STRENGTH_PARTS: Tuple[str, ...] = E152P.STRENGTH_PARTS
T_WIRINGS: Tuple[str, ...] = E152P.T_WIRINGS
SOURCES: Tuple[str, ...] = ('P1', 'P2', 'P3')
# where each population's settings are read: E158's views reading, and the recorded population (stage, panel, cohort)
SOURCE_READING: Dict[str, str] = {'P1': 'apl16_on', 'P2': 'megamat_kc_soma', 'P3': 'megamat_kc_soma'}
SOURCE_POPULATION: Dict[str, Tuple[str, str, str]] = {'P1': ('kc_soma', 'apl16', 'control'),
                                                      'P3': ('kc_soma', 'megamat', 'wild_type')}
P2_PER_DEAL = 14
P2_SETTING, P2_STEP = 'family', 1                    # E147's step 1: the family's model flies
N_DEALS = 200
DEAL_SEED = 159
THRESHOLDS: Dict[str, float] = dict(recovers_median=0.8, recovers_min=0.5, recovers_share=0.95)
INHADD_1000 = 1000.0
DIRS: Dict[str, Path] = {}       # 'results', 'views' in tests

Recording = namedtuple('Recording', 'name odors n_cells')
Layout = namedtuple('Layout', 'flies odors complete_block')
"""The older flies' layout (part I's layout.json): `flies` (older fly -> tuple of `Recording`), `odors` (the megamat
odors read, in megamat's order), `complete_block` (the odors every older fly was given)."""
PlantedDeal = namedtuple('PlantedDeal', 'index flies layouts seed')
"""A deal of one population: `flies` (the complete flies dealt), `layouts` (the older fly whose layout each is given,
in the same order), `seed` (the deal's cell-assignment seed)."""
Cells = namedtuple('Cells', 'values responds odors')
"""One complete fly's cells: `values` and `responds` (cells x odors arrays), `odors` (their columns)."""


def _host() -> str:
    return socket.gethostname().split('.')[0]


def results_dir() -> Path:
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def views_dir() -> Path:
    """E158's saved views (results/E158_calyx_released_panels/views/)."""
    return Path(DIRS['views']) if 'views' in DIRS else H.results_dir('E158_calyx_released_panels') / 'views'


# ---------------------------------------------------------------------------
# the layout

def layout_from_dict(d: Mapping, megamat_odors: Optional[Sequence[str]] = None) -> Layout:
    """A `Layout` from part I's layout.json: {'odors': [...], 'complete_block': [...], 'flies': {fly: [{'recording',
    'odors', 'n_cells'}, ...]}} (or 'flies' a list of {'fly', 'recordings'}). Odors outside 'odors' are dropped from a
    recording; a recording with no odor read or no cell is dropped; ValueError for a fly with none left, or a complete
    block odor some fly lacks."""
    odors = [str(o) for o in d['odors']]
    if megamat_odors is not None:
        odors = [o for o in megamat_odors if o in set(odors)]
    fl = d['flies']
    items = fl.items() if isinstance(fl, Mapping) else ((x['fly'], x['recordings']) for x in fl)
    flies = {}
    for fly, recs in items:
        rr = []
        for r in recs:
            ro = tuple(o for o in odors if o in set(map(str, r['odors'])))
            n = int(r['n_cells'])
            if ro and n > 0:
                rr.append(Recording(name=str(r.get('recording', len(rr))), odors=ro, n_cells=n))
        if not rr:
            raise ValueError(f'older fly {fly}: no recording with an odor read and a cell')
        flies[str(fly)] = tuple(rr)
    block = tuple(o for o in odors if o in set(map(str, d.get('complete_block', ()))))
    for fly, rr in flies.items():
        lack = set(block) - set().union(*(r.odors for r in rr))
        if lack:
            raise ValueError(f'older fly {fly} lacks the complete block\'s {sorted(lack)}')
    return Layout(flies=flies, odors=tuple(odors), complete_block=block)


def load_layout(path: Optional[Path] = None, sha256: Optional[str] = None) -> Layout:
    """Part I's layout.json (default results/E159_older_megamat_somata/layout.json), checked against `sha256` (the
    lock's) where given."""
    p = Path(path) if path is not None else results_dir() / 'layout.json'
    raw = p.read_bytes()
    if sha256 is not None and hashlib.sha256(raw).hexdigest() != sha256:
        raise ValueError(f"{p}: sha256 differs from the lock's")
    from data_prep import stage_population_data as D
    return layout_from_dict(json.loads(raw), megamat_odors=D.MEGAMAT_ODORS)


def fly_odors(recs: Sequence[Recording]) -> Tuple[str, ...]:
    """The odors any of an older fly's recordings holds."""
    s = set().union(*(r.odors for r in recs))
    return tuple(sorted(s))


# ---------------------------------------------------------------------------
# a deal of cells among one older fly's recordings

def proportional_counts(n: int, weights: Sequence[int]) -> np.ndarray:
    """`n` cells split in proportion to `weights` (largest remainder; every share at least one where n allows)."""
    w = np.asarray(weights, dtype=float)
    if n < 1 or not len(w) or (w <= 0).any():
        raise ValueError(f'{n=} {weights=}')
    q = n * w / w.sum()
    c = np.floor(q).astype(int)
    for i in np.argsort(-(q - c), kind='stable')[:n - int(c.sum())]:
        c[i] += 1
    if n >= len(c):
        while (c == 0).any():                                   # take from the largest share
            c[int(np.argmax(c))] -= 1
            c[int(np.argmin(c))] += 1
    return c


def assign_cells(n_cells: int, recs: Sequence[Recording], rng: np.random.Generator) -> np.ndarray:
    """Each of a complete fly's `n_cells` cells given to one of `recs` (an index), at random, in proportion to the
    recordings' cells (`proportional_counts`)."""
    c = proportional_counts(int(n_cells), [r.n_cells for r in recs])
    lab = np.repeat(np.arange(len(recs)), c)
    return lab[rng.permutation(len(lab))]


def dealt_raw(cells: Cells, assign: np.ndarray, recs: Sequence[Recording],
              odors: Sequence[str]) -> Dict[str, np.ndarray]:
    """A dealt fly's raw strength parts on `odors`: each odor read on the cells of the recordings that hold it (the
    response rate their share responding, the mean response their mean value); NaN for an odor no recording holds."""
    out = {q: np.full(len(odors), np.nan) for q in STRENGTH_PARTS}
    col = {o: j for j, o in enumerate(cells.odors)}
    for j, o in enumerate(odors):
        holders = [i for i, r in enumerate(recs) if o in r.odors]
        if not holders or o not in col:
            continue
        m = np.isin(assign, holders)
        v, r = cells.values[m, col[o]], cells.responds[m, col[o]]
        ok = np.isfinite(v)
        if ok.any():
            out['strength/rate'][j] = float(np.mean(r[ok]))
            out['strength/mean'][j] = float(np.mean(v[ok]))
    return out


def complete_raw(cells: Cells, odors: Sequence[str]) -> Dict[str, np.ndarray]:
    """A complete fly's raw strength parts on `odors`, every cell given every odor."""
    one = [Recording('all', tuple(odors), 1)]
    return dealt_raw(cells, np.zeros(cells.values.shape[0], dtype=int), one, odors)


def planted_deals(flies: Sequence[str], layout: Layout, n: int = N_DEALS, seed: int = DEAL_SEED,
                  per_deal: Optional[int] = None, label: str = '') -> List[PlantedDeal]:
    """`n` seeded deals of a population's complete `flies`: `per_deal` of them drawn (default all), each given an older
    fly's layout, distinct older flies where there are as many as dealt flies (else drawn with replacement)."""
    fl, older = list(map(str, flies)), list(layout.flies)
    k = len(fl) if per_deal is None else int(per_deal)
    if k > len(fl):
        raise ValueError(f'{k=} dealt flies of {len(fl)}')
    rng = np.random.default_rng([int(seed), zlib.crc32(label.encode())])
    out = []
    for d in range(int(n)):
        pick = sorted(rng.choice(len(fl), size=k, replace=False)) if k < len(fl) else list(range(len(fl)))
        lay = rng.choice(len(older), size=k, replace=k > len(older))
        out.append(PlantedDeal(index=d, flies=tuple(fl[i] for i in pick), layouts=tuple(older[i] for i in lay),
                               seed=int(rng.integers(2 ** 31))))
    return out


# ---------------------------------------------------------------------------
# reading a deal

Model = namedtuple('Model', 'rows parts odors')
"""The settings' saved rows: `rows` (list of (setting, wiring) on T), `parts` (per strength part a rows x odors array
of E158's saved views), `odors`."""


def deal_rows(cells: Mapping[str, Cells], deal: PlantedDeal, layout: Layout, odors: Sequence[str]
              ) -> Tuple[Dict[str, np.ndarray], np.ndarray, Dict[str, np.ndarray]]:
    """A deal's raw strength parts: per recording (rows: every dealt fly's recordings in order; `rec_fly` the fly's
    index of each) on its own cells and odors, and per fly with its recordings' cells pooled per odor."""
    odors = list(odors)
    rng = np.random.default_rng(deal.seed)
    rec, rec_fly, pooled = {q: [] for q in STRENGTH_PARTS}, [], []
    for i, (f, older) in enumerate(zip(deal.flies, deal.layouts)):
        recs = layout.flies[older]
        a = assign_cells(cells[f].values.shape[0], recs, rng)
        pooled.append(dealt_raw(cells[f], a, recs, odors))
        for k, r in enumerate(recs):
            one = dealt_raw(cells[f], np.where(a == k, 0, -1), [r], odors)
            for q in STRENGTH_PARTS:
                rec[q].append(one[q])
            rec_fly.append(i)
    return ({q: np.vstack(v) for q, v in rec.items()}, np.asarray(rec_fly, dtype=int),
            {q: np.vstack([x[q] for x in pooled]) for q in STRENGTH_PARTS})


def _fly_mean(X: np.ndarray, rec_fly: np.ndarray, n_flies: int) -> np.ndarray:
    """Flies x odors: each fly's mean of its recordings' rows over the recordings that hold an odor."""
    import warnings
    out = np.full((n_flies, X.shape[1]), np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)             # an odor none of a fly's recordings holds
        for i in range(n_flies):
            out[i] = np.nanmean(X[rec_fly == i], axis=0)
    return out


def recording_anchors(layout: Layout, odors: Sequence[str]) -> List[str]:
    """The anchor rule's odors: those of `odors` that every read recording of the layout was given."""
    common = set(odors)
    for recs in layout.flies.values():
        for r in recs:
            common &= set(r.odors)
    return [o for o in odors if o in common]


def rule_rows(rec: Mapping[str, np.ndarray], rec_fly: np.ndarray, pooled: Mapping[str, np.ndarray], rule: str,
              anchor_idx: Sequence[int]) -> Dict[str, np.ndarray]:
    """The flies' ruled strength parts (flies x odors) of a deal under a rule (`RULES`)."""
    n = pooled[STRENGTH_PARTS[0]].shape[0]
    out = {}
    for q in STRENGTH_PARTS:
        if rule == 'fly_scale_whole':
            out[q] = E152P.rule_flies(pooled[q], np.isfinite(pooled[q]), 'fly_scale', anchor_idx, q)
            continue
        X = rec[q]
        given = np.isfinite(X)
        if rule == 'fly_scale':
            Y = E152P.rule_flies(X, given, 'fly_scale', anchor_idx, q)
        elif rule == 'anchor':
            Y = E152P.rule_flies(X, given, 'anchor', anchor_idx, q)
        else:
            raise ValueError(f'unknown rule {rule!r}; one of {RULES}')
        out[q] = _fly_mean(Y, rec_fly, n)
    return out


def read_ruled(ruled: Mapping[str, np.ndarray], flies: Sequence[str], odors: Sequence[str], model: Model,
               model_rule: Optional[str], anchor_idx: Sequence[int]) -> np.ndarray:
    """Every model row's strength error against the flies' ruled table (E152's `read_rows` after its rule): the
    reference by `_reference_from_parts`, the model rows read by `model_rule`, scored by `score_rows`."""
    odors = list(odors)
    ref = PF._reference_from_parts({q: pd.DataFrame(ruled[q], index=list(flies), columns=odors)
                                    for q in STRENGTH_PARTS}, list(flies), odors, ())
    mean = {q: ref.mean[q].to_numpy(dtype=float) for q in STRENGTH_PARTS}
    mp = {q: model.parts[q][:, [model.odors.index(o) for o in odors]] for q in STRENGTH_PARTS}
    arrays = {q: E152P.rule_model(mp[q], model_rule, anchor_idx, mean[q]) for q in STRENGTH_PARTS}
    sc = PF.score_rows(arrays, mean, {q: ref.one_fly[q] for q in STRENGTH_PARTS})
    return sc['view_strength'].to_numpy(dtype=float)


def deal_values(cells: Mapping[str, Cells], deal: PlantedDeal, layout: Layout, odors: Sequence[str], model: Model,
                rule: str, names: Sequence[str], anchors: Optional[Sequence[str]] = None) -> pd.Series:
    """Each setting's value on a deal under a rule: its strength error, the mean over the four T wirings (anchors
    default `recording_anchors`)."""
    odors = list(odors)
    anchors = recording_anchors(layout, odors) if anchors is None else list(anchors)
    ai = [odors.index(o) for o in anchors]
    rec, rec_fly, pooled = deal_rows(cells, deal, layout, odors)
    ruled = rule_rows(rec, rec_fly, pooled, rule, ai)
    e = read_ruled(ruled, deal.flies, odors, model, MODEL_RULE[rule], ai)
    return E152P.setting_values(e, model.rows, names)


def complete_values(cells: Mapping[str, Cells], flies: Sequence[str], odors: Sequence[str], model: Model,
                    names: Sequence[str]) -> pd.Series:
    """The complete reading of `flies`: every cell given every odor, each fly's row a multiple of its mean over the
    odors (as scored), the model rows likewise."""
    odors = list(odors)
    raw = [complete_raw(cells[f], odors) for f in flies]
    X = {q: np.vstack([r[q] for r in raw]) for q in STRENGTH_PARTS}
    ai = list(range(len(odors)))
    ruled = {q: E152P.rule_flies(X[q], np.isfinite(X[q]), 'anchor', ai, q) for q in STRENGTH_PARTS}
    return E152P.setting_values(read_ruled(ruled, flies, odors, model, 'anchor', ai), model.rows, names)


def rho(a: pd.Series, b: pd.Series) -> float:
    """Spearman ρ over the settings both define (E150's `_rho`)."""
    from experiments import E150_heldout_panels_calyx as E150
    idx = a.index.intersection(b.index)
    return E150._rho(a.reindex(idx).to_numpy(float), b.reindex(idx).to_numpy(float))


def usable(classes: Mapping[str, Mapping[str, bool]], rule: str) -> Optional[str]:
    """A rule's standing on this layout: 'usable' (recovers on P1, and on P2 where read), 'in doubt' (recovers on P1,
    not on P2), 'not usable' (not on P1); None where P1 was not read."""
    def rec(source):
        c = classes.get(source, {}).get(rule)
        return c.get('recovers') if isinstance(c, Mapping) else c
    p1 = rec('P1')
    if p1 is None:
        return None
    if not p1:
        return 'not usable'
    return 'in doubt' if rec('P2') is False else 'usable'


def reading_of_record(scale: Optional[str], anchor: Optional[str], has_block: bool) -> str:
    """The entry's table "What the planted test decides" (an 'in doubt' rule counts as usable, its reading a
    near-tie with the complete block's beside)."""
    ok = {'usable', 'in doubt'}
    if scale in ok:
        return 'fly_scale'
    if anchor in ok and has_block:
        return 'complete_block'
    if has_block:
        return 'complete_block'
    return 'none'


# ---------------------------------------------------------------------------
# the sources (no older fly read)

def eight_cells() -> List[str]:
    """E158's eight cells at the additive term 1000, in E158's order."""
    from experiments import E158_calyx_released_panels as M
    return [c.name for c in M.CELLS if abs(float(c.pn_inhadd) - INHADD_1000) < 1e-9]


def saved_model(source: str, names: Sequence[str]) -> Model:
    """E158's saved views of `names` at the source's reading ('all' half, the T wirings): per strength part a rows x
    odors array, rows (setting, wiring) in `names` and T's order; a setting not saved on all four T wirings is left
    out."""
    reading = SOURCE_READING[source]
    rows, parts, odors = [], {q: [] for q in STRENGTH_PARTS}, None
    for n in names:
        p = views_dir() / f'{reading}__{n}.parquet'
        if not p.exists():
            continue
        d = pd.read_parquet(p)
        d = d[(d['half'].astype(str) == 'all') & d['wiring'].astype(str).isin(T_WIRINGS)].set_index('wiring')
        if set(d.index) < set(T_WIRINGS):
            continue
        od = [c.split(':', 1)[1] for c in d.columns if c.startswith('strength/rate:')]
        odors = od if odors is None else odors
        for w in T_WIRINGS:
            rows.append((n, w))
            for q in STRENGTH_PARTS:
                parts[q].append(d.loc[w, [f'{q}:{o}' for o in odors]].to_numpy(float))
    if not rows:
        raise FileNotFoundError(f'no saved views of {list(names)} at {reading} in {views_dir()}')
    return Model(rows=rows, parts={q: np.vstack(parts[q]) for q in STRENGTH_PARTS}, odors=list(odors))


def recorded_cells(source: str) -> Dict[str, Cells]:
    """P1's or P3's complete flies from E134's locked population: per fly its cells' values and responses."""
    from data_prep import stage_population_data as D
    rec = D.load_population(*SOURCE_POPULATION[source])
    out = {}
    for pop in PF.fly_populations(rec):
        out[str(pop.name)] = Cells(values=pop.values.to_numpy(float), responds=pop.responds.to_numpy(float),
                                   odors=[str(o) for o in pop.values.columns])
    return out


def model_fly_cells(cache: Optional[Path] = None) -> Dict[str, Cells]:
    """P2's complete flies: the family's 72 megamat model flies (E147's step 1), each read at megamat's somata as E147
    reads it (kcq.stage_readings' `read_run` against megamat's four flies, APL on); cached in `cache` (default
    results/E159_older_megamat_somata/part_p_model_fly_cells.parquet)."""
    p = Path(cache) if cache is not None else results_dir() / 'part_p_model_fly_cells.parquet'
    if not p.exists():
        from experiments import E136_stage_population_fit as E136m
        from experiments import E147_megamat_input_flies as E147
        from kcq import stage_readings as R
        lock, flies, rows = R.require_lock(), R.FlyCache(), []
        for w in E147.WIRINGS:
            for f in E147.FLY_LABELS:
                tag = E147.point_tag(P2_SETTING, 'megamat', f, w)
                run = R.load_step3_run(tag, dirs=E147.run_dirs(P2_STEP, P2_SETTING, w, f))
                rd = R.read_run(run, stages=['kc_soma'], lock=lock, flies=flies, seed_index=E136m.seed_index(w))
                pop = rd.populations[('kc_soma', 'megamat', 'on')]
                units = pd.Index([str(i[0]) if isinstance(i, tuple) else str(i) for i in pop.values.index])
                v = pop.values.set_axis(units, axis=0).stack(future_stack=True).rename('value')
                r = pop.responds.set_axis(units, axis=0).stack(future_stack=True).rename('responds')
                d = pd.concat([v, r], axis=1).rename_axis(['unit', 'odor']).reset_index()
                rows.append(d.assign(fly=f'{f}_{w}', unit=d['unit'].astype(str)))
                del rd, run
        df = pd.concat(rows, ignore_index=True)
        tmp = p.with_name(f'.{p.name}.{_host()}.tmp')
        df.to_parquet(tmp, index=False)
        tmp.replace(p)
    df = pd.read_parquet(p)
    out = {}
    for f, d in df.groupby('fly', sort=True):
        V = d.pivot(index='unit', columns='odor', values='value')
        Rs = d.pivot(index='unit', columns='odor', values='responds').reindex(index=V.index, columns=V.columns)
        out[str(f)] = Cells(values=V.to_numpy(float), responds=Rs.to_numpy(float), odors=[str(o) for o in V.columns])
    return out


# ---------------------------------------------------------------------------
# the score

def score_population(source: str, cells: Mapping[str, Cells], layout: Layout, model: Model, names: Sequence[str],
                     n: int = N_DEALS, seed: int = DEAL_SEED, thresholds: Mapping = THRESHOLDS
                     ) -> Tuple[pd.DataFrame, Dict[str, Optional[dict]]]:
    """One population's deals under each rule: per deal the ρ over `names` between its values and the complete
    values (the deal's flies read complete on the layout's odors), and per rule E152's `recovers` (None for the anchor
    rule where no odor was given to every read recording)."""
    odors = [o for o in layout.odors if o in set(model.odors) and all(o in set(c.odors) for c in cells.values())]
    per = P2_PER_DEAL if source == 'P2' else None
    deals = planted_deals(list(cells), layout, n=n, seed=seed, per_deal=per, label=source)
    anchors = recording_anchors(layout, odors)
    rows = []
    for d in deals:
        cv = complete_values(cells, d.flies, odors, model, names)
        for rule in RULES:
            if rule == 'anchor' and not anchors:
                continue
            v = deal_values(cells, d, layout, odors, model, rule, names, anchors)
            rows.append(dict(key=f'{source}__{rule}__deal{d.index:03d}', source=source, rule=rule, deal=d.index,
                             rho=rho(v, cv), n_odors=len(odors), anchors='|'.join(anchors)))
    df = pd.DataFrame(rows)
    classes = {}
    for rule in RULES:
        r = df.loc[df.rule == rule, 'rho'].to_numpy(float) if len(df) else np.array([])
        classes[rule] = E152P.recovers(r, thresholds) if len(r) else None
    return df, classes


def score_part_p(lock: Mapping) -> dict:
    """Part P from disco's lock: the layout (its 'part_p' section: 'layout' path and sha256, 'n_deals', 'seed',
    'thresholds'), P1 of record and P2, P3 beside; writes the outputs (the module docstring)."""
    raise NotImplementedError("part P's score waits for disco's lock (its 'part_p' section)")


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('cells', 'p'))
    a = ap.parse_args(argv)
    if a.part == 'cells':
        print(f'P2 model flies: {len(model_fly_cells())}', flush=True)
    else:
        from experiments import E159_older_megamat_somata as E159
        print(json.dumps(score_part_p(E159.require_lock()), indent=1, default=str), flush=True)


if __name__ == '__main__':
    main()

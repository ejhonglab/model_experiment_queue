#!/usr/bin/env python3
"""E152, the stage errors through the odors' sampling, with the two rules for partial panels on planted partial panels
(experiment_priorities.md, E152; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 10:51;
moved in by viki under the idle-host rule 2026-11-29 11:10; disco's parts claimed 2026-11-29 11:11: the lock, the stub,
step 0, part A, the score and the write-up; hal's: part B, experiments/E152_classes_by_odors.py; viki's: part C,
experiments/E152_planted_panels.py). No simulation and no fit: everything is read from saved runs and saved per-odor
parts.

Part A reads the saved settings at megamat's stages and at the held-out somata on parts of each panel's odors (each
part by its own view: strength a multiple of the mean over the part, sharing on the pairs inside it, the one-fly unit
and the floor on the part, from the same flies). Part B (hal's) recomputes the strength parts of every class since
E136 on parts of the odors. Part C (viki's) reads E137's two rules for partial panels on complete panels dealt at
random into partial ones.

The interface for hal's and viki's parts (every name below is in this module):
- The readings (READINGS: name -> Reading(key, panel, role, stage)): megamat's four stages 'megamat/pn_dendrite',
  'megamat/pn_bouton', 'megamat/kc_claw', 'megamat/kc_soma' and the megamat stage error 'megamat/stage_error' (17
  odors; 7, 5, 4 and 4 flies); 'validation2/k' (validation2's six as scored, 15 odors), 'cmix' (the control mixtures,
  8 entries, 4 flies), 'apl16/on' (11 recordings) and 'apl16/off' (8), 16 odors; beside ('beside' role): 'kmix' (the
  kiwi mixtures, never a verdict), 'validation2/i' and 'validation2/j' (E151's sets on their 10 odors).
  `reading_odors(reading)` (the reading's odors, in the panel's order), `reading_flies(reading)` (its flies, in the
  reference's order), VERDICT_READINGS (the six readings (a) to (d) are read on), MEGAMAT_READINGS, HELDOUT_READINGS.
- The settings and their sets: SETTINGS, SETTING_SETS and LADDERS (E150's 27, the nine at pn_inhadd 1000, the five at
  the family's normalization, the nine fit points, the two ladders); MEGAMAT_SETTINGS (E143's 23) and
  MEGAMAT_SETTINGS_WITHOUT_E135 (19); `pn_dedup(stage, names, table)` (at the PN stages, settings whose saved parts
  are identical on every wiring count once, the first in order).
- The draws, deterministic from the lock's seeds (DRAW_SEED; every function returns the same list on every host):
  `leave_one_out(reading)` -> [(label, part)] (every odor in turn, and at a mixture panel the mixture with all its
  dilutions, label 'mixture'); `halves(reading)` -> [(half_a, half_b)] (N_HALVES seeded splits of the odors into two
  disjoint halves, floor(n / 2) and the rest; every split of a mixture panel's 8 entries, 35); `by_size(reading,
  size)` -> [part] (N_BY_SIZE seeded parts of SIZES 6, 9, 12 where the panel holds more); `crossed(reading)` ->
  [(flies_a, odors_a, flies_b, odors_b)] (one half of the flies on one half of the odors against the other flies on
  the other odors, up to MAX_CROSSED, seeded beyond); `two_thirds()` -> [{reading: part}] (N_TWO_THIRDS seeded draws
  of two thirds of every panel's odors at once, part B's); megamat's five readings take the same parts of the 17 odors
  (`draw_panel(reading)` is 'megamat' for them). `part_label(part)` names a part.
- A part's view (the entry's definition): `part_view(fly_parts, model_parts, odors, views=('strength', 'sharing'),
  mode='own')` -> PartView (per view the error of every model row in the part's own one-fly units, the units, the
  flies' mean): from the saved as-scored parts (flies x entries, rows x entries, '<view>/<part>' keys), on a part of
  the odors; strength each odor's value as a multiple of the mean over the part (model and every fly), sharing the
  pairs inside the part, the units from the same flies on the part; mode 'entries' is the entries' view (the as-scored
  multiples on the part's entries, the error and the unit over them). `part_floor(fly_parts, odors, ...)` the floor on
  the part. `part_errors(reading, odors, half='all', names=None, wirings=WIRINGS, mode='own')` -> DataFrame (name,
  wiring, strength, sharing): every saved setting's errors on a part of a reading's odors, per wiring, from part A's
  saved parts (results/E152_odor_sampling/views/parts_<reading>.parquet; megamat from E148's settings views), against
  all the reading's flies or a half's own reading ('sub:<indices>').
- The re-read reading (breadth on a part): `reread(run, wiring, reading, odors, half=None)` -> (views, scores), E151's
  set reading on a list of odors with the flies' curve and noise set on the part.
- A deal (part C): `deals(reading, n=N_DEALS, seed=DEAL_SEED, anchors='panel')` -> [Deal(index, sets, anchors)],
  each set a DealSet(flies, odors): the reading's flies dealt at random into three sets (two for fewer than six flies),
  each set given the three anchor odors and a random half of the others, every odor in one set at least. Anchors
  'panel': validation2's six paa, PEA and guai (the real panel's), elsewhere a seeded triple per deal; 'seeded': a
  seeded triple per deal everywhere (validation2's beside). DEAL_READINGS are the readings dealt.
- Folders: `results_dir()` (<shared>/results/E152_odor_sampling/), `local_dir(part='')`
  (outputs/E152_odor_sampling/); `require_lock()` (the committed lock, its files checked; PermissionError before it).
- The score's calls: hal's `experiments/E152_classes_by_odors.py` `score_part_b(lock) -> dict` and viki's
  `experiments/E152_planted_panels.py` `score_part_c(lock) -> dict`, each with 'outcomes' (the letters of (h) and (i)
  respectively) and its tables; `--part score` records why where a module is missing.

Design (the entry's): step 0 (`--part step0`: the identities, the re-read check, the prediction per class); part A
(`--part views` keeps the per-odor parts of every saved setting at the held-out somata on all eight wirings and for
every half's own reading; `--part part_a` its steps 1 to 4); part B (hal's), part C (viki's); the score (`--part
score`); the write-up tables (analyses/E152_writeup_tables.py, every table with a `key` column of ASCII row names).

Holds (CLAUDE.md, the entry): nothing run, fitted, searched or weighted; no setting chosen by a held-out panel, by a
part of one or by a part of its odors; no measure, class or yardstick changed; validation2 read as a held-out panel,
nothing chosen from E138's readings of it; Pratyush's hemibrain only; Remy's processed data without the bouton fly
2022-10-21 fly02 and her older megamat flies; Yang's processed products only.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E152_odor_sampling --part lock     # then commit experiments/E152_lock.json
    ./venv/bin/python -u -m experiments.E152_odor_sampling --part step0
    OMP_NUM_THREADS=1 nice -n 10 ./venv/bin/python -u -m experiments.E152_odor_sampling --part views
    ./venv/bin/python -u -m experiments.E152_odor_sampling --part part_a
    ./venv/bin/python -u -m experiments.E152_odor_sampling --part score
"""
from __future__ import annotations

import argparse
import itertools
import json
import socket
import time
import zlib
from collections import namedtuple
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E150_heldout_panels_calyx as E150
from experiments import E151_validation2_other_flies as E151
from kcq import harness as H

EXPERIMENT = 'E152_odor_sampling'
SCRIPT = 'experiments/E152_odor_sampling.py'
PART_B_MODULE = 'experiments/E152_classes_by_odors.py'
PART_C_MODULE = 'experiments/E152_planted_panels.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E152_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 10:51'
S_WIRINGS, T_WIRINGS, WIRINGS = E150.S_WIRINGS, E150.T_WIRINGS, E150.WIRINGS
VIEWS = E150.VIEWS
PART_VIEWS: Tuple[str, ...] = ('strength', 'sharing')       # read from the saved parts; breadth only where re-read

# ---------------------------------------------------------------------------
# the readings

Reading = namedtuple('Reading', 'key panel role stage')
MEGAMAT_STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
READINGS: Dict[str, Reading] = {
    **{f'megamat/{s}': Reading(f'{s}/megamat/on', 'megamat', 'verdict' if s in ('kc_claw', 'kc_soma') else 'stage', s)
       for s in MEGAMAT_STAGES},
    'megamat/stage_error': Reading('stage_error/megamat/on', 'megamat', 'stage', 'stage_error'),
    'validation2/k': Reading('kc_soma/validation2/on', 'validation2', 'verdict', 'kc_soma'),
    'cmix': Reading('kc_soma/cmix/on', 'cmix', 'verdict', 'kc_soma'),
    'apl16/on': Reading('kc_soma/apl16/on', 'apl16', 'verdict', 'kc_soma'),
    'apl16/off': Reading('kc_soma/apl16/off', 'apl16', 'verdict', 'kc_soma'),
    'kmix': Reading('kc_soma/kmix/on', 'kmix', 'beside', 'kc_soma'),
    'validation2/i': Reading('kc_soma/validation2/on', 'validation2', 'beside', 'kc_soma'),
    'validation2/j': Reading('kc_soma/validation2/on', 'validation2', 'beside', 'kc_soma'),
}
MEGAMAT_READINGS: Tuple[str, ...] = tuple(r for r in READINGS if r.startswith('megamat/'))
HELDOUT_READINGS: Tuple[str, ...] = tuple(r for r in READINGS if not r.startswith('megamat/'))
# the readings (a) to (d) are read on, on strength over the nine
VERDICT_READINGS: Tuple[str, ...] = ('megamat/kc_claw', 'megamat/kc_soma', 'validation2/k', 'cmix', 'apl16/on',
                                     'apl16/off')
MIXTURE_READINGS: Tuple[str, ...] = ('cmix', 'kmix')


def reading_odors(reading: str) -> Tuple[str, ...]:
    """A reading's odors in the panel's order: megamat's 17; validation2's sets' odors (E151's SETS_OF_FLIES); the
    mixture panels' 8 entries; the APL16 panel's 16."""
    from data_prep import stage_population_data as D
    rd = READINGS[reading]
    panel = list(D.panel_odors(rd.panel))
    if rd.panel == 'validation2':
        od = set(E151.SETS_OF_FLIES[reading.split('/')[1]]['odors'])
        return tuple(o for o in panel if o in od)
    return tuple(panel)


def reading_flies(reading: str) -> Tuple[str, ...]:
    """A reading's flies in its reference's order: megamat's stages E148's `stage_flies`, validation2's sets E151's,
    every other held-out panel E150's `panel_flies` (all its flies); the stage error has none of its own."""
    rd = READINGS[reading]
    if reading == 'megamat/stage_error':
        return ()
    if rd.panel == 'megamat':
        from experiments import E148_megamat_other_views as M
        return tuple(str(f) for f in M.stage_flies(rd.stage).flies)
    if rd.panel == 'validation2':
        return tuple(E151.SETS_OF_FLIES[reading.split('/')[1]]['flies'])
    return tuple(E150.panel_flies(rd.key))


def draw_panel(reading: str) -> str:
    """The panel whose odors a reading's draws are of: megamat's five readings share megamat's parts."""
    return 'megamat' if reading in MEGAMAT_READINGS else reading


def mixture_group(reading: str) -> Tuple[str, ...]:
    """A mixture panel's mixture with all its dilutions (its entries named after the panel, e.g. 'cmix0', 'cmix-1',
    'cmix-2'); () elsewhere."""
    if reading not in MIXTURE_READINGS:
        return ()
    return tuple(o for o in reading_odors(reading) if o.startswith(READINGS[reading].panel))


# ---------------------------------------------------------------------------
# the settings and their sets

SETTINGS, SETTING_SETS, LADDERS = E150.SETTINGS, E150.SETS, E150.LADDERS
NINE = 'inhadd1000'
MEGAMAT_SETTINGS: Tuple[str, ...] = (
    'family', 'E136:A0', 'E136:A1', 'E136:A2', 'E136:A3', 'E136:A4', 'E139:F_inhadd100', 'E139:F_inhadd314',
    'E139:F_inhadd1000', 'E139:F_inhadd3141', 'E139:B_inhadd314', 'E139:B_inhadd1000', 'E139:K_inhadd1000',
    'E139:A0_inhadd314', 'E141:D1.8_inhadd1000', 'E141:D5.8_inhadd1000', 'E141:N_inhadd1000', 'E141:G_inhadd1000',
    'E141:S_inhadd1000', 'E135:R1', 'E135:rung', 'E135:imposed', 'E135:imposed_dff')      # E143's 23 (`setting_names`)
E135_ARMS: Tuple[str, ...] = ('E135:R1', 'E135:rung', 'E135:imposed', 'E135:imposed_dff')
MEGAMAT_SETTINGS_WITHOUT_E135: Tuple[str, ...] = tuple(s for s in MEGAMAT_SETTINGS if s not in E135_ARMS)
PN_DEDUP_TOL = 1e-12


def pn_dedup(stage: str, names: Sequence[str], table: pd.DataFrame) -> List[str]:
    """At the PN stages, the settings of `names` with those whose saved parts (`table`: rows name, wiring, part,
    entry, value at that stage) are identical within PN_DEDUP_TOL on every wiring and entry to an earlier one left
    out (they share one PN stage and count once); every name at the other stages."""
    if stage not in ('pn_dendrite', 'pn_bouton'):
        return list(names)
    keep: List[str] = []
    vecs: Dict[str, np.ndarray] = {}
    t = table.sort_values(['wiring', 'part', 'entry'], kind='stable')
    for n in names:
        x = t[t['name'] == n]
        if not len(x):
            continue
        v = x['value'].to_numpy(dtype=float)
        if any(len(vecs[k]) == len(v) and np.allclose(vecs[k], v, rtol=0, atol=PN_DEDUP_TOL, equal_nan=True)
               for k in keep):
            continue
        keep.append(n)
        vecs[n] = v
    return keep


# ---------------------------------------------------------------------------
# the draws (deterministic from DRAW_SEED; the lock fixes them)

DRAW_SEED = 0
N_HALVES = 200
N_MIXTURE_SPLITS = 35
SIZES: Tuple[int, ...] = (6, 9, 12)
N_BY_SIZE = 200
MAX_CROSSED = 1000
N_TWO_THIRDS = 200
N_DEALS, DEAL_SEED = 200, 0
VALIDATION2_ANCHORS: Tuple[str, ...] = ('paa', 'PEA', 'guai')
DEAL_READINGS: Tuple[str, ...] = ('validation2/k', 'megamat/kc_soma', 'apl16/on', 'apl16/off')


def _rng(*names) -> np.random.Generator:
    """A generator seeded by DRAW_SEED and the names (crc32 of each), the same on every host."""
    return np.random.default_rng([DRAW_SEED] + [zlib.crc32(str(n).encode()) for n in names])


def part_label(part: Sequence[str]) -> str:
    """A part's name: its odors joined by '+', in the order given."""
    return '+'.join(part)


def leave_one_out(reading: str) -> List[Tuple[str, Tuple[str, ...]]]:
    """Every odor left out in turn ((odor, the other odors)), and at a mixture panel the mixture with all its dilutions
    ('mixture', the components)."""
    od = reading_odors(reading)
    out = [(o, tuple(x for x in od if x != o)) for o in od]
    grp = mixture_group(reading)
    if grp:
        out.append(('mixture', tuple(x for x in od if x not in grp)))
    return out


def halves(reading: str) -> List[Tuple[Tuple[str, ...], Tuple[str, ...]]]:
    """Two disjoint halves of a reading's odors: N_HALVES seeded splits (floor(n / 2) and the rest; megamat's readings
    the same splits of the 17), and at a mixture panel every split of its 8 entries into 4 and 4 (35, the half with
    the first entry first)."""
    od = list(reading_odors(reading))
    n = len(od)
    if reading in MIXTURE_READINGS:
        out = []
        for a in itertools.combinations(range(n), n // 2):
            if 0 not in a:
                continue
            out.append((tuple(od[i] for i in a), tuple(od[i] for i in range(n) if i not in a)))
        return out
    rng = _rng('halves', draw_panel(reading))
    out = []
    for _ in range(N_HALVES):
        p = rng.permutation(n)
        a, b = sorted(p[:n // 2]), sorted(p[n // 2:])
        out.append((tuple(od[i] for i in a), tuple(od[i] for i in b)))
    return out


def by_size(reading: str, size: int) -> List[Tuple[str, ...]]:
    """N_BY_SIZE seeded parts of `size` odors (SIZES), where the reading holds more odors; [] otherwise."""
    od = list(reading_odors(reading))
    if len(od) <= int(size):
        return []
    rng = _rng('size', int(size), draw_panel(reading))
    return [tuple(od[i] for i in sorted(rng.choice(len(od), size=int(size), replace=False))) for _ in range(N_BY_SIZE)]


def fly_splits(reading: str) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """A reading's splits of its flies (E150's: every split where at most 35, else 200 seeded halves; validation2's
    sets E151's), as indices into `reading_flies`."""
    rd = READINGS[reading]
    if rd.panel == 'validation2':
        return E151.set_splits(reading.split('/')[1])
    if rd.panel == 'megamat':
        from experiments import E143_megamat_fly_sampling as E143m
        return E143m.stage_splits(len(reading_flies(reading)))
    return E150.panel_splits(rd.key)


def crossed(reading: str) -> List[Tuple[Tuple[int, ...], Tuple[str, ...], Tuple[int, ...], Tuple[str, ...]]]:
    """One half of the flies on one half of the odors against the other flies on the other odors: every combination
    of a split of the flies (`fly_splits`) and a split of the odors (`halves`), both ways of pairing them, up to
    MAX_CROSSED; beyond, MAX_CROSSED of them drawn without replacement (seeded)."""
    fs, os_ = fly_splits(reading), halves(reading)
    combos = [(fa, oa, fb, ob) for (fa, fb) in fs for (oa, ob) in os_] + \
             [(fa, ob, fb, oa) for (fa, fb) in fs for (oa, ob) in os_]
    if len(combos) <= MAX_CROSSED:
        return combos
    pick = _rng('crossed', reading).choice(len(combos), size=MAX_CROSSED, replace=False)
    return [combos[i] for i in sorted(pick)]


def two_thirds() -> List[Dict[str, Tuple[str, ...]]]:
    """N_TWO_THIRDS seeded draws of two thirds (rounded) of every panel's odors at once (part B's): per draw, each
    reading's part (megamat's five readings the same part)."""
    rng = _rng('two_thirds')
    out = []
    for _ in range(N_TWO_THIRDS):
        d, by_panel = {}, {}
        for r in READINGS:
            pan = draw_panel(r)
            if pan not in by_panel:
                od = list(reading_odors(r))
                k = int(round(2 * len(od) / 3))
                by_panel[pan] = tuple(od[i] for i in sorted(rng.choice(len(od), size=k, replace=False)))
            d[r] = by_panel[pan]
        out.append(d)
    return out


DealSet = namedtuple('DealSet', 'flies odors')
Deal = namedtuple('Deal', 'index sets anchors')


def deals(reading: str, n: int = N_DEALS, seed: int = DEAL_SEED, anchors: str = 'panel') -> List[Deal]:
    """Part C's deals of a complete panel: its flies dealt at random into three sets (two for fewer than six flies),
    as evenly as possible; each set given the three anchor odors and a random half (rounded up) of the others, every
    other odor in one set at least (each is first given to one set in turn, then each set is filled up to its half at
    random). Anchors 'panel': validation2's six VALIDATION2_ANCHORS, elsewhere a seeded triple per deal; 'seeded': a
    seeded triple per deal everywhere."""
    fl = list(reading_flies(reading))
    od = list(reading_odors(reading))
    n_sets = 3 if len(fl) >= 6 else 2
    rng = np.random.default_rng([int(seed)] + [zlib.crc32(f'{reading}|{anchors}'.encode())])
    out = []
    for d in range(int(n)):
        pf = rng.permutation(len(fl))
        groups = [sorted(int(i) for i in pf[k::n_sets]) for k in range(n_sets)]
        if anchors == 'panel' and reading == 'validation2/k':
            anc = tuple(VALIDATION2_ANCHORS)
        else:
            anc = tuple(od[i] for i in sorted(rng.choice(len(od), size=3, replace=False)))
        others = [o for o in od if o not in anc]
        half = int(np.ceil(len(others) / 2))
        po = [others[i] for i in rng.permutation(len(others))]
        given = [set() for _ in range(n_sets)]
        for i, o in enumerate(po):
            given[i % n_sets].add(o)
        for g in given:
            rest = [o for o in others if o not in g]
            add = max(0, half - len(g))
            if add:
                g.update(rest[i] for i in rng.choice(len(rest), size=min(add, len(rest)), replace=False))
        sets = [DealSet(flies=tuple(fl[i] for i in grp), odors=tuple(o for o in od if o in anc or o in g))
                for grp, g in zip(groups, given)]
        out.append(Deal(index=d, sets=sets, anchors=anc))
    return out


# ---------------------------------------------------------------------------
# a part's own view and the entries' view

PartView = namedtuple('PartView', 'errors views units mean odors mode')
STRENGTH_PARTS: Tuple[str, ...] = ('strength/rate', 'strength/mean')
SHARING_PARTS: Tuple[str, ...] = ('sharing/who', 'sharing/how_strongly')
PAIR_SEP = '|'


def _pair_odors(entry: str) -> Tuple[str, str]:
    a, _, b = str(entry).partition(PAIR_SEP)
    return a, b


def part_entries(part: str, entries: Sequence[str], odors: Sequence[str]) -> List[str]:
    """A part's entries inside a part of the odors: strength the odors, sharing the pairs with both odors in it."""
    od = set(odors)
    if part.startswith('sharing/'):
        return [e for e in entries if all(x in od for x in _pair_odors(e))]
    return [e for e in entries if e in od]


def restrict(table: pd.DataFrame, part: str, odors: Sequence[str], mode: str = 'own') -> pd.DataFrame:
    """A part's table (rows x entries, as scored) on a part of the odors: its entries inside the part, and for
    strength in 'own' mode each row's values as multiples of its mean over the part (the as-scored multiples share one
    factor per row, which cancels); 'entries' keeps the as-scored multiples."""
    cols = part_entries(part, list(table.columns), odors)
    x = table[cols].astype(float)
    if mode == 'own' and part in STRENGTH_PARTS:
        m = x.mean(axis=1, skipna=True)
        x = x.div(m.where(m > 0), axis=0)
    return x


def part_view(fly_parts: Mapping[str, pd.DataFrame], model_parts: Mapping[str, pd.DataFrame], odors: Sequence[str],
              views: Sequence[str] = PART_VIEWS, mode: str = 'own', fly_weights: Optional[np.ndarray] = None
              ) -> PartView:
    """A part of the odors read by its own view (the entry's definition; `mode` 'entries' the entries' view): every
    model row's error per view in the part's one-fly units, from the saved as-scored parts ('<view>/<part>' ->
    flies x entries and rows x entries, the same entries). Each part's error is the root mean square over the part's
    entries of the row minus the flies' mean (weighted by `fly_weights`, e.g. a half's, default all the flies), over
    the part's one-fly unit (kcq.population_fit's: the root mean squared distance of one fly from the mean of the
    others, over the part's entries, from all the flies given); a view's error the root mean square of its parts'
    (kcq.population_fit's score_rows). Returns PartView(errors: DataFrame rows x views, views: per part the errors,
    units: per part, mean: per part the flies' mean, odors, mode)."""
    from kcq import population_fit as PF
    per, units, means = {}, {}, {}
    for view in views:
        for q in [q for q in model_parts if q.startswith(f'{view}/') and q in fly_parts]:
            F = restrict(fly_parts[q], q, odors, mode)
            M = restrict(model_parts[q], q, odors, mode).reindex(columns=F.columns)
            A = F.to_numpy(dtype=float)
            units[q] = PF._one_fly_unit(A)
            if fly_weights is None:
                mu = PF._nanmean_rows(A)
            else:
                w = np.asarray(fly_weights, dtype=float)
                fin = np.isfinite(A)
                with np.errstate(invalid='ignore', divide='ignore'):
                    mu = (w @ np.where(fin, A, 0.0)) / (w @ fin.astype(float))
            means[q] = pd.Series(mu, index=F.columns)
            D = M.to_numpy(dtype=float) - mu[None, :]
            ok = np.isfinite(D)
            with np.errstate(invalid='ignore', divide='ignore'):
                rms = np.sqrt(np.where(ok, D ** 2, 0.0).sum(axis=1) / np.maximum(ok.sum(axis=1), 1))
            per[q] = pd.Series(np.where(ok.any(axis=1), rms, np.nan) / units[q], index=M.index)
    errs = {}
    for view in views:
        qs = [q for q in per if q.startswith(f'{view}/')]
        if qs:
            errs[view] = np.sqrt(np.mean([per[q].to_numpy() ** 2 for q in qs], axis=0))
    idx = next(iter(per.values())).index if per else pd.Index([])
    return PartView(errors=pd.DataFrame(errs, index=idx), views=per, units=units, mean=means, odors=tuple(odors),
                    mode=mode)


def part_floor(fly_parts: Mapping[str, pd.DataFrame], odors: Sequence[str], views: Sequence[str] = PART_VIEWS,
               mode: str = 'own', n_boot: int = 1000, seed: int = 0) -> Dict[str, float]:
    """The floor on a part of the odors (kcq.population_fit's floor on the part's own view of the same flies): per view
    the mean over resampled sets of the flies of their error against the measured set."""
    from kcq import population_fit as PF
    parts = {q: restrict(df, q, odors, mode) for q, df in fly_parts.items()
             if any(q.startswith(f'{v}/') for v in views)}
    flies = list(next(iter(parts.values())).index)
    ref = PF._reference_from_parts(parts, flies, list(odors), ())
    fl = PF.floor_summary(PF.floor(ref, n_boot=n_boot, seed=seed))
    return {v: float(fl[f'view_{v}']) for v in views if f'view_{v}' in fl}


def part_errors(reading: str, odors: Sequence[str], half: str = 'all', names: Optional[Sequence[str]] = None,
                wirings: Sequence[str] = WIRINGS, mode: str = 'own') -> pd.DataFrame:
    """Every saved setting's errors on a part of a reading's odors (`part_view`), per wiring: rows name, wiring and
    one column per view of PART_VIEWS, against all the reading's flies ('all') or by a half's own reading
    ('sub:<indices>', the half's mean in the part's units of all the flies). From part A's saved parts
    (results/E152_odor_sampling/views/parts_<reading>.parquet, `--part views`) at the held-out somata and E148's
    settings views at megamat. The megamat stage error is the root mean square of the four stages' errors on the
    part."""
    raise NotImplementedError('part A first (the lock, then --part views)')


# ---------------------------------------------------------------------------
# the re-read reading

def reread(run, wiring: str, reading: str, odors: Sequence[str], half: Optional[Sequence[int]] = None):
    """A run's KC somata at a held-out reading re-read on a part of its odors (E151's set reading on a list of odors,
    with the flies' curve and noise set on the part): (views, scores) with breadth on the part."""
    raise NotImplementedError('after the lock')


# ---------------------------------------------------------------------------
# folders and the lock

DIRS: Dict[str, Path] = {}


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


def results_dir() -> Path:
    """<shared>/results/E152_odor_sampling/ (created); DIRS['results'] in tests."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E152_odor_sampling/[<part>/] in this checkout (created)."""
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def lock_contents() -> dict:
    """The lock's contents (the entry's definitions, before any statistic beyond the probe)."""
    raise NotImplementedError


def part_lock() -> dict:
    """Writes the lock (results/.../lock.json and experiments/E152_lock.json, the same bytes)."""
    raise NotImplementedError


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy), its files
    checked; PermissionError otherwise."""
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
# step 0, part A, the score

def part_step0() -> dict:
    raise NotImplementedError


def part_views(jobs: int = 1) -> dict:
    raise NotImplementedError


def part_part_a() -> dict:
    raise NotImplementedError


def part_score() -> dict:
    """Part A's classes and outcomes with hal's `E152_classes_by_odors.score_part_b(lock)` and viki's
    `E152_planted_panels.score_part_c(lock)` where they exist (why recorded where not)."""
    raise NotImplementedError


PARTS: Tuple[str, ...] = ('lock', 'step0', 'views', 'part_a', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--jobs', type=int, default=1, help='--part views: processes')
    a = ap.parse_args(argv)
    fn = globals()[f'part_{a.part}']
    print(json.dumps(fn(a.jobs) if a.part == 'views' else fn(), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

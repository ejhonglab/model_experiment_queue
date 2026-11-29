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
    """The panel whose odors a reading's draws are of: megamat's five readings share megamat's parts, and the APL16
    somata with APL on and off the APL16 panel's; every other reading its own."""
    if reading in MEGAMAT_READINGS:
        return 'megamat'
    return 'apl16' if reading.startswith('apl16/') else reading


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
    MAX_CROSSED; beyond, MAX_CROSSED of them drawn without replacement (seeded). At megamat the flies' split is E136's
    alone (the only one saved by each half's own reading)."""
    if reading in MEGAMAT_READINGS:
        from experiments import E143_megamat_fly_sampling as E143m
        a, b = E143m.e136_split(len(reading_flies(reading)))
        fs = [(tuple(sorted(a)), tuple(sorted(b)))]
    else:
        fs = fly_splits(reading)
    os_ = halves(reading)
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
# the lock's definitions

ENTRY = 'experiment_priorities.md item E152 (proposed and moved by viki 2026-11-29 11:10)'
# how each reading's model and flies are read on the whole panel (the views a part is cut from)
READING_OF: Dict[str, str] = {
    **{f'megamat/{s}': "E148's settings views (E136's reading: all the stage's flies, and E136's split by each half's "
                       'own reading), on all eight wirings' for s in MEGAMAT_STAGES},
    'megamat/stage_error': 'the root mean square of the four stages\' errors on the same part (each in its part units)',
    'validation2/k': "E150's as scored: all 20 flies set the curve and the noise, the six's reference; each half of the "
                     "six by its own flies (E151's set k halves); set k's own reading (E151's) beside for sets i and j",
    'cmix': "E150's: all the flies, and each half of every split by its own flies",
    'apl16/on': "E150's: all the flies, and each half of the 200 seeded splits by its own flies",
    'apl16/off': "E150's: all the flies, and each half of every split by its own flies",
    'kmix': "E150's: all the flies, and each half of every split by its own flies",
    'validation2/i': "E151's set i by its own reading (its eight flies set the curve and the noise), and its halves",
    'validation2/j': "E151's set j by its own reading, and its halves",
}
MEGAMAT_SETS: Dict[str, Tuple[str, ...]] = {
    NINE: SETTING_SETS[NINE], 'megamat23': MEGAMAT_SETTINGS, 'megamat19': MEGAMAT_SETTINGS_WITHOUT_E135,
    'family_norm': SETTING_SETS['family_norm']}
# step 4's falls: (label, setting); the sign as scored is a fall (the family's error minus the setting's) above 0
FALL_SETTINGS: Dict[str, str] = {'A1': 'E136:A1', 'F': 'E139:F_inhadd1000', 'K': 'E139:K_inhadd1000',
                                 'B': 'E139:B_inhadd1000', 'D1.8': 'E141:D1.8_inhadd1000',
                                 'D5.8': 'E141:D5.8_inhadd1000', 'X': 'E145_X', 'F_refit': 'E145_F', 'W': 'E145_W'}
AGREE_MEDIAN, AGREE_SHARE = E150.AGREE_MEDIAN, E150.AGREE_SHARE
RULE2 = 0.8                      # rule 2's consistency, given beside "carries"
RESTS_RHO = 0.5                  # "rests on one odor": the order's rho with the whole panel's below this
STANDS_SHARE = 0.95              # "stands through the odors": the sign as scored on this share of the halves
RECOVERS_MEDIAN, RECOVERS_MIN, RECOVERS_SHARE = 0.8, 0.5, 0.95
REREAD_TOL, REREAD_RHO = 0.02, 0.9
IDENTITY_TOL = 1e-12
N_REREAD_SPLITS = 20             # the re-read reading on every one-odor-left-out part and the first 20 splits
VIEW_RULES: Dict[str, str] = {
    'own': "a part's own view: the model and the flies read once, as scored, on the whole panel; on a part, strength is "
           "each odor's value as a multiple of the mean over the part (model and every fly), sharing the pairs inside "
           "the part, the one-fly unit and the floor on the part from the same flies (`part_view`, mode 'own')",
    'entries': "the entries' view: the as-scored multiples, the error and the unit over the part's entries (mode "
               "'entries')",
    'without': "E143's: the left-out odors' strength entries count as matching (difference 0), the number of entries "
               "and the whole panel's units kept (mode 'without'; step 0's identity with E143's somata without aa)",
    'values': "a setting's value is the mean over T of each wiring's error (E150's), NaN unless all four are read; at "
              "megamat against all the stage's flies, E136's held-out half beside; the family's spread on a part is the "
              "SD (ddof 1) over its eight wirings",
    'halves_of_flies': "a half of the flies is read by its own flies and scored against its own mean in the part's units "
                       "of all the reading's flies (E150's keep_units); at megamat only E136's split is saved by each "
                       "half's own reading",
}
REREAD_RULES: Dict[str, str] = {
    'part': "the re-read reading (the entry's): the reading's flies (validation2's six as scored: all 20) set the curve "
            "and the noise on the part's odors (kcq.stage_readings' read_stage on the part, the model's values on the "
            "part's odors against the flies' trial means on them), the reference the reading's flies on the part with "
            "E134's breadth edges for its size; it gives breadth on a part",
    'panel': "E151's set reading on a list of odors (the curve and the noise on the panel's odors, the reference on the "
             "part): the identity with E151's rows of set k on the odors it shares with i and with j",
    'where': f"at the held-out somata, on every one-odor-left-out part and on both halves of the first "
             f"{N_REREAD_SPLITS} splits, against all the reading's flies",
    'check': f"at validation2's six, a part's own view and the re-read reading agree within {REREAD_TOL:g} on the "
             f"family's and the nine's strength errors and order the nine at a rho of {REREAD_RHO:g} or more, on every "
             "part re-read; where it misses, the held-out somata are re-read on every draw and megamat's tables say so",
}
CHANCES: Dict[str, str] = {
    'carries_validation2': 'about 1 in 4', 'carries_validation2_flies_and_odors': 'about 1 in 10',
    'reverses_megamat_soma': 'about 4 in 5', 'sharing_carries_validation2': 'about 3 in 5',
    'sharing_carries_megamat_soma': 'about 1 in 2', 'a1_fall_stands': 'about 9 in 10', 'f_fall_stands': 'about 1 in 2',
    'one_rule_recovers': 'about 2 in 5', 'both_rules_recover': 'about 1 in 4', 'neither_rule_recovers': 'about 1 in 3',
    'a': 'about 1 in 10', 'b': 'about 1 in 6', 'c': 'about 1 in 6', 'd': 'about 3 in 5', 'e': 'about 2 in 5',
    'f': 'about 1 in 2', 'g': 'about 9 in 10', 'g_reaches_rule2': 'about 1 in 5', 'h': 'about 4 in 5',
    'i': 'about 2 in 5', 'j': 'about 1 in 5', 'source': "the planner's chances (the entry's)"}
CLASSES: Dict[str, str] = {
    'carries': f'a reading, a view and a set of settings: the two halves of the odors agree by E150\'s rule, a rho of '
               f'{AGREE_MEDIAN:g} or more at the median split and above 0 on {AGREE_SHARE:.0%} of the splits (all the '
               f"reading's flies on both sides); whether the median reaches rule 2's {RULE2:g} is given beside",
    'reverses': f"E150's 'oppose' between the two halves: -{AGREE_MEDIAN:g} or less at the median and below 0 on "
                f'{AGREE_SHARE:.0%} of the splits',
    'carries_flies_and_odors': 'the same rule on the crossed draws',
    'rests_on_one_odor': f"a lead (rule 4): with that odor left out the order's rho with the whole panel's is below "
                         f"{RESTS_RHO:g}, or the reading's 'reads the calyx' (decided over the nine on halves of the "
                         'flies) changes',
    'stands_through_the_odors': f'a fall or a change as scored: the sign as scored on every one-odor-left-out part and '
                                f'on {STANDS_SHARE:.0%} of the halves; the share beyond the bar (the family\'s spread on '
                                'the part) beside',
    'class_stands_through_the_odors': "part B's (hal's): its strength parts give the class as scored on every "
                                      "one-odor-left-out part, otherwise it turns with an odor (a lead), with its share "
                                      "of the two-thirds draws",
    'recovers_the_complete_panel': f"part C's (viki's), a rule: rho between the rule's reading of a deal and the complete "
                                   f"panel's of {RECOVERS_MEDIAN:g} or more at the median deal and {RECOVERS_MIN:g} or "
                                   f"more on {RECOVERS_SHARE:.0%} of the deals; classed at validation2's six, a "
                                   'description elsewhere',
    'no_class': 'for a reading whose identity fails',
}
OUTCOMES: Dict[str, str] = {
    'a': 'It carries at validation2\'s six and at one other reading (about 1 in 10).',
    'b': "It carries at validation2's six alone (about 1 in 6).",
    'c': 'It carries at no reading and reverses at none (about 1 in 6).',
    'd': 'It carries at none and reverses at one or more (about 3 in 5).',
    'e': "Sharing carries across odors at validation2's six and at megamat's somata (about 2 in 5, beside).",
    'f': "Megamat's falls before the calyx stand through the odors (A1's about 9 in 10; F's about 1 in 2, beside).",
    'g': 'The megamat stage error carries across odors over the saved settings (about 9 in 10, beside), and reaches 0.8 '
         '(about 1 in 5).',
    'h': "A 'holds' as scored turns with one odor left out (about 4 in 5, beside).",
    'i': 'One rule recovers the complete panel and the other does not (about 2 in 5; both about 1 in 4; neither about '
         '1 in 3, beside).',
    'j': 'An identity or the re-read check fails (about 1 in 5, beside).',
}
OUTCOME_RULE = ("the first of (a) to (d) that applies is the outcome, read on strength over the nine at megamat's claws "
                "and somata, validation2's six, the control mixtures and the APL16 somata with APL on and off; (e) to "
                "(j) beside ((h) part B's, (i) part C's)")
PROBE: Dict[str, object] = dict(
    note="the planner's read-only probe (the entry's tables; 2,000 seeded splits at the held-out somata and 1,500 at "
         'megamat), reproduced by step 0 where its draws are the lock\'s, never used for a class',
    nine={'validation2/k': (0.68, -0.63, 0.84), 'kmix': (0.65, -0.55, 0.91), 'cmix': (-0.23, -0.97, 0.44),
          'apl16/on': (-0.39, -0.92, 0.26), 'apl16/off': (-0.42, -0.82, 0.30), 'megamat/kc_soma': (-0.80, -0.95, 0.01)},
    megamat19={'megamat/stage_error': (0.62, 0.27, 0.99), 'megamat/pn_dendrite': (0.84, -0.99, 0.83),
               'megamat/pn_bouton': (0.81, 0.27, 0.98), 'megamat/kc_claw': (-0.32, -0.78, 0.30),
               'megamat/kc_soma': (-0.49, -0.81, 0.02)},
    falls={'A1': -0.102, 'F': -0.064}, family_stage_error=0.919, columns='median rho, 5th percentile, share above 0')
JUDGMENTS: Tuple[str, ...] = (
    "Readings where the entry is silent, fixed here before any statistic beyond the probe:",
    "1. Validation2's six 'as scored' is E150's reading (all 20 flies set the curve and the noise); each half of the six "
    "by its own flies. Sets i and j are E151's own readings, and are compared with set k's own reading (E151's), as E151 "
    "compared them.",
    "2. The re-read reading has two modes (REREAD_RULES). 'part' is the entry's (the curve and the noise set on the "
    "part's odors) and gives breadth and the re-read check. 'panel' is E151's set reading on a list of odors (the curve "
    "on the panel's odors), the only reading under which E151's rows of set k on its shared odors are reproduced; the "
    "identity uses it.",
    "3. A half of the flies is scored in the part's units of all the reading's flies (E150's keep_units). The crossed "
    "draws pair every split of the flies with every split of the odors, both ways, up to 1,000 (seeded beyond); at "
    "megamat, whose only split saved by each half's own reading is E136's, they use E136's split.",
    "4. Values are means over T (E150's); the views are kept on all eight wirings, and the family's spread on a part "
    "is its SD over the eight.",
    "5. The megamat stage error on a part is the root mean square of the four stages' errors on that part, each in its "
    "own part units; on strength (the adopted measure), sharing beside. Megamat's sets are the nine, E143's 23, its 19 "
    "without E135's four arms and the family's five; E149's picks are not saved at megamat. At the PN stages settings "
    "that share one PN stage count once within each set (pn_dedup).",
    "6. (g) is read over E143's 19 (the probe's 'saved settings'), the 23 beside.",
    "7. (a) to (d): (a) carries at validation2's six and at one or more other verdict readings; (b) at validation2's "
    "six alone; (c) at none and reverses at none; (d) at none and reverses at one or more. A carry at another reading "
    "without validation2's six fits none of the four: it is recorded as such, the readings named, with no letter of "
    "(a) to (d).",
    "8. (e) is sharing carrying over the nine at both validation2's six and megamat's somata.",
    "9. (f): A1's and F's (E139's F at pn_inhadd 1000) falls of the megamat stage error each stand through the odors "
    "(the sign as scored, a fall above 0, on every one-odor-left-out part and 95 % of the halves), against all the "
    "flies; (f) holds when both stand. E136's reading (against its held-out half at every stage) beside, and the other "
    "falls (K, the doses, E145's refits) beside.",
    "10. The ladders on halves of the odors: E150's ladder class with the draws the 400 halves of the 200 splits "
    "(all the reading's flies), the values on the whole panel and the spread as scored on the whole panel (E136's; "
    "for sets i and j E151's rule).",
    "11. 'Rests on one odor': the order's rho over the nine on strength with the whole panel's, and 'reads the calyx' "
    "(E150's decided over the nine on the reading's splits of its flies, each half by its own reading) on the part "
    "against the whole panel's. At megamat 'reads the calyx' is not read (one split of the flies is saved by own "
    "reading).",
    "12. Breadth on a part comes from the re-read reading only, on the parts it is made on; its 'carries' is read on "
    "the first 20 splits.",
    "13. The prediction per class is mechanical: a class is predicted to hold where its stated chance is above 1 in 2, "
    "not to hold below, even at 1 in 2; the predicted outcome the most likely of (a) to (d).",
    "14. Step 0's identities pass at a largest absolute difference of 1e-12 or less (E143's 'without aa' and E151's "
    "rows at 1e-9, being recomputed from other code paths), a reading whose identity fails gets no class.",
    "15. The APL16 somata with APL on and off share the APL16 panel's parts of its 16 odors (one panel), as megamat's "
    "stages share megamat's; every other reading's draws are its own (sets i and j hold different odors).",
)
HOLDS: Tuple[str, ...] = (
    'nothing run, fitted, searched or weighted; no setting chosen by a held-out panel, a part of one or a part of its '
    'odors',
    'no measure, class or yardstick changed: strength by odor alone chooses and gates; the classes as scored stand',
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
    """The prediction per class from the entry's chances (JUDGMENTS 13)."""
    per = {}
    for k, c in CHANCES.items():
        if k == 'source':
            continue
        p = _frac(c)
        per[k] = dict(chance=c, p=p, predicted='holds' if p > 0.5 else 'even' if p == 0.5 else 'does not hold')
    return dict(per_class=per, predicted_outcome=max('abcd', key=lambda x: per[x]['p']), rule=JUDGMENTS[13],
                source=CHANCES['source'])


def _sha(obj) -> str:
    import hashlib
    return hashlib.sha256(json.dumps(obj, default=list).encode()).hexdigest()


def draws_record() -> dict:
    """The draws as the lock fixes them: their rules, seeds and counts, and the sha256 of each list (the code
    regenerates them; `check_lock_constants` compares)."""
    out = dict(seed=DRAW_SEED, rule="numpy default_rng([DRAW_SEED, crc32 of each name]) per kind and panel; megamat's "
                                    'five readings share megamat\'s parts')
    pans = list(dict.fromkeys(draw_panel(r) for r in READINGS))
    rep = {p: next(r for r in READINGS if draw_panel(r) == p) for p in pans}
    lo = {p: leave_one_out(rep[p]) for p in pans}
    hv = {p: halves(rep[p]) for p in pans}
    out['leave_one_out'] = dict(counts={p: len(v) for p, v in lo.items()}, sha256=_sha(lo),
                                parts={p: [x[0] for x in v] for p, v in lo.items()})
    out['halves'] = dict(n=N_HALVES, mixture_splits=N_MIXTURE_SPLITS, counts={p: len(v) for p, v in hv.items()},
                         sha256=_sha(hv), first={p: [list(v[0][0]), list(v[0][1])] for p, v in hv.items()})
    bs = {f'{p}/{s}': by_size(rep[p], s) for p in pans for s in SIZES}
    out['by_size'] = dict(sizes=list(SIZES), n=N_BY_SIZE, counts={k: len(v) for k, v in bs.items()}, sha256=_sha(bs))
    tt = two_thirds()
    out['two_thirds'] = dict(n=N_TWO_THIRDS, sha256=_sha(tt), first=tt[0])
    cr = {r: crossed(r) for r in HELDOUT_READINGS}
    out['crossed'] = dict(max=MAX_CROSSED, counts={r: len(v) for r, v in cr.items()}, sha256=_sha(cr),
                          megamat="E136's split by each half's own reading against every split of the odors, both ways")
    dl = {f'{r}/{a}': [[[list(s.flies), list(s.odors)] for s in d.sets] + [list(d.anchors)] for d in deals(r, anchors=a)]
          for r in DEAL_READINGS for a in ('panel', 'seeded')}
    out['deals'] = dict(n=N_DEALS, seed=DEAL_SEED, readings=list(DEAL_READINGS), anchors=list(VALIDATION2_ANCHORS),
                        sha256=_sha(dl), first={k: v[0] for k, v in dl.items()})
    out['fly_splits'] = {r: len(fly_splits(r)) for r in READINGS if r != 'megamat/stage_error'}
    return out


def lock_files() -> Dict[str, Path]:
    """The input files the statistics rest on (their sha256 in the lock, checked by `require_lock`)."""
    from data_prep import stage_population_data as D
    r = H.shared_dir() / 'results'
    e148, e150, e151 = r / 'E148_megamat_other_views' / 'views', r / E150.EXPERIMENT / 'views', r / E151.EXPERIMENT
    out = {'e134_lock': H.HERE / 'experiments' / 'E134_lock.json', 'e148_lock': r / 'E148_megamat_other_views' /
           'lock.json', 'e150_lock': E150.LOCK_COPY, 'e151_lock': E151.LOCK_COPY, 'e148_settings': e148 /
           'settings.parquet', 'e150_errors': e150 / 'errors.parquet', 'e151_errors': e151 / 'views' / 'errors.parquet',
           'e143_no_aa': r / 'E143_megamat_fly_sampling' / 'splits_stage_values_no_aa.csv',
           'e136_classes': r / E150.E136 / 'measure_strength' / 'classes.json',
           'e139_classes': r / E150.E139 / 'classes.json', 'e141_classes': r / E150.E141 / 'classes.json',
           'e145_classes': r / E150.E145 / 'classes.json'}
    for st in MEGAMAT_STAGES:
        out[f'e148_flies_{st}'] = e148 / f'flies__{st}_megamat_on.parquet'
    for cell in ('A1', 'F', 'W', 'X'):                 # E148's fit evaluations (step 4, beside)
        out[f'e148_cell_{cell}'] = e148 / f'{cell}.parquet'
    for k in ('kc_soma/cmix/on', 'kc_soma/apl16/on', 'kc_soma/apl16/off', 'kc_soma/kmix/on', 'kc_soma/validation2/on'):
        out[f"e150_flies_{k.split('/')[1]}_{k.split('/')[2]}"] = e150 / f"flies__{k.replace('/', '_')}.parquet"
    for key in (('kc_soma', 'validation2', 'wild_type'), ('kc_soma', 'cmix', 'wild_type'),
                ('kc_soma', 'kmix', 'wild_type'), ('kc_soma', 'apl16', 'control'), ('kc_soma', 'apl16', 'tnt')):
        out[f'population_{key[1]}_{key[2]}'] = D.pop_path(key)
    return out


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
    """The lock's contents (the entry's definitions, before any statistic beyond the probe): the readings with their
    flies and odors, the settings and sets, the draws (their rules, seeds, counts and sha256), the views, the re-read
    reading and its check, the classes' thresholds and texts, the outcomes, the readings where the entry is silent, the
    prediction per class, parts B and C's calls, and the sha256 of every input file."""
    readings = {r: dict(key=rd.key, panel=rd.panel, role=rd.role, stage=rd.stage, odors=list(reading_odors(r)),
                        flies=list(reading_flies(r)), reading=READING_OF.get(r, ''))
                for r, rd in READINGS.items()}
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, part_b_module=PART_B_MODULE, part_c_module=PART_C_MODULE,
        planner=PLANNER, host=_host(), time=_now(), commits=H.code_commits(), entry=ENTRY,
        readings=readings, verdict_readings=list(VERDICT_READINGS), megamat_readings=list(MEGAMAT_READINGS),
        settings=dict(heldout=list(SETTINGS), heldout_sets={k: list(v) for k, v in SETTING_SETS.items()},
                      megamat=list(MEGAMAT_SETTINGS), megamat_sets={k: list(v) for k, v in MEGAMAT_SETS.items()},
                      ladders={k: [list(x) for x in v] for k, v in LADDERS.items()}, falls=FALL_SETTINGS,
                      pn_dedup=f'at the PN stages settings whose saved parts are identical within {PN_DEDUP_TOL:g} on '
                               'every wiring and entry count once (the first in order)'),
        draws=draws_record(), views=VIEW_RULES, reread=REREAD_RULES,
        thresholds=dict(agree_median=AGREE_MEDIAN, agree_share=AGREE_SHARE, rule2=RULE2, rests_rho=RESTS_RHO,
                        stands_share=STANDS_SHARE, recovers_median=RECOVERS_MEDIAN, recovers_min=RECOVERS_MIN,
                        recovers_share=RECOVERS_SHARE, decided_median=E150.DECIDED_MEDIAN,
                        decided_min=E150.DECIDED_MIN, places_share=E150.PLACES_SHARE, reread_tol=REREAD_TOL,
                        reread_rho=REREAD_RHO, identity_tol=IDENTITY_TOL),
        classes=CLASSES, outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE, chances=CHANCES, prediction=prediction(),
        probe=PROBE, judgments=list(JUDGMENTS), holds=list(HOLDS), revisions=list(REVISIONS),
        calls=dict(part_b=f'{PART_B_MODULE}: score_part_b(lock) -> dict (outcomes: (h))',
                   part_c=f'{PART_C_MODULE}: score_part_c(lock) -> dict (outcomes: (i))'),
        files={k: E150.file_record(v) for k, v in lock_files().items()}), default=str))


def _strip(d: Mapping) -> dict:
    return {k: v for k, v in d.items() if k not in ('time', 'host', 'commits', 'revisions')}


def stats_written() -> List[str]:
    """Any statistic of this experiment already written (results/: step 0, the views, part A, the score; the local
    views' chunks)."""
    rd = results_dir()
    found = []
    for pat in ('step0*', 'prediction.json', 'views', 'part_a_*', 'classes.json', 'score_*', 'provenance_*'):
        found += [str(p) for p in rd.glob(pat)]
    found += [str(p) for p in local_dir().glob('views_chunks/*')]
    return sorted(found)


def part_lock() -> dict:
    """Writes the lock (results/.../lock.json and experiments/E152_lock.json, the same bytes), refusing if one exists
    with other contents (it is never rewritten) or any statistic has been written; then commit the copy."""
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


def check_lock_constants(lock: Mapping) -> None:
    """The code's readings, settings and draws are the lock's (ValueError otherwise; the draws by their sha256)."""
    bad = []
    for r, rd in READINGS.items():
        x = (lock.get('readings') or {}).get(r) or {}
        if x.get('odors') != list(reading_odors(r)) or x.get('key') != rd.key:
            bad.append(f'reading {r}')
    if (lock.get('settings') or {}).get('megamat') != list(MEGAMAT_SETTINGS) or \
            (lock.get('settings') or {}).get('heldout') != list(SETTINGS):
        bad.append('settings')
    got = draws_record()
    for k, v in (lock.get('draws') or {}).items():
        if isinstance(v, dict) and 'sha256' in v and (got.get(k) or {}).get('sha256') != v['sha256']:
            bad.append(f'draws {k}')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy), its files
    checked and the code's readings, settings and draws the lock's; PermissionError otherwise."""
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
    check_lock_constants(lock)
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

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
- The loaders of the saved per-odor parts (part C reads these): `table_of(reading)` -> Table(fly_parts, model_parts,
  rows, flies, odors) (flies x entries and rows (name, wiring, half) x entries per '<view>/<part>', as scored on the
  whole panel): `heldout_table(reading)` from part A's views (results/E152_odor_sampling/views/parts_<reading>.parquet
  and flies_<reading>.parquet: E150's readings at the mixtures and the APL16 somata, validation2's six as scored with
  its halves and set k's own reading 'own_all', sets i and j by E151's readings; all eight wirings, every half on T),
  `megamat_table(stage)` from E148's settings views (all eight wirings, 'all' and E136's split's halves);
  `half_weights(table, half)`; `rows_errors(reading, odors, half='all', views=PART_VIEWS, mode='own', names=None)`
  (index name, wiring) and `part_errors(...)` (the same as columns); `setting_values(errors, view, names, wirings=T)`
  (the mean over T).
- The re-read reading (breadth on a part): `reread(run, wiring, reading, odors, half=None, mode='part')` -> (views,
  scores): mode 'part' the entry's (the curve and the noise set on the part's odors), 'panel' E151's set reading on a
  list of odors (the curve on the panel's odors; step 0's identity with E151's shared-odor rows).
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
              views: Sequence[str] = PART_VIEWS, mode: str = 'own', fly_weights: Optional[np.ndarray] = None,
              whole: bool = False) -> PartView:
    """A part of the odors read by its own view (the entry's definition; `mode` 'entries' the entries' view): every
    model row's error per view in the part's one-fly units, from the saved as-scored parts ('<view>/<part>' ->
    flies x entries and rows x entries, the same entries). Each part's error is the root mean square over the part's
    entries of the row minus the flies' mean (weighted by `fly_weights`, e.g. a half's, default all the flies), over
    the part's one-fly unit (kcq.population_fit's: the root mean squared distance of one fly from the mean of the
    others, over the part's entries, from all the flies given); a view's error the root mean square of its parts'
    (kcq.population_fit's score_rows). `whole` (the whole panel) keeps every entry of every part, breadth's bins
    included (step 0's identities). Returns PartView(errors: DataFrame rows x views, views: per part the errors,
    units: per part, mean: per part the flies' mean, odors, mode)."""
    from kcq import population_fit as PF
    per, units, means = {}, {}, {}
    for view in views:
        for q in [q for q in model_parts if q.startswith(f'{view}/') and q in fly_parts]:
            if whole and not q.startswith(('strength/', 'sharing/')):
                F, M = fly_parts[q].astype(float), model_parts[q].astype(float).reindex(columns=fly_parts[q].columns)
            else:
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
    "16. (After the lock, before any statistic: the views' reading.) Every half's own reading is read on T, where the "
    "values are taken; on S all the flies alone (and set k's own reading, sets i and j), for the family's spread over "
    "the eight wirings and the all-eight values beside.",
    "17. (After step 0, whose re-read check missed.) The held-out somata are re-read on every draw (--part "
    "reread_draws, sharded): 'odor' the whole panel, every half of the 200 splits and every by-size part, against all "
    "the reading's flies; 'crossed' each half of the flies on each half of the odors a crossed draw pairs; "
    "'loo_halves' each half of the flies on the whole panel and on every one-odor-left-out part (and set k's own "
    "reading of all six). Part A reads nothing at the held-out somata from the saved parts' own view; megamat needs "
    "no re-read and its tables say so.",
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
# part A's views: the per-odor parts of every saved setting at the held-out somata (all eight wirings, every half)

HELDOUT_INPUTS: Dict[str, Tuple[str, ...]] = {'validation2': ('validation2/k', 'validation2/i', 'validation2/j'),
                                              'mixtures': ('cmix', 'kmix'), 'apl16': ('apl16/on', 'apl16/off')}
HALF_ALL, HALF_OWN_ALL = 'all', 'own_all'     # set k's own reading of all six (E151's) beside its as-scored 'all'
_C: Dict[object, object] = {}


def safe(reading: str) -> str:
    return reading.replace('/', '_')


def views_dir() -> Path:
    d = results_dir() / 'views'
    d.mkdir(parents=True, exist_ok=True)
    return d


def heldout_reference(reading: str, model_odors: Sequence[str]):
    """The whole panel's reference of a held-out reading: validation2's sets E151's (`set_reference`); every other
    panel E143's `_reference` (E134's fly_side_read of all its flies, on the model's odors the flies have)."""
    from experiments import E134_population_baseline as B
    from kcq import population_fit as PF
    if READINGS[reading].panel == 'validation2':
        return E151.set_reference(reading.split('/')[1])
    key = ('ref', reading, tuple(model_odors))
    if key not in _C:
        fp, have = B.fly_side_read(E150.panel_population(READINGS[reading].key))
        od = [o for o in model_odors if o in set(have)]
        _C[key] = PF.fly_reference(fp, od, B.breadth_edges(len(od)))
    return _C[key]


def _flat(views: Mapping[str, pd.Series], parts: Sequence[str]) -> Dict[str, float]:
    return {f'{q}:{e}': float(v) for q in parts if q in views for e, v in views[q].items()}


def _e150_caches(inp: str):
    """E150's reads of a held-out input: [(half index or None, FlyCache)], the j-th half of every split of each key's
    flies read together (E150's `read_input`), None all the flies."""
    from kcq import stage_readings as R
    keys = [READINGS[r].key for r in HELDOUT_INPUTS[inp]]
    subs = {k: E150.key_subsets(k) for k in keys}
    out = []
    for j in [None] + list(range(max(len(v) for v in subs.values()))):
        fixed = {}
        for k in keys:
            st, pan, cond = k.split('/')
            if j is None:
                fixed[(st, pan, cond)] = E150.panel_population(k)
            elif j < len(subs[k]):
                fixed[(st, pan, cond)] = _subset_pop(k, tuple(E150.panel_flies(k)[i] for i in subs[k][j]))
            for c in R.CONDITIONS:
                fixed.setdefault((st, pan, c), None)
        out.append((j, R.FlyCache(fixed=fixed, fallback=False)))
    return out, subs


def _subset_pop(key: str, names: Tuple[str, ...]):
    from kcq import stage_readings as R
    k = ('sub', key, names)
    if k not in _C:
        _C[k] = R.subset_flies(E150.panel_population(key), list(names))
    return _C[k]


def read_heldout_parts(name: str, inp: str, runs: Mapping[str, object]) -> Dict[str, List[dict]]:
    """One setting's runs on a held-out input, every part of every reading kept: {reading: rows (name, wiring, half,
    '<part>:<entry>' ...)}. Validation2: E151's paths (set k as scored, its halves and its own reading of all six;
    sets i and j by their own readings and halves); the mixtures and the APL16 somata: E150's `read_input` path (all
    the flies, and the j-th half of every split of each key read together)."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    out: Dict[str, List[dict]] = {r: [] for r in HELDOUT_INPUTS[inp]}
    for w, run in runs.items():
        si = F.seed_index(w)
        with_halves = w in T_WIRINGS          # every half's own reading on T, all the flies alone on S (JUDGMENTS 16)
        if inp == 'validation2':
            plan = [(None, 'validation2/k', HALF_ALL)]
            plan += [(E151.set_flies('k'), 'validation2/k', HALF_OWN_ALL)]
            for s in ('k', 'i', 'j'):
                if s != 'k':
                    plan.append((E151.set_flies(s), f'validation2/{s}', HALF_ALL))
                for h in (E151.set_halves(s) if with_halves else []):
                    plan.append((tuple(E151.set_flies(s)[i] for i in h), f'validation2/{s}', sub_name(h)))
            for names, reading, half in plan:
                pop = E151.read_population(run, w, E151._fly_cache(names))
                ref = E151.set_reference(reading.split('/')[1])
                v = E151.score_population(pop, ref)[0]
                out[reading].append(dict(name=name, wiring=w, half=half, **_flat(v, list(ref.parts))))
            continue
        caches, subs = _e150_caches(inp)
        for j, cache in (caches if with_halves else caches[:1]):
            rd = R.read_run(run, stages=['kc_soma'], lock=E151._e134_lock(), flies=cache, seed_index=si)
            for reading in HELDOUT_INPUTS[inp]:
                k = READINGS[reading].key
                if j is not None and j >= len(subs[k]):
                    continue
                st, pan, cond = k.split('/')
                pop = rd.populations.get((st, pan, cond))
                if pop is None:
                    continue
                ref = heldout_reference(reading, list(pop.values.columns))
                from kcq import population_fit as PF
                v = PF.reference_views(pop, ref)
                half = HALF_ALL if j is None else sub_name(subs[k][j])
                out[reading].append(dict(name=name, wiring=w, half=half, **_flat(v, list(ref.parts))))
    return out


def sub_name(idx: Sequence[int]) -> str:
    return E150.sub_name(idx)


def _views_job(name: str) -> dict:
    out = local_dir('views_chunks')
    done = out / f"{name.replace(':', '__')}__done.json"
    if done.exists():
        return dict(name=name, status='saved before')
    t0 = time.time()
    n = {}
    for inp in HELDOUT_INPUTS:
        runs = _setting_runs(name, inp, WIRINGS)
        if not all(w in runs for w in T_WIRINGS):
            return dict(name=name, status=f'{inp}: only {sorted(runs)}')
        rows = read_heldout_parts(name, inp, runs)
        for reading, rr in rows.items():
            p = out / f"{name.replace(':', '__')}__{safe(reading)}.parquet"
            df = pd.DataFrame(rr)
            tmp = p.with_name(f'.{p.name}.{socket.gethostname()}.tmp')
            df.to_parquet(tmp, index=False)
            tmp.replace(p)
            n[reading] = len(df)
    done.write_text(json.dumps(dict(name=name, rows=n, seconds=round(time.time() - t0, 1))))
    return dict(name=name, status='read', rows=n, seconds=round(time.time() - t0, 1))


def _setting_runs(name: str, inp: str, wirings: Sequence[str]) -> Dict[str, object]:
    """A saved setting's runs on a held-out input on `wirings` (E151's `setting_runs` given the input)."""
    from types import SimpleNamespace
    if name.startswith('E145_'):
        from experiments import E145_score as S
        load = S.cell_loader(name.split('_', 1)[1])
        return {w: r for w in wirings for r in [load(SimpleNamespace(panel=inp, wiring=w, half=None))] if r is not None}
    if name.startswith('E149_'):
        from experiments import E149_two_view_picks as E149m
        p = E149m.picks()[name.split('_', 1)[1]]
        return {w: r for w in wirings for r in [E149m.load_read(E149m.Point(E149m.pick_step(p), p.name, inp, w))]
                if r is not None}
    from experiments import E143_megamat_fly_sampling as E143m
    return E143m.setting_runs(E143m.SETTING_BY_NAME[name], inp, wirings)


def write_flies_parts() -> Dict[str, int]:
    """Each held-out reading's flies' parts on the whole panel (its reference's parts: flies x entries, wide) to
    results/.../views/flies_<reading>.parquet."""
    from data_prep import stage_population_data as D
    out = {}
    for reading in HELDOUT_READINGS:
        ref = heldout_reference(reading, list(D.panel_odors(READINGS[reading].panel)))
        rows = []
        for f in ref.flies:
            rows.append(dict(fly=f, **{f'{q}:{e}': float(v) for q, df in ref.parts.items() for e, v in df.loc[f].items()}))
        df = pd.DataFrame(rows)
        df.to_parquet(views_dir() / f'flies_{safe(reading)}.parquet', index=False)
        out[reading] = len(df)
    return out


def part_views(jobs: int = 1) -> dict:
    """Part A's views: every saved setting's runs at the held-out somata (all eight wirings) with every part of every
    reading kept, all the flies and every half's own reading (`read_heldout_parts`), resumable per setting in
    outputs/.../views_chunks/; results/.../views/parts_<reading>.parquet (rows name, wiring, half; a column per
    '<part>:<entry>') and flies_<reading>.parquet, with a summary."""
    lock = require_lock()
    commits = {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}
    t0 = time.time()
    _C['commits_at_start'] = H.code_commits()
    fl = write_flies_parts()
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(jobs) as pool:
            rows = []
            for r in pool.imap_unordered(_views_job, list(SETTINGS)):
                print(json.dumps(r), flush=True)
                rows.append(r)
    else:
        rows = []
        for nm in SETTINGS:
            rows.append(_views_job(nm))
            print(json.dumps(rows[-1]), flush=True)
    sizes = {}
    for reading in HELDOUT_READINGS:
        fs = sorted(local_dir('views_chunks').glob(f'*__{safe(reading)}.parquet'))
        df = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
        for c in ('name', 'wiring', 'half'):
            df[c] = df[c].astype(str).astype('category')
        df.to_parquet(views_dir() / f'parts_{safe(reading)}.parquet', index=False, compression='zstd')
        sizes[reading] = int(len(df))
    rec = dict(part='views', jobs=rows, n=len(rows), rows=sizes, flies=fl,
               missing=[r for r in rows if not str(r['status']).startswith(('read', 'saved'))],
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), lock_sha256=lock.get('sha256'), **commits)
    _write_json(views_dir() / 'summary.json', rec)
    provenance('views', lock)
    return dict(n=rec['n'], rows=sizes, missing=rec['missing'], seconds=rec['seconds'])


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


def provenance(part: str, lock: Mapping, **extra) -> None:
    """provenance_<part>.json: the code's commits when the part started (`_C['commits_at_start']`, else now)."""
    commits = _C.pop('commits_at_start', None) or H.code_commits()
    _write_json(results_dir() / f'provenance_{part}.json',
                dict(part=part, script=SCRIPT, **commits, host=_host(), time=_now(),
                     lock_sha256=lock.get('sha256'), **extra))


# ---------------------------------------------------------------------------
# the saved parts as tables (held-out: part A's views; megamat: E148's settings views)

Table = namedtuple('Table', 'fly_parts model_parts rows flies odors')


def _split_wide(df: pd.DataFrame, id_cols: Sequence[str]) -> Dict[str, pd.DataFrame]:
    cols = [c for c in df.columns if c not in id_cols]
    by: Dict[str, List[str]] = {}
    for c in cols:
        q, _, e = c.partition(':')
        by.setdefault(q, []).append(c)
    idx = pd.MultiIndex.from_frame(df[list(id_cols)].astype(str)) if len(id_cols) > 1 else \
        pd.Index(df[id_cols[0]].astype(str))
    return {q: pd.DataFrame(df[cs].to_numpy(dtype=float), index=idx, columns=[c.partition(':')[2] for c in cs])
            for q, cs in by.items()}


def heldout_table(reading: str) -> Table:
    """A held-out reading's saved parts: the flies' (flies x entries per part) and the model's (rows (name, wiring,
    half) x entries per part), cached."""
    key = ('table', reading)
    if key not in _C:
        fl = pd.read_parquet(views_dir() / f'flies_{safe(reading)}.parquet')
        md = pd.read_parquet(views_dir() / f'parts_{safe(reading)}.parquet')
        fp = _split_wide(fl, ['fly'])
        mp = _split_wide(md, ['name', 'wiring', 'half'])
        for q in list(mp):
            if q in fp:
                mp[q] = mp[q].reindex(columns=fp[q].columns)
        _C[key] = Table(fly_parts=fp, model_parts=mp, rows=next(iter(mp.values())).index,
                        flies=list(fl['fly'].astype(str)), odors=reading_odors(reading))
    return _C[key]


def megamat_table(stage: str) -> Table:
    """A megamat stage's saved parts from E148's settings views (all eight wirings; 'all' and E136's split's halves by
    their own readings) and its flies' parts, cached."""
    key = ('table', 'megamat', stage)
    if key not in _C:
        d = H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'views'
        x = pd.read_parquet(d / 'settings.parquet', filters=[('stage', '==', stage)])
        x = x[x['part'].isin(list(STRENGTH_PARTS + SHARING_PARTS + ('breadth/bins',)))]
        x = x.assign(col=x['part'].astype(str) + ':' + x['entry'].astype(str), half=x['reading'].astype(str))
        wide = x.pivot_table(index=['name', 'wiring', 'half'], columns='col', values='value', aggfunc='first',
                             observed=True).reset_index()
        f = pd.read_parquet(d / f'flies__{stage}_megamat_on.parquet')
        f = f[f['part'].isin(list(STRENGTH_PARTS + SHARING_PARTS + ('breadth/bins',)))]
        f = f.assign(col=f['part'].astype(str) + ':' + f['entry'].astype(str))
        fw = f.pivot_table(index='fly', columns='col', values='value', aggfunc='first', observed=True)
        order = list(dict.fromkeys(f['fly'].astype(str)))
        fw = fw.reindex(order).reset_index()
        fp = _split_wide(fw, ['fly'])
        mp = _split_wide(wide, ['name', 'wiring', 'half'])
        for q in list(mp):
            if q in fp:
                mp[q] = mp[q].reindex(columns=fp[q].columns)
        _C[key] = Table(fly_parts=fp, model_parts=mp, rows=next(iter(mp.values())).index, flies=order,
                        odors=reading_odors(f'megamat/{stage}'))
    return _C[key]


def table_of(reading: str) -> Table:
    rd = READINGS[reading]
    return megamat_table(rd.stage) if rd.panel == 'megamat' else heldout_table(reading)


def half_weights(table: Table, half: str) -> Optional[np.ndarray]:
    """The flies' weights of a half ('sub:<indices>': 1 / its size on its flies; None for 'all' and set k's
    'own_all'). At megamat 'e136_a' / 'e136_b' name E136's split's halves of each stage (`rows_errors`)."""
    if not str(half).startswith('sub:'):
        return None
    idx = [int(i) for i in str(half)[4:].split('-')]
    w = np.zeros(len(table.flies))
    w[idx] = 1.0 / len(idx)
    return w


def rows_errors(reading: str, odors: Sequence[str], half: str = HALF_ALL, views: Sequence[str] = PART_VIEWS,
                mode: str = 'own', names: Optional[Sequence[str]] = None, once: bool = False) -> pd.DataFrame:
    """Every saved row's errors (index name, wiring) on a part of a reading's odors, against all the flies or a half's
    own reading (the half's rows, the half's mean in all the flies' units on the part; `once` the half read once: all
    the flies' rows against the half's mean, E143's); the megamat stage error the root mean square of the four
    stages' (each on the part in its own units). At megamat 'e136_a' / 'e136_b' name E136's split's halves."""
    if reading in MEGAMAT_READINGS and str(half).startswith('e136_') and reading != 'megamat/stage_error':
        from experiments import E148_megamat_other_views as M
        half = sub_name(M.e136_halves(READINGS[reading].stage)[str(half)[5:]])
    if reading == 'megamat/stage_error':
        per = [rows_errors(f'megamat/{s}', odors, half, views, mode, names, once) for s in MEGAMAT_STAGES]
        idx = per[0].index
        for q in per[1:]:
            idx = idx.intersection(q.index, sort=False)
        return pd.DataFrame({v: np.sqrt(np.mean([q.loc[idx, v].to_numpy() ** 2 for q in per], axis=0)) for v in views
                             if all(v in q.columns for q in per)}, index=idx)
    t = table_of(reading)
    sel_half = HALF_ALL if once else str(half)
    ck = ('sel', reading, sel_half, None if names is None else tuple(names))
    if ck not in _C:
        sel = t.rows.get_level_values('half') == sel_half
        if names is not None:
            sel &= t.rows.get_level_values('name').isin(list(names))
        mp = {q: df[sel] for q, df in t.model_parts.items()}
        _C[ck] = {q: df.set_axis(df.index.droplevel('half'), axis=0) for q, df in mp.items()}
    mp = _C[ck]
    w = half_weights(t, half)
    if mode == 'without':
        return _without_errors(t, mp, odors, w)
    whole = set(odors) == set(t.odors)
    vs = [v for v in views if v != 'breadth' or whole]
    pv = part_view(t.fly_parts, mp, t.odors if whole else odors, views=vs, mode=mode, fly_weights=w, whole=whole)
    return pv.errors


def _without_errors(t: Table, mp: Mapping[str, pd.DataFrame], odors: Sequence[str], w) -> pd.DataFrame:
    """E143's 'without': strength errors with the left-out odors' entries counted as matching (difference 0), the
    number of entries and the whole panel's units kept (E143's `_part_errors` with `drop`)."""
    from kcq import population_fit as PF
    keep = set(odors)
    per = []
    for q in STRENGTH_PARTS:
        if q not in mp or q not in t.fly_parts:
            continue
        A = t.fly_parts[q].to_numpy(dtype=float)
        unit = PF._one_fly_unit(A)
        if w is None:
            mu = PF._nanmean_rows(A)
        else:
            fin = np.isfinite(A)
            mu = (w @ np.where(fin, A, 0.0)) / (w @ fin.astype(float))
        D = mp[q].to_numpy(dtype=float) - mu[None, :]
        drop = [i for i, e in enumerate(t.fly_parts[q].columns) if e not in keep]
        D[:, drop] = np.where(np.isfinite(D[:, drop]), 0.0, D[:, drop])
        ok = np.isfinite(D)
        per.append(np.sqrt(np.where(ok, D ** 2, 0.0).sum(axis=1) / np.maximum(ok.sum(axis=1), 1)) / unit)
    idx = next(iter(mp.values())).index
    return pd.DataFrame({'strength': np.sqrt(np.mean(np.square(per), axis=0))}, index=idx)


def part_errors(reading: str, odors: Sequence[str], half: str = 'all', names: Optional[Sequence[str]] = None,
                wirings: Sequence[str] = WIRINGS, mode: str = 'own') -> pd.DataFrame:
    """Every saved setting's errors on a part of a reading's odors (`part_view`), per wiring: rows name, wiring and
    one column per view of PART_VIEWS, against all the reading's flies ('all') or by a half's own reading
    ('sub:<indices>', the half's mean in the part's units of all the flies). From part A's saved parts
    (results/E152_odor_sampling/views/parts_<reading>.parquet, `--part views`) at the held-out somata and E148's
    settings views at megamat. The megamat stage error is the root mean square of the four stages' errors on the
    part."""
    e = rows_errors(reading, odors, half, PART_VIEWS, mode, names).reset_index()
    return e[e['wiring'].isin(list(wirings))].reset_index(drop=True)


def setting_values(errors: pd.DataFrame, view: str, names: Sequence[str], wirings: Sequence[str] = T_WIRINGS
                   ) -> pd.Series:
    """Each setting's value: the mean over `wirings` of each wiring's error (NaN unless all are read)."""
    e = errors.reset_index() if 'name' not in errors.columns else errors
    x = e[e['wiring'].isin(list(wirings))]
    g = x.groupby('name', observed=True)[view].agg(['mean', 'count'])
    return pd.Series({n: float(g.loc[n, 'mean']) if n in g.index and int(g.loc[n, 'count']) == len(wirings) else np.nan
                      for n in names})


# ---------------------------------------------------------------------------
# the re-read reading

def reread(run, wiring: str, reading: str, odors: Sequence[str], half: Optional[Sequence[int]] = None,
           mode: str = 'part'):
    """A run's KC somata at a held-out reading re-read on a part of its odors: (views, scores). Mode 'part' (the
    entry's): the reading's flies (validation2's six as scored: all 20; a half: its own) set the curve and the noise on
    the part's odors (kcq.stage_readings' read_stage on the part), the reference the reading's flies on the part with
    E134's breadth edges for its size. Mode 'panel': E151's set reading on a list of odors (validation2's sets only)."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    rd = READINGS[reading]
    if mode == 'panel':
        s = reading.split('/')[1]
        r = E151.set_reading(s, odors, half=half)
        return E151.read_run_at_set(run, wiring, r)
    st, pan, cond = rd.key.split('/')
    if rd.panel == 'validation2':
        s = reading.split('/')[1]
        flies = E151.set_flies(s) if half is None else tuple(E151.set_flies(s)[int(i)] for i in half)
        curve_pop = E151.population() if (half is None and s == 'k') else E151._subset_population(flies)
        fl = {'on': curve_pop, 'off': None}
        ref_full = E151.set_reference(s, odors)
    else:
        allf = E150.panel_flies(rd.key)
        names = tuple(allf) if half is None else tuple(allf[int(i)] for i in half)
        pop_k = E150.panel_population(rd.key) if half is None else _subset_pop(rd.key, names)
        if pan == 'apl16':
            other = 'kc_soma/apl16/off' if cond == 'on' else 'kc_soma/apl16/on'
            fl = {cond: pop_k, ('off' if cond == 'on' else 'on'): E150.panel_population(other)}
        else:
            fl = {'on': pop_k, 'off': None}
        fp, have = B.fly_side_read(E150.panel_population(rd.key))
        od = [o for o in odors if o in set(have)]
        ref_full = PF.fly_reference(fp, od, B.breadth_edges(len(od)))
    reading_r = R.DEFAULT_READINGS['kc_soma']
    pops, _, _, _ = R.read_stage(run, st, pan, list(odors), reading_r, fl, F.seed_index(wiring),
                                 lock=E151._e134_lock())
    pop = pops[cond]
    ref = ref_full if half is None else PF.subset_reference(ref_full, [f for f in (flies if rd.panel == 'validation2'
                                                                                   else names)], keep_units=True)
    views = PF.reference_views(pop, ref)
    return views, PF.score_views(views, ref)


# ---------------------------------------------------------------------------
# the re-read part: every held-out reading re-read on its one-odor-left-out parts and both halves of the first 20 splits

def reread_parts(reading: str) -> List[Tuple[str, Tuple[str, ...]]]:
    """The parts the re-read reading is made on (REREAD_RULES 'where'): every one-odor-left-out part ('loo:<odor>',
    'loo:mixture') and both halves of the first N_REREAD_SPLITS splits ('split<i>:a', 'split<i>:b')."""
    out = [(f'loo:{lab}', part) for lab, part in leave_one_out(reading)]
    for i, (a, b) in enumerate(halves(reading)[:N_REREAD_SPLITS]):
        out += [(f'split{i}:a', a), (f'split{i}:b', b)]
    return out


def _reread_job(name: str) -> dict:
    out = local_dir('reread_chunks')
    p = out / f"{name.replace(':', '__')}__reread.parquet"
    if p.exists():
        return dict(name=name, status='saved before')
    t0 = time.time()
    rows = []
    for inp, readings in HELDOUT_INPUTS.items():
        runs = _setting_runs(name, inp, T_WIRINGS)
        for w, run in runs.items():
            for reading in readings:
                for lab, part in reread_parts(reading):
                    _, sc = reread(run, w, reading, part, mode='part')
                    rows.append(dict(name=name, wiring=w, reading=reading, part=lab, strength=sc.views.get('strength'),
                                     sharing=sc.views.get('sharing'), breadth=sc.views.get('breadth'), all=sc.error))
    df = pd.DataFrame(rows)
    tmp = p.with_name(f'.{p.name}.{socket.gethostname()}.tmp')
    df.to_parquet(tmp, index=False)
    tmp.replace(p)
    return dict(name=name, status='read', rows=int(len(df)), seconds=round(time.time() - t0, 1))


def part_reread(jobs: int = 1) -> dict:
    """The re-read reading (REREAD_RULES 'part') at every held-out reading on its one-odor-left-out parts and both
    halves of the first 20 splits, every saved setting on T, all the reading's flies: results/.../views/reread.parquet
    (name, wiring, reading, part, a column per view)."""
    lock = require_lock()
    _C['commits_at_start'] = H.code_commits()
    t0 = time.time()
    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(jobs) as pool:
            rows = list(pool.imap_unordered(_reread_job, list(SETTINGS)))
    else:
        rows = []
        for nm in SETTINGS:
            rows.append(_reread_job(nm))
            print(json.dumps(rows[-1]), flush=True)
    fs = sorted(local_dir('reread_chunks').glob('*__reread.parquet'))
    df = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
    df.to_parquet(views_dir() / 'reread.parquet', index=False, compression='zstd')
    rec = dict(part='reread', jobs=rows, n_rows=int(len(df)), seconds=round(time.time() - t0, 1), host=_host(),
               time=_now(), lock_sha256=lock.get('sha256'))
    _write_json(views_dir() / 'reread_summary.json', rec)
    provenance('reread', lock)
    return dict(n=len(rows), n_rows=rec['n_rows'], seconds=rec['seconds'])


def reread_table() -> pd.DataFrame:
    """The re-read reading's rows (name, wiring, reading, part, half, a column per view): --part reread's (against all
    the flies) and every unit file of --part reread_draws."""
    if 'reread' not in _C:
        x = pd.read_parquet(views_dir() / 'reread.parquet').assign(half=HALF_ALL)
        fs = [f for kd in REREAD_KINDS for f in sorted((results_dir() / 'reread' / kd).glob('u*.parquet'))]  # not part B's
        x = pd.concat([x] + [pd.read_parquet(f) for f in fs], ignore_index=True)
        for c in ('name', 'wiring', 'reading', 'part', 'half'):
            x[c] = x[c].astype(str)
        _C['reread'] = x.drop_duplicates(['name', 'wiring', 'reading', 'part', 'half'], keep='first')
        _C['reread_idx'] = {k: g for k, g in _C['reread'].groupby(['reading', 'part', 'half'], sort=False)}
    return _C['reread']


def reread_values(reading: str, part_lab: str, view: str, names: Sequence[str], half: str = HALF_ALL) -> pd.Series:
    """The re-read reading's values (the mean over T) on a part (its label) against all the flies or a half's own
    reading; NaN where not re-read."""
    reread_table()
    x = _C['reread_idx'].get((reading, part_lab, half))
    if x is None:
        return pd.Series(np.nan, index=list(names))
    return setting_values(x, view, names)


# ---------------------------------------------------------------------------
# the re-read on every draw (the re-read check missed: REREAD_RULES 'check'), sharded across hosts and processes

REREAD_KINDS: Tuple[str, ...] = ('odor', 'crossed', 'loo_halves')
UNIT_SIZE = 250                    # the most re-reads in one unit (one output file, one claim)
CLAIM_STALE_HOURS = 6.0
ReadItem = namedtuple('ReadItem', 'reading part odors half idx')
Unit = namedtuple('Unit', 'index kind group name input wiring chunk items')


def _split_label(reading: str, odors: Sequence[str]) -> str:
    for i, (a, b) in enumerate(halves(reading)):
        if tuple(odors) == tuple(a):
            return f'split{i}:a'
        if tuple(odors) == tuple(b):
            return f'split{i}:b'
    raise ValueError(f'{reading}: {odors} is not a half of a split')


def _fly_halves(reading: str) -> List[Tuple[int, ...]]:
    out, seen = [], set()
    for a, b in fly_splits(reading):
        for h in (tuple(a), tuple(b)):
            if h not in seen:
                seen.add(h)
                out.append(h)
    return out


def reread_items(kind: str, reading: str) -> List[ReadItem]:
    """One held-out reading's re-reads of a kind (beyond --part reread's, which holds the one-odor-left-out parts and
    the first 20 splits against all the flies): 'odor' the whole panel, both halves of every later split and every
    by-size part, against all the flies; 'crossed' each half of the flies on each half of the odors that a crossed draw
    pairs (`crossed`); 'loo_halves' each half of the flies (`fly_splits`) on the whole panel and on every one-odor-left-
    out part, and at validation2's six its own reading of all six on the whole panel (E151's, for sets i and j)."""
    od = tuple(reading_odors(reading))
    out: List[ReadItem] = []
    if kind == 'odor':
        out.append(ReadItem(reading, 'whole', od, HALF_ALL, None))
        for i, (a, b) in enumerate(halves(reading)):
            if i >= N_REREAD_SPLITS:
                out += [ReadItem(reading, f'split{i}:a', tuple(a), HALF_ALL, None),
                        ReadItem(reading, f'split{i}:b', tuple(b), HALF_ALL, None)]
        for s in SIZES:
            for k, p in enumerate(by_size(reading, s)):
                out.append(ReadItem(reading, f'size{s}:{k}', tuple(p), HALF_ALL, None))
    elif kind == 'crossed':
        seen = set()
        for fa, oa, fb, ob in crossed(reading):
            for f, o in ((fa, oa), (fb, ob)):
                lab = _split_label(reading, o)
                if (tuple(f), lab) not in seen:
                    seen.add((tuple(f), lab))
                    out.append(ReadItem(reading, lab, tuple(o), sub_name(f), tuple(f)))
    elif kind == 'loo_halves':
        parts = [('whole', od)] + [(f'loo:{lab}', tuple(p)) for lab, p in leave_one_out(reading)]
        for lab, p in parts:
            for h in _fly_halves(reading):
                out.append(ReadItem(reading, lab, p, sub_name(h), h))
        if reading == 'validation2/k':
            out.append(ReadItem(reading, 'whole', od, HALF_OWN_ALL, tuple(range(len(reading_flies(reading))))))
    else:
        raise ValueError(f'{kind=}')
    return out


def reread_units(kind: str) -> List[Unit]:
    """A kind's units, in a fixed order: per group (a saved setting, a held-out input and a T wiring: one run loaded),
    its readings' items in chunks of at most UNIT_SIZE (one output file and one claim each)."""
    key = ('units', kind)
    if key not in _C:
        items = {inp: [it for r in readings for it in reread_items(kind, r)] for inp, readings in HELDOUT_INPUTS.items()}
        out, g = [], 0
        for name in SETTINGS:
            for inp, its in items.items():
                for w in T_WIRINGS:
                    for c in range(0, len(its), UNIT_SIZE):
                        out.append(Unit(len(out), kind, g, name, inp, w, c // UNIT_SIZE, its[c:c + UNIT_SIZE]))
                    g += 1
        _C[key] = out
    return _C[key]


def shard_groups(kind: str, n: int) -> List[List[int]]:
    """A kind's groups dealt into `n` shards of nearly equal cost (REREAD_SECONDS per re-read of each input): the
    groups by cost, largest first (ties in group order), each to the least loaded shard so far (the lowest index among
    equals); the same on every host."""
    key = ('shards', kind, int(n))
    if key not in _C:
        cost: Dict[int, float] = {}
        for u in reread_units(kind):
            cost[u.group] = cost.get(u.group, 0.0) + REREAD_SECONDS[u.input] * len(u.items)
        order = sorted(cost, key=lambda gi: (-cost[gi], gi))
        load = [0.0] * int(n)
        out: List[List[int]] = [[] for _ in range(int(n))]
        for gi in order:
            k = min(range(int(n)), key=lambda x: (load[x], x))
            out[k].append(gi)
            load[k] += cost[gi]
        _C[key] = [sorted(x) for x in out]
        _C[('shard_cost', kind, int(n))] = load
    return _C[key]


def unit_path(u: Unit) -> Path:
    d = results_dir() / 'reread' / u.kind
    d.mkdir(parents=True, exist_ok=True)
    return d / f'u{u.index:05d}.parquet'


def claim_path(u: Unit) -> Path:
    d = results_dir() / 'claims' / f'reread_{u.kind}'
    d.mkdir(parents=True, exist_ok=True)
    return d / f'u{u.index:05d}.json'


def _pid_alive(pid: int) -> bool:
    import os
    try:
        os.kill(int(pid), 0)
        return True
    except (OSError, ValueError):
        return False


def claim(u: Unit) -> bool:
    """Claims a unit (its claim file created exclusively: host, pid, time); a claim is taken over where its output is
    missing and it is stale (this host's and its pid gone, or older than CLAIM_STALE_HOURS). Claims are never
    deleted."""
    import os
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
        stale = (old.get('host') == _host() and not _pid_alive(old.get('pid', -1))) or \
            (time.time() - float(old.get('epoch', 0)) > CLAIM_STALE_HOURS * 3600)
        if not stale:
            return False
        tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
        tmp.write_text(rec)
        os.replace(tmp, p)
        return True


def run_unit(u: Unit) -> dict:
    """A unit's re-reads (`reread`, mode 'part'), written atomically to its output file."""
    import os
    t0 = time.time()
    rk = (u.name, u.input, u.wiring)
    if rk not in _RUNS:
        _RUNS.clear()                    # one group's run at a time
        _RUNS[rk] = _setting_runs(u.name, u.input, [u.wiring])[u.wiring]
    run = _RUNS[rk]
    rows = []
    for it in u.items:
        _, sc = reread(run, u.wiring, it.reading, it.odors, half=it.idx, mode='part')
        rows.append(dict(name=u.name, wiring=u.wiring, reading=it.reading, part=it.part, half=it.half,
                         strength=sc.views.get('strength'), sharing=sc.views.get('sharing'),
                         breadth=sc.views.get('breadth'), all=sc.error))
    p = unit_path(u)
    tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
    pd.DataFrame(rows).to_parquet(tmp, index=False)
    os.replace(tmp, p)
    return dict(unit=u.index, rows=len(rows), seconds=round(time.time() - t0, 1))


_RUNS: Dict[Tuple[str, str, str], object] = {}


def _shard_worker(args) -> List[dict]:
    """One process's share of a shard: the shard's groups at positions j, j + jobs, ... (each group's units in one
    process, its run loaded once)."""
    kind, k, n, j, jobs = args
    mine = set(shard_groups(kind, n)[k][j::jobs])
    done = []
    for u in reread_units(kind):
        if u.group not in mine:
            continue
        if unit_path(u).exists() or not claim(u):
            continue
        done.append(run_unit(u))
        print(json.dumps(dict(kind=kind, **done[-1])), flush=True)
    return done


def reread_counts(n_shards: Optional[int] = None) -> dict:
    """Per kind: the groups, units and re-reads, the CPU-hours (REREAD_SECONDS per re-read of each input), the units
    done, and with `n_shards` the CPU-hours of the largest shard."""
    out = {}
    for kind in REREAD_KINDS:
        us = reread_units(kind)
        sec = sum(REREAD_SECONDS[u.input] * len(u.items) for u in us)
        d = (results_dir() / 'reread' / kind)
        have = {f.name for f in d.glob('u*.parquet')} if d.is_dir() else set()
        out[kind] = dict(groups=len({u.group for u in us}), units=len(us), reads=int(sum(len(u.items) for u in us)),
                         cpu_hours=round(sec / 3600, 1), done=int(sum(f'u{u.index:05d}.parquet' in have for u in us)))
        if n_shards:
            shard_groups(kind, n_shards)
            out[kind]['largest_shard_cpu_hours'] = round(max(_C[('shard_cost', kind, int(n_shards))]) / 3600, 2)
    return out


REREAD_SECONDS: Dict[str, float] = {'validation2': 0.045, 'mixtures': 0.045, 'apl16': 0.10}   # measured on disco


def part_reread_draws(jobs: int = 1, kind: str = 'odor', shard: str = '0/1') -> dict:
    """The re-read reading on every draw of a kind at the held-out somata (REREAD_KINDS; 'all' every kind), every saved
    setting on T, sharded: `shard` 'k/n' takes the units whose index is k mod n, `jobs` processes share them; each unit
    is claimed (results/.../claims/reread_<kind>/), skipped where its output exists, and written atomically to
    results/.../reread/<kind>/u<index>.parquet. Only once step 0's re-read check has missed."""
    lock = require_lock()
    s0 = require_step0()
    if (s0.get('reread_check') or {}).get('passed'):
        raise RuntimeError("step 0's re-read check passed: nothing to re-read on every draw")
    k, n = (int(x) for x in str(shard).split('/'))
    kinds = REREAD_KINDS if kind == 'all' else (kind,)
    commits = H.code_commits()
    t0 = time.time()
    rows = []
    for kd in kinds:
        reread_units(kd)
        args = [(kd, k, n, j, max(1, jobs)) for j in range(max(1, jobs))]
        if jobs > 1:
            import multiprocessing as mp
            with mp.get_context('fork').Pool(jobs) as pool:
                for r in pool.imap_unordered(_shard_worker, args):
                    rows += r
        else:
            rows += _shard_worker(args[0])
    rec = dict(part='reread_draws', kind=kind, shard=shard, jobs=jobs, units=len(rows),
               reads=int(sum(r['rows'] for r in rows)), seconds=round(time.time() - t0, 1), host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'), counts=reread_counts(), **commits)
    import os
    _write_json(results_dir() / 'reread' / f'shard_{kind}_{k}of{n}_{_host()}_{os.getpid()}.json', rec)
    return dict(units=rec['units'], reads=rec['reads'], seconds=rec['seconds'], counts=rec['counts'])


# ---------------------------------------------------------------------------
# step 0

def _e150_errors() -> pd.DataFrame:
    if 'e150_err' not in _C:
        e = pd.read_parquet(H.results_dir(E150.EXPERIMENT) / 'views' / 'errors.parquet')
        for c in ('name', 'wiring', 'key', 'reading'):
            e[c] = e[c].astype(str)
        _C['e150_err'] = e
    return _C['e150_err']


def _all_views(e: pd.DataFrame) -> pd.DataFrame:
    e = e.copy()
    e['all'] = np.sqrt((e['strength'] ** 2 + e['sharing'] ** 2 + e['breadth'] ** 2) / 3)
    return e


def identity_heldout() -> pd.DataFrame:
    """Step 0: E150's rows at the held-out somata (every setting, T wiring, 'all' and every half) from the saved parts
    on the whole panel; E151's rows of sets i and j and of set k's own reading of all six likewise (beside E150's)."""
    e150 = _e150_errors()
    e151 = pd.read_parquet(H.results_dir(E151.EXPERIMENT) / 'views' / 'errors.parquet')
    for c in ('name', 'wiring', 'set', 'odors', 'half'):
        e151[c] = e151[c].astype(str)
    rows = []
    for reading in HELDOUT_READINGS:
        t = table_of(reading)
        halves_ = sorted(set(t.rows.get_level_values('half')))
        for half in halves_:
            mine = _all_views(rows_errors(reading, t.odors, half, VIEWS[:3]).reset_index())
            mine = mine[mine['wiring'].isin(list(T_WIRINGS))]
            if READINGS[reading].panel == 'validation2':
                s = reading.split('/')[1]
                ref_half = {HALF_ALL: (HALF_AS_SCORED_E151 if s == 'k' else 'all'), HALF_OWN_ALL: 'all'}.get(half, half)
                src = e151[(e151['set'] == s) & (e151['odors'] == 'own') & (e151['half'] == ref_half)]
                srcname = 'E151'
                if s == 'k' and half != HALF_OWN_ALL:
                    src = e150[(e150['key'] == READINGS[reading].key) & (e150['reading'] == half)]
                    srcname = 'E150'
            else:
                src = e150[(e150['key'] == READINGS[reading].key) & (e150['reading'] == half)]
                srcname = 'E150'
            m = mine.merge(src[['name', 'wiring', *VIEWS]], on=['name', 'wiring'], suffixes=('', '_ref'))
            for r in m.itertuples():
                d = max(abs(getattr(r, v) - getattr(r, f'{v}_ref')) for v in VIEWS)
                rows.append(dict(reading=reading, half=half, name=r.name, wiring=r.wiring, source=srcname,
                                 max_abs_diff=float(d)))
    return pd.DataFrame(rows)


HALF_AS_SCORED_E151 = 'as_scored'


def identity_megamat() -> pd.DataFrame:
    """Step 0: E148's megamat rows (its settings' each-wiring errors per stage and view against all the stage's flies,
    E148's `view_errors`) from the saved parts on the whole panel."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    rows = []
    for st in MEGAMAT_STAGES:
        sd = M._side(M.SETTINGS_CELL, st, 'all', 'each')
        n = len(sd.flies)
        W = E143m.half_weights(n, [tuple(range(n))])
        mine = rows_errors(f'megamat/{st}', reading_odors(f'megamat/{st}'), HALF_ALL, VIEWS[:3])
        for v in VIEWS[:3]:
            ref = pd.Series(M.view_errors(sd, W, (v,))[0], index=sd.rows)
            for (setting, wiring), x in ref.items():
                nm = str(setting).split(':', 1)[1] if str(setting).startswith('settings:') else str(setting)
                if (nm, wiring) in mine.index:
                    rows.append(dict(stage=st, view=v, name=nm, wiring=wiring,
                                     max_abs_diff=abs(float(mine.loc[(nm, wiring), v]) - float(x))))
    return pd.DataFrame(rows)


def identity_e151_shared(names: Sequence[str] = SETTINGS) -> pd.DataFrame:
    """Step 0: E151's rows of set k on the odors it shares with i and with j (its own reading of all six and its
    halves, every view, on T) through the re-read reading's 'panel' mode."""
    e151 = pd.read_parquet(H.results_dir(E151.EXPERIMENT) / 'views' / 'errors.parquet')
    for c in ('name', 'wiring', 'set', 'odors', 'half'):
        e151[c] = e151[c].astype(str)
    rows = []
    for name in names:
        runs = _setting_runs(name, 'validation2', T_WIRINGS)
        for w, run in runs.items():
            for pair in ('k|i', 'k|j'):
                od = SHARED_ODORS_K[pair]
                for h in [None] + list(E151.set_halves('k')):
                    _, sc = reread(run, w, 'validation2/k', od, half=h, mode='panel')
                    half = 'all' if h is None else sub_name(h)
                    ref = e151[(e151['set'] == 'k') & (e151['odors'] == pair) & (e151['half'] == half) &
                               (e151['name'] == name) & (e151['wiring'] == w)]
                    if len(ref) != 1:
                        rows.append(dict(name=name, wiring=w, pair=pair, half=half, found=False))
                        continue
                    r = ref.iloc[0]
                    mine = dict(strength=sc.views.get('strength'), sharing=sc.views.get('sharing'),
                                breadth=sc.views.get('breadth'), all=sc.error)
                    rows.append(dict(name=name, wiring=w, pair=pair, half=half, found=True,
                                     max_abs_diff=max(abs(mine[v] - float(r[v])) for v in VIEWS)))
    return pd.DataFrame(rows)


SHARED_ODORS_K: Dict[str, Tuple[str, ...]] = {f'{a}|{b}': v for (a, b), v in E151.SHARED_ODORS.items() if a == 'k'}


def identity_e143_no_aa() -> pd.DataFrame:
    """Step 0: E143's megamat somata without aa (splits_stage_values_no_aa.csv: each setting's strength error against
    each half of each split of the four flies, read once, aa's entries counted as matching) through mode 'without'."""
    from experiments import E143_megamat_fly_sampling as E143m
    x = pd.read_csv(H.shared_dir() / 'results' / 'E143_megamat_fly_sampling' / 'splits_stage_values_no_aa.csv')
    t = megamat_table('kc_soma')
    od = [o for o in t.odors if o != 'aa']
    sp = E143m.stage_splits(len(t.flies))
    rows = []
    for i, (a, b) in enumerate(sp):
        for lab, h in (('half_a', a), ('half_b', b)):
            e = rows_errors('megamat/kc_soma', od, sub_name(h), ('strength',), mode='without', once=True)
            v = setting_values(e, 'strength', sorted(set(x['setting'])))
            y = x[(x['stage'] == 'kc_soma') & (x['split'] == i)].set_index('setting')[lab]
            for s, val in y.items():
                if np.isfinite(v.get(s, np.nan)):
                    rows.append(dict(split=i, half=lab, setting=s, e143=float(val), here=float(v[s]),
                                     max_abs_diff=abs(float(val) - float(v[s]))))
    return pd.DataFrame(rows)


def reread_check() -> pd.DataFrame:
    """Step 0's re-read check (REREAD_RULES 'check') at validation2's six: on every part re-read, a part's own view
    (from the saved parts, as scored) against the re-read reading on the family's and the nine's strength errors (the
    mean over T): the largest difference, within REREAD_TOL, and the nine's rho, REREAD_RHO or more."""
    names = ['family'] + list(SETTING_SETS[NINE])
    rows = []
    for lab, part in reread_parts('validation2/k'):
        own = setting_values(rows_errors('validation2/k', part, HALF_ALL, ('strength',)), 'strength', names)
        rr = reread_values('validation2/k', lab, 'strength', names)
        d = (own - rr).abs()
        rho = E150._rho(own[list(SETTING_SETS[NINE])], rr[list(SETTING_SETS[NINE])])
        rows.append(dict(part=lab, n_odors=len(part), max_abs_diff=float(d.max()), family_diff=float(d['family']),
                         rho_nine=rho, passed=bool(d.max() <= REREAD_TOL and rho >= REREAD_RHO)))
    return pd.DataFrame(rows)


def part_step0() -> dict:
    """Step 0 (no simulation): the prediction per class (prediction.json, the lock's); the identities (E150's
    held-out rows and E151's sets' rows from the saved parts on the whole panel; E148's megamat rows; E151's set k on
    its shared odors through the re-read reading's 'panel' mode; E143's somata without aa by its own definition); the
    re-read check. step0.json and step0_*.csv."""
    lock = require_lock()
    _C['commits_at_start'] = H.code_commits()
    t0 = time.time()
    pp = results_dir() / 'prediction.json'
    if not pp.exists():
        _write_json(pp, dict(lock['prediction'], chances=lock['chances'], written=_now(), host=_host(),
                             from_lock=lock.get('sha256')))
    ih = identity_heldout()
    _write_csv(ih, 'step0_identity_heldout.csv')
    im = identity_megamat()
    _write_csv(im, 'step0_identity_megamat.csv')
    ie = identity_e151_shared()
    _write_csv(ie, 'step0_identity_e151_shared.csv')
    ia = identity_e143_no_aa()
    _write_csv(ia, 'step0_identity_e143_no_aa.csv')
    rc = reread_check()
    _write_csv(rc, 'step0_reread_check.csv')

    def summ(df, tol, by=None):
        if not len(df):
            return dict(rows=0, passed=False)
        d = df['max_abs_diff'].astype(float)
        out = dict(rows=int(len(df)), max_abs_diff=float(d.max()), passed=bool(d.max() <= tol))
        if by:
            out['by'] = {str(k): float(v) for k, v in df.groupby(by)['max_abs_diff'].max().items()}
        return out

    ids = dict(heldout=summ(ih, IDENTITY_TOL, 'reading'), megamat=summ(im, IDENTITY_TOL, 'stage'),
               e151_shared=dict(summ(ie[ie['found']] if 'found' in ie else ie, 1e-9, 'pair'),
                                not_found=int((~ie['found'].astype(bool)).sum()) if 'found' in ie else 0),
               e143_no_aa=summ(ia, 1e-9))
    failed = [k for k, v in ids.items() if not v.get('passed')]
    rec = dict(part='step0', identities=ids, identities_failed=failed, identity_passed=not failed,
               reread_check=dict(parts=int(len(rc)), passed=bool(rc['passed'].all()),
                                 failed_parts=rc.loc[~rc['passed'], 'part'].tolist(),
                                 max_abs_diff=float(rc['max_abs_diff'].max()), min_rho=float(rc['rho_nine'].min())),
               host=_host(), time=_now(), lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1))
    _write_json(results_dir() / 'step0.json', rec)
    provenance('step0', lock)
    return rec


def require_step0() -> dict:
    p = results_dir() / 'step0.json'
    if not p.exists():
        raise RuntimeError('step 0 first (--part step0)')
    return json.loads(p.read_text())


# ---------------------------------------------------------------------------
# step 0, part A, the score

# ---------------------------------------------------------------------------
# part A

def sets_of(reading: str) -> Dict[str, Tuple[str, ...]]:
    """A reading's sets of settings: megamat's MEGAMAT_SETS (the PN stages deduplicated within each, `pn_dedup`),
    every held-out reading E150's SETTING_SETS."""
    if reading not in MEGAMAT_READINGS:
        return dict(SETTING_SETS)
    st = READINGS[reading].stage
    if st not in ('pn_dendrite', 'pn_bouton'):
        return dict(MEGAMAT_SETS)
    key = ('dedup', st)
    if key not in _C:
        d = H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'views'
        x = pd.read_parquet(d / 'settings.parquet', filters=[('stage', '==', st), ('reading', '==', 'all')])
        x = x[x['part'].isin(list(STRENGTH_PARTS + SHARING_PARTS))][['name', 'wiring', 'part', 'entry', 'value']]
        for c in ('name', 'wiring', 'part', 'entry'):
            x[c] = x[c].astype(str)
        _C[key] = {k: tuple(pn_dedup(st, v, x)) for k, v in MEGAMAT_SETS.items()}
    return _C[key]


def _values(reading: str, odors: Sequence[str], half: str, view: str, names: Sequence[str],
            wirings: Sequence[str] = T_WIRINGS) -> pd.Series:
    """Each setting's value (the mean over `wirings`) on a part of a reading's odors, against all its flies or a half's
    own reading (every saved setting and both of PART_VIEWS computed once per part and cached)."""
    if use_reread(reading):
        lab = reread_label(reading, odors)
        if lab is None:
            raise KeyError(f'{reading}: no re-read label for {odors}')
        return reread_values(reading, lab, view, names, half)
    key = ('val', reading, tuple(odors), half, tuple(wirings))
    if key not in _C:
        e = rows_errors(reading, odors, half, PART_VIEWS)
        alln = list(dict.fromkeys(e.index.get_level_values('name')))
        _C[key] = {v: setting_values(e, v, alln, wirings) for v in PART_VIEWS if v in e.columns}
    return _C[key][view].reindex(list(names))


def use_reread(reading: str) -> bool:
    """Whether a reading's values come from the re-read reading: at the held-out somata once step 0's re-read check
    has missed (REREAD_RULES 'check'), set by `part_part_a` (_C['reread_heldout'])."""
    return bool(_C.get('reread_heldout')) and reading in HELDOUT_READINGS


def reread_label(reading: str, odors: Sequence[str]) -> Optional[str]:
    """The re-read's label of a part of a reading's odors ('whole', 'loo:<odor>', 'split<i>:a|b', 'size<s>:<k>')."""
    key = ('labels', reading)
    if key not in _C:
        m = {}
        for lab, part in reread_parts(reading):
            m.setdefault(frozenset(part), lab)
        for it in reread_items('odor', reading):
            m.setdefault(frozenset(it.odors), it.part)
        _C[key] = m
    return _C[key].get(frozenset(odors))


def _summary(rho: Sequence[float]) -> dict:
    r = np.asarray(rho, dtype=float)
    f = r[np.isfinite(r)]
    if not len(f):
        return dict(n=0, median=np.nan, p5=np.nan, p95=np.nan, share_above=np.nan, share_below=np.nan, cls='none')
    rec = dict(n=int(len(f)), median=float(np.median(f)), p5=float(np.percentile(f, 5)),
               p95=float(np.percentile(f, 95)), share_above=float(np.mean(f > 0)), share_below=float(np.mean(f < 0)))
    rec['cls'] = carry_class(rec)
    rec['reaches_rule2'] = bool(rec['median'] >= RULE2)
    return rec


def carry_class(rec: Mapping) -> str:
    """'carries' (E150's agree: median AGREE_MEDIAN or more and above 0 on AGREE_SHARE of the draws), 'reverses'
    (E150's oppose) or 'neither'."""
    m = rec.get('median')
    if m is None or not np.isfinite(m):
        return 'none'
    if m >= AGREE_MEDIAN and rec['share_above'] >= AGREE_SHARE:
        return 'carries'
    if m <= -AGREE_MEDIAN and rec['share_below'] >= AGREE_SHARE:
        return 'reverses'
    return 'neither'


def step1_halves(readings: Sequence[str] = tuple(READINGS)) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 1: per reading, view and set of settings, rho between the settings' values on the two halves of each split
    of the odors (all the reading's flies; strength and sharing from the saved parts, breadth from the re-read
    reading on the first 20 splits at the held-out somata), with E136's held-out half beside at megamat; the summary
    with the classes."""
    rows = []
    for reading in readings:
        sets = sets_of(reading)
        names = list(dict.fromkeys(n for v in sets.values() for n in v))
        halves_r = [HALF_ALL] + (['e136_b'] if reading in MEGAMAT_READINGS else [])
        for half in halves_r:
            for view in (VIEWS[:3] if use_reread(reading) and half == HALF_ALL else PART_VIEWS):
                for i, (a, b) in enumerate(halves(reading)):
                    va, vb = _values(reading, a, half, view, names), _values(reading, b, half, view, names)
                    for sn, ns in sets.items():
                        rows.append(dict(reading=reading, half=half, view=view, settings=sn, split=i,
                                         rho=E150._rho(va[list(ns)], vb[list(ns)])))
        if reading in HELDOUT_READINGS:
            for i in range(N_REREAD_SPLITS):
                for view in VIEWS:
                    va = reread_values(reading, f'split{i}:a', view, names)
                    vb = reread_values(reading, f'split{i}:b', view, names)
                    for sn, ns in sets.items():
                        rows.append(dict(reading=reading, half='reread', view=view, settings=sn, split=i,
                                         rho=E150._rho(va[list(ns)], vb[list(ns)])))
    df = pd.DataFrame(rows)
    summ = [dict(reading=r, half=h, view=v, settings=s, **_summary(g['rho']))
            for (r, h, v, s), g in df.groupby(['reading', 'half', 'view', 'settings'], sort=False)]
    return df, pd.DataFrame(summ)


def _crossed_halves(reading: str, fa: Sequence[int], fb: Sequence[int]) -> Tuple[str, str]:
    if reading in MEGAMAT_READINGS:
        return 'e136_a', 'e136_b'
    return sub_name(fa), sub_name(fb)


def step2_crossed(readings: Sequence[str] = tuple(READINGS)) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 2: the crossed draws (one half of the flies on one half of the odors against the other flies on the other
    odors, each half of the flies by its own reading, in the part's units of all the flies), per reading, view and set
    of settings; the summary with the classes."""
    rows = []
    for reading in readings:
        sets = sets_of(reading)
        names = list(dict.fromkeys(n for v in sets.values() for n in v))
        for view in PART_VIEWS:
            for i, (fa, oa, fb, ob) in enumerate(crossed(reading)):
                ha, hb = _crossed_halves(reading, fa, fb)
                va, vb = _values(reading, oa, ha, view, names), _values(reading, ob, hb, view, names)
                for sn, ns in sets.items():
                    rows.append(dict(reading=reading, view=view, settings=sn, draw=i,
                                     rho=E150._rho(va[list(ns)], vb[list(ns)])))
    df = pd.DataFrame(rows)
    summ = [dict(reading=r, view=v, settings=s, **_summary(g['rho']))
            for (r, v, s), g in df.groupby(['reading', 'view', 'settings'], sort=False)]
    return df, pd.DataFrame(summ)


def flies_consistency(reading: str, odors: Sequence[str], view: str, names: Sequence[str]) -> np.ndarray:
    """The consistency of the settings `names` over the reading's splits of its flies on a part of the odors (rho
    between the values against the two halves, each by its own reading)."""
    return np.array([E150._rho(_values(reading, odors, sub_name(a), view, names),
                               _values(reading, odors, sub_name(b), view, names)) for a, b in fly_splits(reading)])


def step3_parts(readings: Sequence[str] = tuple(READINGS)) -> Dict[str, pd.DataFrame]:
    """Step 3: by size (a part's order against the whole panel's), one odor left out (its order's rho with the whole
    panel's and, at the held-out somata, "reads the calyx" over the nine on the part against the whole panel's), sets i
    and j with each of their odors left out against the six (E151's agreement over the nine on strength), and the
    ladders on the halves of the odors."""
    size_rows, loo_rows, ij_rows, lad_rows = [], [], [], []
    nine = list(SETTING_SETS[NINE])
    for reading in readings:
        sets = sets_of(reading)
        names = list(dict.fromkeys(n for v in sets.values() for n in v))
        whole = reading_odors(reading)
        nine = list(sets.get(NINE, SETTING_SETS[NINE]))      # the reading's nine (deduplicated at the PN stages)
        for view in PART_VIEWS:
            full = _values(reading, whole, HALF_ALL, view, names)
            for size in SIZES:
                parts = by_size(reading, size)
                for sn, ns in sets.items():
                    rr = [E150._rho(_values(reading, p, HALF_ALL, view, names)[list(ns)], full[list(ns)]) for p in parts]
                    if rr:
                        size_rows.append(dict(reading=reading, view=view, settings=sn, size=size, **_summary(rr)))
            heldout = reading in HELDOUT_READINGS
            dec_whole = E150.decided(flies_consistency(reading, whole, view, nine)) if heldout else None
            for lab, part in leave_one_out(reading):
                v = _values(reading, part, HALF_ALL, view, names)
                rec = dict(reading=reading, view=view, left_out=lab, n_odors=len(part),
                           rho_nine=E150._rho(v[nine], full[nine]))
                for sn, ns in sets.items():
                    rec[f'rho_{sn}'] = E150._rho(v[list(ns)], full[list(ns)])
                if heldout:
                    c = flies_consistency(reading, part, view, nine)
                    rec.update(reads_calyx_whole=dec_whole, reads_calyx=E150.decided(c),
                               consistency_median=float(np.nanmedian(c)) if np.isfinite(c).any() else np.nan,
                               consistency_least=E150.least(c))
                rec['rests_on_it'] = bool((np.isfinite(rec['rho_nine']) and rec['rho_nine'] < RESTS_RHO) or
                                          (heldout and rec['reads_calyx'] != dec_whole))
                loo_rows.append(rec)
            if reading in ('validation2/i', 'validation2/j'):
                ka = _values('validation2/k', reading_odors('validation2/k'), HALF_OWN_ALL, view, nine)
                dk = np.vstack([_values('validation2/k', reading_odors('validation2/k'), sub_name(h), view,
                                        nine).to_numpy() for h in E151.set_halves('k')])
                s = reading.split('/')[1]
                for lab, part in [('none', whole)] + leave_one_out(reading):
                    fb = _values(reading, part, HALF_ALL, view, nine)
                    db = np.vstack([_values(reading, part, sub_name(h), view, nine).to_numpy()
                                    for h in E151.set_halves(s)])
                    ij_rows.append(dict(reading=reading, view=view, left_out=lab, **E151.agreement_row(ka, fb, dk, db)))
            for lad, steps in LADDERS.items():
                lnames = [x for x, _ in steps]
                boot = np.vstack([_values(reading, h, HALF_ALL, view, lnames).to_numpy() for a, b in halves(reading)
                                  for h in (a, b)])
                fullv = _values(reading, whole, HALF_ALL, view, lnames).to_numpy()
                c = E150.ladder_class(boot, fullv, ladder_spread(reading, view))
                lad_rows.append(dict(ladder=lad, reading=reading, view=view, n_draws=int(len(boot)),
                                     values=json.dumps([float(x) for x in fullv]), **c))
    return dict(by_size=pd.DataFrame(size_rows), leave_one_out=pd.DataFrame(loo_rows), sets_ij=pd.DataFrame(ij_rows),
                ladders=pd.DataFrame(lad_rows))


def ladder_spread(reading: str, view: str) -> Optional[float]:
    """The spread as scored on the whole panel (JUDGMENTS 10): E150's `spread_as_scored` (E136's) at validation2's six,
    the mixtures and the APL16 somata and megamat's stages (strength); sets i and j E151's rule (the family's SD over
    its eight wirings by the set's own reading); None on sharing and elsewhere."""
    if view != 'strength':
        return None
    rd = READINGS[reading]
    if reading in ('validation2/i', 'validation2/j'):
        e = rows_errors(reading, reading_odors(reading), HALF_ALL, ('strength',), names=['family']).reset_index()
        x = e[e['wiring'].isin(list(WIRINGS))]
        return float(np.std(x['strength'].to_numpy(dtype=float), ddof=1)) if len(x) == len(WIRINGS) else None
    if reading in MEGAMAT_READINGS:
        st = 'stage' if rd.stage == 'stage_error' else rd.stage
        cl = json.loads((H.results_dir(E150.E136) / 'measure_strength' / 'classes.json').read_text())
        return float(cl['spreads'][st]) if st in cl['spreads'] else None
    return E150.spread_as_scored(f'{rd.key}|strength')


def family_spread(odors: Sequence[str], half: str = HALF_ALL) -> float:
    """The family's spread of the megamat stage error (strength) on a part: its SD (ddof 1) over the eight wirings."""
    e = rows_errors('megamat/stage_error', odors, half, ('strength',), names=['family']).reset_index()
    x = e[e['wiring'].isin(list(WIRINGS))]
    return float(np.std(x['strength'].to_numpy(dtype=float), ddof=1)) if len(x) == len(WIRINGS) else np.nan


def step4_falls() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 4: the falls of the megamat stage error (strength; the family's value minus the setting's, the mean over
    T), against all the flies and against E136's held-out half at every stage, on the whole panel, every
    one-odor-left-out part and every half of the odors; "stands through the odors" and the share beyond the bar (the
    family's spread on the part) beside."""
    names = ['family'] + list(FALL_SETTINGS.values())
    whole = reading_odors('megamat/stage_error')
    parts = [('whole', 'all', whole)] + [('loo', lab, p) for lab, p in leave_one_out('megamat/stage_error')] + \
            [('half', f'split{i}:{x}', h) for i, ab in enumerate(halves('megamat/stage_error'))
             for x, h in zip('ab', ab)]
    rows = []
    for against in (HALF_ALL, 'e136_b'):
        for kind, lab, p in parts:
            v = _values('megamat/stage_error', p, against, 'strength', names)
            bar = family_spread(p, against)
            for k, s in FALL_SETTINGS.items():
                rows.append(dict(against=against, kind=kind, part=lab, setting=k, name=s,
                                 fall=float(v['family'] - v[s]), family=float(v['family']), bar=bar))
    df = pd.DataFrame(rows)
    summ = []
    for (against, k), g in df.groupby(['against', 'setting'], sort=False):
        w = g[g.kind == 'whole'].iloc[0]
        lo, hv = g[g.kind == 'loo'], g[g.kind == 'half']
        summ.append(dict(against=against, setting=k, name=w['name'], fall_whole=float(w['fall']),
                         loo_min=float(lo['fall'].min()), loo_max=float(lo['fall'].max()),
                         half_median=float(hv['fall'].median()), half_p5=float(hv['fall'].quantile(0.05)),
                         half_p95=float(hv['fall'].quantile(0.95)), share_halves_fall=float((hv['fall'] > 0).mean()),
                         share_halves_beyond_bar=float((hv['fall'] > hv['bar']).mean()),
                         loo_all_fall=bool((lo['fall'] > 0).all()),
                         stands=bool((lo['fall'] > 0).all() and (hv['fall'] > 0).mean() >= STANDS_SHARE),
                         loo_turning=lo.loc[lo['fall'] <= 0, 'part'].tolist()))
    return df, pd.DataFrame(summ)


FIT_CELLS: Tuple[str, ...] = ('A1', 'X', 'F', 'W')      # E148's megamat fits (E136's A1, E145's X, F and W)


def fit_cell_table(cell: str, stage: str) -> Table:
    """A megamat fit's evaluations at a stage (E148's views of the cell: every evaluation on its four S wirings, all the
    stage's flies): the wirings' mean parts per evaluation (rows (name, 'mean', 'all')), cached."""
    key = ('cell', cell, stage)
    if key not in _C:
        d = H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'views'
        x = pd.read_parquet(d / f'{cell}.parquet', filters=[('stage', '==', stage), ('reading', '==', 'all')])
        x = x[x['part'].isin(list(STRENGTH_PARTS + SHARING_PARTS))]
        x = x.assign(col=x['part'].astype(str) + ':' + x['entry'].astype(str))
        m = x.groupby(['name', 'col'], observed=True)['value'].mean().unstack('col')     # the wirings' mean view
        m = m.reset_index().assign(wiring='mean', half=HALF_ALL)
        fl = megamat_table(stage)
        mp = _split_wide(m, ['name', 'wiring', 'half'])
        for q in list(mp):
            if q in fl.fly_parts:
                mp[q] = mp[q].reindex(columns=fl.fly_parts[q].columns)
        _C[key] = Table(fly_parts=fl.fly_parts, model_parts=mp, rows=next(iter(mp.values())).index, flies=fl.flies,
                        odors=fl.odors)
    return _C[key]


def fit_cell_losses(cell: str, odors: Sequence[str]) -> pd.DataFrame:
    """Each evaluation's E148 losses on a part of megamat's odors: L0 (the megamat stage error on strength) and L1 (the
    root mean square of strength and sharing at the four stages), each stage on the part in its own units."""
    per = {}
    for st in MEGAMAT_STAGES:
        t = fit_cell_table(cell, st)
        mp = {q: df.set_axis(df.index.droplevel(['wiring', 'half']), axis=0) for q, df in t.model_parts.items()}
        whole = set(odors) == set(t.odors)
        per[st] = part_view(t.fly_parts, mp, t.odors if whole else odors, views=PART_VIEWS, whole=whole).errors
    idx = per[MEGAMAT_STAGES[0]].index
    L0 = np.sqrt(np.mean([per[st].loc[idx, 'strength'].to_numpy() ** 2 for st in MEGAMAT_STAGES], axis=0))
    L1 = np.sqrt(np.mean([per[st].loc[idx, v].to_numpy() ** 2 for st in MEGAMAT_STAGES for v in PART_VIEWS], axis=0))
    return pd.DataFrame({'L0': L0, 'L1': L1}, index=idx)


def step4_fit_evals() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 4, beside: each megamat fit's evaluations (E148's views on S, the wirings' mean view against all the flies)
    under strength alone (L0) and strength and sharing (L1), rho over the evaluations between the two halves of each
    split of megamat's odors; the summary with the classes."""
    rows = []
    for cell in FIT_CELLS:
        for i, (a, b) in enumerate(halves('megamat/stage_error')):
            la, lb = fit_cell_losses(cell, a), fit_cell_losses(cell, b)
            for L in ('L0', 'L1'):
                rows.append(dict(cell=cell, loss=L, split=i, n_evals=int(la[L].notna().sum()),
                                 rho=E150._rho(la[L], lb[L].reindex(la.index))))
    df = pd.DataFrame(rows)
    summ = [dict(cell=c, loss=L, n_evals=int(g['n_evals'].max()), **_summary(g['rho']))
            for (c, L), g in df.groupby(['cell', 'loss'], sort=False)]
    return df, pd.DataFrame(summ)


def part_a_classes(summ1: pd.DataFrame, summ2: pd.DataFrame, falls: pd.DataFrame, loo: pd.DataFrame,
                   step0: Optional[Mapping] = None) -> dict:
    """Part A's classes and outcome letters (the lock's CLASSES, OUTCOMES and JUDGMENTS 6 to 9): per verdict reading
    "carries" / "reverses" on strength over the nine (all the flies, from the saved parts); the first of (a) to (d)
    (a carry elsewhere without validation2's six recorded with no letter); (e) sharing carries at validation2's six and
    megamat's somata; (f) A1's and F's falls stand; (g) the megamat stage error carries over E143's 19, and reaches
    0.8; (j) an identity or the re-read check fails. Part B gives (h), part C (i)."""
    s = summ1[(summ1['half'] == HALF_ALL)]

    def cls(reading, view, settings=NINE):
        x = s[(s['reading'] == reading) & (s['view'] == view) & (s['settings'] == settings)]
        return str(x['cls'].iloc[0]) if len(x) else 'none'

    verdict = {r: cls(r, 'strength') for r in VERDICT_READINGS}
    carries = [r for r, c in verdict.items() if c == 'carries']
    reverses = [r for r, c in verdict.items() if c == 'reverses']
    v2 = 'validation2/k' in carries
    if v2 and len(carries) >= 2:
        first = 'a'
    elif v2:
        first = 'b'
    elif not carries and not reverses:
        first = 'c'
    elif not carries:
        first = 'd'
    else:
        first = None                      # a carry elsewhere without validation2's six (JUDGMENTS 7)
    letters = [first] if first else []
    e_holds = cls('validation2/k', 'sharing') == 'carries' and cls('megamat/kc_soma', 'sharing') == 'carries'
    fl = falls[falls['against'] == HALF_ALL].set_index('setting')
    f_by = {k: bool(fl.loc[k, 'stands']) for k in ('A1', 'F') if k in fl.index}
    f_holds = bool(f_by) and all(f_by.values())
    g = s[(s['reading'] == 'megamat/stage_error') & (s['view'] == 'strength') & (s['settings'] == 'megamat19')]
    g_holds = bool(len(g) and g['cls'].iloc[0] == 'carries')
    g_rule2 = bool(len(g) and g['median'].iloc[0] >= RULE2)
    j_holds = bool(step0 and (not step0.get('identity_passed', True) or
                              not (step0.get('reread_check') or {}).get('passed', True)))
    for x, ok in (('e', e_holds), ('f', f_holds), ('g', g_holds), ('j', j_holds)):
        if ok:
            letters.append(x)
    c2 = summ2[(summ2['settings'] == NINE) & (summ2['view'] == 'strength')].set_index('reading')['cls'].to_dict() \
        if len(summ2) else {}
    rests = loo[(loo['view'] == 'strength') & loo['rests_on_it'].astype(bool)][['reading', 'left_out']].values.tolist() \
        if len(loo) else []
    return dict(strength_nine=verdict, carries=carries, reverses=reverses, first_of_a_to_d=first,
                carry_without_validation2=None if first else carries,
                sharing_nine={r: cls(r, 'sharing') for r in VERDICT_READINGS},
                crossed_strength_nine=c2,
                e=dict(holds=e_holds, validation2=cls('validation2/k', 'sharing'),
                       megamat_soma=cls('megamat/kc_soma', 'sharing')),
                f=dict(holds=f_holds, by=f_by),
                g=dict(holds=g_holds, reaches_rule2=g_rule2,
                       median=float(g['median'].iloc[0]) if len(g) else None,
                       share_above=float(g['share_above'].iloc[0]) if len(g) else None),
                j=dict(holds=j_holds, identity_passed=(step0 or {}).get('identity_passed'),
                       reread_check=(step0 or {}).get('reread_check')),
                rests_on_one_odor=rests,
                outcomes=letters, outcome_text={x: OUTCOMES[x] for x in letters},
                note="part B gives (h), part C (i); (a) to (d): the first that applies (JUDGMENTS 7)")


def part_part_a() -> dict:
    """Part A's steps 1 to 4 on the saved parts (part_a_*.csv) and the classes (part_a_classes.json)."""
    lock = require_lock()
    s0 = require_step0()
    _C['commits_at_start'] = H.code_commits()
    t0 = time.time()
    missed = not (s0.get('reread_check') or {}).get('passed', True)
    if missed:
        c = reread_counts()
        short = {k: v for k, v in c.items() if v['done'] < v['units']}
        if short:
            raise RuntimeError(f"the re-read check missed: every draw is re-read first (--part reread_draws); units "
                               f"missing: {short}")
    _C['reread_heldout'] = missed
    _C.pop('reread', None)
    d1, s1 = step1_halves()
    _write_csv(d1, 'part_a_halves.csv')
    _write_csv(s1, 'part_a_halves_summary.csv')
    print(f'step 1 {time.time() - t0:.0f} s', flush=True)
    d2, s2 = step2_crossed(HELDOUT_READINGS + MEGAMAT_READINGS)
    _write_csv(d2, 'part_a_crossed.csv')
    _write_csv(s2, 'part_a_crossed_summary.csv')
    print(f'step 2 {time.time() - t0:.0f} s', flush=True)
    s3 = step3_parts()
    for k, df in s3.items():
        _write_csv(df, f'part_a_{k}.csv')
    print(f'step 3 {time.time() - t0:.0f} s', flush=True)
    df4, s4 = step4_falls()
    _write_csv(df4, 'part_a_falls.csv')
    _write_csv(s4, 'part_a_falls_summary.csv')
    de, se = step4_fit_evals()
    _write_csv(de, 'part_a_fit_evals.csv')
    _write_csv(se, 'part_a_fit_evals_summary.csv')
    cl = part_a_classes(s1, s2, s4, s3['leave_one_out'], s0)
    cl.update(heldout_source=('the re-read reading on every draw (the re-read check missed: REREAD_RULES check)'
                              if missed else "the saved parts (a part's own view)"),
              time=_now(), host=_host(), lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1))
    _write_json(results_dir() / 'part_a_classes.json', cl)
    provenance('part_a', lock)
    return cl


def part_score() -> dict:
    """The score: part A's classes and, where they exist, hal's `E152_classes_by_odors.score_part_b(lock)` ((h)) and
    viki's `E152_planted_panels.score_part_c(lock)` ((i)); classes.json with the outcome letters (why recorded where a
    part waits)."""
    lock = require_lock()
    p = results_dir() / 'part_a_classes.json'
    if not p.exists():
        raise RuntimeError('part A is not scored yet (--part part_a)')
    pa = json.loads(p.read_text())
    parts, waits = {}, {}
    for key, mod, fn, letter in (('part_b', PART_B_MODULE, 'score_part_b', 'h'),
                                 ('part_c', PART_C_MODULE, 'score_part_c', 'i')):
        if not (H.HERE / mod).exists():
            waits[key] = f'{mod} is not in this checkout yet'
            continue
        try:
            import importlib
            m = importlib.import_module(mod[:-3].replace('/', '.'))
            parts[key] = getattr(m, fn)(lock)
        except Exception as e:           # the other hosts' parts; recorded, part A's classes stand
            waits[key] = f'{type(e).__name__}: {e}'
    letters = list(pa.get('outcomes') or [])
    for key, letter in (('part_b', 'h'), ('part_c', 'i')):
        if key in parts:
            letters += [x for x in (parts[key].get('outcomes') or []) if x == letter and x not in letters]
    head = [x for x in letters if x in 'abcd'][:1]
    letters = head + sorted([x for x in letters if x not in 'abcd'], key='efghij'.index)
    rec = dict(part_a=pa, part_b=parts.get('part_b'), part_c=parts.get('part_c'), waits=waits, outcomes=letters,
               outcome_text={x: OUTCOMES[x] for x in letters}, time=_now(), host=_host(),
               lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'classes.json', rec)
    provenance('score', lock)
    return dict(outcomes=letters, waits=waits)


PARTS: Tuple[str, ...] = ('lock', 'views', 'reread', 'step0', 'reread_draws', 'part_a', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    ap.add_argument('--jobs', type=int, default=1, help='--part views, reread, reread_draws: processes')
    ap.add_argument('--kind', default='odor', choices=REREAD_KINDS + ('all',), help='--part reread_draws')
    ap.add_argument('--shard', default='0/1', help="--part reread_draws: 'k/n', the units whose index is k mod n")
    a = ap.parse_args(argv)
    fn = globals()[f'part_{a.part}']
    if a.part == 'reread_draws':
        print(json.dumps(fn(a.jobs, a.kind, a.shard), indent=1, default=str)[:20000])
        return
    print(json.dumps(fn(a.jobs) if a.part in ('views', 'reread') else fn(), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

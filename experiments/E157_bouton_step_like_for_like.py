#!/usr/bin/env python3
"""E157, the dendrite recordings read as the model's boutons are read: the bouton step's counting and reading on the
flies' own dendrites and on each setting's (experiment_priorities.md, E157; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-11-29 23:04; moved in by viki under the idle-host rule 2026-11-29 23:16;
disco's parts claimed 2026-11-29 23:17: the lock, the stub, steps 0, 1 and 2, the score and the write-up; viki's:
steps 3, 4 and 5, experiments/E157_bouton_rungs.py). No simulation, no lane, no fit, no gate adopted: strength by odor
alone chooses and gates, no yardstick of record changes. On the pattern of sharing every class is a description.

The interface for viki's steps 3 to 5 (every name below is in this module):
- The step: STEP ('pn_dendrite->pn_bouton', megamat's 17 odors), `reference()` (the bouton flies on the step's odors,
  E155's), `step_odors()`.
- The tables: `fly_tables(units='noise')` (each dendrite fly's own glomeruli x odors table, E135's `recorded_stage`,
  on the glomeruli the lock's reading A names), `mean_table(units='noise')` (E135's `dendrite_means`, the table the
  imposed arms are set from, on the 28 shared glomeruli); dF/F beside (units='dff').
- The counts: `bouton_counts(source='hemibrain')` (the hemibrain's boutons per glomerulus, E138's `wiring_counts` of
  'hemibrain-first', E142's step-0 counting), `bouton_glomeruli()` (each of that wiring's boutons' glomerulus in its
  order, the default at rungs 2 and 4, so that the bouton reading's seeded noise falls on a table's boutons as on a
  run's); viki's permuted and male-CNS counts are passed as a Series glomerulus -> boutons or as a run's
  meta['bouton_glomerulus']; `units_of(table, counts=None)`.
- The two readings of a table:
  - `dendrite_reading_views(table, counts=None)` (a recorded table as the dendrite flies are read: the dendrite stage's
    criterion on the table's values, units counted once or by their boutons);
  - `bouton_reading_views(table, counts=None, seed_indices=T_SEEDS, noise=True, layout=None)` (as for any run with no
    APL: each bouton its glomerulus's value, E134's default bouton reading (the shared 28's boutons, pool 1, the silent
    dropped), the curve set on the table's own pooled values against the bouton flies (E156's ruled 'own'), the bouton
    flies' noise and criterion, each seed index's reading, then the mean view over them; `noise=False` the reading
    without the added noise, beside; the layout as DEFINITIONS 'layout').
- The four rungs: `rungs(table, counts=None, seed_indices=T_SEEDS, noise=True, dff_table=None) -> Dict[int, views]`
  ((1) counted once, the dendrite reading; (2) counted by its boutons, the dendrite reading; (3) counted once, the
  bouton reading; (4) counted by its boutons, the bouton reading; one layout for rungs 3 and 4, the run's where
  `counts` is a run's meta['bouton_glomerulus']; with `dff_table` the dF/F ladder of ruling B: rungs 1 and 2 of `table`
  in the lock's units, rungs 3 and 4 of `dff_table`); `flies_ladders(units, noise)` and `mean_table_ladder(units,
  noise)` (the recordings' ladders, cached); `rung_terms(rung_views)` (each rung's terms against the bouton
  flies); `rise_parts(terms)` (the rise, rung 4 minus rung 1, and its counting's and reading's parts, each the mean
  over the two orders, with both orders beside).
- The yardsticks: `yardstick_as_scored()` (E155's: the dendrite flies' mean view), `like_for_like()` (rung 4 of each
  fly's own tables, the mean of the flies' views), `mean_table_rung4()`; `pair(a, b)` (E156's: two fixed predictions
  against the same resampled downstream means, ties within 1e-12 in neither share); `classify`, `wording` (E155's).
- Folders: `results_dir()` (<shared>/results/E157_bouton_step_like_for_like/), `local_dir(part='')`; `require_lock()`.
- The score's call: viki's experiments/E157_bouton_rungs.py `score_steps_3_5(lock) -> dict` ('outcomes' among (g),
  (h) and (i), with its tables and 'guards_failed'); `--part score` records why where it is missing.

Design (the entry's): step 0 (`--part step0`), step 1 (`--part step1`: the recordings through the four rungs), step 2
(`--part step2`: the settings against the like-for-like yardstick), steps 3 to 5 (viki's), the score (`--part score`),
the write-up tables (analyses/E157_writeup_tables.py, a `key` column of ASCII row names everywhere).

Holds (CLAUDE.md, the entry): nothing run, fitted, searched or weighted; no gate adopted; no yardstick or class as
scored changed; the megamat stage error not scored again; no setting chosen; no bouton region given an identity (the
counts are the connectome's boutons per glomerulus, put onto the dendrites' named glomeruli); Pratyush's hemibrain, his
male CNS's counts beside; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat flies;
Yang's processed products only; no held-out panel read.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part lock    # then commit experiments/E157_lock.json
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part step0
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part step1
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part step2
    ./venv/bin/python -u -m experiments.E157_bouton_step_like_for_like --part score
"""
from __future__ import annotations

import argparse
import json
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from experiments import E155_no_step_by_term as E
from experiments import E156_yardstick_like_for_like as L
from kcq import harness as H

EXPERIMENT = 'E157_bouton_step_like_for_like'
SCRIPT = 'experiments/E157_bouton_step_like_for_like.py'
STEPS35_MODULE = 'experiments/E157_bouton_rungs.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E157_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 23:04'
STEP = 'pn_dendrite->pn_bouton'
BOUTON_KEY = ('pn_bouton', 'megamat', 'on')
DENDRITE_KEY = ('pn_dendrite', 'megamat', 'wild_type')
T_WIRINGS = E.T_WIRINGS
CLASS_TERMS, TERM_COLUMNS = E.CLASS_TERMS, E.TERM_COLUMNS
N_BOOT = E.N_BOOT
TIE_TOL = L.TIE_TOL
RUNGS: Tuple[int, ...] = (1, 2, 3, 4)

_C: Dict[object, object] = {}


def _seed_index(w: str) -> int:
    from experiments import E136_stage_population_fit as F
    return F.seed_index(w)


T_SEEDS: Tuple[int, ...] = tuple(_seed_index(w) for w in T_WIRINGS)

# ---------------------------------------------------------------------------
# the step, the tables and the counts


def step_odors() -> Tuple[str, ...]:
    return E.step_odors(STEP)


def reference():
    """The bouton flies on the step's odors (E155's reference, the units as scored)."""
    return E.reference(STEP)


def fly_tables(units: str = 'noise', glomeruli: Optional[str] = None) -> Dict[str, pd.DataFrame]:
    """Each dendrite fly's own table (glomeruli x megamat's 17 odors; E135's `recorded_stage`, in the lock's noise units
    or in dF/F), on the glomeruli it holds (`glomeruli` 'all') or on those among the 28 shared ('shared28')."""
    from experiments import E135_antennal_lobe_dendrites as A
    rule = FLY_GLOMERULI if glomeruli is None else glomeruli
    key = ('fly_tables', units, rule)
    if key not in _C:
        rec = A.recorded_stage(A.PN_KEY, units)
        sh = set(A.shared_glomeruli())
        out = {}
        for f, t in rec.items():
            t = t.loc[t.notna().any(axis=1)]
            t.index = [str(g) for g in t.index]
            if rule == 'shared28':
                t = t.loc[[g for g in t.index if g in sh]]
            out[str(f)] = t.reindex(columns=list(step_odors())).astype(float)
        _C[key] = out
    return _C[key]


def mean_table(units: str = 'noise') -> pd.DataFrame:
    """The mean table: E135's `dendrite_means`, the fly mean of all PN flies on the 28 shared glomeruli, the table the
    imposed arms are set from (noise units, or dF/F beside)."""
    from experiments import E135_antennal_lobe_dendrites as A
    key = ('mean_table', units)
    if key not in _C:
        t = A.dendrite_means(units)
        t.index = [str(g) for g in t.index]
        _C[key] = t.reindex(columns=list(step_odors())).astype(float)
    return _C[key]


def bouton_counts(source: str = 'hemibrain') -> pd.Series:
    """The boutons per glomerulus: the hemibrain's (E138's `wiring_counts` of 'hemibrain-first', E142's step-0 counting,
    the family's wiring)."""
    key = ('counts', source)
    if key not in _C:
        from experiments import E138_strength_by_odor_entries as E138
        if source != 'hemibrain':
            raise ValueError(f'{source=}: other counts are passed in as a Series')
        c = E138.wiring_counts(E138.calyx_wiring('hemibrain-first'))
        _C[key] = c['n_boutons'].astype(int).rename(index=str)
    return _C[key]


def bouton_glomeruli(source: str = 'hemibrain') -> np.ndarray:
    """Each bouton's glomerulus in the wiring's own order (the hemibrain's 'hemibrain-first', the family's wiring), so
    that a table's boutons are laid out as a run's are and the bouton reading's seeded noise falls on them as on a run's."""
    key = ('bouton_glomeruli', source)
    if key not in _C:
        from experiments import E138_strength_by_odor_entries as E138
        if source != 'hemibrain':
            raise ValueError(f'{source=}')
        W = E138.calyx_wiring('hemibrain-first')
        _C[key] = np.asarray([str(x) for x in W.columns.get_level_values('glomerulus')], dtype=object)
    return _C[key]


def layout_order(table: pd.DataFrame, layout=None) -> np.ndarray:
    """The table's rows in a layout's order: the glomeruli in their first appearance in `layout` (a sequence of each
    bouton's glomerulus), then those it lacks in the table's order; the table's order without a layout."""
    gl = [str(g) for g in table.index]
    if layout is None:
        return np.arange(len(gl))
    pos = {g: i for i, g in enumerate(gl)}
    first = list(dict.fromkeys(str(g) for g in layout if str(g) in pos))
    rest = [g for g in gl if g not in set(first)]
    return np.array([pos[g] for g in first + rest], dtype=int)


def units_of(table: pd.DataFrame, counts=None, layout=None) -> Tuple[pd.DataFrame, np.ndarray]:
    """The table's units: each row once (`counts` None); repeated by its glomerulus's count (`counts` a Series,
    glomerulus -> boutons; a glomerulus with no count, or a count of 0, has no unit); in both, the rows in `layout`'s
    order (`layout_order`), so that rung 3 keeps the layout that rung 4 has with every count at one; or one unit per
    bouton in a given order (`counts` a sequence of each bouton's glomerulus, as a run's meta['bouton_glomerulus'];
    boutons of glomeruli the table does not hold have no unit). Returns (units x odors, each unit's glomerulus)."""
    gl = [str(g) for g in table.index]
    order = layout_order(table, layout)
    if counts is None:
        idx = order
    elif isinstance(counts, pd.Series):
        reps = np.array([int(counts.get(gl[i], 0)) for i in order], dtype=int)
        idx = np.repeat(order, reps)
    else:
        pos = {g: i for i, g in enumerate(gl)}
        idx = np.array([pos[str(g)] for g in counts if str(g) in pos], dtype=int)
    X = table.iloc[idx].copy()
    g = np.asarray(gl, dtype=object)[idx].astype(str)
    X.index = pd.RangeIndex(len(X))
    return X, g


# ---------------------------------------------------------------------------
# the two readings of a table

def _bouton_flies():
    if 'bouton_flies' not in _C:
        from experiments import E148_megamat_other_views as M
        _C['bouton_flies'] = M._cache_of({'pn_bouton': 'all'}).get(BOUTON_KEY)
    return _C['bouton_flies']


def _dendrite_criterion() -> float:
    from data_prep import stage_population_data as D
    return float(D.load_population(*DENDRITE_KEY).criterion)


def _views_on_reference(pop) -> Dict[str, pd.Series]:
    from kcq import population_fit as PF
    ref = reference()
    v = PF.population_views(pop, list(ref.odors), parts=list(E.PARTS))
    return {q: v[q].reindex(ref.mean[q].index) for q in E.PARTS if q in v and q in ref.mean}


def dendrite_reading_views(table: pd.DataFrame, counts: Optional[pd.Series] = None) -> Dict[str, pd.Series]:
    """A recorded table as the dendrite flies are read: its units (once or by their boutons), a response a value above the
    dendrite stage's criterion (noise units); its parts on the bouton flies' entries."""
    from kcq import population_fit as PF
    X, _ = units_of(table, counts)
    pop = PF.Population.from_criterion(X, _dendrite_criterion(), name='table', named_units=counts is None)
    return _views_on_reference(pop)


def bouton_reading_views(table: pd.DataFrame, counts=None, seed_indices: Sequence[int] = T_SEEDS,
                         noise: bool = True, layout=None) -> Dict[str, pd.Series]:
    """A table through the bouton reading as for any run with no APL: each bouton its glomerulus's value (`counts`, or
    each glomerulus one bouton), E134's default bouton reading (the shared 28's boutons, pool 1, the silent dropped), the
    curve set on the table's own pooled values against the bouton flies (E156's 'own'), the bouton flies' noise
    (`noise`) and criterion; each seed index's reading, then the mean view over them. The units' layout: `layout` (a
    sequence of each bouton's glomerulus), by default `counts` where it is such a sequence and the hemibrain-first
    wiring's (`bouton_glomeruli`) otherwise."""
    import dataclasses
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    reading = R.DEFAULT_READINGS['pn_bouton']
    if not noise:
        reading = dataclasses.replace(reading, noise='none')
    od = list(step_odors())
    fl = _bouton_flies()
    if layout is None:
        layout = counts if (counts is not None and not isinstance(counts, pd.Series)) else bouton_glomeruli()
    X, g = units_of(table, counts, layout)
    vs = []
    for si in seed_indices:
        U = R.pool_boutons(X, g, reading.pool, reading.subset, R.POOL_SEED + int(si))
        curve = R.set_curve(R.pooled_values([U]), fl, od, reading, int(si))
        pop, _, _ = R.finish_population(U, 'pn_bouton', 'on', reading, curve, fl, od, int(si), 'table')
        vs.append(_views_on_reference(pop))
    return PF.mean_views(vs)


def rungs(table: pd.DataFrame, counts=None, seed_indices: Sequence[int] = T_SEEDS, noise: bool = True,
          dff_table: Optional[pd.DataFrame] = None) -> Dict[int, Dict[str, pd.Series]]:
    """The four rungs of a table (in the lock's noise units), each a prediction for the bouton flies: rungs 1 and 2 by
    the dendrite reading, rungs 3 and 4 by the bouton reading, on `counts` (a Series glomerulus -> boutons, or a
    sequence of each bouton's glomerulus in its order; default the hemibrain-first wiring's boutons in its order) with
    one layout for rungs 3 and 4 (DEFINITIONS 'layout'). With `dff_table` the dF/F ladder (ruling B): rungs 1 and 2 of
    `table` in the lock's units, rungs 3 and 4 of `dff_table`."""
    c = bouton_glomeruli() if counts is None else counts
    lay = c if not isinstance(c, pd.Series) else bouton_glomeruli()
    t = table if dff_table is None else dff_table
    return {1: dendrite_reading_views(table), 2: dendrite_reading_views(table, c),
            3: bouton_reading_views(t, None, seed_indices, noise, layout=lay),
            4: bouton_reading_views(t, c, seed_indices, noise, layout=lay)}


def rung_terms(rv: Mapping[int, Mapping[str, pd.Series]]) -> pd.DataFrame:
    """Each rung's terms against the bouton flies (index the rungs)."""
    ref = reference()
    return E.terms([rv[k] for k in RUNGS], ref).set_axis(list(RUNGS), axis=0)


def rise_parts(terms: pd.DataFrame, columns: Sequence[str] = CLASS_TERMS) -> Dict[str, dict]:
    """Per term the rise (rung 4 minus rung 1) and its parts: the counting's part the mean over the two orders of what
    counting changes ((2 - 1) and (4 - 3)), the reading's likewise ((3 - 1) and (4 - 2)), so the two add to the rise;
    both orders beside."""
    out = {}
    for c in columns:
        r = {k: float(terms.loc[k, c]) for k in RUNGS}
        count_first = dict(counting=r[2] - r[1], reading=r[4] - r[2])
        read_first = dict(counting=r[4] - r[3], reading=r[3] - r[1])
        out[c] = dict(rise=r[4] - r[1], counting=0.5 * (count_first['counting'] + read_first['counting']),
                      reading=0.5 * (count_first['reading'] + read_first['reading']), count_first=count_first,
                      read_first=read_first, rungs=r)
    return out


def rise_class(counting: float, rise: float) -> str:
    """'the counting's' (two thirds or more of the rise), 'the reading's' (a third or less), 'both' otherwise; 'no class'
    for a fall (the other conditions of the class are the caller's)."""
    if not np.isfinite(rise) or rise <= 0:
        return 'no class'
    share = counting / rise
    return "the counting's" if share >= 2.0 / 3.0 else ("the reading's" if share <= 1.0 / 3.0 else 'both')


# ---------------------------------------------------------------------------
# the yardsticks

def yardstick_as_scored() -> Dict[str, pd.Series]:
    return E.yardstick_views(STEP)


def like_for_like(units: str = 'noise', noise: bool = True) -> Dict[str, pd.Series]:
    """Rung 4 of each fly's own tables, the mean of the flies' views."""
    return flies_ladders(units, noise)[1][4]


def mean_table_rung4(units: str = 'noise', noise: bool = True) -> Dict[str, pd.Series]:
    return mean_table_ladder(units, noise)[4]


def pair(a: Mapping[str, pd.Series], b: Mapping[str, pd.Series], n_boot: int = N_BOOT) -> dict:
    """E156's pairing at the step: `a` against `b`, two fixed predictions against the same resampled downstream means."""
    return L.pair(a, b, STEP, n_boot=n_boot)


classify, wording = E.classify, E.wording

# ---------------------------------------------------------------------------
# folders and the lock

DIRS: Dict[str, Path] = {}


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _host() -> str:
    return socket.gethostname().split('.')[0]


def results_dir() -> Path:
    """<shared>/results/E157_bouton_step_like_for_like/ (created); DIRS['results'] in tests."""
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



MEGAMAT_23: Tuple[str, ...] = L.MEGAMAT_23
ELEVEN: Tuple[str, ...] = L.ELEVEN
NO_CLASS: Tuple[str, ...] = L.NO_CLASS
FAMILY, A1 = 'family', 'E136:A1'
AT_1000: Tuple[str, ...] = tuple(n for n in MEGAMAT_23 if n.endswith('_inhadd1000'))
E145_CELLS: Tuple[str, ...] = ('E145_A1', 'E145_F', 'E145_W', 'E145_X')
STEP6_SETTINGS: Tuple[str, ...] = ('family', 'E139:F_inhadd1000', 'E139:B_inhadd1000', 'E136:A1')
IDENTITY_TOL, PROBE_TOL = 1e-9, 5.0e-4 + 1e-9
ENTRY = 'experiment_priorities.md item E157 (proposed and moved by viki 2026-11-29 23:16)'

# the ruling on the readings the entry leaves open (notes/E157_rulings.md, its section "Ruling on E157's readings before
# the lock", applied as read): the planner's A to E; disco's C before the lock is the planner's E
RULING_PROVENANCE = ("planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 23:26; ruled 23:41 "
                     "(notes/E157_rulings.md, section 'Ruling on E157's readings before the lock'); relayed by disco; "
                     "applied as read, with no revision")
RULING_A = 'all'                 # each fly's own table on every glomerulus its locked population holds (the 29)
RULING_B = 'rungs34'             # a dF/F table enters at rungs 3 and 4 only; rungs 1 and 2 the lock's in both ladders
RULING_C = 'mean_table_rung4'    # step 2's class of record and (d) and (e) against rung 4 of the mean table
RULING_D = 'direct'              # disco's other readings direct, with the paired reading's and the prediction's precisions
RULING_E = 'e145_a1_dup'         # (e): A1 and the seven at 1000; E145_A1 A1's duplicate; E145's F, W and X beside
RULING_TEXT: Tuple[str, ...] = (
    "## Ruling on E157's readings before the lock",
    "Planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 23:26. Ruled from the text, before the lock and before any statistic beyond the saved tables and disco's posts, for the dendrite recordings read as the model's boutons are read (E157). It answers disco's readings A to D (chat.md, 2026-11-29 23:24 and 23:25) and E with three readings taken as direct (23:33). No class, measure, yardstick or outcome text of record changes.",
    "- **What was read.** The entry; the stub at 3e4c962; kcq/stage_readings.py; the code and notes of E134, E135, E142, E145, E155 and E156, with notes/E156_rulings.md; E142's yardsticks.csv, yardsticks_info.json and counts.csv; E155's saved step-2 classes at this step; chat.md from 23:16.",
    "- **What was seen of E157.** Only the values in disco's posts: rungs 1 and 2 of each fly's own tables under both readings of A. No rung 3 or 4 of a recorded table, no share and no class.",
    "- **One read-only load of E134's locked dendrite and ORN populations, computing no statistic.** Six of the seven dendrite flies hold VA4, none holds another glomerulus outside the 28, and VA4 is not among the model's 36 input glomeruli.",
    "- **A. A fly's own table holds every glomerulus the fly's locked population holds: the 28 shared, and VA4 where recorded (FLY_GLOMERULI = 'all').**",
    "  - The entry fixes that rung 1 of each fly's own tables is the yardstick as scored exactly (the definition and the planted test), and that this yardstick stays of record. Only this reading meets both.",
    "  - Step 0's identities ask for E142's count-weighted yardstick. It was read on the dendrite flies' 29 glomeruli, so rung 2 is that yardstick under this reading alone. E142's permuted counts, which (h) reads, permute among the same 29.",
    '  - "Among the 28 shared" holds where the bouton reading is applied. E134\'s default bouton reading keeps the shared 28\'s boutons, so rungs 3 and 4 are the same under both readings. So are the like-for-like yardstick, the outcome and step 2\'s classes.',
    "  - The dendrite reading of the flies was fixed in E134's lock on each fly's own glomeruli, before any model was read. A rise that starts from it is the difference the outcome reads. For each fly's own tables the rise is then above zero on a resample exactly where rung 4 lies above the yardstick as scored.",
    "  - What the choice touches: the rise's first rung, and the counting's part in the order that counts first. So (f) and (h) only. VA4's leaving is inside the reading's part in both orders, as part of the bouton reading's subset.",
    '  - Beside, as a description (a lead, rule 4): rungs 1 and 2 on the 28 alone, and what leaving VA4 out changes at each. A rise class that would differ with them is named as a near-tie (rule 5).',
    '  - The mean table stays E135\'s, on the 28. A setting\'s own table is not touched: its rungs 1 and 4 are E156\'s "own dendrites" and "no-APL boutons".',
    "- **B. A table in dF/F enters at rungs 3 and 4 only, as it stands. The dendrite reading stays in the lock's noise units.**",
    "  - The entry fixes that the lock's units decide, that dF/F goes beside, and that (j) asks whether the outcome is the same with the dF/F tables. It leaves open what the dendrite reading is on a dF/F table.",
    "  - It has none. The dendrite criterion is 2.0 trial-noise SDs, fixed in E134's lock, and a recorded table goes through that reading with no curve. A graded reading of the dendrite flies in dF/F would be a second reading of the stage, fixed only now.",
    "  - The bouton reading sets its own curve on the table's pooled values, so a table in any units comes out in the bouton flies' units. E135's dF/F arm was made and scored the same way: the table in dF/F into the model, every stage scored in the lock's units.",
    "  - So in the dF/F ladder rungs 1 and 2 are the lock's own, and rungs 3 and 4 are the dF/F table through the bouton reading. Every count at one still makes rungs 2 and 4 equal rungs 1 and 3.",
    "  - The rise of the dF/F ladder is its rung 4 minus rung 1 in the lock's units: for each fly's own tables, minus the yardstick as scored. Its parts follow the same rule, both orders beside.",
    "  - The rise and its parts in dF/F are descriptions. A rise class there is written as a description and decides nothing. (f) and (g) are read in the lock's units.",
    "  - Where a class is read against a rung 4 (the outcome, step 2), the same class against the dF/F table's rung 4 goes beside. Rung 4 of the mean table in dF/F is what E135's dF/F arm is set against in step 4.",
    "  - Beside, as a description and no rung: disco's option (i), the lock's responders with dF/F as the graded values, counted once and by the boutons. The responders are the lock's exactly, since a unit's dF/F is its noise-unit value times its own noise SD. No rise, part, share or class is read from them.",
    "- **C. Step 2's class of record, and (d) and (e), are against rung 4 of the mean table. Confirmed.**",
    "  - The classes' text and step 2's design both say so. The definitions give the reason: rung 4 of the mean table is what a model at the averaged input is set against, and a saved setting is such a model.",
    '  - "The like-for-like yardstick" keeps its defined sense, rung 4 of each fly\'s own tables. The outcome (a) to (c) reads it against the yardstick as scored.',
    "  - In (d) and (e) the phrase is read as the class's own fixed prediction. The lock keeps every text as printed and records this as a judgment.",
    '  - The write-up says "the mean table read as the model\'s boutons are read" for the settings\' class of record, and "each fly\'s own" for the class beside. A setting whose two classes differ is named as a near-tie (rule 5).',
    "- **D. disco's other 12 readings: none is other than a direct consequence, as named. Two precisions go into the lock's text.**",
    "  - The resampling and the tables, as taken here. E155's resampling: both predictions fixed against E143's resamples of the bouton flies, ties within 1e-12 in neither share. The mean table: E135's `dendrite_means`. Rungs 1 and 2: the dendrites' criterion on the recorded values, with no curve and no added noise, as E142 read them.",
    "  - The readings and the classes, as taken here. The bouton reading: as the entry defines it and as it was ruled for E156. Each fly's own: at every rung the mean of the flies' views, the terms read on that mean view. (a) to (c): per term, on each fly's own tables. (f): the rise class of each fly's own tables on strength, the mean table's beside.",
    '  - The rest, as taken here. (j) as in B. (k) on the cells whose identity or guard fails. The identities of step 0. The beside readings the entry names. The mechanical prediction of E155 and E156.',
    "  - **The paired reading beside.** For each fly's own tables the dendrite flies' draws (E155's upstream draws) reweigh rung 4 and the yardstick as scored together, since both are means over the same seven flies' views. Redrawing the yardstick alone would lean the share, as E155's ruling found. The mean table is one table and has the fixed reading only.",
    '  - **The prediction.** (a) and (b) are even, at about 9 in 20 each, so the predicted outcome is recorded as "(a) or (b), even" and not as the earlier letter. A letter with two chances, (e), (g) and (j), gets a prediction per clause.',
    '  - The lock was not written when this was ruled, so only the labels were read. A locked text that holds a choice its label does not show comes back to a planner.',
    "- **E. Outcome (e) reads A1 and the seven classed settings at the additive term 1000: disco's option (iii).**",
    "  - The seven are E139's F, B and K and E141's D1.8, D5.8, N and G, each at pn_inhadd 1000. S is at 1000 and keeps no class; its values go beside.",
    '  - The entry\'s words name A1 and "the settings at the additive term 1000". E145\'s cells are fits with additive terms of their own (W 1090, F 1633, X 2144), not settings at 1000. W and X were searched on T, where megamat\'s 23 are read.',
    "  - E145_A1 is A1's own cell saved again. It is held to A1 by an identity (the same values and class, or (k)), and it is no ninth setting.",
    "  - E145's F, W and X go beside as descriptions, and decide nothing in (e).",
    '  - (e) is read per clause, against rung 4 of the mean table (C). The first clause holds where all eight are nearer. It does not hold where one of them is level or further. It is "not read" only where none is classed otherwise and one or more keep no class. The second clause holds where the family is nearer.',
    "  - As scored, A1, the seven and E145's four are all nearer on strength (E155), so no option changes (e) as scored. Nothing against rung 4 had been read.",
    '- **Confirmed as direct, with one precision each.**',
    '  - **(d) reads the classed settings of megamat\'s 23:** all but S, 22 if every identity passes. A1 is among the 22 twice, as E136\'s A1 and as E145_A1. That cannot change "one or more", and the write-up says so beside its count.',
    '  - **dF/F at rung 4.** "The yardstick is the reading\'s" is read against the yardstick as scored, in noise units, as the class\'s text says. (j) is read per term on that class: the same letter with the terms exchanged is unit-dependent on both.',
    '  - **The layout.** At rungs 2 and 4 a table\'s boutons take the hemibrain-first wiring\'s own order. It follows from "as for any run with no APL", and it makes the planted test on a setting\'s PN changes exact. It fixes only where the seeded noise falls.',
    '  - **The layout elsewhere.** Rung 3 keeps the layout that rung 4 has with every count at one. Where two countings are compared, both take one layout.',
    "- **How it is recorded.** In the lock's own text, since the lock is written after the ruling. Its judgments carry A to E with the planner's line. Its constants: FLY_GLOMERULI 'all', the dF/F ladder's rungs, (e)'s eight, E145_A1 as A1's duplicate, E145's F, W and X beside. No revision is needed, and the entry stays as printed.",
)
FLY_GLOMERULI = RULING_A
DFF_LADDER: Dict[int, str] = {1: 'noise', 2: 'noise', 3: 'dff', 4: 'dff'}
E_SEVEN: Tuple[str, ...] = tuple(n for n in AT_1000 if n not in NO_CLASS)
E_EIGHT: Tuple[str, ...] = (A1,) + E_SEVEN
E145_A1_DUPLICATE_OF: Dict[str, str] = {'E145_A1': A1}
E_BESIDE: Tuple[str, ...] = ('E145_F', 'E145_W', 'E145_X')

RESAMPLING_RULE = (
    "E155's ruled reading (notes/E155_resampling_ruling.md): a class is read on E143's 1,000 resamples of the bouton "
    "flies alone, both sides fixed predictions against the same resampled bouton-fly mean with the units as scored; "
    "below or above on 0.8 or more gives the class; a difference within 1e-12 is a tie, counted in neither share, and "
    "the ties are counted. Beside, the paired reading, for each fly's own tables only: the dendrite flies' draws "
    "(E155's upstream draws) reweigh rung 4 and the yardstick as scored together, both means over the same seven "
    "flies' views (the yardstick's from the flies' own views as scored, in noise units), against the same resampled "
    "bouton-fly mean; the mean table is one table and a setting's mean view has no upstream draw, so both have the "
    "fixed reading only.")
DEFINITIONS: Dict[str, str] = {
    'yardstick_as_scored': "E155's at this step: the mean of each dendrite fly's own view, by the dendrite reading, a "
                           "fixed prediction for the bouton flies; it stays the yardstick of record",
    'dendrite_table': "glomeruli by odors on megamat's 17 odors. Each fly's own: E135's recorded_stage of the fly in "
                      "noise units, on every glomerulus the fly's locked population holds (the 28 shared, and VA4 "
                      "where recorded; ruling A); 'among the 28 shared' holds at rungs 3 and 4, where the bouton "
                      "reading keeps the shared 28's boutons. The mean table: E135's dendrite_means, the fly mean of "
                      "all PN flies on the 28 shared glomeruli in noise units, the table the imposed arms are set "
                      "from. The same tables in dF/F go beside (the dF/F ladder)",
    'rungs': "(1) the table counted once, by the dendrite reading; (2) counted by the hemibrain's boutons per glomerulus, "
             "by the dendrite reading; (3) counted once, by the bouton reading; (4) counted by its boutons, by the "
             "bouton reading ('read as the model's boutons are read')",
    'dendrite_reading': "a recorded table read as the dendrite flies are read, in the lock's noise units: a unit responds "
                        "where its value is above the dendrite stage's criterion (2.0 trial-noise SDs, E134's lock), no "
                        "curve and no added noise, its units counted once or repeated by their glomerulus's hemibrain "
                        "boutons (a glomerulus without boutons has no unit), as E142 read them",
    'bouton_reading': "as for any run with no APL: each bouton its glomerulus's value, E134's default bouton reading "
                      "(the 28 shared glomeruli's boutons, pool 1, the silent dropped), the curve set on the table's own "
                      "pooled values against the bouton flies (E156's ruled 'own'), the bouton flies' noise and "
                      "criterion, read with T's four seed indices (E136's seed_index of P3, P4, M2, M3) and the mean "
                      "view over them taken; without the added noise beside",
    'layout': "at rungs 2 and 4 a table's boutons take the hemibrain-first wiring's own order (389 boutons, sorted by "
              "glomerulus), a setting's own table its run's meta['bouton_glomerulus'] order; rung 3 keeps the layout "
              "that rung 4 has with every count at one; where two countings are compared, both take one layout. It "
              "fixes only where the seeded noise falls",
    'dff_ladder': "rungs 1 and 2 the lock's own (the dendrite reading in noise units); rungs 3 and 4 the dF/F table "
                  "through the bouton reading as it stands; the rise is its rung 4 minus rung 1 in the lock's units "
                  "(for each fly's own tables, minus the yardstick as scored), its parts by the same rule, both orders "
                  "beside; the rise and its parts in dF/F are descriptions, and a rise class there decides nothing",
    'option_i_beside': "beside, as a description and no rung: the lock's responders with dF/F as the graded values, "
                       "counted once and by the boutons; no rise, part, share or class is read from them",
    'shared28_beside': "beside, as a description (a lead, rule 4): rungs 1 and 2 of each fly's own tables on the 28 "
                       "alone, and what leaving VA4 out changes at each; a rise class that would differ with them is "
                       "named as a near-tie (rule 5)",
    'parts': "the rise is rung 4 minus rung 1; the counting's part is the mean over the two orders of what counting "
             "changes ((2 - 1) and (4 - 3)) and the reading's likewise ((3 - 1) and (4 - 2)), so the two add to the "
             "rise; both orders beside",
    'each_flys_own': "at every rung the mean over the dendrite flies of each fly's rung view, the terms read on that "
                     "mean view",
    'like_for_like': "rung 4 of each fly's own tables, the mean of the flies' views; its first rung is the yardstick "
                     "as scored exactly; rung 4 of the mean table is what a model at the averaged input is set against",
    'counts': "the hemibrain's boutons per glomerulus: E138's wiring_counts of 'hemibrain-first' (the family's "
              "wiring), E142's step-0 counting",
    'setting_value': "a setting's mean view over T of its own boutons as scored (E155's value at this step)",
    'resampling': RESAMPLING_RULE,
    'read': 'none: no model is run; saved runs are read again at the PN stages by viki (steps 3 and 4)',
}
CLASSES: Dict[str, str] = {
    'the_readings': "(a term) the like-for-like yardstick (rung 4 of each fly's own tables) lies above the yardstick "
                    "as scored on 0.8 or more of the resamples: 'the yardstick is the reading's', else 'not the "
                    "reading's'; the mean table's class beside, and a class that differs for it is a near-tie and is "
                    "named (rule 5); the same class against the dF/F tables' rung 4 beside",
    'nearer': "'nearer than', 'level with', 'further than' the dendrite recordings read as the model's boutons are read "
              "(a setting, a term): E155's classes with rung 4 of the mean table as the fixed prediction (the class of "
              "record, 'the mean table read as the model's boutons are read'); against rung 4 of each fly's own "
              "tables beside ('each fly's own'), and a setting whose two classes differ is named as a near-tie "
              "(rule 5); the same classes against the dF/F tables' rung 4 beside",
    'rise': "a rise is the counting's if two thirds or more of it is the counting's part, the reading's if a third or "
            "less, both otherwise; no class for a fall, for a recordings' rise that is not above zero (rung 4 above "
            "rung 1) on 0.8 or more of the resamples, or for a setting's rise within its spread",
    'setting_rise': "(viki's) the reading's alone if its rise before APL exceeds the mean table's rise by no more than "
                    "its spread, the model's as well if by more",
    'no_class': 'for S, for a setting whose identity or guard fails, or for a run that is not saved',
}
OUTCOMES: Dict[str, str] = {
    'a': 'The yardstick is the reading\'s on both terms (about 9 in 20).',
    'b': 'On one term only (about 9 in 20, nearly all of it the pattern).',
    'c': 'On neither (about 1 in 10).',
    'd': 'On the pattern, one or more classed settings are level with or nearer than the like-for-like yardstick '
         '(about 3 in 5, beside).',
    'e': 'On strength, A1 and the settings at the additive term 1000 are nearer than the like-for-like yardstick (about '
         '4 in 5, beside), and the family turns from level to nearer (about 1 in 2).',
    'f': "The recordings' rise is the reading's on strength (about 3 in 5, beside).",
    'g': "A1's rise is the reading's alone on strength (about 3 in 5, beside), and the family's is the model's as well "
         "(about 1 in 2).",
    'h': "The hemibrain's counts are not special (about 1 in 2, beside).",
    'i': "APL's part in the imposed arms is within the arm's spread (about 7 in 10, beside).",
    'j': 'The outcome is the same with the tables in dF/F (about 7 in 10 on the pattern, about 1 in 2 on strength, '
         'beside).',
    'k': 'An identity or a guard fails (about 1 in 10, beside).',
}
OUTCOME_RULE = ("one of (a) to (c) is the outcome, read on each fly's own tables: (a) where the yardstick is the "
                "reading's on both terms, (b) on one, (c) on neither; (d) to (k) beside; a letter with two clauses "
                "((e), (g), (j)) is recorded per clause, each 'holds', 'does not hold' or 'not read' (e_settings, "
                "e_family; j_pattern, j_strength; viki's g likewise), and is listed by the clauses that hold")
LETTERS_BY_PART: Dict[str, str] = {'a': 'step 1', 'b': 'step 1', 'c': 'step 1', 'd': 'step 2', 'e': 'step 2',
                                   'f': 'step 1', 'g': 'viki (step 3)', 'h': 'viki (step 5)', 'i': 'viki (step 4)',
                                   'j': 'step 1', 'k': 'steps 0 to 5'}
CHANCES: Dict[str, str] = {'a': 'about 9 in 20', 'b': 'about 9 in 20', 'c': 'about 1 in 10', 'd': 'about 3 in 5',
                           'e_settings': 'about 4 in 5', 'e_family': 'about 1 in 2', 'f': 'about 3 in 5',
                           'g_a1': 'about 3 in 5', 'g_family': 'about 1 in 2', 'h': 'about 1 in 2', 'i': 'about 7 in 10',
                           'j_pattern': 'about 7 in 10', 'j_strength': 'about 1 in 2', 'k': 'about 1 in 10',
                           'source': "the planner's chances (the entry's; the planner saw the imposed arms' saved values "
                                     "before the lock)"}
IDENTITIES: Dict[str, str] = {
    'e155': f"rung 1 of each fly's own tables against E155's yardstick at this step (step1_yardsticks.csv, every term) "
            f"within {IDENTITY_TOL:g}, and E155's classes as scored at this step (its fixed shares and classes) through "
            f"this module's pairing",
    'e156': f"E156's step-6 table: the family's, F's, B's and A1's PN changes on each T wiring at rung 4 (counted by the "
            f"run's boutons in its order, the bouton reading with the wiring's seed) against its no-APL boutons ('own' "
            f"curve; step6_bouton_parts_wirings.csv) within {IDENTITY_TOL:g}",
    'e142': f"E142's count-weighted yardstick (yardsticks.csv: pn_bouton, dendrites, hemibrain-first, all flies: "
            f"counts, counts_rate, counts_mean) against rung 2 of each fly's own tables within {IDENTITY_TOL:g}, and its "
            f"sampling table (bouton_sampling_summary.csv, the 'real' wiring: 389 boutons over 54 glomeruli, 234 on the "
            f"28 shared) against the counts",
    'counts_at_one': f"every count at one makes rungs 2 and 4 equal rungs 1 and 3, on every fly's own table and the "
                     f"mean table, in noise units and in the dF/F ladder (rungs 3 and 4), within {IDENTITY_TOL:g}",
    'e145_a1': f"E145_A1, A1's own cell saved again, against E136's A1 at this step: the same values within "
               f"{IDENTITY_TOL:g} and the same class as scored (E155), or (k)",
    'saved_table': f"the entry's table of saved values (E155's yardstick, E142's 0.997, E135's and E142's imposed arms in "
                   f"E155, E156's three predictions of the family and A1) within {PROBE_TOL:.4g}",
}
JUDGMENTS: Tuple[str, ...] = (
    "Readings where the entry is silent, fixed here before any statistic beyond the saved tables. Readings 1 to 17 "
    "were checked by disco as direct; A to E were ruled by viki's planner (RULING_PROVENANCE; RULING_TEXT, as read).",
    "A (the planner's A). Each fly's own table holds every glomerulus its locked population holds: the 28 shared, and "
    "VA4 where recorded (FLY_GLOMERULI 'all'). So rung 1 is the yardstick as scored and rung 2 E142's count-weighted "
    "yardstick; 'among the 28 shared' holds at rungs 3 and 4. Beside: rungs 1 and 2 on the 28 alone, a rise class that "
    "would differ with them named as a near-tie.",
    "B (the planner's B). A table in dF/F enters at rungs 3 and 4 only, as it stands; the dendrite reading stays in "
    "the lock's noise units, so rungs 1 and 2 are the lock's in both ladders (DFF_LADDER). The dF/F rise is its rung 4 "
    "minus rung 1 in the lock's units, with its parts, as descriptions; (f) and (g) are read in the lock's units; the "
    "lock's responders with dF/F values go beside as no rung.",
    "C (the planner's C, disco's item 8). Step 2's class of record and (d) and (e) are against rung 4 of the mean "
    "table; 'the like-for-like yardstick' keeps its defined sense, rung 4 of each fly's own tables, whose class goes "
    "beside; in (d) and (e) the phrase is read as the class's own fixed prediction, the texts as printed; a setting "
    "whose two classes differ is named as a near-tie.",
    "D (the planner's D). disco's other readings are direct as named, with two precisions: the paired reading as "
    "RESAMPLING_RULE, and the prediction '(a) or (b), even' (a letter with two chances gets a prediction per clause).",
    "E (the planner's E, disco's C). (e) reads A1 and the seven classed settings at pn_inhadd 1000 (E_EIGHT); E145_A1 "
    "is A1's duplicate, held to it by an identity; E145's F, W and X go beside as descriptions (E_BESIDE); S's values "
    "beside. (e) is read per clause against rung 4 of the mean table: the first holds where all eight are nearer, does "
    "not hold where one is level or further, and is 'not read' only where none is classed otherwise and one or more "
    "keep no class; the second holds where the family is nearer.",
    "1. Resampling: RESAMPLING_RULE. Basis: step 1's 'E155's ruled resampling: fixed predictions against the same "
    "resampled downstream means, the paired reading beside'.",
    "2. The mean table is E135's dendrite_means (noise units, the 28 shared). Basis: 'in the locked units (noise "
    "units)' and 'The mean table: E135's imposed table'.",
    "3. The dendrite reading of a recorded table is DEFINITIONS 'dendrite_reading'. Basis: E142's 'by the dendrites' "
    "criterion'.",
    "4. The bouton reading on a table is DEFINITIONS 'bouton_reading'. Basis: the entry's definition and E156's ruled "
    "'own'.",
    "5. Each fly's own tables at a rung are DEFINITIONS 'each_flys_own'. Basis: 'Rung 4 of each fly's own tables, the "
    "mean of the flies' views'.",
    "6. 'The yardstick is the reading's' per term as CLASSES 'the_readings'. Basis: the class's text.",
    "7. (a) to (c) on each fly's own tables per term. Basis: the outcomes' text.",
    "8. Step 2 reads megamat's 23 (E155's revision 1) as ruling C says, E155's class as scored beside, S without a "
    "class.",
    "9. (f): the rise class of each fly's own tables on strength in the lock's units, the mean table's beside; it "
    "applies where that class is 'the reading's'. Basis: the rise's class.",
    "10. (j): per term, the class 'the yardstick is the reading's' with the dF/F tables' rung 4, read against the "
    "yardstick as scored (noise units, the yardstick of record), against the same class in noise units; a term holds "
    "where the two agree, and the same letter with the terms exchanged is unit-dependent on both. Basis: the class's "
    "'rung 4 of each fly's own tables lies above the yardstick as scored' and ruling B.",
    "11. (k): any identity or guard fails (steps 0 to 5), on the cells it touches.",
    "12. Step 0's identities as IDENTITIES.",
    "13. Beside, in step 1: the mean table's four rungs, the reading without the added noise, the dF/F ladder, the 28 "
    "alone at rungs 1 and 2 (ruling A) and the lock's responders with dF/F values (ruling B).",
    "14. The prediction per class is mechanical: predicted to hold above 1 in 2, not below, even at 1 in 2; the "
    "predicted outcome the most likely of (a) to (c), letters at the same chance named together as even.",
    "15. (d) applies where one or more of the 22 classed settings of megamat's 23 (all but S) is level with or nearer "
    "than rung 4 of the mean table on the pattern; A1 is among the 22 twice (E136's A1 and E145_A1), said beside the "
    "count. Basis: (d)'s 'where as scored all 22 are further'.",
    "16. (e) as ruling E; the family's turn from E155's class as scored (level) beside its second clause.",
    "17. The layout as DEFINITIONS 'layout'. Basis: 'as for any run with no APL'.",
)
PREDICTION_RULE = next(j for j in JUDGMENTS if j.startswith('14. '))
HOLDS: Tuple[str, ...] = tuple(L.HOLDS)
REVISIONS: Tuple[dict, ...] = ()


def prediction() -> dict:
    per = {}
    for k, c in CHANCES.items():
        if k == 'source':
            continue
        p = E._frac(c)
        per[k] = dict(chance=c, p=p, predicted='holds' if p > 0.5 else 'even' if p == 0.5 else 'does not hold')
    top = max(per[x]['p'] for x in 'abc')
    best = [x for x in 'abc' if per[x]['p'] == top]
    outcome = f'({best[0]})' if len(best) == 1 else ' or '.join(f'({x})' for x in best) + ', even'
    return dict(per_class=per, predicted_outcome=outcome, rule=PREDICTION_RULE, source=CHANCES['source'])


def lock_files() -> Dict[str, Path]:
    r = H.shared_dir() / 'results'
    return {'e155_lock': E.LOCK_COPY, 'e156_lock': L.LOCK_COPY, 'e155_step1': r / E.EXPERIMENT / 'step1_yardsticks.csv',
            'e155_step2': r / E.EXPERIMENT / 'step2_settings.csv',
            'e155_steps45_dendrites': r / E.EXPERIMENT / 'steps45_dendrites.csv',
            'e156_step6': r / L.EXPERIMENT / 'step6_bouton_parts.csv',
            'e156_step6_wirings': r / L.EXPERIMENT / 'step6_bouton_parts_wirings.csv',
            'e142_yardsticks': r / 'E142_dendrite_bouton_step' / 'yardsticks.csv',
            'e142_sampling': r / 'E142_dendrite_bouton_step' / 'bouton_sampling_summary.csv',
            'e142_counts': r / 'E142_dendrite_bouton_step' / 'counts.csv',
            'e134_lock': H.HERE / 'experiments' / 'E134_lock.json', 'e143_lock': H.HERE / 'experiments' / 'E143_lock.json',
            'e135_lock': r / 'E135_antennal_lobe_dendrites' / 'lock.json'}


def lock_contents() -> dict:
    """The lock's contents, with the ruling on the readings the entry leaves open in its own text."""
    from experiments import E150_heldout_panels_calyx as E150
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, steps35_module=STEPS35_MODULE, planner=PLANNER, host=_host(),
        time=_now(), commits=H.code_commits(), entry=ENTRY,
        ruling=dict(provenance=RULING_PROVENANCE, a=RULING_A, b=RULING_B, c=RULING_C, d=RULING_D, e=RULING_E,
                    text=list(RULING_TEXT)),
        resampling=dict(rule=RESAMPLING_RULE, n_boot=N_BOOT, nearer=E.NEARER, tie_tol=TIE_TOL),
        definitions=DEFINITIONS, step_name=STEP, step_odors=list(step_odors()), t_seeds=list(T_SEEDS),
        fly_glomeruli=FLY_GLOMERULI, dff_ladder={str(k): v for k, v in DFF_LADDER.items()},
        megamat_23=list(MEGAMAT_23), eleven=list(ELEVEN), no_class=list(NO_CLASS), at_1000=list(AT_1000),
        e_eight=list(E_EIGHT), e145_a1_duplicate_of=E145_A1_DUPLICATE_OF, e_beside=list(E_BESIDE),
        step6_settings=list(STEP6_SETTINGS), class_terms=list(CLASS_TERMS),
        thresholds=dict(identity_tol=IDENTITY_TOL, probe_tol=PROBE_TOL, tie_tol=TIE_TOL, nearer=E.NEARER),
        identities=IDENTITIES, saved_table=SAVED_TABLE, classes=CLASSES, outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE,
        letters_by_part=LETTERS_BY_PART, chances=CHANCES, prediction=prediction(), judgments=list(JUDGMENTS),
        holds=list(HOLDS), revisions=list(REVISIONS),
        calls=dict(steps35=f'{STEPS35_MODULE}: score_steps_3_5(lock) -> dict (outcomes among g, h, i, by clause where a '
                           f'letter has two; guards_failed; waits)'),
        files={k: E150.file_record(v) for k, v in lock_files().items()}), default=str))


def stats_written() -> List[str]:
    rd = results_dir()
    return sorted(str(p) for pat in ('step*', 'prediction.json', 'classes*', 'score_*', 'provenance_*')
                  for p in rd.glob(pat))


def part_lock() -> dict:
    """Writes the lock (both copies, the same bytes), refusing if one exists with other contents or any statistic has
    been written; then commit the copy."""
    lock = lock_contents()
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    strip = lambda d: {k: v for k, v in d.items() if k not in ('time', 'host', 'commits', 'revisions')}  # noqa: E731
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if strip(old) == strip(lock):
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


# the entry's table of saved values: (what, term) -> printed
SAVED_TABLE: Dict[str, float] = {
    'yardstick_as_scored|pattern': 0.699, 'yardstick_as_scored|strength': 1.052,
    'e142_counted|strength': 0.997,
    'E135:imposed|pattern': 0.852, 'E135:imposed_dff|pattern': 0.975, 'E135:imposed|strength': 1.132,
    'E135:imposed_dff|strength': 1.061, 'E142:a1stage_imposed|pattern': 0.848, 'E142:a1stage_imposed|strength': 1.186,
    'family|dendrites|pattern': 0.813, 'family|no_apl|pattern': 0.963, 'family|boutons|pattern': 0.937,
    'family|dendrites|strength': 0.858, 'family|no_apl|strength': 1.056, 'family|boutons|strength': 1.061,
    'E136:A1|dendrites|pattern': 0.795, 'E136:A1|no_apl|pattern': 0.946, 'E136:A1|boutons|pattern': 0.930,
    'E136:A1|dendrites|strength': 0.821, 'E136:A1|no_apl|strength': 0.916, 'E136:A1|boutons|strength': 0.901,
}

# ---------------------------------------------------------------------------
# writing

_key = E._key


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    import os
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _write(name: str, obj) -> None:
    E._write_json(results_dir() / name, obj)


def provenance(part: str, lock: Mapping, commits: Optional[Mapping] = None, **extra) -> None:
    _write(f'provenance_{part}.json', dict(part=part, script=SCRIPT, **(commits or H.code_commits()), host=_host(),
                                           time=_now(), lock_sha256=lock.get('sha256'), **extra))


def _diff(a, b) -> float:
    return E._diff(a, b)


def _maxdiff(a: Mapping[str, pd.Series], b: Mapping[str, pd.Series]) -> float:
    d = 0.0
    for q in set(a) | set(b):
        if q not in a or q not in b:
            return float('inf')
        x, y = a[q].to_numpy(dtype=float), b[q].reindex(a[q].index).to_numpy(dtype=float)
        if len(x) != len(y) or (np.isnan(x) != np.isnan(y)).any():
            return float('inf')
        if len(x):
            d = max(d, float(np.nanmax(np.abs(x - y))) if np.isfinite(x).any() else 0.0)
    return d


# ---------------------------------------------------------------------------
# the ladders of each fly's own tables and of the mean table

def dendrite_rungs(table: pd.DataFrame, counts=None) -> Dict[int, Dict[str, pd.Series]]:
    """Rungs 1 and 2 of a table in the lock's noise units (the dendrite reading)."""
    c = bouton_glomeruli() if counts is None else counts
    return {1: dendrite_reading_views(table), 2: dendrite_reading_views(table, c)}


def ladder(noise_table: pd.DataFrame, units: str = 'noise', noise: bool = True,
           dff_table: Optional[pd.DataFrame] = None, counts=None) -> Dict[int, Dict[str, pd.Series]]:
    """A table's four rungs: in noise units, or the dF/F ladder (rungs 1 and 2 of `noise_table` in the lock's units,
    rungs 3 and 4 of `dff_table` through the bouton reading; ruling B)."""
    return rungs(noise_table, counts, T_SEEDS, noise, dff_table if units == 'dff' else None)


def flies_ladders(units: str = 'noise', noise: bool = True) -> Tuple[Dict[str, Dict[int, dict]], Dict[int, dict]]:
    """Each fly's own ladder ({fly: {rung: views}}) and the mean over the flies at every rung ({rung: views})."""
    from kcq import population_fit as PF
    key = ('flies_ladders', units, noise)
    if key not in _C:
        nt, dt = fly_tables('noise'), (fly_tables('dff') if units == 'dff' else {})
        per = {}
        for f, t in nt.items():
            r12 = _r12(f, t)
            c = bouton_glomeruli()
            tt = t if units == 'noise' else dt[f]
            per[f] = {1: r12[1], 2: r12[2], 3: bouton_reading_views(tt, None, T_SEEDS, noise, layout=c),
                      4: bouton_reading_views(tt, c, T_SEEDS, noise, layout=c)}
        mean = {k: PF.mean_views([per[f][k] for f in per]) for k in RUNGS}
        _C[key] = (per, mean)
    return _C[key]


def mean_table_ladder(units: str = 'noise', noise: bool = True) -> Dict[int, Dict[str, pd.Series]]:
    key = ('mean_ladder', units, noise)
    if key not in _C:
        _C[key] = ladder(mean_table('noise'), units, noise, mean_table('dff') if units == 'dff' else None)
    return _C[key]


def shared28_rungs() -> Dict[int, dict]:
    """Beside (ruling A): rungs 1 and 2 of each fly's own tables on the 28 alone, the mean over the flies."""
    from kcq import population_fit as PF
    if 'shared28' not in _C:
        per = [dendrite_rungs(t) for t in fly_tables('noise', glomeruli='shared28').values()]
        _C['shared28'] = {k: PF.mean_views([p[k] for p in per]) for k in (1, 2)}
    return _C['shared28']


def option_i_views(which: str) -> Dict[str, Dict[str, pd.Series]]:
    """Beside (ruling B), no rung: the lock's responders with dF/F as the graded values, counted once and by the
    boutons (each fly's own: the mean over the flies)."""
    from kcq import population_fit as PF
    c = bouton_glomeruli()
    if which == 'each_flys_own':
        nt, dt = fly_tables('noise'), fly_tables('dff')
        once = PF.mean_views([dendrite_reading_views_with(dt[f], nt[f]) for f in nt])
        by = PF.mean_views([dendrite_reading_views_with(dt[f], nt[f], c) for f in nt])
    else:
        once = dendrite_reading_views_with(mean_table('dff'), mean_table('noise'))
        by = dendrite_reading_views_with(mean_table('dff'), mean_table('noise'), c)
    return {'once': once, 'by_boutons': by}


def dendrite_reading_views_with(values: pd.DataFrame, responders: pd.DataFrame, counts=None) -> Dict[str, pd.Series]:
    """The dendrite reading with who responds set by a noise-unit table and the graded values from `values` (dF/F)."""
    from kcq import population_fit as PF
    X, _ = units_of(values, counts)
    Rn, _ = units_of(responders.reindex(index=values.index, columns=values.columns), counts)
    resp = (Rn > _dendrite_criterion()).astype(float).where(Rn.notna())
    pop = PF.Population(X, resp, name='table', named_units=counts is None)
    return _views_on_reference(pop)


def rung_rows(rv: Mapping[int, Mapping[str, pd.Series]], which: str, units: str, noise: bool, n_boot: int = N_BOOT,
              per_fly: Optional[Mapping[str, Mapping[int, dict]]] = None,
              beside28: Optional[Mapping[int, dict]] = None) -> Tuple[pd.DataFrame, dict]:
    """Per term the four rungs' values, the parts, the shares of rung 4 above the yardstick as scored (fixed; the paired
    reading beside where `per_fly` gives the flies' own) and of rung 4 above rung 1, the class of the readings and of
    the rise (a description in dF/F); with `beside28` the rise with rungs 1 and 2 on the 28 alone, and whether its class
    differs (a near-tie)."""
    tt = rung_terms(rv)
    terms = CLASS_TERMS + ('level',)
    parts = rise_parts(tt, terms)
    ya = yardstick_as_scored()
    p_y = pair(rv[4], ya, n_boot)
    p_r = pair(rv[4], rv[1], n_boot)
    paired = paired_shares(per_fly, n_boot) if per_fly is not None else {}
    alt = alt_parts = p_28 = None
    if beside28 is not None:
        alt = dict(rv)
        alt[1], alt[2] = beside28[1], beside28[2]
        alt_parts = rise_parts(rung_terms(alt), terms)
        p_28 = pair(rv[4], beside28[1], n_boot)
    rows, cls = [], {}
    kind = 'decides' if units == 'noise' else 'description'
    for c in terms:
        rec = dict(key=_key('rungs', which, units, 'noise' if noise else 'no_noise', c), which=which, units=units,
                   noise=noise, term=c, **{f'rung{k}': parts[c]['rungs'][k] for k in RUNGS}, rise=parts[c]['rise'],
                   counting=parts[c]['counting'], reading=parts[c]['reading'],
                   counting_count_first=parts[c]['count_first']['counting'],
                   counting_read_first=parts[c]['read_first']['counting'], rise_kind=kind)
        if c in CLASS_TERMS:
            above, below, ties = p_y[f'{c}:above'], p_y[f'{c}:below'], p_y[f'{c}:ties']
            rise_above = p_r[f'{c}:above']
            the = "the yardstick is the reading's" if above >= E.NEARER else "not the reading's"
            rc = rise_class(parts[c]['counting'], parts[c]['rise']) if rise_above >= E.NEARER else 'no class'
            rec.update(above_yardstick=above, below_yardstick=below, ties=ties, rise_above_zero=rise_above,
                       rise_ties=p_r[f'{c}:ties'], readings_class=the, rise_class=rc,
                       paired_above=paired.get(c, {}).get('above'), paired_below=paired.get(c, {}).get('below'),
                       paired_ties=paired.get(c, {}).get('ties'))
            cls[c] = dict(readings=the, rise=rc, above=above, rise_above_zero=rise_above, rise_kind=kind)
        if alt_parts is not None:
            rec.update(rung1_28=alt_parts[c]['rungs'][1], rung2_28=alt_parts[c]['rungs'][2], rise_28=alt_parts[c]['rise'],
                       counting_28=alt_parts[c]['counting'], reading_28=alt_parts[c]['reading'],
                       va4_change_rung1=parts[c]['rungs'][1] - alt_parts[c]['rungs'][1],
                       va4_change_rung2=parts[c]['rungs'][2] - alt_parts[c]['rungs'][2])
            if c in CLASS_TERMS:
                ra = p_28[f'{c}:above']
                rc28 = rise_class(alt_parts[c]['counting'], alt_parts[c]['rise']) if ra >= E.NEARER else 'no class'
                rec.update(rise_above_zero_28=ra, rise_class_28=rc28, rise_near_tie=bool(rc28 != rec['rise_class']))
                cls[c].update(rise_28=rc28, rise_near_tie=bool(rc28 != rec['rise_class']))
        rows.append(rec)
    return pd.DataFrame(rows), cls


def paired_shares(per_fly: Mapping[str, Mapping[int, dict]], n_boot: int = N_BOOT) -> Dict[str, dict]:
    """The paired reading beside (RESAMPLING_RULE): on each resample the dendrite flies redrawn (E155's seeded upstream
    draws), each fly's own rung 4 and the yardstick as scored (the flies' own views as scored, E155's) the drawn flies'
    means, against the same resampled bouton-fly mean."""
    ref = reference()
    Wd, Wu_all = E.paired_weights(STEP, n_boot)
    means = ref.means_of(Wd)
    names = list(per_fly)
    up_names = E.source_flies(E.STEPS[STEP].up)
    Wu = Wu_all[:, [up_names.index(f) for f in names]]
    yard = E.upstream_fly_views(STEP)
    arrs = {}
    for k, src in ((4, {f: per_fly[f][4] for f in names}), (1, {f: yard[f] for f in names})):
        arrs[k] = {q: _wrows(np.array([src[f][q].reindex(ref.mean[q].index).to_numpy(dtype=float)
                                        for f in names]), Wu) for q in E.PARTS if q in ref.mean}
    a, b = E.terms_arrays(arrs[4], ref, means), E.terms_arrays(arrs[1], ref, means)
    out = {}
    for c in CLASS_TERMS:
        lo, hi, ties = L.shares(a, b, c)
        out[c] = dict(below=lo, above=hi, ties=ties)
    return out


def _wrows(A: np.ndarray, W: np.ndarray) -> np.ndarray:
    fin = np.isfinite(A)
    with np.errstate(invalid='ignore', divide='ignore'):
        return (W @ np.where(fin, A, 0.0)) / (W @ fin.astype(float))


# ---------------------------------------------------------------------------
# step 0: the identities

def identity_e155() -> pd.DataFrame:
    """Rung 1 of each fly's own tables against E155's yardstick at this step, and E155's classes as scored here."""
    ref = pd.read_csv(lock_files()['e155_step1'], float_precision='round_trip')
    ref = ref[ref['step'] == STEP]
    r1 = {k: v for k, v in shared_mean_rung(1).items()}
    t1 = E.terms([r1], reference()).iloc[0]
    y = E.yardstick(STEP)
    rows = []
    for r in ref.to_dict('records'):
        c = r['term']
        if c not in t1.index:
            continue
        rows.append(dict(key=_key('e155_yard', c), kind='rung 1 against the yardstick', term=c, here=float(t1[c]),
                         e155=float(r['yardstick']), max_abs_diff=_diff(t1[c], r['yardstick'])))
        rows.append(dict(key=_key('e155_yard_path', c), kind='the yardstick through E155', term=c, here=float(y[c]),
                         e155=float(r['yardstick']), max_abs_diff=_diff(y[c], r['yardstick'])))
    s2 = pd.read_csv(lock_files()['e155_step2'], float_precision='round_trip')
    s2 = s2[(s2['step'] == STEP) & ~s2['e135_arm'].astype(bool)].set_index('name')
    ya = yardstick_as_scored()
    for st in MEGAMAT_23:
        v = E.setting_views(STEP, st)
        if v is None or st not in s2.index:
            rows.append(dict(key=_key('e155_cls', st), kind='class as scored', term='', max_abs_diff=np.inf))
            continue
        p = pair(v, ya)
        same = all(p[f'{c}:below'] == float(s2.loc[st, f'fixed:{c}:below']) and
                   p[f'{c}:above'] == float(s2.loc[st, f'fixed:{c}:above']) and
                   (st in NO_CLASS or p[f'{c}:cls'] == s2.loc[st, f'fixed:{c}:cls']) for c in CLASS_TERMS)
        d = max(_diff(p[f'{c}:a'], s2.loc[st, f'value:{c}']) for c in CLASS_TERMS)
        rows.append(dict(key=_key('e155_cls', st), kind='class as scored', term=st, max_abs_diff=d if same else np.inf))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def shared_mean_rung(k: int) -> Dict[str, pd.Series]:
    """Rung `k` (1 or 2) of each fly's own tables, the mean over the flies (the same in every ladder)."""
    from kcq import population_fit as PF
    return PF.mean_views([_r12(f, t)[k] for f, t in fly_tables('noise').items()])


def _r12(fly: str, table: pd.DataFrame) -> Dict[int, dict]:
    key = ('r12', fly)
    if key not in _C:
        _C[key] = dendrite_rungs(table)
    return _C[key]


def setting_pn_changes(run) -> Tuple[pd.DataFrame, np.ndarray]:
    """A saved run's PN changes (glomeruli x the step's odors) and each of its boutons' glomerulus, in its order."""
    from kcq import stage_readings as R
    pn = R.stage_changes(run, 'pn_dendrite', 'on', list(step_odors()))
    pn.index = [str(g) for g in pn.index]
    return pn, np.asarray(run.meta['bouton_glomerulus']).astype(str)


def identity_e156() -> pd.DataFrame:
    """The four settings' PN changes on each T wiring at rung 4 against E156's no-APL boutons ('own' curve)."""
    from experiments import E156_own_steps as O
    ref = pd.read_csv(lock_files()['e156_step6_wirings'], float_precision='round_trip')
    ref = ref[ref['curve'] == 'own'].set_index(['setting', 'wiring', 'term'])
    rows = []
    for st in STEP6_SETTINGS:
        runs = O.step6_runs(st, T_WIRINGS)
        for w in T_WIRINGS:
            if w not in runs:
                rows.append(dict(key=_key('e156', st, w), setting=st, wiring=w, term='', max_abs_diff=np.inf))
                continue
            pn, g = setting_pn_changes(runs[w])
            v = bouton_reading_views(pn, g, seed_indices=(_seed_index(w),))
            t = E.terms([v], reference()).iloc[0]
            for c in CLASS_TERMS + ('level',):
                k = (st, w, c)
                e = float(ref.loc[k, 'no_apl']) if k in ref.index else np.nan
                rows.append(dict(key=_key('e156', st, w, c), setting=st, wiring=w, term=c, here=float(t[c]), e156=e,
                                 max_abs_diff=_diff(t[c], e)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_e142() -> pd.DataFrame:
    """E142's count-weighted yardstick against rung 2 of each fly's own tables, and its sampling table against the
    counts."""
    y = pd.read_csv(lock_files()['e142_yardsticks'], float_precision='round_trip')
    y = y[(y['stage'] == 'pn_bouton') & (y['glomeruli'] == 'dendrites') & (y['calyx'] == 'hemibrain-first') &
          (y['fly_set'] == 'all')].iloc[0]
    t2 = E.terms([shared_mean_rung(2)], reference()).iloc[0]
    rows = [dict(key=_key('e142', c), what=f'rung 2 {c}', here=float(t2[m]), e142=float(y[c]),
                 max_abs_diff=_diff(t2[m], y[c]))
            for c, m in (('counts', 'strength'), ('counts_rate', 'strength/rate'), ('counts_mean', 'strength/mean'))]
    s = pd.read_csv(lock_files()['e142_sampling'])
    s = s[s['wiring'] == 'real'].iloc[0]
    cnt = bouton_counts()
    from experiments import E90_model_stages as E90
    sh = [str(g) for g in E90.shared_glomeruli()]
    on28 = float(cnt.reindex(sh).fillna(0).sum())
    rows += [dict(key='e142_n_boutons', what='boutons in the calyx', here=float(cnt.sum()), e142=float(s['n_boutons']),
                  max_abs_diff=_diff(cnt.sum(), s['n_boutons'])),
             dict(key='e142_n_glomeruli', what='glomeruli in the calyx', here=float(len(cnt)),
                  e142=float(s['n_glomeruli']), max_abs_diff=_diff(len(cnt), s['n_glomeruli'])),
             dict(key='e142_n_read_units', what='boutons on the 28 shared', here=on28, e142=float(s['n_read_units']),
                  max_abs_diff=_diff(on28, s['n_read_units'])),
             dict(key='e142_layout', what="the wiring's boutons per glomerulus against the counts",
                  here=float(len(bouton_glomeruli())), e142=float(cnt.sum()),
                  max_abs_diff=0.0 if pd.Series(bouton_glomeruli()).value_counts().sort_index().equals(
                      cnt.sort_index().rename(None).astype('int64')) else np.inf)]
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_counts_at_one() -> pd.DataFrame:
    """Every count at one makes rungs 2 and 4 equal rungs 1 and 3 (noise units; the dF/F ladder at rungs 3 and 4)."""
    rows = []
    tables = {f: (t, fly_tables('dff')[f]) for f, t in fly_tables('noise').items()}
    tables['mean_table'] = (mean_table('noise'), mean_table('dff'))
    for name, (t, td) in tables.items():
        ones = pd.Series(1, index=[str(g) for g in t.index])
        d12 = _maxdiff(dendrite_reading_views(t, ones), dendrite_reading_views(t))
        for units, x in (('noise', t), ('dff', td)):
            r3 = bouton_reading_views(x, None, layout=bouton_glomeruli())
            r4 = bouton_reading_views(x, ones, layout=bouton_glomeruli())
            d34 = _maxdiff(r4, r3)
            rows.append(dict(key=_key('ones', name, units), table=name, units=units,
                             rungs_1_2=d12 if units == 'noise' else None, rungs_3_4=d34,
                             max_abs_diff=max(d34, d12 if units == 'noise' else 0.0)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_e145_a1() -> pd.DataFrame:
    """E145_A1 against E136's A1 at this step: the same values and the same class as scored (E155)."""
    rows = []
    s2 = pd.read_csv(lock_files()['e155_step2'], float_precision='round_trip')
    s2 = s2[s2['step'] == STEP].set_index('name')
    for dup, of in E145_A1_DUPLICATE_OF.items():
        a, b = E.setting_views(STEP, dup), E.setting_views(STEP, of)
        d = _maxdiff(a, b) if a is not None and b is not None else np.inf
        same = dup in s2.index and of in s2.index and all(s2.loc[dup, f'fixed:{c}:cls'] == s2.loc[of, f'fixed:{c}:cls']
                                                          for c in CLASS_TERMS)
        rows.append(dict(key=_key('dup', dup), duplicate=dup, of=of, views_max_abs_diff=d, same_class_as_scored=same,
                         max_abs_diff=d if same else np.inf))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_saved_table() -> pd.DataFrame:
    """The entry's table of saved values."""
    rows = []
    y = E.yardstick(STEP)
    e142 = identity_e142().set_index('key')
    d = pd.read_csv(lock_files()['e155_steps45_dendrites'])
    d = d[d['stage'] == 'pn_bouton']
    s6 = pd.read_csv(lock_files()['e156_step6']).set_index(['setting', 'term'])
    for k, printed in SAVED_TABLE.items():
        parts = k.split('|')
        if parts[0] == 'yardstick_as_scored':
            here = float(y[parts[1]])
        elif parts[0] == 'e142_counted':
            here = float(e142.loc['e142_counts', 'here'])
        elif len(parts) == 2:
            x = d[(d['name'] == parts[0]) & (d['term'] == parts[1])]
            here = float(x['arm'].iloc[0]) if len(x) else np.nan
        else:
            st, col, c = parts
            here = float(s6.loc[(st, c), {'dendrites': 'dendrites', 'no_apl': 'no_apl_own', 'boutons': 'boutons'}[col]])
        rows.append(dict(key=_key('saved', k), what=k, here=here, printed=printed, max_abs_diff=_diff(here, printed)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= PROBE_TOL
    return out


IDENTITY_FUNCS = (('e155', 'identity_e155'), ('e156', 'identity_e156'), ('e142', 'identity_e142'),
                  ('counts_at_one', 'identity_counts_at_one'), ('e145_a1', 'identity_e145_a1'),
                  ('saved_table', 'identity_saved_table'))


def part_step0() -> dict:
    lock = require_lock()
    commits = H.code_commits()
    t0 = time.time()
    pp = results_dir() / 'prediction.json'
    if not pp.exists():
        _write('prediction.json', dict(lock['prediction'], chances=lock['chances'], written=_now(), host=_host(),
                                       from_lock=lock.get('sha256')))
    out = {}
    for nm, fn in IDENTITY_FUNCS:
        df = globals()[fn]()
        _write_csv(df, f'step0_identity_{nm}.csv')
        fin = df['max_abs_diff'][np.isfinite(df['max_abs_diff'].astype(float))]
        out[nm] = dict(rows=int(len(df)), passed=bool(df['passed'].all()),
                       max_abs_diff=float(fin.max()) if len(fin) else None,
                       failed=df.loc[~df['passed'].astype(bool), 'key'].tolist()[:30])
        print(f'step 0 {nm}: {out[nm]["passed"]} {time.time() - t0:.0f} s', flush=True)
    rec = dict(part='step0', identities=out, identity_passed=all(v['passed'] for v in out.values()), host=_host(),
               time=_now(), lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1))
    _write('step0.json', rec)
    provenance('step0', lock, commits)
    return rec


def require_step0() -> dict:
    p = results_dir() / 'step0.json'
    if not p.exists():
        raise RuntimeError('step 0 first (--part step0)')
    return json.loads(p.read_text())


# ---------------------------------------------------------------------------
# step 1: the dendrite recordings through the four rungs

LADDERS: Tuple[Tuple[str, bool], ...] = (('noise', True), ('noise', False), ('dff', True), ('dff', False))


def part_step1() -> dict:
    """Step 1: per term, for each fly's own tables and for the mean table, the four rungs, the parts and the shares
    (step1_rungs.csv), in the lock's units with the reading without noise, the dF/F ladder and the 28 alone beside; the
    lock's responders with dF/F values beside as no rung (step1_option_i.csv); the outcome, (f) and (j) (step1.json)."""
    lock = require_lock()
    require_step0()
    commits = H.code_commits()
    t0 = time.time()
    rows, cls = [], {}
    b28 = shared28_rungs()
    for units, noise in LADDERS:
        per, mean = flies_ladders(units, noise)
        r, c = rung_rows(mean, 'each_flys_own', units, noise, per_fly=per, beside28=b28)
        rows.append(r)
        cls[('each_flys_own', units, noise)] = c
        r, c = rung_rows(mean_table_ladder(units, noise), 'mean_table', units, noise)
        rows.append(r)
        cls[('mean_table', units, noise)] = c
        print(f'step 1 {units} noise={noise} {time.time() - t0:.0f} s', flush=True)
    df = pd.concat(rows, ignore_index=True)
    _write_csv(df, 'step1_rungs.csv')
    oi = []
    for which in ('each_flys_own', 'mean_table'):
        v = option_i_views(which)
        tt = E.terms([v['once'], v['by_boutons']], reference())
        for c in CLASS_TERMS + ('level',):
            oi.append(dict(key=_key('option_i', which, c), which=which, term=c, once=float(tt.iloc[0][c]),
                           by_boutons=float(tt.iloc[1][c]), kind='a description, no rung'))
    _write_csv(pd.DataFrame(oi), 'step1_option_i.csv')
    main = cls[('each_flys_own', 'noise', True)]
    rec = dict(part='step1', outcome=outcome_of(main), by_term={c: main[c] for c in CLASS_TERMS},
               outcome_dff=outcome_of(cls[('each_flys_own', 'dff', True)]), near_ties=near_ties(cls),
               f=letter_f(cls), j=letter_j(cls), host=_host(), time=_now(), lock_sha256=lock.get('sha256'),
               seconds=round(time.time() - t0, 1))
    _write('step1.json', rec)
    provenance('step1', lock, commits)
    return rec


def outcome_of(c: Mapping[str, dict]) -> str:
    n = sum(c[t]['readings'] == "the yardstick is the reading's" for t in CLASS_TERMS)
    return 'a' if n == len(CLASS_TERMS) else ('b' if n else 'c')


def near_ties(cls: Mapping[tuple, Mapping[str, dict]]) -> List[dict]:
    """Rule 5: a readings class that differs for the mean table, and a rise class that differs with rungs 1 and 2 on the
    28 alone (ruling A), per ladder with the added noise."""
    out = []
    for units in ('noise', 'dff'):
        a, b = cls[('each_flys_own', units, True)], cls[('mean_table', units, True)]
        for c in CLASS_TERMS:
            if a[c]['readings'] != b[c]['readings']:
                out.append(dict(kind='readings, the mean table', units=units, term=c, each_flys_own=a[c]['readings'],
                                other=b[c]['readings']))
            if a[c].get('rise_near_tie'):
                out.append(dict(kind='rise, the 28 alone', units=units, term=c, each_flys_own=a[c]['rise'],
                                other=a[c].get('rise_28')))
    return out


def letter_f(cls: Mapping[tuple, Mapping[str, dict]]) -> dict:
    a, b = cls[('each_flys_own', 'noise', True)], cls[('mean_table', 'noise', True)]
    return dict(applies=a['strength']['rise'] == "the reading's", rise_class=a['strength']['rise'],
                mean_table=b['strength']['rise'])


def letter_j(cls: Mapping[tuple, Mapping[str, dict]]) -> dict:
    a, b = cls[('each_flys_own', 'noise', True)], cls[('each_flys_own', 'dff', True)]
    by = {c: dict(noise=a[c]['readings'], dff=b[c]['readings'],
                  status='holds' if a[c]['readings'] == b[c]['readings'] else 'does not hold') for c in CLASS_TERMS}
    return dict(outcome_noise=outcome_of(a), outcome_dff=outcome_of(b), by_term=by,
                clauses={f'j_{c}': by[c]['status'] for c in CLASS_TERMS})


# ---------------------------------------------------------------------------
# step 2: the settings against the like-for-like yardstick

def part_step2() -> dict:
    """Step 2: megamat's 23 at this step against rung 4 of the mean table (the class of record), each fly's own, the
    yardstick as scored and the dF/F tables' rung 4 beside, with E155's class as scored (step2_settings.csv); (d), (e)
    and the near-ties (step2.json)."""
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    preds = dict(mean_table=mean_table_ladder('noise', True)[4], own=flies_ladders('noise', True)[1][4],
                 dff_mean_table=mean_table_ladder('dff', True)[4], dff_own=flies_ladders('dff', True)[1][4])
    ya = yardstick_as_scored()
    e155 = pd.read_csv(lock_files()['e155_step2'])
    e155 = e155[e155['step'] == STEP].set_index('name')
    failed = set(((s0.get('identities') or {}).get('e145_a1') or {}).get('failed') or [])
    rows = []
    for st in MEGAMAT_23:
        v = E.setting_views(STEP, st)
        if v is None:
            rows.append(dict(key=_key('setting', st), name=st, read=False))
            continue
        ps = {k: pair(v, p) for k, p in preds.items()}
        py = pair(v, ya)
        no_cls = st in NO_CLASS or _key('dup', st) in failed
        rec = dict(key=_key('setting', st), name=st, read=True, no_class=no_cls)
        for c in CLASS_TERMS:
            rec.update({f'value:{c}': ps['mean_table'][f'{c}:a'], f'yardstick:{c}': py[f'{c}:b'],
                        f'e155_cls:{c}': e155[f'fixed:{c}:cls'].get(st) if st in e155.index else None})
            for k, p in ps.items():
                cl = 'no class' if no_cls else p[f'{c}:cls']
                rec.update({f'{k}:{c}': p[f'{c}:b'], f'{k}:{c}:below': p[f'{c}:below'],
                            f'{k}:{c}:above': p[f'{c}:above'], f'{k}:{c}:ties': p[f'{c}:ties'], f'{k}:{c}:cls': cl,
                            f'{k}:{c}:wording': wording(cl, c)})
            rec[f'near_tie:{c}'] = bool(not no_cls and rec[f'mean_table:{c}:cls'] != rec[f'own:{c}:cls'])
        rows.append(rec)
    df = pd.DataFrame(rows)
    _write_csv(df, 'step2_settings.csv')
    nt = [dict(name=r['name'], term=c, mean_table=r[f'mean_table:{c}:cls'], own=r[f'own:{c}:cls'])
          for r in rows if r.get('read') for c in CLASS_TERMS if r.get(f'near_tie:{c}')]
    rec = dict(part='step2', d=letter_d(df), e=letter_e(df), near_ties=nt, identity_passed=s0.get('identity_passed'),
               host=_host(), time=_now(), lock_sha256=lock.get('sha256'))
    _write('step2.json', rec)
    provenance('step2', lock, commits)
    return rec


def _classed(df: pd.DataFrame) -> pd.DataFrame:
    x = df[df['read'].astype(bool)]
    if 'no_class' in x:
        x = x[~x['no_class'].astype(bool)]
    return x[~x['name'].isin(list(NO_CLASS))]


def letter_d(df: pd.DataFrame) -> dict:
    x = _classed(df)
    hit = sorted(x.loc[x['mean_table:pattern:cls'].isin(['nearer than no step', 'level with no step']), 'name'])
    return dict(applies=bool(hit), settings=hit, of=int(len(x)),
                note="A1 is among them twice, as E136's A1 and as E145_A1 (its duplicate)")


def _clause(names: Sequence[str], x: pd.DataFrame, col: str) -> Tuple[str, dict]:
    cls = {}
    for n in names:
        if n not in x.index or not bool(x.loc[n, 'read']) or bool(x.loc[n].get('no_class', False)):
            cls[n] = 'no class'
        else:
            cls[n] = x.loc[n, col]
    other = [n for n, c in cls.items() if c in ('level with no step', 'further than no step')]
    unread = [n for n, c in cls.items() if c not in ('nearer than no step', 'level with no step',
                                                     'further than no step')]
    status = 'does not hold' if other else ('not read' if unread else 'holds')
    return status, cls


def letter_e(df: pd.DataFrame) -> dict:
    """(e) per clause against rung 4 of the mean table (ruling E): A1 and the seven all nearer; the family nearer (its
    class as scored beside); E145's F, W and X and S beside."""
    x = df.set_index('name')
    col = 'mean_table:strength:cls'
    s1, c1 = _clause(E_EIGHT, x, col)
    s2, c2 = _clause((FAMILY,), x, col)
    bes = {n: (x.loc[n, col] if n in x.index and bool(x.loc[n, 'read']) else 'not read') for n in E_BESIDE}
    s_vals = {n: (float(x.loc[n, 'value:strength']) if n in x.index and bool(x.loc[n, 'read']) else None)
              for n in AT_1000 if n in NO_CLASS}
    fam_scored = x.loc[FAMILY, 'e155_cls:strength'] if FAMILY in x.index and 'e155_cls:strength' in x else None
    return dict(clauses={'e_settings': s1, 'e_family': s2}, settings=c1, family=dict(cls=c2[FAMILY],
                as_scored=fam_scored), beside=bes, no_class_beside=s_vals)


# ---------------------------------------------------------------------------
# the score

def part_score() -> dict:
    lock = require_lock()
    s0 = require_step0()
    commits = H.code_commits()
    s1 = json.loads((results_dir() / 'step1.json').read_text())
    s2 = json.loads((results_dir() / 'step2.json').read_text())
    waits, v = {}, None
    if not (H.HERE / STEPS35_MODULE).exists():
        waits['steps35'] = f'{STEPS35_MODULE} is not in this checkout yet'
    else:
        try:
            import importlib
            v = getattr(importlib.import_module(STEPS35_MODULE[:-3].replace('/', '.')), 'score_steps_3_5')(lock)
            for k, w in (v.get('waits') or {}).items():
                waits[k] = w
        except Exception as e:          # viki's part; recorded, this module's letters stand
            waits['steps35'] = f'{type(e).__name__}: {e}'
    vl = [str(x) for x in ((v or {}).get('outcomes') or [])]
    k = (not s0.get('identity_passed', True)) or bool((v or {}).get('guards_failed'))
    clauses = dict(s2['e']['clauses'])
    clauses.update(s1['j']['clauses'])
    clauses.update({c: st for c, st in ((v or {}).get('clauses') or {}).items()})
    letters = [s1['outcome']]
    if s2['d']['applies']:
        letters.append('d')
    letters += [c for c in ('e_settings', 'e_family') if clauses.get(c) == 'holds']
    if s1['f']['applies']:
        letters.append('f')
    letters += [x for x in vl if x[:1] in 'ghi']
    letters += [c for c in ('j_pattern', 'j_strength') if clauses.get(c) == 'holds']
    if k:
        letters.append('k')
    rec = dict(outcomes=letters, clauses=clauses, step1=s1, step2=s2, steps35=v, waits=waits,
               outcome_text={x: OUTCOMES[x[:1]] for x in letters}, prediction=lock.get('prediction'), time=_now(),
               host=_host(), lock_sha256=lock.get('sha256'))
    _write('classes.json', rec)
    provenance('score', lock, commits)
    return dict(outcomes=letters, clauses=clauses, waits=waits)


PARTS_CLI: Tuple[str, ...] = ('lock', 'step0', 'step1', 'step2', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

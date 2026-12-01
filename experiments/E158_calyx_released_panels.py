#!/usr/bin/env python3
"""E158, the calyx read on a grid and fitted with validation2's baseline flies and the APL16 recordings in its loss
(experiment_priorities.md, E158; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 22:28;
moved by hal on Tom's word of 2026-11-30 about 11:27, with the four decisions ruled for now in notes/rulings_2026-11-30.md
(a Fable subagent, claude-fable-5-2, spawned from hal 2026-11-30 11:31); disco's parts claimed 2026-11-30 11:50: the
lock, the stub, steps 0, 1 and 4, the score and the write-up; viki's: experiments/E158_calyx_grid_reads.py, steps 2, 3
and 5, the grid's runner; experiments/E158_calyx_search.py, step 6, waits). Steps 0 to 5 are reads at fixed scales;
nothing is fitted and no gate is adopted. The gate of record is strength by odor alone, strength with the pattern of
sharing beside as a description (ruling 1); a stage's reading is the averaged ORN input as scored, the population of
model flies beside for a chosen cell (ruling 2); the boutons keep their equal weight, every loss also given without them
(ruling 4).

The interface for viki's runner and for step 4 (every name below is in this module):
- The grid as data: CELLS, the 24 cells in the lock's order (`Cell`: name, this module's ASCII label, the runner owning its read ids; pn_inhadd, kckc and aplpn factors of the
  family's, the saved setting it is or None, the read part 1 / 2 / 3 of a new cell, its place in the run order);
  NEW_CELLS (16, in the run order: the six at 314, then the seven at 31.4, then the three at 1000, each part from the
  highest dose down), SAVED_CELLS (8, with the saved setting each is); `cell(name)`; `cell_z(cell)` (its coordinates in
  E136's A1, log factors of each wiring's own scales, as E139's `point_z` and E141's `arm_z`: aplpn, kckc,
  inhadd = ln(pn_inhadd / olfsysm's default), inhsc = 0, pn_inhsc following by E77's `inhsc_for`); `cell_pn_kws(cell)`.
- The reads' ids, layout and claims are viki's runner's (experiments/E158_calyx_grid_reads.py): `runner_run` and
  `cell_held` resolve to its `run_location` and `read_held`. INPUTS: megamat, validation2, mixtures, apl16.
- The reader: `cell_runs(cell, input, wirings)` (a saved cell's runs from its own experiment, E152's `_setting_runs`; a
  new cell's through `runner_run`), `read_cell(name, runs_of)` (every reading by all the flies and each half by its own
  reading, through E148's, E151's and E150's paths, into results/.../views/), `table(reading)`, `row_errors`,
  `gate_values` (E154's split: strength, the pattern of sharing).
- The readings by E152's names: READINGS (megamat's four stages, the six 'validation2/k', 'apl16/on', 'apl16/off'),
  TEST_READINGS (sets i and j, the control mixtures), BESIDE_READINGS (the kiwi mixtures); `halves(reading)`.
- The losses: GATES ('strength', 'strength_pattern'), `megamat_term(errors, without_boutons=False)`, `apl16_term`,
  `loss_terms`, `loss(errors, form)` with the forms beside; `errors_by_reading`, `side_losses`, `choose`,
  `control_choice`, `determined`, `classify_choice`.
- Rule 2: `consistency(by_split_a, by_split_b)`; the joint splits wait on ruling N4.
- The readings the entry leaves open: RULINGS N1 to N12 (placeholders that refuse until ruled), `ruled(key)`.
- `wording(cls)`, `results_dir()`, `local_dir()`, `require_lock()`.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E158_calyx_released_panels --part lock    # then commit experiments/E158_lock.json
    ./venv/bin/python -u -m experiments.E158_calyx_released_panels --part step0
    ./venv/bin/python -u -m experiments.E158_calyx_released_panels --part step1
    ./venv/bin/python -u -m experiments.E158_calyx_released_panels --part views   # the cells whose reads are in
    ./venv/bin/python -u -m experiments.E158_calyx_released_panels --part step4   # once all 24 cells are in
    ./venv/bin/python -u -m experiments.E158_calyx_released_panels --part score
"""
from __future__ import annotations

import argparse
import json
import socket
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E158_calyx_released_panels'
SCRIPT = 'experiments/E158_calyx_released_panels.py'
RUNNER = 'experiments/E158_calyx_grid_reads.py'
SEARCH = 'experiments/E158_calyx_search.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E158_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 22:28'
RULINGS_NOTE = 'notes/rulings_2026-11-30.md'
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
_C: Dict[object, object] = {}

# ---------------------------------------------------------------------------
# the grid

PN_INHADD_DEFAULT = 31.4088          # olfsysm's default, the family's (E3's PN_INHADD_DEFAULT)
RISE = 3.24                          # E141's RISE: the doses x RISE**0.5, x RISE, x RISE**1.5
INHADD_LEVELS: Tuple[float, ...] = (PN_INHADD_DEFAULT, 314.0, 1000.0)
KCKC_LEVELS: Tuple[float, ...] = (1.0, RISE ** 0.5, RISE, RISE ** 1.5)
APLPN_LEVELS: Tuple[float, ...] = (1.0, 0.155)


def _tag(x: float) -> str:
    return (f'{x:.4g}' if abs(x - PN_INHADD_DEFAULT) > 1e-9 else '31.4').replace('.', 'p')


def cell_name(pn_inhadd: float, kckc: float, aplpn: float) -> str:
    """'a<additive term>_k<KC-KC factor>_b<APL->bouton factor>', e.g. 'a314_k1p8_b0p155' (ASCII)."""
    return f'a{_tag(pn_inhadd)}_k{_tag(round(kckc, 4))}_b{_tag(aplpn)}'


@dataclass(frozen=True)
class Cell:
    """One cell of the grid.

    Attributes:
        name: `cell_name`.
        pn_inhadd: the antennal lobe's additive term (pn_inhsc follows by E77's `inhsc_for`).
        kckc: the inhibition among KCs, a multiple of the family's (each wiring's own scale).
        aplpn: APL->bouton, a multiple of the family's.
        saved: the saved setting the cell is (E143's name), or None for a new cell.
        part: the read part of a new cell (1: at 314, 2: at 31.4, 3: at 1000), 0 for a saved cell.
        order: the cell's place in the run order (saved cells after the new, in the lock's order).
    """
    name: str
    pn_inhadd: float
    kckc: float
    aplpn: float
    saved: Optional[str]
    part: int
    order: int


# the eight saved cells: (pn_inhadd, kckc, aplpn) -> E143's setting name
SAVED: Dict[Tuple[float, float, float], str] = {
    (PN_INHADD_DEFAULT, 1.0, 1.0): 'family',
    (314.0, 1.0, 1.0): 'E139:F_inhadd314',
    (1000.0, 1.0, 1.0): 'E139:F_inhadd1000',
    (314.0, 1.0, 0.155): 'E139:B_inhadd314',
    (1000.0, 1.0, 0.155): 'E139:B_inhadd1000',
    (1000.0, RISE, 1.0): 'E139:K_inhadd1000',
    (1000.0, RISE ** 0.5, 0.155): 'E141:D1.8_inhadd1000',
    (1000.0, RISE ** 1.5, 0.155): 'E141:D5.8_inhadd1000',
}
# the new cells' read parts, in the run order of the parts
PART_OF_INHADD: Dict[float, int] = {314.0: 1, PN_INHADD_DEFAULT: 2, 1000.0: 3}
# within a dose the APL->bouton levels in this order (a reading the lock fixes; see the readings sent to disco)
APLPN_RUN_ORDER: Tuple[float, ...] = (1.0, 0.155)


def _key3(a: float, k: float, b: float) -> Tuple[float, float, float]:
    for (sa, sk, sb) in SAVED:
        if abs(sa - a) < 1e-9 and abs(sk - k) < 1e-9 and abs(sb - b) < 1e-9:
            return (sa, sk, sb)
    return (a, k, b)


def _build_cells() -> Tuple[Cell, ...]:
    new, saved = [], []
    for a in sorted(INHADD_LEVELS, key=lambda x: PART_OF_INHADD[x]):
        for k in sorted(KCKC_LEVELS, reverse=True):
            for b in APLPN_RUN_ORDER:
                s = SAVED.get(_key3(a, k, b))
                (saved if s else new).append((a, k, b, s))
    out = []
    for i, (a, k, b, s) in enumerate(new + saved):
        out.append(Cell(cell_name(a, k, b), float(a), float(k), float(b), s, 0 if s else PART_OF_INHADD[a], i))
    return tuple(out)


CELLS: Tuple[Cell, ...] = _build_cells()
NEW_CELLS: Tuple[Cell, ...] = tuple(c for c in CELLS if c.saved is None)
SAVED_CELLS: Tuple[Cell, ...] = tuple(c for c in CELLS if c.saved is not None)
A1_BESIDE = 'E136:A1'                # read beside its cell, with its own additive term (1017) and gain on pn_inhsc


def cell(name: str) -> Cell:
    for c in CELLS:
        if c.name == name:
            return c
    raise KeyError(name)


def cell_z(c: Cell) -> Dict[str, float]:
    """The cell's coordinates in E136's A1 (log factors of each wiring's own scales), as E139's `point_z` and E141's
    `arm_z`: aplpn, kckc, inhadd = ln(pn_inhadd / olfsysm's default), inhsc = 0 (pn_inhsc follows by E77's
    `inhsc_for`)."""
    return dict(aplpn=float(np.log(c.aplpn)), kckc=float(np.log(c.kckc)),
                inhadd=float(np.log(c.pn_inhadd / PN_INHADD_DEFAULT)), inhsc=0.0)


def cell_pn_kws(c: Cell) -> Dict[str, float]:
    """pn_inhadd and pn_inhsc of a cell (pn_inhsc by E77's `inhsc_for`)."""
    from experiments.E77_input_screen import inhsc_for
    return dict(pn_inhadd=float(c.pn_inhadd), pn_inhsc=float(inhsc_for(c.pn_inhadd)))


# ---------------------------------------------------------------------------
# folders (the reads' layout, ids and claims are viki's runner's, experiments/E158_calyx_grid_reads.py)

INPUTS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
DIRS: Dict[str, Path] = {}


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def results_dir() -> Path:
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """The model-output archive's folder of this experiment, <shared>/data/model_outputs/E158_calyx_released_panels/
    (not created), where viki's runner writes the grid's runs' twins."""
    return Path(DIRS['archive']) if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


# ---------------------------------------------------------------------------
# what step 4 asks of viki's runner

def _runner():
    import importlib
    return importlib.import_module(RUNNER[:-3].replace('/', '.'))


def runner_run(c: Cell, inp: str, wiring: str) -> Optional[Tuple[str, List[Path]]]:
    """Where a new cell's read is (the one thing step 4 asks of viki's runner, its `run_location`): (tag, folders) such
    that kcq's `stage_readings.load_step3_run(tag, dirs=folders)` loads it (E134's step-3 layout, every stage saved), or
    None where the read is not saved."""
    return _runner().run_location(c, inp, wiring)


def cell_held(c: Cell, inp: str, wiring: str) -> Optional[bool]:
    """Whether a new cell's read held both response rates: the runner's `read_held` (E150's `is_held` of the read's
    last row), its grid's reads table read once and cached; None where not read."""
    G = _runner()
    if ('held_table',) not in _C:
        _C[('held_table',)] = G.reads_table(G.GRID)
    tab = _C[('held_table',)]
    r = tab[tab.tag.astype(str) == G.grid_tag(c, inp, wiring)]
    if r.empty:
        return None
    return G.is_held(r.iloc[-1].to_dict())


# ---------------------------------------------------------------------------
# the readings (E152's names), their flies and halves

READINGS: Tuple[str, ...] = ('megamat/pn_dendrite', 'megamat/pn_bouton', 'megamat/kc_claw', 'megamat/kc_soma',
                             'validation2/k', 'apl16/on', 'apl16/off')
MEGAMAT_READINGS: Tuple[str, ...] = READINGS[:4]
RELEASED_READINGS: Tuple[str, ...] = ('validation2/k', 'apl16/on', 'apl16/off')
TEST_READINGS: Tuple[str, ...] = ('validation2/i', 'validation2/j', 'cmix')
BESIDE_READINGS: Tuple[str, ...] = ('kmix',)
ALL_READINGS: Tuple[str, ...] = READINGS + TEST_READINGS + BESIDE_READINGS
INPUT_OF: Dict[str, str] = {**{r: 'megamat' for r in MEGAMAT_READINGS}, 'validation2/k': 'validation2',
                            'validation2/i': 'validation2', 'validation2/j': 'validation2', 'apl16/on': 'apl16',
                            'apl16/off': 'apl16', 'cmix': 'mixtures', 'kmix': 'mixtures'}
READINGS_OF_INPUT: Dict[str, Tuple[str, ...]] = {inp: tuple(r for r in ALL_READINGS if INPUT_OF[r] == inp)
                                                 for inp in INPUTS}
HALF_ALL = 'all'
PEA = 'PEA'


def _p():
    from experiments import E152_odor_sampling as P
    return P


def reading_flies(reading: str) -> Tuple[str, ...]:
    return _p().reading_flies(reading)


def reading_odors(reading: str) -> Tuple[str, ...]:
    return _p().reading_odors(reading)


def sub_name(idx: Sequence[int]) -> str:
    return _p().sub_name(idx)


def halves(reading: str) -> Dict[str, Tuple[int, ...]]:
    """A released or megamat reading's two halves, {'a': indices, 'b': indices} into `reading_flies`: megamat E136's
    split (E148's `e136_halves`); the APL16 somata E134's halves (the first of E134's `paired_splits`: the control
    flies' half A with the TNT flies' half A); the six by Remy's two recording groups (ruling N1)."""
    key = ('halves', reading)
    if key in _C:
        return _C[key]
    if reading in MEGAMAT_READINGS:
        from experiments import E148_megamat_other_views as E148
        out = dict(E148.e136_halves(reading.split('/')[1]))
    elif reading in ('apl16/on', 'apl16/off'):
        from experiments import E134_archive_score as AS
        n = {c: len(reading_flies(f'apl16/{c}')) for c in AS.CONDITIONS}
        sp = AS.paired_splits(n, 1, AS.SEED)[0][reading.split('/')[1]]
        out = {'a': tuple(int(i) for i in sp[0]), 'b': tuple(int(i) for i in sp[1])}
    elif reading == 'validation2/k':
        out = six_halves()
    else:
        raise KeyError(f'{reading}: no halves')
    _C[key] = out
    return out


def six_halves() -> Dict[str, Tuple[int, ...]]:
    """The six's halves by Remy's two recording groups (E151's `group_indices`, data_prep's `v2_groups`), which group
    is half a by ruling N1."""
    from experiments import E151_validation2_other_flies as E151
    g = {k: E151.group_indices('k', k) for k in ('tsub03', 'other')}
    r = ruled('N1')
    if r == 'first_fly':
        a = 'tsub03' if 0 in g['tsub03'] else 'other'
    elif r in ('tsub03', 'other'):
        a = r
    else:
        raise ValueError(f'N1 {r!r}')
    return {'a': g[a], 'b': g['other' if a == 'tsub03' else 'tsub03']}


N_JOINT = 200                       # E143's joint splits (rule 2, ruling N4)
APL16_READINGS: Tuple[str, ...] = ('apl16/on', 'apl16/off')


def apl16_paired_splits(n: int = N_JOINT) -> List[Dict[str, Tuple[Tuple[int, ...], Tuple[int, ...]]]]:
    """E134's paired splits of the APL16 recordings (`paired_splits` at its seed): split j holds the control flies' and
    the TNT flies' j-th partitions, half A with half A; split 0 is the choice's halves."""
    key = ('apl16_splits', n)
    if key not in _C:
        from experiments import E134_archive_score as AS
        nf = {c: len(reading_flies(f'apl16/{c}')) for c in AS.CONDITIONS}
        _C[key] = [{f'apl16/{c}': (tuple(int(i) for i in sp[c][0]), tuple(int(i) for i in sp[c][1])) for c in sp}
                   for sp in AS.paired_splits(nf, n, AS.SEED)]
    return _C[key]


def apl16_half(j: int, h: str) -> str:
    """The row name of the APL16 somata read by half 'a' / 'b' of E134's paired split j (its control and TNT halves read
    together, so that APL off's reading is the pair's)."""
    return f'p{int(j)}{h}'


def half_name(reading: str, h: str) -> str:
    """'all', or the row name of the choice's half 'a' / 'b' of a reading (a sub name; at the APL16 somata the paired
    split 0's)."""
    if h in (None, HALF_ALL):
        return HALF_ALL
    if reading in APL16_READINGS:
        return apl16_half(0, h)
    return sub_name(halves(reading)[h])


# ---------------------------------------------------------------------------
# reading a cell's runs (step 4's reader; the saved cells through the same path in step 0)

def _views_dir() -> Path:
    d = Path(DIRS['views']) if 'views' in DIRS else results_dir() / 'views'
    d.mkdir(parents=True, exist_ok=True)
    return d


def views_path(reading: str, name: str) -> Path:
    return _views_dir() / f"{reading.replace('/', '_')}__{name.replace(':', '__')}.parquet"


def _flat(views: Mapping[str, pd.Series], parts: Sequence[str]) -> Dict[str, float]:
    return {f'{q}:{e}': float(v) for q in parts if q in views for e, v in views[q].items()}


def read_megamat(name: str, runs: Mapping[str, object]) -> Dict[str, List[dict]]:
    """A cell's megamat runs at the four stages (E148's `read_views`): all the flies and E136's two halves, each by its
    own reading, as wide rows (name, wiring, half, '<part>:<entry>' ...)."""
    from experiments import E148_megamat_other_views as E148
    rd = {}
    for r in MEGAMAT_READINGS:
        st = r.split('/')[1]
        n = len(reading_flies(r))
        rd[st] = {'all': tuple(range(n)), **{sub_name(v): tuple(v) for v in halves(r).values()}}
    long = E148.read_views(runs, name, readings=rd)
    out = {}
    for r in MEGAMAT_READINGS:
        x = long[long['stage'] == r.split('/')[1]]
        x = x.assign(col=x['part'].astype(str) + ':' + x['entry'].astype(str))
        w = x.pivot_table(index=['name', 'wiring', 'reading'], columns='col', values='value', aggfunc='first',
                          observed=True).reset_index().rename(columns={'reading': 'half'})
        out[r] = w.to_dict('records')
    return out


def read_validation2(name: str, runs: Mapping[str, object]) -> Dict[str, List[dict]]:
    """A cell's validation2 runs (E151's readers, as E152's part A reads them): the six as scored (E134's reading) and by
    each half's own reading; sets i and j each by its own reading."""
    from experiments import E151_validation2_other_flies as E151
    out = {r: [] for r in READINGS_OF_INPUT['validation2']}
    k = E151.set_flies('k')
    plan = [(None, 'validation2/k', HALF_ALL)]
    plan += [(tuple(k[i] for i in h), 'validation2/k', sub_name(h)) for h in six_rule2_halves()]
    plan += [(E151.set_flies(s), f'validation2/{s}', HALF_ALL) for s in ('i', 'j')]
    for w, run in runs.items():
        for names, reading, half in plan:
            pop = E151.read_population(run, w, E151._fly_cache(names))
            ref = E151.set_reference(reading.split('/')[1])
            v = E151.score_population(pop, ref)[0]
            out[reading].append(dict(name=name, wiring=w, half=half, **_flat(v, list(ref.parts))))
    return out


def six_rule2_halves() -> List[Tuple[int, ...]]:
    """The six's halves read by their own reading: every half of the six's ten splits (E151's `set_halves('k')`, 20),
    which hold the two recording groups."""
    from experiments import E151_validation2_other_flies as E151
    hs = [tuple(sorted(int(i) for i in h)) for h in E151.set_halves('k')]
    for h in halves('validation2/k').values():
        if tuple(sorted(h)) not in hs:
            hs.append(tuple(sorted(h)))
    return hs


def _held_caches(inp: str) -> List[Tuple[str, object]]:
    """The reads of a held-out input: [(row half name, FlyCache)]: all the flies (E150's populations), and for the
    APL16 somata each half of E134's 200 paired splits, the control flies' and the TNT flies' half read together."""
    from experiments import E150_heldout_panels_calyx as E150
    from kcq import stage_readings as R
    key = ('caches', inp)
    if key in _C:
        return _C[key]
    rs = READINGS_OF_INPUT[inp]
    keys = {r: _p().READINGS[r].key for r in rs}
    out = []
    plan = [(HALF_ALL, None)]
    if inp == 'apl16':
        plan += [(apl16_half(j, h), (j, hi)) for j in range(N_JOINT) for hi, h in enumerate(('a', 'b'))]
    sp = apl16_paired_splits() if inp == 'apl16' else None
    for name, jh in plan:
        fixed = {}
        for r, k in keys.items():
            st, pan, cond = k.split('/')
            if jh is None:
                fixed[(st, pan, cond)] = E150.panel_population(k)
            else:
                fl = reading_flies(r)
                fixed[(st, pan, cond)] = _p()._subset_pop(k, tuple(fl[i] for i in sp[jh[0]][r][jh[1]]))
            for c in R.CONDITIONS:
                fixed.setdefault((st, pan, c), None)
        out.append((name, R.FlyCache(fixed=fixed, fallback=False)))
    _C[key] = out
    return out


def read_heldout(name: str, inp: str, runs: Mapping[str, object]) -> Dict[str, List[dict]]:
    """A cell's APL16 or mixture runs (E150's and E152's readers): every reading by all the flies, and the APL16 somata by
    each of E134's halves."""
    from experiments import E136_stage_population_fit as F
    from experiments import E151_validation2_other_flies as E151
    from kcq import population_fit as PF
    from kcq import stage_readings as R
    out = {r: [] for r in READINGS_OF_INPUT[inp]}
    for w, run in runs.items():
        for h, cache in _held_caches(inp):
            rd = R.read_run(run, stages=['kc_soma'], lock=E151._e134_lock(), flies=cache, seed_index=F.seed_index(w))
            for r in READINGS_OF_INPUT[inp]:
                st, pan, cond = _p().READINGS[r].key.split('/')
                pop = rd.populations.get((st, pan, cond))
                if pop is None:
                    continue
                ref = _p().heldout_reference(r, list(pop.values.columns))
                v = PF.reference_views(pop, ref)
                out[r].append(dict(name=name, wiring=w, half=h, **_flat(v, list(ref.parts))))
    return out


def read_rows(name: str, inp: str, runs: Mapping[str, object]) -> Dict[str, List[dict]]:
    if inp == 'megamat':
        return read_megamat(name, runs)
    if inp == 'validation2':
        return read_validation2(name, runs)
    return read_heldout(name, inp, runs)


def saved_runs(setting: str, inp: str, wirings: Sequence[str] = WIRINGS) -> Dict[str, object]:
    """A saved setting's runs on an input (E152's `_setting_runs`: E151's / E143's loaders)."""
    return _p()._setting_runs(setting, inp, wirings)


def cell_runs(c: Cell, inp: str, wirings: Sequence[str] = WIRINGS) -> Dict[str, object]:
    """A cell's runs on an input per wiring: a saved cell's from its own experiment (`saved_runs`), a new cell's through
    `runner_run`; a wiring not saved is left out."""
    from kcq import stage_readings as R
    if c.saved is not None:
        return saved_runs(c.saved, inp, wirings)
    out = {}
    for w in wirings:
        loc = runner_run(c, inp, w)
        if loc is not None:
            out[w] = R.load_step3_run(loc[0], dirs=loc[1])
    return out


def read_cell(name: str, runs_of: Mapping[str, Mapping[str, object]], write: bool = True) -> Dict[str, pd.DataFrame]:
    """A cell's (or A1's) rows at every reading from its runs per input; written to views/<reading>__<name>.parquet."""
    import os
    out = {}
    for inp, runs in runs_of.items():
        if not runs:
            continue
        for r, rows in read_rows(name, inp, runs).items():
            df = pd.DataFrame(rows)
            out[r] = df
            if write:
                p = views_path(r, name)
                tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
                df.to_parquet(tmp, index=False)
                os.replace(tmp, p)
    return out


# ---------------------------------------------------------------------------
# the tables and the errors

def table(reading: str, names: Optional[Sequence[str]] = None):
    """A reading's table (E152's Table): the flies' parts E152's, the model's rows (name, wiring, half) from this
    experiment's views of the cells (and A1) of `names` (default all read)."""
    P = _p()
    key = ('table', reading, None if names is None else tuple(names))
    if key in _C:
        return _C[key]
    base = P.table_of(reading)
    fparts = fly_parts_full(reading)
    files = sorted(_views_dir().glob(f"{reading.replace('/', '_')}__*.parquet"))
    dfs = [pd.read_parquet(f) for f in files]
    if names is not None:
        dfs = [d for d in dfs if len(d) and str(d['name'].iloc[0]) in set(names)]
    if not dfs:
        raise RuntimeError(f'{reading}: no cell read yet')
    md = pd.concat(dfs, ignore_index=True)
    mp = P._split_wide(md, ['name', 'wiring', 'half'])
    for q in list(mp):
        if q in fparts:
            mp[q] = mp[q].reindex(columns=fparts[q].columns)
        else:
            del mp[q]
    t = P.Table(fly_parts=fparts, model_parts=mp, rows=next(iter(mp.values())).index, flies=base.flies,
                odors=base.odors)
    _C[key] = t
    return t


def fly_parts_full(reading: str) -> Dict[str, pd.DataFrame]:
    """The flies' parts of a reading: megamat's from E148's flies' file with every part (the PN dendrites' matrix view
    kept, for E136's guard; the other parts E152's exactly), the held-out readings E152's."""
    P = _p()
    key = ('fparts', reading)
    if key in _C:
        return _C[key]
    base = P.table_of(reading)
    if reading not in MEGAMAT_READINGS:
        _C[key] = dict(base.fly_parts)
        return _C[key]
    st = reading.split('/')[1]
    d = H.shared_dir() / 'results' / 'E148_megamat_other_views' / 'views'
    f = pd.read_parquet(d / f'flies__{st}_megamat_on.parquet')
    f = f.assign(col=f['part'].astype(str) + ':' + f['entry'].astype(str))
    fw = f.pivot_table(index='fly', columns='col', values='value', aggfunc='first', observed=True)
    order = list(dict.fromkeys(f['fly'].astype(str)))
    fp = P._split_wide(fw.reindex(order).reset_index(), ['fly'])
    out = {q: (base.fly_parts[q] if q in base.fly_parts else df) for q, df in fp.items()}
    _C[key] = out
    return out


def half_weights(reading: str, half: str) -> Optional[np.ndarray]:
    """The flies' weights of a half ('a' / 'b' the choice's; or explicit indices; 1 / its size on its flies), None for
    all the flies."""
    if half in (None, HALF_ALL):
        return None
    idx = halves(reading)[half] if isinstance(half, str) else tuple(half)
    w = np.zeros(len(reading_flies(reading)))
    w[list(idx)] = 1.0 / len(idx)
    return w


def permute_parts(fly_parts: Mapping[str, pd.DataFrame], perm: Mapping[str, str]) -> Dict[str, pd.DataFrame]:
    """The flies' parts with their odor labels permuted (`perm`: an odor -> the label it takes, E136's): strength parts
    by odor, sharing parts by pair (each pair's two labels mapped, either order), breadth unchanged; columns kept."""
    from kcq import population_fit as PF
    out = {}
    for q, df in fly_parts.items():
        if q.startswith('strength/'):
            out[q] = df.rename(columns=dict(perm))[list(df.columns)]
        elif q.startswith('sharing/'):
            cols = list(df.columns)
            have = set(cols)
            ren = {}
            for c in cols:
                a, b = c.split(PF.PAIR_SEP)
                pa, pb = perm.get(a, a), perm.get(b, b)
                n1, n2 = f'{pa}{PF.PAIR_SEP}{pb}', f'{pb}{PF.PAIR_SEP}{pa}'
                ren[c] = n1 if n1 in have else n2
            out[q] = df.rename(columns=ren)[cols]
        else:
            out[q] = df
    return out


def permutations_of(reading: str) -> List[Dict[str, str]]:
    """E136's 20 permutations of a reading's odors (`permutations` at its seed)."""
    from experiments import E136_stage_population_fit as F
    key = ('perms', reading)
    if key not in _C:
        _C[key] = F.permutations(list(reading_odors(reading)), F.N_PERMS, F.PERM_SEED)
    return _C[key]


def row_errors(reading: str, half: str = HALF_ALL, mode: Optional[str] = None, perm: Optional[int] = None,
               names: Optional[Sequence[str]] = None, common: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """Every row's errors at a reading (E154's `part_split`: strength, sharing, breadth, 'level' and 'pattern'), indexed
    (name, wiring), against all the flies or half 'a' / 'b' (`mode` 'own': the half's own reading of the model, its mean
    in all the flies' units; 'once': the model read once against the half's mean; ruling N11), the flies' odor labels
    permuted by E136's permutation `perm`, or with `common` the wirings' mean views (one row per name, wiring
    'common'; ruling N12)."""
    from experiments import E154_sharing_level_pattern as S
    mode = ruled('N11') if mode is None else mode
    key = ('err', reading, half, mode, perm, None if names is None else tuple(names),
           None if common is None else tuple(common))
    if key in _C:
        return _C[key]
    t = table(reading)
    if isinstance(half, tuple) and half and half[0] == 'rows':
        sel_half = HALF_ALL if mode == 'once' else str(half[1])
        w = half_weights(reading, tuple(half[2]))
    else:
        sel_half = HALF_ALL if (half in (None, HALF_ALL) or mode == 'once') else half_name(reading, half)
        w = half_weights(reading, half)
    sel = t.rows.get_level_values('half') == sel_half
    if names is not None:
        sel &= t.rows.get_level_values('name').isin(list(names))
    mp = {q: df[sel] for q, df in t.model_parts.items()}
    mp = {q: df.set_axis(df.index.droplevel('half'), axis=0) for q, df in mp.items()}
    if common is not None:
        mp = {q: (df[df.index.get_level_values('wiring').isin(list(common))].groupby(level='name', sort=False).mean()
                  .assign(wiring='common').set_index('wiring', append=True)) for q, df in mp.items()}
    fp = t.fly_parts if perm is None else permute_parts(t.fly_parts, permutations_of(reading)[int(perm)])
    out = S.part_split(fp, mp, list(t.odors), w, True)
    _C[key] = out
    return out


def all_view_values(reading: str, half: str = HALF_ALL, common: Optional[Sequence[str]] = None) -> pd.Series:
    """E136's guard's error per row (name, wiring): the root mean square over every view (strength, sharing, breadth;
    the PN dendrites' matrix view too, E136's 'error_with_matrix'), the half by its own reading."""
    P = _p()
    key = ('allv', reading, half, None if common is None else tuple(common))
    if key in _C:
        return _C[key]
    t = table(reading)
    sel_half = half_name(reading, half) if half not in (None, HALF_ALL) else HALF_ALL
    sel = t.rows.get_level_values('half') == sel_half
    mp = {q: df[sel] for q, df in t.model_parts.items()}
    mp = {q: df.set_axis(df.index.droplevel('half'), axis=0) for q, df in mp.items()}
    if common is not None:
        mp = {q: (df[df.index.get_level_values('wiring').isin(list(common))].groupby(level='name', sort=False).mean()
                  .assign(wiring='common').set_index('wiring', append=True)) for q, df in mp.items()}
    views = ('strength', 'sharing', 'breadth') + (('matrix',) if reading == 'megamat/pn_dendrite' else ())
    pv = P.part_view(t.fly_parts, mp, list(t.odors), views=views, mode='own', fly_weights=half_weights(reading, half),
                     whole=True)
    cols = [v for v in views if v in pv.errors.columns]
    out = pd.Series(np.sqrt(np.mean([pv.errors[v].to_numpy(dtype=float) ** 2 for v in cols], axis=0)),
                    index=pv.errors.index, name='all')
    _C[key] = out
    return out


def gate_values(reading: str, gate: str, half: str = HALF_ALL, mode: Optional[str] = None,
                perm: Optional[int] = None, common: Optional[Sequence[str]] = None,
                names: Optional[Sequence[str]] = None) -> pd.Series:
    """A reading's error under a gate per row (name, wiring), E154's `gate_error`; gate 'all' E136's guard's error
    (`all_view_values`)."""
    from experiments import E154_sharing_level_pattern as S
    if gate == 'all':
        v = all_view_values(reading, half, common)
        return v if names is None else v[v.index.get_level_values('name').isin(list(names))]
    return S.gate_error(row_errors(reading, half, mode, perm, names, common), gate)


def reading_error(views: Mapping[str, pd.Series], ref, gate: str) -> float:
    """One view set's error under a gate against a reference (E155's terms: 'strength', and the root mean square of
    strength and the pattern of sharing for 'strength_pattern')."""
    from experiments import E155_no_step_by_term as E
    t = E.terms([views], ref).iloc[0]
    if gate == 'strength':
        return float(t['strength'])
    if gate == 'strength_pattern':
        return float(np.sqrt((t['strength'] ** 2 + t['pattern'] ** 2) / 2.0))
    raise ValueError(f'{gate=}')


def errors_by_reading(gate: str, half_of: Mapping[str, str], wirings: Sequence[str], how: Optional[str] = None,
                      mode: Optional[str] = None, perm: Optional[int] = None,
                      readings: Sequence[str] = READINGS) -> Dict[str, pd.Series]:
    """Per reading, each name's error under a gate against the half `half_of[reading]` on `wirings`: the error of the
    wirings' mean views ('common') or the mean over the wirings of each wiring's error ('mean'; ruling N12); a name
    lacking a wiring is NaN."""
    how = ruled('N12') if how is None else how
    out = {}
    for r in readings:
        h = half_of.get(r, HALF_ALL)
        if how == 'common':
            v = gate_values(r, gate, h, mode, perm, common=list(wirings))
            out[r] = v.droplevel('wiring')
        elif how == 'mean':
            v = gate_values(r, gate, h, mode, perm)
            df = v.rename('v').reset_index()
            df = df[df['wiring'].isin(list(wirings))]
            g = df.groupby('name', sort=False)['v'].agg(['mean', 'count'])
            out[r] = g['mean'].where(g['count'] == len(wirings))
        else:
            raise ValueError(f'N12 {how!r}')
    return out


def per_wiring(gate: str, half_of: Mapping[str, str], mode: Optional[str] = None, perm: Optional[int] = None,
               readings: Sequence[str] = ALL_READINGS) -> Dict[str, pd.Series]:
    """Per reading each row's (name, wiring) error under a gate against the half `half_of[reading]`."""
    return {r: gate_values(r, gate, half_of.get(r, HALF_ALL), mode, perm) for r in readings}


def frame_losses(errs: Mapping[str, pd.Series], form: str = 'joint') -> pd.Series:
    """`loss` per name (or per (name, wiring)) from per-reading Series of errors."""
    idx = None
    for r in READINGS:
        idx = errs[r].index if idx is None else idx.intersection(errs[r].index, sort=False)
    return pd.Series({i: loss({r: float(errs[r].loc[i]) for r in READINGS}, form) for i in idx}, dtype=float)


def megamat_values(errs: Mapping[str, pd.Series], without_boutons: bool = False) -> pd.Series:
    idx = None
    for r in MEGAMAT_READINGS:
        idx = errs[r].index if idx is None else idx.intersection(errs[r].index, sort=False)
    return pd.Series({i: megamat_term({r: float(errs[r].loc[i]) for r in MEGAMAT_READINGS}, without_boutons)
                      for i in idx}, dtype=float)


# ---------------------------------------------------------------------------
# the choices

CHOICE_SIDES: Dict[str, dict] = {
    'S_a': dict(fit_wirings=S_WIRINGS, fit_half='a', read_wirings=T_WIRINGS, read_half='b'),
    'T_b': dict(fit_wirings=T_WIRINGS, fit_half='b', read_wirings=S_WIRINGS, read_half='a'),
}
FAMILY_CELL = 'a31p4_k1_b1'
FORMS_BESIDE: Tuple[str, ...] = ('megamat', 'six', 'apl16', 'megamat_without_boutons', 'per_reading')
GRID_STEP: Dict[str, Tuple[float, ...]] = {'pn_inhadd': INHADD_LEVELS, 'kckc': KCKC_LEVELS, 'aplpn': APLPN_LEVELS}


def _halves_of(h: str) -> Dict[str, str]:
    return {r: h for r in READINGS}


def side_losses(side: str, gate: str, form: str = 'joint', perm: Optional[int] = None,
                fit: bool = True, names: Optional[Sequence[str]] = None) -> pd.Series:
    """Each cell's loss on a choice's fit side (its wirings and halves) or read side."""
    s = CHOICE_SIDES[side]
    w, h = (s['fit_wirings'], s['fit_half']) if fit else (s['read_wirings'], s['read_half'])
    errs = errors_by_reading(gate, _halves_of(h), w, perm=perm)
    out = frame_losses(errs, form)
    names = [c.name for c in CELLS] if names is None else list(names)
    return out.reindex(names)


def choose(losses: pd.Series, eligible: Optional[Sequence[str]] = None) -> dict:
    """The cell with the lowest loss (ruling N6 for ties, N7 for the cells eligible)."""
    x = losses.dropna()
    if eligible is not None:
        x = x[x.index.isin(list(eligible))]
    if not len(x):
        return dict(cell=None, loss=None, ties=[])
    lo = float(x.min())
    ties = [n for n in x.index if abs(float(x[n]) - lo) <= TIE_TOL]
    order = {c.name: c.order for c in CELLS}
    rule = ruled('N6')
    ties = sorted(ties, key=lambda n: order.get(n, 10 ** 6))
    if rule == 'first_in_order' or len(ties) == 1:
        return dict(cell=ties[0], loss=lo, ties=ties if len(ties) > 1 else [])
    if rule == 'near_tie':
        return dict(cell=ties[0], loss=lo, ties=ties, near_tie=len(ties) > 1)
    raise ValueError(f'N6 {rule!r}')


TIE_TOL = 1e-12


def control_choice(side: str, gate: str, eligible: Optional[Sequence[str]] = None, form: str = 'joint') -> dict:
    """The control choice (E136's control): the cell with the lowest loss over the 20 permutations of the flies' odor
    labels (the mean of each permutation's loss) on the fit side; its fall the mean over the permutations of the
    family's megamat stage error minus the cell's, where read against the permuted read halves."""
    from experiments import E136_stage_population_fit as F
    s = CHOICE_SIDES[side]
    fl = pd.concat([side_losses(side, gate, form, perm=k) for k in range(F.N_PERMS)], axis=1).mean(axis=1)
    ch = choose(fl, eligible)
    falls = []
    for k in range(F.N_PERMS):
        if not ch['cell']:
            falls.append(np.nan)
            continue
        pw = {r: gate_values(r, gate, s['read_half'], perm=k) for r in MEGAMAT_READINGS}
        ch_w = [megamat_term({r: float(pw[r].get((ch['cell'], w), np.nan)) for r in MEGAMAT_READINGS})
                for w in s['read_wirings']]
        fa_w = [megamat_term({r: float(pw[r].get((FAMILY_CELL, w), np.nan)) for r in MEGAMAT_READINGS})
                for w in s['read_wirings']]
        falls.append(float(np.mean(np.asarray(fa_w) - np.asarray(ch_w))))
    return dict(ch, fall=float(np.nanmean(falls)), falls=falls)


def neighbours(c: Cell, factor: str) -> List[Cell]:
    """The cells one grid step from `c` in one factor, the others held."""
    lv = list(GRID_STEP[factor])
    v = getattr(c, factor)
    i = int(np.argmin([abs(x - v) for x in lv]))
    out = []
    for j in (i - 1, i + 1):
        if 0 <= j < len(lv):
            kw = dict(pn_inhadd=c.pn_inhadd, kckc=c.kckc, aplpn=c.aplpn)
            kw[factor] = lv[j]
            out.append(cell(cell_name(kw['pn_inhadd'], kw['kckc'], kw['aplpn'])))
    return out


def step_apart(a: Cell, b: Cell, factor: str) -> int:
    lv = list(GRID_STEP[factor])
    ia = int(np.argmin([abs(x - getattr(a, factor)) for x in lv]))
    ib = int(np.argmin([abs(x - getattr(b, factor)) for x in lv]))
    return abs(ia - ib)


def determined(choices: Mapping[str, str], read_losses: Mapping[str, pd.Series], factor: str) -> dict:
    """"Determined" (a factor): the two choices lie within one grid step in it, and for each, where read, the loss at
    every neighbouring level of the factor (the others held) is above the choice's by more than NOT_DETERMINED."""
    cs = {k: cell(v) for k, v in choices.items() if v}
    if len(cs) < 2:
        return dict(determined=None)
    within = step_apart(*cs.values(), factor) <= 1
    rises = {}
    for k, c in cs.items():
        lo = float(read_losses[k].get(c.name, np.nan))
        rises[k] = {n.name: float(read_losses[k].get(n.name, np.nan)) - lo for n in neighbours(c, factor)}
    ok = all(v > NOT_DETERMINED for r in rises.values() for v in r.values())
    return dict(determined=bool(within and ok), within_one_step=bool(within), rises=rises)


NOT_DETERMINED = 0.010
DOSE_END = RISE ** 1.5


# ---------------------------------------------------------------------------
# the classes

E136_SPREAD_KEYS: Dict[str, str] = {'stage': 'stage', **{r: r.split('/')[1] for r in MEGAMAT_READINGS},
                                     'cmix': 'mixtures/cmix/on', 'kmix': 'mixtures/kmix/on'}


def e136_spreads(view: str) -> Dict[str, float]:
    """E136's scored spreads (its classes under strength by odor: 'spreads'; its guard's: 'spreads_all_views'), keyed
    as this module's readings ('stage', megamat's four stages, the mixtures)."""
    key = ('e136_spreads', view)
    if key not in _C:
        d = json.loads(lock_files()['e136_classes'].read_text())
        src = d['spreads'] if view == 'strength' else d['beside']['spreads_all_views']
        _C[key] = {k: float(src[v]) for k, v in E136_SPREAD_KEYS.items() if v in src}
    return _C[key]


def spread(values: Mapping[str, float]) -> float:
    """The SD (ddof 1) over the family's wirings given."""
    x = np.asarray([v for v in values.values() if np.isfinite(v)], dtype=float)
    return float(np.std(x, ddof=1)) if len(x) > 1 else float('nan')


def compare(arm: Mapping[str, float], base: Mapping[str, float], spread_: float, wirings: Sequence[str]) -> dict:
    """E136's `compare` on `wirings`."""
    from experiments import E136_stage_population_fit as F
    return F.compare(arm, base, spread_, wirings)


def side_values(side: str, view: str, wirings: Sequence[str] = WIRINGS) -> Dict[str, Dict[str, Dict[str, float]]]:
    """Per reading key ('stage' the megamat stage error, each megamat reading, the released readings' read halves, the
    tests and the kiwi mixtures against all their flies), per name, per wiring of `wirings`: the error under `view` (a
    gate, or 'all' for E136's guard) against the halves where the choice is read."""
    s = CHOICE_SIDES[side]
    half_of = {**_halves_of(s['read_half']), **{r: HALF_ALL for r in TEST_READINGS + BESIDE_READINGS}}
    out: Dict[str, Dict[str, Dict[str, float]]] = {}
    for r in ALL_READINGS:
        v = gate_values(r, view, half_of.get(r, HALF_ALL))
        d: Dict[str, Dict[str, float]] = {}
        for (n, w), x in v.items():
            if w in wirings:
                d.setdefault(n, {})[w] = float(x)
        out[r] = d
    st: Dict[str, Dict[str, float]] = {}
    for n in out[MEGAMAT_READINGS[0]]:
        for w in wirings:
            try:
                st.setdefault(n, {})[w] = megamat_term({r: out[r][n][w] for r in MEGAMAT_READINGS})
            except KeyError:
                pass
    out['stage'] = st
    return out


def read_side_values(side: str, gate: str, perm: Optional[int] = None) -> Dict[str, Dict[str, Dict[str, float]]]:
    """`side_values` on the choice's read wirings."""
    return side_values(side, gate, CHOICE_SIDES[side]['read_wirings'])


def family_spreads(side: str, view: str) -> Dict[str, float]:
    """D8 as ruled: the spread over the family's eight wirings; megamat's stage error, its stages and the mixtures as
    E136 scored them (under strength by odor its 'spreads', for the guard its 'spreads_all_views'); a released reading's
    read half and sets i and j by the same statistic there (E151's rule); under strength with the pattern every spread
    by that statistic."""
    allw = side_values(side, view, WIRINGS)
    out = {k: spread(allw[k].get(FAMILY_CELL, {})) for k in allw}
    if view in ('strength', 'all'):
        out.update(e136_spreads(view))
    else:
        out.update(megamat_family_spreads(view, PATTERN_SPREAD_HALF))
    return out


def megamat_family_spreads(view: str, half: str) -> Dict[str, float]:
    """Megamat's stage error and its four stages under a gate E136 did not score: the SD (ddof 1) over the family's eight
    wirings of its error against `half` (each half by its own reading; the planner's ruling of 02:09)."""
    per = {r: gate_values(r, view, half) for r in MEGAMAT_READINGS}
    vals = {r: {w: float(per[r].get((FAMILY_CELL, w), np.nan)) for w in WIRINGS} for r in MEGAMAT_READINGS}
    out = {r: spread(v) for r, v in vals.items()}
    out['stage'] = spread({w: megamat_term({r: vals[r][w] for r in MEGAMAT_READINGS}) for w in WIRINGS})
    return out


def pattern_spread_guard() -> pd.DataFrame:
    """The ruling's guard: megamat's five spreads under the pattern, from both sides, against E154's step 3 values
    computed again by E154's own code (its `gate_errors`, the family's rows of E152's tables against E136's half b) within
    1e-9, and against E154's printed values (6 decimals) within their rounding."""
    from experiments import E154_sharing_level_pattern as S
    ref = {}
    stage_w = {}
    for r in MEGAMAT_READINGS:
        e = S.gate_errors(r, list(reading_odors(r)), 'e136_b', 'strength_pattern')
        v = {w: float(e.get(('family', w), np.nan)) for w in WIRINGS}
        ref[r] = spread(v)
        stage_w[r] = v
    ref['stage'] = spread({w: megamat_term({r: stage_w[r][w] for r in MEGAMAT_READINGS}) for w in WIRINGS})
    rows = []
    for side in CHOICE_SIDES:
        mine = family_spreads(side, 'strength_pattern')
        for k in ('stage',) + MEGAMAT_READINGS:
            rows.append(dict(key=_key('pattern_spread', side, k), side=side, reading=k, here=mine[k], e154=ref[k],
                             printed=E154_PATTERN_SPREADS[k], diff=abs(mine[k] - ref[k]),
                             diff_printed=abs(mine[k] - E154_PATTERN_SPREADS[k]),
                             passed=bool(abs(mine[k] - ref[k]) <= 1e-9 and
                                         abs(mine[k] - E154_PATTERN_SPREADS[k]) <= 5e-7 + 1e-12)))
    return pd.DataFrame(rows)


def classify_choice(name: str, side: str, gate: str, control_fall: float, no_class: Sequence[str] = ()) -> dict:
    """A choice's class where it is read (its read wirings and halves), against the family there (E136's classes with
    the entry's tests): "improves megamat" (the megamat stage error's fall beyond E136's bar, twice the standard error
    of the per-wiring change, never under the family's spread, ruling N2, and beyond the control choice's fall);
    megamat's stages kept, and E136's guard on every view kept ("strength at another view's cost"); "holds", "the six's
    alone" (only with the control mixtures kept, ruling N9), "megamat only", "one stage at another's cost", "does not
    improve"; no class for `no_class` (D9)."""
    s = CHOICE_SIDES[side]
    wir = s['read_wirings']
    vals, gvals = read_side_values(side, gate), read_side_values(side, 'all')
    sp, gsp = family_spreads(side, gate), family_spreads(side, 'all')
    fam = FAMILY_CELL
    rec = dict(name=name, side=side, gate=gate)
    if name in set(no_class):
        rec.update(cls='no class', reasons=['no class (D9)'])
        return rec
    cmp = {k: compare(vals[k].get(name, {}), vals[k].get(fam, {}), sp.get(k, np.nan), wir) for k in vals}
    gcmp = {k: compare(gvals[k].get(name, {}), gvals[k].get(fam, {}), gsp.get(k, np.nan), wir) for k in gvals}
    m = cmp['stage']
    if not m.get('complete'):
        rec.update(cls='no class', reasons=['reads missing'])
        return rec
    fall = -float(m['change'])
    bar = float(2.0 * m['se'])
    improves = bool(fall > bar and fall > control_fall)
    worse = lambda k: bool(cmp[k].get('worse_than_spread') or gcmp[k].get('worse_than_spread'))  # noqa: E731
    stage_worse = [r for r in MEGAMAT_READINGS if cmp[r].get('worse_than_spread')]
    guard_worse = [r for r in MEGAMAT_READINGS if gcmp[r].get('worse_than_spread')]
    released_worse = [r for r in RELEASED_READINGS if worse(r)]
    sets_worse = [r for r in ('validation2/i', 'validation2/j') if worse(r)]
    mix_worse = [r for r in ('cmix',) if worse(r)]
    missing = [k for k in (*RELEASED_READINGS, *TEST_READINGS) if not cmp[k].get('complete')]
    if not improves:
        cls = 'does not improve'
    elif stage_worse:
        cls = "one stage at another's cost"
    elif guard_worse:
        cls = "strength at another view's cost"
    elif not released_worse and not sets_worse and not mix_worse and not missing:
        cls = 'holds'
    elif not released_worse and sets_worse and not mix_worse and not missing:
        cls = "the six's alone"
    else:
        cls = 'megamat only'
    rec.update(cls=cls, fall=fall, bar=bar, control_fall=control_fall, improves=improves, stage_worse=stage_worse,
               guard_worse=guard_worse, released_worse=released_worse, sets_worse=sets_worse, mix_worse=mix_worse,
               missing=missing, spreads=sp, guard_spreads=gsp, kmix=cmp.get('kmix'),
               compare={k: {kk: vv for kk, vv in v.items() if kk != 'changes'} for k, v in cmp.items()})
    return rec


def at_end(name: str) -> bool:
    return bool(name) and abs(cell(name).kckc - DOSE_END) < 1e-9


# ---------------------------------------------------------------------------
# rule 2 over the grid

# ---------------------------------------------------------------------------
# the losses

GATES: Tuple[str, ...] = ('strength', 'strength_pattern')
CLASS_TERMS: Tuple[str, ...] = ('pattern', 'strength')      # E155's, for the six's letters
TERMS: Tuple[str, ...] = ('megamat', 'six', 'apl16')
FORMS: Tuple[str, ...] = ('joint', 'megamat', 'six', 'apl16', 'megamat_without_boutons', 'per_reading')


def _rms(x: Sequence[float]) -> float:
    a = np.asarray([float(v) for v in x], dtype=float)
    return float(np.sqrt(np.mean(a ** 2))) if len(a) and np.isfinite(a).all() else float('nan')


def megamat_term(errors: Mapping[str, float], without_boutons: bool = False) -> float:
    """The megamat stage error: the root mean square over megamat's four stages (the boutons at equal weight, ruling 4),
    or over the three without the boutons."""
    keys = [k for k in MEGAMAT_READINGS if not (without_boutons and k == 'megamat/pn_bouton')]
    return _rms([errors[k] for k in keys])


def apl16_term(errors: Mapping[str, float]) -> float:
    """The APL16 somata's term: the root mean square of APL on and APL off."""
    return _rms([errors['apl16/on'], errors['apl16/off']])


def loss_terms(errors: Mapping[str, float]) -> Dict[str, float]:
    """The three terms of a joint loss from the seven readings' errors (under one gate)."""
    return dict(megamat=megamat_term(errors), six=float(errors['validation2/k']), apl16=apl16_term(errors))


def loss(errors: Mapping[str, float], form: str = 'joint') -> float:
    """A loss from the seven readings' errors (under one gate): 'joint' the root mean square of the three terms (equal
    weight per panel, a convention); beside, each term alone, megamat's term without the boutons, and 'per_reading' the
    root mean square over the seven readings."""
    t = loss_terms(errors)
    if form == 'joint':
        return _rms(list(t.values()))
    if form in TERMS:
        return t[form]
    if form == 'megamat_without_boutons':
        return megamat_term(errors, without_boutons=True)
    if form == 'per_reading':
        return _rms([errors[k] for k in READINGS])
    raise ValueError(f'{form=}')


# ---------------------------------------------------------------------------
# rule 2 and the classes

CONSISTENT_MEDIAN, CONSISTENT_MIN, LEAST_PERCENTILE = 0.8, 0.5, 5.0


def consistency(by_split_a: pd.DataFrame, by_split_b: pd.DataFrame) -> dict:
    """Rule 2: per joint split (columns), ρ over the cells (rows) between the loss against one half of the flies and
    against the other; the loss decides where the median is 0.8 or more and the minimum 0.5 or more (ruling N4; E150's
    5th percentile beside)."""
    from scipy.stats import spearmanr
    cols = [c for c in by_split_a.columns if c in by_split_b.columns]
    rho = pd.Series({c: float(spearmanr(by_split_a[c], by_split_b.loc[by_split_a.index, c]).correlation)
                     for c in cols})
    from experiments import E150_heldout_panels_calyx as E150
    least = float(rho.min())
    p5 = float(np.percentile(rho, LEAST_PERCENTILE)) if len(rho) else float('nan')
    med = float(rho.median())
    return dict(n_splits=int(len(rho)), median=med, least=least, p5=p5,
                decides=bool(med >= CONSISTENT_MEDIAN and least >= CONSISTENT_MIN),
                decides_p5=bool(med >= CONSISTENT_MEDIAN and p5 >= CONSISTENT_MIN), rho=rho)


CLASS_NAMES: Tuple[str, ...] = ('holds', "the six's alone", 'megamat only', "one stage at another's cost",
                                "strength at another view's cost", 'does not improve', 'no class')


def wording(cls: str, gate: str = 'strength') -> str:
    """A class's wording; under strength with the pattern of sharing every class is a description (ruling 1)."""
    return cls if gate == 'strength' else f'{cls} (a description)'


# ---------------------------------------------------------------------------
# the lock and the parts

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
# the readings the entry leaves open: the planner's rulings (placeholders that refuse until ruled)

RULING_PROVENANCE = ("planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-30 12:02; ruled 12:26 "
                     "(notes/E158_rulings.md, section 'Ruling on E158's readings before the lock'); relayed by disco; "
                     "applied as read, with no revision")
RULING_TEXT: Tuple[str, ...] = (
    "## Ruling on E158's readings before the lock",
    "Planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-30 12:02. Ruled from the text, before the lock and before any statistic beyond the entry's probe, for the calyx read on a grid and fitted with validation2's baseline flies and the APL16 recordings in its loss (E158). It answers disco's N1 to N12 (chat.md, 2026-11-30 11:59, two posts) and N13 (12:10), the runner's N14 to N17, disco's fourteen direct readings and the runner's five. No class, measure, yardstick, ruling of 11:49 or outcome text of record changes.",
    "- **What was read.** The entry with its Status; notes/rulings_2026-11-30.md; the code at origin/main 5cec61b (disco's module, viki's runner); the code and notes of E93, E134, E136, E143, E145, E148, E150 to E156; the rulings' notes of E155, E156 and E157; chat.md from 11:28.",
    "- **What was seen.** No E158 value beyond the entry's probe numbers and the slopes in the brief. Four saved tables from before E158: E150's read-once check, E143's check.json, E136's megamat spread, and E134's saved ORN-stage populations (their shape, and whether two input tables are equal). Nothing was computed.",
    "- **Named by ID below:** the measured input for the glomeruli without ORN input (E93), the baseline (E134), the fit of all megamat stages (E136), the megamat stage error through the flies' sampling (E143), the fits made again (E145), the megamat input flies (E147), the saved evaluations under other losses (E148), what each panel's flies can decide (E150), validation2's other flies (E151), the odors' sampling (E152), the classes with sharing (E153), the split of the sharing error (E154), the saved settings against the no-step yardstick (E155), the same read as the model is read (E156).",
    "**N1 to N13 (disco's)**",
    "- **N1: (i).** Half a is the group with the six's first fly, 'tsub03' (2023-10-19/1, 2023-12-19/1, 2023-12-19/2); half b is 'other'. This is E143's convention for an even split. Beside: both choices with the groups exchanged, a difference being a near-tie on the pairing.",
    "- **N2: (i).** The bar is E136's `compare`, as E145 took it: twice the standard error of the per-wiring change, never under the family's spread of 0.020. Beside: the fixed 0.020.",
    "- **N3: the probe's definition.** The flies' response-rate view on the ORN recordings' mean-response view, and a setting's mean view over T on the model's own input, both on the step's odors (megamat's somata 15, the six 15, sets i and j 10, the APL16 somata 12).",
    "  - Megamat's somata are read too. The eight printed values are step 0 identities to two decimals; a mismatch is recorded and the committed value stands.",
    "  - Beside: a setting's somata on the ORN recordings' entries, each fit's Pearson r, the flies' interval over the resamples, a setting's range over T.",
    '  - No fallback: without a saved model input the slope is "not read". It is a lead and enters no class.',
    '- **N4: the joint splits.**',
    "  - Joint split j is E143's megamat joint split j, with the six's split j mod 10 and E134's paired split j of the APL16 recordings. The choice's own split is the 201st, marked.",
    "  - S and T are read separately, each on its choice's value, and both must pass (ii). All eight wirings beside.",
    '  - "At the least" is the minimum over the joint splits (E143\'s and E148\'s reading). E150\'s 5th percentile beside.',
    "  - Each term's own consistency on its own splits beside.",
    "- **N5: (ii), with E143's own draws.** All of E143's draws on one index, and E155's seeded draws for sets i and j. The chosen cell is fixed and read once; its class is recomputed per resample, with the spreads, bars and control fall as scored (E143's and E145's convention).",
    "  - Beside: megamat's flies alone, and the spreads recomputed per resample. A class that stands under one and not another is a near-tie.",
    '  - A resample holds flies of the fit half, so "stands" is no second held-out test.',
    "- **N6: (i).** An exact tie goes to the earlier cell in the lock's order, named and counted. A tie between two real cells is checked as a guard.",
    '- **N7: (ii).** A choice and its control choice are made over the cells that keep a class. Rule 2 reads all 24 cells, less any with an unheld read. Beside: the lowest cell over all 24, marked where it differs, with the "Realism flag:" post.',
    '- **N8: (ii), and both cells.** "Agree" is within one grid step in every factor. (a) needs each choice\'s cell to hold, stand and be readable where that choice was not made, with both below ×5.83. (b) is (a)\'s complement among agreeing choices, and the write-up names what failed.',
    '- **N9: (ii).** "The six\'s alone" only when the control mixtures are kept; "megamat only" otherwise.',
    "- **N10: (iii).** E152's rule: one odor out of one panel at a time (megamat's four stages together, the APL16 panel's two conditions together, the six, sets i and j and the control mixtures each alone), in the part's own view from the saved parts. A choice or class that turns is a lead.",
    '- **N11: the split.**',
    "  - The choices, the control choices, the tests and every class of record: each half's own reading (i), as E136 read them.",
    "  - Rule 2: megamat's term read once on E143's joint splits (ii); the six's and the APL16's terms by each half's own reading, since E150's read-once check missed there (0.030 and 0.029 against 0.02).",
    '  - The resamples: read once (ii).',
    "  - No run. Rule 2's own readings cost about an hour and a half of one core.",
    "  - Guard: megamat's read-once check per cell on the choice's halves (E143's 0.02). On a miss, megamat's term in rule 2 is read E136's way on E143's 20 fallback joint splits.",
    "- **N12: (i).** A choice's loss is that of the four wirings' mean views, E136's 'common' row. Beside: the mean over the wirings of each wiring's loss. The classes use per-wiring changes.",
    "- **N13: (ii).** At the APL16 somata the model's own input is the ORN stage of the family's APL16 runs (E90's part B) as E134 saved it in the model-output archive, read as E156 reads megamat's: the mean view over T, for every setting, for APL on and off alike.",
    "  - On megamat's 12 odors, with no concentration substitution. The lock records the four T files with sha256.",
    "  - Named beside it: another reading than the loss's 16; the APL-off row sets wild-type ORN recordings against somata without APL; the family's lineage was fitted to these recordings.",
    "**N14 to N17 (the runner's, step 2)**",
    "- **N14: (i), `block_within_panel`.** One derangement of the odor labels for all the added rows, the mixtures' kiwi and control stimuli apart.",
    "- **N15: (i), seed 1.** A second draw follows E93's rule: seed 2 for a setting and input (16 reads) only if the measured rows move megamat's stage error, the six's error or the control mixtures' error on strength by more than its spread, either way.",
    '- **N16: (i), all eight wirings,** paired with the measured rows.',
    "- **N17: (i), P3.** A wiring whose added glomeruli differ from P3's gets its own identity. Step 2 is then 102 reads.",
    '**The direct readings**',
    '- **Direct:** D1, D2, D3, D5, D6, D7, D10, D11, D12, D13, D15, D16. In D10 "where read" is where the choice is read; the choosing side\'s rise goes beside.',
    "- **D8, ruled.** The spread is over the family's eight wirings. Megamat's stage error (0.020), its stages and the control mixtures as E136 scored them; a released panel's half and sets i and j by the same statistic there (E151's rule). E136's guard on the other views is kept as E136 reads it.",
    '- **D9, ruled.** No class for a cell that leaves a band on any of its eight wirings where the family is inside, or with any read not held. E136\'s reading on the read wirings beside. A fall within the control choice\'s is "does not improve".',
    '- **D14, ruled.** (i) needs both choices at the same APL→bouton level, each with its loss rising by more than 0.010 to the other level.',
    "- **The runner's five: direct.** A1 at E136's classed point; the holds' starts; the lab input's breadth (E93's recomputed breadth is not read); the mixtures' seven glomeruli; step 5's identity and deviations. A1's megamat change with the rows is read on T; its S reads go beside.",
    "**How it is recorded.** In the lock's own text, since the lock is written after the ruling: RULINGS, RULING_TEXT and the judgments, with this planner's line and no revision. N14 to N17 go into the runner's READINGS with their basis, committed before step 2 runs.",
)
RULINGS: Dict[str, Optional[str]] = {
    'N1': 'first_fly',                  # half a is the group with the six's first fly, 'tsub03'; 'other' is half b
    'N2': 'twice_se',                   # E136's compare: twice the SE of the per-wiring change, never under the spread
    'N3': 'probe',                      # the probe's slope on the step's odors, megamat's somata included
    'N4': 'e143_joint_six_mod10_e134_paired',   # E143's 200 megamat joint splits, the six's split j mod 10, E134's
                                                # paired split j; the choice's own the 201st; S and T each must pass;
                                                # the minimum decides, E150's 5th percentile beside
    'N5': 'e143_draws_all',             # all of E143's draws on one index, E155's seeded draws for sets i and j; the
                                        # chosen cell fixed, its class per resample with spreads, bars, control as scored
    'N6': 'first_in_order',             # an exact tie to the earlier cell in the lock's order, named and counted
    'N7': 'classed_cells',              # choices over the cells that keep a class; rule 2 over all 24 less unheld
    'N8': 'one_step',                   # within one grid step in every factor; both cells hold, stand, readable, < x5.83
    'N9': 'mixtures_kept',              # "the six's alone" only with the control mixtures kept
    'N10': 'e152_rule',                 # one odor out of one panel at a time, the part's own view
    'N11': 'own_choices_once_splits',   # own readings for the choices, tests and classes; read once for megamat's joint
                                        # splits and the resamples; the six's and APL16's rule-2 halves own
    'N12': 'common',                    # the four wirings' mean views; the mean of each wiring's loss beside
    'N13': 'e134_family_apl16_orn',     # the APL16 model input: the family's APL16 runs' ORN stage (N13_FILES)
    # after the lock (step 4's guard missed, 2026-12-01 01:2x; the planner's answer goes here, refusing until set):
    # ruled by viki's planner (a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-01 01:26; notes/
    # E158_rulings.md, "N11's guard"), after the lock and before rule 2 was read (GUARD_RULING_PROVENANCE)
    'N11_guard_scope': 'all',           # one miss sends megamat's term in rule 2 to the fallback for all 20 cells
    'N11_guard_halves': 'either',       # a miss on any of the 80 rows sends both halves of every fallback split
    'N11_fallback_splits': 'own_draw',  # E143's own draw: its joint_splits with n 20 at its fallback seed 0
    'N11_fallback_partners': 'j',       # fallback split i with the six's split i mod 10 and E134's paired split i
}
# megamat's half for the spreads under a gate E136 did not score (strength with the pattern): half b on both sides
PATTERN_SPREAD_HALF = 'b'
PATTERN_SPREAD_PROVENANCE = ("ruled by viki's planner (a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-01 "
                             "02:00) on disco's question of 2026-12-01 01:58 (notes/E158_rulings.md, \"The pattern side's "
                             "spreads\"), after the lock and after step 4 and the score were read: under strength with the "
                             "pattern every spread is the SD over the family's eight wirings in the gate's error, megamat's "
                             "stage error and its four stages against half b on both sides (E153's lock); no lock revision")
E154_PATTERN_SPREADS: Dict[str, float] = {'stage': 0.009529, 'megamat/pn_dendrite': 0.035339,
                                          'megamat/pn_bouton': 0.012159, 'megamat/kc_claw': 0.019027,
                                          'megamat/kc_soma': 0.024198}       # E154's step 3, as printed (6 decimals)
GUARD_RULING_PROVENANCE = ("ruled by viki's planner (a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-01 "
                           "01:26) on disco's question of 2026-12-01 01:25 (notes/E158_rulings.md, \"N11's guard\"), "
                           "after the lock and before rule 2 was read, with the guard's 80 checks in view; no lock "
                           "revision")
POST_LOCK_KEYS: Tuple[str, ...] = ('N11_guard_scope', 'N11_guard_halves', 'N11_fallback_splits',
                                   'N11_fallback_partners')
N13_FILES: Dict[str, Path] = {w: H.shared_dir() / 'data' / 'model_outputs' / 'E134_population_baseline' / 'populations' /
                              'step2' / f'E90-B__C2__{w}__orn__megamat__on.parquet' for w in T_WIRINGS}
RUNNER_COMMIT_N14_N17: Optional[str] = '7492b8c25c01d482584271cce1aafd41a36aa4e5'   # viki's runner: N14 to N17


def ruled(key: str) -> str:
    """A ruled reading; RuntimeError until the planner's ruling is in the lock. N11's split form reads the choices by the
    half's own reading ('own')."""
    v = RULINGS.get(key)
    if v is None:
        raise RuntimeError(f'reading {key} is not ruled yet')
    if key == 'N11' and v == 'own_choices_once_splits':
        return 'own'
    return v


# ---------------------------------------------------------------------------
# the lock

IDENTITY_TOL, PROBE_TOL = 1e-9, 5.0e-4 + 1e-9
ENTRY = 'experiment_priorities.md item E158 (moved by hal on Tom\'s word of 2026-11-30 about 11:27, at 11:48)'
RESAMPLING_RULE = (
    "The classes against no step: E155's ruled reading (fixed predictions against the same resampled downstream means, "
    "E143's draws of the downstream flies, ties within 1e-12 in neither share and counted, the paired reading beside). "
    "The shares over the resamples of the megamat stage error through the flies' sampling: E143's draws. \"Stands\": "
    "the same class on 0.8 or more of the resamples (ruling N5).")
DEFINITIONS: Dict[str, str] = {
    'released_panels': "validation2's six (set k, 6 flies, 15 odors) as E134's locked population reads them, and the "
                       "APL16 somata: the 11 control recordings with APL on and the 8 TNT recordings with APL off",
    'tests': "in no loss: megamat's four stages on the wirings and halves a choice was not made on; the other half of "
             "each released reading's flies; validation2's sets i and j each by its own reading (E151's); the control "
             "mixtures as uploaded; the kiwi mixtures as two bounds, never a verdict",
    'grid': "24 cells: pn_inhadd 31.4088 (the family's), 314, 1000 with pn_inhsc by E77's inhsc_for; the inhibition "
            "among KCs x1, x1.8, x3.24, x5.832 (E141's RISE**k) of the family's; APL->bouton x1 and x0.155; eight "
            "saved (SAVED), sixteen new; A1 read beside its cell",
    'read': "E136's read at fixed scales on all eight wirings through E136's A1 at the cell's coordinates (as E139's "
            "and E141's read_point), both response rates re-held at each panel's operating point, the lab's averaged "
            "input on its 36 glomeruli; viki's runner (its ids, layout and claims); the run order within a dose is "
            "operational and the runner's",
    'readings': "E134's default readings at the averaged input, the flies' curve, noise and criterion and the wiring's "
                "seed index, as E143, E148, E150, E151 and E152 read a saved setting; a half by ruling N11",
    'gates': "'strength': strength by odor (E154's gate_error); 'strength_pattern': the root mean square of strength by "
             "odor and the pattern of sharing (E154); the gate of record strength alone (ruling 1 of 2026-11-30), "
             "strength with the pattern beside as a description",
    'losses': "'Strength' / 'Strength with the pattern': the root mean square of three terms under the gate: megamat's "
              "stage error (the root mean square over its four stages, the boutons at equal weight, ruling 4), the "
              "six's somata, the APL16 somata (the root mean square of APL on and APL off). Beside: megamat's term "
              "alone, each term alone, megamat's term without the boutons, equal weight per reading. None adopted",
    'choice': "the cell with the lowest loss on four wirings (ruling N12) against the fit halves: on S against half a "
              "of every reading's flies, read on T against half b; on T against half b, read on S against half a. "
              "Halves: megamat E145's a and b (E136's split); the six Remy's two recording groups (ruling N1); the "
              "APL16 recordings E134's halves (the first of E134's paired splits)",
    'control_choice': "the same choice against flies with their odor labels permuted (E136's 20 permutations of each "
                      "reading's odors), the loss the mean over the permutations, from the saved views; its fall the "
                      "mean over the permutations of the family's megamat stage error minus the chosen cell's, where "
                      "read against the permuted read halves (E136's control fall)",
    'spread': "E136's: the SD (ddof 1) over the family's read wirings of its error at a reading against the read half",
    'resampling': RESAMPLING_RULE,
}
CLASSES: Dict[str, str] = {
    'improves_megamat': "(a choice) where read, the megamat stage error on strength below the family's by more than the "
                        "bar (ruling N2) and by more than the control choice's fall",
    'keeps': "a reading not above the family's by more than the family's spread there (E136's worse_than_spread); "
             "E136's guards on the other views kept",
    'holds': "improves megamat, and keeps megamat's four stages, both released panels' other halves, sets i and j and "
             "the control mixtures",
    'six_alone': "improves megamat and keeps the released panels' other halves, and set i or set j is worse "
                 "(precedence against 'megamat only' by ruling N9)",
    'e136': "'megamat only', 'one stage at another's cost', 'does not improve': E136's, with the tests above",
    'determined': "(a factor) the two choices lie within one grid step in it, and where read the loss rises by more "
                  "than 0.010 to every neighbouring level (E145's threshold)",
    'at_end': "a choice at x5.832; it keeps its class and is marked; no wider range is opened",
    'not_readable': "a class that differs between the averaged input and the population of model flies (viki's step 5)",
    'stands': "the same class on 0.8 or more of E143's resamples (ruling N5)",
    'no_class': "a cell outside a realism band or with a response rate that could not be held (choices by ruling N7)",
    'gate': "a choice's class of record is read under strength by odor; under strength with the pattern every class is "
            "a description",
}
OUTCOMES: Dict[str, str] = {
    'a': 'One calyx for all the panels (about 1 in 10).',
    'b': "The choices agree and the cell does not hold, most likely as \"the six's alone\" (about 3 in 10).",
    'c': 'A direction and no values (about 3 in 10).',
    'd': 'At an end of the range (about 2 in 10).',
    'e': 'Megamat against the released panels (about 1 in 10).',
    'f': 'On strength at the six no cell is nearer than no step, as scored or against its own input (about 9 in 10, '
         'beside).',
    'g': 'On the pattern at the six the cells with a rise at 314 are nearer than their own input (about 2 in 3, '
         'beside), and no cell is nearer as scored at the averaged input (about 4 in 5).',
    'h': "PEA's entry stays under half the flies' value at every cell and with VM4 in the input (about 19 in 20, "
         "beside).",
    'i': 'The released panels determine APL->bouton (about 1 in 4, beside).',
    'j': 'A chosen cell is "not readable" (about 1 in 4, beside).',
    'k': 'An identity or a guard fails (about 1 in 10, beside).',
}
OUTCOME_RULE = ("one of (a) to (e) is the outcome, read under strength by odor; the same letters under strength with "
                "the pattern beside as descriptions; checked in the order (c) by rule 2, (e), (d), (c) by the choices, "
                "then (a) or (b); (f) to (k) beside; a letter with two clauses ((g)) recorded per clause")
CHANCES: Dict[str, str] = {'a': 'about 1 in 10', 'b': 'about 3 in 10', 'c': 'about 3 in 10', 'd': 'about 2 in 10',
                           'e': 'about 1 in 10', 'f': 'about 9 in 10', 'g_own': 'about 2 in 3', 'g_scored': 'about 4 in 5',
                           'h': 'about 19 in 20', 'i': 'about 1 in 4', 'j': 'about 1 in 4', 'k': 'about 1 in 10',
                           'source': "the planner's chances (the entry's)"}
LETTERS_BY_PART: Dict[str, str] = {**{x: 'step 4' for x in 'abcdefgi'}, 'h': 'step 4 and viki (step 2)',
                                   'j': 'viki (step 5)', 'k': 'steps 0 to 5'}
IDENTITIES: Dict[str, str] = {
    'e152_parts': f"every saved cell's (and A1's) rows read through this path against E152's saved parts (E150's and "
                  f"E151's reads; E148's at megamat), on every row both hold, within {IDENTITY_TOL:g}",
    'e139_e141_megamat': f"the saved cells' megamat stage error and its four stages on strength per wiring and half "
                         f"('all', a, b by their own readings) against E139's and E141's score_megamat.csv, within "
                         f"{IDENTITY_TOL:g}",
    'e139_e141_panels': f"the saved cells' strength at the six, the mixtures and the APL16 somata against all the flies "
                        f"per wiring against E139's and E141's score_panels.csv, within {IDENTITY_TOL:g}",
    'e155_values': f"the saved cells' strength and pattern of the mean view over T against all the flies at every "
                   f"E155 step's downstream reading against E155's step2_settings.csv, within {IDENTITY_TOL:g}",
    'probe': f"the probe's two tables against E156's saved tables and E152's parts, within {PROBE_TOL:.4g}",
    'probe_slopes': "the probe's eight slopes (N3), to two decimals; a mismatch is recorded and the committed value "
                    "stands (not a gate)",
}
JUDGMENTS: Tuple[str, ...] = (
    "Readings where the entry is silent, fixed before any statistic beyond the planner's probe: the direct ones checked "
    "by disco and ruled direct by the planner (D1 to D3, D5 to D7, D10 to D13, D15, D16); D8, D9 and D14 as the planner "
    "ruled them; N1 to N13 as RULINGS and RULING_TEXT say (RULING_PROVENANCE); N14 to N17 the runner's.",
    "D1. Resampling: RESAMPLING_RULE.",
    "D2. A reading as DEFINITIONS 'readings'.",
    "D3. A gate's error per reading as DEFINITIONS 'gates'; the losses as DEFINITIONS 'losses'.",
    "D5. Halves as DEFINITIONS 'choice'; the six's half a 'tsub03' (N1).",
    "D6. The control choice as DEFINITIONS 'control_choice', over the cells that keep a class (N7).",
    "D7. 'Improves megamat' on the per-wiring changes against the family (E136's compare) on the read wirings, beyond "
    "E136's bar (N2) and the control choice's fall.",
    "D8 (ruled). The spread is over the family's eight wirings: megamat's stage error (0.020), its stages and the control "
    "mixtures as E136 scored them; a released panel's half and sets i and j by the same statistic there (E151's rule). "
    "E136's guard on the other views kept as E136 reads it. The tests read on the choice's other wirings against the "
    "other halves (sets i and j and the mixtures against all their flies).",
    "D9 (ruled). No class for a cell that leaves a band on any of its eight wirings where the family is inside, or with "
    "any read not held; E136's reading on the read wirings beside. A fall within the control choice's is 'does not "
    "improve'. A1 read beside its cell, in no choice.",
    "D10. 'Determined' as CLASSES 'determined', 'where read' where the choice is read; the choosing side's rise beside; "
    "at an end of the range one neighbour.",
    "D11. The outcomes in OUTCOME_RULE's order; (a) needs each choice's cell to hold, stand and be readable where that "
    "choice was not made, both below x5.83 (N8); (b) its complement among agreeing choices.",
    "D12. (f) on the classed cells, the mean view over T, E155's and E156's yardsticks at the six; (g)'s cells the six "
    "at 314 with the inhibition among KCs above x1, all nearer than their own input; 'no cell nearer as scored' over "
    "the classed cells.",
    "D13. (h): PEA's strength/rate entry at the six, the mean view over T, under half the flies' value at every one of "
    "the 24 cells, and in viki's step 2 with VM4 in the input.",
    "D14 (ruled). (i) needs both choices at the same APL->bouton level, each with its loss rising by more than 0.010 to "
    "the other level.",
    "D15. Step 0 as IDENTITIES, the probe's eight slopes beside (recorded, the committed value standing); step 1's 27 "
    "saved settings E150's SETTINGS, megamat's somata included (N3), each strength part's per-odor share of the squared "
    "error, the bound per part and odor the entry nearest the flies, without PEA by E143's 'without' (E152's).",
    "D16. The run order within a dose is operational and the runner's.",
)
PREDICTION_RULE = ("predicted to hold above 1 in 2, not below, even at 1 in 2; the predicted outcome the most likely "
                   "of (a) to (e), letters at the same chance named together as even")
HOLDS: Tuple[str, ...] = (
    'nothing fitted, searched or adopted; no gate adopted; no cell becomes a base; no class of record changes',
    "no model run by this module: steps 2, 3 and 5 are viki's runner's; step 6 waits",
    "Pratyush's hemibrain only; no bouton region given an identity; Yang's processed products only; Remy's processed "
    "data without the bouton fly 2022-10-21 fly02 and her older megamat flies",
    'the control and kiwi mixtures held out and only read; validation2 not clean for anything chosen from the odors '
    'that carry the strength error (E138)',
)
REVISIONS: Tuple[dict, ...] = ()


def prediction() -> dict:
    from experiments import E155_no_step_by_term as E
    per = {}
    for k, c in CHANCES.items():
        if k == 'source':
            continue
        p = E._frac(c)
        per[k] = dict(chance=c, p=p, predicted='holds' if p > 0.5 else 'even' if p == 0.5 else 'does not hold')
    top = max(per[x]['p'] for x in 'abcde')
    best = [x for x in 'abcde' if per[x]['p'] == top]
    outcome = f'({best[0]})' if len(best) == 1 else ' or '.join(f'({x})' for x in best) + ', even'
    return dict(per_class=per, predicted_outcome=outcome, rule=PREDICTION_RULE, source=CHANCES['source'])


def lock_files() -> Dict[str, Path]:
    r = H.shared_dir() / 'results'
    return {'e134_lock': H.HERE / 'experiments' / 'E134_lock.json', 'e143_lock': H.HERE / 'experiments' / 'E143_lock.json',
            'e150_lock': H.HERE / 'experiments' / 'E150_lock.json', 'e151_lock': H.HERE / 'experiments' / 'E151_lock.json',
            'e152_lock': H.HERE / 'experiments' / 'E152_lock.json', 'e155_lock': H.HERE / 'experiments' / 'E155_lock.json',
            'e156_lock': H.HERE / 'experiments' / 'E156_lock.json',
            'e139_megamat': r / 'E139_normalization_ladder' / 'score_megamat.csv',
            'e139_panels': r / 'E139_normalization_ladder' / 'score_panels.csv',
            'e141_megamat': r / 'E141_kckc_rise_forms' / 'score_megamat.csv',
            'e141_panels': r / 'E141_kckc_rise_forms' / 'score_panels.csv',
            'e155_step2': r / 'E155_no_step_by_term' / 'step2_settings.csv',
            'e156_step1': r / 'E156_yardstick_like_for_like' / 'step1_yardsticks.csv',
            'e156_step2': r / 'E156_yardstick_like_for_like' / 'step2_settings.csv',
            'e156_step3': r / 'E156_yardstick_like_for_like' / 'step3_populations.csv',
            'e136_classes': r / 'E136_stage_population_fit' / 'measure_strength' / 'classes.json',
            **{f'n13_{w}': p for w, p in N13_FILES.items()}}


def lock_contents() -> dict:
    """The lock's contents; refuses until every reading N1 to N12 is ruled."""
    from experiments import E150_heldout_panels_calyx as E150
    open_ = [k for k, v in RULINGS.items() if v is None and k not in POST_LOCK_KEYS]
    if open_ or not RULING_PROVENANCE or not RULING_TEXT:
        raise RuntimeError(f'readings not ruled yet: {open_} (RULINGS, RULING_PROVENANCE, RULING_TEXT)')
    if not RUNNER_COMMIT_N14_N17:
        raise RuntimeError("viki's runner commit holding N14 to N17 is not named (RUNNER_COMMIT_N14_N17)")
    return json.loads(json.dumps(dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, runner=RUNNER, search=SEARCH, planner=PLANNER,
        rulings_note=RULINGS_NOTE, host=_host(), time=_now(), commits=H.code_commits(), entry=ENTRY,
        ruling=dict(provenance=RULING_PROVENANCE, readings={k: v for k, v in RULINGS.items() if k not in POST_LOCK_KEYS},
                    text=list(RULING_TEXT),
                    n13_files={w: str(p) for w, p in N13_FILES.items()},
                    n14_n17=dict(owner=RUNNER, commit=RUNNER_COMMIT_N14_N17,
                                 rule="the runner's READINGS N14 to N17, committed before step 2 runs")),
        rulings_for_now=dict(gate='strength by odor alone; strength with the pattern of sharing beside, a description',
                             reading='the averaged ORN input as scored; the population of model flies beside for a '
                                     'chosen cell; "not readable" where the two classes differ',
                             boutons='equal weight in megamat\'s term; every loss also without them',
                             other_flies='its own flies and the no-step yardstick as scored; the like-for-like '
                                         'readings and the difference between two sets of flies beside'),
        definitions=DEFINITIONS, new_cells=[c.name for c in NEW_CELLS], cells=[dict(name=c.name, pn_inhadd=c.pn_inhadd, kckc=c.kckc, aplpn=c.aplpn,
                                             saved=c.saved, part=c.part, order=c.order, z=cell_z(c))
                                        for c in CELLS],
        a1_beside=A1_BESIDE, readings=list(READINGS), tests=list(TEST_READINGS), beside=list(BESIDE_READINGS),
        gates=list(GATES), forms=list(FORMS), choice_sides=CHOICE_SIDES,
        thresholds=dict(identity_tol=IDENTITY_TOL, probe_tol=PROBE_TOL, tie_tol=TIE_TOL,
                        not_determined=NOT_DETERMINED, consistent_median=CONSISTENT_MEDIAN,
                        consistent_min=CONSISTENT_MIN, least_percentile=LEAST_PERCENTILE),
        identities=IDENTITIES, classes=CLASSES, outcomes=OUTCOMES, outcome_rule=OUTCOME_RULE,
        letters_by_part=LETTERS_BY_PART, chances=CHANCES, prediction=prediction(), judgments=list(JUDGMENTS),
        holds=list(HOLDS), revisions=list(REVISIONS),
        calls=dict(runner=dict(module=RUNNER,
                               run_location="run_location(cell, input, wiring) -> (tag, folders) of a new cell's read "
                                            "(E134's step-3 layout, kcq.stage_readings.load_step3_run), or None",
                               read_held="read_held(cell, input, wiring) -> E150's is_held of the read's row, or None",
                               check_lock_cells="check_lock_cells(lock): the lock's new_cells are NEW_CELLS, in order",
                               gates="the grid refuses until require_lock() and require_step0() pass"),
                   step2=f"{RUNNER}: the family's and A1's reads with each panel's own glomeruli (PEA's entry at the "
                         f"six for (h))",
                   step5=f"{RUNNER}: the chosen cells on model flies (each class both ways, for (j))"),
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


# ---------------------------------------------------------------------------
# writing

def _key(*parts) -> str:
    from experiments import E155_no_step_by_term as E
    return E._key(*parts)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    import os
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def _write(name: str, obj) -> None:
    from experiments import E155_no_step_by_term as E
    E._write_json(results_dir() / name, obj)


def provenance(part: str, lock: Mapping, commits: Optional[Mapping] = None, **extra) -> None:
    _write(f'provenance_{part}.json', dict(part=part, script=SCRIPT, **(commits or H.code_commits()), host=_host(),
                                           time=_now(), lock_sha256=lock.get('sha256'), **extra))


def _diff(a, b) -> float:
    a, b = float(a), float(b)
    if np.isnan(a) and np.isnan(b):
        return 0.0
    return float('inf') if (np.isnan(a) or np.isnan(b)) else abs(a - b)


# ---------------------------------------------------------------------------
# step 0: the identities

SAVED_PLUS_A1: Tuple[Tuple[str, str], ...] = tuple((c.name, c.saved) for c in SAVED_CELLS) + (('A1', A1_BESIDE),)


def read_saved(write: bool = True) -> Dict[str, Dict[str, pd.DataFrame]]:
    """Every saved cell's and A1's runs read through this path (all eight wirings, every input)."""
    out = {}
    for name, setting in SAVED_PLUS_A1:
        out[name] = read_cell(name, {inp: saved_runs(setting, inp, WIRINGS) for inp in INPUTS}, write=write)
    return out


def identity_e152_parts(read: Mapping[str, Mapping[str, pd.DataFrame]]) -> pd.DataFrame:
    P = _p()
    rows = []
    for name, setting in SAVED_PLUS_A1:
        for r, df in read[name].items():
            t = P.table_of(r)
            mine = P._split_wide(df.assign(name=setting), ['name', 'wiring', 'half'])
            n_rows, d = 0, 0.0
            for q, m in mine.items():
                if q not in t.model_parts:
                    continue
                theirs = t.model_parts[q]
                idx = m.index.intersection(theirs.index)
                cols = [c for c in m.columns if c in set(theirs.columns)]
                if not len(idx) or not cols:
                    continue
                a = m.loc[idx, cols].to_numpy(dtype=float)
                b = theirs.loc[idx, cols].to_numpy(dtype=float)
                both = np.isfinite(a) & np.isfinite(b)
                if (np.isfinite(a) != np.isfinite(b)).any():
                    d = float('inf')
                elif both.any():
                    d = max(d, float(np.max(np.abs(a[both] - b[both]))))
                n_rows = max(n_rows, len(idx))
            rows.append(dict(key=_key('parts', name, r), cell=name, setting=setting, reading=r, rows=n_rows,
                             max_abs_diff=d if n_rows else float('inf')))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


def identity_score_megamat() -> pd.DataFrame:
    """The saved cells' megamat errors on strength per wiring and half against E139's and E141's score_megamat."""
    rows = []
    halves_map = {'all': HALF_ALL, 'fit': 'a', 'held': 'b'}
    for f in ('e139_megamat', 'e141_megamat'):
        s = pd.read_csv(lock_files()[f], float_precision='round_trip')
        for c in SAVED_CELLS:
            variant = c.saved.split(':', 1)[1] if ':' in c.saved else c.saved
            x = s[s['variant'] == variant]
            if not len(x):
                continue
            for h, hh in halves_map.items():
                y = x[x['half'] == h]
                if not len(y):
                    continue
                pw = {r: gate_values(r, 'strength', hh, mode='own', names=[c.name]) for r in MEGAMAT_READINGS}
                for rec in y.to_dict('records'):
                    w = rec['wiring']
                    if w not in WIRINGS:
                        continue
                    vals = {r: float(pw[r].get((c.name, w), np.nan)) for r in MEGAMAT_READINGS}
                    here = dict(stage=megamat_term(vals), **{r.split('/')[1]: v for r, v in vals.items()})
                    d = max(_diff(here[k], rec[k]) for k in here)
                    rows.append(dict(key=_key(f, c.name, h, w), source=f, cell=c.name, half=h, wiring=w,
                                     here=here['stage'], saved=float(rec['stage']), max_abs_diff=d))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


PANEL_READING: Dict[Tuple[str, str], str] = {('validation2', 'on'): 'validation2/k', ('cmix', 'on'): 'cmix',
                                             ('kmix', 'on'): 'kmix', ('apl16', 'on'): 'apl16/on',
                                             ('apl16', 'off'): 'apl16/off'}


def identity_score_panels() -> pd.DataFrame:
    rows = []
    for f in ('e139_panels', 'e141_panels'):
        s = pd.read_csv(lock_files()[f], float_precision='round_trip')
        s = s[s['views'].astype(str) == 'strength'] if 'views' in s else s
        for c in SAVED_CELLS:
            arm = c.saved.split(':', 1)[1] if ':' in c.saved else c.saved
            x = s[s['arm'] == arm]
            for rec in x.to_dict('records'):
                r = PANEL_READING.get((rec['panel'], rec['condition']))
                if r is None or rec['wiring'] not in WIRINGS:
                    continue
                v = float(gate_values(r, 'strength', HALF_ALL, mode='own', names=[c.name]).get((c.name, rec['wiring']),
                                                                                              np.nan))
                rows.append(dict(key=_key(f, c.name, r, rec['wiring']), source=f, cell=c.name, reading=r,
                                 wiring=rec['wiring'], here=v, saved=float(rec['view_strength']),
                                 max_abs_diff=_diff(v, rec['view_strength'])))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


E155_STEP_OF: Dict[str, str] = {'megamat/pn_dendrite': 'orn->pn_dendrite', 'megamat/pn_bouton': 'orn->pn_bouton',
                                'megamat/kc_claw': 'orn->kc_claw', 'megamat/kc_soma': 'orn->kc_soma',
                                'validation2/k': 'orn->validation2/k', 'validation2/i': 'orn->validation2/i',
                                'validation2/j': 'orn->validation2/j', 'cmix': 'orn->cmix', 'kmix': 'orn->kmix',
                                'apl16/on': 'orn->apl16/on', 'apl16/off': 'orn->apl16/off'}


def identity_e155() -> pd.DataFrame:
    """The saved cells' strength and pattern of the mean view over T against all the flies at every E155 step's
    downstream reading, against E155's step2_settings (its odors the step's)."""
    from experiments import E154_sharing_level_pattern as S
    from experiments import E155_no_step_by_term as E
    s = pd.read_csv(lock_files()['e155_step2'], float_precision='round_trip').set_index(['step', 'name'])
    rows = []
    for c in SAVED_CELLS:
        for r, st in E155_STEP_OF.items():
            if (st, c.saved) not in s.index:
                continue
            t = table(r)
            od = list(E.step_odors(st))
            sel = (t.rows.get_level_values('half') == HALF_ALL) & (t.rows.get_level_values('name') == c.name)
            P = _p()
            mp = {q: df[sel] for q, df in t.model_parts.items()}
            mp = {q: (P.restrict(df[df.index.get_level_values('wiring').isin(list(T_WIRINGS))], q, od)
                      .groupby(level='name').mean().assign(wiring='common').set_index('wiring', append=True))
                  for q, df in mp.items() if q.startswith(('strength/', 'sharing/'))}
            whole = set(od) == set(t.odors)
            e = S.part_split(t.fly_parts, mp, list(t.odors) if whole else od, None, whole)
            for term in ('strength', 'pattern'):
                here = float(e[term].iloc[0]) if len(e) else np.nan
                saved = float(s.loc[(st, c.saved), f'value:{term}'])
                rows.append(dict(key=_key('e155', c.name, st, term), cell=c.name, step=st, term=term, here=here,
                                 saved=saved, max_abs_diff=_diff(here, saved)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= IDENTITY_TOL
    return out


PROBE_TABLE_1: Dict[str, float] = {
    'yardstick|strength': 1.013, 'yardstick|pattern': 1.126, 'own_input|strength': 1.056, 'own_input|pattern': 1.298,
    'settings_min|strength': 1.051, 'settings_max|strength': 1.405, 'settings_min|pattern': 1.134,
    'settings_max|pattern': 1.349,
    'E141:D5.8_inhadd1000|strength': 1.057, 'E136:A1|strength': 1.079, 'family|strength': 1.089,
    'E141:D5.8_inhadd1000|pattern': 1.145, 'E136:A1|pattern': 1.168, 'family|pattern': 1.349,
}
PROBE_TABLE_2: Dict[str, float] = {
    'validation2/k|PEA|flies': 1.11, 'validation2/k|PEA|flies_min': 0.54, 'validation2/k|PEA|flies_max': 1.70,
    'validation2/k|PEA|orn': 0.71, 'validation2/k|PEA|family': 0.14,
    'validation2/i|PEA|flies': 0.91, 'validation2/i|PEA|orn': 0.63, 'validation2/i|PEA|family': 0.12,
    'validation2/j|PEA|flies': 1.04, 'validation2/j|PEA|orn': 0.68, 'validation2/j|PEA|family': 0.14,
    'validation2/k|-bCar|flies': 1.22, 'validation2/k|-bCar|orn': 0.44, 'validation2/k|-bCar|family': 0.32,
    'validation2/j|-bCar|flies': 0.38, 'validation2/j|-bCar|orn': 0.43, 'validation2/j|-bCar|family': 0.32,
    'validation2/k|Z4-7al|flies': 0.48, 'validation2/k|Z4-7al|orn': 1.16, 'validation2/k|Z4-7al|family': 1.29,
}
PROBE_PRINT_TOL: Dict[int, float] = {2: 5.0e-3 + 1e-9, 3: PROBE_TOL}


def _printed_tol(v: float) -> float:
    s = repr(float(v))
    dec = len(s.split('.')[1]) if '.' in s else 0
    return PROBE_PRINT_TOL.get(dec, PROBE_TOL)


def entries_table(reading: str) -> pd.DataFrame:
    """Per odor of a reading, its strength/rate entry: the flies' mean, least and most; the ORN flies' (E155's
    yardstick at the reading's step); the family's and every saved setting's mean view over T (E152's parts)."""
    from experiments import E155_no_step_by_term as E
    P = _p()
    t = P.table_of(reading)
    q = 'strength/rate'
    fl = t.fly_parts[q]
    st = E155_STEP_OF[reading]
    orn = E.yardstick_views(st).get(q)
    mp = t.model_parts[q]
    sel = mp.index.get_level_values('half') == HALF_ALL
    mp = mp[sel & mp.index.get_level_values('wiring').isin(list(T_WIRINGS))]
    mv = mp.groupby(level='name').mean()
    from experiments import E150_heldout_panels_calyx as E150
    names = [n for n in E150.SETTINGS if n in mv.index]
    out = pd.DataFrame(dict(reading=reading, odor=list(fl.columns), flies=fl.mean(axis=0).to_numpy(),
                            flies_min=fl.min(axis=0).to_numpy(), flies_max=fl.max(axis=0).to_numpy()))
    out['orn'] = [float(orn.get(o, np.nan)) if orn is not None else np.nan for o in out['odor']]
    out['family'] = [float(mv.loc['family', o]) if 'family' in mv.index else np.nan for o in out['odor']]
    out['settings_min'] = [float(mv.loc[names, o].min()) for o in out['odor']]
    out['settings_max'] = [float(mv.loc[names, o].max()) for o in out['odor']]
    out['n_settings'] = [int(mv.loc[names, o].notna().sum()) for o in out['odor']]
    return out


def identity_probe() -> pd.DataFrame:
    rows = []
    s1 = pd.read_csv(lock_files()['e156_step1'], float_precision='round_trip')
    s2 = pd.read_csv(lock_files()['e156_step2'], float_precision='round_trip')
    st = 'orn->validation2/k'
    y1 = s1[(s1['step'] == st)]
    x2 = s2[(s2['step'] == st) & (s2['wirings'] == 'T')].set_index('name')
    from experiments import E150_heldout_panels_calyx as E150
    names = [n for n in E150.SETTINGS if n in x2.index]
    for k, printed in PROBE_TABLE_1.items():
        what, term = k.split('|')
        if what == 'yardstick':
            here = float(x2[f'yardstick:{term}'].iloc[0])
        elif what == 'own_input':
            here = float(x2[f'own_input:{term}'].iloc[0])
        elif what in ('settings_min', 'settings_max'):
            v = x2.loc[names, f'value:{term}']
            here = float(v.min() if what.endswith('min') else v.max())
        else:
            here = float(x2.loc[what, f'value:{term}'])
        rows.append(dict(key=_key('probe1', what, term), table=1, what=k, here=here, printed=printed,
                         max_abs_diff=_diff(here, printed), tol=_printed_tol(printed)))
    ent = {r: entries_table(r).set_index('odor') for r in ('validation2/k', 'validation2/i', 'validation2/j')}
    for k, printed in PROBE_TABLE_2.items():
        r, odor, col = k.split('|')
        here = float(ent[r].loc[odor, col])
        rows.append(dict(key=_key('probe2', r, odor, col), table=2, what=k, here=here, printed=printed,
                         max_abs_diff=_diff(here, printed), tol=_printed_tol(printed)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= out['tol']
    out.attrs['e156_step1_rows'] = len(y1)
    return out


PROBE_SLOPES: Dict[str, float] = {'megamat/kc_soma|flies': 0.85, 'megamat/kc_soma|family': 0.47,
                                  'validation2/k|flies': 0.53, 'validation2/k|family': 1.08,
                                  'validation2/i|flies': 0.84, 'validation2/i|family': 0.70,
                                  'validation2/j|flies': 0.85, 'validation2/j|family': 0.84}
STEP0_RECORDED_ONLY: Tuple[str, ...] = ('probe_slopes',)


def identity_probe_slopes() -> pd.DataFrame:
    """N3: the probe's eight printed slopes, to two decimals; a mismatch is recorded and the committed value stands
    (STEP0_RECORDED_ONLY: not a gate)."""
    rows = []
    for r in dict.fromkeys(k.split('|')[0] for k in PROBE_SLOPES):
        sl = slopes(r, ['family']).set_index('who')
        for who in ('flies', 'family'):
            printed = PROBE_SLOPES[f'{r}|{who}']
            here = float(sl.loc[who, 'slope'])
            rows.append(dict(key=_key('slope', r, who), reading=r, who=who, here=here, printed=printed,
                             max_abs_diff=_diff(here, printed)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= 5.0e-3 + 1e-9
    return out


def part_step0() -> dict:
    lock = require_lock()
    commits = H.code_commits()
    t0 = time.time()
    if not (results_dir() / 'prediction.json').exists():
        _write('prediction.json', dict(lock['prediction'], chances=lock['chances'], written=_now(), host=_host(),
                                       from_lock=lock.get('sha256')))
    read = read_saved(write=True)
    print(f'step 0: the saved cells read {time.time() - t0:.0f} s', flush=True)
    out = {}
    for nm, fn in (('e152_parts', lambda: identity_e152_parts(read)), ('e139_e141_megamat', identity_score_megamat),
                   ('e139_e141_panels', identity_score_panels), ('e155_values', identity_e155),
                   ('probe', identity_probe), ('probe_slopes', identity_probe_slopes)):
        df = fn()
        _write_csv(df, f'step0_identity_{nm}.csv')
        fin = df['max_abs_diff'][np.isfinite(df['max_abs_diff'].astype(float))] if len(df) else pd.Series(dtype=float)
        out[nm] = dict(rows=int(len(df)), passed=bool(len(df) and df['passed'].all()),
                       max_abs_diff=float(fin.max()) if len(fin) else None,
                       failed=df.loc[~df['passed'].astype(bool), 'key'].tolist()[:30] if len(df) else [])
        print(f'step 0 {nm}: {out[nm]["passed"]} {time.time() - t0:.0f} s', flush=True)
    rec = dict(part='step0', identities=out, recorded_only=list(STEP0_RECORDED_ONLY),
               identity_passed=all(v['passed'] for k, v in out.items() if k not in STEP0_RECORDED_ONLY), host=_host(),
               time=_now(), lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1))
    _write('step0.json', rec)
    provenance('step0', lock, commits)
    return rec


def require_step0(passed: bool = True) -> dict:
    """Step 0's record (step0.json); RuntimeError if step 0 has not run, or, with `passed` (the grid's gate, viki's
    runner), unless it records every identity passed. This module's later parts read it with `passed` False, so that a
    failed identity stops only the cells concerned (letter (k))."""
    p = results_dir() / 'step0.json'
    if not p.exists():
        raise RuntimeError('step 0 first (--part step0)')
    rec = json.loads(p.read_text())
    if passed:
        ids = rec.get('identities') or {}
        bad = [k for k, v in ids.items() if not (v or {}).get('passed') and k not in rec.get('recorded_only', [])]
        if not ids or bad or not rec.get('identity_passed'):
            raise RuntimeError(f'step 0 identities not all passed: {bad or "none recorded"}')
    return rec


# ---------------------------------------------------------------------------
# step 1: what a calyx can reach (no simulation)

STEP1_READINGS: Tuple[str, ...] = ('megamat/kc_soma', 'validation2/k', 'validation2/i', 'validation2/j', 'apl16/on',
                                    'apl16/off')


def step1_halves(reading: str) -> Dict[str, Optional[Tuple[int, ...]]]:
    """The halves step 1 reads a reading's error shares against: all the flies, and the six's and the APL16 somata's
    choice halves; sets i and j by their two recording groups (E151's)."""
    out: Dict[str, Optional[Tuple[int, ...]]] = {HALF_ALL: None}
    if reading in RELEASED_READINGS or reading in MEGAMAT_READINGS:
        out.update(halves(reading))
    elif reading in ('validation2/i', 'validation2/j'):
        from experiments import E151_validation2_other_flies as E151
        s = reading.split('/')[1]
        out.update({g: E151.group_indices(s, g) for g in ('tsub03', 'other')})
    return out


def _mean_view_T(reading: str) -> Dict[str, pd.DataFrame]:
    """E152's saved rows at a reading, all the flies' reading, the mean over T per name (name x entries per part)."""
    P = _p()
    t = P.table_of(reading)
    out = {}
    for q, df in t.model_parts.items():
        sel = (df.index.get_level_values('half') == HALF_ALL) & df.index.get_level_values('wiring').isin(list(T_WIRINGS))
        out[q] = df[sel].groupby(level='name').mean()
    return out


def odor_shares(reading: str, names: Sequence[str]) -> pd.DataFrame:
    """Per setting, half and strength part, each odor's share of the squared error of the mean view over T against the
    half's mean (a lead, rule 4)."""
    P = _p()
    t = P.table_of(reading)
    mv = _mean_view_T(reading)
    rows = []
    for h, idx in step1_halves(reading).items():
        for q in ('strength/rate', 'strength/mean'):
            F = t.fly_parts[q]
            mu = F.mean(axis=0) if idx is None else F.iloc[list(idx)].mean(axis=0)
            for n in names:
                if n not in mv[q].index:
                    continue
                d2 = (mv[q].loc[n, mu.index] - mu) ** 2
                tot = float(d2.sum())
                for o, v in d2.items():
                    rows.append(dict(reading=reading, setting=n, half=h, part=q, odor=o,
                                     share=float(v) / tot if tot > 0 else np.nan))
    return pd.DataFrame(rows)


def bound_odor_by_odor(reading: str, names: Sequence[str]) -> dict:
    """The saved settings taken odor by odor: per strength part and odor the entry (of the mean views over T) nearest
    the flies' mean; the composite's strength error against all the flies, the family's beside."""
    from experiments import E154_sharing_level_pattern as S
    P = _p()
    t = P.table_of(reading)
    mv = _mean_view_T(reading)
    comp, fam = {}, {}
    for q in t.fly_parts:
        if q not in mv:
            continue
        mu = t.fly_parts[q].mean(axis=0)
        x = mv[q].reindex([n for n in names if n in mv[q].index])
        if q.startswith('strength/'):
            pick = (x - mu).abs().idxmin(axis=0)
            comp[q] = pd.DataFrame([[float(x.loc[pick[o], o]) for o in x.columns]], columns=x.columns,
                                   index=pd.MultiIndex.from_tuples([('bound', 'common')], names=['name', 'wiring']))
        else:
            comp[q] = pd.DataFrame([x.loc['family'].to_numpy()], columns=x.columns,
                                   index=pd.MultiIndex.from_tuples([('bound', 'common')], names=['name', 'wiring']))
        fam[q] = pd.DataFrame([x.loc['family'].to_numpy()], columns=x.columns,
                              index=pd.MultiIndex.from_tuples([('family', 'common')], names=['name', 'wiring']))
    eb = S.part_split(t.fly_parts, comp, list(t.odors), None, True)
    ef = S.part_split(t.fly_parts, fam, list(t.odors), None, True)
    return dict(reading=reading, bound=float(eb['strength'].iloc[0]), family=float(ef['strength'].iloc[0]))


def slope(x: pd.Series, y: pd.Series) -> float:
    """The OLS slope of y on x over the entries both define."""
    d = pd.concat([x.rename('x'), y.rename('y')], axis=1).dropna()
    if len(d) < 2 or float(d['x'].var()) == 0.0:
        return float('nan')
    return float(np.polyfit(d['x'].to_numpy(dtype=float), d['y'].to_numpy(dtype=float), 1)[0])


def pearson(x: pd.Series, y: pd.Series) -> float:
    d = pd.concat([x.rename('x'), y.rename('y')], axis=1).dropna()
    return float(d['x'].corr(d['y'])) if len(d) > 2 else float('nan')


def n13_input_views(st: str, wirings: Sequence[str] = T_WIRINGS) -> Optional[Dict[str, pd.Series]]:
    """N13: at the APL16 somata the model's own input is the ORN stage of the family's APL16 runs (E90's part B) as
    E134 saved it in the archive (N13_FILES, on megamat's 12 odors), read as E156 reads megamat's (the ORN stage's
    criterion; the mean view over T); the same for APL on and off."""
    from data_prep import stage_population_data as D
    from experiments import E155_no_step_by_term as E
    from kcq import population_fit as PF
    od = list(E.step_odors(st))
    vs = []
    for w in wirings:
        p = N13_FILES[w]
        if not p.exists():
            return None
        pop = PF.Population.from_criterion(pd.read_parquet(p), float(D.CRITERIA['orn']), name=f'n13_{w}',
                                           named_units=True)
        vs.append(PF.population_views(pop, od, parts=['strength/rate', 'strength/mean']))
    return PF.mean_views(vs)


def model_input_of(st: str) -> Optional[Dict[str, pd.Series]]:
    """The model's own input at a step: E156's `model_input_views` where E156 has one, N13's at the APL16 somata."""
    from experiments import E156_yardstick_like_for_like as L
    if st in L.ORN_STEPS:
        return L.model_input_views(st)
    if st in ('orn->apl16/on', 'orn->apl16/off'):
        return n13_input_views(st)
    return None


def slopes(reading: str, names: Sequence[str]) -> pd.DataFrame:
    """N3 (the probe's definition, on the step's odors): the flies' strength/rate mean view (E155's reference) on the ORN
    recordings' strength/mean view (E155's yardstick views); a setting's strength/rate mean view over T, each wiring's
    rows restricted to the step's odors first (E155's `setting_views`), on the model's own input's strength/mean
    (`model_input_of`; 'not read' without one). Beside: a setting on the ORN recordings' entries, each fit's Pearson r,
    the flies' 5 to 95 % interval over the resamples of the flies (E155's draws), a setting's range over the T
    wirings."""
    from experiments import E155_no_step_by_term as E
    from experiments import E156_yardstick_like_for_like as L
    st = E155_STEP_OF[reading]
    ref = E.reference(st)
    yv = E.yardstick_views(st)
    x_orn = yv['strength/mean']
    W = L.down_weights(st, E.N_BOOT)
    means = ref.means_of(W)['strength/rate']
    cols = list(ref.mean['strength/rate'].index)
    boot = [slope(x_orn, pd.Series(means[i], index=cols)) for i in range(len(means))]
    rows = [dict(reading=reading, step=st, who='flies', slope=slope(x_orn, ref.mean['strength/rate']),
                 r=pearson(x_orn, ref.mean['strength/rate']), lo=float(np.nanpercentile(boot, 5)),
                 hi=float(np.nanpercentile(boot, 95)))]
    mi = model_input_of(st)
    for n in names:
        sv = E.setting_views(st, n)
        if sv is None:
            rows.append(dict(reading=reading, step=st, who=n, slope=np.nan, note='not read: no saved view on T'))
            continue
        y = sv['strength/rate']
        rec = dict(reading=reading, step=st, who=n, on_orn=slope(x_orn, y), r_on_orn=pearson(x_orn, y))
        if mi is None:
            rec.update(slope=np.nan, note='not read: no model input for the step')
        else:
            rec.update(slope=slope(mi['strength/mean'], y), r=pearson(mi['strength/mean'], y))
            per = []
            for w in T_WIRINGS:
                vw = E.setting_views(st, n, wirings=(w,))
                if vw is not None:
                    per.append(slope(mi['strength/mean'], vw['strength/rate']))
            if per:
                rec.update(lo=float(np.nanmin(per)), hi=float(np.nanmax(per)))
        rows.append(rec)
    return pd.DataFrame(rows)


def without_pea(reading: str, names: Sequence[str]) -> pd.DataFrame:
    """Each setting's strength error at a validation2 reading against all the flies, per T wiring and its mean, with
    PEA's entry and without it (E143's 'without', E152's `rows_errors` mode 'without')."""
    P = _p()
    od = [o for o in reading_odors(reading) if o != PEA]
    w = P.rows_errors(reading, list(reading_odors(reading)), HALF_ALL, ('strength',), 'own', list(names))
    wo = P.rows_errors(reading, od, HALF_ALL, ('strength',), 'without', list(names))
    rows = []
    for n in names:
        a = [float(w['strength'].get((n, x), np.nan)) for x in T_WIRINGS]
        b = [float(wo['strength'].get((n, x), np.nan)) for x in T_WIRINGS]
        rows.append(dict(reading=reading, setting=n, with_pea=float(np.mean(a)), without_pea=float(np.mean(b))))
    return pd.DataFrame(rows)


def part_step1() -> dict:
    lock = require_lock()
    require_step0(passed=False)
    commits = H.code_commits()
    from experiments import E150_heldout_panels_calyx as E150
    names = list(E150.SETTINGS)
    ent, shares, bounds, sl, wp = [], [], [], [], []
    for r in STEP1_READINGS:
        ent.append(entries_table(r))
        shares.append(odor_shares(r, names))
        bounds.append(bound_odor_by_odor(r, names))
        sl.append(slopes(r, names))
        if r.startswith('validation2/'):
            wp.append(without_pea(r, names))
    e = pd.concat(ent, ignore_index=True)
    e.insert(0, 'key', [_key('entry', a, b) for a, b in zip(e['reading'], e['odor'])])
    s = pd.concat(shares, ignore_index=True)
    s.insert(0, 'key', [_key('share', a, b, c, d, f) for a, b, c, d, f in
                        zip(s['reading'], s['setting'], s['half'], s['part'], s['odor'])])
    b = pd.DataFrame(bounds)
    b.insert(0, 'key', [_key('bound', x) for x in b['reading']])
    lsl = pd.concat(sl, ignore_index=True)
    lsl.insert(0, 'key', [_key('slope', a, b) for a, b in zip(lsl['reading'], lsl['who'])])
    w = pd.concat(wp, ignore_index=True)
    w.insert(0, 'key', [_key('without_pea', a, b) for a, b in zip(w['reading'], w['setting'])])
    for df, nm in ((e, 'step1_entries.csv'), (s, 'step1_shares.csv'), (b, 'step1_bounds.csv'),
                   (lsl, 'step1_slopes.csv'), (w, 'step1_without_pea.csv')):
        _write_csv(df, nm)
    rec = dict(part='step1', readings=list(STEP1_READINGS), n_settings=len(names), host=_host(), time=_now(),
               lock_sha256=lock.get('sha256'))
    _write('step1.json', rec)
    provenance('step1', lock, commits)
    return rec


# ---------------------------------------------------------------------------
# step 4: the grid under each loss (waits on all 24 cells)

def cells_read() -> Dict[str, bool]:
    """Whether each cell (and A1) has its views at every reading."""
    return {n: all(views_path(r, n).exists() for r in ALL_READINGS) for n in [c.name for c in CELLS] + ['A1']}


MIN_AVAILABLE_GB = 10.0


def mem_available_gb() -> float:
    """MemAvailable of /proc/meminfo, in GB (inf where unreadable)."""
    try:
        for line in Path('/proc/meminfo').read_text().splitlines():
            if line.startswith('MemAvailable:'):
                return float(line.split()[1]) / 1024.0 ** 2
    except OSError:
        pass
    return float('inf')


def wait_for_memory(min_gb: float = MIN_AVAILABLE_GB, poll: float = 60.0) -> float:
    """Waits until MemAvailable is above `min_gb` (other lanes run beside on a shared host); returns it."""
    while True:
        a = mem_available_gb()
        if a > min_gb:
            return a
        print(f'views: MemAvailable {a:.1f} GB, waiting for {min_gb:g} GB', flush=True)
        time.sleep(poll)


def part_views() -> dict:
    """Reads every cell whose runs are all in (the saved through `saved_runs`, the new through viki's runner) into this
    experiment's views; a cell whose views exist is not read again."""
    require_lock()
    done = cells_read()
    rec = {}
    for c in CELLS:
        if done.get(c.name):
            rec[c.name] = 'read before'
            continue
        runs = {inp: cell_runs(c, inp, WIRINGS) for inp in INPUTS}
        if not all(len(v) == len(WIRINGS) for v in runs.values()):
            rec[c.name] = 'waits: ' + ', '.join(f'{k} {len(v)}/8' for k, v in runs.items())
            continue
        a = wait_for_memory()
        t0 = time.time()
        read_cell(c.name, runs)
        rec[c.name] = 'read'
        print(f'views: {c.name} read in {time.time() - t0:.0f} s (MemAvailable {a:.1f} GB before)', flush=True)
    return rec


def joint_splits() -> List[dict]:
    """Rule 2's joint splits (ruling N4): E143's 200 megamat joint splits and its E136 split (the 201st, marked), each
    with the six's split j mod 10 (E151's `set_splits('k')`; the 201st the choice's recording groups) and E134's paired
    split j of the APL16 recordings (the 201st split 0, the choice's): per split, per reading, (half a, half b) as
    ('rows', row name, indices) for this module's `row_errors` (megamat read once, ruling N11)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E151_validation2_other_flies as E151
    key = ('joint_splits',)
    if key in _C:
        return _C[key]
    sizes = {r.split('/')[1]: len(reading_flies(r)) for r in MEGAMAT_READINGS}
    js = E143m.joint_splits(sizes)
    k_splits = E151.set_splits('k')
    ap = apl16_paired_splits()
    out = []
    for row in js.to_dict('records'):
        j = int(row['joint'])
        own = bool(row['e136'])
        sp: Dict[str, Tuple[tuple, tuple]] = {}
        for r in MEGAMAT_READINGS:
            st = r.split('/')[1]
            a, b = E143m.stage_splits(sizes[st])[int(row[st])]
            sp[r] = (('rows', HALF_ALL, tuple(a)), ('rows', HALF_ALL, tuple(b)))
        if own:
            ha, hb = halves('validation2/k')['a'], halves('validation2/k')['b']
        else:
            ha, hb = k_splits[j % len(k_splits)]
        sp['validation2/k'] = (('rows', sub_name(ha), tuple(ha)), ('rows', sub_name(hb), tuple(hb)))
        jj = 0 if own else j
        for r in APL16_READINGS:
            a, b = ap[jj][r]
            sp[r] = (('rows', apl16_half(jj, 'a'), tuple(a)), ('rows', apl16_half(jj, 'b'), tuple(b)))
        out.append(dict(joint=j, own=own, splits=sp))
    _C[key] = out
    return out


RULE2_FORMS: Tuple[str, ...] = ('joint', 'megamat', 'six', 'apl16')


def rule2(gate: str, wirings: Sequence[str], names: Sequence[str], forms: Sequence[str] = RULE2_FORMS,
          megamat_mode: str = 'once') -> pd.DataFrame:
    """Per joint split and form, ρ over the cells `names` between the loss against half a and against half b on
    `wirings` (the wirings' mean views, ruling N12): megamat read once on E143's joint splits, the six's and the APL16
    halves by their own reading (ruling N11)."""
    from scipy.stats import spearmanr
    rows = []
    for js in joint_splits():
        L = {}
        for hi in (0, 1):
            errs = {}
            for r in READINGS:
                h = js['splits'][r][hi]
                mode = megamat_mode if r in MEGAMAT_READINGS else 'own'
                if r in MEGAMAT_READINGS and mode == 'own':
                    h = ('rows', sub_name(h[2]), h[2])
                v = gate_values(r, gate, h, mode=mode, common=list(wirings))
                errs[r] = v.droplevel('wiring')
            L[hi] = {f: frame_losses(errs, f).reindex(list(names)) for f in forms}
        for f in forms:
            a, b = L[0][f], L[1][f]
            ok = a.notna() & b.notna()
            rho = float(spearmanr(a[ok], b[ok]).correlation) if ok.sum() > 2 else np.nan
            rows.append(dict(joint=js['joint'], own=js['own'], form=f, rho=rho, n_cells=int(ok.sum())))
    return pd.DataFrame(rows)


def rule2_summary(df: pd.DataFrame) -> Dict[str, dict]:
    """Per form, `consistency`'s statistics over the 200 joint splits (the 201st, the choice's own, beside)."""
    out = {}
    for f, g in df.groupby('form', sort=False):
        x = g[~g['own'].astype(bool)]['rho']
        own = g[g['own'].astype(bool)]['rho']
        med, least = float(x.median()), float(x.min())
        p5 = float(np.percentile(x.dropna(), LEAST_PERCENTILE)) if x.notna().any() else np.nan
        out[f] = dict(n_splits=int(len(x)), median=med, least=least, p5=p5, own=float(own.iloc[0]) if len(own) else None,
                      decides=bool(med >= CONSISTENT_MEDIAN and least >= CONSISTENT_MIN),
                      decides_p5=bool(med >= CONSISTENT_MEDIAN and p5 >= CONSISTENT_MIN))
    return out


# ---------------------------------------------------------------------------
# N11's fallback: megamat's halves by their own reading (E136's way)

def fallback_views_path(reading: str, name: str) -> Path:
    """The fallback halves' views of a cell at a megamat reading (beside its main views, in the same folder, so that
    `table` reads them; halves already in the main views are not written again)."""
    return _views_dir() / f"{reading.replace('/', '_')}__{name.replace(':', '__')}__fallback.parquet"


def megamat_all_halves(reading: str) -> Dict[str, Tuple[int, ...]]:
    """Every half of every split of a megamat stage's flies (E143's `stage_splits`: 35, 10, 3, 3 splits), by sub name:
    the superset of the halves of any 20 fallback joint splits."""
    from experiments import E143_megamat_fly_sampling as E143m
    out = {}
    for a, b in E143m.stage_splits(len(reading_flies(reading))):
        for h in (a, b):
            out[sub_name(h)] = tuple(sorted(int(i) for i in h))
    return out


def read_megamat_fallback(name: str, runs: Mapping[str, object]) -> Dict[str, pd.DataFrame]:
    """A cell's megamat runs read by every half of every stage split, each by its own reading (E148's `read_views`,
    E136's way), as wide rows; the halves already in the main views (all the flies, E136's two halves) left out."""
    from experiments import E148_megamat_other_views as E148
    rd = {r.split('/')[1]: {'all': tuple(range(len(reading_flies(r)))), **megamat_all_halves(r)}
          for r in MEGAMAT_READINGS}
    long = E148.read_views(runs, name, readings=rd)
    out = {}
    for r in MEGAMAT_READINGS:
        main = {HALF_ALL, *(sub_name(h) for h in halves(r).values())}
        x = long[(long['stage'] == r.split('/')[1]) & ~long['reading'].isin(list(main))]
        x = x.assign(col=x['part'].astype(str) + ':' + x['entry'].astype(str))
        out[r] = x.pivot_table(index=['name', 'wiring', 'reading'], columns='col', values='value', aggfunc='first',
                               observed=True).reset_index().rename(columns={'reading': 'half'})
    return out


def fallback_read(names: Sequence[str]) -> Dict[str, str]:
    """Reads the fallback halves of `names` (their megamat runs on all eight wirings), waiting for MemAvailable before
    each cell; a cell whose fallback views exist is not read again."""
    import os
    rec = {}
    for n in names:
        if all(fallback_views_path(r, n).exists() for r in MEGAMAT_READINGS):
            rec[n] = 'read before'
            continue
        runs = cell_runs(cell(n), 'megamat', WIRINGS)
        if len(runs) != len(WIRINGS):
            rec[n] = f'waits: megamat {len(runs)}/8'
            continue
        a = wait_for_memory()
        t0 = time.time()
        for r, df in read_megamat_fallback(n, runs).items():
            p = fallback_views_path(r, n)
            tmp = p.with_name(f'.{p.name}.{_host()}.{os.getpid()}.tmp')
            df.to_parquet(tmp, index=False)
            os.replace(tmp, p)
        rec[n] = f'read in {time.time() - t0:.0f} s'
        print(f'fallback: {n} read in {time.time() - t0:.0f} s (MemAvailable {a:.1f} GB before)', flush=True)
    _C.clear()                                  # the tables are read again with the fallback halves
    return rec


def rule2_names() -> List[str]:
    """The cells rule 2 reads: all 24 less any with a read not held (N7)."""
    names = [c.name for c in CELLS]
    unheld = []
    for c in CELLS:
        if c.saved is None:
            if any(cell_held(c, i, w) is False for i in INPUTS for w in WIRINGS):
                unheld.append(c.name)
        elif any(not h for (i, w), h in saved_held(c.saved).items() if w in WIRINGS):
            unheld.append(c.name)
    return [n for n in names if n not in unheld]


def part_fallback() -> dict:
    """N11's fallback halves read for the cells rule 2 reads (step 4 waits on the planner's answer before using them)."""
    lock = require_lock()
    require_step0(passed=False)
    commits = H.code_commits()
    t0 = time.time()
    names = rule2_names()
    rec = dict(part='fallback', names=names, read=fallback_read(names), seconds=round(time.time() - t0, 1),
               host=_host(), time=_now(), lock_sha256=lock.get('sha256'))
    _write('fallback.json', rec)
    provenance('fallback', lock, commits)
    return rec


def fallback_joint_splits() -> List[dict]:
    """The 20 fallback joint splits (ruling 'N11_fallback_splits'), with the six's and APL16 partners
    ('N11_fallback_partners'), in `joint_splits`' form (megamat's halves named by their sub names, read by their own
    reading)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E151_validation2_other_flies as E151
    rule, partners = ruled('N11_fallback_splits'), ruled('N11_fallback_partners')
    sizes = {r.split('/')[1]: len(reading_flies(r)) for r in MEGAMAT_READINGS}
    if rule == 'own_draw':
        js = E143m.joint_splits(sizes, E143m.N_FALLBACK, E143m.FALLBACK_SEED)
        js = js[~js['e136'].astype(bool)]
    elif rule == 'first_20':
        js = E143m.joint_splits(sizes)
        js = js[~js['e136'].astype(bool)].head(E143m.N_FALLBACK)
    else:
        raise ValueError(f'N11_fallback_splits {rule!r}')
    k_splits, ap = E151.set_splits('k'), apl16_paired_splits()
    out = []
    for i, row in enumerate(js.to_dict('records')):
        sp: Dict[str, Tuple[tuple, tuple]] = {}
        for r in MEGAMAT_READINGS:
            st = r.split('/')[1]
            a, b = E143m.stage_splits(sizes[st])[int(row[st])]
            sp[r] = (('rows', sub_name(a), tuple(a)), ('rows', sub_name(b), tuple(b)))
        if partners == 'j':
            ha, hb = k_splits[i % len(k_splits)]
            jj = i
        elif partners == 'choice':
            ha, hb = halves('validation2/k')['a'], halves('validation2/k')['b']
            jj = 0
        else:
            raise ValueError(f'N11_fallback_partners {partners!r}')
        sp['validation2/k'] = (('rows', sub_name(ha), tuple(ha)), ('rows', sub_name(hb), tuple(hb)))
        for r in APL16_READINGS:
            a, b = ap[jj][r]
            sp[r] = (('rows', apl16_half(jj, 'a'), tuple(a)), ('rows', apl16_half(jj, 'b'), tuple(b)))
        out.append(dict(joint=i, own=False, splits=sp))
    return out


def fallback_modes(check: pd.DataFrame, names: Sequence[str]) -> Dict[Tuple[str, str], str]:
    """Per (cell, half 'a' / 'b'), megamat's reading in rule 2 after a miss: 'own' or 'once', by the planner's answer
    ('N11_guard_scope': 'all' every cell own once any cell misses, 'missed' only the cells that missed;
    'N11_guard_halves': 'either' a miss on one half sends both, 'per_half' only the half that missed)."""
    scope, hv = ruled('N11_guard_scope'), ruled('N11_guard_halves')
    miss = check[~check['passed'].astype(bool)]
    out = {}
    for n in names:
        for h in ('a', 'b'):
            if scope == 'all':
                hit = len(miss) > 0 if hv == 'either' else bool((miss['half'] == h).any())
            elif scope == 'missed':
                mc = miss[miss['cell'] == n]
                hit = len(mc) > 0 if hv == 'either' else bool((mc['half'] == h).any())
            else:
                raise ValueError(f'N11_guard_scope {scope!r}')
            out[(n, h)] = 'own' if hit else 'once'
    return out


def rule2_fallback(gate: str, wirings: Sequence[str], names: Sequence[str], modes: Mapping[Tuple[str, str], str],
                   forms: Sequence[str] = RULE2_FORMS) -> pd.DataFrame:
    """Rule 2 on the 20 fallback joint splits: megamat's term per cell and half by its own reading or read once
    (`fallback_modes`), the six's and APL16 halves by their own reading (N11)."""
    from scipy.stats import spearmanr
    rows = []
    for js in fallback_joint_splits():
        L = {}
        for hi, hname in ((0, 'a'), (1, 'b')):
            errs = {}
            for r in READINGS:
                spec = js['splits'][r][hi]
                if r in MEGAMAT_READINGS:
                    own = gate_values(r, gate, spec, mode='own', common=list(wirings)).droplevel('wiring')
                    once = gate_values(r, gate, ('rows', HALF_ALL, spec[2]), mode='once',
                                       common=list(wirings)).droplevel('wiring')
                    errs[r] = pd.Series({n: (own if modes[(n, hname)] == 'own' else once).get(n, np.nan)
                                         for n in names})
                else:
                    errs[r] = gate_values(r, gate, spec, mode='own', common=list(wirings)).droplevel('wiring')
            L[hi] = {f: frame_losses(errs, f).reindex(list(names)) for f in forms}
        for f in forms:
            a, b = L[0][f], L[1][f]
            ok = a.notna() & b.notna()
            rho = float(spearmanr(a[ok], b[ok]).correlation) if ok.sum() > 2 else np.nan
            rows.append(dict(joint=js['joint'], own=False, form=f, rho=rho, n_cells=int(ok.sum())))
    return pd.DataFrame(rows)


def megamat_once_check(names: Sequence[str]) -> pd.DataFrame:
    """N11's guard: per cell and side, megamat's stage error on strength read once against E136's halves within
    E143's CHECK_TOL of their own reading (on each side's wirings, the wirings' mean views)."""
    from experiments import E143_megamat_fly_sampling as E143m
    rows = []
    for side, s in CHOICE_SIDES.items():
        for h in ('a', 'b'):
            once = {r: gate_values(r, 'strength', h, mode='once', common=list(s['fit_wirings'])).droplevel('wiring')
                    for r in MEGAMAT_READINGS}
            own = {r: gate_values(r, 'strength', h, mode='own', common=list(s['fit_wirings'])).droplevel('wiring')
                   for r in MEGAMAT_READINGS}
            mo, mw = megamat_values(once), megamat_values(own)
            for n in names:
                d = abs(float(mo.get(n, np.nan)) - float(mw.get(n, np.nan)))
                rows.append(dict(key=_key('once_check', side, h, n), side=side, half=h, cell=n, once=mo.get(n),
                                 own=mw.get(n), diff=d, passed=bool(d <= E143m.CHECK_TOL)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# step 4: no class (D9), "stands" (N5), the six's letters, one odor left out (N10)

def saved_held(setting: str) -> Dict[Tuple[str, str], bool]:
    """A saved cell's reads' held flags per (input, wiring) from its experiment's reads (E150's `is_held`); the family's
    E134 / E90 runs are held by construction (none listed)."""
    from experiments import E150_heldout_panels_calyx as E150
    if setting == 'family' or ':' not in setting:
        return {}
    exp, variant = setting.split(':', 1)
    d = {'E139': H.shared_dir() / 'results' / 'E139_normalization_ladder',
         'E141': H.shared_dir() / 'results' / 'E141_kckc_rise_forms'}[exp]
    fs = [pd.read_csv(f) for f in sorted(d.glob('reads_*.csv'))]
    x = pd.concat(fs, ignore_index=True, sort=False)
    x = x[x['variant'].astype(str) == variant]
    return {(str(r['panel']), str(r['wiring'])): bool(E150.is_held(r)) for r in x.to_dict('records')}


def realism_of_cell(c: Cell) -> Dict[str, str]:
    """Per wiring, the realism flag of the cell's APL16 read (E136's `apl16_realism`, '' inside every band)."""
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    out = {}
    for w, run in cell_runs(c, 'apl16', WIRINGS).items():
        o = {k: run.conditions[k]['responses'] for k in R.CONDITIONS}
        f = F.apl16_realism(o['on'], o['off'])['realism_flag']
        out[w] = f if isinstance(f, str) else ''
    return out


def no_class() -> Dict[str, List[str]]:
    """D9 (ruled): the cells without a class and why: a band left on any of its eight wirings where the family is inside,
    or any read not held."""
    fam = realism_of_cell(cell(FAMILY_CELL))
    out = {}
    for c in CELLS:
        reasons = []
        flags = realism_of_cell(c)
        left = [w for w in WIRINGS if flags.get(w) and not fam.get(w)]
        if left:
            reasons.append('leaves a band on ' + ', '.join(left))
        if c.saved is None:
            un = [f'{i}/{w}' for i in INPUTS for w in WIRINGS if cell_held(c, i, w) is False]
        else:
            un = [f'{i}/{w}' for (i, w), h in saved_held(c.saved).items() if not h and w in WIRINGS]
        if un:
            reasons.append('not held: ' + ', '.join(un))
        if reasons:
            out[c.name] = reasons
    return out


def _class_values(name: str, side: str, gate: str, ref_means: Mapping[str, Mapping[str, np.ndarray]]
                  ) -> Dict[str, Dict[str, Dict[str, float]]]:
    """`side_values` for the cell and the family on the read wirings, every reading against given flies' means (one
    resample: per reading, per part, the entries' mean), read once from the 'all' rows."""
    s = CHOICE_SIDES[side]
    out: Dict[str, Dict[str, Dict[str, float]]] = {}
    for r in ALL_READINGS:
        t = table(r)
        sel = (t.rows.get_level_values('half') == HALF_ALL) & t.rows.get_level_values('name').isin([name, FAMILY_CELL])
        mp = {q: df[sel].set_axis(df[sel].index.droplevel('half'), axis=0) for q, df in t.model_parts.items()}
        mp = {q: df[df.index.get_level_values('wiring').isin(list(s['read_wirings']))] for q, df in mp.items()}
        e = _errors_against(t, mp, ref_means[r], gate, r)
        d: Dict[str, Dict[str, float]] = {}
        for (n, w), x in e.items():
            d.setdefault(n, {})[w] = float(x)
        out[r] = d
    st: Dict[str, Dict[str, float]] = {}
    for n in out[MEGAMAT_READINGS[0]]:
        for w in s['read_wirings']:
            try:
                st.setdefault(n, {})[w] = megamat_term({r: out[r][n][w] for r in MEGAMAT_READINGS})
            except KeyError:
                pass
    out['stage'] = st
    return out


def _errors_against(t, mp: Mapping[str, pd.DataFrame], means: Mapping[str, np.ndarray], gate: str,
                    reading: str) -> pd.Series:
    """Each row's error under a gate (or 'all') against given flies' means, in all the flies' one-fly units (E152's
    `part_view` and E154's split with the mean replaced)."""
    from experiments import E155_no_step_by_term as E
    from kcq import population_fit as PF
    per: Dict[str, np.ndarray] = {}
    pat = []
    for q, F in t.fly_parts.items():
        if q not in mp:
            continue
        A = F.to_numpy(dtype=float)
        unit = PF._one_fly_unit(A)
        mu = np.asarray(means[q], dtype=float)
        M = mp[q].reindex(columns=F.columns).to_numpy(dtype=float)
        D = M - mu[None, :]
        ok = np.isfinite(D)
        per[q] = np.sqrt(np.where(ok, D ** 2, 0.0).sum(axis=1) / np.maximum(ok.sum(axis=1), 1)) / unit
        if q.startswith('sharing/'):
            pat.append(E.split_rows(M, mu[None, :], unit)['pattern'] ** 2)
    idx = next(iter(mp.values())).index

    def view(v):
        qs = [q for q in per if q.startswith(f'{v}/')]
        return np.sqrt(np.mean([per[q] ** 2 for q in qs], axis=0)) if qs else None
    strength = view('strength')
    if gate == 'strength':
        return pd.Series(strength, index=idx)
    if gate == 'strength_pattern':
        pattern = np.sqrt(np.mean(pat, axis=0))
        return pd.Series(np.sqrt((strength ** 2 + pattern ** 2) / 2.0), index=idx)
    vs = [view(v) for v in ('strength', 'sharing', 'breadth') + (('matrix',) if reading == 'megamat/pn_dendrite'
                                                                 else ())]
    vs = [v for v in vs if v is not None]
    return pd.Series(np.sqrt(np.mean([v ** 2 for v in vs], axis=0)), index=idx)


STAND_KEYS: Dict[str, str] = {**{r: f"{r.split('/')[1]}/megamat/on" for r in MEGAMAT_READINGS},
                              'validation2/k': 'validation2/validation2/on', 'cmix': 'mixtures/cmix/on',
                              'apl16/on': 'apl16/apl16/on', 'apl16/off': 'apl16/apl16/off',
                              'kmix': 'mixtures/kmix/on'}


def resample_means(n_boot: int = 1000) -> List[Dict[str, Dict[str, np.ndarray]]]:
    """N5: E143's draws of every megamat stage and held-out panel on one index (`resamples` at its seed), E155's seeded
    draws for sets i and j; per resample, per reading, per part the resampled flies' mean."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E155_no_step_by_term as E
    lock = E143m.require_lock()
    dr = E143m.resamples(lock, n_boot)
    out: List[Dict[str, Dict[str, np.ndarray]]] = [dict() for _ in range(n_boot)]
    for r in ALL_READINGS:
        t = table(r)
        if r in STAND_KEYS:
            fl = E143m.lock_flies(lock, STAND_KEYS[r])
            if [str(f) for f in fl] != [str(f) for f in t.flies]:
                raise RuntimeError(f"{r}: E143's flies {fl} are not the table's {t.flies}")
            d = dr[STAND_KEYS[r]][:n_boot]
        else:
            d = E.draws_of(r, n_boot)
        W = E143m.boot_weights(len(t.flies), d)
        for q, F in t.fly_parts.items():
            A = F.to_numpy(dtype=float)
            fin = np.isfinite(A)
            with np.errstate(invalid='ignore', divide='ignore'):
                mu = (W @ np.where(fin, A, 0.0)) / (W @ fin.astype(float))
            for b in range(n_boot):
                out[b].setdefault(r, {})[q] = mu[b]
    return out


def stands(name: str, side: str, gate: str, record: str, control_fall: float, n_boot: int = 1000) -> dict:
    """N5: the chosen cell's class recomputed on every resample (read once against all the resampled flies; the spreads,
    the bar's floor and the control fall as scored); "stands" on 0.8 or more."""
    s = CHOICE_SIDES[side]
    sp, gsp = family_spreads(side, gate), family_spreads(side, 'all')
    same = []
    for means in resample_means(n_boot):
        vals = _class_values(name, side, gate, means)
        gvals = _class_values(name, side, 'all', means)
        cls = _class_from(name, s['read_wirings'], vals, gvals, sp, gsp, control_fall)
        same.append(cls == record)
    share = float(np.mean(same))
    return dict(share=share, stands=bool(share >= STANDS_SHARE), n=len(same))


STANDS_SHARE = 0.8


def _class_from(name, wir, vals, gvals, sp, gsp, control_fall) -> str:
    fam = FAMILY_CELL
    cmp = {k: compare(vals[k].get(name, {}), vals[k].get(fam, {}), sp.get(k, np.nan), wir) for k in vals}
    gcmp = {k: compare(gvals[k].get(name, {}), gvals[k].get(fam, {}), gsp.get(k, np.nan), wir) for k in gvals}
    m = cmp['stage']
    if not m.get('complete'):
        return 'no class'
    fall = -float(m['change'])
    improves = bool(fall > 2.0 * m['se'] and fall > control_fall)
    worse = lambda k: bool(cmp[k].get('worse_than_spread') or gcmp[k].get('worse_than_spread'))  # noqa: E731
    stage_worse = [r for r in MEGAMAT_READINGS if cmp[r].get('worse_than_spread')]
    guard_worse = [r for r in MEGAMAT_READINGS if gcmp[r].get('worse_than_spread')]
    released_worse = [r for r in RELEASED_READINGS if worse(r)]
    sets_worse = [r for r in ('validation2/i', 'validation2/j') if worse(r)]
    mix_worse = [r for r in ('cmix',) if worse(r)]
    if not improves:
        return 'does not improve'
    if stage_worse:
        return "one stage at another's cost"
    if guard_worse:
        return "strength at another view's cost"
    if not released_worse and not sets_worse and not mix_worse:
        return 'holds'
    if not released_worse and sets_worse and not mix_worse:
        return "the six's alone"
    return 'megamat only'


def six_mean_view(name: str) -> Dict[str, pd.Series]:
    """A cell's mean view over T at the six (all the flies' reading, every part)."""
    t = table('validation2/k')
    out = {}
    for q, df in t.model_parts.items():
        sel = (df.index.get_level_values('half') == HALF_ALL) & (df.index.get_level_values('name') == name) & \
            df.index.get_level_values('wiring').isin(list(T_WIRINGS))
        out[q] = df[sel].mean(axis=0)
    return out


def six_letters(classed: Sequence[str]) -> dict:
    """(f), (g) and (h) at the six: each classed cell's mean view over T against the ORN recordings as scored (E155's
    yardstick) and against the model's own input (E156's), by E156's pairing (E155's ruled resampling); PEA's
    strength/rate entry at every one of the 24 cells against half the flies' value."""
    from experiments import E155_no_step_by_term as E
    from experiments import E156_yardstick_like_for_like as L
    st = 'orn->validation2/k'
    ya, own = E.yardstick_views(st), L.model_input_views(st)
    rows = []
    for n in [c.name for c in CELLS]:
        v = six_mean_view(n)
        ps, po = L.pair(v, ya, st), L.pair(v, own, st)
        rows.append(dict(cell=n, classed=n in set(classed), **{f'scored:{c}': ps[f'{c}:cls'] for c in CLASS_TERMS},
                         **{f'own:{c}': po[f'{c}:cls'] for c in CLASS_TERMS},
                         **{f'value:{c}': ps[f'{c}:a'] for c in CLASS_TERMS}, pea=float(v['strength/rate'].get(PEA))))
    df = pd.DataFrame(rows)
    df.insert(0, 'key', [_key('six', n) for n in df['cell']])
    cl = df[df['classed']]
    near = 'nearer than no step'
    f = bool(not (cl['scored:strength'] == near).any() and not (cl['own:strength'] == near).any())
    g_cells = [c.name for c in CELLS if abs(c.pn_inhadd - 314.0) < 1e-9 and c.kckc > 1.0]
    g_own = bool(all(df.set_index('cell').loc[n, 'own:pattern'] == near for n in g_cells))
    g_scored = bool(not (cl['scored:pattern'] == near).any())
    flies_pea = float(table('validation2/k').fly_parts['strength/rate'][PEA].mean())
    h = bool((df['pea'] < 0.5 * flies_pea).all())
    return dict(table=df, f=f, g_own=g_own, g_scored=g_scored, g_cells=g_cells, h_cells=h, flies_pea=flies_pea)


def leave_one_odor_out(gate: str, classed: Sequence[str], record: Mapping[str, dict]) -> pd.DataFrame:
    """N10 (E152's rule), leads: one odor out of one panel at a time (megamat's four stages together, the APL16 panel's
    two conditions together, the six alone), in the part's own view from the saved parts; each side's choice made
    again and named where it turns."""
    from experiments import E154_sharing_level_pattern as S
    units = {'megamat': MEGAMAT_READINGS, 'apl16': APL16_READINGS, 'six': ('validation2/k',)}
    rows = []
    for unit, rs in units.items():
        for o in reading_odors(rs[0]):
            for side, s in CHOICE_SIDES.items():
                errs = {}
                for r in READINGS:
                    h = s['fit_half']
                    if r in rs and o in reading_odors(r):
                        t = table(r)
                        od = [x for x in t.odors if x != o]
                        sel = t.rows.get_level_values('half') == half_name(r, h)
                        mp = {q: df[sel].set_axis(df[sel].index.droplevel('half'), axis=0) for q, df in
                              t.model_parts.items()}
                        mp = {q: (df[df.index.get_level_values('wiring').isin(list(s['fit_wirings']))]
                                  .groupby(level='name', sort=False).mean()) for q, df in mp.items()}
                        mp = {q: df.assign(wiring='common').set_index('wiring', append=True) for q, df in mp.items()}
                        e = S.gate_error(S.part_split(t.fly_parts, mp, od, half_weights(r, h), False), gate)
                        errs[r] = e.droplevel('wiring')
                    else:
                        errs[r] = gate_values(r, gate, h, common=list(s['fit_wirings'])).droplevel('wiring')
                ch = choose(frame_losses(errs).reindex(list(classed)))
                rows.append(dict(key=_key('loo', gate, unit, o, side), gate=gate, unit=unit, odor=o, side=side,
                                 cell=ch['cell'], record=record.get(side, {}).get('cell'),
                                 turns=bool(ch['cell'] != record.get(side, {}).get('cell'))))
    return pd.DataFrame(rows)


def part_step4() -> dict:
    """Step 4 (once all 24 cells are read): rule 2 per gate (S and T each, all eight beside, each term beside); the two
    choices per loss over the cells that keep a class (N7), the control choices, the classes where read, the
    determination of each factor, "stands" (N5), the six's letters, one odor left out (leads), the letters."""
    lock = require_lock()
    s0 = require_step0(passed=False)
    commits = H.code_commits()
    t0 = time.time()
    done = cells_read()
    missing = [n for n, ok in done.items() if not ok and n != 'A1']
    if missing:
        rec = dict(part='step4', waits=f'cells not read: {missing}', time=_now(), host=_host())
        _write('step4.json', rec)
        return rec
    names = [c.name for c in CELLS]
    nc = no_class()
    unheld = [n for n, rs in nc.items() if any(x.startswith('not held') for x in rs)]
    classed = [n for n in names if n not in nc]
    r2_names = [n for n in names if n not in unheld]
    print(f'step 4: no class {sorted(nc)} {time.time() - t0:.0f} s', flush=True)
    check = megamat_once_check(r2_names)
    _write_csv(check, 'step4_once_check.csv')
    fallback = not bool(check['passed'].all())
    modes = fallback_modes(check, r2_names) if fallback else None
    r2rows, r2 = [], {}
    readings_r2 = [('record', None)] + ([('own200', 'own'), ('once200', 'once')] if fallback else [])
    for gate in GATES:
        for side_w, wir in (('S', S_WIRINGS), ('T', T_WIRINGS), ('all8', WIRINGS)):
            for rname, mm in readings_r2:
                if rname == 'record':
                    df = rule2_fallback(gate, wir, r2_names, modes) if fallback else rule2(gate, wir, r2_names)
                else:
                    df = rule2(gate, wir, r2_names, megamat_mode=mm)
                r2rows.append(df.assign(gate=gate, wirings=side_w, reading=rname))
                r2[(gate, side_w, rname)] = rule2_summary(df)
        print(f'step 4: rule 2 {gate} {time.time() - t0:.0f} s', flush=True)
    r2df = pd.concat(r2rows, ignore_index=True)
    r2df.insert(0, 'key', [_key('rule2', g, w, rr, f, j) for g, w, rr, f, j in
                           zip(r2df['gate'], r2df['wirings'], r2df['reading'], r2df['form'], r2df['joint'])])
    _write_csv(r2df, 'step4_rule2.csv')
    dec = lambda g, rr: bool(r2[(g, 'S', rr)]['joint']['decides'] and r2[(g, 'T', rr)]['joint']['decides'])  # noqa
    decides = {g: dec(g, 'record') for g in GATES}
    near_ties_r2 = {g: {rr: dec(g, rr) for rr, _ in readings_r2 if rr != 'record' and dec(g, rr) != decides[g]}
                    for g in GATES}
    pg = pattern_spread_guard()
    _write_csv(pg, 'step4_pattern_spread_guard.csv')
    if not pg['passed'].all():
        raise RuntimeError(f"the pattern side's spreads do not return E154's step 3 values: "
                           f"{pg.loc[~pg['passed'], 'key'].tolist()}")
    choices, classes, dets = [], [], []
    rec_choice: Dict[str, Dict[str, dict]] = {}
    for gate in GATES:
        for form in FORMS:
            for side in CHOICE_SIDES:
                fit = side_losses(side, gate, form)
                ch = choose(fit, classed)
                ch_all = choose(fit)
                cc = control_choice(side, gate, classed, form)
                read = side_losses(side, gate, form, fit=False)
                row = dict(gate=gate, form=form, side=side, cell=ch['cell'], loss=ch['loss'], ties=ch['ties'],
                           lowest_all24=ch_all['cell'], control_cell=cc['cell'], control_fall=cc['fall'],
                           at_end=at_end(ch['cell']) if ch['cell'] else None)
                choices.append(row)
                if form == 'joint':
                    rec_choice.setdefault(gate, {})[side] = dict(row, read_losses=read)
                    if ch['cell']:
                        cl = classify_choice(ch['cell'], side, gate, cc['fall'], list(nc))
                        classes.append(dict(gate=gate, side=side, cell=ch['cell'], cls=cl['cls'],
                                            wording=wording(cl['cls'], gate), fall=cl.get('fall'), bar=cl.get('bar'),
                                            control_fall=cc['fall'], released_worse=cl.get('released_worse'),
                                            sets_worse=cl.get('sets_worse'), mix_worse=cl.get('mix_worse'),
                                            stage_worse=cl.get('stage_worse'), guard_worse=cl.get('guard_worse')))
        print(f'step 4: choices {gate} {time.time() - t0:.0f} s', flush=True)
        chs = {side: rec_choice[gate][side]['cell'] for side in CHOICE_SIDES}
        rl = {side: rec_choice[gate][side]['read_losses'] for side in CHOICE_SIDES}
        for f in GRID_STEP:
            d = determined(chs, rl, f)
            dets.append(dict(gate=gate, factor=f, **{k: v for k, v in d.items() if k != 'rises'},
                             rises=json.dumps(d.get('rises'))))
    cdf = pd.DataFrame(choices)
    cdf.insert(0, 'key', [_key('choice', g, f, s) for g, f, s in zip(cdf['gate'], cdf['form'], cdf['side'])])
    _write_csv(cdf, 'step4_choices.csv')
    kdf = pd.DataFrame(classes)
    pt = Path(results_dir() / 'first_scored_7eae8c0' / 'step4_classes.csv')
    first_t = None
    if pt.exists():
        f = pd.read_csv(pt)
        f = f[(f['gate'] == 'strength_pattern') & (f['side'] == 'T_b')]
        if len(f):
            first_t = dict(cls=str(f['cls'].iloc[0]), bar=float(f['bar'].iloc[0]), share=float(f['share'].iloc[0]))
    st_rows = []
    for rec in classes:
        stv = stands(rec['cell'], rec['side'], rec['gate'], rec['cls'], rec['control_fall'])
        st_rows.append(dict(gate=rec['gate'], side=rec['side'], cell=rec['cell'], **stv))
    sdf = pd.DataFrame(st_rows)
    if len(kdf):
        kdf = kdf.merge(sdf[['gate', 'side', 'share', 'stands']], on=['gate', 'side'], how='left')
        kdf.insert(0, 'key', [_key('class', g, s) for g, s in zip(kdf['gate'], kdf['side'])])
    _write_csv(kdf, 'step4_classes.csv')
    ddf = pd.DataFrame(dets)
    ddf.insert(0, 'key', [_key('determined', g, f) for g, f in zip(ddf['gate'], ddf['factor'])])
    _write_csv(ddf, 'step4_determined.csv')
    print(f'step 4: classes and stands {time.time() - t0:.0f} s', flush=True)
    six = six_letters(classed)
    _write_csv(six['table'], 'step4_six.csv')
    loo = pd.concat([leave_one_odor_out(g, classed, rec_choice[g]) for g in GATES], ignore_index=True)
    _write_csv(loo, 'step4_leave_one_odor_out.csv')
    letters = {g: letters_of(g, decides[g], rec_choice[g], kdf[kdf['gate'] == g] if len(kdf) else kdf, dets)
               for g in GATES}
    rec = dict(part='step4', no_class=nc, classed=classed, unheld=unheld, rule2_names=r2_names,
               rule2={f'{g}|{w}|{rr}': v for (g, w, rr), v in r2.items()}, decides=decides, fallback=fallback,
               guard_rulings={k: RULINGS[k] for k in POST_LOCK_KEYS}, guard_provenance=GUARD_RULING_PROVENANCE,
               near_ties_rule2=near_ties_r2, pattern_spread=dict(half=PATTERN_SPREAD_HALF,
                                                                 provenance=PATTERN_SPREAD_PROVENANCE),
               pattern_t_first_scored=first_t,
               near_tie_spread_half=(None if first_t is None or not len(kdf) else bool(
                   kdf[(kdf['gate'] == 'strength_pattern') & (kdf['side'] == 'T_b')]['cls'].iloc[0] != first_t['cls'])), choices={g: {s: {k: v for k, v in rc.items() if k != 'read_losses'}
                                             for s, rc in d.items()} for g, d in rec_choice.items()},
               letters=letters, six=dict(f=six['f'], g_own=six['g_own'], g_scored=six['g_scored'],
                                         h_cells=six['h_cells'], g_cells=six['g_cells'], flies_pea=six['flies_pea']),
               loo_turns=int(loo['turns'].sum()), identity_passed=s0.get('identity_passed'), host=_host(),
               time=_now(), lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1))
    _write('step4.json', rec)
    provenance('step4', lock, commits)
    return rec


def letters_of(gate: str, decides: bool, ch: Mapping[str, dict], kdf: pd.DataFrame, dets: Sequence[dict]) -> dict:
    """The outcome among (a) to (e) under a gate, in OUTCOME_RULE's order, and (i) (D14); (a) waits on viki's step 5
    ("readable")."""
    cells = {s: ch[s]['cell'] for s in ch}
    i = letter_i(gate, cells, dets)
    if not decides:
        return dict(outcome='c', why='rule 2', i=i)
    if not all(cells.values()):
        return dict(outcome=None, why='a choice without a cell', i=i)
    cs = [cell(v) for v in cells.values()]
    if all(abs(c.pn_inhadd - PN_INHADD_DEFAULT) < 1e-9 for c in cs):
        out = dict(outcome='e')
    elif all(at_end(c.name) for c in cs):
        out = dict(outcome='d')
    elif any(step_apart(cs[0], cs[1], f) > 1 for f in GRID_STEP):
        out = dict(outcome='c', why='the choices lie more than one step apart')
    else:
        k = kdf.set_index('side') if len(kdf) else None
        hold = bool(k is not None and all(k.loc[s, 'cls'] == 'holds' and bool(k.loc[s, 'stands']) for s in cells))
        below = all(c.kckc < DOSE_END - 1e-9 for c in cs)
        out = dict(outcome='a' if (hold and below) else 'b', waits_readable=bool(hold and below),
                   why=None if (hold and below) else 'a choice does not hold, stand or lie below x5.83')
    out['i'] = i
    return out


def letter_i(gate: str, cells: Mapping[str, Optional[str]], dets: Sequence[Mapping]) -> bool:
    """(i), D14 as ruled: both choices at the same APL->bouton level, each with its loss rising by more than 0.010 to
    the other level where read (the factor 'determined')."""
    if not all(cells.values()):
        return False
    same_b = len({cell(v).aplpn for v in cells.values()}) == 1
    det_b = next((d for d in dets if d['gate'] == gate and d['factor'] == 'aplpn'), {})
    return bool(same_b and bool(det_b.get('determined')))


# ---------------------------------------------------------------------------
# step 2 (viki's runner): each panel's own glomeruli, read through this reader into own_glomeruli/views/

STEP2_READINGS: Dict[str, Tuple[str, ...]] = {'megamat': ('stage',) + MEGAMAT_READINGS,
                                              'validation2': ('validation2/k', 'validation2/i', 'validation2/j'),
                                              'mixtures': ('cmix', 'kmix')}
STEP2_VARIANTS: Tuple[str, ...] = ('base', 'measured', 'perm1')


def _own_context():
    """This reader on the runner's own_glomeruli/views/ (its `_views_context`: the views folder pointed there, the caches
    emptied before and after)."""
    return _runner()._views_context()


def step2_runs(setting: str, inp: str, variant: str, wirings: Sequence[str] = WIRINGS) -> Dict[str, object]:
    """Step 2's runs per wiring: 'base' the setting's saved read at the lab's input (the runner's `reference_run`),
    'measured' and 'perm1' the runner's own reads (its `own_tag`, `run_dirs`); a wiring not saved left out."""
    from kcq import stage_readings as R
    G = _runner()
    out = {}
    for w in wirings:
        try:
            out[w] = G.reference_run(setting, inp, w) if variant == 'base' else \
                R.load_step3_run(G.own_tag(setting, inp, variant, w), dirs=G.run_dirs(G.OWN))
        except (FileNotFoundError, KeyError, ValueError):
            pass
    return out


def step2_errors(gate: str) -> pd.DataFrame:
    """Per setting, input, reading and variant (the lab's input, the measured rows, the permuted control), each wiring's
    error under a gate against all the flies by this reader (the permuted control's views read into
    own_glomeruli/views/ where missing); megamat's 'stage' the root mean square of its four stages."""
    rows = []
    with _own_context() as Mm:
        for st in ('family', 'A1'):
            for inp in STEP2_READINGS:
                for v in STEP2_VARIANTS:
                    name = f'{st}__{v}'
                    rs = [r for r in ALL_READINGS if INPUT_OF[r] == inp]
                    if not all(Mm.views_path(r, name).exists() for r in rs):
                        runs = step2_runs(st, inp, v)
                        if not runs:
                            continue
                        Mm.read_cell(name, {inp: runs}, write=True)
                        Mm._C.clear()
                    vals = {}
                    for r in rs:
                        try:
                            vals[r] = Mm.gate_values(r, gate, HALF_ALL, mode='own', names=[name])
                        except RuntimeError:
                            vals[r] = pd.Series(dtype=float)
                    for w in WIRINGS:
                        e = {r: float(vals[r].get((name, w), np.nan)) for r in rs}
                        for k in STEP2_READINGS[inp]:
                            x = Mm.megamat_term({r: e[r] for r in MEGAMAT_READINGS}) if k == 'stage' else e.get(k)
                            if x is not None and np.isfinite(x):
                                rows.append(dict(setting=st, input=inp, reading=k, variant=v, wiring=w, gate=gate,
                                                 value=float(x)))
    return pd.DataFrame(rows)


def step2_table() -> pd.DataFrame:
    """Step 2's table: per setting, input and reading, under each gate, the mean over the wirings (A1 on megamat on T,
    where its read at the lab's input is saved) of the lab's input, the measured rows and the permuted control, the two
    changes from the lab's input, and the spread (D8: megamat's stage error and its stages E136's scored spreads under
    strength; every other spread the SD over the family's eight wirings at the lab's input, the runner's own)."""
    out = []
    for gate in GATES:
        e = step2_errors(gate)
        if not len(e):
            continue
        sp_e136 = e136_spreads('strength') if gate == 'strength' else {}
        for (st, inp, k), g in e.groupby(['setting', 'input', 'reading'], sort=False):
            ws = list(T_WIRINGS) if (st == 'A1' and inp == 'megamat') else list(WIRINGS)
            p = g[g['wiring'].isin(ws)].pivot_table(index='wiring', columns='variant', values='value')
            fam = e[(e['setting'] == 'family') & (e['input'] == inp) & (e['reading'] == k) & (e['variant'] == 'base')]
            sp = sp_e136.get(k) if k in sp_e136 else spread(dict(zip(fam['wiring'], fam['value'])))
            rec = dict(key=_key('step2', gate, st, inp, k), gate=gate, setting=st, input=inp, reading=k, n=len(p),
                       spread=sp)
            for v in STEP2_VARIANTS:
                rec[v] = float(p[v].mean()) if v in p else np.nan
            for v in ('measured', 'perm1'):
                rec[f'{v}_change'] = float((p[v] - p['base']).mean()) if v in p and 'base' in p else np.nan
            rec['measured_beyond_spread'] = bool(np.isfinite(rec['measured_change']) and np.isfinite(sp) and
                                                abs(rec['measured_change']) > sp)
            out.append(rec)
    return pd.DataFrame(out)


def h_vm4() -> dict:
    """(h)'s second clause (D13): PEA's strength/rate entry at the six, the mean view over T, with VM4 in the input (step
    2's measured rows, DL4 and VM4 added) for the family and A1, under half the flies' value."""
    flies = float(table('validation2/k').fly_parts['strength/rate'][PEA].mean())
    out = {}
    with _own_context() as Mm:
        t = Mm.table('validation2/k')
        df = t.model_parts['strength/rate']
        for st in ('family', 'A1'):
            name = f'{st}__measured'
            sel = (df.index.get_level_values('half') == HALF_ALL) & (df.index.get_level_values('name') == name) & \
                df.index.get_level_values('wiring').isin(list(T_WIRINGS))
            x = df[sel]
            pea = float(x[PEA].mean()) if len(x) == len(T_WIRINGS) else np.nan
            out[st] = dict(pea=pea, n=int(len(x)), holds=bool(np.isfinite(pea) and pea < 0.5 * flies))
    return dict(flies=flies, half=0.5 * flies, settings=out,
                holds=bool(all(v['holds'] for v in out.values())))


def part_step2_tables() -> dict:
    """Step 2's table (step2_own.csv) and (h)'s VM4 clause (step2_h.json), from viki's step 2."""
    lock = require_lock()
    commits = H.code_commits()
    t0 = time.time()
    tab = step2_table()
    _write_csv(tab, 'step2_own.csv')
    h = h_vm4()
    _write('step2_h.json', dict(h, time=_now(), host=_host(), lock_sha256=lock.get('sha256')))
    provenance('step2_tables', lock, commits)
    return dict(rows=int(len(tab)), h=h, seconds=round(time.time() - t0, 1))


# ---------------------------------------------------------------------------
# step 5 (viki's runner): the chosen cells as populations of model flies, read as ruled at 08:15

STEP5_RULINGS: Dict[str, str] = {
    'R1': 'S_side_on_T_half_b',     # "readable" for the S side's choice (read on T against half b); the T side's "not
                                    # read"; (j) per choice; beside: the T side's cell under the pattern on T, half b
    'R2': 'apl16_averaged',         # the APL16 readings keep their averaged-input verdicts in the model-fly class
    'R3': 'e147_e150_pairs',        # the family's model flies: E147 (megamat) and E150 part B (validation2, mixtures)
    'R4': 'per_model_fly',          # each model fly read as a wiring is; the change the mean over the pairs
    'R5': 'twice_larger_se_floor',  # bar 2 x the larger SE (input flies, wirings), never under the spread as scored
}
STEP5_PROVENANCE = ("ruled by viki's planner (a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-01 08:06) on "
                    "disco's question of 2026-12-01 08:04 (notes/E158_rulings.md, \"Step 5's readings\"), with step 4's "
                    "score in view and before step 5's values were read; no lock revision")
STEP5_INPUTS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures')
ORN_VALUE_TOL = 1e-9
UNHELD_MAX_SHARE = 1.0 / 9.0


def _flies_context():
    """This reader on results/.../model_flies/views_classes/ (the caches emptied before and after), so that step 5's
    rows never enter step 4's tables."""
    import contextlib

    @contextlib.contextmanager
    def ctx():
        old = DIRS.get('views')
        DIRS['views'] = results_dir() / 'model_flies' / 'views_classes'
        _C.clear()
        try:
            yield
        finally:
            _C.clear()
            if old is None:
                DIRS.pop('views', None)
            else:
                DIRS['views'] = old
    return ctx()


def fly_runs(setting: str, inp: str, fly: str) -> Dict[str, object]:
    """A model fly's runs on the T wirings: a chosen cell's from viki's step 5, the family's from E147 (megamat) and
    E150's part B (validation2, the mixtures; its step 6)."""
    from kcq import stage_readings as R
    out = {}
    for w in T_WIRINGS:
        try:
            if setting == 'family':
                if inp == 'megamat':
                    from experiments import E147_megamat_input_flies as E147
                    r = E147.load_point(E147.point_tag('family', 'megamat', fly, w))
                else:
                    from experiments import E150_heldout_panels_calyx as E150
                    r = R.load_step3_run(E150.point_tag('family', inp, fly, w), dirs=E150.run_dirs(6, 'family', inp, w,
                                                                                                   fly))
            else:
                G = _runner()
                r = R.load_step3_run(G.fly_tag(cell(setting), inp, fly, w), dirs=G.run_dirs(G.FLIES))
        except (FileNotFoundError, ValueError):
            r = None
        if r is not None:
            out[w] = r
    return out


def fly_rows(setting: str) -> pd.DataFrame:
    """The model flies' reads' rows (tag, wiring, fly, input, held flag by E150's `is_held`, input_sha256)."""
    from experiments import E150_heldout_panels_calyx as E150
    if setting == 'family':
        from experiments import E147_megamat_input_flies as E147
        a = E147.reads_table()
        a = a[(a['setting'] == 'family')].assign(input='megamat')
        b = E150.reads_table()
        b = b[(b['setting'] == 'family')]
        x = pd.concat([a, b], ignore_index=True, sort=False)
    else:
        G = _runner()
        x = G.reads_table(G.FLIES)
        x = x[x['cell'].astype(str) == setting]
    x = x[x['wiring'].astype(str).isin(list(T_WIRINGS))]
    return x.assign(held_e150=[bool(E150.is_held(r)) for r in x.to_dict('records')])


def step5_guards(cells: Sequence[str]) -> pd.DataFrame:
    """R3's guards: per pair (cell and family on one T wiring and input fly) the inputs equal by hash or by value within
    1e-9 Hz; both reads held (a population with more than a ninth unheld is not read)."""
    rows = []
    fam = fly_rows('family')
    for cname in cells:
        cr = fly_rows(cname)
        for inp in STEP5_INPUTS:
            for fly in _runner().input_flies(inp):
                rc = fly_runs(cname, inp, fly)
                rf = fly_runs('family', inp, fly)
                for w in T_WIRINGS:
                    a = cr[(cr['input'].astype(str) == inp) & (cr['fly'].astype(str) == fly) & (cr['wiring'] == w)]
                    b = fam[(fam['input'].astype(str) == inp) & (fam['fly'].astype(str) == fly) & (fam['wiring'] == w)]
                    ha = str(a['input_sha256'].iloc[-1]) if len(a) else None
                    hb = str(b['input_sha256'].iloc[-1]) if len(b) else None
                    d = np.nan
                    if ha != hb and w in rc and w in rf and rc[w].orn is not None and rf[w].orn is not None:
                        x, y = rc[w].orn, rf[w].orn.reindex(index=rc[w].orn.index, columns=rc[w].orn.columns)
                        d = float(np.nanmax(np.abs(x.to_numpy(dtype=float) - y.to_numpy(dtype=float))))
                    same = bool(ha is not None and ha == hb) or bool(np.isfinite(d) and d <= ORN_VALUE_TOL)
                    rows.append(dict(key=_key('guard5', cname, inp, fly, w), cell=cname, input=inp, fly=fly, wiring=w,
                                     hash_equal=bool(ha is not None and ha == hb), max_abs_diff_hz=d, input_equal=same,
                                     held_cell=bool(a['held_e150'].iloc[-1]) if len(a) else False,
                                     held_family=bool(b['held_e150'].iloc[-1]) if len(b) else False,
                                     host_cell=str(a['host'].iloc[-1]) if len(a) and 'host' in a else '',
                                     host_family=str(b['host'].iloc[-1]) if len(b) and 'host' in b else ''))
    return pd.DataFrame(rows)


def read_flies(settings: Sequence[str]) -> None:
    """Reads every model fly of `settings` through this reader (inside `_flies_context`): names '<setting>__<input>__
    <fly>', rows per T wiring; a name whose views exist is not read again."""
    for st in settings:
        for inp in STEP5_INPUTS:
            rs = [r for r in ALL_READINGS if INPUT_OF[r] == inp]
            for fly in _runner().input_flies(inp):
                name = f'{st}__{inp}__{fly}'
                if all(views_path(r, name).exists() for r in rs):
                    continue
                runs = fly_runs(st, inp, fly)
                if runs:
                    wait_for_memory()
                    read_cell(name, {inp: runs}, write=True)
                    _C.clear()


STEP5_SAVED_KEYS: Dict[str, Tuple[str, str]] = {
    **{r: ('E147', r.split('/')[1]) for r in MEGAMAT_READINGS},
    'validation2/k': ('E150', 'kc_soma/validation2/on'), 'cmix': ('E150', 'kc_soma/cmix/on'),
    'kmix': ('E150', 'kc_soma/kmix/on')}


def family_fly_guard() -> pd.DataFrame:
    """R3's third guard: the family's model flies through this path against E147's and E150's saved strength values per
    model fly, against all the flies, within 1e-9."""
    s147 = pd.read_csv(H.shared_dir() / 'results' / 'E147_megamat_input_flies' / 'score_model_flies.csv',
                       float_precision='round_trip')
    s147 = s147[(s147['population'] == 'family/megamat') & (s147['reading'] == 'all')]
    s150 = pd.read_csv(H.shared_dir() / 'results' / 'E150_heldout_panels_calyx' / 'score_part_b_model_flies.csv',
                       float_precision='round_trip')
    rows = []
    for r, (src, q) in STEP5_SAVED_KEYS.items():
        inp = INPUT_OF[r]
        v = gate_values(r, 'strength', HALF_ALL, mode='own')
        for fly in _runner().input_flies(inp):
            name = f'family__{inp}__{fly}'
            for w in T_WIRINGS:
                here = float(v.get((name, w), np.nan))
                if src == 'E147':
                    x = s147[(s147['quantity'] == q) & (s147['wiring'] == w) & (s147['fly'] == fly)]['value']
                else:
                    x = s150[(s150['population'] == f'family/{inp}') & (s150['reading'] == q) & (s150['wiring'] == w)
                             & (s150['fly'] == fly)]['strength']
                saved = float(x.iloc[0]) if len(x) else np.nan
                rows.append(dict(key=_key('family_fly', r, fly, w), reading=r, fly=fly, wiring=w, here=here,
                                 saved=saved, max_abs_diff=_diff(here, saved)))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= 1e-9
    return out


def fly_values(setting: str, view: str, half_of: Mapping[str, str]) -> Dict[str, pd.Series]:
    """Per reading key ('stage', each megamat stage, the six, sets i and j, the mixtures), each model fly's error under a
    view (a gate, or 'all' for E136's guard), indexed (wiring, fly), the read halves by their own reading."""
    out: Dict[str, pd.Series] = {}
    per = {}
    for r in [x for x in ALL_READINGS if INPUT_OF[x] in STEP5_INPUTS]:
        inp = INPUT_OF[r]
        v = gate_values(r, view, half_of.get(r, HALF_ALL), mode='own')
        d = {}
        for fly in _runner().input_flies(inp):
            name = f'{setting}__{inp}__{fly}'
            for w in T_WIRINGS:
                x = v.get((name, w))
                if x is not None and np.isfinite(x):
                    d[(w, fly)] = float(x)
        per[r] = pd.Series(d)
        out[r] = per[r]
    idx = None
    for r in MEGAMAT_READINGS:
        idx = per[r].index if idx is None else idx.intersection(per[r].index)
    out['stage'] = pd.Series({i: megamat_term({r: per[r][i] for r in MEGAMAT_READINGS}) for i in idx})
    return out


def paired(cell_v: pd.Series, fam_v: pd.Series) -> dict:
    """E147's `a1_fall` on the pairs (cell minus family on the same wiring and input fly): the mean change and the larger
    of its standard errors over input flies and over wirings."""
    from experiments import E147_megamat_input_flies as E147
    idx = cell_v.index.intersection(fam_v.index)
    ch = pd.DataFrame({'change': (cell_v[idx] - fam_v[idx]).to_numpy()},
                      index=pd.MultiIndex.from_tuples(list(idx), names=['wiring', 'fly']))
    return E147.a1_fall(ch) if len(ch) else dict(n=0)


def class_as_flies(name: str, side: str, gate: str, control_fall: float, avg: Mapping, sp0: Mapping[str, float],
                   gsp: Mapping[str, float], with_apl16: bool = True, floor: bool = True,
                   spreads: Optional[Mapping[str, float]] = None) -> dict:
    """The class as a population of model flies (R4, R5): per reading the paired mean change (cell minus family) on T
    against the read halves; "improves megamat" the mean fall beyond twice the larger standard error (never under the
    family's spread as scored, `floor`) and beyond the side's control fall; "keeps" the paired mean against the spread
    as scored (or `spreads`); the APL16 readings their verdicts at the averaged input (`avg`, R2; left out without
    `with_apl16`)."""
    s = CHOICE_SIDES[side]
    half_of = {**_halves_of(s['read_half']), **{r: HALF_ALL for r in TEST_READINGS + BESIDE_READINGS}}
    cv, fv = fly_values(name, gate, half_of), fly_values('family', gate, half_of)
    cg, fg = fly_values(name, 'all', half_of), fly_values('family', 'all', half_of)
    sp = dict(spreads) if spreads is not None else dict(sp0)
    pc = {k: paired(cv[k], fv[k]) for k in cv}
    pg = {k: paired(cg[k], fg[k]) for k in cg}
    m = pc['stage']
    fall = -float(m.get('mean_change', np.nan))
    se = float(m.get('se', np.nan))
    bar = max(2.0 * se, float(sp0['stage'])) if floor else 2.0 * se
    improves = bool(fall > bar and fall > control_fall)
    worse = lambda k: bool(pc[k].get('mean_change', np.nan) > sp.get(k, np.nan) or  # noqa: E731
                           pg[k].get('mean_change', np.nan) > gsp.get(k, np.nan))
    stage_worse = [r for r in MEGAMAT_READINGS if pc[r].get('mean_change', np.nan) > sp.get(r, np.nan)]
    guard_worse = [r for r in MEGAMAT_READINGS if pg[r].get('mean_change', np.nan) > gsp.get(r, np.nan)]
    released_worse = [r for r in ('validation2/k',) if worse(r)]
    if with_apl16:
        released_worse += [r for r in APL16_READINGS if r in (avg.get('released_worse') or [])]
    sets_worse = [r for r in ('validation2/i', 'validation2/j') if worse(r)]
    mix_worse = [r for r in ('cmix',) if worse(r)]
    if not improves:
        cls = 'does not improve'
    elif stage_worse:
        cls = "one stage at another's cost"
    elif guard_worse:
        cls = "strength at another view's cost"
    elif not released_worse and not sets_worse and not mix_worse:
        cls = 'holds'
    elif not released_worse and sets_worse and not mix_worse:
        cls = "the six's alone"
    else:
        cls = 'megamat only'
    return dict(cls=cls, fall=fall, se=se, bar=bar, control_fall=control_fall, improves=improves,
                stage_worse=stage_worse, guard_worse=guard_worse, released_worse=released_worse, sets_worse=sets_worse,
                mix_worse=mix_worse, n_pairs=int(m.get('n', 0)),
                changes={k: pc[k].get('mean_change') for k in pc}, guard_changes={k: pg[k].get('mean_change') for k in pg})


def class_avg_without_apl16(avg: Mapping) -> str:
    """The averaged-input class with the APL16 readings left out (R2's beside)."""
    rw = [r for r in (avg.get('released_worse') or []) if r not in APL16_READINGS]
    if not avg.get('improves'):
        return 'does not improve'
    if avg.get('stage_worse'):
        return "one stage at another's cost"
    if avg.get('guard_worse'):
        return "strength at another view's cost"
    sw, mw = avg.get('sets_worse') or [], avg.get('mix_worse') or []
    if not rw and not sw and not mw:
        return 'holds'
    if not rw and sw and not mw:
        return "the six's alone"
    return 'megamat only'


def part_step5() -> dict:
    """Step 5 as ruled at 08:15: the guards first (R3), then per gate the S side's choice (and, beside, the T side's cell
    under the pattern on T against half b) as a population of model flies, its class beside the averaged input's,
    "readable" and (j); the T side's choice "not read" (R1)."""
    lock = require_lock()
    require_step0(passed=False)
    commits = H.code_commits()
    t0 = time.time()
    s4 = json.loads((results_dir() / 'step4.json').read_text())
    ch = s4['choices']
    cells_ = sorted({ch[g][sd]['cell'] for g in GATES for sd in CHOICE_SIDES if ch[g][sd].get('cell')})
    g5 = step5_guards(cells_)
    _write_csv(g5, 'step5_guards.csv')
    bad_in = g5[~g5['input_equal'].astype(bool)]
    if len(bad_in):
        raise RuntimeError(f"R3's input guard fails on {len(bad_in)} pairs (largest {bad_in['max_abs_diff_hz'].max()} Hz; "
                           f"hosts {sorted(set(bad_in['host_cell']) | set(bad_in['host_family']))})")
    unheld = g5[~(g5['held_cell'].astype(bool) & g5['held_family'].astype(bool))]
    with _flies_context():
        read_flies(cells_ + ['family'])
        ff = family_fly_guard()
        _write_csv(ff, 'step5_family_guard.csv')
        if not ff['passed'].all():
            raise RuntimeError(f"R3's family guard fails: {ff.loc[~ff['passed'], 'key'].tolist()[:10]}")
        print(f'step 5: guards passed {time.time() - t0:.0f} s', flush=True)
    rows, verdicts = [], []
    plan = [(g, 'S_a', ch[g]['S_a']['cell'], 'record') for g in GATES] + \
        [('strength_pattern', 'S_a', ch['strength_pattern']['T_b']['cell'], 'beside_T_cell_on_T')]
    avg_recs, sps = {}, {}
    for gate, side, name, role in plan:
        avg_recs[(gate, name)] = classify_choice(name, side, gate, float(ch[gate][side]['control_fall']), [])
        sps[(gate, side)] = (family_spreads(side, gate), family_spreads(side, 'all'))
    with _flies_context():
        for gate, side, name, role in plan:
            cf = float(ch[gate][side]['control_fall'])
            avg = avg_recs[(gate, name)]
            sp0, gsp = sps[(gate, side)]
            fl = class_as_flies(name, side, gate, cf, avg, sp0, gsp)
            nofl = class_as_flies(name, side, gate, cf, avg, sp0, gsp, floor=False)
            noapl = class_as_flies(name, side, gate, cf, avg, sp0, gsp, with_apl16=False)
            fam_sp = fly_family_spreads(side, gate)
            spfl = class_as_flies(name, side, gate, cf, avg, sp0, gsp, spreads=fam_sp)
            readable = bool(fl['cls'] == avg['cls'])
            rows.append(dict(key=_key('step5', gate, role, name), gate=gate, role=role, side='S_a (read on T, half b)',
                             cell=name, cls_averaged=avg['cls'], cls_flies=fl['cls'], readable=readable,
                             j=(not readable) if role == 'record' else None, fall_averaged=avg.get('fall'),
                             bar_averaged=avg.get('bar'), fall_flies=fl['fall'], se_flies=fl['se'], bar_flies=fl['bar'],
                             control_fall=cf, n_pairs=fl['n_pairs'], cls_flies_no_floor=nofl['cls'],
                             cls_averaged_no_apl16=class_avg_without_apl16(avg), cls_flies_no_apl16=noapl['cls'],
                             cls_flies_family_fly_spreads=spfl['cls'],
                             unheld_pairs=int(len(unheld[unheld['cell'] == name]))))
            for k in ('stage',) + MEGAMAT_READINGS + ('validation2/k', 'validation2/i', 'validation2/j', 'cmix'):
                verdicts.append(dict(key=_key('verdict5', gate, role, k), gate=gate, role=role, cell=name, reading=k,
                                     change_flies=fl['changes'].get(k), guard_change_flies=fl['guard_changes'].get(k),
                                     change_averaged=(avg.get('compare') or {}).get(k, {}).get('change')))
            print(f'step 5: {gate} {role} {time.time() - t0:.0f} s', flush=True)
    t5 = pd.DataFrame(rows)
    _write_csv(t5, 'step5_classes.csv')
    _write_csv(pd.DataFrame(verdicts), 'step5_verdicts.csv')
    j = {g: dict(S_a=('holds' if bool(t5[(t5['gate'] == g) & (t5['role'] == 'record')]['j'].iloc[0])
                      else 'does not hold'), T_b='not read') for g in GATES}
    rec = dict(part='step5', rulings=STEP5_RULINGS, provenance=STEP5_PROVENANCE, cells=cells_, j=j,
               readable={g: dict(S_a=bool(t5[(t5['gate'] == g) & (t5['role'] == 'record')]['readable'].iloc[0]),
                                 T_b='not read') for g in GATES},
               guards=dict(inputs_equal=bool(g5['input_equal'].all()), hash_equal=int(g5['hash_equal'].sum()),
                           pairs=int(len(g5)), max_diff_hz=float(np.nanmax(g5['max_abs_diff_hz'])) if
                           g5['max_abs_diff_hz'].notna().any() else None, unheld_pairs=int(len(unheld)),
                           family_guard=dict(rows=int(len(ff)), passed=bool(ff['passed'].all()),
                                             max_abs_diff=float(ff['max_abs_diff'].max()))),
               host=_host(), time=_now(), lock_sha256=lock.get('sha256'), seconds=round(time.time() - t0, 1))
    _write('step5.json', rec)
    provenance('step5', lock, commits)
    return rec


def fly_family_spreads(side: str, gate: str) -> Dict[str, float]:
    """Beside (R5): the spreads over the family's model flies (the SD, ddof 1, of its model flies' errors) per reading."""
    s = CHOICE_SIDES[side]
    half_of = {**_halves_of(s['read_half']), **{r: HALF_ALL for r in TEST_READINGS + BESIDE_READINGS}}
    fv = fly_values('family', gate, half_of)
    return {k: float(v.std(ddof=1)) if len(v) > 1 else float('nan') for k, v in fv.items()}


# ---------------------------------------------------------------------------
# the APL-effect statistics of every cell (the normalization ladder's price, E139's functions)

APL_SAVED_ARMS: Dict[str, Tuple[str, str]] = {
    'family': ('E139_normalization_ladder', 'family'), 'E139:F_inhadd314': ('E139_normalization_ladder', 'F_inhadd314'),
    'E139:F_inhadd1000': ('E139_normalization_ladder', 'F_inhadd1000'),
    'E139:B_inhadd314': ('E139_normalization_ladder', 'B_inhadd314'),
    'E139:B_inhadd1000': ('E139_normalization_ladder', 'B_inhadd1000'),
    'E139:K_inhadd1000': ('E139_normalization_ladder', 'K_inhadd1000'),
    'E141:D1.8_inhadd1000': ('E141_kckc_rise_forms', 'D1.8_inhadd1000'),
    'E141:D5.8_inhadd1000': ('E141_kckc_rise_forms', 'D5.8_inhadd1000')}


def apl16_score_rows(name: str, runs: Mapping[str, object]) -> pd.DataFrame:
    """One cell's APL16 reads, one row per wiring, as the normalization ladder scores them (its `score_sets`): E136's
    `apl16_rows` row (E67's `full_row`, `apl16_realism`, the largest counts) and the price's statistics (E139's
    `apl_effect_parts` of `run_outputs`: the calibrated readout against E83's z8, halfA and halfB) as 'price_<k>'."""
    from experiments import E136_stage_population_fit as F
    from experiments import E139_normalization_ladder as E139
    from experiments.E67_apl_effect_fits import full_row
    from kcq import stage_readings as R
    rows = []
    for w in WIRINGS:
        r = runs.get(w)
        if r is None:
            continue
        o = {c: (r.conditions[c]['responses'], r.conditions[c]['spike_counts']) for c in R.CONDITIONS}
        row = dict(arm=name, wiring=w, **full_row(o))
        row.update(F.apl16_realism(o['on'][0], o['off'][0]))
        for c in R.CONDITIONS:
            row[f'max_count_{c}'] = float(o[c][1].to_numpy(dtype=float).max())
        row.update({f'price_{k}': v for k, v in E139.apl_effect_parts(E139.run_outputs(r)).items()})
        rows.append(row)
    return pd.DataFrame(rows)


def apl_effect_guard(df: pd.DataFrame) -> pd.DataFrame:
    """The eight saved cells' rows against E139's and E141's score_apl16.csv, every column both hold, within 1e-9."""
    rows = []
    for c in SAVED_CELLS:
        exp, arm = APL_SAVED_ARMS[c.saved]
        ref = pd.read_csv(H.shared_dir() / 'results' / exp / 'score_apl16.csv', float_precision='round_trip')
        ref = ref[ref['arm'].astype(str) == arm].set_index('wiring')
        mine = df[df['arm'] == c.name].set_index('wiring')
        cols = [k for k in mine.columns if k in ref.columns and pd.api.types.is_numeric_dtype(mine[k])
                and pd.api.types.is_numeric_dtype(ref[k])]
        for w in WIRINGS:
            if w not in mine.index or w not in ref.index:
                rows.append(dict(key=_key('apl_guard', c.name, w), cell=c.name, wiring=w, n_cols=0,
                                 max_abs_diff=float('inf'), worst=''))
                continue
            a = mine.loc[w, cols].to_numpy(dtype=float)
            b = ref.loc[w, cols].to_numpy(dtype=float)
            bad = np.isfinite(a) != np.isfinite(b)
            d = np.where(np.isfinite(a) & np.isfinite(b), np.abs(a - b), 0.0)
            md = float('inf') if bad.any() else float(d.max())
            rows.append(dict(key=_key('apl_guard', c.name, w), cell=c.name, wiring=w, n_cols=len(cols),
                             max_abs_diff=md, worst=cols[int(np.argmax(d))] if len(cols) else ''))
    out = pd.DataFrame(rows)
    out['passed'] = out['max_abs_diff'] <= 1e-9
    return out


def part_apl_effect() -> dict:
    """The APL-effect statistics of the 24 cells and A1 (score_apl16.csv, every wiring), the eight saved cells checked
    against E139's and E141's saved rows first (apl_effect_guard.csv); a failed guard stops before writing the scores.
    No class changes; for a cell chosen with the APL16 recordings in its loss they are no held-out test."""
    lock = require_lock()
    commits = H.code_commits()
    t0 = time.time()
    parts = []
    for c in CELLS:
        parts.append(apl16_score_rows(c.name, cell_runs(c, 'apl16', WIRINGS)).assign(cell=c.name, saved=c.saved or ''))
    parts.append(apl16_score_rows('A1', saved_runs(A1_BESIDE, 'apl16', WIRINGS)).assign(cell='A1', saved=A1_BESIDE))
    df = pd.concat(parts, ignore_index=True)
    g = apl_effect_guard(df)
    _write_csv(g, 'apl_effect_guard.csv')
    if not g['passed'].all():
        raise RuntimeError(f"the saved cells' APL-effect rows do not return E139's and E141's: "
                           f"{g.loc[~g['passed'], ['cell', 'wiring', 'max_abs_diff', 'worst']].head(10).to_dict('records')}")
    df.insert(0, 'key', [_key('apl', a, w) for a, w in zip(df['arm'], df['wiring'])])
    _write_csv(df, 'score_apl16.csv')
    provenance('apl_effect', lock, commits)
    return dict(rows=int(len(df)), guard_rows=int(len(g)), guard_max=float(g['max_abs_diff'].max()),
                seconds=round(time.time() - t0, 1))


def part_score() -> dict:
    """The letters: the outcome under strength by odor (of record) and under strength with the pattern (beside, a
    description); (f), (g) per clause, (h) at the 24 cells (its VM4 clause waits on viki's step 2), (i) per gate (D14,
    from step 4's choices and determination), (j) and (a)'s "readable" waiting on viki's step 5, (k)."""
    lock = require_lock()
    s0 = require_step0(passed=False)
    commits = H.code_commits()
    p = results_dir() / 'step4.json'
    s4 = json.loads(p.read_text()) if p.exists() else {}
    if not s4 or s4.get('waits'):
        rec = dict(outcomes=[], waits=dict(step4=s4.get('waits', 'step 4 has not run')), time=_now(), host=_host(),
                   lock_sha256=lock.get('sha256'))
        _write('classes.json', rec)
        return rec
    dets = pd.read_csv(results_dir() / 'step4_determined.csv').to_dict('records')
    ph = results_dir() / 'step2_h.json'
    hv = json.loads(ph.read_text()) if ph.exists() else None
    p5 = results_dir() / 'step5.json'
    s5 = json.loads(p5.read_text()) if p5.exists() else None
    per_gate = {}
    for g in GATES:
        L = dict(s4['letters'][g])
        cells = {sd: (s4['choices'][g][sd] or {}).get('cell') for sd in CHOICE_SIDES}
        L['i'] = letter_i(g, cells, dets)
        per_gate[g] = L
    six = s4['six']
    clauses = dict(f='holds' if six['f'] else 'does not hold',
                   g_own='holds' if six['g_own'] else 'does not hold',
                   g_scored='holds' if six['g_scored'] else 'does not hold',
                   h_cells='holds' if six['h_cells'] else 'does not hold',
                   h_vm4=(('holds' if hv['holds'] else 'does not hold') if hv else 'waits on viki\'s step 2'),
                   i='holds' if per_gate['strength']['i'] else 'does not hold',
                   j=(dict(s5['j']) if s5 else 'waits on viki\'s step 5'))
    k = not bool(s0.get('identity_passed'))
    rec_ = per_gate['strength']
    letters = ([rec_['outcome']] if rec_.get('outcome') else []) + \
        [c for c in ('f', 'g_own', 'g_scored', 'h_cells', 'h_vm4', 'i') if clauses[c] == 'holds'] + (['k'] if k else [])
    if clauses['h_cells'] == 'holds' and clauses['h_vm4'] == 'holds':
        letters.append('h')
    if s5 and s5['j']['strength']['S_a'] == 'holds':
        letters.append('j_S_a')
    waits = {} if s5 else dict(step5_j="(j) and (a)'s 'readable': viki's step 5")
    if hv is None:
        waits['step2_h'] = "(h)'s clause with VM4 in the input: viki's step 2"
    rec = dict(outcomes=letters, clauses=clauses, per_gate=per_gate, beside=dict(gate='strength_pattern',
               outcome=per_gate['strength_pattern'].get('outcome'), description=True), waits=waits,
               outcome_text={x: OUTCOMES[x[:1]] for x in letters}, prediction=lock.get('prediction'),
               no_class=s4.get('no_class'), unheld=s4.get('unheld'), h_vm4=hv, time=_now(), host=_host(),
               lock_sha256=lock.get('sha256'))
    _write('classes.json', rec)
    provenance('score', lock, commits)
    return rec


PARTS_CLI: Tuple[str, ...] = ('lock', 'step0', 'step1', 'views', 'fallback', 'step4', 'step2_tables', 'step5',
                               'apl_effect', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E149, the megamat fits' picks under strength and sharing read where they were not fitted (experiment_priorities.md,
E149; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-28 04:46; disco's parts claimed
2026-11-28 05:06: the lock, the points' interface, step 0, the score and the write-up; hal's runner is
experiments/E149_reads.py).

Each of the four megamat fits (E136's A1, E145's X, F, W) is read, at fixed parameters, at the evaluation it would have
ended at under L1 (the megamat stage error on strength and sharing), on the wirings and the half of the flies it was not
fitted to, on the held-out panels and on the APL16 input, and scored by E136's classes with E139's price as E145 scored
a cell. Nothing is fitted, searched or weighted.

The points' interface (for hal's runner; every name below is in this module):
- The picks (`picks(lock=None) -> Dict[str, Pick]`, from the committed lock; `pick_table()` computes them from the saved
  tables, which the lock fixes). A pick's name is '<cell>e<eval>': step 1 'A1e46', 'Xe21', 'Fe86', 'We24' (L1's picks on
  E136's split, results/E148_megamat_other_views/losses_picks.csv); step 2's F L0 pick 'Fe116'; step 3's strength picks
  stopped early ('A1e45', 'Xe14', 'Fe80', 'We15' by the probe; the lock's `stopped`). `Pick` has: name, cell, eval, loss
  ('L1', 'L0' or 'L0_stopped'), z (E136's four coordinates aplpn, kckc, inhadd, inhsc: ln factors, from the cell's fit
  history), factors (exp z), pn_kws (E136's `pn_norm_kws(z)`: pn_inhadd, pn_inhsc), searched (the cell's four searched
  wirings), read (its four read wirings), fit_half and read_half ('a' or 'b'), arm ('A1', the E136 arm whose model it
  is), steps (the steps that read it).
- `Point(step, pick, panel, wiring)`: `.tag` (`point_tag`), `.cell`, `.eval`, `.half` (E136's 'held' for megamat, the
  cell's read half inside `E145.e136_cell(cell)`; None otherwise). Panels: 'megamat', 'validation2', 'mixtures', 'apl16'
  (E136's READ_PANELS) and 'extended' (E98's extended input, step 2).
- `point_tag(pick, panel, wiring)` = '<pick>_<panel>_<wiring>', e.g. 'Xe21_megamat_real'; `parse_tag(tag)` -> Point
  fields (step from the planned points).
- `planned_points(step, cells=None)` in a forward lane's order:
  - step 1 (112): megamat on each L1 pick's four read wirings (16; picks in A1, X, F, W order), then the APL16 input
    (32), validation2 (32) and the mixtures (32), each on all eight wirings (E136's WIRINGS);
  - step 2 (60): each L1 pick on the extended input on all eight wirings (32), then F's L0 pick 'Fe116' with E145's 28
    (megamat on F's read wirings, then APL16, validation2, mixtures on all eight);
  - step 3 (28 per cell): for each cell of `cells` (default the cells whose L1 pick holds, from the score's classes.json),
    its stopped strength pick with the 28 reads; RuntimeError before the score when `cells` is None.
- `read_extra(pt)`: the fields to pass as E136's `read_at(..., extra=...)` (step, pick, cell, eval, loss, searched,
  fit_half, read_half); E136's row then carries READ_COLUMNS.
- Folders: `results_dir()` (<shared>/results/E149_two_view_picks/; the rows reads_<host>_<lane>.csv and claims/ go here,
  as E136's `read_at(root=results_dir())` writes them), `local_dir(part='')` (outputs/E149_two_view_picks/),
  `archive_dir()` (<shared>/data/model_outputs/E149_two_view_picks/), `run_dirs(pt)` (outputs/.../step<k>/<pick>/<panel>/
  <wiring>/ and its archive twin, E134's step-3 layout, for E136's `read_at(dirs=...)`), `extended_dir(pick, where)`
  (step 2's extended runs in E102's part-B layout: outputs/.../step2/<pick>/extended/B/<E102 step tag of the pick's
  pn_inhadd>/, and the archive twin with where='archive', for E139's `read_beside` through a `BesideContext`),
  `identity_dir()` (results/.../identity/).
- The identity runs (step 2 of the entry's design): `identity_wiring(pick)` (the first of its searched wirings),
  `eval_params(pick, wiring)` (the saved evaluation's absolute parameters on that wiring from the fit history:
  fixed_thr, wAPLKC_scale, wKCAPL_scale, wPNAPL_scale, wAPLPN_scale, wKCKC_scale; APL off zeroes E136's OFF_ZERO),
  `eval_row(pick)` (the fit history's row: each stage's error per wiring and both response rates), `eval_tag(pick,
  wiring)` ('A1_e<eval>_<wiring>') and `eval_dirs(cell)` (where the evaluation's saved stages are).
- `reads_table()` (every lane's rows, the last per tag), `is_held(row)` (both counts within HOLD_TOL of their targets and
  neither factor at a bound), READ_COLUMNS (the columns the score reads), `require_lock()`.

Design (the entry's): step 0 (`--part step0`, no simulation: the identities, the saved settings' consistencies by the
fits' own reading, megamat's part of the L0 classed points' classes on E143's joint splits, a prediction per pick); the
identity runs, step 1's 112 reads and step 2's 60 (hal's runner, viki's and hal's lanes); the score (`--part score`):
each pick scored by E145's `score_cell` (E136's classes with E139's price, inside E145's `e136_cell`), the entry's
classes and outcome letters, the items beside; step 3 only for a cell whose L1 pick holds.

Outputs: <shared>/results/E149_two_view_picks/ (lock.json, step0.json, step0_*.csv, prediction.json, reads_<host>_<lane>
.csv, claims/, identity/, score_*.csv, classes.json, provenance_<part>.json); outputs/E149_two_view_picks/ (the runs);
data/model_outputs/E149_two_view_picks/ (the runs' archive twin).

Holds (CLAUDE.md, the entry): no olfsysm change (pn_inhadd and pn_inhsc are options at olfsysm b1e89d7; the wirings keep
'first' claws, pinned); nothing fitted, searched or weighted (the points are fixed by saved tables before any read); no
measure, class or yardstick changed; nothing fitted to a held-out panel, validation2 read as a held-out panel only;
Pratyush's hemibrain only; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat flies.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E149_two_view_picks --part lock    # then commit experiments/E149_lock.json
    ./venv/bin/python -u -m experiments.E149_two_view_picks --part step0
    ./venv/bin/python -u -m experiments.E149_two_view_picks --part score
"""
from __future__ import annotations

import argparse
import json
import os
import re
import socket
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E149_two_view_picks'
SCRIPT = 'experiments/E149_two_view_picks.py'
RUNNER = 'experiments/E149_reads.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E149_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-28 04:46'
E136 = 'E136_stage_population_fit'
E139 = 'E139_normalization_ladder'
E143 = 'E143_megamat_fly_sampling'
E145 = 'E145_stage_fit_replication'
E147 = 'E147_megamat_input_flies'
E148 = 'E148_megamat_other_views'
ARM = 'A1'
CELLS: Tuple[str, ...] = ('A1', 'X', 'F', 'W')
S_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
WIRINGS: Tuple[str, ...] = S_WIRINGS + T_WIRINGS
LOSS_STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
COORDS: Tuple[str, ...] = ('aplpn', 'kckc', 'inhadd', 'inhsc')
# E136's read panels and step 2's extended input (E98's, read by E102's rules as E139's `read_beside`)
READ_PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
EXTENDED = 'extended'
PANELS: Tuple[str, ...] = READ_PANELS + (EXTENDED,)
# the panels after megamat in a pick's 28 reads, in a forward lane's order (the entry: megamat first, then the APL16
# input, validation2 and the mixtures)
HELD_OUT_ORDER: Tuple[str, ...] = ('apl16', 'validation2', 'mixtures')
STEPS: Tuple[int, ...] = (1, 2, 3)
# F's L0 pick as picked (step 2, beside): E145's classed point for F returned APL->bouton to the family's
F_L0_EVAL = 116
# "held" (E136's HOLD_TOL, E147's rule): both counts within this relative miss of their targets, no factor at a bound
HOLD_TOL = 0.005
# the yardsticks (E136's, as scored; the four-factor control and E147's spreads beside)
CONTROL_FALL = 0.040
IMPROVE_SE = 2.0
FOUR_FACTOR_CONTROL_FALL_FILE = ('control.json',)      # E145's, beside
# the columns of a read's row the score reads (E136's `read_at` writes them, with `read_extra`'s fields)
READ_COLUMNS: Tuple[str, ...] = (
    'tag', 'step', 'pick', 'cell', 'eval', 'loss', 'panel', 'wiring', 'half', 'read_half', 'searched', 'fit_half',
    'z_aplpn', 'z_kckc', 'z_inhadd', 'z_inhsc', 'pn_inhadd', 'pn_inhsc',
    'fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'wKCKC_scale',
    'off_fixed_thr', 'off_wAPLKC_scale', 'off_wAPLPN_scale', 'off_wKCKC_scale',
    'rate_on', 'rate_off', 'max_count_on', 'max_count_off', 'target_on', 'target_off', 'frac_on_target',
    'frac_off_target', 'thr_factor', 'apl_factor', 'at_bound_thr', 'at_bound_apl',
    'seconds', 'host', 'lane', 'time', 'queue_commit', 'queue_dirty', 'pyolfsysm_commit', 'pyolfsysm_dirty')


# ---------------------------------------------------------------------------
# folders

DIRS: Dict[str, Path] = {}


def results_dir() -> Path:
    """<shared>/results/E149_two_view_picks/ (created); DIRS['results'] in tests."""
    d = Path(DIRS['results']) if 'results' in DIRS else H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def local_dir(part: str = '') -> Path:
    """outputs/E149_two_view_picks/[<part>/] in this checkout (created)."""
    root = Path(DIRS['local']) if 'local' in DIRS else H.outputs_dir(EXPERIMENT)
    d = root / part if part else root
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E149_two_view_picks/ (not created)."""
    return Path(DIRS['archive']) if 'archive' in DIRS else H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def identity_dir() -> Path:
    """results/E149_two_view_picks/identity/ (created): the identity runs' records."""
    d = results_dir() / 'identity'
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return results_dir() / LOCK_NAME


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


# ---------------------------------------------------------------------------
# the picks

@dataclass(frozen=True)
class Pick:
    """One point read at fixed parameters: a saved evaluation of one cell's fit.

    Attributes:
        name: '<cell>e<eval>'.
        cell: 'A1', 'X', 'F' or 'W' (E145's CELLS).
        eval: the evaluation in the cell's fit history.
        loss: 'L1' (L1's pick on E136's split), 'L0' (F's L0 pick as picked) or 'L0_stopped' (the strength pick stopped
            early, step 3).
        z: E136's four coordinates (ln factors on each wiring's held megamat point).
        pn_kws: E136's `pn_norm_kws(z)` (pn_inhadd, pn_inhsc).
        searched, read: the cell's searched and read wirings.
        fit_half, read_half: 'a' or 'b'.
        steps: the steps that read it.
    """
    name: str
    cell: str
    eval: int
    loss: str
    z: Mapping[str, float]
    pn_kws: Mapping[str, float]
    searched: Tuple[str, ...]
    read: Tuple[str, ...]
    fit_half: str
    read_half: str
    steps: Tuple[int, ...]
    arm: str = ARM

    @property
    def factors(self) -> Dict[str, float]:
        return {k: float(np.exp(v)) for k, v in self.z.items()}


def pick_name(cell: str, i: int) -> str:
    if cell not in CELLS:
        raise ValueError(f'{cell=}')
    return f'{cell}e{int(i)}'


def cell_results(cell: str) -> Path:
    """A cell's fit records (E148's `cell_results`: E136's measure_strength/ for A1, E145's <cell>/ otherwise)."""
    from experiments import E148_megamat_other_views as M
    return M.cell_results(cell)


def history(cell: str) -> pd.DataFrame:
    """A cell's fit history (fit_history_A1.csv), exact floats."""
    return pd.read_csv(cell_results(cell) / f'fit_history_{ARM}.csv', float_precision='round_trip')


def make_pick(cell: str, i: int, loss: str, steps: Sequence[int], hist: Optional[pd.DataFrame] = None) -> Pick:
    """A pick from a cell's fit history: its z at evaluation `i` and E136's PN terms."""
    from experiments import E136_stage_population_fit as F
    from experiments import E145_stage_fit_replication as E
    h = history(cell) if hist is None else hist
    r = h[h['eval'] == int(i)]
    if len(r) != 1:
        raise ValueError(f'{cell}: evaluation {i} not in its fit history')
    z = {k: float(r.iloc[0][f'z_{k}']) for k in COORDS}
    c = E.get_cell(cell)
    return Pick(name=pick_name(cell, i), cell=cell, eval=int(i), loss=loss, z=z, pn_kws=F.pn_norm_kws(z),
                searched=tuple(c.searched_wirings()), read=tuple(c.read_wirings()), fit_half=c.fit_half,
                read_half=c.read_half, steps=tuple(int(s) for s in steps))


def stopped_eval(cell: str, k: int) -> int:
    """The strength pick stopped early: the held evaluation with the lowest L0 (the rescore's megamat stage error on
    strength) against the cell's fit half of E136's split among evaluations 0 to k."""
    from experiments import E148_megamat_other_views as M
    c = M.get_cell(cell)
    rs = M.rescore_table(cell)
    ev = M.cell_evals(cell).set_index('eval')
    s = M._tab(rs, 'strength', c.fit_half)
    idx = [int(i) for i in s.index if int(i) <= int(k) and bool(ev.loc[int(i), 'held'])]
    return int(s.loc[idx, 'stage_error'].idxmin())


def pick_table() -> Dict[str, Pick]:
    """The picks from the saved tables (what the lock fixes): L1's picks per cell on E136's split from E148's
    losses_picks.csv (step 1, and step 2's extended input), F's L0 pick as picked (step 2), and each cell's strength pick
    stopped early at its L1 pick's index (step 3)."""
    lp = pd.read_csv(H.results_dir(E148) / 'losses_picks.csv')
    out: Dict[str, Pick] = {}
    for c in CELLS:
        x = lp[(lp['cell'] == c) & (lp['loss'] == 'L1') & (lp['split'] == 'e136')]
        if len(x) != 1:
            raise RuntimeError(f"E148's losses_picks.csv has no single L1 pick for {c}")
        i = int(x['pick'].iloc[0])
        p = make_pick(c, i, 'L1', (1, 2))
        out[p.name] = p
    f0 = lp[(lp['cell'] == 'F') & (lp['loss'] == 'L0') & (lp['split'] == 'e136')]
    if int(f0['pick'].iloc[0]) != F_L0_EVAL:
        raise RuntimeError(f"F's L0 pick in E148's table is {int(f0['pick'].iloc[0])}, not {F_L0_EVAL}")
    p = make_pick('F', F_L0_EVAL, 'L0', (2,))
    out[p.name] = p
    for c in CELLS:
        k = next(q.eval for q in out.values() if q.cell == c and q.loss == 'L1')
        p = make_pick(c, stopped_eval(c, k), 'L0_stopped', (3,))
        out[p.name] = p
    return out


def _pick_record(p: Pick) -> dict:
    return dict(name=p.name, cell=p.cell, eval=p.eval, loss=p.loss, z=dict(p.z), factors=p.factors,
                pn_kws=dict(p.pn_kws), searched=list(p.searched), read=list(p.read), fit_half=p.fit_half,
                read_half=p.read_half, steps=list(p.steps), arm=p.arm)


def _pick_of(r: Mapping) -> Pick:
    return Pick(name=r['name'], cell=r['cell'], eval=int(r['eval']), loss=r['loss'],
                z={k: float(v) for k, v in r['z'].items()}, pn_kws={k: float(v) for k, v in r['pn_kws'].items()},
                searched=tuple(r['searched']), read=tuple(r['read']), fit_half=r['fit_half'], read_half=r['read_half'],
                steps=tuple(int(s) for s in r['steps']), arm=r.get('arm', ARM))


def picks(lock: Optional[Mapping] = None) -> Dict[str, Pick]:
    """The picks as the committed lock fixes them (`require_lock` unless `lock` is given)."""
    lock = require_lock() if lock is None else lock
    return {r['name']: _pick_of(r) for r in lock['picks']}


def l1_picks(ps: Mapping[str, Pick]) -> List[Pick]:
    """The four L1 picks, in CELLS' order."""
    return [next(p for p in ps.values() if p.cell == c and p.loss == 'L1') for c in CELLS]


# ---------------------------------------------------------------------------
# points and tags

@dataclass(frozen=True)
class Point:
    """One read: a pick on one panel's input and one wiring, in one step."""
    step: int
    pick: str
    panel: str
    wiring: str

    @property
    def tag(self) -> str:
        return point_tag(self.pick, self.panel, self.wiring)

    @property
    def cell(self) -> str:
        return parse_pick(self.pick)[0]

    @property
    def eval(self) -> int:
        return parse_pick(self.pick)[1]

    @property
    def half(self) -> Optional[str]:
        """E136's half name for `read_at` inside the cell: 'held' (the cell's read half) on megamat, None otherwise."""
        return 'held' if self.panel == 'megamat' else None


def parse_pick(name: str) -> Tuple[str, int]:
    m = re.fullmatch(r'(A1|X|F|W)e(\d+)', str(name))
    if not m:
        raise ValueError(f'{name!r} is not a pick name')
    return m.group(1), int(m.group(2))


def point_tag(pick: str, panel: str, wiring: str) -> str:
    """'<pick>_<panel>_<wiring>', e.g. 'Xe21_megamat_real' (ValueError for an unknown part)."""
    parse_pick(pick)
    if panel not in PANELS or wiring not in WIRINGS:
        raise ValueError(f'{pick=} {panel=} {wiring=}')
    return f'{pick}_{panel}_{wiring}'


def parse_tag(tag: str) -> Tuple[str, str, str]:
    """(pick, panel, wiring) of a tag (`point_tag`'s inverse)."""
    m = re.fullmatch(r'((?:A1|X|F|W)e\d+)_(' + '|'.join(PANELS) + r')_([A-Za-z0-9]+)', str(tag))
    if not m:
        raise ValueError(f'{tag!r} is not a tag of {EXPERIMENT}')
    pick, panel, wiring = m.groups()
    point_tag(pick, panel, wiring)
    return pick, panel, wiring


def pick_points(step: int, p: Pick) -> List[Point]:
    """A pick's 28 reads (E145's): megamat on its four read wirings, then the APL16 input, validation2 and the mixtures
    on all eight wirings."""
    pts = [Point(step, p.name, 'megamat', w) for w in p.read]
    pts += [Point(step, p.name, pan, w) for pan in HELD_OUT_ORDER for w in WIRINGS]
    return pts


def planned_points(step: int, cells: Optional[Sequence[str]] = None, lock: Optional[Mapping] = None) -> List[Point]:
    """A step's reads in a forward lane's order (the module docstring): step 1 the four L1 picks, megamat first (16),
    then APL16, validation2 and the mixtures (32 each), 112; step 2 the L1 picks on the extended input (32), then F's L0
    pick's 28, 60; step 3 for each cell of `cells` (default those whose L1 pick holds, from classes.json) its stopped
    strength pick's 28."""
    ps = picks(lock)
    step = int(step)
    if step == 1:
        l1 = l1_picks(ps)
        pts = [Point(1, p.name, 'megamat', w) for p in l1 for w in p.read]
        pts += [Point(1, p.name, pan, w) for pan in HELD_OUT_ORDER for p in l1 for w in WIRINGS]
        return pts
    if step == 2:
        pts = [Point(2, p.name, EXTENDED, w) for p in l1_picks(ps) for w in WIRINGS]
        f0 = next(p for p in ps.values() if p.loss == 'L0')
        return pts + pick_points(2, f0)
    if step == 3:
        if cells is None:
            cl = json.loads((results_dir() / 'classes.json').read_text()) if (results_dir() / 'classes.json').exists() \
                else None
            if cl is None:
                raise RuntimeError('step 3 waits for the score (classes.json): it reads only cells whose L1 pick holds')
            cells = [c for c in CELLS if ((cl.get('picks') or {}).get(next(p.name for p in l1_picks(ps)
                                                                           if p.cell == c)) or {}).get('cls_final')
                     == 'holds']
        pts = []
        for c in cells:
            p = next(q for q in ps.values() if q.cell == c and q.loss == 'L0_stopped')
            pts += pick_points(3, p)
        return pts
    raise ValueError(f'{step=}: 1, 2 or 3')


def point_step(tag: str, lock: Optional[Mapping] = None) -> int:
    """The step a tag belongs to (step 3's for its stopped picks, which no other step reads)."""
    pick, panel, _ = parse_tag(tag)
    p = picks(lock)[pick]
    if panel == EXTENDED:
        return 2
    return int(p.steps[0]) if p.loss != 'L1' else 1


def read_extra(pt: Point, lock: Optional[Mapping] = None) -> dict:
    """The fields of a read's row beside E136's `read_at` own (its `extra`): step, pick, cell, eval, loss, searched ('S'
    or 'T'), fit_half and read_half (the cell's read half on megamat, None otherwise)."""
    p = picks(lock)[pt.pick]
    return dict(step=int(pt.step), pick=p.name, cell=p.cell, eval=p.eval, loss=p.loss,
                searched='S' if p.searched == S_WIRINGS else 'T', fit_half=p.fit_half,
                read_half=p.read_half if pt.panel == 'megamat' else None)


def run_dirs(pt: Point) -> List[Path]:
    """Where a read's runs are written and found: outputs/E149_two_view_picks/step<k>/<pick>/<panel>/<wiring>/ (created)
    and its archive twin (not created; E136's `read_at` writes into both)."""
    rel = Path(f'step{int(pt.step)}') / pt.pick / pt.panel / pt.wiring
    return [local_dir(str(rel)), archive_dir() / rel]


def extended_dir(pick: str, where: str = 'local', lock: Optional[Mapping] = None) -> Path:
    """Step 2's extended runs of a pick in E102's part-B layout (as E139's `extended_dir`):
    outputs/.../step2/<pick>/extended/B/<E102's step tag of the pick's pn_inhadd>/ ('local', created) or its archive
    twin ('archive')."""
    from experiments import E102_antennal_lobe_normalization as E102
    if where not in ('local', 'archive'):
        raise ValueError(f'{where=}')
    p = picks(lock)[pick]
    rel = Path('step2') / pick / EXTENDED
    root = local_dir(str(rel)) if where == 'local' else archive_dir() / rel
    return root / 'B' / E102.step_tag(float(p.pn_kws['pn_inhadd']))


def load_read(pt: Point):
    """A read's saved runs (E134's step-3 layout, `run_dirs`), or None."""
    from kcq import stage_readings as R
    try:
        return R.load_step3_run(pt.tag, dirs=run_dirs(pt))
    except FileNotFoundError:
        return None


# ---------------------------------------------------------------------------
# the identity runs' inputs (hal's runner)

def identity_wiring(p: Pick) -> str:
    """The searched wiring a pick's identity run is made on (the first of its cell's searched wirings)."""
    return p.searched[0]


def eval_row(p: Pick) -> pd.Series:
    """The pick's row of its cell's fit history (each stage's error per wiring, both response rates, the parameters)."""
    h = history(p.cell)
    return h[h['eval'] == p.eval].iloc[0]


def eval_params(p: Pick, wiring: str) -> Dict[str, float]:
    """The saved evaluation's absolute parameters on one of its searched wirings (APL on), from the fit history:
    fixed_thr, wAPLKC_scale, wKCAPL_scale, wPNAPL_scale, wAPLPN_scale, wKCKC_scale; APL off zeroes E136's OFF_ZERO."""
    from experiments import E136_stage_population_fit as F
    if wiring not in p.searched:
        raise ValueError(f'{p.name}: {wiring} is not one of its searched wirings')
    r = eval_row(p)
    return {k: float(r[f'{k}_{wiring}']) for k in F.VARIANT_PARAMS}


def eval_tag(p: Pick, wiring: str) -> str:
    """The saved evaluation's stages' tag ('A1_e<eval>_<wiring>')."""
    return f'{ARM}_e{p.eval}_{wiring}'


def eval_dirs(cell: str) -> List[Path]:
    """Where a cell's evaluations' stages are (this checkout's outputs, then the archive; E148's `_fit_dirs`)."""
    from experiments import E148_megamat_other_views as M
    return M._fit_dirs(cell)


# ---------------------------------------------------------------------------
# the reads' rows

def reads_table() -> pd.DataFrame:
    """Every lane's rows (results/.../reads_*.csv), the last per tag."""
    fs = [pd.read_csv(f) for f in sorted(results_dir().glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=list(READ_COLUMNS))
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def _truthy(x) -> bool:
    return str(x).strip().lower() in ('true', '1', '1.0')


def is_held(row: Mapping) -> bool:
    """A read is held: both response rates within HOLD_TOL of their targets (relative) and neither factor at a bound."""
    try:
        on = abs(float(row['rate_on']) / float(row['frac_on_target']) - 1.0) <= HOLD_TOL
        off = abs(float(row['rate_off']) / float(row['frac_off_target']) - 1.0) <= HOLD_TOL
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return False
    return bool(on and off and not _truthy(row.get('at_bound_thr')) and not _truthy(row.get('at_bound_apl')))


# ---------------------------------------------------------------------------
# the lock

# the entry's probe of saved tables (rows five to nine of its table, as printed: on each fit's searched wirings, the
# wirings' mean views against the half of the flies the fit did not see; the family (evaluation 0) / L0's pick / L1's
# pick), reproduced in step 0
PROBE: Dict[str, Dict[str, Tuple[float, float, float]]] = {
    'stage_strength': dict(A1=(1.040, 0.912, 0.902), X=(0.973, 0.909, 0.945), F=(0.975, 0.894, 0.912),
                           W=(1.033, 0.933, 0.915)),
    'claw_strength': dict(A1=(0.970, 0.891, 0.900), X=(0.793, 0.894, 0.937), F=(0.794, 0.882, 0.924),
                          W=(0.967, 0.907, 0.910)),
    'soma_strength': dict(A1=(0.967, 0.951, 0.938), X=(0.889, 0.901, 1.010), F=(0.889, 0.945, 1.003),
                          W=(0.978, 1.016, 0.966)),
    'soma_sharing': dict(A1=(1.480, 1.511, 1.388), X=(1.361, 1.369, 1.017), F=(1.354, 1.104, 1.025),
                         W=(1.474, 1.653, 1.264)),
}
PROBE_TOL = 0.0005
PROBE_HOLDS_PART = dict(A1=True, X=False, F=False, W=True)       # megamat's part of "holds" at L1's pick (E148)
PROBE_STOPPED = dict(A1=45, X=14, F=80, W=15)

CLASSES: Dict[str, str] = {
    'pick_class': "a pick's class is E136's, with E139's price, as E145 scored a cell: against the unrefitted family "
                  "where the cell is read, with E136's bar, spreads and guard; \"holds\" asks a fall of the megamat stage "
                  "error on strength beyond the bar and the control fit's 0.040, no stage worse than its spread, the "
                  "claws' and somata's errors over all views not worse, and no held-out panel worse",
    'fall_transfers': 'in a cell, the megamat stage error on strength falls beyond the bar and the control fit\'s 0.040 '
                      'where the cell is read',
    'sharing_transfers': "in a cell, where the cell is read, the somata's sharing error is below the family's by more "
                         "than twice the standard error over the four read wirings and by more than its spread as scored",
    'better_where_neither_chosen': "in a cell, where the cell is read, L1's pick is below E145's classed point on L1 by "
                                   "more than the bar, and not above it on L0 by more than the bar",
    'hold_found_twice': 'two or more of the four picks hold',
    'megamat_only_under_l1': 'three or more picks whose fall on strength transfers have a held-out panel worse than its '
                             'spread',
    'read_half': "megamat's part of \"holds\" stands at both picks read against one half of the flies and at neither "
                 'read against the other',
    'no_class': 'for a pick with more than one megamat read unheld, or whose eight wirings together are outside a '
                'realism band; an unheld read is left out and counted; no pick is at a bound of E136\'s search',
}
OUTCOMES: Dict[str, str] = {
    'a': 'A hold found twice (about 1 in 5): two fits end at points that hold where they were not chosen; to Tom and '
         'Yang as the case for L1 in the decision on a further fit; a planner then asks for the two points on other '
         'wirings or with input flies; no fit follows without their word.',
    'b': 'The gains transfer and fewer than two picks hold (about 1 in 2): the fall on strength and the gain on sharing '
         'each transfer in three or more cells; what megamat\'s flies agree on is then not what holds.',
    'c': 'The gain on sharing does not transfer in two or more cells (about 1 in 6): E148\'s transfer was the searched '
         'wirings\'; L1 is no better founded than L0 as a loss.',
    'd': 'The fall on strength transfers in fewer than three cells, with the gain on sharing kept (about 1 in 6): '
         'megamat\'s two views trade against each other after the PN stages.',
    'e': "The read half's (about 3 in 5, beside): megamat's part of a class turns again on which claw and soma flies a "
         'point is read against.',
    'f': 'A pick is outside a realism band, or silences the KCs at low concentration (about 1 in 4, beside): its '
         '"Realism flag:" post, and outside a band no class.',
    'g': "The settings' consistencies or the classed points' shares move under the fits' own reading (about 1 in 6, "
         'beside): the Summary\'s sections that quote them are read anew by a planner.',
}
CHANCES: Dict[str, str] = {
    'fall_transfers_in_three_or_more': 'about 3 in 4', 'sharing_transfers_in_all_four': 'about 1 in 2',
    'sharing_transfers_in_three_or_more': 'about 4 in 5', 'A1_holds': 'about 2 in 5', 'W_holds': 'about 1 in 3',
    'X_holds': 'about 1 in 10', 'F_holds': 'about 1 in 10', 'two_or_more_hold': 'about 1 in 5',
    'three_or_more_with_a_held_out_panel_worse': 'about 1 in 2', 'a_pick_outside_a_band': 'about 1 in 4',
    'source': "the planner's chances (the entry's)"}
JUDGMENTS: Tuple[str, ...] = (
    "The picks are fixed from E148's losses_picks.csv (L1 and L0 on E136's split) and the cells' fit histories (each "
    "pick's four coordinates at its evaluation); the strength pick stopped early is recomputed from the rescore tables "
    "(the held evaluation with the lowest L0 against the fit half among evaluations 0 to k) and must be the probe's.",
    "A read is E145's: E136's read_at of A1's model at the pick's coordinates inside E145's e136_cell of the pick's "
    "cell, both response rates re-held at the panel's operating point; F's L0 pick and the stopped picks likewise.",
    "The control fall is E145's lock's (E136's measure_strength control_fall, 0.0403: \"the control fit's 0.040\"), so "
    "that E145's classes are reproduced to 0 by this score; the four-factor control's 0.050 (E145's control.json) "
    "and E147's spreads over model flies go beside.",
    "The sharing spread of \"the gain on sharing transfers\" is the family's SD over its eight wirings of the somata's "
    "sharing error against all the flies (E148's, views_decided_summary.csv); the bar's standard error is E136's "
    "(the larger of half the spread and the SD of the per-wiring changes over sqrt(4)).",
    "The L1 bar of \"the better megamat point\" reads L1's spread as E136 reads the stage error's: the SD over the "
    "family's eight wirings of its L1 against E136's held-out half (step 0 computes it); L0's is E136's 'stage' spread.",
    "\"Eight wirings together outside a realism band\": the means over a pick's eight APL16 reads of the bands' "
    "statistics (the response rates, their ratio, response rate rho with APL on, the odors-per-KC distances) flagged by "
    "kcq.apl_effect's realism_flag, beside each wiring's own flag.",
    "Megamat's part of \"holds\" at a pick (the read half's class) is E136's `classify` 'improves': the megamat fall "
    "beyond the bar, no stage worse than its spread, the guard's claws and somata not worse.",
    "The prediction per pick (in this lock, before any read) is mechanical: from the probe's values on the searched "
    "wirings against the unseen half, a fall on strength predicted to transfer where it is above 0.040, the gain on "
    "sharing where the somata's sharing falls by more than the spread, and \"holds\" where both do and megamat's part "
    "of \"holds\" stood at the pick (E148), with the planner's chances beside.",
)
# revisions of the lock after it was written, appended (each with its time and why); none changes a pick or a class
REVISIONS: Tuple[dict, ...] = (dict(
    time='2026-11-28 05:28',
    what=("(g)'s reading: (g) holds if the class \"is decided\" (E148's: 0.8 or more at the median split, 0.5 or more "
          "on every split) of any stage's view over the 23 settings, the 19 without E135's four or the nine at "
          "pn_inhadd 1000 moves between E148's read-once reading and the fits' own reading on every split, or the "
          "megamat stage error on strength's class on E143's 200 joint splits over the 23 or the 19 moves (E143's "
          "table, its rho and rho_without_e135, the read-once side); the four L0 classed points' megamat-part shares on "
          "the joint splits are reported beside, a description"),
    why=("the first lock left (g)'s reading to the code, which read the calyx views only; written before any read, "
         "after step 0's saved splits and before step 0's every split was scored")),
    dict(time='2026-11-28 05:37',
         what=("(f)'s \"silences the KCs at low concentration\", as E139 and E141 read it from the extended input: "
               "E102's low-concentration class (`low_conc_class`: the median over the eight wirings of the KCs' response "
               "rate at E102's carrying stimulus, ma 10^-7, against the flies', 'further' where its distance from the "
               "flies exceeds C2's, E102's identity point, by a factor of 1.25 or more) is 'further' with APL on or with "
               "APL off, by E139's `beside_readings` of the pick's extended runs"),
         why="the first lock named the check without its rule; written before any read (only hal's identity runs exist)"),
)
HOLDS: Tuple[str, ...] = (
    'no olfsysm change; nothing fitted, searched or weighted; the points fixed by saved tables before any read',
    'no measure, class or yardstick changed: strength by odor alone chooses and gates, and L1 only names the points',
    'nothing fitted to a held-out panel; validation2 read as a held-out panel, nothing chosen from E138\'s readings of it',
    "Pratyush's hemibrain only; Remy's processed data without the bouton fly 2022-10-21 fly02 and her older megamat "
    "flies; Yang's processed products only; no bouton region given an identity",
)


def _sha256(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def lock_files() -> Dict[str, Path]:
    """The files the lock records by sha256."""
    r = H.shared_dir() / 'results'
    e136 = r / E136 / 'measure_strength'
    files = {'e134_lock': H.HERE / 'experiments' / 'E134_lock.json', 'e136_classes': e136 / 'classes.json',
             'e145_lock': r / E145 / 'E145_lock.json', 'e145_classes': r / E145 / 'classes.json',
             'e145_score_megamat': r / E145 / 'score_megamat.csv', 'e145_control': r / E145 / 'control.json',
             'e148_lock': r / E148 / 'lock.json', 'e148_losses_picks': r / E148 / 'losses_picks.csv',
             'e148_views_decided_summary': r / E148 / 'views_decided_summary.csv',
             'e148_classes': r / E148 / 'classes.json', 'e143_lock': r / E143 / 'lock.json',
             'e139_classes': r / E139 / 'classes.json', 'e147_classes': r / E147 / 'classes.json'}
    for c in CELLS:
        d = cell_results(c)
        files[f'{c}_history'] = d / f'fit_history_{ARM}.csv'
        files[f'{c}_rescore'] = d / f'rescore_{ARM}.csv'
        files[f'{c}_fit'] = d / f'fit_{ARM}.json'
    return files


def file_record(path: Path) -> dict:
    p = Path(path).resolve()
    rel = str(p)
    for root, tag in ((H.shared_dir().resolve(), '<shared>'), (H.HERE.resolve(), '<repo>')):
        try:
            rel = f'{tag}/{p.relative_to(root)}'
            break
        except ValueError:
            continue
    return dict(path=rel, bytes=p.stat().st_size, sha256=_sha256(p))


def resolve(path: str) -> Path:
    if path.startswith('<shared>/'):
        return H.shared_dir() / path[len('<shared>/'):]
    if path.startswith('<repo>/'):
        return H.HERE / path[len('<repo>/'):]
    return Path(path)


def check_files(lock: Mapping) -> None:
    """Every file of the lock has its recorded sha256; ValueError otherwise."""
    for name, e in lock['files'].items():
        got = _sha256(resolve(e['path']))
        if got != e['sha256']:
            raise ValueError(f"{name} ({e['path']}): sha256 {got[:12]} differs from the lock's {e['sha256'][:12]}")


def probe_values(ps: Mapping[str, Pick]) -> pd.DataFrame:
    """The probe's rows from the rescore tables: per cell and statistic the family (evaluation 0), L0's pick (E148's)
    and L1's pick on the searched wirings (the wirings' mean views) against the half of the flies the fit did not see."""
    from experiments import E148_megamat_other_views as M
    lp = pd.read_csv(H.results_dir(E148) / 'losses_picks.csv')
    rows = []
    for c in CELLS:
        cc = M.get_cell(c)
        rs = M.rescore_table(c)
        s, a = M._tab(rs, 'strength', cc.other_half), M._tab(rs, 'all', cc.other_half)
        l0 = int(lp[(lp.cell == c) & (lp.loss == 'L0') & (lp.split == 'e136')]['pick'].iloc[0])
        l1 = next(p.eval for p in l1_picks(ps) if p.cell == c)
        cols = dict(stage_strength=(s, 'stage_error'), claw_strength=(s, 'kc_claw_error'),
                    soma_strength=(s, 'kc_soma_error'), soma_sharing=(a, 'kc_soma_view_sharing'))
        for stat, (t, col) in cols.items():
            got = (float(t.loc[0, col]), float(t.loc[l0, col]), float(t.loc[l1, col]))
            want = PROBE[stat][c]
            rows.append(dict(statistic=stat, cell=c, family=got[0], l0_pick=got[1], l1_pick=got[2], l0_eval=l0,
                             l1_eval=l1, printed=json.dumps(list(want)),
                             reproduced=all(abs(g - w) <= PROBE_TOL for g, w in zip(got, want))))
    return pd.DataFrame(rows)


def prediction(ps: Mapping[str, Pick], probe: pd.DataFrame) -> dict:
    """The prediction per pick (JUDGMENTS' rule), from the probe's values, with the planner's chances."""
    lp = pd.read_csv(H.results_dir(E148) / 'losses_picks.csv')
    vd = pd.read_csv(H.results_dir(E148) / 'views_decided_summary.csv')
    sp = float(vd[(vd.stage == 'kc_soma') & (vd.view == 'sharing')]['spread'].iloc[0])
    out = {}
    for p in l1_picks(ps):
        x = probe[probe.cell == p.cell].set_index('statistic')
        fall = float(x.loc['stage_strength', 'family'] - x.loc['stage_strength', 'l1_pick'])
        gain = float(x.loc['soma_sharing', 'family'] - x.loc['soma_sharing', 'l1_pick'])
        hp = lp[(lp.cell == p.cell) & (lp.loss == 'L1') & (lp.split == 'e136')]['holds_part_other_half'].iloc[0]
        hp = str(hp) == 'True'
        out[p.name] = dict(cell=p.cell, fall_unseen_half=fall, sharing_gain_unseen_half=gain, sharing_spread=sp,
                           fall_transfers=bool(fall > CONTROL_FALL), sharing_transfers=bool(gain > sp),
                           megamat_holds_part_e148=hp, holds=bool(fall > CONTROL_FALL and gain > sp and hp))
    n = lambda k: sum(v[k] for v in out.values())
    events = dict(fall_transfers_in_three_or_more=n('fall_transfers') >= 3,
                  sharing_transfers_in_all_four=n('sharing_transfers') == 4,
                  sharing_transfers_in_three_or_more=n('sharing_transfers') >= 3, two_or_more_hold=n('holds') >= 2)
    return dict(per_pick=out, events=events, chances=CHANCES,
                rule="mechanical, from the probe's values on the searched wirings against the unseen half (JUDGMENTS)")


def lock_contents() -> dict:
    """The lock: the picks (from the saved tables), the steps' tags, the reading, the yardsticks, the classes, the
    outcomes, the prediction per pick, the judgments and the files with their sha256."""
    ps = pick_table()
    for c, k in PROBE_STOPPED.items():
        got = next(p.eval for p in ps.values() if p.cell == c and p.loss == 'L0_stopped')
        if got != k:
            raise RuntimeError(f"{c}: the strength pick stopped early is {got}, the probe's {k}")
    lock0 = dict(picks=[_pick_record(p) for p in ps.values()])
    probe = probe_values(ps)
    e136c = json.loads((H.results_dir(E136) / 'measure_strength' / 'classes.json').read_text())
    e145l = json.loads((H.results_dir(E145) / 'E145_lock.json').read_text())
    vd = pd.read_csv(H.results_dir(E148) / 'views_decided_summary.csv')
    ctl = json.loads((H.results_dir(E145) / 'control.json').read_text())
    return dict(
        experiment=EXPERIMENT, step='lock', script=SCRIPT, runner=RUNNER, planner=PLANNER, host=_host(), time=_now(),
        commits=H.code_commits(),
        entry='experiment_priorities.md item E149 (proposed and moved by viki 2026-11-28 05:05)',
        picks=lock0['picks'],
        steps={str(s): [p.tag for p in planned_points(s, lock=lock0)] for s in (1, 2)},
        step3={c: [p.tag for p in planned_points(3, cells=[c], lock=lock0)] for c in CELLS},
        reading=dict(read="E145's: E136's read_at of A1's model at the pick's coordinates inside E145's e136_cell of "
                          "the pick's cell, both response rates re-held at the panel's operating point (E136's "
                          "read_targets); megamat on the cell's four read wirings against its read half, the fit half "
                          "and all the flies beside from the same runs; the held-out panels on all eight wirings",
                     extended="E139's read_beside of A1's model at the pick's coordinates on E98's extended input, read "
                              "by E102's rules",
                     own_reading="the fits' own reading: a half's own flies set the stage's curve, noise and criterion "
                                 "(E136's); the read-once reading sets them from all the stage's flies",
                     where_read={p.cell: dict(wirings=list(p.read), half=p.read_half) for p in l1_picks(ps)}),
        yardsticks=dict(bar_se=IMPROVE_SE, control_fall=float(e145l['yardsticks']['control_fall']),
                        control_fall_beside_four_factor=float(ctl['fall']), spreads=e136c['spreads'],
                        spreads_all_views=e136c['beside']['spreads_all_views'],
                        sharing_spread_somata=float(vd[(vd.stage == 'kc_soma') & (vd.view == 'sharing')]['spread'
                                                                                                         ].iloc[0]),
                        hold_tol=HOLD_TOL),
        classes=CLASSES, outcomes=OUTCOMES, outcome_rule='the first of (a) to (d) that applies; (e) to (g) beside',
        probe=dict(values=probe.to_dict('records'), tol=PROBE_TOL, holds_part=PROBE_HOLDS_PART,
                   stopped=PROBE_STOPPED),
        prediction=prediction(ps, probe), judgments=list(JUDGMENTS), holds=list(HOLDS), revisions=list(REVISIONS),
        files={k: file_record(v) for k, v in lock_files().items()})


def part_lock() -> dict:
    """Writes the lock to results/.../lock.json and LOCK_COPY (commit the copy before any other part); refuses once any
    read's row exists, unless the lock is unchanged."""
    lock = json.loads(json.dumps(lock_contents(), default=str))
    if LOCK_COPY.exists():
        old = json.loads(LOCK_COPY.read_text())
        strip = lambda d, also=(): {k: v for k, v in d.items()
                                    if k not in ('time', 'host', 'commits', 'revised', 'revised_host',
                                                 'revised_commits') + tuple(also)}
        if strip(old) == strip(lock):
            return old
        r_old, r_new = list(old.get('revisions') or []), list(lock.get('revisions') or [])
        appended = strip(old, ('revisions',)) == strip(lock, ('revisions',)) and len(r_new) > len(r_old) \
            and r_new[:len(r_old)] == r_old
        if appended:
            lock = dict(lock, time=old.get('time'), host=old.get('host'), commits=old.get('commits'), revised=_now(),
                        revised_host=_host(), revised_commits=H.code_commits())
        elif list(results_dir().glob('reads_*.csv')):
            raise RuntimeError('reads exist and the lock would change: append a revision (REVISIONS) instead')
    txt = json.dumps(lock, indent=1, default=str) + '\n'
    LOCK_COPY.write_text(txt)
    lock_path().write_text(txt)
    print(f'wrote {LOCK_COPY} and {lock_path()}; commit {LOCK_COPY.name} before any other part', flush=True)
    return lock


def require_lock(copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock (LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy), its files
    checked; PermissionError otherwise (E147's)."""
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
    check_files(lock)
    lock['sha256'] = _sha256(copy)
    return lock


# ---------------------------------------------------------------------------
# step 0 and the score

def picks_identity(ps: Mapping[str, Pick]) -> pd.DataFrame:
    """E148's picks table reproduced from the rescore tables: per cell the held evaluation with the lowest L1 (the
    rescore's 'strength_sharing' megamat stage error) and the lowest L0 ('strength') against the fit half of E136's
    split, against E148's losses_picks.csv and the lock's picks; the stopped strength picks against the probe's."""
    from experiments import E148_megamat_other_views as M
    lp = pd.read_csv(H.results_dir(E148) / 'losses_picks.csv')
    rows = []
    for c in CELLS:
        cc = M.get_cell(c)
        rs = M.rescore_table(c)
        ev = M.cell_evals(c).set_index('eval')
        held = [int(i) for i in ev.index[ev['held']]]
        for L, meas in (('L1', 'strength_sharing'), ('L0', 'strength')):
            t = M._tab(rs, meas, cc.fit_half)
            got = int(t.loc[[i for i in held if i in t.index], 'stage_error'].idxmin())
            want = int(lp[(lp.cell == c) & (lp.loss == L) & (lp.split == 'e136')]['pick'].iloc[0])
            rows.append(dict(cell=c, what=f'{L} pick', got=got, e148=want, passed=got == want))
        st = next(q.eval for q in ps.values() if q.cell == c and q.loss == 'L0_stopped')
        rows.append(dict(cell=c, what='strength pick stopped early', got=st, e148=PROBE_STOPPED[c],
                         passed=st == PROBE_STOPPED[c]))
        hp = str(lp[(lp.cell == c) & (lp.loss == 'L1') & (lp.split == 'e136')]['holds_part_other_half'].iloc[0])
        rows.append(dict(cell=c, what="megamat's part of \"holds\" at L1's pick (E148)", got=hp == 'True',
                         e148=PROBE_HOLDS_PART[c], passed=(hp == 'True') == PROBE_HOLDS_PART[c]))
    return pd.DataFrame(rows)


def e145_identity() -> pd.DataFrame:
    """E145's four classes reproduced by this score's path from E145's saved reads (E145's `score_cell` given the
    classed point as another point: its name, loader and fit record, no repeats, no own wirings): per cell the class
    and the largest difference of every comparison's change against E145's classes.json."""
    from experiments import E145_score as S
    e145 = json.loads((H.results_dir(E145) / 'classes.json').read_text())
    rows = []
    for c in CELLS:
        ref = e145['cells'][c]['cls']
        out = S.score_cell(c, beside=False, name=f'E149check_{c}', loader=S.cell_loader(c), fit=S.cell_fit(c),
                           own=False)
        got = out['rec']['cls']
        diffs = [abs(float(got['megamat']['change']) - float(ref['megamat']['change']))]
        for grp in ('stages', 'panels', 'guard'):
            for k, v in (ref.get(grp) or {}).items():
                g = (got.get(grp) or {}).get(k) or {}
                if v.get('complete') and g.get('complete'):
                    diffs.append(abs(float(g['change']) - float(v['change'])))
        rows.append(dict(cell=c, cls=got.get('cls'), cls_e145=ref.get('cls'), same_class=got.get('cls') == ref.get('cls'),
                         max_abs_diff=float(max(diffs)), n_compared=len(diffs),
                         passed=got.get('cls') == ref.get('cls') and max(diffs) == 0.0))
    return pd.DataFrame(rows)


SETTINGS_SETS: Tuple[str, ...] = ('settings', 'settings_without_e135', 'inhadd1000', 'family_norm')


def settings_sets() -> Dict[str, List[str]]:
    """The saved settings' sets of E148 (E143's settings with role 'setting', without E135's four, E143's two calyx
    groups)."""
    from experiments import E143_megamat_fly_sampling as E143m
    return {'settings': [x.name for x in E143m.SETTINGS if x.role == 'setting'],
            'settings_without_e135': [x.name for x in E143m.SETTINGS if x.role == 'setting' and x.source != 'E135'],
            **{g: list(v) for g, v in E143m.CALYX_GROUPS.items()}}


def own_values(stage: str, subset: Sequence[int], views, names: Sequence[str]) -> pd.Series:
    """The saved settings' values (the mean over T of each wiring's error) at a stage on `views` against one subset of
    the stage's flies, by the fits' own reading (the subset's own flies set the curve, noise and criterion: E148's
    'sub:' readings of the settings' views; all the flies' reading for every fly)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    n = len(M.stage_flies(stage).flies)
    s = tuple(sorted(int(i) for i in subset))
    rd = 'all' if s == tuple(range(n)) else M.sub_name(s)
    sd = M._side(M.SETTINGS_CELL, stage, rd, 'T')
    e = M.view_errors(sd, E143m.half_weights(n, [s]), views)
    v = E143m.values_of(e, sd.rows).iloc[0]
    return pd.Series({nm: float(v.get(f'settings:{nm}', np.nan)) for nm in names})


def saved_split_consistency() -> pd.DataFrame:
    """The saved settings' consistencies by the fits' own reading on the splits whose halves E148's views read by their
    own flies (E136's split at the PN stages, the claws' and somata's three splits), per stage, view and set, with
    E148's read-once values on the same splits beside (views_decided.csv)."""
    from experiments import E148_megamat_other_views as M
    vd = pd.read_csv(H.results_dir(E148) / 'views_decided.csv')
    sets = settings_sets()
    rows = []
    for st in LOSS_STAGES:
        sp = M.stage_splits_of(st)
        e136i = M.e136_split_index(st)
        idx = range(len(sp)) if st in M.CALYX_STAGES else [e136i]
        for v in list(M.stage_views(st)) + [M.ALL]:
            vs = v if v == M.ALL else (v,)
            for i in idx:
                a, b = sp[i]
                for k, names in sets.items():
                    va, vb = own_values(st, a, vs, names), own_values(st, b, vs, names)
                    once = vd[(vd.stage == st) & (vd.view == v) & (vd.set == k) & (vd.split == i)]
                    rows.append(dict(stage=st, view=v, set=k, split=i, e136=i == e136i, rho_own=M._rho(va, vb),
                                     rho_read_once=float(once['rho'].iloc[0]) if len(once) else np.nan,
                                     n=int(va.notna().sum())))
    return pd.DataFrame(rows)


def consistency_summary(df: pd.DataFrame) -> pd.DataFrame:
    """Per stage, view and set: median and minimum over its splits under each reading, "is decided" under each
    (E148's rule), and whether the class moves between the readings."""
    from experiments import E148_megamat_other_views as M
    rows = []
    for (st, v, k), g in df.groupby(['stage', 'view', 'set'], sort=False):
        d_own, d_once = M.decided(g.rho_own), M.decided(g.rho_read_once)
        rows.append(dict(stage=st, view=v, set=k, n_splits=len(g), median_own=float(g.rho_own.median()),
                         min_own=float(g.rho_own.min()), median_read_once=float(g.rho_read_once.median()),
                         min_read_once=float(g.rho_read_once.min()), decided_own=d_own, decided_read_once=d_once,
                         moves=d_own != d_once))
    return pd.DataFrame(rows)


def part_step0() -> dict:
    """Step 0 (no simulation): the identities (the picks against E148's table and the probe, step0_identities.csv; E145's
    four classes by this score's path from E145's saved reads, step0_e145_classes.csv), the saved settings'
    consistencies by the fits' own reading on the saved splits (step0_settings_splits.csv and _summary.csv), L1's
    spread, and the prediction per pick (prediction.json, the lock's, written before any read); step0.json."""
    t0 = time.time()
    lock = require_lock()
    ps = picks(lock)
    pid = picks_identity(ps)
    probe = probe_values(ps)
    _write_csv(pid, 'step0_identities.csv')
    _write_csv(probe, 'step0_probe.csv')
    e145 = e145_identity()
    _write_csv(e145, 'step0_e145_classes.csv')
    sc = saved_split_consistency()
    summ = consistency_summary(sc)
    _write_csv(sc, 'step0_settings_splits.csv')
    _write_csv(summ, 'step0_settings_summary.csv')
    l1s = l1_spread()
    pp = results_dir() / 'prediction.json'
    if not pp.exists():
        if list(results_dir().glob('reads_*.csv')):
            raise RuntimeError('reads exist and prediction.json was not written: the lock holds the prediction')
        _write_json(pp, dict(lock['prediction'], written=_now(), host=_host(), from_lock=lock.get('sha256')))
    calyx = summ[summ.stage.isin(['kc_claw', 'kc_soma']) & summ.set.isin(['settings', 'inhadd1000'])]
    g = bool(calyx['moves'].any())
    rec = dict(part='step0', identities_passed=bool(pid['passed'].all()), probe_reproduced=bool(probe['reproduced'].all()),
               e145_classes_reproduced=bool(e145['passed'].all()), e145=e145.to_dict('records'),
               l1_spread=l1s, settings_moves=calyx[calyx['moves']][['stage', 'view', 'set']].to_dict('records'),
               g=g, every_split_anew='waits: the settings read anew on every split\'s halves (--part step0_views)',
               seconds=round(time.time() - t0, 1), host=_host(), time=_now(), lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'step0.json', rec)
    provenance('step0', lock)
    return rec


# ---------------------------------------------------------------------------
# step 0: the saved settings read anew on every split's halves by the fits' own reading

ANEW_CELL = 'settings_e149'      # the name the anew views take in E148's view cache (E148's `model_rows`)


def anew_readings() -> Dict[str, Dict[str, Tuple[int, ...]]]:
    """Per stage, every reading the anew views need: all the flies and each half of every split of the stage's flies
    (E143's `stage_splits`: 70 subsets at the PN dendrites, 20 at the boutons, 6 at the claws and the somata)."""
    from experiments import E148_megamat_other_views as M
    out = {}
    for st in LOSS_STAGES:
        n = len(M.stage_flies(st).flies)
        r = {'all': tuple(range(n))}
        for a, b in M.stage_splits_of(st):
            r[M.sub_name(a)] = tuple(sorted(a))
            r[M.sub_name(b)] = tuple(sorted(b))
        out[st] = r
    return out


def anew_views_path() -> Path:
    d = results_dir() / 'views'
    d.mkdir(parents=True, exist_ok=True)
    return d / 'settings_every_split.parquet'


def part_step0_views() -> dict:
    """Step 0 beside: the saved settings (E148's 'settings' runs: E143's settings on T, the family on all eight wirings,
    E145's classed points) read anew with every half of every split of each stage's flies setting its own curve, noise
    and criterion (E148's `read_views` with `anew_readings`), resumable per setting in outputs/.../step0_views/, written
    to results/.../views/settings_every_split.parquet with a summary."""
    from experiments import E148_megamat_other_views as M
    from kcq import stage_readings as R
    t0 = time.time()
    lock = require_lock()
    elock = R.require_lock()
    commits = {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}
    rd = anew_readings()
    chunks = local_dir('step0_views')
    todo = M.setting_runs()
    done = []
    with M._in_views():
        for nm, runs in todo.items():
            path = chunks / f'{nm.replace(":", "__")}.parquet'
            if not runs:
                continue
            if not path.exists():
                df = M.read_views(runs, nm, elock, readings=rd)
                df.insert(0, 'cell', ANEW_CELL)
                df.insert(2, 'eval', -1)
                df.to_parquet(path, index=False)
                print(f'E149 step0 views {nm}: {len(runs)} wirings, {time.time() - t0:.0f} s', flush=True)
            done.append(nm)
    df = pd.concat([pd.read_parquet(f) for f in sorted(chunks.glob('*.parquet'))], ignore_index=True)
    df = M._categorical(df[list(M.VIEW_COLUMNS)])
    out = anew_views_path()
    tmp = out.with_name(f'.{out.name}.{_host()}.{os.getpid()}.tmp')
    df.to_parquet(tmp, index=False, compression='zstd')
    os.replace(tmp, out)
    rec = dict(part='step0_views', names=done, n=len(done), seconds=round(time.time() - t0, 1), host=_host(),
               time=_now(), readings={k: len(v) for k, v in rd.items()}, lock_sha256=lock.get('sha256'), **commits)
    _write_json(results_dir() / 'step0_views.json', rec)
    return rec


def _anew_loaded():
    from experiments import E148_megamat_other_views as M
    if ANEW_CELL not in M._VIEWS:
        p = anew_views_path()
        if not p.exists():
            raise FileNotFoundError(f'{p}: run --part step0_views first')
        M._VIEWS[ANEW_CELL] = pd.read_parquet(p)
    return M


def anew_values(stage: str, subsets: Sequence[Sequence[int]], views, names: Sequence[str],
                wirings: Sequence[str] = T_WIRINGS) -> np.ndarray:
    """References x names: each saved setting's (or point's) value at a stage on `views` against each subset of the
    stage's flies, each subset read by its own flies (the anew views): the mean over `wirings` of each wiring's error."""
    from experiments import E143_megamat_fly_sampling as E143m
    M = _anew_loaded()
    n = len(M.stage_flies(stage).flies)
    out = np.full((len(subsets), len(names)), np.nan)
    for k, sub in enumerate(subsets):
        s_ = tuple(sorted(int(i) for i in sub))
        rd = 'all' if s_ == tuple(range(n)) else M.sub_name(s_)
        sd = M._side(ANEW_CELL, stage, rd, 'each')
        e = M.view_errors(sd, E143m.half_weights(n, [s_]), views)
        v = E143m.values_of(e, sd.rows, wirings).iloc[0]
        out[k] = [float(v.get(f'{ANEW_CELL}:{nm}', np.nan)) for nm in names]
    return out


def anew_per_wiring(stage: str, sub: Sequence[int], views, name: str, wirings: Sequence[str]) -> Dict[str, float]:
    """One point's per-wiring errors at a stage against one subset, read by its own flies (the anew views)."""
    from experiments import E143_megamat_fly_sampling as E143m
    M = _anew_loaded()
    n = len(M.stage_flies(stage).flies)
    s_ = tuple(sorted(int(i) for i in sub))
    rd = 'all' if s_ == tuple(range(n)) else M.sub_name(s_)
    sd = M._side(ANEW_CELL, stage, rd, 'each')
    e = M.view_errors(sd, E143m.half_weights(n, [s_]), views)[0]
    return {w: float(e[sd.rows.get_loc((f'{ANEW_CELL}:{name}', w))]) for w in wirings
            if (f'{ANEW_CELL}:{name}', w) in sd.rows}


def every_split_consistency() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """The saved settings' consistencies by the fits' own reading on every split of every stage (the anew views) per
    stage, view and set, beside E148's read-once values (views_decided.csv); and the megamat stage error on strength
    on E143's 200 joint splits and E136's, by the fits' own reading, over each set (with E143's read-once table beside
    for the 23)."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    vd = pd.read_csv(H.results_dir(E148) / 'views_decided.csv')
    sets = settings_sets()
    allnames = sorted({n for v in sets.values() for n in v})
    rows = []
    vals = {}
    for st in LOSS_STAGES:
        sp = M.stage_splits_of(st)
        e136i = M.e136_split_index(st)
        for v in list(M.stage_views(st)) + [M.ALL]:
            vs = v if v == M.ALL else (v,)
            A = anew_values(st, [a for a, _ in sp], vs, allnames)
            B = anew_values(st, [b for _, b in sp], vs, allnames)
            if v == 'strength':
                vals[st] = (A, B)
            for i in range(len(sp)):
                for k, names in sets.items():
                    ix = [allnames.index(n) for n in names]
                    once = vd[(vd.stage == st) & (vd.view == v) & (vd.set == k) & (vd.split == i)]
                    rows.append(dict(stage=st, view=v, set=k, split=i, e136=i == e136i,
                                     rho_own=M._rho(A[i, ix], B[i, ix]),
                                     rho_read_once=float(once['rho'].iloc[0]) if len(once) else np.nan))
    js = M.joint_splits_for(True)
    jrows = []
    ea = np.sqrt(np.mean([vals[st][0][js[st].to_numpy(dtype=int)] ** 2 for st in LOSS_STAGES], axis=0))
    eb = np.sqrt(np.mean([vals[st][1][js[st].to_numpy(dtype=int)] ** 2 for st in LOSS_STAGES], axis=0))
    ref = pd.read_csv(H.results_dir(E143) / 'splits_joint_consistency.csv')
    for j in range(len(js)):
        for k, names in sets.items():
            ix = [allnames.index(n) for n in names]
            jrows.append(dict(set=k, joint=int(js['joint'].iloc[j]), e136=bool(js['e136'].iloc[j]),
                              rho_own=M._rho(ea[j, ix], eb[j, ix]),
                              rho_read_once=float(ref[{'settings': 'rho', 'settings_without_e135': 'rho_without_e135'}[k]]
                                                  .iloc[j]) if k in ('settings', 'settings_without_e135') and j < len(ref)
                              else np.nan))
    del E143m
    return pd.DataFrame(rows), pd.DataFrame(jrows)


def classed_points_joint(cl145: Optional[Mapping] = None) -> pd.DataFrame:
    """Megamat's part of the four L0 classed points' classes on E143's 200 joint splits and E136's, each half read by
    its own flies (the anew views): per cell, joint split and half, E136's `compare` of the classed point (E145_<cell>)
    with the family on the cell's read wirings, with E136's spreads as scored, the megamat stage error on strength's
    fall beyond the bar and the control fall, no stage worse than its spread, the claws' and somata's errors over all
    views not worse ('part')."""
    from experiments import E136_stage_population_fit as F
    from experiments import E145_stage_fit_replication as E
    from experiments import E148_megamat_other_views as M
    e136c = json.loads((H.results_dir(E136) / 'measure_strength' / 'classes.json').read_text())
    sp, spa = e136c['spreads'], e136c['beside']['spreads_all_views']
    cf = float(json.loads((H.results_dir(E145) / 'E145_lock.json').read_text())['yardsticks']['control_fall'])
    js = M.joint_splits_for(True)
    split_of = {st: M.stage_splits_of(st) for st in LOSS_STAGES}
    rows = []
    for c in CELLS:
        ws = E.get_cell(c).read_wirings()
        cache = {}
        for j in range(len(js)):
            for hi, h in enumerate('ab'):
                per = {}
                for st in LOSS_STAGES:
                    sub = split_of[st][int(js[st].iloc[j])][hi]
                    for vk, views in (('strength', ('strength',)), ('all', M.ALL)):
                        key = (st, tuple(sub), vk)
                        if key not in cache:
                            cache[key] = (anew_per_wiring(st, sub, views, f'E145_{c}', ws),
                                          anew_per_wiring(st, sub, views, 'family', ws))
                        per[(st, vk)] = cache[key]
                stage_a = {w: float(np.sqrt(np.mean([per[(st, 'strength')][0][w] ** 2 for st in LOSS_STAGES])))
                           for w in ws}
                stage_f = {w: float(np.sqrt(np.mean([per[(st, 'strength')][1][w] ** 2 for st in LOSS_STAGES])))
                           for w in ws}
                m = F.compare(stage_a, stage_f, sp['stage'], ws)
                worse = [st for st in LOSS_STAGES
                         if F.compare(per[(st, 'strength')][0], per[(st, 'strength')][1], sp[st], ws)
                         .get('worse_than_spread')]
                gworse = [st for st in ('kc_claw', 'kc_soma')
                          if F.compare(per[(st, 'all')][0], per[(st, 'all')][1], spa[st], ws).get('worse_than_spread')]
                fall = -float(m['change'])
                part = bool(m['improves'] and fall > cf and not worse and not gworse)
                rows.append(dict(cell=c, joint=int(js['joint'].iloc[j]), e136=bool(js['e136'].iloc[j]), half=h,
                                 fall=fall, se=float(m['se']), stages_worse=','.join(worse), guard_worse=','.join(gworse),
                                 part=part))
    return pd.DataFrame(rows)


def part_step0_splits() -> dict:
    """Step 0 on the anew views: every split's consistencies and the joint splits' (step0_every_split.csv,
    step0_every_split_summary.csv, step0_joint.csv) and the classed points' megamat part on the joint splits
    (step0_classed_joint.csv), with (g) (the class of a calyx view over the nine settings or the 23 moving between the
    readings) in step0.json."""
    lock = require_lock()
    t0 = time.time()
    df, jdf = every_split_consistency()
    summ = consistency_summary(df)
    _write_csv(df, 'step0_every_split.csv')
    _write_csv(summ, 'step0_every_split_summary.csv')
    _write_csv(jdf, 'step0_joint.csv')
    cp = classed_points_joint()
    _write_csv(cp, 'step0_classed_joint.csv')
    drawn = cp[~cp['e136']]
    shares = drawn.groupby(['cell', 'half'])['part'].mean().unstack().to_dict('index')
    gsets = ['settings', 'settings_without_e135', 'inhadd1000']
    moved = summ[summ.set.isin(gsets) & summ['moves']]
    jd = jdf[~jdf['e136']]
    from experiments import E148_megamat_other_views as M
    joint = {k: dict(median=float(g.rho_own.median()), min=float(g.rho_own.min()), decided=M.decided(g.rho_own),
                     median_read_once=float(g.rho_read_once.median()) if g.rho_read_once.notna().any() else None,
                     min_read_once=float(g.rho_read_once.min()) if g.rho_read_once.notna().any() else None)
             for k, g in jd.groupby('set')}
    s0p = results_dir() / 'step0.json'
    s0 = json.loads(s0p.read_text()) if s0p.exists() else {}
    moves = moved[['stage', 'view', 'set']].to_dict('records')
    joint_moves = [k for k in ('settings', 'settings_without_e135') if k in joint and joint[k]['min_read_once'] is not None
                   and joint[k]['decided'] != M.decided(jd[jd.set == k].rho_read_once)]
    s0.update(every_split=dict(moves=moves, joint=joint, joint_moves=joint_moves, classed_shares=shares,
                               seconds=round(time.time() - t0, 1), time=_now(), host=_host()),
              g=bool(moves) or bool(joint_moves), g_rule="the lock's first revision")
    _write_json(s0p, s0)
    provenance('step0_splits', lock)
    return s0['every_split']


# ---------------------------------------------------------------------------
# step 2's extended input, read by E102's rules (E139's `beside_readings`)

def extended_root(pick: str, where: str = 'local', lock: Optional[Mapping] = None) -> Path:
    """The root of a pick's extended runs, whose B/<E102 step tag>/ is `extended_dir` (E139's `beside_readings`
    `root_of`)."""
    return extended_dir(pick, where, lock).parent.parent


def silences(row: Mapping) -> Optional[bool]:
    """(f)'s "silences the KCs at low concentration" (the lock's second revision): E102's low-concentration class is
    'further' with APL on or with APL off; None where the extended runs are not read."""
    cls = [row.get('low_class_on'), row.get('low_class_off')]
    cls = [c for c in cls if isinstance(c, str)]
    if not cls:
        return None
    return bool('further' in cls)


def extended_readings(lock: Optional[Mapping] = None, readings=None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Step 2's extended runs of the four L1 picks read by E102's rules (E139's `beside_readings` with this experiment's
    `extended_root`, as E141 read its beside step: E98's verdict on the flies' APL along concentration, E100's W1,
    E101's X2, the KCs at low concentration with E102's class against C2's), beside E139's A1 and B at 1000 and E102's
    own rows of its identity point and of F at 1000; each row's `silences`. Returns (summary, per wiring); `readings`
    (tests) stands in for E139's `beside_readings`."""
    from experiments import E139_normalization_ladder as E139m
    readings = E139m.beside_readings if readings is None else readings
    ps = picks(lock)
    names = [p.name for p in l1_picks(ps)]
    have = [n for n in names if (extended_root(n, 'archive', lock) / 'B').is_dir()
            or (extended_root(n, 'local', lock) / 'B').is_dir()]
    own, own_w = readings(have, root_of=lambda n, where: extended_root(n, where, lock), source='E149:step2',
                          e102_rows=False) if have else (pd.DataFrame(), pd.DataFrame())
    ref, ref_w = readings(['B_inhadd1000', 'A1'])
    ext = pd.concat([x for x in (own, ref) if len(x)], ignore_index=True, sort=False) if len(own) or len(ref) \
        else pd.DataFrame()
    ext_w = pd.concat([x for x in (own_w, ref_w) if len(x)], ignore_index=True, sort=False) if len(own_w) or len(ref_w) \
        else pd.DataFrame()
    if len(ext):
        ext['silences'] = [silences(r) for r in ext.to_dict('records')]
    missing = [n for n in names if n not in set(have)]
    ext.attrs['missing'] = missing
    return ext, ext_w


# the views a pick is read on beside the adopted measure: name -> E136's views argument (None every view)
VIEW_SETS: Dict[str, Optional[Tuple[str, ...]]] = {'strength': ('strength',), 'sharing': ('sharing',),
                                                   'L1': ('strength', 'sharing'), 'all': None}
HALF_NAMES: Dict[Optional[str], str] = {'held': 'read', 'fit': 'fit', None: 'all'}


def pick_step(p: Pick) -> int:
    """The step whose reads score a pick: 1 for L1's picks, 2 for F's L0 pick, 3 for a stopped strength pick."""
    return {'L1': 1, 'L0': 2, 'L0_stopped': 3}[p.loss]


def variant_name(p: Pick) -> str:
    """A pick's name with E136 ('E149_<pick>')."""
    return f'E149_{p.name}'


def held_rows(p: Pick, reads: Optional[pd.DataFrame] = None) -> Dict[str, dict]:
    """A pick's reads' rows in its scoring step, by tag (`reads_table`)."""
    reads = reads_table() if reads is None else reads
    tags = {pt.tag for pt in pick_points(pick_step(p), p)}
    x = reads[reads['tag'].isin(tags)] if len(reads) else reads
    return {str(r['tag']): dict(r) for _, r in x.iterrows()}


def pick_loader(p: Pick, rows: Mapping[str, Mapping], load=None):
    """The loader of a pick's reads for E136's `register_variant`: a read of its scoring step on a panel and wiring
    (megamat on the cell's read wirings only), None if absent or unheld (an unheld read is left out and counted).
    `load(pt)` reads a Point's runs (default `load_read`)."""
    load = load_read if load is None else load
    step = pick_step(p)

    def loader(pt, claw_after: bool = False):
        if pt.panel == 'megamat' and pt.wiring not in p.read:
            return None
        q = Point(step, p.name, pt.panel, pt.wiring)
        r = rows.get(q.tag)
        if r is None or not is_held(r):
            return None
        return load(q)
    return loader


def megamat_held(p: Pick, rows: Mapping[str, Mapping]) -> Tuple[List[str], List[str], List[str]]:
    """(the read wirings whose megamat read is held, those unheld, those missing)."""
    step = pick_step(p)
    held, unheld, missing = [], [], []
    for w in p.read:
        r = rows.get(point_tag(p.name, 'megamat', w))
        (missing if r is None else held if is_held(r) else unheld).append(w)
    return held, unheld, missing


def pick_fit(p: Pick) -> dict:
    """A pick's record for E136's `classify`: its coordinates, and those within 2 % of a bound of E136's search (the
    entry: none)."""
    from experiments import E136_stage_population_fit as F
    return dict(best_eval=p.eval, best_z=dict(p.z), classed_z=dict(p.z),
                at_bound=list(F.at_bound(list(COORDS), [p.z[k] for k in COORDS])), loss=p.loss)


def compare(a: Mapping[str, float], b: Mapping[str, float], spread: float, wirings: Sequence[str]) -> dict:
    """E136's `compare` of two points' per-wiring values over `wirings` (the change a - b, its standard error)."""
    from experiments import E136_stage_population_fit as F
    return F.compare(a, b, spread, wirings)


def sharing_transfers(c: Mapping, spread: float) -> Optional[bool]:
    """"The gain on sharing transfers": the somata's sharing error below the family's by more than twice the standard
    error and by more than its spread (`c`: `compare`'s record of the pick against the family)."""
    if not c or not c.get('complete'):
        return None
    return bool(c['change'] < -IMPROVE_SE * c['se'] and -c['change'] > spread)


def better_where_neither_chosen(c1: Mapping, c0: Mapping) -> Optional[bool]:
    """"The better megamat point where neither was chosen": the pick below E145's classed point on L1 by more than the
    bar (`c1`) and not above it on L0 by more than the bar (`c0`)."""
    if not c1 or not c0 or not c1.get('complete') or not c0.get('complete'):
        return None
    return bool(c1['change'] < -IMPROVE_SE * c1['se'] and not c0['change'] > IMPROVE_SE * c0['se'])


def realism_together(apl: pd.DataFrame) -> dict:
    """The bands on a pick's eight APL16 reads together: the means of the bands' statistics flagged by
    kcq.apl_effect's `realism_flag` (the lock's judgment), beside each wiring's own flags."""
    from kcq import apl_effect as A
    cols = ('rate_on', 'rate_off', 'rate_rho_on', 'opk_on_tv', 'opk_off_tv')
    if not len(apl) or not set(cols) <= set(apl.columns):
        return dict(n=0, flag=None)
    m = {k: float(apl[k].mean()) for k in cols}
    flag = A.realism_flag(m['rate_on'], m['rate_off'], m['rate_rho_on'], m['opk_on_tv'], m['opk_off_tv'],
                          units='noise')
    each = {str(r.wiring): (r.realism_flag if isinstance(r.realism_flag, str) else '') for r in apl.itertuples()} \
        if 'realism_flag' in apl else {}
    return dict(n=int(len(apl)), means=m, ratio=m['rate_off'] / m['rate_on'] if m['rate_on'] > 0 else np.nan,
                flag=flag if isinstance(flag, str) else '', each=each)


def view_values(F, names: Sequence[str], stages: Sequence[str], wirings: Sequence[str]) -> pd.DataFrame:
    """Inside a cell: each name's megamat stages on `wirings` against the read half, the fit half and all the flies,
    under every view set of VIEW_SETS: one row per name, half, view set and wiring (and 'common'), with the stage
    error and each stage's."""
    from kcq import stage_readings as R
    lock = R.require_lock()
    rows = []
    for n in names:
        for half in ('held', 'fit', None):
            runs = F.megamat_runs(n, wirings, half)
            if runs is None:
                continue
            for vk, views in VIEW_SETS.items():
                # E136's `score_megamat` without its strength split (which needs the strength parts)
                sc = F.StageLoss(stages, F.Flies(half, stages, views=views), lock, split=False)(runs)
                for w in wirings:
                    rows.append(dict(name=n, half=HALF_NAMES[half], views=vk, wiring=w, stage=sc[f'stage_error_{w}'],
                                     **{st: sc[f'{st}_error_{w}'] for st in stages}))
                rows.append(dict(name=n, half=HALF_NAMES[half], views=vk, wiring='common', stage=sc['stage_error'],
                                 **{st: sc[f'{st}_error'] for st in stages}))
    return pd.DataFrame(rows)


def _per_wiring(v: pd.DataFrame, name: str, views: str, col: str, wirings: Sequence[str], half: str = 'read'):
    x = v[(v.name == name) & (v.views == views) & (v.half == half) & v.wiring.isin(list(wirings))]
    return {str(r.wiring): float(getattr(r, col)) for r in x.itertuples()}


def l1_spread() -> float:
    """L1's spread (the lock's judgment): the SD over the family's eight wirings of its megamat stage error on strength
    and sharing against E136's held-out half (E136's reading, outside any cell)."""
    from experiments import E145_stage_fit_replication as E
    with E.e136() as F:
        sc = F.score_megamat(F.FAMILY, F.LOSS_STAGES, 'held', F.WIRINGS, views=VIEW_SETS['L1'])
        return float(np.std([sc[f'stage_error_{w}'] for w in F.WIRINGS], ddof=1))


def score_pick(p: Pick, lock: Optional[Mapping] = None, reads: Optional[pd.DataFrame] = None,
               spreads: Optional[Mapping] = None) -> dict:
    """One pick scored as E145 scored a cell (E145's `score_cell` with the pick's reads as its point, inside E145's
    `e136_cell`): E136's classes with E139's price against the unrefitted family where the cell is read, rule 3's
    guard, the held-out panels, the somata without aa, E137's readings and the sites; beside it every view set against
    the read half, the fit half and all the flies for the pick, the family and E145's classed point (`view_values`),
    and the entry's per-pick classes. An unheld read is left out and counted; with more than one megamat read unheld,
    or the eight APL16 reads together outside a band, the pick has no class. Returns dict(rec, tables)."""
    from experiments import E145_score as S
    from experiments import E145_stage_fit_replication as E
    lock = require_lock() if lock is None else lock
    ys = dict(lock['yardsticks'], **(spreads or {}))
    rows = held_rows(p, reads)
    held, unheld, missing = megamat_held(p, rows)
    other_unheld = [t for t, r in rows.items() if not is_held(r) and parse_tag(t)[1] != 'megamat']
    loader = pick_loader(p, rows)
    name = variant_name(p)
    use = held if len(held) >= 3 else None
    out = S.score_cell(p.cell, beside=True, name=name, loader=loader, fit=pick_fit(p), own=False,
                       read_wirings=use if use and len(use) < 4 else None)
    rec, tables = out['rec'], out['tables']
    cl_loader = S.cell_loader(p.cell)
    with E.e136_cell(p.cell) as F, S._registered(F, name, loader), S._read_wirings(F, use if use and len(use) < 4
                                                                                    else None):
        v145 = S.register_cell(F, p.cell, cl_loader)
        ws = tuple(F.T_WIRINGS)
        vv = view_values(F, [F.FAMILY, name, v145], rec['stages'], ws)
    fam = F.FAMILY
    c_sh = compare(_per_wiring(vv, name, 'sharing', 'kc_soma', ws), _per_wiring(vv, fam, 'sharing', 'kc_soma', ws),
                   float(ys['sharing_spread_somata']), ws)
    c1 = compare(_per_wiring(vv, name, 'L1', 'stage', ws), _per_wiring(vv, v145, 'L1', 'stage', ws),
                 float(ys['l1_spread']), ws) if ys.get('l1_spread') is not None else {}
    c0 = compare(_per_wiring(vv, name, 'strength', 'stage', ws), _per_wiring(vv, v145, 'strength', 'stage', ws),
                 float(ys['spreads']['stage']), ws)
    apl = tables.get('apl16', pd.DataFrame())
    apl = apl[apl['arm'] == name] if len(apl) and 'arm' in apl else apl
    real = realism_together(apl)
    reasons = list(rec['cls'].get('reasons') or [])
    if len(unheld) > 1:
        reasons.append(f'{len(unheld)} megamat reads unheld')
    if real.get('flag'):
        reasons.append(f"the eight APL16 reads together outside a band: {real['flag']}")
    if missing:
        reasons.append(f'megamat reads missing: {missing}')
    cls = rec['cls'].get('cls') if not reasons or reasons == list(rec['cls'].get('reasons') or []) else 'no class'
    fall = S.fall_repeats_in(rec, float(ys['control_fall'])) if rec['cls'].get('megamat') else None
    m = rec['cls'].get('megamat') or {}
    rec.update(pick=p.name, loss=p.loss, eval=p.eval, step=pick_step(p), cls_e136=rec['cls'].get('cls'), cls_final=cls,
               no_class_reasons=reasons, megamat_held=held, megamat_unheld=unheld, megamat_missing=missing,
               other_unheld=other_unheld, read_on=list(ws),
               classes=dict(fall_transfers=fall, sharing_transfers=sharing_transfers(c_sh, float(ys['sharing_spread_somata'])),
                            better_where_neither_chosen=better_where_neither_chosen(c1, c0),
                            holds_part=bool(rec['cls'].get('improves')), holds=cls == 'holds',
                            panel_worse=list(rec['cls'].get('panel_worse') or [])),
               compare_sharing_somata=c_sh, compare_l1_vs_e145=c1, compare_l0_vs_e145=c0, realism_together=real,
               beside=dict(four_factor_control=dict(
                   fall=-float(m['change']) if m.get('complete') else None,
                   control_fall=float(ys['control_fall_beside_four_factor']),
                   fall_transfers=bool(m.get('complete') and -m['change'] > IMPROVE_SE * m['se']
                                       and -m['change'] > float(ys['control_fall_beside_four_factor'])))))
    rec['beside']['e147_spreads'] = e147_reclass(rec)
    tables['views'] = vv.assign(cell=p.cell, pick=p.name)
    tables['stage_table_saved'] = saved_stage_table(p)
    return dict(rec=rec, tables=tables)


def e147_reclass(rec: Mapping) -> dict:
    """Beside, classing nothing: the pick's class recomputed with E147's spreads over model flies (E147's
    `classes_with_spreads`, its strength and guard spreads, on the pick's record as E145's records are read)."""
    from experiments import E147_megamat_input_flies as E147m
    try:
        e147 = json.loads((H.results_dir(E147) / 'classes.json').read_text())
        spm = e147.get('spreads_model_flies_megamat') or {}
        t = E147m.classes_with_spreads(spm.get('strength') or {}, spm.get('guard') or {},
                                       tables={E145: {'classes': {rec['pick']: rec['cls']}}})
        return t.iloc[0].to_dict() if len(t) else {}
    except Exception as e:      # a description only
        return dict(error=f'{type(e).__name__}: {e}')


def saved_stage_table(p: Pick) -> pd.DataFrame:
    """Beside: the pick's saved evaluation on its four searched wirings against all the flies (E148's views, read once,
    which for all the flies is E136's own reading), per wiring, stage and view set; empty without E148's views."""
    from experiments import E143_megamat_fly_sampling as E143m
    from experiments import E148_megamat_other_views as M
    if not M.have_views(p.cell):
        return pd.DataFrame()
    rows = []
    for st in LOSS_STAGES:
        m = M.model_rows(p.cell, st, 'all', names=[f'e{p.eval}'], common=True, each=True)
        if not len(m):
            continue
        sd = M.make_side(st, m)
        W = E143m.half_weights(len(sd.flies), [tuple(range(len(sd.flies)))])
        for vk, views in VIEW_SETS.items():
            e = M.view_errors(sd, W, M.ALL if views is None else views)[0]
            for (nm, w), x in zip(sd.rows, e):
                rows.append(dict(pick=p.name, cell=p.cell, wiring=w, stage=st, views=vk, half='all', error=float(x)))
    return pd.DataFrame(rows)


def experiment_classes(recs: Mapping[str, Mapping]) -> dict:
    """The entry's classes over the four L1 picks and the outcome letters (the first of (a) to (d), then (e) to (g)
    beside; (f) from the picks' bands, (g) from step 0)."""
    l1 = {k: r for k, r in recs.items() if r.get('loss') == 'L1'}
    c = {k: r['classes'] for k, r in l1.items()}
    n_fall = sum(bool(v['fall_transfers']) for v in c.values())
    n_sh = sum(bool(v['sharing_transfers']) for v in c.values())
    n_hold = sum(bool(v['holds']) for v in c.values())
    n_mo = sum(bool(v['fall_transfers']) and bool(v['panel_worse']) for v in c.values())
    by_half = {}
    for k, r in l1.items():
        by_half.setdefault(r.get('read_half'), []).append(bool(r['classes']['holds_part']))
    rh = bool(len(by_half) == 2 and any(all(v) for v in by_half.values()) and any(not any(v) for v in by_half.values()))
    out = dict(n_picks=len(l1), fall_transfers=n_fall, sharing_transfers=n_sh, holds=n_hold,
               hold_found_twice=n_hold >= 2, megamat_only_under_l1=n_mo >= 3, read_half=rh,
               holds_part_by_read_half={str(k): v for k, v in by_half.items()},
               better_where_neither_chosen={k: v['better_where_neither_chosen'] for k, v in c.items()})
    letters = []
    if n_hold >= 2:
        letters.append('a')
    elif n_fall >= 3 and n_sh >= 3:
        letters.append('b')
    elif len(l1) - n_sh >= 2:
        letters.append('c')
    elif n_fall < 3 and n_sh >= 3:
        letters.append('d')
    if rh:
        letters.append('e')
    if any((r.get('realism_together') or {}).get('flag') or any((r.get('realism_together') or {}).get('each', {}).values())
           or bool((r.get('low_concentration') or {}).get('silences')) for r in recs.values()):
        letters.append('f')
    out['outcomes'] = letters
    return out


def part_score(steps: Sequence[int] = (1, 2, 3)) -> dict:
    """The score (designs 5 and 6, step 3's condition): every pick of `steps` whose scoring step has reads (`score_pick`),
    the entry's classes and outcome letters (classes.json, with step 0's (g) where step0.json gives it), the tables
    (score_<table>.csv) and provenance_score.json."""
    t0 = time.time()
    lock = require_lock()
    reads = reads_table()
    ys = dict(lock['yardsticks'])
    s0 = json.loads((results_dir() / 'step0.json').read_text()) if (results_dir() / 'step0.json').exists() else {}
    ys['l1_spread'] = s0.get('l1_spread') if s0.get('l1_spread') is not None else l1_spread()
    recs, tabs = {}, {}
    for p in picks(lock).values():
        if pick_step(p) not in steps or not held_rows(p, reads):
            continue
        out = score_pick(p, lock, reads, dict(l1_spread=ys['l1_spread']))
        recs[p.name] = out['rec']
        for k, t in out['tables'].items():
            if len(t):
                tabs.setdefault(k, []).append(t.assign(pick=p.name) if 'pick' not in t else t)
    for k, ts in tabs.items():
        _write_csv(pd.concat(ts, ignore_index=True), f'score_{k}.csv')
    ext, ext_w = extended_readings(lock)
    if len(ext):
        _write_csv(ext, 'score_beside_extended.csv')
    if len(ext_w):
        _write_csv(ext_w, 'score_beside_extended_wirings.csv')
    low = {str(r['variant']): dict(silences=r.get('silences'), **{k: r.get(k) for k in (
        'low_on', 'low_off', 'low_flies_on', 'low_flies_off', 'low_class_on', 'low_class_off', 'v2', 'v2_held', 'w1',
        'n_wirings')}) for r in (ext.to_dict('records') if len(ext) else []) if r.get('source') == 'E149:step2'}
    for k, r in recs.items():
        if k in low:
            r['low_concentration'] = low[k]
    ex = experiment_classes(recs) if recs else {}
    if s0.get('g') is not None and ex:
        if s0['g']:
            ex['outcomes'].append('g')
    if ex:
        ex['extended_missing'] = list(ext.attrs.get('missing') or [])
    complete = {p.name: len(held_rows(p, reads)) == len(pick_points(pick_step(p), p))
                for p in picks(lock).values() if pick_step(p) in (1, 2)}
    rec = dict(picks=recs, experiment=ex, complete=complete, l1_spread=ys['l1_spread'], time=_now(), host=_host(),
               lock_sha256=lock.get('sha256'))
    _write_json(results_dir() / 'classes.json', rec)
    provenance('score', lock, picks=list(recs), seconds=round(time.time() - t0, 1))
    return dict(picks={k: dict(cls=r['cls_final'], **r['classes']) for k, r in recs.items()}, experiment=ex)


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n')
    os.replace(tmp, path)


def _write_csv(df: pd.DataFrame, name: str) -> Path:
    path = results_dir() / name
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return path


def provenance(part: str, lock: Mapping, **extra) -> None:
    """provenance_<part>.json: the script, `H.code_commits()`, host, time, the lock's sha256 and `extra`."""
    _write_json(results_dir() / f'provenance_{part}.json',
                dict(part=part, script=SCRIPT, **H.code_commits(), host=_host(), time=_now(),
                     lock_sha256=lock.get('sha256'), **extra))


# ---------------------------------------------------------------------------
# the model-output archive's params.csv

VARIANT_READ_COLUMNS: Tuple[str, ...] = ('rate_on', 'rate_off', 'thr_factor', 'apl_factor', 'max_count_on',
                                         'max_count_off', 'target_on', 'target_off')


def run_kind(reading: str, pick: str, panel: str, wiring: str, step=None) -> str:
    """A description of an archived run (`write_variants`)."""
    cell, i = parse_pick(pick)
    if reading == 'identity':
        return (f"the identity run of pick {pick} (cell {cell}'s evaluation {i}) on searched wiring {wiring}, at the "
                "saved evaluation's own parameters, nothing re-held")
    what = {'extended': "E98's extended input (E102's part-B layout)"}.get(panel, f'the {panel} input')
    return (f"pick {pick} (cell {cell}'s evaluation {i}) read at fixed parameters on {what}, wiring {wiring}, both "
            f"response rates re-held (step {step})")


def _extended_rows() -> pd.DataFrame:
    """E139's rows of the extended reads (results/.../extended/reads_*.csv), the last per tag."""
    fs = [pd.read_csv(f) for f in sorted((results_dir() / EXTENDED).glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last')


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in results_dir(), for the model-output archive's params.csv: one row per run the archive holds
    (`arch`, default archive_dir(), written there by hal's runner from every host that ran it):
    - the identity runs, identity/<pick>/identity_<pick>_<wiring>_run.json;
    - the reads of steps 1 to 3, step<k>/<pick>/<panel>/<wiring>/<tag>_run.json;
    - step 2's extended runs, step2/<pick>/extended/B/<step>/<wiring>_point.json (E102's part-B layout; the tag is the
      files' prefix, the wiring, unique with its folder).
    A row has the tag (the files' variant name), the folder (subdir, relative to `arch`; part, its top folder), the cell,
    pick, loss, evaluation and step, the arm, panel and wiring, the reading ('identity', 'read' or 'extended'), a
    description (`run_kind`), the coordinates (z_<name>), both conditions' absolute parameters (E136's VARIANT_PARAMS;
    'off_<name>' with APL off), the PN terms, the read's response rates, hold factors and largest counts where its row
    gives them (VARIANT_READ_COLUMNS), and where and when it ran. (subdir, tag) is unique."""
    from experiments import E136_stage_population_fit as F
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    ext = _extended_rows()
    ext = ext.set_index('tag') if len(ext) else pd.DataFrame()
    runs = [(q, 'identity') for q in sorted(arch.glob('identity/*/*_run.json'))]
    runs += [(q, 'read') for q in sorted(arch.glob('step*/*/*/*/*_run.json'))]
    runs += [(q, EXTENDED) for q in sorted(arch.glob(f'step2/*/{EXTENDED}/B/*/*_point.json'))]
    rows = []
    for q, reading in runs:
        d = json.loads(q.read_text())
        sub = q.parent.relative_to(arch).as_posix()
        if reading == EXTENDED:
            tag, pick, panel, wiring = q.name[:-len('_point.json')], d.get('variant') or sub.split('/')[1], EXTENDED, \
                d.get('wiring')
            step, src = 2, (ext.loc[d['tag']] if len(ext) and d.get('tag') in ext.index else None)
        elif reading == 'identity':
            tag, pick, panel, wiring, step, src = d['tag'], d.get('pick'), d.get('panel'), d.get('wiring'), None, None
        else:
            tag = d['tag']
            pick, panel, wiring = parse_tag(tag)
            step = d.get('step', int(sub.split('/')[0][len('step'):]))
            src = reads.loc[tag] if len(reads) and tag in reads.index else None
        cell, i = parse_pick(pick)
        r = dict(tag=tag, variant=d.get('tag', tag), subdir=sub, part=sub.split('/')[0], cell=cell, pick=pick,
                 loss=d.get('loss'), eval=i, step=step, arm=d.get('arm'), panel=panel, wiring=wiring, reading=reading,
                 model=d.get('model'), kind=run_kind(reading, pick, panel, wiring, step))
        r.update({f'z_{k}': v for k, v in (d.get('z') or {}).items()})
        r.update({k: (d.get('params') or {}).get(k) for k in F.VARIANT_PARAMS})
        r.update({f'off_{k}': (d.get('params_off') or {}).get(k) for k in F.VARIANT_PARAMS})
        pn = d.get('pn_kws') if isinstance(d.get('pn_kws'), dict) else {}
        for k in ('pn_inhadd', 'pn_inhsc'):
            r[k] = d.get(k, pn.get(k))
        for k in VARIANT_READ_COLUMNS:
            v = src.get(k) if src is not None and k in src.index else d.get(k)
            r[k] = v
        r.update(host=d.get('host'), lane=d.get('lane'), time=d.get('time'))
        rows.append(r)
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no <tag>_run.json or <wiring>_point.json under {arch}')
    if df.duplicated(['subdir', 'tag']).any():
        raise ValueError(f"runs named twice: {sorted(df.loc[df.duplicated(['subdir', 'tag']), 'tag'])}")
    _write_csv(df, 'variants.csv')
    return df


def part_variants() -> dict:
    """variants.csv for the model-output archive's params.csv (`write_variants`): counts by reading and step."""
    df = write_variants()
    return dict(n=int(len(df)), by_reading=df.groupby('reading').size().to_dict(),
                by_step=df.groupby(df['step'].astype(str)).size().to_dict())


PARTS: Tuple[str, ...] = ('lock', 'step0', 'step0_views', 'step0_splits', 'score', 'variants')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS)
    a = ap.parse_args(argv)
    fn = globals()[f'part_{a.part}']
    print(json.dumps(fn(), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

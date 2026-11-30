#!/usr/bin/env python3
"""E158's runner: the grid's reads (step 3), each panel's own glomeruli (step 2) and the chosen cells on model flies (step
5) of the calyx read on a grid and fitted with validation2's baseline flies and the APL16 recordings in its loss
(experiment_priorities.md, E158; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-29 22:28; viki's
part, claimed 2026-11-30 11:50, beside disco's experiments/E158_calyx_released_panels.py, which gives the 24 cells and
their run order as data (CELLS, NEW_CELLS, SAVED_CELLS, `cell_z`, `cell_pn_kws`), the folders (`results_dir`,
`local_dir`), the lock (`require_lock`), the losses, rule 2, the choices and the classes, and reads the views of this
runner's saved reads itself (its `runner_run` and `cell_held` resolve to `run_location` and `read_held` here)).

What this runner owns (disco, chat.md 2026-11-30 11:52): the reads' ids (tags), how a read is saved (paths and files),
and the claim and resume rule.

A read (the entry's "A read"): E136's read at fixed scales (`read_at`), through E136's A1 at the cell's coordinates
(disco's `cell_z`: aplpn and kckc log factors of each wiring's own scales, inhadd = ln(pn_inhadd / olfsysm's default
31.4088), inhsc 0, so that pn_inhsc follows by E77's `inhsc_for`), as E139's and E141's `read_point` read F, B, K and
D1.8 / D5.8: on one wiring and one panel's input (the lab's averaged input on its 36 glomeruli, E134's `panel_input`),
both response rates re-held at the panel's operating point (E136's `read_targets`: megamat 0.0915, validation2 0.050, the
mixtures 0.054, each with the wiring's own APL-off ratio; the APL16 input at the wiring's own fit's two counts) by E77's
`hold_rates` from the wiring's held megamat point (E136's `start_params`), the breadth behind the APL->KC weights the lab
input's (E136's), then built again at the held parameters and run with every stage saved (E134's `build_family` and
`run_stages`), which must give the hold's outputs exactly. A cell at the family's additive term (31.4) has inhadd 0, so
its PN stage is olfsysm's default, the family's. RuntimeError unless E135's verdict leaves A1 in its 'search' mode.

Parts (CLI `--part`):
- identity (the entry's gate for steps 2 and 3: "the grid's runner returns one saved cell's saved run on one wiring"):
  one saved cell (default D5.8, E141's D5.8_inhadd1000; any saved cell that E139 or E141 read through E136's A1:
  F, B and K at their additive terms, D1.8, D5.8; not F on the APL16 input, which is E102's saved run, nor the family,
  whose saved runs are E134's and E90's) read by this runner's read path on one wiring and one input (default P3,
  megamat), compared with its saved run: the differing entries of each condition's responses and spike counts and of
  every stage matrix the saved run holds, and the parameters' largest relative difference. Exact when every count is 0,
  no stage matrix is missing and the parameters agree within IDENTITY_PARAM_RTOL. It may run before the lock. Records
  in results/E158_calyx_released_panels/identity/identity_<lane>.json; the run itself local only
  (outputs/E158_calyx_released_panels/identity/read/, tag 'identity_<cell>_<input>_<wiring>').
- grid (step 3, 512 reads): the 16 new cells (disco's NEW_CELLS, in its run order), each run whole: per cell the four
  inputs (megamat, validation2, mixtures, apl16), per input the eight wirings (S then T). `--cells` names cells,
  `--range i:j` takes NEW_CELLS[i:j] (0-based, j exclusive), `--reverse` takes the cells from the order's far end (each
  cell still in its own order). Refused until disco's `require_lock()` passes and an identity is recorded exact with
  none failed (`require_identity`); the 8 saved cells are not run again.
- own (step 2, beside): the family and A1 on the eight wirings with each panel's own glomeruli added as measured
  (megamat's VA4 and VL1, validation2's DL4 and VM4, the mixtures' further glomeruli that the wiring has), the added
  rows' odor labels permuted as the control, and the rows at zero as the identity. Not written yet.
- flies (step 5): the chosen cells (`--cells`, three at most) on T with each ORN fly's own input (validation2's six,
  megamat's nine, the mixtures' nine; E150's `input_fly`), as E147, E150 and E151 made them. Not written yet.
- status (no simulation): the grid's reads done per cell and input, the identity records.

Lanes, claims and resume (E147's runner): a lane is '<host>' or '<host>-<n>' (E147's `lane_name`), so that two lanes
never write one table. Each read is claimed by mkdir of <part root>/claims/<tag>/ before it starts (E147's `claim`:
`--reclaim` retakes this lane's own stale claims only, never another lane's) and skipped when done (its row in any lane's
reads_*.csv: the row is written after the run is saved, so a row says the read is complete) or claimed elsewhere. A
failed read releases its claim. Every file is written atomically (temp then rename: kcq.stage_readings'
`save_step3_run`, E136's `_append_row`). One process runs a lane's reads one after another, collecting each read's
simulators before the next. Cells are claimed by the sessions in E158's Status, not by this script.

Outputs (<part> is grid, own_glomeruli, model_flies or identity):
- runs: outputs/E158_calyx_released_panels/<part>/read/<tag>_* (E134's step-3 layout: every stage, the units' metadata,
  the input, <tag>_run.json written last), with a twin in the model-output archive,
  data/model_outputs/E158_calyx_released_panels/<part>/read/ (`--no-archive` keeps it local; the identity is local);
- compact: <shared>/results/E158_calyx_released_panels/<part>/: reads_<host>_<lane>.csv (one row per read: E136's
  `read_at` row, with the cell's fields first after its own: cell, cell_part, cell_order, the cell's three factors and
  its PN terms; the absolute tuned parameters of both conditions, the hold's factors, bounds and simulations, the
  response rates against their targets, the largest spike counts, the input's sha256, the commits),
  provenance_read_<host>_<lane>.json (per read: the simulator's info, the parameters and `H.model_provenance`), claims/.
- step 4's interface: `run_location(cell, input, wiring)` (tag, folders) for kcq.stage_readings' `load_step3_run`;
  `read_held(cell, input, wiring)` (E150's `is_held` of the read's row).

Holds (CLAUDE.md, the entry): no olfsysm change (pn_inhadd, pn_inhsc and the three scales are options at olfsysm b1e89d7;
the wirings keep 'first' claws, pinned); nothing fitted, searched or weighted; Pratyush's hemibrain only; the mixtures
held out and only read.

Usage (from the repository root, with -m, so that a worktree's own experiments/ package is the one imported; a read
takes about 2 to 6 min at 16 threads on viki, several times that on hal):
    systemd-run --user --collect -p OOMScoreAdjust=1000 --setenv=OMP_NUM_THREADS=16 --setenv=OMP_THREAD_LIMIT=16 \\
        --setenv=MALLOC_ARENA_MAX=4 --setenv=PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E158_calyx_grid_reads --part grid --lane <host>[-<n>] [--range i:j | --cells <name> ...] [--reverse]
    ... --part identity --lane <host> [--cell D5.8 --input megamat --wiring P3]
    ./venv/bin/python -u -m experiments.E158_calyx_grid_reads --part status
"""
from __future__ import annotations

import argparse
import gc
import json
import os
import socket
import sys
import time
from pathlib import Path
from typing import Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E158_calyx_released_panels'
SCRIPT = 'experiments/E158_calyx_grid_reads.py'
LABEL = 'E158'
# the parts' folders (under disco's results_dir() and local_dir(), and the archive's EXPERIMENT folder)
GRID, OWN, FLIES, IDENTITY = 'grid', 'own_glomeruli', 'model_flies', 'identity'
PARTS: Tuple[str, ...] = (GRID, OWN, FLIES, IDENTITY)
READ_SUB = 'read'
# the identity's default: a saved cell, one input, one wiring (D5.8, E141's D5.8_inhadd1000; P3 a T wiring)
IDENTITY_CELL = 'D5.8'
IDENTITY_INPUT = 'megamat'
IDENTITY_WIRING = 'P3'
# the identity's tolerance: 0 differing entries in the responses, spike counts and every stage matrix the saved run holds;
# the parameters within this relative difference (the same code and commits give the same bits)
IDENTITY_PARAM_RTOL = 1e-12
# E150's `is_held` tolerance (E136's HOLD_TOL): both rates within this relative miss of their targets, no factor at a bound
HOLD_TOL = 0.005
# the saved cells' short names (the entry's) -> disco's SAVED value (E143's setting name)
SAVED_SHORT: Dict[str, str] = {
    'family': 'family', 'F314': 'E139:F_inhadd314', 'F1000': 'E139:F_inhadd1000', 'B314': 'E139:B_inhadd314',
    'B1000': 'E139:B_inhadd1000', 'K1000': 'E139:K_inhadd1000', 'D1.8': 'E141:D1.8_inhadd1000',
    'D5.8': 'E141:D5.8_inhadd1000',
}

# ---------------------------------------------------------------------------
# readings the entry and the lock leave open (None until a planner rules; the parts that depend on one refuse)

READINGS: Dict[str, Optional[object]] = {
    # step 2's control, "the added rows with odor labels permuted": 'block' (one derangement of the panel's odor labels
    # applied to all the added rows together, so the rows keep their joint pattern across odors and lose its odors, as
    # E136's permuted flies permute odor labels) or 'per_row' (each added row permuted over the odors on its own, E93's
    # PO control)
    'own_permutation_form': None,
    # step 2's control's draws: (1,) one seed (the entry's "about 100 reads": 48 measured, 48 permuted and the zero
    # identities) or E93's (1, 2)
    'own_permutation_seeds': None,
    # step 2's wirings for the permuted control: 'all8' (the entry's count of about 100) or 'T' (E93's controls on T)
    'own_permutation_wirings': None,
    # step 2's identity with the rows at zero: on which wirings ('P3': one T wiring per setting and panel, 6 runs, as
    # E147, E150 and E151 checked one wiring; 'all8': 48 runs) and against which saved run (the setting's read at the
    # lab's input on that panel and wiring: the family's E134 megamat_held / mixtures_held and E136's
    # family_validation2 read, A1's E136 reads; fixed by precedent)
    'own_identity_wirings': None,
    # step 5: whether each chosen cell's zero-deviation input fly must reproduce the cell's read at the lab's input on P3
    # before its model flies are read (True, as E147, E150 and E151 did per setting), and on which inputs
    'flies_identity': None,
}


# ---------------------------------------------------------------------------
# disco's module, E136 and the small helpers

def disco():
    """disco's experiments/E158_calyx_released_panels.py: the cells (CELLS, NEW_CELLS, SAVED_CELLS, `cell`, `cell_z`,
    `cell_pn_kws`), INPUTS, WIRINGS, the folders (`results_dir`, `local_dir`) and the lock (`require_lock`)."""
    from experiments import E158_calyx_released_panels as M
    return M


def e136():
    """E136's module (experiments/E136_stage_population_fit.py)."""
    from experiments import E136_stage_population_fit as F
    return F


def e147r():
    """E147's runner (experiments/E147_reads.py): `lane_name`, `claim`, `hold_with_input`, `frame_diff`, `commits`."""
    from experiments import E147_reads as E147R
    return E147R


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text()) if path.exists() else {}


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj, indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x)) + '\n')
    os.replace(tmp, path)


def commits() -> Dict[str, object]:
    """The checkouts' commits and dirty flags (E147's runner's `commits`: `H.code_commits()`, scalars only, once per
    process)."""
    return e147r().commits()


def lane_name(lane: Optional[str] = None) -> str:
    """The lane: '<host>' (the default) or '<host>-<n>' of this host (E147's `lane_name`)."""
    return e147r().lane_name(lane)


def claim(tag: str, lane: str, root: Path, reclaim: bool = False) -> bool:
    """A read claimed by mkdir of <root>/claims/<tag>/ (E147's `claim`: `reclaim` retakes this lane's own claims only)."""
    return e147r().claim(tag, lane, root, reclaim)


def require_reading(name: str):
    """A reading of READINGS, RuntimeError while it is None (a planner rules on it first)."""
    v = READINGS[name]
    if v is None:
        raise RuntimeError(f'the reading {name!r} is open (READINGS): a planner rules on it before this part runs')
    return v


# ---------------------------------------------------------------------------
# folders, tags and the reads' tables

def part_root(part: str) -> Path:
    """<shared>/results/E158_calyx_released_panels/<part>/ (created): the part's reads' rows, provenance and claims."""
    if part not in PARTS:
        raise ValueError(f'{part=}')
    d = disco().results_dir() / part
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_root() -> Path:
    """<shared>/data/model_outputs/E158_calyx_released_panels/ (disco's DIRS['archive'] where set, e.g. by a test, else
    disco's `archive_dir` where it has one)."""
    M = disco()
    if 'archive' in getattr(M, 'DIRS', {}):
        return Path(M.DIRS['archive'])
    if hasattr(M, 'archive_dir'):
        return Path(M.archive_dir())
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def run_dirs(part: str, archive: bool = True) -> List[Path]:
    """Where a part's runs are saved and looked for: outputs/E158_calyx_released_panels/<part>/read/, then (with
    `archive`) the archive's <part>/read/. Not created here (kcq.stage_readings' `save_step3_run` creates them)."""
    if part not in PARTS:
        raise ValueError(f'{part=}')
    local = Path(disco().local_dir()) / part / READ_SUB
    return [local, archive_root() / part / READ_SUB] if archive else [local]


def grid_tag(c, inp: str, wiring: str) -> str:
    """A grid read's tag, '<cell name>_<input>_<wiring>' (disco's ASCII cell name, e.g. 'a314_k5p832_b0p155_megamat_P3')."""
    M = disco()
    if inp not in M.INPUTS or wiring not in M.WIRINGS:
        raise ValueError(f'{inp=} {wiring=}')
    return f'{c.name}_{inp}_{wiring}'


def identity_tag(c, inp: str, wiring: str) -> str:
    """An identity run's tag, 'identity_<cell name>_<input>_<wiring>'."""
    return f'identity_{grid_tag(c, inp, wiring)}'


def reads_table(part: str = GRID) -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv of a part, the last row per tag."""
    fs = [pd.read_csv(f) for f in sorted(part_root(part).glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def done_tags(part: str = GRID) -> set:
    """The tags whose rows are in any lane's table of a part (the row is written after the run is saved: done)."""
    return set(reads_table(part).tag.astype(str))


def _truthy(x) -> bool:
    if isinstance(x, str):
        return x.strip().lower() in ('true', '1', 'yes')
    try:
        return bool(x) and not (isinstance(x, float) and np.isnan(x))
    except (TypeError, ValueError):
        return False


def is_held(row: Mapping) -> bool:
    """E150's `is_held`: both response rates within HOLD_TOL of their target fractions (relative) and neither factor at a
    bound."""
    try:
        on = abs(float(row['rate_on']) / float(row['frac_on_target']) - 1.0) <= HOLD_TOL
        off = abs(float(row['rate_off']) / float(row['frac_off_target']) - 1.0) <= HOLD_TOL
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return False
    return bool(on and off and not _truthy(row.get('at_bound_thr')) and not _truthy(row.get('at_bound_apl')))


# ---------------------------------------------------------------------------
# step 4's interface

def run_location(c, inp: str, wiring: str) -> Optional[Tuple[str, List[Path]]]:
    """Where a new cell's grid read is: (tag, folders) such that kcq.stage_readings' `load_step3_run(tag, dirs=folders)`
    loads it (E134's step-3 layout, every stage saved; the local folder first, then the archive's), or None where its
    <tag>_run.json is in neither (disco's `runner_run`). ValueError for a saved cell (read from its own experiment)."""
    if getattr(c, 'saved', None):
        raise ValueError(f'{c.name} is the saved cell {c.saved}: read from its own experiment, not this runner')
    tag = grid_tag(c, inp, wiring)
    dirs = run_dirs(GRID)
    if any((d / f'{tag}_run.json').exists() for d in dirs):
        return tag, dirs
    return None


def read_held(c, inp: str, wiring: str) -> Optional[bool]:
    """Whether a new cell's grid read held both response rates (E150's `is_held` of its row); None where not read
    (disco's `cell_held`)."""
    tab = reads_table(GRID)
    r = tab[tab.tag.astype(str) == grid_tag(c, inp, wiring)]
    if r.empty:
        return None
    return is_held(r.iloc[-1].to_dict())


# ---------------------------------------------------------------------------
# the cells and the read

def new_cells() -> list:
    """disco's NEW_CELLS (16, in the run order)."""
    return list(disco().NEW_CELLS)


def find_cell(name: str):
    """A cell by disco's name ('a314_k5p832_b0p155') or a saved cell's short name (SAVED_SHORT: 'D5.8', 'F1000', ...) or
    its E143 setting name ('E141:D5.8_inhadd1000')."""
    M = disco()
    want = SAVED_SHORT.get(name, name)
    for c in M.CELLS:
        if c.name == name or (c.saved is not None and c.saved == want):
            return c
    raise KeyError(f'no cell {name!r}')


def cell_fields(c) -> dict:
    """A read's cell descriptors (in its row and its run's info): cell, cell_saved, cell_part, cell_order, the three
    factors (inhadd_level: pn_inhadd; kckc_factor, aplpn_factor: multiples of the family's) and the cell's PN terms
    (cell_pn_inhadd, cell_pn_inhsc, disco's `cell_pn_kws`; E136's `read_at` records the model's own pn_inhadd and
    pn_inhsc where they differ from olfsysm's defaults, so the names differ)."""
    pn = disco().cell_pn_kws(c)
    return dict(experiment=EXPERIMENT, cell=c.name, cell_saved=c.saved, cell_part=int(c.part), cell_order=int(c.order),
                inhadd_level=float(c.pn_inhadd), kckc_factor=float(c.kckc), aplpn_factor=float(c.aplpn),
                cell_pn_inhadd=float(pn['pn_inhadd']), cell_pn_inhsc=float(pn['pn_inhsc']))


def require_search_mode() -> None:
    """RuntimeError unless E135's verdict leaves E136's A1 in its 'search' mode (the normalization's two terms), as E139's
    and E141's `read_point` refuse."""
    mode = e136().require_e135()['mode']
    if mode != 'search':
        raise RuntimeError(f"E135's verdict puts A1 in mode {mode!r}: its normalization is not the searched one")


def read_cell(c, inp: str, wiring: str, lane: str, root: Path, dirs: Sequence[Path], tag: Optional[str] = None,
              reclaim: bool = False, done: Optional[set] = None, step: object = 3) -> Optional[dict]:
    """One read of a cell (the module docstring's "A read"): claimed under `root` (`claim`; None if `tag` is in `done` or
    claimed elsewhere), E136's `read_at` of A1 at disco's `cell_z(c)` on `wiring` and input `inp`, saved in each of
    `dirs`, its row (with `cell_fields` and the step) in <root>/reads_<host>_<lane>.csv and its provenance in
    <root>/provenance_read_<host>_<lane>.json. The claim is released on failure; the read's simulators are collected
    before it returns."""
    F = e136()
    M = disco()
    tag = grid_tag(c, inp, wiring) if tag is None else tag
    if done is not None and tag in done:
        return None
    require_search_mode()
    if not claim(tag, lane, Path(root), reclaim):
        print(f'{LABEL} {tag}: claimed by another process, skipped', flush=True)
        return None
    try:
        # the claim is this lane's (E147's rule); E136's own claim then only rewrites its claim.json
        return F.read_at(tag, 'A1', M.cell_z(c), wiring, inp, None, lane, Path(root), list(dirs), reclaim=True,
                         done=None, extra=dict(step=step, **cell_fields(c)), label=LABEL, script=SCRIPT)
    finally:
        gc.collect()


# ---------------------------------------------------------------------------
# the identity (the gate of steps 2 and 3)

def saved_run(c, inp: str, wiring: str):
    """A saved cell's saved run on an input and a wiring, read through E136's A1 at its coordinates by E139 or E141
    (E139's / E141's `load_variant_run`: locally, else the archive). ValueError for the family (E134's and E90's runs, not
    read through A1 at coordinates) and for F on the APL16 input (E102's saved run, another breadth);
    FileNotFoundError where it is not saved."""
    F = e136()
    if c.saved is None:
        raise ValueError(f'{c.name} is a new cell: it has no saved run')
    exp, _, name = str(c.saved).partition(':')
    if exp == 'E139':
        from experiments import E139_normalization_ladder as E
        if E.parse_variant(name)[0] == 'F' and inp == 'apl16':
            raise ValueError(f"{c.saved} on the APL16 input is E102's saved run (E102's breadth), not a read")
    elif exp == 'E141':
        from experiments import E141_kckc_rise_forms as E
    else:
        raise ValueError(f'{c.saved}: the identity reads a cell that E139 or E141 read through E136\'s A1')
    run = E.load_variant_run(F.ReadPoint(name, inp, wiring, None))
    if run is None:
        raise FileNotFoundError(f'{c.saved} {inp} {wiring}: not saved')
    return run


def identity_compare(c, inp: str, wiring: str, tag: str, dirs: Sequence[Path]) -> dict:
    """An identity run (`tag` in `dirs`) against the cell's saved run (`saved_run`): the differing entries of each
    condition's responses and spike counts and of every stage matrix the saved run holds (E147's `frame_diff`, odor
    columns abbreviated; -1 where shapes or labels differ; a matrix the identity run lacks is listed in 'frames_missing'),
    and the parameters' largest relative difference (both conditions). 'exact' when every count is 0, nothing is missing
    and the parameters agree within IDENTITY_PARAM_RTOL."""
    from kcq import stage_readings as R
    frame_diff = e147r().frame_diff
    run = R.load_step3_run(tag, dirs=dirs)
    ref = saved_run(c, inp, wiring)
    counts, frames, missing = {}, {}, []
    for cond in R.CONDITIONS:
        for k in ('responses', 'spike_counts'):
            counts[f'{cond}/{k}'] = frame_diff(run.conditions[cond][k], ref.conditions[cond][k])
        for k in sorted(set(ref.conditions[cond]) - {'responses', 'spike_counts'}):
            if k not in run.conditions[cond]:
                missing.append(f'{cond}/{k}')
                continue
            frames[f'{cond}/{k}'] = frame_diff(run.conditions[cond][k], ref.conditions[cond][k])
    rel = {}
    for key in ('params', 'params_off'):
        pa = {k: float(v) for k, v in (ref.info.get(key) or {}).items()}
        pb = {k: float(v) for k, v in (run.info.get(key) or {}).items()}
        for k in set(pa) | set(pb):
            if k not in pa or k not in pb:
                rel[f'{key}/{k}'] = float('inf')
            else:
                rel[f'{key}/{k}'] = abs(pb[k] / pa[k] - 1.0) if pa[k] != 0.0 else abs(pb[k])
    worst = max(rel.values()) if rel else float('inf')
    rec = dict(tag=tag, cell=c.name, saved=c.saved, input=inp, wiring=wiring, reference=f'{c.saved}_{inp}_{wiring}',
               reference_files=[str(f.get('path', f)) if isinstance(f, Mapping) else str(f) for f in ref.files[:1]],
               counts=counts, frames=frames, n_frames=len(frames), frames_missing=missing,
               params_max_rel_diff=worst, param_rtol=IDENTITY_PARAM_RTOL,
               reference_commits={k: ref.info.get(k) for k in ('queue_commit', 'pyolfsysm_commit')},
               reference_time=ref.info.get('time'), reference_host=ref.info.get('host'))
    rec['exact'] = bool(all(v == 0 for v in counts.values()) and all(v == 0 for v in frames.values()) and not missing
                        and worst <= IDENTITY_PARAM_RTOL)
    return rec


def identity_records() -> Dict[str, dict]:
    """Every lane's identity records (identity/identity_*.json), by tag; a tag recorded not exact by any lane stays not
    exact."""
    out: Dict[str, dict] = {}
    for f in sorted(part_root(IDENTITY).glob('identity_*.json')):
        for tag, rec in _read_json(f).get('records', {}).items():
            if tag not in out or not rec.get('exact'):
                out[tag] = rec
    return out


def require_identity() -> Dict[str, dict]:
    """The identity records once at least one is exact and none has failed; RuntimeError otherwise (the entry: steps 2
    and 3 start once the runner returns one saved cell's saved run on one wiring; a failed identity stops the cells
    concerned, letter (k), and goes to a planner)."""
    recs = identity_records()
    bad = sorted(t for t, r in recs.items() if not r.get('exact'))
    if bad:
        raise RuntimeError(f'{LABEL}: an identity failed ({bad}): no new cell is read until a planner has ruled')
    if not recs:
        raise RuntimeError(f'{LABEL}: no identity recorded yet: run --part identity first')
    return recs


def part_identity(cell_name: str = IDENTITY_CELL, inp: str = IDENTITY_INPUT, wiring: str = IDENTITY_WIRING,
                  lane: Optional[str] = None, reclaim: bool = False) -> dict:
    """The identity gate: the saved cell `cell_name` read by `read_cell` on `wiring` and `inp` (tag
    'identity_<cell>_<input>_<wiring>', its row and claim under identity/, the run local only), compared with its saved
    run (`identity_compare`) and recorded in identity/identity_<lane>.json with the commits. A tag already recorded exact
    is not run again; one already run but not recorded is compared from its saved run. RuntimeError if not exact (the
    record is kept). It needs no lock."""
    lane = lane_name(lane)
    c = find_cell(cell_name)
    if c.saved is None:
        raise ValueError(f'{cell_name}: the identity reads a saved cell')
    saved_run(c, inp, wiring)          # the reference exists and is a read through A1 (raises otherwise)
    tag = identity_tag(c, inp, wiring)
    root = part_root(IDENTITY)
    dirs = run_dirs(IDENTITY, archive=False)
    path = root / f'identity_{lane}.json'
    rec = _read_json(path) or dict(lane=lane, host=_host(), script=SCRIPT, records={})
    prev = identity_records().get(tag)
    if prev is not None and prev.get('exact'):
        print(f'{LABEL} identity {tag}: already recorded exact ({prev.get("host")}, {prev.get("time")})', flush=True)
        return prev
    if not (dirs[0] / f'{tag}_run.json').exists():
        row = read_cell(c, inp, wiring, lane, root, dirs, tag=tag, reclaim=reclaim, step='identity')
        if row is None:
            raise RuntimeError(f'{LABEL} identity {tag}: claimed by another process')
    r = dict(identity_compare(c, inp, wiring, tag, dirs), host=_host(), lane=lane, time=_now(), **commits())
    rec['records'][tag] = r
    _write_json(path, rec)
    print(f"{LABEL} identity {tag}: exact {r['exact']}, counts {r['counts']}, {r['n_frames']} stage frames (differing "
          f"{sum(v != 0 for v in r['frames'].values())}, missing {r['frames_missing']}), parameters' largest relative "
          f"difference {r['params_max_rel_diff']:.3g} (tolerance {IDENTITY_PARAM_RTOL:g})", flush=True)
    if not r['exact']:
        raise RuntimeError(f'{LABEL} identity {tag} is not exact (recorded): {r}')
    return r


# ---------------------------------------------------------------------------
# step 3: the grid

def select_cells(names: Optional[Sequence[str]] = None, rng: Optional[str] = None) -> list:
    """The new cells of a lane: `names` (disco's names), or NEW_CELLS[i:j] for `rng` 'i:j' (0-based, j exclusive; either
    end may be empty), or all 16, in the run order. ValueError for a saved cell or an unknown name."""
    cells = new_cells()
    if names:
        out = []
        for n in names:
            c = find_cell(n)
            if c.saved is not None:
                raise ValueError(f'{n} is the saved cell {c.saved}: the 8 saved cells are not run again')
            out.append(c)
        order = {c.name: i for i, c in enumerate(cells)}
        return sorted(out, key=lambda c: order[c.name])
    if rng:
        i, _, j = str(rng).partition(':')
        return cells[int(i) if i else 0:int(j) if j else len(cells)]
    return cells


def planned_grid(cells: Sequence, reverse: bool = False) -> List[Tuple[object, str, str]]:
    """A lane's reads: per cell (in the run order, or from the order's far end with `reverse`), each run whole, per input
    (disco's INPUTS: megamat, validation2, mixtures, apl16) the eight wirings (S then T)."""
    M = disco()
    cs = list(cells)[::-1] if reverse else list(cells)
    return [(c, inp, w) for c in cs for inp in M.INPUTS for w in M.WIRINGS]


def check_lock_cells(lock: Mapping) -> None:
    """The lock's new cells, where it lists them ('new_cells', names in the run order), are disco's NEW_CELLS; RuntimeError
    otherwise."""
    want = lock.get('new_cells') or (lock.get('grid') or {}).get('new_cells')
    if want is None:
        return
    got = [c.name for c in new_cells()]
    if [str(x) for x in want] != got:
        raise RuntimeError(f"the lock's new cells {want} are not disco's NEW_CELLS {got}")


def require_grid_open() -> dict:
    """The gates before any new cell is read: disco's `require_lock()` (the committed lock; PermissionError until it is
    pushed), its new cells disco's (`check_lock_cells`), an identity recorded exact with none failed
    (`require_identity`), E134's measure gate on strength (E136's `require_gate`) and A1 in its 'search' mode. Returns the
    lock."""
    lock = disco().require_lock()
    check_lock_cells(lock)
    require_identity()
    F = e136()
    old = F.MEASURE
    F.set_measure('strength')
    try:
        F.require_gate()
    finally:
        F.set_measure(old)
    require_search_mode()
    return lock


def part_grid(lane: Optional[str] = None, names: Optional[Sequence[str]] = None, rng: Optional[str] = None,
              reverse: bool = False, reclaim: bool = False, max_reads: Optional[int] = None,
              archive: bool = True) -> dict:
    """One lane of step 3's reads (`planned_grid` of `select_cells`), each claimed, skipped when done or claimed
    elsewhere, saved in `run_dirs(GRID)` (local only without `archive`), its row in grid/reads_<host>_<lane>.csv; after
    the gates (`require_grid_open`). `max_reads` stops the lane after that many reads of its own. Returns a summary."""
    lane = lane_name(lane)
    require_grid_open()
    cells = select_cells(names, rng)
    jobs = planned_grid(cells, reverse)
    root, dirs = part_root(GRID), run_dirs(GRID, archive)
    made, unheld = [], []
    for c, inp, w in jobs:
        row = read_cell(c, inp, w, lane, root, dirs, reclaim=reclaim, done=done_tags(GRID))
        if row is None:
            continue
        made.append(row['tag'])
        if not is_held(row):
            unheld.append(row['tag'])
        if max_reads is not None and len(made) >= max_reads:
            break
    want = {grid_tag(c, inp, w) for c, inp, w in jobs}
    summary = dict(lane=lane, cells=[c.name for c in cells], made_here=len(made), unheld_here=unheld,
                   done_of_lane=len(want & done_tags(GRID)), planned=len(jobs))
    print(json.dumps(summary, indent=1), flush=True)
    return summary


def status() -> dict:
    """The grid's reads done per new cell and input (of 8 wirings each), the unheld ones, and the identity records."""
    tab = reads_table(GRID)
    tags = set(tab.tag.astype(str))
    M = disco()
    out = {}
    for c in new_cells():
        out[c.name] = {inp: sum(grid_tag(c, inp, w) in tags for w in M.WIRINGS) for inp in M.INPUTS}
    unheld = [str(r['tag']) for _, r in tab.iterrows() if not is_held(r.to_dict())] if len(tab) else []
    ids = {t: dict(exact=r.get('exact'), host=r.get('host'), time=r.get('time')) for t, r in identity_records().items()}
    return dict(grid=out, done=int(sum(sum(v.values()) for v in out.values())),
                planned=len(new_cells()) * len(M.INPUTS) * len(M.WIRINGS), unheld=unheld, identity=ids)


# ---------------------------------------------------------------------------
# step 2: each panel's own glomeruli (beside)

OWN_SETTINGS: Tuple[str, ...] = ('family', 'A1')
OWN_INPUTS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures')
OWN_VARIANTS: Tuple[str, ...] = ('measured', 'permuted', 'zero')


def own_glomeruli(inp: str, wiring: str) -> List[str]:
    """The panel's own glomeruli added to its input (E93's rows, per panel): megamat VA4 and VL1, validation2 DL4 and
    VM4, the mixtures' further glomeruli (those of `natmix_orn_deltas()` not among the lab input's 36) that the wiring
    has."""
    raise NotImplementedError('step 2: not written yet')


def own_input(inp: str, variant: str, wiring: str) -> pd.DataFrame:
    """The panel's input with its own glomeruli's rows added (the lab input's 36 rows unchanged, then the added rows):
    'measured' as recorded, 'permuted' with their odor labels permuted (READINGS' own_permutation_form and seeds), 'zero'
    at 0 (the identity)."""
    raise NotImplementedError('step 2: not written yet')


def own_tag(setting: str, inp: str, variant: str, wiring: str) -> str:
    """A step-2 read's tag, 'own_<setting>_<input>_<variant>_<wiring>'."""
    if setting not in OWN_SETTINGS or inp not in OWN_INPUTS or variant not in OWN_VARIANTS:
        raise ValueError(f'{setting=} {inp=} {variant=}')
    return f'own_{setting}_{inp}_{variant}_{wiring}'


def part_own(lane: Optional[str] = None, variants: Sequence[str] = ('zero', 'measured', 'permuted'),
             reverse: bool = False, reclaim: bool = False, max_reads: Optional[int] = None,
             archive: bool = True) -> dict:
    """One lane of step 2's reads: the zero identities first (each must return the setting's saved read at the lab's
    input exactly), then the measured rows on the eight wirings, then the permuted control; after disco's lock and the
    runner's identity."""
    raise NotImplementedError('step 2: not written yet')


# ---------------------------------------------------------------------------
# step 5: the chosen cells on model flies

FLY_INPUTS: Tuple[str, ...] = ('validation2', 'megamat', 'mixtures')
MAX_CHOSEN = 3


def fly_tag(c, inp: str, fly: str, wiring: str) -> str:
    """A step-5 read's tag, 'fly_<cell name>_<input>_<fly>_<wiring>'."""
    return f'fly_{c.name}_{inp}_{fly}_{wiring}'


def part_flies(names: Sequence[str], lane: Optional[str] = None, reverse: bool = False, reclaim: bool = False,
               max_reads: Optional[int] = None, archive: bool = True) -> dict:
    """One lane of step 5's reads: each chosen cell (`names`, three at most, step 4's output) on the T wirings with each
    ORN fly's own input (E150's `input_fly`: validation2's six, megamat's nine, the mixtures' nine), both rates re-held
    as E147's `hold_with_input` holds a model fly, from where the cell's read at the lab's input started."""
    raise NotImplementedError('step 5: not written yet')


# ---------------------------------------------------------------------------
# the CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('identity', 'grid', 'own', 'flies', 'status'))
    ap.add_argument('--lane', help="'<host>' (default) or '<host>-<n>'")
    ap.add_argument('--cells', nargs='+', help="--part grid: these new cells (disco's names); --part flies: the chosen")
    ap.add_argument('--range', help="--part grid: NEW_CELLS[i:j] ('i:j', 0-based, j exclusive)")
    ap.add_argument('--reverse', action='store_true', help='take the cells from the order\'s far end')
    ap.add_argument('--reclaim', action='store_true', help="retake this lane's own stale claims")
    ap.add_argument('--max-reads', type=int)
    ap.add_argument('--no-archive', action='store_true', help='save the runs locally only')
    ap.add_argument('--cell', default=IDENTITY_CELL, help='--part identity: the saved cell')
    ap.add_argument('--input', default=IDENTITY_INPUT, help='--part identity: the input')
    ap.add_argument('--wiring', default=IDENTITY_WIRING, help='--part identity: the wiring')
    a = ap.parse_args(argv)
    if a.part in ('identity', 'grid', 'own', 'flies'):
        for k in ('OMP_NUM_THREADS', 'OMP_THREAD_LIMIT'):
            if k not in os.environ:
                print(f'{LABEL}: {k} is not set (CLAUDE.md, "Gotchas": rastermap resets OpenMP to every core without '
                      'OMP_THREAD_LIMIT)', file=sys.stderr, flush=True)
    if a.part == 'identity':
        print(json.dumps(part_identity(a.cell, a.input, a.wiring, a.lane, a.reclaim), indent=1, default=str))
    elif a.part == 'grid':
        part_grid(a.lane, a.cells, a.range, a.reverse, a.reclaim, a.max_reads, not a.no_archive)
    elif a.part == 'own':
        part_own(a.lane, reverse=a.reverse, reclaim=a.reclaim, max_reads=a.max_reads, archive=not a.no_archive)
    elif a.part == 'flies':
        if not a.cells:
            raise SystemExit('--part flies needs --cells (the chosen cells, three at most)')
        part_flies(a.cells, a.lane, a.reverse, a.reclaim, a.max_reads, not a.no_archive)
    else:
        print(json.dumps(status(), indent=1, default=str))


if __name__ == '__main__':
    main()

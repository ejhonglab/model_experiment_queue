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
  cell still in its own order). Refused until disco's `require_lock()` and `require_step0()` pass and an identity is
  recorded exact with none failed (`require_identity`); the 8 saved cells are not run again.
- own (step 2, beside; about 100 reads): the family and A1 (E136's A1 at its classed point, its own additive term
  1017 and gain on pn_inhsc) with each panel's own glomeruli added to its input as measured (`own_input`: megamat's
  VA4 and VL1 from `megamat_orn_deltas()`, validation2's DL4 and VM4 from `validation2_orn_deltas()`, the mixtures'
  further glomeruli of `natmix_orn_deltas()` that the wiring has: DA1, V, VA1d, VA1v, VL1, DA4l, DA4m; the lab input's
  36 rows unchanged), on the eight wirings; the control, the added rows' odor labels permuted (`permute_rows`); the
  identity first, the rows at zero, which must return the setting's saved read at the lab's input (`reference_run`:
  E134's megamat_held and mixtures_held runs and E136's family_validation2 read for the family, E136's A1 reads), and
  a setting's and panel's reads wait until its zero identities are exact. Each read holds both rates from where the
  setting's saved read started (the family from the wiring's fit on megamat and the mixtures and from the held megamat
  point on validation2, A1 from the held megamat point; E147's and E150's STARTS) by E147's `hold_with_input`, the
  breadth the lab input's. Its four readings (READINGS) are N14 to N17 of notes/E158_rulings.md: the control one
  derangement of the odor labels within each panel for all the added rows, seed 1, on the eight wirings; the zero
  identity on P3, and on any wiring whose added glomeruli differ from P3's (none: all eight have the same).
- own-second (N15, after step 2's 102 reads): the decision per setting and input (`second_draw_decision`: the measured
  rows' change of the input's reading on strength from the setting's read at the lab's input, the mean over the eight
  wirings, A1's megamat on T, against the reading's spread; second_draw.json), then seed 2 for what it names
  (`second_draw_pairs`; SECOND_DRAW_UNIT 'setting_input', as ruled: 8 reads per setting and input that moved).
- flies (step 5; about 100 reads per cell): the chosen cells (`--cells`, three at most, step 4's output) on the T
  wirings with each ORN fly's own input (E150's `input_fly`, the reproducible deviation: validation2's six, megamat's
  nine (E147's), the mixtures' nine), held as E147, E150 and E151 held their model flies (`hold_with_input`, from where
  the cell's read at the lab's input started); per cell and input the zero-deviation fly on P3 first, which must
  return the cell's read at the lab's input (a new cell's grid read, a saved cell's own run), and the model flies wait
  on it.
- status (no simulation): the grid's reads done per cell and input, the identity records.
- variants (no simulation; atlas, 2026-12-01, at viki's word): variants.csv in disco's results_dir(), for the model-output
  archive's params.csv: one row per run the archive holds (`write_variants`).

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
  provenance_read_<host>_<lane>.json (per read: the simulator's info, the parameters and `H.model_provenance`), claims/;
  steps 2 and 5 rows of their own (`input_row`: the step, the setting or cell, the variant or fly, the model's
  coordinates and start, the same parameters, hold and rates, 'held' by E150's `is_held`), and their identities'
  records in <part>/identity_<lane>.json.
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
    ... --part own --lane <host>[-<n>] [--reverse]
    ... --part own-second --lane <host>                              (after step 2's seed-1 reads)
    ... --part flies --cells <cell> [<cell> <cell>] --lane <host>[-<n>] [--reverse]
    ./venv/bin/python -u -m experiments.E158_calyx_grid_reads --part status
    ./venv/bin/python -u -m experiments.E158_calyx_grid_reads --part variants   # then archive_tools/archive_model_outputs.py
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

RULED_BY = ('ruled by a Fable subagent, claude-fable-5-2, spawned from viki 2026-11-30 12:02 '
            '(notes/E158_rulings.md, "N14 to N17 (the runner\'s, step 2)")')
READINGS: Dict[str, Optional[object]] = {
    # N14, (i). Step 2's control, "the added rows with odor labels permuted": one derangement of the odor labels within
    # each of the input's panels, applied to all the added rows together (each row keeps its values and the rows their
    # joint pattern across odors, the odors are lost, as E136's permuted flies permute odor labels; the mixtures' kiwi
    # and control stimuli apart, as E93 kept megamat's and validation's odors apart). The options were 'block_all' (the
    # same over all the input's columns) and 'per_row_within_panel' (E93's PO control). RULED_BY.
    'own_permutation_form': 'block_within_panel',
    # N15, (i). One draw, seed 1 (the entry's "about 100 reads"). A second draw follows E93's rule: seed 2 for a setting
    # and input, on its eight wirings, only if the measured rows move that input's reading on strength (megamat's stage
    # error, the six's error, the control mixtures' error) by more than its spread, either way, in the mean over the
    # wirings (`second_draw_decision`, `--part own-second`). The option was (1, 2) from the start. RULED_BY.
    'own_permutation_seeds': (1,),
    # N16, (i). The permuted control on all eight wirings, paired with the measured rows (the entry's count). The option
    # was 'T' (E93's controls). RULED_BY.
    'own_permutation_wirings': 'all8',
    # N17, (i). The zero identity on P3 for each setting and panel, as E147, E150 and E151 checked their input flies;
    # a wiring whose set of added glomeruli differs from P3's gets its own identity (`own_identity_wirings`). The option
    # was 'all8' (E93's part 0). RULED_BY.
    'own_identity_wirings': 'P3',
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
    """The model-output archive's folder of this experiment: disco's `archive_dir()`
    (<shared>/data/model_outputs/E158_calyx_released_panels/, or disco's DIRS['archive'] where set; not created)."""
    return Path(disco().archive_dir())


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
    """An identity run (`tag` in `dirs`) against the cell's saved run (`saved_run`), by `compare_runs`: the differing
    entries of each condition's responses and spike counts and of every stage matrix the saved run holds, and the
    parameters' largest relative difference; 'exact' when every count is 0, nothing is missing and the parameters agree
    within IDENTITY_PARAM_RTOL."""
    from kcq import stage_readings as R
    run = R.load_step3_run(tag, dirs=dirs)
    ref = saved_run(c, inp, wiring)
    rec = dict(tag=tag, cell=c.name, saved=c.saved, input=inp, wiring=wiring, reference=f'{c.saved}_{inp}_{wiring}',
               reference_files=[str(f.get('path', f)) if isinstance(f, Mapping) else str(f) for f in ref.files[:1]])
    rec.update(compare_runs(run, ref))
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
    """The gates before any new cell is read (the entry's Priority: "Steps 2 and 3 start once the lock is pushed, step
    0's identities pass, step 1's tables are posted and the grid's runner returns one saved cell's saved run"): disco's
    `require_lock()` (the committed lock; PermissionError until it is pushed), its new cells disco's
    (`check_lock_cells`), disco's `require_step0()` (step 0's record with every identity passed), an identity of this
    runner recorded exact with none failed (`require_identity`), E134's measure gate on strength (E136's
    `require_gate`) and A1 in its 'search' mode. Step 1's tables in chat.md are the worker's to check. Returns the
    lock."""
    M = disco()
    lock = M.require_lock()
    check_lock_cells(lock)
    M.require_step0()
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
# reads with an input of the runner's (steps 2 and 5): a setting's model held on a wiring with a given input

# where the family's hold starts on each input (the start of its saved read at the lab's input; E147's and E150's
# STARTS): 'fit' the wiring's fit (E83's `saved_fit`; E134's megamat_held and mixtures_held runs), 'held_megamat_point'
# E136's `start_params` (E136's family_validation2 reads); every A1-arm model (A1, the cells) from the held megamat point
FAMILY_STARTS: Dict[str, str] = {'megamat': 'fit', 'validation2': 'held_megamat_point', 'mixtures': 'fit'}
HELD_MEGAMAT_POINT = 'held_megamat_point'


def a1_classed_z() -> Dict[str, float]:
    """E136's A1 at its classed point (measure_strength's fit record, E136's `fitted_z('A1')`), as E147, E150 and E151
    read A1: aplpn, kckc, inhadd (its additive term, 1017) and inhsc (its gain on pn_inhsc)."""
    with e147r().e136() as F:
        return {k: float(v) for k, v in F.fitted_z('A1').items()}


def model_of(setting, inp: str, wiring: str) -> dict:
    """A setting's model on an input and a wiring, held from where its saved read at the lab's input started:
    dict(setting: its name, arm: E136's arm, z: its coordinates, p0: the parameters the hold starts from (None: E136's
    `start_params`, the held megamat point), start). `setting` is 'family' (the unrefitted family, FAMILY_STARTS), 'A1'
    (E136's A1 at its classed point, `a1_classed_z`) or a cell (disco's Cell or name; the saved cell 'family' is the
    family; every other cell E136's A1 at disco's `cell_z`). RuntimeError for an A1-arm model unless E135 leaves A1 in
    its 'search' mode."""
    from experiments import E83_cross_wiring_fit as E83
    F = e136()
    c = None
    if not isinstance(setting, str) or setting not in ('family', 'A1'):
        c = setting if not isinstance(setting, str) else find_cell(setting)
        setting = 'family' if c.saved == 'family' else c.name
    if setting == 'family':
        start = FAMILY_STARTS.get(inp)
        if start is None:
            raise ValueError(f'the family on {inp!r}: no start')
        p0 = {k: float(v) for k, v in E83.saved_fit(wiring)['p'].items()} if start == 'fit' else None
        return dict(setting='family', arm=F.FAMILY, z={}, p0=p0, start=start)
    require_search_mode()
    z = a1_classed_z() if setting == 'A1' else {k: float(v) for k, v in disco().cell_z(c).items()}
    return dict(setting=setting, arm='A1', z=z, p0=None, start=HELD_MEGAMAT_POINT)


def reference_run(setting, inp: str, wiring: str):
    """A setting's saved read at the lab's input on an input and a wiring (what an input with nothing added, or an input
    fly with no deviation, must return): the family's E134 megamat_held / mixtures_held run and E136's
    family_validation2 read (E136's `load_read`, measure_strength), A1's E136 read (A1_<input>_<wiring>; on megamat
    only on T: A1 has no read at the lab's megamat input on S, where its fit's best evaluation stands, `a1_fit_runs`),
    a new cell's grid read (`run_location`), a saved cell's E139 or E141 read (`saved_run`). FileNotFoundError where it
    is not saved."""
    from kcq import stage_readings as R
    m = model_of(setting, inp, wiring) if isinstance(setting, str) and setting in ('family', 'A1') else None
    if m is not None:
        with e147r().e136() as F:
            pt = F.ReadPoint(F.FAMILY if setting == 'family' else 'A1', inp, wiring,
                             'held' if (setting == 'A1' and inp == F.PANEL) else None)
            run = F.load_read(pt)
        if run is None:
            raise FileNotFoundError(f"{setting} {inp} {wiring}: its read at the lab's input is not saved")
        return run
    c = setting if not isinstance(setting, str) else find_cell(setting)
    if c.saved == 'family':
        return reference_run('family', inp, wiring)
    if c.saved is not None:
        return saved_run(c, inp, wiring)
    loc = run_location(c, inp, wiring)
    if loc is None:
        raise FileNotFoundError(f"{c.name} {inp} {wiring}: its grid read is not saved")
    return R.load_step3_run(loc[0], dirs=loc[1])


def simulate_with_input(m: Mapping, wiring: str, inp: str, orn: pd.DataFrame, lock134: Mapping,
                        label: str = LABEL) -> dict:
    """One run of a model (`model_of`) on a wiring with input `orn`: both rates re-held from its start (E147's
    `hold_with_input`: E77's `hold_rates` on E83's `build_simulator` with `orn` and the lab input's breadth, to E136's
    `read_targets`), built at the held parameters and both conditions run with every stage saved (E134's `build_family`
    and `run_stages`), as E150's and E151's runners do. Returns dict(out, built, params, params_off, hold, kws, targets,
    p_start, pn, e135). RuntimeError where the run differs from the hold's outputs."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    h = e147r().hold_with_input(m['arm'], m['z'], wiring, inp, orn, m['p0'], lock134, label=label)
    hold, kws = h['hold'], dict(h['kws'])
    p, poff = dict(hold['params']), dict(hold['params_off'])
    with e147r().e136() as F:
        built = B.build_family(wiring, inp, p, orn=orn, extra_kws=kws or None)
        out = B.run_stages(B.Point(F.PANEL, 'held', wiring), built, p, poff, claw_reader=F.claw_reader_of(m['arm']))
        e135 = None
        if F.base_arm(m['arm']) == 'A1':
            e = F.require_e135()
            e135 = dict(pn_mode=e['mode'], pn_rung=e['rung'], e135_outcome=e['outcome'])
            if F.a1_pn_check(built, wiring, inp) is not None:
                raise RuntimeError(f"{label}: A1's PN stage is E135's table, not the searched normalization")
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{label} {c}: the saved run differs from the hold's outputs")
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT, PN_INHSC_DEFAULT
    pn = dict(pn_inhadd=float(kws.get('pn_inhadd', PN_INHADD_DEFAULT)),
              pn_inhsc=float(kws.get('pn_inhsc', PN_INHSC_DEFAULT)))
    return dict(out=out, built=built, params=p, params_off=poff, hold=hold, kws=kws, targets=tuple(h['targets']),
                p_start=dict(h['p0']), pn=pn, e135=e135)


def _ratio(a, b) -> float:
    try:
        return float(a) / float(b) if float(b) != 0.0 else float('nan')
    except (TypeError, ValueError):
        return float('nan')


def input_row(tag: str, m: Mapping, sim: Mapping, wiring: str, inp: str, fields: Mapping, lane: str,
              seconds: float) -> dict:
    """A step-2 or step-5 read's row: the tag, `fields` (the step, the setting or cell, the variant or fly), the wiring
    and input, E136's arm and the model's coordinates (z_<name>), where the hold started (start, start_fixed_thr,
    start_wAPLKC_scale), the absolute parameters of both conditions (off_<name>), the hold's factors, bounds and
    simulations, the response counts and rates against their targets, 'held' (`is_held`, E150's), 'held_exact' and
    'held_counts' (E147's `held_flags`), the APL-off / APL-on rate ratio, the largest spike counts, the input's sha256
    and number of glomeruli, the PN normalization's terms, E135's mode for an A1-arm model, the time, host, lane, threads
    and commits."""
    from experiments.E77_input_screen import frame_sha256
    out, p, poff, hd = sim['out'], sim['params'], sim['params_off'], sim['hold']
    n = e147r().n_responses
    n_on, n_off = n(out['on']['responses']), n(out['off']['responses'])
    t_off, t_on, f_off, f_on = sim['targets']
    b_thr, b_apl = bool(hd['at_bound_thr']), bool(hd['at_bound_apl'])
    held_exact, held_counts = e147r().held_flags(n_on, n_off, int(t_on), int(t_off), b_thr or b_apl, HOLD_TOL)
    rate = {c: float((out[c]['responses'].to_numpy(dtype=float) > 0.5).mean()) for c in ('on', 'off')}
    row = dict(tag=tag)
    row.update(fields)
    row.update(wiring=wiring, input=inp, arm=m['arm'], **{f'z_{k}': float(v) for k, v in m['z'].items()},
               start=m['start'], start_fixed_thr=float(sim['p_start']['fixed_thr']),
               start_wAPLKC_scale=float(sim['p_start']['wAPLKC_scale']),
               **{k: float(v) for k, v in p.items() if np.isscalar(v)},
               **{f'off_{k}': float(v) for k, v in poff.items() if np.isscalar(v)},
               thr_factor=float(hd['thr_factor']), apl_factor=float(hd['apl_factor']), at_bound_thr=b_thr,
               at_bound_apl=b_apl, hold_n_sims=int(hd['n_sims']), n_on=n_on, n_off=n_off, target_on=int(t_on),
               target_off=int(t_off), frac_on_target=float(f_on), frac_off_target=float(f_off), rate_on=rate['on'],
               rate_off=rate['off'], rate_ratio=_ratio(rate['off'], rate['on']), held=None, held_exact=held_exact,
               held_counts=held_counts, hold_tol=HOLD_TOL,
               max_count_on=float(out['on']['spike_counts'].to_numpy(dtype=float).max()),
               max_count_off=float(out['off']['spike_counts'].to_numpy(dtype=float).max()),
               input_sha256=frame_sha256(sim['built'].orn), n_glomeruli=int(sim['built'].orn.shape[0]), **sim['pn'],
               **(sim.get('e135') or {}), seconds=round(float(seconds), 1), host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), thread_limit=os.environ.get('OMP_THREAD_LIMIT'),
               **commits())
    row['held'] = is_held(row)
    return row


def read_with_input(tag: str, m: Mapping, wiring: str, inp: str, orn_of, lane: str, root: Path,
                    dirs: Sequence[Path], fields: Mapping, reclaim: bool = False, done: Optional[set] = None,
                    label: str = LABEL) -> Optional[dict]:
    """One read with an input of the runner's, claimed under `root` (`claim`; None if `tag` is in `done` or claimed
    elsewhere): `simulate_with_input` of model `m` on `wiring` with input `orn_of()` (built once the claim is held), the
    run saved in each of `dirs` (E134's step-3 layout; its info holds `fields`, the model, the start, the hold and the
    input's sha256), its row (`input_row`) appended to <root>/reads_<host>_<lane>.csv and its provenance (with
    `H.model_provenance`) to <root>/provenance_read_<host>_<lane>.json. The claim is released on failure; the read's
    simulators are collected before it returns."""
    from experiments import E134_population_baseline as B
    from experiments.E77_input_screen import frame_sha256
    from kcq import stage_readings as R
    root = Path(root)
    if done is not None and tag in done:
        return None
    if not claim(tag, lane, root, reclaim):
        print(f'{label} {tag}: claimed by another process, skipped', flush=True)
        return None
    t0 = time.time()
    sim = orn = None
    try:
        lock134 = R.require_lock()
        orn = orn_of()
        sim = simulate_with_input(m, wiring, inp, orn, lock134, label=f'{label} {tag}')
        hd = sim['hold']
        hold_rec = {k: hd.get(k) for k in ('thr_factor', 'apl_factor', 'n_on', 'n_off', 'target_on', 'target_off',
                                           'at_bound_thr', 'at_bound_apl', 'n_sims', 'history')}
        info = dict(fields)
        info.update(model=B.FAMILY, wiring=wiring, panel=inp, reading='read', experiment=EXPERIMENT,
                    setting=m['setting'], arm=m['arm'], z=m['z'], params=sim['params'], params_off=sim['params_off'],
                    start=m['start'], p_start=sim['p_start'], targets=list(sim['targets']), hold=hold_rec,
                    **sim['pn'], **(sim.get('e135') or {}), tag=tag, host=_host(), lane=lane, time=_now(),
                    input_sha256=frame_sha256(orn), input_glomeruli=[str(g) for g in orn.index])
        R.save_step3_run(tag, sim['out'], sim['built'].meta, sim['built'].orn, info, dirs)
        row = input_row(tag, m, sim, wiring, inp, dict(fields, setting=m['setting']), lane, time.time() - t0)
        e136()._append_row(root / f'reads_{_host()}_{lane}.csv', row)
        prov_path = root / f'provenance_read_{_host()}_{lane}.json'
        prov = _read_json(prov_path) or dict(part='read', lane=lane, script=SCRIPT, points={})
        prov['points'][tag] = dict(info={k: v for k, v in sim['built'].info.items() if not str(k).startswith('_')},
                                   params=sim['params'], params_off=sim['params_off'], hold=hold_rec,
                                   model=H.model_provenance(orn_deltas=sim['built'].orn))
        _write_json(prov_path, prov)
        print(f"{label} {tag}: {row['seconds']:.0f} s, n on {row['n_on']} / {row['target_on']}, off {row['n_off']} / "
              f"{row['target_off']}, held {row['held']} (exact {row['held_exact']})", flush=True)
        return row
    except BaseException:
        B.release(tag, root=root)
        raise
    finally:
        sim = orn = None
        gc.collect()


def compare_runs(run, ref) -> dict:
    """A run against a reference run: the differing entries of each condition's responses and spike counts and of every
    stage matrix the reference holds (E147's `frame_diff`, odor columns abbreviated; -1 where shapes or labels differ; a
    matrix the run lacks listed in 'frames_missing'), and the parameters' largest relative difference over both
    conditions; 'exact' when every count is 0, nothing is missing and the parameters agree within
    IDENTITY_PARAM_RTOL."""
    from kcq import stage_readings as R
    frame_diff = e147r().frame_diff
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
        pa = {k: float(v) for k, v in (ref.info.get(key) or {}).items() if np.isscalar(v)}
        pb = {k: float(v) for k, v in (run.info.get(key) or {}).items() if np.isscalar(v)}
        for k in set(pa) | set(pb):
            if k not in pa or k not in pb:
                rel[f'{key}/{k}'] = float('inf')
            else:
                rel[f'{key}/{k}'] = abs(pb[k] / pa[k] - 1.0) if pa[k] != 0.0 else abs(pb[k])
    worst = max(rel.values()) if rel else float('inf')
    rec = dict(counts=counts, frames=frames, n_frames=len(frames), frames_missing=missing, params_max_rel_diff=worst,
               param_rtol=IDENTITY_PARAM_RTOL, reference_tag=getattr(ref, 'tag', None),
               reference_source=getattr(ref, 'source', None),
               reference_commits={k: ref.info.get(k) for k in ('queue_commit', 'pyolfsysm_commit')},
               reference_time=ref.info.get('time'), reference_host=ref.info.get('host'))
    rec['exact'] = bool(all(v == 0 for v in counts.values()) and all(v == 0 for v in frames.values()) and not missing
                        and worst <= IDENTITY_PARAM_RTOL)
    return rec


def _records(part: str) -> Dict[str, dict]:
    """A part's identity records (<part>/identity_*.json of every lane), by tag; a tag recorded not exact by any lane
    stays not exact."""
    out: Dict[str, dict] = {}
    for f in sorted(part_root(part).glob('identity_*.json')):
        for tag, rec in _read_json(f).get('records', {}).items():
            if tag not in out or not rec.get('exact'):
                out[tag] = rec
    return out


def _record(part: str, lane: str, tag: str, rec: Mapping) -> None:
    path = part_root(part) / f'identity_{lane}.json'
    d = _read_json(path) or dict(lane=lane, host=_host(), script=SCRIPT, records={})
    d['records'][tag] = dict(rec)
    _write_json(path, d)


def identity_with_input(tag: str, setting, inp: str, wiring: str, orn_of, part: str, lane: str,
                        dirs: Sequence[Path], fields: Mapping, reclaim: bool = False) -> Optional[dict]:
    """An identity read of steps 2 and 5: `setting` on `wiring` with input `orn_of()` (the rows at zero; the
    zero-deviation input fly), read as a read (`read_with_input`, its row in the part's table), its run compared with
    the setting's saved read at the lab's input (`reference_run`, `compare_runs`) and recorded in
    <part>/identity_<lane>.json. A tag recorded exact is not run again; one read but not recorded is compared from its
    saved run; one claimed by another lane is left to it (None)."""
    from kcq import stage_readings as R
    prev = _records(part).get(tag)
    if prev is not None and prev.get('exact'):
        return prev
    m = model_of(setting, inp, wiring)
    if tag not in done_tags(part):
        row = read_with_input(tag, m, wiring, inp, orn_of, lane, part_root(part), dirs, fields, reclaim=reclaim,
                              label=f'{LABEL} identity')
        if row is None:
            return None
    run = R.load_step3_run(tag, dirs=dirs)
    rec = dict(compare_runs(run, reference_run(setting, inp, wiring)), tag=tag, setting=m['setting'], input=inp,
               wiring=wiring, host=_host(), lane=lane, time=_now(), **commits())
    _record(part, lane, tag, rec)
    print(f"{LABEL} identity {tag}: exact {rec['exact']}, counts {rec['counts']}, {rec['n_frames']} stage frames "
          f"(differing {sum(v != 0 for v in rec['frames'].values())}, missing {rec['frames_missing']}), parameters' "
          f"largest relative difference {rec['params_max_rel_diff']:.3g}", flush=True)
    return rec


def require_part_open(step0_passed: bool = True) -> dict:
    """The gates of steps 2 and 5: disco's `require_lock()` (its new cells disco's, `check_lock_cells`), disco's
    `require_step0(passed=step0_passed)` and the runner's identity (`require_identity`), A1 in its 'search' mode.
    Step 2 passes True: the entry's Priority starts steps 2 and 3 once step 0's identities pass, as the grid. Step 5
    passes False: it follows step 4, which reads step 0's record as disco's later parts do (a failed identity stops
    only the cells concerned, letter (k), and the grid itself does not start before every identity passed). Returns
    the lock."""
    M = disco()
    lock = M.require_lock()
    check_lock_cells(lock)
    M.require_step0(passed=bool(step0_passed))
    require_identity()
    require_search_mode()
    return lock


# ---------------------------------------------------------------------------
# step 2: each panel's own glomeruli (beside)

OWN_SETTINGS: Tuple[str, ...] = ('family', 'A1')
OWN_INPUTS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures')
# the panels' own glomeruli as measured in the lab's ORN recordings (E93's LAB_MEGAMAT and LAB_VALIDATION); the
# mixtures' are those of their input (`natmix_orn_deltas()`) beyond the lab input's 36 that the wiring has
OWN_FIXED: Dict[str, Tuple[str, ...]] = {'megamat': ('VA4', 'VL1'), 'validation2': ('DL4', 'VM4')}
PERMUTATION_FORMS: Tuple[str, ...] = ('block_within_panel', 'block_all', 'per_row_within_panel')
_GLOMERULI: Dict[str, Tuple[str, ...]] = {}


def wiring_glomeruli(wiring: str) -> Tuple[str, ...]:
    """The glomeruli with PN boutons in a wiring: the boutons' glomeruli in the units' metadata of E134's saved
    megamat_held run on it (<tag>_units.json, locally, else the archive; 54 on the hemibrain and its shuffles); cached.
    FileNotFoundError where it is not saved."""
    if wiring not in _GLOMERULI:
        from experiments import E134_population_baseline as B
        from kcq import stage_readings as R
        tag = B.tag_of(B.Point('megamat', 'held', wiring))
        f = next((Path(d) / f'{tag}_units.json' for d in R.step3_dirs() if (Path(d) / f'{tag}_run.json').exists()),
                 None)
        if f is None:
            raise FileNotFoundError(f"E134's {tag} is not saved")
        meta = json.loads(f.read_text())
        _GLOMERULI[wiring] = tuple(sorted({str(g) for g in meta['bouton_glomerulus']}))
    return _GLOMERULI[wiring]


def own_source(inp: str) -> pd.DataFrame:
    """The full measured table a panel's own rows come from: `megamat_orn_deltas()`, `validation2_orn_deltas()` (all
    their glomeruli), E134's `mixture_input()` (the mixture panels' stimuli, all `natmix_orn_deltas()`'s glomeruli)."""
    if inp == 'mixtures':
        from experiments import E134_population_baseline as B
        return B.mixture_input()
    from pyolfsysm.mb_model import megamat_orn_deltas, validation2_orn_deltas
    if inp == 'megamat':
        return megamat_orn_deltas()
    if inp == 'validation2':
        return validation2_orn_deltas()
    raise ValueError(f'{inp=}')


def own_glomeruli(inp: str, wiring: str) -> List[str]:
    """The panel's own glomeruli added to its input (E93's rows, per panel): megamat VA4 and VL1, validation2 DL4 and
    VM4, the mixtures' further glomeruli (those of `own_source('mixtures')` beyond the lab input's 36: DA1, V, VA1d,
    VA1v, VL1, DA4l, DA4m) that the wiring has (`wiring_glomeruli`), in the source's order."""
    lab = H.apl16_orn_deltas()
    if inp in OWN_FIXED:
        gl = list(OWN_FIXED[inp])
    elif inp == 'mixtures':
        gl = [str(g) for g in own_source(inp).index if g not in lab.index]
    else:
        raise ValueError(f'{inp=}')
    have = set(wiring_glomeruli(wiring))
    return [g for g in gl if g in have]


def own_rows(inp: str, wiring: str) -> pd.DataFrame:
    """The panel's own glomeruli's rows as measured, on the panel input's columns (E134's `panel_input`, exactly its
    labels and order). RuntimeError for a NaN or a column the source lacks."""
    from experiments import E134_population_baseline as B
    lab = B.panel_input(inp)
    src = own_source(inp)
    gl = own_glomeruli(inp, wiring)
    missing = [c for c in lab.columns if c not in src.columns]
    if missing:
        raise RuntimeError(f'{inp}: the source lacks the input\'s columns {missing}')
    rows = src.loc[gl, list(lab.columns)].astype(float)
    if rows.isna().any().any():
        raise RuntimeError(f'{inp}: NaN in the own rows {gl}')
    rows.columns = lab.columns
    rows.index.name = lab.index.name
    return rows


def _blocks(columns, within_panel: bool) -> List[np.ndarray]:
    """The column positions permuted together: per top-level panel label of the columns (the mixtures' kiwi and control
    stimuli apart), or all at once."""
    if not within_panel or not isinstance(columns, pd.MultiIndex):
        return [np.arange(len(columns))]
    lev = np.asarray(columns.get_level_values(0))
    return [np.flatnonzero(lev == v) for v in dict.fromkeys(lev)]


def _derangement(n: int, rng) -> np.ndarray:
    """The first permutation of n drawn from `rng` with no element in place (n >= 2; the identity for n < 2)."""
    if n < 2:
        return np.arange(n)
    while True:
        p = rng.permutation(n)
        if not (p == np.arange(n)).any():
            return p


def permute_rows(rows: pd.DataFrame, seed: int, form: str) -> pd.DataFrame:
    """The added rows with their odor labels permuted (READINGS' own_permutation_form): 'block_within_panel' one
    derangement of the columns within each panel of the input applied to all the rows together (each row keeps its
    values and loses its odors, the rows' joint pattern across odors kept), 'block_all' the same over all the columns at
    once, 'per_row_within_panel' each row's values permuted over the odors on its own within each panel (E93's PO
    control: one generator, rows in order). `seed` seeds numpy's default_rng."""
    if form not in PERMUTATION_FORMS:
        raise ValueError(f'{form=}')
    rng = np.random.default_rng(int(seed))
    x = rows.to_numpy(dtype=float).copy()
    blocks = _blocks(rows.columns, within_panel=form != 'block_all')
    if form.startswith('block'):
        for b in blocks:
            x[:, b] = x[:, b[_derangement(len(b), rng)]]
    else:
        for i in range(x.shape[0]):
            for b in blocks:
                x[i, b] = x[i, b[rng.permutation(len(b))]]
    return pd.DataFrame(x, index=rows.index, columns=rows.columns)


def own_variants() -> Tuple[str, ...]:
    """Step 2's input variants: 'zero' (the identity), 'measured', then 'perm<seed>' for each of READINGS'
    own_permutation_seeds (RuntimeError while open)."""
    return ('zero', 'measured') + tuple(f'perm{int(s)}' for s in require_reading('own_permutation_seeds'))


def own_input(inp: str, variant: str, wiring: str) -> pd.DataFrame:
    """The panel's input (E134's `panel_input`, the lab input's 36 rows unchanged) followed by its own glomeruli's rows
    (`own_rows`): 'measured' as recorded, 'perm<seed>' with their odor labels permuted (`permute_rows`, READINGS'
    own_permutation_form), 'zero' at 0 (the identity: the model zero-fills a glomerulus without input, so it must return
    the read at the lab's input)."""
    from experiments import E134_population_baseline as B
    lab = B.panel_input(inp).astype(float)
    rows = own_rows(inp, wiring)
    if variant == 'zero':
        rows = rows * 0.0
    elif variant.startswith('perm') and variant[4:].isdigit():
        rows = permute_rows(rows, int(variant[4:]), require_reading('own_permutation_form'))
    elif variant != 'measured':
        raise ValueError(f'{variant=}')
    out = pd.concat([lab, rows])
    out.index.name = lab.index.name
    return out


def own_tag(setting: str, inp: str, variant: str, wiring: str) -> str:
    """A step-2 read's tag, 'own_<setting>_<input>_<variant>_<wiring>' (variant 'zero', 'measured' or 'perm<seed>')."""
    ok = variant in ('zero', 'measured') or (variant.startswith('perm') and variant[4:].isdigit())
    if setting not in OWN_SETTINGS or inp not in OWN_INPUTS or not ok:
        raise ValueError(f'{setting=} {inp=} {variant=}')
    return f'own_{setting}_{inp}_{variant}_{wiring}'


def own_identity_wirings(inp: Optional[str] = None) -> Tuple[str, ...]:
    """The wirings of step 2's zero identities on an input (READINGS' own_identity_wirings): 'P3' (N17) gives P3 and
    every wiring whose set of added glomeruli (`own_glomeruli`) differs from P3's (none where all eight hold the same);
    'all8' the eight. Without `inp`, the union over OWN_INPUTS in WIRINGS' order."""
    v = require_reading('own_identity_wirings')
    M = disco()
    if v == 'all8':
        return tuple(M.WIRINGS)
    if inp is None:
        ws = {w for i in OWN_INPUTS for w in own_identity_wirings(i)}
        return tuple(w for w in M.WIRINGS if w in ws)
    ref = set(own_glomeruli(inp, IDENTITY_WIRING))
    return (IDENTITY_WIRING,) + tuple(w for w in M.WIRINGS
                                      if w != IDENTITY_WIRING and set(own_glomeruli(inp, w)) != ref)


def own_glomeruli_by_wiring() -> Dict[str, Dict[str, List[str]]]:
    """Per input, each wiring's added glomeruli (`own_glomeruli`), for N17's check."""
    return {i: {w: own_glomeruli(i, w) for w in disco().WIRINGS} for i in OWN_INPUTS}


def own_control_wirings() -> Tuple[str, ...]:
    """The wirings of step 2's permuted control (READINGS' own_permutation_wirings: 'all8' or 'T')."""
    v = require_reading('own_permutation_wirings')
    return tuple(disco().WIRINGS) if v == 'all8' else tuple(disco().T_WIRINGS)


def planned_own() -> List[Tuple[str, str, str, str]]:
    """Step 2's reads as (setting, input, variant, wiring), in a lane's order: the zero identities, then the measured
    rows on the eight wirings, then the permuted control; within each, per setting (the family, A1) and input
    (megamat, validation2, the mixtures)."""
    M = disco()
    out = [(s, i, 'zero', w) for s in OWN_SETTINGS for i in OWN_INPUTS for w in own_identity_wirings(i)]
    out += [(s, i, 'measured', w) for s in OWN_SETTINGS for i in OWN_INPUTS for w in M.WIRINGS]
    out += [(s, i, v, w) for v in own_variants() if v.startswith('perm') for s in OWN_SETTINGS for i in OWN_INPUTS
            for w in own_control_wirings()]
    return out


def own_fields(setting: str, inp: str, variant: str, wiring: str) -> dict:
    """A step-2 read's descriptors: step 2, the variant, the added glomeruli, READINGS' permutation form for a permuted
    one."""
    return dict(step=2, variant=variant, added_glomeruli=' '.join(own_glomeruli(inp, wiring)),
                permutation_form=READINGS['own_permutation_form'] if variant.startswith('perm') else None)


def part_own(lane: Optional[str] = None, reverse: bool = False, reclaim: bool = False,
             max_reads: Optional[int] = None, archive: bool = True) -> dict:
    """One lane of step 2's reads (`planned_own`; `reverse` from its other end), after disco's lock, step 0's identities
    all passed and the runner's identity (`require_part_open(step0_passed=True)`). The zero identities are read and
    compared as they come (`identity_with_input`); a measured or permuted read of a setting and input waits until that
    pair's zero identities are all recorded exact (skipped otherwise; a failed one stops that pair's reads, letter (k)).
    The seed-2 draw of N15 is `--part own-second`. Returns a summary."""
    lane = lane_name(lane)
    require_part_open(step0_passed=True)
    jobs = planned_own()
    zero = {(s, i): [own_tag(s, i, 'zero', w) for w in own_identity_wirings(i)] for s in OWN_SETTINGS
            for i in OWN_INPUTS}
    root, dirs = part_root(OWN), run_dirs(OWN, archive)
    made, waiting, failed = [], set(), set()
    for s, i, v, w in (jobs[::-1] if reverse else jobs):
        tag = own_tag(s, i, v, w)
        orn_of = (lambda i=i, v=v, w=w: own_input(i, v, w))
        fields = own_fields(s, i, v, w)
        if v == 'zero':
            rec = identity_with_input(tag, s, i, w, orn_of, OWN, lane, dirs, fields, reclaim=reclaim)
            if rec is not None and not rec.get('exact'):
                failed.add((s, i))
            continue
        recs = _records(OWN)
        if any(not recs.get(t, {}).get('exact', False) for t in zero[(s, i)]):
            (failed if any(t in recs and not recs[t].get('exact') for t in zero[(s, i)]) else waiting).add((s, i))
            continue
        row = read_with_input(tag, model_of(s, i, w), w, i, orn_of, lane, root, dirs, fields, reclaim=reclaim,
                              done=done_tags(OWN))
        if row is not None:
            made.append(row['tag'])
        if max_reads is not None and len(made) >= max_reads:
            break
    tab = done_tags(OWN)
    summary = dict(lane=lane, made_here=len(made), waiting_on_identity=sorted(waiting), identity_failed=sorted(failed),
                   done=len(tab & {own_tag(*j) for j in jobs}), planned=len(jobs))
    print(json.dumps(summary, indent=1, default=str), flush=True)
    return summary


# ---------------------------------------------------------------------------
# step 2's second draw (N15: E93's rule)

SECOND_SEED = 2
# the reading a setting's input is judged on (strength by odor, all the flies): megamat's stage error (its four stages),
# the six's error (validation2/k), the control mixtures' error (cmix); disco's reading names
SECOND_READING: Dict[str, str] = {'megamat': 'stage', 'validation2': 'validation2/k', 'mixtures': 'cmix'}
# E136's scored spreads (measure_strength classes.json 'spreads'), beside each reading's own (megamat's is the one used)
E136_SPREAD_KEY: Dict[str, str] = {'megamat': 'stage', 'validation2': 'validation2/validation2/on',
                                   'mixtures': 'mixtures/cmix/on'}
# what a second draw covers once a setting's input moves: 'setting_input' (seed 2 for that setting on that input, 8
# reads, 48 at most) or 'input' (seed 2 for both settings on that input, 16 reads). Ruled 'setting_input' by a Fable
# subagent, claude-fable-5-2, spawned from viki 2026-11-30 12:02 (notes/E158_rulings.md, "N15's unit"): the trigger is
# read per setting and input, and the "(16 reads)" in N15 was the planner's miscount; the rule's words stand.
SECOND_DRAW_UNIT: Optional[str] = 'setting_input'
SECOND_DRAW_UNITS: Tuple[str, ...] = ('setting_input', 'input')
SECOND_FILE = 'second_draw.json'


def e136_spreads() -> Dict[str, float]:
    """E136's scored spreads on strength (results/E136_stage_population_fit/measure_strength/classes.json 'spreads': the
    SD, ddof 1, over the family's eight wirings; 'stage' the megamat stage error, 0.020)."""
    with e147r().e136() as F:
        return {k: float(v) for k, v in (_read_json(F.out_dir() / 'classes.json').get('spreads') or {}).items()}


def a1_fit_runs(wirings: Sequence[str]) -> Dict[str, object]:
    """A1's megamat runs on the S wirings at its classed point: its fit's best evaluation (E136's `megamat_runs`,
    measure_strength: A1_e<best_eval>_<wiring> in fit_dirs('A1'); best_eval 122, whose coordinates are the classed
    ones), the runs E136 scored A1's S wirings on. A1 has no read at the lab's megamat input on S."""
    from kcq import stage_readings as R
    with e147r().e136() as F:
        f = _read_json(F.out_dir() / 'fit_A1.json')
        if {k: float(v) for k, v in f['best_z'].items()} != F.fitted_z('A1'):
            raise RuntimeError("A1's best evaluation is not at its classed point")
        return {w: R.load_step3_run(f"A1_e{f['best_eval']}_{w}", dirs=F.fit_dirs('A1')) for w in wirings}


def _views_context():
    """For the block, disco's views folder is own_glomeruli/views/ (so that step 2's rows never enter step 4's tables)
    and disco's caches are emptied before and after."""
    import contextlib

    @contextlib.contextmanager
    def ctx():
        M = disco()
        old = M.DIRS.get('views')
        M.DIRS['views'] = part_root(OWN) / 'views'
        M._C.clear()
        try:
            yield M
        finally:
            M._C.clear()
            if old is None:
                M.DIRS.pop('views', None)
            else:
                M.DIRS['views'] = old
    return ctx()


def strength_errors(name: str, inp: str, runs: Mapping[str, object]) -> Dict[str, float]:
    """A set of runs' error on strength by odor against all the flies, per wiring, at SECOND_READING[inp], read by
    disco's reader (`read_cell` into own_glomeruli/views/, `gate_values` with each reading's own reading; megamat's
    stage error the root mean square of its four stages, disco's `megamat_term`)."""
    with _views_context() as M:
        M.read_cell(name, {inp: dict(runs)}, write=True)
        key = SECOND_READING[inp]
        rs = M.MEGAMAT_READINGS if key == 'stage' else (key,)
        vals = {r: M.gate_values(r, 'strength', M.HALF_ALL, mode='own', names=[name]) for r in rs}
        out = {}
        for w in runs:
            try:
                e = {r: float(vals[r].loc[(name, w)]) for r in rs}
            except KeyError:
                continue
            out[w] = M.megamat_term(e) if key == 'stage' else e[key]
        return out


def second_draw_decision(write: bool = True) -> dict:
    """N15's rule, once step 2's seed-1 reads are in: per setting and input, the change of SECOND_READING[input] on
    strength (`strength_errors`) from the setting's read at the lab's input (`reference_run`) to the measured rows, per
    wiring and its mean, against the reading's spread (D8: megamat's E136's scored spread of the stage error; the six's
    and the control mixtures' the SD, ddof 1, over the family's eight wirings of its own reading against all the flies,
    E136's scored value beside); a second draw where the mean moves by more than the spread, either way. A1's megamat
    change is read on T, where its read at the lab's input is saved; on S its measured reads go beside against its
    fit's best evaluation (`a1_fit_runs`). A pair whose reads are not all in is 'reads missing' and draws nothing.
    Written to own_glomeruli/second_draw.json with the commits."""
    from kcq import stage_readings as R
    M = disco()
    e136 = e136_spreads()
    # the family's errors at the lab's input on the eight wirings, per input: its pairs' base and the spreads (D8)
    fam_err = {i: strength_errors('family__base', i, {w: reference_run('family', i, w) for w in M.WIRINGS})
               for i in OWN_INPUTS}
    out = {}
    for s in OWN_SETTINGS:
        for i in OWN_INPUTS:
            T_only = (s == 'A1' and i == 'megamat')
            ws = tuple(M.T_WIRINGS) if T_only else tuple(M.WIRINGS)
            meas = {}
            for w in M.WIRINGS:
                try:
                    meas[w] = R.load_step3_run(own_tag(s, i, 'measured', w), dirs=run_dirs(OWN))
                except FileNotFoundError:
                    pass
            rec = dict(setting=s, input=i, reading=SECOND_READING[i], wirings=list(ws))
            missing = [w for w in ws if w not in meas]
            if missing:
                out[f'{s}/{i}'] = dict(rec, decision='reads missing', missing=missing, second=False)
                continue
            em = strength_errors(f'{s}__measured', i, {w: meas[w] for w in ws})
            eb = fam_err[i] if s == 'family' else strength_errors(f'{s}__base', i,
                                                                  {w: reference_run(s, i, w) for w in ws})
            ch = {w: em[w] - eb[w] for w in ws}
            own = spread(fam_err[i])
            sp = e136.get(E136_SPREAD_KEY['megamat']) if i == 'megamat' else own
            rec.update(measured=em, base=eb, change=ch, mean_change=float(np.mean(list(ch.values()))), spread=sp,
                       spread_source=("E136's scored spread of the megamat stage error" if i == 'megamat'
                                      else "SD (ddof 1) over the family's eight wirings, the reading's own"),
                       spread_own=own, spread_e136=e136.get(E136_SPREAD_KEY[i]))
            rec['second'] = bool(sp is not None and np.isfinite(sp) and abs(rec['mean_change']) > sp)
            rec['decision'] = 'second draw' if rec['second'] else 'one draw'
            if T_only and all(w in meas for w in M.S_WIRINGS):
                S_w = tuple(M.S_WIRINGS)
                ef = strength_errors('A1__fit_best_eval', i, a1_fit_runs(S_w))
                es = strength_errors('A1__measured_S', i, {w: meas[w] for w in S_w})
                rec['beside_S'] = dict(against="A1's fit's best evaluation (E136's megamat_runs)", measured=es, fit=ef,
                                       change={w: es[w] - ef[w] for w in S_w})
            out[f'{s}/{i}'] = rec
    doc = dict(rule=("N15 (notes/E158_rulings.md): seed 2 only if the measured rows move the input's reading on "
                     "strength by more than its spread, either way, in the mean over the wirings"), seed=SECOND_SEED,
               unit=SECOND_DRAW_UNIT, pairs=out, host=_host(), time=_now(), **commits())
    if write:
        _write_json(part_root(OWN) / SECOND_FILE, doc)
    return doc


def spread(values: Mapping[str, float]) -> float:
    """The SD (ddof 1) over the wirings' finite values (E136's spread; disco's `spread`)."""
    x = np.asarray([v for v in values.values() if np.isfinite(v)], dtype=float)
    return float(np.std(x, ddof=1)) if len(x) > 1 else float('nan')


def second_draw_pairs(doc: Mapping) -> List[Tuple[str, str]]:
    """The (setting, input) pairs a second draw reads from a decision (`second_draw_decision`), by SECOND_DRAW_UNIT
    (RuntimeError while it is open): the pairs that moved, or every setting on an input where one moved."""
    if SECOND_DRAW_UNIT not in SECOND_DRAW_UNITS:
        raise RuntimeError(f'SECOND_DRAW_UNIT is open ({SECOND_DRAW_UNITS}): a planner rules before --part own-second')
    moved = [(r['setting'], r['input']) for r in doc['pairs'].values() if r.get('second')]
    if SECOND_DRAW_UNIT == 'setting_input':
        return moved
    ins = {i for _, i in moved}
    return [(s, i) for s in OWN_SETTINGS for i in OWN_INPUTS if i in ins]


def part_own_second(lane: Optional[str] = None, reverse: bool = False, reclaim: bool = False,
                    max_reads: Optional[int] = None, archive: bool = True) -> dict:
    """N15's second draw: after the gates of step 2 (`require_part_open(step0_passed=True)`), refused until every
    measured read (48) and every seed-1 permuted read of step 2 is in; then the decision (`second_draw_decision`,
    written, kept once written) and, for the pairs it names (`second_draw_pairs`), the rows permuted with seed 2 on the
    control's wirings, claimed and resumed as every read. Returns a summary."""
    lane = lane_name(lane)
    require_part_open(step0_passed=True)
    done = done_tags(OWN)
    first = [own_tag(*j) for j in planned_own() if j[2] != 'zero']
    left = [t for t in first if t not in done]
    if left:
        raise RuntimeError(f"the second draw waits on step 2's seed-1 reads: {len(left)} of {len(first)} not in")
    path = part_root(OWN) / SECOND_FILE
    doc = _read_json(path) or second_draw_decision(write=True)
    pairs = second_draw_pairs(doc)
    jobs = [(s, i, f'perm{SECOND_SEED}', w) for s, i in pairs for w in own_control_wirings()]
    root, dirs = part_root(OWN), run_dirs(OWN, archive)
    made = []
    for s, i, v, w in (jobs[::-1] if reverse else jobs):
        row = read_with_input(own_tag(s, i, v, w), model_of(s, i, w), w, i,
                              (lambda i=i, v=v, w=w: own_input(i, v, w)), lane, root, dirs, own_fields(s, i, v, w),
                              reclaim=reclaim, done=done_tags(OWN))
        if row is not None:
            made.append(row['tag'])
        if max_reads is not None and len(made) >= max_reads:
            break
    summary = dict(lane=lane, pairs=pairs, planned=len(jobs), made_here=len(made),
                   decisions={k: r.get('decision') for k, r in doc['pairs'].items()})
    print(json.dumps(summary, indent=1, default=str), flush=True)
    return summary


# ---------------------------------------------------------------------------
# step 5: the chosen cells on model flies

FLY_INPUTS: Tuple[str, ...] = ('validation2', 'megamat', 'mixtures')
MAX_CHOSEN = 3
ZERO_FLY = 'zero'


def input_flies(inp: str) -> List[str]:
    """An input's ORN flies (E150's `input_flies`: validation2's six, megamat's nine (E147's), the mixtures' nine)."""
    from experiments import E150_input_flies as I
    return list(I.input_flies(inp))


def fly_input(fly: str, inp: str) -> pd.DataFrame:
    """Input fly `fly`'s model input (E150's `input_fly`, its reproducible deviation and frozen frames; megamat E147's);
    the zero-deviation input (`zero_deviation_input`, the lab's input) for ZERO_FLY."""
    from experiments import E150_input_flies as I
    return I.zero_deviation_input(inp) if fly == ZERO_FLY else I.input_fly(fly, inp)


def fly_tag(c, inp: str, fly: str, wiring: str) -> str:
    """A step-5 read's tag, 'fly_<cell name>_<input>_<fly>_<wiring>' (fly 'zero' for the identity)."""
    if inp not in FLY_INPUTS:
        raise ValueError(f'{inp=}')
    return f'fly_{c.name}_{inp}_{fly}_{wiring}'


def chosen_cells(names: Sequence[str]) -> list:
    """The chosen cells (disco's names or the saved cells' short names), three at most, distinct, in the order given."""
    cells = [find_cell(n) for n in names]
    if not cells or len(cells) > MAX_CHOSEN or len({c.name for c in cells}) != len(cells):
        raise ValueError(f'step 5 reads one to {MAX_CHOSEN} distinct cells: {list(names)}')
    return cells


def planned_flies(cells: Sequence) -> List[Tuple[object, str, str, str]]:
    """Step 5's reads as (cell, input, fly, wiring), in a lane's order: per cell its identities (the zero-deviation fly
    on IDENTITY_WIRING, one per input), then per input (validation2, megamat, the mixtures) the T wirings, each with the
    input's flies."""
    M = disco()
    out = []
    for c in cells:
        out += [(c, i, ZERO_FLY, IDENTITY_WIRING) for i in FLY_INPUTS]
        out += [(c, i, f, w) for i in FLY_INPUTS for w in M.T_WIRINGS for f in input_flies(i)]
    return out


def input_checks(inp: str) -> dict:
    """The input flies of an input before any read: E150's runner's `input_checks` (validation2 and the mixtures) or
    E147's (megamat): the zero-deviation input fly is the lab's input exactly, every fly has the lab input's glomeruli
    and stimuli and no NaN, the mean over the flies is the lab's input."""
    if inp == 'megamat':
        return e147r().input_checks(inp)
    from experiments import E150_reads as E150R
    return E150R.input_checks(inp)


def part_flies(names: Sequence[str], lane: Optional[str] = None, reverse: bool = False, reclaim: bool = False,
               max_reads: Optional[int] = None, archive: bool = True) -> dict:
    """One lane of step 5's reads (`planned_flies` of `chosen_cells`; `reverse` from its other end): each chosen cell
    on the T wirings with each ORN fly's own input (`fly_input`), both rates re-held from where the cell's read at the
    lab's input started (`model_of`), after disco's lock, step 0's record, the runner's identity
    (`require_part_open(step0_passed=False)`) and the input
    checks. A cell's identities (the zero-deviation fly on IDENTITY_WIRING must return its read at the lab's input,
    `reference_run`) are read and compared as they come; a cell's model flies on an input wait until its identity there
    is recorded exact (a failed one stops them, letter (k)). Returns a summary."""
    lane = lane_name(lane)
    require_part_open(step0_passed=False)
    cells = chosen_cells(names)
    checks = {i: input_checks(i) for i in FLY_INPUTS}
    jobs = planned_flies(cells)
    root, dirs = part_root(FLIES), run_dirs(FLIES, archive)
    made, waiting, failed = [], set(), set()
    for c, i, f, w in (jobs[::-1] if reverse else jobs):
        tag = fly_tag(c, i, f, w)
        fields = dict(step=5, **cell_fields(c), fly=f, input_variant='zero' if f == ZERO_FLY else 'repro')
        orn_of = (lambda f=f, i=i: fly_input(f, i))
        if f == ZERO_FLY:
            rec = identity_with_input(tag, c, i, w, orn_of, FLIES, lane, dirs, fields, reclaim=reclaim)
            if rec is not None and not rec.get('exact'):
                failed.add((c.name, i))
            continue
        rec = _records(FLIES).get(fly_tag(c, i, ZERO_FLY, IDENTITY_WIRING))
        if rec is None or not rec.get('exact'):
            (failed if rec is not None else waiting).add((c.name, i))
            continue
        row = read_with_input(tag, model_of(c, i, w), w, i, orn_of, lane, root, dirs, fields, reclaim=reclaim,
                              done=done_tags(FLIES))
        if row is not None:
            made.append(row['tag'])
        if max_reads is not None and len(made) >= max_reads:
            break
    summary = dict(lane=lane, cells=[c.name for c in cells], made_here=len(made), waiting_on_identity=sorted(waiting),
                   identity_failed=sorted(failed), done=len(done_tags(FLIES) & {fly_tag(*j) for j in jobs}),
                   planned=len(jobs), input_checks={i: bool(v) for i, v in checks.items()})
    print(json.dumps(summary, indent=1, default=str), flush=True)
    return summary


# ---------------------------------------------------------------------------
# the CLI

# ---------------------------------------------------------------------------
# variants: the model-output archive's table

# the parts whose runs the archive holds (identity's runs are local only), in this order
ARCHIVED_PARTS: Tuple[str, ...] = (GRID, OWN, FLIES)
# the reads' columns a variants.csv row takes: the cell and its factors, the input's variant, both conditions' absolute
# parameters, the hold, the PN normalization's terms, the coordinates, the response rates, the input's hash, the commits
VARIANT_PARAM_KEYS: Tuple[str, ...] = ('fixed_thr', 'wAPLKC_scale', 'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale',
                                       'wKCKC_scale')
VARIANT_READ_COLUMNS: Tuple[str, ...] = (
    'cell', 'inhadd_level', 'kckc_factor', 'aplpn_factor', 'added_glomeruli', 'permutation_form', 'input_variant',
    *VARIANT_PARAM_KEYS, *(f'off_{k}' for k in VARIANT_PARAM_KEYS), 'thr_factor', 'apl_factor', 'at_bound_thr',
    'at_bound_apl', 'pn_inhadd', 'pn_inhsc', 'z_aplpn', 'z_kckc', 'z_inhadd', 'z_inhsc', 'rate_on', 'rate_off',
    'max_count_on', 'max_count_off', 'target_on', 'target_off', 'input_sha256', 'queue_commit', 'pyolfsysm_commit')


def run_kind(part: str, r: Mapping) -> str:
    """A description of an archived run (`write_variants`): its step, setting or cell, input and wiring."""
    if part == GRID:
        return (f"the calyx grid's cell {r.get('cell')} (pn_inhadd {r.get('inhadd_level')}, KC-KC x{r.get('kckc_factor')}, "
                f"APL->bouton x{r.get('aplpn_factor')}) on the {r.get('panel')} input, wiring {r.get('wiring')}, both "
                "response rates re-held at the panel's operating point")
    if part == OWN:
        return (f"step 2: {r.get('setting')} on the {r.get('input')} input with the panel's own glomeruli added "
                f"({r.get('input_variant')}), wiring {r.get('wiring')}, both response rates re-held")
    return (f"step 5: the chosen cell {r.get('cell')} on the {r.get('input')} input of ORN fly {r.get('fly')} (a model "
            f"fly), wiring {r.get('wiring')}, both response rates re-held")


def write_variants(arch: Optional[Path] = None, out: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in disco's results_dir(), for the model-output archive's params.csv: one row per run the archive
    holds (`arch`, default `archive_root()`; <part>/read/<tag>_run.json of ARCHIVED_PARTS, written there by this runner
    from every host that ran it). A row has the tag (the files' variant name, unique over the archive), the part and its
    folder (subdir), the step, the setting (the cell's name in the grid and step 5, 'family' or 'A1' in step 2), the
    input, fly and wiring, the input's variant ('zero', 'measured' or the permutation in step 2; the input flies' variant
    in step 5), a description (`run_kind`), the model, and from the reads' row of the tag (`reads_table` of its part)
    VARIANT_READ_COLUMNS (the run's own record where the row lacks one; pn_inhadd and pn_inhsc the cell's own terms where
    the read ran olfsysm's default PN stage and recorded none), whether the read is held (`is_held`), and where
    and when it ran. Written to `out` (default variants.csv in disco's results_dir()). A run with no row in its part's
    reads, or a tag twice, is refused."""
    arch = Path(arch) if arch is not None else archive_root()
    rows, unread = [], []
    for part in ARCHIVED_PARTS:
        reads = reads_table(part)
        reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
        for q in sorted((arch / part / READ_SUB).glob('*_run.json')):
            d = json.loads(q.read_text())
            tag = str(d.get('tag') or q.name[:-len('_run.json')])
            if not len(reads) or tag not in reads.index:
                unread.append(f'{part}/{tag}')
                continue
            row = reads.loc[tag]

            def get(c, default=None):
                v = row.get(c) if c in row.index else None
                if v is None or (isinstance(v, float) and np.isnan(v)):
                    v = d.get(c, default)
                return v

            r = dict(tag=tag, variant=tag, part=part, subdir=f'{part}/{READ_SUB}', step=get('step'),
                     setting=get('setting') or get('cell'), input=get('input') or get('panel'), panel=get('panel'),
                     fly=get('fly'), wiring=get('wiring'), reading='identity' if 'zero' in (get('variant'), get('fly'))
                     else 'read', model=d.get('model'))
            for c in VARIANT_READ_COLUMNS:
                v = get(c)
                if v is None and c in VARIANT_PARAM_KEYS:
                    v = (d.get('params') or {}).get(c)
                elif v is None and c.startswith('off_'):
                    v = (d.get('params_off') or {}).get(c[len('off_'):])
                r[c] = v
            for k in ('pn_inhadd', 'pn_inhsc'):
                if r.get(k) is None:
                    # a cell at the family's additive term runs olfsysm's default PN stage: the cell's own terms
                    r[k] = get(f'cell_{k}')
            if part == OWN:
                r['input_variant'] = get('variant')
            if not r.get('z_aplpn') and isinstance(d.get('z'), dict):
                r.update({f'z_{k}': v for k, v in d['z'].items()})
            r['held'] = is_held(row)
            r['kind'] = run_kind(part, r)
            r.update(host=get('host'), lane=get('lane'), time=get('time'))
            rows.append(r)
    if unread:
        raise ValueError(f'{len(unread)} archived runs have no row in their part\'s reads: {sorted(unread)[:5]}')
    df = pd.DataFrame(rows)
    if df.empty:
        raise FileNotFoundError(f'no <part>/{READ_SUB}/<tag>_run.json under {arch}')
    if df.tag.duplicated().any():
        raise ValueError(f'runs named twice: {sorted(df.loc[df.tag.duplicated(), "tag"])[:5]}')
    df.to_csv(Path(out) if out is not None else Path(disco().results_dir()) / 'variants.csv', index=False)
    return df


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('identity', 'grid', 'own', 'own-second', 'flies', 'status', 'variants'))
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
    if a.part in ('identity', 'grid', 'own', 'own-second', 'flies'):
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
    elif a.part == 'own-second':
        part_own_second(a.lane, reverse=a.reverse, reclaim=a.reclaim, max_reads=a.max_reads, archive=not a.no_archive)
    elif a.part == 'flies':
        if not a.cells:
            raise SystemExit('--part flies needs --cells (the chosen cells, three at most)')
        part_flies(a.cells, a.lane, a.reverse, a.reclaim, a.max_reads, not a.no_archive)
    elif a.part == 'variants':
        print(f'variants.csv: {len(write_variants())} runs', flush=True)
    else:
        print(json.dumps(status(), indent=1, default=str))


if __name__ == '__main__':
    main()

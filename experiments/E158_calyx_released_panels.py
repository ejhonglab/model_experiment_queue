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
- The reads' ids, layout and claims are viki's runner's (experiments/E158_calyx_grid_reads.py). Step 4 asks one thing
  of it, `runner_run(cell, input, wiring)`: the (tag, folders) of a new cell's read in E134's step-3 layout, loaded by
  `stage_readings.load_step3_run`; and its rows' held flag (`cell_held`). INPUTS: megamat, validation2, mixtures, apl16.
- What step 4 reads from a cell: `cell_runs(cell, input, wirings)` (a saved cell's runs from its own experiment, E143's
  `setting_runs`; a new cell's through `runner_run`) and `cell_views(cell, key, wiring)` (the views of one reading,
  'stage/panel/condition', as E143 and E155 read a saved setting: megamat's four stages and the somata of validation2,
  the mixtures and the APL16 panel with APL on and off).
- The losses as functions of a cell's errors: READINGS (the seven readings: megamat's four stages, the six's somata,
  the APL16 somata with APL on and off), GATES ('strength', 'strength_pattern'), `reading_error(views, ref, gate)`,
  `megamat_term(errors, without_boutons=False)`, `apl16_term(errors)`, `loss_terms(errors, gate)`, `loss(errors, gate,
  form='joint')` with the forms beside (megamat's term alone, each term alone, megamat without the boutons, equal weight
  per reading).
- Rule 2: `consistency(by_split_a, by_split_b)` (per joint split, ρ over the 24 cells between the loss against one half
  of the flies and the other; it decides at 0.8 or more at the median and 0.5 at the least).
- `classify_choice(...)`, `wording(cls)`, `results_dir()`, `local_dir()`, `archive_dir()`, `require_lock()`.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E158_calyx_released_panels --part lock    # then commit experiments/E158_lock.json
    ./venv/bin/python -u -m experiments.E158_calyx_released_panels --part step0
    ./venv/bin/python -u -m experiments.E158_calyx_released_panels --part step1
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


# ---------------------------------------------------------------------------
# what step 4 reads from a cell

READINGS: Tuple[str, ...] = ('pn_dendrite/megamat/on', 'pn_bouton/megamat/on', 'kc_claw/megamat/on',
                             'kc_soma/megamat/on', 'kc_soma/validation2/on', 'kc_soma/apl16/on', 'kc_soma/apl16/off')
MEGAMAT_READINGS: Tuple[str, ...] = READINGS[:4]
TEST_READINGS: Tuple[str, ...] = ('kc_soma/cmix/on', 'kc_soma/kmix/on')
INPUT_OF: Dict[str, str] = {'megamat': 'megamat', 'validation2': 'validation2', 'cmix': 'mixtures', 'kmix': 'mixtures',
                            'apl16': 'apl16'}


def runner_run(c: Cell, inp: str, wiring: str) -> Optional[Tuple[str, List[Path]]]:
    """Where a new cell's read is (the one thing step 4 asks of viki's runner): (tag, folders) such that kcq's
    `stage_readings.load_step3_run(tag, dirs=folders)` loads it (E134's step-3 layout, every stage saved), or None where
    the read is not saved. Resolved through the runner's own function once it is pushed (its name goes in the lock)."""
    raise NotImplementedError('the stub: waits for viki\'s runner')


def cell_held(c: Cell, inp: str, wiring: str) -> Optional[bool]:
    """Whether a read held both response rates (the runner's row, E150's `is_held`); None where not read."""
    raise NotImplementedError('the stub: waits for viki\'s runner')


def cell_runs(c: Cell, inp: str, wirings: Sequence[str] = WIRINGS) -> Dict[str, object]:
    """A cell's runs on an input per wiring: a saved cell's from its own experiment (E143's `setting_runs` of
    `c.saved`), a new cell's through `runner_run`; a wiring not saved is left out."""
    raise NotImplementedError('the stub')


def cell_views(c: Cell, key: str, wiring: str) -> Optional[Dict[str, pd.Series]]:
    """The views of one reading ('stage/panel/condition', READINGS and TEST_READINGS) of a cell on one wiring at the
    averaged input, as E143 and E155 read a saved setting (E134's default readings: the flies' curve, noise and
    criterion, the wiring's seed index); None where the read is not saved."""
    raise NotImplementedError('the stub')


# ---------------------------------------------------------------------------
# the losses

GATES: Tuple[str, ...] = ('strength', 'strength_pattern')
TERMS: Tuple[str, ...] = ('megamat', 'six', 'apl16')
FORMS: Tuple[str, ...] = ('joint', 'megamat', 'six', 'apl16', 'megamat_without_boutons', 'per_reading')


def _rms(x: Sequence[float]) -> float:
    a = np.asarray([float(v) for v in x], dtype=float)
    return float(np.sqrt(np.mean(a ** 2))) if len(a) and np.isfinite(a).all() else float('nan')


def reading_error(views: Mapping[str, pd.Series], ref, gate: str) -> float:
    """A reading's error under a gate, in one-fly units: 'strength' strength by odor (E155's term 'strength');
    'strength_pattern' the root mean square of strength by odor and the pattern of sharing (E154's / E155's terms)."""
    raise NotImplementedError('the stub')


def megamat_term(errors: Mapping[str, float], without_boutons: bool = False) -> float:
    """The megamat stage error: the root mean square over megamat's four stages (the boutons at equal weight, ruling 4),
    or over the three without the boutons."""
    keys = [k for k in MEGAMAT_READINGS if not (without_boutons and k.startswith('pn_bouton/'))]
    return _rms([errors[k] for k in keys])


def apl16_term(errors: Mapping[str, float]) -> float:
    """The APL16 somata's term: the root mean square of APL on and APL off."""
    return _rms([errors['kc_soma/apl16/on'], errors['kc_soma/apl16/off']])


def loss_terms(errors: Mapping[str, float]) -> Dict[str, float]:
    """The three terms of a joint loss from the seven readings' errors (under one gate)."""
    return dict(megamat=megamat_term(errors), six=float(errors['kc_soma/validation2/on']), apl16=apl16_term(errors))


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
    against the other; the loss decides where the median is 0.8 or more and the least 0.5 or more (the 5th percentile
    where there are more than E150's SPLITS_ALL_MAX splits)."""
    from scipy.stats import spearmanr
    cols = [c for c in by_split_a.columns if c in by_split_b.columns]
    rho = pd.Series({c: float(spearmanr(by_split_a[c], by_split_b.loc[by_split_a.index, c]).correlation)
                     for c in cols})
    from experiments import E150_heldout_panels_calyx as E150
    least = float(rho.min()) if len(rho) <= E150.SPLITS_ALL_MAX else float(np.percentile(rho, LEAST_PERCENTILE))
    med = float(rho.median())
    return dict(n_splits=int(len(rho)), median=med, least=least,
                decides=bool(med >= CONSISTENT_MEDIAN and least >= CONSISTENT_MIN), rho=rho)


CLASS_NAMES: Tuple[str, ...] = ('holds', "the six's alone", 'megamat only', "one stage at another's cost",
                                'does not improve', 'no class')


def classify_choice(rec: Mapping) -> str:
    """A choice's class (the entry's): from its improvement of megamat (below the family by more than the bar and the
    control choice's fall) and the readings it keeps."""
    raise NotImplementedError('the stub')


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


def part_lock() -> dict:
    raise NotImplementedError('the stub')


def part_step0() -> dict:
    raise NotImplementedError


def part_step1() -> dict:
    raise NotImplementedError


def part_step4() -> dict:
    raise NotImplementedError


def part_score() -> dict:
    raise NotImplementedError


PARTS_CLI: Tuple[str, ...] = ('lock', 'step0', 'step1', 'step4', 'score')


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=PARTS_CLI)
    a = ap.parse_args(argv)
    print(json.dumps(globals()[f'part_{a.part}'](), indent=1, default=str)[:20000])


if __name__ == '__main__':
    main()

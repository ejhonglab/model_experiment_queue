#!/usr/bin/env python3
"""E162, a local APL in the best family: APL as the hemibrain's arbor units at the claws and the boutons, along the
coupling between units, on the hemibrain wiring against re-drawn wirings without spatial order (experiment_priorities.md,
E162; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37; moved on Tom's request of
2026-12-03 about 11:33, relayed by hal at 11:35; claimed by hal 2026-12-03 12:06; code by hal's Opus code subagent,
claude-opus-5-5). No fit, no search, no gate adopted, no setting chosen.

STUB (interface first): signatures and docstrings; the bodies raise NotImplementedError until implemented.

"The family", the classes as scored, the bar and the wirings S and T as in E136 and E139; the readings as in E134. A
read is E136's `read_at` of an arm that is the unrefitted family (z = 0, each wiring at its held megamat point) with APL
split into units (`unit_arm`, registered with E136's `extra_arms`), both rates held again at each panel's operating
point as E139's settings were.

Definitions (the entry's; fixed in the lock, experiments/E162_lock.json, before any coupling is read):
- a unit: one spatial region of the hemibrain's APL arbor in the calyx (Pratyush's segmentation, 2025-12-05,
  pyolfsysm's `load_apl_unit_distances`); each claw's and each bouton's APL synapses are shared among the units by
  where they lie (pyolfsysm's `connectome_APL_weights(apl_units=True)`); each unit has its own potential (olfsysm's
  `n_apl_units`, `apl_unit_coupling`; olfsysm.cpp `sim_KC_layer`);
- the coupling: pyolfsysm's `apl_unit_coupling` (conductance between neighbouring units of the arbor's minimum spanning
  tree at the median nearest-unit path distance, over each unit's leak); five values, COUPLINGS: 0, 0.3, 1, 3 and the
  largest the time step allows (`max_coupling`);
- the base: the unrefitted family with its single APL, on the same wiring;
- the hemibrain wiring ('real'): a claw and the bouton it wraps lie in one place, so they share units;
- the re-drawn wirings (the control): P3, P4, M2, M3; a claw keeps its place, its claw index and its APL synapses (and
  so its unit shares) and takes another bouton (pyolfsysm's `shuffle_wPNKC` moves only which column holds each claw's
  1), so the units no longer tie a claw to its own bouton;
- units permuted (a second control): on the hemibrain wiring, the claws' unit shares permuted among claws of one KC
  type, and the boutons' among boutons, two draws (PERM_SEEDS), at the couplings 0 and 1 (`permuted_unit_tables`);
- a read, a value and a change: as in E161: one coupling on one wiring over megamat's five stages and the held-out
  somata; a change is against the base on the same wiring and flies;
- the order's part: the change on the hemibrain wiring minus the mean change on the four re-drawn wirings.

Parts (CLI `--part`):
- lock: the definitions above, written and committed before any coupling is read (`write_lock`);
- check: part I's builder check (`builder_check`: the planner's questions (a) to (e), answered from the code, with the
  numbers they rest on);
- identity: part I's identity (`part_identity`): the family through this experiment's path without units returns its
  saved megamat (E134's megamat_held) and APL16 (E83's saved fits) runs with 0 differing counts; the units builder with
  every synapse shared equally by the units returns the same; at the largest coupling the units come near the single
  APL (megamat's stage error within the bar, a check and not an identity);
- read: part U (the five couplings on the hemibrain wiring and the four re-drawn ones, 25 reads per panel) and part P
  (the permuted units, 4 reads per panel), lanes and claims as E136's;
- score: part S, the megamat stage error with every stage and view, the held-out somata, the co-response and the zones
  as E160 gives them, the bands and the APL-effect statistics; beside, how much of the model's APL map is one pattern
  shared by all odors (E79's `svd_shared` on the units' potentials).

Outputs: results/E162_local_apl/ in the shared directory (lock.json, builder_check.json, identity.json,
reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/, unit_potentials/, score_*.csv, classes.json);
runs in outputs/E162_local_apl/read/ and the archive's data/model_outputs/E162_local_apl/read/ (E134's step-3 layout).

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E162_local_apl --part lock      # then commit experiments/E162_lock.json
    OMP_NUM_THREADS=17 OMP_THREAD_LIMIT=17 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E162_local_apl --part identity
    OMP_NUM_THREADS=17 OMP_THREAD_LIMIT=17 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E162_local_apl --part read --set U --lane <host>[-<n>] [--reverse]
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E162_local_apl'
SCRIPT = 'experiments/E162_local_apl.py'
LOCK_COPY = H.HERE / 'experiments' / 'E162_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 11:37'
# the five couplings (names; 'max' is `max_coupling()`)
COUPLINGS: Tuple[str, ...] = ('0', '0.3', '1', '3', 'max')
# part U's wirings: the hemibrain wiring and the four re-drawn ones (E136's T)
U_WIRINGS: Tuple[str, ...] = ('real', 'P3', 'P4', 'M2', 'M3')
# part P: two draws of the permuted unit tables, at two couplings, on the hemibrain wiring
PERM_SEEDS: Tuple[int, ...] = (1, 2)
PERM_COUPLINGS: Tuple[str, ...] = ('0', '1')
# the unit tables: the hemibrain's, or permuted with a seed of PERM_SEEDS ('perm<seed>')
TABLES: Tuple[str, ...] = ('hemibrain',) + tuple(f'perm{s}' for s in PERM_SEEDS)


@dataclass(frozen=True)
class UnitTables:
    """The fraction of each claw's and each bouton's APL synapses in each APL unit (rows sum to 1, or 0 for one without
    synapses), as olfsysm takes them: wAPLKC and wKCAPL (claws x units, the wiring's claw order), wAPLPN and wPNAPL
    (boutons x units, the wiring's bouton order), and `name` ('hemibrain', 'perm<seed>', 'equal<n>')."""
    name: str
    wAPLKC: pd.DataFrame
    wKCAPL: pd.DataFrame
    wAPLPN: pd.DataFrame
    wPNAPL: pd.DataFrame


def out_dir() -> Path:
    """<shared>/results/E162_local_apl/ (created)."""
    raise NotImplementedError


def local_dir(part: str = '') -> Path:
    """outputs/E162_local_apl/[<part>/] (created)."""
    raise NotImplementedError


def read_dirs() -> List[Path]:
    """Where the reads' runs are: outputs/.../read/, then the archive's read/."""
    raise NotImplementedError


def max_coupling() -> float:
    """The largest `apl_unit_coupling` the time step allows: pyolfsysm's `max_apl_unit_coupling` (olfsysm's condition
    time_dt / apl_taum * (1 + the largest total coupling of a unit) <= 1, olfsysm.cpp `check_apl_units`), at the family's
    time step and APL time constant, checked to pass olfsysm's own test."""
    raise NotImplementedError


def coupling_value(name: str) -> float:
    """A coupling's value from its name in COUPLINGS ('max' is `max_coupling()`)."""
    raise NotImplementedError


def hemibrain_unit_tables(W: pd.DataFrame) -> UnitTables:
    """The units' shares of each claw's and each bouton's APL synapses for a claw x bouton wiring `W` (the family's, or a
    re-drawn one: same index and columns), from pyolfsysm's `connectome_APL_weights(apl_units=True)` on Pratyush's
    hemibrain tables of 2025-12-05, aligned to W's claws and boutons as `fit_mb_model` aligns them."""
    raise NotImplementedError


def permuted_unit_tables(tables: UnitTables, kc_type: pd.Series, seed: int) -> UnitTables:
    """Part P's tables: the claws' unit shares (wAPLKC and wKCAPL rows together) permuted among claws of one KC type,
    and the boutons' (wAPLPN and wPNAPL rows together) among boutons, by `seed`; only rows with synapses on both sides
    move among themselves, so every claw's and every bouton's summed weight is kept."""
    raise NotImplementedError


def equal_share_tables(tables: UnitTables, n_units: int = 2) -> UnitTables:
    """The single APL as units: `n_units` units, each holding an equal share of every claw's and bouton's synapses.
    olfsysm needs more than one unit and gives each unit 1/n of the leak, so one unit holding every synapse would be n
    times the single APL; n units with equal shares each have the single APL's potential. n = 2 keeps the arithmetic
    exact (halves), so the runs equal the family's."""
    raise NotImplementedError


def summed_weights(weights: pd.Series, fractions: pd.DataFrame) -> pd.Series:
    """Each claw's (or bouton's) weight summed over the units, weight times its shares (the test's invariant)."""
    raise NotImplementedError


def build_units_simulator(label: str, orn: Optional[pd.DataFrame] = None, breadth: Optional[pd.Series] = None,
                          params: Optional[Dict[str, float]] = None, extra_kws: Optional[dict] = None,
                          coupling: float = 0.0, tables: str = 'hemibrain') -> Tuple:
    """The family on one wiring (E83's `build_simulator`) with APL split into units: built through `fit_mb_model`'s own
    units path (`apl_unit_coupling`, the connectome's APL weights for the wiring's claws and boutons, which computes the
    unit shares), then the family's APL weights set in place on the simulator (the breadth-weighted APL->KC weights and
    the normalized KC->APL, APL->bouton and bouton->APL weights, as E83's `WiringModel.set_profile` sets a profile) and,
    for other tables than the hemibrain's, olfsysm's unit shares set on its variables. Returns (simulate, info) as E83's
    `build_simulator`, info with 'units' (coupling, tables, number of units)."""
    raise NotImplementedError


def unit_potentials(mp, rv, W: pd.DataFrame, order: np.ndarray, odors: Sequence[str]) -> Dict[str, np.ndarray]:
    """Each odor's units' potentials (units x steps) of the last simulation, integrated again from olfsysm's saved
    bouton rates by sim_KC_layer's steps (olfsysm records them only when told before its variables are built), checked
    against olfsysm's saved APL activity (the mean over units) to a relative 1e-9."""
    raise NotImplementedError


def units_claw_reader(built) -> object:
    """The claw reader of a units run (atlas's `run_stages` `claw_reader`): each claw's net drive with its own APL
    inhibition, the claw's scaled weight times its shares of the units' potentials at the step before (`unit_potentials`),
    clipped at 0."""
    raise NotImplementedError


def unit_arm(coupling: str, tables: str = 'hemibrain'):
    """The E136 `Arm` of a coupling and tables: the unrefitted family (no searched coordinate) with model kwargs
    apl_unit_coupling and the tables' name (`build_units_simulator`)."""
    raise NotImplementedError


def write_lock() -> dict:
    """The definitions (the module docstring's), the couplings' values, the wirings, the tables' seeds, the reads, the
    classes and the planner's provenance, written to results/E162_local_apl/lock.json and experiments/E162_lock.json
    before any coupling is read. RuntimeError if a read exists."""
    raise NotImplementedError


def require_lock() -> dict:
    """The committed lock; RuntimeError if absent or changed."""
    raise NotImplementedError


def builder_check() -> dict:
    """Part I's builder check: the planner's questions (a) to (e) answered from the code, with file and line evidence
    and the numbers (the number of units, the largest coupling, the unit shares' sums), written to builder_check.json."""
    raise NotImplementedError


def part_identity(wirings: Sequence[str] = ('real',)) -> dict:
    """Part I's identity: the family through this path without units returns its saved megamat and APL16 runs with 0
    differing counts; the units builder with equal shares (`equal_share_tables`) returns the same; written to
    identity.json with the timings."""
    raise NotImplementedError


def planned_reads(part: str = 'U') -> List[Tuple[str, str, str, str]]:
    """(coupling, tables, panel, wiring) of part U (25 per panel) or part P (4 per panel), in a forward lane's order."""
    raise NotImplementedError


def read(coupling: str, tables: str, panel: str, wiring: str, lane: str, reclaim: bool = False,
         done: Optional[set] = None) -> Optional[dict]:
    """One read (E136's `read_at` of `unit_arm(coupling, tables)` on the wiring and panel), claimed under out_dir(),
    the units' potentials saved beside the run."""
    raise NotImplementedError


def part_read(lane: str, part: str = 'U', reverse: bool = False, reclaim: bool = False) -> None:
    """A lane of reads of part U or P, skipping what is done or claimed elsewhere."""
    raise NotImplementedError


def apl_map_shared(potentials: pd.DataFrame) -> dict:
    """How much of a model's APL map is one pattern shared by all odors (part S, beside): E79's `svd_shared` on the
    odor x unit window-mean potentials, means kept and removed."""
    raise NotImplementedError


def part_score() -> dict:
    """Part S: the classes as scored in E139 over the five wirings, "nothing" / "does something" / "the order's", the
    co-response and zones once E160's lock and part Z exist, the bands, the APL-effect statistics, the APL maps."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'check', 'identity', 'read', 'score'))
    ap.add_argument('--set', default='U', choices=('U', 'P'))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()

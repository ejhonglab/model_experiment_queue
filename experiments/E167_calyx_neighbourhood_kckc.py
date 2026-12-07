#!/usr/bin/env python3
"""E167, the inhibition among KCs by calyx neighbourhood, and the features of the hemibrain's matrix moved into the male
CNS's two calyces (experiment_priorities.md, E167; proposed by viki 2026-12-03 12:05, approved by Tom 2026-12-07 07:11,
moved by hal 2026-12-07 09:36; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 09:25, whose
rulings on the ten open points are notes/E167_rulings.md). No fit, no search: reads at fixed scales with both response
rates held again, at doses within 5.83 times each calyx's own scale.

The question: the family's inhibition among KCs is the hemibrain's counted matrix of contacts between claws; the fitted
model needs it as that matrix (E141, E144). Does what it needs follow place among the KCs' claws (a matrix by claw
distance alone, or the counted matrix with its senders permuted within a calyx zone cell and KC type), and does a
feature of the hemibrain's matrix (its density, or its shares by pair of KC types) carry a hold into a male calyx?

Definitions (the entry's and the rulings'; fixed in experiments/E167_lock.json before any read):
- a KC's distance to another: the smallest distance between their claws' places, a claw's place E160's (the centroid
  of its PN->KC synapses, `E160_calyx_zones.kc_places`), in um (ruling 3);
- the counted matrix: the calyx's own KC x KC matrix (post x pre, mean row sum 1): the hemibrain's from olfsysm among
  the family's KCs ('first' claws), each male calyx's E130's;
- DA, the matrix by claw distance alone (ruling 3): each receiving KC keeps its number of partners and its row's
  weights; its partners are drawn with the counted matrix's rate of contact at their distance, no KC type used
  (`distance_matrix`; the rule's details, fixed after step 0's tables, in DA_RULE);
- ZP, the counted matrix with its senders permuted within zone cell x KC type (ruling 4): the cell is E160's radial
  third crossed with its sector (12 cells); one permutation of the sending KCs within each (cell, type), the receivers'
  rows kept (`zone_permutation`);
- KD, a male calyx given the hemibrain's density (ruling 5, `density_matrix`): each KC takes the hemibrain's number of
  KC-KC inputs at its rank within type (E133's `rank_match`); added partners drawn by the calyx's own rate of contact by
  distance within the pair of KC types; then renormalized to the calyx's own shares by pair of KC types and its own
  summed weight;
- KS, a male calyx given the hemibrain's shares by pair of KC types: E133's arm K (`E133_builders.kckc_blocks`, donor
  the hemibrain with 'argmax' claws, E133's donor);
- the hemibrain's reads (step 1): DA and ZP at the base point of E141 (pn_inhadd 1000 with pn_inhsc by E77's rule,
  APL->bouton x0.155) at x1, x1.8 and x5.83 of each wiring's own KC-KC scale with draw (seed) 0, and a second draw
  (seed 1) at x1.8 and x5.83, on the wirings T (P3, P4, M2, M3), each read as E141's forms are read (E136's `read_at`
  with the form as an arm of its own, `_wKCKC` in its kwargs); the counted matrix's reads are saved (E139's B at x1,
  E141's D1.8 and D5.8), and so is E141's shuffle within type pairs (S, x3.24), beside;
- the male calyces' reads (step 2): KD and KS on L and R at E144's settings D1.8 and D5.8 (x1.8 and x5.83 of the
  calyx's fitted scale, from setting B) on the real wiring and P1 to P3, each read as E144's reads are (E144's
  `hold_point` and `build` with the calyx's matrix replaced); the calyx's own matrix's reads are E144's;
- a read is one form at one dose on one wiring over the four inputs (megamat, validation2, the mixtures, APL16; ruling
  1): four points, each claimed and saved on its own; 40 reads on the hemibrain and 32 on the male calyces (READS).

Parts (CLI `--part`):
- step0 (no simulation): `--which counted` the counted matrices' tables (weight by distance and by zone, contact rates,
  density and shares by pair of KC types, the weight's relation to distance within rows), then `--which built` E144's
  step-0 statistics of every matrix steps 1 and 2 would build (ruling 6) and the builders' records;
- lock: experiments/E167_lock.json and results/E167_calyx_neighbourhood_kckc/lock.json, byte-identical (the rulings,
  the arms, doses, wirings, base points, classes, the read list, DA_RULE, the built matrices' sha256 and the committed
  prediction of ruling 10); commit it before any read;
- identity (a simulation, on a lane): the counted hemibrain matrix through this module's read path at x1.8 on one T
  wiring and panel against E141's saved D1.8 read (0 differing spike counts and responses);
- read: `--step 1|2 --lane <host>[-<n>] [--reverse]` (or `--read <variant>:<wiring>`); refused before the committed
  lock and a passing identity;
- score (no simulation): not written yet (`part_score`);
- variants: variants.csv for the model-output archive's params.csv.

Outputs: <shared>/results/E167_calyx_neighbourhood_kckc/ (step0_*.csv, step0.json, step0_table.md, lock.json,
identity.json, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json, claims/); the reads' runs in
outputs/E167_calyx_neighbourhood_kckc/read/ and data/model_outputs/E167_calyx_neighbourhood_kckc/read/ (E134's step-3
layout); the built matrices in outputs/E167_calyx_neighbourhood_kckc/matrices/.

Holds (CLAUDE.md, the entry): Pratyush's hemibrain and male CNS only (olfsysm's tables, his KCclaw-to-KCclaw table
through E130's matrices, his PN->KC synapses through E97 and E160); no olfsysm change; nothing fitted or searched; no
dose beyond x5.83 of a calyx's own scale; nothing chosen from E138's readings of validation2. Nothing is published.

Concentrations: megamat is at 10^-3 on both sides; every APL16 number involves paa, euc and -aPine, whose model input is
the ORN data within 1 log10 unit of the flies' concentrations.

Usage (from the repository root, with -m, so that a worktree's own experiments/ package is the one imported):
    ./venv/bin/python -u -m experiments.E167_calyx_neighbourhood_kckc --part step0 --which counted
    ./venv/bin/python -u -m experiments.E167_calyx_neighbourhood_kckc --part step0 --which built
    ./venv/bin/python -u -m experiments.E167_calyx_neighbourhood_kckc --part lock    # then commit E167_lock.json
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E167_calyx_neighbourhood_kckc --part identity --lane <host>[-<n>]
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E167_calyx_neighbourhood_kckc --part read --step 1 2 --lane <host>[-<n>] [--reverse]
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E167_calyx_neighbourhood_kckc'
SCRIPT = 'experiments/E167_calyx_neighbourhood_kckc.py'
LOCK_COPY = H.HERE / 'experiments' / 'E167_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-07 09:25'
RULINGS_NOTE = 'notes/E167_rulings.md'

# E141's rounded factors (E139's K and B) and the base point's rung
RISE = 3.24
APLPN = 0.155
RUNG = 1000.0
# the doses: name -> factor on each calyx's (or wiring's) own KC-KC scale
DOSES: Dict[str, float] = {'D1': 1.0, 'D1.8': RISE ** 0.5, 'D5.8': RISE ** 1.5}
PANELS: Tuple[str, ...] = ('megamat', 'validation2', 'mixtures', 'apl16')
HEMI_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
MALE: Dict[str, str] = {'L': 'malecns-left', 'R': 'malecns-right'}
MALE_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'P3')
# each calyx's name in E160's zone tables
ZONE_CALYX: Dict[str, str] = {'H': 'hemibrain', 'L': 'malecns_left', 'R': 'malecns_right'}
# the zone cell (ruling 4): E160's radial third x its sector
CELL_COLUMNS: Tuple[str, str] = ('zone_radial', 'zone_sector')


@dataclass(frozen=True)
class Arm:
    """One form at one dose on a calyx (a variant).

    Attributes:
        name: the variant's name: '<form><seed>-<dose>' on the hemibrain (e.g. 'DA0-D5.8'), '<calyx>-<form>-<dose>' on a
            male calyx (e.g. 'L-KD-D1.8'); no '_' (it separates a tag's parts).
        calyx: 'H', 'L' or 'R'.
        form: 'DA', 'ZP' (hemibrain), 'KD' or 'KS' (male).
        seed: the builder's draw (0 or 1; KS has no draw and is 0).
        dose: a key of DOSES.
        step: '1' (hemibrain) or '2' (male).
    """
    name: str
    calyx: str
    form: str
    seed: int
    dose: str
    step: str


@dataclass(frozen=True)
class Point:
    """An arm read on one wiring and one panel's input."""
    arm: str
    panel: str
    wiring: str


def hemibrain_arms() -> List[Arm]:
    """Step 1's ten arms (ruling 1): DA and ZP with seed 0 at D1, D1.8 and D5.8, and with seed 1 at D1.8 and D5.8."""
    raise NotImplementedError


def male_arms() -> List[Arm]:
    """Step 2's eight arms (ruling 1): KD and KS on L and R at D1.8 and D5.8 (ruling 2)."""
    raise NotImplementedError


def planned_reads(steps: Sequence[str] = ('1', '2')) -> List[Tuple[str, str]]:
    """The reads (arm, wiring) of the numbered steps in a forward lane's order: 40 on the hemibrain, 32 on the male
    calyces."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the inputs of the builders (no simulation)

def claw_places(calyx: str) -> pd.DataFrame:
    """A calyx's claws' places (E160's `kc_places` on its PN->KC synapses: kc_id, claw_id, x, y, z, n_synapses; 8 nm
    voxels)."""
    raise NotImplementedError


def kc_distances(kc_ids: Sequence[int], claws: pd.DataFrame) -> np.ndarray:
    """The KCs' distances (n x n, um): the smallest distance between their claws' places (ruling 3); inf for a KC
    without a placed claw, 0 on the diagonal."""
    raise NotImplementedError


def counted_matrix(calyx: str) -> Tuple[pd.DataFrame, pd.Series]:
    """A calyx's counted KC x KC matrix among the model's KCs (post x pre, mean row sum 1) and the KCs' types: the
    hemibrain's from olfsysm among the family's KCs ('first' claws, E122's), a male calyx's E130's."""
    raise NotImplementedError


def zone_cells(calyx: str, kc_ids: Sequence[int]) -> pd.Series:
    """Each KC's zone cell (ruling 4): '<radial third>/<sector>' from E160's zones_<calyx>.parquet."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the builders

def distance_matrix(M: pd.DataFrame, D: np.ndarray, seed: int) -> pd.DataFrame:
    """DA (ruling 3, DA_RULE): each receiving KC keeps its number of partners and its row's weights; its partners are
    drawn with the counted matrix's rate of contact at their distance, no KC type used."""
    raise NotImplementedError


def zone_permutation(M: pd.DataFrame, cells: pd.Series, types: pd.Series, seed: int) -> pd.DataFrame:
    """ZP (ruling 4): one permutation of the sending KCs within each (zone cell, KC type), the receivers' rows kept."""
    raise NotImplementedError


def density_matrix(M: pd.DataFrame, types: pd.Series, D: np.ndarray, donor: pd.DataFrame, donor_types: pd.Series,
                   seed: int) -> pd.DataFrame:
    """KD (ruling 5): each KC takes the donor's number of KC-KC inputs at its rank within type; added partners drawn by
    the host's own rate of contact by distance within the pair of KC types; renormalized to the host's shares by pair
    of KC types and its summed weight. With the donor the host, the host's matrix bit for bit."""
    raise NotImplementedError


def type_share_matrix(M: pd.DataFrame, types: pd.Series, donor: pd.DataFrame, donor_types: pd.Series) -> pd.DataFrame:
    """KS: E133's arm K (`E133_builders.kckc_blocks`) with the donor's shares by pair of KC types. With the donor the
    host, the host's matrix bit for bit."""
    raise NotImplementedError


def arm_matrix(arm: str) -> pd.DataFrame:
    """The built matrix of an arm (cached; its sha256 must be the lock's)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# step 0, the lock, the reads, the score

def part_step0(which: str = 'counted') -> dict:
    """Step 0 (no simulation): 'counted', the counted matrices' tables; 'built', E144's step-0 statistics of every
    matrix steps 1 and 2 would build (ruling 6)."""
    raise NotImplementedError


def write_lock() -> dict:
    """The lock, written to experiments/E167_lock.json and results/.../lock.json with the same bytes."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (its sha256 in 'sha256'); PermissionError otherwise."""
    raise NotImplementedError


def read_point(pt: Point, lane: str, reclaim: bool = False, done: Optional[set] = None) -> Optional[dict]:
    """One point of a read: a hemibrain arm on E141's read path (E136's `read_at`), a male arm on E144's (`hold_point`,
    `build`) with the calyx's matrix replaced."""
    raise NotImplementedError


def part_identity(lane: str, wiring: str = 'P3', panel: str = 'megamat', reclaim: bool = False) -> dict:
    """The counted hemibrain matrix through this module's read path at x1.8 against E141's saved D1.8 read."""
    raise NotImplementedError


def part_read(lane: str, steps: Sequence[str] = ('1', '2'), reverse: bool = False, reclaim: bool = False,
              reads: Optional[Sequence[str]] = None) -> None:
    """A lane of reads."""
    raise NotImplementedError


def part_score() -> dict:
    """The score: E141's on the hemibrain (each form against the family and the counted matrix at the same dose, on T
    against the held-out half), E144's on the male calyces (each feature against the calyx's own matrix at the same
    dose), with rulings 7 and 8's near-ties, "not told apart" and "carries a hold", and E143's resamples beside."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('step0', 'lock', 'identity', 'read', 'score', 'variants'))
    ap.add_argument('--which', default='counted', choices=('counted', 'built'))
    ap.add_argument('--step', nargs='+', default=['1', '2'], choices=('1', '2'))
    ap.add_argument('--lane', default='1')
    ap.add_argument('--reverse', action='store_true')
    ap.add_argument('--reclaim', action='store_true')
    a = ap.parse_args(argv)
    raise NotImplementedError(a.part)


if __name__ == '__main__':
    main()

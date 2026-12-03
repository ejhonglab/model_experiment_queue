#!/usr/bin/env python3
"""E160's part Z, the calyx's zones (experiment_priorities.md, E160, design item 5; planned by a Fable subagent,
claude-fable-5-2, spawned from viki 2026-12-03 11:37; atlas's part, claimed 2026-12-03 12:03; code by atlas's session,
claude-opus-5-5). Stub: the interface for disco's lock and score; every body raises NotImplementedError until the lock
fixes the zone definitions.

What it reads: Pratyush's connectome tables only (the hemibrain's of 2025-12-05 in olfsysm's
pyolfsysm/data/from_pratyush/2025-12-05/, and the male CNS's of 2026-10-25 in the shared directory's
data/Male-CNS_Tom/, both calyces). No model is read until the co-responders by zone, which take part W's tables.

The zones (the entry's Definitions, fixed by disco's lock): a frame of each calyx's own, the principal axes of its
PN->KC synapses; the core, middle and shell thirds of a radial index; the halves along each axis; four sectors about the
long axis; in the male CNS the tables' own calyx modules as well. A claw's place is the centroid of its synapses, a
KC's the centroid of its PN->KC synapses in the calyx, a bouton's the centroid of its presynapses (atlas's proposal of
2026-12-03 12:02, in the lock). The male CNS's module (viki's planner's ruling of 2026-12-03 13:28,
notes/E160_rulings_edits.md): `zone_module` is the r0.1_s0 module with the largest sum of n_synapses over the KC's
claws (ties: its largest claw's module, then the lower label), with that share saved; k0.1_s0 and r0.1_s1 to s4 go
beside in columns named `module_*`, never `zone_*` (disco's `kc_classes` takes every `zone_` column as a zone family);
no ROI rule on the male CNS.

The tables (part Z):
- how much of a bouton's position its glomerulus gives: per axis of the frame, the share of the variance of the
  boutons' positions that the glomerulus label explains (one-way, the between-glomeruli sum of squares over the
  total), against the labels permuted among boutons (`glomerulus_position_share`);
- how near a KC's claws lie to one another: the mean distance of a KC's claws from its own centroid, against claws
  permuted among KCs (`claw_spread`);
- the KC types by zone (`types_by_zone`);
- with part W's tables, the model's co-responders by zone (`coresponders_by_zone`): a zone's share of the
  co-responses, and the share of the variance of a KC's number of odors it explains against 200 permutations, the
  class "carries" / "a handle" / "none" (the entry's).

Outputs (results/E160_coresponders/, disco's folder, written by `score_part_z`): zones_<calyx>.parquet (one row per KC:
kc_id, the body ID of its calyx's table, and its zone labels; disco's form of 2026-12-03 12:06, for parts W and O),
part_z_frames.json, part_z_positions.csv, part_z_claw_spread.csv, part_z_types_by_zone.csv, part_z_coresponders.csv,
provenance_part_z.json; every table has a `key` column of plain ASCII row names.

Usage (from the repository root, with -m; waits for disco's lock):
    ./venv/bin/python -u -m experiments.E160_calyx_zones --part z
"""
from __future__ import annotations

import argparse
from collections import namedtuple
from pathlib import Path
from typing import Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

EXPERIMENT = 'E160_coresponders'
PART = 'part_z'
CALYCES: Tuple[str, ...] = ('hemibrain', 'malecns_left', 'malecns_right')
N_PERMUTATIONS = 200
PERMUTATION_SEED = 0
RADIAL_THIRDS: Tuple[str, ...] = ('core', 'middle', 'shell')
N_SECTORS = 4
DIRS: Dict[str, Path] = {}       # 'results', 'hemibrain', 'malecns' in tests

Frame = namedtuple('Frame', 'calyx centre axes scales')
"""A calyx's own frame: `centre` (3,), `axes` (3 x 3, rows the principal axes of its PN->KC synapses, the long axis
first), `scales` (3,, the SD along each axis, for the radial index)."""


def synapses(calyx: str) -> pd.DataFrame:
    """A calyx's PN->KC synapses (Pratyush's PN-to-KCclaw tables): one row per synapse with x, y, z (post side), the
    KC (bodyId_post), its claw (anatomical_claw_corrected), its type, and the PN with its glomerulus."""
    raise NotImplementedError


def calyx_frame(syn: pd.DataFrame, calyx: str) -> Frame:
    """The principal axes of a calyx's PN->KC synapse positions (`Frame`)."""
    raise NotImplementedError


def frame_coordinates(points: np.ndarray, frame: Frame) -> np.ndarray:
    """Points (n x 3) in the frame's coordinates, each axis in units of its SD."""
    raise NotImplementedError


def zones(points: np.ndarray, frame: Frame, cuts: Optional[Mapping[str, Sequence[float]]] = None) -> pd.DataFrame:
    """Each point's zones: its radial third (core, middle, shell, cut at `cuts['radial']`, default the points' own
    terciles), its half along each axis, and its sector about the long axis (four)."""
    raise NotImplementedError


def kc_places(syn: pd.DataFrame) -> pd.DataFrame:
    """Each KC's place (the centroid of its PN->KC synapses) and each claw's (the centroid of the claw's synapses)."""
    raise NotImplementedError


def bouton_places(calyx: str) -> pd.DataFrame:
    """Each bouton's place (the centroid of its presynapses) and its glomerulus."""
    raise NotImplementedError


def glomerulus_position_share(boutons: pd.DataFrame, frame: Frame, n: int = N_PERMUTATIONS,
                              seed: int = PERMUTATION_SEED) -> pd.DataFrame:
    """Per axis, the share of the variance of the boutons' positions the glomerulus label explains, with the same
    under the labels permuted among boutons (mean and 95th percentile)."""
    raise NotImplementedError


def claw_spread(claws: pd.DataFrame, n: int = N_PERMUTATIONS, seed: int = PERMUTATION_SEED) -> pd.DataFrame:
    """The mean distance of a KC's claws from its centroid, against claws permuted among KCs (each KC keeping its
    number of claws)."""
    raise NotImplementedError


def write_kc_zones(calyx: str, kc_zones: pd.DataFrame) -> Path:
    """zones_<calyx>.parquet in the results folder: one row per KC, kc_id and its zone labels."""
    raise NotImplementedError


MODULE_OF_RECORD = 'r0.1_s0'
MODULES_BESIDE: Tuple[str, ...] = ('k0.1_s0', 'r0.1_s1', 'r0.1_s2', 'r0.1_s3', 'r0.1_s4')


def kc_modules(calyx: str) -> pd.DataFrame:
    """The male CNS's modules per KC: `zone_module` (MODULE_OF_RECORD by the largest sum of n_synapses over the KC's
    claws; ties its largest claw's module, then the lower label) with its share `zone_module_share`, and `module_<name>`
    for each of MODULES_BESIDE by the same rule."""
    raise NotImplementedError


def types_by_zone(kcs: pd.DataFrame) -> pd.DataFrame:
    """The KC types' counts and shares in each zone."""
    raise NotImplementedError


def coresponders_by_zone(kc_zones: pd.DataFrame, w_tables: Mapping[str, pd.DataFrame], n: int = N_PERMUTATIONS,
                         seed: int = PERMUTATION_SEED) -> pd.DataFrame:
    """With part W's tables: each zone's share of the model's co-responses, and the share of the variance of a KC's
    number of odors the zone explains against `n` permutations, per wiring; the class (the entry's "carries", "a
    handle", "none")."""
    raise NotImplementedError


def score_part_z(lock: Mapping) -> dict:
    """Part Z from disco's lock (its zone definitions): the tables above on the three calyces, written to the outputs
    (the module docstring)."""
    raise NotImplementedError("part Z waits for disco's lock (its zone definitions)")


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('z',))
    ap.parse_args(argv)
    raise SystemExit("part Z waits for disco's lock")


if __name__ == '__main__':
    main()

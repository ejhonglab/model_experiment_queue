#!/usr/bin/env python3
"""E190, the per-glomerulus gains to and from APL fitted at every site, alone and jointly (experiment_priorities.md
E190; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-17 09:13; moved in by hal 2026-12-17
09:33 as first, on Tom's ruling of 2026-12-14 11:20 and his word of 11:50, restated 2026-12-17 09:12; the planner's
full text in the shared directory's notes/E190_entry_planner.md). A fit; no input factor; no olfsysm change. Only
Pratyush's hemibrain in the model.

STUB (interface first): the signatures and docstrings of the read path, the lock, part I, step 0, the maps, the lanes,
the fits (`--part advance`) and the score. Bodies raise NotImplementedError until they are written.

Piece 1 (the maps): the read list and lanes for the five sites, the bases (the family F, K0, the fitted model A1) and
the two local contexts (L0, G); part I's four identities; step 1's maps at the four sites never fitted (288 reads) and
the counted weights evened and sharpened (16); step 2's probes in L0 and G as each site's map comes in.
Piece 2 (the fits): the joint map with every view's entries; the step solver (the ridge's and the free candidate, each
at 0.5, 1 and 2 times its log-gains on S) with the secant update; `--part advance` (no simulation: accepts or ends each
cell's step and lists the next reads); the wall; the controls (odor folds, five label draws, fits to odor-permuted
flies, the guard on eight wirings); the contexts and the confirmation; the score.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part lock      # from a clean worktree
    ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part step0     # no simulation
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 coordination/mem_guarded.sh 8 \\
        ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part identity
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E190_glomerulus_apl_site_fits --part read --lane <host>-<n> [--reverse] [--max-rss-gb 16]
    ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part advance   # no simulation
    ./venv/bin/python -u -m experiments.E190_glomerulus_apl_site_fits --part score
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E190_glomerulus_apl_site_fits'
SCRIPT = 'experiments/E190_glomerulus_apl_site_fits.py'
LOCK_COPY = H.HERE / 'experiments' / 'E190_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-17 09:13'
CANONICAL_NAME = 'the per-glomerulus gains to and from APL fitted at every site, alone and jointly'
PANEL = 'megamat'
READ_CAP = 2400

# the five sites (E183's SITES keys), the four mapped here in the entry's order, APL->bouton's map E184's
SITES: Tuple[str, ...] = ('aplbouton', 'boutonapl', 'aplkc', 'aplclaw', 'kcapl')
MAP_SITES: Tuple[str, ...] = ('boutonapl', 'kcapl', 'aplkc', 'aplclaw')
# the seven cells: the five sites alone, the joint cell (180 gains) and the counted-profile cell (15 scalars)
CELLS: Tuple[str, ...] = SITES + ('joint', 'counted')
# the contexts a read is made in: the family under one APL, its local APLs, K0, the fitted model
CONTEXTS: Tuple[str, ...] = ('F', 'L0', 'G', 'K0', 'A1')

DIRS: Dict[str, Path] = {}       # 'results', 'local' in tests


def out_dir() -> Path:
    """<shared>/results/E190_glomerulus_apl_site_fits/ (created)."""
    raise NotImplementedError


def read_dirs() -> List[Path]:
    """outputs/E190_glomerulus_apl_site_fits/read/ and the archive's data/model_outputs/E190.../read/."""
    raise NotImplementedError


def fresh(*dirs: Path) -> None:
    """E188's (E187's) `fresh`: each folder opened again so that the NFS client revalidates it."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# names, profiles and the read list

def read_tag(context: str, label: str, panel: str, wiring: str) -> str:
    """'<context>-<label>_<panel>_<wiring>' (ASCII, E183's form)."""
    raise NotImplementedError


def free_glomeruli() -> List[str]:
    """E184's 36 free glomeruli (its lock's list)."""
    raise NotImplementedError


def write_profile(name: str, site: str, scores: Mapping[str, float]) -> Tuple[Path, str]:
    """profiles/<name>.csv in E183's format (glomerulus, score, site); never rewritten with other scores."""
    raise NotImplementedError


def read_list() -> pd.DataFrame:
    """read_list.csv: every listed read with its step, cell, context, profiles (site -> file and sha256), panel,
    wiring and half."""
    raise NotImplementedError


def append_reads(rows: Sequence[dict]) -> pd.DataFrame:
    """Adds rows to read_list.csv in order; refuses a read beyond READ_CAP."""
    raise NotImplementedError


def map_rows(site: str) -> List[dict]:
    """Step 1's map at a site: each free glomerulus at x2 on the hemibrain wiring and M1 (72 reads)."""
    raise NotImplementedError


def counted_rows() -> List[dict]:
    """Step 1's counted weights evened and sharpened at bouton->APL and APL->claw on T (16 reads)."""
    raise NotImplementedError


def probe_rows(site: str) -> List[dict]:
    """Step 2's probes at a site: its eight largest map columns at x2 in L0 and G on the hemibrain wiring and M1."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# a read

def point_weights(context: str, wiring: str, profiles: Mapping[str, pd.Series]):
    """The four unscaled APL weights of raw log-gains by site (E183's `arm_weights` on `base_weights`)."""
    raise NotImplementedError


def hold_and_run(context: str, wiring: str, panel: str, weights: Mapping[str, pd.Series], W: pd.DataFrame,
                 label: str) -> dict:
    """E183's / E184's hold and run for F, K0 and A1; E187's for L0 and G."""
    raise NotImplementedError


def run_read(row: Mapping) -> dict:
    """One listed read without claiming or saving."""
    raise NotImplementedError


def part_read(lane: str, steps: Optional[Sequence[str]] = None, reverse: bool = False,
              max_rss_gb: Optional[float] = 16.0) -> int:
    """A lane of the read list by claims; exit 75 above the memory cap."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the lock, part I and step 0

def lock_contents() -> dict:
    """The definitions the lock fixes."""
    raise NotImplementedError


def write_lock() -> dict:
    """experiments/E190_lock.json and results/.../lock.json, byte-identical; amendments keep every earlier entry."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock with its sha256."""
    raise NotImplementedError


def part_identity(which: Sequence[str] = ('zero', 'sparse', 'L0', 'G')) -> dict:
    """Part I's four identities on P3, keyed by the lock's sha256."""
    raise NotImplementedError


def part_step0() -> dict:
    """Step 0 (no simulation)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# piece 2: the maps, the steps, the advance and the score

def site_map(site: str):
    """A site's linear map (E184's `LinearMap`) from its reads."""
    raise NotImplementedError


def part_advance() -> dict:
    """Accepts or ends each cell's step and lists the next reads (no simulation)."""
    raise NotImplementedError


def part_score() -> dict:
    """The classes, the gates' listings and the outcome."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'step0', 'identity', 'list', 'read', 'advance', 'score'))
    ap.parse_args(argv)
    raise NotImplementedError('E190 is a stub')


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""E159, the older megamat soma recordings read held out: the saved settings and the calyx grid's cells at their somata
(experiment_priorities.md, E159; planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 10:17;
approved on Tom's word of 2026-12-03 about 10:14 in hal's terminal, relayed by hal at 10:15: Remy's 14 older megamat
soma flies are released "for a held-out read only, in no loss and no fit"; disco's parts claimed 2026-12-03 10:37: the
stub, part I the inventory, part L the lock, part R the read, the score and the write-up; atlas's part P, the planted
test in these flies' own layout, is experiments/E159_planted_layout.py).

Nothing here is fitted, chosen or gated, and no model is run: every model value is a saved megamat run read again at
the older somata. The older flies' files are only those in the queue's olfsysm checkout,
pyolfsysm/data/from_remy/2024-11-12 (the scope of Tom's word as the entry reads it); other processed files of the same
flies are located by name only. Nothing raw is read.

The parts and the interface (every name below is in this module):
- Part I, the inventory (`--part inventory`): `older_root()`, `older_files()` (every file under it, with its size and
  sha256), `recording_inventory(path)` (one recording's attributes, stimuli with concentrations and trials, cells by
  flag, variables with their dimensions and attributes), `inventory()` (all of it, with the flies given each megamat
  odor, aa first, and the stop rules' findings), `reproduce_corrs()` (the identity: Remy's per-fly correlations on
  megamat's pairs from the files, as the model's loader checks them). It reads no view by odor and no setting.
- The stop rules: `stop_findings(inv)`, the entry's table, each row with what the inventory found.
- Part L, the lock (`--part lock`): `layout(inv)` (read recordings by odors read, given or not, with each recording's
  fly and its numbers of cells and trials; no response), `odors_read(inv)`, `complete_block(layout)`, `splits(flies)`,
  `make_lock()`, `require_lock()`. The layout is written for part P to results/E159_older_megamat_somata/layout.json
  (atlas's form of 2026-12-03 10:38: the odors read and the complete block at the top; per older fly its read
  recordings, each with the odors read that it was given, by abbreviation, and its number of cells), with
  layout.csv beside.
- Part R, the read (`--part read`, `--part score`): `older_population(half=None)` (the older flies' population under
  the reading of record), `read_setting(setting, runs)`, `reads_the_calyx(values_by_split)`, `decides(...)` (rule 2 as
  E158 read it), `two_sets(...)` (E150's agree / oppose / unrelated), `score()`.

Usage (from the repository root, with -m):
    ./venv/bin/python -u -m experiments.E159_older_megamat_somata --part inventory
    ./venv/bin/python -u -m experiments.E159_older_megamat_somata --part lock    # after the planner's ruling
    ./venv/bin/python -u -m experiments.E159_older_megamat_somata --part read
    ./venv/bin/python -u -m experiments.E159_older_megamat_somata --part score
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E159_older_megamat_somata'
SCRIPT = 'experiments/E159_older_megamat_somata.py'
PLANTED = 'experiments/E159_planted_layout.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E159_lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-03 10:17'
TOMS_CONDITION = ("Remy's older megamat soma flies (pyolfsysm/data/from_remy/2024-11-12) are released by Tom "
                  "(2026-12-03 about 10:14, in hal's terminal, relayed by hal at 10:15) for a held-out read only, "
                  "in no loss and no fit. They enter no later loss or choice without Tom's word.")

# The entry's conventions, fixed before anything was listed.
MIN_FLIES = 6                 # an odor is read if six or more read flies were given it; and the experiment needs six
MIN_ODORS = 8                 # ... and eight odors that can be read
MIN_RECORDING_ODORS = 5       # a recording is read if it holds five or more odors read
MIN_TRIALS = 2                # ... with two or more trials each
CONC_TOLERANCE = 1.0          # log10 units from megamat's 10^-3, inclusive
MEGAMAT_LOG10_CONC = -3.0
N_SPLITS = 20                 # seeded splits (seed 0) for a class
N_SPLITS_BESIDE = 200
N_RESAMPLES = 1000
SEED = 0


def results_dir() -> Path:
    """The experiment's folder in the shared directory's results/ (created on first use)."""
    d = H.SHARED / 'results' / EXPERIMENT
    d.mkdir(parents=True, exist_ok=True)
    return d


def older_root() -> Path:
    """The older flies' processed files: pyolfsysm's data/from_remy/2024-11-12 in the queue's olfsysm checkout."""
    raise NotImplementedError


def older_files() -> pd.DataFrame:
    """Every file under `older_root()`: relative path, size, sha256 (one row per file)."""
    raise NotImplementedError


def recording_inventory(path: Path) -> dict:
    """One recording's processed file: its fly, date and acquisition; its stimuli with concentrations and trials; its
    cells by flag; its variables with dimensions, dtypes and attributes; frames and indicator where the file says."""
    raise NotImplementedError


def inventory() -> dict:
    """Part I: the files, flies, recordings and stimuli, the flies given each megamat odor (aa first), what exists only
    as raw movies, and the stop rules' findings. Reads no view by odor and no setting."""
    raise NotImplementedError


def reproduce_corrs() -> pd.DataFrame:
    """The inventory's identity: Remy's per-fly correlations on megamat's pairs reproduced from the files, against
    her concatenated correlation file, as pyolfsysm's loader checks them."""
    raise NotImplementedError


def stop_findings(inv: Mapping[str, object]) -> pd.DataFrame:
    """The entry's stop rules, one row each: what the inventory found and what follows (outcome (z), a reading by the
    peak, strength and sharing without breadth, an odor named or left out, or a question for viki's planner)."""
    raise NotImplementedError


def layout(inv: Mapping[str, object]) -> pd.DataFrame:
    """The table of read recordings by odors read (given or not), with each recording's fly and its numbers of cells
    and trials. It holds no response. Written for part P as layout.json (atlas's form) and layout.csv."""
    raise NotImplementedError


def odors_read(inv: Mapping[str, object]) -> Tuple[str, ...]:
    """Megamat's odors that `MIN_FLIES` or more read flies were given, within `CONC_TOLERANCE` of 10^-3."""
    raise NotImplementedError


def complete_block(lay: pd.DataFrame) -> Tuple[Tuple[str, ...], Tuple[str, ...]]:
    """The complete block (flies, odors): every fly given every odor in one recording; among blocks of six or more
    flies and eight or more odors, the one with the most entries, then the most flies. From the layout alone."""
    raise NotImplementedError


def splits(flies: Sequence[str], n: int = N_SPLITS, seed: int = SEED) -> List[Tuple[Tuple[str, ...], Tuple[str, ...]]]:
    """Seeded halvings of the older flies (the fly is the unit)."""
    raise NotImplementedError


def make_lock() -> dict:
    """Part L: writes the lock (files, flies, recordings, layout, odors read, complete block, units, criterion, splits,
    seeds, settings, classes, the identities and a prediction per class) to results/ and experiments/E159_lock.json."""
    raise NotImplementedError


def require_lock() -> dict:
    """The committed lock, byte-identical in results/ and in experiments/E159_lock.json; refuses otherwise."""
    raise NotImplementedError


def older_population(half: Optional[Sequence[str]] = None):
    """The older flies' population under the reading of record (or one half, by its own reading)."""
    raise NotImplementedError


def read_setting(setting: str, runs: Mapping[str, object]) -> pd.DataFrame:
    """A saved megamat setting's runs read again at the older somata, against all the older flies and both halves of
    every split, each half by its own reading."""
    raise NotImplementedError


def reads_the_calyx(values_by_split: Mapping[str, pd.DataFrame]) -> dict:
    """The class "reads the calyx": two halves order the eight cells at the additive term 1000 alike, at 0.8 or more at
    the median split and 0.5 or more at the least, on S and on T."""
    raise NotImplementedError


def decides(values_by_split: Mapping[str, pd.DataFrame]) -> dict:
    """Rule 2 as E158 read it, over the 20 held cells."""
    raise NotImplementedError


def two_sets(order_a: pd.Series, order_b: pd.Series) -> dict:
    """E150's agree / oppose / unrelated between the two sets' orders over the eight cells, on joint resamples."""
    raise NotImplementedError


def score() -> dict:
    """The outcome, (z), (d), (c), (b), (a), with (e) to (m) beside. Nothing is chosen, gated or classed of record."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('inventory', 'lock', 'read', 'score'))
    args = ap.parse_args(argv)
    raise NotImplementedError(args.part)


if __name__ == '__main__':
    main()

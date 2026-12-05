#!/usr/bin/env python3
"""E166, the megamat fits made again read on model flies: the fits against the other flies and on the other wirings
with each ORN fly's own input (experiment_priorities.md, E166; proposed by viki 2026-12-04 22:58, planned by a Fable
subagent, claude-fable-5-2, spawned from viki 2026-12-04 22:34; claimed by hal 2026-12-04 22:59). No fit, no search:
E145's two classed points F and W at fixed factors, both response rates held again, each read wiring with each of
megamat's nine input flies (E147's), against the family's saved model flies (E147's step 1).

STUB (interface first): signatures and docstrings; the bodies follow.

Parts (CLI `--part`):
- lock (part L): experiments/E166_lock.json and results/.../lock.json, byte-identical: the definitions, F's and W's
  points as E145 stored them, the names of the readings, the outcomes, a prediction per fit, the sha256 of every E145,
  E147 and E134 file read, and OPEN_POINTS; commit it before any identity or read;
- identity (part L): (1) E147's fall of A1 from its saved reads through this path, and E145's falls of F and W at the
  averaged input from E145's saved reads, both with no simulation; (2) the family's 72 saved model flies against the
  archive's hashes; (3) a zero-deviation input fly at each fit's point on each read wiring against E145's saved
  megamat read (0 differing counts), a simulation per wiring, claimed per wiring;
- read (part R): `--fits F W --wirings T|S|all|<names> --lane <host>[-<n>] [--reverse]`: one read = one fit x one
  read wiring x one input fly, claimed per read, every stage saved, both response rates held as E147's reads were; X is
  never read; refused before the committed lock, the committed rulings and the wiring's exact identity;
- rulings: experiments/E166_rulings.json and results/.../rulings.json (the planner's rulings on the lock's open
  points), committed before any read and before the score;
- score (part S, no simulation): per fit the paired changes, the fall with its standard error, the population's fall,
  the costs beside, the readings and outcomes; refused without the committed rulings record.

Usage (from the repository root):
    ./venv/bin/python -u -m experiments.E166_fits_model_flies --part lock
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E166_fits_model_flies --part identity --lane <host>[-<n>] [--fits F W] [--wirings ...]
    ... --part read --lane <host>[-<n>] --fits F W [--wirings T|S|all] [--reverse]
    ./venv/bin/python -u -m experiments.E166_fits_model_flies --part score
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E166_fits_model_flies'
SCRIPT = 'experiments/E166_fits_model_flies.py'
LOCK_COPY = H.HERE / 'experiments' / 'E166_lock.json'
LOCK_NAME = 'lock.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E166_rulings.json'
RULINGS_NAME = 'rulings.json'


@dataclass(frozen=True)
class Fit:
    """One of E145's fits read here.

    Attributes:
        name: 'F' or 'W' (E145's cell).
        label: in words.
        read_set: 'T' or 'S', the wirings it was not fitted on.
        read_half: 'a' or 'b', the half of each stage's flies it was not fitted to.
        e136_half: the same half as E136's Flies names it outside a cell ('fit' for half a, 'held' for half b).
        cost: (stage, views) of the cost that carried its class in E145: F the KC claws on strength, W the KC somata
            on every view.
    """
    name: str
    label: str
    read_set: str
    read_half: str
    e136_half: str
    cost: Tuple[str, Optional[str]]


def results_dir() -> Path:
    """<shared>/results/E166_fits_model_flies/ (created)."""
    raise NotImplementedError


def local_dir(part: str = '') -> Path:
    """outputs/E166_fits_model_flies/[<part>/] (created)."""
    raise NotImplementedError


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E166_fits_model_flies/ (not created)."""
    raise NotImplementedError


def point_tag(fit: str, fly: str, wiring: str) -> str:
    """'<fit>_megamat_<fly>_<wiring>', e.g. 'F_megamat_f3_P4'."""
    raise NotImplementedError


def parse_tag(tag: str) -> Tuple[str, str, str]:
    """(fit, fly, wiring) of a tag."""
    raise NotImplementedError


def planned_points(fits: Sequence[str] = ('F', 'W'), wirings: Optional[Sequence[str]] = None,
                   reverse: bool = False) -> List[Tuple[str, str, str]]:
    """The reads (fit, fly, wiring) in a forward lane's order: F on T, then W on S, wiring by wiring, fly by fly;
    `wirings` keeps those wirings only; `reverse` from the other end."""
    raise NotImplementedError


def run_dirs(fit: str, wiring: str, fly: str) -> List[Path]:
    """Where a read's run is saved: outputs/.../read/<fit>/<wiring>/<fly>/ and the archive's twin."""
    raise NotImplementedError


def fit_point(fit: str) -> dict:
    """A fit's point as E145 stored it: its classed_z, the factors, the absolute pn_inhadd and pn_inhsc, and the
    entry's values beside."""
    raise NotImplementedError


def lock_contents() -> dict:
    """The lock's contents (`write_lock`)."""
    raise NotImplementedError


def write_lock() -> dict:
    """The lock, written to experiments/E166_lock.json and results/.../lock.json with the same bytes."""
    raise NotImplementedError


def require_lock(check_git: bool = True) -> dict:
    """The committed lock (PermissionError otherwise), with its sha256 in 'sha256'."""
    raise NotImplementedError


def paired_fall(changes: pd.DataFrame, control: float) -> dict:
    """A fall model fly by model fly from paired changes (index (wiring, fly), column 'change'): E147's `a1_fall` with
    the control's fall `control`: the mean change, the standard error (the larger of the one over input flies and
    the one over wirings), the fall, the number of model flies that fall, per fly and per wiring, and whether it
    stands."""
    raise NotImplementedError


def simulate(fit: str, wiring: str, orn: pd.DataFrame, lock134: Mapping) -> dict:
    """One model fly's runs: the fit's point on the wiring with input `orn`, both rates re-held from the wiring's held
    megamat point (E147's `hold_with_input`), built and run with every stage saved."""
    raise NotImplementedError


def part_identity(lane: Optional[str] = None, fits: Sequence[str] = ('F', 'W'),
                  wirings: Optional[Sequence[str]] = None, reclaim: bool = False) -> dict:
    """Part L's three identities."""
    raise NotImplementedError


def part_read(lane: Optional[str] = None, fits: Sequence[str] = ('F', 'W'), wirings: Optional[Sequence[str]] = None,
              reverse: bool = False, reclaim: bool = False, max_reads: Optional[int] = None) -> dict:
    """One lane of part R's reads."""
    raise NotImplementedError


def write_rulings() -> dict:
    """The rulings' record (experiments/E166_rulings.json and results/.../rulings.json)."""
    raise NotImplementedError


def require_rulings(check_git: bool = True) -> dict:
    """The committed rulings' record (PermissionError otherwise)."""
    raise NotImplementedError


def part_score() -> dict:
    """Part S (no simulation)."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'read', 'rulings', 'score'))
    ap.parse_args(argv)
    raise NotImplementedError


if __name__ == '__main__':
    main()

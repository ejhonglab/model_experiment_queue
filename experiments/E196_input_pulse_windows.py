#!/usr/bin/env python3
"""E196, the megamat ORN terminals and PN dendrites over the pulse, with the saved models on each window's measured
input (experiment_priorities.md E196; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36;
moved in and claimed by hal 2026-12-21 10:54 on Tom's word of about 10:33; the planner's full text in the shared
directory's notes/E196_to_E199_entries_planner.md). Code by hal's Opus code subagent.

STUB (interface first): the parts' signatures and docstrings; bodies raise NotImplementedError until implemented.

Recordings first, then reads at fixed values with no new hold; no fit and no search; no input factor; no olfsysm
change. Megamat only, at 10^-3.

Steps (the entry's Design):
0. the inventory (`part_inventory`): the loaders' nine megamat ORN flies and seven PN-dendrite flies, each mapped to its
   recording folder and trace file in Tom/2p_data/analysis_intermediates; per glomerulus and trial each sample's time
   after odor onset from its plane's place in the volume, the frame rate and the flyback; the pulse lengths and onsets
   from the stimulus files; whether the recordings are "readable" (`readable`). No response value is read.
I. the identity (`part_identity`): the lab's own response window on the traces returns the loaders' per-trial tables,
   within the lock's tolerance.
1. the ORN terminals and PN dendrites by window (`part_windows`, `part_planted`): E179's reader and planted check,
   unchanged, through these recordings' sample times and noise; the halves; the classes (`stage_class`).
2. gated, only with (a) or (b) (`part_plan`, `part_read --lane`): an early and a late megamat input table by the lab's
   own path, read in the unrefitted family and the fitted model at their saved megamat factors with no new hold, on
   the hemibrain's wiring and M1 at the half-second pulse (E195's read path); E142's imposed arm on the dendrites'
   window tables if the dendrites fall and the ORN terminals do not.

Parts (CLI `--part`): inventory; lock; identity; windows; planted; score; plan; list; read --lane <host>-<n>.

Outputs: results/E196_input_pulse_windows/ (inventory_*.csv, lock.json, identity.json, windows_*.csv, planted*.csv,
classes.json, read_list.csv, reads_<host>_<lane>.csv, provenance_<part>.json); window tables (per fly, glomerulus, odor
and window) in data/megamat_orn_pn_windows/; model runs in outputs/E196_input_pulse_windows/read/.
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E196_input_pulse_windows'
SCRIPT = 'experiments/E196_input_pulse_windows.py'
LOCK_COPY = H.HERE / 'experiments' / 'E196_lock.json'
LOCK_NAME = 'lock.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36'
CANONICAL_NAME = "the megamat ORN terminals and PN dendrites over the pulse, with the saved models on each window's " \
                 "measured input"
SPEC_NOTE = 'notes/E196_to_E199_entries_planner.md'
PANEL = 'megamat'
STAGES: Tuple[str, ...] = ('orn', 'pn_dendrite')


# ---------------------------------------------------------------------------
# step 0: the inventory (no response value read)

def loader_flies(stage: str) -> List[str]:
    """The loaders' flies of a stage ('orn': the megamat ORN input's flies; 'pn_dendrite': the PN-dendrite table's), as
    '<date>/<fly_num>' labels, from the tables' index alone."""
    raise NotImplementedError


def recording_dir(stage: str, fly: str) -> Path:
    """The fly's megamat recording folder in Tom/2p_data/analysis_intermediates (and its raw_data twin)."""
    raise NotImplementedError


def trace_index(path: Path) -> dict:
    """A trace file's shape, column names (ROIs) and index (frames), with no value read."""
    raise NotImplementedError


def acquisition(xml: Path) -> dict:
    """Experiment.xml's frame rate, planes, flyback frames and frames per volume."""
    raise NotImplementedError


def stimulus(path: Path) -> dict:
    """A stimulus file's odor order, pulse length and the pre-odor time."""
    raise NotImplementedError


def plane_sample_times(n_planes: int, flyback: int, frame_rate: float, onset_s: float,
                       n_volumes: int) -> np.ndarray:
    """Per volume and plane the sample's time after the odor's onset (s): volumes x planes."""
    raise NotImplementedError


def in_pulse(times: np.ndarray, pulse_s: float) -> np.ndarray:
    """Which samples fall inside the pulse (0 <= t < pulse)."""
    raise NotImplementedError


def readable(inv: pd.DataFrame) -> dict:
    """The entry's "readable": two samples in the pulse for every glomerulus, times known to 0.2 s, in at least six ORN
    flies and five dendrite flies."""
    raise NotImplementedError


def part_inventory(log=print) -> dict:
    """Step 0: the inventory tables (no traces, no response values) and the lock draft's inventory."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# part I: the identity

def lab_window(trace: np.ndarray, bounding: Sequence[Tuple[int, int, int]], n_volumes: int = 2) -> np.ndarray:
    """The lab's own response window (al_analysis's compute_trial_stats: dF/F against the pre-odor mean, the mean of the
    first `n_volumes` volumes from the odor's onset): trials x ROIs."""
    raise NotImplementedError


def part_identity(log=print) -> dict:
    """Part I: the lab's window on the traces against the loaders' per-trial tables, within the lock's tolerance."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# step 1: the stages by window

def sample_windows(trace: np.ndarray, bounding: Sequence[Tuple[int, int, int]]) -> Dict[str, np.ndarray]:
    """Per trial and ROI the first ('early') and second ('late') sample inside the pulse, dF/F against the pre-odor
    mean."""
    raise NotImplementedError


def stage_class(index_halves: Mapping[str, float], named: bool, kept_halves: Mapping[str, float]) -> dict:
    """The entry's classes at one stage: made there (index over 1 and named by its plant on both halves, responders kept
    0.84 or less), not before the calyx (0.90 or more on both halves), a fall of another form, or a near-tie."""
    raise NotImplementedError


def outcome(identity_ok: bool, readable_ok: bool, classes: Mapping[str, Mapping]) -> dict:
    """The letter: the first of (z), (a), (c), (d) that applies; (b) and (e) beside."""
    raise NotImplementedError


def part_windows(log=print) -> dict:
    """Step 1: responders kept, the form index on thirds, strength by odor per window and each odor's late over early,
    at both stages, on all flies and on each half."""
    raise NotImplementedError


def part_planted(log=print) -> dict:
    """Step 1: E179's planted scaling, compression and subtraction through these recordings' sample times and noise; a
    form named on 18 of 20 draws."""
    raise NotImplementedError


def part_score(log=print) -> dict:
    """The classes and the letter (classes.json)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# step 2 (gated): the saved models on each window's measured input

def window_input(window: str) -> pd.DataFrame:
    """A megamat ORN input table (glomeruli x odors) by the lab's own path from the window's dF/F."""
    raise NotImplementedError


def planned_rows(imposed: bool = False) -> List[dict]:
    """Step 2's reads: two bases x two wirings x the windows, and the identities; E142's imposed arm with `imposed`."""
    raise NotImplementedError


def part_plan(log=print) -> pd.DataFrame:
    raise NotImplementedError


def part_read(lane: str, reverse: bool = False) -> None:
    """Claims and runs listed reads, one at a time (E195's lane pattern)."""
    raise NotImplementedError


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('inventory', 'lock', 'identity', 'windows', 'planted', 'score', 'plan', 'list', 'read'))
    ap.add_argument('--lane', default=None)
    ap.add_argument('--reverse', action='store_true')
    a = ap.parse_args(argv)
    raise NotImplementedError(a.part)


if __name__ == '__main__':
    main()

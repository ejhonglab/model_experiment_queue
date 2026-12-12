#!/usr/bin/env python3
"""E175, the megamat stages and the APL16 somata at the flies' pulses, window by window, with the adaptations the
model already has (experiment_priorities.md, E175; planned by a Fable subagent, claude-fable-5-2, spawned from viki
2026-12-10 11:22; moved on Tom's words of 2026-12-10 11:20, relayed by hal; claimed by viki 2026-12-10 11:59; code by
viki's Opus code subagent).

Every megamat number so far ran the model for a 0.5 s pulse, its stages averaged over that half second, against
recordings of Remy's 3 s pulse read over 0.5 to 3 s (boutons, claws) or 2 to 8 s (somata). This reads the bases and
two existing adaptations at the flies' pulses, each stage over the windows E173 names, with both response rates held
again at the pulse (E139's hold). Reads at fixed scales named beforehand: no fit, no search, no olfsysm change.

Definitions (the lock, experiments/E175_lock.json, committed before part I; `lock_contents`):
- the pulses (PULSES): megamat at Remy's 3 s, the APL16 input at Yang's 2 s, each simulated to 0.25 s after it (E80's
  `timing_kws`, as E82); the held-out panels (validation2, the mixtures) at 3 s, Remy's protocol (an open point);
- the windows (E173_WINDOWS, from E173's entry; `windows_for`): the boutons and claws over onset 0 to 0.5 s, early 0.5
  to 1 s, mid 1 to 2 s, late 2 to 3 s, Remy's 0.5 to 2.5 s and the window of record 0.5 to 3.0 s, each where it ends
  within the pulse (at the APL16 input's 2 s pulse E90's 0.5 to 2.0 s, 'pulse', is the record); the PN dendrites over
  the lab's window (PN_LAB_WINDOW, provisional until E173's lock records it; every window is saved, so a change needs no
  simulation); the somata as the run's spike counts, with E82's indicator kernel over the flies' soma window beside
  (SOMA_KERNEL, SOMA_KERNEL_WINDOW, from the saved spike times);
- the bases (BASES): the unrefitted family, the family's calyx at the additive term 1000 (E139's F_inhadd1000), the
  fitted model's point (E136's A1 at its classed point on strength), each on E139's read path: E136's `hold_at` of the
  base's E136 arm at its coordinates on the wiring's held megamat point, the breadth behind APL->KC held at the lab
  input's (E83's `wiring_parts`), both rates held exactly at the panel's operating point (E136's `read_targets`);
- the adaptations (ADAPTATIONS), each at the first two bases: bouton depletion at release probabilities 0.01 and 0.03
  (E82's B3: bouton_tau_r 1 s) and the firing ceiling with its adaptation over 3 s (E82's B2_fit0_tau3: a 3 ms
  refractory period, 0.1114 of the threshold per spike, decaying over 3 s);
- the arms (ARMS): the three bases and the six adaptations, nine; an arm is data (its base and its olfsysm / mb_model
  kwargs, passed through to the simulator), so that E176 reads its own arms on this runner (`simulate_read`, `read`).

Parts (CLI `--part`):
- step0 (no simulation): E90's saved 2 s run and E82's saved 2 s runs on four wirings, read as E134 reads a run,
  beside their 0.5 s twins; the late share of spikes and the largest counts (step0_spikes.csv, step0_stages.csv,
  step0.json), from which the lock names the level of "bounds the late firing" (BOUND_LEVEL_RULE);
- lock (no simulation): writes experiments/E175_lock.json and results/.../lock.json, the same bytes (commit it);
- identity (part I): at the 0.5 s pulse the new path returns E134's held megamat runs on the eight wirings with 0
  differing counts (held at their own counts, so that a hold of E134's that ended a response from its target does not
  move), their stage matrices exactly and the onset window's within rounding; E90's 2 s run (E82's B1_C2 point) is
  reproduced (counts, E90's stage matrices, the 'pulse' window, E82's spike times) (identity.csv, identity.json; that
  record, of 2026-12-10 12:46, stands and is not rewritten);
- identity --again (part I made again, the rulings' edit 2): both identities in full by the code as it stands, beside
  the first files and never over them (identity_again_<digest[:12]>.csv and .json, with `code_state`: the sha256 of
  CODE_FILES and olfsysm's build source_sha256); a lane refuses without the record of the code it runs, the score
  without the record of every code state among the reads; a failure here is an error of the code, not (z);
- rulings (no simulation; the rulings' edit 1): the planner's rulings on the lock's open points (RULINGS, from
  notes/E175_rulings.md), written to experiments/E175_rulings.json and results/.../rulings.json, the same bytes, after
  part I made again (exact); commit the copy before part M or Y. The lock stands byte for byte; where a ruling makes a
  line of it precise, adds to it or differs from it (part P's arms), the ruling is of record;
- M, Y, P (lanes, claimed under results/.../claims/<tag>/, `--lane`; under the committed rulings): part M megamat at
  3 s, nine arms on eight wirings, T first (72 reads); part Y the APL16 input at 2 s, the same (72); part P the held-out
  panels at 3 s for the arms the score names (`part_p_arms`, up to 48 reads); a lane runs the code it imported at its
  start and refuses without part I made again for it; it exits with EXIT_RESTART after a read once its memory passes
  `--max-rss-gb` (its supervisor restarts it; done and claimed reads are skipped);
- score (no simulation; under the committed rulings): the classes and outcomes (`part_score`, `classes_of`;
  classes.json, score_*.csv) as the rulings' edits 4 to 8 read them: "free" read for a cost, "bounds the late firing"
  with the wirings counted one by one, failed holds ('no class: a hold fails'; on a base the letter waits), the pulse
  and an adaptation together named so, "the pulse moves a stage" on T's four beside, the fall with the flies' range and
  the regions each window keeps, the PN dendrites over 0.5 to 3 s and over 0 to 0.5 s beside (`letter_pn_record`,
  `pn_onset_vs_twin`), the somata through the kernel at megamat beside (in no class), part P's arms by `part_p_rule`
  (the family and the settings under the family's by more than the bar, never an adaptation), the full class by E139
  with the panels on hand, the near-ties, the twins' sources, E173's outcome; a class reads 'not read' until every
  read it names is on hand;
- variants: variants.csv for the model-output archive's params.csv; list: the planned reads and their claim tags.

Holds (CLAUDE.md, the entry): only Pratyush's hemibrain (the family's eight wirings); no olfsysm change (the pulse's
timing, bouton_ves_p / bouton_tau_r and kc_refractory_period / kc_adapt_inc / kc_adapt_tau are existing options at
olfsysm b1e89d7); no input factor searched; only Yang's processed products; Remy's bouton fly 2022-10-21 fly02 stays
out (E134's lock); no bouton identity from position or tuning; the mixtures held out (read, not fitted).

Concentrations: megamat at 10^-3. Every APL16 number involves paa, euc and -aPine, whose model input is the ORN data
within 1 log10 unit of the flies' concentrations (H.APPROX_CONC_NOTE).

Outputs: results/E175_flies_pulse_stages/ (lock.json, rulings.json, step0*, identity*, reads_<host>_<lane>.csv,
provenance_read_<host>_<lane>.json, claims/, score_*.csv, classes.json, provenance_*.json, variants.csv); the reads'
runs in outputs/E175_flies_pulse_stages/read/ and data/model_outputs/E175_flies_pulse_stages/read/ (E134's step-3
layout, every named window as <tag>_<on|acute_off>_<stage>_<window>_win.parquet, the spike times as
<tag>_<on|acute_off>_spike_times.parquet), written in place by the lanes.

Usage (from the repository root; one simulation process at a time on viki):
    ./venv/bin/python -u -m experiments.E175_flies_pulse_stages --part step0 | lock | rulings | list | score | variants
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E175_flies_pulse_stages --part identity --again
    OMP_NUM_THREADS=16 OMP_THREAD_LIMIT=16 MALLOC_ARENA_MAX=4 PYTHONUNBUFFERED=1 nice -n 10 ./venv/bin/python -u \\
        -m experiments.E175_flies_pulse_stages --part M --lane <host>[-<n>] [--reverse] [--max-rss-gb 20]
"""
from __future__ import annotations

import argparse
import contextlib
import dataclasses
import gc
import hashlib
import json
import os
import resource
import socket
import sys
import time
from collections import namedtuple
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E175_flies_pulse_stages'
SCRIPT = 'experiments/E175_flies_pulse_stages.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E175_lock.json'
ENTRY = ("experiment_priorities.md item E175 (planned by a Fable subagent, claude-fable-5-2, spawned from viki "
         "2026-12-10 11:22; moved on Tom's words of 2026-12-10 11:20, relayed by hal; claimed by viki 2026-12-10 11:59)")
CANONICAL_NAME = "the megamat stages and the APL16 somata at the flies' pulses, window by window"
# a lane's exit code when it should be restarted (its memory passed --max-rss-gb after a read), as E170's
EXIT_RESTART = 75
DEFAULT_MAX_RSS_GB = 20.0

# ---------------------------------------------------------------------------
# the windows and the pulses (one place, checked against E173's lock once it is committed: `e173_lock_check`)

# E173's windows (s after odor onset), as E173's entry names them (its "Definitions": "onset 0 to 0.5 s (from the
# per-frame files that data/remy_per_roi/source names), early 0.5 to 1 s, mid 1 to 2 s, late 2 to 3 s, Remy's 0.5 to
# 2.5 s, and of record 0.5 to 3.0 s"); the model's windows are closed intervals of its steps, as E90's `_windows`
E173_WINDOWS: Dict[str, Tuple[float, float]] = {
    'onset': (0.0, 0.5), 'early': (0.5, 1.0), 'mid': (1.0, 2.0), 'late': (2.0, 3.0), 'remy': (0.5, 2.5),
    'record': (0.5, 3.0)}
E173_WINDOWS_SOURCE = ("E173's entry in experiment_priorities.md (2026-12-10, its 'Definitions'), as written; "
                       "checked against E173's committed lock (experiments/E173_lock.json, 1b4f353) by "
                       "e173_lock_check, whose result the lock records")
RECORD = 'record'
# at a pulse shorter than the record's end (the APL16 input's 2 s), the boutons' and claws' record is E90's B5 window
PULSE_WINDOW_NAME = 'pulse'
PULSE_WINDOW_START = 0.5
# the PN dendrites' window, "the lab's window as E173 records it": al_analysis takes the mean of the first two volumes
# from odor onset (al_analysis.py n_volumes_for_response = 2, response_stat_fn mean), at its recordings' volume rate of
# about 0.6 Hz (its comment: "~1Hz (actually almost all my stuff is closer to ~0.6Hz)") about 0 to 3.3 s; the model
# reads 0 to the pulse's end (3 s at megamat). Provisional: E173's lock records the lab's window; every window is saved
# with every read, so another choice needs no simulation
LAB = 'lab'
PN_LAB_WINDOW: Tuple[float, float] = (0.0, 3.0)
PN_LAB_WINDOW_NOTE = ("provisional: E173's lock records the PN dendrites' window as \"the lab's window as the loader "
                      "takes it (one dF/F per trial)\", with no seconds; al_analysis takes the mean of the first two "
                      "volumes from odor onset (n_volumes_for_response = 2), at about 0.6 Hz about 0 to 3.3 s; the "
                      "model reads 0 s to the pulse's end, at most 3 s (every window is saved with every read, so "
                      "another choice needs no simulation)")
# the pulses (s; each simulated to TAIL after it, E80's `timing_kws`); the held-out panels at Remy's 3 s (open point)
PULSES: Dict[str, float] = {'megamat': 3.0, 'apl16': 2.0, 'validation2': 3.0, 'mixtures': 3.0}
IDENTITY_PULSE = 0.5
TAIL = 0.25
# a spike is late after this time from odor onset (E82's LATE)
LATE_AFTER = 0.5
# the somata beside the counts: E82's indicator kernel (rise, decay in s; E82_flies_protocol's PRIMARY) over the
# flies' soma window (its WINDOW, s after onset)
SOMA_KERNEL: Tuple[float, float] = (0.5, 3.0)
SOMA_KERNEL_WINDOW: Tuple[float, float] = (2.0, 8.1)
# the firing ceiling's kwargs (mb_model's KC spiking parameters, E80's KC_SPIKING)
KC_SPIKING_KEYS: Tuple[str, ...] = ('kc_refractory_period', 'kc_adapt_inc', 'kc_adapt_tau')
# the claw drive's window sums are accumulated over this many steps at a time (memory: claws x CLAW_CHUNK floats)
CLAW_CHUNK = 500
# the onset window read by the chunked sums against olfsysm's 0.5 s window read whole (part I): relative tolerance
WINDOW_TOL = 1e-9


def timing_kws(pulse: float) -> Dict[str, float]:
    """mb_model's timing kwargs for a pulse of `pulse` seconds, the simulation ending TAIL after it (E80's
    `timing_kws`)."""
    return dict(time_stim_end=float(pulse), time_end=float(pulse) + TAIL)


def windows_for(panel: str, pulse: Optional[float] = None) -> Tuple[Dict[str, Tuple[float, float]], Dict[str, str]]:
    """The windows a read at the panel's pulse saves and the window of record of each stage.

    Returns (windows, record): windows E173_WINDOWS that end within the pulse, then at a pulse shorter than the
    record's end E90's 'pulse' window (PULSE_WINDOW_START to the pulse's end, where the pulse is longer), then the PN
    dendrites' 'lab' window (PN_LAB_WINDOW, clipped to the pulse); record per stage ('pn', 'bouton', 'claw', and 'apl'
    for APL's activity): the PN dendrites 'lab', the others 'record' where it is read, else 'pulse', else 'onset'."""
    pulse = PULSES[panel] if pulse is None else float(pulse)
    win = {k: v for k, v in E173_WINDOWS.items() if v[1] <= pulse + 1e-9}
    if RECORD not in win and pulse > PULSE_WINDOW_START:
        win[PULSE_WINDOW_NAME] = (PULSE_WINDOW_START, pulse)
    win[LAB] = (PN_LAB_WINDOW[0], min(PN_LAB_WINDOW[1], pulse))
    rec = RECORD if RECORD in win else PULSE_WINDOW_NAME if PULSE_WINDOW_NAME in win else 'onset'
    return win, {'pn': LAB, 'bouton': rec, 'claw': rec, 'apl': rec}


# ---------------------------------------------------------------------------
# the bases, the adaptations and the arms

@dataclass(frozen=True)
class Base:
    """A base: the model whose stages are read at the pulse.

    Attributes:
        name: the base's short name (no '_' or '-').
        e136_arm: the E136 arm (or E136's FAMILY) whose model it is read as (E136's `hold_at`'s `arm`).
        setting: E139's (setting, rung) for E139's `point_z`; None for the family (z = {}) and the fitted point
            (E136's `fitted_z('A1')` on strength).
        twin: (source, name) of its megamat reads at the 0.5 s pulse for E136's score functions: E134's held runs
            (E136's FAMILY), E139's variant, E136's arm.
        description: in plain words.
    """
    name: str
    e136_arm: str
    setting: Optional[Tuple[str, float]]
    twin: Tuple[str, str]
    description: str


BASES: Dict[str, Base] = {
    'family': Base('family', 'family', None, ('E134', 'family'),
                   "the unrefitted family: C2's breadth-2 APL-effect fit (E67) on E72 part B's eight wirings, each at "
                   "its held megamat point (E134), the antennal lobe at olfsysm's default (pn_inhadd 31.4)"),
    'calyx1000': Base('calyx1000', 'A1', ('F', 1000.0), ('E139', 'F_inhadd1000'),
                      "the family's calyx at the additive term 1000 of the antennal lobe's normalization (E139's "
                      "F_inhadd1000: pn_inhadd 1000, pn_inhsc by E77's inhsc_for, the family's calyx factors)"),
    'fitted': Base('fitted', 'A1', None, ('E136', 'A1'),
                   "the fitted model's point: E136's A1 at its classed point on strength by odor (pn_inhadd 1017, "
                   "PN gain x1.09, APL->bouton x0.155, KC-KC x3.24)"),
}


@dataclass(frozen=True)
class Adaptation:
    """An adaptation the model already has: its mb_model / olfsysm kwargs, passed through to the simulator."""
    name: str
    kws: Tuple[Tuple[str, float], ...]
    source: str
    description: str

    def kwargs(self) -> Dict[str, float]:
        return {k: float(v) for k, v in self.kws}


# E82's settings: B3's depletion (bouton_tau_r 1 s; olfsysm's default is 0.2 s, an open point of the lock) and
# B2_fit0_tau3's firing ceiling (fit0's refractory period and adaptation step, the adaptation over 3 s; 7 / 14 spikes
# at most with APL on / off at E82's 2 s pulse)
ADAPTATIONS: Dict[str, Adaptation] = {
    'dep0.01': Adaptation('dep0.01', (('bouton_ves_p', 0.01), ('bouton_tau_r', 1.0)),
                          "E82's B3 (B3_C2_ves0.01's model kwargs)",
                          'bouton depletion at release probability 0.01, recovery over 1 s'),
    'dep0.03': Adaptation('dep0.03', (('bouton_ves_p', 0.03), ('bouton_tau_r', 1.0)),
                          "E82's B3 (B3_C2_ves0.03's model kwargs)",
                          'bouton depletion at release probability 0.03, recovery over 1 s'),
    'ceil3': Adaptation('ceil3', (('kc_refractory_period', 0.003), ('kc_adapt_inc', 0.1113973859994802),
                                  ('kc_adapt_tau', 3.0)),
                        "E82's B2_fit0_tau3 (fit0's refractory period and adaptation step, E76's fit 0; the adaptation "
                        "over 3 s)",
                        'the firing ceiling: a 3 ms refractory period and an adaptation of 0.1114 of the threshold '
                        'per spike, decaying over 3 s'),
}
# the adaptations are read at these bases (the entry: "each at the first two bases")
ADAPTED_BASES: Tuple[str, ...] = ('family', 'calyx1000')


@dataclass(frozen=True)
class Arm:
    """One arm: a base and the kwargs passed through to its simulator (an adaptation's, E176's option's).

    Attributes:
        name: '<base>' or '<base>-<adaptation>' (no '_': tags are '<arm>_<panel>_<wiring>').
        base: a key of BASES.
        adaptation: a key of ADAPTATIONS, or '' (or another experiment's label for its option).
        kws: mb_model / olfsysm kwargs beside the base's, passed through (E136's `hold_at` `extra_kws`), as pairs.
        description: in plain words.
    """
    name: str
    base: str
    adaptation: str
    kws: Tuple[Tuple[str, float], ...]
    description: str

    def kwargs(self) -> Dict[str, float]:
        return {k: float(v) for k, v in self.kws}


def make_arms() -> List[Arm]:
    """The nine arms, in a lane's order: the three bases, then each adaptation at the first two bases."""
    arms = [Arm(b, b, '', (), BASES[b].description) for b in BASES]
    for b in ADAPTED_BASES:
        for a in ADAPTATIONS.values():
            arms.append(Arm(f'{b}-{a.name}', b, a.name, a.kws, f'{BASES[b].description}; {a.description}'))
    return arms


ARMS: Tuple[Arm, ...] = tuple(make_arms())
ARM_BY_NAME: Dict[str, Arm] = {a.name: a for a in ARMS}

# the reads: per part, the panels (part P's arms come from the score, `part_p_arms`)
PART_PANELS: Dict[str, Tuple[str, ...]] = {'M': ('megamat',), 'Y': ('apl16',), 'P': ('validation2', 'mixtures')}
# part P: the family as the reference and at most this many arms beside it (2 x 2 panels x 8 wirings + the family's 16
# = 48, the entry's "up to 48 reads")
P_MAX_ARMS = 2

ReadPt = namedtuple('ReadPt', 'arm panel wiring')

# ---------------------------------------------------------------------------
# the classes (the entry's; the readings named here)

# "the pulse moves a stage": on this many of the eight wirings, with one sign, by more than the stage's spread (the SD
# over the family's eight wirings at 0.5 s, E136's spreads); megamat's stage error by more than STAGE_ERROR_BAR
MOVE_MIN_WIRINGS = 6
STAGE_ERROR_BAR = 0.020
# "an adaptation is free": megamat's stage error within FREE_BAR of its base's at the pulse (mean over T against the
# held-out half), no stage worse than its spread, the bands kept at the 2 s pulse
FREE_BAR = 0.020
# "bounds the late firing": with APL off at the 2 s pulse the late share of spikes (mean over the eight wirings) under
# LATE_SHARE_FACTOR of its base's, and the largest count (over the eight wirings) under the lock's level
LATE_SHARE_FACTOR = 0.5
# the level, fixed before step 0 is read and filled in from it (`bound_level`): the largest APL-off spike count of the
# family's four wirings at the model's 0.5 s pulse, E82's saved I_B1 runs (C2, P1_b2, P2_b2, M1_b2): at the flies'
# 2 s pulse a bound should keep every KC under what the most active KC fires over the pulse the model was fitted at
BOUND_LEVEL_RULE = ("the largest APL-off spike count of the family's four wirings at the model's 0.5 s pulse (E82's "
                    "saved I_B1_C2, I_B1_P1_b2, I_B1_P2_b2, I_B1_M1_b2): at the flies' 2 s pulse a bound keeps every "
                    "KC under what the most active KC fires over the pulse the model was fitted at")
# "an adaptation gives the flies' fall": inside E173's intervals at the boutons and claws on this many of 8 wirings
FALL_MIN_WIRINGS = 6
FALL_WINDOWS: Tuple[str, str] = ('early', 'late')
FALL_STAGES: Tuple[str, ...] = ('pn_bouton', 'kc_claw')

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails (1 in 20). It stops.',
    'a': ('The pulse moves no megamat stage, and the falls stand (2 in 5). The 0.5 s model is a fair stand-in on '
          'megamat, and the pulse matters with APL off only.'),
    'b': ("The pulse moves a stage, and the falls stand (2 in 5). The stage table has a second reading. Which is a "
          "stage's goes to Tom and Yang, and the classes stand as scored meanwhile."),
    'c': 'A fall does not stand (1 in 10). It goes to Tom and Yang at once.',
    'd': ("An adaptation gives the flies' fall over the pulse (depletion 1 in 3; the ceiling 1 in 10, since it acts at "
          'the KC). It is a lead on where the flies adapt.'),
    'e': ('An adaptation is free and bounds the late firing (1 in 2). It is a candidate bound for the base, with '
          'accommodation (E176) as the third.'),
}

# the lock's open points: judgments the entry leaves open, taken here at the narrowest reading
OPEN_POINTS: Tuple[Dict[str, str], ...] = (
    dict(id='pn_lab_window', text=PN_LAB_WINDOW_NOTE),
    dict(id='depletion_recovery',
         text=("the definitions take E82's settings (bouton_tau_r 1 s, B3's), while the entry's realism line names "
               "'its recovery over 0.2 s' (olfsysm's default bouton_tau_r); the reads use 1 s unless viki, Tom or Yang "
               "rule otherwise before part M")),
    dict(id='held_out_pulses',
         text=("the held-out panels' pulses: validation2's KC somata and the mixtures' are Remy's recordings, taken at "
               "her 3 s pulse, as megamat's")),
    dict(id='breadth',
         text=("E139's hold holds the breadth behind APL->KC at the lab input's at the 0.5 s pulse (E83's "
               "wiring_parts), where E82 took it again at the pulse and under depletion: the arms here keep E139's")),
    dict(id='adaptation_twins',
         text=("no adaptation was read at the 0.5 s pulse: 'the pulse moves a stage' reads an adaptation against its "
               "base's 0.5 s twin")),
    dict(id='late_firing_reading',
         text=("'bounds the late firing' reads the mean over the eight wirings of the late share and the largest "
               "count over them, both with APL off at the 2 s pulse")),
    dict(id='part_p_arms',
         text=("part P reads the family as the reference and the arms whose megamat stage error at the pulse, on T "
               "against the held-out half, is below the family's at the pulse by more than the bar (0.020), the "
               f"{P_MAX_ARMS} largest falls")),
    dict(id='windows_against_windows',
         text=("each window of the model against the flies' same window is E173's populations by window (its "
               "flies_for, at the stage's criterion), a description beside the classes; the classes read the window of "
               "record")),
)


# the rulings on the lock's open points (notes/E175_rulings.md), recorded before any read of parts M, Y and P
RULINGS_NAME = 'rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E175_rulings.json'
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-10 12:49'
RULED = ("2026-12-10, before any read of part M, Y or P (step 0 and part I had run; no arm had been read at a "
         "flies' pulse)")
RULINGS_NOTES: Tuple[str, ...] = ('notes/E175_rulings.md',)
RULINGS: Dict[str, object] = dict(
    source=("notes/E175_rulings.md, 'Before any read at a flies' pulse: the lock's open points' (planned by "
            + RULINGS_PLANNER + "), with its section 'The edits' (9 edits, applied by viki's Opus code subagent)"),
    lock=("the lock stands byte for byte (content sha256 72943f0dbd0b...), with step 0's three files and part I's "
          "record of 2026-12-10 12:46; where a ruling makes a line of the lock precise, adds to it or differs from "
          "it (part P's arms), the ruling is of record"),
    entry=("no class, outcome, threshold, window, pulse, arm, name or chance of the entry changes; one line is "
           "corrected: its realism line's 'its recovery over 0.2 s' reads 'its recovery over 1 s (E82's; olfsysm's "
           "default is 0.2 s)'; part P's 'an arm whose megamat class is beyond the bar' is given its reading (point "
           "part_p_arms); the entry stays as first written; nothing is chosen, and no class or reading of record "
           "changes"),
    seen=("step 0's tables and part I's record; E82's saved rows of its family and depletion points (runs.csv: the "
          "hold's factors and the largest counts), on record since 2026-11-11; E139's classes of record; no read of "
          "an arm at a flies' pulse and no statistic by window of E173's parts"),
    points={
        'pn_lab_window': (
            "made precise: the model's PN dendrites are read over 0 s to the pulse's end (megamat 0 to 3 s; the "
            "lock's PN_LAB_WINDOW clipped to the pulse), the mean of the PN rates, as coded, and no longer "
            "provisional: al_analysis reads the first two volumes from the onset (n_volumes_for_response = 2; at "
            "about 0.6 Hz about 0 to 3.3 s) and megamat's pulse ends at 3 s; beside, the PN dendrites over 0.5 to "
            "3 s ('record') and over 0 to 0.5 s ('onset', which is the 0.5 s twin's reading, since the PN rates "
            "are made before the calyx and do not see the hold); a class or letter that differs with the PN "
            "dendrites over 0.5 to 3 s is a near-tie; where E173's note gives a statistic or a window that the "
            "saved windows cannot return, the nearest reading composed from them goes beside, named as composed, "
            "and nothing is simulated again"),
        'depletion_recovery': (
            "stands: bouton_tau_r 1 s in the four depletion arms, as locked; the entry's definitions name E82's "
            "settings, and E82's depletion (B3) is at 1 s for both release probabilities, the only depletion runs "
            "of record at a flies' pulse; the entry's realism line ('its recovery over 0.2 s') names olfsysm's "
            "default, defines no arm and is corrected to 1 s; no arm at 0.2 s is read in this experiment: at the "
            "same release probabilities it is a depletion five times weaker in its steady state (sustained output "
            "saturating at 500 and 167 Hz for 100 and 33 Hz) that settles within 0.2 s, before the early window, "
            "so it is another adaptation and not the same one with another recovery; no olfsysm default changes; "
            "nothing needs Tom's or Yang's word, and one statement goes to both"),
        'held_out_pulses': (
            "stands as locked: validation2's and the mixtures' KC somata are Remy's recordings, read at her 3 s "
            "pulse as megamat's; before part P starts the host names in the Status the file on hand that gives "
            "each panel's pulse, or says that none does, and the note then says that the 3 s is taken from "
            "megamat's protocol"),
        'breadth': (
            "stands as locked: the entry's hold is E139's, which keeps the breadth behind the APL->KC weights at "
            "the lab input's at the 0.5 s pulse, so an arm differs from its 0.5 s twin by the pulse, its adaptation "
            "and the hold's two factors and by nothing else; E82 took the breadth again at the pulse and under "
            "depletion, so no arm here is a point of E82's, and E82's numbers are context and not twins; part I's "
            "E90 identity returns E82's point with E82's own breadth"),
        'adaptation_twins': (
            "made precise: against its base's 0.5 s twin an adaptation arm reads the pulse and the adaptation "
            "together; it is named so ('pulse_and_adaptation'), is a description and enters no letter, which reads "
            "the three bases; the adaptation by itself is read at the pulse against its base at the pulse "
            "('free'); no read at the 0.5 s pulse is added"),
        'late_firing_reading': (
            "made precise: as coded, the mean over the eight wirings of the late share under half the base's and "
            "the largest count over them under the level, with APL off at the 2 s pulse; 'its base's' is the base "
            "arm's own 2 s read of this experiment (step 0's shares are E82's points' and stay beside), 'under' is "
            "strict, and the class needs all eight wirings of both arms; beside, the number of wirings on which "
            "both conditions hold wiring by wiring; the class with fewer than 6 of 8 so, or 6 or more without the "
            "class, is a near-tie; the level stands at 79"),
        'part_p_arms': (
            "changed: part P is read only where 'the pulse moves a stage' holds for at least one of the three "
            "bases on megamat (a stage or megamat's stage error); it then reads the family, as the reference, and "
            "each of the two settings (the family's calyx at the additive term 1000, the fitted model) whose "
            "megamat stage error at the pulse, on T against the held-out half, is below the family's at the pulse "
            "by more than 0.020: up to 48 reads; no adaptation arm is read on a held-out panel, since no class of "
            "an adaptation reads one and 'the 2 largest falls' among arms within 0.020 of each other would be "
            "chosen by noise; where the pulse moves nothing on megamat for a base, or neither setting is under "
            "the bar, nothing is read, and the held-out panels' classes of record at the 0.5 s pulse (E139's) are "
            "quoted as such; each setting's full class by E139 at the pulse ('holds', 'megamat only') goes beside "
            "with the panels on hand, and the letter reads 'improves', as locked"),
        'windows_against_windows': (
            "stands as locked: each window of the model against the flies' same window (E173's populations by "
            "window, at the stage's criterion) is a description in that window's own one-fly units, with the "
            "curve set again in each window, so it holds no level; the window's one-fly unit goes beside each row; "
            "the classes read the window of record; the onset window is written 'before the indicator has risen'; "
            "E175's reads, classes and letter are the same under every letter of E173"),
    },
    departures=dict(
        level=("step 0's level stands at 79, the largest APL-off count of the family's four wirings of E82 (real, "
               "P1, P2, M1) at the 0.5 s pulse on the APL16 input: its rule was committed (a2155fe, 12:27) before "
               "step 0 ran (12:32) and reads runs of record at the 0.5 s pulse only; one level for both bases and "
               "the eight wirings; the planner had read E82's depletion rows, one on each side of the level (161 "
               "and 53), and the level stands by its rule and not by where it falls between them"),
        free=("made precise: 'within 0.020 of its base's' is read for a cost: an adaptation is free where megamat's "
              "stage error at the pulse (the mean over T against the held-out half) is not above its base's by "
              "more than 0.020, no stage's mean change is above its spread and no wiring of its 2 s reads leaves a "
              "band that its base keeps; an arm below its base's by more than 0.020 is free too, and E136's "
              "comparison with its base ('improves on its base') goes beside and is named in the note; as coded "
              "the reading was two-sided"),
        bands=("'the bands are kept' is read against the base, as coded and as E136's classes read it; each arm's "
               "own flags on the eight wirings go beside, and any flag is posted as 'Realism flag:'; the hold fixes "
               "both response rates, so two of the four bands are met wherever the hold is"),
        failed_holds=("a read whose hold ends at a bound of its bracket, or whose response rate is more than 0.5 % "
                      "from its target (E139's rule), is a failed hold: an adaptation arm has no class that reads "
                      "such a wiring, which the Status names; with one on a base the letter waits for a planner's "
                      "word"),
        classes_complete=("a class is given only where every read it names is on hand (megamat on the wirings it "
                          "reads, the APL16 input on all eight for both arms); before that it reads 'not read'"),
        fall_intervals=("'an adaptation gives the flies' fall' reads E173's 90 % interval over resampled flies at "
                        "the stage's criterion, as locked (E173's ruling on its P13 left this to E175's lock); "
                        "four claw flies give 35 distinct resamples and five bouton flies 126, so beside it the "
                        "number of wirings inside the range of the flies' own late over early; a count of 5 or 6 "
                        "of 8 at either stage is a near-tie; a wiring whose early, late and record windows keep "
                        "different numbers of regions is 'not read'"),
        e173_letter=("E175's reads, classes and letter do not depend on E173's letter; under E173's (c), or a "
                     "near-tie of it, every statement of E175's note about a stage's error keeps the window of "
                     "record, the by-window table stays a description in the results, and 'gives the flies' fall' "
                     "is still read, since it reads the response rate's fall and not the step; the note then says "
                     "that the flies' step does not grow with the fall"),
        twins=("the fitted model's 0.5 s twin on the S wirings is its fit's best evaluation, held within 0.5 % of "
               "its targets, where every other twin is a read held exactly; 'the pulse moves a stage' is given on "
               "the eight wirings, as locked, and on T's four beside (3 of 4); a class that differs between them "
               "is a near-tie; the score records whether the fit's best point is the lock's point"),
        kernel=("the megamat somata through E82's kernel go beside in the megamat table (the lock's kernel and "
                "window, 2.0 to 8.1 s, the APL16 flies'; megamat's soma flies were read over 2.0 to 8.0 s); a "
                "description, in no class; the entry asks for it and the score had it for the APL effect only"),
        part_i=("part I's record of 2026-12-10 12:46 stands: exact on the eight wirings and on E90's 2 s run; it "
                "ran at 11f6a15 with one uncommitted change, which its provenance holds and which is commit "
                "96cbc91's (the score's 'free' and its test); the read path is not reached"),
        identities_again=("after edits 1 to 3 and before part M or Y, part I is made again through the code as it "
                          "stands and written beside the first files (identity_again_<digest>.csv and .json), "
                          "never over them; a lane refuses without the record of the code it runs (the script, "
                          "the files its read path rests on and olfsysm's build), and the score without the "
                          "record of every code state among the reads; a failure there is an error of the edits "
                          "or of a new build, fixed or posted before any read, and is not (z)"),
        olfsysm=("E176's olfsysm option changes the build: a host that reinstalls olfsysm makes part I again on the "
                 "new build before its next read, or uses the record another host made on that build; reads on "
                 "two builds are both of record only where part I is exact on both"),
        edits_before_reads=("every edit is given now; edits 1 to 3 are committed with their tests before part M or "
                            "Y starts and change nothing that a read simulates or saves; edits 4 to 9, the "
                            "score's, are applied as given before the score is first run; between parts only an "
                            "error is fixed, named in chat.md first, with the first tables kept under a dated "
                            "name"),
        letter=("as coded: the first of (z), (a), (b), (c), with (d) and (e) beside; (z) reads part I made again "
                "for the code that made the reads; beside every letter, the letter with the PN dendrites over 0.5 "
                "to 3 s"),
        near_ties=("a near-tie (rule 5) is a letter that differs with the PN dendrites read over 0.5 to 3 s; a "
                   "deciding count at the need or one under it (6 or 5 of 8 wirings) in 'the pulse moves a stage' "
                   "for a base or in 'gives the flies' fall'; 'the pulse moves a stage' for the fitted model that "
                   "differs between the eight wirings and T's four; 'bounds the late firing' that differs between "
                   "the mean over the wirings and the count of wirings; it is written as one and changes no "
                   "letter, and nothing is run to settle one"),
        e176=("the classes' functions take the wirings they read as an argument (default the eight), so that E176 "
              "reads its own arms on its own wirings; what E176 reads from 'free' and 'bounds the late firing' on "
              "four wirings is for E176's lock"),
        hazard=("the lock records the sha256 of E136's, E139's, E82's and E90's scripts, and E174 runs on two of "
                "them; if one changes before the reads end, part I is made again first, which the record by code "
                "state does"),
        tom_yang=("nothing needs Tom's or Yang's word before part M; two statements go to them: the depletion arms "
                  "run at E82's recovery of 1 s and not at olfsysm's default of 0.2 s, which the entry's realism "
                  "line named; the PN dendrites are read over 0 s to the pulse's end for the lab's first two "
                  "volumes; on a word from either, arms at 0.2 s are data (64 reads for the four), and another PN "
                  "window needs no simulation"),
    ),
)


# ---------------------------------------------------------------------------
# paths, small helpers

def out_dir() -> Path:
    """<shared>/results/E175_flies_pulse_stages/ (created)."""
    d = H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def archive_dir() -> Path:
    """<shared>/data/model_outputs/E175_flies_pulse_stages/."""
    return H.shared_dir() / 'data' / 'model_outputs' / EXPERIMENT


def local_dir(part: str = '') -> Path:
    """outputs/E175_flies_pulse_stages/[<part>/] (created)."""
    d = H.outputs_dir(EXPERIMENT) / part if part else H.outputs_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_dirs(archive: bool = True) -> List[Path]:
    """Where the reads' runs are written and found: outputs/.../read/, then (with `archive`) the archive's read/."""
    return [local_dir('read')] + ([archive_dir() / 'read'] if archive else [])


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def _host() -> str:
    return socket.gethostname().split('.')[0]


def _now() -> str:
    return time.strftime('%Y-%m-%d %H:%M')


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return x.item()
    if isinstance(x, float) and not np.isfinite(x):
        return None
    if isinstance(x, Path):
        return str(x)
    return x


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(_jsonable(obj), indent=1, default=str) + '\n')
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text()) if path.exists() else {}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _commits() -> dict:
    return {k: v for k, v in H.code_commits().items() if not isinstance(v, (dict, list))}


def rss_gb() -> float:
    """This process's resident memory now (GB, /proc/self/status's VmRSS)."""
    try:
        for line in Path('/proc/self/status').read_text().splitlines():
            if line.startswith('VmRSS:'):
                return float(line.split()[1]) / 1024 ** 2
    except OSError:
        pass
    return float('nan')


def peak_rss_gb() -> float:
    """This process's peak resident memory since the last `reset_peak_rss` (GB, /proc/self/status's VmHWM; the
    lifetime peak where that cannot be read)."""
    try:
        for line in Path('/proc/self/status').read_text().splitlines():
            if line.startswith('VmHWM:'):
                return float(line.split()[1]) / 1024 ** 2
    except OSError:
        pass
    return float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) / 1024 ** 2


def reset_peak_rss() -> None:
    """Resets the process's VmHWM to its current RSS where Linux allows it (/proc/self/clear_refs, 5), so that
    `peak_rss_gb` is one read's peak."""
    try:
        Path('/proc/self/clear_refs').write_text('5')
    except OSError:
        pass


def n_responses(responses: pd.DataFrame) -> int:
    return int((responses.to_numpy(dtype=float) > 0.5).sum())


@contextlib.contextmanager
def e136() -> Iterator[object]:
    """E136's module with its measure set to E139's (strength by odor), restored after (E139's `e136`)."""
    from experiments import E139_normalization_ladder as E139
    with E139.e136() as F:
        yield F


def base_z(name: str) -> Dict[str, float]:
    """A base's coordinates in its E136 arm: the family {}; a base with an E139 setting E139's `point_z`; the fitted
    point E136's `fitted_z('A1')` on strength by odor (its classed point)."""
    b = BASES[name]
    if b.setting is not None:
        from experiments import E139_normalization_ladder as E139
        return E139.point_z(*b.setting)
    if b.e136_arm == 'family':
        return {}
    with e136() as F:
        return {k: float(v) for k, v in F.fitted_z(b.e136_arm).items()}


def base_record(name: str, z: Mapping[str, float]) -> dict:
    """A base's record for the lock: its definition, coordinates and their values as factors and kwargs."""
    from experiments import E136_stage_population_fit as F
    b = BASES[name]
    return dict(name=name, e136_arm=b.e136_arm, setting=list(b.setting) if b.setting else None, twin=list(b.twin),
                description=b.description, z={k: float(v) for k, v in z.items()},
                factors={k: float(np.exp(v)) for k, v in z.items()}, pn_kws=F.pn_norm_kws(z))


# ---------------------------------------------------------------------------
# reading a simulation's stages over named windows

def window_means(mp, rv, W: pd.DataFrame, order: np.ndarray, odors: Sequence[str], glomeruli: Sequence[str],
                 stages: Sequence[str], windows: Mapping[str, Tuple[float, float]],
                 claw_reader: Optional[Callable] = None, chunk: int = CLAW_CHUNK) -> Dict[str, pd.DataFrame]:
    """The stage matrices of the last simulation over each named window, as E134's `read_model_stages` reads its one
    window (E90's closed `_windows` of the steps; the PN rates, the boutons after APL's inhibition, the claws' net drive
    by `claw_reader` or E90's `claw_inputs` from the boutons and APL's activity at the step before): per stage of
    `stages` and window name w '<stage>_<w>_win' (units x odors), and 'apl_windows' (odors x window names, APL's mean
    activity). The claws' sums are accumulated over CLAW_CHUNK steps at a time (a reader must act step by step, as
    E90's `claw_inputs` does; one with a `for_run` method is refused), so a window's mean equals a whole-window mean to
    rounding."""
    from experiments import E90_model_stages as E90
    from pyolfsysm.mb_model import get_sim_var
    if claw_reader is not None and hasattr(claw_reader, 'for_run'):
        raise NotImplementedError('a claw reader with per-run state (for_run) is not supported by the window means')
    reader = E90.claw_inputs if claw_reader is None else claw_reader
    t = E90.step_times(mp, rv)
    idx = {w: E90._windows(t, tuple(win))['win'] for w, win in windows.items()}
    for w, ix in idx.items():
        if not len(ix):
            raise RuntimeError(f'the window {w} {windows[w]} has no steps (the simulation ends at {t[-1]:.4f} s)')
        if ix[0] < 1:
            raise RuntimeError(f'the window {w} starts at the simulation\'s first step')
    pn = get_sim_var(rv.pn, 'pn_sims')
    if np.asarray(pn[0]).shape[0] != len(glomeruli):
        raise RuntimeError(f'{np.asarray(pn[0]).shape[0]} PN rows for {len(glomeruli)} glomeruli')
    want_b = 'bouton' in stages or 'claw' in stages
    if want_b:
        btn = get_sim_var(rv.pn, 'bouton_sims')
        inh = get_sim_var(rv.kc, 'inh_sims')
        wk = np.asarray(rv.kc.wAPLKC, dtype=float).ravel()
        Wm = W.to_numpy(dtype=float)
        if btn.shape[1] != W.shape[1] or len(wk) != W.shape[0]:
            raise RuntimeError(f'bouton_sims {btn.shape}, wAPLKC {len(wk)}, wiring {W.shape}')
    else:
        inh = None
    union = np.unique(np.concatenate(list(idx.values())))
    out = {f'{s}_{w}_win': {} for s in stages for w in windows}
    apl = {}
    for j, o in enumerate(odors):
        i = int(order[j])
        P = np.asarray(pn[i])
        for w, ix in idx.items():
            if 'pn' in stages:
                out[f'pn_{w}_win'][o] = P[:, ix].mean(axis=1)
        if want_b:
            Bm = np.asarray(btn[i])
            a = np.asarray(inh[i]).ravel()
            for w, ix in idx.items():
                b = Bm[:, ix]
                if np.isnan(b).any():
                    raise RuntimeError(f'NaN bouton rates in the {w} window')
                if 'bouton' in stages:
                    out[f'bouton_{w}_win'][o] = b.mean(axis=1)
            if 'claw' in stages:
                acc = {w: np.zeros(Wm.shape[0]) for w in windows}
                for k in range(0, len(union), int(chunk)):
                    c = union[k:k + int(chunk)]
                    C = reader(Wm, Bm[:, c], a[c - 1], wk)
                    for w, ix in idx.items():
                        m = np.isin(c, ix, assume_unique=True)
                        if m.any():
                            acc[w] += C[:, m].sum(axis=1)
                for w, ix in idx.items():
                    out[f'claw_{w}_win'][o] = acc[w] / float(len(ix))
            apl[o] = {w: float(a[ix].mean()) for w, ix in idx.items()}
        elif inh is not None:
            apl[o] = {}
    res = {}
    for k, v in out.items():
        st = k.split('_')[0]
        index = (pd.Index(list(glomeruli), name='glomerulus') if st == 'pn' else W.columns if st == 'bouton'
                 else W.index)
        res[k] = pd.DataFrame(v, index=index)
    if apl:
        res['apl_windows'] = pd.DataFrame(apl).T
    return res


def read_window_stages(mp, rv, W: Optional[pd.DataFrame], order: np.ndarray, odors: Sequence[str],
                       glomeruli: Sequence[str], stages: Sequence[str], windows: Mapping[str, Tuple[float, float]],
                       record: Mapping[str, str], claw_reader: Optional[Callable] = None) -> Dict[str, pd.DataFrame]:
    """E134's `read_model_stages` (its '<stage>_win' over the 0.5 s window, '<stage>_pre', '<stage>_pre_settled',
    'apl') with every named window beside ('<stage>_<w>_win', `window_means`; APL's means as columns of 'apl'), then
    each stage's window of record (`record`: stage -> window name; 'apl' for APL's) as its '<stage>_win' (and 'apl''s
    'win' column), so that kcq.stage_readings reads the record by default. Empty `windows` and `record` give E134's
    reading exactly."""
    from experiments import E134_population_baseline as B
    st = B.read_model_stages(mp, rv, W, order, odors, glomeruli, stages, claw_reader=claw_reader)
    if not windows:
        if record:
            raise ValueError('a record needs its windows')
        return st
    ex = window_means(mp, rv, W, order, odors, glomeruli, stages, windows, claw_reader)
    aw = ex.pop('apl_windows', None)
    st.update(ex)
    if aw is not None and 'apl' in st:
        apl = st['apl'].copy()
        for w in aw.columns:
            apl[w] = aw[w].reindex(apl.index).to_numpy()
        st['apl'] = apl
    for s, w in record.items():
        if s == 'apl':
            if 'apl' in st:
                st['apl']['win'] = st['apl'][w].to_numpy()
            continue
        if s in stages:
            st[f'{s}_win'] = st[f'{s}_{w}_win'].copy()
    return st


def run_conditions(built, params: Mapping[str, float], params_off: Mapping[str, float],
                   windows: Mapping[str, Tuple[float, float]], record: Mapping[str, str],
                   claw_reader: Optional[Callable] = None,
                   extra_reader: Optional[Callable] = None) -> Tuple[Dict[str, dict], Dict[str, pd.DataFrame]]:
    """Both conditions of a built model (E134's `Built`) at the given parameters, as E134's `run_stages` runs them,
    with the spike times (`simulate(..., spike_times=True)`, whose counts are the same) and the stages over the named
    windows (`read_window_stages`). `extra_reader(mp, rv, order, odors)` (optional) reads the same simulation another
    way, into the condition's '_extra' (not saved). Returns ({'on', 'off'}: the stage dict with 'responses' and
    'spike_counts'), ({'on', 'off'}: the spike times)."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    from pyolfsysm.mb_model import get_sim_var
    out, spikes = {}, {}
    for c, p in (('on', params), ('off', params_off)):
        r, s, sp = built.sim(dict(p), spike_times=True)
        mp, rv, order = built.vars()
        odors = list(R._abbrev(r.iloc[:0]).columns)
        gl = B.pn_glomeruli(built, int(np.asarray(get_sim_var(rv.pn, 'pn_sims')[0]).shape[0]))
        st = read_window_stages(mp, rv, built.W, order, odors, gl, built.stages, windows, record, claw_reader)
        st.update(responses=r, spike_counts=s)
        if extra_reader is not None:
            st['_extra'] = extra_reader(mp, rv, order, odors)
        out[c], spikes[c] = st, sp
    return out, spikes


def spike_summary(counts: pd.DataFrame, responses: pd.DataFrame, spikes: Optional[pd.DataFrame],
                  pulse: float) -> dict:
    """One condition's spike statistics: the rate, the spike count, the largest counts (E80's `count_stats`: the
    maximum, the 99th percentile and the mean over responding entries, the entries with 10 or more spikes) and, from the
    spike times, the share of spikes later than LATE_AFTER after onset ('late_share'), after the pulse's end
    ('after_pulse_share') and the largest late count of an entry. The spike times must add up to the counts."""
    x = counts.to_numpy(dtype=float)
    resp = x[responses.to_numpy(dtype=float) > 0.5]
    row = dict(rate=float((responses.to_numpy(dtype=float) > 0.5).mean()), n_spikes=int(x.sum()),
               max_count=int(x.max()), p99_count_resp=float(np.percentile(resp, 99)) if resp.size else np.nan,
               mean_count_resp=float(resp.mean()) if resp.size else np.nan, n_count_10plus=int((x >= 10).sum()))
    if spikes is not None:
        if len(spikes) != row['n_spikes']:
            raise RuntimeError(f"{len(spikes)} spike times for {row['n_spikes']} spikes")
        ts = spikes['time_s'].to_numpy(dtype=float)
        late = ts > LATE_AFTER
        n = max(len(ts), 1)
        a = np.zeros(x.shape)
        np.add.at(a, (spikes['kc'].to_numpy()[late], spikes['odor'].to_numpy()[late]), 1.0)
        row.update(late_share=float(late.sum() / n) if len(ts) else np.nan,
                   after_pulse_share=float((ts > float(pulse)).sum() / n) if len(ts) else np.nan,
                   max_late_count=int(a.max()) if a.size else 0, n_late=int(late.sum()))
    return row


# ---------------------------------------------------------------------------
# the read: hold, build, run, save (reusable: an arm is data, `Ctx` names the folders)

@dataclass(frozen=True)
class Ctx:
    """Where and under what a read is recorded: the experiment and script named in its records, `root` (the results
    folder: claims, reads_<host>_<lane>.csv, provenance_read_<host>_<lane>.json), `dirs` (the run folders, first local),
    the lock's sha256, the label of the printed lines and the digest of the code the reads run (`code_state`; each
    read's row records it, and the score asks part I made again for every digest among the reads)."""
    experiment: str
    script: str
    root: Path
    dirs: Tuple[Path, ...]
    lock_sha256: str
    label: str = 'E175'
    code_digest: str = ''


def default_ctx(lock: Mapping, archive: bool = True, code_digest: str = '') -> Ctx:
    return Ctx(EXPERIMENT, SCRIPT, out_dir(), tuple(read_dirs(archive)), str(lock['sha256']), code_digest=code_digest)


def read_tag(pt: ReadPt) -> str:
    """'<arm>_<panel>_<wiring>' (e.g. 'family-dep0.01_megamat_P3')."""
    from experiments import E136_stage_population_fit as F
    if '_' in pt.arm or pt.panel not in F.READ_PANELS or pt.wiring not in F.WIRINGS:
        raise ValueError(f'{pt}')
    return f'{pt.arm}_{pt.panel}_{pt.wiring}'


def parse_tag(tag: str) -> ReadPt:
    arm, panel, wiring = str(tag).split('_')
    pt = ReadPt(arm, panel, wiring)
    read_tag(pt)
    return pt


def targets_of(wiring: str, n_odors: int, counts: Tuple[int, int]) -> Tuple[int, int, float, float]:
    """A hold's targets as E136's `hold_at` takes them, (target_off, target_on, fraction_off, fraction_on), from the
    response counts `counts` ((APL off, APL on)) on the wiring's KCs x `n_odors` odors (part I holds E134's saved runs
    at their own counts)."""
    from experiments import E83_cross_wiring_fit as E83
    size = E83.saved_fit(wiring)['saved']['on'][0].shape[0] * int(n_odors)
    return int(counts[0]), int(counts[1]), counts[0] / size, counts[1] / size


def simulate_read(arm: Arm, panel: str, wiring: str, z: Mapping[str, float], *, pulse: Optional[float] = None,
                  windows: Optional[Mapping[str, Tuple[float, float]]] = None, record: Optional[Mapping[str, str]] = None,
                  counts: Optional[Tuple[int, int]] = None, label: str = 'E175') -> dict:
    """One read without claiming or saving, on E139's read path: E136's `hold_at` of the arm's base (its E136 arm at
    coordinates `z` on the wiring's held megamat point, the breadth held at the lab input's) with the arm's kwargs and
    the pulse's timing passed through (`extra_kws`), both rates held exactly at the panel's operating point (E136's
    `read_targets`; or the response counts `counts`, (APL off, APL on), `targets_of`), then built again at the held parameters (E134's `build_family`) and both conditions
    run with the spike times and every stage over the named windows (`run_conditions`), which must give the hold's
    outputs exactly. `pulse` defaults to the panel's (PULSES), `windows` / `record` to `windows_for`'s.

    Returns dict(out, spikes, hold (hold_rates' dict without its outputs), built, kws, targets, p0, pulse, windows,
    record, seconds, peak_rss_gb)."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    pulse = PULSES[panel] if pulse is None else float(pulse)
    if windows is None or record is None:
        w0, r0 = windows_for(panel, pulse)
        windows = w0 if windows is None else windows
        record = r0 if record is None else record
    b = BASES[arm.base]
    if F.base_arm(b.e136_arm) == 'A1' and F.require_e135()['mode'] != 'search':
        raise RuntimeError("E135's verdict does not leave A1 in its 'search' mode: its normalization is not E139's")
    extra = dict(arm.kwargs(), **timing_kws(pulse))
    t0 = time.time()
    reset_peak_rss()
    targets = None
    if counts is not None:
        from experiments import E134_population_baseline as B_
        targets = targets_of(wiring, B_.panel_input(panel).shape[1], counts)
    h = F.hold_at(b.e136_arm, dict(z), wiring, panel, label=label, extra_kws=extra,
                  **({} if targets is None else dict(targets=targets)))
    hold, kws, orn = h['hold'], h['kws'], h['orn']
    built = B.build_family(wiring, panel, hold['params'], orn=orn, extra_kws=kws or None)
    out, spikes = run_conditions(built, hold['params'], hold['params_off'], windows, record,
                                 claw_reader=F.claw_reader_of(F.base_arm(b.e136_arm)))
    for c in R.CONDITIONS:
        if B._differ(out[c]['spike_counts'], hold[c][1]) or B._differ(out[c]['responses'], hold[c][0]):
            raise RuntimeError(f"{arm.name} {panel} {wiring} {c}: the run differs from the hold's outputs")
    return dict(out=out, spikes=spikes, hold={k: v for k, v in hold.items() if k not in ('on', 'off')}, built=built,
                kws=kws, targets=tuple(h['targets']), p0=h['p0'], pulse=pulse, windows=dict(windows),
                record=dict(record), seconds=round(time.time() - t0, 1), peak_rss_gb=round(peak_rss_gb(), 2))


def _put(path: Path, write) -> None:
    tmp = path.with_name(f'.{path.name}.{os.getpid()}.tmp')
    write(tmp)
    os.replace(tmp, path)


def save_spike_times(tag: str, spikes: Mapping[str, pd.DataFrame], dirs: Sequence[Path]) -> List[Path]:
    """Each condition's spike times as <tag>_<on|acute_off>_spike_times.parquet in each of `dirs` (before the run's
    <tag>_run.json, whose presence says the run is complete)."""
    from kcq import stage_readings as R
    out = []
    for d in dirs:
        d = Path(d)
        d.mkdir(parents=True, exist_ok=True)
        for c, sp in spikes.items():
            p = d / f'{tag}_{R.CONDITION_FILE[c]}_spike_times.parquet'
            _put(p, lambda q, sp=sp: sp.to_parquet(q))
            out.append(p)
    return out


def read_row(pt: ReadPt, arm: Arm, z: Mapping[str, float], rr: Mapping, lane: str, ctx: Ctx) -> dict:
    """A read's row in reads_<host>_<lane>.csv: the read, the arm, its kwargs, coordinates and timing, both conditions'
    absolute parameters ('off_' with APL off), the rates, spike statistics (`spike_summary`) and targets, the hold, the
    seconds and memory, where and when, the commits and `code_digest`, the digest of the code that made it (ctx's,
    `code_state`)."""
    from experiments.E77_input_screen import frame_sha256
    hold, built = rr['hold'], rr['built']
    p, poff = hold['params'], hold['params_off']
    row = dict(tag=read_tag(pt), arm=arm.name, base=arm.base, adaptation=arm.adaptation, panel=pt.panel,
               wiring=pt.wiring, pulse=rr['pulse'], **timing_kws(rr['pulse']),
               **{k: v for k, v in arm.kwargs().items()},
               **{f'z_{k}': float(v) for k, v in z.items()},
               **{k: float(v) for k, v in rr['kws'].items() if k in ('pn_inhadd', 'pn_inhsc')},
               **{k: float(v) for k, v in p.items()}, **{f'off_{k}': float(v) for k, v in poff.items()})
    for c in ('on', 'off'):
        s = spike_summary(rr['out'][c]['spike_counts'], rr['out'][c]['responses'], rr['spikes'][c], rr['pulse'])
        row.update({f'{k}_{c}': v for k, v in s.items()})
    t_off, t_on, f_off, f_on = rr['targets']
    row.update(target_on=t_on, target_off=t_off, frac_on_target=f_on, frac_off_target=f_off,
               thr_factor=hold['thr_factor'], apl_factor=hold['apl_factor'], at_bound_thr=hold['at_bound_thr'],
               at_bound_apl=hold['at_bound_apl'], hold_n_sims=hold['n_sims'], seconds=rr['seconds'],
               peak_rss_gb=rr['peak_rss_gb'], host=_host(), lane=lane, time=_now(),
               threads=os.environ.get('OMP_NUM_THREADS'), input_sha256=frame_sha256(built.orn),
               lock_sha256=ctx.lock_sha256, code_digest=ctx.code_digest, **_commits())
    return row


def save_read(pt: ReadPt, arm: Arm, z: Mapping[str, float], rr: Mapping, lane: str, ctx: Ctx) -> dict:
    """A read's run saved in each of ctx.dirs (the spike times, then E134's step-3 layout with every named window,
    <tag>_run.json last), its row in <root>/reads_<host>_<lane>.csv and its provenance (H.model_provenance) in
    <root>/provenance_read_<host>_<lane>.json. Returns the row."""
    from experiments import E134_population_baseline as B
    from experiments import E136_stage_population_fit as F
    from kcq import stage_readings as R
    tag = read_tag(pt)
    built, hold = rr['built'], rr['hold']
    info = dict(model=B.FAMILY, wiring=pt.wiring, panel=pt.panel, reading='read', arm=arm.name, base=arm.base,
                adaptation=arm.adaptation, arm_kws=arm.kwargs(), e136_arm=BASES[arm.base].e136_arm, z=dict(z),
                params=hold['params'], params_off=hold['params_off'], pulse=rr['pulse'], timing=timing_kws(rr['pulse']),
                windows={k: list(v) for k, v in rr['windows'].items()}, record=dict(rr['record']),
                model_kws={k: (v if np.isscalar(v) else str(v)) for k, v in rr['kws'].items()},
                hold={k: v for k, v in hold.items() if k not in ('params', 'params_off', 'history', 'breadth')},
                experiment=ctx.experiment, lock_sha256=ctx.lock_sha256, tag=tag, host=_host(), time=_now())
    conds = {c: {k: v for k, v in st.items() if not k.startswith('_')} for c, st in rr['out'].items()}
    save_spike_times(tag, rr['spikes'], ctx.dirs)
    R.save_step3_run(tag, conds, built.meta, built.orn, info, ctx.dirs)
    row = read_row(pt, arm, z, rr, lane, ctx)
    F._append_row(ctx.root / f'reads_{_host()}_{lane}.csv', row)
    prov_path = ctx.root / f'provenance_read_{_host()}_{lane}.json'
    prov = _read_json(prov_path) or dict(part='read', lane=lane, script=ctx.script, points={})
    prov['points'][tag] = dict(info={k: v for k, v in built.info.items() if not str(k).startswith('_')},
                               params=hold['params'], params_off=hold['params_off'], arm_kws=arm.kwargs(),
                               timing=timing_kws(rr['pulse']), model=H.model_provenance(orn_deltas=built.orn))
    _write_json(prov_path, prov)
    return row


def reads_table(root: Optional[Path] = None) -> pd.DataFrame:
    """Every lane's reads_<host>_<lane>.csv in `root` (default out_dir()), the last row per tag (floats parsed
    round-trip, so as written)."""
    root = out_dir() if root is None else Path(root)
    fs = [pd.read_csv(f, dtype={'code_digest': str}, float_precision='round_trip')
          for f in sorted(root.glob('reads_*.csv'))]
    if not fs:
        return pd.DataFrame(columns=['tag'])
    return pd.concat(fs, ignore_index=True, sort=False).drop_duplicates('tag', keep='last').reset_index(drop=True)


def read(pt: ReadPt, lane: str, ctx: Ctx, z: Mapping[str, float], arm: Optional[Arm] = None, reclaim: bool = False,
         done: Optional[set] = None, log=print) -> Optional[dict]:
    """One read, claimed by mkdir of <ctx.root>/claims/<tag>/ (None if done or claimed elsewhere; the claim released
    on failure): `simulate_read` at the arm's base coordinates `z`, then `save_read`. `arm` defaults to ARM_BY_NAME's."""
    from experiments import E134_population_baseline as B
    tag = read_tag(pt)
    arm = ARM_BY_NAME[pt.arm] if arm is None else arm
    if done is not None and tag in done:
        return None
    if not B.claim(tag, lane, reclaim, root=ctx.root):
        log(f'{ctx.label} {tag}: claimed by another process, skipped')
        return None
    try:
        rr = simulate_read(arm, pt.panel, pt.wiring, z, label=f'{ctx.label} {tag}')
        row = save_read(pt, arm, z, rr, lane, ctx)
        log(f"{ctx.label} read {tag}: {row['seconds']:.0f} s, peak {row['peak_rss_gb']} GB, hold "
            f"{row['hold_n_sims']} simulations, {_now()}")
        del rr
        gc.collect()
        return row
    except BaseException:
        B.release(tag, root=ctx.root)
        raise


# ---------------------------------------------------------------------------
# the saved reads

def run_dir(tag: str, dirs: Optional[Sequence[Path]] = None) -> Optional[Path]:
    """The first of `dirs` (default read_dirs()) holding <tag>_run.json."""
    for d in (read_dirs() if dirs is None else dirs):
        if (Path(d) / f'{tag}_run.json').exists():
            return Path(d)
    return None


def load_read_run(tag: str, dirs: Optional[Sequence[Path]] = None, windows: bool = True):
    """A saved read (kcq.stage_readings' `load_step3_run`, the settled pre-odor means in place) with, where
    `windows`, every named window its run.json lists ('<stage>_<w>_win'); None if not saved."""
    from kcq import stage_readings as R
    d = run_dir(tag, dirs)
    if d is None:
        return None
    run = R.load_step3_run(tag, dirs=[d])
    if windows:
        names = list((run.info or {}).get('windows') or {})
        for c in R.CONDITIONS:
            st = run.conditions[c]
            for s in R.STAGE_FILES:
                for w in names:
                    f = d / f'{tag}_{R.CONDITION_FILE[c]}_{s}_{w}_win.parquet'
                    if f.exists():
                        st[f'{s}_{w}_win'] = R._abbrev(pd.read_parquet(f))
                        run.files.append(R.file_record(f))
    return run


def load_spike_times(tag: str, dirs: Optional[Sequence[Path]] = None) -> Optional[Dict[str, pd.DataFrame]]:
    """A saved read's spike times ({'on', 'off'}), None if not saved."""
    from kcq import stage_readings as R
    d = run_dir(tag, dirs)
    if d is None:
        return None
    fs = {c: d / f'{tag}_{R.CONDITION_FILE[c]}_spike_times.parquet' for c in R.CONDITIONS}
    if not all(f.exists() for f in fs.values()):
        return None
    return {c: pd.read_parquet(f) for c, f in fs.items()}


def window_view(run, window: str, stages: Sequence[str] = ('bouton', 'claw')):
    """A saved read with the window `window` of `stages` as their '<stage>_win', so that kcq.stage_readings reads that
    window: by default the boutons' and claws' (the PN dendrites stay at their record, the lab's window; the somata
    are the counts); with stages=('pn',) the PN dendrites' only, the other stages as of record (the rulings' edit 5)."""
    conds = {}
    for c, st in run.conditions.items():
        st2 = dict(st)
        for s in stages:
            k = f'{s}_{window}_win'
            if k not in st:
                raise KeyError(f'{run.tag} {c}: no {k}')
            st2[f'{s}_win'] = st[k]
        conds[c] = st2
    return dataclasses.replace(run, conditions=conds, info=dict(run.info or {}, window_read=window))


def kernel_view(run, spikes: Mapping[str, pd.DataFrame]):
    """A saved read whose somata are its spike counts through E82's indicator kernel over the flies' soma window
    (`kcq.harness.kernel_weighted_counts`, SOMA_KERNEL, SOMA_KERNEL_WINDOW; the responses, two or more spikes, kept)."""
    conds = {}
    for c, st in run.conditions.items():
        sc = st['spike_counts']
        st2 = dict(st)
        st2['spike_counts'] = H.kernel_weighted_counts(spikes[c], sc.index, sc.columns, SOMA_KERNEL[0], SOMA_KERNEL[1],
                                                        window=SOMA_KERNEL_WINDOW)
        conds[c] = st2
    return dataclasses.replace(run, conditions=conds, info=dict(run.info or {}, soma_reading='kernel'))


# ---------------------------------------------------------------------------
# the lock

def _lock_sha(rec: Mapping) -> str:
    body = {k: v for k, v in rec.items() if k not in ('sha256', 'time', 'host')}
    return hashlib.sha256(json.dumps(_jsonable(body), sort_keys=True).encode()).hexdigest()


def _file_entry(path: Path) -> dict:
    path = Path(path)
    rel = str(path.relative_to(H.HERE)) if str(path).startswith(str(H.HERE)) else str(path)
    return dict(path=rel, sha256=_sha256_file(path) if path.exists() else None)


def arms_table() -> List[dict]:
    """The arms as the lock records them."""
    return [dict(name=a.name, base=a.base, adaptation=a.adaptation, kws=a.kwargs(), description=a.description)
            for a in ARMS]


def planned_reads(part: str, arms: Optional[Sequence[str]] = None) -> List[ReadPt]:
    """A part's reads in a forward lane's order: per wiring group (T first, then S), per arm (ARMS' order, or `arms`),
    per panel of PART_PANELS, the group's wirings."""
    from experiments import E136_stage_population_fit as F
    if part not in PART_PANELS:
        raise ValueError(f'{part=}')
    names = [a.name for a in ARMS] if arms is None else list(arms)
    pts = []
    for group in (F.T_WIRINGS, F.S_WIRINGS):
        for a in names:
            for p in PART_PANELS[part]:
                pts += [ReadPt(a, p, w) for w in group]
    return pts


def lock_contents(log=print) -> dict:
    """The lock: the definitions (windows, pulses, bases with their coordinates, adaptations, arms, the hold, the
    reads), the classes with step 0's level, the outcomes, the realism and concentration notes, OPEN_POINTS, step 0's
    files with their sha256 and the saved runs and scripts the reads rest on. Needs step 0 (step0.json)."""
    from experiments import E136_stage_population_fit as F
    s0p = out_dir() / 'step0.json'
    s0 = _read_json(s0p)
    if not s0:
        raise RuntimeError('step 0 is not run (step0.json): the lock names its level from it')
    zs = {b: base_z(b) for b in BASES}
    files = {n: _file_entry(out_dir() / n) for n in ('step0.json', 'step0_spikes.csv', 'step0_stages.csv')}
    rec = dict(
        experiment=EXPERIMENT, part='lock', script=SCRIPT, entry=ENTRY, canonical_name=CANONICAL_NAME,
        commits=_commits(),
        windows=dict(e173=dict(E173_WINDOWS), e173_source=E173_WINDOWS_SOURCE, record=RECORD,
                     pulse_window=dict(name=PULSE_WINDOW_NAME, start=PULSE_WINDOW_START,
                                       note="E90's B5 window (0.5 to 2.0 s) at the APL16 input's 2 s pulse"),
                     pn_lab=dict(name=LAB, window=list(PN_LAB_WINDOW), note=PN_LAB_WINDOW_NOTE),
                     e173_lock_check=e173_lock_check(),
                     by_panel={p: dict(zip(('windows', 'record'), windows_for(p))) for p in PULSES},
                     model_windows="closed intervals of the model's steps (E90's _windows), odor onset at 0 s",
                     somata=dict(counts="the run's spike counts over the whole simulation (to 0.25 s after the pulse)",
                                 kernel=list(SOMA_KERNEL), kernel_window=list(SOMA_KERNEL_WINDOW),
                                 kernel_source="E82_flies_protocol's PRIMARY and WINDOW (beside the counts)"),
                     late_after=LATE_AFTER),
        pulses=dict(PULSES), tail=TAIL, identity_pulse=IDENTITY_PULSE,
        bases={b: base_record(b, zs[b]) for b in BASES},
        adaptations={a.name: dict(kws=a.kwargs(), source=a.source, description=a.description)
                     for a in ADAPTATIONS.values()},
        adapted_bases=list(ADAPTED_BASES), arms=arms_table(),
        hold=dict(form=("E139's hold: E136's hold_at of the base's E136 arm on the wiring's held megamat point, both "
                        "rates held exactly (E77's hold_rates: the threshold with APL off, then the tied APL scales) at "
                        "E136's read_targets, at the pulse"),
                  targets=dict(megamat="E134's held_targets (APL on 0.0915; APL off by the wiring's own ratio)",
                               apl16="the wiring's own fit's two counts",
                               validation2="the lock's rate of its flies with the wiring's own ratio",
                               mixtures="E134's held mixture rate with the wiring's own ratio"),
                  breadth="held at the lab input's at the 0.5 s pulse (E83's wiring_parts)",
                  apl_bracket=list(F.HOLD_RANGE)),
        reads=dict(parts={k: list(v) for k, v in PART_PANELS.items()},
                   counts=dict(M=len(planned_reads('M')), Y=len(planned_reads('Y')),
                               P=f'up to {(P_MAX_ARMS + 1) * len(PART_PANELS["P"]) * len(F.WIRINGS)}'),
                   order='per wiring group (T first, then S), per arm, per panel, the group\'s wirings',
                   tag='<arm>_<panel>_<wiring>', claims='results/E175_flies_pulse_stages/claims/<tag>/claim.json',
                   p_max_arms=P_MAX_ARMS),
        wirings=dict(S=list(F.S_WIRINGS), T=list(F.T_WIRINGS)),
        classes=dict(
            pulse_moves_a_stage=dict(text=("a stage's strength error differs from its 0.5 s value by more than the "
                                           "stage's spread on 6 of 8 wirings, with one sign; megamat's stage error by "
                                           "more than 0.020"), min_wirings=MOVE_MIN_WIRINGS, bar=STAGE_ERROR_BAR,
                                     spread="the SD over the family's eight wirings at 0.5 s against the held-out half",
                                     half='held'),
            fall_stands=dict(text=("E139's 'improves' for the two settings with the weaker normalization against the "
                                   "family, all at the pulse"), settings=['calyx1000', 'fitted'], reference='family'),
            adaptation_gives_the_fall=dict(text=("the model's response rate late over early lies inside the flies' "
                                                 "intervals of E173 at the boutons and at the claws, on 6 of 8 wirings"),
                                           windows=list(FALL_WINDOWS), stages=list(FALL_STAGES),
                                           min_wirings=FALL_MIN_WIRINGS,
                                           reading=("each window read through the curve set on the window of record "
                                                    "(APL on, all flies), at the stage's criterion")),
            adaptation_is_free=dict(text=("megamat's stage error at the pulse within 0.020 of its base's, no stage worse "
                                          "by more than its spread, and the bands kept at the 2 s pulse"), bar=FREE_BAR),
            bounds_the_late_firing=dict(text=("with APL off at the 2 s pulse, the share of spikes later than 0.5 s is "
                                              "under half its base's, and the largest count is under the level"),
                                        factor=LATE_SHARE_FACTOR, level_rule=BOUND_LEVEL_RULE,
                                        level=s0.get('bound_level'),
                                        family_late_share_2s_off=s0.get('late_share_2s_off'),
                                        family_max_count_05s_off=s0.get('max_count_05s_off'))),
        outcomes=OUTCOMES, outcome_order=['z', 'a', 'b', 'c'], outcomes_beside=['d', 'e'],
        realism=("Reported, not optimized. The four bands at the 2 s pulse, with any flag posted. The largest spike "
                 "counts at both pulses. An adaptation that lasts 3 s has to be defended, and so do the depletion's "
                 "release probability and its recovery. Nothing is chosen."),
        concentrations=dict(megamat='10^-3', apl16=H.APPROX_CONC_NOTE),
        open_points=[dict(p) for p in OPEN_POINTS],
        step0=dict(files=files, summary={k: v for k, v in s0.items() if k not in ('provenance',)}),
        rests_on=dict(e134_lock=_file_entry(H.HERE / 'experiments' / 'E134_lock.json'),
                      e136_script=_file_entry(H.HERE / 'experiments' / 'E136_stage_population_fit.py'),
                      e139_script=_file_entry(H.HERE / 'experiments' / 'E139_normalization_ladder.py'),
                      e82_script=_file_entry(H.HERE / 'experiments' / 'E82_protocol_runs.py'),
                      e90_script=_file_entry(H.HERE / 'experiments' / 'E90_model_stages.py'),
                      e173_lock=_file_entry(H.HERE / 'experiments' / 'E173_lock.json')),
        host=_host(), time=_now())
    rec = json.loads(json.dumps(_jsonable(rec), default=str))
    rec['sha256'] = _lock_sha(rec)
    return rec


def stats_written() -> List[str]:
    """Any read or score of this experiment already in results/ (the lock comes before them)."""
    found = []
    for pat in ('identity*', 'reads_*', 'score*', 'classes.json'):
        found += [str(p) for p in out_dir().glob(pat)]
    return sorted(found)


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../lock.json and experiments/E175_lock.json, the same bytes, 'sha256' of its contents);
    refuses a different existing lock, or any read or score written before it. Then commit the copy."""
    rec = lock_contents(log=log)
    old_p = LOCK_COPY if LOCK_COPY.exists() else (lock_path() if lock_path().exists() else None)
    if old_p is not None:
        old = json.loads(old_p.read_text())
        if old.get('sha256') == rec['sha256']:
            log(f'{old_p} exists with these contents: not rewritten')
            return old
        raise RuntimeError(f'{old_p} exists and differs: the lock is not rewritten')
    found = stats_written()
    if found:
        raise PermissionError(f'reads or scores exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(rec, indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    tmp = lock_path().with_name(f'.{LOCK_NAME}.{_host()}.{os.getpid()}.tmp')
    tmp.write_text(txt)
    os.replace(tmp, lock_path())
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before part I')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's windows, pulses, arms, classes' numbers and open points are the lock's (ValueError otherwise)."""
    bad = []
    w = lock.get('windows') or {}
    if {k: tuple(v) for k, v in (w.get('e173') or {}).items()} != E173_WINDOWS:
        bad.append('windows')
    if tuple((w.get('pn_lab') or {}).get('window') or ()) != PN_LAB_WINDOW:
        bad.append('the PN window')
    if dict(lock.get('pulses') or {}) != PULSES:
        bad.append('pulses')
    if lock.get('arms') != json.loads(json.dumps(_jsonable(arms_table()))):
        bad.append('arms')
    c = lock.get('classes') or {}
    if ((c.get('pulse_moves_a_stage') or {}).get('min_wirings') != MOVE_MIN_WIRINGS
            or (c.get('pulse_moves_a_stage') or {}).get('bar') != STAGE_ERROR_BAR
            or (c.get('adaptation_is_free') or {}).get('bar') != FREE_BAR
            or (c.get('bounds_the_late_firing') or {}).get('factor') != LATE_SHARE_FACTOR):
        bad.append('the classes')
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from the lock's: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its sha256
    its contents'; with `check` the code's constants the lock's. PermissionError before; ValueError for a changed
    constant or sha256."""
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
    if lock.get('sha256') != _lock_sha(lock):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if check:
        check_lock_constants(lock)
    return lock


def lock_z(lock: Mapping, base: str) -> Dict[str, float]:
    """A base's coordinates as the lock records them."""
    return {k: float(v) for k, v in lock['bases'][base]['z'].items()}


def e173_lock_check(path: Optional[Path] = None) -> dict:
    """E173_WINDOWS against E173's committed lock (experiments/E173_lock.json), where it exists: the first mapping in it
    whose keys include 'early', 'mid' and 'late', each a (start, end) pair or a mapping with one under 'seconds' (E173's
    lock's form, 1b4f353), is read as its windows. Returns dict(status: 'absent', 'no windows found', 'agree' or
    'differ', and the windows read)."""
    path = H.HERE / 'experiments' / 'E173_lock.json' if path is None else Path(path)
    shown = _file_entry(path)['path']
    if not path.exists():
        return dict(status='absent', path=shown)
    found = []

    def pair(v):
        v = v.get('seconds') if isinstance(v, dict) else v
        return tuple(float(t) for t in v) if isinstance(v, (list, tuple)) and len(v) == 2 else None

    def walk(x, at):
        if isinstance(x, dict):
            if {'early', 'mid', 'late'} <= set(x) and all(pair(x[k]) is not None for k in ('early', 'mid', 'late')):
                found.append((at, x))
            for k, v in x.items():
                walk(v, f'{at}/{k}')
        elif isinstance(x, list):
            for i, v in enumerate(x):
                walk(v, f'{at}[{i}]')

    walk(json.loads(path.read_text()), '')
    if not found:
        return dict(status='no windows found', path=shown)
    at, win = found[0]
    theirs = {k: pair(v) for k, v in win.items() if pair(v) is not None}
    differ = {k: [list(E173_WINDOWS[k]), list(theirs[k])] for k in E173_WINDOWS if k in theirs
              and not np.allclose(E173_WINDOWS[k], theirs[k])}
    missing = [k for k in E173_WINDOWS if k not in theirs]
    return dict(status='differ' if differ else 'agree', path=shown, sha256=_sha256_file(path), at=at, differ=differ,
                missing=missing,
                theirs={k: list(v) for k, v in theirs.items()})


# ---------------------------------------------------------------------------
# step 0 (no simulation): E90's and E82's saved 2 s runs beside their 0.5 s twins

E82_EXPERIMENT = 'E82_flies_protocol'
# the family's four wirings in E82 (population 'b2'): wiring -> (the 0.5 s identity point, the 2 s re-held point)
STEP0_E82: Dict[str, Tuple[str, str]] = {'real': ('I_B1_C2', 'B1_C2'), 'P1': ('I_B1_P1_b2', 'B1_P1_b2'),
                                         'P2': ('I_B1_P2_b2', 'B1_P2_b2'), 'M1': ('I_B1_M1_b2', 'B1_M1_b2')}
# E90's saved runs of the real wiring: (part, tag, pulse); B5 is E82's B1_C2 point with its stages over 0.5 to 2.0 s
STEP0_E90: Tuple[Tuple[str, str, float], ...] = (('B', 'real', 0.5), ('B5', 'real_pulse2', 2.0))


def e82_dirs() -> List[Path]:
    return [H.HERE / 'outputs' / E82_EXPERIMENT / 'runs',
            H.shared_dir() / 'data' / 'model_outputs' / E82_EXPERIMENT / 'runs']


def load_e82_point(pid: str) -> Tuple[Dict[str, tuple], Dict[str, pd.DataFrame], List[dict]]:
    """E82's saved point ({'on', 'off'}: (responses, spike counts)), its spike times and the files' records (local
    outputs, else the archive)."""
    from kcq import stage_readings as R
    for d in e82_dirs():
        fs = {(c, k): d / f'{pid}_{R.CONDITION_FILE[c]}_{k}.parquet' for c in R.CONDITIONS
              for k in ('responses', 'spike_counts', 'spike_times')}
        if all(f.exists() for f in fs.values()):
            x = {k: pd.read_parquet(f) for k, f in fs.items()}
            return ({c: (x[(c, 'responses')], x[(c, 'spike_counts')]) for c in R.CONDITIONS},
                    {c: x[(c, 'spike_times')] for c in R.CONDITIONS}, [R.file_record(f) for f in fs.values()])
    raise FileNotFoundError(f"E82's saved {pid} not found in {[str(d) for d in e82_dirs()]}")


def e82_soma_run(pid: str, wiring: str, o: Mapping[str, tuple], files: List[dict]):
    """An E82 point as a somata-only run of kcq.stage_readings (on the lab's APL16 input)."""
    from kcq import stage_readings as R
    return R.SavedRun(source='E82:B', tag=pid, model='C2', wiring=wiring, input_panel='apl16',
                      conditions={c: dict(responses=o[c][0], spike_counts=o[c][1]) for c in R.CONDITIONS},
                      orn=R._abbrev(H.apl16_orn_deltas()), files=files, settled=True, info=dict(point=pid))


def bound_level(spike_rows: pd.DataFrame) -> int:
    """BOUND_LEVEL_RULE on step 0's spike rows: the largest APL-off count of E82's four 0.5 s points."""
    x = spike_rows[(spike_rows.source == 'E82') & (spike_rows.pulse == IDENTITY_PULSE) & (spike_rows.condition == 'off')]
    if set(x.wiring) != set(STEP0_E82):
        raise RuntimeError(f"step 0 lacks E82's 0.5 s points on {sorted(set(STEP0_E82) - set(x.wiring))}")
    return int(x.max_count.max())


def part_step0(log=print) -> dict:
    """Step 0 (no simulation): E82's saved runs of the family's four wirings at the 2 s pulse beside their 0.5 s twins
    (the late share of spikes, the largest counts: step0_spikes.csv; their somata read as E134 reads a run, E134's
    `score_family` with the four wirings as flies, on the APL16 panel's 16 odors and megamat's 12) and E90's saved 2 s
    run of the real wiring (B5, E82's B1_C2 point, its stages over 0.5 to 2.0 s) beside its 0.5 s twin (E90's part B
    'real'), every stage read so (step0_stages.csv); step0.json: the family's late shares and largest counts by wiring
    and pulse, the level of "bounds the late firing" by BOUND_LEVEL_RULE, and whether E90's B5 counts are E82's
    B1_C2's."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    t0 = time.time()
    lock134 = R.require_lock()
    flies = R.FlyCache()
    srows, stage_rows, files = [], [], []
    e82 = {}
    for w, pids in STEP0_E82.items():
        for pid, pulse in zip(pids, (IDENTITY_PULSE, PULSES['apl16'])):
            o, sp, fr = load_e82_point(pid)
            files += fr
            e82[pid] = (w, pulse, o, fr)
            for c in R.CONDITIONS:
                srows.append(dict(source='E82', point=pid, wiring=w, pulse=pulse, condition=c,
                                  **spike_summary(o[c][1], o[c][0], sp[c], pulse)))
    for pulse in (IDENTITY_PULSE, PULSES['apl16']):
        runs = [e82_soma_run(pid, w, o, fr) for pid, (w, p, o, fr) in e82.items() if p == pulse]
        fam = R.read_family(runs, stages=['kc_soma'], lock=lock134, flies=flies)
        sc = B.score_family(fam, R.DEFAULT_READINGS['kc_soma'].name, flies)
        if len(sc):
            sc.insert(0, 'source', 'E82')
            sc.insert(1, 'pulse', pulse)
            stage_rows.append(sc)
        log(f'step0 E82 somata at {pulse:g} s read ({time.time() - t0:.0f} s)')
    e90 = {}
    for part, tag, pulse in STEP0_E90:
        run = R.load_e90_run(tag, part)
        files += run.files
        e90[part] = run
        for c in R.CONDITIONS:
            st = run.conditions[c]
            srows.append(dict(source='E90', point=f'{part}:{tag}', wiring='real', pulse=pulse, condition=c,
                              **spike_summary(st['spike_counts'], st['responses'], None, pulse)))
        fam = R.read_family([run], lock=lock134, flies=flies)
        sc = B.score_family(fam, 'default', flies)
        if len(sc):
            sc.insert(0, 'source', 'E90')
            sc.insert(1, 'pulse', pulse)
            stage_rows.append(sc)
        log(f'step0 E90 {part}:{tag} read ({time.time() - t0:.0f} s)')
    b5_vs_e82 = {}
    o82 = e82['B1_C2'][2]
    for c in R.CONDITIONS:
        st = e90['B5'].conditions[c]
        b5_vs_e82[f'{c}_counts_differ'] = B._differ(R._abbrev(st['spike_counts']), R._abbrev(o82[c][1]))
        b5_vs_e82[f'{c}_responses_differ'] = B._differ(R._abbrev(st['responses']), R._abbrev(o82[c][0]))
    spikes = pd.DataFrame(srows)
    stages = pd.concat(stage_rows, ignore_index=True) if stage_rows else pd.DataFrame()
    spikes.to_csv(out_dir() / 'step0_spikes.csv', index=False)
    stages.to_csv(out_dir() / 'step0_stages.csv', index=False)
    x = spikes[spikes.source == 'E82']

    def by_wiring(pulse, cond, col):
        y = x[(x.pulse == pulse) & (x.condition == cond)].set_index('wiring')[col]
        return {w: (float(y[w]) if col.endswith('share') else int(y[w])) for w in STEP0_E82}

    summary = dict(
        late_share_2s_off=by_wiring(PULSES['apl16'], 'off', 'late_share'),
        late_share_2s_on=by_wiring(PULSES['apl16'], 'on', 'late_share'),
        late_share_05s_off=by_wiring(IDENTITY_PULSE, 'off', 'late_share'),
        late_share_05s_on=by_wiring(IDENTITY_PULSE, 'on', 'late_share'),
        max_count_2s_off=by_wiring(PULSES['apl16'], 'off', 'max_count'),
        max_count_2s_on=by_wiring(PULSES['apl16'], 'on', 'max_count'),
        max_count_05s_off=by_wiring(IDENTITY_PULSE, 'off', 'max_count'),
        max_count_05s_on=by_wiring(IDENTITY_PULSE, 'on', 'max_count'),
        bound_level=bound_level(spikes), bound_level_rule=BOUND_LEVEL_RULE, late_after=LATE_AFTER,
        e90_b5_is_e82_b1_c2=dict(b5_vs_e82, exact=all(v == 0 for v in b5_vs_e82.values())),
        e82_points=dict(STEP0_E82), e90_runs=[list(r) for r in STEP0_E90])
    _write_json(out_dir() / 'step0.json', dict(summary, host=_host(), time=_now(), seconds=round(time.time() - t0, 1)))
    _write_json(out_dir() / 'provenance_step0.json', dict(
        part='step0', script=SCRIPT, files=files, e134_lock_sha256=lock134.get('sha256'), host=_host(), time=_now(),
        **_commits()))
    log(f"step0: the level of 'bounds the late firing' {summary['bound_level']} ({time.time() - t0:.0f} s)")
    return summary


# ---------------------------------------------------------------------------
# part I: the identities

# the code a read rests on (the rulings' edit 2): the script, the lock's `rests_on` files, and the read path's modules
# beside them; `code_state` hashes them with olfsysm's build, and part I is made again for each state of them
CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E134_lock.json', 'experiments/E136_stage_population_fit.py',
    'experiments/E139_normalization_ladder.py', 'experiments/E82_protocol_runs.py', 'experiments/E90_model_stages.py',
    'experiments/E173_lock.json', 'experiments/E134_population_baseline.py', 'experiments/E77_input_screen.py',
    'experiments/E83_cross_wiring_fit.py', 'kcq/stage_readings.py')
# part I's first files (2026-12-10 12:46; they stand, and part I made again is written beside them, never over them)
IDENTITY_FIRST: Tuple[str, ...] = ('identity.csv', 'identity.json', 'provenance_identity.json')
IDENTITY_AGAIN = 'identity_again'


def olfsysm_source_sha256() -> str:
    """The installed olfsysm build's `source_sha256` (over its compiled C++ sources and headers), as
    `H.model_provenance` records it (its olfsysm 'build'); RuntimeError for a build that records none."""
    from pyolfsysm.mb_model import olfsysm_build_info
    s = str(olfsysm_build_info().get('source_sha256') or '')
    if not s:
        raise RuntimeError('the installed olfsysm records no source_sha256 (a build before build provenance)')
    return s


def code_state(files: Optional[Sequence[str]] = None, root: Optional[Path] = None,
               build_sha256: Optional[str] = None) -> dict:
    """The state of the code a read runs: the sha256 of each of `files` (default CODE_FILES, paths relative to `root`,
    default the repository) as they stand, olfsysm's build (`olfsysm_source_sha256`, or `build_sha256`) and `digest`,
    the sha256 of those in a fixed order (the files' order, then the build)."""
    root = H.HERE if root is None else Path(root)
    files = tuple(CODE_FILES if files is None else files)
    sha = {f: _sha256_file(root / f) for f in files}
    build = olfsysm_source_sha256() if build_sha256 is None else str(build_sha256)
    pairs = [[f, sha[f]] for f in files] + [['olfsysm source_sha256', build]]
    return dict(files=sha, olfsysm_source_sha256=build,
                digest=hashlib.sha256(json.dumps(pairs).encode()).hexdigest())


def identity_again_paths(digest: str) -> Tuple[Path, Path]:
    """Part I made again for the code state `digest`: (identity_again_<its first 12 characters>.csv, .json)."""
    stem = f'{IDENTITY_AGAIN}_{str(digest)[:12]}'
    return out_dir() / f'{stem}.csv', out_dir() / f'{stem}.json'


def _sha_or_none(p: Path) -> Optional[str]:
    return _sha256_file(p) if Path(p).exists() else None


def _frame_equal(a: pd.DataFrame, b: pd.DataFrame) -> bool:
    return a.shape == b.shape and np.array_equal(a.to_numpy(dtype=float), b.to_numpy(dtype=float), equal_nan=True)


def _rel_diff(a: pd.DataFrame, b: pd.DataFrame) -> float:
    x, y = a.to_numpy(dtype=float), b.to_numpy(dtype=float)
    if x.shape != y.shape:
        return float('inf')
    scale = max(1.0, float(np.nanmax(np.abs(y))) if y.size else 1.0)
    return float(np.nanmax(np.abs(x - y)) / scale) if x.size else 0.0


def identity_e134(wiring: str, log=print) -> List[dict]:
    """Part I (a) on one wiring: the family on the megamat input at the 0.5 s pulse through the new path
    (`simulate_read`, the timing passed at olfsysm's defaults, held at E134's saved run's own counts) against E134's
    held run: 0 differing counts and responses, the hold at factors 1, the stage matrices of E134's window and both
    pre-odor windows equal, the onset window by the chunked sums within WINDOW_TOL of E134's whole-window mean, the
    spike times adding up to the counts."""
    from experiments import E134_population_baseline as B
    from kcq import stage_readings as R
    tag = B.tag_of(B.Point('megamat', 'held', wiring))
    saved = R.load_step3_run(tag, settled=False)
    targets = (n_responses(saved.conditions['off']['responses']), n_responses(saved.conditions['on']['responses']))
    rr = simulate_read(ARM_BY_NAME['family'], 'megamat', wiring, {}, pulse=IDENTITY_PULSE,
                       windows={'onset': E173_WINDOWS['onset']}, record={}, counts=targets,
                       label=f'E175 identity {wiring}')
    rows = []
    base = dict(check='e134_held', wiring=wiring, against=f'E134:step3:{tag}', seconds=rr['seconds'],
                peak_rss_gb=rr['peak_rss_gb'])
    h = rr['hold']
    rows.append(dict(base, item='hold factors', value=f"{h['thr_factor']:.12g} / {h['apl_factor']:.12g}",
                     differ=int(h['thr_factor'] != 1.0) + int(h['apl_factor'] != 1.0)))
    for c in R.CONDITIONS:
        mine, sv = rr['out'][c], saved.conditions[c]
        for k in ('spike_counts', 'responses'):
            rows.append(dict(base, item=f'{c} {k}', differ=B._differ(R._abbrev(mine[k]), R._abbrev(sv[k]))))
        for s in R.STAGE_FILES:
            for x in ('win', 'pre', 'pre_settled'):
                k = f'{s}_{x}'
                ok = k in sv and _frame_equal(R._abbrev(mine[k]), sv[k])
                rows.append(dict(base, item=f'{c} {k}', differ=0 if ok else 1))
            d = _rel_diff(R._abbrev(mine[f'{s}_onset_win']), R._abbrev(mine[f'{s}_win']))
            rows.append(dict(base, item=f'{c} {s} onset window (chunked) vs whole', value=d,
                             differ=int(not d <= WINDOW_TOL)))
        sp = rr['spikes'][c]
        n = int(mine['spike_counts'].to_numpy(dtype=float).sum())
        rows.append(dict(base, item=f'{c} spike times', value=len(sp), differ=int(len(sp) != n)))
    log(f"identity E134 {wiring}: {sum(r['differ'] for r in rows)} differing ({rr['seconds']:.0f} s, peak "
        f"{rr['peak_rss_gb']} GB)")
    del rr
    gc.collect()
    return rows


def identity_e90(log=print) -> List[dict]:
    """Part I (b): E90's 2 s run (B5: E82's B1_C2 point, the real wiring at the APL16 input's 2 s pulse) through the new
    path's build and run (E83's `build_simulator` with E82's breadth at 2 s, whose sha256 must be the point's, at the
    point's fixed parameters; `run_conditions`): 0 differing counts and responses against E90's saved B5, E90's own
    reading of the same simulations (`read_stages` over its PULSE_WINDOW) equal to its saved stage matrices, the new
    reader's 'pulse' window within WINDOW_TOL of them and its pre-odor means equal, and the spike times E82's."""
    from experiments import E134_population_baseline as B
    from experiments import E80_pulse as E80P
    from experiments import E82_protocol_runs as E82R
    from experiments import E83_cross_wiring_fit as E83
    from experiments import E90_model_stages as E90
    from kcq import stage_readings as R
    t0 = time.time()
    reset_peak_rss()
    b = E90.b5_spec()
    spec = b['spec']
    m = E82R.model_parts('C2')
    breadth = E82R.point_breadth(spec, m)
    rows = []
    base = dict(check='e90_b5', wiring='real', against="E90:B5:real_pulse2 (E82's B1_C2)")
    rows.append(dict(base, item='breadth at 2 s', differ=int(E80P._sha(breadth.to_numpy()) != b['rec']['breadth_sha256'])))
    if float(spec['pulse']) != PULSES['apl16'] or E80P.timing_kws(PULSES['apl16']) != timing_kws(PULSES['apl16']):
        raise RuntimeError(f"E82's B1_C2 pulse {spec['pulse']} is not the APL16 input's {PULSES['apl16']}")
    sim, info = E83.build_simulator('real', breadth=breadth, params=dict(b['params']),
                                    extra_kws=dict(timing_kws(PULSES['apl16'])))
    built = B._simulator_built(sim, info['cells'], info['W'], dict(b['params']), info['orn'], R.STAGE_FILES,
                               dict(model='C2', wiring='real', point="E82's B1_C2", kws=info['kws']))
    windows = {PULSE_WINDOW_NAME: tuple(E90.PULSE_WINDOW), 'onset': E173_WINDOWS['onset']}
    W = built.W

    def e90_reader(mp, rv, order, odors):
        return E90.read_stages(mp, rv, W, order, odors, E90.PULSE_WINDOW)

    out, spikes = run_conditions(built, b['params'], b['params_off'], windows, {}, extra_reader=e90_reader)
    saved = R.load_e90_run('real_pulse2', 'B5', settled=False)
    o82, sp82, _ = load_e82_point('B1_C2')
    for c in R.CONDITIONS:
        mine, sv, e90st = out[c], saved.conditions[c], out[c]['_extra']
        for k in ('spike_counts', 'responses'):
            rows.append(dict(base, item=f'{c} {k}', differ=B._differ(R._abbrev(mine[k]), R._abbrev(sv[k]))))
        for s in R.STAGE_FILES:
            ok = _frame_equal(R._abbrev(e90st[f'{s}_win']), sv[f'{s}_win'])
            rows.append(dict(base, item=f"{c} {s}_win, E90's read_stages", differ=0 if ok else 1))
            ok = _frame_equal(R._abbrev(e90st[f'{s}_pre']), sv[f'{s}_pre'])
            rows.append(dict(base, item=f"{c} {s}_pre, E90's read_stages", differ=0 if ok else 1))
            d = _rel_diff(R._abbrev(mine[f'{s}_{PULSE_WINDOW_NAME}_win']), sv[f'{s}_win'])
            rows.append(dict(base, item=f'{c} {s} pulse window (new reader)', value=d, differ=int(not d <= WINDOW_TOL)))
            ok = _frame_equal(R._abbrev(mine[f'{s}_pre']), sv[f'{s}_pre'])
            rows.append(dict(base, item=f'{c} {s}_pre (new reader)', differ=0 if ok else 1))
        eq = E82R.spikes_equal(spikes[c].sort_values(['odor', 'kc', 'step']).reset_index(drop=True),
                               sp82[c].sort_values(['odor', 'kc', 'step']).reset_index(drop=True))
        rows.append(dict(base, item=f"{c} spike times, E82's", differ=0 if eq else 1))
    secs, peak = round(time.time() - t0, 1), round(peak_rss_gb(), 2)
    for r in rows:
        r.update(seconds=secs, peak_rss_gb=peak)
    log(f"identity E90 B5: {sum(r['differ'] for r in rows)} differing ({secs:.0f} s, peak {peak} GB)")
    del sim, info, built, out, spikes
    gc.collect()
    return rows


def identity_summary(tab: pd.DataFrame, lock: Mapping) -> dict:
    """Part I's record of its rows: 'complete' where both identities are read on all eight wirings, 'exact' where they
    are and every row has 0 differing, the failed rows, and each check's seconds and peak memory."""
    from experiments import E136_stage_population_fit as F
    want = {f'e134_held|{w}' for w in F.WIRINGS} | {'e90_b5|real'}
    have = set(tab.check.astype(str) + '|' + tab.wiring.astype(str)) if len(tab) else set()
    return dict(lock_sha256=lock['sha256'], complete=want <= have,
                exact=bool(want <= have and (tab.differ == 0).all()),
                failed=tab[tab.differ != 0][['check', 'wiring', 'item']].to_dict('records') if len(tab) else [],
                timing=(tab.groupby(['check', 'wiring'])[['seconds', 'peak_rss_gb']].max().reset_index()
                        .to_dict('records') if len(tab) else []))


def part_identity(wirings: Optional[Sequence[str]] = None, again: bool = False, log=print) -> dict:
    """Part I under the committed lock, first: (a) `identity_e134` on each wiring (default the eight), (b)
    `identity_e90`; identity.csv (rows of every host, the last per check, wiring and item) and identity.json ('exact'
    where every check of both on all eight wirings has 0 differing, 'complete' where all are read). That record (of
    2026-12-10 12:46) stands: once identity.json is complete under the lock it is refused. With `again`, part I made
    again by the code as it stands, beside it (`part_identity_again`; the rulings' edit 2)."""
    from experiments import E136_stage_population_fit as F
    if again:
        if wirings is not None:
            raise ValueError('part I made again reads both identities in full: no --wirings')
        return part_identity_again(log=log)
    lock = require_lock()
    first = _read_json(out_dir() / 'identity.json')
    if first.get('lock_sha256') == lock['sha256'] and first.get('complete'):
        raise PermissionError("part I's first record (identity.json, complete under the committed lock) stands and is "
                              "not rewritten: --part identity --again makes part I again beside it")
    path = out_dir() / 'identity.csv'
    old = pd.read_csv(path, float_precision='round_trip') if path.exists() else pd.DataFrame()
    if len(old) and 'lock_sha256' in old:
        old = old[old.lock_sha256.astype(str) == lock['sha256']]
    done = set(old.check.astype(str) + '|' + old.wiring.astype(str)) if len(old) else set()
    rows = []
    for w in (F.WIRINGS if wirings is None else wirings):
        if f'e134_held|{w}' not in done:
            rows += identity_e134(w, log)
    if 'e90_b5|real' not in done and wirings is None:
        rows += identity_e90(log)
    new = pd.DataFrame(rows)
    if len(new):
        new = new.assign(lock_sha256=lock['sha256'], host=_host(), time=_now(), **{
            k: v for k, v in _commits().items() if k in ('queue_commit', 'pyolfsysm_commit')})
    tab = pd.concat([old, new], ignore_index=True, sort=False) if len(old) else new
    tab = tab.drop_duplicates(['check', 'wiring', 'item'], keep='last')
    tab.to_csv(path, index=False)
    rec = dict(identity_summary(tab, lock), host=_host(), time=_now(), **_commits())
    _write_json(out_dir() / 'identity.json', rec)
    _write_json(out_dir() / 'provenance_identity.json', dict(
        part='identity', script=SCRIPT, lock_sha256=lock['sha256'], model=identity_provenance(), host=_host(),
        time=_now()))
    log(f"identity: complete {rec['complete']}, exact {rec['exact']}" + (f"; failed {rec['failed']}" if rec['failed']
                                                                          else ''))
    return rec


def identity_provenance() -> dict:
    """Part I's provenance: `H.model_provenance` on the megamat input."""
    from experiments import E134_population_baseline as B
    return H.model_provenance(orn_deltas=B.panel_input('megamat'))


def part_identity_again(log=print) -> dict:
    """Part I made again by the code as it stands (the rulings' edit 2), beside the first files and never over them
    (IDENTITY_FIRST): both identities in full, (a) `identity_e134` on the eight wirings at the 0.5 s pulse and (b)
    `identity_e90` at the 2 s pulse, under the committed lock and the code state at its start (`code_state`), which
    must still be the code's at its end; identity_again_<digest[:12]>.csv (one row per item, with the digest) and
    identity_again_<digest[:12]>.json (`identity_summary`, the code state, the sha256 of the first files as they
    stood, the model's provenance; written last). A record of this state under the lock that is complete and exact is
    returned without simulating; one that is not is kept under a dated name and made again. A failure here is an error
    of the code (of the edits, or of a new olfsysm build), fixed or posted before any read, and not outcome (z)."""
    from experiments import E136_stage_population_fit as F
    lock = require_lock()
    t0 = time.time()
    state = code_state()
    cp, jp = identity_again_paths(state['digest'])
    old = _read_json(jp)
    if (old.get('lock_sha256') == lock['sha256'] and (old.get('code_state') or {}).get('digest') == state['digest']
            and old.get('complete') and old.get('exact')):
        log(f'{jp.name}: part I made again for this code state is complete and exact; not made again')
        return old
    stamp = time.strftime('%Y%m%d-%H%M%S')
    for p in (cp, jp):
        if p.exists():
            os.replace(p, p.with_name(f'{p.stem}_before_{stamp}{p.suffix}'))
    first = {n: _sha_or_none(out_dir() / n) for n in IDENTITY_FIRST}
    log(f"identity again: code state {state['digest'][:12]} (olfsysm build {state['olfsysm_source_sha256'][:12]}), "
        f'{_now()}')
    rows = []
    for w in F.WIRINGS:
        rows += identity_e134(w, log)
    rows += identity_e90(log)
    if code_state()['digest'] != state['digest']:
        raise RuntimeError('the code changed while part I was made again: nothing written (make it again)')
    tab = pd.DataFrame(rows).assign(lock_sha256=lock['sha256'], code_digest=state['digest'], host=_host(),
                                    time=_now(), **{k: v for k, v in _commits().items()
                                                    if k in ('queue_commit', 'pyolfsysm_commit')})
    rec = dict(part='identity again', script=SCRIPT, **identity_summary(tab, lock), code_state=state,
               first_files_sha256=first, csv=cp.name, seconds=round(time.time() - t0, 1),
               model=identity_provenance(), host=_host(), time=_now(), **_commits())
    _put(cp, lambda q: tab.to_csv(q, index=False))
    rec['csv_sha256'] = _sha256_file(cp)
    _write_json(jp, rec)
    log(f"identity again ({jp.name}): complete {rec['complete']}, exact {rec['exact']}"
        + (f"; failed {rec['failed']}" if rec['failed'] else '') + f' ({rec["seconds"]:.0f} s)')
    return rec


def identity_record(lock: Mapping, digest: str) -> dict:
    """Part I made again for the code state `digest` (identity_again_<digest[:12]>.json): the record of that digest,
    under the lock's sha256 and complete (PermissionError otherwise), and exact (RuntimeError otherwise)."""
    _, jp = identity_again_paths(digest)
    rec = _read_json(jp)
    if not rec:
        raise PermissionError(f'part I is not made for the code state {str(digest)[:12]} ({jp.name} is missing): '
                              '--part identity --again')
    if (rec.get('code_state') or {}).get('digest') != digest:
        raise PermissionError(f'{jp.name} is the record of another code state')
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f'{jp.name} was made under another lock')
    if not rec.get('complete'):
        raise PermissionError(f'{jp.name}: part I made again is not complete')
    if not rec.get('exact'):
        raise RuntimeError(f"{jp.name}: an identity fails for the code state {str(digest)[:12]}: {rec.get('failed')}")
    return rec


def require_identity(lock: Mapping, state: Optional[Mapping] = None) -> dict:
    """Part I made again for the code as it stands (`code_state`, or `state`): complete and exact under the lock's
    sha256 (`identity_record`). A lane refuses without it. (Part I's first record, identity.json, stands beside.)"""
    state = code_state() if state is None else state
    return identity_record(lock, str(state['digest']))


def require_identity_of_reads(lock: Mapping, reads: pd.DataFrame) -> dict:
    """The same for every code digest among the reads (reads_table's `code_digest`): PermissionError for a read without
    a digest, or a digest without a complete record under the lock; RuntimeError, outcome (z), for one that is not
    exact (the letter's (z) reads part I made again for the code that made the reads). Returns dict(exact, n_reads,
    digests: per digest its record's file, host and time and its number of reads)."""
    if not len(reads):
        return dict(exact=True, n_reads=0, digests={})
    d = (reads['code_digest'] if 'code_digest' in reads else pd.Series([None] * len(reads), index=reads.index))
    d = d.fillna('').astype(str)
    if (d == '').any():
        raise PermissionError(f"reads without a code digest: {reads.tag[d == ''].tolist()[:5]}")
    out = {}
    for g in sorted(set(d)):
        try:
            rec = identity_record(lock, g)
        except RuntimeError as e:
            raise RuntimeError(f'an identity fails (outcome (z)): {e}') from e
        out[g] = dict(record=identity_again_paths(g)[1].name, host=rec.get('host'), time=rec.get('time'),
                      n_reads=int((d == g).sum()), exact=bool(rec.get('exact')))
    return dict(exact=all(v['exact'] for v in out.values()), n_reads=int(len(reads)), digests=out)


# ---------------------------------------------------------------------------
# the rulings on OPEN_POINTS (notes/E175_rulings.md; the record before any read of parts M, Y and P)

# the files whose sha256 the rulings' record holds as they stand: step 0's three and part I's first record
RULINGS_FILES: Tuple[str, ...] = ('step0.json', 'step0_spikes.csv', 'step0_stages.csv', 'identity.json', 'identity.csv')


def _shared(*parts: str) -> Path:
    return H.shared_dir().joinpath(*parts)


def check_points(rulings: Optional[Mapping]) -> None:
    """RULINGS rules on every open point of the lock (OPEN_POINTS' ids) and on no other (PermissionError otherwise)."""
    if not rulings:
        raise PermissionError("no rulings yet: the planner rules on the lock's OPEN_POINTS first")
    got = set(rulings.get('points') or {})
    want = [p['id'] for p in OPEN_POINTS]
    missing, other = [k for k in want if k not in got], sorted(got - set(want))
    if missing or other:
        raise PermissionError(f"RULINGS['points'] are not the lock's open points: missing {missing}, others {other}")


def rulings_contents(lock: Optional[Mapping] = None, ident: Optional[Mapping] = None) -> dict:
    """The rulings' record: RULINGS with RULINGS_PLANNER, RULED and RULINGS_NOTES, the notes' sha256, the lock's
    sha256 (`lock`, default `require_lock`'s), the commits, the sha256 of RULINGS_FILES as they stand (step 0's three
    files and part I's first record) and part I made again for the code as it stands (`ident`, default
    `require_identity`'s: its files' names and sha256, the code digest, complete and exact)."""
    lock = require_lock() if lock is None else lock
    ident = require_identity(lock) if ident is None else ident
    digest = str(ident['code_state']['digest'])
    cp, jp = identity_again_paths(digest)
    return json.loads(json.dumps(_jsonable(dict(
        experiment=EXPERIMENT, record="the planner's rulings on the lock's open points (not the lock)",
        planner=RULINGS_PLANNER, ruled=RULED, rulings=RULINGS, notes=list(RULINGS_NOTES),
        notes_sha256={n: _sha256_file(_shared(n)) for n in RULINGS_NOTES}, lock_sha256=lock['sha256'],
        commits=_commits(), files_sha256={n: _sha_or_none(out_dir() / n) for n in RULINGS_FILES},
        identity_again=dict(json=jp.name, json_sha256=_sha_or_none(jp), csv=cp.name, csv_sha256=_sha_or_none(cp),
                            code_digest=digest, complete=bool(ident.get('complete')), exact=bool(ident.get('exact')),
                            time=ident.get('time'), host=ident.get('host')),
        host=_host(), time=_now())), default=str))


def _strip(rec: Mapping) -> dict:
    """A rulings' record without what changes between two writes of the same contents (when, where, the commits)."""
    return {k: v for k, v in rec.items() if k not in ('time', 'host', 'commits', 'sha256')}


def make_rulings_record(log=print) -> dict:
    """Writes the rulings' record (`rulings_contents`) to experiments/E175_rulings.json and results/.../rulings.json,
    the same bytes, under the committed lock and after part I made again for the code as it stands (complete and
    exact: `require_identity`). Refuses where RULINGS does not rule on every open point (`check_points`), where the
    ruling's note is not in the shared directory, where part I made again is missing, incomplete or not exact, and to
    rewrite a record that differs; a record of these contents is not rewritten (the copy missing beside it is written
    with its bytes). Then commit the copy, before part M or Y."""
    check_points(RULINGS)
    missing = [n for n in RULINGS_NOTES if not _shared(n).exists()]
    if not RULINGS_NOTES or missing:
        raise PermissionError(f'the ruling\'s note is not in the shared directory: {missing or "none named"}')
    lock = require_lock()
    rec = rulings_contents(lock, require_identity(lock))
    copy, shared = RULINGS_COPY, out_dir() / RULINGS_NAME
    have = [p for p in (copy, shared) if p.exists()]
    if have:
        olds = {p.read_bytes() for p in have}
        if len(olds) > 1:
            raise RuntimeError(f'{copy} and {shared} differ: the rulings record is not rewritten')
        txt = olds.pop()
        old = json.loads(txt)
        if _strip(old) != _strip(rec):
            raise RuntimeError(f'{have[0]} exists and differs: the rulings record is not rewritten')
        for p in (copy, shared):
            if not p.exists():
                _put(p, lambda q: q.write_bytes(txt))
        log(f'{have[0]} exists with these contents: not rewritten')
        return old
    txt = json.dumps(rec, indent=1) + '\n'
    _put(copy, lambda q: q.write_text(txt))
    _put(shared, lambda q: q.write_text(txt))
    log(f'wrote {copy} and {shared} (sha256 {_sha256_file(copy)}); commit {copy.name} before part M or Y')
    return rec


def require_rulings(lock: Optional[Mapping] = None) -> dict:
    """The committed rulings' record: experiments/E175_rulings.json tracked with no uncommitted change, the same bytes
    as results/.../rulings.json, its rulings, planner, ruling and notes the code's (RULINGS, ruling on every open
    point), under the committed lock's sha256 (`lock`, default `require_lock`'s). PermissionError before it is written
    and committed; ValueError for rulings that differ or another lock. Returns the record with 'sha256', its file's.
    Parts M, Y, P and the score call it."""
    from kcq import stage_readings as R
    check_points(RULINGS)
    copy, shared = RULINGS_COPY, out_dir() / RULINGS_NAME
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no rulings record yet (--part rulings, then commit it)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    rec = json.loads(copy.read_text())
    mine = json.loads(json.dumps(_jsonable(dict(rulings=RULINGS, planner=RULINGS_PLANNER, ruled=RULED,
                                                notes=list(RULINGS_NOTES)))))
    if {k: rec.get(k) for k in mine} != mine:
        raise ValueError(f"the code's RULINGS differ from the committed {copy.name}")
    lock = require_lock() if lock is None else lock
    if rec.get('lock_sha256') != lock['sha256']:
        raise ValueError(f'{copy.name} names another lock ({str(rec.get("lock_sha256"))[:12]})')
    rec['sha256'] = _sha256_file(copy)
    return rec


# ---------------------------------------------------------------------------
# the lanes (parts M, Y, P)

def _import_read_path() -> None:
    """Imports the Python modules of CODE_FILES now (a module first imported later would be read from its file as it
    stands then)."""
    import importlib
    for f in CODE_FILES:
        if f.endswith('.py') and f != SCRIPT:
            importlib.import_module(f[:-len('.py')].replace('/', '.'))


def lane_code_state() -> dict:
    """The code state a lane runs: `code_state` read before and after the read path's modules are imported
    (`_import_read_path`), which must agree (RuntimeError otherwise: the code changed as the lane started)."""
    before = code_state()
    _import_read_path()
    state = code_state()
    if state['digest'] != before['digest']:
        raise RuntimeError('the code changed as the lane started: start it again')
    return state


def part_p_arms() -> List[str]:
    """Part P's arms, from the score's classes.json ('part_p_arms': the family and the arms the rule names); []
    before the score."""
    return list(_read_json(out_dir() / 'classes.json').get('part_p_arms') or [])


def part_lane(part: str, lane: str, reverse: bool = False, reclaim: bool = False,
              max_rss_gb: Optional[float] = DEFAULT_MAX_RSS_GB, arms: Optional[Sequence[str]] = None,
              log=print) -> int:
    """A lane of a part's reads (`planned_reads`; part P's arms `part_p_arms` unless `arms`), the list reversed with
    `reverse`, skipping what is done or claimed elsewhere; under the committed lock and the committed rulings'
    record (`require_rulings`), with part I made again, exact, for the code the lane runs (`require_identity` of
    `lane_code_state`: the read path's modules imported at the start, so that the process runs that code to its end;
    each read's row records its digest; a process started after the code has changed refuses until part I is made
    again for it). After a read, once the memory passes `max_rss_gb`, the process exits with EXIT_RESTART. Returns the
    number of reads made."""
    lock = require_lock()
    require_rulings(lock)
    state = lane_code_state()
    require_identity(lock, state)
    if part == 'P' and arms is None:
        arms = part_p_arms()
        if not arms:
            log('part P: the score names no arm (classes.json part_p_arms); nothing to read')
            return 0
    ctx = default_ctx(lock, code_digest=state['digest'])
    zs = {b: lock_z(lock, b) for b in BASES}
    pts = planned_reads(part, arms)
    n = 0
    for pt in (pts[::-1] if reverse else pts):
        row = read(pt, lane, ctx, zs[ARM_BY_NAME[pt.arm].base], reclaim=reclaim, done=set(reads_table().tag), log=log)
        if row is None:
            continue
        n += 1
        if max_rss_gb and rss_gb() > float(max_rss_gb):
            log(f'{ctx.label} lane {lane}: memory {rss_gb():.1f} GB above {max_rss_gb} GB after {row["tag"]}: exit '
                f'{EXIT_RESTART} to be restarted')
            sys.exit(EXIT_RESTART)
    log(f'{ctx.label} lane {lane} part {part}: {n} reads made, {_now()}')
    return n


def part_list(log=print) -> None:
    """Prints every planned read with its claim tag and whether it is done or claimed."""
    done = set(reads_table().tag)
    claims = {p.name for p in (out_dir() / 'claims').glob('*')} if (out_dir() / 'claims').exists() else set()
    for part in PART_PANELS:
        pts = planned_reads(part, part_p_arms() if part == 'P' else None) if part != 'P' or part_p_arms() else []
        log(f'part {part}: {len(pts)} reads')
        for pt in pts:
            t = read_tag(pt)
            log(f"  {t}  {'done' if t in done else 'claimed' if t in claims else '-'}")


# ---------------------------------------------------------------------------
# the score

def stages_read(F) -> Tuple[str, ...]:
    """The stages the score reads, as E139's `stages_read` (E136's stage classes on the measure in force), its record
    written to this experiment's stage_classes.json; RuntimeError if a stage is not readable."""
    cl = F.stage_classes_on_measure(F.MEASURES[F.MEASURE])
    _write_json(out_dir() / 'stage_classes.json', dict(measure=F.MEASURE, classes=cl, time=_now(), host=_host(),
                                                       **_commits()))
    bad = [s for s in F.LOSS_STAGES if cl[s]['cls'] in ('not readable', 'not scored')]
    if bad:
        raise RuntimeError(f'on the measure {F.MEASURE!r} the stages {bad} are not readable: {cl}')
    return tuple(F.LOSS_STAGES)


# the PN dendrites beside the lab's window (the rulings' edit 5): over these windows, the other stages as of record;
# a view of the PN dendrites is named '<PN_VIEW><window>'
PN_BESIDE: Tuple[str, ...] = (RECORD, 'onset')
PN_VIEW = 'pn-'
# pn_onset_vs_twin: a base's PN onset window further than this (relative) from its twin's PN window is named in the
# Status (the ruling's "A check, as a description")
PN_ONSET_NAMED = 0.01


def variant_name(arm: str, view: str = RECORD) -> str:
    """The name an arm's reads are registered under with E136's score functions: 'E175:<arm>@<view>', the view a
    window name (the boutons and claws read in it; RECORD: as saved), 'kernel' (the somata through E82's kernel) or
    `pn_view(window)` (the PN dendrites read in the window, the other stages as of record)."""
    return f'E175:{arm}@{view}'


def pn_view(window: str) -> str:
    """The view of the PN dendrites over `window` ('pn-record', 'pn-onset')."""
    return f'{PN_VIEW}{window}'


def parse_variant_name(name: str) -> Tuple[str, str]:
    s = str(name)
    if not s.startswith('E175:') or '@' not in s:
        raise ValueError(f'{name!r} is not an E175 variant')
    arm, view = s[len('E175:'):].split('@', 1)
    return arm, view


def load_variant_run(pt, claw_after: bool = False):
    """The run of a registered variant's point for E136's score functions (E136's `ReadPoint` with the variant as its
    arm): the read of its arm on the point's panel and wiring, viewed in its window (megamat; `window_view`), with the
    PN dendrites in a window (megamat; `pn_view`) or through the kernel (`kernel_view`); None if absent."""
    arm, view = parse_variant_name(pt.arm)
    tag = read_tag(ReadPt(arm, pt.panel, pt.wiring))
    run = load_read_run(tag)
    if run is None:
        return None
    if view == 'kernel':
        sp = load_spike_times(tag)
        return None if sp is None else kernel_view(run, sp)
    if view in (RECORD, PULSE_WINDOW_NAME) or pt.panel != 'megamat':
        return run
    if view.startswith(PN_VIEW):
        return window_view(run, view[len(PN_VIEW):], stages=('pn',))
    return window_view(run, view)


def register(F, names: Sequence[str]) -> None:
    for n in names:
        parse_variant_name(n)
        F.register_variant(n, load_variant_run)


def moves(pulse_v: Mapping[str, float], twin_v: Mapping[str, float], threshold: float,
          min_wirings: int = MOVE_MIN_WIRINGS) -> dict:
    """"The pulse moves" one value: the per-wiring changes from the 0.5 s twin; moves where more than `threshold` with
    one sign on `min_wirings` or more of them."""
    ws = [w for w in pulse_v if w in twin_v]
    ch = {w: float(pulse_v[w] - twin_v[w]) for w in ws}
    up = sum(1 for v in ch.values() if v > threshold)
    down = sum(1 for v in ch.values() if v < -threshold)
    return dict(changes=ch, n=len(ws), n_up=up, n_down=down, threshold=float(threshold),
                moves=bool(len(ws) >= min_wirings and max(up, down) >= min_wirings),
                sign=('+' if up >= min_wirings else '-' if down >= min_wirings else ''))


def pulse_moves(arm_v: Mapping[str, Mapping[str, float]], twin_v: Mapping[str, Mapping[str, float]],
                spreads05: Mapping[str, float], stages: Sequence[str], min_wirings: int = MOVE_MIN_WIRINGS) -> dict:
    """"The pulse moves a stage" for one arm (per wiring its values at the pulse and its twin's at 0.5 s, as
    E136's `megamat_values`): each stage by its spread, megamat's stage error by STAGE_ERROR_BAR, on `min_wirings`
    of the wirings with one sign (as locked, 6 of the eight; beside, 3 of T's four: the record's `pulse_moves_t`)."""
    rec = {s: moves({w: v[s] for w, v in arm_v.items()}, {w: v[s] for w, v in twin_v.items()}, spreads05[s],
                    min_wirings)
           for s in stages}
    rec['stage'] = moves({w: v['stage'] for w, v in arm_v.items()}, {w: v['stage'] for w, v in twin_v.items()},
                         STAGE_ERROR_BAR, min_wirings)
    rec['moved'] = [k for k, v in rec.items() if isinstance(v, dict) and v.get('moves')]
    return rec


# a class's status where a read it names is not on hand, or where a hold of one fails (the rulings' edits 4 and 8)
NOT_READ = 'not read'
HOLD_FAILS = 'no class: a hold fails'
# "the pulse moves a stage" beside, on T's four wirings (the fitted model's twin is a read held exactly there)
MOVE_MIN_WIRINGS_T = 3


def is_free(arm_v: Mapping[str, Mapping[str, float]], base_v: Mapping[str, Mapping[str, float]],
            spreads: Mapping[str, float], stages: Sequence[str], flags_arm: Mapping[str, str],
            flags_base: Mapping[str, str], wirings: Sequence[str],
            wirings_apl16: Optional[Sequence[str]] = None) -> dict:
    """"An adaptation is free", read for a cost (the rulings' edit 4): megamat's stage error at the pulse (the mean
    over `wirings`, T, against the held-out half) not above its base's by more than FREE_BAR, no stage's mean change
    above its spread, and no wiring of its 2 s APL16 reads leaving a band that its base's keeps (`flags_*`: per wiring
    the realism flag, '' inside every band). `bands_read` needs both arms' APL16 reads on every wiring of
    `wirings_apl16` (default the eight); without them the class is 'not read'. Beside: `improves_on_base`, E136's
    `compare` of megamat's stage error with the base's on `wirings` with the spread at the pulse
    (`compare_with_base`), and the arm's own flags (`own_flags`; any flag is posted as 'Realism flag:')."""
    from experiments import E136_stage_population_fit as F
    wa = tuple(F.WIRINGS if wirings_apl16 is None else wirings_apl16)
    ch = {s: float(np.mean([arm_v[w][s] - base_v[w][s] for w in wirings])) for s in ['stage', *stages]}
    worse = [s for s in stages if ch[s] > spreads[s]]
    read = all(w in flags_arm for w in wa) and all(w in flags_base for w in wa)
    left = [w for w in wa if flags_arm.get(w) and not flags_base.get(w)]
    within = bool(ch['stage'] <= FREE_BAR)
    cmp = F.compare({w: arm_v[w]['stage'] for w in wirings}, {w: base_v[w]['stage'] for w in wirings},
                    spreads['stage'], wirings)
    return dict(status='read' if read else NOT_READ, changes=ch, within_bar=within, stage_worse=worse,
                leaves_band=left, bands_read=read, improves_on_base=bool(cmp.get('improves')), compare_with_base=cmp,
                own_flags={w: flags_arm[w] for w in wa if w in flags_arm},
                free=bool(within and not worse and not left and read))


def bounds_late(arm_rows: pd.DataFrame, base_rows: pd.DataFrame, level: float,
                wirings: Optional[Sequence[str]] = None, min_wirings: int = MOVE_MIN_WIRINGS) -> dict:
    """"Bounds the late firing" from two arms' APL16 rows at the 2 s pulse (reads_table's, APL off; the rulings' edit
    4): the mean over `wirings` (default the eight) of the late share under LATE_SHARE_FACTOR of the base's, and the
    largest count over them under `level` (strict); `complete` only with every wiring in both arms' rows ('not read'
    before). Beside: `n_wirings_bound`, the wirings whose own late share is under LATE_SHARE_FACTOR of the base's on
    that wiring and whose own largest count is under the level, and `near_tie` where the class and `n_wirings_bound >=
    min_wirings` differ."""
    from experiments import E136_stage_population_fit as F
    ws = [str(w) for w in (F.WIRINGS if wirings is None else wirings)]

    def by_wiring(x: pd.DataFrame) -> pd.DataFrame:
        if not len(x) or 'wiring' not in x:
            return pd.DataFrame(columns=['late_share_off', 'max_count_off'])
        x = x.assign(wiring=x.wiring.astype(str))
        return x[x.wiring.isin(ws)].drop_duplicates('wiring', keep='last').set_index('wiring')

    a, b = by_wiring(arm_rows), by_wiring(base_rows)
    miss_a, miss_b = [w for w in ws if w not in a.index], [w for w in ws if w not in b.index]
    if miss_a or miss_b:
        return dict(complete=False, status=NOT_READ, n_wirings=len(ws) - len(miss_a), missing_arm=miss_a,
                    missing_base=miss_b)
    la, lb = a.late_share_off.reindex(ws).astype(float), b.late_share_off.reindex(ws).astype(float)
    mc = a.max_count_off.reindex(ws).astype(float)
    share, base_share, mx = float(la.mean()), float(lb.mean()), float(mc.max())
    bounds = bool(share < LATE_SHARE_FACTOR * base_share and mx < level)
    each = {w: bool(la[w] < LATE_SHARE_FACTOR * lb[w] and mc[w] < level) for w in ws}
    n_bound = int(sum(each.values()))
    return dict(complete=True, status='read', late_share=share, base_late_share=base_share, max_count=mx,
                level=float(level), n_wirings=len(ws), late_below=bool(share < LATE_SHARE_FACTOR * base_share),
                max_below=bool(mx < level), bounds=bounds, n_wirings_bound=n_bound,
                wirings_bound=[w for w, v in each.items() if v],
                near_tie=bool(bounds != (n_bound >= min_wirings)))


def _truthy(x) -> bool:
    """A flag as read back from a CSV (a bool, or its text where the column holds missing values too; E139's)."""
    return str(x).strip().lower() in ('true', '1', '1.0')


def failed_holds(reads: pd.DataFrame, tol: Optional[float] = None) -> Dict[str, Dict[str, List[str]]]:
    """Per arm and panel, the wirings whose read's hold fails (E139's rule; the rulings' edit 4): at a bound of its
    bracket (`at_bound_thr`, `at_bound_apl`), or with a response rate, APL on or off, more than `tol` (relative;
    default E136's HOLD_TOL, 0.5 %) from its target."""
    if tol is None:
        from experiments import E136_stage_population_fit as F
        tol = float(F.HOLD_TOL)
    need = {'arm', 'panel', 'wiring', 'at_bound_thr', 'at_bound_apl', 'rate_on', 'rate_off', 'frac_on_target',
            'frac_off_target'}
    out: Dict[str, Dict[str, List[str]]] = {}
    if not len(reads) or not need <= set(reads.columns):
        return out
    for r in reads.itertuples():
        miss = []
        for c in ('on', 'off'):
            t = float(getattr(r, f'frac_{c}_target'))
            miss.append(abs(float(getattr(r, f'rate_{c}')) - t) / t if t > 0 else np.inf)
        if _truthy(r.at_bound_thr) or _truthy(r.at_bound_apl) or not max(miss) <= tol:
            out.setdefault(str(r.arm), {}).setdefault(str(r.panel), []).append(str(r.wiring))
    return {a: {p: sorted(ws) for p, ws in d.items()} for a, d in out.items()}


def failed_tags(failed: Mapping[str, Mapping[str, Sequence[str]]]) -> List[str]:
    """`failed_holds`' reads as tags."""
    return sorted(read_tag(ReadPt(a, p, w)) for a, d in failed.items() for p, ws in d.items() for w in ws)


def class_status(tags: Sequence[str], have: Sequence[str], failed: Sequence[str]) -> Tuple[str, List[str]]:
    """A class's status from the reads it names (`tags`): 'not read', with the reads missing, until every one is on
    hand (`have`); then HOLD_FAILS, with the reads whose hold fails (`failed`), where one does; else 'read'."""
    have, failed = set(have), set(failed)
    missing = [t for t in tags if t not in have]
    if missing:
        return NOT_READ, missing
    bad = [t for t in tags if t in failed]
    if bad:
        return HOLD_FAILS, bad
    return 'read', []


def letter_waits_of(failed: Mapping[str, Mapping[str, Sequence[str]]]) -> List[str]:
    """The reads of a base on megamat or the APL16 input whose hold fails, as tags: with one, the letter waits for a
    planner's word."""
    return [t for t in failed_tags(failed) if parse_tag(t).arm in BASES and parse_tag(t).panel in ('megamat', 'apl16')]


def outcome_letter(identity_exact: bool, moved_any: Optional[bool], falls_stand: Optional[bool]) -> Optional[str]:
    """The first of (z), (a), (b), (c) that applies; None while a class is unread."""
    if not identity_exact:
        return 'z'
    if falls_stand is None or moved_any is None:
        return None
    if not falls_stand:
        return 'c'
    return 'b' if moved_any else 'a'


E173 = 'E173_stage_windows'
# E173's design item 4 (`change_rows`): its rows of the flies' response rate late over early with the interval over
# resampled flies, at the stage's criterion
E173_CHANGE_SUMMARY = 'part_change_summary.csv'
E173_CRITERION = 'stage'


def e173_fall_intervals(path: Optional[Path] = None) -> Optional[Dict[str, Dict[str, float]]]:
    """The flies' intervals of the response rate late over early at the boutons and claws (E173's design item 4,
    results/E173_stage_windows/part_change_summary.csv: the rows with a 'late_over_early' at the stage's criterion):
    per stage 'lo' and 'hi' (E173's 90 % interval over resampled flies) and, where E173's summary has them, 'fly_min'
    and 'fly_max' (the range of the flies' own late over early); None until E173 has written them."""
    p = H.shared_dir() / 'results' / E173 / E173_CHANGE_SUMMARY if path is None else Path(path)
    if not p.exists():
        return None
    d = pd.read_csv(p)
    if not {'stage', 'late_over_early', 'lo', 'hi'} <= set(d.columns):
        return None
    d = d[d.late_over_early.notna() & (d.get('criterion', E173_CRITERION) == E173_CRITERION)]
    out = {}
    for s in FALL_STAGES:
        x = d[d.stage == s]
        if len(x) != 1:
            return None
        rec = dict(lo=float(x.lo.iloc[0]), hi=float(x.hi.iloc[0]))
        for k in ('fly_min', 'fly_max'):
            if k in x and np.isfinite(float(x[k].iloc[0])):
                rec[k] = float(x[k].iloc[0])
        out[s] = rec
    return out


def model_fall(run, stage: str, wiring_index: int, flies) -> Dict[str, float]:
    """The model's response rate in the early and late windows at one stage (APL on), each window read through the
    curve set on the window of record (all flies, APL on), at the stage's criterion, and their ratio; with the number of
    regions each reading keeps ('n_regions_<record|early|late>'; silent regions are dropped window by window,
    kcq.stage_readings) and `regions_differ` where they differ (the wiring is then 'not read' at the stage:
    `gives_the_fall`)."""
    from kcq import stage_readings as R
    rd = R.DEFAULT_READINGS[stage]
    odors = [o for o in R.run_panels(run, stage)[0][1]]
    fl = {c: flies.get((stage, 'megamat', c)) for c in R.CONDITIONS}
    _, curves, _, U = R.read_stage(run, stage, 'megamat', odors, rd, fl, wiring_index)
    out: Dict[str, float] = {'n_regions_record': int(U['on'].shape[0])}
    for w in FALL_WINDOWS:
        pops, _, _, Uw = R.read_stage(window_view(run, w), stage, 'megamat', odors, rd, fl, wiring_index,
                                      curve=curves['on'])
        out[w] = float(np.nanmean(pops['on'].responds.to_numpy(dtype=float)))
        out[f'n_regions_{w}'] = int(Uw['on'].shape[0])
    out['ratio'] = out['late'] / out['early'] if out['early'] > 0 else np.nan
    out['regions_differ'] = bool(len({out['n_regions_record'], *(out[f'n_regions_{w}'] for w in FALL_WINDOWS)}) > 1)
    return out


def gives_the_fall(rows: pd.DataFrame, ivals: Optional[Mapping[str, Mapping[str, float]]],
                   wirings: Optional[Sequence[str]] = None, min_wirings: int = FALL_MIN_WIRINGS) -> dict:
    """"An adaptation gives the flies' fall" from one arm's rows of `model_fall` (per wiring and stage): its late over
    early inside E173's 90 % interval (inclusive) at the boutons and at the claws on `min_wirings` of `wirings`
    (default the eight). The class needs a row of every wiring at both stages, the arm's megamat reads ('not read'
    before). A wiring whose early, late and record windows keep different numbers of regions at a stage, or whose
    reading failed, is 'not read' there and counts as neither inside nor outside. Beside: `inside_range`, the wirings
    inside the range of the flies' own late over early (E173's fly_min to fly_max, where given), and `near_tie` where a
    stage's count is at the need or one under it."""
    from experiments import E136_stage_population_fit as F
    ws = [str(w) for w in (F.WIRINGS if wirings is None else wirings)]
    if ivals is None:
        return dict(status="waits for E173's intervals")
    tab = {}
    for s in FALL_STAGES:
        x = rows[rows.stage == s] if len(rows) and 'stage' in rows else pd.DataFrame(columns=['wiring'])
        x = x.assign(wiring=x.wiring.astype(str)) if len(x) else x
        tab[s] = x.drop_duplicates('wiring', keep='last').set_index('wiring') if len(x) else x
    missing = [f'{w} {s}' for s in FALL_STAGES for w in ws if w not in tab[s].index]
    if missing:
        return dict(status=NOT_READ, missing=missing)
    inside, inside_range, not_read, ratios = {}, {}, {}, {}
    for s in FALL_STAGES:
        x = tab[s].reindex(ws)
        ratio = pd.to_numeric(x['ratio'], errors='coerce') if 'ratio' in x else pd.Series(np.nan, index=ws)
        differ = x['regions_differ'].map(_truthy) if 'regions_differ' in x else pd.Series(False, index=ws)
        ok = ratio.notna() & ~differ.astype(bool)
        not_read[s] = [w for w in ws if not ok[w]]
        r = ratio[ok]
        iv = ivals[s]
        inside[s] = int(r.between(iv['lo'], iv['hi']).sum())
        if 'fly_min' in iv and 'fly_max' in iv:
            inside_range[s] = int(r.between(iv['fly_min'], iv['fly_max']).sum())
        ratios[s] = {w: (float(ratio[w]) if ok[w] else None) for w in ws}
    return dict(status='read', intervals={s: dict(v) for s, v in ivals.items()}, inside=inside,
                inside_range=inside_range, not_read=not_read, ratios=ratios, min_wirings=int(min_wirings),
                gives=bool(all(inside[s] >= min_wirings for s in FALL_STAGES)),
                near_tie=bool(any(inside[s] in (min_wirings - 1, min_wirings) for s in FALL_STAGES)))


# part P's settings (the rulings' point part_p_arms): the two settings with the weaker normalization, read against the
# family; no adaptation arm is read on a held-out panel
P_SETTINGS: Tuple[str, ...] = ('calyx1000', 'fitted')


def part_p_candidates(mega: Mapping[str, Mapping[str, Mapping[str, float]]], famp: Mapping[str, Mapping[str, float]],
                      wirings: Optional[Sequence[str]] = None) -> List[dict]:
    """The two settings (P_SETTINGS) with the mean change of megamat's stage error at the pulse from the family's on T
    (`wirings`; the held-out half), and whether it is under -STAGE_ERROR_BAR (`mega`: per arm its values at the pulse,
    E136's `megamat_values`; `famp` the family's)."""
    from experiments import E136_stage_population_fit as F
    ws = tuple(F.T_WIRINGS if wirings is None else wirings)
    out = []
    for s in P_SETTINGS:
        v = mega.get(s)
        if not v or not famp or any(w not in v or w not in famp for w in ws):
            out.append(dict(arm=s, change=None, under_bar=None))
            continue
        ch = float(np.mean([v[w]['stage'] - famp[w]['stage'] for w in ws]))
        out.append(dict(arm=s, change=ch, under_bar=bool(ch < -STAGE_ERROR_BAR)))
    return out


def part_p_rule(moved_any: Optional[bool], mega: Mapping[str, Mapping[str, Mapping[str, float]]],
                famp: Mapping[str, Mapping[str, float]], wirings: Optional[Sequence[str]] = None) -> List[str]:
    """Part P's arms as ruled (point part_p_arms; the rulings' edit 7): [] unless the pulse moves a megamat stage, or
    megamat's stage error, for at least one of the three bases (`moved_any`); then the family, as the reference, and
    each setting whose megamat stage error at the pulse is under the family's by more than STAGE_ERROR_BAR on T against
    the held-out half (`part_p_candidates`); [] where neither is. Never an adaptation arm."""
    if not moved_any:
        return []
    keep = [c['arm'] for c in part_p_candidates(mega, famp, wirings) if c['under_bar']]
    return ['family', *keep] if keep else []


def letter_of(pm: Mapping[str, Optional[Mapping]], falls: Mapping[str, Optional[Mapping]], identity_exact: bool,
              waits: Sequence[str] = ()) -> dict:
    """The letter from the bases' "the pulse moves a stage" (`pm`, per base) and the settings' falls (`falls`, E139's
    'improves'): moved_any (None until all three bases are read), falls_stand (None until both settings are read) and
    `outcome_letter`, None while `waits` names a failed hold on a base."""
    pms = [pm.get(b) for b in BASES]
    moved_any = (any(bool(x['moved']) for x in pms) if all(x and x.get('status') == 'read' for x in pms) else None)
    fs = [falls.get(s) for s in P_SETTINGS]
    falls_stand = (all(bool(x['improves']) for x in fs) if all(x and x.get('status') == 'read' for x in fs) else None)
    letter = None if waits else outcome_letter(identity_exact, moved_any, falls_stand)
    return dict(moved_any=moved_any, falls_stand=falls_stand, letter=letter)


def near_ties_of(classes: Mapping[str, Mapping], letter: Optional[str], letter_pn_record: Optional[str]) -> List[str]:
    """The near-ties (rule 5) as "The letter and the near-ties" defines them (the rulings' edit 8): a letter that
    differs with the PN dendrites read over 0.5 to 3 s; a deciding count at the need or one under it (6 or 5 of 8
    wirings) in "the pulse moves a stage" for a base or in "gives the flies' fall"; "the pulse moves a stage" for the
    fitted model that differs between the eight wirings and T's four; "bounds the late firing" that differs between the
    mean over the wirings and the count of wirings. Each is written with the readings that differ."""
    out = []
    if letter is not None and letter_pn_record is not None and letter != letter_pn_record:
        out.append(f'the letter differs with the PN dendrites over 0.5 to 3 s ({letter} against {letter_pn_record})')
    for b in BASES:
        pm = classes.get(b, {}).get('pulse_moves') or {}
        if pm.get('status') != 'read':
            continue
        for k, v in pm.items():
            if isinstance(v, dict) and 'n_up' in v:
                c = max(int(v['n_up']), int(v['n_down']))
                if c in (MOVE_MIN_WIRINGS - 1, MOVE_MIN_WIRINGS):
                    out.append(f"'the pulse moves a stage' for {b}, {k}: {c} of {v['n']} wirings with one sign")
    f8 = classes.get('fitted', {}).get('pulse_moves') or {}
    f4 = classes.get('fitted', {}).get('pulse_moves_t') or {}
    if f8.get('status') == 'read' and f4.get('status') == 'read' and bool(f8['moved']) != bool(f4['moved']):
        out.append(f"'the pulse moves a stage' for fitted differs between the eight wirings ({f8['moved']}) and T's "
                   f"four ({f4['moved']})")
    for a in ARMS:
        if not a.adaptation:
            continue
        g = classes.get(a.name, {}).get('gives_the_fall') or {}
        if g.get('status') == 'read':
            for s, c in g['inside'].items():
                if c in (FALL_MIN_WIRINGS - 1, FALL_MIN_WIRINGS):
                    out.append(f"'gives the flies' fall' for {a.name}, {s}: {c} of 8 wirings inside E173's interval")
        bl = classes.get(a.name, {}).get('bounds_late') or {}
        if bl.get('status') == 'read' and bl.get('near_tie'):
            out.append(f"'bounds the late firing' for {a.name}: {bl['bounds']} on the mean over the wirings, "
                       f"{bl['n_wirings_bound']} of {bl['n_wirings']} wirings wiring by wiring")
    return out


def _pm_record(arm_v, twin_v, spreads05, stages, wirings, min_wirings, status: Tuple[str, List[str]]) -> dict:
    """One "the pulse moves a stage" record on `wirings`, or its status where a read is missing or a hold fails."""
    if status[0] != 'read':
        return dict(status=status[0], reads=status[1])
    if not arm_v or not twin_v or not spreads05 or any(w not in arm_v or w not in twin_v for w in wirings):
        return dict(status=NOT_READ, reads=['the values at the pulse, the twin at 0.5 s or its spreads'])
    rec = pulse_moves({w: arm_v[w] for w in wirings}, {w: twin_v[w] for w in wirings}, spreads05, stages,
                      min_wirings=min_wirings)
    return dict(status='read', wirings=list(wirings), min_wirings=int(min_wirings), **rec)


def _fall_record(F, setting: str, mega_s, famp, stages, spreads, pv, guard, g_pv, g_spreads, flags,
                 status: Tuple[str, List[str]]) -> Tuple[dict, dict]:
    """A setting's fall against the family at the pulse (E136's `classify` as E139 reads it, on T against the held-out
    half, the spreads over the family's eight wirings, rule 3's guard on every view, the panels on hand), or its status:
    (the record, the classify record)."""
    if status[0] != 'read':
        return dict(status=status[0], reads=status[1]), {}
    if not mega_s or not famp:
        return dict(status=NOT_READ, reads=['the values at the pulse']), {}
    g = None
    if guard.get('family') and guard.get(setting):
        g = dict(mega={F.FAMILY: guard['family'], setting: guard[setting]},
                 panels={F.FAMILY: g_pv.get('family', {}), setting: g_pv.get(setting, {})}, spreads=dict(g_spreads))
    c = F.classify(setting, stages, {F.FAMILY: famp, setting: mega_s},
                   {F.FAMILY: pv.get('family', {}), setting: pv.get(setting, {})}, dict(spreads),
                   {setting: flags.get(setting, {}), F.FAMILY: flags.get('family', {})}, {}, None, g)
    rec = dict(status='read', improves=c['improves'], cls=c['cls'], megamat=c['megamat'], reasons=c['reasons'],
               stage_worse=c['stage_worse'], guard_worse=c['guard_worse'], panel_worse=c['panel_worse'],
               panel_missing=c['panel_missing'], panels=c['panels'])
    return rec, c


def classes_of(F, S: Mapping, reads: pd.DataFrame, ivals: Optional[Mapping], level: float,
               identity_exact: bool) -> dict:
    """The classes, the letter and part P's arms from the score's values (the rulings' edits 4, 5, 7 and 8), as
    `part_score` gives them or planted. `S` holds 'stages'; 'mega' and 'mega_pn' (per arm its megamat values at the
    pulse against the held-out half, E136's `megamat_values`, the boutons and claws in the window of record, the PN
    dendrites over the lab's window / over 0.5 to 3 s); 'twins' (per base its twin's at 0.5 s) and 'spreads05' (over
    the family's twin's eight wirings); 'spreads' and 'spreads_pn' (over the family's eight wirings at the pulse:
    'stage', 'downstream', the stages and each held-out panel's 'input/panel/condition'); 'guard', 'guard_pn' and
    'g_spreads', 'g_spreads_pn' (rule 3's guard: per arm the values on every view, with their spreads); 'pv' and 'g_pv'
    (per arm the panels on hand, E136's `panel_values`, on the measure and on every view); 'flags' (per arm, per wiring
    its APL16 read's realism flag); 'fall' (the rows of `model_fall`). Every class needs every read it names on hand
    ('not read' before; `class_status`), and none reads a wiring whose hold fails (HOLD_FAILS; `failed_holds`); with
    one on a base the letter waits. `reads` is reads_table's."""
    stages = tuple(S['stages'])
    W, T = tuple(F.WIRINGS), tuple(F.T_WIRINGS)
    have = set(reads.tag.astype(str)) if len(reads) and 'tag' in reads else set()
    fh = failed_holds(reads)
    bad = failed_tags(fh)
    mega, mega_pn, twins = S['mega'], S['mega_pn'], S['twins']
    flags, fall = S['flags'], S['fall']

    def tags(*groups) -> List[str]:
        return [read_tag(ReadPt(a, p, w)) for a, p, ws in groups for w in ws]

    def status(*groups) -> Tuple[str, List[str]]:
        return class_status(tags(*groups), have, bad)

    def on_hand(arm: str, panel: str) -> bool:
        return all(t in have for t in tags((arm, panel, W)))

    classes: Dict[str, dict] = {}
    falls: Dict[str, dict] = {}
    for a in ARMS:
        rec = dict(arm=a.name, base=a.base, adaptation=a.adaptation)
        st = status((a.name, 'megamat', W))
        key = 'pulse_and_adaptation' if a.adaptation else 'pulse_moves'
        rec[key] = _pm_record(mega.get(a.name), twins.get(a.base), S['spreads05'], stages, W, MOVE_MIN_WIRINGS, st)
        if a.adaptation:
            rec[key]['description'] = ("the pulse and the adaptation together against the base's 0.5 s twin: a "
                                       "description, in no letter")
        rec['pulse_moves_t'] = _pm_record(mega.get(a.name), twins.get(a.base), S['spreads05'], stages, T,
                                          MOVE_MIN_WIRINGS_T, status((a.name, 'megamat', T)))
        if a.name in P_SETTINGS:
            st = status((a.name, 'megamat', W), ('family', 'megamat', W))
            rec['fall'], _ = _fall_record(F, a.name, mega.get(a.name), mega.get('family'), stages, S['spreads'],
                                          S['pv'], S['guard'], S['g_pv'], S['g_spreads'], flags, st)
            falls[a.name] = rec['fall']
            # the full class by E139 at the pulse: its APL16 reads (the realism) and the panels on hand
            groups = [(x, p, W) for x in (a.name, 'family') for p in ('megamat', 'apl16')]
            groups += [(x, p, W) for x in (a.name, 'family') for p in PART_PANELS['P'] if on_hand(x, p)]
            st_full = status(*groups)
            rec['fall_class'] = (rec['fall']['cls'] if st_full[0] == 'read' and rec['fall'].get('status') == 'read'
                                 else st_full[0] if st_full[0] != 'read' else rec['fall'].get('status'))
        if a.adaptation:
            base, fam = a.base, 'family'
            st = status((a.name, 'megamat', W), (base, 'megamat', W), (fam, 'megamat', W), (a.name, 'apl16', W),
                        (base, 'apl16', W))
            if st[0] != 'read':
                rec['free'] = dict(status=st[0], reads=st[1])
            elif not mega.get(a.name) or not mega.get(base) or not S['spreads']:
                rec['free'] = dict(status=NOT_READ, reads=['the values at the pulse'])
            else:
                rec['free'] = is_free(mega[a.name], mega[base], S['spreads'], stages, flags.get(a.name, {}),
                                      flags.get(base, {}), T, W)
            st = status((a.name, 'apl16', W), (base, 'apl16', W))
            if st[0] != 'read':
                rec['bounds_late'] = dict(status=st[0], reads=st[1])
            else:
                rows = reads[reads.panel.astype(str) == 'apl16']
                rec['bounds_late'] = bounds_late(rows[rows.arm.astype(str) == a.name],
                                                 rows[rows.arm.astype(str) == base], level, W)
            st = status((a.name, 'megamat', W))
            if st[0] != 'read':
                rec['gives_the_fall'] = dict(status=st[0], reads=st[1])
            else:
                x = fall[fall.arm.astype(str) == a.name] if len(fall) and 'arm' in fall else pd.DataFrame()
                rec['gives_the_fall'] = gives_the_fall(x, ivals, W)
        classes[a.name] = rec
    waits = letter_waits_of(fh)
    L = letter_of({b: classes[b]['pulse_moves'] for b in BASES}, falls, identity_exact, waits)
    # the letter with the PN dendrites over 0.5 to 3 s (the rulings' edit 5): the bases' "the pulse moves a stage" and
    # the settings' falls on those rows, the other stages as of record
    pm_pn = {b: _pm_record(mega_pn.get(b), twins.get(b), S['spreads05'], stages, W, MOVE_MIN_WIRINGS,
                           status((b, 'megamat', W))) for b in BASES}
    falls_pn = {s: _fall_record(F, s, mega_pn.get(s), mega_pn.get('family'), stages, S['spreads_pn'], S['pv'],
                                S['guard_pn'], S['g_pv'], S['g_spreads_pn'], flags,
                                status((s, 'megamat', W), ('family', 'megamat', W)))[0] for s in P_SETTINGS}
    L_pn = letter_of(pm_pn, falls_pn, identity_exact, waits)
    near = near_ties_of(classes, L['letter'], L_pn['letter'])

    def given(a, k, flag):
        v = classes[a.name].get(k) or {}
        return v.get('status') == 'read' and bool(v.get(flag))

    beside_d = [a.name for a in ARMS if a.adaptation and given(a, 'gives_the_fall', 'gives')]
    beside_e = [a.name for a in ARMS if a.adaptation and given(a, 'free', 'free') and given(a, 'bounds_late', 'bounds')]
    mp = {s: mega[s] for s in P_SETTINGS if mega.get(s)}
    return dict(classes=classes, moved_any=L['moved_any'], falls_stand=L['falls_stand'], outcome=L['letter'],
                letter_waits=waits, letter_pn_record=L_pn['letter'],
                pn_record=dict(pulse_moves=pm_pn, falls=falls_pn, moved_any=L_pn['moved_any'],
                               falls_stand=L_pn['falls_stand']),
                near_ties=near, outcomes_beside=dict(d=beside_d, e=beside_e),
                part_p_arms=part_p_rule(L['moved_any'], mp, mega.get('family', {})),
                part_p_candidates=part_p_candidates(mp, mega.get('family', {})), failed_holds=fh)


def model_change_by_odor(run, wiring: str) -> List[dict]:
    """Beside: the model's change from early to late by odor at the boutons and claws, in its own units (each odor's
    mean over units of the window's change from the pre-odor level, E90's `stage_units` with the window), APL on."""
    from experiments import E90_model_stages as E90
    st = run.conditions['on']
    rows = []
    for s, stage in (('bouton', 'pn_bouton'), ('claw', 'kc_claw')):
        e = E90.stage_units(st, s, FALL_WINDOWS[0]).mean()
        l_ = E90.stage_units(st, s, FALL_WINDOWS[1]).mean()
        rows += [dict(wiring=wiring, stage=stage, odor=o, early=float(e[o]), late=float(l_[o]),
                      late_minus_early=float(l_[o] - e[o])) for o in e.index]
    return rows


def window_against_window(F, stages: Sequence[str], arm: str, window: str, half: Optional[str]
                          ) -> Optional[Dict[str, Dict[str, float]]]:
    """An arm's megamat reads with the boutons and claws in `window` (`window_view`) against the flies' populations of
    the same window (E173's `flies_for`: its window populations at the stage's criterion, the PN dendrites and somata
    as recorded), a half of them (None: all), as E173's `score_window` reads a saved model (E136's `StageLoss`); per
    wiring its stage error and each stage's error (E136's `megamat_values`); None while a read is missing."""
    from experiments import E173_stage_windows as E173M
    from kcq import stage_readings as R
    runs = {}
    for w in F.WIRINGS:
        run = load_read_run(read_tag(ReadPt(arm, 'megamat', w)))
        if run is None:
            return None
        runs[w] = window_view(run, window)
    fl = E173M.flies_for(window, half, stages)
    sc = F.StageLoss(tuple(stages), fl, R.require_lock(), split=False)(runs)
    return {w: dict(stage=float(sc[f'stage_error_{w}']), **{s: float(sc[f'{s}_error_{w}']) for s in stages})
            for w in F.WIRINGS}


def load_window_frame(tag: str, stage: str, window: str, condition: str = 'on',
                      dirs: Optional[Sequence[Path]] = None) -> Optional[pd.DataFrame]:
    """One saved window of one stage of a read ('<tag>_<on|acute_off>_<stage>_<window>_win.parquet', odors
    abbreviated); None if the read or the file is absent."""
    from kcq import stage_readings as R
    d = run_dir(tag, dirs)
    if d is None:
        return None
    f = d / f'{tag}_{R.CONDITION_FILE[condition]}_{stage}_{window}_win.parquet'
    return R._abbrev(pd.read_parquet(f)) if f.exists() else None


def pn_onset_diff(a: pd.DataFrame, b: pd.DataFrame) -> float:
    """The largest relative difference (`_rel_diff`) between two PN matrices (glomeruli x odors) on the same labels;
    inf where their labels differ."""
    a, b = a.copy(), b.copy()
    for x in (a, b):
        x.index, x.columns = x.index.map(str), x.columns.map(str)
    if set(a.index) != set(b.index) or set(a.columns) != set(b.columns):
        return float('inf')
    return _rel_diff(a, b.loc[a.index, a.columns])


def fitted_point_record(F, lock: Mapping) -> dict:
    """Whether E136's best point for the fitted model (its fit_<arm>.json 'best_z', whose best evaluation is the twin
    on the S wirings) and its classed point are the lock's point for the fitted base."""
    tn = BASES['fitted'].twin[1]
    p = F.out_dir() / f'fit_{tn}.json'
    f = _read_json(p)
    lz = lock_z(lock, 'fitted')

    def same(z) -> bool:
        return bool(z) and set(z) == set(lz) and all(abs(float(z[k]) - lz[k]) <= 1e-12 for k in lz)

    if not f:
        return dict(fit=p.name, found=False, lock_z=lz)
    return dict(fit=p.name, found=True, best_eval=f.get('best_eval'), best_z=f.get('best_z'),
                classed_z=f.get('classed_z'), lock_z=lz, best_is_lock_point=same(f.get('best_z')),
                classed_is_lock_point=same(f.get('classed_z')))


def twins_record(F, twin_name: Mapping[str, str], lock: Mapping) -> Tuple[dict, dict]:
    """The rulings' edits 5 and 8: `twins`, per base the source of its 0.5 s twin on each wiring (the run's source and
    tag, and whether it is a read held exactly or, for a fitted arm on the S wirings, its fit's best evaluation, held
    within 0.5 % of its targets), with, for the fitted model, `fitted_point_record`; and `pn_onset_vs_twin`, per base
    and wiring the largest relative difference between the base's read at the pulse over the PN onset window, APL on,
    and its twin's PN window (the PN rates are made before the calyx and should not see the hold)."""
    tw, pn = {}, {}
    for b, tn in twin_name.items():
        src, diffs = {}, {}
        for w in F.WIRINGS:
            runs = F.megamat_runs(tn, [w], 'held')
            r = (runs or {}).get(w)
            if r is None:
                src[w] = None
                continue
            src[w] = dict(source=str(r.source), tag=str(r.tag),
                          kind=("its fit's best evaluation (held within 0.5 % of its targets)"
                                if F.fitted_arm(tn) and w in F.S_WIRINGS else 'a read held exactly'))
            a = load_window_frame(read_tag(ReadPt(b, 'megamat', w)), 'pn', 'onset', 'on')
            if a is not None:
                diffs[w] = pn_onset_diff(a, r.conditions['on']['pn_win'])
            del r, runs
        tw[b] = dict(name=tn, by_wiring=src)
        pn[b] = diffs
    tw['fitted']['point'] = fitted_point_record(F, lock)
    return tw, pn


def e173_outcome(path: Optional[Path] = None) -> Optional[dict]:
    """E173's outcome where its classes.json gives one (results/E173_stage_windows/classes.json 'outcome'), with its
    near-ties, the file's sha256 and the ruling's reading of it (RULINGS' departure e173_letter); None before."""
    p = H.shared_dir() / 'results' / E173 / 'classes.json' if path is None else Path(path)
    d = _read_json(p)
    o = d.get('outcome')
    if not o:
        return None
    rec = dict(o) if isinstance(o, dict) else dict(outcome=o)
    rec.update(near_ties=d.get('near_ties'), sha256=_sha256_file(p),
               reading=RULINGS['departures']['e173_letter'])
    return rec


def part_score(log=print) -> dict:
    """The score under the committed lock and the committed rulings' record (`require_rulings`), with part I made
    again, exact, for every code digest among the reads (`require_identity_of_reads`, whose result the letter's (z)
    reads). Every arm's reads are registered with E136's score functions (`register`) in each window, with the PN
    dendrites over the windows of PN_BESIDE, and through the kernel. On strength by odor (E139's measure), against the
    held-out half, all flies and the fit half on the eight wirings (score_megamat.csv; `pn_window` the PN dendrites'
    window): the megamat stages at the pulse in every window, the PN dendrites over the lab's window; the PN dendrites
    over 0.5 to 3 s and over 0 to 0.5 s beside, the other stages as of record; the somata through E82's kernel beside
    (window 'kernel', in no class); the twins at 0.5 s. The held-out panels and the APL16 rows at the pulse (E136's
    `score_panels`, `apl16_rows`, with the late shares and the APL effect beside, also through the kernel;
    score_panels.csv, score_apl16.csv); the model's fall over the pulse with the regions each window keeps, and its
    change by odor (score_fall.csv, score_change_by_odor.csv); each window against the flies' same window
    (`window_against_window`, score_window_against_window.csv, a description). The classes, the letter and part P's
    arms by `classes_of` (the rulings' edits 4, 5, 7 and 8), with `twins_record` and E173's outcome beside
    (classes.json)."""
    from experiments import E139_normalization_ladder as E139
    from kcq import stage_readings as R
    t0 = time.time()
    lock = require_lock()
    rul = require_rulings(lock)
    level = float(lock['classes']['bounds_the_late_firing']['level'])
    reads = reads_table()
    ident = require_identity_of_reads(lock, reads)
    halves = ('held', None, 'fit')
    with e136() as F:
        F.require_gate()
        stages = stages_read(F)
        wins = list(windows_for('megamat')[0])
        mwins = [w for w in wins if w != LAB]
        names = {a.name: {w: variant_name(a.name, w) for w in mwins} for a in ARMS}
        pn_names = {a.name: {p: variant_name(a.name, pn_view(p)) for p in PN_BESIDE} for a in ARMS}
        kernel_names = {a.name: variant_name(a.name, 'kernel') for a in ARMS}
        register(F, [n for d in names.values() for n in d.values()] + [n for d in pn_names.values()
                                                                        for n in d.values()]
                 + list(kernel_names.values()))
        E139.register_variants(F, [BASES['calyx1000'].twin[1]])
        twin_name = {b: (F.FAMILY if BASES[b].twin[0] == 'E134' else BASES[b].twin[1]) for b in BASES}
        # the megamat stages: every window and half, the PN dendrites over the lab's window; the PN dendrites over
        # 'record' and 'onset' beside; the somata through the kernel beside; the twins at 0.5 s
        mrows, mega_all, mega_pn_all = [], {}, {}

        def rows_of(arm: str, window: str, pn_window: str, half: Optional[str], name: str):
            sc = F.score_megamat(name, stages, half, F.WIRINGS)
            if sc is None:
                return None
            vals = F.megamat_values(sc, stages, F.WIRINGS)
            lab = dict(arm=arm, window=window, pn_window=pn_window, half=half or 'all')
            mrows.extend(dict(lab, wiring=wi, **x) for wi, x in vals.items())
            mrows.append(dict(lab, wiring='common', stage=sc['stage_error'], **{s: sc[f'{s}_error'] for s in stages}))
            return vals

        for a in ARMS:
            for half in halves:
                for w in mwins:
                    v = rows_of(a.name, w, LAB, half, names[a.name][w])
                    if v is not None:
                        mega_all[(a.name, w, half or 'all')] = v
                for p in PN_BESIDE:
                    v = rows_of(a.name, RECORD, p, half, pn_names[a.name][p])
                    if v is not None:
                        mega_pn_all[(a.name, p, half or 'all')] = v
                rows_of(a.name, 'kernel', LAB, half, kernel_names[a.name])
        guard, guard_pn = {}, {}
        for a in ARMS:
            sc = F.score_megamat(names[a.name][RECORD], stages, 'held', F.WIRINGS, views=None)
            if sc is not None:
                guard[a.name] = F.megamat_values(sc, stages, F.WIRINGS)
        for b in BASES:
            sc = F.score_megamat(pn_names[b][RECORD], stages, 'held', F.WIRINGS, views=None)
            if sc is not None:
                guard_pn[b] = F.megamat_values(sc, stages, F.WIRINGS)
        twins = {}
        for b, tn in twin_name.items():
            sc = F.score_megamat(tn, stages, 'held', F.WIRINGS)
            if sc is not None:
                twins[b] = F.megamat_values(sc, stages, F.WIRINGS)
                for wi, x in twins[b].items():
                    mrows.append(dict(arm=f'{b}@0.5s', window='model 0 to 0.5 s', pn_window=LAB, half='held',
                                      wiring=wi, **x))
        twin_src, pn_onset = twins_record(F, twin_name, lock)
        mega = {a.name: mega_all[(a.name, RECORD, 'held')] for a in ARMS if (a.name, RECORD, 'held') in mega_all}
        mega_pn = {a.name: mega_pn_all[(a.name, RECORD, 'held')] for a in ARMS
                   if (a.name, RECORD, 'held') in mega_pn_all}

        def spreads_of(fam: Mapping[str, Mapping[str, float]], keys: Sequence[str]) -> Dict[str, float]:
            return {k: F._sd(v[k] for v in fam.values()) for k in keys} if fam else {}

        spreads05 = spreads_of(twins.get('family', {}), ['stage', *stages])
        spreads = spreads_of(mega.get('family', {}), ['stage', 'downstream', *stages])
        spreads_pn = spreads_of(mega_pn.get('family', {}), ['stage', 'downstream', *stages])
        g_spreads = spreads_of(guard.get('family', {}), ['stage', *stages])
        g_spreads_pn = spreads_of(guard_pn.get('family', {}), ['stage', *stages])
        # the held-out panels on hand, on the measure and (the bases) on every view, with their spreads over the
        # family's eight wirings at the pulse
        prow = [F.score_panels(names[a.name][RECORD]) for a in ARMS]
        panels = pd.concat([p for p in prow if len(p)], ignore_index=True) if any(len(p) for p in prow) else \
            pd.DataFrame()
        pv = {a.name: F.panel_values(panels, names[a.name][RECORD]) for a in ARMS}
        grow = [F.score_panels(names[b][RECORD], views=None) for b in BASES]
        g_panels = pd.concat([p for p in grow if len(p)], ignore_index=True) if any(len(p) for p in grow) else \
            pd.DataFrame()
        g_pv = {b: F.panel_values(g_panels, names[b][RECORD]) for b in BASES}
        for key in F.SCORED_PANELS:
            k = '/'.join(key)
            for sp in (spreads, spreads_pn):
                sp[k] = F._sd(pv['family'].get(key, {}).values())
            for sp in (g_spreads, g_spreads_pn):
                sp[k] = F._sd(g_pv['family'].get(key, {}).values())
        # the APL16 rows at the pulse
        arows, flags, parts, kparts = [], {}, {}, {}
        for a in ARMS:
            r = F.apl16_rows(names[a.name][RECORD])
            if len(r):
                r = r.assign(arm=a.name)
                x = reads[(reads.arm == a.name) & (reads.panel == 'apl16')] if len(reads) and 'arm' in reads else \
                    pd.DataFrame()
                for col in ('late_share_on', 'late_share_off', 'max_late_count_off', 'after_pulse_share_off'):
                    if col in x:
                        r[col] = r.wiring.map(dict(zip(x.wiring, x[col])))
                arows.append(r)
                flags[a.name] = F.realism_of(r)
            runs = {w: F.load_read(F.ReadPoint(names[a.name][RECORD], 'apl16', w, None)) for w in F.WIRINGS}
            parts[a.name] = {w: E139.apl_effect_parts(E139.run_outputs(x)) for w, x in runs.items() if x is not None}
            kr = {w: F.load_read(F.ReadPoint(kernel_names[a.name], 'apl16', w, None)) for w in F.WIRINGS}
            kparts[a.name] = {w: E139.apl_effect_parts(E139.run_outputs(x)) for w, x in kr.items() if x is not None}
        apl = pd.concat(arows, ignore_index=True) if arows else pd.DataFrame()
        # the model's fall over the pulse and the change by odor (megamat, APL on)
        flies = R.FlyCache()
        frows, crows = [], []
        for a in ARMS:
            for w in F.WIRINGS:
                run = load_read_run(read_tag(ReadPt(a.name, 'megamat', w)))
                if run is None:
                    continue
                for stage in FALL_STAGES:
                    try:
                        frows.append(dict(arm=a.name, wiring=w, stage=stage,
                                          **model_fall(run, stage, F.WIRINGS.index(w), flies)))
                    except Exception as e:   # a description: a reading that fails is recorded ('not read'), not fatal
                        frows.append(dict(arm=a.name, wiring=w, stage=stage, note=f'not read: {e!r}'[:300]))
                crows += [dict(arm=a.name, **r) for r in model_change_by_odor(run, w)]
        fall = pd.DataFrame(frows)
        # each window against the flies' same window (E173's populations by window), a description
        wrows = []
        for a in ARMS:
            for w in [x for x in mwins if x in E173_WINDOWS]:
                for half in ('held', None):
                    try:
                        vals = window_against_window(F, stages, a.name, w, half)
                    except Exception as e:   # a description: E173's window populations not on hand, say
                        wrows.append(dict(arm=a.name, window=w, half=half or 'all', note=f'not read: {e!r}'[:300]))
                        continue
                    if vals is None:
                        continue
                    for wi, x in vals.items():
                        wrows.append(dict(arm=a.name, window=w, half=half or 'all', wiring=wi, **x))
        pd.DataFrame(wrows).to_csv(out_dir() / 'score_window_against_window.csv', index=False)
        ivals = e173_fall_intervals()
        S = dict(stages=stages, mega=mega, mega_pn=mega_pn, twins=twins, spreads05=spreads05, spreads=spreads,
                 spreads_pn=spreads_pn, guard=guard, guard_pn=guard_pn, g_spreads=g_spreads, g_spreads_pn=g_spreads_pn,
                 pv=pv, g_pv=g_pv, flags=flags, fall=fall)
        K = classes_of(F, S, reads, ivals, level, bool(ident['exact']))
        pd.DataFrame(mrows).to_csv(out_dir() / 'score_megamat.csv', index=False)
        panels.to_csv(out_dir() / 'score_panels.csv', index=False)
        apl.to_csv(out_dir() / 'score_apl16.csv', index=False)
        fall.to_csv(out_dir() / 'score_fall.csv', index=False)
        pd.DataFrame(crows).to_csv(out_dir() / 'score_change_by_odor.csv', index=False)
        named = [dict(base=b, wiring=w, diff=d) for b, x in pn_onset.items() for w, d in x.items()
                 if not d <= PN_ONSET_NAMED]
        out = dict(lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'], stages=list(stages), measure=F.MEASURE,
                   windows=mwins, pn_windows=[LAB, *PN_BESIDE], spreads_05s=spreads05, spreads_pulse=spreads,
                   spreads_pulse_pn_record=spreads_pn, bound_level=level, **K,
                   twins=twin_src,
                   pn_onset_vs_twin=dict(by_base=pn_onset, named_above=PN_ONSET_NAMED, named=named),
                   apl_effect={a: v for a, v in parts.items()}, apl_effect_kernel={a: v for a, v in kparts.items()},
                   e173_outcome=e173_outcome(), e173_lock=e173_lock_check(), e173_intervals=ivals,
                   windows_against_windows="score_window_against_window.csv (E173's flies by window), a description",
                   kernel_rows="score_megamat.csv window 'kernel': the somata through E82's kernel, in no class",
                   identity_of_reads=ident)
        _write_json(out_dir() / 'classes.json', out)
        _write_json(out_dir() / 'provenance_score.json', dict(
            part='score', script=SCRIPT, lock_sha256=lock['sha256'], rulings_sha256=rul['sha256'],
            code_digests=sorted(ident['digests']), e134_lock=R.require_lock().get('sha256'),
            seconds=round(time.time() - t0, 1), host=_host(), time=_now(), **_commits()))
    log(f"score: outcome {K['outcome']} (PN over 0.5 to 3 s: {K['letter_pn_record']}), moved {K['moved_any']}, falls "
        f"stand {K['falls_stand']}, waits {K['letter_waits']}, near-ties {len(K['near_ties'])}, part P "
        f"{K['part_p_arms']} ({time.time() - t0:.0f} s)")
    return out


# ---------------------------------------------------------------------------
# the archive's variants

VARIANT_COLUMNS: Tuple[str, ...] = (
    'pulse', 'time_stim_end', 'time_end', 'bouton_ves_p', 'bouton_tau_r', 'kc_refractory_period', 'kc_adapt_inc',
    'kc_adapt_tau', 'z_aplpn', 'z_kckc', 'z_inhadd', 'z_inhsc', 'pn_inhadd', 'pn_inhsc', 'fixed_thr', 'wAPLKC_scale',
    'wKCAPL_scale', 'wAPLPN_scale', 'wPNAPL_scale', 'wKCKC_scale', 'off_fixed_thr', 'off_wAPLKC_scale',
    'off_wKCAPL_scale', 'off_wAPLPN_scale', 'off_wPNAPL_scale', 'off_wKCKC_scale', 'thr_factor', 'apl_factor',
    'target_on', 'target_off', 'at_bound_thr', 'at_bound_apl', 'hold_n_sims', 'rate_on', 'rate_off', 'max_count_on',
    'max_count_off', 'input_sha256', 'host', 'lane', 'time', 'queue_commit', 'pyolfsysm_commit')
# the hold's columns taken from each read's run.json (its 'hold'), as E178's HOLD_FROM_RUN
HOLD_FROM_RUN: Dict[str, str] = {'thr_factor': 'thr_factor', 'apl_factor': 'apl_factor', 'target_on': 'target_on',
                                 'target_off': 'target_off', 'at_bound_thr': 'at_bound_thr',
                                 'at_bound_apl': 'at_bound_apl', 'hold_n_sims': 'n_sims'}


def run_params(d: Mapping) -> Dict[str, object]:
    """A read's parameters from its run.json (`save_read`'s info), as E178's `run_params` takes them, with the arm's
    kwargs: both conditions' absolute parameters ('off_' with APL off), the coordinates ('z_'), the arm's kwargs,
    pn_inhadd and pn_inhsc, the pulse and its timing, and the hold's factors, targets, bounds and number of
    simulations."""
    out: Dict[str, object] = {}
    out.update({k: v for k, v in (d.get('params') or {}).items()})
    out.update({f'off_{k}': v for k, v in (d.get('params_off') or {}).items()})
    out.update({f'z_{k}': v for k, v in (d.get('z') or {}).items()})
    out.update({k: v for k, v in (d.get('arm_kws') or {}).items()})
    mk = d.get('model_kws') or {}
    out.update({k: mk[k] for k in ('pn_inhadd', 'pn_inhsc') if k in mk})
    if 'pulse' in d:
        out['pulse'] = d['pulse']
    out.update({k: v for k, v in (d.get('timing') or {}).items()})
    h = d.get('hold') or {}
    out.update({c: h[k] for c, k in HOLD_FROM_RUN.items() if k in h})
    return out


def write_variants(arch: Optional[Path] = None) -> pd.DataFrame:
    """variants.csv in out_dir(), for the model-output archive's params.csv: one row per read the archive holds
    (read/<tag>_run.json), with the tag, the arm (as 'variant'), its base and adaptation, the panel and wiring, and
    VARIANT_COLUMNS: the parameters from the run's run.json (`run_params`: both conditions' absolute parameters, 'off_'
    with APL off; the coordinates; the kwargs passed through; the pulse's timing; the hold), the rest (the rates, the
    largest counts, the input's sha256, where, when and the commits) from the tag's row in the reads. A reads table is
    an index: rows rewritten before 2026-12-12 hold floats moved in their last digits (unresolved_issues.md)."""
    arch = Path(arch) if arch is not None else archive_dir()
    reads = reads_table()
    reads = reads.set_index('tag') if len(reads) else pd.DataFrame()
    rows, unread = [], []
    for q in sorted((arch / 'read').glob('*_run.json')):
        d = json.loads(q.read_text())
        tag = str(d.get('tag') or q.name[:-len('_run.json')])
        if not len(reads) or tag not in reads.index:
            unread.append(tag)
            continue
        pt = parse_tag(tag)
        a = ARM_BY_NAME.get(pt.arm)
        row = reads.loc[tag]
        frun = run_params(d)
        r = dict(tag=tag, variant=pt.arm, arm=pt.arm, base=a.base if a else d.get('base'),
                 kind=a.adaptation if a else d.get('adaptation'), panel=pt.panel, wiring=pt.wiring, part='read',
                 subdir='read', reading=d.get('reading', 'read'), model=d.get('model'))
        r.update({c: (frun[c] if c in frun else row[c] if c in row.index else None) for c in VARIANT_COLUMNS})
        rows.append(r)
    if unread:
        raise RuntimeError(f'runs in the archive with no row in the reads: {unread[:5]}')
    df = pd.DataFrame(rows)
    df.to_csv(out_dir() / 'variants.csv', index=False)
    return df


# ---------------------------------------------------------------------------
# CLI

def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', required=True,
                    choices=('step0', 'lock', 'identity', 'rulings', 'M', 'Y', 'P', 'score', 'variants', 'list'))
    ap.add_argument('--lane', help="a lane's name (parts M, Y, P): '<host>' or '<host>-<n>'")
    ap.add_argument('--reverse', action='store_true', help="take the part's reads from the far end")
    ap.add_argument('--reclaim', action='store_true', help='take a claimed read (only after its lane is known dead)')
    ap.add_argument('--max-rss-gb', type=float, default=DEFAULT_MAX_RSS_GB,
                    help=f'exit {EXIT_RESTART} after a read once the memory passes this (0: never)')
    ap.add_argument('--arms', nargs='+', help="part P's arms in place of the score's")
    ap.add_argument('--wirings', nargs='+', help='part I: these wirings only (and not the E90 check)')
    ap.add_argument('--again', action='store_true',
                    help='part I made again by the code as it stands, in full, beside the first files')
    a = ap.parse_args(argv)
    if a.again and a.part != 'identity':
        ap.error('--again is for --part identity')
    if a.part == 'step0':
        part_step0()
    elif a.part == 'lock':
        make_lock()
    elif a.part == 'identity':
        if a.again and a.wirings:
            ap.error('--again makes both identities in full: no --wirings')
        part_identity(a.wirings, again=a.again)
    elif a.part == 'rulings':
        make_rulings_record()
    elif a.part in PART_PANELS:
        if not a.lane:
            ap.error('--lane is required for the lanes')
        part_lane(a.part, a.lane, reverse=a.reverse, reclaim=a.reclaim, max_rss_gb=a.max_rss_gb or None,
                  arms=a.arms)
    elif a.part == 'score':
        part_score()
    elif a.part == 'variants':
        write_variants()
    elif a.part == 'list':
        part_list()


if __name__ == '__main__':
    main()

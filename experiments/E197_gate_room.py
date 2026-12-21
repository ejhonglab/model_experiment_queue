#!/usr/bin/env python3
"""E197, what megamat's gate can still tell at a bar of 0.063, and where room is left: the saved models with each
megamat stage, each set of stages and each odor's entry put at the flies' own values, at both pulses and through the
flies' sampling, with the room at the held-out somata and what their strength by odor follows (experiment_priorities.md
E197; planned by a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36; notes/E196_to_E199_entries_
planner.md; moved in by hal 2026-12-21 10:54 as second; claimed by atlas 2026-12-21 10:56; code by atlas's Opus code
subagent).

No simulation, no fit and no search: the recordings and the saved runs only, and no class of record changes. The bar is
megamat's 0.063 (Tom, 2026-12-20 10:40); no measure, bar, class or yardstick changes.

Definitions (the entry's; fixed in experiments/E197_lock.json before any value is read; OPEN_POINTS say where the code
chose a reading the entry does not give):
- the settings (SETTINGS, NAMES): the unrefitted family, the fitted model (E136's A1) and the fitted model with the
  depletion at 0.01 and the firing ceiling (E181's 'fitted-dep0.01-ceil3'), each at the half-second pulse and at the
  flies' pulses, from saved runs, read through E136's score path (E139's measure, strength by odor) under the names
  E181's score registers (`registered`);
- the wirings: T (P3, P4, M2, M3); a stage's value the mean over T of each wiring's error; megamat's stage error the
  mean over T of each wiring's root mean square of its four stages' errors (E136's, E143's);
- the halves: E136's split of each stage's flies (seed 0; the fit half and the held-out half); the model read against
  a half as E136 reads it (the half's flies set the curve and the noise), in all the stage's flies' one-fly units;
- "stage-perfect": a setting's strength-by-odor view at a stage replaced by the fit half's mean view, read against the
  held-out half; each of the 15 sets of megamat's four stages; with the halves exchanged beside;
- "entry-perfect": one odor's entry at one stage (both strength parts of that odor) put at the fit half's value;
- through the flies' sampling: E143's 1000 resamples (seed 0), drawn within each half (`within_half_draws`;
  OPEN_POINTS resamples); E143's own draws split by position beside; the share on which a fall exceeds the bar;
- a panel's room: the fitted model's error at a held-out panel less the error of one half of the panel's flies as the
  prediction for the other, in units of the panel's own spread (PANEL_SPREADS);
- the four features of the recorded ORN input (FEATURES): the summed input, the largest glomerulus's input, the
  effective number of glomeruli (E140's breadth: the participation ratio of the positive part) and the summed input
  weighted by each glomerulus's share of the hemibrain's claws; each fitted as a line over megamat's 16 odors other
  than aa against megamat's soma flies, read on validation2's and the mixtures' odors against each half of their
  flies, beside the fitted model's somata and N_RANDOM features with random weights by glomerulus.

Design (CLI `--part`):
- lock (no value read): experiments/E197_lock.json and results/E197_gate_room/lock.json, the same bytes; commit it;
- step0 (the identity; the stop rule): the saved scores return the stage table of record for the three settings at
  both pulses (QUOTED), and this code's reading returns the saved scores; else outcome (z) and nothing more runs;
- read: each setting's strength parts per pulse, half, wiring and stage, the flies' parts, and the panels' parts, saved
  under outputs/E197_gate_room/ (`part_read`);
- a, b, c, d: parts A (stage-perfect), B (entry-perfect), C (the held-out somata's room), D (the input's features);
- score: the classes and the outcomes (classes.json); writeup: the note's tables (writeup.json, writeup_*.csv).

Holds (CLAUDE.md, the entry): no simulation, no model run, no olfsysm change; nothing fitted (but the lines of part D,
fixed in the lock, on megamat only), searched or chosen; no class of record changes; only Pratyush's hemibrain;
Remy's processed data without the bouton fly 2022-10-21 fly02; only Yang's processed products; the mixtures read, not
fitted; validation2 has served once as a test set (E138), and nothing here is chosen from that regression's classes.

Concentrations: megamat at 10^-3. The APL16 rows involve paa, euc and -aPine at stand-in ORN concentrations
(H.APPROX_CONC_NOTE).

Usage (from the repository root, with -m; a few threads, under nice):
    ./venv/bin/python -u -m experiments.E197_gate_room --part lock        # then commit experiments/E197_lock.json
    OMP_NUM_THREADS=8 OMP_THREAD_LIMIT=8 nice -n 10 ./venv/bin/python -u -m experiments.E197_gate_room \\
        --part step0|read|a|b|c|d|score|writeup|all
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import socket
import time
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E197_gate_room'
SCRIPT = 'experiments/E197_gate_room.py'
LOCK_NAME = 'lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E197_lock.json'
CANONICAL_NAME = "what megamat's gate can still tell at its bar, and where room is left"
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from hal 2026-12-21 10:36'
PLAN_NOTE = 'notes/E196_to_E199_entries_planner.md'
ENTRY = ("experiment_priorities.md item E197 (" + PLAN_NOTE + "; planned by " + PLANNER + "; moved in by hal "
         "2026-12-21 10:54 as second; claimed by atlas 2026-12-21 10:56)")
DIRS: Dict[str, Path] = {}      # 'results', 'local' in tests

# ---------------------------------------------------------------------------
# the settings, pulses, wirings, stages

SETTINGS: Tuple[str, ...] = ('family', 'fitted', 'fitted_dep_ceil')
SETTING_WORDS: Dict[str, str] = {
    'family': 'the unrefitted family',
    'fitted': 'the fitted model (KC-KC x3.24, APL->bouton x0.155)',
    'fitted_dep_ceil': 'the fitted model with the depletion at 0.01 and the firing ceiling (E181)',
}
HALF, FLIES = 'half', 'flies'
PULSES: Tuple[str, ...] = (HALF, FLIES)
PULSE_WORDS: Dict[str, str] = {HALF: 'the half-second pulse', FLIES: "the flies' pulses"}
# the names E136's score functions read each setting under (E181's score of record registers them)
NAMES: Dict[Tuple[str, str], str] = {
    ('family', HALF): 'family',
    ('fitted', HALF): 'A1',
    ('fitted_dep_ceil', HALF): 'E181:fitted-dep0.01-ceil3-p05@record',
    ('family', FLIES): 'E175:family@record',
    ('fitted', FLIES): 'E175:fitted@record',
    ('fitted_dep_ceil', FLIES): 'E181:fitted-dep0.01-ceil3@record',
}
E181_ARMS: Tuple[str, ...] = ('fitted-dep0.01-ceil3', 'fitted-dep0.01-ceil3-p05')
T_WIRINGS: Tuple[str, ...] = ('P3', 'P4', 'M2', 'M3')
ALL_WIRINGS: Tuple[str, ...] = ('real', 'P1', 'P2', 'M1') + T_WIRINGS
STAGES: Tuple[str, ...] = ('pn_dendrite', 'pn_bouton', 'kc_claw', 'kc_soma')
STAGE_WORDS: Dict[str, str] = {'pn_dendrite': 'PN dendrites', 'pn_bouton': 'PN boutons', 'kc_claw': 'KC claws',
                               'kc_soma': 'KC somata'}
STRENGTH_PARTS: Tuple[str, ...] = ('strength/rate', 'strength/mean')
HALVES: Tuple[str, ...] = ('fit', 'held')
DIRECTIONS: Tuple[str, ...] = ('record', 'exchanged')   # record: the fit half predicts the held-out half

# ---------------------------------------------------------------------------
# the bar, the resamples, the panels

BAR = 0.063                     # megamat's bar (Tom, 2026-12-20 10:40)
QUARTER = BAR / 4.0             # part B lists the entries worth a quarter of the bar or more
N_BOOT, BOOT_SEED = 1000, 0     # E143's
PASS_SHARE = 0.5                # "passes the gate": a fall beyond the bar on more than half of the resamples
CI: Tuple[float, float] = (0.05, 0.95)
STEP0_QUOTED_TOL = 0.0005       # the stage table of record is quoted to three decimals
STEP0_PATH_TOL = 1e-9           # this code's reading against the saved scores
WITHOUT_ODOR = 'aa'
# the panels of part C (input, panel, condition), validation2's three sets of flies apart
PANEL_KEYS: Tuple[str, ...] = ('validation2/k', 'validation2/i', 'validation2/j', 'cmix', 'kmix', 'apl16/on',
                               'apl16/off')
PANEL_WORDS: Dict[str, str] = {
    'validation2/k': "validation2's baseline flies (set k, six)", 'validation2/i': "validation2's set i (eight)",
    'validation2/j': "validation2's set j (six)", 'cmix': 'the control mixtures', 'kmix': 'the kiwi mixtures',
    'apl16/on': 'the APL16 somata, APL on (control flies)', 'apl16/off': 'the APL16 somata, APL off (APL output '
    'blocked (TNT))'}
# each panel's own spread (the entry's: the family's eight wirings at 0.5 s, E136's and E139's classes); the kiwi
# mixtures' spread is E136's beside; sets i and j have no spread of record and are given in validation2's
PANEL_SPREADS: Dict[str, float] = {'validation2/k': 0.038, 'validation2/i': 0.038, 'validation2/j': 0.038,
                                   'cmix': 0.027, 'kmix': 0.117, 'apl16/on': 0.051, 'apl16/off': 0.090}
ROOM_TIMES = 5.0                # outcome (d): validation2's room more than five of its spreads
# part C's models at the half-second pulse (the held-out panels' readings of record): the family, the fitted model and
# the fitted model under the KCs' spikes with the boutons' input (E195's Sb)
PANEL_MODELS: Tuple[str, ...] = ('family', 'fitted', 'fitted_Sb')

# ---------------------------------------------------------------------------
# part D: the input's features

FEATURES: Tuple[str, ...] = ('summed', 'largest', 'effective_number', 'claw_weighted')
FEATURE_WORDS: Dict[str, str] = {
    'summed': 'the summed input',
    'largest': "the largest glomerulus's input",
    'effective_number': 'the effective number of glomeruli (E140)',
    'claw_weighted': "the summed input weighted by each glomerulus's share of the hemibrain's claws",
}
D_PANELS: Tuple[str, ...] = ('validation2/k', 'validation2/i', 'validation2/j', 'cmix', 'kmix')
N_RANDOM, RANDOM_SEED = 1000, 197
RANDOM_Q = 0.05                 # "lower than 95 % of the random features'"

# ---------------------------------------------------------------------------
# the classes and the outcomes (the entry's words)

CLASSES: Dict[str, str] = {
    'passes': ("passes the gate: a stage-perfect or entry-perfect setting falls by more than 0.063 against the "
               "held-out half, on more than half of the resamples"),
    'nearer': ("a feature is nearer: its error at a held-out panel is lower than the fitted model's by more than the "
               "panel's spread on both halves of the panel's flies, and lower than 95 % of the random features' (a "
               "lead, rule 4)"),
    'near_tie': 'a near-tie: the halves disagree; named, and it turns no letter',
}
OUTCOMES: Dict[str, str] = {
    'z': 'the identity fails (1 in 20); it stops',
    'a': 'at the half-second pulse no single stage made perfect passes the gate at the fitted model (9 in 10)',
    'b': 'no set of two stages passes on more than half of the resamples there (1 in 2)',
    'c': "at the flies' pulses a single stage made perfect passes (2 in 3)",
    'd': "validation2's room is more than five of its spreads (4 in 5)",
    'e': 'a feature is nearer at validation2 (1 in 5)',
}
STOP_RULE = 'step 0: if the saved scores do not return the stage table of record, outcome (z), and it stops'

# the stage table of record (megamat, strength by odor, one-fly units, T against the held-out half): E136's write-up
# tables (the flies), E139's and E136's classes (0.5 s), E175's and E181's notes (the flies' pulses), E181's note at
# 0.5 s; per row the four stages and megamat's stage error
QUOTED: Dict[str, Dict[str, float]] = {}

OPEN_POINTS: Tuple[Dict[str, str], ...] = ()


# ---------------------------------------------------------------------------
# folders and helpers

def out_dir() -> Path:
    """<shared>/results/E197_gate_room/ (or the test folder)."""
    raise NotImplementedError


def local_dir(part: str = '') -> Path:
    """outputs/E197_gate_room/[part] (or the test folder)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# pure functions (planted values in the tests)

def stage_sets(stages: Sequence[str] = STAGES) -> List[Tuple[str, ...]]:
    """The 15 non-empty sets of megamat's four stages, by size then in the stages' order."""
    raise NotImplementedError


def within_half_draws(sizes: Mapping[str, Tuple[int, int]], n_boot: int = N_BOOT, seed: int = BOOT_SEED
                      ) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """Per stage (in `sizes`' order) the resamples of its two halves: (n_boot x n_fit, n_boot x n_held) indices into
    each half, the fit half's drawn before the held-out half's, one generator."""
    raise NotImplementedError


def weights_of(draws: np.ndarray, n: int) -> np.ndarray:
    """References x flies weights of resamples (counts / size), with the unresampled half as the last row."""
    raise NotImplementedError


def part_errors(model: np.ndarray, means: np.ndarray, unit: float) -> np.ndarray:
    """References x rows: each model row's error on a part (RMS over the entries both define, over `unit`) against
    each reference mean (kcq.population_fit's score_rows, vectorized)."""
    raise NotImplementedError


def strength_errors(model: Mapping[str, np.ndarray], means: Mapping[str, np.ndarray], units: Mapping[str, float]
                    ) -> np.ndarray:
    """References x rows: strength by odor's error, the RMS of its two parts' errors."""
    raise NotImplementedError


def megamat_of(stage_errors: Mapping[str, np.ndarray]) -> np.ndarray:
    """Per reference, the mean over the wirings of each wiring's RMS of its stages' errors (each references x
    wirings)."""
    raise NotImplementedError


def perfect_falls(stage_errors: Mapping[str, np.ndarray], perfect: Mapping[str, np.ndarray],
                  sets: Sequence[Tuple[str, ...]]) -> pd.DataFrame:
    """References x sets: megamat's stage error of the setting less its error with the stages of each set made
    perfect (each stage's error then `perfect[stage]`, one per reference, the same on every wiring)."""
    raise NotImplementedError


def entry_falls(model: Mapping[str, Mapping[str, np.ndarray]], means: Mapping[str, Mapping[str, np.ndarray]],
                perfect: Mapping[str, Mapping[str, np.ndarray]], units: Mapping[str, Mapping[str, float]],
                stage_errors: Mapping[str, np.ndarray]) -> Dict[Tuple[str, int], np.ndarray]:
    """Per (stage, entry index) the references' falls of megamat's stage error with that entry (both strength parts)
    put at the perfect view's value."""
    raise NotImplementedError


def share_beyond(falls: np.ndarray, bar: float = BAR) -> float:
    """The share of resamples on which a fall exceeds the bar (the unresampled reference left out)."""
    raise NotImplementedError


def passes(share: float, threshold: float = PASS_SHARE) -> bool:
    """"Passes the gate": beyond the bar on more than half of the resamples."""
    raise NotImplementedError


def room(model_error: float, half_error: float, spread: float) -> float:
    """A panel's room: the model's error less the half-to-half error, in units of the panel's spread."""
    raise NotImplementedError


def input_features(inp: pd.DataFrame, claw_share: pd.Series) -> pd.DataFrame:
    """Per odor of an input (glomeruli x odors, spike deltas) the four features (FEATURES)."""
    raise NotImplementedError


def random_features(inp: pd.DataFrame, n: int = N_RANDOM, seed: int = RANDOM_SEED) -> pd.DataFrame:
    """Odors x n features with random weights by glomerulus (OPEN_POINTS random_weights)."""
    raise NotImplementedError


def line_view(feature_fit: pd.Series, target: Mapping[str, pd.Series], feature_read: pd.Series,
              read_odors: Sequence[str]) -> Dict[str, pd.Series]:
    """A feature's strength view on a panel's odors: per strength part the line fitted over the fit odors (feature
    against the flies' mean part), applied to the panel's odors and made a multiple of its mean over them."""
    raise NotImplementedError


def feature_nearer(feat: Mapping[str, float], fitted: Mapping[str, float], random: Mapping[str, np.ndarray],
                   spread: float) -> dict:
    """"A feature is nearer" on each half and on both."""
    raise NotImplementedError


def outcome_letters(identity_ok: bool, a_record: Mapping, flies_record: Mapping, rooms: Mapping,
                    nearer: Mapping) -> dict:
    """Each outcome read by itself: (z), (a) to (e)."""
    raise NotImplementedError


# ---------------------------------------------------------------------------
# the parts

def lock_contents() -> dict:
    """The lock: the definitions, settings, quoted table, bars, resamples, panels, features, classes, outcomes, the stop
    rule, the open points with the readings chosen, and the sha256 of the score files of record read."""
    raise NotImplementedError


def make_lock() -> dict:
    raise NotImplementedError


def require_lock() -> dict:
    raise NotImplementedError


def part_step0() -> dict:
    raise NotImplementedError


def part_read() -> dict:
    raise NotImplementedError


def part_a() -> dict:
    raise NotImplementedError


def part_b() -> dict:
    raise NotImplementedError


def part_c() -> dict:
    raise NotImplementedError


def part_d() -> dict:
    raise NotImplementedError


def part_score() -> dict:
    raise NotImplementedError


def part_writeup() -> dict:
    raise NotImplementedError


PARTS: Dict[str, object] = {}


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True)
    args = ap.parse_args(argv)
    raise NotImplementedError(args.part)


if __name__ == '__main__':
    main()

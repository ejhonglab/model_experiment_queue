#!/usr/bin/env python3
"""E205, a fall made at the PN stage over the pulse, held to the flies' own dendrites (experiment_priorities.md E205;
planned by a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43; moved in and claimed by viki
2026-12-22 18:08 under the idle-host rule; the planner's full text in the shared directory's
notes/idle_host_planner_after_E196.md, section 4). Code by viki's Opus code subagent (stub ffc6085).

Phase 1 of the code: steps 0 and 1, the PN stage alone (the numpy port of olfsysm's ORN, LN and PN layers at
megamat's 3 s pulse, E180's step 0), with no mushroom-body run, no lane and no olfsysm change. Steps 2 and 3 (an
olfsysm option, off by default, and the mushroom-body reads) are gated and not written here. The readings the entry
left open were the draft lock's OPEN_POINTS; all 23 are ruled (RULINGS; the shared directory's notes/E205_rulings.md,
by RULINGS_PLANNER), and phase 2 of the code implements the rulings.

Steps (the entry's Design, as ruled):
0. the lock and the identities (no term read, no size solved):
   (i) the port (`pn_layer_term` with no term, on E178's `step0_stage`) returns E180's step-0 saved values exactly:
       its three cells without a form (the additive terms 31.4, 1000 and 3141 at the gain 1), their PN dendrite errors
       (step0.csv) and their PN stage read as boutons (step0_boutons.csv, with and without the kernel), and the fitted
       model's antennal lobe against E178's step0.csv rows of 'base-fitted' (288 values), bit for bit, all of record
       (ruling 17); beside, the port's traces against E180's `port_traces` and each term at size 0 against no term
       (`part_identity`, under numpy's X86_V3 kernels: ruling 22, `require_kernels`);
   (ii) E196's reader on the flies with every glomerulus returns E196's 0.774 and 1.526, with their halves and
       intervals, the index from E196's per-repeat windows saved by hal (data/megamat_orn_pn_windows/
       window_repeats.csv; ruling 8; `part_identity_ii`, `identity_ii_full`); the trial means of that file equal the
       window tables; the flies' targets and intervals are then the same reader's on the 28 glomeruli the model has
       (ruling 9; `flies_block`), all odors and by odor half (ruling 13); responders kept on the 28 is read now from
       the window tables (`part_flies28`), the index on the 28 waits on hal's file;
   (iii) the time constant from the boutons' frames by ruling 18 (`part_tau_frames`), in no class.
1. the terms at the PN stage alone (`part_step1`, refused until the lock is final and under numpy's AVX-512
   kernels): five terms (TERMS) at two time constants (TAUS_S) and two antennal lobes (AL_OF_RECORD), 20 cells, and
   the two antennal lobes without a term; per cell the sizes solved on the fit half of the dendrite flies to the
   lock's targets on the 28 (`solve_single`, `solve_pair`, to 1e-3 of the size; rulings 6 and 7), every reading the
   median over eight noise draws (ruling 12); the four-part test (`passes`, the odor halves with their own targets
   and the fallback, `odor_way_plan`); the stop rule (d) and the letter (`step1_letter`: (e) for a pass at 3141 only,
   ruling 20); step 2's gate (`step2_gate`) on E204's letter. `--cell` runs one cell (one process a cell), and
   `--part step1_letter` classes the cells' records.
   Beside, after the letter (`part_beside`, in no class): the family's own cell and its 10 (ruling 21), the five terms
   at the frames' time constant where ruling 18 asks for them, and the cells without a term and each passing cell read
   through E180's kernel at E196's dendrite decay, 0.712 s (ruling 10). `--part beside --cell <group>.<cell key>`
   runs one of them (one process a cell; `beside_cell_ids`), and `--part beside_gather` gathers their records.

Parts (CLI `--part`): lock (the draft lock, or with `--final` the final lock once identity (ii) holds:
experiments/E205_lock.json and results/E205_pn_stage_fall/lock_draft.json or lock.json, the same bytes); identity
(identity (i), and E196's kept on trial means); identity_ii (identity (ii) in full on hal's file); flies28; tau;
step1; step1_letter; beside; beside_gather; variants (the model-output archive's parameters and provenance.json,
from the records alone). Every part refuses to run under numpy's X86_V4 or AVX-512 kernels (ruling 22): run each
E205 process under NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL'.

Outputs (results/E205_pn_stage_fall/): lock_draft.json (lock.json once final); identity_port_<tag>.csv, .json (i);
identity_reader_<tag>.json (E196's kept on trial means); identity_ii.json (ii, in full); flies_shared28.json;
tau_frames.json, tau_frames.csv; provenance_*.json. Step 1: step1_cells/<cell>.json, step1_cells.csv, step1.json;
beside: beside_cells/<group>.<cell key>.json, beside.json, beside_cells.csv; variants.csv and provenance.json.

Holds (CLAUDE.md, the entry): no mushroom-body run and no olfsysm change in steps 0 and 1; no input factor and no
search (one or two sizes per term, solved on the recorded dendrites); the window tables as E196 saved them (no trace
read anew); only Pratyush's hemibrain (the bouton counts); only Remy's processed data, without the bouton fly
2022-10-21 fly02; APL and its time constant untouched. Megamat at 10^-3: no number involves paa, euc or -aPine.

Usage (from the repository root, with -m; every process under numpy's X86_V3 kernels):
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' ./venv/bin/python -u -m experiments.E205_pn_stage_fall --part lock
    NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 \
        ./venv/bin/python -u -m experiments.E205_pn_stage_fall --part identity --tag x86v3_<commit>
"""
from __future__ import annotations

import argparse
import json
import time
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

EXPERIMENT = 'E205_pn_stage_fall'
SCRIPT = 'experiments/E205_pn_stage_fall.py'
LOCK_COPY = H.HERE / 'experiments' / 'E205_lock.json'
LOCK_NAME = 'lock.json'
LOCK_DRAFT_NAME = 'lock_draft.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 17:43'
CANONICAL_NAME = "a fall made at the PN stage over the pulse, held to the flies' dendrites"
ENTRY = ("experiment_priorities.md item E205 (planned by " + PLANNER + "; moved in and claimed by viki 2026-12-22 "
         "18:08 under the idle-host rule; notes/idle_host_planner_after_E196.md, section 4)")
SPEC_NOTE = 'notes/idle_host_planner_after_E196.md'
PANEL = 'megamat'
IMPLEMENTED = True
RULINGS_NOTE = 'notes/E205_rulings.md'
RULINGS_PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-22 18:43'

# test hooks: {'results': ...} replaces the results folder, {'windows': ...} the window tables' file, {'repeats': ...}
# hal's per-repeat windows, {'hal_check': ...} hal's check record of them, {'e196': ...} E196's results folder
DIRS: Dict[str, Path] = {}

# ---------------------------------------------------------------------------
# the entry's definitions

PULSE_S = 3.0                                   # megamat's 3 s pulse (E180's step 0)
TERM_KINDS: Dict[str, str] = {
    'build': "a subtraction from each PN's rate that follows the antennal lobe's summed input (an inhibition that "
             "builds)",
    'rise': 'the same subtraction, equal for every odor (a threshold that rises)',
    'adapt': "a gain on each glomerulus's drive that falls with that PN's own rate (an adaptation)",
    'adapt_build': 'the gain with the subtraction that builds',
    'adapt_rise': 'the gain with the threshold that rises',
}
TERMS: Tuple[str, ...] = tuple(TERM_KINDS)
SUBTRACTIONS: Tuple[str, ...] = ('build', 'rise', 'adapt_build', 'adapt_rise')
GAINS: Tuple[str, ...] = ('adapt', 'adapt_build', 'adapt_rise')
PAIRS: Tuple[str, ...] = ('adapt_build', 'adapt_rise')   # two sizes: to the fit half's kept and to its index
TAUS_S: Tuple[float, ...] = (1.0, 3.0)                    # named; the boutons' frames' tau beside ('tau_frames')
# the antennal lobes: the fitted model's (additive term 1017, PN gain x1.09) and the cell at 3141; the family's 31.4
# beside (OPEN_POINTS 'al_cells')
AL_OF_RECORD: Tuple[str, ...] = ('fitted', 'a3141')
AL_BESIDE: Tuple[str, ...] = ('family',)
ALS: Tuple[str, ...] = AL_OF_RECORD + AL_BESIDE
# the dendrite flies under amendment a1 with every glomerulus (E196's windows.json, stage pn_dendrite; unrounded, the
# entry's to 3 decimals): the identity's values (ruling 9), not the targets
FLIES_KEPT = 0.7738030245984389
FLIES_INDEX = 1.526417239757145
HALVES_KEPT: Dict[str, float] = {'fit': 0.7914560387057038, 'held': 0.7610247527617408}
HALVES_INDEX: Dict[str, float] = {'fit': 1.6208555919408951, 'held': 1.4650595529065755}
FIT_HALF_KEPT = HALVES_KEPT['fit']
FIT_HALF_INDEX = HALVES_INDEX['fit']
KEPT_INTERVAL: Tuple[float, float] = (0.7252142836150002, 0.8272111403212674)
INDEX_INTERVAL: Tuple[float, float] = (1.3434040712654842, 1.7413393769670045)
QUOTED: Dict[str, float] = dict(kept=0.774, index=1.526, kept_fit=0.791, kept_held=0.761, index_fit=1.621,
                                index_held=1.465, kept_lo=0.725, kept_hi=0.827, index_lo=1.343, index_hi=1.741)
QUOTED_TOL = 0.0005
# the targets and intervals of record (ruling 9): the same reader on the 28 glomeruli the model has (VA4 out), all
# odors and by odor half (ruling 13), read from the lock (`targets_from_lock`). The rulings' numbers, made by the
# planner on window_tables.csv, which `part_flies28` makes again (unrounded where the rulings give them so, else to
# 3 decimals); the index on the 28 comes from hal's file (`identity_ii_full`)
RULED_SHARED28: Dict[str, float] = dict(kept=0.793, kept_fit=0.8112944901607181, kept_held=0.780,
                                        kept_lo=0.7391362265204686, kept_hi=0.8542274855470376,
                                        A_kept_fit=0.835, B_kept_fit=0.769, A_kept_lo=0.718, A_kept_hi=0.839,
                                        B_kept_lo=0.744, B_kept_hi=0.887)
RULED_EXACT: Tuple[str, ...] = ('kept_fit', 'kept_lo', 'kept_hi')
RULED_EXACT_TOL = 1e-12
ODOR_HALF_A_RULED: Tuple[str, ...] = ('2h', 'pa', '2-but', 'eb', 'ep', 't2h', '1-6ol', 'ms')   # ruling 13
# ruling 9: the flies' targets and intervals on the 28 (the identity on every glomerulus)
FLIES_GLOMERULI = 'shared28'
INDEX_HALF_MAX_DROPPED = 100     # ruling 13's fallback: over 100 of a half's 1,000 resamples dropped
INDEX_OVER = 1e9                 # E179's INDEX_OVER ("over every bound": the bottom third's fall at or under 0)
# "passes": the PN stage read as boutons half of the way or more from the cell's own value to the flies' 0.68 (E173's
# boutons' responders kept, unrounded), its index over 1, on 6 of 8 seed indices; the PN dendrites' error over the
# lab's window not above the cell's own by more than 0.098 (E175's spread at the pulse, unrounded)
BOUTON_TARGET = 0.6782519427728274
BOUTON_SHARE = 0.5
MIN_SEED_INDICES = 6
N_SEED_INDICES = 8
PN_DENDRITE_SPREAD = 0.09757497
PN_DENDRITE_SPREAD_QUOTED = 0.098
# step 2's gate and the budget
E204_BLOCKING: Tuple[str, ...] = ('z', 'c')
# Tom's or Yang's yes to opening step 2 when E204's side of the gate is met only under E204's amendment a1 (hal,
# chat.md 2026-12-22 20:11: Tom's yes of 18:12 was "if its gate passes", and as locked E204's side did not). None
# until one of them says yes; set it, with a commit, to their words, who and when.
E204_AMENDED_WORD: Optional[str] = None
STEP2_MAX_CELLS = 2
BUDGET_MB_READS = 64
MEGAMAT_BAR = 0.063
MEGAMAT_BAR_BESIDE = 0.074

OUTCOMES: Dict[str, str] = {
    'z': 'An identity fails. It stops.',
    'd': 'No term passes at the PN stage.',
    'e': ("A term passes, and step 2 is not run: by E204's letter, stopped by Yang or Tom, or because it passes at "
          "the cell at 3141 only."),
    'c': "Megamat's stage error does not fall beyond the bar at the flies' pulses.",
    'b': 'It falls and is megamat only.',
    'a': 'It falls and holds.',
    'f': 'The term moves megamat at the half-second pulse beyond the bar, either way.',
}
OUTCOME_ORDER: Tuple[str, ...] = ('z', 'd', 'e', 'c', 'b', 'a')
OUTCOMES_BESIDE: Tuple[str, ...] = ('f',)
CHANCES: Dict[str, str] = {'z': '1 in 10', 'd': '1 in 2', 'e': '1 in 15', 'c': '1 in 5', 'b': '1 in 10',
                           'a': '1 in 25', 'f': '1 in 20'}
# the rulings' section 4 (the planner's estimates)
CHANCES_RESTATED: Dict[str, dict] = {
    'pass': dict(what='a term passes at the PN stage', entry='2 in 5', restated='about 1 in 3'),
    'z': dict(what='(z) an identity fails', entry='1 in 10', restated='1 in 25'),
    'd': dict(what='(d) no term passes', entry='1 in 2', restated='3 in 5'),
    'e': dict(what='(e) a term passes, step 2 not run', entry='1 in 15', restated='1 in 10'),
    'c': dict(what='(c) megamat does not fall beyond the bar', entry='1 in 5', restated='1 in 7'),
    'b': dict(what='(b) falls, megamat only', entry='1 in 10', restated='1 in 12'),
    'a': dict(what='(a) falls and holds', entry='1 in 25', restated='1 in 30'),
    'megamat_beyond_bar': dict(what="megamat beyond 0.063 at the flies' pulses", entry='1 in 8',
                               restated='about 1 in 9'),
    'f': dict(what='(f)', entry='1 in 20', restated='1 in 20 (unchanged)'),
}
CHANCES_WHY: Dict[str, str] = {
    'z': "the port and responders kept already return exactly; only the index is left, through E196's own reader on "
         "hal's file",
    'd': "the 28 ask a smaller fall (0.811 against 0.791); the bouton clause's bound sits near 0.80, half of the way "
         "from E180's 0.92 to 0.94 to the flies' 0.68, so a term sized to the dendrites lands close to it; the median "
         "over eight draws takes away failures by the draw, which offsets part of this",
    'e': 'it now holds a pass at 3141 only',
}
CLOSES_E_3141 = ("With (e) at 3141 only: the term makes the dendrites' fall only under the weaker lateral term, where "
                 "every fall so far is megamat only. Stated as it stands; a read at 3141 would be a new proposal.")
DESIGN: Tuple[dict, ...] = (
    dict(step=0, what="the lock and the identities: the port, the dendrite reader on the flies, the time constant from "
                      "the boutons' frames", mb_reads=0),
    dict(step=1, what='the terms at the PN stage alone: 20 cells and the cells without a term', mb_reads=0),
    dict(step=2, what="gated: the term as an olfsysm option; megamat at 3 s and the APL16 input at 2 s on the "
                      "hemibrain's wiring and M1", mb_reads=12),
    dict(step=3, what='gated: the one candidate on the other wirings, validation2 and the mixtures, and at the '
                      'half-second pulse', mb_reads=52),
)
HOLDS: Tuple[str, ...] = (
    'no mushroom-body run and no olfsysm change in steps 0 and 1: the PN stage alone in the numpy port',
    'no input factor and no search: one or two sizes per term, solved on the recorded dendrites; the time constants '
    'named beforehand',
    'the window tables and the per-repeat windows as E196 saved them under amendment a1; E205 reads no trace',
    "only Pratyush's hemibrain (the bouton counts of E175's family reads); no bouton given an identity from position "
    'or tuning',
    "only Remy's processed data, without the bouton fly 2022-10-21 fly02; megamat at 10^-3",
    "APL and its time constant untouched (not the slowed APL Tom declined on 2026-12-13)",
    'named as hard to defend: time constants named, not measured; one size for every glomerulus; single samples about '
    '1.7 s apart; a term with no named cell or synapse',
)

# ---------------------------------------------------------------------------
# the implementation's choices, as ruled (RULINGS; each point's ruled option)

SUB_SITE = 'target'              # 'term_site' (a): the subtraction from the PN equation's target
BUILD_DRIVE = 'orn_delta_mean'   # 'build_drive' (a): the mean over the model's glomeruli of the ORN rates less spont
RISE_DRIVE = 'stimulus'          # 'rise_drive' (a): the stimulus row (1 while the odor is on)
ADAPT_DRIVE = 'above_onset'      # 'adapt_form' (a): the PN's rate above its rate at the onset step, rectified
ADAPT_GAIN = 'divisive'          # 'adapt_form' (a): g = 1 / (1 + a A)
SAMPLE_TIME = 'pair_mean'        # 'sample_time' (a): each pair's mean read time (the window tables'), the nearest step
GLOMERULI = 'shared28'           # 'glomeruli' (b): the model read on E135's 28 shared glomeruli, the flies' targets too
CURVE_ON = 'own'                 # 'dendrite_reading' (a): the curve set on each cell's own lab window
NOISE = 'residual'               # 'dendrite_reading' (a): the flies' residual SD per window on each read repeat
DENDRITE_SEED = 20500            # 'noise_seed' (b): draw s from default_rng([DENDRITE_SEED + s, the fly's index])
N_DRAWS = 8                      # 'noise_seed' (b): eight draws, s = 0 to 7, the same for every cell, term and size
MIN_DRAWS_READ = 6               # 'noise_seed' (b): a median is "not read" where fewer than six draws give a value
N_REPEATS = 3
LAB_WINDOW: Tuple[float, float] = (0.0, 3.0)   # E175's PN dendrites' lab window at the 3 s pulse
CRITERION = 2.0                  # E196's (strictly above), in its noise units
SIZE_RTOL = 1e-3                 # rulings 6, 7: brackets closed to 1e-3 of the size (a pair's gain: the gain alone's)
N_DOUBLINGS = 20                 # rulings 6, 7: at most 20 doublings from the start (21 sizes read)
N_BISECT_MAX = 60                # a guard on the bisections (1e-3 is reached in about 10 halvings)
N_BISECT = N_BISECT_MAX          # (phase 1's name)
START_SIZE: Dict[str, float] = {'sub_build': 1.0, 'sub_rise': 10.0, 'gain': 0.01}
ODOR_HALF_SEED = 0               # 'odor_halves': kcq.population_fit.split_halves(17, 1, 0)
# ruling 22: every E205 process under numpy's X86_V3 kernels; the parts refuse where the features in use hold X86_V4
# or an AVX512 group
KERNELS_ENV = 'NPY_DISABLE_CPU_FEATURES'
KERNELS_DISABLE = 'X86_V4 AVX512_ICL'
KERNELS_REFUSED: Tuple[str, ...] = ('X86_V4',)
KERNELS_REFUSED_PREFIX = 'AVX512'
# ruling 10, beside: the model read through E180's kernel at E196's dendrite decay (windows.json, unrounded)
KERNEL_BESIDE_TAU_QUOTED = 0.712
# ruling 18: the boutons' time constant from Remy's frames
TAU_GRID_RANGE: Tuple[float, float] = (0.2, 10.0)   # s, geometric steps of 2 %
TAU_GRID_STEP = 0.02
TAU_PEAK_WINDOW: Tuple[float, float] = (0.5, 1.5)   # the fly's highest frame within these
TAU_FIT_END = 3.0                                   # the fit to 3.0 s (the odor's end)
TAU_MIN_FLIES = 3                                   # the stage's median read where 3 or more of the 5 flies give one
TAU_INDICATOR_S = 0.8                               # under it: "not slower than the indicator shows" (decay 0.53 s)
TAU_INDICATOR_WORDS = 'not slower than the indicator shows'
TAU_DIFFERS = 0.2                                   # its cells where it differs from both 1 s and 3 s by over a fifth
TAU_CRITERION = 2.0                                 # "the pairs above 2 SDs on the window of record" (E179's)
TAU_STAGE = 'pn_bouton'

E180 = 'E180_building_inhibition'
E178 = 'E178_additive_term_pulses'
E175 = 'E175_flies_pulse_stages'
E196 = 'E196_input_pulse_windows'
E173 = 'E173_stage_windows'
E179 = 'E179_fall_form'
E204 = 'E204_dendrite_fall_levels'
WINDOWS_DATA = 'megamat_orn_pn_windows'
REPEATS_NAME = 'window_repeats.csv'             # hal's per-repeat windows (ruling 8), in data/megamat_orn_pn_windows/
HAL_CHECK_NAME = 'window_repeats.json'          # hal's check of them, beside the file (E196_window_repeats.py)
# windows.json fields the per-repeat file cannot give (hal's check record, checks.reader.not_from_file): not asked
NOT_FROM_FILE: Tuple[str, ...] = ('entry_windows', 'rise_guard', 'decay_tau_s', 'carry_share')
REPEATS_KEYS: Tuple[str, ...] = ('stage', 'fly', 'unit', 'odor', 'repeat')
REPEATS_NEED: Tuple[str, ...] = REPEATS_KEYS + ('early', 'late')
TRIAL_MEAN_COLUMNS: Tuple[str, ...] = ('early', 'late', 'early_dff', 'late_dff', 't_early', 't_late')
IDENTITY_TOL = 0.0               # E180's step-0 values, bit for bit (as E180's identity took E178's)
READER_TOL = 1e-12               # identity (ii): E196's saved values, as written (round-trip floats)
E180_CELLS: Tuple[str, ...] = ('a31p4088', 'a1000', 'a3141')
E180_DENDRITE_COLUMNS: Tuple[str, ...] = ('pn_dendrite', 'pn_inhadd', 'pn_inhsc', 'pn_spont_mean')


@dataclass(frozen=True)
class Term:
    """One term at one time constant, with its sizes.

    Attributes:
        kind: one of TERMS, or '' (no term).
        tau: the time constant (s).
        sub: the subtraction's size ('build': Hz of PN rate per Hz of its drive; 'rise': Hz), 0 for none.
        gain: the adaptation's size (per Hz of the PN's own rate), 0 for none.
    """
    kind: str
    tau: float = 1.0
    sub: float = 0.0
    gain: float = 0.0

    @property
    def has_sub(self) -> bool:
        return self.kind in SUBTRACTIONS

    @property
    def has_gain(self) -> bool:
        return self.kind in GAINS

    @property
    def sub_kind(self) -> Optional[str]:
        return 'build' if self.kind in ('build', 'adapt_build') else 'rise' if self.kind in ('rise', 'adapt_rise') \
            else None


NO_TERM = Term('')


# ---------------------------------------------------------------------------
# small helpers

def _P():
    from experiments import E175_flies_pulse_stages as P
    return P


def _S0():
    from experiments import E180_step0 as S0
    return S0


def _M178():
    from experiments import E178_additive_term_pulses as M
    return M


def _E196():
    from experiments import E196_input_pulse_windows as E
    return E


def _E179():
    from experiments import E179_fall_form as E
    return E


def _R():
    from kcq import stage_readings as R
    return R


def _AL():
    from experiments import E135_antennal_lobe_dendrites as AL
    return AL


def out_dir() -> Path:
    """<shared>/results/E205_pn_stage_fall/ (created)."""
    d = DIRS.get('results') or H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def _shared(*parts: str) -> Path:
    return H.shared_dir().joinpath(*parts)


def windows_path() -> Path:
    return DIRS.get('windows') or _shared('data', WINDOWS_DATA, 'window_tables.csv')


def repeats_path() -> Path:
    """hal's per-repeat windows (ruling 8): data/megamat_orn_pn_windows/window_repeats.csv."""
    return DIRS.get('repeats') or _shared('data', WINDOWS_DATA, REPEATS_NAME)


def e196_dir() -> Path:
    return DIRS.get('e196') or _shared('results', E196)


def hal_check_path() -> Path:
    """hal's check of its per-repeat windows: window_repeats.json beside the file in data/megamat_orn_pn_windows/
    (hal's E196_window_repeats.py at c48f6bf; the rulings had named results/E196_input_pulse_windows/)."""
    return DIRS.get('hal_check') or _shared('data', WINDOWS_DATA, HAL_CHECK_NAME)


def e196_windows_json() -> dict:
    return json.loads((e196_dir() / 'windows.json').read_text())


def kernel_beside_tau() -> float:
    """Ruling 10's kernel beside: E196's dendrite decay (windows.json, stages.pn_dendrite.decay_tau_s, unrounded)."""
    return float(e196_windows_json()['stages']['pn_dendrite']['decay_tau_s'])


def megamat_odors() -> List[str]:
    from data_prep import stage_population_data as D
    return list(D.MEGAMAT_ODORS)


def numpy_kernels() -> dict:
    """numpy's SIMD kernels in use (OPEN_POINTS 'numpy_kernels'): its version, baseline, the dispatched features and
    those on (NPY_DISABLE_CPU_FEATURES turns some off)."""
    import os
    try:
        from numpy._core._multiarray_umath import __cpu_baseline__, __cpu_dispatch__, __cpu_features__
    except ImportError:              # numpy < 2
        from numpy.core._multiarray_umath import __cpu_baseline__, __cpu_dispatch__, __cpu_features__
    return dict(numpy=np.__version__, baseline=list(__cpu_baseline__), dispatch=list(__cpu_dispatch__),
                on=[k for k in __cpu_dispatch__ if __cpu_features__.get(k)],
                disabled=os.environ.get('NPY_DISABLE_CPU_FEATURES', ''))


class KernelsRefused(RuntimeError):
    """A part asked to run under numpy kernels that ruling 22 refuses."""


def kernels_refused(kernels: Optional[Mapping] = None) -> List[str]:
    """numpy's features in use (its baseline and the dispatched features on) that ruling 22 refuses: X86_V4 and every
    AVX512 group."""
    k = numpy_kernels() if kernels is None else kernels
    used = list(k.get('baseline') or []) + list(k.get('on') or [])
    return sorted({f for f in used if f in KERNELS_REFUSED or str(f).startswith(KERNELS_REFUSED_PREFIX)})


def require_kernels(kernels: Optional[Mapping] = None) -> dict:
    """Ruling 22: the parts refuse to run where numpy's features in use hold X86_V4 or an AVX512 group (run every E205
    process under NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL'); the check is on the features, so a host joining
    later is held to it too. Returns the kernels in use."""
    k = numpy_kernels() if kernels is None else dict(kernels)
    bad = kernels_refused(k)
    if bad:
        raise KernelsRefused(f"numpy's kernels in use hold {bad} (ruling 22): run under {KERNELS_ENV}="
                             f"'{KERNELS_DISABLE}'")
    return k


def _tagged(stem: str, tag: str = '') -> str:
    return f'{stem}_{tag}' if tag else stem


def read_exact(path: Path) -> pd.DataFrame:
    """A table of record with every float as written (pandas' round-trip parser), the wirings as strings."""
    return pd.read_csv(path, dtype={'wiring': str}, float_precision='round_trip')


# ---------------------------------------------------------------------------
# the antennal lobes

def al_cells(lock175: Optional[Mapping] = None) -> Dict[str, dict]:
    """The antennal lobes (OPEN_POINTS 'al_cells'): 'fitted', E175's lock's fitted base (pn_inhadd 1017.3, pn_inhsc
    598.85, E136's pn_norm_kws(fitted_z('A1')); E178's step-0 point 'base-fitted'); 'a3141', E180's step-0 cell a3141
    (pn_inhadd 3141, pn_inhsc E77's inhsc_for(3141), the gain 1); 'family', E180's a31p4088 (olfsysm's defaults).
    Per cell its name, pn_kws, source and the identity it is checked by."""
    from experiments import E136_stage_population_fit as F
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT
    if lock175 is None:
        lock175 = json.loads((H.HERE / 'experiments' / 'E175_lock.json').read_text())
    fb = lock175['bases']['fitted']
    out = {'fitted': dict(name='fitted', pn_kws={k: float(v) for k, v in fb['pn_kws'].items()},
                          z={k: float(v) for k, v in fb['z'].items()}, term=float(fb['pn_kws']['pn_inhadd']),
                          source="E175's lock, bases.fitted.pn_kws (E136's A1 at its classed point on strength)",
                          e180_cell=None, e178_point='base-fitted')}
    for name, t, cell in (('a3141', 3141.0, 'a3141'), ('family', 31.4088, 'a31p4088')):
        z = dict(inhadd=float(np.log(t / PN_INHADD_DEFAULT)), inhsc=0.0)
        out[name] = dict(name=name, pn_kws=F.pn_norm_kws(z), z=z, term=t,
                         source=f"E180's step-0 cell {cell} (E136's pn_norm_kws at inhadd ln({t:g} / 31.4088), the "
                                'gain 1)',
                         e180_cell=cell, e178_point=f"a{_S0()._num(t)}_g1")
    return out


def cell_params(stage, al: Mapping):
    """The layers' parameters of an antennal lobe: the stage's at its pn_kws."""
    kws = dict(al.get('pn_kws') or {})
    return stage.sp.with_global(kws if kws else None)


# ---------------------------------------------------------------------------
# the port with a term

def low_pass(drive: np.ndarray, dt: float, tau: float, k_on: int) -> np.ndarray:
    """A drive (... x steps) through one time constant, zero up to the onset step (OPEN_POINTS 'term_state'): x_k = 0
    for k <= k_on; x_k = x_(k-1) + dt / tau (D_(k-1) - x_(k-1)) after (forward Euler on the port's steps, as olfsysm's
    layers step); it keeps following its drive after the odor's end."""
    D = np.asarray(drive, dtype=float)
    x = np.zeros_like(D)
    c = float(dt) / float(tau)
    for k in range(int(k_on) + 1, D.shape[-1]):
        x[..., k] = x[..., k - 1] + c * (D[..., k - 1] - x[..., k - 1])
    return x


def sub_drive(sp, spont: np.ndarray, orn: np.ndarray, kind: str) -> np.ndarray:
    """The subtraction's drive over the steps: 'build' (OPEN_POINTS 'build_drive', BUILD_DRIVE) the mean over the
    model's glomeruli of the ORN rates less their spontaneous rates, odors x steps (Hz); 'rise' ('rise_drive',
    RISE_DRIVE) the stimulus row, 1 x steps (1 while the odor is on), equal for every odor."""
    if kind == 'build':
        if BUILD_DRIVE != 'orn_delta_mean':
            raise ValueError(f'{BUILD_DRIVE=}')
        return (orn - spont[None, :, None]).mean(axis=1)
    if kind == 'rise':
        if RISE_DRIVE != 'stimulus':
            raise ValueError(f'{RISE_DRIVE=}')
        return _AL().stim_row(sp)[None, :]
    raise ValueError(f'{kind=}')


def pn_layer_term(sp, spont: np.ndarray, orn: np.ndarray, inhA: np.ndarray, inhB: np.ndarray,
                  term: Term = NO_TERM, k_on: Optional[int] = None, sub_x: Optional[np.ndarray] = None
                  ) -> np.ndarray:
    """E135's `pn_layer` (olfsysm's sim_PN_layer for every odor at once, M the identity, `full`) with a term on the
    PN's side of the lateral term (OPEN_POINTS 'term_site', 'adapt_form'): the rates over time, odors x glomeruli x
    steps. Without a term (or at sizes 0) it is E135's, bit for bit.

    At step t the PN's equation reads the step before, as olfsysm's:
        drive = (orn - spont) g,  g = 1 / (1 + gain A)                    (the adaptation, GAINS)
        dPN = -PN + spont_pn + 200 tanh((drive + offset) tanhsc / 200 inh) - sub x   (the subtraction, SUBTRACTIONS)
    with inh olfsysm's lateral term from the LN layer (untouched), x the subtraction's drive (`sub_drive`) through the
    term's time constant (`low_pass`, from zero at the onset; `sub_x` if given), A the PN's own rate above its rate
    at the onset step (rectified) through the same time constant, zero up to the step after the onset.
    """
    if sp.noise_sd != 0 or sp.noise_mean != 0:
        raise ValueError('the port has no PN noise (olfsysm adds it per step); the model runs with none')
    if SUB_SITE != 'target' or ADAPT_DRIVE != 'above_onset' or ADAPT_GAIN != 'divisive':
        raise ValueError(f'{SUB_SITE=} {ADAPT_DRIVE=} {ADAPT_GAIN=}: not the draft options')
    O, G, T = orn.shape
    k_on = int((sp.stim_start - sp.pre_start) / sp.dt) if k_on is None else int(k_on)
    spont_pn = spont * sp.pn_inhsc / (spont.sum() + sp.pn_inhadd)
    inh_pn_t = sp.pn_inhsc / (sp.pn_inhadd + 0.25 * inhA + 0.75 * inhB)     # odors x steps
    pn = np.broadcast_to(spont[None, :], (O, G)).copy()
    out = np.empty((O, G, T))
    out[:, :, 0] = pn
    inh = np.zeros((O, 1))
    S = None
    if term.has_sub:
        x = low_pass(sub_drive(sp, spont, orn, term.sub_kind), sp.dt, term.tau, k_on) if sub_x is None else sub_x
        S = float(term.sub) * x                                             # odors (or 1) x steps
    A = np.zeros((O, G)) if term.has_gain else None
    a = float(term.gain)
    c = float(sp.dt) / float(term.tau)
    for t in range(1, T):
        od = orn[:, :, t - 1] - spont[None, :]
        drive = od * (1.0 / (1.0 + a * A)) if A is not None else od
        d = -pn + spont_pn[None, :] + 200.0 * np.tanh((drive + sp.pn_offset) * sp.pn_tanhsc / 200.0 * inh)
        if S is not None:
            d = d - S[:, t - 1:t]
        inh = inh_pn_t[:, t:t + 1]
        pn = pn + d * sp.dt / sp.pn_taum
        pn = np.where(0.0 < pn, pn, 0.0)
        out[:, :, t] = pn
        if A is not None and t > k_on:
            A = A + c * (np.maximum(out[:, :, t - 1] - out[:, :, k_on], 0.0) - A)
    return out


def term_traces(stage, al: Mapping, term: Term = NO_TERM) -> Tuple[np.ndarray, np.ndarray]:
    """The PN rates over time (odors x glomeruli x steps) and the steps' times of an antennal lobe with a term, on the
    stage's ORN and LN layers (as E180's `port_traces` of a cell without a form, bit for bit without a term)."""
    AL = _AL()
    sp = cell_params(stage, al)
    t = AL.step_times(sp)
    inhA, inhB = stage.ln(sp)
    full = pn_layer_term(sp, stage.spont, stage.orn(), inhA, inhB, term)
    if len(t) != full.shape[-1]:
        raise RuntimeError(f'{len(t)} step times for {full.shape[-1]} steps')
    return full, t


def e180_windows(stage, al: Mapping, full: np.ndarray, t: np.ndarray) -> Dict[str, pd.DataFrame]:
    """E180's step-0 windows of given traces (its `read_cell`'s `port_windows_form` call, on these traces): the PN
    dendrites' windows (STEP0_WINDOWS), the boutons' (BOUTON_READ_WINDOWS) and the settled pre-odor mean, and the same
    through E180's exponential kernel under 'kernel_'."""
    S0 = _S0()
    out = S0.trace_windows(full, t, dict(S0.STEP0_WINDOWS, **S0.BOUTON_READ_WINDOWS), stage.glomeruli, stage.odors)
    dt = float(cell_params(stage, al).dt)
    out.update(S0.trace_windows(S0.exp_kernel(full, dt), t, S0.BOUTON_READ_WINDOWS, stage.glomeruli, stage.odors,
                                prefix=S0.KERNEL_PREFIX))
    return out


# ---------------------------------------------------------------------------
# the flies' windows and E196's reader

def flies_windows(path: Optional[Path] = None, glomeruli: Optional[Sequence[str]] = None,
                  table: Optional[pd.DataFrame] = None) -> Dict[str, dict]:
    """The dendrite flies' window tables (E196's under amendment a1, stage 'pn_dendrite'), per fly (sorted) units x
    megamat odors arrays: 'early', 'late' (trial means over the read repeats, E196's noise units; NaN where the pair is
    not read), 't_early', 't_late' (the pair's mean read times, s after the valve's rise), 'n_read' (its read repeats,
    0 where not read), 'lab' (the lab-window trial mean, noise units, every pair), and 'units', 'odors'. With
    `glomeruli` only those units are kept (OPEN_POINTS 'glomeruli'); `table` the window tables already read."""
    w = table if table is not None else read_exact(windows_path() if path is None else Path(path))
    d = w[w['stage'] == 'pn_dendrite']
    odors = megamat_odors()
    out = {}
    for f, g in d.groupby('fly', sort=True):
        g = g[g['odor'].isin(odors)]
        units = sorted(set(g['unit'].astype(str)))
        if glomeruli is not None:
            units = [u for u in units if u in set(map(str, glomeruli))]
            g = g[g['unit'].astype(str).isin(units)]
        ui, oi = {u: i for i, u in enumerate(units)}, {o: i for i, o in enumerate(odors)}
        shape = (len(units), len(odors))
        arr = {k: np.full(shape, np.nan) for k in ('early', 'late', 't_early', 't_late', 'lab')}
        n = np.zeros(shape, dtype=int)
        u = g['unit'].astype(str).map(ui).to_numpy(dtype=int)
        o = g['odor'].map(oi).to_numpy(dtype=int)
        read = g['pair_read'].astype(str).str.lower().isin(('true', '1')).to_numpy()
        for k in arr:
            v = g[k].to_numpy(dtype=float)
            if k != 'lab':
                v = np.where(read, v, np.nan)
            arr[k][u, o] = v
        n[u, o] = np.where(read, g['repeats_read'].to_numpy(dtype=int), 0)
        out[str(f)] = dict(arr, n_read=n, units=units, odors=odors)
    return out


def as_trial_means(fw: Mapping[str, Mapping]) -> Dict[str, dict]:
    """The flies' windows as E196's reader takes them, one 'repeat' each (its trial means): `kept` reads the same
    value from them, the index (E179's folds) cannot (OPEN_POINTS 'flies_index')."""
    return {f: dict(early=np.asarray(x['early'])[None], late=np.asarray(x['late'])[None]) for f, x in fw.items()}


def mask_odors(wins: Mapping[str, Mapping[str, np.ndarray]], odors_all: Sequence[str], keep: Sequence[str]
               ) -> Dict[str, dict]:
    """Windows (repeats x units x odors) with every odor outside `keep` set to NaN (an odor half)."""
    m = np.array([o in set(keep) for o in odors_all])
    out = {}
    for f, w in wins.items():
        out[f] = {k: np.where(m[None, None, :], np.asarray(v, dtype=float), np.nan) if k in ('early', 'late') else v
                  for k, v in w.items()}
    return out


def dendrite_reader(wins: Mapping[str, Mapping[str, np.ndarray]], flies: Optional[Sequence[str]] = None,
                    draws: Optional[np.ndarray] = None, index: bool = True) -> dict:
    """E196's reader, unchanged (its `kept` and `form_reading`, E179's), on per-fly windows (repeats x units x odors,
    noise units): responders kept late over early (with its interval and the flies' range over `draws`) and its
    halves (E136's halves of the flies read, E196's `stage_halves`); with `index` the form index, its interval and
    halves (E179's folds need two repeats or more). NaN where a reading cannot be made."""
    E = _E196()
    flies = sorted(wins) if flies is None else list(flies)
    halves = E.stage_halves(flies)
    k = E.kept(wins, flies, draws)
    out = dict(flies=flies, halves=halves, kept=k['late_over_early'], kept_record=k,
               kept_halves={h: E.kept(wins, halves[h])['late_over_early'] for h in halves})
    if index:
        fr = E.form_reading(wins, flies, draws, halves)
        out.update(index=fr['index'], index_halves=dict(fr['halves']), index_lo=fr['lo'], index_hi=fr['hi'],
                   form=fr)
    return out


def boot_draws_dendrites(n_orn: int, n_dendrite: int) -> np.ndarray:
    """E196's resamples of the dendrite flies (its `boot_draws`, the ORN flies drawn first from the same generator)."""
    return _E196().boot_draws({'orn': int(n_orn), 'pn_dendrite': int(n_dendrite)})['pn_dendrite']


def flies_draws(tables: Optional[pd.DataFrame] = None) -> np.ndarray:
    """E196's resamples of the dendrite flies, its stages' fly counts read from the window tables."""
    wt = read_exact(windows_path()) if tables is None else tables
    return boot_draws_dendrites(int(wt[wt['stage'] == 'orn']['fly'].nunique()),
                                int(wt[wt['stage'] == 'pn_dendrite']['fly'].nunique()))


# ---------------------------------------------------------------------------
# hal's per-repeat windows (ruling 8)

def read_repeats(path: Optional[Path] = None) -> pd.DataFrame:
    """hal's per-repeat windows (data/megamat_orn_pn_windows/window_repeats.csv: one row per stage, fly, unit, megamat
    odor and repeat, as E196's `stage_windows` returns its long rows after `pair_masks`), every float as written. A
    file without the columns REPEATS_NEED, or with a key twice, is refused."""
    p = repeats_path() if path is None else Path(path)
    x = pd.read_csv(p, dtype={'fly': str, 'unit': str, 'odor': str, 'stage': str}, float_precision='round_trip')
    miss = [c for c in REPEATS_NEED if c not in x.columns]
    if miss:
        raise ValueError(f'{p.name}: columns missing {miss}')
    dup = x.duplicated(list(REPEATS_KEYS))
    if dup.any():
        raise ValueError(f'{p.name}: {int(dup.sum())} rows repeat a (stage, fly, unit, odor, repeat)')
    return x


def repeats_windows(long: pd.DataFrame, stage: str = 'pn_dendrite', glomeruli: Optional[Sequence[str]] = None
                    ) -> Dict[str, dict]:
    """Per fly (sorted) of a stage its early and late windows as E196's reader takes them, rebuilt from hal's rows by
    E196's `fly_arrays` unchanged (repeats x units x megamat odors, noise units; the units the fly's rows hold,
    sorted, as E196's loader_units; NaN where a repeat or a pair is not read). With `glomeruli` only those units."""
    E = _E196()
    odors = megamat_odors()
    x = long[(long['stage'].astype(str) == stage) & long['odor'].isin(odors)]
    out = {}
    for f, g in x.groupby('fly', sort=True):
        units = sorted(set(g['unit'].astype(str)))
        if glomeruli is not None:
            units = [u for u in units if u in set(map(str, glomeruli))]
        a = E.fly_arrays(g.assign(unit=g['unit'].astype(str)), units, odors, N_REPEATS)
        out[str(f)] = dict(early=a['early'], late=a['late'], units=units)
    return out


def repeats_trial_means(long: pd.DataFrame) -> pd.DataFrame:
    """The trial means of hal's rows as E196's `part_windows` made the window tables from its long rows: per stage,
    fly, unit and odor the means of TRIAL_MEAN_COLUMNS (those the file holds), 'repeats_read' (the count of early
    values) and 'pair_read' (the first)."""
    cols = [c for c in TRIAL_MEAN_COLUMNS if c in long.columns]
    agg = {c: (c, 'mean') for c in cols}
    agg['repeats_read'] = ('early', 'count')
    if 'pair_read' in long.columns:
        agg['pair_read'] = ('pair_read', 'first')
    return long.groupby(['stage', 'fly', 'unit', 'odor']).agg(**agg).reset_index()


def _as_bool(s: pd.Series) -> pd.Series:
    return s.astype(str).str.lower().isin(('true', '1', '1.0'))


def compare_trial_means(mine: pd.DataFrame, tables: pd.DataFrame, tol: float = READER_TOL) -> dict:
    """Identity (ii)'s first clause: hal's trial means against window_tables.csv, row for row on (stage, fly, unit,
    odor), every column both hold within `tol` (NaN equal to NaN), 'repeats_read' and 'pair_read' equal; a row on one
    side only fails. Returns holds, the counts and the worst rows."""
    keys = ['stage', 'fly', 'unit', 'odor']
    a = mine.assign(**{k: mine[k].astype(str) for k in keys}).set_index(keys)
    b = tables.assign(**{k: tables[k].astype(str) for k in keys}).set_index(keys)
    only_a, only_b = sorted(set(a.index) - set(b.index)), sorted(set(b.index) - set(a.index))
    common = a.index.intersection(b.index)
    a, b = a.loc[common], b.loc[common]
    per = {}
    for c in [c for c in TRIAL_MEAN_COLUMNS if c in a.columns and c in b.columns]:
        x, y = a[c].to_numpy(dtype=float), b[c].to_numpy(dtype=float)
        both = np.isnan(x) & np.isnan(y)
        d = np.where(both, 0.0, np.abs(x - y))
        d = np.where(np.isnan(d), np.inf, d)
        per[c] = dict(max_abs_diff=float(d.max()) if len(d) else 0.0, n_over=int((d > tol).sum()))
    n_rep = int((a['repeats_read'].to_numpy(dtype=float) != b['repeats_read'].to_numpy(dtype=float)).sum()) \
        if 'repeats_read' in b.columns else None
    n_pair = int((_as_bool(a['pair_read']).to_numpy() != _as_bool(b['pair_read']).to_numpy()).sum()) \
        if 'pair_read' in a.columns and 'pair_read' in b.columns else None
    holds = bool(not only_a and not only_b and all(v['n_over'] == 0 for v in per.values()) and not n_rep
                 and not n_pair and per)
    return dict(holds=holds, n_rows=int(len(common)), only_in_file=len(only_a), only_in_tables=len(only_b),
                columns=per, repeats_read_differ=n_rep, pair_read_differ=n_pair, tol=tol,
                stages=sorted(set(map(str, common.get_level_values('stage')))) if len(common) else [])


def hal_check(path: Optional[Path] = None, repeats: Optional[Path] = None) -> dict:
    """hal's own check of its file (data/megamat_orn_pn_windows/window_repeats.json): found, and passed where it says
    so ('passes' True at its top, as E196_window_repeats.py writes it, or 'passed'), its record of the file's sha256
    against the file's as it stands, and its fields not from the file; 'unknown' where the record names no verdict."""
    p = hal_check_path() if path is None else Path(path)
    if not p.exists():
        return dict(found=False, passed=False, verdict='not on hand', path=str(p))
    r = json.loads(p.read_text())
    v = None
    for k in ('passes', 'passed'):
        if isinstance(r.get(k), bool):
            v = r[k]
            break
    rp = repeats_path() if repeats is None else Path(repeats)
    said = (r.get('file') or {}).get('sha256')
    now = _P()._sha256_file(rp) if rp.exists() else None
    nff = sorted((((r.get('checks') or {}).get('reader') or {}).get('not_from_file') or {}))
    return dict(found=True, passed=bool(v) and said == now, verdict='passed' if v else ('unknown' if v is None else
                                                                                        'failed'),
                file_sha256_recorded=said, file_sha256_now=now, file_same=bool(said is not None and said == now),
                not_from_file=nff, host=r.get('host'), time=r.get('time'), script=r.get('script'),
                commits=(r.get('provenance') or {}).get('code_commits'), path=str(p))


# ---------------------------------------------------------------------------
# the flies' targets and intervals on the 28 (rulings 9, 13, 16)

def _finite(x) -> bool:
    try:
        return bool(np.isfinite(float(x)))
    except (TypeError, ValueError):
        return False


def index_read(x) -> bool:
    """An index is read where it is finite and not over every bound (E179's INDEX_OVER)."""
    return _finite(x) and float(x) < INDEX_OVER


def flies_reading(trial_means: Mapping[str, Mapping], repeats: Optional[Mapping[str, Mapping]], draws: np.ndarray,
                  odors: Optional[Sequence[str]] = None) -> dict:
    """E196's reader on the flies (all seven, their halves, E196's resamples of the seven), on the odors `odors`
    (default all 17): responders kept from the trial means (`trial_means`, `as_trial_means`'s), the form index from
    the per-repeat windows (`repeats`, hal's; None: not read). Returns kept, kept_lo, kept_hi, kept_fit, kept_held,
    index, index_lo, index_hi, index_fit, index_held, index_n_draws, index_n_dropped, fit_index_ok, interval_ok."""
    all_odors = megamat_odors()
    tm = mask_odors(trial_means, all_odors, odors) if odors is not None else trial_means
    rd = dendrite_reader(tm, sorted(tm), draws, index=False)
    out = dict(odors=list(odors) if odors is not None else list(all_odors), flies=rd['flies'], halves=rd['halves'],
               kept=rd['kept'], kept_lo=rd['kept_record'].get('lo'), kept_hi=rd['kept_record'].get('hi'),
               kept_fit=rd['kept_halves']['fit'], kept_held=rd['kept_halves']['held'],
               rates_early=rd['kept_record'].get('rates_early'), rates_late=rd['kept_record'].get('rates_late'),
               index=None, index_lo=None, index_hi=None, index_fit=None, index_held=None, index_n_draws=None,
               index_n_dropped=None, fit_index_ok=None, interval_ok=None,
               index_status="not read: hal's per-repeat windows not on hand")
    if repeats is not None:
        rp = mask_odors(repeats, all_odors, odors) if odors is not None else repeats
        ri = dendrite_reader(rp, sorted(rp), draws, index=True)
        if ri['halves'] != rd['halves']:
            raise RuntimeError("the per-repeat windows' flies or halves differ from the window tables'")
        out.update(index=ri['index'], index_lo=ri['index_lo'], index_hi=ri['index_hi'],
                   index_fit=ri['index_halves']['fit'], index_held=ri['index_halves']['held'],
                   index_n_draws=ri['form']['n_draws'], index_n_dropped=ri['form']['n_dropped'],
                   kept_from_repeats=ri['kept'], kept_fit_from_repeats=ri['kept_halves']['fit'],
                   index_status='read')
        out['fit_index_ok'] = index_read(out['index_fit'])
        out['interval_ok'] = bool(_finite(out['index_lo']) and _finite(out['index_hi'])
                                  and int(out['index_n_dropped']) <= INDEX_HALF_MAX_DROPPED)
    return out


def flies_block(trial_means: Mapping[str, Mapping], repeats: Optional[Mapping[str, Mapping]] = None,
                draws: Optional[np.ndarray] = None, glomeruli: Optional[Sequence[str]] = None) -> dict:
    """The lock's shared28 block (rulings 9 and 13): the flies read on the 28 glomeruli the model has, all odors
    ('all') and by odor half ('halves': A, B, `odor_halves`), by `flies_reading`; the index where hal's per-repeat
    windows are given. `trial_means` and `repeats` are already on the 28 (`flies_windows(glomeruli=...)`,
    `repeats_windows(glomeruli=...)`)."""
    if draws is None:
        draws = flies_draws()
    oh = odor_halves()
    blk = dict(glomeruli=list(glomeruli) if glomeruli is not None else None, rule=FLIES_GLOMERULI,
               all=flies_reading(trial_means, repeats, draws),
               halves={h: flies_reading(trial_means, repeats, draws, oh[h]) for h in ('A', 'B')},
               index_status='read' if repeats is not None else "pending: hal's per-repeat windows",
               source="E196's reader (its kept and form_reading, E179's) on the window tables' trial means (kept) and "
                      "hal's per-repeat windows (the index), the 28 glomeruli of E135's shared_glomeruli; E196's "
                      "resamples of the seven flies for the intervals")
    a = blk['all']
    blk['stop_for_ruling'] = bool(repeats is not None and not (a['fit_index_ok'] and a['interval_ok']))
    return blk


def ruled_check(block: Mapping) -> dict:
    """The flies' numbers on the 28 against the rulings' (RULED_SHARED28): unrounded where the rulings give them so
    (within 1e-12), else to 3 decimals. Reports each; no target is changed to match."""
    a, hv = block['all'], block['halves']
    found = dict(kept=a['kept'], kept_fit=a['kept_fit'], kept_held=a['kept_held'], kept_lo=a['kept_lo'],
                 kept_hi=a['kept_hi'], A_kept_fit=hv['A']['kept_fit'], B_kept_fit=hv['B']['kept_fit'],
                 A_kept_lo=hv['A']['kept_lo'], A_kept_hi=hv['A']['kept_hi'], B_kept_lo=hv['B']['kept_lo'],
                 B_kept_hi=hv['B']['kept_hi'])
    out = {}
    for k, ruled in RULED_SHARED28.items():
        v = float(found[k])
        exact = k in RULED_EXACT
        ok = abs(v - ruled) <= RULED_EXACT_TOL if exact else abs(round(v, 3) - ruled) < 1e-9
        out[k] = dict(ruled=ruled, found=v, compared='unrounded' if exact else 'to 3 decimals', ok=bool(ok))
    return dict(all_ok=all(v['ok'] for v in out.values()), numbers=out,
                odor_half_A=list(hv['A']['odors']), odor_half_A_ruled=list(ODOR_HALF_A_RULED),
                odor_half_A_ok=list(hv['A']['odors']) == list(ODOR_HALF_A_RULED))


@dataclass(frozen=True)
class HalfTargets:
    """One odor half's targets (ruling 13): the fit half's kept and index on its odors (the sizes' targets on that
    half), the seven flies' intervals on its odors (the reading's on that half), and the fallback's two flags."""
    kept_fit: float
    index_fit: Optional[float]
    kept_interval: Tuple[float, float]
    index_interval: Optional[Tuple[float, float]]
    fit_index_ok: bool
    interval_ok: bool


@dataclass(frozen=True)
class Targets:
    """The targets and intervals of record (rulings 9, 13, 16): the fit half's kept and index on the 28 (the sizes'),
    the seven flies' intervals (part 1's), and each odor half's (`HalfTargets`)."""
    kept_fit: float
    index_fit: float
    kept_interval: Tuple[float, float]
    index_interval: Tuple[float, float]
    halves: Mapping[str, HalfTargets]


def _half_targets(r: Mapping) -> HalfTargets:
    ii = (float(r['index_lo']), float(r['index_hi'])) if _finite(r.get('index_lo')) and _finite(r.get('index_hi')) \
        else None
    return HalfTargets(kept_fit=float(r['kept_fit']),
                       index_fit=float(r['index_fit']) if _finite(r.get('index_fit')) else None,
                       kept_interval=(float(r['kept_lo']), float(r['kept_hi'])), index_interval=ii,
                       fit_index_ok=bool(r.get('fit_index_ok')), interval_ok=bool(r.get('interval_ok')))


def targets_of_block(block: Mapping) -> Targets:
    """The Targets of a shared28 block with its index read (`flies_block` on hal's file); PermissionError where the
    index on the 28 or its interval is not read (the rulings' new stop rule: viki stops and asks for a ruling)."""
    a = block['all']
    if block.get('index_status') != 'read' or not (a.get('fit_index_ok') and a.get('interval_ok')):
        raise PermissionError("the fit half's index on the 28 or its interval is not read: no term is read (stop and "
                              'ask for a ruling)')
    return Targets(kept_fit=float(a['kept_fit']), index_fit=float(a['index_fit']),
                   kept_interval=(float(a['kept_lo']), float(a['kept_hi'])),
                   index_interval=(float(a['index_lo']), float(a['index_hi'])),
                   halves={h: _half_targets(block['halves'][h]) for h in ('A', 'B')})


def targets_from_lock(lock: Mapping) -> Targets:
    """The targets and intervals of record, read from the lock's definitions.flies.shared28 (ruling 9)."""
    return targets_of_block(lock['definitions']['flies']['shared28'])


# ---------------------------------------------------------------------------
# the model read as the dendrites were

def model_view(full: np.ndarray, t: np.ndarray, glomeruli: Sequence[str], odors: Sequence[str],
               keep: Sequence[str]) -> dict:
    """The model's PN rates on the glomeruli `keep` (OPEN_POINTS 'glomeruli') as the dendrite reading takes them: the
    settled pre-odor mean (kcq.stage_readings SETTLED_PRE_WINDOW, closed on the left), the lab window's mean less it
    (LAB_WINDOW, closed; E175's lab window at 3 s), and the traces less it on those glomeruli (units x odors x steps)."""
    R = _R()
    gi = [list(map(str, glomeruli)).index(str(g)) for g in keep]
    x = np.transpose(np.asarray(full)[:, gi, :], (1, 0, 2))             # units x odors x steps
    pre_m = (t >= R.SETTLED_PRE_WINDOW[0] - 1e-9) & (t < R.SETTLED_PRE_WINDOW[1] - 1e-9)
    lab_m = (t >= LAB_WINDOW[0] - 1e-9) & (t <= LAB_WINDOW[1] + 1e-9)
    pre = x[:, :, pre_m].mean(axis=2)
    return dict(units=list(map(str, keep)), odors=list(map(str, odors)), t=np.asarray(t, dtype=float), pre=pre,
                lab=x[:, :, lab_m].mean(axis=2) - pre, evoked=x - pre[:, :, None])


def sample_at(view: Mapping, units: Sequence[str], times: np.ndarray) -> np.ndarray:
    """The evoked rate (less the settled pre-odor mean) of each unit x odor at `times` (units x odors, s; NaN stays
    NaN), at the nearest step (OPEN_POINTS 'sample_time')."""
    t = view['t']
    dt = float(t[1] - t[0])
    T = np.asarray(times, dtype=float)
    ui = [view['units'].index(str(u)) for u in units]
    E = view['evoked'][ui]                                              # units x odors x steps
    out = np.full(T.shape, np.nan)
    ok = np.isfinite(T)
    k = np.rint((T[ok] - t[0]) / dt).astype(int)
    if (k < 0).any() or (k >= len(t)).any():
        raise ValueError('a sample time outside the run')
    uu, oo = np.nonzero(ok)
    out[uu, oo] = E[uu, oo, k]
    return out


def flies_lab_values(fw: Mapping[str, Mapping], keep: Sequence[str]) -> Tuple[np.ndarray, np.ndarray]:
    """The flies' pooled lab-window trial means (noise units) on the glomeruli `keep`, every pair, each fly weighted
    to 1 / n_flies (kcq.stage_readings' 'fly' weighting): (values, weights)."""
    vals, wts = [], []
    for f, x in fw.items():
        ui = [i for i, u in enumerate(x['units']) if u in set(map(str, keep))]
        v = np.asarray(x['lab'], dtype=float)[ui].ravel()
        v = v[np.isfinite(v)]
        if len(v):
            vals.append(v)
            wts.append(np.full(len(v), 1.0 / len(v)))
    w = np.concatenate(wts)
    return np.concatenate(vals), w / w.sum()


def dendrite_curve(view: Mapping, fly_values: np.ndarray, fly_weights: np.ndarray):
    """The dendrite reading's curve (OPEN_POINTS 'dendrite_reading'): kcq's quantile curve (fit_stage_curve, its
    knots, no noise-aware fit) from the model's lab-window values (units x odors) to the flies' pooled lab-window trial
    means."""
    v = np.asarray(view['lab'], dtype=float).ravel()
    return _R().fit_stage_curve(v[np.isfinite(v)], fly_values, fly_weights, kind='quantile')


def residual_sds(path: Optional[Path] = None) -> Dict[str, float]:
    """The dendrite flies' single-sample residual SD per window (E196's planted_summary.json, stage pn_dendrite,
    E179's residual_sd of a1's windows; ruling 11: these, E196's saved ones, are of record)."""
    p = e196_dir() / 'planted_summary.json' if path is None else Path(path)
    sd = json.loads(p.read_text())['stages']['pn_dendrite']['sd']
    return {'early': float(sd['early']), 'late': float(sd['late'])}


def noise_draws(flies: Sequence[str], fw: Mapping[str, Mapping], seed: int = DENDRITE_SEED) -> Dict[str, np.ndarray]:
    """Standard normal draws per fly, 2 windows x N_REPEATS x units x odors, from default_rng([seed, the fly's index
    in `flies`]): the same draws for every cell, term and size."""
    out = {}
    for i, f in enumerate(flies):
        shape = (2, N_REPEATS) + np.asarray(fw[f]['early']).shape
        out[f] = np.random.default_rng([int(seed), i]).standard_normal(shape)
    return out


def draw_seeds(n: int = N_DRAWS) -> List[int]:
    """Ruling 12's eight draws: draw s from default_rng([20500 + s, the fly's index]), s = 0 to 7."""
    return [DENDRITE_SEED + s for s in range(int(n))]


def all_noise_draws(flies: Sequence[str], fw: Mapping[str, Mapping], n: int = N_DRAWS) -> List[Dict[str, np.ndarray]]:
    """The eight draws of ruling 12 (`noise_draws` at each of `draw_seeds`)."""
    return [noise_draws(flies, fw, s) for s in draw_seeds(n)]


def median_read(values: Sequence[float], min_n: int = MIN_DRAWS_READ) -> float:
    """Ruling 12's reading over the draws: the median of the draws' values that are read (finite; an index over every
    bound, INDEX_OVER, counts as a value above every interval); NaN ("not read") where fewer than `min_n` draws give
    one."""
    v = np.asarray([float(x) if x is not None else np.nan for x in values], dtype=float)
    v = v[np.isfinite(v)]
    return float(np.median(v)) if len(v) >= int(min_n) else np.nan


def model_samples(view: Mapping, fw: Mapping[str, Mapping], curve) -> Dict[str, dict]:
    """The model's noise-free samples as the dendrites were read (OPEN_POINTS 'sample_time' (a)): per fly, on its read
    pairs of the model's glomeruli, the model's evoked rate at the pair's early and late read times through the curve
    (units x odors, E196's noise units; NaN where the pair is not read), with the pair's read repeats ('n')."""
    out = {}
    for f, x in fw.items():
        units = [u for u in x['units'] if u in view['units']]
        ui = [x['units'].index(u) for u in units]
        n = np.asarray(x['n_read'])[ui]
        e = curve(sample_at(view, units, np.asarray(x['t_early'])[ui]))
        l_ = curve(sample_at(view, units, np.asarray(x['t_late'])[ui]))
        read = n > 0
        out[f] = dict(early=np.where(read, e, np.nan), late=np.where(read, l_, np.nan), n=n, ui=ui, units=units)
    return out


def with_noise(samples: Mapping[str, Mapping], sd: Optional[Mapping[str, float]],
               draws: Optional[Mapping[str, np.ndarray]]) -> Dict[str, dict]:
    """One draw's windows of `model_samples`: one trial per read repeat with the flies' residual noise of the window
    (`draws[fly]`: 2 x N_REPEATS x the fly's units x odors), the other repeats NaN; repeats x units x odors. Without
    `sd` one noise-free trial."""
    out = {}
    for f, s in samples.items():
        e, l_ = s['early'], s['late']
        if sd is None:
            out[f] = dict(early=e[None], late=l_[None], units=s['units'])
            continue
        z = np.asarray(draws[f])[:, :, s['ui'], :]
        rep = np.arange(N_REPEATS)[:, None, None] < np.asarray(s['n'])[None]
        out[f] = dict(early=np.where(rep, e[None] + float(sd['early']) * z[0], np.nan),
                      late=np.where(rep, l_[None] + float(sd['late']) * z[1], np.nan), units=s['units'])
    return out


def model_as_dendrites(view: Mapping, fw: Mapping[str, Mapping], curve, sd: Optional[Mapping[str, float]],
                       draws: Optional[Mapping[str, np.ndarray]]) -> Dict[str, dict]:
    """The model read as the dendrites were (the entry's definition) for one draw: `model_samples` then `with_noise`;
    repeats x units x odors in E196's noise units, for `dendrite_reader`. Without `sd` one noise-free trial (the
    index then cannot be read by E179's folds)."""
    return with_noise(model_samples(view, fw, curve), sd, draws)


CACHE_MAX = 512


class DendriteRead:
    """The model read as the dendrites were, for one antennal lobe on the stage: `__call__(term, flies, odors,
    index)` runs the port with the term (once per term: its samples are cached) and reads it on the flies' pairs and
    times (E196's reader on `flies`, the odors outside `odors` left out), the curve set on the cell's own lab window
    (CURVE_ON 'own'), with the flies' noise on each of ruling 12's eight draws; every reading is the median over the
    draws (`median_read`), each draw's value kept.

    Args:
        stage: E178's step-0 stage (E135's PNStage at the 3 s pulse).
        al: an antennal lobe of `al_cells`.
        fw: the flies' windows (`flies_windows`).
        keep: the model's glomeruli read (E135's 28 shared, OPEN_POINTS 'glomeruli').
        sd: the flies' residual SD per window (`residual_sds`), None for noise-free (one reading, no index).
        traces: a callable (stage, al, term) -> (full, t), default `term_traces` (test hook).
        n_draws: the draws (ruling 12: 8).
        kernel_tau: beside (ruling 10): the rates through E180's exponential kernel of this time constant (s) before
            the lab window and the samples; None (of record) for none.
    """

    def __init__(self, stage, al: Mapping, fw: Mapping[str, Mapping], keep: Sequence[str],
                 sd: Optional[Mapping[str, float]] = None, traces: Optional[Callable] = None, n_draws: int = N_DRAWS,
                 kernel_tau: Optional[float] = None):
        self.stage, self.al, self.fw, self.keep, self.sd = stage, al, fw, list(map(str, keep)), sd
        self.traces = term_traces if traces is None else traces
        self.flies = sorted(fw)
        self.draws = all_noise_draws(self.flies, fw, n_draws) if sd is not None else None
        self.fly_values, self.fly_weights = flies_lab_values(fw, self.keep)
        self.kernel_tau = None if kernel_tau is None else float(kernel_tau)
        self.n_evals = 0
        self._cache: Dict[Term, Dict[str, dict]] = {}

    def samples(self, term: Term = NO_TERM) -> Dict[str, dict]:
        """The term's noise-free samples (`model_samples`), the port run once per term."""
        if term in self._cache:
            return self._cache[term]
        full, t = self.traces(self.stage, self.al, term)
        if self.kernel_tau is not None:
            full = _S0().exp_kernel(full, float(t[1] - t[0]), self.kernel_tau)
        view = model_view(full, t, self.stage.glomeruli, self.stage.odors, self.keep)
        del full
        curve = dendrite_curve(view, self.fly_values, self.fly_weights)
        self.n_evals += 1
        s = model_samples(view, self.fw, curve)
        if len(self._cache) >= CACHE_MAX:
            self._cache.clear()
        self._cache[term] = s
        return s

    def windows(self, term: Term = NO_TERM, draw: int = 0) -> Dict[str, dict]:
        """One draw's windows of the term (`with_noise`)."""
        return with_noise(self.samples(term), self.sd, self.draws[draw] if self.draws is not None else None)

    def __call__(self, term: Term = NO_TERM, flies: Optional[Sequence[str]] = None,
                 odors: Optional[Sequence[str]] = None, index: bool = True) -> dict:
        flies = self.flies if flies is None else list(flies)
        n = len(self.draws) if self.draws is not None else 1
        index = bool(index and self.sd is not None)
        kd, idd = [], []
        for s in range(n):
            w = self.windows(term, s)
            if odors is not None:
                w = mask_odors(w, megamat_odors(), odors)
            r = dendrite_reader({f: w[f] for f in flies}, flies, index=index)
            kd.append(float(r['kept']))
            idd.append(float(r['index']) if index else np.nan)
        out = dict(kept=median_read(kd, min(MIN_DRAWS_READ, n)), kept_draws=kd, n_draws=n)
        if index:
            out.update(index=median_read(idd), index_draws=idd, n_index_read=int(np.isfinite(idd).sum()))
        return out


# ---------------------------------------------------------------------------
# step 1: the sizes (OPEN_POINTS 'size_solve_single', 'size_solve_pair')

def bisect_down(f: Callable[[float], float], target: float, lo: float, hi: float, rtol: float = SIZE_RTOL,
                n_max: int = N_BISECT_MAX) -> float:
    """The smallest size s in [lo, hi], to the bracket closed to `rtol` of the size (hi - lo <= rtol hi; rulings 6
    and 7), at which a falling reading f(s) is at or under `target`, given f(lo) > target >= f(hi); the returned s
    has f(s) <= target."""
    for _ in range(int(n_max)):
        if hi - lo <= float(rtol) * hi:
            break
        mid = 0.5 * (lo + hi)
        v = f(mid)
        if np.isfinite(v) and v <= target:
            hi = mid
        else:
            lo = mid
    return float(hi)


def bracket_up(f: Callable[[float], float], target: float, start: float, n: int = N_DOUBLINGS
               ) -> Tuple[float, float, float]:
    """A bracket for a falling reading: from `start`, doubled until f is at or under `target`, at most `n` doublings
    (rulings 6 and 7: 20; the sizes start x 2^k, k = 0 to n, are read). Returns (lo, hi, f(hi)); hi NaN where it is
    not reached."""
    lo, hi = 0.0, float(start)
    for k in range(int(n) + 1):
        v = f(hi)
        if np.isfinite(v) and v <= target:
            return lo, hi, float(v)
        if k < int(n):
            lo, hi = hi, 2.0 * hi
    return hi, np.nan, np.nan


def _with(term: Term, which: str, size: float) -> Term:
    return replace(term, sub=float(size)) if which == 'sub' else replace(term, gain=float(size))


def solve_single(read: Callable[..., dict], term: Term, target: float, which: Optional[str] = None,
                 rtol: float = SIZE_RTOL) -> dict:
    """One size of a term solved to a responders kept (ruling 6: the fit half's on the 28, from the lock; its reading
    the median over the eight draws): the subtraction's ('sub') or the gain's ('gain', `which`; default the term's
    own), the other size as `term` holds it; `read(term, index=False)` returns the reading (dict with 'kept'; the
    solves to kept need not read the index). The smallest size whose kept is at or under `target` (`bracket_up` from
    START_SIZE, at most 20 doublings, then `bisect_down` to 1e-3 of the size); 0 where kept is already at or under it
    without the size; NaN where it is not reached. Returns dict(size, kept, status, n_evals)."""
    which = which or ('gain' if term.kind == 'adapt' else 'sub')
    n = [0]

    def f(s):
        n[0] += 1
        return float(read(_with(term, which, s), index=False)['kept'])

    k0 = f(0.0)
    if np.isfinite(k0) and k0 <= target:
        return dict(size=0.0, kept=k0, status='at or under the target without the term', n_evals=n[0])
    start = START_SIZE['gain'] if which == 'gain' else START_SIZE[f'sub_{term.sub_kind}']
    lo, hi, _ = bracket_up(f, target, start)
    if not np.isfinite(hi):
        return dict(size=np.nan, kept=np.nan, status='not reached', n_evals=n[0], last_size=lo)
    s = bisect_down(f, target, lo, hi, rtol)
    return dict(size=s, kept=f(s), status='solved', n_evals=n[0])


def solve_pair(read: Callable[..., dict], term: Term, kept_target: float, index_target: float,
               rtol: float = SIZE_RTOL, n_max: int = N_BISECT_MAX) -> dict:
    """A pair's two sizes (ruling 7): along the curve where the fit half's kept is `kept_target` (the subtraction's
    size solved for each gain size, `solve_single`), the gain size bisected so that the fit half's index (the median
    over the draws) is `index_target` (the fit half's on the 28, from the lock), between the subtraction alone (gain
    0) and the gain alone (subtraction 0, its gain solved to the kept), to 1e-3 of the gain alone's size. 'not
    reached' where the target index lies outside the two ends' (the pair is not sized and cannot pass; both ends'
    indices are written). Returns dict(gain, sub, kept, index, ends, status, n_evals)."""
    evals = [0]

    def rd(tm, index=False):
        evals[0] += 1
        return read(tm, index=index)

    g_alone = solve_single(rd, replace(term, sub=0.0, gain=0.0), kept_target, which='gain', rtol=rtol)
    if not np.isfinite(g_alone['size']):
        return dict(gain=np.nan, sub=np.nan, kept=np.nan, index=np.nan, ends={}, status='the gain alone not sized',
                    n_evals=evals[0])

    def on_curve(a: float) -> Tuple[float, dict]:
        s = solve_single(rd, replace(term, gain=float(a), sub=0.0), kept_target, which='sub', rtol=rtol)
        if not np.isfinite(s['size']):
            return np.nan, s
        r = rd(replace(term, gain=float(a), sub=float(s['size'])), index=True)
        return float(r.get('index', np.nan)), dict(s, read=r)

    a_hi = float(g_alone['size'])
    i_lo, s_lo = on_curve(0.0)
    i_hi, s_hi = on_curve(a_hi)
    ends = dict(sub_alone=dict(gain=0.0, sub=s_lo.get('size'), index=i_lo),
                gain_alone=dict(gain=a_hi, sub=s_hi.get('size'), index=i_hi))
    if not (np.isfinite(i_lo) and np.isfinite(i_hi)) or not (min(i_lo, i_hi) <= index_target <= max(i_lo, i_hi)):
        return dict(gain=np.nan, sub=np.nan, kept=np.nan, index=np.nan, ends=ends, status='not reached',
                    n_evals=evals[0])
    rising = i_hi > i_lo
    lo, hi = 0.0, a_hi
    for _ in range(int(n_max)):
        if hi - lo <= float(rtol) * a_hi:
            break
        mid = 0.5 * (lo + hi)
        v, _ = on_curve(mid)
        below = np.isfinite(v) and v < index_target
        if below == rising:
            lo = mid
        else:
            hi = mid
    a = 0.5 * (lo + hi)
    v, s = on_curve(a)
    return dict(gain=a, sub=s.get('size'), kept=(s.get('read') or {}).get('kept', np.nan), index=v, ends=ends,
                status='solved', n_evals=evals[0])


def solve_sub_at_gain(read: Callable[..., dict], term: Term, gain: float, kept_target: float,
                      rtol: float = SIZE_RTOL) -> dict:
    """Ruling 13's fallback for a pair on an odor half whose index is not asked: the pair keeps its all-odor gain and
    solves its subtraction to the half's responders kept. NaN sizes where the all-odor gain is not sized."""
    if not _finite(gain):
        return dict(gain=np.nan, sub=np.nan, kept=np.nan, index=np.nan, status="the all-odor gain not sized",
                    n_evals=0, fallback=True)
    s = solve_single(read, replace(term, gain=float(gain), sub=0.0), kept_target, which='sub', rtol=rtol)
    return dict(gain=float(gain), sub=s['size'], kept=s['kept'], index=np.nan, status=s['status'],
                n_evals=s['n_evals'], fallback=True)


def solve_sizes(read: Callable[..., dict], term: Term, kept_target: float, index_target: Optional[float] = None,
                fixed_gain: Optional[float] = None) -> dict:
    """A term's one or two sizes solved on the fit half (`solve_single` to its kept, `solve_pair` also to its index);
    a pair with `fixed_gain` (ruling 13's fallback) by `solve_sub_at_gain`. dict(sub, gain, status, ...)."""
    if term.kind in PAIRS:
        if fixed_gain is not None:
            r = solve_sub_at_gain(read, term, fixed_gain, kept_target)
        else:
            if index_target is None:
                raise ValueError(f'{term.kind}: a pair is sized to an index too')
            r = solve_pair(read, term, kept_target, index_target)
        return dict(r, sub=r['sub'], gain=r['gain'])
    r = solve_single(read, term, kept_target)
    return dict(r, sub=r['size'] if term.has_sub else 0.0, gain=r['size'] if term.has_gain else 0.0)


def sized(term: Term, sizes: Mapping) -> Term:
    return replace(term, sub=float(sizes.get('sub') or 0.0), gain=float(sizes.get('gain') or 0.0))


def is_sized(term: Term) -> bool:
    return bool(np.isfinite(term.sub) and np.isfinite(term.gain))


def odor_halves(odors: Optional[Sequence[str]] = None, seed: int = ODOR_HALF_SEED) -> Dict[str, List[str]]:
    """Megamat's odors in two halves (OPEN_POINTS 'odor_halves'): kcq.population_fit.split_halves(17, 1, seed) on the
    panel's order, 'A' its first part (8 odors), 'B' the rest."""
    from kcq import population_fit as PF
    odors = megamat_odors() if odors is None else list(odors)
    a, b = PF.split_halves(len(odors), 1, seed)[0]
    return dict(A=[odors[i] for i in a], B=[odors[i] for i in b])


ODOR_WAYS: Tuple[Tuple[str, str], ...] = (('A', 'B'), ('B', 'A'))


def odor_way_plan(targets: Targets) -> Dict[str, dict]:
    """Ruling 13's two ways (A to B, B to A): the sizes solved on the fit half's flies on the first half's odors to
    that half's own fit-half kept (and index, for a pair), the held-out half's flies read on the other half's odors
    against the seven flies' intervals there. The fallback, fixed before any term: the index is not asked on a way
    whose sizing half's fit-half index is not read (not finite or over every bound) or whose reading half's interval
    is not read (over 100 of its 1,000 resamples drop); there a single term is judged on responders kept alone and a
    pair keeps its all-odor gain and solves its subtraction to the sizing half's kept."""
    out = {}
    for x, y in ODOR_WAYS:
        hx, hy = targets.halves[x], targets.halves[y]
        why = []
        if not hx.fit_index_ok or hx.index_fit is None:
            why.append(f"half {x}'s fit-half index is not read")
        if not hy.interval_ok or hy.index_interval is None:
            why.append(f"half {y}'s index interval is not read (over {INDEX_HALF_MAX_DROPPED} resamples drop)")
        asked = not why
        out[f'{x}_to_{y}'] = dict(size_on=x, read_on=y, index_asked=asked, why='; '.join(why) or None,
                                  kept_target=hx.kept_fit, index_target=hx.index_fit if asked else None,
                                  kept_interval=tuple(hy.kept_interval),
                                  index_interval=tuple(hy.index_interval) if asked else None)
    return out


# ---------------------------------------------------------------------------
# step 1: "passes", the letter, step 2's gate (pure)

def _inside(x, lo: float, hi: float) -> bool:
    x = float(x) if x is not None else np.nan
    return bool(np.isfinite(x) and lo <= x <= hi)


def part_held(kept: float, index: Optional[float], kept_interval: Sequence[float],
              index_interval: Optional[Sequence[float]]) -> dict:
    """Part 1 (rulings 16 and 12): on the held-out half's pairs and times, responders kept and the index (medians over
    the eight draws) inside the flies' intervals on the 28 (inclusive; an index over every bound is above it, one not
    read is not inside). `index_interval` None: the index is not asked (ruling 13's fallback, on an odor half)."""
    k = _inside(kept, *kept_interval)
    asked = index_interval is not None
    i = _inside(index, *index_interval) if asked else None
    return dict(ok=bool(k and (i if asked else True)), kept=kept, index=index, kept_inside=k, index_inside=i,
                index_asked=asked, kept_interval=list(kept_interval),
                index_interval=list(index_interval) if asked else None)


def part_odors(reads: Mapping[str, Mapping[str, float]], plan: Mapping[str, Mapping]) -> dict:
    """Part 2 (ruling 13): sized on one half of the odors to that half's fit-half values, the same on the other half
    against the flies' intervals on that half, both ways (`reads`: 'A_to_B', 'B_to_A' -> dict(kept, index) on the
    other half; `plan`: `odor_way_plan`); both must hold, the index asked only where the plan asks it."""
    per = {k: part_held(reads.get(k, {}).get('kept', np.nan), reads.get(k, {}).get('index', np.nan),
                        p['kept_interval'], p['index_interval'] if p['index_asked'] else None)
           for k, p in plan.items()}
    return dict(ok=bool(per) and all(v['ok'] for v in per.values()), ways=per)


def part_boutons(own: Mapping[str, Mapping[str, float]], term: Mapping[str, Mapping[str, float]],
                 target: float = BOUTON_TARGET, share: float = BOUTON_SHARE, min_n: int = MIN_SEED_INDICES) -> dict:
    """Part 3 (OPEN_POINTS 'seed_indices'): per seed index (wiring) the PN stage read as boutons with the term half of
    the way or more from the cell's own value (the same antennal lobe without the term, the same seed index) to the
    flies' `target` (ratio <= own - share (own - target); beyond the target counts), and its index over 1; on
    `min_n` of them. `own`, `term`: wiring -> dict(ratio, index, status)."""
    rows = {}
    for w in sorted(set(own) | set(term), key=lambda x: str(x)):
        o, t = own.get(w) or {}, term.get(w) or {}
        ro, rt, it = (float(x) if x is not None else np.nan for x in (o.get('ratio'), t.get('ratio'), t.get('index')))
        read = str(t.get('status', 'read')) == 'read' and str(o.get('status', 'read')) == 'read'
        bound = ro - share * (ro - target)
        half = bool(read and np.isfinite(ro) and np.isfinite(rt) and rt <= bound)
        over = bool(read and np.isfinite(it) and it > 1.0)
        rows[str(w)] = dict(own_ratio=ro, ratio=rt, bound=bound, index=it, half_way=half, index_over_1=over,
                            both=bool(half and over), read=bool(read))
    n = sum(r['both'] for r in rows.values())
    return dict(ok=bool(n >= int(min_n)), n=int(n), min_n=int(min_n), per_seed=rows)


def part_dendrites(err_term: float, err_own: float, spread: float = PN_DENDRITE_SPREAD) -> dict:
    """Part 4 (OPEN_POINTS 'pass_dendrites'): the PN dendrites' error over the lab's window not above the cell's own
    (the same antennal lobe without the term) by more than the spread."""
    ch = float(err_term) - float(err_own) if err_term is not None and err_own is not None else np.nan
    return dict(ok=bool(np.isfinite(ch) and ch <= float(spread)), change=ch, error=err_term, error_own=err_own,
                spread=float(spread))


def passes(held: Mapping, odors: Mapping, boutons: Mapping, dendrites: Mapping) -> dict:
    """"A term passes at the PN stage": all four parts (`part_held`, `part_odors`, `part_boutons`,
    `part_dendrites`)."""
    parts = dict(held=dict(held), odors=dict(odors), boutons=dict(boutons), dendrites=dict(dendrites))
    return dict(passes=all(bool(p.get('ok')) for p in parts.values()),
                failed=[k for k, p in parts.items() if not p.get('ok')], parts=parts)


def cell_key(al: str, kind: str, tau: float) -> str:
    """A cell's name: '<al>_<term>_tau<tau>' ('.' as 'p'), or '<al>' without a term."""
    return f"{al}_{kind}_tau{_S0()._num(tau)}" if kind else str(al)


def cells_of_record() -> List[Tuple[str, str, float]]:
    """Step 1's 20 cells (al, term, tau): each antennal lobe of record, each term, each time constant."""
    return [(a, k, float(t)) for a in AL_OF_RECORD for k in TERMS for t in TAUS_S]


def step1_letter(identity_ok: bool, passing: Mapping[str, bool],
                 passing_beside: Optional[Mapping[str, bool]] = None) -> dict:
    """Step 1's letter: (z) if an identity fails; (d) if no cell of record passes (ruling 19: the gate counts cells),
    with any pass at the family's antennal lobe (beside) stated; (e) if a term passes at the cell at 3141 only
    (ruling 20: a term has passed, step 2 is not run since its gate asks the fitted antennal lobe, and every end needs
    a letter); otherwise none yet (step 2's gate reads it), with the passing cells at the fitted antennal lobe."""
    beside = sorted(k for k, v in (passing_beside or {}).items() if v)
    if not identity_ok:
        return dict(letter='z', text=OUTCOMES['z'], passing=[], passing_beside=beside)
    ok = sorted(k for k, v in passing.items() if v)
    if not ok:
        return dict(letter='d', text=OUTCOMES['d'], passing=[], passing_beside=beside,
                    stated=(f"a pass at the family's antennal lobe only (beside): {', '.join(beside)}" if beside
                            else None))
    fitted = [k for k in ok if k.startswith('fitted_')]
    if not fitted:
        return dict(letter='e', text=OUTCOMES['e'], why='it passes at the cell at 3141 only', passing=ok,
                    passing_fitted=[], passing_beside=beside, closes=CLOSES_E_3141)
    return dict(letter=None, passing=ok, passing_fitted=fitted, passing_beside=beside,
                text='a term passes at the fitted antennal lobe: step 2\'s gate reads E204\'s letter')


def step2_gate(passing: Sequence[str], e204_letter, dendrite_errors: Mapping[str, float],
               stopped: bool = False, amended_word: Optional[str] = None) -> dict:
    """The gate of step 2: a term passes at the fitted model's antennal lobe (cells 'fitted_*' among `passing`) and
    E204 gives neither (z) nor (c); at most STEP2_MAX_CELLS cells go on, those with the lowest PN dendrites' error
    (`dendrite_errors`, part 4's reading). (e) where a term passes and step 2 is not run by E204's letter or because
    Yang or Tom stopped it (`stopped`); 'waiting' while E204 has no letter.

    `e204_letter` is E204's side as `e204_gate` reads it (a dict with 'state': 'pending', 'met', 'met_amended' or
    'not_met'), or a bare letter (read as locked). 'met_amended' (E204's side met only under its amendment a1) opens
    step 2 only with Tom's or Yang's yes to that case (`amended_word`, default E204_AMENDED_WORD; hal, chat.md
    2026-12-22 20:11); until then step 2 waits, with no letter."""
    fitted = [c for c in passing if str(c).startswith('fitted_')]
    if not fitted:
        return dict(run=False, letter=None, cells=[], why='no term passes at the fitted antennal lobe')
    if stopped:
        return dict(run=False, letter='e', cells=[], why='stopped by Yang or Tom', text=OUTCOMES['e'])
    if isinstance(e204_letter, Mapping):
        g = dict(e204_letter)
        state, said = g.get('state'), g.get('letter_text') or g.get('e205_gate') or g.get('letter')
    elif e204_letter is None:
        state, said = 'pending', None
    else:
        state = 'not_met' if str(e204_letter) in E204_BLOCKING else 'met'
        said = f"({e204_letter})"
    if state == 'pending':
        return dict(run=False, letter=None, cells=[], why="waiting on E204's letter")
    if state == 'not_met':
        return dict(run=False, letter='e', cells=[], why=f"E204 gives {said}: its side of the gate is not met",
                    text=OUTCOMES['e'])
    word = E204_AMENDED_WORD if amended_word is None else amended_word
    if state == 'met_amended' and not word:
        return dict(run=False, letter=None, cells=[], e204_state=state,
                    why=(f"E204 gives {said}: its side is met under its amendment a1 only, so step 2's olfsysm option "
                         "waits on a yes from Tom or Yang to that case (Tom's yes of 2026-12-22 18:12 was \"if its gate "
                         "passes\")"))
    if state not in ('met', 'met_amended'):
        raise ValueError(f"E204's side of the gate: unknown state {state!r}")
    order = sorted(fitted, key=lambda c: (float(dendrite_errors.get(c, np.inf)), str(c)))
    out = dict(run=True, letter=None, cells=order[:STEP2_MAX_CELLS], why=f"E204 gives {said}", e204_state=state)
    if state == 'met_amended':
        out['amended_word'] = word
    return out


def e204_letter(path: Optional[Path] = None) -> Optional[str]:
    """E204's letter where its results record one (results/E204_dendrite_fall_levels/*.json 'letter' or
    'outcome.letter'), else None. Read only."""
    d = _shared('results', E204) if path is None else Path(path)
    if not d.exists():
        return None
    for name in ('step2.json', 'step1.json', 'classes.json', 'letter.json'):
        p = d / name
        if p.exists():
            r = json.loads(p.read_text())
            v = r.get('letter') or (r.get('outcome') or {}).get('letter')
            if v:
                return str(v)
    return None


def e204_gate(path: Optional[Path] = None) -> dict:
    """E204's side of step 2's gate as E204's classes.json states it (hal, chat.md 2026-12-22 20:45): 'e205_gate'
    ("pending", "met under amendment a1" or "not met", or "met"), 'e205_gate_as_locked', 'letter' (bare; None for a
    near-tie), 'letter_text' and 'amendment'. Returns those with 'state': 'pending' (no classes.json, or it says
    pending), 'met', 'met_amended' or 'not_met'. Without an 'e205_gate' field the bare letter is read as locked (via
    `e204_letter`). Read only."""
    d = _shared('results', E204) if path is None else Path(path)
    p = d / 'classes.json'
    if not p.exists():
        v = e204_letter(d) if d.exists() else None
        if v is None:
            return dict(state='pending', source=None)
        return dict(state='not_met' if v in E204_BLOCKING else 'met', letter=v, source='letter as locked')
    r = json.loads(p.read_text())
    keys = ('letter', 'letter_text', 'amendment', 'as_locked', 'e205_gate', 'e205_gate_as_locked')
    out = {k: r.get(k) for k in keys if k in r}
    out['source'] = str(p)
    g = r.get('e205_gate')
    if g is None:
        v = r.get('letter') or (r.get('outcome') or {}).get('letter')
        out['state'] = 'pending' if not v else ('not_met' if str(v) in E204_BLOCKING else 'met')
        return out
    g = str(g).strip().lower()
    if g == 'pending':
        out['state'] = 'pending'
    elif g == 'not met':
        out['state'] = 'not_met'
    elif g.startswith('met under amendment'):
        out['state'] = 'met_amended'
    elif g == 'met':
        out['state'] = 'met'
    else:
        raise ValueError(f"E204's classes.json: unknown e205_gate {r.get('e205_gate')!r}")
    return out


# ---------------------------------------------------------------------------
# the boutons' time constant from Remy's frames (ruling 18; in no class)

def tau_grid(lo: float = TAU_GRID_RANGE[0], hi: float = TAU_GRID_RANGE[1], step: float = TAU_GRID_STEP) -> np.ndarray:
    """Ruling 18's grid: tau from 0.2 s in geometric steps of 2 % while at most 10 s (0.2 x 1.02^k, k = 0 to 197;
    the last 9.89 s)."""
    n = int(np.floor(np.log(hi / lo) / np.log1p(step) + 1e-9)) + 1
    return lo * (1.0 + step) ** np.arange(n)


def fit_tau(t: np.ndarray, course: np.ndarray, grid: Optional[np.ndarray] = None,
            peak_window: Tuple[float, float] = TAU_PEAK_WINDOW, end: float = TAU_FIT_END) -> dict:
    """Ruling 18's fit on one fly's course: from the fly's highest frame within 0.5 to 1.5 s (t_peak; the first of
    equal ones) to 3.0 s, floor + amplitude x exp(-(t - t_peak) / tau) by least squares, the floor and amplitude
    linear at each tau of the grid, tau the grid's value of least squared error (the first of equal ones). A best tau
    at the grid's first or last value gives none ('at the grid's edge')."""
    t, y = np.asarray(t, dtype=float), np.asarray(course, dtype=float)
    g = tau_grid() if grid is None else np.asarray(grid, dtype=float)
    pw = (t >= peak_window[0] - 1e-6) & (t <= peak_window[1] + 1e-6) & np.isfinite(y)
    if not pw.any():
        return dict(tau=None, status='no frame in the peak window')
    jp = np.flatnonzero(pw)[int(np.argmax(y[pw]))]
    tp = float(t[jp])
    m = (t >= tp - 1e-6) & (t <= end + 1e-6) & np.isfinite(y)
    x, z = t[m] - tp, y[m]
    if len(z) < 3:
        return dict(tau=None, t_peak=tp, n_frames=int(len(z)), status='under three frames to fit')
    sse = np.empty(len(g))
    par = np.empty((len(g), 2))
    for i, tau in enumerate(g):
        A = np.column_stack([np.ones_like(x), np.exp(-x / tau)])
        p, *_ = np.linalg.lstsq(A, z, rcond=None)
        par[i] = p
        sse[i] = float(((A @ p - z) ** 2).sum())
    k = int(np.argmin(sse))
    edge = k in (0, len(g) - 1)
    return dict(tau=None if edge else float(g[k]), best_on_grid=float(g[k]), floor=float(par[k, 0]),
                amplitude=float(par[k, 1]), sse=float(sse[k]), t_peak=tp, n_frames=int(len(z)), edge=bool(edge),
                status="at the grid's edge: none" if edge else 'read')


def tau_of_stage(per_fly: Mapping[str, Optional[float]], min_flies: int = TAU_MIN_FLIES) -> dict:
    """The stage's tau (ruling 18): the median over the flies that give one, read where `min_flies` or more do;
    'words' "not slower than the indicator shows" where it is under 0.8 s (the indicator's decay is 0.53 s)."""
    v = [float(x) for x in per_fly.values() if x is not None and np.isfinite(float(x))]
    read = len(v) >= int(min_flies)
    tau = float(np.median(v)) if read else None
    words = None
    if tau is not None and tau < TAU_INDICATOR_S:
        words = TAU_INDICATOR_WORDS
    return dict(tau=tau, read=bool(read), n_flies=len(v), n_flies_all=len(per_fly), min_flies=int(min_flies),
                words=words)


def tau_differs(tau: Optional[float], named: Sequence[float] = TAUS_S, share: float = TAU_DIFFERS) -> bool:
    """Whether the frames' tau differs from both named time constants (1 s and 3 s) by more than a fifth of each."""
    return bool(tau is not None and all(abs(float(tau) - T) > share * T for T in named))


def tau_cells(stage_tau: Mapping) -> List[Tuple[str, str, float]]:
    """Ruling 18's cells, after the letter, in no class: the five terms at the frames' tau at the two antennal lobes
    of record, only where the tau is read and differs from both 1 s and 3 s by more than a fifth."""
    tau = stage_tau.get('tau') if stage_tau else None
    if not (stage_tau and stage_tau.get('read') and tau_differs(tau)):
        return []
    return [(a, k, float(tau)) for a in AL_OF_RECORD for k in TERMS]


def bouton_course(path: Path) -> Tuple[np.ndarray, np.ndarray, int]:
    """One bouton fly's course (E179's decay reader, `decay_fly`'s 'all' group, copied here unchanged in its steps
    since E179 returns only its fit): its per-frame file's noise variable (F) less each trial's pre-odor mean over its
    ROIs' pre-odor noise SD, the trials of each megamat odor averaged, the pairs (ROI, odor) above 2 SDs on the window
    of record (0.5 to 3.0 s), and their mean frame by frame. Returns (frame times, the course, the pairs)."""
    import xarray as xr
    from data_prep import remy_per_roi_data as RR
    E179 = _E179()
    v = E179.NOISE_VAR[E179.ROI_STAGE[TAU_STAGE]]
    ds = xr.open_dataset(path)
    try:
        t = np.round(ds['time'].to_numpy().astype(float), 6)
        stims = [str(s) for s in ds['stim'].to_numpy()]
        x = ds[v].to_numpy().astype(float)
    finally:
        ds.close()
    sd = RR.noise_sd(x, t, E179.PRE_WINDOW)
    keep = np.isfinite(sd) & (sd > 0)
    pre = x[..., RR.frame_mask(t, E179.PRE_WINDOW)].mean(axis=-1)
    Y = ((x - pre[..., None]) / np.where(keep, sd, np.nan)[None, :, None])[:, keep]
    del x
    o_t = np.asarray([RR.odor_of_stim(s) for s in stims])
    M = np.stack([Y[o_t == o].mean(axis=0) for o in E179.odors()], axis=1)          # ROIs x odors x frames
    rec = M[..., RR.frame_mask(t, E179.WINDOWS[E179.RECORD])].mean(axis=-1)
    sel = np.isfinite(rec) & (rec > TAU_CRITERION)
    return t, M[sel].mean(axis=0), int(sel.sum())


def bouton_frame_files(lock173: Optional[Mapping] = None) -> Dict[str, Tuple[Path, Optional[str]]]:
    """The bouton flies' per-frame files as E173's lock holds them (E173's `frame_sources`, the excluded fly 2022-10-21
    fly02 out): acq -> (path, the lock's sha256)."""
    E173M, E179 = _E173(), _E179()
    if lock173 is None:
        lock173 = json.loads((H.HERE / 'experiments' / 'E173_lock.json').read_text())
    held = lock173.get('frame_files') or {}
    out = {}
    for st, acq, p in E173M.frame_sources():
        if st != E179.ROI_STAGE[TAU_STAGE]:
            continue
        e = held.get(f'frames_{st}_{acq}')
        out[str(acq)] = (Path(p), e.get('sha256') if e else None)
    return out


def _E173():
    from experiments import E173_stage_windows as E
    return E


def part_tau_frames(log=print) -> dict:
    """Ruling 18, flies only: per bouton fly its course (`bouton_course`) from its per-frame file (its sha256 checked
    against E173's lock), its tau (`fit_tau`), the stage's tau (`tau_of_stage`) and the cells it asks for
    (`tau_cells`); tau_frames.json and tau_frames.csv (the courses). In no class."""
    require_kernels()
    P = _P()
    t0 = time.time()
    files = bouton_frame_files()
    excluded = [a for a in files if a.startswith('2022-10-21__fly02')]
    if excluded:
        raise RuntimeError(f'the excluded bouton fly is among the files: {excluded}')
    per, rows, courses = {}, [], []
    for acq, (p, sha) in sorted(files.items()):
        now = P._sha256_file(p)
        if sha is None or now != sha:
            raise ValueError(f"{acq}: its per-frame file differs from E173's lock ({now} against {sha})")
        t, c, n_pairs = bouton_course(p)
        f = fit_tau(t, c)
        per[acq] = f.get('tau')
        rows.append(dict(acq=acq, n_pairs=n_pairs, sha256=now, **f))
        courses.append(pd.DataFrame(dict(acq=acq, t=t, course=c)))
        log(f"tau frames {acq}: {n_pairs} pairs, tau {f.get('tau')} ({f['status']}; best on the grid "
            f"{f.get('best_on_grid')}) ({time.time() - t0:.0f} s)")
    st = tau_of_stage(per)
    cells = tau_cells(st)
    rec = dict(part='tau_frames', script=SCRIPT, rule=tau_rule(), flies=rows, stage=st,
               differs_from_named=tau_differs(st.get('tau')), cells=[cell_key(*c) for c in cells],
               cells_words=('the five terms at that tau at the two antennal lobes of record, after the letter, in no '
                            'class' if cells else 'none: the tau is not read or does not differ from both 1 s and 3 s '
                            'by more than a fifth'),
               numpy_kernels=numpy_kernels(), host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1),
               **P._commits())
    P._write_json(out_dir() / 'tau_frames.json', rec)
    pd.concat(courses, ignore_index=True).to_csv(out_dir() / 'tau_frames.csv', index=False)
    log(f"tau frames: the stage's tau {st['tau']} ({st['n_flies']} of {st['n_flies_all']} flies give one; "
        f"{st['words'] or ''}); cells {rec['cells']}")
    return rec


def tau_rule() -> dict:
    """Ruling 18's rule as the lock records it."""
    return dict(flies="per bouton fly (E173's frame_sources, the excluded fly 2022-10-21 fly02 out; the files' sha256 "
                      "as E173's lock holds them)",
                course="E179's decay reader's course: the mean, frame by frame, over the pairs above 2 SDs on the "
                       'window of record (0.5 to 3.0 s)',
                fit=('from the fly\'s highest frame within 0.5 to 1.5 s to 3.0 s, floor + amplitude x exp(-(t - '
                     't_peak) / tau) by least squares, tau on a grid from 0.2 to 10 s in steps of 2 % (0.2 x 1.02^k '
                     'up to 10 s), the floor and amplitude linear at each tau'),
                edge="a fly whose best tau is the grid's first or last value gives none",
                stage='the median, read where three or more of the five flies give one',
                indicator=f'a tau under {TAU_INDICATOR_S} s is written "{TAU_INDICATOR_WORDS}" (its decay is 0.53 s)',
                cells='the five terms at that tau at the two antennal lobes of record, after the letter, only where it '
                      'is read and differs from both 1 s and 3 s by more than a fifth (|tau - T| > T / 5 for each)',
                grid=dict(lo=TAU_GRID_RANGE[0], hi=TAU_GRID_RANGE[1], step=TAU_GRID_STEP, n=int(len(tau_grid()))),
                peak_window=list(TAU_PEAK_WINDOW), fit_end=TAU_FIT_END, min_flies=TAU_MIN_FLIES,
                criterion=TAU_CRITERION, differs=TAU_DIFFERS, in_class=False)


# ---------------------------------------------------------------------------
# the cells beside (rulings 10, 18, 21): after the letter, in no class

def cells_beside(stage_tau: Optional[Mapping] = None, passing: Sequence[str] = ()) -> Dict[str, list]:
    """The cells read beside, after step 1's letter and in no class: 'family' (ruling 21: the family's own cell and its
    10, each term at both time constants sized on its own fit half and read as the others); 'frames_tau' (ruling 18:
    `tau_cells`); 'kernel' (ruling 10: the cells without a term and each passing cell at its sizes of record, read
    through E180's kernel at E196's dendrite decay, 0.712 s, before the lab window and the samples)."""
    fam = ['family'] + [cell_key('family', k, t) for k in TERMS for t in TAUS_S]
    ft = [cell_key(*c) for c in tau_cells(stage_tau or {})]
    ker = list(ALS) + sorted(str(c) for c in passing)
    return dict(family=fam, frames_tau=ft, kernel=ker)


def cells_beside_words() -> dict:
    """The lock's `cells_beside`: what is read beside, when, and why (no letter or gate waits on them)."""
    return dict(
        family=dict(cells=cells_beside()['family'], ruling='family_beside (21)',
                    words="the family's 10 cells and its cell without a term, sized on its own fit half and read as "
                          'the others, once the 20 are classed and posted; no letter or gate waits on them'),
        frames_tau=dict(cells='the five terms at the frames\' tau at the two antennal lobes of record (up to 10)',
                        ruling='tau_frames (18)',
                        words="only where the boutons' tau is read and differs from both 1 s and 3 s by more than a "
                              'fifth; after the letter'),
        kernel=dict(cells='the cells without a term (fitted, a3141, family) and each passing cell at its sizes of '
                          'record', ruling='sample_time (10)',
                    words="read through E180's kernel at 0.712 s (E196's decay at the dendrites, unrounded "
                          "0.7119903774295997) before the lab window and the samples; it says how much of a pass the "
                          "indicator's lag could take"),
        in_class=False, after='the letter and its post')


# ---------------------------------------------------------------------------
# the lock: definitions and open points

def definitions(shared28: Optional[Mapping] = None) -> dict:
    """The entry's definitions as ruled (the rulings' section 3), with the flies' targets on the 28 (`shared28`, the
    `flies_block` the lock records; None: not given)."""
    s28 = dict(shared28) if shared28 is not None else None
    a28 = (s28 or {}).get('all') or {}
    return dict(
        pulse_s=PULSE_S,
        port="the numpy port of olfsysm's ORN, LN and PN layers at megamat's 3 s pulse (E180's step 0; E178's "
             "step0_stage, E135's layers); it must return E180's step-0 saved values exactly",
        dendrite_reading=("the PN rates of the 28 shared glomeruli at each fly's own sample times, pair by pair (the "
                          "window tables' early and late times), through the dendrite stage's reading of record, by "
                          "E196's reader, as the median over eight draws of the flies' noise. Read on the flies with "
                          "every glomerulus, the reader must return E196's 0.774 and 1.526 (the index from E196's "
                          "per-repeat windows, saved by hal). The flies' targets and intervals are then the same "
                          "reader's on the 28 glomeruli the model has (E196's values hold VA4, 69 of its 1,144 read "
                          "pairs)"),
        terms={k: dict(words=v, subtraction=k in SUBTRACTIONS, gain=k in GAINS) for k, v in TERM_KINDS.items()},
        term_rule="each zero at the onset, following its drive through one time constant, and acting on the PN's side "
                  "of the lateral term",
        taus_s=list(TAUS_S), tau_beside="the one read from the boutons' frames (Remy's, 0.2 s apart; E173's files), "
                                        'by a rule in the lock',
        antennal_lobes=dict(of_record=list(AL_OF_RECORD), beside=list(AL_BESIDE),
                            words="the fitted model's (additive term 1017, PN gain x1.09) and the cell at 3141; the "
                                  "family's 31.4 beside"),
        n_cells=len(cells_of_record()),
        sizes=dict(words="solved per cell on the fit half of the dendrite flies: a single term to that half's "
                         "responders kept on the 28 glomeruli (0.811; 0.791 with VA4), a pair also to its index there "
                         '(fixed in the lock from the flies before any term; 1.621 with VA4). They are one or two '
                         'numbers fixed by the recordings; nothing is searched',
                   kept_target=a28.get('kept_fit'), index_target=a28.get('index_fit'), pairs=list(PAIRS),
                   reading='the median over the eight draws (ruling 12)', rtol=SIZE_RTOL, max_doublings=N_DOUBLINGS,
                   with_va4=dict(kept_target=FIT_HALF_KEPT, index_target=FIT_HALF_INDEX)),
        passes=dict(
            held=dict(words="on the held-out half's pairs and times, responders kept and the index inside the flies' "
                            'intervals on the 28 glomeruli (0.739 to 0.854 for responders kept, the index\'s fixed in '
                            'the lock from the flies before any term; with VA4, 0.725 to 0.827 and 1.343 to 1.741)',
                      kept_interval=[a28.get('kept_lo'), a28.get('kept_hi')],
                      index_interval=[a28.get('index_lo'), a28.get('index_hi')], inclusive=True,
                      with_va4=dict(kept_interval=list(KEPT_INTERVAL), index_interval=list(INDEX_INTERVAL))),
            odors=dict(words="sized on half of the odors to the fit half's values on those odors, the same on the "
                             "other half against the flies' intervals on that half, both ways",
                       halves=dict(A=list(ODOR_HALF_A_RULED), B='the other nine'), ways=['A_to_B', 'B_to_A'],
                       fallback=("where a half's fit-half index is not finite or over every bound, or over 100 of "
                                 "its 1,000 resamples drop, the index is not asked on the way that uses it; a single "
                                 "term is judged there on responders kept alone, a pair keeps its all-odor gain and "
                                 "solves its subtraction to the half's responders kept"),
                       max_dropped=INDEX_HALF_MAX_DROPPED, reading=RULING_READINGS['odor_halves']),
            boutons=dict(words="the PN stage read as boutons half of the way or more from the cell's own value to the "
                               "flies' 0.68, its index over 1, on 6 of 8 seed indices", target=BOUTON_TARGET,
                         share=BOUTON_SHARE, min_seed_indices=MIN_SEED_INDICES, n_seed_indices=N_SEED_INDICES),
            dendrites=dict(words="the PN dendrites' error over the lab's window not above the cell's own by more than "
                                 '0.098', spread=PN_DENDRITE_SPREAD, quoted=PN_DENDRITE_SPREAD_QUOTED)),
        flies=dict(kept=FLIES_KEPT, index=FLIES_INDEX, halves_kept=HALVES_KEPT, halves_index=HALVES_INDEX,
                   kept_interval=list(KEPT_INTERVAL), index_interval=list(INDEX_INTERVAL),
                   source="E196's windows.json, stages.pn_dendrite (under amendment a1), every glomerulus: the "
                          "identity's values (ruling 9)",
                   shared28=s28),
        step2_gate=dict(words="a term passes at the fitted model's antennal lobe, and E204 gives neither (z) nor (c). At "
                              "most two cells go on, those with the lowest PN dendrites' error",
                        e204_blocking=list(E204_BLOCKING), max_cells=STEP2_MAX_CELLS),
        budget_mb_reads=BUDGET_MB_READS, megamat_bar=MEGAMAT_BAR, megamat_bar_beside=MEGAMAT_BAR_BESIDE,
        design=[dict(d) for d in DESIGN],
        stop_rules={'0': 'if an identity fails, the entry ends with (z)',
                    '1': 'if no term passes, the entry ends with (d)'},
        outcomes=dict(OUTCOMES), outcome_order=list(OUTCOME_ORDER), outcomes_beside=list(OUTCOMES_BESIDE),
        chances=dict(CHANCES), closes_e_3141=CLOSES_E_3141)


def implementation(kernel_tau: Optional[float] = None) -> dict:
    """The code's choices as ruled and its constants (`kernel_tau`: ruling 10's kernel beside, E196's dendrite decay
    as windows.json holds it)."""
    return dict(sub_site=SUB_SITE, build_drive=BUILD_DRIVE, rise_drive=RISE_DRIVE, adapt_drive=ADAPT_DRIVE,
                adapt_gain=ADAPT_GAIN, sample_time=SAMPLE_TIME, glomeruli=GLOMERULI,
                flies_glomeruli=FLIES_GLOMERULI, curve_on=CURVE_ON, noise=NOISE,
                draws=dict(n=N_DRAWS, seeds=draw_seeds(), rule="draw s from default_rng([20500 + s, the fly's index "
                                                                "in the seven dendrite flies, sorted]), s = 0 to 7, "
                                                                "the same for every cell, term and size",
                           reading='the median over the draws that give a value (numpy median); not read where '
                                   'fewer than six do; an index over every bound (1e9) counts as a value above '
                                   'every interval; each draw\'s value saved',
                           min_read=MIN_DRAWS_READ),
                dendrite_seed=DENDRITE_SEED, n_repeats=N_REPEATS, lab_window=list(LAB_WINDOW), criterion=CRITERION,
                size_rtol=SIZE_RTOL, n_doublings=N_DOUBLINGS, n_bisect_max=N_BISECT_MAX, start_size=dict(START_SIZE),
                solve_words=("the bracket from START_SIZE by doubling (sizes start x 2^k, k = 0 to 20), then bisection "
                             "until hi - lo <= 1e-3 hi; a pair's gain bisected until hi - lo <= 1e-3 of the gain "
                             "alone's size; the solves to responders kept read no index"),
                odor_half_seed=ODOR_HALF_SEED, odor_half_max_dropped=INDEX_HALF_MAX_DROPPED, index_over=INDEX_OVER,
                identity_tol=IDENTITY_TOL, reader_tol=READER_TOL,
                kernels_required=dict(env=KERNELS_ENV, value=KERNELS_DISABLE, refused=list(KERNELS_REFUSED),
                                      refused_prefix=KERNELS_REFUSED_PREFIX,
                                      words="every E205 process under NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' "
                                            "(numpy's X86_V3 kernels); the parts refuse where the features in use "
                                            "(baseline and dispatched) hold X86_V4 or an AVX512 group"),
                numpy_kernels=numpy_kernels(),
                kernel_beside=dict(tau=kernel_tau, quoted=KERNEL_BESIDE_TAU_QUOTED,
                                   source="E196's windows.json, stages.pn_dendrite.decay_tau_s",
                                   kernel="E180's exp_kernel (causal, unit area) on the PN rates before the lab window "
                                          'and the samples', in_class=False),
                tau_rule=tau_rule(), readings=dict(RULING_READINGS),
                e180_cells=list(E180_CELLS), e180_dendrite_columns=list(E180_DENDRITE_COLUMNS))


def build_drive_means(stage) -> dict:
    """Ruling 2's record: megamat's mean ORN input by odor, the build drive's plateau (the mean over every model
    glomerulus of the ORN delta, Hz; `sub_drive` 'build' settles there while the odor is on)."""
    m = stage.delta.mean(axis=0)
    d = stage.delta.loc[(stage.delta != 0).any(axis=1)]
    mi = d.mean(axis=0)
    return dict(by_odor={str(k): float(v) for k, v in m.items()}, min=float(m.min()), max=float(m.max()),
                all_positive=bool((m > 0).all()), n_glomeruli=int(stage.delta.shape[0]),
                words="the mean over the model's glomeruli of the ORN rates less their spontaneous rates, per odor "
                      "(its plateau while the odor is on), over every model glomerulus as the LN layer reads it",
                over_input_glomeruli=dict(min=float(mi.min()), max=float(mi.max()), n_glomeruli=int(d.shape[0]),
                                          words="the same means over the glomeruli with ORN input only: the rulings' "
                                                "'17 to 59 Hz'; the drive's are these times their share of the "
                                                'model glomeruli'))


def _opt(option: str, means: str) -> dict:
    return dict(option=option, means=means)


OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='term_site', point="'acting on the PN's side of the lateral term': how each term enters the port's "
                               'equations',
         draft='a', constants='SUB_SITE',
         options=[_opt("a: in olfsysm's PN equation (sim_PN_layer), the LN layer and its lateral term untouched: the "
                       "subtraction from the equation's target after the lateral term's division (dPN = -PN + "
                       "spont_pn + 200 tanh((drive + offset) tanhsc / 200 inh) - S), the gain on the glomerulus's ORN "
                       'delta inside the tanh, before the lateral factor',
                       "a subtraction from the rate (within the PN's 10 ms time constant), weakest responses lose "
                       'most; step 2 would be one line in sim_PN_layer'),
                  _opt('b: the subtraction on the drive inside the tanh, (drive - S + offset) tanhsc / 200 inh',
                       'the subtraction is divided by the lateral term and saturates with the tanh: the strong, '
                       'saturated responses lose less (pushes the index up), the size in ORN Hz'),
                  _opt('c: the subtraction on the read rate only, max(PN - S, 0), the equation untouched',
                       'the same as (a) for a single term; in a pair the adaptation then sees the rate before the '
                       'subtraction'),
                  _opt("d: in the lateral term's denominator (pn_inhadd + 0.25 inhA + 0.75 inhB + S)",
                       "a divisive term on the LN's side, which the entry's words seem to exclude; the strongest fall "
                       'most (as E180 found for the slowed lateral term)')]),
    dict(id='build_drive', point="'a subtraction from each PN's rate that follows the antennal lobe's summed input'",
         draft='a', constants='BUILD_DRIVE',
         options=[_opt("a: per odor the mean over the model's glomeruli of the ORN rates less their spontaneous rates "
                       '(Hz), not rectified', 'the input the LN layer reads, odor part only; the size in PN Hz per Hz'),
                  _opt('b: the sum over glomeruli', 'the same as (a) up to the size\'s unit (x the number of '
                                                    'glomeruli)'),
                  _opt("c: the LN layer's response or its slow conductance inhB", "the lateral term's own state: the "
                       "drive then carries the LN's dynamics, and the term's time constant is added to tauGB's"),
                  _opt('d: the mean over the 28 shared glomeruli only', 'a narrower "summed input"; the odors with '
                       "input outside the 28 then build less")]),
    dict(id='rise_drive', point="'the same subtraction, equal for every odor (a threshold that rises)'",
         draft='a', constants='RISE_DRIVE',
         options=[_opt('a: the stimulus row (1 while the odor is on), so the threshold is size x (1 - exp(-t / tau)) '
                       'Hz from the onset, the same for every odor and PN', 'a rising threshold in Hz, odor-blind'),
                  _opt("b: the build drive averaged over the panel's odors", 'equal for every odor but shaped by the '
                       "mean input's own course (nearly (a) at time constants of seconds)"),
                  _opt('c: as (a), applied as a threshold on the read rate (term_site c)', 'see term_site')]),
    dict(id='adapt_form', point="'a gain on each glomerulus's drive that falls with that PN's own rate'",
         draft='a', constants='ADAPT_DRIVE, ADAPT_GAIN',
         options=[_opt("a: g = 1 / (1 + a A) on the ORN delta, A the PN's own rate above its rate at the onset step "
                       '(rectified) through tau', 'divisive, never negative; zero for a PN that does not respond'),
                  _opt("b: A following the PN's total rate (spontaneous included)", 'every PN adapts its drive by '
                       'its spontaneous rate too (a static gain change at seconds)'),
                  _opt('c: g = exp(-a A) or max(0, 1 - a A)', 'other shapes; (c2) can silence a drive entirely'),
                  _opt('d: the gain on (drive + offset)', "the PN's offset adapts too")]),
    dict(id='term_state', point="'each zero at the onset, following its drive through one time constant'",
         draft='a', constants='low_pass',
         options=[_opt('a: forward Euler on the 0.5 ms steps, the state 0 up to the onset step, following its drive '
                       "after the odor's end too", 'as olfsysm steps its layers'),
                  _opt('b: the exact exponential update', 'differs by about dt / tau (5e-4) of the state'),
                  _opt("c: the state reset or frozen at the odor's end", 'no effect inside the windows read (all '
                       'within 0 to 3 s)')]),
    dict(id='size_solve_single', point="'a single term to that half's responders kept (0.791)'",
         draft='a', constants='solve_single, N_BISECT, START_SIZE',
         options=[_opt("a: bisection on the model read as the dendrites on the fit half's 3 flies, with the reading's "
                       "noise at a fixed seed: the smallest size whose kept is at or under 0.79146 (kept is a step "
                       "function of the size under fixed noise); the bracket by doubling from a start; 0 where the "
                       'antennal lobe alone is at or under it; not reached after 40 doublings',
                       'one number per cell, fixed by the recordings; reaches the target to the step of one pair'),
                  _opt('b: the same on the noise-free read', 'the solve then does not see the noise that the '
                       'criterion reads through'),
                  _opt('c: the size at the rounded 0.791', 'differs by under a pair')]),
    dict(id='size_solve_pair', point="'a pair also to its index (1.621)'",
         draft='a', constants='solve_pair',
         options=[_opt('a: along the curve where the fit half keeps 0.79146 (the subtraction solved for each gain '
                       'size), the gain size bisected to the index 1.62086 between the subtraction alone and the gain '
                       "alone; 'not reached' (the pair not sized, it cannot pass) where 1.621 lies outside the two "
                       "ends' indices",
                       'one root, between the single terms; assumes the index moves one way along the curve'),
                  _opt('b: a 2-D root (Newton) from the single terms\' sizes', 'may find a root outside the two ends '
                       'or none; less reproducible under the step-function kept'),
                  _opt('c: least squares on both targets', 'always gives sizes, even where the pair cannot reach '
                       'both')]),
    dict(id='flies_index', point="'read on the flies, it must return E196's 0.774 and 1.526': the index",
         draft='not run', constants='part_identity',
         options=[_opt("a: hal (E196's host) saves the per-repeat early and late window values (a new E196 output in "
                       'data/megamat_orn_pn_windows/, read from the traces under Tom\'s word of 2026-12-22), then '
                       'identity (ii) reads the index on them',
                       "the identity as the entry wrote it; E196's folds (E179's) need the repeats, which "
                       'window_tables.csv (trial means over read repeats) does not hold'),
                  _opt("b: E205 calls E196's stage_windows itself (reads Tom's traces anew)", "allowed by Tom's word, "
                       'but not in this phase\'s brief'),
                  _opt("c: the index replaced on both sides by a fold-free index on trial means (E179's "
                       'noise_free_index on the window tables)', "new targets and intervals, not E196's 1.526, 1.621 "
                       'and 1.343 to 1.741 (a substitute)'),
                  _opt("d: identity (ii) for the kept alone; the index read on the model only, against E196's saved "
                       'values', 'the reader is checked on the flies for the kept, not for the index')]),
    dict(id='glomeruli', point="'the PN rates of the 28 shared glomeruli' against E196's values, which are of every "
                               "glomerulus the flies' loader holds (VA4 too)",
         draft='a', constants='GLOMERULI',
         options=[_opt("a: the model on the 28; the flies' targets and intervals E196's, of all their glomeruli",
                       "the identity returns 0.774; the targets hold VA4's pairs (69 of 1,144 read), which the model "
                       'cannot read'),
                  _opt('b: the flies restricted to the 28 for the targets and intervals', 'the targets re-read on the '
                       "same pairs as the model's (identity_reader.json gives the kept there); the index needs "
                       'flies_index'),
                  _opt("c: the model's VA4 PN (no ORN input) read as a non-responder", 'a fixed non-responder in the '
                       "model's read pairs")]),
    dict(id='sample_time', point="'at each fly's own sample times, pair by pair (the window tables' early and late "
                                 "times)'",
         draft='a', constants='SAMPLE_TIME',
         options=[_opt("a: each pair's mean read time (the window tables' t_early, t_late), the PN rate at the nearest "
                       '0.5 ms step, less the settled pre-odor mean', 'the entry\'s words; one time per pair and '
                       'window'),
                  _opt("b: each read repeat's own time (E196's inventory_samples.csv, times only), one noise trial "
                       'each', 'the times as the flies were sampled, trial by trial'),
                  _opt("c: the rate through an indicator kernel before sampling (E180's 0.53 s, the boutons' decay, "
                       "or E196's dendrite decay 0.712 s)", 'the dendrites\' dF/F lags the rate; a fall within the '
                       'pulse is smoothed and delayed'),
                  _opt("d: the mean over the sample's frame", 'a few ms; negligible at seconds'),
                  _opt("e: the times shifted by the odor's arrival lag", "none could be measured (E196's PID line "
                       'carries no odor signal); times are from the valve\'s rise, the model\'s onset at 0')]),
    dict(id='dendrite_reading', point="'through the dendrite stage's reading of record'",
         draft='a', constants='CURVE_ON, NOISE, dendrite_curve, residual_sds',
         options=[_opt("a: in E196's noise units: kcq's quantile curve (fit_stage_curve, fly-weighted, no noise-aware "
                       "fit) from the model's lab window (0 to 3 s less the settled pre-odor mean, 28 x 17) to the "
                       "flies' lab-window trial means (window_tables 'lab', every pair of the 28), set on each cell's "
                       "own values; the flies' residual SD of each window (E196's planted_summary: early 2.481, late "
                       "1.968) on each read repeat; E196's criterion 2.0",
                       "the reading of record's kinds (quantile curve, residual noise, the flies' criterion) in the "
                       "units E196's reader reads"),
                  _opt('b: the curve of the antennal lobe without the term held for its terms', 'a term\'s change '
                       "of the lab window's distribution is then not absorbed by the curve (a subtraction lowers "
                       'every window, not only the late one)'),
                  _opt("c: the reading of record literally (the loader's population and units, kcq's set_curve and "
                       "noise) with E196's criterion", "mixes the loader's units with E196's"),
                  _opt('d: noise-free (one trial)', "the index then by E179's noise_free_index")]),
    dict(id='noise_seed', point="the dendrite read's noise draws",
         draft='a', constants='DENDRITE_SEED, noise_draws',
         options=[_opt("a: one generator per fly, default_rng([20500, the fly's index]), the same draws for every "
                       'cell, term and size', 'common draws: the solve and the cells differ by the term alone'),
                  _opt("b: eight seeds (E136's seed indices), the median or 6 of 8", 'as part 3 reads the boutons')]),
    dict(id='odor_halves', point="'sized on half of the odors, the same on the other half'",
         draft='a', constants='ODOR_HALF_SEED, odor_halves, part_odors',
         options=[_opt("a: the 17 odors split by kcq.population_fit.split_halves(17, 1, 0) (8 and 9); the sizes "
                       "solved on the fit half's flies on one odor half (to the fit half's 0.791 / 1.621), the "
                       "held-out half's flies read on the other odor half, kept and index inside the flies' "
                       'intervals of record, both ways', 'held out in flies and odors at once'),
                  _opt('b: all flies read on the other odor half', 'held out in odors only'),
                  _opt('c: the intervals of the odor half itself', 'the kept re-read from the window tables; the '
                       'index needs flies_index'),
                  _opt('d: the two odor halves\' sizes compared (within a stated ratio)', 'a size test, not a '
                       'reading test')]),
    dict(id='seed_indices', point="'the PN stage read as boutons half of the way or more from the cell's own value "
                                  "to the flies' 0.68, its index over 1, on 6 of 8 seed indices'",
         draft='a', constants='part_boutons',
         options=[_opt("a: E180's step-0 reading (bouton_readings: the hemibrain's bouton counts of E175's family "
                       "reads, the bouton stage's reading of record at each of the eight wirings' E136 seed indices, "
                       'no APL, no kernel): responders late over early (0.5 to 1 against 2 to 3 s) at most own - 0.5 '
                       "(own - 0.67825), own the same antennal lobe without the term at the same seed index "
                       "(beyond 0.68 counts), and E179's index of record over 1",
                       "E180's step 0 read the same stage; 'seed indices' as its 'wirings' bouton counts'"),
                  _opt("b: inside E173's interval (0.625 to 0.732) instead of half of the way", 'a stricter test'),
                  _opt("c: through E180's kernel (0.53 s)", "the boutons' indicator decay"),
                  _opt('d: eight noise seeds on the hemibrain wiring alone', 'the same counts, other seeds')]),
    dict(id='pass_dendrites', point="'the PN dendrites' error over the lab's window not above the cell's own by more "
                                    "than 0.098'",
         draft='a', constants='part_dendrites',
         options=[_opt("a: E180's pn_dendrite_rows over 0 to 3 s (E175's lab window at the 3 s pulse), the held-out "
                       "half, the mean over the eight wirings (E136's StageLoss, strength by odor), the cell less the "
                       "same antennal lobe without the term, at most E175's 0.09757 (unrounded)",
                       "E180's step-0 class's reading"),
                  _opt('b: the mean over T', 'the four held-out wirings'),
                  _opt('c: against all flies', '')]),
    dict(id='pass_held', point="'on the held-out half's pairs and times, responders kept and the index inside the "
                               "flies' intervals'",
         draft='a', constants='part_held',
         options=[_opt("a: the held-out half's 4 flies read with the fit half's sizes; inside E196's 90 % intervals "
                       'over resampled flies, unrounded (0.72521 to 0.82721; 1.34340 to 1.74134), inclusive',
                       "the entry's numbers"),
                  _opt("b: the held-out half's own interval", 'not in E196\'s record (needs a resample of its 4 flies '
                       'and, for the index, flies_index)')]),
    dict(id='al_cells', point="'the fitted model's (additive term 1017, PN gain x1.09) and the cell at 3141'",
         draft='a', constants='al_cells',
         options=[_opt("a: fitted: E175's lock's pn_kws (pn_inhadd 1017.303, pn_inhsc 598.854 = inhsc_for(1017.3) x "
                       "1.0936; E178's base-fitted); 3141: E180's a3141 (inhsc_for(3141), gain 1; the stage table's "
                       "BK-a3141-g1 row is the fitted model's calyx at it); the family's 31.4 beside (E180's "
                       'a31p4088)', 'identity (i) checks the cells at 31.4 and 3141 against E180 and the fitted one '
                       "against E178"),
                  _opt("b: 3141 at E178's gain 0.36", "E178's other cell (its stage table row 0.830430)"),
                  _opt('c: 3141 at the fitted gain x1.09', 'not read before')]),
    dict(id='tau_frames', point="'the one read from the boutons' frames (Remy's, 0.2 s apart; E173's files), by a "
                                "rule in the lock'",
         draft='not read', constants='-',
         options=[_opt("a: per bouton fly (E173's per-frame files, data/remy_per_roi/source/, the excluded fly out), "
                       "the responders' (2 SDs on the window of record) mean course over 0.5 to 3.0 s fitted by "
                       'r_inf + (r0 - r_inf) exp(-(t - 0.5) / tau), least squares; the median over flies',
                       'the fall\'s own time constant at the boutons'),
                  _opt('b: the time at which the pooled responders\' fall over 0.5 to 3 s reaches 1 - 1/e of its '
                       'extent', 'model-free; coarse at 0.2 s frames'),
                  _opt('c: as (a) on the share of pairs above the criterion frame by frame', 'the fall of responders '
                       'kept, the entry\'s measure, rather than of the level'),
                  _opt("d: E179's decay after the odor's end (0.53 s)", "the indicator's decay, not the fall's; named "
                       'to exclude it')],
         beside='read beside: its cells (each term at the frames\' tau at both antennal lobes) in no class, or classed'),
    dict(id='pass_unit', point="'a term passes' and 'if no term passes'",
         draft='a', constants='step1_letter',
         options=[_opt('a: each of the 20 cells (term x tau x antennal lobe of record) is classed; a term passes where '
                       'any of its cells passes; (d) where no cell passes', "the entry's 20 cells"),
                  _opt('b: a term passes only where it passes at both time constants', 'stricter')]),
    dict(id='letter_3141_only', point='a term passes at the cell at 3141 only',
         draft='none', constants='step1_letter',
         options=[_opt('a: no letter; stated as "passes at 3141 only"; step 2 not run (its gate asks the fitted '
                       "model's antennal lobe)", 'no outcome of the entry names it'),
                  _opt('b: (d)', '"no term passes" read at the fitted antennal lobe'),
                  _opt('c: (e)', '"a term passes, and step 2 is not run"')]),
    dict(id='family_beside', point="'the family's 31.4 goes beside'",
         draft='a', constants='AL_BESIDE',
         options=[_opt('a: each term at both time constants sized on its own fit half and read as the others, in no '
                       'class', '10 cells more, about a third more compute'),
                  _opt('b: not read in step 1', '')]),
    dict(id='numpy_kernels', point="'it must return that step's saved values exactly' on viki, whose CPU runs numpy's "
                                   'AVX-512 kernels (X86_V4, AVX512_ICL); E180\'s step 0 ran on atlas, E178\'s on hal',
         draft='both recorded', constants='numpy_kernels, --tag',
         options=[_opt("a: every E205 run on viki under NPY_DISABLE_CPU_FEATURES='X86_V4 AVX512_ICL' (numpy's X86_V3 "
                       "kernels): identity (i) then holds bit for bit on all 2,736 values and E178's 288 "
                       '(identity_port_x86v3.json)', "exactly as written; viki's numbers comparable bit for bit with "
                       "hal's and atlas's"),
                  _opt("b: viki's default kernels with a tolerance (e.g. 1e-12; E196's imposed arm took 1e-9 Hz for "
                       "a table made on viki against hal's)", '25 of the 2,736 values differ by at most 8.9e-16 '
                       '(identity_port.json); the traces equal E180\'s code bit for bit on viki'),
                  _opt("c: tolerance 0 on viki's default kernels", 'identity (i) fails: (z) by a floating-point '
                       'effect of the host, not of the code (E180\'s 18 code files are byte-identical to its step-0 '
                       'code state)')]),
    dict(id='stage_table', point="what the entry's stage table and its Why rest on (checked against the CSVs)",
         draft='as checked', constants='QUOTED_CHECKS',
         options=[_opt("a: E174's 0.010 is the fitted model's calyx at the additive term 1000 (BK_a1000_g1, low_on); "
                       "the family's calyx at 1000 reads 0.005 (F_inhadd1000)", "the entry's \"the family's calyx\" "
                       'is the wrong label; the number stands'),
                  _opt("b: E197's 100 % and 80 % are its 'reference' draw (writeup_part_a.csv); its locked 'within' "
                       "draw gives 0.614 and 0.591, E143's 0.872 and 0.959", 'the shares depend on the draw'),
                  _opt('c: every other quoted number matches its CSV', '')]),
)

# what the entry's numbers were checked against (a read-only check, 2026-12-22, by a subagent of this code's)
QUOTED_CHECKS: Tuple[dict, ...] = (
    dict(what='the flies (the fit half as the prediction)', quoted=[0.798, 0.817, 0.830, 0.970, 0.856],
         source="E136_stage_population_fit/measure_strength/writeup_values.csv, arm yardstick_half_to_half, held",
         found=[0.7980010, 0.8168529, 0.8302822, 0.9696486, 0.8563938], match=True),
    dict(what='the fitted model, half-second pulse', quoted=[0.858, 1.005, 0.905, 0.961, 0.934],
         source="E175_flies_pulse_stages/score_megamat.csv, arm 'fitted@0.5s', T mean",
         found=[0.858277, 1.004884, 0.905382, 0.961440, 0.934465], match=True),
    dict(what="the fitted model, the flies' pulses", quoted=[0.941, 1.140, 0.962, 0.980, 1.009],
         source="E175_flies_pulse_stages/score_megamat.csv, arm 'fitted', window record, pn_window lab, T mean",
         found=[0.941208, 1.139552, 0.961772, 0.980465, 1.009070], match=True),
    dict(what='its calyx at the additive term 3141', quoted=[0.830, 0.985, 0.935, 1.125, 0.975],
         source="E178_additive_term_pulses/score_megamat.csv, BK-a3141-g1, record, flies' pulse, T mean",
         found=[0.830253, 0.984584, 0.934542, 1.125401, 0.974725], match=True),
    dict(what='the same with a depletion at 0.03', quoted=[0.830, 0.959, 0.878, 0.984, 0.915],
         source="E181_bound_and_depletion_terms/score_megamat.csv, E181:BK-a3141-g1-dep0.03@record, T mean",
         found=[0.830253, 0.959175, 0.877635, 0.984446, 0.915426], match=True),
    dict(what="E197: passes megamat's bar on 100 % and 80 % of resamples", quoted=[1.0, 0.80],
         source="E197_gate_room/writeup_part_a.csv, fitted, flies' pulse, pn_dendrite+pn_bouton (the 'reference' "
                "draw; the locked 'within' draw 0.614 / 0.591)", found=[1.0, 0.795], match=True),
    dict(what="E180's step 0: the PN stage read as boutons keeps 0.92 to 0.94, index under 1; lat4 at 1000 lowers "
              "the dendrites' error by 0.120", quoted=[0.92, 0.94, 0.120],
         source="E180_building_inhibition/step0_boutons.csv and step0.csv (held, to3, mean over 8)",
         found=[0.917848, 0.942186, 0.120455], match=True),
    dict(what="E174: response rate 0.010 at the family's calyx at 1000, the flies' 0.050", quoted=[0.010, 0.050],
         source="E174_pn_gain_ladder/score_low_conc.csv, low_on: 0.010104 is BK_a1000_g1 (the fitted model's calyx); "
                "the family's F_inhadd1000 reads 0.005196; low_flies_on 0.049873", found=[0.010104, 0.049873],
         match=False, note="the number matches the fitted model's calyx at 1000, not the family's"),
    dict(what="E175: the fitted model's APL16 somata with APL on worse than the family's beyond their spread",
         source="E175_flies_pulse_stages/classes.json, fitted.fall.panels.apl16.apl16.on: +0.1068, spread 0.0547",
         match=True),
    dict(what="every arm at the fitted model reads 0.941 at the dendrites at the flies' pulses; 0.830 at 3141",
         source='E175 to E181 score_megamat.csv, T mean', found=[0.941208, 0.830253], match=True),
)


# the 23 rulings, verbatim from the shared directory's notes/E205_rulings.md, section 1 (by RULINGS_PLANNER), in
# OPEN_POINTS' order; 'kind' as the note's count: 11 stand as drafted, 5 stand with an addition, 3 differ, 4 had no
# draft option
K_STANDS = 'stands as drafted'
K_ADDITION = 'stands with an addition'
K_DIFFERS = 'differs'
K_NO_DRAFT = 'no draft option'
RULINGS: Tuple[dict, ...] = (
    dict(id='term_site', n=1, option='a', kind=K_STANDS, changes_entry=False,
         text="term_site: (a). \"A subtraction from each PN's rate\" is a term on the rate after the lateral term's "
              "division. (b) puts it inside the tanh, (d) on the LN's side, which the entry's words exclude, and (c) "
              "lets a pair's gain see a rate the subtraction has not touched."),
    dict(id='build_drive', n=2, option='a', kind=K_STANDS, changes_entry=False,
         text="build_drive: (a). \"The antennal lobe's summed input\" is what the LN layer reads, over every model "
              "glomerulus; its odor part alone keeps the term zero at the onset. (c) would add the LN's dynamics to "
              "the named time constant. Megamat's 17 means are all positive (17 to 59 Hz), so \"not rectified\" "
              "changes nothing in step 1. Lock: record those means."),
    dict(id='rise_drive', n=3, option='a', kind=K_STANDS, changes_entry=False,
         text="rise_drive: (a). Equal for every odor and PN, whatever panel is run. (b) would make the term depend on "
              "the panel's other odors."),
    dict(id='adapt_form', n=4, option='a', kind=K_STANDS, changes_entry=False,
         text="adapt_form: (a). \"Falls with that PN's own rate\" and \"zero at the onset\" together give the rate "
              "above the onset step's. (b) would adapt every PN by its spontaneous rate, a static gain."),
    dict(id='term_state', n=5, option='a', kind=K_STANDS, changes_entry=False,
         text="term_state: (a). As olfsysm steps its layers, so step 2's option can return the port within 1e-9."),
    dict(id='size_solve_single', n=6, option='a', kind=K_ADDITION, changes_entry=False,
         text="size_solve_single: (a), with three additions. Target: the fit half's responders kept on the 28, "
              "0.8112944901607181 (ruling 9). Reading: the median over the eight draws (ruling 12). Tolerance: the "
              "bracket is closed to 1e-3 of the size, with at most 20 doublings. Responders kept moves in steps of "
              "one pair, so nothing finer can be read. The solves to responders kept need not read the index. Why: "
              "as drafted (40 and 40) a pair costs about 2,200 PN-stage runs a solve and three solves a cell, which "
              "is days against the entry's \"minutes\". At 1e-3 it is about 20 runs a single solve and under 300 a "
              "pair's."),
    dict(id='size_solve_pair', n=7, option='a', kind=K_ADDITION, changes_entry=False,
         text="size_solve_pair: (a), with the same additions. One root between the single terms, reproducible; (c) "
              "would size a pair that cannot reach both targets. The index target is the fit half's on the 28, from "
              "step 0. The gain is bisected to 1e-3 of the gain alone's size. \"Not reached\" stands: the pair is not "
              "sized and cannot pass, with both ends' indices written."),
    dict(id='flies_index', n=8, option='a', kind=K_NO_DRAFT, changes_entry=True,
         text="flies_index: (a) (changes the entry). hal saves E196's per-repeat windows (section 2). E196's reader "
              "and timing caches are on hal; (b) would redo its timing from the raw files on viki. Identity (ii) then "
              "asks, on every glomerulus: the file's trial means equal window_tables.csv within 1e-12, and the reader "
              "returns E196's responders kept and index with their halves and intervals within 1e-12. A failure is "
              "(z), provided hal's own check of its file passed. (c) replaces the targets. (d) leaves the index "
              "unchecked and gives none on the 28."),
    dict(id='glomeruli', n=9, option='b', kind=K_DIFFERS, changes_entry=True,
         text="glomeruli: (b) (differs; changes the entry's numbers). E196's values hold VA4, 69 of its 1,144 read "
              "pairs, which has no ORN input in the model. The main goal's like for like compares on what both sides "
              "have. The identity stays on every glomerulus (0.774 and 1.526). Targets and intervals are the same "
              "reader on the 28: all flies 0.793, fit half 0.811, held-out half 0.780, interval 0.739 to 0.854 "
              "(identity_reader.json, beside_shared28). The index on the 28 is read in step 0 from hal's file. Made "
              "with the flies' numbers in view and no term read. (c) would keep a glomerulus that cannot respond."),
    dict(id='sample_time', n=10, option='a', kind=K_ADDITION, changes_entry=False,
         text="sample_time: (a), with (c) beside. The entry's words. Beside, in no class: the cells without a term and "
              "each passing cell at its sizes of record, read through E180's kernel at 0.712 s (E196's decay at the "
              "dendrites) before the lab window and the samples. It says how much of a pass the indicator's lag could "
              "take."),
    dict(id='dendrite_reading', n=11, option='a', kind=K_STANDS, changes_entry=False,
         text="dendrite_reading: (a). It is the reading of record's kinds: each cell's own curve, set on its lab "
              "window and used for both samples; the flies' noise; E196's criterion. (b) would count a term's change "
              "of level as lost responders in both windows. The SDs stay E196's saved ones (2.481 and 1.968). Where "
              "hal's file allows, E179's residual_sd is checked against them, beside. Named in the note: a flat "
              "stand-in reads 0.982 through the windows' unequal noise alone, about a tenth of the fall asked. The "
              "cells without a term show it."),
    dict(id='noise_seed', n=12, option='b', kind=K_DIFFERS, changes_entry=False,
         text="noise_seed: (b), the median (differs). Eight draws, default_rng([20500 + s, the fly's index]) for s = 0 "
              "to 7, the same for every cell, term and size. Every reading of the model as the dendrites is the "
              "median over the eight: in the solves, on the held-out half and on the odor halves. Each draw's value "
              "is saved. Why: the flies' intervals already hold the flies' noise. One draw moves responders kept by "
              "an SD of 0.030 on the held-out half and 0.033 on the fit half, against an interval half-width of "
              "0.058. The median of eight moves it by 0.011. An index over every bound counts as above the interval. "
              "The index is \"not read\" where fewer than six draws give one."),
    dict(id='odor_halves', n=13, option="a's design with c's targets and intervals", kind=K_DIFFERS, changes_entry=True,
         text="odor_halves: (a)'s design with (c)'s targets and intervals (differs; changes the entry's line). The "
              "halves as drafted, split_halves(17, 1, 0): A is 2h, pa, 2-but, eb, ep, t2h, 1-6ol and ms; B the other "
              "nine. Each way (A to B, B to A): the sizes are solved on the fit half's flies on the first half's "
              "odors, to that half's own fit-half responders kept (and index, for a pair). The held-out half's flies "
              "are read on the other odors, against the flies' intervals on those odors (E196's resamples of the "
              "seven flies). Both ways must hold. Why: the flies differ by odor half. On the 28 the fit half keeps "
              "0.835 on A and 0.769 on B, with intervals 0.718 to 0.839 and 0.744 to 0.887. The all-odor target "
              "would missize the term on each half. Fallback, fixed before any term: where a half's fit-half index is "
              "not finite or over every bound, or over 100 of its 1,000 resamples drop, the index is not asked on the "
              "way that uses it. A single term is judged there on responders kept alone; a pair keeps its all-odor "
              "gain and solves its subtraction to the half's responders kept."),
    dict(id='seed_indices', n=14, option='a', kind=K_STANDS, changes_entry=False,
         text="seed_indices: (a). E180's step-0 reading is where the entry's 0.92 to 0.94 come from. A seed index is "
              "a noise seed of one PN stage, not a wiring, and the note says so."),
    dict(id='pass_dendrites', n=15, option='a', kind=K_STANDS, changes_entry=False,
         text="pass_dendrites: (a). E180's step-0 clause, at the unrounded 0.09757; T's mean beside."),
    dict(id='pass_held', n=16, option='a', kind=K_ADDITION, changes_entry=False,
         text="pass_held: (a), on the 28. Responders kept inside 0.7391362265204686 to 0.8542274855470376, "
              "inclusive. The index's interval comes from step 0, by E196's resamples on the 28. (b) is not in E196's "
              "record."),
    dict(id='al_cells', n=17, option='a', kind=K_STANDS, changes_entry=False,
         text="al_cells: (a). The stage table's row at 3141 is the gain-1 cell. Addition: every row of identity (i) "
              "is of record, the fitted cell's 288 values against E178's among them, since E180's step 0 holds no "
              "fitted cell and 10 of the 20 cells sit on it."),
    dict(id='tau_frames', n=18, option='a, made precise', kind=K_NO_DRAFT, changes_entry=False,
         text="tau_frames: (a), made precise; in no class. Per bouton fly (E173's frame_sources, the excluded fly "
              "out), E179's decay reader's course: the mean, frame by frame, over the pairs above 2 SDs on the window "
              "of record. From the fly's highest frame within 0.5 to 1.5 s to 3.0 s, fit floor + amplitude x "
              "exp(-(t - t_peak) / tau) by least squares, tau on a grid from 0.2 to 10 s in steps of 2 %. A fly "
              "whose best tau is the grid's first or last value gives none. The stage's tau is the median, read "
              "where three or more of the five flies give one. A tau under 0.8 s is written \"not slower than the "
              "indicator shows\" (its decay is 0.53 s). (c) reads single frames against a criterion made for window "
              "means. Its cells, after the letter: the five terms at that tau at the two antennal lobes of record, "
              "only where it is read and differs from both 1 s and 3 s by more than a fifth."),
    dict(id='pass_unit', n=19, option='a', kind=K_STANDS, changes_entry=False,
         text="pass_unit: (a). The gate counts cells (\"at most two cells go on\")."),
    dict(id='letter_3141_only', n=20, option='c', kind=K_NO_DRAFT, changes_entry=True,
         text="letter_3141_only: (c) (changes outcome (e)). A term has passed, so (d) is false; step 2 is not run, "
              "since its gate asks the fitted antennal lobe; and every end needs a letter. A pass at the family's "
              "antennal lobe only is beside: (d) stands, with the pass stated."),
    dict(id='family_beside', n=21, option='a', kind=K_STANDS, changes_entry=False,
         text="family_beside: (a), after the letter. The entry puts it beside. Its 10 cells and its cell without a "
              "term run once the 20 are classed and posted. No letter or gate waits on them."),
    dict(id='numpy_kernels', n=22, option='a', kind=K_NO_DRAFT, changes_entry=False,
         text="numpy_kernels: (a). Every E205 process on viki runs under NPY_DISABLE_CPU_FEATURES='X86_V4 "
              "AVX512_ICL'. Tolerance 0 stands, and identity (i) of record is that run: all 2,736 values equal. The "
              "parts refuse to run where numpy's features in use hold X86_V4 or an AVX512 group. The check is on the "
              "features, so a host joining later is held to it too. (b) loosens \"exactly\" for a host effect that "
              "can be removed. (c) ends the entry on one."),
    dict(id='stage_table', n=23, option='as checked, with two lines corrected', kind=K_ADDITION, changes_entry=True,
         text="stage_table: as checked, with two lines corrected (changes the entry's text). (a) the label is wrong "
              "and the number stands. (b) the numbers stand: 100 % and 80 % are E197's as ruled, the reference half "
              "redrawn alone, and the line gains that qualifier. (c) stands."),
)
# what the code does where a ruling's words leave a choice (recorded in the lock's implementation)
RULING_READINGS: Dict[str, str] = {
    'build_drive': ("the drive is the mean over every model glomerulus (54, as the LN layer reads it), 11.5 to 39.0 Hz "
                    "on megamat; the rulings' '17 to 59 Hz' are the same means over the 36 glomeruli with ORN input; "
                    "all positive either way, so 'not rectified' changes nothing (build_drive_means)"),
    'odor_halves': ("the fallback per way: a way's index is not asked where its sizing half's fit-half index is not "
                    "read, or its reading half's interval is not read (over 100 of its 1,000 resamples dropped); "
                    "each condition belongs to the way that uses that half's number"),
    'noise_seed': ("responders kept takes the same rule as the index (the median over the draws that give one, not "
                   "read under six); a kept is not read only where a draw's early rate is 0, which does not arise"),
    'size_solve_single': ('the bracket: sizes start x 2^k for k = 0 to 20 (at most 20 doublings); the bisection stops '
                          'once hi - lo <= 1e-3 hi'),
    'tau_frames': ('the grid 0.2 x 1.02^k up to 10 s (198 values, the last 9.89 s); "differs by more than a fifth": '
                   '|tau - T| > T / 5 for T = 1 s and 3 s'),
    'family_beside': ("the family's own cell runs with its 10 after the letter (ruling 21), though the rulings' In "
                      "brief and section 5 count three cells without a term in step 1; no class depends on it"),
    'flies_index': ("hal's check record is window_repeats.json beside the file in data/megamat_orn_pn_windows/ "
                    "(hal's E196_window_repeats.py, c48f6bf), not results/E196_input_pulse_windows/; the file's "
                    "extra columns recording and trial are not read; windows.json's entry_windows, rise_guard, "
                    "decay_tau_s and carry_share need data the file does not hold and are not asked of it"),
}


def rulings_record() -> Dict[str, dict]:
    """The lock's `rulings`: every open point's ruling by id (its text verbatim from the rulings note)."""
    return {r['id']: dict(r, note=RULINGS_NOTE, planner=RULINGS_PLANNER) for r in RULINGS}


def rests_on() -> Dict[str, Path]:
    """The files the lock and the identities rest on."""
    return {'window_tables': windows_path(),
            'window_repeats': repeats_path(),
            'window_repeats_check': hal_check_path(),
            'e196_window_repeats_script': H.HERE / 'experiments' / 'E196_window_repeats.py',
            'e196_windows': _shared('results', E196, 'windows.json'),
            'e196_planted_summary': _shared('results', E196, 'planted_summary.json'),
            'e196_lock': H.HERE / 'experiments' / 'E196_lock.json',
            'e180_step0': _shared('results', E180, 'step0.csv'),
            'e180_step0_boutons': _shared('results', E180, 'step0_boutons.csv'),
            'e180_step0_json': _shared('results', E180, 'step0.json'),
            'e180_step0_lock': H.HERE / 'experiments' / 'E180_step0_lock.json',
            'e178_step0': _shared('results', E178, 'step0.csv'),
            'e175_lock': H.HERE / 'experiments' / 'E175_lock.json',
            'e175_classes': _shared('results', E175, 'classes.json'),
            'e173_change_summary': _shared('results', E173, 'part_change_summary.csv'),
            'e173_lock': H.HERE / 'experiments' / 'E173_lock.json',
            'e179_classes': _shared('results', E179, 'classes.json'),
            'remy_frames_files': _shared('data', 'remy_per_roi', 'source', 'files.csv')}


CODE_FILES: Tuple[str, ...] = (SCRIPT, 'experiments/E180_step0.py', 'experiments/E178_additive_term_pulses.py',
                               'experiments/E175_flies_pulse_stages.py', 'experiments/E196_input_pulse_windows.py',
                               'experiments/E179_fall_form.py', 'experiments/E135_antennal_lobe_dendrites.py',
                               'experiments/E136_stage_population_fit.py', 'kcq/stage_readings.py',
                               'kcq/population_fit.py', 'experiments/E173_stage_windows.py',
                               'data_prep/remy_per_roi_data.py')
IDENTITY_II_NAME = 'identity_ii.json'
FLIES28_NAME = 'flies_shared28.json'
TAU_NAME = 'tau_frames.json'


def step1_written() -> List[str]:
    """Any step-1 output already in results/ (the final lock comes before them)."""
    return sorted(str(p) for pat in ('step1*',) for p in out_dir().glob(pat))


def _read_out(name: str) -> Optional[dict]:
    p = out_dir() / name
    return json.loads(p.read_text()) if p.exists() else None


def identities_words() -> dict:
    """The lock's identities, in full (ruling 8 for (ii), ruling 17 for (i), ruling 18 beside)."""
    return dict(
        i=("the port with no term returns E180's step-0 saved values exactly: its cells " + ', '.join(E180_CELLS) +
           " (step0.csv's PN dendrite errors and pn_inhadd, pn_inhsc, pn_spont_mean per window, half and wiring; "
           "step0_boutons.csv's rows with and without the kernel per wiring) and the fitted antennal lobe against "
           "E178's step0.csv 'base-fitted' rows (288 values), bit for bit, every row of record (ruling 17; 2,736 "
           "values); beside, the traces against E180's port_traces and each term at size 0 against no term, bit "
           "for bit; under numpy's X86_V3 kernels (ruling 22)"),
        ii=("on every glomerulus (ruling 8): hal's per-repeat windows (data/megamat_orn_pn_windows/"
            "window_repeats.csv, by E196's stage_windows unchanged, hal's check passed) have trial means equal to "
            "window_tables.csv within 1e-12 (every stage, glomerulus, odor and column the two hold), and E196's "
            "reader on the dendrite windows rebuilt from it (E196's fly_arrays) returns windows.json's responders "
            "kept (0.774; its interval, halves and the flies' rates) and form index (1.526; its interval, halves and "
            "dropped resamples) within 1e-12. A failure is (z), provided hal's own check of its file passed. "
            "windows.json's entry_windows, rise_guard, decay_tau_s and carry_share are not asked of the file (hal's "
            "not_from_file). Beside: E179's residual_sd of the rebuilt windows against E196's saved SDs (ruling 11)"),
        iii=("the boutons' time constant from Remy's frames by ruling 18 (tau_frames), in no class; read in step 0 "
             "from the flies alone, before the lock is final"))


def final_not_ready(rec: Mapping) -> List[str]:
    """Why a lock record cannot be final (empty: it can): identity (ii) in full must hold on hal's file with hal's
    check passed, the flies' index on the 28 and its interval read (the rulings' stop rules), identity (i) of record
    exact under the X86_V3 kernels, the boutons' tau read by its rule, every open point ruled, the files on hand."""
    why = []
    ii = rec.get('identity_ii') or {}
    if not ii.get('holds'):
        why.append('identity (ii) in full does not hold (or was not run)')
    if not (ii.get('hal_check') or {}).get('passed'):
        why.append("hal's check of its file has not passed")
    s28 = ((rec.get('definitions') or {}).get('flies') or {}).get('shared28') or {}
    if s28.get('index_status') != 'read' or s28.get('stop_for_ruling', True):
        why.append("the fit half's index on the 28 or its interval is not read")
    i = rec.get('identity_i') or {}
    k = i.get('numpy_kernels')
    if not i.get('exact') or not k or kernels_refused(k):
        why.append('identity (i) of record is not exact under the X86_V3 kernels')
    if not rec.get('tau_frames'):
        why.append("the boutons' tau is not read")
    if set(p['id'] for p in OPEN_POINTS) - set(rec.get('rulings') or {}):
        why.append('open points not ruled')
    if [k for k, v in (rec.get('rests_on') or {}).items() if not v.get('sha256')]:
        why.append('files not on hand')
    return why


def lock_record(log=print, identity_tag: str = '', status: str = 'draft') -> dict:
    """The lock: the entry's definitions as ruled (with the flies' targets on the 28, `flies_block`, the index where
    hal's file is on hand), the code's choices as ruled, the rulings (all 23, verbatim), OPEN_POINTS (each with its
    options), the quoted numbers' checks, the identities in full and the records of step 0 on hand (identity (i) of
    record, `identity_tag`; identity (ii) in full; the flies on the 28; the boutons' tau), the chances restated, the
    cells beside, megamat's build-drive means (ruling 2), the holds, the files it rests on (sha256) and the code's
    commits. No term is read under a draft."""
    P, M = _P(), _M178()
    from experiments import E135_antennal_lobe_dendrites as AL
    inputs = rests_on()
    missing = [k for k, p in inputs.items() if not Path(p).exists()]
    if missing:
        raise FileNotFoundError(f'the lock rests on files not on hand: {missing}')
    gl28 = AL.shared_glomeruli(check=False)
    i_rec = _read_out(f"{_tagged('identity_port', identity_tag)}.json") if identity_tag else None
    ii_rec = _read_out(IDENTITY_II_NAME)
    tau_rec = _read_out(TAU_NAME)
    # the index on the 28 from hal's file only once identity (ii) in full holds on it
    reps = read_repeats() if (ii_rec or {}).get('holds') and repeats_path().exists() else None
    block = flies_block(as_trial_means(flies_windows(glomeruli=gl28)),
                        repeats_windows(reps, glomeruli=gl28) if reps is not None else None, flies_draws(), gl28)
    stage, _ = M.step0_stage(log)
    outs = {n: out_dir() / n for n in ([f"{_tagged('identity_port', identity_tag)}.json"] if identity_tag else []) +
            [IDENTITY_II_NAME, FLIES28_NAME, TAU_NAME]}
    rec = dict(experiment=EXPERIMENT, part='lock', status=status, script=SCRIPT, entry=ENTRY, planner=PLANNER,
               spec_note=SPEC_NOTE, canonical_name=CANONICAL_NAME, panel=PANEL,
               rulings_note=RULINGS_NOTE, rulings_planner=RULINGS_PLANNER, rulings=rulings_record(),
               definitions=definitions(block), implementation=implementation(kernel_beside_tau()),
               al_cells={k: {kk: vv for kk, vv in v.items()} for k, v in al_cells().items()},
               cells=[cell_key(*c) for c in cells_of_record()], cells_beside=cells_beside_words(),
               chances_restated=dict(table=dict(CHANCES_RESTATED), why=dict(CHANCES_WHY),
                                     source=f'{RULINGS_NOTE}, section 4 (the planner\'s estimates)'),
               build_drive_means=build_drive_means(stage),
               identities=identities_words(),
               identity_i=(dict(tag=identity_tag, exact=i_rec.get('exact'), beside_exact=i_rec.get('beside_exact'),
                                summary=i_rec.get('summary'), numpy_kernels=i_rec.get('numpy_kernels'),
                                commits={k: i_rec.get(k) for k in ('queue_commit', 'queue_dirty')})
                           if i_rec else None),
               identity_ii=(dict(holds=ii_rec.get('holds'), letter=ii_rec.get('letter'),
                                 hal_check=ii_rec.get('hal_check'), trial_means=ii_rec.get('trial_means'),
                                 reader_holds=ii_rec.get('reader_holds'), residual_sd=ii_rec.get('residual_sd'),
                                 numpy_kernels=ii_rec.get('numpy_kernels'))
                            if ii_rec else None),
               tau_frames=(dict(stage=tau_rec.get('stage'), flies=[{k: f.get(k) for k in ('acq', 'tau', 'status',
                                                                                         'best_on_grid', 't_peak',
                                                                                         'n_pairs')}
                                                                  for f in tau_rec.get('flies', [])],
                                cells=tau_rec.get('cells'), differs_from_named=tau_rec.get('differs_from_named'))
                           if tau_rec else None),
               open_points=[dict(p) for p in OPEN_POINTS], quoted_checks=[dict(q) for q in QUOTED_CHECKS],
               holds=list(HOLDS), concentrations=dict(megamat='10^-3'),
               rests_on={k: P._file_entry(p) for k, p in inputs.items()},
               step0_outputs={k: P._file_entry(p) for k, p in outs.items() if p.exists()},
               code_files={f: P._file_entry(H.HERE / f) for f in CODE_FILES},
               commits=P._commits(), host=P._host(), time=P._now())
    if status == 'final':
        why = final_not_ready(rec)
        if why:
            raise PermissionError(f'the lock cannot be final: {why}')
    rec['sha256'] = P._lock_sha(rec)
    log(f"E205 {status} lock: {len(rec['cells'])} cells, {len(RULINGS)} rulings, the index on the 28 "
        f"{block['index_status']}, sha256 {rec['sha256']}")
    return rec


def lock_draft(log=print, identity_tag: str = '') -> dict:
    """The draft lock (`lock_record` with status 'draft'): no term is read under it."""
    return lock_record(log, identity_tag, 'draft')


def part_lock(log=print, identity_tag: str = '', final: bool = False) -> dict:
    """Writes the lock to experiments/E205_lock.json and results/E205_pn_stage_fall/lock_draft.json (lock.json with
    `final`, refused while `final_not_ready`), the same bytes; refuses once a step-1 output exists or once the
    committed lock is final, and under numpy's AVX-512 kernels. Then commit the copy."""
    require_kernels()
    P = _P()
    if LOCK_COPY.exists() and json.loads(LOCK_COPY.read_text()).get('status') == 'final':
        raise RuntimeError(f'{LOCK_COPY.name} is final: the lock is not rewritten')
    found = step1_written()
    if found:
        raise PermissionError(f'step-1 outputs exist ({found[:3]}): the lock comes first')
    rec = lock_record(log, identity_tag, 'final' if final else 'draft')
    txt = json.dumps(P._jsonable(rec), indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    name = LOCK_NAME if final else LOCK_DRAFT_NAME
    P._put(out_dir() / name, lambda q: q.write_text(txt))
    log(f'wrote {LOCK_COPY} and {out_dir() / name}; commit {LOCK_COPY.name}')
    return rec


def require_lock_final() -> dict:
    """The committed final lock (status 'final', committed with no change, its sha256 its contents', the same bytes
    as results/.../lock.json, with the planner's rulings on every open point): PermissionError before."""
    P, R = _P(), _R()
    if not LOCK_COPY.exists():
        raise PermissionError(f'{LOCK_COPY.name}: no lock yet')
    lock = json.loads(LOCK_COPY.read_text())
    if lock.get('status') != 'final':
        raise PermissionError(f"{LOCK_COPY.name} is a draft: step 1 waits on the planner's rulings and the final lock")
    if not R._committed(LOCK_COPY):
        raise PermissionError(f'{LOCK_COPY.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / LOCK_NAME
    if not shared.exists() or shared.read_bytes() != LOCK_COPY.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {LOCK_COPY.name}')
    if lock.get('sha256') != P._lock_sha(lock):
        raise ValueError(f'{LOCK_COPY.name}: its sha256 does not match its contents')
    ruled = set((lock.get('rulings') or {}))
    want = {p['id'] for p in OPEN_POINTS}
    if want - ruled:
        raise PermissionError(f'open points not ruled: {sorted(want - ruled)}')
    why = final_not_ready(lock)
    if why:
        raise PermissionError(f'{LOCK_COPY.name}: {why}')
    targets_from_lock(lock)
    return lock


# ---------------------------------------------------------------------------
# step 0: the identities

def e180_rows_of(stage, al: Mapping, wins: Mapping[str, pd.DataFrame], flies, Fm, lock134, bflies
                 ) -> Tuple[List[dict], List[dict]]:
    """E180's step-0 rows of a cell without a form from given windows (its `read_cell` on them): the PN dendrite rows
    (`pn_dendrite_rows`) and the bouton rows with and without the kernel on the eight wirings (`bouton_readings`)."""
    S0 = _S0()
    from experiments import E136_stage_population_fit as F
    c = S0.cells()[al['e180_cell']] if al.get('e180_cell') else dict(
        name=al['name'], form='', kind='', value=None, term=al['term'], gain=1.0, pn_kws=al['pn_kws'])
    rows = S0.pn_dendrite_rows(stage, c, wins, flies, Fm, lock134)
    brows = []
    for kernel in (False, True):
        pm = S0.pre_settled_mean(wins, kernel)
        for w in F.WIRINGS:
            r = S0.bouton_readings(wins, w, kernel, bflies)
            r.pop('_entries', None)
            brows.append(dict(cell=c['name'], start='', form=c['form'], kind=c['kind'], value=c['value'],
                              term=c['term'], gain=c['gain'], pre_settled_mean=pm, **r))
    return rows, brows


def compare_rows(mine: pd.DataFrame, theirs: pd.DataFrame, keys: Sequence[str], what: str,
                 tol: float = IDENTITY_TOL) -> pd.DataFrame:
    """Every value column the two tables share, row by row on `keys`: numbers within `tol` (0: bit for bit), others as
    strings; a row missing on either side is 'missing'."""
    def norm(x):
        x = x.copy()
        for k in keys:
            x[k] = x[k].astype(str).replace({'nan': '', 'None': ''})
        return x.set_index(list(keys))
    a, b = norm(mine), norm(theirs)
    cols = [c for c in b.columns if c in a.columns]
    out = []
    for k in sorted(set(a.index) | set(b.index), key=str):
        if k not in a.index or k not in b.index:
            out.append(dict(identity=what, key=str(k), column='*', mine=None, theirs=None, abs_diff=np.nan,
                            equal=False, status='missing'))
            continue
        ra, rb = a.loc[k], b.loc[k]
        if isinstance(ra, pd.DataFrame) or isinstance(rb, pd.DataFrame):
            raise ValueError(f'{what}: duplicate rows at {k}')
        for c in cols:
            x, y = ra[c], rb[c]
            try:
                fx, fy = float(x), float(y)
                num = not isinstance(x, (bool, np.bool_)) and not isinstance(y, (bool, np.bool_))
            except (TypeError, ValueError):
                num = False
            if num:
                both_nan = np.isnan(fx) and np.isnan(fy)
                d = 0.0 if both_nan else abs(fx - fy)
                eq = bool(both_nan or (d <= tol if tol > 0 else fx == fy))
                out.append(dict(identity=what, key=str(k), column=c, mine=fx, theirs=fy, abs_diff=d, equal=eq,
                                status='compared'))
            else:
                # empty, None and NaN alike (a cell without a form writes '' or None, the CSV reads NaN)
                sx, sy = (('' if str(v).lower() in ('', 'nan', 'none') else str(v).lower()) for v in (x, y))
                out.append(dict(identity=what, key=str(k), column=c, mine=sx, theirs=sy,
                                abs_diff=0.0 if sx == sy else np.inf, equal=sx == sy, status='compared'))
    return pd.DataFrame(out)


def summarize_identity(tab: pd.DataFrame) -> dict:
    out = {}
    for ident, g in tab.groupby('identity', sort=True):
        num = pd.to_numeric(g['abs_diff'], errors='coerce')
        out[ident] = dict(n=int(len(g)), n_missing=int((g['status'] != 'compared').sum()),
                          n_unequal=int((~g['equal'].astype(bool)).sum()),
                          max_abs_diff=float(num.max()) if num.notna().any() else None,
                          holds=bool(len(g) and (g['status'] == 'compared').all() and g['equal'].astype(bool).all()))
    return out


IDENTITY_I_OF_RECORD: Tuple[str, ...] = ('i_e180_dendrites', 'i_e180_boutons', 'i_e178_fitted')


def identity_port(log=print, tag: str = '') -> dict:
    """Identity (i), with no term read: the port (`term_traces` with no term) on E178's step-0 stage against E180's
    step-0 saved values (`E180_CELLS`: step0.csv and step0_boutons.csv, bit for bit) and, beside, against E180's own
    `port_traces` (bit for bit), each term at size 0 against no term (bit for bit), and the fitted antennal lobe
    against E178's step0.csv rows of 'base-fitted' (bit for bit). Writes identity_port.csv and identity_port.json
    (with `tag`, identity_port_<tag>.*), with numpy's kernels in use (`numpy_kernels`)."""
    P, S0, R, M = _P(), _S0(), _R(), _M178()
    from experiments import E136_stage_population_fit as F
    t0 = time.time()
    lock134 = R.require_lock()
    als = al_cells()
    by_cell = {v['e180_cell']: v for v in als.values() if v.get('e180_cell')}
    s0 = S0.cells()
    rows: List[pd.DataFrame] = []
    tr: List[dict] = []
    mine_d, mine_b = [], []
    with P.e136() as Fm:
        stage, srec = M.step0_stage(log)
        flies = {half: Fm.Flies(half, ('pn_dendrite',)) for half in S0.STEP0_HALVES}
        bflies = R.FlyCache()
        for name in E180_CELLS:
            al = by_cell.get(name) or dict(name=name, e180_cell=name, pn_kws=s0[name]['pn_kws'],
                                           term=s0[name]['term'])
            full, t = term_traces(stage, al, NO_TERM)
            theirs, _ = S0.port_traces(stage, s0[name])
            tr.append(dict(identity='i_traces_e180', key=name, column='pn_traces', mine=None, theirs=None,
                           abs_diff=float(np.abs(full - theirs).max()) if full.shape == theirs.shape else np.inf,
                           equal=bool(full.shape == theirs.shape and np.array_equal(full, theirs)),
                           status='compared'))
            del theirs
            for kind in TERMS:
                a, _ = term_traces(stage, al, Term(kind, tau=TAUS_S[0], sub=0.0, gain=0.0))
                tr.append(dict(identity='i_size0', key=f'{name}:{kind}', column='pn_traces', mine=None, theirs=None,
                               abs_diff=float(np.abs(a - full).max()), equal=bool(np.array_equal(a, full)),
                               status='compared'))
                del a
            wins = e180_windows(stage, al, full, t)
            del full
            d, b = e180_rows_of(stage, al, wins, flies, Fm, lock134, bflies)
            mine_d += d
            mine_b += b
            log(f'identity (i): {name} read ({time.time() - t0:.0f} s)')
        fal = als['fitted']
        full, t = term_traces(stage, fal, NO_TERM)
        fw = e180_windows(stage, fal, full, t)
        del full
        fd = S0.pn_dendrite_rows(stage, dict(name='base-fitted', form='', kind='', value=None, term=fal['term'],
                                             gain=None, pn_kws=fal['pn_kws']), fw, flies, Fm, lock134)
        log(f'identity (i): the fitted antennal lobe read ({time.time() - t0:.0f} s)')
    s0d = read_exact(_shared('results', E180, 'step0.csv'))
    s0b = read_exact(_shared('results', E180, 'step0_boutons.csv'))
    s0d = s0d[s0d['cell'].isin(E180_CELLS)]
    s0b = s0b[s0b['cell'].isin(E180_CELLS)]
    md = pd.DataFrame(mine_d)
    rows.append(compare_rows(md[['cell', 'window', 'half', 'wiring'] + list(E180_DENDRITE_COLUMNS)],
                             s0d[['cell', 'window', 'half', 'wiring'] + list(E180_DENDRITE_COLUMNS)],
                             ['cell', 'window', 'half', 'wiring'], 'i_e180_dendrites'))
    mb = pd.DataFrame(mine_b)
    bcols = [c for c in s0b.columns if c not in ('start',)]
    rows.append(compare_rows(mb[[c for c in bcols if c in mb.columns]], s0b[bcols], ['cell', 'kernel', 'wiring'],
                             'i_e180_boutons'))
    e178 = read_exact(_shared('results', E178, 'step0.csv'))
    e178 = e178[e178['point'] == 'base-fitted'].rename(columns={'point': 'cell'})
    fdd = pd.DataFrame(fd)[['cell', 'window', 'half', 'wiring', 'pn_dendrite', 'pn_inhadd', 'pn_inhsc',
                            'pn_spont_mean']]
    rows.append(compare_rows(fdd, e178[list(fdd.columns)], ['cell', 'window', 'half', 'wiring'], 'i_e178_fitted'))
    rows.append(pd.DataFrame(tr))
    tab = pd.concat(rows, ignore_index=True)
    summ = summarize_identity(tab)
    # ruling 17: every row of identity (i) is of record, the fitted cell's 288 values against E178's among them; the
    # traces and the sizes 0 beside
    of_record = IDENTITY_I_OF_RECORD
    n_values = int(sum(summ.get(k, {}).get('n', 0) for k in of_record))
    rec = dict(part='identity_port', script=SCRIPT, exact=bool(all(summ.get(k, {}).get('holds') for k in of_record)),
               of_record=list(of_record), n_values_of_record=n_values,
               beside_exact=bool(all(v['holds'] for k, v in summ.items() if k not in of_record)), summary=summ,
               build_drive_means=build_drive_means(stage),
               cells=list(E180_CELLS), stage_identity=srec.get('identity'), numpy_kernels=numpy_kernels(), tag=tag,
               e180_step0=P._file_entry(_shared('results', E180, 'step0.csv')),
               e180_step0_boutons=P._file_entry(_shared('results', E180, 'step0_boutons.csv')),
               e178_step0=P._file_entry(_shared('results', E178, 'step0.csv')),
               host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1), **P._commits())
    tab.to_csv(out_dir() / f"{_tagged('identity_port', tag)}.csv", index=False)
    P._write_json(out_dir() / f"{_tagged('identity_port', tag)}.json", rec)
    log(f"identity (i): exact {rec['exact']}, beside {rec['beside_exact']}: {json.dumps(P._jsonable(summ))}")
    return rec


def identity_reader(log=print, tag: str = '') -> dict:
    """Identity (ii): E196's reader on the flies' window tables (`flies_windows`, trial means) against E196's
    windows.json (stage pn_dendrite): responders kept, its halves, its interval over E196's resamples and the flies'
    rates, within READER_TOL; the index where E179's folds can read the saved windows (they cannot: trial means only,
    OPEN_POINTS 'flies_index'), with its saved values and the quoted numbers recorded; beside (OPEN_POINTS 'glomeruli',
    option b), the kept on E135's 28 shared glomeruli. Writes identity_reader.json (identity_reader_<tag>.json)."""
    P = _P()
    t0 = time.time()
    saved = json.loads(_shared('results', E196, 'windows.json').read_text())['stages']['pn_dendrite']
    fw = flies_windows()
    flies = sorted(fw)
    wt = read_exact(windows_path())
    n_orn = int(wt[wt['stage'] == 'orn']['fly'].nunique())
    draws = boot_draws_dendrites(n_orn, len(flies))
    rd = dendrite_reader(as_trial_means(fw), flies, draws, index=False)
    sk = saved['kept']
    checks = dict(
        flies=dict(mine=flies, saved=list(saved['flies']), equal=flies == list(saved['flies'])),
        halves=dict(mine=rd['halves'], saved=saved['halves'], equal=rd['halves'] == saved['halves']))
    pairs = [('kept', rd['kept'], sk['late_over_early']), ('kept_lo', rd['kept_record'].get('lo'), sk['lo']),
             ('kept_hi', rd['kept_record'].get('hi'), sk['hi']),
             ('kept_fit', rd['kept_halves']['fit'], saved['kept_halves']['fit']),
             ('kept_held', rd['kept_halves']['held'], saved['kept_halves']['held'])]
    for i, (a, b) in enumerate(zip(rd['kept_record'].get('rates_early', []), sk['rates_early'])):
        pairs.append((f'rate_early_{flies[i]}', a, b))
    for i, (a, b) in enumerate(zip(rd['kept_record'].get('rates_late', []), sk['rates_late'])):
        pairs.append((f'rate_late_{flies[i]}', a, b))
    vals = {}
    for k, a, b in pairs:
        d = abs(float(a) - float(b))
        vals[k] = dict(mine=float(a), saved=float(b), abs_diff=d, within=bool(d <= READER_TOL))
    quoted = {k: dict(quoted=v, saved=s, within=bool(abs(v - s) <= QUOTED_TOL)) for k, v, s in (
        ('kept', QUOTED['kept'], sk['late_over_early']), ('kept_fit', QUOTED['kept_fit'], saved['kept_halves']['fit']),
        ('kept_held', QUOTED['kept_held'], saved['kept_halves']['held']), ('kept_lo', QUOTED['kept_lo'], sk['lo']),
        ('kept_hi', QUOTED['kept_hi'], sk['hi']), ('index', QUOTED['index'], saved['form']['index']),
        ('index_fit', QUOTED['index_fit'], saved['form']['halves']['fit']),
        ('index_held', QUOTED['index_held'], saved['form']['halves']['held']),
        ('index_lo', QUOTED['index_lo'], saved['form']['lo']), ('index_hi', QUOTED['index_hi'], saved['form']['hi']))}
    consts = dict(FLIES_KEPT=(FLIES_KEPT, sk['late_over_early']), FLIES_INDEX=(FLIES_INDEX, saved['form']['index']),
                  KEPT_INTERVAL=(list(KEPT_INTERVAL), [sk['lo'], sk['hi']]),
                  INDEX_INTERVAL=(list(INDEX_INTERVAL), [saved['form']['lo'], saved['form']['hi']]),
                  HALVES_KEPT=(HALVES_KEPT, saved['kept_halves']), HALVES_INDEX=(HALVES_INDEX, saved['form']['halves']))
    consts_ok = {k: bool(json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)) for k, (a, b) in
                 consts.items()}
    n_rep = max(int(np.nanmax(x['n_read'])) for x in fw.values())
    index = dict(status='not read', why=("E179's form index (E196's form_reading) reads folds of the repeats: each "
                                         "repeat's early response as the strength, the others' means as the reads. "
                                         "window_tables.csv holds each pair's trial means over its read repeats "
                                         f"({n_rep} at most), not the repeats; E196 read them from Tom's traces "
                                         "(its stage_windows, Tom/2p_data/analysis_intermediates/<fly>/<recording>/"
                                         "best_plane_traces.parquet) and saved no per-repeat window values"),
                 saved=dict(index=saved['form']['index'], halves=saved['form']['halves'], lo=saved['form']['lo'],
                            hi=saved['form']['hi']))
    from experiments import E135_antennal_lobe_dendrites as AL
    gl28 = AL.shared_glomeruli(check=False)
    fw28 = flies_windows(glomeruli=gl28)
    r28 = dendrite_reader(as_trial_means(fw28), sorted(fw28), draws, index=False)
    beside28 = dict(kept=r28['kept'], kept_halves=r28['kept_halves'], kept_lo=r28['kept_record'].get('lo'),
                    kept_hi=r28['kept_record'].get('hi'), glomeruli=list(gl28),
                    pairs_read=int(sum(int((x['n_read'] > 0).sum()) for x in fw28.values())),
                    pairs_read_all=int(sum(int((x['n_read'] > 0).sum()) for x in fw.values())),
                    note="OPEN_POINTS 'glomeruli' option b: the flies on the model's 28 shared glomeruli (VA4 out); "
                         'not an identity of record')
    kept_ok = bool(checks['flies']['equal'] and checks['halves']['equal'] and all(v['within'] for v in vals.values()))
    rec = dict(part='identity_reader', script=SCRIPT, kept_exact=kept_ok, index=index, values=vals, checks=checks,
               quoted=quoted, constants=consts_ok, beside_shared28=beside28,
               verdict=('the kept returns E196\'s exactly; the index cannot be read from the saved windows '
                        '(OPEN_POINTS flies_index)' if kept_ok else "the kept does not return E196's"),
               numpy_kernels=numpy_kernels(), tag=tag, windows=P._file_entry(windows_path()),
               e196_windows=P._file_entry(_shared('results', E196, 'windows.json')),
               host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1), **P._commits())
    P._write_json(out_dir() / f"{_tagged('identity_reader', tag)}.json", rec)
    log(f"identity (ii): kept {rd['kept']:.10f} (E196 {sk['late_over_early']:.10f}), halves {rd['kept_halves']}, "
        f"exact {kept_ok}; index {index['status']}; on the 28 shared: kept {beside28['kept']:.4f}")
    return rec


def part_identity(log=print, tag: str = '') -> dict:
    """Step 0's identity (i), and E196's kept on the window tables' trial means beside (no term read, no size solved);
    provenance_identity.json (with `tag`, the outputs' names carry it). Refused under numpy's AVX-512 kernels."""
    require_kernels()
    P = _P()
    ii = identity_reader(log, tag)
    i = identity_port(log, tag)
    from experiments import E134_population_baseline as B
    P._write_json(out_dir() / f"{_tagged('provenance_identity', tag)}.json", dict(
        part='identity', script=SCRIPT, model=H.model_provenance(orn_deltas=B.panel_input('megamat')),
        numpy_kernels=numpy_kernels(), tag=tag, host=P._host(), time=P._now(), **P._commits()))
    return dict(port=i, reader=ii)


READER_KEPT_KEYS: Tuple[str, ...] = ('late_over_early', 'lo', 'hi', 'rate_early', 'rate_late', 'fly_min', 'fly_max',
                                     'rates_early', 'rates_late')
READER_FORM_KEYS: Tuple[str, ...] = ('index', 'lo', 'hi', 'n_draws', 'n_dropped', 'halves', 'falls')


def compare_values(mine, saved, tol: float = READER_TOL, path: str = '') -> List[dict]:
    """Numbers (and lists and dicts of them) within `tol`, NaN or None equal to NaN or None; others equal. One row per
    leaf: path, mine, saved, abs_diff, equal."""
    if isinstance(saved, dict):
        rows = []
        for k in sorted(set(saved) | set(mine if isinstance(mine, dict) else {})):
            rows += compare_values((mine or {}).get(k) if isinstance(mine, dict) else None, saved.get(k), tol,
                                   f'{path}.{k}' if path else str(k))
        return rows
    if isinstance(saved, (list, tuple)):
        m = list(mine) if isinstance(mine, (list, tuple)) else []
        if len(m) != len(saved):
            return [dict(path=path, mine=str(m)[:80], saved=str(saved)[:80], abs_diff=np.inf, equal=False)]
        rows = []
        for i, (a, b) in enumerate(zip(m, saved)):
            rows += compare_values(a, b, tol, f'{path}[{i}]')
        return rows
    na = mine is None or (isinstance(mine, float) and np.isnan(mine))
    nb = saved is None or (isinstance(saved, float) and np.isnan(saved))
    if na or nb:
        return [dict(path=path, mine=mine, saved=saved, abs_diff=0.0 if na and nb else np.inf, equal=bool(na and nb))]
    if isinstance(saved, (bool, str)) or isinstance(mine, (bool, str)):
        return [dict(path=path, mine=mine, saved=saved, abs_diff=0.0 if mine == saved else np.inf,
                     equal=bool(mine == saved))]
    d = abs(float(mine) - float(saved))
    return [dict(path=path, mine=float(mine), saved=float(saved), abs_diff=d, equal=bool(d <= tol))]


def reader_against_saved(rd: Mapping, saved: Mapping, tol: float = READER_TOL) -> dict:
    """E196's reader on the rebuilt windows (`dendrite_reader` with the index) against windows.json's stage record:
    the flies and halves equal; responders kept (READER_KEPT_KEYS), its halves, the form index (READER_FORM_KEYS) and
    its halves within `tol`. windows.json's NOT_FROM_FILE fields are not asked."""
    mine = dict(kept={k: rd['kept_record'].get(k) for k in READER_KEPT_KEYS},
                kept_halves=rd['kept_halves'], form={k: rd['form'].get(k) for k in READER_FORM_KEYS},
                index_halves=rd['index_halves'])
    theirs = dict(kept={k: saved['kept'].get(k) for k in READER_KEPT_KEYS}, kept_halves=saved['kept_halves'],
                  form={k: saved['form'].get(k) for k in READER_FORM_KEYS}, index_halves=saved['index_halves'])
    rows = compare_values(mine, theirs, tol)
    flies_eq = list(rd['flies']) == list(saved['flies'])
    halves_eq = {h: list(v) for h, v in rd['halves'].items()} == {h: list(v) for h, v in saved['halves'].items()}
    bad = [r for r in rows if not r['equal']]
    return dict(holds=bool(flies_eq and halves_eq and not bad), flies_equal=flies_eq, halves_equal=halves_eq,
                n_values=len(rows), n_unequal=len(bad), unequal=bad[:20],
                max_abs_diff=float(max([r['abs_diff'] for r in rows], default=0.0)), tol=tol,
                not_asked=list(NOT_FROM_FILE),
                values=dict(kept=rd['kept'], kept_lo=rd['kept_record'].get('lo'), kept_hi=rd['kept_record'].get('hi'),
                            kept_halves=rd['kept_halves'], index=rd['index'], index_lo=rd['index_lo'],
                            index_hi=rd['index_hi'], index_halves=rd['index_halves'],
                            n_dropped=rd['form'].get('n_dropped')))


def identity_ii_compare(long: pd.DataFrame, tables: pd.DataFrame, saved_stage: Mapping, draws: np.ndarray,
                        sd_saved: Optional[Mapping[str, float]], glomeruli28: Sequence[str], hal: Mapping) -> dict:
    """Identity (ii) in full (ruling 8) on hal's rows, pure: (1) their trial means against the window tables, every
    stage and glomerulus (`compare_trial_means`); (2) E196's reader on the dendrite windows rebuilt from them, every
    glomerulus, against windows.json (`reader_against_saved`). A failure is (z) where hal's own check passed; no
    letter (stop and ask) where it did not. Beside: E179's residual_sd of the rebuilt windows against E196's saved
    SDs (ruling 11), and the flies' targets and intervals on the 28 (`flies_block`, the index from these rows), with
    the rulings' kept numbers checked (`ruled_check`)."""
    E179 = _E179()
    tm = compare_trial_means(repeats_trial_means(long), tables)
    wins = repeats_windows(long, 'pn_dendrite')
    flies = sorted(wins)
    rd = dendrite_reader(wins, flies, draws, index=True)
    rdr = reader_against_saved(rd, saved_stage)
    holds = bool(tm['holds'] and rdr['holds'])
    hal_ok = bool(hal.get('passed'))
    letter = None if holds else ('z' if hal_ok else None)
    sd_mine = {w: E179.residual_sd([wins[f][w] for f in flies]) for w in ('early', 'late')}
    sd = dict(mine=sd_mine, saved=dict(sd_saved) if sd_saved else None,
              abs_diff={w: abs(sd_mine[w] - float(sd_saved[w])) for w in sd_mine} if sd_saved else None,
              note="ruling 11, beside: E179's residual_sd of the rebuilt dendrite windows (every glomerulus) against "
                   "E196's planted_summary.json SDs, which stay of record")
    sd['equal'] = bool(sd_saved and all(v <= READER_TOL for v in sd['abs_diff'].values()))
    gl = list(map(str, glomeruli28))
    block = flies_block(_trial_means_of(tables, gl), repeats_windows(long, 'pn_dendrite', gl), draws, gl) \
        if holds else None
    return dict(holds=holds, letter=letter,
                verdict=('holds: the file returns the window tables and E196\'s reader returns windows.json' if holds
                         else ("fails: (z)" if hal_ok else "fails, but hal's check did not pass: no letter; ask")),
                trial_means=tm, reader=rdr, reader_holds=rdr['holds'], hal_check=dict(hal), residual_sd=sd,
                flies=flies, shared28=block, ruled=ruled_check(block) if block else None,
                stop_for_ruling=bool(block and block['stop_for_ruling']))


def _trial_means_of(tables: pd.DataFrame, glomeruli: Sequence[str]) -> Dict[str, dict]:
    """The window tables' dendrite trial means on `glomeruli` as E196's reader takes them (`as_trial_means`)."""
    return as_trial_means(flies_windows(glomeruli=glomeruli, table=tables))


def part_identity_ii(log=print) -> dict:
    """Identity (ii) in full on hal's file (`identity_ii_compare`), under the X86_V3 kernels: identity_ii.json, and
    the flies' targets and intervals on the 28 with the index (flies_shared28.json, rewritten with the index when it
    holds). No term is read."""
    require_kernels()
    P = _P()
    from experiments import E135_antennal_lobe_dendrites as AL
    t0 = time.time()
    hal = hal_check()
    long = read_repeats()
    tables = read_exact(windows_path())
    saved = e196_windows_json()['stages']['pn_dendrite']
    rec = identity_ii_compare(long, tables, saved, flies_draws(tables), residual_sds(),
                              AL.shared_glomeruli(check=False), hal)
    rec.update(part='identity_ii', script=SCRIPT, numpy_kernels=numpy_kernels(),
               files=dict(window_repeats=P._file_entry(repeats_path()), window_repeats_check=P._file_entry(
                   hal_check_path()), window_tables=P._file_entry(windows_path()),
                   e196_windows=P._file_entry(e196_dir() / 'windows.json'),
                   e196_planted_summary=P._file_entry(e196_dir() / 'planted_summary.json')),
               host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1), **P._commits())
    P._write_json(out_dir() / IDENTITY_II_NAME, rec)
    if rec['holds']:
        P._write_json(out_dir() / FLIES28_NAME, dict(
            part='flies28', script=SCRIPT, block=rec['shared28'], ruled=rec['ruled'], index_from=IDENTITY_II_NAME,
            numpy_kernels=numpy_kernels(), host=P._host(), time=P._now(), **P._commits()))
    a = (rec['shared28'] or {}).get('all') or {}
    log(f"identity (ii) in full: {rec['verdict']}; trial means {rec['trial_means']['holds']} "
        f"({rec['trial_means']['n_rows']} rows), reader {rec['reader_holds']} (max diff "
        f"{rec['reader']['max_abs_diff']:.3g}); on the 28: index fit {a.get('index_fit')}, interval "
        f"{a.get('index_lo')} to {a.get('index_hi')}; stop for a ruling {rec['stop_for_ruling']}")
    return rec


def part_flies28(log=print) -> dict:
    """The flies' responders kept on the 28 glomeruli, all odors and by odor half, from the window tables (rulings 9
    and 13), checked against the rulings' numbers (`ruled_check`; reported, no target changed); with the index from
    hal's file once identity (ii) in full holds (identity_ii.json). flies_shared28.json."""
    require_kernels()
    P = _P()
    from experiments import E135_antennal_lobe_dendrites as AL
    gl28 = AL.shared_glomeruli(check=False)
    ii = _read_out(IDENTITY_II_NAME)
    reps = None
    if (ii or {}).get('holds'):
        reps = repeats_windows(read_repeats(), glomeruli=gl28)
    fw28 = flies_windows(glomeruli=gl28)
    block = flies_block(as_trial_means(fw28), reps, flies_draws(), gl28)
    block['pairs_read'] = int(sum(int((x['n_read'] > 0).sum()) for x in fw28.values()))
    chk = ruled_check(block)
    rec = dict(part='flies28', script=SCRIPT, block=block, ruled=chk,
               index_from=IDENTITY_II_NAME if reps is not None else None, numpy_kernels=numpy_kernels(),
               windows=P._file_entry(windows_path()), host=P._host(), time=P._now(), **P._commits())
    P._write_json(out_dir() / FLIES28_NAME, rec)
    a, hv = block['all'], block['halves']
    log(f"flies on the 28: kept {a['kept']:.4f}, fit {a['kept_fit']!r}, held {a['kept_held']:.4f}, interval "
        f"{a['kept_lo']!r} to {a['kept_hi']!r}; A fit {hv['A']['kept_fit']:.4f} ({hv['A']['kept_lo']:.4f} to "
        f"{hv['A']['kept_hi']:.4f}), B fit {hv['B']['kept_fit']:.4f} ({hv['B']['kept_lo']:.4f} to "
        f"{hv['B']['kept_hi']:.4f}); the rulings' numbers {'all returned' if chk['all_ok'] else 'NOT all returned'}")
    return rec


# ---------------------------------------------------------------------------
# step 1 (refused until the lock is final)

def read_cell(stage, al: Mapping, term: Term, flies, Fm, lock134, bflies) -> dict:
    """One cell's PN stage readings beside the dendrite read: E180's PN dendrite rows (the error over 0 to 3 s, the
    held-out half, the mean over the eight wirings; part 4) and its bouton rows (no kernel; part 3), per wiring."""
    from experiments import E136_stage_population_fit as F
    S0 = _S0()
    full, t = term_traces(stage, al, term)
    wins = e180_windows(stage, al, full, t)
    del full
    c = dict(name=cell_key(al['name'], term.kind, term.tau), form=term.kind, kind=term.kind, value=None,
             term=al['term'], gain=None, pn_kws=al['pn_kws'])
    drows = S0.pn_dendrite_rows(stage, c, wins, flies, Fm, lock134)
    err = S0.pn_errors_of(pd.DataFrame(drows), F.WIRINGS, half='held', window='to3')
    boutons = {}
    for w in F.WIRINGS:
        r = S0.bouton_readings(wins, w, False, bflies)
        boutons[w] = dict(ratio=r.get('ratio'), index=r.get('index'), status=r.get('status'))
    return dict(dendrite_error=err.get(c['name'], np.nan), boutons=boutons, dendrite_rows=drows)


def classify_cell(read: Callable[..., dict], term: Term, targets: Targets, own_cell: Mapping, term_cell: Callable,
                  halves: Mapping[str, Sequence[str]], oh: Mapping[str, Sequence[str]]) -> dict:
    """One cell of step 1 (or beside), pure given its readers: the sizes solved on the fit half to the lock's targets
    on the 28 (`solve_sizes`); the held-out half read at them (part 1); the odor halves both ways by
    `odor_way_plan` (part 2: sized on each half to its own fit-half values, the fallback where the index is not
    asked); the PN stage read as boutons and the dendrites' error at the sizes (`term_cell(term)`, parts 3 and 4,
    against `own_cell`, the antennal lobe without the term); `passes`.

    Args:
        read: `DendriteRead` of the cell's antennal lobe (read(term, flies, odors, index)).
        term: the term at its time constant, sizes 0.
        targets: `targets_from_lock`.
        own_cell, term_cell: `read_cell`'s record of the antennal lobe without the term, and a callable giving it for
            a sized term.
        halves: the dendrite flies' halves (E196's stage_halves); oh: the odor halves (`odor_halves`).
    """
    def fit(odors=None):
        return lambda tm, index=False: read(tm, halves['fit'], odors, index)

    sizes = solve_sizes(fit(), term, targets.kept_fit, targets.index_fit)
    tm = sized(term, sizes)
    held = read(tm, halves['held'], None, True) if is_sized(tm) else dict(kept=np.nan, index=np.nan)
    plan = odor_way_plan(targets)
    ways = {}
    for k, p in plan.items():
        x, y = p['size_on'], p['read_on']
        # ruling 13's fallback: a pair on a way whose index is not asked keeps its all-odor gain (NaN: not sized)
        fixed = (float(sizes['gain']) if _finite(sizes.get('gain')) else np.nan) \
            if (term.kind in PAIRS and not p['index_asked']) else None
        sz = solve_sizes(fit(oh[x]), term, p['kept_target'], p['index_target'], fixed_gain=fixed)
        tx = sized(term, sz)
        r = read(tx, halves['held'], oh[y], p['index_asked']) if is_sized(tx) else dict(kept=np.nan, index=np.nan)
        ways[k] = dict(sizes=sz, read=r, kept=r.get('kept', np.nan), index=r.get('index', np.nan))
    pc = term_cell(tm) if is_sized(tm) else dict(dendrite_error=np.nan, boutons={})
    pr = passes(part_held(held.get('kept', np.nan), held.get('index', np.nan), targets.kept_interval,
                          targets.index_interval),
                part_odors({k: dict(kept=v['kept'], index=v['index']) for k, v in ways.items()}, plan),
                part_boutons(own_cell['boutons'], pc.get('boutons') or {}),
                part_dendrites(pc.get('dendrite_error'), own_cell['dendrite_error']))
    return dict(term=dict(kind=term.kind, tau=term.tau), sizes=sizes, sized=dict(sub=tm.sub, gain=tm.gain),
                held=held, odors=ways, plan=plan, passes=pr, dendrite_error=pc.get('dendrite_error'),
                boutons=pc.get('boutons'))


class Step1Context:
    """What every cell of step 1 reads under the final lock: the lock's targets, the stage, the flies' windows, the
    28 glomeruli, the SDs, the halves of the flies and of the odors, E136's flies for E180's readings."""

    def __init__(self, lock: Mapping, log=print, kernel_tau: Optional[float] = None):
        from experiments import E135_antennal_lobe_dendrites as AL
        P, S0, R, M = _P(), _S0(), _R(), _M178()
        self.lock, self.log = lock, log
        self.targets = targets_from_lock(lock)
        self.lock134 = R.require_lock()
        self.als = al_cells()
        self.fw = flies_windows()
        self.keep = AL.shared_glomeruli(check=False)
        self.sd = residual_sds()
        self.halves = _E196().stage_halves(sorted(self.fw))
        self.oh = odor_halves()
        self.kernel_tau = kernel_tau
        self._ctx = P.e136()
        self.Fm = self._ctx.__enter__()
        self.stage, _ = M.step0_stage(log)
        self.flies = {half: self.Fm.Flies(half, ('pn_dendrite',)) for half in S0.STEP0_HALVES}
        self.bflies = R.FlyCache()
        self._dr: Dict[str, DendriteRead] = {}
        self._own: Dict[str, dict] = {}

    def close(self):
        self._ctx.__exit__(None, None, None)

    def dr(self, al_name: str) -> DendriteRead:
        if al_name not in self._dr:
            self._dr[al_name] = DendriteRead(self.stage, self.als[al_name], self.fw, self.keep, self.sd,
                                             kernel_tau=self.kernel_tau)
        return self._dr[al_name]

    def cell(self, al_name: str, term: Term) -> dict:
        return read_cell(self.stage, self.als[al_name], term, self.flies, self.Fm, self.lock134, self.bflies)

    def own(self, al_name: str) -> dict:
        """The antennal lobe without a term: E180's readings (parts 3 and 4's own values) and the held-out half read
        as the dendrites were."""
        if al_name not in self._own:
            c = self.cell(al_name, NO_TERM)
            self._own[al_name] = dict(dendrite_error=c['dendrite_error'], boutons=c['boutons'],
                                      held=self.dr(al_name)(NO_TERM, self.halves['held'], None, True),
                                      fit=self.dr(al_name)(NO_TERM, self.halves['fit'], None, True))
        return self._own[al_name]

    def classify(self, al_name: str, kind: str, tau: float) -> dict:
        own = self.own(al_name)
        return classify_cell(self.dr(al_name), Term(kind, float(tau)), self.targets, own,
                             lambda tm: self.cell(al_name, tm), self.halves, self.oh)


def cells_dir() -> Path:
    d = out_dir() / 'step1_cells'
    d.mkdir(parents=True, exist_ok=True)
    return d


def parse_cell(key: str) -> Tuple[str, str, Optional[float]]:
    """A cell's key ('<al>' or '<al>_<term>_tau<tau>', `cell_key`) as (al, term, tau)."""
    if key in ALS:
        return key, '', None
    for a in ALS:
        for k in sorted(TERMS, key=len, reverse=True):
            pre = f'{a}_{k}_tau'
            if key.startswith(pre):
                return a, k, float(key[len(pre):].replace('p', '.'))
    raise ValueError(f'{key}: not a cell')


def step1_cell_keys() -> List[str]:
    """Step 1's cells: the two antennal lobes of record without a term, then the 20 of record."""
    return list(AL_OF_RECORD) + [cell_key(*c) for c in cells_of_record()]


def part_step1(log=print, cell: Optional[str] = None) -> dict:
    """Step 1 under the final lock (refused before it, and under numpy's AVX-512 kernels): with `cell` that one cell
    (one process a cell: an antennal lobe without a term, or one of the 20), written to step1_cells/<cell>.json;
    without, every cell of `step1_cell_keys` in turn, then `part_step1_letter`."""
    require_kernels()
    lock = require_lock_final()
    P = _P()
    keys = [cell] if cell else step1_cell_keys()
    for k in keys:
        a, kind, _ = parse_cell(k)
        if a not in AL_OF_RECORD:
            raise ValueError(f"{k}: not a cell of step 1 (the family's cells are beside, after the letter)")
    ctx = Step1Context(lock, log)
    out = {}
    try:
        for k in keys:
            t0 = time.time()
            a, kind, tau = parse_cell(k)
            r = dict(own=ctx.own(a)) if not kind else ctx.classify(a, kind, tau)
            rec = dict(part='step1_cell', cell=k, al=a, lock_sha256=lock['sha256'], result=r,
                       numpy_kernels=numpy_kernels(), host=P._host(), time=P._now(),
                       seconds=round(time.time() - t0, 1), **P._commits())
            P._write_json(cells_dir() / f'{k}.json', rec)
            out[k] = rec
            log(f"step1 {k}: " + ('own read' if not kind else
                                  f"sizes {r['sized']}; passes {r['passes']['passes']} ({r['passes']['failed']})"))
    finally:
        ctx.close()
    if not cell:
        out['letter'] = part_step1_letter(log)
    return out


def part_step1_letter(log=print) -> dict:
    """Step 1's letter from the cells' records (refused before the final lock and until every cell is written):
    `step1_letter` (ruling 20) and `step2_gate` on E204's letter; step1.json, step1_cells.csv."""
    require_kernels()
    lock = require_lock_final()
    P = _P()
    recs = {}
    for k in step1_cell_keys():
        p = cells_dir() / f'{k}.json'
        if not p.exists():
            raise FileNotFoundError(f'{k}: no record yet')
        r = json.loads(p.read_text())
        if r.get('lock_sha256') != lock['sha256']:
            raise ValueError(f'{k}: written under another lock')
        recs[k] = r['result']
    passing = {k: bool(v['passes']['passes']) for k, v in recs.items() if 'passes' in v}
    errs = {k: v['dendrite_error'] for k, v in recs.items() if 'passes' in v}
    letter = step1_letter(True, passing)
    e204 = e204_gate()
    gate = step2_gate(letter.get('passing', []), e204, errs) if letter['letter'] is None else None
    rec = dict(part='step1', script=SCRIPT, lock_sha256=lock['sha256'], letter=letter, gate=gate, e204=e204,
               passing=passing,
               numpy_kernels=numpy_kernels(), host=P._host(), time=P._now(), **P._commits())
    P._write_json(out_dir() / 'step1.json', rec)
    rows = [dict(cell=k, passes=v['passes']['passes'], failed=','.join(v['passes']['failed']),
                 sub=v['sized']['sub'], gain=v['sized']['gain'], dendrite_error=v['dendrite_error'])
            for k, v in recs.items() if 'passes' in v]
    pd.DataFrame(rows).to_csv(out_dir() / 'step1_cells.csv', index=False)
    log(f"step1: letter {letter['letter']} ({letter.get('text')}); passing {letter.get('passing')}")
    return rec


BESIDE_GROUPS: Tuple[str, ...] = ('family', 'frames_tau', 'kernel')
BESIDE_SEP = '.'                 # a cell beside's name: '<group>.<cell key>' (the kernel's keys are step 1's too)
BESIDE_CELL_FIELDS: Tuple[str, ...] = ('host', 'time', 'seconds', 'queue_commit', 'queue_dirty', 'pyolfsysm_commit',
                                       'pyolfsysm_dirty', 'al_analysis_commit', 'al_analysis_dirty', 'hong2p_commit',
                                       'hong2p_dirty')


def beside_cells_dir() -> Path:
    d = out_dir() / 'beside_cells'
    d.mkdir(parents=True, exist_ok=True)
    return d


def beside_cell_id(group: str, key: str) -> str:
    """A cell beside's name, '<group>.<cell key>' (`cell_key`): the kernel's cells share their keys with step 1's
    and the family's, so the group is part of the name."""
    if group not in BESIDE_GROUPS:
        raise ValueError(f'{group}: not a group beside {BESIDE_GROUPS}')
    return f'{group}{BESIDE_SEP}{key}'


def parse_beside_cell(cid: str) -> Tuple[str, str]:
    """A cell beside's name (`beside_cell_id`) as (group, cell key)."""
    group, sep, key = str(cid).partition(BESIDE_SEP)
    if not sep or not key or group not in BESIDE_GROUPS:
        raise ValueError(f'{cid}: not a cell beside (<group>.<cell key>, the group one of {BESIDE_GROUPS})')
    return group, key


def beside_plan(lock: Mapping) -> dict:
    """What the cells beside read (`cells_beside`), after step 1's letter (step1.json under the final lock;
    PermissionError before): 'cells' (by group), 'passing' (step 1's passing cells) and 'todo', every cell in the order
    one process reads it, each (cell id, group, cell key, al, kind, tau): the family's own cell and its 10, the five
    terms at the frames' tau (unrounded, as tau_frames.json holds it, not as its cell's key writes it), then the
    kernel's (the cells without a term, then each passing cell)."""
    s1 = _read_out('step1.json')
    if not s1 or s1.get('lock_sha256') != lock['sha256'] or 'letter' not in s1:
        raise PermissionError('the cells beside run after step 1\'s letter (step1.json under the final lock)')
    tau_rec = _read_out(TAU_NAME) or {}
    passing = list((s1.get('letter') or {}).get('passing') or [])
    cb = cells_beside(tau_rec.get('stage'), passing)
    todo = []
    for k in cb['family']:
        a, kind, tau = parse_cell(k)
        todo.append((beside_cell_id('family', k), 'family', k, a, kind, tau))
    for a, kind, tau in tau_cells(tau_rec.get('stage') or {}):
        k = cell_key(a, kind, tau)
        todo.append((beside_cell_id('frames_tau', k), 'frames_tau', k, a, kind, float(tau)))
    for k in cb['kernel']:
        a, kind, tau = parse_cell(k)
        todo.append((beside_cell_id('kernel', k), 'kernel', k, a, kind, tau))
    return dict(cells=cb, passing=passing, todo=todo)


def beside_cell_ids(lock: Optional[Mapping] = None) -> List[str]:
    """The cells beside's names in `beside_plan`'s order (the lock: `require_lock_final` where not given)."""
    return [c[0] for c in beside_plan(require_lock_final() if lock is None else lock)['todo']]


def beside_cell(ctx: 'Step1Context', group: str, key: str, a: str, kind: str, tau: Optional[float]) -> dict:
    """One cell beside, as beside.json holds it under results[group][key]: the family's own cell (its `own`); a term
    sized and read as step 1's cells (`classify`, with its tau); in the kernel's group (`ctx` read through E180's
    kernel), the held-out half without a term, or a passing cell at its sizes of record (step1_cells/<key>.json)
    with part 1 at them."""
    if group == 'kernel':
        if ctx.kernel_tau is None:
            raise ValueError(f'{key}: the kernel\'s cells read through the kernel (a context with kernel_tau)')
        if not kind:
            return dict(held=ctx.dr(a)(NO_TERM, ctx.halves['held'], None, True))
        r = json.loads((cells_dir() / f'{key}.json').read_text())['result']
        tm = replace(Term(kind, float(tau)), sub=float(r['sized']['sub']), gain=float(r['sized']['gain']))
        h = ctx.dr(a)(tm, ctx.halves['held'], None, True)
        return dict(held=h, part_held=part_held(h['kept'], h.get('index'), ctx.targets.kept_interval,
                                                ctx.targets.index_interval))
    if ctx.kernel_tau is not None:
        raise ValueError(f'{key}: only the kernel\'s cells read through the kernel')
    if not kind:
        return dict(own=ctx.own(a))
    return dict(ctx.classify(a, kind, tau), tau=float(tau))


def part_beside(log=print, cell: Optional[str] = None) -> dict:
    """The cells beside, after step 1's letter and in no class (`cells_beside`, `beside_plan`): the family's own cell
    and its 10 (ruling 21); the five terms at the frames' tau where ruling 18 asks for them; the cells without a term
    and each passing cell at its sizes of record read through E180's kernel at E196's dendrite decay (ruling 10).
    With `cell` (a name of `beside_cell_ids`, '<group>.<cell key>') that one cell (one process a cell), written to
    beside_cells/<cell>.json; without, every cell in turn in one process (one context for the kernel's cells and one
    for the others), each written so, then `part_beside_gather` (beside.json). Refused before step1.json."""
    require_kernels()
    lock = require_lock_final()
    P = _P()
    plan = beside_plan(lock)
    todo = plan['todo']
    if cell is not None:
        todo = [c for c in todo if c[0] == cell]
        if not todo:
            raise ValueError(f"{cell}: not a cell beside ({', '.join(c[0] for c in plan['todo'])})")
    kt = kernel_beside_tau()
    out = {}
    for through_kernel in (False, True):
        mine = [c for c in todo if (c[1] == 'kernel') == through_kernel]
        if not mine:
            continue
        ctx = Step1Context(lock, log, kernel_tau=kt if through_kernel else None)
        try:
            for cid, group, key, a, kind, tau in mine:
                t0 = time.time()
                r = beside_cell(ctx, group, key, a, kind, tau)
                rec = dict(part='beside_cell', cell=cid, group=group, key=key, al=a, kind=kind, tau=tau,
                           kernel_tau=kt if through_kernel else None, lock_sha256=lock['sha256'], result=r,
                           in_class=False, numpy_kernels=numpy_kernels(), host=P._host(), time=P._now(),
                           seconds=round(time.time() - t0, 1), **P._commits())
                P._write_json(beside_cells_dir() / f'{cid}.json', rec)
                out[cid] = rec
                log(f"beside {cid}: " + (f"passes {r['passes']['passes']} ({r['passes']['failed']})" if 'passes' in r
                                         else 'read'))
        finally:
            ctx.close()
    if cell is None:
        out['gathered'] = part_beside_gather(log)
    return out


def _beside_row(cid: str, group: str, key: str, r: Mapping) -> dict:
    """beside_cells.csv's row of one cell beside's result."""
    held = r.get('held') or ((r.get('own') or {}).get('held')) or {}
    row = dict(cell=cid, group=group, key=key, passes=None, failed=None, sub=None, gain=None,
               held_kept=held.get('kept'), held_index=held.get('index'), dendrite_error=None)
    if 'passes' in r:
        row.update(passes=r['passes']['passes'], failed=','.join(r['passes']['failed']), sub=r['sized']['sub'],
                   gain=r['sized']['gain'], dendrite_error=r.get('dendrite_error'))
    elif 'own' in r:
        row.update(dendrite_error=r['own'].get('dendrite_error'))
    elif 'part_held' in r:
        row.update(passes=r['part_held'].get('ok'))
    return row


def part_beside_gather(log=print) -> dict:
    """beside.json from the cells' records (beside_cells/<cell>.json; refused before step 1's letter, until every
    cell of `beside_plan` is written, and where a record is under another lock, of another cell, under refused
    kernels or, in the kernel's group, at another kernel tau): results[group][key] as one process gives them, each
    record's host, time, seconds and commits under 'cell_records'; beside_cells.csv."""
    require_kernels()
    lock = require_lock_final()
    P = _P()
    plan = beside_plan(lock)
    kt = kernel_beside_tau()
    out = {g: {} for g in BESIDE_GROUPS}
    recs, rows = {}, []
    for cid, group, key, a, kind, tau in plan['todo']:
        p = beside_cells_dir() / f'{cid}.json'
        if not p.exists():
            raise FileNotFoundError(f'{cid}: no record yet')
        r = json.loads(p.read_text())
        if r.get('lock_sha256') != lock['sha256']:
            raise ValueError(f'{cid}: written under another lock')
        if (r.get('cell'), r.get('group'), r.get('key'), r.get('al'), r.get('kind'), r.get('tau')) != \
                (cid, group, key, a, kind, tau):
            raise ValueError(f'{cid}: its record is of another cell')
        if r.get('kernel_tau') != (kt if group == 'kernel' else None):
            raise ValueError(f"{cid}: read at kernel tau {r.get('kernel_tau')}, not "
                             f"{kt if group == 'kernel' else None}")
        if not isinstance(r.get('numpy_kernels'), Mapping) or kernels_refused(r['numpy_kernels']):
            raise ValueError(f"{cid}: written under numpy kernels {r.get('numpy_kernels')} (ruling 22)")
        out[group][key] = r['result']
        recs[cid] = {f: r.get(f) for f in BESIDE_CELL_FIELDS}
        rows.append(_beside_row(cid, group, key, r['result']))
    rec = dict(part='beside', script=SCRIPT, lock_sha256=lock['sha256'], cells=plan['cells'], kernel_tau=kt,
               results=out, in_class=False, one_process_a_cell=True, cell_records=recs,
               numpy_kernels=numpy_kernels(), host=P._host(), time=P._now(), **P._commits())
    P._write_json(out_dir() / 'beside.json', rec)
    pd.DataFrame(rows).to_csv(out_dir() / 'beside_cells.csv', index=False)
    passing = sorted(k for g in ('family', 'frames_tau') for k, v in out[g].items()
                     if (v.get('passes') or {}).get('passes'))
    log(f"beside: {len(plan['todo'])} cells gathered; passing (in no class) {passing}")
    return rec


VARIANTS_NAME = 'variants.csv'


def _al_columns(lock: Mapping, a: str) -> dict:
    """An antennal lobe's PN normalization as absolute values (the lock's al_cells; olfsysm's defaults where its
    pn_kws are empty, the family's)."""
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT, PN_INHSC_DEFAULT
    kws = (lock['al_cells'][a].get('pn_kws') or {})
    return dict(antennal_lobe=a, pn_inhadd=float(kws.get('pn_inhadd', PN_INHADD_DEFAULT)),
                pn_inhsc=float(kws.get('pn_inhsc', PN_INHSC_DEFAULT)))


def _variant_row(lock: Mapping, tag: str, step: str, group: Optional[str], a: str, kind: str, tau: Optional[float],
                 r: Mapping, sized: Optional[Mapping], kernel_tau: Optional[float], commit: Optional[str]) -> dict:
    """variants.csv's row of one cell (`variants_rows`)."""
    sizes = r.get('sizes') or {}
    sized = dict(sized if sized is not None else (r.get('sized') or {}))
    pr = r.get('passes') or {}
    ph = r.get('part_held') or {}
    return dict(tag=tag, variant=tag, step=step, beside_group=group, **_al_columns(lock, a), kind=kind or 'none',
                term_tau=tau, term_sub=float(sized['sub']) if kind and sized.get('sub') is not None else
                (0.0 if not kind else None),
                term_gain=float(sized['gain']) if kind and sized.get('gain') is not None else
                (0.0 if not kind else None),
                size_status=sizes.get('status') if kind and sizes else ('of record' if kind else None),
                kernel_tau=kernel_tau, pn_stage_passes=pr.get('passes') if pr else ph.get('ok'),
                pn_stage_failed=','.join(pr.get('failed') or []) if pr else None, lock_sha256=lock['sha256'],
                queue_commit=commit)


def variants_rows(lock: Mapping) -> List[dict]:
    """The model-output archive's parameter rows: one per cell of step 1 (step1_cells/<cell>.json) and, once
    beside.json is written, one per cell beside (tag: its '<group>.<cell key>'; beside_group): the antennal lobe
    (antennal_lobe) and its PN normalization (pn_inhadd, pn_inhsc, absolute), the term ('kind', 'none' without one),
    its time constant (term_tau, s) and its sizes as solved on the fit half (term_sub: Hz per Hz of the summed ORN input
    for 'build', Hz for 'rise'; term_gain: per Hz of the PN's rate above its onset rate; empty where not sized), the
    solve's status (size_status; 'of record' for a kernel cell read at step 1's sizes), the kernel's tau for the kernel's
    cells (kernel_tau, s), whether it passes (pn_stage_passes; part 1 alone for a kernel cell with a term) and its
    failed parts (pn_stage_failed), the lock and the queue commit it ran at. No PN-rate table was saved: every reading is in the records, made again from the lock,
    these sizes and the code at the commit."""
    rows = []
    for k in step1_cell_keys():
        p = cells_dir() / f'{k}.json'
        if not p.exists():
            raise FileNotFoundError(f'{k}: no record yet')
        rec = json.loads(p.read_text())
        a, kind, tau = parse_cell(k)
        r = rec['result'] if kind else (rec['result'].get('own') or {})
        rows.append(_variant_row(lock, k, 'step1', None, a, kind, tau, r, None, None, rec.get('queue_commit')))
    b = _read_out('beside.json')
    if b and b.get('lock_sha256') == lock['sha256']:
        for cid, group, key, a, kind, tau in beside_plan(lock)['todo']:
            r = b['results'][group][key]
            commit = (b.get('cell_records') or {}).get(cid, {}).get('queue_commit') or b.get('queue_commit')
            sized = None
            if group == 'kernel' and kind:
                sized = json.loads((cells_dir() / f'{key}.json').read_text())['result']['sized']
            if group == 'family' and not kind:
                r = r.get('own') or {}
            rows.append(_variant_row(lock, cid, 'beside', group, a, kind, tau, r, sized,
                                     b['kernel_tau'] if group == 'kernel' else None, commit))
    return rows


def part_variants(log=print) -> dict:
    """The model-output archive's parameters and provenance, from the records alone (no PN stage is run):
    results/.../variants.csv (`variants_rows`) and provenance.json (the lock, the commits each part ran at, numpy's
    kernels and `H.model_provenance()` at this part). Refused before the final lock and step 1's records."""
    require_kernels()
    lock = require_lock_final()
    P = _P()
    rows = variants_rows(lock)
    pd.DataFrame(rows).to_csv(out_dir() / VARIANTS_NAME, index=False)
    s1 = _read_out('step1.json') or {}
    b = _read_out('beside.json') or {}
    runs = dict(step1=sorted({r['queue_commit'] for r in rows if r['step'] == 'step1' and r['queue_commit']}),
                beside=sorted({r['queue_commit'] for r in rows if r['step'] == 'beside' and r['queue_commit']}),
                step1_letter=s1.get('queue_commit'), beside_gather=b.get('queue_commit'),
                letter=(s1.get('letter') or {}).get('letter'))
    rec = dict(part='variants', script=SCRIPT, experiment=EXPERIMENT, lock_sha256=lock['sha256'], runs=runs,
               n_rows=len(rows), mushroom_body_runs=0, olfsysm_change=False,
               numpy_kernels=numpy_kernels(), model=H.model_provenance(), host=P._host(), time=P._now(),
               **P._commits())
    P._write_json(out_dir() / 'provenance.json', rec)
    log(f"variants: {len(rows)} rows ({sum(r['step'] == 'beside' for r in rows)} beside); provenance.json")
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--part', required=True, choices=('lock', 'identity', 'identity_ii', 'flies28', 'tau', 'step1',
                                                      'step1_letter', 'beside', 'beside_gather', 'variants'))
    ap.add_argument('--tag', default='', help="the identity outputs' tag (e.g. x86v3_<commit>); with --part lock, "
                                              "the identity (i) record of record")
    ap.add_argument('--final', action='store_true', help='with --part lock: the final lock (refused until ready)')
    ap.add_argument('--cell', default=None, help="with --part step1, one cell; with --part beside, one cell beside "
                                                 "('<group>.<cell key>', beside_cell_ids); one process a cell")
    a = ap.parse_args(argv)
    if a.cell is not None and a.part not in ('step1', 'beside'):
        ap.error('--cell is for --part step1 or --part beside')
    if a.part == 'identity':
        part_identity(tag=a.tag)
    elif a.part == 'lock':
        part_lock(identity_tag=a.tag, final=a.final)
    elif a.part == 'step1':
        part_step1(cell=a.cell)
    elif a.part == 'beside':
        part_beside(cell=a.cell)
    else:
        {'identity_ii': part_identity_ii, 'flies28': part_flies28, 'tau': part_tau_frames,
         'step1_letter': part_step1_letter, 'beside_gather': part_beside_gather, 'variants': part_variants}[a.part]()


if __name__ == '__main__':
    main()

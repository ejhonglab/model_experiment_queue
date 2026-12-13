#!/usr/bin/env python3
"""E180's step 0, two forms before the calyx read at the PN stage alone: a slower lateral term and an adapting input,
at megamat's 3 s pulse, with no mushroom-body simulation and no lane (experiment_priorities.md, E180; planned by a
Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44; notes/new_directions_2026-12-13.md). The
interface is viki's Opus code subagent's stub (a06de6a, with E180's runner, experiments/E180_building_inhibition.py);
the bodies are atlas's Opus code subagent's. The constants of the entry's definitions are the stub's, which E180's lock
records (`E180_building_inhibition.lock_contents` reads `step0_definitions`); the readings the entry leaves open are
this module's own lock's (experiments/E180_step0_lock.json, OPEN_POINTS), beside E180's.

The entry's definitions:
- the slowed lateral term: the slow part of olfsysm's lateral inhibition (the LNs' GABA-B time constant, mp.ln.tauGB,
  0.4 s; E135's StageParams.ln_tauGB) at 1.2 s and at 4 s (LATERAL_TAU_GB); its start before the odor is E180's
  lock's point 'ln_slow_start' (LATERAL_START, ruled 'onset': olfsysm's own LN layer up to the onset and the slowed
  time constant from it; beside, in no class, BESIDE_START 'olfsysm', inhB 50 at -2 s; not read, 'settled', inhB
  started at its spontaneous level);
- the adapting input: the odor part of the ORN input multiplied from the onset by a profile that falls over 1 s to a
  plateau of 0.7 or 0.5 of its start (INPUT_PLATEAUS, INPUT_FALL_S; its form E180's lock's point
  'input_profile_form', INPUT_FALL_FORM: 'linear', the draft's, or 'exponential'), scaled so that its mean over 0 to
  3 s is 1, so the input over the lab's window stays the recorded one (`input_profile`);
- the terms: each form at the antennal lobe's additive terms 31.4, 1000 and 3141 (STEP0_TERMS; at the gains
  CELL_GAINS, E180's lock's point 'step0_gain': the draft's STEP0_GAIN alone, or with E178's 0.36);
- the PN stage read as boutons: the PN rates counted by the hemibrain's boutons through the bouton stage's reading, with
  no APL (E157's rung 4; read by E179's reader of a saved read's boutons, OPEN_POINTS 'bouton_reading').

Design (the entry's step 0 and "What step 0 reads"):
1. the numpy port of olfsysm's ORN, LN and PN layers at megamat's 3 s pulse (E178's `step0_stage`; E135's StageParams,
   orn_layer, ln_layer, pn_layer; the forms in `port_traces`): twelve cells with a form (four forms x three terms) and
   three without (the three terms), which return E178's step-0 values exactly (its step0.csv, the points of the same
   term and gain);
2. the PN dendrites over 0 to 0.5 s, 0 to 2 s and 0 to 3 s (STEP0_WINDOWS), scored as E175 scores them (E178's
   `port_run` and `pn_dendrite_errors`: E136's StageLoss on the eight wirings' seed index, strength by odor, against the
   held-out half, the fit half and all flies);
3. the PN stage read as boutons by window (E179's early 0.5 to 1 s and late 2 to 3 s, the curve set on the record 0.5
   to 3 s): the responders late over early, E179's index through the curve and in the model's own values (E179's
   `model_index`), and the spread of strength over the odors early and late (the flies' 0.29 and 0.40,
   FLIES_STRENGTH_SPREAD); beside, each through an exponential kernel of 0.53 s (BOUTON_KERNEL_TAU, the boutons' decay
   in E179; OPEN_POINTS 'kernel');
4. the class "a form passes at the PN stage" (`passes_at_pn_stage`): at the term 1000 or 3141, on 6 of 8 wirings'
   bouton counts, the PN stage read as boutons lies inside the flies' intervals of the fall (E173's, at the boutons)
   and of the index (E179's, at the boutons); and the PN dendrites' error over 0 to 3 s is not above the same term's
   without the form by more than its spread (PN_DENDRITE_SPREAD, 0.098; E175's unrounded value read). Outcome (f) of
   E180 and the gate of its step 3 read it (`step0_result`).

Parts (CLI `--part`):
- lock (no simulation): experiments/E180_step0_lock.json and results/E180_building_inhibition/step0_lock.json, the same
  bytes, with the sha256 of its contents (E168's rule, E175's `_lock_sha`); refuses once any step-0 output exists.
  Commit the copy before the identity;
- identity (under the committed lock; the family's PN stage built once, no mushroom-body simulation): the three cells
  without a form against E178's step0.csv, bit for bit; each form at its neutral value against the cell without it,
  under every option of E180's points that has one (NEUTRAL_OPTIONS); the port counted by the boutons against E175's
  saved APL-off bouton windows; the reader against E179's rows of the family (`part_identity`);
  step0_identity_<digest[:12]>.csv and .json for the code state (`code_state`). It reads no form. A ruling of E180's
  points 'step0_gain', 'input_profile_form' or 'ln_slow_start' for another option than the draft's is a change of
  CELL_GAINS, INPUT_FALL_FORM or LATERAL_START, a new code state, and the identity is made again before the reads;
- rulings (`--record <json>`, no simulation): the planner's rulings on OPEN_POINTS, to experiments/E180_step0_rulings.json
  and results/.../step0_rulings.json, the same bytes; commit the copy;
- step0 (under this lock and its rulings, the exact identity of the code state, and E180's lock and rulings): the
  fifteen cells read and classed (`part_step0`).

Outputs (results/E180_building_inhibition/): step0_lock.json, step0_rulings.json, step0_identity_*.csv/.json,
provenance_step0_identity.json; step0.csv (per cell, start, window, half and wiring: the PN dendrites' error),
step0_boutons.csv (per cell, start, kernel and wiring: responders early and late and their ratio, the index of record,
its noise-free and own-unit values, the spread of strength early and late, the reading's pre-odor mean),
step0_summary.csv, step0.json ('passes' per form on the cells of record, 'near_ties', 'passes_olfsysm_start' on the
lateral cells read again beside under olfsysm's start, 'forms_read' and 'quotable'; `step0_result` returns it only
where quotable), provenance_step0.json. A row's 'start' is 'onset' for a lateral cell of record, 'olfsysm' beside, ''
otherwise.

Holds (CLAUDE.md, the entry): no mushroom-body simulation and no olfsysm change; no input factor searched (the two
profiles and the two time constants are named beforehand); only Pratyush's hemibrain (the bouton counts); only Remy's
processed data, without the bouton fly 2022-10-21 fly02; no bouton given an identity from position or tuning (each
bouton's glomerulus is the connectome's); the forms are named as hard to defend (no megamat ORN time course on hand; a
lateral term ten times slower than olfsysm's). Concentrations: megamat at 10^-3.

Usage (from the repository root; no lane, a few threads, under nice):
    ./venv/bin/python -u -m experiments.E180_step0 --part lock        # then commit experiments/E180_step0_lock.json
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E180_step0 --part identity
    ./venv/bin/python -u -m experiments.E180_step0 --part rulings --record <json>   # then commit the copy
    OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 nice -n 10 ./venv/bin/python -u -m experiments.E180_step0 --part step0
"""
from __future__ import annotations

import argparse
import json
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from kcq import harness as H

SCRIPT = 'experiments/E180_step0.py'
IMPLEMENTED = True

# ---------------------------------------------------------------------------
# the entry's definitions (recorded by E180's lock through `step0_definitions`)

STEP0_PULSE = 3.0
# the antennal lobe's additive terms (olfsysm's default 31.4088, E178's STEP0_TERMS' 1000 and 3141)
STEP0_TERMS: Tuple[float, ...] = (31.4088, 1000.0, 3141.0)
# the gain the terms are read at: E178's step 0 read the gains 0.36 and 1 (E178's STEP0_GAINS); the entry names none
# (an open point of E180's lock, 'step0_gain'; the lock's draft proposes 1, olfsysm's pn_inhsc unscaled)
STEP0_GAIN: float = 1.0
# the slow part of olfsysm's lateral inhibition (mp.ln.tauGB, s) and the slowed values
LATERAL_TAU_GB_DEFAULT = 0.4
LATERAL_TAU_GB: Tuple[float, ...] = (1.2, 4.0)
# the adapting input: falls over INPUT_FALL_S from the onset to a plateau of its start; mean 1 over INPUT_MEAN_WINDOW
INPUT_PLATEAUS: Tuple[float, ...] = (0.7, 0.5)
INPUT_FALL_S = 1.0
INPUT_MEAN_WINDOW: Tuple[float, float] = (0.0, 3.0)
# the windows of the PN dendrites (E178's STEP0_WINDOWS)
STEP0_WINDOWS: Dict[str, Tuple[float, float]] = {'to0p5': (0.0, 0.5), 'to2': (0.0, 2.0), 'to3': (0.0, 3.0)}
# the PN stage read as boutons: E179's windows
BOUTON_WINDOWS: Dict[str, Tuple[float, float]] = {'early': (0.5, 1.0), 'late': (2.0, 3.0)}
# the boutons' decay in E179 (s): each bouton reading also through an exponential kernel of this time constant
BOUTON_KERNEL_TAU = 0.53
# the flies' spread of strength over the odors at the boutons, early and late (the entry's)
FLIES_STRENGTH_SPREAD: Dict[str, float] = {'early': 0.29, 'late': 0.40}
# the class "a form passes at the PN stage"
PASS_TERMS: Tuple[float, ...] = (1000.0, 3141.0)
PASS_MIN_WIRINGS = 6
PN_DENDRITE_SPREAD = 0.098


@dataclass(frozen=True)
class Form:
    """One of step 0's forms.

    Attributes:
        name: 'lat1p2', 'lat4' (the slowed lateral term at 1.2 s, 4 s), 'in0p7', 'in0p5' (the adapting input to a plateau
            of 0.7, 0.5), or '' (no form).
        kind: 'lateral', 'input' or ''.
        value: ln_tauGB (s) for 'lateral', the plateau for 'input', None for no form.
    """
    name: str
    kind: str
    value: Optional[float]


FORMS: Tuple[Form, ...] = (Form('lat1p2', 'lateral', 1.2), Form('lat4', 'lateral', 4.0),
                           Form('in0p7', 'input', 0.7), Form('in0p5', 'input', 0.5))
NO_FORM = Form('', '', None)


def step0_definitions() -> dict:
    """The entry's definitions as E180's lock records them (constants only; no data read)."""
    return dict(pulse=STEP0_PULSE, terms=list(STEP0_TERMS), gain=STEP0_GAIN,
                lateral=dict(olfsysm_ln_tauGB=LATERAL_TAU_GB_DEFAULT, values=list(LATERAL_TAU_GB)),
                input=dict(plateaus=list(INPUT_PLATEAUS), fall_s=INPUT_FALL_S, mean_window=list(INPUT_MEAN_WINDOW)),
                forms=[dict(name=f.name, kind=f.kind, value=f.value) for f in FORMS],
                windows={k: list(v) for k, v in STEP0_WINDOWS.items()},
                bouton_windows={k: list(v) for k, v in BOUTON_WINDOWS.items()}, bouton_kernel_tau=BOUTON_KERNEL_TAU,
                flies_strength_spread=dict(FLIES_STRENGTH_SPREAD),
                passes=dict(terms=list(PASS_TERMS), min_wirings=PASS_MIN_WIRINGS,
                            pn_dendrite_spread=PN_DENDRITE_SPREAD),
                n_cells=len(FORMS) * len(STEP0_TERMS) + len(STEP0_TERMS))


# ---------------------------------------------------------------------------
# step 0's own lock: the readings the entry leaves open (atlas's; E180's lock, viki's, records the definitions above)

EXPERIMENT = 'E180_building_inhibition'
LABEL = 'E180 step 0'
LOCK_NAME = 'step0_lock.json'
LOCK_COPY = H.HERE / 'experiments' / 'E180_step0_lock.json'
RULINGS_NAME = 'step0_rulings.json'
RULINGS_COPY = H.HERE / 'experiments' / 'E180_step0_rulings.json'
PLANNER = 'a Fable subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44'
ENTRY = ("experiment_priorities.md item E180 (notes/new_directions_2026-12-13.md, section 2, item 1; planned by a Fable "
         "subagent, claude-fable-5-2, spawned from viki 2026-12-13 12:44; moved by viki under the idle-host rule and "
         "claimed by viki 2026-12-13 13:06; step 0 named for atlas)")
CANONICAL_NAME = "an inhibition that builds during the pulse: APL slowed, and two forms at the PN stage"
NOTE = 'notes/new_directions_2026-12-13.md'

# the forms' readings: E180's lock's points 'input_profile_form' and 'ln_slow_start' (viki's draft of 2026-12-13,
# d003dc6) rule them; the defaults are the draft's choices, every option the points name is implemented, and a ruling
# for an option changes the constant (a new code state, so the identity is made again before the reads)
E180_POINTS: Tuple[str, ...] = ('step0_gain', 'input_profile_form', 'ln_slow_start')
INPUT_FALL_FORMS: Tuple[str, ...] = ('linear', 'exponential')
INPUT_FALL_FORM = 'linear'           # E180's draft: a linear fall over INPUT_FALL_S to the plateau, held, scaled
LATERAL_STARTS: Tuple[str, ...] = ('olfsysm', 'onset', 'settled')
# E180's rulings, edit 8 (notes/E180_rulings_draft.md, section 3): the start of record 'onset'; the lateral cells read
# again beside under olfsysm's start (BESIDE_START), in no class
LATERAL_START = 'onset'
BESIDE_START = 'olfsysm'
# E180's point 'step0_gain': the gains the cells are read at; the draft's the gain 1 alone (STEP0_GAIN), its option both
# of E178's (0.36 and 1, 24 cells with a form and 6 without); a cell at another gain than STEP0_GAIN is named
# '<cell>_g<gain>'
CELL_GAIN_OPTIONS: Tuple[Tuple[float, ...], ...] = ((STEP0_GAIN,), (0.36, STEP0_GAIN))
CELL_GAINS: Tuple[float, ...] = (STEP0_GAIN,)
KERNEL_FORM = 'causal exponential, unit area, y_k = a y_(k-1) + (1 - a) x_k, a = exp(-dt / tau), y_0 = x_0'
KERNEL_PREFIX = 'kernel_'
EARLY, LATE, RECORD, PRE_SETTLED = 'early', 'late', 'record', 'pre_settled'
# the boutons' window of record (E175's and E179's 'record', 0.5 to 3 s at megamat's 3 s pulse), on which the curve is
# set; E179's windows beside it
BOUTON_RECORD: Tuple[float, float] = (0.5, 3.0)
BOUTON_READ_WINDOWS: Dict[str, Tuple[float, float]] = dict(BOUTON_WINDOWS, **{RECORD: BOUTON_RECORD})
# E178's halves of step 0 (held, fit, all)
STEP0_HALVES: Tuple[Optional[str], ...] = ('held', 'fit', None)
# the class: the dendrites' reading (the held-out half, the mean over the eight wirings; T beside)
PASS_HALF = 'held'
PASS_WINDOW = 'to3'
# the identities
IDENTITY_TOL = 0.0                   # E178's values bit for bit
READER_TOL = 1e-12                   # the reader against E179's rows of the family
E178 = 'E178_additive_term_pulses'
E175 = 'E175_flies_pulse_stages'
E179 = 'E179_fall_form'
E173 = 'E173_stage_windows'
E178_COLUMNS: Tuple[str, ...] = ('pn_dendrite', 'pn_inhadd', 'pn_inhsc', 'pn_spont_mean')
OUTCOME_F = ('A form passes at the PN stage (1 in 4). Step 3 follows. If none does, neither form makes the fall before '
             'the calyx at the values read.')
CLASS_TEXT = ("a form passes at the PN stage: at the term 1000 or 3141, on 6 of 8 wirings' bouton counts, the PN stage "
              "read as boutons lies inside the flies' intervals of the fall and of the index; the PN dendrites' error "
              'over 0 to 3 s is not above the same term\'s without the form by more than its spread (0.098)')

OPEN_POINTS: Tuple[dict, ...] = (
    dict(id='bouton_reading',
         point=("'the PN stage read as boutons: the PN rates counted by the hemibrain's boutons through the bouton "
                "stage's reading, with no APL (the rung of the dendrite recordings read as the model's boutons are "
                "read, E157)', which the entry's Requires and the stub name by E157's `model_dendrite_population`"),
         chosen=("E179's reader of a saved read's boutons (`model_windows`, `model_index`) on a PN-only run: each of the "
                 "hemibrain's 389 boutons (the layout of E175's saved family reads, units.json, the same on the eight "
                 "wirings) takes its glomerulus's PN window mean and settled pre-odor mean (-0.25 to 0 s); the bouton "
                 "stage's reading of record (kcq.stage_readings DEFAULT_READINGS['pn_bouton']: the boutons of the 28 "
                 "shared glomeruli, pool 1, the silent dropped), the curve set on the window of record (0.5 to 3 s) "
                 "against all the bouton flies (APL on) and applied unchanged to the early and late windows, the "
                 "flies' residual noise in three trials (NOISE_SEED + the wiring's index), the criterion 2.0; each "
                 "wiring its seed index (E136's seed_index); no APL; the windows closed over the port's steps, as "
                 "E175's saved windows"),
         why=("the entry's words 'through the bouton stage's reading' and 'as the model's boutons are read'; E175's "
              "fall and E179's index, whose intervals the class reads, are of that reading; E157's "
              "model_dendrite_population is the dendrite reading (its rungs 1 and 2: the dendrite flies' curve, noise "
              "and criterion), read here as a pointer to E157's rung 4 (the table counted by the boutons through the "
              "bouton reading); with APL off a saved read's boutons are its PN windows counted by its boutons "
              "exactly (E175's family, identity 3), so this is the APL-off bouton stage read by APL on's reading")),
    dict(id='kernel',
         point="'each through an exponential kernel of 0.53 s, the boutons' decay in E179'",
         chosen=("the PN rates over time (each glomerulus and odor, from the run's first step) through a causal "
                 "exponential filter of unit area and time constant 0.53 s (the entry's; E179's 0.533 at the "
                 "boutons), y_k = a y_(k-1) + (1 - a) x_k, a = exp(-dt / 0.53 s), y_0 = x_0; then the windows and "
                 "the settled pre-odor mean of y, counted by the boutons and read as 'bouton_reading' says (the curve "
                 "set on the kernel's own window of record); responders, index and spread each so; in no class"),
         why=("the indicator's decay as a low-pass of the boutons' activity; unit area keeps a steady rate; the curve "
              "is set on the kernel's own values as on any run's; E179's decay holds the cells' offset too, so the "
              "kernel is the slowest the boutons' traces allow")),
    dict(id='pass_reading',
         point=("'on 6 of 8 wirings' bouton counts, the PN stage read as boutons lies inside the flies' intervals of "
                "the fall and of the index'"),
         chosen=("per wiring (its seed index; the eight share the hemibrain's boutons) the responders late over early "
                 "(E175's `model_fall` ratio, as E179's model_windows gives it) inside E173's 90 % interval at the "
                 "boutons and E179's index of record (through the curve, the three noise trials) inside E179's "
                 "flies' 90 % interval at the boutons, both on the same wiring, inclusive; a wiring 'not read' "
                 "(windows keep different regions, an empty third) counts as neither; 6 or more of 8 at the term "
                 "1000 or at 3141; the intervals unrounded from E173's part_change_summary.csv and E179's "
                 "classes.json (the lock's); beside: each count alone, the own-unit index's count, the kernel's "
                 "counts and the counts inside the range of the flies' own values"),
         why=("'lies inside ... of the fall and of the index' read as one wiring's reading inside both; the reading "
              "of record is the one E175 and E179 read their intervals against; the kernel and the own units are the "
              "entry's 'beside'")),
    dict(id='pass_dendrites',
         point=("'the PN dendrites' error over 0 to 3 s is not above the same term's without the form by more than "
                "its spread (0.098)'"),
         chosen=("step 0's PN dendrite error over 0 to 3 s against the held-out half, the mean over the eight "
                 "wirings (the stub's), of the cell less that of the same term without the form, at most E175's "
                 "family spread at the pulse unrounded (classes.json spreads_pulse 'pn_dendrite', 0.0976, which the "
                 "entry rounds to 0.098); the mean over T beside"),
         why=("the eight wirings, as the bouton count reads them; strength by odor (E175's scoring); the spread of "
              "record unrounded, as E178's lock took its numbers")),
    dict(id='pass_form',
         point="'a form passes', 'neither form makes the fall' and step 3's 'for one form that passes'",
         chosen=("each of the four values (FORMS) gets the class; a form (the slowed lateral term, the adapting "
                 "input) passes where one of its values passes at one of the two terms; outcome (f) where any passes; "
                 "step0.json names every passing value with its terms, and where both forms pass step 0 does not "
                 "choose step 3's one (it goes with the score to the planner, and Yang or Tom may stop step 3)"),
         why=("the entry's 'a form passes' and 'neither form' are of the two forms; step 3 is gated and for one form")),
    dict(id='spread',
         point="'the spread of strength over the odors early and late (the flies' 0.29 and 0.40)'",
         chosen=("per wiring the SD over megamat's 17 odors (ddof 0) of the strength-by-odor response-rate entries "
                 "(each odor's response rate over the panel's mean, population_fit's 'strength/rate') of the "
                 "window's population (the trial means through the record's curve, at the criterion), early and "
                 "late (E173's `spread`); beside, the wirings' mean view's; a description, in no class"),
         why="E173's definition of the flies' 0.29 and 0.40 (its probe 2, the mean view's SD over the odors)"),
    dict(id='identity',
         point="'three cells without a form, which return E178's step-0 values exactly'",
         chosen=("their PN dendrite errors (per window, half and wiring) and pn_inhadd, pn_inhsc, pn_spont_mean equal "
                 "E178's step0.csv rows of a31p4088_g1, a1000_g1 and a3141_g1 bit for bit (IDENTITY_TOL 0; the "
                 "largest difference beside); and the code beside: each form at its neutral value returns the cell "
                 "without it bit for bit (the whole PN trace): the slow part at 0.4 s under the starts 'olfsysm' and "
                 "'onset' of E180's point ln_slow_start ('settled' moves the start, so it has no neutral value), the "
                 "plateau at 1 under both forms of its point input_profile_form; the port at the family's point "
                 "counted by the boutons returns E175's saved APL-off bouton "
                 "windows (early, late, record, settled pre-odor; the family's megamat reads, eight wirings) within "
                 "E175's WINDOW_TOL (1e-9 relative, as E178's step 0 compared the PN windows); this reader on E175's "
                 "saved APL-on boutons of the family returns E179's models_fall.csv and models_index.csv rows "
                 "(reading 'record') within 1e-12; a failure is E180's (z)"),
         why=("'exactly' read literally for E178's values, which the same code on the same layers returns; the "
              "other three check the forms' code, the counting and the reader on what is saved")),
    dict(id='step0_gate',
         point='what the reads and the class wait for',
         chosen=("step 0's reads run under this lock and its rulings (experiments/E180_step0_rulings.json) committed, "
                 "the identity of the code state exact, and E180's lock and rulings (viki's: step0_definitions "
                 "recorded, its point 'step0_gain' ruled), as the stub's part_step0 says; the identity reads no form"),
         why="as E178's and E179's parts wait for their rulings; the class of a form is read once, after the rulings"),
)

# E180's lock (viki's) holds step 0's points 'step0_gain', 'input_profile_form' and 'ln_slow_start'; this lock names
# them and adds what step 0's code found, for E180's planner (no ruling here)
NOTES_ON_E180_POINTS: Dict[str, str] = {
    'step0_gain': "the cells are at the gain 1, E178's points a31p4088_g1, a1000_g1 and a3141_g1 (the draft's choice)",
    'input_profile_form': (
        "both forms are coded (INPUT_FALL_FORM 'linear', the draft's, or 'exponential'), the scale computed from the "
        'mean over the odor\'s steps. Under the linear fall over 1 s held to 3 s the scale is 6 / (1 + 5 c): 1.333 '
        '(plateau 0.933) for 0.7, as the draft says, but 1.714 (plateau 0.857) for 0.5, not the draft\'s 1.5 and '
        '0.75, whose mean over 0 to 3 s is 0.875; the exponential of 1 s gives 1.258 (0.899 at 3 s) and 1.519 '
        '(0.797). On a planted stage of 51 glomeruli the adapting input makes the driven PNs fall further over the '
        "pulse at the term 3141 under both forms, and not at olfsysm's 31.4, where the LN layer adapts with the input and "
        "the PNs' late responses rise (the tests)"),
    'ln_slow_start': (
        "all three starts are coded (LATERAL_START 'olfsysm', the draft's; 'onset', olfsysm's own LN layer up to the "
        "onset and the slowed time constant from it; 'settled', inhB started at the LNs' spontaneous response). On "
        "megamat's input at the 3 s pulse (the family's LN layer alone, atlas 2026-12-13; no PN read), olfsysm's start "
        'leaves the slow part at the onset at 595 (1.2 s) and 317 (4 s) against 710 at 0.4 s (it settles near 714), '
        'still rising by about 27 and 26 within the settled pre-odor window (-0.25 to 0 s), so the PN stage\'s '
        "pre-odor level, which every reading subtracts, and its course through the pulse carry the slow part's own "
        "settling; under 'onset' the pre-odor is the cell's without the form bit for bit"),
}

HOLDS: Tuple[str, ...] = (
    'no mushroom-body simulation and no olfsysm change; the PN stage alone in the numpy port',
    'no input factor searched: the two profiles and the two time constants are named beforehand',
    "only Pratyush's hemibrain (the bouton counts of the family's wirings); no bouton given an identity from position "
    'or tuning',
    "only Remy's processed data, without the bouton fly 2022-10-21 fly02; megamat at 10^-3",
    'named as hard to defend: an input profile with no megamat ORN time course on hand; a lateral term ten times '
    "slower than olfsysm's",
)

# the code the identity and the reads rest on (E178's CODE_FILES, which hold E175's, and the modules step 0 adds);
# `code_state` hashes them with olfsysm's build
CODE_FILES: Tuple[str, ...] = (
    SCRIPT, 'experiments/E178_additive_term_pulses.py', 'experiments/E175_flies_pulse_stages.py',
    'experiments/E134_lock.json', 'experiments/E136_stage_population_fit.py', 'experiments/E139_normalization_ladder.py',
    'experiments/E82_protocol_runs.py', 'experiments/E90_model_stages.py', 'experiments/E173_lock.json',
    'experiments/E134_population_baseline.py', 'experiments/E77_input_screen.py', 'experiments/E83_cross_wiring_fit.py',
    'kcq/stage_readings.py', 'experiments/E135_antennal_lobe_dendrites.py', 'experiments/E179_fall_form.py',
    'experiments/E173_stage_windows.py', 'experiments/E119_stages_per_roi.py', 'kcq/population_fit.py')

# test hooks: {'results': ...} replaces the results folder
DIRS: Dict[str, Path] = {}


# ---------------------------------------------------------------------------
# small helpers

def _P():
    from experiments import E175_flies_pulse_stages as P
    return P


def _M178():
    from experiments import E178_additive_term_pulses as M
    return M


def _E179():
    from experiments import E179_fall_form as E
    return E


def _R():
    from kcq import stage_readings as R
    return R


def out_dir() -> Path:
    """<shared>/results/E180_building_inhibition/ (created)."""
    d = DIRS.get('results') or H.results_dir(EXPERIMENT)
    d.mkdir(parents=True, exist_ok=True)
    return d


def lock_path() -> Path:
    return out_dir() / LOCK_NAME


def _shared(*parts: str) -> Path:
    return H.shared_dir().joinpath(*parts)


def _num(x: float) -> str:
    """A number as a name ('.' as 'p'; E178's `_num`)."""
    return f'{float(x):g}'.replace('.', 'p')


def _file_entry(path: Path) -> dict:
    return _P()._file_entry(Path(path))


# ---------------------------------------------------------------------------
# the cells and the forms

def form_by_name(name: str) -> Form:
    for f in FORMS + (NO_FORM,):
        if f.name == name:
            return f
    raise KeyError(f'no form {name!r}')


def cell_name(form: Form, term: float, gain: Optional[float] = None) -> str:
    """'<form>_a<term>' ('.' as 'p'), or 'a<term>' without a form (E178's step0_name without the gain), with
    '_g<gain>' at a gain other than STEP0_GAIN (E180's point 'step0_gain')."""
    base = f'{form.name}_a{_num(term)}' if form.name else f'a{_num(term)}'
    return base if gain is None or float(gain) == STEP0_GAIN else f'{base}_g{_num(gain)}'


def e178_point(term: float, gain: float = STEP0_GAIN) -> str:
    """E178's step-0 point of a term at the gain (its `step0_name`, e.g. 'a31p4088_g1')."""
    return f'a{_num(term)}_g{_num(gain)}'


def cells(gains: Optional[Sequence[float]] = None) -> Dict[str, dict]:
    """The cells: at each gain of `gains` (default CELL_GAINS, E180's point 'step0_gain'; the draft's the gain 1 alone,
    fifteen cells), each form of FORMS at each term of STEP0_TERMS, then each term without a form; per cell its form,
    term, gain, coordinates and pn_kws (E136's `pn_norm_kws`, as E178's `step0_points`) and E178's point."""
    from experiments import E136_stage_population_fit as F
    from experiments.E3_drive_dependent_gain import PN_INHADD_DEFAULT
    out: Dict[str, dict] = {}
    for g in (CELL_GAINS if gains is None else tuple(gains)):
        for form in FORMS + (NO_FORM,):
            for t in STEP0_TERMS:
                z = dict(inhadd=float(np.log(t / PN_INHADD_DEFAULT)), inhsc=float(np.log(g)))
                name = cell_name(form, t, g)
                out[name] = dict(name=name, form=form.name, kind=form.kind, value=form.value, term=float(t),
                                 gain=float(g), z=z, pn_kws=F.pn_norm_kws(z), e178_point=e178_point(t, g),
                                 no_form=cell_name(NO_FORM, t, g))
    return out


def input_profile(t: np.ndarray, plateau: float, fall_s: float = INPUT_FALL_S,
                  mean_window: Tuple[float, float] = INPUT_MEAN_WINDOW, form: Optional[str] = None) -> np.ndarray:
    """The adapting input's factor at times `t` (s from the onset): 1 before the onset; from the onset A times a fall
    from 1 to c = `plateau` (E180's point 'input_profile_form', `form`, default INPUT_FALL_FORM): 'linear',
    1 - (1 - c) min(t / fall_s, 1), reaching c at fall_s and held; 'exponential', c + (1 - c) exp(-t / fall_s); A such
    that its mean over the times of `t` in [mean_window) (the odor's steps) is 1 (the linear's A = 6 / (1 + 5 c) at
    1 s over 3 s). A plateau of 1 gives 1 everywhere, exactly."""
    form = INPUT_FALL_FORM if form is None else str(form)
    t = np.asarray(t, dtype=float)
    after = t >= -1e-9
    c = float(plateau)
    tt = np.clip(t, 0.0, None)
    if form == 'linear':
        fall = 1.0 - (1.0 - c) * np.minimum(tt / float(fall_s), 1.0)
    elif form == 'exponential':
        fall = c + (1.0 - c) * np.exp(-tt / float(fall_s))
    else:
        raise ValueError(f'{form=}')
    shape = np.where(after, fall, 1.0)
    m = (t >= mean_window[0] - 1e-9) & (t < mean_window[1] - 1e-9)
    if not m.any():
        raise ValueError(f'no times in the mean window {mean_window}')
    scale = 1.0 / float(shape[m].mean())
    return np.where(after, scale * shape, 1.0)


def orn_layer_input(sp, spont: np.ndarray, delta: np.ndarray, factor: Optional[np.ndarray] = None) -> np.ndarray:
    """E135's `orn_layer` (olfsysm's sim_ORN_layer for every odor at once: odors x glomeruli x steps) with the odor
    part (delta x the stimulus) multiplied by `factor` per step (None: E135's own, bit for bit)."""
    from experiments import E135_antennal_lobe_dendrites as AL
    T = AL.n_steps(sp)
    s = AL.stim_row(sp)
    if factor is not None:
        factor = np.asarray(factor, dtype=float)
        if factor.shape != s.shape:
            raise ValueError(f'a factor of {factor.shape} for {s.shape} steps')
        s = s * factor
    odor = spont[None, :, None] + delta.T[:, :, None] * s[None, None, :]
    wsize = 0.02 / sp.dt
    ext = 2.0 / (wsize + 1.0) if wsize > 1.0 else wsize
    for i in range(1, T):
        odor[:, :, i] = ext * odor[:, :, i] + (1 - ext) * odor[:, :, i - 1]
    orn = np.empty_like(odor)
    orn[:, :, 0] = spont[None, :]
    mul = sp.dt / sp.orn_taum
    for t in range(1, T):
        orn[:, :, t] = orn[:, :, t - 1] * (1.0 - mul) + odor[:, :, t] * mul
    return orn


def onset_step(sp) -> int:
    """The stimulus's first step (E135's `stim_row` arithmetic)."""
    return int((sp.stim_start - sp.pre_start) / sp.dt)


def ln_layer_slowed(sp, orn: np.ndarray, tau_gb: float, start: Optional[str] = None) -> Tuple[np.ndarray, np.ndarray]:
    """E135's `ln_layer` (olfsysm's sim_LN_layer) with the slow part's time constant `tau_gb`, started as E180's point
    'ln_slow_start' says (`start`, default LATERAL_START): 'olfsysm', from olfsysm's start (inhB = 50 at pre_start;
    E135's ln_layer at ln_tauGB = `tau_gb`, bit for bit); 'onset', sp.ln_tauGB before the onset's step and `tau_gb`
    from it (the pre-odor and the state at the onset the cell's without the form, bit for bit); 'settled', inhB
    started at its spontaneous level (the LNs' response at the step before the onset, which the slow part does not
    feed back on) and `tau_gb` throughout. (inhA, inhB), odors x steps. inhA and the LNs' response do not depend on the
    slow part, so they are E135's."""
    start = LATERAL_START if start is None else str(start)
    if start not in LATERAL_STARTS:
        raise ValueError(f'{start=}')
    m = orn.mean(axis=1)
    O, T = m.shape
    n_gloms = orn.shape[1]
    k_on = onset_step(sp)
    scaling = float(n_gloms) / float(sp.n_physical_gloms)
    pot = np.full(O, 300.0)
    resp = np.ones(O)
    inhA = np.full((O, T), 50.0)
    rs = np.empty((O, T))                # rs[:, t - 1]: the response the step t reads
    rs[:, 0] = resp
    inh_ln = np.zeros(O)
    for t in range(1, T):
        dA = -inhA[:, t - 1] + resp
        dLN = -pot + np.power(m[:, t - 1] * scaling, 3.0) / scaling / 2.0 * inh_ln
        inhA[:, t] = inhA[:, t - 1] + dA * sp.dt / sp.ln_tauGA
        inh_ln = sp.ln_inhsc / (sp.ln_inhadd + inhA[:, t])
        pot = pot + dLN * sp.dt / sp.ln_taum
        resp = (pot - sp.ln_thr) * (pot > sp.ln_thr)
        rs[:, t] = resp
    inhB = np.full((O, T), 50.0)
    if start == 'settled':
        inhB[:, 0] = rs[:, k_on - 1]
    for t in range(1, T):
        tau_b = sp.ln_tauGB if (start == 'onset' and t < k_on) else float(tau_gb)
        dB = -inhB[:, t - 1] + rs[:, t - 1]
        inhB[:, t] = inhB[:, t - 1] + dB * sp.dt / tau_b
    return inhA, inhB


def cell_params(stage, cell: Mapping):
    """The layers' parameters of a cell: the stage's at the cell's pn_kws (E178's `port_windows`)."""
    kws = dict(cell.get('pn_kws') or {})
    return stage.sp.with_global(kws if kws else None)


def port_traces(stage, cell: Mapping, lateral_start: Optional[str] = None,
                input_form: Optional[str] = None) -> Tuple[np.ndarray, np.ndarray]:
    """The PN rates over time of a cell (odors x glomeruli x steps) and the steps' times: E135's `pn_layer` at the
    cell's parameters on the stage's ORN and LN layers (as E178's `port_windows`, bit for bit without a form), the LN
    layer's slow part slowed (`ln_layer_slowed`, started as `lateral_start` says, default LATERAL_START; 'lateral'),
    or the ORN input's odor part times `input_profile` (of the form `input_form`, default INPUT_FALL_FORM; 'input',
    the LN layer reading the adapted ORN rates)."""
    from experiments import E135_antennal_lobe_dendrites as AL
    sp = cell_params(stage, cell)
    t = AL.step_times(sp)
    kind = cell.get('kind') or ''
    if kind == 'input':
        orn = orn_layer_input(sp, stage.spont, stage.delta.to_numpy(dtype=float),
                              input_profile(t, float(cell['value']), form=input_form))
        inhA, inhB = AL.ln_layer(sp, orn)
    elif kind == 'lateral':
        orn = stage.orn()
        inhA, inhB = ln_layer_slowed(sp, orn, float(cell['value']), lateral_start)
    elif kind == '':
        orn = stage.orn()
        inhA, inhB = stage.ln(sp)
    else:
        raise ValueError(f'{kind=}')
    full = AL.pn_layer(sp, stage.spont, orn, inhA, inhB, full=True)
    if len(t) != full.shape[-1]:
        raise RuntimeError(f'{len(t)} step times for {full.shape[-1]} steps')
    return full, t


def exp_kernel(full: np.ndarray, dt: float, tau: float = BOUTON_KERNEL_TAU) -> np.ndarray:
    """The traces (... x steps) through a causal exponential filter of unit area and time constant `tau`
    (OPEN_POINTS 'kernel'): y_0 = x_0, y_k = a y_(k-1) + (1 - a) x_k, a = exp(-dt / tau)."""
    x = np.asarray(full, dtype=float)
    a = float(np.exp(-float(dt) / float(tau)))
    y = np.empty_like(x)
    y[..., 0] = x[..., 0]
    for k in range(1, x.shape[-1]):
        y[..., k] = a * y[..., k - 1] + (1.0 - a) * x[..., k]
    return y


def trace_windows(full: np.ndarray, t: np.ndarray, windows: Mapping[str, Tuple[float, float]], glomeruli: Sequence[str],
                  odors: Sequence[str], prefix: str = '') -> Dict[str, pd.DataFrame]:
    """E178's `port_windows` on given traces: per window the mean over its steps (closed), and 'pre_settled' (the
    settled pre-odor window, closed on the left); glomeruli x odors, keys `prefix` + the window's name."""
    R = _R()
    masks = {w: (t >= a - 1e-9) & (t <= b + 1e-9) for w, (a, b) in windows.items()}
    masks[PRE_SETTLED] = (t >= R.SETTLED_PRE_WINDOW[0] - 1e-9) & (t < R.SETTLED_PRE_WINDOW[1] - 1e-9)
    out = {}
    for w, m in masks.items():
        if not m.any():
            raise RuntimeError(f'the window {w} has no steps')
        out[prefix + w] = pd.DataFrame(full[:, :, m].mean(axis=2).T, index=list(glomeruli), columns=list(odors))
    return out


def port_windows_form(stage, cell: Mapping, windows: Mapping[str, Tuple[float, float]],
                      kernel_windows: Optional[Mapping[str, Tuple[float, float]]] = None,
                      lateral_start: Optional[str] = None, input_form: Optional[str] = None) -> Dict[str, pd.DataFrame]:
    """E178's `port_windows` with the cell's form (`port_traces`, with `lateral_start` and `input_form`): per window the
    PN rates' mean (glomeruli x odors) and 'pre_settled'; with `kernel_windows` also those windows and the settled
    pre-odor mean of the traces through `exp_kernel`, under KERNEL_PREFIX ('kernel_early', ..., 'kernel_pre_settled')."""
    full, t = port_traces(stage, cell, lateral_start, input_form)
    out = trace_windows(full, t, windows, stage.glomeruli, stage.odors)
    if kernel_windows:
        dt = float(cell_params(stage, cell).dt)
        out.update(trace_windows(exp_kernel(full, dt), t, kernel_windows, stage.glomeruli, stage.odors,
                                 prefix=KERNEL_PREFIX))
    del full
    return out


# ---------------------------------------------------------------------------
# the PN stage read as boutons

_LAYOUT: Dict[str, np.ndarray] = {}


def e175_read_dirs() -> List[Path]:
    """E175's read folders (its outputs/, then the archive's read/)."""
    return _E179().e175_read_dirs()


def bouton_layout(wiring: str, dirs: Optional[Sequence[Path]] = None) -> np.ndarray:
    """Each bouton's glomerulus in the wiring's order: the units.json of E175's family read of megamat on the wiring
    (the hemibrain's boutons; the family's eight wirings share them)."""
    key = str(wiring)
    if key not in _LAYOUT or dirs is not None:
        tag = _E179().model_tag('family', key)
        for d in (e175_read_dirs() if dirs is None else dirs):
            f = Path(d) / f'{tag}_units.json'
            if f.exists():
                g = np.asarray(json.loads(f.read_text())['bouton_glomerulus']).astype(str)
                if dirs is not None:
                    return g
                _LAYOUT[key] = g
                break
        else:
            raise FileNotFoundError(f'{tag}_units.json is not in E175\'s read folders')
    return _LAYOUT[key]


def counted(table: pd.DataFrame, layout: Sequence[str]) -> pd.DataFrame:
    """A glomeruli x odors table counted by the boutons: one row per bouton (its glomerulus's row), in the layout's
    order, indexed 0..n-1; KeyError for a bouton whose glomerulus the table lacks."""
    g = [str(x) for x in layout]
    t = table.copy()
    t.index = [str(x) for x in t.index]
    missing = sorted(set(g) - set(t.index))
    if missing:
        raise KeyError(f'boutons of glomeruli the table lacks: {missing[:5]}')
    X = t.loc[g].astype(float)
    X.index = pd.RangeIndex(len(X))
    return X


def claw_placeholders() -> Dict[str, pd.DataFrame]:
    """Empty claw windows of a PN-only run: E175's `window_view`, which E179's reader calls, swaps the claws' windows
    with the boutons'; nothing reads them ('claw_win' is absent, so the run has no claw stage)."""
    return {f'claw_{w}_win': pd.DataFrame() for w in BOUTON_READ_WINDOWS}


def bouton_run(pn_windows: Mapping[str, pd.DataFrame], layout: Sequence[str], wiring: str, tag: str = '',
               prefix: str = ''):
    """A PN-only saved run whose boutons are the PN windows counted by `layout` (kcq.stage_readings' SavedRun in E179's
    `load_on_run` form: 'bouton_win' the window of record, 'bouton_pre' the settled pre-odor means, 'bouton_early_win'
    and 'bouton_late_win'; the spike counts' columns name the odors), from the keys `prefix` + 'record', 'early',
    'late', 'pre_settled' of `pn_windows`."""
    R = _R()
    w = {k: R._abbrev(counted(pn_windows[prefix + k], layout)) for k in (RECORD, EARLY, LATE, PRE_SETTLED)}
    od = list(w[RECORD].columns)
    st = {'bouton_win': w[RECORD], 'bouton_pre': w[PRE_SETTLED], 'bouton_early_win': w[EARLY],
          'bouton_late_win': w[LATE], 'bouton_record_win': w[RECORD],
          'spike_counts': pd.DataFrame(np.zeros((1, len(od))), columns=od), **claw_placeholders()}
    run = R.SavedRun(source='E180:step0', tag=tag or f'step0_{wiring}', model='C2', wiring=str(wiring),
                     input_panel='megamat', conditions={'on': st},
                     meta={'bouton_glomerulus': np.asarray([str(x) for x in layout])}, settled=True)
    R.check_meta(run)
    return run


def strength_spread(trials: np.ndarray, odors: Sequence[str], criterion: float) -> Tuple[float, pd.Series]:
    """The spread of strength over the odors (OPEN_POINTS 'spread'): the window's population (the trial means, a
    response above `criterion`) read on population_fit's 'strength/rate' entries over `odors`, and E173's `spread` of
    them (the SD over the odors, ddof 0). Returns (spread, the entries)."""
    from experiments import E173_stage_windows as E173m
    from kcq import population_fit as PF
    m = np.asarray(trials, dtype=float).mean(axis=0)
    if m.shape[1] != len(odors):
        raise ValueError(f'{m.shape[1]} odors in the trials, {len(odors)} named')
    pop = PF.Population.from_criterion(pd.DataFrame(m, columns=list(odors)), float(criterion), at_or_above=False,
                                       named_units=False, graded=True)
    e = PF.population_views(pop, list(odors), parts=['strength/rate'])['strength/rate']
    return E173m.spread(e), e


def bouton_readings(pn_windows: Mapping[str, pd.DataFrame], wiring: str, kernel: bool = False, flies=None,
                    layout: Optional[Sequence[str]] = None) -> dict:
    """The PN stage read as boutons on one wiring (OPEN_POINTS 'bouton_reading': the hemibrain's bouton counts, the
    bouton stage's reading of record at the wiring's seed index, no APL) by E179's early and late windows, the curve
    set on the record (the keys of `pn_windows` with KERNEL_PREFIX where `kernel`): responders early and late and
    their ratio, E179's index through the curve (its reading of record) with the noise-free and own-unit values, each
    third's fall, and the spread of strength over the odors early and late.

    Args:
        pn_windows: glomeruli x odors per window: 'record', 'early', 'late', 'pre_settled' (and 'kernel_<...>').
        wiring: the wiring (its seed index, E136's seed_index).
        kernel: read the kernel's windows.
        flies: kcq.stage_readings' FlyCache (default a new one: all the bouton flies).
        layout: each bouton's glomerulus (default `bouton_layout(wiring)`).

    Returns:
        A row: wiring, kernel, status ('read' or 'not read: ...'), rate_early, rate_late, ratio, n_regions_*,
        regions_same, mean_vs_reading, index, noise_free, own_units, fall_<third>, n_entries, spread_early,
        spread_late; and '_entries' ({window: the strength entries}) for the wirings' mean view.
    """
    lay = bouton_layout(wiring) if layout is None else layout
    run = bouton_run(pn_windows, lay, wiring, prefix=KERNEL_PREFIX if kernel else '')
    return dict(read_bouton_run(run, wiring, flies), kernel=bool(kernel))


def read_bouton_run(run, wiring: str, flies=None) -> dict:
    """One run's boutons read as `bouton_readings` says (E179's `model_windows` at the wiring's seed index, then
    `model_index` and the spread of strength): its row, with '_entries'."""
    E = _E179()
    R = _R()
    from experiments import E136_stage_population_fit as F
    flies = R.FlyCache() if flies is None else flies
    mw = E.model_windows(run, 'pn_bouton', F.seed_index(str(wiring)), flies, windows=(EARLY, LATE))
    mvr = float(max(mw['mean_vs_reading'].values()))
    row = dict(wiring=str(wiring), rate_early=mw['rate'][EARLY], rate_late=mw['rate'][LATE],
               ratio=mw['ratio'], n_regions_record=mw['n_regions_record'], n_regions_early=mw['n_regions_early'],
               n_regions_late=mw['n_regions_late'], regions_same=bool(mw['regions_same']), mean_vs_reading=mvr)
    entries = {}
    if not mw['regions_same']:
        row.update(status='not read: the windows keep different regions', index=np.nan, noise_free=np.nan,
                   own_units=np.nan)
    else:
        mi = E.model_index(mw)
        row.update(status=mi['status'] if mvr <= READER_TOL else "not read: the trial mean is not the reading's "
                                                                  'population',
                   index=mi['index'], noise_free=mi.get('noise_free', np.nan), own_units=mi.get('own_units', np.nan),
                   n_entries=mi.get('n_entries', 0),
                   **{f'fall_{k}': v for k, v in (mi.get('falls') or {}).items()},
                   **E.thirds_columns(mi.get('thirds')))
    for w in (EARLY, LATE):
        s, e = strength_spread(mw['trials'][w], mw['odors'], mw['criterion'])
        row[f'spread_{w}'] = s
        entries[w] = e
    row['_entries'] = entries
    return row


# ---------------------------------------------------------------------------
# the class

def _inside(x, lo: float, hi: float) -> bool:
    x = float(x) if x is not None else np.nan
    return bool(np.isfinite(x) and lo <= x <= hi)


def passes_at_pn_stage(rows: pd.DataFrame, fall_interval: Mapping[str, float], index_interval: Mapping[str, float],
                       pn_errors: Mapping[str, float], spread: float = PN_DENDRITE_SPREAD,
                       min_wirings: int = PASS_MIN_WIRINGS, terms: Sequence[float] = PASS_TERMS,
                       pn_errors_t: Optional[Mapping[str, float]] = None, gain: Optional[float] = None,
                       start: Optional[str] = None) -> Dict[str, dict]:
    """"A form passes at the PN stage", per form (OPEN_POINTS 'pass_reading', 'pass_dendrites', 'pass_form'): at the
    term 1000 or 3141 (PASS_TERMS), on PASS_MIN_WIRINGS of the eight wirings the PN stage read as boutons lies inside
    the flies' interval of the fall (E173's at the boutons) and of the index (E179's at the boutons), and the PN
    dendrites' error over 0 to 3 s (held-out half, the mean over the eight) is not above the same term's without the
    form by more than `spread`.

    Args:
        rows: step0_boutons rows (cell, form, term, wiring, kernel, ratio, index, own_units, status).
        fall_interval, index_interval: 'lo', 'hi' (and 'fly_min', 'fly_max' / 'fly_range' beside).
        pn_errors: cell -> its PN dendrites' error over 0 to 3 s (held-out half, the mean over the eight wirings).
        spread: the PN dendrites' spread (E175's at the pulse).
        pn_errors_t: the same over T, beside.
        gain: the cells' gain (`cell_name`; default STEP0_GAIN's cells).
        start: where `rows` has a 'start' column, the rows read: by default those of record (every start but
            BESIDE_START, edit 8 of E180's rulings), or those of the start given (BESIDE_START for the rows beside).

    Returns:
        Per form name (FORMS) dict(passes, kind, value, passing_terms, terms: {term: dict(passes, inside_both,
        inside_fall, inside_index, n_read, beside counts, pn_dendrite_error, pn_dendrite_error_no_form,
        pn_dendrite_change, dendrites_hold, ...)}); and per kind ('lateral', 'input') under 'kind:<kind>' dict(passes,
        values) and 'any' (outcome (f)).
    """
    out: Dict[str, dict] = {}
    if 'start' in rows:
        st = rows['start'].fillna('').astype(str)
        rows = rows[st != BESIDE_START] if start is None else rows[st == str(start)]
    r = rows[~rows['kernel'].astype(bool)] if 'kernel' in rows else rows
    rk = rows[rows['kernel'].astype(bool)] if 'kernel' in rows else rows.iloc[:0]
    flo, fhi = float(fall_interval['lo']), float(fall_interval['hi'])
    ilo, ihi = float(index_interval['lo']), float(index_interval['hi'])
    frange = (fall_interval.get('fly_min'), fall_interval.get('fly_max'))
    irange = tuple(index_interval.get('fly_range') or (index_interval.get('fly_min'), index_interval.get('fly_max')))

    def counts(x: pd.DataFrame) -> dict:
        # the fall is read where the windows keep the same regions; the index (and so both) where its status is 'read'
        fr_ok = x['regions_same'].astype(bool) if 'regions_same' in x else pd.Series(True, index=x.index)
        read = x[x['status'].astype(str) == 'read'] if 'status' in x else x
        f_all = [_inside(v, flo, fhi) for v in x.loc[fr_ok, 'ratio']]
        f = [_inside(v, flo, fhi) for v in read['ratio']]
        i = [_inside(v, ilo, ihi) for v in read['index']]
        both = [a and b for a, b in zip(f, i)]
        own = [_inside(v, ilo, ihi) for v in read['own_units']] if 'own_units' in read else []
        c = dict(n_read=int(len(read)), not_read=sorted(set(x['wiring'].astype(str)) - set(read['wiring'].astype(str))),
                 inside_both=int(sum(both)), inside_fall=int(sum(f_all)), inside_index=int(sum(i)),
                 inside_index_own_units=int(sum(own)))
        if all(v is not None for v in frange) and all(v is not None for v in irange) and len(irange) == 2:
            fr = [_inside(v, float(frange[0]), float(frange[1])) for v in read['ratio']]
            ir = [_inside(v, float(irange[0]), float(irange[1])) for v in read['index']]
            c['inside_both_fly_range'] = int(sum(a and b for a, b in zip(fr, ir)))
        return c

    for form in FORMS:
        per = {}
        for t in terms:
            cn, nf = cell_name(form, t, gain), cell_name(NO_FORM, t, gain)
            x = r[r['cell'] == cn].drop_duplicates('wiring', keep='last')
            c = counts(x)
            xk = rk[rk['cell'] == cn].drop_duplicates('wiring', keep='last')
            ck = counts(xk) if len(xk) else {}
            e, e0 = pn_errors.get(cn), pn_errors.get(nf)
            ch = float(e) - float(e0) if e is not None and e0 is not None else np.nan
            dh = bool(np.isfinite(ch) and ch <= float(spread))
            bouton = bool(c['inside_both'] >= int(min_wirings))
            rec = dict(c, cell=cn, passes=bool(bouton and dh), boutons_inside=bouton,
                       near_tie=bool(c['inside_both'] in (int(min_wirings) - 1, int(min_wirings))),
                       pn_dendrite_error=e, pn_dendrite_error_no_form=e0, pn_dendrite_change=ch,
                       dendrites_hold=dh, spread=float(spread), kernel=ck)
            if pn_errors_t is not None and cn in pn_errors_t and nf in pn_errors_t:
                rec['pn_dendrite_change_t'] = float(pn_errors_t[cn]) - float(pn_errors_t[nf])
            per[_num(t)] = rec
        passing = [k for k, v in per.items() if v['passes']]
        out[form.name] = dict(passes=bool(passing), kind=form.kind, value=form.value, passing_terms=passing, terms=per)
    for kind in ('lateral', 'input'):
        vals = [f.name for f in FORMS if f.kind == kind and out[f.name]['passes']]
        out[f'kind:{kind}'] = dict(passes=bool(vals), values=vals)
    out['any'] = dict(passes=any(out[f.name]['passes'] for f in FORMS),
                      forms=[f.name for f in FORMS if out[f.name]['passes']],
                      outcome_f=any(out[f.name]['passes'] for f in FORMS),
                      text=OUTCOME_F, intervals=dict(fall=dict(fall_interval), index=dict(index_interval)),
                      min_wirings=int(min_wirings), spread=float(spread))
    return out


# ---------------------------------------------------------------------------
# the intervals and the spread of record

def fall_interval(path: Optional[Path] = None) -> Dict[str, float]:
    """E173's interval of the responders late over early at the boutons (E175's `e173_fall_intervals`): lo, hi,
    fly_min, fly_max. RuntimeError where E173's table is not on hand."""
    iv = _P().e173_fall_intervals(path)
    if not iv or 'pn_bouton' not in iv:
        raise RuntimeError("E173's intervals of the fall are not on hand")
    return dict(iv['pn_bouton'])


def index_interval(path: Optional[Path] = None) -> Dict[str, object]:
    """E179's flies' interval of the form index at the boutons (its classes.json 'stages' 'pn_bouton'): index, lo, hi,
    fly_range."""
    p = _shared('results', E179, 'classes.json') if path is None else Path(path)
    st = json.loads(p.read_text())['stages']['pn_bouton']
    return dict(index=float(st['index']), lo=float(st['lo']), hi=float(st['hi']),
                fly_range=[float(x) for x in st.get('fly_range') or []])


def pn_dendrite_spread(path: Optional[Path] = None) -> float:
    """E175's spread of the family's PN dendrites at the pulse (its classes.json 'spreads_pulse' 'pn_dendrite'),
    checked against the entry's PN_DENDRITE_SPREAD at its three decimals."""
    p = _shared('results', E175, 'classes.json') if path is None else Path(path)
    v = float(json.loads(p.read_text())['spreads_pulse']['pn_dendrite'])
    if round(v, 3) != PN_DENDRITE_SPREAD:
        raise ValueError(f"E175's PN dendrite spread {v} is not the entry's {PN_DENDRITE_SPREAD}")
    return v


# ---------------------------------------------------------------------------
# the lock

def stats_written() -> List[str]:
    """Any step-0 identity, read or class already in results/ (the lock comes before them)."""
    found = []
    for pat in ('step0_identity*', 'step0.csv', 'step0_boutons.csv', 'step0_summary.csv', 'step0.json'):
        found += [str(p) for p in out_dir().glob(pat)]
    return sorted(found)


def lock_inputs() -> Dict[str, Path]:
    """The files the lock rests on: E178's step-0 table of record and lock, E175's lock and classes (the spread), E173's
    summary (the fall's interval), E179's classes, lock and rulings (the index's interval), and E175's saved units of
    the family's eight wirings (the boutons' layout)."""
    from experiments import E136_stage_population_fit as F
    out = {'e178_step0': _shared('results', E178, 'step0.csv'),
           'e178_lock': H.HERE / 'experiments' / 'E178_lock.json',
           'e175_lock': H.HERE / 'experiments' / 'E175_lock.json',
           'e175_classes': _shared('results', E175, 'classes.json'),
           'e173_change_summary': _shared('results', E173, 'part_change_summary.csv'),
           'e179_classes': _shared('results', E179, 'classes.json'),
           'e179_lock': H.HERE / 'experiments' / 'E179_lock.json',
           'e179_rulings': H.HERE / 'experiments' / 'E179_rulings.json',
           'e179_models_fall': _shared('results', E179, 'models_fall.csv'),
           'e179_models_index': _shared('results', E179, 'models_index.csv')}
    E = _E179()
    for w in F.WIRINGS:
        tag = E.model_tag('family', w)
        d = next((Path(x) for x in e175_read_dirs() if (Path(x) / f'{tag}_units.json').exists()), None)
        out[f'units_{w}'] = (d / f'{tag}_units.json') if d is not None else Path(f'{tag}_units.json')
    return out


def lock_contents(log=print) -> dict:
    """The lock's contents: the entry's definitions (`step0_definitions`, which E180's lock records too), the cells,
    the implementation's readings, the intervals and the spread of record (unrounded), the identities, the class and
    outcome (f), OPEN_POINTS, the holds, the files it rests on and the code's commits."""
    P = _P()
    inputs = lock_inputs()
    missing = [k for k, p in inputs.items() if not Path(p).exists()]
    if missing:
        raise FileNotFoundError(f'the lock rests on files not on hand: {missing}')
    fi, ii, sp = fall_interval(inputs['e173_change_summary']), index_interval(inputs['e179_classes']), \
        pn_dendrite_spread(inputs['e175_classes'])
    from experiments import E136_stage_population_fit as F
    rec = dict(
        experiment=EXPERIMENT, part='step0_lock', script=SCRIPT, label=LABEL, entry=ENTRY, planner=PLANNER,
        note=NOTE, canonical_name=CANONICAL_NAME,
        beside=("E180's lock (experiments/E180_lock.json, viki's) records step0_definitions and rules its own open "
                "point 'step0_gain'; this lock holds step 0's readings and their open points"),
        definitions=step0_definitions(),
        cells={k: {kk: vv for kk, vv in v.items()} for k, v in cells((STEP0_GAIN,)).items()},
        cell_order=list(cells((STEP0_GAIN,))),
        e180_points=dict(ids=list(E180_POINTS), notes=dict(NOTES_ON_E180_POINTS),
                         ruled_in="E180's lock (experiments/E180_lock.json) and its rulings",
                         options=dict(input_profile_form=list(INPUT_FALL_FORMS), ln_slow_start=list(LATERAL_STARTS),
                                      step0_gain=[list(x) for x in CELL_GAIN_OPTIONS]),
                         at_this_lock=dict(input_profile_form=INPUT_FALL_FORM, ln_slow_start=LATERAL_START,
                                           step0_gain=list(CELL_GAINS))),
        implementation=dict(
            kernel_form=KERNEL_FORM,
            kernel_prefix=KERNEL_PREFIX, bouton_record=list(BOUTON_RECORD),
            bouton_read_windows={k: list(v) for k, v in BOUTON_READ_WINDOWS.items()},
            bouton_reading=("kcq.stage_readings DEFAULT_READINGS['pn_bouton'] through E179's model_windows and "
                            'model_index (reading of record), each wiring its E136 seed_index'),
            pn_dendrite_reading=("E178's port_run and pn_dendrite_errors (E136's StageLoss on the PN dendrites, "
                                 "strength by odor, E139's measure), halves held, fit and all"),
            halves=[h or 'all' for h in STEP0_HALVES], wirings=list(F.WIRINGS), t_wirings=list(F.T_WIRINGS),
            pass_half=PASS_HALF, pass_window=PASS_WINDOW),
        intervals=dict(fall=fi, index=ii, pn_dendrite_spread=sp,
                       quoted=dict(fall=[0.62, 0.73], index=[1.17, 1.38], pn_dendrite_spread=PN_DENDRITE_SPREAD)),
        identities=dict(tol=IDENTITY_TOL, reader_tol=READER_TOL, window_tol=P.WINDOW_TOL,
                        e178_points={k: v['e178_point'] for k, v in cells().items() if not v['form']},
                        e178_columns=list(E178_COLUMNS)),
        classes=dict(passes=dict(text=CLASS_TEXT, terms=list(PASS_TERMS), min_wirings=PASS_MIN_WIRINGS,
                                 spread=sp)),
        outcome=dict(f=OUTCOME_F),
        open_points=[dict(p) for p in OPEN_POINTS],
        holds=list(HOLDS),
        concentrations=dict(megamat='10^-3'),
        rests_on={k: _file_entry(p) for k, p in inputs.items()},
        code_files={f: _file_entry(H.HERE / f) for f in CODE_FILES},
        commits=P._commits(), host=P._host(), time=P._now())
    rec['sha256'] = P._lock_sha(rec)
    log(f"step 0's lock: {len(rec['cells'])} cells, {len(OPEN_POINTS)} open points, sha256 {rec['sha256']}")
    return rec


def make_lock(log=print) -> dict:
    """Writes the lock (results/.../step0_lock.json and experiments/E180_step0_lock.json, the same bytes); refuses a
    different existing lock, or any step-0 output written before it. Then commit the copy."""
    P = _P()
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
        raise PermissionError(f'step-0 outputs exist before the lock ({found[:3]}): the lock comes first')
    txt = json.dumps(P._jsonable(rec), indent=1) + '\n'
    LOCK_COPY.write_text(txt)
    P._put(lock_path(), lambda q: q.write_text(txt))
    log(f'wrote {LOCK_COPY} and {lock_path()} (sha256 {rec["sha256"]}); commit {LOCK_COPY.name} before the identity')
    return rec


def check_lock_constants(lock: Mapping) -> None:
    """The code's definitions, cells, readings and open points are the lock's, and the forms' readings among the options
    of E180's points (ValueError otherwise; the readings themselves follow E180's rulings)."""
    P = _P()
    bad = []
    if P._jsonable(lock.get('definitions')) != P._jsonable(step0_definitions()):
        bad.append('definitions')
    if list(lock.get('cell_order') or []) != list(cells((STEP0_GAIN,))):
        bad.append('cells')
    imp = lock.get('implementation') or {}
    if imp.get('kernel_form') != KERNEL_FORM:
        bad.append('implementation')
    opts = (lock.get('e180_points') or {}).get('options') or {}
    gain_opts = opts.get('step0_gain')
    if INPUT_FALL_FORM not in (opts.get('input_profile_form') or []) or \
            LATERAL_START not in (opts.get('ln_slow_start') or []) or \
            (gain_opts is not None and [float(x) for x in CELL_GAINS] not in [[float(y) for y in g] for g in gain_opts]):
        bad.append("E180's points' options")
    if [p.get('id') for p in lock.get('open_points') or []] != [p['id'] for p in OPEN_POINTS]:
        bad.append('open points')
    if bad:
        raise ValueError(f"the code's constants differ from step 0's lock: {bad}")


def require_lock(check: bool = True, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The committed lock: LOCK_COPY committed with no uncommitted change, the same bytes as the shared copy, its sha256
    its contents'; with `check` the code's constants the lock's. PermissionError before; ValueError for a changed
    constant or sha256."""
    P, R = _P(), _R()
    copy = LOCK_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f'{copy.name}: no lock yet (--part lock, then commit it)')
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = lock_path() if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    lock = json.loads(copy.read_text())
    if lock.get('sha256') != P._lock_sha(lock):
        raise ValueError(f'{copy.name}: its sha256 does not match its contents')
    if check:
        check_lock_constants(lock)
    return lock


def check_rulings(rec: Mapping, lock: Mapping, name: str = RULINGS_COPY.name) -> None:
    """A rulings record names the lock's sha256 ('lock_sha256') and its planner ('planner'), and rules on every one of
    OPEN_POINTS and on no other ('points': id -> the ruling); PermissionError otherwise."""
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f"{name} names another lock ({str(rec.get('lock_sha256'))[:12]})")
    got, want = set(rec.get('points') or {}), [p['id'] for p in OPEN_POINTS]
    missing, other = [k for k in want if k not in got], sorted(got - set(want))
    if missing or other or not rec.get('planner'):
        raise PermissionError(f'{name} does not rule on the open points: missing {missing}, others {other}, '
                              f"planner {rec.get('planner')!r}")


def make_rulings_record(source: Path, log=print) -> dict:
    """Writes the planner's rulings record from `source` (checked by `check_rulings` against the committed lock) to
    experiments/E180_step0_rulings.json and results/.../step0_rulings.json, the same bytes; a record of other contents
    is not rewritten. Then commit the copy."""
    P = _P()
    lock = require_lock()
    rec = json.loads(Path(source).read_text())
    check_rulings(rec, lock, Path(source).name)
    txt = json.dumps(rec, indent=1) + '\n'
    shared = out_dir() / RULINGS_NAME
    for q in (RULINGS_COPY, shared):
        if q.exists() and q.read_text() != txt:
            raise RuntimeError(f'{q} exists and differs: the rulings record is not rewritten')
    for q in (RULINGS_COPY, shared):
        P._put(q, lambda f: f.write_text(txt))
    log(f'wrote {RULINGS_COPY} and {shared} (sha256 {P._sha256_file(RULINGS_COPY)}); commit {RULINGS_COPY.name}')
    return rec


def require_rulings(lock: Mapping, copy: Optional[Path] = None, shared: Optional[Path] = None) -> dict:
    """The planner's rulings on the lock's open points: experiments/E180_step0_rulings.json committed with no change,
    the same bytes as results/.../step0_rulings.json, checked by `check_rulings`. PermissionError otherwise."""
    P, R = _P(), _R()
    copy = RULINGS_COPY if copy is None else Path(copy)
    if not copy.exists():
        raise PermissionError(f"{copy.name}: no rulings on step 0's open points yet (a planner rules before the reads)")
    if not R._committed(copy):
        raise PermissionError(f'{copy.name} is not committed (or has uncommitted changes)')
    shared = out_dir() / RULINGS_NAME if shared is None else Path(shared)
    if not shared.exists() or shared.read_bytes() != copy.read_bytes():
        raise PermissionError(f'{shared} differs from the committed {copy.name}')
    rec = json.loads(copy.read_text())
    check_rulings(rec, lock, copy.name)
    return dict(rec, sha256=P._sha256_file(copy))


def require_e180(log=print) -> dict:
    """E180's lock and rulings (viki's; the stub's part_step0): its committed lock (`E180_building_inhibition.
    require_lock`) and rulings (`require_rulings`), and the step-0 definitions it records (its 'step0' record's
    'definitions', E180's `step0_record`) equal to `step0_definitions()`. PermissionError while they are not on hand (or the runner is a
    stub); ValueError where the definitions differ."""
    from experiments import E180_building_inhibition as B
    try:
        lock = B.require_lock()
        rul = B.require_rulings(lock)
    except NotImplementedError as e:
        raise PermissionError("E180's runner is a stub: its lock and rulings come first") from e
    P = _P()
    rec = lock.get('step0') or lock.get('step0_definitions')
    if isinstance(rec, Mapping) and 'definitions' in rec:
        rec = rec['definitions']
    if rec is None:
        check = "not found under 'step0' or 'step0_definitions'"
        log(f"E180's lock: step 0's definitions {check}")
    elif P._jsonable(rec) != P._jsonable(step0_definitions()):
        raise ValueError("E180's lock records other step-0 definitions than this code's")
    else:
        check = 'equal'
    return dict(lock_sha256=lock.get('sha256'), rulings_sha256=rul.get('sha256'), step0_definitions=check)


# ---------------------------------------------------------------------------
# the identity

def code_state(files: Optional[Sequence[str]] = None, root: Optional[Path] = None,
               build_sha256: Optional[str] = None) -> dict:
    """E175's `code_state` over CODE_FILES (or `files`): each file's sha256, olfsysm's build and `digest`."""
    return _P().code_state(CODE_FILES if files is None else files, root, build_sha256)


def identity_paths(digest: str) -> Tuple[Path, Path]:
    stem = f'step0_identity_{str(digest)[:12]}'
    return out_dir() / f'{stem}.csv', out_dir() / f'{stem}.json'


def read_exact(path: Path) -> pd.DataFrame:
    """A table of record read with every float as written (pandas' round-trip parser: its default parser misreads the
    last bit of about a fifth of E178's step-0 values), the wirings as strings."""
    return pd.read_csv(path, dtype={'wiring': str}, float_precision='round_trip')


def e178_rows(path: Optional[Path] = None) -> pd.DataFrame:
    """E178's step0.csv of record (its PN dendrite errors per point, window, half and wiring), read exactly."""
    return read_exact(_shared('results', E178, 'step0.csv') if path is None else Path(path))


def compare_e178(mine: pd.DataFrame, theirs: pd.DataFrame, points: Mapping[str, str],
                 columns: Sequence[str] = E178_COLUMNS) -> pd.DataFrame:
    """Identity 1: per cell without a form (`points`: cell -> E178's point), window, half and wiring, each of `columns`
    of `mine` (step 0's rows) against E178's: the absolute difference and whether the two are equal bit for bit; a row
    missing on either side is 'missing'."""
    key = ['window', 'half', 'wiring']
    out = []
    for cell, pt in points.items():
        a = mine[mine['cell'] == cell].assign(wiring=lambda d: d.wiring.astype(str)).set_index(key)
        b = theirs[theirs['point'] == pt].assign(wiring=lambda d: d.wiring.astype(str)).set_index(key)
        for k in sorted(set(a.index) | set(b.index)):
            for c in columns:
                if k not in a.index or k not in b.index:
                    out.append(dict(identity='1_e178', cell=cell, point=pt, window=k[0], half=k[1], wiring=k[2],
                                    column=c, mine=np.nan, theirs=np.nan, abs_diff=np.nan, equal=False,
                                    status='missing'))
                    continue
                x, y = float(a.loc[k, c]), float(b.loc[k, c])
                out.append(dict(identity='1_e178', cell=cell, point=pt, window=k[0], half=k[1], wiring=k[2], column=c,
                                mine=x, theirs=y, abs_diff=abs(x - y), equal=bool(x == y), status='compared'))
    return pd.DataFrame(out)


def pn_dendrite_rows(stage, cell: Mapping, wins: Mapping[str, pd.DataFrame], flies: Mapping, Fm,
                     lock134: Mapping) -> List[dict]:
    """A cell's PN dendrite errors, as E178's part_step0 makes its rows (E178's `port_run`, `pn_dendrite_errors`): per
    window of STEP0_WINDOWS, half and wiring, with pn_inhadd, pn_inhsc and pn_spont_mean (the settled pre-odor mean over
    glomeruli and odors)."""
    M = _M178()
    from experiments import E136_stage_population_fit as F
    pre = wins[PRE_SETTLED]
    spont = pre_settled_mean(wins)
    rows = []
    for wname in STEP0_WINDOWS:
        runs = {w: M.port_run(wins[wname], pre, w, f"{cell['name']}_{wname}_{w}") for w in F.WIRINGS}
        for half in STEP0_HALVES:
            sc = M.pn_dendrite_errors(Fm, runs, flies[half], lock134)
            for w in F.WIRINGS:
                rows.append(dict(cell=cell['name'], form=cell['form'], kind=cell['kind'], value=cell['value'],
                                 term=cell['term'], gain=cell['gain'], window=wname, half=half or 'all', wiring=w,
                                 pn_dendrite=sc[w],
                                 pn_inhadd=float(cell['pn_kws'].get('pn_inhadd', stage.sp.pn_inhadd)),
                                 pn_inhsc=float(cell['pn_kws'].get('pn_inhsc', stage.sp.pn_inhsc)),
                                 pn_spont_mean=spont))
    return rows


# the options of E180's points under which a form has a neutral value (identity 2)
NEUTRAL_OPTIONS: Dict[str, Tuple[str, ...]] = {'lateral': ('olfsysm', 'onset'), 'input': INPUT_FALL_FORMS}


def neutral_cell(cell: Mapping) -> dict:
    """A form's cell at its neutral value: the slow part at olfsysm's 0.4 s (from the onset), the plateau at 1."""
    v = LATERAL_TAU_GB_DEFAULT if cell['kind'] == 'lateral' else 1.0
    return dict(cell, value=v, name=f"{cell['name']}_neutral")


def saved_bouton_windows(tag: str, dirs: Sequence[Path], condition: str = 'acute_off') -> Dict[str, pd.DataFrame]:
    """A saved read's bouton windows (E175's layout): 'early', 'late', 'record' ('bouton_win', the window of record)
    and 'pre_settled', bouton x odors (odors abbreviated)."""
    R = _R()
    d = next((Path(x) for x in dirs if (Path(x) / f'{tag}_run.json').exists()), None)
    if d is None:
        raise FileNotFoundError(f'{tag}_run.json')
    keys = {EARLY: 'bouton_early_win', LATE: 'bouton_late_win', RECORD: 'bouton_win', PRE_SETTLED: 'bouton_pre_settled'}
    return {k: R._abbrev(pd.read_parquet(d / f'{tag}_{condition}_{v}.parquet')) for k, v in keys.items()}


def compare_counted(wins: Mapping[str, pd.DataFrame], layout: Sequence[str], saved: Mapping[str, pd.DataFrame],
                    wiring: str) -> List[dict]:
    """Identity 3 on one wiring: the port's windows counted by the boutons against the saved bouton windows, per window
    the largest relative difference (E175's `_rel_diff`), the odors matched by name, the boutons by position."""
    P, R = _P(), _R()
    rows = []
    for k in (EARLY, LATE, RECORD, PRE_SETTLED):
        mine = R._abbrev(counted(wins[k], layout))
        sv = saved[k]
        same = list(mine.columns) == list(sv.columns) or set(mine.columns) == set(sv.columns)
        d = P._rel_diff(mine[list(sv.columns)], sv) if same and mine.shape == sv.shape else float('inf')
        rows.append(dict(identity='3_boutons', wiring=str(wiring), window=k, rel_diff=d,
                         within=bool(d <= P.WINDOW_TOL), n_boutons=int(len(sv))))
    return rows




def saved_run_on(tag: str, dirs: Sequence[Path], wiring: str):
    """A saved read's APL-on boutons as the PN-only run `bouton_run` makes (its record, settled pre-odor, early and late
    bouton windows as they are saved, its units' layout), for identity 4."""
    R = _R()
    sv = saved_bouton_windows(tag, dirs, 'on')
    od = list(sv[RECORD].columns)
    st = {'bouton_win': sv[RECORD], 'bouton_pre': sv[PRE_SETTLED], 'bouton_early_win': sv[EARLY],
          'bouton_late_win': sv[LATE], 'spike_counts': pd.DataFrame(np.zeros((1, len(od))), columns=od),
          **claw_placeholders()}
    run = R.SavedRun(source='E180:step0', tag=tag, model='C2', wiring=str(wiring), input_panel='megamat',
                     conditions={'on': st}, meta={'bouton_glomerulus': np.asarray(bouton_layout(wiring, dirs))},
                     settled=True)
    R.check_meta(run)
    return run


READER_PAIRS: Tuple[Tuple[str, str, str], ...] = (
    ('rate_early', 'fall', 'early'), ('rate_late', 'fall', 'late'), ('ratio', 'fall', 'ratio'),
    ('index', 'index', 'index'), ('noise_free', 'index', 'noise_free'), ('own_units', 'index', 'own_units'),
    ('fall_bottom', 'index', 'fall_bottom'), ('fall_middle', 'index', 'fall_middle'), ('fall_top', 'index', 'fall_top'))


def reader_rows(flies, dirs: Sequence[Path], fall: pd.DataFrame, index: pd.DataFrame,
                wirings: Optional[Sequence[str]] = None, log=print) -> List[dict]:
    """Identity 4: this reader (`read_bouton_run`) on E175's saved APL-on boutons of the family (`saved_run_on`) against
    E179's rows of the family at the boutons (models_fall.csv: early, late, ratio; models_index.csv, reading 'record':
    index, noise_free, own_units and the thirds' falls), per wiring, to READER_TOL."""
    from experiments import E136_stage_population_fit as F
    E = _E179()
    sel = {'fall': fall[(fall['experiment'] == E175) & (fall['arm'] == 'family') & (fall['stage'] == 'pn_bouton')],
           'index': index[(index['experiment'] == E175) & (index['arm'] == 'family') & (index['stage'] == 'pn_bouton')
                          & (index['reading'] == 'record')]}
    rows = []
    for w in (F.WIRINGS if wirings is None else wirings):
        r = read_bouton_run(saved_run_on(E.model_tag('family', w), dirs, w), w, flies)
        for mine_k, tab, k in READER_PAIRS:
            x = sel[tab][sel[tab]['wiring'].astype(str) == str(w)]
            theirs = float(x[k].iloc[-1]) if len(x) else np.nan
            v = float(r.get(mine_k, np.nan))
            both = np.isfinite(v) and np.isfinite(theirs)
            d = abs(v - theirs) if both else (0.0 if (np.isnan(v) and np.isnan(theirs)) else np.inf)
            rows.append(dict(identity='4_reader', wiring=str(w), column=mine_k, mine=v, theirs=theirs, abs_diff=d,
                             within=bool(d <= READER_TOL)))
        log(f'identity 4: {w} read')
    return rows


def identity_summary(tab: pd.DataFrame) -> dict:
    """Per identity its rows, the largest difference and whether it holds: 1 every row compared and equal bit for bit
    (IDENTITY_TOL 0); 2 every trace equal; 3 every window within E175's WINDOW_TOL; 4 every value within READER_TOL.
    'exact' where all four hold."""
    out = {}
    for ident, g in tab.groupby('identity', sort=True):
        if ident == '1_e178':
            ok = bool(len(g) and (g['status'] == 'compared').all() and g['equal'].astype(bool).all())
            out[ident] = dict(n=int(len(g)), n_missing=int((g['status'] != 'compared').sum()),
                              n_unequal=int((~g['equal'].astype(bool)).sum()),
                              max_abs_diff=float(g['abs_diff'].max()) if g['abs_diff'].notna().any() else None,
                              holds=ok)
        elif ident == '2_neutral':
            out[ident] = dict(n=int(len(g)), max_abs_diff=float(g['abs_diff'].max()),
                              holds=bool(g['equal'].astype(bool).all()))
        elif ident == '3_boutons':
            out[ident] = dict(n=int(len(g)), max_rel_diff=float(g['rel_diff'].max()),
                              holds=bool(g['within'].astype(bool).all()))
        elif ident == '4_reader':
            out[ident] = dict(n=int(len(g)), max_abs_diff=float(g['abs_diff'].max()),
                              holds=bool(g['within'].astype(bool).all()))
    want = ('1_e178', '2_neutral', '3_boutons', '4_reader')
    out['exact'] = bool(all(k in out and out[k]['holds'] for k in want))
    return out


def part_identity(log=print) -> dict:
    """The identities (OPEN_POINTS 'identity'; no form is read): (1) the three cells without a form against E178's
    step0.csv bit for bit; (2) each form at its neutral value against the cell without it (the whole PN trace); (3) the
    family's point counted by the boutons against E175's saved APL-off bouton windows on the eight wirings; (4) this
    reader on E175's saved APL-on boutons of the family against E179's rows. Under the committed lock;
    step0_identity_<digest[:12]>.csv and .json for the code state, and provenance_step0_identity.json."""
    P, R, M = _P(), _R(), _M178()
    from experiments import E136_stage_population_fit as F
    t0 = time.time()
    lock = require_lock()
    state = code_state()
    lock134 = R.require_lock()
    cs = cells()
    nf = {k: v for k, v in cs.items() if not v['form']}
    rows: List[dict] = []
    dirs = e175_read_dirs()
    with P.e136() as Fm:
        stage, srec = M.step0_stage(log)
        flies = {half: Fm.Flies(half, ('pn_dendrite',)) for half in STEP0_HALVES}
        mine, wins_nf = [], {}
        for name, c in nf.items():
            wins_nf[name] = port_windows_form(stage, c, dict(STEP0_WINDOWS, **BOUTON_READ_WINDOWS))
            mine += pn_dendrite_rows(stage, c, wins_nf[name], flies, Fm, lock134)
            log(f'identity 1: {name} scored ({time.time() - t0:.0f} s)')
        rows += compare_e178(pd.DataFrame(mine), e178_rows(),
                             {k: v['e178_point'] for k, v in nf.items()}).to_dict('records')
        base_traces = {k: port_traces(stage, v)[0] for k, v in nf.items()}
        for name, c in cs.items():
            if not c['form']:
                continue
            b = base_traces[c['no_form']]
            for opt in NEUTRAL_OPTIONS[c['kind']]:
                kw = dict(lateral_start=opt) if c['kind'] == 'lateral' else dict(input_form=opt)
                a, _ = port_traces(stage, neutral_cell(c), **kw)
                rows.append(dict(identity='2_neutral', cell=name, form=c['form'], term=c['term'], option=opt,
                                 equal=bool(a.shape == b.shape and np.array_equal(a, b)),
                                 abs_diff=float(np.abs(a - b).max()) if a.shape == b.shape else np.inf))
                del a
        del base_traces
        log(f'identity 2: the neutral forms compared ({time.time() - t0:.0f} s)')
        fam = wins_nf[cell_name(NO_FORM, STEP0_TERMS[0])]
        if nf[cell_name(NO_FORM, STEP0_TERMS[0])]['pn_kws']:
            raise RuntimeError("the cell at olfsysm's term is not at olfsysm's defaults (the family's PN stage)")
        for w in F.WIRINGS:
            saved = saved_bouton_windows(_E179().model_tag('family', w), dirs, 'acute_off')
            rows += compare_counted(fam, bouton_layout(w), saved, w)
        log(f'identity 3: the counted boutons compared ({time.time() - t0:.0f} s)')
    fall = read_exact(_shared('results', E179, 'models_fall.csv'))
    index = read_exact(_shared('results', E179, 'models_index.csv'))
    rows += reader_rows(R.FlyCache(), dirs, fall, index, log=log)
    tab = pd.DataFrame(rows)
    summ = identity_summary(tab)
    csv_p, json_p = identity_paths(state['digest'])
    tab.to_csv(csv_p, index=False)
    rec = dict(part='step0_identity', script=SCRIPT, lock_sha256=lock['sha256'], code_state=state, summary=summ,
               exact=summ['exact'], stage_identity=srec['identity'], e178_step0=_file_entry(_shared('results', E178,
                                                                                                  'step0.csv')),
               host=P._host(), time=P._now(), seconds=round(time.time() - t0, 1), **P._commits())
    P._write_json(json_p, rec)
    from experiments import E134_population_baseline as B
    P._write_json(out_dir() / 'provenance_step0_identity.json', dict(
        part='step0_identity', script=SCRIPT, model=H.model_provenance(orn_deltas=B.panel_input('megamat')),
        host=P._host(), time=P._now(), **P._commits()))
    log(f"identity: exact {summ['exact']} {json.dumps(P._jsonable(summ))} ({time.time() - t0:.0f} s); "
        f'{csv_p.name}, {json_p.name}')
    return rec


def identity_record(lock: Mapping, digest: str) -> dict:
    """The identity record of the code state `digest`, under this lock; RuntimeError where it is not exact."""
    _, p = identity_paths(digest)
    if not p.exists():
        raise PermissionError(f'{p.name}: no identity for this code state yet (--part identity)')
    rec = json.loads(p.read_text())
    if rec.get('lock_sha256') != lock['sha256']:
        raise PermissionError(f'{p.name} was made under another lock')
    if not rec.get('exact'):
        raise RuntimeError(f"{p.name}: an identity fails (E180's (z)): {rec.get('summary')}")
    return rec


def require_identity(lock: Mapping, state: Optional[Mapping] = None) -> dict:
    """The exact identity record of the code as it stands (`code_state`)."""
    state = code_state() if state is None else state
    return identity_record(lock, state['digest'])


# ---------------------------------------------------------------------------
# the reads and the class (after the rulings)

def mean_view_spread(entries: Sequence[pd.Series]) -> float:
    """E173's `spread` of the wirings' mean view of the strength entries (NaN-aware, population_fit's mean_views)."""
    from experiments import E173_stage_windows as E173m
    from kcq import population_fit as PF
    if not entries:
        return np.nan
    v = PF.mean_views([{'strength/rate': e} for e in entries])
    return E173m.spread(v['strength/rate']) if 'strength/rate' in v else np.nan


def pre_settled_mean(wins: Mapping[str, pd.DataFrame], kernel: bool = False) -> float:
    """A reading's pre-odor mean (step 0's rulings, edit 3): the mean over glomeruli and odors of the settled pre-odor
    window ('pre_settled', or 'kernel_pre_settled' where `kernel`), as E178's pn_spont_mean."""
    return float(wins[(KERNEL_PREFIX if kernel else '') + PRE_SETTLED].to_numpy(dtype=float).mean())


def _record(x: pd.DataFrame) -> pd.DataFrame:
    """The rows of record of a step-0 table: every start but BESIDE_START (edit 8 of E180's rulings)."""
    return x[x['start'].fillna('').astype(str) != BESIDE_START] if 'start' in x else x


def summaries(scores: pd.DataFrame, boutons: pd.DataFrame,
              entries: Mapping[Tuple[str, str, bool, str], Mapping[str, pd.Series]]) -> pd.DataFrame:
    """step0_summary.csv: per cell, start, window and half the PN dendrites' mean over T and over the eight ('part'
    'pn_dendrite'); per cell, start and kernel the boutons' responders, index, noise-free and own-unit values, spreads
    and pre-odor mean as means over T and over the eight, and the spreads of the wirings' mean view ('part' 'bouton');
    `entries` keyed (cell, start, kernel, wiring)."""
    from experiments import E136_stage_population_fit as F
    rows = []
    sc = scores.assign(start=scores['start'].fillna('').astype(str)) if 'start' in scores else scores.assign(start='')
    for (cell, start, wname, half), g in sc.groupby(['cell', 'start', 'window', 'half'], sort=False):
        x = g.drop_duplicates('wiring', keep='last').set_index('wiring')['pn_dendrite']
        rows.append(dict(part='pn_dendrite', cell=cell, start=start, form=g['form'].iloc[0], term=g['term'].iloc[0],
                         window=wname, half=half, kernel=None, value='pn_dendrite',
                         mean_T=float(x.reindex(F.T_WIRINGS).mean()), mean_8=float(x.reindex(F.WIRINGS).mean())))
    cols = ('rate_early', 'rate_late', 'ratio', 'index', 'noise_free', 'own_units', 'spread_early', 'spread_late',
            'pre_settled_mean')
    bt = boutons.assign(start=boutons['start'].fillna('').astype(str)) if 'start' in boutons else \
        boutons.assign(start='')
    for (cell, start, kernel), g in bt.groupby(['cell', 'start', 'kernel'], sort=False):
        g = g.drop_duplicates('wiring', keep='last').set_index('wiring')
        read = g[g['status'].astype(str) == 'read']
        for c in cols:
            src = read if c in ('index', 'noise_free', 'own_units') else g
            x = pd.to_numeric(src[c], errors='coerce') if c in src else pd.Series(dtype=float)
            rows.append(dict(part='bouton', cell=cell, start=start, form=g['form'].iloc[0], term=g['term'].iloc[0],
                             window=None, half=None, kernel=bool(kernel), value=c,
                             mean_T=float(x.reindex(F.T_WIRINGS).mean()), mean_8=float(x.reindex(F.WIRINGS).mean()),
                             n_read=int(len(read))))
        for w in (EARLY, LATE):
            key = lambda ww: (cell, start, bool(kernel), ww)
            ents = [entries[key(ww)][w] for ww in F.WIRINGS if key(ww) in entries]
            ents_t = [entries[key(ww)][w] for ww in F.T_WIRINGS if key(ww) in entries]
            rows.append(dict(part='bouton', cell=cell, start=start, form=g['form'].iloc[0], term=g['term'].iloc[0],
                             window=None, half=None, kernel=bool(kernel), value=f'spread_{w}_mean_view',
                             mean_T=mean_view_spread(ents_t), mean_8=mean_view_spread(ents)))
    return pd.DataFrame(rows)


def pn_errors_of(scores: pd.DataFrame, wirings: Sequence[str], half: str = PASS_HALF,
                 window: str = PASS_WINDOW, start: Optional[str] = None) -> Dict[str, float]:
    """Per cell the PN dendrites' error over `window` against `half`, the mean over `wirings` (the class's reading), on
    the rows of record (`start` None) or of the start given."""
    if 'start' in scores:
        st = scores['start'].fillna('').astype(str)
        scores = scores[st != BESIDE_START] if start is None else scores[st == str(start)]
    x = scores[(scores['window'] == window) & (scores['half'] == half)]
    out = {}
    for cell, g in x.groupby('cell', sort=False):
        v = g.drop_duplicates('wiring', keep='last').set_index('wiring')['pn_dendrite'].reindex(list(wirings))
        out[str(cell)] = float(v.mean()) if v.notna().all() else np.nan
    return out


NEAR_TIE_KINDS: Tuple[str, ...] = ('count', 'apart', 'kernel', 'dendrites')


def near_ties_of(passes: Mapping[str, Mapping], min_wirings: int = PASS_MIN_WIRINGS) -> List[dict]:
    """The near-ties of the class (step 0's rulings, edit 2), read on the cells of record alone (`passes`, as
    `passes_at_pn_stage` gives it; not changed): per value of FORMS and term, from that term's record r,
    - 'count': r['inside_both'] is `min_wirings` or one under it;
    - 'apart': r['inside_fall'] and r['inside_index'] each at least `min_wirings`, r['inside_both'] under it;
    - 'kernel': r['kernel'] not empty, and whether its 'inside_both' reaches `min_wirings` differs from
      r['boutons_inside'] ("not told through the indicator's decay");
    - 'dendrites': r holds a finite 'pn_dendrite_change_t', and whether it is at most r['spread'] differs from
      r['dendrites_hold'].
    Each entry holds form, term, kind and the two readings that differ. No class reads it."""
    out = []
    m = int(min_wirings)
    for f in FORMS:
        rec = passes.get(f.name) or {}
        for term, r in (rec.get('terms') or {}).items():
            base = dict(form=f.name, term=term)
            ib = int(r.get('inside_both', 0))
            if ib in (m - 1, m):
                out.append(dict(base, kind='count', inside_both=ib, min_wirings=m))
            if int(r.get('inside_fall', 0)) >= m and int(r.get('inside_index', 0)) >= m and ib < m:
                out.append(dict(base, kind='apart', inside_fall=int(r['inside_fall']),
                                inside_index=int(r['inside_index']), inside_both=ib))
            k = r.get('kernel') or {}
            if k and (int(k.get('inside_both', 0)) >= m) != bool(r.get('boutons_inside')):
                out.append(dict(base, kind='kernel', inside_both=ib, inside_both_kernel=int(k.get('inside_both', 0)),
                                text="not told through the indicator's decay"))
            ct = r.get('pn_dendrite_change_t')
            if ct is not None and np.isfinite(float(ct)) and \
                    (float(ct) <= float(r.get('spread', np.nan))) != bool(r.get('dendrites_hold')):
                out.append(dict(base, kind='dendrites', pn_dendrite_change=r.get('pn_dendrite_change'),
                                pn_dendrite_change_t=float(ct), spread=r.get('spread')))
    return out


def read_cell(stage, c: Mapping, flies: Mapping, Fm, lock134: Mapping, bflies, start: str = '',
              lateral_start: Optional[str] = None) -> Tuple[List[dict], List[dict], dict]:
    """One cell's reads: its windows (`port_windows_form`, with the kernel's), its PN dendrite rows
    (`pn_dendrite_rows`) and its bouton rows with and without the kernel on the eight wirings (`bouton_readings`),
    each with 'start' (`start`) and the bouton rows with their reading's pre-odor mean (`pre_settled_mean`); and the
    strength entries keyed (cell, start, kernel, wiring)."""
    from experiments import E136_stage_population_fit as F
    wins = port_windows_form(stage, c, dict(STEP0_WINDOWS, **BOUTON_READ_WINDOWS), kernel_windows=BOUTON_READ_WINDOWS,
                             lateral_start=lateral_start)
    rows = [dict(r, start=start) for r in pn_dendrite_rows(stage, c, wins, flies, Fm, lock134)]
    brows, entries = [], {}
    for kernel in (False, True):
        pm = pre_settled_mean(wins, kernel)
        for w in F.WIRINGS:
            r = bouton_readings(wins, w, kernel, bflies)
            entries[(c['name'], start, kernel, w)] = r.pop('_entries')
            brows.append(dict(cell=c['name'], start=start, form=c['form'], kind=c['kind'], value=c['value'],
                              term=c['term'], gain=c['gain'], pre_settled_mean=pm, **r))
    return rows, brows, entries


def part_step0(log=print) -> dict:
    """Step 0 under its committed lock and rulings, the exact identity of the code state, and E180's committed lock and
    rulings (`require_e180`): the fifteen cells read (`read_cell`: the PN dendrites by `pn_dendrite_rows`, the boutons
    by `bouton_readings` with and without the kernel on the eight wirings), then the six lateral cells again under
    olfsysm's start beside (edit 8 of E180's rulings: 'start' BESIDE_START, in no class); the three cells without a
    form returned against E178's step0.csv again; the class on the cells of record (`passes_at_pn_stage`), outcome
    (f) and the near-ties (`near_ties_of`), and the class on the rows beside as a description
    ('passes_olfsysm_start'); step0.csv, step0_boutons.csv, step0_summary.csv, step0.json ('passes', 'quotable'),
    provenance_step0.json. Where the record is not quotable no class is quoted (step 0's rulings, edit 1)."""
    P, R, M = _P(), _R(), _M178()
    from experiments import E136_stage_population_fit as F
    t0 = time.time()
    lock = require_lock()
    rul = require_rulings(lock)
    e180 = require_e180(log)
    state = code_state()
    ident = require_identity(lock, state)
    lock134 = R.require_lock()
    cs = cells()
    rows, brows, entries = [], [], {}
    with P.e136() as Fm:
        stage, srec = M.step0_stage(log)
        flies = {half: Fm.Flies(half, ('pn_dendrite',)) for half in STEP0_HALVES}
        bflies = R.FlyCache()
        for name, c in cs.items():
            a, b, e = read_cell(stage, c, flies, Fm, lock134, bflies, start=LATERAL_START if c['kind'] == 'lateral'
                                else '')
            rows, brows = rows + a, brows + b
            entries.update(e)
            log(f'step0 {name} read ({time.time() - t0:.0f} s)')
        for name, c in cs.items():
            if c['kind'] != 'lateral':
                continue
            a, b, e = read_cell(stage, c, flies, Fm, lock134, bflies, start=BESIDE_START, lateral_start=BESIDE_START)
            rows, brows = rows + a, brows + b
            entries.update(e)
            log(f'step0 {name} read beside, start {BESIDE_START} ({time.time() - t0:.0f} s)')
    scores, boutons = pd.DataFrame(rows), pd.DataFrame(brows)
    summary = summaries(scores, boutons, entries)
    nf = {k: v['e178_point'] for k, v in cs.items() if not v['form']}
    again = identity_summary(compare_e178(_record(scores), e178_rows(), nf))['1_e178']
    iv = lock['intervals']
    spread = float(iv['pn_dendrite_spread'])
    e8, et = pn_errors_of(scores, F.WIRINGS), pn_errors_of(scores, F.T_WIRINGS)
    passes = passes_at_pn_stage(boutons, iv['fall'], iv['index'], e8, spread, pn_errors_t=et)
    passes_other = {f'g{_num(g)}': passes_at_pn_stage(boutons, iv['fall'], iv['index'], e8, spread, pn_errors_t=et,
                                                      gain=g) for g in CELL_GAINS if float(g) != STEP0_GAIN}
    e8b = dict(e8, **pn_errors_of(scores, F.WIRINGS, start=BESIDE_START))
    etb = dict(et, **pn_errors_of(scores, F.T_WIRINGS, start=BESIDE_START))
    beside = passes_at_pn_stage(boutons, iv['fall'], iv['index'], e8b, spread, pn_errors_t=etb, start=BESIDE_START)
    beside = {k: v for k, v in beside.items() if k in [f.name for f in FORMS if f.kind == 'lateral']
              or k in ('kind:lateral', 'any')}
    near = near_ties_of(passes)
    scores.to_csv(out_dir() / 'step0.csv', index=False)
    boutons.to_csv(out_dir() / 'step0_boutons.csv', index=False)
    summary.to_csv(out_dir() / 'step0_summary.csv', index=False)
    rec = dict(part='step0', script=SCRIPT, cells=list(cs), passes=passes, outcome_f=passes['any']['outcome_f'],
               near_ties=near, passes_olfsysm_start=beside,
               forms_read=dict(input_profile_form=INPUT_FALL_FORM, ln_slow_start=LATERAL_START,
                               ln_slow_start_beside=BESIDE_START, step0_gain=list(CELL_GAINS)),
               passes_other_gains=passes_other,
               e178_again=again, quotable=bool(ident.get('exact') and again['holds']),
               intervals=iv, flies_strength_spread=dict(FLIES_STRENGTH_SPREAD), lock_sha256=lock['sha256'],
               rulings_sha256=rul['sha256'], e180=e180, identity=identity_paths(state['digest'])[1].name,
               code_state=state, stage_identity=srec['identity'], host=P._host(), time=P._now(),
               seconds=round(time.time() - t0, 1), **P._commits())
    P._write_json(out_dir() / 'step0.json', rec)
    from experiments import E134_population_baseline as B
    P._write_json(out_dir() / 'provenance_step0.json', dict(
        part='step0', script=SCRIPT, model=H.model_provenance(orn_deltas=B.panel_input('megamat')), host=P._host(),
        time=P._now(), **P._commits()))
    if rec['quotable']:
        log(f"step0: outcome (f) {rec['outcome_f']} (forms passing {passes['any']['forms']}); near-ties {len(near)}; "
            f'quotable ({time.time() - t0:.0f} s)')
    else:
        log(f"step0: not quotable, no class is quoted (e178_again {json.dumps(P._jsonable(again))}; identity exact "
            f"{ident.get('exact')}) ({time.time() - t0:.0f} s)")
    return rec


def step0_result(path: Optional[Path] = None, quotable_only: bool = True) -> Optional[dict]:
    """step0.json of record (results/E180_building_inhibition/step0.json): E180's score reads 'passes' for outcome (f)
    and the gate of step 3. None before step 0 has run, and, with `quotable_only` (the default; step 0's rulings, edit
    1), where its 'quotable' is not true; with `quotable_only` False the record as written."""
    p = out_dir() / 'step0.json' if path is None else Path(path)
    if not p.exists():
        return None
    rec = json.loads(p.read_text())
    if quotable_only and rec.get('quotable') is not True:
        return None
    return rec


def main(argv: Optional[Sequence[str]] = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--part', default='step0', choices=['lock', 'identity', 'rulings', 'step0'])
    ap.add_argument('--record', type=Path, help="the planner's rulings (JSON) for --part rulings")
    a = ap.parse_args(argv)
    if a.part == 'lock':
        make_lock()
    elif a.part == 'identity':
        part_identity()
    elif a.part == 'rulings':
        if a.record is None:
            ap.error('--part rulings needs --record <json>')
        make_rulings_record(a.record)
    else:
        part_step0()


if __name__ == '__main__':
    main()
